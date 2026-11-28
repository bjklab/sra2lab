#' Profile SRA runs with sylph, one run at a time
#'
#' Downloads each SRA run in `runs`, profiles it against a sylph database,
#' and deletes the reads before moving on, so that only one run's reads are
#' ever stored locally. `runs` is typically the output of
#' [get_bioproject_runs()], or a filtered version of it. This is the sylph
#' counterpart of [smash_runs()].
#'
#' The runs are processed in order with [purrr::pmap()]. For each run:
#' \enumerate{
#'   \item The reads are downloaded with
#'     `fasterq-dump --split-spot --skip-technical --stdout` (in `sra_env`)
#'     and compressed into a single file, `working_file`, as in
#'     [smash_runs()]. `working_file` is overwritten for each run.
#'   \item `working_file` is sketched with
#'     `sylph sketch -r <working_file> -S <run_accession>` (in `sylph_env`),
#'     giving a temporary `<run_accession>.sylsp` sample sketch.
#'   \item The sketch is profiled with
#'     `sylph profile -d <database> <run_accession>.sylsp`, and the profile is
#'     written to `<outdir>/<run_accession>_profiling.tsv`, e.g.
#'     `data/sylph/SRR123456_profiling.tsv`. Because the sample is named
#'     after the run, the profile's `Sample_file` column holds the run
#'     accession, so profiles from different runs can be combined directly.
#' }
#' When all runs are done, `working_file` is deleted. It is also deleted if
#' the function stops early, for example on an error or interrupt.
#'
#' Both mates of a paired-end spot are written to the same file
#' (`--split-spot`), and sylph sketches them as single-end reads.
#'
#' `fasterq-dump` and `sylph` print progress to the console as they run.
#' With `quiet = TRUE` that output is hidden; if a step fails, its last lines
#' are included in the failure message. The one-line progress messages from
#' `sylph_runs()` itself are shown either way, and can be hidden with
#' [suppressMessages()].
#'
#' A run that fails to download, sketch or profile is reported with a warning
#' and recorded in the result; the remaining runs are still processed. Runs
#' whose profile already exists are skipped unless `overwrite = TRUE`, so an
#' interrupted job can be restarted with the same call.
#'
#' @inheritParams smash_runs
#' @param database Path to a sylph database (`.syldb`, or a two-stage
#'   `.syl2db`), passed to `sylph profile` with `-d`. Defaults to
#'   `"../gtdb-r232-c200-dbv2.syl2db"`. Pre-built databases are listed at
#'   <https://sylph-docs.github.io/pre\%E2\%80\%90built-databases/>.
#' @param outdir Directory for the profile files. Created if needed.
#' @param threads Number of threads for `fasterq-dump`, `sylph sketch` and
#'   `sylph profile`.
#' @param quiet If `TRUE`, hide the console output of `fasterq-dump` and
#'   `sylph`. Defaults to `FALSE`.
#' @param overwrite If `TRUE`, profile runs whose profile file already exists
#'   again. If `FALSE` (the default), skip them.
#' @param sylph_env Conda environment with sylph (see [setup_conda_sylph()]).
#'
#' @return A tibble with one row per run, invisibly, with columns
#'   `run_accession`, `profile` (path to the profile file, `NA` if it
#'   failed), `status` (`"profiled"`, `"skipped"` or `"failed"`) and
#'   `message` (why it failed, otherwise `NA`).
#' @seealso [get_bioproject_runs()] to list the runs in a BioProject, and
#'   [smash_runs()] to sketch them with sourmash.
#' @export
#' @examples
#' \dontrun{
#' runs <- get_bioproject_runs("PRJNA123456")
#' res <- sylph_runs(runs[runs$library_strategy == "WGS", ], threads = 8)
#'
#' # combine the profiles
#' profiles <- do.call(rbind, lapply(
#'   res$profile[!is.na(res$profile)], utils::read.delim
#' ))
#' }
sylph_runs <- function(runs, database = "../gtdb-r232-c200-dbv2.syl2db",
                       outdir = file.path("data", "sylph"),
                       working_file = "working_data.fastq.gz",
                       threads = 6, quiet = FALSE, overwrite = FALSE,
                       sra_env = "sra_env", sylph_env = "sylph_env") {
  check_flag(quiet, "quiet")
  accessions <- check_runs(runs)
  check_whole_numbers(threads, "threads", single = TRUE)
  if (!is.character(database) || length(database) != 1 || is.na(database)) {
    stop("`database` must be the path to a sylph database.", call. = FALSE)
  }
  if (!file.exists(database)) {
    stop("sylph database not found: ", database, call. = FALSE)
  }
  check_env(sra_env, "setup_conda_sra()")
  check_env(sylph_env, "setup_conda_sylph()")

  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(working_file), add = TRUE)
  n <- length(accessions)

  results <- purrr::pmap(
    list(index = seq_len(n), run_accession = accessions),
    function(index, run_accession) {
      profile <- file.path(outdir, paste0(run_accession, "_profiling.tsv"))
      label <- sprintf("[%d/%d] %s", index, n, run_accession)
      if (file.exists(profile) && !isTRUE(overwrite)) {
        message(label, ": ", profile, " exists, skipping.")
        return(list(run_accession, profile, "skipped", NA_character_))
      }
      problem <- tryCatch({
        message(label, ": downloading ...")
        unlink(working_file)
        download_run(run_accession, working_file, threads, sra_env, quiet)
        message(label, ": profiling ...")
        profile_reads(working_file, profile, database, run_accession,
                      threads, sylph_env, quiet)
        NA_character_
      }, error = function(e) conditionMessage(e))

      if (is.na(problem)) {
        message(label, ": wrote ", profile)
        list(run_accession, profile, "profiled", NA_character_)
      } else {
        unlink(profile)
        warning(label, ": ", problem, call. = FALSE)
        list(run_accession, NA_character_, "failed", problem)
      }
    }
  )

  result <- tibble::tibble(
    run_accession = accessions,
    profile = vapply(results, `[[`, character(1), 2),
    status = vapply(results, `[[`, character(1), 3),
    message = vapply(results, `[[`, character(1), 4)
  )
  message(sprintf("Done: %d profiled, %d skipped, %d failed.",
                  sum(result$status == "profiled"),
                  sum(result$status == "skipped"),
                  sum(result$status == "failed")))
  invisible(result)
}

# Internal helpers ---------------------------------------------------------

# Sketch a reads file as sample `name` and profile it against `database`.
profile_reads <- function(reads, profile, database, name, threads, env_name,
                          quiet = FALSE) {
  sketch_dir <- tempfile("sylph")
  on.exit(unlink(sketch_dir, recursive = TRUE), add = TRUE)
  threads <- as.character(threads)

  status <- run_conda_logged(c(
    "run", "--no-capture-output", "-n", env_name,
    "sylph", "sketch", "-t", threads, "-r", reads, "-S", name,
    "-d", sketch_dir
  ), quiet = quiet)
  sketch <- file.path(sketch_dir, paste0(name, ".sylsp"))
  if (status != 0 || !file.exists(sketch)) {
    step_error("sylph sketch", status)
  }

  status <- run_conda_logged(c(
    "run", "--no-capture-output", "-n", env_name,
    "sylph", "profile", "-t", threads, "-d", database, "-o", profile, sketch
  ), quiet = quiet)
  if (status != 0 || !file.exists(profile)) {
    step_error("sylph profile", status)
  }
  invisible(profile)
}
