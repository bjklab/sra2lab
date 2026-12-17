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
#'   \item The run is downloaded with `prefetch` and its reads are
#'     extracted with `fasterq-dump --split-spot --skip-technical --stdout`
#'     (in `sra_env`) into a single file, `working_file`, compressed if it
#'     ends in `.gz`, as in [smash_runs()]. `working_file` is overwritten for
#'     each run.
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
#' See [smash_runs()] for the disk space the download needs, and for
#' skipping compression with a plain `working_file` such as
#' `"working_data.fastq"`.
#'
#' `prefetch`, `fasterq-dump` and `sylph` print progress to the console as
#' they run. With `quiet = TRUE` that output is hidden; if a step fails, its
#' last lines are included in the failure message. The one-line progress
#' messages from `sylph_runs()` itself are shown either way, and can be
#' hidden with [suppressMessages()].
#'
#' A run that fails to download, sketch or profile is reported with a warning
#' and recorded in the result; the remaining runs are still processed.
#' Each failure is also reported straight away, with a
#' `[3/120] SRR...: FAILED: <reason>` message, since R shows warnings only
#' once the whole call has finished; the reason is kept in the result's
#' `message` column.
#' Runs
#' whose profile already exists are skipped unless `overwrite = TRUE`, so an
#' interrupted job can be restarted with the same call. Profiles left
#' unfinished by an interrupted, killed or crashed R session are made again,
#' not skipped (see [smash_runs()]).
#'
#' @inheritSection smash_runs Retries and resumed downloads
#' @inheritParams smash_runs
#' @param database Path to a sylph database (`.syldb`, or a two-stage
#'   `.syl2db`), passed to `sylph profile` with `-d`. Defaults to
#'   `"../gtdb-r232-c200-dbv2.syl2db"`. Pre-built databases are listed at
#'   <https://sylph-docs.github.io/pre\%E2\%80\%90built-databases/>.
#' @param outdir Directory for the profile files. Created if needed.
#' @param threads Number of threads for `fasterq-dump`, `pigz`,
#'   `sylph sketch` and `sylph profile`.
#' @param quiet If `TRUE`, hide the console output of `prefetch`,
#'   `fasterq-dump` and `sylph`. Defaults to `FALSE`.
#' @param overwrite If `TRUE`, profile runs whose profile file already exists
#'   again. If `FALSE` (the default), skip them.
#' @param sylph_env Conda environment with sylph (see [setup_conda_sylph()]).
#'
#' @return A tibble with one row per run, invisibly, with columns
#'   `run_accession`, `profile` (path to the profile file, `NA` if it
#'   failed), `status` (`"profiled"`, `"skipped"` or `"failed"`) and
#'   `message` (why it failed, otherwise `NA`).
#' @seealso [get_bioproject_runs()] to list the runs in a BioProject,
#'   [smash_runs()] to sketch them with sourmash, and [sylph_local()] for
#'   local paired-end reads.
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
                       retries = 2, retry_wait = 30,
                       sra_env = "sra_env", sylph_env = "sylph_env") {
  check_flag(quiet, "quiet")
  check_retries(retries, retry_wait)
  accessions <- check_runs(runs)
  check_whole_numbers(threads, "threads", single = TRUE)
  check_database(database, "sylph database")
  check_env(sra_env, "setup_conda_sra()")
  check_env(sylph_env, "setup_conda_sylph()")

  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(working_file), add = TRUE)

  result <- process_samples(
    accessions, "run_accession", one_output(),
    outputs = sylph_outputs(outdir),
    get_reads = sra_reads(working_file, threads, sra_env, quiet),
    work = sylph_work(database, threads, sylph_env, quiet),
    output_col = "profile", done = "profiled", overwrite = overwrite,
    retries = retries, retry_wait = retry_wait
  )
  invisible(result)
}

# Internal helpers ---------------------------------------------------------

check_database <- function(database, what) {
  if (!is.character(database) || length(database) != 1 || is.na(database)) {
    stop("`database` must be the path to a ", what, ".", call. = FALSE)
  }
  if (!file.exists(database)) {
    stop(what, " not found: ", database, call. = FALSE)
  }
  invisible(database)
}

# One output per sample, with no parameter columns.
one_output <- function() data.frame(row.names = 1L)

sylph_outputs <- function(outdir) {
  function(id) file.path(outdir, paste0(id, "_profiling.tsv"))
}

sylph_work <- function(database, threads, sylph_env, quiet,
                       what = "profiling") {
  function(id, reads, todo, outs, label) {
    message(label, ": ", what, " ...")
    profile_reads(reads, outs, database, id, threads, sylph_env, quiet)
  }
}

# Sketch reads as sample `name` and profile it against `database`. `reads` is
# one file (single-end, or both mates in one file) or an R1 and R2 pair.
profile_reads <- function(reads, profile, database, name, threads, env_name,
                          quiet = FALSE) {
  sketch_dir <- tempfile("sylph")
  on.exit(unlink(sketch_dir, recursive = TRUE), add = TRUE)
  threads <- as.character(threads)
  paths <- reads_paths(reads)

  status <- run_tool(c(
    "sylph", "sketch", "-t", threads,
    if (length(paths) == 2) c("-1", paths[[1]], "-2", paths[[2]]) else
      c("-r", paths),
    "-S", name, "-d", sketch_dir
  ), env_name, reads, quiet = quiet)
  # <name>.sylsp, or <name>.paired.sylsp for an R1/R2 pair
  sketch <- list.files(sketch_dir, pattern = "\\.sylsp$", full.names = TRUE)
  if (status != 0 || length(sketch) != 1) {
    step_error(stream_step("sylph sketch", reads), status)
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
