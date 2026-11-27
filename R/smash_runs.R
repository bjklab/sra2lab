#' Sketch SRA runs with sourmash, one run at a time
#'
#' Downloads each SRA run in `runs`, sketches it with `sourmash sketch dna`,
#' and deletes the reads before moving on, so that only one run's reads are
#' ever stored locally. `runs` is typically the output of
#' [get_bioproject_runs()], or a filtered version of it.
#'
#' The runs are processed in order with [purrr::pmap()]. For each run:
#' \enumerate{
#'   \item The reads are downloaded with
#'     `fasterq-dump --split-spot --skip-technical --stdout` (in `sra_env`)
#'     and compressed into a single file, `working_file`. `--split-spot`
#'     writes both reads of a paired-end spot to the same file;
#'     `--skip-technical` leaves out technical reads such as barcodes.
#'     `working_file` is overwritten for each run.
#'   \item `working_file` is sketched with
#'     `sourmash sketch dna -p k=<k>,scaled=<scaled>,<method>,seed=<seed>`
#'     (in `smash_env`). The signature is named after the run accession.
#'   \item The signature is written to `<outdir>/smash_<run_accession>.sig`.
#' }
#' When all runs are done, `working_file` is deleted. It is also deleted if
#' the function stops early, for example on an error or interrupt.
#'
#' `fasterq-dump` and `sourmash` print progress to the console as they run.
#' With `quiet = TRUE` that output is hidden; if a step fails, its last lines
#' are included in the failure message. The one-line progress messages from
#' `smash_runs()` itself (e.g. `[3/120] SRR...: downloading ...`) are shown
#' either way, and can be hidden with [suppressMessages()].
#'
#' A run that fails to download or sketch is reported with a warning and
#' recorded in the result; the remaining runs are still processed. Runs whose
#' signature file already exists are skipped unless `overwrite = TRUE`, so an
#' interrupted job can be restarted with the same call.
#'
#' @param runs A data frame with a `run_accession` column (SRR, ERR or DRR
#'   accessions), such as the output of [get_bioproject_runs()].
#' @param k k-mer size(s) for the sketch. Several values (e.g. `c(21, 31)`)
#'   give one sketch per k-mer size in the same signature file.
#' @param scaled Scaled value for the FracMinHash sketch.
#' @param method `"abund"` to track k-mer abundance or `"noabund"` not to.
#' @param seed Hash seed for the sketch.
#' @param outdir Directory for the signature files. Created if needed.
#' @param working_file Path of the temporary reads file.
#' @param threads Number of threads for `fasterq-dump`.
#' @param quiet If `TRUE`, hide the console output of `fasterq-dump` and
#'   `sourmash`. Defaults to `FALSE`.
#' @param overwrite If `TRUE`, sketch runs whose signature file already exists
#'   again. If `FALSE` (the default), skip them.
#' @param sra_env Conda environment with the SRA Toolkit (see
#'   [setup_conda_sra()]).
#' @param smash_env Conda environment with sourmash (see
#'   [setup_conda_sourmash()]).
#'
#' @return A tibble with one row per run, invisibly, with columns
#'   `run_accession`, `signature` (path to the signature file), and `status`
#'   (`"sketched"`, `"skipped"` or `"failed"`) and `message` (why a run
#'   failed, otherwise `NA`).
#' @seealso [get_bioproject_runs()] to list the runs in a BioProject.
#' @export
#' @examples
#' \dontrun{
#' runs <- get_bioproject_runs("PRJNA123456")
#' smash_runs(runs[runs$library_strategy == "WGS", ])
#'
#' # several k-mer sizes, without abundance
#' smash_runs(runs, k = c(21, 31, 51), method = "noabund")
#' }
smash_runs <- function(runs, k = 31, scaled = 1000,
                       method = c("abund", "noabund"), seed = 42,
                       outdir = file.path("data", "smash"),
                       working_file = "working_data.fastq.gz",
                       threads = 6, quiet = FALSE, overwrite = FALSE,
                       sra_env = "sra_env", smash_env = "smash_env") {
  method <- match.arg(method)
  if (!is.logical(quiet) || length(quiet) != 1 || is.na(quiet)) {
    stop("`quiet` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.data.frame(runs) || !"run_accession" %in% names(runs)) {
    stop("`runs` must be a data frame with a `run_accession` column, ",
         "such as the output of get_bioproject_runs().", call. = FALSE)
  }
  accessions <- as.character(runs$run_accession)
  bad <- is.na(accessions) | !grepl("^[SED]RR[0-9]+$", accessions)
  if (any(bad)) {
    stop("Not SRA run accessions: ",
         paste(utils::head(unique(accessions[bad]), 5), collapse = ", "),
         call. = FALSE)
  }
  check_whole_numbers(k, "k")
  check_whole_numbers(scaled, "scaled", single = TRUE)
  check_whole_numbers(seed, "seed", single = TRUE, min = 0)
  check_whole_numbers(threads, "threads", single = TRUE)

  for (env in c(sra_env, smash_env)) {
    if (!conda_env_exists(env)) {
      stop("Conda environment '", env, "' does not exist. Create it with ",
           if (identical(env, sra_env)) "setup_conda_sra()" else
             "setup_conda_sourmash()",
           ".", call. = FALSE)
    }
  }

  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(working_file), add = TRUE)

  params <- paste(c(paste0("k=", format(k, scientific = FALSE)),
                    paste0("scaled=", format(scaled, scientific = FALSE)),
                    method,
                    paste0("seed=", format(seed, scientific = FALSE))),
                  collapse = ",")
  n <- length(accessions)

  results <- purrr::pmap(
    list(index = seq_len(n), run_accession = accessions),
    function(index, run_accession) {
      signature <- file.path(outdir, paste0("smash_", run_accession, ".sig"))
      label <- sprintf("[%d/%d] %s", index, n, run_accession)
      if (file.exists(signature) && !isTRUE(overwrite)) {
        message(label, ": ", signature, " exists, skipping.")
        return(list(run_accession, signature, "skipped", NA_character_))
      }
      problem <- tryCatch({
        message(label, ": downloading ...")
        unlink(working_file)
        download_run(run_accession, working_file, threads, sra_env, quiet)
        message(label, ": sketching ...")
        sketch_reads(working_file, signature, params, run_accession,
                     smash_env, quiet)
        NA_character_
      }, error = function(e) conditionMessage(e))

      if (is.na(problem)) {
        message(label, ": wrote ", signature)
        list(run_accession, signature, "sketched", NA_character_)
      } else {
        unlink(signature)
        warning(label, ": ", problem, call. = FALSE)
        list(run_accession, NA_character_, "failed", problem)
      }
    }
  )

  result <- tibble::tibble(
    run_accession = accessions,
    signature = vapply(results, `[[`, character(1), 2),
    status = vapply(results, `[[`, character(1), 3),
    message = vapply(results, `[[`, character(1), 4)
  )
  message(sprintf("Done: %d sketched, %d skipped, %d failed.",
                  sum(result$status == "sketched"),
                  sum(result$status == "skipped"),
                  sum(result$status == "failed")))
  invisible(result)
}

# Internal helpers ---------------------------------------------------------

check_whole_numbers <- function(x, name, single = FALSE, min = 1) {
  ok <- is.numeric(x) && length(x) >= 1 && !anyNA(x) &&
    all(x == round(x)) && all(x >= min) && (!single || length(x) == 1)
  if (!ok) {
    stop("`", name, "` must be ", if (single) "a whole number" else
           "whole numbers", " >= ", min, ".", call. = FALSE)
  }
  invisible(x)
}

# Run a conda command, sending its console output to a temporary log when
# `quiet`. Returns the exit status, with the log's last lines (if any) in
# the "log_tail" attribute.
run_conda_logged <- function(args, quiet = FALSE) {
  if (!isTRUE(quiet)) return(run_conda(args))
  logs <- c(tempfile(fileext = ".out"), tempfile(fileext = ".err"))
  on.exit(unlink(logs), add = TRUE)
  status <- run_conda(args, stdout = logs[[1]], stderr = logs[[2]])
  lines <- unlist(lapply(logs[file.exists(logs)], readLines, warn = FALSE))
  # sourmash redraws its progress line with carriage returns / ANSI codes
  lines <- trimws(gsub("\033\\[[0-9;]*[A-Za-z]|.*\r", "", lines))
  attr(status, "log_tail") <- utils::tail(lines[nzchar(lines)], 5)
  status
}

# Error message for a failed step, with the log's last lines when quiet.
step_error <- function(step, status) {
  tail_lines <- attr(status, "log_tail")
  stop(step, " failed (exit status ", as.integer(status), ").",
       if (length(tail_lines)) paste0(" Last output:\n",
                                      paste(tail_lines, collapse = "\n")),
       call. = FALSE)
}

# Download one run's reads into a single gzipped FASTQ file.
download_run <- function(run_accession, path, threads, env_name,
                         quiet = FALSE) {
  # bash for `pipefail`, so a failed download is not hidden by gzip.
  script <- paste(
    "set -o pipefail;",
    "fasterq-dump --split-spot --skip-technical --stdout",
    "--threads \"$3\" \"$1\" </dev/null | gzip -c > \"$2\""
  )
  status <- run_conda_logged(c(
    "run", "--no-capture-output", "-n", env_name,
    "bash", "-c", script, "bash", run_accession, path, as.character(threads)
  ), quiet = quiet)
  if (status != 0 || !file.exists(path) || file.size(path) <= 20) {
    step_error("fasterq-dump", status)
  }
  invisible(path)
}

# Sketch a reads file into a sourmash signature named after the run.
sketch_reads <- function(reads, signature, params, name, env_name,
                         quiet = FALSE) {
  status <- run_conda_logged(c(
    "run", "--no-capture-output", "-n", env_name,
    "sourmash", "sketch", "dna", "-p", params,
    "--name", name, "-o", signature, reads
  ), quiet = quiet)
  if (status != 0 || !file.exists(signature)) {
    step_error("sourmash sketch", status)
  }
  invisible(signature)
}
