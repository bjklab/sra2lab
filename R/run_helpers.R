# Internal helpers shared by smash_runs() and sylph_runs() ------------------

# Validate a runs table; returns its run accessions.
check_runs <- function(runs) {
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
  accessions
}

check_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1 || is.na(x)) {
    stop("`", name, "` must be TRUE or FALSE.", call. = FALSE)
  }
  invisible(x)
}

check_env <- function(env_name, setup) {
  if (!conda_env_exists(env_name)) {
    stop("Conda environment '", env_name, "' does not exist. Create it with ",
         setup, ".", call. = FALSE)
  }
  invisible(env_name)
}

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
