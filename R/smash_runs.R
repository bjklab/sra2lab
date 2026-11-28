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
#'   \item Each combination of `k`, `scaled` and `method` gets its own
#'     signature file,
#'     `<outdir>/<run_accession>_k<k>_scale<scaled>_seed<seed>_<method>.sig`,
#'     e.g. `data/smash/SRR123456_k31_scale1000_seed42_abund.sig`. So
#'     `k = c(21, 31)` with `scaled = c(1000, 100)` gives four files per run.
#'     With several combinations, the reads are still sketched in a single
#'     pass, with one `-p` per combination; the sketches are then split into
#'     their files with sourmash's Python API. Because the file name records
#'     the sketch parameters, sketches of the same run with different
#'     parameters can sit side by side in `outdir`.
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
#' recorded in the result; the remaining runs are still processed. Signature
#' files that already exist (for the same run and parameters) are skipped
#' unless `overwrite = TRUE`, so an interrupted job can be restarted with the
#' same call. A run is downloaded only if at least one of its signature files
#' still needs sketching, and then only the missing combinations are
#' sketched.
#'
#' @param runs A data frame with a `run_accession` column (SRR, ERR or DRR
#'   accessions), such as the output of [get_bioproject_runs()].
#' @param k k-mer size(s) for the sketch, e.g. `31` or `c(21, 31, 51)`.
#' @param scaled Scaled value(s) for the FracMinHash sketch, e.g. `1000` or
#'   `c(1000, 100)`.
#' @param method `"abund"` to track k-mer abundance, `"noabund"` not to, or
#'   `c("abund", "noabund")` for both. Defaults to `"abund"`.
#' @param seed Hash seed for the sketch. Only a single seed is allowed.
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
#' @return A tibble with one row per run and combination of `k`, `scaled`
#'   and `method`, invisibly, with columns `run_accession`, `k`, `scaled`,
#'   `method`, `signature` (path to the signature file, `NA` if it failed),
#'   `status` (`"sketched"`, `"skipped"` or `"failed"`) and `message` (why it
#'   failed, otherwise `NA`).
#' @seealso [get_bioproject_runs()] to list the runs in a BioProject.
#' @export
#' @examples
#' \dontrun{
#' runs <- get_bioproject_runs("PRJNA123456")
#' smash_runs(runs[runs$library_strategy == "WGS", ])
#'
#' # several k-mer sizes, without abundance: one file per run and k, e.g.
#' # data/smash/SRR123456_k21_scale1000_seed42_noabund.sig
#' smash_runs(runs, k = c(21, 31, 51), method = "noabund")
#'
#' # 2 k-mer sizes x 2 scaled values x 2 methods = 8 files per run
#' smash_runs(runs, k = c(21, 31), scaled = c(1000, 100),
#'            method = c("abund", "noabund"))
#' }
smash_runs <- function(runs, k = 31, scaled = 1000,
                       method = "abund", seed = 42,
                       outdir = file.path("data", "smash"),
                       working_file = "working_data.fastq.gz",
                       threads = 6, quiet = FALSE, overwrite = FALSE,
                       sra_env = "sra_env", smash_env = "smash_env") {
  if (!is.character(method) || length(method) == 0 ||
      anyNA(method) || !all(method %in% c("abund", "noabund"))) {
    stop("`method` must be \"abund\", \"noabund\" or both.", call. = FALSE)
  }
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
  check_whole_numbers(scaled, "scaled")
  if (length(seed) != 1) {
    stop("`seed` must be a single value; only one seed is allowed.",
         call. = FALSE)
  }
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

  # every combination of the sketch parameters, k varying slowest
  combos <- expand.grid(method = unique(method), scaled = unique(scaled),
                        k = unique(k), stringsAsFactors = FALSE,
                        KEEP.OUT.ATTRS = FALSE)[, c("k", "scaled", "method")]
  suffixes <- signature_suffix(combos$k, combos$scaled, seed, combos$method)
  n <- length(accessions)

  results <- purrr::pmap(
    list(index = seq_len(n), run_accession = accessions),
    function(index, run_accession) {
      signatures <- file.path(outdir, paste0(run_accession, suffixes))
      label <- sprintf("[%d/%d] %s", index, n, run_accession)
      todo <- isTRUE(overwrite) | !file.exists(signatures)
      rows <- function(status, message = NA_character_) {
        tibble::tibble(run_accession = run_accession, k = combos$k,
                       scaled = combos$scaled, method = combos$method,
                       signature = signatures, status = status,
                       message = message)
      }
      if (!any(todo)) {
        message(label, ": ", paste(signatures, collapse = ", "),
                if (length(signatures) > 1) " exist" else " exists",
                ", skipping.")
        return(rows("skipped"))
      }
      problem <- tryCatch({
        message(label, ": downloading ...")
        unlink(working_file)
        download_run(run_accession, working_file, threads, sra_env, quiet)
        message(label, ": sketching ...")
        sketch_reads(working_file, signatures[todo], combos[todo, ], seed,
                     run_accession, smash_env, quiet)
        NA_character_
      }, error = function(e) conditionMessage(e))

      out <- rows(ifelse(todo, "sketched", "skipped"))
      if (is.na(problem)) {
        message(label, ": wrote ", paste(signatures[todo], collapse = ", "))
      } else {
        unlink(signatures[todo])
        warning(label, ": ", problem, call. = FALSE)
        out$signature[todo] <- NA_character_
        out$status[todo] <- "failed"
        out$message[todo] <- problem
      }
      out
    }
  )

  result <- if (n == 0) {
    tibble::tibble(run_accession = character(), k = numeric(),
                   scaled = numeric(), method = character(),
                   signature = character(), status = character(),
                   message = character())
  } else {
    do.call(rbind, results)
  }
  message(sprintf("Done: %d sketched, %d skipped, %d failed.",
                  sum(result$status == "sketched"),
                  sum(result$status == "skipped"),
                  sum(result$status == "failed")))
  invisible(result)
}

# Internal helpers ---------------------------------------------------------

# File name ending recording the sketch parameters, e.g.
# "_k31_scale1000_seed42_abund.sig"; vectorised over k, scaled and method.
signature_suffix <- function(k, scaled, seed, method) {
  num <- function(x) format(x, scientific = FALSE, trim = TRUE)
  paste0("_k", num(k), "_scale", num(scaled),
         "_seed", num(seed), "_", method, ".sig")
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

# Sketch a reads file into one sourmash signature file per row of `combos`
# (columns k, scaled, method), each named after the run. The reads are read
# once: with several combinations, all are sketched into a temporary file
# (one `-p` each), which split_signatures() then splits.
sketch_reads <- function(reads, signatures, combos, seed, name, env_name,
                         quiet = FALSE) {
  num <- function(x) format(x, scientific = FALSE, trim = TRUE)
  params <- paste0("k=", num(combos$k), ",scaled=", num(combos$scaled), ",",
                   combos$method, ",seed=", num(seed))
  single <- length(signatures) == 1
  combined <- if (single) signatures else
    tempfile("sketch", tmpdir = dirname(signatures[[1]]), fileext = ".sig")
  if (!single) on.exit(unlink(combined), add = TRUE)

  status <- run_conda_logged(c(
    "run", "--no-capture-output", "-n", env_name,
    "sourmash", "sketch", "dna", as.vector(rbind("-p", params)),
    "--name", name, "-o", combined, reads
  ), quiet = quiet)
  if (status != 0 || !file.exists(combined)) {
    step_error("sourmash sketch", status)
  }
  if (!single) {
    split_signatures(combined, signatures, combos, env_name, quiet)
  }
  invisible(signatures)
}

# Write each sketch in `combined` matching a row of `combos` to its file.
split_signatures <- function(combined, signatures, combos, env_name,
                             quiet = FALSE) {
  status <- run_conda_logged(c(
    "run", "--no-capture-output", "-n", env_name,
    "python", "-c", split_script, combined,
    as.vector(rbind(format(combos$k, scientific = FALSE, trim = TRUE),
                    format(combos$scaled, scientific = FALSE, trim = TRUE),
                    combos$method, signatures))
  ), quiet = quiet)
  if (status != 0 || !all(file.exists(signatures))) {
    step_error("Splitting the sourmash sketches", status)
  }
  invisible(signatures)
}

# argv: <combined.sig> then (k, scaled, method, output) for each file.
split_script <- paste(
  "import sys",
  "from sourmash import load_file_as_signatures",
  "from sourmash.sourmash_args import SaveSignaturesToLocation",
  "sigs = list(load_file_as_signatures(sys.argv[1]))",
  "args = sys.argv[2:]",
  "for i in range(0, len(args), 4):",
  "    k, scaled, method, out = int(args[i]), int(args[i + 1]), args[i + 2], args[i + 3]",
  "    hits = [s for s in sigs if s.minhash.ksize == k and",
  "            s.minhash.scaled == scaled and",
  "            s.minhash.track_abundance == (method == 'abund')]",
  "    if len(hits) != 1:",
  "        sys.exit('expected 1 sketch with k=%d, scaled=%d, %s; found %d' %",
  "                 (k, scaled, method, len(hits)))",
  "    with SaveSignaturesToLocation(out) as save:",
  "        save.add(hits[0])",
  sep = "\n"
)
