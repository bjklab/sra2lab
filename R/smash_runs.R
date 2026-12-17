#' Sketch SRA runs with sourmash, one run at a time
#'
#' Downloads each SRA run in `runs`, sketches it with `sourmash sketch dna`,
#' and deletes the reads before moving on, so that only one run's reads are
#' ever stored locally. `runs` is typically the output of
#' [get_bioproject_runs()], or a filtered version of it.
#'
#' The runs are processed in order with [purrr::pmap()]. For each run:
#' \enumerate{
#'   \item The run is downloaded with `prefetch --max-size u` (in
#'     `sra_env`) into a folder next to `working_file` (`working_data_sra`
#'     for the default `working_file`). Its reads are then extracted with
#'     `fasterq-dump --split-spot --skip-technical --stdout` into a single
#'     file, `working_file`. `--split-spot` writes both reads of a
#'     paired-end spot to the same file; `--skip-technical` leaves out
#'     technical reads such as barcodes. If `working_file` ends in `.gz`
#'     (the default), the reads are compressed as they are extracted, with
#'     `pigz -1` on `threads` threads, or with `gzip -1` if pigz is not
#'     installed in `sra_env` (see [setup_conda_sra()]); otherwise they are
#'     written as plain FASTQ. The folder, which also holds
#'     `fasterq-dump`'s temporary files, is deleted once the reads are
#'     extracted (but kept if the download or extraction fails; see
#'     "Retries and resumed downloads"). `working_file` is overwritten for
#'     each run.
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
#' While a run's reads are extracted, the disk holds the downloaded run,
#' `fasterq-dump`'s temporary files (several times the size of the download)
#' and `working_file`, so put `working_file` where there is room for all
#' three; on WSL2, keep it in the Linux file system (e.g. under `~`) rather
#' than on a Windows drive under `/mnt/`, which is much slower. A plain
#' `working_file` (e.g. `"working_data.fastq"`) skips compression, which is
#' faster but makes `working_file` several times larger.
#'
#' `prefetch`, `fasterq-dump` and `sourmash` print progress to the console as
#' they run. With `quiet = TRUE` that output is hidden; if a step fails, its
#' last lines are included in the failure message. The one-line progress
#' messages from `smash_runs()` itself are shown either way, and can be
#' hidden with [suppressMessages()]. They name each step, for example:
#' \preformatted{
#' [3/120] SRR123456: downloading (prefetch) ...
#' [3/120] SRR123456: extracting and compressing reads (fasterq-dump) ...
#' [3/120] SRR123456: sketching ...
#' }
#'
#' A run that fails to download or sketch is tried again (see "Retries and
#' resumed downloads"); if it still fails, it is reported with a warning and
#' recorded in the result, and the remaining runs are still processed.
#'
#' @section Retries and resumed downloads:
#' A run that fails, for example because the connection dropped or NCBI was
#' busy, is tried again up to `retries` times (2 by default) before it is
#' recorded as failed, after a wait of `retry_wait` seconds (30 by default)
#' that doubles with each retry, so the default waits are 30 seconds and 1
#' minute. A retry redoes only what failed: if the reads were downloaded
#' and extracted but a tool failed, the same reads are used again.
#'
#' If a run's download or extraction fails, or the function is interrupted
#' during it, the run's download (finished or partial) is kept in the
#' folder next to `working_file`, instead of being deleted. The next attempt
#' at that run, whether a retry or the same call run again later, resumes
#' the download where it stopped instead of starting again. Only one run's
#' download is kept: it is deleted when another run is downloaded, or once
#' its own reads are extracted. To get the space back without retrying,
#' delete the folder (`working_data_sra` for the default `working_file`).
#'
#' Run the same call again to retry the runs that still failed: runs whose
#' outputs exist are skipped.
#' Each failure is also reported straight away, with a
#' `[3/120] SRR...: FAILED: <reason>` message, since R shows warnings only
#' once the whole call has finished; the reason is kept in the result's
#' `message` column.
#' Signature
#' files that already exist (for the same run and parameters) are skipped
#' unless `overwrite = TRUE`, so an interrupted job can be restarted with the
#' same call. A run is downloaded only if at least one of its signature files
#' still needs sketching, and then only the missing combinations are
#' sketched.
#'
#' Only finished outputs are skipped. While an output is being made, a hidden,
#' empty marker file sits beside it (e.g.
#' `.SRR123456_k31_scale1000_seed42_abund.sig.incomplete`), removed once the
#' output is written. If R is interrupted (e.g. with Esc or Ctrl-C), the
#' unfinished outputs and their markers are removed before it stops; if R is
#' killed or the computer crashes, the marker stays, and the next call makes
#' that output again instead of skipping it.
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
#' @param working_file Path of the temporary reads file. If it ends in `.gz`
#'   (the default), the reads are compressed; otherwise (e.g.
#'   `"working_data.fastq"`), they are written as plain FASTQ, which is
#'   faster but takes several times the disk space.
#' @param threads Number of threads for `fasterq-dump` and `pigz`.
#' @param quiet If `TRUE`, hide the console output of `prefetch`,
#'   `fasterq-dump` and `sourmash`. Defaults to `FALSE`.
#' @param overwrite If `TRUE`, sketch runs whose signature file already exists
#'   again. If `FALSE` (the default), skip them.
#' @param retries How many more times to try a run that fails before
#'   recording it as failed (default 2; 0 for no retries). See "Retries and
#'   resumed downloads".
#' @param retry_wait Seconds to wait before the first retry of a run
#'   (default 30); each later retry waits twice as long as the one before.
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
#' @seealso [get_bioproject_runs()] to list the runs in a BioProject, and
#'   [smash_local()] for local paired-end reads.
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
                       retries = 2, retry_wait = 30,
                       sra_env = "sra_env", smash_env = "smash_env") {
  check_sketch_args(k, scaled, method, seed)
  check_flag(quiet, "quiet")
  check_retries(retries, retry_wait)
  accessions <- check_runs(runs)
  check_whole_numbers(threads, "threads", single = TRUE)

  check_env(sra_env, "setup_conda_sra()")
  check_env(smash_env, "setup_conda_sourmash()")

  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(working_file), add = TRUE)

  combos <- sketch_combos(k, scaled, method)
  result <- process_samples(
    accessions, "run_accession", combos,
    outputs = sketch_outputs(outdir, combos, seed),
    get_reads = sra_reads(working_file, threads, sra_env, quiet),
    work = sketch_work(combos, seed, smash_env, quiet),
    output_col = "signature", done = "sketched", overwrite = overwrite,
    retries = retries, retry_wait = retry_wait
  )
  invisible(result)
}

# Internal helpers ---------------------------------------------------------

check_sketch_args <- function(k, scaled, method, seed) {
  if (!is.character(method) || length(method) == 0 ||
      anyNA(method) || !all(method %in% c("abund", "noabund"))) {
    stop("`method` must be \"abund\", \"noabund\" or both.", call. = FALSE)
  }
  check_whole_numbers(k, "k")
  check_whole_numbers(scaled, "scaled")
  if (length(seed) != 1) {
    stop("`seed` must be a single value; only one seed is allowed.",
         call. = FALSE)
  }
  check_whole_numbers(seed, "seed", single = TRUE, min = 0)
}

# Every combination of the sketch parameters, k varying slowest.
sketch_combos <- function(k, scaled, method) {
  expand.grid(method = unique(method), scaled = unique(scaled),
              k = unique(k), stringsAsFactors = FALSE,
              KEEP.OUT.ATTRS = FALSE)[, c("k", "scaled", "method")]
}

sketch_outputs <- function(outdir, combos, seed) {
  suffixes <- signature_suffix(combos$k, combos$scaled, seed, combos$method)
  function(id) file.path(outdir, paste0(id, suffixes))
}

sketch_work <- function(combos, seed, smash_env, quiet) {
  function(id, reads, todo, outs, label) {
    message(label, ": sketching ...")
    sketch_reads(reads, outs[todo], combos[todo, , drop = FALSE], seed, id,
                 smash_env, quiet)
  }
}

# File name ending recording the sketch parameters, e.g.
# "_k31_scale1000_seed42_abund.sig"; vectorised over k, scaled and method.
signature_suffix <- function(k, scaled, seed, method) {
  num <- function(x) format(x, scientific = FALSE, trim = TRUE)
  paste0("_k", num(k), "_scale", num(scaled),
         "_seed", num(seed), "_", method, ".sig")
}

# Sketch reads (one file, or several such as R1 and R2, which sourmash merges
# into one sketch because of --name) into one sourmash signature file per row
# of `combos` (columns k, scaled, method), each named `name`. The reads are read
# once: with several combinations, all are sketched into a temporary file
# (one `-p` each), which split_signatures() then splits.
sketch_reads <- function(reads, signatures, combos, seed, name, env_name,
                         quiet = FALSE) {
  sketch_to_files(signatures, combos, env_name, quiet, function(combined) {
    status <- run_conda_logged(c(
      "run", "--no-capture-output", "-n", env_name,
      "sourmash", "sketch", "dna", sketch_params(combos, seed),
      "--name", name, "-o", combined, reads
    ), quiet = quiet)
    list(status = status, step = "sourmash sketch")
  })
}

# sourmash sketch's `-p` options, one per row of `combos`.
sketch_params <- function(combos, seed) {
  num <- function(x) format(x, scientific = FALSE, trim = TRUE)
  params <- paste0("k=", num(combos$k), ",scaled=", num(combos$scaled), ",",
                   combos$method, ",seed=", num(seed))
  as.vector(rbind("-p", params))
}

# Run `sketch(combined)`, which sketches into the file `combined` and returns
# list(status, step), then put each sketch in its own file. With one output,
# `combined` is that output; with several, a temporary file that is split
# by split_signatures().
sketch_to_files <- function(signatures, combos, env_name, quiet, sketch) {
  single <- length(signatures) == 1
  combined <- if (single) signatures else
    tempfile("sketch", tmpdir = dirname(signatures[[1]]), fileext = ".sig")
  if (!single) on.exit(unlink(combined), add = TRUE)

  res <- sketch(combined)
  if (res$status != 0 || !file.exists(combined)) {
    step_error(res$step, res$status)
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
