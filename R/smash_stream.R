#' Sketch SRA runs with sourmash, streaming the reads
#'
#' `smash_stream()` is [smash_runs()] without the download: instead of saving
#' each run's reads to a file and then sketching it, it streams the reads
#' from NCBI with `fastq-dump -Z` straight into `sourmash sketch dna`, so no
#' reads are ever written to disk. It takes the same arguments as
#' [smash_runs()] (apart from `working_file` and `threads`), writes the same
#' signature files, and returns the same result, so the two can be used
#' interchangeably, and each skips signatures the other has made.
#'
#' The runs are processed in order with [purrr::pmap()]. For each run, the
#' reads are streamed with
#' `fastq-dump -Z --split-spot --skip-technical <run_accession>` (in
#' `sra_env`), and piped to
#' `sourmash sketch dna -p k=<k>,scaled=<scaled>,<method>,seed=<seed> -`
#' (in `smash_env`). `-Z` writes the reads to standard output;
#' `--split-spot` writes both reads of a paired-end spot, one after the
#' other; and `--skip-technical` leaves out technical reads such as barcodes,
#' as in [smash_runs()]. The signature is named after the run accession, and
#' each combination of `k`, `scaled` and `method` gets its own signature file,
#' `<outdir>/<run_accession>_k<k>_scale<scaled>_seed<seed>_<method>.sig`, as
#' in [smash_runs()].
#'
#' Streaming saves disk space and the time spent writing and re-reading a
#' reads file, but `fastq-dump` is single-threaded, so it can be slower than
#' `fasterq-dump` for large runs; which is faster depends on your connection
#' and disk. If the stream is cut off (for example, by a network error), the
#' pipeline fails, rather than leaving a sketch of part of the run, and the
#' run is recorded as `"failed"` (see "Internet connection" below).
#'
#' As in [smash_runs()], a run that fails is reported with a warning and
#' recorded in the result, while the remaining runs are still processed;
#' signature files that already exist are skipped unless `overwrite = TRUE`
#' (outputs left unfinished by an interrupted, killed or crashed R session are
#' made again); and `quiet = TRUE` hides the console output of `fastq-dump`
#' and `sourmash`.
#'
#' @inheritSection sylph_stream Internet connection
#' @inheritParams smash_runs
#' @inheritParams sylph_stream
#' @param quiet If `TRUE`, hide the console output of `fastq-dump` and
#'   `sourmash`. Defaults to `FALSE`.
#'
#' @return A tibble with one row per run and combination of `k`, `scaled`
#'   and `method`, invisibly, as returned by [smash_runs()].
#' @seealso [smash_runs()], which downloads each run with `fasterq-dump`
#'   before sketching it, and [sylph_stream()], [funprofiler_stream()] and
#'   [rgi_stream()].
#' @export
#' @examples
#' \dontrun{
#' runs <- get_bioproject_runs("PRJNA123456")
#' smash_stream(runs[runs$library_strategy == "WGS", ])
#'
#' # 2 k-mer sizes x 2 scaled values = 4 files per run, from one stream
#' smash_stream(runs, k = c(21, 31), scaled = c(1000, 100))
#' }
smash_stream <- function(runs, k = 31, scaled = 1000,
                         method = "abund", seed = 42,
                         outdir = file.path("data", "smash"),
                         quiet = FALSE, overwrite = FALSE,
                         retries = 2, retry_wait = 30, stall_timeout = 300,
                         sra_env = "sra_env", smash_env = "smash_env") {
  check_sketch_args(k, scaled, method, seed)
  check_flag(quiet, "quiet")
  check_retries(retries, retry_wait)
  check_stall_timeout(stall_timeout)
  accessions <- check_runs(runs)

  check_env(sra_env, "setup_conda_sra()")
  check_env(smash_env, "setup_conda_sourmash()")

  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

  combos <- sketch_combos(k, scaled, method)
  result <- process_samples(
    accessions, "run_accession", combos,
    outputs = sketch_outputs(outdir, combos, seed),
    # nothing to download: the reads are streamed by stream_work()
    get_reads = function(id, label) id,
    work = stream_work(combos, seed, sra_env, smash_env, quiet,
                       stall_timeout),
    output_col = "signature", done = "sketched", overwrite = overwrite,
    retries = retries, retry_wait = retry_wait
  )
  invisible(result)
}

# Internal helpers ---------------------------------------------------------

stream_work <- function(combos, seed, sra_env, smash_env, quiet,
                        stall_timeout = Inf) {
  function(id, reads, todo, outs, label) {
    message(label, ": streaming and sketching ...")
    stream_sketch(id, outs[todo], combos[todo, , drop = FALSE], seed,
                  sra_env, smash_env, quiet, stall_timeout)
  }
}

# Stream a run's reads with fastq-dump (in `sra_env`) into sourmash sketch
# (in `smash_env`), with one signature file per row of `combos`. bash runs
# the pipeline in `sra_env`, and starts sourmash with `conda run`; `pipefail`
# makes a failed or cut-off stream fail the pipeline, and the stall
# watchdog (see stall_watch_script) stops one that stalls.
stream_sketch <- function(run, signatures, combos, seed, sra_env, smash_env,
                          quiet = FALSE, stall_timeout = Inf) {
  script <- paste(
    "set -o pipefail",
    stall_watch_start,
    paste("fastq-dump -Z --split-spot --skip-technical \"$1\" </dev/null |",
          "\"$2\" run --no-capture-output -n \"$3\"",
          "sourmash sketch dna \"${@:5}\" --name \"$1\" -o \"$4\" -"),
    "status=$?",
    stall_watch_end,
    "exit \"$status\"",
    sep = "\n"
  )
  sketch_to_files(signatures, combos, smash_env, quiet, function(combined) {
    status <- with_stall_timeout(stall_timeout, run_conda_logged(c(
      "run", "--no-capture-output", "-n", sra_env,
      "bash", "-c", script, "bash", run, conda_bin(), smash_env, combined,
      sketch_params(combos, seed)
    ), quiet = quiet))
    list(status = status, step = "fastq-dump | sourmash sketch")
  })
}
