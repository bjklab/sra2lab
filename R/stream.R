#' Profile SRA runs with sylph, streaming the reads
#'
#' `sylph_stream()` is [sylph_runs()] without the download: instead of saving
#' each run's reads to a file, it streams them from NCBI with
#' `fastq-dump -Z --split-spot --skip-technical` (in `sra_env`) straight into
#' `sylph sketch` (in `sylph_env`), and then profiles the sketch with
#' `sylph profile`, so no reads are ever written to disk. It takes the same
#' arguments as [sylph_runs()] (apart from `working_file`), writes the same
#' profile files (`<outdir>/<run_accession>_profiling.tsv`), and returns the
#' same result, and each skips profiles the other has made.
#'
#' The reads reach sylph through a named pipe (FIFO) in a temporary
#' directory, which sylph reads as if it were a reads file. See
#' [smash_stream()] for when streaming helps.
#'
#' @section Internet connection:
#' The reads are downloaded while the tool runs, so a `*_stream()` function
#' needs a steady internet connection for as long as each run is being
#' processed, and is more likely than the `*_runs()` functions to fail if the
#' connection is slow, drops out or is unreliable, or if NCBI is busy. A run
#' whose stream is cut off fails (`fastq-dump`'s exit status fails the step)
#' rather than being sketched, profiled or mapped from part of its reads.
#'
#' A connection can also stall without dropping, leaving `fastq-dump`
#' waiting for data that never comes. To stop such a stream instead of
#' waiting forever, a watchdog checks every few seconds whether `fastq-dump`
#' or the tool has done any work (used any CPU time); if neither has for
#' `stall_timeout` seconds (5 minutes by default), it stops them, and the
#' run fails with a message saying the stream stalled. A tool that is slow,
#' but working, is not stopped.
#'
#' A run that fails is streamed again up to `retries` times (2 by default),
#' after a wait of `retry_wait` seconds (30 by default) that doubles with
#' each retry. If it still fails, it is reported with a warning and recorded
#' as `"failed"`, and the remaining runs still go ahead. Run the same call
#' again to retry the failed runs; on an unreliable connection, the
#' `*_runs()` functions, which finish each download before processing it
#' and can resume a download that was cut off, may be the better choice.
#'
#' @inheritParams sylph_runs
#' @param stall_timeout Seconds without any progress after which a stream is
#'   treated as stalled and stopped (default 300, i.e. 5 minutes); `Inf`
#'   never stops a stream. See "Internet connection".
#' @param threads Number of threads for `sylph`.
#' @param quiet If `TRUE`, hide the console output of `fastq-dump` and
#'   `sylph`. Defaults to `FALSE`.
#' @return A tibble with one row per run, invisibly, as returned by
#'   [sylph_runs()].
#' @seealso [sylph_runs()], which downloads each run with `fasterq-dump`
#'   before profiling it, and [smash_stream()], [funprofiler_stream()] and
#'   [rgi_stream()].
#' @export
#' @examples
#' \dontrun{
#' runs <- get_bioproject_runs("PRJNA123456")
#' sylph_stream(runs, database = "../gtdb-r232-c200-dbv2.syl2db")
#' }
sylph_stream <- function(runs, database = "../gtdb-r232-c200-dbv2.syl2db",
                         outdir = file.path("data", "sylph"),
                         threads = 6, quiet = FALSE, overwrite = FALSE,
                         retries = 2, retry_wait = 30, stall_timeout = 300,
                         sra_env = "sra_env", sylph_env = "sylph_env") {
  check_flag(quiet, "quiet")
  check_retries(retries, retry_wait)
  check_stall_timeout(stall_timeout)
  accessions <- check_runs(runs)
  check_whole_numbers(threads, "threads", single = TRUE)
  check_database(database, "sylph database")
  check_env(sra_env, "setup_conda_sra()")
  check_env(sylph_env, "setup_conda_sylph()")

  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  result <- process_samples(
    accessions, "run_accession", one_output(),
    outputs = sylph_outputs(outdir),
    get_reads = stream_reads(sra_env, stall_timeout),
    work = sylph_work(database, threads, sylph_env, quiet,
                      what = "streaming and profiling"),
    output_col = "profile", done = "profiled", overwrite = overwrite,
    retries = retries, retry_wait = retry_wait
  )
  invisible(result)
}

#' Profile the KEGG Orthology groups of SRA runs, streaming the reads
#'
#' `funprofiler_stream()` is [funprofiler_runs()] without the download:
#' instead of saving each run's reads to a file, it streams them from NCBI
#' with `fastq-dump -Z --split-spot --skip-technical` (in `sra_env`) straight
#' into `funcprofiler` (in `funprofiler_env`), so no reads are ever written
#' to disk. It takes the same arguments as [funprofiler_runs()] (apart from
#' `working_file` and `threads`), checks the KO database in the same way,
#' writes the same profile files
#' (`<outdir>/<run_accession>_k<k>_scale<scaled>_ko_profiles.csv`), and
#' returns the same result, and each skips profiles the other has made.
#'
#' The reads reach `funcprofiler` through a named pipe (FIFO) in a temporary
#' directory, which it reads as if it were a reads file. A stream can only
#' be read once, so with several combinations of `k` and `scaled`, each run
#' is streamed once per combination. See [smash_stream()] for when streaming
#' helps.
#'
#' @inheritSection sylph_stream Internet connection
#' @inheritParams funprofiler_runs
#' @inheritParams sylph_stream
#' @param quiet If `TRUE`, hide the console output of `fastq-dump` and
#'   `funcprofiler`. Defaults to `FALSE`.
#' @return A tibble with one row per run and combination of `k` and
#'   `scaled`, invisibly, as returned by [funprofiler_runs()].
#' @seealso [funprofiler_runs()], which downloads each run with
#'   `fasterq-dump` before profiling it, and [smash_stream()],
#'   [sylph_stream()] and [rgi_stream()].
#' @export
#' @examples
#' \dontrun{
#' runs <- get_bioproject_runs("PRJNA123456")
#' funprofiler_stream(runs, database = "../KOs_sketched_scaled_1000.sig.zip")
#' }
funprofiler_stream <- function(runs,
                               database =
                                 "../KOs_sketched_scaled_1000.sig.zip",
                               k = 11, scaled = 1000, threshold_bp = 1000,
                               outdir = file.path("data", "funprofiler"),
                               quiet = FALSE, overwrite = FALSE,
                               retries = 2, retry_wait = 30,
                               stall_timeout = 300,
                               sra_env = "sra_env",
                               funprofiler_env = "funprofiler_env") {
  check_flag(quiet, "quiet")
  check_retries(retries, retry_wait)
  check_stall_timeout(stall_timeout)
  accessions <- check_runs(runs)
  check_ko_args(k, scaled, threshold_bp)
  check_database(database, "KO database")
  check_env(sra_env, "setup_conda_sra()")
  check_env(funprofiler_env, "setup_conda_funprofiler()")
  check_ko_database(database, k, scaled, funprofiler_env)

  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  combos <- ko_combos(k, scaled)
  result <- process_samples(
    accessions, "run_accession", combos,
    outputs = ko_outputs(outdir, combos),
    get_reads = stream_reads(sra_env, stall_timeout),
    work = ko_work(combos, database, threshold_bp, funprofiler_env, quiet,
                   what = "streaming and profiling"),
    output_col = "profile", done = "profiled", overwrite = overwrite,
    retries = retries, retry_wait = retry_wait
  )
  invisible(result)
}

#' Find antibiotic resistance genes in SRA runs with RGI, streaming the reads
#'
#' `rgi_stream()` is [rgi_runs()] without the download: instead of saving
#' each run's reads to a file, it streams them from NCBI with
#' `fastq-dump -Z --split-spot --skip-technical` (in `sra_env`) straight into
#' `rgi bwt` (in `rgi_env`), so no reads are ever written to disk. It takes
#' the same arguments as [rgi_runs()] (apart from `working_file`), checks the
#' CARD data in `card_db` in the same way, writes the same outputs
#' (`<outdir>/<run_accession>_<aligner>[_wildcard][_other_models].<output>`),
#' and returns the same result, and each skips outputs the other has made.
#' As with [rgi_runs()], the results are read-level: see [rgi_runs()] for
#' how CARD's data must be loaded first, and for what the results can and
#' cannot tell you.
#'
#' The reads reach RGI through a named pipe (FIFO) in a temporary directory,
#' which `rgi bwt` reads as if it were a reads file; both reads of each
#' paired-end spot are streamed one after the other, as in [rgi_runs()]. A
#' stream can only be read once, so with several aligners, each run is
#' streamed once per aligner. See [smash_stream()] for when streaming helps.
#'
#' Streaming saves the space the reads would take, but not the space RGI
#' needs while it works: its aligner writes temporary alignment files next
#' to the outputs in `outdir`, which can be several times the size of the
#' run's compressed reads (about 1.4 GB for a 378 MB run), and which RGI
#' deletes when it finishes.
#'
#' The read counts in a gene's "Mapped Reads with Flanking Sequence" column
#' (and so "All Mapped Reads") can differ by a few reads between runs of
#' `rgi bwt` on the same reads, streamed or not; the genes found and their
#' "Completely Mapped Reads" do not.
#'
#' @inheritSection sylph_stream Internet connection
#' @inheritParams rgi_runs
#' @inheritParams sylph_stream
#' @param threads Number of threads for `rgi bwt`.
#' @param quiet If `TRUE`, hide the console output of `fastq-dump` and
#'   `rgi`. Defaults to `FALSE`.
#' @return A tibble with one row per run and aligner, invisibly, as returned
#'   by [rgi_runs()].
#' @seealso [rgi_runs()], which downloads each run with `fasterq-dump` before
#'   mapping it, and [smash_stream()], [sylph_stream()] and
#'   [funprofiler_stream()].
#' @export
#' @examples
#' \dontrun{
#' runs <- get_bioproject_runs("PRJNA123456")
#' rgi_stream(runs, card_db = "../localDB")
#' }
rgi_stream <- function(runs, card_db = "../localDB", aligner = "kma",
                       include_wildcard = FALSE,
                       include_other_models = FALSE, keep_bam = FALSE,
                       outdir = file.path("data", "rgi"), threads = 6,
                       quiet = FALSE, overwrite = FALSE,
                       retries = 2, retry_wait = 30, stall_timeout = 300,
                       sra_env = "sra_env", rgi_env = "rgi_env") {
  check_rgi_args(aligner, include_wildcard, include_other_models, keep_bam)
  check_flag(quiet, "quiet")
  check_retries(retries, retry_wait)
  check_stall_timeout(stall_timeout)
  accessions <- check_runs(runs)
  check_whole_numbers(threads, "threads", single = TRUE)
  check_card_db(card_db, include_wildcard, include_other_models)
  check_env(sra_env, "setup_conda_sra()")
  check_env(rgi_env, "setup_conda_rgi()")

  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  combos <- rgi_combos(aligner, include_wildcard, include_other_models)
  result <- process_samples(
    accessions, "run_accession", combos,
    outputs = rgi_outputs(outdir, combos),
    get_reads = stream_reads(sra_env, stall_timeout),
    work = rgi_work(combos, card_db, keep_bam, threads, rgi_env, quiet,
                    what = "streaming and mapping reads to CARD"),
    output_col = "gene_mapping", done = "mapped", overwrite = overwrite,
    retries = retries, retry_wait = retry_wait
  )
  invisible(result)
}
