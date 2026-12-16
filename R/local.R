#' Sketch, profile or functionally profile local reads
#'
#' `smash_local()`, `sylph_local()` and `funprofiler_local()` are the
#' counterparts of [smash_runs()], [sylph_runs()] and [funprofiler_runs()]
#' for reads already on disk. Instead of a table of SRA runs, they take a
#' table of specimens and a directory of FASTQ files, find each specimen's R1
#' and R2 files there, and then sketch or profile them exactly as the
#' `*_runs()` functions do, writing the same outputs with the specimen ID in
#' place of the run accession. If R1 and R2 are already combined in one file,
#' set `layout` (see "One reads file per specimen"). With separate files:
#' \describe{
#'   \item{`smash_local()`}{`<outdir>/<specimen_id>_k<k>_scale<scaled>_seed<seed>_<method>.sig`
#'     (default `outdir`: `data/smash`). R1 and R2 are sketched together
#'     into one signature named after the specimen.}
#'   \item{`sylph_local()`}{`<outdir>/<specimen_id>_profiling.tsv` (default
#'     `outdir`: `data/sylph`). The reads are sketched as a pair
#'     (`sylph sketch -1 <R1> -2 <R2> -S <specimen_id>`), so the profile's
#'     `Sample_file` column holds the specimen ID.}
#'   \item{`funprofiler_local()`}{`<outdir>/<specimen_id>_k<k>_scale<scaled>_ko_profiles.csv`
#'     (default `outdir`: `data/funprofiler`). `funcprofiler` takes a single
#'     reads file, so R1 and R2 are first joined into `working_file`, which is
#'     deleted at the end.}
#' }
#'
#' [rgi_local()], which maps local reads to CARD with RGI, and
#' [multiprocess_local()], which runs several of these pathways on each
#' specimen in one pass, find read files in the same way.
#'
#' Read files are found as in [lv2sra](https://github.com/bjklab/lv2sra):
#' files in `local_files` (not its subdirectories) are recognized by their
#' read label, `_R1` or `_R2`, optionally followed by `_001`, then
#' `.fastq` or `.fq`, optionally gzipped (e.g.
#' `S-240926-01587_S294_R1_001.fastq.gz` or `S-01_R2.fq`). If your files use
#' other labels, such as `_1` and `_2`, set `read_labels` (see "Other read
#' labels"). A file belongs to a specimen when the text before the read label
#' is the specimen ID, alone or
#' followed by `_` and anything else (`_S294`, `_S572_L001`). The `_` keeps
#' specimen `S-1` from claiming the files of `S-10`, and a file goes to the
#' longest specimen ID it matches. Matching is case-sensitive and
#' character-exact, so `-` and `_` are not interchangeable. A message reports
#' how many specimens had files found, and how many file stems matched a
#' specimen. If a specimen matches more than one pair of files, one pair is
#' used (preferring an exact match) and a warning names the specimen.
#'
#' Specimens without both an R1 and an R2 file are reported with a warning
#' and recorded as `"failed"` in the result; the other specimens are still
#' processed. As with the `*_runs()` functions, outputs that already exist are
#' skipped unless `overwrite = TRUE` (outputs left unfinished by an
#' interrupted, killed or crashed R session are made again), a specimen that
#' fails is reported with a warning, and `quiet = TRUE` hides the tools' console output. The local
#' read files are never changed or deleted.
#'
#' @section Other read labels:
#' `read_labels` gives the text that marks R1 and R2 files, in that order.
#' The default, `c("_R1", "_R2")`, is Illumina's. For example:
#' \tabular{ll}{
#'   **Files** \tab **`read_labels`** \cr
#'   `S-01_R1.fastq.gz`, `S-01_R2.fastq.gz` \tab `c("_R1", "_R2")` (default) \cr
#'   `S-01_1.fastq.gz`, `S-01_2.fastq.gz` \tab `c("_1", "_2")` \cr
#'   `S-01.R1.fq.gz`, `S-01.R2.fq.gz` \tab `c(".R1", ".R2")` \cr
#'   `S-01_forward.fastq`, `S-01_reverse.fastq` \tab `c("_forward", "_reverse")`
#' }
#' Include the separator (`_` or `.`) in each label. Labels are matched
#' exactly, including case, and are not regular expressions, so `.` means a
#' dot. A label must come at the end of the file name, just before the
#' `.fastq` or `.fq` ending or before `_001` and that ending: for
#' `S-01_1_trimmed.fastq.gz`, use `c("_1_trimmed", "_2_trimmed")`.
#'
#' One pair of labels applies to every specimen in the call, and files with
#' other labels are not used. Labels are never guessed, because a specimen ID
#' can itself end in `_1` or `_2`.
#'
#' @section One reads file per specimen:
#' By default (`layout = "paired"`), each specimen needs separate R1 and R2
#' files. Two other layouts take one file per specimen instead:
#' \describe{
#'   \item{`"interleaved"`}{R1 and R2 reads alternate in the file: each
#'     pair's R1 is followed by its R2.}
#'   \item{`"single"`}{anything else: overlapping pairs merged into longer
#'     reads (e.g. with FLASH or BBMerge), all the R1 reads followed by all
#'     the R2 reads, or single-end reads.}
#' }
#' The file is matched to its specimen as above, by its name without the
#' `.fastq` or `.fq` (and `.gz`) ending: `S-01.fastq.gz` and
#' `S-01_merged.fq` both belong to `S-01`, but `S-01.merged.fq` does not. One
#' layout applies to every specimen in the call. Files with either of the
#' `read_labels` are ignored, so separate and combined files can share a
#' directory. Do not use these layouts for separate R1 and R2 files with
#' labels other than `read_labels`: only one of the two would be used. If a specimen matches more than one file, only one is used
#' (preferring an exact match), with a warning.
#'
#' The layout is not checked against the file's contents. It matters only to
#' RGI (see [rgi_local()]): sourmash and `funcprofiler` do not use pairing,
#' and sylph sketches either kind of single file as single-end reads
#' (`sylph sketch -r`), as [sylph_runs()] does, so its profile can differ
#' slightly from that of separate R1 and R2 files. `funprofiler_local()`
#' links `working_file` to the reads file rather than copying it.
#'
#' Output names do not include the layout, so use a different `outdir` (or
#' `overwrite = TRUE`) to process the same specimens again with another one.
#'
#' @param specimens A data frame with a `specimen_id` column. The IDs are used
#'   in the output file names, so they must be unique and must not contain
#'   `/` or `\`. Other columns are ignored.
#' @param local_files Directory holding the specimens' FASTQ files.
#' @inheritParams smash_runs
#' @param outdir Directory for the output files. Created if needed. Defaults
#'   to `data/smash`, `data/sylph` or `data/funprofiler`.
#' @param threads Number of threads for `sylph sketch` and `sylph profile`.
#' @param quiet If `TRUE`, hide the console output of `sourmash`, `sylph` or
#'   `funcprofiler`. Defaults to `FALSE`.
#' @param overwrite If `TRUE`, make outputs that already exist again. If
#'   `FALSE` (the default), skip them.
#' @param database For `sylph_local()`, a sylph database, as in
#'   [sylph_runs()]; for `funprofiler_local()`, a KO reference sketch, as in
#'   [funprofiler_runs()].
#' @param working_file For `funprofiler_local()`, the path of the temporary
#'   file R1 and R2 are joined into. If the read files are not gzipped, the
#'   `.gz` ending is dropped.
#' @param layout How each specimen's reads are stored: `"paired"` (the
#'   default), in separate R1 and R2 files; `"interleaved"`, in one file with
#'   R1 and R2 alternating; or `"single"`, in one file of merged, concatenated
#'   or single-end reads. See "One reads file per specimen".
#' @param read_labels The text that marks R1 and R2 files, in that order, at
#'   the end of their names (before any `_001` and the `.fastq` or `.fq`
#'   ending). Defaults to `c("_R1", "_R2")`; use `c("_1", "_2")` for files
#'   such as `S-01_1.fastq.gz` and `S-01_2.fastq.gz`. See "Other read
#'   labels".
#' @param sylph_env Conda environment with sylph (see [setup_conda_sylph()]).
#' @param funprofiler_env Conda environment with fmh-funprofiler (see
#'   [setup_conda_funprofiler()]).
#' @param k For `smash_local()`, k-mer size(s), as in [smash_runs()]; for
#'   `funprofiler_local()`, protein k-mer size(s), as in [funprofiler_runs()]
#'   (default 11).
#' @param scaled Scaled value(s), as in [smash_runs()] or
#'   [funprofiler_runs()].
#' @param threshold_bp Minimum overlap for a KO to be reported, as in
#'   [funprofiler_runs()].
#'
#' @return A tibble, invisibly, like that of the matching `*_runs()`
#'   function but with a `specimen_id` column in place of `run_accession`:
#'   one row per specimen (and per parameter combination for
#'   `smash_local()` and `funprofiler_local()`), with the output path
#'   (`signature` or `profile`; `NA` if it failed), `status` and `message`.
#' @seealso [smash_runs()], [sylph_runs()] and [funprofiler_runs()] for SRA
#'   runs; [rgi_local()] to find antibiotic resistance genes in local reads;
#'   [multiprocess_local()] to run several pathways at once; and
#'   [Processing local reads in
#'   parallel](https://bjklab.github.io/sra2lab/articles/parallel-local.html) to process several specimens at a
#'   time.
#' @name local_reads
#' @examples
#' \dontrun{
#' specimens <- tibble::tibble(specimen_id = c("S-01", "S-02"))
#'
#' # data/smash/S-01_k31_scale1000_seed42_abund.sig, ...
#' smash_local(specimens, "fastq")
#'
#' # data/sylph/S-01_profiling.tsv, ...
#' sylph_local(specimens, "fastq", database = "../gtdb-r232-c200-dbv2.syl2db")
#'
#' # data/funprofiler/S-01_k11_scale1000_ko_profiles.csv, ...
#' funprofiler_local(specimens, "fastq")
#'
#' # files named fastq/S-01_1.fastq.gz, fastq/S-01_2.fastq.gz, ...
#' smash_local(specimens, "fastq", read_labels = c("_1", "_2"))
#'
#' # one interleaved file per specimen: fastq/S-01.fastq.gz, ...
#' smash_local(specimens, "fastq", layout = "interleaved")
#' }
NULL

#' @rdname local_reads
#' @export
smash_local <- function(specimens, local_files, k = 31, scaled = 1000,
                        method = "abund", seed = 42,
                        outdir = file.path("data", "smash"),
                        quiet = FALSE, overwrite = FALSE,
                        smash_env = "smash_env", layout = "paired",
                        read_labels = c("_R1", "_R2")) {
  check_sketch_args(k, scaled, method, seed)
  check_flag(quiet, "quiet")
  check_layout(layout)
  check_read_labels(read_labels)
  ids <- check_specimens(specimens)
  check_local_files(local_files)
  check_env(smash_env, "setup_conda_sourmash()")
  pairs <- match_local_reads(ids, local_files, layout, read_labels)

  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  combos <- sketch_combos(k, scaled, method)
  result <- process_samples(
    ids, "specimen_id", combos,
    outputs = sketch_outputs(outdir, combos, seed),
    get_reads = local_reads(pairs, local_files, layout),
    work = sketch_work(combos, seed, smash_env, quiet),
    output_col = "signature", done = "sketched", overwrite = overwrite
  )
  invisible(result)
}

#' @rdname local_reads
#' @export
sylph_local <- function(specimens, local_files,
                        database = "../gtdb-r232-c200-dbv2.syl2db",
                        outdir = file.path("data", "sylph"),
                        threads = 6, quiet = FALSE, overwrite = FALSE,
                        sylph_env = "sylph_env", layout = "paired",
                        read_labels = c("_R1", "_R2")) {
  check_flag(quiet, "quiet")
  check_layout(layout)
  check_read_labels(read_labels)
  ids <- check_specimens(specimens)
  check_local_files(local_files)
  check_whole_numbers(threads, "threads", single = TRUE)
  check_database(database, "sylph database")
  check_env(sylph_env, "setup_conda_sylph()")
  pairs <- match_local_reads(ids, local_files, layout, read_labels)

  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  result <- process_samples(
    ids, "specimen_id", one_output(),
    outputs = sylph_outputs(outdir),
    get_reads = local_reads(pairs, local_files, layout),
    work = sylph_work(database, threads, sylph_env, quiet),
    output_col = "profile", done = "profiled", overwrite = overwrite
  )
  invisible(result)
}

#' @rdname local_reads
#' @export
funprofiler_local <- function(specimens, local_files,
                              database = "../KOs_sketched_scaled_1000.sig.zip",
                              k = 11, scaled = 1000, threshold_bp = 1000,
                              outdir = file.path("data", "funprofiler"),
                              working_file = "working_data.fastq.gz",
                              quiet = FALSE, overwrite = FALSE,
                              funprofiler_env = "funprofiler_env",
                              layout = "paired",
                              read_labels = c("_R1", "_R2")) {
  check_flag(quiet, "quiet")
  check_layout(layout)
  check_read_labels(read_labels)
  ids <- check_specimens(specimens)
  check_local_files(local_files)
  check_ko_args(k, scaled, threshold_bp)
  check_database(database, "KO database")
  check_env(funprofiler_env, "setup_conda_funprofiler()")
  check_ko_database(database, k, scaled, funprofiler_env)
  pairs <- match_local_reads(ids, local_files, layout, read_labels)

  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  plain_file <- sub("\\.gz$", "", working_file)
  gz_file <- paste0(plain_file, ".gz")
  check_working_file(c(gz_file, plain_file), pairs)
  on.exit(unlink(c(gz_file, plain_file, funcprofiler_leftovers(gz_file),
                   funcprofiler_leftovers(plain_file))), add = TRUE)

  get_pair <- local_reads(pairs, local_files, layout)
  combos <- ko_combos(k, scaled)
  result <- process_samples(
    ids, "specimen_id", combos,
    outputs = ko_outputs(outdir, combos),
    get_reads = function(id, label) {
      join_reads(get_pair(id, label), gz_file, plain_file)
    },
    work = ko_work(combos, database, threshold_bp, funprofiler_env, quiet),
    output_col = "profile", done = "profiled", overwrite = overwrite
  )
  invisible(result)
}

# The working file is deleted, so it must not be one of the local reads files.
# Only directories are normalized: a working file left by a killed R session
# may be a link to the reads, which is safe to delete.
check_working_file <- function(working, pairs) {
  reads <- c(pairs$r1, pairs$r2)
  full <- function(f) {
    file.path(normalizePath(dirname(f), mustWork = FALSE), basename(f))
  }
  clash <- intersect(full(working), full(reads[!is.na(reads)]))
  if (length(clash)) {
    stop("`working_file` is also one of the local reads files: ", clash[[1]],
         ". Choose another name, as the working file is deleted.",
         call. = FALSE)
  }
  invisible(working)
}

# Join an R1/R2 pair into one reads file (gzipped files can simply be
# concatenated). Returns the joined file's path. A single reads file is only
# linked to (or copied, if it can't be), so that funcprofiler writes its
# sketch beside the link, not among the local reads.
join_reads <- function(pair, gz_file, plain_file) {
  gz <- grepl("\\.gz$", pair)
  if (length(pair) == 1) {
    target <- if (gz) gz_file else plain_file
    unlink(c(gz_file, plain_file))
    ok <- suppressWarnings(file.symlink(normalizePath(pair), target)) ||
      file.copy(pair, target, overwrite = TRUE)
    if (!isTRUE(ok)) {
      stop("Could not link ", basename(pair), " to ", target, call. = FALSE)
    }
    return(target)
  }
  if (gz[[1]] != gz[[2]]) {
    stop("R1 and R2 must both be gzipped or both uncompressed: ",
         paste(basename(pair), collapse = ", "), call. = FALSE)
  }
  target <- if (gz[[1]]) gz_file else plain_file
  unlink(c(gz_file, plain_file))
  ok <- file.copy(pair[[1]], target, overwrite = TRUE) &&
    file.append(target, pair[[2]])
  if (!isTRUE(ok)) {
    stop("Could not join ", paste(basename(pair), collapse = " and "),
         " into ", target, call. = FALSE)
  }
  target
}
