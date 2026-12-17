#' Find antibiotic resistance genes in SRA runs with RGI
#'
#' `rgi_runs()` maps each SRA run's reads to the Comprehensive Antibiotic
#' Resistance Database (CARD) with [RGI](https://github.com/arpcard/rgi)'s
#' read-mapping command, `rgi bwt`, one run at a time. It downloads each run
#' in `runs` (as in [smash_runs()]) and deletes the reads before moving on.
#' [rgi_local()] does the same for reads already on disk.
#'
#' For each run and aligner, `rgi bwt` (in `rgi_env`) aligns the reads to
#' CARD's reference sequences and writes, to `outdir`, files named
#' `<run>_<aligner>[_wildcard][_other_models].<output>`, e.g.
#' `data/rgi/SRR123456_kma.gene_mapping_data.txt`:
#' \describe{
#'   \item{`gene_mapping_data.txt`}{read mapping results at gene level (the
#'     main result: reads mapped to each AMR gene family and gene).}
#'   \item{`allele_mapping_data.txt`, `allele_mapping_data.json`}{read mapping
#'     results at allele level.}
#'   \item{`overall_mapping_stats.txt`, `reference_mapping_stats.txt`,
#'     `artifacts_mapping_stats.txt`}{mapping statistics.}
#'   \item{`sorted.length_100.bam`, `.bai`}{the read alignments, kept only if
#'     `keep_bam = TRUE`. They can be large, but are needed for normalized
#'     abundance (e.g. with samsum), which RGI does not compute.}
#' }
#'
#' `rgi bwt` reports raw read counts per gene. The count of reads mapped with
#' flanking sequence (and so the total) can differ by a few reads between
#' runs on the same reads; the genes found and their completely mapped reads
#' do not. `rgi bwt` does not apply RGI's Perfect/Strict/Loose criteria, the nudge of Loose hits to Strict, or the
#' sequence quality setting, which belong to `rgi main` and RGI's web portal
#' (for assembled contigs or proteins, not reads).
#'
#' Each run is downloaded and its reads extracted into
#' `working_file` as in [smash_runs()] (see there for the disk space needed,
#' and for skipping compression with a plain `working_file` such as
#' `"working_data.fastq"`). Both reads of a paired-end spot go into one
#' interleaved file (`fasterq-dump --split-spot`), which `rgi bwt` gives to
#' KMA as interleaved pairs (`kma -int`); Bowtie2 and BWA treat it as
#' unpaired reads.
#'
#' @section CARD reference data:
#' `rgi bwt` needs CARD's reference data, annotated and loaded with RGI,
#' before it can run. `card_db` is the `localDB` directory made by
#' `rgi load --local`; RGI always looks for `localDB` in its working
#' directory, so the function runs RGI from `card_db`'s parent directory. To
#' make one beside your other databases, one level above the analysis
#' directory (the default, `../localDB`), run this there (see RGI's
#' [rgi bwt documentation](https://github.com/arpcard/rgi/blob/master/docs/rgi_bwt.rst)):
#' \preformatted{wget https://card.mcmaster.ca/latest/data
#' tar -xvf data ./card.json
#' conda run -n rgi_env rgi card_annotation -i card.json
#' conda run -n rgi_env rgi load -i card.json --local \
#'   --card_annotation card_database_v<version>.fasta \
#'   --card_annotation_all_models card_database_v<version>_all.fasta}
#' `rgi bwt` maps reads to one reference file in `localDB`, which depends on
#' the options: `card_reference.fasta` by default (from
#' `--card_annotation`), `card_reference_all.fasta` with
#' `include_other_models = TRUE` (from `--card_annotation_all_models`), and
#' `card_wildcard_reference.fasta` or `card_wildcard_reference_all.fasta`
#' with `include_wildcard = TRUE`, which also need CARD's Resistomes &
#' Variants (WildCARD) data loaded, as that documentation describes. With `card_db = NULL`, RGI uses the data loaded into `rgi_env`
#' itself (`rgi load` without `--local`).
#'
#' Before downloading anything, `rgi_runs()` checks that `card_db` has the
#' data that `include_wildcard` and `include_other_models` need. As with the
#' other `*_runs()` functions, runs whose output already exists are skipped
#' unless `overwrite = TRUE` (outputs left unfinished by an interrupted,
#' killed or crashed R session are made again), a run that fails is reported
#' with a warning and recorded as `"failed"`, and `quiet = TRUE` hides the
#' tools' console output.
#'
#' @inheritSection smash_runs Retries and resumed downloads
#' @inheritParams smash_runs
#' @param card_db The `localDB` directory of CARD data loaded with
#'   `rgi load --local` (see "CARD reference data"), or `NULL` to use the
#'   data loaded into `rgi_env`. Defaults to `"../localDB"`.
#' @param aligner Read aligner(s) for `rgi bwt`: `"kma"` (the default, and
#'   RGI's recommendation), `"bowtie2"` and/or `"bwa"`. Several give one set
#'   of outputs per aligner.
#' @param include_wildcard If `TRUE`, also map reads to CARD's Resistomes &
#'   Variants (WildCARD) sequences (`--include_wildcard`).
#' @param include_other_models If `TRUE`, also map reads to CARD's protein
#'   variant, rRNA variant, knockout and protein overexpression models
#'   (`--include_other_models`). RGI does not yet check these against CARD's
#'   curated resistance mutations, so their hits need care.
#' @param keep_bam If `TRUE`, keep the sorted BAM alignment file and its
#'   index. If `FALSE` (the default), they are deleted to save space.
#' @param outdir Directory for the output files. Created if needed. Defaults
#'   to `data/rgi`.
#' @param threads Number of threads for `rgi bwt`, `fasterq-dump` and
#'   `pigz`.
#' @param quiet If `TRUE`, hide the console output of `prefetch`,
#'   `fasterq-dump` and `rgi`. Defaults to `FALSE`.
#' @param overwrite If `TRUE`, run samples whose output already exists again.
#'   If `FALSE` (the default), skip them.
#' @param working_file Path of the temporary reads file.
#'   If it ends in `.gz` (the default), the reads are compressed; otherwise
#'   (e.g. `"working_data.fastq"`), they are written as plain FASTQ, which is
#'   faster but takes several times the disk space.
#' @param rgi_env Conda environment with RGI (see [setup_conda_rgi()]).
#'
#' @return A tibble with one row per run and aligner, invisibly, with
#'   columns `run_accession`, `aligner`, `include_wildcard`, `include_other_models`, `gene_mapping`
#'   (path to the `gene_mapping_data.txt` file, `NA` if it failed; the other
#'   outputs share its prefix), `status` (`"mapped"`, `"skipped"` or
#'   `"failed"`) and `message` (why it failed, otherwise `NA`).
#' @seealso [rgi_local()] for local reads, [setup_conda_rgi()] to create the
#'   environment, and [get_bioproject_runs()] to list the runs in a
#'   BioProject.
#' @examples
#' \dontrun{
#' runs <- get_bioproject_runs("PRJNA123456")
#'
#' # data/rgi/SRR123456_kma.gene_mapping_data.txt, ...
#' res <- rgi_runs(runs[runs$library_strategy == "WGS", ])
#'
#' # combine the gene-level results
#' genes <- do.call(rbind, lapply(seq_len(nrow(res)), function(i) {
#'   g <- utils::read.delim(res$gene_mapping[i], check.names = FALSE)
#'   if (nrow(g)) cbind(run_accession = res$run_accession[i], g)
#' }))
#' }
#' @export
rgi_runs <- function(runs, card_db = "../localDB", aligner = "kma",
                     include_wildcard = FALSE, include_other_models = FALSE,
                     keep_bam = FALSE, outdir = file.path("data", "rgi"),
                     working_file = "working_data.fastq.gz", threads = 6,
                     quiet = FALSE, overwrite = FALSE,
                     retries = 2, retry_wait = 30, sra_env = "sra_env",
                     rgi_env = "rgi_env") {
  check_rgi_args(aligner, include_wildcard, include_other_models, keep_bam)
  check_flag(quiet, "quiet")
  check_retries(retries, retry_wait)
  accessions <- check_runs(runs)
  check_whole_numbers(threads, "threads", single = TRUE)
  check_card_db(card_db, include_wildcard, include_other_models)
  check_env(sra_env, "setup_conda_sra()")
  check_env(rgi_env, "setup_conda_rgi()")

  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(working_file), add = TRUE)
  combos <- rgi_combos(aligner, include_wildcard, include_other_models)
  result <- process_samples(
    accessions, "run_accession", combos,
    outputs = rgi_outputs(outdir, combos),
    get_reads = sra_reads(working_file, threads, sra_env, quiet),
    work = rgi_work(combos, card_db, keep_bam, threads, rgi_env, quiet),
    output_col = "gene_mapping", done = "mapped", overwrite = overwrite,
    retries = retries, retry_wait = retry_wait
  )
  invisible(result)
}

#' Find antibiotic resistance genes in local reads with RGI
#'
#' `rgi_local()` maps each specimen's reads to the Comprehensive
#' Antibiotic Resistance Database (CARD) with
#' [RGI](https://github.com/arpcard/rgi)'s read-mapping command, `rgi bwt`,
#' one specimen at a time. It finds each specimen's R1 and R2 files in
#' `local_files` (as in [smash_local()]) and gives them to `rgi bwt` as a
#' pair (`-1`, `-2`). If the files are not labelled `_R1` and `_R2`, set
#' `read_labels`, e.g. to `c("_1", "_2")`. It works like [rgi_runs()], which describes the output
#' files, how to read the results, and the CARD data needed.
#'
#' For each specimen and aligner, the outputs are written to `outdir` as
#' `<specimen_id>_<aligner>[_wildcard][_other_models].<output>`, e.g.
#' `data/rgi/S-01_kma.gene_mapping_data.txt`. Before mapping anything,
#' `rgi_local()` checks that `card_db` has the data that `include_wildcard`
#' and `include_other_models` need. Specimens whose output already exists are
#' skipped unless `overwrite = TRUE`, a specimen that fails is reported with a
#' warning and recorded as `"failed"`, and `quiet = TRUE` hides RGI's console
#' output.
#'
#' @section One reads file per specimen:
#' If each specimen's R1 and R2 are already combined in one file, set
#' `layout` to `"interleaved"` (R1 and R2 alternate) or `"single"` (merged,
#' concatenated or single-end reads). [smash_local()] describes both, and how
#' the files are found.
#'
#' `rgi bwt` gives a single file to KMA as interleaved pairs (`kma -int`),
#' and has no option to change that; Bowtie2 and BWA treat it as unpaired
#' reads. So with KMA, interleaved files are mapped as pairs, like separate
#' R1 and R2 files, but with `layout = "single"` each two neighbouring reads
#' are treated as a pair though they are not, and a warning says so. In a
#' test on 20,000 simulated read pairs, this changed the gene given to about
#' 1% of concatenated reads and 0.1% of merged reads, compared with running
#' KMA on them as single-end reads. Bowtie2 and BWA spread the same reads
#' over many more similar genes, so KMA is still the better choice for most
#' uses. If you still have the original R1 and R2 files, they are the best
#' input for RGI.
#'
#' The layout is not checked against the file's contents. If a concatenated
#' or merged file is labelled `"interleaved"`, KMA pairs the wrong reads in
#' the same way, but without a warning, so check how your files were made.
#'
#' @inheritSection rgi_runs CARD reference data
#' @inheritParams rgi_runs
#' @inheritParams local_reads
#' @param read_labels The text that marks R1 and R2 files, in that order, at
#'   the end of their names (before any `_001` and the `.fastq` or `.fq`
#'   ending). Defaults to `c("_R1", "_R2")`; use `c("_1", "_2")` for files
#'   such as `S-01_1.fastq.gz` and `S-01_2.fastq.gz`. See [smash_local()].
#' @param threads Number of threads for `rgi bwt`.
#' @param quiet If `TRUE`, hide the console output of `rgi`. Defaults to
#'   `FALSE`.
#'
#' @return A tibble with one row per specimen and aligner, invisibly, with
#'   columns `specimen_id`, `aligner`, `include_wildcard`,
#'   `include_other_models`, `gene_mapping` (path to the
#'   `gene_mapping_data.txt` file, `NA` if it failed; the other outputs share
#'   its prefix), `status` (`"mapped"`, `"skipped"` or `"failed"`) and
#'   `message` (why it failed, otherwise `NA`).
#' @seealso [rgi_runs()] for SRA runs, [local_reads] for the other local
#'   pathways, and [setup_conda_rgi()] to create the environment.
#' @examples
#' \dontrun{
#' # local read pairs, keeping the alignments
#' specimens <- tibble::tibble(specimen_id = c("S-01", "S-02"))
#' res <- rgi_local(specimens, "fastq", keep_bam = TRUE)
#'
#' # files named fastq/S-01_1.fastq.gz, fastq/S-01_2.fastq.gz, ...
#' res <- rgi_local(specimens, "fastq", read_labels = c("_1", "_2"))
#'
#' # combine the gene-level results
#' genes <- do.call(rbind, lapply(seq_len(nrow(res)), function(i) {
#'   g <- utils::read.delim(res$gene_mapping[i], check.names = FALSE)
#'   if (nrow(g)) cbind(specimen_id = res$specimen_id[i], g)
#' }))
#' }
#' @export
rgi_local <- function(specimens, local_files, card_db = "../localDB",
                      aligner = "kma", include_wildcard = FALSE,
                      include_other_models = FALSE, keep_bam = FALSE,
                      outdir = file.path("data", "rgi"), threads = 6,
                      quiet = FALSE, overwrite = FALSE, rgi_env = "rgi_env",
                      layout = "paired",
                      read_labels = c("_R1", "_R2")) {
  check_rgi_args(aligner, include_wildcard, include_other_models, keep_bam)
  check_flag(quiet, "quiet")
  check_layout(layout, aligner)
  check_read_labels(read_labels)
  ids <- check_specimens(specimens)
  check_local_files(local_files)
  check_whole_numbers(threads, "threads", single = TRUE)
  check_card_db(card_db, include_wildcard, include_other_models)
  check_env(rgi_env, "setup_conda_rgi()")
  pairs <- match_local_reads(ids, local_files, layout, read_labels)

  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  combos <- rgi_combos(aligner, include_wildcard, include_other_models)
  result <- process_samples(
    ids, "specimen_id", combos,
    outputs = rgi_outputs(outdir, combos),
    get_reads = local_reads(pairs, local_files, layout),
    work = rgi_work(combos, card_db, keep_bam, threads, rgi_env, quiet),
    output_col = "gene_mapping", done = "mapped", overwrite = overwrite
  )
  invisible(result)
}

# Internal helpers ---------------------------------------------------------

rgi_aligners <- c("kma", "bowtie2", "bwa")

# rgi bwt output files kept (besides the BAM, kept only with keep_bam).
rgi_bwt_outputs <- c("gene_mapping_data.txt", "allele_mapping_data.txt",
                     "allele_mapping_data.json", "overall_mapping_stats.txt",
                     "reference_mapping_stats.txt",
                     "artifacts_mapping_stats.txt")
rgi_bam_outputs <- c("sorted.length_100.bam", "sorted.length_100.bam.bai")

check_rgi_args <- function(aligner, include_wildcard, include_other_models,
                           keep_bam) {
  if (!is.character(aligner) || length(aligner) == 0 || anyNA(aligner) ||
      !all(aligner %in% rgi_aligners)) {
    stop("`aligner` must be one or more of \"kma\", \"bowtie2\" and \"bwa\".",
         call. = FALSE)
  }
  check_flag(include_wildcard, "include_wildcard")
  check_flag(include_other_models, "include_other_models")
  check_flag(keep_bam, "keep_bam")
}

# Stop unless `card_db` is a localDB directory with the CARD data rgi bwt
# needs for these options (NULL: the data loaded into the environment, which
# is not checked).
check_card_db <- function(card_db, include_wildcard, include_other_models) {
  if (is.null(card_db)) return(invisible(NULL))
  if (!is.character(card_db) || length(card_db) != 1 || is.na(card_db)) {
    stop("`card_db` must be the path to a `localDB` directory, or NULL.",
         call. = FALSE)
  }
  if (basename(normalizePath(card_db, mustWork = FALSE)) != "localDB") {
    stop("`card_db` must be a directory named `localDB` (the name RGI uses ",
         "for `rgi load --local`): ", card_db, call. = FALSE)
  }
  if (!dir.exists(card_db)) {
    stop("CARD database not found: ", card_db, ". Load CARD with ",
         "`rgi load --local` (see ?rgi_runs).", call. = FALSE)
  }
  # rgi bwt maps to exactly one of these, depending on the options
  needed <- paste0("card_", if (include_wildcard) "wildcard_", "reference",
                   if (include_other_models) "_all", ".fasta")
  if (!file.exists(file.path(card_db, needed))) {
    how <- c("--card_annotation",
             if (include_other_models) "--card_annotation_all_models",
             if (include_wildcard) c("--wildcard_annotation",
                                     "--wildcard_index"))
    if (include_wildcard && include_other_models) {
      how <- c("--card_annotation_all_models",
               "--wildcard_annotation_all_models", "--wildcard_index")
    }
    stop("The CARD database in ", card_db, " lacks ", needed, ", which ",
         "rgi bwt needs for these options. Load it with `rgi load --local` ",
         "and ", paste(how, collapse = ", "), " (see ?rgi_runs).",
         call. = FALSE)
  }
  invisible(card_db)
}

rgi_combos <- function(aligner, include_wildcard, include_other_models) {
  data.frame(aligner = unique(aligner), include_wildcard = include_wildcard,
             include_other_models = include_other_models,
             stringsAsFactors = FALSE)
}

# Output prefix for a sample and aligner, e.g. "SRR1_kma_wildcard".
rgi_prefix <- function(outdir, id, combos) {
  file.path(outdir, paste0(id, "_", combos$aligner,
                           ifelse(combos$include_wildcard, "_wildcard", ""),
                           ifelse(combos$include_other_models,
                                  "_other_models", "")))
}

rgi_outputs <- function(outdir, combos) {
  function(id) paste0(rgi_prefix(outdir, id, combos), ".gene_mapping_data.txt")
}

rgi_work <- function(combos, card_db, keep_bam, threads, env_name, quiet,
                     what = "mapping reads to CARD") {
  function(id, reads, todo, outs, label) {
    for (i in which(todo)) {
      message(label, ": ", what, " (", combos$aligner[i], ") ...")
      prefix <- sub("[.]gene_mapping_data[.]txt$", "", outs[i])
      run_rgi_bwt(reads, prefix, card_db, combos[i, , drop = FALSE],
                  keep_bam, threads, env_name, quiet)
    }
  }
}

# Run rgi bwt on one or two reads files, writing <prefix>.<output> files.
# With a card_db, RGI runs from card_db's parent so that --local finds it,
# so all paths are made absolute first.
run_rgi_bwt <- function(reads, prefix, card_db, combo, keep_bam, threads,
                        env_name, quiet = FALSE) {
  # a stream's FIFO does not exist until the stream starts
  paths <- if (inherits(reads, "sra_stream")) reads$fifo else
    normalizePath(reads, mustWork = TRUE)
  dir.create(dirname(prefix), recursive = TRUE, showWarnings = FALSE)
  prefix <- file.path(normalizePath(dirname(prefix)), basename(prefix))
  outputs <- paste0(prefix, ".", c(rgi_bwt_outputs, rgi_bam_outputs))
  unlink(outputs)
  ok <- FALSE
  on.exit({
    # on failure, remove every output; on success, only the BAM if unwanted
    if (!ok) unlink(c(outputs, Sys.glob(paste0(prefix, ".*"))))
    else if (!keep_bam) unlink(paste0(prefix, ".", rgi_bam_outputs))
  }, add = TRUE)

  bwt <- c("rgi", "bwt", "-1", paths[[1]],
           if (length(paths) == 2) c("-2", paths[[2]]),
           "-a", combo$aligner, "-n", as.character(threads), "-o", prefix,
           "--clean",
           if (combo$include_wildcard) "--include_wildcard",
           if (combo$include_other_models) "--include_other_models",
           if (!is.null(card_db)) "--local")
  cmd <- if (is.null(card_db)) bwt else {
    # cd to the directory holding localDB, then run rgi bwt there
    c("bash", "-c", "cd \"$1\" && shift && exec \"$@\"", "bash",
      normalizePath(dirname(card_db)), bwt)
  }
  status <- run_tool(cmd, env_name, reads, quiet = quiet)
  gene_mapping <- paste0(prefix, ".gene_mapping_data.txt")
  if (status != 0 || !file.exists(gene_mapping)) {
    step_error(stream_step("rgi bwt", reads), status)
  }
  ok <- TRUE
  invisible(gene_mapping)
}
