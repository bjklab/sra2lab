#' Run several processing pathways on each SRA run or local read pair
#'
#' `multiprocess_runs()` and `multiprocess_local()` combine [smash_runs()],
#' [sylph_runs()], [funprofiler_runs()] and [rgi_runs()] (or [smash_local()],
#' [sylph_local()], [funprofiler_local()] and [rgi_local()]) so that each
#' sample's reads are
#' downloaded or found once, and then processed by every pathway named in
#' `process_path` before moving on to the next sample:
#' \describe{
#'   \item{`"smash"`}{sourmash signatures, as from [smash_runs()]:
#'     `<smash_outdir>/<id>_k<k>_scale<scaled>_seed<seed>_<method>.sig`.}
#'   \item{`"sylph"`}{sylph taxonomic profiles, as from [sylph_runs()]:
#'     `<sylph_outdir>/<id>_profiling.tsv`.}
#'   \item{`"funprofiler"`}{KEGG Orthology profiles, as from
#'     [funprofiler_runs()]:
#'     `<funprofiler_outdir>/<id>_k<k>_scale<scaled>_ko_profiles.csv`.}
#'   \item{`"rgi"`}{antibiotic resistance gene read mapping, as from
#'     [rgi_runs()]:
#'     `<rgi_outdir>/<id>_<aligner>[_wildcard][_other_models].gene_mapping_data.txt`,
#'     with RGI's other outputs alongside.}
#' }
#' where `<id>` is the run accession (`multiprocess_runs()`) or the specimen
#' ID (`multiprocess_local()`). The pathways run in the order given in
#' `process_path`, and each works exactly as in its single-pathway function,
#' with the same outputs, so outputs made by either can be skipped by the
#' other.
#'
#' For SRA runs, the reads are downloaded once per run into `working_file`
#' (as in [smash_runs()]), which every pathway then reads; it is deleted at
#' the end. For local reads, R1 and R2 are found as in [smash_local()]; the
#' smash, sylph and rgi pathways read the pair directly, and the funprofiler
#' pathway joins them into `working_file` first.
#'
#' Arguments that mean different things for different tools are prefixed
#' with the pathway's name: `smash_k` and `smash_scaled` are DNA k-mer sizes
#' and scaled values for sourmash, while `funprofiler_k` and
#' `funprofiler_scaled` are protein k-mer sizes and scaled values for
#' `funcprofiler`, and the `rgi_*` arguments are those of [rgi_runs()].
#' Arguments for pathways not in `process_path` are ignored,
#' and only the conda environments and databases of the chosen pathways need
#' to exist. Every chosen pathway's arguments, environments and databases are
#' checked before any reads are downloaded.
#'
#' Outputs that already exist are skipped unless `overwrite = TRUE`, and a
#' sample is downloaded only if at least one of its outputs still needs to be
#' made. Outputs left unfinished by an interrupted, killed or crashed R
#' session are made again, not skipped (see [smash_runs()]); an interrupt
#' keeps the outputs of the pathways that had already finished for the
#' sample. If one pathway fails for a sample (for example, sylph), its outputs
#' are recorded as `"failed"` with a warning, but the other pathways' outputs
#' for that sample are still made. If the download (or, for local reads,
#' finding the read pair) fails, all of that sample's outputs fail.
#'
#' @param process_path The pathways to run: one or more of `"smash"`,
#'   `"sylph"`, `"funprofiler"` and `"rgi"`. Defaults to `"smash"`, `"sylph"`
#'   and `"funprofiler"`; add `"rgi"` to map reads to CARD as well.
#' @param smash_k,smash_scaled,smash_method,seed The `k`, `scaled`, `method`
#'   and `seed` of [smash_runs()].
#' @param sylph_database The `database` of [sylph_runs()].
#' @param funprofiler_database,funprofiler_k,funprofiler_scaled,threshold_bp
#'   The `database`, `k`, `scaled` and `threshold_bp` of
#'   [funprofiler_runs()].
#' @param rgi_card_db,rgi_aligner,rgi_include_wildcard,rgi_include_other_models,rgi_keep_bam
#'   The `card_db`, `aligner`, `include_wildcard`, `include_other_models` and
#'   `keep_bam` of [rgi_runs()].
#' @param smash_outdir,sylph_outdir,funprofiler_outdir,rgi_outdir Output
#'   directories for each pathway, with the same defaults as the
#'   single-pathway functions.
#' @param working_file Path of the temporary reads file: the downloaded reads
#'   for `multiprocess_runs()`, or the joined R1 and R2 for the funprofiler
#'   pathway of `multiprocess_local()`.
#' @param threads Number of threads for `fasterq-dump`, `sylph sketch`,
#'   `sylph profile` and `rgi bwt`.
#' @param quiet If `TRUE`, hide the tools' console output. Defaults to
#'   `FALSE`.
#' @param overwrite If `TRUE`, make outputs that already exist again. If
#'   `FALSE` (the default), skip them.
#' @inheritParams smash_runs
#' @inheritParams local_reads
#' @param funprofiler_env Conda environment with fmh-funprofiler (see
#'   [setup_conda_funprofiler()]).
#' @param rgi_env Conda environment with RGI (see [setup_conda_rgi()]).
#'
#' @return A tibble with one row per sample and output file, invisibly, with
#'   columns `run_accession` (`multiprocess_runs()`) or `specimen_id`
#'   (`multiprocess_local()`), `process` (`"smash"`, `"sylph"`,
#'   `"funprofiler"` or `"rgi"`), `k`, `scaled`, `method` and `aligner` (the
#'   parameters of that output, `NA` where they do not apply), `output` (path
#'   to the output file, `NA` if it failed; for rgi, the
#'   `gene_mapping_data.txt` file), `status` (`"sketched"`, `"profiled"`,
#'   `"mapped"`, `"skipped"` or `"failed"`) and `message` (why it failed,
#'   otherwise `NA`).
#' @seealso [smash_runs()], [sylph_runs()], [funprofiler_runs()],
#'   [rgi_runs()] and [smash_local()] for the single pathways.
#' @name multiprocess
#' @examples
#' \dontrun{
#' runs <- get_bioproject_runs("PRJNA123456")
#' wgs <- runs[runs$library_strategy == "WGS", ]
#'
#' # sourmash signatures and sylph profiles from one download per run
#' res <- multiprocess_runs(wgs, process_path = c("smash", "sylph"))
#'
#' # the default three, with two k-mer sizes for sourmash
#' res <- multiprocess_runs(wgs, smash_k = c(21, 31))
#'
#' # all four, including RGI (CARD data loaded in ../localDB)
#' res <- multiprocess_runs(
#'   wgs, process_path = c("smash", "sylph", "funprofiler", "rgi")
#' )
#'
#' # the same for local read pairs
#' specimens <- tibble::tibble(specimen_id = c("S-01", "S-02"))
#' res <- multiprocess_local(specimens, "fastq")
#' }
NULL

#' @rdname multiprocess
#' @export
multiprocess_runs <- function(runs,
                              process_path = c("smash", "sylph",
                                               "funprofiler"),
                              smash_k = 31, smash_scaled = 1000,
                              smash_method = "abund", seed = 42,
                              sylph_database = "../gtdb-r232-c200-dbv2.syl2db",
                              funprofiler_database =
                                "../KOs_sketched_scaled_1000.sig.zip",
                              funprofiler_k = 11, funprofiler_scaled = 1000,
                              threshold_bp = 1000,
                              rgi_card_db = "../localDB", rgi_aligner = "kma",
                              rgi_include_wildcard = FALSE,
                              rgi_include_other_models = FALSE,
                              rgi_keep_bam = FALSE,
                              smash_outdir = file.path("data", "smash"),
                              sylph_outdir = file.path("data", "sylph"),
                              funprofiler_outdir =
                                file.path("data", "funprofiler"),
                              rgi_outdir = file.path("data", "rgi"),
                              working_file = "working_data.fastq.gz",
                              threads = 6, quiet = FALSE, overwrite = FALSE,
                              sra_env = "sra_env", smash_env = "smash_env",
                              sylph_env = "sylph_env",
                              funprofiler_env = "funprofiler_env",
                              rgi_env = "rgi_env") {
  process_path <- check_process_path(process_path)
  check_flag(quiet, "quiet")
  accessions <- check_runs(runs)
  check_whole_numbers(threads, "threads", single = TRUE)
  check_env(sra_env, "setup_conda_sra()")
  opts <- mget(pathway_args)
  check_pathways(process_path, opts)

  on.exit(unlink(c(working_file, funcprofiler_leftovers(working_file))),
          add = TRUE)
  paths <- build_pathways(process_path, opts)
  result <- run_pathways(
    accessions, "run_accession", paths,
    get_reads = sra_reads(working_file, threads, sra_env, quiet),
    overwrite = overwrite
  )
  invisible(result)
}

#' @rdname multiprocess
#' @export
multiprocess_local <- function(specimens, local_files,
                               process_path = c("smash", "sylph",
                                                "funprofiler"),
                               smash_k = 31, smash_scaled = 1000,
                               smash_method = "abund", seed = 42,
                               sylph_database =
                                 "../gtdb-r232-c200-dbv2.syl2db",
                               funprofiler_database =
                                 "../KOs_sketched_scaled_1000.sig.zip",
                               funprofiler_k = 11, funprofiler_scaled = 1000,
                               threshold_bp = 1000,
                               rgi_card_db = "../localDB",
                               rgi_aligner = "kma",
                               rgi_include_wildcard = FALSE,
                               rgi_include_other_models = FALSE,
                               rgi_keep_bam = FALSE,
                               smash_outdir = file.path("data", "smash"),
                               sylph_outdir = file.path("data", "sylph"),
                               funprofiler_outdir =
                                 file.path("data", "funprofiler"),
                               rgi_outdir = file.path("data", "rgi"),
                               working_file = "working_data.fastq.gz",
                               threads = 6, quiet = FALSE, overwrite = FALSE,
                               smash_env = "smash_env",
                               sylph_env = "sylph_env",
                               funprofiler_env = "funprofiler_env",
                               rgi_env = "rgi_env") {
  process_path <- check_process_path(process_path)
  check_flag(quiet, "quiet")
  ids <- check_specimens(specimens)
  check_local_files(local_files)
  check_whole_numbers(threads, "threads", single = TRUE)
  opts <- mget(pathway_args)
  check_pathways(process_path, opts)
  pairs <- match_local_reads(ids, local_files)

  plain_file <- sub("\\.gz$", "", working_file)
  gz_file <- paste0(plain_file, ".gz")
  joined <- c(gz_file, plain_file)
  on.exit(unlink(c(joined, funcprofiler_leftovers(gz_file),
                   funcprofiler_leftovers(plain_file))), add = TRUE)
  paths <- build_pathways(
    process_path, opts,
    # funcprofiler takes one file: join R1 and R2, and remove the joined
    # file once the pathway is done
    ko_reads = function(reads) join_reads(reads, gz_file, plain_file),
    ko_done = function() unlink(joined)
  )
  result <- run_pathways(
    ids, "specimen_id", paths,
    get_reads = local_reads(pairs, local_files),
    overwrite = overwrite
  )
  invisible(result)
}

# Internal helpers ---------------------------------------------------------

pathway_names <- c("smash", "sylph", "funprofiler", "rgi")

# The multiprocess_*() arguments passed on to the pathways, as a named list.
pathway_args <- c(
  "smash_k", "smash_scaled", "smash_method", "seed", "sylph_database",
  "funprofiler_database", "funprofiler_k", "funprofiler_scaled",
  "threshold_bp", "rgi_card_db", "rgi_aligner", "rgi_include_wildcard",
  "rgi_include_other_models", "rgi_keep_bam", "smash_outdir", "sylph_outdir",
  "funprofiler_outdir", "rgi_outdir", "threads", "quiet", "smash_env",
  "sylph_env", "funprofiler_env", "rgi_env"
)

check_process_path <- function(process_path) {
  if (!is.character(process_path) || length(process_path) == 0 ||
      anyNA(process_path) || !all(process_path %in% pathway_names)) {
    stop("`process_path` must be one or more of \"smash\", \"sylph\", ",
         "\"funprofiler\" and \"rgi\".", call. = FALSE)
  }
  unique(process_path)
}

# Check the arguments, environments and databases of the chosen pathways.
# `o` is the named list of multiprocess_*() arguments (see pathway_args).
check_pathways <- function(process_path, o) {
  # rethrow a single-pathway error with the multiprocess argument names
  renamed <- function(expr, prefix, args) {
    tryCatch(expr, error = function(e) {
      stop(prefix_args(conditionMessage(e), prefix, args), call. = FALSE)
    })
  }
  if ("smash" %in% process_path) {
    renamed(check_sketch_args(o$smash_k, o$smash_scaled, o$smash_method,
                              o$seed),
            "smash_", c("k", "scaled", "method"))
    check_env(o$smash_env, "setup_conda_sourmash()")
  }
  if ("sylph" %in% process_path) {
    renamed(check_database(o$sylph_database, "sylph database"),
            "sylph_", "database")
    check_env(o$sylph_env, "setup_conda_sylph()")
  }
  if ("funprofiler" %in% process_path) {
    renamed(check_ko_args(o$funprofiler_k, o$funprofiler_scaled,
                          o$threshold_bp),
            "funprofiler_", c("k", "scaled"))
    renamed(check_database(o$funprofiler_database, "KO database"),
            "funprofiler_", "database")
    check_env(o$funprofiler_env, "setup_conda_funprofiler()")
    renamed(check_ko_database(o$funprofiler_database, o$funprofiler_k,
                              o$funprofiler_scaled, o$funprofiler_env),
            "funprofiler_", c("k", "scaled"))
  }
  if ("rgi" %in% process_path) {
    rgi_flags <- c("aligner", "include_wildcard", "include_other_models",
                   "keep_bam")
    renamed(check_rgi_args(o$rgi_aligner, o$rgi_include_wildcard,
                           o$rgi_include_other_models, o$rgi_keep_bam),
            "rgi_", rgi_flags)
    renamed(check_card_db(o$rgi_card_db, o$rgi_include_wildcard,
                          o$rgi_include_other_models),
            "rgi_", "card_db")
    check_env(o$rgi_env, "setup_conda_rgi()")
  }
  invisible(process_path)
}

# Rename `k` to `smash_k` etc. in a single-pathway error message.
prefix_args <- function(msg, prefix, args) {
  for (a in args) {
    msg <- gsub(paste0("`", a, "`"), paste0("`", prefix, a, "`"), msg,
                fixed = TRUE)
  }
  msg
}

# One list per chosen pathway, in process_path order, with: combos (its
# output parameters, with columns process, k, scaled, method and aligner),
# outputs (id -> paths), work (as for process_samples()) and done (status
# label). `o` is the named list of multiprocess_*() arguments.
build_pathways <- function(process_path, o, ko_reads = identity,
                           ko_done = function() NULL) {
  # every pathway's combos get the same columns, NA where they don't apply
  pathway_combos <- function(process, combos) {
    out <- data.frame(process = rep(process, max(1, nrow(combos))),
                      k = NA_real_, scaled = NA_real_, method = NA_character_,
                      aligner = NA_character_, stringsAsFactors = FALSE)
    for (col in intersect(names(combos), names(out))) out[[col]] <- combos[[col]]
    out
  }
  lapply(process_path, function(p) {
    switch(
      p,
      smash = {
        combos <- sketch_combos(o$smash_k, o$smash_scaled, o$smash_method)
        dir.create(o$smash_outdir, recursive = TRUE, showWarnings = FALSE)
        list(combos = pathway_combos("smash", combos),
             outputs = sketch_outputs(o$smash_outdir, combos, o$seed),
             work = sketch_work(combos, o$seed, o$smash_env, o$quiet),
             done = "sketched")
      },
      sylph = {
        dir.create(o$sylph_outdir, recursive = TRUE, showWarnings = FALSE)
        list(combos = pathway_combos("sylph", one_output()),
             outputs = sylph_outputs(o$sylph_outdir),
             work = sylph_work(o$sylph_database, o$threads, o$sylph_env,
                               o$quiet),
             done = "profiled")
      },
      funprofiler = {
        combos <- ko_combos(o$funprofiler_k, o$funprofiler_scaled)
        dir.create(o$funprofiler_outdir, recursive = TRUE,
                   showWarnings = FALSE)
        work <- ko_work(combos, o$funprofiler_database, o$threshold_bp,
                        o$funprofiler_env, o$quiet)
        list(combos = pathway_combos("funprofiler", combos),
             outputs = ko_outputs(o$funprofiler_outdir, combos),
             work = function(id, reads, todo, outs, label) {
               on.exit(ko_done(), add = TRUE)
               work(id, ko_reads(reads), todo, outs, label)
             },
             done = "profiled")
      },
      rgi = {
        combos <- rgi_combos(o$rgi_aligner, o$rgi_include_wildcard,
                             o$rgi_include_other_models)
        dir.create(o$rgi_outdir, recursive = TRUE, showWarnings = FALSE)
        list(combos = pathway_combos("rgi", combos),
             outputs = rgi_outputs(o$rgi_outdir, combos),
             work = rgi_work(combos, o$rgi_card_db, o$rgi_keep_bam,
                             o$threads, o$rgi_env, o$quiet),
             done = "mapped")
      }
    )
  })
}

# Run the pathways on each sample with process_samples(): one set of reads
# per sample, then each pathway on its own outputs. A pathway's error fails
# only that pathway's outputs.
run_pathways <- function(ids, id_col, paths, get_reads, overwrite) {
  combos <- do.call(rbind, lapply(paths, `[[`, "combos"))
  rownames(combos) <- NULL
  which_path <- rep(seq_along(paths),
                    vapply(paths, function(p) nrow(p$combos), integer(1)))
  done <- rep(vapply(paths, `[[`, character(1), "done"),
              vapply(paths, function(p) nrow(p$combos), integer(1)))

  process_samples(
    ids, id_col, combos,
    outputs = function(id) {
      unlist(lapply(paths, function(p) p$outputs(id)), use.names = FALSE)
    },
    get_reads = get_reads,
    work = function(id, reads, todo, outs, label) {
      problems <- rep(NA_character_, length(outs))
      for (j in seq_along(paths)) {
        rows <- which_path == j
        if (!any(todo[rows])) next
        problem <- tryCatch({
          res <- paths[[j]]$work(id, reads, todo[rows], outs[rows], label)
          if (inherits(res, "output_problems")) unclass(res) else
            rep(NA_character_, sum(rows))
        }, error = function(e) rep(conditionMessage(e), sum(rows)))
        problems[rows & todo] <- problem[todo[rows]]
        # this pathway's finished outputs are kept even if a later pathway
        # is interrupted
        unlink(incomplete_markers(outs[rows & todo & is.na(problems)]))
      }
      output_problems(problems)
    },
    output_col = "output", done = done, overwrite = overwrite
  )
}
