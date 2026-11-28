#' Run several processing pathways on each SRA run or local read pair
#'
#' `multiprocess_runs()` and `multiprocess_local()` combine [smash_runs()],
#' [sylph_runs()] and [funprofiler_runs()] (or [smash_local()],
#' [sylph_local()] and [funprofiler_local()]) so that each sample's reads are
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
#' smash and sylph pathways read the pair directly, and the funprofiler
#' pathway joins them into `working_file` first.
#'
#' Arguments that mean different things for different tools are prefixed
#' with the pathway's name: `smash_k` and `smash_scaled` are DNA k-mer sizes
#' and scaled values for sourmash, while `funprofiler_k` and
#' `funprofiler_scaled` are protein k-mer sizes and scaled values for
#' `funcprofiler`. Arguments for pathways not in `process_path` are ignored,
#' and only the conda environments and databases of the chosen pathways need
#' to exist. Every chosen pathway's arguments, environments and databases are
#' checked before any reads are downloaded.
#'
#' Outputs that already exist are skipped unless `overwrite = TRUE`, and a
#' sample is downloaded only if at least one of its outputs still needs to be
#' made. If one pathway fails for a sample (for example, sylph), its outputs
#' are recorded as `"failed"` with a warning, but the other pathways' outputs
#' for that sample are still made. If the download (or, for local reads,
#' finding the read pair) fails, all of that sample's outputs fail.
#'
#' @param process_path The pathways to run: one or more of `"smash"`,
#'   `"sylph"` and `"funprofiler"`. Defaults to all three.
#' @param smash_k,smash_scaled,smash_method,seed The `k`, `scaled`, `method`
#'   and `seed` of [smash_runs()].
#' @param sylph_database The `database` of [sylph_runs()].
#' @param funprofiler_database,funprofiler_k,funprofiler_scaled,threshold_bp
#'   The `database`, `k`, `scaled` and `threshold_bp` of
#'   [funprofiler_runs()].
#' @param smash_outdir,sylph_outdir,funprofiler_outdir Output directories for
#'   each pathway, with the same defaults as the single-pathway functions.
#' @param working_file Path of the temporary reads file: the downloaded reads
#'   for `multiprocess_runs()`, or the joined R1 and R2 for the funprofiler
#'   pathway of `multiprocess_local()`.
#' @param threads Number of threads for `fasterq-dump`, `sylph sketch` and
#'   `sylph profile`.
#' @param quiet If `TRUE`, hide the tools' console output. Defaults to
#'   `FALSE`.
#' @param overwrite If `TRUE`, make outputs that already exist again. If
#'   `FALSE` (the default), skip them.
#' @inheritParams smash_runs
#' @inheritParams local_reads
#' @param funprofiler_env Conda environment with fmh-funprofiler (see
#'   [setup_conda_funprofiler()]).
#'
#' @return A tibble with one row per sample and output file, invisibly, with
#'   columns `run_accession` (`multiprocess_runs()`) or `specimen_id`
#'   (`multiprocess_local()`), `process` (`"smash"`, `"sylph"` or
#'   `"funprofiler"`), `k`, `scaled` and `method` (the parameters of that
#'   output, `NA` where they do not apply), `output` (path to the output file,
#'   `NA` if it failed), `status` (`"sketched"`, `"profiled"`, `"skipped"` or
#'   `"failed"`) and `message` (why it failed, otherwise `NA`).
#' @seealso [smash_runs()], [sylph_runs()], [funprofiler_runs()] and
#'   [smash_local()] for the single pathways.
#' @name multiprocess
#' @examples
#' \dontrun{
#' runs <- get_bioproject_runs("PRJNA123456")
#' wgs <- runs[runs$library_strategy == "WGS", ]
#'
#' # sourmash signatures and sylph profiles from one download per run
#' res <- multiprocess_runs(wgs, process_path = c("smash", "sylph"))
#'
#' # all three, with two k-mer sizes for sourmash
#' res <- multiprocess_runs(wgs, smash_k = c(21, 31))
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
                              smash_outdir = file.path("data", "smash"),
                              sylph_outdir = file.path("data", "sylph"),
                              funprofiler_outdir =
                                file.path("data", "funprofiler"),
                              working_file = "working_data.fastq.gz",
                              threads = 6, quiet = FALSE, overwrite = FALSE,
                              sra_env = "sra_env", smash_env = "smash_env",
                              sylph_env = "sylph_env",
                              funprofiler_env = "funprofiler_env") {
  process_path <- check_process_path(process_path)
  check_flag(quiet, "quiet")
  accessions <- check_runs(runs)
  check_whole_numbers(threads, "threads", single = TRUE)
  check_env(sra_env, "setup_conda_sra()")
  check_pathways(process_path, smash_k, smash_scaled, smash_method, seed,
                 sylph_database, funprofiler_database, funprofiler_k,
                 funprofiler_scaled, threshold_bp, smash_env, sylph_env,
                 funprofiler_env)

  on.exit(unlink(c(working_file, funcprofiler_leftovers(working_file))),
          add = TRUE)
  paths <- build_pathways(
    process_path, smash_k, smash_scaled, smash_method, seed, sylph_database,
    funprofiler_database, funprofiler_k, funprofiler_scaled, threshold_bp,
    smash_outdir, sylph_outdir, funprofiler_outdir, threads, quiet,
    smash_env, sylph_env, funprofiler_env
  )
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
                               smash_outdir = file.path("data", "smash"),
                               sylph_outdir = file.path("data", "sylph"),
                               funprofiler_outdir =
                                 file.path("data", "funprofiler"),
                               working_file = "working_data.fastq.gz",
                               threads = 6, quiet = FALSE, overwrite = FALSE,
                               smash_env = "smash_env",
                               sylph_env = "sylph_env",
                               funprofiler_env = "funprofiler_env") {
  process_path <- check_process_path(process_path)
  check_flag(quiet, "quiet")
  ids <- check_specimens(specimens)
  check_local_files(local_files)
  check_whole_numbers(threads, "threads", single = TRUE)
  check_pathways(process_path, smash_k, smash_scaled, smash_method, seed,
                 sylph_database, funprofiler_database, funprofiler_k,
                 funprofiler_scaled, threshold_bp, smash_env, sylph_env,
                 funprofiler_env)
  pairs <- match_local_reads(ids, local_files)

  plain_file <- sub("\\.gz$", "", working_file)
  gz_file <- paste0(plain_file, ".gz")
  joined <- c(gz_file, plain_file)
  on.exit(unlink(c(joined, funcprofiler_leftovers(gz_file),
                   funcprofiler_leftovers(plain_file))), add = TRUE)
  paths <- build_pathways(
    process_path, smash_k, smash_scaled, smash_method, seed, sylph_database,
    funprofiler_database, funprofiler_k, funprofiler_scaled, threshold_bp,
    smash_outdir, sylph_outdir, funprofiler_outdir, threads, quiet,
    smash_env, sylph_env, funprofiler_env,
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

pathway_names <- c("smash", "sylph", "funprofiler")

check_process_path <- function(process_path) {
  if (!is.character(process_path) || length(process_path) == 0 ||
      anyNA(process_path) || !all(process_path %in% pathway_names)) {
    stop("`process_path` must be one or more of \"smash\", \"sylph\" and ",
         "\"funprofiler\".", call. = FALSE)
  }
  unique(process_path)
}

# Check the arguments, environments and databases of the chosen pathways.
check_pathways <- function(process_path, smash_k, smash_scaled, smash_method,
                           seed, sylph_database, funprofiler_database,
                           funprofiler_k, funprofiler_scaled, threshold_bp,
                           smash_env, sylph_env, funprofiler_env) {
  if ("smash" %in% process_path) {
    tryCatch(check_sketch_args(smash_k, smash_scaled, smash_method, seed),
             error = function(e) stop(prefix_args(conditionMessage(e),
                                                  "smash_", c("k", "scaled", "method")),
                                      call. = FALSE))
    check_env(smash_env, "setup_conda_sourmash()")
  }
  if ("sylph" %in% process_path) {
    tryCatch(check_database(sylph_database, "sylph database"),
             error = function(e) stop(sub("`database`", "`sylph_database`",
                                          conditionMessage(e), fixed = TRUE),
                                      call. = FALSE))
    check_env(sylph_env, "setup_conda_sylph()")
  }
  if ("funprofiler" %in% process_path) {
    tryCatch(check_ko_args(funprofiler_k, funprofiler_scaled, threshold_bp),
             error = function(e) stop(prefix_args(conditionMessage(e),
                                                  "funprofiler_", c("k", "scaled")),
                                      call. = FALSE))
    tryCatch(check_database(funprofiler_database, "KO database"),
             error = function(e) stop(sub("`database`",
                                          "`funprofiler_database`",
                                          conditionMessage(e), fixed = TRUE),
                                      call. = FALSE))
    check_env(funprofiler_env, "setup_conda_funprofiler()")
    tryCatch(check_ko_database(funprofiler_database, funprofiler_k,
                               funprofiler_scaled, funprofiler_env),
             error = function(e) stop(prefix_args(conditionMessage(e),
                                                  "funprofiler_", c("k", "scaled")),
                                      call. = FALSE))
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
# output parameters, with columns process, k, scaled and method), outputs
# (id -> paths), work (as for process_samples()) and done (status label).
build_pathways <- function(process_path, smash_k, smash_scaled, smash_method,
                           seed, sylph_database, funprofiler_database,
                           funprofiler_k, funprofiler_scaled, threshold_bp,
                           smash_outdir, sylph_outdir, funprofiler_outdir,
                           threads, quiet, smash_env, sylph_env,
                           funprofiler_env, ko_reads = identity,
                           ko_done = function() NULL) {
  lapply(process_path, function(p) {
    switch(
      p,
      smash = {
        combos <- sketch_combos(smash_k, smash_scaled, smash_method)
        dir.create(smash_outdir, recursive = TRUE, showWarnings = FALSE)
        list(combos = data.frame(process = "smash", combos,
                                 stringsAsFactors = FALSE),
             outputs = sketch_outputs(smash_outdir, combos, seed),
             work = sketch_work(combos, seed, smash_env, quiet),
             done = "sketched")
      },
      sylph = {
        dir.create(sylph_outdir, recursive = TRUE, showWarnings = FALSE)
        list(combos = data.frame(process = "sylph", k = NA_real_,
                                 scaled = NA_real_, method = NA_character_,
                                 stringsAsFactors = FALSE),
             outputs = sylph_outputs(sylph_outdir),
             work = sylph_work(sylph_database, threads, sylph_env, quiet),
             done = "profiled")
      },
      funprofiler = {
        combos <- ko_combos(funprofiler_k, funprofiler_scaled)
        dir.create(funprofiler_outdir, recursive = TRUE, showWarnings = FALSE)
        work <- ko_work(combos, funprofiler_database, threshold_bp,
                        funprofiler_env, quiet)
        list(combos = data.frame(process = "funprofiler", combos,
                                 method = NA_character_,
                                 stringsAsFactors = FALSE),
             outputs = ko_outputs(funprofiler_outdir, combos),
             work = function(id, reads, todo, outs, label) {
               on.exit(ko_done(), add = TRUE)
               work(id, ko_reads(reads), todo, outs, label)
             },
             done = "profiled")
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
          paths[[j]]$work(id, reads, todo[rows], outs[rows], label)
          NA_character_
        }, error = function(e) conditionMessage(e))
        problems[rows & todo] <- problem
      }
      output_problems(problems)
    },
    output_col = "output", done = done, overwrite = overwrite
  )
}
