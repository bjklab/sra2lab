#' Run several processing pathways on each SRA run or local specimen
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
#' For SRA runs, each run is downloaded once with `prefetch` and its reads
#' extracted into `working_file` with `fasterq-dump` (as in [smash_runs()],
#' compressed if `working_file` ends in `.gz`), which every pathway then
#' reads; it is deleted at the end. For local reads, R1 and R2 are found as in [smash_local()]; the
#' smash, sylph and rgi pathways read the pair directly, and the funprofiler
#' pathway joins them into `working_file` first. If the files are not
#' labelled `_R1` and `_R2`, set `read_labels`, e.g. to `c("_1", "_2")`. If each specimen's reads
#' are already combined in one file, set `layout` (see [smash_local()], and
#' [rgi_local()] for what it means for RGI).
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
#' With `parallel = TRUE`, a sample's pathways run at the same time rather
#' than one after another, each in its own forked R process (with
#' [parallel::mcparallel()]), all reading the same reads; the next sample
#' starts once all of them have finished. This can make each sample several
#' times faster, but the tools then compete for the computer's processors and
#' memory: each tool still uses `threads` threads, and the memory needed is
#' that of all the chosen tools together (for example, sylph's database and
#' RGI's CARD index at once), so consider a smaller `threads`, and use
#' `parallel = FALSE` if memory is short. A pathway that fails, or whose
#' process is killed (for example, for running out of memory), is recorded
#' as `"failed"` without stopping the others. An interrupt (Esc or Ctrl-C)
#' stops all of the sample's pathways and the tools they are running; the
#' outputs of pathways that had already finished are kept, and the rest are
#' made by the next call. Progress messages are labelled
#' with the pathway (for example, `[1/8] SRR123 [sylph]`), but the tools'
#' console output is interleaved, so `quiet = TRUE` makes the console easier
#' to read. Forking is not available on Windows, where `parallel = TRUE`
#' gives a warning and runs the pathways one after another. The outputs are
#' the same either way.
#'
#' Some IDEs do not allow forking, or do not support it well. Positron
#' refuses it ("Can't fork the R session in Positron"), and RStudio advises
#' against it. In those, `parallel = TRUE` can fail every sample, each with
#' that error as its `message`, after its reads have been downloaded. So
#' with `parallel = TRUE`, run the call in a script from a terminal, outside
#' the IDE, for example with `Rscript run_pathways.R` (or with
#' `nohup Rscript run_pathways.R > run_pathways.log 2>&1 &` for a long job
#' that should keep going after the terminal is closed). In an IDE's
#' console, use `parallel = FALSE`.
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
#'   pathway of `multiprocess_local()`. For `multiprocess_runs()`, a name
#'   ending in `.gz` (the default) compresses the reads, and a plain name
#'   (e.g. `"working_data.fastq"`) skips compression, which is faster but
#'   takes several times the disk space.
#' @param threads Number of threads for `fasterq-dump`, `pigz`, `sylph sketch`,
#'   `sylph profile` and `rgi bwt` (for each of them, so with
#'   `parallel = TRUE`, sylph and RGI together use up to twice as many).
#' @param parallel If `TRUE`, run each sample's pathways at the same time
#'   (see Details). Defaults to `FALSE`, which runs them one after another.
#'   Use `TRUE` from `Rscript` in a terminal, not from an IDE such as
#'   Positron or RStudio, where forking fails or is unreliable.
#' @param quiet If `TRUE`, hide the tools' console output. Defaults to
#'   `FALSE`.
#' @param overwrite If `TRUE`, make outputs that already exist again. If
#'   `FALSE` (the default), skip them.
#' @param retries For `multiprocess_runs()`, how many more times to try a
#'   run whose download, or any pathway, fails before recording it as
#'   failed (default 2; 0 for no retries). A retry redoes only what failed:
#'   only the failed pathways, with the same reads if they were downloaded.
#'   A download that fails is kept and resumed; see [smash_runs()],
#'   "Retries and resumed downloads".
#' @param retry_wait For `multiprocess_runs()`, seconds to wait before the
#'   first retry of a run (default 30); each later retry waits twice as
#'   long as the one before.
#' @inheritParams smash_runs
#' @inheritParams local_reads
#' @param layout How each specimen's reads are stored: `"paired"` (the
#'   default), in separate R1 and R2 files; `"interleaved"`, in one file with
#'   R1 and R2 alternating; or `"single"`, in one file of merged, concatenated
#'   or single-end reads. See [smash_local()].
#' @param read_labels The text that marks R1 and R2 files, in that order, at
#'   the end of their names (before any `_001` and the `.fastq` or `.fq`
#'   ending). Defaults to `c("_R1", "_R2")`; use `c("_1", "_2")` for files
#'   such as `S-01_1.fastq.gz` and `S-01_2.fastq.gz`. See [smash_local()].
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
#' # all four at the same time for each run, with fewer threads per tool
#' res <- multiprocess_runs(
#'   wgs, process_path = c("smash", "sylph", "funprofiler", "rgi"),
#'   parallel = TRUE, threads = 4, quiet = TRUE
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
                              threads = 6, parallel = FALSE, quiet = FALSE,
                              overwrite = FALSE,
                              retries = 2, retry_wait = 30,
                              sra_env = "sra_env", smash_env = "smash_env",
                              sylph_env = "sylph_env",
                              funprofiler_env = "funprofiler_env",
                              rgi_env = "rgi_env") {
  process_path <- check_process_path(process_path)
  check_flag(quiet, "quiet")
  check_retries(retries, retry_wait)
  parallel <- check_parallel(parallel)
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
    overwrite = overwrite, parallel = parallel,
    retries = retries, retry_wait = retry_wait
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
                               threads = 6, parallel = FALSE, quiet = FALSE,
                               overwrite = FALSE,
                               smash_env = "smash_env",
                               sylph_env = "sylph_env",
                               funprofiler_env = "funprofiler_env",
                               rgi_env = "rgi_env", layout = "paired",
                               read_labels = c("_R1", "_R2")) {
  process_path <- check_process_path(process_path)
  check_flag(quiet, "quiet")
  parallel <- check_parallel(parallel)
  check_layout(layout, if ("rgi" %in% process_path) rgi_aligner)
  check_read_labels(read_labels)
  ids <- check_specimens(specimens)
  check_local_files(local_files)
  check_whole_numbers(threads, "threads", single = TRUE)
  opts <- mget(pathway_args)
  check_pathways(process_path, opts)
  pairs <- match_local_reads(ids, local_files, layout, read_labels)

  plain_file <- sub("\\.gz$", "", working_file)
  gz_file <- paste0(plain_file, ".gz")
  joined <- c(gz_file, plain_file)
  if ("funprofiler" %in% process_path) check_working_file(joined, pairs)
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
    get_reads = local_reads(pairs, local_files, layout),
    overwrite = overwrite, parallel = parallel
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
# only that pathway's outputs. With `parallel = TRUE`, the sample's pathways
# run at the same time, each in a forked R process (see run_forked()).
run_pathways <- function(ids, id_col, paths, get_reads, overwrite,
                         parallel = FALSE, retries = 0, retry_wait = 30) {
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
      # run pathway j; returns one problem (or NA) per output of the pathway
      run_one <- function(j, label) {
        rows <- which_path == j
        problem <- tryCatch({
          res <- paths[[j]]$work(id, reads, todo[rows], outs[rows], label)
          if (inherits(res, "output_problems")) unclass(res) else
            rep(NA_character_, sum(rows))
        }, error = function(e) rep(conditionMessage(e), sum(rows)))
        # this pathway's finished outputs are kept even if another pathway
        # is interrupted
        unlink(incomplete_markers(outs[rows][todo[rows] & is.na(problem)]))
        problem
      }
      active <- Filter(function(j) any(todo[which_path == j]),
                       seq_along(paths))
      problems <- rep(NA_character_, length(outs))
      if (isTRUE(parallel) && length(active) > 1) {
        results <- run_forked(active, function(j) {
          run_one(j, paste0(label, " [", paths[[j]]$combos$process[[1]], "]"))
        })
      } else {
        results <- lapply(active, run_one, label = label)
      }
      for (i in seq_along(active)) {
        rows <- which_path == active[[i]]
        problems[rows & todo] <- forked_result(results[i], sum(rows))[todo[rows]]
      }
      output_problems(problems)
    },
    output_col = "output", done = done, overwrite = overwrite,
    retries = retries, retry_wait = retry_wait
  )
}

# Run f(j) for each j in `jobs`, each in a forked R process, and return
# their results in order (NULL for a process that died without one). Forked
# R processes ignore SIGINT, and so do the tools they start, so an interrupt
# (or error) here would leave the tools running, and writing outputs after
# process_samples() has removed them: on the way out, kill every process
# started for the jobs.
run_forked <- function(jobs, f) {
  forks <- lapply(jobs, function(j) parallel::mcparallel(f(j)))
  pids <- vapply(forks, function(x) x$pid, integer(1))
  finished <- FALSE
  on.exit(if (!finished) {
    kill_process_trees(pids)
    # reap the killed processes, which have no results to deliver
    suppressWarnings(parallel::mccollect(forks, wait = TRUE, timeout = 10))
  }, add = TRUE)
  results <- parallel::mccollect(forks, wait = TRUE)
  finished <- TRUE
  lapply(as.character(pids), function(pid) results[[pid]])
}

# Send SIGTERM to the processes `pids` and all of their descendants.
kill_process_trees <- function(pids) {
  table <- tryCatch(
    suppressWarnings(system2("ps", c("-A", "-o", "pid=,ppid="),
                             stdout = TRUE, stderr = FALSE)),
    error = function(e) character()
  )
  fields <- strsplit(trimws(table), "\\s+")
  fields <- fields[lengths(fields) == 2]
  pid <- as.integer(vapply(fields, `[`, "", 1))
  ppid <- as.integer(vapply(fields, `[`, "", 2))
  tree <- pids
  repeat {
    children <- setdiff(pid[ppid %in% tree], tree)
    if (length(children) == 0) break
    tree <- c(tree, children)
  }
  tools::pskill(tree, tools::SIGTERM)
  invisible(tree)
}

# One pathway's problems from lapply() or run_forked(): a forked process that
# died (for example, killed for running out of memory) returns NULL or an
# error instead.
forked_result <- function(result, n) {
  p <- result[[1]]
  if (inherits(p, "try-error")) {
    cond <- attr(p, "condition")
    msg <- if (inherits(cond, "condition")) conditionMessage(cond) else
      trimws(as.character(p))
    return(rep(paste0("the parallel process failed: ", msg), n))
  }
  if (!is.character(p) || length(p) != n) {
    return(rep(paste("the parallel process stopped without a result",
                     "(it may have been killed, for example for running out",
                     "of memory)"), n))
  }
  p
}

# multiprocess_*(parallel = TRUE) forks R processes, which Windows cannot.
check_parallel <- function(parallel, os = .Platform$OS.type) {
  check_flag(parallel, "parallel")
  if (parallel && os == "windows") {
    warning("`parallel = TRUE` is not supported on Windows; running the ",
            "pathways one after another.", call. = FALSE)
    return(FALSE)
  }
  parallel
}
