#' Functionally profile SRA runs with fmh-funprofiler, one run at a time
#'
#' Downloads each SRA run in `runs`, profiles its KEGG Orthology (KO) content
#' with [fmh-funprofiler](https://github.com/KoslickiLab/fmh-funprofiler)
#' (`funcprofiler`), and deletes the reads before moving on, so that only one
#' run's reads are ever stored locally. `runs` is typically the output of
#' [get_bioproject_runs()], or a filtered version of it. This is the
#' functional counterpart of [smash_runs()] and [sylph_runs()].
#'
#' The runs are processed in order with [purrr::pmap()]. For each run:
#' \enumerate{
#'   \item The run is downloaded with `prefetch` and its reads are
#'     extracted with `fasterq-dump --split-spot --skip-technical --stdout`
#'     (in `sra_env`) into a single file, `working_file`, compressed if it
#'     ends in `.gz`, as in [smash_runs()]. `working_file` is overwritten for
#'     each run.
#'   \item For each combination of `k` and `scaled`, `working_file` is
#'     profiled with
#'     `funcprofiler <working_file> <database> <k> <scaled> <output> -t <threshold_bp>`
#'     (in `funprofiler_env`). `funcprofiler` translates the reads and
#'     sketches them with `sourmash sketch translate`, compares the sketch
#'     with the KO database using `sourmash prefetch`, and reports each KO
#'     found with its relative abundance.
#'   \item The profile, a CSV file with columns `ko_id` and `abundance`, is
#'     written to `<outdir>/<run_accession>_k<k>_scale<scaled>_ko_profiles.csv`,
#'     e.g. `data/funprofiler/SRR123456_k11_scale1000_ko_profiles.csv`. A run
#'     with no KO matches gets a profile with no rows.
#' }
#' The intermediate files `funcprofiler` leaves behind (the metagenome
#' sketch and the `sourmash prefetch` output) are deleted after each run.
#' When all runs are done, `working_file` is deleted. It is also deleted if
#' the function stops early, for example on an error or interrupt.
#'
#' `k` is the *protein* k-mer size: `funcprofiler` accepts 7, 11 and 15
#' (DNA k-mer sizes 21, 33 and 45), which the pre-built KEGG sketches
#' (<https://zenodo.org/records/10981414>) all include. `scaled` must be at
#' least the database's scaled value (1000 for
#' `KOs_sketched_scaled_1000.sig.zip`); the same record has sketches at
#' scaled values from 10 to 500, one file per `k`. (Version 1 of the record,
#' <https://zenodo.org/records/10045253>, has the same
#' `KOs_sketched_scaled_1000.sig.zip`, but only scaled = 1000 and 500.)
#' Before downloading
#' anything, `funprofiler_runs()` reads the database's manifest (with
#' `sourmash sig fileinfo`) and stops with an error if it has no protein
#' sketches for a requested `k`, or if a requested `scaled` is smaller than
#' the database's. `funcprofiler` does not check this itself: it would write
#' an empty profile for a missing `k`, and silently compare a smaller
#' `scaled` at the database's value. Several values of `k`
#' or `scaled` give one profile per combination; each combination is a
#' separate `funcprofiler` run over the reads.
#'
#' See [smash_runs()] for the disk space the download needs, and for
#' skipping compression with a plain `working_file` such as
#' `"working_data.fastq"`.
#'
#' `prefetch`, `fasterq-dump` and `funcprofiler` print progress to the
#' console as they run. With `quiet = TRUE` that output is hidden; if a step
#' fails, its last lines are included in the failure message. The one-line
#' progress messages from `funprofiler_runs()` itself are shown either way,
#' and can be hidden with [suppressMessages()].
#'
#' A run that fails to download or profile is reported with a warning and
#' recorded in the result; the remaining runs are still processed.
#' Each failure is also reported straight away, with a
#' `[3/120] SRR...: FAILED: <reason>` message, since R shows warnings only
#' once the whole call has finished; the reason is kept in the result's
#' `message` column.
#' Profiles
#' that already exist (for the same run, `k` and `scaled`) are skipped unless
#' `overwrite = TRUE`, so an interrupted job can be restarted with the same
#' call. A run is downloaded only if at least one of its profiles still needs
#' to be made. Profiles left unfinished by an interrupted, killed or crashed R
#' session are made again, not skipped (see [smash_runs()]).
#'
#' @inheritSection smash_runs Retries and resumed downloads
#' @inheritParams smash_runs
#' @param database Path to a KO reference sketch (`.sig.zip` or `.sbt.zip`)
#'   for `funcprofiler`. Defaults to `"../KOs_sketched_scaled_1000.sig.zip"`.
#' @param k Protein k-mer size(s): 7, 11 and/or 15, each of which must be in
#'   `database`. Defaults to 11.
#' @param scaled Scaled value(s) for the FracMinHash sketch, each at least
#'   the scaled value of `database`. Defaults to 1000.
#' @param threshold_bp Minimum estimated overlap, in base pairs, for a KO to
#'   be reported (`funcprofiler -t`). Larger values are faster but less
#'   sensitive. Defaults to 1000, as in `funcprofiler`.
#' @param outdir Directory for the profile files. Created if needed.
#' @param threads Number of threads for `fasterq-dump` and `pigz`.
#' @param quiet If `TRUE`, hide the console output of `prefetch`,
#'   `fasterq-dump` and `funcprofiler`. Defaults to `FALSE`.
#' @param overwrite If `TRUE`, make profiles that already exist again. If
#'   `FALSE` (the default), skip them.
#' @param funprofiler_env Conda environment with fmh-funprofiler (see
#'   [setup_conda_funprofiler()]).
#'
#' @return A tibble with one row per run and combination of `k` and `scaled`,
#'   invisibly, with columns `run_accession`, `k`, `scaled`, `profile` (path
#'   to the profile file, `NA` if it failed), `status` (`"profiled"`,
#'   `"skipped"` or `"failed"`) and `message` (why it failed, otherwise `NA`).
#' @seealso [get_bioproject_runs()] to list the runs in a BioProject, and
#'   [funprofiler_local()] for local paired-end reads.
#' @export
#' @examples
#' \dontrun{
#' runs <- get_bioproject_runs("PRJNA123456")
#' res <- funprofiler_runs(runs[runs$library_strategy == "WGS", ])
#'
#' # one table with every run's KO profile
#' kos <- do.call(rbind, lapply(seq_len(nrow(res)), function(i) {
#'   p <- utils::read.csv(res$profile[i])
#'   if (nrow(p)) cbind(run_accession = res$run_accession[i], p)
#' }))
#' }
funprofiler_runs <- function(runs,
                             database = "../KOs_sketched_scaled_1000.sig.zip",
                             k = 11, scaled = 1000, threshold_bp = 1000,
                             outdir = file.path("data", "funprofiler"),
                             working_file = "working_data.fastq.gz",
                             threads = 6, quiet = FALSE, overwrite = FALSE,
                             retries = 2, retry_wait = 30,
                             sra_env = "sra_env",
                             funprofiler_env = "funprofiler_env") {
  check_flag(quiet, "quiet")
  check_retries(retries, retry_wait)
  accessions <- check_runs(runs)
  check_ko_args(k, scaled, threshold_bp)
  check_whole_numbers(threads, "threads", single = TRUE)
  check_database(database, "KO database")
  check_env(sra_env, "setup_conda_sra()")
  check_env(funprofiler_env, "setup_conda_funprofiler()")
  check_ko_database(database, k, scaled, funprofiler_env)

  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(c(working_file, funcprofiler_leftovers(working_file))),
          add = TRUE)

  combos <- ko_combos(k, scaled)
  result <- process_samples(
    accessions, "run_accession", combos,
    outputs = ko_outputs(outdir, combos),
    get_reads = sra_reads(working_file, threads, sra_env, quiet),
    work = ko_work(combos, database, threshold_bp, funprofiler_env, quiet),
    output_col = "profile", done = "profiled", overwrite = overwrite,
    retries = retries, retry_wait = retry_wait
  )
  invisible(result)
}

# Internal helpers ---------------------------------------------------------

check_ko_args <- function(k, scaled, threshold_bp) {
  check_whole_numbers(k, "k")
  if (!all(k %in% c(7, 11, 15))) {
    stop("`k` must be 7, 11 or 15 (protein k-mer sizes).", call. = FALSE)
  }
  check_whole_numbers(scaled, "scaled")
  check_whole_numbers(threshold_bp, "threshold_bp", single = TRUE)
}

ko_combos <- function(k, scaled) {
  expand.grid(scaled = unique(scaled), k = unique(k),
              KEEP.OUT.ATTRS = FALSE)[, c("k", "scaled")]
}

ko_outputs <- function(outdir, combos) {
  suffixes <- ko_profile_suffix(combos$k, combos$scaled)
  function(id) file.path(outdir, paste0(id, suffixes))
}

# funcprofiler takes one reads file, run once per k/scaled combination.
ko_work <- function(combos, database, threshold_bp, env_name, quiet,
                    what = "profiling") {
  function(id, reads, todo, outs, label) {
    for (i in which(todo)) {
      message(label, ": ", what, " (k=", combos$k[i], ", scaled=",
              combos$scaled[i], ") ...")
      profile_kos(reads, outs[i], database, combos$k[i], combos$scaled[i],
                  threshold_bp, env_name, quiet)
    }
  }
}

# Stop unless `database` has protein sketches for every `k`, at a scaled
# value no larger than every `scaled` (a query can be downsampled to match a
# coarser database, but not the other way round). funcprofiler itself does
# not check this: a missing k gives an empty profile, and a smaller scaled is
# silently compared at the database's scaled.
check_ko_database <- function(database, k, scaled, env_name) {
  sketches <- ko_database_sketches(database, env_name)
  protein <- sketches[sketches$moltype == "protein", ]
  if (nrow(protein) == 0) {
    stop("The KO database ", database, " has no protein sketches.",
         call. = FALSE)
  }
  available <- sort(unique(protein$ksize))
  missing_k <- setdiff(k, available)
  if (length(missing_k)) {
    stop("`k` = ", paste(missing_k, collapse = ", "), " is not in the KO ",
         "database ", database, ", which has protein sketches for k = ",
         paste(available, collapse = ", "), ".", call. = FALSE)
  }
  for (k_i in unique(k)) {
    db_scaled <- min(protein$scaled[protein$ksize == k_i])
    too_small <- scaled[scaled < db_scaled]
    if (length(too_small)) {
      stop("`scaled` = ", paste(too_small, collapse = ", "), " is smaller ",
           "than the KO database's scaled value (", db_scaled, " for k = ",
           k_i, "), so it would be compared at scaled = ", db_scaled,
           ". Use `scaled` >= ", db_scaled, ", or a database sketched at a ",
           "smaller scaled value.", call. = FALSE)
    }
  }
  invisible(protein)
}

# The kinds of sketch in a sourmash database, from its manifest
# (`sourmash sig fileinfo --json-out`): a data frame with columns ksize,
# moltype and scaled.
ko_database_sketches <- function(database, env_name) {
  # a failure is reported below, so drop system2()'s own warning
  out <- suppressWarnings(run_conda(
    c("run", "-n", env_name, "sourmash", "-q", "sig", "fileinfo",
      "--json-out", database),
    stdout = TRUE, stderr = FALSE
  ))
  status <- attr(out, "status")
  json <- paste(out, collapse = "")
  if ((!is.null(status) && status != 0) ||
      !grepl('"sketch_info"', json, fixed = TRUE)) {
    stop("Could not read the KO database ", database,
         " with `sourmash sig fileinfo`.", call. = FALSE)
  }
  info <- sub('.*"sketch_info"\\s*:\\s*\\[(.*)\\].*', "\\1", json)
  entries <- regmatches(info, gregexpr("\\{[^{}]*\\}", info))[[1]]
  field <- function(key, pattern) {
    vapply(entries, function(e) {
      rx <- paste0('"', key, '"\\s*:\\s*', pattern)
      m <- regmatches(e, regexec(rx, e))[[1]]
      if (length(m) == 2) m[[2]] else NA_character_
    }, character(1), USE.NAMES = FALSE)
  }
  data.frame(ksize = as.numeric(field("ksize", "([0-9]+)")),
             moltype = field("moltype", '"([^"]*)"'),
             scaled = as.numeric(field("scaled", "([0-9]+)")),
             stringsAsFactors = FALSE)
}

# File name ending recording the profile parameters, e.g.
# "_k11_scale1000_ko_profiles.csv"; vectorised over k and scaled.
ko_profile_suffix <- function(k, scaled) {
  num <- function(x) format(x, scientific = FALSE, trim = TRUE)
  paste0("_k", num(k), "_scale", num(scaled), "_ko_profiles.csv")
}

# funcprofiler writes its metagenome sketch next to the reads, as
# <reads>_sketch_<time>.sig.zip, and does not remove it.
funcprofiler_leftovers <- function(reads) {
  Sys.glob(paste0(reads, "_sketch_*.sig.zip"))
}

# Profile a reads file's KOs into `profile`.
profile_kos <- function(reads, profile, database, k, scaled, threshold_bp,
                        env_name, quiet = FALSE) {
  prefetch <- tempfile("prefetch", fileext = ".csv")
  path <- reads_paths(reads)
  on.exit(unlink(c(prefetch, funcprofiler_leftovers(path))), add = TRUE)
  num <- function(x) format(x, scientific = FALSE, trim = TRUE)

  status <- run_tool(c(
    "funcprofiler", path, database, num(k), num(scaled), profile,
    "-t", num(threshold_bp), "-p", prefetch
  ), env_name, reads, quiet = quiet)
  if (status != 0 || !file.exists(profile)) {
    step_error(stream_step("funcprofiler", reads), status)
  }
  invisible(profile)
}
