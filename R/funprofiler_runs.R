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
#'   \item The reads are downloaded with
#'     `fasterq-dump --split-spot --skip-technical --stdout` (in `sra_env`)
#'     and compressed into a single file, `working_file`, as in
#'     [smash_runs()]. `working_file` is overwritten for each run.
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
#' (<https://zenodo.org/records/10045253>) all include. `scaled` must be at
#' least the database's scaled value (1000 for
#' `KOs_sketched_scaled_1000.sig.zip`); sketches at other scaled values are
#' available from <https://zenodo.org/records/10981414>. Before downloading
#' anything, `funprofiler_runs()` reads the database's manifest (with
#' `sourmash sig fileinfo`) and stops with an error if it has no protein
#' sketches for a requested `k`, or if a requested `scaled` is smaller than
#' the database's. `funcprofiler` does not check this itself: it would write
#' an empty profile for a missing `k`, and silently compare a smaller
#' `scaled` at the database's value. Several values of `k`
#' or `scaled` give one profile per combination; each combination is a
#' separate `funcprofiler` run over the reads.
#'
#' `fasterq-dump` and `funcprofiler` print progress to the console as they
#' run. With `quiet = TRUE` that output is hidden; if a step fails, its last
#' lines are included in the failure message. The one-line progress messages
#' from `funprofiler_runs()` itself are shown either way, and can be hidden
#' with [suppressMessages()].
#'
#' A run that fails to download or profile is reported with a warning and
#' recorded in the result; the remaining runs are still processed. Profiles
#' that already exist (for the same run, `k` and `scaled`) are skipped unless
#' `overwrite = TRUE`, so an interrupted job can be restarted with the same
#' call. A run is downloaded only if at least one of its profiles still needs
#' to be made.
#'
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
#' @param threads Number of threads for `fasterq-dump`.
#' @param quiet If `TRUE`, hide the console output of `fasterq-dump` and
#'   `funcprofiler`. Defaults to `FALSE`.
#' @param overwrite If `TRUE`, make profiles that already exist again. If
#'   `FALSE` (the default), skip them.
#' @param funprofiler_env Conda environment with fmh-funprofiler (see
#'   [setup_conda_funprofiler()]).
#'
#' @return A tibble with one row per run and combination of `k` and `scaled`,
#'   invisibly, with columns `run_accession`, `k`, `scaled`, `profile` (path
#'   to the profile file, `NA` if it failed), `status` (`"profiled"`,
#'   `"skipped"` or `"failed"`) and `message` (why it failed, otherwise `NA`).
#' @seealso [get_bioproject_runs()] to list the runs in a BioProject.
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
                             sra_env = "sra_env",
                             funprofiler_env = "funprofiler_env") {
  check_flag(quiet, "quiet")
  accessions <- check_runs(runs)
  check_whole_numbers(k, "k")
  if (!all(k %in% c(7, 11, 15))) {
    stop("`k` must be 7, 11 or 15 (protein k-mer sizes).", call. = FALSE)
  }
  check_whole_numbers(scaled, "scaled")
  check_whole_numbers(threshold_bp, "threshold_bp", single = TRUE)
  check_whole_numbers(threads, "threads", single = TRUE)
  if (!is.character(database) || length(database) != 1 || is.na(database)) {
    stop("`database` must be the path to a KO reference sketch.",
         call. = FALSE)
  }
  if (!file.exists(database)) {
    stop("KO database not found: ", database, call. = FALSE)
  }
  check_env(sra_env, "setup_conda_sra()")
  check_env(funprofiler_env, "setup_conda_funprofiler()")
  check_ko_database(database, k, scaled, funprofiler_env)

  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(c(working_file, funcprofiler_leftovers(working_file))),
          add = TRUE)

  combos <- expand.grid(scaled = unique(scaled), k = unique(k),
                        KEEP.OUT.ATTRS = FALSE)[, c("k", "scaled")]
  suffixes <- ko_profile_suffix(combos$k, combos$scaled)
  n <- length(accessions)

  results <- purrr::pmap(
    list(index = seq_len(n), run_accession = accessions),
    function(index, run_accession) {
      profiles <- file.path(outdir, paste0(run_accession, suffixes))
      label <- sprintf("[%d/%d] %s", index, n, run_accession)
      todo <- isTRUE(overwrite) | !file.exists(profiles)
      out <- tibble::tibble(run_accession = run_accession, k = combos$k,
                            scaled = combos$scaled, profile = profiles,
                            status = ifelse(todo, "profiled", "skipped"),
                            message = NA_character_)
      if (!any(todo)) {
        message(label, ": ", paste(profiles, collapse = ", "),
                if (length(profiles) > 1) " exist" else " exists",
                ", skipping.")
        return(out)
      }
      problem <- tryCatch({
        message(label, ": downloading ...")
        unlink(working_file)
        download_run(run_accession, working_file, threads, sra_env, quiet)
        for (i in which(todo)) {
          message(label, ": profiling (k=", combos$k[i], ", scaled=",
                  combos$scaled[i], ") ...")
          profile_kos(working_file, profiles[i], database, combos$k[i],
                      combos$scaled[i], threshold_bp, funprofiler_env, quiet)
        }
        NA_character_
      }, error = function(e) conditionMessage(e))

      if (is.na(problem)) {
        message(label, ": wrote ", paste(profiles[todo], collapse = ", "))
      } else {
        unlink(profiles[todo])
        warning(label, ": ", problem, call. = FALSE)
        out$profile[todo] <- NA_character_
        out$status[todo] <- "failed"
        out$message[todo] <- problem
      }
      out
    }
  )

  result <- if (n == 0) {
    tibble::tibble(run_accession = character(), k = numeric(),
                   scaled = numeric(), profile = character(),
                   status = character(), message = character())
  } else {
    do.call(rbind, results)
  }
  message(sprintf("Done: %d profiled, %d skipped, %d failed.",
                  sum(result$status == "profiled"),
                  sum(result$status == "skipped"),
                  sum(result$status == "failed")))
  invisible(result)
}

# Internal helpers ---------------------------------------------------------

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
  on.exit(unlink(c(prefetch, funcprofiler_leftovers(reads))), add = TRUE)
  num <- function(x) format(x, scientific = FALSE, trim = TRUE)

  status <- run_conda_logged(c(
    "run", "--no-capture-output", "-n", env_name,
    "funcprofiler", reads, database, num(k), num(scaled), profile,
    "-t", num(threshold_bp), "-p", prefetch
  ), quiet = quiet)
  if (status != 0 || !file.exists(profile)) {
    step_error("funcprofiler", status)
  }
  invisible(profile)
}
