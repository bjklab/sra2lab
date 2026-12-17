# run_conda() is mocked throughout, so these tests never call conda or NCBI.

# Mock run_conda(). `conda env list` reports `envs`; fasterq-dump writes a
# fake reads file; funcprofiler writes a fake KO profile, and (like the real
# one) leaves a metagenome sketch next to the reads and writes the prefetch
# file. `sourmash sig fileinfo` describes a database with protein sketches
# at each of `db_k`, with scaled `db_scaled` (or exits with `db_status`).
# Runs listed in `fail_*` exit with status 1.
mock_funprofiler <- function(env = parent.frame(),
                             envs = c("sra_env", "funprofiler_env"),
                             fail_download = character(),
                             fail_profile = character(),
                             db_k = c(5, 7, 11, 15), db_scaled = 1000,
                             db_status = 0L) {
  calls <- new.env()
  calls$args <- list()
  calls$working_seen <- character()
  calls$stdout <- list()
  local_mocked_bindings(
    run_conda = function(args, intern = FALSE, stdout = "", stderr = "") {
      if (identical(args[1:2], c("env", "list"))) {
        return(paste(c("base", envs), "/c"))
      }
      prefetched <- mock_prefetch_call(args)
      if (!is.null(prefetched)) return(prefetched)
      if ("fileinfo" %in% args) {
        calls$fileinfo <- c(calls$fileinfo, args[length(args)])
        if (db_status != 0) return(structure(character(), status = db_status))
        info <- paste0('{"ksize": ', db_k, ', "moltype": "protein", ',
                       '"scaled": ', db_scaled, ', "num": 0, "abund": true}',
                       collapse = ", ")
        return(c(paste0('{"path_filetype": "ZipFileLinearIndex", ',
                        '"num_sketches": 4,'),
                 paste0('"sketch_info": [', info, ']}')))
      }
      calls$args[[length(calls$args) + 1]] <- args
      calls$stdout[[length(calls$stdout) + 1]] <- c(stdout, stderr)
      if (nzchar(stderr)) {
        writeLines(c("Creating metagenome sketch...", "Exiting..."), stdout)
        writeLines("funcprofiler log", stderr)
      }
      if ("fasterq-dump" %in% unlist(strsplit(args, " "))) {
        n <- length(args)
        run <- basename(args[n - 3])
        if (run %in% fail_download) return(1L)
        writeLines(strrep(paste0("@", run, "\nACGT\n+\nIIII\n"), 10),
                   args[n - 2])
        return(0L)
      }
      if (identical(args[5], "funcprofiler")) {
        reads <- args[6]
        run <- sub("^@", "", readLines(reads, n = 1))
        calls$working_seen <- c(calls$working_seen, run)
        writeLines("sketch", paste0(reads, "_sketch_", length(calls$args),
                                    ".sig.zip"))
        writeLines("prefetch", args[match("-p", args) + 1])
        if (run %in% fail_profile) return(1L)
        writeLines(c("ko_id,abundance",
                     paste0("ko:K00001,", args[8])), args[10])
        return(0L)
      }
      stop("unexpected conda call")
    },
    .env = env
  )
  calls
}

local_fp_dir <- function() {
  dir <- tempfile("funprofiler")
  dir.create(dir)
  dir
}

local_ko_db <- function(dir) {
  db <- file.path(dir, "KOs.sig.zip")
  writeLines("db", db)
  db
}

runs <- tibble::tibble(run_accession = c("SRR0000001", "SRR0000002"),
                       sample_name = c("A", "B"))

test_that("funprofiler_runs() downloads, profiles and cleans up each run", {
  calls <- mock_funprofiler()
  dir <- local_fp_dir()
  db <- local_ko_db(dir)
  outdir <- file.path(dir, "data", "funprofiler")
  working <- file.path(dir, "working_data.fastq.gz")

  msgs <- capture_messages(
    res <- funprofiler_runs(runs, database = db, outdir = outdir,
                            working_file = working, threads = 4)
  )
  expect_match(msgs, "[1/2] SRR0000001: downloading", fixed = TRUE,
               all = FALSE)
  expect_match(msgs, "[2/2] SRR0000002: profiling (k=11, scaled=1000)",
               fixed = TRUE, all = FALSE)
  expect_match(msgs, "2 profiled, 0 skipped, 0 failed", all = FALSE)

  expect_s3_class(res, "tbl_df")
  expect_named(res, c("run_accession", "k", "scaled", "profile", "status",
                      "message"))
  expect_equal(res$status, c("profiled", "profiled"))
  expect_equal(basename(res$profile),
               c("SRR0000001_k11_scale1000_ko_profiles.csv",
                 "SRR0000002_k11_scale1000_ko_profiles.csv"))
  expect_equal(readLines(res$profile[1]), c("ko_id,abundance",
                                            "ko:K00001,11"))
  # only the profiles remain: no reads, metagenome sketches or prefetch files
  expect_setequal(list.files(dir, recursive = TRUE),
                  c("KOs.sig.zip", file.path("data", "funprofiler",
                                             basename(res$profile))))

  tools <- vapply(calls$args, function(a) a[5], character(1))
  expect_equal(tools, rep(c("bash", "funcprofiler"), 2))
  expect_equal(calls$working_seen, c("SRR0000001", "SRR0000002"))

  download <- calls$args[[1]]
  expect_equal(download[1:4], c("run", "--no-capture-output", "-n", "sra_env"))
  expect_match(download[7], "fasterq-dump --split-spot", fixed = TRUE)
  expect_equal(download[9:11], c(file.path(sub("\\.fastq\\.gz$", "_sra", working), "SRR0000001"), working, "4"))
  expect_equal(download[12], file.path(sub("\\.fastq\\.gz$", "_sra", working), "fasterq_tmp"))
  expect_match(download[7], "| if command -v pigz", fixed = TRUE)

  fp <- calls$args[[2]]
  expect_equal(fp[1:4], c("run", "--no-capture-output", "-n",
                          "funprofiler_env"))
  expect_equal(fp[6:12], c(working, db, "11", "1000", res$profile[1],
                           "-t", "1000"))
  expect_equal(fp[13], "-p")
  expect_false(file.exists(fp[14]))
})

test_that("the defaults match the documented values", {
  f <- formals(funprofiler_runs)
  expect_equal(f$database, "../KOs_sketched_scaled_1000.sig.zip")
  expect_equal(eval(f$outdir), file.path("data", "funprofiler"))
  expect_equal(f$k, 11)
  expect_equal(f$scaled, 1000)
  expect_equal(f$threshold_bp, 1000)
  expect_false(f$quiet)
})

test_that("each combination of k and scaled gets its own profile", {
  calls <- mock_funprofiler()
  dir <- local_fp_dir()
  res <- suppressMessages(funprofiler_runs(
    runs[1, ], database = local_ko_db(dir), k = c(7, 15),
    scaled = c(1000, 2000), threshold_bp = 500, outdir = dir,
    working_file = file.path(dir, "w.fastq.gz")
  ))
  expect_equal(res$k, c(7, 7, 15, 15))
  expect_equal(res$scaled, c(1000, 2000, 1000, 2000))
  expect_equal(basename(res$profile),
               c("SRR0000001_k7_scale1000_ko_profiles.csv",
                 "SRR0000001_k7_scale2000_ko_profiles.csv",
                 "SRR0000001_k15_scale1000_ko_profiles.csv",
                 "SRR0000001_k15_scale2000_ko_profiles.csv"))
  expect_true(all(file.exists(res$profile)))
  # one download, then one funcprofiler run per combination
  tools <- vapply(calls$args, function(a) a[5], character(1))
  expect_equal(tools, c("bash", rep("funcprofiler", 4)))
  expect_equal(calls$args[[5]][8:9], c("15", "2000"))
  expect_equal(calls$args[[5]][12], "500")
})

test_that("a failed run is recorded and the rest continue", {
  mock_funprofiler(fail_download = "SRR0000001",
                   fail_profile = "SRR0000003")
  dir <- local_fp_dir()
  three <- tibble::tibble(run_accession = c("SRR0000001", "SRR0000002",
                                            "SRR0000003"))
  expect_warning(
    expect_warning(
      res <- suppressMessages(funprofiler_runs(
        three, database = local_ko_db(dir), outdir = dir,
        working_file = file.path(dir, "w.fastq.gz")
      )),
      "SRR0000001: fasterq-dump failed"
    ),
    "SRR0000003: funcprofiler failed"
  )
  expect_equal(res$status, c("failed", "profiled", "failed"))
  expect_equal(is.na(res$profile), c(TRUE, FALSE, TRUE))
  expect_setequal(list.files(dir),
                  c("KOs.sig.zip", "SRR0000002_k11_scale1000_ko_profiles.csv"))
})

test_that("existing profiles are skipped unless overwrite = TRUE", {
  calls <- mock_funprofiler()
  dir <- local_fp_dir()
  db <- local_ko_db(dir)
  old <- file.path(dir, "SRR0000001_k11_scale1000_ko_profiles.csv")
  writeLines("old", old)

  res <- suppressMessages(funprofiler_runs(
    runs, database = db, outdir = dir, working_file = file.path(dir, "w.gz")
  ))
  expect_equal(res$status, c("skipped", "profiled"))
  expect_length(calls$args, 2)
  expect_equal(readLines(old), "old")

  # only the missing combination of a partly done run is profiled
  calls$args <- list()
  res <- suppressMessages(funprofiler_runs(
    runs[1, ], database = db, k = c(7, 11), outdir = dir,
    working_file = file.path(dir, "w.gz")
  ))
  expect_equal(res$status, c("profiled", "skipped"))
  expect_length(calls$args, 2)
  expect_equal(calls$args[[2]][8], "7")

  res <- suppressMessages(funprofiler_runs(
    runs, database = db, outdir = dir, overwrite = TRUE,
    working_file = file.path(dir, "w.gz")
  ))
  expect_equal(res$status, c("profiled", "profiled"))
  expect_equal(readLines(old)[1], "ko_id,abundance")
})

test_that("the working file is deleted when funprofiler_runs() stops early", {
  dir <- local_fp_dir()
  working <- file.path(dir, "w.fastq.gz")
  mock_funprofiler()
  local_mocked_bindings(
    profile_kos = function(...) {
      stop(structure(class = c("test_interrupt", "condition"),
                     list(message = "interrupted", call = NULL)))
    }
  )
  result <- tryCatch(
    suppressMessages(funprofiler_runs(runs, database = local_ko_db(dir),
                                      outdir = dir, working_file = working)),
    test_interrupt = function(cnd) "stopped"
  )
  expect_equal(result, "stopped")
  expect_false(file.exists(working))
})

test_that("funprofiler_runs() validates its inputs, database and envs", {
  dir <- local_fp_dir()
  db <- local_ko_db(dir)
  mock_funprofiler(envs = "sra_env")
  expect_error(funprofiler_runs(runs, database = db),
               "'funprofiler_env' does not exist.*setup_conda_funprofiler")

  mock_funprofiler()
  expect_error(funprofiler_runs(runs, database = file.path(dir, "no.zip")),
               "KO database not found")
  expect_error(funprofiler_runs(runs, database = NA_character_), "`database`")
  expect_error(funprofiler_runs("SRR1", database = db), "data frame")
  expect_error(funprofiler_runs(tibble::tibble(run_accession = "PRJNA1"),
                                database = db),
               "Not SRA run accessions: PRJNA1")
  expect_error(funprofiler_runs(runs, database = db, k = 31),
               "7, 11 or 15")
  expect_error(funprofiler_runs(runs, database = db, scaled = 0), "`scaled`")
  expect_error(funprofiler_runs(runs, database = db, threshold_bp = c(1, 2)),
               "`threshold_bp`")
  expect_error(funprofiler_runs(runs, database = db, quiet = "no"),
               "`quiet`")
})

test_that("quiet = TRUE sends tool output to logs and reports the tail", {
  calls <- mock_funprofiler(fail_profile = "SRR0000002")
  dir <- local_fp_dir()
  expect_warning(
    res <- suppressMessages(funprofiler_runs(
      runs, database = local_ko_db(dir), outdir = dir, quiet = TRUE,
      retries = 0, working_file = file.path(dir, "w.gz")
    )),
    "funcprofiler failed \\(exit status 1\\)\\. Last output:"
  )
  logs <- unlist(calls$stdout)
  expect_length(logs, 8)
  expect_true(all(nzchar(logs)))
  expect_false(any(file.exists(logs)))
  expect_match(res$message[2], "funcprofiler log", fixed = TRUE)
})

test_that("the KO database is checked for k and scaled before downloading", {
  dir <- local_fp_dir()
  db <- local_ko_db(dir)
  calls <- mock_funprofiler(db_k = 11)
  expect_error(funprofiler_runs(runs, database = db, k = c(7, 11, 15)),
               "`k` = 7, 15 is not in the KO database .*k = 11\\.")
  expect_length(calls$args, 0)
  expect_equal(calls$fileinfo, db)

  calls <- mock_funprofiler(db_scaled = 1000)
  expect_error(funprofiler_runs(runs, database = db, scaled = c(2000, 500)),
               "`scaled` = 500 is smaller than the KO database's scaled value \\(1000")
  expect_length(calls$args, 0)

  # coarser than the database is fine
  calls <- mock_funprofiler(db_scaled = 1000)
  res <- suppressMessages(funprofiler_runs(
    runs[1, ], database = db, k = c(7, 15), scaled = c(1000, 2000),
    outdir = dir, working_file = file.path(dir, "w.gz")
  ))
  expect_equal(res$status, rep("profiled", 4))
})

test_that("an unreadable KO database is an error", {
  dir <- local_fp_dir()
  mock_funprofiler(db_status = 255L)
  expect_error(funprofiler_runs(runs, database = local_ko_db(dir)),
               "Could not read the KO database")
})

test_that("ko_database_sketches() parses fileinfo output", {
  mock_funprofiler(db_k = c(7, 11), db_scaled = 500)
  sk <- ko_database_sketches("db.sig.zip", "funprofiler_env")
  expect_equal(sk, data.frame(ksize = c(7, 11),
                              moltype = c("protein", "protein"),
                              scaled = c(500, 500)))
})
