# run_conda() is mocked throughout, so these tests never call conda or NCBI.

# Mock run_conda(). `conda env list` reports `envs`; fasterq-dump writes a
# fake reads file; sylph sketch writes a fake sample sketch; sylph profile
# writes a fake profile. Runs listed in `fail_*` exit with status 1.
mock_sylph <- function(env = parent.frame(), envs = c("sra_env", "sylph_env"),
                       fail_download = character(), fail_sketch = character(),
                       fail_profile = character()) {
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
      calls$args[[length(calls$args) + 1]] <- args
      calls$stdout[[length(calls$stdout) + 1]] <- c(stdout, stderr)
      if (nzchar(stderr)) {
        writeLines(c("\033[32mINFO\033[0m sylph", "log line"), stderr)
      }
      if ("fasterq-dump" %in% unlist(strsplit(args, " "))) {
        n <- length(args)
        run <- basename(args[n - 3])
        if (run %in% fail_download) return(1L)
        writeLines(strrep(paste0("@", run, "\nACGT\n+\nIIII\n"), 10),
                   args[n - 2])
        return(0L)
      }
      if (identical(args[5:6], c("sylph", "sketch"))) {
        reads <- args[match("-r", args) + 1]
        calls$working_seen <- c(calls$working_seen, readLines(reads, n = 1))
        name <- args[match("-S", args) + 1]
        if (name %in% fail_sketch) return(1L)
        dir <- args[match("-d", args) + 1]
        dir.create(dir, recursive = TRUE, showWarnings = FALSE)
        writeLines(name, file.path(dir, paste0(name, ".sylsp")))
        return(0L)
      }
      if (identical(args[5:6], c("sylph", "profile"))) {
        sketch <- args[length(args)]
        name <- readLines(sketch)
        if (name %in% fail_profile) return(1L)
        writeLines(c("Sample_file\tGenome_file", paste0(name, "\tg1.fa")),
                   args[match("-o", args) + 1])
        return(0L)
      }
      stop("unexpected conda call")
    },
    .env = env
  )
  calls
}

local_sylph_dir <- function() {
  dir <- tempfile("sylph")
  dir.create(dir)
  dir
}

local_db <- function(dir) {
  db <- file.path(dir, "test.syl2db")
  writeLines("db", db)
  db
}

runs <- tibble::tibble(run_accession = c("SRR0000001", "SRR0000002"),
                       sample_name = c("A", "B"))

test_that("sylph_runs() downloads, sketches, profiles and cleans up", {
  calls <- mock_sylph()
  dir <- local_sylph_dir()
  db <- local_db(dir)
  outdir <- file.path(dir, "data", "sylph")
  working <- file.path(dir, "working_data.fastq.gz")

  msgs <- capture_messages(
    res <- sylph_runs(runs, database = db, outdir = outdir,
                      working_file = working, threads = 4)
  )
  expect_match(msgs, "[1/2] SRR0000001: downloading", fixed = TRUE,
               all = FALSE)
  expect_match(msgs, "[2/2] SRR0000002: profiling", fixed = TRUE,
               all = FALSE)
  expect_match(msgs, "2 profiled, 0 skipped, 0 failed", all = FALSE)

  expect_s3_class(res, "tbl_df")
  expect_named(res, c("run_accession", "profile", "status", "message"))
  expect_equal(res$status, c("profiled", "profiled"))
  expect_equal(basename(res$profile),
               c("SRR0000001_profiling.tsv", "SRR0000002_profiling.tsv"))
  expect_true(all(file.exists(res$profile)))
  expect_equal(readLines(res$profile[2])[2], "SRR0000002\tg1.fa")
  expect_false(file.exists(working))

  # download, sketch, profile, in index order
  tools <- vapply(calls$args, function(a) paste(a[5:6], collapse = " "),
                  character(1))
  expect_equal(tools, rep(c("bash -c", "sylph sketch", "sylph profile"), 2))
  expect_equal(calls$working_seen, c("@SRR0000001", "@SRR0000002"))

  download <- calls$args[[1]]
  expect_equal(download[1:4], c("run", "--no-capture-output", "-n", "sra_env"))
  expect_match(download[7], "fasterq-dump --split-spot", fixed = TRUE)
  expect_equal(download[9:11], c(file.path(sub("\\.fastq\\.gz$", "_sra", working), "SRR0000001"), working, "4"))
  expect_equal(download[12], file.path(sub("\\.fastq\\.gz$", "_sra", working), "fasterq_tmp"))
  expect_match(download[7], "| if command -v pigz", fixed = TRUE)

  sketch <- calls$args[[2]]
  expect_equal(sketch[1:4], c("run", "--no-capture-output", "-n", "sylph_env"))
  expect_equal(sketch[7:12], c("-t", "4", "-r", working, "-S", "SRR0000001"))
  sketch_dir <- sketch[match("-d", sketch) + 1]
  expect_false(dir.exists(sketch_dir))

  profile <- calls$args[[3]]
  expect_equal(profile[1:4], c("run", "--no-capture-output", "-n",
                               "sylph_env"))
  expect_equal(profile[7:12], c("-t", "4", "-d", db, "-o", res$profile[1]))
  expect_equal(profile[13], file.path(sketch_dir, "SRR0000001.sylsp"))
})

test_that("the defaults match the documented paths", {
  f <- formals(sylph_runs)
  expect_equal(f$database, "../gtdb-r232-c200-dbv2.syl2db")
  expect_equal(eval(f$outdir), file.path("data", "sylph"))
  expect_equal(f$threads, 6)
  expect_false(f$quiet)
})

test_that("a failed run is recorded and the rest continue", {
  mock_sylph(fail_download = "SRR0000001", fail_profile = "SRR0000003")
  dir <- local_sylph_dir()
  db <- local_db(dir)
  three <- tibble::tibble(run_accession = c("SRR0000001", "SRR0000002",
                                            "SRR0000003"))
  expect_warning(
    expect_warning(
      res <- suppressMessages(sylph_runs(
        three, database = db, outdir = dir,
        working_file = file.path(dir, "w.fastq.gz")
      )),
      "SRR0000001: fasterq-dump failed"
    ),
    "SRR0000003: sylph profile failed"
  )
  expect_equal(res$status, c("failed", "profiled", "failed"))
  expect_equal(is.na(res$profile), c(TRUE, FALSE, TRUE))
  expect_false(file.exists(file.path(dir, "w.fastq.gz")))
  expect_false(file.exists(file.path(dir, "SRR0000003_profiling.tsv")))
})

test_that("a failed sketch is reported", {
  mock_sylph(fail_sketch = "SRR0000001")
  dir <- local_sylph_dir()
  expect_warning(
    res <- suppressMessages(sylph_runs(
      runs[1, ], database = local_db(dir), outdir = dir,
      working_file = file.path(dir, "w.fastq.gz")
    )),
    "SRR0000001: sylph sketch failed"
  )
  expect_equal(res$status, "failed")
})

test_that("existing profiles are skipped unless overwrite = TRUE", {
  calls <- mock_sylph()
  dir <- local_sylph_dir()
  db <- local_db(dir)
  old <- file.path(dir, "SRR0000001_profiling.tsv")
  writeLines("old", old)

  res <- suppressMessages(sylph_runs(runs, database = db, outdir = dir,
                                     working_file = file.path(dir, "w.gz")))
  expect_equal(res$status, c("skipped", "profiled"))
  expect_length(calls$args, 3)
  expect_equal(readLines(old), "old")

  res <- suppressMessages(sylph_runs(runs, database = db, outdir = dir,
                                     overwrite = TRUE,
                                     working_file = file.path(dir, "w.gz")))
  expect_equal(res$status, c("profiled", "profiled"))
  expect_equal(readLines(old)[1], "Sample_file\tGenome_file")
})

test_that("sylph_runs() profiles again a run whose profile was left unfinished", {
  calls <- mock_sylph()
  dir <- local_sylph_dir()
  db <- local_db(dir)
  partial <- file.path(dir, "SRR0000001_profiling.tsv")
  writeLines("Sample_file\tGenome", partial)       # cut off mid-write
  file.create(incomplete_markers(partial))
  writeLines("old", file.path(dir, "SRR0000002_profiling.tsv"))

  res <- suppressMessages(sylph_runs(runs, database = db, outdir = dir,
                                     working_file = file.path(dir, "w.gz")))
  expect_equal(res$status, c("profiled", "skipped"))
  expect_equal(readLines(partial)[2], "SRR0000001\tg1.fa")
  expect_false(file.exists(incomplete_markers(partial)))
})

test_that("the working file is deleted when sylph_runs() stops early", {
  dir <- local_sylph_dir()
  working <- file.path(dir, "w.fastq.gz")
  mock_sylph()
  local_mocked_bindings(
    profile_reads = function(...) {
      stop(structure(class = c("test_interrupt", "condition"),
                     list(message = "interrupted", call = NULL)))
    }
  )
  result <- tryCatch(
    suppressMessages(sylph_runs(runs, database = local_db(dir), outdir = dir,
                                working_file = working)),
    test_interrupt = function(cnd) "stopped"
  )
  expect_equal(result, "stopped")
  expect_false(file.exists(working))
})

test_that("sylph_runs() validates its inputs, database and environments", {
  dir <- local_sylph_dir()
  db <- local_db(dir)
  mock_sylph(envs = "sra_env")
  expect_error(sylph_runs(runs, database = db),
               "'sylph_env' does not exist.*setup_conda_sylph")

  mock_sylph()
  expect_error(sylph_runs(runs, database = file.path(dir, "nope.syldb")),
               "sylph database not found")
  expect_error(sylph_runs(runs, database = c(db, db)), "`database`")
  expect_error(sylph_runs("SRR1", database = db), "data frame")
  expect_error(sylph_runs(tibble::tibble(run_accession = "PRJNA1"),
                          database = db),
               "Not SRA run accessions: PRJNA1")
  expect_error(sylph_runs(runs, database = db, threads = 0), "`threads`")
  expect_error(sylph_runs(runs, database = db, quiet = NA), "`quiet`")
})

test_that("quiet = TRUE sends tool output to logs and reports the tail", {
  calls <- mock_sylph(fail_profile = "SRR0000002")
  dir <- local_sylph_dir()
  expect_warning(
    res <- suppressMessages(sylph_runs(runs, database = local_db(dir),
                                       outdir = dir, quiet = TRUE,
                                       retries = 0,
                                       working_file = file.path(dir, "w.gz"))),
    "sylph profile failed \\(exit status 1\\)\\. Last output:"
  )
  logs <- unlist(calls$stdout)
  expect_length(logs, 12)
  expect_true(all(nzchar(logs)))
  expect_false(any(file.exists(logs)))
  expect_match(res$message[2], "INFO sylph", fixed = TRUE)
})
