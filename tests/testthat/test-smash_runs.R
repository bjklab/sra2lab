# run_conda() is mocked throughout, so these tests never call conda or NCBI.

# Mock run_conda(). `conda env list` reports `envs`; fasterq-dump writes a
# fake reads file; sourmash writes a fake signature. Runs listed in
# `fail_download` / `fail_sketch` exit with status 1.
mock_smash <- function(env = parent.frame(), envs = c("sra_env", "smash_env"),
                       fail_download = character(), fail_sketch = character()) {
  calls <- new.env()
  calls$args <- list()
  calls$working_seen <- character()
  calls$stdout <- list()
  local_mocked_bindings(
    run_conda = function(args, intern = FALSE, stdout = "", stderr = "") {
      if (identical(args[1:2], c("env", "list"))) {
        return(paste(c("base", envs), "/c"))
      }
      calls$args[[length(calls$args) + 1]] <- args
      calls$stdout[[length(calls$stdout) + 1]] <- c(stdout, stderr)
      # a tool's console output, which quiet = TRUE sends to a log file
      if (nzchar(stderr)) {
        writeLines(c("\033[K== This is sourmash ==", "\033[Kprogress 1\rdone",
                     paste("log for", args[length(args)])), stderr)
      }
      if ("fasterq-dump" %in% unlist(strsplit(args, " "))) {
        n <- length(args)
        run <- args[n - 2]
        if (run %in% fail_download) return(1L)
        writeLines(strrep(paste0("@", run, "\nACGT\n+\nIIII\n"), 10), args[n - 1])
        return(0L)
      }
      if ("sourmash" %in% args) {
        reads <- args[length(args)]
        calls$working_seen <- c(calls$working_seen, readLines(reads, n = 1))
        name <- args[match("--name", args) + 1]
        if (name %in% fail_sketch) return(1L)
        writeLines("[{}]", args[match("-o", args) + 1])
        return(0L)
      }
      stop("unexpected conda call")
    },
    .env = env
  )
  calls
}

local_smash_dir <- function(env = parent.frame()) {
  dir <- tempfile("smash")
  dir.create(dir)
  dir
}

runs <- tibble::tibble(run_accession = c("SRR0000001", "SRR0000002"),
                       sample_name = c("A", "B"))

test_that("smash_runs() downloads, sketches and cleans up each run", {
  calls <- mock_smash()
  dir <- local_smash_dir()
  outdir <- file.path(dir, "data", "smash")
  working <- file.path(dir, "working_data.fastq.gz")

  msgs <- capture_messages(
    res <- smash_runs(runs, outdir = outdir, working_file = working)
  )
  expect_match(msgs, "[1/2] SRR0000001: downloading", fixed = TRUE, all = FALSE)
  expect_match(msgs, "2 sketched, 0 skipped, 0 failed", all = FALSE)

  expect_s3_class(res, "tbl_df")
  expect_equal(res$status, c("sketched", "sketched"))
  expect_equal(basename(res$signature),
               c("smash_SRR0000001.sig", "smash_SRR0000002.sig"))
  expect_true(all(file.exists(res$signature)))
  expect_false(file.exists(working))

  # download then sketch, in index order, each sketch reading its own run
  tools <- vapply(calls$args, function(a) a[5], character(1))
  expect_equal(tools, c("bash", "sourmash", "bash", "sourmash"))
  expect_equal(calls$working_seen, c("@SRR0000001", "@SRR0000002"))

  download <- calls$args[[1]]
  expect_equal(download[1:4], c("run", "--no-capture-output", "-n", "sra_env"))
  expect_match(download[7], "fasterq-dump --split-spot", fixed = TRUE)
  expect_match(download[7], "--stdout", fixed = TRUE)
  expect_equal(download[9:11], c("SRR0000001", working, "6"))

  sketch <- calls$args[[2]]
  expect_equal(sketch[1:4], c("run", "--no-capture-output", "-n", "smash_env"))
  expect_equal(sketch[5:9], c("sourmash", "sketch", "dna", "-p",
                              "k=31,scaled=1000,abund,seed=42"))
  expect_equal(sketch[c(10, 11)], c("--name", "SRR0000001"))
  expect_equal(sketch[length(sketch)], working)
})

test_that("smash_runs() passes the sketch parameters", {
  calls <- mock_smash()
  dir <- local_smash_dir()
  suppressMessages(smash_runs(
    runs[1, ], k = c(21, 31), scaled = 100000, method = "noabund", seed = 7,
    outdir = dir, working_file = file.path(dir, "w.fastq.gz")
  ))
  expect_equal(calls$args[[2]][9], "k=21,k=31,scaled=100000,noabund,seed=7")
})

test_that("a failed run is recorded and the rest continue", {
  mock_smash(fail_download = "SRR0000001", fail_sketch = "SRR0000003")
  dir <- local_smash_dir()
  three <- tibble::tibble(run_accession = c("SRR0000001", "SRR0000002",
                                            "SRR0000003"))
  expect_warning(
    expect_warning(
      res <- suppressMessages(smash_runs(
        three, outdir = dir, working_file = file.path(dir, "w.fastq.gz")
      )),
      "SRR0000001: fasterq-dump failed"
    ),
    "SRR0000003: sourmash sketch failed"
  )
  expect_equal(res$status, c("failed", "sketched", "failed"))
  expect_equal(is.na(res$signature), c(TRUE, FALSE, TRUE))
  expect_match(res$message[1], "fasterq-dump")
  expect_false(file.exists(file.path(dir, "w.fastq.gz")))
  expect_false(file.exists(file.path(dir, "smash_SRR0000003.sig")))
})

test_that("existing signatures are skipped unless overwrite = TRUE", {
  calls <- mock_smash()
  dir <- local_smash_dir()
  writeLines("old", file.path(dir, "smash_SRR0000001.sig"))

  res <- suppressMessages(smash_runs(runs, outdir = dir,
                                     working_file = file.path(dir, "w.gz")))
  expect_equal(res$status, c("skipped", "sketched"))
  expect_length(calls$args, 2)
  expect_equal(readLines(file.path(dir, "smash_SRR0000001.sig")), "old")

  res <- suppressMessages(smash_runs(runs, outdir = dir, overwrite = TRUE,
                                     working_file = file.path(dir, "w.gz")))
  expect_equal(res$status, c("sketched", "sketched"))
  expect_equal(readLines(file.path(dir, "smash_SRR0000001.sig")), "[{}]")
})

test_that("the working file is deleted when smash_runs() stops early", {
  dir <- local_smash_dir()
  working <- file.path(dir, "w.fastq.gz")
  mock_smash()
  # a non-error condition (like an interrupt) is not caught per run
  local_mocked_bindings(
    sketch_reads = function(...) {
      stop(structure(class = c("test_interrupt", "condition"),
                     list(message = "interrupted", call = NULL)))
    }
  )
  result <- tryCatch(
    suppressMessages(smash_runs(runs, outdir = dir, working_file = working)),
    test_interrupt = function(cnd) "stopped"
  )
  expect_equal(result, "stopped")
  expect_false(file.exists(working))
})

test_that("smash_runs() validates its inputs and environments", {
  calls <- mock_smash(envs = "sra_env")
  expect_error(smash_runs(runs), "'smash_env' does not exist")
  expect_error(smash_runs(runs, sra_env = "nope"), "'nope'.*setup_conda_sra")

  mock_smash()
  expect_error(smash_runs("SRR1"), "data frame")
  expect_error(smash_runs(tibble::tibble(run_accession = "PRJNA1")),
               "Not SRA run accessions: PRJNA1")
  expect_error(smash_runs(runs, method = "both"), "should be one of")
  expect_error(smash_runs(runs, k = 31.5), "`k`")
  expect_error(smash_runs(runs, scaled = c(1, 2)), "`scaled`")
  expect_error(smash_runs(runs, seed = -1), "`seed`")
})

test_that("quiet = FALSE (the default) leaves tool output on the console", {
  calls <- mock_smash()
  dir <- local_smash_dir()
  expect_false(formals(smash_runs)$quiet)
  suppressMessages(smash_runs(runs[1, ], outdir = dir,
                              working_file = file.path(dir, "w.gz")))
  expect_equal(calls$stdout, list(c("", ""), c("", "")))
})

test_that("quiet = TRUE sends tool output to temporary log files", {
  calls <- mock_smash()
  dir <- local_smash_dir()
  res <- suppressMessages(smash_runs(runs, outdir = dir, quiet = TRUE,
                                     working_file = file.path(dir, "w.gz")))
  expect_equal(res$status, c("sketched", "sketched"))
  logs <- unlist(calls$stdout)
  expect_length(logs, 8)
  expect_true(all(nzchar(logs)))
  expect_false(any(file.exists(logs)))
})

test_that("with quiet = TRUE a failure reports the end of the tool's output", {
  mock_smash(fail_sketch = "SRR0000001")
  dir <- local_smash_dir()
  expect_warning(
    res <- suppressMessages(smash_runs(runs[1, ], outdir = dir, quiet = TRUE,
                                       working_file = file.path(dir, "w.gz"))),
    "sourmash sketch failed \\(exit status 1\\)\\. Last output:"
  )
  expect_match(res$message, "== This is sourmash ==", fixed = TRUE)
  expect_match(res$message, "\ndone\n", fixed = TRUE)
  expect_match(res$message, "log for ", fixed = TRUE)
  expect_false(grepl("\033", res$message, fixed = TRUE))
})

test_that("`quiet` must be TRUE or FALSE", {
  mock_smash()
  expect_error(smash_runs(runs, quiet = NA), "`quiet`")
  expect_error(smash_runs(runs, quiet = "yes"), "`quiet`")
})
