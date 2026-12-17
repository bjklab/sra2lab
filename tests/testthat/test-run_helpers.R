# Unfinished outputs: process_samples() flags each output it is making with a
# hidden marker file, so outputs left half-written by an interrupted, killed
# or crashed R session are made again rather than skipped.

# A process_samples() call writing one file per sample in `dir`, with work()
# supplied by the test.
run_samples <- function(dir, work, ids = c("S1", "S2"), overwrite = FALSE) {
  process_samples(
    ids, "id", data.frame(row.names = 1L),
    outputs = function(id) file.path(dir, paste0(id, ".txt")),
    get_reads = function(id, label) "reads",
    work = work, output_col = "output", done = "made", overwrite = overwrite
  )
}

local_dir <- function() {
  dir <- tempfile("samples")
  dir.create(dir)
  dir
}

write_output <- function(id, reads, todo, outs, label) {
  writeLines(paste("finished", id), outs[todo])
}

# Signal an interrupt, as pressing Esc or Ctrl-C does.
interrupt <- function() {
  signalCondition(structure(class = c("interrupt", "condition"),
                            list(message = "", call = NULL)))
}

test_that("marker files are hidden, beside each output", {
  expect_equal(incomplete_markers(file.path("data", "sylph", "S1.tsv")),
               file.path("data", "sylph", ".S1.tsv.incomplete"))
  expect_equal(basename(incomplete_markers(c("a/x.txt", "b/y.txt"))),
               c(".x.txt.incomplete", ".y.txt.incomplete"))
})

test_that("an output is marked while it is made, and unmarked when done", {
  dir <- local_dir()
  seen <- logical()
  res <- suppressMessages(run_samples(dir, function(id, reads, todo, outs,
                                                    label) {
    seen[[id]] <<- file.exists(incomplete_markers(outs))
    write_output(id, reads, todo, outs, label)
  }))
  expect_equal(unname(seen), c(TRUE, TRUE))
  expect_equal(res$status, c("made", "made"))
  # nothing is left behind, and list.files() shows only the outputs
  expect_equal(list.files(dir, all.files = TRUE, no.. = TRUE),
               c("S1.txt", "S2.txt"))
})

test_that("an output left unfinished by a crash is made again", {
  dir <- local_dir()
  # S1 was being written when R was killed: partial output, marker left
  writeLines("partial", file.path(dir, "S1.txt"))
  file.create(incomplete_markers(file.path(dir, "S1.txt")))
  # S2 was finished
  writeLines("finished S2 earlier", file.path(dir, "S2.txt"))

  res <- suppressMessages(run_samples(dir, write_output))
  expect_equal(res$status, c("made", "skipped"))
  expect_equal(readLines(file.path(dir, "S1.txt")), "finished S1")
  expect_equal(readLines(file.path(dir, "S2.txt")), "finished S2 earlier")
  expect_false(any(file.exists(incomplete_markers(file.path(dir, c("S1.txt",
                                                                     "S2.txt"))))))
})

test_that("a failed output leaves neither the output nor a marker", {
  dir <- local_dir()
  res <- suppressWarnings(suppressMessages(run_samples(
    dir, function(id, reads, todo, outs, label) {
      writeLines("partial", outs[todo])
      if (id == "S1") stop("tool failed")
    }
  )))
  expect_equal(res$status, c("failed", "made"))
  expect_equal(list.files(dir, all.files = TRUE, no.. = TRUE), "S2.txt")
})

test_that("an interrupt removes the unfinished output and stops", {
  dir <- local_dir()
  writeLines("finished S2 earlier", file.path(dir, "S2.txt"))
  expect_error(
    suppressMessages(run_samples(
      dir, function(id, reads, todo, outs, label) {
        writeLines("partial", outs[todo])
        interrupt()
      }, ids = c("S1", "S2", "S3")
    )),
    "\\[1/3\\] S1: interrupted. Its unfinished outputs were removed"
  )
  # S1's partial output and marker are gone; S2's finished output is kept
  expect_equal(list.files(dir, all.files = TRUE, no.. = TRUE), "S2.txt")

  # the same call again makes S1 and S3 and skips S2
  res <- suppressMessages(run_samples(dir, write_output,
                                      ids = c("S1", "S2", "S3")))
  expect_equal(res$status, c("made", "skipped", "made"))
})

test_that("an interrupt during overwrite = TRUE removes the half-made file", {
  dir <- local_dir()
  writeLines("finished S1 earlier", file.path(dir, "S1.txt"))
  expect_error(suppressMessages(run_samples(
    dir, function(id, reads, todo, outs, label) {
      writeLines("partial", outs[todo])
      interrupt()
    }, ids = "S1", overwrite = TRUE
  )), "interrupted")
  expect_false(file.exists(file.path(dir, "S1.txt")))
})

test_that("multiprocess keeps pathways finished before an interrupt", {
  dir <- local_dir()
  outputs <- function(p) function(id) file.path(dir, paste0(id, "_", p))
  work <- function(id, reads, todo, outs, label) writeLines("done", outs[todo])
  paths <- list(
    list(combos = data.frame(process = "a"), outputs = outputs("a"),
         work = work, done = "made"),
    list(combos = data.frame(process = "b"), outputs = outputs("b"),
         work = function(id, reads, todo, outs, label) {
           writeLines("partial", outs[todo])
           interrupt()
         }, done = "made")
  )
  get_reads <- function(id, label) "reads"
  expect_error(suppressMessages(run_pathways("S1", "id", paths, get_reads,
                                             overwrite = FALSE)),
               "interrupted")
  # pathway a's output was finished and is kept; b's partial output is gone
  expect_equal(list.files(dir, all.files = TRUE, no.. = TRUE), "S1_a")

  paths[[2]]$work <- work
  res <- suppressMessages(run_pathways("S1", "id", paths, get_reads,
                                       overwrite = FALSE))
  expect_equal(res$status, c("skipped", "made"))
})

test_that("a failure is reported as it happens, before the next sample", {
  dir <- local_dir()
  msgs <- suppressWarnings(capture_messages(res <- run_samples(
    dir, function(id, reads, todo, outs, label) {
      if (id == "S1") stop("fasterq-dump failed (exit status 3).")
      writeLines("done", outs[todo])
    }
  )))
  msgs <- trimws(msgs)
  failed_at <- grep("^\\[1/2\\] S1: FAILED: fasterq-dump failed", msgs)
  wrote_at <- grep("^\\[2/2\\] S2: wrote", msgs)
  expect_length(failed_at, 1)
  expect_lt(failed_at, wrote_at)
  expect_match(msgs[length(msgs)],
               "Done: 1 made, 0 skipped, 1 failed. See the `message` column",
               fixed = TRUE)
  expect_match(msgs[length(msgs)], "retry only the failed outputs",
               fixed = TRUE)
  # the warning is still given too
  expect_warning(suppressMessages(run_samples(
    dir, function(id, reads, todo, outs, label) stop("tool failed"),
    ids = "S3"
  )), "\\[1/1\\] S3: tool failed")
})

test_that("the summary has no retry hint when nothing failed", {
  msgs <- capture_messages(run_samples(local_dir(), write_output))
  expect_equal(trimws(msgs[length(msgs)]),
               "Done: 2 made, 0 skipped, 0 failed.")
})

# sra_reads(): prefetch, then fasterq-dump ---------------------------------

# Mock run_conda() for sra_reads(): prefetch "downloads" the run (unless
# `prefetch_status` is non-zero, or `prefetch_file` is FALSE), and
# fasterq-dump writes a fake reads file.
mock_sra_reads <- function(env = parent.frame(), prefetch_status = 0L,
                           prefetch_file = TRUE) {
  calls <- new.env()
  calls$args <- list()
  local_mocked_bindings(
    run_conda = function(args, intern = FALSE, stdout = "", stderr = "") {
      calls$args[[length(calls$args) + 1]] <- args
      if ("prefetch" %in% args) {
        if (prefetch_status != 0) return(prefetch_status)
        run_dir <- file.path(args[match("--output-directory", args) + 1],
                             args[length(args)])
        dir.create(run_dir, recursive = TRUE)
        if (prefetch_file) {
          file.create(file.path(run_dir, paste0(args[length(args)], ".sra")))
        }
        return(0L)
      }
      n <- length(args)
      calls$temp_existed <- dir.exists(args[n])
      calls$run_dir_existed <- dir.exists(args[n - 3])
      writeLines(strrep("@SRR1\nACGT\n+\nIIII\n", 5), args[n - 2])
      0L
    },
    .env = env
  )
  calls
}

test_that("download_dir() names a folder next to the working file", {
  expect_equal(download_dir("working_data.fastq.gz"), "working_data_sra")
  expect_equal(download_dir("dir/w.fastq"), "dir/w_sra")
  expect_equal(download_dir("dir/w.fq.gz"), "dir/w_sra")
})

test_that("sra_reads() prefetches the run, then extracts and compresses it", {
  calls <- mock_sra_reads()
  dir <- local_dir()
  working <- file.path(dir, "working_data.fastq.gz")
  dl <- file.path(dir, "working_data_sra")
  dir.create(dl)
  writeLines("old", file.path(dl, "leftover"))

  msgs <- capture_messages(
    out <- sra_reads(working, 4, "sra_env", quiet = FALSE)("SRR1", "[1/2] SRR1")
  )
  expect_equal(msgs, c(
    "[1/2] SRR1: downloading (prefetch) ...\n",
    "[1/2] SRR1: extracting and compressing reads (fasterq-dump) ...\n"
  ))
  expect_equal(out, working)
  expect_true(file.exists(working))
  # the prefetched run and fasterq-dump's temporary files are deleted
  expect_false(dir.exists(dl))

  expect_length(calls$args, 2)
  expect_equal(calls$args[[1]], c(
    "run", "--no-capture-output", "-n", "sra_env", "prefetch",
    "--max-size", "u", "--progress", "--output-directory", dl, "SRR1"
  ))
  extract <- calls$args[[2]]
  expect_equal(extract[5:6], c("bash", "-c"))
  expect_match(extract[7], "fasterq-dump --split-spot --skip-technical --stdout",
               fixed = TRUE)
  expect_match(extract[7], "then pigz -1 -p \"$3\" -c; else gzip -1 -c; fi",
               fixed = TRUE)
  expect_equal(extract[9:12], c(file.path(dl, "SRR1"), working, "4",
                                file.path(dl, "fasterq_tmp")))
  expect_true(calls$temp_existed)
  expect_true(calls$run_dir_existed)
})

test_that("sra_reads() writes plain FASTQ when the working file is not .gz", {
  calls <- mock_sra_reads()
  dir <- local_dir()
  working <- file.path(dir, "working_data.fastq")
  msgs <- capture_messages(
    sra_reads(working, 4, "sra_env", quiet = TRUE)("SRR1", "[1/1] SRR1")
  )
  expect_equal(msgs[2], "[1/1] SRR1: extracting reads (fasterq-dump) ...\n")
  # quiet: no progress bar from prefetch
  expect_false("--progress" %in% calls$args[[1]])
  expect_no_match(calls$args[[2]][7], "gzip|pigz")
  expect_match(calls$args[[2]][7], "</dev/null > \"$2\"", fixed = TRUE)
  expect_true(file.exists(working))
  expect_false(dir.exists(file.path(dir, "working_data_sra")))
})

test_that("a failed prefetch fails the run without extracting it", {
  calls <- mock_sra_reads(prefetch_status = 3L)
  dir <- local_dir()
  working <- file.path(dir, "w.fastq.gz")
  expect_error(
    suppressMessages(sra_reads(working, 4, "sra_env", FALSE)("SRR1", "x")),
    "prefetch failed (exit status 3)", fixed = TRUE
  )
  expect_length(calls$args, 1)
  expect_false(dir.exists(file.path(dir, "w_sra")))

  # prefetch can exit 0 without downloading anything
  calls <- mock_sra_reads(prefetch_file = FALSE)
  expect_error(
    suppressMessages(sra_reads(working, 4, "sra_env", FALSE)("SRR1", "x")),
    "prefetch failed (exit status 0)", fixed = TRUE
  )
  expect_length(calls$args, 1)
})

# Retries -------------------------------------------------------------------

test_that("a failed sample is retried, reusing its reads, then succeeds", {
  dir <- local_dir()
  got <- 0
  tries <- 0
  waits <- numeric()
  local_mocked_bindings(retry_sleep = function(seconds) {
    waits <<- c(waits, seconds)
  })
  reads <- file.path(dir, "reads.fastq")
  writeLines("@r\nACGT\n+\nIIII", reads)
  msgs <- capture_messages(res <- process_samples(
    "S1", "id", data.frame(row.names = 1L),
    outputs = function(id) file.path(dir, paste0(id, ".txt")),
    get_reads = function(id, label) {
      got <<- got + 1
      reads
    },
    work = function(id, reads, todo, outs, label) {
      tries <<- tries + 1
      if (tries < 3) stop("tool failed")
      writeLines("done", outs[todo])
    },
    output_col = "output", done = "made", retries = 2, retry_wait = 30
  ))
  expect_equal(res$status, "made")
  expect_equal(tries, 3)
  expect_equal(got, 1)            # the reads were got once, and reused
  expect_equal(waits, c(30, 60))  # each wait twice the one before
  expect_match(msgs, "S1: tool failed; retrying in 30 seconds (retry 1 of 2) ...",
               fixed = TRUE, all = FALSE)
  expect_match(msgs, "retrying in 1 minute \\(retry 2 of 2\\)", all = FALSE)
  expect_false(file.exists(incomplete_markers(res$output)))
})

test_that("reads that could not be got are got again on a retry", {
  dir <- local_dir()
  got <- 0
  res <- suppressMessages(process_samples(
    "S1", "id", data.frame(row.names = 1L),
    outputs = function(id) file.path(dir, paste0(id, ".txt")),
    get_reads = function(id, label) {
      got <<- got + 1
      if (got == 1) stop("prefetch failed (exit status 3).")
      "reads"
    },
    work = write_output, output_col = "output", done = "made", retries = 1
  ))
  expect_equal(res$status, "made")
  expect_equal(got, 2)
})

test_that("a sample that keeps failing is recorded as failed after its retries", {
  dir <- local_dir()
  tries <- 0
  expect_warning(res <- suppressMessages(process_samples(
    c("S1", "S2"), "id", data.frame(row.names = 1L),
    outputs = function(id) file.path(dir, paste0(id, ".txt")),
    get_reads = function(id, label) "reads",
    work = function(id, reads, todo, outs, label) {
      if (id == "S1") {
        tries <<- tries + 1
        writeLines("partial", outs[todo])
        stop("tool failed")
      }
      writeLines("done", outs[todo])
    },
    output_col = "output", done = "made", retries = 2
  )), "S1: tool failed")
  expect_equal(tries, 3)
  expect_equal(res$status, c("failed", "made"))
  expect_false(file.exists(file.path(dir, "S1.txt")))
  expect_false(any(file.exists(incomplete_markers(file.path(dir, "S1.txt")))))
})

test_that("retries = 0 does not retry", {
  tries <- 0
  suppressWarnings(suppressMessages(run_samples(
    local_dir(), function(id, reads, todo, outs, label) {
      tries <<- tries + 1
      stop("tool failed")
    }, ids = "S1"
  )))
  expect_equal(tries, 1)
})

test_that("a retry redoes only the outputs that failed", {
  dir <- local_dir()
  todos <- list()
  res <- suppressMessages(process_samples(
    "S1", "id", data.frame(k = c(1, 2)),
    outputs = function(id) file.path(dir, paste0(id, "_", 1:2, ".txt")),
    get_reads = function(id, label) "reads",
    work = function(id, reads, todo, outs, label) {
      todos[[length(todos) + 1]] <<- todo
      problems <- rep(NA_character_, 2)
      for (i in which(todo)) {
        if (i == 2 && length(todos) == 1) problems[i] <- "k=2 failed" else
          writeLines("done", outs[i])
      }
      output_problems(problems)
    },
    output_col = "output", done = "made", retries = 1
  ))
  expect_equal(todos, list(c(TRUE, TRUE), c(FALSE, TRUE)))
  expect_equal(res$status, c("made", "made"))
})

test_that("check_retries() validates retries and retry_wait", {
  expect_silent(check_retries(0, 0))
  expect_silent(check_retries(3, 12.5))
  expect_error(check_retries(-1, 30), "`retries`")
  expect_error(check_retries(1.5, 30), "`retries`")
  expect_error(check_retries(c(1, 2), 30), "`retries`")
  expect_error(check_retries(1, -1), "`retry_wait`")
  expect_error(check_retries(1, Inf), "`retry_wait`")
  expect_error(check_retries(1, "30"), "`retry_wait`")
})

test_that("format_seconds() gives readable waits", {
  expect_equal(format_seconds(30), "30 seconds")
  expect_equal(format_seconds(60), "1 minute")
  expect_equal(format_seconds(120), "2 minutes")
  expect_equal(format_seconds(90), "1.5 minutes")
})

# Resumed downloads ------------------------------------------------------

test_that("a failed download is kept, then resumed by the next attempt", {
  dir <- local_dir()
  working <- file.path(dir, "w.fastq.gz")
  dl <- file.path(dir, "w_sra")
  calls <- new.env()
  calls$n <- 0
  local_mocked_bindings(run_conda = function(args, intern = FALSE,
                                              stdout = "", stderr = "") {
    if ("prefetch" %in% args) {
      calls$n <- calls$n + 1
      run_dir <- file.path(args[match("--output-directory", args) + 1],
                           args[length(args)])
      dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
      partial <- file.path(run_dir, "SRR1.sra.tmp")
      if (calls$n == 1) {
        writeLines("half", partial)  # cut off partway
        return(3L)
      }
      # the second attempt finds the partial download, and finishes it
      calls$resumed <- file.exists(partial)
      file.rename(partial, file.path(run_dir, "SRR1.sra"))
      return(0L)
    }
    n <- length(args)
    writeLines(strrep("@SRR1\nACGT\n+\nIIII\n", 5), args[n - 2])
    0L
  })
  get_reads <- sra_reads(working, 4, "sra_env", quiet = TRUE)
  msgs <- capture_messages(expect_error(get_reads("SRR1", "[1/1] SRR1"),
                                        "prefetch failed"))
  expect_true(file.exists(file.path(dl, "SRR1", "SRR1.sra.tmp")))
  expect_false(dir.exists(file.path(dl, "fasterq_tmp")))
  expect_match(msgs, "kept its download in .*w_sra so that the next attempt resumes it",
               all = FALSE)

  msgs <- capture_messages(get_reads("SRR1", "[1/1] SRR1"))
  expect_match(msgs[1], "downloading (prefetch) and resuming the earlier download",
               fixed = TRUE)
  expect_true(calls$resumed)
  expect_true(file.exists(working))
  expect_false(dir.exists(dl))  # deleted once the reads are extracted
})

test_that("a complete download is kept if extraction fails", {
  dir <- local_dir()
  working <- file.path(dir, "w.fastq.gz")
  local_mocked_bindings(run_conda = function(args, intern = FALSE,
                                              stdout = "", stderr = "") {
    if ("prefetch" %in% args) return(mock_prefetch_call(args))
    3L  # fasterq-dump fails
  })
  expect_error(suppressMessages(
    sra_reads(working, 4, "sra_env", TRUE)("SRR1", "x")
  ), "fasterq-dump failed")
  expect_true(file.exists(file.path(dir, "w_sra", "SRR1", "SRR1.sra")))
  expect_false(dir.exists(file.path(dir, "w_sra", "fasterq_tmp")))
})

test_that("another run's kept download is deleted before a new download", {
  dir <- local_dir()
  working <- file.path(dir, "w.fastq.gz")
  dl <- file.path(dir, "w_sra")
  dir.create(file.path(dl, "SRR9"), recursive = TRUE)
  writeLines("old", file.path(dl, "SRR9", "SRR9.sra.tmp"))
  seen <- NULL
  local_mocked_bindings(run_conda = function(args, intern = FALSE,
                                              stdout = "", stderr = "") {
    if ("prefetch" %in% args) {
      seen <<- dir.exists(file.path(dl, "SRR9"))
      return(mock_prefetch_call(args))
    }
    writeLines(strrep("@SRR1\nACGT\n+\nIIII\n", 5), args[length(args) - 2])
    0L
  })
  msgs <- capture_messages(sra_reads(working, 4, "sra_env", TRUE)("SRR1", "x"))
  expect_false(seen)
  expect_no_match(msgs, "resuming")
  expect_false(dir.exists(dl))
})
