# sylph_stream(), funprofiler_stream() and rgi_stream(). The shell script
# that joins fastq-dump to each tool through a FIFO is tested for real, with
# stand-ins for fastq-dump and conda; elsewhere run_conda() is mocked, so
# these tests never call conda or NCBI.

# The shell script --------------------------------------------------------------

# Run stream_script with stand-in `fastq-dump` and `conda` commands. The fake
# fastq-dump writes `n` reads for the run (fewer, then fails, if `cut_off`);
# a run named "BAD" fails at once. The fake conda runs the tool command
# given, ignoring `run --no-capture-output -n <env>`.
# With `hang`, it writes its reads and then waits without exiting, as it
# does when its connection stalls; `stall` sets the stall watchdog's limit
# (SRA2LAB_STALL_TIMEOUT), and `marker` is put in the fake fastq-dump, so a
# test can check that none is left running.
run_stream_script <- function(tool, run = "SRR1", n = 1000, cut_off = FALSE,
                              timeout = 20, hang = FALSE, stall = NULL,
                              marker = "fake-dump") {
  skip_on_os("windows")
  dir <- tempfile("script")
  dir.create(dir)
  bin <- file.path(dir, "bin")
  dir.create(bin)
  writeLines(c(
    "#!/bin/bash",
    "run=\"${@: -1}\"",
    "[ \"$run\" = BAD ] && { echo 'item not found' >&2; exit 3; }",
    sprintf("for i in $(seq 1 %d); do printf '@%%s.%%d\\nACGT\\n+\\nIIII\\n' \"$run\" \"$i\"; done", n),
    if (cut_off) "echo 'connection lost' >&2; exit 1",
    if (hang) sprintf("sleep 600 # %s", marker),
    "exit 0"
  ), file.path(bin, "fastq-dump"))
  writeLines(c("#!/bin/bash", "shift 4", "exec \"$@\""),
             file.path(bin, "conda"))
  Sys.chmod(file.path(bin, c("fastq-dump", "conda")), "755")

  fifo <- file.path(dir, "reads.fastq")
  out <- file.path(dir, "out.txt")
  log <- file.path(dir, "log.txt")
  args <- c("-c", stream_script, "bash", run, file.path(bin, "conda"),
            "tool_env", fifo, gsub("FIFO", fifo, gsub("OUT", out, tool)))
  withr_path <- Sys.getenv("PATH")
  Sys.setenv(PATH = paste(bin, withr_path, sep = ":"))
  on.exit(Sys.setenv(PATH = withr_path), add = TRUE)
  if (!is.null(stall)) {
    Sys.setenv(SRA2LAB_STALL_TIMEOUT = stall,
               SRA2LAB_STALL_WATCH = stall_watch_script,
               SRA2LAB_STALL_FLAG = file.path(dir, "stalled"))
    on.exit(Sys.unsetenv(c("SRA2LAB_STALL_TIMEOUT", "SRA2LAB_STALL_WATCH",
                           "SRA2LAB_STALL_FLAG")), add = TRUE)
  }
  status <- system2("timeout", c(timeout, "bash", shQuote(args)),
                    stdout = log, stderr = log)
  list(status = status,
       out = if (file.exists(out)) readLines(out) else character(),
       log = readLines(log), fifo_left = file.exists(fifo))
}

has_timeout <- function() nzchar(Sys.which("timeout"))

test_that("the stream script passes every read through the FIFO", {
  skip_if_not(has_timeout())
  res <- run_stream_script(c("bash", "-c", "wc -l < FIFO > OUT"))
  expect_equal(res$status, 0L)
  expect_equal(as.integer(res$out), 4000L)  # 1000 reads x 4 lines
  expect_false(res$fifo_left)
})

test_that("a failed fastq-dump fails the step, even if the tool succeeds", {
  skip_if_not(has_timeout())
  res <- run_stream_script(c("bash", "-c", "cat FIFO > OUT"), run = "BAD")
  expect_equal(res$status, 3L)
  expect_match(res$log, "fastq-dump failed (exit status 3)", fixed = TRUE,
               all = FALSE)
})

test_that("a stream cut off partway fails the step", {
  skip_if_not(has_timeout())
  res <- run_stream_script(c("bash", "-c", "wc -l < FIFO > OUT"),
                           cut_off = TRUE)
  expect_equal(res$status, 1L)
  expect_match(res$log, "connection lost", all = FALSE)
  expect_match(res$log, "fastq-dump failed (exit status 1)", fixed = TRUE,
               all = FALSE)
})

test_that("a tool that stops early stops fastq-dump instead of hanging", {
  skip_if_not(has_timeout())
  # the tool fails without opening the FIFO; with a large run, fastq-dump
  # would otherwise wait for a reader forever
  res <- run_stream_script(c("bash", "-c", "exit 5"), n = 100000,
                           timeout = 15)
  expect_equal(res$status, 5L)
  expect_false(res$fifo_left)
})

test_that("a tool that reads only part of the stream fails the step", {
  skip_if_not(has_timeout())
  # fastq-dump dies of a broken pipe (141), so a result made from part of
  # a run is not kept
  res <- run_stream_script(c("bash", "-c", "head -n 4 FIFO > OUT"),
                           n = 100000, timeout = 15)
  expect_equal(res$status, 141L)
  expect_match(res$log, "fastq-dump failed (exit status 141)", fixed = TRUE,
               all = FALSE)
})

test_that("a successful step does not wait for fastq-dump's grace period", {
  skip_if_not(has_timeout())
  elapsed <- system.time(
    res <- run_stream_script(c("bash", "-c", "cat FIFO > OUT"), n = 10)
  )[["elapsed"]]
  expect_equal(res$status, 0L)
  expect_length(res$out, 40)
  expect_lt(elapsed, 5)
})

# Whether a process whose command line contains `pattern` is running.
running <- function(pattern) {
  ps <- suppressWarnings(system2("ps", c("-A", "-o", "args="), stdout = TRUE))
  any(grepl(pattern, ps, fixed = TRUE))
}

test_that("a stalled stream is stopped by the watchdog, leaving nothing running", {
  skip_if_not(has_timeout())
  marker <- paste0("stalled-dump-", Sys.getpid())
  elapsed <- system.time(
    res <- run_stream_script(c("bash", "-c", "cat FIFO > OUT"), n = 10,
                             hang = TRUE, stall = "2", marker = marker,
                             timeout = 30)
  )[["elapsed"]]
  expect_equal(res$status, 124L)
  expect_match(res$log, "The stream stalled: no data for 2 seconds",
               fixed = TRUE, all = FALSE)
  expect_lt(elapsed, 20)
  expect_false(res$fifo_left)
  Sys.sleep(1)
  expect_false(running(marker))
})

test_that("a tool that is busy, but not reading, is not treated as stalled", {
  skip_if_not(has_timeout())
  # the tool works (uses CPU) for 5 seconds before reading anything, longer
  # than the 2-second limit, while fastq-dump waits for it
  busy <- paste("end=$((SECONDS + 5));",
                "while [ $SECONDS -lt $end ]; do :; done;",
                "wc -l < FIFO > OUT")
  res <- run_stream_script(c("bash", "-c", busy), stall = "2", timeout = 30)
  expect_equal(res$status, 0L)
  expect_equal(as.integer(res$out), 4000L)
})

test_that("without a stall limit, no watchdog is started", {
  skip_if_not(has_timeout())
  res <- run_stream_script(c("bash", "-c", "wc -l < FIFO > OUT"), stall = "0")
  expect_equal(res$status, 0L)
  expect_false(any(grepl("stalled", res$log)))
})

test_that("with_stall_timeout() sets up the watchdog only while the code runs", {
  Sys.unsetenv(c("SRA2LAB_STALL_TIMEOUT", "SRA2LAB_STALL_WATCH",
                 "SRA2LAB_STALL_FLAG"))
  seen <- NULL
  with_stall_timeout(300, {
    seen <- Sys.getenv(c("SRA2LAB_STALL_TIMEOUT", "SRA2LAB_STALL_WATCH",
                         "SRA2LAB_STALL_FLAG"))
    0L
  })
  expect_equal(unname(seen[1:2]), c("300", stall_watch_script))
  expect_true(nzchar(seen[[3]]))
  with_stall_timeout(Inf, {
    seen <- Sys.getenv("SRA2LAB_STALL_TIMEOUT")
    0L
  })
  expect_equal(seen, "0")
  expect_equal(Sys.getenv(c("SRA2LAB_STALL_TIMEOUT", "SRA2LAB_STALL_WATCH",
                            "SRA2LAB_STALL_FLAG"), unset = NA, names = FALSE),
               rep(NA_character_, 3))
})

test_that("a stall is reported as status 124, whatever status reaches R", {
  # e.g. conda run passing on the watchdog's SIGTERM, giving 143
  status <- with_stall_timeout(60, {
    file.create(Sys.getenv("SRA2LAB_STALL_FLAG"))
    structure(143L, log_tail = "last line")
  })
  expect_equal(as.integer(status), 124L)
  expect_equal(attr(status, "log_tail"), "last line")
  expect_equal(with_stall_timeout(60, 1L), 1L)
})

test_that("the stream scripts do not include the watchdog script itself", {
  expect_false(grepl("ps -A", stream_script, fixed = TRUE))
  expect_lt(nchar(stall_watch_start), 400)
})

test_that("check_stall_timeout() accepts seconds above 0, or Inf", {
  expect_silent(check_stall_timeout(300))
  expect_silent(check_stall_timeout(Inf))
  expect_error(check_stall_timeout(0), "`stall_timeout`")
  expect_error(check_stall_timeout(NA_real_), "`stall_timeout`")
  expect_error(check_stall_timeout("300"), "`stall_timeout`")
})

test_that("a stalled stream's failure message says so", {
  expect_error(step_error("fastq-dump | sylph sketch", 124L),
               "failed (exit status 124): the stream stalled", fixed = TRUE)
  expect_error(step_error("sylph profile", 124L),
               "sylph profile failed (exit status 124).", fixed = TRUE)
})

# The functions -----------------------------------------------------------------

# Mock run_conda(). A streamed step (bash running stream_script in the SRA
# environment) is recorded and its tool's outputs written; runs in
# `fail_stream` exit with status 1. sylph profile, and sourmash sig fileinfo
# for the KO database check, behave as in the single-pathway tests.
mock_stream <- function(env = parent.frame(),
                        envs = c("sra_env", "sylph_env", "funprofiler_env",
                                 "rgi_env"),
                        fail_stream = character()) {
  calls <- new.env()
  calls$streams <- list()
  calls$args <- list()
  local_mocked_bindings(
    conda_bin = function(...) "/fake/conda",
    run_conda = function(args, intern = FALSE, stdout = "", stderr = "") {
      if (identical(args[1:2], c("env", "list"))) {
        return(paste(c("base", envs), "/c"))
      }
      prefetched <- mock_prefetch_call(args)
      if (!is.null(prefetched)) return(prefetched)
      if ("fileinfo" %in% args) {
        return(c('{"path_filetype": "ZipFileLinearIndex", "num_sketches": 1,',
                 paste0('"sketch_info": [{"ksize": 11, "moltype": "protein",',
                        ' "scaled": 1000, "num": 0, "abund": true}]}')))
      }
      calls$args[[length(calls$args) + 1]] <- args
      if (identical(args[5:7], c("bash", "-c", stream_script))) {
        stream <- list(sra_env = args[4], run = args[9], conda = args[10],
                       env = args[11], fifo = args[12],
                       cmd = args[13:length(args)])
        calls$streams[[length(calls$streams) + 1]] <- stream
        calls$stall <- c(calls$stall, Sys.getenv("SRA2LAB_STALL_TIMEOUT"))
        if (!dir.exists(dirname(stream$fifo))) return(99L)
        if (stream$run %in% fail_stream) return(1L)
        cmd <- stream$cmd
        if (identical(cmd[1:2], c("sylph", "sketch"))) {
          d <- cmd[match("-d", cmd) + 1]
          dir.create(d, recursive = TRUE, showWarnings = FALSE)
          writeLines(stream$run, file.path(d, paste0(cmd[match("-S", cmd) + 1],
                                                     ".sylsp")))
        } else if (identical(cmd[1], "funcprofiler")) {
          writeLines(c("ko_id,abundance", "ko:K00001,1"), cmd[6])
        } else if ("bwt" %in% cmd) {
          prefix <- cmd[match("-o", cmd) + 1]
          for (o in c("gene_mapping_data.txt", "overall_mapping_stats.txt",
                      "sorted.length_100.bam")) {
            writeLines(stream$run, paste0(prefix, ".", o))
          }
        }
        return(0L)
      }
      if (identical(args[5:6], c("sylph", "sketch"))) {
        d <- args[match("-d", args) + 1]
        dir.create(d, recursive = TRUE, showWarnings = FALSE)
        writeLines(args[match("-S", args) + 1],
                   file.path(d, paste0(args[match("-S", args) + 1], ".sylsp")))
        return(0L)
      }
      if (identical(args[5:6], c("sylph", "profile"))) {
        writeLines(c("Sample_file\tGenome_file",
                     paste0(readLines(args[length(args)]), "\tg1.fa")),
                   args[match("-o", args) + 1])
        return(0L)
      }
      if ("fasterq-dump" %in% unlist(strsplit(args, " "))) {
        n <- length(args)
        writeLines(paste0("@", basename(args[n - 3]), "\nACGT\n+\nIIII"), args[n - 2])
        return(0L)
      }
      stop("unexpected conda call: ", paste(args, collapse = " "))
    },
    .env = env
  )
  calls
}

stream_dir <- function() {
  dir <- tempfile("stream")
  dir.create(dir)
  dir
}

local_file <- function(dir, name) {
  f <- file.path(dir, name)
  writeLines("db", f)
  f
}

stream_runs <- tibble::tibble(run_accession = c("SRR0000001", "SRR0000002"))

test_that("sylph_stream() streams each run into sylph sketch, then profiles it", {
  calls <- mock_stream()
  dir <- stream_dir()
  db <- local_file(dir, "db.syldb")
  outdir <- file.path(dir, "sylph")
  msgs <- capture_messages(res <- sylph_stream(stream_runs, database = db,
                                               outdir = outdir, threads = 3))
  expect_match(msgs, "[1/2] SRR0000001: streaming and profiling ...",
               fixed = TRUE, all = FALSE)
  expect_equal(res$status, c("profiled", "profiled"))
  expect_named(res, c("run_accession", "profile", "status", "message"))
  expect_equal(readLines(res$profile[2])[2], "SRR0000002\tg1.fa")

  s <- calls$streams[[1]]
  expect_equal(s$sra_env, "sra_env")
  expect_equal(s$run, "SRR0000001")
  expect_equal(s$conda, "/fake/conda")
  expect_equal(s$env, "sylph_env")
  expect_equal(basename(s$fifo), "SRR0000001.fastq")
  expect_equal(s$cmd[1:4], c("sylph", "sketch", "-t", "3"))
  expect_equal(s$cmd[c(5, 6)], c("-r", s$fifo))
  # the FIFO's temporary directory is removed afterwards
  expect_false(dir.exists(dirname(s$fifo)))
  # no reads file: only the profiles are written
  expect_setequal(list.files(dir, recursive = TRUE),
                  c("db.syldb", file.path("sylph", basename(res$profile))))
})

test_that("funprofiler_stream() streams each run into funcprofiler", {
  calls <- mock_stream()
  dir <- stream_dir()
  db <- local_file(dir, "KOs.sig.zip")
  res <- suppressMessages(funprofiler_stream(stream_runs, database = db,
                                             outdir = dir))
  expect_equal(res$status, c("profiled", "profiled"))
  expect_equal(basename(res$profile),
               paste0(stream_runs$run_accession,
                      "_k11_scale1000_ko_profiles.csv"))
  s <- calls$streams[[2]]
  expect_equal(s$env, "funprofiler_env")
  expect_equal(s$cmd[1:6], c("funcprofiler", s$fifo, db, "11", "1000",
                             res$profile[2]))
  expect_equal(s$cmd[7:8], c("-t", "1000"))
})

test_that("rgi_stream() streams each run into rgi bwt, from localDB's directory", {
  calls <- mock_stream()
  dir <- stream_dir()
  dir.create(file.path(dir, "localDB"))
  writeLines("ref", file.path(dir, "localDB", "card_reference.fasta"))
  outdir <- file.path(dir, "rgi")
  msgs <- capture_messages(res <- rgi_stream(
    stream_runs, card_db = file.path(dir, "localDB"), outdir = outdir,
    threads = 2
  ))
  expect_match(msgs, "[2/2] SRR0000002: streaming and mapping reads to CARD (kma)",
               fixed = TRUE, all = FALSE)
  expect_equal(res$status, c("mapped", "mapped"))
  s <- calls$streams[[1]]
  expect_equal(s$env, "rgi_env")
  expect_equal(s$cmd[1:2], c("bash", "-c"))
  expect_equal(s$cmd[5], normalizePath(dir))
  bwt <- s$cmd[match("rgi", s$cmd):length(s$cmd)]
  expect_equal(bwt[1:4], c("rgi", "bwt", "-1", s$fifo))
  expect_false("-2" %in% bwt)
  expect_true("--local" %in% bwt)
  # the BAM is deleted unless keep_bam = TRUE
  expect_false(any(grepl("[.]bam$", list.files(outdir))))
})

test_that("each aligner, or k and scaled, gets its own stream", {
  calls <- mock_stream()
  dir <- stream_dir()
  dir.create(file.path(dir, "localDB"))
  writeLines("ref", file.path(dir, "localDB", "card_reference.fasta"))
  res <- suppressMessages(rgi_stream(stream_runs[1, ],
                                     card_db = file.path(dir, "localDB"),
                                     aligner = c("kma", "bowtie2"),
                                     outdir = dir))
  expect_equal(res$status, c("mapped", "mapped"))
  expect_length(calls$streams, 2)
})

test_that("a failed stream is recorded, leaves nothing, and the rest continue", {
  calls <- mock_stream(fail_stream = "SRR0000001")
  dir <- stream_dir()
  db <- local_file(dir, "db.syldb")
  outdir <- file.path(dir, "sylph")
  expect_warning(
    res <- suppressMessages(sylph_stream(stream_runs, database = db,
                                         outdir = outdir)),
    "\\[1/2\\] SRR0000001: fastq-dump \\| sylph sketch failed"
  )
  expect_equal(res$status, c("failed", "profiled"))
  expect_equal(list.files(outdir, all.files = TRUE, no.. = TRUE),
               basename(res$profile[2]))

  calls <- mock_stream(fail_stream = "SRR0000002")
  dir.create(file.path(dir, "localDB"))
  writeLines("ref", file.path(dir, "localDB", "card_reference.fasta"))
  expect_warning(
    res <- suppressMessages(rgi_stream(stream_runs,
                                       card_db = file.path(dir, "localDB"),
                                       outdir = file.path(dir, "rgi"))),
    "fastq-dump \\| rgi bwt failed"
  )
  expect_equal(res$status, c("mapped", "failed"))
  expect_false(any(startsWith(list.files(file.path(dir, "rgi")),
                              "SRR0000002")))
})

test_that("the *_stream() and *_runs() functions skip each other's outputs", {
  calls <- mock_stream()
  dir <- stream_dir()
  db <- local_file(dir, "db.syldb")
  outdir <- file.path(dir, "sylph")
  first <- suppressMessages(sylph_runs(stream_runs[1, ], database = db,
                                       outdir = outdir,
                                       working_file = file.path(dir, "w.gz")))
  res <- suppressMessages(sylph_stream(stream_runs, database = db,
                                       outdir = outdir))
  expect_equal(res$status, c("skipped", "profiled"))
  expect_equal(vapply(calls$streams, `[[`, "", "run"), "SRR0000002")

  res <- suppressMessages(sylph_runs(stream_runs, database = db,
                                     outdir = outdir,
                                     working_file = file.path(dir, "w.gz")))
  expect_equal(res$status, c("skipped", "skipped"))
})

test_that("the *_stream() functions check their inputs before streaming", {
  calls <- mock_stream()
  dir <- stream_dir()
  expect_error(sylph_stream(stream_runs, database = file.path(dir, "none")),
               "sylph database not found")
  expect_error(funprofiler_stream(stream_runs, database = "x", k = 0),
               "`k`")
  expect_error(rgi_stream(stream_runs, card_db = file.path(dir, "localDB")),
               "CARD database not found")
  calls <- mock_stream(envs = "sra_env")
  db <- local_file(dir, "db.syldb")
  expect_error(sylph_stream(stream_runs, database = db),
               "'sylph_env' does not exist")
  expect_length(calls$streams, 0)
})

test_that("the *_stream() functions pass stall_timeout to each stream", {
  calls <- mock_stream()
  dir <- stream_dir()
  db <- local_file(dir, "db.syldb")
  suppressMessages(sylph_stream(stream_runs, database = db,
                                outdir = file.path(dir, "a")))
  expect_equal(calls$stall, c("300", "300"))
  calls <- mock_stream()
  suppressMessages(sylph_stream(stream_runs, database = db,
                                outdir = file.path(dir, "b"),
                                stall_timeout = 45))
  expect_equal(calls$stall, c("45", "45"))
  calls <- mock_stream()
  suppressMessages(sylph_stream(stream_runs, database = db,
                                outdir = file.path(dir, "c"),
                                stall_timeout = Inf))
  expect_equal(calls$stall, c("0", "0"))
  expect_error(sylph_stream(stream_runs, database = db, stall_timeout = 0),
               "`stall_timeout`")
  expect_error(sylph_stream(stream_runs, database = db, retries = -1),
               "`retries`")
})

test_that("a failed stream is streamed again on a retry", {
  calls <- mock_stream(fail_stream = "SRR0000001")
  dir <- stream_dir()
  db <- local_file(dir, "db.syldb")
  expect_warning(res <- suppressMessages(sylph_stream(
    stream_runs, database = db, outdir = dir, retries = 2
  )), "SRR0000001")
  runs_streamed <- vapply(calls$streams, `[[`, "", "run")
  expect_equal(sum(runs_streamed == "SRR0000001"), 3)
  expect_equal(sum(runs_streamed == "SRR0000002"), 1)
  expect_equal(res$status, c("failed", "profiled"))
})
