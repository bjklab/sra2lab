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
