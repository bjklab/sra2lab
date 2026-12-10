# run_conda() is mocked throughout, so these tests never call conda.

# Mock run_conda() for sourmash, sylph and funcprofiler calls on local reads.
# Each tool records the first line of each reads file it was given, and
# writes a fake output. Specimens in `fail` exit with status 1.
mock_local <- function(env = parent.frame(),
                       envs = c("smash_env", "sylph_env", "funprofiler_env"),
                       fail = character()) {
  calls <- new.env()
  calls$args <- list()
  calls$seen <- list()
  first_lines <- function(files) {
    vapply(files, function(f) {
      con <- if (grepl("\\.gz$", f)) gzfile(f) else file(f)
      on.exit(close(con))
      paste(readLines(con), collapse = "|")
    }, character(1), USE.NAMES = FALSE)
  }
  local_mocked_bindings(
    run_conda = function(args, intern = FALSE, stdout = "", stderr = "") {
      if (identical(args[1:2], c("env", "list"))) {
        return(paste(c("base", envs), "/c"))
      }
      if ("fileinfo" %in% args) {
        return(paste0('{"sketch_info": [{"ksize": 11, "moltype": "protein", ',
                      '"scaled": 1000}]}'))
      }
      calls$args[[length(calls$args) + 1]] <- args
      if (identical(args[5:6], c("sourmash", "sketch"))) {
        name <- args[match("--name", args) + 1]
        reads <- args[(match("-o", args) + 2):length(args)]
        calls$seen[[length(calls$seen) + 1]] <- first_lines(reads)
        if (name %in% fail) return(1L)
        writeLines(name, args[match("-o", args) + 1])
        return(0L)
      }
      if ("python" %in% args) {
        rest <- args[(match("-c", args) + 2):length(args)]
        name <- readLines(rest[1])
        quads <- matrix(rest[-1], nrow = 4)
        for (j in seq_len(ncol(quads))) writeLines(name, quads[4, j])
        return(0L)
      }
      if (identical(args[5:6], c("sylph", "sketch"))) {
        name <- args[match("-S", args) + 1]
        flags <- if ("-r" %in% args) "-r" else c("-1", "-2")
        reads <- args[match(flags, args) + 1]
        calls$seen[[length(calls$seen) + 1]] <- first_lines(reads)
        if (name %in% fail) return(1L)
        dir <- args[match("-d", args) + 1]
        dir.create(dir, recursive = TRUE, showWarnings = FALSE)
        writeLines(name, file.path(dir, paste0(name, ".paired.sylsp")))
        return(0L)
      }
      if (identical(args[5:6], c("sylph", "profile"))) {
        name <- readLines(args[length(args)])
        writeLines(c("Sample_file\tGenome_file", paste0(name, "\tg1.fa")),
                   args[match("-o", args) + 1])
        return(0L)
      }
      if (identical(args[5], "funcprofiler")) {
        reads <- args[6]
        calls$seen[[length(calls$seen) + 1]] <- first_lines(reads)
        writeLines("sketch", paste0(reads, "_sketch_1.sig.zip"))
        name <- sub("^@", "", strsplit(first_lines(reads), "|",
                                       fixed = TRUE)[[1]][1])
        if (name %in% fail) return(1L)
        writeLines(c("ko_id,abundance", "ko:K00001,1"), args[10])
        return(0L)
      }
      stop("unexpected conda call")
    },
    .env = env
  )
  calls
}

# A directory of paired FASTQ files; each file's only line is "@<id>/<read>".
local_fastq <- function(files, gz = TRUE) {
  dir <- tempfile("fastq")
  dir.create(dir)
  for (f in files) {
    stem <- sub("_R[12](_001)?\\.f(ast)?q(\\.gz)?$", "", f)
    read <- sub("^.*_R([12]).*$", "\\1", f)
    con <- if (grepl("\\.gz$", f)) gzfile(file.path(dir, f), "w") else
      file(file.path(dir, f), "w")
    writeLines(paste0("@", stem, "/", read), con)
    close(con)
  }
  dir
}

specimens <- tibble::tibble(specimen_id = c("S-1", "S-10"),
                            subject = c("A", "B"))
illumina <- c("S-1_S7_R1_001.fastq.gz", "S-1_S7_R2_001.fastq.gz",
              "S-10_S8_R1_001.fastq.gz", "S-10_S8_R2_001.fastq.gz")

test_that("match_local_reads() matches files as lv2sra does", {
  dir <- local_fastq(c(
    "S-1_R1.fastq.gz", "S-1_R2.fastq.gz",            # exact
    "S-10_S3_R1_001.fastq.gz", "S-10_S3_R2_001.fastq.gz",  # prefix + "_"
    "S-2_R1.fq",                                     # R2 missing
    "S-3_S1_R1_001.fastq.gz", "S-3_S1_R2_001.fastq.gz",
    "S-3_R1.fastq.gz", "S-3_R2.fastq.gz",            # two pairs
    "S-1_1_S9_R1_001.fastq.gz", "S-1_1_S9_R2_001.fastq.gz",  # S-1_1, not S-1
    "OTHER_R1.fastq.gz", "notes.txt"
  ))
  ids <- c("S-1", "S-10", "S-2", "S-3", "S-4", "S-1_1")
  expect_warning(
    expect_warning(
      expect_message(pairs <- match_local_reads(ids, dir),
                     "specimens with files found: 5 of 6"),
      "more than one pair.*S-3"
    ),
    "2 specimen\\(s\\) lack an R1 and/or R2 file.*S-2, S-4"
  )
  expect_equal(pairs$specimen_id, ids)
  expect_equal(basename(pairs$r1),
               c("S-1_R1.fastq.gz", "S-10_S3_R1_001.fastq.gz", "S-2_R1.fq",
                 "S-3_R1.fastq.gz", NA, "S-1_1_S9_R1_001.fastq.gz"))
  expect_equal(basename(pairs$r2),
               c("S-1_R2.fastq.gz", "S-10_S3_R2_001.fastq.gz", NA,
                 "S-3_R2.fastq.gz", NA, "S-1_1_S9_R2_001.fastq.gz"))
  expect_equal(dirname(pairs$r1[1]), dir)
})

test_that("matching is case-sensitive and character-exact", {
  dir <- local_fastq(c("s_1_R1.fastq.gz", "s_1_R2.fastq.gz"))
  pairs <- suppressWarnings(suppressMessages(
    match_local_reads(c("S_1", "s-1"), dir)
  ))
  expect_true(all(is.na(pairs$r1)))
})

test_that("smash_local() sketches each specimen's R1 and R2 together", {
  calls <- mock_local()
  fastq <- local_fastq(illumina)
  outdir <- file.path(tempfile(), "data", "smash")
  msgs <- capture_messages(
    res <- smash_local(specimens, fastq, k = c(21, 31), outdir = outdir)
  )
  expect_match(msgs, "[1/2] S-1: reading S-1_S7_R1_001.fastq.gz + S-1_S7_R2_001.fastq.gz",
               fixed = TRUE, all = FALSE)
  expect_match(msgs, "4 sketched, 0 skipped, 0 failed", all = FALSE)
  expect_s3_class(res, "tbl_df")
  expect_named(res, c("specimen_id", "k", "scaled", "method", "signature",
                      "status", "message"))
  expect_equal(res$specimen_id, rep(c("S-1", "S-10"), each = 2))
  expect_equal(basename(res$signature),
               c("S-1_k21_scale1000_seed42_abund.sig",
                 "S-1_k31_scale1000_seed42_abund.sig",
                 "S-10_k21_scale1000_seed42_abund.sig",
                 "S-10_k31_scale1000_seed42_abund.sig"))
  expect_true(all(file.exists(res$signature)))

  sketch <- calls$args[[1]]
  expect_equal(sketch[1:4], c("run", "--no-capture-output", "-n", "smash_env"))
  expect_equal(sketch[c(9, 11)], c("k=21,scaled=1000,abund,seed=42",
                                   "k=31,scaled=1000,abund,seed=42"))
  expect_equal(sketch[match("--name", sketch) + 1], "S-1")
  expect_equal(calls$seen[[1]], c("@S-1_S7/1", "@S-1_S7/2"))
  # the local reads are left in place
  expect_setequal(list.files(fastq), illumina)
})

test_that("sylph_local() profiles each specimen as a read pair", {
  calls <- mock_local()
  fastq <- local_fastq(illumina)
  dir <- tempfile()
  dir.create(dir)
  db <- file.path(dir, "db.syl2db")
  writeLines("db", db)
  res <- suppressMessages(sylph_local(specimens, fastq, database = db,
                                      outdir = file.path(dir, "out"),
                                      threads = 2))
  expect_named(res, c("specimen_id", "profile", "status", "message"))
  expect_equal(res$status, c("profiled", "profiled"))
  expect_equal(basename(res$profile),
               c("S-1_profiling.tsv", "S-10_profiling.tsv"))
  expect_equal(readLines(res$profile[2])[2], "S-10\tg1.fa")

  sketch <- calls$args[[1]]
  expect_equal(sketch[7:8], c("-t", "2"))
  expect_equal(sketch[9:12], c("-1", file.path(fastq, illumina[1]),
                               "-2", file.path(fastq, illumina[2])))
  expect_equal(sketch[13:14], c("-S", "S-1"))
  profile <- calls$args[[2]]
  expect_equal(profile[9:10], c("-d", db))
  expect_match(profile[length(profile)], "S-1\\.paired\\.sylsp$")
})

test_that("funprofiler_local() joins R1 and R2 and cleans up", {
  calls <- mock_local()
  fastq <- local_fastq(illumina)
  dir <- tempfile()
  dir.create(dir)
  db <- file.path(dir, "KOs.sig.zip")
  writeLines("db", db)
  working <- file.path(dir, "working_data.fastq.gz")
  res <- suppressMessages(funprofiler_local(
    specimens, fastq, database = db, outdir = file.path(dir, "out"),
    working_file = working
  ))
  expect_named(res, c("specimen_id", "k", "scaled", "profile", "status",
                      "message"))
  expect_equal(res$status, c("profiled", "profiled"))
  expect_equal(basename(res$profile),
               c("S-1_k11_scale1000_ko_profiles.csv",
                 "S-10_k11_scale1000_ko_profiles.csv"))
  fp <- calls$args[[1]]
  expect_equal(fp[6:9], c(working, db, "11", "1000"))
  # the joined file held R1 then R2
  expect_equal(calls$seen[[1]], "@S-1_S7/1|@S-1_S7/2")
  expect_equal(calls$seen[[2]], "@S-10_S8/1|@S-10_S8/2")
  # only the database and the profiles remain
  expect_setequal(list.files(dir, recursive = TRUE),
                  c("KOs.sig.zip", file.path("out", basename(res$profile))))
  expect_setequal(list.files(fastq), illumina)
})

test_that("funprofiler_local() handles uncompressed reads", {
  calls <- mock_local()
  plain <- c("S-1_R1.fastq", "S-1_R2.fastq")
  fastq <- local_fastq(plain)
  dir <- tempfile()
  dir.create(dir)
  db <- file.path(dir, "KOs.sig.zip")
  writeLines("db", db)
  res <- suppressMessages(funprofiler_local(
    specimens[1, ], fastq, database = db, outdir = file.path(dir, "out"),
    working_file = file.path(dir, "w.fastq.gz")
  ))
  expect_equal(res$status, "profiled")
  expect_equal(calls$args[[1]][6], file.path(dir, "w.fastq"))
  expect_equal(calls$seen[[1]], "@S-1/1|@S-1/2")
  expect_false(any(file.exists(file.path(dir, c("w.fastq", "w.fastq.gz")))))
})

test_that("mixed compression in a pair is a failure for that specimen", {
  mock_local()
  fastq <- local_fastq(c("S-1_R1.fastq.gz", "S-1_R2.fastq"))
  dir <- tempfile()
  dir.create(dir)
  db <- file.path(dir, "KOs.sig.zip")
  writeLines("db", db)
  expect_warning(
    res <- suppressMessages(funprofiler_local(
      specimens[1, ], fastq, database = db, outdir = file.path(dir, "out"),
      working_file = file.path(dir, "w.fastq.gz")
    )),
    "both be gzipped or both uncompressed"
  )
  expect_equal(res$status, "failed")
})

test_that("specimens without a pair fail and the rest continue", {
  calls <- mock_local(fail = "S-10")
  fastq <- local_fastq(c(illumina, "S-2_R1_001.fastq.gz"))
  three <- tibble::tibble(specimen_id = c("S-2", "S-1", "S-10"))
  outdir <- tempfile()
  warns <- character()
  res <- withCallingHandlers(
    suppressMessages(smash_local(three, fastq, outdir = outdir)),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_match(warns, "lack an R1 and/or R2 file.*S-2", all = FALSE)
  expect_match(warns, "\\[1/3\\] S-2: no R1/R2 read pair found", all = FALSE)
  expect_match(warns, "\\[3/3\\] S-10: sourmash sketch failed", all = FALSE)
  expect_equal(res$status, c("failed", "sketched", "failed"))
  expect_equal(is.na(res$signature), c(TRUE, FALSE, TRUE))
  expect_length(calls$args, 2)
})

test_that("existing outputs are skipped unless overwrite = TRUE", {
  calls <- mock_local()
  fastq <- local_fastq(illumina)
  outdir <- tempfile()
  dir.create(outdir)
  old <- file.path(outdir, "S-1_k31_scale1000_seed42_abund.sig")
  writeLines("old", old)
  res <- suppressMessages(smash_local(specimens, fastq, outdir = outdir))
  expect_equal(res$status, c("skipped", "sketched"))
  expect_equal(readLines(old), "old")
  res <- suppressMessages(smash_local(specimens, fastq, outdir = outdir,
                                      overwrite = TRUE))
  expect_equal(res$status, c("sketched", "sketched"))
  expect_equal(readLines(old), "S-1")
})

test_that("the local functions validate their inputs", {
  fastq <- local_fastq(illumina)
  mock_local(envs = "sylph_env")
  expect_error(smash_local(specimens, fastq), "'smash_env' does not exist")

  mock_local()
  expect_error(smash_local(tibble::tibble(id = "S-1"), fastq),
               "`specimen_id` column")
  expect_error(smash_local(tibble::tibble(specimen_id = c("A", "A")), fastq),
               "unique; duplicated: A")
  expect_error(smash_local(tibble::tibble(specimen_id = "a/b"), fastq),
               "no '/'")
  expect_error(smash_local(tibble::tibble(specimen_id = NA), fastq),
               "non-empty")
  expect_error(smash_local(specimens, file.path(fastq, "nope")),
               "`local_files` must be an existing directory")
  expect_error(smash_local(specimens, fastq, seed = c(1, 2)), "only one seed")
  expect_error(sylph_local(specimens, fastq,
                           database = file.path(fastq, "no.syl2db")),
               "sylph database not found")
  expect_error(funprofiler_local(specimens, fastq, k = 31,
                                 database = file.path(fastq, illumina[1])),
               "7, 11 or 15")
})

test_that("the local functions have the documented defaults", {
  expect_equal(eval(formals(smash_local)$outdir), file.path("data", "smash"))
  expect_equal(eval(formals(sylph_local)$outdir), file.path("data", "sylph"))
  expect_equal(eval(formals(funprofiler_local)$outdir),
               file.path("data", "funprofiler"))
  expect_equal(formals(sylph_local)$database,
               formals(sylph_runs)$database)
  expect_equal(formals(funprofiler_local)$database,
               formals(funprofiler_runs)$database)
  expect_false(formals(smash_local)$quiet)
})

# One reads file per specimen ------------------------------------------------

single_files <- c("S-1_S7.fastq.gz", "S-10.fq")

# A directory of single reads files; each file's only line is "@<file>".
single_fastq <- function(files = single_files) {
  dir <- tempfile("fastq")
  dir.create(dir)
  for (f in files) {
    con <- if (grepl("\\.gz$", f)) gzfile(file.path(dir, f), "w") else
      file(file.path(dir, f), "w")
    writeLines(paste0("@", f), con)
    close(con)
  }
  dir
}

test_that("match_local_reads() finds single files, ignoring R1/R2 files", {
  dir <- single_fastq(c(single_files, "S-2_R1.fastq.gz", "S-2_R2.fastq.gz",
                        "S-3.fastq.gz", "S-3_L001.fastq.gz", "OTHER.fastq",
                        "S-1.txt"))
  ids <- c("S-1", "S-10", "S-2", "S-3")
  for (layout in c("interleaved", "single")) {
    expect_warning(
      expect_warning(
        expect_message(reads <- match_local_reads(ids, dir, layout),
                       "specimens with files found: 3 of 4"),
        "more than one FASTQ file in .*only one is used for each: S-3"
      ),
      "1 specimen\\(s\\) lack a reads file.*S-2"
    )
    expect_equal(basename(reads$r1), c(single_files, NA, "S-3.fastq.gz"))
    expect_true(all(is.na(reads$r2)))
  }
  # paired layout ignores the single files
  pairs <- suppressWarnings(suppressMessages(match_local_reads(ids, dir)))
  expect_equal(basename(pairs$r1), c(NA, NA, "S-2_R1.fastq.gz", NA))
})

test_that("smash_local() and sylph_local() read a single file", {
  calls <- mock_local()
  fastq <- single_fastq()
  out <- tempfile()
  msgs <- capture_messages(
    res <- smash_local(specimens, fastq, outdir = out, layout = "single")
  )
  expect_match(msgs, "[1/2] S-1: reading S-1_S7.fastq.gz\n", fixed = TRUE,
               all = FALSE)
  expect_equal(res$status, c("sketched", "sketched"))
  expect_equal(calls$seen, list("@S-1_S7.fastq.gz", "@S-10.fq"))

  calls <- mock_local()
  db <- tempfile(fileext = ".syl2db")
  writeLines("db", db)
  res <- suppressMessages(sylph_local(specimens, fastq, database = db,
                                      outdir = out, layout = "interleaved"))
  expect_equal(res$status, c("profiled", "profiled"))
  expect_equal(calls$args[[1]][9:12],
               c("-r", file.path(fastq, "S-1_S7.fastq.gz"), "-S", "S-1"))
})

test_that("funprofiler_local() links to a single file and leaves it alone", {
  calls <- mock_local()
  fastq <- single_fastq()
  dir <- tempfile()
  dir.create(dir)
  db <- file.path(dir, "KOs.sig.zip")
  writeLines("db", db)
  res <- suppressMessages(funprofiler_local(
    specimens, fastq, database = db, outdir = file.path(dir, "out"),
    working_file = file.path(dir, "w.fastq.gz"), layout = "single"
  ))
  expect_equal(res$status, c("profiled", "profiled"))
  # the working file keeps each file's own compression
  expect_equal(calls$args[[1]][6], file.path(dir, "w.fastq.gz"))
  expect_equal(calls$args[[2]][6], file.path(dir, "w.fastq"))
  expect_equal(calls$seen, list("@S-1_S7.fastq.gz", "@S-10.fq"))
  # no working file or sketch is left, and the reads are untouched
  expect_setequal(list.files(dir), c("KOs.sig.zip", "out"))
  expect_setequal(list.files(fastq), single_files)
  expect_equal(readLines(file.path(fastq, "S-10.fq")), "@S-10.fq")
})

test_that("working_file can't be one of the reads files", {
  mock_local()
  fastq <- single_fastq()
  expect_error(
    suppressMessages(funprofiler_local(
      specimens, fastq, database = file.path(fastq, "S-10.fq"),
      outdir = tempfile(), working_file = file.path(fastq, "S-10.fq"),
      layout = "single"
    )),
    "`working_file` is also one of the local reads files"
  )
  expect_setequal(list.files(fastq), single_files)
})

test_that("a specimen without a single file fails and the rest continue", {
  mock_local()
  fastq <- single_fastq("S-10.fq")
  res <- suppressWarnings(suppressMessages(
    smash_local(specimens, fastq, outdir = tempfile(), layout = "single")
  ))
  expect_equal(res$status, c("failed", "sketched"))
  expect_match(res$message[1], "no reads file found")
})

test_that("check_layout() validates layout and warns for KMA", {
  expect_error(check_layout("merged"), "`layout` must be")
  expect_error(check_layout(c("paired", "single")), "`layout` must be")
  expect_error(check_layout(NA), "`layout` must be")
  expect_silent(check_layout("single"))
  expect_silent(check_layout("single", "bwa"))
  expect_silent(check_layout("interleaved", "kma"))
  expect_warning(check_layout("single", c("bwa", "kma")),
                 "KMA as interleaved pairs")
  for (f in list(smash_local, sylph_local, funprofiler_local, rgi_local,
                 multiprocess_local)) {
    expect_equal(formals(f)$layout, "paired")
  }
})

# Other read labels ----------------------------------------------------------

match_quietly <- function(...) {
  suppressWarnings(suppressMessages(match_local_reads(...)))
}

test_that("read_labels finds R1 and R2 files with other labels", {
  sets <- list(
    list(c("_1", "_2"), c("S-1_1.fastq.gz", "S-1_2.fastq.gz")),
    list(c("_1", "_2"), c("S-1_S7_1_001.fq", "S-1_S7_2_001.fq")),
    list(c(".R1", ".R2"), c("S-1.R1.fq.gz", "S-1.R2.fq.gz")),
    list(c("_forward", "_reverse"),
         c("S-1_forward.fastq", "S-1_reverse.fastq")),
    list(c("_1_trimmed", "_2_trimmed"),
         c("S-1_1_trimmed.fastq.gz", "S-1_2_trimmed.fastq.gz")),
    # one label may contain the other, or look like "_001"
    list(c("_R", "_R2"), c("S-1_R.fastq", "S-1_R2.fastq")),
    list(c("_001", "_002"), c("S-1_001.fastq", "S-1_002.fastq")),
    list(c("1", "2"), c("S-1_R1_001.fastq", "S-1_R2_001.fastq")),
    # regular expression characters are literal
    list(c("_(1)+[a]", "_(2)+[a]"),
         c("S-1_(1)+[a].fastq", "S-1_(2)+[a].fastq"))
  )
  for (s in sets) {
    dir <- single_fastq(s[[2]])
    expect_no_warning(suppressMessages(
      pairs <- match_local_reads("S-1", dir, read_labels = s[[1]])
    ))
    expect_equal(basename(c(pairs$r1, pairs$r2)), s[[2]])
    # the order of the labels decides which file is R1
    pairs <- match_quietly("S-1", dir, read_labels = rev(s[[1]]))
    expect_equal(basename(c(pairs$r2, pairs$r1)), s[[2]])
  }
})

test_that("read_labels are literal and other labels are not used", {
  # "." is a dot, not any character
  dir <- single_fastq(c("S-1_1.fastq", "S-1_2.fastq"))
  expect_true(is.na(match_quietly("S-1", dir, read_labels = c(".1", ".2"))$r1))
  # the default does not guess, and says which labels it looked for
  expect_warning(
    suppressMessages(pairs <- match_local_reads("S-1", dir)),
    "\"_R1\" and \"_R2\"; set `read_labels`"
  )
  expect_true(is.na(pairs$r1))

  # IDs ending in _1 and _2 keep their own files
  files <- c("S_1_1.fastq", "S_1_2.fastq", "S_2_1.fastq", "S_2_2.fastq")
  dir <- single_fastq(c(files, "S_1_R1.fastq", "S_1_R2.fastq"))
  pairs <- match_quietly(c("S_1", "S_2"), dir, read_labels = c("_1", "_2"))
  expect_equal(basename(c(pairs$r1, pairs$r2)), files[c(1, 3, 2, 4)])
})

test_that("single-file layouts ignore files with the read_labels", {
  dir <- single_fastq(c("S-1.fastq", "S-1_1.fastq", "S-1_2.fastq"))
  expect_no_warning(suppressMessages(
    reads <- match_local_reads("S-1", dir, "interleaved", c("_1", "_2"))
  ))
  expect_equal(basename(reads$r1), "S-1.fastq")
})

test_that("the local functions pass on read_labels", {
  fastq <- single_fastq(c("S-1_1.fastq.gz", "S-1_2.fastq.gz"))
  s1 <- specimens[1, ]
  seen <- c("@S-1_1.fastq.gz", "@S-1_2.fastq.gz")
  dir <- tempfile()
  dir.create(dir)
  db <- file.path(dir, "db")
  writeLines("db", db)

  calls <- mock_local()
  res <- suppressMessages(smash_local(s1, fastq, outdir = file.path(dir, "a"),
                                      read_labels = c("_1", "_2")))
  expect_equal(res$status, "sketched")
  res <- suppressMessages(sylph_local(s1, fastq, database = db,
                                      outdir = file.path(dir, "b"),
                                      read_labels = c("_1", "_2")))
  expect_equal(res$status, "profiled")
  res <- suppressMessages(funprofiler_local(
    s1, fastq, database = db, outdir = file.path(dir, "c"),
    working_file = file.path(dir, "w.fastq.gz"), read_labels = c("_1", "_2")
  ))
  expect_equal(res$status, "profiled")
  expect_equal(calls$seen, list(seen, seen, paste(seen, collapse = "|")))
})

test_that("read_labels are validated", {
  for (bad in list("_1", c("_1", "_1"), c("_1", NA), c("", "_2"), 1:2, NULL,
                   c("a/1", "a/2"), c("_1", "_2", "_3"))) {
    expect_error(check_read_labels(bad), "two different strings")
  }
  expect_error(check_read_labels(c("_1.fastq.gz", "_2.fastq.gz")),
               "must not include the FASTQ file ending")
  expect_silent(check_read_labels(c("_1", "_2")))
  fastq <- local_fastq(illumina)
  for (f in list(smash_local, sylph_local, funprofiler_local, rgi_local,
                 multiprocess_local)) {
    expect_equal(eval(formals(f)$read_labels), c("_R1", "_R2"))
    expect_error(f(specimens, fastq, read_labels = "_1"), "`read_labels` must")
  }
})
