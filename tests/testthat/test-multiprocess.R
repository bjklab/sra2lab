# run_conda() is mocked throughout, so these tests never call conda or NCBI.

# Mock run_conda() for the download and all three pathways. Every tool
# records which tool ran, the sample it ran for, and the first lines of the
# reads it was given. `fail` maps a tool ("download", "smash", "sylph",
# "funprofiler") to the samples it fails for.
mock_multi <- function(env = parent.frame(),
                       envs = c("sra_env", "smash_env", "sylph_env",
                                "funprofiler_env", "rgi_env"),
                       fail = list()) {
  calls <- new.env()
  calls$log <- character()
  calls$seen <- list()
  calls$working_at_sketch <- character()
  fails <- function(tool, id) id %in% fail[[tool]]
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
        return(paste0('{"sketch_info": [{"ksize": 7, "moltype": "protein", ',
                      '"scaled": 1000}, {"ksize": 11, "moltype": "protein", ',
                      '"scaled": 1000}]}'))
      }
      log <- function(tool, id, reads = NULL) {
        calls$log <- c(calls$log, paste(tool, id))
        if (!is.null(reads)) {
          calls$seen[[length(calls$seen) + 1]] <- first_lines(reads)
        }
      }
      if ("fasterq-dump" %in% unlist(strsplit(args, " "))) {
        n <- length(args)
        run <- args[n - 2]
        log("download", run)
        if (fails("download", run)) return(1L)
        writeLines(strrep(paste0("@", run, "\nACGT\n+\nIIII\n"), 5),
                   args[n - 1])
        return(0L)
      }
      if (identical(args[5:6], c("sourmash", "sketch"))) {
        name <- args[match("--name", args) + 1]
        log("smash", name, args[(match("-o", args) + 2):length(args)])
        if (fails("smash", name)) return(1L)
        writeLines(name, args[match("-o", args) + 1])
        return(0L)
      }
      if ("python" %in% args) {
        rest <- args[(match("-c", args) + 2):length(args)]
        quads <- matrix(rest[-1], nrow = 4)
        for (j in seq_len(ncol(quads))) writeLines("split", quads[4, j])
        return(0L)
      }
      if (identical(args[5:6], c("sylph", "sketch"))) {
        name <- args[match("-S", args) + 1]
        paired <- "-1" %in% args
        reads <- if (paired) args[c(match("-1", args), match("-2", args)) + 1]
          else args[match("-r", args) + 1]
        log("sylph", name, reads)
        if (fails("sylph", name)) return(1L)
        dir <- args[match("-d", args) + 1]
        dir.create(dir, recursive = TRUE, showWarnings = FALSE)
        writeLines(name, file.path(dir, paste0(name, if (paired) ".paired",
                                               ".sylsp")))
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
        id <- sub("^@([^/]*).*$", "\\1", readLines(reads, n = 1))
        id <- sub("_S[0-9]+$", "", id)
        log("funprofiler", id, reads)
        writeLines("sketch", paste0(reads, "_sketch_1.sig.zip"))
        if (fails("funprofiler", id)) return(1L)
        writeLines(c("ko_id,abundance", "ko:K00001,1"), args[10])
        return(0L)
      }
      if ("bwt" %in% args) {
        bwt <- args[match("rgi", args):length(args)]
        reads <- bwt[c(match("-1", bwt), match("-2", bwt)) + 1]
        reads <- reads[!is.na(reads)]
        prefix <- bwt[match("-o", bwt) + 1]
        id <- sub("_(kma|bowtie2|bwa).*$", "", basename(prefix))
        log("rgi", id, reads)
        calls$rgi_args <- bwt
        if (fails("rgi", id)) return(1L)
        for (f in c(rgi_bwt_outputs, rgi_bam_outputs)) {
          writeLines(id, paste0(prefix, ".", f))
        }
        return(0L)
      }
      stop("unexpected conda call: ", paste(args, collapse = " "))
    },
    .env = env
  )
  calls
}

local_multi_dir <- function() {
  dir <- tempfile("multi")
  dir.create(dir)
  writeLines("db", file.path(dir, "gtdb.syl2db"))
  writeLines("db", file.path(dir, "KOs.sig.zip"))
  dir.create(file.path(dir, "localDB"))
  writeLines("ref", file.path(dir, "localDB", "card_reference.fasta"))
  dir
}

# multiprocess_*() arguments pointing every output into `dir`.
multi_args <- function(dir) {
  list(sylph_database = file.path(dir, "gtdb.syl2db"),
       funprofiler_database = file.path(dir, "KOs.sig.zip"),
       rgi_card_db = file.path(dir, "localDB"),
       smash_outdir = file.path(dir, "smash"),
       sylph_outdir = file.path(dir, "sylph"),
       funprofiler_outdir = file.path(dir, "funprofiler"),
       rgi_outdir = file.path(dir, "rgi"),
       working_file = file.path(dir, "working_data.fastq.gz"))
}

runs <- tibble::tibble(run_accession = c("SRR0000001", "SRR0000002"))

test_that("multiprocess_runs() downloads once and runs each pathway", {
  calls <- mock_multi()
  dir <- local_multi_dir()
  msgs <- capture_messages(
    res <- do.call(multiprocess_runs,
                   c(list(runs, process_path = c("smash", "sylph")),
                     multi_args(dir)))
  )
  expect_equal(calls$log, c("download SRR0000001", "smash SRR0000001",
                            "sylph SRR0000001", "download SRR0000002",
                            "smash SRR0000002", "sylph SRR0000002"))
  # every pathway read the same downloaded file
  seen <- unique(unlist(calls$seen[1:2]))
  expect_length(seen, 1)
  expect_match(seen, "^@SRR0000001\\|")
  expect_match(msgs, "Done: 2 sketched, 2 profiled, 0 skipped, 0 failed.",
               fixed = TRUE, all = FALSE)

  expect_s3_class(res, "tbl_df")
  expect_named(res, c("run_accession", "process", "k", "scaled", "method",
                      "aligner", "output", "status", "message"))
  expect_equal(res$process, rep(c("smash", "sylph"), 2))
  expect_equal(res$status, rep(c("sketched", "profiled"), 2))
  expect_equal(res$k, rep(c(31, NA), 2))
  expect_equal(basename(res$output),
               c("SRR0000001_k31_scale1000_seed42_abund.sig",
                 "SRR0000001_profiling.tsv",
                 "SRR0000002_k31_scale1000_seed42_abund.sig",
                 "SRR0000002_profiling.tsv"))
  expect_true(all(file.exists(res$output)))
  expect_false(file.exists(file.path(dir, "working_data.fastq.gz")))
  expect_false(dir.exists(file.path(dir, "funprofiler")))
})

test_that("process_path = all three runs all three, in the order given", {
  calls <- mock_multi()
  dir <- local_multi_dir()
  res <- suppressMessages(do.call(
    multiprocess_runs,
    c(list(runs[1, ], process_path = c("funprofiler", "smash", "sylph"),
           smash_k = c(21, 31), funprofiler_k = c(7, 11)),
      multi_args(dir))
  ))
  expect_equal(calls$log,
               c("download SRR0000001", "funprofiler SRR0000001",
                 "funprofiler SRR0000001", "smash SRR0000001",
                 "sylph SRR0000001"))
  expect_equal(res$process, c("funprofiler", "funprofiler", "smash", "smash",
                              "sylph"))
  expect_equal(res$k, c(7, 11, 21, 31, NA))
  expect_equal(basename(res$output),
               c("SRR0000001_k7_scale1000_ko_profiles.csv",
                 "SRR0000001_k11_scale1000_ko_profiles.csv",
                 "SRR0000001_k21_scale1000_seed42_abund.sig",
                 "SRR0000001_k31_scale1000_seed42_abund.sig",
                 "SRR0000001_profiling.tsv"))
  expect_true(all(file.exists(res$output)))
  # funcprofiler's leftover sketch was removed with the working file
  expect_setequal(list.files(dir),
                  c("gtdb.syl2db", "KOs.sig.zip", "localDB", "smash", "sylph",
                    "funprofiler"))
  # the default is all three pathways
  expect_equal(eval(formals(multiprocess_runs)$process_path),
               c("smash", "sylph", "funprofiler"))
})

test_that("outputs match the single-pathway functions and are shared", {
  calls <- mock_multi()
  dir <- local_multi_dir()
  a <- multi_args(dir)
  single <- suppressMessages(smash_runs(runs[1, ], outdir = a$smash_outdir,
                                        working_file = a$working_file))
  calls$log <- character()
  res <- suppressMessages(do.call(
    multiprocess_runs, c(list(runs[1, ], process_path = c("smash", "sylph")),
                         a)
  ))
  # the signature smash_runs() made is skipped; only sylph runs
  expect_equal(res$status, c("skipped", "profiled"))
  expect_equal(res$output[1], single$signature)
  expect_equal(calls$log, c("download SRR0000001", "sylph SRR0000001"))

  calls$log <- character()
  res <- suppressMessages(do.call(
    multiprocess_runs, c(list(runs[1, ], process_path = c("smash", "sylph")),
                         a)
  ))
  expect_equal(res$status, c("skipped", "skipped"))
  expect_length(calls$log, 0)
})

test_that("a failed pathway does not fail the others", {
  mock_multi(fail = list(sylph = "SRR0000001"))
  dir <- local_multi_dir()
  expect_warning(
    res <- suppressMessages(do.call(
      multiprocess_runs, c(list(runs, process_path = c("smash", "sylph")),
                           multi_args(dir))
    )),
    "\\[1/2\\] SRR0000001: sylph sketch failed"
  )
  expect_equal(res$status, c("sketched", "failed", "sketched", "profiled"))
  expect_true(file.exists(res$output[1]))
  expect_true(is.na(res$output[2]))
  expect_match(res$message[2], "sylph sketch failed")
})

test_that("a failed download fails all of that run's outputs", {
  mock_multi(fail = list(download = "SRR0000001"))
  dir <- local_multi_dir()
  expect_warning(
    res <- suppressMessages(do.call(
      multiprocess_runs, c(list(runs, process_path = c("smash", "sylph")),
                           multi_args(dir))
    )),
    "SRR0000001: fasterq-dump failed"
  )
  expect_equal(res$status, c("failed", "failed", "sketched", "profiled"))
})

test_that("multiprocess_local() uses each specimen's pair for each pathway", {
  calls <- mock_multi()
  dir <- local_multi_dir()
  fastq <- file.path(dir, "fastq")
  dir.create(fastq)
  files <- c("S-1_S7_R1_001.fastq.gz", "S-1_S7_R2_001.fastq.gz",
             "S-2_R1.fastq.gz", "S-2_R2.fastq.gz")
  for (f in files) {
    con <- gzfile(file.path(fastq, f), "w")
    writeLines(paste0("@", sub("_R[12].*$", "", f), "/",
                      sub("^.*_R([12]).*$", "\\1", f)), con)
    close(con)
  }
  specimens <- tibble::tibble(specimen_id = c("S-1", "S-2", "S-3"))
  warns <- character()
  res <- withCallingHandlers(
    suppressMessages(do.call(
      multiprocess_local, c(list(specimens, fastq), multi_args(dir))
    )),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_named(res, c("specimen_id", "process", "k", "scaled", "method",
                      "aligner", "output", "status", "message"))
  expect_equal(res$specimen_id, rep(c("S-1", "S-2", "S-3"), each = 3))
  expect_equal(res$status, c("sketched", "profiled", "profiled",
                             "sketched", "profiled", "profiled",
                             "failed", "failed", "failed"))
  expect_equal(basename(res$output[1:3]),
               c("S-1_k31_scale1000_seed42_abund.sig", "S-1_profiling.tsv",
                 "S-1_k11_scale1000_ko_profiles.csv"))
  expect_match(warns, "S-3: no R1/R2 read pair found", all = FALSE)

  expect_equal(calls$log, c("smash S-1", "sylph S-1", "funprofiler S-1",
                            "smash S-2", "sylph S-2", "funprofiler S-2"))
  # smash and sylph read R1 and R2; funprofiler read them joined
  expect_equal(calls$seen[[1]], c("@S-1_S7/1", "@S-1_S7/2"))
  expect_equal(calls$seen[[2]], c("@S-1_S7/1", "@S-1_S7/2"))
  expect_equal(calls$seen[[3]], "@S-1_S7/1|@S-1_S7/2")
  # the joined file is gone and the local files are untouched
  expect_false(any(file.exists(file.path(dir, c("working_data.fastq.gz",
                                                "working_data.fastq")))))
  expect_setequal(list.files(fastq), files)
})

test_that("only the chosen pathways' environments and databases are needed", {
  dir <- local_multi_dir()
  mock_multi(envs = c("sra_env", "smash_env"))
  res <- suppressMessages(multiprocess_runs(
    runs[1, ], process_path = "smash", sylph_database = "missing.syl2db",
    funprofiler_database = "missing.sig.zip",
    smash_outdir = file.path(dir, "smash"),
    working_file = file.path(dir, "w.gz")
  ))
  expect_equal(res$status, "sketched")
  expect_error(do.call(multiprocess_runs, c(list(runs, process_path = "sylph"),
                                            multi_args(dir))),
               "'sylph_env' does not exist")
})

test_that("multiprocess_*() validate their arguments before downloading", {
  calls <- mock_multi()
  dir <- local_multi_dir()
  a <- multi_args(dir)
  expect_error(multiprocess_runs(runs, process_path = "kraken"),
               "`process_path` must be one or more of")
  expect_error(multiprocess_runs(runs, process_path = character()),
               "`process_path`")
  expect_error(do.call(multiprocess_runs,
                       c(list(runs, process_path = "smash", smash_k = 2.5), a)),
               "`smash_k` must be")
  expect_error(do.call(multiprocess_runs,
                       c(list(runs, process_path = "smash", seed = c(1, 2)),
                         a)),
               "only one seed")
  expect_error(do.call(multiprocess_runs,
                       c(list(runs, process_path = "funprofiler",
                              funprofiler_k = 15), a)),
               "`funprofiler_k` = 15 is not in the KO database")
  expect_error(do.call(multiprocess_runs,
                       c(list(runs, process_path = "funprofiler",
                              funprofiler_k = 31), a)),
               "`funprofiler_k` must be 7, 11 or 15")
  a$sylph_database <- file.path(dir, "nope.syl2db")
  expect_error(do.call(multiprocess_runs, c(list(runs, process_path = "sylph"),
                                            a)),
               "sylph database not found")
  expect_length(calls$log, 0)

  expect_error(multiprocess_local(tibble::tibble(specimen_id = "S-1"),
                                  file.path(dir, "nope")),
               "`local_files` must be an existing directory")
})

test_that("process_path = \"rgi\" adds RGI read mapping from the same reads", {
  calls <- mock_multi()
  dir <- local_multi_dir()
  msgs <- capture_messages(res <- do.call(
    multiprocess_runs,
    c(list(runs, process_path = c("sylph", "rgi"),
           rgi_aligner = c("kma", "bwa")),
      multi_args(dir))
  ))
  # one download per run, then sylph, then rgi bwt once per aligner
  expect_equal(calls$log, c("download SRR0000001", "sylph SRR0000001",
                            "rgi SRR0000001", "rgi SRR0000001",
                            "download SRR0000002", "sylph SRR0000002",
                            "rgi SRR0000002", "rgi SRR0000002"))
  expect_match(msgs, "Done: 2 profiled, 4 mapped, 0 skipped, 0 failed.",
               fixed = TRUE, all = FALSE)
  expect_equal(res$process, rep(c("sylph", "rgi", "rgi"), 2))
  expect_equal(res$aligner, rep(c(NA, "kma", "bwa"), 2))
  expect_equal(res$status, rep(c("profiled", "mapped", "mapped"), 2))
  expect_equal(basename(res$output[1:3]),
               c("SRR0000001_profiling.tsv",
                 "SRR0000001_kma.gene_mapping_data.txt",
                 "SRR0000001_bwa.gene_mapping_data.txt"))
  # the same outputs as rgi_runs(), without the BAM
  expect_setequal(list.files(file.path(dir, "rgi")),
                  paste0(rep(c("SRR0000001", "SRR0000002"), each = 12),
                         rep(c("_kma.", "_bwa."), each = 6),
                         rgi_bwt_outputs))
  # sylph and rgi read the same downloaded file
  expect_identical(calls$seen[[1]], calls$seen[[2]])
  expect_true("--local" %in% calls$rgi_args)

  # the default process_path does not include rgi
  expect_equal(eval(formals(multiprocess_runs)$process_path),
               c("smash", "sylph", "funprofiler"))
})

test_that("multiprocess_local() runs rgi on the read pair", {
  calls <- mock_multi()
  dir <- local_multi_dir()
  fastq <- file.path(dir, "fastq")
  dir.create(fastq)
  for (f in c("S-1_R1.fastq.gz", "S-1_R2.fastq.gz")) {
    con <- gzfile(file.path(fastq, f), "w")
    writeLines(paste0("@S-1/", sub("^.*_R([12]).*$", "\\1", f)), con)
    close(con)
  }
  res <- suppressMessages(do.call(
    multiprocess_local,
    c(list(tibble::tibble(specimen_id = "S-1"), fastq,
           process_path = c("rgi", "funprofiler")),
      multi_args(dir))
  ))
  expect_equal(res$process, c("rgi", "funprofiler"))
  expect_equal(res$status, c("mapped", "profiled"))
  # rgi reads R1 and R2 as a pair; funprofiler reads them joined
  expect_equal(calls$seen[[1]], c("@S-1/1", "@S-1/2"))
  expect_equal(calls$seen[[2]], "@S-1/1|@S-1/2")
  expect_equal(calls$rgi_args[c(3, 5)], c("-1", "-2"))
})

test_that("a failed rgi pathway does not fail the others", {
  mock_multi(fail = list(rgi = "SRR0000001"))
  dir <- local_multi_dir()
  expect_warning(
    res <- suppressMessages(do.call(
      multiprocess_runs, c(list(runs[1, ], process_path = c("smash", "rgi")),
                           multi_args(dir))
    )),
    "SRR0000001: rgi bwt failed"
  )
  expect_equal(res$status, c("sketched", "failed"))
  expect_false(any(startsWith(list.files(file.path(dir, "rgi")),
                              "SRR0000001")))
})

test_that("the rgi pathway's arguments and database are checked first", {
  calls <- mock_multi()
  dir <- local_multi_dir()
  a <- multi_args(dir)
  expect_error(do.call(multiprocess_runs,
                       c(list(runs, process_path = "rgi",
                              rgi_aligner = "minimap2"), a)),
               "`rgi_aligner` must be one or more of")
  expect_error(do.call(multiprocess_runs,
                       c(list(runs, process_path = "rgi",
                              rgi_include_other_models = TRUE), a)),
               "lacks card_reference_all.fasta")
  a$rgi_card_db <- file.path(dir, "missing", "localDB")
  expect_error(do.call(multiprocess_runs, c(list(runs, process_path = "rgi"),
                                            a)),
               "CARD database not found")
  expect_length(calls$log, 0)

  mock_multi(envs = c("sra_env", "smash_env"))
  expect_error(do.call(multiprocess_runs,
                       c(list(runs, process_path = "rgi"), multi_args(dir))),
               "'rgi_env' does not exist.*setup_conda_rgi")
})
