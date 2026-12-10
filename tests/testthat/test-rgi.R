# run_conda() is mocked throughout, so these tests never call conda or NCBI.

# Mock run_conda() for the download and `rgi bwt`. rgi bwt records its
# arguments, the directory it would run in, and the reads' first lines, then
# writes every output file for its -o prefix. Samples in `fail` exit with 1
# after writing a partial output.
mock_rgi <- function(env = parent.frame(), envs = c("sra_env", "rgi_env"),
                     fail = character()) {
  calls <- new.env()
  calls$bwt <- list()
  calls$cwd <- character()
  calls$seen <- list()
  calls$stdout <- list()
  local_mocked_bindings(
    run_conda = function(args, intern = FALSE, stdout = "", stderr = "") {
      if (identical(args[1:2], c("env", "list"))) {
        return(paste(c("base", envs), "/c"))
      }
      prefetched <- mock_prefetch_call(args)
      if (!is.null(prefetched)) return(prefetched)
      calls$stdout[[length(calls$stdout) + 1]] <- c(stdout, stderr)
      if ("fasterq-dump" %in% unlist(strsplit(args, " "))) {
        n <- length(args)
        writeLines(strrep(paste0("@", basename(args[n - 3]), "\nACGT\n+\nIIII\n"), 5),
                   args[n - 2])
        return(0L)
      }
      if ("bwt" %in% args) {
        i <- match("rgi", args)
        calls$cwd <- c(calls$cwd, if (identical(args[5], "bash")) args[9]
                       else NA_character_)
        bwt <- args[i:length(args)]
        calls$bwt[[length(calls$bwt) + 1]] <- bwt
        reads <- bwt[c(match("-1", bwt), match("-2", bwt)) + 1]
        reads <- reads[!is.na(reads)]
        calls$seen[[length(calls$seen) + 1]] <- vapply(reads, function(f) {
          readLines(if (grepl("[.]gz$", f)) gzfile(f) else f, n = 1)
        }, character(1), USE.NAMES = FALSE)
        prefix <- bwt[match("-o", bwt) + 1]
        id <- sub("_.*$", "", basename(prefix))
        if (nzchar(stderr)) writeLines(c("rgi log", "kma ran"), stderr)
        if (id %in% fail) {
          writeLines("partial", paste0(prefix, ".allele_mapping_data.txt"))
          return(1L)
        }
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

# A directory with localDB/ holding the given reference files.
local_card_db <- function(files = "card_reference.fasta") {
  dir <- tempfile("db")
  dir.create(file.path(dir, "localDB"), recursive = TRUE)
  for (f in files) writeLines("ref", file.path(dir, "localDB", f))
  file.path(dir, "localDB")
}

runs <- tibble::tibble(run_accession = c("SRR0000001", "SRR0000002"))

test_that("rgi_runs() maps each downloaded run with rgi bwt", {
  calls <- mock_rgi()
  db <- local_card_db()
  dir <- tempfile()
  dir.create(dir)
  outdir <- file.path(dir, "data", "rgi")
  working <- file.path(dir, "working_data.fastq.gz")

  msgs <- capture_messages(
    res <- rgi_runs(runs, card_db = db, outdir = outdir,
                    working_file = working, threads = 4)
  )
  expect_match(msgs, "[1/2] SRR0000001: mapping reads to CARD (kma)",
               fixed = TRUE, all = FALSE)
  expect_match(msgs, "Done: 2 mapped, 0 skipped, 0 failed.", fixed = TRUE,
               all = FALSE)
  expect_s3_class(res, "tbl_df")
  expect_named(res, c("run_accession", "aligner", "include_wildcard",
                      "include_other_models", "gene_mapping", "status",
                      "message"))
  expect_equal(res$status, c("mapped", "mapped"))
  expect_equal(basename(res$gene_mapping),
               c("SRR0000001_kma.gene_mapping_data.txt",
                 "SRR0000002_kma.gene_mapping_data.txt"))

  # the six result files are kept; the BAM is not
  expect_setequal(list.files(outdir),
                  paste0(rep(c("SRR0000001", "SRR0000002"), each = 6),
                         "_kma.", rgi_bwt_outputs))
  expect_false(file.exists(working))

  bwt <- calls$bwt[[1]]
  expect_equal(bwt[1:3], c("rgi", "bwt", "-1"))
  expect_equal(basename(bwt[4]), basename(working))
  expect_true(startsWith(bwt[4], "/"))
  expect_false("-2" %in% bwt)
  expect_equal(bwt[match("-a", bwt) + 1], "kma")
  expect_equal(bwt[match("-n", bwt) + 1], "4")
  expect_equal(bwt[match("-o", bwt) + 1],
               file.path(normalizePath(outdir), "SRR0000001_kma"))
  expect_true(all(c("--clean", "--local") %in% bwt))
  expect_false(any(c("--include_wildcard", "--include_other_models") %in% bwt))
  # rgi runs from the directory holding localDB
  expect_equal(calls$cwd[1], normalizePath(dirname(db)))
  expect_equal(calls$seen[[1]], "@SRR0000001")
})

test_that("rgi_local() maps each specimen's R1 and R2 as a pair", {
  calls <- mock_rgi()
  fastq <- tempfile("fastq")
  dir.create(fastq)
  files <- c("S-1_S7_R1_001.fastq.gz", "S-1_S7_R2_001.fastq.gz")
  for (f in files) {
    con <- gzfile(file.path(fastq, f), "w")
    writeLines(paste0("@", sub("_R([12]).*$", "/\\1", f)), con)
    close(con)
  }
  outdir <- tempfile()
  res <- suppressMessages(rgi_local(
    tibble::tibble(specimen_id = "S-1"), fastq, card_db = local_card_db(),
    outdir = outdir, keep_bam = TRUE
  ))
  expect_named(res, c("specimen_id", "aligner", "include_wildcard",
                      "include_other_models", "gene_mapping", "status",
                      "message"))
  expect_equal(res$status, "mapped")
  expect_equal(basename(res$gene_mapping), "S-1_kma.gene_mapping_data.txt")
  bwt <- calls$bwt[[1]]
  expect_equal(bwt[c(3, 5)], c("-1", "-2"))
  expect_equal(basename(bwt[c(4, 6)]), files)
  expect_equal(calls$seen[[1]], c("@S-1_S7/1", "@S-1_S7/2"))
  # keep_bam = TRUE keeps the alignments
  expect_true(all(file.exists(file.path(
    outdir, paste0("S-1_kma.", rgi_bam_outputs)))))
  expect_setequal(list.files(fastq), files)
})

test_that("rgi_local() passes on read_labels", {
  calls <- mock_rgi()
  fastq <- tempfile("fastq")
  dir.create(fastq)
  files <- c("S-1_1.fastq", "S-1_2.fastq")
  for (f in files) writeLines(paste0("@", f), file.path(fastq, f))
  res <- suppressMessages(rgi_local(
    tibble::tibble(specimen_id = "S-1"), fastq, card_db = local_card_db(),
    outdir = tempfile(), read_labels = c("_1", "_2")
  ))
  expect_equal(res$status, "mapped")
  expect_equal(calls$bwt[[1]][c(3, 5)], c("-1", "-2"))
  expect_equal(basename(calls$bwt[[1]][c(4, 6)]), files)
})

test_that("rgi_local() maps a single reads file", {
  calls <- mock_rgi()
  fastq <- tempfile("fastq")
  dir.create(fastq)
  con <- gzfile(file.path(fastq, "S-1.fastq.gz"), "w")
  writeLines("@S-1", con)
  close(con)
  rgi_single <- function(layout) {
    suppressMessages(rgi_local(
      tibble::tibble(specimen_id = "S-1"), fastq, card_db = local_card_db(),
      outdir = tempfile(), layout = layout
    ))
  }
  expect_no_warning(res <- rgi_single("interleaved"))
  expect_equal(res$status, "mapped")
  expect_equal(basename(calls$bwt[[1]][4]), "S-1.fastq.gz")
  expect_false("-2" %in% calls$bwt[[1]])
  expect_warning(res <- rgi_single("single"), "KMA as interleaved pairs")
  expect_equal(res$status, "mapped")
})

test_that("options set the rgi bwt flags and the output names", {
  calls <- mock_rgi()
  db <- local_card_db(c("card_wildcard_reference_all.fasta"))
  dir <- tempfile()
  res <- suppressMessages(rgi_runs(
    runs[1, ], card_db = db, aligner = c("kma", "bowtie2"),
    include_wildcard = TRUE, include_other_models = TRUE,
    outdir = file.path(dir, "rgi"), working_file = file.path(dir, "w.gz")
  ))
  expect_equal(res$aligner, c("kma", "bowtie2"))
  expect_equal(basename(res$gene_mapping),
               c("SRR0000001_kma_wildcard_other_models.gene_mapping_data.txt",
                 "SRR0000001_bowtie2_wildcard_other_models.gene_mapping_data.txt"))
  # one download, then one rgi bwt per aligner
  expect_length(calls$bwt, 2)
  expect_equal(calls$bwt[[2]][match("-a", calls$bwt[[2]]) + 1], "bowtie2")
  expect_true(all(c("--include_wildcard", "--include_other_models") %in%
                    calls$bwt[[1]]))
})

test_that("card_db = NULL uses the environment's data without --local", {
  calls <- mock_rgi()
  dir <- tempfile()
  res <- suppressMessages(rgi_runs(runs[1, ], card_db = NULL,
                                   outdir = file.path(dir, "rgi"),
                                   working_file = file.path(dir, "w.gz")))
  expect_equal(res$status, "mapped")
  expect_false("--local" %in% calls$bwt[[1]])
  expect_true(is.na(calls$cwd[1]))
})

test_that("card_db must hold the reference rgi bwt needs", {
  mock_rgi()
  expect_error(rgi_runs(runs, card_db = file.path(tempfile(), "localDB")),
               "CARD database not found")
  expect_error(rgi_runs(runs, card_db = tempdir()),
               "named `localDB`")
  expect_error(rgi_runs(runs, card_db = c("a", "b")), "`card_db`")

  db <- local_card_db("card_reference.fasta")
  expect_error(rgi_runs(runs, card_db = db, include_other_models = TRUE),
               "lacks card_reference_all.fasta.*--card_annotation_all_models")
  expect_error(rgi_runs(runs, card_db = db, include_wildcard = TRUE),
               "lacks card_wildcard_reference.fasta.*--wildcard_annotation")
  expect_error(rgi_runs(runs, card_db = local_card_db(character())),
               "lacks card_reference.fasta")
})

test_that("a failed sample is cleaned up and the rest continue", {
  mock_rgi(fail = "SRR0000001")
  dir <- tempfile()
  outdir <- file.path(dir, "rgi")
  expect_warning(
    res <- suppressMessages(rgi_runs(runs, card_db = local_card_db(),
                                     outdir = outdir,
                                     working_file = file.path(dir, "w.gz"))),
    "SRR0000001: rgi bwt failed"
  )
  expect_equal(res$status, c("failed", "mapped"))
  expect_true(is.na(res$gene_mapping[1]))
  # nothing is left behind for the failed run
  expect_false(any(startsWith(list.files(outdir), "SRR0000001")))
})

test_that("existing outputs are skipped unless overwrite = TRUE", {
  calls <- mock_rgi()
  db <- local_card_db()
  dir <- tempfile()
  outdir <- file.path(dir, "rgi")
  dir.create(outdir, recursive = TRUE)
  old <- file.path(outdir, "SRR0000001_kma.gene_mapping_data.txt")
  writeLines("old", old)
  res <- suppressMessages(rgi_runs(runs, card_db = db, outdir = outdir,
                                   working_file = file.path(dir, "w.gz")))
  expect_equal(res$status, c("skipped", "mapped"))
  expect_length(calls$bwt, 1)
  expect_equal(readLines(old), "old")

  res <- suppressMessages(rgi_runs(runs, card_db = db, outdir = outdir,
                                   overwrite = TRUE,
                                   working_file = file.path(dir, "w.gz")))
  expect_equal(res$status, c("mapped", "mapped"))
  expect_equal(readLines(old), "SRR0000001")
})

test_that("quiet = TRUE logs tool output and reports it on failure", {
  calls <- mock_rgi(fail = "SRR0000002")
  dir <- tempfile()
  expect_warning(
    res <- suppressMessages(rgi_runs(runs, card_db = local_card_db(),
                                     outdir = file.path(dir, "rgi"),
                                     quiet = TRUE,
                                     working_file = file.path(dir, "w.gz"))),
    "rgi bwt failed \\(exit status 1\\)\\. Last output:"
  )
  expect_match(res$message[2], "kma ran", fixed = TRUE)
  expect_true(all(nzchar(unlist(calls$stdout))))
})

test_that("rgi_runs() and rgi_local() validate their arguments", {
  mock_rgi(envs = "sra_env")
  db <- local_card_db()
  expect_error(rgi_runs(runs, card_db = db), "'rgi_env' does not exist")

  mock_rgi()
  expect_error(rgi_runs(runs, card_db = db, aligner = "minimap2"),
               "`aligner` must be one or more of")
  expect_error(rgi_runs(runs, card_db = db, include_wildcard = NA),
               "`include_wildcard`")
  expect_error(rgi_runs(runs, card_db = db, keep_bam = "yes"), "`keep_bam`")
  expect_error(rgi_runs("SRR1", card_db = db), "data frame")
  expect_error(rgi_local(tibble::tibble(specimen_id = "S-1"),
                         file.path(tempfile(), "nope"), card_db = db),
               "`local_files` must be an existing directory")

  f <- formals(rgi_runs)
  expect_equal(f$card_db, "../localDB")
  expect_equal(f$aligner, "kma")
  expect_equal(eval(f$outdir), file.path("data", "rgi"))
  expect_false(f$keep_bam)
  expect_equal(eval(formals(rgi_local)$outdir), file.path("data", "rgi"))
})
