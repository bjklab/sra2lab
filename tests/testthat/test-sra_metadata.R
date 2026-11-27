# run_conda() is mocked throughout, so these tests never call conda or NCBI.

fixture_xml <- test_path("fixtures", "sra_packages.xml")

# Mock run_conda(): `conda env list` reports `env_list`; the esearch/efetch
# call writes `xml` to its stdout file and returns `status`.
mock_sra_query <- function(env = parent.frame(), xml = fixture_xml,
                           status = 0L,
                           env_list = c("base  /c", "sra_env  /c/envs/sra_env")) {
  calls <- new.env()
  calls$args <- NULL
  local_mocked_bindings(
    run_conda = function(args, intern = FALSE, stdout = "") {
      if (identical(args[1:2], c("env", "list"))) return(env_list)
      calls$args <- args
      if (!is.null(xml)) file.copy(xml, stdout, overwrite = TRUE)
      status
    },
    .env = env
  )
  calls
}

test_that("parse_sra_xml() returns one row per run with sample attributes", {
  runs <- parse_sra_xml(fixture_xml)

  expect_s3_class(runs, "tbl_df")
  expect_equal(runs$run_accession, c("SRR0000001", "SRR0000002", "SRR0000003"))
  expect_equal(runs$experiment_accession,
               c("SRX0000001", "SRX0000001", "SRX0000002"))
  expect_equal(runs$sample_name, c("MOT-0001", "MOT-0001", "MOT-0002"))
  expect_equal(runs$biosample, c("SAMN00000001", "SAMN00000001", "SAMN00000002"))
  expect_equal(runs$host_subject_id, c("P001", "P001", NA))
  expect_equal(runs$isolation_source, c("stool", "stool", "buffer"))
  expect_equal(runs$library_layout, c("PAIRED", "PAIRED", "SINGLE"))
  expect_equal(runs$platform, rep("ILLUMINA", 3))
  expect_equal(runs$library_name, c("MOT-0001", "MOT-0001", "MOT-0002"))
  expect_equal(runs$bioproject, rep("PRJNA000001", 3))
  expect_equal(runs$spots, c(1000, 2000, 10))
  expect_type(runs$bases, "double")
  expect_equal(runs$run_alias, c("MOT-0001_L001", "MOT-0001_L002", NA))
  expect_equal(runs$study_title, c(rep("Example metagenome study", 2), NA))

  # an attribute that clashes with a fixed column gets a suffix
  expect_equal(runs$organism, c(rep("human gut metagenome", 2), "blank sample"))
  expect_equal(runs$organism_attribute, c(rep("human gut metagenome", 2), NA))

  # fixed columns come first, attributes after
  expect_equal(names(runs)[1], "run_accession")
  expect_lt(match("taxon_id", names(runs)), match("sample_name", names(runs)))
})

test_that("parse_sra_xml() returns an empty tibble for empty output", {
  empty <- tempfile()
  writeLines("", empty)
  runs <- parse_sra_xml(empty)
  expect_s3_class(runs, "tbl_df")
  expect_equal(nrow(runs), 0)
  expect_true(all(c("run_accession", "biosample") %in% names(runs)))
})

test_that("get_bioproject_runs() runs esearch/efetch in the conda env", {
  calls <- mock_sra_query()

  expect_message(runs <- get_bioproject_runs("PRJNA000001"), "PRJNA000001")
  expect_equal(nrow(runs), 3)
  expect_equal(calls$args[1:5],
               c("run", "--no-capture-output", "-n", "sra_env", "sh"))
  expect_match(calls$args[7], "esearch -db sra -query \"$1\" </dev/null | efetch -format xml",
               fixed = TRUE)
  # the accession is passed as a positional argument, not in the script
  expect_equal(calls$args[length(calls$args)], "PRJNA000001")
})

test_that("get_bioproject_runs() validates the accession", {
  calls <- mock_sra_query()
  expect_error(get_bioproject_runs("SRR123"), "BioProject accession")
  expect_error(get_bioproject_runs("PRJNA1; rm -rf ~"), "BioProject accession")
  expect_error(get_bioproject_runs(c("PRJNA1", "PRJNA2")), "single")
  expect_null(calls$args)
})

test_that("get_bioproject_runs() errors when the env is missing", {
  calls <- mock_sra_query(env_list = "base  /c")
  expect_error(get_bioproject_runs("PRJNA000001"), "setup_conda_sra")
  expect_null(calls$args)
})

test_that("get_bioproject_runs() explains missing EDirect and failures", {
  mock_sra_query(xml = NULL, status = 127L)
  expect_error(
    suppressMessages(get_bioproject_runs("PRJNA000001")),
    "EDirect \\(esearch\\) is not installed"
  )

  mock_sra_query(xml = NULL, status = 1L)
  expect_error(suppressMessages(get_bioproject_runs("PRJNA000001")),
               "query for PRJNA000001 failed")
})

test_that("get_bioproject_runs() warns when there are no runs", {
  empty <- tempfile()
  writeLines("", empty)
  mock_sra_query(xml = empty)
  expect_warning(runs <- suppressMessages(get_bioproject_runs("PRJNA999999")),
                 "No SRA runs")
  expect_equal(nrow(runs), 0)
})
