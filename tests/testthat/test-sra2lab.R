# run_conda() is mocked throughout, so these tests never call conda.

# A `conda env list` listing to return from the mock.
fake_env_list <- c(
  "# conda environments:",
  "#",
  "# * -> active",
  "base                     /home/user/miniconda3",
  "sylph_env             *  /home/user/miniconda3/envs/sylph_env",
  "                         /other/place/unnamed_env",
  ""
)

# Mocks run_conda(). `conda env list` calls return `env_list` and are not
# recorded; every other call is recorded in `calls$args`.
capture_conda_calls <- function(env = parent.frame(), output = character(),
                                env_list = character()) {
  calls <- new.env()
  calls$args <- list()
  local_mocked_bindings(
    run_conda = function(args, intern = FALSE) {
      if (identical(args[1:2], c("env", "list"))) return(env_list)
      calls$args[[length(calls$args) + 1]] <- args
      if (intern) output else 0L
    },
    .env = env
  )
  calls
}

test_that("setup functions build the expected conda create commands", {
  calls <- capture_conda_calls()

  expect_equal(setup_conda_sra(), 0L)
  setup_conda_sylph()
  setup_conda_sourmash(env_name = "my_env", yes = TRUE)

  expect_equal(
    calls$args[[1]],
    c("create", "-n", "sra_env", "-c", "conda-forge", "-c", "bioconda",
      "sra-tools", "entrez-direct", "pigz")
  )
  expect_equal(calls$args[[2]][c(3, 8)], c("sylph_env", "sylph"))
  expect_equal(
    calls$args[[3]],
    c("create", "-n", "my_env", "-c", "conda-forge", "-c", "bioconda",
      "sourmash", "--yes")
  )
})

test_that("setup_conda_funprofiler() creates the env then pip installs", {
  calls <- capture_conda_calls()

  setup_conda_funprofiler()

  expect_length(calls$args, 2)
  expect_equal(
    calls$args[[1]][-(1:7)],
    c("pandas", "numpy", "sourmash", "biom-format")
  )
  expect_equal(calls$args[[2]][1:4], c("run", "-n", "funprofiler_env", "pip"))
  expect_match(calls$args[[2]][6], "KoslickiLab/fmh-funprofiler", fixed = TRUE)
})

test_that("setup_conda_rgi() installs rgi with the Jellyfish k-mer counter", {
  calls <- capture_conda_calls()

  expect_equal(setup_conda_rgi(), 0L)
  setup_conda_rgi(env_name = "card", yes = TRUE)

  expect_equal(
    calls$args[[1]],
    c("create", "-n", "rgi_env", "-c", "conda-forge", "-c", "bioconda",
      "rgi", "kmer-jellyfish")
  )
  expect_equal(calls$args[[2]][c(3, length(calls$args[[2]]))],
               c("card", "--yes"))
})

test_that("setup functions without a Windows build stop on Windows", {
  calls <- capture_conda_calls(env_list = fake_env_list)
  local_mocked_bindings(is_windows = function() TRUE)
  expect_error(setup_conda_sra(), "SRA Toolkit has no Windows version")
  expect_error(setup_conda_rgi(), "articles/windows-wsl.html", fixed = TRUE)
  # an existing environment is not removed first
  expect_error(setup_conda_sylph(yes = TRUE, overwrite = TRUE),
               "`setup_conda_sylph()` can't run on Windows", fixed = TRUE)
  expect_length(calls$args, 0)

  # sourmash and fmh-funprofiler's dependencies do install on Windows
  setup_conda_sourmash(env_name = "a")
  setup_conda_funprofiler(env_name = "b")
  expect_length(calls$args, 3)
})

test_that("setup_conda_rgi() stops if rgi_env already exists", {
  capture_conda_calls(env_list = c(fake_env_list,
                                   "rgi_env  /home/user/miniconda3/envs/rgi_env"))
  expect_error(setup_conda_rgi(), "'rgi_env' already exists")
})

test_that("setup_conda_funprofiler() stops if conda create fails", {
  local_mocked_bindings(run_conda = function(args, intern = FALSE) 1L)
  expect_error(setup_conda_funprofiler(), "conda create")
})

test_that("document functions export, print and optionally write YAML", {
  yml <- c("name: sra_env", "dependencies:", "  - sra-tools")
  calls <- capture_conda_calls(output = yml)

  expect_output(out <- document_conda_sra(), "name: sra_env")
  expect_equal(out, yml)
  expect_equal(calls$args[[1]], c("env", "export", "-n", "sra_env"))

  dir <- file.path(tempfile(), "nested", "envs")
  expect_message(
    expect_output(document_conda_sylph(write_yml = TRUE, dir = dir,
                                       file = "sylph.yml")),
    "Wrote .*sylph\\.yml"
  )
  expect_equal(readLines(file.path(dir, "sylph.yml")), yml)
  expect_equal(calls$args[[2]][4], "sylph_env")

  expect_output(document_conda_sourmash())
  expect_output(document_conda_funprofiler())
  expect_output(document_conda_rgi())
  expect_equal(calls$args[[3]][4], "smash_env")
  expect_equal(calls$args[[4]][4], "funprofiler_env")
  expect_equal(calls$args[[5]], c("env", "export", "-n", "rgi_env"))
})

test_that("write_yml = TRUE saves <env_name>.yml in methods/ by default", {
  yml <- c("name: x", "dependencies: []")
  capture_conda_calls(output = yml)
  wd <- tempfile("wd")
  dir.create(wd)
  old <- setwd(wd)
  on.exit(setwd(old), add = TRUE)

  # nothing is written, and no directory created, unless write_yml = TRUE
  expect_output(document_conda_sra())
  expect_false(dir.exists("methods"))

  fns <- list(document_conda_sra, document_conda_sylph,
              document_conda_sourmash, document_conda_funprofiler,
              document_conda_rgi)
  for (fn in fns) {
    expect_equal(formals(fn)$dir, "methods")
    suppressMessages(expect_output(fn(write_yml = TRUE)))
  }
  expect_setequal(
    list.files("methods"),
    c("sra_env.yml", "sylph_env.yml", "smash_env.yml", "funprofiler_env.yml",
      "rgi_env.yml")
  )
  expect_equal(readLines(file.path("methods", "sra_env.yml")), yml)

  # an env_name sets the default file name
  suppressMessages(expect_output(
    document_conda_sra(env_name = "other_env", write_yml = TRUE)
  ))
  expect_true(file.exists(file.path("methods", "other_env.yml")))
})

test_that("document functions check `dir` and `file`", {
  capture_conda_calls(output = "name: x")
  expect_error(
    suppressMessages(expect_output(document_conda_sra(write_yml = TRUE,
                                                      dir = c("a", "b")))),
    "`dir`"
  )
  expect_error(
    suppressMessages(expect_output(document_conda_sra(write_yml = TRUE,
                                                      dir = tempfile(),
                                                      file = ""))),
    "`file`"
  )
})

test_that("document functions error when conda export fails", {
  local_mocked_bindings(
    run_conda = function(args, intern = FALSE) {
      structure(character(), status = 1L)
    }
  )
  expect_error(document_conda_sra(), "conda env export")
})

test_that("conda_bin() prefers the sra2lab.conda option", {
  fake <- tempfile(fileext = ".yml")
  file.create(fake)
  old <- options(sra2lab.conda = fake)
  on.exit(options(old), add = TRUE)
  expect_equal(conda_bin(), fake)
})

test_that("conda_bin() errors when conda cannot be found", {
  old_opt <- options(sra2lab.conda = NULL)
  old_env <- Sys.getenv(c("CONDA_EXE", "PATH"), unset = NA)
  on.exit({
    options(old_opt)
    for (v in names(old_env)) {
      if (is.na(old_env[[v]])) Sys.unsetenv(v) else
        do.call(Sys.setenv, as.list(old_env[v]))
    }
  }, add = TRUE)
  Sys.unsetenv("CONDA_EXE")
  Sys.setenv(PATH = tempfile())

  expect_error(conda_bin(default = tempfile()), "Could not find conda")
})

test_that("conda_bin() falls back to the miniconda3 default path", {
  old <- options(sra2lab.conda = NULL)
  on.exit(options(old), add = TRUE)
  fake <- tempfile()
  file.create(fake)
  expect_equal(conda_bin(default = fake), fake)
  expect_equal(formals(conda_bin)$default, "~/miniconda3/bin/conda")
})

test_that("conda_env_names() parses named, active and unnamed environments", {
  local_mocked_bindings(run_conda = function(args, intern = FALSE) fake_env_list)
  names <- conda_env_names()
  expect_true(all(c("base", "sylph_env", "unnamed_env") %in% names))
  expect_false("*" %in% names)
  expect_true(conda_env_exists("sylph_env"))
  expect_false(conda_env_exists("sra_env"))
})

test_that("setup functions stop if the environment already exists", {
  calls <- capture_conda_calls(env_list = fake_env_list)

  expect_error(setup_conda_sylph(), "'sylph_env' already exists")
  expect_error(setup_conda_funprofiler(env_name = "base"), "already exists")
  expect_length(calls$args, 0)

  # a name that does not exist yet is created as usual
  setup_conda_sra()
  expect_equal(calls$args[[1]][1:3], c("create", "-n", "sra_env"))
})

test_that("overwrite = TRUE removes the existing environment first", {
  calls <- capture_conda_calls(env_list = fake_env_list)

  expect_message(
    setup_conda_sylph(overwrite = TRUE, yes = TRUE),
    "Removing existing conda environment 'sylph_env'"
  )
  expect_equal(calls$args[[1]], c("env", "remove", "-n", "sylph_env", "--yes"))
  expect_equal(calls$args[[2]][1:3], c("create", "-n", "sylph_env"))
})

test_that("setup stops if removing the existing environment fails", {
  local_mocked_bindings(
    run_conda = function(args, intern = FALSE) {
      if (identical(args[1:2], c("env", "list"))) fake_env_list else 1L
    }
  )
  expect_error(
    suppressMessages(setup_conda_sylph(overwrite = TRUE)),
    "conda env remove"
  )
})
