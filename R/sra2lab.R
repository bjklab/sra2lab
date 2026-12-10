#' Set up conda environments for SRA download and profiling tools
#'
#' Each `setup_conda_*()` function creates a conda environment holding one
#' tool, installed from the conda-forge and bioconda channels:
#' \describe{
#'   \item{`setup_conda_sra()`}{[SRA Toolkit](https://github.com/ncbi/sra-tools)
#'     (`sra-tools`) and [EDirect](https://www.ncbi.nlm.nih.gov/books/NBK179288/)
#'     (`entrez-direct`, which provides `esearch` and `efetch` for
#'     [get_bioproject_runs()]), and [pigz](https://zlib.net/pigz/), which
#'     compresses the downloaded reads on several threads, in `sra_env`. To
#'     add pigz to an `sra_env` made by an earlier version of sra2lab, run
#'     `conda install -n sra_env -c conda-forge pigz` in a terminal; without
#'     it, the reads are compressed (more slowly) with `gzip`.}
#'   \item{`setup_conda_sylph()`}{[sylph](https://github.com/bluenote-1577/sylph),
#'     in `sylph_env`, for [sylph_runs()].}
#'   \item{`setup_conda_sourmash()`}{[sourmash](https://github.com/sourmash-bio/sourmash),
#'     in `smash_env`, for [smash_runs()].}
#'   \item{`setup_conda_funprofiler()`}{[fmh-funprofiler](https://github.com/KoslickiLab/fmh-funprofiler),
#'     in `funprofiler_env`, for [funprofiler_runs()]. Its dependencies (pandas, numpy, sourmash and
#'     biom-format, per the project's `environment.yml`) come from conda;
#'     funprofiler itself is then installed into the environment with `pip`
#'     from GitHub.}
#'   \item{`setup_conda_rgi()`}{[RGI](https://github.com/arpcard/rgi), the
#'     Resistance Gene Identifier for the Comprehensive Antibiotic Resistance
#'     Database (CARD), in `rgi_env`. `rgi` brings its own tools (BLAST,
#'     DIAMOND, Prodigal, Bowtie2, BWA, KMA, SAMtools and others). The
#'     Jellyfish k-mer counter, which `rgi kmer_build` uses, is added as the
#'     bioconda package `kmer-jellyfish`, because conda would otherwise
#'     install an unrelated Python package that shares the name `jellyfish`.
#'     RGI needs CARD's reference data loaded before it can analyse anything;
#'     see "Loading CARD reference data" below.}
#' }
#'
#' The conda executable is found by [conda_bin()].
#'
#' The SRA Toolkit, sylph and RGI have no Windows version on conda, so on
#' Windows `setup_conda_sra()`, `setup_conda_sylph()` and `setup_conda_rgi()`
#' stop with an error. Use *sra2lab* in the Windows Subsystem for Linux (WSL)
#' instead: see [Using sra2lab on
#' Windows](https://bjklab.github.io/sra2lab/articles/windows-wsl.html).
#'
#' Before creating anything, each function checks (with `conda env list`)
#' whether an environment named `env_name` already exists. If it does, the
#' function stops with an error and leaves that environment untouched, unless
#' `overwrite = TRUE`, in which case the existing environment is removed
#' (`conda env remove`) and created again.
#'
#' @section Loading CARD reference data:
#' `setup_conda_rgi()` installs RGI but not CARD's reference data, which RGI
#' must load before analysis. Download the latest data from CARD and load it
#' into the working directory (`--local`), as described in RGI's
#' [loading documentation](https://github.com/arpcard/rgi/blob/master/docs/rgi_load.rst):
#' \preformatted{wget https://card.mcmaster.ca/latest/data
#' tar -xvf data ./card.json
#' conda run -n rgi_env rgi load --card_json card.json --local}
#' Different analyses (e.g. `rgi bwt` for metagenomic reads, or k-mer
#' prediction of pathogen of origin) need further CARD and WildCARD data;
#' see RGI's documentation.
#'
#' @param env_name Name of the conda environment to create.
#' @param yes If `TRUE`, pass `--yes` to conda so it runs without asking for
#'   confirmation.
#' @param overwrite If `TRUE` and `env_name` already exists, remove it and
#'   create it again. If `FALSE` (the default), an existing environment
#'   raises an error.
#'
#' @return The exit status of the last conda command, invisibly (`0` on
#'   success).
#' @seealso [document_conda_sra()] to export an environment created here.
#' @name setup_conda
#' @examples
#' \dontrun{
#' setup_conda_sra()
#' setup_conda_sylph(yes = TRUE)
#' setup_conda_rgi(yes = TRUE)
#'
#' # rebuild an environment that already exists
#' setup_conda_sra(overwrite = TRUE)
#' }
NULL

#' @rdname setup_conda
#' @export
setup_conda_sra <- function(env_name = "sra_env", yes = FALSE,
                            overwrite = FALSE) {
  stop_on_windows("setup_conda_sra()", "the SRA Toolkit")
  conda_create(env_name, c("sra-tools", "entrez-direct", "pigz"),
               yes = yes, overwrite = overwrite)
}

#' @rdname setup_conda
#' @export
setup_conda_sylph <- function(env_name = "sylph_env", yes = FALSE,
                              overwrite = FALSE) {
  stop_on_windows("setup_conda_sylph()", "sylph")
  conda_create(env_name, "sylph", yes = yes, overwrite = overwrite)
}

#' @rdname setup_conda
#' @export
setup_conda_sourmash <- function(env_name = "smash_env", yes = FALSE,
                                 overwrite = FALSE) {
  conda_create(env_name, "sourmash", yes = yes, overwrite = overwrite)
}

#' @rdname setup_conda
#' @export
setup_conda_funprofiler <- function(env_name = "funprofiler_env", yes = FALSE,
                                    overwrite = FALSE) {
  # per environment.yml & setup instructions at
  # https://github.com/KoslickiLab/fmh-funprofiler
  status <- conda_create(
    env_name,
    c("pandas", "numpy", "sourmash", "biom-format"),
    yes = yes,
    overwrite = overwrite
  )
  if (status != 0) {
    stop("`conda create` failed for environment '", env_name, "'.", call. = FALSE)
  }
  invisible(run_conda(c(
    "run", "-n", env_name,
    "pip", "install", "git+https://github.com/KoslickiLab/fmh-funprofiler.git"
  )))
}

#' @rdname setup_conda
#' @export
setup_conda_rgi <- function(env_name = "rgi_env", yes = FALSE,
                            overwrite = FALSE) {
  stop_on_windows("setup_conda_rgi()", "RGI")
  # per https://github.com/arpcard/rgi (conda_env.yml); kmer-jellyfish is the
  # Jellyfish k-mer counter (bioconda's "jellyfish" is old, and has no builds
  # for some platforms)
  conda_create(env_name, c("rgi", "kmer-jellyfish"), yes = yes,
               overwrite = overwrite)
}

#' Document conda environments
#'
#' Each `document_conda_*()` function runs `conda env export` for the matching
#' environment created by a [setup_conda] function, prints the result, and
#' optionally writes it to a YAML file so the environment can be recreated
#' with `conda env create -f <file>`.
#'
#' @param env_name Name of the conda environment to export.
#' @param write_yml If `TRUE`, write the export to `<dir>/<file>`.
#' @param dir Directory to save the YAML file in when `write_yml` is `TRUE`.
#'   Created if needed. Defaults to `methods/` in the working directory.
#' @param file Name of the YAML file to write in `dir`. Defaults to
#'   `<env_name>.yml`.
#'
#' @return The lines of the environment export, invisibly.
#' @name document_conda
#' @examples
#' \dontrun{
#' document_conda_sra()
#' # writes methods/sylph_env.yml
#' document_conda_sylph(write_yml = TRUE)
#'
#' # writes envs/sra.yml
#' document_conda_sra(write_yml = TRUE, dir = "envs", file = "sra.yml")
#' }
NULL

#' @rdname document_conda
#' @export
document_conda_sra <- function(env_name = "sra_env", write_yml = FALSE,
                               dir = "methods",
                               file = paste0(env_name, ".yml")) {
  conda_export(env_name, write_yml = write_yml, dir = dir, file = file)
}

#' @rdname document_conda
#' @export
document_conda_sylph <- function(env_name = "sylph_env", write_yml = FALSE,
                                 dir = "methods",
                                 file = paste0(env_name, ".yml")) {
  conda_export(env_name, write_yml = write_yml, dir = dir, file = file)
}

#' @rdname document_conda
#' @export
document_conda_sourmash <- function(env_name = "smash_env", write_yml = FALSE,
                                    dir = "methods",
                                    file = paste0(env_name, ".yml")) {
  conda_export(env_name, write_yml = write_yml, dir = dir, file = file)
}

#' @rdname document_conda
#' @export
document_conda_funprofiler <- function(env_name = "funprofiler_env",
                                       write_yml = FALSE,
                                       dir = "methods",
                                       file = paste0(env_name, ".yml")) {
  conda_export(env_name, write_yml = write_yml, dir = dir, file = file)
}

#' @rdname document_conda
#' @export
document_conda_rgi <- function(env_name = "rgi_env", write_yml = FALSE,
                               dir = "methods",
                               file = paste0(env_name, ".yml")) {
  conda_export(env_name, write_yml = write_yml, dir = dir, file = file)
}

#' Locate the conda executable
#'
#' `conda` is often a shell function rather than a program on the `PATH`, so
#' it may not be visible to R. The executable is looked up, in order, from:
#' \enumerate{
#'   \item the `sra2lab.conda` option, e.g.
#'     `options(sra2lab.conda = "/opt/miniconda3/bin/conda")`;
#'   \item `default`, the Miniconda location `~/miniconda3/bin/conda`;
#'   \item the `CONDA_EXE` environment variable, set by `conda init`;
#'   \item `conda` on the `PATH`.
#' }
#'
#' @param default Path to try when the `sra2lab.conda` option is not set.
#'
#' @return The path to the conda executable. An error is raised if none is
#'   found.
#' @export
#' @examples
#' \dontrun{
#' conda_bin()
#' }
conda_bin <- function(default = "~/miniconda3/bin/conda") {
  candidates <- c(
    getOption("sra2lab.conda", ""),
    default,
    Sys.getenv("CONDA_EXE"),
    unname(Sys.which("conda"))
  )
  candidates <- path.expand(candidates[nzchar(candidates)])
  found <- candidates[file.exists(candidates)]
  if (length(found) == 0) {
    stop(
      "Could not find conda. Set `options(sra2lab.conda = \"/path/to/conda\")` ",
      "or the CONDA_EXE environment variable.",
      call. = FALSE
    )
  }
  found[[1]]
}

# Internal helpers ---------------------------------------------------------

conda_channels <- c("conda-forge", "bioconda")

is_windows <- function() .Platform$OS.type == "windows"

# Stop before calling conda if `tool` has no Windows build on bioconda, since
# conda's own error (PackagesNotFoundInChannelsError) does not say why. R
# inside WSL is R for Linux, so it is not stopped.
stop_on_windows <- function(fun, tool) {
  if (is_windows()) {
    stop("`", fun, "` can't run on Windows, because ", tool, " has no ",
         "Windows version on conda.\n",
         "Use sra2lab in the Windows Subsystem for Linux (WSL) instead, with ",
         "R and conda installed there too. To set it up, see:\n",
         "https://bjklab.github.io/sra2lab/articles/windows-wsl.html",
         call. = FALSE)
  }
  invisible(NULL)
}

# `stdout` / `stderr`: "" prints to the console, TRUE captures the output as
# a character vector, and a file path writes it to that file.
run_conda <- function(args, intern = FALSE, stdout = if (intern) TRUE else "",
                      stderr = "") {
  system2(conda_bin(), args = shQuote(args), stdout = stdout, stderr = stderr)
}

conda_env_names <- function() {
  out <- run_conda(c("env", "list"), intern = TRUE)
  out <- trimws(out[!grepl("^\\s*(#|$)", out)])
  # each line is "<name> [*] <prefix>", or just "<prefix>" for unnamed envs
  fields <- strsplit(out, "\\s+")
  unique(unlist(lapply(fields, function(f) c(f[1], basename(f[length(f)])))))
}

conda_env_exists <- function(env_name) {
  env_name %in% conda_env_names()
}

conda_create <- function(env_name, packages, channels = conda_channels,
                         yes = FALSE, overwrite = FALSE) {
  if (conda_env_exists(env_name)) {
    if (!isTRUE(overwrite)) {
      stop(
        "Conda environment '", env_name, "' already exists. ",
        "Choose another `env_name`, or set `overwrite = TRUE` to remove and ",
        "recreate it. To see what it contains, run `conda env export -n ",
        env_name, "` (or the matching document_conda_*() function).",
        call. = FALSE
      )
    }
    message("Removing existing conda environment '", env_name,
            "' before recreating it.")
    status <- run_conda(c("env", "remove", "-n", env_name,
                          if (isTRUE(yes)) "--yes"))
    if (status != 0) {
      stop("`conda env remove` failed for environment '", env_name, "'.",
           call. = FALSE)
    }
  }
  args <- c(
    "create", "-n", env_name,
    as.vector(rbind("-c", channels)),
    packages,
    if (isTRUE(yes)) "--yes"
  )
  invisible(run_conda(args))
}

conda_export <- function(env_name, write_yml = FALSE, dir = "methods",
                         file = paste0(env_name, ".yml")) {
  out <- run_conda(c("env", "export", "-n", env_name), intern = TRUE)
  status <- attr(out, "status")
  if (!is.null(status) && status != 0) {
    stop("`conda env export` failed for environment '", env_name, "'.",
         call. = FALSE)
  }
  if (isTRUE(write_yml)) {
    if (!is.character(dir) || length(dir) != 1 || is.na(dir) || !nzchar(dir)) {
      stop("`dir` must be a single directory path.", call. = FALSE)
    }
    if (!is.character(file) || length(file) != 1 || is.na(file) ||
        !nzchar(file)) {
      stop("`file` must be a single file name.", call. = FALSE)
    }
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    path <- file.path(dir, file)
    writeLines(out, path)
    message("Wrote ", path)
  }
  cat(out, sep = "\n")
  invisible(out)
}
