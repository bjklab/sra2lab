
setup_conda_sra <- function() {
  system("conda create -n sra_env -c conda-forge -c bioconda sra-tools")
}

document_conda_sra <- function(write_yml = FALSE) {
  out <- system("conda sra_env export", intern = TRUE)
  ifelse(write_yml, readr::write_lines(out, sep = "\n"), NA)
  return(cat(out, sep = "\n"))
}

setup_conda_sylph <- function() {
  system("conda create -n sylph_env -c conda-forge -c bioconda sylph")
}

document_conda_sylph <- function() {
  out <- system("conda sylph_env export", intern = TRUE)
  ifelse(write_yml, readr::write_lines(out, sep = "\n"), NA)
  return(cat(out, sep = "\n"))
}

setup_conda_sourmash <- function() {
  system("conda create -n smash_env -c conda-forge -c bioconda sourmash")
}

document_conda_sourmash <- function() {
  out <- system("conda smash_env export", intern = TRUE)
  ifelse(write_yml, readr::write_lines(out, sep = "\n"), NA)
  return(cat(out, sep = "\n"))
}

setup_conda_funprofiler <- function() {
  # per environment.yml & setup instructions at https://github.com/KoslickiLab/fmh-funprofiler
  system("conda create -n funprofiler_env -c conda-forge -c bioconda pandas numpy sourmash biom-format")
  system("~/miniforge3/condabin/conda run -n funprofiler_env pip install git+https://github.com/KoslickiLab/fmh-funprofiler.git")
}

document_conda_funprofiler <- function() {
  out <- system("conda funprofiler_env export", intern = TRUE)
  ifelse(write_yml, readr::write_lines(out, sep = "\n"), NA)
  return(cat(out, sep = "\n"))
}

