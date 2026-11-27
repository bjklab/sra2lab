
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

}

document_conda_funprofiler <- function() {

}

# run conda smash over all specimens
prep_sm_dat |> 
  pmap(.f = ~ system(sprintf("~/miniforge3/condabin/conda run -n smash sourmash sketch dna -p k=31 %s %s --name '%s' -o data/sourmash_sketches_noabund/%s", ..1, ..2, ..3, ..4), intern = TRUE))
