
setup_conda_sra <- function() {
  
}

document_conda_sra <- function(write_yml = FALSE) {
  out <- system("ls -la", intern = TRUE)
  ifelse(write_yml, readr::write_lines(out, sep = "\n"), NA)
  return(cat(out, sep = "\n"))
}

setup_conda_sylph <- function() {

}

document_conda_sylph <- function() {

}

setup_conda_sourmash <- function() {

}

document_conda_sourmash <- function() {

}

setup_conda_funprofiler <- function() {

}

document_conda_funprofiler <- function() {

}

# run conda smash over all specimens
prep_sm_dat |> 
  pmap(.f = ~ system(sprintf("~/miniforge3/condabin/conda run -n smash sourmash sketch dna -p k=31 %s %s --name '%s' -o data/sourmash_sketches_noabund/%s", ..1, ..2, ..3, ..4), intern = TRUE))
