# sra2lab

The *sra2lab* package sets up and documents the conda environments used to
download sequence data from the NCBI Sequence Read Archive and to profile it.

| Tool | Setup | Document | Default env |
|------|-------|----------|-------------|
| [SRA Toolkit](https://github.com/ncbi/sra-tools) + [EDirect](https://www.ncbi.nlm.nih.gov/books/NBK179288/) | `setup_conda_sra()` | `document_conda_sra()` | `sra_env` |
| [sylph](https://github.com/bluenote-1577/sylph) | `setup_conda_sylph()` | `document_conda_sylph()` | `sylph_env` |
| [sourmash](https://github.com/sourmash-bio/sourmash) | `setup_conda_sourmash()` | `document_conda_sourmash()` | `smash_env` |
| [fmh-funprofiler](https://github.com/KoslickiLab/fmh-funprofiler) | `setup_conda_funprofiler()` | `document_conda_funprofiler()` | `funprofiler_env` |

## Installation

```r
# install.packages("devtools")
devtools::install_github("bjklab/sra2lab")
```

conda (for example [Miniconda](https://docs.anaconda.com/miniconda/)) must
be installed. By default the package uses `~/miniconda3/bin/conda`; if conda
is installed elsewhere, point the package at it:

```r
options(sra2lab.conda = "/path/to/conda")
```

## Example Workflow

```r
library(sra2lab)

# create the environments
setup_conda_sra()
setup_conda_sylph(yes = TRUE)

# print an environment's specification and save it for reproducibility
# (writes methods/sra_env.yml; use `dir` to save it elsewhere)
document_conda_sra(write_yml = TRUE)
```

## BioProject run metadata

`get_bioproject_runs()` runs `esearch -db sra -query <bioproject> | efetch -format xml`
inside `sra_env` and returns a tibble with one row per SRA run (SRR ID). The
columns hold run, experiment, library and sample accessions, plus every
BioSample attribute given at submission (e.g. `sample_name`, `sample_title`,
`host`, `isolation_source`, `collection_date`, `geo_loc_name`, `lat_lon`,
`host_subject_id`).

```r
runs <- get_bioproject_runs("PRJNA123456")
runs[, c("run_accession", "sample_name", "isolation_source", "collection_date")]
```

`sra_env` environments created before EDirect was added can be rebuilt with
`setup_conda_sra(overwrite = TRUE)`.

## Sketching runs with sourmash

`smash_runs()` takes the output of `get_bioproject_runs()` (or a filtered
version of it) and, one run at a time, downloads the reads with
`fasterq-dump --split-spot` into `working_data.fastq.gz`, sketches them with
`sourmash sketch dna`, and writes `data/smash/smash_<SRR>.sig`. Only one run's
reads are on disk at any time, and `working_data.fastq.gz` is deleted at the
end.

```r
runs <- get_bioproject_runs("PRJNA123456")
setup_conda_sourmash()
res <- smash_runs(runs, k = 31, scaled = 1000, method = "abund", seed = 42)
res[res$status == "failed", ]
```

Runs whose signature already exists are skipped, so an interrupted job can be
restarted with the same call (`overwrite = TRUE` re-sketches them).

`fasterq-dump` and `sourmash` print a lot of progress output; `quiet = TRUE`
hides it (the default is `quiet = FALSE`). If a step fails, the end of its
output is kept in the result's `message` column.
