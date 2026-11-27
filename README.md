# sra2lab

The *sra2lab* package sets up and documents the conda environments used to
download sequence data from the NCBI Sequence Read Archive and to profile it.

| Tool | Setup | Document | Default env |
|------|-------|----------|-------------|
| [SRA Toolkit](https://github.com/ncbi/sra-tools) | `setup_conda_sra()` | `document_conda_sra()` | `sra_env` |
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
document_conda_sra(write_yml = TRUE, file = "envs/sra_env.yml")
```
