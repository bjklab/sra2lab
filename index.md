# sra2lab

The *sra2lab* package sets up and documents the conda environments used
to find and download sequence data from the NCBI Sequence Read Archive
(SRA) and to profile it. It also retrieves run-level SRA and BioSample
metadata for a BioProject, and sketches SRA runs with sourmash
([`smash_runs()`](https://bjklab.github.io/sra2lab/reference/smash_runs.md)),
profiles their taxa with sylph
([`sylph_runs()`](https://bjklab.github.io/sra2lab/reference/sylph_runs.md)),
or profiles their KEGG Orthology (KO) content with fmh-funprofiler
([`funprofiler_runs()`](https://bjklab.github.io/sra2lab/reference/funprofiler_runs.md)),
or finds their antibiotic resistance genes with the CARD Resistance Gene
Identifier
([`rgi_runs()`](https://bjklab.github.io/sra2lab/reference/rgi_runs.md)),
one run at a time, so a whole BioProject can be processed without
storing all of its reads locally.
[`smash_stream()`](https://bjklab.github.io/sra2lab/reference/smash_stream.md),
[`sylph_stream()`](https://bjklab.github.io/sra2lab/reference/sylph_stream.md),
[`funprofiler_stream()`](https://bjklab.github.io/sra2lab/reference/funprofiler_stream.md)
and
[`rgi_stream()`](https://bjklab.github.io/sra2lab/reference/rgi_stream.md)
do the same without storing any reads at all, by streaming each run
straight into the tool.
[`smash_local()`](https://bjklab.github.io/sra2lab/reference/local_reads.md),
[`sylph_local()`](https://bjklab.github.io/sra2lab/reference/local_reads.md),
[`funprofiler_local()`](https://bjklab.github.io/sra2lab/reference/local_reads.md)
and
[`rgi_local()`](https://bjklab.github.io/sra2lab/reference/rgi_local.md)
do the same for reads you already have on disk, found by specimen ID,
and
[`multiprocess_runs()`](https://bjklab.github.io/sra2lab/reference/multiprocess.md)
and
[`multiprocess_local()`](https://bjklab.github.io/sra2lab/reference/multiprocess.md)
run several of these pathways on each run or read pair in one pass.

*sra2lab* is part of the
[kmerverse](https://bjklab.github.io/kmerverse/), a set of R packages
for microbiome science, molecular epidemiology and microbial genomics
that work together.

| Tool | Setup | Document | Default env |
|----|----|----|----|
| [SRA Toolkit](https://github.com/ncbi/sra-tools) + [EDirect](https://www.ncbi.nlm.nih.gov/books/NBK179288/) | [`setup_conda_sra()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md) | [`document_conda_sra()`](https://bjklab.github.io/sra2lab/reference/document_conda.md) | `sra_env` |
| [sylph](https://github.com/bluenote-1577/sylph) | [`setup_conda_sylph()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md) | [`document_conda_sylph()`](https://bjklab.github.io/sra2lab/reference/document_conda.md) | `sylph_env` |
| [sourmash](https://github.com/sourmash-bio/sourmash) | [`setup_conda_sourmash()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md) | [`document_conda_sourmash()`](https://bjklab.github.io/sra2lab/reference/document_conda.md) | `smash_env` |
| [fmh-funprofiler](https://github.com/KoslickiLab/fmh-funprofiler) | [`setup_conda_funprofiler()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md) | [`document_conda_funprofiler()`](https://bjklab.github.io/sra2lab/reference/document_conda.md) | `funprofiler_env` |
| [RGI](https://github.com/arpcard/rgi) (CARD Resistance Gene Identifier) | [`setup_conda_rgi()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md) | [`document_conda_rgi()`](https://bjklab.github.io/sra2lab/reference/document_conda.md) | `rgi_env` |

## Installation

``` r

# install.packages("pak")
pak::pak("bjklab/sra2lab")
```

[pak](https://pak.r-lib.org/) installs *sra2lab*’s R dependencies as
well.

*sra2lab* runs on macOS and Linux. **On Windows**, use it inside the
Windows Subsystem for Linux (WSL), because several of its tools have no
Windows version on conda. [Using sra2lab on
Windows](https://bjklab.github.io/sra2lab/articles/windows-wsl.html)
explains how to set up WSL, R and conda, and how to work from Positron
or VS Code.

### Vignettes

The vignettes are on the [package
website](https://bjklab.github.io/sra2lab/articles/), under Articles.
Four walk through complete workflows on a public BioProject
([PRJNA1556220](https://www.ncbi.nlm.nih.gov/sra/PRJNA1556220), skin and
gut swab metagenomes), from setting up an analysis directory and conda
environments to combining and plotting the results:

- [Taxonomic profiling with
  sylph](https://bjklab.github.io/sra2lab/articles/sylph-workflow.html)
- [Functional profiling with
  fmh-funprofiler](https://bjklab.github.io/sra2lab/articles/funprofiler-workflow.html)
- [Antibiotic resistance genes with
  RGI](https://bjklab.github.io/sra2lab/articles/rgi-workflow.html)
- [All three in one
  pass](https://bjklab.github.io/sra2lab/articles/multiprocess-workflow.html)

Two shorter ones show how to [process local reads in
parallel](https://bjklab.github.io/sra2lab/articles/parallel-local.html),
several specimens at a time, and how to [set up a Windows
PC](https://bjklab.github.io/sra2lab/articles/windows-wsl.html).

## Requirements

*sra2lab* runs its tools through conda and downloads data from NCBI, so
a few things must be in place outside R.

### conda (all functions)

Every function needs [conda](https://docs.conda.io/), for example
[Miniconda](https://docs.anaconda.com/miniconda/). By default the
package uses `~/miniconda3/bin/conda`; if conda is installed elsewhere,
point the package at it:

``` r

options(sra2lab.conda = "/path/to/conda")
```

If conda can’t be found (via this option, `~/miniconda3/bin/conda`, the
`CONDA_EXE` environment variable or the `PATH`), the functions stop with
an error saying so.
[`conda_bin()`](https://bjklab.github.io/sra2lab/reference/conda_bin.md)
shows which conda will be used.

### conda environments (per function)

Each function runs its tools in a conda environment, which the matching
`setup_conda_*()` function creates (see [step
1](#id_1-set-up-the-conda-environments)):

| Function | Needs | Create with |
|----|----|----|
| [`get_bioproject_runs()`](https://bjklab.github.io/sra2lab/reference/get_bioproject_runs.md) | `sra_env` | [`setup_conda_sra()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md) |
| [`smash_runs()`](https://bjklab.github.io/sra2lab/reference/smash_runs.md) | `sra_env`, `smash_env` | [`setup_conda_sra()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md), [`setup_conda_sourmash()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md) |
| [`sylph_runs()`](https://bjklab.github.io/sra2lab/reference/sylph_runs.md) | `sra_env`, `sylph_env` | [`setup_conda_sra()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md), [`setup_conda_sylph()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md) |
| [`funprofiler_runs()`](https://bjklab.github.io/sra2lab/reference/funprofiler_runs.md) | `sra_env`, `funprofiler_env` | [`setup_conda_sra()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md), [`setup_conda_funprofiler()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md) |
| [`rgi_runs()`](https://bjklab.github.io/sra2lab/reference/rgi_runs.md) | `sra_env`, `rgi_env` | [`setup_conda_sra()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md), [`setup_conda_rgi()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md) |
| [`smash_stream()`](https://bjklab.github.io/sra2lab/reference/smash_stream.md) | `sra_env`, `smash_env` | [`setup_conda_sra()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md), [`setup_conda_sourmash()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md) |
| [`sylph_stream()`](https://bjklab.github.io/sra2lab/reference/sylph_stream.md) | `sra_env`, `sylph_env` | [`setup_conda_sra()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md), [`setup_conda_sylph()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md) |
| [`funprofiler_stream()`](https://bjklab.github.io/sra2lab/reference/funprofiler_stream.md) | `sra_env`, `funprofiler_env` | [`setup_conda_sra()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md), [`setup_conda_funprofiler()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md) |
| [`rgi_stream()`](https://bjklab.github.io/sra2lab/reference/rgi_stream.md) | `sra_env`, `rgi_env` | [`setup_conda_sra()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md), [`setup_conda_rgi()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md) |
| [`smash_local()`](https://bjklab.github.io/sra2lab/reference/local_reads.md) | `smash_env` | [`setup_conda_sourmash()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md) |
| [`sylph_local()`](https://bjklab.github.io/sra2lab/reference/local_reads.md) | `sylph_env` | [`setup_conda_sylph()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md) |
| [`funprofiler_local()`](https://bjklab.github.io/sra2lab/reference/local_reads.md) | `funprofiler_env` | [`setup_conda_funprofiler()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md) |
| [`rgi_local()`](https://bjklab.github.io/sra2lab/reference/rgi_local.md) | `rgi_env` | [`setup_conda_rgi()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md) |
| [`multiprocess_runs()`](https://bjklab.github.io/sra2lab/reference/multiprocess.md) | `sra_env`, plus the environment of each pathway in `process_path` | as above |
| [`multiprocess_local()`](https://bjklab.github.io/sra2lab/reference/multiprocess.md) | the environment of each pathway in `process_path` | as above |

Creating the environments downloads the tools from the conda-forge and
bioconda channels;
[`setup_conda_funprofiler()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md)
also installs fmh-funprofiler from GitHub with `pip`. The functions stop
with an error naming the `setup_conda_*()` call to run if an environment
is missing.

### Reference databases (sylph, funprofiler and RGI)

[`sylph_runs()`](https://bjklab.github.io/sra2lab/reference/sylph_runs.md),
[`funprofiler_runs()`](https://bjklab.github.io/sra2lab/reference/funprofiler_runs.md)
and
[`rgi_runs()`](https://bjklab.github.io/sra2lab/reference/rgi_runs.md)
(and their `*_local()` versions) each need a reference database, which
must be downloaded separately. None is installed by the package. Each
function stops with an error before downloading any reads if its
database isn’t found.

- **[`sylph_runs()`](https://bjklab.github.io/sra2lab/reference/sylph_runs.md):
  a sylph database.** Pre-built databases (GTDB for bacteria and
  archaea, and others) are listed at
  <https://sylph-docs.github.io/pre%E2%80%90built-databases/>. The
  default, `database = "../gtdb-r232-c200-dbv2.syl2db"`, expects the
  GTDB r232 two-stage database in the directory above your working
  directory. This file is several gigabytes; check that the download
  finished before using it, as sylph rejects an incomplete `.syl2db`
  file.

  Other useful GTDB files are on the GTDB downloads page,
  <https://gtdb.ecogenomic.org/downloads>. These include the bacterial
  and archaeal metadata tables, which give each genome’s GTDB taxonomy,
  quality and other details, and the bacterial and archaeal tree files.
  The metadata can be joined to sylph profiles by genome accession to
  add taxonomy: the accession is part of the `Genome_file` column
  (e.g. `GCA_000437855.1`), and appears in the metadata’s `accession`
  column with an `RS_` or `GB_` prefix (e.g. `GB_GCA_000437855.1`). The
  trees can be used for phylogenetic analyses of the profiles. Use the
  files from the same GTDB release as your sylph database (r232 for the
  default).

- **[`funprofiler_runs()`](https://bjklab.github.io/sra2lab/reference/funprofiler_runs.md):
  a KEGG Orthology (KO) sketch.** Pre-built KO sketches are on Zenodo,
  at <https://zenodo.org/records/10981414> (version 2 of the record,
  April 2024). The default,
  `database = "../KOs_sketched_scaled_1000.sig.zip"` (about 100 MB),
  expects `KOs_sketched_scaled_1000.sig.zip` in the directory above your
  working directory; it has protein k = 7, 11 and 15 at scaled = 1000.
  The record also has `KOs_sketched_scaled_500.sig.zip`, and one file
  per protein k (7, 11 or 15) at each of scaled = 10, 50, 100, 150, 200,
  250 and 500, named `KO_AA_sketch_scaled_<scaled>_k<k>.sig.zip` (from
  about 70 MB to 4 GB), so you can download only the k you need.
  [`funprofiler_runs()`](https://bjklab.github.io/sra2lab/reference/funprofiler_runs.md)
  checks that the database has each requested `k` and that `scaled` is
  not smaller than the database’s.

  Version 1 of the record, <https://zenodo.org/records/10045253>
  (October 2023), has only `KOs_sketched_scaled_1000.sig.zip`,
  `KOs_sketched_scaled_500.sig.zip` and three sourmash search-tree files
  (`KOs_sbt_scaled_1000_k_<k>.sbt.zip`). Its
  `KOs_sketched_scaled_1000.sig.zip` is the same file as version 2’s
  (identical size and checksum), so either download gives the same
  results.

- **[`rgi_runs()`](https://bjklab.github.io/sra2lab/reference/rgi_runs.md):
  CARD reference data, loaded with RGI.** RGI needs CARD’s data
  annotated and loaded into a `localDB` directory. The default,
  `card_db = "../localDB"`, expects it in the directory above your
  working directory; see [step
  8](#id_8-find-antibiotic-resistance-genes-with-rgi) for how to make
  it.
  [`rgi_runs()`](https://bjklab.github.io/sra2lab/reference/rgi_runs.md)
  checks that it holds the data the chosen options need.

To download all three at once, run this from R once per computer, with
an analysis directory as the working directory, so that the databases
land in the directory above it where the functions look by default. It
needs `wget` and `tar`, and `rgi_env` from
[`setup_conda_rgi()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md):

``` r

# sylph: GTDB r232 two-stage database (about 20 GB)
system("wget -P ../ http://faust.compbio.cs.cmu.edu/sylph-stuff/gtdb-r232-c200-dbv2.syl2db", intern = TRUE)

# funprofiler: KO sketch, protein k = 7, 11 and 15 at scaled = 1000
system("wget -P ../ https://zenodo.org/records/10981414/files/KOs_sketched_scaled_1000.sig.zip", intern = TRUE)

# RGI: download the latest CARD data, annotate it and load it into ../localDB
system("cd ../ && \
        wget -O data https://card.mcmaster.ca/latest/data && \
        tar -xvf data ./card.json && \
        conda run -n rgi_env rgi card_annotation -i card.json && \
        conda run -n rgi_env rgi load -i card.json --local \\
          --card_annotation card_database_v4.0.2.fasta \\
          --card_annotation_all_models card_database_v4.0.2_all.fasta && \
        conda run -n rgi_env rgi database --version --local", intern = TRUE)
#> ... "4.0.2"   <- the CARD version: record it with your methods

# check that CARD loaded: both should be TRUE
file.exists("../localDB/card_reference.fasta",
            "../localDB/card_reference_all.fasta")
#> [1] TRUE TRUE
```

`rgi card_annotation` names its files after the CARD version, here
4.0.2. If CARD has released a newer version, `rgi load` will fail to
find those names: check the names of the `card_database_v*.fasta` files
written to the directory above, and change them in the `rgi load` line
to match.

To use a database somewhere else, or a different one, pass its path as
`database` (or `card_db` for RGI).

### Network access and disk space

- [`get_bioproject_runs()`](https://bjklab.github.io/sra2lab/reference/get_bioproject_runs.md)
  queries NCBI with EDirect, and
  [`smash_runs()`](https://bjklab.github.io/sra2lab/reference/smash_runs.md),
  [`sylph_runs()`](https://bjklab.github.io/sra2lab/reference/sylph_runs.md)
  and
  [`funprofiler_runs()`](https://bjklab.github.io/sra2lab/reference/funprofiler_runs.md)
  download each run from the SRA with `prefetch` and extract its reads
  with `fasterq-dump`, so all of them need internet access. The
  `*_local()` functions work offline. See [Notes](#notes) for NCBI API
  keys.
- Only one run’s reads are stored at a time, as `working_data.fastq.gz`
  in the working directory, but while they are extracted there must be
  room for the largest run’s download, its reads, and the temporary
  files `fasterq-dump` writes (several times the size of the download),
  all in a `working_data_sra` folder next to it that is deleted
  afterwards. The signatures and profiles that are kept are small.
- `working_file = "working_data.fastq"` (no `.gz`) skips compressing the
  reads, which is faster if there is disk space for several times as
  much. With `.gz`, the reads are compressed with `pigz` on `threads`
  threads (or `gzip` if pigz isn’t in `sra_env`). On WSL2, work in the
  Linux file system (under `~`), not on a Windows drive under `/mnt/`,
  which is much slower.
- The `*_stream()` functions store no reads at all, but need a steady
  connection for as long as each run is processed; see [Streaming
  instead of downloading](#streaming-instead-of-downloading).

## Example Workflow

This example sketches the smallest runs of a public human gut metagenome
BioProject,
[PRJNA1566796](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1566796) (53
paired-end Illumina runs of about 20–820 MB each). Run it from your
project directory: the environment files go to `methods/`, the sourmash
signatures to `data/smash/`, the sylph profiles to `data/sylph/`, the KO
profiles to `data/funprofiler/` and the antibiotic resistance gene
results to `data/rgi/`.

### 1. Set up the conda environments

``` r

library(sra2lab)

# SRA Toolkit (prefetch, fasterq-dump) + EDirect (esearch, efetch) + pigz, in sra_env
setup_conda_sra(yes = TRUE)

# sourmash, in smash_env
setup_conda_sourmash(yes = TRUE)

# sylph, in sylph_env (only needed for step 6)
setup_conda_sylph(yes = TRUE)

# fmh-funprofiler, in funprofiler_env (only needed for step 7)
setup_conda_funprofiler(yes = TRUE)

# RGI, in rgi_env (only needed for step 8)
setup_conda_rgi(yes = TRUE)
```

`yes = TRUE` lets conda install without asking for confirmation. If an
environment already exists, these calls stop with an error and leave it
untouched; use `overwrite = TRUE` to remove and recreate it.

### 2. Document the environments

``` r

# print each environment's specification and save it for your methods:
# writes methods/sra_env.yml, methods/smash_env.yml, methods/sylph_env.yml,
# methods/funprofiler_env.yml and methods/rgi_env.yml
document_conda_sra(write_yml = TRUE)
document_conda_sourmash(write_yml = TRUE)
document_conda_sylph(write_yml = TRUE)
document_conda_funprofiler(write_yml = TRUE)
document_conda_rgi(write_yml = TRUE)
```

**Why document the environments?** The `document_conda_*()` functions
make the processing reproducible. `setup_conda_*()` installs the newest
versions of the tools available on the day it runs, so the same setup
code run later can give different versions of sourmash, sylph or their
dependencies, and results can change with them. Each YAML file records
the exact conditions an analysis ran under: the conda channels and every
package in the environment, with its exact version and build. Saving
these files with your project (and in version control, alongside your
code and outputs) lets you:

- report the exact tool versions in a methods section;
- recreate the same environment later, or on another computer, with
  `conda env create -f methods/sra_env.yml`;
- check whether an environment has changed since an analysis was run, by
  documenting it again and comparing the files.

Document the environments when you set them up, and again whenever you
update or recreate them (`overwrite = TRUE`), so the saved files always
match the outputs they produced. The exported builds are specific to the
operating system they were made on, so recreating an environment on a
different system (e.g. macOS to Linux) may need some packages adjusted.
Use `dir` to save the files somewhere other than `methods/`.

### 3. Get the run metadata for a BioProject

``` r

runs <- get_bioproject_runs("PRJNA1566796")
runs
#> # A tibble: 53 × 32
#> # ℹ 32 variables: run_accession <chr>, run_alias <chr>, spots <dbl>, ...

# run, experiment, library and sample columns, then one column per BioSample
# attribute given at submission (e.g. collection_date, host, geo_loc_name)
names(runs)

# keep the metadata alongside the signatures
dir.create("data", showWarnings = FALSE)
write.csv(runs, "data/PRJNA1566796_runs.csv", row.names = FALSE)
```

[`get_bioproject_runs()`](https://bjklab.github.io/sra2lab/reference/get_bioproject_runs.md)
runs `esearch -db sra -query <bioproject> | efetch -format xml` inside
`sra_env` and returns one row per SRA run (SRR ID). Which BioSample
attribute columns appear depends on what the submitters provided; for
submissions made with [lv2sra](https://github.com/bjklab/lv2sra) they
include `sample_name`, `sample_title`, `host`, `isolation_source`,
`collection_date`, `geo_loc_name`, `lat_lon` and `host_subject_id`.

### 4. Sketch the runs with sourmash

``` r

# pick the runs to sketch, e.g. shotgun metagenomes, smallest first
wgs <- runs[runs$library_strategy == "WGS", ]
wgs <- wgs[order(wgs$size), ]
to_sketch <- head(wgs, 2)

res <- smash_runs(to_sketch, k = 31, scaled = 1000, method = "abund", seed = 42)
#> [1/2] SRR41944128: downloading (prefetch) ...
#> [1/2] SRR41944128: extracting and compressing reads (fasterq-dump) ...
#> [1/2] SRR41944128: sketching ...
#> [1/2] SRR41944128: wrote data/smash/SRR41944128_k31_scale1000_seed42_abund.sig
#> [2/2] SRR41944112: downloading (prefetch) ...
#> [2/2] SRR41944112: extracting and compressing reads (fasterq-dump) ...
#> [2/2] SRR41944112: sketching ...
#> [2/2] SRR41944112: wrote data/smash/SRR41944112_k31_scale1000_seed42_abund.sig
#> Done: 2 sketched, 0 skipped, 0 failed.

res
#> # A tibble: 2 × 7
#>   run_accession     k scaled method signature                                             status   message
#>   <chr>         <dbl>  <dbl> <chr>  <chr>                                                 <chr>    <chr>
#> 1 SRR41944128      31   1000 abund  data/smash/SRR41944128_k31_scale1000_seed42_abund.sig sketched <NA>
#> 2 SRR41944112      31   1000 abund  data/smash/SRR41944112_k31_scale1000_seed42_abund.sig sketched <NA>
```

For each run in turn,
[`smash_runs()`](https://bjklab.github.io/sra2lab/reference/smash_runs.md)
downloads the run with `prefetch`, extracts its reads with
`fasterq-dump --split-spot` (both mates of a pair in one file) into
`working_data.fastq.gz`, sketches them with
`sourmash sketch dna -p k=31,scaled=1000,abund,seed=42`, and writes
`data/smash/<SRR>_k31_scale1000_seed42_abund.sig`, with the signature
named after the run. The file name records the sketch parameters, so
sketches of the same runs with other settings
(e.g. `method = "noabund"`) can be kept alongside. Only one run’s reads
are on disk at a time, and `working_data.fastq.gz` is deleted at the
end. The download and `fasterq-dump`’s temporary files also need space
while the reads are extracted.

`k`, `scaled` and `method` each accept several values, and every
combination gets its own signature file (and its own row in the result).
For example,

``` r

smash_runs(to_sketch, k = c(21, 31), scaled = c(1000, 100),
           method = c("abund", "noabund"))
```

writes 2 × 2 × 2 = 8 files per run, from
`<SRR>_k21_scale1000_seed42_abund.sig` to
`<SRR>_k31_scale100_seed42_noabund.sig`. The reads are still downloaded
and sketched once per run, and the sketches are then split into their
files. `seed` takes a single value.

### 5. Check the results

``` r

# any runs that failed, and why
res[res$status == "failed", c("run_accession", "message")]

# join the signature paths back onto the metadata (runs sketched now, or
# skipped because their signature already existed)
sketched <- merge(runs, res[!is.na(res$signature), ], by = "run_accession")
```

To sketch the rest of the BioProject, run `smash_runs(wgs)`. Runs whose
signature files already exist are skipped, so an interrupted job can be
restarted with the same call (`overwrite = TRUE` sketches them again).
Only finished files are skipped: an output left half-written by an
interrupted, killed or crashed R session is made again (each function
marks the outputs it is making with a hidden `.<file>.incomplete` file
until they are written). A run that fails to download or sketch is tried
again, up to twice by default; if it still fails, it is reported with a
warning, and the remaining runs still go ahead. See [If a run stalls or
stops](#if-a-run-stalls-or-stops).

`prefetch`, `fasterq-dump` and `sourmash` print a lot of progress
output; `smash_runs(..., quiet = TRUE)` hides it (the default is
`quiet = FALSE`). If a step fails, the end of its output is kept in the
result’s `message` column.

### Streaming instead of downloading

Each `*_runs()` function that downloads reads has a `*_stream()` twin
that never saves them:
[`smash_stream()`](https://bjklab.github.io/sra2lab/reference/smash_stream.md),
[`sylph_stream()`](https://bjklab.github.io/sra2lab/reference/sylph_stream.md),
[`funprofiler_stream()`](https://bjklab.github.io/sra2lab/reference/funprofiler_stream.md)
and
[`rgi_stream()`](https://bjklab.github.io/sra2lab/reference/rgi_stream.md)
stream each run from the SRA with
`fastq-dump -Z --split-spot --skip-technical` straight into the tool.
They take the same arguments as their `*_runs()` twins (apart from
`working_file`), write the same output files, and skip each other’s
outputs.
[`smash_stream()`](https://bjklab.github.io/sra2lab/reference/smash_stream.md)
pipes the reads into `sourmash sketch dna`; the others pass them to the
tool through a named pipe (FIFO), which it reads as if it were a reads
file.

``` r

res <- smash_stream(data.frame(run_accession = "SRR41520878"),
                    k = c(21, 31), quiet = TRUE)
#> [1/1] SRR41520878: streaming and sketching ...
#> [1/1] SRR41520878: wrote data/smash/SRR41520878_k21_scale1000_seed42_abund.sig, data/smash/SRR41520878_k31_scale1000_seed42_abund.sig
#> Done: 2 sketched, 0 skipped, 0 failed.
```

They need no space for reads, which helps when disk space is short, and
their results match the `*_runs()` functions’. For this run (a 378 MB
perirectal swab metagenome from PRJNA1556220),
[`smash_stream()`](https://bjklab.github.io/sra2lab/reference/smash_stream.md)
and
[`smash_runs()`](https://bjklab.github.io/sra2lab/reference/smash_runs.md)
gave the same hashes and abundances at k = 21 and k = 31. Streaming the
same run took about 6 minutes with
[`smash_stream()`](https://bjklab.github.io/sra2lab/reference/smash_stream.md),
8.5 with
[`sylph_stream()`](https://bjklab.github.io/sra2lab/reference/sylph_stream.md),
7 with
[`funprofiler_stream()`](https://bjklab.github.io/sra2lab/reference/funprofiler_stream.md)
and 6.5 with
[`rgi_stream()`](https://bjklab.github.io/sra2lab/reference/rgi_stream.md).
[`sylph_stream()`](https://bjklab.github.io/sra2lab/reference/sylph_stream.md)
and
[`funprofiler_stream()`](https://bjklab.github.io/sra2lab/reference/funprofiler_stream.md)
gave profiles identical to
[`sylph_runs()`](https://bjklab.github.io/sra2lab/reference/sylph_runs.md)’s
and
[`funprofiler_runs()`](https://bjklab.github.io/sra2lab/reference/funprofiler_runs.md)’s.
[`rgi_stream()`](https://bjklab.github.io/sra2lab/reference/rgi_stream.md)
found the same 133 genes as
[`rgi_runs()`](https://bjklab.github.io/sra2lab/reference/rgi_runs.md),
with the same total read count and the same completely mapped reads for
every gene, but 39 genes had 1–3 more reads with flanking sequence. That
is ordinary run-to-run variation in `rgi bwt`, not streaming: mapping
the same file several times gives the same small differences in that
column.

**Streaming needs a steady internet connection.** The reads are
downloaded while the tool runs, so the `*_stream()` functions are more
likely to fail than the `*_runs()` functions if the connection is slow,
drops out or is unreliable, or if NCBI is busy. A run whose stream is
cut off fails, rather than being processed from part of its reads, and a
stream that stalls is stopped after 5 minutes without progress
(`stall_timeout`); either way the run is streamed again, up to twice by
default, before it is recorded as `"failed"`. On an unreliable
connection, use the `*_runs()` functions, which finish each download
before processing it and resume a download that was cut off. See [If a
run stalls or stops](#if-a-run-stalls-or-stops). Also, `fastq-dump` is
single-threaded, so for large runs on a fast connection the `*_runs()`
functions can be quicker, and a stream can only be read once, so with
several `k` and `scaled` combinations
([`funprofiler_stream()`](https://bjklab.github.io/sra2lab/reference/funprofiler_stream.md))
or aligners
([`rgi_stream()`](https://bjklab.github.io/sra2lab/reference/rgi_stream.md)),
each run is streamed once per combination.

### 6. Profile the runs with sylph

[`sylph_runs()`](https://bjklab.github.io/sra2lab/reference/sylph_runs.md)
works the same way as
[`smash_runs()`](https://bjklab.github.io/sra2lab/reference/smash_runs.md),
but profiles each run against a sylph database, such as one of the
[pre-built
databases](https://sylph-docs.github.io/pre%E2%80%90built-databases/)
(see [Reference
databases](#reference-databases-sylph-funprofiler-and-rgi)). By default
it looks for `../gtdb-r232-c200-dbv2.syl2db`, one directory above the
working directory.

``` r

prof <- sylph_runs(to_sketch, database = "../gtdb-r232-c200-dbv2.syl2db",
                   threads = 6)
#> [1/2] SRR41944128: downloading (prefetch) ...
#> [1/2] SRR41944128: extracting and compressing reads (fasterq-dump) ...
#> [1/2] SRR41944128: profiling ...
#> [1/2] SRR41944128: wrote data/sylph/SRR41944128_profiling.tsv
#> [2/2] SRR41944112: downloading (prefetch) ...
#> [2/2] SRR41944112: extracting and compressing reads (fasterq-dump) ...
#> [2/2] SRR41944112: profiling ...
#> [2/2] SRR41944112: wrote data/sylph/SRR41944112_profiling.tsv
#> Done: 2 profiled, 0 skipped, 0 failed.

# one table with every run's profile; Sample_file holds the run accession
profiles <- do.call(rbind, lapply(prof$profile[!is.na(prof$profile)],
                                  read.delim))
```

For each run in turn,
[`sylph_runs()`](https://bjklab.github.io/sra2lab/reference/sylph_runs.md)
downloads the reads into `working_data.fastq.gz` as above, sketches them
with `sylph sketch -r working_data.fastq.gz -S <SRR>`, profiles the
sketch with `sylph profile -d <database>`, and writes
`data/sylph/<SRR>_profiling.tsv`. The reads and the sample sketch are
deleted afterwards. Runs whose profile already exists are skipped
(unless `overwrite = TRUE`), failed runs are reported and the rest still
go ahead, and `quiet = TRUE` hides the tools’ output, just as for
[`smash_runs()`](https://bjklab.github.io/sra2lab/reference/smash_runs.md).

### 7. Profile KEGG Orthologs with fmh-funprofiler

[`funprofiler_runs()`](https://bjklab.github.io/sra2lab/reference/funprofiler_runs.md)
works the same way again, but gives each run a functional profile: the
KEGG Orthology groups (KOs) found in its reads, with their relative
abundances. It needs a KO reference sketch, such as
`KOs_sketched_scaled_1000.sig.zip` from
[Zenodo](https://zenodo.org/records/10981414) (see [Reference
databases](#reference-databases-sylph-funprofiler-and-rgi)); by default
it looks for `../KOs_sketched_scaled_1000.sig.zip`.

``` r

ko <- funprofiler_runs(to_sketch, database = "../KOs_sketched_scaled_1000.sig.zip",
                       k = 11, scaled = 1000)
#> [1/2] SRR41944128: downloading (prefetch) ...
#> [1/2] SRR41944128: extracting and compressing reads (fasterq-dump) ...
#> [1/2] SRR41944128: profiling (k=11, scaled=1000) ...
#> [1/2] SRR41944128: wrote data/funprofiler/SRR41944128_k11_scale1000_ko_profiles.csv
#> ...
#> Done: 2 profiled, 0 skipped, 0 failed.

# one table with every run's KO profile
kos <- do.call(rbind, lapply(seq_len(nrow(ko)), function(i) {
  p <- read.csv(ko$profile[i])
  if (nrow(p)) cbind(run_accession = ko$run_accession[i], p)
}))
```

For each run,
[`funprofiler_runs()`](https://bjklab.github.io/sra2lab/reference/funprofiler_runs.md)
downloads the reads into `working_data.fastq.gz` as above and runs
`funcprofiler working_data.fastq.gz <database> <k> <scaled> <output>`,
which translates and sketches the reads with sourmash and compares them
with the KO sketches. Each profile, a CSV file with columns `ko_id` and
`abundance`, is written to
`data/funprofiler/<SRR>_k<k>_scale<scaled>_ko_profiles.csv`. `k` is the
protein k-mer size (7, 11 or 15 for the pre-built sketches), and several
values of `k` or `scaled` give one profile per combination.
`threshold_bp` (default 1000) sets the minimum overlap for a KO to be
reported. The intermediate sketch and `sourmash prefetch` files are
deleted after each run. Before downloading anything,
[`funprofiler_runs()`](https://bjklab.github.io/sra2lab/reference/funprofiler_runs.md)
checks that the database has protein sketches for each `k` and that no
`scaled` is smaller than the database’s, and stops with an error if not
(`funcprofiler` itself would just write empty or mis-scaled profiles).

### 8. Find antibiotic resistance genes with RGI

[`rgi_runs()`](https://bjklab.github.io/sra2lab/reference/rgi_runs.md)
works the same way again, but finds the antibiotic resistance genes in
each run, by mapping its reads to the [Comprehensive Antibiotic
Resistance Database (CARD)](https://card.mcmaster.ca/) with
[RGI](https://github.com/arpcard/rgi)’s read-mapping command, `rgi bwt`.

It needs CARD’s data, annotated and loaded with RGI. RGI looks for its
data in a `localDB` directory, so load it once, in the directory above
your analysis directories (next to the sylph and KO databases):

``` sh
cd ..                                  # the directory above the analysis
wget https://card.mcmaster.ca/latest/data
tar -xvf data ./card.json
conda run -n rgi_env rgi card_annotation -i card.json
conda run -n rgi_env rgi load -i card.json --local \
  --card_annotation card_database_v4.0.2.fasta \
  --card_annotation_all_models card_database_v4.0.2_all.fasta
```

(`rgi card_annotation` names its files after the CARD version, here
4.0.2.) To do the same from R instead, see [Reference
databases](#reference-databases-sylph-funprofiler-and-rgi). Then, from
the analysis directory:

``` r

res <- rgi_runs(to_sketch)              # card_db = "../localDB"
#> [1/2] SRR41944128: downloading (prefetch) ...
#> [1/2] SRR41944128: extracting and compressing reads (fasterq-dump) ...
#> [1/2] SRR41944128: mapping reads to CARD (kma) ...
#> [1/2] SRR41944128: wrote data/rgi/SRR41944128_kma.gene_mapping_data.txt
#> ...

genes <- read.delim(res$gene_mapping[1], check.names = FALSE)
```

For each run,
[`rgi_runs()`](https://bjklab.github.io/sra2lab/reference/rgi_runs.md)
writes `rgi bwt`’s results to `data/rgi/`, named
`<SRR>_<aligner>[_wildcard][_other_models].<output>`. The main result is
`gene_mapping_data.txt` (reads mapped to each resistance gene),
alongside allele-level results and mapping statistics. The options are
those of `rgi bwt`: `aligner` (`"kma"`, RGI’s recommendation, or
`"bowtie2"` or `"bwa"`), `include_wildcard` (also map to CARD’s
Resistomes & Variants data, which must be loaded too) and
`include_other_models` (also map to CARD’s variant, rRNA, knockout and
overexpression models). The read alignments (BAM) are deleted unless
`keep_bam = TRUE`; RGI suggests them for normalized abundance, since
`rgi bwt` reports raw read counts.

RGI’s Perfect/Strict/Loose criteria, the nudge of Loose hits to Strict,
and the sequence quality setting (the options of [RGI’s web
portal](https://card.mcmaster.ca/analyze/rgi)) belong to `rgi main`,
which analyses assembled contigs or proteins rather than reads, so they
don’t apply here.

## Local reads

[`smash_local()`](https://bjklab.github.io/sra2lab/reference/local_reads.md),
[`sylph_local()`](https://bjklab.github.io/sra2lab/reference/local_reads.md),
[`funprofiler_local()`](https://bjklab.github.io/sra2lab/reference/local_reads.md)
and
[`rgi_local()`](https://bjklab.github.io/sra2lab/reference/rgi_local.md)
work like their `*_runs()` counterparts, but on reads already on disk.
They take a table with a `specimen_id` column and the directory holding
the FASTQ files, find each specimen’s R1 and R2 files, and write the
same outputs with the specimen ID in place of the SRR ID:

``` r

specimens <- tibble::tibble(specimen_id = c("S-240926-01587", "S-240926-01588"))

# data/smash/S-240926-01587_k31_scale1000_seed42_abund.sig, ...
sigs <- smash_local(specimens, local_files = "fastq")
#> Specimen matches with fastq:
#>   specimens with files found: 2 of 2 (100.0%)
#>   file stems matching a specimen: 2 of 2 (100.0%)
#> [1/2] S-240926-01587: reading S-240926-01587_S294_R1_001.fastq.gz + S-240926-01587_S294_R2_001.fastq.gz
#> [1/2] S-240926-01587: sketching ...
#> ...

# data/sylph/S-240926-01587_profiling.tsv, ...
prof <- sylph_local(specimens, local_files = "fastq")

# data/funprofiler/S-240926-01587_k11_scale1000_ko_profiles.csv, ...
ko <- funprofiler_local(specimens, local_files = "fastq")

# data/rgi/S-240926-01587_kma.gene_mapping_data.txt, ...
res <- rgi_local(specimens, local_files = "fastq")
```

Read files are matched to specimens as in
[lv2sra](https://github.com/bjklab/lv2sra). They are recognized by their
`_R1`/`_R2` read labels (or others, see [Other read
labels](#other-read-labels); optionally followed by `_001`, then
`.fastq` or `.fq`, optionally gzipped), and a file belongs to a specimen
when the text before the read label is the specimen ID, alone or
followed by `_` and anything else. So
`S-240926-01587_S294_R1_001.fastq.gz` belongs to `S-240926-01587`, but
`S-10_R1.fastq.gz` does not belong to `S-1`. Matching is case-sensitive,
and `-` and `_` are not interchangeable.

Downstream,
[`smash_local()`](https://bjklab.github.io/sra2lab/reference/local_reads.md)
sketches R1 and R2 together into one signature named after the specimen;
[`sylph_local()`](https://bjklab.github.io/sra2lab/reference/local_reads.md)
sketches them as a read pair (`sylph sketch -1 R1 -2 R2`);
[`funprofiler_local()`](https://bjklab.github.io/sra2lab/reference/local_reads.md)
joins them into `working_data.fastq.gz` (deleted afterwards) because
`funcprofiler` takes one reads file; and
[`rgi_local()`](https://bjklab.github.io/sra2lab/reference/rgi_local.md)
gives them to `rgi bwt` as a read pair (`-1 R1 -2 R2`). Specimens
without both read files are reported and recorded as `"failed"`; the
rest still go ahead. The local read files are never changed.

### Other read labels

If your files mark R1 and R2 some other way, set `read_labels` to the
two labels, R1 first. The default is `c("_R1", "_R2")`. It works in all
of the `*_local()` functions, including
[`multiprocess_local()`](https://bjklab.github.io/sra2lab/reference/multiprocess.md):

``` r

# S-240926-01587_1.fastq.gz and S-240926-01587_2.fastq.gz
sigs <- smash_local(specimens, local_files = "fastq",
                    read_labels = c("_1", "_2"))
```

Labels are matched exactly, at the end of the file name (before any
`_001` and the `.fastq` or `.fq` ending). Include the separator, as in
`c(".R1", ".R2")`. One pair of labels applies to every specimen in the
call.

### One reads file per specimen

If each specimen’s R1 and R2 are already combined in one file, such as
`S-240926-01587.fastq.gz`, set `layout`. It works in all of the
`*_local()` functions, including
[`multiprocess_local()`](https://bjklab.github.io/sra2lab/reference/multiprocess.md):

``` r

# R1 and R2 alternate in the file
sigs <- smash_local(specimens, local_files = "fastq", layout = "interleaved")

# merged (e.g. with FLASH or BBMerge), concatenated or single-end reads
sigs <- smash_local(specimens, local_files = "fastq", layout = "single")
```

Files are matched to specimens in the same way, and files with either of
the `read_labels` are ignored. The choice between the two matters for
RGI, which always gives a single file to KMA as interleaved pairs: with
`layout = "single"`,
[`rgi_local()`](https://bjklab.github.io/sra2lab/reference/rgi_local.md)
warns that this can change a few genes’ results (see
[`?rgi_local`](https://bjklab.github.io/sra2lab/reference/rgi_local.md)).

## Several pathways at once

[`multiprocess_runs()`](https://bjklab.github.io/sra2lab/reference/multiprocess.md)
and
[`multiprocess_local()`](https://bjklab.github.io/sra2lab/reference/multiprocess.md)
run any combination of the sourmash, sylph, funprofiler and RGI pathways
on each sample, so each SRA run is downloaded (or each local read pair
found) only once:

``` r

# sourmash signatures and sylph profiles from one download per run
res <- multiprocess_runs(to_sketch, process_path = c("smash", "sylph"))
#> [1/2] SRR41944128: downloading (prefetch) ...
#> [1/2] SRR41944128: extracting and compressing reads (fasterq-dump) ...
#> [1/2] SRR41944128: sketching ...
#> [1/2] SRR41944128: profiling ...
#> [1/2] SRR41944128: wrote data/smash/SRR41944128_k31_scale1000_seed42_abund.sig, data/sylph/SRR41944128_profiling.tsv
#> ...
#> Done: 2 sketched, 2 profiled, 0 skipped, 0 failed.

# the default three, for local read pairs
res <- multiprocess_local(specimens, local_files = "fastq",
                          process_path = c("smash", "sylph", "funprofiler"))

# all four, including antibiotic resistance genes with RGI
res <- multiprocess_runs(
  to_sketch, process_path = c("smash", "sylph", "funprofiler", "rgi")
)
```

The pathways run in the order given in `process_path`, and write exactly
the same files as
[`smash_runs()`](https://bjklab.github.io/sra2lab/reference/smash_runs.md),
[`sylph_runs()`](https://bjklab.github.io/sra2lab/reference/sylph_runs.md),
[`funprofiler_runs()`](https://bjklab.github.io/sra2lab/reference/funprofiler_runs.md)
and
[`rgi_runs()`](https://bjklab.github.io/sra2lab/reference/rgi_runs.md)
(or the `*_local()` functions), so outputs made one way are skipped the
other. The default `process_path` is the first three; add `"rgi"` to map
reads to CARD as well (which needs CARD’s data loaded, see [step
8](#id_8-find-antibiotic-resistance-genes-with-rgi)). Arguments that
differ between tools carry the pathway’s name: `smash_k`,
`smash_scaled`, `smash_method` and `seed` for sourmash; `sylph_database`
for sylph; `funprofiler_database`, `funprofiler_k`, `funprofiler_scaled`
and `threshold_bp` for funprofiler; `rgi_card_db`, `rgi_aligner`,
`rgi_include_wildcard`, `rgi_include_other_models` and `rgi_keep_bam`
for RGI; and `smash_outdir`, `sylph_outdir`, `funprofiler_outdir` and
`rgi_outdir`. The result has one row per sample and output file, with a
`process` column naming the pathway. If one pathway fails for a sample,
the others still run; if the download fails, all of that sample’s
outputs fail.

## If a run stalls or stops

Downloading from the SRA depends on the network and on NCBI, so some
runs will fail now and then. The `*_runs()`, `*_stream()` and
[`multiprocess_runs()`](https://bjklab.github.io/sra2lab/reference/multiprocess.md)
functions deal with most failures without help:

- **Failed runs are tried again.** A run that fails is retried up to
  `retries` times (2 by default), after a wait of `retry_wait` seconds
  (30 by default) that doubles each time, so 30 seconds and then 1
  minute. A retry redoes only what failed: if a run’s reads were
  downloaded but a tool failed, the same reads are used again. You will
  see a message such as:

      [4/53] SRR41944120: prefetch failed (exit status 3); retrying in 30 seconds (retry 1 of 2) ...

  Use `retries = 0` to record failures straight away, or a larger
  `retries` and `retry_wait` on a poor connection.

- **Downloads resume.** If a `*_runs()` or
  [`multiprocess_runs()`](https://bjklab.github.io/sra2lab/reference/multiprocess.md)
  download is cut off, the part already downloaded is kept (in the
  `working_data_sra` folder next to the working file), and the next
  attempt at that run carries on from where it stopped, instead of
  starting again.

- **Stalled streams are stopped.** A connection can stall without
  dropping, leaving a `*_stream()` function waiting forever. If neither
  `fastq-dump` nor the tool does any work for `stall_timeout` seconds
  (300, i.e. 5 minutes, by default), the stream is stopped and the run
  fails with a message saying it stalled, and is then retried. A tool
  that is busy, even for a long time, is not stopped. Use
  `stall_timeout = Inf` to turn this off.

If runs still fail, or the whole call stops:

1.  **Run the same call again.** Finished outputs are skipped, so only
    the failed runs are tried again, and outputs left half-made by an
    interrupted call are made again. A download the previous call left
    unfinished is resumed. To keep trying until every run succeeds:

    ``` r

    for (attempt in 1:5) {
      res <- sylph_runs(to_sketch)
      if (!any(res$status == "failed")) break
      Sys.sleep(300)    # wait 5 minutes before the next round
    }
    res[res$status == "failed", c("run_accession", "message")]
    ```

2.  **On an unreliable connection, use `*_runs()` rather than
    `*_stream()`.** A download that is cut off resumes; a stream that is
    cut off starts again from the beginning.

3.  **Check for running out of memory.** If R stops without an error, or
    your editor reports that the R session crashed or restarted, the
    computer probably ran out of memory. sylph needs about 4 GB with the
    GTDB r232 database, on top of R and your editor. On Linux or WSL2,
    run `sudo dmesg | grep -i -E "killed process|out of memory"`
    straight afterwards to check. WSL2 can only use half of the
    computer’s memory by default; see [Memory, disk space and long
    jobs](https://bjklab.github.io/sra2lab/articles/windows-wsl.html#memory-disk-space-and-long-jobs)
    to allow more.

4.  **Keep long jobs running.** Jobs stop if the computer sleeps, and a
    job run from an editor’s console stops if the editor loses its
    connection (for example to WSL2). Set the computer not to sleep, and
    run long jobs as a script from a terminal, inside `tmux`
    (`sudo apt install tmux` on Ubuntu or WSL2) so that the job carries
    on if the terminal is closed:

    ``` bash
    tmux new -s sra2lab          # reattach later with: tmux attach -t sra2lab
    Rscript my_script.R
    ```

5.  **On WSL2 with a VPN**, connections can stall instead of failing. If
    streams or downloads stall only while the VPN is on, setting
    `networkingMode=mirrored` in the `[wsl2]` section of `.wslconfig`
    (Windows 11), then running `wsl --shutdown`, often helps.

## Notes

- `sra_env` environments created before EDirect was added can be rebuilt
  with `setup_conda_sra(overwrite = TRUE)`.
- NCBI limits requests without an API key to 3 per second. EDirect uses
  the key in the `NCBI_API_KEY` environment variable when it is set, and
  sends the address in `EMAIL` (otherwise `<username>@<hostname>`) with
  each request. Both can be set in `~/.Renviron`.
- EDirect may print `curl ... unexpected eof` messages when NCBI drops a
  connection; it retries on its own, so these can usually be ignored.

## Citing the tools

If you use *sra2lab* to sketch or profile reads, please cite the tools
it runs:

- **sourmash**
  ([`smash_runs()`](https://bjklab.github.io/sra2lab/reference/smash_runs.md)
  and
  [`smash_local()`](https://bjklab.github.io/sra2lab/reference/local_reads.md);
  fmh-funprofiler also uses sourmash to sketch and compare reads):
  - Pierce NT, Irber L, Reiter T, Brooks P, Brown CT. Large-scale
    sequence comparisons with sourmash. *F1000Research*. 2019;8:1006.
    <https://doi.org/10.12688/f1000research.19675.1>
  - Irber L, Pierce-Ward NT, Abuelanin M, et al. sourmash v4: A
    multitool to quickly search, compare, and analyze genomic and
    metagenomic data sets. *Journal of Open Source Software*.
    2024;9(98):6830. <https://doi.org/10.21105/joss.06830>
- **sylph**
  ([`sylph_runs()`](https://bjklab.github.io/sra2lab/reference/sylph_runs.md),
  [`sylph_local()`](https://bjklab.github.io/sra2lab/reference/local_reads.md)):
  - Shaw J, Yu YW. Rapid species-level metagenome profiling and
    containment estimation with sylph. *Nature Biotechnology*.
    2025;43(8):1348–1359. <https://doi.org/10.1038/s41587-024-02412-y>
- **fmh-funprofiler**
  ([`funprofiler_runs()`](https://bjklab.github.io/sra2lab/reference/funprofiler_runs.md),
  [`funprofiler_local()`](https://bjklab.github.io/sra2lab/reference/local_reads.md)):
  - Hera MR, Liu S, Wei W, Rodriguez JS, Ma C, Koslicki D. Metagenomic
    functional profiling: to sketch or not to sketch? *Bioinformatics*.
    2024;40(Suppl 2):ii165–ii173.
    <https://doi.org/10.1093/bioinformatics/btae397>
- **RGI and CARD**
  ([`rgi_runs()`](https://bjklab.github.io/sra2lab/reference/rgi_runs.md),
  [`rgi_local()`](https://bjklab.github.io/sra2lab/reference/rgi_local.md)):
  - Alcock BP, Huynh W, Chalil R, et al. CARD 2023: expanded curation,
    support for machine learning, and resistome prediction at the
    Comprehensive Antibiotic Resistance Database. *Nucleic Acids
    Research*. 2023;51(D1):D690–D699.
    <https://doi.org/10.1093/nar/gkac920>

[`multiprocess_runs()`](https://bjklab.github.io/sra2lab/reference/multiprocess.md)
and
[`multiprocess_local()`](https://bjklab.github.io/sra2lab/reference/multiprocess.md)
use the tools above that are named in `process_path`.
