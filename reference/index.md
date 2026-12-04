# Package index

## Set up conda

Create the conda environments that run each tool, and find the conda
executable.

- [`setup_conda_sra()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md)
  [`setup_conda_sylph()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md)
  [`setup_conda_sourmash()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md)
  [`setup_conda_funprofiler()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md)
  [`setup_conda_rgi()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md)
  : Set up conda environments for SRA download and profiling tools
- [`conda_bin()`](https://bjklab.github.io/sra2lab/reference/conda_bin.md)
  : Locate the conda executable

## Document conda environments

Save each environment’s exact package versions, for methods sections and
reproducible workflows.

- [`document_conda_sra()`](https://bjklab.github.io/sra2lab/reference/document_conda.md)
  [`document_conda_sylph()`](https://bjklab.github.io/sra2lab/reference/document_conda.md)
  [`document_conda_sourmash()`](https://bjklab.github.io/sra2lab/reference/document_conda.md)
  [`document_conda_funprofiler()`](https://bjklab.github.io/sra2lab/reference/document_conda.md)
  [`document_conda_rgi()`](https://bjklab.github.io/sra2lab/reference/document_conda.md)
  : Document conda environments

## Find SRA runs

List the SRA runs in a BioProject, with their BioSample metadata.

- [`get_bioproject_runs()`](https://bjklab.github.io/sra2lab/reference/get_bioproject_runs.md)
  : Get SRA run metadata for a BioProject

## Process SRA runs

Download each SRA run in turn and sketch it with sourmash, profile its
taxa with sylph, or profile its KEGG Orthology groups with
fmh-funprofiler.

- [`smash_runs()`](https://bjklab.github.io/sra2lab/reference/smash_runs.md)
  : Sketch SRA runs with sourmash, one run at a time
- [`sylph_runs()`](https://bjklab.github.io/sra2lab/reference/sylph_runs.md)
  : Profile SRA runs with sylph, one run at a time
- [`funprofiler_runs()`](https://bjklab.github.io/sra2lab/reference/funprofiler_runs.md)
  : Functionally profile SRA runs with fmh-funprofiler, one run at a
  time

## Stream SRA runs

Sketch, profile or find resistance genes in SRA runs without saving any
reads, by streaming each run straight into the tool. These need a steady
internet connection.

- [`smash_stream()`](https://bjklab.github.io/sra2lab/reference/smash_stream.md)
  : Sketch SRA runs with sourmash, streaming the reads
- [`sylph_stream()`](https://bjklab.github.io/sra2lab/reference/sylph_stream.md)
  : Profile SRA runs with sylph, streaming the reads
- [`funprofiler_stream()`](https://bjklab.github.io/sra2lab/reference/funprofiler_stream.md)
  : Profile the KEGG Orthology groups of SRA runs, streaming the reads
- [`rgi_stream()`](https://bjklab.github.io/sra2lab/reference/rgi_stream.md)
  : Find antibiotic resistance genes in SRA runs with RGI, streaming the
  reads

## Process local reads

Do the same for paired-end reads already on disk, found by specimen ID.
For antibiotic resistance genes in local reads, see
[`rgi_local()`](https://bjklab.github.io/sra2lab/reference/rgi_reads.md),
documented with
[`rgi_runs()`](https://bjklab.github.io/sra2lab/reference/rgi_reads.md).

- [`smash_local()`](https://bjklab.github.io/sra2lab/reference/local_reads.md)
  [`sylph_local()`](https://bjklab.github.io/sra2lab/reference/local_reads.md)
  [`funprofiler_local()`](https://bjklab.github.io/sra2lab/reference/local_reads.md)
  : Sketch, profile or functionally profile local paired-end reads
- [`rgi_runs()`](https://bjklab.github.io/sra2lab/reference/rgi_reads.md)
  [`rgi_local()`](https://bjklab.github.io/sra2lab/reference/rgi_reads.md)
  : Find antibiotic resistance genes in SRA runs or local reads with RGI

## Find antibiotic resistance genes

Map SRA runs or local reads to the Comprehensive Antibiotic Resistance
Database (CARD) with RGI.

- [`rgi_runs()`](https://bjklab.github.io/sra2lab/reference/rgi_reads.md)
  [`rgi_local()`](https://bjklab.github.io/sra2lab/reference/rgi_reads.md)
  : Find antibiotic resistance genes in SRA runs or local reads with RGI

## Run several pathways at once

Run any combination of the sourmash, sylph, funprofiler and RGI pathways
on each run or read pair, from a single download.

- [`multiprocess_runs()`](https://bjklab.github.io/sra2lab/reference/multiprocess.md)
  [`multiprocess_local()`](https://bjklab.github.io/sra2lab/reference/multiprocess.md)
  : Run several processing pathways on each SRA run or local read pair
