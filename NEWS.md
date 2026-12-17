# sra2lab 0.5.1

## Documentation

* The README and pkgdown site now show the kmerverse logo, as *sra2lab* is
  part of the [kmerverse](https://bjklab.github.io/kmerverse/).

# sra2lab 0.5.0

## More reliable downloads and streams

* A run that fails in `smash_runs()`, `sylph_runs()`, `funprofiler_runs()`,
  `rgi_runs()`, their `*_stream()` twins or `multiprocess_runs()` is now
  tried again before it is recorded as failed, with the new `retries`
  (default 2) and `retry_wait` (default 30 seconds, doubling with each
  retry) arguments. A retry redoes only what failed, reusing a run's reads
  if they were downloaded. Use `retries = 0` for the previous behaviour.

* The `*_runs()` functions and `multiprocess_runs()` now keep a run's
  download if it fails or is interrupted partway, so the next attempt (a
  retry, or the same call run again) resumes it with `prefetch` instead of
  starting again. One run's download is kept at most, in the
  `working_data_sra` folder next to `working_file`.

* The `*_stream()` functions now stop a stream that has stalled, rather
  than waiting forever: if neither `fastq-dump` nor the tool does any work
  (uses any CPU time) for `stall_timeout` seconds (new argument, default
  300), the stream is stopped and the run fails with a message saying so,
  and is then retried. `stall_timeout = Inf` turns this off.

## Documentation

* New README section, "If a run stalls or stops", on retries, resumed
  downloads, stalled streams, running out of memory, and keeping long jobs
  running.

* The installation instructions now use `pak::pak("bjklab/sra2lab")`, which
  handles dependencies more reliably than `devtools::install_github()`. pak
  doesn't build vignettes, so the README and help pages link to them on the
  package website instead.

# sra2lab 0.4.2

* On Windows, `setup_conda_sra()`, `setup_conda_sylph()` and
  `setup_conda_rgi()` now stop with an error that explains why (these tools
  have no Windows version on conda) and links to the new Windows vignette,
  instead of conda's `PackagesNotFoundInChannelsError`.

## Documentation

* New vignette, `vignette("windows-wsl")`, for Windows users: how to set up
  the Windows Subsystem for Linux (WSL), a Linux distribution, R and
  Miniconda, and how to work in WSL from Positron or VS Code. The README now
  says that *sra2lab* needs WSL on Windows.

# sra2lab 0.4.1

* `smash_local()`, `sylph_local()`, `funprofiler_local()`, `rgi_local()` and
  `multiprocess_local()` can now use R1 and R2 files with labels other than
  `_R1` and `_R2`, with the new `read_labels` argument. For example, use
  `read_labels = c("_1", "_2")` for `S-01_1.fastq.gz` and
  `S-01_2.fastq.gz`. The default, `c("_R1", "_R2")`, works as before.
* The warning about specimens without R1 and R2 files now says which labels
  were looked for.

# sra2lab 0.4.0

* `smash_local()`, `sylph_local()`, `funprofiler_local()`, `rgi_local()` and
  `multiprocess_local()` can now process specimens whose reads are already in
  one file, with the new `layout` argument: `"interleaved"` if R1 and R2
  alternate, or `"single"` for merged, concatenated or single-end reads. The
  default, `"paired"`, still uses separate R1 and R2 files.
* `rgi_local()` and `multiprocess_local()` warn when `layout = "single"` is
  used with KMA, because `rgi bwt` always gives KMA a single file as
  interleaved pairs.
* `funprofiler_local()` and `multiprocess_local()` stop with an error if
  `working_file`, which they delete, is one of the local reads files.

# sra2lab 0.3.4

## Documentation

* The README (the pkgdown home page) now covers RGI alongside the other
  tools: `rgi_runs()` is step 8 of the example workflow, `rgi_local()` is in
  "Local reads", RGI is set up and documented in steps 1 and 2, and the
  separate RGI section after "Several pathways at once" is gone.

# sra2lab 0.3.3

## Documentation

* `rgi_runs()` and `rgi_local()` now have their own help pages. In the
  pkgdown reference, `rgi_runs()` is listed under "Process SRA runs" and
  `rgi_local()` under "Process local reads", replacing the separate "Find
  antibiotic resistance genes" section.

# sra2lab 0.3.2

## Documentation

* The `local_reads` help page (`?smash_local`) and the pkgdown reference's
  "Process local reads" section now point to `rgi_local()` and
  `multiprocess_local()`.

# sra2lab 0.3.1

## Documentation

* New vignette, "Processing local reads in parallel"
  (`vignette("parallel-local")`): how to speed up the `*_local()` functions
  by splitting the specimens into groups and running each group in its own
  R session with `furrr::future_map()`, with what each function needs (its
  own `working_file` for `funprofiler_local()` and `multiprocess_local()`,
  and shared-out `threads` and enough memory for `sylph_local()` and
  `rgi_local()`). The package's functions are unchanged.

# sra2lab 0.3.0

## Minor improvements

* The `*_runs()` functions and `multiprocess_runs()` now download each run
  in two steps, each with its own progress message: `prefetch` downloads the
  run ("downloading (prefetch) ..."), and `fasterq-dump` then extracts its
  reads from the local copy ("extracting and compressing reads
  (fasterq-dump) ..."). Previously a single "downloading ..." covered both,
  so a long extraction looked like a stalled download. `prefetch` is run
  with no size limit (`--max-size u`). The downloaded run and
  `fasterq-dump`'s temporary files are kept in a folder next to
  `working_file` (e.g. `working_data_sra`), which is deleted once the reads
  are extracted, rather than in the working directory.
* The reads are now compressed with `pigz -1` on `threads` threads, which
  is much faster than the single-threaded `gzip` used before; if pigz is not
  installed in `sra_env`, `gzip -1` is used. `setup_conda_sra()` now
  installs pigz; add it to an existing `sra_env` with
  `conda install -n sra_env -c conda-forge pigz`.
* A `working_file` that does not end in `.gz` (e.g.
  `working_file = "working_data.fastq"`) now skips compression altogether,
  which is faster still but takes several times the disk space. The default
  is still `"working_data.fastq.gz"`.

## Documentation

* The `*_runs()` help pages, the vignettes and the README describe the two
  download steps, the disk space they need, plain-FASTQ working files, and
  keeping the analysis directory in the Linux file system on WSL2.

# sra2lab 0.2.6

## Minor improvements

* A sample that fails is now also reported as soon as it fails, with a
  `[i/n] <id>: FAILED: <reason>` message, rather than only with a warning,
  which R shows once the whole call has finished; on a long job a failed
  download could look like "downloading ..." followed by nothing. The
  closing "Done:" line now says how to see why outputs failed and how to
  retry them.

## Documentation

* The vignettes explain what `quiet = TRUE` hides, and suggest leaving
  `quiet` at its default (`FALSE`) for a first run or on an unreliable
  connection.
* The documentation of `multiprocess_runs()` and `multiprocess_local()`
  and the multiprocess vignette advise running `parallel = TRUE` with
  `Rscript` from a terminal rather than from an IDE, because Positron does
  not allow R to fork (every sample then fails with "Can't fork the R
  session in Positron") and RStudio advises against forking. The vignette
  shows an example script and how to run it.

# sra2lab 0.2.5

## New features

* `multiprocess_runs()` and `multiprocess_local()` gain `parallel = FALSE`.
  With `parallel = TRUE`, each sample's pathways run at the same time, each
  in a forked R process (`parallel::mcparallel()`), on the same downloaded
  reads. The outputs are the same as with `parallel = FALSE`. A pathway that
  fails, or whose process is killed, is recorded as `"failed"` without
  stopping the others, and an interrupt stops every pathway's tools, keeping
  the outputs of pathways that had already finished. On Windows, which
  cannot fork, `parallel = TRUE` gives a warning and runs the pathways one
  after another.

## Documentation

* The multiprocess vignette has a new section, "Running the pathways in
  parallel", with a real `parallel = TRUE` run on SRR41520878.

# sra2lab 0.2.4

## New features

* `smash_stream()`, `sylph_stream()`, `funprofiler_stream()` and
  `rgi_stream()` work like `smash_runs()`, `sylph_runs()`,
  `funprofiler_runs()` and `rgi_runs()`, but stream each run's reads with
  `fastq-dump -Z --split-spot --skip-technical` straight into the tool, so
  no reads are written to disk. `smash_stream()` pipes them into
  `sourmash sketch dna`; the others pass them through a named pipe (FIFO).
  They take the same arguments (apart from `working_file`), write the same
  output files, and skip outputs made by their `*_runs()` twins, and the
  other way round. A stream that fails or is cut off fails the run, rather
  than leaving an output made from part of its reads. Their documentation
  notes that they need a steady internet connection, and are more likely to
  fail than the `*_runs()` functions on an unreliable one.

# sra2lab 0.2.3

## Bug fixes

* The `*_runs()`, `*_local()` and `multiprocess_*()` functions no longer skip
  outputs left half-written when R is interrupted, killed or crashes. Each
  output is flagged with a hidden marker file (`.<output>.incomplete`) while
  it is being made, and an output whose marker remains is made again. An
  interrupt (Esc or Ctrl-C) now also removes the sample's unfinished outputs
  before stopping, while `multiprocess_*()` keeps the outputs of pathways
  that had already finished.

# sra2lab 0.2.2

## Documentation

* A fourth vignette, `vignette("multiprocess-workflow")`, runs the sylph,
  funprofiler and RGI pathways together with `multiprocess_runs()` on the
  same BioProject PRJNA1556220 runs, downloading each run once. It covers
  the three reference databases (including the essential CARD download),
  the result table, restarting and failures, and then combines and compares
  the taxonomic, functional and resistance gene results.

* The README and pkgdown site list the new vignette.

# sra2lab 0.2.1

## Documentation

* A third vignette, `vignette("rgi-workflow")`, walks through finding
  antibiotic resistance genes in BioProject PRJNA1556220 with `rgi_runs()`:
  downloading and loading the CARD database (an essential step), mapping
  reads, and normalising, filtering and plotting the results, which ship with
  the package. It explains that `rgi_runs()` gives read-level (k-mer-based
  alignment) results only, not the contig-based results of `rgi main`, and
  points to the RGI documentation, CARD's RGI web portal and CZ ID's AMR
  pipeline.

* The README and pkgdown site list the new vignette.

# sra2lab 0.2.0

## New features

* `smash_local()`, `sylph_local()` and `funprofiler_local()` sketch and
  profile paired-end reads already on disk. They take a table of specimen IDs
  and a directory of FASTQ files, find each specimen's R1 and R2 files (as
  lv2sra does), and write the same outputs as the `*_runs()` functions, named
  by specimen ID.

* `multiprocess_runs()` and `multiprocess_local()` run any combination of the
  sourmash, sylph, funprofiler and RGI pathways (`process_path`) on each SRA
  run or read pair, from a single download. Their outputs are the same files
  the single-pathway functions write, so either can skip the other's outputs.

* `setup_conda_rgi()` and `document_conda_rgi()` create and document a conda
  environment (`rgi_env`) for the CARD Resistance Gene Identifier (RGI),
  including the Jellyfish k-mer counter (`kmer-jellyfish`) that RGI needs.

* `rgi_runs()` and `rgi_local()` find antibiotic resistance genes by mapping
  reads to the Comprehensive Antibiotic Resistance Database (CARD) with
  `rgi bwt`, writing to `data/rgi/`. They check before downloading anything
  that the CARD data loaded in `card_db` (default `../localDB`) supports the
  chosen options, and delete the BAM alignments unless `keep_bam = TRUE`.

## Documentation

* Two vignettes walk through complete workflows on BioProject PRJNA1556220:
  `vignette("sylph-workflow")` (taxonomic profiling) and
  `vignette("funprofiler-workflow")` (functional profiling). Their analysis
  steps run on real results shipped with the package.

* A pkgdown website, <https://bjklab.github.io/sra2lab/>, is built and
  published by GitHub Actions.

* The README describes the package's requirements (conda, the environment
  each function needs, reference databases, and network and disk use), links
  to the GTDB downloads and to the sylph, KO and CARD databases, explains why
  to document conda environments for reproducible research, and lists
  citations for the tools.

## Other changes

* All the `*_runs()` and `*_local()` functions now share one per-sample loop,
  which records a result for each output file.

# sra2lab 0.1.0

* First version of the package.

* `setup_conda_sra()`, `setup_conda_sylph()`, `setup_conda_sourmash()` and
  `setup_conda_funprofiler()` create a conda environment for each tool,
  stopping if the environment already exists unless `overwrite = TRUE`.
  `conda_bin()` finds conda, using `~/miniconda3/bin/conda` by default.

* `document_conda_sra()`, `document_conda_sylph()`,
  `document_conda_sourmash()` and `document_conda_funprofiler()` export each
  environment, optionally writing it to a YAML file in `methods/`.

* `get_bioproject_runs()` lists the SRA runs in a BioProject, with their
  experiment, library and BioSample metadata, using EDirect.

* `smash_runs()` downloads each SRA run in turn and sketches it with
  sourmash, with one signature file per combination of `k`, `scaled` and
  `method`.

* `sylph_runs()` downloads each SRA run in turn and profiles it with sylph.

* `funprofiler_runs()` downloads each SRA run in turn and profiles its KEGG
  Orthology groups with fmh-funprofiler, after checking that the KO database
  has the requested `k` and `scaled`.
