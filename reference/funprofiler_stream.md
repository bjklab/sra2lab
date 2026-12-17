# Profile the KEGG Orthology groups of SRA runs, streaming the reads

\`funprofiler_stream()\` is \[funprofiler_runs()\] without the download:
instead of saving each run's reads to a file, it streams them from NCBI
with \`fastq-dump -Z –split-spot –skip-technical\` (in \`sra_env\`)
straight into \`funcprofiler\` (in \`funprofiler_env\`), so no reads are
ever written to disk. It takes the same arguments as
\[funprofiler_runs()\] (apart from \`working_file\` and \`threads\`),
checks the KO database in the same way, writes the same profile files
(\`\<outdir\>/\<run_accession\>\_k\<k\>\_scale\<scaled\>\_ko_profiles.csv\`),
and returns the same result, and each skips profiles the other has made.

## Usage

``` r
funprofiler_stream(
  runs,
  database = "../KOs_sketched_scaled_1000.sig.zip",
  k = 11,
  scaled = 1000,
  threshold_bp = 1000,
  outdir = file.path("data", "funprofiler"),
  quiet = FALSE,
  overwrite = FALSE,
  retries = 2,
  retry_wait = 30,
  stall_timeout = 300,
  sra_env = "sra_env",
  funprofiler_env = "funprofiler_env"
)
```

## Arguments

- runs:

  A data frame with a \`run_accession\` column (SRR, ERR or DRR
  accessions), such as the output of \[get_bioproject_runs()\].

- database:

  Path to a KO reference sketch (\`.sig.zip\` or \`.sbt.zip\`) for
  \`funcprofiler\`. Defaults to
  \`"../KOs_sketched_scaled_1000.sig.zip"\`.

- k:

  Protein k-mer size(s): 7, 11 and/or 15, each of which must be in
  \`database\`. Defaults to 11.

- scaled:

  Scaled value(s) for the FracMinHash sketch, each at least the scaled
  value of \`database\`. Defaults to 1000.

- threshold_bp:

  Minimum estimated overlap, in base pairs, for a KO to be reported
  (\`funcprofiler -t\`). Larger values are faster but less sensitive.
  Defaults to 1000, as in \`funcprofiler\`.

- outdir:

  Directory for the profile files. Created if needed.

- quiet:

  If \`TRUE\`, hide the console output of \`fastq-dump\` and
  \`funcprofiler\`. Defaults to \`FALSE\`.

- overwrite:

  If \`TRUE\`, make profiles that already exist again. If \`FALSE\` (the
  default), skip them.

- retries:

  How many more times to try a run that fails before recording it as
  failed (default 2; 0 for no retries). See "Retries and resumed
  downloads".

- retry_wait:

  Seconds to wait before the first retry of a run (default 30); each
  later retry waits twice as long as the one before.

- stall_timeout:

  Seconds without any progress after which a stream is treated as
  stalled and stopped (default 300, i.e. 5 minutes); \`Inf\` never stops
  a stream. See "Internet connection".

- sra_env:

  Conda environment with the SRA Toolkit (see \[setup_conda_sra()\]).

- funprofiler_env:

  Conda environment with fmh-funprofiler (see
  \[setup_conda_funprofiler()\]).

## Value

A tibble with one row per run and combination of \`k\` and \`scaled\`,
invisibly, as returned by \[funprofiler_runs()\].

## Details

The reads reach \`funcprofiler\` through a named pipe (FIFO) in a
temporary directory, which it reads as if it were a reads file. A stream
can only be read once, so with several combinations of \`k\` and
\`scaled\`, each run is streamed once per combination. See
\[smash_stream()\] for when streaming helps.

## Internet connection

The reads are downloaded while the tool runs, so a \`\*\_stream()\`
function needs a steady internet connection for as long as each run is
being processed, and is more likely than the \`\*\_runs()\` functions to
fail if the connection is slow, drops out or is unreliable, or if NCBI
is busy. A run whose stream is cut off fails (\`fastq-dump\`'s exit
status fails the step) rather than being sketched, profiled or mapped
from part of its reads.

A connection can also stall without dropping, leaving \`fastq-dump\`
waiting for data that never comes. To stop such a stream instead of
waiting forever, a watchdog checks every few seconds whether
\`fastq-dump\` or the tool has done any work (used any CPU time); if
neither has for \`stall_timeout\` seconds (5 minutes by default), it
stops them, and the run fails with a message saying the stream stalled.
A tool that is slow, but working, is not stopped.

A run that fails is streamed again up to \`retries\` times (2 by
default), after a wait of \`retry_wait\` seconds (30 by default) that
doubles with each retry. If it still fails, it is reported with a
warning and recorded as \`"failed"\`, and the remaining runs still go
ahead. Run the same call again to retry the failed runs; on an
unreliable connection, the \`\*\_runs()\` functions, which finish each
download before processing it and can resume a download that was cut
off, may be the better choice.

## See also

\[funprofiler_runs()\], which downloads each run with \`fasterq-dump\`
before profiling it, and \[smash_stream()\], \[sylph_stream()\] and
\[rgi_stream()\].

## Examples

``` r
if (FALSE) { # \dontrun{
runs <- get_bioproject_runs("PRJNA123456")
funprofiler_stream(runs, database = "../KOs_sketched_scaled_1000.sig.zip")
} # }
```
