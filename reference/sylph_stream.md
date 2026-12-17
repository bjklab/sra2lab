# Profile SRA runs with sylph, streaming the reads

\`sylph_stream()\` is \[sylph_runs()\] without the download: instead of
saving each run's reads to a file, it streams them from NCBI with
\`fastq-dump -Z –split-spot –skip-technical\` (in \`sra_env\`) straight
into \`sylph sketch\` (in \`sylph_env\`), and then profiles the sketch
with \`sylph profile\`, so no reads are ever written to disk. It takes
the same arguments as \[sylph_runs()\] (apart from \`working_file\`),
writes the same profile files
(\`\<outdir\>/\<run_accession\>\_profiling.tsv\`), and returns the same
result, and each skips profiles the other has made.

## Usage

``` r
sylph_stream(
  runs,
  database = "../gtdb-r232-c200-dbv2.syl2db",
  outdir = file.path("data", "sylph"),
  threads = 6,
  quiet = FALSE,
  overwrite = FALSE,
  retries = 2,
  retry_wait = 30,
  stall_timeout = 300,
  sra_env = "sra_env",
  sylph_env = "sylph_env"
)
```

## Arguments

- runs:

  A data frame with a \`run_accession\` column (SRR, ERR or DRR
  accessions), such as the output of \[get_bioproject_runs()\].

- database:

  Path to a sylph database (\`.syldb\`, or a two-stage \`.syl2db\`),
  passed to \`sylph profile\` with \`-d\`. Defaults to
  \`"../gtdb-r232-c200-dbv2.syl2db"\`. Pre-built databases are listed at
  \<https://sylph-docs.github.io/pre%E2%80%90built-databases/\>.

- outdir:

  Directory for the profile files. Created if needed.

- threads:

  Number of threads for \`sylph\`.

- quiet:

  If \`TRUE\`, hide the console output of \`fastq-dump\` and \`sylph\`.
  Defaults to \`FALSE\`.

- overwrite:

  If \`TRUE\`, profile runs whose profile file already exists again. If
  \`FALSE\` (the default), skip them.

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

- sylph_env:

  Conda environment with sylph (see \[setup_conda_sylph()\]).

## Value

A tibble with one row per run, invisibly, as returned by
\[sylph_runs()\].

## Details

The reads reach sylph through a named pipe (FIFO) in a temporary
directory, which sylph reads as if it were a reads file. See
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

\[sylph_runs()\], which downloads each run with \`fasterq-dump\` before
profiling it, and \[smash_stream()\], \[funprofiler_stream()\] and
\[rgi_stream()\].

## Examples

``` r
if (FALSE) { # \dontrun{
runs <- get_bioproject_runs("PRJNA123456")
sylph_stream(runs, database = "../gtdb-r232-c200-dbv2.syl2db")
} # }
```
