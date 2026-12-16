# Sketch, profile or functionally profile local reads

\`smash_local()\`, \`sylph_local()\` and \`funprofiler_local()\` are the
counterparts of \[smash_runs()\], \[sylph_runs()\] and
\[funprofiler_runs()\] for reads already on disk. Instead of a table of
SRA runs, they take a table of specimens and a directory of FASTQ files,
find each specimen's R1 and R2 files there, and then sketch or profile
them exactly as the \`\*\_runs()\` functions do, writing the same
outputs with the specimen ID in place of the run accession. If R1 and R2
are already combined in one file, set \`layout\` (see "One reads file
per specimen"). With separate files:

- \`smash_local()\`:

  \`\<outdir\>/\<specimen_id\>\_k\<k\>\_scale\<scaled\>\_seed\<seed\>\_\<method\>.sig\`
  (default \`outdir\`: \`data/smash\`). R1 and R2 are sketched together
  into one signature named after the specimen.

- \`sylph_local()\`:

  \`\<outdir\>/\<specimen_id\>\_profiling.tsv\` (default \`outdir\`:
  \`data/sylph\`). The reads are sketched as a pair (\`sylph sketch -1
  \<R1\> -2 \<R2\> -S \<specimen_id\>\`), so the profile's
  \`Sample_file\` column holds the specimen ID.

- \`funprofiler_local()\`:

  \`\<outdir\>/\<specimen_id\>\_k\<k\>\_scale\<scaled\>\_ko_profiles.csv\`
  (default \`outdir\`: \`data/funprofiler\`). \`funcprofiler\` takes a
  single reads file, so R1 and R2 are first joined into
  \`working_file\`, which is deleted at the end.

## Usage

``` r
smash_local(
  specimens,
  local_files,
  k = 31,
  scaled = 1000,
  method = "abund",
  seed = 42,
  outdir = file.path("data", "smash"),
  quiet = FALSE,
  overwrite = FALSE,
  smash_env = "smash_env",
  layout = "paired",
  read_labels = c("_R1", "_R2")
)

sylph_local(
  specimens,
  local_files,
  database = "../gtdb-r232-c200-dbv2.syl2db",
  outdir = file.path("data", "sylph"),
  threads = 6,
  quiet = FALSE,
  overwrite = FALSE,
  sylph_env = "sylph_env",
  layout = "paired",
  read_labels = c("_R1", "_R2")
)

funprofiler_local(
  specimens,
  local_files,
  database = "../KOs_sketched_scaled_1000.sig.zip",
  k = 11,
  scaled = 1000,
  threshold_bp = 1000,
  outdir = file.path("data", "funprofiler"),
  working_file = "working_data.fastq.gz",
  quiet = FALSE,
  overwrite = FALSE,
  funprofiler_env = "funprofiler_env",
  layout = "paired",
  read_labels = c("_R1", "_R2")
)
```

## Arguments

- specimens:

  A data frame with a \`specimen_id\` column. The IDs are used in the
  output file names, so they must be unique and must not contain \`/\`
  or \`\\. Other columns are ignored.

- local_files:

  Directory holding the specimens' FASTQ files.

- k:

  For \`smash_local()\`, k-mer size(s), as in \[smash_runs()\]; for
  \`funprofiler_local()\`, protein k-mer size(s), as in
  \[funprofiler_runs()\] (default 11).

- scaled:

  Scaled value(s), as in \[smash_runs()\] or \[funprofiler_runs()\].

- method:

  \`"abund"\` to track k-mer abundance, \`"noabund"\` not to, or
  \`c("abund", "noabund")\` for both. Defaults to \`"abund"\`.

- seed:

  Hash seed for the sketch. Only a single seed is allowed.

- outdir:

  Directory for the output files. Created if needed. Defaults to
  \`data/smash\`, \`data/sylph\` or \`data/funprofiler\`.

- quiet:

  If \`TRUE\`, hide the console output of \`sourmash\`, \`sylph\` or
  \`funcprofiler\`. Defaults to \`FALSE\`.

- overwrite:

  If \`TRUE\`, make outputs that already exist again. If \`FALSE\` (the
  default), skip them.

- smash_env:

  Conda environment with sourmash (see \[setup_conda_sourmash()\]).

- layout:

  How each specimen's reads are stored: \`"paired"\` (the default), in
  separate R1 and R2 files; \`"interleaved"\`, in one file with R1 and
  R2 alternating; or \`"single"\`, in one file of merged, concatenated
  or single-end reads. See "One reads file per specimen".

- read_labels:

  The text that marks R1 and R2 files, in that order, at the end of
  their names (before any \`\_001\` and the \`.fastq\` or \`.fq\`
  ending). Defaults to \`c("\_R1", "\_R2")\`; use \`c("\_1", "\_2")\`
  for files such as \`S-01_1.fastq.gz\` and \`S-01_2.fastq.gz\`. See
  "Other read labels".

- database:

  For \`sylph_local()\`, a sylph database, as in \[sylph_runs()\]; for
  \`funprofiler_local()\`, a KO reference sketch, as in
  \[funprofiler_runs()\].

- threads:

  Number of threads for \`sylph sketch\` and \`sylph profile\`.

- sylph_env:

  Conda environment with sylph (see \[setup_conda_sylph()\]).

- threshold_bp:

  Minimum overlap for a KO to be reported, as in \[funprofiler_runs()\].

- working_file:

  For \`funprofiler_local()\`, the path of the temporary file R1 and R2
  are joined into. If the read files are not gzipped, the \`.gz\` ending
  is dropped.

- funprofiler_env:

  Conda environment with fmh-funprofiler (see
  \[setup_conda_funprofiler()\]).

## Value

A tibble, invisibly, like that of the matching \`\*\_runs()\` function
but with a \`specimen_id\` column in place of \`run_accession\`: one row
per specimen (and per parameter combination for \`smash_local()\` and
\`funprofiler_local()\`), with the output path (\`signature\` or
\`profile\`; \`NA\` if it failed), \`status\` and \`message\`.

## Details

\[rgi_local()\], which maps local reads to CARD with RGI, and
\[multiprocess_local()\], which runs several of these pathways on each
specimen in one pass, find read files in the same way.

Read files are found as in \[lv2sra\](https://github.com/bjklab/lv2sra):
files in \`local_files\` (not its subdirectories) are recognized by
their read label, \`\_R1\` or \`\_R2\`, optionally followed by
\`\_001\`, then \`.fastq\` or \`.fq\`, optionally gzipped (e.g.
\`S-240926-01587_S294_R1_001.fastq.gz\` or \`S-01_R2.fq\`). If your
files use other labels, such as \`\_1\` and \`\_2\`, set \`read_labels\`
(see "Other read labels"). A file belongs to a specimen when the text
before the read label is the specimen ID, alone or followed by \`\_\`
and anything else (\`\_S294\`, \`\_S572_L001\`). The \`\_\` keeps
specimen \`S-1\` from claiming the files of \`S-10\`, and a file goes to
the longest specimen ID it matches. Matching is case-sensitive and
character-exact, so \`-\` and \`\_\` are not interchangeable. A message
reports how many specimens had files found, and how many file stems
matched a specimen. If a specimen matches more than one pair of files,
one pair is used (preferring an exact match) and a warning names the
specimen.

Specimens without both an R1 and an R2 file are reported with a warning
and recorded as \`"failed"\` in the result; the other specimens are
still processed. As with the \`\*\_runs()\` functions, outputs that
already exist are skipped unless \`overwrite = TRUE\` (outputs left
unfinished by an interrupted, killed or crashed R session are made
again), a specimen that fails is reported with a warning, and \`quiet =
TRUE\` hides the tools' console output. The local read files are never
changed or deleted.

## Other read labels

\`read_labels\` gives the text that marks R1 and R2 files, in that
order. The default, \`c("\_R1", "\_R2")\`, is Illumina's. For example:

|  |  |
|----|----|
| \*\*Files\*\* | \*\*\`read_labels\`\*\* |
| \`S-01_R1.fastq.gz\`, \`S-01_R2.fastq.gz\` | \`c("\_R1", "\_R2")\` (default) |
| \`S-01_1.fastq.gz\`, \`S-01_2.fastq.gz\` | \`c("\_1", "\_2")\` |
| \`S-01.R1.fq.gz\`, \`S-01.R2.fq.gz\` | \`c(".R1", ".R2")\` |
| \`S-01_forward.fastq\`, \`S-01_reverse.fastq\` | \`c("\_forward", "\_reverse")\` |

Include the separator (\`\_\` or \`.\`) in each label. Labels are
matched exactly, including case, and are not regular expressions, so
\`.\` means a dot. A label must come at the end of the file name, just
before the \`.fastq\` or \`.fq\` ending or before \`\_001\` and that
ending: for \`S-01_1_trimmed.fastq.gz\`, use \`c("\_1_trimmed",
"\_2_trimmed")\`.

One pair of labels applies to every specimen in the call, and files with
other labels are not used. Labels are never guessed, because a specimen
ID can itself end in \`\_1\` or \`\_2\`.

## One reads file per specimen

By default (\`layout = "paired"\`), each specimen needs separate R1 and
R2 files. Two other layouts take one file per specimen instead:

- \`"interleaved"\`:

  R1 and R2 reads alternate in the file: each pair's R1 is followed by
  its R2.

- \`"single"\`:

  anything else: overlapping pairs merged into longer reads (e.g. with
  FLASH or BBMerge), all the R1 reads followed by all the R2 reads, or
  single-end reads.

The file is matched to its specimen as above, by its name without the
\`.fastq\` or \`.fq\` (and \`.gz\`) ending: \`S-01.fastq.gz\` and
\`S-01_merged.fq\` both belong to \`S-01\`, but \`S-01.merged.fq\` does
not. One layout applies to every specimen in the call. Files with either
of the \`read_labels\` are ignored, so separate and combined files can
share a directory. Do not use these layouts for separate R1 and R2 files
with labels other than \`read_labels\`: only one of the two would be
used. If a specimen matches more than one file, only one is used
(preferring an exact match), with a warning.

The layout is not checked against the file's contents. It matters only
to RGI (see \[rgi_local()\]): sourmash and \`funcprofiler\` do not use
pairing, and sylph sketches either kind of single file as single-end
reads (\`sylph sketch -r\`), as \[sylph_runs()\] does, so its profile
can differ slightly from that of separate R1 and R2 files.
\`funprofiler_local()\` links \`working_file\` to the reads file rather
than copying it.

Output names do not include the layout, so use a different \`outdir\`
(or \`overwrite = TRUE\`) to process the same specimens again with
another one.

## See also

\[smash_runs()\], \[sylph_runs()\] and \[funprofiler_runs()\] for SRA
runs; \[rgi_local()\] to find antibiotic resistance genes in local
reads; \[multiprocess_local()\] to run several pathways at once; and
\[Processing local reads in
parallel\](https://bjklab.github.io/sra2lab/articles/parallel-local.html)
to process several specimens at a time.

## Examples

``` r
if (FALSE) { # \dontrun{
specimens <- tibble::tibble(specimen_id = c("S-01", "S-02"))

# data/smash/S-01_k31_scale1000_seed42_abund.sig, ...
smash_local(specimens, "fastq")

# data/sylph/S-01_profiling.tsv, ...
sylph_local(specimens, "fastq", database = "../gtdb-r232-c200-dbv2.syl2db")

# data/funprofiler/S-01_k11_scale1000_ko_profiles.csv, ...
funprofiler_local(specimens, "fastq")

# files named fastq/S-01_1.fastq.gz, fastq/S-01_2.fastq.gz, ...
smash_local(specimens, "fastq", read_labels = c("_1", "_2"))

# one interleaved file per specimen: fastq/S-01.fastq.gz, ...
smash_local(specimens, "fastq", layout = "interleaved")
} # }
```
