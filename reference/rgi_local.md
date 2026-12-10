# Find antibiotic resistance genes in local reads with RGI

\`rgi_local()\` maps each specimen's reads to the Comprehensive
Antibiotic Resistance Database (CARD) with
\[RGI\](https://github.com/arpcard/rgi)'s read-mapping command, \`rgi
bwt\`, one specimen at a time. It finds each specimen's R1 and R2 files
in \`local_files\` (as in \[smash_local()\]) and gives them to \`rgi
bwt\` as a pair (\`-1\`, \`-2\`). If the files are not labelled \`\_R1\`
and \`\_R2\`, set \`read_labels\`, e.g. to \`c("\_1", "\_2")\`. It works
like \[rgi_runs()\], which describes the output files, how to read the
results, and the CARD data needed.

## Usage

``` r
rgi_local(
  specimens,
  local_files,
  card_db = "../localDB",
  aligner = "kma",
  include_wildcard = FALSE,
  include_other_models = FALSE,
  keep_bam = FALSE,
  outdir = file.path("data", "rgi"),
  threads = 6,
  quiet = FALSE,
  overwrite = FALSE,
  rgi_env = "rgi_env",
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

- card_db:

  The \`localDB\` directory of CARD data loaded with \`rgi load –local\`
  (see "CARD reference data"), or \`NULL\` to use the data loaded into
  \`rgi_env\`. Defaults to \`"../localDB"\`.

- aligner:

  Read aligner(s) for \`rgi bwt\`: \`"kma"\` (the default, and RGI's
  recommendation), \`"bowtie2"\` and/or \`"bwa"\`. Several give one set
  of outputs per aligner.

- include_wildcard:

  If \`TRUE\`, also map reads to CARD's Resistomes & Variants (WildCARD)
  sequences (\`–include_wildcard\`).

- include_other_models:

  If \`TRUE\`, also map reads to CARD's protein variant, rRNA variant,
  knockout and protein overexpression models
  (\`–include_other_models\`). RGI does not yet check these against
  CARD's curated resistance mutations, so their hits need care.

- keep_bam:

  If \`TRUE\`, keep the sorted BAM alignment file and its index. If
  \`FALSE\` (the default), they are deleted to save space.

- outdir:

  Directory for the output files. Created if needed. Defaults to
  \`data/rgi\`.

- threads:

  Number of threads for \`rgi bwt\`.

- quiet:

  If \`TRUE\`, hide the console output of \`rgi\`. Defaults to
  \`FALSE\`.

- overwrite:

  If \`TRUE\`, run samples whose output already exists again. If
  \`FALSE\` (the default), skip them.

- rgi_env:

  Conda environment with RGI (see \[setup_conda_rgi()\]).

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
  \[smash_local()\].

## Value

A tibble with one row per specimen and aligner, invisibly, with columns
\`specimen_id\`, \`aligner\`, \`include_wildcard\`,
\`include_other_models\`, \`gene_mapping\` (path to the
\`gene_mapping_data.txt\` file, \`NA\` if it failed; the other outputs
share its prefix), \`status\` (\`"mapped"\`, \`"skipped"\` or
\`"failed"\`) and \`message\` (why it failed, otherwise \`NA\`).

## Details

For each specimen and aligner, the outputs are written to \`outdir\` as
\`\<specimen_id\>\_\<aligner\>\[\_wildcard\]\[\_other_models\].\<output\>\`,
e.g. \`data/rgi/S-01_kma.gene_mapping_data.txt\`. Before mapping
anything, \`rgi_local()\` checks that \`card_db\` has the data that
\`include_wildcard\` and \`include_other_models\` need. Specimens whose
output already exists are skipped unless \`overwrite = TRUE\`, a
specimen that fails is reported with a warning and recorded as
\`"failed"\`, and \`quiet = TRUE\` hides RGI's console output.

## One reads file per specimen

If each specimen's R1 and R2 are already combined in one file, set
\`layout\` to \`"interleaved"\` (R1 and R2 alternate) or \`"single"\`
(merged, concatenated or single-end reads). \[smash_local()\] describes
both, and how the files are found.

\`rgi bwt\` gives a single file to KMA as interleaved pairs (\`kma
-int\`), and has no option to change that; Bowtie2 and BWA treat it as
unpaired reads. So with KMA, interleaved files are mapped as pairs, like
separate R1 and R2 files, but with \`layout = "single"\` each two
neighbouring reads are treated as a pair though they are not, and a
warning says so. In a test on 20,000 simulated read pairs, this changed
the gene given to about 1 KMA on them as single-end reads. Bowtie2 and
BWA spread the same reads over many more similar genes, so KMA is still
the better choice for most uses. If you still have the original R1 and
R2 files, they are the best input for RGI.

The layout is not checked against the file's contents. If a concatenated
or merged file is labelled \`"interleaved"\`, KMA pairs the wrong reads
in the same way, but without a warning, so check how your files were
made.

## CARD reference data

\`rgi bwt\` needs CARD's reference data, annotated and loaded with RGI,
before it can run. \`card_db\` is the \`localDB\` directory made by
\`rgi load –local\`; RGI always looks for \`localDB\` in its working
directory, so the function runs RGI from \`card_db\`'s parent directory.
To make one beside your other databases, one level above the analysis
directory (the default, \`../localDB\`), run this there (see RGI's \[rgi
bwt
documentation\](https://github.com/arpcard/rgi/blob/master/docs/rgi_bwt.rst)):

    wget https://card.mcmaster.ca/latest/data
    tar -xvf data ./card.json
    conda run -n rgi_env rgi card_annotation -i card.json
    conda run -n rgi_env rgi load -i card.json --local \
      --card_annotation card_database_v<version>.fasta \
      --card_annotation_all_models card_database_v<version>_all.fasta

\`rgi bwt\` maps reads to one reference file in \`localDB\`, which
depends on the options: \`card_reference.fasta\` by default (from
\`–card_annotation\`), \`card_reference_all.fasta\` with
\`include_other_models = TRUE\` (from \`–card_annotation_all_models\`),
and \`card_wildcard_reference.fasta\` or
\`card_wildcard_reference_all.fasta\` with \`include_wildcard = TRUE\`,
which also need CARD's Resistomes & Variants (WildCARD) data loaded, as
that documentation describes. With \`card_db = NULL\`, RGI uses the data
loaded into \`rgi_env\` itself (\`rgi load\` without \`–local\`).

Before downloading anything, \`rgi_runs()\` checks that \`card_db\` has
the data that \`include_wildcard\` and \`include_other_models\` need. As
with the other \`\*\_runs()\` functions, runs whose output already
exists are skipped unless \`overwrite = TRUE\` (outputs left unfinished
by an interrupted, killed or crashed R session are made again), a run
that fails is reported with a warning and recorded as \`"failed"\`, and
\`quiet = TRUE\` hides the tools' console output.

## See also

\[rgi_runs()\] for SRA runs, \[local_reads\] for the other local
pathways, and \[setup_conda_rgi()\] to create the environment.

## Examples

``` r
if (FALSE) { # \dontrun{
# local read pairs, keeping the alignments
specimens <- tibble::tibble(specimen_id = c("S-01", "S-02"))
res <- rgi_local(specimens, "fastq", keep_bam = TRUE)

# files named fastq/S-01_1.fastq.gz, fastq/S-01_2.fastq.gz, ...
res <- rgi_local(specimens, "fastq", read_labels = c("_1", "_2"))

# combine the gene-level results
genes <- do.call(rbind, lapply(seq_len(nrow(res)), function(i) {
  g <- utils::read.delim(res$gene_mapping[i], check.names = FALSE)
  if (nrow(g)) cbind(specimen_id = res$specimen_id[i], g)
}))
} # }
```
