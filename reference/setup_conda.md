# Set up conda environments for SRA download and profiling tools

Each \`setup_conda\_\*()\` function creates a conda environment holding
one tool, installed from the conda-forge and bioconda channels:

- \`setup_conda_sra()\`:

  \[SRA Toolkit\](https://github.com/ncbi/sra-tools) (\`sra-tools\`) and
  \[EDirect\](https://www.ncbi.nlm.nih.gov/books/NBK179288/)
  (\`entrez-direct\`, which provides \`esearch\` and \`efetch\` for
  \[get_bioproject_runs()\]), in \`sra_env\`.

- \`setup_conda_sylph()\`:

  \[sylph\](https://github.com/bluenote-1577/sylph), in \`sylph_env\`,
  for \[sylph_runs()\].

- \`setup_conda_sourmash()\`:

  \[sourmash\](https://github.com/sourmash-bio/sourmash), in
  \`smash_env\`, for \[smash_runs()\].

- \`setup_conda_funprofiler()\`:

  \[fmh-funprofiler\](https://github.com/KoslickiLab/fmh-funprofiler),
  in \`funprofiler_env\`, for \[funprofiler_runs()\]. Its dependencies
  (pandas, numpy, sourmash and biom-format, per the project's
  \`environment.yml\`) come from conda; funprofiler itself is then
  installed into the environment with \`pip\` from GitHub.

## Usage

``` r
setup_conda_sra(env_name = "sra_env", yes = FALSE, overwrite = FALSE)

setup_conda_sylph(env_name = "sylph_env", yes = FALSE, overwrite = FALSE)

setup_conda_sourmash(env_name = "smash_env", yes = FALSE, overwrite = FALSE)

setup_conda_funprofiler(
  env_name = "funprofiler_env",
  yes = FALSE,
  overwrite = FALSE
)
```

## Arguments

- env_name:

  Name of the conda environment to create.

- yes:

  If \`TRUE\`, pass \`–yes\` to conda so it runs without asking for
  confirmation.

- overwrite:

  If \`TRUE\` and \`env_name\` already exists, remove it and create it
  again. If \`FALSE\` (the default), an existing environment raises an
  error.

## Value

The exit status of the last conda command, invisibly (\`0\` on success).

## Details

The conda executable is found by \[conda_bin()\].

Before creating anything, each function checks (with \`conda env list\`)
whether an environment named \`env_name\` already exists. If it does,
the function stops with an error and leaves that environment untouched,
unless \`overwrite = TRUE\`, in which case the existing environment is
removed (\`conda env remove\`) and created again.

## See also

\[document_conda_sra()\] to export an environment created here.

## Examples

``` r
if (FALSE) { # \dontrun{
setup_conda_sra()
setup_conda_sylph(yes = TRUE)

# rebuild an environment that already exists
setup_conda_sra(overwrite = TRUE)
} # }
```
