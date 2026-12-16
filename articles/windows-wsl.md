# Using sra2lab on Windows

*sra2lab* runs its tools through conda, and several of them (the SRA
Toolkit, sylph and RGI) have no Windows version on conda. On Windows
itself,
[`setup_conda_sra()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md),
[`setup_conda_sylph()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md)
and
[`setup_conda_rgi()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md)
stop with an error saying so. In versions of *sra2lab* before 0.4.2, the
error comes from conda instead:

    PackagesNotFoundInChannelsError: The following packages are not available
    from current channels:

      - sra-tools

The solution is the **Windows Subsystem for Linux** (WSL), a free part
of Windows that runs Linux alongside your Windows programs. This
vignette sets up everything *sra2lab* needs there:

1.  [WSL](#set-up-wsl)
2.  [a Linux distribution](#install-a-linux-distribution), Ubuntu or
    Debian
3.  [R](#install-r)
4.  [Miniconda](#install-miniconda)
5.  [*sra2lab*](#install-sra2lab)
6.  [a connection from Positron or VS
    Code](#work-from-positron-or-vs-code)

R and conda must be installed **inside Linux**, even if you already have
them on Windows: Linux can’t use the Windows copies. Your editor is the
exception. Positron or VS Code stays on Windows and connects to Linux.

Commands go in one of three places, so each block below says which:

| Where | How to open it | Prompt looks like |
|----|----|----|
| **PowerShell** (Windows) | Start menu, “PowerShell” | `PS C:\Users\you>` |
| **Linux terminal** | Start menu, “Ubuntu” or “Debian” | `you@computer:~$` |
| **R, in Linux** | type `R` in the Linux terminal | `>` |

## 1. Set up WSL

You need Windows 11, or Windows 10 version 2004 or later, and
administrator rights. On a computer your institution manages, you may
need to ask IT to do this step.

Right-click PowerShell in the Start menu and choose “Run as
administrator”. Then, in **PowerShell**:

``` powershell
wsl --install --no-distribution
```

Restart the computer when it finishes. This installs WSL without a Linux
distribution, which is the next step.

If WSL is already installed, update it instead with `wsl --update`.

## 2. Install a Linux distribution

We recommend **Ubuntu** or **Debian**. They are closely related, and all
the commands in this vignette work on both. If you have no preference,
choose Ubuntu, which is WSL’s default. In **PowerShell**, run one of
these:

``` powershell
wsl --install -d Ubuntu
```

``` powershell
wsl --install -d Debian
```

(`wsl --list --online` lists everything available.)

The first time it starts, Linux asks you to choose a user name and
password. They are separate from your Windows ones. Nothing appears on
screen while you type the password, which is normal. You will need it
for commands that start with `sudo`.

Check that the distribution uses WSL 2, in **PowerShell**:

``` powershell
wsl --list --verbose
```

The `VERSION` column should say `2`. If it says `1`, convert it with
`wsl --set-version Ubuntu 2` (or `Debian`).

Then open the distribution from the Start menu and update it, in the
**Linux terminal**:

``` bash
sudo apt update
sudo apt upgrade
```

## 3. Install R

In the **Linux terminal**:

``` bash
sudo apt install r-base r-base-dev git wget ca-certificates
```

This installs R and the tools for building R packages. The others are
used later: `git` by
[`setup_conda_funprofiler()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md),
and `wget` to download files.

Next, install the R packages that *sra2lab* needs, and the tidyverse,
which the other vignettes use to work with the results:

``` bash
sudo apt install r-cran-purrr r-cran-tibble r-cran-xml2 r-cran-tidyverse
```

Installing them with `apt` is much quicker than
[`install.packages()`](https://rdrr.io/r/utils/install.packages.html),
which on Linux usually has to compile each package.

Check that R starts by typing `R`, and leave it with
[`q()`](https://rdrr.io/r/base/quit.html):

``` bash
R --version
```

**R versions.** `apt` installs the R version that came with your
distribution, which is often not the newest. *sra2lab* needs only R 4.0
or later, so this is fine for most uses. If you need the newest R,
follow CRAN’s instructions for
[Ubuntu](https://cloud.r-project.org/bin/linux/ubuntu/) or
[Debian](https://cloud.r-project.org/bin/linux/debian/). In that case,
install R packages with
[`install.packages()`](https://rdrr.io/r/utils/install.packages.html)
rather than as `r-cran-*` packages, which are built for the
distribution’s own R.

## 4. Install Miniconda

In the **Linux terminal**, download the installer and run it:

``` bash
cd ~
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
bash Miniconda3-latest-Linux-x86_64.sh
```

(On a PC with an ARM processor, such as a Snapdragon, use
`Miniconda3-latest-Linux-aarch64.sh` instead.)

The installer asks three things:

- **License.** Read it and type `yes` if you accept it.
- **Location.** Press Enter to keep the default, `~/miniconda3`, which
  is where *sra2lab* looks for conda.
- **Initialize conda.** Either answer works for *sra2lab*. With `yes`,
  the `conda` command also works in the terminal.

Delete the installer and check that conda works:

``` bash
rm Miniconda3-latest-Linux-x86_64.sh
~/miniconda3/bin/conda --version
```

### Anaconda’s terms of service

Miniconda includes Anaconda’s own package channels, and conda won’t
create environments until you have accepted their [terms of
service](https://www.anaconda.com/legal). Some organizations need a paid
license to use these channels, so check with yours if you are unsure. To
accept the terms, in the **Linux terminal**:

``` bash
~/miniconda3/bin/conda tos accept --override-channels \
  --channel https://repo.anaconda.com/pkgs/main
~/miniconda3/bin/conda tos accept --override-channels \
  --channel https://repo.anaconda.com/pkgs/r
```

If you can’t use Anaconda’s channels,
[Miniforge](https://conda-forge.org/download/) is an alternative that
doesn’t include them. *sra2lab*’s tools come from the conda-forge and
bioconda channels, so it works too, but tell *sra2lab* where it is, by
adding this line to the file `~/.Rprofile` in Linux:

``` r

options(sra2lab.conda = "~/miniforge3/bin/conda")
```

## 5. Install sra2lab

Start R by typing `R` in the Linux terminal. Then, in **R, in Linux**:

``` r

install.packages("pak")
pak::pak("bjklab/sra2lab")
```

If R asks whether to use a personal library, answer `yes`. Installing
pak can take a few minutes, because R compiles it. The vignettes,
including this one, are on the [package
website](https://bjklab.github.io/sra2lab/articles/) rather than
installed with the package. Then check that *sra2lab* finds conda:

``` r

library(sra2lab)
conda_bin()
#> [1] "/home/you/miniconda3/bin/conda"
```

The path should start with `/home/`. Now create the environments you
need:

``` r

setup_conda_sra(yes = TRUE)          # SRA Toolkit, for all *_runs() functions
setup_conda_sylph(yes = TRUE)        # taxonomic profiles
setup_conda_sourmash(yes = TRUE)     # sourmash signatures
setup_conda_funprofiler(yes = TRUE)  # functional profiles
setup_conda_rgi(yes = TRUE)          # antibiotic resistance genes
```

`yes = TRUE` lets conda go ahead without asking for confirmation. Each
environment needs creating only once.

To test the setup, list the runs in a BioProject:

``` r

runs <- get_bioproject_runs("PRJNA1556220")
nrow(runs)
```

## 6. Work from Positron or VS Code

You don’t need to work in a plain terminal. Both editors can stay on
Windows while their files, terminals and R sessions are all in Linux.
Install the editor **on Windows**, not in Linux.

First make a folder for your projects, in the **Linux terminal**:

``` bash
mkdir -p ~/projects/my-study
```

Keep projects here, under your Linux home folder (`~`), not on the
Windows drive. See [Files on Windows and
Linux](#files-on-windows-and-linux).

### Positron

[Positron](https://positron.posit.co/) has WSL support built in, from
version 2025.11. If you installed the older community extension, “Open
Remote - WSL”, uninstall it first.

1.  Open Positron and press `Ctrl+Shift+P` to open the Command Palette.
2.  Run **Remote-WSL: Connect to WSL**. If you have more than one
    distribution, run **Remote-WSL: Connect to WSL using Distro…** and
    choose one.
3.  The first connection takes a few minutes, while Positron installs
    its Linux half. When it is done, the bottom left corner of the
    window shows that you are connected to WSL.
4.  Choose **File \> Open Folder** and open
    `/home/you/projects/my-study`.
5.  Choose R from the interpreter picker at the top right. It should be
    the Linux one, `/usr/bin/R`.

Extensions are installed separately for Windows and for WSL, so you may
need to install the ones you use again while connected.

### VS Code

1.  In VS Code, install the [WSL
    extension](https://marketplace.visualstudio.com/items?itemName=ms-vscode-remote.remote-wsl)
    from Microsoft.
2.  Press `F1` and run **WSL: Connect to WSL**, or **WSL: Connect to WSL
    using Distro** to choose a distribution. The bottom left corner of
    the window shows the connection.
3.  Choose **File \> Open Folder** and open
    `/home/you/projects/my-study`.
4.  While connected, install the [R
    extension](https://marketplace.visualstudio.com/items?itemName=REditorSupport.r).
    If VS Code offers “Install in WSL”, choose that.
5.  The R extension needs the *languageserver* package for code
    completion and help. Install it in **R, in Linux**, which can take
    several minutes:

``` r

install.packages("languageserver")
```

You can also open a folder straight from the **Linux terminal**:

``` bash
cd ~/projects/my-study
code .
```

### Check that you are working in Linux

It is easy to open a Windows window by mistake. In the editor’s R
console:

``` r

Sys.info()[["sysname"]]
#> [1] "Linux"
getwd()
#> [1] "/home/you/projects/my-study"
```

If the first line says `"Windows"`, the window isn’t connected to WSL.
If the folder starts with `/mnt/c`, you are in Linux, but your project
is on the Windows drive.

From here on, everything works as on any Linux computer, and you can
follow the other vignettes unchanged, such as [Taxonomic profiling with
sylph](https://bjklab.github.io/sra2lab/articles/sylph-workflow.html) or
[All three in one
pass](https://bjklab.github.io/sra2lab/articles/multiprocess-workflow.html).

## Files on Windows and Linux

Linux and Windows each have their own files, but can see the other’s:

| To reach | From | Use |
|----|----|----|
| Windows files | Linux | `/mnt/c/Users/you/...` for `C:\Users\you\...` |
| Linux files | Windows | `\\wsl$` in File Explorer’s address bar |
| The current Linux folder | File Explorer | `explorer.exe .` in the Linux terminal |

Linux reads and writes files under `/mnt/` much more slowly than its
own. Keep analysis folders and databases in Linux, and copy reads there
if there is room:

``` bash
cp -r /mnt/c/Users/you/Downloads/fastq ~/projects/my-study/
```

If your reads are too large to copy, the `*_local()` functions can read
them where they are. They never change the reads, and everything they
write still goes to your Linux project folder:

``` r

smash_local(specimens, local_files = "/mnt/d/sequencing/fastq")
```

Paths in R must be the Linux ones: `"/mnt/d/sequencing/fastq"`, not
`"D:/sequencing/fastq"`.

## Memory, disk space and long jobs

- **Memory.** By default, WSL can use half of the computer’s memory. If
  a tool is stopped with the message `Killed`, it probably ran out. To
  allow more, create a text file named `.wslconfig` in your Windows user
  folder (`C:\Users\you\.wslconfig`), for example on a computer with 32
  GB:

      [wsl2]
      memory=24GB

  Then run `wsl --shutdown` in PowerShell, which stops everything
  running in Linux, and open Linux again. Leave several GB for Windows.

- **Disk space.** Linux’s files are stored on your Windows drive,
  normally `C:`, so it needs room for the databases (sylph’s GTDB
  database alone is about 20 GB) and for each run’s reads. `df -h ~` in
  Linux can show much more free space than there really is, so check the
  drive in Windows as well.

- **Long jobs.** Jobs stop if the computer sleeps or restarts, so set
  Windows not to sleep while one is running, and keep the window open.
  For the longest jobs, save your code as a script and run it from the
  Linux terminal:

  ``` bash
  cd ~/projects/my-study
  Rscript my_script.R
  ```

  This is also the way to use `parallel = TRUE` in the
  `multiprocess_*()` functions, which doesn’t work reliably inside an
  editor. If a job is interrupted, run it again: finished outputs are
  skipped.

## If something goes wrong

| Problem | What to do |
|----|----|
| [`setup_conda_sra()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md) says it can’t run on Windows, or `PackagesNotFoundInChannelsError` for `sra-tools`, `sylph` or `rgi` | You are in Windows R. [Check that you are working in Linux](#check-that-you-are-working-in-linux). |
| `wsl --install` only shows help text | WSL is already installed. Go to [step 2](#install-a-linux-distribution). |
| WSL says virtualization is not enabled | Turn on virtualization in the computer’s BIOS or UEFI settings, or ask IT. See Microsoft’s [troubleshooting guide](https://learn.microsoft.com/en-us/windows/wsl/troubleshooting). |
| `Could not find conda` | Repeat [step 4](#install-miniconda) in the Linux terminal. If conda is somewhere other than `~/miniconda3`, set `options(sra2lab.conda = "/path/to/conda")`. |
| conda says the terms of service have not been accepted | See [Anaconda’s terms of service](#anacondas-terms-of-service). |
| [`setup_conda_funprofiler()`](https://bjklab.github.io/sra2lab/reference/setup_conda.md) can’t find `git` | Run `sudo apt install git` in the Linux terminal. |
| Positron stops connecting to WSL after an update | Close Positron, run `wsl --shutdown` in PowerShell, and connect again. If that fails, delete its Linux half with `rm -rf ~/.positron-server` in the Linux terminal. Positron will install it again. |
| Everything is very slow | Check that the project isn’t under `/mnt/`. |

## Further reading

- Microsoft: [Install
  WSL](https://learn.microsoft.com/en-us/windows/wsl/install) and
  [Working across file
  systems](https://learn.microsoft.com/en-us/windows/wsl/filesystems)
- Anaconda: [Install Miniconda on
  Linux](https://www.anaconda.com/docs/getting-started/miniconda/install/linux-install)
- Positron: [Remote
  sessions](https://positron.posit.co/remote-ssh.html), which work much
  the same way over WSL
- VS Code: [Developing in
  WSL](https://code.visualstudio.com/docs/remote/wsl)
