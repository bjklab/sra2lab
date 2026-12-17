# Internal helpers shared by smash_runs() and sylph_runs() ------------------

# Validate a runs table; returns its run accessions.
check_runs <- function(runs) {
  if (!is.data.frame(runs) || !"run_accession" %in% names(runs)) {
    stop("`runs` must be a data frame with a `run_accession` column, ",
         "such as the output of get_bioproject_runs().", call. = FALSE)
  }
  accessions <- as.character(runs$run_accession)
  bad <- is.na(accessions) | !grepl("^[SED]RR[0-9]+$", accessions)
  if (any(bad)) {
    stop("Not SRA run accessions: ",
         paste(utils::head(unique(accessions[bad]), 5), collapse = ", "),
         call. = FALSE)
  }
  accessions
}

check_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1 || is.na(x)) {
    stop("`", name, "` must be TRUE or FALSE.", call. = FALSE)
  }
  invisible(x)
}

check_env <- function(env_name, setup) {
  if (!conda_env_exists(env_name)) {
    stop("Conda environment '", env_name, "' does not exist. Create it with ",
         setup, ".", call. = FALSE)
  }
  invisible(env_name)
}

check_whole_numbers <- function(x, name, single = FALSE, min = 1) {
  ok <- is.numeric(x) && length(x) >= 1 && !anyNA(x) &&
    all(x == round(x)) && all(x >= min) && (!single || length(x) == 1)
  if (!ok) {
    stop("`", name, "` must be ", if (single) "a whole number" else
           "whole numbers", " >= ", min, ".", call. = FALSE)
  }
  invisible(x)
}

# Run a conda command, sending its console output to a temporary log when
# `quiet`. Returns the exit status, with the log's last lines (if any) in
# the "log_tail" attribute.
run_conda_logged <- function(args, quiet = FALSE) {
  if (!isTRUE(quiet)) return(run_conda(args))
  logs <- c(tempfile(fileext = ".out"), tempfile(fileext = ".err"))
  on.exit(unlink(logs), add = TRUE)
  status <- run_conda(args, stdout = logs[[1]], stderr = logs[[2]])
  lines <- unlist(lapply(logs[file.exists(logs)], readLines, warn = FALSE))
  # sourmash redraws its progress line with carriage returns / ANSI codes
  lines <- trimws(gsub("\033\\[[0-9;]*[A-Za-z]|.*\r", "", lines))
  attr(status, "log_tail") <- utils::tail(lines[nzchar(lines)], 5)
  status
}

# Error message for a failed step, with the log's last lines when quiet.
step_error <- function(step, status) {
  tail_lines <- attr(status, "log_tail")
  stalled <- grepl("^fastq-dump", step) &&
    identical(as.integer(status), stall_status)
  stop(step, " failed (exit status ", as.integer(status), ")",
       if (stalled) paste0(": the stream stalled, with no data for ",
                           "`stall_timeout` seconds, so it was stopped"),
       ".",
       if (length(tail_lines)) paste0(" Last output:\n",
                                      paste(tail_lines, collapse = "\n")),
       call. = FALSE)
}

# Download one run with `prefetch` into `dir` (no size limit), returning
# the run's folder there, which holds its .sra (or .sralite) file and any
# reference sequences it needs.
prefetch_run <- function(run_accession, dir, env_name, quiet = FALSE) {
  status <- run_conda_logged(c(
    "run", "--no-capture-output", "-n", env_name,
    "prefetch", "--max-size", "u", if (!isTRUE(quiet)) "--progress",
    "--output-directory", dir, run_accession
  ), quiet = quiet)
  run_dir <- file.path(dir, run_accession)
  found <- length(list.files(run_dir, pattern = "\\.sra(lite)?$")) > 0
  if (status != 0 || !found) step_error("prefetch", status)
  run_dir
}

# Extract a prefetched run's reads into one FASTQ file at `path`, gzipped
# (with `pigz -1` on `threads` threads, or `gzip -1` if pigz is missing)
# when `path` ends in ".gz", and plain otherwise. fasterq-dump's temporary
# files go in `temp_dir`.
extract_reads <- function(run_dir, path, threads, env_name, temp_dir,
                          quiet = FALSE) {
  compress <- if (grepl("\\.gz$", path)) {
    paste("| if command -v pigz >/dev/null 2>&1;",
          "then pigz -1 -p \"$3\" -c; else gzip -1 -c; fi")
  }
  # bash for `pipefail`, so a failed extraction is not hidden by gzip.
  script <- paste(c(
    "set -o pipefail;",
    "fasterq-dump --split-spot --skip-technical --stdout",
    "--threads \"$3\" --temp \"$4\" \"$1\" </dev/null",
    compress, "> \"$2\""
  ), collapse = " ")
  status <- run_conda_logged(c(
    "run", "--no-capture-output", "-n", env_name,
    "bash", "-c", script, "bash", run_dir, path, as.character(threads),
    temp_dir
  ), quiet = quiet)
  if (status != 0 || !file.exists(path) || file.size(path) <= 20) {
    step_error("fasterq-dump", status)
  }
  invisible(path)
}

# Folder next to `working_file` for the prefetched run and fasterq-dump's
# temporary files, e.g. "working_data_sra" for "working_data.fastq.gz".
download_dir <- function(working_file) {
  paste0(sub("(\\.f(ast)?q)?(\\.gz)?$", "", working_file), "_sra")
}

# Process samples one at a time with purrr::pmap(), skipping those whose
# outputs already exist. Shared by the *_runs() and *_local() functions.
#
# An output only counts as existing once it is finished: before an output is
# made, an empty marker file (see incomplete_markers()) is written beside it,
# and removed once the output is written. An output whose marker is still
# there (because R was interrupted, killed or crashed while making it) is
# made again. If R is interrupted, the unfinished outputs and their markers
# are removed straight away.
#
# ids:       sample IDs (run accessions or specimen IDs), used in file names.
# id_col:    name of the ID column in the result.
# combos:    data frame of parameter combinations, one row per output file
#            per sample (a one-row, zero-column data frame for one output).
# outputs:   function(id) returning the output paths, one per combos row.
# get_reads: function(id, label) returning the reads to use (paths); may
#            download them. An error marks the sample failed.
# work:      function(id, reads, todo, outs, label) writing outs[todo]. An
#            error marks all of outs[todo] failed; to fail only some, return
#            output_problems(), one message (or NA) per output.
# output_col, done: name of the output path column, and the status of an
#            output that was written ("sketched", "profiled"): one value, or
#            one per combos row.
# retries, retry_wait: how many more times to try a sample's failed outputs
#            before recording them as failed, waiting retry_wait seconds
#            before the first retry, twice as long before the second, and so
#            on. Reads that were got are reused; reads that could not be got
#            are got again.
process_samples <- function(ids, id_col, combos, outputs, get_reads, work,
                            output_col, done, overwrite = FALSE,
                            retries = 0, retry_wait = 30) {
  n <- length(ids)
  done_status <- rep_len(done, nrow(combos))
  results <- purrr::pmap(
    list(index = seq_len(n), id = ids),
    function(index, id) {
      outs <- outputs(id)
      label <- sprintf("[%d/%d] %s", index, n, id)
      markers <- incomplete_markers(outs)
      todo <- isTRUE(overwrite) | !file.exists(outs) | file.exists(markers)
      out <- data.frame(id = rep(id, nrow(combos)), stringsAsFactors = FALSE)
      out <- cbind(out, combos)
      out$output <- outs
      out$status <- ifelse(todo, done_status, "skipped")
      out$message <- NA_character_
      if (!any(todo)) {
        message(label, ": ", paste(outs, collapse = ", "),
                if (length(outs) > 1) " exist" else " exists", ", skipping.")
        return(out)
      }
      mark_incomplete(outs[todo])
      problem <- tryCatch({
        problem <- rep(NA_character_, length(outs))
        pending <- todo
        reads <- NULL
        attempt <- 0
        repeat {
          # reads from an earlier attempt are reused if they are still there
          if (!reads_available(reads)) reads <- NULL
          now <- tryCatch({
            if (is.null(reads)) reads <- get_reads(id, label)
            res <- work(id, reads, pending, outs, label)
            if (inherits(res, "output_problems")) unclass(res) else
              rep(NA_character_, length(outs))
          }, error = function(e) {
            rep(conditionMessage(e), length(outs))
          })
          problem[pending] <- now[pending]
          failed_now <- pending & !is.na(problem)
          if (!any(failed_now) || attempt >= retries) break
          attempt <- attempt + 1
          wait <- retry_wait * 2^(attempt - 1)
          # the first line of the error, without its full stop
          why <- sub("\\.$", "", strsplit(problem[failed_now][[1]], "\n")[[1]][1])
          message(label, ": ", why, "; retrying in ", format_seconds(wait),
                  " (retry ", attempt, " of ", retries, ") ...")
          unlink(outs[failed_now])
          retry_sleep(wait)
          pending <- failed_now
          problem[pending] <- NA_character_
        }
        problem
      }, interrupt = function(i) {
        # remove what was not finished, so it is made again next time
        unfinished <- todo & file.exists(markers)
        unlink(c(outs[unfinished], markers[unfinished]))
        stop(label, ": interrupted. Its unfinished outputs were removed; ",
             "run the same call again to make them.", call. = FALSE)
      })
      failed <- todo & !is.na(problem)
      unlink(markers[todo])

      if (any(todo & !failed)) {
        message(label, ": wrote ",
                paste(outs[todo & !failed], collapse = ", "))
      }
      if (any(failed)) {
        unlink(outs[failed])
        for (p in unique(problem[failed])) {
          # a message now, as well as the warning, which R shows only once
          # the whole call has finished
          message(label, ": FAILED: ", p)
          warning(label, ": ", p, call. = FALSE)
        }
        out$output[failed] <- NA_character_
        out$status[failed] <- "failed"
        out$message[failed] <- problem[failed]
      }
      out
    }
  )

  result <- if (n == 0) {
    empty <- cbind(data.frame(id = character()), combos[0, , drop = FALSE])
    empty$output <- character()
    empty$status <- character()
    empty$message <- character()
    empty
  } else {
    do.call(rbind, results)
  }
  rownames(result) <- NULL
  names(result)[names(result) == "id"] <- id_col
  names(result)[names(result) == "output"] <- output_col
  done_counts <- vapply(unique(done_status), function(d) {
    sprintf("%d %s", sum(result$status == d), d)
  }, character(1))
  n_failed <- sum(result$status == "failed")
  message(sprintf("Done: %s, %d skipped, %d failed.%s",
                  paste(done_counts, collapse = ", "),
                  sum(result$status == "skipped"), n_failed,
                  if (n_failed > 0) paste(
                    " See the `message` column for why; run the same call",
                    "again to retry only the failed outputs."
                  ) else ""))
  tibble::as_tibble(result)
}

# Whether reads got by get_reads() can be used again for a retry: a stream
# can always be started again, and reads files can if they are still there.
reads_available <- function(reads) {
  if (is.null(reads)) return(FALSE)
  if (inherits(reads, "sra_stream")) return(TRUE)
  is.character(reads) && length(reads) > 0 && all(file.exists(reads))
}

# Wait before a retry (a function of its own so the tests can skip the wait).
retry_sleep <- function(seconds) Sys.sleep(seconds)

# "30 seconds", "1 minute", "2 minutes", "1.5 minutes"
format_seconds <- function(seconds) {
  if (seconds < 60) return(paste(seconds, if (seconds == 1) "second" else
    "seconds"))
  m <- seconds / 60
  paste(format(m, trim = TRUE), if (m == 1) "minute" else "minutes")
}

# Check the `retries` and `retry_wait` arguments.
check_retries <- function(retries, retry_wait) {
  check_whole_numbers(retries, "retries", single = TRUE, min = 0)
  if (!is.numeric(retry_wait) || length(retry_wait) != 1 ||
      is.na(retry_wait) || retry_wait < 0 || !is.finite(retry_wait)) {
    stop("`retry_wait` must be a single number of seconds, 0 or more.",
         call. = FALSE)
  }
  invisible(TRUE)
}

# The marker files that flag outputs as unfinished: a hidden, empty file
# beside each output, e.g. data/sylph/.SRR123_profiling.tsv.incomplete.
incomplete_markers <- function(outs) {
  file.path(dirname(outs), paste0(".", basename(outs), ".incomplete"))
}

# Flag outputs as unfinished before making them.
mark_incomplete <- function(outs) {
  if (length(outs) == 0) return(invisible(character()))
  markers <- incomplete_markers(outs)
  for (d in unique(dirname(markers))) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }
  file.create(markers)
  invisible(markers)
}

# Per-output failure messages (NA for success), returned by a work()
# function that can fail for some outputs and not others.
output_problems <- function(x) structure(x, class = "output_problems")

# get_reads() for SRA runs: download into `working_file`.
# The run is downloaded with `prefetch`, then its reads are extracted with
# `fasterq-dump` (and compressed if `working_file` ends in ".gz"); the
# downloaded run and fasterq-dump's temporary files are deleted afterwards.
#
# If the download or extraction fails (or is interrupted), the run's
# download, finished or not, is kept in the download folder, so that the
# next attempt at the same run (a retry, or the same call run again)
# resumes it instead of starting again: `prefetch` resumes a partial
# download, and skips one that is already complete. Anything else in the
# folder, such as another run's partial download, is deleted first, so at
# most one run's download is kept.
sra_reads <- function(working_file, threads, sra_env, quiet) {
  function(id, label) {
    dir <- download_dir(working_file)
    run_dir <- file.path(dir, id)
    unlink(working_file)
    if (dir.exists(dir)) {
      others <- list.files(dir, all.files = TRUE, no.. = TRUE,
                           full.names = TRUE)
      unlink(setdiff(others, run_dir), recursive = TRUE)
    }
    resuming <- length(list.files(run_dir, all.files = TRUE, no.. = TRUE)) > 0
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    temp_dir <- file.path(dir, "fasterq_tmp")
    finished <- FALSE
    on.exit({
      if (finished) {
        unlink(dir, recursive = TRUE)
      } else {
        unlink(temp_dir, recursive = TRUE)
        if (length(list.files(run_dir, all.files = TRUE, no.. = TRUE)) > 0) {
          message(label, ": kept its download in ", dir, " so that the next ",
                  "attempt resumes it (delete the folder if you will not ",
                  "retry this run).")
        } else {
          unlink(dir, recursive = TRUE)
        }
      }
    }, add = TRUE)
    message(label, ": downloading (prefetch) ",
            if (resuming) "and resuming the earlier download ", "...")
    run_dir <- prefetch_run(id, dir, sra_env, quiet)
    message(label, ": extracting ",
            if (grepl("\\.gz$", working_file)) "and compressing ",
            "reads (fasterq-dump) ...")
    dir.create(temp_dir, showWarnings = FALSE)
    extract_reads(run_dir, working_file, threads, sra_env, temp_dir,
                  quiet = quiet)
    finished <- TRUE
    working_file
  }
}

# get_reads() for the *_stream() functions: nothing is downloaded. The run's
# reads are streamed into the tool when it runs (see run_tool()), through a
# named pipe (FIFO) at `fifo`, which the tool reads as if it were a file.
stream_reads <- function(sra_env, stall_timeout = Inf) {
  function(id, label) {
    structure(list(run = id, sra_env = sra_env,
                   fifo = file.path(tempfile("stream"), paste0(id, ".fastq")),
                   stall_timeout = stall_timeout),
              class = "sra_stream")
  }
}

# The path(s) a tool should read: the reads files, or a stream's FIFO.
reads_paths <- function(reads) {
  if (inherits(reads, "sra_stream")) reads$fifo else reads
}

# The name of a step in error messages, e.g. "fastq-dump | sylph sketch".
stream_step <- function(step, reads) {
  if (inherits(reads, "sra_stream")) paste("fastq-dump |", step) else step
}

# Run the tool command `cmd` in conda environment `env_name`. For a stream,
# fastq-dump (in the stream's sra_env) writes the run's reads into the FIFO
# while the tool reads them from it, and the step fails if either fails.
run_tool <- function(cmd, env_name, reads, quiet = FALSE) {
  if (!inherits(reads, "sra_stream")) {
    return(run_conda_logged(c("run", "--no-capture-output", "-n", env_name,
                              cmd), quiet = quiet))
  }
  dir <- dirname(reads$fifo)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  with_stall_timeout(reads$stall_timeout, run_conda_logged(c(
    "run", "--no-capture-output", "-n", reads$sra_env,
    "bash", "-c", stream_script, "bash",
    reads$run, conda_bin(), env_name, reads$fifo, cmd
  ), quiet = quiet))
}

# Stall watchdog for streams. A stream whose connection stalls, rather than
# dropping, can leave fastq-dump waiting for data forever, and the tool
# waiting for it. This bash script, which with_stall_timeout() passes to a
# stream's script in the SRA2LAB_STALL_WATCH environment variable (rather
# than in the script itself, which conda prints in full if the step fails),
# is started in the background by the stream's script with
# `bash -c "$SRA2LAB_STALL_WATCH" stall_watch <seconds> <pid>`. It checks
# every few seconds how much CPU time the process <pid> (the stream's
# script) and everything it has started have used, leaving out the watchdog
# itself. While data flows, fastq-dump, the tool, or both use CPU time; if
# none has been used for <seconds>, the stream has stalled, and the
# watchdog says so, stops those processes (SIGTERM, with SIGCONT in case one
# was suspended, then SIGKILL for any still running 5 seconds later), and
# exits with status 124, first creating the file named in the
# SRA2LAB_STALL_FLAG environment variable, so R can tell that the stream
# stalled whatever exit status reaches it. It exits with status 0 once they
# have all finished. It uses only `ps` and
# `awk`, with options that work on Linux and macOS.
stall_watch_script <- r"---(limit=$1; root=$2; me=$$
step=5; [ "$limit" -lt 20 ] && step=1
tree() {
  ps -A -o pid= -o ppid= -o time= 2>/dev/null | awk -v root="$root" -v me="$me" -v mode="$1" '
    { par[$1] = $2; t = $3; d = 0
      if (index(t, "-")) { split(t, a, "-"); d = a[1]; t = a[2] }
      n = split(t, b, ":"); s = 0
      for (i = 1; i <= n; i++) s = s * 60 + b[i]
      cpu[$1] = s + d * 86400 }
    END {
      keep[root] = 1; drop[me] = 1
      do {
        changed = 0
        for (p in par) {
          if ((p in keep) || (p in drop)) continue
          if (par[p] in drop) { drop[p] = 1; changed = 1 }
          else if (par[p] in keep) { keep[p] = 1; changed = 1 }
        }
      } while (changed)
      n = 0; sum = 0; list = ""
      for (p in keep) if (p != root && (p in cpu)) {
        n++; sum += cpu[p]; list = list " " p
      }
      if (mode == "list") print list
      else if (n > 0) printf "%d:%.2f\n", n, sum
    }'
}
last=""; idle=0
while sleep "$step"; do
  now=$(tree sum)
  [ -z "$now" ] && exit 0
  if [ "$now" = "$last" ]; then
    idle=$((idle + step))
  else
    idle=0; last=$now
  fi
  if [ "$idle" -ge "$limit" ]; then
    echo "The stream stalled: no data for $limit seconds, so it was stopped." >&2
    [ -n "$SRA2LAB_STALL_FLAG" ] && : > "$SRA2LAB_STALL_FLAG"
    pids=$(tree list)
    kill $pids 2>/dev/null; kill -CONT $pids 2>/dev/null
    i=0
    while [ "$i" -lt 5 ] && [ -n "$(tree sum)" ]; do sleep 1; i=$((i + 1)); done
    pids=$(tree list)
    [ -n "$pids" ] && kill -KILL $pids 2>/dev/null
    exit 124
  fi
done)---"

# Lines for a stream's bash script: start the stall watchdog (if the
# SRA2LAB_STALL_TIMEOUT environment variable, set by with_stall_timeout(),
# is a whole number of seconds above 0), and, at the end, exit with status
# 124 if it stopped the stream (once it has finished stopping it), or stop
# it otherwise. `status` is the variable holding
# the stream's own exit status.
stall_watch_start <- paste(
  "stall=\"${SRA2LAB_STALL_TIMEOUT:-0}\"; watch=\"\"",
  "case \"$stall\" in ''|*[!0-9]*) stall=0 ;; esac",
  "if [ \"$stall\" -gt 0 ] && [ -n \"$SRA2LAB_STALL_WATCH\" ]; then",
  "  bash -c \"$SRA2LAB_STALL_WATCH\" stall_watch \"$stall\" \"$$\" &",
  "  watch=$!",
  "fi",
  sep = "\n"
)
stall_watch_end <- paste(
  "if [ -n \"$watch\" ]; then",
  "  if [ -n \"$SRA2LAB_STALL_FLAG\" ] && [ -e \"$SRA2LAB_STALL_FLAG\" ]; then",
  "    wait \"$watch\"; exit 124",
  "  fi",
  "  kill \"$watch\" 2>/dev/null; wait \"$watch\"",
  "  if [ \"$?\" -eq 124 ]; then exit 124; fi",
  "fi",
  sep = "\n"
)

# Exit status of a stream stopped by the stall watchdog.
stall_status <- 124L

# Run `code`, which runs a stream and returns its exit status, with the
# stall watchdog set up for it (`stall_timeout` in seconds; Inf turns the
# watchdog off). If the watchdog stopped the stream, the status returned is
# stall_status (124), keeping any "log_tail" attribute.
with_stall_timeout <- function(stall_timeout, code) {
  secs <- if (is.null(stall_timeout) || !is.finite(stall_timeout)) 0 else
    as.integer(round(stall_timeout))
  flag <- tempfile("stalled")
  vars <- c(SRA2LAB_STALL_TIMEOUT = as.character(secs),
            SRA2LAB_STALL_WATCH = stall_watch_script,
            SRA2LAB_STALL_FLAG = flag)
  old <- Sys.getenv(names(vars), unset = NA, names = TRUE)
  do.call(Sys.setenv, as.list(vars))
  on.exit({
    unlink(flag)
    for (v in names(vars)) {
      if (is.na(old[[v]])) Sys.unsetenv(v) else
        do.call(Sys.setenv, stats::setNames(list(old[[v]]), v))
    }
  }, add = TRUE)
  status <- code
  if (file.exists(flag)) {
    status <- structure(stall_status, log_tail = attr(status, "log_tail"))
  }
  status
}

# Check the `stall_timeout` argument: seconds, or Inf for none.
check_stall_timeout <- function(stall_timeout) {
  if (!is.numeric(stall_timeout) || length(stall_timeout) != 1 ||
      is.na(stall_timeout) || stall_timeout <= 0) {
    stop("`stall_timeout` must be a number of seconds above 0, or Inf to ",
         "never stop a stalled stream.", call. = FALSE)
  }
  invisible(stall_timeout)
}

# bash script for run_tool(): $1 run, $2 conda, $3 tool env, $4 FIFO, then
# the tool command. The step fails if either fails: a fastq-dump failure
# (e.g. a dropped connection) fails it even if the tool succeeded on the
# reads it got, and so does a tool that stops reading early (fastq-dump then
# dies of a broken pipe), so an output is never made from part of a run. If
# the tool fails, fastq-dump is stopped rather than left waiting for a
# reader; if it succeeds, fastq-dump is given 60 seconds to finish. If the
# stream stalls, the stall watchdog stops it, and the step fails with exit
# status 124 (see stall_watch_script).
stream_script <- paste(
  "run=\"$1\"; conda=\"$2\"; env=\"$3\"; fifo=\"$4\"; shift 4",
  "mkfifo \"$fifo\" || exit 1",
  "fastq-dump -Z --split-spot --skip-technical \"$run\" </dev/null > \"$fifo\" &",
  "dump=$!",
  stall_watch_start,
  "\"$conda\" run --no-capture-output -n \"$env\" \"$@\"",
  "tool=$?",
  "if [ \"$tool\" -eq 0 ]; then",
  "  i=0",
  "  while kill -0 \"$dump\" 2>/dev/null && [ \"$i\" -lt 60 ]; do",
  "    sleep 1; i=$((i + 1))",
  "  done",
  "fi",
  "if kill -0 \"$dump\" 2>/dev/null; then kill \"$dump\" 2>/dev/null; fi",
  "wait \"$dump\"; dump_status=$?",
  "rm -f \"$fifo\"",
  stall_watch_end,
  "if [ \"$tool\" -ne 0 ]; then exit \"$tool\"; fi",
  "if [ \"$dump_status\" -ne 0 ]; then",
  "  echo \"fastq-dump failed (exit status $dump_status)\" >&2",
  "  exit \"$dump_status\"",
  "fi",
  sep = "\n"
)

# get_reads() for local specimens: the matched R1 and R2 files.
local_reads <- function(pairs, local_files, layout = "paired") {
  function(id, label) {
    i <- match(id, pairs$specimen_id)
    if (layout != "paired") {
      if (is.na(pairs$r1[i])) {
        stop("no reads file found in ", local_files, call. = FALSE)
      }
      message(label, ": reading ", basename(pairs$r1[i]))
      return(pairs$r1[i])
    }
    if (is.na(pairs$r1[i]) || is.na(pairs$r2[i])) {
      stop("no R1/R2 read pair found in ", local_files, call. = FALSE)
    }
    message(label, ": reading ", basename(pairs$r1[i]), " + ",
            basename(pairs$r2[i]))
    c(pairs$r1[i], pairs$r2[i])
  }
}

# Validate a specimens table; returns its specimen IDs. The IDs are used in
# output file names, so they must be unique and free of path separators.
check_specimens <- function(specimens) {
  if (!is.data.frame(specimens) || !"specimen_id" %in% names(specimens)) {
    stop("`specimens` must be a data frame with a `specimen_id` column.",
         call. = FALSE)
  }
  ids <- as.character(specimens$specimen_id)
  bad <- is.na(ids) | !nzchar(ids) | grepl("[/\\\\]", ids)
  if (any(bad)) {
    stop("`specimen_id` values must be non-empty and contain no '/' or '\\': ",
         paste(utils::head(unique(ids[bad]), 5), collapse = ", "),
         call. = FALSE)
  }
  dup <- unique(ids[duplicated(ids)])
  if (length(dup)) {
    stop("`specimen_id` values must be unique; duplicated: ",
         paste(utils::head(dup, 5), collapse = ", "), call. = FALSE)
  }
  ids
}

check_local_files <- function(local_files) {
  if (!is.character(local_files) || length(local_files) != 1 ||
      is.na(local_files) || !dir.exists(local_files)) {
    stop("`local_files` must be an existing directory of FASTQ files.",
         call. = FALSE)
  }
  invisible(local_files)
}

# Check the `layout` of local reads files. RGI always gives a single reads
# file to KMA as interleaved pairs, so warn if the reads are not (`aligner`
# is NULL if RGI is not used).
check_layout <- function(layout, aligner = NULL) {
  layouts <- c("paired", "interleaved", "single")
  if (!is.character(layout) || length(layout) != 1 ||
      !layout %in% layouts) {
    stop("`layout` must be \"paired\", \"interleaved\" or \"single\".",
         call. = FALSE)
  }
  if (layout == "single" && "kma" %in% aligner) {
    warning("RGI gives a single reads file to KMA as interleaved pairs, so ",
            "with `layout = \"single\"` neighbouring reads are treated as ",
            "pairs, which can change a few genes' results (see ?rgi_local).",
            call. = FALSE)
  }
  invisible(layout)
}

# Check the `read_labels` that mark R1 and R2 files.
check_read_labels <- function(read_labels) {
  if (!is.character(read_labels) || length(read_labels) != 2 ||
      anyNA(read_labels) || any(!nzchar(read_labels)) ||
      any(grepl("[/\\\\]", read_labels)) ||
      read_labels[[1]] == read_labels[[2]]) {
    stop("`read_labels` must be two different strings, the labels of R1 and ",
         "R2 files, e.g. c(\"_R1\", \"_R2\") or c(\"_1\", \"_2\").",
         call. = FALSE)
  }
  if (any(grepl("\\.f(ast)?q(\\.gz)?$", read_labels))) {
    stop("`read_labels` must not include the FASTQ file ending, e.g. ",
         "c(\"_1\", \"_2\"), not c(\"_1.fastq.gz\", \"_2.fastq.gz\").",
         call. = FALSE)
  }
  invisible(read_labels)
}

# Find each specimen's paired read files in `local_files`, as lv2sra does:
# files are recognized by their read label ("_R1" or "_R2" by default, e.g.
# S-01_S294_R1_001.fastq.gz), and a file belongs to a specimen when the text
# before the label is the specimen ID, alone or followed by "_" and
# anything else, so specimen S-1 does not claim the files of S-10. Each file
# stem goes to its longest matching ID. Returns a data frame with columns
# specimen_id, r1 and r2 (full paths, NA if not found).
#
# With any other `layout`, each specimen has one reads file, matched in the
# same way by its name without the FASTQ ending; files with either of the
# `read_labels` are ignored. Its path is in r1, and r2 is always NA.
match_local_reads <- function(ids, local_files, layout = "paired",
                              read_labels = c("_R1", "_R2")) {
  paired <- layout == "paired"
  ending <- "\\.f(ast)?q(\\.gz)?$"
  # the labels are literal text, not regular expressions
  labels <- gsub("([][{}()+*^$|?.\\\\])", "\\\\\\1", read_labels)
  pair_pattern <- paste0("(", labels[[1]], "|", labels[[2]], ")(_001)?",
                         ending)
  pattern <- if (paired) pair_pattern else ending
  fq_files <- list.files(local_files, pattern = pattern)
  if (paired) {
    label_end <- substring(fq_files, regexpr(pair_pattern, fq_files))
    is_r1 <- grepl(paste0("^", labels[[1]], "(_001)?", ending), label_end)
    fq_read <- ifelse(is_r1, "1", "2")
  } else {
    fq_files <- fq_files[!grepl(pair_pattern, fq_files)]
    fq_read <- rep("1", length(fq_files))
  }
  fq_stem <- sub(pattern, "", fq_files)
  fq_samples <- unique(fq_stem)

  stem_sample <- vapply(fq_samples, function(stem) {
    hits <- ids[stem == ids | startsWith(stem, paste0(ids, "_"))]
    if (length(hits)) hits[which.max(nchar(hits))] else NA_character_
  }, character(1), USE.NAMES = FALSE)

  stem_reads <- function(read) {
    idx <- fq_read == read
    fq_files[idx][match(fq_samples, fq_stem[idx])]
  }
  stem_r1 <- stem_reads("1")
  stem_r2 <- stem_reads("2")

  # take R1 and R2 from the same stem, preferring a complete pair and then
  # the shortest stem (an exact match to the specimen ID comes first)
  stem_complete <- !is.na(stem_r1) & (!paired | !is.na(stem_r2))
  stem_order <- order(!stem_complete, nchar(fq_samples))
  chosen <- stem_order[match(ids, stem_sample[stem_order])]
  r1 <- stem_r1[chosen]
  r2 <- stem_r2[chosen]

  complete <- stem_sample[stem_complete & !is.na(stem_sample)]
  multi <- unique(complete[duplicated(complete)])
  if (length(multi)) {
    warning(length(multi), " specimen(s) match more than one ",
            if (paired) "pair of FASTQ files" else "FASTQ file",
            " in ", local_files, "; only one ", if (paired) "pair ",
            "is used for each: ",
            paste(utils::head(multi, 10), collapse = ", "),
            if (length(multi) > 10) ", ..." else "", call. = FALSE)
  }

  count_pct <- function(found) {
    sprintf("%d of %d (%.1f%%)", sum(found), length(found),
            if (length(found)) 100 * mean(found) else 0)
  }
  message("Specimen matches with ", local_files, ":\n",
          "  specimens with files found: ", count_pct(ids %in% stem_sample),
          "\n",
          "  file stems matching a specimen: ", count_pct(!is.na(stem_sample)))

  full <- function(f) ifelse(is.na(f), NA_character_,
                             file.path(local_files, f))
  pairs <- data.frame(specimen_id = ids, r1 = full(r1), r2 = full(r2),
                      stringsAsFactors = FALSE)
  incomplete <- is.na(pairs$r1) | (paired & is.na(pairs$r2))
  if (any(incomplete)) {
    warning(sum(incomplete), " specimen(s) lack ",
            if (paired) "an R1 and/or R2 file" else "a reads file", " in ",
            local_files, " and will be marked failed: ",
            paste(utils::head(ids[incomplete], 10), collapse = ", "),
            if (sum(incomplete) > 10) ", ..." else "",
            if (paired) paste0(". R1 and R2 files were looked for by the ",
                               "labels \"", read_labels[[1]], "\" and \"",
                               read_labels[[2]],
                               "\"; set `read_labels` if yours differ."),
            call. = FALSE)
  }
  pairs
}
