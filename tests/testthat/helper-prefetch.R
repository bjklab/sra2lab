# For the mocked run_conda() of the *_runs() tests: a `prefetch` call
# "downloads" the run as an empty .sra file in its own folder (returning 0,
# or 1 for runs in `fail`), and anything else returns NULL so the mock
# handles it.
mock_prefetch_call <- function(args, fail = character()) {
  if (!"prefetch" %in% args) return(NULL)
  run <- args[length(args)]
  if (run %in% fail) return(1L)
  run_dir <- file.path(args[match("--output-directory", args) + 1], run)
  dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
  file.create(file.path(run_dir, paste0(run, ".sra")))
  0L
}
