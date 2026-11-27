#' Get SRA run metadata for a BioProject
#'
#' Queries NCBI for every SRA run in a BioProject and returns one row per run
#' (SRR, ERR or DRR accession), together with its experiment, library and
#' sample metadata. The query runs [EDirect](https://www.ncbi.nlm.nih.gov/books/NBK179288/)
#' inside the conda environment created by [setup_conda_sra()]:
#'
#' \preformatted{esearch -db sra -query <bioproject> | efetch -format xml}
#'
#' The columns are:
#' \describe{
#'   \item{Run}{`run_accession`, `run_alias`, `spots`, `bases`, `size`
#'     (bytes) and `published`.}
#'   \item{Experiment}{`experiment_accession`, `experiment_title` (the SRA
#'     metadata `title`), `library_name` (the SRA metadata `library_ID`),
#'     `library_strategy`, `library_source`, `library_selection`,
#'     `library_layout`, `platform` and `instrument_model`.}
#'   \item{Study}{`study_accession`, `bioproject` and `study_title`.}
#'   \item{Sample}{`sample_accession`, `biosample`, `organism` and
#'     `taxon_id`.}
#'   \item{BioSample attributes}{one column for each attribute given at
#'     BioSample submission, named as NCBI stores it, for example
#'     `sample_name`, `sample_title`, `host`, `isolation_source`,
#'     `collection_date`, `geo_loc_name`, `lat_lon` and `host_subject_id`.
#'     Samples without a given attribute get `NA`. An attribute whose name
#'     matches one of the columns above gets the suffix `_attribute`.}
#' }
#' All columns are character, except `spots`, `bases` and `size`, which are
#' numeric.
#'
#' NCBI limits requests without an API key to 3 per second. EDirect uses the
#' key in the `NCBI_API_KEY` environment variable when it is set, which helps
#' with large BioProjects.
#'
#' @param bioproject BioProject accession, e.g. `"PRJNA123456"` (`PRJNA`,
#'   `PRJEB` and `PRJDB` accessions are accepted).
#' @param env_name Name of the conda environment that has EDirect installed.
#'
#' @return A tibble with one row per SRA run. If the BioProject has no SRA
#'   runs, a tibble with no rows is returned with a warning.
#' @seealso [setup_conda_sra()] to create the environment.
#' @export
#' @examples
#' \dontrun{
#' runs <- get_bioproject_runs("PRJNA123456")
#' runs[, c("run_accession", "sample_name", "collection_date")]
#' }
get_bioproject_runs <- function(bioproject, env_name = "sra_env") {
  if (!is.character(bioproject) || length(bioproject) != 1 ||
      !grepl("^PRJ[A-Z]{2}[0-9]+$", bioproject)) {
    stop("`bioproject` must be a single BioProject accession, ",
         "e.g. \"PRJNA123456\".", call. = FALSE)
  }
  if (!conda_env_exists(env_name)) {
    stop("Conda environment '", env_name, "' does not exist. ",
         "Create it with setup_conda_sra().", call. = FALSE)
  }

  xml_file <- tempfile(fileext = ".xml")
  on.exit(unlink(xml_file), add = TRUE)

  # The accession is passed to the shell as $1, not pasted into the command.
  # esearch reads stdin whenever it is not a terminal (to accept piped EDirect
  # results), so it would hang waiting on R's stdin; give it /dev/null.
  script <- paste(
    "command -v esearch >/dev/null 2>&1 || exit 127;",
    "esearch -db sra -query \"$1\" </dev/null | efetch -format xml"
  )
  message("Querying NCBI SRA for ", bioproject, " ...")
  status <- run_conda(
    c("run", "--no-capture-output", "-n", env_name,
      "sh", "-c", script, "sh", bioproject),
    stdout = xml_file
  )
  if (identical(as.integer(status), 127L)) {
    stop("EDirect (esearch) is not installed in conda environment '",
         env_name, "'. Recreate it with ",
         "setup_conda_sra(overwrite = TRUE), which installs entrez-direct.",
         call. = FALSE)
  }
  if (status != 0) {
    stop("The esearch/efetch query for ", bioproject, " failed (exit status ",
         status, ").", call. = FALSE)
  }

  runs <- parse_sra_xml(xml_file)
  if (nrow(runs) == 0) {
    warning("No SRA runs found for BioProject ", bioproject, ".",
            call. = FALSE)
  }
  runs
}

# Internal helpers ---------------------------------------------------------

# Parse an EXPERIMENT_PACKAGE_SET (efetch -db sra -format xml) into a tibble
# with one row per RUN.
parse_sra_xml <- function(path) {
  lines <- if (file.exists(path)) readLines(path, warn = FALSE) else character()
  if (!any(nzchar(trimws(lines)))) {
    return(tibble::as_tibble(fixed_sra_columns(character())))
  }
  doc <- xml2::read_xml(path)
  packages <- xml2::xml_find_all(doc, "//EXPERIMENT_PACKAGE")
  rows <- unlist(lapply(packages, parse_experiment_package), recursive = FALSE)
  if (length(rows) == 0) {
    return(tibble::as_tibble(fixed_sra_columns(character())))
  }

  cols <- unique(unlist(lapply(rows, names)))
  out <- lapply(cols, function(col) {
    vapply(rows, function(r) if (is.null(r[[col]])) NA_character_ else r[[col]],
           character(1))
  })
  names(out) <- cols
  for (col in c("spots", "bases", "size")) {
    out[[col]] <- as.numeric(out[[col]])
  }
  tibble::as_tibble(out)
}

# Column order for the fixed (non-attribute) fields.
fixed_sra_columns <- function(x) {
  cols <- c(
    "run_accession", "run_alias", "spots", "bases", "size", "published",
    "experiment_accession", "experiment_title", "library_name",
    "library_strategy", "library_source", "library_selection",
    "library_layout", "platform", "instrument_model",
    "study_accession", "bioproject", "study_title",
    "sample_accession", "biosample", "organism", "taxon_id"
  )
  out <- stats::setNames(rep(list(x), length(cols)), cols)
  out[c("spots", "bases", "size")] <- list(as.numeric(x))
  out
}

xml_value <- function(node, xpath) {
  found <- xml2::xml_find_first(node, xpath)
  if (inherits(found, "xml_missing")) return(NA_character_)
  value <- if (grepl("@[A-Za-z_]+$", xpath)) {
    xml2::xml_text(found)
  } else {
    trimws(xml2::xml_text(found))
  }
  if (identical(value, "")) NA_character_ else value
}

first_child_name <- function(node, xpath) {
  found <- xml2::xml_find_first(node, xpath)
  if (inherits(found, "xml_missing")) return(NA_character_)
  children <- xml2::xml_children(found)
  if (length(children) == 0) NA_character_ else xml2::xml_name(children[[1]])
}

parse_experiment_package <- function(pkg) {
  shared <- list(
    experiment_accession = xml_value(pkg, "./EXPERIMENT/@accession"),
    experiment_title = xml_value(pkg, "./EXPERIMENT/TITLE"),
    library_name = xml_value(pkg, ".//LIBRARY_DESCRIPTOR/LIBRARY_NAME"),
    library_strategy = xml_value(pkg, ".//LIBRARY_DESCRIPTOR/LIBRARY_STRATEGY"),
    library_source = xml_value(pkg, ".//LIBRARY_DESCRIPTOR/LIBRARY_SOURCE"),
    library_selection = xml_value(pkg, ".//LIBRARY_DESCRIPTOR/LIBRARY_SELECTION"),
    library_layout = first_child_name(pkg, ".//LIBRARY_DESCRIPTOR/LIBRARY_LAYOUT"),
    platform = first_child_name(pkg, "./EXPERIMENT/PLATFORM"),
    instrument_model = xml_value(pkg, "./EXPERIMENT/PLATFORM/*/INSTRUMENT_MODEL"),
    study_accession = xml_value(pkg, "./STUDY/@accession"),
    bioproject = xml_value(
      pkg, "./STUDY/IDENTIFIERS/EXTERNAL_ID[@namespace='BioProject']"
    ),
    study_title = xml_value(pkg, "./STUDY/DESCRIPTOR/STUDY_TITLE"),
    sample_accession = xml_value(pkg, "./SAMPLE/@accession"),
    biosample = xml_value(
      pkg, "./SAMPLE/IDENTIFIERS/EXTERNAL_ID[@namespace='BioSample']"
    ),
    organism = xml_value(pkg, "./SAMPLE/SAMPLE_NAME/SCIENTIFIC_NAME"),
    taxon_id = xml_value(pkg, "./SAMPLE/SAMPLE_NAME/TAXON_ID")
  )
  if (is.na(shared$bioproject)) {
    shared$bioproject <- xml_value(
      pkg, ".//STUDY_REF/IDENTIFIERS/EXTERNAL_ID[@namespace='BioProject']"
    )
  }

  attribute_nodes <- xml2::xml_find_all(
    pkg, "./SAMPLE/SAMPLE_ATTRIBUTES/SAMPLE_ATTRIBUTE"
  )
  attributes <- lapply(attribute_nodes, xml_value, xpath = "./VALUE")
  attribute_names <- vapply(attribute_nodes, xml_value, character(1),
                            xpath = "./TAG")
  keep <- !is.na(attribute_names) & !duplicated(attribute_names)
  attributes <- attributes[keep]
  attribute_names <- attribute_names[keep]

  runs <- xml2::xml_find_all(pkg, "./RUN_SET/RUN")
  lapply(runs, function(run) {
    row <- c(
      list(
        run_accession = xml_value(run, "./@accession"),
        run_alias = xml_value(run, "./@alias"),
        spots = xml_value(run, "./@total_spots"),
        bases = xml_value(run, "./@total_bases"),
        size = xml_value(run, "./@size"),
        published = xml_value(run, "./@published")
      ),
      shared
    )
    clash <- attribute_names %in% names(row)
    names(attributes) <- ifelse(clash, paste0(attribute_names, "_attribute"),
                                attribute_names)
    c(row, attributes)
  })
}
