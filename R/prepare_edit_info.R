#' Prepare project-specific gene-editing information
#'
#' `prepare_edit_info()` reads one gene-editing workbook per project, writes a
#' separate reference FASTA for every project, supplements missing barcode
#' values from the master sample information, and creates the standardized
#' tables required by [make_gene_editing_delivery()].
#'
#' @param edit_info_file Named character vector or named list of gene-editing
#'   Excel files. Every name must be the corresponding `Project_ID`. Each file
#'   is parsed independently and its reference sequences are used only for that
#'   project.
#' @param sample_info Master sample information. Supply either the list returned
#'   by [prepare_sample_info()] or a data frame containing `Project_ID`,
#'   `Sample_ID`, and the column selected by `barcode_column`.
#' @param result_path Root directory for analysis results. Project paths are
#'   constructed as `result_path/<Project_ID>` and project reference FASTA files
#'   are written below `result_path/reference/<Project_ID>`.
#' @param delivery_path Root directory for delivery results. Each project uses
#'   `delivery_path/<Project_ID>`.
#' @param barcode_column Source column used to obtain barcode information.
#'   Choose `"barcode"` or `"Test_number"`. Missing values in the gene-editing
#'   sample sheet are filled from `sample_info` by matching `Sample_ID`.
#'   Values are preserved exactly. This supports `NS` Test numbers as the
#'   primary identifier while retaining legacy `barcodeNNN` values.
#' @param sample_key_pattern Regular expression used to validate values obtained
#'   from `barcode_column`.
#' @param sample_sheet Worksheet containing the gene-editing sample table.
#' @param ref_sheet Worksheet containing project reference names and sequences.
#' @param sample_skip Number of rows skipped before reading the header of
#'   `sample_sheet`.
#' @param ref_name_column,ref_sequence_column Column names or one-based column
#'   positions passed to [parse_editing_table()].
#' @param ref_sanitized_file Name of the workflow-sanitized reference FASTA
#'   expected below each project result directory.
#' @param overwrite_reference Logical. Replace existing project reference FASTA
#'   files.
#'
#' @return A list with:
#'   \describe{
#'     \item{`ref_file`}{A named character vector containing one reference
#'       FASTA path per project.}
#'     \item{`sampleInfo_edit`}{A named list containing one standardized
#'       gene-editing sample table per project.}
#'   }
#'
#' @details
#' The function expects either canonical sample-sheet column names or the
#' standard SOP layout. If the required columns are not already present, the
#' first 11 columns are interpreted in this order: `index`, `Sample_ID`,
#' `sample_type`, `Reference_name`, `Expected_Size_bp`, `primer_F`, `primer_R`,
#' `Reference_Region_Start`, `Reference_Region_End`, `depth`, and `note`.
#'
#' Before returning, every `Reference_name` in a project's sample table is
#' checked against that same project's FASTA. A reference from another project
#' therefore cannot silently satisfy the check. Barcode lookup is also checked
#' for one-to-one `Sample_ID` mapping to prevent a join from duplicating rows.
#'
#' This function constructs standard paths but does not require BAM files or the
#' sanitized workflow reference to exist yet. Those files are produced by the
#' upstream variant workflow.
#'
#' @examples
#' \dontrun{
#' prepared_samples <- prepare_sample_info("run01/metadata/sample_info.xlsx")
#'
#' editing <- prepare_edit_info(
#'   edit_info_file = c(
#'     PM202611001NS = "PM202611001NS-editing.xlsx",
#'     PM202611002NS = "PM202611002NS-editing.xlsx"
#'   ),
#'   sample_info = prepared_samples,
#'   result_path = "run01/results/gene_editing",
#'   delivery_path = "run01/delivery",
#'   barcode_column = "Test_number"
#' )
#'
#' editing$ref_file[["PM202611001NS"]]
#' editing$sampleInfo_edit[["PM202611001NS"]]
#' }
#'
#' @seealso [prepare_sample_info()], [parse_editing_table()],
#'   [standard_sample_info_gene_editing()]
#' @encoding UTF-8
#' @export
prepare_edit_info <- function(
    edit_info_file,
    sample_info,
    result_path,
    delivery_path,
    barcode_column = c("Test_number", "barcode"),
    sample_key_pattern = "^(NS[0-9]+|barcode[0-9]+)$",
    sample_sheet = "1_送样表",
    ref_sheet = "2_参考序列",
    sample_skip = 1L,
    ref_name_column = 2L,
    ref_sequence_column = 3L,
    ref_sanitized_file = "reference_sanitized_seqIDs.fasta",
    overwrite_reference = TRUE) {
  barcode_column <- match.arg(barcode_column)
  check_scalar_character(result_path, "result_path")
  check_scalar_character(delivery_path, "delivery_path")
  check_scalar_character(sample_key_pattern, "sample_key_pattern")
  check_scalar_character(sample_sheet, "sample_sheet")
  check_scalar_character(ref_sheet, "ref_sheet")
  check_scalar_character(ref_sanitized_file, "ref_sanitized_file")
  check_logical_scalar(overwrite_reference, "overwrite_reference")
  if (!is.numeric(sample_skip) || length(sample_skip) != 1L ||
      is.na(sample_skip) || !is.finite(sample_skip) ||
      sample_skip < 0 || sample_skip != as.integer(sample_skip)) {
    stop("`sample_skip` must be one non-negative whole number.",
         call. = FALSE)
  }

  edit_info_file <- validate_prepare_edit_files(edit_info_file)
  project_ids <- names(edit_info_file)
  for (project_id in project_ids) {
    sheets <- readxl::excel_sheets(edit_info_file[[project_id]])
    missing_sheets <- setdiff(c(sample_sheet, ref_sheet), sheets)
    if (length(missing_sheets) > 0L) {
      stop(
        "Gene-editing workbook for project `", project_id,
        "` is missing worksheet(s): ", paste(missing_sheets, collapse = ", "),
        ". File: ", edit_info_file[[project_id]],
        call. = FALSE
      )
    }
  }

  reference_root <- file.path(result_path, "reference")
  ref_file <- parse_editing_table(
    named_files = edit_info_file,
    ref_sheet = ref_sheet,
    ref_path = reference_root,
    name_column = ref_name_column,
    sequence_column = ref_sequence_column,
    overwrite = overwrite_reference
  )

  master <- combine_prepare_edit_sample_info(sample_info)
  standard_names <- c(
    "index", "Sample_ID", "sample_type", "Reference_name",
    "Expected_Size_bp", "primer_F", "primer_R",
    "Reference_Region_Start", "Reference_Region_End", "depth", "note"
  )
  required_sample_columns <- c(
    "Sample_ID", "Reference_name",
    "Reference_Region_Start", "Reference_Region_End"
  )
  sampleInfo_edit <- stats::setNames(vector("list", length(project_ids)),
                                     project_ids)

  for (project_id in project_ids) {
    sample_table <- suppressMessages(readxl::read_excel(
      edit_info_file[[project_id]],
      sheet = sample_sheet,
      skip = as.integer(sample_skip),
      col_types = "text",
      .name_repair = "minimal"
    ))
    sample_table <- as.data.frame(sample_table, stringsAsFactors = FALSE,
                                  check.names = FALSE)
    if (!all(required_sample_columns %in% names(sample_table))) {
      if (ncol(sample_table) < length(standard_names)) {
        stop(
          "Sample worksheet for project `", project_id,
          "` must contain the canonical columns or at least ",
          length(standard_names), " columns in the standard SOP order.",
          call. = FALSE
        )
      }
      names(sample_table)[seq_along(standard_names)] <- standard_names
    }

    missing_required <- setdiff(required_sample_columns, names(sample_table))
    if (length(missing_required) > 0L) {
      stop(
        "Sample worksheet for project `", project_id,
        "` is missing required column(s): ",
        paste(missing_required, collapse = ", "),
        call. = FALSE
      )
    }
    sample_table$Sample_ID <- trimws(as.character(sample_table$Sample_ID))
    if (anyNA(sample_table$Sample_ID) || any(!nzchar(sample_table$Sample_ID))) {
      stop("Project `", project_id,
           "` contains a missing or empty `Sample_ID`.", call. = FALSE)
    }

    project_master <- master[
      trimws(as.character(master$Project_ID)) == project_id,
      , drop = FALSE
    ]
    if (nrow(project_master) < 1L) {
      stop("No master sample-information rows were found for project `",
           project_id, "`.", call. = FALSE)
    }
    sample_table <- fill_prepare_edit_barcodes(
      sample_table = sample_table,
      project_master = project_master,
      source_column = barcode_column,
      sample_key_pattern = sample_key_pattern,
      project_id = project_id
    )

    sample_table$Reference_name <- trimws(
      as.character(sample_table$Reference_name)
    )
    project_references <- Biostrings::readDNAStringSet(ref_file[[project_id]])
    reference_names <- trimws(unlist(strsplit(
      sample_table$Reference_name,
      split = "\\|",
      fixed = FALSE
    ), use.names = FALSE))
    reference_names <- unique(reference_names[
      !is.na(reference_names) & nzchar(reference_names)
    ])
    missing_references <- setdiff(
      reference_names,
      names(project_references)
    )
    if (length(missing_references) > 0L) {
      stop(
        "Project `", project_id,
        "` uses reference name(s) not found in its own reference worksheet: ",
        paste(missing_references, collapse = ", "),
        call. = FALSE
      )
    }

    result_path_root <- file.path(result_path, project_id)
    delivery_path_root <- file.path(delivery_path, project_id)
    sampleInfo_edit[[project_id]] <- standard_sample_info_gene_editing(
      sample_info = sample_table,
      input_path_root = result_path_root,
      delivery_path_root = delivery_path_root,
      delivery_folder = "gene_editing_delivery",
      work_path = file.path(result_path_root, "work"),
      sample_id_column = "Sample_ID",
      barcode_column = "sample_key",
      ref_name_column = "Reference_name",
      ref_region_start_column = "Reference_Region_Start",
      ref_region_end_column = "Reference_Region_End",
      ref_sanitized_file = ref_sanitized_file
    )
  }

  list(ref_file = ref_file, sampleInfo_edit = sampleInfo_edit)
}

validate_prepare_edit_files <- function(edit_info_file) {
  if (is.list(edit_info_file) && !is.data.frame(edit_info_file)) {
    if (!all(vapply(edit_info_file, is.character, logical(1))) ||
        !all(lengths(edit_info_file) == 1L)) {
      stop("`edit_info_file` list elements must each be one file path.",
           call. = FALSE)
    }
    file_names <- names(edit_info_file)
    edit_info_file <- unlist(edit_info_file, use.names = FALSE)
    names(edit_info_file) <- file_names
  }
  if (!is.character(edit_info_file) || length(edit_info_file) < 1L ||
      anyNA(edit_info_file) || any(!nzchar(edit_info_file))) {
    stop("`edit_info_file` must be a non-empty named vector of file paths.",
         call. = FALSE)
  }
  project_ids <- names(edit_info_file)
  if (is.null(project_ids) || anyNA(project_ids) || any(!nzchar(project_ids))) {
    stop("Every `edit_info_file` must have a non-empty `Project_ID` name.",
         call. = FALSE)
  }
  if (anyDuplicated(project_ids)) {
    stop("Project names in `edit_info_file` must be unique.", call. = FALSE)
  }
  unsafe <- project_ids %in% c(".", "..") | grepl("[/\\\\]", project_ids)
  if (any(unsafe)) {
    stop("Project names must be safe directory names: ",
         project_ids[which(unsafe)[1L]], call. = FALSE)
  }
  missing_files <- edit_info_file[!file.exists(edit_info_file)]
  if (length(missing_files) > 0L) {
    stop("Gene-editing workbook does not exist: ", missing_files[[1L]],
         call. = FALSE)
  }
  directories <- edit_info_file[dir.exists(edit_info_file)]
  if (length(directories) > 0L) {
    stop("Gene-editing input must be a workbook, not a directory: ",
         directories[[1L]], call. = FALSE)
  }
  edit_info_file <- normalizePath(edit_info_file, mustWork = TRUE)
  names(edit_info_file) <- project_ids
  edit_info_file
}

combine_prepare_edit_sample_info <- function(sample_info) {
  if (is.data.frame(sample_info)) {
    master <- sample_info
  } else if (is.list(sample_info) && is.list(sample_info$data) &&
             length(sample_info$data) > 0L &&
             all(vapply(sample_info$data, is.data.frame, logical(1)))) {
    master <- do.call(rbind, unname(sample_info$data))
    rownames(master) <- NULL
  } else {
    stop("`sample_info` must be a data frame or the result of ",
         "`prepare_sample_info()`.", call. = FALSE)
  }
  required <- c("Project_ID", "Sample_ID")
  missing <- setdiff(required, names(master))
  if (length(missing) > 0L) {
    stop("`sample_info` is missing required column(s): ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  master
}

fill_prepare_edit_barcodes <- function(sample_table, project_master,
                                       source_column, sample_key_pattern,
                                       project_id) {
  if (!source_column %in% names(sample_table)) {
    sample_table[[source_column]] <- NA_character_
  }
  source_values <- trimws(as.character(sample_table[[source_column]]))
  missing_source <- is.na(source_values) | !nzchar(source_values)

  if (any(missing_source)) {
    if (!source_column %in% names(project_master)) {
      stop("Neither the gene-editing sheet nor the master sample information ",
           "provides `", source_column, "` for project `", project_id, "`.",
           call. = FALSE)
    }
    lookup <- unique(data.frame(
      Sample_ID = trimws(as.character(project_master$Sample_ID)),
      value = trimws(as.character(project_master[[source_column]])),
      stringsAsFactors = FALSE
    ))
    lookup <- lookup[!is.na(lookup$Sample_ID) & nzchar(lookup$Sample_ID) &
                       !is.na(lookup$value) & nzchar(lookup$value), , drop = FALSE]
    duplicated_ids <- unique(lookup$Sample_ID[duplicated(lookup$Sample_ID)])
    if (length(duplicated_ids) > 0L) {
      stop("Project `", project_id,
           "` maps a Sample_ID to multiple `", source_column, "` values: ",
           paste(duplicated_ids, collapse = ", "), call. = FALSE)
    }
    matched <- match(sample_table$Sample_ID[missing_source], lookup$Sample_ID)
    source_values[missing_source] <- lookup$value[matched]
  }

  still_missing <- is.na(source_values) | !nzchar(source_values)
  if (any(still_missing)) {
    stop("No `", source_column, "` could be found for project `", project_id,
         "`, sample(s): ",
         paste(sample_table$Sample_ID[still_missing], collapse = ", "),
         call. = FALSE)
  }
  sample_table[[source_column]] <- source_values
  invalid <- !grepl(sample_key_pattern, source_values, perl = TRUE)
  if (any(invalid)) {
    stop("Unrecognized `", source_column, "` value for project `", project_id,
         "`: ", paste(unique(source_values[invalid]), collapse = ", "),
         ". Expected pattern: ", sample_key_pattern, call. = FALSE)
  }
  sample_table$sample_key <- source_values
  sample_table
}
