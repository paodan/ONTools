#' Convert gene-editing workbooks to reference FASTA files
#'
#' `parse_editing_table()` reads the reference worksheet from one or more
#' gene-editing submission workbooks and writes one FASTA file per project.
#' Each input workbook must be named with its project or analysis-group ID.
#'
#' @param named_files A named character vector or named list of Excel workbook
#'   paths. Names are used as output subdirectory names and as names of the
#'   returned vector.
#' @param ref_sheet Worksheet name or one-based worksheet position containing
#'   reference names and sequences.
#' @param ref_path Optional shared output root. If `NULL`, each workbook is
#'   written below a `reference` directory beside that workbook.
#' @param name_column,sequence_column Column names or one-based column positions
#'   containing reference names and DNA sequences.
#' @param output_file FASTA file name created inside each project directory.
#' @param overwrite Logical. If `FALSE`, stop when an output FASTA already
#'   exists.
#'
#' @return A named character vector containing the normalized FASTA paths.
#'
#' @details
#' Rows with a missing or blank reference name or sequence are ignored. All
#' whitespace is removed from sequences and sequences are converted to upper
#' case. Duplicate reference names within a workbook are rejected because they
#' make downstream variant results ambiguous.
#'
#' @examples
#' \dontrun{
#' reference_files <- parse_editing_table(
#'   c(
#'     PM202611072NS = "SM-PM202611072NS-gene-editing.xlsx",
#'     PM202611073NS = "SM-PM202611073NS-gene-editing.xlsx"
#'   ),
#'   ref_path = "run01/results/reference"
#' )
#' }
#'
#' @export
parse_editing_table <- function(named_files,
                                ref_sheet = "2_参考序列",
                                ref_path = NULL,
                                name_column = 2L,
                                sequence_column = 3L,
                                output_file = "ref_seq.fa",
                                overwrite = TRUE) {
  if (is.list(named_files) && !is.data.frame(named_files)) {
    if (!all(vapply(named_files, is.character, logical(1))) ||
        !all(lengths(named_files) == 1L)) {
      stop("`named_files` list elements must each be one file path.",
           call. = FALSE)
    }
    file_names <- names(named_files)
    named_files <- unlist(named_files, use.names = FALSE)
    names(named_files) <- file_names
  }

  if (!is.character(named_files) || length(named_files) < 1L ||
      anyNA(named_files) || any(!nzchar(named_files))) {
    stop("`named_files` must be a non-empty named vector of file paths.",
         call. = FALSE)
  }

  project_ids <- names(named_files)
  if (is.null(project_ids) || anyNA(project_ids) || any(!nzchar(project_ids))) {
    stop("Every element of `named_files` must have a non-empty name.",
         call. = FALSE)
  }
  if (anyDuplicated(project_ids)) {
    stop("Names in `named_files` must be unique.", call. = FALSE)
  }
  unsafe_ids <- project_ids %in% c(".", "..") |
    grepl("[/\\\\]", project_ids)
  if (any(unsafe_ids)) {
    stop(
      "Names in `named_files` must be directory names without `/` or `\\`: ",
      project_ids[which(unsafe_ids)[1L]],
      call. = FALSE
    )
  }

  if (!is.character(ref_sheet) && !is.numeric(ref_sheet)) {
    stop("`ref_sheet` must be one worksheet name or position.", call. = FALSE)
  }
  if (length(ref_sheet) != 1L || is.na(ref_sheet)) {
    stop("`ref_sheet` must be one worksheet name or position.", call. = FALSE)
  }
  if (is.character(ref_sheet) && !nzchar(ref_sheet)) {
    stop("`ref_sheet` must not be empty.", call. = FALSE)
  }
  if (is.numeric(ref_sheet) &&
      (!is.finite(ref_sheet) || ref_sheet != as.integer(ref_sheet) ||
       ref_sheet < 1L)) {
    stop("Numeric `ref_sheet` must be a positive worksheet position.",
         call. = FALSE)
  }

  validate_editing_table_column(name_column, "name_column")
  validate_editing_table_column(sequence_column, "sequence_column")
  if (identical(name_column, sequence_column)) {
    stop("`name_column` and `sequence_column` must select different columns.",
         call. = FALSE)
  }
  check_scalar_character(output_file, "output_file")
  if (output_file %in% c(".", "..") || grepl("[/\\\\]", output_file)) {
    stop("`output_file` must be a file name, not a path.", call. = FALSE)
  }
  check_logical_scalar(overwrite, "overwrite")

  if (!is.null(ref_path)) {
    check_scalar_character(ref_path, "ref_path")
  }

  missing_files <- named_files[!file.exists(named_files)]
  if (length(missing_files) > 0L) {
    stop("Input workbook does not exist: ", missing_files[[1L]],
         call. = FALSE)
  }
  directories <- named_files[dir.exists(named_files)]
  if (length(directories) > 0L) {
    stop("Input must be an Excel workbook, not a directory: ",
         directories[[1L]], call. = FALSE)
  }
  extensions <- tolower(tools::file_ext(named_files))
  supported <- c("xlsx", "xlsm", "xltx", "xltm", "xls")
  if (any(!extensions %in% supported)) {
    bad <- which(!extensions %in% supported)[1L]
    stop("Unsupported workbook extension: ", named_files[[bad]],
         call. = FALSE)
  }

  named_files <- normalizePath(named_files, mustWork = TRUE)
  names(named_files) <- project_ids
  shared_ref_path <- if (is.null(ref_path)) {
    NULL
  } else {
    normalizePath(ref_path, mustWork = FALSE)
  }

  references <- vector("list", length(named_files))
  names(references) <- project_ids
  output_paths <- character(length(named_files))
  names(output_paths) <- project_ids

  for (project_id in project_ids) {
    workbook <- named_files[[project_id]]
    available_sheets <- readxl::excel_sheets(workbook)
    if (is.character(ref_sheet) && !ref_sheet %in% available_sheets) {
      stop(
        "Workbook for `", project_id, "` does not contain worksheet `",
        ref_sheet, "`: ", workbook,
        call. = FALSE
      )
    }
    if (is.numeric(ref_sheet) && ref_sheet > length(available_sheets)) {
      stop(
        "Workbook for `", project_id, "` has only ",
        length(available_sheets), " worksheet(s); `ref_sheet` is ",
        ref_sheet, ".",
        call. = FALSE
      )
    }

    table <- suppressMessages(readxl::read_excel(
      workbook,
      sheet = ref_sheet,
      col_types = "text",
      .name_repair = "minimal"
    ))
    table <- as.data.frame(table, stringsAsFactors = FALSE,
                           check.names = FALSE)
    name_index <- resolve_editing_table_column(table, name_column,
                                               "name_column", project_id)
    sequence_index <- resolve_editing_table_column(
      table, sequence_column, "sequence_column", project_id
    )

    reference_names <- trimws(table[[name_index]])
    sequences <- toupper(gsub("[[:space:]]+", "", table[[sequence_index]]))
    keep <- !is.na(reference_names) & nzchar(reference_names) &
      !is.na(sequences) & nzchar(sequences)
    reference_names <- reference_names[keep]
    sequences <- sequences[keep]

    if (length(sequences) < 1L) {
      stop("No non-empty reference names and sequences found for `",
           project_id, "`.", call. = FALSE)
    }
    if (anyDuplicated(reference_names)) {
      duplicated_name <- reference_names[duplicated(reference_names)][1L]
      stop("Duplicated reference name `", duplicated_name, "` in project `",
           project_id, "`.", call. = FALSE)
    }

    references[[project_id]] <- tryCatch(
      Biostrings::DNAStringSet(stats::setNames(sequences, reference_names)),
      error = function(error) {
        stop(
          "Invalid DNA sequence in project `", project_id, "`: ",
          conditionMessage(error),
          call. = FALSE
        )
      }
    )
    project_ref_root <- if (is.null(shared_ref_path)) {
      file.path(dirname(workbook), "reference")
    } else {
      shared_ref_path
    }
    output_paths[[project_id]] <- file.path(
      project_ref_root, project_id, output_file
    )
  }

  existing <- output_paths[file.exists(output_paths)]
  if (length(existing) > 0L && !isTRUE(overwrite)) {
    stop("Output FASTA already exists; use `overwrite = TRUE` to replace it: ",
         existing[[1L]], call. = FALSE)
  }

  for (project_id in project_ids) {
    output <- output_paths[[project_id]]
    dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
    Biostrings::writeXStringSet(references[[project_id]], filepath = output)
    output_paths[[project_id]] <- normalizePath(output, mustWork = TRUE)
  }

  output_paths
}

validate_editing_table_column <- function(column, argument) {
  valid_name <- is.character(column) && length(column) == 1L &&
    !is.na(column) && nzchar(column)
  valid_position <- is.numeric(column) && length(column) == 1L &&
    !is.na(column) && is.finite(column) &&
    column == as.integer(column) && column >= 1L
  if (!valid_name && !valid_position) {
    stop("`", argument, "` must be one column name or positive position.",
         call. = FALSE)
  }
  invisible(column)
}

resolve_editing_table_column <- function(table, column, argument, project_id) {
  if (is.character(column)) {
    matches <- which(names(table) == column)
    if (length(matches) != 1L) {
      stop("`", argument, "` column `", column,
           "` was not found exactly once for project `", project_id, "`.",
           call. = FALSE)
    }
    return(matches)
  }
  column <- as.integer(column)
  if (column > ncol(table)) {
    stop("`", argument, "` selects column ", column, " but project `",
         project_id, "` has only ", ncol(table), " column(s).",
         call. = FALSE)
  }
  column
}
