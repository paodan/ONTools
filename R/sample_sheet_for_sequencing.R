#' Create a sequencing sample sheet from a gene-editing workbook
#'
#' `sample_sheet_for_sequencing()` combines the `2_metadata` block from an
#' ONTools gene-editing workbook with the single-row sequencing metadata
#' produced by an upstream run. The result is a MinKNOW/Dorado-compatible CSV
#' containing one row per submitted sample.
#'
#' The function converts trailing numeric barcode identifiers to the naming
#' convention used by ONTools. For example, `YS_NB-01` becomes `barcode01`,
#' while an identifier that is already `barcode01` is left unchanged.
#'
#' @param sample_info_sheet Path to the gene-editing Excel workbook. Its
#'   `2_metadata` worksheet must contain `Test_Number` and `Barcode_ID`
#'   columns.
#' @param path Directory containing the automatically generated sequencing
#'   sample-sheet CSV. When `auto_sheet` is `NULL`, exactly one file matching
#'   `^sample_sheet_.*[.]csv$` must be found in this directory.
#' @param auto_sheet Path to the automatically generated sequencing metadata
#'   CSV. The file must contain exactly one row and the columns
#'   `position_id`, `flow_cell_id`, `sample_id`, `experiment_id`, and
#'   `flow_cell_product_code`.
#' @param out_name Output CSV path. Defaults to a file named
#'   `sample_sheet_<basename(path)>.csv` beside `sample_info_sheet`.
#' @param kit Sequencing kit name written to every output row. Defaults to
#'   `"YS-NB576"`.
#' @param return_table Logical. If `TRUE`, return the generated data frame;
#'   otherwise return the output CSV path. Defaults to `FALSE`.
#'
#' @return A data frame when `return_table = TRUE`; otherwise, the normalized
#'   output CSV path as a character string.
#'
#' @examplesIf requireNamespace("openxlsx", quietly = TRUE)
#' # `sample_info_sheet` and `auto_sheet` are existing files in this example.
#' \dontrun{
#' result <- sample_sheet_for_sequencing(
#'   sample_info_sheet = "gene_editing_submission.xlsx",
#'   path = "sequencing_metadata",
#'   auto_sheet = "sequencing_metadata/sample_sheet_run01.csv"
#' )
#' }
#'
#' @export
sample_sheet_for_sequencing <- function(
    sample_info_sheet,
    path,
    auto_sheet = NULL,
    out_name = NULL,
    kit = "YS-NB576",
    return_table = FALSE) {
  check_file_arg(sample_info_sheet, "sample_info_sheet")
  check_dir_arg(path, "path")
  check_logical_scalar(return_table, "return_table")
  check_scalar_character(kit, "kit")

  if (is.null(auto_sheet)) {
    auto_sheet <- list.files(
      path,
      pattern = "^sample_sheet_.*[.]csv$",
      full.names = TRUE,
      ignore.case = TRUE
    )
  }
  if (length(auto_sheet) != 1L || !file.exists(auto_sheet)) {
    stop(
      "`auto_sheet` must point to exactly one existing CSV file.",
      call. = FALSE
    )
  }
  auto_sheet <- normalizePath(auto_sheet, mustWork = TRUE)

  if (is.null(out_name)) {
    out_name <- file.path(
      dirname(sample_info_sheet),
      paste0("sample_sheet_", basename(path), ".csv")
    )
  }
  check_scalar_character(out_name, "out_name")
  out_name <- normalizePath(out_name, mustWork = FALSE)
  dir.create(dirname(out_name), recursive = TRUE, showWarnings = FALSE)

  auto_sheet_df <- utils::read.csv(
    auto_sheet,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  if (nrow(auto_sheet_df) != 1L) {
    stop("`auto_sheet` must contain exactly one row.", call. = FALSE)
  }

  required_auto_columns <- c(
    "position_id",
    "flow_cell_id",
    "sample_id",
    "experiment_id",
    "flow_cell_product_code"
  )
  missing_columns <- setdiff(required_auto_columns, colnames(auto_sheet_df))
  if (length(missing_columns) > 0L) {
    stop(
      "`auto_sheet` is missing columns: ",
      paste(missing_columns, collapse = ", "),
      call. = FALSE
    )
  }

  sample_info <- read_sample_info(
    sample_info_sheet,
    sheets = "2_metadata",
    include_images = TRUE
  )
  metadata <- sample_info[["2_metadata"]][["data"]]
  if (is.null(metadata) || nrow(metadata) == 0L) {
    stop(
      "No sample records were found in sheet `2_metadata`.",
      call. = FALSE
    )
  }
  required_metadata_columns <- c("Test_Number", "Barcode_ID")
  missing_columns <- setdiff(required_metadata_columns, colnames(metadata))
  if (length(missing_columns) > 0L) {
    stop(
      "`sample_info_sheet` is missing columns: ",
      paste(missing_columns, collapse = ", "),
      call. = FALSE
    )
  }

  barcode_id <- trimws(as.character(metadata$Barcode_ID))
  valid_barcode <- !is.na(barcode_id) &
    nzchar(barcode_id) &
    grepl("[0-9]+$", barcode_id, perl = TRUE)
  if (any(!valid_barcode)) {
    bad_rows <- which(!valid_barcode)
    stop(
      "Some `Barcode_ID` values do not end with digits (rows: ",
      paste(bad_rows, collapse = ", "), ").",
      call. = FALSE
    )
  }
  barcode <- sub(
    "^.*?([0-9]+)$",
    "barcode\\1",
    barcode_id,
    perl = TRUE
  )

  num <- nrow(metadata)
  res <- data.frame(
    position_id = rep(auto_sheet_df$position_id[[1L]], num),
    flow_cell_id = rep(auto_sheet_df$flow_cell_id[[1L]], num),
    sample_id = rep(auto_sheet_df$sample_id[[1L]], num),
    experiment_id = rep(auto_sheet_df$experiment_id[[1L]], num),
    flow_cell_product_code = rep(
      auto_sheet_df$flow_cell_product_code[[1L]], num
    ),
    kit = rep(kit, num),
    alias = metadata$Test_Number,
    type = rep("test_sample", num),
    barcode = barcode,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  utils::write.csv(res, file = out_name, quote = FALSE, row.names = FALSE)
  if (isTRUE(return_table)) res else out_name
}
