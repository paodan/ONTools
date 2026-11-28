#' Prepare sample information for automatic ONT analysis
#'
#' `prepare_sample_info()` is a high-level wrapper around
#' [split_sample_info()]. It reads a master sample-information file, separates
#' samples into analysis groups, writes one CSV sample sheet per group, and
#' returns the group names together with the split data and file paths.
#'
#' By default, an analysis group is defined by the combination of project ID,
#' analysis type, and expected amplicon size. This keeps different workflows or
#' amplicon sizes from the same project in separate groups.
#'
#' @param file Path to an existing sample-information file. With the default
#'   `sheet = "2_metadata"`, the file is read as an Excel workbook. Set
#'   `sheet = NULL` to read a CSV file.
#' @param by Non-empty character vector naming the columns used to define an
#'   analysis group. The default is `c("Project_ID", "Analysis_Type",
#'   "Expected_Size_bp")`. The selected values are converted to path-safe text
#'   and joined with underscores to form the `Folders` value.
#' @param keep Character vector naming columns to retain in each returned and
#'   written group table. Columns not present in the input are ignored by
#'   [split_sample_info()]. The generated `Folders` column is always retained.
#' @param sheet Excel worksheet name. The default is `"2_metadata"`. Set to
#'   `NULL` to read `file` as CSV.
#' @param skip Number of rows to skip before the table header. When reading
#'   Excel and `skip = NULL`, [split_sample_info()] searches the first column
#'   for a `[data]` marker and treats the following row as the header. For CSV,
#'   `NULL` is equivalent to zero.
#' @param min_read_delta Non-negative number subtracted from
#'   `Expected_Size_bp` when a row has no `Min_Read_Length`. The calculated
#'   minimum is rounded and constrained to at least 1.
#' @param max_read_delta Non-negative number added to `Expected_Size_bp` when a
#'   row has no `Max_Read_Length`. The calculated maximum is rounded.
#' @param output_dir Directory in which one CSV sample sheet is written for
#'   every analysis group. By default, a `SampleInfo` directory is created next
#'   to `file`. Set to `NULL` to prepare the groups without writing CSV files.
#' @param na_on_size_error Logical. Passed to [split_sample_info()] and then
#'   [parse_size()]. If `TRUE`, an unparseable `Expected_Size_bp` leaves a
#'   derived read-length limit as `NA`. If `FALSE`, it causes an error.
#'
#' @return A list with three elements:
#'   \describe{
#'     \item{`data`}{A named list of data frames, one for each analysis group.}
#'     \item{`files`}{A named list of normalized CSV paths written for the
#'       groups. This is an empty list when `output_dir = NULL`.}
#'     \item{`folders`}{A character vector containing the unique `Folders`
#'       values in the order returned by [split_sample_info()]. These values
#'       also identify the elements of `data` and `files`.}
#'   }
#'
#' @details
#' This function performs preparation, not downstream sequence analysis. It
#' does not run basecalling, demultiplex reads, create FASTQ directories, or
#' start an analysis workflow. The returned `files` and `folders` are intended
#' to be passed to later workflow-dispatch functions.
#'
#' Existing non-missing `Min_Read_Length` and `Max_Read_Length` values are
#' preserved. Only missing limits are derived from `Expected_Size_bp`. Size
#' values may contain units understood by [parse_size()], such as `1000bp`,
#' `1.5kb`, or `2kbp`.
#'
#' Because `Folders` values are used as directory and file-name components,
#' grouping values are sanitized by [split_sample_info()]. If two distinct
#' combinations become identical after sanitization, they are treated as the
#' same group; use an explicit, unique grouping column such as
#' `Analysis_Group_ID` in `by` when that distinction must be preserved.
#'
#' @examples
#' \dontrun{
#' prepared <- prepare_sample_info(
#'   file = "run01/metadata/sample_info.xlsx"
#' )
#'
#' prepared$folders
#' prepared$files[prepared$folders]
#' prepared$data[[prepared$folders[[1]]]]
#'
#' # Use an explicit analysis-group identifier instead of the defaults.
#' prepared <- prepare_sample_info(
#'   file = "run01/metadata/sample_info.xlsx",
#'   by = "Analysis_Group_ID",
#'   output_dir = "run01/metadata/SampleInfo"
#' )
#'
#' # Read a conventional CSV table without writing split files.
#' prepared <- prepare_sample_info(
#'   file = "sample_info.csv",
#'   sheet = NULL,
#'   output_dir = NULL
#' )
#' }
#'
#' @seealso [read_sample_info()], [split_sample_info()], [parse_size()]
#' @export
prepare_sample_info <- function(
    file,
    by = c("Project_ID", "Analysis_Type", "Expected_Size_bp"),
    keep = c(
      "Sample_ID", "Project_ID", "Barcode_ID", "barcode",
      "Sample_Type", "Expected_Size_bp",
      "Min_Read_Length", "Max_Read_Length",
      "Gel_lane", "Gel_Quality", "Clear_Band",
      "Analysis_Type", "Primer_F", "Primer_R"
    ),
    sheet = "2_metadata",
    skip = NULL,
    min_read_delta = 200,
    max_read_delta = 500,
    output_dir = file.path(dirname(file), "SampleInfo"),
    na_on_size_error = TRUE) {
  if (missing(file) || !is.character(file) || length(file) != 1L ||
      is.na(file) || !nzchar(file)) {
    stop("`file` must be one non-empty sample-information file path.",
         call. = FALSE)
  }
  if (!file.exists(file)) {
    stop("`file` does not exist: ", file, call. = FALSE)
  }
  if (dir.exists(file)) {
    stop("`file` must be a sample-information file, not a directory.",
         call. = FALSE)
  }

  prepared <- split_sample_info(
    sampleInfo = file,
    by = by,
    keep = keep,
    sheet = sheet,
    skip = skip,
    min_read_delta = min_read_delta,
    max_read_delta = max_read_delta,
    output_dir = output_dir,
    na_on_size_error = na_on_size_error
  )

  if (!is.list(prepared$data) || length(prepared$data) < 1L) {
    stop("No sample-information groups were generated from `file`.",
         call. = FALSE)
  }
  prepared$data = lapply(prepared$data, function(x){
    if("barcode" %in% colnames(x)){
      return(x)
    } else {
      if("Barcode_ID" %in% colnames(x)){
        x$barcode = paste0("barcode", sub("^.*?([0-9]+)$", "\\1", x$Barcode_ID, perl = TRUE))
      }
      return(x)
    }
  })

  combined <- do.call(rbind, unname(prepared$data))
  if (!is.data.frame(combined) || !"Folders" %in% names(combined)) {
    stop("The split sample information does not contain a `Folders` column.",
         call. = FALSE)
  }

  folders <- unique(as.character(combined$Folders))
  invalid_folders <- is.na(folders) | !nzchar(folders)
  if (any(invalid_folders)) {
    stop("The split sample information contains an empty `Folders` value.",
         call. = FALSE)
  }

  prepared$folders <- folders
  prepared
}
