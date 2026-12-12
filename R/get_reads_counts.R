#' Count reads in a MinKNOW `fastq_live` directory
#'
#' `get_reads_counts()` finds FASTQ and FASTQ.GZ files below `fastq_path`,
#' runs `seqkit stats -T`, writes the per-file statistics to
#' `qc_live/reads_count.tsv`, and aggregates read counts by the immediate
#' parent directory of each FASTQ file.
#'
#' @param fastq_path Directory containing one subdirectory per sample or
#'   classification group, such as a MinKNOW `fastq_live` directory.
#' @param qc_live_path Directory in which to write `reads_count.tsv`.
#'   Defaults to a sibling `qc_live` directory next to `fastq_path`.
#' @param threads Positive integer number of threads passed to `seqkit`.
#' @param seqkit Command name or executable path for `seqkit`.
#' @param conda_env Optional conda environment name. If supplied, `seqkit` is
#'   run with `conda run -n <conda_env>`.
#' @param conda Conda executable name or path used when `conda_env` is supplied.
#' @param echo Logical. If `TRUE`, print the planned command before execution.
#' @param stderr Passed to [system2()]. Defaults to streaming errors to the R
#'   console.
#'
#' @return A data frame with one row per immediate parent directory and one
#'   column, `count`. The unclassified percentage and output paths are stored as
#'   attributes named `unclassified_ratio`, `reads_count_file`, and
#'   `reads_count_by_folder_file`.
#'
#' @examples
#' \dontrun{
#' counts <- get_reads_counts("/data/minknow/run01/fastq_live")
#' View(counts)
#' }
#'
#' @export
get_reads_counts <- function(fastq_path,
                             qc_live_path = file.path(dirname(fastq_path), "qc_live"),
                             threads = 8,
                             seqkit = "seqkit",
                             conda_env = NULL,
                             conda = "conda",
                             echo = TRUE,
                             stderr = "") {
  check_scalar_character(fastq_path, "fastq_path")
  check_scalar_character(qc_live_path, "qc_live_path")
  check_scalar_character(seqkit, "seqkit")
  check_scalar_character(conda, "conda")
  check_logical_scalar(echo, "echo")

  if (!is.null(conda_env)) {
    check_scalar_character(conda_env, "conda_env")
  }
  threads <- validate_positive_integer(threads, "threads")

  if (!dir.exists(fastq_path)) {
    stop("`fastq_path` does not exist or is not a directory: ",
         fastq_path, call. = FALSE)
  }

  fastq_path <- normalizePath(fastq_path, mustWork = TRUE)
  dir.create(qc_live_path, recursive = TRUE, showWarnings = FALSE)
  qc_live_path <- normalizePath(qc_live_path, mustWork = TRUE)
  cnt_file <- file.path(qc_live_path, "reads_count.tsv")

  fastq_files <- list.files(
    fastq_path,
    pattern = "\\.(fastq|fq)(\\.gz)?$",
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )
  fastq_files <- sort(fastq_files[!dir.exists(fastq_files)])
  if (length(fastq_files) == 0L) {
    stop("No FASTQ or FASTQ.GZ files found below `fastq_path`: ",
         fastq_path, call. = FALSE)
  }

  call <- dehost_fastq_external_call(
    command = seqkit,
    args = c("stats", "-T", "-j", as.character(threads), fastq_files),
    conda_env = conda_env,
    conda = conda
  )
  command_string <- paste(
    paste(c(shQuote(call$command), shQuote(call$args)), collapse = " "),
    ">",
    shQuote(cnt_file)
  )
  if (isTRUE(echo)) {
    message(command_string)
  }

  if (is.null(conda_env)) {
    require_external_command(seqkit)
  } else {
    require_external_command(conda)
  }

  status <- system2(
    call$command,
    args = call$args,
    stdout = cnt_file,
    stderr = stderr
  )
  if (!identical(status, 0L)) {
    stop("seqkit stats failed with exit status: ", status, call. = FALSE)
  }

  read_counts <- utils::read.delim(
    cnt_file,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  if (!all(c("file", "num_seqs") %in% names(read_counts))) {
    stop("Unexpected seqkit stats output: expected `file` and `num_seqs` columns.",
         call. = FALSE)
  }

  read_counts$num_seqs <- suppressWarnings(
    as.numeric(gsub(",", "", as.character(read_counts$num_seqs), fixed = TRUE))
  )
  if (anyNA(read_counts$num_seqs)) {
    stop("Could not parse read counts from seqkit output.", call. = FALSE)
  }
  read_counts$id <- basename(dirname(read_counts$file))

  cnt_all <- stats::aggregate(num_seqs ~ id, data = read_counts, FUN = sum)
  names(cnt_all) <- c("id", "count")
  rownames(cnt_all) <- cnt_all$id
  cnt_all$id <- NULL

  cnt_all_file <- file.path(qc_live_path, "reads_count_by_folder.tsv")
  cnt_all_output <- data.frame(
    id = rownames(cnt_all),
    count = cnt_all$count,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  utils::write.table(
    cnt_all_output,
    file = cnt_all_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  total_count <- sum(cnt_all$count)
  unclassified_count <- if ("unclassified" %in% rownames(cnt_all)) {
    cnt_all["unclassified", "count"]
  } else {
    0
  }
  unclassified_ratio <- if (total_count > 0) {
    unclassified_count / total_count * 100
  } else {
    NA_real_
  }
  cat("unclassified_ratio: ", unclassified_ratio, "%\n", sep = "")

  attr(cnt_all, "unclassified_ratio") <- unclassified_ratio
  attr(cnt_all, "reads_count_file") <- cnt_file
  attr(cnt_all, "reads_count_by_folder_file") <- cnt_all_file
  invisible(cnt_all)
}
