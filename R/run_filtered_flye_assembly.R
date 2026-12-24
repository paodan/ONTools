#' Filter FASTQ reads by length and assemble them with Flye
#'
#' `run_filtered_flye_assembly()` first uses [filter_fastq()] to keep reads
#' between the requested length limits, then passes the filtered FASTQ to
#' [run_flye_assembly()]. The filtered FASTQ is retained for inspection and
#' reuse.
#'
#' @param reads Input FASTQ or FASTQ.GZ file.
#' @param out_dir Flye output directory.
#' @param genome_size Expected genome or plasmid size, for example `"180k"`.
#' @param min_length Optional minimum read length passed to `seqkit seq -m`.
#' @param max_length Optional maximum read length passed to `seqkit seq -M`.
#' @param filtered_reads Output path for the length-filtered FASTQ. By default,
#'   `filtered_reads.fastq.gz` is written inside `out_dir`.
#' @param seqkit Command name or executable path for `seqkit`.
#' @param filter_conda_env Optional Conda environment used for `seqkit`.
#' @param filter_conda Conda executable used when `filter_conda_env` is set.
#' @param read_type, min_overlap, threads, iterations, meta, plasmids, trestle,
#'   keep_haplotypes, no_alt_contigs, polisher, read_error, extra_args,
#'   flye, conda_env, conda, dry_run, echo, wait, stdout, stderr Parameters
#'   passed to [run_flye_assembly()].
#'
#' @return Invisibly returns a list with `filter`, `flye`, and `paths`.
#'
#' @examples
#' res <- run_filtered_flye_assembly(
#'   reads = "sample.fastq.gz",
#'   out_dir = "results/flye_min5k",
#'   genome_size = "180k",
#'   min_length = 5000,
#'   max_length = 180000,
#'   threads = 20,
#'   conda_env = "flye",
#'   dry_run = TRUE
#' )
#'
#' @export
run_filtered_flye_assembly <- function(
    reads,
    out_dir,
    genome_size,
    min_length = 5000,
    max_length = NULL,
    filtered_reads = NULL,
    read_type = c(
      "nano_raw", "nano_hq", "nano_corr", "pacbio_raw", "pacbio_corr",
      "pacbio_hifi"
    ),
    min_overlap = NULL,
    threads = 1,
    iterations = NULL,
    meta = FALSE,
    plasmids = FALSE,
    trestle = FALSE,
    keep_haplotypes = FALSE,
    no_alt_contigs = FALSE,
    polisher = NULL,
    read_error = NULL,
    extra_args = NULL,
    seqkit = "seqkit",
    filter_conda_env = NULL,
    filter_conda = "conda",
    flye = "flye",
    conda_env = NULL,
    conda = "conda",
    dry_run = FALSE,
    echo = TRUE,
    wait = TRUE,
    stdout = "",
    stderr = "") {
  check_scalar_character(out_dir, "out_dir")
  check_scalar_character(genome_size, "genome_size")
  check_scalar_character(seqkit, "seqkit")
  check_scalar_character(filter_conda, "filter_conda")
  if (!is.null(filtered_reads)) check_scalar_character(filtered_reads, "filtered_reads")
  if (!is.null(filter_conda_env)) check_scalar_character(filter_conda_env, "filter_conda_env")

  min_length <- validate_optional_positive_integer(min_length, "min_length")
  max_length <- validate_optional_positive_integer(max_length, "max_length")
  if (!is.null(min_length) && !is.null(max_length) && min_length > max_length) {
    stop("`min_length` must be less than or equal to `max_length`.", call. = FALSE)
  }
  if (is.null(min_length) && is.null(max_length)) {
    stop("At least one of `min_length` or `max_length` must be supplied.", call. = FALSE)
  }

  out_dir <- normalizePath(out_dir, mustWork = FALSE)
  if (is.null(filtered_reads)) {
    filtered_reads <- file.path(out_dir, "filtered_reads.fastq.gz")
  }
  filtered_reads <- normalizePath(filtered_reads, mustWork = FALSE)

  filter_result <- filter_fastq(
    fastq = reads,
    output_fastq = filtered_reads,
    min_length = min_length,
    max_length = max_length,
    seqkit = seqkit,
    conda_env = filter_conda_env,
    conda = filter_conda,
    dry_run = dry_run,
    echo = echo,
    stderr = stderr
  )

  if (isTRUE(dry_run)) {
    # run_flye_assembly validates that its input exists, but the filtered file
    # is intentionally not created during a dry run. Build the Flye plan from
    # the existing input and replace only the planned reads path.
    flye_result <- run_flye_assembly(
      reads = reads,
      out_dir = out_dir,
      genome_size = genome_size,
      read_type = read_type,
      min_overlap = min_overlap,
      threads = threads,
      iterations = iterations,
      meta = meta,
      plasmids = plasmids,
      trestle = trestle,
      keep_haplotypes = keep_haplotypes,
      no_alt_contigs = no_alt_contigs,
      polisher = polisher,
      read_error = read_error,
      extra_args = extra_args,
      flye = flye,
      conda_env = conda_env,
      conda = conda,
      dry_run = TRUE,
      echo = FALSE,
      wait = wait,
      stdout = stdout,
      stderr = stderr
    )
    input_reads <- normalizePath(reads, mustWork = TRUE)
    flye_result$args[flye_result$args == input_reads] <- filtered_reads
    flye_result$command_string <- paste(
      c(shQuote(flye_result$command), shQuote(flye_result$args)),
      collapse = " "
    )
    flye_result$paths$reads <- filtered_reads
  } else {
    flye_result <- run_flye_assembly(
      reads = filtered_reads,
      out_dir = out_dir,
      genome_size = genome_size,
      read_type = read_type,
      min_overlap = min_overlap,
      threads = threads,
      iterations = iterations,
      meta = meta,
      plasmids = plasmids,
      trestle = trestle,
      keep_haplotypes = keep_haplotypes,
      no_alt_contigs = no_alt_contigs,
      polisher = polisher,
      read_error = read_error,
      extra_args = extra_args,
      flye = flye,
      conda_env = conda_env,
      conda = conda,
      dry_run = FALSE,
      echo = FALSE,
      wait = wait,
      stdout = stdout,
      stderr = stderr
    )
  }

  if (isTRUE(echo)) message(flye_result$command_string)
  invisible(list(
    filter = filter_result,
    flye = flye_result,
    paths = list(
      input_reads = normalizePath(reads, mustWork = TRUE),
      filtered_reads = filtered_reads,
      out_dir = out_dir,
      assembly = file.path(out_dir, "assembly.fasta"),
      assembly_info = file.path(out_dir, "assembly_info.txt"),
      log = file.path(out_dir, "flye.log")
    )
  ))
}
