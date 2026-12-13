#' Run the complete gene-editing pipeline from demultiplexed FASTQ files
#'
#' `run_gene_editing_pipeline()` is the high-level entry point for a completed
#' ONT run. It reads one master sample-information table, keeps only requested
#' analysis types, matches one gene-editing workbook to every retained project,
#' runs the reference-based amplicon workflow, and creates project-specific
#' gene-editing deliveries.
#'
#' @param run_path Run directory containing `fastq_final`. Analysis results and
#'   deliveries are written below this directory unless explicit paths are
#'   supplied.
#' @param sample_info_file Master sample-information Excel or CSV file. It must
#'   contain `Project_ID`, `Analysis_Type`, `Sample_ID`, and the selected sample
#'   key column.
#' @param edit_info_dir Directory containing gene-editing workbooks. For every
#'   retained `Project_ID`, exactly one workbook selected by
#'   `edit_info_pattern` must contain that project ID in its basename.
#' @param analysis_types Character vector of `Analysis_Type` values that should
#'   enter the gene-editing pipeline. Matching is exact after trimming spaces.
#'   Other analysis types in the master table are ignored.
#' @param project_ids Optional character vector of `Project_ID` values to run.
#'   When `NULL`, every project retained by `analysis_types` is run. When
#'   supplied, matching is exact after trimming spaces, and every requested
#'   project must occur among the rows retained by `analysis_types`.
#' @param fastq_dir Demultiplexed FASTQ directory. Defaults to
#'   `run_path/fastq_final`.
#' @param result_path Root of reference-based amplicon results. Defaults to
#'   `run_path/results/wf_amplicon_variant`.
#' @param delivery_path Delivery root. Defaults to `run_path/delivery`.
#' @param sample_info_sheet,sample_info_skip Worksheet and skipped rows used
#'   to read the master table. Set `sample_info_sheet = NULL` for CSV input.
#' @param sample_info_output_dir Directory receiving the filtered, per-project
#'   CSV files passed to the variant workflow.
#' @param edit_info_pattern Regular expression used to select candidate
#'   gene-editing workbooks within `edit_info_dir`.
#' @param barcode_column Master-table column used as the stable sample key.
#' @param sample_key_pattern Regular expression used to validate sample keys.
#' @param min_read_delta,max_read_delta Values used to derive missing read
#'   limits from `Expected_Size_bp`.
#' @param min_read_qual Minimum read quality (default 15) passed to
#'   [make_variant_delivery_from_fastq()] and then to [run_wf_amplicon()].
#' @param run_source_qc,run_amplicon,make_variant_table,run_filtered_qc Logical
#'   switches passed to [make_variant_delivery_from_fastq()].
#' @param run_gene_editing Logical. Run [make_gene_editing_delivery()] after the
#'   reference-based workflow. In `dry_run` mode this step is planned but not
#'   executed.
#' @param run_subset_bam_step,run_variant_calling,make_ab1,make_fastq,
#'   plot_qc_peaks,plot_qc_igv,run_delivery Logical gene-editing step switches.
#' @param max_reads,min_event_ratio,min_comb_ratio,upstream,downstream,mc.cores
#'   Parameters passed to [make_gene_editing_delivery()].
#' @param igv Path or command used to launch IGV.
#' @param overwrite_reference Logical. Rebuild the project reference FASTA from
#'   its editing workbook. This defaults to `TRUE` so a rerun does not fail only
#'   because the generated FASTA already exists.
#' @param overwrite Logical. Allow staged FASTQ and delivery outputs to be
#'   replaced where supported.
#' @param continue_on_error Logical. Continue to later projects after a project
#'   fails. Input-discovery and metadata errors always stop before analysis.
#' @param dry_run Logical. Validate inputs and construct the variant-analysis
#'   plan without running external workflows or gene-editing delivery.
#' @param echo Logical. Echo external commands.
#'
#' @return Invisibly returns a list containing filtered sample information,
#'   matched editing workbooks, prepared editing information, variant results,
#'   per-project gene-editing results, a project status table, and key paths.
#'
#' @details
#' Filtering occurs before grouping. Consequently a master table may contain
#' consensus, 16S, ITS, or other projects without sending them into this
#' function's analysis. Retained rows are grouped by `Project_ID` because every
#' gene-editing workbook and reference set is project-specific.
#'
#' If retained rows within one project have different read-length limits, the
#' widest inclusive range is used: the smallest minimum and largest maximum.
#' This permits multiple edited amplicons from the same project to share one
#' project-specific workflow invocation.
#'
#' FASTQ inputs are staged as symbolic links. Original FASTQ files are never
#' moved. Reference-name mapping is built from the original project FASTA and
#' the workflow's sanitized FASTA before gene-editing delivery begins.
#'
#' @examples
#' \dontrun{
#' result <- run_gene_editing_pipeline(
#'   run_path = "/data/minknow/project/run02",
#'   sample_info_file = "/data/minknow/project/sample_info.xlsx",
#'   edit_info_dir = "/data/minknow/project/editing_tables",
#'   analysis_types = c("Gene_Editing", "Variation"),
#'   delivery_path = "/data/project_delivery/project01"
#' )
#'
#' result$status
#' }
#'
#' @seealso [prepare_sample_info()], [prepare_edit_info()],
#'   [make_variant_delivery_from_fastq()], [make_gene_editing_delivery()]
#' @export
run_gene_editing_pipeline <- function(
    run_path,
    sample_info_file,
    edit_info_dir,
    analysis_types = c("Gene_Editing", "Variation"),
    project_ids = NULL,
    fastq_dir = file.path(run_path, "fastq_final"),
    result_path = file.path(run_path, "results", "wf_amplicon_variant"),
    delivery_path = file.path(run_path, "delivery"),
    sample_info_sheet = "2_metadata",
    sample_info_skip = NULL,
    sample_info_output_dir = file.path(run_path, "work", "SampleInfo_gene_editing"),
    edit_info_pattern = "^SM.*[.]xlsx$",
    barcode_column = c("Test_number", "barcode"),
    sample_key_pattern = "^(NS[0-9]+|barcode[0-9]+)$",
    min_read_delta = 200,
    max_read_delta = 500,
    min_read_qual = 15,
    run_source_qc = TRUE,
    run_amplicon = TRUE,
    make_variant_table = TRUE,
    run_filtered_qc = FALSE,
    run_gene_editing = TRUE,
    run_subset_bam_step = TRUE,
    run_variant_calling = TRUE,
    make_ab1 = TRUE,
    make_fastq = TRUE,
    plot_qc_peaks = TRUE,
    plot_qc_igv = TRUE,
    run_delivery = TRUE,
    max_reads = 8000,
    min_event_ratio = 0.5,
    min_comb_ratio = 0.5,
    upstream = 20,
    downstream = 20,
    mc.cores = NULL,
    igv = "/usr/local/bin/IGV_Linux_2.19.8/igv.sh",
    overwrite_reference = TRUE,
    overwrite = FALSE,
    continue_on_error = FALSE,
    dry_run = FALSE,
    echo = TRUE) {
  barcode_column <- match.arg(barcode_column)
  check_dir_arg(run_path, "run_path")
  check_file_arg(sample_info_file, "sample_info_file")
  check_dir_arg(edit_info_dir, "edit_info_dir")
  check_dir_arg(fastq_dir, "fastq_dir")
  check_scalar_character(result_path, "result_path")
  check_scalar_character(delivery_path, "delivery_path")
  check_scalar_character(sample_info_output_dir, "sample_info_output_dir")
  check_scalar_character(edit_info_pattern, "edit_info_pattern")
  check_scalar_character(sample_key_pattern, "sample_key_pattern")
  check_scalar_character(igv, "igv")
  if (!is.null(sample_info_sheet)) {
    check_scalar_character(sample_info_sheet, "sample_info_sheet")
  }
  if (!is.character(analysis_types) || length(analysis_types) < 1L ||
      anyNA(analysis_types) || any(!nzchar(trimws(analysis_types)))) {
    stop("`analysis_types` must contain at least one non-empty value.",
         call. = FALSE)
  }
  analysis_types <- unique(trimws(analysis_types))
  if (!is.null(project_ids)) {
    if (!is.character(project_ids) || length(project_ids) < 1L ||
        anyNA(project_ids) || any(!nzchar(trimws(project_ids)))) {
      stop("`project_ids` must be `NULL` or contain non-empty project IDs.",
           call. = FALSE)
    }
    project_ids <- unique(trimws(project_ids))
  }
  logical_values <- list(
    run_source_qc = run_source_qc, run_amplicon = run_amplicon,
    make_variant_table = make_variant_table,
    run_filtered_qc = run_filtered_qc,
    run_gene_editing = run_gene_editing,
    run_subset_bam_step = run_subset_bam_step,
    run_variant_calling = run_variant_calling, make_ab1 = make_ab1,
    make_fastq = make_fastq, plot_qc_peaks = plot_qc_peaks,
    plot_qc_igv = plot_qc_igv, run_delivery = run_delivery,
    overwrite_reference = overwrite_reference,
    overwrite = overwrite, continue_on_error = continue_on_error,
    dry_run = dry_run, echo = echo
  )
  for (name in names(logical_values)) {
    check_logical_scalar(logical_values[[name]], name)
  }

  master <- read_split_sample_info(
    sample_info_file,
    sheet = sample_info_sheet,
    skip = sample_info_skip
  )
  required <- c("Project_ID", "Analysis_Type", "Sample_ID", barcode_column)
  missing <- setdiff(required, names(master))
  if (length(missing) > 0L) {
    stop("Master sample information is missing required column(s): ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  master$Project_ID <- trimws(as.character(master$Project_ID))
  master$Analysis_Type <- trimws(as.character(master$Analysis_Type))
  selected <- master$Analysis_Type %in% analysis_types
  if (!any(selected)) {
    stop("No sample rows matched `analysis_types`: ",
         paste(analysis_types, collapse = ", "), call. = FALSE)
  }
  if (!is.null(project_ids)) {
    available_projects <- unique(master$Project_ID[selected])
    missing_projects <- setdiff(project_ids, available_projects)
    if (length(missing_projects) > 0L) {
      stop(
        "Requested project(s) were not found among the selected analysis types: ",
        paste(missing_projects, collapse = ", "),
        ". Available project(s): ", paste(available_projects, collapse = ", "),
        call. = FALSE
      )
    }
    selected <- selected & master$Project_ID %in% project_ids
  }
  filtered <- master[selected, , drop = FALSE]
  if (anyNA(filtered$Project_ID) || any(!nzchar(filtered$Project_ID))) {
    stop("Retained gene-editing rows contain an empty `Project_ID`.",
         call. = FALSE)
  }

  prepared <- split_sample_info(
    sampleInfo = filtered,
    by = "Project_ID",
    keep = unique(c(
      names(filtered), "Min_Read_Length", "Max_Read_Length"
    )),
    sheet = NULL,
    min_read_delta = min_read_delta,
    max_read_delta = max_read_delta,
    output_dir = sample_info_output_dir,
    na_on_size_error = FALSE
  )
  prepared <- widen_gene_editing_read_limits(prepared)
  prepared$folders <- names(prepared$data)

  projects <- prepared$folders
  edit_files <- match_gene_editing_workbooks(
    edit_info_dir = edit_info_dir,
    projects = projects,
    pattern = edit_info_pattern
  )
  editing <- prepare_edit_info(
    edit_info_file = edit_files,
    sample_info = prepared,
    result_path = result_path,
    delivery_path = delivery_path,
    barcode_column = barcode_column,
    sample_key_pattern = sample_key_pattern,
    ref_sanitized_file = "reference_sanitized_seqID.fasta",
    overwrite_reference = overwrite_reference
  )

  variant <- make_variant_delivery_from_fastq(
    fastq_dir = fastq_dir,
    sample_info_files = prepared$files[projects],
    references = editing$ref_file[projects],
    result_path = result_path,
    delivery_path = delivery_path,
    sample_key_col = barcode_column,
    sample_key_pattern = sample_key_pattern,
    min_read_qual = min_read_qual,
    run_source_qc = run_source_qc,
    run_amplicon = run_amplicon,
    make_variant_table = make_variant_table,
    run_filtered_qc = run_filtered_qc,
    run_igv = FALSE,
    make_ab1 = FALSE,
    collect_results = FALSE,
    overwrite = overwrite,
    continue_on_error = continue_on_error,
    amplicon_extra_args = paste("--reads_downsampling_size", max_reads), ### downsample the reads
    dry_run = dry_run,
    echo = echo
  )

  gene_results <- stats::setNames(vector("list", length(projects)), projects)
  status <- data.frame(
    project = projects,
    analysis_type = vapply(projects, function(project) {
      paste(unique(prepared$data[[project]]$Analysis_Type), collapse = "|")
    }, character(1)),
    variant_status = variant$status$status[
      match(projects, variant$status$group)
    ],
    gene_editing_status = rep("pending", length(projects)),
    message = NA_character_,
    stringsAsFactors = FALSE
  )

  for (i in seq_along(projects)) {
    project <- projects[[i]]
    if (!identical(status$variant_status[[i]],
                   if (isTRUE(dry_run)) "dry_run" else "success")) {
      status$gene_editing_status[[i]] <- "blocked"
      status$message[[i]] <- "Variant workflow did not complete successfully."
      next
    }
    if (isTRUE(dry_run)) {
      status$gene_editing_status[[i]] <- if (isTRUE(run_gene_editing)) {
        "dry_run"
      } else "skipped"
      next
    }
    if (!isTRUE(run_gene_editing)) {
      status$gene_editing_status[[i]] <- "skipped"
      next
    }

    value <- tryCatch({
      variant_reference <- variant$groups[[project]]$variant_reference
      mapping <- make_gene_editing_reference_mapping(
        original_reference = editing$ref_file[[project]],
        sanitized_reference = variant_reference,
        project = project
      )
      input_root <- file.path(result_path, project)
      delivery_root <- file.path(delivery_path, project)
      paths <- standard_paths_gene_editing(
        input_path_root = input_root,
        delivery_path_root = delivery_root,
        ref_sanitized_file = basename(variant_reference)
      )
      paths$ref_sanitized <- normalizePath(variant_reference, mustWork = TRUE)
      paths$sample_info_path <- edit_files[[project]]
      create_standard_directories(
        paths, create_work = TRUE, create_delivery = FALSE
      )
      project_sample_info <- editing$sampleInfo_edit[[project]]
      project_sample_info$reference_file <- paths$ref_sanitized
      result <- make_gene_editing_delivery(
        sample_info = project_sample_info,
        paths = paths,
        ref_all = mapping$original,
        re_names = mapping$names,
        max_reads = max_reads,
        min_event_ratio = min_event_ratio,
        min_comb_ratio = min_comb_ratio,
        upstream = upstream,
        downstream = downstream,
        run_subset_bam_step = run_subset_bam_step,
        run_variant_calling = run_variant_calling,
        make_ab1 = make_ab1,
        make_fastq = make_fastq,
        mc.cores = mc.cores,
        plot_qc_peaks = plot_qc_peaks,
        plot_qc_igv = plot_qc_igv,
        run_delivery = run_delivery,
        igv = igv
      )
      list(ok = TRUE, result = result)
    }, error = function(error) {
      list(ok = FALSE, message = conditionMessage(error))
    })
    if (isTRUE(value$ok)) {
      gene_results[[project]] <- value$result
      status$gene_editing_status[[i]] <- "success"
    } else {
      status$gene_editing_status[[i]] <- "failed"
      status$message[[i]] <- value$message
      if (!isTRUE(continue_on_error)) {
        stop("Gene-editing delivery failed for project `", project,
             "`: ", value$message, call. = FALSE)
      }
    }
  }

  invisible(list(
    sample_info = prepared,
    edit_info_files = edit_files,
    edit_info = editing,
    variant = variant,
    gene_editing = gene_results,
    status = status,
    paths = list(
      run = normalizePath(run_path, mustWork = TRUE),
      fastq = normalizePath(fastq_dir, mustWork = TRUE),
      result = normalizePath(result_path, mustWork = FALSE),
      delivery = normalizePath(delivery_path, mustWork = FALSE),
      sample_info = normalizePath(sample_info_output_dir, mustWork = TRUE)
    )
  ))
}

widen_gene_editing_read_limits <- function(prepared) {
  for (project in names(prepared$data)) {
    data <- prepared$data[[project]]
    for (column in c("Min_Read_Length", "Max_Read_Length")) {
      if (!column %in% names(data)) {
        stop("Project `", project, "` has no `", column, "` column.",
             call. = FALSE)
      }
      values <- suppressWarnings(as.numeric(data[[column]]))
      if (anyNA(values) || any(!is.finite(values)) || any(values <= 0)) {
        stop("Project `", project, "` has invalid `", column, "` values.",
             call. = FALSE)
      }
      data[[column]] <- if (identical(column, "Min_Read_Length")) {
        rep(min(values), nrow(data))
      } else {
        rep(max(values), nrow(data))
      }
    }
    if (data$Min_Read_Length[[1L]] > data$Max_Read_Length[[1L]]) {
      stop("Project `", project, "` has a minimum read length greater than its maximum.",
           call. = FALSE)
    }
    prepared$data[[project]] <- data
    utils::write.csv(data, prepared$files[[project]], row.names = FALSE)
  }
  prepared
}

match_gene_editing_workbooks <- function(edit_info_dir, projects, pattern) {
  candidates <- list.files(
    edit_info_dir, pattern = pattern, full.names = TRUE, ignore.case = TRUE
  )
  if (length(candidates) < 1L) {
    stop("No gene-editing workbook matched `edit_info_pattern` in: ",
         edit_info_dir, call. = FALSE)
  }
  candidate_names <- basename(candidates)
  result <- stats::setNames(character(length(projects)), projects)
  for (project in projects) {
    project_pattern <- paste0(
      "(^|[^[:alnum:]])", regex_escape(project),
      "([^[:alnum:]]|$)"
    )
    matched <- grepl(project_pattern, candidate_names, perl = TRUE)
    if (sum(matched) == 0L) {
      stop("No gene-editing workbook contains project ID `", project,
           "` in its filename.", call. = FALSE)
    }
    if (sum(matched) > 1L) {
      stop("Multiple gene-editing workbooks contain project ID `", project,
           "`: ", paste(candidate_names[matched], collapse = ", "),
           call. = FALSE)
    }
    result[[project]] <- normalizePath(candidates[matched], mustWork = TRUE)
  }
  result
}

make_gene_editing_reference_mapping <- function(original_reference,
                                                sanitized_reference,
                                                project) {
  check_file_arg(original_reference, "original_reference")
  check_file_arg(sanitized_reference, "sanitized_reference")
  original <- Biostrings::readDNAStringSet(original_reference)
  sanitized <- Biostrings::readDNAStringSet(sanitized_reference)
  if (length(original) != length(sanitized)) {
    stop("Project `", project,
         "` has different original and sanitized reference counts.",
         call. = FALSE)
  }
  if (length(original) < 1L || is.null(names(original)) ||
      is.null(names(sanitized)) || any(!nzchar(names(original))) ||
      any(!nzchar(names(sanitized)))) {
    stop("Project `", project,
         "` has missing reference sequence names.", call. = FALSE)
  }
  if (!identical(unname(as.character(original)),
                 unname(as.character(sanitized)))) {
    stop("Project `", project,
         "` has different original and sanitized reference sequences or order.",
         call. = FALSE)
  }
  list(
    original = original,
    names = stats::setNames(names(original), names(sanitized))
  )
}
