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
#' @param min_mapq Integer from 0 to 255. The shared minimum mapping quality
#'   used for both subset-BAM creation and editing-event calling. Defaults to 20.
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
#' Samples are then partitioned by their normalized reference-sequence set, so
#' each workflow invocation sees only the references relevant to that partition.
#'
#' FASTQ inputs are staged as symbolic links for the refset workflows and are
#' copied into each project's `work/0_fastq_input/<Test_number>/` archive.
#' Original FASTQ files are never moved. Reference-name mapping is built from
#' the original project FASTA and the workflow's sanitized FASTA before
#' gene-editing delivery begins.
#'
#' Within each project, samples are grouped by their normalized
#' `Reference_name` set. Each group is aligned against a FASTA containing only
#' the references used by that group. This prevents a sample from competing
#' with unrelated, highly similar references in the same project. The
#' resulting sample-to-BAM mapping is retained so downstream gene-editing
#' steps continue to use the correct alignment for every sample.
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
    min_mapq = 20L,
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
  min_mapq <- validate_nonnegative_integer(min_mapq, "min_mapq")
  if (min_mapq > 255L) {
    stop("`min_mapq` cannot exceed 255.", call. = FALSE)
  }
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

  variant_plan <- build_gene_editing_variant_plan(
    sample_info_files = prepared$files[projects],
    reference_info = editing$sampleInfo_edit,
    references = editing$ref_file[projects],
    result_path = result_path,
    sample_key_col = barcode_column,
    overwrite = overwrite_reference,
    dry_run = dry_run
  )

  refset_result_paths <- do.call(c, unname(lapply(
    names(variant_plan$groups_by_project),
    function(project) {
      groups <- variant_plan$groups_by_project[[project]]
      stats::setNames(file.path(result_path, project, groups), groups)
    }
  )))

  if (!isTRUE(dry_run)) {
    for (project in projects) {
      copy_gene_editing_project_input_fastqs_from_dir(
        project_path = file.path(result_path, project),
        fastq_dir = fastq_dir,
        sample_keys = as.character(prepared$data[[project]][[barcode_column]]),
        overwrite = overwrite
      )
    }
  }

  variant_raw <- make_variant_delivery_from_fastq(
    fastq_dir = fastq_dir,
    sample_info_files = variant_plan$sample_info_files,
    references = variant_plan$references,
    result_path = result_path,
    delivery_path = delivery_path,
    group_result_paths = refset_result_paths,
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

  variant <- finalize_gene_editing_variant_results(
    variant_raw = variant_raw,
    variant_plan = variant_plan,
    projects = projects,
    result_path = result_path,
    dry_run = dry_run
  )

  if (!isTRUE(dry_run)) {
    for (project in projects) {
      project_status_index <- match(project, variant$status$group)
      if (identical(variant$status$status[[project_status_index]], "success")) {
        write_gene_editing_project_readme(
          project_path = file.path(result_path, project),
          project = project
        )
      }
    }
  }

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
      sample_bams <- variant$groups[[project]]$sample_bam_paths
      project_sample_info$bam_file_origin <- unname(
        sample_bams[project_sample_info$barcode]
      )
      if (anyNA(project_sample_info$bam_file_origin) ||
          any(!nzchar(project_sample_info$bam_file_origin))) {
        stop("No workflow BAM mapping was found for one or more samples in project `",
             project, "`.", call. = FALSE)
      }
      result <- make_gene_editing_delivery(
        sample_info = project_sample_info,
        paths = paths,
        ref_all = mapping$original,
        re_names = mapping$names,
        max_reads = max_reads,
        min_mapq = min_mapq,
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

copy_gene_editing_project_input_fastqs_from_dir <- function(project_path,
                                                             fastq_dir,
                                                             sample_keys,
                                                             overwrite = FALSE) {
  check_scalar_character(fastq_dir, "fastq_dir")
  sample_keys <- as.character(sample_keys)
  if (length(sample_keys) < 1L || anyNA(sample_keys) ||
      any(!nzchar(sample_keys))) {
    stop("`sample_keys` must contain at least one non-empty sample key.",
         call. = FALSE)
  }
  sample_keys <- unique(sample_keys)
  rows <- lapply(sample_keys, function(sample_key) {
    sources <- find_variant_sample_fastqs(fastq_dir, sample_key)
    if (length(sources) != 1L) {
      stop("Expected exactly one input FASTQ for sample `", sample_key,
           "`, found ", length(sources), ".", call. = FALSE)
    }
    data.frame(
      sample_key = sample_key,
      source = sources[[1L]],
      stringsAsFactors = FALSE
    )
  })
  copy_gene_editing_project_input_fastqs(
    project_path = project_path,
    manifest = do.call(rbind, rows),
    overwrite = overwrite
  )
}

copy_gene_editing_project_input_fastqs <- function(project_path, manifest,
                                                    overwrite = FALSE) {
  check_scalar_character(project_path, "project_path")
  check_logical_scalar(overwrite, "overwrite")
  required <- c("sample_key", "source")
  if (!is.data.frame(manifest) || !all(required %in% names(manifest))) {
    stop("`manifest` must contain `sample_key` and `source` columns.",
         call. = FALSE)
  }
  if (nrow(manifest) < 1L) {
    return(data.frame())
  }

  sample_keys <- as.character(manifest$sample_key)
  sources <- as.character(manifest$source)
  if (anyNA(sample_keys) || any(!nzchar(sample_keys)) ||
      anyNA(sources) || any(!nzchar(sources))) {
    stop("Input FASTQ manifest contains an empty sample key or source path.",
         call. = FALSE)
  }
  duplicate_samples <- unique(sample_keys[duplicated(sample_keys)])
  if (length(duplicate_samples) > 0L) {
    stop(
      "More than one input FASTQ was found for sample(s) ",
      paste(duplicate_samples, collapse = ", "),
      ". The project-level archive requires one file at `Test_number/Test_number.fastq.gz`.",
      call. = FALSE
    )
  }

  rows <- vector("list", nrow(manifest))
  for (i in seq_len(nrow(manifest))) {
    source <- normalizePath(sources[[i]], mustWork = TRUE)
    sample_key <- sample_keys[[i]]
    target <- file.path(
      project_path, "work", "0_fastq_input", sample_key,
      paste0(sample_key, ".fastq.gz")
    )
    dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)

    source_size <- unname(file.info(source)$size)
    if (file.exists(target)) {
      target_size <- unname(file.info(target)$size)
      if (identical(source_size, target_size)) {
        copied <- FALSE
      } else if (isTRUE(overwrite)) {
        copied <- file.copy(source, target, overwrite = TRUE)
      } else {
        stop("Input FASTQ archive already exists with a different size: ",
             target, call. = FALSE)
      }
    } else {
      copied <- file.copy(source, target, overwrite = FALSE)
    }
    if (!isTRUE(copied) && !file.exists(target)) {
      stop("Failed to copy input FASTQ to: ", target, call. = FALSE)
    }
    target_size <- unname(file.info(target)$size)
    if (!identical(source_size, target_size)) {
      stop("Copied input FASTQ size does not match source: ", target,
           call. = FALSE)
    }
    rows[[i]] <- data.frame(
      sample_key = sample_key,
      source = source,
      copied_fastq = normalizePath(target, mustWork = TRUE),
      source_size = source_size,
      stringsAsFactors = FALSE
    )
  }

  manifest_out <- do.call(rbind, rows)
  utils::write.csv(
    manifest_out,
    file = file.path(project_path, "work", "0_fastq_input",
                     "fastq_input_manifest.csv"),
    row.names = FALSE,
    quote = TRUE
  )
  manifest_out
}

write_gene_editing_project_readme <- function(project_path, project) {
  check_scalar_character(project_path, "project_path")
  check_scalar_character(project, "project")
  dir.create(project_path, recursive = TRUE, showWarnings = FALSE)

  refset_dirs <- list.dirs(project_path, recursive = FALSE, full.names = FALSE)
  refset_dirs <- refset_dirs[startsWith(refset_dirs, paste0(project, "__refset_"))]
  refset_lines <- if (length(refset_dirs) > 0L) {
    paste0("- ", sort(refset_dirs), "/：该参考序列子集的独立比对工作流结果。")
  } else {
    "- project__refset_XX/：每个参考序列子集的独立比对工作流结果。"
  }

  lines <- c(
    paste0("基因编辑项目工作目录说明：", project),
    "",
    "本目录保存项目级结果和按参考序列子集拆分后的中间结果。",
    "最终交付文件位于独立的 delivery 路径，不包含在本目录中。",
    "",
    "一、参考序列",
    "- reference_sanitized_seqID.fasta：项目级完整参考序列。",
    "- reference_sanitized_seqID.fasta.fai：上述 FASTA 的索引文件。",
    "",
    "二、参考序列子集工作流",
    refset_lines,
    "每个 refset 只使用该子集包含的参考序列进行比对，避免样本与无关的相似参考序列竞争。",
    "",
    "三、项目级 work 目录",
    "- work/0_fastq_input/：项目最初输入的 FASTQ 文件，未经过本项目 BAM 筛选。",
    "  文件按 Test_number/Test_number.fastq.gz 保存，目录中同时包含 fastq_input_manifest.csv。",
    "- work/0_fastq/：从经过筛选的 BAM 中重新提取的 FASTQ 文件。",
    "  这些 reads 已受到比对质量、参考序列区域、primary alignment 等条件的影响。",
    "- work/Bam/：项目样本的 BAM 和 BAM 索引文件。",
    "- work/Ab1/：根据 BAM 和参考序列生成的 AB1 格式峰图文件。",
    "- work/event_cache/：编辑事件分析产生的缓存文件。",
    "- work/QC/：项目级质量控制结果。",
    "  - work/QC/Read_length/：FASTQ reads 长度分布图。",
    "  - work/QC/IGV/：IGV 比对截图。",
    "- work/variant_table_full.xlsx：未应用组合事件过滤的编辑结果表。",
    "- work/variant_table_filtered.xlsx：应用编辑事件过滤条件后的编辑结果表。",
    "",
    "四、结果与可追溯性",
    "BAM、FASTQ、QC 图和编辑结果表应通过样本名及 refset 关系进行对应。",
    "不同 refset 的 BAM 不应在未检查参考序列字典兼容性的情况下直接合并。"
  )

  readme <- file.path(project_path, "README.txt")
  writeLines(lines, readme, useBytes = TRUE)
  normalizePath(readme, mustWork = TRUE)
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

# Split a gene-editing project into workflow runs that contain only the
# reference records used by the samples in that run. The input sample files
# are not modified; project-local CSVs are created for the workflow.
build_gene_editing_variant_plan <- function(sample_info_files, reference_info,
                                             references, result_path,
                                             sample_key_col, overwrite, dry_run) {
  projects <- names(sample_info_files)
  planned_files <- character()
  planned_references <- character()
  original_references <- character()
  reference_names_by_group <- list()
  groups_by_project <- stats::setNames(vector("list", length(projects)), projects)

  for (project in projects) {
    sample_info <- read_sample_info_table(sample_info_files[[project]])
    if (!sample_key_col %in% names(sample_info)) {
      stop("Sample information for project `", project, "` is missing `",
           sample_key_col, "` needed for reference-set grouping.",
           call. = FALSE)
    }
    project_reference_info <- reference_info[[project]]
    if (is.null(project_reference_info) ||
        !all(c("barcode", "ref_name") %in% names(project_reference_info))) {
      stop("Prepared gene-editing reference information for project `", project,
           "` is missing `barcode` or `ref_name`.", call. = FALSE)
    }
    reference_by_key <- split(
      as.character(project_reference_info$ref_name),
      as.character(project_reference_info$barcode)
    )
    sample_keys <- trimws(as.character(sample_info[[sample_key_col]]))
    reference_sets <- vapply(
      sample_keys,
      function(key) {
        values <- reference_by_key[[key]]
        if (is.null(values)) return(NA_character_)
        normalize_gene_editing_reference_set(paste(values, collapse = "|"))
      },
      character(1)
    )
    if (anyNA(reference_sets) || any(!nzchar(reference_sets))) {
      stop("Project `", project,
           "` contains an empty `Reference_name` and cannot be grouped.",
           call. = FALSE)
    }

    project_reference <- Biostrings::readDNAStringSet(references[[project]])
    original_references[[project]] <- normalizePath(
      references[[project]], mustWork = TRUE
    )
    available <- names(project_reference)
    used <- unique(unlist(strsplit(reference_sets, "\\|", fixed = FALSE),
                          use.names = FALSE))
    missing <- setdiff(used, available)
    if (length(missing) > 0L) {
      stop("Project `", project,
           "` uses reference sequence(s) not found in its FASTA: ",
           paste(missing, collapse = ", "), call. = FALSE)
    }

    by_set <- split(seq_len(nrow(sample_info)), reference_sets)
    group_names <- character(length(by_set))
    group_i <- 0L
    for (reference_set in names(by_set)) {
      group_i <- group_i + 1L
      execution_group <- paste0(project, "__refset_", sprintf("%02d", group_i))
      group_names[[group_i]] <- execution_group
      reference_names <- strsplit(reference_set, "\\|", fixed = FALSE)[[1L]]
      reference_subset <- project_reference[reference_names]

      if (isTRUE(dry_run)) {
        group_root <- file.path(tempdir(), "ontools_gene_editing_reference_groups",
                                execution_group)
      } else {
        group_root <- file.path(result_path, project, execution_group)
      }
      dir.create(group_root, recursive = TRUE, showWarnings = FALSE)
      reference_file <- file.path(group_root, "reference.fasta")
      sample_file <- file.path(group_root, "sample_info.csv")
      if (file.exists(reference_file) && !isTRUE(overwrite)) {
        stop("Reference-group FASTA already exists and `overwrite` is FALSE: ",
             reference_file, call. = FALSE)
      }
      if (file.exists(sample_file) && !isTRUE(overwrite)) {
        stop("Reference-group sample sheet already exists and `overwrite` is FALSE: ",
             sample_file, call. = FALSE)
      }
      Biostrings::writeXStringSet(reference_subset, filepath = reference_file,
                                  format = "fasta")
      utils::write.csv(sample_info[by_set[[reference_set]], , drop = FALSE],
                       file = sample_file, row.names = FALSE, quote = TRUE)
      planned_files[execution_group] <- sample_file
      planned_references[execution_group] <- normalizePath(
        reference_file, mustWork = TRUE
      )
      reference_names_by_group[[execution_group]] <- reference_names
    }
    groups_by_project[[project]] <- group_names
  }

  list(
    sample_info_files = planned_files,
    references = planned_references,
    groups_by_project = groups_by_project,
    original_references = original_references,
    reference_names_by_group = reference_names_by_group
  )
}

normalize_gene_editing_reference_set <- function(x) {
  values <- trimws(unlist(strsplit(as.character(x), "\\|", fixed = FALSE),
                          use.names = FALSE))
  values <- unique(values[!is.na(values) & nzchar(values)])
  if (length(values) == 0L) return(NA_character_)
  paste(sort(values), collapse = "|")
}

finalize_gene_editing_variant_results <- function(variant_raw, variant_plan,
                                                   projects, result_path,
                                                   dry_run) {
  project_values <- stats::setNames(vector("list", length(projects)), projects)
  project_status <- data.frame(
    group = projects,
    status = rep("failed", length(projects)),
    failed_step = NA_character_,
    message = NA_character_,
    stringsAsFactors = FALSE
  )

  for (i in seq_along(projects)) {
    project <- projects[[i]]
    execution_groups <- variant_plan$groups_by_project[[project]]
    execution_rows <- match(execution_groups, variant_raw$status$group)
    execution_status <- variant_raw$status$status[execution_rows]
    ok <- !is.na(execution_status) & execution_status %in%
      if (isTRUE(dry_run)) "dry_run" else "success"
    if (!all(ok)) {
      failed <- execution_groups[!ok]
      project_status$failed_step[[i]] <- "reference_group_analysis"
      project_status$message[[i]] <- paste(
        "Reference-group workflow failed:", paste(failed, collapse = ", ")
      )
      next
    }

    group_results <- variant_raw$groups[execution_groups]
    original <- Biostrings::readDNAStringSet(
      variant_plan$original_references[[project]]
    )
    # References not used by any sample are not present in a subgroup
    # workflow's sanitized FASTA. Give those records deterministic safe names
    # so the project-level mapping remains complete without aligning reads to
    # those unused references.
    sanitized_names <- stats::setNames(
      sanitize_gene_editing_reference_names(names(original)),
      names(original)
    )
    for (execution_group in execution_groups) {
      sanitized <- Biostrings::readDNAStringSet(
        variant_raw$groups[[execution_group]]$variant_reference
      )
      original_names <- variant_plan$reference_names_by_group[[execution_group]]
      if (length(sanitized) != length(original_names)) {
        stop("Workflow reference count changed for reference group `",
             execution_group, "` in project `", project, "`.", call. = FALSE)
      }
      if (!identical(unname(as.character(sanitized)),
                     unname(as.character(original[original_names])))) {
        stop("Workflow reference sequences changed for reference group `",
             execution_group, "` in project `", project, "`.", call. = FALSE)
      }
      sanitized_names[original_names] <- names(sanitized)
    }
    duplicate_names <- unique(sanitized_names[duplicated(sanitized_names)])
    if (length(duplicate_names) > 0L) {
      stop("Sanitized reference names collide in project `", project, "`: ",
           paste(duplicate_names, collapse = ", "), call. = FALSE)
    }
    combined <- original
    names(combined) <- unname(sanitized_names)

    combined_file <- if (isTRUE(dry_run)) {
      tempfile(paste0(project, "_reference_sanitized_"), fileext = ".fasta")
    } else {
      file.path(result_path, project, "reference_sanitized_seqID.fasta")
    }
    dir.create(dirname(combined_file), recursive = TRUE, showWarnings = FALSE)
    stale_index <- paste0(combined_file, ".fai")
    if (file.exists(stale_index)) unlink(stale_index, force = TRUE)
    Biostrings::writeXStringSet(combined, filepath = combined_file,
                                format = "fasta")

    bam_paths <- character()
    for (execution_group in execution_groups) {
      group_result <- variant_raw$groups[[execution_group]]
      manifest <- group_result$manifest
      bam_paths[manifest$sample_key] <- file.path(
        group_result$paths$out_dir,
        manifest$sample_key,
        "alignments",
        paste0(manifest$sample_key, ".aligned.sorted.bam")
      )
    }
    manifests <- lapply(group_results, function(x) x$manifest)
    workflows <- lapply(group_results, function(x) x$workflow)
    project_values[[project]] <- list(
      variant_reference = normalizePath(combined_file, mustWork = TRUE),
      sample_bam_paths = bam_paths,
      reference_groups = execution_groups,
      workflow_results = group_results,
      manifest = do.call(rbind, manifests),
      workflow = if (length(workflows) == 1L) workflows[[1L]] else workflows
    )
    project_status$status[[i]] <- if (isTRUE(dry_run)) "dry_run" else "success"
  }

  list(
    status = project_status,
    groups = project_values,
    execution = variant_raw
  )
}

sanitize_gene_editing_reference_names <- function(x) {
  value <- gsub("[^A-Za-z0-9_.-]+", "_", trimws(as.character(x)),
                perl = TRUE)
  value[is.na(value) | !nzchar(value)] <- "reference"
  value
}
