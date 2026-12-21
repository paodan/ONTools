#' Build project-specific variant deliveries from demultiplexed FASTQ files
#'
#' `make_variant_delivery_from_fastq()` starts after basecalling and
#' demultiplexing. It matches FASTQ files to sample information by a stable
#' sample key (by default `Test_number`), stages non-destructive symbolic links,
#' runs the reference-based amplicon workflow, and optionally creates QC plots,
#' variant tables, IGV snapshots, synthetic AB1 files, and delivery folders.
#'
#' The function is designed for identifiers such as `NS202611240133`. Legacy
#' directories such as `barcode01` and `barcode091` are also accepted. Sample
#' keys are preserved exactly; they are never converted to integers or renamed
#' to a different identifier scheme.
#'
#' @param fastq_dir Directory containing demultiplexed FASTQ inputs. A sample
#'   may be represented by a directory named exactly as its sample key, or by a
#'   `.fastq`, `.fq`, `.fastq.gz`, or `.fq.gz` file whose stem exactly equals
#'   the sample key. Sample directories may contain multiple FASTQ files.
#' @param sample_info_files Named character vector or named list of per-group
#'   sample-information CSV files, such as `prepare_sample_info(...)$files`.
#'   Names define analysis groups and must match `names(references)`.
#' @param references Named character vector or named list containing one
#'   existing reference FASTA per analysis group.
#' @param result_path Root directory for analysis results. By default, workflow
#'   output for group `x` is written to `result_path/x`; when
#'   `group_result_paths` is supplied, each group is written to its mapped
#'   output directory. Staged FASTQ links are written below each group output's
#'   `execution/input_fastq` directory.
#' @param group_result_paths Optional named character vector mapping each group
#'   name to its output directory. This is useful when groups such as
#'   `project__refset_01` must be nested below a project directory.
#' @param delivery_path Root directory for deliveries. Group `x` is delivered
#'   below `delivery_path/x/variant_results`.
#' @param sample_key_col Preferred sample-information column containing the
#'   sample key. Defaults to `"Test_number"`.
#' @param legacy_sample_key_cols Fallback columns considered, in order, when
#'   `sample_key_col` is absent. The default supports legacy `barcode` and
#'   `Barcode_ID` tables. `Barcode_ID` values ending in digits are converted to
#'   `barcode<digits>` only for this legacy fallback.
#' @param sample_key_pattern Regular expression used to validate input sample
#'   keys and discover workflow output directories. The default accepts
#'   `NS` followed by digits and `barcode` followed by digits.
#' @param min_read_length_col,max_read_length_col Columns containing workflow
#'   read-length limits. Every non-missing value within one group must agree.
#' @param run_source_qc Logical. Generate FASTQ statistics and a source FASTQ
#'   QC plot before running the workflow.
#' @param run_amplicon Logical. Run [run_wf_amplicon()] in reference mode.
#' @param make_variant_table Logical. Generate per-sample `variant.tsv` and a
#'   group-level `variant_all.tsv`.
#' @param run_filtered_qc Logical. Generate a FASTQ QC plot when FASTQ files are
#'   found under the completed workflow output.
#' @param run_igv Logical. Generate IGV snapshots.
#' @param make_ab1 Logical. Generate synthetic AB1 files.
#' @param collect_results Logical. Copy group results into `delivery_path`.
#' @param min_read_qual,min_n_reads,force_spoa_length_threshold,
#'   override_basecaller_cfg,profile,resume,amplicon_extra_args Parameters passed
#'   to [run_wf_amplicon()].
#' @param variant_vcf_name,variant_tsv_name,variant_all_name Names used when
#'   generating variant tables.
#' @param variant_columns Columns retained in generated variant tables.
#' @param flank_width Number of reference bases added upstream and downstream
#'   by the VCF reader.
#' @param source_qc_plot_args,filtered_qc_plot_args Named lists passed to
#'   [plot_fastq_statistics()].
#' @param seqkit Command or path used by [fastq_stats()] for source statistics.
#' @param igv,igv_format,igv_sort,igv_display,max_panel_height,use_xvfb,
#'   igv_primary_only,igv_workers IGV rendering options.
#' @param ab1_name_template,ab1_samtools,ab1_workers,igv_dir_name,ab1_dir_name
#'   Synthetic AB1 and output-directory options. `{barcode}` remains supported
#'   as a compatibility placeholder and is replaced by the sample key.
#' @param include_execution Logical. Include workflow execution files in the
#'   delivery when present.
#' @param overwrite Logical. Rebuild an existing staged FASTQ directory and
#'   replace delivery files.
#' @param continue_on_error Logical. If `TRUE`, record a failed group and
#'   continue with later groups. If `FALSE`, stop at the first error.
#' @param dry_run Logical. Validate inputs and construct staging/workflow plans
#'   without creating links or running external commands.
#' @param echo,wait,stdout,stderr Command-execution controls passed to wrapped
#'   workflow functions.
#'
#' @return Invisibly returns a list with `status`, one row per analysis group,
#'   and `groups`, a named list containing the FASTQ manifest, QC results,
#'   workflow result, variant-table summary, IGV/AB1 summaries, delivery plan,
#'   reference paths, and important directories for each group.
#'
#' @details
#' Matching is exact. For example, `NS20261124013` never matches
#' `NS202611240133`. If a direct `fastq_dir/<sample_key>` directory exists, all
#' FASTQ files below it are used. Otherwise the function searches recursively
#' for exactly one directory with that basename, then for files whose stem
#' exactly equals the key.
#'
#' Staged inputs are symbolic links, so original demultiplexed FASTQ files are
#' not moved or copied. The workflow sees the original sample key as its input
#' directory name, and downstream BAM/VCF/IGV/AB1 discovery uses the same key.
#'
#' Source QC is based entirely on FASTQ content and does not require a
#' `sequencing_summary.txt`. Old run-time/channel QC that depends on a numeric
#' barcode is intentionally not used.
#'
#' @examples
#' \dontrun{
#' prepared <- prepare_sample_info("run01/metadata/sample_info.xlsx")
#' editing <- prepare_edit_info(
#'   edit_info_file = c(PM001 = "PM001-editing.xlsx"),
#'   sample_info = prepared,
#'   result_path = "run01/results/gene_editing",
#'   delivery_path = "run01/delivery"
#' )
#'
#' result <- make_variant_delivery_from_fastq(
#'   fastq_dir = "run01/fastq_final",
#'   sample_info_files = prepared$files["PM001_Gene_Editing_500bp"],
#'   references = stats::setNames(
#'     editing$ref_file["PM001"],
#'     "PM001_Gene_Editing_500bp"
#'   ),
#'   result_path = "run01/results/variant",
#'   delivery_path = "run01/delivery"
#' )
#' }
#'
#' @seealso [prepare_sample_info()], [prepare_edit_info()],
#'   [make_variant_delivery()], [run_wf_amplicon()]
#' @export
make_variant_delivery_from_fastq <- function(
    fastq_dir,
    sample_info_files,
    references,
    result_path,
    delivery_path,
    group_result_paths = NULL,
    sample_key_col = "Test_number",
    legacy_sample_key_cols = c("barcode", "Barcode_ID"),
    sample_key_pattern = "^(NS[0-9]+|barcode[0-9]+)$",
    min_read_length_col = "Min_Read_Length",
    max_read_length_col = "Max_Read_Length",
    run_source_qc = TRUE,
    run_amplicon = TRUE,
    make_variant_table = TRUE,
    run_filtered_qc = TRUE,
    run_igv = TRUE,
    make_ab1 = TRUE,
    collect_results = TRUE,
    min_read_qual = 10,
    min_n_reads = 40,
    force_spoa_length_threshold = 2000,
    override_basecaller_cfg = "dna_r10.4.1_e8.2_400bps_sup@v5.2.0",
    profile = "standard",
    resume = TRUE,
    amplicon_extra_args = NULL,
    variant_vcf_name = "medaka.annotated.vcf.gz",
    variant_tsv_name = "variant.tsv",
    variant_all_name = "variant_all.tsv",
    variant_columns = c(
      "CHROM", "reference_name_original", "reference_name_sanitized",
      "POS", "REF", "ALT", "QUAL", "FILTER", "Type",
      "ref_depth_downsampled", "alt_depth_downsampled",
      "variant_percent", "sampleID",
      "ref_upstream_20bp", "ref_downstream_20bp"
    ),
    flank_width = 20,
    source_qc_plot_args = list(min_distance = 100, density_n = 1024),
    filtered_qc_plot_args = source_qc_plot_args,
    seqkit = "seqkit",
    igv = "/usr/local/bin/IGV_Linux_2.19.8/igv.sh",
    igv_format = "png",
    igv_sort = "base",
    igv_display = "collapse",
    max_panel_height = NULL,
    use_xvfb = FALSE,
    igv_primary_only = TRUE,
    igv_workers = NULL,
    ab1_name_template = "{barcode}.{reference}.synthetic.ab1",
    ab1_samtools = "samtools",
    ab1_workers = NULL,
    igv_dir_name = "IGV",
    ab1_dir_name = "AB1",
    include_execution = FALSE,
    overwrite = FALSE,
    continue_on_error = FALSE,
    dry_run = FALSE,
    echo = TRUE,
    wait = TRUE,
    stdout = "",
    stderr = "") {
  check_dir_arg(fastq_dir, "fastq_dir")
  check_scalar_character(result_path, "result_path")
  check_scalar_character(delivery_path, "delivery_path")
  check_scalar_character(sample_key_col, "sample_key_col")
  check_scalar_character(sample_key_pattern, "sample_key_pattern")
  check_scalar_character(min_read_length_col, "min_read_length_col")
  check_scalar_character(max_read_length_col, "max_read_length_col")
  check_scalar_character(seqkit, "seqkit")
  if (!is.character(legacy_sample_key_cols) || anyNA(legacy_sample_key_cols) ||
      any(!nzchar(legacy_sample_key_cols))) {
    stop("`legacy_sample_key_cols` must be a character vector without missing or empty values.",
         call. = FALSE)
  }
  if (!is.list(source_qc_plot_args) || is.null(names(source_qc_plot_args)) &&
      length(source_qc_plot_args) > 0L) {
    stop("`source_qc_plot_args` must be a named list.", call. = FALSE)
  }
  if (!is.list(filtered_qc_plot_args) || is.null(names(filtered_qc_plot_args)) &&
      length(filtered_qc_plot_args) > 0L) {
    stop("`filtered_qc_plot_args` must be a named list.", call. = FALSE)
  }
  logical_args <- list(
    run_source_qc = run_source_qc, run_amplicon = run_amplicon,
    make_variant_table = make_variant_table,
    run_filtered_qc = run_filtered_qc, run_igv = run_igv,
    make_ab1 = make_ab1, collect_results = collect_results,
    resume = resume, include_execution = include_execution,
    overwrite = overwrite, continue_on_error = continue_on_error,
    dry_run = dry_run, echo = echo, wait = wait,
    use_xvfb = use_xvfb, igv_primary_only = igv_primary_only
  )
  for (name in names(logical_args)) {
    check_logical_scalar(logical_args[[name]], name)
  }

  fastq_dir <- normalizePath(fastq_dir, mustWork = TRUE)
  sample_info_files <- validate_sample_info_file_list(sample_info_files)
  references <- validate_named_variant_references(references)
  groups <- names(sample_info_files)
  if (!setequal(groups, names(references))) {
    stop("`sample_info_files` and `references` must have exactly the same group names. ",
         "Sample groups: ", paste(groups, collapse = ", "),
         "; reference groups: ", paste(names(references), collapse = ", "),
         call. = FALSE)
  }
  references <- references[groups]

  nested_group_paths <- !is.null(group_result_paths)
  if (is.null(group_result_paths)) {
    group_result_paths <- stats::setNames(
      file.path(result_path, groups), groups
    )
  } else {
    if (!is.character(group_result_paths) ||
        is.null(names(group_result_paths)) ||
        !setequal(names(group_result_paths), groups) ||
        anyNA(group_result_paths) || any(!nzchar(group_result_paths))) {
      stop("`group_result_paths` must be a named path for every analysis group.",
           call. = FALSE)
    }
    group_result_paths <- group_result_paths[groups]
  }

  if (!isTRUE(dry_run)) {
    dir.create(result_path, recursive = TRUE, showWarnings = FALSE)
    dir.create(delivery_path, recursive = TRUE, showWarnings = FALSE)
  }
  result_path <- normalizePath(result_path, mustWork = FALSE)
  delivery_path <- normalizePath(delivery_path, mustWork = FALSE)

  values <- stats::setNames(vector("list", length(groups)), groups)
  status <- data.frame(
    group = groups,
    status = rep("pending", length(groups)),
    failed_step = NA_character_,
    message = NA_character_,
    stringsAsFactors = FALSE
  )

  run_group <- function(group) {
    sample_info_file <- sample_info_files[[group]]
    sample_info <- read_sample_info_table(sample_info_file)
    key_info <- resolve_variant_sample_keys(
      sample_info, sample_key_col, legacy_sample_key_cols,
      sample_key_pattern, group
    )
    sample_info$sample_key <- key_info$values
    limits <- resolve_variant_group_read_limits(
      sample_info, min_read_length_col, max_read_length_col, group
    )
    paths <- list(
      stage_dir = if (isTRUE(nested_group_paths)) {
        file.path(group_result_paths[[group]], "execution", "input_fastq")
      } else {
        file.path(result_path, "work", group, "input_fastq")
      },
      out_dir = group_result_paths[[group]],
      delivery_dir = file.path(delivery_path, group, "variant_results"),
      source_qc_dir = file.path(group_result_paths[[group]], "qc_source"),
      filtered_qc_dir = file.path(group_result_paths[[group]], "qc_filtered")
    )
    manifest <- stage_variant_fastqs_by_sample_key(
      fastq_dir = fastq_dir,
      sample_keys = unique(sample_info$sample_key),
      stage_dir = paths$stage_dir,
      overwrite = overwrite,
      dry_run = dry_run
    )
    if (!isTRUE(dry_run)) {
      dir.create(dirname(paths$stage_dir), recursive = TRUE, showWarnings = FALSE)
      utils::write.csv(
        manifest,
        file.path(dirname(paths$stage_dir), "fastq_manifest.csv"),
        row.names = FALSE
      )
    }

    source_qc <- NULL
    if (isTRUE(run_source_qc)) {
      source_qc <- run_variant_fastq_only_qc(
        manifest$staged,
        manifest$sample_key,
        paths$source_qc_dir,
        paste0(group, " source FASTQ"),
        source_qc_plot_args,
        seqkit,
        dry_run,
        echo,
        stderr
      )
    }

    workflow <- if (isTRUE(run_amplicon)) {
      run_wf_amplicon(
        fastq = paths$stage_dir,
        out_dir = paths$out_dir,
        reference = references[[group]],
        min_read_length = limits$min,
        max_read_length = limits$max,
        min_read_qual = min_read_qual,
        min_n_reads = min_n_reads,
        force_spoa_length_threshold = force_spoa_length_threshold,
        override_basecaller_cfg = override_basecaller_cfg,
        profile = profile,
        resume = resume,
        extra_args = amplicon_extra_args,
        dry_run = dry_run,
        echo = echo,
        wait = wait,
        stdout = stdout,
        stderr = stderr
      )
    } else {
      list(
        status = NA_integer_,
        paths = list(fastq = paths$stage_dir, out_dir = paths$out_dir,
                     reference = references[[group]])
      )
    }

    variant_reference <- resolve_wf_amplicon_variant_reference(
      result_dir = paths$out_dir,
      reference = references[[group]],
      variant_vcf_name = variant_vcf_name,
      dry_run = dry_run
    )
    variant_tables <- if (isTRUE(make_variant_table)) {
      make_wf_amplicon_variant_tables(
        result_dir = paths$out_dir,
        reference = variant_reference,
        original_reference = references[[group]],
        sample_key_pattern = sample_key_pattern,
        variant_vcf_name = variant_vcf_name,
        variant_tsv_name = variant_tsv_name,
        variant_all_name = variant_all_name,
        variant_columns = variant_columns,
        flank_width = flank_width,
        dry_run = dry_run
      )
    } else NULL

    filtered_qc <- NULL
    if (isTRUE(run_filtered_qc)) {
      filtered_fastqs <- if (dir.exists(paths$out_dir)) {
        list.files(
          paths$out_dir,
          pattern = "[.](fastq|fq)([.]gz)?$",
          recursive = TRUE, full.names = TRUE, ignore.case = TRUE
        )
      } else character()
      if (length(filtered_fastqs) > 0L) {
        filtered_keys <- variant_fastq_parent_keys(
          filtered_fastqs, sample_key_pattern
        )
        filtered_qc <- run_variant_fastq_only_qc(
          filtered_fastqs, filtered_keys, paths$filtered_qc_dir,
          paste0(group, " filtered FASTQ"), filtered_qc_plot_args,
          seqkit, dry_run, echo, stderr
        )
      } else if (!isTRUE(dry_run)) {
        warning("No filtered FASTQ files were found under workflow output for `",
                group, "`; filtered FASTQ QC was skipped.", call. = FALSE)
      }
    }

    igv_result <- if (isTRUE(run_igv)) {
      generate_variant_igv_snapshots(
        result_dir = paths$out_dir,
        reference = variant_reference,
        barcode_pattern = sample_key_pattern,
        format = igv_format, igv = igv, sort = igv_sort,
        display = igv_display, max_panel_height = max_panel_height,
        use_xvfb = use_xvfb, igv_dir_name = igv_dir_name,
        dry_run = dry_run, igv_workers = igv_workers,
        igv_primary_only = igv_primary_only
      )
    } else NULL

    ab1_result <- if (isTRUE(make_ab1)) {
      generate_variant_ab1_files(
        result_dir = paths$out_dir,
        reference = variant_reference,
        barcode_pattern = sample_key_pattern,
        ab1_name_template = ab1_name_template,
        ab1_dir_name = ab1_dir_name,
        samtools = ab1_samtools,
        overwrite = overwrite,
        dry_run = dry_run,
        echo = echo,
        stderr = stderr,
        ab1_workers = ab1_workers
      )
    } else NULL

    delivery <- if (isTRUE(collect_results)) {
      if (isTRUE(dry_run)) {
        data.frame(
          label = "delivery", source = paths$out_dir,
          destination = paths$delivery_dir, type = "directory",
          exists = dir.exists(paths$out_dir), copied = FALSE,
          stringsAsFactors = FALSE
        )
      } else {
        collect_variant_results(
          result_dir = paths$out_dir,
          output_dir = paths$delivery_dir,
          sample_map = sample_info_file,
          variant_all_name = variant_all_name,
          barcode_pattern = sample_key_pattern,
          fastq_pass_trim_dir = paths$stage_dir,
          include_execution = include_execution,
          include_igv = run_igv,
          include_ab1 = make_ab1,
          ab1_name_template = ab1_name_template,
          igv_dir_name = igv_dir_name,
          ab1_dir_name = ab1_dir_name,
          overwrite = overwrite
        )
      }
    } else NULL

    list(
      sample_key_column = key_info$column,
      sample_info = sample_info,
      manifest = manifest,
      source_qc = source_qc,
      workflow = workflow,
      variant_reference = variant_reference,
      variant_tables = variant_tables,
      filtered_qc = filtered_qc,
      igv = igv_result,
      ab1 = ab1_result,
      delivery = delivery,
      reference = references[[group]],
      paths = paths
    )
  }

  for (i in seq_along(groups)) {
    group <- groups[[i]]
    value <- tryCatch(
      list(ok = TRUE, value = run_group(group)),
      error = function(error) list(ok = FALSE, message = conditionMessage(error))
    )
    if (isTRUE(value$ok)) {
      values[[group]] <- value$value
      status$status[[i]] <- if (isTRUE(dry_run)) "dry_run" else "success"
    } else {
      status$status[[i]] <- "failed"
      status$message[[i]] <- value$message
      status$failed_step[[i]] <- "group_analysis"
      if (!isTRUE(continue_on_error)) {
        stop("Variant analysis failed for group `", group, "`: ",
             value$message, call. = FALSE)
      }
    }
  }

  invisible(list(status = status, groups = values))
}

validate_named_variant_references <- function(references) {
  if (is.list(references) && !is.data.frame(references)) {
    if (!all(vapply(references, is.character, logical(1))) ||
        !all(lengths(references) == 1L)) {
      stop("`references` list elements must each be one FASTA path.",
           call. = FALSE)
    }
    reference_names <- names(references)
    references <- unlist(references, use.names = FALSE)
    names(references) <- reference_names
  }
  if (!is.character(references) || length(references) < 1L ||
      anyNA(references) || any(!nzchar(references)) ||
      is.null(names(references)) || anyNA(names(references)) ||
      any(!nzchar(names(references)))) {
    stop("`references` must be a non-empty named vector of FASTA paths.",
         call. = FALSE)
  }
  if (anyDuplicated(names(references))) {
    stop("Names in `references` must be unique.", call. = FALSE)
  }
  missing <- references[!file.exists(references)]
  if (length(missing) > 0L) {
    stop("Reference FASTA does not exist: ", missing[[1L]], call. = FALSE)
  }
  reference_names <- names(references)
  references <- normalizePath(references, mustWork = TRUE)
  names(references) <- reference_names
  references
}

resolve_variant_sample_keys <- function(sample_info, preferred, legacy,
                                        pattern, group) {
  candidates <- unique(c(preferred, legacy))
  column <- candidates[candidates %in% names(sample_info)][1L]
  if (is.na(column)) {
    stop("Sample information for `", group,
         "` has none of these sample-key columns: ",
         paste(candidates, collapse = ", "), call. = FALSE)
  }
  values <- trimws(as.character(sample_info[[column]]))
  if (identical(column, "Barcode_ID")) {
    suffix <- regmatches(values, regexpr("[0-9]+$", values, perl = TRUE))
    invalid <- !grepl("[0-9]+$", values)
    if (any(invalid)) {
      stop("Legacy `Barcode_ID` values must end in digits for group `", group,
           "`: ", paste(values[invalid], collapse = ", "), call. = FALSE)
    }
    values <- paste0("barcode", suffix)
  }
  invalid <- is.na(values) | !nzchar(values) |
    !grepl(pattern, values, perl = TRUE)
  if (any(invalid)) {
    stop("Invalid sample key(s) in group `", group, "`: ",
         paste(unique(values[invalid]), collapse = ", "),
         ". Expected pattern: ", pattern, call. = FALSE)
  }
  unsafe <- values %in% c(".", "..") | grepl("[/\\\\]", values)
  if (any(unsafe)) {
    stop("Unsafe sample key(s) in group `", group, "`: ",
         paste(unique(values[unsafe]), collapse = ", "), call. = FALSE)
  }
  list(column = column, values = values)
}

resolve_variant_group_read_limits <- function(sample_info, min_col, max_col,
                                              group) {
  missing <- setdiff(c(min_col, max_col), names(sample_info))
  if (length(missing) > 0L) {
    stop("Sample information for `", group, "` is missing read-length column(s): ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  resolve_one <- function(column) {
    values <- suppressWarnings(as.numeric(sample_info[[column]]))
    values <- unique(values[!is.na(values)])
    if (length(values) != 1L || !is.finite(values) || values <= 0 ||
        values != as.integer(values)) {
      stop("`", column, "` must contain one shared positive whole-number value ",
           "within group `", group, "`.", call. = FALSE)
    }
    as.integer(values)
  }
  min_value <- resolve_one(min_col)
  max_value <- resolve_one(max_col)
  if (min_value > max_value) {
    stop("Minimum read length exceeds maximum for group `", group, "`.",
         call. = FALSE)
  }
  list(min = min_value, max = max_value)
}

stage_variant_fastqs_by_sample_key <- function(fastq_dir, sample_keys,
                                               stage_dir, overwrite, dry_run) {
  rows <- list()
  k <- 0L
  for (sample_key in sample_keys) {
    sources <- find_variant_sample_fastqs(fastq_dir, sample_key)
    if (length(sources) < 1L) {
      stop("No FASTQ input was found for sample key `", sample_key, "`.",
           call. = FALSE)
    }
    for (j in seq_along(sources)) {
      source <- sources[[j]]
      target_name <- basename(source)
      if (any(vapply(rows, function(x) identical(x$staged, file.path(
        stage_dir, sample_key, target_name
      )), logical(1)))) {
        target_name <- paste0(sprintf("%04d", j), "_", target_name)
      }
      target <- file.path(stage_dir, sample_key, target_name)
      created <- FALSE
      if (!isTRUE(dry_run)) {
        dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
        link_target <- Sys.readlink(target)
        has_link <- !is.na(link_target) && nzchar(link_target)
        if (file.exists(target) || has_link) {
          same <- tryCatch(
            identical(normalizePath(target, mustWork = TRUE), source),
            error = function(error) FALSE
          )
          if (!same && !isTRUE(overwrite)) {
            stop("Staged FASTQ already exists and points elsewhere: ", target,
                 call. = FALSE)
          }
          if (!same && isTRUE(overwrite)) unlink(target, force = TRUE)
          created <- same
        }
        link_target <- Sys.readlink(target)
        has_link <- !is.na(link_target) && nzchar(link_target)
        if (!file.exists(target) && !has_link) {
          created <- file.symlink(source, target)
          if (!created) stop("Failed to create FASTQ symbolic link: ", target,
                             call. = FALSE)
        }
      }
      k <- k + 1L
      rows[[k]] <- data.frame(
        sample_key = sample_key,
        source = source,
        staged = target,
        source_exists = TRUE,
        linked = created,
        status = if (isTRUE(dry_run)) "dry_run" else "staged",
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows)
}

find_variant_sample_fastqs <- function(fastq_dir, sample_key) {
  fastq_pattern <- "[.](fastq|fq)([.]gz)?$"
  direct_dir <- file.path(fastq_dir, sample_key)
  candidate_dirs <- if (dir.exists(direct_dir)) {
    direct_dir
  } else {
    dirs <- list.dirs(fastq_dir, recursive = TRUE, full.names = TRUE)
    dirs[basename(dirs) == sample_key]
  }
  if (length(candidate_dirs) > 1L) {
    stop("Multiple FASTQ directories exactly match sample key `", sample_key,
         "`: ", paste(candidate_dirs, collapse = ", "), call. = FALSE)
  }
  if (length(candidate_dirs) == 1L) {
    files <- list.files(candidate_dirs, pattern = fastq_pattern,
                        recursive = TRUE, full.names = TRUE,
                        ignore.case = TRUE)
    return(sort(normalizePath(files, mustWork = TRUE)))
  }
  files <- list.files(fastq_dir, pattern = fastq_pattern, recursive = TRUE,
                      full.names = TRUE, ignore.case = TRUE)
  stem <- sub("[.](fastq|fq)([.]gz)?$", "", basename(files),
              ignore.case = TRUE)
  files <- files[stem == sample_key]
  sort(normalizePath(files, mustWork = TRUE))
}

run_variant_fastq_only_qc <- function(fastqs, sample_keys, output_dir, title,
                                      plot_args, seqkit, dry_run, echo, stderr) {
  if (isTRUE(dry_run)) {
    return(list(
      status = "dry_run",
      fastqs = fastqs,
      sample_keys = sample_keys,
      plot = file.path(output_dir, "fastq_statistics.png"),
      table = file.path(output_dir, "fastq_statistics.tsv")
    ))
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  stats <- fastq_stats(
    fastq = fastqs,
    output_tsv = file.path(output_dir, "fastq_statistics.tsv"),
    seqkit = seqkit,
    echo = echo,
    stderr = stderr
  )
  plot <- do.call(
    plot_fastq_statistics,
    c(list(
      fastqs = fastqs,
      title = title,
      barcode_column = "source_file",
      sample_names = sample_keys
    ), plot_args)
  )
  plot_file <- file.path(output_dir, "fastq_statistics.png")
  ggplot2::ggsave(plot_file, plot = plot, width = 10, height = 8)
  list(status = "written", stats = stats, plot = plot_file,
       table = file.path(output_dir, "fastq_statistics.tsv"))
}

variant_fastq_parent_keys <- function(fastqs, pattern) {
  vapply(fastqs, function(path) {
    parts <- strsplit(normalizePath(path, mustWork = TRUE),
                      .Platform$file.sep, fixed = TRUE)[[1L]]
    matches <- parts[grepl(pattern, parts, perl = TRUE)]
    if (length(matches) == 0L) basename(path) else matches[[length(matches)]]
  }, character(1))
}
