#' Import sequence data into a QIIME 2 artifact
#'
#' `qiime_import_fastq()` wraps `qiime tools import`. The input can be a FASTQ
#' manifest file or a directory supported by the selected QIIME 2 input format.
#'
#' @param input_path Existing input file or directory.
#' @param output_qza Output QIIME 2 artifact (`.qza`).
#' @param type QIIME 2 semantic type.
#' @param input_format QIIME 2 input format. Set to `NULL` to let QIIME 2 infer
#'   the format when possible.
#' @param validate_level Optional QIIME 2 validation level, such as `"max"` or
#'   `"min"`.
#' @param extra_args Optional character vector appended to the QIIME 2 command.
#' @param qiime QIIME 2 command name or executable path.
#' @param conda_env Optional Conda environment. When supplied, the command is
#'   run as `conda run -n <conda_env> qiime ...`.
#' @param conda Conda executable name or path.
#' @param dry_run Logical. Return the planned command without executing it.
#' @param echo Logical. Print the planned command.
#' @param stdout,stderr Values passed to [system2()].
#'
#' @return Invisibly returns a command-result list containing `status`,
#'   `command`, `args`, `command_string`, and `paths`.
#'
#' @examples
#' manifest <- tempfile(fileext = ".tsv")
#' writeLines(c("sample-id\tababsolute-filepath\tabdirection",
#'              "sample1\tab/tmp/sample1.fastq.gz\tabforward"), manifest)
#' res <- qiime_import_fastq(
#'   manifest, tempfile(fileext = ".qza"), dry_run = TRUE, echo = FALSE
#' )
#' res$command_string
#'
#' @export
qiime_import_fastq <- function(
    input_path,
    output_qza,
    type = "SampleData[SequencesWithQuality]",
    input_format = "SingleEndFastqManifestPhred33V2",
    validate_level = NULL,
    extra_args = NULL,
    qiime = "qiime",
    conda_env = NULL,
    conda = "conda",
    dry_run = FALSE,
    echo = TRUE,
    stdout = "",
    stderr = "") {
  qiime_check_existing_path(input_path, "input_path")
  qiime_check_output_path(output_qza, "output_qza", create_dir = TRUE)
  check_scalar_character(type, "type")
  qiime_check_optional_character(input_format, "input_format")
  qiime_check_optional_character(validate_level, "validate_level")

  input_path <- normalizePath(input_path, mustWork = TRUE)
  output_qza <- normalizePath(output_qza, mustWork = FALSE)
  args <- c("tools", "import", "--type", type, "--input-path", input_path)
  if (!is.null(input_format)) {
    args <- c(args, "--input-format", input_format)
  }
  args <- c(args, "--output-path", output_qza)
  if (!is.null(validate_level)) {
    args <- c(args, "--validate-level", validate_level)
  }
  args <- c(args, qiime_validate_extra_args(extra_args))

  qiime_execute(
    args = args,
    paths = list(input_path = input_path, output_qza = output_qza),
    qiime = qiime,
    conda_env = conda_env,
    conda = conda,
    dry_run = dry_run,
    echo = echo,
    stdout = stdout,
    stderr = stderr
  )
}

#' Dereplicate sequences with the QIIME 2 VSEARCH plugin
#'
#' Wraps `qiime vsearch dereplicate-sequences` to collapse identical sequences
#' and create a feature table and representative sequences.
#'
#' @param sequences Input `SampleData[...]` QIIME 2 artifact.
#' @param output_table Output dereplicated feature-table artifact.
#' @param output_sequences Output representative-sequence artifact.
#' @param derep_prefix Logical. Merge a sequence with a longer sequence when it
#'   is an identical prefix.
#' @param min_seq_length Minimum retained sequence length.
#' @param min_unique_size Minimum abundance after dereplication.
#' @inheritParams qiime_import_fastq
#'
#' @return Invisibly returns a command-result list.
#'
#' @examples
#' demux <- tempfile(fileext = ".qza")
#' writeLines("placeholder", demux)
#' res <- qiime_vsearch_dereplicate(
#'   demux,
#'   tempfile(fileext = ".qza"),
#'   tempfile(fileext = ".qza"),
#'   dry_run = TRUE,
#'   echo = FALSE
#' )
#' res$args
#'
#' @export
qiime_vsearch_dereplicate <- function(
    sequences,
    output_table,
    output_sequences,
    derep_prefix = FALSE,
    min_seq_length = 1L,
    min_unique_size = 1L,
    extra_args = NULL,
    qiime = "qiime",
    conda_env = NULL,
    conda = "conda",
    dry_run = FALSE,
    echo = TRUE,
    stdout = "",
    stderr = "") {
  check_file_arg(sequences, "sequences")
  qiime_check_output_path(output_table, "output_table", create_dir = TRUE)
  qiime_check_output_path(output_sequences, "output_sequences", create_dir = TRUE)
  check_logical_scalar(derep_prefix, "derep_prefix")
  min_seq_length <- validate_positive_integer(min_seq_length, "min_seq_length")
  min_unique_size <- validate_positive_integer(min_unique_size, "min_unique_size")

  sequences <- normalizePath(sequences, mustWork = TRUE)
  output_table <- normalizePath(output_table, mustWork = FALSE)
  output_sequences <- normalizePath(output_sequences, mustWork = FALSE)
  args <- c(
    "vsearch", "dereplicate-sequences",
    "--i-sequences", sequences,
    "--p-min-seq-length", as.character(min_seq_length),
    "--p-min-unique-size", as.character(min_unique_size)
  )
  if (isTRUE(derep_prefix)) {
    args <- c(args, "--p-derep-prefix")
  }
  args <- c(
    args,
    "--o-dereplicated-table", output_table,
    "--o-dereplicated-sequences", output_sequences,
    qiime_validate_extra_args(extra_args)
  )

  qiime_execute(
    args = args,
    paths = list(
      sequences = sequences,
      output_table = output_table,
      output_sequences = output_sequences
    ),
    qiime = qiime,
    conda_env = conda_env,
    conda = conda,
    dry_run = dry_run,
    echo = echo,
    stdout = stdout,
    stderr = stderr
  )
}

#' Cluster features de novo with the QIIME 2 VSEARCH plugin
#'
#' Wraps `qiime vsearch cluster-features-de-novo`. At the default identity of
#' `0.97`, the result is commonly described as a 97% OTU table.
#'
#' @param table Input `FeatureTable[Frequency]` artifact.
#' @param sequences Input `FeatureData[Sequence]` artifact corresponding to
#'   `table`.
#' @param output_table Output clustered feature-table artifact.
#' @param output_sequences Output centroid-sequence artifact.
#' @param perc_identity Clustering identity in the interval `(0, 1]`.
#' @param strand Search `"plus"` only or `"both"` strands.
#' @param threads Number of threads. QIIME 2 accepts zero to use all CPUs.
#' @inheritParams qiime_import_fastq
#'
#' @return Invisibly returns a command-result list.
#'
#' @examples
#' table <- tempfile(fileext = ".qza")
#' seqs <- tempfile(fileext = ".qza")
#' writeLines("placeholder", table)
#' writeLines("placeholder", seqs)
#' res <- qiime_vsearch_cluster_denovo(
#'   table, seqs,
#'   tempfile(fileext = ".qza"), tempfile(fileext = ".qza"),
#'   dry_run = TRUE, echo = FALSE
#' )
#' res$args
#'
#' @export
qiime_vsearch_cluster_denovo <- function(
    table,
    sequences,
    output_table,
    output_sequences,
    perc_identity = 0.97,
    strand = c("plus", "both"),
    threads = 1L,
    extra_args = NULL,
    qiime = "qiime",
    conda_env = NULL,
    conda = "conda",
    dry_run = FALSE,
    echo = TRUE,
    stdout = "",
    stderr = "") {
  check_file_arg(table, "table")
  check_file_arg(sequences, "sequences")
  qiime_check_output_path(output_table, "output_table", create_dir = TRUE)
  qiime_check_output_path(output_sequences, "output_sequences", create_dir = TRUE)
  if (!is.numeric(perc_identity) || length(perc_identity) != 1L ||
      is.na(perc_identity) || !is.finite(perc_identity) ||
      perc_identity <= 0 || perc_identity > 1) {
    stop("`perc_identity` must be a number in (0, 1].", call. = FALSE)
  }
  strand <- match.arg(strand)
  threads <- qiime_validate_nonnegative_integer(threads, "threads")

  table <- normalizePath(table, mustWork = TRUE)
  sequences <- normalizePath(sequences, mustWork = TRUE)
  output_table <- normalizePath(output_table, mustWork = FALSE)
  output_sequences <- normalizePath(output_sequences, mustWork = FALSE)
  args <- c(
    "vsearch", "cluster-features-de-novo",
    "--i-table", table,
    "--i-sequences", sequences,
    "--p-perc-identity", as.character(perc_identity),
    "--p-strand", strand,
    "--p-threads", as.character(threads),
    "--o-clustered-table", output_table,
    "--o-clustered-sequences", output_sequences,
    qiime_validate_extra_args(extra_args)
  )

  qiime_execute(
    args = args,
    paths = list(
      table = table,
      sequences = sequences,
      output_table = output_table,
      output_sequences = output_sequences
    ),
    qiime = qiime,
    conda_env = conda_env,
    conda = conda,
    dry_run = dry_run,
    echo = echo,
    stdout = stdout,
    stderr = stderr
  )
}

#' Assign taxonomy with a pre-trained QIIME 2 classifier
#'
#' Wraps `qiime feature-classifier classify-sklearn`.
#'
#' @param sequences Input representative-sequence artifact.
#' @param classifier Pre-trained `TaxonomicClassifier` artifact.
#' @param output_taxonomy Output `FeatureData[Taxonomy]` artifact.
#' @param reads_per_batch Positive integer or `"auto"`.
#' @param n_jobs Number of concurrent worker processes; zero uses all CPUs.
#' @param confidence Number in `[0, 1]` or `"disable"`.
#' @param read_orientation One of `"auto"`, `"same"`,
#'   `"reverse-complement"`, or `"both"`.
#' @param pre_dispatch Optional joblib pre-dispatch expression, for example
#'   `"2*n_jobs"` or `"all"`.
#' @inheritParams qiime_import_fastq
#'
#' @return Invisibly returns a command-result list.
#'
#' @examples
#' seqs <- tempfile(fileext = ".qza")
#' classifier <- tempfile(fileext = ".qza")
#' writeLines("placeholder", seqs)
#' writeLines("placeholder", classifier)
#' res <- qiime_assign_taxonomy(
#'   seqs, classifier, tempfile(fileext = ".qza"),
#'   dry_run = TRUE, echo = FALSE
#' )
#' res$args
#'
#' @export
qiime_assign_taxonomy <- function(
    sequences,
    classifier,
    output_taxonomy,
    reads_per_batch = "auto",
    n_jobs = 1L,
    confidence = 0.7,
    read_orientation = c("auto", "same", "reverse-complement", "both"),
    pre_dispatch = NULL,
    extra_args = NULL,
    qiime = "qiime",
    conda_env = NULL,
    conda = "conda",
    dry_run = FALSE,
    echo = TRUE,
    stdout = "",
    stderr = "") {
  check_file_arg(sequences, "sequences")
  check_file_arg(classifier, "classifier")
  qiime_check_output_path(output_taxonomy, "output_taxonomy", create_dir = TRUE)
  reads_per_batch <- qiime_validate_positive_integer_or_auto(
    reads_per_batch, "reads_per_batch"
  )
  n_jobs <- qiime_validate_nonnegative_integer(n_jobs, "n_jobs")
  confidence <- qiime_validate_confidence(confidence)
  read_orientation <- match.arg(read_orientation)
  qiime_check_optional_character(pre_dispatch, "pre_dispatch")

  sequences <- normalizePath(sequences, mustWork = TRUE)
  classifier <- normalizePath(classifier, mustWork = TRUE)
  output_taxonomy <- normalizePath(output_taxonomy, mustWork = FALSE)
  args <- c(
    "feature-classifier", "classify-sklearn",
    "--i-reads", sequences,
    "--i-classifier", classifier,
    "--p-reads-per-batch", as.character(reads_per_batch),
    "--p-n-jobs", as.character(n_jobs),
    "--p-confidence", as.character(confidence),
    "--p-read-orientation", read_orientation
  )
  if (!is.null(pre_dispatch)) {
    args <- c(args, "--p-pre-dispatch", pre_dispatch)
  }
  args <- c(
    args,
    "--o-classification", output_taxonomy,
    qiime_validate_extra_args(extra_args)
  )

  qiime_execute(
    args = args,
    paths = list(
      sequences = sequences,
      classifier = classifier,
      output_taxonomy = output_taxonomy
    ),
    qiime = qiime,
    conda_env = conda_env,
    conda = conda,
    dry_run = dry_run,
    echo = echo,
    stdout = stdout,
    stderr = stderr
  )
}

#' Export data from a QIIME 2 artifact or visualization
#'
#' Wraps `qiime tools export`. Exported files do not retain QIIME 2 provenance,
#' so the original `.qza` or `.qzv` should also be retained.
#'
#' @param input_qza Input `.qza` or `.qzv` file.
#' @param output_dir Output directory. It is created when necessary.
#' @inheritParams qiime_import_fastq
#'
#' @return Invisibly returns a command-result list.
#'
#' @examples
#' artifact <- tempfile(fileext = ".qza")
#' writeLines("placeholder", artifact)
#' res <- qiime_export_results(
#'   artifact, tempfile("qiime-export-"), dry_run = TRUE, echo = FALSE
#' )
#' res$args
#'
#' @export
qiime_export_results <- function(
    input_qza,
    output_dir,
    extra_args = NULL,
    qiime = "qiime",
    conda_env = NULL,
    conda = "conda",
    dry_run = FALSE,
    echo = TRUE,
    stdout = "",
    stderr = "") {
  check_file_arg(input_qza, "input_qza")
  check_scalar_character(output_dir, "output_dir")
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }
  if (!dir.exists(output_dir)) {
    stop("Could not create `output_dir`: ", output_dir, call. = FALSE)
  }

  input_qza <- normalizePath(input_qza, mustWork = TRUE)
  output_dir <- normalizePath(output_dir, mustWork = TRUE)
  args <- c(
    "tools", "export",
    "--input-path", input_qza,
    "--output-path", output_dir,
    qiime_validate_extra_args(extra_args)
  )

  qiime_execute(
    args = args,
    paths = list(input_qza = input_qza, output_dir = output_dir),
    qiime = qiime,
    conda_env = conda_env,
    conda = conda,
    dry_run = dry_run,
    echo = echo,
    stdout = stdout,
    stderr = stderr
  )
}

#' Compute and export multiple QIIME 2 alpha-diversity metrics
#'
#' `qiime_diversity_alpha()` runs `qiime diversity alpha` once per requested
#' metric, exports each `SampleData[AlphaDiversity]` artifact to a named TSV
#' file, and combines all metrics by sample identifier. Calculations can run in
#' parallel on Unix-like systems.
#'
#' The function writes `<metric>.qza` and `<metric>.tsv` for every metric, plus
#' `alpha_diversity_all.csv` and `alpha_diversity_all.tsv` in `outpath`.
#'
#' @param qza_otu_table_final Existing QIIME 2 `FeatureTable` artifact.
#' @param outpath Output directory.
#' @param metrics Unique, non-empty character vector of alpha-diversity metric
#'   names accepted by `qiime diversity alpha`.
#' @param mc.cores Number of metrics to calculate concurrently. On Windows,
#'   values greater than one are reduced to one because forked processing is
#'   unavailable.
#' @param qiime QIIME 2 command name or executable path.
#' @param conda_env Optional Conda environment. Defaults to
#'   `"rachis-qiime2-2026.10"`. Set to `NULL` to call `qiime` directly.
#' @param conda Conda executable name or path.
#' @param echo Logical. Print planned QIIME 2 commands.
#' @param stdout,stderr Values passed to [system2()].
#'
#' @return A data frame with one row per sample and one column per metric.
#'
#' @examples
#' \dontrun{
#' alpha <- qiime_diversity_alpha(
#'   "otu-table-final.qza",
#'   "alpha_diversity",
#'   metrics = c("shannon", "chao1", "simpson", "dominance"),
#'   mc.cores = 4
#' )
#' }
#'
#' @export
qiime_diversity_alpha <- function(
    qza_otu_table_final,
    outpath,
    metrics = c(
      "shannon", "chao1", "gini_index", "simpson", "fisher_alpha",
      "dominance"
    ),
    mc.cores = parallel::detectCores(),
    qiime = "qiime",
    conda_env = "rachis-qiime2-2026.10",
    conda = "conda",
    echo = TRUE,
    stdout = "",
    stderr = "") {
  check_file_arg(qza_otu_table_final, "qza_otu_table_final")
  check_scalar_character(outpath, "outpath")
  if (!is.character(metrics) || length(metrics) < 1L || anyNA(metrics) ||
      any(!nzchar(metrics))) {
    stop("`metrics` must be a non-empty character vector without missing values.",
         call. = FALSE)
  }
  if (anyDuplicated(metrics)) {
    stop("`metrics` must contain unique values.", call. = FALSE)
  }
  mc.cores <- validate_positive_integer(mc.cores, "mc.cores")
  check_scalar_character(qiime, "qiime")
  check_scalar_character(conda, "conda")
  qiime_check_optional_character(conda_env, "conda_env")
  check_logical_scalar(echo, "echo")

  dir.create(outpath, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(outpath)) {
    stop("Could not create `outpath`: ", outpath, call. = FALSE)
  }
  qza_otu_table_final <- normalizePath(qza_otu_table_final, mustWork = TRUE)
  outpath <- normalizePath(outpath, mustWork = TRUE)

  if (.Platform$OS.type == "windows" && mc.cores > 1L) {
    warning("Parallel metric calculation is unavailable on Windows; using one core.",
            call. = FALSE)
    mc.cores <- 1L
  }
  mc.cores <- min(mc.cores, length(metrics))

  calculation_results <- parallel::mclapply(
    stats::setNames(metrics, metrics),
    function(metric_name) {
      output_qza <- file.path(outpath, paste0(metric_name, ".qza"))
      tryCatch({
        command_result <- qiime_execute(
          args = c(
            "diversity", "alpha",
            "--i-table", qza_otu_table_final,
            "--p-metric", metric_name,
            "--o-alpha-diversity", output_qza
          ),
          paths = list(
            input_table = qza_otu_table_final,
            output_qza = output_qza
          ),
          qiime = qiime,
          conda_env = conda_env,
          conda = conda,
          dry_run = FALSE,
          echo = echo,
          stdout = stdout,
          stderr = stderr
        )
        list(ok = TRUE, path = output_qza, command = command_result)
      }, error = function(e) {
        list(ok = FALSE, metric = metric_name, error = conditionMessage(e))
      })
    },
    mc.cores = mc.cores
  )

  failed <- !vapply(calculation_results, function(x) isTRUE(x$ok), logical(1))
  if (any(failed)) {
    failures <- vapply(
      calculation_results[failed],
      function(x) paste0(x$metric, ": ", x$error),
      character(1)
    )
    stop(
      "QIIME 2 alpha-diversity calculation failed for: ",
      paste(failures, collapse = "; "),
      call. = FALSE
    )
  }

  qza_files <- vapply(calculation_results, `[[`, character(1), "path")
  missing_qza <- !file.exists(qza_files)
  if (any(missing_qza)) {
    stop(
      "QIIME 2 did not create the expected artifact(s): ",
      paste(qza_files[missing_qza], collapse = ", "),
      call. = FALSE
    )
  }

  alpha_diversity <- lapply(metrics, function(metric_name) {
    export_dir <- tempfile(
      pattern = paste0(metric_name, "-export-"),
      tmpdir = outpath
    )
    dir.create(export_dir, recursive = TRUE, showWarnings = FALSE)
    on.exit(unlink(export_dir, recursive = TRUE, force = TRUE), add = TRUE)

    qiime_execute(
      args = c(
        "tools", "export",
        "--input-path", qza_files[[metric_name]],
        "--output-path", export_dir
      ),
      paths = list(
        input_qza = qza_files[[metric_name]],
        output_dir = export_dir
      ),
      qiime = qiime,
      conda_env = conda_env,
      conda = conda,
      dry_run = FALSE,
      echo = echo,
      stdout = stdout,
      stderr = stderr
    )

    exported_tsv <- file.path(export_dir, "alpha-diversity.tsv")
    if (!file.exists(exported_tsv)) {
      stop(
        "QIIME 2 export did not create `alpha-diversity.tsv` for metric `",
        metric_name, "`.",
        call. = FALSE
      )
    }
    result <- qiime_read_alpha_diversity_tsv(exported_tsv, metric_name)
    utils::write.table(
      result,
      file = file.path(outpath, paste0(metric_name, ".tsv")),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )
    result
  })
  names(alpha_diversity) <- metrics

  alpha_diversity_all <- Reduce(qiime_full_join_by_sample, alpha_diversity)
  utils::write.csv(
    alpha_diversity_all,
    file = file.path(outpath, "alpha_diversity_all.csv"),
    row.names = FALSE
  )
  utils::write.table(
    alpha_diversity_all,
    file = file.path(outpath, "alpha_diversity_all.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  alpha_diversity_all
}

#' Read one or more QIIME 2 artifacts into R
#'
#' Uses `qiime2R::read_qza()` to preserve artifact metadata and provenance while
#' making the contained data available in R.
#'
#' @param qza Character vector of existing `.qza` files.
#' @param names Optional unique names for returned artifacts. File stems are
#'   used by default.
#' @param tmp Temporary directory passed to `qiime2R::read_qza()`.
#' @param remove Logical passed as the `rm` argument to
#'   `qiime2R::read_qza()`.
#' @param simplify Logical. If `TRUE` and one file is supplied, return that
#'   artifact directly; otherwise return a named list.
#'
#' @return A `qiime2R` artifact object or a named list of artifact objects.
#'
#' @examples
#' \dontrun{
#' result <- qiime_read_results(c(
#'   table = "otu-table-97.qza",
#'   taxonomy = "taxonomy.qza"
#' ))
#' result$table$data
#' }
#'
#' @export
qiime_read_results <- function(qza,
                               names = NULL,
                               tmp = tempdir(),
                               remove = TRUE,
                               simplify = TRUE) {
  if (!is.character(qza) || length(qza) < 1L || anyNA(qza) || any(!nzchar(qza))) {
    stop("`qza` must be a non-empty character vector without missing values.",
         call. = FALSE)
  }
  missing_qza <- !file.exists(qza) | dir.exists(qza)
  if (any(missing_qza)) {
    stop("QIIME 2 artifact does not exist: ", qza[which(missing_qza)[1L]],
         call. = FALSE)
  }
  check_scalar_character(tmp, "tmp")
  check_logical_scalar(remove, "remove")
  check_logical_scalar(simplify, "simplify")
  if (!dir.exists(tmp)) {
    dir.create(tmp, recursive = TRUE, showWarnings = FALSE)
  }
  if (!dir.exists(tmp)) {
    stop("Could not create `tmp`: ", tmp, call. = FALSE)
  }
  if (!requireNamespace("qiime2R", quietly = TRUE)) {
    stop(
      "Package `qiime2R` is required. Install it with ",
      "`remotes::install_github(\"jbisanz/qiime2R\")`.",
      call. = FALSE
    )
  }

  qza <- normalizePath(qza, mustWork = TRUE)
  artifact_names <- qiime_result_names(qza, names)
  results <- lapply(qza, function(path) {
    qiime2R::read_qza(file = path, tmp = tmp, rm = remove)
  })
  names(results) <- artifact_names

  if (isTRUE(simplify) && length(results) == 1L) {
    return(results[[1L]])
  }
  results
}

qiime_execute <- function(args,
                          paths,
                          qiime,
                          conda_env,
                          conda,
                          dry_run,
                          echo,
                          stdout,
                          stderr) {
  check_scalar_character(qiime, "qiime")
  check_scalar_character(conda, "conda")
  qiime_check_optional_character(conda_env, "conda_env")
  check_logical_scalar(dry_run, "dry_run")
  check_logical_scalar(echo, "echo")
  call <- dehost_fastq_external_call(qiime, args, conda_env, conda)
  command_string <- paste(
    c(shQuote(call$command), shQuote(call$args)),
    collapse = " "
  )
  if (isTRUE(echo)) {
    message(command_string)
  }

  result <- list(
    status = NA_integer_,
    command = call$command,
    args = call$args,
    command_string = command_string,
    paths = paths,
    conda_env = conda_env
  )
  if (isTRUE(dry_run)) {
    return(invisible(result))
  }

  if (is.null(conda_env)) {
    require_external_command(qiime)
  } else {
    require_external_command(conda)
  }
  status <- system2(call$command, args = call$args, stdout = stdout, stderr = stderr)
  if (is.character(status)) {
    status_attr <- attr(status, "status")
    status <- if (is.null(status_attr)) 0L else status_attr
  }
  status <- as.integer(status)
  if (!identical(status, 0L)) {
    stop("QIIME 2 command failed with exit status: ", status, call. = FALSE)
  }
  result$status <- status
  invisible(result)
}

qiime_check_existing_path <- function(x, name) {
  check_scalar_character(x, name)
  if (!file.exists(x)) {
    stop("`", name, "` does not exist: ", x, call. = FALSE)
  }
  invisible(x)
}

qiime_check_output_path <- function(x, name, create_dir = FALSE) {
  check_scalar_character(x, name)
  if (isTRUE(create_dir)) {
    dir.create(dirname(x), recursive = TRUE, showWarnings = FALSE)
  }
  if (!dir.exists(dirname(x))) {
    stop("Parent directory for `", name, "` does not exist: ", dirname(x),
         call. = FALSE)
  }
  invisible(x)
}

qiime_check_optional_character <- function(x, name) {
  if (!is.null(x)) {
    check_scalar_character(x, name)
  }
  invisible(x)
}

qiime_validate_extra_args <- function(x) {
  if (is.null(x)) return(character())
  if (!is.character(x) || anyNA(x) || any(!nzchar(x))) {
    stop("`extra_args` must be a character vector of non-empty values without NA.",
         call. = FALSE)
  }
  x
}

qiime_validate_nonnegative_integer <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || !is.finite(x) ||
      x < 0 || x != as.integer(x)) {
    stop("`", name, "` must be a single non-negative integer.", call. = FALSE)
  }
  as.integer(x)
}

qiime_validate_positive_integer_or_auto <- function(x, name) {
  if (is.character(x) && length(x) == 1L && !is.na(x) && identical(x, "auto")) {
    return(x)
  }
  validate_positive_integer(x, name)
}

qiime_validate_confidence <- function(x) {
  if (is.character(x) && length(x) == 1L && !is.na(x) &&
      identical(x, "disable")) {
    return(x)
  }
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || !is.finite(x) ||
      x < 0 || x > 1) {
    stop("`confidence` must be a number in [0, 1] or \"disable\".",
         call. = FALSE)
  }
  x
}

qiime_result_names <- function(qza, names) {
  if (is.null(names)) {
    supplied_names <- base::names(qza)
    stems <- tools::file_path_sans_ext(basename(qza))
    if (!is.null(supplied_names)) {
      missing_names <- is.na(supplied_names) | !nzchar(supplied_names)
      supplied_names[missing_names] <- stems[missing_names]
      names <- supplied_names
    } else {
      names <- stems
    }
  }
  if (!is.character(names) || length(names) != length(qza) || anyNA(names) ||
      any(!nzchar(names))) {
    stop("`names` must contain one non-empty name for each `qza` file.",
         call. = FALSE)
  }
  if (anyDuplicated(names)) {
    stop("`names` must be unique.", call. = FALSE)
  }
  names
}

qiime_read_alpha_diversity_tsv <- function(path, metric_name) {
  result <- utils::read.delim(
    path,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    comment.char = "",
    quote = ""
  )

  if (ncol(result) == 1L) {
    sample_ids <- rownames(result)
    automatic_rows <- identical(sample_ids, as.character(seq_len(nrow(result))))
    if (automatic_rows) {
      stop("Could not identify sample IDs in exported alpha-diversity data: ",
           path, call. = FALSE)
    }
    result <- data.frame(
      Sample_ID = sample_ids,
      value = result[[1L]],
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  } else if (ncol(result) >= 2L) {
    result <- result[, 1:2, drop = FALSE]
    names(result) <- c("Sample_ID", "value")
  } else {
    stop("Exported alpha-diversity data has no columns: ", path, call. = FALSE)
  }

  result <- result[
    !is.na(result$Sample_ID) & nzchar(result$Sample_ID) &
      result$Sample_ID != "#q2:types",
    ,
    drop = FALSE
  ]
  numeric_values <- suppressWarnings(as.numeric(result$value))
  invalid <- is.na(numeric_values) & !is.na(result$value) & nzchar(result$value)
  if (any(invalid)) {
    stop("Non-numeric alpha-diversity value found in: ", path, call. = FALSE)
  }
  result$value <- numeric_values
  names(result)[2L] <- metric_name
  rownames(result) <- NULL
  result
}

qiime_full_join_by_sample <- function(x, y) {
  sample_order <- unique(c(x$Sample_ID, y$Sample_ID))
  result <- merge(x, y, by = "Sample_ID", all = TRUE, sort = FALSE)
  result <- result[match(sample_order, result$Sample_ID), , drop = FALSE]
  rownames(result) <- NULL
  result
}
