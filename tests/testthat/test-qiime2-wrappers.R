test_that("qiime_import_fastq builds direct and Conda commands", {
  manifest <- tempfile(fileext = ".tsv")
  writeLines("sample-id\tababsolute-filepath\tabdirection", manifest)
  output <- tempfile(fileext = ".qza")

  direct <- qiime_import_fastq(
    manifest, output, validate_level = "max",
    dry_run = TRUE, echo = FALSE
  )
  expect_equal(direct$command, "qiime")
  expect_equal(direct$args[1:2], c("tools", "import"))
  expect_equal(direct$args[match("--input-path", direct$args) + 1L],
               normalizePath(manifest))
  expect_equal(direct$args[match("--output-path", direct$args) + 1L],
               normalizePath(output, mustWork = FALSE))
  expect_true("--validate-level" %in% direct$args)

  with_conda <- qiime_import_fastq(
    manifest, output, conda_env = "qiime2-amplicon",
    dry_run = TRUE, echo = FALSE
  )
  expect_equal(with_conda$command, "conda")
  expect_equal(with_conda$args[1:5],
               c("run", "-n", "qiime2-amplicon", "qiime", "tools"))
})

test_that("qiime_vsearch_dereplicate builds expected arguments", {
  demux <- tempfile(fileext = ".qza")
  writeLines("placeholder", demux)
  table <- tempfile(fileext = ".qza")
  seqs <- tempfile(fileext = ".qza")

  res <- qiime_vsearch_dereplicate(
    demux, table, seqs,
    derep_prefix = TRUE,
    min_seq_length = 1350,
    min_unique_size = 2,
    extra_args = "--verbose",
    dry_run = TRUE,
    echo = FALSE
  )
  expect_equal(res$args[1:2], c("vsearch", "dereplicate-sequences"))
  expect_true(all(c(
    "--p-derep-prefix", "--p-min-seq-length", "1350",
    "--p-min-unique-size", "2", "--verbose"
  ) %in% res$args))
  expect_equal(res$args[match("--o-dereplicated-table", res$args) + 1L],
               normalizePath(table, mustWork = FALSE))
})

test_that("qiime_vsearch_cluster_denovo validates and builds a 97 percent command", {
  table <- tempfile(fileext = ".qza")
  seqs <- tempfile(fileext = ".qza")
  writeLines("placeholder", table)
  writeLines("placeholder", seqs)

  res <- qiime_vsearch_cluster_denovo(
    table, seqs,
    tempfile(fileext = ".qza"), tempfile(fileext = ".qza"),
    perc_identity = 0.97,
    strand = "both",
    threads = 20,
    dry_run = TRUE,
    echo = FALSE
  )
  expect_equal(res$args[1:2], c("vsearch", "cluster-features-de-novo"))
  expect_equal(res$args[match("--p-perc-identity", res$args) + 1L], "0.97")
  expect_equal(res$args[match("--p-strand", res$args) + 1L], "both")
  expect_equal(res$args[match("--p-threads", res$args) + 1L], "20")

  expect_error(
    qiime_vsearch_cluster_denovo(
      table, seqs, tempfile(fileext = ".qza"), tempfile(fileext = ".qza"),
      perc_identity = 1.1, dry_run = TRUE, echo = FALSE
    ),
    "perc_identity"
  )
})

test_that("qiime_assign_taxonomy builds classify-sklearn command", {
  seqs <- tempfile(fileext = ".qza")
  classifier <- tempfile(fileext = ".qza")
  writeLines("placeholder", seqs)
  writeLines("placeholder", classifier)
  taxonomy <- tempfile(fileext = ".qza")

  res <- qiime_assign_taxonomy(
    seqs, classifier, taxonomy,
    reads_per_batch = 1000,
    n_jobs = 8,
    confidence = "disable",
    read_orientation = "both",
    pre_dispatch = "2*n_jobs",
    dry_run = TRUE,
    echo = FALSE
  )
  expect_equal(res$args[1:2], c("feature-classifier", "classify-sklearn"))
  expect_equal(res$args[match("--p-reads-per-batch", res$args) + 1L], "1000")
  expect_equal(res$args[match("--p-confidence", res$args) + 1L], "disable")
  expect_equal(res$args[match("--o-classification", res$args) + 1L],
               normalizePath(taxonomy, mustWork = FALSE))
})

test_that("qiime_export_results builds command and creates output directory", {
  artifact <- tempfile(fileext = ".qza")
  writeLines("placeholder", artifact)
  output_dir <- tempfile("qiime-export-")

  res <- qiime_export_results(
    artifact, output_dir, dry_run = TRUE, echo = FALSE
  )
  expect_true(dir.exists(output_dir))
  expect_equal(res$args[1:2], c("tools", "export"))
  expect_equal(res$paths$output_dir, normalizePath(output_dir))
})

test_that("qiime_diversity_alpha calculates, exports, and combines metrics", {
  input_table <- tempfile(fileext = ".qza")
  writeLines("placeholder", input_table)
  output_dir <- tempfile("alpha-diversity-")
  fake_bin <- tempfile("qiime-alpha-bin-")
  dir.create(fake_bin)
  fake_qiime <- file.path(fake_bin, "qiime")
  writeLines(
    c(
      "#!/usr/bin/env bash",
      "set -euo pipefail",
      "if [[ \"$1\" == 'diversity' && \"$2\" == 'alpha' ]]; then",
      "  shift 2",
      "  metric=''",
      "  output=''",
      "  while [[ $# -gt 0 ]]; do",
      "    case \"$1\" in",
      "      --p-metric) metric=\"$2\"; shift 2 ;;",
      "      --o-alpha-diversity) output=\"$2\"; shift 2 ;;",
      "      *) shift ;;",
      "    esac",
      "  done",
      "  printf '%s\\n' \"$metric\" > \"$output\"",
      "elif [[ \"$1\" == 'tools' && \"$2\" == 'export' ]]; then",
      "  shift 2",
      "  input=''",
      "  output=''",
      "  while [[ $# -gt 0 ]]; do",
      "    case \"$1\" in",
      "      --input-path) input=\"$2\"; shift 2 ;;",
      "      --output-path) output=\"$2\"; shift 2 ;;",
      "      *) shift ;;",
      "    esac",
      "  done",
      "  metric=$(basename \"$input\" .qza)",
      "  mkdir -p \"$output\"",
      "  printf 'sample-id\\t%s\\nS1\\t1.5\\nS2\\t2.5\\n' \"$metric\" > \"$output/alpha-diversity.tsv\"",
      "else",
      "  exit 2",
      "fi"
    ),
    fake_qiime
  )
  Sys.chmod(fake_qiime, "0755")

  result <- qiime_diversity_alpha(
    input_table,
    output_dir,
    metrics = c("shannon", "dominance"),
    mc.cores = 1,
    qiime = fake_qiime,
    conda_env = NULL,
    echo = FALSE
  )

  expect_equal(names(result), c("Sample_ID", "shannon", "dominance"))
  expect_equal(result$Sample_ID, c("S1", "S2"))
  expect_equal(result$shannon, c(1.5, 2.5))
  expect_equal(result$dominance, c(1.5, 2.5))
  expect_true(all(file.exists(file.path(
    output_dir,
    c(
      "shannon.qza", "shannon.tsv", "dominance.qza", "dominance.tsv",
      "alpha_diversity_all.csv", "alpha_diversity_all.tsv"
    )
  ))))
})

test_that("qiime_diversity_alpha validates metric names", {
  input_table <- tempfile(fileext = ".qza")
  writeLines("placeholder", input_table)

  expect_error(
    qiime_diversity_alpha(
      input_table,
      tempfile("alpha-diversity-"),
      metrics = c("shannon", "shannon"),
      mc.cores = 1,
      conda_env = NULL,
      echo = FALSE
    ),
    "unique"
  )
})

test_that("QIIME wrappers can execute a command", {
  manifest <- tempfile(fileext = ".tsv")
  output <- tempfile(fileext = ".qza")
  writeLines("sample-id\tababsolute-filepath\tabdirection", manifest)
  fake_bin <- tempfile("qiime-bin-")
  dir.create(fake_bin)
  writeLines(
    c(
      "#!/usr/bin/env bash",
      "set -euo pipefail",
      "[[ \"$1\" == 'tools' ]]",
      "[[ \"$2\" == 'import' ]]",
      "exit 0"
    ),
    file.path(fake_bin, "qiime")
  )
  Sys.chmod(file.path(fake_bin, "qiime"), "0755")
  old_path <- Sys.getenv("PATH")
  on.exit(Sys.setenv(PATH = old_path), add = TRUE)
  Sys.setenv(PATH = paste(fake_bin, old_path, sep = .Platform$path.sep))

  res <- qiime_import_fastq(manifest, output, echo = FALSE)
  expect_equal(res$status, 0L)
})

test_that("qiime_read_results validates files and optional dependency", {
  expect_error(qiime_read_results("missing.qza"), "does not exist")

  artifact <- tempfile(fileext = ".qza")
  writeLines("placeholder", artifact)
  if (!requireNamespace("qiime2R", quietly = TRUE)) {
    expect_error(qiime_read_results(artifact), "qiime2R")
  }
  expect_error(
    ONTools:::qiime_result_names(c("a.qza", "b.qza"), c("same", "same")),
    "unique"
  )
})
