test_that("get_reads_counts aggregates seqkit counts by parent directory", {
  fastq_path <- tempfile("fastq-live-")
  qc_live_path <- tempfile("qc-live-")
  fake_bin <- tempfile("seqkit-bin-")
  dir.create(file.path(fastq_path, "classified"), recursive = TRUE)
  dir.create(file.path(fastq_path, "unclassified"), recursive = TRUE)
  dir.create(fake_bin)

  writeLines("placeholder", file.path(fastq_path, "classified", "sample.fastq.gz"))
  writeLines("placeholder", file.path(fastq_path, "unclassified", "sample.fastq.gz"))
  writeLines(
    c(
      "#!/usr/bin/env bash",
      "set -euo pipefail",
      "[[ \"${1:-}\" == stats ]] || exit 1",
      "printf 'file\\tformat\\ttype\\tnum_seqs\\tsum_len\\n'",
      "for arg in \"$@\"; do",
      "  case \"$arg\" in",
      "    */classified/*) printf '%s\\tFASTQ\\tDNA\\t3\\t300\\n' \"$arg\" ;;",
      "    */unclassified/*) printf '%s\\tFASTQ\\tDNA\\t1\\t100\\n' \"$arg\" ;;",
      "  esac",
      "done"
    ),
    file.path(fake_bin, "seqkit")
  )
  Sys.chmod(file.path(fake_bin, "seqkit"), mode = "0755")

  old_path <- Sys.getenv("PATH")
  on.exit(Sys.setenv(PATH = old_path), add = TRUE)
  Sys.setenv(PATH = paste(fake_bin, old_path, sep = .Platform$path.sep))

  counts <- get_reads_counts(fastq_path, qc_live_path, echo = FALSE, stderr = FALSE)

  expect_true(file.exists(file.path(qc_live_path, "reads_count.tsv")))
  expect_equal(counts["classified", "count"], 3)
  expect_equal(counts["unclassified", "count"], 1)
  expect_equal(attr(counts, "unclassified_ratio"), 25)
})

test_that("get_reads_counts reports missing FASTQ files", {
  fastq_path <- tempfile("empty-fastq-live-")
  dir.create(fastq_path)

  expect_error(
    get_reads_counts(fastq_path, echo = FALSE),
    "No FASTQ or FASTQ.GZ files"
  )
})
