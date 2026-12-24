test_that("run_filtered_flye_assembly plans filtering before Flye", {
  reads <- tempfile(fileext = ".fastq")
  writeLines(c("@read1", "ACGT", "+", "!!!!"), reads)
  out_dir <- tempfile("flye-filtered-")

  res <- run_filtered_flye_assembly(
    reads = reads,
    out_dir = out_dir,
    genome_size = "180k",
    min_length = 5000,
    max_length = 180000,
    read_type = "nano_hq",
    threads = 20,
    seqkit = "seqkit",
    conda_env = "flye",
    dry_run = TRUE,
    echo = FALSE
  )

  expect_equal(res$filter$status, NA_integer_)
  expect_equal(res$flye$status, NA_integer_)
  expect_equal(res$filter$filters$min_length, 5000L)
  expect_equal(res$filter$filters$max_length, 180000L)
  expect_true(any(res$filter$args == "-m"))
  expect_true(any(res$filter$args == "-M"))
  expect_true(any(res$flye$args == res$paths$filtered_reads))
  expect_false(any(res$flye$args == normalizePath(reads)))
})

test_that("run_filtered_flye_assembly validates length limits", {
  reads <- tempfile(fileext = ".fastq")
  writeLines(c("@read1", "ACGT", "+", "!!!!"), reads)

  expect_error(
    run_filtered_flye_assembly(
      reads = reads,
      out_dir = tempfile("flye-filtered-"),
      genome_size = "180k",
      min_length = 100,
      max_length = 99,
      dry_run = TRUE,
      echo = FALSE
    ),
    "min_length"
  )
})
