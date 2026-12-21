write_variant_from_fastq_test_file <- function(path, sequence = "ACGT") {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  quality <- paste(rep("I", nchar(sequence)), collapse = "")
  writeLines(c("@read1", sequence, "+", quality), path)
  invisible(path)
}

test_that("make_variant_delivery_from_fastq stages Test_number inputs without renaming", {
  fastq_root <- tempfile("test-number-fastq-")
  result_root <- tempfile("test-number-results-")
  delivery_root <- tempfile("test-number-delivery-")
  dir.create(fastq_root)
  keys <- c("NS202611240133", "NS202611240134")
  for (key in keys) {
    write_variant_from_fastq_test_file(
      file.path(fastq_root, key, paste0(key, ".fastq.gz"))
    )
  }
  sample_file <- tempfile(fileext = ".csv")
  utils::write.csv(
    data.frame(
      Sample_ID = c("S1", "S2"),
      Test_number = keys,
      Min_Read_Length = 100,
      Max_Read_Length = 1000
    ),
    sample_file,
    row.names = FALSE
  )
  reference <- tempfile(fileext = ".fa")
  writeLines(c(">amp1", "ACGTACGT"), reference)

  result <- make_variant_delivery_from_fastq(
    fastq_dir = fastq_root,
    sample_info_files = c(PM001 = sample_file),
    references = c(PM001 = reference),
    result_path = result_root,
    delivery_path = delivery_root,
    run_source_qc = FALSE,
    run_filtered_qc = FALSE,
    run_igv = FALSE,
    make_ab1 = FALSE,
    collect_results = FALSE,
    dry_run = TRUE,
    echo = FALSE
  )

  expect_equal(result$status$status, "dry_run")
  expect_equal(result$groups$PM001$sample_key_column, "Test_number")
  expect_equal(result$groups$PM001$manifest$sample_key, keys)
  expect_match(
    result$groups$PM001$manifest$staged[[1L]],
    "NS202611240133/NS202611240133[.]fastq[.]gz$"
  )
  expect_match(
    result$groups$PM001$workflow$command_string,
    normalizePath(reference), fixed = TRUE
  )
  expect_match(
    result$groups$PM001$workflow$command_string,
    file.path(result_root, "work", "PM001", "input_fastq"),
    fixed = TRUE
  )
})

test_that("make_variant_delivery_from_fastq supports project-nested refset outputs", {
  fastq_root <- tempfile("nested-refset-fastq-")
  result_root <- tempfile("nested-refset-results-")
  delivery_root <- tempfile("nested-refset-delivery-")
  dir.create(fastq_root)
  key <- "NS202611240136"
  write_variant_from_fastq_test_file(
    file.path(fastq_root, key, paste0(key, ".fastq.gz"))
  )
  sample_file <- tempfile(fileext = ".csv")
  utils::write.csv(
    data.frame(
      Test_number = key,
      Min_Read_Length = 100,
      Max_Read_Length = 1000
    ),
    sample_file,
    row.names = FALSE
  )
  reference <- tempfile(fileext = ".fa")
  writeLines(c(">amp1", "ACGTACGT"), reference)
  refset_root <- file.path(result_root, "PM001", "PM001__refset_01")

  result <- make_variant_delivery_from_fastq(
    fastq_dir = fastq_root,
    sample_info_files = c(PM001__refset_01 = sample_file),
    references = c(PM001__refset_01 = reference),
    result_path = result_root,
    delivery_path = delivery_root,
    group_result_paths = c(PM001__refset_01 = refset_root),
    run_source_qc = FALSE,
    run_filtered_qc = FALSE,
    run_igv = FALSE,
    make_ab1 = FALSE,
    collect_results = FALSE,
    dry_run = TRUE,
    echo = FALSE
  )

  expect_match(
    result$groups$PM001__refset_01$workflow$command_string,
    file.path(refset_root, "execution", "input_fastq"),
    fixed = TRUE
  )
})

test_that("make_variant_delivery_from_fastq creates symbolic links", {
  skip_if(.Platform$OS.type == "windows")
  fastq_root <- tempfile("test-number-fastq-")
  result_root <- tempfile("test-number-results-")
  delivery_root <- tempfile("test-number-delivery-")
  dir.create(fastq_root)
  source <- write_variant_from_fastq_test_file(
    file.path(fastq_root, "NS202611240135", "reads.fastq")
  )
  sample_file <- tempfile(fileext = ".csv")
  utils::write.csv(
    data.frame(
      Test_number = "NS202611240135",
      Min_Read_Length = 100,
      Max_Read_Length = 1000
    ),
    sample_file,
    row.names = FALSE
  )
  reference <- tempfile(fileext = ".fa")
  writeLines(c(">amp1", "ACGTACGT"), reference)

  result <- make_variant_delivery_from_fastq(
    fastq_dir = fastq_root,
    sample_info_files = c(PM001 = sample_file),
    references = c(PM001 = reference),
    result_path = result_root,
    delivery_path = delivery_root,
    run_source_qc = FALSE,
    run_amplicon = FALSE,
    make_variant_table = FALSE,
    run_filtered_qc = FALSE,
    run_igv = FALSE,
    make_ab1 = FALSE,
    collect_results = FALSE,
    echo = FALSE
  )

  staged <- result$groups$PM001$manifest$staged[[1L]]
  expect_true(file.exists(staged))
  expect_true(nzchar(Sys.readlink(staged)))
  expect_equal(normalizePath(staged), normalizePath(source))
  expect_true(file.exists(source))
})

test_that("make_variant_delivery_from_fastq supports legacy barcode directories", {
  fastq_root <- tempfile("legacy-fastq-")
  dir.create(fastq_root)
  write_variant_from_fastq_test_file(
    file.path(fastq_root, "barcode01", "barcode01.fastq")
  )
  write_variant_from_fastq_test_file(
    file.path(fastq_root, "barcode091", "barcode091.fastq")
  )
  sample_file <- tempfile(fileext = ".csv")
  utils::write.csv(
    data.frame(
      barcode = c("barcode01", "barcode091"),
      Min_Read_Length = 100,
      Max_Read_Length = 1000
    ),
    sample_file,
    row.names = FALSE
  )
  reference <- tempfile(fileext = ".fa")
  writeLines(c(">amp1", "ACGTACGT"), reference)

  result <- make_variant_delivery_from_fastq(
    fastq_root,
    c(PM001 = sample_file),
    c(PM001 = reference),
    tempfile("results-"),
    tempfile("delivery-"),
    run_source_qc = FALSE,
    run_filtered_qc = FALSE,
    run_igv = FALSE,
    make_ab1 = FALSE,
    collect_results = FALSE,
    dry_run = TRUE,
    echo = FALSE
  )

  expect_equal(result$groups$PM001$sample_key_column, "barcode")
  expect_equal(
    result$groups$PM001$manifest$sample_key,
    c("barcode01", "barcode091")
  )
})

test_that("variant table discovery accepts Test_number result directories", {
  result_dir <- tempfile("test-number-result-")
  sample_dir <- file.path(result_dir, "NS202611240133")
  dir.create(file.path(sample_dir, "variants"), recursive = TRUE)
  reference <- tempfile(fileext = ".fa")
  writeLines(c(">amp1", "ACGTACGT"), reference)
  vcf <- file.path(sample_dir, "variants", "medaka.annotated.vcf.gz")
  connection <- gzfile(vcf, open = "wt")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNS202611240133"
  ), connection)
  close(connection)

  result <- make_wf_amplicon_variant_tables(
    result_dir = result_dir,
    reference = reference,
    sample_key_pattern = "^(NS[0-9]+|barcode[0-9]+)$",
    variant_vcf_name = "medaka.annotated.vcf.gz",
    variant_tsv_name = "variant.tsv",
    variant_all_name = "variant_all.tsv",
    variant_columns = c("CHROM", "sampleID"),
    flank_width = 20,
    dry_run = FALSE
  )

  expect_equal(result$files$barcode, "NS202611240133")
  expect_true(file.exists(file.path(sample_dir, "variant.tsv")))
})

test_that("make_variant_delivery_from_fastq validates exact group and key matches", {
  fastq_root <- tempfile("test-number-fastq-")
  dir.create(fastq_root)
  write_variant_from_fastq_test_file(
    file.path(fastq_root, "NS202611240133", "reads.fastq")
  )
  sample_file <- tempfile(fileext = ".csv")
  utils::write.csv(
    data.frame(
      Test_number = "NS20261124013",
      Min_Read_Length = 100,
      Max_Read_Length = 1000
    ),
    sample_file,
    row.names = FALSE
  )
  reference <- tempfile(fileext = ".fa")
  writeLines(c(">amp1", "ACGT"), reference)

  expect_error(
    make_variant_delivery_from_fastq(
      fastq_root, c(PM001 = sample_file), c(PM001 = reference),
      tempfile("results-"), tempfile("delivery-"),
      run_source_qc = FALSE, dry_run = TRUE, echo = FALSE
    ),
    "No FASTQ input was found"
  )
  expect_error(
    make_variant_delivery_from_fastq(
      fastq_root, c(PM001 = sample_file), c(PM002 = reference),
      tempfile("results-"), tempfile("delivery-"),
      run_source_qc = FALSE, dry_run = TRUE, echo = FALSE
    ),
    "exactly the same group names"
  )
})

test_that("root plural sanitized reference is preferred without ambiguity warning", {
  result_dir <- tempfile("wf-reference-")
  sample_dir <- file.path(result_dir, "NS202611240133")
  dir.create(file.path(sample_dir, "variants"), recursive = TRUE)
  original <- tempfile(fileext = ".fa")
  writeLines(c(">amp1", "ACGT"), original)
  sanitized <- file.path(result_dir, "reference_sanitized_seqIDs.fasta")
  writeLines(c(">amp1", "ACGT"), sanitized)
  nested_reference <- file.path(sample_dir, "reference.fasta")
  writeLines(c(">amp1", "ACGT"), nested_reference)
  vcf <- gzfile(
    file.path(sample_dir, "variants", "medaka.annotated.vcf.gz"),
    open = "wt"
  )
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE",
    "amp1\t2\t.\tC\tT\t60\tPASS\tDP=10\tGT\t1"
  ), vcf)
  close(vcf)

  selected <- expect_silent(resolve_wf_amplicon_variant_reference(
    result_dir = result_dir,
    reference = original,
    variant_vcf_name = "medaka.annotated.vcf.gz",
    dry_run = FALSE
  ))

  expect_equal(selected, normalizePath(sanitized))
})
