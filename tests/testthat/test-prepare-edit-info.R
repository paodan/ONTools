make_prepare_edit_workbook <- function(path, samples, references) {
  skip_if_not_installed("openxlsx")
  workbook <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(workbook, "1_送样表")
  openxlsx::writeData(workbook, "1_送样表", "Gene editing submission",
                      colNames = FALSE)
  openxlsx::writeData(workbook, "1_送样表", samples, startRow = 2L)
  openxlsx::addWorksheet(workbook, "2_参考序列")
  reference_table <- data.frame(
    index = seq_along(references),
    Reference_name = names(references),
    Reference_sequence = unname(references),
    stringsAsFactors = FALSE
  )
  openxlsx::writeData(workbook, "2_参考序列", reference_table)
  openxlsx::saveWorkbook(workbook, path, overwrite = TRUE)
  invisible(path)
}

make_prepare_edit_samples <- function(sample_id, reference_name) {
  data.frame(
    index = seq_along(sample_id),
    Sample_ID = sample_id,
    sample_type = "editing",
    Reference_name = reference_name,
    Expected_Size_bp = 500,
    primer_F = "AAA",
    primer_R = "TTT",
    Reference_Region_Start = 100,
    Reference_Region_End = 120,
    depth = 1000,
    note = "",
    stringsAsFactors = FALSE
  )
}

test_that("prepare_edit_info keeps references and sample tables project-specific", {
  skip_if_not_installed("openxlsx")
  input_dir <- tempfile("editing-workbooks-")
  result_dir <- tempfile("editing-results-")
  delivery_dir <- tempfile("editing-delivery-")
  dir.create(input_dir)
  files <- file.path(input_dir, c("P1.xlsx", "P2.xlsx"))
  make_prepare_edit_workbook(
    files[[1L]], make_prepare_edit_samples("S1", "P1_ref"),
    c(P1_ref = "ACGTACGT")
  )
  make_prepare_edit_workbook(
    files[[2L]], make_prepare_edit_samples("S2", "P2_ref"),
    c(P2_ref = "TTTTCCCC")
  )
  names(files) <- c("P1", "P2")
  master <- list(data = list(
    P1_Gene_Editing_500 = data.frame(
      Project_ID = "P1", Sample_ID = "S1", Test_number = "NS202611240133"
    ),
    P2_Gene_Editing_500 = data.frame(
      Project_ID = "P2", Sample_ID = "S2", Test_number = "NS202611240134"
    )
  ))

  result <- prepare_edit_info(
    edit_info_file = files,
    sample_info = master,
    result_path = result_dir,
    delivery_path = delivery_dir,
    barcode_column = "Test_number"
  )

  expect_named(result, c("ref_file", "sampleInfo_edit"))
  expect_named(result$ref_file, c("P1", "P2"))
  expect_named(result$sampleInfo_edit, c("P1", "P2"))
  expect_true(all(file.exists(result$ref_file)))
  expect_equal(names(Biostrings::readDNAStringSet(result$ref_file[["P1"]])),
               "P1_ref")
  expect_equal(names(Biostrings::readDNAStringSet(result$ref_file[["P2"]])),
               "P2_ref")
  expect_equal(result$sampleInfo_edit$P1$barcode, "NS202611240133")
  expect_equal(result$sampleInfo_edit$P2$barcode, "NS202611240134")
  expect_match(result$sampleInfo_edit$P1$bam_file_origin,
               "P1/NS202611240133/alignments")
  expect_match(result$sampleInfo_edit$P2$reference_file,
               "P2/reference_sanitized_seqIDs[.]fasta$")
})

test_that("prepare_edit_info uses barcode values already present in a sheet", {
  skip_if_not_installed("openxlsx")
  workbook <- tempfile(fileext = ".xlsx")
  samples <- make_prepare_edit_samples("S1", "ref1")
  samples$barcode <- "barcode007"
  make_prepare_edit_workbook(workbook, samples, c(ref1 = "ACGT"))
  files <- c(P1 = workbook)
  master <- data.frame(Project_ID = "P1", Sample_ID = "S1")

  result <- prepare_edit_info(
    files, master, tempfile("results-"), tempfile("delivery-"),
    barcode_column = "barcode"
  )

  expect_equal(result$sampleInfo_edit$P1$barcode, "barcode007")
})

test_that("prepare_edit_info validates pipe-separated reference names", {
  skip_if_not_installed("openxlsx")
  workbook <- tempfile(fileext = ".xlsx")
  make_prepare_edit_workbook(
    workbook,
    make_prepare_edit_samples("S1", "refA|refB|refC"),
    c(refA = "ACGT", refB = "TTTT", refC = "GGGG")
  )
  master <- data.frame(
    Project_ID = "P1", Sample_ID = "S1", barcode = "barcode001"
  )

  result <- prepare_edit_info(
    c(P1 = workbook), master, tempfile("results-"), tempfile("delivery-"),
    barcode_column = "barcode"
  )

  expect_equal(
    names(Biostrings::readDNAStringSet(result$ref_file[["P1"]])),
    c("refA", "refB", "refC")
  )
})

test_that("prepare_edit_info rejects cross-project reference names", {
  skip_if_not_installed("openxlsx")
  workbook <- tempfile(fileext = ".xlsx")
  make_prepare_edit_workbook(
    workbook, make_prepare_edit_samples("S1", "other_project_ref"),
    c(this_project_ref = "ACGT")
  )
  master <- data.frame(
    Project_ID = "P1", Sample_ID = "S1", barcode = "barcode001"
  )

  expect_error(
    prepare_edit_info(
      c(P1 = workbook), master, tempfile("results-"), tempfile("delivery-"),
      barcode_column = "barcode"
    ),
    "not found in its own reference worksheet"
  )
})

test_that("prepare_edit_info reports missing sheets and barcode mappings", {
  skip_if_not_installed("openxlsx")
  workbook <- tempfile(fileext = ".xlsx")
  openxlsx::write.xlsx(data.frame(x = 1), workbook,
                       sheetName = "1_送样表")
  master <- data.frame(Project_ID = "P1", Sample_ID = "S1")
  expect_error(
    prepare_edit_info(
      c(P1 = workbook), master, tempfile("results-"), tempfile("delivery-")
    ),
    "missing worksheet.*2_参考序列"
  )

  valid <- tempfile(fileext = ".xlsx")
  make_prepare_edit_workbook(
    valid, make_prepare_edit_samples("S1", "ref1"), c(ref1 = "ACGT")
  )
  expect_error(
    prepare_edit_info(
      c(P1 = valid), master, tempfile("results-"), tempfile("delivery-")
    ),
    "Neither.*Test_number"
  )
})
