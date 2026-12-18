make_sequencing_sample_workbook <- function(path) {
  wb <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(wb, "2_metadata")
  cells <- matrix(NA_character_, nrow = 7L, ncol = 3L)
  cells[1L, 1L] <- "[data]"
  cells[2L, 1:3] <- c("Test_Number", "Barcode_ID", "Sample_Name")
  cells[3L, 1:3] <- c("TEST-01", "YS_NB-01", "sample_A")
  cells[4L, 1:3] <- c("TEST-02", "barcode02", "sample_B")
  openxlsx::writeData(
    wb, "2_metadata", cells,
    colNames = FALSE, rowNames = FALSE, keepNA = FALSE
  )
  openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
  invisible(path)
}

test_that("sample_sheet_for_sequencing creates one row per metadata sample", {
  skip_if_not_installed("openxlsx")
  root <- tempfile("sequencing-sheet-")
  dir.create(root)
  workbook <- file.path(root, "submission.xlsx")
  make_sequencing_sample_workbook(workbook)
  auto_sheet <- file.path(root, "sample_sheet_run01.csv")
  writeLines(
    c(
      "position_id,flow_cell_id,sample_id,experiment_id,flow_cell_product_code",
      "P1,FLOW01,RUN01,EXP01,PROD01"
    ),
    auto_sheet
  )

  result <- sample_sheet_for_sequencing(
    sample_info_sheet = workbook,
    path = root,
    auto_sheet = auto_sheet,
    return_table = TRUE
  )

  expect_equal(result$barcode, c("barcode01", "barcode02"))
  expect_equal(result$alias, c("TEST-01", "TEST-02"))
  expect_equal(result$kit, c("YS-NB576", "YS-NB576"))
  expected_out <- file.path(
    root,
    paste0("sample_sheet_", basename(root), ".csv")
  )
  expect_true(file.exists(expected_out))
})

test_that("sample_sheet_for_sequencing validates auto sheet rows and columns", {
  skip_if_not_installed("openxlsx")
  root <- tempfile("sequencing-sheet-validation-")
  dir.create(root)
  workbook <- file.path(root, "submission.xlsx")
  make_sequencing_sample_workbook(workbook)
  auto_sheet <- file.path(root, "metadata.csv")
  writeLines("position_id,flow_cell_id\nP1,FLOW01", auto_sheet)

  expect_error(
    sample_sheet_for_sequencing(workbook, root, auto_sheet = auto_sheet),
    "missing columns"
  )
})
