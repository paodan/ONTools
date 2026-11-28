make_prepare_sample_info_workbook <- function(path, sample_info) {
  skip_if_not_installed("openxlsx")
  workbook <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(workbook, "2_metadata")
  cells <- rbind(
    c("[header]", rep(NA_character_, ncol(sample_info) - 1L)),
    c("Project_ID", "Project identifier",
      as.character(sample_info$Project_ID[[1L]]),
      rep(NA_character_, max(0L, ncol(sample_info) - 3L))),
    rep(NA_character_, ncol(sample_info)),
    c("[data]", rep(NA_character_, ncol(sample_info) - 1L)),
    names(sample_info),
    as.matrix(sample_info)
  )
  openxlsx::writeData(
    workbook, "2_metadata", cells,
    colNames = FALSE, rowNames = FALSE, keepNA = FALSE
  )
  openxlsx::saveWorkbook(workbook, path, overwrite = TRUE)
  invisible(path)
}

test_that("prepare_sample_info creates workflow-specific groups and CSV files", {
  skip_if_not_installed("openxlsx")
  workbook <- tempfile(fileext = ".xlsx")
  sample_info <- data.frame(
    Sample_ID = c("S1", "S2", "S3"),
    Project_ID = c("P1", "P1", "P2"),
    Barcode_ID = c("NB01", "NB02", "NB03"),
    barcode = c("barcode001", "barcode002", "barcode003"),
    Analysis_Type = c("Amplicon_Consensus", "Gene_Editing", "16S_Species"),
    Expected_Size_bp = c("1000bp", "1000bp", "1500bp"),
    stringsAsFactors = FALSE
  )
  make_prepare_sample_info_workbook(workbook, sample_info)

  result <- prepare_sample_info(workbook)

  expected <- c(
    "P1_Amplicon_Consensus_1000bp",
    "P1_Gene_Editing_1000bp",
    "P2_16S_Species_1500bp"
  )
  expect_named(result, c("data", "files", "folders"))
  expect_equal(result$folders, expected)
  expect_named(result$data, expected)
  expect_named(result$files, expected)
  expect_true(all(file.exists(unlist(result$files, use.names = FALSE))))
  expect_true(dir.exists(file.path(dirname(workbook), "SampleInfo")))
  expect_equal(
    result$data[["P1_Gene_Editing_1000bp"]]$Min_Read_Length,
    800
  )
  expect_equal(
    result$data[["P1_Gene_Editing_1000bp"]]$Max_Read_Length,
    1500
  )
})

test_that("prepare_sample_info supports CSV input without writing groups", {
  csv <- tempfile(fileext = ".csv")
  sample_info <- data.frame(
    Sample_ID = c("S1", "S2"),
    Project_ID = "P1",
    Barcode_ID = c("NB01", "NB02"),
    Analysis_Type = c("16S_Species", "ITS_Species"),
    Expected_Size_bp = c("1500bp", "600bp"),
    stringsAsFactors = FALSE
  )
  utils::write.csv(sample_info, csv, row.names = FALSE)

  result <- prepare_sample_info(csv, sheet = NULL, output_dir = NULL)

  expect_equal(
    result$folders,
    c("P1_16S_Species_1500bp", "P1_ITS_Species_600bp")
  )
  expect_equal(result$files, list())
})

test_that("prepare_sample_info preserves supplied read-length limits", {
  csv <- tempfile(fileext = ".csv")
  sample_info <- data.frame(
    Sample_ID = "S1",
    Project_ID = "P1",
    Barcode_ID = "NB01",
    Analysis_Type = "Gene_Editing",
    Expected_Size_bp = "1000bp",
    Min_Read_Length = 950,
    Max_Read_Length = 1100,
    stringsAsFactors = FALSE
  )
  utils::write.csv(sample_info, csv, row.names = FALSE)

  result <- prepare_sample_info(csv, sheet = NULL, output_dir = NULL)
  group <- result$data[[result$folders[[1L]]]]

  expect_equal(group$Min_Read_Length, 950)
  expect_equal(group$Max_Read_Length, 1100)
})

test_that("prepare_sample_info validates the file and grouping result", {
  expect_error(prepare_sample_info(), "`file`")
  expect_error(prepare_sample_info("missing.xlsx"), "does not exist")

  directory <- tempfile("sample-info-directory-")
  dir.create(directory)
  expect_error(prepare_sample_info(directory), "not a directory")

  csv <- tempfile(fileext = ".csv")
  utils::write.csv(
    data.frame(
      Sample_ID = "S1",
      Project_ID = "P1",
      Expected_Size_bp = "1000bp"
    ),
    csv,
    row.names = FALSE
  )
  expect_error(
    prepare_sample_info(csv, sheet = NULL, output_dir = NULL),
    "missing grouping column"
  )
})
