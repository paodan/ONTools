make_editing_workbook <- function(path, references) {
  skip_if_not_installed("openxlsx")
  workbook <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(workbook, "1_送样信息")
  openxlsx::writeData(workbook, "1_送样信息", data.frame(sample = "S1"))
  openxlsx::addWorksheet(workbook, "2_参考序列")
  openxlsx::writeData(
    workbook,
    "2_参考序列",
    data.frame(
      index = seq_len(nrow(references)),
      reference_name = references$name,
      reference_sequence = references$sequence,
      check.names = FALSE
    )
  )
  openxlsx::saveWorkbook(workbook, path, overwrite = TRUE)
  invisible(path)
}

test_that("parse_editing_table writes one named FASTA per project", {
  skip_if_not_installed("openxlsx")
  input_root <- tempfile("editing-input-")
  output_root <- tempfile("editing-reference-")
  dir.create(input_root)
  workbooks <- file.path(input_root, c("project-a.xlsx", "project-b.xlsx"))
  make_editing_workbook(
    workbooks[[1L]],
    data.frame(name = c("refA", "refB"),
               sequence = c("acgt acgt", "TTAA\nCCGG"))
  )
  make_editing_workbook(
    workbooks[[2L]],
    data.frame(name = "refC", sequence = "GATTACA")
  )
  names(workbooks) <- c("PM001", "PM002")

  outputs <- parse_editing_table(workbooks, ref_path = output_root)

  expect_named(outputs, c("PM001", "PM002"))
  expect_true(all(file.exists(outputs)))
  expect_equal(
    unname(outputs),
    normalizePath(file.path(output_root, names(workbooks), "ref_seq.fa"))
  )
  first <- Biostrings::readDNAStringSet(outputs[["PM001"]])
  expect_identical(names(first), c("refA", "refB"))
  expect_identical(as.character(first), c(refA = "ACGTACGT", refB = "TTAACCGG"))
})

test_that("parse_editing_table uses each workbook directory when ref_path is NULL", {
  skip_if_not_installed("openxlsx")
  roots <- c(tempfile("editing-a-"), tempfile("editing-b-"))
  dir.create(roots[[1L]])
  dir.create(roots[[2L]])
  workbooks <- file.path(roots, "editing.xlsx")
  make_editing_workbook(
    workbooks[[1L]], data.frame(name = "refA", sequence = "ACGT")
  )
  make_editing_workbook(
    workbooks[[2L]], data.frame(name = "refB", sequence = "TGCA")
  )
  names(workbooks) <- c("PM001", "PM002")

  outputs <- parse_editing_table(workbooks)

  expect_equal(
    unname(outputs),
    normalizePath(file.path(roots, "reference", names(workbooks), "ref_seq.fa"))
  )
})

test_that("parse_editing_table supports column names", {
  skip_if_not_installed("openxlsx")
  workbook <- tempfile(fileext = ".xlsx")
  make_editing_workbook(
    workbook, data.frame(name = "refA", sequence = "ACGT")
  )
  files <- c(PM001 = workbook)
  output_root <- tempfile("editing-reference-")

  output <- parse_editing_table(
    files,
    ref_path = output_root,
    name_column = "reference_name",
    sequence_column = "reference_sequence"
  )

  expect_named(output, "PM001")
  expect_true(file.exists(output))
})

test_that("parse_editing_table validates ambiguous or unsafe input", {
  skip_if_not_installed("openxlsx")
  workbook <- tempfile(fileext = ".xlsx")
  make_editing_workbook(
    workbook,
    data.frame(name = c("same", "same"), sequence = c("ACGT", "TGCA"))
  )

  expect_error(parse_editing_table(workbook), "must have a non-empty name")
  expect_error(
    parse_editing_table(stats::setNames(workbook, "../PM001")),
    "without"
  )
  expect_error(
    parse_editing_table(c(PM001 = workbook)),
    "Duplicated reference name"
  )
  expect_error(
    parse_editing_table(c(PM001 = workbook), ref_sheet = "missing"),
    "does not contain worksheet"
  )
})

test_that("parse_editing_table protects existing FASTA files", {
  skip_if_not_installed("openxlsx")
  workbook <- tempfile(fileext = ".xlsx")
  output_root <- tempfile("editing-reference-")
  make_editing_workbook(
    workbook, data.frame(name = "refA", sequence = "ACGT")
  )
  files <- c(PM001 = workbook)
  parse_editing_table(files, ref_path = output_root)

  expect_error(
    parse_editing_table(files, ref_path = output_root, overwrite = FALSE),
    "already exists"
  )
})
