write_gene_editing_pipeline_fastq <- function(path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeLines(c("@read1", "ACGT", "+", "IIII"), path)
}

write_gene_editing_pipeline_workbook <- function(path, sample_id, ref_name) {
  wb <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(wb, "1_送样表")
  openxlsx::writeData(wb, "1_送样表", "title", startRow = 1, colNames = FALSE)
  samples <- data.frame(
    index = 1,
    Sample_ID = sample_id,
    sample_type = "PCR",
    Reference_name = ref_name,
    Expected_Size_bp = 500,
    primer_F = "AAAA",
    primer_R = "TTTT",
    Reference_Region_Start = 2,
    Reference_Region_End = 3,
    depth = 100,
    note = "",
    stringsAsFactors = FALSE
  )
  openxlsx::writeData(wb, "1_送样表", samples, startRow = 2)
  openxlsx::addWorksheet(wb, "2_参考序列")
  refs <- data.frame(index = 1, Reference_name = ref_name,
                     Sequence = "ACGT", stringsAsFactors = FALSE)
  openxlsx::writeData(wb, "2_参考序列", refs)
  openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
}

test_that("run_gene_editing_pipeline filters other analysis types", {
  skip_if_not_installed("openxlsx")
  run_path <- tempfile("gene-editing-run-")
  edit_dir <- tempfile("gene-editing-tables-")
  dir.create(run_path)
  dir.create(edit_dir)
  fastq_dir <- file.path(run_path, "fastq_final")
  write_gene_editing_pipeline_fastq(
    file.path(fastq_dir, "NS202611240133", "reads.fastq")
  )
  sample_file <- tempfile(fileext = ".csv")
  utils::write.csv(data.frame(
    Sample_ID = c("E1", "C1", "E2"),
    Test_number = c("NS202611240133", "NS202611240999", "NS202611240134"),
    Project_ID = c("PM001NS", "PM002NS", "PM003NS"),
    Analysis_Type = c("Gene_Editing", "Amplicon_Consensus", "Gene_Editing"),
    Expected_Size_bp = c("500bp", "700bp", "600bp"),
    stringsAsFactors = FALSE
  ), sample_file, row.names = FALSE)
  editing_file <- file.path(edit_dir, "SM-test-PM001NS-editing.xlsx")
  write_gene_editing_pipeline_workbook(editing_file, "E1", "ref-A")

  result <- run_gene_editing_pipeline(
    run_path = run_path,
    sample_info_file = sample_file,
    edit_info_dir = edit_dir,
    sample_info_sheet = NULL,
    analysis_types = "Gene_Editing",
    project_ids = "PM001NS",
    min_read_qual = 15,
    run_source_qc = FALSE,
    run_filtered_qc = FALSE,
    dry_run = TRUE,
    echo = FALSE
  )

  expect_equal(result$status$project, "PM001NS")
  expect_equal(result$status$variant_status, "dry_run")
  expect_equal(result$status$gene_editing_status, "dry_run")
  expect_equal(names(result$edit_info_files), "PM001NS")
  expect_false("PM002NS" %in% names(result$sample_info$data))
  expect_false("PM003NS" %in% names(result$sample_info$data))
  expect_equal(
    result$variant$groups$PM001NS$manifest$sample_key,
    "NS202611240133"
  )
  expect_match(
    result$variant$groups$PM001NS$workflow$command_string,
    "'--min_read_qual' '15'",
    fixed = TRUE
  )
})

test_that("gene-editing samples are grouped by normalized reference sets", {
  sample_file <- tempfile(fileext = ".csv")
  utils::write.csv(data.frame(
    Test_number = c("NS1", "NS2", "NS3"),
    Min_Read_Length = 100,
    Max_Read_Length = 500,
    stringsAsFactors = FALSE
  ), sample_file, row.names = FALSE)
  reference_file <- tempfile(fileext = ".fasta")
  writeLines(c(
    ">ref_A", "ACGT", ">ref_B", "TGCA", ">ref_C", "AAAA"
  ), reference_file)
  reference_info <- list(PM001 = data.frame(
    barcode = c("NS1", "NS2", "NS2", "NS3"),
    ref_name = c("ref_A", "ref_B", "ref_A|ref_B", "ref_C"),
    stringsAsFactors = FALSE
  ))

  plan <- ONTools:::build_gene_editing_variant_plan(
    sample_info_files = c(PM001 = sample_file),
    reference_info = reference_info,
    references = c(PM001 = reference_file),
    result_path = tempfile("gene-editing-result-"),
    sample_key_col = "Test_number",
    overwrite = TRUE,
    dry_run = TRUE
  )

  expect_equal(
    plan$groups_by_project$PM001,
    c("PM001__refset_01", "PM001__refset_02", "PM001__refset_03")
  )
  expect_equal(
    unname(lapply(plan$references, function(path) {
      names(Biostrings::readDNAStringSet(path))
    })),
    list("ref_A", c("ref_A", "ref_B"), "ref_C")
  )
})

test_that("run_gene_editing_pipeline rejects unavailable requested projects", {
  run_path <- tempfile("gene-editing-run-")
  edit_dir <- tempfile("gene-editing-tables-")
  dir.create(run_path)
  dir.create(edit_dir)
  fastq_dir <- file.path(run_path, "fastq_final")
  write_gene_editing_pipeline_fastq(
    file.path(fastq_dir, "NS202611240133", "reads.fastq")
  )
  sample_file <- tempfile(fileext = ".csv")
  utils::write.csv(data.frame(
    Sample_ID = "E1", Test_number = "NS202611240133",
    Project_ID = "PM001NS", Analysis_Type = "Gene_Editing",
    Expected_Size_bp = "500bp", stringsAsFactors = FALSE
  ), sample_file, row.names = FALSE)

  expect_error(
    run_gene_editing_pipeline(
      run_path, sample_file, edit_dir,
      sample_info_sheet = NULL,
      analysis_types = "Gene_Editing",
      project_ids = "PM999NS",
      dry_run = TRUE,
      echo = FALSE
    ),
    "Requested project.*PM999NS"
  )
})

test_that("run_gene_editing_pipeline requires one editing workbook per retained project", {
  run_path <- tempfile("gene-editing-run-")
  edit_dir <- tempfile("gene-editing-tables-")
  dir.create(run_path)
  dir.create(edit_dir)
  fastq_dir <- file.path(run_path, "fastq_final")
  write_gene_editing_pipeline_fastq(
    file.path(fastq_dir, "NS202611240133", "reads.fastq")
  )
  sample_file <- tempfile(fileext = ".csv")
  utils::write.csv(data.frame(
    Sample_ID = "E1", Test_number = "NS202611240133",
    Project_ID = "PM001NS", Analysis_Type = "Gene_Editing",
    Expected_Size_bp = "500bp", stringsAsFactors = FALSE
  ), sample_file, row.names = FALSE)

  expect_error(
    run_gene_editing_pipeline(
      run_path, sample_file, edit_dir,
      sample_info_sheet = NULL,
      dry_run = TRUE,
      echo = FALSE
    ),
    "No gene-editing workbook"
  )
})

test_that("write_gene_editing_project_readme documents project outputs", {
  project_path <- tempfile("gene-editing-project-")
  dir.create(project_path, recursive = TRUE)
  dir.create(file.path(project_path, "PM001NS__refset_01"))

  readme <- ONTools:::write_gene_editing_project_readme(
    project_path = project_path,
    project = "PM001NS"
  )
  contents <- readLines(readme, warn = FALSE)

  expect_true(file.exists(readme))
  expect_true(any(grepl("PM001NS__refset_01", contents, fixed = TRUE)))
  expect_true(any(grepl("work/0_fastq_input/", contents, fixed = TRUE)))
  expect_true(any(grepl("work/0_fastq/", contents, fixed = TRUE)))
  expect_true(any(grepl("从经过筛选的 BAM 中重新提取", contents, fixed = TRUE)))
})

test_that("project input FASTQ files are copied in Test_number layout", {
  project_path <- tempfile("gene-editing-project-")
  source <- tempfile(fileext = ".fastq.gz")
  writeBin(charToRaw("fastq-content"), source)

  manifest <- data.frame(
    sample_key = "NS202612180111",
    source = source,
    stringsAsFactors = FALSE
  )
  copied <- ONTools:::copy_gene_editing_project_input_fastqs(
    project_path = project_path,
    manifest = manifest,
    overwrite = FALSE
  )
  target <- file.path(
    project_path, "work", "0_fastq_input", "NS202612180111",
    "NS202612180111.fastq.gz"
  )

  expect_true(file.exists(target))
  expect_equal(file.info(target)$size, file.info(source)$size)
  expect_equal(copied$copied_fastq, normalizePath(target, mustWork = TRUE))
  expect_true(file.exists(file.path(
    project_path, "work", "0_fastq_input", "fastq_input_manifest.csv"
  )))
})
