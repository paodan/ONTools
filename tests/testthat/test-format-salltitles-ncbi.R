make_test_ncbi_taxdump <- function(path, domain_rank = "domain") {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)

  nodes <- c(
    "1\t|\t1\t|\tno rank\t|",
    "131567\t|\t1\t|\tno rank\t|",
    paste0("2\t|\t131567\t|\t", domain_rank, "\t|"),
    "1224\t|\t2\t|\tphylum\t|",
    "1236\t|\t1224\t|\tclass\t|",
    "91347\t|\t1236\t|\torder\t|",
    "543\t|\t91347\t|\tfamily\t|",
    "561\t|\t543\t|\tgenus\t|",
    "562\t|\t561\t|\tspecies\t|",
    "9999\t|\t561\t|\tspecies\t|"
  )
  names <- c(
    "1\t|\troot\t|\t\t|\tscientific name\t|",
    "131567\t|\tcellular organisms\t|\t\t|\tscientific name\t|",
    "2\t|\tBacteria\t|\t\t|\tscientific name\t|",
    "1224\t|\tPseudomonadota\t|\t\t|\tscientific name\t|",
    "1236\t|\tGammaproteobacteria\t|\t\t|\tscientific name\t|",
    "91347\t|\tEnterobacterales\t|\t\t|\tscientific name\t|",
    "543\t|\tEnterobacteriaceae\t|\t\t|\tscientific name\t|",
    "561\t|\tEscherichia\t|\t\t|\tscientific name\t|",
    "562\t|\tEscherichia coli\t|\t\t|\tscientific name\t|",
    "9999\t|\tuncultured Escherichia sp.\t|\t\t|\tscientific name\t|"
  )

  writeLines(nodes, file.path(path, "nodes.dmp"))
  writeLines(names, file.path(path, "names.dmp"))
  writeLines("42\t|\t562\t|", file.path(path, "merged.dmp"))
  path
}

test_that("format_salltitles_ncbi reconstructs canonical NCBI ranks", {
  taxdump <- make_test_ncbi_taxdump(file.path(tempdir(), "taxdump-domain"))

  expect_equal(
    format_salltitles_ncbi("562", taxdump),
    paste0(
      "d_Bacteria|k_Unknown|p_Pseudomonadota|c_Gammaproteobacteria|",
      "o_Enterobacterales|f_Enterobacteriaceae|g_Escherichia|",
      "s_Escherichia coli"
    )
  )
  expect_equal(
    format_salltitles_ncbi("562", taxdump, include_kingdom = FALSE),
    paste0(
      "d_Bacteria|p_Pseudomonadota|c_Gammaproteobacteria|",
      "o_Enterobacterales|f_Enterobacteriaceae|g_Escherichia|",
      "s_Escherichia coli"
    )
  )
})

test_that("format_salltitles_ncbi supports legacy superkingdom nodes", {
  taxdump <- make_test_ncbi_taxdump(
    file.path(tempdir(), "taxdump-superkingdom"),
    domain_rank = "superkingdom"
  )

  expect_match(format_salltitles_ncbi("562", taxdump), "^d_Bacteria\\|")
})

test_that("format_salltitles_ncbi resolves merged and multiple TaxIDs", {
  taxdump <- make_test_ncbi_taxdump(file.path(tempdir(), "taxdump-merged"))
  values <- c(merged = "42", multiple = "562;9999")
  result <- format_salltitles_ncbi(values, taxdump)

  expect_named(result, names(values))
  expect_match(result[["merged"]], "s_Escherichia coli$")
  expect_match(result[["multiple"]], "s_Escherichia coli$")
})

test_that("format_salltitles_ncbi normalizes noninformative NCBI names", {
  taxdump <- make_test_ncbi_taxdump(file.path(tempdir(), "taxdump-unknown"))

  expect_match(
    format_salltitles_ncbi("9999", taxdump),
    "s_Unknown$"
  )
  expect_match(
    format_salltitles_ncbi(
      "9999",
      taxdump,
      normalize_unknown = FALSE
    ),
    "s_uncultured Escherichia sp[.]$"
  )
})

test_that("format_salltitles_ncbi handles missing TaxIDs and validates input", {
  taxdump <- make_test_ncbi_taxdump(file.path(tempdir(), "taxdump-validation"))
  result <- format_salltitles_ncbi(c("", NA, "N/A", "0"), taxdump)

  expect_true(all(is.na(result)))
  expect_error(format_salltitles_ncbi(list("562"), taxdump), "`staxids`")
  expect_error(format_salltitles_ncbi("562", "missing-taxdump"), "not found")
  expect_error(
    format_salltitles_ncbi("562", taxdump, include_kingdom = NA),
    "`include_kingdom`"
  )
  expect_error(format_salltitles_ncbi("562", taxdump, threads = 0), "`threads`")
  expect_error(
    format_salltitles_ncbi("562", taxdump, threads = 1.5),
    "`threads`"
  )
})

test_that("format_salltitles_ncbi parallel and serial results are identical", {
  skip_on_os("windows")
  taxdump <- make_test_ncbi_taxdump(file.path(tempdir(), "taxdump-parallel"))
  taxids <- c("562", "9999", "562", "42", NA_character_)

  serial <- format_salltitles_ncbi(taxids, taxdump, threads = 1)
  parallel <- format_salltitles_ncbi(taxids, taxdump, threads = 2)

  expect_equal(parallel, serial)
})
