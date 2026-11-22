test_that("format_salltitles_silva formats seven SILVA taxonomy ranks", {
  title <- paste(
    "Bacteria",
    "Pseudomonadota",
    "Gammaproteobacteria",
    "Burkholderiales",
    "Hydrogenophilaceae",
    "Thiobacillus",
    "Thiobacillus thioparus",
    sep = ";"
  )

  expect_equal(
    format_salltitles_silva(title),
    paste0(
      "d_Bacteria|p_Pseudomonadota|c_Gammaproteobacteria|",
      "o_Burkholderiales|f_Hydrogenophilaceae|g_Thiobacillus|",
      "s_Thiobacillus thioparus"
    )
  )
  expect_null(names(format_salltitles_silva(title)))
})

test_that("format_salltitles_silva normalizes common unknown labels", {
  title <- paste(
    "Bacteria",
    "Acidobacteriota",
    "Holophagae",
    "Subgroup 7",
    "Incertae Sedis",
    "Incertae Sedis",
    "uncultured bacterium",
    sep = ";"
  )

  expect_equal(
    format_salltitles_silva(title),
    paste0(
      "d_Bacteria|p_Acidobacteriota|c_Holophagae|o_Subgroup 7|",
      "f_Unknown|g_Unknown|s_Unknown"
    )
  )
  expect_match(
    format_salltitles_silva(title, normalize_unknown = FALSE),
    "f_Incertae Sedis\\|g_Incertae Sedis\\|s_uncultured bacterium$"
  )
})

test_that("format_salltitles_silva handles missing and nonstandard rank counts", {
  values <- c(
    empty = "",
    missing = NA_character_,
    short = "Bacteria;Pseudomonadota",
    long = "Bacteria;P;C;O;F;G;Species;strain detail"
  )

  result <- format_salltitles_silva(values)

  expect_named(result, names(values))
  expect_true(is.na(result[["empty"]]))
  expect_true(is.na(result[["missing"]]))
  expect_equal(
    result[["short"]],
    "d_Bacteria|p_Pseudomonadota|c_Unknown|o_Unknown|f_Unknown|g_Unknown|s_Unknown"
  )
  expect_equal(
    result[["long"]],
    "d_Bacteria|p_P|c_C|o_O|f_F|g_G|s_Species;strain detail"
  )
})

test_that("format_salltitles_silva uses the first of multiple BLAST titles", {
  value <- paste0(
    "Bacteria;P1;C1;O1;F1;G1;S1<>",
    "Bacteria;P2;C2;O2;F2;G2;S2"
  )

  expect_equal(
    format_salltitles_silva(value),
    "d_Bacteria|p_P1|c_C1|o_O1|f_F1|g_G1|s_S1"
  )
})

test_that("format_salltitles_silva validates arguments", {
  expect_error(format_salltitles_silva(1), "`x`")
  expect_error(format_salltitles_silva("Bacteria", unknown = ""), "`unknown`")
  expect_error(
    format_salltitles_silva("Bacteria", unknown = "No|rank"),
    "must not"
  )
  expect_error(
    format_salltitles_silva("Bacteria", normalize_unknown = NA),
    "`normalize_unknown`"
  )
})
