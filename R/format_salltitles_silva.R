#' Standardize SILVA BLAST subject titles as a seven-rank taxonomy string
#'
#' `format_salltitles_silva()` converts SILVA-style taxonomy stored in the
#' BLAST `salltitles` field into a pipe-delimited, rank-prefixed taxonomy
#' string. The function is vectorized: each element of `x` produces one output
#' value.
#'
#' @param x A character vector containing semicolon-delimited taxonomy strings,
#'   typically taken from the `salltitles` column of BLAST tabular output.
#'   Each title is expected to contain ranks in the order domain, phylum,
#'   class, order, family, genus, and species. If a BLAST database associates
#'   multiple titles with one subject, BLAST separates them with `<>`; this
#'   function uses the first title.
#' @param unknown A non-empty character scalar used for missing or normalized
#'   unclassified ranks. Default is `"Unknown"`.
#' @param normalize_unknown Logical. If `TRUE` (the default), common
#'   non-taxonomic labels such as `"uncultured bacterium"`,
#'   `"unidentified bacterium"`, `"Incertae Sedis"`, `"unclassified"`, and
#'   `"metagenome"` are replaced by `unknown`, without regard to letter case.
#'   If `FALSE`, these labels are preserved exactly as supplied, apart from
#'   trimming surrounding whitespace.
#'
#' @return A character vector with the same length and names as `x`. Non-empty
#'   inputs are returned in the following form:
#'   `d__Domain;p__Phylum;c__Class;o__Order;f__Family;g__Genus;s__Species`.
#'   `NA` and empty input values return `NA_character_`. Taxonomies containing
#'   fewer than seven ranks are padded with `unknown`; content beyond the
#'   seventh semicolon-delimited field is retained in the species field.
#'
#' @details
#' The output prefixes describe these taxonomic ranks:
#'
#' * `d__`: domain, the highest rank used here, for example `Bacteria`,
#'   `Archaea`, or `Eukaryota`.
#' * `p__`: phylum, for example `Pseudomonadota`.
#' * `c__`: class, for example `Gammaproteobacteria`.
#' * `o__`: order, for example `Burkholderiales`.
#' * `f__`: family, for example `Hydrogenophilaceae`.
#' * `g__`: genus, for example `Thiobacillus`.
#' * `s__`: species or the most specific organism label supplied by the
#'   reference database.
#'
#' A single underscore is used to match the requested ONTools output format.
#' This differs from conventions such as `d__Bacteria` or `k__Bacteria` used
#' by some QIIME 2 and microbiome tools. In particular, `d__` means domain;
#' `g__` is reserved for genus.
#'
#' This function standardizes labels but does not assess whether a BLAST hit is
#' taxonomically reliable. Identity, query coverage, E-value, bit score, and
#' agreement among tied best hits should be evaluated before assigning the
#' resulting taxonomy to an OTU or ASV. The input should already contain a
#' taxonomy path; accession numbers or other non-taxonomic text preceding the
#' domain are not removed automatically.
#'
#' @examples
#' titles <- c(
#'   "Bacteria;Pseudomonadota;Gammaproteobacteria;Burkholderiales;Hydrogenophilaceae;Thiobacillus;uncultured bacterium",
#'   "Bacteria;Acidobacteriota;Holophagae;Subgroup 7;Incertae Sedis;Incertae Sedis;uncultured bacterium"
#' )
#'
#' format_salltitles_silva(titles)
#' format_salltitles_silva(titles, normalize_unknown = FALSE)
#'
#' @export
format_salltitles_silva <- function(x,
                                    unknown = "Unknown",
                                    normalize_unknown = TRUE) {
  if (!is.character(x)) {
    stop("`x` must be a character vector.", call. = FALSE)
  }
  if (!is.character(unknown) || length(unknown) != 1L || is.na(unknown) ||
      !nzchar(trimws(unknown))) {
    stop("`unknown` must be a non-empty character scalar.", call. = FALSE)
  }
  if (grepl("[;|]", unknown)) {
    stop("`unknown` must not contain `;` or `|`.", call. = FALSE)
  }
  if (!is.logical(normalize_unknown) || length(normalize_unknown) != 1L ||
      is.na(normalize_unknown)) {
    stop("`normalize_unknown` must be `TRUE` or `FALSE`.", call. = FALSE)
  }

  unknown <- trimws(unknown)
  prefixes <- c("d", "p", "c", "o", "f", "g", "s")
  unknown_labels <- tolower(c(
    "uncultured bacterium",
    "unidentified bacterium",
    "uncultured organism",
    "unidentified organism",
    "metagenome",
    "incertae sedis",
    "unclassified",
    "unknown",
    "n/a"
  ))

  formatted <- vapply(x, function(value) {
    if (is.na(value) || !nzchar(trimws(value))) {
      return(NA_character_)
    }

    # BLAST separates multiple titles associated with one subject using `<>`.
    value <- strsplit(value, "<>", fixed = TRUE)[[1L]][1L]
    taxonomy <- trimws(strsplit(value, ";", fixed = TRUE)[[1L]])

    if (length(taxonomy) > length(prefixes)) {
      taxonomy <- c(
        taxonomy[seq_len(length(prefixes) - 1L)],
        paste(taxonomy[length(prefixes):length(taxonomy)], collapse = ";")
      )
    }
    if (length(taxonomy) < length(prefixes)) {
      taxonomy <- c(
        taxonomy,
        rep(unknown, length(prefixes) - length(taxonomy))
      )
    }

    missing_rank <- is.na(taxonomy) | !nzchar(taxonomy)
    taxonomy[missing_rank] <- unknown

    if (normalize_unknown) {
      normalize_rank <- tolower(taxonomy) %in% unknown_labels
      taxonomy[normalize_rank] <- unknown
    }

    paste0(prefixes, "__", taxonomy, collapse = ";")
  }, character(1L), USE.NAMES = FALSE)

  names(formatted) <- names(x)
  formatted
}
