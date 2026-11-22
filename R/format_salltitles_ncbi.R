#' Standardize NCBI BLAST taxonomy using subject TaxIDs
#'
#' `format_salltitles_ncbi()` converts NCBI TaxIDs reported by BLAST in the
#' `staxids` field into a pipe-delimited, rank-prefixed taxonomy string. It
#' reconstructs each lineage from `nodes.dmp` and `names.dmp` in an NCBI
#' taxonomy dump and follows obsolete TaxID replacements in `merged.dmp` when
#' that file is available.
#'
#' @param staxids A character, integer, or numeric vector containing NCBI
#'   subject TaxIDs from the BLAST `staxids` field. BLAST can report multiple
#'   TaxIDs separated by semicolons; the first non-zero TaxID is used. Names on
#'   the input vector are retained on the result.
#' @param taxdump_dir A non-empty character scalar giving the directory that
#'   contains the NCBI taxonomy files `nodes.dmp` and `names.dmp`. An optional
#'   `merged.dmp` in the same directory is used to resolve replaced TaxIDs.
#' @param unknown A non-empty character scalar used for ranks that are absent
#'   from the NCBI lineage or are normalized as unclassified. Default is
#'   `"Unknown"`.
#' @param normalize_unknown Logical. If `TRUE` (the default), taxon names that
#'   begin with `"uncultured"`, `"unidentified"`, or `"unclassified"`, and
#'   labels such as `"environmental samples"`, `"metagenome"`, and
#'   `"Incertae Sedis"`, are replaced by `unknown` without regard to case.
#' @param include_kingdom Logical. If `TRUE` (the default), include the NCBI
#'   kingdom rank as `k__` between domain and phylum. Bacterial and archaeal
#'   lineages commonly have no kingdom node, so this field is often
#'   `k__Unknown`. If `FALSE`, return the seven ranks domain, phylum, class,
#'   order, family, genus, and species.
#' @param threads A positive integer giving the maximum number of worker
#'   processes used to reconstruct unique TaxID lineages. The default is `2`.
#'   On macOS and Linux, values greater than one use fork-based parallelism via
#'   [parallel::mclapply()], allowing workers to share the read-only taxdump
#'   efficiently. Windows does not support forked workers and therefore falls
#'   back to one worker.
#'
#' @return A character vector with the same length and names as `staxids`.
#'   With `include_kingdom = TRUE`, resolved values have the form
#'   `d__Domain;k__Kingdom;p__Phylum;c__Class;o__Order;f__Family;g__Genus;s__Species`.
#'   Missing or empty TaxIDs return `NA_character_`; valid TaxIDs with absent
#'   ranks use `unknown` for those ranks.
#'
#' @details
#' NCBI BLAST subject titles generally contain a sequence description and an
#' organism name, not a complete canonical lineage. Consequently, a reliable
#' NCBI formatter cannot reconstruct domain through species from `salltitles`
#' alone. Despite this function's database-parallel name, its taxonomy source
#' is the BLAST `staxids` field plus an NCBI taxonomy dump.
#'
#' The output prefixes mean:
#'
#' * `d__`: domain. Both current NCBI `domain` nodes and legacy
#'   `superkingdom` nodes are mapped here.
#' * `k__`: kingdom. This optional rank is most informative for eukaryotes and
#'   is commonly absent from bacterial and archaeal lineages.
#' * `p__`: phylum.
#' * `c__`: class.
#' * `o__`: order.
#' * `f__`: family.
#' * `g__`: genus.
#' * `s__`: species.
#'
#' The NCBI legacy taxonomy dump can be downloaded from
#' <https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdmp.zip>. For reproducible
#' analyses, use a dated archive matching the reference database as closely as
#' possible. This function standardizes the lineage but does not assess BLAST
#' hit reliability; identity, coverage, E-value, bit score, and tied hits must
#' still be considered.
#'
#' @examples
#' \dontrun{
#' taxonomy <- format_salltitles_ncbi(
#'   blast_result$staxids,
#'   taxdump_dir = "reference/ncbi_taxdump",
#'   threads = 4
#' )
#'
#' taxonomy_without_kingdom <- format_salltitles_ncbi(
#'   blast_result$staxids,
#'   taxdump_dir = "reference/ncbi_taxdump",
#'   include_kingdom = FALSE
#' )
#' }
#'
#' @export
format_salltitles_ncbi <- function(staxids,
                                   taxdump_dir,
                                   unknown = "Unknown",
                                   normalize_unknown = TRUE,
                                   include_kingdom = TRUE,
                                   threads = 2L) {
  if (!(is.character(staxids) || is.numeric(staxids) || is.factor(staxids))) {
    stop("`staxids` must be a character, integer, or numeric vector.",
         call. = FALSE)
  }
  if (!is.character(taxdump_dir) || length(taxdump_dir) != 1L ||
      is.na(taxdump_dir) || !nzchar(trimws(taxdump_dir))) {
    stop("`taxdump_dir` must be a non-empty character scalar.", call. = FALSE)
  }
  validate_taxonomy_unknown(unknown)
  validate_taxonomy_logical(normalize_unknown, "normalize_unknown")
  validate_taxonomy_logical(include_kingdom, "include_kingdom")
  validate_taxonomy_threads(threads)

  input_names <- names(staxids)
  staxids <- as.character(staxids)
  unknown <- trimws(unknown)
  taxdump <- read_ncbi_taxdump_for_salltitles(taxdump_dir)

  ranks <- c("domain", "kingdom", "phylum", "class", "order", "family",
             "genus", "species")
  prefixes <- c("d", "k", "p", "c", "o", "f", "g", "s")
  if (!include_kingdom) {
    keep <- ranks != "kingdom"
    ranks <- ranks[keep]
    prefixes <- prefixes[keep]
  }

  # Parse TaxIDs once, resolve obsolete IDs, and query each unique TaxID only
  # once. BLAST tables often contain many repeated subject TaxIDs, so this
  # substantially reduces taxonomy-tree traversals even before parallelism.
  taxids <- vapply(
    staxids,
    first_ncbi_subject_taxid,
    character(1L),
    USE.NAMES = FALSE
  )
  valid_taxid <- !is.na(taxids)
  taxids[valid_taxid] <- vapply(
    taxids[valid_taxid],
    resolve_merged_ncbi_taxid,
    character(1L),
    merged = taxdump$merged,
    USE.NAMES = FALSE
  )
  unique_taxids <- unique(taxids[valid_taxid])

  # Format one unique TaxID. This closure reads the taxdump but does not modify
  # it, making it safe for forked workers.
  format_one_taxid <- function(taxid) {
    lineage <- ncbi_canonical_lineage(taxid, taxdump)
    values <- lineage[ranks]
    values[is.na(values) | !nzchar(values)] <- unknown

    if (normalize_unknown) {
      normalize <- is_noninformative_taxon_name(values)
      values[normalize] <- unknown
    }

    paste0(prefixes, "__", unname(values), collapse = ";")
  }

  worker_count <- min(as.integer(threads), length(unique_taxids))
  if (.Platform$OS.type == "windows") worker_count <- min(worker_count, 1L)

  if (length(unique_taxids) == 0L) {
    formatted_unique <- character()
  } else if (worker_count > 1L) {
    formatted_unique <- unlist(
      parallel::mclapply(
        unique_taxids,
        format_one_taxid,
        mc.cores = worker_count,
        mc.preschedule = TRUE
      ),
      use.names = FALSE
    )
  } else {
    formatted_unique <- vapply(
      unique_taxids,
      format_one_taxid,
      character(1L),
      USE.NAMES = FALSE
    )
  }

  # Map the unique lineage results back to the original BLAST row order.
  taxonomy_lookup <- stats::setNames(formatted_unique, unique_taxids)
  formatted <- rep(NA_character_, length(staxids))
  formatted[valid_taxid] <- unname(taxonomy_lookup[taxids[valid_taxid]])

  names(formatted) <- input_names
  formatted
}

# Validate the label used to represent a missing or unclassified taxonomy
# rank. Delimiters are rejected because they would make the formatted taxonomy
# string ambiguous.
validate_taxonomy_unknown <- function(unknown) {
  if (!is.character(unknown) || length(unknown) != 1L || is.na(unknown) ||
      !nzchar(trimws(unknown))) {
    stop("`unknown` must be a non-empty character scalar.", call. = FALSE)
  }
  if (grepl("[;|]", unknown)) {
    stop("`unknown` must not contain `;` or `|`.", call. = FALSE)
  }
  invisible(TRUE)
}

# Validate a scalar logical option and report the option name in any error.
validate_taxonomy_logical <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    stop("`", name, "` must be `TRUE` or `FALSE`.", call. = FALSE)
  }
  invisible(TRUE)
}

# Validate the requested worker count. Whole numeric values are accepted so
# callers may pass either an integer (for example 4L) or a numeric value (4).
validate_taxonomy_threads <- function(threads) {
  if (!is.numeric(threads) || length(threads) != 1L || is.na(threads) ||
      !is.finite(threads) || threads < 1 || threads > .Machine$integer.max ||
      threads %% 1 != 0) {
    stop("`threads` must be a positive integer.", call. = FALSE)
  }
  invisible(TRUE)
}

# Read the core files from an unpacked NCBI taxonomy dump. The returned lookup
# objects support fast traversal from a TaxID to its parent and scientific
# name. If present, merged.dmp is also indexed so obsolete TaxIDs can be
# redirected to their current replacements.
read_ncbi_taxdump_for_salltitles <- function(taxdump_dir) {
  taxdump_dir <- path.expand(trimws(taxdump_dir))
  nodes_file <- file.path(taxdump_dir, "nodes.dmp")
  names_file <- file.path(taxdump_dir, "names.dmp")
  merged_file <- file.path(taxdump_dir, "merged.dmp")

  missing_files <- c(nodes_file, names_file)[
    !file.exists(c(nodes_file, names_file))
  ]
  if (length(missing_files) > 0L) {
    stop(
      "NCBI taxdump file not found: ",
      paste(missing_files, collapse = ", "),
      call. = FALSE
    )
  }

  nodes_raw <- utils::read.delim(
    nodes_file,
    sep = "|",
    header = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE,
    fill = TRUE
  )
  names_raw <- utils::read.delim(
    names_file,
    sep = "|",
    header = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE,
    fill = TRUE
  )

  nodes <- data.frame(
    taxid = trimws(nodes_raw[[1L]]),
    parent = trimws(nodes_raw[[2L]]),
    rank = tolower(trimws(nodes_raw[[3L]])),
    stringsAsFactors = FALSE
  )
  names <- data.frame(
    taxid = trimws(names_raw[[1L]]),
    name = trimws(names_raw[[2L]]),
    name_class = trimws(names_raw[[4L]]),
    stringsAsFactors = FALSE
  )
  names <- names[
    names$name_class == "scientific name",
    c("taxid", "name"),
    drop = FALSE
  ]

  merged <- character()
  if (file.exists(merged_file) && file.info(merged_file)$size > 0L) {
    merged_raw <- utils::read.delim(
      merged_file,
      sep = "|",
      header = FALSE,
      quote = "",
      comment.char = "",
      stringsAsFactors = FALSE,
      fill = TRUE
    )
    merged <- stats::setNames(
      trimws(merged_raw[[2L]]),
      trimws(merged_raw[[1L]])
    )
  }

  list(
    nodes = nodes,
    node_index = stats::setNames(seq_len(nrow(nodes)), nodes$taxid),
    names = stats::setNames(names$name, names$taxid),
    merged = merged
  )
}

# Extract the first usable NCBI TaxID from a BLAST staxids value. BLAST may
# report several TaxIDs separated by semicolons; zero, non-numeric labels, and
# missing values are ignored.
first_ncbi_subject_taxid <- function(value) {
  if (is.na(value) || !nzchar(trimws(value))) return(NA_character_)
  ids <- unlist(
    strsplit(value, "[;,[:space:]]+", perl = TRUE),
    use.names = FALSE
  )
  ids <- ids[grepl("^[0-9]+$", ids) & ids != "0"]
  if (length(ids) == 0L) return(NA_character_)
  ids[[1L]]
}

# Follow old-to-new TaxID mappings from merged.dmp. The seen vector prevents an
# unexpected cyclic mapping from causing an infinite loop.
resolve_merged_ncbi_taxid <- function(taxid, merged) {
  seen <- character()
  while (taxid %in% names(merged) && !taxid %in% seen) {
    seen <- c(seen, taxid)
    taxid <- unname(merged[[taxid]])
  }
  taxid
}

# Walk from a subject TaxID toward the root of the NCBI taxonomy tree and
# collect the eight canonical ranks used by the formatter. Both the current
# "domain" rank and the legacy "superkingdom" rank are stored as domain.
ncbi_canonical_lineage <- function(taxid, taxdump) {
  values <- stats::setNames(
    rep(NA_character_, 8L),
    c("domain", "kingdom", "phylum", "class", "order", "family",
      "genus", "species")
  )
  rank_map <- c(
    domain = "domain",
    superkingdom = "domain",
    kingdom = "kingdom",
    phylum = "phylum",
    class = "class",
    order = "order",
    family = "family",
    genus = "genus",
    species = "species"
  )

  current <- taxid
  seen <- character()
  while (!is.na(current) && nzchar(current) && !current %in% seen) {
    seen <- c(seen, current)
    row_id <- taxdump$node_index[[current]]
    if (is.null(row_id) || is.na(row_id)) break

    node <- taxdump$nodes[row_id, , drop = FALSE]
    rank <- node$rank[[1L]]
    output_rank <- unname(rank_map[rank])
    if (length(output_rank) == 1L && !is.na(output_rank) &&
        is.na(values[[output_rank]])) {
      taxon_name <- unname(taxdump$names[current])
      if (length(taxon_name) == 1L && !is.na(taxon_name)) {
        values[[output_rank]] <- taxon_name
      }
    }

    parent <- node$parent[[1L]]
    if (identical(parent, current)) break
    current <- parent
  }

  values
}

# Identify taxonomy labels that do not provide a concrete taxonomic assignment
# and should be converted to the configured unknown label when normalization is
# enabled.
is_noninformative_taxon_name <- function(x) {
  normalized <- tolower(trimws(x))
  grepl("^(uncultured|unidentified|unclassified)([[:space:]]|$)",
        normalized) |
    normalized %in% c(
      "environmental samples",
      "metagenome",
      "incertae sedis",
      "unknown",
      "n/a"
    )
}
