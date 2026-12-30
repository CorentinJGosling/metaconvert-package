## =============================================================================
## Shared vocabulary of the label normalisers (alpha_type, omega_type,
## omega_matrix, omega_estimator, sem_basis, scale_metric).
##
## Each of those columns arrives from an extraction sheet, so each normaliser folds
## case and punctuation and maps a table of synonyms. Two things were not shared
## before, and both let a cell leave its check in silence (lot 3 of the COSMIN audit,
## 2026-09-28):
##   * accents were stripped rather than folded, so the French cell 'non precisee'
##     with its accents keyed as 'nonprcise', missed every table and made
##     .normalise_omega_matrix() warn on a direct call of es_from_omega();
##   * a cell saying the paper did not report the value was recognised by icc_type
##     alone (its list is now .label_blank_keys below), and an unreadable label (a typo such as
##     'hierarchcal') became 'unspecified' inside convert_df() with no warning and no
##     flag, since convert_df() normalises with warn = FALSE. V61 now names such a cell,
##     as V49 does for icc_type.
## The accented letters are built from their code points (.icc_accented) so that R/
## stays ASCII.
## =============================================================================

#' Cells that say the value was not reported, keyed as by .label_key()
#'
#' A blank of this kind takes each column's own "not reported" value (the package
#' default for icc_type, "unspecified" for the provenance columns) and never raises the
#' unreadable-label flags (V49, V61): the extractor recorded a fact, not an unreadable
#' label. COLIVE's dropdowns write 'non precise' / 'non precisee'.
#' @noRd
.label_blank_keys <- c("nonprecise", "nonprecisee", "nonspecifie", "nonspecifiee",
                       "nonrenseigne", "nonrenseignee", "inconnu", "unspecified",
                       "notspecified", "notreported", "notstated", "notdescribed",
                       "unknown", "unclear", "nr", "na", "nd")

#' Key a label: lower case, accents folded, everything but letters (and digits when
#' asked) removed
#' @noRd
.label_key <- function(x, digits = FALSE) {
  s <- tolower(trimws(as.character(x)))
  s <- chartr(.icc_accented, "aaaaeeeeiiiooouuuucn", s)
  gsub(if (isTRUE(digits)) "[^a-z0-9]" else "[^a-z]", "", s)
}

#' The words of label cells, for a reading that does not depend on their order
#'
#' Lower case, accents folded, a possessive "'s" dropped ("Cronbach's alpha" is
#' "Cronbach alpha"; straight, back and typographic apostrophes), digits dropped unless
#' asked for, then split on everything else. Audit of 2026-11-02, D-06.
#' @return a list of character vectors, one per cell
#' @noRd
.label_words <- function(x, digits = FALSE) {
  s <- tolower(trimws(as.character(x)))
  s <- chartr(.icc_accented, "aaaaeeeeiiiooouuuucn", s)
  # The s of a possessive goes when no letter or digit follows it. "\\b" kept it before
  # "_", a word character for PCRE, so "cronbach's_alpha" split into 'cronbach', 's',
  # 'alpha' and was unread where "cronbach's alpha" is read (Q-F2-3 of the audit of
  # 2026-11-07b, decided in the audit of 2026-11-15).
  s <- gsub(paste0("['`", intToUtf8(0x2019), "]s(?![a-z0-9])"), "", s, perl = TRUE)
  if (!isTRUE(digits)) s <- gsub("[0-9]", "", s)
  lapply(strsplit(s, if (isTRUE(digits)) "[^a-z0-9]+" else "[^a-z]+"),
         function(w) w[!is.na(w) & nzchar(w)])
}

#' All orders of 1..n, one per row (n small)
#' @noRd
.label_perms <- function(n) {
  if (n <= 1L) return(matrix(seq_len(n), nrow = 1L))
  p <- .label_perms(n - 1L)
  do.call(rbind, lapply(seq_len(n), function(i) {
    cbind(i, matrix(setdiff(seq_len(n), i)[p], nrow = nrow(p)))
  }))
}

#' Read a cell the table holds in another word order (or with a possessive)
#'
#' The tables key a synonym by gluing its words, so 'omega hierarchical' was read and
#' 'hierarchical omega' was not, and the possessive of "Cronbach's alpha" kept its s
#' (D-06 of the audit of 2026-11-02: under measure = "sem" an omega_h typed
#' 'hierarchical omega' gave an SEM that 'omega hierarchical' refused). Every order of
#' the cell's words (five words at most) is glued and looked up; the cell is read when
#' the orders that hit the table agree on one value, and stays unread otherwise.
#' @return the mapped value per cell, NA where no order or several values hit
#' @noRd
.label_reorder <- function(raw, map, digits = FALSE) {
  vapply(.label_words(raw, digits = digits), function(w) {
    if (!length(w) || length(w) > 5L) return(NA_character_)
    keys <- if (length(w) == 1L) w else
      apply(.label_perms(length(w)), 1L, function(p) paste(w[p], collapse = ""))
    hit <- unique(unname(map[intersect(keys, names(map))]))
    if (length(hit) == 1L) hit else NA_character_
  }, character(1), USE.NAMES = FALSE)
}

#' Resolve label cells against a synonym table
#'
#' A cell made of punctuation only ('?', '-', '/') is a cell saying the value was not
#' reported, as 'NR' is, not an empty cell: its key is empty, and it used to take a
#' column's blank default, which for scale_metric is "sum" (E-15 of the audit of
#' 2026-11-02). A cell whose words the table holds in another order is read (D-06).
#'
#' @param x the cells
#' @param map named character vector, keys as .label_key() builds them
#' @param digits keep digits in the key (scale_metric's '0-100')
#' @return list: `out` the mapped value (NA for a blank, a not-reported cell or an
#'   unreadable one), `raw` the cells as character, `blank` TRUE for a cell saying the
#'   value was not reported, `bad` TRUE for a non-empty cell the table cannot read
#' @noRd
.label_resolve <- function(x, map, digits = FALSE) {
  raw <- as.character(x)
  key <- .label_key(raw, digits = digits)
  out <- unname(map[key])
  blank <- !is.na(raw) &
    (key %in% .label_blank_keys | (nzchar(trimws(raw)) & !nzchar(key)))
  out[blank] <- NA_character_
  todo <- which(is.na(out) & !is.na(raw) & nzchar(key) & !blank)
  if (length(todo)) out[todo] <- .label_reorder(raw[todo], map, digits = digits)
  bad <- is.na(out) & !is.na(raw) & nzchar(key) & !blank
  list(out = out, raw = raw, blank = blank, bad = bad)
}

#' Which cells of each label column the package could not read (for V61)
#'
#' Called by convert_df() on the RAW columns, before they are normalised and stored,
#' so that the flag can quote what the user typed.
#' @param x the checked input data
#' @return named list, one element per column present: list(flag = logical, raw = chr)
#' @noRd
.label_unrecognised <- function(x) {
  tabs <- list(alpha_type = list(map = .alpha_type_map, digits = FALSE),
               omega_type = list(map = .omega_type_map, digits = FALSE),
               omega_matrix = list(map = .omega_matrix_map, digits = FALSE),
               omega_estimator = list(map = .omega_estimator_map, digits = FALSE),
               sem_basis = list(map = .sem_basis_map, digits = FALSE),
               scale_metric = list(map = .scale_metric_map, digits = TRUE),
               higher_is = list(map = .higher_is_map, digits = FALSE))
  out <- list()
  for (nm in names(tabs)) {
    if (!nm %in% colnames(x)) next
    r <- .label_resolve(x[[nm]], tabs[[nm]]$map, digits = tabs[[nm]]$digits)
    out[[nm]] <- list(flag = r$bad, raw = r$raw)
  }
  out
}

#' Whether a higher score is "better" or "worse" for the participants ('higher_is')
#'
#' Read by .flag_declared_direction() only: no estimate changes with it.
#' @noRd
.higher_is_map <- c(
  better = "better", good = "better", best = "better", improvement = "better", improved = "better",
  higherisbetter = "better", higherbetter = "better", mieux = "better", meilleur = "better",
  worse = "worse", bad = "worse", worst = "worse", worsening = "worse", deterioration = "worse",
  higherisworse = "worse", higherworse = "worse", pire = "worse")

#' Synonyms of the metric the reported scale mean is on (V44's floor position)
#'
#' "sum": the sum of the item scores (the default, what V44 assumed alone before);
#' "item_mean": the mean of the item scores; "0-100": a score rescaled to 0-100 (the
#' WHODAS metric, a percentage of the maximum possible). Keyed WITH digits.
#' @noRd
.scale_metric_map <- c(
  sum = "sum", sumscore = "sum", summed = "sum", summedscore = "sum", total = "sum",
  totalscore = "sum", rawsum = "sum", rawscore = "sum", somme = "sum", scoretotal = "sum",
  itemmean = "item_mean", meanitem = "item_mean", itemaverage = "item_mean",
  averageitem = "item_mean", meanitemscore = "item_mean", itemmeanscore = "item_mean",
  item = "item_mean", mean = "item_mean", average = "item_mean",
  moyenneitem = "item_mean", moyennedesitems = "item_mean", moyenneitems = "item_mean",
  "0100" = "0-100", "0to100" = "0-100", "100" = "0-100", percent = "0-100",
  percentage = "0-100", pomp = "0-100", percentofmaximum = "0-100",
  percentofmaximumpossible = "0-100", pourcentage = "0-100",
  unspecified = "unspecified")

#' Normalise scale_metric: "sum" (blank, the default), "item_mean", "0-100", or
#' "unspecified" for a cell saying it was not reported or one that cannot be read. V44
#' skips an "unspecified" row rather than guess the metric: read as a sum score, a 0-100
#' mean gave five false [INVALID] and one false [UNUSUAL] on the COLIVE WHODAS sheet
#' (audit 2026-09-27, D-16).
#' @noRd
.normalise_scale_metric <- function(x, warn = TRUE) {
  r <- .label_resolve(x, .scale_metric_map, digits = TRUE)
  if (any(r$bad) && isTRUE(warn)) {
    warning(paste0(
      "Unrecognised scale_metric value(s): '", paste(unique(r$raw[r$bad]), collapse = "', '"),
      "'. Treated as 'unspecified' (the floor-effect check is skipped for those rows). ",
      "Recognised values are 'sum' (the default), 'item_mean' and '0-100'."))
  }
  out <- r$out
  # an empty cell is the documented default; a cell SAYING it was not reported is not,
  # and neither is a symbol such as '?' or '-' (E-15, audit 2026-11-02): only a cell
  # with nothing in it takes the default
  out[is.na(r$raw) | !nzchar(trimws(r$raw))] <- "sum"
  out[is.na(out)] <- "unspecified"
  out
}
