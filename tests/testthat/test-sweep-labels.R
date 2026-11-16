# Sweep of the label normalisers (from the audit of 2026-11-07, scripts/main/09_labels_sweep.R,
# on the corpora of the audit of 2026-11-02, FX3; a permanent test since the audit of 2026-11-07b).
# A guard pin: nothing was found on 0e78fae. The corpora are rebuilt here from their generators:
# every key and value of every synonym table and the combinations of a vocabulary of label words
# (generic columns); the combinations of 30 icc_type parts (icc_type).
#  (1) every normaliser is idempotent: normalising its own output changes nothing;
#  (2) a cell it reads is read the same in capitals, with '_' or '-' for the spaces (or the
#      reverse), with a trailing period, padded, or with its comma-separated parts reversed;
#  (3) icc_type: the route reader (.icc_type_resolve) and the input check (.icc_type_unrecognised)
#      agree on which cells are read;
#  (4) icc_type, the model axis (kC-05, QF = A), by the tables of the code: every key naming the
#      one-way model and every key naming a two-way model are read alone, a cell naming one of
#      each is unread in either order, with a comma, a dash or a space between them (jC-08),
#      and every code or model key of the map is classed;
#  (5) icc_type, codes followed by a rater word (kC-04, QE = B; jC-02, QJ25), by the code's list
#      of rater words: ICC a,b followed by such a word is unread, in parentheses or not, and
#      ICC a,b alone reads as ICC(a,b).
# The exception the 2026-11-07b version declared (a possessive written with '_' after its s kept
# its s) is gone: Q-F2-3 is fixed, so the underscore variant of a possessive is compared too.
skip_on_cran()

q <- function(e) suppressWarnings(suppressMessages(e))

maps <- list(alpha_type = .alpha_type_map, omega_type = .omega_type_map,
             omega_matrix = .omega_matrix_map, omega_estimator = .omega_estimator_map,
             sem_basis = .sem_basis_map, scale_metric = .scale_metric_map,
             paired_d_type = .paired_d_type_map)
vocab <- c("omega", "alpha", "total", "hierarchical", "subscale", "asymptotic", "ordinal",
           "polychoric", "categorical", "raw", "standardized", "std", "cronbach", "cronbach's",
           "test", "retest", "internal", "consistency", "cfa", "bifactor", "efa", "schmid",
           "leiman", "first", "pc", "pf", "change", "score", "sd", "baseline", "pooled",
           "item", "mean", "sum", "0-100", "group", "h", "mcdonald's", "observed", "pearson",
           "green", "yang", "latent", "response", "of", "the", "agreement", "limits")
w2 <- as.vector(outer(vocab, vocab, paste))
gen <- unique(c(unlist(lapply(maps, names)), unlist(lapply(maps, unname)), vocab, w2,
                gsub(" ", "_", w2), gsub(" ", "-", w2), "?", "-", "/", "NR"))
parts <- c("ICC(2,1)", "ICC(3,1)", "ICC(2,k)", "ICC(3,k)", "ICC(1,1)", "ICC(A,1)", "ICC(C,1)",
           "ICC(A,k)", "ICC(C,k)", "agreement", "absolute agreement", "consistency",
           "two-way random", "two-way mixed", "two-way random effects", "two-way mixed effects",
           "one-way random", "one-way random effects", "single measures", "average measures",
           "single rater", "multiple raters", "single measurement", "average", "mean",
           "Single_random_raters", "Average_fixed_raters", "ICC", "model", "Pearson")
combos2 <- as.vector(outer(parts, parts, paste, sep = ", "))
combos3 <- as.vector(outer(combos2, c("single measures", "average measures", "single rater/measurement",
                                      "multiple raters/measurements"), paste, sep = ", "))
icc <- unique(c(parts, combos2, gsub(", ", " - ", combos2), combos3, "?", "non precise",
                "two-way mixed average", "two-way random average", "banana"))

rev_parts <- function(x) vapply(strsplit(x, " *(,|;| - | / ) *(?![^(]*[)])", perl = TRUE),
                                function(w) paste(rev(w), collapse = ", "), character(1))
variants <- list(upper = toupper, underscore = function(x) gsub(" ", "_", x),
                 hyphen = function(x) gsub(" ", "-", x), despace = function(x) gsub("[-_]", " ", x),
                 period = function(x) paste0(x, "."), padded = function(x) paste0("  ", x, " "),
                 rev_parts = rev_parts)
F <- list(
  alpha_type = list(f = function(x) q(.normalise_alpha_type(x, warn = FALSE)), map = .alpha_type_map),
  omega_type = list(f = function(x) q(.normalise_omega_type(x, warn = FALSE)), map = .omega_type_map),
  omega_matrix = list(f = function(x) q(.normalise_omega_matrix(x, warn = FALSE)), map = .omega_matrix_map),
  omega_estimator = list(f = function(x) q(.normalise_omega_estimator(x, warn = FALSE)), map = .omega_estimator_map),
  sem_basis = list(f = function(x) q(.normalise_sem_basis(x, warn = FALSE)), map = .sem_basis_map),
  scale_metric = list(f = function(x) q(.normalise_scale_metric(x, warn = FALSE)), map = .scale_metric_map),
  paired_d_type = list(f = function(x) q(.normalise_paired_d_type(x)), map = .paired_d_type_map))

test_that("labels sweep: the generic label normalisers are idempotent and read a cell's variants the same", {
  for (nm in names(F)) {
    g <- F[[nm]]
    dg <- identical(nm, "scale_metric")
    y <- as.character(g$f(gen))
    y2 <- as.character(g$f(y))
    idem_bad <- which(!is.na(y) & (is.na(y2) | y2 != y))
    expect_identical(gen[idem_bad], character(0), info = nm)
    rd <- .label_resolve(gen, g$map, digits = dg)$out
    ok <- which(!is.na(rd))
    expect_gt(length(ok), 20)
    for (vn in names(variants)) {
      xv <- variants[[vn]](gen[ok])
      changed <- xv != gen[ok]
      if (!any(changed)) next
      rv <- .label_resolve(xv, g$map, digits = dg)$out
      bad <- which(changed & (is.na(rv) | rv != rd[ok]))
      expect_identical(gen[ok][bad], character(0), info = paste(nm, vn))
    }
  }
})

test_that("labels sweep: icc_type is idempotent, reads a cell's variants the same, and its two readers agree", {
  y <- q(.normalise_icc_type(icc, warn = FALSE))
  expect_identical(q(.normalise_icc_type(y, warn = FALSE)), y)
  rd <- q(.icc_type_resolve(icc))
  ok <- which(!is.na(rd))
  expect_gt(length(ok), 1000)
  for (vn in names(variants)) {
    xv <- variants[[vn]](icc[ok])
    changed <- xv != icc[ok]
    if (!any(changed)) next
    rv <- q(.icc_type_resolve(xv))
    bad <- which(changed & (is.na(rv) | rv != rd[ok]))
    expect_identical(icc[ok][bad], character(0), info = vn)
  }
  un <- q(.icc_type_unrecognised(icc))
  blank <- .icc_type_is_blank(icc)
  expect_identical(icc[(is.na(rd) & !blank) != un], character(0))
  # the reorderings of the groups of a label that the 2026-11-07 sweep checked (each set reads
  # as one value)
  sets <- list(
    c("absolute agreement, two-way random, single measures", "two-way random, absolute agreement, single measures",
      "single measures, absolute agreement, two-way random", "two-way random single measures absolute agreement"),
    c("two-way random absolute agreement", "absolute agreement two-way random"),
    c("ICC(2,1) absolute agreement", "absolute agreement ICC(2,1)", "absolute agreement (ICC(2,1))"),
    c("average measures consistency", "consistency average measures", "consistency, average measures"),
    c("consistency ICC(3,k)", "ICC(3,k) consistency", "ICC(3,k), consistency"),
    c("agreement, average of 3 raters", "average of 3 raters, agreement", "agreement average of 3 raters"),
    c("Two-Way Random, Average Measures", "Average Measures, Two-Way Random", "average measures two-way random"),
    c("two-way mixed, average measures, absolute agreement", "absolute agreement, two-way mixed, average measures",
      "Two-way mixed effects, absolute agreement, multiple raters", "multiple raters, absolute agreement, two-way mixed effects"),
    c("ICC(3,1) consistency single measures", "single measures consistency ICC(3,1)"),
    c("single rater agreement", "agreement single rater", "agreement, single rater"))
  for (s in sets) {
    r <- q(.icc_type_resolve(s))
    expect_false(anyNA(r), info = s[1])
    expect_length(unique(r), 1L)
  }
})

test_that("labels sweep: icc_type, a cell naming the one-way model and a two-way model is unread (kC-05)", {
  one <- .icc_type_oneway
  two <- c(.icc_type_twoway, .icc_type_twoway_codes)
  # every code or psych row of the map, and every model name, is classed on the model axis
  codes <- names(.icc_type_map)[grepl("^icc[0-9ack]|raters|way", names(.icc_type_map))]
  expect_identical(setdiff(codes, c(one, two)), character(0))
  expect_identical(intersect(one, two), character(0))
  # each alone: the one-way keys and the two-way codes are read, a two-way name alone is not
  expect_false(anyNA(q(.icc_type_resolve(c(one, .icc_type_twoway_codes)))))
  expect_true(all(is.na(q(.icc_type_resolve(.icc_type_twoway)))))
  pairs <- expand.grid(a = one, b = two, stringsAsFactors = FALSE)
  cells <- c(paste(pairs$a, pairs$b, sep = ", "), paste(pairs$b, pairs$a, sep = " - "),
             paste(pairs$a, pairs$b, "average measures", sep = ", "),
             # one part read word by word, the two models separated by a space only (jC-08)
             paste(pairs$a, pairs$b), paste(pairs$b, pairs$a))
  rd <- q(.icc_type_resolve(cells))
  expect_identical(cells[!is.na(rd)], character(0))
  expect_true(all(q(.icc_type_unrecognised(cells))))
})

test_that("labels sweep: icc_type, a code whose number is followed by a rater word is unread (kC-04, jC-02)", {
  words <- unlist(strsplit(gsub("?", "", .icc_rater_words, fixed = TRUE), "|", fixed = TRUE))
  words <- unique(c(words, paste0(words, "s")))
  grid <- expand.grid(a = c("1", "2", "3", "A", "C"), b = c("1", "3", "k"), sep = c(",", ", ", ";"),
                      pre = c("ICC", "ICC "), stringsAsFactors = FALSE)
  bare <- paste0(grid$pre, grid$a, grid$sep, grid$b)
  code <- paste0("ICC(", grid$a, ",", grid$b, ")")
  # alone, the code without its parentheses reads as the code
  expect_identical(q(.icc_type_resolve(bare)), q(.icc_type_resolve(code)))
  expect_false(anyNA(q(.icc_type_resolve(code))))
  # followed by a word naming raters, measurements or occasions it is not rewritten: unread
  cells <- as.vector(outer(bare, words, paste))
  rd <- q(.icc_type_resolve(cells))
  expect_identical(cells[!is.na(rd)], character(0))
  # the same with the number inside parentheses that the word follows, or written after a
  # code closed on its first term, or with no separator but a space (jC-02, QJ25): unread too
  g2 <- expand.grid(a = c("1", "2", "3", "A", "C"), b = c("1", "3", "k"), w = words,
                    stringsAsFactors = FALSE)
  sisters <- c(paste0("ICC(", g2$a, ", ", g2$b, " ", g2$w, ")"),
               paste0("ICC(", g2$a, "; ", g2$b, " ", g2$w, ")"),
               paste0("ICC ", g2$a, " (", g2$b, " ", g2$w, ")"),
               paste0("ICC(", g2$a, ") ", g2$b, " ", g2$w),
               paste0("ICC ", g2$a, " ", g2$b, " ", g2$w),
               paste0("ICC ", g2$a, ": ", g2$b, " ", g2$w),
               paste0("ICC_", g2$a, "_", g2$b, "_", g2$w))
  rs <- q(.icc_type_resolve(sisters))
  expect_identical(sisters[!is.na(rs)], character(0))
  expect_true(all(q(.icc_type_unrecognised(sisters))))
})
