# Ordered categories in convert_df(): n_cat1_exp ... n_cat7_nexp, n_cat_improved, reverse_ordinal
# (2026-12-29). Invented tables.

.oc_q <- function(expr) suppressWarnings(suppressMessages(expr))
.oc_cols <- function(s) paste0("n_cat", 1:7, "_", s)
# one row: the counts of the two groups, and any other column
.oc_row <- function(exp, nexp, ..., study_id = "study 1") {
  d <- data.frame(study_id = study_id, stringsAsFactors = FALSE)
  d[.oc_cols("exp")] <- as.list(as.numeric(c(exp, rep(NA, 7 - length(exp)))))
  d[.oc_cols("nexp")] <- as.list(as.numeric(c(nexp, rep(NA, 7 - length(nexp)))))
  more <- list(...)
  d[names(more)] <- more
  d
}
.oc_run <- function(d, m = "g", ..., guidance = FALSE) {
  .oc_q(summary(convert_df(d, measure = m, verbose = FALSE, ...), flags = TRUE, guidance = guidance))
}
.oc_a <- list(exp = c(3, 14, 8, 4, 1, 0, 0), nexp = c(1, 5, 10, 9, 4, 1, 0))   # a global rating of seven categories
.oc_b <- list(exp = c(9, 4, 2), nexp = c(6, 4, 3))                              # better, the same, worse
.oc_c <- list(exp = c(6, 10, 9, 5), nexp = c(3, 6, 12, 9))

test_that("the three tables give the effect of their grouped counts", {
  d <- rbind(.oc_row(.oc_a$exp, .oc_a$nexp, n_cat_improved = NA, study_id = "study 1"),
             .oc_row(.oc_b$exp, .oc_b$nexp, n_cat_improved = 1, study_id = "study 2"),
             .oc_row(.oc_c$exp, .oc_c$nexp, n_cat_improved = 2, study_id = "study 3"))
  g <- .oc_run(d, "g")
  expect_equal(as.numeric(g$es_crude), c(0.90, 0.30, 0.53), tolerance = 0.01)
  expect_equal(as.numeric(g$se_crude), c(0.32, 0.41, 0.29), tolerance = 0.02)
  expect_identical(as.character(g$info_used_crude), rep("ordinal_counts", 3))
  expect_equal(as.numeric(.oc_run(d, "or")$es_crude), c(5.23, 1.75, 2.67), tolerance = 0.002)
  # under every measure a 2x2 table gives, the same numbers as es_from_ordinal_counts() and as the table
  tab <- data.frame(study_id = d$study_id, n_cases_exp = c(17, 9, 16), n_cases_nexp = c(6, 6, 9),
                    n_controls_exp = c(13, 6, 14), n_controls_nexp = c(24, 7, 21))
  for (m in c("d", "g", "or", "logor", "rr", "rd", "nnt", "r", "z")) {
    s <- .oc_run(d, m); t <- .oc_run(tab, m)
    for (k in c("es_crude", "se_crude", "es_ci_lo_crude", "es_ci_up_crude")) {
      expect_equal(as.numeric(s[[k]]), as.numeric(t[[k]]), info = paste(m, k))
    }
    expect_false(anyNA(as.numeric(s$es_crude)), info = m)
    expect_true(all(is.na(s$es_adjusted)), info = m)
  }
  f <- rbind(es_from_ordinal_counts(.oc_a$exp, .oc_a$nexp), es_from_ordinal_counts(.oc_b$exp, .oc_b$nexp, 1),
             es_from_ordinal_counts(.oc_c$exp, .oc_c$nexp, 2))
  expect_equal(as.numeric(g$es_crude), f$g)
  # nothing to say about a correct row
  expect_false(any(grepl("n_cat|categor", g$flags_crude)))
  # the measures without a 2x2 table keep the row without an effect, and without an alert
  for (m in c("md", "irr", "logvr")) expect_true(all(is.na(.oc_run(d, m)$es_crude)), info = m)
})

test_that("the long format and split_adjusted = FALSE give the same effect", {
  d <- .oc_row(.oc_c$exp, .oc_c$nexp, n_cat_improved = 2)
  ref <- as.numeric(.oc_run(d, "g")$es_crude)
  l <- .oc_run(d, "g", split_adjusted = TRUE, format_adjusted = "long")
  expect_equal(as.numeric(l$es[l$info_used %in% "ordinal_counts"]), ref)
  expect_equal(as.numeric(.oc_run(d, "g", split_adjusted = FALSE)$es), ref)
})

test_that("reverse_ordinal reverses the direction, and no other column does", {
  d <- .oc_row(.oc_c$exp, .oc_c$nexp, n_cat_improved = 2)
  ref <- as.numeric(.oc_run(d, "g")$es_crude)
  expect_equal(as.numeric(.oc_run(cbind(d, reverse_ordinal = TRUE), "g")$es_crude), -ref)
  expect_equal(as.numeric(.oc_run(cbind(d, reverse_ordinal = FALSE), "g")$es_crude), ref)
  expect_equal(as.numeric(.oc_run(cbind(d, reverse_2x2 = TRUE), "g")$es_crude), ref)
  f <- es_from_ordinal_counts(.oc_c$exp, .oc_c$nexp, 2, reverse_ordinal = TRUE)
  expect_equal(f$g, -ref)
  # the checks that read the 2x2 table back know the direction: a reversed row has no further alert
  for (m in c("or", "rr", "rd", "nnt")) {
    x <- cbind(d, reverse_ordinal = TRUE, baseline_risk = 0.3)
    y <- cbind(d, baseline_risk = 0.3)
    bad <- function(z) grepl("\\[INVALID\\]|\\[UNUSUAL\\]", .oc_run(z, m)$flags_crude)
    expect_identical(bad(x), bad(y), info = m)
    expect_false(bad(y), info = m)
  }
})

test_that("an empty category stops the row and is named, a category entered as 0 does not", {
  # category 3 of the exposed group left empty, with a later category filled
  d <- .oc_row(c(6, 10, NA, 5), .oc_c$nexp, n_cat_improved = 2)
  s <- .oc_run(d, "g")
  expect_true(is.na(s$es_crude))
  expect_match(s$flags_crude, "'n_cat3_exp'", fixed = TRUE)
  expect_match(s$flags_crude, "enter 0", ignore.case = TRUE)
  expect_false(grepl("n_cat3_nexp|n_cat4", s$flags_crude))
  # the last category filled in the other group only
  s <- .oc_run(.oc_row(c(6, 10, 9), .oc_c$nexp, n_cat_improved = 2), "g")
  expect_true(is.na(s$es_crude))
  expect_match(s$flags_crude, "'n_cat4_exp'", fixed = TRUE)
  # one category in each group is no table
  s <- .oc_run(.oc_row(6, 3, n_cat_improved = 1), "g")
  expect_true(is.na(s$es_crude))
  expect_match(s$flags_crude, "'n_cat2_exp'", fixed = TRUE)
  # 0 entered: an effect, and no alert
  s <- .oc_run(.oc_row(c(6, 10, 0, 5), .oc_c$nexp, n_cat_improved = 2), "g")
  expect_false(is.na(s$es_crude))
  expect_false(grepl("n_cat", s$flags_crude))
  # the empty category is named beside another input too, whose effect stays
  s <- .oc_run(cbind(d, n_exp = 21, n_nexp = 30, cohen_d = 0.4), "g")
  expect_identical(as.character(s$info_used_crude), "cohen_d")
  expect_match(s$flags_crude, "'n_cat3_exp'", fixed = TRUE)
})

test_that("the number of improved categories is asked unless the seven categories are filled", {
  # seven categories: 2 when empty, and another number when it is given
  expect_equal(as.numeric(.oc_run(.oc_row(.oc_a$exp, .oc_a$nexp), "or")$es_crude), 5.23, tolerance = 0.002)
  s <- .oc_run(.oc_row(.oc_a$exp, .oc_a$nexp, n_cat_improved = 3), "or")
  expect_equal(as.numeric(s$es_crude), (25 / 5) / (16 / 14))
  # fewer categories: no effect, and an alert that asks for it
  s <- .oc_run(.oc_row(.oc_c$exp, .oc_c$nexp), "g")
  expect_true(is.na(s$es_crude))
  expect_match(s$flags_crude, "'n_cat_improved'", fixed = TRUE)
  expect_false(grepl("n_cat[1-7]", s$flags_crude))
  # a number that leaves no category on one side, or is not a whole number
  for (k in c(0, 4, 5, 1.5, -1)) {
    s <- .oc_run(.oc_row(.oc_c$exp, .oc_c$nexp, n_cat_improved = k), "g")
    expect_true(is.na(s$es_crude), info = k)
    expect_match(s$flags_crude, "'n_cat_improved'", fixed = TRUE, info = k)
  }
  # the limits that are allowed say nothing
  for (k in 1:3) {
    s <- .oc_run(.oc_row(.oc_c$exp, .oc_c$nexp, n_cat_improved = k), "g")
    expect_false(is.na(s$es_crude), info = k)
    expect_false(grepl("n_cat", s$flags_crude), info = k)
  }
  # the column alone, without any count, is not an input
  s <- .oc_run(data.frame(study_id = "study 1", n_cat_improved = 2, n_exp = 20, n_nexp = 20, cohen_d = 0.4), "g")
  expect_identical(as.character(s$info_used_crude), "cohen_d")
  expect_false(grepl("n_cat", s$flags_crude))
})

test_that("percentages, negative numbers and empty groups give no effect and are named", {
  s <- .oc_run(.oc_row(c(60.5, 26.7, 12.8), .oc_b$nexp, n_cat_improved = 1), "g")
  expect_true(is.na(s$es_crude))
  expect_match(s$flags_crude, "'n_cat1_exp' = 60.5", fixed = TRUE)
  expect_match(s$flags_crude, "percentage", fixed = TRUE)
  for (ci in c(TRUE, FALSE)) {
    s <- .oc_run(.oc_row(c(9, -4, 2), .oc_b$nexp, n_cat_improved = 1), "g", correct_inputs = ci)
    expect_true(is.na(s$es_crude), info = ci)
    expect_match(s$flags_crude, "n_cat2_exp", fixed = TRUE, info = ci)
    expect_false(grepl("enter 0", s$flags_crude, ignore.case = TRUE), info = ci)
  }
  s <- .oc_run(.oc_row(c(0, 0, 0), .oc_b$nexp, n_cat_improved = 1), "g")
  expect_true(is.na(s$es_crude))
  expect_match(s$flags_crude, "no participant", fixed = TRUE)
  # a text in a cell stops, as in every column of numbers
  d <- .oc_row(.oc_b$exp, .oc_b$nexp, n_cat_improved = 1)
  d$n_cat1_exp <- "nine"
  expect_error(.oc_q(convert_df(d, measure = "g", verbose = FALSE)), "n_cat1_exp")
})

test_that("the group sizes are the sums of the categories, and a smaller n_exp is named", {
  d <- .oc_row(.oc_c$exp, .oc_c$nexp, n_cat_improved = 2)
  ref <- .oc_run(d, "g")
  # smaller than the 30 participants of the categories: said, and the effect stays
  s <- .oc_run(cbind(d, n_exp = 20, n_nexp = 30), "g")
  expect_equal(as.numeric(s$es_crude), as.numeric(ref$es_crude))
  expect_equal(as.numeric(s$se_crude), as.numeric(ref$se_crude))
  expect_match(s$flags_crude, "'n_exp' = 20", fixed = TRUE)
  expect_false(grepl("'n_nexp'", s$flags_crude, fixed = TRUE))
  # equal, or larger (participants without a rating): nothing to say
  for (n in c(30, 41)) {
    s <- .oc_run(cbind(d, n_exp = n, n_nexp = n), "g")
    expect_equal(as.numeric(s$es_crude), as.numeric(ref$es_crude), info = n)
    expect_false(grepl("categor|n_exp|n_nexp", s$flags_crude), info = n)
  }
})

test_that("the entry comes after every other one and changes none", {
  o <- .oc_row(.oc_c$exp, .oc_c$nexp, n_cat_improved = 2)
  others <- list(
    cohen_d = data.frame(n_exp = 30, n_nexp = 30, cohen_d = 0.1),
    "2x2" = data.frame(n_cases_exp = 12, n_cases_nexp = 11, n_controls_exp = 18, n_controls_nexp = 19),
    mann_whitney_z = data.frame(n_exp = 30, n_nexp = 30, mann_whitney_z = 0.4)
  )
  for (nm in names(others)) {
    alone <- cbind(study_id = "study 1", others[[nm]]); both <- cbind(o, others[[nm]])
    for (sel in c("auto", "minimum", "maximum")) for (m in c("d", "g", "or", "r")) {
      a <- .oc_run(alone, m, es_selected = sel); b <- .oc_run(both, m, es_selected = sel)
      lab <- paste(nm, sel, m)
      expect_identical(as.character(b$info_used_crude), nm, info = lab)
      expect_equal(as.numeric(b$es_crude), as.numeric(a$es_crude), info = lab)
      expect_equal(as.numeric(b$se_crude), as.numeric(a$se_crude), info = lab)
    }
  }
  # an adjusted effect is kept in its scope, and first when the two scopes are read together
  adj <- cbind(o, n_exp = 30, n_nexp = 30, user_es_adj = 0.2, user_se_adj = 0.25, user_es_measure_adj = "g")
  s <- .oc_run(adj, "g")
  expect_equal(as.numeric(s$es_adjusted), 0.2)
  expect_identical(as.character(s$info_used_crude), "ordinal_counts")
  expect_equal(as.numeric(.oc_run(adj, "g", split_adjusted = FALSE)$es), 0.2)
  # alone, it is the minimum and the maximum too
  for (sel in c("minimum", "maximum")) {
    expect_identical(as.character(.oc_run(o, "g", es_selected = sel)$info_used_crude), "ordinal_counts", info = sel)
  }
  # and a hierarchy that names it takes it first
  s <- .oc_run(cbind(o, others$cohen_d), "g", es_selected = "hierarchy", hierarchy = "ordinal_counts > cohen_d")
  expect_identical(as.character(s$info_used_crude), "ordinal_counts")
  # its place in every measure it gives
  for (m in c("d", "or", "rr", "rd", "nnt", "r")) {
    ord <- vapply(.oc_q(convert_df(o, measure = m, verbose = FALSE)), function(fr) as.character(unique(fr$info_used)[1]), "")
    expect_identical(length(ord), 102L, info = m)
    before <- c("user_input_crude", "user_input_adj", "2x2", "or_se", "chisq",
                if (m %in% c("d", "or", "r")) c("cohen_d", "ancova_t", "mann_whitney_z", "ancova_md_sd_crude"))
    expect_true(all(match(before, ord) < match("ordinal_counts", ord)), info = m)
  }
})

test_that("a number needed to treat without a standard error keeps its place before the entry", {
  # (under nnt an estimate with its standard error is preferred to one without, but not this one)
  o <- .oc_row(.oc_c$exp, .oc_c$nexp, n_cat_improved = 2)
  bare <- list(rd_se = data.frame(rd = -0.1), or_se = data.frame(or = 2, baseline_risk = 0.3))
  for (nm in names(bare)) {
    alone <- cbind(study_id = "study 1", bare[[nm]]); both <- cbind(o, bare[[nm]])
    for (sel in c("auto", "minimum", "maximum")) {
      a <- .oc_run(alone, "nnt", es_selected = sel); b <- .oc_run(both, "nnt", es_selected = sel)
      lab <- paste(nm, sel)
      expect_false(is.na(a$es_crude), info = lab)
      expect_true(is.na(a$se_crude), info = lab)
      for (cl in c("es_crude", "se_crude", "info_used_crude")) expect_identical(b[[cl]], a[[cl]], info = paste(lab, cl))
    }
    # the two estimates are counted, and both are in the view of one row per method
    expect_equal(as.numeric(.oc_run(both, "nnt")$n_estimations_crude), 2, info = nm)
    v <- .oc_q(summary(convert_df(both, measure = "nnt", verbose = FALSE, main_es = FALSE)))
    expect_setequal(as.character(v$info_used), c(nm, "ordinal_counts"))
    # a hierarchy that names the entry first takes it
    h <- .oc_run(both, "nnt", es_selected = "hierarchy", hierarchy = paste("ordinal_counts >", nm))
    expect_identical(as.character(h$info_used_crude), "ordinal_counts", info = nm)
  }
  # the other methods keep their rule: the estimate with its standard error is taken
  two <- cbind(o, or = 2, baseline_risk = 0.3, rr = 1.5, logrr_se = 0.2)
  s <- .oc_run(two, "nnt")
  expect_identical(as.character(s$info_used_crude), as.character(.oc_run(two[!grepl("n_cat", names(two))], "nnt")$info_used_crude))
  expect_false(is.na(s$se_crude))
})

test_that("a table with no improvement in a group follows the 2x2 table", {
  z <- .oc_row(c(5, 6, 4), c(0, 8, 7), n_cat_improved = 1)
  tab <- data.frame(study_id = "study 1", n_cases_exp = 5, n_cases_nexp = 0, n_controls_exp = 10, n_controls_nexp = 15)
  for (m in c("g", "or", "rr", "rd", "r", "z")) {
    s <- .oc_run(z, m); t <- .oc_run(tab, m)
    expect_equal(as.numeric(s$es_crude), as.numeric(t$es_crude), info = m)
    # the same alerts, by name (the 2x2 table names its cells)
    tags <- function(f) sort(regmatches(f, gregexpr("\\[[A-Z]+\\]", f))[[1]])
    expect_identical(tags(s$flags_crude), tags(t$flags_crude), info = m)
  }
  # under z, no Fisher's z exists: said on the columns of the entry
  expect_match(.oc_run(z, "z")$flags_crude, "'n_cat1_nexp'", fixed = TRUE)
  # nobody improved in either group
  expect_match(.oc_run(.oc_row(c(0, 6, 4), c(0, 8, 7), n_cat_improved = 1), "or")$flags_crude, "Double-zero", fixed = TRUE)
})

test_that("equal proportions of improvement have no number needed to treat, and the note names the entry", {
  s <- .oc_run(.oc_row(c(5, 6, 4), c(5, 2, 8), n_cat_improved = 1, baseline_risk = 0.4), "nnt")
  expect_true(is.na(s$se_crude) || is.na(s$es_crude) || !is.finite(as.numeric(s$es_crude)))
  expect_match(s$flags_crude, "'n_cat1_exp'", fixed = TRUE)
  expect_false(grepl("n_cat3|'baseline_risk' =", s$flags_crude))
})

test_that("the guidance asks for what the row lacks", {
  g <- function(d) .oc_run(d, "g", guidance = TRUE)$es_guidance_crude
  expect_match(g(.oc_row(.oc_c$exp, .oc_c$nexp)), "[complete input]: only add 'n_cat_improved'", fixed = TRUE)
  # an empty category: that cell and no other
  x <- g(.oc_row(c(6, 10, NA, 5), .oc_c$nexp, n_cat_improved = 2))
  expect_match(x, "n_cat3_exp", fixed = TRUE)
  expect_false(grepl("n_cat[4-7]|n_cat3_nexp", x))
  # a complete input that gives nothing is given its cause
  expect_match(g(.oc_row(c(60.5, 26.7, 12.8), .oc_b$nexp, n_cat_improved = 1)), "percentage", fixed = TRUE)
  expect_match(g(.oc_row(.oc_c$exp, .oc_c$nexp, n_cat_improved = 4)), "'n_cat_improved' = 4", fixed = TRUE)
  # a row without any count is not sent to this entry
  expect_false(grepl("n_cat", g(data.frame(study_id = "study 1", n_exp = 20, n_nexp = 20, student_t = NA_real_, mean_exp = 3))))
})

test_that("the extraction sheets and the table of inputs know the entry", {
  cols <- c(.oc_cols("exp"), .oc_cols("nexp"), "n_cat_improved", "reverse_ordinal")
  for (m in c("all", "d", "g", "or", "rr", "rd", "nnt", "r", "z")) {
    # (under d, g, r and z a table is a converted input)
    sh <- .oc_q(data_extraction_sheet(measure = m, type_of_measure = "natural+converted", verbose = FALSE,
                                      extension = "data.frame"))
    expect_true(all(cols %in% names(sh)), info = m)
  }
  expect_false(any(cols %in% names(.oc_q(data_extraction_sheet(measure = "md", verbose = FALSE, extension = "data.frame")))))
  t <- see_input_data(measure = "all", verbose = FALSE)
  t <- t[t$hierarch_name %in% "ordinal_counts", ]
  expect_identical(nrow(t), 1L)
  expect_false(anyNA(t))
  expect_identical(t$corresponding_R_function, "es_from_ordinal_counts()")
  # a sheet read back as text gives the same effect
  d <- .oc_row(.oc_c$exp, .oc_c$nexp, n_cat_improved = 2, reverse_ordinal = "yes")
  d[cols[1:15]] <- lapply(d[cols[1:15]], as.character)
  expect_equal(as.numeric(.oc_run(d, "g")$es_crude), -as.numeric(.oc_run(.oc_row(.oc_c$exp, .oc_c$nexp, n_cat_improved = 2), "g")$es_crude))
})

test_that("pool_arms() adds the categories of the pooled arms and divides those of a shared arm", {
  shared <- c(3, 6, 12, 9)
  d <- rbind(.oc_row(c(6, 10, 9, 5), shared, n_cat_improved = 2, n_exp = 30, n_nexp = 30),
             .oc_row(c(4, 8, 7, 6), shared, n_cat_improved = 2, n_exp = 25, n_nexp = 30))
  d$side <- "exp"
  p <- .oc_q(pool_arms(d, study_id = "study_id", pool_side = "side", method = "pool", verbose = FALSE))
  expect_identical(nrow(p), 1L)
  expect_equal(as.numeric(unlist(p[.oc_cols("exp")[1:4]])), c(10, 18, 16, 11))
  expect_equal(as.numeric(unlist(p[.oc_cols("nexp")[1:4]])), shared)
  expect_equal(as.numeric(p$n_cat_improved), 2)
  expect_equal(as.numeric(.oc_run(p, "or")$es_crude), (28 / 27) / (9 / 21))
  # split: whole participants, each row's categories add up to its share of the group, and none is lost
  s <- .oc_q(pool_arms(d, study_id = "study_id", pool_side = "side", method = "split", verbose = FALSE))
  sh <- as.matrix(s[.oc_cols("nexp")[1:4]])
  expect_equal(unname(colSums(sh)), shared)
  expect_equal(unname(rowSums(sh)), as.numeric(s$n_nexp))
  expect_true(all(sh == round(sh)))
  expect_equal(unname(as.matrix(s[.oc_cols("exp")[1:4]])), unname(as.matrix(d[.oc_cols("exp")[1:4]])))
  expect_false(any(grepl("n_cat|categor", .oc_run(s, "or")$flags_crude)))
  # arms whose limit or direction differs cannot be added up
  for (x in list(list("n_cat_improved", c(2, 1)), list("reverse_ordinal", c(TRUE, FALSE)))) {
    d2 <- d; d2[[x[[1]]]] <- x[[2]]
    expect_warning(p2 <- pool_arms(d2, study_id = "study_id", pool_side = "side", method = "pool", verbose = FALSE), x[[1]])
    expect_true(all(is.na(unlist(p2[.oc_cols("exp")]))), info = x[[1]])
  }
  # an arm without its categories: the pooled row has none either
  d3 <- d; d3$n_cat2_exp[2] <- NA
  expect_warning(p3 <- pool_arms(d3, study_id = "study_id", pool_side = "side", method = "pool", verbose = FALSE), "n_cat2_exp")
  expect_true(is.na(p3$n_cat2_exp))
  # percentages that add up to a whole number are not read as participants
  d4 <- d; d4$n_cat1_exp <- c(20.5, 16.5)
  expect_warning(p4 <- pool_arms(d4, study_id = "study_id", pool_side = "side", method = "pool", verbose = FALSE), "whole numbers")
  expect_true(all(is.na(unlist(p4[.oc_cols("exp")]))))
})

test_that("a dataset without these columns is not changed", {
  a <- .oc_q(convert_df(df.haza[1:20, ], measure = "g", verbose = FALSE))
  s <- .oc_q(summary(a, flags = TRUE))
  expect_false(any(s$info_used_crude %in% "ordinal_counts"))
  expect_false(any(grepl("n_cat", s$flags_crude)))
})
