## A Cohen's d or Hedges' g of the changes of two groups through convert_df(), summary(), the checks,
## the guidance, pool_arms(), the sheets and the pages (2026-12-01). The columns cohen_d_change,
## hedges_g_change and cohen_d_change_type did not exist before this batch: on the tree before it
## every block fails or errors (the rows have no estimate, the columns are on no sheet, the
## functions do not exist).

skip_on_cran()

.dp_q <- function(e) suppressWarnings(suppressMessages(e))
.dp_run <- function(d, measure = "g", ..., flags = TRUE, guidance = TRUE) {
  r <- .dp_q(convert_df(d, measure = measure, verbose = FALSE, ...))
  list(r = r, s = .dp_q(summary(r, flags = flags, guidance = guidance)))
}
.dp_flags <- function(s, i = 1) trimws(strsplit(ifelse(is.na(s$flags_crude[i]), "", s$flags_crude[i]), "; ", fixed = TRUE)[[1]])
.dp_j <- function(df) exp(lgamma(df / 2) - 0.5 * log(df / 2) - lgamma((df - 1) / 2))
# Gattino et al. (2011): two groups of 12, a d of the SD of the change of 0.39 printed beside the t
.dp_two <- function() {
  data.frame(study_id = c("d", "g"), n_exp = 12, n_nexp = 12,
             cohen_d_change = c(0.39, NA), hedges_g_change = c(NA, 0.38),
             cohen_d_change_type = "change_score", stringsAsFactors = FALSE)
}

test_that("convert_df() reads the d and the g of the changes under d, g, r, z and or, as the direct calls do", {
  d <- .dp_two()
  for (pp in c("cooper", "morris_dz")) for (m in c("d", "g", "or", "r", "z")) {
    x <- .dp_run(d, m, pre_post_to_smd = pp, flags = FALSE, guidance = FALSE)
    expect_identical(as.character(x$s$info_used_crude), c("cohen_d_change", "hedges_g_change"), info = m)
    direct <- list(es_from_cohen_d_change(0.39, 12, 12, cohen_d_change_type = "change_score", pre_post_to_smd = pp),
                   es_from_hedges_g_change(0.38, 12, 12, cohen_d_change_type = "change_score", pre_post_to_smd = pp))
    col <- switch(m, or = "logor", m)
    got <- if (m == "or") log(x$s$es_crude) else x$s$es_crude
    expect_equal(got, vapply(direct, function(e) e[[col]], 1), tolerance = 1e-10, info = paste(pp, m))
  }
  # the standardizer asked in the column of a row (bonett and morris_dav given as cooper)
  d$pre_post_to_smd <- c("morris_dz", "bonett")
  s <- .dp_run(d, "d", flags = FALSE, guidance = FALSE)$s
  expect_equal(s$es_crude, c(0.39, 0.38 / .dp_j(22) * sqrt(0.4)), tolerance = 1e-10)
  # under md the d gives the md of the two mean changes, with the SE of the t the d implies
  d2 <- data.frame(study_id = "a", n_exp = 12, n_nexp = 12, cohen_d_change = 0.39,
                   cohen_d_change_type = "change_score", mean_change_exp = 3, mean_change_nexp = 1)
  s2 <- .dp_run(d2, "md", flags = FALSE, guidance = FALSE)$s
  expect_equal(c(s2$es_crude, s2$se_crude), c(2, 2 / (0.39 / sqrt(1 / 12 + 1 / 12))), tolerance = 1e-10)
  # not read under the within-group measures, below the line under rr, rd and nnt
  for (m in c("dw", "gw", "mdw", "rr", "rd", "nnt")) {
    expect_true(all(is.na(.dp_run(d, m, flags = FALSE, guidance = FALSE)$s$es_crude)), info = m)
  }
})

test_that("the hierarchy: after the t and F of the changes and the md of the changes, no selection moves", {
  r <- .dp_q(convert_df(.dp_two(), measure = "g", verbose = FALSE))
  expect_length(r, 102L)
  ord <- vapply(r, function(fr) as.character(unique(fr$info_used)[1]), "")
  k <- match(c("student_t_change", "anova_f_change", "student_t_change_pval", "anova_f_change_pval",
               "etasq_change", "md_change_se", "md_change_ci", "md_change_pval", "cohen_d_change", "hedges_g_change"), ord)
  expect_identical(k, k[1] + 0:9)
  # a row with another route keeps its estimate: the mean changes with their SDs, the t of the changes
  rows <- data.frame(study_id = c("a", "b"), n_exp = 30, n_nexp = 34,
                     mean_change_exp = c(-6.1, NA), mean_change_nexp = c(-2.4, NA),
                     mean_change_sd_exp = c(5, NA), mean_change_sd_nexp = c(5.5, NA),
                     student_t_change = c(NA, -2.6), cohen_d_change = -0.9,
                     cohen_d_change_type = "change_score", stringsAsFactors = FALSE)
  s <- .dp_run(rows, "g", flags = FALSE, guidance = FALSE)$s
  expect_identical(as.character(s$info_used_crude), c("mean_change_sd", "student_t_change"))
  # the d and the md of the changes in turn take the row where nothing above gives the measure
  one <- data.frame(study_id = "a", n_exp = 25, n_nexp = 23, md_change = 4.84, md_change_se = 2.03,
                    cohen_d_change = 0.34, cohen_d_change_type = "raw_score")
  expect_identical(as.character(.dp_run(one, "g", flags = FALSE, guidance = FALSE)$s$info_used_crude), "md_change_se")
})

test_that("a value without its type: no estimate, named at Tier 1, and the guidance asks for the type", {
  d <- data.frame(study_id = c("a", "b", "c"), n_exp = 20, n_nexp = 20, cohen_d_change = 0.4,
                  hedges_g_change = c(NA, 0.4, NA),
                  cohen_d_change_type = c(NA, "not reported", "sd of nothing"), stringsAsFactors = FALSE)
  x <- .dp_run(d, "g")
  expect_true(all(is.na(x$s$es_crude)))
  expect_true(any(grepl("^\\[INFO\\] 'cohen_d_change_type' is missing: 'cohen_d_change' gives no effect size", .dp_flags(x$s, 1))))
  expect_true(any(grepl("^\\[INFO\\] 'cohen_d_change_type' is missing: 'cohen_d_change' and 'hedges_g_change' give no effect size", .dp_flags(x$s, 2))))
  f3 <- .dp_flags(x$s, 3)
  expect_true(any(grepl("[UNUSUAL] Unrecognised 'cohen_d_change_type' value 'sd of nothing' - it is read as a blank", f3, fixed = TRUE)))
  expect_false(any(grepl("is missing", f3, fixed = TRUE)))
  for (i in 1:3) expect_match(x$s$es_guidance_crude[i], "[complete input]: only add 'cohen_d_change_type'", fixed = TRUE)
  # the type is stored normalised, and a row without it reads no correlation (no default-r note)
  expect_true(all(is.na(attr(x$r, "raw_data")$cohen_d_change_type[1:2])))
  expect_false(any(grepl("Default r_pre_post", .dp_flags(x$s, 1), fixed = TRUE)))
  typed <- .dp_run(transform(d[1, ], cohen_d_change_type = "baseline SD"), "g")
  expect_identical(attr(typed$r, "raw_data")$cohen_d_change_type, "raw_score")
  expect_true(any(grepl("Default r_pre_post", .dp_flags(typed$s), fixed = TRUE)))
  # under a measure the routes do not give, no note
  expect_false(any(grepl("cohen_d_change_type", .dp_flags(.dp_run(d, "rr")$s, 1), fixed = TRUE)))
})

test_that("a d contradicting the two mean changes: no estimate, the [INVALID], its record and the guidance", {
  d <- data.frame(study_id = "a", n_exp = 20, n_nexp = 20, cohen_d_change = -0.4, hedges_g_change = -0.39,
                  cohen_d_change_type = "change_score", mean_change_exp = 3, mean_change_nexp = 1,
                  stringsAsFactors = FALSE)
  x <- .dp_run(d, "g")
  expect_true(is.na(x$s$es_crude))
  f <- .dp_flags(x$s)
  expect_true(any(grepl("[INVALID] Sign of 'cohen_d_change' (-0.4) disagrees with 'mean_change_exp' - 'mean_change_nexp' (2): one of them is wrong", f, fixed = TRUE)))
  expect_true(any(grepl("[INVALID] Sign of 'hedges_g_change' (-0.39) disagrees", f, fixed = TRUE)))
  rec <- attr(x$r, "no_estimate")
  expect_setequal(rec$method[rec$cause == "change_sign_conflict"], c("cohen_d_change", "hedges_g_change"))
  expect_match(x$s$es_guidance_crude, "Sign of 'cohen_d_change'", fixed = TRUE)
  # not written under a measure the routes do not give
  expect_false(any(grepl("Sign of", .dp_flags(.dp_run(d, "rr")$s), fixed = TRUE)))
  # written whatever the other routes of the row give: here the mean changes with their SDs give the
  # estimate, and the d and the md of the changes of the wrong sign are still named
  d2 <- transform(d, mean_change_sd_exp = 4, mean_change_sd_nexp = 4.5, md_change = -2, md_change_se = 0.9)
  x2 <- .dp_run(d2, "g")
  expect_identical(as.character(x2$s$info_used_crude), "mean_change_sd")
  f2 <- .dp_flags(x2$s)
  for (cl in c("cohen_d_change", "hedges_g_change", "md_change")) {
    expect_identical(sum(grepl(paste0("[INVALID] Sign of '", cl, "'"), f2, fixed = TRUE)), 1L, info = cl)
  }
})

test_that("the checks: the pooled note, F1 on the raw-score metric, the reading of r, the pair of two types", {
  d <- data.frame(study_id = c("a", "b", "c"), n_exp = 30, n_nexp = 30, cohen_d_change = 0.5,
                  cohen_d_change_type = "change_score",
                  mean_change_exp = c(NA, NA, 2), mean_change_sd_exp = c(NA, NA, 4),
                  mean_change_nexp = c(NA, NA, 0), mean_change_sd_nexp = c(NA, NA, 4.5),
                  stringsAsFactors = FALSE)
  s <- .dp_run(d, "g")$s
  # E15: the row of a d of the changes beside a row standardized by each group's SD
  expect_true(any(grepl("^\\[INFO\\] Pooled standardizer: a d or g comparing the two groups' changes does not identify the SD of each group \\(from cohen_d_change\\), so this row divides the difference by one SD pooled across the groups, while other rows in this pool standardize each group by its own SD",
                        .dp_flags(s, 1))))
  # the rule of a within-group d or g, with the type of the row: free of r only for a d of the
  # change-score type under morris_dz
  expect_identical(.route_uses_r("cohen_d_change", r_free = TRUE, cd_r_free = TRUE), FALSE)
  expect_identical(.route_uses_r("cohen_d_change", r_free = TRUE, cd_r_free = FALSE), TRUE)
  expect_identical(.route_uses_r(c("md_change_se", "mann_whitney_u_change"), r_free = TRUE), c(FALSE, FALSE))
  expect_identical(.route_uses_r(c("md_change_se", "mann_whitney_pval_change"), r_free = FALSE), c(TRUE, TRUE))
  for (rt in c("cohen_d_change", "hedges_g_change")) {
    expect_identical(.r_est_dependent(rep(rt, 4), rep(NA, 4), "g", c("cooper", "morris_dz", "cooper", "morris_dz"), NA,
                                      cd_type = c("change_score", "change_score", "raw_score", "raw_score")),
                     c(TRUE, FALSE, FALSE, TRUE))
  }
  expect_true(all(c(.md_change_routes(), .change_d_routes()) %in% .e14_change_routes()))
  # F1's floor follows sqrt(2 (1 - r)) under cooper on the d of the changes too: a correct row at r = 0.9
  # is not reported
  hi <- data.frame(study_id = "a", n_exp = 200, n_nexp = 200, cohen_d_change = 0.3,
                   cohen_d_change_type = "change_score", r_pre_post_exp = 0.9, r_pre_post_nexp = 0.9)
  expect_false(any(grepl("SE below", .dp_flags(.dp_run(hi, "g")$s), fixed = TRUE)))
  # a d of the raw-score type beside a t of the changes: not compared at an imputed r, compared at
  # an entered one (Sharda 2018, CCC-2: d 0.34, t 4.84 / 2.0269)
  two <- data.frame(study_id = c("a", "b"), n_exp = 25, n_nexp = 23, student_t_change = 4.84 / 2.0269,
                    cohen_d_change = 0.34, cohen_d_change_type = "raw_score",
                    r_pre_post_exp = c(NA, 0.3), r_pre_post_nexp = c(NA, 0.3))
  for (pp in c("cooper", "morris_dz")) {
    st <- .dp_run(two, "g", pre_post_to_smd = pp)$s
    expect_false(any(grepl("^\\[DISCORDANT\\]", .dp_flags(st, 1))), info = pp)
    expect_true(any(grepl("^\\[DISCORDANT\\]", .dp_flags(st, 2))), info = pp)
  }
})

test_that("pool_arms(): the d and the g of the changes are statistics of the comparison", {
  pa <- data.frame(study_id = "s", pool_side = c("exp", "exp"), n_exp = c(10, 12), n_nexp = 20,
                   cohen_d_change = c(.3, .4), hedges_g_change = c(.3, .4), cohen_d_change_type = "change_score",
                   reverse_cohen_d_change = c(TRUE, TRUE), stringsAsFactors = FALSE)
  w <- character(0)
  p <- withCallingHandlers(pool_arms(pa, "study_id", "pool_side", method = "pool"),
                           warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  for (cl in c("cohen_d_change", "hedges_g_change")) {
    expect_true(is.na(p[[cl]]), info = cl)
    expect_true(any(grepl(cl, w, fixed = TRUE)), info = cl)
  }
  expect_identical(p$cohen_d_change_type, "change_score")
  sp <- .dp_q(pool_arms(pa, "study_id", "pool_side", method = "split"))
  expect_identical(sp$n_nexp, c(10, 10))
  # the d is kept (it holds no n), the g rescaled to keep the d behind it: J(N_new - 2) / J(N_old - 2)
  expect_identical(sp$cohen_d_change, c(.3, .4))
  expect_equal(sp$hedges_g_change, c(.3, .4) * .dp_j(c(18, 20)) / .dp_j(c(28, 30)), tolerance = 1e-12)
  expect_identical(sp$reverse_cohen_d_change, c(TRUE, TRUE))
})

test_that("the sheets, the table of input data and the pages say where a d of the changes goes", {
  cols <- c("cohen_d_change", "hedges_g_change", "cohen_d_change_type",
            "reverse_cohen_d_change", "reverse_hedges_g_change")
  sheet <- function(m, ty) names(suppressMessages(data_extraction_sheet(measure = m, type_of_measure = ty,
                                                                        extension = "data.frame", verbose = FALSE)))
  for (m in c("d", "g", "md")) for (ty in c("natural", "natural+converted")) {
    expect_true(all(cols %in% sheet(m, ty)), info = paste(m, ty))
  }
  for (m in c("or", "r", "z")) expect_true(all(cols %in% sheet(m, "natural+converted")), info = m)
  expect_true(all(cols %in% sheet("all", "natural")))
  for (m in c("dw", "gw", "mdw", "rr", "rd", "nnt", "irr", "prop")) {
    expect_false(any(cols %in% sheet(m, "natural+converted")), info = m)
  }
  sh <- suppressMessages(data_extraction_sheet(measure = "d", extension = "data.frame", verbose = FALSE))
  expect_match(as.character(sh$cohen_d_change_type[1]), "- character$")
  expect_match(as.character(sh$paired_d_exp[1]), "which goes in cohen_d at the end of the study and in cohen_d_change for their changes", fixed = TRUE)
  chk <- .check_data(data.frame(study_id = "a", cohen_d_change = 0.4, cohen_d_change_type = "raw_score",
                                reverse_cohen_d_change = "TRUE"))
  expect_true(is.character(chk$cohen_d_change_type) && is.numeric(chk$cohen_d_change) &&
                is.logical(chk$reverse_cohen_d_change))
  tab <- suppressMessages(see_input_data(measure = "all", extension = "data.frame"))
  rows <- tab[match(.change_d_routes(), tab$hierarch_name), ]
  expect_identical(as.character(rows$list_input_data),
                   rep("Two groups: Cohen's d or Hedges' g of the changes. https://metaconvert.org/input.html", 2))
  expect_identical(as.character(rows$corresponding_R_function), paste0("es_from_", .change_d_routes(), "()"))
  # the three pages that sent a d of the changes elsewhere now name the column (sources of the package)
  src <- function(f) {
    p <- file.path(getNamespaceInfo(asNamespace("metaConvert"), "path"), "R", f)
    skip_if_not(file.exists(p), "sources of the package not available")
    paste(readLines(p, warn = FALSE), collapse = "\n")
  }
  pd <- src("es_from_PAIRED_D.R")
  expect_identical(lengths(regmatches(pd, gregexpr("Enter it in `cohen_d_change`, with `cohen_d_change_type`", pd, fixed = TRUE))), 2L)
  expect_identical(lengths(regmatches(pd, gregexpr("Enter it in `hedges_g_change`, with `cohen_d_change_type`", pd, fixed = TRUE))), 2L)
  expect_false(grepl("Enter it in `cohen_d` (see", pd, fixed = TRUE))
  expect_true(grepl("goes in the column `cohen_d_change` of [convert_df()]", src("es_from_stand_SMD.R"), fixed = TRUE))
})
