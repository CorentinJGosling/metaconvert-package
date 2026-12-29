# An adjusted difference, or two adjusted means, with the unadjusted SDs of the outcome: each
# statistic a report prints has its own entry, in a function and in convert_df() (2026-12-29)

.cs_q <- function(expr) suppressWarnings(suppressMessages(expr))
.cs_run <- function(d, m, ..., flags = FALSE, guidance = FALSE) {
  out <- NULL
  utils::capture.output(out <- .cs_q(summary(convert_df(d, measure = m, verbose = FALSE, ...),
                                             flags = flags, guidance = guidance)))
  out
}
.cs_num <- function(e) e[vapply(e, is.numeric, logical(1))]

test_that("an adjusted difference with the unadjusted pooled SD gives d, g and md", {
  e <- es_from_ancova_md_sd_pooled_crude(ancova_md = 3, mean_sd_pooled = 10, cov_outcome_r = 0.6,
                                         n_cov_ancova = 1, n_exp = 20, n_nexp = 20)
  expect_equal(c(e$d, e$d_se, e$md, e$md_se), c(0.3, 0.2552, 3, 2.5298), tolerance = 1e-4)
  expect_identical(e$info_used, "ancova_md_sd_pooled")
  # the two adjusted means of the same difference, and the difference with the SD of the model (8)
  m <- es_from_ancova_means_sd_pooled_crude(ancova_mean_exp = 25, ancova_mean_nexp = 22, mean_sd_pooled = 10,
                                            cov_outcome_r = 0.6, n_cov_ancova = 1, n_exp = 20, n_nexp = 20)
  s <- es_from_ancova_md_sd(ancova_md = 3, ancova_md_sd = 8, cov_outcome_r = 0.6, n_cov_ancova = 1,
                            n_exp = 20, n_nexp = 20)
  expect_equal(.cs_num(e), .cs_num(m))
  expect_equal(.cs_num(e), .cs_num(s), tolerance = 1e-12)
})

test_that("the function reads its arguments as the other ANCOVA functions do", {
  f <- function(...) es_from_ancova_md_sd_pooled_crude(...)
  a <- f(ancova_md = 3, mean_sd_pooled = 10, cov_outcome_r = 0.6, n_cov_ancova = 1, n_exp = 20, n_nexp = 20)
  r <- f(ancova_md = 3, mean_sd_pooled = 10, cov_outcome_r = 0.6, n_cov_ancova = 1, n_exp = 20, n_nexp = 20,
         reverse_ancova_md = TRUE)
  expect_equal(c(r$d, r$g, r$md, r$md_ci_lo, r$d_se), c(-a$d, -a$g, -a$md, -a$md_ci_up, a$d_se))
  # one value recycled beside several, and each row as if alone
  two <- f(ancova_md = c(3, -2), mean_sd_pooled = 10, cov_outcome_r = 0.6, n_cov_ancova = 1,
           n_exp = c(20, 35), n_nexp = 20)
  expect_equal(two$d, c(0.3, -0.2))
  expect_equal(two[2, "md_se"], f(-2, 10, 0.6, 1, 35, 20)$md_se)
  # without the correlation, d and md have no standard error
  no_r <- f(ancova_md = 3, mean_sd_pooled = 10, n_exp = 20, n_nexp = 20)
  expect_equal(c(no_r$d, no_r$md), c(0.3, 3))
  expect_true(is.na(no_r$d_se) && is.na(no_r$md_se))
  # an impossible SD, a model without residual degrees of freedom, an input given as text
  expect_true(all(is.na(unlist(f(3, c(0, -10), 0.6, 1, 20, 20)[, c("d", "md_se")]))))
  expect_true(all(is.na(unlist(f(3, 10, 0.6, 38, 20, 20)[, c("d", "md")]))))
  expect_error(f("3", 10, 0.6, 1, 20, 20), "ancova_md")
  expect_identical(nrow(f(numeric(0), numeric(0), numeric(0), numeric(0), numeric(0), numeric(0))), 0L)
})

test_that("convert_df() computes an adjusted difference with the unadjusted pooled SD under each measure", {
  d <- data.frame(study_id = "study 1", n_exp = 20, n_nexp = 20, ancova_md = 3, mean_sd_pooled = 10,
                  cov_outcome_r = 0.6, n_cov_ancova = 1)
  e <- es_from_ancova_md_sd_pooled_crude(3, 10, 0.6, 1, 20, 20)
  col <- c(d = "d", g = "g", md = "md", or = "logor", r = "r", z = "z")
  for (m in names(col)) for (sa in c("crude", "paired", "adjusted")) {
    s <- .cs_run(d, m, selection_auto = sa)
    info <- paste(m, sa)
    expect_identical(as.character(s$info_used_adjusted), "ancova_md_sd_pooled", info = info)
    ref <- e[[col[[m]]]]
    expect_equal(s$es_adjusted, if (m == "or") exp(ref) else ref, tolerance = 1e-3, info = info)
    expect_true(is.finite(s$es_ci_lo_adjusted), info = info)
    expect_true(is.na(s$es_crude), info = info)
  }
  # the direction is that of the other adjusted differences
  expect_equal(.cs_run(cbind(d, reverse_ancova_md = TRUE), "md")$es_adjusted, -3)
  # nothing under the measures the statistics do not give
  for (m in c("rr", "rd", "nnt", "irr", "logvr")) expect_true(is.na(.cs_run(d, m)$es_adjusted), info = m)
})

# The rows that already had an estimate: every other adjusted statistic, a crude one, a rank test
.cs_rows <- list(
  md_se = list(ancova_md_se = 2.4), md_ci = list(ancova_md_ci_lo = -1.9, ancova_md_ci_up = 7.9),
  md_pval = list(ancova_md_pval = 0.21), md_sd = list(ancova_md_sd = 7),
  t = list(ancova_t = 1.4), t_pval = list(ancova_t_pval = 0.17), f = list(ancova_f = 1.9), f_pval = list(ancova_f_pval = 0.18),
  etasq = list(etasq_adj = 0.05), d_adj = list(cohen_d_adj = 0.41),
  means_se = list(ancova_mean_exp = 14, ancova_mean_nexp = 10.6, ancova_mean_se_exp = 1.6, ancova_mean_se_nexp = 1.7),
  means_sd = list(ancova_mean_exp = 14, ancova_mean_nexp = 10.6, ancova_mean_sd_exp = 7.5, ancova_mean_sd_nexp = 7.1),
  means_sd_adj = list(ancova_mean_exp = 14, ancova_mean_nexp = 10.6, ancova_mean_sd_pooled = 7.2),
  means_plot = list(plot_ancova_mean_exp = 14, plot_ancova_mean_nexp = 10.6, plot_ancova_mean_sd_lo_exp = 7,
                    plot_ancova_mean_sd_lo_nexp = 3),
  user = list(user_es_adj = 0.44, user_se_adj = 0.3, user_es_original_measure_adj = "g"),
  t_crude = list(student_t = 1.1), rank = list(mann_whitney_z = 1.3))

# the rows as one table, `extra` in each
.cs_table <- function(rows, extra = list()) {
  base <- data.frame(n_exp = 20, n_nexp = 20, cov_outcome_r = 0.6, n_cov_ancova = 1)
  one <- lapply(rows, function(r) cbind(base, as.data.frame(utils::modifyList(r, extra))))
  cols <- unique(unlist(lapply(one, names)))
  one <- lapply(one, function(r) { r[setdiff(cols, names(r))] <- NA; r[cols] })
  cbind(study_id = paste("study", seq_along(one)), do.call(rbind, one))
}

.cs_unchanged <- function(old, new, measures) {
  sel <- list(list(), list(selection_auto = "adjusted"), list(selection_auto = "paired"),
              list(es_selected = "minimum"), list(es_selected = "maximum"),
              list(es_selected = "hierarchy", hierarchy = "means_sd > cohen_d"))
  for (m in measures) for (s in sel) for (sp in c(TRUE, FALSE)) {
    # (without a split, "paired" and a hierarchy of crude inputs change nothing more, and the order of
    # the other measures is the same whatever selection_auto)
    if (length(s) && s[[1]] %in% c("paired", "hierarchy") && (!sp || m != "g")) next
    if (length(s) && s[[1]] %in% c("adjusted") && !m %in% c("g", "md")) next
    a <- do.call(.cs_run, c(list(old, m, split_adjusted = sp), s))
    b <- do.call(.cs_run, c(list(new, m, split_adjusted = sp), s))
    k <- grep("^(info_used|es|se|es_ci_lo|es_ci_up)(_crude|_adjusted)?$", names(a), value = TRUE)
    info <- paste(m, paste(unlist(s), collapse = " "), sp)
    for (z in k) {
      had <- !is.na(a[[z]])
      expect_equal(b[[z]][had], a[[z]][had], info = paste(info, z))
    }
    e <- as.matrix(a[grep("^es(_crude|_adjusted)?$", names(a))])
    expect_true(all(rowSums(!is.na(e)) > 0), info = info)
  }
}

test_that("no estimate already computed changes, whatever the selection", {
  # an adjusted difference in every row, which gives the md of the rows with its SE, CI, p or SD only
  rows <- lapply(.cs_rows, function(r) c(r, ancova_md = 3))
  old <- .cs_table(rows); new <- .cs_table(rows, list(mean_sd_pooled = 10))
  two_means <- startsWith(names(rows), "means_") & names(rows) != "means_plot"
  .cs_unchanged(old[!two_means, ], new[!two_means, ], c("g", "or", "r"))
  md <- startsWith(names(rows), "md_") | names(rows) == "means_plot"
  .cs_unchanged(old[md, ], new[md, ], "md")
  # two adjusted means with the pooled SD already had their entry: the difference is added to them
  old <- .cs_table(.cs_rows[two_means], list(mean_sd_pooled = 10))
  .cs_unchanged(old, cbind(old, ancova_md = 3), c("g", "md"))
})

test_that("without the correlation the row gives no effect, and the note names the input under d and md", {
  d <- data.frame(study_id = "study 1", n_exp = 20, n_nexp = 20, ancova_md = 3, mean_sd_pooled = 10, n_cov_ancova = 1)
  for (m in c("g", "md")) {
    s <- .cs_run(d, m, flags = TRUE)
    expect_true(is.na(s$es_adjusted), info = m)
    expect_match(s$flags_adjusted, "'cov_outcome_r' is missing: no adjusted effect size is computed from 'ancova_md'",
                 fixed = TRUE, info = m)
    # with it, or without the SD, nothing is said of it
    expect_false(grepl("cov_outcome_r' is missing", .cs_run(cbind(d, cov_outcome_r = 0.6), m, flags = TRUE)$flags_adjusted), info = m)
    d0 <- d; d0$mean_sd_pooled <- NULL
    expect_false(grepl("cov_outcome_r' is missing", .cs_run(d0, m, flags = TRUE)$flags_adjusted), info = m)
  }
})

test_that("the guidance, the hierarchy and the tables of inputs know the entry", {
  d <- data.frame(study_id = "study 1", n_exp = 20, n_nexp = 20, ancova_md = 3, mean_sd_pooled = 10, n_cov_ancova = 1)
  for (m in c("g", "md")) {
    g <- .cs_run(d, m, guidance = TRUE)$es_guidance_adjusted
    expect_match(g, "ANCOVA mean difference + unadjusted pooled SD [complete input]: only add 'cov_outcome_r'", fixed = TRUE, info = m)
  }
  # a pooled SD beside two crude means is not a partial ANCOVA difference
  cr <- data.frame(study_id = "study 1", n_exp = 20, n_nexp = 20, mean_exp = 12, mean_nexp = 10, mean_sd_pooled = 4)
  expect_false(grepl("ANCOVA mean difference + unadjusted", .cs_run(cr, "g", guidance = TRUE)$es_guidance_adjusted, fixed = TRUE))
  for (m in c("d", "or", "r")) {
    r <- .cs_q(convert_df(d, measure = m, verbose = FALSE))
    ord <- vapply(r, function(fr) as.character(unique(fr$info_used)[1]), "")
    others <- c(grep("ancova|adj", ord, value = TRUE), "mann_whitney_z", "user_input_adj")
    expect_true(all(match(setdiff(others, .ancova_crude_sd_routes()), ord) < min(match(.ancova_crude_sd_routes(), ord))), info = m)
  }
  t <- see_input_data(measure = "all", verbose = FALSE)
  t <- t[t$hierarch_name %in% .ancova_crude_sd_routes(), ]
  expect_identical(nrow(t), length(.ancova_crude_sd_routes()))
  expect_false(anyNA(t))
  expect_true(all(t$adjusted_input_data == "Adjusted"))
  expect_true(all(vapply(sub("()", "", t$corresponding_R_function, fixed = TRUE), exists, logical(1))))
})
