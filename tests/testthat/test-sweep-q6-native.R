# Permanent sweep of the Q6 rule (maintainer's answer C of 2026-11-07, with QA and QB of the
# audit of 2026-11-07b): a d, g, r or z entered by the user with neither a usable standard
# error nor a usable interval gives, through convert_df() + summary(), exactly what the native
# column gives with the same inputs (cohen_d / hedges_g / pearson_r / fisher_z; cohen_d_adj
# for an adjusted d or g, a g read as g / J(N - 2 - q); an adjusted r or z with covariates is
# a partial correlation, read as the same value entered with the SE 1/sqrt(N - 3 - q) of its
# Fisher z). The input note says so on exactly the rows given an SE, and the record of the
# route (attr(, "user_no_se")) says what each row became. Read from the package: every measure
# convert_df() accepts, every label the user routes read as d, g, r or z, every value of the
# options the conversions take; the grid of sizes and of missing SEs is reduced to keep the
# file under a minute.
skip_on_cran()

.sq <- function(e) suppressWarnings(suppressMessages(e))
.sJ <- function(df) ifelse(df > 1, exp(lgamma(df / 2) - lgamma((df - 1) / 2)) / sqrt(df / 2), NA_real_)

# read from the code: the measures, the labels of each type, the option values
.s_measures <- unique(c(metaConvert:::.known_es_types(), metaConvert:::.user_other_measures()))
.s_map <- metaConvert:::.user_type_map
.s_labels <- lapply(c(d = "d", g = "g", r = "r", z = "z"), function(t) names(.s_map)[.s_map == t])
.s_opts <- metaConvert:::.method_option_values()
.s_vals <- c(d = 0.45, g = 0.45, r = 0.3, z = 0.31)
.s_native <- c(d = "cohen_d", g = "hedges_g", r = "pearson_r", z = "fisher_z")
.s_sizes <- list(arms = c(40, 60, NA), arm_n = c(40, NA, 100), nexp_n = c(NA, 60, 100),
                 n_only = c(NA, NA, 100), none = c(NA, NA, NA), small = c(2, 2, NA))

# One pair of rows per case: the user value and the native column with the same inputs.
.s_build <- function(measure, full = TRUE) {
  rows <- list()
  add <- function(type, label, size, sev, scope, cov = TRUE) {
    k <- length(rows) / 2 + 1
    sz <- .s_sizes[[size]]; v <- .s_vals[[type]]
    base <- list(pair = k, type = type, label = label, size = size, sev = sev, scope = scope,
                 cov = cov, n_exp = sz[1], n_nexp = sz[2], n_sample = sz[3],
                 cov_outcome_r = if (cov) 0.5 else NA_real_, n_cov_ancova = if (cov) 2 else NA_real_)
    sfx <- if (scope == "crude") "crude" else "adj"
    u <- base; u$role <- "user"
    u[[paste0("user_es_", sfx)]] <- v
    u[[paste0("user_es_original_measure_", sfx)]] <- label
    if (sev == "se0") u[[paste0("user_se_", sfx)]] <- 0
    if (sev == "ci0") { u[[paste0("user_ci_lo_", sfx)]] <- v; u[[paste0("user_ci_up_", sfx)]] <- v }
    if (sev == "ci1") u[[paste0("user_ci_lo_", sfx)]] <- v - 0.2
    nt <- base; nt$role <- "native"
    N <- sum(sz[1:2]); if (is.na(N)) N <- sz[3]
    if (scope == "crude") {
      nt[[.s_native[[type]]]] <- v
    } else if (type %in% c("d", "g")) {
      dval <- if (type == "g") v / .sJ(N - 2 - if (cov) 2 else 0) else v
      nt$cohen_d_adj <- if (is.na(dval)) v else dval
    } else if (!cov) {
      nt[[.s_native[[type]]]] <- v
    } else {
      # a partial correlation (QB): the same value with the SE of its Fisher z, 1/sqrt(N - 3 - q)
      zse <- if (!is.na(N) && N - 5 > 0) 1 / sqrt(N - 5) else NA_real_
      nt$user_es_adj <- v
      nt$user_es_original_measure_adj <- type
      nt$user_se_adj <- if (type == "z") zse else zse * (1 - v^2)
    }
    rows[[length(rows) + 1]] <<- u
    rows[[length(rows) + 1]] <<- nt
  }
  for (type in names(.s_vals)) {
    if (measure == type) add(type, "", "arms", "none", "crude")
    if (!full) {
      add(type, type, "arms", "none", "crude"); add(type, type, "n_only", "none", "adj")
      next
    }
    for (L in .s_labels[[type]]) add(type, L, "arms", "none", "crude")
    for (sc in c("crude", "adj")) {
      for (sz in names(.s_sizes)) add(type, type, sz, "none", sc)
      for (sv in c("se0", "ci0", "ci1")) for (sz in c("arms", "n_only")) add(type, type, sz, sv, sc)
      if (measure == type) add(type, "", "n_only", "none", sc)
    }
    for (sz in c("arms", "n_only", "small")) add(type, type, sz, "none", "adj", cov = FALSE)
  }
  nm <- unique(unlist(lapply(rows, names)))
  df <- do.call(rbind, lapply(rows, function(r) {
    r[setdiff(nm, names(r))] <- NA
    as.data.frame(r[nm], stringsAsFactors = FALSE)
  }))
  df$study_id <- paste0(df$role, "_", df$pair)
  df
}

.s_get <- function(s, layout, sid, scope) {
  i <- which(s$study_id == sid)
  if (layout == "long") i <- i[s$adjusted_input[i] == (scope == "adj")]
  if (!length(i)) return(rep(NA_real_, 4))
  sf <- if (layout == "wide") (if (scope == "adj") "_adjusted" else "_crude") else ""
  as.numeric(c(s[[paste0("es", sf)]][i[1]], s[[paste0("se", sf)]][i[1]],
               s[[paste0("es_ci_lo", sf)]][i[1]], s[[paste0("es_ci_up", sf)]][i[1]]))
}
.s_same <- function(a, b) all((is.na(a) & is.na(b)) |
                                (!is.na(a) & !is.na(b) & abs(a - b) <= 1e-9 * pmax(1, abs(b))))

# value mismatches, note mismatches and record mismatches of one run
.s_run <- function(measure, ci = TRUE, layout = "wide", opts = list(), full = TRUE) {
  df <- .s_build(measure, full)
  cargs <- c(list(x = df, measure = measure, verbose = FALSE, correct_inputs = ci), opts)
  if (layout == "nosplit") cargs$split_adjusted <- FALSE
  if (layout == "long") cargs$format_adjusted <- "long"
  res <- .sq(do.call(convert_df, cargs))
  s <- .sq(summary(res, flag_options = list(enable_cross_row = FALSE)))
  iv <- attr(res, "input_validation")
  rec <- attr(res, "user_no_se")
  adj_read <- any(vapply(unclass(res), function(fr) "user_input_adj" %in% fr$info_used, logical(1)))
  bad <- if (is.null(rec)) sprintf("RECORD %s: attr(, 'user_no_se') missing", measure) else character(0)
  for (p in unique(df$pair)) {
    u <- df[df$pair == p & df$role == "user", ]
    vu <- .s_get(s, layout, u$study_id, u$scope)
    # an adjusted r or z without covariates is read as the crude pearson_r / fisher_z column
    n_scope <- if (u$scope == "adj" && u$type %in% c("r", "z") && !u$cov) "crude" else u$scope
    vn <- .s_get(s, layout, paste0("native_", p), n_scope)
    exp_na <- measure %in% c("dw", "gw", "mdw")
    tag <- sprintf("%s ci=%s %s | %s '%s' %s %s %s cov=%s", measure, ci, layout, u$type, u$label,
                   u$size, u$sev, u$scope, u$cov)
    if (!(if (exp_na) all(is.na(vu)) else .s_same(vu, vn))) bad <- c(bad, paste("VALUE", tag))
    ui <- which(df$study_id == u$study_id)
    sfx <- if (u$scope == "adj") "adj" else "crude"
    note <- grepl("has neither a usable standard error nor a usable confidence interval: SE computed",
                  iv[ui], fixed = TRUE) && grepl(paste0("'user_es_", sfx, "'"), iv[ui], fixed = TRUE)
    got <- !is.na(vu[2])
    if (note != got) bad <- c(bad, paste("NOTE", tag))
    r_i <- if (is.null(rec)) NULL else rec[rec$row == ui & rec$scope == (if (u$scope == "adj") "adjusted" else "crude"), ]
    # the adjusted scope is recorded where the measure reads the adjusted user route
    read <- u$scope == "crude" || adj_read
    if (!is.null(rec) && read && (nrow(r_i) != 1 || !identical(r_i$estimate, got))) {
      bad <- c(bad, paste("RECORD", tag))
    }
  }
  bad
}

test_that("Q6 sweep, base: every between-group and within-group measure, both input modes, three layouts", {
  ms <- c("d", "g", "r", "z", "or", "dw", "gw", "mdw")
  lay <- c("wide", "nosplit", "long")
  bad <- character(0)
  for (k in seq_along(ms)) {
    bad <- c(bad, .s_run(ms[k], ci = k %% 2 == 1, layout = lay[(k - 1) %% 3 + 1]))
  }
  expect_identical(head(bad, 20), character(0))
})

test_that("Q6 sweep, other: every other measure convert_df() accepts gives the user value what the native column gives", {
  other <- setdiff(.s_measures, c("d", "g", "r", "z", "or", "logor", "dw", "gw", "mdw"))
  expect_true(length(other) >= 15)
  bad <- character(0)
  for (m in other) bad <- c(bad, .s_run(m, full = FALSE))
  expect_identical(head(bad, 20), character(0))
})

test_that("Q6 sweep, opts: every value of the options the conversions read", {
  sets <- c(lapply(.s_opts$smd_var, function(v) list(smd_var = v)),
            lapply(.s_opts$smd_to_cor, function(v) list(smd_to_cor = v)),
            lapply(.s_opts$cor_to_smd, function(v) list(cor_to_smd = v)),
            list(list(cor_to_smd = "mathur", unit_type = "sd")))
  ms <- c("d", "g", "r", "z", "or")
  bad <- character(0)
  for (k in seq_along(sets)) bad <- c(bad, .s_run(ms[(k - 1) %% length(ms) + 1], opts = sets[[k]], full = FALSE))
  expect_identical(head(bad, 20), character(0))
})
