# Permanent sweep of the Q6 rule (maintainer's answer C of 2026-11-07, with QA and QB of the
# audit of 2026-11-07b): a d, g, r or z entered by the user with neither a usable standard
# error nor a usable interval gives, through convert_df() + summary(), exactly what the native
# column gives with the same inputs (cohen_d / hedges_g / pearson_r / fisher_z; cohen_d_adj
# for an adjusted d or g, a g read as g / J(N - 2 - q); an adjusted r or z with covariates is
# a partial correlation: under d, g and or the linreg_t column with n_covariates = q, under r
# the value entered with the SE (1 - r^2)/sqrt(N - q - 2) and the interval of its Fisher z,
# under z the value entered with the SE 1/sqrt(N - 3 - q), maintainer's answer QJ1 of
# 2026-11-16). The input note says so on exactly the rows given an SE, and the record of the
# route (attr(, "user_no_se")) says what each row became. Read from the package: every measure
# convert_df() accepts, every label the user routes read as d, g, r or z, every value of the
# options the conversions take, each under the measures it changes (audit 2026-11-15, jA-09:
# the values were spread over the measures by position, so lipsey_cooper ran under d, cooper
# under r and mathur without its inputs, and none of them was compared); the grid of sizes and
# of missing SEs is reduced to keep the file under a minute.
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
    # (the inputs of cor_to_smd = "mathur" on every row, read only under that option)
    base <- list(pair = k, type = type, label = label, size = size, sev = sev, scope = scope,
                 cov = cov, n_exp = sz[1], n_nexp = sz[2], n_sample = sz[3],
                 cov_outcome_r = if (cov) 0.5 else NA_real_, n_cov_ancova = if (cov) 2 else NA_real_,
                 unit_increase_iv = 1, sd_iv = 2)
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
      # a partial correlation (QB, QJ1), q = 2: under d, g and or the linreg_t column (crude),
      # under r the value with the SE (1 - r^2)/sqrt(N - q - 2) and the back-transformed
      # interval of 1/sqrt(N - 3 - q), under z the value with the SE 1/sqrt(N - 3 - q)
      ok <- !is.na(N) && N - 5 > 0
      r <- if (type == "z") tanh(v) else v
      zse <- if (ok) 1 / sqrt(N - 5) else NA_real_
      if (measure == "r") {
        nt$user_es_adj <- r
        nt$user_es_original_measure_adj <- "r"
        nt$user_se_adj <- if (ok) (1 - r^2) / sqrt(N - 4) else NA_real_
        nt$user_ci_lo_adj <- tanh(atanh(r) - qnorm(.975) * zse)
        nt$user_ci_up_adj <- tanh(atanh(r) + qnorm(.975) * zse)
      } else if (!measure %in% c("d", "g", "or")) {
        nt$user_es_adj <- if (type == "z") v else atanh(r)
        nt$user_es_original_measure_adj <- "z"
        nt$user_se_adj <- zse
      }
      # (under d, g and or the expected values are those of es_from_linreg_t(), see .s_partial())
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
# The d, g and OR of a partial correlation (QJ1), as the native route of partial correlations
# gives them, es_from_linreg_t() with n_covariates = 2 (it sits in the hierarchy of rp / zp only,
# so it is called here): r with the SE (1 - r^2)/sqrt(N - q - 2), Mathur's d on 1/(N - 3 - q)
.s_partial <- function(u, measure, opts) {
  r <- if (u$type == "z") tanh(.s_vals[["z"]]) else .s_vals[["r"]]
  N <- sum(c(u$n_exp, u$n_nexp))
  if (is.na(N)) N <- u$n_sample
  if (is.na(N) || N - 5 <= 0) return(rep(NA_real_, 4))
  x <- .sq(es_from_linreg_t(linreg_t = r * sqrt(N - 4) / sqrt(1 - r^2), n_sample = u$n_sample,
                            n_exp = u$n_exp, n_nexp = u$n_nexp, n_covariates = 2,
                            cor_to_smd = if (is.null(opts$cor_to_smd)) "viechtbauer" else opts$cor_to_smd,
                            unit_type = if (is.null(opts$unit_type)) "raw_scale" else opts$unit_type,
                            unit_increase_iv = 1, sd_iv = 2))
  col <- if (measure == "or") "logor" else measure
  v <- as.numeric(x[1, paste0(col, c("", "_se", "_ci_lo", "_ci_up"))])
  if (measure == "or") v[-2] <- exp(v[-2])
  v
}
.s_same <- function(a, b) all((is.na(a) & is.na(b)) |
                                (!is.na(a) & !is.na(b) & abs(a - b) <= 1e-9 * pmax(1, abs(b))))

# value mismatches, note mismatches and record mismatches of one run. `sets`: settings of the
# formula options, each given to a copy of the rows as per-row columns (the columns convert_df()
# reads row by row), so that one run reads every setting
.s_run <- function(measure, ci = TRUE, layout = "wide", opts = list(), full = TRUE, sets = NULL) {
  df <- if (is.null(sets)) .s_build(measure, full) else {
    parts <- lapply(seq_along(sets), function(j) {
      b <- .s_build(measure, full)
      b$pair <- b$pair + 10000 * j
      for (nm in names(sets[[j]])) b[[nm]] <- sets[[j]][[nm]]
      b$set_txt <- paste(names(sets[[j]]), unlist(sets[[j]]), collapse = " ")
      b$study_id <- paste0(b$role, "_", b$pair)
      b
    })
    nm <- unique(unlist(lapply(parts, names)))
    do.call(rbind, lapply(parts, function(b) { b[setdiff(nm, names(b))] <- NA; b[nm] }))
  }
  cargs <- c(list(x = df, measure = measure, verbose = FALSE, correct_inputs = ci), opts)
  if (layout == "nosplit") cargs$split_adjusted <- FALSE
  if (layout == "long") cargs$format_adjusted <- "long"
  res <- .sq(do.call(convert_df, cargs))
  # (the values only: the notes are read in attr(, "input_validation"), so no flags nor guidance)
  s <- .sq(summary(res, flags = FALSE, guidance = FALSE))
  iv <- attr(res, "input_validation")
  rec <- attr(res, "user_no_se")
  adj_read <- any(vapply(unclass(res), function(fr) "user_input_adj" %in% fr$info_used, logical(1)))
  bad <- if (is.null(rec)) sprintf("RECORD %s: attr(, 'user_no_se') missing", measure) else character(0)
  for (p in unique(df$pair)) {
    u <- df[df$pair == p & df$role == "user", ]
    vu <- .s_get(s, layout, u$study_id, u$scope)
    # an adjusted r or z without covariates is read as the crude pearson_r / fisher_z column,
    # one with covariates under d, g and or as the crude linreg_t column
    n_scope <- if (u$scope == "adj" && u$type %in% c("r", "z") && !u$cov) "crude" else u$scope
    # (the formula options of the row: its columns, else the run's arguments)
    o_row <- opts
    for (nm in intersect(c("cor_to_smd", "unit_type"), names(u))) {
      if (!is.na(u[[nm]])) o_row[[nm]] <- u[[nm]]
    }
    vn <- if (u$scope == "adj" && u$type %in% c("r", "z") && u$cov && measure %in% c("d", "g", "or")) {
      .s_partial(u, measure, o_row)
    } else .s_get(s, layout, paste0("native_", p), n_scope)
    exp_na <- measure %in% c("dw", "gw", "mdw")
    tag <- sprintf("%s ci=%s %s | %s '%s' %s %s %s cov=%s%s", measure, ci, layout, u$type, u$label,
                   u$size, u$sev, u$scope, u$cov, if ("set_txt" %in% names(u)) paste(" |", u$set_txt) else "")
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

test_that("Q6 sweep, opts: every value of the options the conversions read, under each measure it changes (jA-09)", {
  # smd_to_cor changes the correlations of a d or g, cor_to_smd the d, g and OR of a
  # correlation (Mathur's with its inputs, which every row carries), smd_var the SE of a d or g
  changes <- list(smd_to_cor = c("r", "z"), cor_to_smd = c("d", "g", "or"), smd_var = c("d", "g"))
  vals <- .s_opts[names(changes)]
  # synonyms of one formula are one value (hedges_olkin, hedges-olkin, viechtbauer)
  vals$smd_var <- vals$smd_var[!duplicated(metaConvert:::.smd_var_canonical(vals$smd_var))]
  # one run per measure, each setting that changes it given to a copy of the rows as per-row
  # columns: 19 settings over 5 measures
  ms <- unique(unlist(changes))
  bad <- character(0)
  n_sets <- 0
  for (m in ms) {
    sets <- list()
    for (opt in names(changes)) if (m %in% changes[[opt]]) for (v in vals[[opt]]) {
      sets[[length(sets) + 1]] <- stats::setNames(list(v), opt)
    }
    if (m %in% changes$cor_to_smd) sets[[length(sets) + 1]] <- list(cor_to_smd = "mathur", unit_type = "sd")
    n_sets <- n_sets + length(sets)
    bad <- c(bad, .s_run(m, full = FALSE, sets = sets))
  }
  expect_true(n_sets >= 18)
  expect_identical(head(bad, 20), character(0))
})

test_that("adjusted md sweep: an md entered in user_es_adj gets what ancova_md + ancova_md_se give (hB-10)", {
  # The same rule for a value WITH its standard error (broad audit of 59f8bb0, hB-10): an adjusted
  # mean difference and its SE, typed 'md' (or any label the user routes read as md), give under
  # each standardized measure an md gives (.user_type_gives, md and mdw aside: the md entered is
  # kept as such) what the native columns ancova_md + ancova_md_se give with the same inputs, the
  # SD of the outcome being the residual SD over sqrt(1 - R^2) (Borenstein 2009, eq. 12.24).
  # Covariate-outcome correlations missing, usable and impossible, covariate counts blank, usual
  # and without residual df, group sizes both, one, small; every option value that changes them.
  ms <- setdiff(metaConvert:::.user_type_gives$md, c("md", "mdw"))
  ms <- sub("^logor$", "or", ms)
  expect_true(all(c("d", "g", "r", "z", "or") %in% ms))
  labs <- names(.s_map)[.s_map == "md"]
  grid <- expand.grid(cov = c(NA, 0.5, 1.2), q = c(NA, 2, 98), size = c("arms", "arm_n", "small"),
                      stringsAsFactors = FALSE)
  rows <- list()
  for (k in seq_len(nrow(grid))) {
    sz <- .s_sizes[[grid$size[k]]]
    for (L in if (k == 1) labs else "md") {
      base <- list(pair = length(rows) / 2 + 1, n_exp = sz[1], n_nexp = sz[2], n_sample = sz[3],
                   cov_outcome_r = grid$cov[k], n_cov_ancova = grid$q[k], label = L)
      u <- base; u$role <- "user"; u$user_es_adj <- 2; u$user_se_adj <- 0.8; u$user_es_original_measure_adj <- L
      nt <- base; nt$role <- "native"; nt$ancova_md <- 2; nt$ancova_md_se <- 0.8
      rows[[length(rows) + 1]] <- u; rows[[length(rows) + 1]] <- nt
    }
  }
  nm <- unique(unlist(lapply(rows, names)))
  df <- do.call(rbind, lapply(rows, function(r) { r[setdiff(nm, names(r))] <- NA; as.data.frame(r[nm], stringsAsFactors = FALSE) }))
  df$study_id <- paste0(df$role, "_", df$pair)
  sets <- list(list(), list(smd_var = "hedges_olkin"), list(smd_to_cor = "lipsey_cooper"))
  bad <- character(0)
  n_cmp <- 0
  for (m in ms) for (st in sets) {
    s <- .sq(summary(.sq(do.call(convert_df, c(list(df, measure = m, verbose = FALSE), st))),
                     flags = FALSE, guidance = FALSE))
    for (p in unique(df$pair)) {
      vu <- .s_get(s, "wide", paste0("user_", p), "adj")
      vn <- .s_get(s, "wide", paste0("native_", p), "adj")
      n_cmp <- n_cmp + 1
      if (!.s_same(vu, vn)) {
        u <- df[df$study_id == paste0("user_", p), ]
        bad <- c(bad, sprintf("%s %s | '%s' cov=%s q=%s n=%s/%s/%s: user %s, native %s", m,
                              paste(names(st), unlist(st)), u$label, u$cov_outcome_r, u$n_cov_ancova,
                              u$n_exp, u$n_nexp, u$n_sample, paste(signif(vu, 4), collapse = " "),
                              paste(signif(vn, 4), collapse = " ")))
      }
    }
  }
  expect_true(n_cmp >= 400)
  expect_identical(head(bad, 20), character(0))
})
