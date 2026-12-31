# Sweep: no mute row (broad audit of 59f8bb0, hX-06, interface I-2). A row that carries the
# complete input of a route and gets no estimate must be told why: a flag that cites a column
# of that route, or a guidance that is not the generic "No partial input data found" (which
# says that no route has its columns, false for such a row). The rows are drawn as in the
# audit's sweep of mute rows: one valid row per exported route (its inputs taken from the value
# table below by the route's formals), then each rule of the table of degenerate inputs that
# applies to the route's columns (a group of one or two, a sample of one or two, an ANCOVA model
# with one residual degree of freedom, an empty cell, a proportion of events that a group of
# two cannot give). A pair is read under every measure where the valid row has an estimate and
# the degenerate row has none (in the crude or the adjusted scope).
skip_on_cran()

.mr_vals <- function() {
  list(
    n_exp = 40, n_nexp = 60, n_sample = 100,
    mean_exp = 10, mean_nexp = 8, mean_sd_exp = 3, mean_sd_nexp = 3.2, mean_se_exp = .47, mean_se_nexp = .41,
    mean_ci_lo_exp = 9, mean_ci_up_exp = 11, mean_ci_lo_nexp = 7.2, mean_ci_up_nexp = 8.8, mean_sd_pooled = 3.1,
    md = 2, md_sd = 3.1, md_se = .63, md_ci_lo = .77, md_ci_up = 3.23, md_pval = .002,
    student_t = 2.5, student_t_pval = .014, anova_f = 6.25, anova_f_pval = .014, etasq = .06, etasq_adj = .07,
    student_t_change = 2.5, student_t_change_pval = .014, anova_f_change = 6.25, anova_f_change_pval = .014, etasq_change = .06, slope_md = .5, slope_md_se = .2,
    slope_md_ci_lo = .108, slope_md_ci_up = .892, slope_md_t = 2.5, slope_md_pval = .012, slope_duration = 3, ancova_mean_pre_exp = 8, ancova_mean_pre_nexp = 8,
    ancova_mean_pre_se_exp = .47, ancova_mean_pre_se_nexp = .39, ancova_mean_pre_ci_lo_exp = 7,
    ancova_mean_pre_ci_up_exp = 9, ancova_mean_pre_ci_lo_nexp = 7.2, ancova_mean_pre_ci_up_nexp = 8.8,
    # the statistics of a Mann-Whitney test of two groups of 40 and 60 (U = 1200 + 2.4 x 142.1)
    mann_whitney_z = 2.4, mann_whitney_u = 1541, mann_whitney_pval = .0164, mann_whitney_z_change = 2.4,
    mann_whitney_u_change = 1541, mann_whitney_pval_change = .0164,
    # the difference of the mean changes of the same two groups (2 - 0.5) and the d of their changes
    md_change = 1.5, md_change_se = .6, md_change_ci_lo = .31, md_change_ci_up = 2.69, md_change_pval = .014,
    cohen_d_change = .51, hedges_g_change = .5, cohen_d_change_type = "change_score",
    pt_bis_r = .25, pt_bis_r_pval = .012, cohen_d = .5, cohen_d_adj = .5, hedges_g = .5,
    cov_outcome_r = .3, n_cov_ancova = 1,
    ancova_md = 2, ancova_md_sd = 3, ancova_md_se = .6, ancova_md_ci_lo = .8, ancova_md_ci_up = 3.2,
    ancova_md_pval = .002, ancova_t = 2.5, ancova_t_pval = .014, ancova_f = 6.25, ancova_f_pval = .014,
    ancova_mean_exp = 10, ancova_mean_nexp = 8, ancova_mean_sd_exp = 3, ancova_mean_sd_nexp = 3.2,
    ancova_mean_se_exp = .47, ancova_mean_se_nexp = .41, ancova_mean_ci_lo_exp = 9, ancova_mean_ci_up_exp = 11,
    ancova_mean_ci_lo_nexp = 7.2, ancova_mean_ci_up_nexp = 8.8, ancova_mean_sd_pooled = 3.1,
    beta_std = .25, beta_unstd = 2, sd_dv = 4,
    n_cases_exp = 16, n_cases_nexp = 15, n_controls_exp = 24, n_controls_nexp = 45,
    prop_cases_exp = .4, prop_cases_nexp = .25,
    pearson_r = .3, fisher_z = .31, spearman_r = .3,
    mean_pre_exp = 8, mean_pre_nexp = 8, mean_pre_sd_exp = 3, mean_pre_sd_nexp = 3, mean_pre_se_exp = .47,
    mean_pre_se_nexp = .39, mean_pre_ci_lo_exp = 7, mean_pre_ci_up_exp = 9, mean_pre_ci_lo_nexp = 7.2,
    mean_pre_ci_up_nexp = 8.8, r_pre_post_exp = .6, r_pre_post_nexp = .6,
    mean_change_exp = 2, mean_change_nexp = .5, mean_change_sd_exp = 3, mean_change_sd_nexp = 3,
    mean_change_se_exp = .47, mean_change_se_nexp = .39, mean_change_ci_lo_exp = 1.05, mean_change_ci_up_exp = 2.95,
    mean_change_ci_lo_nexp = -.27, mean_change_ci_up_nexp = 1.27, mean_change_pval_exp = .001,
    mean_change_pval_nexp = .3, paired_t_exp = 4.2, paired_t_nexp = 1.1, paired_t_pval_exp = .0002,
    paired_t_pval_nexp = .28, paired_f_exp = 17.6, paired_f_nexp = 1.2, paired_f_pval_exp = .0002,
    paired_f_pval_nexp = .28, paired_d_exp = .67, paired_d_nexp = .15, paired_g_exp = .66, paired_g_nexp = .15,
    paired_d_type = "change_score",
    med_exp = 10, q1_exp = 8, q3_exp = 12, min_exp = 4, max_exp = 16,
    med_nexp = 8, q1_nexp = 6, q3_nexp = 10, min_nexp = 2, max_nexp = 14,
    prop = .3, sem = 3, sdc = 8, sdc_level = 95, sd_diff = 4,
    # an odds ratio, a risk ratio and the statistic of a model (fC-04 of the verification of
    # 2026-11-22: a statistic read on a risk ratio under d, g, r or z ended on the text of a cause
    # no check names, which this table, without them, never drew)
    or = 2, rr = 1.6, logreg_t = 1.577)
}

# whether a route completes a group from n_sample: its info_used on its valid row `a`, read against the
# list of interface I-J1 (.n_sample_fill_routes(), never copied here)
.mr_fills <- function(fn, a) {
  if (is.null(fn)) return(FALSE)
  r <- tryCatch(suppressWarnings(suppressMessages(do.call(get(fn, envir = asNamespace("metaConvert")), a))),
                error = function(e) NULL)
  is.data.frame(r) && "info_used" %in% names(r) &&
    as.character(r$info_used[1]) %in% metaConvert:::.n_sample_fill_routes()
}

# the rules of degenerate inputs: a rule applies to a row that has its column, and returns the
# changes it makes (NULL when it does not apply)
.mr_rules <- list(
  "group of 1 (exposed)" = function(a) if (!is.null(a$n_exp)) list(n_exp = 1),
  "group of 2 (exposed)" = function(a) if (!is.null(a$n_exp)) list(n_exp = 2),
  "group of 2 (non-exposed)" = function(a) if (!is.null(a$n_nexp)) list(n_nexp = 2),
  # a group of 2 that the route completes from n_sample (bF-05 of the verification of 2026-11-27: the
  # guidance called such a row incomplete, then, read on the sizes the route reads, complete with no cause),
  # on the routes that complete a group so (.mr_fills(), the route's own info_used against I-J1's list)
  "group of 2 from n_sample" = function(a) if (!is.null(a$n_exp) && !is.null(a$n_nexp) && !is.null(a$n_sample) &&
                                               .mr_fills(attr(a, "fn"), a))
    list(n_exp = NA_real_, n_sample = a$n_nexp + 2),
  "sample of 1" = function(a) if (!is.null(a$n_sample)) list(n_sample = 1),
  "sample of 2" = function(a) if (!is.null(a$n_sample)) list(n_sample = 2),
  "one residual df" = function(a) if (!is.null(a$n_cov_ancova) && !is.null(a$n_exp) && !is.null(a$n_nexp))
    list(n_cov_ancova = a$n_exp + a$n_nexp - 3),
  "empty cell" = function(a) if (!is.null(a$n_cases_exp)) list(n_cases_exp = 0),
  "proportion of a group of 2" = function(a) if (!is.null(a$prop_cases_nexp) && !is.null(a$n_nexp))
    list(n_nexp = 2, prop_cases_nexp = 0.25),
  # the statistic of a model beside a risk ratio and no odds ratio: the route reads the risk ratio
  "statistic read on a risk ratio" = function(a) if (!is.null(a$logreg_t) && !is.null(a$rr) && !is.null(a$or))
    list(or = NA_real_)
)

# The rows that may rest on the guidance of a cause no check names (measure | route | rule |
# scope). Filled from the sweep on the tree of 2026-11-22 (gH-02) with thirteen rows under
# measure = "z", a statistic read on t with one degree of freedom (an interval or a p-value of a
# group of two) whose d has a biserial correlation above 1, which has no Fisher's z, and which only
# the notice of convert_df() on the biserial correlation named. Since lot 3 of 2.0.2 (Q-R2-1, the
# maintainer's answer of 2026-12-02) the record of the routes names them (cause cor_out_of_range)
# and the row carries its note: no row is declared.
.mr_declared <- character(0)

# the columns a message cites: its quoted names, and the size a message on a group of one
# names without quotes
.mr_cites <- function(msg) {
  z <- gsub("(entered|read|typed) as '[^']*'", "", msg)
  cols <- gsub("'", "", unlist(regmatches(z, gregexpr("'[A-Za-z0-9_.]+'", z))), fixed = TRUE)
  lead <- regmatches(msg, regexec("^\\[[A-Z]+\\] (n_exp|n_nexp|n_sample) = ", msg))[[1]]
  c(cols, if (length(lead) == 2L) lead[2])
}

test_that("sweep: a row with the complete input of a route and no estimate is told why", {
  V <- .mr_vals()
  ns <- asNamespace("metaConvert")
  routes <- sort(grep("^es_from_", getNamespaceExports(ns), value = TRUE))
  routes <- setdiff(routes, c("es_from_user_crude", "es_from_user_adj", "es_from_sd_reliability"))
  rows <- list()
  for (fn in routes) {
    fm <- names(formals(get(fn, envir = ns)))
    a <- V[intersect(names(V), fm)]
    if (!length(a)) next
    rows[[fn]] <- a
  }
  cols <- unique(unlist(lapply(rows, names)))
  mk <- function(lst, id) {
    lst[setdiff(cols, names(lst))] <- NA
    d <- as.data.frame(lst[cols], stringsAsFactors = FALSE)
    d$study_id <- id
    d
  }
  measures <- c("d", "g", "md", "r", "z", "or", "rr", "rd", "nnt", "dw", "gw", "mdw", "prop", "sem")
  q <- function(e) suppressWarnings(suppressMessages(e))
  # pass 1: the measures under which each valid row has an estimate
  valid <- do.call(rbind, Map(mk, rows, names(rows)))
  has_es <- function(s, i) {
    e <- c(s$es_crude[i], s$es_adjusted[i])
    !is.na(e)
  }
  ok_under <- list()
  for (m in measures) {
    s <- q(summary(q(convert_df(valid, measure = m, verbose = FALSE)), flags = FALSE, guidance = FALSE))
    ok_under[[m]] <- lapply(seq_len(nrow(valid)), function(i) has_es(s, i))
  }
  # pass 2: the degenerate rows, under each measure where their valid row has an estimate
  degen <- list()
  for (fn in names(rows)) for (rl in names(.mr_rules)) {
    ch <- .mr_rules[[rl]](structure(rows[[fn]], fn = fn))
    if (is.null(ch)) next
    b <- rows[[fn]]; b[names(ch)] <- ch
    degen[[length(degen) + 1]] <- list(fn = fn, rule = rl, row = b, idx = match(fn, names(rows)))
  }
  defects <- character(0); n_read <- 0L; seen_declared <- character(0)
  # The guidance replays advices and probes the routes on these rows: it changes no state of the
  # session (eB-01 of the verification of 2026-11-23: a replay marked the key of a note shown once
  # per session, which the next convert_df() then did not show). The notes are cleared before
  # each measure, so that a key marked under it is seen, and the session's state is put back
  # after the sweep.
  envs <- lapply(c(".mcv_notices", ".icc_notices", ".or_rr_fit_env", ".linreg_stat_env"), get, envir = ns)
  saved <- lapply(envs, function(e) as.list(e, all.names = TRUE))
  on.exit(for (k in seq_along(envs)) {
    rm(list = ls(envs[[k]], all.names = TRUE), envir = envs[[k]])
    for (nm in names(saved[[k]])) assign(nm, saved[[k]][[nm]], envir = envs[[k]])
  }, add = TRUE)
  state <- function() lapply(envs, function(e) { l <- as.list(e, all.names = TRUE); if (length(l)) l[order(names(l))] else l })
  state_moved <- character(0)
  for (m in measures) {
    take <- which(vapply(degen, function(g) any(ok_under[[m]][[g$idx]]), logical(1)))
    if (!length(take)) next
    df <- do.call(rbind, lapply(take, function(k) mk(degen[[k]]$row, paste0("x", k))))
    rm(list = ls(envs[[1]], all.names = TRUE), envir = envs[[1]])
    res_m <- q(convert_df(df, measure = m, verbose = FALSE))
    st0 <- state()
    s <- q(summary(res_m, flags = TRUE, guidance = TRUE))
    if (!identical(state(), st0)) state_moved <- c(state_moved, m)
    for (j in seq_along(take)) {
      g <- degen[[take[j]]]
      for (sc in which(ok_under[[m]][[g$idx]])) {
        sfx <- c("_crude", "_adjusted")[sc]
        if (!is.na(s[[paste0("es", sfx)]][j])) next
        n_read <- n_read + 1L
        fl <- as.character(s[[paste0("flags", sfx)]][j])
        gd <- as.character(s[[paste0("es_guidance", sfx)]][j])
        msgs <- if (is.na(fl) || !nzchar(fl)) character(0) else strsplit(fl, "; ", fixed = TRUE)[[1]]
        cites <- any(vapply(msgs, function(z) any(.mr_cites(z) %in% names(g$row)), logical(1)))
        generic <- is.na(gd) || !nzchar(gd) || startsWith(gd, "No partial input data found")
        # the guidance of a complete input whose cause no check names is no explanation either
        # (verification of 2026-11-17, gH-02, decided "oui" by the maintainer): removing a note of
        # the input checks left this sweep green. Only the declared rows may rest on it.
        fallback <- !generic && grepl("for a reason the input checks do not name", gd, fixed = TRUE)
        if (!cites && (generic || fallback)) {
          key <- paste(m, g$fn, g$rule, sub("^_", "", sfx), sep = " | ")
          if (fallback && key %in% .mr_declared) {
            seen_declared <- c(seen_declared, key)
            next
          }
          defects <- c(defects, sprintf("%s: flags '%s', guidance '%s'", key, substr(fl, 1, 80), substr(gd, 1, 60)))
        }
      }
    }
  }
  expect_gt(n_read, 100L)
  expect_identical(defects, character(0), info = paste(head(defects, 30), collapse = "\n"))
  expect_identical(state_moved, character(0))
  # the declared rows are still those the sweep meets (the list does not outlive its rows)
  expect_setequal(unique(seen_declared), .mr_declared)
})

# A row whose cells report different kinds of dispersion (an SD in one, an SE or an interval in the
# others) is reported under the SE or the CI route of its family, which the SD route of the family
# computed on the dispersion read in each cell (the record attr(, "mixed_dispersion")$rows,
# interface I-H1). On such a row without an estimate, the guidance says that route is a complete
# input, and never offers it as a near miss (cF-03 of the verification of 2026-11-26: the routes of
# the family were offered, each of which, followed, gave nothing). The rows: each family (endpoint
# means, pre/post means of two groups and of one, mean changes), the first cell an SD and the others
# an SE or an interval, beside a group of 2 or of 1, under the measures that read these routes.
test_that("sweep: a row of mixed dispersions is a complete input of the route it is reported under", {
  V <- .mr_vals()
  fams <- list(end = list(stems = "mean", arms = c("exp", "nexp")),
               pp = list(stems = c("mean_pre", "mean"), arms = c("exp", "nexp")),
               chg = list(stems = "mean_change", arms = c("exp", "nexp")),
               sg = list(stems = c("mean_pre", "mean"), arms = "exp"))
  rows <- list()
  # (the third size, n_sample: a group size left blank beside the SD group, without n_sample or with an
  # n_sample that leaves one participant, so the SD route receives no size for that group; such a row is
  # told to add it, as the same row entered with one kind is: bF-01 of the verification of 2026-11-27)
  for (fam in names(fams)) for (kind in c("se", "ci")) for (sz in list(c(2, 40, NA), c(40, 2, NA), c(1, 40, NA),
                                                                         c(NA, 40, NA), c(NA, 40, 41))) {
    f <- fams[[fam]]
    cells <- expand.grid(stem = f$stems, arm = f$arms, stringsAsFactors = FALSE)
    if (length(f$arms) == 1L && !(sz[1] %in% c(1, 2))) next
    # (the group without its size reports SDs only: the endpoint means and the changes, whose first cell
    # is the SD of the exposed group)
    if (is.na(sz[1]) && length(f$stems) > 1L) next
    r <- list(n_exp = sz[1])
    if (length(f$arms) == 2L) r$n_nexp <- sz[2]
    if (!is.na(sz[3])) r$n_sample <- sz[3]
    for (k in seq_len(nrow(cells))) {
      st <- cells$stem[k]; arm <- cells$arm[k]
      r[[paste0(st, "_", arm)]] <- V[[paste0(st, "_", arm)]]
      ks <- if (k == 1L) "sd" else kind
      for (cc in if (ks == "ci") c("ci_lo", "ci_up") else ks) {
        nm <- paste0(st, "_", cc, "_", arm)
        r[[nm]] <- V[[nm]]
      }
    }
    rows[[sprintf("%s %s n %s%s", fam, kind, paste(sz[seq_along(f$arms)], collapse = "/"),
                  if (is.na(sz[3])) "" else paste0(" n_sample ", sz[3]))]] <- r
  }
  cols <- unique(unlist(lapply(rows, names)))
  d <- do.call(rbind, lapply(seq_along(rows), function(i) {
    x <- rows[[i]]; x[setdiff(cols, names(x))] <- NA
    x <- as.data.frame(x[cols]); x$study_id <- sprintf("m%02d", i); x
  }))
  q <- function(e) suppressWarnings(suppressMessages(e))
  desc <- metaConvert:::.method_descriptions()
  defects <- character(0); n_read <- 0L; n_size <- 0L
  for (m in c("d", "g", "md", "r", "z", "or", "dw", "gw", "mdw")) {
    res <- q(convert_df(d, measure = m, verbose = FALSE))
    mx <- attr(res, "mixed_dispersion")$rows
    s <- q(summary(res, flags = FALSE, guidance = TRUE))
    for (i in seq_len(nrow(d))) {
      if (!is.na(s$es_crude[i])) next
      for (rt in names(mx)[vapply(mx, function(v) isTRUE(v[i]), logical(1))]) {
        # (a route the measure does not read: the single-group routes under a between-group measure)
        if (!rt %in% metaConvert:::.get_applicable_methods(m, "_crude")) next
        n_read <- n_read + 1L
        gd <- as.character(s$es_guidance_crude[i])
        parts <- strsplit(gd, "; ", fixed = TRUE)[[1]]
        lab <- desc[[rt]]
        complete <- any(vapply(parts, function(p) grepl("[complete input] give", p, fixed = TRUE) &&
                                 grepl(lab, sub("\\[complete input\\].*$", "", p), fixed = TRUE), logical(1)))
        near <- any(startsWith(parts, paste0(lab, ": add ")) | startsWith(parts, paste0(lab, " [complete input]: only add ")))
        # a group without its size: the route is told to add it, and is not called complete
        no_size <- is.na(d$n_exp[i])
        if (no_size) n_size <- n_size + 1L
        ask <- any(parts == paste0(lab, " [complete input]: only add 'n_exp'"))
        bad <- if (no_size) complete || !ask else !complete || near
        if (bad) defects <- c(defects, sprintf("%s | %s | %s: %s", m, names(rows)[i], rt, substr(gd, 1, 160)))
      }
    }
  }
  expect_gt(n_read, 15L)
  expect_gt(n_size, 10L)
  expect_identical(defects, character(0), info = paste(head(defects, 20), collapse = "\n"))
})

# A note shown once per session (.notify_once()) is marked when it is shown: a call that marks it
# and hides it leaves the next run without the note. The user routes called the native SMD routes
# inside suppressMessages(), so a user d whose biserial correlation exceeds 1 marked the note on
# that correlation without showing it, and a native row of the same run or of the next had no note
# (aB-04 of the verification of 2026-11-28, lot 3 of 2.0.2). The rule, general: on the rows of the
# sweep above and user values of each type and scope, under every measure, convert_df(verbose =
# TRUE) marks no key whose message did not reach the caller.
test_that("sweep: convert_df() marks no note of the session that it does not show", {
  V <- .mr_vals()
  ns <- asNamespace("metaConvert")
  routes <- setdiff(sort(grep("^es_from_", getNamespaceExports(ns), value = TRUE)),
                    c("es_from_user_crude", "es_from_user_adj", "es_from_sd_reliability"))
  rows <- list()
  for (fn in routes) {
    a <- V[intersect(names(V), names(formals(get(fn, envir = ns))))]
    if (!length(a)) next
    rows[[fn]] <- a
    for (rl in names(.mr_rules)) {
      ch <- .mr_rules[[rl]](structure(a, fn = fn))
      if (is.null(ch)) next
      b <- a; b[names(ch)] <- ch
      rows[[paste(fn, rl)]] <- b
    }
  }
  # user values without a standard error, d / g / r / z, crude and adjusted, whose d has a
  # biserial correlation above 1 at its groups (the probe and the conversion of the user routes)
  for (ty in c("d", "g", "r", "z")) for (sc in c("crude", "adj")) {
    u <- list(n_exp = 5, n_nexp = 5)
    u[[paste0("user_es_", sc)]] <- if (ty %in% c("d", "g")) 2.5 else 0.8
    u[[paste0("user_es_original_measure_", sc)]] <- ty
    if (sc == "adj") u$n_cov_ancova <- 2
    rows[[paste("user", ty, sc)]] <- u
  }
  cols <- unique(unlist(lapply(rows, names)))
  d <- do.call(rbind, lapply(seq_along(rows), function(k) {
    x <- rows[[k]]; x[setdiff(cols, names(x))] <- NA
    x <- as.data.frame(x[cols], stringsAsFactors = FALSE); x$study_id <- paste0("s", k); x
  }))
  e <- get(".mcv_notices", envir = ns)
  saved <- as.list(e, all.names = TRUE)
  on.exit({
    rm(list = ls(e, all.names = TRUE), envir = e)
    for (nm in names(saved)) assign(nm, saved[[nm]], envir = e)
  }, add = TRUE)
  orig <- get(".notify_once", envir = ns)
  # Every call is read as if its key were not yet marked (the key is set aside for the call and put
  # back after it), so that a call hiding its message is seen whatever the order of the routes: a
  # call marks a key, and its message does not reach the caller during that call
  st <- new.env()
  st$shown <- 0L; st$marked <- 0L; st$hidden <- character(0); st$m <- ""
  local_mocked_bindings(.notify_once = function(key, ...) {
    was <- get0(key, envir = e, inherits = FALSE, ifnotfound = NULL)
    if (!is.null(was)) rm(list = key, envir = e)
    before <- st$shown
    orig(key, ...)
    if (isTRUE(get0(key, envir = e, inherits = FALSE))) {
      st$marked <- st$marked + 1L
      if (st$shown == before) st$hidden <- c(st$hidden, paste(st$m, key, sep = " | "))
    }
    if (!is.null(was)) assign(key, was, envir = e)
    invisible(NULL)
  }, .package = "metaConvert")
  for (m in c("d", "g", "md", "r", "z", "or", "rr", "rd", "nnt", "dw", "gw", "mdw", "prop", "sem")) {
    rm(list = ls(e, all.names = TRUE), envir = e)
    st$m <- m
    withCallingHandlers(suppressWarnings(convert_df(d, measure = m, verbose = TRUE)),
                        message = function(x) {
                          st$shown <- st$shown + 1L
                          invokeRestart("muffleMessage")
                        })
  }
  n_marked <- st$marked
  defects <- unique(st$hidden)
  expect_gt(n_marked, 0L)
  expect_identical(defects, character(0))
})
