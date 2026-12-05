.normalize_smd_var <- function(smd_var) {
  # Map the user-facing names for the SMD sampling-variance convention onto the
  # internal canonical labels "LS" and "LS2" (metafor's vtype names). The
  # user-facing names follow the package convention of author names (as for
  # smd_to_cor = "viechtbauer", pre_post_to_smd = "bonett", etc.):
  #   "borenstein" (default, current metaConvert behaviour) = Borenstein et al.
  #     (2009, Introduction to Meta-Analysis, ch. 4): v_d = 1/n1 + 1/n2 + d^2/(2N)
  #     then v_g = cm^2 * v_d  (bit-exact with metafor vtype = "LS2").
  #   "hedges_olkin" (opt-in) = Hedges & Olkin (1985) / Viechtbauer (2007),
  #     metafor's own default: v_g = 1/n1 + 1/n2 + g^2/(2N), v_d = v_g / cm^2. This
  #     unifies the endpoint/between-group family with the pre/post family.
  # The metafor codes are deliberately NOT accepted from users (pinned by
  # tests_save/checked/test-endpoint-smd-variance.R); internal callers that already
  # hold a canonical label use .smd_var_canonical() instead.
  lut <- c(
    "borenstein"  = "LS2",
    "hedges_olkin" = "LS", "hedges-olkin" = "LS", "viechtbauer" = "LS"
  )
  # Case and surrounding spaces are folded, as convert_df() folds the option (Q5 of the
  # audit of 2026-11-06, decided on 2026-11-07): ' borenstein ' stopped every direct call
  # (audit 2026-11-07, mM-01). An empty string stays an error, only NA is the default.
  key <- tolower(trimws(as.character(smd_var)))
  # NA (e.g. a blank cell in a per-row smd_var column on a direct call) falls
  # back to the package default, mirroring .normalize_smd_denom's NA -> "pooled".
  key[is.na(smd_var)] <- "borenstein"
  out <- unname(lut[key])
  if (any(is.na(out))) {
    stop(paste0(
      "'", paste(unique(smd_var[is.na(out)]), collapse = "', '"),
      "' not in tolerated values for the 'smd_var' argument. Possible inputs are: ",
      "'borenstein' (the default) or 'hedges_olkin' (alias 'viechtbauer')."
    ), call. = FALSE)
  }
  out
}

# Idempotent form for the kernels: a route normalises once and hands the canonical
# label down, so the kernel must accept "LS"/"LS2" as well as the user-facing names.
.smd_var_canonical <- function(smd_var) {
  out <- as.character(smd_var)
  is_can <- !is.na(out) & out %in% c("LS", "LS2")
  if (any(!is_can)) out[!is_can] <- .normalize_smd_var(smd_var[!is_can])
  out
}

.normalize_smd_denom <- function(smd_denom) {
  # Map the user-facing names for the SMD standardiser onto the internal canonical
  # labels "pooled" / "control" / "control_robust". Glass's delta (the control-SD
  # standardiser) follows the package's author/name convention as "glass"; the
  # descriptive "control" / "control_robust" spellings are kept as accepted synonyms.
  # Returns NA for unrecognised values so the caller can raise a targeted error.
  lut <- c(
    "pooled" = "pooled",
    "glass" = "control", "control" = "control",
    "glass_robust" = "control_robust", "control_robust" = "control_robust"
  )
  # case and surrounding spaces folded, as for smd_var (audit 2026-11-07, mM-01)
  unname(lut[tolower(trimws(as.character(smd_denom)))])
}

.d_j <- function(x) {
  # Hedges' small-sample correction J(df) is only defined for df > 1.
  # When df <= 1, the correction (and hence Hedges' g) is returned as NA.
  bad <- which(!is.na(x) & x <= 1)
  if (length(bad) > 0) {
    # The callers pass different df (n_exp + n_nexp - 2 for two pooled groups, n - 1 for
    # one group or a paired statistic, n_nexp - 1 for Glass's delta, 2(n - 1)/(1 + r^2)
    # for d_av), so the message names the df by what it is, not by the two-group formula
    # it used to quote for every caller (audit 2026-11-02b A-07).
    warning(sprintf(
      "Hedges' J correction is undefined for df <= 1; %d row(s) had df <= 1 and will produce NA for Hedges' g. The df is that of the standard deviation used to standardize: n_exp + n_nexp - 2 for two pooled groups, n - 1 for a single group or for the control group of Glass's delta.",
      length(bad)
    ), call. = FALSE)
  }
  j <- ifelse(x <= 1, NA, 1) * exp(lgamma(x / 2) - 0.5 * log(x / 2) - lgamma((x - 1) / 2))
  return(j)
}

.glass_from_means <- function(mean_exp, mean_sd_exp, mean_nexp, mean_sd_nexp,
                              n_exp, n_nexp, smd_to_cor = "viechtbauer",
                              smd_var = "borenstein", reverse, robust = FALSE) {
  # Glass's delta: the endpoint mean difference standardised by the control
  # (non-experimental) endpoint SD instead of the pooled SD. Bit-exact with
  # metafor measure = "SMD1" (homoscedastic variance, with the vtype matched to
  # smd_var: "borenstein" = LS2, "hedges_olkin" = LS) and "SMD1H" (robust,
  # heteroscedasticity-consistent variance). glass_robust/SMD1H has a single
  # variance form, so smd_var is ignored for it. The Hedges small-sample
  # correction and every variance term use the control-group degrees of freedom
  # (n_nexp - 1) rather than the pooled df, which is what distinguishes SMD1
  # from SMD.
  if (missing(reverse)) reverse <- rep(FALSE, length(mean_exp))
  reverse[is.na(reverse)] <- FALSE
  smd_var <- .normalize_smd_var(smd_var)
  if (length(smd_var) == 1) smd_var <- rep(smd_var, length(mean_exp))
  # The control SD is DIVIDED by here (the pooled branch squares its SDs, so a
  # negative one was harmless there and the guard sweep, which ran the default
  # smd_denom only, could not see this): a negative control SD sign-flipped d, g, r, z
  # and logOR with a correct positive SE. .positive_or_na() blanks it instead
  # (R/internal_guards.R).
  mean_sd_nexp <- .positive_or_na(mean_sd_nexp)
  # The exposed SD is NOT divided by: it enters only the robust variance, squared, so an
  # exact zero (every exposed observation equal) is a valid value there, as it is for
  # metafor's SMD1H and for es_from_means_sd()'s own guard. The strict guard turned it
  # into NA and took the robust SE with it (audit 2026-09-23 #6). A negative or
  # non-finite SD is still impossible and still blanked.
  mean_sd_exp <- .nonneg_or_na(mean_sd_exp)
  # A control group of one participant has no SD, and Glass's delta has no standardizer
  # without it: the route divided by the SD entered for that participant (broad audit of
  # 59f8bb0, hE-09 and interface I-4: the SD of a group of one is not read).
  mean_sd_nexp[!is.na(n_nexp) & n_nexp < 2] <- NA_real_

  di   <- (mean_exp - mean_nexp) / mean_sd_nexp           # uncorrected Glass delta
  df_g <- n_nexp - 1
  cm_g <- .d_j(df_g)                                      # cm(n_nexp - 1)
  g    <- cm_g * di

  # Sampling variances. Under "borenstein" (LS2) the variance of d carries no J and is
  # written directly, and that of g is J^2 times it: a control group of two has d with its
  # SE and no g, as the pooled routes at one df. It was computed as g_se / J, so d lost its
  # SE with g (broad audit of 59f8bb0, hE-10; metafor SMD1, correct = FALSE, vtype = LS2).
  # Under "hedges_olkin" (LS) the variance of d is var(g) / J^2, which does not exist at one
  # df, and the robust variance (SMD1H) has one form only.
  vd_ls2 <- 1 / n_exp + 1 / n_nexp + di^2 / (2 * n_nexp)                 # SMD1, vtype "LS2"
  vg_hom <- ifelse(smd_var == "LS",
    1 / n_exp + 1 / n_nexp + g^2 / (2 * n_nexp),                          # SMD1, vtype "LS"
    cm_g^2 * vd_ls2
  )
  vg_rob <- (mean_sd_exp^2 / mean_sd_nexp^2) / (n_exp - 1) +
    1 / (n_nexp - 1) + g^2 / (2 * (n_nexp - 1))                           # SMD1H
  # The robust variance of d is Bonett's (2008) formula evaluated at d (metafor SMD1H with
  # correct = FALSE), the variance of g the same formula at g (SMD1H, correct = TRUE). It was
  # var(g) / J^2, larger by 8% at a control group of 10 and missing at a control group of two,
  # where J does not exist, while "glass" keeps d with its SE there (second round of the broad
  # audit of 59f8bb0, gF-03, decided A by the maintainer on 2026-11-17).
  vd_rob <- (mean_sd_exp^2 / mean_sd_nexp^2) / (n_exp - 1) +
    1 / (n_nexp - 1) + di^2 / (2 * (n_nexp - 1))                          # SMD1H at d
  vg   <- if (robust) vg_rob else vg_hom
  vd   <- if (robust) vd_rob else ifelse(smd_var == "LS", vg_hom / cm_g^2, vd_ls2)
  vg[!is.finite(vg)] <- NA_real_
  vd[!is.finite(vd)] <- NA_real_
  g_se <- sqrt(vg)
  d_se <- sqrt(vd)
  # the r / z conversion reads the "borenstein" variance of d whatever smd_var says (QJ2,
  # jE-05, see .vd_for_cor()); the robust variance has one form only
  vd_cor <- .vd_for_cor(d_se, if (robust) "LS2" else smd_var,
                        function(i) vd_ls2[i], d = di)
  # No usable variance -- under glass_robust, an experimental SD that is missing -- means
  # no SE at all. d_se = NA used to reach .es_from_d(), which fills a missing d_se with
  # its POOLED-SD default, so d, r, z and logOR carried a non-robust SE while g carried
  # none (audit 2026-09-23 #6). The point estimate needs only the control SD and stays.
  no_var <- !is.na(di) & is.na(vd_cor)

  # r / z / logOR / d scaffolding from the uncorrected Glass delta + its SE
  es <- .es_from_d(
    d = di, d_se = d_se, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, reverse = reverse, vd_cor = vd_cor
  )
  for (v in c("d_se", "d_ci_lo", "d_ci_up", "r_se", "r_ci_lo", "r_ci_up",
              "z_se", "z_ci_lo", "z_ci_up", "logor_se", "logor_ci_lo", "logor_ci_up")) {
    es[[v]][no_var] <- NA_real_
  }

  # override g with the control-df correction (.es_from_d used the pooled df)
  g_signed <- ifelse(reverse, -g, g)
  t_g <- qt(.975, ifelse(!is.na(df_g) & df_g > 0, df_g, NA_real_))
  es$g      <- g_signed
  es$g_se   <- g_se
  es$g_ci_lo <- g_signed - t_g * g_se
  es$g_ci_up <- g_signed + t_g * g_se
  # keep the d CI on the same (control) df as g for internal consistency
  es$d_ci_lo <- es$d - t_g * es$d_se
  es$d_ci_up <- es$d + t_g * es$d_se
  # both intervals are on the control df (interface I-A6)
  es <- .ci_crit_set(es, "d", t_g)
  es <- .ci_crit_set(es, "g", t_g)
  es
}

# A pre/post or paired kernel can return a d without a variance: under bonett or
# morris_dav the estimate does not need r_pre_post but its variance does, so
# |r_pre_post| = 1 gives d with d_se = NA. .es_from_d() fills a missing d_se with its
# two-independent-groups default, and r, z and logOR then carried a standard error the
# design does not have and were selected under measure = "r", "z" or "or" while d and g
# stayed unpooled (audit 2026-10-07; the same leak the Glass route had, audit
# 2026-09-23 #6). Blank every variance-bearing column of those rows.
.blank_unsupported_se <- function(es, no_var) {
  no_var <- no_var %in% TRUE
  if (!any(no_var)) return(es)
  for (v in c("d_se", "d_ci_lo", "d_ci_up", "g_se", "g_ci_lo", "g_ci_up",
              "r_se", "r_ci_lo", "r_ci_up", "z_se", "z_ci_lo", "z_ci_up",
              "logor_se", "logor_ci_lo", "logor_ci_up")) {
    if (!is.null(es[[v]])) es[[v]][no_var] <- NA_real_
  }
  es
}

# The variance of d handed to the r / z conversion by a route that computes its own d_se
# (pre/post, change and paired kernels, Glass's delta). smd_var chooses the convention of
# the d and g standard errors, and the conversion reads the variance of d on the
# "borenstein" convention whatever smd_var says, as .es_from_d() does for the variance it
# fills itself on the endpoint routes (QJ2 of the audit of 2026-11-15, jE-05: under
# "hedges_olkin" the 1/J^2 of the estimator convention reached r_se and z_se, z SE 0.303
# for 0.281 on a mean-change row at n = 10 per group). `ls2_var(rows)` returns the
# "borenstein" variance of d of those rows, from the route's own kernel; it is called only
# for the rows whose smd_var is "hedges_olkin". The result goes to .es_from_d(vd_cor = ).
# `d`: the route's d. Its rows under "hedges_olkin" are read even where their d_se is NA,
# because at one degree of freedom J does not exist, so the "hedges_olkin" variance of d
# (var(g) / J^2) is NA while the "borenstein" one is not: r and z lost their SE there (or
# disappeared), where the default kept them (broad audit of 59f8bb0, hD-03). The
# "borenstein" kernel is a second call on rows the route has already computed, so its
# warnings (Hedges' J at one df) are those the route has already given and are not repeated.
.vd_for_cor <- function(d_se, smd_var, ls2_var, d = NULL) {
  vd <- d_se^2
  smd_var <- .smd_var_canonical(rep_len(smd_var, length(d_se)))
  has_d <- if (is.null(d)) !is.na(d_se) else !is.na(d)
  ls <- which(smd_var == "LS" & has_d)
  if (length(ls)) vd[ls] <- suppressWarnings(ls2_var(ls))
  vd
}

# The md columns of the ANCOVA routes follow the rule .es_from_d() applies to d on an
# adjusted row (its `bad_adj`): a model with no residual df (q >= N - 2) or a refused,
# negative covariate count has no estimable residual SD, so md, md_se and the md
# interval are blanked as d is. They used to ride out with a finite SE and a NaN interval
# and were pooled under measure = "md" (audit 2026-11-02b A-01). `n_cov_ancova` is the
# count as the caller received it, before .q_or_na().
.blank_ancova_md_no_df <- function(es, n_exp, n_nexp, n_cov_ancova) {
  df <- n_exp + n_nexp - 2 - n_cov_ancova
  bad <- (!is.na(n_cov_ancova) & n_cov_ancova < 0) | (!is.na(df) & df <= 0)
  bad <- rep_len(bad %in% TRUE, nrow(es))
  if (!any(bad)) return(es)
  for (v in c("md", "md_se", "md_ci_lo", "md_ci_up")) {
    if (!is.null(es[[v]])) es[[v]][bad] <- NA_real_
  }
  es
}

# A mean difference whose standard error comes from standard errors the study reports (an
# md with its SE, the means or adjusted means of two groups with their SEs, the pre/post
# means or the mean changes with their SEs, of one group or two). The SE of a raw
# difference does not depend on the group sizes, because SD^2 / n is the SE^2 the study
# printed: md_se = sqrt(se_exp^2 + se_nexp^2), and the SE of a change itself. The routes
# turned each SE into an SD (SE sqrt(n)) and back, so without the sizes the SE the study
# reports was lost and the row gave no estimate under measure = "md" or "mdw", while the
# same value entered as a user md kept it (broad audit of 59f8bb0, hE-03, interface I-7;
# the reasoning of A-04 of 2026-11-02, where cov_outcome_r cancels in the same SE). Called
# by each route on the rows `use` where a group size is missing (where every size is known
# the route's own interval, on t with the df of the design, stands): `md` the signed
# difference, `se` its standard error from the SEs, the interval on the normal quantile,
# since no df is known. `col` is "md" or "mdw".
.md_from_reported_se <- function(es, md, se, use, col = "md") {
  use <- use %in% TRUE & !is.na(md) & is.finite(se) & se > 0
  if (!any(use)) return(es)
  z <- qnorm(.975)
  es[[col]][use] <- md[use]
  es[[paste0(col, "_se")]][use] <- se[use]
  es[[paste0(col, "_ci_lo")]][use] <- md[use] - z * se[use]
  es[[paste0(col, "_ci_up")]][use] <- md[use] + z * se[use]
  .ci_crit_set(es, col, z, which(use))
}

# The quantile by which a route built the interval of an estimate column (interface I-A6 of
# the second round of the broad audit of 59f8bb0). The CI-width check of summary() compared
# each interval with 2 x quantile x SE and guessed the quantile by copying the rules of the
# routes (t on N - 2, on the control df under Glass, on N - 2 - q on an adjusted route, z on
# a user value): it wrote "[DISCORDANT] CI width inconsistent with SE" on the package's own
# intervals wherever a route did otherwise (gB-02, gB-03, gF-01, gF-02). A route that builds
# the interval of a column as estimate +/- quantile x SE now records that quantile, per row,
# in attr(<route output>, "ci_crit"): a list named by the estimate column ("d", "g", "md",
# "mdw"), each element a numeric vector of the length of the output, NA where the interval is
# not built that way. Every route that rebuilds an interval after .es_from_d() updates its
# element (.ci_crit_set()). The attribute of a data.frame survives es$x <- and es[[x]][i] <-,
# not df[i, ], data.frame(), cbind() or rbind(): read it before such a step and set it again.
# Kept by test-sweep-ci-crit.R (every exported route, width = 2 x ci_crit x SE where finite).
# `rows`: the rows the quantile is set on (all rows by default); `crit` is recycled over them.
.ci_crit_set <- function(es, col, crit, rows = NULL) {
  n <- nrow(es)
  cc <- attr(es, "ci_crit")
  if (!is.list(cc)) cc <- list()
  cur <- cc[[col]]
  if (is.null(cur) || length(cur) != n) cur <- rep(NA_real_, n)
  if (is.null(rows)) rows <- seq_len(n)
  if (length(rows)) cur[rows] <- rep_len(as.numeric(crit), length(rows))
  cc[[col]] <- as.numeric(cur)
  attr(es, "ci_crit") <- cc
  es
}

# The recorded quantile of a column, NA where none is recorded or where the interval of the
# column is not finite (a route that blanks an interval after recording it leaves no
# quantile behind). A frame without the attribute (an object saved by an earlier version, a
# route that hands back the interval a study reports) gives NA everywhere.
.ci_crit_get <- function(es, col) {
  n <- nrow(es)
  cc <- attr(es, "ci_crit")
  out <- if (is.list(cc) && length(cc[[col]]) == n) as.numeric(cc[[col]]) else rep(NA_real_, n)
  lo <- es[[paste0(col, "_ci_lo")]]; up <- es[[paste0(col, "_ci_up")]]
  if (is.null(lo) || is.null(up)) return(rep(NA_real_, n))
  lo <- suppressWarnings(as.numeric(lo)); up <- suppressWarnings(as.numeric(up))
  out[!(is.finite(lo) & is.finite(up))] <- NA_real_
  out
}

# Carry the recorded quantiles of `from` (rows `rows`) onto the same rows of `to`, for the
# columns `from` records: the splicing of route rows (.splice_route_rows()) and the routes
# that assemble their output from several frames (rbind() drops the attribute).
.ci_crit_copy <- function(to, from, rows = NULL, from_rows = rows) {
  cc <- attr(from, "ci_crit")
  if (!is.list(cc)) return(to)
  if (is.null(rows)) { rows <- seq_len(nrow(to)); from_rows <- rows }
  for (col in names(cc)) {
    if (length(cc[[col]]) != nrow(from)) next
    to <- .ci_crit_set(to, col, cc[[col]][from_rows], rows)
  }
  to
}

# Complete the arm sizes from whatever the caller supplied, in the one order every
# d/g route must agree on: n_sample with ONE known arm determines the other
# (n_nexp = n_sample - n_exp), n_sample ALONE is split 50/50, and n_sample is completed
# from the arms when absent. It used to be written out in .es_from_d() only, and the
# user-input 'g' case built its df from the raw n_exp + n_nexp - 2 BEFORE any of this
# ran: with n_sample alone that df was NA, J fell back to 1, the entered g went into
# .es_from_d() as a d and was multiplied by J(n_sample - 2) a second time (0.5 came
# back as 0.4788; AUDIT-2026-09-07 blocker 1). The r/z user cases and the linreg
# routes carried the older n_sample / 2 fill on top of a known arm. One definition,
# used by all of them, so the same design entered in any of the three forms lands on
# the same df.
# The total completed from the two arms when n_sample is missing, and only from two arms
# of more than zero participants. The rule .check_data() applies since S12 (2026-11-05):
# an arm of 0 or fewer is not a group, so its sum with the other arm is a total the user
# never entered. The routes that complete n_sample themselves (here, the correlation and
# regression routes) still summed them, so under correct_inputs = FALSE and in a direct
# call n_exp = -10 beside n_nexp = 50 gave r a standard error at n = 40 (audit
# 2026-11-06, nA-05). An n_sample the user entered is kept, and so are arms derived from
# it (an arm of 0 derived from n_exp = n_sample is a valid user row, B-04 of 2026-11-02).
.total_from_arms <- function(n_sample, n_exp, n_nexp) {
  arms_ok <- !is.na(n_exp) & !is.na(n_nexp) & n_exp > 0 & n_nexp > 0
  ifelse(!is.na(n_sample), n_sample, ifelse(arms_ok, n_exp + n_nexp, NA_real_))
}

# A count of a 2x2 table (a margin n_cases / n_controls, or a cell) below 0 is missing:
# the guard of the group sizes (Q-P2-1, .size_or_na()) left the margins aside, so
# n_cases = -32 was read by the Bonett OR -> r conversion (r 0.219 where NA gives 0.251)
# while the Tier-1 validation sets it to missing (audit 2026-11-07, mM-03). A count of 0
# is data, zero events (Q-P1-1 of 2026-11-07), so the test is `< 0`, not `<= 0`. A value
# that is not numeric is returned as given, for the route to refuse.
# An infinite count is no count either, as for the group sizes (.positive_or_na() requires a
# finite value): n_cases = Inf reached 0:n_cases in the OR search and stopped every OR route,
# es_from_rr_se() and, under correct_inputs = FALSE, the whole convert_df() run (audit
# 2026-11-07b, kA-02). Under convert_df() the Tier-1 non-finite check names such a cell.
.count_or_na <- function(x) {
  if (is.null(x) || length(x) == 0 || (!is.numeric(x) && !is.logical(x))) return(x)
  ifelse(!is.na(x) & (x < 0 | !is.finite(x)), NA_real_, x)
}

# Two margins n_cases / n_controls whose total does not exceed the size of a known group
# describe a table whose other group has 0 or fewer participants: n_cases + n_controls = 30
# beside n_nexp = 30 leaves the exposed group empty. Such margins give no total and no table
# (audit 2026-11-07b, kC-01, the rule of mA-05: no total from a table with a group known to be
# empty or invalid). The OR and RR routes completed the missing arm from them (30 - 30 = 0)
# and read the total of 30, so a row whose exposed arm was entered as two zero cells kept a
# risk ratio converted from its odds ratio and a g at N = 30, beside the message that its
# table gives no effect size. A group size of 0 or fewer is missing (Q-P2-1) and is not read
# here: entered margins give their total beside it (QD = B of the audit of 2026-11-07b).
# TRUE where the two margins are known and leave a known group's partner at 0 or less
# (`below = TRUE`, the routes), or at exactly 0 (`below = FALSE`, .check_data(): margins whose
# total is SMALLER than a group are an impossible part-total relation, which the input check of
# convert_df() names and sets aside with the margins, mB-04, so .check_data() derives that total
# for the check to see; a total EQUAL to a group leaves the other group empty, which no input
# check names, so it gives no total there either).
.margins_void <- function(n_cases, n_controls, n_exp, n_nexp, below = TRUE) {
  tot <- n_cases + n_controls
  arm_ok <- function(n) !is.na(n) & is.finite(n) & n > 0
  rest_void <- function(n) if (below) tot - n <= 0 else tot - n == 0
  !is.na(tot) & ((arm_ok(n_exp) & rest_void(n_exp)) | (arm_ok(n_nexp) & rest_void(n_nexp)))
}

# The total two margins give: n_cases + n_controls when both are known and not negative, not
# both 0 (S12 of 2026-11-05) and not void (.margins_void()). NA otherwise. .check_data() and
# the OR / RR routes read the total of the margins through it, so they cannot disagree.
.margin_total <- function(n_cases, n_controls, n_exp, n_nexp, below = TRUE) {
  tot <- n_cases + n_controls
  ok <- !is.na(tot) & n_cases >= 0 & n_controls >= 0 & tot > 0 &
    !.margins_void(n_cases, n_controls, n_exp, n_nexp, below = below)
  ifelse(ok, tot, NA_real_)
}

# The routes that complete the margins (.complete_margins(), R/internal_or_rr_fit.R) set aside
# margins that leave a group empty or negative (`void`, returned by it), and name the rows that
# carry a ratio: those rows lose the estimates that need a total or a table (a g, a risk ratio
# converted from an odds ratio or the reverse), and a direct call shows nothing else (Tier 1
# names the empty group only when it is entered as two zero cells). One text whatever the
# route, so that convert_df() shows it once. (.drop_void_margins() until the broad audit of
# 59f8bb0, I-1: the margins are now set aside by the one function of the rule.)
.warn_void_margins <- function(void, has_ratio) {
  named <- which(void %in% TRUE & has_ratio %in% TRUE)
  if (length(named)) {
    # a row-naming warning (.mcv_row_warning(), internal_guards.R), so that a caller passing a
    # subset of the rows (the user routes) names the rows of the data (jC-04)
    .mcv_row_warning(named, function(r) paste0(
      "On row(s) ", paste(r, collapse = ", "), ", 'n_cases' + 'n_controls' is not ",
      "larger than the size of one group, so the other group has 0 or fewer participants. ",
      "These margins give no total and no 2x2 table, and the estimates converted from ",
      "the ratio that need one are left missing."))
  }
  invisible(NULL)
}

.fill_arms <- function(n_exp, n_nexp, n_sample) {
  # min_arm = NULL: the completion of this rule is unguarded, as it has always been for its
  # readers (Cohen's d, the correlations, the regressions), which the guard of the routes of an
  # md whose SE is reported (fC-01, below) does not concern (interface I-F7)
  .one <- .fill_one_arm(n_exp, n_nexp, n_sample, min_arm = NULL)
  n_exp <- .one$n_exp; n_nexp <- .one$n_nexp
  # an arm of 0 or fewer gives no total (audit 2026-11-06, nA-05), see .total_from_arms()
  n_sample <- .total_from_arms(n_sample, n_exp, n_nexp)
  n_exp <- ifelse(!is.na(n_exp), n_exp, n_sample / 2)
  n_nexp <- ifelse(!is.na(n_nexp), n_nexp, n_sample / 2)
  list(n_exp = n_exp, n_nexp = n_nexp, n_sample = n_sample)
}

# The first step of .fill_arms(): n_sample with ONE known arm determines the other. The routes
# of an md whose SE the study reports (hE-03) complete their arms this way only, because the
# standardized estimates they give from SEs read each group's own size (an SD is SE x sqrt(n))
# and a 50/50 split of n_sample alone would be an assumption, not the design: with n_exp 3 and
# n_sample 6 the row is the study written n_exp 3 + n_nexp 3 (second round of the broad audit
# of 59f8bb0, gF-01).
# A group is completed only when n_sample minus the known group leaves at least `min_arm`
# participants (2 by default): with n_exp 30 beside n_sample 30 or 31 the completed group had 0 or
# 1 participant, the route then refused it, and the md whose SE the study reports lost the estimate
# it has without n_sample (fC-01 of the verification of 2026-11-22, interface I-F7). Such a group
# stays missing, read as absent, so the route reads the reported md and SE on the normal quantile
# (.md_from_reported_se()). The routes of hE-03, the user md and the reading of a mixed row reported under an SE
# route (.mixed_dispersion(), cF-02) read this guard; .fill_arms() passes
# min_arm = NULL, the unguarded completion it has always had.
.fill_one_arm <- function(n_exp, n_nexp, n_sample, min_arm = 2) {
  if (is.null(n_sample)) return(list(n_exp = n_exp, n_nexp = n_nexp))
  usable <- function(v) if (is.null(min_arm)) TRUE else !is.na(v) & v >= min_arm
  n_nexp <- ifelse(is.na(n_nexp) & !is.na(n_sample) & !is.na(n_exp) & usable(n_sample - n_exp),
                   n_sample - n_exp, n_nexp)
  n_exp  <- ifelse(is.na(n_exp)  & !is.na(n_sample) & !is.na(n_nexp) & usable(n_sample - n_nexp),
                   n_sample - n_nexp, n_exp)
  list(n_exp = n_exp, n_nexp = n_nexp)
}

# The routes that complete one group from n_sample with .fill_one_arm(min_arm = 2), named as their
# rows' info_used (interface I-J1 of the seventh correction round of the broad audit). A check
# after the computation (F2, E10, the chance gap of E14, the own correlation of a group under
# morris_dz) and the guidance read the group sizes of a row as its route read them through
# .route_read_sizes() below, never the columns as entered beside a route that completed a group
# (bF-02, bF-03, bF-04, bF-05, bF-07 of the verification of 2026-11-27). A row of mixed
# dispersions is read with the sizes of the route it sits under (I-I1), so the same reading holds
# there. The list is the one source of this fact: test-audit-2026-11-27-integration.R scans every
# es_from_* route of the namespace for the ones whose body completes a group this way and fails
# when the two differ.
.n_sample_fill_routes <- function() {
  c("md_se", "ancova_md_se", "means_se", "ancova_means_se", "means_se_pre_post",
    "mean_change_se", "means_plot", "ancova_means_plot")
}

# The routes that complete one group from n_sample minus the other group with no minimum, a group
# of 0 or fewer being missing (.fill_arms(), .smd_native_arms(), .total_from_arms(); lot 1 of 2.0.2,
# aF-02 of the verification of 2026-11-28). Their n_sample alone is read as two groups of
# n_sample / 2, an assumption of the route and not the design of the study: the readers do not read
# those halves (the checks have their own readings of a total alone, 2 / sqrt(N) for D2, the flat
# ceiling of F2, the floor 2 J / sqrt(N) of F5).
.fill_arms_routes <- function() {
  c("cohen_d", "cohen_d_adj", "hedges_g", "pearson_r", "fisher_z", "spearman_r",
    "linreg_t", "linreg_b_se", "linreg_b_ci", "linreg_b_pval")
}

# The routes that read the groups of a 2x2 table through the one rule of the margins
# (.complete_margins(), I-1 of the broad audit of 59f8bb0): the five odds ratio routes, the three
# risk ratio routes and the phi and chi-square routes (lot 1 of 2.0.2, aF-03).
.margin_fill_routes <- function() {
  c("or", "or_se", "or_ci", "or_pval", "logreg_t", "rr_se", "rr_ci", "rr_pval",
    "phi", "chisq", "chisq_pval")
}

# A value entered by the user is read with the sizes of the native column of its type (lot 1 of
# 2.0.2, aF-01): an md completes a group as md_se does (.fill_one_arm(min_arm = 2), the user md of
# gF-01), a d, g, r or z as cohen_d, hedges_g, pearson_r and fisher_z do, an odds ratio or a risk
# ratio through the margins, as or_se and rr_se do. `type` is the type as .user_normalise_type()
# reads it (a blank label: the measure requested). Any other type reads the sizes as entered.
.user_size_rule <- function(type) {
  type <- as.character(type)
  ifelse(type %in% "md", "min2",
         ifelse(type %in% c("d", "g", "r", "z"), "one",
                ifelse(type %in% c("or", "logor", "rr", "logrr"), "margins", "none")))
}

# The group sizes each row's route read (interface I-J1). Every size is first read as the routes
# read it, a size of 0 or fewer or not finite being missing (.size_or_na(), Q-P2-1; aF-06 and
# aB-02 of the verification of 2026-11-28: under correct_inputs = FALSE an n_nexp of 0 kept in the
# data was read by the route as missing and completed, and by the checks as 0). Then:
#   the routes of .n_sample_fill_routes(): n_sample with one known group completes the other when
#     at least two participants are left (.fill_one_arm());
#   the routes of .fill_arms_routes(): n_sample with one known group completes the other when it
#     leaves a group above 0; n_sample alone completes nothing here (see above);
#   the routes of .margin_fill_routes(): the groups that .complete_margins() gives, from the two
#     outcome margins or n_sample (`n_cases`, `n_controls`);
#   a value entered by the user ("user_input_crude", "user_input_adj"): the rule of its type
#     (.user_size_rule(), `user_type_crude` and `user_type_adj`, one per row);
#   every other route: the sizes as given.
# `routes` is one route name per row (or one for all rows); the other vectors are recycled to its
# length. Returns list(n_exp, n_nexp).
.route_read_sizes <- function(routes, n_exp, n_nexp, n_sample, n_cases = NULL, n_controls = NULL,
                              user_type_crude = NULL, user_type_adj = NULL) {
  len <- max(length(routes), length(n_exp), length(n_nexp), length(n_sample))
  rec <- function(v) {
    v <- suppressWarnings(as.numeric(if (is.null(v)) NA_real_ else v))
    if (!length(v)) v <- NA_real_
    rep_len(v, len)
  }
  rec_chr <- function(v) {
    v <- as.character(if (is.null(v) || !length(v)) NA_character_ else v)
    rep_len(v, len)
  }
  n_exp <- .positive_or_na(rec(n_exp)); n_nexp <- .positive_or_na(rec(n_nexp))
  n_sample <- .positive_or_na(rec(n_sample))
  routes <- rep_len(as.character(if (length(routes)) routes else NA_character_), len)
  rule <- ifelse(routes %in% .n_sample_fill_routes(), "min2",
                 ifelse(routes %in% .fill_arms_routes(), "one",
                        ifelse(routes %in% .margin_fill_routes(), "margins", "none")))
  ut_c <- .user_size_rule(rec_chr(user_type_crude))
  ut_a <- .user_size_rule(rec_chr(user_type_adj))
  rule <- ifelse(routes %in% "user_input_crude", ut_c, ifelse(routes %in% "user_input_adj", ut_a, rule))
  out_e <- n_exp; out_n <- n_nexp
  if (any(rule == "min2")) {
    one <- .fill_one_arm(n_exp, n_nexp, n_sample, min_arm = 2)
    out_e <- ifelse(rule == "min2", one$n_exp, out_e); out_n <- ifelse(rule == "min2", one$n_nexp, out_n)
  }
  if (any(rule == "one")) {
    one <- .fill_one_arm(n_exp, n_nexp, n_sample, min_arm = NULL)
    out_e <- ifelse(rule == "one", .positive_or_na(one$n_exp), out_e)
    out_n <- ifelse(rule == "one", .positive_or_na(one$n_nexp), out_n)
  }
  if (any(rule == "margins")) {
    mg <- .complete_margins(n_exp, n_nexp, .count_or_na(rec(n_cases)), .count_or_na(rec(n_controls)), n_sample)
    out_e <- ifelse(rule == "margins", mg$n_exp, out_e); out_n <- ifelse(rule == "margins", mg$n_nexp, out_n)
  }
  list(n_exp = out_e, n_nexp = out_n)
}

.es_from_d <- function(d, d_se, n_exp, n_nexp, n_sample, smd_to_cor = "viechtbauer",
                       adjusted, n_cov_ancova, cov_outcome_r, reverse,
                       smd_var = "borenstein", vd_cor) {
  # vd_cor: the variance of d that the r / z conversion reads, when the caller supplies a
  # d_se on another convention than "borenstein" (see .vd_for_cor()). NA or missing:
  # d_se^2, as before.
  # |cov_outcome_r| = 1 gave d = 0 with SE = 0, above 1 a NaN (audit 2026-10-07)
  if (!missing(cov_outcome_r)) cov_outcome_r <- .open_cor_or_na(cov_outcome_r)
  # Every vector below is sized from length(d), so a scalar d beside vector sample sizes
  # (a direct call such as es_from_md_sd(2, 2, n_exp = c(10, 20), n_nexp = c(10, 20)))
  # gave rows 2..n the SE and CI of row 1 and no g, without any message (audit
  # 2026-10-07). The exported routes recycle their own arguments first; this is the
  # backstop for every caller.
  .recycle_present_args(c("d", "d_se", "n_exp", "n_nexp", "n_sample", "adjusted",
                          "n_cov_ancova", "cov_outcome_r", "reverse", "vd_cor"),
                        environment(), ".es_from_d")
  if (missing(d_se)) d_se <- rep(NA_real_, length(d))
  # A SUPPLIED d_se must be recycled to length(d) before it is used, because the
  # variance selection below is an ifelse() and ifelse() returns a result the length of
  # its TEST. With a scalar d_se the test `!is.na(d_se)` is length 1, so rows 2..n of
  # the selected variance came back NA and g_se was silently blank for every row after
  # the first. Reachable from es_from_or_se()/es_from_or_ci(), which pass one SE for a
  # whole vector of d. Recycling here rather than at each call site also matches what
  # this function already does for smd_var. An incompatible length is an error, not
  # something to recycle quietly: R's own recycling would pair row i with the wrong SE.
  if (length(d_se) == 1L && length(d) > 1L) d_se <- rep(d_se, length(d))
  if (length(d_se) != length(d)) {
    stop("'d_se' must be length 1 or length(d) (", length(d_se), " vs ", length(d), ")",
         call. = FALSE)
  }
  if (missing(n_exp)) n_exp <- rep(NA_real_, length(d))
  if (missing(n_nexp)) n_nexp <- rep(NA_real_, length(d))
  if (missing(n_sample)) n_sample <- rep(NA_real_, length(d))
  if (missing(adjusted)) adjusted <- rep(FALSE, length(d))
  # An omitted n_cov_ancova means "no covariates beyond the grouping", i.e. q = 0: it
  # only costs degrees of freedom, so the crude default is a safe reading and keeps the
  # returned row internally coherent.
  if (missing(n_cov_ancova)) n_cov_ancova <- rep(0, length(d))
  q_neg <- rep_len(!is.na(n_cov_ancova) & n_cov_ancova < 0, length(d))
  n_cov_ancova <- .q_or_na(n_cov_ancova)   # a negative count would ADD df; see .q_or_na()
  # cov_outcome_r is different: it scales the Cooper eq. 12.26 (1 - R^2) variance
  # shrink, and there is no safe default value for it. It is read only on the adjusted
  # branch, so the 0.5 placeholder below is never used on the crude branch and stays.
  # On the adjusted branch it must not be invented, because R's missing() propagates
  # through an unforced promise: es_from_cohen_d_adj() is the one adjusted entry point
  # where cov_outcome_r never enters the point estimate and so is never forced, which
  # would let it fall through to R = 0.5 and return a confidently wrong SE (weight
  # inflated about 29%) while its 13 sibling routes hard-error on the same omission.
  # NA propagates to d_se and from there to every variance-bearing output, blanking the
  # row coherently, which matches what convert_df() returns for an absent or NA
  # column.
  .is_adj <- rep_len(adjusted, length(d)) %in% TRUE
  if (missing(cov_outcome_r)) {
    cov_outcome_r <- rep(0.5, length(d))
    cov_outcome_r[.is_adj] <- NA_real_
  }
  if (missing(reverse)) reverse <- rep(FALSE, length(d))
  reverse[is.na(reverse)] <- FALSE
  if (length(reverse) == 1) reverse = c(rep(reverse, length(d)))
  if (length(reverse) != length(d)) stop("The length of the 'reverse' argument is incorrectly specified.")
  if (length(adjusted) == 1) adjusted = c(rep(adjusted, length(d)))
  if (length(adjusted) != length(d)) stop("The length of the 'adjusted' argument is incorrectly specified.")


  # Case and surrounding spaces are folded, as for the other method options (audit
  # 2026-11-02b C-11): "Viechtbauer" stopped every route that goes through here.
  smd_to_cor_raw <- smd_to_cor
  smd_to_cor <- .fold_option(smd_to_cor)
  if (!all(smd_to_cor %in% c("viechtbauer", "lipsey_cooper"))) {
    stop(paste0(
      "'",
      unique(smd_to_cor_raw[!smd_to_cor %in% c("viechtbauer", "lipsey_cooper")]),
      "' not in tolerated values for the 'smd_to_cor' argument.",
      " Possible inputs are: 'viechtbauer', 'lipsey_cooper'"
    ))
  }

  smd_var <- .normalize_smd_var(smd_var)
  if (length(smd_var) == 1) smd_var <- rep(smd_var, length(d))
  if (length(smd_var) != length(d)) stop("The length of the 'smd_var' argument is incorrectly specified.")
  use_LS <- smd_var == "LS"

  # ========= FLIP THE EFFECT SIZE ========== #
  d <- ifelse(reverse, -d, d)
  # ========= homogeneize sample sizes ========== #
  # n_sample with one arm determines the other; the balanced back-fill is for
  # n_sample ALONE (see .fill_arms(), shared with the user-input and linreg routes).
  .arms <- .fill_arms(n_exp, n_nexp, n_sample)
  n_exp <- .arms$n_exp; n_nexp <- .arms$n_nexp; n_sample <- .arms$n_sample

  df <- ifelse(adjusted,
    n_exp + n_nexp - 2 - n_cov_ancova,
    n_exp + n_nexp - 2
  )
  # An adjusted row whose ANCOVA has no residual df (q >= N - 2), or whose covariate
  # count was refused above, has nothing valid to report: d is blanked here rather than
  # left to ride out on the normal-quantile fallback the interval takes for an NA df
  # (a t from a model with zero residual df is not a statistic).
  bad_adj <- adjusted & (q_neg | (!is.na(df) & df <= 0))
  d[bad_adj] <- NA_real_
  d_se[bad_adj] <- NA_real_

  # ========= d_se ========= #
  # Large-sample default variance (only used for rows where d_se was not supplied).
  # The leading term is 1/n1 + 1/n2 (adjusted for the covariate multiple correlation
  # in the ANCOVA case). g_se = d_se * J holds in both conventions (see below), so the
  # only thing smd_var changes is the *default* d_se:
  #   LS2 (default): v_d = leading + d^2/(2N)                  -> v_g = cm^2 * v_d
  #   LS  (opt-in) : v_g = leading + g^2/(2N), v_d = v_g/cm^2  (g = d * J, metafor default)
  leading <- ifelse(adjusted,
    (n_exp + n_nexp) / (n_exp * n_nexp) * (1 - cov_outcome_r^2),
    (n_exp + n_nexp) / (n_exp * n_nexp)
  )
  if (any(use_LS)) {
    J_var <- suppressWarnings(.d_j(df))
    d_se_ls <- sqrt((leading + (d * J_var)^2 / (2 * (n_exp + n_nexp))) / J_var^2)
  } else {
    d_se_ls <- rep(NA_real_, length(d))
  }
  # Recorded before the default fills the gaps: the r/z conversion below has to tell a
  # standard error the caller supplied (which carries real design information) from one
  # this function invented (which carries none). vd_ls2 is that invented variance on the
  # LS2 convention, kept separately because the conversion needs it whichever convention
  # smd_var selected -- see the note on dat_r.
  d_se_supplied <- !is.na(d_se)
  # A caller that hands its own conversion variance (vd_cor, see .vd_for_cor()) has its own
  # d_se: where that d_se is NA but vd_cor is not (smd_var = "hedges_olkin" at one df, where
  # J does not exist), the two-group default below must not fill d_se, and the conversion
  # reads vd_cor (broad audit of 59f8bb0, hD-03).
  vd_given <- if (missing(vd_cor)) rep(FALSE, length(d)) else !is.na(vd_cor)
  vd_ls2 <- leading + d^2 / (2 * (n_exp + n_nexp))
  d_se <- ifelse(
    d_se_supplied | vd_given,
    d_se,
    ifelse(use_LS,
      d_se_ls,
      sqrt(vd_ls2)
    )
  )

  # with no sample size at all (or + logor_se only) df is NA; d and d_se are still
  # fully determined, so the interval is built on the normal quantile like the
  # logor / r / z intervals of the same row instead of being left NA
  # a non-positive df (n_sample = 2, an arm of one participant) has no t quantile: NA,
  # without the flood of "NaNs produced" warnings qt() raised (audit 2026-10-07)
  df_t <- ifelse(!is.na(df) & df > 0, df, NA_real_)
  .crit_d <- ifelse(is.na(df), qnorm(.975), qt(.975, df_t))
  d_ci_lo <- d - d_se * .crit_d
  d_ci_up <- d + d_se * .crit_d

  # ========= OR ========= #
  logor <- d * pi / sqrt(3)
  logor_se <- sqrt(d_se^2 * pi^2 / 3)
  logor_ci_lo <- logor - logor_se * qnorm(.975)
  logor_ci_up <- logor + logor_se * qnorm(.975)

  #######################################################
  # track non missing information for speedy conversion #
  #######################################################
  nn_miss <- which(!is.na(d) & !is.na(d_se) & !is.na(n_exp) & !is.na(n_nexp))

  g <- g_se <- g_ci_lo <- g_ci_up <-
    r <- r_se <- r_ci_lo <- r_ci_up <-
    z <- z_se <- z_ci_lo <- z_ci_up <- rep(NA, length(d))

  # ========= g ========= #
  J <- .d_j(df[nn_miss])
  g[nn_miss] <- d[nn_miss] * J
  g_se[nn_miss] <- sqrt(d_se[nn_miss]^2 * (J^2))
  g_ci_lo[nn_miss] <- g[nn_miss] - g_se[nn_miss] * qt(.975, df_t[nn_miss])
  g_ci_up[nn_miss] <- g[nn_miss] + g_se[nn_miss] * qt(.975, df_t[nn_miss])


  # ========= r/Z ========= #
  # .smd_to_cor() rescales Soper's closed-form biserial variance by vd / vd_crude, and
  # its vd_crude is the LS2 expression, so the ratio is exactly 1 on an ordinary crude
  # row only when vd is on that same convention. A supplied d_se carries precision the
  # closed form cannot know about (the ANCOVA (1 - R^2) shrink, the pre-post
  # 2(1 - r_pre_post) factor, the control-group df of a Glass row, a user-reported
  # standard error) and must pass through untouched. A defaulted one carries none, so it
  # is handed over on the LS2 convention: otherwise smd_var = "hedges_olkin" would leak
  # the pure estimator-convention factor 1/J^2 into r_se and z_se (11.6% of the variance
  # at N = 16, 5.5% at N = 30, 0.74% at N = 200), taking r_se off metafor's exact RBIS
  # variance and z_se^2 off the stabilised 1/(N - 1). Only what the conversion sees
  # changes; the returned d_se/g_se stay on whichever convention smd_var selected.
  # A route that builds its own d_se on the convention smd_var selected (the pre/post,
  # change and paired kernels, Glass's delta) hands its "borenstein" variance in vd_cor,
  # so that smd_var changes r_se and z_se there no more than on the endpoint routes
  # (QJ2 of the audit of 2026-11-15, jE-05).
  vd_sup <- d_se^2
  if (!missing(vd_cor)) vd_sup <- ifelse(is.na(vd_cor), vd_sup, vd_cor)
  dat_r <- data.frame(
    d = d, vd = ifelse(d_se_supplied | vd_given, vd_sup, vd_ls2),
    n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, n_cov_ancova = n_cov_ancova
  )

  # The conversion runs where its own variance exists, not only where d_se does: under
  # smd_var = "hedges_olkin" at one df the d_se of that convention is NA (no J) while the
  # "borenstein" variance the conversion reads is not, and r and z disappeared there while
  # the default kept them (broad audit of 59f8bb0, hD-03, QJ2). Everywhere else the two
  # index sets are the same.
  nn_cor <- which(!is.na(d) & !is.na(dat_r$vd) & !is.na(n_exp) & !is.na(n_nexp))
  if (length(nn_cor) != 0) {
    cor <- t(mapply(.smd_to_cor,
      d = dat_r$d[nn_cor],
      vd = dat_r$vd[nn_cor],
      n_exp = dat_r$n_exp[nn_cor],
      n_nexp = dat_r$n_nexp[nn_cor],
      smd_to_cor = dat_r$smd_to_cor[nn_cor],
      n_cov_ancova = dat_r$n_cov_ancova[nn_cor]
    ))

    r[nn_cor] <- cor[, 1]
    r_se[nn_cor] <- sqrt(cor[, 2])
    r_ci_lo[nn_cor] <- cor[, 3]
    r_ci_up[nn_cor] <- cor[, 4]
    z[nn_cor] <- cor[, 5]
    z_se[nn_cor] <- sqrt(cor[, 6])
    z_ci_lo[nn_cor] <- cor[, 7]
    z_ci_up[nn_cor] <- cor[, 8]
  }

  res <- data.frame(
    d, d_se, d_ci_lo, d_ci_up,
    g, g_se, g_ci_lo, g_ci_up,
    r, r_se, r_ci_lo, r_ci_up,
    z, z_se, z_ci_lo, z_ci_up,
    logor, logor_se, logor_ci_lo, logor_ci_up
  )
  # the quantiles of the d and g intervals built above (interface I-A6, .ci_crit_set())
  g_crit <- rep(NA_real_, length(d))
  g_crit[nn_miss] <- qt(.975, df_t[nn_miss])
  res <- .ci_crit_set(res, "d", .crit_d)
  res <- .ci_crit_set(res, "g", g_crit)

  return(res)
}
