# ---- unit_type: the declared default has to reach the mathur route ---------
#
# The seven routes that take `unit_type` all declare "raw_scale" in their signature
# and then used to overwrite it with NA under missing(). The mathur eligibility gate
# below requires `!is.na(unit_type)`, so a caller relying on the documented default
# was dropped from the conversion and got NA for d/g/OR rather than the raw-units
# result the help page promises. Recycling the formal repairs the direct call.
#
# Reading NA as raw units repairs the convert_df() path as well: there
# .validate_unit_type(column = TRUE) neutralises an unrecognised cell such as "SD" to
# NA while warning that "Those rows are treated as raw units", and that promise is
# only kept if an NA cell is estimated rather than dropped. It is also the reading
# the rest of the design already takes -- NA has always been the internal "not
# supplied" value, and every non-"sd" value means raw units.
#
# Belongs beside .validate_unit_type() in R/internal_guards.R.
.unit_type_or_raw <- function(unit_type, n) {
  unit_type <- rep(unit_type, length.out = n)
  # Case and spaces folded first (maintainer, 2026-11-02, Q3): 'SD' or ' sd' was an
  # unreadable value read as raw units, a Mathur d divided by sd_iv (audit 2026-11-02b,
  # C-11).
  unit_type <- tolower(trimws(as.character(unit_type)))
  .validate_unit_type(unit_type)
  ifelse(is.na(unit_type), "raw_scale", unit_type)
}

# sd_iv and unit_increase_iv enter the Cohen's d of the mathur formula only. On the rows of a
# correlation converted by another formula, a value given in either is not used, and one
# warning says so, naming the rows by their position (audit 2026-11-15, jH-08: with sd_iv as
# the second argument, es_from_pearson_r(r, n) read n as sd_iv and dropped it without a word).
# `cor_to_smd` is the folded option, of length 1 or one per row.
.warn_unread_mathur_inputs <- function(r, cor_to_smd, sd_iv, unit_increase_iv) {
  n <- length(r)
  if (n == 0L || !length(cor_to_smd) %in% c(1L, n)) return(invisible(NULL))
  other <- !is.na(r) & !rep_len(cor_to_smd, n) %in% "mathur"
  given_sd <- other & !is.na(rep_len(sd_iv, n))
  given_u <- other & !is.na(rep_len(unit_increase_iv, n))
  rows <- which(given_sd | given_u)
  if (!length(rows)) return(invisible(NULL))
  args <- c(if (any(given_sd)) "'sd_iv'", if (any(given_u)) "'unit_increase_iv'")
  .mcv_row_warning(rows, function(rows) {
    several <- length(rows) > 1L || length(args) > 1L
    paste0(paste(args, collapse = " and "), if (length(args) > 1L) " are" else " is",
           " read only under cor_to_smd = \"mathur\", so the ",
           if (several) "values" else "value", " given on ", .fit_rows_txt(rows),
           if (several) " are" else " is", " not used")
  })
  invisible(NULL)
}

# A conversion-method argument is read case- and space-blind (audit 2026-11-02b, C-11):
# 'Cooper' or ' mathur' stopped the route, and a whole convert_df() run with it. The
# routes of this file and of the binary family fold their method arguments with
# .fold_option() (R/internal_guards.R) before validating them.

#' Convert a Pearson correlation coefficient
#'
#' Computes the standard error of a Pearson correlation and its Fisher's z, then converts
#' the correlation into a Cohen's d, a Hedges' g and an odds ratio
#'
#' @param pearson_r Value of the Pearson correlation
#' @param n_sample Total number of participants
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param cor_to_smd Formula that converts a correlation into a standardized mean
#'   difference, `"viechtbauer"` (the default), `"cooper"` or `"mathur"` (see Details)
#' @param sd_iv SD of the independent variable, used only by `cor_to_smd = "mathur"`. A
#'   value given under another formula is ignored (with a warning)
#' @param unit_increase_iv Increase in the independent variable that Cohen's d describes, in
#'   the unit set by `unit_type`. It is used only by `cor_to_smd = "mathur"` (see Details),
#'   and a value given under another formula is ignored (with a warning)
#' @param unit_type Unit of `unit_increase_iv`, `"raw_scale"` (the default, also `"value"`
#'   or `"raw_data"`) for the raw units of the independent variable or `"sd"` for its SDs.
#'   It is used only by `cor_to_smd = "mathur"`, and any other value is an error
#' @param reverse_pearson_r If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function computes the standard error of the Pearson correlation (R) and its Fisher's
#' z (Z). The Cohen's d (D) and the Hedges' g (G) are converted from the correlation, and
#' the odds ratio (OR) from the Cohen's d as in [es_from_cohen_d()].
#'
#' ## Correlation and Fisher's z
#' The standard error of r is that of Borenstein (2009, formula 12.27), and Fisher's z
#' follows his formulas 12.28 and 12.29
#' \deqn{r\_se = \sqrt{\frac{(1 - r^2)^2}{n\_sample - 1}}}
#' \deqn{z = atanh(r)}
#' \deqn{z\_se = \sqrt{\frac{1}{n\_sample - 3}}}
#'
#' The interval of r is the back-transformed interval of Fisher's z, as in `cor.test()` and
#' metafor, so it always lies between -1 and 1.
#'
#' ## `cor_to_smd = "viechtbauer"` (the default)
#' The correlation is taken as a biserial correlation, and the delta method gives the Cohen's
#' d (Viechtbauer, 2023). This d is the standardized difference between the two groups
#' formed by splitting the independent variable at the proportion `n_exp / (n_exp + n_nexp)`,
#' or at its median when only `n_sample` is known.
#'
#' A point-biserial correlation, computed with a variable that is itself binary, goes in
#' `pt_bis_r` instead. Taken as a biserial correlation, it gives a d that is too small, the
#' more so as the two groups differ in size.
#'
#' ## `cor_to_smd = "cooper"`
#' Formulas 12.38 and 12.39 of Borenstein (2009) take the correlation as a point-biserial
#' one. The d returned is the standardized difference between two groups that lie two SDs
#' of the independent variable apart
#' \deqn{d = \frac{2 * r}{\sqrt{1 - r^2}}}
#' \deqn{d\_se = \sqrt{\frac{4 * r\_se^2}{(1 - r^2)^3}}}
#'
#' This formula does not use `unit_increase_iv`, `unit_type` or `sd_iv`. Its d equals that
#' of `"mathur"` only with `unit_type = "sd"` and `unit_increase_iv = 2`.
#'
#' The two standard errors then differ a little, because `"cooper"` starts from the variance
#' of r, on n - 1, and `"mathur"` from that of Fisher's z, on n - 3
#'
#' ## `cor_to_smd = "mathur"`
#' Formula 1.2 of Mathur and VanderWeele (2020) gives the average increase in the dependent
#' variable for an increase of `unit_increase_iv` in the independent variable
#' \deqn{increase = ifelse(unit\_type == "sd", unit\_increase\_iv * sd\_iv, unit\_increase\_iv)}
#' \deqn{d = \frac{r * increase}{sd\_iv * \sqrt{1 - r^2}}}
#' \deqn{d\_se = abs(d) * \sqrt{\frac{1}{r^2 * (n\_sample - 3)} + \frac{1}{2*(n\_sample - 1)}}}
#'
#' The standard error is computed in an equivalent form that stays finite at r = 0, where it
#' equals \eqn{abs(increase/sd\_iv)/\sqrt{n\_sample - 3}}. Its second term is the sampling
#' variance of `sd_iv`.
#'
#' With `unit_type = "sd"`, `sd_iv` cancels from d and the second term is omitted, as
#' Mathur and VanderWeele (2020) state for an SD of the independent variable that is not
#' estimated.
#'
#' @export es_from_pearson_r
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
#'
#' Mathur, M. B., & VanderWeele, T. J. (2020). A Simple, Interpretable Conversion from Pearson's Correlation to Cohen's d for Continuous Exposures. Epidemiology (Cambridge, Mass.), 31(2), e16-e18. https://doi.org/10.1097/EDE.0000000000001105
#'
#' Viechtbauer W (2010). "Conducting meta-analyses in R with the metafor package." Journal of Statistical Software, 36(3), 1-48. doi:10.18637/jss.v036.i03.
#'
#' Viechtbauer (2023). Accessed at https://wviechtb.github.io/metafor/reference/conv.delta.html.
#'
#' @return
#' A data frame with one row per input value. Each measure listed below has four columns
#' for the estimate, its standard error (`_se`) and the bounds of its 95% confidence
#' interval (`_ci_lo`, `_ci_up`).
#'
#' Ratio measures are on the log scale, such as `logor`. The column `info_used` says which
#' input was used.
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab R + Z\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab D + G + OR\cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Pearson's r or Fisher's z'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @md
#'
#' @examples
#' es_from_pearson_r(
#'   pearson_r = .51, sd_iv = 0.24, n_sample = 214,
#'   unit_increase_iv = 1, unit_type = "sd", cor_to_smd = "mathur"
#' )
es_from_pearson_r <- function(pearson_r, n_sample, n_exp, n_nexp,
                              cor_to_smd = "viechtbauer", sd_iv, unit_increase_iv,
                              unit_type = "raw_scale", reverse_pearson_r) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("pearson_r", "n_sample", "n_exp", "n_nexp", "sd_iv",
                        "unit_increase_iv"), environment(), "es_from_pearson_r")) {
    return(.route_empty(sys.function(), environment()))
  }
  # n_sample is the second argument and the formals follow the order of es_from_fisher_z() and
  # es_from_spearman_rho()
  # (maintainer, QJ15, audit 2026-11-15, jH-08): with sd_iv second, es_from_pearson_r(r, n)
  # read the sample size as sd_iv and returned r and z without a standard error, silently.
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # A scalar r beside vector arm sizes gave every row row 1's n_sample through the
  # length-1 ifelse() below, hence row 1's SE (2026-11-02).
  .recycle_present_args(c("pearson_r", "sd_iv", "n_sample", "n_exp", "n_nexp",
                        "unit_increase_iv", "unit_type", "reverse_pearson_r"),
                        environment(), "es_from_pearson_r")
  if (missing(reverse_pearson_r)) {
    reverse_pearson_r <- rep(FALSE, length(pearson_r))
  }
  reverse_pearson_r <- .read_flag_argument(reverse_pearson_r, "reverse_pearson_r", "es_from_pearson_r")
  if (length(reverse_pearson_r) == 1) reverse_pearson_r = c(rep(reverse_pearson_r, length(pearson_r)))
  if (length(reverse_pearson_r) != length(pearson_r)) stop("The length of the 'reverse_pearson_r' argument is incorrectly specified.")

  if (missing(n_exp)) {
    n_exp <- rep(NA, length(pearson_r))
  }
  if (missing(n_nexp)) {
    n_nexp <- rep(NA, length(pearson_r))
  }
  if (missing(n_sample)) {
    n_sample <- rep(NA, length(pearson_r))
  }
  # a group larger than n_sample gives no estimate (tB-03, .arm_above_total(), internal_guards.R)
  arm_big <- .arm_above_total(n_exp, n_nexp, n_sample, "es_from_pearson_r", names(formals(sys.function())))
  n_sample[arm_big] <- NA_real_
  if (missing(sd_iv)) {
    sd_iv <- rep(NA, length(pearson_r))
  }
  if (missing(unit_increase_iv)) {
    unit_increase_iv <- rep(NA, length(pearson_r))
  }
  unit_type <- .unit_type_or_raw(unit_type, length(pearson_r))
  cor_to_smd <- .fold_option(cor_to_smd)

  if (!all(cor_to_smd %in% c("cooper", "mathur", "viechtbauer"))) {
    stop(paste0("'",
                unique(cor_to_smd[!cor_to_smd %in% c("cooper", "mathur", "viechtbauer")]),
                "' not in tolerated values for the 'cor_to_smd' argument. Possible inputs are: 'cooper', 'mathur', 'viechtbauer'"))
  }

  # sd_iv and unit_increase_iv are read by the mathur formula only. A value given beside
  # another formula is said to be unused rather than dropped in silence (maintainer, QJ15,
  # audit 2026-11-15, jH-08). Rows are named by their position, so that a caller working on
  # a subset re-signals the warning on its own rows (.mcv_remap_rows()).
  .warn_unread_mathur_inputs(pearson_r, cor_to_smd, sd_iv, unit_increase_iv)

  # pearson_r = dat$pearson_r; sd_iv = unit_increase_iv = rep(NA, length(pearson_r))#dat$sd_iv;
  # n_sample = dat$n_sample;
  # n_exp = dat$n_exp; n_nexp = dat$n_nexp; cor_to_smd = "viechtbauer";
  # unit_type = "raw_scale"; reverse_pearson_r = rep(FALSE, length(pearson_r))

  # n_sample with ONE arm determines the other. This must come BEFORE the
  # *_supplied pair below, or the recovered arm never reaches transf.rtod() and the
  # design is still inverted at 50/50: n_sample = 100 with n_exp = 20 used to be
  # treated as 50/50 with df = 78 (d 7% low at that split), a different answer from
  # the same design entered as n_exp = 20, n_nexp = 80.
  n_nexp <- ifelse(is.na(n_nexp) & !is.na(n_sample) & !is.na(n_exp), n_sample - n_exp, n_nexp)
  n_exp  <- ifelse(is.na(n_exp)  & !is.na(n_sample) & !is.na(n_nexp), n_sample - n_nexp, n_exp)

  # Arm sizes the user actually supplied (or that n_sample determined), kept apart
  # from the n_sample / 2 back-fill below: the viechtbauer r -> d map (transf.rtod)
  # reads them so that an unbalanced design is inverted at its own split rather than
  # at 50/50 (see .rtod_delta()). The back-fill now applies only when n_sample ALONE
  # is known, where 50/50 is the only available assumption.
  n_exp_supplied <- ifelse(!is.na(n_exp) & !is.na(n_nexp), n_exp, NA_real_)
  n_nexp_supplied <- ifelse(!is.na(n_exp) & !is.na(n_nexp), n_nexp, NA_real_)

  # no total from an arm of 0 or fewer (audit 2026-11-06, nA-05), see .total_from_arms()
  n_sample <- .total_from_arms(n_sample, n_exp, n_nexp)
  n_exp <- ifelse(is.na(n_exp), n_sample / 2, n_exp)
  n_nexp <- ifelse(is.na(n_nexp), n_sample / 2, n_nexp)

  r <- ifelse(reverse_pearson_r, -pearson_r, pearson_r)
  # A value beyond +-1 is not a correlation: it is missing (the rule of C-05 for a user
  # r, and of es_from_pt_bis_r()). It used to be kept in the r column without a standard
  # error (audit 2026-11-07, mM-04). A correlation of exactly +-1 is kept, see below.
  r[!is.na(r) & abs(r) > 1] <- NA_real_
  r_se <- sqrt((1 - r^2)^2 / (n_sample - 1))
  # A correlation of exactly +-1 has no sampling variance on any scale (r_se = 0, z
  # infinite), and with n_sample <= 3 the Fisher-z variance 1/(n - 3) is undefined.
  # Such rows reached summary() with se = 0 (an infinite weight) or a NaN interval
  # (audit 2026-10-07). The correlation is kept, without a standard error, as the
  # point-biserial and tetrachoric routes already do.
  r_unusable <- !is.na(r) & (abs(r) >= 1 | (!is.na(n_sample) & n_sample <= 3))
  r_se[r_unusable] <- NA_real_

  dat_cor <- data.frame(
    r = ifelse(r_unusable, NA_real_, r), r_se = r_se,
    sd_iv = sd_iv, n_sample = n_sample,
    n_exp = n_exp_supplied, n_nexp = n_nexp_supplied,
    unit_increase_iv = unit_increase_iv,
    unit_type = unit_type,
    cor_to_smd = cor_to_smd
  )

  # Under unit_type = "sd" sd_iv cancels from d and its SE, so it is not required there
  # (audit 2026-11-02b, C-09): a row with r, n and a contrast in SDs of X gave no d.
  nn_miss <- with(dat_cor, which(
    (cor_to_smd == "mathur" & !is.na(r) & (!is.na(sd_iv) | unit_type %in% "sd") &
      !is.na(n_sample) & !is.na(unit_increase_iv) & !is.na(unit_type)) |
      (cor_to_smd == "cooper" & !is.na(r) & !is.na(r_se)) |
      (cor_to_smd == "viechtbauer" & !is.na(r) & !is.na(r_se) & !is.na(n_sample))
  ))

  es <- data.frame(
    d = rep(NA, nrow(dat_cor)),
    d_se = rep(NA, nrow(dat_cor))
  )

  if (length(nn_miss) != 0) {
    res_d <- .cor_to_smd_vec(
      r = dat_cor$r[nn_miss],
      r_se = dat_cor$r_se[nn_miss],
      n_sample = dat_cor$n_sample[nn_miss],
      sd_iv = dat_cor$sd_iv[nn_miss],
      unit_increase_iv = dat_cor$unit_increase_iv[nn_miss],
      unit_type = dat_cor$unit_type[nn_miss],
      cor_to_smd = dat_cor$cor_to_smd[nn_miss],
      n_exp = dat_cor$n_exp[nn_miss], n_nexp = dat_cor$n_nexp[nn_miss]
    )

    es$d[nn_miss] <- unlist(res_d[, 1])
    es$d_se[nn_miss] <- unlist(res_d[, 2])
  }

  es <- .es_from_d(d = es$d, d_se = es$d_se, n_exp = n_exp, n_nexp = n_nexp, n_sample = n_sample)

  es$r <- r
  es$r_se <- r_se

  es$z <- ifelse(!is.na(r) & abs(r) >= 1, NA_real_, atanh(r))
  # no SE beside a missing z (an r above 1 in absolute value is set to NA above, mM-04)
  es$z_se <- ifelse(r_unusable | is.na(r), NA_real_, sqrt(1 / (n_sample - 3)))
  es$z_ci_lo <- es$z - qnorm(.975) * es$z_se
  es$z_ci_up <- es$z + qnorm(.975) * es$z_se

  # The r interval is the back-transformed Fisher-z interval, tanh(z +/- 1.96 z_se),
  # the construction of cor.test(), metafor (measure = "ZCOR" + transf.ztor) and CMA.
  # The former r +/- qt(.975, n - 2) r_se escaped the parameter space at small n
  # (r = -0.226, n = 5 gave [-1.736, 1.284]; r = 0.85, n = 8 gave [0.593, 1.107]) and
  # disagreed with the other correlation routes (the 2x2 tetrachoric, the OR
  # conversions and the default smd_to_cor branch already back-transform).
  es$r_ci_lo <- tanh(es$z_ci_lo)
  es$r_ci_up <- tanh(es$z_ci_up)

  es$info_used <- "pearson_r"
  es <- .blank_route_rows(es, arm_big)
  return(es)
}

#' Convert a Fisher's z
#'
#' Computes the standard error of a Fisher's z and the correlation it implies, then converts
#' this correlation as [es_from_pearson_r()] does
#'
#' @param fisher_z Fisher's z of a correlation
#' @param n_sample Total number of participants
#' @param sd_iv SD of the independent variable, used only by `cor_to_smd = "mathur"`. A
#'   value given under another formula is ignored (with a warning)
#' @param unit_increase_iv Increase in the independent variable that Cohen's d describes, in
#'   the unit set by `unit_type`. It is used only by `cor_to_smd = "mathur"` (see
#'   [es_from_pearson_r()]), and a value given under another formula is ignored (with a
#'   warning)
#' @param unit_type Unit of `unit_increase_iv`, `"raw_scale"` (the default, also `"value"`
#'   or `"raw_data"`) for the raw units of the independent variable or `"sd"` for its SDs.
#'   It is used only by `cor_to_smd = "mathur"`, and any other value is an error
#' @param reverse_fisher_z If `TRUE`, the direction of the effect sizes is reversed
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param cor_to_smd Formula that converts a correlation into a standardized mean
#'   difference, `"viechtbauer"` (the default), `"cooper"` or `"mathur"` (see
#'   [es_from_pearson_r()])
#'
#' @details
#' The function computes the standard error of the Fisher's z and the correlation it
#' implies, \eqn{r = \tanh(z)}. It then converts the correlation into a Cohen's d, a Hedges'
#' g and an odds ratio as [es_from_pearson_r()] does.
#'
#' @export es_from_fisher_z
#'
#' @md
#'
#' @return
#' A data frame with one row per input value. Each measure listed below has four columns
#' for the estimate, its standard error (`_se`) and the bounds of its 95% confidence
#' interval (`_ci_lo`, `_ci_up`).
#'
#' Ratio measures are on the log scale, such as `logor`. The column `info_used` says which
#' input was used.
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab R + Z\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab D + G + OR\cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Pearson's r or Fisher's z'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @examples
#' es_from_fisher_z(fisher_z = .21, n_sample = 44)
es_from_fisher_z <- function(fisher_z, n_sample, n_exp, n_nexp,
                             cor_to_smd = "viechtbauer", sd_iv, unit_increase_iv,
                             unit_type = "raw_scale", reverse_fisher_z) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("fisher_z", "n_sample", "n_exp", "n_nexp", "sd_iv",
                        "unit_increase_iv"), environment(), "es_from_fisher_z")) {
    return(.route_empty(sys.function(), environment()))
  }
  # the order of es_from_pearson_r() and es_from_spearman_rho() (maintainer, QH4 of the broad
  # audit of 59f8bb0, hD-04): with unit_type third, es_from_fisher_z(z, n, n_exp, n_nexp) stopped
  # on the check of unit_type where its two sister routes read the two groups
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  .recycle_present_args(c("fisher_z", "n_sample", "unit_type", "n_exp", "n_nexp",
                        "sd_iv", "unit_increase_iv", "reverse_fisher_z"),
                        environment(), "es_from_fisher_z")
  if (missing(reverse_fisher_z)) {
    reverse_fisher_z <- rep(FALSE, length(fisher_z))
  }
  reverse_fisher_z <- .read_flag_argument(reverse_fisher_z, "reverse_fisher_z", "es_from_fisher_z")
  if (missing(n_exp)) {
    n_exp <- rep(NA, length(fisher_z))
  }
  if (missing(n_nexp)) {
    n_nexp <- rep(NA, length(fisher_z))
  }
  if (missing(n_sample)) {
    n_sample <- rep(NA, length(fisher_z))
  }
  # a group larger than n_sample gives no estimate (tB-03, .arm_above_total(), internal_guards.R)
  arm_big <- .arm_above_total(n_exp, n_nexp, n_sample, "es_from_fisher_z", names(formals(sys.function())))
  n_sample[arm_big] <- NA_real_
  if (missing(sd_iv)) {
    sd_iv <- rep(NA, length(fisher_z))
  }
  if (missing(unit_increase_iv)) {
    unit_increase_iv <- rep(NA, length(fisher_z))
  }
  unit_type <- .unit_type_or_raw(unit_type, length(fisher_z))
  r <- tanh(fisher_z)

  es <- es_from_pearson_r(
    pearson_r = r, sd_iv = sd_iv, n_sample = n_sample,
    n_exp = n_exp, n_nexp = n_nexp, cor_to_smd = cor_to_smd,
    unit_increase_iv = unit_increase_iv, unit_type = unit_type,
    reverse_pearson_r = reverse_fisher_z
  )

  es$info_used <- "fisher_z"
  es <- .blank_route_rows(es, arm_big)
  return(es)
}
