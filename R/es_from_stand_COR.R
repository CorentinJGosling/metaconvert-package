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

# A conversion-method argument is read case- and space-blind (audit 2026-11-02b, C-11):
# 'Cooper' or ' mathur' stopped the route, and a whole convert_df() run with it. The
# routes of this file and of the binary family fold their method arguments with
# .fold_option() (R/internal_guards.R) before validating them.

#' Convert a Pearson's correlation coefficient to several effect size measures
#'
#' @param pearson_r a Pearson's correlation coefficient value
#' @param n_sample the total number of participants
#' @param sd_iv standard deviation of the independent variable (used only by
#'   `cor_to_smd = "mathur"`).
#' @param unit_increase_iv size of the increase in the independent variable that the
#'   Cohen's d describes, in the unit set by `unit_type` (used only by
#'   `cor_to_smd = "mathur"`; see Details).
#' @param unit_type unit of `unit_increase_iv`: `"raw_scale"` (default; raw units of the
#'   independent variable, also accepted as `"value"` or `"raw_data"`) or `"sd"`
#'   (standard deviations of the independent variable). Used only by
#'   `cor_to_smd = "mathur"`; any other value is an error.
#' @param n_exp number of participants in the experimental/exposed group
#' @param n_nexp number of participants in the non-experimental/non-exposed group
#' @param cor_to_smd formula used to convert the correlation into a standardized mean
#'   difference: `"viechtbauer"` (default), `"cooper"` or `"mathur"`. See Details.
#' @param reverse_pearson_r a logical value indicating whether the direction of the generated effect sizes should be flipped.
#'
#' @details
#' This function estimates the variance of a Pearson's correlation coefficient, and computes the Fisher's r-to-z
#' transformation.
#' Cohen's d (D), Hedges' g (G) are converted from the Pearson's r, and odds ratio (OR)
#' are converted from the Cohen's d.
#'
#' 1. Standard error and 95% CI of Pearson's r (Borenstein, 2009, formula 12.27):
#' \deqn{R\_se = \sqrt{\frac{(1 - pearson\_r^2)^2}{n\_sample - 1}}}
#' \deqn{R\_lo = tanh(Z\_ci\_lo)}
#' \deqn{R\_up = tanh(Z\_ci\_up)}
#' The confidence interval of r is the back-transformed Fisher's z interval (the
#' construction used by \code{cor.test()} and by 'metafor'), so it always lies within
#' \eqn{[-1, 1]}; a symmetric \eqn{r \pm t \times R\_se} interval does not at small n.
#'
#' 2. Fisher's z (Borenstein, 2009, formulas 12.28 and 12.29):
#' \deqn{Z = atanh(r)}
#' \deqn{Z\_se = \sqrt{\frac{1}{n\_sample - 3}}}
#' \deqn{Z\_ci\_lo = Z - qnorm(.975) * Z\_se}
#' \deqn{Z\_ci\_up = Z + qnorm(.975) * Z\_se}
#'
#' 3. Several approaches can be used to convert a correlation coefficient to a SMD.
#'
#' A. Mathur proposes to use this formula (Formula 1.2 in Mathur, \code{cor_to_smd = "mathur"}):
#' \deqn{increase = ifelse(unit\_type == "sd", unit\_increase\_iv * sd\_iv, unit\_increase\_iv)}
#' \deqn{d = \frac{r * increase}{sd\_iv * \sqrt{1 - r^2}}}
#' \deqn{d\_se = abs(d) * \sqrt{\frac{1}{r^2 * (n\_sample - 3)} + \frac{1}{2*(n\_sample - 1)}}}
#' The standard error is evaluated in an algebraically equivalent form that remains
#' finite at \eqn{r = 0}. At zero correlation its continuous limit is
#' \eqn{abs(increase/sd\_iv)/\sqrt{n\_sample - 3}}, so precision still depends on
#' the chosen exposure contrast.
#' The second term is the sampling variance of \code{sd_iv}. With \code{unit_type = "sd"},
#' \code{sd_iv} cancels from d, which no longer depends on it, and the term is omitted, as
#' Mathur & VanderWeele (2020) state for a standard deviation of X that is not estimated.
#' The resulting Cohen's d is the average increase in the dependent variable associated with an increase of x units in the independent variable (with x = \code{unit_increase_iv}).
#'
#' B. Viechtbauer proposes to use the delta method to derive a Cohen's d from a correlation coefficient (Viechtbauer, 2023, \code{cor_to_smd = "viechtbauer"}).
#' The correlation is read as a biserial correlation: the d returned is the standardized
#' difference between the two groups formed by splitting the independent variable at the
#' proportion \code{n_exp / (n_exp + n_nexp)} (at its median when only \code{n_sample} is
#' known). A point-biserial correlation, computed with a variable that is itself binary,
#' should be entered in \code{pt_bis_r} instead: read as a biserial correlation it gives a d
#' that is too small, the more so as the two groups differ in size.
#'
#' C. Borenstein (2009, formulas 12.38 and 12.39) converts a point-biserial correlation
#' to Cohen's d with the fixed per-2-SD transformation (\code{cor_to_smd = "cooper"}).
#' Unlike the \code{"mathur"} option, this branch does not use \code{unit_increase_iv},
#' \code{unit_type} or \code{sd_iv}; it always returns the standardized mean difference
#' between two groups lying two predictor standard deviations apart:
#' \deqn{d = \frac{2 * r}{\sqrt{1 - r^2}}}
#' \deqn{d\_se = \sqrt{\frac{4 * R\_se^2}{(1 - r^2)^3}}}
#' where \eqn{R\_se} is the standard error of the correlation. It therefore coincides
#' with the \code{cor_to_smd = "mathur"} result only in the special case
#' \code{unit_type = "sd"} and \code{unit_increase_iv = 2}.
#'
#' To know how the Cohen's d value is converted to other effect measures (G/OR), see details of the \code{\link{es_from_cohen_d}} function.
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
#' A data frame with one row per input value. Each effect size measure listed below
#' comes as four columns: the estimate, its standard error (`_se`) and the bounds of its
#' 95% confidence interval (`_ci_lo`, `_ci_up`). Ratio measures are on the log scale
#' (for example `logor`, `logrr`). The column `info_used` names the input that was used.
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
es_from_pearson_r <- function(pearson_r, sd_iv, n_sample,
                              n_exp, n_nexp, cor_to_smd = "viechtbauer",
                              unit_increase_iv, unit_type = "raw_scale", reverse_pearson_r) {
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
  reverse_pearson_r[is.na(reverse_pearson_r)] <- FALSE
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
  return(es)
}

#' Convert a Fisher's z (r-to-z transformation) to several effect size measures
#'
#' @param fisher_z a Fisher's r-to-z transformed correlation coefficient
#' @param n_sample the total number of participants
#' @param sd_iv standard deviation of the independent variable (used only by
#'   `cor_to_smd = "mathur"`).
#' @param unit_increase_iv size of the increase in the independent variable that the
#'   Cohen's d describes, in the unit set by `unit_type` (used only by
#'   `cor_to_smd = "mathur"`; see [es_from_pearson_r()]).
#' @param unit_type unit of `unit_increase_iv`: `"raw_scale"` (default; raw units of the
#'   independent variable, also accepted as `"value"` or `"raw_data"`) or `"sd"`
#'   (standard deviations of the independent variable). Used only by
#'   `cor_to_smd = "mathur"`; any other value is an error.
#' @param reverse_fisher_z a logical value indicating whether the direction of the generated effect sizes should be flipped.
#' @param n_exp number of participants in the experimental/exposed group
#' @param n_nexp number of participants in the non-experimental/non-exposed group
#' @param cor_to_smd formula used to convert the correlation into a standardized mean
#'   difference: `"viechtbauer"` (default), `"cooper"` or `"mathur"`. See
#'   [es_from_pearson_r()].
#'
#' @details
#' This function estimates the standard error of the Fisher's z and performs the z-to-r Fisher's transformation.
#'
#' Last, it converts this r value into a Cohen's d and OR (see details in \code{\link{es_from_pearson_r}()}).
#'
#'
#' @export es_from_fisher_z
#'
#' @references
#' Cooper, H., Hedges, L.V., & Valentine, J.C. (Eds.). (2019). The handbook of research synthesis and meta-analysis. Russell Sage Foundation.
#'
#' Mathur, M. B., & VanderWeele, T. J. (2020). A Simple, Interpretable Conversion from Pearson's Correlation to Cohen's d for Continuous Exposures. Epidemiology (Cambridge, Mass.), 31(2), e16-e18. https://doi.org/10.1097/EDE.0000000000001105
#'
#' Viechtbauer W (2010). "Conducting meta-analyses in R with the metafor package." Journal of Statistical Software, 36(3), 1-48. doi:10.18637/jss.v036.i03.
#'
#' @md
#'
#' @return
#' A data frame with one row per input value. Each effect size measure listed below
#' comes as four columns: the estimate, its standard error (`_se`) and the bounds of its
#' 95% confidence interval (`_ci_lo`, `_ci_up`). Ratio measures are on the log scale
#' (for example `logor`, `logrr`). The column `info_used` names the input that was used.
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
es_from_fisher_z <- function(fisher_z, n_sample, unit_type = "raw_scale",
                             n_exp, n_nexp, cor_to_smd = "viechtbauer",
                             sd_iv, unit_increase_iv, reverse_fisher_z) {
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
  reverse_fisher_z[is.na(reverse_fisher_z)] <- FALSE
  if (missing(n_exp)) {
    n_exp <- rep(NA, length(fisher_z))
  }
  if (missing(n_nexp)) {
    n_nexp <- rep(NA, length(fisher_z))
  }
  if (missing(n_sample)) {
    n_sample <- rep(NA, length(fisher_z))
  }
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
  return(es)
}
