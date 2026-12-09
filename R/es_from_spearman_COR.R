#' Convert a Spearman rank correlation
#'
#' Converts a Spearman rank correlation into an approximate Pearson correlation (Rupinski and
#' Dunlap, 1996), then into a Fisher's z, a Cohen's d, a Hedges' g and an odds ratio as
#' [es_from_pearson_r()] does.
#'
#' @param spearman_r Value of the Spearman rank correlation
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
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param cor_to_smd Formula that converts the derived Pearson correlation into a
#'   standardized mean difference, `"viechtbauer"` (the default), `"cooper"` or `"mathur"`
#'   (see [es_from_pearson_r()])
#' @param reverse_spearman_r If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The approximate Pearson correlation is that of Rupinski and Dunlap (1996)
#' \deqn{r_p = 2 \sin(\pi / 6 \times r_s)}
#'
#' ## Standard errors
#' The standard error of \eqn{r_p} comes from the delta method. Under bivariate normality the
#' variance of a Spearman rho carries a factor \eqn{(1 + r_s^2 / 2)} that the Pearson variance
#' lacks (Bonett and Wright, 2000), and without it the standard error would be too small
#' \deqn{r_p\_se = \sqrt{\left(\frac{\pi}{3} \cos\left(\frac{\pi}{6} r_s\right)\right)^2 \times \left(1 + \frac{r_s^2}{2}\right)\frac{(1 - r_s^2)^2}{n - 1}}}{r_p_se = sqrt((pi/3 cos(pi/6 r_s))^2 (1 + r_s^2/2) (1 - r_s^2)^2/(n - 1))}
#'
#' Bonett and Wright (2000) give the variance \eqn{(1 + r_s^2 / 2) / (n - 3)} for the
#' Fisher's z of a Spearman rho. The delta method carries this variance over to the Fisher's
#' z of \eqn{r_p}
#' \deqn{z\_se = \frac{\pi}{3} \cos\left(\frac{\pi}{6} r_s\right) \frac{1 - r_s^2}{1 - r_p^2} \sqrt{\frac{1 + r_s^2 / 2}{n - 3}}}{z_se = (pi/3) cos(pi/6 r_s) (1 - r_s^2)/(1 - r_p^2) sqrt((1 + r_s^2/2)/(n - 3))}
#'
#' As for a Pearson correlation, the r scale uses \eqn{n - 1} and the z scale \eqn{n - 3}.
#' The interval of r is the back-transformed interval of z.
#'
#' ## Conversion to a Cohen's d
#' Under `cor_to_smd = "viechtbauer"` or `"cooper"`, the standard errors of d and g are
#' proportional to that of r, so the delta-method standard error of r carries over to d, g
#' and the odds ratio.
#'
#' Under `cor_to_smd = "mathur"`, the variance of Fisher's z in the formula, \eqn{1/(n - 3)}
#' for a Pearson correlation, is replaced by the square of `z_se` above
#'
#' @export es_from_spearman_rho
#'
#' @references
#' Rupinski, M. T., & Dunlap, W. P. (1996). Approximating Pearson product-moment correlations from
#' Kendall's tau and Spearman's rho. Educational and Psychological Measurement, 56(3), 419-429.
#'
#' Bonett, D. G., & Wright, T. A. (2000). Sample size requirements for estimating Pearson, Kendall
#' and Spearman correlations. Psychometrika, 65(1), 23-28.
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
#' es_from_spearman_rho(
#'   spearman_r = .55, n_sample = 100
#' )
es_from_spearman_rho <- function(spearman_r, n_sample,
                                 n_exp, n_nexp, cor_to_smd = "viechtbauer",
                                 sd_iv, unit_increase_iv, unit_type = "raw_scale",
                                 reverse_spearman_r) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("spearman_r", "n_sample", "n_exp", "n_nexp", "sd_iv",
                        "unit_increase_iv"), environment(), "es_from_spearman_rho")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # A scalar rho beside vector arm sizes gave every row row 1's n_sample through the
  # length-1 ifelse() below, hence row 1's SE (2026-11-02).
  .recycle_present_args(c("spearman_r", "n_sample", "n_exp", "n_nexp", "sd_iv",
                        "unit_increase_iv", "unit_type", "reverse_spearman_r"),
                        environment(), "es_from_spearman_rho")
  if (missing(reverse_spearman_r)) {
    reverse_spearman_r <- rep(FALSE, length(spearman_r))
  }
  reverse_spearman_r <- .read_flag_argument(reverse_spearman_r, "reverse_spearman_r", "es_from_spearman_rho")
  if (length(reverse_spearman_r) == 1) reverse_spearman_r = c(rep(reverse_spearman_r, length(spearman_r)))
  if (length(reverse_spearman_r) != length(spearman_r)) stop("The length of the 'reverse_spearman_r' argument is incorrectly specified.")

  if (missing(n_exp)) {
    n_exp <- rep(NA, length(spearman_r))
  }
  if (missing(n_nexp)) {
    n_nexp <- rep(NA, length(spearman_r))
  }
  if (missing(n_sample)) {
    n_sample <- rep(NA, length(spearman_r))
  }
  # a group larger than n_sample gives no estimate (tB-03, .arm_above_total(), internal_guards.R)
  arm_big <- .arm_above_total(n_exp, n_nexp, n_sample, "es_from_spearman_rho", names(formals(sys.function())))
  n_sample[arm_big] <- NA_real_
  if (missing(sd_iv)) {
    sd_iv <- rep(NA, length(spearman_r))
  }
  if (missing(unit_increase_iv)) {
    unit_increase_iv <- rep(NA, length(spearman_r))
  }
  unit_type <- .unit_type_or_raw(unit_type, length(spearman_r))
  # folded here too: the SE rescaling below reads cor_to_smd itself (C-11)
  cor_to_smd <- .fold_option(cor_to_smd)

  # Mirror the sample-size fallback es_from_pearson_r applies internally, so a
  # direct call supplying only n_exp/n_nexp gets the same delta-method r/z SEs
  # (and corrected d/g/OR SEs) as the equivalent n_sample call, instead of NA
  # r_se/z_se next to uncorrected SMD SEs.
  # an arm of 0 or fewer gives no total (audit 2026-11-06, nA-05), see .total_from_arms()
  n_sample <- .total_from_arms(n_sample, n_exp, n_nexp)

  # Rupinski & Dunlap (1996). A Spearman rho of exactly +-1 maps to +-1, which
  # 2 * sin(pi / 6) misses by one ulp (0.9999999999999999): the boundary then went
  # through as an ordinary value, with z = 18.7 and a zero SE (audit 2026-10-07).
  # A rho beyond +-1 is not a correlation and is missing, as in es_from_pearson_r(): it
  # was mapped to +-1 and kept in the r column (audit 2026-11-07, mM-04).
  r <- ifelse(!is.na(spearman_r) & abs(spearman_r) > 1, NA_real_,
              ifelse(!is.na(spearman_r) & abs(spearman_r) >= 1, sign(spearman_r),
                     2 * sin(pi / 6 * spearman_r)))

  es <- es_from_pearson_r(
    pearson_r = r, sd_iv = sd_iv, n_sample = n_sample,
    n_exp = n_exp, n_nexp = n_nexp, cor_to_smd = cor_to_smd,
    unit_increase_iv = unit_increase_iv, unit_type = unit_type,
    reverse_pearson_r = reverse_spearman_r
  )

  # SE of the converted Pearson r_p via the delta method on the Spearman -> Pearson
  # transform r_p = 2*sin(pi/6*r_s):  d r_p / d r_s = (pi/3)*cos(pi/6*r_s).
  # The sampling variance of the Spearman rho under bivariate normality carries an
  # extra (1 + r_s^2/2) factor relative to the Pearson variance (Bonett & Wright,
  # 2000); using the plain Pearson form would understate the SE (increasingly so
  # for strong correlations).
  r_applied <- ifelse(reverse_spearman_r, -spearman_r, spearman_r)
  deriv <- (pi / 3) * cos(pi / 6 * r_applied)
  var_spearman <- (1 + r_applied^2 / 2) * (1 - r_applied^2)^2 / (n_sample - 1)
  r_se_delta <- sqrt(deriv^2 * var_spearman)
  # no standard error at the boundary or with n_sample <= 3, as in es_from_pearson_r()
  r_se_delta[!is.na(r_applied) &
               (abs(r_applied) >= 1 | (!is.na(n_sample) & n_sample <= 3))] <- NA_real_

  # Reuse the (correct) converted Pearson r and z that es_from_pearson_r computed.
  r_p_applied <- es$r
  z_applied <- es$z

  # Propagate the corrected r_p SE into the converted SMD/OR measures. For the
  # (default) viechtbauer path, d_se is proportional to the input r_se
  # (d_se = |d(rtod)/dr_p| * r_se), and the cooper path is likewise exactly
  # linear in r_se (d_se = sqrt(4 * r_se^2 / (1 - r^2)^3)), so scaling d_se by
  # r_se_delta / r_se_pearson yields delta-consistent d/g/OR SEs on both paths;
  # g, OR and all CIs are then rebuilt by .es_from_d exactly as elsewhere in the
  # package. The mathur variance, |c| / sqrt(1 - r^2) * sqrt(var(z) + r^2 / (2 (n - 1))),
  # carries the Fisher z variance of r, 1/(n - 3) for a Pearson r: for a Spearman rho
  # that term is the Spearman z variance (Bonett & Wright), so the bracket is rescaled
  # rather than left at the Pearson value, which made the SE 4.5% to 10.5% too small at
  # r_s = 0 to 0.7 (2026-11-02). The s_x term is absent under unit_type = "sd".
  r_se_pearson <- es$r_se
  scale <- ifelse(cor_to_smd %in% c("viechtbauer", "cooper") &
                    !is.na(r_se_pearson) &
                    r_se_pearson > 0 & is.finite(r_se_delta),
                  r_se_delta / r_se_pearson, 1)
  r_p_m <- es$r
  var_z_spearman <- (r_se_delta / (1 - r_p_m^2))^2 * (n_sample - 1) / (n_sample - 3)
  sx_term <- ifelse(unit_type %in% "sd", 0, r_p_m^2 / (2 * (n_sample - 1)))
  scale_m <- sqrt((var_z_spearman + sx_term) / (1 / (n_sample - 3) + sx_term))
  scale <- ifelse(cor_to_smd %in% "mathur" & is.finite(scale_m), scale_m, scale)
  es <- .es_from_d(d = es$d, d_se = es$d_se * scale,
                   n_exp = n_exp, n_nexp = n_nexp, n_sample = n_sample)

  # Overwrite the round-trip r/z from .es_from_d with the direct Spearman->Pearson
  # values and their delta-method SEs.
  es$r <- r_p_applied
  es$r_se <- r_se_delta

  # dz/dr = 1/(1-r^2), evaluated at the ACTUAL converted correlation. Clamping r
  # to 0.9999 in this denominator alone -- while the estimate kept the true r --
  # divided by a too-large 1 - r^2 and understated the z SE 9x at r = 0.99999
  # (84x the weight; audit 2026-09-19 F4). Only |r| = 1 exactly has no finite
  # derivative, and there z itself is infinite, so the SE is NA.
  es$z <- z_applied
  # Fisher z on n - 3, as Bonett & Wright (2000) give it, var(z_s) = (1 + r_s^2/2)/(n - 3),
  # and as the Pearson route uses 1/(n - 3): built from the n - 1 r-scale SE, the z SE of
  # a Spearman rho came out below the Pearson one at the same n (0.349 vs 0.378 at
  # r_s = 0, n = 10). The r-scale SE keeps the COR convention (n - 1) of the Pearson route.
  es$z_se <- ifelse(!is.na(r_p_applied) & abs(r_p_applied) < 1 & !is.na(n_sample) & n_sample > 3,
                    r_se_delta / (1 - r_p_applied^2) * sqrt((n_sample - 1) / (n_sample - 3)),
                    NA_real_)
  es$z_ci_lo <- es$z - qnorm(.975) * es$z_se
  es$z_ci_up <- es$z + qnorm(.975) * es$z_se
  # r interval = back-transformed z interval, as in es_from_pearson_r() (stays in
  # [-1, 1]; the former r +/- qt r_se did not at small n)
  es$r_ci_lo <- tanh(es$z_ci_lo)
  es$r_ci_up <- tanh(es$z_ci_up)

  es$info_used <- "spearman_r"
  es <- .blank_route_rows(es, arm_big)
  return(es)
}
