#' Convert a Cronbach's alpha
#'
#' Puts Cronbach's alpha on the analysis scale chosen by `alpha_to_es`. The standard error
#' comes from the standard error or the interval that the study reported, and otherwise
#' from the sample size n and the number of items k, unless
#' `alpha_se_source = "reported"`.
#'
#' @param cronbach_alpha Cronbach's alpha
#' @param n_sample Number of participants who completed the scale
#' @param n_items Number of items of the scale
#' @param cronbach_alpha_se Standard error of alpha, on the scale of the coefficient. It
#'   takes precedence over the \eqn{(n, k)} formula
#' @param cronbach_alpha_ci_lo,cronbach_alpha_ci_up Bounds of the 95% confidence interval
#'   of alpha, on the scale of the coefficient
#' @param alpha_se_source Source of the standard error when the study reported neither a
#'   standard error nor an interval. `"closed_form"` (the default) computes it with the
#'   \eqn{(n, k)} formula of the scale, and `"reported"` leaves it `NA`, so the row is
#'   visible but not pooled (see Details)
#' @param alpha_to_es Analysis scale, `"bonett"` (the default), `"hakstian_whalen"` or
#'   `"raw"` (see Details)
#' @param ci_level Confidence level, in percent, of the interval entered when it is not a 95%
#'   one (95 by default, and where it is missing). A proportion such as 0.99 is also accepted,
#'   and a level below 50 or of 100 and above gives no standard error. The intervals returned
#'   are always 95% ones
#'
#' @details
#' ## Analysis scales
#' | `alpha_to_es` | Estimate | Variance | Source |
#' |---|---|---|---|
#' | `"bonett"` | \eqn{\ln(1 - \alpha)} | \eqn{2k / ((k - 1)(n - 2))} | Bonett (2002) |
#' | `"hakstian_whalen"` | \eqn{1 - (1 - \alpha)^{1/3}} | \eqn{18k(n - 1)(1 - \alpha)^{2/3} / ((k - 1)(9n - 11)^2)} | Hakstian and Whalen (1976) |
#' | `"raw"` | \eqn{\alpha} | \eqn{(1 - \alpha)^2 \times 2k / ((k - 1)(n - 2))} | `"ARAW"` in metafor |
#'
#' The Bonett variance does not depend on alpha, so two studies with the same n and k get
#' the same weight whether their alpha is .85 or .98. The Hakstian-Whalen variance does
#' depend on alpha.
#'
#' Rodriguez and Maeda (2006) recommend the Hakstian-Whalen scale, and most published
#' reliability generalizations use it. It matches `metafor::escalc(measure = "AHW")`, so
#' `metafor::transf.iahw()` back-transforms it.
#'
#' Choose `"hakstian_whalen"` to reproduce a published reliability generalization, and keep
#' the default otherwise. The raw scale is not recommended for pooling, because the
#' sampling distribution of alpha is skewed near 1.
#'
#' [reliability_backtransform()] returns a pooled estimate to the alpha scale on all three.
#'
#' ## Standard error
#' The standard error comes from `cronbach_alpha_se`, then from the interval, and otherwise
#' from the formula above. The interval is transformed bound by bound, so an asymmetric
#' interval keeps its shape.
#'
#' `n_sample` and `n_items` serve only the formula, so an alpha reported with its interval
#' but no item count can still be pooled. A row with neither a standard error nor an
#' interval, and without both `n_sample` and `n_items`, keeps its estimate with
#' `alpha_se = NA`, and `summary()` does not pool it.
#'
#' The formula assumes normally distributed items, and it is too small for skewed or
#' dichotomous items (Maydeu-Olivares et al., 2007).
#'
#' With `scale_mean` and the range of the items (`item_min`, `item_max`) or of the score
#' (`score_min_possible`, `score_max_possible`), `summary(flags = TRUE)` flags the rows at
#' risk.
#'
#' An alpha of exactly 1 can be pooled only on the raw scale, with a reported standard error
#' or interval. On the Bonett scale, an interval with a limit of 1 gives no standard error,
#' and the formula is used instead.
#'
#' ## Types of alpha
#' In the data given to [convert_df()], the column `alpha_type` records which alpha the
#' study reported. Raw and standardized alpha differ when the item variances differ.
#'
#' | `alpha_type` | Alpha reported |
#' |---|---|
#' | `"covariance"` | Raw alpha, `raw_alpha` in `psych::alpha()` |
#' | `"correlation"` | Standardized alpha, `std.alpha` in `psych::alpha()` |
#' | `"polychoric"` | Ordinal alpha (Zumbo et al., 2007) |
#' | `"observed"` | Raw or standardized, not stated |
#'
#' Ordinal alpha is the reliability of the latent responses, not of the observed score, and
#' it is higher (Chalmers, 2018). Its standard error is not the formula above, so enter the
#' one the study reports.
#'
#' The type changes no estimate. `summary(flags = TRUE)` notes a pool that mixes types, and
#' the column can serve as a moderator.
#'
#' @export es_from_cronbach_alpha
#'
#' @references
#' Bonett, D. G. (2002). Sample size requirements for testing and estimating coefficient alpha.
#' Journal of Educational and Behavioral Statistics, 27(4), 335-340.
#'
#' Hakstian, A. R., & Whalen, T. E. (1976). A k-sample significance test for independent
#' alpha coefficients. Psychometrika, 41(2), 219-231.
#'
#' Maydeu-Olivares, A., Coffman, D. L., & Hartmann, W. M. (2007). Asymptotically
#' distribution-free (ADF) interval estimation of coefficient alpha. Psychological
#' Methods, 12(2), 157-176.
#'
#' Rodriguez, M. C., & Maeda, Y. (2006). Meta-analysis of coefficient alpha.
#' Psychological Methods, 11(3), 306-322.
#'
#' Zumbo, B. D., Gadermann, A. M., & Zeisser, C. (2007). Ordinal versions of coefficients
#' alpha and theta for Likert rating scales. Journal of Modern Applied Statistical Methods,
#' 6(1), 21-29.
#'
#' Chalmers, R. P. (2018). On misconceptions and the limited usefulness of ordinal alpha.
#' Educational and Psychological Measurement, 78(6), 1056-1071.
#'
#' @md
#'
#' @return
#' A data frame with alpha on the scale of `alpha_to_es`, its standard error, its
#' confidence interval and the inputs used.
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab alpha\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab N/A\cr
#'  \tab \cr
#'  \code{required input data} \tab cronbach_alpha + (cronbach_alpha_se, or cronbach_alpha_ci_lo and cronbach_alpha_ci_up, or n_sample and n_items)\cr
#'  \tab \cr
#' }
#'
#' The column `alpha_se_source` gives the source of the standard error (`"reported_se"`,
#' `"reported_ci"` or `"closed_form"`), and it is `NA` when there is none. A reported
#' interval is returned at its own bounds on the analysis scale (in reverse order on the
#' Bonett scale).
#'
#' @examples
#' es_from_cronbach_alpha(
#'   cronbach_alpha = 0.85, n_sample = 200, n_items = 10
#' )
es_from_cronbach_alpha <- function(cronbach_alpha, n_sample, n_items,
                                   cronbach_alpha_se, cronbach_alpha_ci_lo,
                                   cronbach_alpha_ci_up,
                                   alpha_to_es = "bonett",
                                   alpha_se_source = "closed_form",
                                   ci_level = 95) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("cronbach_alpha", "n_sample", "n_items", "cronbach_alpha_se", "cronbach_alpha_ci_lo",
                        "cronbach_alpha_ci_up"), environment(), "es_from_cronbach_alpha")) {
    return(.route_empty(sys.function(), environment()))
  }

  # the two options checked under their own names, a vector or NULL included (hX-04 of the
  # broad audit of 59f8bb0: two values stopped on an internal error of R or of match.arg())
  alpha_se_source <- .validate_choice_argument(alpha_se_source, "alpha_se_source",
                                               c("closed_form", "reported"))
  alpha_to_es <- .validate_choice_argument(alpha_to_es, "alpha_to_es",
                                           c("bonett", "raw", "hakstian_whalen"))

  len <- length(cronbach_alpha)
  if (missing(n_sample)) n_sample <- rep(NA, len)
  if (missing(n_items)) n_items <- rep(NA, len)
  if (missing(cronbach_alpha_se)) cronbach_alpha_se <- rep(NA_real_, len)
  if (missing(cronbach_alpha_ci_lo)) cronbach_alpha_ci_lo <- rep(NA_real_, len)
  if (missing(cronbach_alpha_ci_up)) cronbach_alpha_ci_up <- rep(NA_real_, len)
  # A size given as text or as a factor stops, naming the argument, as on the routes with
  # group sizes (.size_or_na() raises the error, mB-02 of the audit of 2026-11-07): '10' >= 2
  # compares strings, so the closed-form SE was NA in silence (jH-03 of the audit of
  # 2026-11-15). The values themselves are not changed here.
  if (!is.numeric(n_sample) && !is.logical(n_sample)) .size_or_na(n_sample)
  if (!is.numeric(n_items) && !is.logical(n_items)) .size_or_na(n_items)

  # A reliability-generalization sheet fixes the instrument, so `n_items` (and often
  # `n_sample`) is naturally passed as one number beside a vector of coefficients.
  # Without this recycling the subsetting below (`n_sample[nn_miss]`) indexes a
  # length-1 vector at positions 2..k and returns NA, so every row after the first
  # gets an NA standard error while its point estimate stays correct: a fully
  # populated `alpha` column hiding a pool that rma() then drops without comment.
  # Same idiom as es_from_pearson_r().
  if (length(n_sample) == 1) n_sample <- rep(n_sample, length(cronbach_alpha))
  if (length(n_items) == 1) n_items <- rep(n_items, length(cronbach_alpha))
  if (length(n_sample) != length(cronbach_alpha)) stop("The length of the 'n_sample' argument is incorrectly specified.")
  if (length(n_items) != length(cronbach_alpha)) stop("The length of the 'n_items' argument is incorrectly specified.")
  rec <- function(v, nm) {
    if (length(v) == 1) return(rep(v, len))
    if (length(v) != len) {
      stop(paste0("The length of the '", nm, "' argument is incorrectly specified."))
    }
    v
  }
  cronbach_alpha_se <- rec(cronbach_alpha_se, "cronbach_alpha_se")
  cronbach_alpha_ci_lo <- rec(cronbach_alpha_ci_lo, "cronbach_alpha_ci_lo")
  cronbach_alpha_ci_up <- rec(cronbach_alpha_ci_up, "cronbach_alpha_ci_up")
  ci_level <- rec(ci_level, "ci_level")
  p_ci <- .ci_p(ci_level)

  # a non-positive dispersion cannot be a standard error; a transposed interval is the
  # same interval (R/internal_guards.R)
  cronbach_alpha_se <- .positive_or_na(cronbach_alpha_se)
  ci_lo <- .ci_lower(cronbach_alpha_ci_lo, cronbach_alpha_ci_up)
  ci_up <- .ci_upper(cronbach_alpha_ci_lo, cronbach_alpha_ci_up)
  # A bound above 1 is arithmetically impossible for alpha. The pipeline refuses it at
  # Tier-1 (V11); on a direct call it was read as the SE and handed back at its bounds,
  # after which B7b blamed the package's own Wald construction for the escape. Refused
  # here as es_from_icc() does (AUDIT-2026-09-07 minor).
  ci_lo[!is.na(ci_lo) & ci_lo > 1] <- NA_real_
  ci_up[!is.na(ci_up) & ci_up > 1] <- NA_real_

  # alpha_to_es was checked, folded, at the top

  # P16: per-element guards. alpha > 1 is impossible (V11 upper bound), n <= 2 makes
  # the SE denominator (n - 2) non-positive, and a single item (k < 2) leaves alpha
  # undefined. alpha = 1 exactly is a valid boundary on the raw scale (es = 1,
  # se = 0); on the two transformed scales the point estimate and the standard error
  # part company, so they are gated separately below (valid_es and se_defined). Direct
  # calls degrade to NA instead of emitting Inf or NaN; the pipeline already NAs the
  # impossible values via Tier-1 validation.
  # Forward transform, and the delta map that carries a natural-scale reported SE
  # onto it. The same pair es_from_omega() uses, since alpha and omega share these
  # scales.
  fwd <- function(a) {
    if (identical(alpha_to_es, "bonett")) return(log(1 - a))
    if (identical(alpha_to_es, "hakstian_whalen")) return(1 - (1 - a)^(1 / 3))
    a
  }
  se_map <- function(a, se) {
    if (identical(alpha_to_es, "bonett")) return(se / (1 - a))
    if (identical(alpha_to_es, "hakstian_whalen")) return(se / (3 * (1 - a)^(2 / 3)))
    se
  }

  # alpha > 1 is impossible (V11 upper bound); alpha = 1 exactly has no Bonett
  # transform (log(0)) and is refused there, but IS a valid boundary elsewhere - the
  # documented es = 1, se = 0 on the raw scale, and es = 1 on hakstian_whalen, which
  # matches metafor::escalc(measure = "AHW", ai = 1) returning yi = 1. n_sample
  # and n_items are not part of this test: they gate only the computed standard error
  # (route 3 below), not the point estimate, so a study reporting
  # "alpha = .88, 95% CI [.85, .91]" without an item count is usable rather than
  # dropped whole.
  valid_es <- !is.na(cronbach_alpha) & cronbach_alpha <= 1 &
    !(cronbach_alpha == 1 & alpha_to_es == "bonett")

  # ... but no scale that transforms alpha has a usable standard error AT that boundary.
  # Bonett has already refused the row above; Hakstian-Whalen keeps a perfectly
  # well-defined point estimate (1 - (1 - 1)^(1/3) = 1, no logarithm anywhere) while its
  # variance degenerates in two opposite directions: the reported-SE delta map
  # se / (3 (1 - a)^(2/3)) divides by zero and returns Inf, and the closed form
  # 18k(n-1)(1-a)^(2/3) / ((k-1)(9n-11)^2) collapses to exactly 0. Those two failures are
  # not equally harmless - Inf merely gives the row zero weight and is caught by Category
  # A, whereas 0 is an infinite inverse-variance weight and metafor::rma() aborts on it
  # ("Division by zero when computing the inverse variance weights") - which is why the
  # repair cannot be a patch on whichever route happened to be taken: excluding only the
  # reported-SE map would hand the row to the closed form and turn the benign failure
  # into the fatal one. The CI route is refused with them, though its arithmetic is
  # finite, because es = 1 sits at the very top of the Hakstian-Whalen parameter space
  # (T <= 1), so the symmetric Wald interval rebuilt from any SE escapes it. One boundary
  # rule for the three routes: the row leaves at es = 1 with se = NA, visible and
  # countable but not pooled, exactly where a bare omega lands. On the raw scale the
  # map is the identity and the closed form returns exactly 0, which the
  # .positive_or_na() at the end of this function turns into the same se = NA.
  se_defined <- !(!is.na(cronbach_alpha) & cronbach_alpha == 1 &
                    !identical(alpha_to_es, "raw"))

  n <- length(cronbach_alpha)
  alpha_es <- rep(NA_real_, n)
  alpha_es_se <- rep(NA_real_, n)
  alpha_es[valid_es] <- fwd(cronbach_alpha[valid_es])

  # --- standard error, in order of preference -------------------------------
  # 1. reported SE, read on the NATURAL (coefficient) scale and delta-mapped
  from_se <- which(valid_es & se_defined & !is.na(cronbach_alpha_se))
  if (length(from_se)) {
    alpha_es_se[from_se] <- se_map(cronbach_alpha[from_se], cronbach_alpha_se[from_se])
  }

  # 2. otherwise the reported CI, transformed at the BOUNDS so an asymmetric interval
  #    maps correctly rather than being symmetrised first. At a bound of exactly 1,
  #    the HW cube root is finite; only the Bonett logarithm is undefined.
  ci_usable <- if (identical(alpha_to_es, "bonett")) (ci_lo < 1 & ci_up < 1) else rep(TRUE, n)
  # An interval that gives no standard error (zero width, or an infinite bound, which
  # alpha alone accepted) must leave the place to the closed form rather than take it,
  # as a zero reported SE does, as es_from_sem() and V63 inside convert_df() do (D-01,
  # audit 2026-11-02).
  ci_usable <- ci_usable & is.finite(ci_lo) & is.finite(ci_up) & ci_up > ci_lo & !is.na(p_ci)
  ci_usable[is.na(ci_usable)] <- FALSE
  # An interval that does not bracket its own point estimate is self-contradictory, and
  # its width is not that estimate's precision. es_from_icc() already refuses it; the
  # two twins did not, so the same input produced an SE here and NA there.
  contains <- !is.na(cronbach_alpha) & !is.na(ci_lo) & !is.na(ci_up) &
    cronbach_alpha >= ci_lo & cronbach_alpha <= ci_up
  from_ci <- which(valid_es & se_defined & is.na(alpha_es_se) &
                     !is.na(ci_lo) & !is.na(ci_up) & ci_usable & contains)
  if (length(from_ci)) {
    alpha_es_se[from_ci] <-
      abs(fwd(ci_up[from_ci]) - fwd(ci_lo[from_ci])) / (2 * qnorm(p_ci[from_ci]))
  }

  # 3. otherwise the closed-form (n, k) SE. n <= 2 makes the denominator (n - 2)
  #    non-positive and a single item leaves alpha undefined, so both gate this route.
  #
  #    alpha_se_source = "reported" turns this route off, leaving se = NA for any
  #    study that did not report its own SE or CI. That is the more consequential
  #    half of this pair of switches: unlike omega's, alpha's closed form is on by
  #    default, and it inherits Bonett's multivariate-normality assumption, which the
  #    shipped documentation did not previously state. Measured in
  #    simulations/studies/11_reliability_se.R, blocks 11a and 11e: on ordinary
  #    Likert items the closed form is fine (se_ratio 0.95-1.06, coverage .94-.96),
  #    but under a severe floor it is 22% too small (coverage .89) and on binary
  #    items 37% too small (coverage .78, reproducing Maydeu-Olivares et al. 2007
  #    Table 5, and not improving with n). A reviewer synthesising a dichotomous-item
  #    instrument has a real reason to refuse it; V44 flags the rows where that
  #    applies.
  nn_miss <- if (identical(alpha_se_source, "reported")) {
    integer(0)
  } else {
    which(valid_es & se_defined & is.na(alpha_es_se) &
            !is.na(n_sample) & n_sample > 2 &
            !is.na(n_items) & n_items >= 2)
  }

  if (length(nn_miss) != 0) {
    a <- cronbach_alpha[nn_miss]
    ns <- n_sample[nn_miss]
    k <- n_items[nn_miss]

    if (alpha_to_es == "bonett") {
      alpha_es_se[nn_miss] <- sqrt(2 * k / ((k - 1) * (ns - 2)))
    } else if (alpha_to_es == "hakstian_whalen") {
      # Hakstian & Whalen (1976), the transform Rodriguez & Maeda (2006)
      # recommend for meta-analysis of alpha. Their T is (1 - alpha)^(1/3),
      # which DECREASES in alpha; we store metafor's orientation
      # 1 - (1 - alpha)^(1/3), which increases, so that metafor::transf.iahw()
      # inverts our output correctly. Shifting by a constant leaves the
      # variance untouched, so the Rodriguez & Maeda variance below applies to
      # either orientation unchanged (verified bit-exact against
      # metafor::escalc(measure = "AHW")).
      alpha_es_se[nn_miss] <- sqrt(
        18 * k * (ns - 1) * (1 - a)^(2 / 3) / ((k - 1) * (9 * ns - 11)^2)
      )
    } else {
      alpha_es_se[nn_miss] <- (1 - a) * sqrt(2 * k / ((k - 1) * (ns - 2)))
    }
  }
  # On the raw scale the closed form at alpha = 1 is exactly 0 -- and a zero sampling
  # variance is not a usable boundary: rma() aborts on it ("Division by zero when
  # computing the inverse variance weights") and Tier-2 flagged the row [INVALID] "SE
  # is zero" while this comment called it legitimate. The row now leaves at es = 1 with
  # se = NA on the raw scale as it does on the other two, and as es_from_omega() and
  # es_from_icc() already do; V40 explains the drop on every scale (AUDIT-2026-09-07
  # round 2).
  alpha_es_se <- .positive_or_na(alpha_es_se)

  # Provenance of the SE (the three regimes are disjoint by construction, so the
  # order of assignment is immaterial); NA where no SE was obtained.
  alpha_se_source <- rep(NA_character_, n)
  alpha_se_source[!is.na(alpha_es_se)] <- "closed_form"
  alpha_se_source[from_ci] <- "reported_ci"
  alpha_se_source[from_se] <- "reported_se"
  alpha_se_source[is.na(alpha_es_se)] <- NA_character_

  # A REPORTED interval is handed back at its own bounds, mapped through fwd()
  # (decreasing on the Bonett scale, so the bounds swap; increasing for
  # hakstian_whalen and raw). It used to be collapsed to one SE and rebuilt
  # symmetrically about the estimate -- "0.85 (0.74-0.92)" came back as 0.76-0.94 --
  # exactly the defect fixed on es_from_icc() (COLIVE audit M3) and left here.
  # Width, SE and weight are unchanged. Same rule as the ICC route: a reported SE
  # beside a reported CI keeps the SE as the weight and still returns the CI.
  alpha_ci_lo <- alpha_es - qnorm(0.975) * alpha_es_se
  alpha_ci_up <- alpha_es + qnorm(0.975) * alpha_es_se
  hand_back <- valid_es & !is.na(ci_lo) & !is.na(ci_up) & ci_usable & contains &
    p_ci %in% .975 &
    !is.na(alpha_es_se)
  if (any(hand_back)) {
    lo_t <- fwd(ci_lo[hand_back]); up_t <- fwd(ci_up[hand_back])
    alpha_ci_lo[hand_back] <- pmin(lo_t, up_t)
    alpha_ci_up[hand_back] <- pmax(lo_t, up_t)
  }

  result <- data.frame(
    alpha = alpha_es,
    alpha_se = alpha_es_se,
    alpha_ci_lo = alpha_ci_lo,
    alpha_ci_up = alpha_ci_up,
    n_sample = n_sample,
    n_items = n_items,
    alpha_se_source = alpha_se_source,
    info_used = "cronbach_alpha"
  )

  return(result)
}

# Fold case and map the common synonyms for alpha_type. Same per-row contract as
# .normalise_omega_estimator(): this arrives from a data column, so an unrecognised
# value warns and falls back rather than aborting the run.
#
# THE VALUES NAME THE COMPUTATION, not the printed label, and that is deliberate.
# alpha_to_es already takes "raw", where it means the untransformed Bonett scale and
# has nothing to do with raw-vs-standardised alpha. "alpha_to_es = raw" beside
# "alpha_type = raw" would be two unrelated meanings in one call, both valid, so
# nobody would get an error -- just a wrong reading of their own data. Naming the
# matrix the coefficient was computed from removes the collision: raw alpha is the
# covariance-matrix form, standardised alpha the correlation-matrix one. The labels
# extractors actually see (psych::alpha prints raw_alpha and std.alpha) are accepted
# as synonyms, so the column can be filled straight from the source.
#
# The fallback is "unspecified" rather than "covariance", following
# .normalise_omega_estimator() and NOT .normalise_icc_type(). icc_type resolves a
# blank to the package default because there is one the user is deemed to have
# accepted; there is no package default alpha here -- the coefficient comes from the
# study. Most primary reports do not say which they computed, and resolving those to
# a level would let V45 fire on a guess.
#
# "polychoric" is ordinal alpha (Zumbo et al. 2007): the same formula applied to the
# polychoric correlation matrix. It is a different ESTIMAND, not a third computation of
# the same one -- the reliability of hypothetical latent responses rather than of the
# observed sum score (Chalmers 2018) -- and it runs systematically above the
# observed-score alpha. Before this level existed, "ordinal" was unrecognised, fell to
# "unspecified", and a pool mixing ordinal and Pearson alphas raised nothing at all
# (measured on the COLIVE RCADS sheet: 15 ordinal alphas beside 351 others, silent).
# "latent" is deliberately NOT a synonym: it is ambiguous with latent-variable
# reliability in general.
#
# "observed" (lot 3, 2026-09-28) is an observed-score alpha whose computation the study
# does not state: raw or standardised, which is what most primary reports give. Before it
# existed a sheet had to guess "covariance" for every "Cronbach's alpha" to let V45 see an
# ordinal alpha beside it. It conflicts with "polychoric" only (V45). "pearson" maps here:
# it used to be left unmapped because it could mean the raw or the standardised alpha, and
# "observed" is exactly that ambiguity; as the opposite of "polychoric" (an extraction
# sheet's matrix column) it names the observed-score estimand.
#
# The table is a constant so that .label_unrecognised() (V61) reads the same one; the
# keys fold accents and the shared "not reported" cells (.label_blank_keys) resolve to
# "unspecified" without a warning.
# The plurals and the 'raw (covariances)' / 'standardized (correlations)' labels of an
# extraction sheet are read like their singulars (jH-06 and QJ9 of the audit of 2026-11-15).
.alpha_type_map <- c(
  covariance = "covariance", cov = "covariance", covariancematrix = "covariance",
  covariances = "covariance", rawcovariances = "covariance", rawcovariance = "covariance",
  raw = "covariance", rawalpha = "covariance", unstandardized = "covariance",
  unstandardised = "covariance", cronbach = "covariance", cronbachalpha = "covariance",
  correlation = "correlation", cor = "correlation", correlationmatrix = "correlation",
  correlations = "correlation", standardizedcorrelations = "correlation",
  standardisedcorrelations = "correlation", standardizedcorrelation = "correlation",
  standardisedcorrelation = "correlation",
  std = "correlation", stdalpha = "correlation", standardized = "correlation",
  standardised = "correlation", standardizedalpha = "correlation",
  standardisedalpha = "correlation",
  polychoric = "polychoric", polychoricalpha = "polychoric",
  polychoriccorrelation = "polychoric", polychoriccorrelations = "polychoric",
  polychoricmatrix = "polychoric", ordinal = "polychoric", ordinalalpha = "polychoric",
  tetrachoric = "polychoric", tetrachoricalpha = "polychoric",
  polychorique = "polychoric", tetrachorique = "polychoric",
  observed = "observed", observedscore = "observed", observedalpha = "observed",
  observedscorealpha = "observed", observe = "observed", scoreobserve = "observed",
  pearson = "observed", pearsonalpha = "observed",
  unspecified = "unspecified", unknown = "unspecified", notreported = "unspecified",
  nr = "unspecified", na = "unspecified", none = "unspecified"
)

.normalise_alpha_type <- function(x, warn = TRUE) {
  r <- .label_resolve(x, .alpha_type_map)
  if (any(r$bad) && isTRUE(warn)) {
    warning(paste0(
      "Unrecognised alpha_type value(s): '", paste(unique(r$raw[r$bad]), collapse = "', '"),
      "'. Treated as 'unspecified'. Recognised values are 'covariance', ",
      "'correlation', 'polychoric' and 'observed' (case-insensitive; 'raw'/'raw_alpha', ",
      "'std'/'std.alpha'/'standardized', 'ordinal'/'ordinal_alpha'/'tetrachoric' and ",
      "'observed_score'/'pearson' are accepted as synonyms)."))
  }
  out <- r$out
  out[is.na(out)] <- "unspecified"
  out
}
