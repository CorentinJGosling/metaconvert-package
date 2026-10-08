#' Convert Cronbach's alpha into an effect size measure
#'
#' Puts Cronbach's alpha on the analysis scale chosen by \code{alpha_to_es}: the
#' transformed scale of Bonett (2002), \eqn{\ln(1 - \alpha)} (the default, called the
#' Bonett scale below), the Hakstian-Whalen scale, or the raw coefficient, which is
#' not recommended for pooling. The standard error is taken from the standard error
#' or the confidence interval that the study reported, when there is one. Otherwise
#' it is computed from the sample size n and the number of items k (the \eqn{(n, k)}
#' formula), unless \code{alpha_se_source = "reported"}.
#'
#' @param cronbach_alpha Cronbach's alpha reliability coefficient
#' @param n_sample the total number of participants who completed the scale
#' @param n_items number of items in the scale
#' @param cronbach_alpha_se standard error of alpha, on the natural (coefficient)
#'   scale. Optional. When supplied, it takes precedence over the \eqn{(n, k)} formula.
#' @param cronbach_alpha_ci_lo lower bound of the 95% confidence interval of alpha (natural scale)
#' @param cronbach_alpha_ci_up upper bound of the 95% confidence interval of alpha (natural scale)
#' @param alpha_se_source what to do when the study reported neither
#'   \code{cronbach_alpha_se} nor a confidence interval. \code{"closed_form"}
#'   (default) computes the standard error with the \eqn{(n, k)} formula of the
#'   selected \code{alpha_to_es} scale. \code{"reported"} does not, and returns
#'   \code{alpha_se = NA}, so the row stays visible but is not pooled. See Details for
#'   when the formula can be trusted.
#' @param alpha_to_es method used to compute the effect size from Cronbach's alpha.
#'   Must be one of \code{"bonett"} (default), \code{"raw"} or \code{"hakstian_whalen"}.
#'
#' @details
#' 1. When \code{alpha_to_es = "bonett"} (default), the Bonett (2002) transformation
#' is applied:
#' \deqn{T(\alpha) = \ln(1 - \alpha)}
#' \deqn{T\_se = \sqrt{\frac{2k}{(k - 1)(n - 2)}}}
#'
#' 2. When \code{alpha_to_es = "raw"}, the raw alpha is used. Its standard error is
#' the delta-method back-transform of the Bonett (2002) transformed variance
#' (equivalently the van Zyl, Neudecker & Nel, 2000, asymptotic variance; this is
#' the form implemented by \code{metafor}'s \code{measure = "ARAW"}):
#' \deqn{\alpha\_se = (1 - \alpha) \sqrt{\frac{2k}{(k - 1)(n - 2)}}}
#' The classical asymptotic variance of Feldt et al. (1987) uses an \eqn{(n - 1)}
#' denominator instead. The \eqn{(n - 2)} form above follows Bonett (2002), for
#' consistency with method 1.
#'
#' 3. When \code{alpha_to_es = "hakstian_whalen"}, the Hakstian & Whalen (1976)
#' cube-root normalising transformation is applied. Rodriguez & Maeda (2006) recommend
#' it for the meta-analysis of coefficient alpha, and most published
#' reliability-generalization syntheses use it:
#' \deqn{T(\alpha) = 1 - (1 - \alpha)^{1/3}}
#' \deqn{T\_var = \frac{18 k (n - 1) (1 - \alpha)^{2/3}}{(k - 1)(9n - 11)^2}}
#' It derives from Paulson's (1942) normalising transformation of the \eqn{F}
#' distribution, applied to the Feldt (1965) / Kristof (1963) result that
#' \eqn{(1 - r)/(1 - \alpha)} is distributed as \eqn{F}.
#'
#' \strong{Orientation.} Rodriguez & Maeda write \eqn{T = (1 - \alpha)^{1/3}}, which
#' decreases in alpha. This function stores \eqn{1 - (1 - \alpha)^{1/3}}, which
#' increases in alpha, and matches \code{metafor}'s \code{measure = "AHW"} bit for bit
#' (both \code{yi} and \code{vi}). The two differ by a constant, so the sampling
#' variance is identical. With the increasing orientation,
#' \code{metafor::transf.iahw()} back-transforms this output correctly, and moderator
#' coefficients read in the same direction as alpha. On the Bonett scale, by contrast,
#' metaConvert and metafor differ in sign on purpose (see
#' \code{\link{reliability_backtransform}}).
#'
#' \strong{Choosing between them.} The Bonett and Hakstian-Whalen transformations both
#' stabilise the variance and suit meta-analysis; the raw scale is not recommended.
#' The Bonett standard error does not involve alpha at all, so two studies with the
#' same \eqn{n} and \eqn{k} receive identical weight whether their alpha is .85 or
#' .98. The Hakstian-Whalen variance does involve alpha and separates them (a 3.8:1
#' weight ratio at \eqn{n = 200}, \eqn{k = 10}). Use \code{"hakstian_whalen"} to
#' reproduce or audit the reliability-generalization literature, and \code{"bonett"}
#' (the default) otherwise.
#'
#' \strong{Where the standard error comes from.} Three sources, in this order (the
#' same order as in \code{\link{es_from_omega}} and \code{\link{es_from_icc}}):
#' \enumerate{
#'   \item \code{cronbach_alpha_se}, read on the natural scale and mapped onto the
#'     analysis scale by the delta method;
#'   \item otherwise \code{cronbach_alpha_ci_lo} / \code{cronbach_alpha_ci_up},
#'     transformed at the bounds, so that an asymmetric interval maps correctly;
#'   \item otherwise the \eqn{(n, k)} formula above.
#' }
#' \code{n_sample} and \code{n_items} are needed only for the third source, not for
#' the point estimate. A study reporting \emph{"alpha = .88, 95% CI .85 to .91"}
#' without an item count is therefore usable. A row with none of the three keeps its
#' effect size and gets \code{alpha_se = NA}, so it stays visible and countable, but
#' \code{summary()} leaves it out of the pool. Unlike omega, alpha has an \eqn{(n, k)}
#' formula, so the third source is the usual one. The first two matter because a
#' reported interval is sometimes all a study gives, and because they are the only way
#' to enter an alpha whose item count was never reported.
#'
#' \strong{When the \eqn{(n, k)} formula can be trusted.} It assumes multivariate
#' normal items (Bonett, 2002). In simulations, it was well calibrated on ordinary
#' Likert items (standard-error ratio 0.95 to 1.04, 95% coverage .94 to .96). It was
#' about 22% too small under a severe floor effect (coverage .89), and about 37% too
#' small on dichotomous items (coverage .78, not improving with n, as in
#' Maydeu-Olivares et al., 2007, Table 5). With \code{scale_mean},
#' \code{n_response_categories} and \code{scale_min} in the data,
#' \code{summary(flags = TRUE)} flags the rows at risk
#' (\code{Floor effect in the response distribution}, or the matching ceiling effect,
#' judged by the distance to the nearer end of the scale), and only where the standard
#' error comes from the formula.
#'
#' \strong{Raw, standardised or ordinal alpha: the \code{alpha_type} column.} This
#' function does not read it, but \code{\link{convert_df}} does. Raw alpha is computed
#' from the item covariances and standardised alpha from the item correlations. They
#' coincide only when the item variances are equal, and diverge as those variances
#' spread; \code{psych::alpha()} prints both (\code{raw_alpha}, \code{std.alpha}).
#' Ordinal alpha is computed from polychoric (tetrachoric, for binary items)
#' correlations (Zumbo, Gadermann & Zeisser, 2007). It is the reliability of the
#' continuous latent responses assumed to underlie the categories, not of the observed
#' sum score, and it is systematically larger, the more so with few categories and
#' skewed items (Chalmers, 2018). Its sampling variance is not the \eqn{(n, k)} formula
#' either: that formula treats the correlations as computed on observed normal items,
#' whereas polychoric correlations are estimated from coarsened data and carry more
#' error. Prefer a reported standard error or interval for such a row.
#'
#' Record the type as \code{"covariance"} (raw alpha), \code{"correlation"}
#' (standardised alpha) or \code{"polychoric"} (ordinal alpha). Use \code{"observed"}
#' for an observed-score alpha when the paper does not say whether it is raw or
#' standardised. The printed labels (\code{"raw_alpha"}, \code{"std.alpha"},
#' \code{"ordinal"}, ...) are accepted as synonyms. The column changes no number, so
#' no number can reveal a mix. \code{summary(flags = TRUE)} uses it to note a pool that
#' holds two different quantities, raw beside standardised alpha, or ordinal beside
#' any observed-score alpha (\code{[INFO] Pool mixes alpha types}).
#' \code{\link{convert_df}} stores the normalised type, so it can also serve as a
#' moderator. A blank cell, or one saying that the type was not reported, counts as no
#' type and never triggers the note. A label the package cannot read is flagged
#' (\code{[UNUSUAL] Unrecognised 'alpha_type' value}).
#'
#' A confidence limit of 1 is finite on the raw and Hakstian-Whalen scales and is kept
#' there. It cannot give a standard error on the Bonett scale, where \eqn{\ln(1 - 1)}
#' is infinite. An alpha estimate of exactly 1 is not pooled on a transformed scale.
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
#' Feldt, L. S. (1965). The approximate sampling distribution of Kuder-Richardson
#' reliability coefficient twenty. Psychometrika, 30(3), 357-370.
#'
#' Kristof, W. (1963). The statistical theory of stepped-up reliability coefficients
#' when a test has been divided into several equivalent parts. Psychometrika, 28(3),
#' 221-238.
#'
#' Maydeu-Olivares, A., Coffman, D. L., & Hartmann, W. M. (2007). Asymptotically
#' distribution-free (ADF) interval estimation of coefficient alpha. Psychological
#' Methods, 12(2), 157-176.
#'
#' Paulson, E. (1942). An approximate normalization of the analysis of variance
#' distribution. The Annals of Mathematical Statistics, 13(2), 233-235.
#'
#' Rodriguez, M. C., & Maeda, Y. (2006). Meta-analysis of coefficient alpha.
#' Psychological Methods, 11(3), 306-322.
#'
#' Feldt, L. S., Woodruff, D. J., & Salih, F. A. (1987). Statistical inference for coefficient alpha.
#' Applied Psychological Measurement, 11(1), 93-103.
#'
#' van Zyl, J. M., Neudecker, H., & Nel, D. G. (2000). On the distribution of the maximum likelihood
#' estimator of Cronbach's alpha. Psychometrika, 65(3), 271-280.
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
#' A data.frame with alpha on the \code{alpha_to_es} scale, its standard error and
#' confidence interval, and the inputs used.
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
#' The \code{alpha_se_source} column says where the standard error came from:
#' \code{"reported_se"}, \code{"reported_ci"}, \code{"closed_form"}, or \code{NA} when
#' there is none. A reported confidence interval is returned at its own bounds on the
#' analysis scale (swapped on the Bonett scale). It is not rebuilt symmetrically from
#' the standard error read off its width.
#'
#' @examples
#' es_from_cronbach_alpha(
#'   cronbach_alpha = 0.85, n_sample = 200, n_items = 10
#' )
es_from_cronbach_alpha <- function(cronbach_alpha, n_sample, n_items,
                                   cronbach_alpha_se, cronbach_alpha_ci_lo,
                                   cronbach_alpha_ci_up,
                                   alpha_to_es = "bonett",
                                   alpha_se_source = "closed_form") {

  alpha_se_source <- match.arg(alpha_se_source, c("closed_form", "reported"))

  len <- length(cronbach_alpha)
  if (missing(n_sample)) n_sample <- rep(NA, len)
  if (missing(n_items)) n_items <- rep(NA, len)
  if (missing(cronbach_alpha_se)) cronbach_alpha_se <- rep(NA_real_, len)
  if (missing(cronbach_alpha_ci_lo)) cronbach_alpha_ci_lo <- rep(NA_real_, len)
  if (missing(cronbach_alpha_ci_up)) cronbach_alpha_ci_up <- rep(NA_real_, len)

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

  if (!alpha_to_es %in% c("bonett", "raw", "hakstian_whalen")) {
    stop(paste0("'", alpha_to_es, "' not in tolerated values for the 'alpha_to_es' argument. ",
                "Possible inputs are: 'bonett', 'raw', 'hakstian_whalen'"))
  }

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
      abs(fwd(ci_up[from_ci]) - fwd(ci_lo[from_ci])) / (2 * qnorm(0.975))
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
.alpha_type_map <- c(
  covariance = "covariance", cov = "covariance", covariancematrix = "covariance",
  raw = "covariance", rawalpha = "covariance", unstandardized = "covariance",
  unstandardised = "covariance", cronbach = "covariance", cronbachalpha = "covariance",
  correlation = "correlation", cor = "correlation", correlationmatrix = "correlation",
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
