#' Convert Cronbach's alpha into an effect size measure
#'
#' @param cronbach_alpha Cronbach's alpha reliability coefficient
#' @param n_sample the total number of participants that completed the scale
#' @param n_items number of items in the scale
#' @param cronbach_alpha_se standard error of alpha, \strong{on the natural (coefficient)
#'   scale}. Optional. When supplied it takes precedence over the closed-form
#'   \eqn{(n, k)} standard error.
#' @param cronbach_alpha_ci_lo lower bound of the 95% confidence interval of alpha (natural scale)
#' @param cronbach_alpha_ci_up upper bound of the 95% confidence interval of alpha (natural scale)
#' @param alpha_se_source where the standard error comes from when the study reported
#'   neither \code{cronbach_alpha_se} nor a confidence interval. \code{"closed_form"}
#'   (default, the pre-existing behaviour) uses the \eqn{(n, k)} formula belonging to the
#'   selected \code{alpha_to_es} scale; \code{"reported"} refuses it and leaves
#'   \code{alpha_se = NA}, so the row stays visible but unpooled.
#'
#'   The closed form inherits Bonett's multivariate-\strong{normality} assumption, which this
#'   help page did not previously state. Measured
#'   (\code{simulations/studies/11_reliability_se.R}): on ordinary Likert items it is well
#'   calibrated (SE ratio 0.95-1.06, 95% coverage .94-.96), but under a severe floor effect
#'   it is about 22% too small (coverage .89) and on dichotomous items about 37% too small
#'   (coverage .78, reproducing Maydeu-Olivares et al. (2007) Table 5, and \emph{not}
#'   improving with \eqn{n}). Flag V44 identifies the affected rows from \code{scale_mean},
#'   \code{n_response_categories} and \code{scale_min}. It also detects the equivalent
#'   ceiling effect after reversing every item's score, using the distance to the
#'   nearer endpoint, and applies only when this analysis uses the closed-form SE.
#' @param alpha_to_es method used to compute the effect size from Cronbach's alpha.
#'   Must be one of \code{"bonett"} (default), \code{"raw"} or \code{"hakstian_whalen"}.
#'
#' @details
#'
#' \strong{Which alpha: the \code{alpha_type} column.} Raw alpha is computed from the
#' covariance matrix and standardised alpha from the correlation matrix -- alpha on
#' standardised items -- and they coincide only when the item variances are equal,
#' diverging as those variances spread. \code{psych::alpha()} prints both
#' (\code{raw_alpha} and \code{std.alpha}), so an extractor routinely has the pair in
#' front of them. Record which was taken in the \code{alpha_type} column of
#' \code{\link{data_extraction_sheet}()}: \code{"covariance"} or \code{"correlation"},
#' with \code{"raw"}/\code{"raw_alpha"} and \code{"std"}/\code{"std.alpha"}/
#' \code{"standardized"} accepted as synonyms so it can be filled straight from that
#' printout.
#'
#' The values name the \emph{computation} rather than the printed label because
#' \code{alpha_to_es} already takes \code{"raw"}, where it means the untransformed
#' Bonett scale and has nothing to do with raw-versus-standardised alpha. The two would
#' sit in one call meaning unrelated things, both valid, so the collision would produce
#' no error -- only a wrong reading of your own data.
#'
#' It is provenance: it changes no estimate and no standard error. Its purpose is that a
#' pool mixing the two mixes estimands, and \emph{nothing numeric can reveal that},
#' since \code{alpha_type} enters neither the point estimate nor the \eqn{(n, k)}
#' variance. \code{\link{convert_df}()} therefore raises an \code{[INFO]} flag (V45)
#' when two known types coexist in one pool, the alpha analogue of the mixed-\code{omega_type}
#' and mixed-\code{icc_type} flags. A blank is \strong{not} treated as a level: unlike
#' \code{icc_type} there is no package default to fall back on, and most primary reports
#' never say which they computed, so resolving blanks would fire the flag on a guess.
#'
#' \strong{Where the standard error comes from.} Three sources, in this order (the same
#' precedence \code{\link{es_from_omega}} and \code{\link{es_from_icc}} use):
#' \enumerate{
#'   \item \code{cronbach_alpha_se}, read on the natural scale and delta-mapped onto the
#'     analysis scale;
#'   \item otherwise \code{cronbach_alpha_ci_lo} / \code{cronbach_alpha_ci_up}, transformed at
#'     the \strong{bounds} so an asymmetric interval maps correctly instead of being
#'     symmetrised first;
#'   \item otherwise the closed-form \eqn{(n, k)} standard error below.
#' }
#' A confidence limit of 1 is finite on the raw and Hakstian-Whalen scales and is
#' retained there. It cannot supply a CI-derived standard error on the Bonett scale,
#' where \eqn{\ln(1 - 1)} is infinite. This does not change the separate rule for
#' a coefficient estimate equal to 1 on a transformed scale, which is not pooled.
#' \code{n_sample} and \code{n_items} gate only the third route, not the point estimate, so a
#' study reporting \emph{"alpha = .88, 95% CI .85 to .91"} without an item count is usable
#' rather than being dropped whole. A row with none of the three keeps its effect size and
#' gets \code{alpha_se = NA}, so it stays visible and countable but is left out of the pool
#' by \code{summary()}.
#'
#' Unlike omega, alpha does have a closed-form variance in \eqn{(n, k)}, so the third route
#' is the usual one. The first two matter because a reported interval is sometimes all a
#' study gives, and because they are the only way to enter an alpha whose item count was
#' never reported.
#' This function computes an effect size from a Cronbach's alpha.
#'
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
#' Note that Feldt et al.'s (1987) classical asymptotic variance instead uses an
#' \eqn{(n - 1)} denominator; the \eqn{(n - 2)} form above follows Bonett (2002)
#' for consistency with the Bonett transformation used in method 1.
#'
#' 3. When \code{alpha_to_es = "hakstian_whalen"}, the Hakstian & Whalen (1976)
#' cube-root normalising transformation is applied. This is the transformation
#' Rodriguez & Maeda (2006) recommend for the meta-analysis of coefficient alpha,
#' and the one used by most published reliability-generalization syntheses:
#' \deqn{T(\alpha) = 1 - (1 - \alpha)^{1/3}}
#' \deqn{T\_var = \frac{18 k (n - 1) (1 - \alpha)^{2/3}}{(k - 1)(9n - 11)^2}}
#' It derives from Paulson's (1942) normalising transformation of the \eqn{F}
#' distribution applied to the Feldt (1965) / Kristof (1963) result that
#' \eqn{(1 - r)/(1 - \alpha)} is distributed as \eqn{F}.
#'
#' \strong{Orientation.} Rodriguez & Maeda write \eqn{T = (1 - \alpha)^{1/3}},
#' which \emph{decreases} in alpha; this function instead stores
#' \eqn{1 - (1 - \alpha)^{1/3}}, which \emph{increases} in alpha, matching
#' \code{metafor}'s \code{measure = "AHW"} bit for bit (both \code{yi} and
#' \code{vi}). The two differ by a constant, so the sampling variance is
#' identical, but the increasing orientation means \code{metafor::transf.iahw()}
#' back-transforms this output correctly and moderator coefficients read in the
#' same direction as alpha. Contrast the Bonett scale, where metaConvert and
#' metafor deliberately differ in sign (see \code{\link{reliability_backtransform}}).
#'
#' \strong{Choosing between them.} Bonett's standard error does not involve alpha
#' at all, so two studies with the same \eqn{n} and \eqn{k} receive identical
#' weight whether their alpha is .85 or .98; the Hakstian-Whalen variance does
#' involve alpha and separates them (a 3.8:1 weight ratio at \eqn{n = 200},
#' \eqn{k = 10}). Use \code{"hakstian_whalen"} to reproduce or audit the
#' reliability-generalization method literature, and \code{"bonett"} (the
#' default) otherwise.
#'
#' Both the Bonett and Hakstian-Whalen transformations stabilise the variance and
#' are suitable for meta-analysis; the raw scale is not recommended.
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
#' Rodriguez, M. C., & Maeda, Y. (2006). Meta-analysis of coefficient alpha.
#' Psychological Methods, 11(3), 306-322.
#'
#' Feldt, L. S., Woodruff, D. J., & Salih, F. A. (1987). Statistical inference for coefficient alpha.
#' Applied Psychological Measurement, 11(1), 93-103.
#'
#' van Zyl, J. M., Neudecker, H., & Nel, D. G. (2000). On the distribution of the maximum likelihood
#' estimator of Cronbach's alpha. Psychometrika, 65(3), 271-280.
#'
#' @md
#'
#' @return
#' This function estimates the standard error of the Cronbach's alpha.
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab alpha\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab N/A\cr
#'  \tab \cr
#'  \code{required input data} \tab cronbach_alpha + n_sample + n_items\cr
#'  \tab \cr
#' }
#'
#' The returned \code{alpha_se_source} column names the regime that set the
#' standard error (\code{"reported_se"}, \code{"reported_ci"} or
#' \code{"closed_form"}; \code{NA} when none). A reported confidence interval is
#' returned at its \strong{own bounds} on the analysis scale (swapped on the Bonett
#' scale), not rebuilt symmetrically from the standard error read off its width.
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
.normalise_alpha_type <- function(x, warn = TRUE) {
  raw <- as.character(x)
  key <- gsub("[^a-z]", "", tolower(trimws(raw)))
  map <- c(
    covariance = "covariance", cov = "covariance", covariancematrix = "covariance",
    raw = "covariance", rawalpha = "covariance", unstandardized = "covariance",
    unstandardised = "covariance", cronbach = "covariance", cronbachalpha = "covariance",
    correlation = "correlation", cor = "correlation", correlationmatrix = "correlation",
    std = "correlation", stdalpha = "correlation", standardized = "correlation",
    standardised = "correlation", standardizedalpha = "correlation",
    standardisedalpha = "correlation",
    unspecified = "unspecified", unknown = "unspecified", notreported = "unspecified",
    nr = "unspecified", na = "unspecified", none = "unspecified"
  )
  out <- unname(map[key])
  bad <- which(is.na(out) & !is.na(raw) & nzchar(key))
  if (length(bad) && isTRUE(warn)) {
    warning(paste0(
      "Unrecognised alpha_type value(s): '", paste(unique(raw[bad]), collapse = "', '"),
      "'. Treated as 'unspecified'. Recognised values are 'covariance' and ",
      "'correlation' (case-insensitive; 'raw'/'raw_alpha' and ",
      "'std'/'std.alpha'/'standardized' are accepted as synonyms)."))
  }
  out[is.na(out)] <- "unspecified"
  out
}
