#' Convert the proportion of a single group
#'
#' Puts the proportion of a single group on the scale chosen by `prop_to_es`, with a standard
#' error and a 95% confidence interval. The scale is the raw proportion (the default), its
#' logit or the Freeman-Tukey double arcsine.
#'
#' @param prop Proportion of cases in the group, between 0 and 1
#' @param n_sample Total number of participants
#' @param prop_to_es Scale of the proportion, \code{"raw"} (the default), \code{"logit"} or
#'   \code{"freeman_tukey"} (see Details)
#' @param reverse_prop If `TRUE`, the proportion of non-cases, \code{1 - prop}, is analysed
#'
#' @details
#' | `prop_to_es` | Estimate | Standard error |
#' |---|---|---|
#' | `"raw"` (the default) | The proportion p | \eqn{\sqrt{p(1 - p)/n}} |
#' | `"logit"` | \eqn{\log(p/(1 - p))} | \eqn{\sqrt{1/(n p (1 - p))}} |
#' | `"freeman_tukey"` | The double arcsine (Barendregt et al., 2013) | \eqn{1/\sqrt{4n + 2}} |
#'
#' The double arcsine, with \eqn{x = n \times p}, is
#' \deqn{FT = \frac{1}{2}\left[\arcsin\left(\sqrt{\frac{x}{n+1}}\right) + \arcsin\left(\sqrt{\frac{x+1}{n+1}}\right)\right]}{FT = (asin(sqrt(x/(n + 1))) + asin(sqrt((x + 1)/(n + 1))))/2}
#'
#' A proportion of 0 or 1 is corrected to \eqn{(x + 0.5)/(n + 1)} under `"raw"` and
#' `"logit"`, as metafor does for `"PR"` and `"PLO"`. The corrected value is the estimate
#' under `"raw"`, and \eqn{n + 1} replaces n in the standard error of both.
#'
#' A proportion outside 0 to 1 is set to `NA` with a warning, without stopping the run.
#'
#' @references
#' Barendregt, J. J., Doi, S. A., Lee, Y. Y., Norman, R. E., & Vos, T. (2013).
#' Meta-analysis of prevalence. Journal of Epidemiology and Community Health, 67(11), 974-978.
#'
#' @return
#' This function estimates a single-group proportion.
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab PROP\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab N/A\cr
#'  \tab \cr
#'  \code{required input data} \tab prop + n_sample\cr
#'  \tab \cr
#' }
#'
#' When \code{prop_to_es = "logit"} or \code{"freeman_tukey"}, the returned
#' \code{prop}, \code{prop_se}, \code{prop_ci_lo} and \code{prop_ci_up} columns are on
#' the transformed scale (log odds, or Freeman-Tukey double arcsine), not on the
#' proportion scale, and they are not back-transformed. Only
#' \code{prop_to_es = "raw"} returns values on the proportion scale.
#'
#' @export es_from_prop_single_group
#'
#' @md
#'
#' @examples
#' es_from_prop_single_group(prop = 0.30, n_sample = 100)
es_from_prop_single_group <- function(prop, n_sample, prop_to_es = "raw", reverse_prop) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("prop", "n_sample"), environment(), "es_from_prop_single_group")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a length-1 n_sample used to be subset by row index, blanking the SE from row 2 on;
  # the reverse flag is recycled with them (a vector flag beside a scalar prop was
  # refused, audit 2026-11-02b, MAIN-02)
  if (missing(reverse_prop)) reverse_prop <- FALSE
  .a <- .recycle_rows(list(prop = prop, n_sample = n_sample, reverse_prop = reverse_prop),
                      .n_rows(prop, n_sample, reverse_prop), "es_from_prop_single_group")
  list2env(.a, environment())
  # a sample size that is not a finite number is missing: n_sample = Inf gave the proportion
  # with a standard error of 0, an infinite weight (audit 2026-11-07b, parity sweep of F3); a
  # size of 0 or less is refused further down, with its warning
  n_sample <- ifelse(is.na(n_sample) | is.finite(n_sample), n_sample, NA_real_)
  reverse_prop <- .read_flag_argument(reverse_prop, "reverse_prop", "es_from_prop_single_group")
  if (length(reverse_prop) == 1) reverse_prop <- rep(reverse_prop, length(prop))
  if (length(reverse_prop) != length(prop)) {
    stop("The length of the 'reverse_prop' argument is incorrectly specified.")
  }

  # case and spaces folded before the check (audit 2026-11-02b, C-11), a factor read by its
  # label, and one line naming the argument for anything else: two values gave a message
  # saying that two valid values were not tolerated (broad audit of 59f8bb0, hX-04, I-5)
  prop_to_es <- .validate_choice_argument(prop_to_es, "prop_to_es",
                                          c("raw", "logit", "freeman_tukey"))

  # P9: per-row NA + warning instead of a hard stop. convert_df() calls this
  # function for every measure with no tryCatch, so a stop() here would abort
  # an entire pipeline run (including unrelated measures) because of one bad
  # cell. Tier-1 validation reports the issue in both correct_inputs modes.
  out_of_range <- !is.na(prop) & (prop < 0 | prop > 1)
  if (any(out_of_range)) {
    warning(sprintf(
      "es_from_prop_single_group: %d row(s) had a proportion outside [0, 1]; these proportions were set to NA.",
      sum(out_of_range)
    ), call. = FALSE)
    prop[out_of_range] <- NA_real_
  }

  # A sample of no participant has no proportion: n_sample = 0 was continuity-corrected
  # into a poolable row (raw 0.5, SE 0.5), a negative one gave NaN (2026-11-02).
  # convert_df() refuses both at Tier-1 (V52, negative input); a direct call did not.
  nn_miss <- which(!is.na(prop) & !is.na(n_sample) & n_sample > 0)

  n <- length(prop)
  prop_es <- rep(NA_real_, n)
  prop_es_se <- rep(NA_real_, n)

  if (length(nn_miss) != 0) {
    p <- prop[nn_miss]
    ns <- n_sample[nn_miss]

    p <- ifelse(reverse_prop[nn_miss], 1 - p, p)

    # correcting by 0.5 when prop = 0 or 1
    n_cases <- p * ns
    needs_correction <- (p == 0 | p == 1)
    p_corrected <- p
    p_corrected[needs_correction] <- (n_cases[needs_correction] + 0.5) / (ns[needs_correction] + 1)
    # P5: the continuity-corrected denominator n + 1 must also flow into the
    # SE for boundary rows (metafor PR/PLO convention: vi = 1/x_c + 1/(n_c - x_c)
    # with x_c = x + 0.5, n_c = n + 1); interior rows keep the raw n.
    ns_corrected <- ns
    ns_corrected[needs_correction] <- ns[needs_correction] + 1

    if (prop_to_es == "raw") {
      prop_es[nn_miss] <- p_corrected
      prop_es_se[nn_miss] <- sqrt(p_corrected * (1 - p_corrected) / ns_corrected)

    } else if (prop_to_es == "logit") {
      prop_es[nn_miss] <- log(p_corrected / (1 - p_corrected))
      prop_es_se[nn_miss] <- sqrt(1 / (ns_corrected * p_corrected * (1 - p_corrected)))

    } else if (prop_to_es == "freeman_tukey") {
      # no correction for FT
      x_ft <- ns * p
      prop_es[nn_miss] <- 0.5 * (asin(sqrt(x_ft / (ns + 1))) +
                                  asin(sqrt((x_ft + 1) / (ns + 1))))
      prop_es_se[nn_miss] <- 1 / sqrt(4 * ns + 2)
    }
  }

  # CIs
  prop_ci_lo <- prop_es - qnorm(0.975) * prop_es_se
  prop_ci_up <- prop_es + qnorm(0.975) * prop_es_se

  # bound to [0,1]
  if (prop_to_es == "raw") {
    prop_ci_lo <- pmax(0, prop_ci_lo)
    prop_ci_up <- pmin(1, prop_ci_up)
  }

  result <- data.frame(
    prop = prop_es,
    prop_se = prop_es_se,
    prop_ci_lo = prop_ci_lo,
    prop_ci_up = prop_ci_up,
    n_sample = n_sample,
    info_used = "prop_single_group"
  )

  return(result)
}


#' Convert the number of cases and the size of a single group
#'
#' @param n_cases Number of cases in the group
#' @param n_sample Total number of participants
#' @param prop_to_es Scale of the proportion, \code{"raw"} (the default), \code{"logit"} or
#'   \code{"freeman_tukey"} (see Details)
#' @param reverse_prop If `TRUE`, the proportion of non-cases, \code{1 - prop}, is analysed
#'
#' @details
#' The function computes the proportion from the numbers of cases and participants, then
#' the effect sizes as [es_from_prop_single_group()]
#' \deqn{prop = \frac{n\_cases}{n\_sample}}
#'
#' A row with `n_cases` above `n_sample` has both values set to `NA` with a warning, without
#' stopping the run.
#'
#' @return
#' The same output as [es_from_prop_single_group()]
#'
#' @export es_from_prop_single_group_counts
#'
#' @md
#'
#' @examples
#' es_from_prop_single_group_counts(n_cases = 25, n_sample = 100)
es_from_prop_single_group_counts <- function(n_cases, n_sample, prop_to_es = "raw", reverse_prop) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("n_cases", "n_sample"), environment(), "es_from_prop_single_group_counts")) {
    return(.route_empty(sys.function(), environment()))
  }
  if (missing(reverse_prop)) reverse_prop <- FALSE
  # the reverse flag is recycled with the other per-row arguments (MAIN-02)
  .a <- .recycle_rows(list(n_cases = n_cases, n_sample = n_sample, reverse_prop = reverse_prop),
                      .n_rows(n_cases, n_sample, reverse_prop),
                      "es_from_prop_single_group_counts")
  list2env(.a, environment())
  reverse_prop <- .read_flag_argument(reverse_prop, "reverse_prop", "es_from_prop_single_group_counts")

  # P9: per-row NA + warning instead of a hard stop (see
  # es_from_prop_single_group). Both members of an inconsistent pair are set
  # to NA, mirroring the Tier-1 part-total convention.
  inconsistent <- !is.na(n_cases) & !is.na(n_sample) & n_cases > n_sample
  if (any(inconsistent)) {
    warning(sprintf(
      "es_from_prop_single_group_counts: %d row(s) had n_cases > n_sample; both values were set to NA for these rows.",
      sum(inconsistent)
    ), call. = FALSE)
    n_cases[inconsistent] <- NA_real_
    n_sample[inconsistent] <- NA_real_
  }

  prop <- n_cases / n_sample

  result <- es_from_prop_single_group(prop = prop, n_sample = n_sample,
                                      prop_to_es = prop_to_es, reverse_prop = reverse_prop)

  result$info_used <- "prop_single_group_counts"

  return(result)
}
