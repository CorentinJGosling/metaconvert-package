## =============================================================================
## Standard error of measurement (SEM) as a pooled measure (measure = "sem").
##
## The SEM is a standard deviation: the within-person spread of repeated scores, in
## the instrument's own units. It is therefore meta-analysed the way a standard
## deviation is (Nakagawa et al. 2015; Senior, Viechtbauer & Nakagawa 2020): on the
## log scale, with the chi-square sampling variance of a variance estimate carried
## through the delta method,
##
##     y = ln(SEM) + 1 / (2 df),     Var(y) = 1 / (2 df),
##
## the + 1/(2 df) term removing the first-order bias of ln(s) as an estimator of
## ln(sigma). With df = n - 1 this is metafor's measure = "SDLN" applied to the SEM,
## bit for bit (pinned in tests/testthat/test-sem-measure.R). The log scale is also
## the variance-stabilising one: on the raw scale the SE is proportional to the SEM
## itself, so an inverse-variance pool leans towards the smallest SEMs.
##
## THE DEGREES OF FREEDOM (sem_df). Under the strict parallel-items normal model the
## residual behind SEM^2 = k * MSE carries (n - 1)(k - 1) df, which is what
## compute_sem(n_measurements = n_items) used and what sem_df = "nk" reproduces. On
## real Likert items that is anti-conservative: a Monte Carlo spot-check at n = 400,
## k = 10 (audit/2026-09-24-reliability-meta/scripts/05_sem_se_check.R) measured the
## reported SE at 1.00 x the empirical one for normal items, but 0.73 x for 4-point
## symmetric items and 0.50 x under an RCADS-like floor. df = n - 1 (the default,
## sem_df = "n") is conservative there (1.5 - 3 x) and exact for the test-retest
## designs the SEM exists for (k = 2 occasions gives (n - 1)(k - 1) = n - 1 anyway).
## Not on binary items that few respondents endorse: 0.54 - 0.77 x at 2 - 5% endorsement
## (D-11 of the audit of 2026-11-02), so the help pages no longer call it conservative
## without that condition.
## The truth for alpha-based SEMs on ordinal items lies between the two. Simulation
## study 13 (lot 3, 2026-09-28) measures it over formats, k and n (13b: "nk" 0.92-1.01 x
## for normal or symmetric items, 0.71-0.83 skewed, 0.48-0.59 severe floor, 0.34-0.46
## binary; "n" 1.1-3.0 x on the Likert formats, 0.86-1.12 binary) and in a pooled SDC
## (13c), where the SDC and its CI hold under both and I-squared and the prediction
## interval do not.
## =============================================================================


## ---- shared machinery ---------------------------------------------------------

.sem_check_args <- function(sem_to_es, sem_df) {
  if (!isTRUE(length(sem_to_es) == 1L && sem_to_es %in% c("log", "raw")))
    stop("'sem_to_es' must be \"log\" (default) or \"raw\".", call. = FALSE)
  if (!isTRUE(length(sem_df) == 1L && sem_df %in% c("n", "nk")))
    stop("'sem_df' must be \"n\" (default: df = n - 1) or \"nk\" (df = (n - 1)(k - 1)).",
         call. = FALSE)
  invisible(TRUE)
}

#' The prediction-interval types metafor's predict() accepts through pi.type
#'
#' Shared by sem_backtransform() and reliability_backtransform(). "riley" (t with
#' k - 2 df) is their default because it is the interval the reporting guidance asks
#' for; metafor's own default is z under test = "z" and t with k - 1 df under
#' test = "knha", which at the 3 to 10 studies of a typical COSMIN pool is visibly
#' narrower (t_1 = 12.7 against t_2 = 4.3 at k = 3).
#' @noRd
.check_pi_type <- function(pi_type) {
  if (!isTRUE(length(pi_type) == 1L && tolower(pi_type) %in% c("riley", "default", "simple", "t")))
    stop("'pi_type' must be \"riley\" (default: t with k - 2 df), \"default\" (metafor's own), ",
         "\"simple\" or \"t\".", call. = FALSE)
  invisible(TRUE)
}

#' Degrees of freedom behind an SEM's sampling variance
#' @noRd
.sem_df_value <- function(n, k, sem_df) {
  n <- suppressWarnings(as.numeric(n)); k <- suppressWarnings(as.numeric(k))
  k[is.na(k)] <- 2
  df <- if (identical(sem_df, "nk")) (n - 1) * (k - 1) else n - 1
  df[!is.finite(df) | df < 1] <- NA_real_
  df
}

#' Critical value of an SDC/MDC confidence level
#'
#' The level may be given as a proportion (0.95) or a percentage (95). The MDC67
#' convention is sqrt(2) x SEM, i.e. z = 1, so levels read as 67 or 68 map to exactly
#' 1 (2 * pnorm(1) - 1 = 0.6827 does so on its own). A missing
#' level is read as 95%, the SDC/MDC default in COSMIN and in most reports; Tier-1 V57
#' says so on the row.
#' @noRd
.sdc_z <- function(level) {
  blank <- is.na(level) | (is.character(level) & !nzchar(trimws(level)))
  if (is.character(level) || is.factor(level)) {
    # A label such as "90%" or "MDC90" on a direct call (convert_df() reads the column
    # as numeric): read its number. as.numeric() gave NA, which is the blank default,
    # so "MDC90" was read as 95% and the SEM came out 16% too small (audit 2026-10-07).
    s <- as.character(level)
    m <- regexpr("[0-9]+([.,][0-9]+)?", s)
    hit <- !is.na(m) & m > 0
    lv <- rep(NA_real_, length(s))
    lv[hit] <- as.numeric(sub(",", ".", regmatches(s, m), fixed = TRUE))
  } else {
    lv <- suppressWarnings(as.numeric(level))
  }
  unreadable <- !blank & is.na(lv)
  if (any(unreadable)) {
    warning("'sdc_level' could not be read (", paste(unique(level[unreadable]), collapse = ", "),
            "); the standard error of measurement is returned as NA for that row.",
            call. = FALSE)
  }
  big <- !is.na(lv) & lv > 1
  lv[big] <- lv[big] / 100
  lv[blank] <- 0.95
  ok <- !is.na(lv) & lv > 0 & lv < 1
  z <- rep(NA_real_, length(lv))
  z[ok] <- stats::qnorm(1 - (1 - lv[ok]) / 2)
  z[ok & lv >= 0.665 & lv <= 0.685] <- 1
  z
}

#' Fold case and map the common labels for the basis of an SEM
#'
#' "test_retest": estimated across occasions (or raters) -- an ICC, the SD of
#' test-retest differences, Bland-Altman limits of agreement. "internal_consistency":
#' SD x sqrt(1 - alpha or omega), one occasion with the items as the replications,
#' which COSMIN rates "inadequate" as a measurement-error estimate because it ignores
#' occasion (transient) error. Same contract as .normalise_omega_estimator(): an
#' unreadable value warns and falls back to "unspecified", which the mixing flag (E9)
#' does not count as a level. The table is a constant so that .label_unrecognised()
#' (V61) reads the same one; accents are folded and a cell saying the basis was not
#' reported is "unspecified" without the warning.
#' @noRd
.sem_basis_map <- c(
  testretest = "test_retest", retest = "test_retest", icc = "test_retest",
  icctestretest = "test_retest", occasion = "test_retest", occasions = "test_retest",
  stability = "test_retest", temporal = "test_retest", interrater = "test_retest",
  intrarater = "test_retest", rater = "test_retest", sddiff = "test_retest",
  loa = "test_retest", limitsofagreement = "test_retest", blandaltman = "test_retest",
  internalconsistency = "internal_consistency", alpha = "internal_consistency",
  cronbach = "internal_consistency", cronbachalpha = "internal_consistency",
  omega = "internal_consistency", mcdonaldomega = "internal_consistency",
  unspecified = "unspecified", unknown = "unspecified", notreported = "unspecified",
  nr = "unspecified", na = "unspecified", none = "unspecified"
)

.normalise_sem_basis <- function(x, warn = TRUE) {
  r <- .label_resolve(x, .sem_basis_map)
  raw <- r$raw
  out <- r$out
  bad <- which(r$bad)
  if (length(bad) && isTRUE(warn)) {
    warning(paste0(
      "Unrecognised sem_basis value(s): '", paste(unique(raw[bad]), collapse = "', '"),
      "'. Treated as 'unspecified'. Recognised values are 'test_retest' and ",
      "'internal_consistency' (case-insensitive; 'ICC test-retest', 'retest', ",
      "'Cronbach alpha', 'omega' and similar are also accepted)."))
  }
  out[is.na(out)] <- "unspecified"
  out
}

#' Put natural-scale SEMs on the analysis scale, with their standard errors
#'
#' Standard-error precedence is the reliability routes' (es_from_cronbach_alpha(),
#' es_from_omega(), es_from_icc()): a reported natural-scale SE (delta-mapped), then a
#' reported CI read at its BOUNDS, then the df-based variance. The log-scale bias
#' correction + 1/(2 df) is applied whenever df is known, whatever set the SE, and a
#' reported interval goes through the same forward map as the point: its bounds are
#' handed back at ln(bound) + 1/(2 df). Handing them back at ln(bound) alone put the
#' corrected point outside an interval whose upper side was narrower than the
#' correction (sem = 2 [1.5, 2.05] at n = 10 read 0.749 against [0.405, 0.718]), and
#' Tier-2 then called a valid row [INVALID]. Translating an EXACT chi-square interval
#' this way costs a little coverage (0.935 at n = 10, 0.945 at n = 30, 0.949 at
#' n = 100); leaving the point uncorrected instead would bias the pooled log SEM by
#' -1/(2 df) on every row that reports an interval. The width, hence the SE and the
#' weight, is unchanged.
#' @noRd
.sem_output <- function(sem, df, se_nat, ci_lo, ci_up, sem_to_es, basis, type,
                        n_sample, info_used) {
  n <- length(sem)
  z975 <- stats::qnorm(0.975)
  sem <- suppressWarnings(as.numeric(sem))
  valid <- is.finite(sem) & sem > 0
  se_nat <- .positive_or_na(se_nat)
  lo <- .ci_lower(ci_lo, ci_up); up <- .ci_upper(ci_lo, ci_up)
  ci_ok <- valid & is.finite(lo) & is.finite(up) & lo > 0 & up > lo & sem >= lo & sem <= up

  fwd <- if (identical(sem_to_es, "log")) log else identity
  es <- rep(NA_real_, n); es[valid] <- fwd(sem[valid])
  se <- rep(NA_real_, n); src <- rep(NA_character_, n)

  i1 <- valid & !is.na(se_nat)
  se[i1] <- if (identical(sem_to_es, "log")) se_nat[i1] / sem[i1] else se_nat[i1]
  src[i1] <- "reported_se"
  i2 <- ci_ok & is.na(se)
  se[i2] <- (fwd(up[i2]) - fwd(lo[i2])) / (2 * z975)
  src[i2] <- "reported_ci"
  i3 <- valid & is.na(se) & is.finite(df)
  se[i3] <- if (identical(sem_to_es, "log")) sqrt(1 / (2 * df[i3])) else sem[i3] * sqrt(1 / (2 * df[i3]))
  src[i3] <- "df"

  bc <- rep_len(if (identical(sem_to_es, "log")) ifelse(is.finite(df), 1 / (2 * df), 0) else 0, n)
  es <- es + bc
  es_ci_lo <- es - z975 * se
  es_ci_up <- es + z975 * se
  back <- ci_ok & !is.na(se)
  es_ci_lo[back] <- fwd(lo[back]) + bc[back]; es_ci_up[back] <- fwd(up[back]) + bc[back]

  data.frame(
    sem = es, sem_se = se, sem_ci_lo = es_ci_lo, sem_ci_up = es_ci_up,
    sem_natural = ifelse(valid, sem, NA_real_), sem_df = df, sem_se_source = src,
    sem_basis = basis, sem_type = type, n_sample = n_sample, info_used = info_used,
    stringsAsFactors = FALSE)
}


## ---- routes -----------------------------------------------------------------------

#' Standard error of measurement (SEM) reported by the study
#'
#' Puts a reported SEM on the analysis scale of \code{convert_df(measure = "sem")},
#' by default the log scale \eqn{\ln(SEM) + 1/(2\,df)} with variance
#' \eqn{1/(2\,df)}. The standard error comes from the reported \code{sem_se} or
#' confidence interval when there is one, otherwise from the degrees of freedom set
#' by \code{sem_df}.
#'
#' @param sem standard error of measurement, in the instrument's units (natural scale)
#' @param sem_se standard error of the SEM, natural scale (optional)
#' @param sem_ci_lo,sem_ci_up 95% confidence interval of the SEM, natural scale (optional)
#' @param n_sample number of participants the SEM was estimated on
#' @param n_measurements number of occasions or raters (k) behind a test-retest or
#'   inter-rater SEM; used only under \code{sem_df = "nk"}. Default 2 when missing.
#' @param n_items number of items; used as k under \code{sem_df = "nk"} when
#'   \code{sem_basis} says the SEM came from internal consistency.
#' @param sem_basis how the study obtained its SEM: \code{"test_retest"} (across
#'   occasions or raters: ICC, SD of differences, limits of agreement) or
#'   \code{"internal_consistency"} (SD x sqrt(1 - alpha or omega)); anything else, or
#'   blank, is \code{"unspecified"}. Under the default \code{sem_df = "n"} it changes no
#'   number; under \code{sem_df = "nk"} it decides which k enters the degrees of freedom
#'   (\code{n_items} for an internal-consistency SEM, \code{n_measurements} otherwise). A
#'   pool mixing the two bases is flagged by \code{summary(flags = TRUE)}
#'   (\code{[INFO] Pool mixes SEM bases}).
#' @param sem_to_es \code{"log"} (default): the analysis scale is
#'   \eqn{\ln(SEM) + 1/(2\,df)} with variance \eqn{1/(2\,df)} (metafor's \code{"SDLN"} at
#'   \eqn{df = n - 1}); \code{"raw"}: the SEM itself, with the delta-method SE
#'   \eqn{SEM/\sqrt{2\,df}}, kept for reproducing raw-scale pools.
#' @param sem_df degrees of freedom behind the SEM's sampling variance: \code{"n"}
#'   (default) \eqn{df = n - 1}; \code{"nk"} \eqn{df = (n - 1)(k - 1)}. See Details.
#'
#' @details
#' An SEM is a standard deviation, so it is pooled on the log scale, where its sampling
#' variance does not depend on the SEM itself (Nakagawa et al., 2015). On the raw scale
#' the standard error is proportional to the SEM, and an inverse-variance pool leans
#' towards the studies with the smallest SEMs. \code{\link{sem_backtransform}} returns a
#' pooled log SEM to score units and gives the smallest detectable change at any level:
#' SDC95, SDC90 and SDC67 are the same pooled SEM times 1.96 sqrt(2), 1.645 sqrt(2) and
#' sqrt(2), so one meta-analysis is enough.
#'
#' For a test-retest SEM on two occasions, both \code{sem_df} options give
#' \eqn{df = n - 1}. They differ for an SEM from more occasions or raters, and above all
#' for one from alpha or omega, where the strict parallel-items model gives
#' \eqn{df = (n - 1)(k - 1)} with k the number of items. That model is optimistic for
#' skewed or binary items, where \code{"nk"} gives too small a standard error and can
#' inflate the heterogeneity of a pool. The default \code{"n"} is conservative for
#' Likert-type items, but it too can give too small a standard error for binary items
#' that few respondents endorse, whose score distribution is strongly skewed.
#' \code{"nk"} reproduces the strict model, as does
#' \code{\link{compute_sem}(n_measurements = n_items)}.
#'
#' The standard error comes from a reported \code{sem_se}, then from a reported
#' interval (returned at its bounds), and otherwise from the degrees of freedom;
#' \code{sem_se_source} says which, and \code{sem_natural} keeps the SEM in score
#' units. On the log scale, the bounds of a reported interval take the same
#' \eqn{1/(2\,df)} correction as the SEM, so the estimate stays inside the interval and
#' the weight is unchanged.
#'
#' An SEM is in the units of the instrument, so a pool must hold one version and one
#' scoring of it (raw scores and T-scores cannot be pooled). The package cannot check
#' this: split the analysis by version and scoring.
#'
#' @references
#' de Vet, H. C. W., Terwee, C. B., Knol, D. L., & Bouter, L. M. (2006). When to use
#' agreement versus reliability measures. Journal of Clinical Epidemiology, 59(10),
#' 1033-1039.
#'
#' Nakagawa, S., Poulin, R., Mengersen, K., et al. (2015). Meta-analysis of variation:
#' ecological and evolutionary applications and beyond. Methods in Ecology and
#' Evolution, 6(2), 143-152.
#'
#' @return A data.frame with the analysis-scale \code{sem}, \code{sem_se},
#'   \code{sem_ci_lo}, \code{sem_ci_up}, the natural-scale \code{sem_natural}, the
#'   \code{sem_df} used, \code{sem_se_source}, \code{sem_basis}, \code{sem_type},
#'   \code{n_sample} and \code{info_used}.
#' @export es_from_sem
#' @md
#' @examples
#' es_from_sem(sem = 2.1, n_sample = 120)
#' es_from_sem(sem = 2.1, sem_ci_lo = 1.9, sem_ci_up = 2.4, n_sample = 120)
es_from_sem <- function(sem, sem_se, sem_ci_lo, sem_ci_up, n_sample, n_measurements,
                        n_items, sem_basis, sem_to_es = "log", sem_df = "n") {
  sem_to_es <- .fold_choice(sem_to_es)   # case and spaces, as convert_df() (Q5)
  sem_df <- .fold_choice(sem_df)
  .sem_check_args(sem_to_es, sem_df)
  if (missing(sem_se)) sem_se <- NA_real_
  if (missing(sem_ci_lo)) sem_ci_lo <- NA_real_
  if (missing(sem_ci_up)) sem_ci_up <- NA_real_
  if (missing(n_sample)) n_sample <- NA_real_
  if (missing(n_measurements)) n_measurements <- NA_real_
  if (missing(n_items)) n_items <- NA_real_
  if (missing(sem_basis)) sem_basis <- NA_character_
  args <- list(sem = sem, sem_se = sem_se, sem_ci_lo = sem_ci_lo, sem_ci_up = sem_ci_up,
               n_sample = n_sample, n_measurements = n_measurements,
               n_items = n_items, sem_basis = sem_basis)
  len <- max(lengths(args))
  a <- .recycle_rows(args, len, "es_from_sem")
  basis <- .normalise_sem_basis(a$sem_basis)
  k <- ifelse(basis == "internal_consistency", a$n_items, a$n_measurements)
  .sem_output(a$sem, .sem_df_value(a$n_sample, k, sem_df), a$sem_se, a$sem_ci_lo,
              a$sem_ci_up, sem_to_es, basis = basis, type = rep(NA_character_, len),
              n_sample = a$n_sample, info_used = "sem")
}

#' Smallest detectable change (SDC / MDC) reported by the study
#'
#' Converts a reported SDC (also called MDC or minimal detectable change) back to the
#' SEM it was computed from, \eqn{SEM = SDC / (z \sqrt{2})}, and hands it to the same
#' analysis scale as \code{\link{es_from_sem}}.
#'
#' @inheritParams es_from_sem
#' @param sdc smallest detectable change, in the instrument's units
#' @param sdc_level its confidence level: 95, 90 or 67 (or 0.95, 0.90, 0.67). The MDC67
#'   convention is \eqn{\sqrt{2} \times SEM}, so 67/68 read as z = 1. A missing level is
#'   read as 95%, and \code{summary(flags = TRUE)} says so
#'   (\code{[INFO] 'sdc' reported without 'sdc_level'}).
#' @param sdc_ci_lo,sdc_ci_up 95% confidence interval of the SDC (optional), rescaled
#'   with it.
#' @return As \code{\link{es_from_sem}}, with \code{info_used = "sdc"}.
#' @export es_from_sdc
#' @md
#' @examples
#' es_from_sdc(sdc = 5.7, sdc_level = 95, n_sample = 400)
es_from_sdc <- function(sdc, sdc_level, sdc_ci_lo, sdc_ci_up, n_sample, n_measurements,
                        n_items, sem_basis, sem_to_es = "log", sem_df = "n") {
  sem_to_es <- .fold_choice(sem_to_es)   # case and spaces, as convert_df() (Q5)
  sem_df <- .fold_choice(sem_df)
  .sem_check_args(sem_to_es, sem_df)
  if (missing(sdc_level)) sdc_level <- NA_real_
  if (missing(sdc_ci_lo)) sdc_ci_lo <- NA_real_
  if (missing(sdc_ci_up)) sdc_ci_up <- NA_real_
  if (missing(n_sample)) n_sample <- NA_real_
  if (missing(n_measurements)) n_measurements <- NA_real_
  if (missing(n_items)) n_items <- NA_real_
  if (missing(sem_basis)) sem_basis <- NA_character_
  args <- list(sdc = sdc, sdc_level = sdc_level, sdc_ci_lo = sdc_ci_lo, sdc_ci_up = sdc_ci_up,
               n_sample = n_sample, n_measurements = n_measurements,
               n_items = n_items, sem_basis = sem_basis)
  len <- max(lengths(args))
  a <- .recycle_rows(args, len, "es_from_sdc")
  mult <- .sdc_z(a$sdc_level) * sqrt(2)
  basis <- .normalise_sem_basis(a$sem_basis)
  k <- ifelse(basis == "internal_consistency", a$n_items, a$n_measurements)
  .sem_output(suppressWarnings(as.numeric(a$sdc)) / mult, .sem_df_value(a$n_sample, k, sem_df),
              rep(NA_real_, len), a$sdc_ci_lo / mult, a$sdc_ci_up / mult, sem_to_es,
              basis = basis, type = rep(NA_character_, len), n_sample = a$n_sample,
              info_used = "sdc")
}

#' SEM from the SD of test-retest differences or from Bland-Altman limits of agreement
#'
#' \eqn{SEM = SD_{diff} / \sqrt{2}}, the consistency-type SEM of de Vet et al. (2006).
#' When only the 95% limits of agreement are reported, \eqn{SD_{diff}} is recovered as
#' \eqn{(LoA_{up} - LoA_{lo}) / (2 \times 1.96)}; the limits' centre, the mean
#' difference, is the systematic bias between occasions and does not enter the SEM
#' (the width of the limits does not depend on it).
#' Two occasions, so \eqn{df = n - 1} whatever \code{sem_df} says.
#'
#' @references
#' de Vet, H. C. W., Terwee, C. B., Knol, D. L., & Bouter, L. M. (2006). When to use
#' agreement versus reliability measures. Journal of Clinical Epidemiology, 59(10),
#' 1033-1039.
#'
#' @inheritParams es_from_sem
#' @param sd_diff standard deviation of the test-retest differences
#' @param loa_lo,loa_up 95% Bland-Altman limits of agreement of the differences
#' @return As \code{\link{es_from_sem}}, with \code{info_used = "sd_diff"},
#'   \code{sem_basis = "test_retest"} and \code{sem_type = "consistency"}.
#' @export es_from_sd_diff
#' @md
#' @examples
#' es_from_sd_diff(sd_diff = 3.0, n_sample = 80)
#' es_from_sd_diff(loa_lo = -6.3, loa_up = 5.5, n_sample = 80)
es_from_sd_diff <- function(sd_diff, loa_lo, loa_up, n_sample, sem_to_es = "log") {
  sem_to_es <- .fold_choice(sem_to_es)   # case and spaces, as convert_df() (Q5)
  .sem_check_args(sem_to_es, "n")
  if (missing(sd_diff)) sd_diff <- NA_real_
  if (missing(loa_lo)) loa_lo <- NA_real_
  if (missing(loa_up)) loa_up <- NA_real_
  if (missing(n_sample)) n_sample <- NA_real_
  len <- max(length(sd_diff), length(loa_lo), length(loa_up), length(n_sample))
  a <- .recycle_rows(list(sd_diff = sd_diff, loa_lo = loa_lo, loa_up = loa_up,
                          n_sample = n_sample), len, "es_from_sd_diff")
  sdd <- .positive_or_na(a$sd_diff)
  from_loa <- is.na(sdd) & is.finite(a$loa_lo) & is.finite(a$loa_up)
  sdd[from_loa] <- .ci_width(a$loa_lo[from_loa], a$loa_up[from_loa]) / (2 * stats::qnorm(0.975))
  sdd <- .positive_or_na(sdd)
  .sem_output(sdd / sqrt(2), .sem_df_value(a$n_sample, 2, "n"), rep(NA_real_, len),
              rep(NA_real_, len), rep(NA_real_, len), sem_to_es,
              basis = rep("test_retest", len), type = rep("consistency", len),
              n_sample = a$n_sample, info_used = "sd_diff")
}

#' SEM from the score SD and a reliability coefficient
#'
#' \eqn{SEM = SD \sqrt{1 - \rho}}, with \eqn{\rho} an ICC (test-retest or inter-rater),
#' Cronbach's alpha or McDonald's omega.
#'
#' @inheritParams es_from_sem
#' @param scale_sd standard deviation of the scale score in the same sample
#' @param reliability the reliability coefficient (single-measurement ICC, alpha or
#'   omega). An average-measures ICC (\code{icc_type} ICC(2,k) / ICC(3,k)) is first
#'   converted to a single-measurement ICC with the Spearman-Brown formula, since the
#'   SEM of interest is that of a single score.
#' @param k number of occasions or raters (ICC) or of items (alpha, omega): the k of
#'   \code{sem_df = "nk"}, and of the conversion of an average-measures ICC. For an ICC
#'   whose \code{icc_type} gives the number of measurements (\code{"ICC(2,3)"}), that
#'   number is used when \code{k} is missing, and a different \code{k} gives \code{NA}. An
#'   average-measures ICC with no number of measurements gives \code{NA}, with a warning.
#' @param reliability_type \code{"icc"}, \code{"alpha"} or \code{"omega"} (case and
#'   surrounding spaces are ignored).
#' @param icc_type ICC type, as in \code{\link{es_from_icc}} (default agreement).
#' @param alpha_type,omega_matrix,omega_type the type of coefficient, as in
#'   \code{\link{es_from_cronbach_alpha}} and \code{\link{es_from_omega}} (optional). A
#'   coefficient that is not the reliability of the observed score gives no SEM: see
#'   Details. A value that cannot be read is treated as unspecified, with a warning.
#' @param retest_mean_diff the mean difference between the two occasions of a test-retest
#'   ICC (\eqn{\bar d}, either sign), optional. With an absolute-agreement ICC measured on
#'   two occasions (\code{k = 2} or missing) the SEM becomes
#'   \eqn{\sqrt{SD^2 + \bar d^2 / 2} \sqrt{1 - ICC}}, the agreement SEM, where
#'   \eqn{SD \sqrt{1 - ICC}} alone sits below it. \code{scale_sd} is then the SD of one
#'   occasion or the SDs of the two occasions pooled, not the SD of all the scores of both
#'   occasions taken together (see Details). Ignored for a consistency ICC, for more than
#'   two occasions and for alpha and omega.
#'
#' @details
#' An ICC-based SEM measures error across occasions or raters. An alpha- or
#' omega-based SEM uses a single occasion, with the items as replications: it counts
#' item-specific variance as error and ignores day-to-day error, while a test-retest
#' SEM does the reverse (Schmidt, Le & Ilies, 2003), so neither is systematically
#' smaller. The COSMIN
#' Risk of Bias checklist rates the internal-consistency SEM as inadequate for
#' measurement error. Both kinds are returned, \code{sem_basis} says which, and
#' \code{summary(flags = TRUE)} notes internal-consistency SEMs and pools that mix the
#' two kinds.
#'
#' The COSMIN guideline gives \eqn{SD \sqrt{1 - ICC}}, computed with an
#' absolute-agreement ICC and the SD pooled over the test and retest scores, as the
#' agreement SEM (Mokkink et al., 2024). When the occasions differ systematically, the
#' product falls short of the agreement SEM whichever SD is used. The SD of one occasion,
#' or the SDs of the two occasions pooled, leaves out the variance of the systematic
#' difference between the occasions (7.93 against 8.15 in the example of de Vet et al.,
#' 2006), and the SD of all the scores of both occasions taken together contains only
#' half of that variance. For two occasions, give the mean difference between them in
#' \code{retest_mean_diff}, with \code{scale_sd} the SD of one occasion or the SDs of the
#' two occasions pooled: the SEM becomes \eqn{\sqrt{SD^2 + \bar d^2/2} \sqrt{1 - ICC}},
#' the agreement SEM. With the SD of all the scores, which already contains part of the
#' difference, this correction would overstate the SEM.
#' Neither form repairs the standard error when the occasions are a random facet: the
#' occasion variance then rests on a single degree of freedom, and the standard error
#' is too small, more so as n grows. \code{summary(flags = TRUE)} notes this on
#' agreement rows.
#'
#' \eqn{SD \sqrt{1 - \rho}} is the SEM of a score only when \eqn{\rho} is the
#' reliability of that score. No SEM is returned from an ordinal (polychoric) alpha or
#' omega, which are reliabilities of latent responses (Chalmers, 2018), from
#' omega_hierarchical or omega_hierarchical_subscale, which count the group factors as
#' error, or from the asymptotic omega; \code{summary(flags = TRUE)} names each such
#' row. A categorical omega (Green & Yang, 2009) is on the observed-score metric and is
#' used. A coefficient outside \eqn{[0, 1)} gives no SEM.
#'
#' @references
#' Chalmers, R. P. (2018). On misconceptions and the limited usefulness of ordinal alpha.
#' Educational and Psychological Measurement, 78(6), 1056-1071.
#'
#' de Vet, H. C. W., Terwee, C. B., Knol, D. L., & Bouter, L. M. (2006). When to use
#' agreement versus reliability measures. Journal of Clinical Epidemiology, 59(10),
#' 1033-1039.
#'
#' Green, S. B., & Yang, Y. (2009). Reliability of summed item scores using structural
#' equation modeling: An alternative to coefficient alpha. Psychometrika, 74(1), 155-167.
#'
#' Mokkink, L. B., Elsman, E. B. M., & Terwee, C. B. (2024). COSMIN guideline for
#' systematic reviews of patient-reported outcome measures version 2.0. Quality of Life
#' Research, 33(11), 2929-2939. doi:10.1007/s11136-024-03761-6. The user manual of the
#' same version is available from www.cosmin.nl.
#'
#' Schmidt, F. L., Le, H., & Ilies, R. (2003). Beyond alpha: An empirical examination of
#' the effects of different sources of measurement error on reliability estimates for
#' measures of individual-differences constructs. Psychological Methods, 8(2), 206-224.
#'
#' @return As \code{\link{es_from_sem}}, with \code{info_used} \code{"sd_icc"},
#'   \code{"sd_alpha"} or \code{"sd_omega"}.
#' @export es_from_sd_reliability
#' @md
#' @examples
#' es_from_sd_reliability(scale_sd = 5.4, reliability = 0.86, n_sample = 214, k = 2,
#'                        reliability_type = "icc", icc_type = "agreement")
#' # the same, with the mean difference between the two occasions (agreement SEM)
#' es_from_sd_reliability(scale_sd = 5.4, reliability = 0.86, n_sample = 214, k = 2,
#'                        reliability_type = "icc", icc_type = "agreement",
#'                        retest_mean_diff = -1.2)
#' es_from_sd_reliability(scale_sd = 5.4, reliability = 0.87, n_sample = 1562, k = 10,
#'                        reliability_type = "alpha")
es_from_sd_reliability <- function(scale_sd, reliability, n_sample, k,
                                   reliability_type = c("icc", "alpha", "omega"),
                                   icc_type, alpha_type, omega_matrix, omega_type,
                                   retest_mean_diff,
                                   sem_to_es = "log", sem_df = "n") {
  sem_to_es <- .fold_choice(sem_to_es)   # case and spaces, as convert_df() (Q5)
  sem_df <- .fold_choice(sem_df)
  .sem_check_args(sem_to_es, sem_df)
  # case and spaces folded before the check, as the other options (mM-01 of the audit of
  # 2026-11-07); the default, the vector of the three choices, goes to match.arg() as is
  if (length(reliability_type) == 1L) reliability_type <- .fold_choice(reliability_type)
  reliability_type <- match.arg(reliability_type)
  if (missing(n_sample)) n_sample <- NA_real_
  if (missing(k)) k <- NA_real_
  if (missing(icc_type)) icc_type <- NA_character_
  if (missing(alpha_type)) alpha_type <- NA_character_
  if (missing(omega_matrix)) omega_matrix <- NA_character_
  if (missing(omega_type)) omega_type <- NA_character_
  if (missing(retest_mean_diff)) retest_mean_diff <- NA_real_
  args <- list(scale_sd = scale_sd, reliability = reliability, n_sample = n_sample, k = k,
               icc_type = icc_type, alpha_type = alpha_type, omega_matrix = omega_matrix,
               omega_type = omega_type, retest_mean_diff = retest_mean_diff)
  len <- max(lengths(args))
  a <- .recycle_rows(args, len, "es_from_sd_reliability")
  sd_ok <- .positive_or_na(a$scale_sd)
  rho <- suppressWarnings(as.numeric(a$reliability))
  kk <- suppressWarnings(as.numeric(a$k))
  type <- rep(NA_character_, len)
  if (identical(reliability_type, "icc")) {
    # An unreadable label warns on a direct call (D-12, audit 2026-11-02): it decides
    # the Spearman-Brown step-down, so read as the default single-measures agreement it
    # gave a 37% too small SEM in silence. convert_df() stores the column normalised (an
    # unreadable cell as a blank, which V49 names), so its runs do not see the warning.
    # The k an ICC(a,b) label states fills a blank k, and a label that disagrees with k
    # leaves the row without an SEM, as in es_from_icc() (Q-P3-1 of the audit of
    # 2026-11-06). convert_df() fills n_measurements before it stores the label normalised.
    lk <- .icc_k_from_label(a$icc_type, kk)
    .icc_k_clash_warning(a$icc_type, kk, lk$clash, what = "ICC")
    kk[lk$filled] <- lk$label_k[lk$filled]
    it <- .normalise_icc_type(a$icc_type, warn = FALSE)
    rho[.icc_is_average(it) & lk$clash] <- NA_real_
    avg <- .icc_is_average(it) & is.finite(kk) & kk >= 2 & is.finite(rho)
    # the label warnings say "converted" only of the rows stepped down, and an average row
    # without k is named, as in compute_sem() (mC-03 of the audit of 2026-11-07)
    .icc_type_warn(a$icc_type, converted = avg)
    .icc_no_k_warning(.icc_is_average(it) & is.finite(rho) & !avg, arg = "k", what = "SEM")
    rho[avg] <- .icc_step_down(rho[avg], kk[avg])
    rho[.icc_is_average(it) & !avg] <- NA_real_         # an average ICC needs its k
    type <- ifelse(.icc_is_agreement(it), "agreement", "consistency")
    basis <- rep("test_retest", len)
    info <- "sd_icc"
    # The agreement SEM with the mean retest difference (lot 3, A7; audit script 62):
    # (SD^2 + d^2/2 - MSE/n)(1 - ICC_A) is the variance-component agreement SEM^2
    # exactly at k = 2, so adding d^2/2 to the pooled SD^2 recovers the occasion variance
    # that SD x sqrt(1 - ICC_A) leaves out (1 to 5% low at 2 to 10% occasion variance).
    # Agreement ICCs only (a consistency ICC's SD^2 (1 - ICC_C) is already MSE), two
    # occasions only (d is the contrast of two).
    dbar <- suppressWarnings(as.numeric(a$retest_mean_diff))
    use_d <- type == "agreement" & is.finite(dbar) & (is.na(kk) | kk == 2)
    sd_ok[use_d] <- sqrt(sd_ok[use_d]^2 + dbar[use_d]^2 / 2)
  } else {
    basis <- rep("internal_consistency", len)
    info <- if (identical(reliability_type, "alpha")) "sd_alpha" else "sd_omega"
    # SD x sqrt(1 - rho) is the SEM of the score whose SD is scale_sd only when rho is
    # THAT score's reliability. An ordinal (polychoric) alpha or omega is the reliability
    # of latent item responses, above the observed score's; omega_h and omega_HS count
    # the group factors as error; the asymptotic omega is that of an infinitely long
    # test. Measured on the COLIVE RCADS sheet: 34 such rows gave an "SEM" with nothing
    # but the generic C11 note (audit 2026-09-27, C-1). V59 names the refused rows.
    # The three labels decide whether an SEM is returned, as icc_type decides the
    # step-down, so an unreadable one warns on a direct call as icc_type does (nC-03 of
    # the audit of 2026-11-06; D-12 had given the warning to icc_type alone). convert_df()
    # stores the columns normalised, and V61 names such a cell there, so its runs do not
    # see the warning.
    not_score <- if (identical(reliability_type, "alpha")) {
      .normalise_alpha_type(a$alpha_type, warn = TRUE) %in% "polychoric"
    } else {
      .normalise_omega_matrix(a$omega_matrix, warn = TRUE) %in% "polychoric" |
        .normalise_omega_type(a$omega_type, warn = TRUE) %in%
          c("hierarchical", "hierarchical_subscale", "asymptotic")
    }
    rho[not_score] <- NA_real_
  }
  rho[!is.finite(rho) | rho < 0 | rho >= 1] <- NA_real_
  .sem_output(sd_ok * sqrt(1 - rho), .sem_df_value(a$n_sample, kk, sem_df),
              rep(NA_real_, len), rep(NA_real_, len), rep(NA_real_, len), sem_to_es,
              basis = basis, type = type, n_sample = a$n_sample, info_used = info)
}


## ---- back-transformation ------------------------------------------------------

#' Back-transform a pooled SEM and derive the smallest detectable change
#'
#' Maps estimates on the \code{measure = "sem"} analysis scale back to the SEM in score
#' units, with the confidence and prediction intervals, and derives the smallest
#' detectable change \eqn{SDC = z \sqrt{2} \times SEM} at the requested level. The SDC is a
#' known multiple of the SEM, so its intervals are the SEM intervals rescaled: SDC95,
#' SDC90 and SDC67 need one meta-analysis, not three.
#'
#' @param x estimates on the analysis scale, an intercept-only \code{metafor::rma} fit, or
#'   \code{predict()} output from one. A fit with one between-study variance per level of a
#'   factor (such as \code{struct = "DIAG"}) or a location-scale model (\code{rma()} with
#'   \code{scale}) is refused, as in \code{\link{sdc_mic_probability}}.
#' @param ci_lo,ci_up confidence bounds on the analysis scale, when \code{x} is numeric.
#' @param level confidence level of the SDC: 0.95 (default), 0.90, or 0.67 for the MDC67
#'   (\eqn{\sqrt{2} \times SEM}); percentages are accepted.
#' @param sem_to_es the analysis scale the estimates are on, as passed to
#'   \code{\link{convert_df}}: \code{"log"} (default) or \code{"raw"}.
#' @inheritParams reliability_backtransform
#' @param z the critical value behind the SDC multiplier \eqn{z \sqrt{2}}. By default it
#'   is the normal quantile of \code{level} (1.96, 1.6449, and exactly 1 for the MDC67).
#'   Give it explicitly to reproduce a report that rounds it, such as an MDC90 computed
#'   with 1.64; \code{level} is then returned as the level that \code{z} implies.
#' @return A data.frame: \code{sem}, \code{sem_ci_lo}, \code{sem_ci_up}, \code{sdc},
#'   \code{sdc_ci_lo}, \code{sdc_ci_up}, and, when \code{x} carries them, the prediction
#'   bounds \code{sem_pi_lo}, \code{sem_pi_up}, \code{sdc_pi_lo}, \code{sdc_pi_up}.
#' @details
#' To reproduce a published meta-analysis of the MDC95 on the raw scale, with Wald
#' intervals and a normal prediction interval (for example Wang et al., 2026, on the
#' PHQ-9), enter each study's SDC and interval (\code{sdc}, \code{sdc_level},
#' \code{sdc_ci_lo}, \code{sdc_ci_up}) in
#' \code{convert_df(measure = "sem", sem_to_es = "raw")}, fit
#' \code{metafor::rma(method = "REML", test = "z")}, and call this function with
#' \code{sem_to_es = "raw"} and \code{pi_type = "default"} (and \code{z = 1.64} for an
#' MDC90 computed with 1.64). A standard error that a study bootstrapped from its own
#' data cannot be reproduced without that study's interval.
#' @references
#' Higgins, J. P. T., Thompson, S. G., & Spiegelhalter, D. J. (2009). A re-evaluation of
#' random-effects meta-analysis. Journal of the Royal Statistical Society: Series A,
#' 172(1), 137-159.
#'
#' Riley, R. D., Higgins, J. P. T., & Deeks, J. J. (2011). Interpretation of random
#' effects meta-analyses. BMJ, 342, d549.
#'
#' Wang, Y., Wu, Y., Gonzalez-Dominguez, N. P., et al. (2026). Minimal detectable change
#' of the Patient Health Questionnaire-9, Patient Health Questionnaire-8, and Patient
#' Health Questionnaire-2: individual patient data meta-analysis. BMJ, 394, e100119.
#' @export sem_backtransform
#' @md
#' @examples
#' sem_backtransform(log(2.1), log(1.9), log(2.3))
#' # an MDC90 reported with the rounded quantile 1.64
#' sem_backtransform(log(2.1), level = 0.90, z = 1.64)
sem_backtransform <- function(x, ci_lo, ci_up, level = 0.95, sem_to_es = "log",
                              pi_type = "riley", z = NULL) {
  sem_to_es <- .fold_choice(sem_to_es)   # case and spaces, as convert_df() (Q5)
  pi_type <- .fold_choice(pi_type)       # likewise (mM-01 of the audit of 2026-11-07)
  .sem_check_args(sem_to_es, "n")
  .check_pi_type(pi_type)
  if (is.null(z)) {
    z <- .sdc_z(level)
    if (length(z) != 1L || is.na(z))
      stop("'level' must be a single confidence level in (0, 1) or a percentage.", call. = FALSE)
  } else if (!(is.numeric(z) && length(z) == 1L && is.finite(z) && z > 0)) {
    stop("'z' must be a single positive number (the critical value of the SDC).", call. = FALSE)
  }
  pi_lo <- pi_up <- NULL
  if (inherits(x, "rma")) {
    fit <- x
    int_only <- if (!is.null(fit$int.only)) isTRUE(fit$int.only) else isTRUE(length(fit$beta) == 1L)
    if (!int_only)
      stop("'x' is a meta-regression, which has no single pooled SEM to back-transform. ",
           "Pass predict(x) or predict(x, newmods = ...) instead.", call. = FALSE)
    # a location-scale model or one tau2 per level of a factor: the refusal of the
    # heterogeneity helpers, not an internal R error on the prediction interval (mC-02 of
    # the audit of 2026-11-07)
    .check_rma_one_tau2(fit)
    x <- as.numeric(fit$beta[1]); ci_lo <- as.numeric(fit$ci.lb[1]); ci_up <- as.numeric(fit$ci.ub[1])
    pred <- try(stats::predict(fit, pi.type = pi_type), silent = TRUE)
    if (!inherits(pred, "try-error") && !is.null(pred$pi.lb)) {
      pi_lo <- as.numeric(pred$pi.lb); pi_up <- as.numeric(pred$pi.ub)
    }
  } else if (inherits(x, "list.rma") || (is.list(x) && !is.null(x[["pred"]]))) {
    pred <- x
    x <- as.numeric(pred[["pred"]])
    ci_lo <- if (is.null(pred[["ci.lb"]])) rep(NA_real_, length(x)) else as.numeric(pred[["ci.lb"]])
    ci_up <- if (is.null(pred[["ci.ub"]])) rep(NA_real_, length(x)) else as.numeric(pred[["ci.ub"]])
    if (!is.null(pred[["pi.lb"]])) { pi_lo <- as.numeric(pred[["pi.lb"]]); pi_up <- as.numeric(pred[["pi.ub"]]) }
  }
  x <- as.numeric(x)
  if (missing(ci_lo) || is.null(ci_lo)) ci_lo <- rep(NA_real_, length(x))
  if (missing(ci_up) || is.null(ci_up)) ci_up <- rep(NA_real_, length(x))
  a <- .recycle_rows(list(ci_lo = as.numeric(ci_lo), ci_up = as.numeric(ci_up)), length(x),
                     "sem_backtransform")
  bt <- if (identical(sem_to_es, "log")) exp else identity
  mult <- z * sqrt(2)
  out <- data.frame(sem = bt(x), sem_ci_lo = bt(a$ci_lo), sem_ci_up = bt(a$ci_up))
  if (!is.null(pi_lo)) { out$sem_pi_lo <- bt(pi_lo); out$sem_pi_up <- bt(pi_up) }
  out$sdc <- mult * out$sem; out$sdc_ci_lo <- mult * out$sem_ci_lo; out$sdc_ci_up <- mult * out$sem_ci_up
  if (!is.null(pi_lo)) { out$sdc_pi_lo <- mult * out$sem_pi_lo; out$sdc_pi_up <- mult * out$sem_pi_up }
  out$level <- if (z == 1) 2 * stats::pnorm(1) - 1 else 1 - 2 * stats::pnorm(-z)
  out
}

#' Probability that the smallest detectable change is below the minimal important change
#'
#' COSMIN rates measurement error "+" when the smallest detectable change (SDC) is below
#' the minimal important change (MIC). Comparing the pooled SDC with the MIC answers
#' that for the average population only. This function reads the whole distribution of
#' true SEMs in a pool of SEMs from \code{\link{convert_df}} (\code{measure = "sem"}),
#' and returns, for each MIC, the share of populations whose true SDC is below it.
#'
#' @param x an intercept-only \code{metafor::rma()} (or \code{rma.mv()}) fit of SEM
#'   estimates from \code{convert_df(measure = "sem")}. As in
#'   \code{\link{reliability_heterogeneity}}, the variances of nested random effects are
#'   added, and a fit with one between-study variance per level of a factor, or a
#'   location-scale model (\code{rma()} with \code{scale}), is refused.
#' @param mic one or more minimal important changes, in score units (the metric of the
#'   SEM: raw score, not a T-score, unless the SEMs are).
#' @param level,z the confidence level of the SDC and its critical value, as in
#'   \code{\link{sem_backtransform}} (\code{level = 0.95} gives the SDC95; \code{z}
#'   overrides the quantile, for example 1.64 for an MDC90).
#' @param sem_to_es the analysis scale of \code{x}: \code{"log"} (default) or \code{"raw"}.
#' @param pi_type the prediction interval, as in \code{\link{sem_backtransform}}
#'   (\code{"riley"} by default: t with k - 2 degrees of freedom). \code{p_below_new}
#'   uses a t distribution with k - 2 degrees of freedom under \code{"riley"}, and the
#'   normal distribution otherwise.
#'
#' @details
#' With the true log SEMs normal around the pooled \eqn{\mu} with SD \eqn{\tau}, the
#' share of populations whose true SDC is below the MIC is
#' \deqn{\Phi\{(\ln(MIC / (z\sqrt{2})) - \mu) / \tau\}}
#' (Mathur and VanderWeele 2019). \code{p_below_new} adds the uncertainty of \eqn{\mu}
#' for a new population (t with k - 2 degrees of freedom under \code{pi_type =
#' "riley"}), and \code{p_below_calibrated} counts the calibrated study estimates (Wang
#' and Lee 2019), which do not assume normality but move in steps of 1/k and use the
#' fit's own tau^2. As for \code{\link{reliability_heterogeneity}}, do not interpret the
#' calibrated share below about ten studies.
#'
#' The MIC has to come from anchor-based studies of the same instrument, version and
#' metric, in a comparable population; the package cannot supply it.
#'
#' @return A data.frame with one row per MIC: \code{mic}, \code{k}, the pooled
#'   \code{sdc} with \code{sdc_ci_lo}, \code{sdc_ci_up}, \code{sdc_pi_lo},
#'   \code{sdc_pi_up}, \code{level}, \code{pooled_below} (the COSMIN comparison of the
#'   pooled SDC with the MIC), \code{p_below}, \code{p_below_new} and
#'   \code{p_below_calibrated}.
#'
#' @references
#' Mathur, M. B., & VanderWeele, T. J. (2019). New metrics for meta-analyses of
#' heterogeneous effects. Statistics in Medicine, 38(8), 1336-1342.
#'
#' Wang, C.-C., & Lee, W.-C. (2019). A simple method to estimate prediction intervals
#' and predictive distributions: summarizing meta-analyses beyond means and confidence
#' intervals. Research Synthesis Methods, 10(2), 255-266.
#'
#' @export sdc_mic_probability
#' @examples
#' \donttest{
#' s <- es_from_sem(sem = c(1.6, 2.1, 1.4, 1.9, 2.4, 1.7),
#'                  n_sample = c(120, 300, 95, 210, 150, 400))
#' m <- metafor::rma(yi = s$sem, sei = s$sem_se, method = "REML", test = "knha")
#' sdc_mic_probability(m, mic = c(4, 5, 6))
#' }
sdc_mic_probability <- function(x, mic, level = 0.95, z = NULL, sem_to_es = "log",
                                pi_type = "riley") {
  sem_to_es <- .fold_choice(sem_to_es)   # case and spaces, as convert_df() (Q5)
  pi_type <- .fold_choice(pi_type)       # likewise (mM-01 of the audit of 2026-11-07)
  .sem_check_args(sem_to_es, "n")
  .check_pi_type(pi_type)
  .check_int_only_rma(x, "SEM estimates")
  mic <- suppressWarnings(as.numeric(mic))
  if (!length(mic) || any(!is.finite(mic) | mic <= 0)) {
    stop("'mic' must be one or more positive numbers, in score units.", call. = FALSE)
  }
  # validates level / z as sem_backtransform() does, then uses the same critical value
  bt <- sem_backtransform(x, level = level, sem_to_es = sem_to_es, pi_type = pi_type, z = z)
  zc <- if (is.null(z)) .sdc_z(level) else z
  q <- if (identical(sem_to_es, "log")) log(mic / (zc * sqrt(2))) else mic / (zc * sqrt(2))
  pr <- .re_prop_beyond(x, q, below = TRUE, pi_type = pi_type)
  pick <- function(nm) if (is.null(bt[[nm]])) NA_real_ else bt[[nm]]
  data.frame(mic = mic, k = pr$k, sdc = bt$sdc, sdc_ci_lo = bt$sdc_ci_lo,
             sdc_ci_up = bt$sdc_ci_up, sdc_pi_lo = pick("sdc_pi_lo"),
             sdc_pi_up = pick("sdc_pi_up"), level = bt$level, pooled_below = bt$sdc < mic,
             p_below = pr$p_true, p_below_new = pr$p_new, p_below_calibrated = pr$p_cal,
             row.names = NULL)
}
