## =============================================================================
## RELIABILITY DATA-GENERATING MECHANISMS
##
## The building blocks the reliability studies (10 to 14) simulate from, gathered in
## one place so that each study file can be sourced on its own and a new study can
## reuse them. Every function here is a draw or a population value: nothing calls
## metaConvert, scores an estimate or writes a file.
##
##   Item level: a one-factor model, continuous or ordinal responses
##     .response_formats()          the seven named response formats
##     .floor_formats(C, delta)     a sweep of C-point formats, symmetric to hard floor
##     .all_formats()               both lists in one, keyed by name
##     .rel_moments(p)              exact skew and excess kurtosis of a categorical item
##     .rel_loadings(k, shape)      loading vectors: tau-equivalent, congeneric, extreme
##     .rel_draw(n, lam, fmt)       one sample's item covariance matrix
##     .rel_coefficients(S, n)      alpha and omega from ONE covariance matrix
##     .rel_plim(lam, fmt)          the population value of each, from a reference sample
##     .sem_alpha_plim(lam, fmt)    the population value of SD x sqrt(1 - alpha)
##     .alpha_cs_draw(alpha, n, k)  sample alpha of k parallel items, exact (Wishart)
##
##   Two-way designs: subjects x raters, or subjects x occasions
##     .icc_twoway_draw(n, k, icc, rater_share)   raw data -> mean squares and both ICCs
##     .icc_ms_draw(n, k, icc, rater_share)       the same ICCs from exact mean squares
##     .icc_consistency_target(icc, rater_share)  the consistency ICC of that design
##     .retest_summaries(n, share, frame, nrep)   two occasions -> what the SEM routes read
##
##   Between studies: the distribution of the true values
##     .icc_true_draw(m, mean, sd), .icc_true_median(mean, sd)  Beta on the ICC scale
##     .pi_superpop(shape, spread, mean)  Beta on the alpha scale, or normal on Bonett's
##
## PROVENANCE. This file is a library, not core harness: an aggregate depends on it only
## when its study reaches one of these functions (PROVENANCE_PER_STUDY in
## 07_provenance.R). Editing it marks the reliability aggregates stale, not those of
## studies 01 to 09.
## =============================================================================


## ---- item level: response formats --------------------------------------------
##
## The primary distribution factor is RESPONSE FORMAT, not continuous kurtosis, and
## that is a correction to the obvious design rather than a convenience. Real
## reliability data are Likert. Five-point categorisation CAPS the reachable excess
## kurtosis near 2 (exact marginal moments below), so the continuous chi-square format,
## where the closed-form variance is worst, has no empirical referent in the data
## metaConvert users hold. Response format is also the only candidate gate a data
## extractor can read off a primary study; kurtosis is not reported by anyone.
##
## `cont_normal` and `cont_kurt8` are explicitly labelled BOUNDS, not conditions.
## `bin_10` is the published benchmark cell (Maydeu-Olivares, Coffman & Hartmann 2007,
## Table 5).
.response_formats <- function() {
  list(
    cont_normal = list(kind = "continuous", df = NA_real_),
    cont_kurt8  = list(kind = "continuous", df = 1.5),
    lik5_sym    = list(kind = "ordinal", p = c(.10, .20, .40, .20, .10)),
    lik5_skew   = list(kind = "ordinal", p = c(.45, .23, .16, .10, .06)),
    lik7_skew   = list(kind = "ordinal", p = c(.30, .22, .17, .12, .09, .06, .04)),
    lik5_sev    = list(kind = "ordinal", p = c(.65, .18, .09, .05, .03)),
    bin_10      = list(kind = "ordinal", p = c(.90, .10))
  )
}

#' Exact marginal skew and excess kurtosis of a categorical response
#'
#' Computed from the category probabilities, not simulated: these are the numbers that
#' justify calling the continuous formats unreachable, so they must not carry Monte
#' Carlo error of their own.
.rel_moments <- function(p) {
  x <- seq_along(p)
  m <- sum(p * x)
  v <- sum(p * (x - m)^2)
  c(skew = sum(p * (x - m)^3) / v^1.5,
    exkurt = sum(p * (x - m)^4) / v^2 - 3)
}

#' Loading vector for k items
#'
#' `congeneric` is the working default. `tau_equiv` and `extreme` exist for study 11b,
#' whose single job is to test the tau-equivalence rationale.
.rel_loadings <- function(k, shape = "congeneric") {
  switch(shape,
    tau_equiv  = rep(0.70, k),
    congeneric = seq(0.40, 0.90, length.out = k),
    extreme    = seq(0.25, 0.95, length.out = k),
    stop("unknown loading shape: ", shape)
  )
}

#' One simulated dataset, returned as its covariance matrix
#'
#' Ordinal formats threshold the SAME latent normal deviates, so the latent model is
#' exactly the one-factor model in every format and only the OBSERVED responses are
#' coarse. That is what makes response format a clean factor rather than a confound
#' with model misspecification.
#'
#' @param n   sample size
#' @param lam loadings (their length is the number of items)
#' @param fmt one element of .all_formats()
#' @return the item covariance matrix, with the item means as attribute "item_means"
.rel_draw <- function(n, lam, fmt) {
  k <- length(lam)
  th <- 1 - lam^2
  if (identical(fmt$kind, "continuous") && !is.na(fmt$df)) {
    ## standardised chi-square: skew sqrt(8/df), excess kurtosis 12/df
    rr <- function(m) (stats::rchisq(m, fmt$df) - fmt$df) / sqrt(2 * fmt$df)
  } else {
    rr <- function(m) stats::rnorm(m)
  }
  X <- outer(rr(n), lam) + matrix(rr(n * k), n, k) * rep(sqrt(th), each = n)
  if (identical(fmt$kind, "ordinal")) {
    thr <- stats::qnorm(cumsum(fmt$p)[-length(fmt$p)])
    X <- apply(X, 2, function(z) as.numeric(cut(z, c(-Inf, thr, Inf), labels = FALSE)))
  }
  S <- stats::cov(X)
  ## The item means ride along as an attribute rather than changing the return type.
  ## Everything else study 11e needs is already in S: the total score is a plain sum,
  ## so var(rowSums(X)) = sum(S) exactly, with no second pass over the data.
  attr(S, "item_means") <- colMeans(X)
  S
}


## ---- item level: the floor-effect sweep --------------------------------------
##
## A family indexed by (C, delta): C - 1 cut points at equally spaced latent quantiles,
## shifted by delta, so delta = 0 is symmetric and delta > 0 pushes mass into the
## bottom category. It is a SWEEP, not a set of hand-picked cells: study 11e estimates
## the relationship between a reported total-score mean and the variance error over a
## grid rather than interpolating it from five formats.
.floor_formats <- function(C = c(2, 3, 5, 7), delta = c(0, 0.4, 0.8, 1.2, 1.6)) {
  g <- expand.grid(C = C, delta = delta, KEEP.OUT.ATTRS = FALSE)
  out <- list()
  for (i in seq_len(nrow(g))) {
    CC <- g$C[i]; dd <- g$delta[i]
    thr <- stats::qnorm(seq_len(CC - 1) / CC) + dd
    p <- diff(c(0, stats::pnorm(thr), 1))
    out[[sprintf("q%d_d%02d", CC, round(dd * 10))]] <- list(kind = "ordinal", p = p)
  }
  out
}

.all_formats <- function() c(.response_formats(), .floor_formats())


## ---- item level: coefficients and their population values ---------------------

#' Both coefficients, from ONE covariance matrix
#'
#' THE FAIRNESS RULE LIVES HERE. Any change that computes omega from a different moment
#' matrix than alpha (a polychoric correlation, a WLSMV fit) invalidates the alpha vs
#' omega comparison of study 11 and must become a separate labelled method instead. A
#' pilot that compared a Pearson-covariance alpha with a WLSMV/polychoric omega
#' measured a gap of -0.107; on the same matrix the same contrast is -0.010.
#'
#' The fitter is `factanal(covmat = )` on the correlation matrix with the solution
#' rescaled to the covariance scale. Pinned against lavaan to < 1e-5 in
#' tests/test-study-11-reliability-se.R; it is about 30x faster. It floors the
#' uniquenesses at 0.005, so it cannot produce a Heywood case: at k = 3 the numbers are
#' those of a regularised estimator.
.rel_coefficients <- function(S, n) {
  k <- ncol(S)
  alpha_hat <- (k / (k - 1)) * (1 - sum(diag(S)) / sum(S))

  sdv <- sqrt(diag(S))
  fa <- try(suppressWarnings(
    stats::factanal(covmat = stats::cov2cor(S), factors = 1, n.obs = n)),
    silent = TRUE)
  if (inherits(fa, "try-error")) {
    omega_hat <- NA_real_
  } else {
    lam <- as.numeric(fa$loadings[, 1]) * sdv
    th  <- as.numeric(fa$uniquenesses) * sdv^2
    s <- sum(lam)
    omega_hat <- s^2 / (s^2 + sum(th))
  }
  c(alpha = alpha_hat, omega = omega_hat)
}

#' The plim of each coefficient in one condition
#'
#' Obtained by running the SAME estimator on one large reference sample. For a
#' consistent estimator that IS the plim, and it sidesteps the analytic
#' categorised-covariance machinery, whose errors would show up as bias rather than as
#' a crash. Its own Monte Carlo error is not propagated into the targets.
.rel_plim <- function(lam, fmt, n_ref = 2e5) {
  S <- .rel_draw(n_ref, lam, fmt)
  .rel_coefficients(S, n_ref)
}

#' The plim of SD x sqrt(1 - alpha) in one condition, by the same reference-sample rule
.sem_alpha_plim <- function(lam, fmt, n_ref = 2e5) {
  S <- .rel_draw(n_ref, lam, fmt)
  k <- ncol(S)
  a <- (k / (k - 1)) * (1 - sum(diag(S)) / sum(S))
  c(alpha = a, sd = sqrt(sum(S)), sem = sqrt(sum(S)) * sqrt(1 - a))
}

#' Sample alpha of k parallel items, one draw per population alpha
#'
#' Compound symmetry with inter-item correlation r = a / (k - (k - 1) a) has population
#' alpha exactly a. W ~ Wishart(n - 1, Sigma) is (n - 1) times the sample covariance
#' matrix, and alpha is scale-free, so alpha is computed on W directly: an exact draw
#' from the sampling distribution of alpha under normality, with no item data.
.alpha_cs_draw <- function(alpha, n, k = 10L) {
  r <- alpha / (k - (k - 1) * alpha)
  vapply(r, function(rj) {
    Sig <- matrix(rj, k, k); diag(Sig) <- 1
    W <- stats::rWishart(1L, n - 1L, Sig)[, , 1]
    (k / (k - 1)) * (1 - sum(diag(W)) / sum(W))
  }, numeric(1))
}


## ---- two-way designs ----------------------------------------------------------
##
##     y_ij = mu + a_i + b_j + e_ij
##       a_i ~ N(0, s2_subj)     subject
##       b_j ~ N(0, s2_rater)    rater or occasion
##       e_ij ~ N(0, s2_err)     residual
##
## The total variance is fixed at 1: s2_subj = icc, and the remaining (1 - icc) splits
## into rater and residual variance by `rater_share`. At rater_share = 0 the design is
## one-way and the agreement and consistency ICCs coincide.
##
##     ICC(A,1) = (MSR - MSE) / (MSR + (k - 1) MSE + k (MSC - MSE) / n)   agreement
##     ICC(C,1) = (MSR - MSE) / (MSR + (k - 1) MSE)                       consistency
##
## (Shrout & Fleiss 1979; McGraw & Wong 1996), with targets
## s2_subj / (s2_subj + s2_rater + s2_err) and s2_subj / (s2_subj + s2_err).

#' One subjects x raters data set, reduced to its mean squares and both ICCs
#'
#' @param n subjects; @param k raters or occasions
#' @param icc the true AGREEMENT ICC; @param rater_share share of the non-subject
#'   variance carried by the raters
.icc_twoway_draw <- function(n, k, icc, rater_share) {
  s2_subj  <- icc
  s2_rater <- (1 - icc) * rater_share
  s2_err   <- (1 - icc) * (1 - rater_share)
  a <- stats::rnorm(n, 0, sqrt(s2_subj))
  b <- stats::rnorm(k, 0, sqrt(s2_rater))
  y <- outer(a, b, "+") + matrix(stats::rnorm(n * k, 0, sqrt(s2_err)), n, k)

  gm <- mean(y); ri <- rowMeans(y); cj <- colMeans(y)
  MSR <- k * sum((ri - gm)^2) / (n - 1)                       # between subjects
  MSC <- n * sum((cj - gm)^2) / (k - 1)                       # between raters
  MSE <- sum((y - outer(ri, rep(1, k)) -
                outer(rep(1, n), cj) + gm)^2) / ((n - 1) * (k - 1))
  c(MSR = MSR, MSC = MSC, MSE = MSE,
    icc_agreement = (MSR - MSE) / (MSR + (k - 1) * MSE + k * (MSC - MSE) / n),
    icc_consistency = (MSR - MSE) / (MSR + (k - 1) * MSE))
}

#' Draw ICC(A,1) and ICC(C,1) from exact mean squares
#'
#' The mean squares of a balanced two-way random-effects design with normal effects are
#' independent scaled chi-squares (Cochran's theorem):
#'     MSR ~ (k s2_subj + s2_err)  chi2(n - 1) / (n - 1)
#'     MSC ~ (n s2_rater + s2_err) chi2(k - 1) / (k - 1)
#'     MSE ~ s2_err chi2((n - 1)(k - 1)) / ((n - 1)(k - 1))
#' so they are drawn directly. That is exact, not an approximation, and it is what lets
#' a study afford whole meta-analyses. tests/test-study-10-reliability.R checks the draw
#' against .icc_twoway_draw(). Nothing is clamped.
#'
#' @param n,icc per-draw sample sizes and true AGREEMENT ICCs (recycled to one length)
#' @param k number of measurements (occasions or raters)
#' @param rater_share share of the non-subject variance carried by the raters
.icc_ms_draw <- function(n, k, icc, rater_share) {
  R <- max(length(n), length(icc))
  n <- rep_len(n, R); icc <- rep_len(icc, R)
  s2_subj <- icc
  s2_rater <- (1 - icc) * rater_share
  s2_err <- (1 - icc) * (1 - rater_share)
  df_e <- (n - 1) * (k - 1)
  MSR <- (k * s2_subj + s2_err) * stats::rchisq(R, n - 1) / (n - 1)
  MSC <- (n * s2_rater + s2_err) * stats::rchisq(R, k - 1) / (k - 1)
  MSE <- s2_err * stats::rchisq(R, df_e) / df_e
  data.frame(icc_agreement = (MSR - MSE) / (MSR + (k - 1) * MSE + k * (MSC - MSE) / n),
             icc_consistency = (MSR - MSE) / (MSR + (k - 1) * MSE))
}

#' The consistency ICC of the same design: rater variance is not error
.icc_consistency_target <- function(icc, rater_share) {
  icc / (icc + (1 - icc) * (1 - rater_share))
}

#' Two occasions, nrep replications at once (rows are replications)
#'
#' y_ij = p_i + o_j + e_ij with var(p) = var_person, an occasion share `share` of the
#' total variance (var(o) = share, var(e) = var_noise - share), the occasion effect
#' either RANDOM (redrawn in every replication, COSMIN's two-way random model) or FIXED
#' (a shift delta with delta^2 / 2 = share, a systematic retest effect).
#'
#' @return one row per replication: both ICCs, the SD pooled over the two occasions,
#'   the mean and the SD of the differences, n, and the two target SEMs
#'   (consistency sqrt(var(e)), agreement sqrt(var(o) + var(e)))
.retest_summaries <- function(n, share, frame, nrep, var_person = 0.80, var_noise = 0.20) {
  sp2 <- var_person; so2 <- share; se2 <- var_noise - share
  p <- matrix(stats::rnorm(nrep * n, 0, sqrt(sp2)), nrep, n)
  e1 <- matrix(stats::rnorm(nrep * n, 0, sqrt(se2)), nrep, n)
  e2 <- matrix(stats::rnorm(nrep * n, 0, sqrt(se2)), nrep, n)
  if (identical(frame, "random")) {
    o1 <- stats::rnorm(nrep, 0, sqrt(so2)); o2 <- stats::rnorm(nrep, 0, sqrt(so2))
  } else {
    o1 <- rep(sqrt(2 * so2) / 2, nrep); o2 <- -o1
  }
  y1 <- p + e1 + o1; y2 <- p + e2 + o2          # o recycles down the rows: one per replication
  mi <- (y1 + y2) / 2; d <- y1 - y2
  MSR <- 2 * apply(mi, 1, stats::var)
  MSE <- apply(d, 1, stats::var) / 2
  MSC <- n * rowMeans(d)^2 / 2
  data.frame(
    icc_agreement = (MSR - MSE) / (MSR + MSE + 2 * (MSC - MSE) / n),
    icc_consistency = (MSR - MSE) / (MSR + MSE),
    sd_pooled = sqrt((apply(y1, 1, stats::var) + apply(y2, 1, stats::var)) / 2),
    d_bar = rowMeans(d), sd_diff = apply(d, 1, stats::sd), n_sample = n,
    sem_consistency = sqrt(se2), sem_agreement = sqrt(so2 + se2))
}


## ---- between studies: the distribution of the true values ----------------------

#' True ICCs of the studies: a Beta with the requested mean and SD on the ICC scale
#'
#' The heterogeneity is put on the coefficient scale, not on either analysis scale, so
#' that no pooling method is handed its own distributional assumption.
.icc_true_draw <- function(m, mean, sd) {
  if (sd <= 0) return(rep(mean, m))
  kap <- mean * (1 - mean) / sd^2 - 1
  stats::rbeta(m, mean * kap, (1 - mean) * kap)
}

.icc_true_median <- function(mean, sd) {
  if (sd <= 0) return(mean)
  kap <- mean * (1 - mean) / sd^2 - 1
  stats::qbeta(0.5, mean * kap, (1 - mean) * kap)
}

#' A super-population of true alphas: draw, CDF and quantiles on the alpha scale
#'
#' Mean `mean` and SD `spread` on the alpha scale for both shapes:
#'   beta           alpha_j ~ Beta (Bonett 2010's non-normal super-population)
#'   normal_bonett  ln(1 - alpha_j) normal, the random-effects model's own assumption,
#'                  matched to first order (sd(alpha) = (1 - mean) x sd(ln(1 - alpha)))
.pi_superpop <- function(shape, spread, mean = 0.75) {
  if (identical(shape, "beta")) {
    kap <- mean * (1 - mean) / spread^2 - 1
    a <- mean * kap; b <- (1 - mean) * kap
    list(draw = function(m) stats::rbeta(m, a, b),
         cdf = function(x) stats::pbeta(x, a, b),
         q = function(p) stats::qbeta(p, a, b))
  } else {
    mu <- log(1 - mean); s <- spread / (1 - mean)
    ## ln(1 - alpha) ~ N(mu, s): alpha = 1 - exp(T) is decreasing in T
    list(draw = function(m) 1 - exp(stats::rnorm(m, mu, s)),
         cdf = function(x) 1 - stats::pnorm(log(1 - x), mu, s),
         q = function(p) 1 - exp(stats::qnorm(1 - p, mu, s)))
  }
}
