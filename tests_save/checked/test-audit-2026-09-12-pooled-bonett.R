# Independent raw-data calibration: both baseline SDs are 1, but the arms may
# have different post SDs or pre/post correlations. The population contrast is
# fixed at zero. This extends the existing same-covariance-matrix calibration.
test_that("pooled Bonett calibrates unequal arm change variances and sample sizes", {
  set.seed(20260912)
  B <- 10000L
  arm <- function(n, sd_post, rho) {
    pre <- matrix(rnorm(n * B), n)
    post <- sd_post * (rho * pre + sqrt(1 - rho^2) * matrix(rnorm(n * B), n))
    mpre <- colMeans(pre); mpost <- colMeans(post)
    spre <- sqrt((colSums(pre^2) - n * mpre^2) / (n - 1))
    spost <- sqrt((colSums(post^2) - n * mpost^2) / (n - 1))
    rho_sample <- (colSums(pre * post) - n * mpre * mpost) / ((n - 1) * spre * spost)
    list(pre = mpre, post = mpost, spre = spre, spost = spost, r = rho_sample)
  }
  designs <- list(
    c(20, 80, 4, 1, .5, .5),
    c(80, 20, 4, 1, .5, .5),
    c(20, 80, 1, 1, .1, .9),
    c(20, 80, 1, 1, .5, .5))
  for (design in designs) {
    n1 <- design[1]; n2 <- design[2]
    A <- arm(n1, design[3], design[5]); C <- arm(n2, design[4], design[6])
    for (convention in c("borenstein", "hedges_olkin")) {
      # Vector input avoids 10,000 unrelated r/z conversions; shipped tests above
      # separately verify that the exported function delegates to this kernel.
      x <- metaConvert:::.pooled_pre_post_to_smd(
        A$pre, A$spre, A$post, A$spost, C$pre, C$spre, C$post, C$spost,
        n1, n2, A$r, C$r, "bonett", smd_var = convention)
      coverage <- mean(x[, "g_ci_lo"] <= 0 & x[, "g_ci_up"] >= 0)
      variance_ratio <- mean(x[, "var_g"]) / var(x[, "g"])
      lab <- paste(paste(design, collapse = "/"), convention)
      expect_gt(coverage, .93, label = lab)
      expect_lt(coverage, .97, label = lab)
      expect_gt(variance_ratio, .90, label = lab)
      expect_lt(variance_ratio, 1.10, label = lab)
      if (nzchar(Sys.getenv("METACONVERT_CONTINUOUS_AUDIT_LOG"))) {
        cat(lab, "coverage", coverage, "mean_variance/empirical", variance_ratio, "\n")
      }
    }
  }
})
