## =============================================================================
## THE META-ANALYSIS-LEVEL RUNNER
##
## run_study() (04_runner.R) scores an ESTIMATOR: one replication is one simulated
## study, and the performance measures are those of an estimate against a target. Many
## reliability questions are about what a POOLED analysis does -- the coverage of a
## prediction interval, the I² a pool reports, the bias of a pooled coefficient -- so
## one replication is a whole simulated meta-analysis. run_meta_study() is the harness
## for those, with the same guarantees as run_study():
##
##   * one deterministic L'Ecuyer-CMRG stream per condition (condition_seed()), so any
##     condition re-runs bit for bit, sequentially or in parallel;
##   * every mean carries its Monte Carlo standard error and its valid count;
##   * one long output format, which the results viewer (app/app.R) reads without any
##     study-specific code;
##   * the provenance record written beside the CSV.
##
## CONTRACT. A study supplies a grid of conditions and one function:
##
##   simulate(cond, ctx) -> data.frame with ONE ROW PER METHOD: a `method` column plus
##                          one numeric column per quantity measured on this one
##                          simulated meta-analysis -- a coverage indicator (0/1), an
##                          error est - target, an interval width, an I²... A quantity
##                          that does not apply to a method is NA. Columns whose name
##                          starts with "." are carried to `extra` but not summarised.
##                          Every call must return the same columns.
##
## run_meta_study() calls it nrep times per condition and summarises each (method,
## quantity) by its mean over the meta-analyses where it is finite, with
##   mcse     sqrt(p (1 - p) / n) for a 0/1 indicator, sd / sqrt(n) otherwise;
##   n_valid  the number of meta-analyses where the quantity is finite.
## Name an error quantity `bias` or `<x>_bias`: its mean is a bias, and listing it in
## `rmse` adds `rmse` / `<x>_rmse`. `contrasts` adds PAIRED differences a - b, taken
## meta-analysis by meta-analysis on the same simulated studies (mcse = sd of the
## differences / sqrt(n)). They are far more precise than two marginal means compared
## after the fact, and they are the honest basis for saying one method beats another.
##
## OUTPUT, data/aggregated/<name>_reps<nrep>.csv, one row per condition x method x metric:
##
##   <condition columns>, method, vs, metric, metric_label, ideal, value, mcse, n_valid,
##   <cell constants>, study, nrep
##
##   vs            NA on a method's own value; on a paired difference, the method it is
##                 compared with (value = method - vs)
##   ideal         the value a perfect method would give (0.95 for a 95% coverage, 0 for
##                 a bias), 0 on a paired difference, NA where no value is right (an I²)
##   <constants>   numbers fixed by the condition, returned by `setup` in `report`
##                 (a true range, the target value): context, not results
##
## PROVENANCE. Like 09_reliability_dgp.R, this file is a library: only the aggregates of
## the studies that call run_meta_study() depend on it (PROVENANCE_PER_STUDY).
## =============================================================================

#' Run one meta-analysis-level simulation study
#'
#' @param name      study name, used for the seeds (unless `seed_tag`) and the output file
#' @param grid      data.frame of conditions, one row each
#' @param simulate  function(cond, ctx) -> data.frame, one row per method (see the header)
#' @param nrep      simulated meta-analyses per condition
#' @param cores     parallel workers, over conditions (1 = sequential, easier to debug)
#' @param setup     optional function(cond, shared) -> list of per-condition constants,
#'                  merged into `ctx`. It runs BEFORE the condition's seed is set, so a
#'                  setup that draws must set its own seed; its `report` element (a named
#'                  numeric vector) is written as columns
#' @param shared    list handed to every condition in `ctx` (exported once to the workers)
#' @param contrasts list of c(a, b) method pairs: paired differences a - b
#' @param metrics   named list, quantity -> list(label = , ideal = ), for the
#'                  metric_label and ideal columns; an unlisted quantity keeps its name as
#'                  its label and gets ideal NA
#' @param quantiles named list, quantity -> probabilities: adds `<q>_p<100 prob>` (no MCSE)
#' @param rmse      error quantities (`bias` or `<x>_bias`) whose root mean square to add
#' @param extra     optional function(x, cond, ctx) -> data.frame(method, metric, value,
#'                  mcse, n_valid) of cell-level results computed from all the
#'                  meta-analyses of a condition (`x`, one row per method and replicate)
#' @param seed_tag  string the per-condition seeds derive from
#' @param save      write the CSV and its provenance record
#' @param verbose   progress messages
#' @return invisibly, the long data.frame written to disk
run_meta_study <- function(name, grid, simulate,
                           nrep = SIM_DEFAULTS$nrep, cores = SIM_DEFAULTS$cores,
                           setup = NULL, shared = list(), contrasts = NULL,
                           metrics = list(), quantiles = list(), rmse = character(0),
                           extra = NULL, seed_tag = name, save = TRUE, verbose = TRUE) {
  stopifnot(is.data.frame(grid), nrow(grid) > 0, is.function(simulate))
  nrep <- as.integer(nrep)
  stopifnot(nrep >= 2L)
  if (length(rmse) && !all(grepl("bias$", rmse)))
    stop("`rmse` names error quantities, which must be called `bias` or `<x>_bias`")
  t0 <- Sys.time()

  run_cell <- function(i) {
    cond <- grid[i, , drop = FALSE]
    cst <- if (is.null(setup)) list() else setup(cond, shared)
    ctx <- c(shared, cst)
    set.seed(condition_seed(seed_tag, i), kind = "L'Ecuyer-CMRG")
    reps <- lapply(seq_len(nrep), function(r) simulate(cond, ctx))
    x <- .meta_stack(reps, name)
    out <- .meta_summarise(x, contrasts = contrasts, metrics = metrics,
                           quantiles = quantiles, rmse = rmse,
                           extra = if (is.null(extra)) NULL else extra(x, cond, ctx))
    for (nm in names(cst$report)) out[[nm]] <- unname(cst$report[[nm]])
    cbind(cond[rep(1, nrow(out)), , drop = FALSE], out, row.names = NULL)
  }

  idx <- seq_len(nrow(grid))
  if (cores > 1L && length(idx) > 1L) {
    cl <- parallel::makeCluster(min(cores, length(idx)))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    ## The whole global environment has to go across, for the reason given in
    ## run_study(): a closure serialises its parent environment by reference, so a
    ## worker could not otherwise resolve the study's helpers.
    parallel::clusterExport(cl, ls(envir = .GlobalEnv, all.names = TRUE), envir = .GlobalEnv)
    parallel::clusterExport(cl, c("grid", "simulate", "setup", "shared", "contrasts",
                                  "metrics", "quantiles", "rmse", "extra", "nrep",
                                  "seed_tag", "name"),
                            envir = environment())
    parallel::clusterEvalQ(cl, suppressPackageStartupMessages(
      pkgload::load_all(Sys.getenv("METACONVERT_ROOT"), quiet = TRUE)))
    cells <- parallel::parLapply(cl, idx, run_cell)
  } else {
    cells <- lapply(idx, function(i) {
      if (verbose && (i %% 10 == 0 || i == 1))
        message(sprintf("  [%s] condition %d/%d", name, i, length(idx)))
      run_cell(i)
    })
  }
  agg <- do.call(rbind, cells)
  rownames(agg) <- NULL
  agg$study <- name
  agg$nrep <- nrep

  if (save) {
    dir.create(dir_agg(), recursive = TRUE, showWarnings = FALSE)
    f <- dir_agg(sprintf("%s_reps%d.csv", name, nrep))
    utils::write.csv(agg, f, row.names = FALSE)
    write_provenance(basename(f))
    if (verbose)
      message(sprintf("  [%s] %d conditions x %d meta-analyses in %.1f min -> %s",
                      name, nrow(grid), nrep,
                      as.numeric(difftime(Sys.time(), t0, units = "mins")), f))
  }
  invisible(agg)
}


#' Stack the per-meta-analysis frames of one condition into one long frame
#'
#' Column-wise unlist rather than rbind(): a thousand small data frames bind in
#' milliseconds this way. Every replicate must return the same columns -- the contract --
#' and `.rep` records which meta-analysis each row came from, for the pairing.
.meta_stack <- function(reps, name = "") {
  cols <- names(reps[[1]])
  if (!is.data.frame(reps[[1]]) || !"method" %in% cols)
    stop("simulate() for '", name, "' must return a data.frame with a `method` column")
  same <- vapply(reps, function(z) is.data.frame(z) && identical(names(z), cols), logical(1))
  if (!all(same))
    stop("simulate() for '", name, "' returned different columns across replicates")
  out <- lapply(stats::setNames(cols, cols), function(k)
    unlist(lapply(reps, `[[`, k), use.names = FALSE))
  out$.rep <- rep(seq_along(reps), vapply(reps, nrow, integer(1)))
  as.data.frame(out, stringsAsFactors = FALSE)
}


#' Monte Carlo SE of a mean: binomial for an indicator, sd / sqrt(n) otherwise
.meta_mcse <- function(v) {
  n <- length(v)
  if (n < 2L) return(NA_real_)
  if (all(v == 0 | v == 1)) {
    p <- mean(v)
    sqrt(p * (1 - p) / n)
  } else {
    stats::sd(v) / sqrt(n)
  }
}


#' Summarise one condition's stacked replicates into the long output rows
.meta_summarise <- function(x, contrasts = NULL, metrics = list(), quantiles = list(),
                            rmse = character(0), extra = NULL) {
  qty <- setdiff(names(x), c("method", ".rep"))
  qty <- qty[!startsWith(qty, ".")]
  rows <- list()
  add <- function(method, vs, metric, value, mcse, n)
    rows[[length(rows) + 1L]] <<- data.frame(method = method, vs = vs, metric = metric,
                                             value = value, mcse = mcse, n_valid = n,
                                             stringsAsFactors = FALSE)
  for (m in unique(x$method)) {
    xm <- x[x$method == m, , drop = FALSE]
    for (q in qty) {
      v <- xm[[q]]
      if (all(is.na(v))) next                      # this quantity is not this method's
      v <- v[is.finite(v)]
      add(m, NA_character_, q, if (length(v)) mean(v) else NA_real_, .meta_mcse(v), length(v))
      for (p in quantiles[[q]])
        add(m, NA_character_, sprintf("%s_p%02d", q, round(100 * p)),
            if (length(v)) unname(stats::quantile(v, p)) else NA_real_, NA_real_, length(v))
      if (q %in% rmse) {
        r <- if (length(v)) sqrt(mean(v^2)) else NA_real_
        ## delta method on the mean square
        r_mcse <- if (length(v) > 1L && is.finite(r) && r > 0)
          stats::sd(v^2) / (2 * r * sqrt(length(v))) else NA_real_
        add(m, NA_character_, sub("bias$", "rmse", q), r, r_mcse, length(v))
      }
    }
  }
  for (ct in contrasts) {
    xa <- x[x$method == ct[1], , drop = FALSE]
    xb <- x[x$method == ct[2], , drop = FALSE]
    if (!nrow(xa) || !nrow(xb)) stop("contrast names a method simulate() does not return: ",
                                     paste(ct, collapse = " - "))
    j <- match(xa$.rep, xb$.rep)
    for (q in qty) {
      if (all(is.na(xa[[q]])) || all(is.na(xb[[q]]))) next
      d <- xa[[q]] - xb[[q]][j]
      d <- d[is.finite(d)]
      add(ct[1], ct[2], q, if (length(d)) mean(d) else NA_real_,
          if (length(d) > 1L) stats::sd(d) / sqrt(length(d)) else NA_real_, length(d))
    }
  }
  if (!is.null(extra) && nrow(extra)) {
    if (!"vs" %in% names(extra)) extra$vs <- NA_character_
    for (i in seq_len(nrow(extra)))
      add(extra$method[i], extra$vs[i], extra$metric[i], extra$value[i],
          extra$mcse[i], extra$n_valid[i])
  }
  out <- do.call(rbind, rows)

  lab <- vapply(out$metric, function(q) {
    l <- metrics[[q]]$label
    if (is.null(l)) q else l
  }, character(1), USE.NAMES = FALSE)
  ideal <- vapply(out$metric, function(q) {
    v <- metrics[[q]]$ideal
    if (is.null(v)) NA_real_ else as.numeric(v)
  }, numeric(1), USE.NAMES = FALSE)
  ideal[!is.na(out$vs)] <- 0
  data.frame(method = out$method, vs = out$vs, metric = out$metric, metric_label = lab,
             ideal = ideal, value = out$value, mcse = out$mcse, n_valid = out$n_valid,
             stringsAsFactors = FALSE)
}
