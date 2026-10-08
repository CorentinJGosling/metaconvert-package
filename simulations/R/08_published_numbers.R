## =============================================================================
## NUMBERS PUBLISHED IN README.md, TIED BACK TO THE CSV THEY CAME FROM
##
## WHY THIS EXISTS. data/aggregated/PROVENANCE.csv answers "was this CSV produced by
## the code now in the tree?". It says nothing about the numbers COPIED OUT of that CSV
## into prose -- and that is where the rot actually happened:
##
##   * README's study-09 table published bonett at 0.0185 / 0.2571 / 1.051 while the
##     shipped aggregate said 0.0197 / 0.2868 / 1.053;
##   * it published 2x2_tetrachoric's coverage as 0.928 (worst 0.849) where the
##     aggregate said 0.961 (worst 0.939) -- and THAT figure carried a claim reused
##     further down, "the best method on bias is the WORST on coverage", which was
##     false on the data as shipped.
##
## Both had been wrong since the item 3.5 regeneration. Nothing noticed, because
## nothing connected the paragraph to the file.
##
## THE DESIGN, and why it is not a list of expected numbers. A hand-written table of
## "the value should be 0.0195" would rot exactly as the README did -- it is the same
## copied number, moved. So the EXPECTED SIDE IS DERIVED: each entry below is a recipe
## that recomputes the table from the aggregate, and the test compares it against the
## markdown table parsed out of README.md. Neither side is a transcription.
##
## Adding a table is one function here plus one `<!-- pinned: id -->` marker above the
## table in README.md. HTML comments do not render, so the document is unaffected.
##
## KNOWN LIMIT, stated rather than hidden: tables computed from the per-replication
## data/raw/*.rds (e.g. the RMSE-vs-EmpSE illustration in the "own target" section,
## which needs cor(est, target)) cannot be pinned this way, because data/raw/ is
## gitignored and regenerable rather than shipped. Only aggregate-derived tables are
## reachable.
## =============================================================================

#' Recompute one published README table from its aggregate
#'
#' @param id marker id, as written in the README's `<!-- pinned: id -->` comment
#' @return a data.frame whose columns are the table's columns, in published order and
#'   at published precision, and whose first column is the row key
published_table <- function(id) {
  ## the reliability tables (studies 10 to 14) have their recipes in 11_reliability_tables.R
  if (id %in% names(reliability_table_ids())) return(reliability_table(id))
  f <- switch(id,
    "study09a-result"       = .pub_09a_result,
    "study09a-ranking"      = .pub_09a_ranking,
    "roadmap26-or-to-cor"   = .pub_roadmap26,
    "rank-disagreement"     = .pub_rank_disagreement,
    stop("no recipe for pinned table '", id, "'"))
  f()
}


#' Every id this module can recompute, and the document each one lives in
#'
#' Not every published table is in README.md: ROADMAP.md carries the argument tables for
#' the items themselves, and one of those had gone stale in the same way.
published_table_ids <- function() {
  c("study09a-result"     = "README.md",
    "study09a-ranking"    = "README.md",
    "rank-disagreement"   = "README.md",
    "roadmap26-or-to-cor" = "ROADMAP.md",
    reliability_table_ids())
}


## Study 11 estimates its centred reference from the SAME Monte Carlo run.
## Centred bias is zero by construction; the fixed-target coverage formula and
## the paired indicator formula omit uncertainty from that shared fitted centre.
## Retain descriptive values and target-independent dispersion diagnostics, but
## do not publish those unsupported MCSEs. This is a presentation-only operation:
## the original aggregate/raw files and their generating provenance stay intact.
.pub_11_descriptive <- function(d, self_centred = FALSE) {
  centred <- if ("target" %in% names(d)) !is.na(d$target) & d$target == "centred" else
    rep(self_centred, nrow(d))
  for (nm in intersect(c("bias_mcse", "coverage_mcse"), names(d)))
    d[[nm]][centred] <- NA_real_
  if (all(c("cov_centred_alpha", "cov_centred_omega", "delta_cov_mcse") %in% names(d)))
    d$delta_cov_mcse <- NA_real_
  ## The frozen 11c experiment checked PI containment of mu_true, not a newly
  ## drawn future-study effect. Keep the value, but prevent the historical raw
  ## field name from being presented as nominal prediction-interval coverage.
  names(d)[names(d) == "pi_coverage"] <- "pi_contains_population_mean"
  d
}


## The (r)-scale rows of 09a scored on each method's own estimand -- "computational
## error, not estimand mismatch", which is what the README section says it reports.
.pub_09a_slice <- function() {
  d <- utils::read.csv(dir_agg("09a_or_to_cor_CONT_nrep1000.csv"), stringsAsFactors = FALSE)
  d <- d[d$target == "own" & grepl("[(]r[)]", d$method), , drop = FALSE]
  d$m <- sub(" [(]r[)]", "", d$method)
  d
}


## THE SE RATIO IS REPORTED ON THE CELLS WHERE THE ESTIMATE IS IDENTIFIED, and the
## number of cells where it is not is reported beside it, because a mean over both is
## a summary of nothing.
##
## Since the tetrachoric solve was handed the RAW 2x2 table (it used to receive the
## +0.5-corrected one, a ratio-measure device that metafor refuses to apply to
## measure = "RTET"), a table with a zero cell returns the boundary ML estimate
## r = +-1 together with an enormous variance. That pair IS the estimator saying the
## correlation is not identified by these counts, and it is what metafor returns on
## the same table. It is not an error to be averaged away.
##
## Two levels of averaging destroy it if it is left in. Within a cell, mod_se is a
## mean over replications, so one boundary replication carries it to ~1e4 against an
## empirical SE of 0.2-0.5. Across cells, the published mean then reads 5344.150. And
## it is not a tail: se_ratio > 2 in 67 of the 120 cells, the median across cells is
## 861, so no trimmed or median summary recovers it either. The cells concerned are
## exactly where a reconstructed 2x2 hits a zero cell -- 30/30 at n = 25, 22/30 at
## n = 50, 3/30 at n = 300; 33/40 at a 10% case rate.
##
## This threshold is an exploratory eligibility rule, not a formal identification
## test. Comparisons use its INTERSECTION across methods. Per-method subsets gave
## the tetrachoric method 53 conditions and its competitors 119-120, reversing the
## coverage ranking when they were finally evaluated on the same conditions.
.PUB_09A_SE_USABLE <- 2

.pub_09a_eligible <- function(d) {
  is.finite(d$se_ratio) & d$se_ratio <= .PUB_09A_SE_USABLE &
    is.finite(d$coverage) & is.finite(d$bias)
}

.pub_09a_common <- function(d = .pub_09a_slice()) {
  cc <- c("rho", "n", "p_exp", "p_case", "dgm")
  key <- do.call(paste, c(unname(as.list(d[cc])), list(sep = "|")))
  methods <- unique(d$m)
  keep <- vapply(split(seq_len(nrow(d)), key), function(ii) {
    x <- d[ii, , drop = FALSE]
    length(x$m) == length(methods) && setequal(x$m, methods) &&
      all(.pub_09a_eligible(x))
  }, logical(1))
  d[key %in% names(keep)[keep], , drop = FALSE]
}

## Conditions use separate deterministic RNG seeds. This is the marginal MCSE of
## their equally weighted mean coverage, not the SE of a between-method contrast.
## Shared replications create covariance between methods; aggregate CSVs alone do
## not retain that covariance, so ranks below are descriptive, not superiority tests.
.pub_mean_mcse <- function(mcse) {
  if (!length(mcse) || any(!is.finite(mcse))) return(NA_real_)
  sqrt(sum(mcse^2)) / length(mcse)
}

## Paired coverage contrasts on the common Study 09a conditions. The runner keeps
## every replication, including failed estimates, in the same order within each
## method. That order is the pairing key; raw rows must not have been filtered or
## reordered within method. Each contrast is conditional on both intervals being
## evaluable, with its retained count reported. Condition means get equal weight.
## Methods cover their OWN fixed estimands here: a coverage difference diagnoses
## calibration and does not establish superiority on a shared scientific target.
## MC intervals condition on the selected strata; they do not adjust for the
## exploratory selection rule or multiple comparisons, or test closeness to .95.
.pub_09a_paired <- function(raw, common = .pub_09a_common()) {
  cc <- c("rho", "n", "p_exp", "p_case", "dgm")
  key <- function(d) do.call(paste, c(unname(as.list(d[cc])), list(sep = "\r")))
  methods <- sort(unique(common$m))
  stopifnot(length(methods) >= 2L)
  raw$m <- sub(" [(]r[)]$", "", raw$method)
  keep <- grepl(" [(]r[)]$", raw$method) & key(raw) %in% unique(key(common))
  cells <- split(raw[keep, ], key(raw[keep, ]))
  if (!length(cells)) stop("No raw replications match the common conditions")
  if (!setequal(names(cells), unique(key(common))))
    stop("Raw replications are missing a common condition")
  pairs <- utils::combn(methods, 2L)
  do.call(rbind, lapply(seq_len(ncol(pairs)), function(j) {
    a <- pairs[1, j]; b <- pairs[2, j]
    parts <- lapply(cells, function(d) {
      x <- d[d$m == a, ]; y <- d[d$m == b, ]
      if (!nrow(x) || nrow(x) != nrow(y))
        stop("Raw replication counts differ between methods; pairing is unavailable")
      evaluable <- function(z) is.finite(z$est) & is.finite(z$theta_own) &
        is.finite(z$ci_lo) & is.finite(z$ci_up)
      ok <- evaluable(x) & evaluable(y)
      if (sum(ok) < 2L) stop("Fewer than two evaluable paired intervals in a condition")
      hit <- function(z) z$ci_lo[ok] <= z$theta_own[ok] & z$ci_up[ok] >= z$theta_own[ok]
      ha <- hit(x); hb <- hit(y)
      delta <- as.numeric(ha) - as.numeric(hb)
      c(n = sum(ok), coverage_a = mean(ha), coverage_b = mean(hb),
        delta = mean(delta), variance = stats::var(delta) / length(delta))
    })
    parts <- do.call(rbind, parts)
    difference <- mean(parts[, "delta"])
    mcse <- sqrt(sum(parts[, "variance"])) / nrow(parts)
    data.frame(method_a = a, method_b = b, conditions = nrow(parts),
      paired_replications = sum(parts[, "n"]), min_pairs_per_condition = min(parts[, "n"]),
      coverage_a = mean(parts[, "coverage_a"]), coverage_b = mean(parts[, "coverage_b"]),
      delta_coverage = difference, delta_mcse = mcse,
      mc_ci_lo = difference - stats::qnorm(.975) * mcse,
      mc_ci_up = difference + stats::qnorm(.975) * mcse,
      stringsAsFactors = FALSE)
  }))
}

.pub_09a_result <- function() {
  all <- .pub_09a_slice()
  d <- .pub_09a_common(all)
  if (!nrow(d)) stop("study 09a has no conditions eligible for every method")
  o <- do.call(rbind, lapply(split(d, d$m), function(x) {
    full <- all[all$m == x$m[1], ]
    ok <- .pub_09a_eligible(full)
    data.frame(
      method   = x$m[1],
      mean_abs = round(mean(abs(x$bias), na.rm = TRUE), 4),
      worst    = round(max(abs(x$bias), na.rm = TRUE), 4),
      coverage = round(mean(x$coverage), 3),
      se_ratio = round(mean(x$se_ratio), 3),
      nonid    = sprintf("%d/%d", sum(!ok), length(ok)),
      stringsAsFactors = FALSE)
  }))
  o[order(o$mean_abs), ]
}


## The ranking illustration: bias rank against coverage rank, the latter on
## |coverage - 0.95| because a coverage is judged by distance from nominal, not by size.
## All methods are shown on the same conditions, with marginal Monte Carlo error.
.pub_09a_ranking <- function() {
  d <- .pub_09a_common()
  if (!nrow(d)) stop("study 09a has no conditions eligible for every method")
  o <- do.call(rbind, lapply(split(d, d$m), function(x) {
    data.frame(
      method   = x$m[1],
      mean_abs = mean(abs(x$bias), na.rm = TRUE),
      coverage = mean(x$coverage),
      coverage_mcse = .pub_mean_mcse(x$coverage_mcse),
      conditions = nrow(x),
      stringsAsFactors = FALSE)
  }))
  o$rank_bias <- rank(o$mean_abs)
  o$rank_cov  <- rank(abs(o$coverage - 0.95))
  o <- o[order(o$rank_cov), ]
  data.frame(
    method    = o$method,
    rank_bias = .pub_ordinal(o$rank_bias),
    coverage  = sprintf("%.3f", o$coverage),
    coverage_mcse = sprintf("%.4f", o$coverage_mcse),
    conditions = o$conditions,
    rank_cov  = .pub_ordinal(o$rank_cov),
    stringsAsFactors = FALSE)
}


## Roadmap item 2.6's argument table. Three of its columns are ordinary slices; two are
## not, and both definitions were only recoverable by measurement because the table did
## not state them:
##
##   * "worst coverage" is the minimum across ALL THREE targets, not just `own` -- which
##     is why lipsey_cooper reads 0.000 (fine against its own estimand at 0.872, and it
##     collapses against the population tetrachoric);
##   * "margin drift" is computed on the POPULATION target, not `own`. For four of the
##     five methods the two coincide, so only lipsey_cooper distinguishes them -- 0.1127
##     against 0.0984. Reading it as `own` is what led to a wrong guess that this
##     column was stale. It is not: all five values reproduce exactly.
##
## Both definitions are now written into the table's footnote as well as encoded here.
.pub_roadmap26 <- function() {
  d <- utils::read.csv(dir_agg("09a_or_to_cor_CONT_nrep1000.csv"), stringsAsFactors = FALSE)
  d <- d[grepl("[(]r[)]", d$method), , drop = FALSE]
  d$m <- sub(" [(]r[)]", "", d$method)

  meths <- c("2x2_tetrachoric", "bonett", "digby", "pearson", "lipsey_cooper")
  do.call(rbind, lapply(meths, function(mm) {
    k <- d[d$m == mm, , drop = FALSE]
    own <- k[k$target == "own", ]
    pop <- k[k$target == "population", ]
    dr  <- pop[abs(pop$rho - 0.5) < 1e-9 & pop$n == 300, ]
    data.frame(
      option       = mm,
      bias_own     = sprintf("%.4f", round(mean(abs(own$bias), na.rm = TRUE), 4)),
      bias_pop     = sprintf("%.4f", round(mean(abs(pop$bias), na.rm = TRUE), 4)),
      worst_cov    = sprintf("%.3f", round(min(k$coverage, na.rm = TRUE), 3)),
      margin_drift = sprintf("%.4f", round(diff(range(dr$bias, na.rm = TRUE)), 4)),
      stringsAsFactors = FALSE)
  }))
}


.pub_ordinal <- function(k) {
  k <- as.integer(round(k))
  suffix <- ifelse(k %% 100 %in% 11:13, "th",
                   ifelse(k %% 10 == 1, "st",
                          ifelse(k %% 10 == 2, "nd",
                                 ifelse(k %% 10 == 3, "rd", "th"))))
  paste0(k, suffix)
}


#' Parse the markdown table that follows a `<!-- pinned: id -->` marker in README.md
#'
#' @param id marker id
#' @param path README to read
#' @return a character data.frame of the table's cells, header names kept verbatim
read_pinned_table <- function(id, path = sim_path("README.md")) {
  l <- readLines(path, warn = FALSE)
  i <- grep(paste0("<!--\\s*pinned:\\s*", id, "\\s*-->"), l)
  if (length(i) != 1L)
    stop("marker '", id, "' found ", length(i), " times in ", basename(path))
  ## the table starts at the next line beginning with "|" and runs while lines do
  j <- i + 1L
  while (j <= length(l) && !startsWith(trimws(l[j]), "|")) j <- j + 1L
  k <- j
  while (k <= length(l) && startsWith(trimws(l[k]), "|")) k <- k + 1L
  rows <- l[j:(k - 1L)]
  rows <- rows[!grepl("^\\s*\\|[\\s:|-]*\\|\\s*$", rows, perl = TRUE)]  # drop the ---- rule
  ## Split on UNESCAPED pipes only. These headers contain `mean \|bias\|`, where the
  ## pipes are markdown-escaped and belong to the cell rather than separating cells.
  ## Splitting on them produced rows of unequal length and a cryptic recycling error
  ## ("number of columns of result is not a multiple of vector length") rather than
  ## anything pointing at the cause.
  split_row <- function(r) {
    r <- sub("^\\s*\\|", "", r)
    r <- sub("(?<!\\\\)\\|\\s*$", "", r, perl = TRUE)
    cells <- strsplit(r, "(?<!\\\\)\\|", perl = TRUE)[[1]]
    trimws(gsub("\\\\\\|", "|", cells))
  }
  m <- do.call(rbind, lapply(rows, split_row))
  out <- as.data.frame(m[-1, , drop = FALSE], stringsAsFactors = FALSE)
  names(out) <- m[1, ]
  out
}


#' Strip the markdown a published cell may carry, leaving the value
#'
#' Bold (`**0.0195**`), code (`` `bonett` ``) and the minus sign U+2212 all appear in
#' these tables; none of them is part of the number or the name.
.pub_clean <- function(x) {
  x <- gsub("\\*\\*", "", x)
  x <- gsub("`", "", x)
  x <- gsub("−", "-", x)
  trimws(x)
}


## Descriptive agreement between bias and coverage rankings. Keep reported r/z
## scales separate, use each method's own fixed target, and compare only cells
## where every method has finite bias and coverage. At least three methods are
## needed for a nontrivial rank correlation. Coverage deviation is averaged
## within cells before ranking, so undercoverage and overcoverage cannot cancel.
## The output reports the common and full condition counts explicitly.
.pub_rank_profile <- function(d) {
  x <- d[d$target == "own", , drop = FALSE]
  if (!nrow(x)) return(NULL)
  cond_cols <- names(d)[seq_len(match("method", names(d)) - 1L)]
  scale <- ifelse(grepl(" [(][rz][)]$", x$method),
                  sub("^.* [(]([rz])[)]$", "\\1", x$method), "reported")
  profiles <- lapply(split(x, scale), function(rows) {
    methods <- unique(rows$method)
    if (length(methods) < 3L) return(NULL)
    key <- if (length(cond_cols))
      do.call(paste, c(unname(as.list(rows[cond_cols])), list(sep = "\r"))) else
      rep("all", nrow(rows))
    keep <- vapply(split(seq_len(nrow(rows)), key), function(ii) {
      z <- rows[ii, , drop = FALSE]
      nrow(z) == length(methods) && setequal(z$method, methods) &&
        all(is.finite(z$bias) & is.finite(z$coverage))
    }, logical(1))
    if (!any(keep)) return(NULL)
    common <- rows[key %in% names(keep)[keep], , drop = FALSE]
    o <- do.call(rbind, lapply(split(common, common$method), function(k) data.frame(
      m = k$method[1], b = mean(abs(k$bias)), cd = mean(abs(k$coverage - .95)),
      stringsAsFactors = FALSE)))
    data.frame(k = nrow(o), conditions = sum(keep), full_conditions = length(keep),
      rho = sprintf("%.2f", round(suppressWarnings(stats::cor(o$b, o$cd, method = "spearman")), 2)),
      coincide = if (length(intersect(o$m[o$b == min(o$b)],
                                       o$m[o$cd == min(o$cd)]))) "yes" else "no",
      stringsAsFactors = FALSE)
  })
  profiles <- profiles[!vapply(profiles, is.null, logical(1))]
  if (!length(profiles)) return(NULL)
  do.call(rbind, lapply(names(profiles), function(s)
    cbind(scale = s, profiles[[s]], row.names = NULL)))
}

.pub_rank_disagreement <- function() {
  fs <- list.files(dir_agg(""), pattern = "_nrep[0-9]+[.]csv$", full.names = TRUE)
  ## highest nrep per study, so 03a/03b are not counted twice
  key  <- sub("_nrep[0-9]+[.]csv$", "", basename(fs))
  ## No backreference here on purpose: written as "\1" the replacement is an OCTAL
  ## ESCAPE, not a capture group, so every nrep parsed to NA and the highest-nrep
  ## selection below silently degraded to alphabetical order -- which happens to put
  ## nrep1000 ahead of nrep300, so the result looked correct. Strip both ends instead.
  nrep <- as.numeric(sub("^.*_nrep", "", sub("[.]csv$", "", basename(fs))))
  fs   <- fs[order(key, -nrep)][!duplicated(key[order(key, -nrep)])]

  out <- list()
  for (f in fs) {
    d <- utils::read.csv(f, stringsAsFactors = FALSE)
    if (!all(c("method", "target", "bias", "coverage") %in% names(d))) next
    o <- .pub_rank_profile(d)
    if (is.null(o)) next
    out[[length(out) + 1]] <- cbind(
      study = sub("_nrep[0-9]+[.]csv$", "", basename(f)), o, row.names = NULL)
  }
  o <- do.call(rbind, out)
  o[order(o$study), ]
}
