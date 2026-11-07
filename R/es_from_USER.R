# known es types
.known_es_types <- function() {
  c("d", "g", "md", "or", "logor", "rr", "logrr", "r", "z", "rd",
    "irr", "logirr", "nnt", "dw", "gw", "mdw", "hr", "loghr")
}

# The measures of convert_df() that the dispatcher does not convert. A value typed as
# one of them is passed through only under that same measure: typed 'prop' under
# measure = "r", a proportion of 0.88 entered the pool as r = 0.88 with no flag, and
# 'alpha' under measure = "omega" pooled the two coefficients (2026-11-02). A label
# that names no measure keeps the documented passthrough with a warning.
.user_other_measures <- function() {
  c("rp", "zp", "logvr", "logcvr", "prop", "alpha", "omega", "icc", "sem")
}

# ---- Reading user_es_original_measure_* (audit 2026-11-02b, C-02 / C-03 / E-04) ----
#
# The label was read with tolower() alone, so 'or ' (a trailing space, common in a
# spreadsheet cell) or 'odds ratio' was an unknown type and its value was copied
# unconverted into whatever measure was requested: OR 2.5 became g = 2.5, a proportion
# typed 'prop ' entered a pool of r as r = 0.88. The label is now folded like every other
# label column of the package (.label_key(): case, accents, spaces and punctuation; digits
# are kept, so 'R2' is not read as 'r' and 'ICC(2,1)' is not read as 'icc') and looked up
# in the synonym table below. Decided by the maintainer (2026-11-02, Q2 = A): a non-empty
# label that names no measure is refused (NA with a warning naming it), an empty one keeps
# the passthrough. 'smd' (d or g?) and a natural-scale variability ratio ('vr', 'cvr', no
# route takes them) are refused with a message saying what to type instead.
.user_type_map <- c(
  d = "d", cohensd = "d", cohend = "d",
  g = "g", hedgesg = "g", hedgessg = "g", hedgeg = "g",
  md = "md", meandifference = "md", rawmeandifference = "md", differenceinmeans = "md",
  meandiff = "md", unstandardizedmeandifference = "md", unstandardisedmeandifference = "md",
  dw = "dw", gw = "gw", mdw = "mdw",
  or = "or", oddsratio = "or",
  logor = "logor", lnor = "logor", logoddsratio = "logor", lnoddsratio = "logor",
  rr = "rr", riskratio = "rr", relativerisk = "rr",
  logrr = "logrr", lnrr = "logrr", logriskratio = "logrr", logrelativerisk = "logrr",
  irr = "irr", incidencerateratio = "irr", rateratio = "irr",
  logirr = "logirr", lnirr = "logirr", logincidencerateratio = "logirr",
  hr = "hr", hazardratio = "hr",
  loghr = "loghr", lnhr = "loghr", loghazardratio = "loghr",
  r = "r", correlation = "r", correlationcoefficient = "r", pearsonr = "r",
  pearsonsr = "r", pearsoncorrelation = "r", pearsonscorrelation = "r",
  z = "z", fisherz = "z", fishersz = "z", zr = "z",
  rd = "rd", riskdifference = "rd",
  nnt = "nnt", numberneededtotreat = "nnt",
  rp = "rp", partialr = "rp", partialcorrelation = "rp",
  zp = "zp",
  prop = "prop", proportion = "prop",
  alpha = "alpha", cronbachalpha = "alpha", cronbachsalpha = "alpha", cronbach = "alpha",
  omega = "omega", mcdonaldomega = "omega", mcdonaldsomega = "omega",
  icc = "icc", intraclasscorrelation = "icc", intraclasscorrelationcoefficient = "icc",
  sem = "sem", standarderrorofmeasurement = "sem",
  logvr = "logvr", lnvr = "logvr", logcvr = "logcvr", lncvr = "logcvr"
)

# Labels that name a quantity but not one the user route can read as it stands.
.user_type_refused <- c(
  smd = "smd", standardizedmeandifference = "smd", standardisedmeandifference = "smd",
  stdmeandifference = "smd",
  vr = "vr", variabilityratio = "vr", cvr = "vr", coefficientofvariationratio = "vr"
)

# `x` the raw cells. Returns the canonical type (NA for an empty cell and for a label the
# table cannot read), the raw cells, and which cells are empty / unread.
.user_normalise_type <- function(x) {
  raw <- as.character(x)
  key <- .label_key(raw, digits = TRUE)
  type <- unname(.user_type_map[key])
  blank <- is.na(raw) | !nzchar(trimws(raw))
  type[blank] <- NA_character_
  list(type = type, raw = raw, blank = blank, unknown = !blank & is.na(type),
       refused_kind = unname(.user_type_refused[key]))
}

# Rows of `idx` whose label names no measure (Q2 = A), refused with one warning that
# names each label. `suffix` is "crude" or "adj". Returns the rows kept.
.user_refuse_unknown_label <- function(idx, typ, suffix) {
  bad <- idx[typ$unknown[idx]]
  if (length(bad) == 0) return(idx)
  kind <- typ$refused_kind[bad]
  lab <- function(i) paste0("'", unique(typ$raw[i]), "'", collapse = ", ")
  parts <- character(0)
  i_smd <- bad[kind %in% "smd"]
  i_vr <- bad[kind %in% "vr"]
  i_other <- bad[is.na(kind)]
  if (length(i_smd) > 0) {
    parts <- c(parts, paste0(lab(i_smd), " does not say whether the value is a Cohen's d ",
                             "or a Hedges' g: type 'd' or 'g'"))
  }
  if (length(i_vr) > 0) {
    parts <- c(parts, paste0(lab(i_vr), " is a ratio of standard deviations on its natural ",
                             "scale, which no route converts: enter its logarithm, typed ",
                             "'logvr' (or 'logcvr' for a ratio of coefficients of variation)"))
  }
  if (length(i_other) > 0) {
    parts <- c(parts, paste0(lab(i_other), " names no effect size measure the package ",
                             "reads (type one of ",
                             paste(c(.known_es_types(), .user_other_measures()), collapse = ", "),
                             ")"))
  }
  warning(paste0(
    length(bad), " user_es_", suffix, " row(s) were not used because of their ",
    "user_es_original_measure_", suffix, " label: ", paste(parts, collapse = "; "),
    ". Leave the label empty only when the value is already on the measure requested."),
    call. = FALSE)
  setdiff(idx, bad)
}

# Rows of `idx` typed as another measure of the package than `target`, refused with
# one warning. `suffix` is "crude" or "adj".
.user_refuse_other_measure <- function(idx, orig_type, target, suffix, raw = orig_type) {
  bad <- idx[orig_type[idx] %in% .user_other_measures() & orig_type[idx] != target]
  if (length(bad) > 0) {
    # the label as typed ('cronbach_alpha'), not only its canonical type ('alpha')
    lab <- ifelse(trimws(raw[bad]) == orig_type[bad], paste0("'", orig_type[bad], "'"),
                  paste0("'", raw[bad], "' (read as '", orig_type[bad], "')"))
    warning(paste0(
      length(bad), " user_es_", suffix, " row(s) typed as ",
      paste(unique(lab), collapse = ", "),
      " in user_es_original_measure_", suffix, " were not passed through: no conversion ",
      "to '", target, "' exists, and the value is not a '", target, "'."),
      call. = FALSE)
  }
  setdiff(idx, bad)
}

# Is the target measure's analysis scale set by a package argument rather than by
# the measure name?
#
# For every other measure, "the user says it is already a `g`" pins the scale, so
# writing the value through unconverted is a defensible default. For alpha, icc
# and prop it is not: `measure = "alpha"` returns ln(1 - alpha) under the default
# alpha_to_es = "bonett" and alpha itself under "raw", so the same column name
# means two different quantities. An unconverted passthrough therefore drops a
# raw coefficient into a transformed pool: an alpha of 0.91 landing at +0.91
# beside native rows near -2.12, carrying roughly nineteen times the correct
# inverse-variance weight, flagged only as "implies a negative Cronbach's alpha",
# which blames the extraction rather than the scale.
#
# Returns TRUE when the active transform is not the identity, that is, when a
# passthrough cannot be correct. Under `*_to_es = "raw"` the analysis scale is
# the coefficient scale and the passthrough is allowed unchanged.
.user_passthrough_blocked <- function(target, alpha_to_es = "bonett",
                                      icc_to_es = "bonett", prop_to_es = "raw",
                                      omega_to_es = "bonett") {
  if (length(target) != 1 || is.na(target) || !is.character(target)) return(FALSE)
  # folded as the native routes fold them: 'Raw' or ' raw' is the identity there, and was
  # refused here with the advice to set the option to 'raw' (audit 2026-11-06, nB-02 for
  # prop_to_es; Q5, decided on 2026-11-07, for the three reliability options)
  switch(target,
    "alpha" = !identical(.fold_option(alpha_to_es), "raw"),
    "omega" = !identical(.fold_option(omega_to_es), "raw"),
    "icc"   = !identical(.fold_option(icc_to_es), "raw"),
    "prop"  = !identical(.fold_option(prop_to_es), "raw"),
    FALSE
  )
}

# Message shared by the crude and adjusted routes.
#
# Two things this must not overclaim. First, `*_to_es = "raw"` is a dataset-wide
# switch rather than a per-row rescue: it re-scales every native cronbach_alpha,
# icc and prop row in the pool too, so it must not be offered as if it fixed only
# the offending row. Second, for measure = "alpha", "icc" or "prop" the adjusted
# user route is not in the convert_df() hierarchy at all, so nothing on that route
# could have received a weight in the first place, and claiming a weight error was
# averted would be false there.
.user_passthrough_block_msg <- function(target, scale_arg, scale_val, n_rows, suffix) {
  native <- switch(target,
    "alpha" = "'cronbach_alpha' + 'n_sample' + 'n_items'",
    "omega" = "'omega' + 'omega_se' (or 'omega_ci_lo' + 'omega_ci_up')",
    "icc"   = "'icc' + 'n_sample' + 'n_measurements'",
    "'prop' + 'n_sample'")
  paste0(
    "measure = '", target, "' is analysed on the '", scale_val, "' scale (",
    scale_arg, " = '", scale_val, "'), but user_es_", suffix, " values are read ",
    "on the coefficient scale, so an unconverted value cannot be correct here. ",
    n_rows, " row(s) were set to NA instead of being written onto the ",
    "transformed scale",
    if (suffix == "crude") " with a badly wrong meta-analytic weight" else "",
    ". Supply the coefficient in its native columns instead (", native, "). ",
    "Setting ", scale_arg, " = 'raw' would also accept these values, but it is a ",
    "dataset-wide change of analysis scale: it re-scales every other row too, ",
    "not just these. To report on the coefficient scale while analysing on the ",
    "transformed one, ",
    if (target == "prop") {
      paste0("back-transform the pooled result at the reporting step (for example ",
             "with metafor's transf.ilogit() or transf.ipft.hm()).")
    } else {
      "use reliability_backtransform() at the reporting step."
    }
  )
}

# output slots of the entered measure (dw mirrors d, etc.)
.user_slot_prefixes <- function(orig_type) {
  switch(orig_type,
    "d"   = c("d", "dw"),
    "dw"  = c("dw", "d"),
    "g"   = c("g", "gw"),
    "gw"  = c("gw", "g"),
    "md"  = c("md", "mdw"),
    "mdw" = c("mdw", "md"),
    "or"  = , "logor"  = "logor",
    "rr"  = , "logrr"  = "logrr",
    "irr" = , "logirr" = "logirr",
    "hr"  = , "loghr"  = "loghr",
    "r"   = "r",
    "z"   = "z",
    "rp"  = "rp",
    "zp"  = "zp",
    "rd"  = "rd",
    "nnt" = "nnt",
    NULL
  )
}

# CI to restore on the entered measure after dispatch (converters rebuild
# t-based CIs; the entered slot must stay wald-z coherent with the recovered SE)
.user_preserved_ci <- function(orig_measure_input, user_ci_lo, user_ci_up,
                                es_val, se_val) {
  # the canonical type of .user_normalise_type(), not the raw cell: 'OR ' and 'odds
  # ratio' are an OR here as in the dispatch (audit 2026-11-02b, C-02)
  orig <- .user_normalise_type(orig_measure_input)$type
  # a zero-width interval gives no variance and is not handed back either: the row takes
  # the standard error of its sizes where Q6 gives one (audit 2026-11-07, mB-01)
  user_gave_ci <- !is.na(user_ci_lo) & !is.na(user_ci_up) & user_ci_lo != user_ci_up
  natural_ratio <- orig %in% c("or", "rr", "irr", "hr")
  # ratio originals without a user ci: converters already build log-scale CIs
  additive <- orig %in% c("d", "g", "md", "dw", "gw", "mdw", "r", "z", "rd", "rp", "zp")

  log_lo <- suppressWarnings(log(user_ci_lo))
  log_up <- suppressWarnings(log(user_ci_up))
  log_lo[!is.finite(log_lo)] <- NA_real_
  log_up[!is.finite(log_up)] <- NA_real_

  z_lo <- ifelse(additive & !is.na(es_val) & !is.na(se_val),
                 es_val - qnorm(.975) * se_val, NA_real_)
  z_up <- ifelse(additive & !is.na(es_val) & !is.na(se_val),
                 es_val + qnorm(.975) * se_val, NA_real_)
  # A correlation entered with an SE and no CI: back-transformed Fisher interval
  # rather than r +/- 1.96 se, which can leave [-1, 1] (see es_from_pearson_r()).
  # a partial correlation's interval is built the same way (es_from_linreg_t())
  is_r <- orig %in% c("r", "rp") & !is.na(es_val) & !is.na(se_val) & abs(es_val) < 1
  # atanh() only on the rows it is used for: ifelse() evaluates both branches on every
  # row, and any other user value outside [-1, 1] raised "NaNs produced" (audit
  # 2026-10-07)
  es_r <- ifelse(is_r, es_val, 0)
  z_lo <- ifelse(is_r, tanh(atanh(es_r) - qnorm(.975) * se_val / (1 - es_r^2)), z_lo)
  z_up <- ifelse(is_r, tanh(atanh(es_r) + qnorm(.975) * se_val / (1 - es_r^2)), z_up)

  lo_raw <- ifelse(user_gave_ci, ifelse(natural_ratio, log_lo, user_ci_lo), z_lo)
  up_raw <- ifelse(user_gave_ci, ifelse(natural_ratio, log_up, user_ci_up), z_up)
  # The user's own bounds are handed back, ordered: a transposed pair is the same
  # interval (.ci_lower / .ci_upper, see R/internal_guards.R), so this route cannot
  # emit an inverted interval.
  list(lo = .ci_lower(lo_raw, up_raw), up = .ci_upper(lo_raw, up_raw),
       user_gave_ci = user_gave_ci)
}

# A user-entered correlation with a confidence interval: recover the precision on
# the Fisher-z scale, not the r scale.
#
# A correlation CI is almost always tanh(z +/- 1.96/sqrt(n - 3)) (cor.test, SPSS,
# metafor), i.e. asymmetric on the r scale. The generic CI fallback takes the r-scale
# half-width as the SE, and the "r" dispatch branch then delta-maps it to z as
# r_se / (1 - r^2). That does NOT return 1/sqrt(n - 3): measured at n = 30 the z SE
# came out 0.966x (r = .3) to 1.067x (r = .9) of the exact value -- inverse-variance
# weights 7% too large to 12% too small -- and the rebuilt z interval was shifted
# ([1.070, 1.875] against atanh(bounds) [1.095, 1.849] at r = .9). Transforming the
# BOUNDS first reproduces 1/sqrt(n - 3) exactly, which is the "CI read at the bounds"
# rule the omega and ICC routes already apply.
#
# The r-scale se stored here is the delta-method image of that z SE, so the "r"
# branch, which rebuilds z_se as r_se / (1 - r^2), recovers the bound-based z SE
# unchanged; d/g derived through .cor_to_smd_vec() inherit the corrected r_se too.
# A missing point estimate is the centre on the z scale, tanh(mean(atanh(bounds))),
# the correlation analogue of the geometric centre used for the ratio measures.
# Bounds at or beyond +/-1 have no z image and are left to the generic fallback (and
# to the B1/V-bounds checks). A user-supplied se is never overwritten.
.user_cor_from_ci <- function(orig_type, user_es, user_se, user_ci_lo, user_ci_up,
                              es_val, se_val) {
  # A partial correlation's interval is tanh(zp +/- 1.96 se) as well (es_from_linreg_t()
  # builds its own so), so 'rp' is read the same way (audit 2026-11-02b, C-04).
  idx <- which(orig_type %in% c("r", "rp") &
                 !is.na(user_ci_lo) & !is.na(user_ci_up) &
                 abs(user_ci_lo) < 1 & abs(user_ci_up) < 1 &
                 (is.na(user_se) | is.na(user_es)))
  if (length(idx) == 0) return(list(es = es_val, se = se_val))
  z_lo <- .ci_lower(atanh(user_ci_lo[idx]), atanh(user_ci_up[idx]))
  z_up <- .ci_upper(atanh(user_ci_lo[idx]), atanh(user_ci_up[idx]))
  es_val[idx] <- ifelse(is.na(user_es[idx]), tanh((z_lo + z_up) / 2), user_es[idx])
  z_se <- .ci_width(z_lo, z_up) / (2 * qnorm(.975))
  se_val[idx] <- ifelse(is.na(user_se[idx]),
                        z_se * (1 - es_val[idx]^2),
                        se_val[idx])
  list(es = es_val, se = se_val)
}

# Hedges' small-sample correction for the WITHIN-SUBJECT user-input branches.
#
# A paired design has one sample, so the correction runs on n - 1, which is what the
# native single-group pre/post kernel applies: .single_group_pre_post_to_smd() calls
# .d_j(n - 1) in its bonett, morris_drm and morris_dz branches (its morris_dav branch
# uses the Cousineau effective df 2(n - 1)/(1 + r^2) instead), and .paired_t_to_smd()
# routes through that same kernel. Named rather than line-numbered on purpose: the
# earlier "internal_multiple_formulas.R:1757/1790/1817" reference had drifted onto an
# unrelated roxygen block.
# The between-group "d"/"g" branches below use the pooled J(n_exp + n_nexp - 2)
# instead; mixing the two inside one gw pool would be wrong by ~0.8% at n = 50
# (J(49) = 0.98460 against J(98) = 0.99232). n is read from n_exp, the column the
# within-group routes use for the paired sample size, falling back to n_sample.
#
# No sample size means no correction is identified: J = 1 carries the entered
# value through unconverted rather than dropping the row, the same choice the
# "g" branch already makes.
.user_within_j <- function(n_exp, n_sample) {
  n <- ifelse(!is.na(n_exp), n_exp, n_sample)
  J <- .d_j(n - 1)
  # Two different NAs, and only one of them means "no correction is identified".
  # A MISSING sample size means J cannot be formed at all, so the entered value is
  # carried through uncorrected (J = 1), as the "g" branch does. A SUPPLIED sample size
  # with df <= 1 is a different statement: .d_j() has already warned that Hedges' J is
  # undefined there, and collapsing that to 1 would silently return an UNCORRECTED gw
  # while the warning says the row yields NA. Propagate the NA instead.
  ifelse(is.na(n), 1, J)
}

# Read a conversion-method argument for the rows a dispatch batch keeps.
#
# convert_df() supports specifying or_to_rr / or_to_cor / smd_to_cor / cor_to_smd /
# rr_to_or per row as a dataset column, and merges the column with the dataset-level
# argument before calling the routes. The user-input route therefore has to accept
# BOTH shapes: a length-1 argument (a direct call, or a dataset with no such column)
# and a length-nrow vector (the merged column). The rows are dispatched in batches of
# one entered measure, so the vector must be subset by the batch's row indices --
# recycling it by the batch length instead would hand a row the method cell of some
# other study as soon as one row is dispatched elsewhere or dropped.
.user_method_by_row <- function(method, idx, len) {
  rep_len(method, len)[idx]
}

# Rows of a user r / z batch converted with cor_to_smd = "mathur" whose n_sample is 3 or
# fewer. Mathur's variance carries the variance of Fisher's z, 1/(n_sample - 3), which is
# undefined there, and the native es_from_pearson_r() gives no d at that n. The user
# branches gave one: at n_sample = 3 with an SE of Inf, at 2 with the NaN SE replaced by
# .es_from_d()'s two-group default for arms of 1 and 1, a variance of another estimator
# (audit 2026-11-06, nB-06). Only the mathur rows: viechtbauer and cooper read the
# entered SE. The row leaves a d pool, so one warning names the count.
.user_mathur_small_n <- function(cor_to_smd, n_s, r, r_se) {
  small <- .fold_option(cor_to_smd) %in% "mathur" & !is.na(n_s) & n_s <= 3 &
    !is.na(r) & !is.na(r_se)
  if (any(small)) {
    warning(sprintf(paste0(
      "%d user-entered correlation(s) with n_sample of 3 or fewer give no standardized ",
      "mean difference under cor_to_smd = 'mathur': the variance of Fisher's z, ",
      "1/(n_sample - 3), is not defined there."), sum(small)), call. = FALSE)
  }
  small
}

# ---- Options of the two user routes (audit 2026-11-07, mM-02) ----------------------
#
# Every native route stops on an unknown option (es_from_pearson_r(cor_to_smd = 'xyz')),
# the user routes did not: cor_to_smd = 'xyz' gave g = NA without a message, and an
# unknown smd_to_cor / alpha_to_es / prop_to_es / smd_var was ignored where the
# conversion did not read it. Each option is checked here against the values the native
# routes accept, with their message, and returned folded (case and surrounding spaces,
# Q5 of 2026-11-07). The method options may be per-row vectors (convert_df() passes the
# merged columns); a missing cell is left to the route that reads it.
.user_check_options <- function(opts) {
  mv <- .method_option_values()
  lab <- .method_option_labels()
  scale_choices <- list(
    alpha_to_es = c("bonett", "raw", "hakstian_whalen"),
    omega_to_es = c("bonett", "raw", "hakstian_whalen"),
    icc_to_es = c("bonett", "raw", "fisher_tf"),
    prop_to_es = c("raw", "logit", "freeman_tukey"))
  for (nm in names(opts)) {
    raw <- opts[[nm]]
    if (is.null(raw) || !length(raw)) next
    folded <- tolower(trimws(as.character(raw)))
    allowed <- if (nm %in% names(mv)) mv[[nm]] else scale_choices[[nm]]
    bad <- !is.na(raw) & !folded %in% allowed
    if (any(bad)) {
      possible <- if (nm %in% names(lab)) lab[[nm]] else paste0("'", allowed, "'", collapse = ", ")
      stop("'", paste(unique(as.character(raw[bad])), collapse = "', '"),
           "' not in tolerated values for the '", nm, "' argument. Possible inputs are: ",
           possible, ".", call. = FALSE)
    }
    opts[[nm]] <- ifelse(is.na(raw), NA_character_, folded)
  }
  opts
}

# ---- The range of an entered value (audit 2026-11-07, mD-01 / mD-02) ---------------
#
# The measure a value is read as: its label (canonical type), or the measure requested
# when the label is empty (the documented passthrough). The Tier-1 validation of
# convert_df() sets a value outside the range of that measure to missing; a direct call,
# and convert_df(correct_inputs = FALSE), reach the route with it. The typed rd, r, rp
# and nnt were refused by their branch without a word, and the passthrough of an empty
# label, or of a prop / alpha / omega / icc typed under its own measure, refused nothing:
# a risk difference of 15 left blank under measure = "rd", an omega of -0.2 under
# omega_to_es = "raw". The bounds are those of V11 for the native columns: omega in
# [0, 1], an ICC in [-1, 1] (the user route never steps an average-measures ICC down).
.user_out_of_domain <- function(type, x) {
  t <- ifelse(is.na(type), "", type)
  v <- ifelse(is.na(x), 0, x)
  out <- (t %in% c("rd", "r", "rp", "icc") & abs(v) > 1) |
    (t %in% c("prop", "omega") & (v < 0 | v > 1)) |
    (t %in% "alpha" & v > 1) |
    (t %in% "nnt" & abs(v) < 1)
  out & !is.na(x)
}

# A correlation of exactly +-1, or a Fisher's z whose correlation is +-1 in double
# precision, has no sampling variance: kept without a standard error (C-05 of 2026-11-02),
# for an empty label as for a typed one.
.user_cor_edge <- function(type, x) {
  t <- ifelse(is.na(type), "", type)
  v <- ifelse(is.na(x), 0, x)
  ((t %in% c("r", "rp") & abs(v) == 1) | (t %in% c("z", "zp") & abs(tanh(v)) >= 1)) &
    !is.na(x)
}

.user_domain_label <- c(
  rd = "a risk difference lies in [-1, 1]", r = "a correlation lies in [-1, 1]",
  rp = "a partial correlation lies in [-1, 1]",
  nnt = "an NNT is 1 or more in absolute value", prop = "a proportion lies in [0, 1]",
  alpha = "Cronbach's alpha is at most 1", omega = "McDonald's omega lies in [0, 1]",
  icc = "an ICC lies in [-1, 1]")

# Rows of a user route whose value is outside the range of its measure (`out`, no
# estimate) or a correlation of +-1 (`edge`, kept without a standard error), among the
# rows the route would use: the converted types (`has_known_type`) and the passthrough
# rows that survived the refusals above. One warning names each case.
.user_domain_rows <- function(orig_type, target, es_val, has_known_type, passthrough_idx,
                              suffix) {
  len <- length(es_val)
  pt <- seq_len(len) %in% passthrough_idx
  type <- orig_type
  type[pt] <- ifelse(is.na(orig_type[pt]), target, orig_type[pt])
  used <- (has_known_type | pt) & !is.na(es_val)
  out <- which(used & .user_out_of_domain(type, es_val))
  edge <- which(used & .user_cor_edge(type, es_val) & !seq_len(len) %in% out)
  if (length(out) > 0) {
    warning(paste0(
      length(out), " user_es_", suffix, " row(s) give no effect size: the value is ",
      "outside the range of the measure it is entered as (",
      paste(unique(.user_domain_label[type[out]]), collapse = ", "), ")."),
      call. = FALSE)
  }
  if (length(edge) > 0) {
    warning(paste0(
      length(edge), " user_es_", suffix, " row(s) carry a correlation of 1 or -1 (or a ",
      "Fisher's z whose correlation is 1 or -1): the value is kept without a standard ",
      "error, so it is not pooled."),
      call. = FALSE)
  }
  list(out = out, edge = edge)
}

# ---- A value entered without a usable standard error (Q6, audit 2026-11-07, mB-01) ----
#
# Decided by the maintainer on 2026-11-07 (answer C, with the main session's ruling on the
# four cases it left open: a user value without a usable SE or interval receives what the
# native column gives with the same inputs, under every between-group measure). A d, g, r
# or z entered with neither a usable standard error nor a usable interval (none given, a
# standard error of 0 or below, a zero-width interval, including those the Tier-1
# validation sets to missing), typed or with an empty label read as the measure requested:
#  - a crude d or g is read as the cohen_d / hedges_g column: the standard error its group
#    sizes give two independent groups, sqrt(1/n_exp + 1/n_nexp + d^2/(2N)) (with J for g,
#    and smd_var), is .es_from_d()'s default, which the d and g branches compute, and the
#    r, z and log OR follow from it as they do on that column;
#  - an adjusted d or g is read as the cohen_d_adj column: the ANCOVA standard error with
#    cov_outcome_r and n_cov_ancova (0 when blank), none without cov_outcome_r;
#  - an r or z is read as the pearson_r / fisher_z column: (1 - r^2)/sqrt(n - 1) for r,
#    1/sqrt(n - 3) for z, n the sample size (n_sample, or the two groups), and d, g and
#    the log OR from es_from_pearson_r() with the row's cor_to_smd and Mathur inputs;
#  - under dw / gw / mdw no variance is invented: a paired value has no two-group standard
#    error, even typed 'd' or 'g'. .es_from_d() filled a missing d_se with its two-group
#    default, and the d / g branches mirrored it onto dw and gw, which the review was then
#    accused of (pre and post as two independent groups). The dw / gw mirrors of a d / g
#    carry no variance under any measure.
# The rows of a d or g that leave the pool (under dw / gw, or adjusted without
# cov_outcome_r) are named by one warning.
.user_no_se <- function(res, orig_type, es_val, se_val, target, has_known_type,
                        n_exp, n_nexp, n_sample, suffix = "crude",
                        smd_to_cor = "viechtbauer", smd_var = "borenstein",
                        cor_to_smd = "viechtbauer", sd_iv = NA_real_,
                        unit_increase_iv = NA_real_, unit_type = "raw_scale",
                        cov_outcome_r = NA_real_, n_cov_ancova = NA_real_) {
  len <- length(es_val)
  smd_to_cor <- rep_len(smd_to_cor, len); smd_var <- rep_len(smd_var, len)
  cor_to_smd <- rep_len(cor_to_smd, len); sd_iv <- rep_len(sd_iv, len)
  unit_increase_iv <- rep_len(unit_increase_iv, len); unit_type <- rep_len(unit_type, len)
  cov_outcome_r <- rep_len(cov_outcome_r, len); n_cov_ancova <- rep_len(n_cov_ancova, len)
  rows <- which(has_known_type & !is.na(es_val) & is.na(se_val) &
                  orig_type %in% c("d", "g", "r", "z"))
  if (length(rows) == 0) return(res)
  var_cols <- grep("_(se|ci_lo|ci_up)$", names(res), value = TRUE)
  smd_rows <- rows[orig_type[rows] %in% c("d", "g")]
  cor_rows <- rows[orig_type[rows] %in% c("r", "z")]
  tgt_se <- paste0(target, "_se")
  before <- if (tgt_se %in% names(res)) res[[tgt_se]] else rep(NA_real_, nrow(res))
  set_cols <- function(res, src, idx) {
    for (v in intersect(.user_native_cols, names(src))) {
      if (!v %in% names(res)) res[[v]] <- rep(NA_real_, nrow(res))
      res[[v]][idx] <- src[[v]]
    }
    res
  }
  if (target %in% c("dw", "gw", "mdw")) {
    for (v in var_cols) res[[v]][rows] <- NA_real_
  } else {
    # the paired mirrors of a d / g carry no variance of their own
    for (v in grep("^(dw|gw)_", var_cols, value = TRUE)) res[[v]][smd_rows] <- NA_real_
    if (suffix == "adj" && length(smd_rows) > 0) {
      # an adjusted d or g: the cohen_d_adj column, on the arms .fill_arms() completes
      # (n_sample alone is two groups of n_sample / 2, as for the crude d)
      ar <- .fill_arms(n_exp[smd_rows], n_nexp[smd_rows], n_sample[smd_rows])
      q <- n_cov_ancova[smd_rows]
      q[is.na(q)] <- 0                              # convert_df()'s fill of a blank count
      J <- suppressWarnings(.d_j(ar$n_exp + ar$n_nexp - 2 - q))
      J <- ifelse(is.na(J), 1, J)                   # as the g branch: no df, no correction
      d_in <- ifelse(orig_type[smd_rows] %in% "g", es_val[smd_rows] / J, es_val[smd_rows])
      ad <- suppressWarnings(es_from_cohen_d_adj(
        cohen_d_adj = d_in, n_cov_ancova = q, cov_outcome_r = cov_outcome_r[smd_rows],
        n_exp = ar$n_exp, n_nexp = ar$n_nexp, smd_to_cor = smd_to_cor[smd_rows],
        smd_var = smd_var[smd_rows]))
      res <- set_cols(res, ad, smd_rows)
    }
    if (length(cor_rows) > 0 && "r" %in% names(res)) {
      # the pearson_r column (fisher_z reads tanh(z) through it) with the row's inputs
      pr <- suppressWarnings(suppressMessages(es_from_pearson_r(
        pearson_r = res$r[cor_rows], n_sample = n_sample[cor_rows], n_exp = n_exp[cor_rows],
        n_nexp = n_nexp[cor_rows], cor_to_smd = cor_to_smd[cor_rows], sd_iv = sd_iv[cor_rows],
        unit_increase_iv = unit_increase_iv[cor_rows], unit_type = unit_type[cor_rows])))
      res <- set_cols(res, pr, cor_rows)
    }
  }
  after <- if (tgt_se %in% names(res)) res[[tgt_se]] else rep(NA_real_, nrow(res))
  lost <- smd_rows[!is.na(before[smd_rows]) & is.na(after[smd_rows])]
  if (length(lost) > 0) {
    within <- target %in% c("dw", "gw", "mdw")
    warning(paste0(
      length(lost), " user_es_", suffix, " row(s) entered as a d or a g with neither a ",
      "standard error nor a usable interval give no estimate",
      if (within) paste0(
        " under measure = '", target, "': a within-group effect has no standard error ",
        "that the group sizes alone can give. A within-group d or g reported by the study ",
        "goes in 'paired_d_exp' or 'paired_g_exp', with 'paired_d_type'.")
      else paste0(
        ": the standard error of an adjusted d computed from the group sizes needs ",
        "'cov_outcome_r' (and 'n_cov_ancova'), as for 'cohen_d_adj'.")),
      call. = FALSE)
  }
  res
}

# The columns the native d / g / r routes return, copied onto a user row read as one of them
.user_native_cols <- as.vector(outer(c("d", "g", "r", "z", "logor"),
                                     c("", "_se", "_ci_lo", "_ci_up"), paste0))

.dispatch_user_conversion <- function(original_type, es_val, se_val,
                                       n_exp, n_nexp, n_sample,
                                       n_cases, n_controls,
                                       baseline_risk, small_margin_prop,
                                       or_to_rr, or_to_cor, smd_to_cor,
                                       cor_to_smd, rr_to_or,
                                       smd_var = "borenstein",
                                       sd_iv = NA_real_, unit_increase_iv = NA_real_,
                                       unit_type = "raw_scale") {
  len <- length(es_val)
  no_reverse <- rep(FALSE, len)
  # The inputs of cor_to_smd = "mathur", per row (audit 2026-11-02b, C-06): they were
  # passed to .cor_to_smd_vec() as NA, so a user r or z never gave a d under mathur.
  sd_iv <- rep_len(sd_iv, len)
  unit_increase_iv <- rep_len(unit_increase_iv, len)
  unit_type <- rep_len(unit_type, len)

  # A scalar argument and a per-row vector are both allowed (see
  # .user_method_by_row()); expanding once here lets every branch below index by row
  # and hands the underlying routes the vector shape they already accept.
  or_to_rr <- rep_len(or_to_rr, len)
  or_to_cor <- rep_len(or_to_cor, len)
  smd_to_cor <- rep_len(smd_to_cor, len)
  cor_to_smd <- rep_len(cor_to_smd, len)
  rr_to_or <- rep_len(rr_to_or, len)
  smd_var <- rep_len(smd_var, len)

  switch(original_type,
    "d" = {
      # smd_var reaches .es_from_d(): it sets the standard error of a d entered without
      # one (Q6, see .user_no_se()), as on the cohen_d column; an entered SE is kept.
      res_d <- .es_from_d(d = es_val, d_se = se_val,
                 n_exp = n_exp, n_nexp = n_nexp, n_sample = n_sample,
                 smd_to_cor = smd_to_cor, reverse = no_reverse, smd_var = smd_var)
      # dw = d for user input
      res_d$dw       <- res_d$d
      res_d$dw_se    <- res_d$d_se
      res_d$dw_ci_lo <- res_d$d_ci_lo
      res_d$dw_ci_up <- res_d$d_ci_up
      res_d
    },
    "g" = {
      # g -> d, keeping the user se. The df must be the one .es_from_d() will use, so
      # the arms are completed from n_sample FIRST (n_sample alone, or n_sample with
      # one arm, used to leave df = NA here, J = 1, and the entered g was then
      # re-corrected by J(n_sample - 2) inside .es_from_d(): 0.5 -> 0.4788).
      .arms <- .fill_arms(n_exp, n_nexp, n_sample)
      df <- .arms$n_exp + .arms$n_nexp - 2
      J <- suppressWarnings(.d_j(df))
      # no sample sizes: J = 1
      J <- ifelse(is.na(J), 1, J)
      d <- es_val / J
      d_se <- se_val / J
      res_g <- .es_from_d(d = d, d_se = d_se,
                 n_exp = .arms$n_exp, n_nexp = .arms$n_nexp, n_sample = .arms$n_sample,
                 smd_to_cor = smd_to_cor, reverse = no_reverse, smd_var = smd_var)
      # keep user g/se when conversion returned NA
      res_g$g <- ifelse(is.na(res_g$g) & !is.na(es_val), es_val, res_g$g)
      res_g$g_se <- ifelse(is.na(res_g$g_se) & !is.na(se_val), se_val, res_g$g_se)
      res_g$g_ci_lo <- ifelse(is.na(res_g$g_ci_lo) & !is.na(es_val) & !is.na(se_val),
                               es_val - qnorm(.975) * se_val, res_g$g_ci_lo)
      res_g$g_ci_up <- ifelse(is.na(res_g$g_ci_up) & !is.na(es_val) & !is.na(se_val),
                               es_val + qnorm(.975) * se_val, res_g$g_ci_up)
      res_g$gw       <- res_g$g
      res_g$gw_se    <- res_g$g_se
      res_g$gw_ci_lo <- res_g$g_ci_lo
      res_g$gw_ci_up <- res_g$g_ci_up
      res_g
    },
    "logor" = {
      es_from_or_se(or = exp(es_val), logor_se = se_val,
                    baseline_risk = baseline_risk,
                    small_margin_prop = small_margin_prop,
                    n_exp = n_exp, n_nexp = n_nexp,
                    n_cases = n_cases, n_controls = n_controls,
                    n_sample = n_sample,
                    or_to_rr = or_to_rr, or_to_cor = or_to_cor,
                    reverse_or = no_reverse)
    },
    "or" = {
      # se on the log scale
      es_from_or_se(or = es_val, logor_se = se_val,
                    baseline_risk = baseline_risk,
                    small_margin_prop = small_margin_prop,
                    n_exp = n_exp, n_nexp = n_nexp,
                    n_cases = n_cases, n_controls = n_controls,
                    n_sample = n_sample,
                    or_to_rr = or_to_rr, or_to_cor = or_to_cor,
                    reverse_or = no_reverse)
    },
    "logrr" = {
      # A risk ratio is a ratio-family measure: convert to OR, NNT and RD only,
      # not to an SMD or correlation. Reaching a standardized family would route
      # through the OR and an assumed baseline risk (not identified from the RR
      # alone, anti-conservative SE); this matches the risk-ratio pipeline
      # measure (es_from_rr_se) and the risk-difference user path. To obtain a
      # D/G/R/Z from a risk ratio, enter it as an odds ratio instead.
      es_from_rr_se(rr = exp(es_val), logrr_se = se_val,
                    baseline_risk = baseline_risk,
                    n_exp = n_exp, n_nexp = n_nexp,
                    n_cases = n_cases, n_controls = n_controls,
                    rr_to_or = rr_to_or,
                    reverse_rr = no_reverse)
    },
    "rr" = {
      # See the logrr case: a risk ratio converts to OR / NNT / RD only.
      es_from_rr_se(rr = es_val, logrr_se = se_val,
                    baseline_risk = baseline_risk,
                    n_exp = n_exp, n_nexp = n_nexp,
                    n_cases = n_cases, n_controls = n_controls,
                    rr_to_or = rr_to_or,
                    reverse_rr = no_reverse)
    },
    "r" = {
      r <- es_val
      r_se_user <- se_val
      # The guard of the native correlation routes (es_from_pearson_r()): a correlation of
      # +-1 is kept without a standard error, z or d, and one beyond +-1 is not a
      # correlation. Unguarded, r = 1 gave z = Inf and d = 2.635 with an ordinary SE, and
      # r = 1.2 a negative z SE and d = 6.6 (audit 2026-11-02b, C-05).
      r_out <- !is.na(r) & abs(r) > 1
      r[r_out] <- NA_real_
      r_edge <- !is.na(r) & abs(r) >= 1
      r_se_user[r_edge | r_out] <- NA_real_
      # n_sample with one arm determines the other (es_from_pearson_r() idiom); only
      # n_sample ALONE is split 50/50, and that split is never handed to the r -> d
      # inversion below (see .rtod_delta()).
      n_nexp_k <- ifelse(is.na(n_nexp) & !is.na(n_sample) & !is.na(n_exp), n_sample - n_exp, n_nexp)
      n_exp_k  <- ifelse(is.na(n_exp)  & !is.na(n_sample) & !is.na(n_nexp), n_sample - n_nexp, n_exp)
      .arms <- .fill_arms(n_exp_k, n_nexp_k, n_sample)
      n_s <- .arms$n_sample; n_e <- .arms$n_exp; n_ne <- .arms$n_nexp

      # no d of Mathur at n_sample <= 3 (audit 2026-11-06, nB-06), see .user_mathur_small_n()
      mathur_small <- .user_mathur_small_n(cor_to_smd, n_s, r, r_se_user)
      nn <- which(!is.na(r) & !r_edge & !is.na(r_se_user) & !is.na(n_s) & !mathur_small)
      d_val <- d_se_val <- rep(NA_real_, len)
      if (length(nn) > 0) {
        d_res <- .cor_to_smd_vec(
          r = r[nn], r_se = r_se_user[nn], n_sample = n_s[nn],
          sd_iv = sd_iv[nn], unit_increase_iv = unit_increase_iv[nn],
          unit_type = unit_type[nn],
          # nn drops the rows with no se or no n, so the method column has to be
          # read at those row indices, not recycled onto the survivors.
          cor_to_smd = cor_to_smd[nn],
          # arms known after the one-arm back-fill only, never the n_s / 2 split
          n_exp = ifelse(!is.na(n_exp_k[nn]) & !is.na(n_nexp_k[nn]), n_exp_k[nn], NA_real_),
          n_nexp = ifelse(!is.na(n_exp_k[nn]) & !is.na(n_nexp_k[nn]), n_nexp_k[nn], NA_real_))
        d_val[nn] <- unlist(d_res[, 1])
        d_se_val[nn] <- unlist(d_res[, 2])
      }

      es <- .es_from_d(d = d_val, d_se = d_se_val,
                       n_exp = n_e, n_nexp = n_ne, n_sample = n_s,
                       reverse = no_reverse)
      # a d whose conversion gave no SE keeps none: .es_from_d() fills a missing d_se
      # with its two-group default (audit 2026-11-06, nB-06)
      es <- .blank_unsupported_se(es, !is.na(d_val) & is.na(d_se_val))

      es$r <- r
      es$r_se <- r_se_user
      z_val <- ifelse(r_edge, NA_real_, atanh(ifelse(r_edge, 0, r)))
      z_se_val <- r_se_user / (1 - r^2)
      es$z <- z_val
      es$z_se <- z_se_val
      es$z_ci_lo <- z_val - qnorm(.975) * z_se_val
      es$z_ci_up <- z_val + qnorm(.975) * z_se_val
      # r interval = back-transformed z interval (see es_from_pearson_r()); a
      # user-supplied r CI is restored verbatim by .user_preserved_ci() afterwards
      es$r_ci_lo <- tanh(es$z_ci_lo)
      es$r_ci_up <- tanh(es$z_ci_up)
      es
    },
    "z" = {
      z_user <- es_val
      z_se_user <- se_val
      r <- tanh(z_user)
      # tanh() reaches +-1 in double precision from |z| of about 19 (and at z = +-Inf):
      # r is then kept without a standard error, z or d, as es_from_fisher_z() does. The
      # z = 25 of a user row gave r_se = 0 and d_se = 0, an infinite weight (C-05).
      r_edge <- !is.na(r) & abs(r) >= 1
      z_user[r_edge] <- NA_real_
      z_se_user[r_edge] <- NA_real_
      r_se_user <- z_se_user * (1 - r^2)  # inverse delta method
      # n_sample with one arm determines the other (es_from_pearson_r() idiom); only
      # n_sample ALONE is split 50/50, and that split is never handed to the r -> d
      # inversion below (see .rtod_delta()).
      n_nexp_k <- ifelse(is.na(n_nexp) & !is.na(n_sample) & !is.na(n_exp), n_sample - n_exp, n_nexp)
      n_exp_k  <- ifelse(is.na(n_exp)  & !is.na(n_sample) & !is.na(n_nexp), n_sample - n_nexp, n_exp)
      .arms <- .fill_arms(n_exp_k, n_nexp_k, n_sample)
      n_s <- .arms$n_sample; n_e <- .arms$n_exp; n_ne <- .arms$n_nexp

      # no d of Mathur at n_sample <= 3 (audit 2026-11-06, nB-06), see .user_mathur_small_n()
      mathur_small <- .user_mathur_small_n(cor_to_smd, n_s, r, r_se_user)
      nn <- which(!is.na(r) & !r_edge & !is.na(r_se_user) & !is.na(n_s) & !mathur_small)
      d_val <- d_se_val <- rep(NA_real_, len)
      if (length(nn) > 0) {
        d_res <- .cor_to_smd_vec(
          r = r[nn], r_se = r_se_user[nn], n_sample = n_s[nn],
          sd_iv = sd_iv[nn], unit_increase_iv = unit_increase_iv[nn],
          unit_type = unit_type[nn],
          # nn drops the rows with no se or no n, so the method column has to be
          # read at those row indices, not recycled onto the survivors.
          cor_to_smd = cor_to_smd[nn],
          # arms known after the one-arm back-fill only, never the n_s / 2 split
          n_exp = ifelse(!is.na(n_exp_k[nn]) & !is.na(n_nexp_k[nn]), n_exp_k[nn], NA_real_),
          n_nexp = ifelse(!is.na(n_exp_k[nn]) & !is.na(n_nexp_k[nn]), n_nexp_k[nn], NA_real_))
        d_val[nn] <- unlist(d_res[, 1])
        d_se_val[nn] <- unlist(d_res[, 2])
      }

      es <- .es_from_d(d = d_val, d_se = d_se_val,
                       n_exp = n_e, n_nexp = n_ne, n_sample = n_s,
                       reverse = no_reverse)
      # a d whose conversion gave no SE keeps none: .es_from_d() fills a missing d_se
      # with its two-group default (audit 2026-11-06, nB-06)
      es <- .blank_unsupported_se(es, !is.na(d_val) & is.na(d_se_val))

      es$r <- r
      es$r_se <- r_se_user
      es$z <- z_user
      es$z_se <- z_se_user
      es$z_ci_lo <- z_user - qnorm(.975) * z_se_user
      es$z_ci_up <- z_user + qnorm(.975) * z_se_user
      es$r_ci_lo <- tanh(es$z_ci_lo)
      es$r_ci_up <- tanh(es$z_ci_up)
      es
    },
    # A partial correlation and its Fisher z convert into each other exactly as r and z
    # do (atanh / tanh, delta method on the SE, back-transformed interval), and into
    # nothing else: a partial correlation is not a bivariate one (decided by the
    # maintainer, 2026-11-02, Q6). The route refuses rp / zp under any other measure.
    "rp" = {
      rp <- es_val
      rp_se <- se_val
      rp_out <- !is.na(rp) & abs(rp) > 1
      rp[rp_out] <- NA_real_
      edge <- !is.na(rp) & abs(rp) >= 1
      rp_se[edge | rp_out] <- NA_real_
      zp <- ifelse(is.na(rp) | edge, NA_real_, atanh(ifelse(is.na(rp) | edge, 0, rp)))
      zp_se <- rp_se / (1 - rp^2)
      zp_lo <- zp - qnorm(.975) * zp_se
      zp_up <- zp + qnorm(.975) * zp_se
      data.frame(rp = rp, rp_se = rp_se, rp_ci_lo = tanh(zp_lo), rp_ci_up = tanh(zp_up),
                 zp = zp, zp_se = zp_se, zp_ci_lo = zp_lo, zp_ci_up = zp_up)
    },
    "zp" = {
      zp <- es_val
      zp_se <- se_val
      rp <- tanh(zp)
      edge <- !is.na(rp) & abs(rp) >= 1
      zp[edge] <- NA_real_
      zp_se[edge] <- NA_real_
      rp_se <- zp_se * (1 - rp^2)
      zp_lo <- zp - qnorm(.975) * zp_se
      zp_up <- zp + qnorm(.975) * zp_se
      data.frame(rp = rp, rp_se = rp_se, rp_ci_lo = tanh(zp_lo), rp_ci_up = tanh(zp_up),
                 zp = zp, zp_se = zp_se, zp_ci_lo = zp_lo, zp_ci_up = zp_up)
    },
    "rd" = {
      es_from_rd_se(rd = es_val, rd_se = se_val,
                    baseline_risk = baseline_risk,
                    n_exp = n_exp, n_nexp = n_nexp,
                    n_cases = n_cases, n_controls = n_controls,
                    n_sample = n_sample,
                    reverse_rd = no_reverse)
    },
    "md" = {
      can_convert <- !is.na(n_exp) & !is.na(n_nexp) & n_exp > 0 & n_nexp > 0
      if (any(can_convert)) {
        res_md <- es_from_md_se(md = es_val, md_se = se_val,
                      n_exp = n_exp, n_nexp = n_nexp,
                      smd_to_cor = smd_to_cor, smd_var = smd_var,
                      reverse_md = no_reverse)
        no_convert <- which(!can_convert)
        if (length(no_convert) > 0) {
          res_md$md[no_convert] <- es_val[no_convert]
          res_md$md_se[no_convert] <- se_val[no_convert]
          res_md$md_ci_lo[no_convert] <- es_val[no_convert] - qnorm(.975) * se_val[no_convert]
          res_md$md_ci_up[no_convert] <- es_val[no_convert] + qnorm(.975) * se_val[no_convert]
        }
      } else {
        res_md <- data.frame(
          md = es_val,
          md_se = se_val,
          md_ci_lo = es_val - qnorm(.975) * se_val,
          md_ci_up = es_val + qnorm(.975) * se_val
        )
      }
      res_md$mdw       <- res_md$md
      res_md$mdw_se    <- res_md$md_se
      res_md$mdw_ci_lo <- res_md$md_ci_lo
      res_md$mdw_ci_up <- res_md$md_ci_up
      res_md
    },
    "logirr" = {
      data.frame(
        logirr = es_val,
        logirr_se = se_val,
        logirr_ci_lo = es_val - qnorm(.975) * se_val,
        logirr_ci_up = es_val + qnorm(.975) * se_val
      )
    },
    "loghr" = {
      data.frame(
        loghr = es_val,
        loghr_se = se_val,
        loghr_ci_lo = es_val - qnorm(.975) * se_val,
        loghr_ci_up = es_val + qnorm(.975) * se_val
      )
    },
    "nnt" = {
      # nnt -> rd
      rd <- ifelse(es_val == 0, NA, 1 / es_val)
      rd_se <- ifelse(es_val == 0 | se_val == 0, NA, se_val / es_val^2)
      res <- es_from_rd_se(rd = rd, rd_se = rd_se,
                           baseline_risk = baseline_risk,
                           n_exp = n_exp, n_nexp = n_nexp,
                           n_cases = n_cases, n_controls = n_controls,
                           n_sample = n_sample,
                           reverse_rd = no_reverse)
      # keep the RD-inverted CI (Altman 1998)
      # |NNT| < 1 is |RD| > 1, which es_from_rd_se() refuses (B-03): copying the entered
      # value back over its NA kept an NNT of 1/15 (a risk difference of 15 typed as an
      # NNT) with 99.99% of the weight of a measure = "nnt" pool (audit 2026-11-06, nB-01).
      # |NNT| = 1 (a risk difference of +-1) is kept; the interval is not handed back on a
      # refused row (see the interval restore in the two user routes).
      nnt_bad <- !is.na(es_val) & abs(es_val) < 1
      res$nnt <- ifelse(nnt_bad, NA_real_, es_val)
      res$nnt_se <- ifelse(nnt_bad, NA_real_, se_val)
      res$nnt_ci_lo[nnt_bad] <- NA_real_
      res$nnt_ci_up[nnt_bad] <- NA_real_
      res
    },
    "mdw" = {
      data.frame(
        mdw       = es_val,
        mdw_se    = se_val,
        mdw_ci_lo = es_val - qnorm(.975) * se_val,
        mdw_ci_up = es_val + qnorm(.975) * se_val,
        md        = es_val,
        md_se     = se_val,
        md_ci_lo  = es_val - qnorm(.975) * se_val,
        md_ci_up  = es_val + qnorm(.975) * se_val
      )
    },
    "dw" = {
      # The Hedges step is the ONLY cross-family conversion available from a
      # paired SMD, and it uses the within-subject J(n - 1) (see
      # .user_within_j()). The correlation and ratio families stay refused: the
      # point-biserial and Cox maps both assume two independent groups of size
      # n_exp and n_nexp, so neither is defined here. Without this step an
      # entered dw was dropped from every g-family pool while the numerically
      # identical d entry converted. See the @note on es_from_user_crude().
      J <- .user_within_j(n_exp, n_sample)
      g_val <- es_val * J
      g_se_val <- se_val * J
      data.frame(
        dw       = es_val,
        dw_se    = se_val,
        dw_ci_lo = es_val - qnorm(.975) * se_val,
        dw_ci_up = es_val + qnorm(.975) * se_val,
        d        = es_val,
        d_se     = se_val,
        d_ci_lo  = es_val - qnorm(.975) * se_val,
        d_ci_up  = es_val + qnorm(.975) * se_val,
        gw       = g_val,
        gw_se    = g_se_val,
        gw_ci_lo = g_val - qnorm(.975) * g_se_val,
        gw_ci_up = g_val + qnorm(.975) * g_se_val,
        g        = g_val,
        g_se     = g_se_val,
        g_ci_lo  = g_val - qnorm(.975) * g_se_val,
        g_ci_up  = g_val + qnorm(.975) * g_se_val
      )
    },
    "gw" = {
      # Mirror of the "dw" branch: un-correct by the within-subject J(n - 1) to
      # recover the paired d, and refuse the correlation/ratio families.
      J <- .user_within_j(n_exp, n_sample)
      d_val <- es_val / J
      d_se_val <- se_val / J
      data.frame(
        gw       = es_val,
        gw_se    = se_val,
        gw_ci_lo = es_val - qnorm(.975) * se_val,
        gw_ci_up = es_val + qnorm(.975) * se_val,
        g        = es_val,
        g_se     = se_val,
        g_ci_lo  = es_val - qnorm(.975) * se_val,
        g_ci_up  = es_val + qnorm(.975) * se_val,
        dw       = d_val,
        dw_se    = d_se_val,
        dw_ci_lo = d_val - qnorm(.975) * d_se_val,
        dw_ci_up = d_val + qnorm(.975) * d_se_val,
        d        = d_val,
        d_se     = d_se_val,
        d_ci_lo  = d_val - qnorm(.975) * d_se_val,
        d_ci_up  = d_val + qnorm(.975) * d_se_val
      )
    },
    NULL
  )
}


#' Enter a reported crude effect size, with optional conversion
#'
#' @param user_es_original_measure_crude the type of effect size entered (see details).
#' @param user_es_crude effect size value. A risk difference is entered as the control
#'   risk minus the exposed risk, so that a protective effect is positive (the reverse of
#'   metafor and of most papers), as in \code{\link{es_from_rd_se}}.
#' @param user_se_crude standard error of the effect size (on the log scale for the or/rr/irr/hr measures)
#' @param user_ci_lo_crude lower bound of the 95% CI around the effect size value
#' @param user_ci_up_crude upper bound of the 95% CI around the effect size value
#' @param user_es_target_measure_crude the effect size measure of the output (automatically set to the \code{measure} argument when called by the \code{\link{convert_df}} function)
#' @param n_exp number of participants in the exposed group
#' @param n_nexp number of participants in the non-exposed group
#' @param n_sample total number of participants in the sample
#' @param n_cases number of cases/events across exposed/non-exposed groups
#' @param n_controls number of controls/no-event across exposed/non-exposed groups
#' @param baseline_risk proportion of cases in the non-exposed group
#' @param small_margin_prop smallest of the four marginal proportions of the 2x2 table (exposed, non-exposed, cases, non-cases), in (0, 0.5]; derived from the margins when left blank
#' @param or_to_rr formula used to convert an odds ratio value into a risk ratio (see \code{\link{es_from_or_se}}).
#' @param or_to_cor formula used to convert an odds ratio value into a correlation coefficient (see \code{\link{es_from_or_se}}).
#' @param smd_to_cor formula used to convert the standardized mean difference into a
#'   correlation: `"viechtbauer"` (default; biserial correlation) or `"lipsey_cooper"`
#'   (point-biserial correlation). See [es_from_cohen_d()] for the formulas and for the
#'   scale of the returned `z`.
#' @param cor_to_smd formula used to convert a correlation coefficient value into a SMD (see \code{\link{es_from_pearson_r}}).
#' @param rr_to_or formula used to convert a risk ratio value into an odds ratio (see \code{\link{es_from_rr_se}}).
#' @param alpha_to_es transformation applied to Cronbach's alpha (see \code{\link{convert_df}}).
#'   When it is not \code{"raw"}, the analysis scale differs from the coefficient scale,
#'   so a value entered in \code{user_es_crude} for \code{measure = "alpha"} is refused
#'   (set to NA with a warning) rather than written unconverted onto the transformed scale.
#' @param icc_to_es transformation applied to the ICC (see \code{\link{convert_df}}); same rule as
#'   \code{alpha_to_es}, for \code{measure = "icc"}.
#' @param prop_to_es transformation applied to a proportion (see \code{\link{convert_df}}); same
#'   rule as \code{alpha_to_es}, for \code{measure = "prop"}. The default \code{"raw"} is the
#'   proportion itself, so values are refused only under \code{"logit"} or
#'   \code{"freeman_tukey"}.
#' @param omega_to_es transformation applied to McDonald's omega (see \code{\link{convert_df}}); same
#'   rule as \code{alpha_to_es}, for \code{measure = "omega"}.
#' @param smd_var sampling-variance formula used when a mean difference entered with its
#'   standard error or confidence interval is converted into a standardized mean
#'   difference: `"borenstein"` (default) or `"hedges_olkin"` (see [es_from_md_se()]).
#'   A d or g entered by the user keeps its own standard error; for a d or g entered
#'   without one, it is the formula of the standard error computed from the group sizes
#'   (see Details).
#' @param sd_iv standard deviation of the independent variable, for an entered r or z
#'   converted with \code{cor_to_smd = "mathur"} (see \code{\link{es_from_pearson_r}}).
#' @param unit_increase_iv size of the increase in the independent variable that the
#'   Cohen's d describes, for \code{cor_to_smd = "mathur"} (see \code{\link{es_from_pearson_r}}).
#' @param unit_type unit of \code{unit_increase_iv}: \code{"raw_scale"} (default) or
#'   \code{"sd"}, for \code{cor_to_smd = "mathur"} (see \code{\link{es_from_pearson_r}}).
#' @param measure deprecated alias for \code{user_es_target_measure_crude}, kept for backward compatibility with metaConvert <= 1.0.3.
#' @param user_es_measure_crude deprecated alias for \code{user_es_original_measure_crude}, kept for backward compatibility with metaConvert <= 1.0.3.
#'
#' @details
#' This function takes an effect size reported by a study, with its standard error
#' or 95% CI. A d, g, r or z entered with neither a standard error nor a usable confidence
#' interval (none, a standard error of 0, an interval of zero width) is read as the same
#' value entered in its own column, with the same sample sizes: a d or g as
#' \code{cohen_d} or \code{hedges_g}, whose standard error is the one its group sizes imply
#' for two independent groups (see \code{\link{es_from_cohen_d}}), an r or z as
#' \code{pearson_r} or \code{fisher_z} (see \code{\link{es_from_pearson_r}}); the other
#' measures are then converted from it as from that column. A value with an empty type is
#' read as a value of the measure requested. Under the within-group measures (dw, gw and
#' mdw) such a value gives no estimate: a within-group effect has no standard error that
#' the group sizes alone can give, since it depends on the pre-post correlation and on the
#' standard deviation used to standardize. A within-group d or g reported by a study goes
#' in \code{paired_d_exp} or \code{paired_g_exp}, with \code{paired_d_type} (see
#' \code{\link{es_from_paired_d_single_group}}).
#'
#' The type entered in \code{user_es_original_measure_crude} is read without
#' regard to case, spaces or punctuation, and common names are recognised ("odds
#' ratio", "Hedges' g", "risk ratio", "mean difference", "correlation", ...). When it is
#' one of d, g, md, mdw, dw, gw, or, logor, rr, logrr, irr, logirr, hr, loghr, r, z, rd
#' or nnt, the value is converted into other measures; which ones depends on the measure
#' entered (see Note). A partial correlation (rp) and its Fisher's z (zp) are converted
#' into each other only. A value entered as prop, alpha, omega, icc, sem, logvr or logcvr
#' is passed through unchanged only when it is the measure requested. Under any other
#' measure these values are returned as NA with a warning, and so is a value whose type
#' names no measure ("smd" among them, since it does not say whether the value is a d or
#' a g). A value with an empty type is passed through unchanged, as a value of the
#' measure requested, except under or, rr, irr, hr, logvr and logcvr (see Note). The
#' sample sizes and the baseline risk are used for the conversions and for the standard
#' errors described above.
#'
#' For or, rr, irr and hr, the standard error must be on the log scale. If you
#' enter the 95% CI bounds instead, they are log-transformed automatically.
#'
#' A correlation of 1 or -1 is kept without a standard error, so it is not pooled (with
#' a warning), and a value beyond 1 or -1 is returned as NA, as by
#' \code{\link{es_from_pearson_r}}. With
#' \code{cor_to_smd = "mathur"}, an entered r or z needs \code{n_sample},
#' \code{unit_increase_iv} and, unless \code{unit_type = "sd"}, \code{sd_iv}, and gives
#' no Cohen's d when \code{n_sample} is 3 or fewer (with a warning), as the variance of
#' Fisher's z is not defined there.
#'
#' A value outside the range of the measure it is entered as is returned as NA, with a
#' warning: a risk difference or a correlation outside -1 to 1 (a risk difference is a
#' difference of two proportions), an NNT whose absolute value is below 1, a proportion
#' outside 0 to 1, an alpha, omega or ICC above 1, an omega below 0 or an ICC below -1.
#' A value with an empty type is checked against the range of the measure requested.
#'
#' @note
#' The entered measure decides which targets are reachable, and no entered measure
#' reaches all of them. A target this function cannot build is returned as NA, and
#' \code{\link{convert_df}} then reports that row in the "Missing ES in input rows"
#' line of \code{summary()} instead of pooling it (\code{guidance = TRUE} names the
#' columns that would allow it to be estimated). The combinations that return NA are:
#'
#' \itemize{
#'  \item \code{d}, \code{g}, \code{md}, \code{r} and \code{z} reach the SMD and correlation families and
#'    \code{logor} only: \code{logrr}, \code{nnt} and \code{rd} return NA, as do
#'    \code{md} and \code{mdw} from a standardized value (\code{d}, \code{g},
#'    \code{r} or \code{z}). An entered \code{d} gives \code{dw} but not \code{gw}, an
#'    entered \code{g} gives \code{gw} but not \code{dw}, and an entered \code{md}
#'    gives neither.
#'  \item \code{dw} and \code{gw} (within-subject SMD) reach the SMD family only:
#'    \code{dw}/\code{d} and \code{gw}/\code{g}, related by Hedges' correction on the
#'    \emph{paired} degrees of freedom \eqn{J(n - 1)} rather than the pooled
#'    \eqn{J(n_{exp} + n_{nexp} - 2)} an entered \code{d}/\code{g} uses. \code{r},
#'    \code{z}, \code{logor}, \code{logrr}, \code{nnt} and \code{rd} return NA: the
#'    point-biserial and Cox maps both assume two independent groups of size
#'    \code{n_exp} and \code{n_nexp}, so neither is defined for a paired SMD.
#'  \item \code{mdw} (within-subject raw mean difference) reaches \code{mdw} and
#'    \code{md} only. Standardizing it needs the within-subject standardizer, which is
#'    not an input here; enter the value as \code{md} with \code{n_exp} and
#'    \code{n_nexp} if the between-group standardization is what is wanted.
#'  \item \code{rr} and \code{logrr} reach the ratio family (\code{or}, \code{nnt}, \code{rd})
#'    only, never an SMD or a correlation (see \code{\link{es_from_rr_se}}).
#'  \item \code{rd} and \code{nnt} likewise stay inside the binary family (\code{nnt},
#'    \code{rd}, and \code{or}/\code{rr} when \code{baseline_risk} is supplied).
#'  \item \code{irr}, \code{logirr}, \code{hr} and \code{loghr} are carried through unconverted: no other
#'    measure is identified from a rate or a hazard ratio without the underlying
#'    time-to-event data.
#'  \item \code{rp} and \code{zp} reach each other only.
#'  \item A \code{user_es_original_measure_crude} that names no measure returns NA with a
#'    warning. A value typed as prop, alpha, omega, icc, sem, logvr or logcvr returns NA
#'    with a warning unless it is the measure requested. Otherwise such a value, and a
#'    value with an empty type, is passed through unchanged, value and variance. An
#'    empty type is refused under \code{measure = "or"}, \code{"rr"}, \code{"irr"},
#'    \code{"hr"}, \code{"logvr"} or \code{"logcvr"}, whose analysis scale is the log
#'    scale (an untyped value may be the ratio or its log), and every passthrough is
#'    refused for \code{measure = "alpha"}, \code{"omega"}, \code{"icc"} or
#'    \code{"prop"} under a non-identity transform (see \code{alpha_to_es} above).
#' }
#'
#' @md
#'
#' @export es_from_user_crude
#'
#' @return
#' A data frame with one row per input value. Each effect size measure listed below
#' comes as four columns: the estimate, its standard error (`_se`) and the bounds of its
#' 95% confidence interval (`_ci_lo`, `_ci_up`). Ratio measures are on the log scale
#' (for example `logor`, `logrr`). The column `info_used` names the input that was used.
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab Any of the available measures\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab Depends on the entered measure (see details)\cr
#'  \tab \cr
#'  \code{required input data} \tab See 'User's input'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @examples
#' dat = data.frame(user_es_original_measure_crude = "or", user_es_crude = 2.5,
#'                  user_ci_lo_crude = 1.2, user_ci_up_crude = 5.2,
#'                  n_exp = 120, n_nexp = 44)
#' # the message on or_to_cor concerns the correlations computed beside g: without
#' # n_cases or n_controls they fall back on "digby"
#' summary(convert_df(dat, measure = "g"))
es_from_user_crude <- function(user_es_original_measure_crude,
                                user_es_crude, user_se_crude,
                                user_ci_lo_crude, user_ci_up_crude,
                                user_es_target_measure_crude = "g",
                                n_exp, n_nexp, n_sample,
                                n_cases, n_controls, baseline_risk,
                                small_margin_prop,
                                or_to_rr = "metaumbrella_cases",
                                or_to_cor = "bonett",
                                smd_to_cor = "viechtbauer",
                                cor_to_smd = "viechtbauer",
                                rr_to_or = "metaumbrella",
                                alpha_to_es = "bonett",
                                icc_to_es = "bonett",
                                prop_to_es = "raw",
                                omega_to_es = "bonett",
                                smd_var = "borenstein",
                                sd_iv, unit_increase_iv, unit_type,
                                measure, user_es_measure_crude) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)

  # Backward compatibility with the pre-2.0 argument names (metaConvert <= 1.0.3,
  # still used by the published metaumbrella): 'user_es_measure_crude' was the
  # entered (original) measure and 'measure' was the requested (target) measure.
  if (!missing(user_es_measure_crude) && missing(user_es_original_measure_crude))
    user_es_original_measure_crude <- user_es_measure_crude
  # The alias must not silently override an explicitly supplied new-style
  # argument, and its use should be visible to the caller.
  if (!missing(measure) && missing(user_es_target_measure_crude)) {
    warning("The 'measure' argument of es_from_user_crude() is deprecated; use 'user_es_target_measure_crude'.",
            call. = FALSE)
    user_es_target_measure_crude <- measure
  }
  # an unknown option is an error, as on the native routes (audit 2026-11-07, mM-02)
  .o <- .user_check_options(list(or_to_rr = or_to_rr, or_to_cor = or_to_cor,
                                 smd_to_cor = smd_to_cor, cor_to_smd = cor_to_smd,
                                 rr_to_or = rr_to_or, smd_var = smd_var,
                                 alpha_to_es = alpha_to_es, icc_to_es = icc_to_es,
                                 prop_to_es = prop_to_es, omega_to_es = omega_to_es))
  list2env(.o, environment())

  len <- length(user_es_original_measure_crude)

  if (missing(user_es_crude)) user_es_crude <- rep(NA_real_, len)
  if (missing(user_se_crude)) user_se_crude <- rep(NA_real_, len)
  if (missing(user_ci_lo_crude)) user_ci_lo_crude <- rep(NA_real_, len)
  if (missing(user_ci_up_crude)) user_ci_up_crude <- rep(NA_real_, len)
  if (missing(n_exp)) n_exp <- rep(NA_real_, len)
  if (missing(n_nexp)) n_nexp <- rep(NA_real_, len)
  if (missing(n_sample)) n_sample <- rep(NA_real_, len)
  if (missing(n_cases)) n_cases <- rep(NA_real_, len)
  if (missing(n_controls)) n_controls <- rep(NA_real_, len)
  if (missing(baseline_risk)) baseline_risk <- rep(NA_real_, len)
  # Divided by, not merely reported: outside [0, 1) the grant conversions stay finite
  # and positive while returning a negative standard error and a transposed interval.
  # See R/internal_guards.R.
  baseline_risk <- .baseline_risk_or_na(baseline_risk)
  if (missing(small_margin_prop)) small_margin_prop <- rep(NA_real_, len)
  # The inputs of cor_to_smd = "mathur" for an entered r or z (audit 2026-11-02b, C-06).
  if (missing(sd_iv)) sd_iv <- rep(NA_real_, len)
  if (missing(unit_increase_iv)) unit_increase_iv <- rep(NA_real_, len)
  if (missing(unit_type)) unit_type <- rep(NA_character_, len)
  # The numeric companions were subset by row index without recycling, so a length-1
  # n_exp / n_nexp / baseline_risk / user_se applied to row 1 only and rows 2..n lost
  # their conversion with no error (AUDIT-2026-09-07). A scalar type beside a vector
  # of estimates is recycled the same way.
  n_row <- .n_rows(user_es_original_measure_crude, user_es_crude, user_se_crude,
                   user_ci_lo_crude, user_ci_up_crude, n_exp, n_nexp, n_sample,
                   n_cases, n_controls, baseline_risk, small_margin_prop,
                   sd_iv, unit_increase_iv, unit_type)
  .a <- .recycle_rows(list(
    user_es_original_measure_crude = user_es_original_measure_crude,
    user_es_crude = user_es_crude, user_se_crude = user_se_crude,
    user_ci_lo_crude = user_ci_lo_crude, user_ci_up_crude = user_ci_up_crude,
    n_exp = n_exp, n_nexp = n_nexp, n_sample = n_sample, n_cases = n_cases,
    n_controls = n_controls, baseline_risk = baseline_risk,
    small_margin_prop = small_margin_prop, sd_iv = sd_iv,
    unit_increase_iv = unit_increase_iv, unit_type = unit_type), n_row, "es_from_user_crude")
  list2env(.a, environment())
  len <- n_row
  # NA = raw units, as on the native correlation routes; an unreadable value stops
  unit_type <- .unit_type_or_raw(unit_type, len)
  # A standard error of 0 or below, or not finite, is no variance: it is read as missing,
  # so that an interval entered beside it is read instead, as convert_df() does when its
  # input checks set such an SE to missing. Without this an SE of 0 beside a usable
  # interval left the row without a variance, and a d then took the standard error of its
  # group sizes (Q6 of 2026-11-07, audit mB-01: only a row with neither a usable SE nor a
  # usable interval does).
  user_se_crude <- .positive_or_na(user_se_crude)

  # es/se from ci bounds
  es_val <- ifelse(is.na(user_es_crude) &
                    !is.na(user_ci_lo_crude) & !is.na(user_ci_up_crude),
    (user_ci_up_crude + user_ci_lo_crude) / 2,
    user_es_crude
  )

  # .ci_width()/.positive_or_na(): a transposed interval describes the same
  # interval, and a non-positive reported standard error is impossible; either
  # would otherwise be carried into the output as a negative standard error.
  # See R/internal_guards.R.
  se_val <- ifelse(is.na(user_se_crude) &
                    !is.na(user_ci_lo_crude) & !is.na(user_ci_up_crude),
    .ci_width(user_ci_lo_crude, user_ci_up_crude) / (2 * qnorm(.975)),
    .positive_or_na(user_se_crude)
  )

  ci_lo <- ifelse(is.na(user_ci_lo_crude) &
                   !is.na(user_es_crude) & !is.na(user_se_crude),
    user_es_crude - user_se_crude * qnorm(.975),
    user_ci_lo_crude
  )

  ci_up <- ifelse(is.na(user_ci_up_crude) &
                   !is.na(user_es_crude) & !is.na(user_se_crude),
    user_es_crude + user_se_crude * qnorm(.975),
    user_ci_up_crude
  )
  # Bounds supplied by the user are passed straight through, so a transposed
  # pair would leave the output interval transposed as well.
  ci_lo_ord <- .ci_lower(ci_lo, ci_up); ci_up <- .ci_upper(ci_lo, ci_up); ci_lo <- ci_lo_ord

  target <- unique(user_es_target_measure_crude)
  if (length(target) != 1) target <- target[1]

  # Folded and read through the synonym table (see .user_normalise_type()): 'OR ', 'odds
  # ratio' and 'or' are one type. orig_type is relabelled below (or -> logor when the
  # interval is read on the log scale); orig_entered keeps the type as entered.
  typ <- .user_normalise_type(user_es_original_measure_crude)
  orig_type <- typ$type
  orig_entered <- orig_type
  known_types <- .known_es_types()

  # or/rr/irr/hr: the estimate and the standard error both belong on the log
  # scale, but they are recovered from the ci under DIFFERENT conditions, so one
  # gate cannot serve both. The se is derived only when the user left that cell
  # blank -- a reported log-scale se must never be discarded. The estimate must
  # be rebuilt on the log scale whenever it is missing and the ci is present,
  # whatever the se cell holds: the generic block above takes the arithmetic
  # midpoint of the NATURAL bounds, returning (1.5 + 4)/2 = 2.75 where the
  # geometric centre of the reported interval is sqrt(1.5 * 4) = 2.449. That
  # estimate is not the centre of its own ci, yet it sits inside it with an se
  # exactly consistent with the interval's width, so neither the ES-outside-CI
  # nor the CI-width-vs-SE check can see it.
  ratio_ci_ok <- orig_type %in% c("or", "rr", "irr", "hr") &
                  !is.na(user_ci_lo_crude) & !is.na(user_ci_up_crude) &
                  user_ci_lo_crude > 0 & user_ci_up_crude > 0
  ratio_from_ci <- which(ratio_ci_ok &
                          (is.na(user_se_crude) | is.na(user_es_crude)))
  if (length(ratio_from_ci) > 0) {
    log_lo_raw <- log(user_ci_lo_crude[ratio_from_ci])
    log_up_raw <- log(user_ci_up_crude[ratio_from_ci])
    log_lo <- .ci_lower(log_lo_raw, log_up_raw)
    log_up <- .ci_upper(log_lo_raw, log_up_raw)
    se_val[ratio_from_ci] <- ifelse(
      is.na(user_se_crude[ratio_from_ci]),
      .ci_width(log_lo, log_up) / (2 * qnorm(.975)),
      se_val[ratio_from_ci]
    )
    es_val[ratio_from_ci] <- ifelse(
      is.na(user_es_crude[ratio_from_ci]),
      (log_lo + log_up) / 2,
      log(user_es_crude[ratio_from_ci])
    )
    ci_lo[ratio_from_ci] <- log_lo
    ci_up[ratio_from_ci] <- log_up
    ot <- orig_type[ratio_from_ci]
    orig_type[ratio_from_ci] <- ifelse(ot == "or",  "logor",
                                ifelse(ot == "rr",  "logrr",
                                ifelse(ot == "irr", "logirr",
                                ifelse(ot == "hr",  "loghr", ot))))
  }
  # A lower bound printed as 0 (0.00 in a table) is a small positive bound rounded to
  # zero: with the estimate, the upper half of the interval gives the log-scale SE, as
  # in es_from_or_ci(). The interval is then the Wald one rebuilt from that SE (the
  # reported lower bound has no log). Refused before, like any non-positive bound
  # (audit 2026-10-07).
  ratio_lo_zero <- which(orig_type %in% c("or", "rr", "irr", "hr") &
                           is.na(user_se_crude) & !is.na(user_es_crude) & user_es_crude > 0 &
                           !is.na(user_ci_lo_crude) & user_ci_lo_crude == 0 &
                           !is.na(user_ci_up_crude) & user_ci_up_crude > user_es_crude)
  if (length(ratio_lo_zero) > 0) {
    log_es <- log(user_es_crude[ratio_lo_zero])
    half <- log(user_ci_up_crude[ratio_lo_zero]) - log_es
    es_val[ratio_lo_zero] <- log_es
    se_val[ratio_lo_zero] <- half / qnorm(.975)
    ci_lo[ratio_lo_zero] <- log_es - half
    ci_up[ratio_lo_zero] <- log_es + half
    ot <- orig_type[ratio_lo_zero]
    orig_type[ratio_lo_zero] <- ifelse(ot == "or",  "logor",
                                ifelse(ot == "rr",  "logrr",
                                ifelse(ot == "irr", "logirr", "loghr")))
  }

  # An NNT interval is the inverse of a risk-difference interval (Altman 1998), so it
  # is asymmetric on the NNT scale and the generic (up - lo)/(2 z) half-width and
  # (up + lo)/2 midpoint above are wrong for it: NNT = 10 [6, 30] came back with
  # nnt_se = 6.12 where the RD scale gives 3.40, and a CI-only entry returned 18
  # instead of 10 -- while the package's own es_from_rd_se(0.1, 0.034) builds exactly
  # [6, 30] (AUDIT-2026-09-07). Read the interval on the RD scale, as the or/rr/irr/hr
  # block reads its own on the log scale; the reported bounds stay as entered. Bounds of
  # opposite signs are Altman's disjoint interval (NNTB 3.55 to infinity to NNTH 31.45,
  # entered as 3.55 and -31.45), whose reciprocals are still the RD bounds: they were
  # read on the NNT scale, which describes nothing (rd_se 0.14 for 0.08; audit
  # 2026-10-07). Only a bound of exactly 0 has no reciprocal.
  nnt_ci <- which(orig_type == "nnt" & !is.na(user_ci_lo_crude) & !is.na(user_ci_up_crude) &
                    user_ci_lo_crude != 0 & user_ci_up_crude != 0)
  if (length(nnt_ci) > 0) {
    rd_a <- 1 / user_ci_lo_crude[nnt_ci]
    rd_b <- 1 / user_ci_up_crude[nnt_ci]
    rd_lo <- pmin(rd_a, rd_b)
    rd_up <- pmax(rd_a, rd_b)
    rd_se <- (rd_up - rd_lo) / (2 * qnorm(.975))
    nnt_pt <- ifelse(is.na(user_es_crude[nnt_ci]), 2 / (rd_lo + rd_up), user_es_crude[nnt_ci])
    es_val[nnt_ci] <- nnt_pt
    se_val[nnt_ci] <- ifelse(is.na(user_se_crude[nnt_ci]), rd_se * nnt_pt^2, se_val[nnt_ci])
  }

  # natural irr/hr -> log scale
  # A ratio CI with a non-positive bound cannot yield a log-scale standard error:
  # log(0) is -Inf, so the quantity does not exist. The block above therefore skips
  # such a row -- but the generic CI fallback near the top has already put the
  # NATURAL-scale half-width, (up - lo)/(2*1.96), into se_val, and nothing downstream
  # distinguishes it from a log-scale one. The row then reaches es_from_or_se(
  # logor_se = ) / es_from_rr_se(logrr_se = ) with an estimate on the log scale and a
  # standard error on the natural one, its reported interval silently replaced by a
  # much wider rebuilt one, and no flag fires: the value sits inside its own interval
  # (V2/V3), the ratio-scale asymmetry check drops rows it cannot log (V4), and B2b
  # tests exp(logor_ci_lo), which is positive. Measured: or = 2 with CI [0, 4.5] was
  # exported as se = 1.14798 = (4.5 - 0)/(2*1.96) and CI [0.211, 18.98].
  #
  # The same numbers entered through the or_ci_lo / or_ci_up columns return se = Inf
  # and two [INVALID] flags, so the only defensible answer here is to refuse the SE as
  # well: NA leaves the row visible and unpooled, which is the package's convention for
  # an estimate whose precision could not be recovered.
  # r: the reported interval is read on the Fisher-z scale, not the r scale. See
  # .user_cor_from_ci().
  cor_fix <- .user_cor_from_ci(orig_type, user_es_crude, user_se_crude,
                               user_ci_lo_crude, user_ci_up_crude, es_val, se_val)
  es_val <- cor_fix$es; se_val <- cor_fix$se

  # NATURAL-scale types only. A row entered as or/rr/irr/hr with a usable positive CI
  # has already been relabelled logor/... by the ratio_from_ci block above, so what
  # is still labelled or/rr/irr/hr here carries a natural-scale interval that log()
  # cannot read -- the case this guard exists for. The log-scale types must NOT be
  # listed: their bounds are already logs, a negative or zero bound is the ordinary
  # non-significant interval, and listing them dropped the SE of every logOR / logRR /
  # logIRR / logHR whose CI crossed 0 and no SE was reported (AUDIT-2026-09-07).
  ratio_ci_bad <- orig_type %in% c("or", "rr", "irr", "hr") &
                   is.na(user_se_crude) &
                   !is.na(user_ci_lo_crude) & !is.na(user_ci_up_crude) &
                   !(user_ci_lo_crude > 0 & user_ci_up_crude > 0)
  if (any(ratio_ci_bad)) se_val[ratio_ci_bad] <- NA_real_
  # A zero-width interval (lo == up) gave se = 0, an infinite weight that summary()
  # selected; no variance can be read from it (audit 2026-10-07)
  se_val[!is.na(se_val) & se_val <= 0] <- NA_real_
  # A value with an empty label is a value of the measure requested (the passthrough). Under
  # d, g, r or z, one without a usable standard error or interval is read as that measure
  # typed, so that it takes the standard error a typed value takes (Q6 of 2026-11-07, the
  # main session's ruling Q-F2-4, mD-01's principle); with a standard error it is still
  # passed through unchanged.
  blank_no_se <- typ$blank %in% TRUE & !is.na(es_val) & is.na(se_val) &
    target %in% c("d", "g", "r", "z")
  orig_type[blank_no_se] <- target

  irr_with_se <- which(orig_type == "irr" & !is.na(se_val))
  if (length(irr_with_se) > 0) {
    es_val[irr_with_se] <- log(es_val[irr_with_se])
    orig_type[irr_with_se] <- "logirr"
  }

  hr_with_se <- which(orig_type == "hr" & !is.na(se_val))
  if (length(hr_with_se) > 0) {
    es_val[hr_with_se] <- log(es_val[hr_with_se])
    orig_type[hr_with_se] <- "loghr"
  }

  # Restricted to ratios above 1, the only region where "se > ratio"
  # discriminates. The predicate compares a LOG-scale se against a NATURAL-scale
  # ratio; under the mis-entry it is testing (an se left on the natural scale)
  # the implied log se is s/OR, so below 1 a firing is evidence AGAINST the error
  # rather than for it. Measured over 300k simulated trials carrying entirely
  # correct log-scale ses, the unrestricted predicate warned 55.2% of protective
  # rows (97.9% below OR = 0.2) against 0.00% of rows above 1, while catching the
  # mis-entry it targets only 21.0% of the time below 1 -- a likelihood ratio of
  # 0.38 for a firing there. The restriction removes the false alarms and leaves
  # the half of the check that works untouched.
  # On the type as entered: irr / hr carrying an SE are relabelled logirr / loghr above,
  # and the check was limited to or / rr, so a hazard ratio, the measure that has no
  # other route, was never warned (audit 2026-11-02b, C-08).
  ratio_se_check <- which(orig_entered %in% c("or", "rr", "irr", "hr") &
                           !is.na(user_se_crude) & !is.na(user_es_crude) &
                           user_es_crude > 1 & user_se_crude > user_es_crude)
  if (length(ratio_se_check) > 0) {
    warning(paste0(
      "For rows with user_es_original_measure_crude = 'or'/'rr'/'irr'/'hr', ",
      "user_se_crude must be on the log scale (SE of logOR/logRR/logIRR/logHR), ",
      "not the natural scale. Detected SE > ES in ",
      length(ratio_se_check), " row(s), which suggests the SE may be ",
      "on the natural scale. If so, provide CI bounds instead and the ",
      "log-scale SE will be derived automatically."
    ))
  }

  # rp and zp convert into each other only (see the "rp" branch of
  # .dispatch_user_conversion()); under any other measure they are refused below with
  # the other measures of .user_other_measures().
  rpzp_ok <- !is.na(orig_type) & orig_type %in% c("rp", "zp") & target %in% c("rp", "zp")
  has_known_type <- (!is.na(orig_type) & orig_type %in% known_types) | rpzp_ok

  res <- data.frame(info_used = rep("user_input_crude", len))

  res[[target]] <- rep(NA_real_, len)
  res[[paste0(target, "_se")]] <- rep(NA_real_, len)
  res[[paste0(target, "_ci_lo")]] <- rep(NA_real_, len)
  res[[paste0(target, "_ci_up")]] <- rep(NA_real_, len)

  passthrough_idx <- which(!has_known_type & !is.na(es_val))
  # A label that names no measure is refused (Q2 = A); the "Unknown ... No conversion
  # applied" warning that used to precede a passthrough is gone with it (MAIN-03: it was
  # also raised for 'alpha' under measure = "alpha", a value correctly passed through).
  passthrough_idx <- .user_refuse_unknown_label(passthrough_idx, typ, "crude")
  passthrough_idx <- .user_refuse_other_measure(passthrough_idx, orig_type, target, "crude",
                                                raw = typ$raw)
  # convert_df() normalises measure = "or"/"rr"/"irr"/"hr" to the LOG-scale target,
  # so a value with a blank type would be copied unconverted into a log column: 2.5
  # untyped under measure = "or" reached summary() as OR = 12.18 with a natural-scale
  # CI-derived SE (AUDIT-2026-09-07). No scale makes an untyped value right there, so
  # refuse the passthrough, as .user_passthrough_blocked() does for alpha/icc/prop.
  if (length(passthrough_idx) > 0 && target %in% c("logor", "logrr", "logirr", "loghr")) {
    warning(paste0(
      length(passthrough_idx), " user_es_crude row(s) carry a blank ",
      "user_es_original_measure_crude under a ratio measure and were not passed through: ",
      "the requested column is on the log scale, and a value of unknown scale cannot ",
      "be right there (2.5 read as log(OR) is an OR of 12.2). Type the value as '",
      sub("^log", "", target), "' (natural scale) or '", target, "' (log scale)."),
      call. = FALSE)
    passthrough_idx <- integer(0)
  }
  # A blank type under logvr / logcvr (decided by the maintainer, 2026-11-05, S3): the
  # column holds the log of a ratio of SDs or of coefficients of variation, and an untyped
  # value may be the ratio itself, its log or the other ratio. Refused as under the ratio
  # measures above, rather than read as the requested log ratio. A value typed 'logvr'
  # under logvr also reaches this point (logvr is not a type the route converts), so only
  # the blank rows are refused.
  blank_vr <- passthrough_idx[typ$blank[passthrough_idx] %in% TRUE]
  if (length(blank_vr) > 0 && target %in% c("logvr", "logcvr")) {
    warning(paste0(
      length(blank_vr), " user_es_crude row(s) carry a blank ",
      "user_es_original_measure_crude under measure = '", target, "' and were not passed ",
      "through: the requested column is the log of a ratio of ",
      if (target == "logvr") "standard deviations" else "coefficients of variation",
      ", and a value of unknown scale cannot be read as one. Type the value as '", target,
      "' (log scale)."),
      call. = FALSE)
    passthrough_idx <- setdiff(passthrough_idx, blank_vr)
  }
  # See .user_passthrough_blocked(): for alpha/icc/prop under a non-identity
  # transform there is no scale on which an unconverted value could be right.
  if (length(passthrough_idx) > 0 &&
      .user_passthrough_blocked(target, alpha_to_es, icc_to_es, prop_to_es, omega_to_es)) {
    scale_arg <- switch(target, "alpha" = "alpha_to_es", "icc" = "icc_to_es", "omega" = "omega_to_es", "prop_to_es")
    scale_val <- switch(target, "alpha" = alpha_to_es, "icc" = icc_to_es, "omega" = omega_to_es, prop_to_es)
    warning(.user_passthrough_block_msg(target, scale_arg, scale_val,
                                        length(passthrough_idx), "crude"))
    passthrough_idx <- integer(0)
  }
  # the range of the measure each value is read as, an empty label included (audit
  # 2026-11-07, mD-01 / mD-02): see .user_domain_rows()
  dom <- .user_domain_rows(orig_type, target, es_val, has_known_type, passthrough_idx,
                           "crude")
  passthrough_idx <- setdiff(passthrough_idx, dom$out)
  if (length(passthrough_idx) > 0) {
    res[[target]][passthrough_idx] <- es_val[passthrough_idx]
    res[[paste0(target, "_se")]][passthrough_idx] <- se_val[passthrough_idx]
    res[[paste0(target, "_ci_lo")]][passthrough_idx] <- ci_lo[passthrough_idx]
    res[[paste0(target, "_ci_up")]][passthrough_idx] <- ci_up[passthrough_idx]
    # a zero-width interval was not read (it gives no variance) and is not handed back: the
    # interval is rebuilt from the standard error, as when none is entered (NA without one)
    zw_pt <- passthrough_idx[!is.na(ci_lo[passthrough_idx]) & !is.na(ci_up[passthrough_idx]) &
                               ci_lo[passthrough_idx] == ci_up[passthrough_idx]]
    res[[paste0(target, "_ci_lo")]][zw_pt] <- es_val[zw_pt] - qnorm(.975) * se_val[zw_pt]
    res[[paste0(target, "_ci_up")]][zw_pt] <- es_val[zw_pt] + qnorm(.975) * se_val[zw_pt]
    edge_pt <- intersect(passthrough_idx, dom$edge)
    for (v in paste0(target, c("_se", "_ci_lo", "_ci_up"))) res[[v]][edge_pt] <- NA_real_
  }

  for (es_type in unique(orig_type[has_known_type])) {
    idx <- which(has_known_type & orig_type == es_type)
    if (length(idx) == 0) next

    converted <- .dispatch_user_conversion(
      original_type = es_type,
      es_val = es_val[idx], se_val = se_val[idx],
      n_exp = n_exp[idx], n_nexp = n_nexp[idx],
      n_sample = n_sample[idx],
      n_cases = n_cases[idx], n_controls = n_controls[idx],
      baseline_risk = baseline_risk[idx],
      small_margin_prop = small_margin_prop[idx],
      # Subset by row, exactly like the numeric arguments above: these five may be
      # a per-row column merged by convert_df() as well as a dataset-level scalar.
      # See .user_method_by_row().
      or_to_rr = .user_method_by_row(or_to_rr, idx, len),
      or_to_cor = .user_method_by_row(or_to_cor, idx, len),
      smd_to_cor = .user_method_by_row(smd_to_cor, idx, len),
      cor_to_smd = .user_method_by_row(cor_to_smd, idx, len),
      rr_to_or = .user_method_by_row(rr_to_or, idx, len),
      smd_var = .user_method_by_row(smd_var, idx, len),
      sd_iv = sd_iv[idx], unit_increase_iv = unit_increase_iv[idx],
      unit_type = unit_type[idx]
    )

    if (!is.null(converted)) {
      for (col in names(converted)) {
        if (col == "info_used") next
        if (!col %in% names(res)) res[[col]] <- rep(NA_real_, len)
        res[[col]][idx] <- converted[[col]]
      }
    }
  }

  # restore user ci on the entered measure
  pres <- .user_preserved_ci(user_es_original_measure_crude,
                              user_ci_lo_crude, user_ci_up_crude,
                              es_val, se_val)
  for (es_type in unique(orig_type[has_known_type])) {
    prefixes <- .user_slot_prefixes(es_type)
    if (is.null(prefixes)) next
    idx <- which(has_known_type & orig_type == es_type &
                 !is.na(pres$lo) & !is.na(pres$up))
    if (es_type == "nnt") idx <- idx[pres$user_gave_ci[idx]]
    if (length(idx) == 0) next
    for (prefix in prefixes) {
      lo_col <- paste0(prefix, "_ci_lo")
      up_col <- paste0(prefix, "_ci_up")
      if (!lo_col %in% names(res) || !up_col %in% names(res)) next
      # a correlation the guard refused (|r| >= 1) gets no interval back (C-05), nor does
      # an NNT the guard refused (|NNT| < 1, audit 2026-11-06 nB-01), nor any value its
      # branch refused: a risk difference outside [-1, 1] kept the interval entered
      # beside rd = NA (audit 2026-11-07, mB-03)
      idx_p <- if (prefix %in% c("r", "z", "rp", "zp")) {
        idx[!is.na(res[[paste0(prefix, "_se")]][idx])]
      } else if (prefix %in% names(res)) {
        idx[!is.na(res[[prefix]][idx])]
      } else idx
      res[[lo_col]][idx_p] <- pres$lo[idx_p]
      res[[up_col]][idx_p] <- pres$up[idx_p]
    }
  }

  # a d, g, r or z without a usable standard error (Q6 of 2026-11-07, audit mB-01)
  res <- .user_no_se(res, orig_type, es_val, se_val, target, has_known_type,
                     n_exp, n_nexp, n_sample, "crude",
                     smd_to_cor = smd_to_cor, smd_var = smd_var, cor_to_smd = cor_to_smd,
                     sd_iv = sd_iv, unit_increase_iv = unit_increase_iv, unit_type = unit_type)

  # The canonical type the label was read as (.user_normalise_type()), not the label as
  # typed: 'OR', 'odds ratio' and 'log OR' were copied into summary()'s measure column,
  # and 'log OR' was not renamed to 'or' beside a natural-scale OR (audit 2026-11-06,
  # nB-08). NA for an empty or unread label; .generate_df() decides what such a row is.
  attr(res, "measure") <- typ$type
  return(res)
}


#' Enter a reported adjusted effect size, with optional conversion
#'
#' @param user_es_original_measure_adj the type of effect size entered (see details).
#' @param user_es_adj adjusted effect size value. A risk difference is entered as the
#'   control risk minus the exposed risk, as for \code{user_es_crude}.
#' @param user_se_adj adjusted standard error of the effect size (on the log scale for the or/rr/irr/hr measures)
#' @param user_ci_lo_adj adjusted lower bound of the 95% CI around the effect size value
#' @param user_ci_up_adj adjusted upper bound of the 95% CI around the effect size value
#' @param user_es_target_measure_adj the effect size measure of the output (automatically set to the \code{measure} argument when called by the \code{\link{convert_df}} function)
#' @param n_exp number of participants in the exposed group
#' @param n_nexp number of participants in the non-exposed group
#' @param n_sample total number of participants in the sample
#' @param n_cases number of cases/events across exposed/non-exposed groups
#' @param n_controls number of controls/no-event across exposed/non-exposed groups
#' @param baseline_risk proportion of cases in the non-exposed group
#' @param small_margin_prop smallest of the four marginal proportions of the 2x2 table (exposed, non-exposed, cases, non-cases), in (0, 0.5]; derived from the margins when left blank
#' @param or_to_rr formula used to convert an odds ratio value into a risk ratio (see \code{\link{es_from_or_se}}).
#' @param or_to_cor formula used to convert an odds ratio value into a correlation coefficient (see \code{\link{es_from_or_se}}).
#' @param smd_to_cor formula used to convert the standardized mean difference into a
#'   correlation: `"viechtbauer"` (default; biserial correlation) or `"lipsey_cooper"`
#'   (point-biserial correlation). See [es_from_cohen_d()] for the formulas and for the
#'   scale of the returned `z`.
#' @param cor_to_smd formula used to convert a correlation coefficient value into a SMD (see \code{\link{es_from_pearson_r}}).
#' @param rr_to_or formula used to convert a risk ratio value into an odds ratio (see \code{\link{es_from_rr_se}}).
#' @param alpha_to_es transformation applied to Cronbach's alpha (see \code{\link{convert_df}}).
#'   When it is not \code{"raw"}, the analysis scale differs from the coefficient scale,
#'   so a value entered in \code{user_es_adj} for \code{measure = "alpha"} is refused
#'   (set to NA with a warning) rather than written unconverted onto the transformed scale.
#' @param icc_to_es transformation applied to the ICC (see \code{\link{convert_df}}); same rule as
#'   \code{alpha_to_es}, for \code{measure = "icc"}.
#' @param prop_to_es transformation applied to a proportion (see \code{\link{convert_df}}); same
#'   rule as \code{alpha_to_es}, for \code{measure = "prop"}. The default \code{"raw"} is the
#'   proportion itself, so values are refused only under \code{"logit"} or
#'   \code{"freeman_tukey"}.
#' @param omega_to_es transformation applied to McDonald's omega (see \code{\link{convert_df}}); same
#'   rule as \code{alpha_to_es}, for \code{measure = "omega"}.
#' @param smd_var sampling-variance formula used when a mean difference entered with its
#'   standard error or confidence interval is converted into a standardized mean
#'   difference: `"borenstein"` (default) or `"hedges_olkin"` (see [es_from_md_se()]).
#'   A d or g entered by the user keeps its own standard error; for a d or g entered
#'   without one, it is the formula of the standard error computed from the group sizes
#'   (see Details).
#' @param sd_iv standard deviation of the independent variable, for an entered r or z
#'   converted with \code{cor_to_smd = "mathur"} (see \code{\link{es_from_pearson_r}}).
#' @param unit_increase_iv size of the increase in the independent variable that the
#'   Cohen's d describes, for \code{cor_to_smd = "mathur"} (see \code{\link{es_from_pearson_r}}).
#' @param unit_type unit of \code{unit_increase_iv}: \code{"raw_scale"} (default) or
#'   \code{"sd"}, for \code{cor_to_smd = "mathur"} (see \code{\link{es_from_pearson_r}}).
#' @param cov_outcome_r correlation between the covariates and the outcome, used only for
#'   the standard error of a d or g entered without one (as in
#'   \code{\link{es_from_cohen_d_adj}}).
#' @param n_cov_ancova number of covariates of the adjusted model, used only with
#'   \code{cov_outcome_r} (0 when left blank).
#' @param measure deprecated alias for \code{user_es_target_measure_adj}, kept for backward compatibility with metaConvert <= 1.0.3.
#' @param user_es_measure_adj deprecated alias for \code{user_es_original_measure_adj}, kept for backward compatibility with metaConvert <= 1.0.3.
#'
#' @details
#' This function takes an adjusted effect size reported by a study, with its
#' standard error or 95% CI. A d, g, r or z entered with neither a standard error nor a
#' usable confidence interval (none, a standard error of 0, an interval of zero width) is
#' read as the same value entered in its own column, with the same inputs: a d or g as
#' \code{cohen_d_adj} (see \code{\link{es_from_cohen_d_adj}}), whose standard error needs
#' \code{cov_outcome_r} (without it the value gives no estimate, with a warning), an r or
#' z as \code{pearson_r} or \code{fisher_z} (see \code{\link{es_from_pearson_r}}); the
#' other measures are then converted from it as from that column. A value with an empty
#' type is read as a value of the measure requested. Under the within-group measures (dw,
#' gw and mdw) such a value gives no estimate: a within-group effect has no standard error
#' that the group sizes alone can give, since it depends on the pre-post correlation and
#' on the standard deviation used to standardize. A within-group d or g reported by a
#' study goes in \code{paired_d_exp} or \code{paired_g_exp}, with \code{paired_d_type}
#' (see \code{\link{es_from_paired_d_single_group}}).
#'
#' The type entered in \code{user_es_original_measure_adj} is
#' read without regard to case, spaces or punctuation, and common names are recognised
#' ("odds ratio", "Hedges' g", "risk ratio", "mean difference", "correlation", ...).
#' When it is one of d, g, md, mdw, dw, gw, or, logor, rr, logrr, irr, logirr, hr,
#' loghr, r, z, rd or nnt, the value is converted into other measures; which ones depends
#' on the measure entered (see Note). A partial correlation (rp) and its Fisher's z (zp)
#' are converted into each other only. A value entered as prop, alpha, omega, icc, sem,
#' logvr or logcvr is passed through unchanged only when it is the measure requested.
#' Under any other measure these values are returned as NA with a warning, and so is a
#' value whose type names no measure ("smd" among them, since it does not say whether
#' the value is a d or a g). A value with an empty type is passed through unchanged, as
#' a value of the measure requested, except under or, rr, irr, hr, logvr and logcvr (see
#' Note). The sample sizes and the baseline risk are used for the conversions and for the
#' standard errors described above.
#'
#' For or, rr, irr and hr, the standard error must be on the log scale. If you
#' enter the 95% CI bounds instead, they are log-transformed automatically.
#'
#' A correlation of 1 or -1 is kept without a standard error, so it is not pooled (with
#' a warning), and a value beyond 1 or -1 is returned as NA, as by
#' \code{\link{es_from_pearson_r}}. With
#' \code{cor_to_smd = "mathur"}, an entered r or z needs \code{n_sample},
#' \code{unit_increase_iv} and, unless \code{unit_type = "sd"}, \code{sd_iv}, and gives
#' no Cohen's d when \code{n_sample} is 3 or fewer (with a warning), as the variance of
#' Fisher's z is not defined there.
#'
#' A value outside the range of the measure it is entered as is returned as NA, with a
#' warning: a risk difference or a correlation outside -1 to 1 (a risk difference is a
#' difference of two proportions), an NNT whose absolute value is below 1, a proportion
#' outside 0 to 1, an alpha, omega or ICC above 1, an omega below 0 or an ICC below -1.
#' A value with an empty type is checked against the range of the measure requested.
#'
#' @note
#' The entered measure decides which targets are reachable, and no entered measure
#' reaches all of them. A target this function cannot build is returned as NA, and
#' \code{\link{convert_df}} then reports that row in the "Missing ES in input rows"
#' line of \code{summary()} instead of pooling it (\code{guidance = TRUE} names the
#' columns that would allow it to be estimated). The combinations that return NA are:
#'
#' \itemize{
#'  \item \code{d}, \code{g}, \code{md}, \code{r} and \code{z} reach the SMD and correlation families and
#'    \code{logor} only: \code{logrr}, \code{nnt} and \code{rd} return NA, as do
#'    \code{md} and \code{mdw} from a standardized value (\code{d}, \code{g},
#'    \code{r} or \code{z}). An entered \code{d} gives \code{dw} but not \code{gw}, an
#'    entered \code{g} gives \code{gw} but not \code{dw}, and an entered \code{md}
#'    gives neither.
#'  \item \code{dw} and \code{gw} (within-subject SMD) reach the SMD family only:
#'    \code{dw}/\code{d} and \code{gw}/\code{g}, related by Hedges' correction on the
#'    \emph{paired} degrees of freedom \eqn{J(n - 1)} rather than the pooled
#'    \eqn{J(n_{exp} + n_{nexp} - 2)} an entered \code{d}/\code{g} uses. \code{r},
#'    \code{z}, \code{logor}, \code{logrr}, \code{nnt} and \code{rd} return NA: the
#'    point-biserial and Cox maps both assume two independent groups of size
#'    \code{n_exp} and \code{n_nexp}, so neither is defined for a paired SMD.
#'  \item \code{mdw} (within-subject raw mean difference) reaches \code{mdw} and
#'    \code{md} only. Standardizing it needs the within-subject standardizer, which is
#'    not an input here; enter the value as \code{md} with \code{n_exp} and
#'    \code{n_nexp} if the between-group standardization is what is wanted.
#'  \item \code{rr} and \code{logrr} reach the ratio family (\code{or}, \code{nnt}, \code{rd})
#'    only, never an SMD or a correlation (see \code{\link{es_from_rr_se}}).
#'  \item \code{rd} and \code{nnt} likewise stay inside the binary family (\code{nnt},
#'    \code{rd}, and \code{or}/\code{rr} when \code{baseline_risk} is supplied).
#'  \item \code{irr}, \code{logirr}, \code{hr} and \code{loghr} are carried through unconverted: no other
#'    measure is identified from a rate or a hazard ratio without the underlying
#'    time-to-event data.
#'  \item \code{rp} and \code{zp} reach each other only.
#'  \item A \code{user_es_original_measure_adj} that names no measure returns NA with a
#'    warning. A value typed as prop, alpha, omega, icc, sem, logvr or logcvr returns NA
#'    with a warning unless it is the measure requested. Otherwise such a value, and a
#'    value with an empty type, is passed through unchanged, value and variance. An
#'    empty type is refused under \code{measure = "or"}, \code{"rr"}, \code{"irr"},
#'    \code{"hr"}, \code{"logvr"} or \code{"logcvr"}, whose analysis scale is the log
#'    scale (an untyped value may be the ratio or its log), and every passthrough is
#'    refused for \code{measure = "alpha"}, \code{"omega"}, \code{"icc"} or
#'    \code{"prop"} under a non-identity transform (see \code{alpha_to_es} above).
#' }
#'
#' @md
#'
#' @export es_from_user_adj
#'
#' @return
#' A data frame with one row per input value. Each effect size measure listed below
#' comes as four columns: the estimate, its standard error (`_se`) and the bounds of its
#' 95% confidence interval (`_ci_lo`, `_ci_up`). Ratio measures are on the log scale
#' (for example `logor`, `logrr`). The column `info_used` names the input that was used.
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab Any of the available measures\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab Depends on the entered measure (see details)\cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Adjusted: User's input'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @examples
#' dat = data.frame(user_es_original_measure_adj = "or", user_es_adj = 2.5,
#'                  user_ci_lo_adj = 1.2, user_ci_up_adj = 5.2,
#'                  n_exp = 120, n_nexp = 44)
#' # the message on or_to_cor concerns the correlations computed beside g: without
#' # n_cases or n_controls they fall back on "digby"
#' summary(convert_df(dat, measure = "g"))
es_from_user_adj <- function(user_es_original_measure_adj,
                              user_es_adj, user_se_adj,
                              user_ci_lo_adj, user_ci_up_adj,
                              user_es_target_measure_adj = "g",
                              n_exp, n_nexp, n_sample,
                              n_cases, n_controls, baseline_risk,
                              small_margin_prop,
                              or_to_rr = "metaumbrella_cases",
                              or_to_cor = "bonett",
                              smd_to_cor = "viechtbauer",
                              cor_to_smd = "viechtbauer",
                              rr_to_or = "metaumbrella",
                              alpha_to_es = "bonett",
                              icc_to_es = "bonett",
                              prop_to_es = "raw",
                              omega_to_es = "bonett",
                              smd_var = "borenstein",
                              sd_iv, unit_increase_iv, unit_type,
                              cov_outcome_r, n_cov_ancova,
                              measure, user_es_measure_adj) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)

  # Backward compatibility with the pre-2.0 argument names (metaConvert <= 1.0.3):
  # 'user_es_measure_adj' was the entered (original) measure and 'measure' was the
  # requested (target) measure.
  if (!missing(user_es_measure_adj) && missing(user_es_original_measure_adj))
    user_es_original_measure_adj <- user_es_measure_adj
  # The alias must not silently override an explicitly supplied new-style
  # argument, and its use should be visible to the caller.
  if (!missing(measure) && missing(user_es_target_measure_adj)) {
    warning("The 'measure' argument of es_from_user_adj() is deprecated; use 'user_es_target_measure_adj'.",
            call. = FALSE)
    user_es_target_measure_adj <- measure
  }
  # an unknown option is an error, as on the native routes (audit 2026-11-07, mM-02)
  .o <- .user_check_options(list(or_to_rr = or_to_rr, or_to_cor = or_to_cor,
                                 smd_to_cor = smd_to_cor, cor_to_smd = cor_to_smd,
                                 rr_to_or = rr_to_or, smd_var = smd_var,
                                 alpha_to_es = alpha_to_es, icc_to_es = icc_to_es,
                                 prop_to_es = prop_to_es, omega_to_es = omega_to_es))
  list2env(.o, environment())

  len <- length(user_es_original_measure_adj)

  if (missing(user_es_adj)) user_es_adj <- rep(NA_real_, len)
  if (missing(user_se_adj)) user_se_adj <- rep(NA_real_, len)
  if (missing(user_ci_lo_adj)) user_ci_lo_adj <- rep(NA_real_, len)
  if (missing(user_ci_up_adj)) user_ci_up_adj <- rep(NA_real_, len)
  if (missing(n_exp)) n_exp <- rep(NA_real_, len)
  if (missing(n_nexp)) n_nexp <- rep(NA_real_, len)
  if (missing(n_sample)) n_sample <- rep(NA_real_, len)
  if (missing(n_cases)) n_cases <- rep(NA_real_, len)
  if (missing(n_controls)) n_controls <- rep(NA_real_, len)
  if (missing(baseline_risk)) baseline_risk <- rep(NA_real_, len)
  # Divided by, not merely reported: outside [0, 1) the grant conversions stay finite
  # and positive while returning a negative standard error and a transposed interval.
  # See R/internal_guards.R.
  baseline_risk <- .baseline_risk_or_na(baseline_risk)
  if (missing(small_margin_prop)) small_margin_prop <- rep(NA_real_, len)
  # The inputs of cor_to_smd = "mathur" for an entered r or z (audit 2026-11-02b, C-06).
  if (missing(sd_iv)) sd_iv <- rep(NA_real_, len)
  if (missing(unit_increase_iv)) unit_increase_iv <- rep(NA_real_, len)
  if (missing(unit_type)) unit_type <- rep(NA_character_, len)
  # The ANCOVA inputs of an adjusted d or g entered without a standard error, read as the
  # cohen_d_adj column (Q6 of 2026-11-07, see .user_no_se())
  if (missing(cov_outcome_r)) cov_outcome_r <- rep(NA_real_, len)
  if (missing(n_cov_ancova)) n_cov_ancova <- rep(NA_real_, len)
  # The numeric companions were subset by row index without recycling, so a length-1
  # n_exp / n_nexp / baseline_risk / user_se applied to row 1 only and rows 2..n lost
  # their conversion with no error (AUDIT-2026-09-07). A scalar type beside a vector
  # of estimates is recycled the same way.
  n_row <- .n_rows(user_es_original_measure_adj, user_es_adj, user_se_adj,
                   user_ci_lo_adj, user_ci_up_adj, n_exp, n_nexp, n_sample,
                   n_cases, n_controls, baseline_risk, small_margin_prop,
                   sd_iv, unit_increase_iv, unit_type, cov_outcome_r, n_cov_ancova)
  .a <- .recycle_rows(list(
    user_es_original_measure_adj = user_es_original_measure_adj,
    user_es_adj = user_es_adj, user_se_adj = user_se_adj,
    user_ci_lo_adj = user_ci_lo_adj, user_ci_up_adj = user_ci_up_adj,
    n_exp = n_exp, n_nexp = n_nexp, n_sample = n_sample, n_cases = n_cases,
    n_controls = n_controls, baseline_risk = baseline_risk,
    small_margin_prop = small_margin_prop, sd_iv = sd_iv,
    unit_increase_iv = unit_increase_iv, unit_type = unit_type,
    cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova), n_row, "es_from_user_adj")
  list2env(.a, environment())
  len <- n_row
  # NA = raw units, as on the native correlation routes; an unreadable value stops
  unit_type <- .unit_type_or_raw(unit_type, len)
  # See es_from_user_crude(): an SE of 0 or below is read as missing (audit mB-01).
  user_se_adj <- .positive_or_na(user_se_adj)

  es_val <- ifelse(is.na(user_es_adj) &
                    !is.na(user_ci_lo_adj) & !is.na(user_ci_up_adj),
    (user_ci_up_adj + user_ci_lo_adj) / 2,
    user_es_adj
  )

  # See es_from_user_crude() above and R/internal_guards.R.
  se_val <- ifelse(is.na(user_se_adj) &
                    !is.na(user_ci_lo_adj) & !is.na(user_ci_up_adj),
    .ci_width(user_ci_lo_adj, user_ci_up_adj) / (2 * qnorm(.975)),
    .positive_or_na(user_se_adj)
  )

  ci_lo <- ifelse(is.na(user_ci_lo_adj) &
                   !is.na(user_es_adj) & !is.na(user_se_adj),
    user_es_adj - user_se_adj * qnorm(.975),
    user_ci_lo_adj
  )

  ci_up <- ifelse(is.na(user_ci_up_adj) &
                   !is.na(user_es_adj) & !is.na(user_se_adj),
    user_es_adj + user_se_adj * qnorm(.975),
    user_ci_up_adj
  )
  # See es_from_user_crude() above.
  ci_lo_ord <- .ci_lower(ci_lo, ci_up); ci_up <- .ci_upper(ci_lo, ci_up); ci_lo <- ci_lo_ord

  target <- unique(user_es_target_measure_adj)
  if (length(target) != 1) target <- target[1]

  # See es_from_user_crude() and .user_normalise_type().
  typ <- .user_normalise_type(user_es_original_measure_adj)
  orig_type <- typ$type
  orig_entered <- orig_type
  known_types <- .known_es_types()

  # See es_from_user_crude() above: the se is derived from the ci only when the
  # user left that cell blank, but the estimate is rebuilt on the log scale
  # whenever it is missing, so that it is the geometric and not the arithmetic
  # centre of the reported bounds.
  ratio_ci_ok <- orig_type %in% c("or", "rr", "irr", "hr") &
                  !is.na(user_ci_lo_adj) & !is.na(user_ci_up_adj) &
                  user_ci_lo_adj > 0 & user_ci_up_adj > 0
  ratio_from_ci <- which(ratio_ci_ok &
                          (is.na(user_se_adj) | is.na(user_es_adj)))
  if (length(ratio_from_ci) > 0) {
    log_lo_raw <- log(user_ci_lo_adj[ratio_from_ci])
    log_up_raw <- log(user_ci_up_adj[ratio_from_ci])
    log_lo <- .ci_lower(log_lo_raw, log_up_raw)
    log_up <- .ci_upper(log_lo_raw, log_up_raw)
    se_val[ratio_from_ci] <- ifelse(
      is.na(user_se_adj[ratio_from_ci]),
      .ci_width(log_lo, log_up) / (2 * qnorm(.975)),
      se_val[ratio_from_ci]
    )
    es_val[ratio_from_ci] <- ifelse(
      is.na(user_es_adj[ratio_from_ci]),
      (log_lo + log_up) / 2,
      log(user_es_adj[ratio_from_ci])
    )
    ci_lo[ratio_from_ci] <- log_lo
    ci_up[ratio_from_ci] <- log_up
    ot <- orig_type[ratio_from_ci]
    orig_type[ratio_from_ci] <- ifelse(ot == "or",  "logor",
                                ifelse(ot == "rr",  "logrr",
                                ifelse(ot == "irr", "logirr",
                                ifelse(ot == "hr",  "loghr", ot))))
  }
  # A lower bound printed as 0 (0.00 in a table) is a small positive bound rounded to
  # zero: with the estimate, the upper half of the interval gives the log-scale SE, as
  # in es_from_or_ci(). The interval is then the Wald one rebuilt from that SE (the
  # reported lower bound has no log). Refused before, like any non-positive bound
  # (audit 2026-10-07).
  ratio_lo_zero <- which(orig_type %in% c("or", "rr", "irr", "hr") &
                           is.na(user_se_adj) & !is.na(user_es_adj) & user_es_adj > 0 &
                           !is.na(user_ci_lo_adj) & user_ci_lo_adj == 0 &
                           !is.na(user_ci_up_adj) & user_ci_up_adj > user_es_adj)
  if (length(ratio_lo_zero) > 0) {
    log_es <- log(user_es_adj[ratio_lo_zero])
    half <- log(user_ci_up_adj[ratio_lo_zero]) - log_es
    es_val[ratio_lo_zero] <- log_es
    se_val[ratio_lo_zero] <- half / qnorm(.975)
    ci_lo[ratio_lo_zero] <- log_es - half
    ci_up[ratio_lo_zero] <- log_es + half
    ot <- orig_type[ratio_lo_zero]
    orig_type[ratio_lo_zero] <- ifelse(ot == "or",  "logor",
                                ifelse(ot == "rr",  "logrr",
                                ifelse(ot == "irr", "logirr", "loghr")))
  }

  # An NNT interval is the inverse of a risk-difference interval (Altman 1998), so it
  # is asymmetric on the NNT scale and the generic (up - lo)/(2 z) half-width and
  # (up + lo)/2 midpoint above are wrong for it: NNT = 10 [6, 30] came back with
  # nnt_se = 6.12 where the RD scale gives 3.40, and a CI-only entry returned 18
  # instead of 10 -- while the package's own es_from_rd_se(0.1, 0.034) builds exactly
  # [6, 30] (AUDIT-2026-09-07). Read the interval on the RD scale, as the or/rr/irr/hr
  # block reads its own on the log scale; the reported bounds stay as entered. Only
  # when both bounds share a sign: a bound at or across 0 is the discontinuous Altman
  # case, which no single SE describes.
  # opposite-sign bounds: Altman's disjoint interval, read on the RD scale as in the
  # crude route (audit 2026-10-07)
  nnt_ci <- which(orig_type == "nnt" & !is.na(user_ci_lo_adj) & !is.na(user_ci_up_adj) &
                    user_ci_lo_adj != 0 & user_ci_up_adj != 0)
  if (length(nnt_ci) > 0) {
    rd_a <- 1 / user_ci_lo_adj[nnt_ci]
    rd_b <- 1 / user_ci_up_adj[nnt_ci]
    rd_lo <- pmin(rd_a, rd_b)
    rd_up <- pmax(rd_a, rd_b)
    rd_se <- (rd_up - rd_lo) / (2 * qnorm(.975))
    nnt_pt <- ifelse(is.na(user_es_adj[nnt_ci]), 2 / (rd_lo + rd_up), user_es_adj[nnt_ci])
    es_val[nnt_ci] <- nnt_pt
    se_val[nnt_ci] <- ifelse(is.na(user_se_adj[nnt_ci]), rd_se * nnt_pt^2, se_val[nnt_ci])
  }


  # natural irr/hr -> log scale
  # A ratio CI with a non-positive bound cannot yield a log-scale standard error:
  # log(0) is -Inf, so the quantity does not exist. The block above therefore skips
  # such a row -- but the generic CI fallback near the top has already put the
  # NATURAL-scale half-width, (up - lo)/(2*1.96), into se_val, and nothing downstream
  # distinguishes it from a log-scale one. The row then reaches es_from_or_se(
  # logor_se = ) / es_from_rr_se(logrr_se = ) with an estimate on the log scale and a
  # standard error on the natural one, its reported interval silently replaced by a
  # much wider rebuilt one, and no flag fires: the value sits inside its own interval
  # (V2/V3), the ratio-scale asymmetry check drops rows it cannot log (V4), and B2b
  # tests exp(logor_ci_lo), which is positive. Measured: or = 2 with CI [0, 4.5] was
  # exported as se = 1.14798 = (4.5 - 0)/(2*1.96) and CI [0.211, 18.98].
  #
  # The same numbers entered through the or_ci_lo / or_ci_up columns return se = Inf
  # and two [INVALID] flags, so the only defensible answer here is to refuse the SE as
  # well: NA leaves the row visible and unpooled, which is the package's convention for
  # an estimate whose precision could not be recovered.
  # See es_from_user_crude() and .user_cor_from_ci().
  cor_fix <- .user_cor_from_ci(orig_type, user_es_adj, user_se_adj,
                               user_ci_lo_adj, user_ci_up_adj, es_val, se_val)
  es_val <- cor_fix$es; se_val <- cor_fix$se

  # NATURAL-scale types only. A row entered as or/rr/irr/hr with a usable positive CI
  # has already been relabelled logor/... by the ratio_from_ci block above, so what
  # is still labelled or/rr/irr/hr here carries a natural-scale interval that log()
  # cannot read -- the case this guard exists for. The log-scale types must NOT be
  # listed: their bounds are already logs, a negative or zero bound is the ordinary
  # non-significant interval, and listing them dropped the SE of every logOR / logRR /
  # logIRR / logHR whose CI crossed 0 and no SE was reported (AUDIT-2026-09-07).
  ratio_ci_bad <- orig_type %in% c("or", "rr", "irr", "hr") &
                   is.na(user_se_adj) &
                   !is.na(user_ci_lo_adj) & !is.na(user_ci_up_adj) &
                   !(user_ci_lo_adj > 0 & user_ci_up_adj > 0)
  if (any(ratio_ci_bad)) se_val[ratio_ci_bad] <- NA_real_
  # A zero-width interval (lo == up) gave se = 0, an infinite weight that summary()
  # selected; no variance can be read from it (audit 2026-10-07)
  se_val[!is.na(se_val) & se_val <= 0] <- NA_real_
  # A value with an empty label is a value of the measure requested (the passthrough). Under
  # d, g, r or z, one without a usable standard error or interval is read as that measure
  # typed, so that it takes the standard error a typed value takes (Q6 of 2026-11-07, the
  # main session's ruling Q-F2-4, mD-01's principle); with a standard error it is still
  # passed through unchanged.
  blank_no_se <- typ$blank %in% TRUE & !is.na(es_val) & is.na(se_val) &
    target %in% c("d", "g", "r", "z")
  orig_type[blank_no_se] <- target

  irr_with_se <- which(orig_type == "irr" & !is.na(se_val))
  if (length(irr_with_se) > 0) {
    es_val[irr_with_se] <- log(es_val[irr_with_se])
    orig_type[irr_with_se] <- "logirr"
  }

  hr_with_se <- which(orig_type == "hr" & !is.na(se_val))
  if (length(hr_with_se) > 0) {
    es_val[hr_with_se] <- log(es_val[hr_with_se])
    orig_type[hr_with_se] <- "loghr"
  }

  # See es_from_user_crude() above: only above 1 does the comparison of a
  # log-scale se against a natural-scale ratio carry any information.
  # See es_from_user_crude() above: on the type as entered, and for the four ratios
  # (audit 2026-11-02b, C-08).
  ratio_se_check <- which(orig_entered %in% c("or", "rr", "irr", "hr") &
                           !is.na(user_se_adj) & !is.na(user_es_adj) &
                           user_es_adj > 1 & user_se_adj > user_es_adj)
  if (length(ratio_se_check) > 0) {
    warning(paste0(
      "For rows with user_es_original_measure_adj = 'or'/'rr'/'irr'/'hr', ",
      "user_se_adj must be on the log scale (SE of logOR/logRR/logIRR/logHR), ",
      "not the natural scale. Detected SE > ES in ",
      length(ratio_se_check), " row(s), which suggests the SE may be ",
      "on the natural scale. If so, provide CI bounds instead and the ",
      "log-scale SE will be derived automatically."
    ))
  }

  # See es_from_user_crude(): rp and zp convert into each other only.
  rpzp_ok <- !is.na(orig_type) & orig_type %in% c("rp", "zp") & target %in% c("rp", "zp")
  has_known_type <- (!is.na(orig_type) & orig_type %in% known_types) | rpzp_ok

  res <- data.frame(info_used = rep("user_input_adj", len))

  res[[target]] <- rep(NA_real_, len)
  res[[paste0(target, "_se")]] <- rep(NA_real_, len)
  res[[paste0(target, "_ci_lo")]] <- rep(NA_real_, len)
  res[[paste0(target, "_ci_up")]] <- rep(NA_real_, len)

  passthrough_idx <- which(!has_known_type & !is.na(es_val))
  # See es_from_user_crude(): a label that names no measure is refused (Q2 = A).
  passthrough_idx <- .user_refuse_unknown_label(passthrough_idx, typ, "adj")
  passthrough_idx <- .user_refuse_other_measure(passthrough_idx, orig_type, target, "adj",
                                                raw = typ$raw)
  # See es_from_user_crude(): a blank type cannot be right in a log column.
  if (length(passthrough_idx) > 0 && target %in% c("logor", "logrr", "logirr", "loghr")) {
    warning(paste0(
      length(passthrough_idx), " user_es_adj row(s) carry a blank ",
      "user_es_original_measure_adj under a ratio measure and were not passed through: ",
      "the requested column is on the log scale, and a value of unknown scale cannot ",
      "be right there (2.5 read as log(OR) is an OR of 12.2). Type the value as '",
      sub("^log", "", target), "' (natural scale) or '", target, "' (log scale)."),
      call. = FALSE)
    passthrough_idx <- integer(0)
  }
  # A blank type under logvr / logcvr (decided by the maintainer, 2026-11-05, S3): the
  # column holds the log of a ratio of SDs or of coefficients of variation, and an untyped
  # value may be the ratio itself, its log or the other ratio. Refused as under the ratio
  # measures above, rather than read as the requested log ratio. A value typed 'logvr'
  # under logvr also reaches this point (logvr is not a type the route converts), so only
  # the blank rows are refused.
  blank_vr <- passthrough_idx[typ$blank[passthrough_idx] %in% TRUE]
  if (length(blank_vr) > 0 && target %in% c("logvr", "logcvr")) {
    warning(paste0(
      length(blank_vr), " user_es_adj row(s) carry a blank ",
      "user_es_original_measure_adj under measure = '", target, "' and were not passed ",
      "through: the requested column is the log of a ratio of ",
      if (target == "logvr") "standard deviations" else "coefficients of variation",
      ", and a value of unknown scale cannot be read as one. Type the value as '", target,
      "' (log scale)."),
      call. = FALSE)
    passthrough_idx <- setdiff(passthrough_idx, blank_vr)
  }
  # See .user_passthrough_blocked(): for alpha/icc/prop under a non-identity
  # transform there is no scale on which an unconverted value could be right.
  if (length(passthrough_idx) > 0 &&
      .user_passthrough_blocked(target, alpha_to_es, icc_to_es, prop_to_es, omega_to_es)) {
    scale_arg <- switch(target, "alpha" = "alpha_to_es", "icc" = "icc_to_es", "omega" = "omega_to_es", "prop_to_es")
    scale_val <- switch(target, "alpha" = alpha_to_es, "icc" = icc_to_es, "omega" = omega_to_es, prop_to_es)
    warning(.user_passthrough_block_msg(target, scale_arg, scale_val,
                                        length(passthrough_idx), "adj"))
    passthrough_idx <- integer(0)
  }
  # See es_from_user_crude(): the range of the measure each value is read as.
  dom <- .user_domain_rows(orig_type, target, es_val, has_known_type, passthrough_idx,
                           "adj")
  passthrough_idx <- setdiff(passthrough_idx, dom$out)
  if (length(passthrough_idx) > 0) {
    res[[target]][passthrough_idx] <- es_val[passthrough_idx]
    res[[paste0(target, "_se")]][passthrough_idx] <- se_val[passthrough_idx]
    res[[paste0(target, "_ci_lo")]][passthrough_idx] <- ci_lo[passthrough_idx]
    res[[paste0(target, "_ci_up")]][passthrough_idx] <- ci_up[passthrough_idx]
    # a zero-width interval was not read (it gives no variance) and is not handed back: the
    # interval is rebuilt from the standard error, as when none is entered (NA without one)
    zw_pt <- passthrough_idx[!is.na(ci_lo[passthrough_idx]) & !is.na(ci_up[passthrough_idx]) &
                               ci_lo[passthrough_idx] == ci_up[passthrough_idx]]
    res[[paste0(target, "_ci_lo")]][zw_pt] <- es_val[zw_pt] - qnorm(.975) * se_val[zw_pt]
    res[[paste0(target, "_ci_up")]][zw_pt] <- es_val[zw_pt] + qnorm(.975) * se_val[zw_pt]
    edge_pt <- intersect(passthrough_idx, dom$edge)
    for (v in paste0(target, c("_se", "_ci_lo", "_ci_up"))) res[[v]][edge_pt] <- NA_real_
  }

  for (es_type in unique(orig_type[has_known_type])) {
    idx <- which(has_known_type & orig_type == es_type)
    if (length(idx) == 0) next

    converted <- .dispatch_user_conversion(
      original_type = es_type,
      es_val = es_val[idx], se_val = se_val[idx],
      n_exp = n_exp[idx], n_nexp = n_nexp[idx],
      n_sample = n_sample[idx],
      n_cases = n_cases[idx], n_controls = n_controls[idx],
      baseline_risk = baseline_risk[idx],
      small_margin_prop = small_margin_prop[idx],
      # Subset by row, exactly like the numeric arguments above: these five may be
      # a per-row column merged by convert_df() as well as a dataset-level scalar.
      # See .user_method_by_row().
      or_to_rr = .user_method_by_row(or_to_rr, idx, len),
      or_to_cor = .user_method_by_row(or_to_cor, idx, len),
      smd_to_cor = .user_method_by_row(smd_to_cor, idx, len),
      cor_to_smd = .user_method_by_row(cor_to_smd, idx, len),
      rr_to_or = .user_method_by_row(rr_to_or, idx, len),
      smd_var = .user_method_by_row(smd_var, idx, len),
      sd_iv = sd_iv[idx], unit_increase_iv = unit_increase_iv[idx],
      unit_type = unit_type[idx]
    )

    if (!is.null(converted)) {
      for (col in names(converted)) {
        if (col == "info_used") next
        if (!col %in% names(res)) res[[col]] <- rep(NA_real_, len)
        res[[col]][idx] <- converted[[col]]
      }
    }
  }

  # restore user ci on the entered measure
  pres <- .user_preserved_ci(user_es_original_measure_adj,
                              user_ci_lo_adj, user_ci_up_adj,
                              es_val, se_val)
  for (es_type in unique(orig_type[has_known_type])) {
    prefixes <- .user_slot_prefixes(es_type)
    if (is.null(prefixes)) next
    idx <- which(has_known_type & orig_type == es_type &
                 !is.na(pres$lo) & !is.na(pres$up))
    if (es_type == "nnt") idx <- idx[pres$user_gave_ci[idx]]
    if (length(idx) == 0) next
    for (prefix in prefixes) {
      lo_col <- paste0(prefix, "_ci_lo")
      up_col <- paste0(prefix, "_ci_up")
      if (!lo_col %in% names(res) || !up_col %in% names(res)) next
      # a correlation the guard refused (|r| >= 1) gets no interval back (C-05), nor does
      # an NNT the guard refused (|NNT| < 1, audit 2026-11-06 nB-01), nor any value its
      # branch refused: a risk difference outside [-1, 1] kept the interval entered
      # beside rd = NA (audit 2026-11-07, mB-03)
      idx_p <- if (prefix %in% c("r", "z", "rp", "zp")) {
        idx[!is.na(res[[paste0(prefix, "_se")]][idx])]
      } else if (prefix %in% names(res)) {
        idx[!is.na(res[[prefix]][idx])]
      } else idx
      res[[lo_col]][idx_p] <- pres$lo[idx_p]
      res[[up_col]][idx_p] <- pres$up[idx_p]
    }
  }

  # See es_from_user_crude(): a d, g, r or z without a usable standard error (Q6)
  res <- .user_no_se(res, orig_type, es_val, se_val, target, has_known_type,
                     n_exp, n_nexp, n_sample, "adj",
                     smd_to_cor = smd_to_cor, smd_var = smd_var, cor_to_smd = cor_to_smd,
                     sd_iv = sd_iv, unit_increase_iv = unit_increase_iv, unit_type = unit_type,
                     cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova)

  # See es_from_user_crude(): the canonical type, NA for an empty or unread label
  # (audit 2026-11-06, nB-08).
  attr(res, "measure") <- typ$type
  return(res)
}
