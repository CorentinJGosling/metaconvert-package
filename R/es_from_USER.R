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

# The measures each type of user value can give, under the names convert_df() passes as
# the target (a ratio by its log): what the branches of .dispatch_user_conversion() fill,
# with the inputs each needs, and what the passthrough of a value typed as one of
# .user_other_measures() gives (itself, under its own measure). One table, read by the
# record of the route (reason "unreachable" for a pair outside it, interface I-1 of the
# audit of 2026-11-15), by the table "Measures given by each type" of ?es_from_user_crude
# and by tests/testthat/test-sweep-user-record.R, which checks that every pair inside it
# gives an estimate with all its inputs and that no pair outside it ever does.
.user_type_gives <- local({
  smd <- c("d", "g", "r", "z", "logor")
  cor <- c("r", "z", "d", "g", "logor")
  or <- c("logor", "d", "g", "r", "z", "logrr", "nnt", "rd")
  rr <- c("logrr", "logor", "nnt", "rd")
  rd <- c("rd", "nnt", "logor", "logrr")
  within <- c("dw", "gw", "d", "g")
  list(d = c(smd, "dw"), g = c(smd, "gw"), md = c("md", "mdw", smd),
       r = cor, z = cor, dw = within, gw = within, mdw = c("mdw", "md"),
       or = or, logor = or, rr = rr, logrr = rr, rd = rd, nnt = rd,
       irr = "logirr", logirr = "logirr", hr = "loghr", loghr = "loghr",
       rp = c("rp", "zp"), zp = c("rp", "zp"),
       prop = "prop", alpha = "alpha", omega = "omega", icc = "icc", sem = "sem",
       logvr = "logvr", logcvr = "logcvr")
})

# The measure a user route outputs, `user_es_target_measure_*` (audit 2026-11-15, jD-05):
# case and surrounding spaces folded as for the other options (Q5 of 2026-11-07), a ratio
# named on its natural scale read by the name of its log, as convert_df() passes it, and a
# name that is no measure of convert_df() refused. Unread, 'or' let a value with an empty
# type into an 'or' column with a Wald interval built on the natural scale from a log-scale
# SE, where 'logor' refused it, and 'xyz' or 'OR' made a column of that name.
.user_target <- function(x, arg) {
  t <- if (length(x)) tolower(trimws(as.character(x[1]))) else NA_character_
  ok <- c(.known_es_types(), .user_other_measures())
  if (is.na(t) || !t %in% ok) {
    stop("'", if (length(x)) as.character(x[1]) else "", "' not in tolerated values for the '", arg,
         "' argument. Possible inputs are: ", paste0("'", ok, "'", collapse = ", "), ".",
         call. = FALSE)
  }
  if (t %in% c("or", "rr", "irr", "hr")) paste0("log", t) else t
}

# Does a value of type `type` (canonical, NA for none) ever give `target`?
.user_type_gives_target <- function(type, target) {
  vapply(type, function(t) !is.na(t) && t %in% names(.user_type_gives) &&
           target %in% .user_type_gives[[t]], logical(1), USE.NAMES = FALSE)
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
                                es_val, se_val, p_ci = .975) {
  # the canonical type of .user_normalise_type(), not the raw cell: 'OR ' and 'odds
  # ratio' are an OR here as in the dispatch (audit 2026-11-02b, C-02)
  orig <- .user_normalise_type(orig_measure_input)$type
  # a zero-width interval gives no variance and is not handed back either: the row takes
  # the standard error of its sizes where Q6 gives one (audit 2026-11-07, mB-01)
  # (nor an interval that is not a 95% one, `ci_level`: the 95% one of its standard error is built)
  user_gave_ci <- !is.na(user_ci_lo) & !is.na(user_ci_up) & user_ci_lo != user_ci_up & p_ci %in% .975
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
                              es_val, se_val, p_ci = .975) {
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
  z_se <- .ci_width(z_lo, z_up) / (2 * qnorm(rep_len(p_ci, length(orig_type))[idx]))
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
# No sample size means no correction is identified: the dw gives no gw (and the gw no dw),
# as the "g" branch gives no d without sizes (maintainer's answer QJ3 = A of 2026-11-16,
# audit jD-12, applied to these two siblings of the g -> d conversion: J = 1 carried the
# entered value through unconverted, 0.5 for the 0.4569 of n_exp = 10). A supplied sample
# size with df <= 1: .d_j() warns that Hedges' J is undefined there, and the row yields NA.
.user_within_j <- function(n_exp, n_sample) {
  n <- ifelse(!is.na(n_exp), n_exp, n_sample)
  .d_j(n - 1)
}

# The why of the "dw" and "gw" branches (see .user_why()): the other of the two needs the
# size of the group (n_exp, else n_sample) and more than 1 df on it. `to` is the measure the
# branch converts into (gw for a dw, dw for a gw), with its between-group mirror. A value
# with its standard error that loses it is named by one warning.
.user_why_within <- function(res, target, from, n_exp, n_sample, es_val, se_val) {
  if (is.null(res) || is.null(target)) return(res)
  to <- if (from == "dw") c("gw", "g") else c("dw", "d")
  n <- ifelse(!is.na(n_exp), n_exp, n_sample)
  # (a vector: ifelse() takes the length of its test)
  conv <- rep(target %in% to, length(n))
  lost <- conv & is.na(n) & !is.na(es_val) & !is.na(se_val)
  if (any(lost)) {
    warning(sprintf(paste0(
      "%d user-entered %s value(s) give no %s: Hedges' correction of a within-group effect ",
      "needs the size of the group ('n_exp', or 'n_sample')."), sum(lost), from, to[1]),
      call. = FALSE)
  }
  .user_why(res, target,
            reason = ifelse(!conv, NA_character_,
                     ifelse(is.na(n), "no_sizes",
                     ifelse(n - 1 <= 1, "within_df_le_1", NA_character_))),
            needs = ifelse(conv & is.na(n), "n_exp", NA_character_),
            df = n - 1)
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

# The columns cor_to_smd = "mathur" still needs for the d of a correlation, per row, ""
# when none (the inputs .cor_to_smd_vec() reads: unit_increase_iv above 0, and sd_iv
# above 0 unless unit_type = "sd").
.user_mathur_needs <- function(cor_to_smd, unit_increase_iv, sd_iv, unit_type) {
  mathur <- .fold_option(cor_to_smd) %in% "mathur"
  inc_ok <- is.finite(unit_increase_iv) & unit_increase_iv > 0
  sdv_ok <- is.finite(sd_iv) & sd_iv > 0
  in_sd <- tolower(trimws(as.character(unit_type))) %in% "sd"
  need <- ifelse(mathur & !inc_ok, "unit_increase_iv", "")
  ifelse(mathur & !in_sd & !sdv_ok, ifelse(nzchar(need), paste(need, "+ sd_iv"), "sd_iv"), need)
}

# The why of the "r" and "z" branches (see .user_why()): the d, g and log OR of a correlation
# need its sample size `n_s` (n_sample, or the two groups), above 3, and under
# cor_to_smd = "mathur" the inputs of .user_mathur_needs(); a g more than 1 df.
.user_why_cor <- function(res, target, n_s, cor_to_smd, sd_iv, unit_increase_iv, unit_type) {
  if (is.null(res) || is.null(target)) return(res)
  # (a vector: ifelse() takes the length of its test)
  conv <- rep(target %in% c("d", "g", "logor"), length(n_s))
  m_need <- .user_mathur_needs(cor_to_smd, unit_increase_iv, sd_iv, unit_type)
  reason <- ifelse(!conv, NA_character_,
            ifelse(!is.finite(n_s), "no_sizes",
            ifelse(n_s <= 3, "small_n",
            ifelse(nzchar(m_need), "mathur_inputs",
            ifelse(identical(target, "g") & n_s - 2 <= 1, "df_le_1", NA_character_)))))
  needs <- ifelse(reason %in% "no_sizes", .user_join_needs("n_sample", m_need),
           ifelse(reason %in% "mathur_inputs", m_need, NA_character_))
  .user_why(res, target, reason, needs, if (identical(target, "g")) n_s - 2 else NA_real_)
}

# The rows of an "r" or "z" batch of the adjusted scope whose model leaves no residual degrees
# of freedom: n_cov_ancova negative, or n_sample - 2 - n_cov_ancova of 0 or less, the df of a
# partial correlation (van Aert & Goos 2023, df = N - M - 1 with M = q + 1 predictors). Such a
# correlation with its standard error gives no estimate, like an adjusted d, g or md with its
# standard error and like the same correlation without one: no model without residual df
# produced that value, the error is in n_cov_ancova or in the sample size (maintainer, QH2 of
# the broad audit of 59f8bb0, hB-09). Only rows with a standard error: a value without one is
# read by .user_no_se(), whose partial correlation needs n_sample - 3 - n_cov_ancova above 0.
.user_cor_no_df_rows <- function(adj_scope, r, se, n_s, q) {
  adj_scope & !is.na(r) & !is.na(se) & (q < 0 | (!is.na(n_s) & n_s - 2 - q <= 0))
}

# The why and the warning of the rows .user_cor_no_df_rows() found, on the frame the "r" or "z"
# branch returns (reason "no_residual_df", the df of the partial correlation)
.user_cor_no_df <- function(res, target, no_df, df, warn) {
  if (!any(no_df)) return(res)
  if (isTRUE(warn)) {
    warning(sprintf(paste0(
      "%d user-entered adjusted correlation(s) give no effect size: 'n_cov_ancova' is negative ",
      "or leaves no residual degrees of freedom (n_sample - 2 - n_cov_ancova is 0 or less)."),
      sum(no_df)), call. = FALSE)
  }
  if (is.null(target)) return(res)
  n <- nrow(res)
  for (nm in c("reason", "needs", "df")) {
    if (is.null(attr(res, paste0("user_", nm)))) {
      attr(res, paste0("user_", nm)) <- rep(if (nm == "df") NA_real_ else NA_character_, n)
    }
  }
  attr(res, "user_reason")[no_df] <- "no_residual_df"
  attr(res, "user_needs")[no_df] <- NA_character_
  attr(res, "user_df")[no_df] <- rep_len(df, n)[no_df]
  res
}

# "a + b" of two "+"-joined column lists, either of which may be ""
.user_join_needs <- function(a, b) ifelse(nzchar(a) & nzchar(b), paste(a, "+", b), paste0(a, b))

# The size columns a row still lacks among `cols` ("n_exp + n_nexp", "n_nexp"...), "" when
# none: what `needs` names when the branch reads those columns themselves.
.user_missing_cols <- function(...) {
  cols <- list(...)
  miss <- vapply(names(cols), function(nm) is.na(cols[[nm]]), logical(length(cols[[1]])))
  if (is.null(dim(miss))) miss <- matrix(miss, nrow = length(cols[[1]]))
  apply(miss, 1, function(m) paste(names(cols)[m], collapse = " + "))
}

# Why a branch of .dispatch_user_conversion() leaves the measure requested (`target`) empty,
# set where the branch decides (interface I-1 of the audit of 2026-11-15): per row, the
# reason, the columns that would lift it and the degrees of freedom the branch read, NA where
# nothing is said. Read by .user_record() for the rows the frame gives no estimate. No target
# (a call from .user_cor_partial()): nothing is set.
.user_why <- function(res, target, reason, needs = NA_character_, df = NA_real_) {
  if (is.null(res) || is.null(target)) return(res)
  n <- nrow(res)
  attr(res, "user_reason") <- rep_len(as.character(reason), n)
  attr(res, "user_needs") <- rep_len(as.character(needs), n)
  attr(res, "user_df") <- rep_len(as.numeric(df), n)
  res
}

# The why of a ratio converted into another binary measure (an OR into an RR, an RR into an
# OR, either into an NNT or an RD, an RD or NNT into a ratio): the input the conversion of the
# row reads, by its formula option (or_to_rr / rr_to_or), as es_from_or_se() and
# es_from_rr_se() read it. A table the reconstruction refused is said by the record of the
# refusal (reason "table_*", see .user_record()), which this does not see.
.user_why_binary <- function(res, target, from, n_exp, n_nexp, n_cases, n_controls,
                             n_sample, baseline_risk, or_to_rr, rr_to_or,
                             or_to_cor = NA_character_) {
  if (is.null(res) || is.null(target)) return(res)
  len <- nrow(res)
  reason <- rep(NA_character_, len)
  needs <- rep(NA_character_, len)
  df <- rep(NA_real_, len)
  set <- function(sel, why, need) {
    sel <- sel & is.na(reason)
    reason[sel] <<- why
    needs[sel] <<- need[sel]
  }
  na_br <- is.na(baseline_risk)
  # The four margins and the total of the table as the OR and RR routes read them, by the one
  # rule of the package (.complete_margins(), interface I-1 of the broad audit of 59f8bb0): the
  # copy of the earlier rule that stood here read n_sample before two arms that give the total.
  # Margins that leave a group empty are set aside by the route, which names them: no column
  # lifts that, the margins entered are to be checked.
  mg <- .complete_margins(n_exp, n_nexp, n_cases, n_controls, n_sample)
  void <- mg$void
  ne <- mg$n_exp; nn <- mg$n_nexp; nca <- mg$n_cases; nco <- mg$n_controls
  arms_need <- .user_missing_cols(n_exp = ne, n_nexp = nn)
  marg_need <- .user_missing_cols(n_cases = nca, n_controls = nco)
  no_need <- rep(NA_character_, len)
  # A conversion the frame shows lost: the value is in the frame, the measure requested is not,
  # with every input the conversion reads (broad audit of 59f8bb0, hB-03, interface I-6: these
  # rows said "other" and their guidance "No partial input data found"). No column lifts the
  # causes below, so `needs` is empty.
  num_col <- function(nm) if (nm %in% names(res)) suppressWarnings(as.numeric(res[[nm]])) else rep(NA_real_, len)
  src <- num_col(switch(from, or = "logor", rr = "logrr", "rd"))
  lost <- is.finite(src) & !(is.finite(num_col(target)) & is.finite(num_col(paste0(target, "_se"))))
  # the NNT of a null effect (a risk difference of 0, or a ratio of 1) is infinite: no NNT,
  # whatever the inputs. A ratio of 1 gives a risk difference of 0 whatever the baseline risk, so
  # the cause is said before a missing baseline risk, which, added, would give nothing (dB-01 of
  # the verification of 2026-11-25: the record asked for the baseline risk)
  # (a ratio counts as null at a log of 0 only: a risk difference of 0 from a baseline risk of 0,
  # an open point of CLAUDE.md, is not called a null effect)
  null_eff <- src == 0
  if (target == "nnt") set(lost & null_eff %in% TRUE, "null_effect_nnt", no_need)
  if (target %in% c("nnt", "rd") && from %in% c("or", "rr")) {
    set(na_br, "no_baseline_risk", rep("baseline_risk", len))
  }
  if (target %in% c("logor", "logrr") && from %in% c("rd", "nnt")) {
    set(na_br, "no_baseline_risk", rep("baseline_risk", len))
  }
  if (from == "or" && target == "logrr") {
    m <- .fold_option(rep_len(or_to_rr, len))
    set(m == "grant" & na_br, "no_baseline_risk", rep("baseline_risk", len))
    set(m == "metaumbrella_cases" & void, "no_margins", no_need)
    set(m == "metaumbrella_cases" & nzchar(marg_need), "no_margins", marg_need)
    set(m %in% c("metaumbrella_exp", "dipietrantonj") & nzchar(arms_need), "no_margins", arms_need)
  }
  if (from == "rr" && target == "logor") {
    m <- .fold_option(rep_len(rr_to_or, len))
    set(m == "grant" & na_br, "no_baseline_risk", rep("baseline_risk", len))
    set(m == "metaumbrella" & void, "no_margins", no_need)
    set(m == "metaumbrella" & nzchar(marg_need) & (nzchar(arms_need) | (is.na(nca) & is.na(nco))),
        "no_margins", marg_need)
    set(m == "dipietrantonj" & nzchar(arms_need), "no_margins", arms_need)
  }
  if (from == "or" && target == "g") {
    # the g of an odds ratio is corrected on the arms and the total the route completes
    # (.complete_margins() above), as .es_from_d() reads them
    ar <- .fill_arms(ne, nn, mg$n_sample)
    df <- ar$n_exp + ar$n_nexp - 2
    set(is.na(df), "no_sizes", rep("n_sample", len))
    set(!is.na(df) & df <= 1, "df_le_1", rep(NA_character_, len))
  }
  if (from == "or" && target %in% c("r", "z")) {
    # or_to_cor = "lipsey_cooper" converts the odds ratio to a correlation with the sizes of the
    # two groups (n_sample alone read as two equal groups), the arms and the total the route
    # completes (.complete_margins() above), as .es_from_d() reads them; the other formulas read
    # no size. The native routes ask for 'n_sample' (gG-07); the user value said "other" (fA-04 of
    # the verification of 2026-11-22)
    lc <- .fold_option(rep_len(or_to_cor, len)) %in% "lipsey_cooper"
    ar <- .fill_arms(ne, nn, mg$n_sample)
    set(lc & (is.na(ar$n_exp) | is.na(ar$n_nexp)), "no_sizes", rep("n_sample", len))
  }
  # (the other causes of a conversion lost, said after a missing input: `src`, `lost` above)
  # the risk of the exposed group the value implies with baseline_risk (baseline_risk minus a
  # risk difference, or a risk ratio times baseline_risk, under rr_to_or = "grant" for an odds
  # ratio) is 0 or less, or 1 or more: no ratio, risk difference or NNT is defined from it
  m_rr <- .fold_option(rep_len(rr_to_or, len))
  risk_conv <- (from %in% c("rd", "nnt") && target %in% c("logor", "logrr")) ||
    (from == "rr" && target %in% c("nnt", "rd"))
  grant_rr <- from == "rr" & target == "logor" & m_rr %in% "grant"
  # The risk of the exposed group at the point (baseline_risk minus the risk difference of the
  # frame, or the risk ratio times baseline_risk): the reason says that this risk is outside 0
  # to 1, so it is set only where it is (second correction round of the broad audit, gB-01: under
  # rr_to_or = "grant" it was set on every row lost beside a baseline risk, RR 3 at 0.2 included,
  # whose exposed risk is 0.6 and whose odds ratio Grant's transform refuses for the upper bound
  # of its interval).
  risk_pt <- if (from == "rr") exp(src) * baseline_risk else baseline_risk - src
  pt_out <- (risk_pt <= 0 | risk_pt >= 1) %in% TRUE
  # (a baseline risk of 0 is a cause of its own, an open point of CLAUDE.md, not named here)
  set(lost & (baseline_risk > 0) %in% TRUE & pt_out & (risk_conv | grant_rr),
      "exposed_risk_out_of_range", no_need)
  # Grant's transform reads the two bounds of the interval too, and the upper one leaves the
  # domain first: a point inside 0 to 1 beside an upper bound whose exposed risk is 1 or more
  # gives no odds ratio, which the route says in its warning; the reason names the bound
  up_risk <- exp(num_col("logrr_ci_up")) * baseline_risk
  set(lost & (baseline_risk > 0) %in% TRUE & !pt_out & grant_rr & (up_risk >= 1) %in% TRUE,
      "exposed_risk_bound_out_of_range", no_need)
  # or_to_rr / rr_to_or = "dipietrantonj": the reconstruction of the table has no real solution
  # for the value and the group sizes (the route says so in a warning)
  if (from == "or" && target == "logrr") {
    set(lost & .fold_option(rep_len(or_to_rr, len)) %in% "dipietrantonj", "dipietrantonj_no_solution", no_need)
  }
  if (from == "rr" && target == "logor") {
    set(lost & m_rr %in% "dipietrantonj", "dipietrantonj_no_solution", no_need)
  }
  .user_why(res, target, reason, needs, df)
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
# A ratio entered on its natural scale (or, rr, irr, hr, as typed) is above 0: an IRR or a
# HR of 0 with its standard error gave log = -Inf with an ordinary SE, and entered the pool
# at 0 under correct_inputs = FALSE, where an OR of 0 did not (audit 2026-11-07b, kA-01). An
# ICC is also bounded below by V41's floor when its number of measurements is known
# (`icc_floor`, see .user_icc_floor(); audit 2026-11-07b, kB-06, interface I-3).
.user_out_of_domain <- function(type, x, icc_floor = -1) {
  t <- ifelse(is.na(type), "", type)
  v <- ifelse(is.na(x), 0, x)
  icc_floor <- rep_len(icc_floor, length(v))
  out <- (t %in% c("rd", "r", "rp") & abs(v) > 1) |
    (t %in% "icc" & (v > 1 | v < icc_floor)) |
    (t %in% c("prop", "omega") & (v < 0 | v > 1)) |
    (t %in% "alpha" & v > 1) |
    (t %in% "nnt" & abs(v) < 1) |
    (t %in% c("or", "rr", "irr", "hr") & v <= 0)
  out & !is.na(x)
}

# The lowest value an ICC entered by the user can take: -1, or V41's floor where the row
# gives its number of measurements k, -1/(k - 1) for a consistency ICC and -1/(k - 1 - k/n)
# for an agreement ICC (an empty or unread type is agreement, the package's default) when
# n_sample is known, never below -1 (interface I-3 of the audit of 2026-11-07b: one bound,
# the same for the input checks and for the route). `icc_type` as convert_df() stores it, or
# as entered in a direct call (read by .normalise_icc_type()).
.user_icc_floor <- function(n_measurements, n_sample, icc_type) {
  len <- max(length(n_measurements), length(n_sample), length(icc_type))
  k <- suppressWarnings(as.numeric(rep_len(n_measurements, len)))
  n <- suppressWarnings(as.numeric(rep_len(n_sample, len)))
  tt <- as.character(rep_len(icc_type, len))
  tt[is.na(tt)] <- "agreement"
  # each distinct label read once (the label reader tries several word orders)
  lab <- unique(tt)
  agr <- !grepl("consistency", .normalise_icc_type(lab, warn = FALSE), fixed = TRUE)[match(tt, lab)]
  den_agr <- k - 1 - k / n
  fl <- ifelse(is.finite(k) & k >= 2,
               ifelse(agr, ifelse(is.finite(n) & den_agr > 0, -1 / den_agr, -1), -1 / (k - 1)),
               -1)
  pmax(-1, fl)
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

# The type a row is read as before the blocks of the two user routes that read an interval
# (audit 2026-11-07b, kA-07). A value with an empty label is a value of the measure
# requested, and under nnt, r and rp its interval is read as a typed value's is, on the
# scale of the risk difference or of Fisher's z: the generic midpoint and half-width are
# wrong there (NNT 10 [6, 30] took an SE of 6.12 where its risk difference gives 3.40, and an
# interval alone the point 18 for 10; an r interval read on the r scale gave an SE 7.7% too
# large at r = 0.9). The rows read so go through the typed branch, as a typed value does.
.user_type_before_ci <- function(typ, orig_type, target, user_es, user_ci_lo, user_ci_up) {
  given <- !is.na(user_es) | !is.na(user_ci_lo) | !is.na(user_ci_up)
  orig_type[typ$blank %in% TRUE & given & target %in% c("nnt", "r", "rp")] <- target
  orig_type
}

# A ratio entered on its natural scale (or, rr, irr, hr, as typed) of 0 or less: it has no
# logarithm, so no block of the routes takes its log, and the range check names it (see
# .user_out_of_domain(); audit 2026-11-07b, kA-01).
.user_ratio_nonpos <- function(orig_entered, user_es) {
  orig_entered %in% c("or", "rr", "irr", "hr") & !is.na(user_es) & user_es <= 0
}

# The types whose p-value gives a standard error ('user_pval_adj', 2026-12-31): the ratios on
# either scale and the risk difference, whose test is a normal one, as or_pval, rr_pval and
# rd_pval read it. The p-value of an adjusted mean difference is that of 'ancova_md_pval'
# (Student's t, with the covariates in its degrees of freedom), and those of an ANCOVA have
# their own columns.
.user_pval_types <- c("or", "logor", "rr", "logrr", "irr", "logirr", "hr", "loghr", "rd")

# The standard error of a value printed with its p-value alone: |x / z|, x on the scale of the
# test (the logarithm of a ratio), z the normal quantile of the two-sided p. Read only where
# the row has no usable standard error or interval (se_val missing), and where p can be
# inverted (.pval_or_na(): not 0, nor 1 or more).
# @return list(read = the rows whose p gives the standard error, se)
.user_pval_se <- function(type, es_val, se_val, pval) {
  p <- .pval_or_na(pval)
  on <- type %in% .user_pval_types & !is.na(es_val) & is.na(se_val) & !is.na(p)
  natural <- type %in% c("or", "rr", "irr", "hr")
  on <- on & !(natural & !is.na(es_val) & es_val <= 0)
  x <- es_val
  x[on & natural] <- log(es_val[on & natural])
  se <- rep(NA_real_, length(es_val))
  se[on] <- .positive_or_na(abs(x[on] / qnorm(p[on] / 2, lower.tail = FALSE)))
  list(read = !is.na(se), se = se)
}

# The interval a passthrough row hands back: the one entered when both bounds are given
# and apart, otherwise the Wald interval of the standard error the row is read with (NA
# without one). A zero-width interval, read as no variance, was rebuilt so (audit 2026-11-07,
# mB-01); a single bound was handed back beside es + 1.96 SE on the other side, an interval
# read from nothing that the CI-width check then called inconsistent (audit 2026-11-07b,
# kA-04), where a typed value with the same cells gets the Wald interval.
.user_passthrough_ci <- function(es_val, se_val, user_ci_lo, user_ci_up, p_ci = .975) {
  read <- !is.na(user_ci_lo) & !is.na(user_ci_up) & user_ci_lo != user_ci_up & p_ci %in% .975
  list(lo = ifelse(read, .ci_lower(user_ci_lo, user_ci_up), es_val - qnorm(.975) * se_val),
       up = ifelse(read, .ci_upper(user_ci_lo, user_ci_up), es_val + qnorm(.975) * se_val),
       read = read)
}

# The quantile by which a user route built the interval of the measure requested (interface
# I-A6 of the second correction round of the broad audit of 59f8bb0, gB-02 / gB-03): on the
# rows where the route computed the interval from a standard error, (ci_up - ci_lo) / (2 se) of
# the interval it returns for that measure (qnorm(.975) for the Wald interval of an entered
# standard error, qt(.975, N - 2 - q) for the d of an adjusted mean difference or the g of an
# adjusted d, the quantile of the native column for a value read as that column); NA where the
# interval is the one the study printed (`handed`: a passthrough with both bounds, or the bounds
# restored on the type entered), and where the interval is not the estimate plus or minus a
# multiple of its standard error (a back-transformed correlation, an NNT). The CI-width check
# of summary() reads it beside the record, so it no longer restates the route's construction.
.user_ci_crit <- function(res, target, handed) {
  v <- suppressWarnings(.extract_es(res, target, exp = FALSE))
  num <- function(z) suppressWarnings(as.numeric(z))
  es <- num(v$value); se <- num(v$se_value); lo <- num(v$value_ci_lo); up <- num(v$value_ci_up)
  ok <- !(handed %in% TRUE) & is.finite(es) & is.finite(se) & se > 0 & is.finite(lo) &
    is.finite(up) & up > lo & abs((lo + up) / 2 - es) <= 1e-8 * pmax(1, abs(es))
  ifelse(ok, (up - lo) / (2 * ifelse(ok, se, 1)), NA_real_)
}

.user_domain_label <- c(
  rd = "a risk difference lies in [-1, 1]", r = "a correlation lies in [-1, 1]",
  rp = "a partial correlation lies in [-1, 1]",
  nnt = "an NNT is 1 or more in absolute value", prop = "a proportion lies in [0, 1]",
  alpha = "Cronbach's alpha is at most 1", omega = "McDonald's omega lies in [0, 1]",
  icc = paste0("an ICC lies between the lowest value its number of measurements allows, ",
               "never below -1, and 1"),
  or = "an odds ratio is above 0", rr = "a risk ratio is above 0",
  irr = "an incidence rate ratio is above 0", hr = "a hazard ratio is above 0")

# Rows of a user route whose value is outside the range of its measure (`out`, no
# estimate) or a correlation of +-1 (`edge`, kept without a standard error), among the
# rows the route would use: the converted types (`has_known_type`) and the passthrough
# rows that survived the refusals above. One warning names each case. `icc_floor`: see
# .user_icc_floor().
.user_domain_rows <- function(orig_type, target, es_val, has_known_type, passthrough_idx,
                              suffix, icc_floor = -1) {
  len <- length(es_val)
  pt <- seq_len(len) %in% passthrough_idx
  type <- orig_type
  type[pt] <- ifelse(is.na(orig_type[pt]), target, orig_type[pt])
  used <- (has_known_type | pt) & !is.na(es_val)
  out <- which(used & .user_out_of_domain(type, es_val, icc_floor))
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
#  - a crude d or g is read as the cohen_d / hedges_g column, called here with the row's
#    sizes (n_sample included: one arm and n_sample give the other arm, n_sample alone two
#    groups of n_sample / 2, maintainer's answer QA of 2026-11-07, kM-01), so that the value
#    gets what that column gives, guards included;
#  - an adjusted d or g is read as the cohen_d_adj column: the ANCOVA standard error with
#    cov_outcome_r and n_cov_ancova (0 when blank), none without cov_outcome_r; a g is read
#    as the d g / J(N - 2 - q), the df of the model (Borenstein 2009, p. 229);
#  - an r or z is read as the pearson_r / fisher_z column: (1 - r^2)/sqrt(n - 1) for r,
#    1/sqrt(n - 3) for z, n the sample size (n_sample, or the two groups), and d, g and
#    the log OR from es_from_pearson_r() with the row's cor_to_smd and Mathur inputs. An
#    adjusted r or z with n_cov_ancova above 0 is a partial correlation: its Fisher z takes
#    the variance 1/(N - 3 - q) (van Aert & Goos 2023, after Fisher 1924), its r the delta
#    method image, (1 - r^2) times that standard error, and the d its Mathur variance on the
#    same 1/(N - 3 - q) (maintainer's answer QB of 2026-11-07, kA-06);
#  - under dw / gw / mdw no variance is invented: a paired value has no two-group standard
#    error, even typed 'd' or 'g'. .es_from_d() filled a missing d_se with its two-group
#    default, and the d / g branches mirrored it onto dw and gw, which the review was then
#    accused of (pre and post as two independent groups). The dw / gw mirrors of a d / g
#    carry no variance under any measure.
# What the route made of each such row is recorded (interface I-1 of the audit of
# 2026-11-07b): one line per value, with whether the frame now carries an estimate and a
# standard error for the measure requested, where that SE comes from, and otherwise why
# there is none and which columns would give one. convert_df() assembles the two scopes in
# attr(, "user_no_se"), from which the input note, the guidance and the CI-width check read
# what the route did: each used to restate the route's conditions, and they drifted from
# them (kB-01, kB-02, kM-02, kA-05). A value outside the range of its measure (`out`) is not
# read here. Returns list(res = , rec = ); the rows without an estimate are named by one
# warning per cause.
.user_no_se <- function(res, orig_type, es_val, se_val, target, has_known_type,
                        n_exp, n_nexp, n_sample, suffix = "crude",
                        smd_to_cor = "viechtbauer", smd_var = "borenstein",
                        cor_to_smd = "viechtbauer", sd_iv = NA_real_,
                        unit_increase_iv = NA_real_, unit_type = "raw_scale",
                        cov_outcome_r = NA_real_, n_cov_ancova = NA_real_,
                        blank = FALSE, dom = list(out = integer(0), edge = integer(0))) {
  len <- length(es_val)
  smd_to_cor <- rep_len(smd_to_cor, len); smd_var <- rep_len(smd_var, len)
  cor_to_smd <- rep_len(cor_to_smd, len); sd_iv <- rep_len(sd_iv, len)
  unit_increase_iv <- rep_len(unit_increase_iv, len); unit_type <- rep_len(unit_type, len)
  cov_outcome_r <- rep_len(cov_outcome_r, len); n_cov_ancova <- rep_len(n_cov_ancova, len)
  blank <- rep_len(blank %in% TRUE, len)
  adj <- identical(suffix, "adj")
  # the covariate count of the adjusted scope, a blank one read as 0 (convert_df()'s fill)
  q <- if (adj) ifelse(is.na(n_cov_ancova), 0, n_cov_ancova) else rep(0, len)
  rows <- which(has_known_type & !is.na(es_val) & is.na(se_val) &
                  orig_type %in% c("d", "g", "r", "z"))
  if (length(rows) == 0) return(list(res = res, rec = .user_no_se_empty()))
  work <- setdiff(rows, dom$out)
  var_cols <- grep("_(se|ci_lo|ci_up)$", names(res), value = TRUE)
  smd_rows <- work[orig_type[work] %in% c("d", "g")]
  cor_rows <- work[orig_type[work] %in% c("r", "z")]
  # a partial correlation (QB); a negative count is no count, and gives no SE
  part <- adj & q != 0
  set_cols <- function(res, src, idx) {
    for (v in intersect(.user_native_cols, names(src))) {
      if (!v %in% names(res)) res[[v]] <- rep(NA_real_, nrow(res))
      res[[v]][idx] <- src[[v]]
    }
    res
  }
  if (target %in% c("dw", "gw", "mdw")) {
    for (v in var_cols) res[[v]][work] <- NA_real_
  } else {
    # the paired mirrors of a d / g carry no variance of their own
    for (v in grep("^(dw|gw)_", var_cols, value = TRUE)) res[[v]][smd_rows] <- NA_real_
    if (length(smd_rows) > 0) {
      i <- smd_rows
      res <- set_cols(res, .user_smd_native(orig_type[i], es_val[i], n_exp[i], n_nexp[i],
                                            n_sample[i], adj, q[i], cov_outcome_r[i],
                                            smd_to_cor[i], smd_var[i]), i)
    }
    for (i in list(cor_rows[!part[cor_rows]], cor_rows[part[cor_rows]])) {
      if (!length(i)) next
      r_in <- ifelse(orig_type[i] %in% "z", tanh(es_val[i]), es_val[i])
      src <- if (all(part[i])) {
        .user_cor_partial(orig_type[i], es_val[i], n_exp[i], n_nexp[i], n_sample[i], q[i],
                          cor_to_smd[i], sd_iv[i], unit_increase_iv[i], unit_type[i])
      } else {
        # the pearson_r column (fisher_z reads tanh(z) through it) with the row's inputs
        suppressWarnings(suppressMessages(es_from_pearson_r(
          pearson_r = r_in, n_sample = n_sample[i], n_exp = n_exp[i], n_nexp = n_nexp[i],
          cor_to_smd = cor_to_smd[i], sd_iv = sd_iv[i], unit_increase_iv = unit_increase_iv[i],
          unit_type = unit_type[i])))
      }
      res <- set_cols(res, src, i)
    }
  }
  # Under z, an adjusted d or g without a usable cov_outcome_r: whether the biserial correlation of
  # its d exceeds 1 at its groups, read on the native column itself, called with a stand-in
  # correlation of 0 (the d and its biserial correlation do not depend on that correlation, only the
  # standard error does). Such a value gives no z whatever cov_outcome_r is added, so that cause is
  # said first and nothing is asked (bB-02 of the verification of 2026-11-27, the sister of cG-01: the
  # record asked for cov_outcome_r, which added gave no z)
  cor_out_any <- rep(FALSE, len)
  if (adj && identical(target, "z") && length(smd_rows)) {
    i <- smd_rows[!(is.finite(cov_outcome_r[smd_rows]) & abs(cov_outcome_r[smd_rows]) < 1)]
    if (length(i)) {
      # (the probe marks no note of the session: .user_smd_native() runs quiet, aB-04 of the
      # verification of 2026-11-28, lot 3 of 2.0.2)
      pr <- .user_smd_native(orig_type[i], es_val[i], n_exp[i], n_nexp[i], n_sample[i], adj, q[i],
                             rep(0, length(i)), smd_to_cor[i], smd_var[i])
      cor_out_any[i] <- .user_cor_out(pr, target)
    }
  }
  rec <- .user_no_se_record(res, rows, orig_type, target, blank, n_exp, n_nexp, n_sample,
                            suffix, q, cov_outcome_r, cor_to_smd, sd_iv, unit_increase_iv,
                            unit_type, dom, cor_out_any = cor_out_any)
  .user_no_se_warn(rec, suffix, target)
  list(res = res, rec = rec)
}

# The columns the native d / g / r routes return, copied onto a user row read as one of them
.user_native_cols <- as.vector(outer(c("d", "g", "r", "z", "logor"),
                                     c("", "_se", "_ci_lo", "_ci_up"), paste0))

# The record of the user routes (interface I-1 of the audit of 2026-11-07b, extended to every
# value by I-1 of the audit of 2026-11-15), 0 rows. `has_var`: the value has a usable
# standard error or interval (FALSE on the rows of Q6); `df`: the degrees of freedom the
# route read for the row (NA when none applies).
.user_no_se_empty <- function() {
  data.frame(row = integer(0), scope = character(0), type = character(0),
             blank = logical(0), estimate = logical(0), source = character(0),
             reason = character(0), needs = character(0), has_var = logical(0),
             df = numeric(0), ci_crit = numeric(0), stringsAsFactors = FALSE)
}

# The sample size of a correlation, as es_from_pearson_r() reads it: n_sample, else the two
# groups when both are above 0 (one group and n_sample give the other).
.user_cor_n <- function(n_exp, n_nexp, n_sample) {
  n_nexp <- ifelse(is.na(n_nexp) & !is.na(n_sample) & !is.na(n_exp), n_sample - n_exp, n_nexp)
  n_exp <- ifelse(is.na(n_exp) & !is.na(n_sample) & !is.na(n_nexp), n_sample - n_nexp, n_exp)
  .total_from_arms(n_sample, n_exp, n_nexp)
}

# A d or a g without a usable SE: the frame of the native column with the same inputs. Crude:
# cohen_d / hedges_g. Adjusted: cohen_d_adj, a g read as the d g / J(N - 2 - q); with sizes
# whose df is 1 or less J is undefined and the g gives no d, as on the hedges_g column (audit
# 2026-11-07b, kA-09; J = 1, the value read as it stands, only when no size is known, and the
# column then has no standard error anyway). The warnings of the native routes are left out:
# .user_no_se_warn() names the rows by cause.
.user_smd_native <- function(type, es, n_exp, n_nexp, n_sample, adj, q, cov_outcome_r,
                             smd_to_cor, smd_var) {
  # The messages of the native routes are left out, so their notes shown once per session must
  # not be marked here: the call runs quiet (.notify_once() marks no key then), and the state is
  # put back on exit. A user d whose biserial correlation exceeds 1 marked the note on the
  # biserial correlation without showing it, and a native row of the same run, or of the next
  # run, then had no note (aB-04 of the verification of 2026-11-28, lot 3 of 2.0.2).
  q_old <- get0("quiet", envir = .mcv_notices, inherits = FALSE, ifnotfound = NULL)
  assign("quiet", TRUE, envir = .mcv_notices)
  on.exit(if (is.null(q_old)) rm("quiet", envir = .mcv_notices) else
    assign("quiet", q_old, envir = .mcv_notices), add = TRUE)
  suppressWarnings(suppressMessages({
    if (!adj) {
      nd <- es_from_cohen_d(cohen_d = es, n_exp = n_exp, n_nexp = n_nexp, n_sample = n_sample,
                            smd_to_cor = smd_to_cor, smd_var = smd_var)
      ng <- es_from_hedges_g(hedges_g = es, n_exp = n_exp, n_nexp = n_nexp, n_sample = n_sample,
                             smd_to_cor = smd_to_cor, smd_var = smd_var)
      is_g <- type %in% "g"
      for (v in .user_native_cols) nd[[v]][is_g] <- ng[[v]][is_g]
      nd
    } else {
      ar <- .smd_native_arms(es, n_exp, n_nexp, n_sample)
      df <- ar$n_exp + ar$n_nexp - 2 - q
      J <- .d_j(df)
      J <- ifelse(is.na(df), 1, J)
      d_in <- ifelse(type %in% "g", es / J, es)
      es_from_cohen_d_adj(cohen_d_adj = d_in, n_cov_ancova = q, cov_outcome_r = cov_outcome_r,
                          n_exp = n_exp, n_nexp = n_nexp, n_sample = n_sample,
                          smd_to_cor = smd_to_cor, smd_var = smd_var)
    }
  }))
}

# An adjusted r or z without a usable SE, with n_cov_ancova = q above 0: a partial
# correlation (QB of 2026-11-07, kA-06). Its Fisher z has the variance 1/(N - 3 - q) (van
# Aert & Goos 2023), none when N <= 3 or N - 3 - q <= 0. On the r scale its standard error is
# (1 - r^2)/sqrt(N - q - 2), eq. 5 of the same paper and the native rp column
# (es_from_linreg_t()), not the delta image (1 - r^2)/sqrt(N - 3 - q) of the z, which was 3.3%
# larger at N = 20, q = 2 (maintainer's answer QJ1 = A of 2026-11-16, audit jA-07). The value
# is converted as a user r entered with that standard error (the "r" branch of
# .dispatch_user_conversion(): d, g and log OR, which inherit it, the d of cor_to_smd =
# "mathur" on the variance of z, C-01 of 2026-11-02), then its z, the z interval and the
# back-transformed r interval are those of 1/sqrt(N - 3 - q), as es_from_linreg_t() builds
# them. A z entered gives the same r as tanh(z) entered as r.
.user_cor_partial <- function(type, es, n_exp, n_nexp, n_sample, q, cor_to_smd, sd_iv,
                              unit_increase_iv, unit_type) {
  n <- .user_cor_n(n_exp, n_nexp, n_sample)
  ok <- !is.na(n) & n > 3 & q > 0 & n - 3 - q > 0
  z_se <- ifelse(ok, 1 / sqrt(ifelse(ok, n - 3 - q, 1)), NA_real_)
  r_in <- ifelse(type %in% "z", tanh(es), es)
  edge <- !is.na(r_in) & abs(r_in) >= 1
  r_se <- ifelse(ok & !edge, (1 - r_in^2) / sqrt(ifelse(ok, n - q - 2, 1)), NA_real_)
  fr <- .dispatch_user_conversion(
    original_type = "r", es_val = r_in, se_val = r_se,
    n_exp = n_exp, n_nexp = n_nexp, n_sample = n_sample,
    n_cases = NA_real_, n_controls = NA_real_, baseline_risk = NA_real_,
    small_margin_prop = NA_real_, or_to_rr = "metaumbrella_cases", or_to_cor = "bonett",
    smd_to_cor = "viechtbauer", cor_to_smd = cor_to_smd, rr_to_or = "metaumbrella",
    sd_iv = sd_iv, unit_increase_iv = unit_increase_iv, unit_type = unit_type,
    var_z = z_se^2)
  z <- ifelse(edge, NA_real_, ifelse(type %in% "z", es, atanh(ifelse(edge, 0, r_in))))
  z_se[edge] <- NA_real_
  fr$z <- z
  fr$z_se <- z_se
  fr$z_ci_lo <- z - qnorm(.975) * z_se
  fr$z_ci_up <- z + qnorm(.975) * z_se
  fr$r_ci_lo <- tanh(fr$z_ci_lo)
  fr$r_ci_up <- tanh(fr$z_ci_up)
  out <- as.data.frame(matrix(NA_real_, nrow = length(es), ncol = length(.user_native_cols),
                              dimnames = list(NULL, .user_native_cols)))
  for (v in intersect(.user_native_cols, names(fr))) out[[v]] <- fr[[v]]
  out
}

# One line per row of .user_no_se() (interface I-1): `estimate` reads the frame the route
# returns, on the column summary() reads for the measure requested (under dw and gw the d / g
# columns, which .user_within_mirror() sets to dw / gw). The cause of a missing estimate is
# the first that applies: the range of the measure, a correlation of +-1, a within-group
# measure, a measure the type does not reach (the d / g / r / z of the native columns reach
# d, g, r, z and the log OR only), then the inputs of the native column.
.user_no_se_record <- function(res, rows, orig_type, target, blank, n_exp, n_nexp, n_sample,
                               suffix, q, cov_outcome_r, cor_to_smd, sd_iv, unit_increase_iv,
                               unit_type, dom, cor_out_any = NULL) {
  ty <- orig_type[rows]
  # (see .user_no_se(): an adjusted d or g whose biserial correlation exceeds 1 whatever
  # cov_outcome_r, under z)
  c_out <- if (is.null(cor_out_any)) rep(FALSE, length(rows)) else cor_out_any[rows] %in% TRUE
  est <- .user_frame_estimate(res, target)[rows]
  adj <- identical(suffix, "adj")
  smd <- ty %in% c("d", "g")
  qq <- q[rows]
  # d / g: the arms of the native column (.smd_native_arms()), and whether sizes were given
  # but are impossible (an arm derived as n_sample - n_exp of 0 or less)
  ne <- n_exp[rows]; nn <- n_nexp[rows]; ns <- n_sample[rows]
  fa <- .fill_arms(ne, nn, ns)
  ar <- .smd_native_arms(fa$n_exp, ne, nn, ns)
  arms_ok <- !is.na(ar$n_exp) & !is.na(ar$n_nexp)
  arms_bad <- !arms_ok & !is.na(fa$n_exp) & !is.na(fa$n_nexp)
  df <- ar$n_exp + ar$n_nexp - 2 - qq
  cov <- cov_outcome_r[rows]
  cov_ok <- is.finite(cov) & abs(cov) < 1
  g_in <- ty %in% "g" | target == "g"
  # r / z: the n of the pearson_r column, and the Mathur inputs a d needs
  n_c <- .user_cor_n(ne, nn, ns)
  part <- adj & qq != 0
  m_need <- if (target %in% c("d", "g", "logor")) {
    .user_mathur_needs(cor_to_smd[rows], unit_increase_iv[rows], sd_iv[rows], unit_type[rows])
  } else rep("", length(rows))
  size_need <- ifelse(smd, ifelse(!is.na(ne) & is.na(nn), "n_nexp",
                                  ifelse(is.na(ne) & !is.na(nn), "n_exp", "n_exp + n_nexp")),
                      "n_sample")
  # (Hedges' correction on 1 df or less holds whatever cov_outcome_r is, so it is said before a
  # missing cov_outcome_r, as a model without residual df is: cG-01 of the verification of
  # 2026-11-26, the record asked for cov_outcome_r, which added gave no g)
  # (a biserial correlation above 1 under z holds whatever cov_outcome_r is, as it does with one:
  # said before a missing cov_outcome_r, bB-02 of the verification of 2026-11-27)
  reason_smd <- ifelse(!arms_ok, ifelse(arms_bad, "other", "no_sizes"),
                ifelse(adj & (qq < 0 | df <= 0), "no_residual_df",
                ifelse(g_in & df <= 1, "df_le_1",
                ifelse(adj & !cov_ok & c_out, "cor_out_of_range",
                ifelse(adj & !cov_ok, "no_cov_outcome_r", "other")))))
  reason_cor <- ifelse(!is.finite(n_c), "no_sizes",
                ifelse(n_c <= 3, "small_n",
                ifelse(part & (qq < 0 | n_c - 3 - qq <= 0), "no_residual_df",
                ifelse(nzchar(m_need), "mathur_inputs", "other"))))
  # (the tests on the measure are vectors: ifelse() takes the length of its test)
  within <- rep(target %in% c("dw", "gw", "mdw"), length(rows))
  reach <- rep(target %in% c("d", "g", "r", "z", "logor"), length(rows))
  # A type that never gives the measure is "unreachable" whatever its variance, as for a value
  # with its standard error (.user_type_gives): under dw, gw and mdw a g, r or z without SE was
  # "within_measure" (C4's handoff H-C4-1 of the audit of 2026-11-15). A d under dw, a g under
  # gw stay "within_measure": the study's own standard error gives the estimate.
  gives <- .user_type_gives_target(ty, target)
  reason <- ifelse(rows %in% dom$out, "out_of_domain",
            ifelse(rows %in% dom$edge, "cor_edge",
            ifelse(within & gives, "within_measure",
            ifelse(within | !reach, "unreachable",
            ifelse(smd, reason_smd, reason_cor)))))
  # a biserial correlation outside -1 to 1 has no z (see .user_cor_out())
  reason <- ifelse(reason == "other" & .user_cor_out(res, target)[rows], "cor_out_of_range", reason)
  needs <- ifelse(reason == "no_sizes",
                  .user_join_needs(size_need,
                                   ifelse(smd, ifelse(adj & !cov_ok, "cov_outcome_r", ""), m_need)),
           ifelse(reason == "no_cov_outcome_r", "cov_outcome_r",
           ifelse(reason == "mathur_inputs", m_need,
           ifelse(reason == "within_measure", paste0("user_se_", suffix), NA_character_))))
  src <- ifelse(smd, ifelse(adj, "group_sizes_cov", "group_sizes"),
                ifelse(part & qq > 0, "n_sample_partial", "n_sample"))
  # the df the route read: of the model for a d or g, of the z of a partial correlation
  df_read <- ifelse(smd, df, ifelse(part, n_c - 3 - qq, NA_real_))
  data.frame(row = as.integer(rows), scope = if (adj) "adjusted" else "crude",
             type = ty, blank = blank[rows], estimate = est,
             source = ifelse(est, src, NA_character_),
             reason = ifelse(est, NA_character_, reason),
             needs = ifelse(est, NA_character_, needs), has_var = FALSE,
             df = as.numeric(df_read), stringsAsFactors = FALSE)
}

# The record of a user route (interface I-1 of the audit of 2026-11-15): one line per value
# entered (a value, or an interval it is read from), with or without a standard error, saying
# whether the frame gives the measure requested and otherwise why not, in the order the route
# decides: the label (unread, another measure of the package, an empty label the measure
# requested cannot read, an analysis scale the value is not on), the range of the measure, a
# correlation of +-1, a type that never gives the measure (.user_type_gives), a 2x2 table the
# reconstruction refused (`fit_ref`, the records of the refusals the route's calls signalled),
# no usable standard error or interval, then what the branch of .dispatch_user_conversion()
# said (`why`). The values without a usable SE that Q6 reads (d, g, r, z) take the line of
# .user_no_se_record() (`q6`). `refused`: the rows each refusal of the passthrough took out.
# convert_df() then sets the scopes it does not read and the rows of an unreadable formula
# cell (.user_no_se_table()). The guidance, the input note and the CI-width check read this
# record: none restates the route's conditions.
.user_record <- function(res, target, suffix, typ, orig_type, has_known_type, entered, has_var,
                         se_entered, refused, dom, why, fit_ref, q6, ci_crit = NULL,
                         br_entered = NULL, se_from_p = NULL) {
  rows <- which(entered)
  if (!length(rows)) return(.user_no_se_empty())
  len <- length(entered)
  # A baseline risk entered and read as missing by the conversion (1 or more, or below 0, as
  # .baseline_risk_or_na() reads it) is not a missing baseline risk: the guidance asked for the
  # column the row had (fA-03 of the verification of 2026-11-22, the sister of the native routes)
  if (!is.null(br_entered)) {
    br_e <- suppressWarnings(as.numeric(rep_len(br_entered, len)))
    unread <- why$reason %in% "no_baseline_risk" & is.finite(br_e) & is.na(.baseline_risk_or_na(br_e))
    why$reason[unread] <- "baseline_risk_out_of_range"
    why$needs[unread] <- NA_character_
  }
  est <- .user_frame_estimate(res, target)
  reason <- rep(NA_character_, len)
  needs <- rep(NA_character_, len)
  say <- function(sel, why_txt, need = NA_character_) {
    sel <- seq_len(len) %in% which(sel) & is.na(reason)
    reason[sel] <<- rep_len(why_txt, len)[sel]
    needs[sel] <<- rep_len(need, len)[sel]
  }
  at <- function(idx) seq_len(len) %in% idx
  lab_col <- paste0("user_es_original_measure_", suffix)
  say(at(refused$label_unknown), "label_unknown")
  say(at(refused$other_measure), "other_measure")
  # (a value without a standard error needs one too: both are asked at once, eB-02 of the
  # verification of 2026-11-23)
  say(at(refused$label_blank), "label_blank_refused",
      ifelse(has_var, lab_col, paste0(lab_col, " + user_se_", suffix)))
  say(at(refused$scale), "scale_blocked")
  say(at(dom$out), "out_of_domain")
  say(at(dom$edge), "cor_edge")
  say(has_known_type & !.user_type_gives_target(orig_type, target), "unreachable")
  # the 2x2 table behind the ratio converted into the measure requested (interface I-2)
  conv_dir <- if (target == "logrr") "or_to_rr" else if (target == "logor") "rr_to_or" else NA
  if (is.data.frame(fit_ref) && nrow(fit_ref) && !is.na(conv_dir)) {
    fr <- fit_ref[fit_ref$direction %in% conv_dir, , drop = FALSE]
    # the column that identifies the table, as the refusal says (R/internal_or_rr_fit.R): a
    # group size beside the margins, a margin beside the group sizes (or_to_rr =
    # "metaumbrella_exp"); none for a table that no value gives back
    fix <- ifelse(fr$cause %in% "none", NA_character_,
                  ifelse(fr$direction == "or_to_rr" & fr$method %in% "metaumbrella_exp", "n_cases", "n_exp"))
    for (k in seq_len(nrow(fr))) say(at(fr$row[k]), paste0("table_", fr$cause[k]), fix[k])
  }
  # A cause that holds whatever the standard error, read on the value and its baseline risk by the
  # branch (.user_why_binary()): a risk of the exposed group outside 0 to 1, the NNT of a null
  # effect, a baseline risk read as missing. The record said "no_se" first, and the guidance
  # asked for a standard error that, added, gave nothing (fA-06 of the verification of
  # 2026-11-22, the sister of gD-03). The bound of an interval under rr_to_or = "grant" depends on
  # the standard error and stays after it. A model without residual degrees of freedom, and a
  # Hedges' correction on 1 degree of freedom or less (of two groups, or of one group), read the
  # sizes and the covariate count, never the standard error: the record of an md without one asked
  # for it, and added it gave nothing (dB-02 of the verification of 2026-11-25).
  sure <- why$reason %in% c("exposed_risk_out_of_range", "null_effect_nnt", "baseline_risk_out_of_range",
                            "no_residual_df", "df_le_1", "within_df_le_1")
  say(sure, why$reason, why$needs)
  # A conversion that reads a column the row does not give (a baseline risk, the margins of the
  # 2x2 table, a sample size, the sizes of the two groups, the correlation of an adjusted mean
  # difference with its covariate) needs it whatever the standard error: a value without one is
  # asked for both at once, as the native route of the same value is (eB-02 of the verification
  # of 2026-11-23: the record asked the standard error alone, and added it gave nothing). Margins
  # that leave a group empty are lifted by no column: that cause is said first, as above.
  conv_need <- !has_var & why$reason %in% c("no_baseline_risk", "no_margins", "no_sizes", "no_arms",
                                            "no_cov_outcome_r")
  lifted <- conv_need & !is.na(why$needs) & nzchar(why$needs)
  say(conv_need & !lifted, why$reason, why$needs)
  say(lifted, "no_se", paste0("user_se_", suffix, " + ", why$needs))
  say(!has_var, "no_se", paste0("user_se_", suffix))
  say(!is.na(why$reason), why$reason, why$needs)
  say(.user_cor_out(res, target), "cor_out_of_range")
  say(rep(TRUE, len), "other")
  type <- ifelse(typ$blank %in% TRUE, target, typ$type)
  out <- data.frame(row = as.integer(rows), scope = if (identical(suffix, "adj")) "adjusted" else "crude",
                    type = type[rows], blank = typ$blank[rows] %in% TRUE, estimate = est[rows],
                    source = ifelse(est[rows] & has_var[rows],
                                    ifelse(se_entered[rows], "entered_se",
                                           ifelse(rows %in% which(se_from_p %in% TRUE), "entered_pval", "entered_ci")),
                                    NA_character_),
                    reason = ifelse(est[rows], NA_character_, reason[rows]),
                    needs = ifelse(est[rows], NA_character_, needs[rows]),
                    has_var = has_var[rows], df = as.numeric(why$df[rows]), stringsAsFactors = FALSE)
  # the values Q6 reads keep the line of their own record
  if (is.data.frame(q6) && nrow(q6)) {
    k <- match(q6$row, out$row)
    out[k[!is.na(k)], ] <- q6[!is.na(k), names(out), drop = FALSE]
  }
  # the quantile of the interval the route built for the measure requested (.user_ci_crit(),
  # interface I-A6), on the lines with an estimate
  out$ci_crit <- if (is.null(ci_crit)) NA_real_ else
    ifelse(out$estimate %in% TRUE, as.numeric(ci_crit)[out$row], NA_real_)
  rownames(out) <- NULL
  out
}

# A value without a usable standard error or interval whose cause reads the sizes (Hedges'
# correction on 1 df or less, a correlation of n_sample 3 or less, a model without residual df):
# the standard error the study reports can still give the estimate (a g under g keeps its value,
# an r with its standard error needs no n_sample above 3, an adjusted r with one reads n_sample -
# 2 - n_cov_ancova and not n_sample - 3 - n_cov_ancova), and `needs` then names it, as it names
# the columns of a missing size (cB-01 of the verification of 2026-11-26: needs was NA and the
# guidance said only "check the group sizes"). Read on the route itself, called again on those
# rows with a standard error (`probe(k)`, the rows of the record, returns the route's frame), never
# on a copy of its conditions. The call changes no state of the session and says nothing
# (.guidance_quietly()). The probe's values all carry a standard error, so it asks no probe itself:
# only finite values are probed (`es`, the values of the route, one per row of its input). An
# infinite value had an infinite stand-in standard error, which the route reads as missing, so the
# probe's line had no variance either and the probe called itself again until R's evaluation limit
# stopped it (bB-01 of the verification of 2026-11-27: 209 levels, 3.4 s). An infinite value gives
# no estimate whatever its standard error, so there is nothing to probe on it.
.user_se_lifts <- function(rec, suffix, target, probe, es = NULL) {
  fin <- if (is.null(es)) rep(TRUE, nrow(rec)) else is.finite(suppressWarnings(as.numeric(es)))[rec$row]
  k <- which(!rec$estimate %in% TRUE & !rec$has_var %in% TRUE & is.na(rec$needs) & fin %in% TRUE &
               rec$reason %in% c("df_le_1", "within_df_le_1", "small_n", "no_residual_df"))
  if (!length(k)) return(rec)
  got <- .guidance_quietly(probe(rec$row[k]), sub("^log(or|rr|irr|hr)$", "\\1", target))
  r2 <- if (is.data.frame(got)) attr(got, "user_no_se") else NULL
  if (!is.data.frame(r2) || !nrow(r2)) return(rec)
  lift <- r2$estimate[match(seq_along(k), r2$row)] %in% TRUE
  rec$needs[k[lift]] <- paste0("user_se_", suffix)
  rec
}

# The record of a value on a row whose group is larger than n_sample (tB-03, .arm_above_total()):
# the route empties the row, and its line says why, whatever the branch the value went through
# (a value without a standard error included, whose line comes from .user_no_se())
.user_record_arm_above_total <- function(rec, big) {
  k <- rec$row %in% which(big %in% TRUE)
  if (!any(k)) return(rec)
  rec$estimate[k] <- FALSE
  rec$source[k] <- NA_character_
  rec$reason[k] <- "arm_above_total"
  rec$needs[k] <- NA_character_
  if ("ci_crit" %in% names(rec)) rec$ci_crit[k] <- NA_real_
  rec
}

# The standard error a value is probed with (.user_se_lifts()): a tenth of the value, at least 0.1
.user_stand_in_se <- function(es) 0.1 * pmax(1, abs(es), na.rm = TRUE)

# The reasons a branch set on its frame (.user_why()), copied onto the rows `idx` of the route
.user_keep_why <- function(why, converted, idx) {
  for (nm in c("reason", "needs", "df")) {
    v <- attr(converted, paste0("user_", nm))
    if (!is.null(v)) why[[nm]][idx] <- v
  }
  why
}

# A refusal of the 2x2 reconstruction behind a ratio (interface I-2 of the audit of
# 2026-11-15: an mcv_row_warning whose record has kind "or_rr_fit"), kept for the record of a
# user route. The condition is left to go on, to convert_df() or to the caller.
.user_keep_fit_refusal <- function(fit_ref, w) {
  rec <- w$record
  if (is.data.frame(rec) && nrow(rec) && all(c("kind", "row", "direction", "method", "cause") %in% names(rec)) &&
      all(rec$kind %in% "or_rr_fit")) {
    fit_ref <- rbind(fit_ref, rec[, c("row", "direction", "method", "cause"), drop = FALSE])
  }
  fit_ref
}

# Under measure = "z", the rows whose frame holds a correlation outside -1 to 1 and no z: the
# biserial correlation of a large d under smd_to_cor = "viechtbauer" (see es_from_cohen_d()),
# which has no Fisher's z. Read on the frame the route returned.
.user_cor_out <- function(res, target) {
  n <- nrow(res)
  if (!identical(target, "z") || !"r" %in% names(res)) return(rep(FALSE, n))
  z <- if ("z" %in% names(res)) res$z else rep(NA_real_, n)
  is.finite(res$r) & abs(res$r) >= 1 & is.na(z)
}

# Whether the frame of a user route gives the measure requested, read as summary() reads it
# (.extract_es(): under dw and gw the d / g columns), an estimate and a standard error both
# finite. One value per row of the frame.
.user_frame_estimate <- function(res, target) {
  v <- suppressWarnings(.extract_es(res, target, exp = FALSE))
  is.finite(suppressWarnings(as.numeric(v$value))) & is.finite(suppressWarnings(as.numeric(v$se_value)))
}

# One warning per cause for the values of .user_no_se() without an estimate (audit
# 2026-11-07b, kA-05: the warning said "needs 'cov_outcome_r'" whatever the cause). Not for
# a missing size, a measure the type does not reach, the range of the measure or a
# correlation of +-1: no row leaves the pool there that had an estimate with a standard
# error, and the guidance, or the warnings of .user_domain_rows(), say what is missing.
.user_no_se_warn <- function(rec, suffix, target) {
  if (!nrow(rec)) return(invisible(NULL))
  lead <- function(k, what) paste0(k, " user_es_", suffix, " row(s) entered as ", what,
                                   " with neither a standard error nor a usable interval ",
                                   "give no estimate")
  smd <- rec$type %in% c("d", "g")
  say <- function(i, what, why) {
    if (any(i)) warning(paste0(lead(sum(i), what), why), call. = FALSE)
  }
  # a d typed under dw, a g under gw: the types that reach them with the study's own SE
  say(rec$reason %in% "within_measure" &
        ((rec$type %in% "d" & target == "dw") | (rec$type %in% "g" & target == "gw")),
      "a d or a g", paste0(
        " under measure = '", target, "': a within-group effect has no standard error ",
        "that the group sizes alone can give. A within-group d or g reported by the study ",
        "goes in 'paired_d_exp' or 'paired_g_exp', with 'paired_d_type'."))
  say(rec$reason %in% "no_cov_outcome_r", "a d or a g", paste0(
    ": the standard error of an adjusted d computed from the group sizes needs ",
    "'cov_outcome_r' (a correlation strictly between -1 and 1), as for 'cohen_d_adj'."))
  say(rec$reason %in% "no_residual_df" & smd, "a d or a g", paste0(
    ": 'n_cov_ancova' is negative or leaves no residual degrees of freedom (n_exp + n_nexp ",
    "- 2 - n_cov_ancova is 0 or less), as for 'cohen_d_adj'."))
  say(rec$reason %in% "no_residual_df" & !smd, "an r or a z", paste0(
    ": 'n_cov_ancova' is negative or leaves no degrees of freedom for the variance of a ",
    "partial correlation (n_sample - 3 - n_cov_ancova is 0 or less)."))
  # (the adjusted scope reads the value as 'cohen_d_adj', cB-04 of the verification of 2026-11-26)
  # The measure is named as convert_df() received it, never its log ('or', not 'logor': bB-04 of
  # the verification of 2026-11-27, the rule of eB-06 that the guidance of the same row follows)
  m_lab <- .guidance_measure_label(target)
  say(rec$reason %in% "df_le_1", "a d or a g", paste0(
    " under measure = '", m_lab, "': Hedges' correction is undefined when the degrees of ",
    "freedom (n_exp + n_nexp - 2", if (identical(suffix, "adj")) " - n_cov_ancova" else "",
    ") are 1 or less, as ", if (identical(suffix, "adj")) "for 'cohen_d_adj'." else
      "on the 'cohen_d' and 'hedges_g' columns."))
  say(rec$reason %in% "small_n", "an r or a z", paste0(
    ": the standard error of a correlation needs n_sample above 3, as for 'pearson_r'."))
  say(rec$reason %in% "mathur_inputs", "an r or a z", paste0(
    " under measure = '", m_lab, "' with cor_to_smd = 'mathur', which needs ",
    "'unit_increase_iv' and, unless unit_type = 'sd', 'sd_iv', as for 'pearson_r'."))
  invisible(NULL)
}

# convert_df(): the records of the two user routes in one frame, attr(, "user_no_se") of the
# metaConvert object (interface I-1 of the audit of 2026-11-07b), after the rows whose
# formula-option cell is unreadable have been blanked (such a row has no estimate, whatever
# the route computed: reason "method_cell"). `in_pool`: per scope, whether the measure reads
# that user route (the adjusted one is not in the hierarchy of dw, gw, mdw, prop, ...).
# Since the audit of 2026-11-15 (interface I-1) every value of both scopes is recorded: in a
# scope the measure does not read, the line says so, reason "scope_not_read" (the adjusted
# scope under dw, gw, mdw, prop, alpha, omega, icc, rp, zp), or "no_user_route" when the
# measure reads no user value at all (sem): no estimate there, whatever the route computed.
.user_no_se_table <- function(frames, in_pool, bad_row) {
  none_read <- !any(vapply(in_pool, isTRUE, logical(1)))
  parts <- lapply(names(frames), function(sc) {
    rec <- attr(frames[[sc]], "user_no_se")
    if (is.null(rec) || !nrow(rec)) return(NULL)
    for (nm in setdiff(names(.user_no_se_empty()), names(rec))) {
      rec[[nm]] <- if (nm == "has_var") FALSE else NA_real_
    }
    off <- if (isTRUE(in_pool[[sc]])) rep(FALSE, nrow(rec)) else rep(TRUE, nrow(rec))
    bad <- !off & bad_row[rec$row] %in% TRUE
    hit <- off | bad
    rec$estimate[hit] <- FALSE
    rec$source[hit] <- NA_character_
    rec$needs[hit] <- NA_character_
    rec$ci_crit[hit] <- NA_real_
    rec$reason[bad] <- "method_cell"
    rec$reason[off] <- if (none_read) "no_user_route" else "scope_not_read"
    rec[names(.user_no_se_empty())]
  })
  out <- do.call(rbind, c(list(.user_no_se_empty()), parts))
  rownames(out) <- NULL
  out
}

# convert_df(): the input note of each line of the record (interface I-1), "" for none. On a
# value given a standard error the note says where it comes from (the source the route used:
# the 'cohen_d' column for a d, 'hedges_g' for a g, kB-07, 'cohen_d_adj', 'pearson_r', a
# partial correlation, QB); on a value without one, for a cause a column can name, why it
# gives no effect size (kM-03). Nothing for a within-group measure (the within-group note and
# the guidance say it), a measure the type does not reach, the range of the measure, a
# correlation of +-1 or an unreadable formula cell (their own messages say it). `x` is the
# data the routes read. The note opens on the quoted column, which summary() routes to its
# scope, and holds no "; " (the flags are merged on it).
.user_no_se_notes <- function(rec, x) {
  if (!nrow(rec)) return(character(0))
  num <- function(nm) {
    if (nm %in% names(x)) suppressWarnings(as.numeric(x[[nm]][rec$row])) else rep(NA_real_, nrow(rec))
  }
  # the sizes as the user routes read them: a group of 0 or fewer is missing (.size_or_na(), at the
  # top of es_from_user_crude() / _adj()), so that the note says how the route read the groups
  # (broad audit of 59f8bb0, hB-04 case d: n_exp = 0 and n_sample = 85 under correct_inputs = FALSE
  # were two groups of 42.5, and the note said "the missing group taken as n_sample minus the other")
  ne <- .size_or_na(num("n_exp")); nn <- .size_or_na(num("n_nexp")); ns <- .size_or_na(num("n_sample"))
  q <- num("n_cov_ancova"); q[is.na(q)] <- 0
  cr <- num("cov_outcome_r")
  fa <- .fill_arms(ne, nn, ns)
  N <- fa$n_exp + fa$n_nexp
  n_c <- .user_cor_n(ne, nn, ns)
  adj <- rec$scope == "adjusted"
  ucol <- ifelse(adj, "user_es_adj", "user_es_crude")
  lab <- ifelse(rec$blank %in% TRUE, sprintf("with no type entered, read as '%s',", rec$type),
                sprintf("entered as '%s'", rec$type))
  head <- sprintf("[INFO] '%s' %s has neither a usable standard error nor a usable confidence interval",
                  ucol, lab)
  own <- " - supply the study's own standard error or interval if it reports one"
  g <- rec$type %in% "g"
  # where the group sizes come from
  how <- ifelse(!is.na(ne) & !is.na(nn), "",
         ifelse(!is.na(ne) | !is.na(nn), ", the missing group taken as n_sample minus the other",
                ", read from n_sample as two groups of n_sample / 2"))
  n_txt <- ifelse(!is.na(ns), "n_sample", "n_sample (n_exp + n_nexp)")
  # The formula printed is that of smd_var = "borenstein", the default, read on the row's own
  # option (a column of the data, or the argument): under "hedges_olkin" the SE given is another
  # one, and the note printed the borenstein formula beside it (broad audit of 59f8bb0, hB-11).
  # It then names the column only.
  sv <- if ("smd_var" %in% names(x)) .fold_option(x$smd_var[rec$row]) else rep(NA_character_, nrow(rec))
  bor <- is.na(sv) | sv %in% "borenstein"
  src_txt <- ifelse(rec$source %in% "group_sizes", paste0(
    ": SE computed from the group sizes, assuming two independent groups", how,
    ifelse(g, ", as for 'hedges_g'",
           ifelse(bor, " (sqrt(1/n_exp + 1/n_nexp + d^2/(2N)), as for 'cohen_d')", ", as for 'cohen_d'"))),
    ifelse(rec$source %in% "group_sizes_cov", paste0(
      ": SE computed from the group sizes and 'cov_outcome_r', assuming two independent groups", how,
      ifelse(g, paste0(", as for 'cohen_d_adj' with the g divided by Hedges' correction on ",
                       "n_exp + n_nexp - 2 - n_cov_ancova"),
             ifelse(bor, " (sqrt((1 - R^2)(1/n_exp + 1/n_nexp) + d^2/(2N)), as for 'cohen_d_adj')",
                    ", as for 'cohen_d_adj'"))),
    ifelse(rec$source %in% "n_sample", paste0(
      ": SE computed from ", n_txt, ", as for a Pearson correlation entered in 'pearson_r' ",
      "((1 - r^2)/sqrt(n - 1) for r, 1/sqrt(n - 3) for z)"),
    ifelse(rec$source %in% "n_sample_partial", paste0(
      ": SE computed from ", n_txt, " and 'n_cov_ancova', as for a partial correlation ",
      "((1 - r^2)/sqrt(n - 2 - n_cov_ancova) for r, 1/sqrt(n - 3 - n_cov_ancova) for its ",
      "Fisher's z)"), ""))))
  none <- ", so it gives no effect size: "
  # (an md without its standard error has the cause of its model too, said before its standard
  # error since dB-02 of the verification of 2026-11-25: its model is that of 'ancova_md')
  smd <- rec$type %in% c("d", "g", "md")
  as_for <- ifelse(rec$type %in% "md", ", as for 'ancova_md'", ", as for 'cohen_d_adj'")
  # (the df of an md is that its branch read, rec$df: its groups are not drawn from n_sample alone)
  df_smd <- ifelse(rec$type %in% "md" & is.finite(rec$df), rec$df, N - 2 - ifelse(adj, q, 0))
  why <- ifelse(rec$reason %in% "no_cov_outcome_r", paste0(
    none, "the standard error of an adjusted d computed from the group sizes needs ",
    ifelse(is.na(cr), "'cov_outcome_r'",
           sprintf("a 'cov_outcome_r' strictly between -1 and 1 (it is %g)", cr)),
    ", as for 'cohen_d_adj' - supply it, or the study's own standard error or interval"),
    ifelse(rec$reason %in% "no_residual_df", paste0(
      none, ifelse(q < 0, sprintf("'n_cov_ancova' = %g is not a number of covariates", q),
             ifelse(smd, sprintf(paste0("'n_cov_ancova' = %g leaves no residual degrees of freedom ",
                                        "(n_exp + n_nexp - 2 - n_cov_ancova = %g)"), q, df_smd),
                    sprintf(paste0("'n_cov_ancova' = %g leaves no degrees of freedom for the variance ",
                                   "of a partial correlation (n_sample - 3 - n_cov_ancova = %g)"),
                            q, n_c - 3 - q))),
      ifelse(smd, as_for, "")),
    # (an adjusted value is read as its native column, 'ancova_md' for an md, 'cohen_d_adj' for a
    # d or a g, whose df carry n_cov_ancova: cB-04 of the verification of 2026-11-26, the note
    # named the crude columns, which do not read it)
    ifelse(rec$reason %in% "df_le_1", paste0(
      none, sprintf("Hedges' correction is undefined when %s is 1 or less (here %g)",
                    ifelse(adj, "n_exp + n_nexp - 2 - n_cov_ancova", "n_exp + n_nexp - 2"),
                    df_smd),
      ifelse(adj, as_for, ", as on the 'cohen_d' and 'hedges_g' columns")),
    ifelse(rec$reason %in% "small_n", paste0(
      none, sprintf("the standard error of a correlation needs n_sample above 3 (here %g), ", n_c),
      "as for 'pearson_r'"),
    ifelse(rec$reason %in% "mathur_inputs", paste0(
      " under cor_to_smd = 'mathur'", none, "the d of a correlation needs ",
      gsub(" + ", "' and '", paste0("'", rec$needs, "'"), fixed = TRUE),
      ", as for 'pearson_r' - supply ",
      ifelse(grepl("+", rec$needs, fixed = TRUE), "them", "it")), "")))))
  q6 <- ifelse(rec$estimate %in% TRUE & nzchar(src_txt), paste0(head, src_txt, own),
               ifelse(nzchar(why), paste0(head, why), ""))
  # A value with a usable standard error or interval (has_var, interface I-1 of the audit of
  # 2026-11-15) has its own note; an earlier record without the column is read as Q6's.
  has_var <- if ("has_var" %in% names(rec)) rec$has_var %in% TRUE else rep(FALSE, nrow(rec))
  ifelse(has_var, .user_value_notes(rec, x), q6)
}

# convert_df(): the input note of a value entered with a usable standard error or interval
# that gives no effect size, for a cause the row's own columns can lift (audit 2026-11-15,
# I-1 and jA-04: an adjusted d with its SE beside a covariate count that leaves no residual
# df lost its estimate with no word in the flags). The degrees of freedom printed are those
# the route read (rec$df). "" for any other line. Same form as the notes of Q6: the quoted
# column first, no "; ".
.user_value_notes <- function(rec, x) {
  if (!nrow(rec)) return(character(0))
  num <- function(nm) {
    if (nm %in% names(x)) suppressWarnings(as.numeric(x[[nm]][rec$row])) else rep(NA_real_, nrow(rec))
  }
  txt_col <- function(nm) {
    if (nm %in% names(x)) as.character(x[[nm]][rec$row]) else rep(NA_character_, nrow(rec))
  }
  q <- num("n_cov_ancova"); q[is.na(q)] <- 0
  # (the sizes as the routes read them, a group of 0 or fewer missing: see .user_no_se_notes())
  n_c <- .user_cor_n(.size_or_na(num("n_exp")), .size_or_na(num("n_nexp")), .size_or_na(num("n_sample")))
  adj <- rec$scope == "adjusted"
  ucol <- ifelse(adj, "user_es_adj", "user_es_crude")
  lab <- ifelse(rec$blank %in% TRUE, sprintf("with no type entered, read as '%s',", rec$type),
                sprintf("entered as '%s'", rec$type))
  head <- sprintf("[INFO] '%s' %s has a usable standard error or interval but gives no effect size: ",
                  ucol, lab)
  r <- ifelse(is.na(rec$reason), "", rec$reason)
  smd <- rec$type %in% c("d", "g", "md", "dw", "gw")
  # the native column an adjusted value is read as: an md as 'ancova_md' (hB-10), a d or a g
  # as 'cohen_d_adj'
  as_for <- ifelse(rec$type %in% "md", "'ancova_md'", "'cohen_d_adj'")
  cr <- num("cov_outcome_r")
  # the ratio entered and the one the 2x2 table would have given
  is_or <- rec$type %in% c("or", "logor")
  ratio <- ifelse(is_or, "odds ratio", "risk ratio")
  other <- ifelse(is_or, "risk ratio", "odds ratio")
  meth <- ifelse(is_or, txt_col("or_to_rr"), txt_col("rr_to_or"))
  opt <- ifelse(is_or, sprintf("or_to_rr = '%s'", meth), sprintf("rr_to_or = '%s'", meth))
  not_from <- sprintf(", so no %s is derived from it (%s)", other, opt)
  # the margins the table is searched with, as the refusal names them
  margins <- ifelse(is_or & meth %in% "metaumbrella_exp", "these group sizes",
                    "these numbers of cases and controls")
  why <- ifelse(r == "no_residual_df",
           ifelse(q < 0, sprintf("'n_cov_ancova' = %g is not a number of covariates", q),
           ifelse(smd, sprintf(paste0("'n_cov_ancova' = %g leaves no residual degrees of freedom ",
                                      "(n_exp + n_nexp - 2 - n_cov_ancova = %g), as for %s - ",
                                      "check 'n_cov_ancova' and the group sizes"), q, rec$df, as_for),
                  # an adjusted r or z with its standard error (QH2 of the broad audit of 59f8bb0,
                  # hB-09): the df of the partial correlation, .user_cor_no_df_rows()
                  sprintf(paste0("'n_cov_ancova' = %g leaves no residual degrees of freedom ",
                                 "(n_sample - 2 - n_cov_ancova = %g), as for a partial correlation - ",
                                 "check 'n_cov_ancova' and the sample size"),
                          q, rec$df))),
         ifelse(r == "df_le_1", sprintf(paste0(
           "Hedges' correction is undefined when its degrees of freedom are 1 or less (here %g) - ",
           "check the group sizes"), rec$df),
         ifelse(r == "within_df_le_1", sprintf(paste0(
           "Hedges' correction of a within-group effect is undefined when n_exp - 1 is 1 or less ",
           "(here %g) - check the size of the group"), rec$df),
         ifelse(r == "small_n", sprintf(paste0(
           "the conversion of a correlation needs n_sample above 3 (here %g), as for 'pearson_r'"), n_c),
         ifelse(r == "table_none", paste0(sprintf(
           "no 2x2 table with %s gives back the %s and its precision as entered", margins, ratio),
           not_from),
         ifelse(r == "table_ambiguous", paste0(sprintf(paste0(
           "several 2x2 tables with %s give back the %s and its precision as ",
           "entered, and their %ss differ by more than 10%%"), margins, ratio, other), not_from),
         ifelse(r == "table_rotation", paste0(sprintf(paste0(
           "the two margins of the 2x2 table are equal, so the table and its mirror image give ",
           "back the %s alike"), ratio), not_from),
         ifelse(r == "table_too_large", paste0(
           "the groups are too large for the 2x2 table behind the ratio to be rebuilt", not_from),
         # the reasons of the broad audit of 59f8bb0 (hB-10, hB-03, interface I-6)
         ifelse(r == "no_cov_outcome_r", paste0(
           "the d of an adjusted mean difference needs ",
           ifelse(is.na(cr), "'cov_outcome_r'",
                  sprintf("a 'cov_outcome_r' strictly between -1 and 1 (it is %g)", cr)),
           ", because its standard error gives the SD of the residuals and not the SD of the ",
           "outcome, as for 'ancova_md' - supply it"),
         # (one text with the native routes, R/internal_no_estimate.R)
         ifelse(r == "null_effect_nnt", .null_effect_nnt_txt(),
         ifelse(r == "exposed_risk_out_of_range", .exposed_risk_txt(num("baseline_risk")),
         ifelse(r == "exposed_risk_bound_out_of_range", .exposed_risk_bound_txt(num("baseline_risk")),
         # a baseline risk of 1 or more, or below 0, read as missing by the conversion (fA-03 of
         # the verification of 2026-11-22, the sister of the native routes)
         ifelse(r == "baseline_risk_out_of_range", .baseline_risk_read_txt(num("baseline_risk")),
         ifelse(r == "dipietrantonj_no_solution", sprintf(paste0(
           "the 2x2 table that %s rebuilds has no real solution for this %s and these group ",
           "sizes, so no %s is derived from it"), opt, ratio, other),
           ""))))))))))))))
  ifelse(!(rec$estimate %in% TRUE) & nzchar(why), paste0(head, why), "")
}

# The direction of a value entered by the user (reverse_user_es_crude / _adj, 2.0.2, the
# maintainer's answers of 2026-12-03). For the binary types the value is reversed before its
# conversion (.user_rev_input(), wB-01 of 2026-12-04); for the others the reversal is applied
# to the output, as a native route applies its
# reverse_* (es_from_or_se() reverses logor, logrr, rd, nnt after its conversions): the route
# computes on the values as printed, which the rebuilt 2x2 table of a ratio and the notes read,
# and every estimate it returns is then reversed by its column. A difference, a correlation and a
# log measure change sign, so a ratio, carried on its log, becomes 1/x; a proportion becomes
# 1 - p on the raw scale (its logit changes sign), as reverse_prop does. Each interval [lo, up]
# becomes [f(up), f(lo)], and the standard errors do not move. A reliability coefficient and a
# standard error of measurement have no direction and are left as they are (see
# .user_reverse_warn()).
# @param res the output frame, `rev` the flag per row (logical, recycled), `prop_to_es` the scale
#   of a proportion
# @noRd
.user_reverse_output <- function(res, rev, prop_to_es = "raw") {
  k <- which(rev %in% TRUE)
  if (!length(k)) return(res)
  est <- sub("_se$", "", grep("_se$", names(res), value = TRUE))
  est <- setdiff(intersect(est, names(res)), c("alpha", "omega", "icc", "sem"))
  for (e in est) {
    flip <- if (e != "prop") function(v) -v else
      if (identical(prop_to_es, "raw")) function(v) 1 - v else
      if (identical(prop_to_es, "logit")) function(v) -v else NULL
    # (a proportion on the Freeman-Tukey scale is never passed through, so no value is there)
    if (is.null(flip)) next
    res[[e]][k] <- flip(res[[e]][k])
    lo <- paste0(e, "_ci_lo"); up <- paste0(e, "_ci_up")
    if (lo %in% names(res) && up %in% names(res)) {
      l <- res[[lo]][k]; u <- res[[up]][k]
      res[[lo]][k] <- flip(u)
      res[[up]][k] <- flip(l)
    }
  }
  res
}

# A risk difference, an NNT, an odds ratio or a risk ratio printed in the other direction is
# reversed BEFORE its conversion (the maintainer's answer to wB-01 of the verification of
# 2026-12-04). Its conversions read a baseline risk (rd and nnt to or and rr, or and rr to rd
# and nnt) or rebuild a 2x2 table at the group sizes (or to rr, rr to or), and neither is odd:
# an RD of 0.10 exposed minus control beside baseline_risk = 0.2 is a risk of 0.3 among the
# exposed, RR 1.5, where converting 0.10 as printed then reversing the output gave RR 2.0 and
# a standard error of the log RR three times too large. The value becomes -x (1/x for a ratio
# on its natural scale), and the 2x2 reconstruction reads the windows of the values as printed
# carried through 1/x (.fit_rec_user(rev = ), .fit_windows()), so a reversed ratio keeps the
# precision of its printing. The other types keep the reversal of the output, which is the
# same thing for their conversions (d, g, md, r, z and the log odds ratio among themselves).
# @noRd
.user_rev_input_types <- c("or", "logor", "rr", "logrr", "rd", "nnt")
.user_rev_input <- function(rev, has_known_type, orig_type) {
  (rev %in% TRUE) & has_known_type & orig_type %in% .user_rev_input_types
}
.user_rev_value <- function(v, orig_type, rows) {
  k <- which(rows)
  v[k] <- ifelse(orig_type[k] %in% c("or", "rr"), 1 / v[k], -v[k])
  v
}
# the interval handed back on the entered measure, reversed with the value (on the log scale
# for a ratio, so -x there too)
.user_rev_pres <- function(pres, rows) {
  k <- which(rows)
  if (!length(k)) return(pres)
  lo <- pres$lo[k]; up <- pres$up[k]
  pres$lo[k] <- -up; pres$up[k] <- -lo
  pres
}

# The rows whose flag is set beside a type without direction (a reliability coefficient or a
# standard error of measurement, a blank label read as the measure requested), under the measure
# that passes it (a value of another measure gives nothing, and says so elsewhere): the flag is
# left without effect, and the route says so (the input checks write the same on the row).
# @noRd
.user_reverse_warn <- function(rev, type, target, scope) {
  k <- which(rev %in% TRUE & type %in% c("alpha", "omega", "icc", "sem") & type == target)
  if (!length(k)) return(invisible(NULL))
  warning(sprintf(paste0(
    "'reverse_user_es_%s' has no effect on a reliability coefficient or a standard error of ",
    "measurement, which have no direction (row%s %s)."), scope,
    if (length(k) > 1) "s" else "", paste(k, collapse = ", ")), call. = FALSE)
  invisible(NULL)
}

# Under dw and gw, summary() reads the d / g columns of a route (.extract_es()). The user
# route writes there exactly the dw / gw it computed (audit 2026-11-07b, kD-01 / kD-11): the
# passthrough of an empty label wrote dw alone, so a value entered with its standard error
# gave no estimate, while a g typed under dw, or a d typed under gw, filled d / g with the
# between-group conversion, J(n_exp + n_nexp - 2), and was pooled against the documentation
# (an entered d gives dw but not gw, an entered g gives gw but not dw).
.user_within_mirror <- function(res, target) {
  if (!target %in% c("dw", "gw")) return(res)
  dst <- if (target == "dw") "d" else "g"
  for (sfx in c("", "_se", "_ci_lo", "_ci_up")) {
    from <- paste0(target, sfx)
    res[[paste0(dst, sfx)]] <- if (from %in% names(res)) res[[from]] else rep(NA_real_, nrow(res))
  }
  res
}

.dispatch_user_conversion <- function(original_type, es_val, se_val,
                                       n_exp, n_nexp, n_sample,
                                       n_cases, n_controls,
                                       baseline_risk, small_margin_prop,
                                       or_to_rr, or_to_cor, smd_to_cor,
                                       cor_to_smd, rr_to_or,
                                       smd_var = "borenstein",
                                       sd_iv = NA_real_, unit_increase_iv = NA_real_,
                                       unit_type = "raw_scale",
                                       n_cov_ancova = NULL, var_z = NULL, target = NULL,
                                       cov_outcome_r = NULL) {
  len <- length(es_val)
  no_reverse <- rep(FALSE, len)
  # `target`: the measure requested, for the reasons each branch gives when it leaves that
  # measure empty (.user_why(), interface I-1 of the audit of 2026-11-15); NULL sets none.
  # (conv_v, a vector: ifelse() takes the length of its test)
  conv_smd <- !is.null(target) && target %in% c("d", "g", "r", "z", "logor")
  conv_v <- rep(conv_smd, len)
  # The adjusted scope (n_cov_ancova given, by es_from_user_adj()): a d or a g is read on the
  # residual df of the model, n_exp + n_nexp - 2 - q, a blank count being 0, as the
  # cohen_d_adj column and an adjusted d or g without a standard error read it (Borenstein
  # 2009, p. 229). The d of an adjusted g entered with its SE was taken with J(N - 2), the
  # one without an SE with J(N - 2 - q), so one row gave two d (audit 2026-11-07b, kA-03).
  adj_scope <- !is.null(n_cov_ancova)
  q_adj <- if (adj_scope) {
    q_in <- rep_len(n_cov_ancova, len)
    ifelse(is.na(q_in), 0, q_in)
  } else rep(0, len)
  # the variance of Fisher's z a partial correlation gives Mathur's d (see .user_cor_partial())
  if (!is.null(var_z)) var_z <- rep_len(var_z, len)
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
                 smd_to_cor = smd_to_cor, reverse = no_reverse, smd_var = smd_var,
                 adjusted = adj_scope, n_cov_ancova = q_adj)
      # dw = d for user input
      res_d$dw       <- res_d$d
      res_d$dw_se    <- res_d$d_se
      res_d$dw_ci_lo <- res_d$d_ci_lo
      res_d$dw_ci_up <- res_d$d_ci_up
      # The arms and df .es_from_d() read. An adjusted d whose model has no residual df
      # (n_cov_ancova >= N - 2, or a negative count) is blanked there, as on the cohen_d_adj
      # column: the row lost every estimate without a word (audit 2026-11-15, jA-04). Named
      # under the between-group measures, those under which convert_df() reads user_es_adj.
      .arms <- .fill_arms(n_exp, n_nexp, n_sample)
      df <- .arms$n_exp + .arms$n_nexp - 2 - q_adj
      no_df <- adj_scope & (q_adj < 0 | (!is.na(df) & df <= 0))
      lost <- no_df & !is.na(es_val) & !is.na(se_val)
      if (any(lost) && conv_smd) {
        warning(sprintf(paste0(
          "%d user-entered adjusted d value(s) give no effect size: 'n_cov_ancova' is negative ",
          "or leaves no residual degrees of freedom (n_exp + n_nexp - 2 - n_cov_ancova is 0 or ",
          "less), as for 'cohen_d_adj'."), sum(lost)), call. = FALSE)
      }
      sized <- !is.na(.arms$n_exp) & !is.na(.arms$n_nexp)
      # .es_from_d() gives g, r and z only with the group sizes, a g with more than 1 df
      needs_n <- !is.null(target) && target %in% c("g", "r", "z")
      .user_why(res_d, target,
                reason = ifelse(no_df, "no_residual_df",
                         ifelse(needs_n & !sized, "no_sizes",
                         ifelse(identical(target, "g") & !is.na(df) & df <= 1, "df_le_1",
                                NA_character_))),
                needs = ifelse(!no_df & needs_n & !sized, "n_sample", NA_character_),
                df = df)
    },
    "g" = {
      # g -> d, keeping the user se. The df must be the one .es_from_d() will use, so
      # the arms are completed from n_sample FIRST (n_sample alone, or n_sample with
      # one arm, used to leave df = NA here, J = 1, and the entered g was then
      # re-corrected by J(n_sample - 2) inside .es_from_d(): 0.5 -> 0.4788).
      .arms <- .fill_arms(n_exp, n_nexp, n_sample)
      df <- .arms$n_exp + .arms$n_nexp - 2 - q_adj
      J <- suppressWarnings(.d_j(df))
      # No sample size: Hedges' correction cannot be removed, so the g gives no d, as on the
      # hedges_g column and as a d gives no g without sizes (decided by the maintainer on
      # 2026-11-16, QJ3 = A, audit jD-12: the g went in as d with J = 1, 9.7% below the d
      # of 5 per group). Sizes whose df is 1 or less: Hedges' correction is undefined there
      # too (audit 2026-11-07b, kA-09). The g itself is kept below.
      # An adjusted g whose model has no residual df (n_cov_ancova >= N - 2, or a negative
      # count) gives no estimate, under its own measure too, like the adjusted d above and
      # the cohen_d_adj column: no model without residual df produced that value, the error
      # is in n_cov_ancova or in the group sizes (decided by the maintainer, 2026-11-16,
      # Q-C2-1 = A; the g typed 'g' under measure g kept its value where the d typed 'd'
      # under d gave none).
      no_df <- adj_scope & (q_adj < 0 | (!is.na(df) & df <= 0))
      lost <- no_df & !is.na(es_val) & !is.na(se_val)
      if (any(lost) && conv_smd) {
        warning(sprintf(paste0(
          "%d user-entered adjusted g value(s) give no effect size: 'n_cov_ancova' is negative ",
          "or leaves no residual degrees of freedom (n_exp + n_nexp - 2 - n_cov_ancova is 0 or ",
          "less), as for 'cohen_d_adj'."), sum(lost)), call. = FALSE)
      }
      j_undef <- !is.na(df) & df <= 1 & !is.na(es_val) & !is.na(se_val) & !(lost & conv_smd)
      if (any(j_undef)) {
        # (an entered g without a standard error is named by .user_no_se_warn())
        warning(sprintf(paste0(
          "%d user-entered g value(s) give no Cohen's d, nor a correlation or a log odds ",
          "ratio converted from it: Hedges' correction is undefined when the degrees of ",
          "freedom (n_exp + n_nexp - 2%s) are 1 or less."), sum(j_undef),
          if (adj_scope) " - n_cov_ancova" else ""), call. = FALSE)
      }
      j_unsized <- is.na(df) & !is.na(es_val) & !is.na(se_val)
      if (any(j_unsized) && !is.null(target) && target %in% c("d", "logor")) {
        warning(sprintf(paste0(
          "%d user-entered g value(s) give no Cohen's d, nor a log odds ratio converted from ",
          "it: removing Hedges' correction needs the group sizes ('n_sample', or 'n_exp' and ",
          "'n_nexp')."), sum(j_unsized)), call. = FALSE)
      }
      res_g_why <- list(
        reason = ifelse(!conv_v, NA_character_,
                 ifelse(no_df, "no_residual_df",
                 ifelse(is.na(df), "no_sizes",
                 ifelse(df <= 1, "df_le_1", NA_character_)))),
        needs = ifelse(conv_smd & !no_df & is.na(df), "n_sample", NA_character_))
      d <- es_val / J
      d_se <- se_val / J
      res_g <- .es_from_d(d = d, d_se = d_se,
                 n_exp = .arms$n_exp, n_nexp = .arms$n_nexp, n_sample = .arms$n_sample,
                 smd_to_cor = smd_to_cor, reverse = no_reverse, smd_var = smd_var,
                 adjusted = adj_scope, n_cov_ancova = q_adj)
      # keep user g/se when conversion returned NA, but not where the adjusted model has no
      # residual df (Q-C2-1, above)
      res_g$g <- ifelse(is.na(res_g$g) & !is.na(es_val) & !no_df, es_val, res_g$g)
      res_g$g_se <- ifelse(is.na(res_g$g_se) & !is.na(se_val) & !no_df, se_val, res_g$g_se)
      res_g$g_ci_lo <- ifelse(is.na(res_g$g_ci_lo) & !is.na(es_val) & !is.na(se_val) & !no_df,
                               es_val - qnorm(.975) * se_val, res_g$g_ci_lo)
      res_g$g_ci_up <- ifelse(is.na(res_g$g_ci_up) & !is.na(es_val) & !is.na(se_val) & !no_df,
                               es_val + qnorm(.975) * se_val, res_g$g_ci_up)
      res_g$gw       <- res_g$g
      res_g$gw_se    <- res_g$g_se
      res_g$gw_ci_lo <- res_g$g_ci_lo
      res_g$gw_ci_up <- res_g$g_ci_up
      .user_why(res_g, target, res_g_why$reason, res_g_why$needs, df)
    },
    "logor" = {
      .user_why_binary(
        es_from_or_se(or = exp(es_val), logor_se = se_val,
                      baseline_risk = baseline_risk,
                      small_margin_prop = small_margin_prop,
                      n_exp = n_exp, n_nexp = n_nexp,
                      n_cases = n_cases, n_controls = n_controls,
                      n_sample = n_sample,
                      or_to_rr = or_to_rr, or_to_cor = or_to_cor,
                      reverse_or = no_reverse),
        target, "or", n_exp, n_nexp, n_cases, n_controls, n_sample, baseline_risk,
        or_to_rr, rr_to_or, or_to_cor)
    },
    "or" = {
      # se on the log scale
      .user_why_binary(
        es_from_or_se(or = es_val, logor_se = se_val,
                      baseline_risk = baseline_risk,
                      small_margin_prop = small_margin_prop,
                      n_exp = n_exp, n_nexp = n_nexp,
                      n_cases = n_cases, n_controls = n_controls,
                      n_sample = n_sample,
                      or_to_rr = or_to_rr, or_to_cor = or_to_cor,
                      reverse_or = no_reverse),
        target, "or", n_exp, n_nexp, n_cases, n_controls, n_sample, baseline_risk,
        or_to_rr, rr_to_or, or_to_cor)
    },
    "logrr" = {
      # A risk ratio is a ratio-family measure: convert to OR, NNT and RD only,
      # not to an SMD or correlation. Reaching a standardized family would route
      # through the OR and an assumed baseline risk (not identified from the RR
      # alone, anti-conservative SE); this matches the risk-ratio pipeline
      # measure (es_from_rr_se) and the risk-difference user path. To obtain a
      # D/G/R/Z from a risk ratio, enter it as an odds ratio instead.
      .user_why_binary(
        es_from_rr_se(rr = exp(es_val), logrr_se = se_val,
                      baseline_risk = baseline_risk,
                      n_exp = n_exp, n_nexp = n_nexp,
                      n_cases = n_cases, n_controls = n_controls,
                      rr_to_or = rr_to_or,
                      # the margins completed from the total (QJ7 of 2026-11-16, jF-07)
                      reverse_rr = no_reverse, n_sample = n_sample),
        target, "rr", n_exp, n_nexp, n_cases, n_controls, n_sample, baseline_risk,
        or_to_rr, rr_to_or)
    },
    "rr" = {
      # See the logrr case: a risk ratio converts to OR / NNT / RD only.
      .user_why_binary(
        es_from_rr_se(rr = es_val, logrr_se = se_val,
                      baseline_risk = baseline_risk,
                      n_exp = n_exp, n_nexp = n_nexp,
                      n_cases = n_cases, n_controls = n_controls,
                      rr_to_or = rr_to_or,
                      # the margins completed from the total (QJ7 of 2026-11-16, jF-07)
                      reverse_rr = no_reverse, n_sample = n_sample),
        target, "rr", n_exp, n_nexp, n_cases, n_controls, n_sample, baseline_risk,
        or_to_rr, rr_to_or)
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
      # an adjusted correlation with its standard error and no residual df gives nothing (QH2,
      # see .user_cor_no_df_rows())
      no_df_r <- .user_cor_no_df_rows(adj_scope, r, r_se_user, n_s, q_adj)
      r[no_df_r] <- NA_real_
      r_se_user[no_df_r] <- NA_real_
      r_edge[no_df_r] <- FALSE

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
          n_nexp = ifelse(!is.na(n_exp_k[nn]) & !is.na(n_nexp_k[nn]), n_nexp_k[nn], NA_real_),
          var_z = if (is.null(var_z)) NULL else var_z[nn])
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
      .user_cor_no_df(.user_why_cor(es, target, n_s, cor_to_smd, sd_iv, unit_increase_iv, unit_type),
                      target, no_df_r, n_s - 2 - q_adj, conv_smd)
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
      # an adjusted Fisher's z with its standard error and no residual df gives nothing (QH2)
      no_df_r <- .user_cor_no_df_rows(adj_scope, r, z_se_user, n_s, q_adj)
      r[no_df_r] <- NA_real_
      r_se_user[no_df_r] <- NA_real_
      z_user[no_df_r] <- NA_real_
      z_se_user[no_df_r] <- NA_real_
      r_edge[no_df_r] <- FALSE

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
          n_nexp = ifelse(!is.na(n_exp_k[nn]) & !is.na(n_nexp_k[nn]), n_nexp_k[nn], NA_real_),
          var_z = if (is.null(var_z)) NULL else var_z[nn])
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
      .user_cor_no_df(.user_why_cor(es, target, n_s, cor_to_smd, sd_iv, unit_increase_iv, unit_type),
                      target, no_df_r, n_s - 2 - q_adj, conv_smd)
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
      .user_why_binary(
        es_from_rd_se(rd = es_val, rd_se = se_val,
                      baseline_risk = baseline_risk,
                      n_exp = n_exp, n_nexp = n_nexp,
                      n_cases = n_cases, n_controls = n_controls,
                      n_sample = n_sample,
                      reverse_rd = no_reverse),
        target, "rd", n_exp, n_nexp, n_cases, n_controls, n_sample, baseline_risk,
        or_to_rr, rr_to_or)
    },
    "md" = {
      # one group size and n_sample give the other, as the native md columns read them since the
      # second correction round of the broad audit (.fill_one_arm(), gF-01; n_sample alone is not
      # split): the md of the user value gets what md + md_se or ancova_md + ancova_md_se give
      one_md <- .fill_one_arm(n_exp, n_nexp, n_sample)
      n_exp_md <- one_md$n_exp; n_nexp_md <- one_md$n_nexp
      can_convert <- !is.na(n_exp_md) & !is.na(n_nexp_md) & n_exp_md > 0 & n_nexp_md > 0
      # An adjusted mean difference (es_from_user_adj()) is standardized as the ancova_md +
      # ancova_md_se columns standardize it (broad audit of 59f8bb0, hB-10): its SE gives the
      # residual SD, which Borenstein (2009, eq. 12.24) brings back to the SD of the outcome
      # with sqrt(1 - R^2), R = cov_outcome_r, with the variance of eq. 12.26 and the residual df
      # n_exp + n_nexp - 2 - n_cov_ancova. The crude formula of es_from_md_se() standardized it
      # by the residual SD, 1/sqrt(1 - R^2) times the d of the native columns (25% at R = 0.6).
      # Without a usable cov_outcome_r the md is kept and gives no d, g, r, z or log OR, as on
      # the native columns. The md itself, its SE and its interval are those entered, in both
      # scopes.
      cov_r <- if (adj_scope && !is.null(cov_outcome_r)) rep_len(cov_outcome_r, len) else rep(NA_real_, len)
      cov_ok <- is.finite(cov_r) & abs(cov_r) < 1
      df_md <- n_exp_md + n_nexp_md - 2 - q_adj
      no_df_md <- adj_scope & (q_adj < 0 | (!is.na(df_md) & df_md <= 0))
      # An adjusted md of a model without residual df gives no estimate at all, its md, SE and
      # interval included, as the ancova_md + ancova_md_se columns give none
      # (.blank_ancova_md_no_df(), A-01 of 2026-11-02): kept, it was pooled under md without a
      # word (wB-03 of the verification of 2026-12-04, the maintainer's answer to its question 2)
      md_tgt <- !is.null(target) && target %in% c("md", "mdw")
      # The degrees of freedom any two groups of the row give: those of its groups (entered, or
      # one beside n_sample), else n_sample - 2 - q, since two groups entered beside n_sample add
      # up to it. A model without residual df, and Hedges' correction on 1 df or less under g,
      # hold whatever is added (the groups, the standard error, cov_outcome_r), so they are said
      # before what is missing, as dB-02 of the verification of 2026-11-25 has them said before a
      # missing standard error (cG-01 of the verification of 2026-11-26: an adjusted md at 3 + 3
      # with 3 covariates and no cov_outcome_r under g asked for the standard error and
      # cov_outcome_r, which added gave no g; with n_sample alone it asked for the groups).
      ns_md <- if (is.null(n_sample)) rep(NA_real_, len) else rep_len(n_sample, len)
      df_any <- ifelse(is.na(df_md), ns_md - 2 - q_adj, df_md)
      no_df_any <- adj_scope & (q_adj < 0 | (!is.na(df_any) & df_any <= 0))
      g_df1 <- identical(target, "g") & !is.na(df_any) & df_any <= 1
      # the standardized measures of an md need the two groups, entered or one of them beside
      # n_sample: n_sample alone does not split it (the why of .user_why())
      # The groups missing: beside n_sample one group is enough, as for md + md_se (bF-05), so
      # n_sample alone asks for 'n_exp' only (lot 1 of 2.0.2, aG-03 of the verification of
      # 2026-11-28: the record asked for 'n_exp + n_nexp' where n_exp alone gave the estimate)
      miss_md <- .user_missing_cols(n_exp = n_exp_md, n_nexp = n_nexp_md)
      miss_md <- ifelse(is.na(n_exp_md) & is.na(n_nexp_md) & is.finite(ns_md) & ns_md > 0, "n_exp", miss_md)
      md_why <- list(
        reason = ifelse(md_tgt & no_df_md, "no_residual_df",
                 ifelse(!conv_v, NA_character_,
                 ifelse(no_df_any, "no_residual_df",
                 ifelse(g_df1, "df_le_1",
                 ifelse(!can_convert, "no_arms",
                 ifelse(adj_scope & !cov_ok, "no_cov_outcome_r",
                        NA_character_)))))),
        # (an adjusted md without its groups nor cov_outcome_r needs the three: eB-02 of the
        # verification of 2026-11-23, the groups added alone gave the next reason)
        needs = ifelse(conv_smd & (no_df_any | g_df1), NA_character_,
                ifelse(conv_smd & !can_convert,
                       .user_join_needs(miss_md,
                                        ifelse(adj_scope & !cov_ok, "cov_outcome_r", "")),
                       ifelse(conv_smd & can_convert & adj_scope & !cov_ok,
                              "cov_outcome_r", NA_character_))))
      lost_md <- conv_v & adj_scope & can_convert & !is.na(es_val) & !is.na(se_val) &
        (no_df_md | !cov_ok)
      if (any(lost_md & no_df_md)) {
        warning(sprintf(paste0(
          "%d user-entered adjusted mean difference(s) give no standardized mean difference: ",
          "'n_cov_ancova' is negative or leaves no residual degrees of freedom (n_exp + n_nexp ",
          "- 2 - n_cov_ancova is 0 or less), as for 'ancova_md'."), sum(lost_md & no_df_md)),
          call. = FALSE)
      }
      if (md_tgt && any(no_df_md & !is.na(es_val))) {
        warning(sprintf(paste0(
          "%d user-entered adjusted mean difference(s) give no estimate: 'n_cov_ancova' is ",
          "negative or leaves no residual degrees of freedom (n_exp + n_nexp - 2 - n_cov_ancova ",
          "is 0 or less), as for 'ancova_md'."), sum(no_df_md & !is.na(es_val))), call. = FALSE)
      }
      if (any(lost_md & !no_df_md)) {
        warning(sprintf(paste0(
          "%d user-entered adjusted mean difference(s) give no standardized mean difference: ",
          "the standard error of an adjusted mean difference gives the SD of the residuals, which ",
          "is brought back to the SD of the outcome with 'cov_outcome_r' (a correlation strictly ",
          "between -1 and 1), as for 'ancova_md'."), sum(lost_md & !no_df_md)), call. = FALSE)
      }
      if (any(can_convert)) {
        res_md <- es_from_md_se(md = es_val, md_se = se_val,
                      n_exp = n_exp_md, n_nexp = n_nexp_md,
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
      if (adj_scope && any(can_convert)) {
        # the d, g, r, z and log OR of the native route, on the rows with both groups (see
        # above); its md columns are not read (the md entered is kept, but for a model without
        # residual df, blanked below)
        anc <- es_from_ancova_md_se(ancova_md = ifelse(can_convert, es_val, NA_real_),
                                    ancova_md_se = ifelse(can_convert, se_val, NA_real_),
                                    cov_outcome_r = cov_r, n_cov_ancova = q_adj,
                                    n_exp = n_exp_md, n_nexp = n_nexp_md,
                                    smd_to_cor = smd_to_cor, smd_var = smd_var)
        for (v in .user_native_cols) {
          res_md[[v]] <- if (v %in% names(anc)) anc[[v]] else rep(NA_real_, len)
        }
      }
      if (any(no_df_md)) {
        for (v in c("md", "md_se", "md_ci_lo", "md_ci_up")) res_md[[v]][no_df_md] <- NA_real_
      }
      res_md$mdw       <- res_md$md
      res_md$mdw_se    <- res_md$md_se
      res_md$mdw_ci_lo <- res_md$md_ci_lo
      res_md$mdw_ci_up <- res_md$md_ci_up
      .user_why(res_md, target, md_why$reason, md_why$needs, df_any)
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
      .user_why_binary(res, target, "nnt", n_exp, n_nexp, n_cases, n_controls, n_sample,
                       baseline_risk, or_to_rr, rr_to_or)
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
      # identical d entry converted. See the Details of es_from_user_crude().
      J <- .user_within_j(n_exp, n_sample)
      g_val <- es_val * J
      g_se_val <- se_val * J
      .user_why_within(data.frame(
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
      ), target, "dw", n_exp, n_sample, es_val, se_val)
    },
    "gw" = {
      # Mirror of the "dw" branch: un-correct by the within-subject J(n - 1) to
      # recover the paired d, and refuse the correlation/ratio families.
      J <- .user_within_j(n_exp, n_sample)
      d_val <- es_val / J
      d_se_val <- se_val / J
      .user_why_within(data.frame(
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
      ), target, "gw", n_exp, n_sample, es_val, se_val)
    },
    NULL
  )
}


#' Convert a crude effect size reported by a study
#'
#' @description
#' Takes an effect size reported by a study, with its standard error or its 95% CI, and
#' converts it into other measures where it can.
#'
#' @param user_es_original_measure_crude Type of the effect size entered (see Details)
#' @param user_es_crude Value of the effect size. A risk difference is entered as the risk of
#'   the non-exposed group minus that of the exposed group, so that a protective effect gives
#'   a positive number needed to treat (NNT = 1/RD). For an RD printed the other way (as in the
#'   metafor package and most papers), set `reverse_user_es_crude = TRUE`
#' @param user_se_crude Standard error of the effect size. For or, rr, irr and hr it is
#'   on the log scale
#' @param user_ci_lo_crude Lower bound of the 95% CI of the effect size
#' @param user_ci_up_crude Upper bound of the 95% CI of the effect size
#' @param ci_level Confidence level, in percent, of the interval entered when it is not a 95%
#'   one (95 by default, and where it is missing). A proportion such as 0.99 is also accepted,
#'   and a level below 50 or of 100 and above gives no standard error. The intervals returned
#'   are always 95% ones
#' @param user_es_target_measure_crude Effect size measure of the output (one of the
#'   measures of [convert_df()]). [convert_df()] sets it to its `measure` argument, and a
#'   ratio named on either scale (`"or"` or `"logor"`) gives its columns on the log scale
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param n_sample Total number of participants
#' @param n_cases Number of cases (participants with the event) in the two groups together
#' @param n_controls Number of controls (participants without the event) in the two
#'   groups together
#' @param baseline_risk Proportion of cases in the non-exposed group
#' @param small_margin_prop Smallest of the four proportions given by the margins of the
#'   2x2 table (see [es_from_or_se()])
#' @param or_to_rr Formula that converts an odds ratio into a risk ratio (see
#'   [es_from_or_se()])
#' @param or_to_cor Formula that converts an odds ratio into a correlation (see
#'   [es_from_or_se()])
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param cor_to_smd Formula that converts a correlation into a standardized mean
#'   difference (see [es_from_pearson_r()])
#' @param rr_to_or Formula that converts a risk ratio into an odds ratio (see
#'   [es_from_rr_se()])
#' @param alpha_to_es Transformation applied to Cronbach's alpha (see [convert_df()]). A value
#'   entered for `measure = "alpha"` is set to `NA` (with a warning) under any setting other
#'   than `"raw"` because the analysis scale then differs from the scale of the coefficient
#' @param icc_to_es Transformation applied to the ICC (see [convert_df()]). The rule of
#'   `alpha_to_es` applies for `measure = "icc"`
#' @param prop_to_es Transformation applied to a proportion (see [convert_df()]). A value
#'   entered for `measure = "prop"` is refused under `"logit"` and `"freeman_tukey"`
#' @param omega_to_es Transformation applied to McDonald's omega (see [convert_df()]). The
#'   rule of `alpha_to_es` applies for `measure = "omega"`
#' @param smd_var Formula of the sampling variance, `"borenstein"` (the default) or
#'   `"hedges_olkin"` (see [es_from_md_se()]). It is used when the standard error of a d or g
#'   is computed from a mean difference or from the group sizes
#' @param sd_iv SD of the independent variable, used only by `cor_to_smd = "mathur"`. A
#'   value given under another formula is ignored (with a warning)
#' @param unit_increase_iv Increase in the independent variable that Cohen's d describes, in
#'   the unit set by `unit_type`. It is used only by `cor_to_smd = "mathur"` (see
#'   [es_from_pearson_r()]), and a value given under another formula is ignored (with a
#'   warning)
#' @param unit_type Unit of `unit_increase_iv`, `"raw_scale"` (the default, also `"value"`
#'   or `"raw_data"`) for the raw units of the independent variable or `"sd"` for its SDs.
#'   It is used only by `cor_to_smd = "mathur"`, and any other value is an error
#' @param n_measurements Number of measurements (raters or occasions) behind an ICC
#'   entered as the value. It serves only to find the lowest value this ICC can take
#' @param icc_type Definition of an ICC entered as the value, `"agreement"` (the default
#'   when left blank) or `"consistency"`. It serves only to find the lowest value this ICC
#'   can take
#' @param measure Former name of `user_es_target_measure_crude` (still accepted)
#' @param user_es_measure_crude Former name of `user_es_original_measure_crude` (still
#'   accepted)
#' @param reverse_user_es_crude `TRUE` for a value printed in the other direction. The value
#'   and its interval are then reversed (see Details)
#'
#' @details
#' ## Type of the value
#'
#' Case, spaces and punctuation are ignored in the type entered in
#' `user_es_original_measure_crude`, and common names are recognised ("odds ratio",
#' "Hedges' g", "risk ratio", ...).
#'
#' A type that names no measure gives `NA` (with a warning). This includes "smd" because it
#' does not say whether the value is a d or a g.
#'
#' For or, rr, irr and hr, enter the standard error on the log scale and the bounds of the
#' CI on the natural scale
#'
#' ## Measures given by each type
#'
#' A measure the function cannot build from the type entered is returned as `NA`. With
#' `guidance = TRUE`, `summary()` lists the columns that would give an estimate.
#'
#' | Type entered | Measures given |
#' |---|---|
#' | d | d, dw and logor. Also g, r and z when `n_sample` or `n_exp` and `n_nexp` are given |
#' | g | g and gw. Also d, r, z and logor when `n_sample` or `n_exp` and `n_nexp` are given |
#' | md | md and mdw. Also d, g, r, z and logor when `n_exp` and `n_nexp` are given |
#' | r, z | r and z. Also d, g and logor when `n_sample` or `n_exp` and `n_nexp` are given |
#' | dw | dw and d. Also gw and g when `n_exp` or `n_sample` is given |
#' | gw | gw and g. Also dw and d when `n_exp` or `n_sample` is given |
#' | mdw | mdw and md |
#' | or, logor | or, d, r and z. Also g when the sample sizes are given, and rr, nnt and rd with the inputs listed in [es_from_or_se()] (the r and z need the sample sizes too under `or_to_cor = "lipsey_cooper"`) |
#' | rr, logrr | rr. Also or, nnt and rd with the inputs listed in [es_from_rr_se()] |
#' | rd, nnt | rd and nnt. Also or and rr when `baseline_risk` is given |
#' | irr, logirr, hr, loghr | The value itself, without conversion |
#' | rp, zp | rp and zp |
#' | prop, alpha, omega, icc, logvr, logcvr | The value itself, under the same measure only. Under any other measure it is `NA` with a warning |
#' | sem | The value itself in a direct call. Under `measure = "sem"`, [convert_df()] does not use `user_es_crude` (the SEM of a study goes in `sem`) |
#'
#' A g entered without any sample size gives no d, because the correction of Hedges cannot
#' be removed without them. For the same reason a dw gives no gw without `n_exp` or
#' `n_sample`, and a gw no dw.
#'
#' An mdw gives no standardized mean difference. To standardize it between groups, enter
#' it as md with `n_exp` and `n_nexp`.
#'
#' ## Direction of the value
#'
#' `reverse_user_es_crude = TRUE` reverses the value and its interval.
#'
#' | Type entered | Reversed value |
#' |---|---|
#' | or, rr, irr, hr | 1/x |
#' | prop | 1 - p |
#' | alpha, omega, icc, sem | Left as entered (with a warning), because these measures have no direction |
#' | Any other type | -x |
#'
#' ## Value without a standard error
#'
#' A d, g, r or z with no usable standard error or interval is treated as the same value
#' entered in `cohen_d`, `hedges_g`, `pearson_r` or `fisher_z`, with the same sample sizes.
#' A d or g then gets the standard error of two independent groups of these sizes (with
#' `n_sample` alone taken as two groups of `n_sample / 2`).
#'
#' Under dw, gw and mdw, such a value gives no estimate because the standard error of a
#' within-group effect depends on the pre-post correlation and on the SD used to
#' standardize. Enter a within-group d or g reported by a study in `paired_d_exp` or
#' `paired_g_exp`, with `paired_d_type`.
#'
#' ## Value with an empty type
#'
#' A value with an empty type is taken as a value of the measure requested and checked
#' against the range of that measure
#'
#' - Under or, rr, irr, hr, logvr and logcvr it is refused because it may be the ratio or
#'   its log
#' - Under nnt, r and rp, its interval is taken on the scale of a risk difference (nnt) or
#'   of Fisher's z (r, rp)
#' - Under alpha, omega, icc and prop it is refused unless the analysis scale is `"raw"`,
#'   because the value is taken on the scale of the coefficient or of the proportion
#' - Under the other measures, it is passed through unchanged
#'
#' ## Correlations
#'
#' A correlation of 1 or -1 is kept without a standard error and is therefore not pooled.
#' A correlation beyond 1 or -1 is returned as `NA`.
#'
#' With `cor_to_smd = "mathur"`, an entered r or z needs `n_sample`, `unit_increase_iv`
#' and `sd_iv`. `sd_iv` is not needed with `unit_type = "sd"`.
#'
#' ## Values outside the range of their measure
#'
#' A value outside the range of the measure it is entered as is returned as `NA` (with a
#' warning)
#'
#' | Type | Values returned as `NA` |
#' |---|---|
#' | rd, r, rp | Below -1 or above 1 |
#' | nnt | An absolute value below 1 |
#' | prop | Below 0 or above 1 |
#' | alpha | Above 1 |
#' | omega | Below 0 or above 1 |
#' | icc | Above 1, or below the lowest value its number of measurements k allows |
#' | or, rr, irr, hr | 0 or less |
#'
#' The lowest value of an ICC is -1/(k - 1) for a consistency ICC and -1/(k - 1 - k/n)
#' for an agreement ICC of n participants. It is never below -1.
#'
#' @md
#'
#' @export es_from_user_crude
#'
#' @return
#' A data frame with one row per input value. Each measure listed below has four columns
#' for the estimate, its standard error (`_se`) and the bounds of its 95% confidence
#' interval (`_ci_lo`, `_ci_up`).
#'
#' Ratio measures are on the log scale, such as `logor`. The column `info_used` says which
#' input was used.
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
                                n_measurements, icc_type,
                                measure, user_es_measure_crude,
                                reverse_user_es_crude, ci_level = 95) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("user_es_crude", "user_se_crude", "user_ci_lo_crude", "user_ci_up_crude", "n_exp", "n_nexp",
                        "n_sample", "n_cases", "n_controls", "baseline_risk", "small_margin_prop", "sd_iv",
                        "unit_increase_iv", "n_measurements"), environment(), "es_from_user_crude")) {
    return(.route_empty(sys.function(), environment()))
  }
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
  # (the value entered, for the record: a baseline risk read as missing is said so, fA-03)
  baseline_risk_entered <- baseline_risk
  baseline_risk <- .baseline_risk_or_na(baseline_risk)
  if (missing(small_margin_prop)) small_margin_prop <- rep(NA_real_, len)
  # The inputs of cor_to_smd = "mathur" for an entered r or z (audit 2026-11-02b, C-06).
  if (missing(sd_iv)) sd_iv <- rep(NA_real_, len)
  if (missing(unit_increase_iv)) unit_increase_iv <- rep(NA_real_, len)
  if (missing(unit_type)) unit_type <- rep(NA_character_, len)
  # The inputs of the lower bound of an ICC (see .user_icc_floor(); audit 2026-11-07b, kB-06)
  if (missing(n_measurements)) n_measurements <- rep(NA_real_, len)
  if (missing(icc_type)) icc_type <- rep(NA_character_, len)
  # The direction of the value entered (2.0.2): read with the vocabulary of the logical
  # columns, a missing or blank flag being FALSE (see .user_reverse_output())
  if (missing(reverse_user_es_crude)) reverse_user_es_crude <- FALSE
  reverse_user_es_crude <- .read_flag_argument(reverse_user_es_crude, "reverse_user_es_crude", "es_from_user_crude")
  # The numeric companions were subset by row index without recycling, so a length-1
  # n_exp / n_nexp / baseline_risk / user_se applied to row 1 only and rows 2..n lost
  # their conversion with no error (AUDIT-2026-09-07). A scalar type beside a vector
  # of estimates is recycled the same way.
  n_row <- .n_rows(user_es_original_measure_crude, user_es_crude, user_se_crude,
                   user_ci_lo_crude, user_ci_up_crude, n_exp, n_nexp, n_sample,
                   n_cases, n_controls, baseline_risk, small_margin_prop,
                   sd_iv, unit_increase_iv, unit_type, n_measurements, icc_type,
                   reverse_user_es_crude, ci_level)
  .a <- .recycle_rows(list(
    user_es_original_measure_crude = user_es_original_measure_crude,
    user_es_crude = user_es_crude, user_se_crude = user_se_crude,
    user_ci_lo_crude = user_ci_lo_crude, user_ci_up_crude = user_ci_up_crude,
    n_exp = n_exp, n_nexp = n_nexp, n_sample = n_sample, n_cases = n_cases,
    n_controls = n_controls, baseline_risk = baseline_risk,
    baseline_risk_entered = baseline_risk_entered,
    small_margin_prop = small_margin_prop, sd_iv = sd_iv,
    unit_increase_iv = unit_increase_iv, unit_type = unit_type,
    n_measurements = n_measurements, icc_type = icc_type,
    reverse_user_es_crude = reverse_user_es_crude, ci_level = ci_level), n_row, "es_from_user_crude")
  list2env(.a, environment())
  len <- n_row
  # the quantile of the interval entered (95% when its level is blank)
  p_ci <- .ci_p(ci_level)
  # a group larger than n_sample gives no estimate (tB-03, .arm_above_total(), internal_guards.R)
  arm_big <- .arm_above_total(n_exp, n_nexp, n_sample, "es_from_user_crude", names(formals(sys.function())))
  n_sample[arm_big] <- NA_real_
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
    .ci_width(user_ci_lo_crude, user_ci_up_crude) / (2 * qnorm(p_ci)),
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

  # folded, a natural ratio name read as its log, an unknown name refused (jD-05)
  target <- .user_target(unique(user_es_target_measure_crude), "user_es_target_measure_crude")

  # Folded and read through the synonym table (see .user_normalise_type()): 'OR ', 'odds
  # ratio' and 'or' are one type. orig_type is relabelled below (or -> logor when the
  # interval is read on the log scale); orig_entered keeps the type as entered.
  typ <- .user_normalise_type(user_es_original_measure_crude)
  orig_type <- typ$type
  orig_entered <- orig_type
  known_types <- .known_es_types()
  # an empty label read as the measure requested before its interval is read, and a ratio of
  # 0 or less left on its natural scale (see .user_type_before_ci(), kA-07 / kA-01)
  orig_type <- .user_type_before_ci(typ, orig_type, target, user_es_crude, user_ci_lo_crude,
                                    user_ci_up_crude)
  ratio_nonpos <- .user_ratio_nonpos(orig_entered, user_es_crude)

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
  ratio_ci_ok <- orig_type %in% c("or", "rr", "irr", "hr") & !ratio_nonpos &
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
      .ci_width(log_lo, log_up) / (2 * qnorm(p_ci[ratio_from_ci])),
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
    se_val[ratio_lo_zero] <- half / qnorm(p_ci[ratio_lo_zero])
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
    rd_se <- (rd_up - rd_lo) / (2 * qnorm(p_ci[nnt_ci]))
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
                               user_ci_lo_crude, user_ci_up_crude, es_val, se_val, p_ci)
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

  # (a ratio of 0 or less has no log: it keeps its natural type, see .user_ratio_nonpos())
  irr_with_se <- which(orig_type == "irr" & !is.na(se_val) & !ratio_nonpos)
  if (length(irr_with_se) > 0) {
    es_val[irr_with_se] <- log(es_val[irr_with_se])
    orig_type[irr_with_se] <- "logirr"
  }

  hr_with_se <- which(orig_type == "hr" & !is.na(se_val) & !ratio_nonpos)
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

  # The values entered (a value, or an interval it is read from), with whether they carry a
  # usable standard error or interval: one line each in the record of the route (interface
  # I-1 of the audit of 2026-11-15, .user_record()), and the rows each refusal below takes.
  entered <- !is.na(es_val)
  has_var <- !is.na(se_val)
  refused <- list()
  passthrough_idx <- which(!has_known_type & !is.na(es_val))
  # A label that names no measure is refused (Q2 = A); the "Unknown ... No conversion
  # applied" warning that used to precede a passthrough is gone with it (MAIN-03: it was
  # also raised for 'alpha' under measure = "alpha", a value correctly passed through).
  pt0 <- passthrough_idx
  passthrough_idx <- .user_refuse_unknown_label(passthrough_idx, typ, "crude")
  refused$label_unknown <- setdiff(pt0, passthrough_idx)
  pt0 <- passthrough_idx
  passthrough_idx <- .user_refuse_other_measure(passthrough_idx, orig_type, target, "crude",
                                                raw = typ$raw)
  refused$other_measure <- setdiff(pt0, passthrough_idx)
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
    refused$label_blank <- passthrough_idx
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
    refused$label_blank <- c(refused$label_blank, blank_vr)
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
    refused$scale <- passthrough_idx
    passthrough_idx <- integer(0)
  }
  # the range of the measure each value is read as, an empty label included (audit
  # 2026-11-07, mD-01 / mD-02): see .user_domain_rows()
  dom <- .user_domain_rows(orig_type, target, es_val, has_known_type, passthrough_idx,
                           "crude", .user_icc_floor(n_measurements, n_sample, icc_type))
  passthrough_idx <- setdiff(passthrough_idx, dom$out)
  # the rows whose interval of the measure requested is the one the study printed (see
  # .user_ci_crit())
  handed <- rep(FALSE, len)
  if (length(passthrough_idx) > 0) {
    # the interval entered when both bounds are given and apart, else the Wald interval of
    # the standard error (see .user_passthrough_ci())
    pci <- .user_passthrough_ci(es_val, se_val, user_ci_lo_crude, user_ci_up_crude, p_ci)
    handed[passthrough_idx] <- pci$read[passthrough_idx]
    res[[target]][passthrough_idx] <- es_val[passthrough_idx]
    res[[paste0(target, "_se")]][passthrough_idx] <- se_val[passthrough_idx]
    res[[paste0(target, "_ci_lo")]][passthrough_idx] <- pci$lo[passthrough_idx]
    res[[paste0(target, "_ci_up")]][passthrough_idx] <- pci$up[passthrough_idx]
    edge_pt <- intersect(passthrough_idx, dom$edge)
    for (v in paste0(target, c("_se", "_ci_lo", "_ci_up"))) res[[v]][edge_pt] <- NA_real_
  }

  # a value outside the range of its measure gives no estimate: it reaches its branch as
  # missing, so that nothing is computed from it (a log of a ratio of 0, kA-01)
  es_conv <- replace(es_val, dom$out, NA_real_)
  se_conv <- replace(se_val, dom$out, NA_real_)
  # a risk difference, an NNT, an odds ratio or a risk ratio printed in the other direction is
  # reversed before its conversion (.user_rev_input(), wB-01 of 2026-12-04)
  rev_in <- .user_rev_input(reverse_user_es_crude, has_known_type, orig_type)
  es_conv <- .user_rev_value(es_conv, orig_type, rev_in)
  # what each branch says of a row it leaves without the measure requested, and the 2x2
  # tables the reconstruction refused (interfaces I-1 and I-2 of the audit of 2026-11-15)
  why <- list(reason = rep(NA_character_, len), needs = rep(NA_character_, len),
              df = rep(NA_real_, len))
  fit_ref <- NULL
  for (es_type in unique(orig_type[has_known_type])) {
    idx <- which(has_known_type & orig_type == es_type)
    if (length(idx) == 0) next

    # an odds ratio or a risk ratio as entered, for the table reconstructions of or_to_rr =
    # "metaumbrella_*" and rr_to_or = "metaumbrella" (R/internal_or_rr_fit.R). The branch
    # runs on the rows of its type: the warnings that name rows are re-signalled on the rows
    # of the data (.mcv_remap_rows(), audit 2026-11-15, jC-04), and the refusals of the
    # reconstruction are kept for the record.
    converted <- withCallingHandlers(.mcv_remap_rows(.with_fit_rec(
      .fit_slot_of(es_type),
      .fit_rec_user(orig_entered[idx], user_es_crude[idx], user_ci_lo_crude[idx],
                    user_ci_up_crude[idx], user_se_crude[idx], rev = rev_in[idx], p = p_ci[idx]),
      .dispatch_user_conversion(
      original_type = es_type,
      es_val = es_conv[idx], se_val = se_conv[idx],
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
      unit_type = unit_type[idx], target = target
    )), idx, route = "user_input_crude"),
    mcv_row_warning = function(w) fit_ref <<- .user_keep_fit_refusal(fit_ref, w))

    if (!is.null(converted)) {
      why <- .user_keep_why(why, converted, idx)
      for (col in names(converted)) {
        if (col == "info_used") next
        if (!col %in% names(res)) res[[col]] <- rep(NA_real_, len)
        res[[col]][idx] <- converted[[col]]
      }
    }
  }

  # The inputs of Mathur's d given beside a correlation read under another formula are not
  # used: said as on the native correlation and regression routes (QJ15, audit 2026-11-15,
  # jH-08, C6's handoff H-C6-4), on the rows dispatched as an r or a z, the only ones whose
  # cor_to_smd is read (an empty label read as r or z included), with the value they keep
  .warn_unread_mathur_inputs(ifelse(has_known_type & orig_type %in% c("r", "z"), es_conv, NA_real_),
                             rep_len(cor_to_smd, len), sd_iv, unit_increase_iv)

  # restore user ci on the entered measure
  pres <- .user_preserved_ci(user_es_original_measure_crude,
                              user_ci_lo_crude, user_ci_up_crude,
                              es_val, se_val, p_ci)
  pres <- .user_rev_pres(pres, rev_in)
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
      if (prefix == target) handed[idx_p] <- pres$user_gave_ci[idx_p]
    }
  }

  # a d, g, r or z without a usable standard error (Q6 of 2026-11-07, audit mB-01), and the
  # record of what the route made of it (interface I-1 of the audit of 2026-11-07b)
  nse <- .user_no_se(res, orig_type, es_val, se_val, target, has_known_type,
                     n_exp, n_nexp, n_sample, "crude",
                     smd_to_cor = smd_to_cor, smd_var = smd_var, cor_to_smd = cor_to_smd,
                     sd_iv = sd_iv, unit_increase_iv = unit_increase_iv, unit_type = unit_type,
                     blank = typ$blank, dom = dom)
  # under dw / gw the d / g columns that summary() reads carry the dw / gw computed
  res <- .user_within_mirror(nse$res, target)
  # the direction of the value entered: every estimate of the output reversed by its column
  # (.user_reverse_output()), the binary types having been reversed before their conversion; a
  # type without direction keeps its value, and the route says so
  res <- .user_reverse_output(res, reverse_user_es_crude %in% TRUE & !rev_in, prop_to_es)
  .user_reverse_warn(reverse_user_es_crude, ifelse(typ$blank, target, typ$type), target, "crude")
  # no estimate on a row whose group is larger than n_sample (tB-03)
  res <- .blank_route_rows(res, arm_big)
  # the quantile of each interval the route built (interface I-A6), read by the CI-width check
  handed[nse$rec$row] <- FALSE
  ci_crit <- .user_ci_crit(res, target, handed)

  # The canonical type the label was read as (.user_normalise_type()), not the label as
  # typed: 'OR', 'odds ratio' and 'log OR' were copied into summary()'s measure column,
  # and 'log OR' was not renamed to 'or' beside a natural-scale OR (audit 2026-11-06,
  # nB-08). NA for an empty or unread label; .generate_df() decides what such a row is.
  attr(res, "measure") <- typ$type
  # The rows whose d or g, entered with a usable standard error or interval, was converted with
  # two groups of n_sample / 2 (the groups read from n_sample alone, the rule of the cohen_d and
  # hedges_g columns, .smd_native_arms()): convert_df() writes the note of those columns on them
  # under r and z, where the correlation assumes the split (maintainer, QH1 of the broad audit of
  # 59f8bb0, hB-06). A value without a usable standard error has the note of the record (Q6).
  attr(res, "arms_from_n_sample") <- has_known_type & orig_type %in% c("d", "g") & has_var &
    .smd_native_arms(es_val, n_exp, n_nexp, n_sample)$equal_split & !arm_big
  # what the route made of every value entered (interface I-1 of the audit of 2026-11-15)
  rec <- .user_record(
    res, target, "crude", typ, orig_type, has_known_type, entered, has_var,
    se_entered = !is.na(user_se_crude), refused = refused, dom = dom, why = why,
    fit_ref = fit_ref, q6 = nse$rec, ci_crit = ci_crit, br_entered = baseline_risk_entered)
  rec <- .user_record_arm_above_total(rec, arm_big)
  # a value without a standard error whose cause reads the sizes: this route, called again on it
  # with one, says whether the study's standard error gives the estimate (cB-01, .user_se_lifts())
  attr(res, "user_no_se") <- .user_se_lifts(rec, "crude", target, function(k) {
    at <- function(v) if (length(v) == len) v[k] else v
    na_k <- rep(NA_real_, length(k))
    es_from_user_crude(
      user_es_original_measure_crude = at(user_es_original_measure_crude),
      user_es_crude = es_val[k], user_se_crude = .user_stand_in_se(es_val[k]),
      user_ci_lo_crude = na_k, user_ci_up_crude = na_k, user_es_target_measure_crude = target,
      n_exp = at(n_exp), n_nexp = at(n_nexp), n_sample = at(n_sample), n_cases = at(n_cases),
      n_controls = at(n_controls), baseline_risk = at(baseline_risk_entered),
      small_margin_prop = at(small_margin_prop), or_to_rr = at(or_to_rr), or_to_cor = at(or_to_cor),
      smd_to_cor = at(smd_to_cor), cor_to_smd = at(cor_to_smd), rr_to_or = at(rr_to_or),
      alpha_to_es = alpha_to_es, icc_to_es = icc_to_es, prop_to_es = prop_to_es,
      omega_to_es = omega_to_es, smd_var = at(smd_var), sd_iv = at(sd_iv),
      unit_increase_iv = at(unit_increase_iv), unit_type = at(unit_type),
      n_measurements = at(n_measurements), icc_type = at(icc_type))
  }, es = es_val)
  return(res)
}


#' Convert an adjusted effect size reported by a study
#'
#' @description
#' Takes an adjusted effect size reported by a study, with its standard error, its 95% CI or
#' (for a ratio or a risk difference) its p-value, and converts it into other measures where
#' it can.
#'
#' @param user_es_original_measure_adj Type of the adjusted effect size entered (see
#'   Details)
#' @param user_es_adj Value of the adjusted effect size. A risk difference is entered in the
#'   direction given in [es_from_user_crude()] (the risk of the non-exposed group minus that
#'   of the exposed group). For an RD printed the other way, set `reverse_user_es_adj = TRUE`
#' @param user_se_adj Standard error of the adjusted effect size. For or, rr, irr and hr
#'   it is on the log scale
#' @param user_ci_lo_adj Lower bound of the 95% CI of the adjusted effect size
#' @param user_ci_up_adj Upper bound of the 95% CI of the adjusted effect size
#' @param ci_level Confidence level, in percent, of the interval entered when it is not a 95%
#'   one (95 by default, and where it is missing). A proportion such as 0.99 is also accepted,
#'   and a level below 50 or of 100 and above gives no standard error. The intervals returned
#'   are always 95% ones
#' @param user_es_target_measure_adj Effect size measure of the output (one of the measures
#'   of [convert_df()]). [convert_df()] sets it to its `measure` argument, and a ratio named
#'   on either scale (`"or"` or `"logor"`) gives its columns on the log scale
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param n_sample Total number of participants
#' @param n_cases Number of cases (participants with the event) in the two groups together
#' @param n_controls Number of controls (participants without the event) in the two
#'   groups together
#' @param baseline_risk Proportion of cases in the non-exposed group
#' @param small_margin_prop Smallest of the four proportions given by the margins of the
#'   2x2 table (see [es_from_or_se()])
#' @param or_to_rr Formula that converts an odds ratio into a risk ratio (see
#'   [es_from_or_se()])
#' @param or_to_cor Formula that converts an odds ratio into a correlation (see
#'   [es_from_or_se()])
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param cor_to_smd Formula that converts a correlation into a standardized mean
#'   difference (see [es_from_pearson_r()])
#' @param rr_to_or Formula that converts a risk ratio into an odds ratio (see
#'   [es_from_rr_se()])
#' @param alpha_to_es Transformation applied to Cronbach's alpha (see [convert_df()]). A value
#'   entered for `measure = "alpha"` is set to `NA` (with a warning) under any setting other
#'   than `"raw"` because the analysis scale then differs from the scale of the coefficient
#' @param icc_to_es Transformation applied to the ICC (see [convert_df()]). The rule of
#'   `alpha_to_es` applies for `measure = "icc"`
#' @param prop_to_es Transformation applied to a proportion (see [convert_df()]). A value
#'   entered for `measure = "prop"` is refused under `"logit"` and `"freeman_tukey"`
#' @param omega_to_es Transformation applied to McDonald's omega (see [convert_df()]). The
#'   rule of `alpha_to_es` applies for `measure = "omega"`
#' @param smd_var Formula of the sampling variance, `"borenstein"` (the default) or
#'   `"hedges_olkin"` (see [es_from_md_se()]). It is used when the standard error of a d or g
#'   is computed from a mean difference or from the group sizes
#' @param sd_iv SD of the independent variable, used only by `cor_to_smd = "mathur"`. A
#'   value given under another formula is ignored (with a warning)
#' @param unit_increase_iv Increase in the independent variable that Cohen's d describes, in
#'   the unit set by `unit_type`. It is used only by `cor_to_smd = "mathur"` (see
#'   [es_from_pearson_r()]), and a value given under another formula is ignored (with a
#'   warning)
#' @param unit_type Unit of `unit_increase_iv`, `"raw_scale"` (the default, also `"value"`
#'   or `"raw_data"`) for the raw units of the independent variable or `"sd"` for its SDs.
#'   It is used only by `cor_to_smd = "mathur"`, and any other value is an error
#' @param cov_outcome_r Correlation between the covariates and the outcome. It serves for the
#'   standard error of a d or g entered without one (see [es_from_cohen_d_adj()]) and for the
#'   d of a mean difference (see Details)
#' @param n_cov_ancova Number of covariates in the adjusted model (a blank counts as 0). It
#'   sets the degrees of freedom of a d, a g or the d of a mean difference, and the variance
#'   of a partial correlation (see Details)
#' @param n_measurements Number of measurements (raters or occasions) behind an ICC
#'   entered as the value. It serves only to find the lowest value this ICC can take
#' @param icc_type Definition of an ICC entered as the value, `"agreement"` (the default
#'   when left blank) or `"consistency"`. It serves only to find the lowest value this ICC
#'   can take
#' @param measure Former name of `user_es_target_measure_adj` (still accepted)
#' @param user_es_measure_adj Former name of `user_es_original_measure_adj` (still
#'   accepted)
#' @param reverse_user_es_adj `TRUE` for an adjusted value printed in the other direction
#'   (see `reverse_user_es_crude` in [es_from_user_crude()])
#' @param user_pval_adj Two-sided p-value of the adjusted effect size, used only for or, rr,
#'   irr, hr (or their logarithms) and rd entered without a usable standard error or 95% CI
#'   (see Details)
#'
#' @details
#' The type of the value is handled as in [es_from_user_crude()]. Each type gives the same
#' measures, and a value outside the range of its measure is returned as `NA` in the same
#' way.
#'
#' [convert_df()] uses `user_es_adj` only under the measures with an adjusted effect size.
#' It does not use it under dw, gw, mdw, rp, zp, prop, alpha, omega, icc and sem.
#'
#' ## Degrees of freedom of the adjusted model
#'
#' The correction for small samples of an entered d or g uses
#' `n_exp + n_nexp - 2 - n_cov_ancova` degrees of freedom. These are the degrees of
#' freedom of the adjusted model.
#'
#' ## Adjusted mean difference
#'
#' The standard error of an adjusted md gives the SD of the residuals of the model. As in
#' [es_from_ancova_md_se()], the d is standardized by the SD of the outcome (Borenstein, 2009, eq. 12.24)
#' \deqn{SD = \frac{user\_se\_adj / \sqrt{1/n\_exp + 1/n\_nexp}}{\sqrt{1 - cov\_outcome\_r^2}}}
#'
#' Without `cov_outcome_r` the md is kept but gives no d, g, r, z or logor
#'
#' ## Ratio or risk difference printed with its p-value alone
#'
#' The p-value gives the standard error as in [es_from_or_pval()], [es_from_rr_pval()] and
#' [es_from_rd_pval()]. With \eqn{z} the normal quantile of `1 - user_pval_adj / 2`,
#' \deqn{SE = \left|\frac{\log(ratio)}{z}\right| \quad or \quad SE = \left|\frac{rd}{z}\right|}
#'
#' The p-value is treated as exact. When the study prints a bound such as p < 0.001, the
#' standard error is too large, and [summary.metaConvert()] says so in the flags of a
#' p-value at a usual threshold.
#'
#' A standard error or a 95% CI entered beside the p-value is used first. The p-value of
#' another adjusted statistic has its own column, such as `ancova_md_pval` for an adjusted
#' mean difference.
#'
#' ## Value without a standard error
#'
#' A d or g with no usable standard error or interval is treated as the same value entered
#' in `cohen_d_adj`. Its standard error then needs `cov_outcome_r`, and without it the
#' value gives no estimate.
#'
#' An r or z with no usable standard error or interval is treated as the same value
#' entered in `pearson_r` or `fisher_z` (as a partial correlation when `n_cov_ancova` is
#' above 0).
#'
#' The Fisher's z of a partial correlation has the variance
#' `1 / (n_sample - 3 - n_cov_ancova)`, and r the standard error
#' `(1 - r^2) / sqrt(n_sample - 2 - n_cov_ancova)`. Both are given by van Aert and Goos
#' (2023).
#'
#' Under dw, gw and mdw, such a value gives no estimate because the standard error of a
#' within-group effect depends on the pre-post correlation and on the SD used to
#' standardize. Enter a within-group d or g reported by a study in `paired_d_exp` or
#' `paired_g_exp`, with `paired_d_type`.
#'
#' @references
#' Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation.
#'
#' van Aert, R. C. M., & Goos, C. (2023). A critical reflection on computing the sampling
#' variance of the partial correlation coefficient. Research Synthesis Methods, 14(3),
#' 520-525.
#'
#' @md
#'
#' @export es_from_user_adj
#'
#' @return
#' A data frame with one row per input value. Each measure listed below has four columns
#' for the estimate, its standard error (`_se`) and the bounds of its 95% confidence
#' interval (`_ci_lo`, `_ci_up`).
#'
#' Ratio measures are on the log scale, such as `logor`. The column `info_used` says which
#' input was used.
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
                              n_measurements, icc_type,
                              measure, user_es_measure_adj,
                              reverse_user_es_adj, user_pval_adj, ci_level = 95) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("user_es_adj", "user_se_adj", "user_ci_lo_adj", "user_ci_up_adj", "n_exp", "n_nexp",
                        "n_sample", "n_cases", "n_controls", "baseline_risk", "small_margin_prop", "sd_iv",
                        "unit_increase_iv", "cov_outcome_r", "n_cov_ancova",
                        "n_measurements", "user_pval_adj"), environment(), "es_from_user_adj")) {
    return(.route_empty(sys.function(), environment()))
  }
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
  if (missing(user_pval_adj)) user_pval_adj <- rep(NA_real_, len)
  if (missing(n_exp)) n_exp <- rep(NA_real_, len)
  if (missing(n_nexp)) n_nexp <- rep(NA_real_, len)
  if (missing(n_sample)) n_sample <- rep(NA_real_, len)
  if (missing(n_cases)) n_cases <- rep(NA_real_, len)
  if (missing(n_controls)) n_controls <- rep(NA_real_, len)
  if (missing(baseline_risk)) baseline_risk <- rep(NA_real_, len)
  # Divided by, not merely reported: outside [0, 1) the grant conversions stay finite
  # and positive while returning a negative standard error and a transposed interval.
  # See R/internal_guards.R.
  # (the value entered, for the record: a baseline risk read as missing is said so, fA-03)
  baseline_risk_entered <- baseline_risk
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
  # See es_from_user_crude(): the inputs of the lower bound of an ICC (kB-06)
  if (missing(n_measurements)) n_measurements <- rep(NA_real_, len)
  if (missing(icc_type)) icc_type <- rep(NA_character_, len)
  # The direction of the value entered (2.0.2): read with the vocabulary of the logical
  # columns, a missing or blank flag being FALSE (see .user_reverse_output())
  if (missing(reverse_user_es_adj)) reverse_user_es_adj <- FALSE
  reverse_user_es_adj <- .read_flag_argument(reverse_user_es_adj, "reverse_user_es_adj", "es_from_user_adj")
  # The numeric companions were subset by row index without recycling, so a length-1
  # n_exp / n_nexp / baseline_risk / user_se applied to row 1 only and rows 2..n lost
  # their conversion with no error (AUDIT-2026-09-07). A scalar type beside a vector
  # of estimates is recycled the same way.
  n_row <- .n_rows(user_es_original_measure_adj, user_es_adj, user_se_adj,
                   user_ci_lo_adj, user_ci_up_adj, n_exp, n_nexp, n_sample,
                   n_cases, n_controls, baseline_risk, small_margin_prop,
                   sd_iv, unit_increase_iv, unit_type, cov_outcome_r, n_cov_ancova,
                   n_measurements, icc_type, reverse_user_es_adj, user_pval_adj, ci_level)
  .a <- .recycle_rows(list(
    user_es_original_measure_adj = user_es_original_measure_adj,
    user_es_adj = user_es_adj, user_se_adj = user_se_adj,
    user_ci_lo_adj = user_ci_lo_adj, user_ci_up_adj = user_ci_up_adj,
    n_exp = n_exp, n_nexp = n_nexp, n_sample = n_sample, n_cases = n_cases,
    n_controls = n_controls, baseline_risk = baseline_risk,
    baseline_risk_entered = baseline_risk_entered,
    small_margin_prop = small_margin_prop, sd_iv = sd_iv,
    unit_increase_iv = unit_increase_iv, unit_type = unit_type,
    cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova,
    n_measurements = n_measurements, icc_type = icc_type,
    reverse_user_es_adj = reverse_user_es_adj, user_pval_adj = user_pval_adj,
    ci_level = ci_level), n_row, "es_from_user_adj")
  list2env(.a, environment())
  len <- n_row
  # the quantile of the interval entered (95% when its level is blank)
  p_ci <- .ci_p(ci_level)
  # a group larger than n_sample gives no estimate (tB-03, .arm_above_total(), internal_guards.R)
  arm_big <- .arm_above_total(n_exp, n_nexp, n_sample, "es_from_user_adj", names(formals(sys.function())))
  n_sample[arm_big] <- NA_real_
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
    .ci_width(user_ci_lo_adj, user_ci_up_adj) / (2 * qnorm(p_ci)),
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

  # See es_from_user_crude(): the target folded and validated (jD-05)
  target <- .user_target(unique(user_es_target_measure_adj), "user_es_target_measure_adj")

  # See es_from_user_crude() and .user_normalise_type().
  typ <- .user_normalise_type(user_es_original_measure_adj)
  orig_type <- typ$type
  orig_entered <- orig_type
  known_types <- .known_es_types()
  # See es_from_user_crude(): .user_type_before_ci() (kA-07), .user_ratio_nonpos() (kA-01)
  orig_type <- .user_type_before_ci(typ, orig_type, target, user_es_adj, user_ci_lo_adj,
                                    user_ci_up_adj)
  ratio_nonpos <- .user_ratio_nonpos(orig_entered, user_es_adj)

  # See es_from_user_crude() above: the se is derived from the ci only when the
  # user left that cell blank, but the estimate is rebuilt on the log scale
  # whenever it is missing, so that it is the geometric and not the arithmetic
  # centre of the reported bounds.
  ratio_ci_ok <- orig_type %in% c("or", "rr", "irr", "hr") & !ratio_nonpos &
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
      .ci_width(log_lo, log_up) / (2 * qnorm(p_ci[ratio_from_ci])),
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
    se_val[ratio_lo_zero] <- half / qnorm(p_ci[ratio_lo_zero])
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
    rd_se <- (rd_up - rd_lo) / (2 * qnorm(p_ci[nnt_ci]))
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
                               user_ci_lo_adj, user_ci_up_adj, es_val, se_val, p_ci)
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
  # The p-value of an adjusted ratio or risk difference printed without a standard error or an
  # interval (2026-12-31), read as or_pval, rr_pval and rd_pval are (.user_pval_se())
  pse <- .user_pval_se(ifelse(typ$blank %in% TRUE, target, orig_type), es_val, se_val, user_pval_adj)
  se_from_p <- pse$read
  se_val[se_from_p] <- pse$se[se_from_p]
  # A value with an empty label is a value of the measure requested (the passthrough). Under
  # d, g, r or z, one without a usable standard error or interval is read as that measure
  # typed, so that it takes the standard error a typed value takes (Q6 of 2026-11-07, the
  # main session's ruling Q-F2-4, mD-01's principle); with a standard error it is still
  # passed through unchanged.
  blank_no_se <- typ$blank %in% TRUE & !is.na(es_val) & is.na(se_val) &
    target %in% c("d", "g", "r", "z")
  orig_type[blank_no_se] <- target

  # (a ratio of 0 or less has no log: it keeps its natural type, see .user_ratio_nonpos())
  irr_with_se <- which(orig_type == "irr" & !is.na(se_val) & !ratio_nonpos)
  if (length(irr_with_se) > 0) {
    es_val[irr_with_se] <- log(es_val[irr_with_se])
    orig_type[irr_with_se] <- "logirr"
  }

  hr_with_se <- which(orig_type == "hr" & !is.na(se_val) & !ratio_nonpos)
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

  # See es_from_user_crude(): the values entered, and the rows each refusal takes (I-1)
  entered <- !is.na(es_val)
  has_var <- !is.na(se_val)
  refused <- list()
  passthrough_idx <- which(!has_known_type & !is.na(es_val))
  # See es_from_user_crude(): a label that names no measure is refused (Q2 = A).
  pt0 <- passthrough_idx
  passthrough_idx <- .user_refuse_unknown_label(passthrough_idx, typ, "adj")
  refused$label_unknown <- setdiff(pt0, passthrough_idx)
  pt0 <- passthrough_idx
  passthrough_idx <- .user_refuse_other_measure(passthrough_idx, orig_type, target, "adj",
                                                raw = typ$raw)
  refused$other_measure <- setdiff(pt0, passthrough_idx)
  # See es_from_user_crude(): a blank type cannot be right in a log column.
  if (length(passthrough_idx) > 0 && target %in% c("logor", "logrr", "logirr", "loghr")) {
    warning(paste0(
      length(passthrough_idx), " user_es_adj row(s) carry a blank ",
      "user_es_original_measure_adj under a ratio measure and were not passed through: ",
      "the requested column is on the log scale, and a value of unknown scale cannot ",
      "be right there (2.5 read as log(OR) is an OR of 12.2). Type the value as '",
      sub("^log", "", target), "' (natural scale) or '", target, "' (log scale)."),
      call. = FALSE)
    refused$label_blank <- passthrough_idx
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
    refused$label_blank <- c(refused$label_blank, blank_vr)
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
    refused$scale <- passthrough_idx
    passthrough_idx <- integer(0)
  }
  # See es_from_user_crude(): the range of the measure each value is read as.
  dom <- .user_domain_rows(orig_type, target, es_val, has_known_type, passthrough_idx,
                           "adj", .user_icc_floor(n_measurements, n_sample, icc_type))
  passthrough_idx <- setdiff(passthrough_idx, dom$out)
  # See es_from_user_crude(): the rows whose interval is the one the study printed
  handed <- rep(FALSE, len)
  if (length(passthrough_idx) > 0) {
    # See es_from_user_crude() and .user_passthrough_ci() (kA-04).
    pci <- .user_passthrough_ci(es_val, se_val, user_ci_lo_adj, user_ci_up_adj, p_ci)
    handed[passthrough_idx] <- pci$read[passthrough_idx]
    res[[target]][passthrough_idx] <- es_val[passthrough_idx]
    res[[paste0(target, "_se")]][passthrough_idx] <- se_val[passthrough_idx]
    res[[paste0(target, "_ci_lo")]][passthrough_idx] <- pci$lo[passthrough_idx]
    res[[paste0(target, "_ci_up")]][passthrough_idx] <- pci$up[passthrough_idx]
    edge_pt <- intersect(passthrough_idx, dom$edge)
    for (v in paste0(target, c("_se", "_ci_lo", "_ci_up"))) res[[v]][edge_pt] <- NA_real_
  }

  # See es_from_user_crude(): a value outside the range of its measure reaches its branch as
  # missing (kA-01)
  es_conv <- replace(es_val, dom$out, NA_real_)
  se_conv <- replace(se_val, dom$out, NA_real_)
  # See es_from_user_crude(): a binary value printed in the other direction is reversed before
  # its conversion (wB-01 of 2026-12-04)
  rev_in <- .user_rev_input(reverse_user_es_adj, has_known_type, orig_type)
  es_conv <- .user_rev_value(es_conv, orig_type, rev_in)
  # See es_from_user_crude(): the reasons of the branches and the refused tables
  why <- list(reason = rep(NA_character_, len), needs = rep(NA_character_, len),
              df = rep(NA_real_, len))
  fit_ref <- NULL
  for (es_type in unique(orig_type[has_known_type])) {
    idx <- which(has_known_type & orig_type == es_type)
    if (length(idx) == 0) next

    # as in es_from_user_crude(): the ratio as entered, for the table reconstructions, and
    # the warnings that name rows re-signalled on the rows of the data (jC-04)
    converted <- withCallingHandlers(.mcv_remap_rows(.with_fit_rec(
      .fit_slot_of(es_type),
      .fit_rec_user(orig_entered[idx], user_es_adj[idx], user_ci_lo_adj[idx],
                    user_ci_up_adj[idx], user_se_adj[idx], rev = rev_in[idx],
                    pval = ifelse(se_from_p, user_pval_adj, NA_real_)[idx], p = p_ci[idx]),
      .dispatch_user_conversion(
      original_type = es_type,
      es_val = es_conv[idx], se_val = se_conv[idx],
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
      unit_type = unit_type[idx],
      # a d or a g of the adjusted scope is read on the model's residual df (kA-03), and an
      # adjusted md is standardized with the covariate-outcome correlation (hB-10)
      n_cov_ancova = n_cov_ancova[idx], target = target, cov_outcome_r = cov_outcome_r[idx]
    )), idx, route = "user_input_adj"),
    mcv_row_warning = function(w) fit_ref <<- .user_keep_fit_refusal(fit_ref, w))

    if (!is.null(converted)) {
      why <- .user_keep_why(why, converted, idx)
      for (col in names(converted)) {
        if (col == "info_used") next
        if (!col %in% names(res)) res[[col]] <- rep(NA_real_, len)
        res[[col]][idx] <- converted[[col]]
      }
    }
  }

  # See es_from_user_crude(): the inputs of Mathur's d beside an r or a z read under another
  # formula (jH-08, H-C6-4)
  .warn_unread_mathur_inputs(ifelse(has_known_type & orig_type %in% c("r", "z"), es_conv, NA_real_),
                             rep_len(cor_to_smd, len), sd_iv, unit_increase_iv)

  # restore user ci on the entered measure
  pres <- .user_preserved_ci(user_es_original_measure_adj,
                              user_ci_lo_adj, user_ci_up_adj,
                              es_val, se_val, p_ci)
  pres <- .user_rev_pres(pres, rev_in)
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
      if (prefix == target) handed[idx_p] <- pres$user_gave_ci[idx_p]
    }
  }

  # See es_from_user_crude(): a d, g, r or z without a usable standard error (Q6), its
  # record (interface I-1), and under dw / gw the d / g columns that summary() reads
  nse <- .user_no_se(res, orig_type, es_val, se_val, target, has_known_type,
                     n_exp, n_nexp, n_sample, "adj",
                     smd_to_cor = smd_to_cor, smd_var = smd_var, cor_to_smd = cor_to_smd,
                     sd_iv = sd_iv, unit_increase_iv = unit_increase_iv, unit_type = unit_type,
                     cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova,
                     blank = typ$blank, dom = dom)
  res <- .user_within_mirror(nse$res, target)
  # the direction of the value entered: every estimate of the output reversed by its column
  # (.user_reverse_output()); a type without direction keeps its value, and the route says so
  res <- .user_reverse_output(res, reverse_user_es_adj %in% TRUE & !rev_in, prop_to_es)
  .user_reverse_warn(reverse_user_es_adj, ifelse(typ$blank, target, typ$type), target, "adj")
  # no estimate on a row whose group is larger than n_sample (tB-03)
  res <- .blank_route_rows(res, arm_big)
  # See es_from_user_crude(): the quantile of each interval the route built (I-A6)
  handed[nse$rec$row] <- FALSE
  ci_crit <- .user_ci_crit(res, target, handed)

  # See es_from_user_crude(): the canonical type, NA for an empty or unread label
  # (audit 2026-11-06, nB-08).
  attr(res, "measure") <- typ$type
  # See es_from_user_crude(): the d or g with a standard error read with n_sample alone (QH1)
  attr(res, "arms_from_n_sample") <- has_known_type & orig_type %in% c("d", "g") & has_var &
    .smd_native_arms(es_val, n_exp, n_nexp, n_sample)$equal_split & !arm_big
  # See es_from_user_crude(): what the route made of every value entered (I-1), and whether the
  # study's standard error gives the estimate of a value without one whose cause reads the sizes
  # (cB-01, .user_se_lifts())
  rec <- .user_record(
    res, target, "adj", typ, orig_type, has_known_type, entered, has_var,
    se_entered = !is.na(user_se_adj), refused = refused, dom = dom, why = why,
    fit_ref = fit_ref, q6 = nse$rec, ci_crit = ci_crit, br_entered = baseline_risk_entered,
    se_from_p = se_from_p)
  rec <- .user_record_arm_above_total(rec, arm_big)
  attr(res, "user_no_se") <- .user_se_lifts(rec, "adj", target, function(k) {
    at <- function(v) if (length(v) == len) v[k] else v
    na_k <- rep(NA_real_, length(k))
    es_from_user_adj(
      user_es_original_measure_adj = at(user_es_original_measure_adj),
      user_es_adj = es_val[k], user_se_adj = .user_stand_in_se(es_val[k]),
      user_ci_lo_adj = na_k, user_ci_up_adj = na_k, user_es_target_measure_adj = target,
      n_exp = at(n_exp), n_nexp = at(n_nexp), n_sample = at(n_sample), n_cases = at(n_cases),
      n_controls = at(n_controls), baseline_risk = at(baseline_risk_entered),
      small_margin_prop = at(small_margin_prop), or_to_rr = at(or_to_rr), or_to_cor = at(or_to_cor),
      smd_to_cor = at(smd_to_cor), cor_to_smd = at(cor_to_smd), rr_to_or = at(rr_to_or),
      alpha_to_es = alpha_to_es, icc_to_es = icc_to_es, prop_to_es = prop_to_es,
      omega_to_es = omega_to_es, smd_var = at(smd_var), sd_iv = at(sd_iv),
      unit_increase_iv = at(unit_increase_iv), unit_type = at(unit_type),
      cov_outcome_r = at(cov_outcome_r), n_cov_ancova = at(n_cov_ancova),
      n_measurements = at(n_measurements), icc_type = at(icc_type))
  }, es = es_val)
  return(res)
}
