##############################################################################
# Guards against arithmetically impossible dispersion / interval inputs.
#
# Two failure modes recur across the es_from_*() family. Both come from an input
# that is impossible rather than merely implausible, and neither admits a
# sensible recovery:
#
#  * a non-positive standard deviation or standard error. Where the route
#    divides by it, the effect size comes back sign-flipped while the mean
#    difference it was built from keeps its own sign, so md = +4 returns
#    d = -2 with a perfectly healthy-looking positive d_se, and nothing
#    downstream can notice. Where the route only propagates it, the negative
#    standard error survives into the output and becomes a negative sampling
#    variance, that is, a wrong-signed inverse-variance weight, with no other
#    signal at all.
#  * a transposed confidence interval (ci_lo > ci_up). Its width, taken as
#    ci_up - ci_lo, is negative and feeds both of the paths above.
#
# They are therefore neutralised on entry rather than patched route by route.
# .positive_or_na() blanks a non-positive dispersion, .nonneg_or_na() blanks a
# negative one while keeping an exact zero (the paired-difference variances need
# that weaker predicate; see its comment), and .ci_width() takes the width as an
# absolute value: a transposed interval describes the same interval, so its width
# is the same and it yields the same result as the correctly ordered one.
# .ci_lower() / .ci_upper() (a pmin/pmax pair) do the matching job for interval
# bounds that are passed through to the output rather than recomputed from a
# standard error.
#
# Route new code through these helpers instead of writing the guard inline. The
# defect has the same shape on every route that takes a dispersion or an
# interval, and a single audited entry point is what keeps it from being fixed
# on some of them and missed on the rest. tests/testthat/test-input-guards.R
# sweeps all of those routes and asserts that none can be made to produce a sign
# flip, a negative standard error or a transposed output CI.
#
# These are guards against impossible input, not quality checks. Inside
# convert_df() the same values are also reported by the Tier-1 validation
# (.validate_input_data()), which flags them and, under the default
# correct_inputs = TRUE, sets them to NA before any route runs. The guards are
# what protects a direct call to an exported es_from_*() function, and
# convert_df(correct_inputs = FALSE), where that validation preserves the raw
# values on purpose.
##############################################################################

# A standard deviation or standard error must be strictly positive; zero is
# rejected as well as negative, since dividing by it yields Inf rather than an
# effect size. NA in, NA out.
.positive_or_na <- function(x) {
  if (is.null(x) || length(x) == 0) return(x)
  # finiteness is required too: an Inf SD divided by gave an exact-zero effect size
  # with an ordinary finite SE, which Tier-2 category A could not see either
  ifelse(is.finite(x) & x > 0, x, NA_real_)
}

# A group size given to an exported route (n_exp, n_nexp, n_sample): a group of 0 or fewer
# participants is missing, so the route computes what it computes without that size (Q-P2-1
# of the audit of 2026-11-06, decided by the maintainer on 2026-11-07). Sampling variances
# need sizes of at least 1 (an SD at least 2), and the routes gave plausible finite numbers
# from impossible ones: es_from_student_t() at n_exp = -60 beside 50 returned d = 0.121
# with an SE of 0.051, where 60 and 50 give 0.402. convert_df() blanks such a size at Tier 1
# under correct_inputs = TRUE (V52, V2), so this reaches direct calls (metaumbrella among
# them) and correct_inputs = FALSE. Every exported route that takes a group size calls it
# first; tests/testthat/test-input-guards.R checks, route by route, that a size of 0 or -60
# gives what a missing one gives. A size that a route DERIVES (n_sample - n_exp in
# .fill_arms()) is not refused here: an arm of 0 derived from n_exp = n_sample is the
# user's own entry (B-04 of the audit of 2026-11-02).
# A size given as text or as a factor is an error naming the argument (audit 2026-11-07,
# mB-02): .positive_or_na() read '40' as missing in silence (is.finite('40') is FALSE),
# so a route returned d without an SE, or nothing, where it used to stop. It is not
# converted either: a factor's codes are not its labels. Numbers and logical NA go on.
.size_or_na <- function(x) {
  if (!is.null(x) && length(x) && !is.numeric(x) && !is.logical(x)) {
    arg <- paste(deparse(substitute(x)), collapse = "")
    caller <- tryCatch(sys.call(-1L)[[1L]], error = function(e) NULL)
    fn <- if (is.name(caller)) {
      as.character(caller)
    } else if (is.call(caller) && length(caller) == 3L &&
               as.character(caller[[1L]]) %in% c("::", ":::")) {
      as.character(caller[[3L]])
    } else ""
    .stop_not_numeric(x, arg, fn)
  }
  .positive_or_na(x)
}

# The error of an input that must be numeric and was given as text, a factor or another object:
# it names the route and the argument (audit 2026-11-07, mB-02, for the group sizes; lot 4 of
# 2.0.2, yC-02, for every numeric input of an exported route).
.stop_not_numeric <- function(x, arg, fn) {
  kind <- if (is.factor(x)) "a factor" else if (is.character(x)) "text" else
    paste0("an object of class '", class(x)[1L], "'")
  shown <- unique(as.character(x))
  shown <- shown[!is.na(shown)]
  stop(if (nzchar(fn)) paste0(fn, "(): ") else "", "the '", arg, "' argument must be ",
       "numeric, and it was given as ", kind,
       if (length(shown)) {
         paste0(" ('", paste(shown[seq_len(min(3L, length(shown)))], collapse = "', '"), "')")
       } else "",
       ".", call. = FALSE)
}

# The numeric inputs of an exported route, read on its first line (lot 4 of 2.0.2). `arg_names`
# lists the route's numeric formals (statistics, dispersions, counts, sizes, correlations); `env`
# is the route's environment(), `fn` its name. Two rules:
# - an input given as text, as a factor or as any object that is neither numeric nor logical
#   stops the call with the error of .stop_not_numeric() (yC-02). A factor was read by the codes
#   of its levels: es_from_cohen_d(cohen_d = factor("0.5"), ...) gave d = 1. A logical NA goes on.
#   convert_df() types its columns before the routes, so it never reaches this error;
# - it returns TRUE when every numeric input given has length 0 (x2): the route then returns
#   .route_empty(), a table of 0 rows with its columns, where it stopped on an error of
#   data.frame(). An input of length 0 beside one of length 2 stays the recycling error.
.numeric_inputs <- function(arg_names, env, fn) {
  given <- arg_names[vapply(arg_names, function(nm) {
    !eval(call("missing", as.name(nm)), envir = env)
  }, logical(1))]
  if (!length(given)) return(FALSE)
  vals <- mget(given, envir = env)
  for (nm in given) {
    v <- vals[[nm]]
    if (!is.null(v) && length(v) && !is.numeric(v) && !is.logical(v)) .stop_not_numeric(v, nm, fn)
  }
  nn <- !vapply(vals, is.null, logical(1))
  any(nn) && all(lengths(vals[nn]) == 0L)
}

# The table of 0 rows of an exported route called with inputs of length 0 (lot 4 of 2.0.2, x2):
# the route `f` called again on one row of NA (each argument given with length 0 replaced by one
# NA of its type, the others as given), of which 0 rows are kept, so the columns and their types
# are those of a row the route computes. The call is silent and leaves the session as it was
# (the four environments of the notes and records are restored, as in .guidance_quietly()).
.route_empty <- function(f, env) {
  fm <- setdiff(names(formals(f)), "...")
  given <- fm[vapply(fm, function(nm) !eval(call("missing", as.name(nm)), envir = env), logical(1))]
  args <- lapply(mget(given, envir = env), function(v) {
    if (is.null(v) || length(v)) return(v)
    if (is.character(v)) NA_character_ else if (is.logical(v)) NA else NA_real_
  })
  envs <- list(.mcv_notices, .icc_notices, .or_rr_fit_env, .linreg_stat_env)
  snap <- lapply(envs, function(e) as.list(e, all.names = TRUE))
  on.exit(for (k in seq_along(envs)) {
    e <- envs[[k]]
    rm(list = setdiff(ls(e, all.names = TRUE), names(snap[[k]])), envir = e)
    for (nm in names(snap[[k]])) assign(nm, snap[[k]][[nm]], envir = e)
  }, add = TRUE)
  out <- suppressWarnings(suppressMessages(do.call(f, args)))
  out <- as.data.frame(out)
  out[0, , drop = FALSE]
}

# A standard deviation, unlike a standard error that is divided by, may legitimately be
# exactly zero, so the paired-difference variances need ">= 0, else NA" rather than the
# strict predicate above. Two callers depend on the difference: the mean-change wrappers
# zero the baseline slot by construction (es_from_mean_change_sd() passes both arms'
# mean_pre_sd = 0, es_from_mean_change_sd_single_group() passes mean_pre_sd_exp = 0), so
# .positive_or_na() there would blank the entire mean-change family.
#
# What must be neutralised is a NEGATIVE SD. It flips the sign of the cross term in
# var(post - pre) = (sd_pre^2 + sd_post^2 - 2*r*sd_pre*sd_post)/n, so the route returns a
# wrong-but-finite variance whose standard error is positive and plausible and whose CI
# is correctly ordered: none of the three properties tests/testthat/test-input-guards.R
# sweeps for can see it, and the reported weight is out by up to a factor of 3.
#
# This is the predicate .single_group_pre_post_to_smd() and .pooled_pre_post_to_smd()
# already write out inline for the standardizing SDs (R/internal_multiple_formulas.R);
# it is promoted here so the md/mdw arithmetic sitting beside them uses the same one
# rather than a second copy of it. A non-finite value is neutralised as well, exactly as
# the kernel does. NA in, NA out.
.nonneg_or_na <- function(x) {
  if (is.null(x) || length(x) == 0) return(x)
  ifelse(is.finite(x) & x >= 0, x, NA_real_)
}

# Bounded statistics read by the exported routes. convert_df() refuses these values at
# input validation but blanks them only under correct_inputs = TRUE, and a direct call
# sees no validation at all, so out-of-range values reached the arithmetic (audit
# 2026-10-07):
#   .open_cor_or_na(): a correlation strictly inside (-1, 1). cov_outcome_r divides by
#     sqrt(1 - R^2) and multiplies the variance by (1 - R^2): |R| = 1 gave d = 0 with
#     SE = 0 (an infinite weight) on nine ANCOVA routes, and |R| > 1 a NaN.
#   .etasq_or_na(): an eta-squared in [0, 1). 1 gave d = Inf, above 1 a NaN.
# A negative F goes through .nonneg_or_na() (its square root was a NaN).
.open_cor_or_na <- function(r) {
  if (is.null(r) || length(r) == 0) return(r)
  ifelse(!is.na(r) & abs(r) >= 1, NA_real_, r)
}
.etasq_or_na <- function(x) {
  if (is.null(x) || length(x) == 0) return(x)
  ifelse(!is.na(x) & (x < 0 | x >= 1), NA_real_, x)
}

# Normalises one per-arm direction flag. An unsigned statistic -- an F, or a two-sided
# p-value -- carries no direction, so the routes that invert one assume both arms moved
# the same way unless the caller says otherwise. These flags are how the caller says
# otherwise, and they are optional: absent means "not reversed", which is the assumption
# the routes made before they existed, so an existing call is unaffected.
#
# `x` is NULL when the argument was missing at the call site. A scalar is recycled, as
# every other per-row argument in the package is, and an incompatible length is an error
# rather than a silent recycle: a direction flag that lands on the wrong row flips the
# sign of that row's effect size, which is exactly the failure these guards exist to stop.
# NA means "not stated", which is the same instruction as absent.
.arm_direction_flag <- function(x, n, arg_name) {
  if (is.null(x) || length(x) == 0) return(rep(FALSE, n))
  if (length(x) != n) {
    if (length(x) != 1) {
      stop("'", arg_name, "' has length ", length(x), " but ", n,
           " effect sizes were requested.", call. = FALSE)
    }
    x <- rep(x, n)
  }
  # a flag given as text is read as convert_df() reads its cell ("yes" was read FALSE in silence:
  # yC-01 of the verification of the change-t and Mann-Whitney batches, 2026-11-29)
  .read_flag_argument(x, arg_name)
}

# A baseline risk is the proportion of cases in the non-exposed group, so it must lie
# in [0, 1). Anything else is neutralised to NA. NA in, NA out.
#
# The upper bound is exclusive, unlike the [0, 1] range check flag V11 applies to the
# same column, because the value here is not merely reported but divided by. Grant's
# conversions are OR = RR(1 - BR)/(1 - RR*BR) and RR = OR/(1 - BR + BR*OR), and at
# BR = 1 the first has a zero numerator factor while the second collapses to
# OR/OR = 1: es_from_or_se(or = 2, logor_se = 0.2, baseline_risk = 1,
# or_to_rr = "grant") returns logrr = 0 with logrr_se exactly 0, an infinite
# inverse-variance weight. BR = 0 is kept, being the rare-disease limit where both
# conversions become the identity (logrr = logor, SE preserved), which is correct
# rather than degenerate.
#
# This is a guard rather than a flag because convert_df() range-checks the column
# (V11, internal_flags.R) but all 13 exported routes taking baseline_risk are callable
# directly and bypass it entirely, and correct_inputs = FALSE preserves a bad value on
# purpose so the user can inspect it. Unguarded, a baseline_risk of 1.5 or 20 makes
# both (1 - BR) and (1 - RR*BR) negative, so their ratio stays positive and finite:
# the route then returns a plausible-looking effect size with a negative standard
# error and a transposed confidence interval, and says nothing. Without this guard:
#   es_from_rr_se(rr = 2, logrr_se = 0.2, baseline_risk = 20,  "grant") -> se = -0.00527
#   es_from_or_se(or = 2, logor_se = 0.2, baseline_risk = 1.5, "grant") -> se = -0.04177
# both with lo > up. That is the failure class this file exists to close, and a
# finiteness test cannot catch it because every value involved is finite.
.baseline_risk_or_na <- function(x) {
  if (is.null(x) || length(x) == 0) return(x)
  ifelse(!is.na(x) & (!is.finite(x) | x < 0 | x >= 1), NA_real_, x)
}

# Full width of an interval, robust to transposed bounds.
.ci_width <- function(ci_lo, ci_up) abs(ci_up - ci_lo)

# A p-value that cannot be inverted.
#
# p <= 0 -- what "p < .001" becomes when it is transcribed as a number -- sends the
# inverted statistic to +Inf on every route: the t/F/point-biserial/paired-t routes
# then return d = Inf with se = Inf, and the ratio routes an se of exactly 0, i.e. an
# infinite inverse-variance weight. Neutralised on every p-value route, so that the
# exported routes (called directly by metaumbrella) behave as convert_df() does and
# do not depend on the caller's own screening.
#
# p > 1 is not a p-value and is neutralised on every route. It is NOT a harmless
# boundary on the statistic-inverting routes: qt(p / 2, df, lower.tail = FALSE) is
# NEGATIVE for p / 2 > 0.5, so p = 1.5 came back as a sign-flipped effect size with
# an ordinary-looking standard error (d = -0.175, se = 0.259 at n = 30/30), which
# convert_df(correct_inputs = FALSE) then flagged [INVALID] and pooled anyway.
#
# p = 1 is degenerate only where the standard error is recovered as |estimate / z|:
# qnorm(1/2) = 0, so se = Inf and the interval is unbounded (or, rr, rd, md,
# ancova_md, mean_change, linreg_b). On the routes that invert p into a STATISTIC
# (student t, ANOVA F, ANCOVA t/F, paired t, point-biserial, chi-square) p = 1 is the
# ordinary boundary t = 0 / chi-square = 0 -- an effect size of exactly zero with a
# finite standard error -- and is kept; `se_from_ratio = FALSE` selects that case.
.pval_or_na <- function(p, se_from_ratio = TRUE) {
  if (is.null(p) || length(p) == 0) return(p)
  bad <- !is.na(p) & (p <= 0 | p > 1 | (se_from_ratio & p >= 1))
  ifelse(bad, NA_real_, p)
}

# Lower / upper bound of an interval, robust to transposed bounds. Used where
# the bounds are handed straight to the output instead of being rebuilt from a
# standard error.
.ci_lower <- function(ci_lo, ci_up) pmin(ci_lo, ci_up, na.rm = FALSE)
.ci_upper <- function(ci_lo, ci_up) pmax(ci_lo, ci_up, na.rm = FALSE)


# ---- unit_type -------------------------------------------------------------
#
# `unit_type` says whether `unit_increase_iv` is expressed in standard-deviation
# units or in the raw units of the independent variable. It is read in exactly one
# place, as `ifelse(unit_type == "sd", unit_increase_iv * sd_iv, unit_increase_iv)`
# in .cor_to_smd()/.cor_to_smd_vec(), and only on the `cor_to_smd = "mathur"` route.
# Any value other than "sd" therefore selects raw units, a typo included.
#
# The shipped default is "raw_scale". Six @param blocks document "sd" or "raw_scale"
# and two document "sd" or "value", so a user following ?convert_df could type a value
# that worked only by accident. All three names are accepted, with "value" and
# "raw_scale" as synonyms both meaning "already in raw units", and anything else is
# rejected rather than quietly behaving like "raw_scale".
#
# The argument stops; a column warns and is neutralised to NA. That asymmetry is the
# convention in this package: an argument is one decision by the analyst and can be
# fixed on the spot, whereas one bad cell must never abort a whole convert_df() run.
# The dipietrantonj and prop routes warn per row for the same reason.
#
# The column has to be neutralised rather than merely reported, because convert_df()
# hands it straight on to the exported es_from_*() routes, which validate their own
# argument and stop. Warning while leaving 'banana' in place would turn a per-row
# warning into a hard error two calls later: the run aborts anyway, with a message
# naming the wrong layer. NA is the right replacement, since it is already the
# internal "not supplied" value, and every non-"sd" value means raw units, which is
# exactly what the warning says those rows will get.
#
# The accepted set is built from what the repository actually uses, not from the
# documentation. A census found four spellings in real use: raw_scale (67 uses), sd
# (29), value (8) and raw_data (4). The last appears nowhere in the docs and works
# only because everything that is not "sd" means raw units, and
# tests_save/checked/test-ES-COR.R passes it, so all four are accepted.
#
# What the guard catches is a value intended as "sd" that is not spelled "sd", such
# as "SD". That produces raw units, and it is the only direction in which this
# argument can go wrong unnoticed.
.unit_type_values <- function() c("sd", "raw_scale", "value", "raw_data")

# Case and surrounding spaces are folded first (audit 2026-11-02, Q3): "SD" and " sd"
# are the most common spellings of "sd", and they used to be read as raw units, i.e. the
# Mathur d divided by sd_iv with no error. The folded value is RETURNED, so a caller must
# use the return value (unit_type <- .validate_unit_type(unit_type)); a caller that only
# validates would accept "SD" and still compare the unfolded string against "sd".
# A value that is still unreadable after folding is an error for the argument. For a
# column (column = TRUE), convert_df() reads the cells through .read_method_column()
# below, which leaves the row without an estimate; this branch only warns and blanks the
# cell, for a caller that hands the column on cell by cell.
.validate_unit_type <- function(x, arg_name = "unit_type", column = FALSE) {
  if (is.null(x) || length(x) == 0) return(invisible(x))
  raw <- x
  x <- .fold_option(x)
  bad_i <- !is.na(x) & !(x %in% .unit_type_values())
  if (!any(bad_i)) return(invisible(x))
  bad <- unique(as.character(raw[bad_i]))
  msg <- paste0("'", paste(bad, collapse = "', '"), "' not in tolerated values for the '",
                arg_name, "' argument. Possible inputs are: ",
                paste0("'", .unit_type_values(), "'", collapse = ", "),
                " ('value', 'raw_data' and 'raw_scale' are synonyms).")
  if (column) {
    warning(msg, " Those cells are set to missing.", call. = FALSE)
    x[bad_i] <- NA
    return(invisible(x))
  }
  stop(msg, call. = FALSE)
}

# ---- Per-row method columns and the matching arguments (audit 2026-11-02, Q3) ----------
#
# convert_df() reads nine formula options from a column of the dataset when one is
# present (?convert_df, "Choosing a conversion formula study by study"). A cell is read
# like the argument: case and surrounding spaces folded, the synonyms the routes accept
# kept. Before, a cell such as 'Cooper' or 'Viechtbauer' stopped the whole run inside a
# route, a factor column could not take the argument in its blank cells, and
# pre_post_to_smd as a factor reached the routes as its integer codes.
#
# The accepted spellings are the ones each route's own check accepts (aliases included);
# tests/testthat/test-audit-2026-11-02b-fx5.R calls every listed value through
# convert_df(), so a value a route refuses would show there.
.method_option_values <- function() {
  list(
    rr_to_or        = c("metaumbrella", "transpose", "grant", "dipietrantonj"),
    or_to_rr        = c("metaumbrella_cases", "metaumbrella_exp", "transpose", "grant",
                        "dipietrantonj"),
    or_to_cor       = c("bonett", "pearson", "digby", "lipsey_cooper"),
    smd_to_cor      = c("viechtbauer", "lipsey_cooper"),
    smd_var         = c("borenstein", "hedges_olkin", "hedges-olkin", "viechtbauer"),
    smd_denom       = c("pooled", "glass", "control", "glass_robust", "control_robust"),
    pre_post_to_smd = c("bonett", "morris_drm", "cooper", "morris_dz", "morris_dav"),
    cor_to_smd      = c("viechtbauer", "cooper", "mathur"),
    unit_type       = .unit_type_values()
  )
}

# What the messages list for each option, aliases in parentheses. (The unit_type entry is
# assigned apart: tests/testthat/test-method-defaults-consistency.R reads every quoted
# string assigned to unit_type in the sources as a spelling of the option.)
.method_option_labels <- function() {
  labs <- c(
    rr_to_or        = "'metaumbrella', 'transpose', 'grant', 'dipietrantonj'",
    or_to_rr        = "'metaumbrella_cases', 'metaumbrella_exp', 'transpose', 'grant', 'dipietrantonj'",
    or_to_cor       = "'bonett', 'pearson', 'digby', 'lipsey_cooper'",
    smd_to_cor      = "'viechtbauer', 'lipsey_cooper'",
    smd_var         = "'borenstein', 'hedges_olkin' (alias 'viechtbauer')",
    smd_denom       = "'pooled', 'glass' (alias 'control'), 'glass_robust' (alias 'control_robust')",
    pre_post_to_smd = "'bonett', 'morris_drm' (alias 'cooper'), 'morris_dz', 'morris_dav'",
    cor_to_smd      = "'viechtbauer', 'cooper', 'mathur'"
  )
  labs[["unit_type"]] <- "'sd', 'raw_scale' (aliases 'value', 'raw_data')"
  labs
}

# Fold a formula option: a factor becomes its labels, case and surrounding spaces are
# folded, and an empty cell is missing.
.fold_option <- function(x) {
  out <- tolower(trimws(as.character(x)))
  out[!is.na(out) & !nzchar(out)] <- NA_character_
  out
}

# A formula option given as an argument of convert_df(): one readable value, returned
# folded. Anything else stops on one line that names the argument.
.validate_method_argument <- function(value, arg_name) {
  allowed <- .method_option_values()[[arg_name]]
  if (length(value) != 1L) {
    stop("The '", arg_name, "' argument must be a single value (a different value per ",
         "row goes in a column of the dataset named '", arg_name, "').", call. = FALSE)
  }
  folded <- .fold_option(value)
  if (is.na(folded) || !folded %in% allowed) {
    stop("'", as.character(value), "' not in tolerated values for the '", arg_name,
         "' argument. Possible inputs are: ", .method_option_labels()[[arg_name]], ".",
         call. = FALSE)
  }
  folded
}

# A formula option given as a column of the dataset: each cell folded, a blank cell
# filled with the (validated) argument. A cell still unreadable is replaced by the
# argument so that no route stops on it, and is returned in `bad`: convert_df() then
# gives the row no effect size and says so (maintainer's decision Q3: an unreadable
# cell must not be read as some other formula, raw units of unit_type included).
.read_method_column <- function(cells, arg_name, default) {
  allowed <- .method_option_values()[[arg_name]]
  raw <- as.character(cells)
  out <- .fold_option(cells)
  out[is.na(out)] <- default
  bad <- !out %in% allowed
  out[bad] <- default
  list(values = out, bad = bad, raw = raw)
}

# The arguments of convert_df() that apply to the whole dataset and are read inside its
# with(x, ...) route calls. A column of the dataset with one of these names would take
# the argument's place there (audit 2026-11-02, G-03), so convert_df() sets such a column
# aside during the route calls. tests/testthat/test-audit-2026-11-02b-fx5.R walks the
# body of convert_df() and fails if a with() call reads a formal missing from this list.
.convert_df_with_arguments <- function() {
  c("max_asymmetry", "pool_sd", "prop_to_es", "alpha_to_es", "omega_to_es",
    "alpha_se_source", "omega_se_source", "icc_to_es", "icc_agreement_se",
    "sem_to_es", "sem_df", "med_to_mean")
}

# A logical argument of convert_df(): a single TRUE or FALSE, else one line naming it.
.validate_flag_argument <- function(value, arg_name) {
  if (length(value) != 1L) {
    stop("The '", arg_name, "' argument must be a single TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(value) || is.na(value)) {
    stop("'", paste(as.character(value), collapse = "', '"), "' not in tolerated values ",
         "for the '", arg_name, "' argument. It must be TRUE or FALSE.", call. = FALSE)
  }
  value
}

# yates_chisq is also a column of the dataset, whose cells .check_data() reads as
# TRUE / FALSE from TRUE/FALSE, 1/0, yes/no, y/n and t/f in any case: the argument
# accepts the same spellings, so one value means one thing in both places (audit
# 2026-11-02, G-13: 'yes' was read as NA, then as no correction).
.validate_yates_argument <- function(value) {
  key <- if (length(value) == 1L) tolower(trimws(as.character(value))) else NA_character_
  if (!is.na(key) && key %in% c("1", "true", "t", "yes", "y")) return(TRUE)
  if (!is.na(key) && key %in% c("0", "false", "f", "no", "n")) return(FALSE)
  stop("'", paste(as.character(value), collapse = "', '"), "' not in tolerated values ",
       "for the 'yates_chisq' argument. It must be TRUE or FALSE (1/0 and yes/no are ",
       "also read, as in the column of the same name).", call. = FALSE)
}

# A single value among the options of an argument, else one line naming it. Case and
# surrounding spaces are folded, as for the formula options (.fold_option()): the options
# are lower-case codes, so a folded value can only be the option it spells (Q5 of the audit
# of 2026-11-06, decided by the maintainer on 2026-11-07: 'Raw' was an error here while
# 'Viechtbauer' was read).
.validate_choice_argument <- function(value, arg_name, choices) {
  if (length(value) != 1L) {
    stop("The '", arg_name, "' argument must be a single value. Possible inputs are: ",
         paste0("'", choices, "'", collapse = ", "), ".", call. = FALSE)
  }
  folded <- .fold_option(value)
  if (is.na(folded) || !folded %in% choices) {
    stop("'", paste(as.character(value), collapse = "', '"), "' not in tolerated values ",
         "for the '", arg_name, "' argument. Possible inputs are: ",
         paste0("'", choices, "'", collapse = ", "), ".", call. = FALSE)
  }
  folded
}

# The same folding for an option of an exported route called directly (alpha_to_es,
# omega_to_es, icc_to_es, agreement_se, sem_to_es, sem_df): a single value is folded, and
# the route then checks it as before. Anything else is returned as given, for the route's
# own check to refuse.
.fold_choice <- function(value) {
  if (length(value) == 1L && !is.na(value)) .fold_option(value) else value
}

# A numeric argument of an exported function that is not a route (digits, tolerance,
# level...): a single finite number inside [lower, upper] (an open end when lower_open /
# upper_open), a whole number when `whole`, else one line that names the argument (broad
# audit of 59f8bb0, hX-04: NA, a text or a vector reached an internal error of R, or was
# read as something else without a word). Returns the value.
.validate_number_argument <- function(value, arg_name, lower = -Inf, upper = Inf,
                                      lower_open = FALSE, upper_open = FALSE,
                                      whole = FALSE) {
  ok <- length(value) == 1L && is.numeric(value) && !is.na(value) && is.finite(value)
  if (ok) {
    ok <- (if (lower_open) value > lower else value >= lower) &&
      (if (upper_open) value < upper else value <= upper) &&
      (!whole || value == round(value))
  }
  if (!ok) {
    kind <- if (whole) "whole number" else "number"
    lo <- if (is.finite(lower)) {
      paste0(if (lower_open) "above " else "of ", format(lower), if (lower_open) "" else " or more")
    } else ""
    up <- if (is.finite(upper)) {
      paste0(if (upper_open) "below " else "of ", format(upper), if (upper_open) "" else " or less")
    } else ""
    rng <- paste(c(lo, up)[nzchar(c(lo, up))], collapse = " and ")
    what <- paste0("single ", kind, if (nzchar(rng)) paste0(" ", rng) else "", ".")
    if (length(value) == 0L) {
      stop("The '", arg_name, "' argument is empty. It must be a ", what, call. = FALSE)
    }
    stop("'", paste(as.character(value), collapse = "', '"), "' not in tolerated values ",
         "for the '", arg_name, "' argument. It must be a ", what, call. = FALSE)
  }
  value
}


# ---- Row recycling ----------------------------------------------------------------
#
# Every exported route is documented as vectorised, and the package convention
# (es_from_pearson_r(), es_from_cronbach_alpha(), the single-group pre/post routes) is
# to recycle a length-1 argument to the row count and to error on any other mismatch.
# Several routes did neither: they subset a per-row argument by index, or fed it to an
# ifelse() whose length follows its TEST, so a scalar n_exp beside a vector of means
# blanked d/g from row 2 onward while md stayed populated, a scalar first argument
# collapsed every row onto row 1's estimate beside each row's own SE, and a scalar
# reverse flag or baseline_rate did the same (AUDIT-2026-09-07, fix plan item 10).
# convert_df() was never affected (data.frame columns are full length); direct callers
# and metaumbrella are. One helper, so the rule is written once.
#
# `args` is a named list of the per-row arguments; each is returned at length n.
.n_rows <- function(...) {
  lens <- lengths(list(...))
  if (length(lens) == 0L) return(0L)
  max(lens)
}

# Recycle the length-1 per-row arguments of the calling route to the longest one, in the
# route's own frame, leaving missing arguments missing (the routes fill those with NA
# afterwards). The OR routes took their row count from `or` alone, so a scalar `or` beside
# a vector SE / CI / p-value / t-statistic reached .es_from_d() with mismatched lengths and
# stopped with an internal message naming 'd_se' (audit 2026-09-13, P2-10). `env` is the
# route's environment(); `arg_names` lists its per-row formals (never the per-call method
# arguments such as or_to_rr, which are recycled separately by the route).
.recycle_present_args <- function(arg_names, env, fn) {
  present <- arg_names[vapply(arg_names, function(nm) {
    !eval(call("missing", as.name(nm)), envir = env)
  }, logical(1))]
  if (length(present) == 0L) return(invisible(0L))
  vals <- mget(present, envir = env)
  n <- max(lengths(vals))
  vals <- .recycle_rows(vals, n, fn)
  list2env(vals, envir = env)
  invisible(n)
}

.recycle_rows <- function(args, n, fn) {
  for (nm in names(args)) {
    v <- args[[nm]]
    if (is.null(v) || length(v) == n) next
    if (length(v) == 1L) {
      args[[nm]] <- rep(v, n)
      next
    }
    stop(sprintf(paste0("%s(): the length of the '%s' argument (%d) is neither 1 nor ",
                        "the number of rows (%d)."), fn, nm, length(v), n), call. = FALSE)
  }
  args
}


# A covariate count below zero. n_cov_ancova / n_covariates are subtracted from the
# residual df, so a negative value ADDS degrees of freedom: the ANCOVA d/g interval
# narrows and Hedges' J moves, and on the regression routes r and its SE both shift
# (rp = 0.188 at n_covariates = -100 against 0.278 at 0). convert_df() refuses such a
# cell at Tier-1; the exported routes take it here, as NA, on a direct call.
.q_or_na <- function(q) ifelse(!is.na(q) & q < 0, NA_real_, q)

# A route that adds a statistic of its own (a CI, a p-value, a regression t, the margins
# of es_from_or()) to a ratio or a risk difference also returns the NNT that
# es_from_or_se() / es_from_rr_se() / es_from_rd_se() derive from the bare estimate and
# the baseline risk. That NNT needs no standard error and is exempt from the SE
# requirement under measure = "nnt", so on a row without the route's statistic it
# repeated the bare NNT of the SE route: one estimate was counted up to five times in
# n_estimations / info_measure, and an RR-only row was selected under the name
# "logreg_t" (audit 2026-10-07). `no_own` marks the rows where the route's own
# statistic gave no standard error.
.blank_nnt <- function(es, no_own) {
  no_own <- no_own %in% TRUE
  if (!any(no_own)) return(es)
  for (v in c("nnt", "nnt_se", "nnt_ci_lo", "nnt_ci_up")) {
    if (!is.null(es[[v]])) es[[v]][no_own] <- NA_real_
  }
  es
}

# Warning handler for the block of route calls in convert_df(): drops base R's "NaNs
# produced" (in English or in the session's language), which the routes raise on rows
# whose degrees of freedom are 0 or negative although the result is NA or discarded, and
# shows each other warning once however many routes raise it.
.route_warning_filter <- function() {
  seen <- character(0)
  nan_msgs <- unique(c("NaNs produced", gettext("NaNs produced", domain = "R")))
  function(w) {
    msg <- conditionMessage(w)
    if (msg %in% nan_msgs || msg %in% seen) invokeRestart("muffleWarning")
    seen <<- c(seen, msg)
  }
}

# A warning that names rows by their position in the vectors the signalling function
# received (audit of 2026-11-15, jC-04 / jI-07: a route called on a subset of the rows, as
# the user routes call es_from_or_se() on the rows of one type, named "row 1" for row 3 of
# the data). `build` turns a vector of row numbers into the message, so a caller that knows
# the row numbers of the data re-signals the same warning on them with .mcv_remap_rows().
# `record` (optional) is a data.frame with a column `row` (the same positions) that a
# collector, such as convert_df(), can keep instead of showing the warning.
.mcv_row_warning <- function(rows, build, record = NULL) {
  cond <- structure(class = c("mcv_row_warning", "warning", "condition"),
                    list(message = build(rows), call = NULL, rows = rows, build = build,
                         record = record))
  warning(cond)
}

# Evaluate `expr`, in which the positions 1, 2, ... stand for the rows `idx` of the data,
# and re-signal every mcv_row_warning raised there on those rows. `route` (optional) replaces
# the column `route` of the record, so that a collector names the route the user sees (the
# user routes pass "user_input_crude" / "user_input_adj" for the es_from_or_se() they call).
.mcv_remap_rows <- function(expr, idx, route = NULL) {
  withCallingHandlers(expr, mcv_row_warning = function(w) {
    rec <- w$record
    if (!is.null(rec) && "row" %in% names(rec)) rec$row <- idx[rec$row]
    if (!is.null(rec) && !is.null(route)) rec$route <- route
    .mcv_row_warning(idx[w$rows], w$build, rec)
    invokeRestart("muffleWarning")
  }, mcv_row_message = function(m) {
    .mcv_row_message(idx[m$rows], m$build)
    invokeRestart("muffleMessage")
  })
}

# The same for a note shown as a message (broad audit of 59f8bb0, hX-09: the or_to_cor
# fallback note of es_from_or_se(), called by the user routes on the rows of one type, named
# "row(s) 1, 2" for rows 4 and 5 of the data). A route signals it with .mcv_row_message();
# .mcv_remap_rows() re-signals it on the caller's rows, and an uncaught one prints as a
# message().
.mcv_row_message <- function(rows, build) {
  cond <- structure(class = c("mcv_row_message", "message", "condition"),
                    list(message = paste0(build(rows), "\n"), call = NULL, rows = rows,
                         build = build))
  message(cond)
}

# The spread a plotted error bar gives its group (an SD for an SD bar, an SE for an SE bar), as
# every reader of a plotted bar reads it: the mean of the half-widths it shows, plotted mean -
# lower end and upper end - plotted mean, the one half-width shown when the other end is blank, NA
# without the plotted mean or without an end. The routes keep it only above 0 (.positive_or_na()).
# Read by the routes of plotted means (es_from_plot_means(), es_from_plot_ancova_means()), by
# pool_arms() and by the input check of plotted bars: three readings written apart disagreed until
# the second correction round of the broad audit of 59f8bb0 (gE-02, gE-01, point 1 of L2's handoff).
.bar_half_width <- function(m, lo, up) {
  h_lo <- m - lo
  h_up <- up - m
  ifelse(is.na(h_lo), h_up, ifelse(is.na(h_up), h_lo, (h_lo + h_up) / 2))
}

# A group without spread: equal first and third quartiles, or an equal minimum and maximum, on the
# same row, with EVERY other quantile the group gives (median, quartiles, minimum, maximum) at the
# same value. Only then is its SD 0 at any size, so an SD of 0 beside it is kept (the maintainer's
# answer Q-L2-1 of 2026-11-21 to gE-07): read by the check of zero SDs of the input checks and by
# pool_arms(), which writes the SD of 0 a conversion of such a group gives (Q-L2-5 of the second
# correction round of the broad audit, one rule for both). Equal quartiles beside a range of 0 to 12
# are not a group without spread: the five-number median route reads an SD above 0 there, and
# equal quartiles out of order beside a larger minimum are not one either (fB-01 of the
# verification of 2026-11-22, interface I-F1 of its third correction round). An infinite value
# equals nothing. `m`, the endpoint mean of the group when the caller has it: a group without spread
# has its mean at that value, within the rounding of the printed mean (.print_pad()), so a mean of 3
# beside quartiles 0 / 0 / 0 is no such group (Q-M3-3 of the third correction round, decided by the
# main session: the rule of fB-01, every value given is read, the mean included). Returns by_q (the
# quartiles) and by_r (the minimum and maximum, where the quartiles do not say it).
.flat_arm <- function(q1, q3, med, lo, hi, m = NULL) {
  same <- function(v, ref) is.na(v) | v == ref
  near <- function(v, ref) {
    if (is.null(v)) return(TRUE)
    ok <- is.finite(v)
    pad <- rep(0, length(v))
    if (any(ok)) pad[ok] <- .print_pad(v[ok])
    is.na(v) | (ok & abs(v - ref) <= pad + 1e-12)
  }
  by_q <- is.finite(q1) & is.finite(q3) & q1 == q3 & same(med, q1) & same(lo, q1) & same(hi, q1) &
    near(m, q1)
  by_r <- !by_q & is.finite(lo) & is.finite(hi) & lo == hi & same(med, lo) & same(q1, lo) & same(q3, lo) &
    near(m, lo)
  list(by_q = by_q, by_r = by_r)
}

# ---- A group larger than the whole sample (tB-03 of the submission audit of 2.0.2) ----
#
# A group size larger than n_sample is not a design: a trial of several groups has n_exp + n_nexp
# different from n_sample, never one group above it. It is an input error, and often a call written
# by position for an older order of the arguments: es_from_pearson_r(0.3, 10, 150), written for
# es_from_pearson_r(pearson_r, sd_iv, n_sample) of 2.0.0, read 10 as n_sample and 150 as n_exp,
# and gave the standard error of r of 10 participants (0.303 for 0.075), without a word. The routes
# that compute an estimate on n_sample in that case give no estimate on such a row (the three
# correlation routes, the four linear regression routes, the four odds ratio routes and the two
# user routes; found by their formals, audit/2026-12-08-v203-cran/prep/10_tb03_sweep.R), and
# es_from_or(), which hands its sizes to es_from_or_se() (its odds ratio alone did not read
# n_sample, but the route it calls refuses the row, and the row is named under its own name). A route
# calls .arm_above_total() once its sizes are recycled: it names the rows, their values and the
# order of the route's arguments up to its group sizes, and returns the rows. The route then sets
# n_sample to missing on them, so that a route it calls does not name them again, and empties its
# output there with .blank_route_rows(). Inside convert_df() the input checks set both sizes to
# missing first under correct_inputs = TRUE, so there the rule acts under FALSE only.
.arm_above_total <- function(n_exp, n_nexp, n_sample, fn, args) {
  len <- max(length(n_exp), length(n_nexp), length(n_sample))
  num <- function(x) {
    rep_len(if (is.null(x) || !length(x)) NA_real_ else suppressWarnings(as.numeric(x)), len)
  }
  ne <- num(n_exp); nn <- num(n_nexp); ns <- num(n_sample)
  big_e <- !is.na(ne) & !is.na(ns) & ne > ns
  big_n <- !is.na(nn) & !is.na(ns) & nn > ns
  big <- big_e | big_n
  rows <- which(big)
  if (length(rows)) {
    vals <- paste0(ifelse(big_e[rows], paste0("'n_exp' = ", ne[rows]), paste0("'n_nexp' = ", nn[rows])),
                   ifelse(big_e[rows] & big_n[rows], paste0(" and 'n_nexp' = ", nn[rows]), ""),
                   " beside 'n_sample' = ", ns[rows])
    k <- max(match(c("n_sample", "n_exp", "n_nexp"), args), na.rm = TRUE)
    call_txt <- paste0(fn, "(", paste(args[seq_len(k)], collapse = ", "),
                       if (k < length(args)) ", ..." else "", ")")
    .mcv_row_warning(rows, function(r) paste0(
      fn, "(): a group cannot be larger than the whole sample, so row(s) ",
      paste0(r, " (", vals, ")", collapse = ", "), " give no effect size. Check these values, ",
      "and the order of the arguments in a call written by position: ", call_txt))
  }
  big
}

# The output of a route emptied on the rows `rows` (logical): every numeric column but the sizes
# the route hands back. Read by the routes of .arm_above_total().
.blank_route_rows <- function(res, rows) {
  rows <- which(rows %in% TRUE)
  if (!length(rows) || !is.data.frame(res)) return(res)
  keep <- c("n_exp", "n_nexp", "n_sample", "n_cases", "n_controls")
  for (k in setdiff(names(res), keep)) {
    if (is.numeric(res[[k]])) res[[k]][rows] <- NA_real_
  }
  res
}

# ---- the level of an interval --------------------------------------------------------------
# A confidence level as a proportion: read as a percentage (99) or a proportion (0.99), a label
# such as "90%" or "MDC90" by its number, a blank as 0.95. NA for a text without a number, with a
# warning that names the argument `what` and what it `gives`. Shared by sdc_level (.sdc_z(),
# R/es_from_SEM.R) and ci_level (.ci_p(), below).
.read_level <- function(level, what, gives) {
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
    warning("'", what, "' could not be read (", paste(unique(level[unreadable]), collapse = ", "),
            "); ", gives, ".", call. = FALSE)
  }
  big <- !is.na(lv) & lv > 1
  lv[big] <- lv[big] / 100
  lv[blank] <- 0.95
  lv
}

# The probability of the quantile an entered interval is read with, from its level (`ci_level`,
# 95 when blank): exactly .975 for 95, so that a sheet without the column gives the results it
# gave, .995 for 99. A level below 50 (the critical value typed in place of the level, as for
# sdc_level) or of 100 and above is no confidence level: NA, hence no standard error, and never
# the 95% reading. Every route and check that reads an entered interval takes its quantile here.
.ci_p <- function(level) {
  if (is.null(level) || !length(level)) return(.975)
  lv <- .read_level(level, "ci_level", "the interval gives no standard error for that row")
  p <- 1 - (1 - lv) / 2
  p[!is.na(lv) & abs(lv - 0.95) < 1e-9] <- .975
  p[is.na(lv) | lv < 0.5 | lv >= 1] <- NA_real_
  p
}

# the same for the rows of a data frame, .975 when it has no ci_level column
.ci_p_of <- function(x) {
  if (is.null(x) || !("ci_level" %in% colnames(x))) return(rep(.975, NROW(x)))
  suppressWarnings(.ci_p(x[["ci_level"]]))
}
