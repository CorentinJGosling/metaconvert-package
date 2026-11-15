## Audit of 2026-11-02 (second round), documentation fixes (corrector FXD): H-01, H-02, H-03,
## H-06, H-09, H-12, H-13. Every block fails on d2d8d14 (audit/2026-11-02-audit/fix/FXD/
## proof_pre.txt). The blocks read the roxygen of the R/ files of the tree under test (man/ is
## regenerated at the end), so they are skipped on an installed package, whose R/ holds no
## sources. The expected sections, cards and editions come from the sources named in
## fix/FXD/CHANGES.md (the Cochrane Handbook's chapter 6 contents, web/input.html, the
## 2009 chapter of Borenstein read on its PDF), not from the code.

.fxd_root <- function() {
  r <- tryCatch(getNamespaceInfo(asNamespace("metaConvert"), "path"), error = function(e) "")
  if (length(r) == 1L && nzchar(r) && file.exists(file.path(r, "R", "es_from_stand_SMD.R"))) return(r)
  NA_character_
}
.fxd_lines <- function(...) {
  root <- .fxd_root()
  if (is.na(root)) return(NULL)
  f <- file.path(root, ...)
  if (!file.exists(f)) return(NULL)
  readLines(f, warn = FALSE, encoding = "UTF-8")
}
# every roxygen block of a file, as a named list (name = the object documented below it)
.fxd_blocks <- function(file) {
  L <- .fxd_lines("R", file)
  if (is.null(L)) return(list())
  rox <- grepl("^#'", L)
  r <- rle(rox); ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1L
  out <- list()
  for (k in which(r$values)) {
    txt <- L[starts[k]:ends[k]]
    nxt <- if (ends[k] < length(L)) L[ends[k] + 1L] else ""
    nm <- sub("^\\s*`?([A-Za-z0-9_.]+)`?\\s*(<-|=).*$", "\\1", nxt)
    if (identical(nm, nxt)) nm <- sub("^\"(.*)\"$", "\\1", trimws(nxt))
    out[[length(out) + 1L]] <- structure(txt, object = nm)
    names(out)[length(out)] <- nm
  }
  out
}
.fxd_block <- function(file, object) {
  b <- .fxd_blocks(file)
  b <- b[names(b) == object]
  if (!length(b)) return(character(0))
  paste(b[[1]], collapse = "\n")
}
.fxd_refs <- function(block) sub("(?s).*@references(.*?)(\n#' @[a-z]+.*|$)", "\\1", block, perl = TRUE)
.fxd_examples <- function(block) {
  ex <- sub("(?s).*@examples\n(.*?)(\n#' @[a-z]+.*|$)", "\\1", block, perl = TRUE)
  gsub("(^|\n)#' ?", "\\1", ex)
}
# every R file but internal_flags.R, whose roxygen is internal and whose messages are another
# corrector's
.fxd_files <- function() {
  root <- .fxd_root()
  f <- basename(list.files(file.path(root, "R"), pattern = "\\.R$"))
  setdiff(f, "internal_flags.R")
}
.chapter_2009 <- "Borenstein, M. (2009). Effect sizes for continuous data. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), The handbook of research synthesis and meta-analysis (2nd ed., pp. 221-235). Russell Sage Foundation."

# ---------------------------------------------------------------------------------------
test_that("H-01: the 12.x formula and table numbers are cited with the 2009 chapter that holds them", {
  skip_if(is.na(.fxd_root()), "sources of the package not available")
  n_checked <- 0L
  for (f in .fxd_files()) for (b in .fxd_blocks(f)) {
    txt <- paste(b, collapse = "\n")
    if (grepl("@noRd", txt, fixed = TRUE)) next
    if (!grepl("(table|tables|formula|formulas|eq\\.) 12\\.[0-9]", txt)) next
    n_checked <- n_checked + 1L
    obj <- attr(b, "object")
    # the numbers are those of chapter 12 of the 2nd edition (2009), Borenstein's chapter
    expect_true(grepl(.chapter_2009, txt, fixed = TRUE), info = paste(f, obj, "lacks the 2009 chapter entry"))
    # the 3rd edition (2019) has another chapter 12, so it must not be the entry of such a page
    expect_false(grepl("Valentine, J\\. ?C\\. \\(Eds\\.\\)\\. \\(2019\\)", txt), info = paste(f, obj, "cites 12.x against the 2019 edition"))
    expect_false(grepl("in Cooper\\b", txt), info = paste(f, obj, "keeps 'in Cooper'"))
  }
  # the pages that cite chapter 12: d, the ANCOVA, ANOVA, paired t and correlation routes
  expect_gte(n_checked, 25L)
  # the table 12.3 (ANCOVA) is no longer given for converting the CIs of two group means
  means_ci <- .fxd_block("es_from_ANOVA_means.R", "es_from_means_ci")
  expect_false(grepl("table 12.3", means_ci, fixed = TRUE))
  expect_match(means_ci, "section 6.5.2.2", fixed = TRUE)
})

test_that("H-02: inline citations have an entry in the page's references", {
  skip_if(is.na(.fxd_root()), "sources of the package not available")
  for (obj in c("es_from_means_se_pre_post", "es_from_means_ci_pre_post")) {
    b <- .fxd_block("es_from_PAIRED_MEANS.R", obj)
    # re-pinned on 2026-11-14: the rewritten pages cite "the d_ppc1 of Morris (2008)"
    expect_match(b, "of Morris (2008)", fixed = TRUE)
    expect_match(.fxd_refs(b), "Morris, S. B. (2008). Estimating effect sizes from pretest-posttest-control group designs", fixed = TRUE)
  }
  for (x in list(c("es_from_ANCOVA_MD.R", "es_from_ancova_md_ci"), c("es_from_ANCOVA_MD.R", "es_from_ancova_md_pval"),
                 c("es_from_ETASQ.R", "es_from_etasq"))) {
    b <- .fxd_block(x[1], x[2])
    expect_match(b, "Borenstein, 2009", fixed = TRUE)
    expect_match(.fxd_refs(b), .chapter_2009, fixed = TRUE)
  }
  b <- .fxd_block("es_from_ANOVA_means.R", "es_from_means_ci")
  expect_match(.fxd_refs(b), "Cochrane Handbook for Systematic Reviews of Interventions", fixed = TRUE)
  # ?convert_df cites eleven works and had no references section
  refs <- .fxd_refs(.fxd_block("main_convert_df.R", "convert_df"))
  for (a in c("Becker, B. J. (1988)", "Bhat, B. H., & Beretvas, S. N. (2026)", "Bonett, D. G. (2002)",
              "Deeks, J. J. (2002)", "Hozo, S. P.", "Jacobs, P., & Viechtbauer, W. (2017)",
              "Lai, K., & Kelley, K. (2012)", "Luo, D., Wan, X., Liu, J., & Tong, T. (2018)",
              "Morris, S. B. (2008)", "Chapter 15: Interpreting results", "Wan, X., Wang, W., Liu, J., & Tong, T. (2014)"))
    expect_match(refs, a, fixed = TRUE)
  # the d -> r formula of the book is in its chapter 7 (2009 edition), not in "formulas 54-56"
  b <- .fxd_block("es_from_stand_SMD.R", "es_from_cohen_d")
  expect_false(grepl("formulas 54-56", b, fixed = TRUE))
  expect_match(b, "chapter 7 of\n#' Borenstein et al. (2009)", fixed = TRUE)
  expect_match(.fxd_refs(b), "Rothstein, H. R. (2009). Introduction to meta-analysis", fixed = TRUE)
  expect_false(grepl("(2021)", .fxd_refs(b), fixed = TRUE))
  # the Tutorial vignette lists the works it cites
  tut <- .fxd_lines("vignettes", "Tutorial.Rmd")
  skip_if(is.null(tut), "vignette sources not available")
  i <- grep("^# References", tut)
  expect_length(i, 1L)
  refs <- paste(tut[i:length(tut)], collapse = " ")
  for (a in c("Altman, D. G. (1998)", "Spearman, C. (1904)", "Hunter, J. E., & Schmidt, F. L. (2004)"))
    expect_match(refs, a, fixed = TRUE)
})

test_that("H-03: the Cochrane Handbook sections match the conversion they are cited for", {
  skip_if(is.na(.fxd_root()), "sources of the package not available")
  # chapter 6: 6.3.1 SEs from CIs and P values of difference measures, 6.3.2 of ratio measures,
  # 6.5.2.2 SDs from SEs and CIs of group means
  want <- list(c("es_from_stand_OR.R", "es_from_or_ci", "6.3.2"),
               c("es_from_stand_RR.R", "es_from_rr_ci", "6.3.2"),
               c("es_from_stand_RD.R", "es_from_rd_ci", "6.3.1"),
               c("es_from_stand_RD.R", "es_from_rd_pval", "6.3.1"),
               c("es_from_PAIRED_MEANS.R", "es_from_means_ci_pre_post", "6.5.2.2"),
               c("es_from_PAIRED_SINGLE_GROUP.R", "es_from_means_ci_pre_post_single_group", "6.5.2.2"))
  for (w in want) {
    b <- .fxd_block(w[1], w[2])
    sec <- regmatches(b, gregexpr("[Ss]ection 6\\.[0-9.]*[0-9]", b))[[1]]
    expect_true(length(sec) >= 1L, info = w[2])
    expect_setequal(unique(sub("^[Ss]ection ", "", sec)), w[3])
  }
})

test_that("H-06: the help pages name cards that exist on the input page, not numbered sections", {
  skip_if(is.na(.fxd_root()), "sources of the package not available")
  # the card names of the live page (web/input.html, 'name' fields of its sources array),
  # searched from the tree root upwards (the audited copy lives inside the repository)
  web <- NULL; d <- .fxd_root()
  for (k in 0:4) { f <- file.path(d, "web", "input.html"); if (file.exists(f)) { web <- f; break }; d <- dirname(d) }
  cards <- if (is.null(web)) character(0) else {
    w <- readLines(web, warn = FALSE, encoding = "UTF-8")
    w <- w[grepl("\\{ id: '", w) & grepl("name: ", w)]
    nm <- sub(".*name: (['\"])(.*?)\\1, columns.*", "\\2", w, perl = TRUE)
    gsub("\\\\'", "'", nm)
  }
  seen <- list()
  for (f in .fxd_files()) for (b in .fxd_blocks(f)) {
    txt <- paste(b, collapse = "\n")
    expect_false(grepl("See 'Section [0-9]", txt), info = paste(f, attr(b, "object")))
    m <- regmatches(txt, gregexpr("required input data\\} \\\\tab See '[^\n]*'\\\\cr", txt))[[1]]
    for (s in m) {
      card <- sub(".*See '(.*)'\\\\cr$", "\\1", s)
      seen[[attr(b, "object")]] <- card
      if (length(cards)) expect_true(card %in% cards, info = paste(attr(b, "object"), card))
    }
  }
  expect_gte(length(seen), 75L)
  # two pages pointed to the wrong section even in the old numbering
  expect_identical(seen[["es_from_cohen_d_adj"]], "Adjusted: Cohen's d")
  expect_identical(seen[["es_from_paired_t_single_group"]], "Paired: Paired F- or t-test")
  # the table of see_input_data() names the same cards
  sid <- suppressMessages(suppressWarnings(see_input_data(measure = "all", extension = "data.frame")))
  lid <- sid$list_input_data[!is.na(sid$list_input_data)]
  expect_false(any(grepl("Section [0-9]", lid)))
  on_page <- grepl("https://metaconvert.org/input.html", lid, fixed = TRUE)
  expect_gte(sum(on_page), 70L)
  if (length(cards)) {
    sid_cards <- sub("\\. https://metaconvert.org/input.html$", "", lid[on_page])
    expect_true(all(sid_cards %in% cards), info = paste(setdiff(sid_cards, cards), collapse = ", "))
  }
  ch <- sid$list_input_data[sid$hierarch_name == "cohen_d_adj"]
  expect_identical(ch, "Adjusted: Cohen's d. https://metaconvert.org/input.html")
})

test_that("H-09: the package page says how aggregate_df() combines time points", {
  skip_if(is.na(.fxd_root()), "sources of the package not available")
  b <- .fxd_block("metaConvert.R", "_PACKAGE")
  expect_match(b, "generalized least\n#'   squares under a first-order autoregressive correlation", fixed = TRUE)
  expect_false(grepl("whether they come from several subgroups or from the\n#'   same participants", b, fixed = TRUE))
})

test_that("H-12: no bold in the prose of the help pages and vignettes", {
  skip_if(is.na(.fxd_root()), "sources of the package not available")
  hits <- character(0)
  for (f in .fxd_files()) for (b in .fxd_blocks(f)) {
    txt <- paste(b, collapse = "\n")
    if (grepl("@noRd", txt, fixed = TRUE)) next
    # bold in markdown or Rd; the \bold{} keys of the measure list of the package page are
    # list keys, not prose, and are left alone
    L <- b[grepl("\\*\\*[^*]+\\*\\*|\\\\strong\\{", b)]
    if (length(L)) hits <- c(hits, paste0(f, ": ", L))
  }
  expect_identical(hits, character(0))
  for (v in c("Tutorial.Rmd", "Psychometrics.Rmd")) {
    L <- .fxd_lines("vignettes", v)
    if (is.null(L)) next
    inchunk <- cumsum(grepl("^```", L)) %% 2 == 1
    expect_false(any(grepl("\\*\\*[^*]+\\*\\*|<b>|<strong>", L[!inchunk])), info = v)
  }
  rd <- .fxd_lines("README.Rmd")
  if (!is.null(rd)) expect_false(any(grepl("<b>|\\*\\*[^*]+\\*\\*", rd)))
})

test_that("H-13: the OR examples show the default correlation, or say why it is not used", {
  skip_if(is.na(.fxd_root()), "sources of the package not available")
  # the main OR page gives the margins that or_to_cor = "bonett" reads: no fallback message
  ex <- .fxd_examples(.fxd_block("es_from_stand_OR.R", "es_from_or_se"))
  expect_match(ex, "n_cases", fixed = TRUE)
  expect_match(ex, "baseline_risk", fixed = TRUE)
  expect_silent(eval(parse(text = ex), envir = new.env()))
  # the other pages say what the message and the NA risk difference mean
  for (x in list(c("es_from_stand_OR.R", "es_from_or"), c("es_from_stand_OR.R", "es_from_or_ci"),
                 c("es_from_stand_OR.R", "es_from_or_pval"), c("es_from_stand_OR.R", "es_from_logreg_t"),
                 c("es_from_USER.R", "es_from_user_crude"), c("es_from_USER.R", "es_from_user_adj"))) {
    ex <- .fxd_examples(.fxd_block(x[1], x[2]))
    expect_match(ex, "\"digby\"", fixed = TRUE, info = x[2])
  }
  ex <- .fxd_examples(.fxd_block("es_from_stand_RR.R", "es_from_rr_pval"))
  expect_match(ex, "need baseline_risk", fixed = TRUE)
  # df.haza: the two rows that the input checks flag are described on its page
  b <- .fxd_block("data.R", "df.haza")
  expect_match(b, "row 51", fixed = TRUE)
  # the cells of row 51 were corrected to 40 and 1 on 2026-11-05 (S18): the page no
  # longer describes them
  expect_false(grepl("40.016", b, fixed = TRUE))
  expect_match(b, "row 78", fixed = TRUE)
})
