## icc_type as extraction sheets write it (audit 2026-09-27, B-1 and B-9). COLIVE's
## dropdown labels ('agreement - ICC(2,1)', 'consistency - ICC(3,1)', 'non precise')
## raised V49 on 36 of 36 ICCs because the key glued each label into one word, and a
## test-retest r coded as an ICC got the generic V49 text. Compound labels now resolve
## part by part, "not reported" is a blank, and a correlation gets its own message.

.q <- function(expr) suppressMessages(suppressWarnings(expr))
.icc_flags <- function(d) {
  .q(summary(.q(convert_df(d, measure = "icc", verbose = FALSE, split_adjusted = FALSE)),
             flags = TRUE))
}

test_that("compound labels resolve part by part, and contradictions stay unread", {
  x <- c("agreement - ICC(2,1)", "consistency - ICC(3,1)", "agreement - ICC(A,k)",
         "consistency - ICC(C,k)", "Two-Way Mixed Effects, Consistency, Average Measures",
         "Two-Way Random Effects, Absolute Agreement, Single Measures", "ICC(2, 1)",
         "one-way random", "consistency - average", "ICC - agreement",
         "agreement - ICC(3,1)", "ICC(2,1) - average measures", "banana")
  expect_equal(.icc_type_resolve(x),
               c("agreement", "consistency", "agreement_average", "consistency_average",
                 "consistency_average", "agreement", "agreement", "agreement",
                 "consistency_average", "agreement", NA, NA, NA))
  # two models, or a single and an average unit, in one label: unread, so V49 names it
  expect_equal(.icc_type_unrecognised(x[11:13]), c(TRUE, TRUE, TRUE))
  expect_false(any(.icc_type_unrecognised(x[1:10])))
  # the single-cell spellings the map already knew are untouched
  expect_equal(.normalise_icc_type(c("ICC(2,k)", "Single_fixed_raters", "average"), warn = FALSE),
               c("agreement_average", "consistency", "agreement_average"))
})

test_that("a cell saying the type was not reported is a blank, not an unreadable label", {
  e_acute <- intToUtf8(0xe9)   # built from its code point so this file stays ASCII
  x <- c("non precise", paste0("Non pr", e_acute, "cis", e_acute), "unspecified",
         "Not reported", "NR", "inconnu")
  expect_true(all(.icc_type_is_blank(x)))
  expect_false(any(.icc_type_unrecognised(x)))
  expect_equal(unique(.normalise_icc_type(x, warn = FALSE)), "agreement")
  expect_false(any(.icc_type_is_blank(c("agreement", NA, "", "banana"))))
})

test_that("convert_df() reads COLIVE's labels: no V49, the right model, the average stepped down", {
  d <- data.frame(study_id = paste0("s", 1:5), icc = c(0.80, 0.75, 0.82, 0.90, 0.78),
                  n_sample = 60, n_measurements = 2,
                  icc_type = c("agreement - ICC(2,1)", "consistency - ICC(3,1)", "non precise",
                               "agreement - ICC(A,k)", "agreement - ICC(2,1)"))
  s <- .icc_flags(d)
  expect_false(any(grepl("Unrecognised 'icc_type'", s$flags)))
  # agreement and blank rows carry the agreement note, the consistency row does not
  expect_true(all(grepl("agreement-type SE", s$flags[c(1, 3, 4, 5)])))
  expect_false(grepl("agreement-type SE", s$flags[2]))
  # and the pool now shows the agreement / consistency mix to V43
  expect_true(any(grepl("mixes agreement and consistency|agreement.*consistency", s$flags)))
  # ICC(A,k) is stepped down by Spearman-Brown before the transform
  expect_equal(s$es[4], log(1 - 0.90 / (2 - 0.90)), tolerance = 1e-10)
  # the blank row is stored as a blank, as the user left it
  x <- .q(convert_df(d, measure = "icc", verbose = FALSE, split_adjusted = FALSE))
  expect_true(is.na(attr(x, "raw_data")$icc_type[3]))
})

test_that("V49 keeps contradictory labels and gives a correlation its own message", {
  d <- data.frame(study_id = paste0("s", 1:4), icc = c(0.80, 0.75, 0.82, 0.70),
                  n_sample = 60, n_measurements = 2,
                  icc_type = c("agreement - ICC(3,1)", "Pearson", "r test-retest", "banana"))
  s <- .icc_flags(d)
  expect_true(all(grepl("[UNUSUAL] Unrecognised 'icc_type' value", s$flags, fixed = TRUE)))
  expect_true(all(grepl("It names a correlation, not an ICC type", s$flags[2:3], fixed = TRUE)))
  expect_true(all(grepl("analyse it with measure = 'r' or 'z'", s$flags[2:3], fixed = TRUE)))
  # the other labels keep the message they had, which names the accepted spellings
  expect_false(any(grepl("names a correlation", s$flags[c(1, 4)])))
  expect_true(all(grepl("Use 'agreement' / 'consistency', ICC(2,1) / ICC(3,1)", s$flags[c(1, 4)],
                        fixed = TRUE)))
  # no "; " inside a V49 message: every piece of the merged string is tagged
  pieces <- unlist(strsplit(s$flags, "; "))
  expect_true(all(grepl("^\\[(INFO|UNUSUAL|INVALID)\\]", pieces)))
})
