test_that("all variable-name rows are bolded with all.stats", {
  data("pembrolizumab", package = "reportRmd", envir = environment())
  out <- rm_compactsum(pembrolizumab, xvars = c("age", "sex", "pdl1"),
                       grp = "cohort", all.stats = TRUE, pvalue = FALSE,
                       tableOnly = TRUE)
  expect_equal(unname(attr(out, "bold_cells")[, 1]), c(1, 5, 6))
})

test_that("Cramer's V bootstrap CI contains the estimate", {
  x <- factor(rep(c("a", "b", "a", "b"), c(40, 10, 10, 40)))
  y <- factor(rep(c("u", "u", "v", "v"), c(40, 10, 10, 40)))
  set.seed(1)
  out <- calc_CramerV(chi_test_rm(table(x, y)))
  expect_equal(unname(out[1]), 0.6)
  expect_true(out[2] <= out[1] && out[1] <= out[3])
})

test_that("row percentages ignore missing values correctly", {
  d <- data.frame(g = rep(c("A", "B"), each = 10),
                  x = c(rep(c("p", "q", "r"), 3), NA, NA, NA,
                        rep(c("p", "q", "r"), 2), "p", "q"))
  out <- rm_compactsum(d, xvars = "x", grp = "g", percentage = "row",
                       pvalue = FALSE, tableOnly = TRUE)
  expect_equal(out[["A (n=10)"]][2:4], c("3 (50%)", "3 (50%)", "3 (60%)"))
  expect_equal(out[["B (n=10)"]][2:4], c("3 (50%)", "3 (50%)", "2 (40%)"))
})

test_that("two-level variable with a leading NA is summarised", {
  d <- data.frame(g = rep(c("A", "B"), each = 5), x = c(NA, rep("yes", 9)))
  out <- rm_compactsum(d, xvars = "x", grp = "g", pvalue = FALSE,
                       tableOnly = TRUE)
  expect_equal(out$Covariate, "x - yes")
  expect_equal(out$Missing, 1)
})

test_that("tests run when one grouping level has no data", {
  set.seed(2)
  d <- data.frame(g = rep(c("A", "B", "C"), each = 10),
                  x = c(rnorm(10), rep(NA, 10), rnorm(10, 1)))
  expect_no_error(rm_compactsum(d, xvars = "x", grp = "g", effSize = TRUE,
                                tableOnly = TRUE))
  out <- rm_compactsum(d, xvars = "x", grp = "g", use_mean = TRUE,
                       effSize = TRUE, tableOnly = TRUE)
  expect_false(grepl("Inf", out[["Effect Size (95% CI)"]]))
})

test_that("arguments can be passed as variables from a calling function", {
  data("pembrolizumab", package = "reportRmd", envir = environment())
  f <- function(dc) {
    rm_compactsum(pembrolizumab, xvars = "sex", grp = "cohort",
                  digits.cat = dc, pvalue = FALSE, tableOnly = TRUE)
  }
  expect_equal(f(2)[[2]], "36 (38.30%)")
})

test_that("full = FALSE is ignored without grp", {
  data("pembrolizumab", package = "reportRmd", envir = environment())
  out <- rm_compactsum(pembrolizumab, xvars = "age", full = FALSE,
                       tableOnly = TRUE)
  expect_equal(ncol(out), 2)
})

test_that("small groups do not stop the effect size bootstrap", {
  set.seed(3)
  d <- data.frame(g = rep(c("A", "B"), c(3, 20)), x = rnorm(23))
  expect_no_error(suppressWarnings(
    rm_compactsum(d, xvars = "x", grp = "g", use_mean = "x", effSize = TRUE,
                  tableOnly = TRUE)))
  expect_no_error(suppressWarnings(
    rm_compactsum(d, xvars = "x", grp = "g", effSize = TRUE,
                  tableOnly = TRUE)))
})

test_that("a covariate named group_var does not affect other summaries", {
  d <- data.frame(g = rep(c("A", "B"), each = 6),
                  group_var = rep(c("A", "B"), 6), v = c(1:6, 11:16))
  out <- rm_compactsum(d, xvars = c("v", "group_var"), grp = "g",
                       pvalue = FALSE, tableOnly = TRUE)
  expect_equal(out[["A (n=6)"]][1], "3.5 (2.2-4.8)")
  expect_equal(ncol(out), 4)
})

test_that("no tests are reported when a group has one observation", {
  set.seed(4)
  d <- data.frame(g = rep(c("A", "B"), each = 8),
                  x = c(rnorm(8), 1.2, rep(NA, 7)),
                  b = c(rbinom(8, 1, .5), 1, rep(NA, 7)))
  for (v in c("x", "b")) {
    out <- rm_compactsum(d, xvars = v, grp = "g", effSize = TRUE,
                         tableOnly = TRUE)
    expect_false("p-value" %in% names(out))
  }
  expect_no_error(rm_compactsum(d, xvars = "x", grp = "g", use_mean = TRUE,
                                effSize = TRUE, tableOnly = TRUE))
})

test_that("show.sumstats labels are formatted correctly", {
  d <- data.frame(g = rep(c("A", "B"), each = 5), s = rep(c("M", "F"), 5),
                  dt = as.Date("2020-01-01") + 0:9)
  out <- suppressMessages(
    rm_compactsum(d, xvars = c("s", "dt"), grp = "g", show.sumstats = TRUE,
                  all.stats = TRUE, pvalue = FALSE, tableOnly = TRUE))
  expect_equal(out$Covariate[1:2], c("s - M n (%)", "dt"))
})
