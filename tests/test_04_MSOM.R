
library(testthat)

source("examples/04_MSOM.R")

test_that("Test MSOM", {
  expect_s4_class(out, "SMSE")

  # Numbers as of December 22, 2026. Strays leave population 1 and are counted once in population 2
  expect_equal(round(max(out@p_wild[, 1, 49], na.rm = TRUE), 3), 0.667)
  expect_equal(round(max(out@p_wild[, 2, 49], na.rm = TRUE), 3), 0.007)
})
