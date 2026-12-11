#(occTest 2.0) ====
# Tests for occFilter() on the toy example (known properties) and on the stored example output.

test_that("occFilter returns the documented structure", {
  occTest_output <- readRDS(system.file('ext/output_occTest.rds', package = 'occTest'))
  res <- suppressWarnings(occFilter(occTest_output))
  expect_equal(class(res), c('occFilter', 'list'))
  expect_named(res, c('filteredDataset', 'summaryStats', 'rule'))
  expect_s3_class(res$filteredDataset, 'data.frame')
  expect_s3_class(res$summaryStats, 'data.frame')
  expect_s3_class(res$rule, 'data.frame')
})

test_that("stricter filtering philosophies keep fewer records (strict <= majority <= relaxed)", {
  out <- run_toy()
  kept <- lapply(c('strict', 'majority', 'relaxed'), function(e)
    suppressWarnings(occFilter(out, errorAcceptance = e))$filteredDataset$toyID)
  names(kept) <- c('strict', 'majority', 'relaxed')
  expect_true(all(kept$strict %in% kept$majority))
  expect_true(all(kept$majority %in% kept$relaxed))
  expect_lte(length(kept$strict), length(kept$relaxed))
})

test_that("occFilter never keeps records excluded in the cleaning phase", {
  out <- run_toy()
  res <- suppressWarnings(occFilter(out, errorAcceptance = 'relaxed'))
  expect_false(any(31:36 %in% res$filteredDataset$toyID))
})

test_that("designed outliers are removed with a strict philosophy and core records kept when relaxed", {
  out <- run_toy()
  strict <- suppressWarnings(occFilter(out, errorAcceptance = 'strict'))
  expect_false(any(c(38, 39, 40) %in% strict$filteredDataset$toyID))
  relaxed <- suppressWarnings(occFilter(out, errorAcceptance = 'relaxed'))
  expect_true(all(1:30 %in% relaxed$filteredDataset$toyID))
})

test_that("occFilter works by testType and with errorThreshold", {
  out <- run_toy()
  byType <- suppressWarnings(occFilter(out, by = 'testType', errorThreshold = 0.5))
  expect_true('test' %in% names(byType$rule))
  expect_true(all(byType$rule$errorThreshold == 0.5))
  #record 43 has no date (timeAccuracy score = 1 > 0.5)
  expect_false(43 %in% byType$filteredDataset$toyID)
  #summary statistics: one score per test type and record kept for testing
  expect_equal(nrow(byType$summaryStats), sum(out$Exclude == 0))
})

test_that("occFilter accepts custom thresholds", {
  out <- run_toy()
  custom <- readRDS(system.file('ext/fieldMetadata.rds', package = 'occTest'))
  custom$errorThreshold <- 0.99
  #only the time tests are strict
  custom$errorThreshold[custom$testBlock == 'time'] <- 0
  res <- suppressWarnings(occFilter(out, by = 'testBlock', custom = custom))
  expect_false(any(c(43, 44, 45) %in% res$filteredDataset$toyID))
  expect_true(all(1:30 %in% res$filteredDataset$toyID))
})
