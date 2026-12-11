#(occTest 2.0) ====
# "Known properties" test of the full workflow.
# occTest() is run on the toy example (inst/ext/toy, see data-raw/make_toy.R), where each record
# has been designed to trigger (or not) a given test. The expected results are listed in
# tests/testthat/fixtures/toy_expected.csv (the truth table).
# If a code change modifies how a test behaves, these tests tell which record and which test changed.
# Runs offline in a few seconds.

test_that("occTest runs offline on the toy example and does not write in the working directory", {
  testthat::local_mocked_bindings(download.file = no_network, .package = 'utils')
  filesBefore <- list.files(getwd(), all.files = TRUE, recursive = FALSE)
  s2Before <- sf::sf_use_s2()
  out <- run_toy(refresh = TRUE)
  filesAfter <- list.files(getwd(), all.files = TRUE, recursive = FALSE)
  expect_s3_class(out, 'occTest')
  expect_equal(filesAfter, filesBefore)
  #(occTest 2.0) the user's sf s2 setting is not modified by occTest
  expect_equal(sf::sf_use_s2(), s2Before)
})

test_that("occTest output keeps the input records, order and columns", {
  out <- run_toy()
  occ <- toy_occ()
  expect_equal(class(out), c('occTest', 'data.frame'))
  expect_equal(nrow(out), nrow(occ))
  expect_equal(out$toyID, occ$toyID)
  expect_true(all(names(occ) %in% names(out)))
  #settings are attached to the output
  expect_named(attr(out, 'Settings'), c('tableSettings', 'analysisSettings', 'writeoutSettings'))
})

test_that("occTest output respects the naming conventions and value types", {
  out <- run_toy()
  testCols <- grep('_test$', names(out), value = TRUE)
  scoreCols <- grep('_score$', names(out), value = TRUE)
  #*_test columns are logical
  for (cc in testCols) expect_true(is.logical(out[[cc]]) || all(is.na(out[[cc]])), label = cc)
  #scores are proportions
  for (cc in scoreCols) {
    sc <- out[[cc]]
    expect_true(is.numeric(sc) || all(is.na(sc)), label = cc)
    expect_true(all(is.na(sc) | (sc >= 0 & sc <= 1)), label = cc)
  }
  #each <testType>_score is the mean of its <testType>_<method>_test columns (records kept for testing)
  kept <- out[out$Exclude == 0, ]
  for (cc in scoreCols) {
    tt <- sub('_score$', '', cc)
    cols <- grep(paste0('^', tt, '_.*_test$'), names(kept), value = TRUE)
    expected <- rowMeans(as.data.frame(lapply(kept[, cols, drop = FALSE], as.numeric)), na.rm = TRUE)
    expected[is.nan(expected)] <- NA
    expect_equal(as.numeric(kept[[cc]]), as.numeric(expected), label = cc)
  }
})

test_that("every test in the output is documented in fieldMetadata (used by occFilter)", {
  out <- run_toy()
  m <- readRDS(system.file('ext/fieldMetadata.rds', package = 'occTest'))
  doc <- paste(m$testType, m$method, sep = '_')
  performed <- sub('_test$', '', grep('_test$', names(out), value = TRUE))
  expect_equal(setdiff(performed, doc), character(0))
})

test_that("toy records get the expected (designed) results", {
  out <- run_toy()
  truth <- utils::read.csv(toy_paths()$expected, stringsAsFactors = FALSE)
  for (i in seq_len(nrow(truth))) {
    id <- truth$toyID[i]
    col <- truth$column[i]
    lab <- paste0('toyID ', id, ': ', col, ' ', truth$value[i])
    #bounds on scores: columns ending in '>=' or '<='
    if (grepl('>=$', col)) {
      v <- toy_value(out, id, sub('>=$', '', col))
      expect_true(!is.na(v) && v >= as.numeric(truth$value[i]), label = paste(lab, '| got', v))
      next
    }
    if (grepl('<=$', col)) {
      v <- toy_value(out, id, sub('<=$', '', col))
      expect_true(!is.na(v) && v <= as.numeric(truth$value[i]), label = paste(lab, '| got', v))
      next
    }
    expect_true(col %in% names(out), label = paste(col, 'exists in the output'))
    v <- toy_value(out, id, col)
    expected <- truth$value[i]
    if (expected %in% c('TRUE', 'FALSE')) {
      expect_identical(as.logical(v), as.logical(expected), label = paste(lab, '| got', v))
    } else {
      expect_equal(as.numeric(v), as.numeric(expected), label = paste(lab, '| got', v))
    }
  }
})

test_that("the coastal record is moved to the nearest land cell (occTest 2.0 bug fix)", {
  out <- run_toy()
  occ <- toy_occ()
  r37out <- out[out$toyID == 37, ]
  r37in <- occ[occ$toyID == 37, ]
  #coordinates changed by less than 1.5 cells (0.05 deg) and the original ones are kept
  expect_false(isTRUE(all.equal(c(r37out$decimalLongitude, r37out$decimalLatitude),
                                c(r37in$decimalLongitude, r37in$decimalLatitude))))
  expect_lt(abs(r37out$decimalLongitude - r37in$decimalLongitude), 0.075)
  expect_lt(abs(r37out$decimalLatitude - r37in$decimalLatitude), 0.075)
  expect_equal(r37out$y_original, r37in$decimalLatitude)
})
