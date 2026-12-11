#(occTest 2.0) ====
# Regression (stability) test: a snapshot of all the results of occTest on the toy example.
# Any code change that modifies a flag or a score on the toy example makes this test fail and
# shows the difference. If the change is intended, review and accept it with:
#   testthat::snapshot_review('regression-snapshot')   or   testthat::snapshot_accept('regression-snapshot')
# The snapshot is stored in tests/testthat/_snaps/regression-snapshot.md
# Snapshot tests are skipped on CRAN automatically.
# Stochastic machine-learning methods (svm, rf, rfout: they depend on random pseudo-absences and on the
# platform) and the envOutliers score that includes them are left out of the snapshot.

test_that("toy example results are stable", {
  out <- run_toy()
  stochastic <- '^envOutliers_(svm|rf|rfout)_|^envOutliers_score$'
  cols <- c('toyID', 'decimalLongitude', 'decimalLatitude', 'Exclude', 'Reason',
            grep('_test$|_score$', names(out), value = TRUE))
  cols <- cols[!grepl(stochastic, cols)]
  snap <- as.data.frame(out)[, cols]
  #round numbers to avoid floating point noise between platforms
  for (cc in names(snap)) if (is.numeric(snap[[cc]])) snap[[cc]] <- round(snap[[cc]], 4)
  rownames(snap) <- NULL
  expect_snapshot_value(snap, style = 'json2')
})
