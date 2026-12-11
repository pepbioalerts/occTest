#(occTest 2.0) ====
# Tests for addTest()/reTest(): adding user-defined tests and recomputing scores (paper, Example 5).

test_that("reTest adds a new testMethod and recomputes the testType score", {
  out <- run_toy()
  n <- nrow(out)
  #deterministic new test: flag the first record only
  myNewTest <- data.frame(humanDetection_myInventedTest_test = c(TRUE, rep(FALSE, n - 1)))
  newOut <- reTest(occTest_result = out, my_new_test = myNewTest)
  expect_true('humanDetection_myInventedTest_test' %in% names(newOut))
  expect_equal(nrow(newOut), n)
  #new score = mean of the old humanDetection tests and the new one
  cols <- grep('^humanDetection_.*_test$', names(newOut), value = TRUE)
  expected <- rowMeans(as.data.frame(lapply(newOut[, cols], as.numeric)), na.rm = TRUE)
  expected[is.nan(expected)] <- NA
  expect_equal(newOut$humanDetection_score, expected)
  #record 1: hii FALSE + new TRUE -> 0.5 ; record 40: hii TRUE + new FALSE -> 0.5
  expect_equal(newOut$humanDetection_score[newOut$toyID == 1], 0.5)
  expect_equal(newOut$humanDetection_score[newOut$toyID == 40], 0.5)
  #other scores are unchanged
  kept <- out$Exclude == 0
  expect_equal(newOut$geoOutliers_score[kept], out$geoOutliers_score[kept])
})

test_that("addTest refuses test types unknown to occTest", {
  out <- run_toy()
  bad <- data.frame(myType_myTest_test = rep(TRUE, nrow(out)))
  expect_error(addTest(out, bad))
})
