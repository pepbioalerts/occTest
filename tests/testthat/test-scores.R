#(occTest 2.0) ====
# Unit tests for the internal scoring function .gimme.score:
# the score of a testType is the proportion of methods (*_test columns) flagging a record.

test_that(".gimme.score is the row mean of the *_test columns, ignoring NA", {
  x <- data.frame(a_m1_test = c(TRUE, FALSE, TRUE, NA),
                  a_m2_test = c(TRUE, FALSE, FALSE, NA),
                  a_m3_test = c(FALSE, FALSE, NA, TRUE),
                  a_m1_value = c(9, 9, 9, 9))           #non *_test columns are ignored
  expect_equal(occTest:::.gimme.score(x), c(2/3, 0, 0.5, 1))
})

test_that(".gimme.score with a single test returns a numeric vector (occTest 2.0)", {
  x <- data.frame(a_m1_test = c(TRUE, FALSE, NA))
  sc <- occTest:::.gimme.score(x)
  expect_type(sc, 'double')
  expect_equal(sc, c(1, 0, NA))
})

test_that(".gimme.score errors without *_test columns or with a non data.frame", {
  expect_error(occTest:::.gimme.score(data.frame(a_value = 1)))
  expect_error(occTest:::.gimme.score(1:3))
})
