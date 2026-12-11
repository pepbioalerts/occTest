#(occTest 2.0) ====
# The plot method returns ggplot objects. Skipped on CRAN (relies on rnaturalearth country borders).

test_that("plot.occTest returns ggplot objects with and without occFilter results", {
  skip_on_cran()
  out <- run_toy()
  filt <- suppressWarnings(occFilter(out, errorAcceptance = 'strict'))
  p1 <- suppressWarnings(suppressMessages(plot(out, show_plot = FALSE)))
  expect_true(inherits(p1, 'ggplot') || all(vapply(p1, inherits, logical(1), 'ggplot')))
  p2 <- suppressWarnings(suppressMessages(plot(out, occFilter_list = filt, show_plot = FALSE)))
  expect_type(p2, 'list')
  expect_true(all(vapply(p2, inherits, logical(1), 'ggplot')))
})
