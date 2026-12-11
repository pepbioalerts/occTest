#(occTest 2.0) ====
# Unit tests for the functions of the cleaning (filter) phase.
# Small hand-made inputs with known answers. No internet needed.

test_that("filterMissing separates records without coordinates", {
  df <- data.frame(x = c(1, NA, 3, 4), y = c(1, 2, NA, 4))
  res <- filterMissing(df, xf = 'x', yf = 'y')
  expect_named(res, c('stay', 'continue'))
  expect_equal(nrow(res$stay), 2)
  expect_equal(nrow(res$continue), 2)
  expect_true(all(res$stay$coordIssues_coordMissing_test))
  expect_false(any(res$continue$coordIssues_coordMissing_test))
  #all records are kept somewhere
  expect_equal(nrow(res$stay) + nrow(res$continue), nrow(df))
})

test_that("duplicatesexcludeAnalysis separates exact and grid duplicates", {
  #1 degree grid: cells [0,1]x[0,1], [1,2]x[0,1] ...
  grid <- terra::rast(xmin = 0, xmax = 3, ymin = 0, ymax = 3, resolution = 1, crs = 'EPSG:4326')
  df <- data.frame(x = c(0.5, 0.5, 0.6, 1.5, 2.5),
                   y = c(0.5, 0.5, 0.6, 1.5, 2.5),
                   Reason = NA)
  res <- duplicatesexcludeAnalysis(df, xf = 'x', yf = 'y', resolution.in.minutes = 60, raster.grid = grid)
  expect_named(res, c('Dups.Exact', 'Dups.Grid', 'continue'))
  expect_equal(nrow(res$Dups.Exact), 1)     #row 2 = exact copy of row 1
  expect_equal(nrow(res$Dups.Grid), 1)      #row 3 = same cell as row 1
  expect_equal(nrow(res$continue), 3)
  expect_equal(res$Dups.Exact$Reason, 'Exact Duplicated coordinates')
  expect_equal(res$Dups.Grid$Reason, 'Duplicated--GridCell')
  expect_true(res$Dups.Grid$duplicates_dupGrid_test)
})

test_that("landSeaFilter uses the provided land polygon and habitat type", {
  land <- sf::st_as_sf(sf::st_sfc(sf::st_polygon(list(rbind(c(0, 0), c(1, 0), c(1, 1), c(0, 1), c(0, 0)))),
                                  crs = 4326))
  df <- data.frame(x = c(0.5, 2), y = c(0.5, 2), Reason = NA)
  #(occTest 2.0) no download when habPol is provided
  testthat::local_mocked_bindings(download.file = no_network, .package = 'utils')
  terr <- suppressMessages(landSeaFilter(df, xf = 'x', yf = 'y', habPol = land, verbose = FALSE))
  expect_equal(terr$continue$x, 0.5)
  expect_equal(terr$stay$x, 2)
  expect_equal(terr$stay$Reason, 'not terrestrial habitat')
  expect_true(terr$stay$coordIssues_wrongHabitat_test)
  #marine species: the opposite
  sea <- landSeaFilter(df, xf = 'x', yf = 'y', habPol = land, habType = 'sea', verbose = FALSE)
  expect_equal(sea$continue$x, 2)
  expect_equal(sea$stay$x, 0.5)
})
