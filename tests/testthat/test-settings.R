#(occTest 2.0) ====
# Tests for the settings functions.
# (occTest 2.0) settings must not download anything when they are loaded.

test_that("defaultSettings, fullSettings and minimalSettings have the expected structure and work offline", {
  testthat::local_mocked_bindings(download.file = no_network, .package = 'utils')
  for (f in list(defaultSettings, fullSettings, minimalSettings)) {
    s <- f()
    expect_named(s, c('writeoutSettings', 'tableSettings', 'analysisSettings'), ignore.order = TRUE)
    expect_true(all(c('x.field', 'y.field') %in% names(s$tableSettings)))
    a <- s$analysisSettings
    for (block in c('countryStatusRange', 'centroidDetection', 'humanDetection', 'landUse',
                    'institutionLocality', 'geoOutliers', 'envOutliers', 'geoenvLowAccuracy', 'timeAccuracy')) {
      expect_true(block %in% names(a), label = block)
    }
    #(occTest 2.0) the hii raster is no longer downloaded with the settings
    expect_null(a$humanDetection$ras.hii)
    expect_true('urbanAreas' %in% names(a$humanDetection))
    expect_true('centroidData' %in% names(a$centroidDetection))
    expect_s3_class(a$countryStatusRange$countries.shapefile, 'sf')
  }
})

test_that("set_tableNames modifies only the given fields", {
  tn <- set_tableNames(x.field = 'MAPX', y.field = 'MAPY')
  def <- defaultSettings()$tableSettings
  expect_equal(tn$x.field, 'MAPX')
  expect_equal(tn$y.field, 'MAPY')
  expect_equal(tn$t.field, def$t.field)
  expect_named(tn, names(def))
})

test_that("set_writeout modifies only the given fields", {
  wo <- set_writeout(output.dir = tempdir(), writeAllOutput = TRUE)
  expect_equal(wo$output.dir, tempdir())
  expect_true(wo$writeAllOutput)
  expect_false(wo$write.full.output)
})

test_that("set_testTypes and set_testBlocks switch tests on and off", {
  a <- set_testTypes(geoenvLowAccuracy = FALSE, humanDetection = FALSE)
  expect_false(a$geoenvLowAccuracy$doGeoEnvAccuracy)
  expect_false(a$humanDetection$doHumanDetection)
  expect_true(a$geoOutliers$doGeoOutliers)
  b <- set_testBlocks(env = FALSE)
  expect_false(b$envOutliers$doEnvOutliers)
  expect_true(b$geoOutliers$doGeoOutliers)
})

test_that("field metadata documents every test type and method (occTest 2.0 additions)", {
  m <- readRDS(system.file('ext/fieldMetadata.rds', package = 'occTest'))
  expect_named(m, c('phase', 'testBlock', 'testType', 'method'))
  doc <- paste(m$testType, m$method, sep = '_')
  expect_false(any(duplicated(doc)))
  expect_true(all(c('coordIssues_wrongHabitat', 'envOutliers_jack', 'envOutliers_svm', 'envOutliers_rf',
                    'envOutliers_rfout', 'envOutliers_lof', 'timeAccuracy_outDateRange') %in% doc))
})
