#(occTest 2.0) ====
# Tests that need internet: the default spatial data downloaded at run time
# (human influence raster, land polygons, BIEN centroids, urban areas, rgbif counts).
# Skipped on CRAN and when offline. They run locally and in GitHub Actions.

test_that("the default human influence raster can be downloaded", {
  skip_on_cran()
  skip_if_offline()
  hii <- occTest:::.get_default_hii()
  expect_s4_class(hii, 'SpatRaster')
})

test_that("occTest runs with default settings (downloaded data) on the package example", {
  skip_on_cran()
  skip_if_offline()
  occData <- read.csv(system.file('ext/exampleOccData.csv', package = 'occTest'))
  renv <- terra::rast(system.file('ext/AllEnv.tif', package = 'occTest'))
  dem <- terra::rast(system.file('ext/DEM.tif', package = 'occTest'))
  tableSettings <- set_tableNames(x.field = 'MAPX', y.field = 'MAPY', t.field = 'DATE',
                                  l.field = 'LOCALITYNAME', c.field = 'COUNTRYRECORD',
                                  e.field = 'ELEVATION', a.field = c('UNCERTAINTY_X_M', 'UNCERTAINTY_Y_M'))
  writeoutSettings <- set_writeout(output.dir = withr::local_tempdir())
  filesBefore <- list.files(getwd(), all.files = TRUE)
  out <- withr::with_seed(1, suppressWarnings(suppressMessages(
    occTest(sp.name = 'MyFake species', sp.table = occData, ntv.ctry = 'ESP', inv.ctry = 'FRA',
            r.env = renv, r.dem = dem,
            tableSettings = tableSettings, writeoutSettings = writeoutSettings))))
  expect_equal(nrow(out), nrow(occData))
  expect_equal(class(out), c('occTest', 'data.frame'))
  expect_true(all(names(occData) %in% names(out)))
  #all test types of the metadata have a score
  m <- readRDS(system.file('ext/fieldMetadata.rds', package = 'occTest'))
  expect_true(all(paste0(unique(m$testType[m$phase == 'test']), '_score') %in% names(out)))
  #the online methods were performed
  kept <- out$Exclude == 0
  expect_false(all(is.na(out$centroidDetection_BIEN_test[kept])))
  expect_false(all(is.na(out$humanDetection_HumanInfluence_test[kept])))
  #(occTest 2.0) nothing written in the working directory (urban areas are cached in tempdir)
  expect_equal(list.files(getwd(), all.files = TRUE), filesBefore)
})

#(occTest 2.1) automatic resolution of native and alien ranges with bRacatus and the World Checklist of Vascular Plants.
#(occTest 2.1) The first time it downloads ~90 MB to the cache of bRacatus, so it only runs when OCCTEST_TEST_WCVP=true
test_that("rangeResolver retrieves reference regions from WCVP", {
  skip_on_cran()
  skip_if_offline()
  skip_if_not_installed('bRacatus')
  skip_if(Sys.getenv('OCCTEST_TEST_WCVP') != 'true', 'set OCCTEST_TEST_WCVP=true to run (downloads ~90 MB)')
  #Quercus ilex: native in Spain, not native in Brazil
  pts <- data.frame(x = c(-3.7, -47.9), y = c(40.4, -15.8))
  out <- suppressWarnings(rangeResolver(pts, xf = 'x', yf = 'y', sp.name = 'Quercus ilex',
                                        resolveNative = TRUE, resolveAlien = TRUE))
  expect_match(out$rangeResolver_bRacatus_comments[1], 'refRegions=wcvp')
  expect_equal(out$rangeResolver_status, c('native', 'alien'))
  expect_equal(out$rangeResolver_statusSource, c('bRacatus', 'bRacatus'))
})
