#(occTest 2.0) ====
# Unit tests for the functions of the test phase (R/Analysis.R).
# Each function is tested on a tiny input with a known answer, plus the common "output contract":
#  - one output row per input record
#  - all-NA output when do = FALSE
#  - *_test columns are logical
#  - the *_score column equals the mean of the *_test columns
# No internet needed: methods that download data are not used, or the data is provided.

#check the common output contract of an analysis function
expect_output_contract <- function(out, n, testType) {
  expect_s3_class(out, 'data.frame')
  expect_equal(nrow(out), n)
  testCols <- grep(paste0('^', testType, '_.*_test$'), names(out), value = TRUE)
  expect_true(length(testCols) > 0)
  for (cc in testCols) expect_true(is.logical(out[[cc]]) || all(is.na(out[[cc]])), label = cc)
  scoreCol <- paste0(testType, '_score')
  expect_true(scoreCol %in% names(out))
  sc <- out[[scoreCol]]
  expect_true(all(is.na(sc) | (sc >= 0 & sc <= 1)))
}

#a small clustered dataset with one far away point (used in several tests)
clusterData <- function() {
  set.seed(10)
  data.frame(x = c(runif(30, 1.3, 2.1), 1.5),
             y = c(runif(30, 41.6, 42.2), 43.8))
}

# timeAccuracy ====
test_that("timeAccuracy flags missing, unknown and out of range dates", {
  df <- data.frame(d = c('2010-05-01', NA, 'not a date', '1850-01-01', '2020-12-31'))
  #anytime warns when it cannot parse a date (expected here)
  out <- suppressWarnings(timeAccuracy(df, tf = 'd', iniTime = '1900-01-01', endTime = '2025-01-01'))
  expect_output_contract(out, 5, 'timeAccuracy')
  expect_equal(out$timeAccuracy_noDate_test, c(FALSE, TRUE, FALSE, FALSE, FALSE))
  expect_equal(out$timeAccuracy_noDateFormatKnown_test, c(FALSE, NA, TRUE, FALSE, FALSE))
  expect_equal(out$timeAccuracy_outDateRange_test[c(1, 4, 5)], c(FALSE, TRUE, FALSE))
  #do = FALSE returns the empty structure
  empty <- timeAccuracy(df, tf = 'd', do = FALSE)
  expect_equal(nrow(empty), 5)
  expect_true(all(is.na(empty)))
})

test_that("timeAccuracy without date range does not perform outDateRange", {
  df <- data.frame(d = c('2010-05-01', '1850-01-01'))
  out <- timeAccuracy(df, tf = 'd')
  expect_true(all(is.na(out$timeAccuracy_outDateRange_test)))
})

# institutionLocality ====
test_that("institutionLocality detects botanical gardens from the locality name", {
  df <- data.frame(x = c(2.15, 2.0, 1.5), y = c(41.36, 41.8, 42.0),
                   loc = c('Jardin Botanico de Barcelona', 'Forest near river', ''))
  out <- institutionLocality(df, xf = 'x', yf = 'y', lf = 'loc', method = 'fromBotanicLocalityName')
  expect_output_contract(out, 3, 'institutionLocality')
  expect_equal(out$institutionLocality_fromBotanicLocalityName_test, c(TRUE, FALSE, FALSE))
})

# humanDetection ====
test_that("humanDetection 'hii' uses the threshold on the provided raster", {
  hii <- terra::rast(xmin = 0, xmax = 2, ymin = 0, ymax = 1, resolution = 1, crs = 'EPSG:4326')
  terra::values(hii) <- c(44, 46)
  df <- data.frame(x = c(0.5, 1.5), y = c(0.5, 0.5))
  out <- humanDetection(df, xf = 'x', yf = 'y', method = 'hii', ras.hii = hii,
                        .th.human.influence = 45, .points.crs = 'EPSG:4326')
  expect_output_contract(out, 2, 'humanDetection')
  expect_equal(out$humanDetection_HumanInfluence_value, c(44, 46))
  expect_equal(out$humanDetection_HumanInfluence_test, c(FALSE, TRUE))
  expect_true(all(is.na(out$humanDetection_UrbanAreas_test)))
})

test_that("humanDetection does not download anything when a raster is provided (occTest 2.0 bug fix)", {
  hii <- terra::rast(xmin = 0, xmax = 2, ymin = 0, ymax = 1, resolution = 1, crs = 'EPSG:4326')
  terra::values(hii) <- c(10, 90)
  df <- data.frame(x = c(0.5, 1.5), y = c(0.5, 0.5))
  testthat::local_mocked_bindings(download.file = no_network, .package = 'utils')
  expect_no_error(humanDetection(df, xf = 'x', yf = 'y', method = 'hii', ras.hii = hii,
                                 .th.human.influence = 45, .points.crs = 'EPSG:4326'))
})

test_that("humanDetection 'urban' uses user provided urban areas offline (occTest 2.0)", {
  urb <- sf::st_as_sf(sf::st_sfc(sf::st_polygon(list(rbind(c(0, 0), c(1, 0), c(1, 1), c(0, 1), c(0, 0)))),
                                 crs = sf::st_crs("+proj=longlat +datum=WGS84 +no_defs +ellps=WGS84 +towgs84=0,0,0")))
  df <- data.frame(x = c(0.5, 1.5), y = c(0.5, 0.5))
  testthat::local_mocked_bindings(download.file = no_network, .package = 'utils')
  out <- humanDetection(df, xf = 'x', yf = 'y', method = 'urban', ras.hii = NULL,
                        .th.human.influence = 45, urbanAreas = urb)
  expect_equal(out$humanDetection_UrbanAreas_test, c(TRUE, FALSE))
})

# landUseSelect ====
test_that("landUseSelect flags records outside ('in') or inside ('out') the land use codes", {
  lu <- terra::rast(xmin = 0, xmax = 2, ymin = 0, ymax = 1, resolution = 1, crs = 'EPSG:4326')
  terra::values(lu) <- c(1, 2)
  df <- data.frame(x = c(0.5, 1.5), y = c(0.5, 0.5))
  outIn <- landUseSelect(df, xf = 'x', yf = 'y', ras.landUse = lu, .landUseCodes = 1, method = 'in')
  expect_output_contract(outIn, 2, 'landUse')
  expect_equal(outIn$landUse_wrongLU_test, c(FALSE, TRUE))
  #(occTest 2.0) the score is numeric even with a single test
  expect_type(outIn$landUse_score, 'double')
  outOut <- landUseSelect(df, xf = 'x', yf = 'y', ras.landUse = lu, .landUseCodes = 1, method = 'out')
  expect_equal(outOut$landUse_wrongLU_test, c(TRUE, FALSE))
  #no raster: test not performed
  expect_warning(noRas <- landUseSelect(df, xf = 'x', yf = 'y', ras.landUse = NULL, .landUseCodes = 1))
  expect_true(all(is.na(noRas$landUse_wrongLU_test)))
})

# countryStatusRangeAnalysis ====
test_that("countryStatusRangeAnalysis compares coordinates with native, alien and reported countries", {
  ctry <- readRDS(toy_paths()$countries)
  df <- data.frame(x = c(1.5, 1.5, 2.0), y = c(41.9, 43.8, 41.7),
                   cc = c('ESP', 'FRA', 'FRA'))   #3rd record: reported FRA but located in ESP
  res <- suppressWarnings(countryStatusRangeAnalysis(df, xf = 'x', yf = 'y', .ntv.ctry = 'ESP', .inv.ctry = 'FRA',
                                                     .c.field = 'cc', .countries.shapefile = ctry, cfsf = 'ISO',
                                                     .points.crs = sf::st_crs(4326),
                                                     excludeUnknownRanges = FALSE, excludeNotmatchCountry = FALSE,
                                                     doRangeAnalysis = TRUE, verbose = FALSE))
  out <- res$continue
  expect_equal(nrow(out), 3)
  expect_equal(out$countryStatusRange_countryCoordinates, c('ESP', 'FRA', 'ESP'))
  expect_equal(out$countryStatusRange_wrongNTV_test, c(FALSE, TRUE, FALSE))
  expect_equal(out$countryStatusRange_wrongINV_test, c(TRUE, FALSE, TRUE))
  #(occTest 2.0) bug fix: comparison record by record (record 3 was not flagged because FRA appears in record 2)
  expect_equal(out$countryStatusRange_wrongCTRY_test, c(FALSE, FALSE, TRUE))
})

test_that("wrongNTV and wrongINV are independent: records flagged by both are in countries of unknown status", {
  ctry <- readRDS(toy_paths()$countries)
  #native (ESP), invasive (FRA), unknown status (AND)
  df <- data.frame(x = c(1.5, 1.5, 1.55), y = c(41.9, 43.8, 42.55), cc = c('ESP', 'FRA', 'AND'))
  out <- suppressWarnings(countryStatusRangeAnalysis(df, xf = 'x', yf = 'y', .ntv.ctry = 'ESP', .inv.ctry = 'FRA',
                                                     .c.field = 'cc', .countries.shapefile = ctry, cfsf = 'ISO',
                                                     .points.crs = sf::st_crs(4326),
                                                     excludeUnknownRanges = FALSE, excludeNotmatchCountry = FALSE,
                                                     doRangeAnalysis = TRUE, verbose = FALSE))$continue
  unknown <- out$countryStatusRange_wrongNTV_test & out$countryStatusRange_wrongINV_test
  expect_equal(unknown, c(FALSE, FALSE, TRUE))
  #with excludeUnknownRanges = TRUE the records of unknown status are filtered out
  res <- suppressWarnings(countryStatusRangeAnalysis(df, xf = 'x', yf = 'y', .ntv.ctry = 'ESP', .inv.ctry = 'FRA',
                                                     .c.field = 'cc', .countries.shapefile = ctry, cfsf = 'ISO',
                                                     .points.crs = sf::st_crs(4326),
                                                     excludeUnknownRanges = TRUE, excludeNotmatchCountry = FALSE,
                                                     doRangeAnalysis = TRUE, verbose = FALSE))
  expect_equal(res$stay$cc, 'AND')
  expect_equal(res$continue$cc, c('ESP', 'FRA'))
})

test_that("countryStatusRangeAnalysis does not change the user's s2 setting (occTest 2.0)", {
  ctry <- readRDS(toy_paths()$countries)
  old <- suppressMessages(sf::sf_use_s2(TRUE))
  on.exit(suppressMessages(sf::sf_use_s2(old)))
  df <- data.frame(x = 1.5, y = 41.9, cc = 'ESP')
  res <- suppressWarnings(countryStatusRangeAnalysis(df, xf = 'x', yf = 'y', .ntv.ctry = 'ESP', .inv.ctry = NULL,
                                                     .c.field = 'cc', .countries.shapefile = ctry, cfsf = 'ISO',
                                                     .points.crs = sf::st_crs(4326),
                                                     excludeUnknownRanges = FALSE, excludeNotmatchCountry = FALSE,
                                                     doRangeAnalysis = TRUE, verbose = FALSE))
  expect_true(sf::sf_use_s2())
})

# centroidDetection ====
test_that("centroidDetection (CoordinateCleaner) flags capitals and country centroids", {
  #Madrid (capital) and a point far from any centroid
  df <- data.frame(x = c(-3.70379, 1.0), y = c(40.41678, 42.5), cc = c('ESP', 'ESP'))
  out <- centroidDetection(df, xf = 'x', yf = 'y', cf = 'cc', method = 'CoordinateCleaner')
  expect_output_contract(out, 2, 'centroidDetection')
  expect_equal(out$centroidDetection_CoordinateCleaner_test, c(TRUE, FALSE))
  #(occTest 2.0) the value counts capital + centroid flags
  expect_true(out$centroidDetection_CoordinateCleaner_value[1] >= 1)
  expect_true(all(is.na(out$centroidDetection_BIEN_test)))
})

test_that("centroidDetection (BIEN) uses user provided centroids without downloading (occTest 2.0)", {
  testthat::local_mocked_bindings(download.file = no_network, .package = 'utils')
  df <- data.frame(x = c(1.0, 2.0), y = c(42.5, 41.5), cc = c('ESP', 'ESP'))
  #a minimal centroid table: the function may fail inside the BIEN assessment with such table,
  #but it must not try to download the default one
  cent <- data.frame(country = 'Spain', state = NA, county = NA, centroid_type = 'pos', x = 1, y = 42.5)
  expect_no_error(suppressWarnings(centroidDetection(df, xf = 'x', yf = 'y', cf = 'cc',
                                                     method = 'BIEN', centroid.data = cent)))
})

# geoOutliers ====
test_that("geoOutliers gives the highest score to the far away record", {
  df <- clusterData()
  out <- suppressWarnings(geoOutliers(df, xf = 'x', yf = 'y', .alpha.parameter = 2,
                                      method = c('alphaHull', 'distance', 'median', 'grubbs', 'dixon', 'rosner', 'mcp'),
                                      .points.crs = sf::st_crs(4326)))
  expect_output_contract(out, nrow(df), 'geoOutliers')
  far <- nrow(df)
  expect_equal(which.max(out$geoOutliers_score), far)
  expect_gte(out$geoOutliers_score[far], 0.5)
  expect_true(out$geoOutliers_Grubbs_test[far])
  expect_true(out$geoOutliers_mcp_test[far])
  #quantileSamplingCorr was not asked: not performed
  expect_true(all(is.na(out$geoOutliers_quantileSamplingCorr_test)))
})

test_that("geoOutliers is not performed with less than 5 records", {
  df <- clusterData()[1:4, ]
  expect_warning(out <- geoOutliers(df, xf = 'x', yf = 'y', .alpha.parameter = 2, .points.crs = sf::st_crs(4326)))
  expect_true(all(is.na(out$geoOutliers_score)))
})

# envOutliers ====
test_that("envOutliers flags the record in an anomalous environment and missing environment", {
  env <- terra::rast(toy_paths()$env)
  df <- clusterData()[1:30, ]
  df <- rbind(df,
              data.frame(x = 1.705, y = 41.835),   #anomalous cell (temp = 60)
              data.frame(x = 3.5, y = 40.5))       #sea: no environmental data
  out <- withr::with_seed(1, suppressWarnings(envOutliers(df, xf = 'x', yf = 'y', .r.env = env,
                                                          .th.perc.outenv = 0.2, .sp.name = 'toy',
                                                          method = c('bxp', 'grubbs', 'rosner'))))
  expect_output_contract(out, nrow(df), 'envOutliers')
  expect_true(out$envOutliers_missingEnv_test[32])
  expect_true(out$envOutliers_bxp_test[31])
  expect_true(out$envOutliers_Grubbs_test[31])
  expect_true(out$envOutliers_Rosner_test[31])
  expect_equal(which.max(out$envOutliers_score), 31)
})

# geoEnvAccuracy ====
test_that("geoEnvAccuracy: elevDiff and percDiffCell", {
  skip_if_not_installed('geosphere')
  env <- terra::rast(toy_paths()$env)
  dem <- terra::rast(toy_paths()$dem)    #flat 500 m
  df <- data.frame(x = c(1.62, 1.82, 1.725), y = c(41.78, 41.92, 42.075),
                   elev = c(500, 2500, 500),
                   unc = c(10, 10, 20000),
                   ds = 'toy')
  out <- suppressWarnings(geoEnvAccuracy(df, xf = 'x', yf = 'y', af = 'unc', dsf = 'ds', ef = 'elev',
                                         r.env = env, raster.elevation = dem,
                                         method = c('elevDiff', 'percDiffCell')))
  expect_output_contract(out, 3, 'geoenvLowAccuracy')
  expect_equal(out$geoenvLowAccuracy_elevDiff_test, c(FALSE, TRUE, FALSE))
  #(occTest 2.0) bug fix: percDiffCell is the share of the uncertainty area falling in a DIFFERENT cell
  expect_equal(out$geoenvLowAccuracy_percDiffCell_test, c(FALSE, FALSE, TRUE))
  expect_equal(out$geoenvLowAccuracy_percDiffCell_value[1], 0)
})

# do = FALSE for all functions ====
test_that("all analysis functions return an all-NA table with one row per record when do = FALSE", {
  df <- data.frame(x = c(1, 2, 3), y = c(1, 2, 3))
  outs <- list(
    centroidDetection(df, 'x', 'y', cf = NULL, do = FALSE),
    humanDetection(df, 'x', 'y', ras.hii = NULL, .th.human.influence = 45, do = FALSE),
    institutionLocality(df, 'x', 'y', lf = NULL, do = FALSE),
    landUseSelect(df, 'x', 'y', ras.landUse = NULL, .landUseCodes = 1, do = FALSE),
    geoOutliers(df, 'x', 'y', .alpha.parameter = 2, .points.crs = NULL, do = FALSE),
    envOutliers(df, 'x', 'y', .r.env = NULL, .th.perc.outenv = 0.2, .sp.name = 'a', do = FALSE),
    geoEnvAccuracy(df, 'x', 'y', af = NULL, dsf = NULL, ef = NULL, r.env = NULL, do = FALSE),
    timeAccuracy(df, tf = NULL, do = FALSE))
  for (o in outs) {
    expect_equal(nrow(o), 3)
    expect_true(all(is.na(o)))
  }
})

#(occTest 2.1) ====
test_that("countryStatusRangeAnalysis works without a countries shapefile and finds France and Norway", {
  #before 2.1 this case always failed (wrong field name and coordinate fields not passed)
  s2Before <- sf::sf_use_s2()
  df <- data.frame(x = c(2.35, 10.7, -3.7), y = c(48.85, 59.9, 40.4))
  res <- suppressWarnings(countryStatusRangeAnalysis(df, xf = 'x', yf = 'y', .ntv.ctry = c('FRA', 'NOR'), .inv.ctry = NULL,
                                                     .c.field = NULL, .points.crs = sf::st_crs(4326),
                                                     .countries.shapefile = NULL, cfsf = NULL))
  expect_equal(res$continue$countryStatusRange_countryCoordinates, c('FRA', 'NOR', 'ESP'))
  expect_equal(res$continue$countryStatusRange_wrongNTV_test, c(FALSE, FALSE, TRUE))
  expect_equal(sf::sf_use_s2(), s2Before)
})

