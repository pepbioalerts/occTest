#(occTest 2.0) ====
# Helpers to run occTest on the toy example (inst/ext/toy, built by data-raw/make_toy.R).
# Everything here works OFFLINE: all spatial data needed by the tests is provided in the settings,
# and the tests that would need internet are switched off or restricted to offline methods.
# testthat loads helper-*.R files automatically before running the tests.

#paths to the toy files
toy_paths <- function() {
  d <- system.file('ext/toy', package = 'occTest')
  list(occ       = file.path(d, 'toyOcc.csv'),
       env       = file.path(d, 'toyEnv.tif'),
       dem       = file.path(d, 'toyDEM.tif'),
       hii       = file.path(d, 'toyHii.tif'),
       landUse   = file.path(d, 'toyLandUse.tif'),
       countries = file.path(d, 'toyCountries.rds'),
       expected  = testthat::test_path('fixtures', 'toy_expected.csv'))
}

#read the toy occurrence table
toy_occ <- function() {
  #empty text fields are kept as '' (as in a GBIF table); empty numeric fields are read as NA
  utils::read.csv(toy_paths()$occ, stringsAsFactors = FALSE, na.strings = 'NA')
}

#offline settings for the toy example
toy_settings <- function(outdir = tempdir()) {
  p <- toy_paths()
  s <- occTest::defaultSettings()   #(occTest 2.0) no download any more when loading settings
  ctry <- readRDS(p$countries)
  #land and countries from the toy polygons (avoid downloads in landSeaFilter and rnaturalearth)
  s$analysisSettings$landSurfacePol <- ctry
  s$analysisSettings$countryStatusRange$countries.shapefile <- ctry
  s$analysisSettings$countryStatusRange$countryfield.shapefile <- 'ISO'
  #centroids: only the offline CoordinateCleaner method (BIEN downloads its centroids)
  s$analysisSettings$centroidDetection$methodCentroidDetection <- 'CoordinateCleaner'
  #human influence: toy raster, only the 'hii' method (urban areas are downloaded)
  s$analysisSettings$humanDetection$ras.hii <- terra::rast(p$hii)
  s$analysisSettings$humanDetection$methodHumanDetection <- 'hii'
  #land use: records outside code 1 are flagged
  s$analysisSettings$landUse$ras.landUse <- terra::rast(p$landUse)
  s$analysisSettings$landUse$landUseCodes <- 1
  #geographic outliers: all except quantileSamplingCorr (it queries rgbif)
  s$analysisSettings$geoOutliers$methodGeoOutliers <- c('alphaHull', 'distance', 'median',
                                                        'grubbs', 'dixon', 'rosner', 'mcp')
  #time range
  s$analysisSettings$timeAccuracy$iniDate <- '1900-01-01'
  s$analysisSettings$timeAccuracy$endDate <- '2025-12-31'
  #do not write anything
  s$writeoutSettings$output.dir <- outdir
  s
}

#run occTest on the toy example. The result is cached so that all test files reuse one single run.
.toy_cache <- new.env()
run_toy <- function(refresh = FALSE) {
  if (!refresh && !is.null(.toy_cache$out)) return(.toy_cache$out)
  #geosphere (Suggests) is needed by the geoenvLowAccuracy tests
  testthat::skip_if_not_installed('geosphere')
  p <- toy_paths()
  s <- toy_settings(outdir = tempdir())
  out <- withr::with_seed(42, suppressWarnings(suppressMessages(
    occTest::occTest(sp.name = 'Toy species',
                     sp.table = toy_occ(),
                     r.env = terra::rast(p$env),
                     r.dem = terra::rast(p$dem),
                     ntv.ctry = 'ESP', inv.ctry = 'FRA',
                     tableSettings = s$tableSettings,
                     analysisSettings = s$analysisSettings,
                     writeoutSettings = s$writeoutSettings,
                     verbose = FALSE))))
  .toy_cache$out <- out
  out
}

#value of a column for a given toy record
toy_value <- function(out, id, column) {
  out[[column]][which(out$toyID == id)]
}

#helper to make network accidents fail loudly (used with testthat::local_mocked_bindings)
no_network <- function(...) stop('network access attempted during an offline test')

#(occTest 2.1) run occTest on the toy example with modified settings (not cached).
#modify: function that receives the toy settings and returns them modified. ...: other arguments for occTest
run_toy_with <- function(modify = identity, ntv.ctry = 'ESP', inv.ctry = 'FRA', ...) {
  testthat::skip_if_not_installed('geosphere')
  p <- toy_paths()
  s <- modify(toy_settings(outdir = tempdir()))
  withr::with_seed(42, suppressWarnings(suppressMessages(
    occTest::occTest(sp.name = 'Toy species',
                     sp.table = toy_occ(),
                     r.env = terra::rast(p$env),
                     r.dem = terra::rast(p$dem),
                     ntv.ctry = ntv.ctry, inv.ctry = inv.ctry,
                     tableSettings = s$tableSettings,
                     analysisSettings = s$analysisSettings,
                     writeoutSettings = s$writeoutSettings,
                     verbose = FALSE, ...))))
}

#(occTest 2.1) four points with known location in the toy countries: Spain, France, Andorra and open sea
toy_range_points <- function() {
  data.frame(where = c('ESP', 'FRA', 'AND', 'sea'),
             x = c(1.5, 1.5, 1.55, 3.5),
             y = c(41.9, 43.8, 42.55, 40.5), stringsAsFactors = FALSE)
}

#(occTest 2.1) reference regions for the bRacatus method built from the toy countries: native in Spain, alien in France
toy_range_regions <- function() {
  ctry <- readRDS(toy_paths()$countries)
  list(Presence = ctry[ctry$ISO %in% c('ESP', 'FRA'), ],
       Native = ctry[ctry$ISO == 'ESP', ],
       Alien = ctry[ctry$ISO == 'FRA', ])
}
