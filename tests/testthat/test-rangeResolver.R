#(occTest 2.1) ====
# Tests of rangeResolver(): range status (native, alien, unknown) of the records, and of the options of
# occTest() that use it (exclusion of records by range status, tests performed separately by range status).
# They run offline on the toy example (inst/ext/toy). The tests of the bRacatus method are skipped when the
# package bRacatus (optional, not on CRAN) is not installed.

rr_cols <- c('rangeResolver_userCountry_value', 'rangeResolver_userCountry_test', 'rangeResolver_userCountry_comments',
             'rangeResolver_bRacatus_value', 'rangeResolver_bRacatus_test', 'rangeResolver_bRacatus_comments',
             'rangeResolver_bRacatus_nativeSignal', 'rangeResolver_bRacatus_alienSignal',
             'rangeResolver_score', 'rangeResolver_status', 'rangeResolver_statusSource')

# method userCountry ====
test_that("rangeResolver identifies native, alien and unknown ranges from the user countries", {
  pts <- toy_range_points()
  ctry <- readRDS(toy_paths()$countries)
  out <- rangeResolver(pts, xf = 'x', yf = 'y', .ntv.ctry = 'ESP', .inv.ctry = 'FRA',
                       .countries.shapefile = ctry, cfsf = 'ISO')
  expect_equal(names(out), rr_cols)
  expect_equal(nrow(out), nrow(pts))
  #Spain native, France alien, Andorra and the sea unknown
  expect_equal(out$rangeResolver_userCountry_value, c(1, 0, NA, NA))
  expect_equal(out$rangeResolver_userCountry_test, c(FALSE, TRUE, NA, NA))
  expect_equal(out$rangeResolver_status, c('native', 'alien', 'unknown', 'unknown'))
  expect_equal(out$rangeResolver_statusSource, c('userCountry', 'userCountry', NA, NA))
  expect_match(out$rangeResolver_userCountry_comments[3], 'AND not in')
  expect_match(out$rangeResolver_userCountry_comments[4], 'no country')
  #score: proportion of the tests performed that indicate alien
  expect_equal(out$rangeResolver_score, c(0, 1, NA, NA))
  #bRacatus is not used unless regions are given or automatic resolution is requested
  expect_true(all(is.na(out$rangeResolver_bRacatus_test)))
  expect_match(out$rangeResolver_bRacatus_comments[1], 'not performed')
})

test_that("rangeResolver with only native (or only alien) countries leaves the other records as unknown", {
  pts <- toy_range_points()
  ctry <- readRDS(toy_paths()$countries)
  out <- rangeResolver(pts, xf = 'x', yf = 'y', .ntv.ctry = 'ESP', .countries.shapefile = ctry, cfsf = 'ISO')
  expect_equal(out$rangeResolver_status, c('native', 'unknown', 'unknown', 'unknown'))
  out <- rangeResolver(pts, xf = 'x', yf = 'y', .inv.ctry = 'FRA', .countries.shapefile = ctry, cfsf = 'ISO')
  expect_equal(out$rangeResolver_status, c('unknown', 'alien', 'unknown', 'unknown'))
})

test_that("rangeResolver considers native a country given as native and alien", {
  pts <- toy_range_points()
  ctry <- readRDS(toy_paths()$countries)
  out <- rangeResolver(pts, xf = 'x', yf = 'y', .ntv.ctry = c('ESP', 'FRA'), .inv.ctry = 'FRA',
                       .countries.shapefile = ctry, cfsf = 'ISO')
  expect_equal(out$rangeResolver_status, c('native', 'native', 'unknown', 'unknown'))
})

test_that("rangeResolver without countries or regions does not resolve any record", {
  pts <- toy_range_points()
  ctry <- readRDS(toy_paths()$countries)
  out <- rangeResolver(pts, xf = 'x', yf = 'y', .countries.shapefile = ctry, cfsf = 'ISO')
  expect_equal(names(out), rr_cols)
  expect_true(all(out$rangeResolver_status == 'unknown'))
  expect_true(all(is.na(out$rangeResolver_statusSource)))
  expect_true(all(is.na(out$rangeResolver_score)))
  expect_match(out$rangeResolver_userCountry_comments[1], 'not performed')
})

test_that("rangeResolver reuses the country identified by countryStatusRangeAnalysis", {
  pts <- toy_range_points()
  #no countries shapefile is given: the country comes from the column of countryStatusRangeAnalysis
  pts$countryStatusRange_countryCoordinates <- c('ESP', 'FRA', 'AND', NA)
  out <- rangeResolver(pts, xf = 'x', yf = 'y', .ntv.ctry = 'ESP', .inv.ctry = 'FRA')
  expect_equal(out$rangeResolver_status, c('native', 'alien', 'unknown', 'unknown'))
})

test_that("rangeResolver keeps the output structure when it is not performed, with missing coordinates and without records", {
  pts <- toy_range_points()
  ctry <- readRDS(toy_paths()$countries)
  #not performed
  out <- rangeResolver(pts, xf = 'x', yf = 'y', .ntv.ctry = 'ESP', do = FALSE)
  expect_equal(names(out), rr_cols)
  expect_equal(nrow(out), nrow(pts))
  expect_true(all(is.na(out)))
  #missing coordinates: unknown
  pts$x[2] <- NA
  out <- rangeResolver(pts, xf = 'x', yf = 'y', .ntv.ctry = 'ESP', .inv.ctry = 'FRA',
                       .countries.shapefile = ctry, cfsf = 'ISO')
  expect_equal(out$rangeResolver_status, c('native', 'unknown', 'unknown', 'unknown'))
  #no records
  out <- rangeResolver(pts[0, ], xf = 'x', yf = 'y', .ntv.ctry = 'ESP', .countries.shapefile = ctry, cfsf = 'ISO')
  expect_equal(names(out), rr_cols)
  expect_equal(nrow(out), 0)
})

test_that("rangeResolver does not change the user's s2 setting", {
  pts <- toy_range_points()
  ctry <- readRDS(toy_paths()$countries)
  s2Before <- sf::sf_use_s2()
  out <- rangeResolver(pts, xf = 'x', yf = 'y', .ntv.ctry = 'ESP', .countries.shapefile = ctry, cfsf = 'ISO')
  expect_equal(sf::sf_use_s2(), s2Before)
})

# method bRacatus ====
test_that("rangeResolver estimates the range status with bRacatus from reference regions given by the user", {
  skip_if_not_installed('bRacatus')
  pts <- toy_range_points()
  ctry <- readRDS(toy_paths()$countries)
  out <- suppressWarnings(rangeResolver(pts, xf = 'x', yf = 'y', .countries.shapefile = ctry, cfsf = 'ISO',
                                        refRegions = toy_range_regions()))
  p <- out$rangeResolver_bRacatus_value
  #probability of being native: high in Spain (native regions), low in France (alien regions), intermediate in Andorra
  expect_true(all(p >= 0 & p <= 1))
  expect_gt(p[1], 0.9)
  expect_lt(p[2], 0.2)
  expect_true(p[3] > 0.25 & p[3] < 0.75)
  expect_equal(out$rangeResolver_bRacatus_test[1:3], c(FALSE, TRUE, NA))
  expect_equal(out$rangeResolver_status[1:3], c('native', 'alien', 'unknown'))
  expect_equal(out$rangeResolver_statusSource[1:3], c('bRacatus', 'bRacatus', NA))
  expect_match(out$rangeResolver_bRacatus_comments[1], 'pNative=.*refRegions=user')
  #thresholds: with a single threshold of 0.3 Andorra is native
  out <- suppressWarnings(rangeResolver(pts, xf = 'x', yf = 'y', .countries.shapefile = ctry, cfsf = 'ISO',
                                        refRegions = toy_range_regions(), th.native = 0.3, th.alien = 0.3))
  expect_equal(out$rangeResolver_status[3], 'native')
})

test_that("rangeResolver returns the bRacatus signals and the position of the records (in, in-near, out-near, out)", {
  skip_if_not_installed('bRacatus')
  pts <- toy_range_points()
  out <- suppressWarnings(rangeResolver(pts, xf = 'x', yf = 'y', refRegions = toy_range_regions()))
  #signals from 0 to 1, high for the records inside the regions
  sN <- out$rangeResolver_bRacatus_nativeSignal
  sA <- out$rangeResolver_bRacatus_alienSignal
  expect_true(all(sN >= 0 & sN <= 1) & all(sA >= 0 & sA <= 1))
  expect_gt(sN[1], 0.9)
  expect_gt(sA[2], 0.9)
  #position in each range, with the signal and the distance to the border: Spain inside the native range (59 km from the border),
  #France inside the alien range near the border (25 km), Andorra outside both near the border (8 and 9 km),
  #the record at sea outside (57 km) but native because of the signal
  comm <- out$rangeResolver_bRacatus_comments
  expect_match(comm[1], '^nativeRange=in; nativeSignal=.*; nativeBorderKm=.*; alienRange=out; alienSignal=.*; alienBorderKm=.*; pNative=')
  expect_match(comm[2], '^nativeRange=out;.*alienRange=in-near;')
  expect_match(comm[3], '^nativeRange=out-near;.*alienRange=out-near;')
  expect_match(comm[4], '^nativeRange=out;.*alienRange=out;')
  expect_equal(out$rangeResolver_status[4], 'native')
  #records with missing coordinates have no signals
  pts$x[1] <- NA
  out <- suppressWarnings(rangeResolver(pts, xf = 'x', yf = 'y', refRegions = toy_range_regions()))
  expect_true(is.na(out$rangeResolver_bRacatus_nativeSignal[1]) & is.na(out$rangeResolver_bRacatus_alienSignal[1]))
  expect_equal(out$rangeResolver_bRacatus_nativeSignal[2:4], sN[2:4], tolerance = 1e-6)
  #a record with coordinates out of range does not affect the others
  bad <- toy_range_points()
  bad[1, c('x', 'y')] <- c(200, 95)
  bad <- suppressWarnings(rangeResolver(bad, xf = 'x', yf = 'y', refRegions = toy_range_regions()))
  expect_match(bad$rangeResolver_bRacatus_comments[1], 'missing or invalid coordinates')
  expect_equal(bad$rangeResolver_status, c('unknown', 'alien', 'unknown', 'native'))
  #the distance to consider a record near the border can be changed. It does not change the status
  far <- suppressWarnings(rangeResolver(pts, xf = 'x', yf = 'y', refRegions = toy_range_regions(), th.border.km = 60))
  expect_match(far$rangeResolver_bRacatus_comments[4], '^nativeRange=out-near;')
  expect_equal(far$rangeResolver_status, out$rangeResolver_status)
  expect_error(rangeResolver(pts, xf = 'x', yf = 'y', th.border.km = -1), 'cannot be negative')
})

test_that("rangeResolver: borders between neighbouring regions of the same range are not borders of the range", {
  skip_if_not_installed('bRacatus')
  #a record next to the border between two native squares, 1 degree (about 111 km) from the border of the native range
  square <- function(x0) sf::st_polygon(list(cbind(x0 + c(0, 2, 2, 0, 0), c(0, 0, 2, 2, 0))))
  regs <- list(Native = sf::st_sfc(square(0), square(2), crs = 4326))
  out <- suppressWarnings(rangeResolver(data.frame(x = c(2.01, 0.1), y = c(1, 1)), xf = 'x', yf = 'y', refRegions = regs))
  expect_match(out$rangeResolver_bRacatus_comments[1], '^nativeRange=in;.*nativeBorderKm=11[01].*alienRange=none;')
  expect_match(out$rangeResolver_bRacatus_comments[2], '^nativeRange=in-near;.*nativeBorderKm=11\\.1;')
})

test_that("rangeResolver: inside regions of one kind the region decides, inside both kinds the probability decides", {
  skip_if_not_installed('bRacatus')
  regs <- toy_range_regions()
  pts <- toy_range_points()[1:2, ]
  #thresholds of probability that no record reaches
  out <- suppressWarnings(rangeResolver(pts, xf = 'x', yf = 'y', refRegions = regs, th.native = 1, th.alien = 0))
  expect_equal(out$rangeResolver_status, c('native', 'alien'))
  #Spain in both the native and the alien regions: with the same thresholds the status is unknown
  regs$Alien <- regs$Presence
  out <- suppressWarnings(rangeResolver(pts, xf = 'x', yf = 'y', refRegions = regs, th.native = 1, th.alien = 0))
  expect_equal(out$rangeResolver_status, c('unknown', 'alien'))
  expect_match(out$rangeResolver_bRacatus_comments[1], '^nativeRange=in.*alienRange=in')
})

test_that("rangeResolver: the minimum signals decide how near the regions a record must be to be native or alien", {
  skip_if_not_installed('bRacatus')
  pts <- toy_range_points()
  regs <- toy_range_regions()
  out <- suppressWarnings(rangeResolver(pts, xf = 'x', yf = 'y', refRegions = regs))
  expect_equal(out$rangeResolver_status, c('native', 'alien', 'unknown', 'native'))
  #a higher minimum native signal: the record at sea (signal about 0.8) is not native any more
  expect_true(out$rangeResolver_bRacatus_nativeSignal[4] < 0.9)
  out <- suppressWarnings(rangeResolver(pts, xf = 'x', yf = 'y', refRegions = regs, th.signal.native = 0.9))
  expect_equal(out$rangeResolver_status, c('native', 'alien', 'unknown', 'unknown'))
  #the minimum signals are not applied to the records inside the regions (Spain and France)
  out <- suppressWarnings(rangeResolver(pts, xf = 'x', yf = 'y', refRegions = regs, th.signal.native = 1, th.signal.alien = 1))
  expect_true(all(out$rangeResolver_bRacatus_nativeSignal[1] < 1, out$rangeResolver_bRacatus_alienSignal[2] < 1))
  expect_equal(out$rangeResolver_status[c(1, 2, 4)], c('native', 'alien', 'unknown'))
  #signals range from 0 to 1
  expect_error(rangeResolver(pts, xf = 'x', yf = 'y', refRegions = regs, th.signal.native = 2), 'between 0 and 1')
})

test_that("rangeResolver: records inside a large region are native with any minimum signal", {
  skip_if_not_installed('bRacatus')
  #native in Spain and Russia: the signal in Moscow (inside) is lower than in Paris (outside)
  ctry <- sf::st_as_sf(rnaturalearthdata::countries110)
  regs <- list(Native = ctry[ctry$iso_a3_eh %in% c('ESP', 'RUS'), ])
  pts <- data.frame(x = c(-3.7, 37.6, 2.35), y = c(40.4, 55.75, 48.85))
  out <- suppressWarnings(rangeResolver(pts, xf = 'x', yf = 'y', refRegions = regs, th.signal.native = 0.5))
  expect_lt(out$rangeResolver_bRacatus_nativeSignal[2], out$rangeResolver_bRacatus_nativeSignal[3])
  expect_equal(out$rangeResolver_status, c('native', 'native', 'unknown'))
  expect_match(out$rangeResolver_bRacatus_comments[2], '^nativeRange=in;')
})

test_that("rangeResolver: without alien regions no record is alien", {
  skip_if_not_installed('bRacatus')
  regs <- toy_range_regions()
  #records in Spain (native regions), and far from them (Australia, Japan)
  far <- data.frame(x = c(1.5, 151.2, 139.7), y = c(41.9, -33.9, 35.7))
  out <- suppressWarnings(rangeResolver(far, xf = 'x', yf = 'y', refRegions = list(Native = regs$Native)))
  expect_equal(out$rangeResolver_status, c('native', 'unknown', 'unknown'))
  expect_equal(out$rangeResolver_bRacatus_alienSignal, c(0, 0, 0))
  expect_match(out$rangeResolver_bRacatus_comments[2], 'native regions only')
  #also when no minimum alien signal is asked
  out <- suppressWarnings(rangeResolver(far, xf = 'x', yf = 'y', refRegions = list(Native = regs$Native), th.signal.alien = 0))
  expect_equal(out$rangeResolver_status, c('native', 'unknown', 'unknown'))
  #with alien regions, records far from the native and the alien regions are unknown too
  out <- suppressWarnings(rangeResolver(far, xf = 'x', yf = 'y', refRegions = regs))
  expect_equal(out$rangeResolver_status, c('native', 'unknown', 'unknown'))
})

test_that("rangeResolver: the bRacatus signals do not depend on the other records of the dataset", {
  skip_if_not_installed('bRacatus')
  regs <- toy_range_regions()
  far <- data.frame(x = c(1.5, 151.2, 139.7), y = c(41.9, -33.9, 35.7))
  all3 <- suppressWarnings(rangeResolver(far, xf = 'x', yf = 'y', refRegions = regs))
  #only the records far from the native regions: bRacatus alone would give the highest native signal (1) to the nearest one
  only2 <- suppressWarnings(rangeResolver(far[2:3, ], xf = 'x', yf = 'y', refRegions = regs))
  expect_equal(only2$rangeResolver_bRacatus_nativeSignal, all3$rangeResolver_bRacatus_nativeSignal[2:3], tolerance = 1e-6)
  expect_equal(only2$rangeResolver_bRacatus_value, all3$rangeResolver_bRacatus_value[2:3], tolerance = 1e-6)
  expect_true(all(only2$rangeResolver_bRacatus_nativeSignal < 0.01))
  expect_equal(only2$rangeResolver_status, c('unknown', 'unknown'))
})

test_that("rangeResolver: the user countries decide first, bRacatus decides the records they leave as unknown", {
  skip_if_not_installed('bRacatus')
  pts <- toy_range_points()
  ctry <- readRDS(toy_paths()$countries)
  #the user says that Spain is alien, the reference regions say that it is native
  out <- suppressWarnings(rangeResolver(pts, xf = 'x', yf = 'y', .inv.ctry = 'ESP', .countries.shapefile = ctry,
                                        cfsf = 'ISO', refRegions = toy_range_regions()))
  expect_equal(out$rangeResolver_bRacatus_test[1], FALSE)
  expect_equal(out$rangeResolver_status[1], 'alien')
  expect_equal(out$rangeResolver_statusSource[1], 'userCountry')
  #the tests disagree: half of the tests indicate alien
  expect_equal(out$rangeResolver_score[1], 0.5)
  #France is not in the user countries: bRacatus decides
  expect_equal(out$rangeResolver_status[2], 'alien')
  expect_equal(out$rangeResolver_statusSource[2], 'bRacatus')
})

test_that("rangeResolver works without the package bRacatus", {
  testthat::local_mocked_bindings(.has_bRacatus = function() FALSE)
  pts <- toy_range_points()
  ctry <- readRDS(toy_paths()$countries)
  expect_message(out <- rangeResolver(pts, xf = 'x', yf = 'y', .ntv.ctry = 'ESP', .inv.ctry = 'FRA',
                                      .countries.shapefile = ctry, cfsf = 'ISO', refRegions = toy_range_regions()),
                 'bRacatus is needed')
  expect_true(all(is.na(out$rangeResolver_bRacatus_test)))
  expect_match(out$rangeResolver_bRacatus_comments[1], 'not installed')
  #the user countries are still used
  expect_equal(out$rangeResolver_status, c('native', 'alien', 'unknown', 'unknown'))
})

test_that("rangeResolver reports why the bRacatus method cannot be performed, without errors or downloads", {
  #these checks stop before any function of bRacatus is called
  testthat::local_mocked_bindings(.has_bRacatus = function() TRUE)
  testthat::local_mocked_bindings(download.file = no_network, .package = 'utils')
  pts <- toy_range_points()
  ctry <- readRDS(toy_paths()$countries)
  #alien regions only: the model of bRacatus needs native regions
  out <- rangeResolver(pts, xf = 'x', yf = 'y', sp.name = 'Toy species', .countries.shapefile = ctry, cfsf = 'ISO',
                       resolveAlien = TRUE)
  expect_true(all(is.na(out$rangeResolver_bRacatus_test)))
  expect_match(out$rangeResolver_bRacatus_comments[1], 'native reference regions needed')
  #database not known
  out <- rangeResolver(pts, xf = 'x', yf = 'y', sp.name = 'Toy species', .countries.shapefile = ctry, cfsf = 'ISO',
                       resolveNative = TRUE, refRegions = 'myDatabase')
  expect_match(out$rangeResolver_bRacatus_comments[1], 'not known')
  #regions without any of the sets needed
  out <- rangeResolver(pts, xf = 'x', yf = 'y', .countries.shapefile = ctry, cfsf = 'ISO',
                       refRegions = list(myRegions = ctry))
  expect_match(out$rangeResolver_bRacatus_comments[1], 'Native, Alien')
  expect_true(all(out$rangeResolver_status == 'unknown'))
  #a single spatial object instead of a list
  out <- rangeResolver(pts, xf = 'x', yf = 'y', .countries.shapefile = ctry, cfsf = 'ISO', refRegions = ctry)
  expect_match(out$rangeResolver_bRacatus_comments[1], 'must be a list')
  #no native regions
  out <- rangeResolver(pts, xf = 'x', yf = 'y', .countries.shapefile = ctry, cfsf = 'ISO',
                       refRegions = list(Native = ctry[0, ], Alien = ctry))
  expect_match(out$rangeResolver_bRacatus_comments[1], 'native reference regions needed')
})

# occTest workflow ====
test_that("occTest output includes the range status of the toy records", {
  out <- run_toy()
  expect_true(all(rr_cols %in% names(out)))
  #records designed in Spain (native country), France (alien country) and Andorra (unknown status)
  expect_equal(toy_value(out, 1, 'rangeResolver_status'), 'native')
  expect_equal(toy_value(out, 38, 'rangeResolver_status'), 'alien')
  expect_equal(toy_value(out, 49, 'rangeResolver_status'), 'unknown')
  expect_equal(toy_value(out, 38, 'rangeResolver_userCountry_test'), TRUE)
  #consistent with the tests of countryStatusRange (unchanged)
  kept <- out[out$Exclude == 0, ]
  expect_equal(kept$rangeResolver_status == 'native', !kept$countryStatusRange_wrongNTV_test)
  expect_equal(kept$rangeResolver_status == 'alien', !kept$countryStatusRange_wrongINV_test)
  #nothing is excluded by default because of the range status
  expect_false(any(grepl('range', out$Reason)))
  #records filtered before (e.g. no coordinates) do not have a range status
  expect_true(is.na(toy_value(out, 31, 'rangeResolver_status')))
})

test_that("occFilter does not use the range status as evidence of error", {
  out <- run_toy()
  m <- readRDS(system.file('ext/fieldMetadata.rds', package = 'occTest'))
  expect_equal(unique(m$phase[m$testType == 'rangeResolver']), 'filter')
  f <- suppressWarnings(occFilter(out, by = 'testType'))
  expect_false(any(grepl('rangeResolver', names(f$summaryStats))))
  expect_false(any(grepl('rangeResolver', f$rule$test)))
})

test_that("occTest excludes the records in unknown ranges when asked", {
  out <- run_toy_with(function(s) {s$analysisSettings$countryStatusRange$excludeUnknownRanges <- TRUE; s})
  base <- run_toy()
  expect_equal(out$toyID, base$toyID)
  expect_equal(toy_value(out, 49, 'Exclude'), 1)
  expect_equal(toy_value(out, 49, 'Reason'), 'XY in not in invasive or native ranges')
  expect_equal(toy_value(out, 49, 'rangeResolver_status'), 'unknown')
  #excluded records are not analysed
  expect_true(is.na(toy_value(out, 49, 'geoOutliers_score')))
  #only that record is excluded in addition
  expect_equal(sum(out$Exclude), sum(base$Exclude) + 1)
})

test_that("occTest does not exclude all records as unknown when no range could be resolved", {
  expect_warning(
    out <- withCallingHandlers(
      suppressMessages(occTest::occTest(sp.name = 'Toy species', sp.table = toy_occ(),
                                        r.env = terra::rast(toy_paths()$env), r.dem = terra::rast(toy_paths()$dem),
                                        tableSettings = toy_settings()$tableSettings,
                                        analysisSettings = {s <- toy_settings(); s$analysisSettings$countryStatusRange$excludeUnknownRanges <- TRUE; s$analysisSettings},
                                        writeoutSettings = toy_settings()$writeoutSettings)),
      warning = function(w) if (!grepl('excludeUnknownRanges', conditionMessage(w))) invokeRestart('muffleWarning')),
    'excludeUnknownRanges not applied')
  expect_equal(sum(out$Exclude), sum(run_toy()$Exclude))
  expect_true(all(out$rangeResolver_status[out$Exclude == 0] == 'unknown'))
})

test_that("occTest excludes the records in alien or native ranges when asked", {
  base <- run_toy()
  out <- run_toy_with(function(s) {s$analysisSettings$rangeResolver$excludeAlienRanges <- TRUE; s})
  expect_equal(out$toyID, base$toyID)
  expect_equal(toy_value(out, 38, 'Exclude'), 1)
  expect_match(toy_value(out, 38, 'Reason'), 'alien range')
  expect_equal(sum(out$Exclude), sum(base$Exclude) + 1)
  #excluding the native range: only the records in France (alien) and Andorra (unknown) are analysed
  out <- run_toy_with(function(s) {s$analysisSettings$rangeResolver$excludeNativeRanges <- TRUE; s})
  expect_equal(out$toyID, base$toyID)
  expect_equal(sort(out$toyID[out$Exclude == 0]), c(38, 49))
  expect_true(all(grepl('native range', out$Reason[which(out$rangeResolver_status == 'native')])))
  #(with less than 5 records envOutliers is not performed and it does not output some of its comment columns)
  expect_true(all(names(out) %in% names(base)))
  expect_true(all(rr_cols %in% names(out)))
})

test_that("occTest performs the tests separately by range status when asked", {
  base <- run_toy()
  out <- run_toy_with(function(s) {s$analysisSettings$rangeResolver$testByRangeStatus <- TRUE; s})
  #same records, order and columns
  expect_equal(out$toyID, base$toyID)
  expect_equal(names(out), names(base))
  expect_equal(out$Exclude, base$Exclude)
  expect_equal(out$rangeResolver_status, base$rangeResolver_status)
  #tests that do not depend on the other records give the same results
  perRecord <- grep('^(centroidDetection|humanDetection|institutionLocality|landUse|timeAccuracy)_.*_test$',
                    names(out), value = TRUE)
  for (cc in perRecord) expect_equal(out[[cc]], base[[cc]], label = cc)
  #the record in France is the only alien record: it is an outlier of all records together,
  #but outliers cannot be tested within the alien range (one record)
  expect_gt(toy_value(base, 38, 'geoOutliers_score'), 0.5)
  expect_true(is.na(toy_value(out, 38, 'geoOutliers_score')))
  expect_true(is.na(toy_value(out, 49, 'envOutliers_bxp_test')))
  #records in the native range are tested (among them)
  nat <- which(out$rangeResolver_status == 'native')
  expect_false(all(is.na(out$geoOutliers_score[nat])))
  expect_false(all(is.na(out$envOutliers_bxp_test[nat])))
})

test_that("the group in which the records in unknown ranges are tested follows unknownTestGroup", {
  #native, alien, and unknown: closer to native (low probability of being native), closer to alien, equal signals, no signals
  df <- data.frame(rangeResolver_status = c('native', 'alien', rep('unknown', 4)),
                   rangeResolver_bRacatus_value = c(0.1, 0.9, 0.235, 0.07, 0.09, NA),
                   rangeResolver_bRacatus_nativeSignal = c(0.1, 0.9, 0.04, 0.01, 0, NA),
                   rangeResolver_bRacatus_alienSignal = c(0.9, 0.1, 0, 0.04, 0, NA))
  expect_equal(.rangeResolver_analysisGroup(df), df$rangeResolver_status)
  expect_message(g <- .rangeResolver_analysisGroup(df, 'closest'), '2 records in unknown ranges have no closest range')
  #resolved records keep their group whatever their signals
  expect_equal(g, c('native', 'alien', 'native', 'alien', 'unknown', 'unknown'))
  expect_equal(.rangeResolver_analysisGroup(df, 'native'), c('native', 'alien', rep('native', 4)))
  expect_equal(.rangeResolver_analysisGroup(df, 'alien'), c('native', 'alien', rep('alien', 4)))
})

test_that("occTest tests the records in unknown ranges with the group chosen in unknownTestGroup", {
  byRange <- function(group) run_toy_with(function(s) {
    s$analysisSettings$rangeResolver$testByRangeStatus <- TRUE
    s$analysisSettings$rangeResolver$unknownTestGroup <- group
    s})
  separate <- byRange('separate')
  out <- byRange('native')
  #the only change in the columns is the group used. Records, order and status are the same
  expect_false('rangeResolver_analysisGroup' %in% names(separate))
  expect_equal(setdiff(names(out), names(separate)), 'rangeResolver_analysisGroup')
  expect_equal(out$toyID, separate$toyID)
  expect_equal(out$rangeResolver_status, separate$rangeResolver_status)
  #the record in Andorra (unknown) is now tested with the native records
  expect_equal(toy_value(out, 49, 'rangeResolver_status'), 'unknown')
  expect_equal(toy_value(out, 49, 'rangeResolver_analysisGroup'), 'native')
  expect_true(is.na(toy_value(separate, 49, 'envOutliers_bxp_test')))
  expect_false(is.na(toy_value(out, 49, 'envOutliers_bxp_test')))
  #records filtered before the tests have no group
  expect_true(is.na(toy_value(out, 31, 'rangeResolver_analysisGroup')))
  #only user countries, without signals: there is no closest range and the results are those of 'separate'
  closest <- byRange('closest')
  expect_equal(toy_value(closest, 49, 'rangeResolver_analysisGroup'), 'unknown')
  expect_equal(closest$geoOutliers_score, separate$geoOutliers_score)
  #the option can be abbreviated, and the option used is kept in the settings of the output
  expect_equal(attr(byRange('nat'), 'Settings')$analysisSettings$rangeResolver$unknownTestGroup, 'native')
  #an option that does not exist stops the workflow
  expect_error(byRange('nearest'), 'should be one of')
})

test_that("occTest tests the records in unknown ranges with their closest range (bRacatus)", {
  skip_if_not_installed('bRacatus')
  #native in Spain, without alien regions: with a minimum native signal of 1 the records outside Spain are unknown
  out <- run_toy_with(function(s) {
    s$analysisSettings$rangeResolver$refRegions <- toy_range_regions()['Native']
    s$analysisSettings$rangeResolver$th.signal.native <- 1
    s$analysisSettings$rangeResolver$testByRangeStatus <- TRUE
    s$analysisSettings$rangeResolver$unknownTestGroup <- 'closest'
    s}, ntv.ctry = NULL, inv.ctry = NULL)
  kept <- out[out$Exclude == 0, ]
  expect_equal(toy_value(out, 49, 'rangeResolver_status'), 'unknown')
  expect_true(all(kept$rangeResolver_analysisGroup == 'native'))
  #a single group: the geographic outliers are those of all the records together
  expect_equal(out$geoOutliers_score, run_toy()$geoOutliers_score)
})

#range settings (toy settings) with some changes, and the message and the warning they give
range_guide <- function(..., excludeUnknown = FALSE, ntv.ctry = 'ESP', inv.ctry = 'FRA') {
  s <- toy_settings()$analysisSettings
  s$countryStatusRange$excludeUnknownRanges <- excludeUnknown
  s$rangeResolver <- utils::modifyList(s$rangeResolver, list(...))
  w <- testthat::capture_warnings(m <- testthat::capture_messages(.rangeResolver_guide(s, ntv.ctry, inv.ctry)))
  list(message = m, warning = w)
}

test_that("the message at the start describes how the ranges are treated with the settings given", {
  testthat::local_mocked_bindings(.has_bRacatus = function() TRUE)
  #default settings
  g <- range_guide()
  expect_length(g$warning, 0)
  expect_match(g$message, 'native countries (ESP); alien countries (FRA)', fixed = TRUE)
  expect_match(g$message, 'because of their range: none')
  expect_match(g$message, 'tested together')
  #it can be switched off
  expect_length(range_guide(verboseRange = FALSE)$message, 0)
  #nothing to resolve the status: nothing is excluded or tested separately
  g <- range_guide(ntv.ctry = NULL, inv.ctry = NULL, excludeUnknown = TRUE, testByRangeStatus = TRUE)
  expect_match(g$message, 'all records are unknown')
  expect_match(g$message, 'because of their range: none')
  expect_match(g$message, 'tested together')
  #exclusions
  g <- range_guide(excludeUnknown = TRUE, excludeAlienRanges = TRUE, testByRangeStatus = TRUE)
  expect_match(g$message, 'records in alien, unknown ranges')
  expect_false(grepl('Unknown records are tested', g$message))
  #tests by range
  expect_match(range_guide(testByRangeStatus = TRUE)$message, 'separately.*Unknown records are tested in their own group')
  expect_match(range_guide(testByRangeStatus = TRUE, unknownTestGroup = 'alien')$message, 'tested with the alien records')
  #reference regions, with and without bRacatus
  regsAlien <- toy_range_regions()['Alien']
  expect_match(range_guide(refRegions = toy_range_regions())$message, 'bRacatus with native and alien reference regions given by the user')
  testthat::local_mocked_bindings(.has_bRacatus = function() FALSE)
  expect_match(range_guide(refRegions = toy_range_regions())$message, 'regions are ignored: package bRacatus not installed')
  #regions without native regions cannot be used: nothing can be resolved or excluded
  g <- range_guide(refRegions = regsAlien, ntv.ctry = NULL, inv.ctry = NULL, excludeUnknown = TRUE)
  expect_match(g$message, 'all records are unknown.*refRegions is ignored.*because of their range: none')
  #rangeResolver switched off: unknown ranges are still excluded by country when both kinds of countries are given
  g <- range_guide(doRangeResolver = FALSE, excludeUnknown = TRUE)
  expect_match(g$message, 'not resolved.*records in unknown ranges')
  expect_match(range_guide(doRangeResolver = FALSE, excludeUnknown = TRUE, inv.ctry = NULL)$message, 'because of their range: none')
})

test_that("a warning explains what 'closest' does, or why it has no effect", {
  testthat::local_mocked_bindings(.has_bRacatus = function() TRUE)
  regs <- toy_range_regions()
  #the warning does not depend on verboseRange
  g <- range_guide(testByRangeStatus = TRUE, unknownTestGroup = 'closest', refRegions = regs, verboseRange = FALSE)
  expect_length(g$message, 0)
  expect_match(g$warning, 'highest bRacatus signal')
  expect_false(grepl('no alien reference regions', g$warning))
  #no alien regions
  g <- range_guide(testByRangeStatus = TRUE, unknownTestGroup = 'closest', refRegions = regs['Native'])
  expect_match(g$warning, 'no alien reference regions')
  #cases without effect
  expect_match(range_guide(testByRangeStatus = TRUE, unknownTestGroup = 'closest', refRegions = regs['Alien'])$warning, 'no effect')
  expect_match(range_guide(testByRangeStatus = TRUE, unknownTestGroup = 'closest', refRegions = regs,
                           methodRangeResolver = 'userCountry')$warning, "no effect.*methodRangeResolver 'all'")
  expect_match(range_guide(unknownTestGroup = 'closest', refRegions = regs)$warning, 'no effect.*testByRangeStatus')
  expect_match(range_guide(testByRangeStatus = TRUE, unknownTestGroup = 'closest')$warning, 'no effect.*no bRacatus signals')
  expect_match(range_guide(testByRangeStatus = TRUE, unknownTestGroup = 'closest', refRegions = regs, excludeUnknown = TRUE)$warning,
               'no effect.*excluded')
})

test_that("occTest prints the range settings at the start, also with verbose = FALSE", {
  run <- function(verboseRange) {
    s <- toy_settings()
    s$analysisSettings$rangeResolver$verboseRange <- verboseRange
    testthat::capture_messages(suppressWarnings(
      occTest::occTest(sp.name = 'Toy species', sp.table = toy_occ(), r.env = terra::rast(toy_paths()$env),
                       r.dem = terra::rast(toy_paths()$dem), ntv.ctry = 'ESP', inv.ctry = 'FRA',
                       tableSettings = s$tableSettings, analysisSettings = s$analysisSettings,
                       writeoutSettings = s$writeoutSettings, verbose = FALSE)))
  }
  skip_if_not_installed('geosphere')
  expect_equal(sum(grepl('ranges: settings of this run', run(TRUE))), 1)
  expect_false(any(grepl('ranges: settings of this run', run(FALSE))))
})

test_that("occTest works with settings created before rangeResolver existed, and when it is switched off", {
  base <- run_toy()
  #old settings lists do not have the rangeResolver block: defaults are used
  out <- run_toy_with(function(s) {s$analysisSettings$rangeResolver <- NULL; s})
  expect_equal(out$rangeResolver_status, base$rangeResolver_status)
  expect_true(attr(out, 'Settings')$analysisSettings$rangeResolver$doRangeResolver)
  #switched off: the columns are empty and records in unknown countries are excluded as before
  out <- run_toy_with(function(s) {
    s$analysisSettings$rangeResolver$doRangeResolver <- FALSE
    s$analysisSettings$countryStatusRange$excludeUnknownRanges <- TRUE
    s})
  expect_equal(names(out), names(base))
  expect_true(all(is.na(out$rangeResolver_status)))
  expect_equal(toy_value(out, 49, 'Exclude'), 1)
  expect_equal(toy_value(out, 49, 'Reason'), 'XY in not in invasive or native ranges')
})

test_that("occTest uses the reference regions given in the settings (bRacatus)", {
  skip_if_not_installed('bRacatus')
  #no user countries: the status comes from the reference regions (native in Spain, alien in France)
  out <- run_toy_with(function(s) {s$analysisSettings$rangeResolver$refRegions <- toy_range_regions(); s},
                      ntv.ctry = NULL, inv.ctry = NULL)
  expect_equal(toy_value(out, 1, 'rangeResolver_status'), 'native')
  expect_equal(toy_value(out, 38, 'rangeResolver_status'), 'alien')
  expect_equal(toy_value(out, 38, 'rangeResolver_statusSource'), 'bRacatus')
  #signals and position of the records in the output
  expect_true(all(c('rangeResolver_bRacatus_nativeSignal', 'rangeResolver_bRacatus_alienSignal') %in% names(out)))
  expect_match(toy_value(out, 38, 'rangeResolver_bRacatus_comments'), 'alienRange=in')
  #the minimum signals of the settings reach rangeResolver (a value out of range stops the workflow)
  expect_error(run_toy_with(function(s) {s$analysisSettings$rangeResolver$refRegions <- toy_range_regions()
                                         s$analysisSettings$rangeResolver$th.signal.alien <- 2; s},
                            ntv.ctry = NULL, inv.ctry = NULL), 'between 0 and 1')
  #the regions (spatial data) are not kept in the settings attached to the output
  expect_null(attr(out, 'Settings')$analysisSettings$rangeResolver$refRegions)
})

# reference regions provided by the user (occTest 2.1) ====
test_that("rangeResolver accepts the reference regions in different forms and gives the same results", {
  skip_if_not_installed('bRacatus')
  pts <- toy_range_points()[1:3, ]
  regs <- toy_range_regions()
  ref <- suppressWarnings(rangeResolver(pts, xf = 'x', yf = 'y', refRegions = regs))$rangeResolver_bRacatus_value
  same <- function(r) {
    p <- suppressWarnings(rangeResolver(pts, xf = 'x', yf = 'y', refRegions = r))$rangeResolver_bRacatus_value
    expect_equal(p, ref, tolerance = 1e-6)
  }
  #names are not case sensitive, and the order does not matter
  same(list(alien = regs$Alien, native = regs$Native, presence = regs$Presence))
  #Presence is optional (it is not used to estimate the status)
  same(list(Native = regs$Native, Alien = regs$Alien))
  #bare geometries (sfc): bRacatus ignores them, so they are converted to sf
  same(lapply(regs, sf::st_geometry))
  #terra objects
  same(lapply(regs, terra::vect))
  #another projection
  same(lapply(regs, sf::st_transform, crs = 3035))
  #built with bRacatus::giveRegions
  same(bRacatus::giveRegions(regs$Presence, regs$Native, regs$Alien))
  #Alien is optional: without alien regions, records far from the native regions (here in Australia) are unknown
  far <- data.frame(x = c(1.5, 151.2), y = c(41.9, -33.9))
  out <- suppressWarnings(rangeResolver(far, xf = 'x', yf = 'y', refRegions = list(Native = regs$Native)))
  expect_equal(out$rangeResolver_status, c('native', 'unknown'))
})

test_that("rangeResolver uses a range map prepared with bRacatus::rangeMaps (e.g. IUCN maps)", {
  skip_if_not_installed('bRacatus')
  #an IUCN-like range map: native in Spain, introduced in Australia, with the fields origin (1 native, 3 introduced) and legend.
  #rangeMaps() converts the map to 2 degree cells, so we use records far apart (Madrid and Sydney)
  ctry <- sf::st_as_sf(rnaturalearthdata::countries110)
  map <- ctry[ctry$iso_a3_eh %in% c('ESP', 'AUS'), 'iso_a3_eh']
  map$origin <- ifelse(map$iso_a3_eh == 'ESP', 1, 3)
  map$legend <- ifelse(map$iso_a3_eh == 'ESP', 'Extant (resident)', 'Introduced')
  pts <- data.frame(x = c(-3.7, 151.2), y = c(40.4, -33.9))
  for (regs in list(bRacatus::rangeMaps(map), bRacatus::rangeMaps(map, biogeo = 'origin', native = 1, alien = 3))) {
    out <- suppressWarnings(rangeResolver(pts, xf = 'x', yf = 'y', refRegions = regs))
    expect_equal(out$rangeResolver_status, c('native', 'alien'))
  }
})

test_that("rangeResolver finds France and Norway with the default countries (field iso_a3_eh)", {
  #in Natural Earth, iso_a3 is '-99' for France and Norway
  pts <- data.frame(x = c(2.35, 10.7, -3.7), y = c(48.85, 59.9, 40.4))
  out <- rangeResolver(pts, xf = 'x', yf = 'y', .ntv.ctry = c('FRA', 'NOR'))
  expect_equal(out$rangeResolver_status, c('native', 'native', 'unknown'))
  s <- defaultSettings()$analysisSettings$countryStatusRange
  expect_equal(s$countryfield.shapefile, 'iso_a3_eh')
  out <- rangeResolver(pts, xf = 'x', yf = 'y', .ntv.ctry = c('FRA', 'NOR'),
                       .countries.shapefile = s$countries.shapefile, cfsf = s$countryfield.shapefile)
  expect_equal(out$rangeResolver_status, c('native', 'native', 'unknown'))
  #with the field iso_a3, the records get no country and a warning
  expect_warning(out <- rangeResolver(pts, xf = 'x', yf = 'y', .ntv.ctry = c('FRA', 'NOR'),
                                      .countries.shapefile = s$countries.shapefile, cfsf = 'iso_a3'), 'iso_a3_eh')
  expect_equal(out$rangeResolver_status, rep('unknown', 3))
})


test_that("occTest drops the spatial data from the settings attached to the output, unless asked to keep them", {
  dropped <- attr(run_toy_with(), 'Settings')$analysisSettings
  expect_null(dropped$countryStatusRange$countries.shapefile)
  expect_null(dropped$humanDetection$ras.hii)
  #the old names of the settings blocks are not added
  expect_false(any(c('rangeAnalysis', 'humanAnalysis') %in% names(dropped)))
  kept <- attr(run_toy_with(return.spatial.data = TRUE), 'Settings')$analysisSettings
  expect_s3_class(kept$countryStatusRange$countries.shapefile, 'sf')
})
