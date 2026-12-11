#(occTest 2.0) ====
# Build the "toy" example: a small synthetic dataset with KNOWN properties.
# Each record (toyID) has been designed to trigger (or not) a specific test of occTest.
# It is used by the unit tests (tests/testthat) to check that code changes do not
# modify the behaviour of the tests (stability / regression checks).
#
# Run from the package root:  source('data-raw/make_toy.R')
# Outputs (small files, a few KB):
#   inst/ext/toy/toyOcc.csv           occurrence table (GBIF-like column names + toyID)
#   inst/ext/toy/toyEnv.tif           2-layer environment (temperature and precipitation gradients + 1 anomalous cell)
#   inst/ext/toy/toyDEM.tif           flat elevation (500 m)
#   inst/ext/toy/toyHii.tif           human influence (0 everywhere, 80 in one cell)
#   inst/ext/toy/toyLandUse.tif       land use (code 1 everywhere, code 2 in one cell)
#   inst/ext/toy/toyCountries.rds     countries (ESP, FRA, AND) cropped to the toy extent, field 'ISO'
#   tests/testthat/fixtures/toy_expected.csv   truth table: toyID, column, expected value
#
# Geography: the toy extent lies inside Catalonia (Spain), southern France and the Mediterranean sea
# (lon -1 to 4, lat 40 to 44), 0.05 degree grid.

library(terra)
library(sf)
set.seed(1)
suppressMessages(sf::sf_use_s2(FALSE))

outDir <- 'inst/ext/toy'
dir.create(outDir, showWarnings = FALSE, recursive = TRUE)
dir.create('tests/testthat/fixtures', showWarnings = FALSE, recursive = TRUE)

toyExt <- c(xmin = -1, xmax = 4, ymin = 40, ymax = 44)
res <- 0.05

# countries / land polygon ====
ctry <- readRDS('inst/ext/countries.rds')
ctry <- sf::st_as_sf(ctry)
ctry <- suppressWarnings(sf::st_crop(ctry, sf::st_bbox(toyExt, crs = sf::st_crs(4326))))
ctry <- ctry[!sf::st_is_empty(ctry), c('ISO')]
#simplify a bit to keep the file small (all toy rasters are derived from this same polygon)
ctry <- suppressWarnings(sf::st_simplify(ctry, dTolerance = 0.002, preserveTopology = TRUE))
saveRDS(ctry, file.path(outDir, 'toyCountries.rds'))

# environment ====
r <- terra::rast(xmin = toyExt['xmin'], xmax = toyExt['xmax'],
                 ymin = toyExt['ymin'], ymax = toyExt['ymax'],
                 resolution = res, crs = 'EPSG:4326')
xy <- terra::xyFromCell(r, 1:terra::ncell(r))
temp <- r; terra::values(temp) <- round(20 - (xy[, 2] - 40) * 3, 2)       #temperature gradient with latitude
prec <- r; terra::values(prec) <- round(500 + (xy[, 1] + 1) * 100, 1)     #precipitation gradient with longitude
#the anomalous environmental cell (record 39 will fall here)
envAnomalyXY <- cbind(1.705, 41.835)
temp[terra::cellFromXY(temp, envAnomalyXY)] <- 60
env <- c(temp, prec)
names(env) <- c('temp', 'prec')
#sea = NA
landVect <- terra::vect(ctry)
env <- terra::mask(env, landVect)

# elevation, human influence, land use ====
dem <- r; terra::values(dem) <- 500; names(dem) <- 'DEM'
dem <- terra::mask(dem, landVect)

hii <- r; terra::values(hii) <- 0; names(hii) <- 'hii'
hiiXY <- cbind(1.525, 41.965)                       #record 40 will fall here
hii[terra::cellFromXY(hii, hiiXY)] <- 80

lu <- r; terra::values(lu) <- 1; names(lu) <- 'landUse'
luXY <- cbind(1.885, 42.085)                        #record 47 will fall here
lu[terra::cellFromXY(lu, luXY)] <- 2

terra::writeRaster(env, file.path(outDir, 'toyEnv.tif'), overwrite = TRUE, datatype = 'FLT4S', gdal = c('COMPRESS=DEFLATE'))
terra::writeRaster(dem, file.path(outDir, 'toyDEM.tif'), overwrite = TRUE, datatype = 'INT2S', gdal = c('COMPRESS=DEFLATE'))
terra::writeRaster(hii, file.path(outDir, 'toyHii.tif'), overwrite = TRUE, datatype = 'INT1U', gdal = c('COMPRESS=DEFLATE'))
terra::writeRaster(lu,  file.path(outDir, 'toyLandUse.tif'), overwrite = TRUE, datatype = 'INT1U', gdal = c('COMPRESS=DEFLATE'))

# occurrences ====
#helper: center of the grid cell containing a point
cellCenter <- function(x, y) terra::xyFromCell(r, terra::cellFromXY(r, cbind(x, y)))

#1-30 core cluster in inland Catalonia (ESP): one record per grid cell, close to the cell centre
coreGrid <- expand.grid(x = seq(1.25, 2.15, length.out = 6), y = seq(41.65, 42.15, length.out = 5))
coreCent <- cellCenter(coreGrid$x, coreGrid$y)
core <- data.frame(toyID = 1:30,
                   decimalLongitude = round(coreCent[, 1] + runif(30, -0.01, 0.01), 4),
                   decimalLatitude  = round(coreCent[, 2] + runif(30, -0.01, 0.01), 4),
                   eventDate = format(as.Date('2000-01-01') + sample(0:7300, 30), '%Y-%m-%d'),
                   verbatimLocality = '',
                   countryCode = 'ESP',
                   recordedElevation = 500,
                   coordinateUncertaintyInMeters = 10,
                   datasetName = 'toyDataset',
                   stringsAsFactors = FALSE)

#37: a coastal record in the sea, one cell off the coast (it should be moved to the nearest land cell)
#    we search a sea cell (NA in env) whose 8 neighbours include land cells, near Barcelona
seaCells <- which(is.na(terra::values(env[[1]], mat = FALSE)))
seaCells <- seaCells[terra::xyFromCell(r, seaCells)[, 1] > 2.0 & terra::xyFromCell(r, seaCells)[, 1] < 2.6 &
                     terra::xyFromCell(r, seaCells)[, 2] > 41.2 & terra::xyFromCell(r, seaCells)[, 2] < 41.45]
coastalSea <- NULL
for (cc in seaCells) {
  nb <- terra::adjacent(r, cc, directions = 8)
  if (any(!is.na(terra::values(env[[1]], mat = FALSE)[nb]))) {
    p <- terra::xyFromCell(r, cc)
    inLand <- lengths(sf::st_intersects(sf::st_as_sf(data.frame(x = p[1], y = p[2]), coords = c('x', 'y'), crs = 4326), ctry)) > 0
    if (!inLand) {coastalSea <- p; break}
  }
}
stopifnot(!is.null(coastalSea))

#template for special records (all valid and similar to the core unless stated)
special <- function(id, x, y, ...) {
  d <- data.frame(toyID = id, decimalLongitude = x, decimalLatitude = y,
                  eventDate = '2010-06-15', verbatimLocality = '', countryCode = 'ESP',
                  recordedElevation = 500, coordinateUncertaintyInMeters = 10,
                  datasetName = 'toyDataset', stringsAsFactors = FALSE)
  mods <- list(...)
  for (m in names(mods)) d[[m]] <- mods[[m]]
  d
}
dupGridXY <- cellCenter(core$decimalLongitude[2], core$decimalLatitude[2])

specials <- rbind(
  special(31, NA, NA),                                                         #missing coordinates
  special(32, 200, 41.9),                                                      #invalid coordinates
  special(33, 0, 0),                                                           #zero coordinates
  special(34, core$decimalLongitude[1], core$decimalLatitude[1]),              #exact duplicate of record 1
  special(35, round(dupGridXY[1] + ifelse(core$decimalLongitude[2] > dupGridXY[1], -0.015, 0.015), 4),
              round(dupGridXY[2] + ifelse(core$decimalLatitude[2]  > dupGridXY[2], -0.015, 0.015), 4)), #same grid cell as record 2
  special(36, 3.5, 40.5),                                                      #open sea
  special(37, round(coastalSea[1], 4), round(coastalSea[2], 4)),               #sea, next to the coast (reassigned)
  special(38, 1.5, 43.8, countryCode = 'FRA'),                                 #far away, in France
  special(39, envAnomalyXY[1], envAnomalyXY[2]),                               #environmental anomaly cell
  special(40, hiiXY[1], hiiXY[2]),                                             #high human influence cell
  special(41, 1.345, 41.71, verbatimLocality = 'Jardin Botanico de Barcelona'),#botanical garden locality
  special(42, 2.06, 41.71, countryCode = 'FRA'),                               #reported FRA but located in ESP
  special(43, 1.52, 41.72, eventDate = NA),                                    #no date
  special(44, 1.88, 41.72, eventDate = 'not a date'),                          #unknown date format
  special(45, 2.06, 41.96, eventDate = '1850-06-01'),                          #date out of range (iniDate 1900)
  special(46, 1.345, 42.09, recordedElevation = 2500),                         #recorded elevation != DEM (500)
  special(47, luXY[1], luXY[2]),                                               #land use code 2
  special(48, 1.715, 42.09, coordinateUncertaintyInMeters = 20000),            #very low coordinate accuracy (20 km >> 0.05 deg cells)
  special(49, 1.55, 42.55, countryCode = 'AND')                                #in Andorra: neither native nor invasive country (unknown status)
)
toyOcc <- rbind(core, specials)
utils::write.csv(toyOcc, file.path(outDir, 'toyOcc.csv'), row.names = FALSE, na = '')

# truth table ====
#value: expected value of the column for that record. TRUE/FALSE for *_test columns,
#numbers for Exclude / score bounds (columns ending in '>=' or '<=' are bounds checked in the tests)
truth <- rbind(
  #filter phase
  data.frame(toyID = 31, column = 'coordIssues_coordMissing_test', value = 'TRUE'),
  data.frame(toyID = 32, column = 'coordIssues_invalidCoord_test', value = 'TRUE'),
  data.frame(toyID = 33, column = 'coordIssues_zeroCoord_test',    value = 'TRUE'),
  data.frame(toyID = 34, column = 'duplicates_dupExact_test',      value = 'TRUE'),
  data.frame(toyID = 35, column = 'duplicates_dupGrid_test',       value = 'TRUE'),
  data.frame(toyID = 36, column = 'coordIssues_wrongHabitat_test', value = 'TRUE'),
  data.frame(toyID = c(31:36), column = 'Exclude', value = '1'),
  #coastal reassignment: kept, not wrong habitat
  data.frame(toyID = 37, column = 'Exclude', value = '0'),
  data.frame(toyID = 37, column = 'coordIssues_wrongHabitat_test', value = 'FALSE'),
  #test phase
  data.frame(toyID = 38, column = 'countryStatusRange_wrongNTV_test', value = 'TRUE'),
  data.frame(toyID = 38, column = 'countryStatusRange_wrongINV_test', value = 'FALSE'),
  data.frame(toyID = 38, column = 'geoOutliers_score>=', value = '0.5'),
  #univariate (deterministic) environmental outlier methods must flag the anomalous cell
  data.frame(toyID = 39, column = c('envOutliers_bxp_test', 'envOutliers_Grubbs_test', 'envOutliers_Rosner_test'), value = 'TRUE'),
  data.frame(toyID = 39, column = 'envOutliers_score>=', value = '0.3'),
  data.frame(toyID = 39, column = 'geoOutliers_score<=', value = '0.25'),
  data.frame(toyID = 40, column = 'humanDetection_HumanInfluence_test', value = 'TRUE'),
  data.frame(toyID = 41, column = 'institutionLocality_fromBotanicLocalityName_test', value = 'TRUE'),
  data.frame(toyID = 42, column = 'countryStatusRange_wrongCTRY_test', value = 'TRUE'),
  data.frame(toyID = 43, column = 'timeAccuracy_noDate_test', value = 'TRUE'),
  data.frame(toyID = 44, column = 'timeAccuracy_noDateFormatKnown_test', value = 'TRUE'),
  data.frame(toyID = 45, column = 'timeAccuracy_outDateRange_test', value = 'TRUE'),
  data.frame(toyID = 46, column = 'geoenvLowAccuracy_elevDiff_test', value = 'TRUE'),
  data.frame(toyID = 47, column = 'landUse_wrongLU_test', value = 'TRUE'),
  data.frame(toyID = 48, column = 'geoenvLowAccuracy_percDiffCell_test', value = 'TRUE'),
  #reassigned coastal record moved to the nearest land cell, original coordinates kept
  data.frame(toyID = 37, column = 'x_original', value = as.character(round(coastalSea[1], 4))),
  #core records: kept, native, not flagged by the designed tests
  data.frame(toyID = 1:30, column = 'Exclude', value = '0'),
  data.frame(toyID = 1:30, column = 'countryStatusRange_wrongNTV_test', value = 'FALSE'),
  data.frame(toyID = 1:30, column = 'countryStatusRange_wrongCTRY_test', value = 'FALSE'),
  data.frame(toyID = 1:30, column = 'humanDetection_HumanInfluence_test', value = 'FALSE'),
  data.frame(toyID = 1:30, column = 'institutionLocality_fromBotanicLocalityName_test', value = 'FALSE'),
  data.frame(toyID = 1:30, column = 'timeAccuracy_noDate_test', value = 'FALSE'),
  data.frame(toyID = 1:30, column = 'timeAccuracy_noDateFormatKnown_test', value = 'FALSE'),
  data.frame(toyID = 1:30, column = 'timeAccuracy_outDateRange_test', value = 'FALSE'),
  data.frame(toyID = 1:30, column = 'geoenvLowAccuracy_elevDiff_test', value = 'FALSE'),
  data.frame(toyID = 1:30, column = 'landUse_wrongLU_test', value = 'FALSE'),
  data.frame(toyID = 1:30, column = 'geoenvLowAccuracy_percDiffCell_test', value = 'FALSE'),
  #by design wrongNTV and wrongINV are independent tests: with ntv.ctry='ESP' and inv.ctry='FRA',
  #records in ESP (native) are flagged by wrongINV because they are not in an invasive country,
  #and records in FRA (invasive) are flagged by wrongNTV. Records flagged by BOTH are in countries
  #of unknown status for the species (record 49, Andorra), which makes them easy to select or filter.
  data.frame(toyID = 1:30, column = 'countryStatusRange_wrongINV_test', value = 'TRUE'),
  data.frame(toyID = 49, column = c('countryStatusRange_wrongNTV_test', 'countryStatusRange_wrongINV_test'), value = 'TRUE'),
  data.frame(toyID = 49, column = 'countryStatusRange_wrongCTRY_test', value = 'FALSE'),
  data.frame(toyID = 1:30, column = 'geoOutliers_score<=', value = '0.5')
)
utils::write.csv(truth, 'tests/testthat/fixtures/toy_expected.csv', row.names = FALSE)

message('toy files written: ', paste(list.files(outDir), collapse = ', '))
