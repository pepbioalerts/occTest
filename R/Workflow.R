# occTest ========================================

#'Occurrence tests 
#'
#'Perform tests for data quality in species occurrence  using several methods
#' @param sp.name \emph{character}. Name of the species.
#' @param habitat \emph{character}. Define the species habitat. Only "terrestrial" and "sea" implemented. Default to NULL.
#' @param sp.table \emph{data.frame.} Object with the coordinate data.
#' @param r.env \emph{SpatRaster}. Environmental data(e.g. typically climatic.
#' @param tableSettings \emph{list}. Elements corresponding to different settings of the input occurrence table. 
#' @param analysisSettings \emph{list}. Elements corresponding to different settings of the analysis functions . 
#' @param gradingSettings \emph{list}. Not implemented yet. Defaults to NULL.Elements corresponding to different settings of the analysis functions . 
#' @param writeoutSettings \emph{list}. Elements corresponding to different settings of the analysis functions . 
#' @param return.spatial.data \emph{logical}. Should the spatial dataset of \code{analysisSettings} attached to the metadata?, default is FALSE to save memory
#' @param r.dem \emph{SpatRaster} object. Elevation data (in meters).
#' @param ntv.ctry \emph{character}. Vector with ISO3 code of the countries where species is considered native
#' @param inv.ctry \emph{character}. Vector with ISO3 code of the countries where species is considered invasive 
#' @param resolveAlienCtry \emph{logical}. To automatically try to detect regions where the species is considered alien. (occTest 2.1) It uses reference regions and the package bRacatus, see \link[occTest]{rangeResolver}. Only for plants, and only used together with resolveNativeCtry. Default FALSE
#' @param resolveNativeCtry \emph{logical}. To automatically try to detect regions where the species is considered native. (occTest 2.1) It uses reference regions and the package bRacatus, see \link[occTest]{rangeResolver}. Only for plants: for other groups provide ntv.ctry and inv.ctry, or reference regions in analysisSettings$rangeResolver$refRegions. Default FALSE
#' @param interactiveMode \emph{logical}. Should prompts be ouput for some decisions taken by the workflow? Deafult FALSE,
#' @param verbose \emph{logical}. Print workflow information? Default to FALSE
#' @param doParallel \emph{logical}. Should some operations be run in parellel when possible? Default to FALSE
#' @param mc.cores \emph{numeric}. If doParallel is TRUE, then how many cores to use? Default to 2
#' @returns \emph{data.frame} with the tests performed (field $_test), specific comment for the tests ($_comments), the exact value of the test ($_value), and scores summarizing results across tests with an objective ($_score) 
#' @note 
#' The output dataframe allows users to classify or scrub the occurrences the way they want to. \cr
#' The names of the columns in the output object have the following naming convention: \cr
#' $AnalysisType$_$SpecificTest$_value: numeric or logical. Shows the quantitative result of the test (sometimes the same as in the result of the _test) \cr
#' $AnalysisType$_$SpecificTest$_test: logical Shows whether the occurrence passes or not the test, being TRUE a flag for a wrong record and NA indicating that the test was not performed on that record. \cr
#' $AnalysisType$_$SpecificTest$_comment: character. Shows some comments related to the specific test.\cr
#' (occTest 2.1) The range status of each record is given in the rangeResolver columns (see \link[occTest]{rangeResolver}): rangeResolver_status indicates whether the record is in the 'native', 'alien' or 'unknown' range of the species, 
#' and rangeResolver_statusSource the method that decided it. In the rangeResolver_*_test columns TRUE indicates alien and FALSE native. 
#' For the method bRacatus, rangeResolver_bRacatus_nativeSignal and rangeResolver_bRacatus_alienSignal give the signal that the record receives from the native and the alien reference regions, 
#' and rangeResolver_bRacatus_comments gives the position of the record in the native and in the alien range ('in', 'in-near', 'out-near' or 'out', being 'near' close to the border). These columns are informative and are not used by \link[occTest]{occFilter}. 
#' The settings in analysisSettings$rangeResolver allow to exclude the records in native or alien ranges from the analysis (excludeNativeRanges, excludeAlienRanges), 
#' and to perform the tests separately for the records in native, alien and unknown ranges (testByRangeStatus). 
#' With testByRangeStatus, unknownTestGroup decides how the records in unknown ranges are tested: in their own group ('separate', default), 
#' with the native or the alien records according to the highest of their bRacatus signals ('closest'; without alien reference regions this is the native group, even if inv.ctry is given, 
#' and records without signals or with equal signals stay in their own group), or always with the 'native' or the 'alien' records. 
#' The status of the records does not change: when unknownTestGroup is not 'separate', the group in which each record was tested is given in the column rangeResolver_analysisGroup. 
#' A warning at the start explains the consequences of 'closest'. 
#' A message at the start summarises how the ranges are resolved, excluded and tested with the settings given. It does not depend on \code{verbose}: 
#' switch it off with analysisSettings$rangeResolver$verboseRange = FALSE. 
#' Records in unknown ranges are excluded with analysisSettings$countryStatusRange$excludeUnknownRanges. \cr
#' Examples: HumanDetection_HumanInfluence_value gives you the score of current human influence in the record HumanDetection_HumanInfluence_test gives you whether we consider the former value an error/bias (TRUE) or not (FALSE) HumanDetection_HumanInfluence_comment gives you a commen that give further detail on the analysis. In this case that the threshold of 45 was used for the test. HumanDetection_score summarizes all the other HumanDetection tests and outputs a value from 0 to 1. A value of 0.5 would indicate that half of the tests used indicate that is an a Human signal in the record.
#' @examples
#' \donttest{
#' #toy example (see data-raw/make_toy.R in the source package), running offline:
#' #all the spatial data needed is provided in the settings
#' toyDir <- system.file('ext/toy', package = 'occTest')
#' occData <- read.csv(file.path(toyDir, 'toyOcc.csv'))
#' renv <- terra::rast(file.path(toyDir, 'toyEnv.tif'))
#' dem <- terra::rast(file.path(toyDir, 'toyDEM.tif'))
#' ctry <- readRDS(file.path(toyDir, 'toyCountries.rds'))
#' settings <- defaultSettings()
#' settings$analysisSettings$landSurfacePol <- ctry
#' settings$analysisSettings$countryStatusRange$countries.shapefile <- ctry
#' settings$analysisSettings$countryStatusRange$countryfield.shapefile <- 'ISO'
#' settings$analysisSettings$centroidDetection$methodCentroidDetection <- 'CoordinateCleaner'
#' settings$analysisSettings$humanDetection$ras.hii <- terra::rast(file.path(toyDir, 'toyHii.tif'))
#' settings$analysisSettings$humanDetection$methodHumanDetection <- 'hii'
#' settings$analysisSettings$landUse$doLandUse <- FALSE
#' settings$analysisSettings$geoOutliers$methodGeoOutliers <- c('alphaHull','distance','median',
#'                                                              'grubbs','dixon','rosner','mcp')
#' settings$writeoutSettings$output.dir <- tempdir()
#' out <- occTest(sp.name = 'Toy species',
#'                sp.table = occData, ntv.ctry = 'ESP', inv.ctry = 'FRA',
#'                tableSettings = settings$tableSettings,
#'                writeoutSettings = settings$writeoutSettings,
#'                analysisSettings = settings$analysisSettings,
#'                r.env = renv, r.dem = dem)
#' #scores of the geographic outlier tests
#' table(out$geoOutliers_score, useNA = 'ifany')
#' }
#' @export
occTest = function(
  sp.name,
  habitat=NULL,
  sp.table,
  r.env,
  
  tableSettings=NULL,
  analysisSettings=NULL,
  writeoutSettings=NULL,
  gradingSettings=NULL,
  return.spatial.data=FALSE,
  
  r.dem=NULL,
  ntv.ctry=NULL,
  inv.ctry=NULL,
  resolveAlienCtry=FALSE,
  resolveNativeCtry=FALSE,
  
  interactiveMode=FALSE,
  verbose = FALSE,
  doParallel=FALSE,
  mc.cores=2){
  tictoc::tic()
  ### STEP 00: Initial checks ====
  #set timer
  tictoc::tic('Initial checks and formatting')
  message('Initial checks and formatting started...')
  #identify starting issues and convert to the right type of object
  if(missing(sp.table)) stop('missing sp.table')
  if(missing(r.env)) stop('missing r.env')
  if (any(grepl('-', names (r.env)))) stop('the character "-" is part of the raster layer names. This will bring a lot of issues downstream. Please modify layer names')
  if(!inherits(r.env,'SpatRaster')) stop('raster is not at SpatRaster object')
  if(!is.null(r.dem)  & !inherits(r.dem,'SpatRaster')) stop('DEM raster is not at SpatRaster object')
  #(occTest 2.0) no internet is now a warning instead of an error: the workflow can run offline
  #(occTest 2.0) if the user provides the spatial data (hii raster, land polygons, centroids...) in analysisSettings
  if(! pingr::is_online(timeout=3)) warning('You seem not to have Internet connection. Tests relying on default spatial data downloaded at run time may fail. Provide your own spatial data in analysisSettings to run offline')
  
  sp.table <- as.data.frame (sp.table)
  #(occTest 2.0) spatial operations of the workflow assume planar geometry (s2 off), as before. Before, s2 was
  #(occTest 2.0) switched off inside countryStatusRangeAnalysis and left off for the whole R session; now it is
  #(occTest 2.0) switched off for the duration of occTest() and the user's setting is restored on exit
  old.s2 = sf::sf_use_s2()
  on.exit(suppressMessages(sf::sf_use_s2(old.s2)), add = TRUE)
  suppressMessages(sf::sf_use_s2(FALSE))

    ### STEP 0: Load settings and study native and invasive countries ====
  if (is.null(tableSettings) | is.null(analysisSettings) | is.null(writeoutSettings)) defaultSettings = occTest::defaultSettings()
  
  #load table settings(old stuff, we  could attach the different labels)
  if(is.null(tableSettings)){ tableSettings = defaultSettings$tableSettings}
  x.field             = tableSettings$x.field
  y.field             = tableSettings$y.field
  if (! all(c(x.field,y.field)%in%  names(sp.table))){stop('No coordinate fields specified')}
  
  #set table field names
  ## taxonobservation.id
  taxonobservation.id = tableSettings$taxonobservation.id
  if (!is.null(taxonobservation.id)){
    if(! taxonobservation.id %in% names(sp.table))   taxonobservation.id = NULL
  }
  ## t.field
  t.field             = tableSettings$t.field
  if (!is.null(t.field)){
    if(! t.field %in% names(sp.table))   t.field = NULL
  }
  ## l.field
  l.field             = tableSettings$l.field  
  if (!is.null(l.field)){
    if(! l.field %in% names(sp.table))   l.field = NULL
  }
  ## c.field
  c.field             = tableSettings$c.field
  if (!is.null(c.field)){
    if(! c.field %in% names(sp.table))   c.field = NULL
  }
  ## e.field
  e.field             = tableSettings$e.field
  if (!is.null(e.field)){
    if(! e.field %in% names(sp.table))   e.field = NULL
  }
  ## a.field
  a.field             = tableSettings$a.field
  if (!is.null(a.field)){
    if(any(! a.field %in% names(sp.table)))   a.field = NULL
  }
  ## ds.field
  ds.field            =  tableSettings$ds.field
  if (!is.null(ds.field)){
    if(! ds.field %in% names(sp.table))   ds.field = NULL
  }

  #load analysisSettings
  if(is.null(analysisSettings)) analysisSettings = defaultSettings$analysisSettings
  #(occTest 2.0) settings lists created with previous versions (e.g. inst/ext/exSettings.rds) may lack some keys.
  #(occTest 2.0) filterAtlas missing made 'if (!filterAtlas)' crash; we now default to FALSE (same as defaultSettings)
  if (is.null(analysisSettings$filterAtlas)) analysisSettings$filterAtlas = FALSE
  #(occTest 2.0) default coastal reassignment if missing
  if (is.null(analysisSettings$doCoastalReassignment)) analysisSettings$doCoastalReassignment = TRUE
  #(occTest 2.0) old settings named the land use block 'landUseType', the workflow reads 'landUse'
  if (is.null(analysisSettings$landUse) & !is.null(analysisSettings$landUseType)) analysisSettings$landUse = analysisSettings$landUseType
  filterAtlas =analysisSettings$filterAtlas
  coordinate.decimal.precision = analysisSettings$geoSettings$coordinate.decimal.precision
  points.crs = analysisSettings$geoSettings$points.crs
  doCoastalReassignment = analysisSettings$doCoastalReassignment
  countries.shapefile = analysisSettings$countryStatusRange$countries.shapefile
  landSurfacePol = analysisSettings$landSurfacePol
  if (!any (class(countries.shapefile) %in% c('sf'))) {countries.shapefile <- sf::st_as_sf(countries.shapefile)}
  countryfield.shapefile = analysisSettings$countryStatusRange$countryfield.shapefile
  doRangeAnalysis = analysisSettings$countryStatusRange$doRangeAnalysis
  excludeUnknownRanges = analysisSettings$countryStatusRange$excludeUnknownRanges
  excludeNotmatchCountry = analysisSettings$countryStatusRange$excludeNotmatchCountry
  doCountryRecordAnalysis = analysisSettings$countryStatusRange$doCountryRecordAnalysis
  #(occTest 2.1) settings to resolve the range status of the records (see rangeResolver).
  #(occTest 2.1) settings lists created with previous versions lack this block (or some keys): defaults are used
  rangeResolverDefaults = list (doRangeResolver=TRUE, methodRangeResolver='all', refRegions='wcvp',
                                th.native=0.75, th.alien=0.25, th.signal.native=0.05, th.signal.alien=0.05, th.border.km=50,
                                excludeNativeRanges=FALSE, excludeAlienRanges=FALSE, testByRangeStatus=FALSE,
                                unknownTestGroup='separate', verboseRange=TRUE)
  if (is.null(analysisSettings$rangeResolver)) analysisSettings$rangeResolver = list ()
  for (i in names (rangeResolverDefaults)){
    if (is.null(analysisSettings$rangeResolver[[i]])) analysisSettings$rangeResolver[[i]] = rangeResolverDefaults[[i]]
  }
  doRangeResolver = isTRUE (analysisSettings$rangeResolver$doRangeResolver)
  methodRangeResolver = analysisSettings$rangeResolver$methodRangeResolver
  refRegions = analysisSettings$rangeResolver$refRegions
  th.native = analysisSettings$rangeResolver$th.native
  th.alien = analysisSettings$rangeResolver$th.alien
  th.signal.native = analysisSettings$rangeResolver$th.signal.native
  th.signal.alien = analysisSettings$rangeResolver$th.signal.alien
  th.border.km = analysisSettings$rangeResolver$th.border.km
  excludeNativeRanges = isTRUE (analysisSettings$rangeResolver$excludeNativeRanges)
  excludeAlienRanges = isTRUE (analysisSettings$rangeResolver$excludeAlienRanges)
  testByRangeStatus = isTRUE (analysisSettings$rangeResolver$testByRangeStatus)
  #(occTest 2.1) group in which the records in unknown ranges are tested when testByRangeStatus is TRUE (an unknown option stops here)
  unknownTestGroup = match.arg (analysisSettings$rangeResolver$unknownTestGroup, c('separate','closest','native','alien'))
  #(occTest 2.1) the option resolved is kept in the settings (match.arg accepts abbreviations), as the guide below reads it from there
  analysisSettings$rangeResolver$unknownTestGroup = unknownTestGroup
  #(occTest 2.1) tell the user how the ranges will be treated with these settings (switch off with verboseRange), and warn about 'closest'
  .rangeResolver_guide (analysisSettings, ntv.ctry=ntv.ctry, inv.ctry=inv.ctry,
                        resolveNative=resolveNativeCtry, resolveAlien=resolveAlienCtry)
  
  doCentroidDetection = analysisSettings$centroidDetection$doCentroidDetection
  methodCentroidDetection = analysisSettings$centroidDetection$methodCentroidDetection
  #(occTest 2.0) optional user-provided centroid table for the BIEN method (NULL = download default)
  centroidData = analysisSettings$centroidDetection$centroidData
  doHumanDetection = analysisSettings$humanDetection$doHumanDetection
  methodHumanDetection = analysisSettings$humanDetection$methodHumanDetection
  th.human.influence = analysisSettings$humanDetection$th.human.influence
  ras.hii = analysisSettings$humanDetection$ras.hii
  #(occTest 2.0) optional user-provided urban areas polygons (sf) (NULL = download from rnaturalearth)
  urbanAreas = analysisSettings$humanDetection$urbanAreas
  
  doLandUseSelect = analysisSettings$landUse$doLandUse
  methodLandUseSelect = analysisSettings$landUse$methodLandUse
  landUseCodes = analysisSettings$landUse$landUseCodes
  ras.landUse = analysisSettings$landUse$ras.landUse

  doInstitutionLocality = analysisSettings$institutionLocality$doInstitutionLocality
  methodInstitutionLocality = analysisSettings$institutionLocality$methodInstitutionLocality
  
  doGeoOutliers = analysisSettings$geoOutliers$doGeoOutliers
  methodGeoOutliers = analysisSettings$geoOutliers$methodGeoOutliers
  alpha.parameter = analysisSettings$geoOutliers$alpha.parameter
  mcp.percSample = analysisSettings$geoOutliers$mcp_percSample
  
  doEnvOutliers = analysisSettings$envOutliers$doEnvOutliers
  methodEnvOutliers = analysisSettings$envOutliers$methodEnvOutliers
  th.perc.outenv= analysisSettings$envOutliers$th.perc.outenv
  
  methodGeoEnvAccuracy=analysisSettings$geoenvLowAccuracy$methodGeoEnvAccuracy
  doGeoEnvAccuracy=analysisSettings$geoenvLowAccuracy$doGeoEnvAccuracy
  elev.quality.threshold=analysisSettings$geoenvLowAccuracy$elev.quality.threshold
  
  doTimeAccuracy=analysisSettings$timeAccuracy$doTimeAccuracy
  methodTimeAccuracy=analysisSettings$timeAccuracy$methodTimeAccuracy
  timeAccuracy_initial.date=analysisSettings$timeAccuracy$iniDate
  timeAccuracy_end.date=analysisSettings$timeAccuracy$endDate
  
  #load gradingSettings
  # if(is.null(gradingSettings)){ gradingSettings = defaultSettings$gradingSettings}
  # 
  # grading.test.type = gradingSettings$grading.test.type
  # qualifiers = gradingSettings$qualifiers
  # qualifier.label.scoping = gradingSettings$qualifier.label.scoping
  
  #load writeOutSettings
  if(is.null(writeoutSettings)) writeoutSettings = defaultSettings$writeoutSettings
  output.dir = writeoutSettings$output.dir
  #(occTest 2.0) the message was printed even when output.dir was provided (it was outside the if)
  if(is.null(output.dir)) {output.dir = tempdir(); message('Output directory not specified. Set to a temporary directory')}
  writeAllOutput = writeoutSettings$writeAllOutput
  write.simple.output =  writeoutSettings$write.simple.output
  write.full.output = writeoutSettings$write.full.output
  #(occTest 2.0) writeAllOutput overrides write.simple.output and write.full.output, as documented in set_writeout()
  if (isTRUE(writeAllOutput)) {write.simple.output = TRUE; write.full.output = TRUE}
  #(occTest 2.0) missing values in old settings are considered as FALSE
  write.simple.output = isTRUE(write.simple.output)
  write.full.output = isTRUE(write.full.output)
  output.base.filename = writeoutSettings$output.base.filename
  
  #check point projection and raster projection are the same
  #if (analysisSettings$geoSettings$points.crs != terra::crs(r.env)) stop ('points and environmental raster do not have the same projection. If this is not true make sure analysisSettings$geoSettings$points.crs has the correct crs object (defaults to espg:4326')
  
  ### STEP 1a: Data formatting and compatibility for biogeo and initial checks =====

  #add fields necesary for initial table
  sp =  .join.spname(sp.name)
  sp.table$Species = sp
  
  sp.table2 =  .checkfields(dat=sp.table,xf = x.field, yf=y.field,
                                     ef = e.field,tf = t.field,lf = l.field,
                                     cf = c.field,          
                                     idf = taxonobservation.id)
  
  dat =  .addmainfields2(sp.table2,species = 'Species')
  dat$comments = rep('', nrow(dat))
  
  #check data structure
  ck  =  .checkdatastr2(dat,xf = x.field,yf=y.field)
  if(sum(ck$Present)!=10){stop("Error: required table fields could not be created")}
  
  #For development:
  #placeholder to convert other kind of coordinate data to numerical latlong
  #or whatever decided projection we want to work on
  
  #CHECK 4
  #ensure that all the geospatial data inputs are is in the same coordinate system
  potential.geosp.objects = list(countries.shapefile,
                                  r.env,
                                  r.dem,
                                  ras.hii,
                                  points.crs)
  x = sapply(potential.geosp.objects, is.null)
  actual.input.geosp.objects = potential.geosp.objects[-x]
  actual.input.geosp.objects =  .subsetlist.nonNULL(actual.input.geosp.objects)
  
  #CHECK 5
  #get into precision of decimals
  for(i in c(x.field, y.field)){
    dat[,i] = round(dat[,i], digits=coordinate.decimal.precision)
  }
  
  #CHECK 6
  #need tweaking: this will only happen if the data is in geographic coordinates, because the units will be in minutes
  #res is is in minutes...therefore(30 arcsec = 0.5 min)
  #if this is a projected data, we need to redo stuff and also tweak funcitons in biogeo
  #maybe add a warning or something in check geospatial data? idk
  res.in.minutes = terra::res(r.env[[1]])[1] * 60
  tictoc::toc()
  
  ### STEP 1b [OPTIONAL]: Automatically solve native or invasive range  =====
  #(occTest 2.1) the range status (native, alien, unknown) of the records is now resolved in STEP 6 by rangeResolver(),
  #(occTest 2.1) once the records without valid coordinates and the duplicates have been filtered.
  #(occTest 2.1) resolveNativeCtry and resolveAlienCtry are no longer forced to FALSE. The previous code calling
  #(occTest 2.1) nativeStatusCtry (based on the abandoned originr package, never active) was removed
  if (interactiveMode) message('Interactive mode not implemented yet')
  interactiveMode= FALSE
  
  if(verbose){message("**** FILTERING PHASE STARTED  ****")}
  
  ### STEP 2: Quality Filter : Identify records wo spatial info =====
  #set timer
  tictoc::tic('Filter major coordinate Issues')
  message('Filter major coordinate Issues started...')
  Analysis.H = filterMissing(df = dat,xf = x.field,yf = y.field)
  dat.Q.H = Analysis.H$stay
  dat = Analysis.H$continue
  
  #valid coordinates in geographic projections and zero zero issues anc decimal conversion issues
  if(points.crs == sf::st_crs(4326)){
    
  
    coordIssues_invalidCoord_value =! CoordinateCleaner::cc_val(x = dat,lon = x.field,lat = y.field,value='flagged',verbose=FALSE)
    dat$coordIssues_invalidCoord_value = coordIssues_invalidCoord_value
    coordIssues_invalidCoord_test = as.logical(coordIssues_invalidCoord_value)
    dat$coordIssues_invalidCoord_test = coordIssues_invalidCoord_test
    
    dat.Q.H1 = dat[coordIssues_invalidCoord_test,]
    dat = dat[!coordIssues_invalidCoord_test,]
    

    status.out= .status.tracker.and.escaping(dataset.to.continue = dat,
                                                      wfo = write.full.output,
                                                      wso = write.simple.output,
                                                      xf = x.field,
                                                      yf=y.field,
                                                      od = output.dir,
                                                      rsd=return.spatial.data,
                                                      obf = output.base.filename,
                                                      sp=sp,
                                                      as=analysisSettings,ws = writeoutSettings,ts =tableSettings)
    if(any(inherits(status.out,'occTest'))) {return(status.out)}
    
    #zero zero long lat
    coordIssues_zeroCoord_value = ! CoordinateCleaner::cc_zero(x = dat,lon = x.field,lat = y.field,value='flagged',verbose=FALSE)
    dat$coordIssues_zeroCoord_value = coordIssues_zeroCoord_value
    coordIssues_zeroCoord_test = as.logical(coordIssues_zeroCoord_value)
    dat$coordIssues_zeroCoord_test = coordIssues_zeroCoord_test
    dat.Q.H2 = dat[coordIssues_zeroCoord_test,]
    dat = dat[!coordIssues_zeroCoord_test,]
    
    status.out= .status.tracker.and.escaping(dataset.to.continue = dat,
                                                      wfo = write.full.output,
                                                      wso = write.simple.output,
                                                      xf = x.field,
                                                      yf=y.field,
                                                      od = output.dir,
                                                      rsd=return.spatial.data,
                                                      obf = output.base.filename,
                                                      sp=sp,
                                                      as=analysisSettings,ws = writeoutSettings,ts =tableSettings)
    if(any(class(status.out)=='occTest')) {return(status.out)}
    
    #error conversion of decimals 
    dat.tmp = dat 

    if(is.null(ds.field)){ warning('No dataset field provided, considering everything as a unique dataset')
      dat.tmp$MyInventedCommonDataset = 'TemporaryDatasetName' 
      ds.field = 'MyInventedCommonDataset'}
    #old version of function
    #outDecimalTest = try({ .cd_ddmm_occTest(x = dat.tmp,lon = x.field,lat = y.field,ds=ds.field , value='flagged',verbose=FALSE,diff=1.5)},silent=TRUE)
    if (!filterAtlas) outDecimalTest = rep (NA,length.out=nrow (dat.tmp))
    if (filterAtlas){
      outDecimalTest = try({CoordinateCleaner::cd_round(x = dat.tmp,
                                                        lon = x.field,lat = y.field,
                                                        ds=ds.field , 
                                                        value='flagged',verbose=FALSE,graphs = F)},silent=TRUE)
    }
    if (inherits(outDecimalTest,'try-error'))   outDecimalTest = rep (NA,length.out=nrow (dat.tmp))
    coordIssues_coordConv_value = ! outDecimalTest #coord cleaner flags values opposite of us
    dat$coordIssues_coordConv_value = coordIssues_coordConv_value
    coordIssues_coordConv_test = as.logical(coordIssues_coordConv_value)
    dat$coordIssues_coordConv_test = coordIssues_coordConv_test
    
    if (all(is.na(coordIssues_coordConv_test)))      warning ('Coordinate Conversion test errors not performed due to internal error. Continuing without that test')
    
    if (!all(is.na(coordIssues_coordConv_test)))     dat.Q.H3 = dat[coordIssues_coordConv_test,]
    if (!all(is.na(coordIssues_coordConv_test)))     dat = dat[!coordIssues_coordConv_test,]

    if(ds.field == 'MyInventedCommonDataset') ds.field = NULL
    rm(dat.tmp)
    
    status.out= .status.tracker.and.escaping(dataset.to.continue = dat,
                                                      wfo = write.full.output,
                                                      wso = write.simple.output,
                                                      xf = x.field,
                                                      yf=y.field,
                                                      od = output.dir,
                                                      rsd=return.spatial.data,
                                                      obf = output.base.filename,
                                                      sp=sp,
                                                      as=analysisSettings,ws = writeoutSettings,ts =tableSettings)
 
      if(any(class(status.out)=='occTest')) {return(status.out)}
    
     } ############################
  if(points.crs != sf::st_crs(4326)){
    warning ('geovalid coordinate tests not implemented for this projection') 
    dat$coordIssues_invalidCoord_test = NA
    dat$coordIssues_invalidCoord_value = NA
    dat$coordIssues_invalidCoord_comment='Test not performed because not latlong projection'
    dat$coordIssues_zeroCoord_test = NA
    dat$coordIssues_zeroCoord_value = NA
    dat$coordIssues_zeroCoord_comment = 'Test not performed because not latlong projection'
    dat$coordIssues_coordConv_test = NA
    dat$coordIssues_coordConv_value = NA
    dat$coordIssues_coordConv_comment = 'Test not performed because not latlong projection'
    } 
  
  #indicate issues of georeference and put them aside
  obj.issues = c('dat.Q.H','dat.Q.H1','dat.Q.H2','dat.Q.H3')
  obj.exist = sapply(obj.issues ,FUN = function(x)exists(x))
  obj.issues = obj.issues[obj.exist]
  if(any(obj.issues %in% c('dat.Q.H1','dat.Q.H2','dat.Q.H3'))){
    if(length(obj.issues)>0){
      dat.excl.H = lapply(obj.issues, function(x){
        
        if(nrow(get(x))> 0 ){
          a = get(x)
          #a$quality.grade = 'H'
          a$Exclude = 1 
          if(x == 'dat.Q.H')
            a$Reason = "No coordinates"
          if(x == 'dat.Q.H1')
            a$Reason = "No valid coords"
          if(x == 'dat.Q.H2')
            a$Reason = "LonLat 0 0"
          if(x == 'dat.Q.H3')
            a$Reason = "Coord decimal conversion error"
          return(a)
          
        } else { return(NULL)}
        
      })
      dat.excl.H = dplyr::bind_rows(dat.excl.H)
    }
    if(exists('dat.excl.H')){
      if(!is.null(get('dat.excl.H'))){
        if(nrow(dat.excl.H)>0){
          dat.Q.H = dat.excl.H
          rm(dat.excl.H)} else {rm(dat.excl.H)}
    }
    if(exists('dat.Q.H1')){rm(dat.Q.H1)} 
    if(exists('dat.Q.H2')){rm(dat.Q.H2)} 
    if(exists('dat.Q.H3')){rm(dat.Q.H3)} 
    
    }
    }
  
  #check outputs and escape ifneedbe //
  status.out= .status.tracker.and.escaping(dataset.to.continue = dat,
                                                    wfo = write.full.output,
                                                    wso = write.simple.output,
                                                    xf = x.field,
                                                    yf=y.field,
                                                    od = output.dir,
                                                    rsd=return.spatial.data,
                                                    obf = output.base.filename,
                                                    sp=sp,
                                                    as=analysisSettings,ws = writeoutSettings,ts =tableSettings)
  
  if(any(class(status.out)=='occTest')) {return(status.out)}
  tictoc::toc()
  ### STEP 4: Filter Quality G : Identify duplicate records(in geographic space)to prevent pseudoreplicaton ===== 
  #set timer
  tictoc::tic('Filter duplicates')
  message('Filter duplicates started')
  if(verbose){message("**** RESOLVING: duplicates ****")}
  
  #indicate duplicates with exact coordinates
  Analysis.G <- duplicatesexcludeAnalysis(df = dat,
                                         xf = x.field,
                                         yf = y.field,
                                         resolution.in.minutes=res.in.minutes,
                                         raster.grid = r.env[[1]])
  
  
  #here we merge together the two kind of duplicates, but maybe we would like to keep the relative duplicates for other purposes
  dat.Q.G = dplyr::bind_rows(Analysis.G$Dups.Grid, Analysis.G$Dups.Exact)
  dat = Analysis.G$continue
  
  #check outputs and escape ifneedbe //
  status.out= .status.tracker.and.escaping(
    dataset.to.continue = dat,
    wfo = write.full.output,
    wso = write.simple.output,
    xf = x.field,
    yf=y.field,
    od = output.dir,
    rsd=return.spatial.data,
    obf = output.base.filename,
    sp=sp,
    as=analysisSettings,ws = writeoutSettings,ts =tableSettings)
  
  
  if(any(class(status.out)=='occTest')) {return(status.out)}
  
  tictoc::toc()
  ### STEP 5: SEA/TERRESTRIAL POTENTIAL REASSIGNMENT AND RECHECK DUPLICATES  =====
  #-- and potential for new duplicates
  #set timer
  tictoc::tic('Resolving coastal reassignment')
  message('Resolving coastal reassignment started...')
  if(verbose){message("**** RESOLVING : sea/terrestrial reassignment ****")}
  #analysis of nearest cell next to the sea
  if (doCoastalReassignment) dat =  .nearestcell3(dat=dat,rst = r.env, xf=x.field, yf=y.field)
  #check results and recheck dups ifneedbe
  if(inherits(dat,'list')){
    #(occTest 2.0) bug fix: before, dat was overwritten (dat = dat[[1]]) before reading dat[['moved']],
    #(occTest 2.0) so moved.points was always NULL. Now we read the moved points first.
    moved.points = dat[['moved']]
    dat = dat[['dat']]
    #(occTest 2.0) only write the reassigned points to disk if the user asked to write outputs
    if(!is.null(output.dir) & (isTRUE(writeAllOutput) | isTRUE(write.full.output))){
      sp.name2=  .join.spname(sp.name)
      odir = paste0(output.dir,'/',sp.name2)
      dir.create(odir,showWarnings = FALSE,recursive = TRUE)
      utils::write.csv( moved.points,
                 paste0(odir,'/',sp.name2,'_coastal_Reassignment.csv'))
    }
    
    
    
    ### RECHECK POTENTIAL DUPLICATES AGAIN AFTER REASSIGNATION
    Analysis.G.second.time=duplicatesexcludeAnalysis(df = dat,
                                                     xf = x.field,
                                                     yf = y.field,
                                                     resolution.in.minutes =
                                                       res.in.minutes)
    dat.Q.G.second.time = rbind(Analysis.G.second.time$Dups.Grid,
                                  Analysis.G.second.time$Dups.Exact)
    if (nrow(dat.Q.G.second.time)!=  0){
      #dat.Q.G.second.time$quality.grade = 'G'
      dat.Q.G = rbind(dat.Q.G,dat.Q.G.second.time)
      dat = Analysis.G.second.time$continue
    }
    rm(dat.Q.G.second.time)
  }
  if(nrow(dat.Q.G)== 0 ){rm(dat.Q.G)}
  
  ### filter those that are still in the sea/land (depending on habitatType)
  Analysis.LandSea = occTest::landSeaFilter(df = dat, 
                                            xf= x.field, y= y.field, 
                                            habType = habitat,
                                            habPol = landSurfacePol,
                                            verbose=verbose) 
  
  
  if (exists ('dat.Q.G') & nrow (Analysis.LandSea$stay) != 0)   dat.Q.G = dplyr::bind_rows (dat.Q.G, Analysis.LandSea$stay)
  if (!exists ('dat.Q.G') & nrow (Analysis.LandSea$stay) != 0)   dat.Q.G =  Analysis.LandSea$stay
  
  dat = Analysis.LandSea$continue
  
  #check outputs and escape if need be //
  status.out =  .status.tracker.and.escaping(
    dataset.to.continue = dat,
    wfo = write.full.output,
    wso = write.simple.output,
    xf = x.field,
    yf=y.field,
    od = output.dir,
    rsd=return.spatial.data,
    obf = output.base.filename,
    sp=sp,
    as=analysisSettings,ws = writeoutSettings,ts =tableSettings)
  
  
  if(any(class(status.out)=='occTest')) {return(status.out)}
  tictoc::toc()
  
  ### STEP 6: Filter Quality : Country selection ======
  #set timer
  tictoc::tic('Resolving countryStatusRange Analysis')
  if(verbose) message('Resolving countryStatusRange Analysis started...')
  if(verbose & excludeUnknownRanges) message('INFO: parameters set so records in unknown ranges are filtered here. Make sure this is what you want')
  if(verbose & excludeNotmatchCountry) message('INFO: parameters set so records that do not match recorded country vs. coordinate countries are filtered here Make sure this is what you want')
  Analysis.F<-countryStatusRangeAnalysis(df=dat,
                                        xf = x.field,
                                        yf = y.field,
                                        .ntv.ctry = ntv.ctry,
                                        .inv.ctry = inv.ctry,
                                        .c.field = c.field,
                                        .countries.shapefile =
                                          countries.shapefile,
                                        cfsf = countryfield.shapefile,
                                        .points.crs =
                                          points.crs,
                                        #(occTest 2.1) records in unknown ranges are excluded below, once the range
                                        #(occTest 2.1) status is resolved by rangeResolver (if it is not performed, they are excluded here as before)
                                        excludeUnknownRanges = (excludeUnknownRanges & !doRangeResolver),
                                        excludeNotmatchCountry =
                                          excludeNotmatchCountry,
                                        doRangeAnalysis = doRangeAnalysis,
                                        verbose = TRUE)
  if (nrow(Analysis.F$stay)!= 0 ) dat.Q.FALSE = Analysis.F$stay 
  dat = Analysis.F$continue
  
  #(occTest 2.1) resolve the range status of the records: native, alien or unknown (columns rangeResolver_*)
  if (nrow (dat) > 0) {
    if(verbose) message('Resolving range status (native, alien, unknown) started...')
    rangeStatus = rangeResolver (df = dat,
                                 xf = x.field,
                                 yf = y.field,
                                 sp.name = sp.name,
                                 .ntv.ctry = ntv.ctry,
                                 .inv.ctry = inv.ctry,
                                 .countries.shapefile = countries.shapefile,
                                 cfsf = countryfield.shapefile,
                                 .points.crs = points.crs,
                                 method = methodRangeResolver,
                                 refRegions = refRegions,
                                 resolveNative = resolveNativeCtry,
                                 resolveAlien = resolveAlienCtry,
                                 th.native = th.native,
                                 th.alien = th.alien,
                                 th.signal.native = th.signal.native,
                                 th.signal.alien = th.signal.alien,
                                 th.border.km = th.border.km,
                                 do = doRangeResolver,
                                 verbose = verbose)
    dat = cbind (dat, rangeStatus)
    #(occTest 2.1) exclusion from subsequent analysis of the records in unknown, native or alien ranges (user settings)
    excludeByRange = rep (FALSE, nrow (dat))
    if (doRangeResolver) {
      #records in unknown ranges are only excluded if the range status could be resolved for some record
      anyRangeResolved = any (!is.na (dat$rangeResolver_statusSource))
      if (excludeUnknownRanges & !anyRangeResolved) warning ('excludeUnknownRanges not applied: the range status could not be resolved for any record. Provide ntv.ctry, inv.ctry or reference regions')
      if (excludeUnknownRanges & anyRangeResolved) {
        idRange = which (dat$rangeResolver_status == 'unknown')
        dat$Reason [idRange] = "XY in not in invasive or native ranges"
        excludeByRange [idRange] = TRUE
      }
      if (excludeNativeRanges) {
        idRange = which (dat$rangeResolver_status == 'native')
        dat$Reason [idRange] = "XY in native range (excluded by user settings)"
        excludeByRange [idRange] = TRUE
      }
      if (excludeAlienRanges) {
        idRange = which (dat$rangeResolver_status == 'alien')
        dat$Reason [idRange] = "XY in alien range (excluded by user settings)"
        excludeByRange [idRange] = TRUE
      }
    }
    if (any (excludeByRange)) {
      dat$Exclude [excludeByRange] = 1
      dat.Q.R = dat [excludeByRange,]
      dat = dat [!excludeByRange,]
    }
  }
  
  #check outputs and escape ifneedbe //
  status.out= .status.tracker.and.escaping(
    dataset.to.continue = dat,
    wfo = write.full.output,
    wso = write.simple.output,
    xf = x.field,
    yf=y.field,
    od = output.dir,
    rsd=return.spatial.data,
    obf = output.base.filename,
    sp=sp,
    as=analysisSettings,ws = writeoutSettings,ts =tableSettings)
  
  
  if(any(class(status.out)=='occTest')) {return(status.out)}
  tictoc::toc()
  ### STEP 7: Environmental and Geographical outliers  - analysis chunk =====
  #set timer
  tictoc::tic('Analysis phase:')
  if(verbose){message("**** ANALYSIS PHASE STARTED  ****")}
  #ANALYSIS ELEMENTS
  #(occTest 2.1) the analysis elements are now inside a local function (runTests), so that they can be run on all the
  #(occTest 2.1) records together (as before) or separately for the records in native, alien and unknown ranges.
  #(occTest 2.1) The code of the elements is unchanged (and its indentation is kept)
  runTests = function (dat) {
  ### ELEMENT : CENTROID ISSUE DETECTION
  tictoc::tic('Centroid detection')
  if(verbose) message('Centroid detection started ...')
  Analysis.1 <- centroidDetection(
                                 df = dat,
                                 xf = x.field,
                                 yf = y.field,
                                 cf = c.field,
                                 method = methodCentroidDetection,
                                 do= doCentroidDetection,
                                 #(occTest 2.0) pass user-provided centroids (NULL = download)
                                 centroid.data = centroidData)
  tictoc::toc()
  ### ELEMENT : HYPER-HUMAN ENVIRONMENT
  tictoc::tic('human influence detection analysis')
  if(verbose) message('Land Use human influence detection analysis started ...')
  Analysis.2 <- humanDetection (df = dat,
                               xf = x.field,
                               yf = y.field,
                               .points.crs =points.crs,
                               ras.hii = ras.hii,
                               .th.human.influence =th.human.influence,
                               do = doHumanDetection,output.dir=output.dir,
                               #(occTest 2.0) bug fix: methodHumanDetection was never passed, so 'all' was always used
                               method = methodHumanDetection,
                               #(occTest 2.0) pass user-provided urban areas (NULL = download)
                               urbanAreas = urbanAreas)
  tictoc::toc()
  
  ### ELEMENT : BOTANICAL GARDEN PLACEMENT -- FROM LOCALITY NAME
  tictoc::tic('Institution locality')
  if(verbose) message ('Institution locality started ...')
  Analysis.3 <- institutionLocality(df=dat,xf = x.field,yf=y.field,
                                   lf=l.field,
                                   do = doInstitutionLocality,
                                   method = methodInstitutionLocality)
  tictoc::toc()
  ### ELEMENT : land use
  tictoc::tic('Records in land use')
  if(verbose) message ('Records in land use started...')
  Analysis.4 = landUseSelect(df=dat,xf = x.field,yf=y.field,
                             .points.crs =points.crs,
                             .landUseCodes = landUseCodes,
                             ras.landUse = ras.landUse,
                             method = methodLandUseSelect,
                             do = doLandUseSelect)
  
  tictoc::toc()
  
  ### ELEMENT : GEOGRAPHICAL OUTLIER
  tictoc::tic('geographic outliers detection')
  if(verbose) message('geographic outliers detection started')
  Analysis.5 <- geoOutliers(df=dat,
                           xf=x.field,
                           yf=y.field,
                           .alpha.parameter = alpha.parameter,
                           .mcp_percSample = mcp.percSample,
                           do=doGeoOutliers,
                           method = methodGeoOutliers,
                           .points.crs = points.crs)
  tictoc::toc()

  ### ELEMENT 7: ENVIRONMENTAL OUTLIER
  tictoc::tic('Environmental outliers')
  if(verbose) message('Environmental outliers analysis started...')
  Analysis.6 <- envOutliers(.r.env=r.env,
                             df= dat, xf=x.field,
                             yf =y.field,
                             .th.perc.outenv = th.perc.outenv,
                             .sp.name = sp.name,
                             .points.crs = points.crs,
                             method = methodEnvOutliers,
                             do = doEnvOutliers)
  tictoc::toc()
  ### ELEMENT 8: Coordinate accuracy
  tictoc::tic('geoEnvironmental accuracy')
  if(verbose) message('geoEnvironmental accuracy analysis started...')
  Analysis.7 <- geoEnvAccuracy(df=dat,
                              xf = x.field,
                              yf = y.field,
                              af = a.field,
                              dsf= ds.field,
                              #tf= t.field,
                              r.env = r.env,
                              ef= e.field,
                              raster.elevation = r.dem,
                              do = doGeoEnvAccuracy,
                              method = methodGeoEnvAccuracy,
                              doParallel=doParallel,
                              mc.cores=mc.cores)
  tictoc::toc()
  tictoc::tic('time accuracy')
  if(verbose) message('time accuracy analysis started...')
  Analysis.8 <-  timeAccuracy (df=dat,
                              tf= t.field,
                              method = methodTimeAccuracy,
                              iniTime = timeAccuracy_initial.date,
                              endTime = timeAccuracy_end.date,
                             do = doTimeAccuracy)
  tictoc::toc()
  
  ### SUMMARY ANALYSIS RESULTS
  #this is important for development, need to specify the number of ELEMENTS of analysis
  #to sumarize the results later on we will need that number
  N_analysis = 8
  list.analysis = list()

    for(i in 1:N_analysis){
    if(exists(paste0('Analysis.',i))){
      list.analysis[[i]] = get(paste0('Analysis.',i))
    } else {list.analysis[[i]] =  NULL}
  }
  
  df.qualityAssessment = dplyr::bind_cols(list.analysis)
  row.names(df.qualityAssessment)= NULL
  return (df.qualityAssessment)
  } #(occTest 2.1) end of runTests
  
  #(occTest 2.1) tests on all the records together (default, as before)...
  splitByRange = testByRangeStatus & doRangeResolver
  if (!splitByRange) df.qualityAssessment = runTests (dat)
  #(occTest 2.1) ...or separately for the records in each range status, e.g. outliers are identified within the
  #(occTest 2.1) native range and within the alien range. Results are then put back together in the original order
  if (splitByRange) {
    #(occTest 2.1) the records in unknown ranges can be tested with the native or the alien records (unknownTestGroup).
    #(occTest 2.1) Their status does not change: the group used is given in an additional column
    analysisGroup = .rangeResolver_analysisGroup (dat, unknownTestGroup)
    if (unknownTestGroup != 'separate') dat$rangeResolver_analysisGroup = analysisGroup
    statusGroups = split (1:nrow (dat), analysisGroup)
    listByStatus = lapply (names (statusGroups), function (g) {
      message (paste0 ('Analysis of records in the ', g, ' group (N=', length (statusGroups[[g]]), ') ...'))
      runTests (dat [statusGroups[[g]],,drop=FALSE])
    })
    df.qualityAssessment = dplyr::bind_rows (listByStatus)
    df.qualityAssessment = df.qualityAssessment [order (unlist (statusGroups)),,drop=FALSE]
    #the order of the columns of some tests differs when they are not performed (e.g. few records): we use the
    #order of the columns of the group with more records
    colsOrder = names (listByStatus [[which.max (lengths (statusGroups))]])
    df.qualityAssessment = df.qualityAssessment [,c(colsOrder, setdiff (names (df.qualityAssessment), colsOrder)),drop=FALSE]
    row.names(df.qualityAssessment)= NULL
  }
  
  #timer for the analytic processes
  tictoc::toc()
    # #collect RAM info
  # peakRAM_obj = grep (pattern = 'pr_',ls(),value = T)
  # list_peakRAM = list()
  # for(i in 1:length(peakRAM_obj)) {
  #   list_peakRAM[[i]] = get(peakRAM_obj[i])
  # }
  # 
  ### STEP 9: BUILD FULL dataframe ====
  #load previous filtered objects
  previousFiltered = grep(pattern = 'dat.Q.',ls(),value = TRUE)
  full.qaqc = cbind(dat, df.qualityAssessment)
  for(o in previousFiltered){
    rowsToAdd = get(o)
    if(nrow(rowsToAdd)> 0){full.qaqc = dplyr::bind_rows(full.qaqc, get(o))}
    
  }
  
  ### STEP 10: WRITE THE OUTPUTS =====
  tictoc::tic('Preparing and Writing outputs')
  if(verbose) message('Preparing and Writing outputs started ...')
  #reorder data as original
  full.qaqc = full.qaqc[order(full.qaqc$roworder),]
  full.qaqc = full.qaqc[,! names(full.qaqc)== 'roworder']
  
  #write outputs
  if(write.full.output){
    sp2 =  .join.spname(sp)
    newdir = paste0(output.dir,'/',sp2)
    dir.create(newdir,recursive = TRUE,showWarnings = FALSE)
    written = try(utils::write.csv(full.qaqc,  
                            paste0(newdir,'/',output.base.filename,
                                   '_',sp,'_long.csv'),
                            row.names = FALSE),silent = TRUE)
    if(inherits(written,'try-error')) save(list = 'full.qaqc',file = paste0(newdir,'/',output.base.filename,'_',sp,'_long.RData'))
    if(inherits(written,'try-error')) try(file.remove(paste0(newdir,'/',output.base.filename,'_',sp,'_long.csv')), silent=TRUE )
  }
  tictoc::toc()
  
  output.function = full.qaqc

  attr(output.function,"class")<-c("occTest",class(output.function))
 
  if(!return.spatial.data){
    analysisSettings$countryStatusRange$countries.shapefile<-NULL
    analysisSettings$humanDetection$ras.hii<-NULL
    #(occTest 2.0) also drop the new optional spatial inputs to save memory
    analysisSettings$humanDetection$urbanAreas<-NULL
    analysisSettings$centroidDetection$centroidData<-NULL
    #(occTest 2.1) drop the reference regions provided by the user (spatial objects). The name of a database is kept
    if (!is.character (analysisSettings$rangeResolver$refRegions)) analysisSettings$rangeResolver$refRegions<-NULL
    #(occTest 2.1) removed the lines for humanAnalysis and rangeAnalysis: old names of humanDetection and countryStatusRange (see above)
    analysisSettings$landSurfacePol<-NULL
  }
  
  
  attr(output.function,"Settings")<-list(tableSettings=tableSettings,analysisSettings=analysisSettings,writeoutSettings=writeoutSettings)

  
  return(output.function)
}

