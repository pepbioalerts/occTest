# defaultSettings ====
#' @title Load default settings for occTest
#' @description Loads a list of lists with the different default parameters for analysis, outputs and grading needed in occTest
#' @details it can be use internally or it can be used by a user to subsequently modify parameters. No input parameters are required
#' @returns a \emph{list} with the parameter settings to run \link[occTest]{occTest}
#' @keywords user
#' @author Josep M Serra-Diaz (pep.serra.diaz@@csic.es)
#' @examples 
#' #load default settings
#' settings <- defaultSettings()
#' @export
defaultSettings <- function (){
  #(occTest 2.0) settings no longer download the human influence raster when loaded.
  #(occTest 2.0) ras.hii is NULL by default and humanDetection() downloads it only if needed (see .get_default_hii)
  
  
  
    defaultSettings = list (
    #writing outputs settings
    writeoutSettings = list (#writing outputs
      output.dir=NULL,
      writeAllOutput=FALSE, #overwrites write.simple.output, write.full.output
      write.simple.output=FALSE,
      write.full.output=FALSE,
      output.base.filename="occTest")
    ,
    #tableSettings
    tableSettings = list (taxonobservation.id = 'taxonobservationID',
                          x.field = 'decimalLongitude',
                          y.field = 'decimalLatitude',
                          t.field = 'eventDate', #time field (date)  
                          l.field = 'verbatimLocality', #locality field 
                          c.field = 'countryCode', #country field field (date)   
                          e.field = 'recordedElevation', #elevation recoreded  in meters
                          a.field = 'coordinateUncertaintyInMeters', #coordinate uncertainty in meters
                          ds.field = 'datasetName' #dataset field identifier
    )
    ,                     
    #analysis settings
    analysisSettings =list (
      filterAtlas =FALSE, #set to FALSE because this func is very sensitive and throws away a lot of stuff
      doCoastalReassignment = TRUE,
      landSurfacePol = NULL,
      geoSettings = list (
        coordinate.decimal.precision = 4,
        points.crs=sf::st_crs(4326)
      )
      ,
      countryStatusRange = list (
        countries.shapefile=sf::st_as_sf (rnaturalearth::ne_countries(scale = 50)),
        #(occTest 2.1) iso_a3_eh instead of iso_a3: in Natural Earth iso_a3 is '-99' for France and Norway (still the case in v5.1.2)
        countryfield.shapefile = 'iso_a3_eh',
        doRangeAnalysis=TRUE,
        excludeUnknownRanges= FALSE,
        excludeNotmatchCountry= FALSE,
        doCountryRecordAnalysis=TRUE
      )
      ,
      #(occTest 2.1) resolution of the range status (native, alien, unknown) of the records, see rangeResolver()
      rangeResolver = list (
        doRangeResolver=TRUE,
        methodRangeResolver='all',
        #reference regions for the bRacatus method: 'wcvp','gift','glonaf' or a list of regions (Presence, Native, Alien)
        refRegions='wcvp',
        th.native=0.75,
        th.alien=0.25,
        #(occTest 2.1) minimum signal of the native (alien) reference regions for a record outside them to be considered native (alien) by bRacatus
        #(occTest 2.1) (0.05 is about the signal at 1400 km from a region of the size of Spain, see ?rangeResolver)
        th.signal.native=0.05,
        th.signal.alien=0.05,
        #(occTest 2.1) distance (km) to the border of the range to describe a record as near it in the comments (in-near, out-near)
        th.border.km=50,
        excludeNativeRanges=FALSE,
        excludeAlienRanges=FALSE,
        testByRangeStatus=FALSE,
        #(occTest 2.1) with testByRangeStatus, records in unknown ranges are tested in their own group ('separate'), with the native or alien
        #(occTest 2.1) records according to their highest bRacatus signal ('closest'), or always with the 'native' or the 'alien' records
        unknownTestGroup='separate',
        #(occTest 2.1) print at the start of occTest() how the ranges are resolved, excluded and tested with these settings
        verboseRange=TRUE
      )
      ,
      centroidDetection = list (doCentroidDetection=TRUE,
                               methodCentroidDetection='all',
                                #(occTest 2.0) NULL = default BIEN centroids downloaded in centroidDetection() when needed
                                centroidData=NULL
      )
      ,
      humanDetection= list (doHumanDetection=TRUE,
                           methodHumanDetection='all',
                           th.human.influence = 45,
                           #(occTest 2.0) NULL = default raster downloaded in humanDetection() when needed
                           ras.hii=NULL,
                           #(occTest 2.0) NULL = urban areas downloaded from rnaturalearth when needed
                           urbanAreas=NULL

      )
      ,
      landUse   = list (doLandUse=TRUE,
                             methodLandUse='in',
                             landUseCodes = NULL,
                             ras.landUse=NULL #we need a default here to be downloaded
      )
      ,
      institutionLocality = list (doInstitutionLocality=TRUE,
                                  methodInstitutionLocality='all'
      )
      ,
      
      geoOutliers = list (
        doGeoOutliers=TRUE,
        methodGeoOutliers='all',
        alpha.parameter = 2,
        mcp_percSample =95
      )
      ,
      
      envOutliers = list (
        doEnvOutliers=TRUE,
        methodEnvOutliers='all',
        th.perc.outenv =  0.2
      ),
      geoenvLowAccuracy = list (doGeoEnvAccuracy=TRUE,
                                methodGeoEnvAccuracy='all',
                                elev.quality.threshold = 100
      ),
      timeAccuracy= list (doTimeAccuracy = TRUE,
                          methodTimeAccuracy = 'all',
                          iniDate = NA,
                          endDate = NA
                          )

    )#end analysis settings
    
  )#end all default settings
  
  
  return (defaultSettings)
  
  
  
}

# fullSettings ====
#' @title Load full settings for occTest 
#' @description Loads a list of lists with the different default parameters for analysi. 
#' It avoids using  some functions of the pkg under development.
#' @details it can be use internally or it can be used by a user to subsequently modify parameters
#' @returns a \emph{list} with the parameter settings to run \link[occTest]{occTest}
#' @keywords user
#' @author Josep M Serra-Diaz (pep.serra.diaz@@csic.es)
#' @examples
#' #load default settings
#' settings <- fullSettings()
#' @export

fullSettings <- function (){
  
  #(occTest 2.0) settings no longer download the human influence raster when loaded.
  #(occTest 2.0) ras.hii is NULL by default and humanDetection() downloads it only if needed (see .get_default_hii)
  
  
  
  defaultSettings = list (
    #writing outputs settings
    writeoutSettings = list (#writing outputs
      output.dir=NULL,
      writeAllOutput=FALSE, #overwrites write.simple.output, write.full.output
      write.simple.output=FALSE,
      write.full.output=FALSE,
      output.base.filename="occTest")
    ,
    #tableSettings
    tableSettings = list (taxonobservation.id = 'taxonobservationID',
                          x.field = 'decimalLongitude',
                          y.field = 'decimalLatitude',
                          t.field = 'eventDate', #time field (date)  
                          l.field = 'verbatimLocality', #locality field 
                          c.field = 'countryCode', #country field field (date)   
                          e.field = 'recordedElevation', #elevation recoreded  in meters
                          a.field = 'coordinateUncertaintyInMeters', #coordinate uncertainty in meters
                          ds.field = 'datasetName' #dataset field identifier
    )
    ,                     
    #analysis settings
    analysisSettings =list (
      filterAtlas =TRUE,
      doCoastalReassignment = TRUE,
      landSurfacePol = NULL,
      geoSettings = list (
        coordinate.decimal.precision = 4,
        points.crs=sf::st_crs(4326)
      )
      ,
      countryStatusRange = list (
        countries.shapefile=rnaturalearth::ne_countries(scale = 50,returnclass = c("sf")),
        #(occTest 2.1) iso_a3_eh instead of iso_a3: in Natural Earth iso_a3 is '-99' for France and Norway (still the case in v5.1.2)
        countryfield.shapefile = 'iso_a3_eh',
        doRangeAnalysis=TRUE,
        excludeUnknownRanges= FALSE,
        excludeNotmatchCountry= FALSE,
        doCountryRecordAnalysis=TRUE
      )
      ,
      #(occTest 2.1) resolution of the range status (native, alien, unknown) of the records, see rangeResolver()
      rangeResolver = list (
        doRangeResolver=TRUE,
        methodRangeResolver='all',
        #reference regions for the bRacatus method: 'wcvp','gift','glonaf' or a list of regions (Presence, Native, Alien)
        refRegions='wcvp',
        th.native=0.75,
        th.alien=0.25,
        #(occTest 2.1) minimum signal of the native (alien) reference regions for a record outside them to be considered native (alien) by bRacatus
        #(occTest 2.1) (0.05 is about the signal at 1400 km from a region of the size of Spain, see ?rangeResolver)
        th.signal.native=0.05,
        th.signal.alien=0.05,
        #(occTest 2.1) distance (km) to the border of the range to describe a record as near it in the comments (in-near, out-near)
        th.border.km=50,
        excludeNativeRanges=FALSE,
        excludeAlienRanges=FALSE,
        testByRangeStatus=FALSE,
        #(occTest 2.1) with testByRangeStatus, records in unknown ranges are tested in their own group ('separate'), with the native or alien
        #(occTest 2.1) records according to their highest bRacatus signal ('closest'), or always with the 'native' or the 'alien' records
        unknownTestGroup='separate',
        #(occTest 2.1) print at the start of occTest() how the ranges are resolved, excluded and tested with these settings
        verboseRange=TRUE
      )
      ,
      centroidDetection = list (doCentroidDetection=TRUE,
                                methodCentroidDetection='all',
                                #(occTest 2.0) NULL = default BIEN centroids downloaded in centroidDetection() when needed
                                centroidData=NULL
      )
      ,
      humanDetection= list (doHumanDetection=TRUE,
                            methodHumanDetection='all',
                            th.human.influence = 45,
                            #(occTest 2.0) NULL = default raster downloaded in humanDetection() when needed
                            ras.hii=NULL,
                            #(occTest 2.0) NULL = urban areas downloaded from rnaturalearth when needed
                            urbanAreas=NULL
                            
      )
      ,
      landUse   = list (doLandUse=TRUE,
                            methodLandUse='in',
                            landUseCodes = NULL,
                            ras.landUse=NULL #we need a default here to be downloaded
      )
      ,
      institutionLocality = list (doInstitutionLocality=TRUE,
                                  methodInstitutionLocality='all'
      )
      ,
      
      geoOutliers = list (
        doGeoOutliers=TRUE,
        methodGeoOutliers='all',
        alpha.parameter = 2,
        mcp_percSample =95
      )
      ,
      
      envOutliers = list (
        doEnvOutliers=TRUE,
        methodEnvOutliers='all',
        th.perc.outenv =  0.2
      ),
      geoenvLowAccuracy = list (doGeoEnvAccuracy=TRUE,
                                methodGeoEnvAccuracy='all',
                                elev.quality.threshold = 100
      ),
      timeAccuracy= list (doTimeAccuracy = TRUE,
                          methodTimeAccuracy = 'all',
                          iniDate = NA,
                          endDate = NA
      )
      
    )#end analysis settings
    
  )#end all default settings
  
  
  return (defaultSettings)
  
  
  
}

# minimalSettings ====
#' @title Load minimal settings for occTest 
#' @description Loads a list of lists with the different default parameters for analysi. 
#' It avoids using  some functions of the pkg under development.
#' @details it can be use internally or it can be used by a user to subsequently modify parameters
#' @returns a \emph{list} with the parameter settings to run \link[occTest]{occTest}
#' @keywords user
#' @author Josep M Serra-Diaz (pep.serra.diaz@@csic.es)
#' @examples 
#' #load default settings
#' settings <- minimalSettings()
#' @export

minimalSettings <- function (){
  
  #(occTest 2.0) settings no longer download the human influence raster when loaded.
  #(occTest 2.0) ras.hii is NULL by default and humanDetection() downloads it only if needed (see .get_default_hii)

  
  defaultSettings = list (
    
    
    writeoutSettings = list (#writing outputs
      output.dir=NULL,
      writeAllOutput=FALSE, #overwrites write.simple.output, write.full.output
      write.simple.output=FALSE,
      write.full.output=FALSE,
      output.base.filename="occTest")
    ,
    #tableSettings
    tableSettings = list (taxonobservation.id = 'taxonobservationID',
                          x.field = 'decimalLongitude',
                          y.field = 'decimalLatitude',
                          t.field = 'eventDate', #time field (date)  
                          l.field = 'verbatimLocality', #locality field 
                          c.field = 'countryCode', #country field field (date)   
                          e.field = 'recordedElevation', #elevation recoreded  in meters
                          a.field = 'coordinateUncertaintyInMeters', #coordinate uncertainty in meters
                          ds.field = 'datasetName' #dataset field identifier
    )
    ,                     
    #analysis settings
    analysisSettings =list (
      filterAtlas =TRUE,
      doCoastalReassignment = TRUE,
      landSurfacePol = NULL,
      geoSettings = list (
        coordinate.decimal.precision = 4,
        points.crs=sf::st_crs(4326)
      )
      ,
      countryStatusRange = list (
        countries.shapefile=rnaturalearth::ne_countries(scale = 50,returnclass = c("sf")),
        #(occTest 2.1) iso_a3_eh instead of iso_a3: in Natural Earth iso_a3 is '-99' for France and Norway (still the case in v5.1.2)
        countryfield.shapefile = 'iso_a3_eh',
        doRangeAnalysis=TRUE,
        excludeUnknownRanges= FALSE,
        excludeNotmatchCountry= FALSE,
        doCountryRecordAnalysis=TRUE
      )
      ,
      #(occTest 2.1) resolution of the range status (native, alien, unknown) of the records, see rangeResolver()
      rangeResolver = list (
        doRangeResolver=TRUE,
        methodRangeResolver='all',
        #reference regions for the bRacatus method: 'wcvp','gift','glonaf' or a list of regions (Presence, Native, Alien)
        refRegions='wcvp',
        th.native=0.75,
        th.alien=0.25,
        #(occTest 2.1) minimum signal of the native (alien) reference regions for a record outside them to be considered native (alien) by bRacatus
        #(occTest 2.1) (0.05 is about the signal at 1400 km from a region of the size of Spain, see ?rangeResolver)
        th.signal.native=0.05,
        th.signal.alien=0.05,
        #(occTest 2.1) distance (km) to the border of the range to describe a record as near it in the comments (in-near, out-near)
        th.border.km=50,
        excludeNativeRanges=FALSE,
        excludeAlienRanges=FALSE,
        testByRangeStatus=FALSE,
        #(occTest 2.1) with testByRangeStatus, records in unknown ranges are tested in their own group ('separate'), with the native or alien
        #(occTest 2.1) records according to their highest bRacatus signal ('closest'), or always with the 'native' or the 'alien' records
        unknownTestGroup='separate',
        #(occTest 2.1) print at the start of occTest() how the ranges are resolved, excluded and tested with these settings
        verboseRange=TRUE
      )
      ,
      centroidDetection = list (doCentroidDetection=TRUE,
                                methodCentroidDetection='CoordinateCleaner',
                                #(occTest 2.0) NULL = default BIEN centroids downloaded in centroidDetection() when needed
                                centroidData=NULL
      )
      ,
      humanDetection= list (doHumanDetection=TRUE,
                            methodHumanDetection='all',
                            th.human.influence = 45,
                            #(occTest 2.0) NULL = default raster downloaded in humanDetection() when needed
                            ras.hii=NULL,
                            #(occTest 2.0) NULL = urban areas downloaded from rnaturalearth when needed
                            urbanAreas=NULL
      )
      ,
      landUse   = list (doLandUse=TRUE,
                            methodLandUse='in',
                            landUseCodes = NULL,
                            ras.landUse=NULL #we need a default here to be downloaded
      )
      ,
      institutionLocality = list (doInstitutionLocality=TRUE,
                                  methodInstitutionLocality='all'
      )
      ,
      
      geoOutliers = list (
        doGeoOutliers=TRUE,
        methodGeoOutliers=c('alphaHull','distance','median','grubbs','dixon','rosner','mcp'),
        alpha.parameter = 2,
        mcp_percSample =95
      )
      ,
      
      envOutliers = list (
        doEnvOutliers=TRUE,
        methodEnvOutliers='all',
        th.perc.outenv =  0.2
      )
      ,
      geoenvLowAccuracy = list (methodGeoEnvAccuracy='all',
                                doGeoEnvAccuracy=FALSE,
                                elev.quality.threshold = 100
      ),
      timeAccuracy= list (doTimeAccuracy = TRUE,
                          methodTimeAccuracy = 'all',
                          iniDate = NA,
                          endDate = NA
      )
    )#end analysis settings
    
  )#end all default settings
  
  
  return (defaultSettings)
  
  
  
}






# set_tableNames ====
#' @title set table names internally
#' @param x.field character. Name of the x coordinate field.
#' @param y.field character. Name of the y coordinate field.
#' @param t.field character. Name of the timestamp field.
#' @param l.field character. Name of the locality field.
#' @param c.field character. Name of the country code field.
#' @param e.field character. Name of the eleveation field.
#' @param a.field character. Name of the accuracy field.
#' @param ds.field character. Name of the dataset identifier field.
#' @param taxonobservation.id character. Name of the taxon observartion id field. 
#' @description helper function to set the names for the fields in the input table (tableSettings). 
#' By default it provides rbif like column names (not fully consistent yet tho). 
#' Alternatively, the user can specify their own field names for the table
#' @returns a \emph{list} with the parameter settings to run \link[occTest]{occTest}
#' @keywords user
#' @author Josep M Serra-Diaz (pep.serra.diaz@@csic.es)
#' @examples 
#' defaultTableNames <- set_tableNames()
#' #only modifying the names for the coordinates
#' myTable_withMyNames <- set_tableNames (x.field='x_coord',y.field = 'y_coord') 

#' @export
set_tableNames <- function (x.field = NULL,
                           y.field = NULL,
                           t.field = NULL,
                           l.field = NULL,
                           c.field = NULL,
                           e.field = NULL,
                           a.field = NULL,
                           ds.field= NULL,
                           taxonobservation.id= NULL){
  targetList = defaultSettings()
  targetList = targetList$tableSettings
  ids = names (targetList)
  for (i in ids){
    if (!is.null(get(i))) targetList[[i]] <- get (i)
  }
  
  return (targetList)
}
# set_writeout ====
#' @title Set output objects from ocTest
#' @param output.dir character. Output directory
#' @param writeAllOutput logical. Should all outputs be written to a file? Overides write.simple.output and write.full.output
#' @param write.simple.output logical. Should only summary outputs be written to a file?
#' @param write.full.output logical. Should all detailed outputs be written to a file?
#' @param output.base.filename character. Name of the country code field.
#' @description helper function to set the options for the outputs (writeoutSettings) in occTest function. 
#' Defaults values may be found 
#' Alternatively, the user can specify their own field names for the table
#' @returns a \emph{list} with the parameter settings to run \link[occTest]{occTest}
#' @keywords user
#' @author Josep M Serra-Diaz (pep.serra.diaz@@csic.es)
#' @examples 
#' defaultOutput <- set_writeout()
#' #only modifying the names for the coordinates
#' myTable_withMyOutput <- set_writeout(writeAllOutput=TRUE) 
#' @export
set_writeout <- function (output.dir = NULL,
                            writeAllOutput = NULL,
                            write.simple.output = NULL,
                            write.full.output = NULL,
                            output.base.filename = NULL)
  {
  targetList = defaultSettings()
  targetList = targetList$writeoutSettings
  ids = names (targetList)
  for (i in ids){
    if (!is.null(get(i))) targetList[[i]] <- get (i)
  }
  
  return (targetList)
}

# set_testTypes ====
#' @title Set the tests to run
#' @description function used to select which types of tests you want in occTest workflow (analysisSet)
#' @details See occTest::showTests for further information on tests used in the packages
#' @param countryStatusRange logical. Should this test type be performed?
#' @param rangeResolver logical. Should the range status (native, alien, unknown) of the records be resolved? (occTest 2.1)
#' @param centroidDetection logical. Should this test type be performed?
#' @param humanDetection logical. Should this test type be performed?
#' @param landUse logical. Should this test type be performed?
#' @param institutionLocality logical. Should this test type be performed?
#' @param geoOutliers logical. Should this test type be performed?
#' @param envOutliers logical. Should this test type be performed?
#' @param geoenvLowAccuracy logical. Should this test type be performed?
#' @param timeAccuracy logical. Should this test type be perfomed?
#' @returns a \emph{list} with the parameter settings to run \link[occTest]{occTest}
#' @keywords user
#' @author Josep M Serra-Diaz (pep.serra.diaz@@csic.es)
#' @examples 
#' #now we do not want to perform centroid geo-environmental accuracy type of tests
#' mySettings_analysis <- set_testTypes(geoenvLowAccuracy=FALSE)
#' @export
set_testTypes <- function (countryStatusRange = TRUE,
                      rangeResolver = TRUE, #(occTest 2.1)
                      centroidDetection = TRUE,
                      humanDetection = TRUE,
                      landUse = TRUE,
                      institutionLocality =TRUE,
                      geoOutliers = TRUE,
                      envOutliers = TRUE,
                      geoenvLowAccuracy = TRUE,
                      timeAccuracy = TRUE) {
  
  
  myTestDoParams= ls()
  targetList = defaultSettings()
  targetList = targetList$analysisSettings
  

  for (i in myTestDoParams){
    a <- targetList[[i]]
    #a[[grep(names(a),pattern = '^do')]] <-  get(i)
    a[grep(names(a),pattern = '^do')] <-  get(i)
    targetList[[i]] <- a
  }
  
  return (targetList)
}

# set_testBlocks ====
#' @title Set the tests to run
#' @description function used to select which groups of tests you want in occTest workflow
#' @details You can turn off an entire type of tests altogether by modifying this seetings. See occTest::showTests for further information on tests used in the packages
#' @param geo logical. Should this family of tests be performed?
#' @param lu logical. Should this family of tests be performed?
#' @param env logical. Should this family of tests be performed?
#' @param time logical. Should this family of tests be performed?
#' @returns a \emph{list} with the parameter settings to run \link[occTest]{occTest}
#' @keywords user
#' @author Josep M Serra-Diaz (pep.serra.diaz@@csic.es)
#' @examples 
#' #now we turn off the block of tests related to land use
#' mySettings_analysis  <- set_testBlocks(lu=FALSE)
#' @export
set_testBlocks      <- function (geo = TRUE,
                                lu = TRUE,
                                env = TRUE,
                                time = TRUE){
  
  #for testing
  #geo = TRUE; lu = TRUE; env = TRUE; time = TRUE
  objName = ls()
  paramsDF = list ()
  for (i in 1:length(objName)){
    paramsDF[[i]] = data.frame (testBlock = objName[i] ,activate = get(objName[i]))
  }
  
  paramsDF = do.call(rbind,paramsDF)
  allMetadata = readRDS(system.file('ext/fieldMetadata.rds',package='occTest'))
  newSettings = dplyr::left_join(allMetadata,paramsDF,by='testBlock')
  #activate accuracy? (we set to F if any geo or env is set to F in the blocks)
  #geoEnvAccuracy has several mthods for geo and env. We take a stringent approach
  geoenvLowAccuracySet = !any(unique (newSettings$activate [which (newSettings$testType == 'geoenvLowAccuracy')] == F))
  
  newParamsList = set_testTypes(countryStatusRange = unique (newSettings$activate [which (newSettings$testType == 'countryStatusRange')]),
                           centroidDetection = unique (newSettings$activate [which (newSettings$testType == 'centroidDetection')]),
                           humanDetection = unique (newSettings$activate [which (newSettings$testType == 'humanDetection')]),
                           landUse = unique (newSettings$activate [which (newSettings$testType == 'landUse')]),
                           institutionLocality = unique (newSettings$activate [which (newSettings$testType == 'institutionLocality')]),
                           geoOutliers = unique (newSettings$activate [which (newSettings$testType == 'geoOutliers')]),
                           envOutliers = unique (newSettings$activate [which (newSettings$testType == 'envOutliers')]),
                           geoenvLowAccuracy = geoenvLowAccuracySet
                           )

  
    
  return (newParamsList)
}

