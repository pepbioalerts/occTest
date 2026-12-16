### Functions related to identifying native or invasive status ###
# rangeResolver ====
#(occTest 2.1) new function. It replaces nativeStatusCtry, which relied on the abandoned originr package and was never active
#' @title Resolve the native, alien or unknown range status of occurrence records
#' @description Identifies, through different tests, whether each occurrence record is located in the native range, in the alien range or in a range of unknown status for the species.
#' @details Two methods are implemented: \cr
#' 'userCountry' uses the countries provided by the user: records in \code{.ntv.ctry} are native, records in \code{.inv.ctry} are alien 
#' (a country in both is considered native), and the rest are unknown. \cr
#' 'bRacatus' estimates the probability of a record of being native with the method of Arle et al. (2021) <doi:10.1111/2041-210X.13629>, 
#' based on reference regions (checklists or range maps). It requires the package bRacatus, which is no longer on CRAN:  
#' install the maintained fork with \code{remotes::install_github('pepbioalerts/bRacatus')}. 
#' The method is used when the user provides reference regions in \code{refRegions}, or when \code{resolveNative} or \code{resolveAlien} are TRUE 
#' (reference regions are then retrieved for \code{sp.name}, which may download data). Native reference regions are needed. \cr
#' 
#' \strong{Decision of the 'bRacatus' method.} Each record receives a signal from the native regions and a signal from the alien regions 
#' (columns rangeResolver_bRacatus_nativeSignal and rangeResolver_bRacatus_alienSignal). 
#' The signal ranges from 0 to 1: it is close to 1 inside the regions (lower inside very large regions) and decreases with the distance to them 
#' (as a guide, for a region of the size of Spain it is about 0.7 just outside the region, 0.3 at 700 km and 0.05 at 1400 km). 
#' Signals are scaled with points located inside the reference regions, so they depend very little on the other records of the dataset. 
#' bRacatus combines both signals in a probability of being native (rangeResolver_bRacatus_value). 
#' 
#' Records inside a native region are considered native, and records inside an alien region are considered alien, whatever their probability. 
#' The other records (outside the regions, or inside both a native and an alien region) are considered: 
#' \itemize{
#'   \item native, if the probability of being native is equal or higher than \code{th.native} and the native signal is equal or higher than \code{th.signal.native}
#'   \item alien, if the probability of being native is equal or lower than \code{th.alien} and the alien signal is equal or higher than \code{th.signal.alien}
#'   \item unknown, otherwise
#' }
#' Without alien reference regions (not provided by the user, not requested with \code{resolveAlien}, or not available in the database for the species) 
#' no record is considered alien: the records that are not native are unknown. Increase \code{th.signal.native} and \code{th.signal.alien} 
#' to consider native or alien only the records closer to the regions. \cr
#' The minimum signals are not applied to records inside both a native and an alien region. \cr
#' 
#' \strong{Position of the records.} The comments (rangeResolver_bRacatus_comments) give the position of the record in the native range (nativeRange) 
#' and in the alien range (alienRange), each with its signal and the distance to the border of the range in km (nativeBorderKm, alienBorderKm). They can be used to filter the records further: 
#' \itemize{
#'   \item in: inside the range, far from the border
#'   \item in-near: inside the range, at \code{th.border.km} or less from the border
#'   \item out-near: outside the range, at \code{th.border.km} or less from the border
#'   \item out: outside the range, far from the border
#'   \item none: no reference regions for that range
#' }
#' For instance, \code{grepl('nativeRange=in;', rangeResolver_bRacatus_comments)} selects the records well inside the native range. 
#' Coasts are also borders (and the 180 degrees meridian, if it divides a region), but the borders between neighbouring regions of the same range are not. 
#' A record can be 'out' and still be considered native or alien because of the signal it receives. 
#' The borders are those of the reference regions, which can be coarse (e.g. \code{rangeMaps()} in bRacatus converts the maps to cells of 2 degrees). \cr
#' 
#' The final status (rangeResolver_status) is decided by the user countries. bRacatus only decides the records that the user countries leave as unknown. \cr
#' In the *_test columns TRUE indicates alien, FALSE indicates native and NA indicates unknown (or test not performed). \cr
#' 
#' \strong{Automatic retrieval of reference regions is only available for plants.} \code{resolveNative} and \code{resolveAlien} 
#' (\code{resolveNativeCtry} and \code{resolveAlienCtry} in \link[occTest]{occTest}) retrieve reference regions from databases of vascular plants 
#' (WCVP, GIFT or GloNAF through bRacatus). The first time, WCVP is downloaded (about 90 MB, cached by bRacatus). 
#' For other groups (e.g. animals) the species is not found, and no record is resolved by the 'bRacatus' method. \cr
#' 
#' \strong{Native and alien ranges provided by the user}, for any group: 
#' \itemize{
#'   \item Countries: ISO3 codes in \code{.ntv.ctry} and \code{.inv.ctry} (\code{ntv.ctry} and \code{inv.ctry} in \link[occTest]{occTest}). 
#'   Method 'userCountry', it does not need bRacatus. With the default countries of occTest (Natural Earth), use the field 'iso_a3_eh': 
#'   the field 'iso_a3' has no code for France and Norway.
#'   \item Reference regions in \code{refRegions} (\code{analysisSettings$rangeResolver$refRegions} in \link[occTest]{occTest}). Method 'bRacatus'. 
#'   A list with the elements Native (needed), Alien (optional) and Presence (optional), each a spatial object (sf, sfc, SpatVector or Spatial), 
#'   in any projection. They can be built with bRacatus: \code{rangeMaps()} from a range map (e.g. IUCN or BirdLife range maps, 
#'   using the field 'legend', or the field 'origin' with \code{native = 1, alien = 3}); \code{countryChecklist()} from country names 
#'   (see \code{bRacatus::availableCountries()}); or \code{giveRegions()} from polygons. 
#'   \item Both: the countries decide the status of the records in the countries listed, and the reference regions estimate the status of the other records.
#' }
#' @param df \emph{data.frame} of species occurrences
#' @param xf \emph{character}. column name in df containing the x coordinates
#' @param yf \emph{character}. column name in df containing the y coordinates
#' @param sp.name \emph{character}. Name of the species (Genus species). Only needed to retrieve reference regions automatically
#' @param .ntv.ctry \emph{character} Native countries in ISO3 coding
#' @param .inv.ctry \emph{character} Invasive countries in ISO3 coding
#' @param .countries.shapefile \emph{sf} object of political divisions. Default NULL uses the countries of rnaturalearthdata (field 'iso_a3_eh')
#' @param cfsf \emph{character} Column name of .countries.shapefile indicating the country in ISO3 coding
#' @param .points.crs \emph{crs} for the occurrence data. Default NULL assumes the crs of .countries.shapefile
#' @param method \emph{character} Vector with the methods to resolve the range status: 'userCountry', 'bRacatus' or 'all'
#' @param refRegions reference regions for the 'bRacatus' method. Either a \emph{character} with the database used to retrieve them 
#' ('wcvp', 'gift' or 'glonaf', only for plants), or a \emph{list} of spatial objects named Native, Alien and (optionally) Presence 
#' (e.g. the output of the functions rangeMaps, countryChecklist or giveRegions in bRacatus). See Details. Default 'wcvp'
#' @param resolveNative \emph{logical}. Should native reference regions be retrieved from the database in refRegions? Only for plants (see Details). Default FALSE
#' @param resolveAlien \emph{logical}. Should alien reference regions be retrieved from the database in refRegions? Only for plants, and only used together with resolveNative (see Details). Default FALSE
#' @param th.native \emph{numeric}. Records with a probability of being native (bRacatus) equal or higher than this value are considered native. Default 0.75
#' @param th.alien \emph{numeric}. Records with a probability of being native (bRacatus) equal or lower than this value are considered alien. Default 0.25
#' @param th.signal.native \emph{numeric}. Minimum signal of the native reference regions (0 to 1) for a record outside them to be considered native by bRacatus (see Details). Default 0.05
#' @param th.signal.alien \emph{numeric}. Minimum signal of the alien reference regions (0 to 1) for a record outside them to be considered alien by bRacatus (see Details). Default 0.05
#' @param th.border.km \emph{numeric}. Distance (km) to the border of the native or the alien range to consider that a record is near it in the comments ('in-near', 'out-near'). It does not change the status. Default 50
#' @param do \emph{logical} Should the range status be resolved? Default TRUE
#' @param verbose \emph{logical} Print messages? Default FALSE
#' @returns \emph{data.frame} with one row per record of df and the columns: 
#' rangeResolver_userCountry_value (1 native, 0 alien), rangeResolver_userCountry_test, rangeResolver_userCountry_comments, 
#' rangeResolver_bRacatus_value (probability of being native), rangeResolver_bRacatus_test, rangeResolver_bRacatus_comments 
#' (position of the record in the native and in the alien range, see Details), 
#' rangeResolver_bRacatus_nativeSignal and rangeResolver_bRacatus_alienSignal (signal received from the native and the alien reference regions, 0 to 1), 
#' rangeResolver_score (proportion of tests indicating alien), rangeResolver_status ('native', 'alien' or 'unknown') and 
#' rangeResolver_statusSource (the method that decided the status)
#' @keywords internal
#' @author Josep M Serra-Diaz (pep.serra.diaz@@csic.es). The bRacatus method was developed by E Arle and colleagues (bRacatus)
#' @family analysis
#' @seealso \link[occTest]{countryStatusRangeAnalysis}
#' @export
#' @examples 
#' #toy example: records in Spain (native), France (alien) and Andorra (unknown)
#' ctry <- readRDS (system.file('ext/toy/toyCountries.rds',package='occTest'))
#' occ <- data.frame (x = c(1.5,1.5,1.55), y = c(41.9,43.8,42.55))
#' rangeResolver (df=occ, xf='x', yf='y',
#'                .ntv.ctry = 'ESP', .inv.ctry = 'FRA',
#'                .countries.shapefile = ctry, cfsf = 'ISO')
rangeResolver <- function (df,
                           xf,
                           yf,
                           sp.name=NULL,
                           .ntv.ctry=NULL,
                           .inv.ctry=NULL,
                           .countries.shapefile=NULL,
                           cfsf=NULL,
                           .points.crs=NULL,
                           method='all',
                           refRegions='wcvp',
                           resolveNative=FALSE,
                           resolveAlien=FALSE,
                           th.native=0.75,
                           th.alien=0.25,
                           th.signal.native=0.05,
                           th.signal.alien=0.05,
                           th.border.km=50,
                           do=TRUE, verbose=FALSE){
  #(occTest 2.1) table of outputs (same structure as the other analysis functions)
  n = nrow (df)
  out = data.frame (rangeResolver_userCountry_value=NA,
                    rangeResolver_userCountry_test=NA,
                    rangeResolver_userCountry_comments=NA,
                    rangeResolver_bRacatus_value=NA,
                    rangeResolver_bRacatus_test=NA,
                    rangeResolver_bRacatus_comments=NA,
                    #(occTest 2.1) signals of the native and the alien reference regions received by the record (bRacatus)
                    rangeResolver_bRacatus_nativeSignal=NA,
                    rangeResolver_bRacatus_alienSignal=NA,
                    rangeResolver_score=NA,
                    rangeResolver_status=NA,
                    rangeResolver_statusSource=NA
  )[rep (1,n),]
  row.names(out) <- NULL
  
  if(!do) { return (out)}
  #no records: empty table with the same columns
  if (n == 0) { return (out)}
  #check thresholds
  if (th.alien > th.native) stop ('th.alien cannot be higher than th.native')
  #(occTest 2.1) signals range from 0 to 1
  thSignal = c (th.signal.native, th.signal.alien)
  if (any (thSignal < 0 | thSignal > 1)) stop ('th.signal.native and th.signal.alien must be between 0 and 1')
  if (th.border.km < 0) stop ('th.border.km cannot be negative')
  
  #(occTest 2.1) Method userCountry: status from the countries provided by the user
  if (any(method %in% c('userCountry','all'))){
    if (is.null (.ntv.ctry) & is.null (.inv.ctry)) {
      if(verbose) message ('INFO: no native or alien countries provided. Range status from user countries not resolved')
      out$rangeResolver_userCountry_comments = 'not performed: no native or alien countries provided'
    }
    if (!is.null (.ntv.ctry) | !is.null (.inv.ctry)) {
      #country of the coordinates: we reuse the one identified in countryStatusRangeAnalysis if available
      ctry = NULL
      if ('countryStatusRange_countryCoordinates' %in% names(df)) {
        if (!all (is.na (df$countryStatusRange_countryCoordinates))) ctry = as.character (df$countryStatusRange_countryCoordinates)
      }
      if (is.null (ctry)) ctry = .rangeResolver_country (df=df, xf=xf, yf=yf, .countries.shapefile=.countries.shapefile, cfsf=cfsf, .points.crs=.points.crs)
      #a country in both the native and the alien countries is considered native
      inNtv = !is.na (ctry) & ctry %in% .ntv.ctry
      inInv = !is.na (ctry) & ctry %in% .inv.ctry & !inNtv
      userValue = rep (NA_real_, n)
      userValue [inNtv] = 1
      userValue [inInv] = 0
      userComments = paste0 ('country ',ctry,' not in ntv.ctry or inv.ctry')
      userComments [is.na (ctry)] = 'no country found for the coordinates'
      userComments [inNtv] = paste0 ('country ',ctry [inNtv],' in ntv.ctry')
      userComments [inInv] = paste0 ('country ',ctry [inInv],' in inv.ctry')
      out$rangeResolver_userCountry_value = userValue
      #TRUE = alien, FALSE = native, NA = unknown
      out$rangeResolver_userCountry_test = as.logical (1 - userValue)
      out$rangeResolver_userCountry_comments = userComments
    }
  }
  
  #(occTest 2.1) Method bRacatus: probability of being native based on reference regions (Arle et al. 2021)
  if (any(method %in% c('bRacatus','all'))){
    userRegions = !is.character (refRegions) & !is.null (refRegions)
    doBracatus = userRegions | isTRUE (resolveNative) | isTRUE (resolveAlien)
    if (!doBracatus) {
      out$rangeResolver_bRacatus_comments = 'not performed: no reference regions provided and automatic resolution not requested'
    }
    if (doBracatus & !.has_bRacatus ()) {
      message ("Package bRacatus is needed to resolve ranges with reference regions. Install it with remotes::install_github('pepbioalerts/bRacatus')")
      out$rangeResolver_bRacatus_comments = "not performed: package bRacatus not installed (remotes::install_github('pepbioalerts/bRacatus'))"
    }
    if (doBracatus & .has_bRacatus ()) {
      bRes = try (.rangeResolver_bRacatus (df=df, xf=xf, yf=yf, sp.name=sp.name, .points.crs=.points.crs,
                                           refRegions=refRegions, resolveNative=resolveNative, resolveAlien=resolveAlien,
                                           verbose=verbose), silent=TRUE)
      if (inherits (bRes,'try-error')) {
        out$rangeResolver_bRacatus_comments = paste ('not performed:', trimws (conditionMessage (attr (bRes,'condition'))))
        if(verbose) message (paste ('INFO: bRacatus method not performed:', trimws (conditionMessage (attr (bRes,'condition')))))
      }
      if (!inherits (bRes,'try-error')) {
        pNative = bRes$pNative
        #(occTest 2.1) step 1, all records: probability of being native and enough signal
        #(occTest 2.1) (records inside a region always have enough: in large regions the signal is low even inside them).
        #(occTest 2.1) Without alien regions no record is considered alien: the records that are not native stay as unknown
        isNative = pNative >= th.native & (bRes$nativeSignal >= th.signal.native | bRes$inNative)
        isAlien = pNative <= th.alien & (bRes$alienSignal >= th.signal.alien | bRes$inAlien) & bRes$alienRegions
        #TRUE = alien, FALSE = native, NA = unknown
        bTest = rep (NA, n)
        bTest [which (isAlien)] = TRUE
        bTest [which (isNative)] = FALSE
        #(occTest 2.1) step 2, it replaces step 1 for the records inside regions of only one kind: the region decides, whatever the probability
        bTest [which (bRes$inAlien & !bRes$inNative)] = TRUE
        bTest [which (bRes$inNative & !bRes$inAlien)] = FALSE
        #outputs of the test
        out$rangeResolver_bRacatus_value = pNative
        out$rangeResolver_bRacatus_test = bTest
        out$rangeResolver_bRacatus_nativeSignal = bRes$nativeSignal
        out$rangeResolver_bRacatus_alienSignal = bRes$alienSignal
        #(occTest 2.1) comments: position of the record in each range (in, in-near, out-near, out), with its signal and distance to the border
        out$rangeResolver_bRacatus_comments = paste0 ('nativeRange=',.rangeResolver_position (bRes$inNative, bRes$nativeBorderKm, th.border.km),
                                                      '; nativeSignal=',signif (bRes$nativeSignal,3),
                                                      '; nativeBorderKm=',round (bRes$nativeBorderKm,1),
                                                      '; alienRange=',.rangeResolver_position (bRes$inAlien, bRes$alienBorderKm, th.border.km),
                                                      '; alienSignal=',signif (bRes$alienSignal,3),
                                                      '; alienBorderKm=',round (bRes$alienBorderKm,1),
                                                      '; pNative=',round (pNative,3),
                                                      '; refRegions=',bRes$source)
        out$rangeResolver_bRacatus_comments [is.na (pNative)] = paste0 ('not performed: missing or invalid coordinates; refRegions=',bRes$source)
      }
    }
  }
  
  #(occTest 2.1) score: proportion of the tests performed that indicate alien
  score = .gimme.score (x = out [,c('rangeResolver_userCountry_test','rangeResolver_bRacatus_test')])
  score [is.nan (score)] = NA
  out$rangeResolver_score = score
  
  #(occTest 2.1) decision: the user countries decide first. bRacatus decides the records they leave as unknown
  userTest = out$rangeResolver_userCountry_test
  bRacatusTest = out$rangeResolver_bRacatus_test
  status = rep ('unknown', n)
  statusSource = rep (NA_character_, n)
  byUser = which (!is.na (userTest))
  byBracatus = which (is.na (userTest) & !is.na (bRacatusTest))
  status [byUser] = ifelse (userTest [byUser], 'alien', 'native')
  statusSource [byUser] = 'userCountry'
  status [byBracatus] = ifelse (bRacatusTest [byBracatus], 'alien', 'native')
  statusSource [byBracatus] = 'bRacatus'
  out$rangeResolver_status = status
  out$rangeResolver_statusSource = statusSource
  
  return (out)
}

# .rangeResolver_analysisGroup ====
#(occTest 2.1) group ('native', 'alien' or 'unknown') in which each record is tested when the tests are performed separately by range status.
#(occTest 2.1) df has the outputs of rangeResolver. unknownTestGroup decides the group of the records with unknown status:
#(occTest 2.1) 'separate' (their own group), 'closest' (the range with the highest bRacatus signal), 'native' or 'alien'. Called by occTest
#' @noRd
.rangeResolver_analysisGroup <- function (df, unknownTestGroup='separate') {
  group = df$rangeResolver_status
  isUnknown = group %in% 'unknown'
  #all the unknown records with the native or with the alien records
  if (unknownTestGroup %in% c('native','alien')) group [isUnknown] = unknownTestGroup
  #each unknown record with the range from which it receives the highest signal. We compare the signals and not the probability of being native:
  #the probability is low when both signals are low, even if the record only receives signal from the native regions.
  #Records without signals (bRacatus not performed) or with equal signals stay as unknown
  if (unknownTestGroup == 'closest') {
    nativeSignal = df$rangeResolver_bRacatus_nativeSignal
    alienSignal = df$rangeResolver_bRacatus_alienSignal
    group [which (isUnknown & nativeSignal > alienSignal)] = 'native'
    group [which (isUnknown & alienSignal > nativeSignal)] = 'alien'
    nLeft = sum (group %in% 'unknown')
    if (nLeft > 0) message (paste0 ('INFO: ', nLeft, ' records in unknown ranges have no closest range (no bRacatus signals, or equal signals). They are tested in their own group'))
  }
  group
}

# .rangeResolver_guide ====
#(occTest 2.1) tells the user, before the workflow starts, how the ranges will be treated with the settings given: a message with the
#(occTest 2.1) source of the range status, the records excluded and how the tests are performed (only if verboseRange is TRUE), and a
#(occTest 2.1) warning when the records in unknown ranges are tested with their closest range (always). as is the list of analysisSettings,
#(occTest 2.1) with the rangeResolver block complete. Called by occTest
#' @noRd
.rangeResolver_guide <- function (as, ntv.ctry=NULL, inv.ctry=NULL, resolveNative=FALSE, resolveAlien=FALSE) {
  rr = as$rangeResolver
  doResolver = isTRUE (rr$doRangeResolver)
  excludeUnknown = isTRUE (as$countryStatusRange$excludeUnknownRanges)
  
  #which information is available to resolve the range status? Countries...
  hasCountries = doResolver & any (rr$methodRangeResolver %in% c('userCountry','all')) & (length (ntv.ctry) > 0 | length (inv.ctry) > 0)
  #...and native reference regions (user regions, or from a database), with or without alien regions
  userRegions = !is.character (rr$refRegions)
  #native regions are always needed: requested from the database, or a non-empty element Native in the user regions
  hasNative = isTRUE (resolveNative)
  idNative = which (tolower (names (rr$refRegions)) == 'native')
  if (userRegions) hasNative = length (idNative) == 1 && NROW (rr$refRegions [[idNative]]) > 0
  hasRegions = doResolver & any (rr$methodRangeResolver %in% c('bRacatus','all')) & hasNative
  hasAlien = !userRegions & isTRUE (resolveAlien)
  idAlien = which (tolower (names (rr$refRegions)) == 'alien')
  if (userRegions & length (idAlien) == 1) hasAlien = NROW (rr$refRegions [[idAlien]]) > 0
  #the signals need the package bRacatus
  hasSignals = hasRegions && .has_bRacatus ()
  
  #text 1: source of the range status
  sources = NULL
  if (hasCountries & length (ntv.ctry) > 0) sources = c(sources, paste0 ('native countries (', paste (ntv.ctry, collapse=', '), ')'))
  if (hasCountries & length (inv.ctry) > 0) sources = c(sources, paste0 ('alien countries (', paste (inv.ctry, collapse=', '), ')'))
  if (hasSignals) sources = c(sources, paste0 ('bRacatus with ', ifelse (hasAlien, 'native and alien', 'only native'), ' reference regions',
                                               ifelse (userRegions, ' given by the user', paste0 (' from ', rr$refRegions [1], ' (if found for the species)'))))
  txtStatus = paste (sources, collapse='; ')
  if (hasCountries & hasSignals) txtStatus = paste0 (txtStatus, '. Countries decide first, bRacatus decides the other records')
  if (is.null (sources)) txtStatus = 'no countries or reference regions to use, so all records are unknown'
  if (hasRegions & !hasSignals) txtStatus = paste0 (txtStatus, '. Reference regions are ignored: package bRacatus not installed')
  if (userRegions & !hasNative) txtStatus = paste0 (txtStatus, '. refRegions is ignored: it must be a list with an element Native')
  if (!doResolver) txtStatus = 'not resolved (doRangeResolver is FALSE)'
  
  #text 2: records excluded. Nothing is excluded if the status cannot be resolved for any record
  excluded = c('native','alien','unknown') [c(isTRUE (rr$excludeNativeRanges), isTRUE (rr$excludeAlienRanges), excludeUnknown)]
  if (is.null (sources)) excluded = character (0)
  #without rangeResolver, unknown ranges are excluded by countryStatusRangeAnalysis, which needs native and alien countries
  byCountry = !doResolver & excludeUnknown & isTRUE (as$countryStatusRange$doRangeAnalysis) & !is.null (ntv.ctry) & !is.null (inv.ctry)
  if (byCountry) excluded = 'unknown'
  txtExcluded = 'none'
  if (length (excluded) > 0) txtExcluded = paste ('records in', paste (excluded, collapse=', '), 'ranges')
  
  #text 3: how the tests are performed, and in which group the unknown records are tested
  splitTests = doResolver & isTRUE (rr$testByRangeStatus) & !is.null (sources)
  unknownTested = splitTests & ! 'unknown' %in% excluded
  txtTests = 'all the records not excluded are tested together, whatever their range'
  if (splitTests) txtTests = 'separately for each range, so outliers are relative to the records of the same range'
  if (unknownTested) {
    txtUnknown = switch (rr$unknownTestGroup,
                         separate = 'in their own group',
                         closest = 'with the native or alien records, according to their highest bRacatus signal',
                         native = 'with the native records',
                         alien = 'with the alien records')
    if (rr$unknownTestGroup == 'closest' & !hasSignals) txtUnknown = 'in their own group (no bRacatus signals to find the closest range)'
    txtTests = paste0 (txtTests, '. Unknown records are tested ', txtUnknown)
  }
  if (isTRUE (rr$verboseRange)) {
    message (paste0 ('---- Native, alien and unknown ranges: settings of this run ----\n',
                     '  Range status: ', txtStatus, '\n',
                     '  Excluded from the tests because of their range: ', txtExcluded, '\n',
                     '  Tests: ', txtTests, '\n',
                     '  (change it in analysisSettings$rangeResolver and analysisSettings$countryStatusRange; hide this message with analysisSettings$rangeResolver$verboseRange = FALSE)'))
  }
  
  #warning about 'closest': what it does, or why it has no effect
  if (rr$unknownTestGroup != 'closest') return (invisible (NULL))
  txtWarning = paste ("unknownTestGroup = 'closest': records in unknown ranges will be tested with the native or the alien records, whichever range gives them",
                      'the highest bRacatus signal, even if it is very weak. Records far from both ranges can change which records of that group are outliers.',
                      'Records with equal signals stay in their own group. The status of all of them is still unknown: see the group used in rangeResolver_analysisGroup.')
  if (!hasAlien) txtWarning = paste (txtWarning, 'There are no alien reference regions, so their closest range is always the native one, even near alien countries (inv.ctry).')
  txtWarning = paste (txtWarning, "Use 'separate' to test them in their own group")
  if (!hasSignals) txtWarning = "unknownTestGroup = 'closest' has no effect: there are no bRacatus signals (they need native reference regions, the package bRacatus, and methodRangeResolver 'all' or 'bRacatus'). Records in unknown ranges are tested in their own group"
  if ('unknown' %in% excluded) txtWarning = "unknownTestGroup = 'closest' has no effect: records in unknown ranges are excluded (excludeUnknownRanges is TRUE)"
  if (!doResolver | !isTRUE (rr$testByRangeStatus)) txtWarning = "unknownTestGroup = 'closest' has no effect: it needs doRangeResolver and testByRangeStatus to be TRUE"
  #shown now, and not when the workflow ends
  warning (txtWarning, call. = FALSE, immediate. = TRUE)
  invisible (NULL)
}

# .has_bRacatus ====
#(occTest 2.1) is the package bRacatus (not on CRAN, optional) installed? In its own function so that it can be mocked in the tests
#' @noRd
.has_bRacatus <- function () {requireNamespace ('bRacatus', quietly = TRUE)}

# .rangeResolver_country ====
#(occTest 2.1) country (ISO3) of each record. Records with missing coordinates or located in no country get NA. Called by rangeResolver
#' @noRd
.rangeResolver_country <- function (df, xf, yf, .countries.shapefile=NULL, cfsf=NULL, .points.crs=NULL) {
  #iso_a3_eh: in Natural Earth iso_a3 is '-99' for France and Norway
  if (is.null (.countries.shapefile)) {.countries.shapefile = sf::st_as_sf (rnaturalearthdata::countries110) ; cfsf = 'iso_a3_eh'}
  if (!inherits (.countries.shapefile,'sf')) .countries.shapefile = sf::st_as_sf (.countries.shapefile)
  if (is.null (cfsf)) stop ('provide the field of the countries shapefile with the ISO3 codes (cfsf)')
  if (! cfsf %in% names (.countries.shapefile)) stop (paste ('field', cfsf, 'not found in the countries shapefile'))
  if (is.null (.points.crs)) .points.crs = sf::st_crs (.countries.shapefile)
  ctry = rep (NA_character_, nrow (df))
  ok = which (stats::complete.cases (df [,c(xf,yf)]))
  if (length (ok) == 0) return (ctry)
  #planar geometry as in the rest of the workflow. The user's s2 setting is restored when leaving the function
  old.s2 = sf::sf_use_s2 ()
  on.exit (suppressMessages (sf::sf_use_s2 (old.s2)), add = TRUE)
  suppressMessages (sf::sf_use_s2 (FALSE))
  pts = sf::st_as_sf (as.data.frame (df [ok,c(xf,yf)]), coords=c(xf,yf), crs = .points.crs)
  if (sf::st_crs (pts) != sf::st_crs (.countries.shapefile)) .countries.shapefile = sf::st_transform (.countries.shapefile, sf::st_crs (pts))
  #first polygon intersecting each point
  hits = suppressMessages (sf::st_intersects (pts, .countries.shapefile))
  idPol = rep (NA_integer_, length (hits))
  hasPol = lengths (hits) > 0
  idPol [hasPol] = unlist (lapply (hits [hasPol], utils::head, 1))
  ctry [ok] = as.character (.countries.shapefile [[cfsf]]) [idPol]
  #code -99 is used by Natural Earth for a country without ISO3 code: no valid country
  if (any (ctry %in% '-99')) {
    warning ("some records are in countries with code '-99' in the countries shapefile (no ISO3 code). If you use Natural Earth countries, set the country field to 'iso_a3_eh'")
    ctry [ctry %in% '-99'] = NA
  }
  ctry
}

# .rangeResolver_userRegions ====
#(occTest 2.1) checks and standardises the reference regions provided by the user for the bRacatus method:
#(occTest 2.1) a list with the sets Native (needed), Alien (optional) and Presence (optional, only used by bRacatus to
#(occTest 2.1) estimate the accuracy of the records, not their status: Native is used if missing). Names are not case sensitive.
#(occTest 2.1) Each set is converted to sf: bRacatus silently ignores bare geometries (sfc), which made all records alien.
#(occTest 2.1) Called by .rangeResolver_bRacatus
#' @noRd
.rangeResolver_userRegions <- function (refRegions) {
  #a list is needed (a single spatial object does not say which regions are native or alien)
  if (inherits (refRegions, c('sf','sfc','SpatVector','Spatial')) || !is.list (refRegions)) {
    stop ('refRegions must be a list with the elements Native, Alien and (optionally) Presence')
  }
  #sets identified by their names (not case sensitive)
  setNames = c('Presence','Native','Alien')
  idSet = match (tolower (names (refRegions)), tolower (setNames))
  if (all (is.na (idSet))) stop ('refRegions must be a list with the elements Native, Alien and (optionally) Presence')
  regs = list ()
  for (k in which (!is.na (idSet))) regs [[setNames [idSet [k]]]] = refRegions [[k]]
  #each set as sf
  for (k in names (regs)) {
    if (inherits (regs [[k]], c('sfc','SpatVector','Spatial'))) regs [[k]] = sf::st_as_sf (regs [[k]])
    if (!inherits (regs [[k]], 'sf')) stop (paste ('refRegions:', k, 'must be a spatial object (sf, sfc, SpatVector or Spatial)'))
  }
  #native regions are needed. The sets not provided are filled in
  if (is.null (regs$Native) || NROW (regs$Native) == 0) stop ('native reference regions needed (none provided or found)')
  if (is.null (regs$Presence)) regs$Presence = regs$Native
  if (is.null (regs$Alien)) regs$Alien = regs$Native [0,]
  regs [setNames]
}

# .rangeResolver_bRacatus ====
#(occTest 2.1) probability of each record of being native, estimated with bRacatus (package needed, see .has_bRacatus).
#(occTest 2.1) It returns a list with, for each record (NA if coordinates are missing): pNative, the signals received from the native and
#(occTest 2.1) the alien regions (nativeSignal, alienSignal), whether it is inside them (inNative, inAlien) and the distance to 
#(occTest 2.1) their border (nativeBorderKm, alienBorderKm). 
#(occTest 2.1) Also whether there are alien regions (alienRegions) and the source of the reference regions (source).
#(occTest 2.1) It stops with an informative message when the method cannot be performed (the message goes to the comments).
#(occTest 2.1) Called by rangeResolver
#' @noRd
.rangeResolver_bRacatus <- function (df, xf, yf, sp.name=NULL, .points.crs=NULL,
                                     refRegions='wcvp', resolveNative=FALSE, resolveAlien=FALSE, verbose=FALSE) {
  setsNeeded = c('Presence','Native','Alien')
  #reference regions provided by the user
  if (!is.character (refRegions)) {
    regs = .rangeResolver_userRegions (refRegions)
    regSource = 'user'
  }
  #reference regions retrieved from a database
  if (is.character (refRegions)) {
    regSource = refRegions [1]
    if (! regSource %in% c('wcvp','gift','glonaf')) stop (paste ('reference regions', regSource, 'not known'))
    if (is.null (sp.name)) stop ('species name needed to retrieve reference regions')
    #the model of bRacatus needs native regions (without them all records would be estimated as alien)
    if (!isTRUE (resolveNative)) stop ('native reference regions needed: set resolveNative (resolveNativeCtry in occTest) to TRUE')
    spQuery = gsub ('_',' ',sp.name)
    if(verbose) message (paste ('Retrieving reference regions from', regSource, 'for', spQuery))
    regs = try (suppressWarnings (switch (regSource,
                                          wcvp = bRacatus::wcvpRegions (spQuery),
                                          gift = bRacatus::giftRegions (spQuery),
                                          glonaf = bRacatus::glonafRegions (spQuery))), silent=TRUE)
    if (inherits (regs,'try-error')) stop (paste ('error retrieving reference regions from', regSource))
    if (is.null (regs)) stop (paste0 ('no reference regions found in ', regSource, ' for ', spQuery))
    regs = regs [setsNeeded]
    #alien regions are only used if requested
    if (!isTRUE (resolveAlien)) regs$Alien = regs$Alien [0,]
  }
  #native regions are needed (regions from a database; the user regions were already checked)
  if (is.null (regs$Native) || NROW (regs$Native) == 0) stop ('native reference regions needed (none provided or found)')
  #(occTest 2.1) regions as sf in geographic projection (lon/lat), as the records sent to bRacatus
  for (k in setsNeeded) {
    if (is.null (regs [[k]])) next
    if (!inherits (regs [[k]], 'sf')) regs [[k]] = sf::st_as_sf (regs [[k]])
    #regions without projection are assumed to be in lon/lat
    if (is.na (sf::st_crs (regs [[k]]))) sf::st_crs (regs [[k]]) = 4326
    regs [[k]] = sf::st_transform (regs [[k]], 4326)
  }
  #(occTest 2.1) without alien regions no record can be resolved as alien (see rangeResolver)
  alienRegions = NROW (regs$Alien) > 0
  if (!alienRegions) regSource = paste0 (regSource, ' (native regions only)')
  
  #(occTest 2.1) outputs: NA for the records with missing or invalid coordinates
  naNum = rep (NA_real_, nrow (df))
  res = list (pNative = naNum, nativeSignal = naNum, alienSignal = naNum,
              inNative = rep (NA, nrow (df)), inAlien = rep (NA, nrow (df)),
              nativeBorderKm = naNum, alienBorderKm = naNum,
              alienRegions = alienRegions, source = regSource)
  ok = which (stats::complete.cases (df [,c(xf,yf)]))
  if (length (ok) == 0) return (res)
  #coordinates in geographic projection for bRacatus
  xy = as.data.frame (df [ok,c(xf,yf)])
  names (xy) = c('decimalLongitude','decimalLatitude')
  if (!is.null (.points.crs)) {
    if (sf::st_crs (.points.crs) != sf::st_crs (4326)) {
      ptsLonLat = sf::st_transform (sf::st_as_sf (xy, coords = c('decimalLongitude','decimalLatitude'), crs = .points.crs), 4326)
      xy = as.data.frame (sf::st_coordinates (ptsLonLat))
      names (xy) = c('decimalLongitude','decimalLatitude')
    }
  }
  #(occTest 2.1) records with coordinates out of range stay as NA: a single one stops bRacatus for all the records
  inRange = which (abs (xy$decimalLongitude) <= 180 & abs (xy$decimalLatitude) <= 90)
  ok = ok [inRange]
  xy = xy [inRange,]
  if (length (ok) == 0) return (res)
  #(occTest 2.1) bRacatus scales the signals by the highest signal among the points it receives. We add points located inside
  #(occTest 2.1) the reference regions (anchors) to the records, so signals are relative to the regions (1 = signal inside them),
  #(occTest 2.1) and not to the records of the dataset. Otherwise, in a dataset without records in the native range,
  #(occTest 2.1) the record nearest to it would get the highest native signal (1), even if it is thousands of km away
  pts = rbind (xy, .rangeResolver_anchors (regs))
  occ = data.frame (species = ifelse (is.null (sp.name), 'species', sp.name), pts)
  #signals of the records and the anchors (bRacatus). Versions of bRacatus that read the distances between cells 
  #from a server (internet needed) return NULL when it is not accessible
  signals = bRacatus::signalCalculation (ref_reg = regs, pts = occ, biogeo = TRUE)
  if (is.null (signals)) stop ('bRacatus could not calculate the signals (internet connection needed, or update bRacatus)')
  #probability of being native (bRacatus)
  pNative = bRacatus::biogeoStatus (signals)$biogeoStatus
  #results of the records (the anchors are the last rows). No signal (NaN in bRacatus if there are no regions) is 0.
  #signal_native32_10 and signal_alien32_10 are the column names set by bRacatus
  idRec = seq_along (ok)
  nativeSignal = signals$signal_native32_10 [idRec]
  alienSignal = signals$signal_alien32_10 [idRec]
  nativeSignal [is.na (nativeSignal)] = 0
  alienSignal [is.na (alienSignal)] = 0
  res$pNative [ok] = pNative [idRec]
  res$nativeSignal [ok] = nativeSignal
  res$alienSignal [ok] = alienSignal
  #(occTest 2.1) is the record inside the native or the alien regions?
  res$inNative [ok] = .rangeResolver_inRegions (xy, regs$Native)
  res$inAlien [ok] = .rangeResolver_inRegions (xy, regs$Alien)
  #(occTest 2.1) how far is it from the border of the native and of the alien range?
  res$nativeBorderKm [ok] = .rangeResolver_borderKm (xy, regs$Native)
  res$alienBorderKm [ok] = .rangeResolver_borderKm (xy, regs$Alien)
  res
}

# .rangeResolver_anchors ====
#(occTest 2.1) anchor points for the bRacatus signals: one point inside each native and alien reference region (lon/lat).
#(occTest 2.1) Called by .rangeResolver_bRacatus, see there for their use
#' @noRd
.rangeResolver_anchors <- function (regs) {
  #planar geometry as in the rest of the workflow. The user's s2 setting is restored when leaving the function
  old.s2 = sf::sf_use_s2 ()
  on.exit (suppressMessages (sf::sf_use_s2 (old.s2)), add = TRUE)
  suppressMessages (sf::sf_use_s2 (FALSE))
  anchors = NULL
  for (k in c('Native','Alien')) {
    if (NROW (regs [[k]]) == 0) next
    #a point guaranteed to be inside each region (a centroid can be outside)
    inPts = suppressWarnings (sf::st_point_on_surface (sf::st_geometry (regs [[k]])))
    xy = sf::st_coordinates (inPts)
    anchors = rbind (anchors, data.frame (decimalLongitude = xy [,1], decimalLatitude = xy [,2]))
  }
  #regions with empty geometries give no anchor
  anchors [stats::complete.cases (anchors),]
}

# .rangeResolver_inRegions ====
#(occTest 2.1) is each record (data.frame xy with lon/lat) inside any of the reference regions (sf in lon/lat)?
#(occTest 2.1) Returns a logical vector, all FALSE if there are no regions. Called by .rangeResolver_bRacatus
#' @noRd
.rangeResolver_inRegions <- function (xy, regions) {
  if (NROW (regions) == 0) return (rep (FALSE, nrow (xy)))
  #planar geometry as in the rest of the workflow. The user's s2 setting is restored when leaving the function
  old.s2 = sf::sf_use_s2 ()
  on.exit (suppressMessages (sf::sf_use_s2 (old.s2)), add = TRUE)
  suppressMessages (sf::sf_use_s2 (FALSE))
  pts = sf::st_as_sf (xy, coords = c('decimalLongitude','decimalLatitude'), crs = 4326)
  #number of regions intersecting each record
  hits = suppressMessages (sf::st_intersects (pts, sf::st_geometry (regions)))
  lengths (hits) > 0
}

# .rangeResolver_borderKm ====
#(occTest 2.1) distance (km) of each record (data.frame xy with lon/lat) to the border of the range formed by the reference 
#(occTest 2.1) regions (sf in lon/lat). Borders between neighbouring regions of the same range are not considered.
#(occTest 2.1) Returns a numeric vector, all NA if there are no regions. Called by .rangeResolver_bRacatus
#' @noRd
.rangeResolver_borderKm <- function (xy, regions) {
  if (NROW (regions) == 0) return (rep (NA_real_, nrow (xy)))
  #the user's s2 setting is restored when leaving the function
  old.s2 = sf::sf_use_s2 ()
  on.exit (suppressMessages (sf::sf_use_s2 (old.s2)), add = TRUE)
  #border of the dissolved regions (planar geometry, as in the rest of the workflow)
  suppressMessages (sf::sf_use_s2 (FALSE))
  geom = sf::st_make_valid (sf::st_geometry (regions))
  border = sf::st_boundary (suppressMessages (sf::st_union (geom)))
  #distances on the sphere, from m to km. s2 is needed here: without it sf requires the package lwgeom for lon/lat distances
  suppressMessages (sf::sf_use_s2 (TRUE))
  pts = sf::st_as_sf (xy, coords = c('decimalLongitude','decimalLatitude'), crs = 4326)
  as.numeric (sf::st_distance (pts, border)) / 1000
}

# .rangeResolver_position ====
#(occTest 2.1) position of the records in a range: 'in' or 'out', and 'in-near' or 'out-near' if they are at th.border.km or less 
#(occTest 2.1) from its border. 'none' if the range is not available (no regions: borderKm is NA). Called by rangeResolver
#' @noRd
.rangeResolver_position <- function (inside, borderKm, th.border.km) {
  position = ifelse (inside, 'in', 'out')
  near = which (borderKm <= th.border.km)
  position [near] = paste0 (position [near], '-near')
  position [is.na (borderKm)] = 'none'
  position
}

# 
# # ctryToIso3 ====
# #' @title Convert country names to ISO3 codes
# #' @description Froma character it uses different methods to derive country ISO3 digit codes
# #' @details right now not implemented with fuzzy matching, but is case insensitive. Methods implemented, 'countrycode' and 'GNRS'
# #' @param x character. country name
# #' @param method character. Package name used to derive IS03 codes. Options are 'countrycode' (default) or 'GNRS'.
# #' @keywords spStatus
# #' @author Josep M Serra-Diaz (pep.serra.diaz@@csic.es) (adpatation) \cr
# #' \link[countrycode]{countrycode-package} Vincent Arel-Bundock vincent.arel-bundock@@umontreal.ca ,\cr
# #' \link[GNRS]{GNRS}  Brad Boyle, Brian Maitner
# #' @family spStatus
# #' @seealso \link[countrycode]{countrycode} and \link[GNRS]{GNRS}
# 
# ctryToIso3 <- function (x,method='countrycode'){
# 
#   #initial checks
#   if (!is.character(x) & !is.null(x)) {stop("Country should be character")}
#   if (length(x)==0 | is.null(x) ) {return (NULL)}
# 
# 
#   if (method=='GNRS' ) {
#     #try to correCt for potential bad spelling
#     tableTemplate<-GNRS::GNRS_template(nrow = length(x))
#     tableTemplate$country<- x
#     gnrsResults  = GNRS::GNRS(political_division_dataframe = tableTemplate)
#     iso2Ctry <- unlist(gnrsResults$country_iso)
# 
#     #get iso3 codes
#     outIso3 <- as.character (sapply (iso2Ctry, function (x){countrycode::countrycode(x, 'iso2c', 'iso3c')},simplify=TRUE))
#     outIso3 <- outIso3[!is.na(outIso3)]
#     if(length(outIso3) == 0) {outIso3 <- NULL}
# 
#   }
# 
#   if (method=='countrycode' ) {
# 
#     #direct matching
#     outIso3 = countrycode::countrycode (sourcevar = x, origin = 'country.name',destination = 'iso3c')
# 
#     #fuzzy matching  using stringdist package (not implemented yet)
#     # codesAll = countrycode::codelist
#     # colid  = grep (pattern = 'country.name.en.regex',names(codesAll))
#     # colid  = grep (pattern = 'cldr.variant.es',names(codesAll))
#     # dfForMatch = codesAll[,colid]
#     # adist (x,dfForMatch,method='osa',maxDist = 50)
#     #
#     # apply (dfForMatch,MARGIN = 1,FUN = function (n){adist(n,x[1])})
#     #
# 
# 
#   }
#   return (outIso3)
# 
# 
# }