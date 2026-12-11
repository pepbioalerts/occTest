### Miscellanous functions  basic functions ###

# .subsetlist.nonNULL ====
#' @title Subset to non-NULL lists
#' @description Subset a list removing NULL entries
#' @param x List
#' @return list
#' @keywords internal
#' @author Josep M Serra-Diaz 
#' @noRd
.subsetlist.nonNULL <- function (x) {base::Filter(Negate(is.null), x)}

# .join.spname ====
#' @title Convert to Collated species names
#' @description It collates species names from format "Species genus" to "Species_genus"
#' @param x character
#' @return character
#' @keywords internal
#' @noRd
.join.spname <- function (x){
  a <- strsplit(x,split=' ')
  a <- unlist (a)
  a <- paste (a,collapse = '_')
  return(a)
}

# .multiple.strsplit  ====
#' @title multiple splitting of strings
#' @description uses several splitting characters to split a character string.
#' @param x character.
#' @param multiple.splits character. Vector with the characters used to recursively split x
#' @return character
#' @keywords internal
#' @author Pep Serra-Diaz
#' @noRd
# Function written by Andrew Bevan, found on R-sig-Geo, and modified by Pascal Title
.multiple.strsplit <- function (x,multiple.splits) {
  stopifnot( length(multiple.splits)>1 )
  a <- unlist( strsplit (x, split = multiple.splits[1] ) )
  for (i in 2:length(multiple.splits)){
    a <- unlist( strsplit (a, split = multiple.splits[i] ) )
  }
  return(a)
}

# .paste3  ====
#' @title Paste obviating NAs
#' @description Removes NAs when pasting character vectors
#' @param ... character vector
#' @return character
#' @keywords internal
#' @author Pep Serra-Diaz
#' @noRd
.paste3 <- function(...,sep=", ") {
  L <- list(...)
  L <- lapply(L,function(x) {x[is.na(x)] <- ""; x})
  ret <-gsub(paste0("(^",sep,"|",sep,"$)"),"",
             gsub(paste0(sep,sep),sep,
                  do.call(paste,c(L,list(sep=sep)))))
  is.na(ret) <- ret==""
  ret
}

# .gimme.score  ====
#' @title get the scoring outputs from an analysis
#' @description compute the scores for each type of test implemented in occTest function
#' @details This is implemented within the occTest function
#' @param x data.frame resulting from a series of analysis in occTest
#' @return character
#' @keywords internal 
#' @author Pep Serra-Diaz
#' @family internal
#' @noRd
.gimme.score <- function (x){
  if (!is.data.frame(x)) {stop ('input needs to be a dataframe')}
  #identify the needed columns in the data frame
  columns.for.scoring = grep ('_test',names(x))
  if (length(columns.for.scoring)>1) {
    score <- rowMeans (x [,columns.for.scoring], na.rm = TRUE)
  }
  if (length(columns.for.scoring)==1){
    #(occTest 2.0) always return a numeric score (a single logical *_test column was returned as logical)
    #(occTest 2.0) x[[ ]] also works when x is a tibble (x[,col] returns a tibble there)
    score<- as.numeric (x[[columns.for.scoring]])
  }
  if (length(columns.for.scoring)==0){
    stop("Issue: no output columns *_test exist. Maybe occTest filter results initially due to quality issues?")
  }
  score
}


# .get_os  ====
#' @title Identify type of Operative system
#' @description The function is used to report the working operative system as a 3-letter character for 'win', and 'mac', 'unix', and 'unknown OS'
#' @details This is implemented whan parallelizing functions
#' @return character
#' @keywords internal 
#' @author Pep Serra-Diaz
#' @note Internal function copied from utils wickham to know which is the os used by the computer
#' @family internal
.get_os <- function() {
  if (.Platform$OS.type == "windows") { 
    "win"
  } else if (Sys.info()["sysname"] == "Darwin") {
    "mac" 
  } else if (.Platform$OS.type == "unix") { 
    "unix"
  } else {
    stop("Unknown OS")
  }
}

# .get_default_hii  ====
#' @title Get the default human influence index raster
#' @description (occTest 2.0) Downloads (once per R session, cached in tempdir()) and loads the default human influence raster.
#' @details This replaces the download code that was repeated in defaultSettings(), fullSettings(), minimalSettings() and humanDetection().
#' Settings no longer call it when loaded: it is only called by humanDetection() when no raster is provided by the user.
#' @return \emph{SpatRaster} of human influence index
#' @keywords internal 
#' @author Pep Serra-Diaz
#' @family internal
#' @noRd
.get_default_hii <- function (){
  #(occTest 2.0) download through .occTest_download (direct URL, binary mode, cleanup on failure)
  outFile_hii = .occTest_download('hii3.zip')
  utils::unzip(outFile_hii,exdir=dirname(outFile_hii))
  outFile_hii = paste0(tools::file_path_sans_ext (outFile_hii),'.tif')
  terra::rast(outFile_hii)
}

# .occTest_download  ====
#' @title Download a default data file used by occTest
#' @description (occTest 2.0) Single place to download the default spatial data of occTest (hosted in the
#' GitHub repository pepbioalerts/vignetteXTRA-occTest). 
#' @details Compared to the previous code (utils::download.file repeated in several functions):\cr
#' - it uses the direct raw.githubusercontent.com URL (the github.com/.../raw/... redirect sometimes times out)\cr
#' - it downloads in binary mode (mode = 'wb'), otherwise .rds and .zip files get corrupted on Windows\cr
#' - if the download fails it removes the partial file (otherwise a corrupted file would be reused for the whole R session) and gives an informative error\cr
#' - it only downloads if the file does not exist yet in tempdir() (cache for the R session)
#' @param fileName \emph{character}. Name of the file in the 'ext' folder of the data repository
#' @param destfile \emph{character}. Where to save the file. Default in tempdir()
#' @return \emph{character} path to the downloaded file
#' @keywords internal 
#' @author Pep Serra-Diaz
#' @family internal
#' @noRd
.occTest_download <- function (fileName, destfile = file.path(tempdir(), fileName)){
  if (file.exists(destfile)) return (destfile)
  dest_url = paste0('https://raw.githubusercontent.com/pepbioalerts/vignetteXTRA-occTest/main/ext/', fileName)
  dl = try(utils::download.file(url = dest_url, destfile = destfile, mode = 'wb', quiet = TRUE), silent = TRUE)
  if (inherits(dl, 'try-error') || !identical(as.integer(dl), 0L)) {
    if (file.exists(destfile)) file.remove(destfile)
    stop ('occTest could not download the default data file ', fileName, ' from ', dest_url, 
          '. Check your internet connection, or provide your own data in analysisSettings to run offline.')
  }
  destfile
}
