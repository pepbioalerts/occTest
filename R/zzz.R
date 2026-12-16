.onAttach <- function(libname, pkgname) {
  packageStartupMessage("To get started, see the vignettes outside CRAN in GitHub at \n", 
                        " 'pepbioalerts/vignetteXTRA-occTest' ")
  #(occTest 2.1) automatic resolution of native and alien ranges is only available for plants (see ?rangeResolver)
  packageStartupMessage("Native and alien ranges: automatic resolution (resolveNativeCtry, resolveAlienCtry) is only available for plants.\n",
                        " For other groups, provide ntv.ctry and inv.ctry, or reference regions. See ?rangeResolver")
}
