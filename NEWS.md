# occTest 2.1.0

All code changes are marked in the sources with comments containing `(occTest 2.1)`.

## Native, alien or unknown range of the records

* New function `rangeResolver()`. It identifies whether each record is in the native range, in the alien range or in a range of unknown status for the species. It replaces `nativeStatusCtry()`, which relied on the abandoned `originr` package and was never active. Two methods are used:
  * `userCountry`: the countries given in `ntv.ctry` and `inv.ctry`.
  * `bRacatus`: the probability of being native estimated with the method of Arlé et al. (2021) <doi:10.1111/2041-210X.13629>, from reference regions. The regions are either given by the user (`analysisSettings$rangeResolver$refRegions`) or retrieved for the species when `resolveNativeCtry` / `resolveAlienCtry` are `TRUE` (by default from the World Checklist of Vascular Plants).
* The user countries decide the status first. bRacatus only decides the records that the user countries leave as unknown.
* Decision of the `bRacatus` method. A record inside a native region is native and a record inside an alien region is alien. For the other records (outside the regions, or inside both kinds), a record is native if its probability of being native is at least `th.native` and its signal from the native regions is at least `th.signal.native`. It is alien if the probability is at most `th.alien` and its signal from the alien regions is at least `th.signal.alien`. Otherwise it is unknown. Without alien reference regions no record is considered alien: records far from the native regions are unknown.
* The signals of bRacatus are made relative to the reference regions (1 = signal inside them) instead of to the record with the highest signal in the dataset. In a dataset without records in the native range, bRacatus alone would consider native the record nearest to it, even thousands of km away.
* The comments of the `bRacatus` method give the position of the record in the native and in the alien range, with its signal and its distance to the border of the range: `in`, `in-near` (inside, near the border), `out-near` (outside, near the border) or `out`. Near is `th.border.km` or less (default 50 km).
* `occTest()` output has new columns: `rangeResolver_userCountry_value/_test/_comments`, `rangeResolver_bRacatus_value/_test/_comments`, `rangeResolver_bRacatus_nativeSignal`, `rangeResolver_bRacatus_alienSignal`, `rangeResolver_score`, `rangeResolver_status` (`native`, `alien` or `unknown`) and `rangeResolver_statusSource`. In the `_test` columns `TRUE` means alien and `FALSE` native. These columns are informative: `occFilter()` does not use them. The `countryStatusRange_*` columns are unchanged.
* New settings in `analysisSettings$rangeResolver`:
  * `excludeNativeRanges`, `excludeAlienRanges`: exclude the records in the native or in the alien range from the analysis.
  * `testByRangeStatus`: perform the tests separately for the records in native, alien and unknown ranges (e.g. outliers are identified within each range).
  * `unknownTestGroup`: with `testByRangeStatus`, the group in which the records in unknown ranges are tested. `'separate'` (default): their own group. `'closest'`: with the native or the alien records, according to the highest of their bRacatus signals (records without signals, or with equal signals, stay in their own group; without alien reference regions the closest range is always the native one). `'native'` or `'alien'`: always with those records. `rangeResolver_status` does not change: the group used is given in the new column `rangeResolver_analysisGroup`, only present when the option is not `'separate'`. With `'closest'`, a warning at the start of `occTest()` explains what will be done, or why the option has no effect with the settings given.
  * `verboseRange`: `occTest()` now prints at the start a summary of how the ranges are treated with the settings given: source of the range status, records excluded because of their range, and whether the tests are performed together or separately. It is printed by default, also when `verbose = FALSE`. Use `verboseRange = FALSE` to hide it (the warning of `'closest'` is not affected).
  * `doRangeResolver`, `methodRangeResolver`, `refRegions`, `th.native`, `th.alien`, `th.signal.native`, `th.signal.alien`, `th.border.km`.
* `analysisSettings$countryStatusRange$excludeUnknownRanges` now uses the resolved status, so it also works when only `ntv.ctry` or only `inv.ctry` is given, and a record resolved by bRacatus is not excluded.
* `resolveNativeCtry` and `resolveAlienCtry` in `occTest()` are now active (they were forced to `FALSE`). The model of bRacatus needs native regions, so `resolveAlienCtry = TRUE` alone does not resolve any record.
* `set_testTypes()` has a new argument `rangeResolver`.

* Reference regions given by the user (`refRegions`) are more flexible: names are not case sensitive, `Presence` and `Alien` are optional, and bare geometries (`sfc`), terra and sp objects are accepted. Bare geometries were ignored by bRacatus, which made every record alien.
* Automatic retrieval of reference regions (`resolveNativeCtry`, `resolveAlienCtry`) is only available for plants. This is now stated in the documentation and in a message when the package is loaded. For other groups, give `ntv.ctry` / `inv.ctry` or reference regions, e.g. from IUCN range maps with `bRacatus::rangeMaps()` (see `?rangeResolver`).
* The vignette has a new example (Example 6) on native, alien and unknown ranges: ranges from countries, from WCVP (plants) or from the user's own polygons, how the bRacatus method decides, the position of the records in the comments, the thresholds, and the options of the workflow. Example 2 of the vignette and the README used old names of the settings blocks (`rangeAnalysis` instead of `countryStatusRange`, `humanAnalysis` instead of `humanDetection`), so the countries and the human influence threshold given there were ignored. The name of the column with the reported country was also misspelled.

## Country codes

* The default field of the countries layer is now `iso_a3_eh` instead of `iso_a3` (`analysisSettings$countryStatusRange$countryfield.shapefile`). In Natural Earth, `iso_a3` is `-99` for France and Norway (still the case in Natural Earth 5.1.2 and rnaturalearth 1.2.0), so records there never matched `ntv.ctry` / `inv.ctry` and were flagged by `wrongNTV` / `wrongINV`. **Results change for records in France and Norway.**
* `countryStatusRangeAnalysis()` without a countries layer always failed: the default field name (`ISO_A3`) does not exist in rnaturalearthdata, and the coordinate fields were not passed. It now works, uses `iso_a3_eh`, and no longer changes the user's `sf::sf_use_s2()` setting.

## bRacatus is an optional package

* The original bRacatus is no longer maintained and was archived on CRAN. The `bRacatus` method needs the maintained fork, which is only on GitHub: `remotes::install_github('pepbioalerts/bRacatus')`. It is listed in Suggests.
* Without bRacatus, `rangeResolver()` still resolves the status from the user countries; the bRacatus columns are `NA` and the comments say why.

# occTest 2.0.0

All code changes are marked in the sources with comments containing `(occTest 2.0)`.

## Testing

* New unit-test suite in `tests/testthat/` (testthat 3rd edition), which runs offline:
  * `test-filters.R`, `test-analysis-units.R`, `test-scores.R`, `test-settings.R`: unit tests for each function, using small inputs with known answers.
  * `test-occTest-toy.R`: runs the full workflow on a new **toy example** with known properties (`inst/ext/toy/`, built by `data-raw/make_toy.R`). Each record is designed to trigger a specific test. The expected results are in `tests/testthat/fixtures/toy_expected.csv`.
  * `test-occFilter.R`, `test-reTest.R`: filtering and user-added tests.
  * `test-regression-snapshot.R`: a snapshot of all toy results, so that any change in behaviour is detected (review with `testthat::snapshot_review()`).
  * `test-plot.R` and `test-network.R`: skipped on CRAN and when offline. `test-network.R` covers the default data downloaded at run time.
* The old tests (`test_occTest.R`, `test_occFilter.R`) needed internet. They are replaced by the files above.

## Running offline / CRAN policies

* `occTest()` no longer stops when there is no internet connection; it warns instead.
* `defaultSettings()`, `fullSettings()` and `minimalSettings()` no longer download the human influence raster when called (`ras.hii = NULL`). It is downloaded only when `humanDetection()` needs it.
* New optional settings to provide data instead of downloading it: `analysisSettings$humanDetection$urbanAreas` and `analysisSettings$centroidDetection$centroidData`. `landSurfacePol` already existed. New arguments `humanDetection(urbanAreas=)` and `centroidDetection(centroid.data=)`.
* Downloaded urban areas are cached in `tempdir()` and no longer written to `output.dir`. Previously they were written to the user's directory, e.g. the `spatialData/` folder.
* The coastal-reassignment csv is written only when the user asks to write outputs.
* All default downloads go through one internal helper, `.occTest_download()`, which:
  * uses the direct `raw.githubusercontent.com` URL;
  * downloads in binary mode (otherwise files were corrupted on Windows);
  * removes partial files when a download fails, and gives an informative error.
* `occTest()` and `countryStatusRangeAnalysis()` no longer change the user's `sf::sf_use_s2()` setting for the rest of the R session.

## Package and documentation

* Examples now run, offline where possible. `occTest()` has a runnable example on the toy data. Only `occSimpFilter()` and `centroid_assessment_BIEN()` keep `\dontrun{}`, because they download data from GitHub.
* DESCRIPTION:
  * removed packages that were not used (`tidyr`, `GNRS`, `rworldmap`, `cleangeo`, `assertthat`, `tidyverse`) and `parallelsugar`, which is not on CRAN;
  * `geosphere` moved to Imports, because the default workflow uses it;
  * the base packages `parallel` and `stats` are now declared;
  * the description now cites the paper.
  * requires R >= 4.1.0, since the code uses the native pipe `|>` (it declared R >= 3.5.0);
  * the maintainer email is now pep.serra.diaz@csic.es.
* With `doParallel = TRUE`, computations run sequentially on Windows (where forking is not available). On Linux and macOS, `mc.cores` is now respected.
* CITATION: added the occTest paper (Serra-Diaz et al. 2024, Global Ecology and Biogeography). Page ranges are now strings; they were computed as subtractions.
* Vignette: updated outdated text and removed a badge that pointed to another package.

## Bug fixes

* `occSimpFilter()` passed only the table settings to `occTest()`, so its minimal (faster) analysis settings were ignored.

* `humanDetection()`: the default human influence raster was downloaded and used even when the user provided one.
* `occTest()`: `methodHumanDetection` was never passed to `humanDetection()`, so `'all'` was always used.
* `countryStatusRangeAnalysis()`, `wrongCTRY`: the reported country was compared with the countries of *all* records instead of each record's own location.
* `geoEnvAccuracy()`, `percDiffCell`: it computed the proportion of the uncertainty area falling in the *same* cell, and therefore flagged precise records. It now computes the proportion falling in a *different* cell.
* `occTest()`, coastal reassignment: the table of moved points was always `NULL`, because it was read after the object had been overwritten.
* `centroidDetection()`, CoordinateCleaner method: `_value` added the centroid flag to itself instead of adding the capital flag and the centroid flag.
* `occTest()`: settings lists from older versions (e.g. `inst/ext/exSettings.rds`) without `filterAtlas` made the workflow crash. A missing `filterAtlas` now defaults to `FALSE`, as in `defaultSettings()`. A `landUseType` block is read as `landUse`.
* `occTest()`: `writeAllOutput = TRUE` now really overrides `write.simple.output` and `write.full.output`, as documented. The message "Output directory not specified" is now printed only when it is true.
* `.gimme.score()`: always returns a numeric score. It previously returned a logical vector for test types with a single method, e.g. `landUse_score`.
* `timeAccuracy()`: `noDateFormatKnown_test` is now logical, as every other `*_test` column.
* `fieldMetadata` (used by `occFilter()` and `show_tests()`): added the tests that `occTest()` outputs but that were not documented. These are `coordIssues_wrongHabitat` and `envOutliers` `jack`, `svm`, `rf`, `rfout`, `lof`. Until now `occFilter()` ignored them.
