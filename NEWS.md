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
