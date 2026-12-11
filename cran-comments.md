## Resubmission of an archived package

occTest was archived on 2023-04-03 ("issues were not corrected in time").
This version (2.0.0) addresses the problems that led to the archival and
follows the CRAN policies:

* Tests and examples do not use the internet. The tests run on a small
  synthetic dataset shipped with the package (inst/ext/toy). Tests that need
  internet are skipped on CRAN (`skip_on_cran()`, `skip_if_offline()`).
* Nothing is written outside `tempdir()`.
* The user's `sf::sf_use_s2()` setting is restored after use.
* Downloads of the default spatial data happen only when needed. If they
  fail, the partial file is removed and an informative error is given.
* Suggested packages that are not on CRAN were removed, and unused Imports
  were dropped.
* `\dontrun{}` is kept only for the examples of `occSimpFilter()` and
  `centroid_assessment_BIEN()`, which download several MB of data from
  GitHub. All other examples run, offline (`\donttest{}` is used for the two
  slower ones).

The package implements the method described in Serra-Diaz et al. (2024)
<doi:10.1111/geb.13847>.

## Maintainer email change

The maintainer is the same person (Josep M Serra-Diaz). The email changed from
pep.agroparistech@gmail.com to pep.serra.diaz@csic.es because of a change of
institution. I can confirm the change from the previous address if needed.

## R CMD check results

0 errors | 0 warnings | 1 note

* New submission (the package was previously archived), with a new maintainer
  email (see above).

## Test environments

* local macOS, R release
* win-builder (R-devel)
* mac-builder (R release)
