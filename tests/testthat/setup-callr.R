# tt_evaluate() runs targets in a child R process by default (callr::r), and
# that process loads brmDE from the library, not from this source tree. Under
# devtools::test() the library copy can be older than the code being tested, so
# install this tree into a temporary library and put it first on the library
# path, which callr::r and crew workers inherit. Under R CMD check the package
# under test is already the installed one, so nothing is done.
local({
  if (!"brmDE" %in% loadedNamespaces() ||
      !requireNamespace("pkgload", quietly = TRUE) ||
      !pkgload::is_dev_package("brmDE")) {
    return(invisible())
  }
  source_dir <- pkgload::pkg_path(testthat::test_path())
  lib <- file.path(tempdir(), "brmde-test-lib")
  dir.create(lib, showWarnings = FALSE)
  status <- system2(
    file.path(R.home("bin"), "R"),
    c("CMD", "INSTALL", "--no-docs", "--no-multiarch", "--no-test-load",
      "-l", shQuote(lib), shQuote(source_dir)),
    stdout = FALSE, stderr = FALSE
  )
  if (status != 0L) {
    warning("Could not install brmDE for child processes; they use the library copy.")
    return(invisible())
  }
  old <- .libPaths()
  .libPaths(c(lib, old))
  withr::defer(.libPaths(old), testthat::teardown_env())
})
