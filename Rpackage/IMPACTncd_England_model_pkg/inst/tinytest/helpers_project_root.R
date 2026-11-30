# Shared tinytest helper: locate the model's SOURCE tree.
#
# Sourced by test files with source("helpers_project_root.R", local = TRUE).
# Defines functions only; it makes no assertions.
#
# Why this exists: test_package() runs the tests from the INSTALLED package, in
# <library>/IMPACTncdEngland/tinytest, which is outside any checkout. A test
# that needs the source tree (e.g. a source-level guard that greps src/ and R/)
# must therefore find it explicitly, and must SKIP -- visibly, with
# exit_file() -- when it genuinely is not there, rather than silently checking
# nothing or, worse, checking a different checkout.

# tt_project_root ----
#' The repository root of the IMPACTncd_Engl source tree, or NA
#'
#' Two sources, in order of how explicit they are:
#'   1. the environment variable IMPACTNCD_PROJECT_ROOT, for a caller that
#'      knows (e.g. IMPACTNCD_PROJECT_ROOT=/path/to/checkout Rscript ...);
#'   2. the directory tree above the working directory, which covers
#'      tinytest::run_test_file() from a source checkout, where the test sits at
#'      Rpackage/IMPACTncd_England_model_pkg/inst/tinytest and the root is four
#'      levels up.
#' $PWD is deliberately NOT consulted: it can point at a different checkout
#' from the one whose package is installed, and a source guard run against the
#' wrong tree would test the wrong code.
#'
#' A candidate counts only if the package's engine source,
#' Rpackage/IMPACTncd_England_model_pkg/src/IMPACTncd_sim.cpp, is under it, so a
#' stray directory of the same name cannot be mistaken for the root.
#'
#' @param max_up Integer. How many directory levels to walk up from getwd().
#' @return The normalised root path, or NA_character_ if none is found.
#' @keywords internal
#' @noRd
tt_project_root <- function(max_up = 10L) {
  anchor <- file.path("Rpackage", "IMPACTncd_England_model_pkg", "src",
                      "IMPACTncd_sim.cpp")
  ok <- function(d) {
    length(d) == 1L && !is.na(d) && nzchar(d) && file.exists(file.path(d, anchor))
  }
  env <- Sys.getenv("IMPACTNCD_PROJECT_ROOT", "")
  if (ok(env)) return(normalizePath(env))
  d <- normalizePath(getwd(), mustWork = FALSE)
  for (i in seq_len(max_up)) {
    if (ok(d)) return(d)
    parent <- dirname(d)
    if (identical(parent, d)) break
    d <- parent
  }
  NA_character_
}
