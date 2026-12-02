# Tests for Simulation$zenodo_resync_simulation()'s choice of which archives to
# replace (2026-12-02).
#
# create_input_archives() names a directory WITHOUT subfolders after the
# directory itself (simulation/rr -> rr.zip) and a directory WITH subfolders
# <dir>_<prefix>.zip (simulation/parf -> parf_PARF_af.zip). The re-sync used to
# select the imported old archives with "^(<dirs>)_", which never matches
# rr.zip: re-syncing "rr" left the old rr.zip in the draft, the upload of the
# regenerated rr.zip was skipped (upload_archives() skips names already
# present) and the publish gate stopped with a half-made draft. The helper
# .sim_archive_regex() matches both forms.
#
# Part 1 tests the helper; part 2 runs the REAL method body against a fake
# Zenodo manager that mimics the v1.0.2 record (68 input archives + rr.zip + 22
# parf_ archives) and the skip-if-present upload rule. No network, no files
# outside tempdir().

rx <- IMPACTncdEngland:::.sim_archive_regex

# ---- Part 1: the archive-name regex ------------------------------------------
expect_true(grepl(rx("rr"), "rr.zip"), info = "directory without subfolders: <dir>.zip")
expect_true(grepl(rx("parf"), "parf_PARF_af.zip"), info = "grouped archive: <dir>_<prefix>.zip")
expect_true(grepl(rx("parf"), "parf_PARF_colorectal_ca.zip"), info = "prefix may contain underscores")
expect_true(all(grepl(rx(c("parf", "rr")), c("rr.zip", "parf_PARF_t2dm.zip"))), info = "several directories")
expect_false(grepl(rx("rr"), "RR.zip"), info = "case-sensitive: the input archive RR.zip is not rr")
expect_false(grepl(rx("rr"), "rrx.zip"), info = "no partial directory names")
expect_false(grepl(rx("rr"), "rr_old.tar"), info = ".zip only")
expect_false(grepl(rx("rr"), "exposure_distributions_rr.zip"), info = "anchored at the start")
expect_false(grepl(rx("parf"), "root.zip"), info = "other archives untouched")
expect_false(grepl(rx("parf"), "parf.zip.bak"), info = "anchored at the end")
expect_true(grepl(rx("a.b"), "a.b.zip") && !grepl(rx("a.b"), "aXb.zip"), info = "metacharacters are literal")
expect_error(rx(character(0)), info = "empty directories refused")
expect_error(rx(c("rr", NA)), info = "NA refused")
expect_error(rx(""), info = "empty string refused")
# The pre-2026-12-02 pattern, kept here as the documented failure: it misses rr.zip.
old_pat <- paste0("^(", paste(c("parf", "rr"), collapse = "|"), ")_")
expect_false(grepl(old_pat, "rr.zip"), info = "control: the old pattern indeed missed rr.zip")

# ---- Part 2: the method against a fake manager --------------------------------
inputs <- c(sprintf("exposure_distributions_x%02d.zip", 1:60), sprintf("disease_burden_y%02d.zip", 1:7), "root.zip")
parf <- sprintf("parf_PARF_d%02d.zip", 1:22)
tmp <- tempfile("resync_test_"); dir.create(tmp)

make_fake_mgr <- function(new_archives) {
  m <- new.env()
  m$remote <- character(0); m$deleted <- character(0); m$uploaded <- character(0); m$skipped <- character(0)
  m$create_new_version <- function(version, delete_previous_files = TRUE) invisible(NULL)
  m$import_previous_files <- function() { m$remote <- c(inputs, "rr.zip", parf); invisible(NULL) }
  m$create_input_archives <- function(...) {
    paths <- file.path(tmp, new_archives)
    for (p in paths) writeLines("regenerated", p)
    data.table::data.table(archive_path = paths)
  }
  m$list_remote_files <- function(...) data.table::data.table(filename = m$remote)
  m$delete_draft_files <- function(names) { m$deleted <- c(m$deleted, names); m$remote <- setdiff(m$remote, names) }
  m$upload_archives <- function(paths) {      # like the real one: skip a name already present
    for (p in paths) {
      b <- basename(p)
      if (b %in% m$remote) m$skipped <- c(m$skipped, b) else { m$uploaded <- c(m$uploaded, b); m$remote <- c(m$remote, b) }
    }
  }
  m
}
run_resync <- function(mgr, directories) {
  f <- Simulation$public_methods$zenodo_resync_simulation
  published <- FALSE
  fake_self <- list(design = list(sim_prm = list(logs = FALSE, clusternumber = 1L)),
                    zenodo_publish = function() published <<- TRUE)
  fake_private <- list(zenodo_manager = mgr, assert_wd = function(...) invisible(TRUE))
  environment(f) <- list2env(list(self = fake_self, private = fake_private),
                             parent = asNamespace("IMPACTncdEngland"))
  res <- tryCatch({ f("9.9.9", directories = directories, publish = TRUE); "ok" },
                  error = function(e) conditionMessage(e))
  list(result = res, published = published)
}

# parf + rr: both kinds of archive replaced, published
m <- make_fake_mgr(c(parf, "rr.zip"))
r <- run_resync(m, c("parf", "rr"))
expect_equal(r$result, "ok", info = "parf+rr re-sync completes")
expect_true(r$published, info = "and publishes (publish = TRUE) after the gate")
expect_true("rr.zip" %in% m$deleted, info = "the imported old rr.zip is deleted")
expect_true(all(parf %in% m$deleted), info = "every imported parf_ archive is deleted")
expect_false(any(inputs %in% m$deleted), info = "no input archive is deleted")
expect_equal(sort(m$uploaded), sort(c(parf, "rr.zip")), info = "all 23 regenerated archives uploaded")
expect_equal(length(m$skipped), 0L, info = "nothing skipped")
expect_equal(sort(m$remote), sort(c(inputs, parf, "rr.zip")), info = "final draft = inputs + regenerated archives")

# parf only (the v1.0.1 / v1.0.2 case): rr.zip is carried over untouched
m <- make_fake_mgr(parf)
r <- run_resync(m, "parf")
expect_equal(r$result, "ok", info = "parf-only re-sync completes")
expect_false("rr.zip" %in% m$deleted, info = "parf-only re-sync leaves rr.zip alone")
expect_equal(sort(m$uploaded), sort(parf), info = "parf-only uploads the 22 parf_ archives")

# rr only
m <- make_fake_mgr("rr.zip")
r <- run_resync(m, "rr")
expect_equal(r$result, "ok", info = "rr-only re-sync completes")
expect_equal(m$deleted, "rr.zip", info = "rr-only deletes exactly rr.zip")
expect_equal(m$uploaded, "rr.zip", info = "rr-only uploads rr.zip")

unlink(tmp, recursive = TRUE)
