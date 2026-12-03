#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# verify_parf_deprivation_original.R
#
# End-to-end check, on the REAL model, of GitHub issue #12: under
# `parf_deprivation = "original"` (the default; the "Modelled" arm of
# scenarios/Ineq) EVERY dimd-keyed input must come from the simulant's
# ORIGINAL decile, so that a scenario rewriting dimd + qimd is exactly a
# scenario rewriting qimd alone; under "scenario" every one must come from
# the FORCED decile. Before the fix, under "original" only the PARF join
# (p0/m0) and initial prevalence did; the incidence / case-fatality
# calibration factors `clbfctr`, the directly looked-up rates, the
# dimd-stratified RRs and disease duration followed the forced decile. And
# the mortality calibration multiplier `mrtl_clbr` was looked up before the
# scenario, so under "scenario" it stayed at the original decile.
#
# Arms, on ONE shared synthetic population, acting from `sc_year` (default
# 2026, as scenarios/Ineq):
#   sc0                 the baseline.
#   qimd_only           qimd -> "5 least deprived", plus a fixed exposure
#                       change (BMI x 0.95 for the originally more deprived
#                       quintiles; a stand-in for regenerating the exposures
#                       from the target quintile, which Ineq does).
#   both_original       the same, and dimd -> "10 least deprived";
#                       parf_deprivation = "original".
#   both_scenario       the same function; parf_deprivation = "scenario".
#   dimd_only_original  dimd -> "10 least deprived" only; "original".
#
# Checks (exit status 0 only if all pass):
#   A. both_original == qimd_only in every row and column      (issue test 4)
#   B. dimd_only_original == sc0 in every row and column       (issue test 4,
#      the other way round: "original" neutralises a dimd rewrite)
#   C. both_scenario differs from both_original from sc_year on (positive
#      control: the dimd channel genuinely matters, so A/B are not vacuous)
#   D. qimd_only differs from sc0 from sc_year on (positive control: the
#      modelled channel acts under "original")
#   E. every moved row's incidence and case-fatality clbfctr equals the
#      calibration table at its ORIGINAL decile in both_original and at the
#      FORCED decile in both_scenario (issue test 2; CKutils::absorb_dt is
#      traced, so this run is single-core)
#   E2. the same for every moved row's mortality calibration multiplier
#      mrtl_clbr, against inputs/mortality/mrtl_clb.fst
#   F. no PARF table needed regenerating (pre-flight, before any simulation)
# With --compare-to=<label> it also compares this run's lifecourses with those
# of an earlier run of THIS script on the same synthpop (e.g. the pre-fix
# build, run with --lib), arm by arm:
#   G. every arm NOT listed in --changed is bit-identical between the two
#      builds (issue test 1: the fix is a no-op for them)
#   H. every arm listed in --changed differs between the two builds
# --changed defaults to the arms the whole fix changes relative to a build
# without it: both_original,both_scenario,dimd_only_original (so sc0 and
# qimd_only must be bit-identical). --compare-only skips the simulation and
# redoes only G/H on an existing output_<label>/.
# On a build WITHOUT the fix, A, B, the both_original half of E and the
# both_scenario half of E2 are expected to FAIL (issue test 3).
#
# Usage, from the repository root (or --root=<a model root>):
#   Rscript auxil/verify_parf_deprivation_original.R <label> \
#     --base-dir=<path> [--root=<model root>] [--lib=<R library>] \
#     [--n=20000] [--mc=1] [--sc-year=26] [--compare-to=<other label>]
#     [--changed=<arm,arm,...>] [--compare-only]
#   <label>         tags output_<label>/ and results_<label>/ under base-dir.
#   --base-dir      output root; synthpop/ in it is SHARED across labels.
#   --root          the model root to run from (default: the working dir).
#                   It must hold inputs/ and simulation/ with valid PARF/RR
#                   caches for the build being tested.
#   --lib           prepended to .libPaths() (e.g. a private build); default:
#                   the installed IMPACTncdEngland.
# Runtime: ~2-3 min per arm at n = 50 000, one core (measured 2026-12-02).
# ---------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
pos_args <- args[!startsWith(args, "--")]
opt <- function(name, default = NULL) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) sub(paste0("^--", name, "="), "", hit[[1L]]) else default
}
usage <- "Usage: Rscript auxil/verify_parf_deprivation_original.R <label> --base-dir=<path> [--root=] [--lib=] [--n=] [--mc=] [--sc-year=] [--compare-to=] [--changed=] [--compare-only]"
if (length(pos_args) != 1L || !grepl("^[A-Za-z0-9_-]+$", pos_args[[1L]])) {
  stop(usage, call. = FALSE)
}
LABEL    <- pos_args[[1L]]
BASE_DIR <- opt("base-dir")
if (is.null(BASE_DIR) || !startsWith(BASE_DIR, "/")) {
  stop("--base-dir=<absolute path> is required.\n", usage, call. = FALSE)
}
ROOT     <- normalizePath(opt("root", getwd()), mustWork = TRUE)
LIB      <- opt("lib")
N_SIM    <- as.integer(opt("n", "20000"))
MC       <- seq_len(as.integer(opt("mc", "1")))
SC_YEAR  <- as.integer(opt("sc-year", "26"))
CMP_TO   <- opt("compare-to")
CHANGED  <- strsplit(opt("changed", "both_original,both_scenario,dimd_only_original"),
                     ",", fixed = TRUE)[[1L]]
COMPARE_ONLY <- "--compare-only" %in% args
stopifnot(!is.na(N_SIM), N_SIM > 0L, !is.na(SC_YEAR), SC_YEAR < 100L)
if (COMPARE_ONLY && is.null(CMP_TO)) stop("--compare-only needs --compare-to.", call. = FALSE)

# One thread per library (BLAS/OpenMP read these at load time).
THREAD_VARS <- c(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
                 MKL_NUM_THREADS = "1", FLEXIBLAS_NUM_THREADS = "1")
if (!all(Sys.getenv(names(THREAD_VARS)) == THREAD_VARS)) {
  self_path <- sub("^--file=", "",
                   grep("^--file=", commandArgs(FALSE), value = TRUE))
  status <- system2(file.path(R.home("bin"), "Rscript"),
                    c(shQuote(self_path), shQuote(args)),
                    env = paste0(names(THREAD_VARS), "=", THREAD_VARS))
  quit(save = "no", status = status)
}

OUT_DIR <- file.path(BASE_DIR, paste0("output_", LABEL))
RES_DIR <- file.path(BASE_DIR, paste0("results_", LABEL))
SP_DIR  <- file.path(BASE_DIR, "synthpop")
if (normalizePath(BASE_DIR, mustWork = FALSE) == ROOT ||
    startsWith(ROOT, paste0(normalizePath(BASE_DIR, mustWork = FALSE), "/output_"))) {
  stop("--base-dir must not be the model root or contain it as an output dir.",
       call. = FALSE)
}
dir.create(RES_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(SP_DIR, recursive = TRUE, showWarnings = FALSE)
if (!COMPARE_ONLY && dir.exists(OUT_DIR)) unlink(OUT_DIR, recursive = TRUE)

if (!is.null(LIB)) .libPaths(c(normalizePath(LIB, mustWork = TRUE), .libPaths()))
suppressPackageStartupMessages({
  library(IMPACTncdEngland)
  library(gamlss.dist) # exposure quantile functions are resolved by name
  library(data.table)
  library(CKutils)
  library(yaml)
})
data.table::setDTthreads(threads = 1L, restore_after_fork = FALSE)
fst::threads_fst(nr_of_threads = 1L, reset_after_fork = FALSE)
arrow::set_cpu_count(1L)
invisible(runif(1)) # run_sim() saves and restores .Random.seed
PKG_PATH <- system.file(package = "IMPACTncdEngland")
HAS_FIX  <- exists("hold_original_dimd", envir = asNamespace("IMPACTncdEngland"),
                   inherits = FALSE)
cat("IMPACTncdEngland from:", PKG_PATH, "\nissue #12 fix present:", HAS_FIX, "\n")

setwd(ROOT) # the model resolves ./inputs and ./simulation against getwd()

# ---- PASS/FAIL reporter
ok <- TRUE
check_log <- character()
say <- function(pass, msg) {
  line <- sprintf("[%s] %s", if (isTRUE(pass)) " OK " else "FAIL", msg)
  cat(line, "\n")
  check_log <<- c(check_log, line)
  if (!isTRUE(pass)) ok <<- FALSE
}

ARM_NAMES <- c("qimd_only", "both_original", "both_scenario", "dimd_only_original")
if (!COMPARE_ONLY) {
# ---- design: stock design + overrides that do not enter the PARF checksum
design <- yaml::read_yaml(file.path(ROOT, "inputs", "sim_design.yaml"))
DESIGN_OVERRIDES <- list(
  n = N_SIM, num_chunks = 1L, clusternumber = 1L, clusternumber_export = 1L,
  logs = FALSE, export_xps = FALSE,
  output_dir = OUT_DIR, synthpop_dir = SP_DIR
)
stopifnot(!any(names(DESIGN_OVERRIDES) %in% c(
  "init_year_long", "sim_horizon_max", "ageL", "ageH",
  "apply_RR_to_mrtl2", "model_trends_in_residual_incd"
)))
design[names(DESIGN_OVERRIDES)] <- DESIGN_OVERRIDES
design_path <- file.path(RES_DIR, "sim_design.yaml")
yaml::write_yaml(design, design_path)
stopifnot(identical(yaml::read_yaml(design_path), design))

IMPACTncd <- Simulation$new(design_path)
stopifnot(SC_YEAR > IMPACTncd$design$sim_prm$init_year)

# ---- F. pre-flight: refuse to start if a PARF table would be regenerated
pf <- rbindlist(lapply(IMPACTncd$design$diseases, function(d) {
  priv <- d$.__enclos_env__$private
  type <- d$meta$incidence$type
  needs <- !(is.numeric(type) && type < 2L) && length(priv$rr) > 0L
  fn <- d$get_parf_filename()
  data.table(disease = d$name, needs_parf = needs,
             exists = dir.exists(fn) || file.exists(fn),
             registry_valid = if (needs) isTRUE(priv$check_disease_registry_valid(TRUE))
                              else NA)
}))
fwrite(pf, file.path(RES_DIR, "parf_preflight.csv"))
bad <- pf[needs_parf == TRUE & !(exists & registry_valid)]
say(nrow(bad) == 0L, sprintf("F. %d cached PARF tables found and valid%s",
                             pf[needs_parf == TRUE, .N],
                             if (nrow(bad)) paste0(" -- missing: ", paste(bad$disease, collapse = ", ")) else ""))
if (nrow(bad)) quit(save = "no", status = 1L)

# ---- E. trace the calibration join -----------------------------------------
TARGET_D <- "10 least deprived"
TARGET_Q <- "5 least deprived"
CAP <- new.env()
CAP$scn <- NA_character_
CAP$rows <- list()
CAP$clbr <- list()
# mrtl_clbr as run_sim() looks it up: by (year, age, sex, dimd), 1 if absent
MRTL_CLB <- fst::read_fst(file.path(ROOT, "inputs", "mortality", "mrtl_clb.fst"),
                          as.data.table = TRUE)
CLB_LK <- setNames(MRTL_CLB$mrtl_clbr,
                   paste(MRTL_CLB$year, MRTL_CLB$age, MRTL_CLB$sex, MRTL_CLB$dimd))
clb_at <- function(year, age, sex, dimd) {
  v <- unname(CLB_LK[paste(year, age, sex, dimd)])
  v[is.na(v)] <- 1
  v
}
.v12_exit <- function(dt_x, dt_i) {
  if (!all(c("clbfctr", "dimd_orig") %in% names(dt_x))) return(invisible())
  calls <- sys.calls()
  meth <- NA_character_
  for (i in rev(seq_along(calls))) {
    f <- calls[[i]][[1L]]
    if (is.call(f) && identical(f[[1L]], as.name("$")) &&
        as.character(f[[3L]]) %in% c("set_incd_prb", "set_mrtl_prb")) {
      meth <- as.character(f[[3L]])
      dis <- get("self", envir = sys.frames()[[i]])$name
      break
    }
  }
  if (is.na(meth)) return(invisible())
  idx <- which(dt_x$year >= SC_YEAR & as.character(dt_x$dimd_orig) != TARGET_D)
  if (!length(idx)) return(invisible())
  # E2: mrtl_clbr on the moved rows, once per arm (it is the same column for
  # every disease)
  if (meth == "set_mrtl_prb" && "mrtl_clbr" %in% names(dt_x) &&
      is.null(CAP$clbr[[CAP$scn]])) {
    g <- dt_x$mrtl_clbr[idx]
    o <- clb_at(dt_x$year[idx], dt_x$age[idx], dt_x$sex[idx], dt_x$dimd_orig[idx])
    t <- clb_at(dt_x$year[idx], dt_x$age[idx], dt_x$sex[idx], TARGET_D)
    CAP$clbr[[CAP$scn]] <- data.table(
      scenario = CAP$scn, moved_rows = length(idx),
      max_diff_vs_original = max(abs(g - o)),
      max_diff_vs_forced = max(abs(g - t)),
      rows_where_deciles_differ = sum(abs(o - t) > 1e-12)
    )
  }
  lk <- setNames(dt_i$clbfctr, paste(dt_i$dimd, dt_i$sex))
  got <- dt_x$clbfctr[idx]
  at_o <- unname(lk[paste(dt_x$dimd_orig[idx], dt_x$sex[idx])])
  at_t <- unname(lk[paste(TARGET_D, dt_x$sex[idx])])
  CAP$rows[[length(CAP$rows) + 1L]] <- data.table(
    scenario = CAP$scn, disease = dis, method = meth, moved_rows = length(idx),
    max_diff_vs_original = max(abs(got - at_o), na.rm = TRUE),
    max_diff_vs_forced = max(abs(got - at_t), na.rm = TRUE),
    table_varies = any(abs(at_o - at_t) > 1e-12, na.rm = TRUE)
  )
  invisible()
}
trace("absorb_dt", where = asNamespace("IMPACTncdEngland"), print = FALSE,
      exit = quote(if ("clbfctr" %in% names(dt_i)) .v12_exit(dt_x, dt_i)))
stopifnot(inherits(get("absorb_dt", envir = asNamespace("IMPACTncdEngland")),
                   "functionWithTrace"))

# ---- the arms ---------------------------------------------------------------
mk_scn <- function(move_dimd, move_qimd, change_xps) {
  eval(bquote(function(sp) {
    sc_year <- .(SC_YEAR)
    pop <- sp$pop
    idx <- which(pop[["year"]] >= sc_year)
    # the exposure change is keyed on the ORIGINAL quintile, read before any
    # rewrite, so it is the same in every arm that applies it
    if (.(change_xps)) {
      chg <- idx[as.character(pop[["qimd"]][idx]) != .(TARGET_Q)]
      data.table::set(pop, chg, "bmi_curr_xps", pop[["bmi_curr_xps"]][chg] * 0.95)
    }
    # force a level, keeping the column's type (factor levels preserved)
    force_to <- function(col, lvl) {
      old <- pop[[col]]
      if (is.factor(old)) {
        if (!lvl %in% levels(old)) stop("'", lvl, "' is not a level of ", col)
        new <- factor(rep(lvl, length(idx)), levels = levels(old))
      } else {
        new <- rep(lvl, length(idx))
      }
      data.table::set(pop, idx, col, new)
    }
    if (.(move_qimd)) force_to("qimd", .(TARGET_Q))
    if (.(move_dimd)) force_to("dimd", .(TARGET_D))
    invisible(NULL)
  }))
}
ARMS <- list(
  qimd_only          = list(fn = mk_scn(FALSE, TRUE, TRUE),  pd = "original"),
  both_original      = list(fn = mk_scn(TRUE,  TRUE, TRUE),  pd = "original"),
  both_scenario      = list(fn = mk_scn(TRUE,  TRUE, TRUE),  pd = "scenario"),
  dimd_only_original = list(fn = mk_scn(TRUE,  FALSE, FALSE), pd = "original")
)
timings <- list()
timed_run <- function(scn) {
  CAP$scn <- scn
  t0 <- Sys.time()
  IMPACTncd$run(MC, multicore = FALSE, scn)
  timings[[scn]] <<- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  cat(sprintf("%s done in %.1f min\n", scn, timings[[scn]]))
}
timed_run("sc0") # every other arm copies its population weights from sc0
for (scn in names(ARMS)) {
  IMPACTncd$update_primary_prevention_scn(ARMS[[scn]]$fn,
                                          parf_deprivation = ARMS[[scn]]$pd)
  stopifnot(identical(IMPACTncd$get_parf_deprivation(), ARMS[[scn]]$pd))
  timed_run(scn)
}
untrace("absorb_dt", where = asNamespace("IMPACTncdEngland"))
stopifnot(identical(names(ARMS), ARM_NAMES))
fwrite(data.table(arm = names(timings), minutes = unlist(timings)),
       file.path(RES_DIR, "timings.csv"))
} # end if (!COMPARE_ONLY)

# ---- lifecourse comparison ------------------------------------------------------
read_lc <- function(out_dir, scn, mc) {
  d <- file.path(out_dir, "lifecourse", paste0("mc=", mc), paste0("scenario=", scn))
  f <- list.files(d, pattern = "\\.parquet$", recursive = TRUE, full.names = TRUE)
  if (!length(f)) stop("No lifecourse for ", scn, " mc ", mc, " under ", out_dir)
  dt <- rbindlist(lapply(f, function(x) as.data.table(arrow::read_parquet(x))))
  setkey(dt, pid, year)
  dt
}
OUTCOME <- "_prvl$|_dgns$|^all_cause_mrtl$|^cms"
neq <- function(a, b) {
  if (is.factor(a) || is.factor(b)) { a <- as.character(a); b <- as.character(b) }
  xor(is.na(a), is.na(b)) | (!is.na(a) & !is.na(b) & a != b)
}
cmp_lc <- function(x, y) {
  k <- c("pid", "year")
  only_x <- nrow(x[!y, on = k])
  only_y <- nrow(y[!x, on = k])
  m <- merge(x, y, by = k, suffixes = c(".x", ".y"))
  cols <- setdiff(intersect(names(x), names(y)), c(k, "mc", "scenario"))
  per_col <- vapply(cols, function(cc) sum(neq(m[[paste0(cc, ".x")]],
                                               m[[paste0(cc, ".y")]])), integer(1))
  post <- m$year >= SC_YEAR
  out_cols <- grep(OUTCOME, cols, value = TRUE)
  out_post <- Reduce(`|`, lapply(out_cols, function(cc)
    neq(m[[paste0(cc, ".x")]], m[[paste0(cc, ".y")]])), FALSE)
  list(only_x = only_x, only_y = only_y, cols_differ = names(per_col)[per_col > 0L],
       identical = only_x == 0L && only_y == 0L && all(per_col == 0L) &&
         setequal(names(x), names(y)),
       outcome_rows_post = sum(out_post & post), rows_post = sum(post))
}
fmt_cols <- function(r) if (length(r$cols_differ))
  paste0(" -- differing: ", paste(head(r$cols_differ, 8L), collapse = ", "),
         if (length(r$cols_differ) > 8L) ", ..." else "") else ""

if (!COMPARE_ONLY) {
for (mc_ in MC) {
  lc <- lapply(c(sc0 = "sc0", setNames(names(ARMS), names(ARMS))),
               function(s) read_lc(OUT_DIR, s, mc_))
  r <- cmp_lc(lc$both_original, lc$qimd_only)
  say(r$identical, sprintf(
    "A. both_original == qimd_only in every row and column (mc %d): %d+%d unmatched rows%s",
    mc_, r$only_x, r$only_y, fmt_cols(r)))
  r <- cmp_lc(lc$dimd_only_original, lc$sc0)
  say(r$identical, sprintf(
    "B. dimd_only_original == sc0 in every row and column (mc %d): %d+%d unmatched rows%s",
    mc_, r$only_x, r$only_y, fmt_cols(r)))
  r <- cmp_lc(lc$both_scenario, lc$both_original)
  say(r$outcome_rows_post > 0L || r$only_x > 0L || r$only_y > 0L, sprintf(
    "C. both_scenario differs from both_original from %d (mc %d): outcomes differ in %d of %d rows, %d+%d unmatched",
    2000L + SC_YEAR, mc_, r$outcome_rows_post, r$rows_post, r$only_x, r$only_y))
  r <- cmp_lc(lc$qimd_only, lc$sc0)
  say(r$outcome_rows_post > 0L || r$only_x > 0L || r$only_y > 0L, sprintf(
    "D. qimd_only differs from sc0 from %d (mc %d): outcomes differ in %d of %d rows, %d+%d unmatched",
    2000L + SC_YEAR, mc_, r$outcome_rows_post, r$rows_post, r$only_x, r$only_y))
}

# ---- E. clbfctr on moved rows
e <- rbindlist(CAP$rows)
fwrite(e, file.path(RES_DIR, "clbfctr_moved_rows.csv"))
for (scn in c("both_original", "both_scenario")) {
  for (m in c("set_incd_prb", "set_mrtl_prb")) {
    s <- e[scenario == scn & method == m]
    want <- if (scn == "both_original") "max_diff_vs_original" else "max_diff_vs_forced"
    say(nrow(s) > 0L && all(s[[want]] == 0) && any(s$table_varies), sprintf(
      "E. %s, %s: moved rows' clbfctr == table at the %s decile in %d of %d tables (tables varying by decile: %d)",
      scn, m, if (scn == "both_original") "ORIGINAL" else "FORCED",
      sum(s[[want]] == 0), nrow(s), sum(s$table_varies)))
  }
}

# ---- E2. mrtl_clbr on moved rows
e2 <- rbindlist(CAP$clbr)
fwrite(e2, file.path(RES_DIR, "mrtl_clbr_moved_rows.csv"))
for (scn in c("both_original", "both_scenario")) {
  s2 <- e2[scenario == scn]
  want <- if (scn == "both_original") "max_diff_vs_original" else "max_diff_vs_forced"
  say(nrow(s2) == 1L && s2[[want]] == 0 && s2$rows_where_deciles_differ > 0L, sprintf(
    "E2. %s: moved rows' mrtl_clbr == mrtl_clb.fst at the %s decile (max |diff| %s over %s rows; the deciles' values differ in %s of them)",
    scn, if (scn == "both_original") "ORIGINAL" else "FORCED",
    if (nrow(s2)) format(s2[[want]], digits = 3) else "NA",
    if (nrow(s2)) s2$moved_rows else "0",
    if (nrow(s2)) s2$rows_where_deciles_differ else "0"))
}
} # end if (!COMPARE_ONLY)

# ---- G/H. against another build, arm by arm
if (!is.null(CMP_TO)) {
  other <- file.path(BASE_DIR, paste0("output_", CMP_TO))
  stopifnot(all(CHANGED %in% ARM_NAMES))
  for (mc_ in MC) {
    for (scn in c("sc0", ARM_NAMES)) {
      r <- cmp_lc(read_lc(OUT_DIR, scn, mc_), read_lc(other, scn, mc_))
      if (scn %in% CHANGED) {
        say(!r$identical && (r$outcome_rows_post > 0L || r$only_x + r$only_y > 0L),
            sprintf("H. %-18s differs from label '%s' (mc %d): outcomes differ in %d of %d rows from %d, %d+%d unmatched",
                    scn, CMP_TO, mc_, r$outcome_rows_post, r$rows_post,
                    2000L + SC_YEAR, r$only_x, r$only_y))
      } else {
        say(r$identical, sprintf("G. %-18s bit-identical to label '%s' (mc %d)%s",
                                 scn, CMP_TO, mc_, fmt_cols(r)))
      }
    }
  }
}

writeLines(c(
  paste("package:", PKG_PATH, "| issue #12 fix present:", HAS_FIX),
  paste("root:", ROOT, "| n:", N_SIM, "| mc:", paste(MC, collapse = ","),
        "| sc_year:", 2000L + SC_YEAR),
  check_log,
  if (ok) "ALL CHECKS PASSED" else "*** SOME CHECKS FAILED ***"
), file.path(RES_DIR, if (COMPARE_ONLY) paste0("checks_vs_", CMP_TO, ".txt") else "checks.txt"))
cat(sprintf("\n%s\n", if (ok) "ALL CHECKS PASSED" else "*** SOME CHECKS FAILED ***"))
quit(save = "no", status = if (ok) 0L else 1L)
