# Which deprivation decile drives the NON-MODELLED channel of a
# deprivation-change scenario (`parf_deprivation`).
#
# BACKGROUND
# ----------
# The model keys the two halves of the deprivation gradient on different
# variables. `qimd` keys every exposure-distribution table and the smoking
# sub-model: the MODELLED channel. `dimd` keys everything NON-MODELLED: the
# cached PARF table joined by `Disease$gen_parf()` (p0 = mu * (1 - parf),
# m0 = mu_mrtl * (1 - parf_mrtl), `mu` the OBSERVED decile-specific rate),
# initial prevalence, the observed incidence / case-fatality rates looked up in
# set_incd_prb() / set_mrtl_prb(), the per-decile calibration factors
# `clbfctr` both of them join, the dimd-stratified disease-on-disease RRs and
# stochastic disease duration in simcpp.
#
#   update_primary_prevention_scn(fn, parf_deprivation = "original")  # default
#   update_primary_prevention_scn(fn, parf_deprivation = "scenario")
#
# "original" must keep the non-modelled gradient where it was, i.e. every one
# of those consumers must see the simulant's pre-scenario decile.
#
# Two bugs this file pins:
#  * adbf762 (2026-04-28) moved gen_parf() after the scenario, so a scenario
#    that rewrote `dimd` handed every simulant the target decile's p0/m0 by call
#    order alone (fixed 2026-09-02 with a temporary swap around gen_parf +
#    set_init_prvl).
#  * GitHub issue #12 (fixed 2026-12-02): that swap stopped short. The
#    calibration factors, the directly looked-up rates, the RRs and disease
#    duration still followed the forced decile, so "original" paired the
#    original decile's p0 with the target decile's clbfctr -- the calibrated
#    background of neither. `run_sim()` now calls hold_original_dimd() once,
#    straight after the primary-prevention scenario, and the original decile
#    stays in `dimd` for the rest of the simulation.
#  * The other way round (same fix): the mortality calibration multiplier
#    `mrtl_clbr` (inputs/mortality/mrtl_clb.fst, keyed by dimd) was looked up
#    BEFORE the primary-prevention scenario, so even "scenario" kept the
#    original decile's value. It is now looked up right after the hold.
#  * Under "scenario", set_init_prvl() counted and reallocated the initial
#    prevalent cases of entrants within strata keyed on the FORCED dimd, so
#    movers shared the strata of the simulants already in that decile and drew
#    cases away from them (found on the Ineq arms, 2026-12-03). The allocation
#    strata now include the pre-scenario decile when a decile was forced
#    (init_prvl_alloc_strata(); section 5).

library(tinytest)
library(IMPACTncdEngland)
library(data.table)

hold <- IMPACTncdEngland:::hold_original_dimd

DIMD_LV <- c("1 most deprived", as.character(2:9), "10 least deprived")
QIMD_LV <- c("1 most deprived", as.character(2:4), "5 least deprived")
TARGET  <- "10 least deprived"

mk_pop <- function(scenario_dimd = NULL) {
  d <- data.table(
    pid = 1:10,
    dimd = factor(DIMD_LV, levels = DIMD_LV),
    age = 60L,
    sex = "men"
  )
  d[, dimd_orig := dimd]                    # snapshotted in run_sim()
  if (!is.null(scenario_dimd)) {
    set(d, NULL, "dimd", factor(scenario_dimd, levels = DIMD_LV))
  }
  d[]
}

# ===========================================================================
# 1. hold_original_dimd(): the reset, and its exact no-op conditions
# ===========================================================================
p <- mk_pop(TARGET)
n <- hold(p, "original")
expect_equal(as.character(p$dimd), DIMD_LV,
             info = "under 'original' every row gets its pre-scenario decile back")
expect_identical(p$dimd, p$dimd_orig,
                 info = "...bit for bit, class and levels included")
expect_equal(n, 9L,
             info = "it reports the rows it reset (decile 10 was already 10)")
expect_equal(names(p), c("pid", "dimd", "age", "sex", "dimd_orig"),
             info = "no scratch column is left behind")

# The reset is a COPY: a later in-place edit of dimd (a secondary-prevention
# scenario may do that) must not reach the snapshot the outputs are restored
# from.
set(p, 1L, "dimd", factor(TARGET, levels = DIMD_LV))
expect_equal(as.character(p$dimd_orig), DIMD_LV,
             info = "dimd and dimd_orig do not share memory after the reset")

# "scenario" leaves the forced decile in place: the opt-in for moving the
# non-modelled gradient too.
p <- mk_pop(TARGET)
expect_equal(hold(p, "scenario"), 0L)
expect_equal(as.character(p$dimd), rep(TARGET, 10L),
             info = "under 'scenario' the forced decile drives the simulation")

# A scenario that never touched dimd must be bit-for-bit unaffected: this is
# what makes the default safe for every other scenario in the repo.
p <- mk_pop()
addr <- address(p$dimd)
expect_equal(hold(p, "original"), 0L, info = "dimd == dimd_orig: nothing to do")
expect_identical(address(p$dimd), addr,
                 info = "the column is not even re-assigned")

# Partial rewrites (the `_future` scenarios change dimd only from sc_year on).
p <- mk_pop()
p[pid > 5L, dimd := factor(TARGET, levels = DIMD_LV)]
expect_equal(hold(p, "original"), 4L,
             info = "rows 6-9 were moved (row 10 already was decile 10)")
expect_equal(as.character(p$dimd), DIMD_LV, info = "fully reverted, row by row")

# A scenario that changed the column's class is reverted to the original class.
p <- mk_pop()
set(p, NULL, "dimd", rep(TARGET, 10L))
hold(p, "original")
expect_true(is.factor(p$dimd) && identical(levels(p$dimd), DIMD_LV),
            info = "a character dimd is replaced by the original factor")

# Errors rather than silent fall-through.
p <- mk_pop(TARGET)[, dimd_orig := NULL]
expect_error(hold(p, "original"), pattern = "dimd_orig",
             info = "'original' without the snapshot cannot be honoured")
expect_equal(hold(p, "scenario"), 0L,
             info = "'scenario' needs no snapshot")
for (bad in list("sceanrio", NA_character_, c("original", "scenario"), TRUE)) {
  expect_error(hold(mk_pop(TARGET), bad), pattern = "parf_deprivation",
               info = paste("rejects", deparse(bad)))
}

# ===========================================================================
# 2. Meaningfulness: what every dimd-keyed join returns after the hold
# ===========================================================================
# Replays, on a small fixture, the three kinds of dimd-keyed join the model
# makes after the scenario, with the model's own join helpers:
#   (a) gen_parf():      private$parf <- tt[sp$pop, on = .NATURAL, ..colnam]
#   (b) set_incd_prb():  clbfctr table on init_year rows, keyby (dimd, sex),
#                        then absorb_dt(sp$pop, tbl) onto every row
#   (c) direct rates:    mu / mu1 / mu2 looked up by the current dimd
# Without this section the tests above would pass on a helper that reset a
# column nothing reads.
INIT <- 13L
SC   <- 26L
mk_life <- function() {
  d <- CJ(pid = 1:10, year = c(INIT, SC))
  d[, `:=`(
    dimd = factor(DIMD_LV[pid], levels = DIMD_LV),
    sex  = "men",
    disease_prvl = 0L
  )]
  d[, dimd_orig := dimd]
  setkey(d, pid, year)
  d[]
}
# A PARF/rates fixture with the shape measured for asthma (issue #12): p0 is
# LOWER where the disease is more common, because the self-dependence term
# inflates the PARF there, and clbfctr compensates.
mu_by_d   <- seq(0.0145, 0.0122, length.out = 10L)  # observed incidence
p0_by_d   <- seq(0.0027, 0.0033, length.out = 10L)  # background, PARF-adjusted
parf_tbl  <- data.table(dimd = factor(DIMD_LV, levels = DIMD_LV), sex = "men",
                        p0 = p0_by_d)
rate_tbl  <- data.table(dimd = factor(DIMD_LV, levels = DIMD_LV), sex = "men",
                        mu = mu_by_d)

replay <- function(pop) {
  colnam <- setdiff(names(parf_tbl), names(pop))
  p0 <- parf_tbl[pop[, .(dimd, sex)], on = .NATURAL, ..colnam]$p0    # (a)
  mu <- rate_tbl[pop, on = .(dimd, sex), x.mu]                       # (c)
  # (b), exactly as set_incd_prb(): rp = p0 * RR (RR = 1 here) and the factor
  # computed among the disease-free at init_year, keyed by (dimd, sex)
  pop[, `:=`(mu = mu, rp = p0)]
  tbl <- pop[year == INIT & disease_prvl == 0L,
             .(clbfctr = sum(mu) / sum(rp)), keyby = .(dimd, sex)]
  CKutils::absorb_dt(pop, tbl)
  out <- data.table(pid = pop$pid, year = pop$year, p0 = p0, mu = mu,
                    clbfctr = pop$clbfctr)
  pop[, c("mu", "rp", "clbfctr") := NULL]
  out
}

move <- function(pop, cols = c("dimd", "qimd")) {
  if ("dimd" %in% cols) {
    pop[year >= SC, dimd := factor(TARGET, levels = DIMD_LV)]
  }
  if ("qimd" %in% cols && "qimd" %in% names(pop)) {
    pop[year >= SC, qimd := factor("5 least deprived", levels = QIMD_LV)]
  }
  invisible(pop)
}

# Rows the scenario moved: from SC on, deciles 1-9 (decile 10 is the target).
mv <- function(r) r$year >= SC & r$pid < 10L
# Each decile's calibrated background p0(d) * clbfctr(d). With RR = 1 and no
# prevalent cases, clbfctr(d) = mu(d) / p0(d), so it is mu(d) itself.
calib_bg <- mu_by_d

# The fix: "original" holds every join at the original decile.
pop <- move(mk_life())
hold(pop, "original")
r <- replay(pop)
expect_equal(r[mv(r), p0], p0_by_d[1:9],
             info = "(a) p0 from the original decile")
expect_equal(r[mv(r), mu], mu_by_d[1:9],
             info = "(c) directly looked-up rates from the original decile")
expect_equal(r[mv(r), clbfctr], (mu_by_d / p0_by_d)[1:9],
             info = "(b) clbfctr from the SAME decile as p0 (issue #12 test 2)")
expect_equal(r[mv(r), p0 * clbfctr], calib_bg[1:9],
             info = "so each mover keeps their own calibrated background")

# "scenario" moves all three together.
pop <- move(mk_life())
hold(pop, "scenario")
r_s <- replay(pop)
expect_equal(r_s[mv(r_s), p0], rep(p0_by_d[10L], 9L))
expect_equal(r_s[mv(r_s), clbfctr], rep((mu_by_d / p0_by_d)[10L], 9L),
             info = "(b) under 'scenario' clbfctr is the target's, like p0")
expect_equal(r_s[mv(r_s), p0 * clbfctr], rep(calib_bg[10L], 9L))

# Negative control: the behaviour before the fix -- p0 at the original decile
# (the old temporary swap around gen_parf), everything after it at the forced
# one -- gives a background that belongs to NEITHER decile. This is what makes
# the assertions above meaningful: they fail on the pre-fix pairing.
pop <- move(mk_life())
p0_old <- parf_tbl[pop[, .(dimd = dimd_orig, sex)], on = .NATURAL, p0]
r_old <- replay(pop)                              # clbfctr at the forced dimd
bg_old <- (p0_old * r_old$clbfctr)[mv(r_old)]
expect_false(isTRUE(all.equal(bg_old, calib_bg[1:9])),
             info = "pre-fix pairing is not the original decile's background")
expect_false(isTRUE(all.equal(bg_old, rep(calib_bg[10L], 9L))),
             info = "...nor the target decile's")
expect_true(bg_old[1L] / calib_bg[1L] < 0.9,
            info = "and for decile 1 it is materially lower (asthma-shaped fixture)")

# ===========================================================================
# 2b. Issue #12 test 4: under "original", rewriting dimd + qimd is EXACTLY a
#     qimd-only rewrite -- the whole population, so every downstream join,
#     random draw and output is the same too.
# ===========================================================================
mk_life_q <- function() {
  d <- mk_life()
  d[, qimd := factor(QIMD_LV[c(1L, 1L, 2L, 2L, 3L, 3L, 4L, 4L, 5L, 5L)][as.integer(dimd)],
                     levels = QIMD_LV)]
  d[]
}
regen_xps <- function(pop) {        # stands in for regenerating the exposures
  pop[, bmi_curr_xps := 30 - as.integer(qimd)]  # ...which are keyed on qimd
  invisible(pop)
}
a <- regen_xps(move(mk_life_q(), c("dimd", "qimd")))
b <- regen_xps(move(mk_life_q(), "qimd"))
expect_false(isTRUE(all.equal(a, b)),
             info = "before the hold the two populations differ (dimd)")
hold(a, "original")
hold(b, "original")
expect_identical(a, b,
                 info = "'original' + dimd/qimd rewrite == qimd-only rewrite")
expect_identical(replay(a), replay(b),
                 info = "...so every dimd-keyed join agrees as well")
expect_false(isTRUE(all.equal(b$bmi_curr_xps, mk_life_q()[, 30 - as.integer(qimd)])),
             info = "and the modelled channel (qimd) still acts")

a <- regen_xps(move(mk_life_q(), c("dimd", "qimd")))
hold(a, "scenario")
expect_false(isTRUE(all.equal(a, b)),
             info = "'scenario' keeps the forced dimd, so it is not qimd-only")

# ===========================================================================
# 3. The scenario-facing API
# ===========================================================================
upps <- Simulation$public_methods$update_primary_prevention_scn
expect_true("parf_deprivation" %in% names(formals(upps)))
expect_equal(eval(formals(upps)$parf_deprivation), c("original", "scenario"),
             info = "'original' is the default, i.e. the historical Modeled arm")

# match.arg must reject anything else rather than fall through to a default:
# a typo here would silently choose a different model.
env <- new.env(parent = asNamespace("IMPACTncdEngland"))
# `private` must be an ENVIRONMENT, as R6 makes it: with a plain list,
# `private$x <- v` would rebind a local copy and the assertions below would be
# vacuous (they would only ever see the initial value).
env$private <- new.env()
env$private$primary_prevention_scn <- NULL
env$private$parf_deprivation <- "original"
env$private$update_primary_prevention_scn <- function() NULL
env$self <- new.env()
f <- upps
environment(f) <- env
expect_silent(f(function(sp) NULL))
expect_equal(env$private$parf_deprivation, "original")
expect_silent(f(function(sp) NULL, parf_deprivation = "scenario"))
expect_equal(env$private$parf_deprivation, "scenario")
expect_error(f(function(sp) NULL, parf_deprivation = "sceanrio"))
expect_error(f(function(sp) NULL, parf_deprivation = TRUE))

# ===========================================================================
# 4. Regression pin: where run_sim() applies the choice
# ===========================================================================
# Both defects were about WHERE in run_sim() the decile is decided, not about
# a wrong expression -- nothing errored and no output looked odd. So pin the
# structure: the hold must come after the primary-prevention scenario (and
# its row-identity check) and before EVERY dimd consumer, and nothing may
# change dimd again until simcpp() has run.
body_txt <- paste(
  deparse(body(Simulation$private_methods$run_sim)),
  collapse = "\n"
)
pos <- function(s) {
  m <- gregexpr(s, body_txt, fixed = TRUE)[[1L]]
  if (m[1L] == -1L) NA_integer_ else as.integer(m)
}
hold_call <- "hold_original_dimd(sp$pop, private$parf_deprivation)"
expect_equal(length(pos(hold_call)), 1L,
             info = "run_sim applies the scenario's choice exactly once")
expect_false(grepl("with_original_dimd", body_txt, fixed = TRUE),
             info = "no temporary swap that would end before the RRs/rates")
h <- pos(hold_call)
expect_true(h > max(pos("private$primary_prevention_scn(sp)")),
            info = "after the primary-prevention scenario")
expect_true(h > max(pos("rm(pid_pre_scn, year_pre_scn)")),
            info = "after the row-identity check")
# deparse() writes `x := y` as `:=`(x, y)
expect_true(h > max(pos("`:=`(dimd_orig, dimd)")),
            info = "after the snapshot it restores from")
consumers <- c("gen_parf(", "set_init_prvl(", "set_rr(", "set_incd_prb(",
               "set_dgns_prb(", "set_mrtl_prb(",
               "private$secondary_prevention_scn(sp)", "simcpp(")
for (cn in consumers) {
  expect_true(isTRUE(all(pos(cn) > h)),
              info = paste("hold precedes every call of", cn))
}
# The mortality calibration multiplier is keyed by dimd too: it must be
# looked up AFTER the hold (hence after the scenario), so that it follows the
# decile the run uses under either setting, and before set_mrtl_prb() reads it.
clb_at <- pos("mrtl_clb.fst")
expect_equal(length(clb_at), 1L,
             info = "the mortality calibration table is read once")
expect_true(isTRUE(clb_at > h),
            info = "mrtl_clbr is looked up after the hold, not before the scenario")
expect_true(isTRUE(clb_at < min(pos("set_mrtl_prb("))),
            info = "...and before set_mrtl_prb() consumes it")

simcpp_at <- pos("simcpp(")
expect_equal(length(simcpp_at), 1L)
between_txt <- substr(body_txt, h + nchar(hold_call), simcpp_at)
expect_false(grepl("dimd", between_txt, fixed = TRUE),
             info = "nothing touches dimd between the hold and simcpp()")
expect_true(isTRUE(min(pos("`:=`(dimd, dimd_orig)")) > simcpp_at),
            info = "the output restore still happens after simcpp()")

# The RNG restore in the same function must not regress to `set.seed(rs)`:
# set.seed() keeps only rs[1], the RNG *kind* code, so that form silently
# reseeds every scenario and iteration from one constant instead of restoring
# the saved stream.
expect_false(grepl("set.seed(rs)", body_txt, fixed = TRUE),
             info = "set.seed(<full .Random.seed>) does not restore a stream")
expect_true(grepl(".Random.seed", body_txt, fixed = TRUE),
            info = "the stream is restored by assigning .Random.seed")

# ===========================================================================
# 5. Initial prevalence under "scenario": movers are allocated on their own
# ===========================================================================
# set_init_prvl() draws one Bernoulli per row at the stratum's observed
# prevalence (`mu`, keyed on dimd), counts the successes per stratum
# (`ncases`) and reallocates that many cases within the stratum by
# risk-factor weight (select_wrswor_by()). Under "scenario" a simulant forced
# into decile d' used to share d''s strata with the simulants who were there
# all along and, carrying larger weights (its lagged exposures are still its
# old quintile's), drew their cases away: never-moved entrants' initial
# prevalence depended on the scenario (Ineq UE arm, 2026-12-03). The
# allocation strata now include the pre-scenario decile whenever a decile was
# forced (init_prvl_alloc_strata()); `mu` stays keyed on the forced dimd.
alloc_strata <- IMPACTncdEngland:::init_prvl_alloc_strata
wrswor <- IMPACTncdEngland:::select_wrswor_by
S <- c("year", "age", "sex", "dimd")

# 5a. The helper's exact conditions
p <- data.table(year = 20L, age = 30L, sex = "men",
                dimd = factor(DIMD_LV[c(1L, 10L)], levels = DIMD_LV))
expect_identical(alloc_strata(p, S), S,
                 info = "no dimd_orig (e.g. the PARF population): strata unchanged")
p[, dimd_orig := dimd]
expect_identical(alloc_strata(p, S), S,
                 info = "no decile forced (baseline, 'original'): strata unchanged")
expect_identical(alloc_strata(p, setdiff(S, "dimd")), setdiff(S, "dimd"),
                 info = "strata without dimd: unchanged")
p[1L, dimd := DIMD_LV[10L]]
expect_identical(alloc_strata(p, S), c(S, "dimd_orig"),
                 info = "a forced decile: the pre-scenario decile is added")
expect_identical(alloc_strata(p, c(S, "dimd_orig")), c(S, "dimd_orig"),
                 info = "never added twice")
expect_identical(as.character(p$dimd), DIMD_LV[c(10L, 10L)],
                 info = "the helper does not modify the population")

# 5b. Meaningfulness: replay set_init_prvl()'s count-and-reallocate step
# 200 natives of decile 10 and 200 simulants of decile 1, all entrants of one
# (year, age, sex). The scenario forces the latter into decile 10. Decile 1's
# prevalence is higher, and the movers carry 4x the natives' weight (their
# lagged exposures). Per-row random numbers are fixed, as in set_init_prvl().
N5 <- 200L
mk5 <- function(forced) {
  d <- data.table(pid = seq_len(2L * N5), year = 20L, age = 30L, sex = "men",
                  dimd = factor(rep(DIMD_LV[c(10L, 1L)], each = N5), levels = DIMD_LV),
                  w = rep(c(1, 4), each = N5))
  d[, dimd_orig := dimd]
  if (forced) d[pid > N5, dimd := factor(DIMD_LV[10L], levels = DIMD_LV)]
  d[]
}
set.seed(20261203L)
u5  <- runif(2L * N5) # the Bernoulli uniforms (dqrunif in the model)
rx5 <- rexp(2L * N5)  # the reallocation exponentials (dqrexp in the model)
MU5 <- data.table(dimd = factor(DIMD_LV[c(1L, 10L)], levels = DIMD_LV), mu = c(0.4, 0.2))
replay <- function(pop, strata_of) {
  d <- copy(pop)
  d[MU5, on = "dimd", mu := i.mu]          # prevalence look-up: forced dimd
  d[, prv := as.integer(u5 < mu)]
  st <- strata_of(d, S)
  tt <- d[prv > 0L, .(ncases = .N), by = st]
  d[tt, on = st, ncases := i.ncases]
  setnafill(d, "c", fill = 0L, cols = "ncases")
  sel <- wrswor(d, by = st, size = "ncases", weight = "w", rexp = rx5)
  d[, prv := 0L]
  d[sel, prv := 1L]
  d$prv
}
old_strata <- function(d, s) s # before the fix: the prevalence table's keys
nat <- seq_len(N5)
mov <- N5 + seq_len(N5)
base     <- replay(mk5(FALSE), alloc_strata)
fixed    <- replay(mk5(TRUE), alloc_strata)
pre_fix  <- replay(mk5(TRUE), old_strata)
expect_identical(base, replay(mk5(FALSE), old_strata),
                 info = "no decile forced: exactly the old allocation")
expect_identical(fixed[nat], base[nat],
                 info = "fix: never-moved simulants' initial prevalence equals the baseline's")
expect_identical(sum(fixed[mov]), sum(u5[mov] < 0.2),
                 info = "fix: movers get the FORCED decile's prevalence, allocated among themselves")
expect_false(identical(pre_fix[nat], base[nat]),
             info = "negative control: shared strata change the never-moved simulants' cases")
expect_true(sum(pre_fix[nat]) < sum(base[nat]),
            info = "negative control: the heavier movers draw cases away from them")

# 5c. Regression pin: set_init_prvl() counts and reallocates on those strata,
# and buffers dimd_orig with dimd (so the two are compared on the same year)
sip_txt <- gsub("\\s+", " ", paste(
  deparse(body(IMPACTncdEngland:::Disease$public_methods$set_init_prvl)),
  collapse = " "
))
has <- function(s) grepl(s, sip_txt, fixed = TRUE)
expect_true(has("alloc_strata <- init_prvl_alloc_strata(sp$pop, strata)"),
            info = "set_init_prvl() derives the allocation strata")
expect_true(has("by = eval(alloc_strata)"),
            info = "ncases is counted on the allocation strata")
expect_true(has("absorb_dt(sp$pop, tt, on = alloc_strata)"),
            info = "...and joined back on them")
expect_true(has("select_wrswor_by(sp$pop, by = alloc_strata,"),
            info = "the cases are reallocated on the allocation strata")
expect_false(has("select_wrswor_by(sp$pop, by = strata,"),
             info = "no reallocation left on the prevalence keys alone")
expect_true(has("\"sex\", \"dimd\", \"dimd_orig\", \"qimd\""),
            info = "dimd_orig is buffered with dimd")
