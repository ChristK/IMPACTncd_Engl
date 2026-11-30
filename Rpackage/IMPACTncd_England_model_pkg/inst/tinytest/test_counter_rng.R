## Counter-based seeding of the disease engine, and the R-side dqrng seeding.
##
## Every random draw the disease engine takes (src/IMPACTncd_sim.cpp: simcpp()
## and simcpp_year_based()) is addressed by (pid, year) plus WHAT is being drawn
## -- which disease, or the competing-cause draw. Until 2026-11-29 the "what"
## was passed as pcg64's STREAM while the seed was held at (pid, year):
##
##     rng->seed(u32tou64(pid, year), u32tou64(mc, disease_seed))
##
## and the stream only sets pcg64's LCG increment: at each draw, the states of
## two streams of one (pid, year) differ by an offset that is the same for
## every (pid, year), which pcg64's output does not hide. So the draws for one
## person-year came out systematically correlated ACROSS DISEASES:
## RNG-manufactured co-morbidity. Measured before the fix (emulation of
## simcpp()): 53 of 1,252 used cross-disease pairs correlated, e.g. t2dm~andep
## incidence +0.097, stroke~epilepsy +0.034, asthma~pain mortality -0.068 --
## the same pair with the same sign at every mc, every year and every run,
## because a stream pair's offset at each draw depends only on the two
## disease-name hashes.
## The R side had the same defect as dqset.seed(seed, stream = <mc-derived>),
## which correlated Monte Carlo iterations with each other, and as ONE seed
## shared by two call sites that differed only in their stream (ExposureEffect's
## lag draw and stochastic-RR draw, streams 1 and dqrng's default), which
## correlated an effect's lag with its RR at particular mc values.
##
## The identity is now folded into the SEED (src/counter_rng.h, ported verbatim
## from IMPACTncd_Engl2026; R: .dq_seed_for() in aux_functions.R). This file
## pins that in two independent ways, because either alone is insufficient:
##
##   THE ARITHMETIC  sections 1-6, distributional and golden-value tests on the
##                   probes in src/counter_rng_probe.cpp, which reproduce the
##                   engine's draws exactly.
##   THE WIRING      section 7, a guard that every engine call site actually
##                   goes through ckrng::seed_counter(), that every R-side site
##                   goes through .dq_seed_for(), and that the cache keys carry
##                   .RNG_SEED_RULE. Sections 1-6 would all still pass if the
##                   header were correct and one call site bypassed it.
##
## SECTION 1 IS THE NEGATIVE CONTROL and is not optional: a test that only ever
## sees clean numbers cannot tell "the fix works" from "the test is measuring
## nothing". counter_rng_probe_legacy() is the pre-fix construction, retained so
## that these thresholds can be shown to FIRE.
##
## The draws are deterministic functions of their arguments -- the probes use
## their own generator and consume no R or dqrng RNG state -- so every number
## below is reproducible and these tests cannot be flaky. Section 6b is the one
## place that draws from dqrng's own generator (it tests the R-side seeding);
## it seeds explicitly and restores dqrng's state afterwards. Nothing here needs
## model data. Section 7's source guard needs the source tree (set
## IMPACTNCD_PROJECT_ROOT when running from the installed package) and is
## skipped with exit_file() when it is not found.
##
## Ported from IMPACTncd_Engl2026's test_counter_rng.R (commit 35b82f6) on
## 2026-11-29; its exposure-rank, counter_runif() and advance_exposure_ranks()
## sections have no counterpart in this model and were dropped. The
## ExposureEffect lag / stochastic-RR checks (end of section 6, section 6b, and
## their entries in 7e-7g) go BEYOND the reference: they were added after review
## on 2026-11-29, when Engl2026 still had the same-seed, two-stream pair there.

library(tinytest)
library(IMPACTncdEngland)
source("helpers_project_root.R", local = TRUE)

probe  <- IMPACTncdEngland:::counter_rng_probe
pseq   <- IMPACTncdEngland:::counter_rng_probe_seq
legacy <- IMPACTncdEngland:::counter_rng_probe_legacy
dq_seed_for <- IMPACTncdEngland:::.dq_seed_for

## The ckrng::DOM_* constants from src/counter_rng.h that this model uses.
DOM_DISEASE <- 1L; DOM_DEATH <- 2L

N  <- 100000L
SE <- 1 / sqrt(N)          # sd of a sample correlation under independence
PID <- seq_len(N)
YR  <- rep(13L, N)

## Pairwise summary of a matrix of uniforms. `gap1` is the mean over column
## pairs one apart -- the worst case of the defect for adjacent identities,
## since adjacent identities gave adjacent streams.
pair_stats <- function(m) {
  cm <- cor(m)
  ij <- which(row(cm) < col(cm), arr.ind = TRUE)
  v <- cm[cbind(ij[, 1], ij[, 2])]
  d1 <- v[ij[, 2] - ij[, 1] == 1L]
  list(max = max(abs(v)), zmax = v[which.max(abs(v))] / SE,
       gap1 = if (length(d1)) mean(d1) else NA_real_,
       zgap1 = if (length(d1)) mean(d1) / (SE / sqrt(length(d1))) else NA_real_,
       n_over = sum(abs(v) > 5 * SE), n_pair = length(v))
}

## This model's 31 diseases (inputs/sim_design.yaml), with their seeds built
## exactly as Disease_class.R's initialize() builds private$seed -- so the
## engine's shape is tested on the real hash values rather than on toy
## integers.
DIS <- c("obesity", "htn", "chd", "stroke", "t2dm", "af", "copd", "dementia",
         "asthma", "constipation", "pain", "ckd", "lung_ca", "colorectal_ca",
         "prostate_ca", "breast_ca", "andep", "helo", "ibs", "other_ca", "hf",
         "ctd", "epilepsy", "alcpr", "psychosis", "ra", "t1dm", "dm", "ctdra",
         "cancer", "nonmodelled")
DSEED <- as.integer(vapply(DIS, function(x)
  abs(digest::digest2int(x, seed = 230565490L)), 1L))
expect_equal(length(unique(DSEED)), 31L, info = "the 31 disease seeds are distinct")


## -- 0. the test has the POWER to detect what it exists to prevent ----------
## A threshold looser than the artefact would pass on broken code, silently.
## The smallest effects measured here were +0.032 (adjacent ids at gap 1,
## section 1) and +0.034 (stroke~epilepsy, the engine). N is chosen so that the
## 5-sd bar used below sits at about HALF of those, and these lines fail if a
## later edit shrinks N and quietly removes the test's power.
expect_true(5 * SE < 0.020)                # 0.0158 at N = 100,000
expect_true(4 * SE / sqrt(11) < 0.010)     # the gap-1 mean bar, 11 pairs at K = 12


## -- 1. NEGATIVE CONTROL: the pre-fix addressing still fails these tests -----
## If any expectation here stops holding, sections 2-4 are measuring nothing.
## Values in the comments were measured at N = 100,000 on 2026-11-29.
Lg <- pair_stats(vapply(seq_len(12L) - 1L, function(k) legacy(PID, YR, 1L, k),
                        numeric(N)))
expect_true(Lg$gap1 > 0.020, info = "legacy gap-1 mean")       # measured +0.032
expect_true(Lg$zgap1 > 10, info = "legacy gap-1 z")            # measured +33
expect_true(Lg$max > 5 * SE, info = "legacy worst pair")       # measured 0.035
expect_true(Lg$n_over > 0, info = "legacy pairs over 5 sd")    # measured 20 of 66

## and on the engine's own shape: this model's hashed disease seeds, exactly
## the old simcpp() incidence draw rn1 = first draw of
## rng->seed(u32tou64(pid, year), u32tou64(mc, disease_seed)).
Ld <- pair_stats(vapply(DSEED, function(d) legacy(PID, YR, 1L, d), numeric(N)))
expect_true(Ld$max > 0.05, info = "legacy, disease seeds: worst pair")  # measured 0.117 (dm~nonmodelled)
expect_true(Ld$n_over > 10, info = "legacy, disease seeds: pairs > 5 sd") # measured 23 of 465


## -- 2. disease-engine addressing (DOM_DISEASE), real disease seeds ---------
## The engine's draws are consumed inside simcpp() and never returned, so it is
## the probes that are tested here and section 7 that pins the engine to them.
## One DOM_DISEASE seeding per (pid, year, disease) gives SEVERAL draws in
## sequence: position 1 the incidence draw rn1, then (only on an onset or
## prevalent-entry row of a stochastically cured disease) the spell length,
## then diagnosis, then mortality. So positions 1-3 of all 31 diseases are
## tested TOGETHER -- a cross-disease, cross-position pair (incidence of one
## disease vs diagnosis of another) is just as much co-morbidity -- plus the
## competing-cause draw rn2 (DOM_DEATH, b = 1), drawn from the same person-year.
for (cfg in list(c(1L, 13L), c(2L, 30L), c(7L, 41L))) {
  lbl <- paste("mc/year", cfg[1], cfg[2])
  YRc <- rep(cfg[2], N)
  m <- do.call(cbind, lapply(DSEED, function(d)
    pseq(PID, YRc, DOM_DISEASE, cfg[1], d, 3L)))         # disease-major, 3 positions each
  rn2 <- probe(PID, YRc, DOM_DEATH, cfg[1], 1L, 0L)
  m <- cbind(m, rn2)
  expect_equal(ncol(m), 94L, info = lbl)
  s <- pair_stats(m)
  expect_true(s$max < 5 * SE, info = paste(lbl, "- worst of all 4,371 pairs"))
  expect_equal(s$n_over, 0L, info = paste(lbl, "- pairs over 5 sd"))
  ## and position by position, the 31 diseases only (the shape the negative
  ## control above showed failing at position 1)
  for (p in 1:3) {
    sp <- pair_stats(m[, seq(p, 93L, by = 3L)])
    expect_equal(sp$n_over, 0L, info = paste(lbl, "- position", p))
  }
  ## the marginals are still U(0, 1): every column mean within 5 sd of 0.5
  expect_true(all(abs(colMeans(m) - 0.5) < 5 * sqrt(1 / 12 / N)),
              info = paste(lbl, "- marginal means"))
}


## -- 3. DOMAIN SEPARATION ---------------------------------------------------
## The competing-cause draw is its own id space, so the literal `1` it uses
## cannot collide with a disease whose hashed seed happens to be 1. Under the
## OLD construction it would have: rn2 was seeded with stream u32tou64(mc, 1L),
## the very stream such a disease would have used, so the two were the same
## call and hence the SAME number.
d1 <- probe(PID, YR, DOM_DEATH, 1L, 1L, 0L)
dd <- probe(PID, YR, DOM_DISEASE, 1L, 1L, 0L)
expect_false(identical(d1, dd), info = "DOM_DEATH vs DOM_DISEASE, b = 1")
expect_true(abs(cor(d1, dd)) < 5 * SE, info = "DOM_DEATH vs DOM_DISEASE, b = 1")
expect_false(isTRUE(all.equal(d1, legacy(PID, YR, 1L, 1L))),
             info = "the new rn2 is not the old one")

## different mc must be independent too: Monte Carlo iterations are the
## uncertainty replicates, and correlation between them understates the spread
expect_true(abs(cor(probe(PID, YR, DOM_DISEASE, 1L, DSEED[1], 0L),
                    probe(PID, YR, DOM_DISEASE, 2L, DSEED[1], 0L))) < 5 * SE,
            info = "mc 1 vs mc 2")
s <- pair_stats(vapply(1:8, function(mc) probe(PID, YR, DOM_DISEASE, mc, DSEED[5], 0L),
                       numeric(N)))
expect_equal(s$n_over, 0L, info = "mc 1..8, one disease")
## and consecutive years of the same simulant
expect_true(abs(cor(probe(PID, YR, DOM_DISEASE, 1L, DSEED[1], 0L),
                    probe(PID, YR + 1L, DOM_DISEASE, 1L, DSEED[1], 0L))) < 5 * SE,
            info = "year 13 vs 14")


## -- 4. order independence and purity ----------------------------------------
## The fix must not cost the order-independence it was built for: a draw
## depends on its address only, never on which rows precede it.
eng <- probe(PID, YR, DOM_DISEASE, 1L, DSEED[1], 0L)
ord <- c(seq(2L, 1000L, by = 2L), seq(1L, 999L, by = 2L))
expect_identical(probe(PID[ord], YR[ord], DOM_DISEASE, 1L, DSEED[1], 0L), eng[ord],
                 info = "first draw, reordered rows")
sq <- pseq(PID[1:1000], YR[1:1000], DOM_DISEASE, 1L, DSEED[1], 3L)
expect_identical(pseq(PID[ord], YR[ord], DOM_DISEASE, 1L, DSEED[1], 3L), sq[ord, ],
                 info = "draw sequence, reordered rows")
## position 1 of a sequence IS the first-draw probe (the engine's rn1), and
## the four-argument draw_id() with c = 0 is the engine's two-argument one
expect_identical(sq[, 1], eng[1:1000], info = "pseq column 1 == probe")
expect_identical(dim(sq), c(1000L, 3L))
## pure: same arguments, same numbers
expect_identical(probe(PID, YR, DOM_DISEASE, 1L, DSEED[1], 0L), eng, info = "pure")
## and the probes consume no R or dqrng RNG state
if (!exists(".Random.seed", envir = globalenv())) invisible(stats::runif(1L))
rs  <- get(".Random.seed", envir = globalenv())
dqs <- dqrng::dqrng_get_state()
invisible(probe(PID[1:10], YR[1:10], DOM_DISEASE, 1L, 1L, 0L))
invisible(pseq(PID[1:10], YR[1:10], DOM_DISEASE, 1L, 1L, 4L))
invisible(legacy(PID[1:10], YR[1:10], 1L, 1L))
expect_identical(get(".Random.seed", envir = globalenv()), rs, info = "R RNG untouched")
expect_identical(dqrng::dqrng_get_state(), dqs, info = "dqrng RNG untouched")
## input checks
expect_error(probe(1:2, 13L, DOM_DISEASE, 1L, 1L, 0L), "same length")
expect_error(pseq(1L, 13L, DOM_DISEASE, 1L, 1L, 0L), "at least 1")
expect_error(legacy(1:2, 13L, 1L, 1L), "same length")


## -- 5. GOLDEN values: the arithmetic is IMPACTncd_Engl2026's, bit for bit --
## Taken on 2026-11-29 from IMPACTncd_Engl2026's installed package
## (IMPACTncdEngland2026 2.0.0, built against dqrng 0.4.1) with
##   IMPACTncdEngland2026:::counter_rng_probe(pid, year, domain, a, b, c)
##   IMPACTncdEngland2026:::counter_rng_probe_legacy(pid, year, a, b)
## printed with 17 significant digits, so each literal round-trips to exactly
## the same double. (Script: claude_process/counter_rng_port/
## golden_values_engl2026.R in the IMPACTncd_Engl working copy, not committed.)
## Equality is EXACT. A failure means either the address arithmetic in
## src/counter_rng.h drifted from Engl2026's, or dqrng changed how pcg64
## applies seed(seed, stream) -- in which case every draw the engine takes has
## changed too, and the change needs a deliberate decision.
## 1032108723 and 157373975 are the t2dm and andep disease seeds.
gp <- c(1L, 2L, 12345L, 987654L)
gy <- c(13L, 13L, 30L, 41L)
expect_identical(DSEED[DIS == "t2dm"], 1032108723L)
expect_identical(DSEED[DIS == "andep"], 157373975L)
expect_equal(probe(gp, gy, DOM_DISEASE, 1L, 1032108723L, 0L),
             c(0.34478994292633236, 0.073792374653756543, 0.57485203184603351, 0.43811137422354174),
             tolerance = 0, info = "golden: DOM_DISEASE, mc 1, t2dm")
expect_equal(probe(gp, gy, DOM_DISEASE, 7L, 157373975L, 0L),
             c(0.58046252898591344, 0.30508381219762648, 0.36149463606092469, 0.68725017798315846),
             tolerance = 0, info = "golden: DOM_DISEASE, mc 7, andep")
expect_equal(probe(gp, gy, DOM_DEATH, 1L, 1L, 0L),
             c(0.51211003568535585, 0.64182797667614677, 0.8143699550843867, 0.38417981314899585),
             tolerance = 0, info = "golden: DOM_DEATH, mc 1, b 1 (rn2)")
expect_equal(probe(gp, gy, DOM_DISEASE, 2L, 5L, 3L),
             c(0.38530359850671947, 0.35140778514557014, 0.14480380089048472, 0.93901582152844643),
             tolerance = 0, info = "golden: four-argument draw_id, c = 3")
expect_equal(legacy(gp, gy, 1L, 1032108723L),
             c(0.04030276877665051, 0.046161983037774967, 0.96060126196005191, 0.08799723738902876),
             tolerance = 0, info = "golden: legacy construction, mc 1, t2dm")
## the sequence probe's first column is on the same golden values
expect_equal(pseq(gp, gy, DOM_DISEASE, 1L, 1032108723L, 2L)[, 1],
             c(0.34478994292633236, 0.073792374653756543, 0.57485203184603351, 0.43811137422354174),
             tolerance = 0, info = "golden: pseq position 1")


## -- 6. .dq_seed_for(): the R-side seed --------------------------------------
## dqset.seed(.dq_seed_for("<site>", <seed>, <mc>[, <k>])) replaced every
## dqset.seed(<seed>, <mc-derived stream>). It must be deterministic (common
## random numbers: the same site, seed and mc give the same draws in every
## scenario), distinct across sites, mc and k, and a valid dqrng seed.
s1 <- dq_seed_for("synthpop", 2121870L, 1L)
expect_identical(s1, dq_seed_for("synthpop", 2121870L, 1L), info = "deterministic")
expect_true(is.integer(s1) && length(s1) == 1L && !is.na(s1) && s1 >= 0L,
            info = "a non-negative integer scalar")
expect_identical(s1, abs(digest::digest2int("synthpop_2121870_1", seed = 230565490L)),
                 info = "exactly the documented construction")
## distinct across the six site labels at the same (seed, mc)
lab <- c("synthpop", "generate_rns", "set_init_prvl", "gen_sp_forPARF",
         "rr_lag", "rr_stoch")
expect_equal(length(unique(vapply(lab, function(l) dq_seed_for(l, 1L, 1L), 1L))), 6L,
             info = "distinct across labels")
## distinct across mc 1..1000 for each fixed site
expect_equal(length(unique(dq_seed_for("synthpop", 2121870L, 1:1000))), 1000L,
             info = "distinct across mc (synthpop)")
expect_equal(length(unique(dq_seed_for("generate_rns", 4719349L, 1:1000))), 1000L,
             info = "distinct across mc (generate_rns)")
## the four set_init_prvl sites of one disease and mc are distinct
expect_equal(length(unique(dq_seed_for("set_init_prvl", DSEED[5], 3L, 1:4))), 4L,
             info = "distinct across k (set_init_prvl)")
## every seed the model can use at mc 1..1000 is a valid, non-NA, non-negative
## integer (abs() of digest2int's INT_MIN would be NA; checked, not assumed)
g <- expand.grid(d = DSEED, mc = 1:1000, k = 1:4)
all_seeds <- c(dq_seed_for("set_init_prvl", g$d, g$mc, g$k),
               dq_seed_for("gen_sp_forPARF", rep(DSEED, 1000L), rep(1:1000, each = 31L)),
               dq_seed_for("synthpop", 2121870L, 1:1000),
               dq_seed_for("generate_rns", 4719349L, 1:1000))
expect_true(is.integer(all_seeds) && !anyNA(all_seeds) && all(all_seeds >= 0L),
            info = "all seeds valid at mc 1..1000")
## the identity is in the SEED: the seed depends on mc, so two Monte Carlo
## iterations of a site no longer share a seed and differ only by stream
expect_false(identical(dq_seed_for("set_init_prvl", DSEED[1], 1L, 1L),
                       dq_seed_for("set_init_prvl", DSEED[1], 2L, 1L)))

## the ExposureEffect sites. The lag draw (initialize()) and the stochastic-RR
## draw (generate_rr_l()) of one exposure~outcome effect both start from its
## base seed, private$seed; until 2026-11-29 they used it directly with two
## different streams (section 6b). Each now hashes it with its own label, so
## the two seeds of an effect must differ, and must be valid. The base seeds
## are built exactly as ExposureEffect initialize() builds private$seed, from
## real inputs/RR effects (xps_name + outcome): smok_* dimensions are renamed
## to "smoking", so smok_cig~chd and smok_quit_yrs~chd share one base seed and
## hence one lag (deliberately: quit years must be applied with the same lag).
EFF <- c(bmi = "bmichd", smok_cig = "smokingchd", smok_quit_yrs = "smokingchd",
         alcohol = "alcoholaf", sbp = "sbpstroke", t2dm_prvl = "t2dm_prvlchd")
ESEED <- stats::setNames(as.integer(vapply(EFF, function(x)
  abs(digest::digest2int(x, seed = 764529L)), 1L)), names(EFF))
lag_s <- stats::setNames(dq_seed_for("rr_lag", ESEED), names(EFF))
rr_s  <- stats::setNames(dq_seed_for("rr_stoch", ESEED), names(EFF))
expect_true(all(lag_s != rr_s), info = "an effect's lag seed and RR seed differ")
expect_true(is.integer(c(lag_s, rr_s)) && !anyNA(c(lag_s, rr_s)) && all(c(lag_s, rr_s) >= 0L),
            info = "lag and RR seeds are valid")
expect_identical(lag_s[["smok_cig"]], lag_s[["smok_quit_yrs"]],
                 info = "smok_* dimensions of one outcome keep one lag seed")
expect_identical(lag_s[["bmi"]], dq_seed_for("rr_lag", ESEED[["bmi"]]),
                 info = "lag seed is deterministic (same in every scenario)")


## -- 6b. two sites sharing a base seed are independent, position by position -
## Sections 1-4 test the engine's addressing on the probes. This tests the
## R-side seeding in the same spirit, on dqrng's own pcg64. The defect it
## guards against: the lag draw and the stochastic-RR draw of one effect used
## the SAME seed (private$seed) with two different pcg64 streams (1, and
## dqrng's default via `stream = NULL`) until 2026-11-29. Position k of both
## sequences is Monte Carlo iteration k (lag_mc[k]; one dqrunif(1) per mc in
## stochRRtabl()), so the statistic is, at each position k = 1..1000
## (iteration_n_max), the correlation ACROSS EFFECTS of (lag uniform, RR
## uniform); under independence each is N(0, 1/S). Neither a per-call check nor
## a per-effect check over mc can see this (within one effect the correlation
## over mc is null: max |z| 2.96 over the 137 real effect seeds), which is how
## it survived; only a position-wise test of the PAIR does.
##
## The OLD pair is the negative control, so the thresholds are shown to fire.
## S = 10,000 base seeds built as ExposureEffect builds private$seed (from
## synthetic names). Measured on 2026-11-29 (script b1_exposureeffect_fix_
## positions.R in claude_process/counter_rng_port of the IMPACTncd_Engl
## working copy, not committed): OLD 9 of 1,000 positions above 5 sd, max |z|
## 9.3 (at mc 611); NEW 0 above 4 sd, max |z| 3.2. The 5-sd bar is a
## correlation of 0.05, half the 0.109 the review measured at mc 611. All
## seeds are fixed, so this is deterministic. dqrng's state is saved first and
## restored after, so later test files see what they would have seen.
dq_state <- dqrng::dqrng_get_state()
S6 <- 10000L
K6 <- 1000L
expect_true(5 / sqrt(S6) <= 0.05, info = "6b: power, the 5-sd bar is a correlation of 0.05")
base6 <- abs(digest::digest2int(sprintf("xps%06doutcome", seq_len(S6)), seed = 764529L))
## K6 x S6 matrix: column j = the first K6 draws after seeding with seeds[j]
draws6 <- function(seeds, stream) {
  vapply(seeds, function(s) {
    if (is.null(stream)) dqrng::dqset.seed(s) else dqrng::dqset.seed(s, stream = stream)
    dqrng::dqrunif(K6)
  }, numeric(K6))
}
## z of the across-seed correlation at each position
pos_z <- function(A, B) {
  vapply(seq_len(K6), function(k) stats::cor(A[k, ], B[k, ]), 0) * sqrt(S6)
}
dqrng::dqRNGkind("pcg64")
## negative control: dqset.seed(private$seed, stream = 1) for the lag vs
## dqset.seed(private$seed, stream = NULL) for the RR
z_old <- pos_z(draws6(base6, 1L), draws6(base6, NULL))
expect_true(sum(abs(z_old) > 5) >= 5L,
            info = "6b: legacy lag/RR pair, positions over 5 sd")   # measured 9 of 1,000
expect_true(max(abs(z_old)) > 8, info = "6b: legacy lag/RR pair, worst position") # measured 9.3
## the fix: .dq_seed_for("rr_lag", .) vs .dq_seed_for("rr_stoch", .)
z_new <- pos_z(draws6(dq_seed_for("rr_lag", base6), NULL),
               draws6(dq_seed_for("rr_stoch", base6), NULL))
expect_equal(sum(abs(z_new) > 5), 0L,
             info = "6b: lag/RR pair via .dq_seed_for(), positions over 5 sd") # measured 0
expect_true(max(abs(z_new)) < 4.5,
            info = "6b: lag/RR pair via .dq_seed_for(), worst position")       # measured 3.2
dqrng::dqrng_set_state(dq_state)
rm(dq_state, base6, z_old, z_new)


## -- 7. WIRING: the defect cannot come back silently -----------------------
## (g) first, because it needs only the INSTALLED package: the cache keys carry
##     .RNG_SEED_RULE, so a synthpop, PARF or stochastic-RR file built under
##     the old seeding can never be reused under the new one. Checked on the
##     deparsed functions (comments dropped, whitespace squashed).
ns <- asNamespace("IMPACTncdEngland")
ws <- function(f) gsub("[[:space:]]", "", paste(deparse(f, width.cutoff = 500L), collapse = ""))
rule <- get(".RNG_SEED_RULE", ns)
expect_true(is.character(rule) && length(rule) == 1L && nzchar(rule),
            info = "7g: .RNG_SEED_RULE is a non-empty string")
expect_true(grepl(".RNG_SEED_RULE", ws(SynthPop$private_methods$gen_checksum), fixed = TRUE),
            info = "7g: the synthpop checksum carries .RNG_SEED_RULE")
expect_true(grepl(".exposure_bounds_key(design_),.RNG_SEED_RULE))",
                  ws(Disease$public_methods$initialize), fixed = TRUE),
            info = "7g: the PARF directory key (private$chksum) carries .RNG_SEED_RULE")
expect_true(grepl(".RNG_SEED_RULE,.exposure_bounds_key(design_))),\".qs\"",
                  ws(Disease$public_methods$gen_parf_files), fixed = TRUE),
            info = "7g: the PARF intermediate .qs key carries .RNG_SEED_RULE")
## the stochastic-RR cache key (private$chksum, the source_hash of
## simulation/rr_generation_record.csv): until 2026-11-29 it was the csvy's
## md5 alone, so RRs drawn under dqset.seed(private$seed, stream = NULL) would
## have been reused under .dq_seed_for("rr_stoch", private$seed)
expect_true(grepl(paste0("private$chksum<-digest(paste(digest(file=sRelativeRiskByPopulationSubsetForExposureFilePath),",
                         ".RNG_SEED_RULE,sep=\",\"),serialize=FALSE)"),
                  ws(ExposureEffect$public_methods$initialize), fixed = TRUE),
            info = "7g: the stochastic-RR cache key (ExposureEffect private$chksum) carries .RNG_SEED_RULE")
## and the synthpop checksum VALUE moves with the rule: gen_checksum() run with
## its helpers stubbed, as in test_exposure_min_value.R
chk <- function(r) {
  f <- SynthPop$private_methods$gen_checksum
  environment(f) <- list2env(list(
    private = list(get_unique_characteristics = function(d) list(n = 1L),
                   get_unique_LSOAs = function(d) c("E01000001", "E01000002")),
    .RNG_SEED_RULE = r), parent = ns)
  f(list())
}
expect_false(identical(chk("rule_A"), chk("rule_B")),
             info = "7g: the synthpop checksum value moves with .RNG_SEED_RULE")
expect_identical(chk("rule_A"), chk("rule_A"), info = "7g: ...and is deterministic")

## (a)-(f) need the SOURCE tree. Sections 1-6 test the arithmetic; they would
## ALL still pass if the header were perfect and one call site went round it.
root <- tt_project_root()
if (is.na(root)) {
  exit_file("source tree not found (set IMPACTNCD_PROJECT_ROOT); source guard skipped")
}
srcdir <- file.path(root, "Rpackage", "IMPACTncd_England_model_pkg", "src")
rdir   <- file.path(root, "Rpackage", "IMPACTncd_England_model_pkg", "R")
expect_true(dir.exists(srcdir) && dir.exists(rdir))

## comment lines are stripped: a note ABOUT the old construction is not a use
## of it, and counter_rng.h's own block comment quotes it. A missing file gives
## no lines (so the checks below FAIL on it rather than erroring), and is
## caught by the file-presence expectation that follows.
code_lines <- function(f) {
  p <- file.path(srcdir, f)
  if (!file.exists(p)) return(character(0))
  x <- readLines(p, warn = FALSE)
  x[!grepl("^\\s*(//|\\*|/\\*)", x)]
}
srcs <- setdiff(list.files(srcdir, pattern = "\\.(cpp|h)$"), "counter_rng.h")
expect_true(all(c("IMPACTncd_sim.cpp", "counter_rng_probe.cpp") %in% srcs) &&
              file.exists(file.path(srcdir, "counter_rng.h")),
            info = "7: the engine, the probes and counter_rng.h are present")

## (a) NOBODY seeds a generator directly. ckrng::seed_counter() is the only
##     way, and it is the single place the fold is applied.
for (f in srcs) {
  expect_false(any(grepl("->\\s*seed\\s*\\(|[[:alnum:]_)]\\.seed\\s*\\(",
                         code_lines(f))),
               info = paste("7a: direct RNG seeding in", f))
}
## ...and the engine's seeding is EXACTLY what the probes reproduce: in each of
## simcpp() and simcpp_year_based(), one person_year() seed, one DOM_DISEASE
## seeding per disease and one DOM_DEATH seeding (b = 1) for rn2.
## (trailing // comments are dropped too, e.g. the one on the #include line)
eng_src <- gsub("[[:space:]]", "", sub("//.*$", "", code_lines("IMPACTncd_sim.cpp")))
expect_equal(sum(grepl("_seed=ckrng::person_year(current_pid,year_data[", eng_src, fixed = TRUE)), 2L,
             info = "7a: two person_year() seeds (simcpp, simcpp_year_based)")
expect_equal(sum(grepl("_id=ckrng::draw_id(ckrng::DOM_DISEASE,mc,dsmeta[j].seed);", eng_src, fixed = TRUE)), 2L,
             info = "7a: two DOM_DISEASE addresses")
expect_equal(sum(grepl("_id=ckrng::draw_id(ckrng::DOM_DEATH,mc,1);", eng_src, fixed = TRUE)), 2L,
             info = "7a: two DOM_DEATH addresses (rn2)")
expect_equal(sum(grepl("ckrng::seed_counter(rng,_seed,_id);", eng_src, fixed = TRUE)), 4L,
             info = "7a: four seed_counter() calls in the engine")
expect_equal(sum(grepl("seed_counter", eng_src, fixed = TRUE)), 4L,
             info = "7a: and no other seed_counter*() use in the engine")

## (b) the pre-fix construction is reachable from ONE place only -- the probe
##     that section 1 uses to prove these thresholds fire.
callers <- Filter(function(f) any(grepl("seed_counter_legacy", code_lines(f))), srcs)
expect_equal(callers, "counter_rng_probe.cpp", info = "7b: seed_counter_legacy callers")
expect_equal(sum(grepl("seed_counter_legacy", code_lines("counter_rng_probe.cpp"))), 1L,
             info = "7b: one call")

## (c) one implementation of the address arithmetic, not two. A local
##     u32tou64() used to live in IMPACTncd_sim.cpp.
for (f in srcs) {
  expect_false(any(grepl("^\\s*(inline\\s+)?(long long|unsigned long long|uint64_t)\\s+u32tou64",
                         code_lines(f))),
               info = paste("7c: duplicate u32tou64 definition in", f))
}
expect_equal(sum(grepl("^\\s*inline\\s+uint64_t\\s+u32tou64\\s*\\(", code_lines("counter_rng.h"))), 1L,
             info = "7c: counter_rng.h defines u32tou64 once")

## (d) every translation unit that seeds or probes includes the header
for (f in c("IMPACTncd_sim.cpp", "counter_rng_probe.cpp")) {
  expect_true(any(grepl('^\\s*#include\\s+"counter_rng.h"', code_lines(f))),
              info = paste("7d:", f, "includes counter_rng.h"))
}

## R side: every dqset.seed() call in R/, found by PARSING the files (so a call
## split over several lines is caught and comments are ignored), as
## "<file>:<call text>".
dq_calls <- unlist(lapply(list.files(rdir, pattern = "\\.R$"), function(f) {
  pd <- utils::getParseData(parse(file.path(rdir, f), keep.source = TRUE))
  fn <- pd$id[pd$token == "SYMBOL_FUNCTION_CALL" & pd$text == "dqset.seed"]
  if (!length(fn)) return(NULL)
  call_ids <- pd$parent[match(pd$parent[match(fn, pd$id)], pd$id)]
  paste0(f, ":", vapply(call_ids, function(id) utils::getParseText(pd, id), ""))
}))
n_args <- vapply(sub("^[^:]*:", "", dq_calls),
                 function(x) length(str2lang(x)) - 1L, 1L)

## (e) THE SAME RULE ON THE R SIDE. `dqset.seed(seed, stream)` is the identical
##     defect in R: a fixed seed with an identifier as pcg64's stream. It was
##     doing exactly that for `mc` in gen_synthpop(), generate_rns(),
##     set_init_prvl() (four sites) and gen_sp_forPARF(), which made MONTE CARLO
##     ITERATIONS correlated with each other, and for ExposureEffect's lag draw
##     (`dqset.seed(private$seed, stream = 1)`) beside its stochastic-RR draw
##     (`dqset.seed(private$seed, stream = NULL)`), which shared one seed and
##     differed only in the stream (section 6b). All of them now go through
##     .dq_seed_for(), so NO dqset.seed() call in R/ may have a second argument
##     -- not even `stream = NULL`, which selects dqrng's default stream and is
##     therefore a second stream beside any explicit one.
##
##     This used to be an allow-list of the two ExposureEffect calls, each
##     justified on its own ("a hashed seed against a constant stream" and "no
##     stream at all"). That reasoning missed that the two shared private$seed,
##     which is the defect; and the claim that consecutive integer seeds on one
##     stream are safe does not hold position by position either (see
##     .dq_seed_for()). The list is now empty, and stays empty.
two_arg <- dq_calls[n_args >= 2L]
expect_equal(unname(two_arg), character(0),
             info = "7e: no dqset.seed(seed, stream) call in R/ -- see .dq_seed_for()")

## (f) and the sites that were fixed must stay fixed: exactly these calls go
##     through .dq_seed_for(), each with its own label (and, for the four
##     set_init_prvl() sites, its own k), and nothing scenario-dependent among
##     the arguments -- which is what keeps set_init_prvl()'s draws common to
##     every scenario (test_init_prvl_crn.R). The two ExposureEffect sites
##     share their base seed (private$seed) on purpose, so that every smok_*
##     dimension of one outcome draws the same lag; their LABELS are what keep
##     the lag and RR draws apart.
fixed_sites <- dq_calls[grepl(":dqset.seed(.dq_seed_for(", dq_calls, fixed = TRUE)]
expect_equal(
  sort(unname(fixed_sites)),
  sort(c(
    'aux_functions.R:dqset.seed(.dq_seed_for("generate_rns", SEED, mc))',
    'SynthPop_class.R:dqset.seed(.dq_seed_for("synthpop", SEED, mc_))',
    'Disease_class.R:dqset.seed(.dq_seed_for("set_init_prvl", private$seed, sp$mc, 1L))',
    'Disease_class.R:dqset.seed(.dq_seed_for("set_init_prvl", private$seed, sp$mc, 2L))',
    'Disease_class.R:dqset.seed(.dq_seed_for("set_init_prvl", private$seed, sp$mc, 3L))',
    'Disease_class.R:dqset.seed(.dq_seed_for("set_init_prvl", private$seed, sp$mc, 4L))',
    'Disease_class.R:dqset.seed(.dq_seed_for("gen_sp_forPARF", private$seed, mc_))',
    'ExposureEffect_class.R:dqset.seed(.dq_seed_for("rr_lag", private$seed))',
    'ExposureEffect_class.R:dqset.seed(.dq_seed_for("rr_stoch", private$seed))'
  )),
  info = "7f: the fixed sites use .dq_seed_for()"
)
expect_false(anyDuplicated(fixed_sites) > 0L, info = "7f: every fixed site is distinct")

## (g, source) the rule is defined once, next to .dq_seed_for()
rule_defs <- unlist(lapply(list.files(rdir, pattern = "\\.R$"), function(f) {
  x <- readLines(file.path(rdir, f), warn = FALSE)
  if (any(grepl("^\\.RNG_SEED_RULE\\s*<-", x))) f else NULL
}))
expect_equal(rule_defs, "aux_functions.R", info = "7g: .RNG_SEED_RULE defined once, in aux_functions.R")
