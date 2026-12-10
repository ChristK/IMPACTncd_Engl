# Tests for the within-strata ESP standardisation (esp_within_strata.R).
#
# `wt_esp` is normalised on (year, agegrp, sex, dimd) across ALL simulants, so
# an ESP table stratified by anything else (ethnicity, ...) used to weight each
# group by its own age structure. Such tables are now rebuilt from the
# scaled_up summaries and standardised within their own strata, per iteration.
# Pinned here, on synthetic summaries whose `*_esp` twin is built exactly the
# way the model builds `wt_esp` (each (year, agegrp, sex, dimd) cell sums to the
# ESP weight of its age group, across both groups):
#   1. identical age-sex rates + different age structures -> identical values
#      (and the OLD stored-esp formula does NOT give that: negative control);
#   2. constant rates + an ageing stratum -> zero standardised change;
#   3. higher rates in every cell -> higher standardised rate;
#   4. strata within year/sex/dimd/qimd still come from the stored esp summary,
#      unchanged whether or not within-strata tables are also requested;
#   5. two_agegrps TRUE == FALSE for strata without an age axis;
#   6. empty cells: borrowed from the nearest band, counted, weight never
#      dropped, NA when too much is borrowed or nothing can be;
#   7. the all-cause-mortality-by-disease family;
#   8. argument validation, band maps, warnings for le_esp / xps_esp.

library(tinytest)
library(IMPACTncdEngland)
library(data.table)

restd <- IMPACTncdEngland:::restandardise_esp_within_strata
ESP <- IMPACTncdEngland:::.esp2013_by_lower_age()
AGEGRP <- sprintf("%02d-%02d", seq(30L, 95L, 5L), seq(34L, 99L, 5L))
SEX <- c("men", "women")
DIMD <- c("1 most deprived", "10 least deprived")
w_of <- function(agegrp) unname(ESP[as.character(as.integer(substr(agegrp, 1L, 2L)))])
W_TOTAL <- 2 * sum(w_of(AGEGRP))          # ages 30-99, both sexes
PRBL <- c(0.5, 0.025, 0.975)

# Cell rates: rising with age, higher in women; distinct in every band so a
# wrong borrowing would be visible.
base_rate <- function(agegrp, sex) {
  0.02 + 0.01 * match(agegrp, AGEGRP) + 0.03 * (sex == "women")
}
# The ESP-weighted mean of base_rate() * mult, i.e. the expected answer.
oracle <- function(mult = 1) {
  cc <- CJ(agegrp = AGEGRP, sex = SEX)
  sum(w_of(cc$agegrp) * base_rate(cc$agegrp, cc$sex) * mult) /
    sum(w_of(cc$agegrp))
}

# ---------------------------------------------------------------------------
# Fixture: scaled_up summaries and their esp twins.
#   pop(g)  : population of each row of the grid
#   rate(g) : cell rate of each row (prevalence of `chd`)
# ---------------------------------------------------------------------------
mk_grid <- function(mcs = 1:3, years = c(26L, 40L), eths = c("A", "B"),
                    dimds = DIMD, scns = "sc0") {
  CJ(mc = mcs, scenario = scns, year = years, agegrp = AGEGRP, sex = SEX,
     dimd = dimds, ethnicity = eths)
}
ID <- c("mc", "scenario", "year", "agegrp", "sex", "dimd", "ethnicity")

mk_sources <- function(g, pop, rate = function(g) base_rate(g$agegrp, g$sex),
                       drop = NULL) {
  g <- copy(g)
  g[, popsize := pop(g)]
  g[, r := rate(g)]
  if (!is.null(drop)) g <- g[!drop(g)]
  # wt_esp as the model builds it: the cell (year, agegrp, sex, dimd) sums to
  # the ESP weight of its age group, shared across the groups by population.
  g[, esp := w_of(agegrp) * popsize / sum(popsize),
    by = .(mc, scenario, year, agegrp, sex, dimd)]
  su <- function(p) g[, c(ID), with = FALSE][, `:=`(
    popsize = p, chd_prvl = p * g$r, stroke_prvl = p * g$r / 2)][]
  dm <- function(p) g[, c(ID), with = FALSE][, `:=`(
    popsize = p, chd_deaths = p * g$r * 0.1, stroke_deaths = p * g$r * 0.05,
    nonmodelled_deaths = p * 0.01)][]
  list(prvl_scaled_up = su(g$popsize), prvl_esp = su(g$esp),
       dis_mrtl_scaled_up = dm(g$popsize), dis_mrtl_esp = dm(g$esp))
}

# Populations: group A young (shrinking with age), group B old.
pop_young <- function(g) 1000 * exp(-0.15 * match(g$agegrp, AGEGRP)) *
  (1 + 0.1 * g$mc)
pop_mixed <- function(g) {
  i <- match(g$agegrp, AGEGRP)
  fifelse(g$ethnicity == "A", 1000 * exp(-0.15 * i), 300 * exp(0.05 * i)) *
    (1 + 0.1 * g$mc) * (1 + 0.5 * (g$dimd == DIMD[1L]))
}

# ---------------------------------------------------------------------------
# Harness: the REAL export_main_tables() and tbl_smmrs_core() on a stub.
# ---------------------------------------------------------------------------
# `bands = 95L` (no merging) by default here, so the invariance tests below
# compare against the exact 5-year ESP oracle; the default 80+ band has its own
# test in section 6i.
run_main <- function(sources, strata_esp, strata_ons = list("year"),
                     two_agegrps = FALSE, bands = 95L, thr = 0.01,
                     reads = NULL) {
  dir <- tempfile("espws_")
  dir.create(dir, recursive = TRUE)
  env <- new.env(parent = asNamespace("IMPACTncdEngland"))
  env$self <- list(design = list(sim_prm = list(logs = FALSE)))
  core <- Simulation$private_methods$tbl_smmrs_core
  environment(core) <- env
  env$private <- list(
    read_summary_dataset = function(summary_type, standardization) {
      if (!is.null(reads)) reads(paste0(summary_type, "_", standardization))
      s <- sources[[paste0(summary_type, "_", standardization)]]
      if (is.null(s)) NULL else copy(s)
    },
    tbl_smmrs_core = core
  )
  f <- Simulation$private_methods$export_main_tables
  environment(f) <- env
  f(prbl = PRBL, baseline_year = 2026L, output_dir = dir, tables_dir = dir,
    comparator_scenario = "sc0", two_agegrps = two_agegrps,
    strata_ons = strata_ons, strata_esp = strata_esp,
    esp_std_bands = bands, esp_std_max_imputed = thr)
  dir
}
med <- function(dt) {
  n <- grep("50", names(dt), value = TRUE)
  if (!length(n)) rep(NA_real_, nrow(dt)) else dt[[n[1L]]]
}
qcols <- function(dt) grep("%$", names(dt), value = TRUE)
# `file =` explicitly: a missing file must fail the expectation, not be run
# as a shell command (fread's default for a string with spaces).
rd <- function(dir, f) {
  p <- file.path(dir, f)
  if (file.exists(p)) fread(file = p) else data.table(disease = character(0))
}

ESP_ETH <- "prevalence by year-ethnicity (age-sex standardised).csv"

# ===========================================================================
# 1. Identical age-sex rates, different age structures -> identical values
# ===========================================================================
src1 <- mk_sources(mk_grid(), pop_mixed)
d1 <- run_main(src1, list(c("year", "ethnicity")))
t1 <- rd(d1, ESP_ETH)[disease == "chd_prvl"]
expect_equal(nrow(t1), 4L, info = "2 years x 2 groups")
expect_equal(t1[ethnicity == "A", med(.SD)], t1[ethnicity == "B", med(.SD)],
             tolerance = 1e-12, info = "same rates, different ages: A == B")
expect_equal(med(t1), rep(oracle(), 4L), tolerance = 1e-12,
             info = "value == ESP-weighted mean of the cell rates")
# All quantiles agree too (every iteration has the same rates).
expect_true(all(abs(as.matrix(t1[, qcols(t1), with = FALSE]) - oracle()) < 1e-12))
# Negative control: the OLD formula, sum(esp numerator)/sum(esp popsize) by
# year-ethnicity over the stored esp summary, separates the groups.
old1 <- src1$prvl_esp[, .(v = sum(chd_prvl) / sum(popsize)), by = .(mc, year, ethnicity)]
expect_true(old1[ethnicity == "B", mean(v)] - old1[ethnicity == "A", mean(v)] > 0.01,
            info = "negative control: the stored-esp formula is age-confounded")

# ===========================================================================
# 2. Constant rates + an ageing stratum -> zero standardised change
# ===========================================================================
pop_ageing <- function(g) {
  i <- match(g$agegrp, AGEGRP)
  slope <- fifelse(g$ethnicity == "A" & g$year == 40L, 0.05, -0.15)
  fifelse(g$ethnicity == "A", 1000 * exp(slope * i), 800 * exp(-0.05 * i)) *
    (1 + 0.1 * g$mc)
}
src2 <- mk_sources(mk_grid(), pop_ageing)
d2 <- run_main(src2, list(c("year", "ethnicity")))
ch <- rd(d2, "prevalence absolute change by year-ethnicity (age-sex standardised).csv")[
  disease == "chd_prvl"]
expect_true(all(abs(as.matrix(ch[, qcols(ch), with = FALSE])) < 1e-12),
            info = "ageing group, constant rates: zero standardised change")
old2 <- dcast(src2$prvl_esp[ethnicity == "A",
                            .(v = sum(chd_prvl) / sum(popsize)), by = .(mc, year)],
              mc ~ year, value.var = "v")
expect_true(all(old2[["40"]] - old2[["26"]] > 0.005),
            info = "negative control: the stored-esp formula shows a spurious rise")

# ===========================================================================
# 3. Higher rates in every cell -> higher standardised rate
# ===========================================================================
src3 <- mk_sources(mk_grid(), pop_mixed, rate = function(g) {
  base_rate(g$agegrp, g$sex) * fifelse(g$ethnicity == "A", 1.1, 1)
})
t3 <- rd(run_main(src3, list(c("year", "ethnicity"))), ESP_ETH)[disease == "chd_prvl"]
expect_true(all(t3[ethnicity == "A", med(.SD)] > t3[ethnicity == "B", med(.SD)]),
            info = "A higher in every cell -> A higher standardised")
expect_equal(t3[ethnicity == "A", med(.SD)], rep(oracle(1.1), 2L), tolerance = 1e-12)

# ===========================================================================
# 4. Strata within year/sex/dimd/qimd: the stored esp path, unchanged
# ===========================================================================
within <- list("year", c("year", "sex"), c("year", "dimd"), c("year", "qimd"),
               c("year", "sex", "dimd"))
seen4 <- character(0)
d4a <- run_main(src1, within, reads = function(x) seen4 <<- c(seen4, x))
d4b <- run_main(src1, c(within, list(c("year", "ethnicity"),
                                     c("year", "ethnicity", "dimd"))))
fa <- sort(list.files(d4a))
expect_true(length(fa) > 0L)
expect_true(all(fa %in% list.files(d4b)))
expect_equal(unname(tools::md5sum(file.path(d4a, fa))),
             unname(tools::md5sum(file.path(d4b, fa))),
             info = "within-axes files byte-identical with or without within-strata tables")
expect_true("prvl_esp" %in% seen4, info = "within-axes tables read the stored esp summary")
# ...and their values are the stored-esp formula, which (deciles equally
# weighted) differs from pooling the deciles by population.
t4 <- rd(d4a, "prevalence by year (age-sex standardised).csv")[disease == "chd_prvl"]
o4 <- src1$prvl_esp[, .(v = sum(chd_prvl) / sum(popsize)), by = .(mc, year)][
  , .(v = median(v)), keyby = year]
expect_equal(med(t4), o4$v, tolerance = 1e-12,
             info = "year table == sum(esp numerator) / sum(esp popsize)")
seen4c <- character(0)
invisible(run_main(src1, list(c("year", "ethnicity")),
                   reads = function(x) seen4c <<- c(seen4c, x)))
expect_false("prvl_esp" %in% seen4c,
             info = "with only beyond-axes strata the esp summary is not read")

# ===========================================================================
# 5. two_agegrps TRUE == FALSE when the strata have no age axis
# ===========================================================================
st5 <- list("year", c("year", "ethnicity"), c("year", "ethnicity", "dimd"))
d5a <- run_main(src2, st5, two_agegrps = FALSE)
d5b <- run_main(src2, st5, two_agegrps = TRUE)
f5 <- grep("[)]\\.csv$", list.files(d5a), value = TRUE)
f5 <- f5[!grepl("not standardised", f5)]
expect_true(length(f5) >= 10L)
expect_equal(unname(tools::md5sum(file.path(d5a, f5))),
             unname(tools::md5sum(file.path(d5b, f5))),
             info = "standardised tables identical under two_agegrps")

# ===========================================================================
# 6. Empty cells
# ===========================================================================
g6 <- mk_grid(mcs = 1:2, years = 26L, eths = "A", dimds = DIMD[1L])
# (a) women 95-99 missing in mc 2 only.
drop_a <- function(g) g$mc == 2L & g$agegrp == "95-99" & g$sex == "women"
s6a <- mk_sources(g6, pop_young, drop = drop_a)$prvl_scaled_up
r6 <- restd(s6a, c("year", "ethnicity"), "chd_prvl", bands = 95L, max_imputed = 0.01)
dg <- r6$diagnostics
expect_equal(dg[mc == 2L, c(n_empty, n_imputed, n_unimputable)], c(1L, 1L, 0L))
expect_equal(dg[mc == 2L, share_empty], 200 / W_TOTAL, tolerance = 1e-12)
expect_equal(dg[mc == 1L, c(n_empty, n_imputed)], c(0L, 0L))
expect_true(all(dg$published), info = "0.15% borrowed < 1%: published")
v6 <- r6$dt[mc == 2L, sum(chd_prvl) / sum(popsize)]
cc <- CJ(agegrp = AGEGRP, sex = SEX)
rr <- base_rate(cc$agegrp, cc$sex)
rr[cc$agegrp == "95-99" & cc$sex == "women"] <- base_rate("90-94", "women")
expect_equal(v6, sum(w_of(cc$agegrp) * rr) / W_TOTAL, tolerance = 1e-12,
             info = "the empty 95-99 cell carries the 90-94 rate, ESP weight kept")
# Weight is never dropped: every (iteration, stratum) carries the whole ESP.
expect_true(all(abs(r6$dt[, sum(popsize), by = .(mc, year)]$V1 - W_TOTAL) < 1e-9))
# (b) default 80+ bands: the merged band is not empty, nothing borrowed, but
# the 5-year diagnostics still report the empty group.
r6b <- restd(s6a, c("year", "ethnicity"), "chd_prvl", bands = 80L, max_imputed = 0.01)
expect_equal(r6b$diagnostics[mc == 2L, c(n_empty, n_imputed, n_empty_5y)], c(0L, 0L, 1L))
expect_equal(r6b$diagnostics[mc == 2L, share_empty_5y], 200 / W_TOTAL, tolerance = 1e-12)
expect_equal(r6b$diagnostics$esp_bands[1L],
             paste(c(AGEGRP[1:10], "80-99"), collapse = ", "))
# (c) ties go to the YOUNGER band: 60-64 men empty, 55-59 and 65-69 both there.
s6c <- mk_sources(g6, pop_young,
                  drop = function(g) g$agegrp == "60-64" & g$sex == "men")$prvl_scaled_up
r6c <- restd(s6c, c("year", "ethnicity"), "chd_prvl", bands = 95L, max_imputed = 0.2)
cell <- r6c$dt[mc == 1L]
rr <- base_rate(cc$agegrp, cc$sex)
rr[cc$agegrp == "60-64" & cc$sex == "men"] <- base_rate("55-59", "men")
expect_equal(cell[, sum(chd_prvl) / sum(popsize)],
             sum(w_of(cc$agegrp) * rr) / W_TOTAL, tolerance = 1e-12,
             info = "equidistant neighbours: the younger band's rate is used")
# (d) too much borrowed -> NA for that (year, stratum) in EVERY iteration.
g6d <- mk_grid(mcs = 1:3, years = c(26L, 40L), eths = c("A", "B"), dimds = DIMD[1L])
drop_d <- function(g) g$ethnicity == "B" & g$year == 40L & g$mc == 3L &
  g$sex == "men" & g$agegrp %in% AGEGRP[10:14]
src6d <- mk_sources(g6d, pop_mixed, drop = drop_d)
r6d <- restd(src6d$prvl_scaled_up, c("year", "ethnicity"), "chd_prvl")
expect_equal(r6d$na_mask, data.table(year = 40L, ethnicity = "B", key = c("year", "ethnicity")),
             info = "only (2040, B) fails")
expect_false(any(r6d$diagnostics[year == 40L & ethnicity == "B", published]),
             info = "...in every iteration, not just the sparse one")
expect_true(all(r6d$diagnostics[!(year == 40L & ethnicity == "B"), published]))
d6d <- run_main(src6d, list(c("year", "ethnicity")))
t6d <- rd(d6d, ESP_ETH)[disease == "chd_prvl"]
expect_true(all(is.na(as.matrix(t6d[year == 2040L & ethnicity == "B", qcols(t6d), with = FALSE]))),
            info = "masked stratum: every quantile column NA")
expect_false(anyNA(as.matrix(t6d[!(year == 2040L & ethnicity == "B"), qcols(t6d), with = FALSE])))
ch6 <- rd(d6d, "prevalence absolute change by year-ethnicity (age-sex standardised).csv")[
  disease == "chd_prvl"]
expect_true(all(is.na(med(ch6[year == 2040L & ethnicity == "B"]))))
# The NA must survive case fatality's setnafill(0).
ft6 <- rd(d6d, "case fatality by year-ethnicity (age-sex standardised).csv")
expect_true(nrow(ft6) > 0L)
expect_true(all(is.na(med(ft6[year == 2040L & ethnicity == "B"]))),
            info = "case fatality: masked, not published as 0")
expect_false(anyNA(med(ft6[!(year == 2040L & ethnicity == "B")])))
diagf <- file.path(d6d, "ESP standardisation diagnostics by year-ethnicity (main tables).csv")
expect_true(file.exists(diagf), info = "diagnostics written next to the tables")
if (file.exists(diagf)) expect_equal(nrow(fread(file = diagf)), nrow(r6d$diagnostics))
# (e) a stratum ABSENT from one iteration is NA, not silently dropped.
drop_e <- function(g) g$ethnicity == "B" & g$year == 26L & g$mc == 2L
r6e <- restd(mk_sources(g6d, pop_mixed, drop = drop_e)$prvl_scaled_up,
             c("year", "ethnicity"), "chd_prvl")
expect_equal(r6e$na_mask, data.table(year = 26L, ethnicity = "B", key = c("year", "ethnicity")))
expect_equal(r6e$diagnostics[mc == 2L & year == 26L & ethnicity == "B", share_empty], 1)
# (f) no band to borrow from (a sex absent from the stratum) -> NA.
drop_f <- function(g) g$ethnicity == "A" & g$year == 26L & g$sex == "women"
r6f <- restd(mk_sources(g6d, pop_mixed, drop = drop_f)$prvl_scaled_up,
             c("year", "ethnicity"), "chd_prvl", max_imputed = 0.99)
expect_true(all(r6f$diagnostics[year == 26L & ethnicity == "A", n_unimputable] == 11L),
            info = "the 11 women's cells (80+ bands) have nothing to borrow from")
expect_equal(r6f$na_mask, data.table(year = 26L, ethnicity = "A", key = c("year", "ethnicity")))
# (g) threshold 0: any empty cell masks.
r6g <- restd(s6a, c("year", "ethnicity"), "chd_prvl", bands = 95L, max_imputed = 0)
expect_equal(nrow(r6g$na_mask), 1L)

# ===========================================================================
# 6h. Other cell layouts
# ===========================================================================
# sex as a stratum: cells are bands only, one ESP population per sex.
r6h <- restd(src1$prvl_scaled_up, c("year", "sex", "ethnicity"), "chd_prvl",
             bands = 95L)
expect_true(all(abs(r6h$dt[, sum(popsize), by = .(mc, year, sex, ethnicity)]$V1 -
                      W_TOTAL / 2) < 1e-9))
v6h <- r6h$dt[, .(v = sum(chd_prvl) / sum(popsize)), by = .(sex, ethnicity)]
ow <- vapply(SEX, function(s) sum(w_of(AGEGRP) * base_rate(AGEGRP, s)) /
               sum(w_of(AGEGRP)), numeric(1))
expect_equal(v6h$v, unname(ow[v6h$sex]), tolerance = 1e-12)
# agegrp as a stratum (+ two_agegrps): equal sex weights within each band, and
# the broad group is the ESP-weighted mean of its 5-year bands.
d6i <- run_main(src1, list(c("year", "agegrp", "ethnicity")), two_agegrps = TRUE,
                bands = 80L)  # ignored: the age axis is a stratum, nothing merges
t6i <- rd(d6i, "prevalence by year-agegrp-ethnicity (age-sex standardised).csv")[
  disease == "chd_prvl"]
lo_grp <- AGEGRP[1:7]
o6i <- sum(rep(w_of(lo_grp), 2) * base_rate(rep(lo_grp, 2), rep(SEX, each = 7))) /
  (2 * sum(w_of(lo_grp)))
expect_equal(sort(unique(t6i$agegrp)), c("30-64", "65-99"))
expect_equal(med(t6i[agegrp == "30-64"]), rep(o6i, 4L), tolerance = 1e-12)
# A mask on 5-year groups is relabelled with the FULL map: masking only
# 95-99 must mask "65-99" (not mislabel it or fail on an empty lower group).
cte <- IMPACTncdEngland:::collapse_two_agegrps_esp
rm6 <- list(dt = data.table(agegrp = AGEGRP, popsize = 1),
            na_mask = data.table(year = 26L, agegrp = "95-99"))
expect_equal(cte(rm6, 65L)$na_mask, data.table(year = 26L, agegrp = "65-99"))
rm6e <- list(dt = data.table(agegrp = AGEGRP, popsize = 1),
             na_mask = data.table(year = integer(0), agegrp = character(0)))
expect_equal(nrow(cte(rm6e, 65L)$na_mask), 0L)
# contd (population-weighted means) -- the ESP-weighted mean of the cell means.
s6j <- copy(src1$prvl_scaled_up)[, .(mc, scenario, year, agegrp, sex, dimd,
                                     ethnicity, popsize, x_contd = chd_prvl / popsize)]
r6j <- restd(s6j, c("year", "ethnicity"), "x_contd", type = "mean", bands = 95L)
expect_equal(r6j$dt[, weighted.mean(x_contd, popsize), by = .(mc, year, ethnicity)]$V1,
             rep(oracle(), 12L), tolerance = 1e-12)

# The DEFAULT 80+ band: within it the rate is the stratum's own population-
# pooled rate over 80-99 (merging trades a little within-band confounding for
# fewer empty cells); below 80 the 5-year groups keep their ESP weights.
r6k <- restd(src1$prvl_scaled_up, c("year", "ethnicity"), "chd_prvl")
expect_equal(unique(r6k$diagnostics$esp_bands),
             paste(c(AGEGRP[1:10], "80-99"), collapse = ", "))
pk <- src1$prvl_scaled_up[mc == 2L & year == 26L & ethnicity == "B"]
pk[, old := as.integer(substr(agegrp, 1L, 2L)) >= 80L]
young <- pk[(!old), .(r = sum(chd_prvl) / sum(popsize)), by = .(agegrp, sex)]
oldb <- pk[(old), .(r = sum(chd_prvl) / sum(popsize)), by = sex]
o6k <- (sum(w_of(young$agegrp) * young$r) + sum(5000 * oldb$r)) / W_TOTAL
expect_equal(r6k$dt[mc == 2L & year == 26L & ethnicity == "B",
                    sum(chd_prvl) / sum(popsize)], o6k, tolerance = 1e-12,
             info = "80+: ESP weight 5000 per sex x the pooled 80-99 rate")

# ===========================================================================
# 7. All-cause mortality given disease
# ===========================================================================
run_acm <- function(sources, strata_esp, two_agegrps = FALSE) {
  dir <- tempfile("espws_acm_")
  dir.create(dir, recursive = TRUE)
  env <- new.env(parent = asNamespace("IMPACTncdEngland"))
  env$self <- list(design = list(sim_prm = list(logs = FALSE)))
  env$private <- list(read_summary_dataset = function(summary_type, standardization) {
    s <- sources[[paste0(summary_type, "_", standardization)]]
    if (is.null(s)) NULL else copy(s)
  })
  f <- Simulation$private_methods$export_all_cause_mrtl_tables
  environment(f) <- env
  f(prbl = PRBL, summaries_dir = dir, tables_dir = dir, two_agegrps = two_agegrps,
    strata_ons = list("year"), strata_esp = strata_esp, esp_std_bands = 95L)
  dir
}
fat <- function(agegrp, sex) 0.05 + 0.02 * match(agegrp, AGEGRP)
mk_acm <- function(src) {
  a <- function(p) src$prvl_scaled_up[, c(ID), with = FALSE][, `:=`(
    cases_chd = src$prvl_scaled_up$chd_prvl * p,
    deaths_chd = src$prvl_scaled_up$chd_prvl * p * fat(agegrp, sex))][]
  esp_share <- src$prvl_esp$popsize / src$prvl_scaled_up$popsize
  list(all_cause_mrtl_by_dis_scaled_up = a(1), all_cause_mrtl_by_dis_esp = a(esp_share),
       prvl_scaled_up = src$prvl_scaled_up)
}
acm1 <- mk_acm(src1)
d7 <- run_acm(acm1, list("year", c("year", "ethnicity")))
t7 <- rd(d7, "all-cause mortality given disease-year-ethnicity (age-sex-dimd standardised).csv")
o7 <- sum(w_of(cc$agegrp) * base_rate(cc$agegrp, cc$sex) * fat(cc$agegrp, cc$sex)) /
  sum(w_of(cc$agegrp) * base_rate(cc$agegrp, cc$sex))
expect_equal(med(t7), rep(o7, 4L), tolerance = 1e-12,
             info = "acm: ratio of the two directly standardised rates, same for A and B")
old7 <- acm1$all_cause_mrtl_by_dis_esp[, .(v = sum(deaths_chd) / sum(cases_chd)),
                                       by = .(year, ethnicity, mc)]
expect_true(diff(old7[year == 26L & mc == 1L, v]) > 0.01,
            info = "acm negative control: the stored-esp formula separates A and B")
y7 <- rd(d7, "all-cause mortality given disease-year (age-sex-dimd standardised).csv")
o7y <- acm1$all_cause_mrtl_by_dis_esp[, .(v = sum(deaths_chd) / sum(cases_chd)),
                                      by = .(mc, year)][, .(v = median(v)), keyby = year]
expect_equal(med(y7), o7y$v, tolerance = 1e-12,
             info = "acm within-axes table still from the stored esp summary")
expect_true(file.exists(file.path(d7, paste0(
  "ESP standardisation diagnostics by year-ethnicity ",
  "(all-cause mortality given disease).csv"))))
d7b <- run_acm(acm1, list("year", c("year", "ethnicity")), two_agegrps = TRUE)
f7 <- grep("standardised).csv$", list.files(d7), value = TRUE)
f7 <- f7[!grepl("not standardised", f7)]
expect_equal(unname(tools::md5sum(file.path(d7, f7))),
             unname(tools::md5sum(file.path(d7b, f7))),
             info = "acm: two_agegrps TRUE == FALSE without an age axis")
bad7 <- acm1
bad7$prvl_scaled_up <- bad7$prvl_scaled_up[-1L]
expect_error(run_acm(bad7, list(c("year", "ethnicity"))), "no population")

# ===========================================================================
# 8. Arguments, band maps, warnings
# ===========================================================================
vb <- IMPACTncdEngland:::validate_esp_std_bands
expect_silent(vb(80L))
expect_silent(vb(c(30, 40, 50, 60, 70, 80)))
expect_silent(vb(list(.default = 80L, "year-ethnicity-dimd" = c(30L, 50L, 70L))))
expect_error(vb("80"), "whole non-negative")
expect_error(vb(c(30, 30, 40)), "strictly")
expect_error(vb(82.5), "whole")
expect_error(vb(list(80L)), "NAMED")
expect_error(IMPACTncdEngland:::validate_esp_std_max_imputed(1), "\\[0, 1\\)")
expect_silent(IMPACTncdEngland:::validate_esp_std_max_imputed(0))
cb <- IMPACTncdEngland:::check_esp_std_bands_against_design
expect_silent(cb(80L, 30L, 99L))
expect_silent(cb(100L, 30L, 99L))
expect_error(cb(82L, 30L, 99L), "does not start")
expect_error(cb(c(40L, 60L), 30L, 99L), "first band starts at 40")
# One source of truth for the defaults: the public signature repeats the
# literals, pinned here to .esp_std_defaults; the internal methods take NULL.
dflt <- IMPACTncdEngland:::.esp_std_defaults
fe <- formals(Simulation$public_methods$export_tables)
expect_equal(fe$esp_std_bands, dflt$bands)
expect_equal(fe$esp_std_max_imputed, dflt$max_imputed)
for (m in c("export_main_tables", "export_all_cause_mrtl_tables")) {
  fm <- formals(Simulation$private_methods[[m]])
  expect_true(is.null(fm$esp_std_bands) && is.null(fm$esp_std_max_imputed), info = m)
}
bf <- IMPACTncdEngland:::esp_std_bands_for
expect_equal(bf(NULL, "year-ethnicity"), dflt$bands)
expect_equal(bf(list(.default = 85L, "year-ethnicity-dimd" = 75L), "year-ethnicity-dimd"), 75L)
expect_equal(bf(list(.default = 85L), "year-ethnicity"), 85L)
expect_equal(bf(list("x" = 75L), "year-ethnicity"), dflt$bands)
bm <- IMPACTncdEngland:::.esp_band_map(AGEGRP, 80L)
expect_equal(unique(bm[lo >= 80L, W]), 2500 + 1500 + 800 + 200)
expect_equal(unique(bm[lo >= 80L, band]), "80-99")
expect_equal(bm[lo == 30L, W], 6500)
bm10 <- IMPACTncdEngland:::.esp_band_map(AGEGRP, c(30L, 40L, 50L, 60L, 70L, 80L))
expect_equal(unique(bm10$band), c("30-39", "40-49", "50-59", "60-69", "70-79", "80-99"))
expect_equal(sum(unique(bm10[, .(band_lo, W)])$W), sum(w_of(AGEGRP)))
expect_error(IMPACTncdEngland:::.esp_band_map(AGEGRP, 82L), "inside")
expect_equal(nrow(IMPACTncdEngland:::esp2013_weights()), 21L)
expect_equal(sum(IMPACTncdEngland:::esp2013_weights()$wt_esp), 100000)
sp <- IMPACTncdEngland:::split_esp_strata(
  list("year", c("year", "qimd"), c("year", "ethnicity"), c("year", "agegrp", "sex", "dimd")))
expect_equal(length(sp$within), 3L)
expect_equal(sp$beyond, list(c("year", "ethnicity")))
uw <- IMPACTncdEngland:::esp_unfixable_strata_warnings
expect_equal(uw(list(le_esp = list("year", c("year", "sex", "dimd")),
                     xps_esp = list("year", c("year", "sex", "qimd")))), character(0))
w8 <- uw(list(le_esp = list(c("year", "ethnicity")),
              xps_esp = list("year", c("year", "ethnicity", "qimd"))))
expect_equal(length(w8), 2L)
expect_true(grepl("strata\\$le_esp", w8[1L]) && grepl("no age", w8[1L]))
expect_true(grepl("strata\\$xps_esp", w8[2L]) && grepl("year-ethnicity-qimd", w8[2L]))
# na_mask = NULL leaves a table untouched; a mask with an unknown column errors.
dd <- data.table(year = 1:2, v = c(1, 2))
IMPACTncdEngland:::.apply_na_mask(dd, NULL, "v")
expect_equal(dd$v, c(1, 2))
IMPACTncdEngland:::.apply_na_mask(dd, data.table(year = 2L), "v")
expect_equal(dd$v, c(1, NA))
expect_error(IMPACTncdEngland:::.apply_na_mask(dd, data.table(eth = "A"), "v"), "not in the table")

# Source-level: Simulation$new() builds its ESP table from esp2013_weights(),
# so the stored wt_esp and the within-strata standardisation share one
# definition. Needs the source tree.
source("helpers_project_root.R", local = TRUE)
root <- tt_project_root()
if (!is.na(root)) {
  sc <- readLines(file.path(root, "Rpackage/IMPACTncd_England_model_pkg/R/Simulation_class.R"))
  expect_true(any(grepl("tt <- esp2013_weights()", sc, fixed = TRUE)),
              info = "Simulation$new() uses esp2013_weights()")
}
