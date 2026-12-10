## IMPACTncdEngland is an implementation of the IMPACTncd framework, developed by Chris
## Kypridemos with contributions from Peter Crowther (Melandra Ltd), Maria
## Guzman-Castillo, Amandine Robert, and Piotr Bandosz.
##
## Copyright (C) 2018-2026 University of Liverpool, Chris Kypridemos
##
## IMPACTncdEngland is free software; you can redistribute it and/or modify it under
## the terms of the GNU General Public License as published by the Free Software
## Foundation; either version 3 of the License, or (at your option) any later
## version. This program is distributed in the hope that it will be useful, but
## WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
## FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more
## details. You should have received a copy of the GNU General Public License
## along with this program; if not, see <http://www.gnu.org/licenses/> or write
## to the Free Software Foundation, Inc., 51 Franklin Street, Fifth Floor,
## Boston, MA 02110-1301 USA.

# =============================================================================
# ESP 2013 standardisation WITHIN a table's own strata (2026-12-10)
# -----------------------------------------------------------------------------
# Why this exists
# ---------------
# `wt_esp` (Simulation_class.R, run_sim) gives every simulant the ESP 2013
# weight of its 5-year age group divided by the number of simulants in its
# (year, agegrp, sex, dimd) cell, counting ALL simulants together. The `*_esp`
# summaries are sums of `wt_esp`, and the table builders form every
# standardised value as sum(numerator) / sum(popsize) over the requested strata.
#
# That is a valid direct standardisation only when the table's strata lie
# WITHIN the axes the weight was normalised on -- year, agegrp (or age), sex,
# dimd and therefore qimd. For any other stratum (ethnicity, sha, ...) each
# (year, agegrp, sex, dimd) cell contributes its ESP weight multiplied by the
# GROUP's share of that cell, so every group is weighted by its own age
# structure relative to the whole population -- which also changes over time.
# The result is close to the crude rate with only whole-population ageing
# removed. On the 2026-12 Ethnicity run the "standardised" CMS >= 1.5
# multimorbidity prevalence put Bangladeshi below White in 2026 (23.3% vs
# 27.6%) although Bangladeshi prevalence is higher in every age band, and
# showed +6.8 pp of change to 2040 where a common standard gives +0.45 pp.
#
# What this does instead
# ----------------------
# For a table with a stratum outside those axes, the ESP numerators and
# denominators are REBUILT at table time from the `scaled_up` summaries,
# separately for every iteration, scenario, year and stratum level:
#
#   1. every axis that is neither a stratum nor a standardisation cell (e.g.
#      dimd in a year-ethnicity table) is pooled by ACTUAL population, i.e. by
#      summing the scaled_up counts -- so an ethnic comparison is NOT adjusted
#      for deprivation;
#   2. the cells are (standardisation band x sex). The bands are the 5-year
#      age groups, with the oldest merged from `esp_std_bands` (default 80, so
#      80-99 is one band); each band carries the sum of its groups' ESP 2013
#      weights, W;
#   3. each cell's rate is count / population (or, for a `*_contd` mean, the
#      population-weighted mean), and the rebuilt row is
#      popsize = W, value = W * rate.
#
# tbl_smmrs_core() and the by-disease family then form sum(value)/sum(popsize)
# exactly as before, which is now the ESP-weighted mean of the cell-specific
# rates (for ratio measures such as case fatality, the ratio of the two directly
# standardised rates -- the same definition the other ESP tables use). Nothing
# downstream changes: the per-iteration change-from-baseline, the contrasts and
# the quantiles run on these values unaltered. A standardised COUNT (QALYs,
# costs, cases prevented, ...) refers to one ESP 2013 population of the table's
# age range and sexes per stratum level.
#
# Sparse cells -- weight is never dropped
# ---------------------------------------
# Every stratum level of a table uses ONE fixed set of cells (all bands x all
# sexes of the design) in every year and iteration. A cell with no population
# keeps its weight and borrows the rate of the nearest non-empty band in the
# same iteration, scenario, year, stratum and sex (distance between band lower
# bounds; ties go to the YOUNGER band). Silently dropping it would remove its
# ESP weight, and because old-age cells fill in as a small group ages, that
# would re-create the very artefact this corrects.
#
# A (year, stratum level) is written as NA -- for every iteration and scenario
# together, so no quantile is ever taken over a self-selected subset of draws --
# when, in ANY iteration or scenario, more than `esp_std_max_imputed` (default
# 1%) of its ESP weight sits in empty cells, or a cell has no non-empty band to
# borrow from. With the default 80+ scheme every cell is at least 3% of the
# weight, so by default no imputed value is ever published; finer schemes allow
# the small oldest bands to be filled in. The per-iteration counts are written
# next to the tables as "ESP standardisation diagnostics by <strata> (...).csv".
#
# Tables whose strata lie within year, agegrp/age, sex, dimd and qimd keep the
# stored `*_esp` summaries and are byte-identical to before. Two families cannot
# be corrected from the summaries and are only warned about (see
# esp_unfixable_strata_warnings()): the life-expectancy summaries carry no age
# axis, and the exposure (xps5) tables are pre-aggregated with `wt_esp` during
# the simulation.
# Tests: test_esp_within_strata.R.
# =============================================================================


# esp2013_weights ----
# The 2013 European Standard Population, as used for `wt_esp`. ONE definition:
# Simulation$new() builds its `esp_weights` table from this, and the
# within-strata standardisation reads it, so the two can never disagree.
# Labels are CKutils::agegrp_name(0, 99): "<1", "01-04", "05-09", ..., "95-99"
# (the ESP's final band is 95+; the model's age range stops at 99).
esp2013_weights <- function() {
  data.table(
    agegrp = agegrp_name(0, 99),
    wt_esp = c(
      1000, 4000, 5500, 5500, 5500, 6000, 6000, 6500, 7000, 7000, 7000,
      7000, 6500, 6000, 5500, 5000, 4000, 2500, 1500, 800, 200
    )
  )
}


# .esp2013_by_lower_age ----
# ESP 2013 weights of the 5-year groups, named by their lower age ("0", "5",
# ..., "95"). The "<1" and "01-04" rows are summed into 0-4, which is the band
# the model's own to_agegrp(5, 99) uses.
.esp2013_by_lower_age <- function() {
  e <- esp2013_weights()
  lo <- c(0L, 1L, seq(5L, 95L, 5L))
  stopifnot(nrow(e) == length(lo))
  w <- tapply(e$wt_esp, (lo %/% 5L) * 5L, sum)
  stats::setNames(as.numeric(w), names(w))
}


# .esp_std_defaults ----
# THE defaults of `export_tables(esp_std_bands =, esp_std_max_imputed =)`. The
# internal methods default to NULL and resolve here; the public signature
# repeats the two literals for readability, and test_esp_within_strata.R pins
# them to this list so they cannot drift apart.
.esp_std_defaults <- list(bands = 80L, max_imputed = 0.01)


# .esp_std_axes ----
# The axes `wt_esp` is normalised on (year, agegrp, sex, dimd), plus those it
# covers by construction: `qimd` (a pair of deciles) and `age` (single years
# inside an agegrp). A table whose strata lie within these is standardised
# correctly by the stored `*_esp` summaries.
.esp_std_axes <- c("year", "agegrp", "age", "sex", "dimd", "qimd")

# The exposure (xps5) dataset is built by export_xps() with `wt_esp` directly,
# so its own "within" set is year, sex and qimd (it has no age axis at all).
.esp_xps_std_axes <- c("year", "sex", "qimd", "dimd", "agegrp20")


# esp_strata_beyond_axes ----
# The strata of ONE table entry that lie outside the `wt_esp` axes (character(0)
# when the stored ESP summaries standardise it correctly).
esp_strata_beyond_axes <- function(s, axes = .esp_std_axes) {
  setdiff(as.character(s), c(axes, "mc", "scenario"))
}


# split_esp_strata ----
# Split a family's ESP strata list into the entries the stored `*_esp`
# summaries handle (`within`) and the ones that must be standardised within
# their own strata (`beyond`). Order is preserved within each part.
split_esp_strata <- function(strata_list, axes = .esp_std_axes) {
  if (!length(strata_list)) return(list(within = list(), beyond = list()))
  beyond <- vapply(strata_list, function(s) {
    length(esp_strata_beyond_axes(s, axes)) > 0L
  }, logical(1))
  list(within = strata_list[!beyond], beyond = strata_list[beyond])
}


# esp_strata_label ----
# The key a table is known by in `esp_std_bands` and in the diagnostics file
# name: its strata joined by "-", in the order written (e.g.
# "year-ethnicity-dimd"). The main family's file names use the same join.
esp_strata_label <- function(s) paste(as.character(s), collapse = "-")


# validate_esp_std_bands ----
# STRUCTURAL check of `export_tables(esp_std_bands =)`, run in the parent. One
# entry is either
#   * a single whole number A: 5-year bands below A and one band from A upwards
#     (A at or above the oldest 5-year group means no merging at all), or
#   * a strictly increasing vector of band LOWER bounds, e.g.
#     c(30, 40, 50, 60, 70, 80) for 10-year bands with 80+;
# and the argument is one entry or a NAMED list of entries keyed by table label
# (esp_strata_label()), with an optional `.default`. Returns it unchanged.
validate_esp_std_bands <- function(x) {
  check_one <- function(e, where) {
    if (!is.numeric(e) || !length(e) || anyNA(e) || any(!is.finite(e)) ||
        any(e != round(e)) || any(e < 0)) {
      stop("`esp_std_bands`", where, " must be whole non-negative ages: a ",
           "single age from which the oldest 5-year bands are merged (e.g. 80), ",
           "or a strictly increasing vector of band lower bounds (e.g. ",
           "c(30, 40, 50, 60, 70, 80)). Got ", paste(deparse(e), collapse = " "),
           ".", call. = FALSE)
    }
    if (length(e) > 1L && any(diff(e) <= 0)) {
      stop("`esp_std_bands`", where, ": band lower bounds must be strictly ",
           "increasing. Got ", paste(e, collapse = ", "), ".", call. = FALSE)
    }
    invisible(TRUE)
  }
  if (is.list(x)) {
    nm <- names(x)
    if (!length(x) || is.null(nm) || any(!nzchar(nm)) || anyDuplicated(nm)) {
      stop("`esp_std_bands` given as a list must be NAMED, one entry per table ",
           "label (strata joined by '-', e.g. \"year-ethnicity-dimd\") plus an ",
           "optional `.default`; names must be unique.", call. = FALSE)
    }
    for (n in nm) check_one(x[[n]], sprintf("[[\"%s\"]]", n))
  } else {
    check_one(x, "")
  }
  invisible(x)
}


# validate_esp_std_max_imputed ----
validate_esp_std_max_imputed <- function(x) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 0 || x >= 1) {
    stop("`esp_std_max_imputed` must be a single share in [0, 1): the largest ",
         "fraction of a stratum's ESP weight that may be filled from a ",
         "neighbouring age band in any iteration before that stratum and year ",
         "are written as NA. Got ", paste(deparse(x), collapse = " "), ".",
         call. = FALSE)
  }
  invisible(x)
}


# check_esp_std_bands_against_design ----
# Parent-side, design-dependent half of the validation: every band bound below
# the design's oldest group must start a 5-year group (bands are formed by
# merging whole groups), and an explicit vector must start at or below the
# youngest group, or those ages would belong to no band.
check_esp_std_bands_against_design <- function(x, ageL, ageH) {
  entries <- if (is.list(x)) x else list(.default = x)
  for (n in names(entries)) {
    e <- as.integer(entries[[n]])
    inside <- e[e > ageL & e <= ageH]
    off <- inside[(inside - ageL) %% 5L != 0L]
    if (length(off)) {
      stop(sprintf(paste0(
        "`esp_std_bands`%s: %s does not start a 5-year age group (the design's ",
        "groups start at %d, %d, ...). Standardisation bands are formed by ",
        "merging whole 5-year groups."),
        if (n == ".default" && !is.list(x)) "" else sprintf("[[\"%s\"]]", n),
        paste(off, collapse = ", "), ageL, ageL + 5L), call. = FALSE)
    }
    if (length(e) > 1L && e[1L] > ageL) {
      stop(sprintf(paste0(
        "`esp_std_bands`%s: the first band starts at %d, above the design's ",
        "youngest age (%d), so ages %d-%d would belong to no band. Start the ",
        "vector at %d or below."),
        if (!is.list(x)) "" else sprintf("[[\"%s\"]]", n),
        e[1L], ageL, ageL, e[1L] - 1L, ageL), call. = FALSE)
    }
  }
  invisible(TRUE)
}


# esp_std_bands_for ----
# The band specification for the table labelled `label`: its own entry when
# `spec` is a named list that has one, else `.default`, else the package
# default (also for a NULL `spec`).
esp_std_bands_for <- function(spec, label) {
  if (is.null(spec)) return(.esp_std_defaults$bands)
  if (!is.list(spec)) return(spec)
  if (!is.null(spec[[label]])) return(spec[[label]])
  if (!is.null(spec[[".default"]])) return(spec[[".default"]])
  .esp_std_defaults$bands
}


# .esp_band_map ----
# One row per 5-year age-group label: its lower age `lo`, its ESP 2013 weight
# `w`, the lower age of the standardisation band it falls in (`band_lo`), the
# band's total weight `W` and a readable band label ("80-99").
#   collapse = FALSE: every group is its own band (used when the age axis is
#   itself a table stratum, so bands cannot be merged across strata).
.esp_band_map <- function(labs, bands = .esp_std_defaults$bands, collapse = TRUE) {
  labs <- sort(unique(as.character(labs[!is.na(labs)])))
  b <- .agegrp_bounds(labs)
  ew <- .esp2013_by_lower_age()
  w <- unname(ew[as.character(b$lo)])
  if (any(b$open)) {
    # An open "L+" group carries every ESP weight from L upwards.
    w[b$open] <- vapply(b$lo[b$open], function(l) {
      sum(ew[as.integer(names(ew)) >= l])
    }, numeric(1))
  }
  if (anyNA(w)) {
    stop("no ESP 2013 weight for age group(s) ",
         paste(sQuote(labs[is.na(w)]), collapse = ", "),
         ": the within-strata ESP standardisation needs 5-year groups that ",
         "start at a multiple of 5 between 0 and 95.", call. = FALSE)
  }
  lo <- b$lo
  band_lo <- if (!collapse) {
    lo
  } else if (length(bands) == 1L) {
    # 5-year bands below `bands`, one merged band from it upwards. A value that
    # falls INSIDE a group would have to split it.
    cut <- lo < bands & (is.na(b$hi) | bands <= b$hi)
    if (any(cut)) {
      stop(sprintf(paste0(
        "`esp_std_bands` = %s falls inside the age group(s) %s; it must start ",
        "a group (groups present start at %s)."),
        bands, paste(sQuote(labs[cut]), collapse = ", "),
        paste(lo, collapse = ", ")), call. = FALSE)
    }
    ifelse(lo >= bands, as.integer(bands), lo)
  } else {
    bands <- as.integer(bands)
    i <- findInterval(lo, bands)
    if (any(i == 0L)) {
      stop(sprintf(paste0(
        "`esp_std_bands` starts at %d, above the youngest age group present ",
        "(%s); every group must fall in a band."),
        bands[1L], labs[which(i == 0L)[1L]]), call. = FALSE)
    }
    # A bound inside a group would split it.
    cut <- vapply(bands, function(B) any(lo < B & (is.na(b$hi) | B <= b$hi)),
                  logical(1))
    if (any(cut)) {
      stop(sprintf(paste0(
        "`esp_std_bands` bound(s) %s fall inside an age group; every bound ",
        "must start a group (groups present start at %s)."),
        paste(bands[cut], collapse = ", "), paste(lo, collapse = ", ")),
        call. = FALSE)
    }
    bands[i]
  }
  m <- data.table(agegrp = labs, lo = lo, hi = b$hi, w = w,
                  band_lo = as.integer(band_lo))
  m[, W := sum(w), by = band_lo]
  m[, band := if (anyNA(hi)) paste0(min(lo), "+") else
                paste0(min(lo), "-", max(hi)), by = band_lo]
  setkeyv(m, "lo")
  m[]
}


# .esp_value_cols ----
# The numeric measure columns of a summary: every numeric column except
# `popsize` and the numeric KEYS (mc, year, age). Categorical keys (scenario,
# agegrp, sex, dimd, qimd, ethnicity, ...) are character or factor, so they are
# excluded by type; `extra_keys` adds any further key the caller knows about
# (e.g. a numeric stratum from strata_for_output).
.esp_value_cols <- function(dt, extra_keys = NULL) {
  keys <- unique(c("mc", "year", "age", "popsize", extra_keys))
  nm <- setdiff(names(dt), keys)
  nm[vapply(nm, function(n) is.numeric(dt[[n]]), logical(1))]
}


# .apply_na_mask ----
# Set the measure columns `cols` of `d` to NA on every row whose strata match a
# row of `na_mask` (the (year, stratum) combinations that cannot be
# standardised reliably). A no-op for a NULL or empty mask, so callers that
# never pass one are byte-identical to before.
.apply_na_mask <- function(d, na_mask, cols) {
  if (is.null(na_mask) || !nrow(na_mask) || !nrow(d) || !length(cols)) {
    return(invisible(d))
  }
  on <- names(na_mask)
  miss <- setdiff(on, names(d))
  if (length(miss)) {
    stop("internal: NA mask column(s) ", paste(miss, collapse = ", "),
         " are not in the table being masked.", call. = FALSE)
  }
  idx <- d[na_mask, on = on, which = TRUE, nomatch = 0L]
  if (!length(idx)) return(invisible(d))
  for (v in cols) set(d, idx, v, NA)
  invisible(d)
}


# restandardise_esp_within_strata ----
# Rebuild ESP-standardised numerators and denominators for ONE table whose
# strata lie (partly) outside the `wt_esp` axes. See the header of this file.
#
# @param dt A `scaled_up` summary: key columns (mc, scenario, year, agegrp,
#   [age], [sex], dimd, ...), `popsize` (weighted population of the cell) and
#   the measure columns `value_cols`. NOT modified.
# @param strata The table's strata (without mc / scenario), e.g.
#   c("year", "ethnicity").
# @param value_cols Measure columns to rebuild.
# @param type "sum" for counts (scaled by W / popsize) or "mean" for
#   population-weighted means (`*_contd`), which keep their value and get
#   popsize = W.
# @param bands Band specification for this table (see validate_esp_std_bands).
# @param max_imputed Largest share of a stratum's ESP weight that may sit in
#   empty cells in any iteration before that (year, stratum) is masked.
# @return A list:
#   dt          rebuilt rows (mc, scenario, strata, [agegrp], popsize = W,
#               value_cols), one per standardisation cell, ready for the
#               family's usual sum(value)/sum(popsize);
#   diagnostics one row per (mc, scenario, stratum level) -- see the header;
#   na_mask     the (strata) combinations to write as NA;
#   bands       readable description of the bands used.
restandardise_esp_within_strata <- function(dt, strata, value_cols,
                                            type = c("sum", "mean"),
                                            bands = .esp_std_defaults$bands,
                                            max_imputed = .esp_std_defaults$max_imputed) {
  type <- match.arg(type)
  strata <- setdiff(as.character(strata), c("mc", "scenario"))
  need <- unique(c("mc", "scenario", "popsize", "agegrp", strata, value_cols))
  miss <- setdiff(need, names(dt))
  if (length(miss)) {
    stop("within-strata ESP standardisation needs column(s) ",
         paste(sQuote(miss), collapse = ", "), " in the scaled_up summary.",
         call. = FALSE)
  }
  # When the age axis is itself a stratum, no band can be merged or borrowed
  # across strata: each stratum's cells are its sexes, weighted by its own
  # group's ESP weight.
  age_in_strata <- any(c("agegrp", "age") %chin% strata)
  cell_sex <- "sex" %chin% names(dt) && !"sex" %chin% strata
  sexes <- if (cell_sex) sort(unique(as.character(dt$sex))) else NULL
  # `agegrp` joins the unit when `age` is a stratum: it is a function of age
  # and supplies the ESP weight.
  unit <- unique(c(strata, if (age_in_strata) "agegrp"))
  grp <- c("mc", "scenario", unit)

  wmean <- function(v, w) {
    ok <- !is.na(v)
    if (!any(ok)) NA_real_ else sum(v[ok] * w[ok]) / sum(w[ok])
  }
  pool <- function(x, by) {
    if (type == "sum") {
      x[, lapply(.SD, sum), .SDcols = c("popsize", value_cols), keyby = by]
    } else {
      x[, c(list(popsize = sum(popsize)),
            lapply(.SD, function(v) wmean(v, popsize))),
        .SDcols = value_cols, keyby = by]
    }
  }

  # 1. Pool every axis that is neither a stratum nor a cell, by population.
  #    (Rows with no population add nothing to a sum or a weighted mean, so
  #    they are dropped AFTER pooling rather than by copying the whole summary.)
  by5 <- unique(c(grp, "agegrp", if (cell_sex) "sex"))
  p5 <- pool(dt, by5)
  p5 <- p5[popsize > 0]
  if (!nrow(p5)) {
    stop("within-strata ESP standardisation: the summary has no population.",
         call. = FALSE)
  }
  bm <- .esp_band_map(unique(dt$agegrp), bands, collapse = !age_in_strata)
  p5[bm, on = "agegrp", `:=`(band_lo = i.band_lo, w5 = i.w)]

  # 2. Diagnostics on the 5-year cells, before any merging.
  n_sex <- if (cell_sex) length(sexes) else 1L
  d5 <- p5[, .(w5_present = sum(w5), n5_present = .N), keyby = grp]

  # 3. Aggregate to the standardisation bands and take per-cell rates.
  byb <- c(grp, "band_lo", if (cell_sex) "sex")
  pb <- pool(p5, byb)
  if (type == "sum") {
    for (v in value_cols) set(pb, j = v, value = as.numeric(pb[[v]]) / pb$popsize)
  }

  # 4. The fixed grid: every unit present in the data (for that scenario, in
  #    any iteration) x every iteration of that scenario x every band x sex.
  #    A unit absent from an iteration is therefore 100% empty there -- caught
  #    by the NA rule below -- rather than silently missing from the quantiles.
  units <- unique(pb[, c("scenario", unit), with = FALSE])
  mcs <- unique(pb[, .(scenario, mc)])
  lev <- mcs[units, on = "scenario", allow.cartesian = TRUE]
  bw <- unique(bm[, .(band_lo, W)])
  if (age_in_strata) {
    lev[bm, on = "agegrp", `:=`(band_lo = i.band_lo, W = i.W)]
    cells <- if (cell_sex) data.table(sex = sexes) else data.table(.k0 = 1L)
  } else {
    cells <- if (cell_sex) CJ(band_lo = bw$band_lo, sex = sexes) else
      data.table(band_lo = bw$band_lo)
    cells[bw, on = "band_lo", W := i.W]
  }
  lev[, .k := 1L]
  cells[, .k := 1L]
  g <- lev[cells, on = ".k", allow.cartesian = TRUE]
  g[, .k := NULL]
  if (".k0" %chin% names(g)) g[, .k0 := NULL]
  g <- pb[g, on = byb]
  g[, .empty := is.na(popsize) | popsize <= 0]
  g[, .src := NA_integer_]

  # 5. Empty cells borrow the nearest non-empty band's rate (same iteration,
  #    scenario, stratum and sex; ties -> the younger band). Not possible when
  #    the age axis is a stratum: there is no other band within the stratum.
  em_idx <- which(g$.empty)
  if (length(em_idx) && !age_in_strata) {
    idg <- c(grp, if (cell_sex) "sex")
    ne <- g[!(.empty), c(idg, "band_lo", value_cols), with = FALSE]
    em <- g[em_idx, c(idg, "band_lo"), with = FALSE]
    iy <- ne[em, on = c(idg, "band_lo"), roll = Inf, which = TRUE]
    io <- ne[em, on = c(idg, "band_lo"), roll = -Inf, which = TRUE]
    dy <- em$band_lo - ne$band_lo[iy]
    do <- ne$band_lo[io] - em$band_lo
    src <- fifelse(is.na(iy), io,
                   fifelse(is.na(io), iy, fifelse(dy <= do, iy, io)))
    for (v in value_cols) set(g, em_idx, v, ne[[v]][src])
    set(g, em_idx, ".src", src)
  }

  # 6. Rebuilt rows: popsize = W, counts = W * rate (means keep their value).
  if (type == "sum") {
    for (v in value_cols) set(g, j = v, value = g$W * g[[v]])
  }

  # 7. Diagnostics per (iteration, scenario, stratum level).
  diag <- g[, .(n_cells = .N,
                n_empty = sum(.empty),
                share_empty = sum(W[.empty]) / sum(W),
                n_imputed = sum(.empty & !is.na(.src)),
                n_unimputable = sum(.empty & is.na(.src))),
            keyby = grp]
  diag[d5, on = grp, `:=`(n5_present = i.n5_present, w5_present = i.w5_present)]
  diag[is.na(n5_present), `:=`(n5_present = 0L, w5_present = 0)]
  if (age_in_strata) {
    diag[bm, on = "agegrp", w5_total := i.w * n_sex]
    diag[, n_cells_5y := n_sex]
  } else {
    diag[, w5_total := sum(bm$w) * n_sex]
    diag[, n_cells_5y := nrow(bm) * n_sex]
  }
  diag[, `:=`(n_empty_5y = n_cells_5y - n5_present,
              share_empty_5y = 1 - w5_present / w5_total)]
  # Rounding guard: a share computed as 1 - x/x can come out at -1e-16.
  diag[abs(share_empty_5y) < 1e-12, share_empty_5y := 0]

  # 8. The NA rule, per (year, stratum level) across iterations AND scenarios.
  fails <- diag[, .(fail = any(share_empty > max_imputed + 1e-12 |
                                 n_unimputable > 0L)),
                keyby = strata]
  diag[fails, on = strata, published := !i.fail]
  na_mask <- fails[(fail), strata, with = FALSE]

  band_desc <- paste(unique(bm[order(band_lo), band]), collapse = ", ")
  diag[, esp_bands := band_desc]
  keep_d <- c("mc", "scenario", strata, "esp_bands", "n_cells_5y", "n_empty_5y",
              "share_empty_5y", "n_cells", "n_empty", "share_empty",
              "n_imputed", "n_unimputable", "published")
  diag <- diag[, keep_d, with = FALSE]
  setkeyv(diag, c(strata, "scenario", "mc"))

  out_cols <- unique(c("mc", "scenario", strata,
                       if ("agegrp" %chin% strata) "agegrp",
                       "W", value_cols))
  out <- g[, out_cols, with = FALSE]
  setnames(out, "W", "popsize")
  list(dt = out[], diagnostics = diag[], na_mask = na_mask[],
       bands = band_desc)
}


# collapse_two_agegrps_esp ----
# The two_agegrps relabel for a within-strata rebuild `r` (the list returned by
# restandardise_esp_within_strata()). Only relevant when `agegrp` is itself a
# table stratum. The rebuild runs on the 5-year groups; relabelling afterwards
# is exact because each row already carries its own ESP weight, so the
# family's sum(value)/sum(popsize) over a broad group is the ESP-weighted mean
# over its 5-year groups. The NA mask is relabelled with the map built from the
# table's FULL set of groups -- collapse_two_agegrps() derives its labels from
# the groups present, which in a mask may be a few or none -- and a broad group
# is masked if any of its 5-year groups is.
collapse_two_agegrps_esp <- function(r, split_age = 65L) {
  if (!"agegrp" %chin% names(r$dt)) return(r)
  if (nrow(r$na_mask) && "agegrp" %chin% names(r$na_mask)) {
    m <- two_agegrp_map(unique(as.character(r$dt$agegrp)), split_age)
    r$na_mask[, agegrp := unname(m[as.character(agegrp)])]
    r$na_mask <- unique(r$na_mask)
  } else if ("agegrp" %chin% names(r$na_mask)) {
    r$na_mask[, agegrp := as.character(agegrp)]
  }
  collapse_two_agegrps(r$dt, split_age)
  r
}


# esp_unfixable_strata_warnings ----
# Warnings for the two ESP families the summaries cannot correct. Returns the
# messages (character(0) when there is nothing to warn about); export_tables()
# raises them in the parent.
#   le_esp:  the le / le60 / hle summaries are written without any age axis
#            (strata_noagegrp), so the cell rates cannot be rebuilt.
#   xps_esp: the exposure tables are aggregated with `wt_esp` inside run()
#            (export_xps(), the xps5 dataset), not from summaries/.
esp_unfixable_strata_warnings <- function(strata_cfg) {
  msgs <- character(0)
  fam <- list(
    le_esp = list(axes = .esp_std_axes,
                  why = paste0("the life-expectancy summaries carry no age ",
                               "axis, so the age-specific rates cannot be rebuilt")),
    xps_esp = list(axes = .esp_xps_std_axes,
                   why = paste0("the exposure means are aggregated with ",
                                "`wt_esp` during $run() (export_xps(), xps5), not ",
                                "from the summaries"))
  )
  for (f in names(fam)) {
    bad <- Filter(function(s) length(esp_strata_beyond_axes(s, fam[[f]]$axes)) > 0L,
                  strata_cfg[[f]])
    if (!length(bad)) next
    vars <- unique(unlist(lapply(bad, esp_strata_beyond_axes, axes = fam[[f]]$axes)))
    msgs <- c(msgs, sprintf(paste0(
      "strata$%s: the ESP-standardised table(s) by %s are NOT standardised ",
      "within %s. `wt_esp` is normalised on year, age group, sex and dimd ",
      "across ALL simulants, so each %s level is weighted by its own age ",
      "structure; %s, so this cannot be corrected at table time. The table(s) ",
      "are written as before -- use the non-standardised ones, or ",
      "age-specific ones, for comparisons between %s levels."),
      f, paste(vapply(bad, esp_strata_label, character(1)), collapse = ", "),
      paste(vars, collapse = "/"), paste(vars, collapse = "/"),
      fam[[f]]$why, paste(vars, collapse = "/")))
  }
  msgs
}


# esp_std_diagnostics_filename ----
esp_std_diagnostics_filename <- function(label, family) {
  paste0("ESP standardisation diagnostics by ", label, " (", family, ").csv")
}
