# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Critical Rules

- **NEVER delete files** from this repository unless the user explicitly instructs you to do so.
- **Always test your implementations.** Verify that changes work as expected before presenting them. Keep iterating until they do. Never deliver untested solutions expecting the user to test them.

## Project Overview

IMPACTncd_Engl is a **microsimulation framework** for modeling chronic disease impacts in England. It simulates disease progression and risk factor effects using synthetic populations to evaluate "what-if" policy scenarios against baselines.

**Core workflow**: Baseline scenario → Policy scenario(s) → Export summaries → Analysis

## Architecture

### R6 Class Hierarchy
Main classes in `Rpackage/IMPACTncd_England_model_pkg/R/`:
- **Design**: Loads/validates YAML config from `inputs/sim_design.yaml`
- **SynthPop**: Manages synthetic population data (persisted as `.fst` files)
- **Simulation**: Orchestrates runs, scenarios, multicore execution (split across 4 files: `Simulation_class*.R`)
- **Disease/Exposure/ExposureEffect**: Handle disease and exposure-specific logic

### Performance-Critical C++ Code
Located in `Rpackage/IMPACTncd_England_model_pkg/src/`:
- `IMPACTncd_sim.cpp` - Core disease simulation engine
- `simsmok.cpp` - Smoking simulation engine

### Data Flow
- **Inputs**: YAML config, `.fst` exposure distributions, CSVY relative risks in `inputs/`
- **Processing**: SynthPop generation → Baseline run → Scenario modifications → Disease simulation
- **Outputs**: `.fst` files in `output_dir` (configured in YAML, typically external storage)

## Common Commands

### Initial Setup
```r
source("global.R")  # Initializes environment, installs deps, builds local package
```
Package rebuilds automatically when source changes are detected.

**CKutils install routes (`IMPACTNCD_CKUTILS_INSTALL`).** `global.R` defines,
calls and removes `install_ckutils()`: `auto` (default) tries
`remotes::install_github()` over HTTPS and falls back to SSH
(`git@github.com:ChristK/CKutils.git`, system git) for networks that block HTTPS
to GitHub; `https` / `ssh` force one route. If every route fails but CKutils is
installed, it warns and continues (previously a GitHub outage stopped
`global.R`, because `install_github(force = FALSE)` contacts the API on every
run to compare SHAs). Two `remotes` traps it works around: **(a)** a failed
download or clone returns `NA` *silently* when `quiet = TRUE` rather than
erroring, so success means "no error **and** no `NA`"; **(b)**
`install_git()` cannot tell an SSH install from GitHub is current — it reads the
package name via `git archive --remote`, which GitHub refuses, so the name is
`NA` and it re-clones and recompiles on **every** run. The SSH route therefore
compares `git ls-remote <url> HEAD` with the installed `RemoteSha` itself and
calls `install_git()` only on a mismatch. A manual clone + `install_local()`
would be no better: it records no `RemoteSha` at all. The `github` and `xgit`
installs share `RemoteSha`, so switching routes never forces a recompile.
Tests (network + an SSH key registered with GitHub, so not CI):
`Rscript auxil/test_global_ckutils_install.R` (25 checks; its `[INFO]` line
reports whether (b) still holds).

### Download model data (required on a fresh clone)
Large input/simulation data is not in git — it lives on Zenodo (concept DOI
`10.5281/zenodo.20812409`, CC-BY-SA-4.0). Download once; no Zenodo token needed
(published data is public):
```r
IMPACTncd <- Simulation$new("./inputs/sim_design.yaml")
IMPACTncd$zenodo_connect()        # defaults to the published production record
IMPACTncd$zenodo_download_all()   # inputs + PARFs/RR (~13 GB)
```
See `vignette("zenodo_data_management")`. Data managers upload new versions with
`zenodo_upload_all(version = "...", publish = TRUE)` (requires `ZENODO_TOKEN`).

**Re-syncing PARF and RR caches (`zenodo_resync_simulation()`).** When a code change
re-keys the caches (as 70023aa's `.RNG_SEED_RULE` did for both), publish a new version
with `directories = c("parf", "rr")`: inputs are carried over server-side, only the
regenerated archives upload. Until 2026-12-02 the method selected the imported old
archives with `^(<dirs>)_`, which never matched **`rr.zip`** (a directory without
subfolders is archived as `<dir>.zip`), so an RR re-sync kept the old archive, skipped
the upload and stopped at the publish gate with a half-made draft; `.sim_archive_regex()`
now matches `<dir>.zip` and `<dir>_<prefix>.zip` (`test_zenodo_resync_targets.R`, which
runs the real method against a fake v1.0.2-shaped manager). **Order matters for RR:**
compiled RR tables are judged fresh ONLY by `source_hash` in the tracked
`simulation/rr_generation_record.csv` (their file names carry no key, unlike PARF
directories), so a record committed before the matching tables are published makes stale
tables read as fresh — publish the Zenodo version (and the data image built from it)
first, then commit/push the records.
**Zenodo v1.0.3** (2026-12-02, DOI `10.5281/zenodo.24751581`) is such a re-sync: the 22
PARFs and `rr.zip` regenerated for 70023aa's `.RNG_SEED_RULE` (v1.0.2's were keyed
without it, so every fresh setup — and every `--rm` container — rebuilt them), the 68
input archives carried over unchanged. Generated with main's code in an isolated fresh
root from the published inputs; draft re-downloaded and matched file by file (316/316);
a fresh root with the published archives regenerates nothing; Docker data image
`data.impactncdengl:1.0.3` (= `:latest`) built from it, then the records committed.
Work record (scripts + logs): `claude_process/release_2026-12-02/` (gitignored).

### Running Simulations
```r
source("global.R")
IMPACTncd <- Simulation$new("./inputs/sim_design.yaml")
IMPACTncd$del_logs()$del_outputs()$run(1:2, multicore = TRUE, "sc0")$export_summaries(multicore = TRUE)
```

**`export_summaries()` is incremental per iteration (fixed 2026-11-04).** It
used to hand its workers the iteration's POSITION in `mc_set` (1..k), not its
`mc` number, and to skip any `mc` already present in ONE marker summary
whatever scenarios it held, so adding iterations re-exported the first k and
`run("sc0")$export_summaries(); run("sc1")$export_summaries()` never summarised
`sc1`. Now `mcaggr = mc_set[i]` (`worker_index = i` only for the staggered start,
which applies to parallel workers only), and `summaries_status()` skips an
iteration only if, for every requested type, its marker
(`.summary_marker_dirs`) holds every scenario of its lifecourse AND every other
folder of the type has a file for the iteration (event-filtered folders such as
`hle_cmsmm1.5_*` may legitimately lack a scenario, so scenarios are checked on the
marker only). Because it now
really re-exports, it **stops** rather than risk existing summaries when: an
iteration to export has, in ANY folder of a requested type
(`.summary_type_dirs`), a scenario whose lifecourse was pruned (rewriting would
discard it; the message names types/folders and the narrower remedies, never
`del_summaries()`, which deletes every type and iteration); a summary file of a
requested type is unreadable (its scenarios cannot be checked); or any
requested age-shaped marker (`.summary_age_types`, incl. `cms`) differs from the
columns THIS call would write (derived from `strata_for_output`, checked even
when nothing needs exporting). `single_year_of_age` must be `TRUE`/`FALSE`, an
unknown `type` is an error, and `contd` is dropped from the check with a
**warning** (a message would vanish into `console.txt`) when the lifecourse has
no `_contd` column. It
cannot detect a stale summary whose scenario set is unchanged: `del_summaries()`
first after a design/input/code change. Tests:
`test_export_summaries_incremental.R` (35+ cases; it saves and restores the
session state it changes). Completeness reads EVERY folder of a type
(`.summary_type_dirs`, exact names, so a user's backup folder is ignored), so a
file deleted from any of them gets its iteration re-exported; a folder without a
`scenario` column (a design without `scenario` in `strata_for_output`) is
checked by `mc` only (so a scenario run afterwards for an already-exported
iteration is NOT picked up there: `del_summaries()` first). The age-shape refusal states the columns found and
expected, naming both possible causes (flag or `strata_for_output`); `strata_age`
is `unique()`d so `age` in `strata_for_output` no longer writes `age_1`.

**Per-scenario comparators.** `comparator_scenario` accepts either a bare name
(historical: everything else vs it — byte-identical output) or a **named vector**
mapping intervention -> comparator, with at most one *unnamed* element as the
default: `c("sc0", mult_base_prs = "mult_base_qrisk")`. A scenario can be both an
intervention and someone else's comparator; chains are legal, cycles rejected.
Exactly **one comparator per scenario**, which is what keeps `scenario` a unique
row key and lets `comparator` be attached *after* quantiling — so it never enters
the key vector `x`, a group-by, one of the ~9 positional `setnames()` calls, or a
filename. The map gate `.comparator_is_map()` is **syntactic**, never data-derived,
so the schema can't vary between families or reruns. In map mode the contrast
tables gain a `comparator` column and `comparators.csv` is written; validation
(unknown names, cycles, orphans, `comparator`/`.cmp__` collisions) runs up front in
the parent. Gotcha: at all five join sites `cmp` must come from the FULL table, not
`d`'s complement — under a map the two sets overlap. Index the map with
`as.character(scenario)`: a factor uses level codes and mis-maps silently.
Tests: `test_comparator_map.R`.

**CEA cost perspectives** (`cea = TRUE`), one file each: `societal`
(`total_cost`, already net of economic output), `healthcare` (`healthcare_cost`)
and `healthcare_socialcare` (`healthcare_cost + socialcare_cost` — NICE's NHS+PSS
reference case, and usually the one to quote for a UK appraisal). Custom `*_costs`
always join societal, and join BOTH narrower perspectives when named in
`custom_costs_in_healthcare`. A perspective whose required built-in columns are
missing is **skipped**, never silently degraded — otherwise a run without
`socialcare_cost` would publish `healthcare_socialcare` tables identical to the
`healthcare` ones. Tests: `test_cea_perspectives.R`.

**Multi-level discounting (`export_tables()`).** `qaly_discount_rate` /
`cost_discount_rate` take **vectors** (default `c(0, 3.5)`) paired element-wise
into discount *levels*; a length-1 rate recycles against a longer one. Every
level is reported side by side, tagged in a `discount` column, so one export
yields the undiscounted **and** the NICE-3.5% figures instead of two runs into
separate directories. Differential rates need equal-length vectors —
`qaly = c(0, 1.5)` with `cost = c(0, 4)` is 2 levels, **not** 4.
Discounting is **no longer CEA-only**: it also reaches `qalys` / `net_qalys` /
`costs` / `net_costs`. Prevalence, incidence, mortality and exposure tables carry
no `discount` column (they are rates and counts, not flows). The **main**,
**CEA** and (since 2026-08-13) **equity** tasks are passed `discount_levels`;
equity applies them per metric (see "Equity tables now carry `discount`" below).
Four things are load-bearing:
**(a)** `expand_discount_levels()` scales the **per-year** values *before* any
`cumsum()`, so the `_cuml` columns accumulate present values rather than
discounting an already-summed total.
**(b)** Rates are **paired** with each other but **crossed** with `wtp`, giving
`length(wtp) × nrow(discount_levels)` NMB rows; a threshold is a ratio of present
values, so it is never itself discounted, and `ICER` appears once per level
rather than once per threshold.
**(c)** `discount` is excluded from the filename key `str6`, so the *set of
files written* is identical however many levels are requested — the levels live
in rows, not filenames.
**(d)** Every entry point defaults to `build_discount_levels(0, 0)` when called
without levels, so an internal caller cannot silently acquire discounting.
⚠️ **Breaking for downstream readers** of the qalys / costs / net_* tables: they
gained a `discount` column and now carry one block of rows per level, so a reader
that assumed one row per (scenario, year, stratum) will double-count unless it
filters on `discount`. The `0%` rows reproduce the old undiscounted figures.
**Year arguments take a two-digit shorthand** (`19` = 2019), because the
summaries store short years. `baseline_year_for_change_outputs` had always been
promoted; `discount_from_year` was **not**, so `discount_from_year = 19` was read
as the year 19 AD — the exponent became `year - 19` ≈ 2000, `1/1.035^2000`
underflowed, and every discounted figure was published as **zero** with no error
or warning. Both now go through the single helper `promote_short_year()`, so the
promotion cannot be added to one year argument and forgotten for the other.
Ported from IMPACTncd_Japan; the four helpers' executable code is byte-identical
to that model's, but the currency defaults are not carried over (`wtp` stays
`c(25000, 35000)` GBP). Tests: `test_discount_levels.R`.

**Integer summaries silently truncate rates — `.promote_integer_measures()`.** Every
rate in `Simulation_class_tables.R` is one summed column divided by another, written
back with `:=`. The form decides whether that is safe: `d[, v := v/n]` replaces the
whole column and **promotes** it to double (harmless), but a **join-update**
`d[cases, on = ..., v := v/i.v]` writes into a *subset* of the existing column and must
coerce to its type — so an **integer** column truncates, turning a case-fatality rate of
0.034 into `0`. data.table only warns, and a table of zeros looks like a result.
Every division site in `tbl_smmrs_core()` and `export_all_cause_mrtl_tables()` is the
join-update form. `tbl_smmrs_core()` had always guarded; `export_all_cause_mrtl_tables()`
had not, and was protected only by the stock summaries happening to store counts as
`double` — a property of whoever wrote the parquet, not of this code. Both now call the
shared `.promote_integer_measures(dt, keys)`. Tests:
`test_integer_measure_promotion.R` (incl. the plain-vs-join `:=` distinction, and an
integer fixture that must equal a double one end to end).

**`two_agegrps` + `two_agegrps_split_age`.** `two_agegrps = TRUE` reports `agegrp`
as two coarse groups and writes to `tables2agegrps/`. The split is now an argument:
`two_agegrps_split_age` (default `65L` = the historical `30-64` / `65-99`). The group
labels are derived from the **data**, not hard-coded 30..99, so a run reporting ages
20-89 gets `20-64` / `65-89` and an open-ended top band gives `65+`. Core helpers:
`two_agegrp_map()` / `collapse_two_agegrps()` (`Simulation_class_tables.R`, next to
`add_qimd_from_dimd()` — it is the same kind of pure relabel-before-the-group-by, and
therefore exact for counts and for summed-numerator/summed-denominator rates; `equity`
is the exception, since it fits a *model*).
Until 2026-08-05 the flag was plumbed into only the **main** and **equity** tasks, so
`export_all_cause_mrtl_tables()` silently ignored it and published 5-year bands inside
`tables2agegrps/` — files **md5-identical** to their `tables/` namesakes. A silent
no-op, not an error. It now reaches every family whose summaries carry `agegrp`: main,
all-cause-mortality-by-disease, CEA and equity. Out of scope by construction:
`dis_characteristics` has no `agegrp` column, and the `xps` family uses `agegrp20`
(`30-49`/`50-69`/`70-89`/`90+`/`All`) — a different variable that 65 would cut in half.
⚠️ **Breaking for downstream readers** of `tables2agegrps/all-cause mortality given
disease-*agegroup*.csv` written before 2026-08-05: those were 5-year-band tables.
The split must fall *between* bands, never inside one — `62` is refused because it
would cut `60-64` — and must leave both groups non-empty; it need **not** start a band
that is actually present, so a locality with an empty band at the split still works.
Both checks run in the **parent** (`validate_two_agegrps_split_age()` structurally,
`check_two_agegrps_split_age()` against a projected arrow scan of `agegrp`), so a typo
fails in seconds rather than from inside a forked worker.
Tests: `test_two_agegrps.R`; production verification:
`auxil/verify_two_agegrps_on_real_output.R` (pins the 18 main-family files
byte-identical to what the old code published).
**Relabel AFTER any join, never before (case fatality, fixed 2026-12-09).**
`collapse_two_agegrps()` only relabels, so afterwards a table has several rows
per key. That is exact before a group-by, but a data.table join-update
(`absorb_dt()`, `x[i, v := i.v, on =]`) then silently gives each row the LAST
matching row's value. `export_main_tables()` relabelled both `dis_mrtl` and its
`prvl` denominator before joining them (since at least c428b9b, 2026-01-31), so
every `tables2agegrps/case fatality *.csv` divided each band's deaths by the
prevalence of the last band of its group. On the Ethnicity run the published
medians were off by a median factor of 0.5 (30-64) and 9 (65-99, some `Inf`;
lung cancer 2.81 vs 0.144), and the ESP tables (no age split) by a median 1.4x
(0.35-9.8x; `08_quantify_published_error.R`). `tables/` was unaffected. Now: join on bands, then relabel;
the loaded `prvl` is checked unique on the join keys (`stop()` otherwise). The
old fixtures had ONE band per group, so no duplicate keys arose and the bug was
invisible. `test_two_agegrps.R` section 7 uses all 14 bands, and 7a/7b/7d fail
on the pre-fix build. The other `two_agegrps` join sites (all-cause mortality by
disease, CEA) aggregate on the strata BEFORE joining, so their keys are unique.
With the fix, every non-`agegrp` table in `tables2agegrps/` is byte-identical to
its `tables/` namesake. Work record: `claude_process/ethnicity_tables2agegrps/`.

**Within-strata ESP standardisation (2026-12-10).** `wt_esp` (`run_sim`) is the
ESP weight of the age group / number of simulants in the (year, agegrp, sex,
dimd) cell, counting ALL simulants together. Summing it is a valid direct
standardisation only for strata WITHIN year/agegrp/age/sex/dimd/qimd
(`.esp_std_axes`). Within any other stratum (ethnicity, sha, ...) each cell
contributed its ESP weight times the group's share of the cell, so each group
was weighted by its own age structure. On the Ethnicity run, CMS >= 1.5
prevalence came out Bangladeshi 23.3% vs White 27.6% in 2026 (correct: 35.5% vs
26.0%), and the 2026->2040 change came out +6.8 pp vs +0.06 (correct: +0.4 vs
+1.0). Such `esp`/`mrtl_esp` entries are now REBUILT at table time from the
`scaled_up` summaries (`restandardise_esp_within_strata()`, new
`R/esp_within_strata.R`), per mc/scenario/year/stratum. Every non-strata,
non-cell axis is pooled by actual population (dimd in year-ethnicity: NOT
deprivation-adjusted). The cells are band x sex; the rebuilt rows have
`popsize = W_band`, `value = W_band * count/N`. The family's unchanged
sum/sum is then the ESP-weighted mean of the cell rates (for ftlt and acm, the
ratio of two directly standardised rates, as before). It is built in the main
family's ONS pass (reusing `tt_base`, ftlt variant after the prvl absorb) and
BEFORE `two_agegrps`. The acm family has no `popsize`, so it is joined from
prvl_scaled_up (uniqueness and no-NA checked). Within-axes entries still read
the stored `*_esp` summaries and are byte-identical; the esp summary is not
even read when there are none. File and column names are unchanged; the acm
label for year-ethnicity still says `age-sex-dimd` (dimd is pooled, not
equalised). A standardised COUNT (QALYs/costs/cpp) is per one ESP population of
the modelled ages per stratum level (133,000 for 30-99), whereas the within-axes
tables' counts scale with num_chunks x 10 deciles.
**Sparse cells:** one fixed cell set per table. `esp_std_bands` (default
`80L` = 5-year groups, 80-99 merged; also a vector of lower bounds, or a named
list keyed by `esp_strata_label()` with `.default`; unknown keys error in the
parent). An empty cell borrows the nearest non-empty band's rate (same
mc/scenario/year/stratum/sex; ties -> younger, via two rolling joins).
`esp_std_max_imputed` (default 0.01): a (year, stratum) is NA in EVERY mc and
scenario if any mc/scenario has more empty weight than that, or an unimputable
cell. It must be all-or-none: `fquantile_byid(na_rm = TRUE)` silently drops NA
draws. Every 80+ cell is >= 3% of the weight, so by default nothing borrowed is
published. The NA mask enters `tbl_smmrs_core(na_mask =)` on the per-mc values,
AFTER ftlt's `setnafill(0)` and before change/contrast/cumsum/quantile. Under
`two_agegrps` the mask is relabelled with the FULL map
(`collapse_two_agegrps_esp()`: `collapse_two_agegrps()` derives labels from the
groups present, so on a partial or empty mask it mislabels or errors). Each
table writes `ESP standardisation diagnostics by <strata> (<family>).csv` (per
mc/scenario/year/stratum: 5-year and band emptiness, n_imputed,
n_unimputable, published). Measured scheme choice (Ethnicity run, cmsmm1.5):
80+ moves year-ethnicity by <= 0.06 pp vs full 5-year bands; 10-year bands add
~+0.3 pp of spurious 2026-40 change for the young groups.
**Not correctable, parent warning:** `le_esp` (the le/hle summaries have no age
axis) and `xps_esp` (xps5 is aggregated with `wt_esp` inside `run()`; within set
year/sex/qimd) with such strata (`esp_unfixable_strata_warnings()`).
`esp2013_weights()` is now the single ESP definition (`Simulation$new()` uses
it). Tests: `test_esp_within_strata.R` (92; mutation proof
`claude_process/ethnicity_esp_std/07_verify_tests_bite.R`). Work record,
re-export and verification: `claude_process/ethnicity_esp_std/` (01-09).

**Baseline-only runs: turn off `cea` and `equity` explicitly.** Every contrast
(`cypp`/`cpp`/`dpp`/`net_qalys`/`net_costs`, all CEA tables, all equity indices)
needs an intervention arm, so with only `sc0` in the summaries none of those files
is written. The tasks are still *dispatched*, and — because the scenario list is a
property of the data, not of the arguments — each reads its summaries **before** it
can discover there is nothing to contrast: CEA loads `qalys` + `costs` (~3 GB), the
equity worker loads `incd`, `prvl`, `mrtl`, `qalys` in turn (~7 GB peak). Passing
`cea = FALSE, equity = FALSE` skips both reads and drops `length(tasks)` from 6 to
4, which also lowers the `min(length(tasks), clusternumber_export)` fork count.
Output is unchanged: those files never existed. In `export_main_tables()` the
per-metric working copy `tt <- copy(tt_base)` is taken **below** the same guard, so
a skipped comparison metric no longer duplicates the summary (it used to, ten times
per call). The copy must stay above the `two_agegrps` relabel and the ftlt
`absorb_dt()` — both mutate `tt` by reference, and dropping it makes the second
`ftlt` metric fail outright. Tests: `test_export_main_tables_working_copy.R`.
Memory profile: `auxil/diagnose_export_tables_memory.R`, `..._peak.R`,
`auxil/diagnose_skipped_workers.R`.

**Output column prefixes** come from `.tbl_col_prefixes()` (`Simulation_class_tables.R`),
one entry per metric, applied to every quantile column. The convention: a level metric
takes `<family>_rate_`/`_mean_`, and BOTH of its change variants take a prefix distinct
from the level and from each other, always containing `change` — that is what makes
`grep("change", names(dt))` a safe way to pick change columns downstream.
Every **relative** prefix is additionally unique across families. Two entries were
corrected on 2026-08-05, both publishing a name the values did not support:
**(a)** `ftlt_change_relative` mapped to `ftlt_rate_`, the *level* prefix — a
ratio-to-baseline (0.72 = 72% of the baseline year) under a name claiming to be a rate,
which also hid those six case-fatality tables from any name-pattern selection. Now
`ftlt_change_relative_`.
**(b)** `prvl_change_relative` and `incd_change_relative` both mapped to
`prct_change_relative_`, asserting a *percentage* where the value is a **ratio**
(`value / value[baseline_year]`: 1.0 = no change, 0.9 = a 10% fall). Taken literally that
understates every effect 100-fold while looking entirely plausible. Now
`prvl_change_relative_` / `incd_change_relative_`.
`abs_change_` is deliberately **not** renamed — an absolute change is exactly what that
name claims, so it is merely generic (shared by `prvl`/`incd`, disambiguated by the
filename), not wrong; the uniqueness test therefore covers relative only.
⚠️ **Breaking for downstream readers** of `*relative change by *.csv` written before
2026-08-05 — values are unchanged, only the column name.
Tests: `test_tbl_col_prefixes.R`.

**Life-expectancy tables (`life_expectancy = TRUE`, default) — new 2026-09-02.**
`export_summaries()` had always written `le`, `le60`, `hle_1st_cond` and
`hle_cmsmm1.5`, but **no table family read them**, so a run produced the summaries
and no CSV. `export_le_tables()` publishes all four in one file per
stratification (`life expectancy by <strata> (...).csv`), distinguished by a
`type` column, in both standardisations. Strata element names: `le_ons` /
`le_esp` (the vocabulary is now **ten**, not eight).
The values are **weight-averaged ages at an event**, not period life-table
expectancies: each summary is
`SELECT <strata>, SUM(w) AS popsize, SUM(age * w)/SUM(w) AS LE FROM lc_table
WHERE <condition>`, so `popsize` is the weighted **count of the rows meeting the
condition**, not a population: `all_cause_mrtl > 0 [AND age > 60]` for `le`/`le60`
(deaths), `"cmsmm1.5_prvl" = 1` for `hle_cmsmm1.5` (onset year), but
`cms_count = 1` for `hle_1st_cond` — every person-year with exactly one condition,
so it is **not** an onset age and its `popsize` is person-years. Collapsing over strata is therefore **exact** — the
weights are the denominators the means were formed with — but only as a
`weighted.mean(value, popsize)`; averaging or summing them is wrong. Each figure
carries `n_events` (median weighted count over mc) so a thin stratum is visible.
`two_agegrps` and discounting do not apply (no age axis in either mode; an age at
death is not a flow). `qimd` is derived from `dimd` as everywhere else.
Tests: `test_le_tables.R` (25). Production verification:
`claude_process/ineq_diag/verify_le_tables_on_real_output.R` (recomputes a cell
independently from the parquet; on the Ineq run the 2043 most-vs-least-deprived
LE gap goes 11.14 y in `sc0` to 4.38 y under `PW_*_scn`).

**Exposure quantiles (`export_xps_quantiles: yes`, default `no`) — new 2026-09-02.**
`export_xps()` only ever stored `weighted.mean` per exposure, so a *shift in
distribution* was unrecoverable from output — two scenarios can share a mean BMI
while only one thins the upper tail. With the flag on it additionally writes
`xps20_qnt` / `xps5_qnt` (long format: one row per exposure per probability,
probabilities from `xps_quantile_probs`, default the 5th-95th centiles), and
`export_xps_tables()` publishes `exposure quantiles by <strata> (...).csv`.
Off by default because it is not free, and **`xps_quantile_strata` is the knob
that decides how much**. Cost is ~linear in (stratifications) x (columns) and
**not** in the number of groups, so the 8 stratifications the *means* need are
what made it expensive. Measured end to end through `export_xps()` at the stock
England shape (n = 100,000 x 31 years, 18 exposure columns of which 4 are
indicators), against 8.6 s for the means alone:

| config | per call | added |
|---|---|---|
| all 8 mean stratifications, every column | 26.5 s | +17.9 s |
| default `list("year", c("year","qimd"))`, informative columns only | 13.3 s | **+4.7 s** |

For the 17-scenario x 100-iteration Ineq design over 10 cores that is **~3.4 h
-> ~0.5 h**. Three things get it there, all exact:
**(a)** `xps_quantile_strata` (Design-level, default the two above) — every
entry must contain `year` and may name only `agegrp20`/`sex`/`qimd`, validated
in the **parent**; the *default* is intersected with what is available rather
than validated, because a design whose `strata_for_output` omits `dimd` has no
`qimd` and a default must never be able to fail.
**(b)** indicator and constant columns are skipped — a quantile of `ets` /
`statin_px` / `smok_never` / `smok_active` can only return 0 or 1, so it says
nothing the mean does not. Detected with `range()`, **not** `unique()`: hashing
3M distinct doubles once per exposure cost more than the quantiles it saved.
They keep their means.
**(c)** the `all_cause_mrtl >= 0 & year >= init_year & age >= ageL` subset is
taken **once** and shared — xps20, xps5 and both quantile calls used a
byte-identical filter, i.e. three or four full copies of `sp$pop`. This also
made the means ~8% faster; verified byte-identical to the inline-subset form.
Adding more `xps_quantile_probs` is nearly free (the sort dominates), so widen
the probabilities freely and the stratifications sparingly.
Benchmarks: `claude_process/ineq_diag/bench_xps_quantiles{,_v2,_v3}.R`
(v2 decomposes the cost: 26 of 33 s was the per-group sort, only 6.9 s
data.table machinery; a sort-once formulation was tried and is only 1.4x, so
the readable `groupingsets` form was kept — the two agree exactly).
End-to-end check incl. the unchanged means:
`claude_process/ineq_diag/verify_xps_quantile_speedup.R`.
`weighted_quantile()` (`aux_functions.R`, exported) is the **inverse-CDF (type-1)**
weighted quantile. It is a thin wrapper over the internal
`.weighted_quantile_pre()`, which takes the weight cleaning already done — the
one implementation, so there is no second copy to drift, and `export_xps()`
hoists `!is.na(w) & w > 0` out of its per-exposure loop instead of repeating it
~18 times over the same weight vector (~20% of the quantile cost). A 300-case
fuzz test pins the hoisted path identical to the public one. It is — no interpolation, deliberately, because several exposures are
discrete (`active_days` 0-7, integer pack-years) and interpolation would publish
values the variable cannot take. Verified against `stats::quantile(type = 1)` and
for replication invariance (integer weights == repeating the values).
⚠️ **Quantiles are NOT additive** — unlike every count in `summaries/` and unlike
the means. They cannot be averaged across mc to get "the" quantile and cannot be
combined across strata. In the CSVs the row-level `prob` is a centile of the
*exposure*; the `xps_qnt_*` column names are *Monte Carlo* uncertainty on it.
Also fixed alongside: `export_xps()`'s "All"-marginal relabel looped over **every**
column, so a legitimately `NaN` exposure mean (a stratum with no ex-smokers, say)
had `"All"` coerced into a double column — `NA` behind a "NAs introduced by
coercion" warning on every run. Now restricted to the strata columns, so a `NaN`
stays `NaN` (both are `is.na()`; on disk it is now a float NaN rather than a null).

**`export_xps_tables()` was materially broken — four fixes (2026-09-02).** Found
by running the exposure family end to end for the first time (the Ineq run's
`xps/` had been emptied by `del_outputs()`, so nobody had seen its output).
All four were **pre-existing** and affected the exposure *means*, not just the
new quantiles:
**(a)** `year` was promoted twice. Every reader under `summaries/` does
`year := year + 2000L`, and that line was copied here — but `export_xps()`
already promotes the year before writing, so the tables published **4013-4043**.
Now via `promote_xps_year()`, which promotes only if `max(year) < 200`, so the
convention lives in one place and a mixed tree cannot publish two.
**(b)** `detect_filterable_vars()` tested `is.character()`, but these datasets
come back from parquet **dictionary-encoded as factors**. So it found nothing,
`filter_expr` fell back to `quote(TRUE)`, and **every stratification's file got
the whole dataset** — the year-only marginal averaged together with the
`agegrp20 x sex x qimd` cells, i.e. a mean of means instead of the marginal.
**(c)** Same root cause: files were written for stratifications the data cannot
support (`... by year-agegroup ...` whose `agegrp20` is entirely `"All"`), and
**(d)** `standardised_vars` came out empty, naming files `( standardised)`.
Fixing (b) exposed a fifth: the ESP label omitted `age`. The xps5 dataset is
age-standardised *by construction* (weighted by `wt_esp`, no age axis), so
`agegrp20` is not among its filterable columns and `age` could never appear —
understating every ESP filename (`(sex-qimd standardised)` for what is
age-sex-qimd) and leaving the fully-stratified one labelled with nothing.
`age` is now **stated** in that branch, not derived: it can never be one of the
strata there, so deriving it with a `setdiff` against them implied otherwise,
and a stray `agegrp20` in `strata$xps_esp` removed it — labelling an
age-standardised table `(sex-qimd standardised)`. Only the remaining axes are
derived. Matches the all-cause-mortality-given-disease and life-expectancy
families' `... (age-sex-dimd standardised).csv`; the main families' ESP labels
name only age and sex (`(age-sex standardised)`), checked on real output.
And a sixth, found by testing that stray config: naming a column the loaded xps
dataset lacks (`agegrp20` in `strata$xps_esp`) reached `keyby` and raised
``object 'agegrp20' not found`` **from inside a forked worker**, after the whole
dataset had been read. `xps_*` is exempt from `check_strata_columns()` (those
datasets are not built from `summaries/`, so the parent has nothing to check
against), which left this gap. `skip_missing_strata()` now warns and skips just
that stratification — the same answer the equity family gives.
⚠️ **Breaking for any reader of `exposures by *.csv`**: the years change by
-2000, the non-marginal files change value (they were averaging marginals in),
and most ESP filenames gain `age-`. Note `export_tables()` never wipes
`tables/`, so a re-export leaves the old wrongly-named files behind as orphans
— clear the directory or `del_outputs()` first.
Why the tests missed it: the fixture built its strata columns as **character**,
so `is.character()` succeeded there and failed in production; and its marginal
rows were the exact unweighted mean of their cells, so filtered and unfiltered
results coincided. The fixture now uses factors and a population-**weighted**
marginal, and asserts the two differ. Tests: `test_xps_quantiles.R` (387).

**Pack-years are reported among EVER-SMOKERS — `*_pop_curr_xps` (2026-09-02).**
`export_xps()` sets `smok_packyrs`/`smok_dur`/`smok_cig`/`smok_quit_yrs` to `NA`
for never-smokers (`smok_status_curr_xps == "1"`) and aggregates with
`weighted.mean(na.rm = TRUE)`, so those means are **conditional on ever having
smoked** — never-smokers are dropped from the denominator, not counted as zero.
Consequence, and the reason it looks like a paradox: a scenario that moves people
into never-smoking leaves a more heavily-smoking remainder, so **mean pack-years
RISES** while population-total pack-years falls. The conditional mean is also
`NaN` in a stratum with no ever-smokers, whereas a population mean is defined
everywhere. `smok_packyrs_pop_curr_xps`, `smok_dur_pop_curr_xps` and
`smok_cig_pop_curr_xps` now carry the population-weighted reading alongside
(never-smokers as 0), created before the `NA`s and picked up by the same
`_curr_xps$` grep, and dropped again before the lifecourse write. No companion
for `smok_quit_yrs`: a population mean over never- and current smokers alike,
neither of whom has years since quitting, would mean nothing.
Tests: `test_xps_quantiles.R` (52, incl. an end-to-end `export_xps()` run
asserting the conditional mean is blind to a scenario the population mean sees).

`export_tables()` turns the summaries into CSVs. Besides the main / mortality /
disease-characteristics / exposure / cost-effectiveness (`cea = TRUE`) tables, it also
writes **equity slope-index** tables (`equity = TRUE`, default): absolute (`AEI_total`,
`AEI_per100k`) and relative (`REI_rel`, `RII_ratio`) analogues of the Slope/Relative Index
of Inequality for cumulative CPP, CYPP, DPP and net QALYs across DIMD deciles (pro-poor sign
convention; MC iterations give the uncertainty), plus `total_benefit`, `fit_R2`, `n_mc` and
`p_pro_poor` columns. The estimator is the grouped-data weighted least squares of Kakwani,
Wagstaff & van Doorslaer (1997); `RII_ratio` is the Kunst–Mackenbach ratio of fitted extremes,
*not* Moreno-Betancur's RII (they criticise that formula; theirs is `exp(beta)` from a
log-linear model, impossible on a signed quantity). Three things bite:
**(a)** `AEI_total = SII * sum(PY)` is a *hypothetical* whole-population figure, **not** the
gap between the extreme deciles (~8x smaller) and not Cookson's published gap
(`* (J-1)/J^2`); it scales with total person-years, so it grows with the **horizon** as well
as with population — only `AEI_per100k`/`REI_rel` compare across localities, and even
`AEI_total` only compares at a fixed reporting year.
**(b)** Both relative indices are `NA` unless the fitted benefit is **positive** — with a
negative mean they invert, publishing a pro-poor result as pro-rich.
**(c)** `all_diseases_sum` excludes the design's umbrella conditions (incidence `type: 0`:
`dm`, `ctdra`, `cancer`) as well as `cms*`, via `umbrella_disease_names()` — summing an
umbrella beside its own components double-counts ~9.5% of events and distorts the slope.
The ridit reference population is selectable via
`equity_ridit_reference` (`"comparator"` default vs `"scenario"` — the latter violates
Cookson's equal-group-size precondition, so it is a sensitivity analysis; see the Renard 2019
decision support in the vignette). Core math lives in
`calc_equity_slope_indices()` / `export_equity_tables()` in `Simulation_class_tables.R`; see
`vignette("understanding_model_outputs")`.

**Person-years denominator (2026-08-13) — the numerator's exposure base must match.**
`B_k(T)` cumulates a flow over every year from `baseline_year`; it used to be divided by
`N_k(T)`, the **single reporting-year** population, and that failed the estimator's own
neutrality test. For a policy giving every living person the identical benefit each year,
`y_k = sum_t c(t) N_k(t) / N_k(T)` is systematically smaller for groups whose population
**grew** — and the more deprived deciles grow fastest in the ONS projection input (HFSS
England comparator, 2026→2043: +21.2% in the most deprived quintile vs +1.5% in the least).
So the estimator published a **pro-rich gradient out of demography alone**, growing with the
horizon, which distorted the *trend* as well as the level. `N` is now cumulative person-years
`cumsum(N)` over the same window, used for the ridit, the weights **and** the denominator —
all three must share the numerator's base or the invariance fails. Measured on the HFSS run
(`baseline_year = 2026`) the fix removes ~a third of the magnitude, sign intact: `AEI_total`
at 2043 −179,077 → −115,490 (35.5% artefact), and the share **grows with the horizon**
(15.5% at 2030 → 35.5% at 2043) — a trend distortion, not just a level shift.
Note the mirror-image trap the code had already avoided:
pinning `N` at `baseline_year` was rejected for reintroducing the same thing from the other
side. ⚠️ **Breaking**: every equity value changes, and `AEI_per100k` changes **units** (per
100k people → per **100k person-years** — which finally makes it comparable with a published
annual-rate SII, reversing the old vignette warning). Exact for an undiscounted stream;
second-order residual under discounting (a group whose person-years fall later genuinely
receives less present value per person-year — time preference, not artefact).
Tests: `test_equity_person_years_discount.R` (the neutral-stream fixture asserts exact zero
AND that the old formula gives −32 on the same fixture, so it can't pass on unfixed code).
Production verification: `claude_process/verify_equity_fix_on_nwl.R`.

**Equity tables now carry `discount` and `p_pro_poor`.** Discounting follows the same
per-metric rule as the main tables: `net_qalys` is a QALY flow → one block per
`qaly_discount_rate` level; `cpp`/`cypp`/`dpp` are counts the model never discounts → single
`"0%"` block. All four gain the column so the family shares one schema; levels live in rows,
not filenames; scaling is applied per-year **before** the cumsum. Gotcha: discounting is
**not** a uniform rescaling of a slope index — it re-weights the years making up the
cumulative benefit, so where the gradient changes sign over the horizon the discounted index
can in principle be *larger* in magnitude (it shrinks in all 18 years of the HFSS run, so
this is a caution, not a common case — but don't assume monotonicity).
`p_pro_poor` is the share of the same finite draws on the pro-poor side of each type's own
null: `> 0` for `AEI_*`/`REI_rel`, `> 1` for `RII_ratio`, `NA` for `total_benefit`/`fit_R2`.
It answers the *directional* question a percentile interval can't (HFSS 2043: median
−115,490 with a 95% interval of −269,921..+95,399, but `p_pro_poor = 0.07`).
⚠️ **Quote `p_pro_poor` from `AEI_total`/`AEI_per100k` ONLY.** On `REI_rel`/`RII_ratio` it is
biased **upwards (too pro-poor)** and is not a probability the policy is pro-poor. Not noise —
**selection**, so it does not shrink with more draws, and it is worst exactly when the
pro-rich signal is strongest. Mechanism: the relative indices are `NA` unless the fitted
benefit is positive, and the draws that fail that are overwhelmingly the steeply *pro-rich*
ones (a steep negative slope is what drags the fitted most-deprived end below zero) — so the
share is taken over a sample the pro-rich draws were filtered out of. Test fixture, 4 draws
(3 pro-poor, 1 pro-rich): `AEI_total` → `n_mc=4, p=0.75`; `RII_ratio` → `n_mc=3, p=1.00`.
Diagnosis: a relative index's `n_mc` **below** the absolute indices' `n_mc` is the tell, and
the shortfall is the number of dropped draws; equality is the only condition under which a
relative `p_pro_poor` is trustworthy. `AEI_total`/`AEI_per100k` never drop a draw.
`discount` is now in `.equity_reserved_vars`, so it cannot be a stratum.

**`strata_for_output` with both `dimd` and `qimd`.** The xps tables map `agegrp ->
agegrp20` and `dimd -> qimd` (exposures are reported in 20-year bands and quintiles).
That mapping is **many-to-one**, so listing both sides of a pair used to yield
`by = c(..., "qimd", "qimd")` and crash every parallel task of `run()` inside
`groupingsets()` with "Argument 'by' must have unique column names for grouping".
`xps_strata_from_output()` (`Simulation_class.R`) now de-duplicates it. Tests:
`test_xps_strata_from_output.R`.

**Deciles vs quintiles (any table family).** Every `strata` element accepts `qimd`
instead of `dimd`, and `qimd` need **not** be in `strata_for_output`: whenever a loaded
summary carries `dimd`, `add_qimd_from_dimd()` (`Simulation_class_tables.R`) relabels it
into quintiles and the caller's existing group-by does the collapsing. That is **exact** —
aggregations group-then-sum, so summing two deciles equals aggregating by quintile at
summary time, and rates follow since they are summed-numerator/summed-denominator *after*
the group-by. Putting `qimd` in `strata_for_output` changes no result, only file size
(it adds no grouping granularity). The converse is impossible: `dimd` strata need `dimd`
in the summaries, and are unavailable in the `xps_*` tables (export_xps writes those
quintile-based). Shared deprivation helpers: `.deprivation_vars`, `.deprivation_levels`,
`.dimd_to_qimd`, `deprivation_rank()` (errors on unrecognised labels rather than
silently mis-mapping). Tests: `test_qimd_derivation.R`.

**Single years of age (`export_summaries(single_year_of_age = TRUE)`).** Swaps
`agegrp` for `age` in the stratification (`strata <- strata_age` — one line,
`Simulation_class_summaries.R`), so **no** summary keeps `agegrp`: 20 of the 30
datasets gain `age`, the other 10 (`le`, `le60`, `hle_*`, `dis_characteristics`)
take `strata_noagegrp` and have neither in either mode. ~5x the rows (70 single
years vs 14 bands on the stock 30-99 design).
`export_tables()` merges `strata` over its defaults **by name only** — ten
independent keys (`ons`, `esp`, `mrtl_ons`, `mrtl_esp`, `disease_char`,
`xps_ons`, `xps_esp`, `le_ons`, `le_esp`, `equity`), whole-element replacement,
no coupling — and
two of them hard-code `agegrp`: `ons` (task 1 main, reused verbatim by task 5
CEA) and `mrtl_ons` (task 2). So overriding `ons` alone used to abort the export
with ``task 2 failed - "object 'agegrp' not found"`` — the message form
`keyby = eval(outstrata)` produces for a missing column, raised from inside a
forked worker after GBs were loaded, *after* the two agegrp-free defaults had
already been written.
Fixed 2026-08-18 by **`add_agegrp_from_age()`** (next to `add_qimd_from_dimd()`,
called at every one of the 9 summary-load sites): derives the bands from `age`
before any group-by, so the shipped `agegrp` defaults just work. Deriving, not
substituting `age` into the defaults — a substitution multiplies the group-by
~5x inside a worker already peaking in the tens of GB, and renames every file
whose strata name `agegrp`. Bands come from `CKutils::to_agegrp(dt, 5L, 99L, ...)`, the same
call `Simulation_class.R` used to build the column originally, with `min_age`
left data-derived so `ageL: 20` stays consistent; the column is **character**,
matching the on-disk type. Exact for counts and summed-num/summed-denom rates
(relabel-before-the-group-by, same argument as `qimd`); the converse is
impossible.
Also guards the top edge: `to_agegrp()` builds its age vector over
`max(actual, max_age)` but its LABELS from `max_age` alone, so on a design with
`ageH > 99` age 100 recycled onto the first band and was published as `30-34`
behind a "recycled with remainder" warning. The helper now extends `max_age` to
the data.
Three gotchas: **(a)** the denominator must be derived too — `pp_scaled` is
aggregated on the same strata before being joined to the numerator, so deriving
on one side only fails in *that* group-by with the same `object 'agegrp' not
found`. **(b)** the derivation must precede `collapse_two_agegrps()`, which
returns FALSE and does nothing when `agegrp` is absent. Every family had it right
except **equity**, which collapsed first — caught in review, fixed the same day.
That ordering is *silent* (a `tables2agegrps/` file md5-identical to its
`tables/` namesake — the 2026-08-05 signature) and worst in equity, because that
family fits a *model*: the two-group and 5-year-band fits are different
estimands, not a relabel. `check_two_agegrps_split_age()` also falls back to
deriving from `age`, so the parent-side probe is not silently skipped.
**(c)** `age` is a legal stratum but 5x the cells — `c("year","age")` is cheap,
`c("year","age","sex","dimd")` is ~347M rows post-melt.
Measured inflation of the summaries themselves: **exactly 4.99x the rows**,
2.90-5.05x the bytes (six main summaries, Gloucester single-year vs Wales banded;
`claude_process/measure_single_year_inflation.R`).
**None of this changes a banded run's output.** Verified by building the package
at the pre-change commit into a separate lib and diffing real output: full
`export_tables()` on Wales (banded, 204 files) and equity+CEA at both
`two_agegrps` settings on ineqCK (banded, 17 scenarios, 52 files) are **byte-
identical** old vs new. Scripts: `claude_process/verify_no_change_to_agegrp_runs.R`,
`..._equity_cea.R`, `claude_process/compare_agegrp_run_md5.R`.
Two parent-side guards were added alongside (2026-08-18), both for mistakes that
used to surface as ``task N failed - "object 'x' not found"`` from a fork:
`build_strata_config()` now **errors** on an element name outside the ten
(with a prefix-aware "did you mean" — `mrtl` -> `mrtl_ons`) instead of dropping
it silently, and `check_strata_columns()` errors on a stratum the summaries
cannot supply (the reverse case, `age` against a banded run, which is
underivable). The column check reads **schemas only**, applies the same
`qimd`-from-`dimd` / `agegrp`-from-`age` rules as the workers
(`.derivable_strata_columns()`), and flags a column only when it is missing from
**every** existing dataset that family reads — so it cannot fire where the
worker would have coped. Exempt by design: `xps_*` (not built from `summaries/`;
it filters pre-aggregated `"All"` rows) and `equity` (its per-table
warn-and-skip text is pinned by `test_export_equity_tables.R`).
Tests: `test_strata_validation.R` (43).

Known wart, not fixed: `cms` is passed both `strata` and `strata_age`, which the
flag makes the same vector, so `cms_score_*` and `cms_score_by_age_*` are
byte-identical (verified: 400 files, ~140 MB/run). The flag is recorded nowhere
on disk — the parquet schema is the only evidence of which mode ran.
Tests: `test_agegrp_derivation.R` (73 — mapping, no-ops, ordering vs
`two_agegrps` through the real main/acm/CEA/equity export paths, exactness vs a
natively banded fixture, ages above the top edge). Two meaningfulness proofs live
in the gitignored `claude_process/` and are therefore NOT in CI:
`verify_test_fails_without_fix.R` (neuters the helper; must reproduce
`object 'agegrp' not found`) and `verify_equity_ordering_regression.R` (rebuilds
the function with the pre-fix ordering; must publish 5-year bands).

**Equity strata + gradient axis.** Each entry of `strata$equity` is one table. Any
column the summaries carry (`strata_for_output`) can be an output stratum — the gradient
is fit *within* it, identically to filtering to that stratum and fitting without it.
Exceptions: `dimd`/`qimd` don't stratify, they *select the gradient axis* (deprivation is
consumed into the index); one token → that axis, both → one table per axis, neither →
`dimd` so the defaults keep their historical filenames. Enforced: `year` is required
(rows are cumulative-to-that-year against that year's reference population), `mc`/
`scenario` are reserved. The axis is echoed in a `gradient` column and (when the caller
wrote it) in the filename suffix, where `agegrp` is rewritten to `agegroup` as in every
other table family. `qimd` need not be in `strata_for_output` — it is
derived from `dimd` by the standard decile-pair collapse. The derived **counts** are exact
(counts are additive and the collapse preserves the ridit midpoint), but here — unlike every
other table family — a *model* is fit, so the **index** is invariant only under an exactly
linear gradient; under curvature the five-point and ten-point fits are different estimands
(a step-shaped gradient shifts the SII ~3.5%). The reverse is impossible. Unavailable
gradient/stratum columns and a missing comparator scenario raise `warning()`s, not
`logs`-gated messages, and skip only the affected table. `two_agegrps` collapses `agegrp`
here too. Tests: `test_equity_slope_index.R`, `test_export_equity_tables.R`.

### Testing
```r
tinytest::test_package("IMPACTncdEngland")
```

### Rebuild Documentation
```r
roxygen2::roxygenise("Rpackage/IMPACTncd_England_model_pkg")
```

### Docker Environment
```bash
./docker_setup/setup_user_docker_env.sh          # Interactive setup
./docker_setup/setup_dev_docker_env.sh           # Developer setup with mounted source
./docker_setup/docker_build_push.sh Dockerfile.IMPACTncdENGL --push  # Build/push images
./docker_setup/docker_build_push.sh Dockerfile.IMPACTncdENGL --commit origin/main  # a named commit
```

**`docker_build_push.{sh,ps1}` build ONE named commit (2026-12-02).** `--commit` /
`-Commit <ref>` (default `HEAD`): the build context AND the Dockerfile both come from
`git archive <commit>` — until then the context was `git archive HEAD` but `-f` read the
**working-tree** Dockerfile, so context and recipe could come from different commits, and
the prerequisite context was the working tree itself (untracked files included). Every
image is labelled `org.opencontainers.image.revision=<full sha>` (+ `.source`); an image
without it shows the label **inherited from `rocker/r-ver`** (`ca1defcc…`, a
rocker-versioned2 commit — the local `:main` of 2026-10-23 is an example), so a revision
label must always be checked against this repo, not just read. The trap moves up a layer
once the data image is labelled: the first CI `:main` built on `data.impactncdengl:1.0.3`
(a4998e2) inherited the DATA image's label (6ea8ad9). Since 2026-12-02 the model CI
(`build_push_impactncdengl.yml`) passes `GIT_COMMIT=${{ github.sha }}` — the Dockerfile's
git method checks that exact commit out (before, the in-build clone took the branch tip AT
BUILD TIME, possibly a later push; a commit missing from the clone now fails the build)
— and labels the image with the same sha. CI images also keep the clone's `.git`
(`git -C /IMPACTncd_England log -1` inside the image). Not yet labelled:
`build_model_via_commit.sh` images (they inherit the data image's label) and the CI
prerequisite image (rocker's) — editing that workflow re-triggers a prerequisite
rebuild, so it was left alone. Unknown/mistyped options, a missing value, a second Dockerfile, an
unresolvable commit or a Dockerfile absent at it are errors before Docker is contacted
(the `.ps1` needs `[CmdletBinding()]` for this). The `.ps1` now also derives the image
name from the Dockerfile (it used a fixed `impactncd-england-r-prerequisite` for every
image), keeps tag case, reads `.env` always and forwards `PREREQ_IMAGE`/`DATA_IMAGE`.
Tests (offline, fake docker on PATH, run in a throwaway clone):
`auxil/test_docker_build_push.sh [--variant sh|ps1]`.

**Three-layer images** (build in order): `prerequisite` (R env) → `data`
(prerequisite + ~13GB Zenodo data) → `impactncdengl` (data + model code). The
`data` layer is heavy (~33GB) and changes rarely, so it is built **locally** and
tagged by Zenodo version:
```bash
./docker_setup/build_push_data.sh   # auto-tags data.impactncdengl:<zenodo_ver> + :latest, pushes
```

**The image does NOT ship `scenarios/`.** Those drivers and their
`sim_design_*.yaml` are project-specific working files, and
`/IMPACTncd_England/scenarios` is where `setup_user_docker_env.sh -ScenariosDir`
bind-mounts the *user's* folder — a baked copy is shadowed exactly when it would
be used. The image keeps the path as an empty, world-writable mount point.
**Three** code-entry paths, **three** mechanisms — they are not interchangeable:
**(a)** the **copy** method is covered by `.dockerignore` (context filtering, so
the files never enter the `COPY` layer); **(b)** CI's **git** method clones
*inside* the build, where `.dockerignore` has no reach, so
`Dockerfile.IMPACTncdENGL` prunes `/tmp/repo/scenarios` in the **same `RUN`** as
the clone; **(c)** `build_model_via_commit.sh` (the containerd-GC-race fallback)
has neither a build context nor a Dockerfile — it pipes `git archive` into
`docker cp` — so the exclusion lives in its pathspec
(`git archive HEAD -- . ':(exclude)scenarios'`). Miss any one and that path
publishes an image unlike the other two.
Same-RUN matters in (b): an `rm -rf` in a later layer leaves the files in the
earlier one, still pushed and still extractable. Both (b) and (c) then assert the
folder is empty and **fail the build** if it is not, so a future overlay path
cannot silently re-add them. The CI workflow needs no filtering step of its own.
Verification (gitignored): `claude_process/test_docker_excludes_scenarios.sh` —
builds all three paths against `data.impactncdengl:local`, probes the copy-method
build *context*, and runs a negative control on the pre-change Dockerfile.

**That same asymmetry had already broken the copy method** (2026-07-02 →
2026-09-04, fixed): `.dockerignore` excludes `docker_setup/`, so the "Refresh the
container ENTRYPOINT" step could not find `docker_setup/entrypoint.sh` and every
`./docker_build_push.sh Dockerfile.IMPACTncdENGL` died there — while CI (clone)
and the commit fallback (`git archive`) sailed past, because neither filters
through `.dockerignore`. It stayed hidden because a failing layer-3 `docker
build` on this host is *documented* as the containerd GC race, whose fix is "use
`build_model_via_commit.sh`" — the same workaround absorbs both failures. Fixed
with a `!docker_setup/entrypoint.sh` negation. Rule of thumb: a `RUN` that reads
a repo file from inside the image must be checked against `.dockerignore`, not
just against git.

Downstream Dockerfiles parametrize their base via build-args
(`FROM ${DATA_IMAGE}` / `FROM ${PREREQ_IMAGE}`, default `:local`), so CI/other
builds point `FROM` at the pushed image (e.g.
`--build-arg DATA_IMAGE=chriskypri/data.impactncdengl:latest`) without
re-downloading from Zenodo. CI: `prerequisite` and `impactncdengl` build in
GitHub Actions; the model build pulls the data layers from Docker Hub.
If a layer-3 build trips the host containerd GC race
(`blob ... not found` at export), use `./docker_setup/build_model_via_commit.sh`.

## Code Conventions

### R Code Style
- **Always use data.table** for data manipulation (not dplyr/tidyverse)
- **Reference semantics**: Use `:=` for in-place modification, avoid copies
- **Memory efficiency**: Store integers as `integer` not `double`

### Column Naming
- `*_curr_xps` - Current exposure value
- `*_lagged` - Lagged/historical values
- `*_prvl` - Prevalence
- `*_incd` - Incidence
- `*_mrtl` - Mortality

### Key Exposure Variables (Primary Prevention)
In `synthpop$pop`:
- `bmi_curr_xps` - Body mass index (kg/m²)
- `sbp_curr_xps` - Systolic blood pressure (mmHg)
- `tchol_curr_xps` - Total cholesterol (mmol/L)
- `smok_status_curr_xps` - Smoking status (1=never, 2=occasional, 3=ex, 4=current)
- `smok_cig_curr_xps` - Cigarettes per day
- `alcohol_curr_xps` - Alcohol consumption (g/day)
- `fruit_curr_xps`, `veg_curr_xps` - Fruit/veg (g/day, 80g = 1 portion)
- `active_days_curr_xps` - Physical activity days per week

### Key Disease Variables (Secondary Prevention)
- `dm`, `t1dm`, `t2dm` - Diabetes
- `chd`, `stroke`, `af`, `hf` - Cardiovascular diseases
- `ckd`, `colorect_ca`, `prostate_ca`, `breast_ca`, `lung_ca`

### Scenario Definition Pattern
```r
IMPACTncd$update_primary_prevention_scn(
  function(sp) {
    sp$pop[year >= 23L, bmi_curr_xps := bmi_curr_xps * 0.9]  # 10% reduction
  }
)
IMPACTncd$run(1:n_runs, multicore = TRUE, "sc1")
```

**Deprivation-change scenarios**: if a scenario forces a simulant's `dimd`/`qimd`
(to model a deprivation-reduction policy), a forced `qimd` drives the modelled channel
(exposures, smoking) and a forced `dimd` drives the non-modelled channel only under
`parf_deprivation = "scenario"` (next paragraph), but ALL outputs
(lifecourse, summaries, tables, equity, xps) are stratified by each simulant's **original**
pre-scenario deprivation. The original is snapshotted before the scenario runs and restored
after `simcpp()` automatically (in `Simulation_class.R` `run_sim`); scenarios that don't
touch `dimd`/`qimd` are unaffected.

**`dimd` vs `qimd` are two different channels — `parf_deprivation` (2026-09-02).**
`qimd` keys **every** exposure distribution table (all 36 in
`inputs/exposure_distributions/`), the whole smoking sub-model (`simsmok.cpp`
reads `qimd`, and `qimd_sc` for its scenario variant) and the one RR stratified
by quintile, SBP on hypertension (`inputs/RR/sbp~htn.csvy`, looked up in
`set_rr()`): it is the **modelled** channel. `dimd` keys the cached PARF table (`simulation/parf/`), every
disease-burden input (`*_prvl`, `*_incd`, `*_ftlt`, `*_dur`), the per-decile
calibration factors `clbfctr` of `set_incd_prb()`/`set_mrtl_prb()`, the mortality
calibration multiplier `mrtl_clbr` (`inputs/mortality/mrtl_clb.fst`), the 72 of 147
RR files that are stratified by `dimd` (all disease-on-disease; no exposure RR is)
and `IMPACTncd_sim.cpp`'s stochastic disease-duration predictor: it is the
**non-modelled** channel — the part of the deprivation gradient the modelled
risk factors do not explain. Nothing in the modelled channel reads `dimd`
(checked 2026-12-02: no exposure table carries it). At run time `qimd` is read
by scenario code and by `set_rr()` for `sbp~htn` (`simsmok` runs at synthpop
generation), so a forced `qimd` moves hypertension under EITHER setting, even
in a scenario that regenerates no exposure. (An earlier note here said scenario
code was the only run-time reader; corrected 2026-12-03, when it had made a
"must equal sc0" control fail.)
`Disease$gen_parf()` recomputes nothing from a scenario's exposures; it reads the
cached table and **joins it with `on = .NATURAL`**, and `dimd` is one of those
keys. Its payload `p0 = mu * (1 - parf)` / `m0 = mu_mrtl * (1 - parf_mrtl)`
carries the *observed*, decile-specific rates, consumed positionally as
`private$parf$p0` in `set_incd_prb()` and `private$parf$m0` in `set_mrtl_prb()`
for the whole horizon. So **when** the join happens decides which decile's
background risk each simulant gets.
`update_primary_prevention_scn(fn, parf_deprivation = )` now states it:
`"original"` (default) — every `dimd` consumer sees the pre-scenario decile, only
the regenerated exposures act, and a `dimd` + `qimd` rewrite is **exactly** a
`qimd`-only rewrite; `"scenario"` keeps the forced `dimd` for the whole run and
transfers the non-modelled gradient too. Applied ONCE by `hold_original_dimd()`
(`aux_functions.R`), called in `run_sim` straight after the primary scenario's
row-identity check and before every `dimd` consumer (the `mrtl_clbr` lookup,
which therefore now happens AFTER the scenario, PARF join, initial prevalence,
`set_rr`, `set_incd_prb`, `set_mrtl_prb`, the secondary scenario, `simcpp`); no
swap back is needed, since outputs are restored from `dimd_orig`
after `simcpp` anyway. A **no-op** that leaves `sp$pop` untouched whenever
`dimd == dimd_orig`, so every scenario that does not model deprivation change
is bit-unaffected; `scenarios/Ineq/` is the only script in the repo that
rewrites deprivation.
⚠️ **This was a silent regression.** Commit `adbf762` (2026-04-28, "move
set_init_prvl() after the scenario") moved that block from *before* the scenario
to *after* it, so the framework began doing the re-join unconditionally. The Ineq
paper's "Modeled" and "Non-Modeled" arms differed **only** in that the
Non-Modeled one called `gen_parf()` itself after rewriting `dimd`; that call
became redundant and **both arms became the Non-Modeled arm**. Measured: 13 of 24
arm-pairs bit-identical in the production summaries, the rest differing by a mean
signed 1.7e-5 of either sign; population-mean COPD `p0` falls 35.6% from the join
timing alone (most-deprived decile to 0.39x its own value), residual all-cause
`m0` 17.0%; extreme-decile `p0` ratios reach 3.0x (COPD, psychosis) and 12 of 21
diseases differ >25%. Net QALYs went 4.9M -> 22.9M on the Modeled arm while the
Non-Modeled arm reconciled with the old figures once discounting was matched.
**GitHub issue #12 (fixed 2026-12-02): `"original"` used to stop short.** The
2026-09-02 fix swapped the original decile in only around `gen_parf()` +
`set_init_prvl()` (`with_original_dimd()`, now removed); `set_rr`,
`set_incd_prb`, `set_mrtl_prb` and `simcpp` still ran on the forced `dimd` — as
they had since long before `adbf762`. So `"original"` paired the original
decile's `p0`/`m0` with the forced decile's `clbfctr`. But `clbfctr(d) =
sum(mu)/sum(p0*RR)` over decile d's disease-free `init_year` rows is by
construction the factor that makes `p0(d)*RR` reproduce decile d's observed
incidence, so `p0(d)*clbfctr(d)` is ONE quantity, and the pairing gave a
background of neither decile. The old note here that `clbfctr` "≈1, so
second-order" was **wrong**: measured (stock design, n = 50k, 1 mc) incidence
`clbfctr` runs 0.53 (CKD) to 2.2 (asthma, women) with a deprivation gradient;
a decile-1 -> 10 mover's incidence was scaled by 0.84-0.91 for the
self-dependent conditions (asthma, pain, alcpr, andep, constipation), 1.20 for
lung cancer in women, 1.14 dementia (women); non-modelled mortality (men) by
1.14. Rates without a PARF (`mu` of ra/helo/ibs/t1dm/ctd, `mu2` of
ra/t1dm/ctd, `mu1` of 10 diseases) took the forced decile's WHOLE observed rate.
The mirror-image defect, fixed in the same PR: `mrtl_clbr`
(`inputs/mortality/mrtl_clb.fst`, keyed by `dimd`, multiplies case fatality) was
looked up BEFORE the scenario, so `"scenario"` kept the original decile's value
— a material bias: decile 10's multiplier is a median 0.71x decile 1's (5th-95th
percentile 0.53-1.59 over 2026-43, ages 30-99), so decile-1 movers kept a
case-fatality multiplier ~1.4x too high. It is now looked up right after the
hold. So the Ineq **Modelled AND Non-Modelled** arms made before 2026-12-02
need re-running; the baseline is unaffected (bit-identical). Measurement
scripts: `claude_process/issue12/` (gitignored).
A third defect, same PR (found 2026-12-03 on the Ineq arms): under
`"scenario"`, `set_init_prvl()` counted (`ncases`) and reallocated
(`select_wrswor_by()`) the initial prevalent cases within the prevalence
table's strata, keyed on the FORCED `dimd`, so entrants moved into a decile
shared its residents' strata and -- carrying larger weights, since their
lagged exposures are their old quintile's for years -- drew cases away from
them: never-moved least-deprived entrants' anxiety/depression prevalence at
entry 13.4% -> 12.0% (UE Non-Modelled, n = 20k), and never-moved simulants'
lifecourse differed from sc0 in every Non-Modelled arm (0 rows in every
Modelled one). `init_prvl_alloc_strata()` (`aux_functions.R`) adds the
pre-scenario decile `dimd_orig` to the ALLOCATION strata whenever some row's
`dimd` was forced (never the prevalence look-up: movers get their new decile's
prevalence); a no-op in the baseline, under `"original"` and for every scenario
that leaves `dimd` alone. `dimd_orig` is buffered with `dimd` in the
`init_year - 1` buffer so the two stay comparable. Ineq Non-Modelled arms made
before 2026-12-03 need re-running. `auxil/verify_parf_deprivation_original.R`
cannot see it (its arms change everyone's exposures, so nobody is "never
moved"); the real-model check is the gitignored
`claude_process/issue12/ineq_rev/run_ineq_rev_small.R` (check S: never-moved
simulants' lifecourse == sc0 in the Non-Modelled arms; on the pre-fix build
3.5k-6.5k rows differ).
Tests: `test_parf_deprivation.R` (79: the reset and its no-op conditions; replays
of the PARF, `clbfctr` (`absorb_dt`) and direct-rate joins with a pre-fix
negative control; issue test 4 in miniature; structural pins that the hold
precedes every `dimd` consumer in `run_sim`; section 5, the allocation strata:
the helper's conditions, a replay of the count-and-reallocate step in which
never-moved simulants equal the baseline with the fix and lose cases with the
old strata, and pins on `set_init_prvl()`). Meaningfulness proof (gitignored,
not in CI): `claude_process/issue12/verify_tests_bite.R` — a no-op helper, a hold
moved to just before `simcpp`, a dropped hold, and `mrtl_clbr` looked up before
the scenario again each produce failures.
Real-model verification: `Rscript auxil/verify_parf_deprivation_original.R
<label> --base-dir=<dir> [--root=] [--lib=] [--compare-to=<label>]
[--changed=] [--compare-only]` (issue tests 1-4 as checks A-H plus E2 for
`mrtl_clbr`; on a pre-fix build A, B, the `"original"` half of E and the
`"scenario"` half of E2 must fail).

**RNG restore in `run_sim` (2026-09-02).** Both scenario hooks saved
`rs <- .Random.seed` and restored with `set.seed(rs)`. `set.seed()` keeps only
`rs[1]` — the RNG **kind** code, a constant (10403) — so this silently reseeded
the base-R stream from one fixed value after every scenario and every iteration
instead of restoring it. Now `assign(".Random.seed", rs, envir = globalenv())`,
the idiom `Disease_class.R`'s `with_random()` already used. Result-neutral in
current code: every base-R consumer downstream sets its own seed (`runif`
inside `with_random()`; the `set.seed()` calls in `set_init_prvl()`'s type > 1
branch are kept for the same reason, although since issue #8 nothing there
consumes the base-R stream), and `dqrng` — which the C++ engine uses — was always
restored correctly via `dqrng_set_state()`. Audit:
`claude_process/ineq_diag/audit_base_rng_consumers.R`. One exception: if a PARF
cache is **missing**, `gen_parf_files()` now draws from a different stream, so
regenerate PARFs before a comparison intended to be bit-exact.

**Initial prevalence and common random numbers (issue #8, 2026-10-22).** A
scenario acting only from `sc_year` must reproduce `sc0` *exactly*, pid by pid,
in every year before `sc_year` — and did not. `set_init_prvl()` reallocated
initial prevalent cases with `wrswoR::sample_int_expj()` once per stratum
(`by = strata`) on ONE base-R stream, and `sample_int_expj()` consumes a
data-dependent number of variates. Synthpop pids put every future entrant
before every `init_year` simulant, so the entrant strata (`year > init_year`,
`age == ageL`) are visited first; a scenario touching entrants from `sc_year`
on (their exposures → `disease_wt`; under `parf_deprivation = "scenario"` their
`dimd` → stratum, `mu`, `ncases`) re-drew **which** `init_year` simulants were
prevalent, per-stratum counts preserved. Second channel: the duration draw was
`dqrunif(.N)` over the *prevalent rows only*. The calibration factors `clbfctr`
(aggregated over `init_year` prevalence by `dimd, sex`) then spread it to
everyone's 2013 incidence and mortality. Measured on the real model
(`auxil/verify_init_prvl_crn.R`, n = 20000, `sc_year` 2015, 2 mc): 0.2–44% of
pre-2015 person-years differed under an exposure-only scenario and ~75% under
forced `dimd`; a no-op scenario matched exactly. After the fix: **0** differing
rows in every cell. Introduced by `adbf762` — the `init_year - 1` buffer
protects `init_year` rows' *inputs*, not their *random numbers*.
Fix: every random number in `set_init_prvl()` is drawn for **every row**, in row
order, straight after a `dqset.seed()` — streams `mc*10+1` Bernoulli, `+3`
reallocation keys (`dqrexp`), `+2` duration, `+4` diagnosis (all types; type
0/1 used to inherit the previous disease's stream). Reallocation goes through
`select_wrswor_by()` (`aux_functions.R`): key = `E / disease_wt`, keep the
`ncases` smallest per stratum — Efraimidis–Spirakis, i.e.
`wrswoR::sample_int_rank()` vectorised, the same law as `sample_int_expj()` and
`sample.int(prob =)`. `run_sim()` now **stops** if, after the primary scenario,
the key is not `(pid, year)` or any row's `(pid, year)` differs (deep copies of
both columns are taken before the scenario — `data.table` reorders in place, so
a plain reference would follow the change), since positional CRN depends on it.
Gotchas: **(a)** never `.I` inside `j` after an `i` subset with no `by` — it is
`1..k`, not row numbers, and silently restores subset indexing; use `which()`.
**(b)** `.N` inside `i` *is* `nrow(x)`, so `DT[cond & dqrunif(.N) < p]` is
positional — but only from a data-independent stream position. **(c)**
`sample_int_expj()` never validates weights (NA/negative/Inf always selected,
zero weights returned); `select_wrswor_by()` errors instead.
⚠️ **Breaking:** the initial prevalent set and durations of every incidence
type ≥ 2 disease are re-drawn — statistically equivalent, not bit-identical —
and so is the initial `*_dgns` draw of every disease whose
`diagnosis$probability < 1` (none in the stock design).
Never mix pre- and post-2026-10-22 runs in one comparison; re-run the baseline
with the scenarios. Tests: `test_init_prvl_crn.R` (54, incl. a negative control
with the old pattern and a tripwire on the inline per-row draws). Production
verification: `Rscript auxil/verify_init_prvl_crn.R <label>
--base-dir=<dir> [--rebuild]` (or set `IMPACTNCD_VERIFY_DIR`; ~7.5 min, 2
cores; five arms incl. the negative control `noop_future`; `dimd_future_orig`
is NOT one, even after issue #12, because its forced `qimd` keys the `sbp~htn`
RR; exit 0 = checks A–E pass,
A/B on every lifecourse column). Without `--rebuild` it uses the installed
build, so it cannot swap the package under another run. The unit tests cannot
reach the inline duration and diagnosis draws; this can — a mutant that
re-indexes only the duration draw among prevalent rows is caught
(`claude_process/issue8/mutant_duration_e2e.sh`).
Out of scope, pre-existing: `simcpp` reads `dead_data[i-1]` without checking
that row `i-1` is the same pid (`IMPACTncd_sim.cpp` ~L1499/1578); unreachable
while `maxlag >= 1` (every pid keeps `maxlag` pre-`init_year` rows), which
`Design` does not validate. And with `kismet: no` the per-disease streams
differ by scenario by design, so only initial prevalence is then paired.

### File Paths
- **Absolute paths required** for `output_dir`, `synthpop_dir` in YAML
- **Relative paths** for inputs from project root (e.g., `./inputs/`)
- External storage typically at `/mnt/storage_fast/`

### Exposure table resolution (`exposure_definitions[*].file_name`)
`file_name` (the parquet dataset backing each exposure) resolves 3 ways, in
`Design$resolve_exposure_path()`:
- **bare name** (`bmi`) → stock `./inputs/exposure_distributions/<name>`
- **relative path with `/`** (`tables/bmi_local`) → resolved against the
  **sim_design YAML's own directory** (so Docker users can ship custom tables
  alongside their scenario scripts; the folder is bind-mounted)
- **absolute path** → used verbatim
Use `Design$xps_table_path("<file_name>")` for the reads that bypass `Exposure`
objects (PARF generation in `Disease_class.R`, `smok_relapse` in
`SynthPop_class.R`) so re-pointed tables stay consistent everywhere. See
`vignette("how_to_run_scenarios")` → "Bring your own exposure tables".

### Exposure bounds are INCLUSIVE (`min_value` / `max_value`) — 2026-11-18
Every exposure draw is `qfun(minq + rank * (maxq - minq))`. Until 2026-11-18 `minq`
was `pfun(min_value) = P(Y <= min_value)`, so a point mass AT `min_value` was
**never drawn**: with `min_value: 0` the model had no non-drinkers, nobody eating
no fruit or veg, and — because the whole rank range was squeezed onto
`(F(0), F(max)]` — EVERY simulant moved up the distribution. Ported from
IMPACTncd_Engl2026 (its 8b10c84). Now `minq = P(Y < min_value)`,
`maxq = P(Y <= max_value)` by `family_type` (`.exposure_cdf_bounds()`,
`R/Exposure_class.R`): continuous `F(min)` (unchanged); discrete
`F(ceiling(min) - 1)` and `0` below the support **without calling pfun** (CKutils
≤ 0.1.35 fast pfuns stop on a negative q; `fpDPO(-0.5)` truncated to `P(Y <= 0)`);
mixed (ZAGA, ZAIG, BEZI, BEINF*, BEOI) `0` when `min <= 0`. The type is
gamlss.dist's constructor `$type` read off the qfun name (`fqZINBI` → ZINBI →
Discrete), or a declared YAML `family_type:` (passed through by
`Design$load_exposures()`); `Exposure$new()` stops when bounds are set and no type
resolves. `.exposure_cdf_bounds()` **stops on a non-CDF** (`maxq < minq` or
`maxq <= 0`), but only after re-evaluating the offending rows ONE AT A TIME:
gamlss.dist 6.1.11's `pGG` is not vectorised over the sign of `nu` (it hands
`pGA` a vector `lower.tail`, so rows whose `nu` sign differs from the first
row's get `1 - F`) — the testing design's `hfss_food_weight` had 5 of 72,240
rows with flipped bounds, drawn rank-reversed at HEAD, and a plain stop broke
that design (round-2 review, 2026-11-19).
Things that must stay true:
**(a) Both draw paths use the same bounds.** `Disease$gen_sp_forPARF()` used the
STORED parquet `minq`/`maxq` as they were; each of its 13 bounded table reads now
calls `.refresh_xps_bounds(tbl, design_, "<name>")`, i.e. the design's Exposure
object's `add_qmin_qmax()` on evenly spaced check rows (`sample_idx`, no random
numbers, `quiet = TRUE` so it neither prints nor uses up the object's
report-once flag). The synthpop route keeps its historical `sample.int()` check
(the base-R stream is unchanged). A test pins every refresh between its read and
its join, and `.PARF_EXPOSURES` against the tables gen_sp_forPARF reads.
**(b) The stock tables are deliberately NOT rewritten.** alcohol / frtpor / vegpor
still store `P(Y <= 0)` and are recalculated in memory (~5.7 s per synthpop; the
synthpop path reports it once per Exposure object per process). `inputs/` is
gitignored and shared by every branch of this checkout: rewritten bounds would put
an unfixed branch's PARF path (stored bounds) on a different rule from its own
synthpop path (recomputed). Rewrite them only once every branch has the fix — and
then the Zenodo inputs change too.
**(c) Caches.** Synthpop checksum: `get_unique_characteristics()` adds a digest
of ALL `exposure_definitions` (code copied verbatim from the polygenic branch, so
the merge stays clean) and `gen_checksum()` pastes `.EXPOSURE_BOUNDS_RULE`. PARF
directory key and intermediate `.qs` key: `.exposure_bounds_key(design_)` = the
rule + a digest of the CANONICALISED definitions (entries and fields ordered by
name, numbers as doubles, so `1` vs `1.0` or reordered keys do not matter) of
`.PARF_EXPOSURES` only (so the testing design's extra hfss/energy/salt exposures
do not split the PARF cache). Bump `.EXPOSURE_BOUNDS_RULE` whenever
`.exposure_cdf_bounds()` changes what it returns. `del_parf_file(invert = TRUE)`
now matches only `PARF_<name>_<32 hex>` (the old `^PARF_<name>_` prefix would also
have deleted a disease named `<name>_x`) and, as before, keeps every `.qs`: a
design whose directory another design evicted rebuilds it cheaply from its own
`.qs` (round 2 briefly deleted them too, which made two designs run in turn
regenerate everything every time — reverted). Superseded `.qs` therefore pile up
(22 files, 6.7 GB on 2026-11-18): only `del_parfs()` and `complete_data_init()`'s
input-change invalidation remove them. **Every synthpop, PARF and `.qs` built
before 2026-11-18 is invalid** and regenerates. The PARFs were republished as
**Zenodo v1.0.2** (2026-11-19, DOI `10.5281/zenodo.24362170`; the 69 input files
carried over unchanged, server-side) and `simulation/parf_generation_record.csv`
lists their hashes, so a download is used without regeneration (checked end to
end); the Docker data image is rebuilt from it (`build_push_data.sh` -> `:1.0.2`).
How the release was made and verified (isolated root, draft checks file by file,
gated publish, user-side acceptance):
`claude_process/min_value_point_mass/release_v102/` (scripts 00-07). Note for
any future re-sync from an isolated root whose `inputs/` is a symlink: RR paths
that resolve outside the root are written to the record as ABSOLUTE paths
(`nonmodelled`'s here); normalise them before committing (step 06).
**(d) Smoking counts — zeros NOT drawn (option B, decided 2026-11-19).**
`smok_quit_yrs`, `smok_dur_ex`, `smok_dur_curr`, `smok_cig_curr`, `smok_cig_ex`
declare `min_value: 1`, which under the inclusive rule gives exactly the old
bounds (`F(0)`), so their draws are the pre-fix draws. Why it is a choice and
not a bug: the tables are fitted on HSE's completed-years scale (0 = under a
year), while `simsmok()` counts the first year after quitting as 1 and cannot
take quit years 0. The alternatives measured were A (draw the zeros; closest to
HSE at the draw, but the quit-years guard and the 0 -> 1 cigarette recode turn
it into D except for years smoked, giving ~10% of ex-smokers pack-years 0),
C (+1 on drawn rows; pack-years +8.1%; needs code, a YAML `offset` would shift
never-smokers' zeros too) and D (`max(Y, 1)`; means ~A, piles at 1). B keeps the
renormalised tables' known upward bias (quit years +0.6 y, years smoked +0.7 y,
ex-occasional years smoked 7.56 vs HSE 5.03) and is the only option run end to
end. Measured: `claude_process/min_value_point_mass/measure/results/stageC_summary.md`.
`Design$load_exposures()` runs
`.check_legacy_exposure_bounds()`, which refuses — in ONE message naming both
edits — a smoking count with `min_value + offset < 1` and any qfun whose derived
pfun is gamlss.dist's broken `pZABNB`. So a design written before 2026-11-18
(another branch: all 18 `polygenic` designs, 4 of them branch-only; a Docker
user's scenario folder; 130 designs under claude_process/) errors with the
complete remedy at `Simulation$new()` instead of silently changing every initial
smoking history, or failing later inside a forked PARF task.
**(e) Two pre-existing bugs fixed in the same change.** `active_days` was **1..8**
in every synthpop, not 0..7: its table carries constant `minq = 0`/`maxq = 1`
(written by `auxil/deconstructed_sim.R`), and ordinal threshold auto-detection
took them as two extra thresholds (`rank > minq` is always TRUE) — the PARF path,
using `pa0..pa6` explicitly, had 0..7. `smok_cig_ex` used `qfun: qZABNB`, whose
derived `pZABNB` is broken in gamlss.dist 6.1.11 (installed 2026-09-20: 0 for every
q >= 1), so `maxq` was recomputed to 0 and EVERY initial ex-smoker drew 0 (then
forced to 1) cigarette/day; now `fqZABNB` (CKutils), as the PARF path always was.
Measured (paired synthpops, n = 100k x 3 mc, ages 30-89, `wt`;
`claude_process/min_value_point_mass/measure/results/stageA_summary.md`):
model/HSE before -> after: alcohol men 1.25-1.29 -> 1.01, women 1.41-1.55 ->
0.88-1.01; fruit 1.21-1.34 -> 0.98-1.02; veg 1.21-1.26 -> 0.97-0.99; active days
1.32-1.35 -> 0.96-1.04; non-drinkers 0% -> 22-39% (HSE 22-38%); ex-smokers'
cigarettes/day 4.8-6.3 -> 13.1-18.4 (HSE 2013: x1.02-1.03). ⚠️ **Never compare
runs from before and after 2026-11-18**: exposures, PARFs and everything
downstream moved. Tests: `test_exposure_min_value.R` (220; incl. controls that the
old rule draws no zero and that minq/maxq as thresholds give +1).

**Ex-smokers' quit years are >= 1 — the synthpop non-determinism (2026-11-19).**
`simsmok()` reads `pr_relapse(row, smok_quit_yrs[i-1] - 1)` with no bounds check,
so an ex-smoker with quit years 0 read BEFORE the matrix: undefined behaviour that
made identical synthpop runs differ (~1 run in 8; measured: 406-424 such rows per
n = 100k synthpop, 606 simulants diverging in one of three paired runs). The
route is the age-12 rescale's `as.integer()` truncation in `gen_synthpop()` (a
quit spell of 1 becomes 0 when `smok_dur >= age - 12`). Fixed as in fdedb9d (a
2026-08-08 commit that never reached main): right after the rescale,
`dtb[(pid_mrk) & smok_status %in% 2:3 & smok_quit_yrs < 1L, smok_quit_yrs := 1L]`
(first rows only; later rows are simsmok()'s). `simsmok()`, `simsmok_sc()` and
`simsmok_cessation()` now `stop()` on quit years < 1 instead of reading out of
bounds. The PARF population (`gen_sp_forPARF()`) now gets the same age-12
rescale, quit-years guard and `smok_cig 0 -> 1` for every ever-smoker as the
synthpop (it had none of the three: occasional ex-smokers had 0 cigarettes in the
PARF but 1 in the synthpop).

## Key YAML Parameters (inputs/sim_design.yaml)

- `n` - Population size per chunk
- `num_chunks` - Number of synthpops (total population = n × num_chunks)
- `clusternumber` - CPU cores for simulation (~10GB RAM per core)
- `clusternumber_export` - CPU cores for export (may need lower than clusternumber)
- `locality` - "England" or subnational area name
- `simulation_files_overwrite` - `yes` to overwrite existing outputs

**Important**: Copy `sim_design.yaml` before modifying to prevent merge conflicts.

## Key Dependencies

- **data.table** - Fast data manipulation (core throughout)
- **Rcpp/dqrng** - C++ integration and quality RNG
- **foreach/doParallel** - Multicore execution
- **fst** - Fast columnar storage for SynthPop
- **gamlss** - Distribution fitting for exposures
- **CKutils** - Custom utilities (installed from GitHub: `ChristK/CKutils`)

## Debugging

- Set `validation: yes` in YAML for additional checks (slower)
- For C++ debugging: Set `PKG_CXXFLAGS= -O0 -ggdb3` in Makevars and rebuild
- Set `dev_mode <- TRUE` in `global.R` for verbose startup logging
- VS Code: Use `.vscode/debug` task

### Run logs (`logs: yes`)

`<output_dir>/logs/` holds `times.txt` (phase + per-iteration timestamps),
`log<mc>.txt` (one per worker) and **`console.txt`** — everything the *parent*
process would have printed during `run()` / `export_summaries()` /
`export_tables()`, including `foreach`'s `.verbose` bookkeeping. Written by
`start_console_log()` / `stop_console_log()` (`Simulation_class.R`, next to
`time_mark()`); phases append behind a `===== <phase> at: <ts> =====` banner.
Tests: `test_console_log.R`.

**Why it's not just convenience.** `logs: yes` also sets `.verbose = TRUE` on
every `foreach`, and foreach's accumulator emits *all* per-task bookkeeping in
one burst when the loop returns (~21 KB for 200 tasks). Writing a burst to a
**terminal** can block forever: a stray `^S` stops the tty, the stop survives
detaching a `screen` session, and the process then sleeps in `write()` with no
CPU, no I/O and no error — indistinguishable from a hung simulation. A Wales run
lost **17h29m** to exactly this on 2026-07-28 (all 200 workers done at 15:59;
parent resumed 3 s after the screen was reattached at 09:28 next morning). Files
have no line discipline and cannot be stopped this way — and are ~20% faster to
write than a pty.

Caveats: it's an **R-level** redirect (captures `cat`/`print`/`message`/`Rcout`,
*not* writes a linked C library makes straight to fd 1/2). It is released via
`on.exit()`, but that alone does **not** get a fatal error to the terminal: R
prints an uncaught error to whichever message sink is active when `stop()` is
called, *before* `on.exit()` runs, so until 2026-11-04 every error inside
`run()` / `export_summaries()` / `export_tables()` with `logs: yes` went only to
`console.txt` (or a worker's `log<mc>.txt`) and the terminal showed just
`Execution halted`. Their bodies are now wrapped in
`withCallingHandlers(error = private$release_console_log_on_error)`, which writes
`Error: <msg>` to `console.txt` and releases the redirect first; errors caught by
an inner `tryCatch()` never reach it. Tests: `test_console_log_errors.R`. For
unattended runs also redirect at the shell: `Rscript scenario.R > run.log 2>&1`.

Related: `run()`'s end-of-function sink cleanup unwinds only to the depth seen
on entry (it used to unwind to 0, destroying a caller's `capture.output()` /
knitr sink), and `sink.number(type = "message")` is a **connection number**
(2 = none, >2 = active), not a count — comparing it to 0 is always true.

**Diagnosing a slow run:** `auxil/profile_times_log.R <times.txt>` breaks one
run into phases, per-iteration durations, realised concurrency and any dead
gaps; `auxil/scan_times_gaps.R <times.txt>...` scans many runs for the tail gap
between the last worker finishing and `End of parallelisation` (should be ~0 s).

## Common Pitfalls

1. **Windows .Random.seed error** - `global.R` initializes RNG before Simulation creation
2. **BLAS threading** - Single-threaded mode forced to avoid fork issues with OpenMP
3. **Memory for exports** - `clusternumber_export` may need lower value than `clusternumber`
4. **Docker detection** - Code checks `file.exists("/.dockerenv")` for container-specific config
5. **Working directory must stay the repository root, from `Simulation$new()` to
   the last call** (GitHub issue #11). ~89 bare `./inputs`/`./simulation` paths
   resolve against `getwd()` at *call* time, while `Disease`/`ExposureEffect`
   fix their cache paths at *construction*. RStudio evaluates `.Rmd` chunks in
   the document's folder, so running a vignette in place breaks this. Worse
   than a failed read: `gen_parf_files()` then looks for
   `simulation/parf_generation_record.csv` under the wrong folder (creating an
   empty one there), judges the snapshot invalid and `del_parf_file()` deletes
   the REAL PARF cache. Telltale: a stray `vignettes/simulation/`.
   **Guarded since 2026-11-04** (`R/working_dir_guard.R`). One root, owned by
   the Design: `Design$initialize()` records `getwd()` (`get_root_dir()`; NOT
   `design_dir`, which is the YAML's folder: `scenarios/<X>/`, or a symlinked
   mount in Docker). Two defences hang off it. **Anchor:** `Disease` and
   `ExposureEffect` build their record paths and `to_rel_path()` from it.
   **Guard:** `private$assert_wd()` is the first statement of `run()`,
   `calibrate_incd_ftlt()`, `validate()`, `del_parfs()`, `del_RR_cache()`, the
   three `*_large_files()` and every local-file `zenodo_*()`; it also runs in
   `Simulation$new(<Design>)` and `Design$load_*()`, and after each scenario
   hook in `run_sim()`, because a scenario function that calls `setwd()` is
   invisible to an entry check. Export and `del_outputs`-type methods need
   none, since they use only the absolute `output_dir`/`synthpop_dir`. It
   `stop()`s rather than temporarily `setwd()`ing: a silent re-root would
   also move user scenario code. The anchor alone is NOT enough: from a
   sibling checkout with the same layout, the relative reads succeed and a
   run silently mixes two trees.
   `output_dir`/`synthpop_dir` go through `.resolve_out_dir()`, in Design and
   in `update_output_path()`/`update_synthpop_path()`: an empty/`NA` path,
   the root itself or a folder containing it is **refused** (`del_outputs()`
   deletes every file under `output_dir`, `del_synthpops()` everything in
   `synthpop_dir`; round two of the review found that `""` had come to resolve
   to the root). Test fixtures must therefore not use `tempdir()` itself when
   their root is inside it.
   Added on review: `Disease$gen_parf_files()` and `SynthPop$new()` are
   guarded too (both read relative inputs); the inputs manifest is built on
   the root (`get_inputs_manifest()$generate()` from elsewhere used to write
   a stray manifest); a **relative** `output_dir`/`synthpop_dir` is resolved
   against the root (`normalizePath(mustWork = FALSE)` leaves a not-yet-
   existing relative path relative, which made the unguarded `del_*()`/
   `export_*()` follow `getwd()`); `.assert_wd(cause = "entry" | "scenario")`
   gives the right remedy for each (an `.Rmd` chunk undoes its own `setwd()`;
   a scenario function must restore the folder); and `.rel_to_root()`
   normalises separators and case on Windows, where `to_rel_path()` never
   matched and the tracked records got absolute machine paths.
   Tests: `test_working_dir_guard.R` (incl. a real `Disease` keeping its
   cache from another folder with a STALE snapshot, so a guard moved after the
   deletion fails; structural pins that each guarded `Simulation` method calls
   the check first, that `gen_parf_files()` checks before its snapshot block,
   and that `SynthPop$new()`/`Simulation$new()` check; the `""`/root/ancestor/
   `ghost/..` path refusals). Every new-API call is wrapped, so a build
   without the fix FAILS rather than erroring. Real-model check:
   `claude_process/issue11/verify_guard_on_real_model.R <lib> <yaml>`.
6. **`library(IMPACTncdEngland)` alone is not enough** — `Exposure` resolves its
   distribution functions (e.g. `pZABNB`) on the search path, so `gamlss.dist`
   must be attached (`global.R` does it); without it synthpop generation fails
   with ``object 'pZABNB' not found``. That one is deliberate; an UNIMPORTED
   generic is not: `dbListFields()` was called unqualified at 5 sites in
   `Simulation_class_summaries.R` but never imported, so
   `export_summaries(multicore = FALSE)` failed in every clean session with
   ``could not find function "dbListFields"`` (since 505569a, 2026-05-29).
   The multicore path hid it — `foreach(.packages = "duckdb")` attaches duckdb,
   which `Depends: DBI`. Fixed 2026-11-04 (`@importFrom DBI ... dbListFields`).
   `test_namespace_imports.R` walks every namespace function and R6 method
   with `codetools::findGlobals()` and fails on any unimported call to a
   function of an **Imports** package (which also caught igraph's
   `get.all.shortest.paths()` and `parallel::makeCluster()`); allow-list:
   `%>%` in `validate()`/`calibrate_incd_ftlt()`. Not covered: functions passed
   as values (`lapply(x, f)`), and packages outside Imports -- so note that
   **`validate()` needs `library(dplyr)` and `library(ggplot2)` attached** (it
   calls `collect()`/`select()`/`%>%` on arrow queries and `ggplot()` bare;
   neither package is in Imports), and `calibrate_incd_ftlt()` needs dplyr.

## Documentation

Vignettes in `Rpackage/IMPACTncd_England_model_pkg/vignettes/`:
- `how_to_test_run.Rmd` - Quick start guide (rewritten 2026-11-04 for Zenodo + issue #11)
- `how_to_run_scenarios.Rmd` - Scenario setup
- `understanding_model_outputs.Rmd` - Output interpretation
- `custom-scenario-columns.Rmd` - Scenario-specific output columns
- `custom_exposure_tables.Rmd` - Bring your own exposure tables
- `inputs_manifest_system.Rmd` - Data asset management
- `zenodo_data_management.Rmd` - Zenodo integration

`global.R` installs the package WITHOUT building vignettes, so `vignette()`
finds none after a standard install; read the `.Rmd` files or render them with
`vignettes/build_vignettes.sh`. A 2026-11-04 audit found every vignette at
least partly outdated: `claude_process/vignette_audit/vignette_audit_report.md`.
Mechanical API check (method names + argument names vs current source):
`Rscript claude_process/vignette_audit/check_vignette_api_refs.R [--strict] [file.Rmd]`.

## graphify

This project has a graphify knowledge graph at graphify-out/.

Rules:
- Before answering architecture or codebase questions, read graphify-out/GRAPH_REPORT.md for god nodes and community structure
- If graphify-out/wiki/index.md exists, navigate it instead of reading raw files
- For cross-module "how does X relate to Y" questions, prefer `graphify query "<question>"`, `graphify path "<A>" "<B>"`, or `graphify explain "<concept>"` over grep — these traverse the graph's EXTRACTED + INFERRED edges instead of scanning files
- After modifying code files in this session, run `graphify update .` to keep the graph current (AST-only, no API cost)
