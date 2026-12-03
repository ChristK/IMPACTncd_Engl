source("global.R")

IMPACTncd <- Simulation$new("./scenarios/Ineq/sim_design_ineq.yaml")

n_runs <- 100L #200 for paper

IMPACTncd$
del_logs()$
del_outputs()$
# del_synthpops()$
run(1:n_runs, multicore = TRUE, "sc0")

#3 scenarios
#PW - Perfect world: Everyone moves to the lowest deprivation quintile 
#MG - Middle ground: Everyone moves to the average deprivation quintile (Q3).
#       Sensitivity: Q1 moves to Q2, Q2 moves to Q3, Q3 stays, Q4 moves to Q3, Q5 moves to Q4
#LUP Leveling-up: Only the most deprived (Q4 & Q5) improve to Q3

#3 types for each scenarios
# sc1 All modelled exposures (incl. exposure history)	    //named Modelled 
# CAN NOT BE DONE FOR NOW sc2 Disaggregate modelled exposures	
#change only the main behaviors ones for disagg? like smoking, PA, alcohol, diet (but diet will not be perfect because incomplete)
# sc3 Including non-modelled exposures (incl. prevalence)	//named Non-Modelled 

#####NOTE
#MG can be removed because of health foundation don't need that anymore
#CHANGE PAST SCENARIO JUST CREATED NEED TO RUN TO TEST IF WORKING so need to do the same scenarios, where we put sc_year <- 0L
#NEED TO CREATE THE SCENARIO WERE WE DECOMPOSE EACH DISAGGREGATE MODELLED EXPOSURES. need to check with Chris why/how
# chris need to add a line for prevalence change for change in history scenarios for sc3
##need to choose dimd or qimd. Chris says qimd because it's how exposures are defined and therefore when dimd
#fall in between, we split as 50%/50% as we did


# The Modelled / Non-Modelled distinction ----
#
# Both arms rewrite dimd AND qimd. The two variables drive different halves
# of the model:
#
#   qimd  keys every exposure distribution table and the whole smoking
#         sub-model (simsmok), so rewriting it regenerates each simulant's
#         risk factors from the target quintile. This is the MODELLED
#         channel and is active in both arms.
#
#   dimd  keys everything NON-MODELLED: the cached PARF table, whose p0
#         (background "unexposed" incidence) and m0 (background disease
#         mortality) carry the OBSERVED, decile-specific rates, plus
#         initial prevalence, the per-decile incidence/case-fatality
#         calibration factors, the directly looked-up rates, the
#         dimd-stratified disease-on-disease RRs and disease duration --
#         i.e. the part of the deprivation gradient the modelled risk
#         factors do not explain. Whether that moves too is the
#         NON-MODELLED channel.
#
# Which channel a scenario acts on is now stated explicitly:
#
#   update_primary_prevention_scn(fn)                                # Modelled
#   update_primary_prevention_scn(fn, parf_deprivation = "scenario") # Non-Modelled
#
# It used to be implied by whether the scenario called gen_parf() itself
# after rewriting dimd. That stopped working when the framework began
# calling gen_parf() after every scenario (commit adbf762, 2026-04-28): the
# manual call became redundant, both arms silently became the Non-Modelled
# arm, and they published identical results.
#
# Under the Modelled default ("original") the dimd rewrite below is put back
# to each simulant's original decile straight after the scenario function, so
# the Modelled arm is exactly a qimd-only rewrite; under Non-Modelled
# ("scenario") every dimd-keyed input follows the forced decile. Until
# 2026-12-02 (GitHub issue #12) the Modelled arm held only the PARF join and
# initial prevalence at the original decile (the calibration factors, RRs and
# disease duration followed the forced one), and the Non-Modelled arm kept
# the original decile's mortality calibration multiplier (mrtl_clbr), so
# results of BOTH arms made before then must be re-run.
#
# FUTURE ----
# Everyone moves to the lowest deprivation quintile FUTURE ----
## Modelled ----
IMPACTncd$update_primary_prevention_scn(
  function(sp) {
    sc_year <- 26L
    sp$pop[
      year >= sc_year,
      `:=`(dimd = "10 least deprived", qimd = "5 least deprived")
    ]

    # first delete existing columns to avoid confusion
    xps_nam <- c(
      "active_days",
      "met",
      "fruit",
      "veg",
      "smok_status",
      "smok_quit_yrs",
      "smok_dur",
      "smok_cig",
      "ets",
      "alcohol",
      "bmi",
      "sbp",
      "bpmed",
      "tchol",
      "statin_px"
    )
    sp$pop[, (c(paste0(xps_nam, "_curr_xps"), "income", "education")) := NULL] # to be regenerated

    if (max(sp$pop$age) > 90L) {
      sp$pop[, age100 := age]
      sp$pop[age > 90L, age := 90L]
    }

    # Generate education
    tbl <- self$design$exposures$education$get_table()
    nam <- intersect(names(sp$pop), names(tbl))
    tt <- tbl[age == min(age)]
    tt <- clone_dt(tt, self$design$sim_prm$sim_horizon_max) # TODO adding design_$sim_prm$sim_horizon_max + design_$sim_prm$maxlag for longer projections
    tt[, ':='(age = age - .id, year = year - .id)] # as the sim progress these will become 30 yo
    tt[, .id := NULL]
    tbl <- rbind(tt, tbl)

    idx <- sp$pop[, .I[1], by = pid]$V1 # index of first row for each individual (where education is generated)
    tt <- sp$pop[
      idx,
      .(pid, year, age, ethnicity, qimd, sex, sha, rankstat_education)
    ]
    tt[
      tbl,
      education := (rankstat_education > ed1) +
        (rankstat_education > ed2) +
        (rankstat_education > ed3) +
        (rankstat_education > ed4) +
        (rankstat_education > ed5) +
        (rankstat_education > ed6) +
        1L,
      on = nam
    ]
    tt[,
      education := factor(
        education,
        levels = 1:7,
        labels = c(
          "NVQ4/NVQ5/Degree or equiv",
          "Higher ed below degree",
          "NVQ3/GCE A Level equiv",
          "NVQ2/GCE O Level equiv",
          "NVQ1/CSE other grade equiv",
          "Foreign/other",
          "No qualification"
        )
      )
    ]
    sp$pop[tt, on = "pid", education := i.education]

    sp$pop[, rankstat_education := NULL]
    rm(tt, idx, tbl, nam)

    # Generate income 
    self$design$exposures$income$generate(sp$pop, self$design)

    # Generate active days 
    self$design$exposures$active_days$generate(sp$pop, self$design)

    sp$pop[,
      met := as.integer(floor(
        active_days *
          (3L + qbinom(rankstat_pa_met, 8, 3 / 11)) *
          (30 + qexp(rankstat_pa_dur, 1 / 7)) /
          100
      ))
    ]

    sp$pop[, c("rankstat_pa_met", "rankstat_pa_dur") := NULL]

    # Generate fruit consumption (ZISICHEL) 
    self$design$exposures$fruit$generate(sp$pop, self$design)

    # Generate veg consumption (DEL)
    self$design$exposures$veg$generate(sp$pop, self$design)

    # Smoking simulation

    # Assign smok_status when pid_mrk == true (the first year an individual enters the simulation (with lags))
    self$design$exposures$smok_status$generate(sp$pop, self$design)
    sp$pop[, smok_status_ref := smok_status]

    # Initialize smoking duration variables
    set(sp$pop, NULL, "smok_quit_yrs", 0L)
    set(sp$pop, NULL, "smok_dur", 0L)

    # Assign smok_quit_yrs and smok_dur for ex-smokers (pid_mrk & smok_status %in% 2:3)
    # Only generate values for rows that need them for efficiency
    idx <- sp$pop[, which((pid_mrk) & smok_status %in% 2:3)]
    self$design$exposures$smok_quit_yrs$generate(sp$pop, self$design, idx)
    self$design$exposures$smok_dur_ex$generate(sp$pop, self$design, idx)

    # Assign smok_dur for current smokers (pid_mrk & smok_status == 4)
    idx <- sp$pop[, which((pid_mrk) & smok_status == 4L)]
    self$design$exposures$smok_dur_curr$generate(sp$pop, self$design, idx)

    # Clean up rank variables if not keeping
    if (!self$design$sim_prm$keep_simulants_rn) {
      for (rn in c(
        "rankstat_smok_quit_yrs",
        "rankstat_smok_dur_ex",
        "rankstat_smok_dur_curr"
      )) {
        if (rn %in% names(sp$pop)) sp$pop[, (rn) := NULL]
      }
    }

    # Ensure smoking histories start from age 12
    sp$pop[age - smok_quit_yrs < 12L, smok_quit_yrs := age - 12L]
    sp$pop[age - smok_dur < 12L, smok_dur := age - 12L]
    sp$pop[
      age - smok_dur - smok_quit_yrs < 12L,
      `:=`(
        smok_dur = as.integer(
          smok_dur / ((smok_dur + smok_quit_yrs) / (age - 12L))
        ),
        smok_quit_yrs = as.integer(
          smok_quit_yrs / ((smok_dur + smok_quit_yrs) / (age - 12L))
        )
      )
    ]

    # Assign smok_incid probabilities
    self$design$exposures$smok_incid$generate(sp$pop, self$design)

    # Assign smok_cessation probabilities
    self$design$exposures$smok_cess$generate(sp$pop, self$design)

    # Handle smok_relapse probabilities
    tbl <-
      read_parquet_dt("./inputs/exposure_distributions/smok_relapse")
    tbl <-
      dcast(tbl, sex + qimd ~ smok_quit_yrs, value.var = "pr")
    nam <- tbl[, paste0(sex, " ", qimd)]
    tbl <-
      as.matrix(tbl[, mget(paste0(1:15))], rownames = nam)

    simsmok(sp$pop, tbl, self$design$sim_prm$smoking_relapse_limit)
    # sp$pop[!(pid_mrk), table(smok_status)]
    # sp$pop[pid == 1, plot(year, smok_status, ylim = c(0, 4))]
    # sp$pop[pid == 10, .(age, smok_status, smok_quit_yrs, smok_dur)]
    # sp$pop[, sum(smok_status == 4)/.N, keyby = year]

    if (self$design$sim_prm$simsmok_calibration) {
      # calculate dif between ref (multinom) and simsmok
      # I will further calibrate to better match HSE
      # Deterministic cell-level random value for calibration adjustments
      cell_rn <- sp$pop[,
        .(rn_clb = rank_smok_clb[1L]),
        keyby = .(year, age, sex, qimd)
      ]
      obs <-
        sp$pop[smok_status == 1L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 1L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0L, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.9,
        dif := dif - 2L
      ]
      ref[
        sex == "men" &
          rn_clb < (1 * clamp((year - min(year)) / 10, 0, 1)),
        dif := dif + 2L
      ]
      ref[
        sex == "women" &
          rn_clb < 0.2,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        age < 49 &
          sex == "men" &
          qimd == "3" &
          rn_clb < 0.5,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          sex == "women" &
          qimd %in% c("4", "5 least deprived") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 50, 69) &
          rn_clb < 0.2,
        dif := dif + 1L
      ]
      ref[
        between(age, 50, 69) &
          sex == "women" &
          qimd == "5 least deprived" &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "men" &
          qimd %in% c("1 most deprived", "2") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "women" &
          qimd %in% c("4d", "2") &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)

      # when not enough never smokers convert those ex smokers with the longer quit years
      tt <-
        sp$pop[
          smok_status %in% 2:3,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = tail(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 1L,
          smok_quit_yrs = 0L,
          smok_dur = 0L,
          smok_cig = 0L
        )
      ]

      # when too many never smokers convert to smok status 2 (occasional)
      tt <-
        sp$pop[
          smok_status %in% 1,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
          .(lpid = length(pid), mdif = max(dif)),
          by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 2L,
          smok_quit_yrs = sp$pop[smok_status == 2L, median(smok_quit_yrs)],
          smok_dur = sp$pop[smok_status == 2L, median(smok_dur)],
          smok_cig = 1L
        )
      ]
      sp$pop[, dif := NULL]

      # Same logic for active smokers
      # I will further calibrate to better match HSE
      # calculate dif between ref (multinom) and simsmok
      obs <-
        sp$pop[smok_status == 4L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 4L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.3,
        dif := dif - 1L
      ]
      ref[
        sex == "women" &
          qimd != "1 most deprived" &
          qimd != "5 least deprived" &
          rn_clb < 0.8,
        dif := dif - 1L
      ]
      ref[
        qimd == "1 most deprived" &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        qimd == "5 least deprived" &
          rn_clb < 0.6,
        dif := dif - 1L
      ] # - reduces
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)

      # when not enough active smokers convert those ex smokers with the shortest quit years
      tt <-
        sp$pop[
          smok_status == 3L,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 4L,
          smok_quit_yrs = 0L,
          smok_dur = smok_dur + 1L
        )
      ] # TODO fix smoking duration

      # when too many never smokers convert to smok status 3
      tt <-
        sp$pop[
          smok_status == 4L,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
          .(lpid = length(pid), mdif = max(dif)),
          by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(smok_status = 3L, smok_quit_yrs = 1L)
      ]
      sp$pop[, dif := NULL]
      sp$pop[, rank_smok_clb := NULL]
      rm(tt, ttt, obs, ref, pid_to_conv, cell_rn)
    }

    # Assign smok_cig
    set(sp$pop, NULL, "smok_cig", 0L)

    # smok_cig_curr for current smokers (smok_status == 4)
    idx <- sp$pop[, which(smok_status == 4L)]

    self$design$exposures$smok_cig_curr$generate(sp$pop, self$design, idx)

    # smok_cig_ex for ex-smokers at initialization (pid_mrk & smok_status == 3)

    idx <- sp$pop[, which((pid_mrk) & smok_status == 3L)]

    self$design$exposures$smok_cig_ex$generate(sp$pop, self$design, idx)

    simsmok_cig(sp$pop) # carry forward smok_cig if smok_status == 3

    sp$pop[smok_cig == 0L & smok_status != 1L, smok_cig := 1L]

    if (self$design$sim_prm$simsmok_calibration) {
      simsmok_postcalibration(sp$pop)
    } # need to be post cig simulation

    sp$pop[, smok_status := factor(smok_status)]

    colnam <- c("prb_smok_incid", "prb_smok_cess", "smok_status_ref")
    if (!self$design$sim_prm$keep_simulants_rn) {
      colnam <- c(
        colnam,
        "rankstat_simsmok"
      )
    }
    sp$pop[, (colnam) := NULL]


    # Generate ETS (BI) 

    # Note at the moment this is independent of smoking prevalence TODO
    # calculate how many each smoker pollutes by year, SHA (not qimd) to
    # be used in scenarios. Ideally correct for mortality
    self$design$exposures$ets$generate(sp$pop, self$design)
    # NOTE for line above invert = true in sim_design yaml so 1 - mu to be
    # equivalent to qbinom(rank_ets, 1, mu). Otherwise rank_ets < mu is
    # equivalent to qbinom(rank_ets, 1, mu, lower.tail = FALSE)). The two
    # have the same prevalence, but correlations are captured correctly only
    # with the 1-mu variant.

    # View(sp$pop[, prop_if(ets == 1)/prop_if(smok_status == "4"), keyby = .(year, sha)])

    # Generate alcohol (ZINBI) 
    self$design$exposures$alcohol$generate(sp$pop, self$design)

    # Generate BMI (BCPEo) 
    self$design$exposures$bmi$generate(sp$pop, self$design)

    # Generate SBP (BCPEo) 
    self$design$exposures$sbp$generate(sp$pop, self$design)

    # Generate BP medication (BI) 
    # Temporarily round sbp for join, then restore
    sp$pop[, `:=`(
      sbp_acc = sbp,
      sbp = as.integer(round(clamp(sbp, 110, 200), -1))
    )]
    self$design$exposures$bp_med$generate(sp$pop, self$design)
    sp$pop[, `:=`(sbp = sbp_acc, sbp_acc = NULL)]

    # TODO calculate probability of dgn HTN

    # Generate tchol (BCT) 
    self$design$exposures$tchol$generate(sp$pop, self$design)

    # Generate HDL (to tchol ratio) (GB1) 
    self$design$exposures$hdl_to_tchol$generate(sp$pop, self$design)


    # NOTE this very highly correlated with hdl level (~0.76) and
    #  highly to tchol (~-0.47). The latter is captured by the correlated RNs

    # Generate statins medication (BI) 
    # Temporarily round tchol for join, then restore
    sp$pop[, `:=`(tchol_acc = tchol, tchol = round(clamp(tchol, 2, 12), 0))]
    self$design$exposures$statin_px$generate(sp$pop, self$design)
    sp$pop[, `:=`(tchol = tchol_acc, tchol_acc = NULL)]

    sp$pop[,
      statin_adherence := qBE(
        rankstat_statin_adherence,
        self$design$sim_prm$statin_adherence,
        0.2
      )
    ]
    sp$pop[,
      bpmed_adherence := qBE(
        rankstat_bpmed_adherence,
        self$design$sim_prm$bpmed_adherence,
        0.2
      )
    ]
    if (!self$design$sim_prm$keep_simulants_rn) {
      sp$pop[,
        c("rankstat_bpmed_adherence", "rankstat_statin_adherence") := NULL
      ]
    }

    if ("age100" %in% names(sp$pop)) {
      sp$pop[, age := NULL]
      setnames(sp$pop, "age100", "age")
    }

    setnames(sp$pop, xps_nam, c(paste0(xps_nam, "_curr_xps")))
  }
)

IMPACTncd$run(1:n_runs, multicore = TRUE, "PW_Modelled_future_scn")

## Non-Modelled ----
IMPACTncd$update_primary_prevention_scn(
  function(sp) {
    sc_year <- 26L
    sp$pop[
      year >= sc_year,
      `:=`(dimd = "10 least deprived", qimd = "5 least deprived")
    ]

    # first delete existing columns to avoid confusion
    xps_nam <- c(
      "active_days",
      "met",
      "fruit",
      "veg",
      "smok_status",
      "smok_quit_yrs",
      "smok_dur",
      "smok_cig",
      "ets",
      "alcohol",
      "bmi",
      "sbp",
      "bpmed",
      "tchol",
      "statin_px"
    )
    sp$pop[, (c(paste0(xps_nam, "_curr_xps"), "income", "education")) := NULL] # to be regenerated

    if (max(sp$pop$age) > 90L) {
      sp$pop[, age100 := age]
      sp$pop[age > 90L, age := 90L]
    }

    # Generate education
    tbl <- self$design$exposures$education$get_table()
    nam <- intersect(names(sp$pop), names(tbl))
    tt <- tbl[age == min(age)]
    tt <- clone_dt(tt, self$design$sim_prm$sim_horizon_max) # TODO adding design_$sim_prm$sim_horizon_max + design_$sim_prm$maxlag for longer projections
    tt[, ':='(age = age - .id, year = year - .id)] # as the sim progress these will become 30 yo
    tt[, .id := NULL]
    tbl <- rbind(tt, tbl)

    idx <- sp$pop[, .I[1], by = pid]$V1 # index of first row for each individual (where education is generated)
    tt <- sp$pop[
      idx,
      .(pid, year, age, ethnicity, qimd, sex, sha, rankstat_education)
    ]
    tt[
      tbl,
      education := (rankstat_education > ed1) +
        (rankstat_education > ed2) +
        (rankstat_education > ed3) +
        (rankstat_education > ed4) +
        (rankstat_education > ed5) +
        (rankstat_education > ed6) +
        1L,
      on = nam
    ]
    tt[,
      education := factor(
        education,
        levels = 1:7,
        labels = c(
          "NVQ4/NVQ5/Degree or equiv",
          "Higher ed below degree",
          "NVQ3/GCE A Level equiv",
          "NVQ2/GCE O Level equiv",
          "NVQ1/CSE other grade equiv",
          "Foreign/other",
          "No qualification"
        )
      )
    ]
    sp$pop[tt, on = "pid", education := i.education]

    sp$pop[, rankstat_education := NULL]
    rm(tt, idx, tbl, nam)

    # Generate income 
    self$design$exposures$income$generate(sp$pop, self$design)

    # Generate active days 
    self$design$exposures$active_days$generate(sp$pop, self$design)

    sp$pop[,
      met := as.integer(floor(
        active_days *
          (3L + qbinom(rankstat_pa_met, 8, 3 / 11)) *
          (30 + qexp(rankstat_pa_dur, 1 / 7)) /
          100
      ))
    ]

    sp$pop[, c("rankstat_pa_met", "rankstat_pa_dur") := NULL]

    # Generate fruit consumption (ZISICHEL) 
    self$design$exposures$fruit$generate(sp$pop, self$design)

    # Generate veg consumption (DEL) 
    self$design$exposures$veg$generate(sp$pop, self$design)

    # Smoking simulation 

    # Assign smok_status when pid_mrk == true (the first year an individual enters the simulation (with lags))
    self$design$exposures$smok_status$generate(sp$pop, self$design)
    sp$pop[, smok_status_ref := smok_status]

    # Initialize smoking duration variables
    set(sp$pop, NULL, "smok_quit_yrs", 0L)
    set(sp$pop, NULL, "smok_dur", 0L)

    # Assign smok_quit_yrs and smok_dur for ex-smokers (pid_mrk & smok_status %in% 2:3)
    # Only generate values for rows that need them for efficiency
    idx <- sp$pop[, which((pid_mrk) & smok_status %in% 2:3)]
    self$design$exposures$smok_quit_yrs$generate(sp$pop, self$design, idx)
    self$design$exposures$smok_dur_ex$generate(sp$pop, self$design, idx)

    # Assign smok_dur for current smokers (pid_mrk & smok_status == 4)
    idx <- sp$pop[, which((pid_mrk) & smok_status == 4L)]
    self$design$exposures$smok_dur_curr$generate(sp$pop, self$design, idx)

    # Clean up rank variables if not keeping
    if (!self$design$sim_prm$keep_simulants_rn) {
      for (rn in c(
        "rankstat_smok_quit_yrs",
        "rankstat_smok_dur_ex",
        "rankstat_smok_dur_curr"
      )) {
        if (rn %in% names(sp$pop)) sp$pop[, (rn) := NULL]
      }
    }

    # Ensure smoking histories start from age 12
    sp$pop[age - smok_quit_yrs < 12L, smok_quit_yrs := age - 12L]
    sp$pop[age - smok_dur < 12L, smok_dur := age - 12L]
    sp$pop[
      age - smok_dur - smok_quit_yrs < 12L,
      `:=`(
        smok_dur = as.integer(
          smok_dur / ((smok_dur + smok_quit_yrs) / (age - 12L))
        ),
        smok_quit_yrs = as.integer(
          smok_quit_yrs / ((smok_dur + smok_quit_yrs) / (age - 12L))
        )
      )
    ]

    # Assign smok_incid probabilities
    self$design$exposures$smok_incid$generate(sp$pop, self$design)

    # Assign smok_cessation probabilities
    self$design$exposures$smok_cess$generate(sp$pop, self$design)

    # Handle smok_relapse probabilities
    tbl <-
      read_parquet_dt("./inputs/exposure_distributions/smok_relapse")
    tbl <-
      dcast(tbl, sex + qimd ~ smok_quit_yrs, value.var = "pr")
    nam <- tbl[, paste0(sex, " ", qimd)]
    tbl <-
      as.matrix(tbl[, mget(paste0(1:15))], rownames = nam)

    simsmok(sp$pop, tbl, self$design$sim_prm$smoking_relapse_limit)
    # sp$pop[!(pid_mrk), table(smok_status)]
    # sp$pop[pid == 1, plot(year, smok_status, ylim = c(0, 4))]
    # sp$pop[pid == 10, .(age, smok_status, smok_quit_yrs, smok_dur)]
    # sp$pop[, sum(smok_status == 4)/.N, keyby = year]

    if (self$design$sim_prm$simsmok_calibration) {
      # calculate dif between ref (multinom) and simsmok
      # I will further calibrate to better match HSE
      # Deterministic cell-level random value for calibration adjustments
      cell_rn <- sp$pop[,
        .(rn_clb = rank_smok_clb[1L]),
        keyby = .(year, age, sex, qimd)
      ]
      obs <-
        sp$pop[smok_status == 1L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 1L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0L, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.9,
        dif := dif - 2L
      ]
      ref[
        sex == "men" &
          rn_clb < (1 * clamp((year - min(year)) / 10, 0, 1)),
        dif := dif + 2L
      ]
      ref[
        sex == "women" &
          rn_clb < 0.2,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        age < 49 &
          sex == "men" &
          qimd == "3" &
          rn_clb < 0.5,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          sex == "women" &
          qimd %in% c("4", "5 least deprived") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 50, 69) &
          rn_clb < 0.2,
        dif := dif + 1L
      ]
      ref[
        between(age, 50, 69) &
          sex == "women" &
          qimd == "5 least deprived" &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "men" &
          qimd %in% c("1 most deprived", "2") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "women" &
          qimd %in% c("4d", "2") &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)

      # when not enough never smokers convert those ex smokers with the longer quit years
      tt <-
        sp$pop[
          smok_status %in% 2:3,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = tail(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 1L,
          smok_quit_yrs = 0L,
          smok_dur = 0L,
          smok_cig = 0L
        )
      ]

      # when too many never smokers convert to smok status 2 (occasional)
      tt <-
        sp$pop[
          smok_status %in% 1,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
          .(lpid = length(pid), mdif = max(dif)),
          by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 2L,
          smok_quit_yrs = sp$pop[smok_status == 2L, median(smok_quit_yrs)],
          smok_dur = sp$pop[smok_status == 2L, median(smok_dur)],
          smok_cig = 1L
        )
      ]
      sp$pop[, dif := NULL]

      # Same logic for active smokers
      # I will further calibrate to better match HSE
      # calculate dif between ref (multinom) and simsmok
      obs <-
        sp$pop[smok_status == 4L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 4L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.3,
        dif := dif - 1L
      ]
      ref[
        sex == "women" &
          qimd != "1 most deprived" &
          qimd != "5 least deprived" &
          rn_clb < 0.8,
        dif := dif - 1L
      ]
      ref[
        qimd == "1 most deprived" &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        qimd == "5 least deprived" &
          rn_clb < 0.6,
        dif := dif - 1L
      ] # - reduces
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)

      # when not enough active smokers convert those ex smokers with the shortest quit years
      tt <-
        sp$pop[
          smok_status == 3L,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 4L,
          smok_quit_yrs = 0L,
          smok_dur = smok_dur + 1L
        )
      ] # TODO fix smoking duration

      # when too many never smokers convert to smok status 3
      tt <-
        sp$pop[
          smok_status == 4L,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
          .(lpid = length(pid), mdif = max(dif)),
          by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(smok_status = 3L, smok_quit_yrs = 1L)
      ]
      sp$pop[, dif := NULL]
      sp$pop[, rank_smok_clb := NULL]
      rm(tt, ttt, obs, ref, pid_to_conv, cell_rn)
    }

    # Assign smok_cig
    set(sp$pop, NULL, "smok_cig", 0L)

    # smok_cig_curr for current smokers (smok_status == 4)
    idx <- sp$pop[, which(smok_status == 4L)]

    self$design$exposures$smok_cig_curr$generate(sp$pop, self$design, idx)

    # smok_cig_ex for ex-smokers at initialization (pid_mrk & smok_status == 3)

    idx <- sp$pop[, which((pid_mrk) & smok_status == 3L)]

    self$design$exposures$smok_cig_ex$generate(sp$pop, self$design, idx)

    simsmok_cig(sp$pop) # carry forward smok_cig if smok_status == 3

    sp$pop[smok_cig == 0L & smok_status != 1L, smok_cig := 1L]

    if (self$design$sim_prm$simsmok_calibration) {
      simsmok_postcalibration(sp$pop)
    } # need to be post cig simulation

    sp$pop[, smok_status := factor(smok_status)]

    colnam <- c("prb_smok_incid", "prb_smok_cess", "smok_status_ref")
    if (!self$design$sim_prm$keep_simulants_rn) {
      colnam <- c(
        colnam,
        "rankstat_simsmok"
      )
    }
    sp$pop[, (colnam) := NULL]


    # Generate ETS (BI) 

    # Note at the moment this is independent of smoking prevalence TODO
    # calculate how many each smoker pollutes by year, SHA (not qimd) to
    # be used in scenarios. Ideally correct for mortality
    self$design$exposures$ets$generate(sp$pop, self$design)
    # NOTE for line above invert = true in sim_design yaml so 1 - mu to be
    # equivalent to qbinom(rank_ets, 1, mu). Otherwise rank_ets < mu is
    # equivalent to qbinom(rank_ets, 1, mu, lower.tail = FALSE)). The two
    # have the same prevalence, but correlations are captured correctly only
    # with the 1-mu variant.

    # View(sp$pop[, prop_if(ets == 1)/prop_if(smok_status == "4"), keyby = .(year, sha)])

    # Generate alcohol (ZINBI) 
    self$design$exposures$alcohol$generate(sp$pop, self$design)

    # Generate BMI (BCPEo) 
    self$design$exposures$bmi$generate(sp$pop, self$design)

    # Generate SBP (BCPEo) 
    self$design$exposures$sbp$generate(sp$pop, self$design)

    # Generate BP medication (BI) 
    # Temporarily round sbp for join, then restore
    sp$pop[, `:=`(
      sbp_acc = sbp,
      sbp = as.integer(round(clamp(sbp, 110, 200), -1))
    )]
    self$design$exposures$bp_med$generate(sp$pop, self$design)
    sp$pop[, `:=`(sbp = sbp_acc, sbp_acc = NULL)]

    # TODO calculate probability of dgn HTN

    # Generate tchol (BCT) 
    self$design$exposures$tchol$generate(sp$pop, self$design)

    # Generate HDL (to tchol ratio) (GB1) 
    self$design$exposures$hdl_to_tchol$generate(sp$pop, self$design)


    # NOTE this very highly correlated with hdl level (~0.76) and
    #  highly to tchol (~-0.47). The latter is captured by the correlated RNs

    # Generate statins medication (BI) 
    # Temporarily round tchol for join, then restore
    sp$pop[, `:=`(tchol_acc = tchol, tchol = round(clamp(tchol, 2, 12), 0))]
    self$design$exposures$statin_px$generate(sp$pop, self$design)
    sp$pop[, `:=`(tchol = tchol_acc, tchol_acc = NULL)]

    sp$pop[,
      statin_adherence := qBE(
        rankstat_statin_adherence,
        self$design$sim_prm$statin_adherence,
        0.2
      )
    ]
    sp$pop[,
      bpmed_adherence := qBE(
        rankstat_bpmed_adherence,
        self$design$sim_prm$bpmed_adherence,
        0.2
      )
    ]
    if (!self$design$sim_prm$keep_simulants_rn) {
      sp$pop[,
        c("rankstat_bpmed_adherence", "rankstat_statin_adherence") := NULL
      ]
    }

    if ("age100" %in% names(sp$pop)) {
      sp$pop[, age := NULL]
      setnames(sp$pop, "age100", "age")
    }

    setnames(sp$pop, xps_nam, c(paste0(xps_nam, "_curr_xps")))
  },
  # Transfer the NON-MODELLED part of the deprivation gradient as well as
  # the modelled exposures: the cached PARF table (p0 = background
  # incidence, m0 = background disease mortality, both keyed on dimd) is
  # joined at the decile this scenario forced, not at the simulant's
  # original one. This is what makes it the "Non-Modelled" arm. The Modelled
  # arm above leaves it at the default, "original".
  parf_deprivation = "scenario"
)

IMPACTncd$run(1:n_runs, multicore = TRUE, "PW_Non_Modelled_future_scn")


# Everyone moves to the average deprivation quintile FUTURE ----
## Modelled ----
IMPACTncd$update_primary_prevention_scn(
  function(sp) {
    sc_year <- 26L
    sp$pop[
      year >= sc_year,
      `:=`(dimd = "6", qimd = "3")
    ]
    sp$pop[
      year >= sc_year & rbinom(.N, 1, 0.5) == 1L,
      `:=`(dimd = "5")
    ]

    # first delete existing columns to avoid confusion
    xps_nam <- c(
      "active_days",
      "met",
      "fruit",
      "veg",
      "smok_status",
      "smok_quit_yrs",
      "smok_dur",
      "smok_cig",
      "ets",
      "alcohol",
      "bmi",
      "sbp",
      "bpmed",
      "tchol",
      "statin_px"
    )
    sp$pop[, (c(paste0(xps_nam, "_curr_xps"), "income", "education")) := NULL] # to be regenerated

    if (max(sp$pop$age) > 90L) {
      sp$pop[, age100 := age]
      sp$pop[age > 90L, age := 90L]
    }

    # Generate education
    tbl <- self$design$exposures$education$get_table()
    nam <- intersect(names(sp$pop), names(tbl))
    tt <- tbl[age == min(age)]
    tt <- clone_dt(tt, self$design$sim_prm$sim_horizon_max) # TODO adding design_$sim_prm$sim_horizon_max + design_$sim_prm$maxlag for longer projections
    tt[, ':='(age = age - .id, year = year - .id)] # as the sim progress these will become 30 yo
    tt[, .id := NULL]
    tbl <- rbind(tt, tbl)

    idx <- sp$pop[, .I[1], by = pid]$V1 # index of first row for each individual (where education is generated)
    tt <- sp$pop[
      idx,
      .(pid, year, age, ethnicity, qimd, sex, sha, rankstat_education)
    ]
    tt[
      tbl,
      education := (rankstat_education > ed1) +
        (rankstat_education > ed2) +
        (rankstat_education > ed3) +
        (rankstat_education > ed4) +
        (rankstat_education > ed5) +
        (rankstat_education > ed6) +
        1L,
      on = nam
    ]
    tt[,
       education := factor(
         education,
         levels = 1:7,
         labels = c(
           "NVQ4/NVQ5/Degree or equiv",
           "Higher ed below degree",
           "NVQ3/GCE A Level equiv",
           "NVQ2/GCE O Level equiv",
           "NVQ1/CSE other grade equiv",
           "Foreign/other",
           "No qualification"
         )
       )
    ]
    sp$pop[tt, on = "pid", education := i.education]

    sp$pop[, rankstat_education := NULL]
    rm(tt, idx, tbl, nam)

    # Generate income
    self$design$exposures$income$generate(sp$pop, self$design)

    # Generate active days
    self$design$exposures$active_days$generate(sp$pop, self$design)

    sp$pop[,
           met := as.integer(floor(
             active_days *
               (3L + qbinom(rankstat_pa_met, 8, 3 / 11)) *
               (30 + qexp(rankstat_pa_dur, 1 / 7)) /
               100
           ))
    ]

    sp$pop[, c("rankstat_pa_met", "rankstat_pa_dur") := NULL]

    # Generate fruit consumption (ZISICHEL)
    self$design$exposures$fruit$generate(sp$pop, self$design)

    # Generate veg consumption (DEL)
    self$design$exposures$veg$generate(sp$pop, self$design)

    # Smoking simulation

    # Assign smok_status when pid_mrk == true (the first year an individual enters the simulation (with lags))
    self$design$exposures$smok_status$generate(sp$pop, self$design)
    sp$pop[, smok_status_ref := smok_status]

    # Initialize smoking duration variables
    set(sp$pop, NULL, "smok_quit_yrs", 0L)
    set(sp$pop, NULL, "smok_dur", 0L)

    # Assign smok_quit_yrs and smok_dur for ex-smokers (pid_mrk & smok_status %in% 2:3)
    # Only generate values for rows that need them for efficiency
    idx <- sp$pop[, which((pid_mrk) & smok_status %in% 2:3)]
    self$design$exposures$smok_quit_yrs$generate(sp$pop, self$design, idx)
    self$design$exposures$smok_dur_ex$generate(sp$pop, self$design, idx)

    # Assign smok_dur for current smokers (pid_mrk & smok_status == 4)
    idx <- sp$pop[, which((pid_mrk) & smok_status == 4L)]
    self$design$exposures$smok_dur_curr$generate(sp$pop, self$design, idx)

    # Clean up rank variables if not keeping
    if (!self$design$sim_prm$keep_simulants_rn) {
      for (rn in c(
        "rankstat_smok_quit_yrs",
        "rankstat_smok_dur_ex",
        "rankstat_smok_dur_curr"
      )) {
        if (rn %in% names(sp$pop)) sp$pop[, (rn) := NULL]
      }
    }

    # Ensure smoking histories start from age 12
    sp$pop[age - smok_quit_yrs < 12L, smok_quit_yrs := age - 12L]
    sp$pop[age - smok_dur < 12L, smok_dur := age - 12L]
    sp$pop[
      age - smok_dur - smok_quit_yrs < 12L,
      `:=`(
        smok_dur = as.integer(
          smok_dur / ((smok_dur + smok_quit_yrs) / (age - 12L))
        ),
        smok_quit_yrs = as.integer(
          smok_quit_yrs / ((smok_dur + smok_quit_yrs) / (age - 12L))
        )
      )
    ]

    # Assign smok_incid probabilities
    self$design$exposures$smok_incid$generate(sp$pop, self$design)

    # Assign smok_cessation probabilities
    self$design$exposures$smok_cess$generate(sp$pop, self$design)

    # Handle smok_relapse probabilities
    tbl <-
      read_parquet_dt("./inputs/exposure_distributions/smok_relapse")
    tbl <-
      dcast(tbl, sex + qimd ~ smok_quit_yrs, value.var = "pr")
    nam <- tbl[, paste0(sex, " ", qimd)]
    tbl <-
      as.matrix(tbl[, mget(paste0(1:15))], rownames = nam)

    simsmok(sp$pop, tbl, self$design$sim_prm$smoking_relapse_limit)
    # sp$pop[!(pid_mrk), table(smok_status)]
    # sp$pop[pid == 1, plot(year, smok_status, ylim = c(0, 4))]
    # sp$pop[pid == 10, .(age, smok_status, smok_quit_yrs, smok_dur)]
    # sp$pop[, sum(smok_status == 4)/.N, keyby = year]

    if (self$design$sim_prm$simsmok_calibration) {
      # calculate dif between ref (multinom) and simsmok
      # I will further calibrate to better match HSE
      # Deterministic cell-level random value for calibration adjustments
      cell_rn <- sp$pop[,
                        .(rn_clb = rank_smok_clb[1L]),
                        keyby = .(year, age, sex, qimd)
      ]
      obs <-
        sp$pop[smok_status == 1L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 1L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0L, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.9,
        dif := dif - 2L
      ]
      ref[
        sex == "men" &
          rn_clb < (1 * clamp((year - min(year)) / 10, 0, 1)),
        dif := dif + 2L
      ]
      ref[
        sex == "women" &
          rn_clb < 0.2,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        age < 49 &
          sex == "men" &
          qimd == "3" &
          rn_clb < 0.5,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          sex == "women" &
          qimd %in% c("4", "5 least deprived") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 50, 69) &
          rn_clb < 0.2,
        dif := dif + 1L
      ]
      ref[
        between(age, 50, 69) &
          sex == "women" &
          qimd == "5 least deprived" &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "men" &
          qimd %in% c("1 most deprived", "2") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "women" &
          qimd %in% c("4d", "2") &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)

      # when not enough never smokers convert those ex smokers with the longer quit years
      tt <-
        sp$pop[
          smok_status %in% 2:3,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = tail(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 1L,
          smok_quit_yrs = 0L,
          smok_dur = 0L,
          smok_cig = 0L
        )
      ]

      # when too many never smokers convert to smok status 2 (occasional)
      tt <-
        sp$pop[
          smok_status %in% 1,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
           .(lpid = length(pid), mdif = max(dif)),
           by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 2L,
          smok_quit_yrs = sp$pop[smok_status == 2L, median(smok_quit_yrs)],
          smok_dur = sp$pop[smok_status == 2L, median(smok_dur)],
          smok_cig = 1L
        )
      ]
      sp$pop[, dif := NULL]

      # Same logic for active smokers
      # I will further calibrate to better match HSE
      # calculate dif between ref (multinom) and simsmok
      obs <-
        sp$pop[smok_status == 4L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 4L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.3,
        dif := dif - 1L
      ]
      ref[
        sex == "women" &
          qimd != "1 most deprived" &
          qimd != "5 least deprived" &
          rn_clb < 0.8,
        dif := dif - 1L
      ]
      ref[
        qimd == "1 most deprived" &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        qimd == "5 least deprived" &
          rn_clb < 0.6,
        dif := dif - 1L
      ] # - reduces
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)

      # when not enough active smokers convert those ex smokers with the shortest quit years
      tt <-
        sp$pop[
          smok_status == 3L,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 4L,
          smok_quit_yrs = 0L,
          smok_dur = smok_dur + 1L
        )
      ] # TODO fix smoking duration

      # when too many never smokers convert to smok status 3
      tt <-
        sp$pop[
          smok_status == 4L,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
           .(lpid = length(pid), mdif = max(dif)),
           by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(smok_status = 3L, smok_quit_yrs = 1L)
      ]
      sp$pop[, dif := NULL]
      sp$pop[, rank_smok_clb := NULL]
      rm(tt, ttt, obs, ref, pid_to_conv, cell_rn)
    }

    # Assign smok_cig
    set(sp$pop, NULL, "smok_cig", 0L)

    # smok_cig_curr for current smokers (smok_status == 4)
    idx <- sp$pop[, which(smok_status == 4L)]

    self$design$exposures$smok_cig_curr$generate(sp$pop, self$design, idx)

    # smok_cig_ex for ex-smokers at initialization (pid_mrk & smok_status == 3)

    idx <- sp$pop[, which((pid_mrk) & smok_status == 3L)]

    self$design$exposures$smok_cig_ex$generate(sp$pop, self$design, idx)

    simsmok_cig(sp$pop) # carry forward smok_cig if smok_status == 3

    sp$pop[smok_cig == 0L & smok_status != 1L, smok_cig := 1L]

    if (self$design$sim_prm$simsmok_calibration) {
      simsmok_postcalibration(sp$pop)
    } # need to be post cig simulation

    sp$pop[, smok_status := factor(smok_status)]

    colnam <- c("prb_smok_incid", "prb_smok_cess", "smok_status_ref")
    if (!self$design$sim_prm$keep_simulants_rn) {
      colnam <- c(
        colnam,
        "rankstat_simsmok"
      )
    }
    sp$pop[, (colnam) := NULL]


    # Generate ETS (BI)

    # Note at the moment this is independent of smoking prevalence TODO
    # calculate how many each smoker pollutes by year, SHA (not qimd) to
    # be used in scenarios. Ideally correct for mortality
    self$design$exposures$ets$generate(sp$pop, self$design)
    # NOTE for line above invert = true in sim_design yaml so 1 - mu to be
    # equivalent to qbinom(rank_ets, 1, mu). Otherwise rank_ets < mu is
    # equivalent to qbinom(rank_ets, 1, mu, lower.tail = FALSE)). The two
    # have the same prevalence, but correlations are captured correctly only
    # with the 1-mu variant.

    # View(sp$pop[, prop_if(ets == 1)/prop_if(smok_status == "4"), keyby = .(year, sha)])

    # Generate alcohol (ZINBI)
    self$design$exposures$alcohol$generate(sp$pop, self$design)

    # Generate BMI (BCPEo)
    self$design$exposures$bmi$generate(sp$pop, self$design)

    # Generate SBP (BCPEo)
    self$design$exposures$sbp$generate(sp$pop, self$design)

    # Generate BP medication (BI)
    # Temporarily round sbp for join, then restore
    sp$pop[, `:=`(
      sbp_acc = sbp,
      sbp = as.integer(round(clamp(sbp, 110, 200), -1))
    )]
    self$design$exposures$bp_med$generate(sp$pop, self$design)
    sp$pop[, `:=`(sbp = sbp_acc, sbp_acc = NULL)]

    # TODO calculate probability of dgn HTN

    # Generate tchol (BCT)
    self$design$exposures$tchol$generate(sp$pop, self$design)

    # Generate HDL (to tchol ratio) (GB1)
    self$design$exposures$hdl_to_tchol$generate(sp$pop, self$design)


    # NOTE this very highly correlated with hdl level (~0.76) and
    #  highly to tchol (~-0.47). The latter is captured by the correlated RNs

    # Generate statins medication (BI)
    # Temporarily round tchol for join, then restore
    sp$pop[, `:=`(tchol_acc = tchol, tchol = round(clamp(tchol, 2, 12), 0))]
    self$design$exposures$statin_px$generate(sp$pop, self$design)
    sp$pop[, `:=`(tchol = tchol_acc, tchol_acc = NULL)]

    sp$pop[,
           statin_adherence := qBE(
             rankstat_statin_adherence,
             self$design$sim_prm$statin_adherence,
             0.2
           )
    ]
    sp$pop[,
           bpmed_adherence := qBE(
             rankstat_bpmed_adherence,
             self$design$sim_prm$bpmed_adherence,
             0.2
           )
    ]
    if (!self$design$sim_prm$keep_simulants_rn) {
      sp$pop[,
             c("rankstat_bpmed_adherence", "rankstat_statin_adherence") := NULL
      ]
    }

    if ("age100" %in% names(sp$pop)) {
      sp$pop[, age := NULL]
      setnames(sp$pop, "age100", "age")
    }

    setnames(sp$pop, xps_nam, c(paste0(xps_nam, "_curr_xps")))
  }
)

IMPACTncd$run(1:n_runs, multicore = TRUE, "MG_Modelled_future_scn")

## Non-Modelled ----
IMPACTncd$update_primary_prevention_scn(
  function(sp) {
    sc_year <- 26L
    sp$pop[
      year >= sc_year,
      `:=`(dimd = "6", qimd = "3")
    ]
    sp$pop[
      year >= sc_year & rbinom(.N, 1, 0.5) == 1L,
      `:=`(dimd = "5")
    ]

    # first delete existing columns to avoid confusion
    xps_nam <- c(
      "active_days",
      "met",
      "fruit",
      "veg",
      "smok_status",
      "smok_quit_yrs",
      "smok_dur",
      "smok_cig",
      "ets",
      "alcohol",
      "bmi",
      "sbp",
      "bpmed",
      "tchol",
      "statin_px"
    )
    sp$pop[, (c(paste0(xps_nam, "_curr_xps"), "income", "education")) := NULL] # to be regenerated

    if (max(sp$pop$age) > 90L) {
      sp$pop[, age100 := age]
      sp$pop[age > 90L, age := 90L]
    }

    # Generate education
    tbl <- self$design$exposures$education$get_table()
    nam <- intersect(names(sp$pop), names(tbl))
    tt <- tbl[age == min(age)]
    tt <- clone_dt(tt, self$design$sim_prm$sim_horizon_max) # TODO adding design_$sim_prm$sim_horizon_max + design_$sim_prm$maxlag for longer projections
    tt[, ':='(age = age - .id, year = year - .id)] # as the sim progress these will become 30 yo
    tt[, .id := NULL]
    tbl <- rbind(tt, tbl)

    idx <- sp$pop[, .I[1], by = pid]$V1 # index of first row for each individual (where education is generated)
    tt <- sp$pop[
      idx,
      .(pid, year, age, ethnicity, qimd, sex, sha, rankstat_education)
    ]
    tt[
      tbl,
      education := (rankstat_education > ed1) +
        (rankstat_education > ed2) +
        (rankstat_education > ed3) +
        (rankstat_education > ed4) +
        (rankstat_education > ed5) +
        (rankstat_education > ed6) +
        1L,
      on = nam
    ]
    tt[,
       education := factor(
         education,
         levels = 1:7,
         labels = c(
           "NVQ4/NVQ5/Degree or equiv",
           "Higher ed below degree",
           "NVQ3/GCE A Level equiv",
           "NVQ2/GCE O Level equiv",
           "NVQ1/CSE other grade equiv",
           "Foreign/other",
           "No qualification"
         )
       )
    ]
    sp$pop[tt, on = "pid", education := i.education]

    sp$pop[, rankstat_education := NULL]
    rm(tt, idx, tbl, nam)

    # Generate income
    self$design$exposures$income$generate(sp$pop, self$design)

    # Generate active days
    self$design$exposures$active_days$generate(sp$pop, self$design)

    sp$pop[,
           met := as.integer(floor(
             active_days *
               (3L + qbinom(rankstat_pa_met, 8, 3 / 11)) *
               (30 + qexp(rankstat_pa_dur, 1 / 7)) /
               100
           ))
    ]

    sp$pop[, c("rankstat_pa_met", "rankstat_pa_dur") := NULL]

    # Generate fruit consumption (ZISICHEL)
    self$design$exposures$fruit$generate(sp$pop, self$design)

    # Generate veg consumption (DEL)
    self$design$exposures$veg$generate(sp$pop, self$design)

    # Smoking simulation

    # Assign smok_status when pid_mrk == true (the first year an individual enters the simulation (with lags))
    self$design$exposures$smok_status$generate(sp$pop, self$design)
    sp$pop[, smok_status_ref := smok_status]

    # Initialize smoking duration variables
    set(sp$pop, NULL, "smok_quit_yrs", 0L)
    set(sp$pop, NULL, "smok_dur", 0L)

    # Assign smok_quit_yrs and smok_dur for ex-smokers (pid_mrk & smok_status %in% 2:3)
    # Only generate values for rows that need them for efficiency
    idx <- sp$pop[, which((pid_mrk) & smok_status %in% 2:3)]
    self$design$exposures$smok_quit_yrs$generate(sp$pop, self$design, idx)
    self$design$exposures$smok_dur_ex$generate(sp$pop, self$design, idx)

    # Assign smok_dur for current smokers (pid_mrk & smok_status == 4)
    idx <- sp$pop[, which((pid_mrk) & smok_status == 4L)]
    self$design$exposures$smok_dur_curr$generate(sp$pop, self$design, idx)

    # Clean up rank variables if not keeping
    if (!self$design$sim_prm$keep_simulants_rn) {
      for (rn in c(
        "rankstat_smok_quit_yrs",
        "rankstat_smok_dur_ex",
        "rankstat_smok_dur_curr"
      )) {
        if (rn %in% names(sp$pop)) sp$pop[, (rn) := NULL]
      }
    }

    # Ensure smoking histories start from age 12
    sp$pop[age - smok_quit_yrs < 12L, smok_quit_yrs := age - 12L]
    sp$pop[age - smok_dur < 12L, smok_dur := age - 12L]
    sp$pop[
      age - smok_dur - smok_quit_yrs < 12L,
      `:=`(
        smok_dur = as.integer(
          smok_dur / ((smok_dur + smok_quit_yrs) / (age - 12L))
        ),
        smok_quit_yrs = as.integer(
          smok_quit_yrs / ((smok_dur + smok_quit_yrs) / (age - 12L))
        )
      )
    ]

    # Assign smok_incid probabilities
    self$design$exposures$smok_incid$generate(sp$pop, self$design)

    # Assign smok_cessation probabilities
    self$design$exposures$smok_cess$generate(sp$pop, self$design)

    # Handle smok_relapse probabilities
    tbl <-
      read_parquet_dt("./inputs/exposure_distributions/smok_relapse")
    tbl <-
      dcast(tbl, sex + qimd ~ smok_quit_yrs, value.var = "pr")
    nam <- tbl[, paste0(sex, " ", qimd)]
    tbl <-
      as.matrix(tbl[, mget(paste0(1:15))], rownames = nam)

    simsmok(sp$pop, tbl, self$design$sim_prm$smoking_relapse_limit)
    # sp$pop[!(pid_mrk), table(smok_status)]
    # sp$pop[pid == 1, plot(year, smok_status, ylim = c(0, 4))]
    # sp$pop[pid == 10, .(age, smok_status, smok_quit_yrs, smok_dur)]
    # sp$pop[, sum(smok_status == 4)/.N, keyby = year]

    if (self$design$sim_prm$simsmok_calibration) {
      # calculate dif between ref (multinom) and simsmok
      # I will further calibrate to better match HSE
      # Deterministic cell-level random value for calibration adjustments
      cell_rn <- sp$pop[,
                        .(rn_clb = rank_smok_clb[1L]),
                        keyby = .(year, age, sex, qimd)
      ]
      obs <-
        sp$pop[smok_status == 1L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 1L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0L, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.9,
        dif := dif - 2L
      ]
      ref[
        sex == "men" &
          rn_clb < (1 * clamp((year - min(year)) / 10, 0, 1)),
        dif := dif + 2L
      ]
      ref[
        sex == "women" &
          rn_clb < 0.2,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        age < 49 &
          sex == "men" &
          qimd == "3" &
          rn_clb < 0.5,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          sex == "women" &
          qimd %in% c("4", "5 least deprived") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 50, 69) &
          rn_clb < 0.2,
        dif := dif + 1L
      ]
      ref[
        between(age, 50, 69) &
          sex == "women" &
          qimd == "5 least deprived" &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "men" &
          qimd %in% c("1 most deprived", "2") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "women" &
          qimd %in% c("4d", "2") &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)

      # when not enough never smokers convert those ex smokers with the longer quit years
      tt <-
        sp$pop[
          smok_status %in% 2:3,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = tail(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 1L,
          smok_quit_yrs = 0L,
          smok_dur = 0L,
          smok_cig = 0L
        )
      ]

      # when too many never smokers convert to smok status 2 (occasional)
      tt <-
        sp$pop[
          smok_status %in% 1,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
           .(lpid = length(pid), mdif = max(dif)),
           by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 2L,
          smok_quit_yrs = sp$pop[smok_status == 2L, median(smok_quit_yrs)],
          smok_dur = sp$pop[smok_status == 2L, median(smok_dur)],
          smok_cig = 1L
        )
      ]
      sp$pop[, dif := NULL]

      # Same logic for active smokers
      # I will further calibrate to better match HSE
      # calculate dif between ref (multinom) and simsmok
      obs <-
        sp$pop[smok_status == 4L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 4L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.3,
        dif := dif - 1L
      ]
      ref[
        sex == "women" &
          qimd != "1 most deprived" &
          qimd != "5 least deprived" &
          rn_clb < 0.8,
        dif := dif - 1L
      ]
      ref[
        qimd == "1 most deprived" &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        qimd == "5 least deprived" &
          rn_clb < 0.6,
        dif := dif - 1L
      ] # - reduces
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)

      # when not enough active smokers convert those ex smokers with the shortest quit years
      tt <-
        sp$pop[
          smok_status == 3L,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 4L,
          smok_quit_yrs = 0L,
          smok_dur = smok_dur + 1L
        )
      ] # TODO fix smoking duration

      # when too many never smokers convert to smok status 3
      tt <-
        sp$pop[
          smok_status == 4L,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
           .(lpid = length(pid), mdif = max(dif)),
           by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(smok_status = 3L, smok_quit_yrs = 1L)
      ]
      sp$pop[, dif := NULL]
      sp$pop[, rank_smok_clb := NULL]
      rm(tt, ttt, obs, ref, pid_to_conv, cell_rn)
    }

    # Assign smok_cig
    set(sp$pop, NULL, "smok_cig", 0L)

    # smok_cig_curr for current smokers (smok_status == 4)
    idx <- sp$pop[, which(smok_status == 4L)]

    self$design$exposures$smok_cig_curr$generate(sp$pop, self$design, idx)

    # smok_cig_ex for ex-smokers at initialization (pid_mrk & smok_status == 3)

    idx <- sp$pop[, which((pid_mrk) & smok_status == 3L)]

    self$design$exposures$smok_cig_ex$generate(sp$pop, self$design, idx)

    simsmok_cig(sp$pop) # carry forward smok_cig if smok_status == 3

    sp$pop[smok_cig == 0L & smok_status != 1L, smok_cig := 1L]

    if (self$design$sim_prm$simsmok_calibration) {
      simsmok_postcalibration(sp$pop)
    } # need to be post cig simulation

    sp$pop[, smok_status := factor(smok_status)]

    colnam <- c("prb_smok_incid", "prb_smok_cess", "smok_status_ref")
    if (!self$design$sim_prm$keep_simulants_rn) {
      colnam <- c(
        colnam,
        "rankstat_simsmok"
      )
    }
    sp$pop[, (colnam) := NULL]


    # Generate ETS (BI)

    # Note at the moment this is independent of smoking prevalence TODO
    # calculate how many each smoker pollutes by year, SHA (not qimd) to
    # be used in scenarios. Ideally correct for mortality
    self$design$exposures$ets$generate(sp$pop, self$design)
    # NOTE for line above invert = true in sim_design yaml so 1 - mu to be
    # equivalent to qbinom(rank_ets, 1, mu). Otherwise rank_ets < mu is
    # equivalent to qbinom(rank_ets, 1, mu, lower.tail = FALSE)). The two
    # have the same prevalence, but correlations are captured correctly only
    # with the 1-mu variant.

    # View(sp$pop[, prop_if(ets == 1)/prop_if(smok_status == "4"), keyby = .(year, sha)])

    # Generate alcohol (ZINBI)
    self$design$exposures$alcohol$generate(sp$pop, self$design)

    # Generate BMI (BCPEo)
    self$design$exposures$bmi$generate(sp$pop, self$design)

    # Generate SBP (BCPEo)
    self$design$exposures$sbp$generate(sp$pop, self$design)

    # Generate BP medication (BI)
    # Temporarily round sbp for join, then restore
    sp$pop[, `:=`(
      sbp_acc = sbp,
      sbp = as.integer(round(clamp(sbp, 110, 200), -1))
    )]
    self$design$exposures$bp_med$generate(sp$pop, self$design)
    sp$pop[, `:=`(sbp = sbp_acc, sbp_acc = NULL)]

    # TODO calculate probability of dgn HTN

    # Generate tchol (BCT)
    self$design$exposures$tchol$generate(sp$pop, self$design)

    # Generate HDL (to tchol ratio) (GB1)
    self$design$exposures$hdl_to_tchol$generate(sp$pop, self$design)


    # NOTE this very highly correlated with hdl level (~0.76) and
    #  highly to tchol (~-0.47). The latter is captured by the correlated RNs

    # Generate statins medication (BI)
    # Temporarily round tchol for join, then restore
    sp$pop[, `:=`(tchol_acc = tchol, tchol = round(clamp(tchol, 2, 12), 0))]
    self$design$exposures$statin_px$generate(sp$pop, self$design)
    sp$pop[, `:=`(tchol = tchol_acc, tchol_acc = NULL)]

    sp$pop[,
           statin_adherence := qBE(
             rankstat_statin_adherence,
             self$design$sim_prm$statin_adherence,
             0.2
           )
    ]
    sp$pop[,
           bpmed_adherence := qBE(
             rankstat_bpmed_adherence,
             self$design$sim_prm$bpmed_adherence,
             0.2
           )
    ]
    if (!self$design$sim_prm$keep_simulants_rn) {
      sp$pop[,
             c("rankstat_bpmed_adherence", "rankstat_statin_adherence") := NULL
      ]
    }

    if ("age100" %in% names(sp$pop)) {
      sp$pop[, age := NULL]
      setnames(sp$pop, "age100", "age")
    }

    setnames(sp$pop, xps_nam, c(paste0(xps_nam, "_curr_xps")))
  },
  # Transfer the NON-MODELLED part of the deprivation gradient as well as
  # the modelled exposures: the cached PARF table (p0 = background
  # incidence, m0 = background disease mortality, both keyed on dimd) is
  # joined at the decile this scenario forced, not at the simulant's
  # original one. This is what makes it the "Non-Modelled" arm. The Modelled
  # arm above leaves it at the default, "original".
  parf_deprivation = "scenario"
)

IMPACTncd$run(1:n_runs, multicore = TRUE, "MG_Non_Modelled_future_scn")



# Everyone moved toward the middle quintiles SENSI FUTURE ----
## Modelled ----
IMPACTncd$update_primary_prevention_scn(
  function(sp) {
    sc_year <- 26L
    sp$pop[
      year >= sc_year,
      qimd := fcase(
        qimd == "1 most deprived", "2",
        qimd == "5 least deprived", "4",
        default = "3"
      )
    ]
    sp$pop[
      year >= sc_year,
      dimd := fcase(
        dimd == "1 most deprived", "3",
        dimd == "2", "4",
        dimd == "3", "5",
        dimd == "4", "6",
        dimd == "5", "5",
        dimd == "10 least deprived", "8",
        dimd == "9", "7",
        dimd == "8", "6",
        dimd == "7", "5",
        dimd == "6", "6"
      )
    ]

    # first delete existing columns to avoid confusion
    xps_nam <- c(
      "active_days",
      "met",
      "fruit",
      "veg",
      "smok_status",
      "smok_quit_yrs",
      "smok_dur",
      "smok_cig",
      "ets",
      "alcohol",
      "bmi",
      "sbp",
      "bpmed",
      "tchol",
      "statin_px"
    )
    sp$pop[, (c(paste0(xps_nam, "_curr_xps"), "income", "education")) := NULL] # to be regenerated

    if (max(sp$pop$age) > 90L) {
      sp$pop[, age100 := age]
      sp$pop[age > 90L, age := 90L]
    }

    # Generate education
    tbl <- self$design$exposures$education$get_table()
    nam <- intersect(names(sp$pop), names(tbl))
    tt <- tbl[age == min(age)]
    tt <- clone_dt(tt, self$design$sim_prm$sim_horizon_max) # TODO adding design_$sim_prm$sim_horizon_max + design_$sim_prm$maxlag for longer projections
    tt[, ':='(age = age - .id, year = year - .id)] # as the sim progress these will become 30 yo
    tt[, .id := NULL]
    tbl <- rbind(tt, tbl)

    idx <- sp$pop[, .I[1], by = pid]$V1 # index of first row for each individual (where education is generated)
    tt <- sp$pop[
      idx,
      .(pid, year, age, ethnicity, qimd, sex, sha, rankstat_education)
    ]
    tt[
      tbl,
      education := (rankstat_education > ed1) +
        (rankstat_education > ed2) +
        (rankstat_education > ed3) +
        (rankstat_education > ed4) +
        (rankstat_education > ed5) +
        (rankstat_education > ed6) +
        1L,
      on = nam
    ]
    tt[,
       education := factor(
         education,
         levels = 1:7,
         labels = c(
           "NVQ4/NVQ5/Degree or equiv",
           "Higher ed below degree",
           "NVQ3/GCE A Level equiv",
           "NVQ2/GCE O Level equiv",
           "NVQ1/CSE other grade equiv",
           "Foreign/other",
           "No qualification"
         )
       )
    ]
    sp$pop[tt, on = "pid", education := i.education]

    sp$pop[, rankstat_education := NULL]
    rm(tt, idx, tbl, nam)

    # Generate income
    self$design$exposures$income$generate(sp$pop, self$design)

    # Generate active days
    self$design$exposures$active_days$generate(sp$pop, self$design)

    sp$pop[,
           met := as.integer(floor(
             active_days *
               (3L + qbinom(rankstat_pa_met, 8, 3 / 11)) *
               (30 + qexp(rankstat_pa_dur, 1 / 7)) /
               100
           ))
    ]

    sp$pop[, c("rankstat_pa_met", "rankstat_pa_dur") := NULL]

    # Generate fruit consumption (ZISICHEL)
    self$design$exposures$fruit$generate(sp$pop, self$design)

    # Generate veg consumption (DEL)
    self$design$exposures$veg$generate(sp$pop, self$design)

    # Smoking simulation

    # Assign smok_status when pid_mrk == true (the first year an individual enters the simulation (with lags))
    self$design$exposures$smok_status$generate(sp$pop, self$design)
    sp$pop[, smok_status_ref := smok_status]

    # Initialize smoking duration variables
    set(sp$pop, NULL, "smok_quit_yrs", 0L)
    set(sp$pop, NULL, "smok_dur", 0L)

    # Assign smok_quit_yrs and smok_dur for ex-smokers (pid_mrk & smok_status %in% 2:3)
    # Only generate values for rows that need them for efficiency
    idx <- sp$pop[, which((pid_mrk) & smok_status %in% 2:3)]
    self$design$exposures$smok_quit_yrs$generate(sp$pop, self$design, idx)
    self$design$exposures$smok_dur_ex$generate(sp$pop, self$design, idx)

    # Assign smok_dur for current smokers (pid_mrk & smok_status == 4)
    idx <- sp$pop[, which((pid_mrk) & smok_status == 4L)]
    self$design$exposures$smok_dur_curr$generate(sp$pop, self$design, idx)

    # Clean up rank variables if not keeping
    if (!self$design$sim_prm$keep_simulants_rn) {
      for (rn in c(
        "rankstat_smok_quit_yrs",
        "rankstat_smok_dur_ex",
        "rankstat_smok_dur_curr"
      )) {
        if (rn %in% names(sp$pop)) sp$pop[, (rn) := NULL]
      }
    }

    # Ensure smoking histories start from age 12
    sp$pop[age - smok_quit_yrs < 12L, smok_quit_yrs := age - 12L]
    sp$pop[age - smok_dur < 12L, smok_dur := age - 12L]
    sp$pop[
      age - smok_dur - smok_quit_yrs < 12L,
      `:=`(
        smok_dur = as.integer(
          smok_dur / ((smok_dur + smok_quit_yrs) / (age - 12L))
        ),
        smok_quit_yrs = as.integer(
          smok_quit_yrs / ((smok_dur + smok_quit_yrs) / (age - 12L))
        )
      )
    ]

    # Assign smok_incid probabilities
    self$design$exposures$smok_incid$generate(sp$pop, self$design)

    # Assign smok_cessation probabilities
    self$design$exposures$smok_cess$generate(sp$pop, self$design)

    # Handle smok_relapse probabilities
    tbl <-
      read_parquet_dt("./inputs/exposure_distributions/smok_relapse")
    tbl <-
      dcast(tbl, sex + qimd ~ smok_quit_yrs, value.var = "pr")
    nam <- tbl[, paste0(sex, " ", qimd)]
    tbl <-
      as.matrix(tbl[, mget(paste0(1:15))], rownames = nam)

    simsmok(sp$pop, tbl, self$design$sim_prm$smoking_relapse_limit)
    # sp$pop[!(pid_mrk), table(smok_status)]
    # sp$pop[pid == 1, plot(year, smok_status, ylim = c(0, 4))]
    # sp$pop[pid == 10, .(age, smok_status, smok_quit_yrs, smok_dur)]
    # sp$pop[, sum(smok_status == 4)/.N, keyby = year]

    if (self$design$sim_prm$simsmok_calibration) {
      # calculate dif between ref (multinom) and simsmok
      # I will further calibrate to better match HSE
      # Deterministic cell-level random value for calibration adjustments
      cell_rn <- sp$pop[,
                        .(rn_clb = rank_smok_clb[1L]),
                        keyby = .(year, age, sex, qimd)
      ]
      obs <-
        sp$pop[smok_status == 1L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 1L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0L, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.9,
        dif := dif - 2L
      ]
      ref[
        sex == "men" &
          rn_clb < (1 * clamp((year - min(year)) / 10, 0, 1)),
        dif := dif + 2L
      ]
      ref[
        sex == "women" &
          rn_clb < 0.2,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        age < 49 &
          sex == "men" &
          qimd == "3" &
          rn_clb < 0.5,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          sex == "women" &
          qimd %in% c("4", "5 least deprived") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 50, 69) &
          rn_clb < 0.2,
        dif := dif + 1L
      ]
      ref[
        between(age, 50, 69) &
          sex == "women" &
          qimd == "5 least deprived" &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "men" &
          qimd %in% c("1 most deprived", "2") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "women" &
          qimd %in% c("4d", "2") &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)

      # when not enough never smokers convert those ex smokers with the longer quit years
      tt <-
        sp$pop[
          smok_status %in% 2:3,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = tail(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 1L,
          smok_quit_yrs = 0L,
          smok_dur = 0L,
          smok_cig = 0L
        )
      ]

      # when too many never smokers convert to smok status 2 (occasional)
      tt <-
        sp$pop[
          smok_status %in% 1,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
           .(lpid = length(pid), mdif = max(dif)),
           by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 2L,
          smok_quit_yrs = sp$pop[smok_status == 2L, median(smok_quit_yrs)],
          smok_dur = sp$pop[smok_status == 2L, median(smok_dur)],
          smok_cig = 1L
        )
      ]
      sp$pop[, dif := NULL]

      # Same logic for active smokers
      # I will further calibrate to better match HSE
      # calculate dif between ref (multinom) and simsmok
      obs <-
        sp$pop[smok_status == 4L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 4L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.3,
        dif := dif - 1L
      ]
      ref[
        sex == "women" &
          qimd != "1 most deprived" &
          qimd != "5 least deprived" &
          rn_clb < 0.8,
        dif := dif - 1L
      ]
      ref[
        qimd == "1 most deprived" &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        qimd == "5 least deprived" &
          rn_clb < 0.6,
        dif := dif - 1L
      ] # - reduces
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)

      # when not enough active smokers convert those ex smokers with the shortest quit years
      tt <-
        sp$pop[
          smok_status == 3L,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 4L,
          smok_quit_yrs = 0L,
          smok_dur = smok_dur + 1L
        )
      ] # TODO fix smoking duration

      # when too many never smokers convert to smok status 3
      tt <-
        sp$pop[
          smok_status == 4L,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
           .(lpid = length(pid), mdif = max(dif)),
           by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(smok_status = 3L, smok_quit_yrs = 1L)
      ]
      sp$pop[, dif := NULL]
      sp$pop[, rank_smok_clb := NULL]
      rm(tt, ttt, obs, ref, pid_to_conv, cell_rn)
    }

    # Assign smok_cig
    set(sp$pop, NULL, "smok_cig", 0L)

    # smok_cig_curr for current smokers (smok_status == 4)
    idx <- sp$pop[, which(smok_status == 4L)]

    self$design$exposures$smok_cig_curr$generate(sp$pop, self$design, idx)

    # smok_cig_ex for ex-smokers at initialization (pid_mrk & smok_status == 3)

    idx <- sp$pop[, which((pid_mrk) & smok_status == 3L)]

    self$design$exposures$smok_cig_ex$generate(sp$pop, self$design, idx)

    simsmok_cig(sp$pop) # carry forward smok_cig if smok_status == 3

    sp$pop[smok_cig == 0L & smok_status != 1L, smok_cig := 1L]

    if (self$design$sim_prm$simsmok_calibration) {
      simsmok_postcalibration(sp$pop)
    } # need to be post cig simulation

    sp$pop[, smok_status := factor(smok_status)]

    colnam <- c("prb_smok_incid", "prb_smok_cess", "smok_status_ref")
    if (!self$design$sim_prm$keep_simulants_rn) {
      colnam <- c(
        colnam,
        "rankstat_simsmok"
      )
    }
    sp$pop[, (colnam) := NULL]


    # Generate ETS (BI)

    # Note at the moment this is independent of smoking prevalence TODO
    # calculate how many each smoker pollutes by year, SHA (not qimd) to
    # be used in scenarios. Ideally correct for mortality
    self$design$exposures$ets$generate(sp$pop, self$design)
    # NOTE for line above invert = true in sim_design yaml so 1 - mu to be
    # equivalent to qbinom(rank_ets, 1, mu). Otherwise rank_ets < mu is
    # equivalent to qbinom(rank_ets, 1, mu, lower.tail = FALSE)). The two
    # have the same prevalence, but correlations are captured correctly only
    # with the 1-mu variant.

    # View(sp$pop[, prop_if(ets == 1)/prop_if(smok_status == "4"), keyby = .(year, sha)])

    # Generate alcohol (ZINBI)
    self$design$exposures$alcohol$generate(sp$pop, self$design)

    # Generate BMI (BCPEo)
    self$design$exposures$bmi$generate(sp$pop, self$design)

    # Generate SBP (BCPEo)
    self$design$exposures$sbp$generate(sp$pop, self$design)

    # Generate BP medication (BI)
    # Temporarily round sbp for join, then restore
    sp$pop[, `:=`(
      sbp_acc = sbp,
      sbp = as.integer(round(clamp(sbp, 110, 200), -1))
    )]
    self$design$exposures$bp_med$generate(sp$pop, self$design)
    sp$pop[, `:=`(sbp = sbp_acc, sbp_acc = NULL)]

    # TODO calculate probability of dgn HTN

    # Generate tchol (BCT)
    self$design$exposures$tchol$generate(sp$pop, self$design)

    # Generate HDL (to tchol ratio) (GB1)
    self$design$exposures$hdl_to_tchol$generate(sp$pop, self$design)


    # NOTE this very highly correlated with hdl level (~0.76) and
    #  highly to tchol (~-0.47). The latter is captured by the correlated RNs

    # Generate statins medication (BI)
    # Temporarily round tchol for join, then restore
    sp$pop[, `:=`(tchol_acc = tchol, tchol = round(clamp(tchol, 2, 12), 0))]
    self$design$exposures$statin_px$generate(sp$pop, self$design)
    sp$pop[, `:=`(tchol = tchol_acc, tchol_acc = NULL)]

    sp$pop[,
           statin_adherence := qBE(
             rankstat_statin_adherence,
             self$design$sim_prm$statin_adherence,
             0.2
           )
    ]
    sp$pop[,
           bpmed_adherence := qBE(
             rankstat_bpmed_adherence,
             self$design$sim_prm$bpmed_adherence,
             0.2
           )
    ]
    if (!self$design$sim_prm$keep_simulants_rn) {
      sp$pop[,
             c("rankstat_bpmed_adherence", "rankstat_statin_adherence") := NULL
      ]
    }

    if ("age100" %in% names(sp$pop)) {
      sp$pop[, age := NULL]
      setnames(sp$pop, "age100", "age")
    }

    setnames(sp$pop, xps_nam, c(paste0(xps_nam, "_curr_xps")))
  }
)

IMPACTncd$run(1:n_runs, multicore = TRUE, "MG_sensi_Modelled_future_scn")

## Non-Modelled ----
IMPACTncd$update_primary_prevention_scn(
  function(sp) {
    sc_year <- 26L
    sp$pop[
      year >= sc_year,
      qimd := fcase(
        qimd == "1 most deprived", "2",
        qimd == "5 least deprived", "4",
        default = "3"
      )
    ]
    sp$pop[
      year >= sc_year,
      dimd := fcase(
        dimd == "1 most deprived", "3",
        dimd == "2", "4",
        dimd == "3", "5",
        dimd == "4", "6",
        dimd == "5", "5",
        dimd == "10 least deprived", "8",
        dimd == "9", "7",
        dimd == "8", "6",
        dimd == "7", "5",
        dimd == "6", "6"
      )
    ]
    
    # first delete existing columns to avoid confusion
    xps_nam <- c(
      "active_days",
      "met",
      "fruit",
      "veg",
      "smok_status",
      "smok_quit_yrs",
      "smok_dur",
      "smok_cig",
      "ets",
      "alcohol",
      "bmi",
      "sbp",
      "bpmed",
      "tchol",
      "statin_px"
    )
    sp$pop[, (c(paste0(xps_nam, "_curr_xps"), "income", "education")) := NULL] # to be regenerated

    if (max(sp$pop$age) > 90L) {
      sp$pop[, age100 := age]
      sp$pop[age > 90L, age := 90L]
    }

    # Generate education
    tbl <- self$design$exposures$education$get_table()
    nam <- intersect(names(sp$pop), names(tbl))
    tt <- tbl[age == min(age)]
    tt <- clone_dt(tt, self$design$sim_prm$sim_horizon_max) # TODO adding design_$sim_prm$sim_horizon_max + design_$sim_prm$maxlag for longer projections
    tt[, ':='(age = age - .id, year = year - .id)] # as the sim progress these will become 30 yo
    tt[, .id := NULL]
    tbl <- rbind(tt, tbl)

    idx <- sp$pop[, .I[1], by = pid]$V1 # index of first row for each individual (where education is generated)
    tt <- sp$pop[
      idx,
      .(pid, year, age, ethnicity, qimd, sex, sha, rankstat_education)
    ]
    tt[
      tbl,
      education := (rankstat_education > ed1) +
        (rankstat_education > ed2) +
        (rankstat_education > ed3) +
        (rankstat_education > ed4) +
        (rankstat_education > ed5) +
        (rankstat_education > ed6) +
        1L,
      on = nam
    ]
    tt[,
       education := factor(
         education,
         levels = 1:7,
         labels = c(
           "NVQ4/NVQ5/Degree or equiv",
           "Higher ed below degree",
           "NVQ3/GCE A Level equiv",
           "NVQ2/GCE O Level equiv",
           "NVQ1/CSE other grade equiv",
           "Foreign/other",
           "No qualification"
         )
       )
    ]
    sp$pop[tt, on = "pid", education := i.education]

    sp$pop[, rankstat_education := NULL]
    rm(tt, idx, tbl, nam)

    # Generate income
    self$design$exposures$income$generate(sp$pop, self$design)

    # Generate active days
    self$design$exposures$active_days$generate(sp$pop, self$design)

    sp$pop[,
           met := as.integer(floor(
             active_days *
               (3L + qbinom(rankstat_pa_met, 8, 3 / 11)) *
               (30 + qexp(rankstat_pa_dur, 1 / 7)) /
               100
           ))
    ]

    sp$pop[, c("rankstat_pa_met", "rankstat_pa_dur") := NULL]

    # Generate fruit consumption (ZISICHEL)
    self$design$exposures$fruit$generate(sp$pop, self$design)

    # Generate veg consumption (DEL)
    self$design$exposures$veg$generate(sp$pop, self$design)

    # Smoking simulation

    # Assign smok_status when pid_mrk == true (the first year an individual enters the simulation (with lags))
    self$design$exposures$smok_status$generate(sp$pop, self$design)
    sp$pop[, smok_status_ref := smok_status]

    # Initialize smoking duration variables
    set(sp$pop, NULL, "smok_quit_yrs", 0L)
    set(sp$pop, NULL, "smok_dur", 0L)

    # Assign smok_quit_yrs and smok_dur for ex-smokers (pid_mrk & smok_status %in% 2:3)
    # Only generate values for rows that need them for efficiency
    idx <- sp$pop[, which((pid_mrk) & smok_status %in% 2:3)]
    self$design$exposures$smok_quit_yrs$generate(sp$pop, self$design, idx)
    self$design$exposures$smok_dur_ex$generate(sp$pop, self$design, idx)

    # Assign smok_dur for current smokers (pid_mrk & smok_status == 4)
    idx <- sp$pop[, which((pid_mrk) & smok_status == 4L)]
    self$design$exposures$smok_dur_curr$generate(sp$pop, self$design, idx)

    # Clean up rank variables if not keeping
    if (!self$design$sim_prm$keep_simulants_rn) {
      for (rn in c(
        "rankstat_smok_quit_yrs",
        "rankstat_smok_dur_ex",
        "rankstat_smok_dur_curr"
      )) {
        if (rn %in% names(sp$pop)) sp$pop[, (rn) := NULL]
      }
    }

    # Ensure smoking histories start from age 12
    sp$pop[age - smok_quit_yrs < 12L, smok_quit_yrs := age - 12L]
    sp$pop[age - smok_dur < 12L, smok_dur := age - 12L]
    sp$pop[
      age - smok_dur - smok_quit_yrs < 12L,
      `:=`(
        smok_dur = as.integer(
          smok_dur / ((smok_dur + smok_quit_yrs) / (age - 12L))
        ),
        smok_quit_yrs = as.integer(
          smok_quit_yrs / ((smok_dur + smok_quit_yrs) / (age - 12L))
        )
      )
    ]

    # Assign smok_incid probabilities
    self$design$exposures$smok_incid$generate(sp$pop, self$design)

    # Assign smok_cessation probabilities
    self$design$exposures$smok_cess$generate(sp$pop, self$design)

    # Handle smok_relapse probabilities
    tbl <-
      read_parquet_dt("./inputs/exposure_distributions/smok_relapse")
    tbl <-
      dcast(tbl, sex + qimd ~ smok_quit_yrs, value.var = "pr")
    nam <- tbl[, paste0(sex, " ", qimd)]
    tbl <-
      as.matrix(tbl[, mget(paste0(1:15))], rownames = nam)

    simsmok(sp$pop, tbl, self$design$sim_prm$smoking_relapse_limit)
    # sp$pop[!(pid_mrk), table(smok_status)]
    # sp$pop[pid == 1, plot(year, smok_status, ylim = c(0, 4))]
    # sp$pop[pid == 10, .(age, smok_status, smok_quit_yrs, smok_dur)]
    # sp$pop[, sum(smok_status == 4)/.N, keyby = year]

    if (self$design$sim_prm$simsmok_calibration) {
      # calculate dif between ref (multinom) and simsmok
      # I will further calibrate to better match HSE
      # Deterministic cell-level random value for calibration adjustments
      cell_rn <- sp$pop[,
                        .(rn_clb = rank_smok_clb[1L]),
                        keyby = .(year, age, sex, qimd)
      ]
      obs <-
        sp$pop[smok_status == 1L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 1L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0L, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.9,
        dif := dif - 2L
      ]
      ref[
        sex == "men" &
          rn_clb < (1 * clamp((year - min(year)) / 10, 0, 1)),
        dif := dif + 2L
      ]
      ref[
        sex == "women" &
          rn_clb < 0.2,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        age < 49 &
          sex == "men" &
          qimd == "3" &
          rn_clb < 0.5,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          sex == "women" &
          qimd %in% c("4", "5 least deprived") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 50, 69) &
          rn_clb < 0.2,
        dif := dif + 1L
      ]
      ref[
        between(age, 50, 69) &
          sex == "women" &
          qimd == "5 least deprived" &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "men" &
          qimd %in% c("1 most deprived", "2") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "women" &
          qimd %in% c("4d", "2") &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)

      # when not enough never smokers convert those ex smokers with the longer quit years
      tt <-
        sp$pop[
          smok_status %in% 2:3,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = tail(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 1L,
          smok_quit_yrs = 0L,
          smok_dur = 0L,
          smok_cig = 0L
        )
      ]

      # when too many never smokers convert to smok status 2 (occasional)
      tt <-
        sp$pop[
          smok_status %in% 1,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
           .(lpid = length(pid), mdif = max(dif)),
           by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 2L,
          smok_quit_yrs = sp$pop[smok_status == 2L, median(smok_quit_yrs)],
          smok_dur = sp$pop[smok_status == 2L, median(smok_dur)],
          smok_cig = 1L
        )
      ]
      sp$pop[, dif := NULL]

      # Same logic for active smokers
      # I will further calibrate to better match HSE
      # calculate dif between ref (multinom) and simsmok
      obs <-
        sp$pop[smok_status == 4L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 4L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.3,
        dif := dif - 1L
      ]
      ref[
        sex == "women" &
          qimd != "1 most deprived" &
          qimd != "5 least deprived" &
          rn_clb < 0.8,
        dif := dif - 1L
      ]
      ref[
        qimd == "1 most deprived" &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        qimd == "5 least deprived" &
          rn_clb < 0.6,
        dif := dif - 1L
      ] # - reduces
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)

      # when not enough active smokers convert those ex smokers with the shortest quit years
      tt <-
        sp$pop[
          smok_status == 3L,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 4L,
          smok_quit_yrs = 0L,
          smok_dur = smok_dur + 1L
        )
      ] # TODO fix smoking duration

      # when too many never smokers convert to smok status 3
      tt <-
        sp$pop[
          smok_status == 4L,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
           .(lpid = length(pid), mdif = max(dif)),
           by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(smok_status = 3L, smok_quit_yrs = 1L)
      ]
      sp$pop[, dif := NULL]
      sp$pop[, rank_smok_clb := NULL]
      rm(tt, ttt, obs, ref, pid_to_conv, cell_rn)
    }

    # Assign smok_cig
    set(sp$pop, NULL, "smok_cig", 0L)

    # smok_cig_curr for current smokers (smok_status == 4)
    idx <- sp$pop[, which(smok_status == 4L)]

    self$design$exposures$smok_cig_curr$generate(sp$pop, self$design, idx)

    # smok_cig_ex for ex-smokers at initialization (pid_mrk & smok_status == 3)

    idx <- sp$pop[, which((pid_mrk) & smok_status == 3L)]

    self$design$exposures$smok_cig_ex$generate(sp$pop, self$design, idx)

    simsmok_cig(sp$pop) # carry forward smok_cig if smok_status == 3

    sp$pop[smok_cig == 0L & smok_status != 1L, smok_cig := 1L]

    if (self$design$sim_prm$simsmok_calibration) {
      simsmok_postcalibration(sp$pop)
    } # need to be post cig simulation

    sp$pop[, smok_status := factor(smok_status)]

    colnam <- c("prb_smok_incid", "prb_smok_cess", "smok_status_ref")
    if (!self$design$sim_prm$keep_simulants_rn) {
      colnam <- c(
        colnam,
        "rankstat_simsmok"
      )
    }
    sp$pop[, (colnam) := NULL]


    # Generate ETS (BI)

    # Note at the moment this is independent of smoking prevalence TODO
    # calculate how many each smoker pollutes by year, SHA (not qimd) to
    # be used in scenarios. Ideally correct for mortality
    self$design$exposures$ets$generate(sp$pop, self$design)
    # NOTE for line above invert = true in sim_design yaml so 1 - mu to be
    # equivalent to qbinom(rank_ets, 1, mu). Otherwise rank_ets < mu is
    # equivalent to qbinom(rank_ets, 1, mu, lower.tail = FALSE)). The two
    # have the same prevalence, but correlations are captured correctly only
    # with the 1-mu variant.

    # View(sp$pop[, prop_if(ets == 1)/prop_if(smok_status == "4"), keyby = .(year, sha)])

    # Generate alcohol (ZINBI)
    self$design$exposures$alcohol$generate(sp$pop, self$design)

    # Generate BMI (BCPEo)
    self$design$exposures$bmi$generate(sp$pop, self$design)

    # Generate SBP (BCPEo)
    self$design$exposures$sbp$generate(sp$pop, self$design)

    # Generate BP medication (BI)
    # Temporarily round sbp for join, then restore
    sp$pop[, `:=`(
      sbp_acc = sbp,
      sbp = as.integer(round(clamp(sbp, 110, 200), -1))
    )]
    self$design$exposures$bp_med$generate(sp$pop, self$design)
    sp$pop[, `:=`(sbp = sbp_acc, sbp_acc = NULL)]

    # TODO calculate probability of dgn HTN

    # Generate tchol (BCT)
    self$design$exposures$tchol$generate(sp$pop, self$design)

    # Generate HDL (to tchol ratio) (GB1)
    self$design$exposures$hdl_to_tchol$generate(sp$pop, self$design)


    # NOTE this very highly correlated with hdl level (~0.76) and
    #  highly to tchol (~-0.47). The latter is captured by the correlated RNs

    # Generate statins medication (BI)
    # Temporarily round tchol for join, then restore
    sp$pop[, `:=`(tchol_acc = tchol, tchol = round(clamp(tchol, 2, 12), 0))]
    self$design$exposures$statin_px$generate(sp$pop, self$design)
    sp$pop[, `:=`(tchol = tchol_acc, tchol_acc = NULL)]

    sp$pop[,
           statin_adherence := qBE(
             rankstat_statin_adherence,
             self$design$sim_prm$statin_adherence,
             0.2
           )
    ]
    sp$pop[,
           bpmed_adherence := qBE(
             rankstat_bpmed_adherence,
             self$design$sim_prm$bpmed_adherence,
             0.2
           )
    ]
    if (!self$design$sim_prm$keep_simulants_rn) {
      sp$pop[,
             c("rankstat_bpmed_adherence", "rankstat_statin_adherence") := NULL
      ]
    }

    if ("age100" %in% names(sp$pop)) {
      sp$pop[, age := NULL]
      setnames(sp$pop, "age100", "age")
    }

    setnames(sp$pop, xps_nam, c(paste0(xps_nam, "_curr_xps")))
  },
  # Transfer the NON-MODELLED part of the deprivation gradient as well as
  # the modelled exposures: the cached PARF table (p0 = background
  # incidence, m0 = background disease mortality, both keyed on dimd) is
  # joined at the decile this scenario forced, not at the simulant's
  # original one. This is what makes it the "Non-Modelled" arm. The Modelled
  # arm above leaves it at the default, "original".
  parf_deprivation = "scenario"
)

IMPACTncd$run(1:n_runs, multicore = TRUE, "MG_sensi_Non_Modelled_future_scn")


# The most deprived (Q4 & Q5) improve to Q3 FUTURE ----
## Modelled ----
IMPACTncd$update_primary_prevention_scn(
  function(sp) {
    sc_year <- 26L
    # The target quintile (qimd 3) spans deciles 5 and 6, so movers are split
    # 50/50 between them. `qimd` must therefore be assigned LAST: the split
    # below selects on `qimd %in% c("1 most deprived","2")`, so setting qimd
    # here would make that condition match ZERO rows and land every mover on
    # decile 6 -- half a decile further than intended, and inconsistent with
    # the past+future arm, which already did it in this order. (That is what
    # this arm did until 2026-09-09.)
    #
    # Selecting on qimd alone is sufficient -- resolving the old TODO:
    # `qimd %in% c("1 most deprived","2")` is exactly `dimd %in% 1:4` under the
    # standard decile-pair collapse (1-2 -> q1, 3-4 -> q2, ...), so there is
    # nothing dimd would add.
    sp$pop[
      year >= sc_year & qimd %in% c("1 most deprived","2"),
      `:=`(dimd = "6")
    ]
    sp$pop[
      year >= sc_year & rbinom(.N, 1, 0.5) == 1L & qimd %in% c("1 most deprived","2"),
      `:=`(dimd = "5")
    ]
    sp$pop[
      year >= sc_year & qimd %in% c("1 most deprived","2"),
      `:=`(qimd = "3")
    ]

    # first delete existing columns to avoid confusion
    xps_nam <- c(
      "active_days",
      "met",
      "fruit",
      "veg",
      "smok_status",
      "smok_quit_yrs",
      "smok_dur",
      "smok_cig",
      "ets",
      "alcohol",
      "bmi",
      "sbp",
      "bpmed",
      "tchol",
      "statin_px"
    )
    sp$pop[, (c(paste0(xps_nam, "_curr_xps"), "income", "education")) := NULL] # to be regenerated

    if (max(sp$pop$age) > 90L) {
      sp$pop[, age100 := age]
      sp$pop[age > 90L, age := 90L]
    }

    # Generate education
    tbl <- self$design$exposures$education$get_table()
    nam <- intersect(names(sp$pop), names(tbl))
    tt <- tbl[age == min(age)]
    tt <- clone_dt(tt, self$design$sim_prm$sim_horizon_max) # TODO adding design_$sim_prm$sim_horizon_max + design_$sim_prm$maxlag for longer projections
    tt[, ':='(age = age - .id, year = year - .id)] # as the sim progress these will become 30 yo
    tt[, .id := NULL]
    tbl <- rbind(tt, tbl)

    idx <- sp$pop[, .I[1], by = pid]$V1 # index of first row for each individual (where education is generated)
    tt <- sp$pop[
      idx,
      .(pid, year, age, ethnicity, qimd, sex, sha, rankstat_education)
    ]
    tt[
      tbl,
      education := (rankstat_education > ed1) +
        (rankstat_education > ed2) +
        (rankstat_education > ed3) +
        (rankstat_education > ed4) +
        (rankstat_education > ed5) +
        (rankstat_education > ed6) +
        1L,
      on = nam
    ]
    tt[,
       education := factor(
         education,
         levels = 1:7,
         labels = c(
           "NVQ4/NVQ5/Degree or equiv",
           "Higher ed below degree",
           "NVQ3/GCE A Level equiv",
           "NVQ2/GCE O Level equiv",
           "NVQ1/CSE other grade equiv",
           "Foreign/other",
           "No qualification"
         )
       )
    ]
    sp$pop[tt, on = "pid", education := i.education]

    sp$pop[, rankstat_education := NULL]
    rm(tt, idx, tbl, nam)

    # Generate income
    self$design$exposures$income$generate(sp$pop, self$design)

    # Generate active days
    self$design$exposures$active_days$generate(sp$pop, self$design)

    sp$pop[,
           met := as.integer(floor(
             active_days *
               (3L + qbinom(rankstat_pa_met, 8, 3 / 11)) *
               (30 + qexp(rankstat_pa_dur, 1 / 7)) /
               100
           ))
    ]

    sp$pop[, c("rankstat_pa_met", "rankstat_pa_dur") := NULL]

    # Generate fruit consumption (ZISICHEL)
    self$design$exposures$fruit$generate(sp$pop, self$design)

    # Generate veg consumption (DEL)
    self$design$exposures$veg$generate(sp$pop, self$design)

    # Smoking simulation

    # Assign smok_status when pid_mrk == true (the first year an individual enters the simulation (with lags))
    self$design$exposures$smok_status$generate(sp$pop, self$design)
    sp$pop[, smok_status_ref := smok_status]

    # Initialize smoking duration variables
    set(sp$pop, NULL, "smok_quit_yrs", 0L)
    set(sp$pop, NULL, "smok_dur", 0L)

    # Assign smok_quit_yrs and smok_dur for ex-smokers (pid_mrk & smok_status %in% 2:3)
    # Only generate values for rows that need them for efficiency
    idx <- sp$pop[, which((pid_mrk) & smok_status %in% 2:3)]
    self$design$exposures$smok_quit_yrs$generate(sp$pop, self$design, idx)
    self$design$exposures$smok_dur_ex$generate(sp$pop, self$design, idx)

    # Assign smok_dur for current smokers (pid_mrk & smok_status == 4)
    idx <- sp$pop[, which((pid_mrk) & smok_status == 4L)]
    self$design$exposures$smok_dur_curr$generate(sp$pop, self$design, idx)

    # Clean up rank variables if not keeping
    if (!self$design$sim_prm$keep_simulants_rn) {
      for (rn in c(
        "rankstat_smok_quit_yrs",
        "rankstat_smok_dur_ex",
        "rankstat_smok_dur_curr"
      )) {
        if (rn %in% names(sp$pop)) sp$pop[, (rn) := NULL]
      }
    }

    # Ensure smoking histories start from age 12
    sp$pop[age - smok_quit_yrs < 12L, smok_quit_yrs := age - 12L]
    sp$pop[age - smok_dur < 12L, smok_dur := age - 12L]
    sp$pop[
      age - smok_dur - smok_quit_yrs < 12L,
      `:=`(
        smok_dur = as.integer(
          smok_dur / ((smok_dur + smok_quit_yrs) / (age - 12L))
        ),
        smok_quit_yrs = as.integer(
          smok_quit_yrs / ((smok_dur + smok_quit_yrs) / (age - 12L))
        )
      )
    ]

    # Assign smok_incid probabilities
    self$design$exposures$smok_incid$generate(sp$pop, self$design)

    # Assign smok_cessation probabilities
    self$design$exposures$smok_cess$generate(sp$pop, self$design)

    # Handle smok_relapse probabilities
    tbl <-
      read_parquet_dt("./inputs/exposure_distributions/smok_relapse")
    tbl <-
      dcast(tbl, sex + qimd ~ smok_quit_yrs, value.var = "pr")
    nam <- tbl[, paste0(sex, " ", qimd)]
    tbl <-
      as.matrix(tbl[, mget(paste0(1:15))], rownames = nam)

    simsmok(sp$pop, tbl, self$design$sim_prm$smoking_relapse_limit)
    # sp$pop[!(pid_mrk), table(smok_status)]
    # sp$pop[pid == 1, plot(year, smok_status, ylim = c(0, 4))]
    # sp$pop[pid == 10, .(age, smok_status, smok_quit_yrs, smok_dur)]
    # sp$pop[, sum(smok_status == 4)/.N, keyby = year]

    if (self$design$sim_prm$simsmok_calibration) {
      # calculate dif between ref (multinom) and simsmok
      # I will further calibrate to better match HSE
      # Deterministic cell-level random value for calibration adjustments
      cell_rn <- sp$pop[,
                        .(rn_clb = rank_smok_clb[1L]),
                        keyby = .(year, age, sex, qimd)
      ]
      obs <-
        sp$pop[smok_status == 1L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 1L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0L, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.9,
        dif := dif - 2L
      ]
      ref[
        sex == "men" &
          rn_clb < (1 * clamp((year - min(year)) / 10, 0, 1)),
        dif := dif + 2L
      ]
      ref[
        sex == "women" &
          rn_clb < 0.2,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        age < 49 &
          sex == "men" &
          qimd == "3" &
          rn_clb < 0.5,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          sex == "women" &
          qimd %in% c("4", "5 least deprived") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 50, 69) &
          rn_clb < 0.2,
        dif := dif + 1L
      ]
      ref[
        between(age, 50, 69) &
          sex == "women" &
          qimd == "5 least deprived" &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "men" &
          qimd %in% c("1 most deprived", "2") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "women" &
          qimd %in% c("4d", "2") &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)

      # when not enough never smokers convert those ex smokers with the longer quit years
      tt <-
        sp$pop[
          smok_status %in% 2:3,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = tail(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 1L,
          smok_quit_yrs = 0L,
          smok_dur = 0L,
          smok_cig = 0L
        )
      ]

      # when too many never smokers convert to smok status 2 (occasional)
      tt <-
        sp$pop[
          smok_status %in% 1,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
           .(lpid = length(pid), mdif = max(dif)),
           by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 2L,
          smok_quit_yrs = sp$pop[smok_status == 2L, median(smok_quit_yrs)],
          smok_dur = sp$pop[smok_status == 2L, median(smok_dur)],
          smok_cig = 1L
        )
      ]
      sp$pop[, dif := NULL]

      # Same logic for active smokers
      # I will further calibrate to better match HSE
      # calculate dif between ref (multinom) and simsmok
      obs <-
        sp$pop[smok_status == 4L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 4L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.3,
        dif := dif - 1L
      ]
      ref[
        sex == "women" &
          qimd != "1 most deprived" &
          qimd != "5 least deprived" &
          rn_clb < 0.8,
        dif := dif - 1L
      ]
      ref[
        qimd == "1 most deprived" &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        qimd == "5 least deprived" &
          rn_clb < 0.6,
        dif := dif - 1L
      ] # - reduces
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)

      # when not enough active smokers convert those ex smokers with the shortest quit years
      tt <-
        sp$pop[
          smok_status == 3L,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 4L,
          smok_quit_yrs = 0L,
          smok_dur = smok_dur + 1L
        )
      ] # TODO fix smoking duration

      # when too many never smokers convert to smok status 3
      tt <-
        sp$pop[
          smok_status == 4L,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
           .(lpid = length(pid), mdif = max(dif)),
           by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(smok_status = 3L, smok_quit_yrs = 1L)
      ]
      sp$pop[, dif := NULL]
      sp$pop[, rank_smok_clb := NULL]
      rm(tt, ttt, obs, ref, pid_to_conv, cell_rn)
    }

    # Assign smok_cig
    set(sp$pop, NULL, "smok_cig", 0L)

    # smok_cig_curr for current smokers (smok_status == 4)
    idx <- sp$pop[, which(smok_status == 4L)]

    self$design$exposures$smok_cig_curr$generate(sp$pop, self$design, idx)

    # smok_cig_ex for ex-smokers at initialization (pid_mrk & smok_status == 3)

    idx <- sp$pop[, which((pid_mrk) & smok_status == 3L)]

    self$design$exposures$smok_cig_ex$generate(sp$pop, self$design, idx)

    simsmok_cig(sp$pop) # carry forward smok_cig if smok_status == 3

    sp$pop[smok_cig == 0L & smok_status != 1L, smok_cig := 1L]

    if (self$design$sim_prm$simsmok_calibration) {
      simsmok_postcalibration(sp$pop)
    } # need to be post cig simulation

    sp$pop[, smok_status := factor(smok_status)]

    colnam <- c("prb_smok_incid", "prb_smok_cess", "smok_status_ref")
    if (!self$design$sim_prm$keep_simulants_rn) {
      colnam <- c(
        colnam,
        "rankstat_simsmok"
      )
    }
    sp$pop[, (colnam) := NULL]


    # Generate ETS (BI)

    # Note at the moment this is independent of smoking prevalence TODO
    # calculate how many each smoker pollutes by year, SHA (not qimd) to
    # be used in scenarios. Ideally correct for mortality
    self$design$exposures$ets$generate(sp$pop, self$design)
    # NOTE for line above invert = true in sim_design yaml so 1 - mu to be
    # equivalent to qbinom(rank_ets, 1, mu). Otherwise rank_ets < mu is
    # equivalent to qbinom(rank_ets, 1, mu, lower.tail = FALSE)). The two
    # have the same prevalence, but correlations are captured correctly only
    # with the 1-mu variant.

    # View(sp$pop[, prop_if(ets == 1)/prop_if(smok_status == "4"), keyby = .(year, sha)])

    # Generate alcohol (ZINBI)
    self$design$exposures$alcohol$generate(sp$pop, self$design)

    # Generate BMI (BCPEo)
    self$design$exposures$bmi$generate(sp$pop, self$design)

    # Generate SBP (BCPEo)
    self$design$exposures$sbp$generate(sp$pop, self$design)

    # Generate BP medication (BI)
    # Temporarily round sbp for join, then restore
    sp$pop[, `:=`(
      sbp_acc = sbp,
      sbp = as.integer(round(clamp(sbp, 110, 200), -1))
    )]
    self$design$exposures$bp_med$generate(sp$pop, self$design)
    sp$pop[, `:=`(sbp = sbp_acc, sbp_acc = NULL)]

    # TODO calculate probability of dgn HTN

    # Generate tchol (BCT)
    self$design$exposures$tchol$generate(sp$pop, self$design)

    # Generate HDL (to tchol ratio) (GB1)
    self$design$exposures$hdl_to_tchol$generate(sp$pop, self$design)


    # NOTE this very highly correlated with hdl level (~0.76) and
    #  highly to tchol (~-0.47). The latter is captured by the correlated RNs

    # Generate statins medication (BI)
    # Temporarily round tchol for join, then restore
    sp$pop[, `:=`(tchol_acc = tchol, tchol = round(clamp(tchol, 2, 12), 0))]
    self$design$exposures$statin_px$generate(sp$pop, self$design)
    sp$pop[, `:=`(tchol = tchol_acc, tchol_acc = NULL)]

    sp$pop[,
           statin_adherence := qBE(
             rankstat_statin_adherence,
             self$design$sim_prm$statin_adherence,
             0.2
           )
    ]
    sp$pop[,
           bpmed_adherence := qBE(
             rankstat_bpmed_adherence,
             self$design$sim_prm$bpmed_adherence,
             0.2
           )
    ]
    if (!self$design$sim_prm$keep_simulants_rn) {
      sp$pop[,
             c("rankstat_bpmed_adherence", "rankstat_statin_adherence") := NULL
      ]
    }

    if ("age100" %in% names(sp$pop)) {
      sp$pop[, age := NULL]
      setnames(sp$pop, "age100", "age")
    }

    setnames(sp$pop, xps_nam, c(paste0(xps_nam, "_curr_xps")))
  }
)

IMPACTncd$run(1:n_runs, multicore = TRUE, "LUP_Modelled_future_scn")

## Non-Modelled ----
IMPACTncd$update_primary_prevention_scn(
  function(sp) {
    sc_year <- 26L
    # The target quintile (qimd 3) spans deciles 5 and 6, so movers are split
    # 50/50 between them. `qimd` must therefore be assigned LAST: the split
    # below selects on `qimd %in% c("1 most deprived","2")`, so setting qimd
    # here would make that condition match ZERO rows and land every mover on
    # decile 6 -- half a decile further than intended, and inconsistent with
    # the past+future arm, which already did it in this order. (That is what
    # this arm did until 2026-09-09.)
    #
    # Selecting on qimd alone is sufficient -- resolving the old TODO:
    # `qimd %in% c("1 most deprived","2")` is exactly `dimd %in% 1:4` under the
    # standard decile-pair collapse (1-2 -> q1, 3-4 -> q2, ...), so there is
    # nothing dimd would add.
    sp$pop[
      year >= sc_year & qimd %in% c("1 most deprived","2"),
      `:=`(dimd = "6")
    ]
    sp$pop[
      year >= sc_year & rbinom(.N, 1, 0.5) == 1L & qimd %in% c("1 most deprived","2"),
      `:=`(dimd = "5")
    ]
    sp$pop[
      year >= sc_year & qimd %in% c("1 most deprived","2"),
      `:=`(qimd = "3")
    ]

    # first delete existing columns to avoid confusion
    xps_nam <- c(
      "active_days",
      "met",
      "fruit",
      "veg",
      "smok_status",
      "smok_quit_yrs",
      "smok_dur",
      "smok_cig",
      "ets",
      "alcohol",
      "bmi",
      "sbp",
      "bpmed",
      "tchol",
      "statin_px"
    )
    sp$pop[, (c(paste0(xps_nam, "_curr_xps"), "income", "education")) := NULL] # to be regenerated

    if (max(sp$pop$age) > 90L) {
      sp$pop[, age100 := age]
      sp$pop[age > 90L, age := 90L]
    }

    # Generate education
    tbl <- self$design$exposures$education$get_table()
    nam <- intersect(names(sp$pop), names(tbl))
    tt <- tbl[age == min(age)]
    tt <- clone_dt(tt, self$design$sim_prm$sim_horizon_max) # TODO adding design_$sim_prm$sim_horizon_max + design_$sim_prm$maxlag for longer projections
    tt[, ':='(age = age - .id, year = year - .id)] # as the sim progress these will become 30 yo
    tt[, .id := NULL]
    tbl <- rbind(tt, tbl)

    idx <- sp$pop[, .I[1], by = pid]$V1 # index of first row for each individual (where education is generated)
    tt <- sp$pop[
      idx,
      .(pid, year, age, ethnicity, qimd, sex, sha, rankstat_education)
    ]
    tt[
      tbl,
      education := (rankstat_education > ed1) +
        (rankstat_education > ed2) +
        (rankstat_education > ed3) +
        (rankstat_education > ed4) +
        (rankstat_education > ed5) +
        (rankstat_education > ed6) +
        1L,
      on = nam
    ]
    tt[,
       education := factor(
         education,
         levels = 1:7,
         labels = c(
           "NVQ4/NVQ5/Degree or equiv",
           "Higher ed below degree",
           "NVQ3/GCE A Level equiv",
           "NVQ2/GCE O Level equiv",
           "NVQ1/CSE other grade equiv",
           "Foreign/other",
           "No qualification"
         )
       )
    ]
    sp$pop[tt, on = "pid", education := i.education]

    sp$pop[, rankstat_education := NULL]
    rm(tt, idx, tbl, nam)

    # Generate income
    self$design$exposures$income$generate(sp$pop, self$design)

    # Generate active days
    self$design$exposures$active_days$generate(sp$pop, self$design)

    sp$pop[,
           met := as.integer(floor(
             active_days *
               (3L + qbinom(rankstat_pa_met, 8, 3 / 11)) *
               (30 + qexp(rankstat_pa_dur, 1 / 7)) /
               100
           ))
    ]

    sp$pop[, c("rankstat_pa_met", "rankstat_pa_dur") := NULL]

    # Generate fruit consumption (ZISICHEL)
    self$design$exposures$fruit$generate(sp$pop, self$design)

    # Generate veg consumption (DEL)
    self$design$exposures$veg$generate(sp$pop, self$design)

    # Smoking simulation

    # Assign smok_status when pid_mrk == true (the first year an individual enters the simulation (with lags))
    self$design$exposures$smok_status$generate(sp$pop, self$design)
    sp$pop[, smok_status_ref := smok_status]

    # Initialize smoking duration variables
    set(sp$pop, NULL, "smok_quit_yrs", 0L)
    set(sp$pop, NULL, "smok_dur", 0L)

    # Assign smok_quit_yrs and smok_dur for ex-smokers (pid_mrk & smok_status %in% 2:3)
    # Only generate values for rows that need them for efficiency
    idx <- sp$pop[, which((pid_mrk) & smok_status %in% 2:3)]
    self$design$exposures$smok_quit_yrs$generate(sp$pop, self$design, idx)
    self$design$exposures$smok_dur_ex$generate(sp$pop, self$design, idx)

    # Assign smok_dur for current smokers (pid_mrk & smok_status == 4)
    idx <- sp$pop[, which((pid_mrk) & smok_status == 4L)]
    self$design$exposures$smok_dur_curr$generate(sp$pop, self$design, idx)

    # Clean up rank variables if not keeping
    if (!self$design$sim_prm$keep_simulants_rn) {
      for (rn in c(
        "rankstat_smok_quit_yrs",
        "rankstat_smok_dur_ex",
        "rankstat_smok_dur_curr"
      )) {
        if (rn %in% names(sp$pop)) sp$pop[, (rn) := NULL]
      }
    }

    # Ensure smoking histories start from age 12
    sp$pop[age - smok_quit_yrs < 12L, smok_quit_yrs := age - 12L]
    sp$pop[age - smok_dur < 12L, smok_dur := age - 12L]
    sp$pop[
      age - smok_dur - smok_quit_yrs < 12L,
      `:=`(
        smok_dur = as.integer(
          smok_dur / ((smok_dur + smok_quit_yrs) / (age - 12L))
        ),
        smok_quit_yrs = as.integer(
          smok_quit_yrs / ((smok_dur + smok_quit_yrs) / (age - 12L))
        )
      )
    ]

    # Assign smok_incid probabilities
    self$design$exposures$smok_incid$generate(sp$pop, self$design)

    # Assign smok_cessation probabilities
    self$design$exposures$smok_cess$generate(sp$pop, self$design)

    # Handle smok_relapse probabilities
    tbl <-
      read_parquet_dt("./inputs/exposure_distributions/smok_relapse")
    tbl <-
      dcast(tbl, sex + qimd ~ smok_quit_yrs, value.var = "pr")
    nam <- tbl[, paste0(sex, " ", qimd)]
    tbl <-
      as.matrix(tbl[, mget(paste0(1:15))], rownames = nam)

    simsmok(sp$pop, tbl, self$design$sim_prm$smoking_relapse_limit)
    # sp$pop[!(pid_mrk), table(smok_status)]
    # sp$pop[pid == 1, plot(year, smok_status, ylim = c(0, 4))]
    # sp$pop[pid == 10, .(age, smok_status, smok_quit_yrs, smok_dur)]
    # sp$pop[, sum(smok_status == 4)/.N, keyby = year]

    if (self$design$sim_prm$simsmok_calibration) {
      # calculate dif between ref (multinom) and simsmok
      # I will further calibrate to better match HSE
      # Deterministic cell-level random value for calibration adjustments
      cell_rn <- sp$pop[,
                        .(rn_clb = rank_smok_clb[1L]),
                        keyby = .(year, age, sex, qimd)
      ]
      obs <-
        sp$pop[smok_status == 1L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 1L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0L, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.9,
        dif := dif - 2L
      ]
      ref[
        sex == "men" &
          rn_clb < (1 * clamp((year - min(year)) / 10, 0, 1)),
        dif := dif + 2L
      ]
      ref[
        sex == "women" &
          rn_clb < 0.2,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        age < 49 &
          sex == "men" &
          qimd == "3" &
          rn_clb < 0.5,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          sex == "women" &
          qimd %in% c("4", "5 least deprived") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 50, 69) &
          rn_clb < 0.2,
        dif := dif + 1L
      ]
      ref[
        between(age, 50, 69) &
          sex == "women" &
          qimd == "5 least deprived" &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "men" &
          qimd %in% c("1 most deprived", "2") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "women" &
          qimd %in% c("4d", "2") &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)

      # when not enough never smokers convert those ex smokers with the longer quit years
      tt <-
        sp$pop[
          smok_status %in% 2:3,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = tail(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 1L,
          smok_quit_yrs = 0L,
          smok_dur = 0L,
          smok_cig = 0L
        )
      ]

      # when too many never smokers convert to smok status 2 (occasional)
      tt <-
        sp$pop[
          smok_status %in% 1,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
           .(lpid = length(pid), mdif = max(dif)),
           by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 2L,
          smok_quit_yrs = sp$pop[smok_status == 2L, median(smok_quit_yrs)],
          smok_dur = sp$pop[smok_status == 2L, median(smok_dur)],
          smok_cig = 1L
        )
      ]
      sp$pop[, dif := NULL]

      # Same logic for active smokers
      # I will further calibrate to better match HSE
      # calculate dif between ref (multinom) and simsmok
      obs <-
        sp$pop[smok_status == 4L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 4L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.3,
        dif := dif - 1L
      ]
      ref[
        sex == "women" &
          qimd != "1 most deprived" &
          qimd != "5 least deprived" &
          rn_clb < 0.8,
        dif := dif - 1L
      ]
      ref[
        qimd == "1 most deprived" &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        qimd == "5 least deprived" &
          rn_clb < 0.6,
        dif := dif - 1L
      ] # - reduces
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)

      # when not enough active smokers convert those ex smokers with the shortest quit years
      tt <-
        sp$pop[
          smok_status == 3L,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 4L,
          smok_quit_yrs = 0L,
          smok_dur = smok_dur + 1L
        )
      ] # TODO fix smoking duration

      # when too many never smokers convert to smok status 3
      tt <-
        sp$pop[
          smok_status == 4L,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
           .(lpid = length(pid), mdif = max(dif)),
           by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(smok_status = 3L, smok_quit_yrs = 1L)
      ]
      sp$pop[, dif := NULL]
      sp$pop[, rank_smok_clb := NULL]
      rm(tt, ttt, obs, ref, pid_to_conv, cell_rn)
    }

    # Assign smok_cig
    set(sp$pop, NULL, "smok_cig", 0L)

    # smok_cig_curr for current smokers (smok_status == 4)
    idx <- sp$pop[, which(smok_status == 4L)]

    self$design$exposures$smok_cig_curr$generate(sp$pop, self$design, idx)

    # smok_cig_ex for ex-smokers at initialization (pid_mrk & smok_status == 3)

    idx <- sp$pop[, which((pid_mrk) & smok_status == 3L)]

    self$design$exposures$smok_cig_ex$generate(sp$pop, self$design, idx)

    simsmok_cig(sp$pop) # carry forward smok_cig if smok_status == 3

    sp$pop[smok_cig == 0L & smok_status != 1L, smok_cig := 1L]

    if (self$design$sim_prm$simsmok_calibration) {
      simsmok_postcalibration(sp$pop)
    } # need to be post cig simulation

    sp$pop[, smok_status := factor(smok_status)]

    colnam <- c("prb_smok_incid", "prb_smok_cess", "smok_status_ref")
    if (!self$design$sim_prm$keep_simulants_rn) {
      colnam <- c(
        colnam,
        "rankstat_simsmok"
      )
    }
    sp$pop[, (colnam) := NULL]


    # Generate ETS (BI)

    # Note at the moment this is independent of smoking prevalence TODO
    # calculate how many each smoker pollutes by year, SHA (not qimd) to
    # be used in scenarios. Ideally correct for mortality
    self$design$exposures$ets$generate(sp$pop, self$design)
    # NOTE for line above invert = true in sim_design yaml so 1 - mu to be
    # equivalent to qbinom(rank_ets, 1, mu). Otherwise rank_ets < mu is
    # equivalent to qbinom(rank_ets, 1, mu, lower.tail = FALSE)). The two
    # have the same prevalence, but correlations are captured correctly only
    # with the 1-mu variant.

    # View(sp$pop[, prop_if(ets == 1)/prop_if(smok_status == "4"), keyby = .(year, sha)])

    # Generate alcohol (ZINBI)
    self$design$exposures$alcohol$generate(sp$pop, self$design)

    # Generate BMI (BCPEo)
    self$design$exposures$bmi$generate(sp$pop, self$design)

    # Generate SBP (BCPEo)
    self$design$exposures$sbp$generate(sp$pop, self$design)

    # Generate BP medication (BI)
    # Temporarily round sbp for join, then restore
    sp$pop[, `:=`(
      sbp_acc = sbp,
      sbp = as.integer(round(clamp(sbp, 110, 200), -1))
    )]
    self$design$exposures$bp_med$generate(sp$pop, self$design)
    sp$pop[, `:=`(sbp = sbp_acc, sbp_acc = NULL)]

    # TODO calculate probability of dgn HTN

    # Generate tchol (BCT)
    self$design$exposures$tchol$generate(sp$pop, self$design)

    # Generate HDL (to tchol ratio) (GB1)
    self$design$exposures$hdl_to_tchol$generate(sp$pop, self$design)


    # NOTE this very highly correlated with hdl level (~0.76) and
    #  highly to tchol (~-0.47). The latter is captured by the correlated RNs

    # Generate statins medication (BI) -
    # Temporarily round tchol for join, then restore
    sp$pop[, `:=`(tchol_acc = tchol, tchol = round(clamp(tchol, 2, 12), 0))]
    self$design$exposures$statin_px$generate(sp$pop, self$design)
    sp$pop[, `:=`(tchol = tchol_acc, tchol_acc = NULL)]

    sp$pop[,
           statin_adherence := qBE(
             rankstat_statin_adherence,
             self$design$sim_prm$statin_adherence,
             0.2
           )
    ]
    sp$pop[,
           bpmed_adherence := qBE(
             rankstat_bpmed_adherence,
             self$design$sim_prm$bpmed_adherence,
             0.2
           )
    ]
    if (!self$design$sim_prm$keep_simulants_rn) {
      sp$pop[,
             c("rankstat_bpmed_adherence", "rankstat_statin_adherence") := NULL
      ]
    }

    if ("age100" %in% names(sp$pop)) {
      sp$pop[, age := NULL]
      setnames(sp$pop, "age100", "age")
    }

    setnames(sp$pop, xps_nam, c(paste0(xps_nam, "_curr_xps")))
  },
  # Transfer the NON-MODELLED part of the deprivation gradient as well as
  # the modelled exposures: the cached PARF table (p0 = background
  # incidence, m0 = background disease mortality, both keyed on dimd) is
  # joined at the decile this scenario forced, not at the simulant's
  # original one. This is what makes it the "Non-Modelled" arm. The Modelled
  # arm above leaves it at the default, "original".
  parf_deprivation = "scenario"
)

IMPACTncd$run(1:n_runs, multicore = TRUE, "LUP_Non_Modelled_future_scn")

# PAST+FUTURE ----
# Everyone moves to the lowest deprivation quintile ----
## Modelled ----
IMPACTncd$update_primary_prevention_scn(
  function(sp) {
    sc_year <- 0L
    sp$pop[
      year >= sc_year,
      `:=`(dimd = "10 least deprived", qimd = "5 least deprived")
    ]
    
    # first delete existing columns to avoid confusion
    xps_nam <- c(
      "active_days",
      "met",
      "fruit",
      "veg",
      "smok_status",
      "smok_quit_yrs",
      "smok_dur",
      "smok_cig",
      "ets",
      "alcohol",
      "bmi",
      "sbp",
      "bpmed",
      "tchol",
      "statin_px"
    )
    sp$pop[, (c(paste0(xps_nam, "_curr_xps"), "income", "education")) := NULL] # to be regenerated
    
    if (max(sp$pop$age) > 90L) {
      sp$pop[, age100 := age]
      sp$pop[age > 90L, age := 90L]
    }
    
    # Generate education
    tbl <- self$design$exposures$education$get_table()
    nam <- intersect(names(sp$pop), names(tbl))
    tt <- tbl[age == min(age)]
    tt <- clone_dt(tt, self$design$sim_prm$sim_horizon_max) # TODO adding design_$sim_prm$sim_horizon_max + design_$sim_prm$maxlag for longer projections
    tt[, ':='(age = age - .id, year = year - .id)] # as the sim progress these will become 30 yo
    tt[, .id := NULL]
    tbl <- rbind(tt, tbl)
    
    idx <- sp$pop[, .I[1], by = pid]$V1 # index of first row for each individual (where education is generated)
    tt <- sp$pop[
      idx,
      .(pid, year, age, ethnicity, qimd, sex, sha, rankstat_education)
    ]
    tt[
      tbl,
      education := (rankstat_education > ed1) +
        (rankstat_education > ed2) +
        (rankstat_education > ed3) +
        (rankstat_education > ed4) +
        (rankstat_education > ed5) +
        (rankstat_education > ed6) +
        1L,
      on = nam
    ]
    tt[,
       education := factor(
         education,
         levels = 1:7,
         labels = c(
           "NVQ4/NVQ5/Degree or equiv",
           "Higher ed below degree",
           "NVQ3/GCE A Level equiv",
           "NVQ2/GCE O Level equiv",
           "NVQ1/CSE other grade equiv",
           "Foreign/other",
           "No qualification"
         )
       )
    ]
    sp$pop[tt, on = "pid", education := i.education]
    
    sp$pop[, rankstat_education := NULL]
    rm(tt, idx, tbl, nam)
    
    # Generate income 
    self$design$exposures$income$generate(sp$pop, self$design)
    
    # Generate active days 
    self$design$exposures$active_days$generate(sp$pop, self$design)
    
    sp$pop[,
           met := as.integer(floor(
             active_days *
               (3L + qbinom(rankstat_pa_met, 8, 3 / 11)) *
               (30 + qexp(rankstat_pa_dur, 1 / 7)) /
               100
           ))
    ]
    
    sp$pop[, c("rankstat_pa_met", "rankstat_pa_dur") := NULL]
    
    # Generate fruit consumption (ZISICHEL) 
    self$design$exposures$fruit$generate(sp$pop, self$design)
    
    # Generate veg consumption (DEL)
    self$design$exposures$veg$generate(sp$pop, self$design)
    
    # Smoking simulation
    
    # Assign smok_status when pid_mrk == true (the first year an individual enters the simulation (with lags))
    self$design$exposures$smok_status$generate(sp$pop, self$design)
    sp$pop[, smok_status_ref := smok_status]
    
    # Initialize smoking duration variables
    set(sp$pop, NULL, "smok_quit_yrs", 0L)
    set(sp$pop, NULL, "smok_dur", 0L)
    
    # Assign smok_quit_yrs and smok_dur for ex-smokers (pid_mrk & smok_status %in% 2:3)
    # Only generate values for rows that need them for efficiency
    idx <- sp$pop[, which((pid_mrk) & smok_status %in% 2:3)]
    self$design$exposures$smok_quit_yrs$generate(sp$pop, self$design, idx)
    self$design$exposures$smok_dur_ex$generate(sp$pop, self$design, idx)
    
    # Assign smok_dur for current smokers (pid_mrk & smok_status == 4)
    idx <- sp$pop[, which((pid_mrk) & smok_status == 4L)]
    self$design$exposures$smok_dur_curr$generate(sp$pop, self$design, idx)
    
    # Clean up rank variables if not keeping
    if (!self$design$sim_prm$keep_simulants_rn) {
      for (rn in c(
        "rankstat_smok_quit_yrs",
        "rankstat_smok_dur_ex",
        "rankstat_smok_dur_curr"
      )) {
        if (rn %in% names(sp$pop)) sp$pop[, (rn) := NULL]
      }
    }
    
    # Ensure smoking histories start from age 12
    sp$pop[age - smok_quit_yrs < 12L, smok_quit_yrs := age - 12L]
    sp$pop[age - smok_dur < 12L, smok_dur := age - 12L]
    sp$pop[
      age - smok_dur - smok_quit_yrs < 12L,
      `:=`(
        smok_dur = as.integer(
          smok_dur / ((smok_dur + smok_quit_yrs) / (age - 12L))
        ),
        smok_quit_yrs = as.integer(
          smok_quit_yrs / ((smok_dur + smok_quit_yrs) / (age - 12L))
        )
      )
    ]
    
    # Assign smok_incid probabilities
    self$design$exposures$smok_incid$generate(sp$pop, self$design)
    
    # Assign smok_cessation probabilities
    self$design$exposures$smok_cess$generate(sp$pop, self$design)
    
    # Handle smok_relapse probabilities
    tbl <-
      read_parquet_dt("./inputs/exposure_distributions/smok_relapse")
    tbl <-
      dcast(tbl, sex + qimd ~ smok_quit_yrs, value.var = "pr")
    nam <- tbl[, paste0(sex, " ", qimd)]
    tbl <-
      as.matrix(tbl[, mget(paste0(1:15))], rownames = nam)
    
    simsmok(sp$pop, tbl, self$design$sim_prm$smoking_relapse_limit)
    # sp$pop[!(pid_mrk), table(smok_status)]
    # sp$pop[pid == 1, plot(year, smok_status, ylim = c(0, 4))]
    # sp$pop[pid == 10, .(age, smok_status, smok_quit_yrs, smok_dur)]
    # sp$pop[, sum(smok_status == 4)/.N, keyby = year]
    
    if (self$design$sim_prm$simsmok_calibration) {
      # calculate dif between ref (multinom) and simsmok
      # I will further calibrate to better match HSE
      # Deterministic cell-level random value for calibration adjustments
      cell_rn <- sp$pop[,
                        .(rn_clb = rank_smok_clb[1L]),
                        keyby = .(year, age, sex, qimd)
      ]
      obs <-
        sp$pop[smok_status == 1L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 1L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0L, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.9,
        dif := dif - 2L
      ]
      ref[
        sex == "men" &
          rn_clb < (1 * clamp((year - min(year)) / 10, 0, 1)),
        dif := dif + 2L
      ]
      ref[
        sex == "women" &
          rn_clb < 0.2,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        age < 49 &
          sex == "men" &
          qimd == "3" &
          rn_clb < 0.5,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          sex == "women" &
          qimd %in% c("4", "5 least deprived") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 50, 69) &
          rn_clb < 0.2,
        dif := dif + 1L
      ]
      ref[
        between(age, 50, 69) &
          sex == "women" &
          qimd == "5 least deprived" &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "men" &
          qimd %in% c("1 most deprived", "2") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "women" &
          qimd %in% c("4d", "2") &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)
      
      # when not enough never smokers convert those ex smokers with the longer quit years
      tt <-
        sp$pop[
          smok_status %in% 2:3,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = tail(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 1L,
          smok_quit_yrs = 0L,
          smok_dur = 0L,
          smok_cig = 0L
        )
      ]
      
      # when too many never smokers convert to smok status 2 (occasional)
      tt <-
        sp$pop[
          smok_status %in% 1,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
           .(lpid = length(pid), mdif = max(dif)),
           by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 2L,
          smok_quit_yrs = sp$pop[smok_status == 2L, median(smok_quit_yrs)],
          smok_dur = sp$pop[smok_status == 2L, median(smok_dur)],
          smok_cig = 1L
        )
      ]
      sp$pop[, dif := NULL]
      
      # Same logic for active smokers
      # I will further calibrate to better match HSE
      # calculate dif between ref (multinom) and simsmok
      obs <-
        sp$pop[smok_status == 4L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 4L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.3,
        dif := dif - 1L
      ]
      ref[
        sex == "women" &
          qimd != "1 most deprived" &
          qimd != "5 least deprived" &
          rn_clb < 0.8,
        dif := dif - 1L
      ]
      ref[
        qimd == "1 most deprived" &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        qimd == "5 least deprived" &
          rn_clb < 0.6,
        dif := dif - 1L
      ] # - reduces
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)
      
      # when not enough active smokers convert those ex smokers with the shortest quit years
      tt <-
        sp$pop[
          smok_status == 3L,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 4L,
          smok_quit_yrs = 0L,
          smok_dur = smok_dur + 1L
        )
      ] # TODO fix smoking duration
      
      # when too many never smokers convert to smok status 3
      tt <-
        sp$pop[
          smok_status == 4L,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
           .(lpid = length(pid), mdif = max(dif)),
           by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(smok_status = 3L, smok_quit_yrs = 1L)
      ]
      sp$pop[, dif := NULL]
      sp$pop[, rank_smok_clb := NULL]
      rm(tt, ttt, obs, ref, pid_to_conv, cell_rn)
    }
    
    # Assign smok_cig
    set(sp$pop, NULL, "smok_cig", 0L)
    
    # smok_cig_curr for current smokers (smok_status == 4)
    idx <- sp$pop[, which(smok_status == 4L)]
    
    self$design$exposures$smok_cig_curr$generate(sp$pop, self$design, idx)
    
    # smok_cig_ex for ex-smokers at initialization (pid_mrk & smok_status == 3)
    
    idx <- sp$pop[, which((pid_mrk) & smok_status == 3L)]
    
    self$design$exposures$smok_cig_ex$generate(sp$pop, self$design, idx)
    
    simsmok_cig(sp$pop) # carry forward smok_cig if smok_status == 3
    
    sp$pop[smok_cig == 0L & smok_status != 1L, smok_cig := 1L]
    
    if (self$design$sim_prm$simsmok_calibration) {
      simsmok_postcalibration(sp$pop)
    } # need to be post cig simulation
    
    sp$pop[, smok_status := factor(smok_status)]
    
    colnam <- c("prb_smok_incid", "prb_smok_cess", "smok_status_ref")
    if (!self$design$sim_prm$keep_simulants_rn) {
      colnam <- c(
        colnam,
        "rankstat_simsmok"
      )
    }
    sp$pop[, (colnam) := NULL]
    
    
    # Generate ETS (BI) 
    
    # Note at the moment this is independent of smoking prevalence TODO
    # calculate how many each smoker pollutes by year, SHA (not qimd) to
    # be used in scenarios. Ideally correct for mortality
    self$design$exposures$ets$generate(sp$pop, self$design)
    # NOTE for line above invert = true in sim_design yaml so 1 - mu to be
    # equivalent to qbinom(rank_ets, 1, mu). Otherwise rank_ets < mu is
    # equivalent to qbinom(rank_ets, 1, mu, lower.tail = FALSE)). The two
    # have the same prevalence, but correlations are captured correctly only
    # with the 1-mu variant.
    
    # View(sp$pop[, prop_if(ets == 1)/prop_if(smok_status == "4"), keyby = .(year, sha)])
    
    # Generate alcohol (ZINBI) 
    self$design$exposures$alcohol$generate(sp$pop, self$design)
    
    # Generate BMI (BCPEo) 
    self$design$exposures$bmi$generate(sp$pop, self$design)
    
    # Generate SBP (BCPEo) 
    self$design$exposures$sbp$generate(sp$pop, self$design)
    
    # Generate BP medication (BI) 
    # Temporarily round sbp for join, then restore
    sp$pop[, `:=`(
      sbp_acc = sbp,
      sbp = as.integer(round(clamp(sbp, 110, 200), -1))
    )]
    self$design$exposures$bp_med$generate(sp$pop, self$design)
    sp$pop[, `:=`(sbp = sbp_acc, sbp_acc = NULL)]
    
    # TODO calculate probability of dgn HTN
    
    # Generate tchol (BCT) 
    self$design$exposures$tchol$generate(sp$pop, self$design)
    
    # Generate HDL (to tchol ratio) (GB1) 
    self$design$exposures$hdl_to_tchol$generate(sp$pop, self$design)
    
    
    # NOTE this very highly correlated with hdl level (~0.76) and
    #  highly to tchol (~-0.47). The latter is captured by the correlated RNs
    
    # Generate statins medication (BI) 
    # Temporarily round tchol for join, then restore
    sp$pop[, `:=`(tchol_acc = tchol, tchol = round(clamp(tchol, 2, 12), 0))]
    self$design$exposures$statin_px$generate(sp$pop, self$design)
    sp$pop[, `:=`(tchol = tchol_acc, tchol_acc = NULL)]
    
    sp$pop[,
           statin_adherence := qBE(
             rankstat_statin_adherence,
             self$design$sim_prm$statin_adherence,
             0.2
           )
    ]
    sp$pop[,
           bpmed_adherence := qBE(
             rankstat_bpmed_adherence,
             self$design$sim_prm$bpmed_adherence,
             0.2
           )
    ]
    if (!self$design$sim_prm$keep_simulants_rn) {
      sp$pop[,
             c("rankstat_bpmed_adherence", "rankstat_statin_adherence") := NULL
      ]
    }
    
    if ("age100" %in% names(sp$pop)) {
      sp$pop[, age := NULL]
      setnames(sp$pop, "age100", "age")
    }
    
    setnames(sp$pop, xps_nam, c(paste0(xps_nam, "_curr_xps")))
  }
)

IMPACTncd$run(1:n_runs, multicore = TRUE, "PW_Modelled_scn")

## Non-Modelled ----
IMPACTncd$update_primary_prevention_scn(
  function(sp) {
    sc_year <- 0L
    sp$pop[
      year >= sc_year,
      `:=`(dimd = "10 least deprived", qimd = "5 least deprived")
    ]
    
    # first delete existing columns to avoid confusion
    xps_nam <- c(
      "active_days",
      "met",
      "fruit",
      "veg",
      "smok_status",
      "smok_quit_yrs",
      "smok_dur",
      "smok_cig",
      "ets",
      "alcohol",
      "bmi",
      "sbp",
      "bpmed",
      "tchol",
      "statin_px"
    )
    sp$pop[, (c(paste0(xps_nam, "_curr_xps"), "income", "education")) := NULL] # to be regenerated
    
    if (max(sp$pop$age) > 90L) {
      sp$pop[, age100 := age]
      sp$pop[age > 90L, age := 90L]
    }
    
    # Generate education
    tbl <- self$design$exposures$education$get_table()
    nam <- intersect(names(sp$pop), names(tbl))
    tt <- tbl[age == min(age)]
    tt <- clone_dt(tt, self$design$sim_prm$sim_horizon_max) # TODO adding design_$sim_prm$sim_horizon_max + design_$sim_prm$maxlag for longer projections
    tt[, ':='(age = age - .id, year = year - .id)] # as the sim progress these will become 30 yo
    tt[, .id := NULL]
    tbl <- rbind(tt, tbl)
    
    idx <- sp$pop[, .I[1], by = pid]$V1 # index of first row for each individual (where education is generated)
    tt <- sp$pop[
      idx,
      .(pid, year, age, ethnicity, qimd, sex, sha, rankstat_education)
    ]
    tt[
      tbl,
      education := (rankstat_education > ed1) +
        (rankstat_education > ed2) +
        (rankstat_education > ed3) +
        (rankstat_education > ed4) +
        (rankstat_education > ed5) +
        (rankstat_education > ed6) +
        1L,
      on = nam
    ]
    tt[,
       education := factor(
         education,
         levels = 1:7,
         labels = c(
           "NVQ4/NVQ5/Degree or equiv",
           "Higher ed below degree",
           "NVQ3/GCE A Level equiv",
           "NVQ2/GCE O Level equiv",
           "NVQ1/CSE other grade equiv",
           "Foreign/other",
           "No qualification"
         )
       )
    ]
    sp$pop[tt, on = "pid", education := i.education]
    
    sp$pop[, rankstat_education := NULL]
    rm(tt, idx, tbl, nam)
    
    # Generate income 
    self$design$exposures$income$generate(sp$pop, self$design)
    
    # Generate active days 
    self$design$exposures$active_days$generate(sp$pop, self$design)
    
    sp$pop[,
           met := as.integer(floor(
             active_days *
               (3L + qbinom(rankstat_pa_met, 8, 3 / 11)) *
               (30 + qexp(rankstat_pa_dur, 1 / 7)) /
               100
           ))
    ]
    
    sp$pop[, c("rankstat_pa_met", "rankstat_pa_dur") := NULL]
    
    # Generate fruit consumption (ZISICHEL) 
    self$design$exposures$fruit$generate(sp$pop, self$design)
    
    # Generate veg consumption (DEL) 
    self$design$exposures$veg$generate(sp$pop, self$design)
    
    # Smoking simulation 
    
    # Assign smok_status when pid_mrk == true (the first year an individual enters the simulation (with lags))
    self$design$exposures$smok_status$generate(sp$pop, self$design)
    sp$pop[, smok_status_ref := smok_status]
    
    # Initialize smoking duration variables
    set(sp$pop, NULL, "smok_quit_yrs", 0L)
    set(sp$pop, NULL, "smok_dur", 0L)
    
    # Assign smok_quit_yrs and smok_dur for ex-smokers (pid_mrk & smok_status %in% 2:3)
    # Only generate values for rows that need them for efficiency
    idx <- sp$pop[, which((pid_mrk) & smok_status %in% 2:3)]
    self$design$exposures$smok_quit_yrs$generate(sp$pop, self$design, idx)
    self$design$exposures$smok_dur_ex$generate(sp$pop, self$design, idx)
    
    # Assign smok_dur for current smokers (pid_mrk & smok_status == 4)
    idx <- sp$pop[, which((pid_mrk) & smok_status == 4L)]
    self$design$exposures$smok_dur_curr$generate(sp$pop, self$design, idx)
    
    # Clean up rank variables if not keeping
    if (!self$design$sim_prm$keep_simulants_rn) {
      for (rn in c(
        "rankstat_smok_quit_yrs",
        "rankstat_smok_dur_ex",
        "rankstat_smok_dur_curr"
      )) {
        if (rn %in% names(sp$pop)) sp$pop[, (rn) := NULL]
      }
    }
    
    # Ensure smoking histories start from age 12
    sp$pop[age - smok_quit_yrs < 12L, smok_quit_yrs := age - 12L]
    sp$pop[age - smok_dur < 12L, smok_dur := age - 12L]
    sp$pop[
      age - smok_dur - smok_quit_yrs < 12L,
      `:=`(
        smok_dur = as.integer(
          smok_dur / ((smok_dur + smok_quit_yrs) / (age - 12L))
        ),
        smok_quit_yrs = as.integer(
          smok_quit_yrs / ((smok_dur + smok_quit_yrs) / (age - 12L))
        )
      )
    ]
    
    # Assign smok_incid probabilities
    self$design$exposures$smok_incid$generate(sp$pop, self$design)
    
    # Assign smok_cessation probabilities
    self$design$exposures$smok_cess$generate(sp$pop, self$design)
    
    # Handle smok_relapse probabilities
    tbl <-
      read_parquet_dt("./inputs/exposure_distributions/smok_relapse")
    tbl <-
      dcast(tbl, sex + qimd ~ smok_quit_yrs, value.var = "pr")
    nam <- tbl[, paste0(sex, " ", qimd)]
    tbl <-
      as.matrix(tbl[, mget(paste0(1:15))], rownames = nam)
    
    simsmok(sp$pop, tbl, self$design$sim_prm$smoking_relapse_limit)
    # sp$pop[!(pid_mrk), table(smok_status)]
    # sp$pop[pid == 1, plot(year, smok_status, ylim = c(0, 4))]
    # sp$pop[pid == 10, .(age, smok_status, smok_quit_yrs, smok_dur)]
    # sp$pop[, sum(smok_status == 4)/.N, keyby = year]
    
    if (self$design$sim_prm$simsmok_calibration) {
      # calculate dif between ref (multinom) and simsmok
      # I will further calibrate to better match HSE
      # Deterministic cell-level random value for calibration adjustments
      cell_rn <- sp$pop[,
                        .(rn_clb = rank_smok_clb[1L]),
                        keyby = .(year, age, sex, qimd)
      ]
      obs <-
        sp$pop[smok_status == 1L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 1L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0L, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.9,
        dif := dif - 2L
      ]
      ref[
        sex == "men" &
          rn_clb < (1 * clamp((year - min(year)) / 10, 0, 1)),
        dif := dif + 2L
      ]
      ref[
        sex == "women" &
          rn_clb < 0.2,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        age < 49 &
          sex == "men" &
          qimd == "3" &
          rn_clb < 0.5,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          sex == "women" &
          qimd %in% c("4", "5 least deprived") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 50, 69) &
          rn_clb < 0.2,
        dif := dif + 1L
      ]
      ref[
        between(age, 50, 69) &
          sex == "women" &
          qimd == "5 least deprived" &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "men" &
          qimd %in% c("1 most deprived", "2") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "women" &
          qimd %in% c("4d", "2") &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)
      
      # when not enough never smokers convert those ex smokers with the longer quit years
      tt <-
        sp$pop[
          smok_status %in% 2:3,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = tail(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 1L,
          smok_quit_yrs = 0L,
          smok_dur = 0L,
          smok_cig = 0L
        )
      ]
      
      # when too many never smokers convert to smok status 2 (occasional)
      tt <-
        sp$pop[
          smok_status %in% 1,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
           .(lpid = length(pid), mdif = max(dif)),
           by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 2L,
          smok_quit_yrs = sp$pop[smok_status == 2L, median(smok_quit_yrs)],
          smok_dur = sp$pop[smok_status == 2L, median(smok_dur)],
          smok_cig = 1L
        )
      ]
      sp$pop[, dif := NULL]
      
      # Same logic for active smokers
      # I will further calibrate to better match HSE
      # calculate dif between ref (multinom) and simsmok
      obs <-
        sp$pop[smok_status == 4L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 4L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.3,
        dif := dif - 1L
      ]
      ref[
        sex == "women" &
          qimd != "1 most deprived" &
          qimd != "5 least deprived" &
          rn_clb < 0.8,
        dif := dif - 1L
      ]
      ref[
        qimd == "1 most deprived" &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        qimd == "5 least deprived" &
          rn_clb < 0.6,
        dif := dif - 1L
      ] # - reduces
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)
      
      # when not enough active smokers convert those ex smokers with the shortest quit years
      tt <-
        sp$pop[
          smok_status == 3L,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 4L,
          smok_quit_yrs = 0L,
          smok_dur = smok_dur + 1L
        )
      ] # TODO fix smoking duration
      
      # when too many never smokers convert to smok status 3
      tt <-
        sp$pop[
          smok_status == 4L,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
           .(lpid = length(pid), mdif = max(dif)),
           by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(smok_status = 3L, smok_quit_yrs = 1L)
      ]
      sp$pop[, dif := NULL]
      sp$pop[, rank_smok_clb := NULL]
      rm(tt, ttt, obs, ref, pid_to_conv, cell_rn)
    }
    
    # Assign smok_cig
    set(sp$pop, NULL, "smok_cig", 0L)
    
    # smok_cig_curr for current smokers (smok_status == 4)
    idx <- sp$pop[, which(smok_status == 4L)]
    
    self$design$exposures$smok_cig_curr$generate(sp$pop, self$design, idx)
    
    # smok_cig_ex for ex-smokers at initialization (pid_mrk & smok_status == 3)
    
    idx <- sp$pop[, which((pid_mrk) & smok_status == 3L)]
    
    self$design$exposures$smok_cig_ex$generate(sp$pop, self$design, idx)
    
    simsmok_cig(sp$pop) # carry forward smok_cig if smok_status == 3
    
    sp$pop[smok_cig == 0L & smok_status != 1L, smok_cig := 1L]
    
    if (self$design$sim_prm$simsmok_calibration) {
      simsmok_postcalibration(sp$pop)
    } # need to be post cig simulation
    
    sp$pop[, smok_status := factor(smok_status)]
    
    colnam <- c("prb_smok_incid", "prb_smok_cess", "smok_status_ref")
    if (!self$design$sim_prm$keep_simulants_rn) {
      colnam <- c(
        colnam,
        "rankstat_simsmok"
      )
    }
    sp$pop[, (colnam) := NULL]
    
    
    # Generate ETS (BI) 
    
    # Note at the moment this is independent of smoking prevalence TODO
    # calculate how many each smoker pollutes by year, SHA (not qimd) to
    # be used in scenarios. Ideally correct for mortality
    self$design$exposures$ets$generate(sp$pop, self$design)
    # NOTE for line above invert = true in sim_design yaml so 1 - mu to be
    # equivalent to qbinom(rank_ets, 1, mu). Otherwise rank_ets < mu is
    # equivalent to qbinom(rank_ets, 1, mu, lower.tail = FALSE)). The two
    # have the same prevalence, but correlations are captured correctly only
    # with the 1-mu variant.
    
    # View(sp$pop[, prop_if(ets == 1)/prop_if(smok_status == "4"), keyby = .(year, sha)])
    
    # Generate alcohol (ZINBI) 
    self$design$exposures$alcohol$generate(sp$pop, self$design)
    
    # Generate BMI (BCPEo) 
    self$design$exposures$bmi$generate(sp$pop, self$design)
    
    # Generate SBP (BCPEo) 
    self$design$exposures$sbp$generate(sp$pop, self$design)
    
    # Generate BP medication (BI) 
    # Temporarily round sbp for join, then restore
    sp$pop[, `:=`(
      sbp_acc = sbp,
      sbp = as.integer(round(clamp(sbp, 110, 200), -1))
    )]
    self$design$exposures$bp_med$generate(sp$pop, self$design)
    sp$pop[, `:=`(sbp = sbp_acc, sbp_acc = NULL)]
    
    # TODO calculate probability of dgn HTN
    
    # Generate tchol (BCT) 
    self$design$exposures$tchol$generate(sp$pop, self$design)
    
    # Generate HDL (to tchol ratio) (GB1) 
    self$design$exposures$hdl_to_tchol$generate(sp$pop, self$design)
    
    
    # NOTE this very highly correlated with hdl level (~0.76) and
    #  highly to tchol (~-0.47). The latter is captured by the correlated RNs
    
    # Generate statins medication (BI) 
    # Temporarily round tchol for join, then restore
    sp$pop[, `:=`(tchol_acc = tchol, tchol = round(clamp(tchol, 2, 12), 0))]
    self$design$exposures$statin_px$generate(sp$pop, self$design)
    sp$pop[, `:=`(tchol = tchol_acc, tchol_acc = NULL)]
    
    sp$pop[,
           statin_adherence := qBE(
             rankstat_statin_adherence,
             self$design$sim_prm$statin_adherence,
             0.2
           )
    ]
    sp$pop[,
           bpmed_adherence := qBE(
             rankstat_bpmed_adherence,
             self$design$sim_prm$bpmed_adherence,
             0.2
           )
    ]
    if (!self$design$sim_prm$keep_simulants_rn) {
      sp$pop[,
             c("rankstat_bpmed_adherence", "rankstat_statin_adherence") := NULL
      ]
    }
    
    if ("age100" %in% names(sp$pop)) {
      sp$pop[, age := NULL]
      setnames(sp$pop, "age100", "age")
    }
    
    setnames(sp$pop, xps_nam, c(paste0(xps_nam, "_curr_xps")))
  },
  # Transfer the NON-MODELLED part of the deprivation gradient as well as
  # the modelled exposures: the cached PARF table (p0 = background
  # incidence, m0 = background disease mortality, both keyed on dimd) is
  # joined at the decile this scenario forced, not at the simulant's
  # original one. This is what makes it the "Non-Modelled" arm. The Modelled
  # arm above leaves it at the default, "original".
  parf_deprivation = "scenario"
)

IMPACTncd$run(1:n_runs, multicore = TRUE, "PW_Non_Modelled_scn")


# Everyone moves to the average deprivation quintile ----
## Modelled ----
IMPACTncd$update_primary_prevention_scn(
  function(sp) {
    sc_year <- 0L
    sp$pop[
      year >= sc_year,
      `:=`(dimd = "6", qimd = "3")
    ]
    sp$pop[
      year >= sc_year & rbinom(.N, 1, 0.5) == 1L,
      `:=`(dimd = "5")
    ]
    
    # first delete existing columns to avoid confusion
    xps_nam <- c(
      "active_days",
      "met",
      "fruit",
      "veg",
      "smok_status",
      "smok_quit_yrs",
      "smok_dur",
      "smok_cig",
      "ets",
      "alcohol",
      "bmi",
      "sbp",
      "bpmed",
      "tchol",
      "statin_px"
    )
    sp$pop[, (c(paste0(xps_nam, "_curr_xps"), "income", "education")) := NULL] # to be regenerated
    
    if (max(sp$pop$age) > 90L) {
      sp$pop[, age100 := age]
      sp$pop[age > 90L, age := 90L]
    }
    
    # Generate education
    tbl <- self$design$exposures$education$get_table()
    nam <- intersect(names(sp$pop), names(tbl))
    tt <- tbl[age == min(age)]
    tt <- clone_dt(tt, self$design$sim_prm$sim_horizon_max) # TODO adding design_$sim_prm$sim_horizon_max + design_$sim_prm$maxlag for longer projections
    tt[, ':='(age = age - .id, year = year - .id)] # as the sim progress these will become 30 yo
    tt[, .id := NULL]
    tbl <- rbind(tt, tbl)
    
    idx <- sp$pop[, .I[1], by = pid]$V1 # index of first row for each individual (where education is generated)
    tt <- sp$pop[
      idx,
      .(pid, year, age, ethnicity, qimd, sex, sha, rankstat_education)
    ]
    tt[
      tbl,
      education := (rankstat_education > ed1) +
        (rankstat_education > ed2) +
        (rankstat_education > ed3) +
        (rankstat_education > ed4) +
        (rankstat_education > ed5) +
        (rankstat_education > ed6) +
        1L,
      on = nam
    ]
    tt[,
       education := factor(
         education,
         levels = 1:7,
         labels = c(
           "NVQ4/NVQ5/Degree or equiv",
           "Higher ed below degree",
           "NVQ3/GCE A Level equiv",
           "NVQ2/GCE O Level equiv",
           "NVQ1/CSE other grade equiv",
           "Foreign/other",
           "No qualification"
         )
       )
    ]
    sp$pop[tt, on = "pid", education := i.education]
    
    sp$pop[, rankstat_education := NULL]
    rm(tt, idx, tbl, nam)
    
    # Generate income
    self$design$exposures$income$generate(sp$pop, self$design)
    
    # Generate active days
    self$design$exposures$active_days$generate(sp$pop, self$design)
    
    sp$pop[,
           met := as.integer(floor(
             active_days *
               (3L + qbinom(rankstat_pa_met, 8, 3 / 11)) *
               (30 + qexp(rankstat_pa_dur, 1 / 7)) /
               100
           ))
    ]
    
    sp$pop[, c("rankstat_pa_met", "rankstat_pa_dur") := NULL]
    
    # Generate fruit consumption (ZISICHEL)
    self$design$exposures$fruit$generate(sp$pop, self$design)
    
    # Generate veg consumption (DEL)
    self$design$exposures$veg$generate(sp$pop, self$design)
    
    # Smoking simulation
    
    # Assign smok_status when pid_mrk == true (the first year an individual enters the simulation (with lags))
    self$design$exposures$smok_status$generate(sp$pop, self$design)
    sp$pop[, smok_status_ref := smok_status]
    
    # Initialize smoking duration variables
    set(sp$pop, NULL, "smok_quit_yrs", 0L)
    set(sp$pop, NULL, "smok_dur", 0L)
    
    # Assign smok_quit_yrs and smok_dur for ex-smokers (pid_mrk & smok_status %in% 2:3)
    # Only generate values for rows that need them for efficiency
    idx <- sp$pop[, which((pid_mrk) & smok_status %in% 2:3)]
    self$design$exposures$smok_quit_yrs$generate(sp$pop, self$design, idx)
    self$design$exposures$smok_dur_ex$generate(sp$pop, self$design, idx)
    
    # Assign smok_dur for current smokers (pid_mrk & smok_status == 4)
    idx <- sp$pop[, which((pid_mrk) & smok_status == 4L)]
    self$design$exposures$smok_dur_curr$generate(sp$pop, self$design, idx)
    
    # Clean up rank variables if not keeping
    if (!self$design$sim_prm$keep_simulants_rn) {
      for (rn in c(
        "rankstat_smok_quit_yrs",
        "rankstat_smok_dur_ex",
        "rankstat_smok_dur_curr"
      )) {
        if (rn %in% names(sp$pop)) sp$pop[, (rn) := NULL]
      }
    }
    
    # Ensure smoking histories start from age 12
    sp$pop[age - smok_quit_yrs < 12L, smok_quit_yrs := age - 12L]
    sp$pop[age - smok_dur < 12L, smok_dur := age - 12L]
    sp$pop[
      age - smok_dur - smok_quit_yrs < 12L,
      `:=`(
        smok_dur = as.integer(
          smok_dur / ((smok_dur + smok_quit_yrs) / (age - 12L))
        ),
        smok_quit_yrs = as.integer(
          smok_quit_yrs / ((smok_dur + smok_quit_yrs) / (age - 12L))
        )
      )
    ]
    
    # Assign smok_incid probabilities
    self$design$exposures$smok_incid$generate(sp$pop, self$design)
    
    # Assign smok_cessation probabilities
    self$design$exposures$smok_cess$generate(sp$pop, self$design)
    
    # Handle smok_relapse probabilities
    tbl <-
      read_parquet_dt("./inputs/exposure_distributions/smok_relapse")
    tbl <-
      dcast(tbl, sex + qimd ~ smok_quit_yrs, value.var = "pr")
    nam <- tbl[, paste0(sex, " ", qimd)]
    tbl <-
      as.matrix(tbl[, mget(paste0(1:15))], rownames = nam)
    
    simsmok(sp$pop, tbl, self$design$sim_prm$smoking_relapse_limit)
    # sp$pop[!(pid_mrk), table(smok_status)]
    # sp$pop[pid == 1, plot(year, smok_status, ylim = c(0, 4))]
    # sp$pop[pid == 10, .(age, smok_status, smok_quit_yrs, smok_dur)]
    # sp$pop[, sum(smok_status == 4)/.N, keyby = year]
    
    if (self$design$sim_prm$simsmok_calibration) {
      # calculate dif between ref (multinom) and simsmok
      # I will further calibrate to better match HSE
      # Deterministic cell-level random value for calibration adjustments
      cell_rn <- sp$pop[,
                        .(rn_clb = rank_smok_clb[1L]),
                        keyby = .(year, age, sex, qimd)
      ]
      obs <-
        sp$pop[smok_status == 1L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 1L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0L, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.9,
        dif := dif - 2L
      ]
      ref[
        sex == "men" &
          rn_clb < (1 * clamp((year - min(year)) / 10, 0, 1)),
        dif := dif + 2L
      ]
      ref[
        sex == "women" &
          rn_clb < 0.2,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        age < 49 &
          sex == "men" &
          qimd == "3" &
          rn_clb < 0.5,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          sex == "women" &
          qimd %in% c("4", "5 least deprived") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 50, 69) &
          rn_clb < 0.2,
        dif := dif + 1L
      ]
      ref[
        between(age, 50, 69) &
          sex == "women" &
          qimd == "5 least deprived" &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "men" &
          qimd %in% c("1 most deprived", "2") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "women" &
          qimd %in% c("4d", "2") &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)
      
      # when not enough never smokers convert those ex smokers with the longer quit years
      tt <-
        sp$pop[
          smok_status %in% 2:3,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = tail(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 1L,
          smok_quit_yrs = 0L,
          smok_dur = 0L,
          smok_cig = 0L
        )
      ]
      
      # when too many never smokers convert to smok status 2 (occasional)
      tt <-
        sp$pop[
          smok_status %in% 1,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
           .(lpid = length(pid), mdif = max(dif)),
           by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 2L,
          smok_quit_yrs = sp$pop[smok_status == 2L, median(smok_quit_yrs)],
          smok_dur = sp$pop[smok_status == 2L, median(smok_dur)],
          smok_cig = 1L
        )
      ]
      sp$pop[, dif := NULL]
      
      # Same logic for active smokers
      # I will further calibrate to better match HSE
      # calculate dif between ref (multinom) and simsmok
      obs <-
        sp$pop[smok_status == 4L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 4L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.3,
        dif := dif - 1L
      ]
      ref[
        sex == "women" &
          qimd != "1 most deprived" &
          qimd != "5 least deprived" &
          rn_clb < 0.8,
        dif := dif - 1L
      ]
      ref[
        qimd == "1 most deprived" &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        qimd == "5 least deprived" &
          rn_clb < 0.6,
        dif := dif - 1L
      ] # - reduces
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)
      
      # when not enough active smokers convert those ex smokers with the shortest quit years
      tt <-
        sp$pop[
          smok_status == 3L,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 4L,
          smok_quit_yrs = 0L,
          smok_dur = smok_dur + 1L
        )
      ] # TODO fix smoking duration
      
      # when too many never smokers convert to smok status 3
      tt <-
        sp$pop[
          smok_status == 4L,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
           .(lpid = length(pid), mdif = max(dif)),
           by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(smok_status = 3L, smok_quit_yrs = 1L)
      ]
      sp$pop[, dif := NULL]
      sp$pop[, rank_smok_clb := NULL]
      rm(tt, ttt, obs, ref, pid_to_conv, cell_rn)
    }
    
    # Assign smok_cig
    set(sp$pop, NULL, "smok_cig", 0L)
    
    # smok_cig_curr for current smokers (smok_status == 4)
    idx <- sp$pop[, which(smok_status == 4L)]
    
    self$design$exposures$smok_cig_curr$generate(sp$pop, self$design, idx)
    
    # smok_cig_ex for ex-smokers at initialization (pid_mrk & smok_status == 3)
    
    idx <- sp$pop[, which((pid_mrk) & smok_status == 3L)]
    
    self$design$exposures$smok_cig_ex$generate(sp$pop, self$design, idx)
    
    simsmok_cig(sp$pop) # carry forward smok_cig if smok_status == 3
    
    sp$pop[smok_cig == 0L & smok_status != 1L, smok_cig := 1L]
    
    if (self$design$sim_prm$simsmok_calibration) {
      simsmok_postcalibration(sp$pop)
    } # need to be post cig simulation
    
    sp$pop[, smok_status := factor(smok_status)]
    
    colnam <- c("prb_smok_incid", "prb_smok_cess", "smok_status_ref")
    if (!self$design$sim_prm$keep_simulants_rn) {
      colnam <- c(
        colnam,
        "rankstat_simsmok"
      )
    }
    sp$pop[, (colnam) := NULL]
    
    
    # Generate ETS (BI)
    
    # Note at the moment this is independent of smoking prevalence TODO
    # calculate how many each smoker pollutes by year, SHA (not qimd) to
    # be used in scenarios. Ideally correct for mortality
    self$design$exposures$ets$generate(sp$pop, self$design)
    # NOTE for line above invert = true in sim_design yaml so 1 - mu to be
    # equivalent to qbinom(rank_ets, 1, mu). Otherwise rank_ets < mu is
    # equivalent to qbinom(rank_ets, 1, mu, lower.tail = FALSE)). The two
    # have the same prevalence, but correlations are captured correctly only
    # with the 1-mu variant.
    
    # View(sp$pop[, prop_if(ets == 1)/prop_if(smok_status == "4"), keyby = .(year, sha)])
    
    # Generate alcohol (ZINBI)
    self$design$exposures$alcohol$generate(sp$pop, self$design)
    
    # Generate BMI (BCPEo)
    self$design$exposures$bmi$generate(sp$pop, self$design)
    
    # Generate SBP (BCPEo)
    self$design$exposures$sbp$generate(sp$pop, self$design)
    
    # Generate BP medication (BI)
    # Temporarily round sbp for join, then restore
    sp$pop[, `:=`(
      sbp_acc = sbp,
      sbp = as.integer(round(clamp(sbp, 110, 200), -1))
    )]
    self$design$exposures$bp_med$generate(sp$pop, self$design)
    sp$pop[, `:=`(sbp = sbp_acc, sbp_acc = NULL)]
    
    # TODO calculate probability of dgn HTN
    
    # Generate tchol (BCT)
    self$design$exposures$tchol$generate(sp$pop, self$design)
    
    # Generate HDL (to tchol ratio) (GB1)
    self$design$exposures$hdl_to_tchol$generate(sp$pop, self$design)
    
    
    # NOTE this very highly correlated with hdl level (~0.76) and
    #  highly to tchol (~-0.47). The latter is captured by the correlated RNs
    
    # Generate statins medication (BI)
    # Temporarily round tchol for join, then restore
    sp$pop[, `:=`(tchol_acc = tchol, tchol = round(clamp(tchol, 2, 12), 0))]
    self$design$exposures$statin_px$generate(sp$pop, self$design)
    sp$pop[, `:=`(tchol = tchol_acc, tchol_acc = NULL)]
    
    sp$pop[,
           statin_adherence := qBE(
             rankstat_statin_adherence,
             self$design$sim_prm$statin_adherence,
             0.2
           )
    ]
    sp$pop[,
           bpmed_adherence := qBE(
             rankstat_bpmed_adherence,
             self$design$sim_prm$bpmed_adherence,
             0.2
           )
    ]
    if (!self$design$sim_prm$keep_simulants_rn) {
      sp$pop[,
             c("rankstat_bpmed_adherence", "rankstat_statin_adherence") := NULL
      ]
    }
    
    if ("age100" %in% names(sp$pop)) {
      sp$pop[, age := NULL]
      setnames(sp$pop, "age100", "age")
    }
    
    setnames(sp$pop, xps_nam, c(paste0(xps_nam, "_curr_xps")))
  }
)

IMPACTncd$run(1:n_runs, multicore = TRUE, "MG_Modelled_scn")

## Non-Modelled ----
IMPACTncd$update_primary_prevention_scn(
  function(sp) {
    sc_year <- 0L
    sp$pop[
      year >= sc_year,
      `:=`(dimd = "6", qimd = "3")
    ]
    sp$pop[
      year >= sc_year & rbinom(.N, 1, 0.5) == 1L,
      `:=`(dimd = "5")
    ]
    
    # first delete existing columns to avoid confusion
    xps_nam <- c(
      "active_days",
      "met",
      "fruit",
      "veg",
      "smok_status",
      "smok_quit_yrs",
      "smok_dur",
      "smok_cig",
      "ets",
      "alcohol",
      "bmi",
      "sbp",
      "bpmed",
      "tchol",
      "statin_px"
    )
    sp$pop[, (c(paste0(xps_nam, "_curr_xps"), "income", "education")) := NULL] # to be regenerated
    
    if (max(sp$pop$age) > 90L) {
      sp$pop[, age100 := age]
      sp$pop[age > 90L, age := 90L]
    }
    
    # Generate education
    tbl <- self$design$exposures$education$get_table()
    nam <- intersect(names(sp$pop), names(tbl))
    tt <- tbl[age == min(age)]
    tt <- clone_dt(tt, self$design$sim_prm$sim_horizon_max) # TODO adding design_$sim_prm$sim_horizon_max + design_$sim_prm$maxlag for longer projections
    tt[, ':='(age = age - .id, year = year - .id)] # as the sim progress these will become 30 yo
    tt[, .id := NULL]
    tbl <- rbind(tt, tbl)
    
    idx <- sp$pop[, .I[1], by = pid]$V1 # index of first row for each individual (where education is generated)
    tt <- sp$pop[
      idx,
      .(pid, year, age, ethnicity, qimd, sex, sha, rankstat_education)
    ]
    tt[
      tbl,
      education := (rankstat_education > ed1) +
        (rankstat_education > ed2) +
        (rankstat_education > ed3) +
        (rankstat_education > ed4) +
        (rankstat_education > ed5) +
        (rankstat_education > ed6) +
        1L,
      on = nam
    ]
    tt[,
       education := factor(
         education,
         levels = 1:7,
         labels = c(
           "NVQ4/NVQ5/Degree or equiv",
           "Higher ed below degree",
           "NVQ3/GCE A Level equiv",
           "NVQ2/GCE O Level equiv",
           "NVQ1/CSE other grade equiv",
           "Foreign/other",
           "No qualification"
         )
       )
    ]
    sp$pop[tt, on = "pid", education := i.education]
    
    sp$pop[, rankstat_education := NULL]
    rm(tt, idx, tbl, nam)
    
    # Generate income
    self$design$exposures$income$generate(sp$pop, self$design)
    
    # Generate active days
    self$design$exposures$active_days$generate(sp$pop, self$design)
    
    sp$pop[,
           met := as.integer(floor(
             active_days *
               (3L + qbinom(rankstat_pa_met, 8, 3 / 11)) *
               (30 + qexp(rankstat_pa_dur, 1 / 7)) /
               100
           ))
    ]
    
    sp$pop[, c("rankstat_pa_met", "rankstat_pa_dur") := NULL]
    
    # Generate fruit consumption (ZISICHEL)
    self$design$exposures$fruit$generate(sp$pop, self$design)
    
    # Generate veg consumption (DEL)
    self$design$exposures$veg$generate(sp$pop, self$design)
    
    # Smoking simulation
    
    # Assign smok_status when pid_mrk == true (the first year an individual enters the simulation (with lags))
    self$design$exposures$smok_status$generate(sp$pop, self$design)
    sp$pop[, smok_status_ref := smok_status]
    
    # Initialize smoking duration variables
    set(sp$pop, NULL, "smok_quit_yrs", 0L)
    set(sp$pop, NULL, "smok_dur", 0L)
    
    # Assign smok_quit_yrs and smok_dur for ex-smokers (pid_mrk & smok_status %in% 2:3)
    # Only generate values for rows that need them for efficiency
    idx <- sp$pop[, which((pid_mrk) & smok_status %in% 2:3)]
    self$design$exposures$smok_quit_yrs$generate(sp$pop, self$design, idx)
    self$design$exposures$smok_dur_ex$generate(sp$pop, self$design, idx)
    
    # Assign smok_dur for current smokers (pid_mrk & smok_status == 4)
    idx <- sp$pop[, which((pid_mrk) & smok_status == 4L)]
    self$design$exposures$smok_dur_curr$generate(sp$pop, self$design, idx)
    
    # Clean up rank variables if not keeping
    if (!self$design$sim_prm$keep_simulants_rn) {
      for (rn in c(
        "rankstat_smok_quit_yrs",
        "rankstat_smok_dur_ex",
        "rankstat_smok_dur_curr"
      )) {
        if (rn %in% names(sp$pop)) sp$pop[, (rn) := NULL]
      }
    }
    
    # Ensure smoking histories start from age 12
    sp$pop[age - smok_quit_yrs < 12L, smok_quit_yrs := age - 12L]
    sp$pop[age - smok_dur < 12L, smok_dur := age - 12L]
    sp$pop[
      age - smok_dur - smok_quit_yrs < 12L,
      `:=`(
        smok_dur = as.integer(
          smok_dur / ((smok_dur + smok_quit_yrs) / (age - 12L))
        ),
        smok_quit_yrs = as.integer(
          smok_quit_yrs / ((smok_dur + smok_quit_yrs) / (age - 12L))
        )
      )
    ]
    
    # Assign smok_incid probabilities
    self$design$exposures$smok_incid$generate(sp$pop, self$design)
    
    # Assign smok_cessation probabilities
    self$design$exposures$smok_cess$generate(sp$pop, self$design)
    
    # Handle smok_relapse probabilities
    tbl <-
      read_parquet_dt("./inputs/exposure_distributions/smok_relapse")
    tbl <-
      dcast(tbl, sex + qimd ~ smok_quit_yrs, value.var = "pr")
    nam <- tbl[, paste0(sex, " ", qimd)]
    tbl <-
      as.matrix(tbl[, mget(paste0(1:15))], rownames = nam)
    
    simsmok(sp$pop, tbl, self$design$sim_prm$smoking_relapse_limit)
    # sp$pop[!(pid_mrk), table(smok_status)]
    # sp$pop[pid == 1, plot(year, smok_status, ylim = c(0, 4))]
    # sp$pop[pid == 10, .(age, smok_status, smok_quit_yrs, smok_dur)]
    # sp$pop[, sum(smok_status == 4)/.N, keyby = year]
    
    if (self$design$sim_prm$simsmok_calibration) {
      # calculate dif between ref (multinom) and simsmok
      # I will further calibrate to better match HSE
      # Deterministic cell-level random value for calibration adjustments
      cell_rn <- sp$pop[,
                        .(rn_clb = rank_smok_clb[1L]),
                        keyby = .(year, age, sex, qimd)
      ]
      obs <-
        sp$pop[smok_status == 1L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 1L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0L, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.9,
        dif := dif - 2L
      ]
      ref[
        sex == "men" &
          rn_clb < (1 * clamp((year - min(year)) / 10, 0, 1)),
        dif := dif + 2L
      ]
      ref[
        sex == "women" &
          rn_clb < 0.2,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        age < 49 &
          sex == "men" &
          qimd == "3" &
          rn_clb < 0.5,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          sex == "women" &
          qimd %in% c("4", "5 least deprived") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 50, 69) &
          rn_clb < 0.2,
        dif := dif + 1L
      ]
      ref[
        between(age, 50, 69) &
          sex == "women" &
          qimd == "5 least deprived" &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "men" &
          qimd %in% c("1 most deprived", "2") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "women" &
          qimd %in% c("4d", "2") &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)
      
      # when not enough never smokers convert those ex smokers with the longer quit years
      tt <-
        sp$pop[
          smok_status %in% 2:3,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = tail(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 1L,
          smok_quit_yrs = 0L,
          smok_dur = 0L,
          smok_cig = 0L
        )
      ]
      
      # when too many never smokers convert to smok status 2 (occasional)
      tt <-
        sp$pop[
          smok_status %in% 1,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
           .(lpid = length(pid), mdif = max(dif)),
           by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 2L,
          smok_quit_yrs = sp$pop[smok_status == 2L, median(smok_quit_yrs)],
          smok_dur = sp$pop[smok_status == 2L, median(smok_dur)],
          smok_cig = 1L
        )
      ]
      sp$pop[, dif := NULL]
      
      # Same logic for active smokers
      # I will further calibrate to better match HSE
      # calculate dif between ref (multinom) and simsmok
      obs <-
        sp$pop[smok_status == 4L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 4L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.3,
        dif := dif - 1L
      ]
      ref[
        sex == "women" &
          qimd != "1 most deprived" &
          qimd != "5 least deprived" &
          rn_clb < 0.8,
        dif := dif - 1L
      ]
      ref[
        qimd == "1 most deprived" &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        qimd == "5 least deprived" &
          rn_clb < 0.6,
        dif := dif - 1L
      ] # - reduces
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)
      
      # when not enough active smokers convert those ex smokers with the shortest quit years
      tt <-
        sp$pop[
          smok_status == 3L,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 4L,
          smok_quit_yrs = 0L,
          smok_dur = smok_dur + 1L
        )
      ] # TODO fix smoking duration
      
      # when too many never smokers convert to smok status 3
      tt <-
        sp$pop[
          smok_status == 4L,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
           .(lpid = length(pid), mdif = max(dif)),
           by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(smok_status = 3L, smok_quit_yrs = 1L)
      ]
      sp$pop[, dif := NULL]
      sp$pop[, rank_smok_clb := NULL]
      rm(tt, ttt, obs, ref, pid_to_conv, cell_rn)
    }
    
    # Assign smok_cig
    set(sp$pop, NULL, "smok_cig", 0L)
    
    # smok_cig_curr for current smokers (smok_status == 4)
    idx <- sp$pop[, which(smok_status == 4L)]
    
    self$design$exposures$smok_cig_curr$generate(sp$pop, self$design, idx)
    
    # smok_cig_ex for ex-smokers at initialization (pid_mrk & smok_status == 3)
    
    idx <- sp$pop[, which((pid_mrk) & smok_status == 3L)]
    
    self$design$exposures$smok_cig_ex$generate(sp$pop, self$design, idx)
    
    simsmok_cig(sp$pop) # carry forward smok_cig if smok_status == 3
    
    sp$pop[smok_cig == 0L & smok_status != 1L, smok_cig := 1L]
    
    if (self$design$sim_prm$simsmok_calibration) {
      simsmok_postcalibration(sp$pop)
    } # need to be post cig simulation
    
    sp$pop[, smok_status := factor(smok_status)]
    
    colnam <- c("prb_smok_incid", "prb_smok_cess", "smok_status_ref")
    if (!self$design$sim_prm$keep_simulants_rn) {
      colnam <- c(
        colnam,
        "rankstat_simsmok"
      )
    }
    sp$pop[, (colnam) := NULL]
    
    
    # Generate ETS (BI)
    
    # Note at the moment this is independent of smoking prevalence TODO
    # calculate how many each smoker pollutes by year, SHA (not qimd) to
    # be used in scenarios. Ideally correct for mortality
    self$design$exposures$ets$generate(sp$pop, self$design)
    # NOTE for line above invert = true in sim_design yaml so 1 - mu to be
    # equivalent to qbinom(rank_ets, 1, mu). Otherwise rank_ets < mu is
    # equivalent to qbinom(rank_ets, 1, mu, lower.tail = FALSE)). The two
    # have the same prevalence, but correlations are captured correctly only
    # with the 1-mu variant.
    
    # View(sp$pop[, prop_if(ets == 1)/prop_if(smok_status == "4"), keyby = .(year, sha)])
    
    # Generate alcohol (ZINBI)
    self$design$exposures$alcohol$generate(sp$pop, self$design)
    
    # Generate BMI (BCPEo)
    self$design$exposures$bmi$generate(sp$pop, self$design)
    
    # Generate SBP (BCPEo)
    self$design$exposures$sbp$generate(sp$pop, self$design)
    
    # Generate BP medication (BI)
    # Temporarily round sbp for join, then restore
    sp$pop[, `:=`(
      sbp_acc = sbp,
      sbp = as.integer(round(clamp(sbp, 110, 200), -1))
    )]
    self$design$exposures$bp_med$generate(sp$pop, self$design)
    sp$pop[, `:=`(sbp = sbp_acc, sbp_acc = NULL)]
    
    # TODO calculate probability of dgn HTN
    
    # Generate tchol (BCT)
    self$design$exposures$tchol$generate(sp$pop, self$design)
    
    # Generate HDL (to tchol ratio) (GB1)
    self$design$exposures$hdl_to_tchol$generate(sp$pop, self$design)
    
    
    # NOTE this very highly correlated with hdl level (~0.76) and
    #  highly to tchol (~-0.47). The latter is captured by the correlated RNs
    
    # Generate statins medication (BI)
    # Temporarily round tchol for join, then restore
    sp$pop[, `:=`(tchol_acc = tchol, tchol = round(clamp(tchol, 2, 12), 0))]
    self$design$exposures$statin_px$generate(sp$pop, self$design)
    sp$pop[, `:=`(tchol = tchol_acc, tchol_acc = NULL)]
    
    sp$pop[,
           statin_adherence := qBE(
             rankstat_statin_adherence,
             self$design$sim_prm$statin_adherence,
             0.2
           )
    ]
    sp$pop[,
           bpmed_adherence := qBE(
             rankstat_bpmed_adherence,
             self$design$sim_prm$bpmed_adherence,
             0.2
           )
    ]
    if (!self$design$sim_prm$keep_simulants_rn) {
      sp$pop[,
             c("rankstat_bpmed_adherence", "rankstat_statin_adherence") := NULL
      ]
    }
    
    if ("age100" %in% names(sp$pop)) {
      sp$pop[, age := NULL]
      setnames(sp$pop, "age100", "age")
    }
    
    setnames(sp$pop, xps_nam, c(paste0(xps_nam, "_curr_xps")))
  },
  # Transfer the NON-MODELLED part of the deprivation gradient as well as
  # the modelled exposures: the cached PARF table (p0 = background
  # incidence, m0 = background disease mortality, both keyed on dimd) is
  # joined at the decile this scenario forced, not at the simulant's
  # original one. This is what makes it the "Non-modelled" arm. The modelled
  # arm above leaves it at the default, "original".
  parf_deprivation = "scenario"
)

IMPACTncd$run(1:n_runs, multicore = TRUE, "MG_Non_Modelled_scn")



# Everyone moved toward the middle quintiles SENSI  ----
## Modelled ----
IMPACTncd$update_primary_prevention_scn(
  function(sp) {
    sc_year <- 0L
    sp$pop[
      year >= sc_year,
      qimd := fcase(
        qimd == "1 most deprived", "2",
        qimd == "5 least deprived", "4",
        default = "3"
      )
    ]
    sp$pop[
      year >= sc_year,
      dimd := fcase(
        dimd == "1 most deprived", "3",
        dimd == "2", "4",
        dimd == "3", "5",
        dimd == "4", "6",
        dimd == "5", "5",
        dimd == "10 least deprived", "8",
        dimd == "9", "7",
        dimd == "8", "6",
        dimd == "7", "5",
        dimd == "6", "6"
      )
    ]
    
    # first delete existing columns to avoid confusion
    xps_nam <- c(
      "active_days",
      "met",
      "fruit",
      "veg",
      "smok_status",
      "smok_quit_yrs",
      "smok_dur",
      "smok_cig",
      "ets",
      "alcohol",
      "bmi",
      "sbp",
      "bpmed",
      "tchol",
      "statin_px"
    )
    sp$pop[, (c(paste0(xps_nam, "_curr_xps"), "income", "education")) := NULL] # to be regenerated
    
    if (max(sp$pop$age) > 90L) {
      sp$pop[, age100 := age]
      sp$pop[age > 90L, age := 90L]
    }
    
    # Generate education
    tbl <- self$design$exposures$education$get_table()
    nam <- intersect(names(sp$pop), names(tbl))
    tt <- tbl[age == min(age)]
    tt <- clone_dt(tt, self$design$sim_prm$sim_horizon_max) # TODO adding design_$sim_prm$sim_horizon_max + design_$sim_prm$maxlag for longer projections
    tt[, ':='(age = age - .id, year = year - .id)] # as the sim progress these will become 30 yo
    tt[, .id := NULL]
    tbl <- rbind(tt, tbl)
    
    idx <- sp$pop[, .I[1], by = pid]$V1 # index of first row for each individual (where education is generated)
    tt <- sp$pop[
      idx,
      .(pid, year, age, ethnicity, qimd, sex, sha, rankstat_education)
    ]
    tt[
      tbl,
      education := (rankstat_education > ed1) +
        (rankstat_education > ed2) +
        (rankstat_education > ed3) +
        (rankstat_education > ed4) +
        (rankstat_education > ed5) +
        (rankstat_education > ed6) +
        1L,
      on = nam
    ]
    tt[,
       education := factor(
         education,
         levels = 1:7,
         labels = c(
           "NVQ4/NVQ5/Degree or equiv",
           "Higher ed below degree",
           "NVQ3/GCE A Level equiv",
           "NVQ2/GCE O Level equiv",
           "NVQ1/CSE other grade equiv",
           "Foreign/other",
           "No qualification"
         )
       )
    ]
    sp$pop[tt, on = "pid", education := i.education]
    
    sp$pop[, rankstat_education := NULL]
    rm(tt, idx, tbl, nam)
    
    # Generate income
    self$design$exposures$income$generate(sp$pop, self$design)
    
    # Generate active days
    self$design$exposures$active_days$generate(sp$pop, self$design)
    
    sp$pop[,
           met := as.integer(floor(
             active_days *
               (3L + qbinom(rankstat_pa_met, 8, 3 / 11)) *
               (30 + qexp(rankstat_pa_dur, 1 / 7)) /
               100
           ))
    ]
    
    sp$pop[, c("rankstat_pa_met", "rankstat_pa_dur") := NULL]
    
    # Generate fruit consumption (ZISICHEL)
    self$design$exposures$fruit$generate(sp$pop, self$design)
    
    # Generate veg consumption (DEL)
    self$design$exposures$veg$generate(sp$pop, self$design)
    
    # Smoking simulation
    
    # Assign smok_status when pid_mrk == true (the first year an individual enters the simulation (with lags))
    self$design$exposures$smok_status$generate(sp$pop, self$design)
    sp$pop[, smok_status_ref := smok_status]
    
    # Initialize smoking duration variables
    set(sp$pop, NULL, "smok_quit_yrs", 0L)
    set(sp$pop, NULL, "smok_dur", 0L)
    
    # Assign smok_quit_yrs and smok_dur for ex-smokers (pid_mrk & smok_status %in% 2:3)
    # Only generate values for rows that need them for efficiency
    idx <- sp$pop[, which((pid_mrk) & smok_status %in% 2:3)]
    self$design$exposures$smok_quit_yrs$generate(sp$pop, self$design, idx)
    self$design$exposures$smok_dur_ex$generate(sp$pop, self$design, idx)
    
    # Assign smok_dur for current smokers (pid_mrk & smok_status == 4)
    idx <- sp$pop[, which((pid_mrk) & smok_status == 4L)]
    self$design$exposures$smok_dur_curr$generate(sp$pop, self$design, idx)
    
    # Clean up rank variables if not keeping
    if (!self$design$sim_prm$keep_simulants_rn) {
      for (rn in c(
        "rankstat_smok_quit_yrs",
        "rankstat_smok_dur_ex",
        "rankstat_smok_dur_curr"
      )) {
        if (rn %in% names(sp$pop)) sp$pop[, (rn) := NULL]
      }
    }
    
    # Ensure smoking histories start from age 12
    sp$pop[age - smok_quit_yrs < 12L, smok_quit_yrs := age - 12L]
    sp$pop[age - smok_dur < 12L, smok_dur := age - 12L]
    sp$pop[
      age - smok_dur - smok_quit_yrs < 12L,
      `:=`(
        smok_dur = as.integer(
          smok_dur / ((smok_dur + smok_quit_yrs) / (age - 12L))
        ),
        smok_quit_yrs = as.integer(
          smok_quit_yrs / ((smok_dur + smok_quit_yrs) / (age - 12L))
        )
      )
    ]
    
    # Assign smok_incid probabilities
    self$design$exposures$smok_incid$generate(sp$pop, self$design)
    
    # Assign smok_cessation probabilities
    self$design$exposures$smok_cess$generate(sp$pop, self$design)
    
    # Handle smok_relapse probabilities
    tbl <-
      read_parquet_dt("./inputs/exposure_distributions/smok_relapse")
    tbl <-
      dcast(tbl, sex + qimd ~ smok_quit_yrs, value.var = "pr")
    nam <- tbl[, paste0(sex, " ", qimd)]
    tbl <-
      as.matrix(tbl[, mget(paste0(1:15))], rownames = nam)
    
    simsmok(sp$pop, tbl, self$design$sim_prm$smoking_relapse_limit)
    # sp$pop[!(pid_mrk), table(smok_status)]
    # sp$pop[pid == 1, plot(year, smok_status, ylim = c(0, 4))]
    # sp$pop[pid == 10, .(age, smok_status, smok_quit_yrs, smok_dur)]
    # sp$pop[, sum(smok_status == 4)/.N, keyby = year]
    
    if (self$design$sim_prm$simsmok_calibration) {
      # calculate dif between ref (multinom) and simsmok
      # I will further calibrate to better match HSE
      # Deterministic cell-level random value for calibration adjustments
      cell_rn <- sp$pop[,
                        .(rn_clb = rank_smok_clb[1L]),
                        keyby = .(year, age, sex, qimd)
      ]
      obs <-
        sp$pop[smok_status == 1L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 1L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0L, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.9,
        dif := dif - 2L
      ]
      ref[
        sex == "men" &
          rn_clb < (1 * clamp((year - min(year)) / 10, 0, 1)),
        dif := dif + 2L
      ]
      ref[
        sex == "women" &
          rn_clb < 0.2,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        age < 49 &
          sex == "men" &
          qimd == "3" &
          rn_clb < 0.5,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          sex == "women" &
          qimd %in% c("4", "5 least deprived") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 50, 69) &
          rn_clb < 0.2,
        dif := dif + 1L
      ]
      ref[
        between(age, 50, 69) &
          sex == "women" &
          qimd == "5 least deprived" &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "men" &
          qimd %in% c("1 most deprived", "2") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "women" &
          qimd %in% c("4d", "2") &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)
      
      # when not enough never smokers convert those ex smokers with the longer quit years
      tt <-
        sp$pop[
          smok_status %in% 2:3,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = tail(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 1L,
          smok_quit_yrs = 0L,
          smok_dur = 0L,
          smok_cig = 0L
        )
      ]
      
      # when too many never smokers convert to smok status 2 (occasional)
      tt <-
        sp$pop[
          smok_status %in% 1,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
           .(lpid = length(pid), mdif = max(dif)),
           by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 2L,
          smok_quit_yrs = sp$pop[smok_status == 2L, median(smok_quit_yrs)],
          smok_dur = sp$pop[smok_status == 2L, median(smok_dur)],
          smok_cig = 1L
        )
      ]
      sp$pop[, dif := NULL]
      
      # Same logic for active smokers
      # I will further calibrate to better match HSE
      # calculate dif between ref (multinom) and simsmok
      obs <-
        sp$pop[smok_status == 4L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 4L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.3,
        dif := dif - 1L
      ]
      ref[
        sex == "women" &
          qimd != "1 most deprived" &
          qimd != "5 least deprived" &
          rn_clb < 0.8,
        dif := dif - 1L
      ]
      ref[
        qimd == "1 most deprived" &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        qimd == "5 least deprived" &
          rn_clb < 0.6,
        dif := dif - 1L
      ] # - reduces
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)
      
      # when not enough active smokers convert those ex smokers with the shortest quit years
      tt <-
        sp$pop[
          smok_status == 3L,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 4L,
          smok_quit_yrs = 0L,
          smok_dur = smok_dur + 1L
        )
      ] # TODO fix smoking duration
      
      # when too many never smokers convert to smok status 3
      tt <-
        sp$pop[
          smok_status == 4L,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
           .(lpid = length(pid), mdif = max(dif)),
           by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(smok_status = 3L, smok_quit_yrs = 1L)
      ]
      sp$pop[, dif := NULL]
      sp$pop[, rank_smok_clb := NULL]
      rm(tt, ttt, obs, ref, pid_to_conv, cell_rn)
    }
    
    # Assign smok_cig
    set(sp$pop, NULL, "smok_cig", 0L)
    
    # smok_cig_curr for current smokers (smok_status == 4)
    idx <- sp$pop[, which(smok_status == 4L)]
    
    self$design$exposures$smok_cig_curr$generate(sp$pop, self$design, idx)
    
    # smok_cig_ex for ex-smokers at initialization (pid_mrk & smok_status == 3)
    
    idx <- sp$pop[, which((pid_mrk) & smok_status == 3L)]
    
    self$design$exposures$smok_cig_ex$generate(sp$pop, self$design, idx)
    
    simsmok_cig(sp$pop) # carry forward smok_cig if smok_status == 3
    
    sp$pop[smok_cig == 0L & smok_status != 1L, smok_cig := 1L]
    
    if (self$design$sim_prm$simsmok_calibration) {
      simsmok_postcalibration(sp$pop)
    } # need to be post cig simulation
    
    sp$pop[, smok_status := factor(smok_status)]
    
    colnam <- c("prb_smok_incid", "prb_smok_cess", "smok_status_ref")
    if (!self$design$sim_prm$keep_simulants_rn) {
      colnam <- c(
        colnam,
        "rankstat_simsmok"
      )
    }
    sp$pop[, (colnam) := NULL]
    
    
    # Generate ETS (BI)
    
    # Note at the moment this is independent of smoking prevalence TODO
    # calculate how many each smoker pollutes by year, SHA (not qimd) to
    # be used in scenarios. Ideally correct for mortality
    self$design$exposures$ets$generate(sp$pop, self$design)
    # NOTE for line above invert = true in sim_design yaml so 1 - mu to be
    # equivalent to qbinom(rank_ets, 1, mu). Otherwise rank_ets < mu is
    # equivalent to qbinom(rank_ets, 1, mu, lower.tail = FALSE)). The two
    # have the same prevalence, but correlations are captured correctly only
    # with the 1-mu variant.
    
    # View(sp$pop[, prop_if(ets == 1)/prop_if(smok_status == "4"), keyby = .(year, sha)])
    
    # Generate alcohol (ZINBI)
    self$design$exposures$alcohol$generate(sp$pop, self$design)
    
    # Generate BMI (BCPEo)
    self$design$exposures$bmi$generate(sp$pop, self$design)
    
    # Generate SBP (BCPEo)
    self$design$exposures$sbp$generate(sp$pop, self$design)
    
    # Generate BP medication (BI)
    # Temporarily round sbp for join, then restore
    sp$pop[, `:=`(
      sbp_acc = sbp,
      sbp = as.integer(round(clamp(sbp, 110, 200), -1))
    )]
    self$design$exposures$bp_med$generate(sp$pop, self$design)
    sp$pop[, `:=`(sbp = sbp_acc, sbp_acc = NULL)]
    
    # TODO calculate probability of dgn HTN
    
    # Generate tchol (BCT)
    self$design$exposures$tchol$generate(sp$pop, self$design)
    
    # Generate HDL (to tchol ratio) (GB1)
    self$design$exposures$hdl_to_tchol$generate(sp$pop, self$design)
    
    
    # NOTE this very highly correlated with hdl level (~0.76) and
    #  highly to tchol (~-0.47). The latter is captured by the correlated RNs
    
    # Generate statins medication (BI)
    # Temporarily round tchol for join, then restore
    sp$pop[, `:=`(tchol_acc = tchol, tchol = round(clamp(tchol, 2, 12), 0))]
    self$design$exposures$statin_px$generate(sp$pop, self$design)
    sp$pop[, `:=`(tchol = tchol_acc, tchol_acc = NULL)]
    
    sp$pop[,
           statin_adherence := qBE(
             rankstat_statin_adherence,
             self$design$sim_prm$statin_adherence,
             0.2
           )
    ]
    sp$pop[,
           bpmed_adherence := qBE(
             rankstat_bpmed_adherence,
             self$design$sim_prm$bpmed_adherence,
             0.2
           )
    ]
    if (!self$design$sim_prm$keep_simulants_rn) {
      sp$pop[,
             c("rankstat_bpmed_adherence", "rankstat_statin_adherence") := NULL
      ]
    }
    
    if ("age100" %in% names(sp$pop)) {
      sp$pop[, age := NULL]
      setnames(sp$pop, "age100", "age")
    }
    
    setnames(sp$pop, xps_nam, c(paste0(xps_nam, "_curr_xps")))
  }
)

IMPACTncd$run(1:n_runs, multicore = TRUE, "MG_sensi_Modelled_scn")

## Non-Modelled ----
IMPACTncd$update_primary_prevention_scn(
  function(sp) {
    sc_year <- 0L
    sp$pop[
      year >= sc_year,
      qimd := fcase(
        qimd == "1 most deprived", "2",
        qimd == "5 least deprived", "4",
        default = "3"
      )
    ]
    sp$pop[
      year >= sc_year,
      dimd := fcase(
        dimd == "1 most deprived", "3",
        dimd == "2", "4",
        dimd == "3", "5",
        dimd == "4", "6",
        dimd == "5", "5",
        dimd == "10 least deprived", "8",
        dimd == "9", "7",
        dimd == "8", "6",
        dimd == "7", "5",
        dimd == "6", "6"
      )
    ]
    # first delete existing columns to avoid confusion
    xps_nam <- c(
      "active_days",
      "met",
      "fruit",
      "veg",
      "smok_status",
      "smok_quit_yrs",
      "smok_dur",
      "smok_cig",
      "ets",
      "alcohol",
      "bmi",
      "sbp",
      "bpmed",
      "tchol",
      "statin_px"
    )
    sp$pop[, (c(paste0(xps_nam, "_curr_xps"), "income", "education")) := NULL] # to be regenerated
    
    if (max(sp$pop$age) > 90L) {
      sp$pop[, age100 := age]
      sp$pop[age > 90L, age := 90L]
    }
    
    # Generate education
    tbl <- self$design$exposures$education$get_table()
    nam <- intersect(names(sp$pop), names(tbl))
    tt <- tbl[age == min(age)]
    tt <- clone_dt(tt, self$design$sim_prm$sim_horizon_max) # TODO adding design_$sim_prm$sim_horizon_max + design_$sim_prm$maxlag for longer projections
    tt[, ':='(age = age - .id, year = year - .id)] # as the sim progress these will become 30 yo
    tt[, .id := NULL]
    tbl <- rbind(tt, tbl)
    
    idx <- sp$pop[, .I[1], by = pid]$V1 # index of first row for each individual (where education is generated)
    tt <- sp$pop[
      idx,
      .(pid, year, age, ethnicity, qimd, sex, sha, rankstat_education)
    ]
    tt[
      tbl,
      education := (rankstat_education > ed1) +
        (rankstat_education > ed2) +
        (rankstat_education > ed3) +
        (rankstat_education > ed4) +
        (rankstat_education > ed5) +
        (rankstat_education > ed6) +
        1L,
      on = nam
    ]
    tt[,
       education := factor(
         education,
         levels = 1:7,
         labels = c(
           "NVQ4/NVQ5/Degree or equiv",
           "Higher ed below degree",
           "NVQ3/GCE A Level equiv",
           "NVQ2/GCE O Level equiv",
           "NVQ1/CSE other grade equiv",
           "Foreign/other",
           "No qualification"
         )
       )
    ]
    sp$pop[tt, on = "pid", education := i.education]
    
    sp$pop[, rankstat_education := NULL]
    rm(tt, idx, tbl, nam)
    
    # Generate income
    self$design$exposures$income$generate(sp$pop, self$design)
    
    # Generate active days
    self$design$exposures$active_days$generate(sp$pop, self$design)
    
    sp$pop[,
           met := as.integer(floor(
             active_days *
               (3L + qbinom(rankstat_pa_met, 8, 3 / 11)) *
               (30 + qexp(rankstat_pa_dur, 1 / 7)) /
               100
           ))
    ]
    
    sp$pop[, c("rankstat_pa_met", "rankstat_pa_dur") := NULL]
    
    # Generate fruit consumption (ZISICHEL)
    self$design$exposures$fruit$generate(sp$pop, self$design)
    
    # Generate veg consumption (DEL)
    self$design$exposures$veg$generate(sp$pop, self$design)
    
    # Smoking simulation
    
    # Assign smok_status when pid_mrk == true (the first year an individual enters the simulation (with lags))
    self$design$exposures$smok_status$generate(sp$pop, self$design)
    sp$pop[, smok_status_ref := smok_status]
    
    # Initialize smoking duration variables
    set(sp$pop, NULL, "smok_quit_yrs", 0L)
    set(sp$pop, NULL, "smok_dur", 0L)
    
    # Assign smok_quit_yrs and smok_dur for ex-smokers (pid_mrk & smok_status %in% 2:3)
    # Only generate values for rows that need them for efficiency
    idx <- sp$pop[, which((pid_mrk) & smok_status %in% 2:3)]
    self$design$exposures$smok_quit_yrs$generate(sp$pop, self$design, idx)
    self$design$exposures$smok_dur_ex$generate(sp$pop, self$design, idx)
    
    # Assign smok_dur for current smokers (pid_mrk & smok_status == 4)
    idx <- sp$pop[, which((pid_mrk) & smok_status == 4L)]
    self$design$exposures$smok_dur_curr$generate(sp$pop, self$design, idx)
    
    # Clean up rank variables if not keeping
    if (!self$design$sim_prm$keep_simulants_rn) {
      for (rn in c(
        "rankstat_smok_quit_yrs",
        "rankstat_smok_dur_ex",
        "rankstat_smok_dur_curr"
      )) {
        if (rn %in% names(sp$pop)) sp$pop[, (rn) := NULL]
      }
    }
    
    # Ensure smoking histories start from age 12
    sp$pop[age - smok_quit_yrs < 12L, smok_quit_yrs := age - 12L]
    sp$pop[age - smok_dur < 12L, smok_dur := age - 12L]
    sp$pop[
      age - smok_dur - smok_quit_yrs < 12L,
      `:=`(
        smok_dur = as.integer(
          smok_dur / ((smok_dur + smok_quit_yrs) / (age - 12L))
        ),
        smok_quit_yrs = as.integer(
          smok_quit_yrs / ((smok_dur + smok_quit_yrs) / (age - 12L))
        )
      )
    ]
    
    # Assign smok_incid probabilities
    self$design$exposures$smok_incid$generate(sp$pop, self$design)
    
    # Assign smok_cessation probabilities
    self$design$exposures$smok_cess$generate(sp$pop, self$design)
    
    # Handle smok_relapse probabilities
    tbl <-
      read_parquet_dt("./inputs/exposure_distributions/smok_relapse")
    tbl <-
      dcast(tbl, sex + qimd ~ smok_quit_yrs, value.var = "pr")
    nam <- tbl[, paste0(sex, " ", qimd)]
    tbl <-
      as.matrix(tbl[, mget(paste0(1:15))], rownames = nam)
    
    simsmok(sp$pop, tbl, self$design$sim_prm$smoking_relapse_limit)
    # sp$pop[!(pid_mrk), table(smok_status)]
    # sp$pop[pid == 1, plot(year, smok_status, ylim = c(0, 4))]
    # sp$pop[pid == 10, .(age, smok_status, smok_quit_yrs, smok_dur)]
    # sp$pop[, sum(smok_status == 4)/.N, keyby = year]
    
    if (self$design$sim_prm$simsmok_calibration) {
      # calculate dif between ref (multinom) and simsmok
      # I will further calibrate to better match HSE
      # Deterministic cell-level random value for calibration adjustments
      cell_rn <- sp$pop[,
                        .(rn_clb = rank_smok_clb[1L]),
                        keyby = .(year, age, sex, qimd)
      ]
      obs <-
        sp$pop[smok_status == 1L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 1L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0L, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.9,
        dif := dif - 2L
      ]
      ref[
        sex == "men" &
          rn_clb < (1 * clamp((year - min(year)) / 10, 0, 1)),
        dif := dif + 2L
      ]
      ref[
        sex == "women" &
          rn_clb < 0.2,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        age < 49 &
          sex == "men" &
          qimd == "3" &
          rn_clb < 0.5,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          sex == "women" &
          qimd %in% c("4", "5 least deprived") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 50, 69) &
          rn_clb < 0.2,
        dif := dif + 1L
      ]
      ref[
        between(age, 50, 69) &
          sex == "women" &
          qimd == "5 least deprived" &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "men" &
          qimd %in% c("1 most deprived", "2") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "women" &
          qimd %in% c("4d", "2") &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)
      
      # when not enough never smokers convert those ex smokers with the longer quit years
      tt <-
        sp$pop[
          smok_status %in% 2:3,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = tail(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 1L,
          smok_quit_yrs = 0L,
          smok_dur = 0L,
          smok_cig = 0L
        )
      ]
      
      # when too many never smokers convert to smok status 2 (occasional)
      tt <-
        sp$pop[
          smok_status %in% 1,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
           .(lpid = length(pid), mdif = max(dif)),
           by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 2L,
          smok_quit_yrs = sp$pop[smok_status == 2L, median(smok_quit_yrs)],
          smok_dur = sp$pop[smok_status == 2L, median(smok_dur)],
          smok_cig = 1L
        )
      ]
      sp$pop[, dif := NULL]
      
      # Same logic for active smokers
      # I will further calibrate to better match HSE
      # calculate dif between ref (multinom) and simsmok
      obs <-
        sp$pop[smok_status == 4L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 4L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.3,
        dif := dif - 1L
      ]
      ref[
        sex == "women" &
          qimd != "1 most deprived" &
          qimd != "5 least deprived" &
          rn_clb < 0.8,
        dif := dif - 1L
      ]
      ref[
        qimd == "1 most deprived" &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        qimd == "5 least deprived" &
          rn_clb < 0.6,
        dif := dif - 1L
      ] # - reduces
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)
      
      # when not enough active smokers convert those ex smokers with the shortest quit years
      tt <-
        sp$pop[
          smok_status == 3L,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 4L,
          smok_quit_yrs = 0L,
          smok_dur = smok_dur + 1L
        )
      ] # TODO fix smoking duration
      
      # when too many never smokers convert to smok status 3
      tt <-
        sp$pop[
          smok_status == 4L,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
           .(lpid = length(pid), mdif = max(dif)),
           by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(smok_status = 3L, smok_quit_yrs = 1L)
      ]
      sp$pop[, dif := NULL]
      sp$pop[, rank_smok_clb := NULL]
      rm(tt, ttt, obs, ref, pid_to_conv, cell_rn)
    }
    
    # Assign smok_cig
    set(sp$pop, NULL, "smok_cig", 0L)
    
    # smok_cig_curr for current smokers (smok_status == 4)
    idx <- sp$pop[, which(smok_status == 4L)]
    
    self$design$exposures$smok_cig_curr$generate(sp$pop, self$design, idx)
    
    # smok_cig_ex for ex-smokers at initialization (pid_mrk & smok_status == 3)
    
    idx <- sp$pop[, which((pid_mrk) & smok_status == 3L)]
    
    self$design$exposures$smok_cig_ex$generate(sp$pop, self$design, idx)
    
    simsmok_cig(sp$pop) # carry forward smok_cig if smok_status == 3
    
    sp$pop[smok_cig == 0L & smok_status != 1L, smok_cig := 1L]
    
    if (self$design$sim_prm$simsmok_calibration) {
      simsmok_postcalibration(sp$pop)
    } # need to be post cig simulation
    
    sp$pop[, smok_status := factor(smok_status)]
    
    colnam <- c("prb_smok_incid", "prb_smok_cess", "smok_status_ref")
    if (!self$design$sim_prm$keep_simulants_rn) {
      colnam <- c(
        colnam,
        "rankstat_simsmok"
      )
    }
    sp$pop[, (colnam) := NULL]
    
    
    # Generate ETS (BI)
    
    # Note at the moment this is independent of smoking prevalence TODO
    # calculate how many each smoker pollutes by year, SHA (not qimd) to
    # be used in scenarios. Ideally correct for mortality
    self$design$exposures$ets$generate(sp$pop, self$design)
    # NOTE for line above invert = true in sim_design yaml so 1 - mu to be
    # equivalent to qbinom(rank_ets, 1, mu). Otherwise rank_ets < mu is
    # equivalent to qbinom(rank_ets, 1, mu, lower.tail = FALSE)). The two
    # have the same prevalence, but correlations are captured correctly only
    # with the 1-mu variant.
    
    # View(sp$pop[, prop_if(ets == 1)/prop_if(smok_status == "4"), keyby = .(year, sha)])
    
    # Generate alcohol (ZINBI)
    self$design$exposures$alcohol$generate(sp$pop, self$design)
    
    # Generate BMI (BCPEo)
    self$design$exposures$bmi$generate(sp$pop, self$design)
    
    # Generate SBP (BCPEo)
    self$design$exposures$sbp$generate(sp$pop, self$design)
    
    # Generate BP medication (BI)
    # Temporarily round sbp for join, then restore
    sp$pop[, `:=`(
      sbp_acc = sbp,
      sbp = as.integer(round(clamp(sbp, 110, 200), -1))
    )]
    self$design$exposures$bp_med$generate(sp$pop, self$design)
    sp$pop[, `:=`(sbp = sbp_acc, sbp_acc = NULL)]
    
    # TODO calculate probability of dgn HTN
    
    # Generate tchol (BCT)
    self$design$exposures$tchol$generate(sp$pop, self$design)
    
    # Generate HDL (to tchol ratio) (GB1)
    self$design$exposures$hdl_to_tchol$generate(sp$pop, self$design)
    
    
    # NOTE this very highly correlated with hdl level (~0.76) and
    #  highly to tchol (~-0.47). The latter is captured by the correlated RNs
    
    # Generate statins medication (BI)
    # Temporarily round tchol for join, then restore
    sp$pop[, `:=`(tchol_acc = tchol, tchol = round(clamp(tchol, 2, 12), 0))]
    self$design$exposures$statin_px$generate(sp$pop, self$design)
    sp$pop[, `:=`(tchol = tchol_acc, tchol_acc = NULL)]
    
    sp$pop[,
           statin_adherence := qBE(
             rankstat_statin_adherence,
             self$design$sim_prm$statin_adherence,
             0.2
           )
    ]
    sp$pop[,
           bpmed_adherence := qBE(
             rankstat_bpmed_adherence,
             self$design$sim_prm$bpmed_adherence,
             0.2
           )
    ]
    if (!self$design$sim_prm$keep_simulants_rn) {
      sp$pop[,
             c("rankstat_bpmed_adherence", "rankstat_statin_adherence") := NULL
      ]
    }
    
    if ("age100" %in% names(sp$pop)) {
      sp$pop[, age := NULL]
      setnames(sp$pop, "age100", "age")
    }
    
    setnames(sp$pop, xps_nam, c(paste0(xps_nam, "_curr_xps")))
  },
  # Transfer the NON-MODELLED part of the deprivation gradient as well as
  # the modelled exposures: the cached PARF table (p0 = background
  # incidence, m0 = background disease mortality, both keyed on dimd) is
  # joined at the decile this scenario forced, not at the simulant's
  # original one. This is what makes it the "Non-Modelled" arm. The Modelled
  # arm above leaves it at the default, "original".
  parf_deprivation = "scenario"
)

IMPACTncd$run(1:n_runs, multicore = TRUE, "MG_sensi_Non_Modelled_scn")


# The most deprived (Q4 & Q5) improve to Q3 ----
## Modelled ----
IMPACTncd$update_primary_prevention_scn(
  function(sp) {
    sc_year <- 0L
    sp$pop[
      year >= sc_year & qimd %in% c("1 most deprived","2"), 
      `:=`(dimd = "6") #need to do it in 2 times if we want the 50% proba code below to work
    ]
    sp$pop[
      year >= sc_year & rbinom(.N, 1, 0.5) == 1L & qimd %in% c("1 most deprived","2"), #TODO CHECK CHRIS IF THAT CONDITION IS ENOUGH OR NEED DIMD ALSO
      `:=`(dimd = "5")
    ]
    sp$pop[
      year >= sc_year & qimd %in% c("1 most deprived","2"), 
      `:=`(qimd = "3")
    ]
    
    # first delete existing columns to avoid confusion
    xps_nam <- c(
      "active_days",
      "met",
      "fruit",
      "veg",
      "smok_status",
      "smok_quit_yrs",
      "smok_dur",
      "smok_cig",
      "ets",
      "alcohol",
      "bmi",
      "sbp",
      "bpmed",
      "tchol",
      "statin_px"
    )
    sp$pop[, (c(paste0(xps_nam, "_curr_xps"), "income", "education")) := NULL] # to be regenerated
    
    if (max(sp$pop$age) > 90L) {
      sp$pop[, age100 := age]
      sp$pop[age > 90L, age := 90L]
    }
    
    # Generate education
    tbl <- self$design$exposures$education$get_table()
    nam <- intersect(names(sp$pop), names(tbl))
    tt <- tbl[age == min(age)]
    tt <- clone_dt(tt, self$design$sim_prm$sim_horizon_max) # TODO adding design_$sim_prm$sim_horizon_max + design_$sim_prm$maxlag for longer projections
    tt[, ':='(age = age - .id, year = year - .id)] # as the sim progress these will become 30 yo
    tt[, .id := NULL]
    tbl <- rbind(tt, tbl)
    
    idx <- sp$pop[, .I[1], by = pid]$V1 # index of first row for each individual (where education is generated)
    tt <- sp$pop[
      idx,
      .(pid, year, age, ethnicity, qimd, sex, sha, rankstat_education)
    ]
    tt[
      tbl,
      education := (rankstat_education > ed1) +
        (rankstat_education > ed2) +
        (rankstat_education > ed3) +
        (rankstat_education > ed4) +
        (rankstat_education > ed5) +
        (rankstat_education > ed6) +
        1L,
      on = nam
    ]
    tt[,
       education := factor(
         education,
         levels = 1:7,
         labels = c(
           "NVQ4/NVQ5/Degree or equiv",
           "Higher ed below degree",
           "NVQ3/GCE A Level equiv",
           "NVQ2/GCE O Level equiv",
           "NVQ1/CSE other grade equiv",
           "Foreign/other",
           "No qualification"
         )
       )
    ]
    sp$pop[tt, on = "pid", education := i.education]
    
    sp$pop[, rankstat_education := NULL]
    rm(tt, idx, tbl, nam)
    
    # Generate income
    self$design$exposures$income$generate(sp$pop, self$design)
    
    # Generate active days
    self$design$exposures$active_days$generate(sp$pop, self$design)
    
    sp$pop[,
           met := as.integer(floor(
             active_days *
               (3L + qbinom(rankstat_pa_met, 8, 3 / 11)) *
               (30 + qexp(rankstat_pa_dur, 1 / 7)) /
               100
           ))
    ]
    
    sp$pop[, c("rankstat_pa_met", "rankstat_pa_dur") := NULL]
    
    # Generate fruit consumption (ZISICHEL)
    self$design$exposures$fruit$generate(sp$pop, self$design)
    
    # Generate veg consumption (DEL)
    self$design$exposures$veg$generate(sp$pop, self$design)
    
    # Smoking simulation
    
    # Assign smok_status when pid_mrk == true (the first year an individual enters the simulation (with lags))
    self$design$exposures$smok_status$generate(sp$pop, self$design)
    sp$pop[, smok_status_ref := smok_status]
    
    # Initialize smoking duration variables
    set(sp$pop, NULL, "smok_quit_yrs", 0L)
    set(sp$pop, NULL, "smok_dur", 0L)
    
    # Assign smok_quit_yrs and smok_dur for ex-smokers (pid_mrk & smok_status %in% 2:3)
    # Only generate values for rows that need them for efficiency
    idx <- sp$pop[, which((pid_mrk) & smok_status %in% 2:3)]
    self$design$exposures$smok_quit_yrs$generate(sp$pop, self$design, idx)
    self$design$exposures$smok_dur_ex$generate(sp$pop, self$design, idx)
    
    # Assign smok_dur for current smokers (pid_mrk & smok_status == 4)
    idx <- sp$pop[, which((pid_mrk) & smok_status == 4L)]
    self$design$exposures$smok_dur_curr$generate(sp$pop, self$design, idx)
    
    # Clean up rank variables if not keeping
    if (!self$design$sim_prm$keep_simulants_rn) {
      for (rn in c(
        "rankstat_smok_quit_yrs",
        "rankstat_smok_dur_ex",
        "rankstat_smok_dur_curr"
      )) {
        if (rn %in% names(sp$pop)) sp$pop[, (rn) := NULL]
      }
    }
    
    # Ensure smoking histories start from age 12
    sp$pop[age - smok_quit_yrs < 12L, smok_quit_yrs := age - 12L]
    sp$pop[age - smok_dur < 12L, smok_dur := age - 12L]
    sp$pop[
      age - smok_dur - smok_quit_yrs < 12L,
      `:=`(
        smok_dur = as.integer(
          smok_dur / ((smok_dur + smok_quit_yrs) / (age - 12L))
        ),
        smok_quit_yrs = as.integer(
          smok_quit_yrs / ((smok_dur + smok_quit_yrs) / (age - 12L))
        )
      )
    ]
    
    # Assign smok_incid probabilities
    self$design$exposures$smok_incid$generate(sp$pop, self$design)
    
    # Assign smok_cessation probabilities
    self$design$exposures$smok_cess$generate(sp$pop, self$design)
    
    # Handle smok_relapse probabilities
    tbl <-
      read_parquet_dt("./inputs/exposure_distributions/smok_relapse")
    tbl <-
      dcast(tbl, sex + qimd ~ smok_quit_yrs, value.var = "pr")
    nam <- tbl[, paste0(sex, " ", qimd)]
    tbl <-
      as.matrix(tbl[, mget(paste0(1:15))], rownames = nam)
    
    simsmok(sp$pop, tbl, self$design$sim_prm$smoking_relapse_limit)
    # sp$pop[!(pid_mrk), table(smok_status)]
    # sp$pop[pid == 1, plot(year, smok_status, ylim = c(0, 4))]
    # sp$pop[pid == 10, .(age, smok_status, smok_quit_yrs, smok_dur)]
    # sp$pop[, sum(smok_status == 4)/.N, keyby = year]
    
    if (self$design$sim_prm$simsmok_calibration) {
      # calculate dif between ref (multinom) and simsmok
      # I will further calibrate to better match HSE
      # Deterministic cell-level random value for calibration adjustments
      cell_rn <- sp$pop[,
                        .(rn_clb = rank_smok_clb[1L]),
                        keyby = .(year, age, sex, qimd)
      ]
      obs <-
        sp$pop[smok_status == 1L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 1L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0L, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.9,
        dif := dif - 2L
      ]
      ref[
        sex == "men" &
          rn_clb < (1 * clamp((year - min(year)) / 10, 0, 1)),
        dif := dif + 2L
      ]
      ref[
        sex == "women" &
          rn_clb < 0.2,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        age < 49 &
          sex == "men" &
          qimd == "3" &
          rn_clb < 0.5,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          sex == "women" &
          qimd %in% c("4", "5 least deprived") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 50, 69) &
          rn_clb < 0.2,
        dif := dif + 1L
      ]
      ref[
        between(age, 50, 69) &
          sex == "women" &
          qimd == "5 least deprived" &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "men" &
          qimd %in% c("1 most deprived", "2") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "women" &
          qimd %in% c("4d", "2") &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)
      
      # when not enough never smokers convert those ex smokers with the longer quit years
      tt <-
        sp$pop[
          smok_status %in% 2:3,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = tail(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 1L,
          smok_quit_yrs = 0L,
          smok_dur = 0L,
          smok_cig = 0L
        )
      ]
      
      # when too many never smokers convert to smok status 2 (occasional)
      tt <-
        sp$pop[
          smok_status %in% 1,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
           .(lpid = length(pid), mdif = max(dif)),
           by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 2L,
          smok_quit_yrs = sp$pop[smok_status == 2L, median(smok_quit_yrs)],
          smok_dur = sp$pop[smok_status == 2L, median(smok_dur)],
          smok_cig = 1L
        )
      ]
      sp$pop[, dif := NULL]
      
      # Same logic for active smokers
      # I will further calibrate to better match HSE
      # calculate dif between ref (multinom) and simsmok
      obs <-
        sp$pop[smok_status == 4L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 4L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.3,
        dif := dif - 1L
      ]
      ref[
        sex == "women" &
          qimd != "1 most deprived" &
          qimd != "5 least deprived" &
          rn_clb < 0.8,
        dif := dif - 1L
      ]
      ref[
        qimd == "1 most deprived" &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        qimd == "5 least deprived" &
          rn_clb < 0.6,
        dif := dif - 1L
      ] # - reduces
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)
      
      # when not enough active smokers convert those ex smokers with the shortest quit years
      tt <-
        sp$pop[
          smok_status == 3L,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 4L,
          smok_quit_yrs = 0L,
          smok_dur = smok_dur + 1L
        )
      ] # TODO fix smoking duration
      
      # when too many never smokers convert to smok status 3
      tt <-
        sp$pop[
          smok_status == 4L,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
           .(lpid = length(pid), mdif = max(dif)),
           by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(smok_status = 3L, smok_quit_yrs = 1L)
      ]
      sp$pop[, dif := NULL]
      sp$pop[, rank_smok_clb := NULL]
      rm(tt, ttt, obs, ref, pid_to_conv, cell_rn)
    }
    
    # Assign smok_cig
    set(sp$pop, NULL, "smok_cig", 0L)
    
    # smok_cig_curr for current smokers (smok_status == 4)
    idx <- sp$pop[, which(smok_status == 4L)]
    
    self$design$exposures$smok_cig_curr$generate(sp$pop, self$design, idx)
    
    # smok_cig_ex for ex-smokers at initialization (pid_mrk & smok_status == 3)
    
    idx <- sp$pop[, which((pid_mrk) & smok_status == 3L)]
    
    self$design$exposures$smok_cig_ex$generate(sp$pop, self$design, idx)
    
    simsmok_cig(sp$pop) # carry forward smok_cig if smok_status == 3
    
    sp$pop[smok_cig == 0L & smok_status != 1L, smok_cig := 1L]
    
    if (self$design$sim_prm$simsmok_calibration) {
      simsmok_postcalibration(sp$pop)
    } # need to be post cig simulation
    
    sp$pop[, smok_status := factor(smok_status)]
    
    colnam <- c("prb_smok_incid", "prb_smok_cess", "smok_status_ref")
    if (!self$design$sim_prm$keep_simulants_rn) {
      colnam <- c(
        colnam,
        "rankstat_simsmok"
      )
    }
    sp$pop[, (colnam) := NULL]
    
    
    # Generate ETS (BI)
    
    # Note at the moment this is independent of smoking prevalence TODO
    # calculate how many each smoker pollutes by year, SHA (not qimd) to
    # be used in scenarios. Ideally correct for mortality
    self$design$exposures$ets$generate(sp$pop, self$design)
    # NOTE for line above invert = true in sim_design yaml so 1 - mu to be
    # equivalent to qbinom(rank_ets, 1, mu). Otherwise rank_ets < mu is
    # equivalent to qbinom(rank_ets, 1, mu, lower.tail = FALSE)). The two
    # have the same prevalence, but correlations are captured correctly only
    # with the 1-mu variant.
    
    # View(sp$pop[, prop_if(ets == 1)/prop_if(smok_status == "4"), keyby = .(year, sha)])
    
    # Generate alcohol (ZINBI)
    self$design$exposures$alcohol$generate(sp$pop, self$design)
    
    # Generate BMI (BCPEo)
    self$design$exposures$bmi$generate(sp$pop, self$design)
    
    # Generate SBP (BCPEo)
    self$design$exposures$sbp$generate(sp$pop, self$design)
    
    # Generate BP medication (BI)
    # Temporarily round sbp for join, then restore
    sp$pop[, `:=`(
      sbp_acc = sbp,
      sbp = as.integer(round(clamp(sbp, 110, 200), -1))
    )]
    self$design$exposures$bp_med$generate(sp$pop, self$design)
    sp$pop[, `:=`(sbp = sbp_acc, sbp_acc = NULL)]
    
    # TODO calculate probability of dgn HTN
    
    # Generate tchol (BCT)
    self$design$exposures$tchol$generate(sp$pop, self$design)
    
    # Generate HDL (to tchol ratio) (GB1)
    self$design$exposures$hdl_to_tchol$generate(sp$pop, self$design)
    
    
    # NOTE this very highly correlated with hdl level (~0.76) and
    #  highly to tchol (~-0.47). The latter is captured by the correlated RNs
    
    # Generate statins medication (BI)
    # Temporarily round tchol for join, then restore
    sp$pop[, `:=`(tchol_acc = tchol, tchol = round(clamp(tchol, 2, 12), 0))]
    self$design$exposures$statin_px$generate(sp$pop, self$design)
    sp$pop[, `:=`(tchol = tchol_acc, tchol_acc = NULL)]
    
    sp$pop[,
           statin_adherence := qBE(
             rankstat_statin_adherence,
             self$design$sim_prm$statin_adherence,
             0.2
           )
    ]
    sp$pop[,
           bpmed_adherence := qBE(
             rankstat_bpmed_adherence,
             self$design$sim_prm$bpmed_adherence,
             0.2
           )
    ]
    if (!self$design$sim_prm$keep_simulants_rn) {
      sp$pop[,
             c("rankstat_bpmed_adherence", "rankstat_statin_adherence") := NULL
      ]
    }
    
    if ("age100" %in% names(sp$pop)) {
      sp$pop[, age := NULL]
      setnames(sp$pop, "age100", "age")
    }
    
    setnames(sp$pop, xps_nam, c(paste0(xps_nam, "_curr_xps")))
  }
)

IMPACTncd$run(1:n_runs, multicore = TRUE, "LUP_Modelled_scn")

## Non-Modelled ----
IMPACTncd$update_primary_prevention_scn(
  function(sp) {
    sc_year <- 0L
    sp$pop[
      year >= sc_year & qimd %in% c("1 most deprived","2"), 
      `:=`(dimd = "6") #need to do it in 2 times if we want the 50% proba code below to work
    ]
    sp$pop[
      year >= sc_year & rbinom(.N, 1, 0.5) == 1L & qimd %in% c("1 most deprived","2"), #TODO CHECK CHRIS IF THAT CONDITION IS ENOUGH OR NEED DIMD ALSO
      `:=`(dimd = "5")
    ]
    sp$pop[
      year >= sc_year & qimd %in% c("1 most deprived","2"), 
      `:=`(qimd = "3")
    ]
    
    # first delete existing columns to avoid confusion
    xps_nam <- c(
      "active_days",
      "met",
      "fruit",
      "veg",
      "smok_status",
      "smok_quit_yrs",
      "smok_dur",
      "smok_cig",
      "ets",
      "alcohol",
      "bmi",
      "sbp",
      "bpmed",
      "tchol",
      "statin_px"
    )
    sp$pop[, (c(paste0(xps_nam, "_curr_xps"), "income", "education")) := NULL] # to be regenerated
    
    if (max(sp$pop$age) > 90L) {
      sp$pop[, age100 := age]
      sp$pop[age > 90L, age := 90L]
    }
    
    # Generate education
    tbl <- self$design$exposures$education$get_table()
    nam <- intersect(names(sp$pop), names(tbl))
    tt <- tbl[age == min(age)]
    tt <- clone_dt(tt, self$design$sim_prm$sim_horizon_max) # TODO adding design_$sim_prm$sim_horizon_max + design_$sim_prm$maxlag for longer projections
    tt[, ':='(age = age - .id, year = year - .id)] # as the sim progress these will become 30 yo
    tt[, .id := NULL]
    tbl <- rbind(tt, tbl)
    
    idx <- sp$pop[, .I[1], by = pid]$V1 # index of first row for each individual (where education is generated)
    tt <- sp$pop[
      idx,
      .(pid, year, age, ethnicity, qimd, sex, sha, rankstat_education)
    ]
    tt[
      tbl,
      education := (rankstat_education > ed1) +
        (rankstat_education > ed2) +
        (rankstat_education > ed3) +
        (rankstat_education > ed4) +
        (rankstat_education > ed5) +
        (rankstat_education > ed6) +
        1L,
      on = nam
    ]
    tt[,
       education := factor(
         education,
         levels = 1:7,
         labels = c(
           "NVQ4/NVQ5/Degree or equiv",
           "Higher ed below degree",
           "NVQ3/GCE A Level equiv",
           "NVQ2/GCE O Level equiv",
           "NVQ1/CSE other grade equiv",
           "Foreign/other",
           "No qualification"
         )
       )
    ]
    sp$pop[tt, on = "pid", education := i.education]
    
    sp$pop[, rankstat_education := NULL]
    rm(tt, idx, tbl, nam)
    
    # Generate income
    self$design$exposures$income$generate(sp$pop, self$design)
    
    # Generate active days
    self$design$exposures$active_days$generate(sp$pop, self$design)
    
    sp$pop[,
           met := as.integer(floor(
             active_days *
               (3L + qbinom(rankstat_pa_met, 8, 3 / 11)) *
               (30 + qexp(rankstat_pa_dur, 1 / 7)) /
               100
           ))
    ]
    
    sp$pop[, c("rankstat_pa_met", "rankstat_pa_dur") := NULL]
    
    # Generate fruit consumption (ZISICHEL)
    self$design$exposures$fruit$generate(sp$pop, self$design)
    
    # Generate veg consumption (DEL)
    self$design$exposures$veg$generate(sp$pop, self$design)
    
    # Smoking simulation
    
    # Assign smok_status when pid_mrk == true (the first year an individual enters the simulation (with lags))
    self$design$exposures$smok_status$generate(sp$pop, self$design)
    sp$pop[, smok_status_ref := smok_status]
    
    # Initialize smoking duration variables
    set(sp$pop, NULL, "smok_quit_yrs", 0L)
    set(sp$pop, NULL, "smok_dur", 0L)
    
    # Assign smok_quit_yrs and smok_dur for ex-smokers (pid_mrk & smok_status %in% 2:3)
    # Only generate values for rows that need them for efficiency
    idx <- sp$pop[, which((pid_mrk) & smok_status %in% 2:3)]
    self$design$exposures$smok_quit_yrs$generate(sp$pop, self$design, idx)
    self$design$exposures$smok_dur_ex$generate(sp$pop, self$design, idx)
    
    # Assign smok_dur for current smokers (pid_mrk & smok_status == 4)
    idx <- sp$pop[, which((pid_mrk) & smok_status == 4L)]
    self$design$exposures$smok_dur_curr$generate(sp$pop, self$design, idx)
    
    # Clean up rank variables if not keeping
    if (!self$design$sim_prm$keep_simulants_rn) {
      for (rn in c(
        "rankstat_smok_quit_yrs",
        "rankstat_smok_dur_ex",
        "rankstat_smok_dur_curr"
      )) {
        if (rn %in% names(sp$pop)) sp$pop[, (rn) := NULL]
      }
    }
    
    # Ensure smoking histories start from age 12
    sp$pop[age - smok_quit_yrs < 12L, smok_quit_yrs := age - 12L]
    sp$pop[age - smok_dur < 12L, smok_dur := age - 12L]
    sp$pop[
      age - smok_dur - smok_quit_yrs < 12L,
      `:=`(
        smok_dur = as.integer(
          smok_dur / ((smok_dur + smok_quit_yrs) / (age - 12L))
        ),
        smok_quit_yrs = as.integer(
          smok_quit_yrs / ((smok_dur + smok_quit_yrs) / (age - 12L))
        )
      )
    ]
    
    # Assign smok_incid probabilities
    self$design$exposures$smok_incid$generate(sp$pop, self$design)
    
    # Assign smok_cessation probabilities
    self$design$exposures$smok_cess$generate(sp$pop, self$design)
    
    # Handle smok_relapse probabilities
    tbl <-
      read_parquet_dt("./inputs/exposure_distributions/smok_relapse")
    tbl <-
      dcast(tbl, sex + qimd ~ smok_quit_yrs, value.var = "pr")
    nam <- tbl[, paste0(sex, " ", qimd)]
    tbl <-
      as.matrix(tbl[, mget(paste0(1:15))], rownames = nam)
    
    simsmok(sp$pop, tbl, self$design$sim_prm$smoking_relapse_limit)
    # sp$pop[!(pid_mrk), table(smok_status)]
    # sp$pop[pid == 1, plot(year, smok_status, ylim = c(0, 4))]
    # sp$pop[pid == 10, .(age, smok_status, smok_quit_yrs, smok_dur)]
    # sp$pop[, sum(smok_status == 4)/.N, keyby = year]
    
    if (self$design$sim_prm$simsmok_calibration) {
      # calculate dif between ref (multinom) and simsmok
      # I will further calibrate to better match HSE
      # Deterministic cell-level random value for calibration adjustments
      cell_rn <- sp$pop[,
                        .(rn_clb = rank_smok_clb[1L]),
                        keyby = .(year, age, sex, qimd)
      ]
      obs <-
        sp$pop[smok_status == 1L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 1L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0L, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.9,
        dif := dif - 2L
      ]
      ref[
        sex == "men" &
          rn_clb < (1 * clamp((year - min(year)) / 10, 0, 1)),
        dif := dif + 2L
      ]
      ref[
        sex == "women" &
          rn_clb < 0.2,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        age < 49 &
          sex == "men" &
          qimd == "3" &
          rn_clb < 0.5,
        dif := dif - 1L
      ]
      ref[
        age < 49 &
          sex == "women" &
          qimd %in% c("4", "5 least deprived") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 50, 69) &
          rn_clb < 0.2,
        dif := dif + 1L
      ]
      ref[
        between(age, 50, 69) &
          sex == "women" &
          qimd == "5 least deprived" &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "men" &
          qimd %in% c("1 most deprived", "2") &
          rn_clb < 0.4,
        dif := dif - 1L
      ]
      ref[
        between(age, 70, 89) &
          sex == "women" &
          qimd %in% c("4d", "2") &
          rn_clb < 0.4,
        dif := dif + 1L
      ]
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)
      
      # when not enough never smokers convert those ex smokers with the longer quit years
      tt <-
        sp$pop[
          smok_status %in% 2:3,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = tail(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 1L,
          smok_quit_yrs = 0L,
          smok_dur = 0L,
          smok_cig = 0L
        )
      ]
      
      # when too many never smokers convert to smok status 2 (occasional)
      tt <-
        sp$pop[
          smok_status %in% 1,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
           .(lpid = length(pid), mdif = max(dif)),
           by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 2L,
          smok_quit_yrs = sp$pop[smok_status == 2L, median(smok_quit_yrs)],
          smok_dur = sp$pop[smok_status == 2L, median(smok_dur)],
          smok_cig = 1L
        )
      ]
      sp$pop[, dif := NULL]
      
      # Same logic for active smokers
      # I will further calibrate to better match HSE
      # calculate dif between ref (multinom) and simsmok
      obs <-
        sp$pop[smok_status == 4L, .(nsa = .N), keyby = .(year, age, sex, qimd)] # ? add sha/ethn
      ref <-
        sp$pop[
          smok_status_ref == 4L,
          .(nsr = .N),
          keyby = .(year, age, sex, qimd)
        ] # ? add sha/ethn
      absorb_dt(ref, obs)
      setnafill(ref, "c", 0, cols = "nsa")
      ref[, `:=`(dif = nsr - nsa, nsr = NULL, nsa = NULL)]
      ref[cell_rn, on = .(year, age, sex, qimd), rn_clb := i.rn_clb]
      # Further calibrate to match better with HSE (deterministic via rank_smok_clb)
      ref[
        sex == "men" &
          rn_clb < 0.3,
        dif := dif - 1L
      ]
      ref[
        sex == "women" &
          qimd != "1 most deprived" &
          qimd != "5 least deprived" &
          rn_clb < 0.8,
        dif := dif - 1L
      ]
      ref[
        qimd == "1 most deprived" &
          rn_clb < 0.5,
        dif := dif + 1L
      ]
      ref[
        qimd == "5 least deprived" &
          rn_clb < 0.6,
        dif := dif - 1L
      ] # - reduces
      ref[, rn_clb := NULL]
      absorb_dt(sp$pop, ref)
      
      # when not enough active smokers convert those ex smokers with the shortest quit years
      tt <-
        sp$pop[
          smok_status == 3L,
          .(year, age, sex, qimd, pid, smok_quit_yrs, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif < 0, dif := 0L]
      setkey(tt, year, age, sex, qimd, smok_quit_yrs)
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(
          smok_status = 4L,
          smok_quit_yrs = 0L,
          smok_dur = smok_dur + 1L
        )
      ] # TODO fix smoking duration
      
      # when too many never smokers convert to smok status 3
      tt <-
        sp$pop[
          smok_status == 4L,
          .(year, age, sex, qimd, pid, rank_smok_clb, dif)
        ]
      setnafill(tt, "c", 0, cols = "dif")
      tt[dif > 0, dif := 0L]
      tt[, dif := -dif]
      setkey(tt, year, age, sex, qimd, rank_smok_clb)
      # Ensure there are enough people to sample from
      ttt <-
        tt[,
           .(lpid = length(pid), mdif = max(dif)),
           by = .(year, age, sex, qimd)
        ][mdif > lpid, ]
      tt[ttt, on = .NATURAL, dif := i.lpid]
      pid_to_conv <-
        tt[
          dif > 0,
          .(pid = head(pid, max(dif))),
          keyby = .(year, age, sex, qimd)
        ]
      sp$pop[
        pid_to_conv,
        on = .(year, pid),
        `:=`(smok_status = 3L, smok_quit_yrs = 1L)
      ]
      sp$pop[, dif := NULL]
      sp$pop[, rank_smok_clb := NULL]
      rm(tt, ttt, obs, ref, pid_to_conv, cell_rn)
    }
    
    # Assign smok_cig
    set(sp$pop, NULL, "smok_cig", 0L)
    
    # smok_cig_curr for current smokers (smok_status == 4)
    idx <- sp$pop[, which(smok_status == 4L)]
    
    self$design$exposures$smok_cig_curr$generate(sp$pop, self$design, idx)
    
    # smok_cig_ex for ex-smokers at initialization (pid_mrk & smok_status == 3)
    
    idx <- sp$pop[, which((pid_mrk) & smok_status == 3L)]
    
    self$design$exposures$smok_cig_ex$generate(sp$pop, self$design, idx)
    
    simsmok_cig(sp$pop) # carry forward smok_cig if smok_status == 3
    
    sp$pop[smok_cig == 0L & smok_status != 1L, smok_cig := 1L]
    
    if (self$design$sim_prm$simsmok_calibration) {
      simsmok_postcalibration(sp$pop)
    } # need to be post cig simulation
    
    sp$pop[, smok_status := factor(smok_status)]
    
    colnam <- c("prb_smok_incid", "prb_smok_cess", "smok_status_ref")
    if (!self$design$sim_prm$keep_simulants_rn) {
      colnam <- c(
        colnam,
        "rankstat_simsmok"
      )
    }
    sp$pop[, (colnam) := NULL]
    
    
    # Generate ETS (BI)
    
    # Note at the moment this is independent of smoking prevalence TODO
    # calculate how many each smoker pollutes by year, SHA (not qimd) to
    # be used in scenarios. Ideally correct for mortality
    self$design$exposures$ets$generate(sp$pop, self$design)
    # NOTE for line above invert = true in sim_design yaml so 1 - mu to be
    # equivalent to qbinom(rank_ets, 1, mu). Otherwise rank_ets < mu is
    # equivalent to qbinom(rank_ets, 1, mu, lower.tail = FALSE)). The two
    # have the same prevalence, but correlations are captured correctly only
    # with the 1-mu variant.
    
    # View(sp$pop[, prop_if(ets == 1)/prop_if(smok_status == "4"), keyby = .(year, sha)])
    
    # Generate alcohol (ZINBI)
    self$design$exposures$alcohol$generate(sp$pop, self$design)
    
    # Generate BMI (BCPEo)
    self$design$exposures$bmi$generate(sp$pop, self$design)
    
    # Generate SBP (BCPEo)
    self$design$exposures$sbp$generate(sp$pop, self$design)
    
    # Generate BP medication (BI)
    # Temporarily round sbp for join, then restore
    sp$pop[, `:=`(
      sbp_acc = sbp,
      sbp = as.integer(round(clamp(sbp, 110, 200), -1))
    )]
    self$design$exposures$bp_med$generate(sp$pop, self$design)
    sp$pop[, `:=`(sbp = sbp_acc, sbp_acc = NULL)]
    
    # TODO calculate probability of dgn HTN
    
    # Generate tchol (BCT)
    self$design$exposures$tchol$generate(sp$pop, self$design)
    
    # Generate HDL (to tchol ratio) (GB1)
    self$design$exposures$hdl_to_tchol$generate(sp$pop, self$design)
    
    
    # NOTE this very highly correlated with hdl level (~0.76) and
    #  highly to tchol (~-0.47). The latter is captured by the correlated RNs
    
    # Generate statins medication (BI) -
    # Temporarily round tchol for join, then restore
    sp$pop[, `:=`(tchol_acc = tchol, tchol = round(clamp(tchol, 2, 12), 0))]
    self$design$exposures$statin_px$generate(sp$pop, self$design)
    sp$pop[, `:=`(tchol = tchol_acc, tchol_acc = NULL)]
    
    sp$pop[,
           statin_adherence := qBE(
             rankstat_statin_adherence,
             self$design$sim_prm$statin_adherence,
             0.2
           )
    ]
    sp$pop[,
           bpmed_adherence := qBE(
             rankstat_bpmed_adherence,
             self$design$sim_prm$bpmed_adherence,
             0.2
           )
    ]
    if (!self$design$sim_prm$keep_simulants_rn) {
      sp$pop[,
             c("rankstat_bpmed_adherence", "rankstat_statin_adherence") := NULL
      ]
    }
    
    if ("age100" %in% names(sp$pop)) {
      sp$pop[, age := NULL]
      setnames(sp$pop, "age100", "age")
    }
    
    setnames(sp$pop, xps_nam, c(paste0(xps_nam, "_curr_xps")))
  },
  # Transfer the NON-MODELLED part of the deprivation gradient as well as
  # the modelled exposures: the cached PARF table (p0 = background
  # incidence, m0 = background disease mortality, both keyed on dimd) is
  # joined at the decile this scenario forced, not at the simulant's
  # original one. This is what makes it the "Non-Modelled" arm. The Modelled
  # arm above leaves it at the default, "original".
  parf_deprivation = "scenario"
)

IMPACTncd$run(1:n_runs, multicore = TRUE, "LUP_Non_Modelled_scn")

IMPACTncd$export_summaries(multicore = TRUE)

IMPACTncd$export_tables(baseline_year_for_change_outputs = 2026L,
                        multicore = TRUE)
