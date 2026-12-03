## IMPACTncdEngland is an implementation of the IMPACTncd framework, developed by
## Chris Kypridemos with contributions from Peter Crowther (Melandra Ltd), Maria
## Guzman-Castillo, Amandine Robert, and Piotr Bandosz. This work has been
## funded by NIHR  HTA Project: 16/165/01 - IMPACTncdEngland: Health Outcomes
## Research Simulation Environment.  The views expressed are those of the
## authors and not necessarily those of the NHS, the NIHR or the Department of
## Health.
##
## Copyright (C) 2018-2026 University of Liverpool, Chris Kypridemos
##
## IMPACTncdEngland is free software; you can redistribute it and/or modify it
## under the terms of the GNU General Public License as published by the Free
## Software Foundation; either version 3 of the License, or (at your option) any
## later version. This program is distributed in the hope that it will be
## useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
## MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General
## Public License for more details. You should have received a copy of the GNU
## General Public License along with this program; if not, see
## <http://www.gnu.org/licenses/> or write to the Free Software Foundation,
## Inc., 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.

#' R6 Class representing a disease
#'
#' @description
#' The `Disease` class manages disease-specific parameters, incidence, prevalence,
#' mortality, diagnosis, and risk factor associations for the IMPACTncd simulation.
#'
#' @details
#' Each Disease object contains:
#' \itemize{
#'   \item Disease metadata (name, type, friendly name)
#'   \item Epidemiological data (incidence, prevalence, case fatality)
#'   \item Risk factor associations and relative risks
#'   \item Population attributable risk fractions (PARF)
#'   \item Methods for calculating disease probabilities and progression
#' }
#'
#' @export
Disease <-
  R6::R6Class(
    classname = "Disease",
    # cloneable = FALSE, # cloneable is necessary for multi threading
    # public ------------------------------------------------------------------
    public = list(
      #' @field name The name of the disease.
      name = NA_character_,
      #' @field friendly_name A friendly name for the disease.
      friendly_name = NA_character_,
      #' @field meta Disease metadata including type.
      meta = NA_integer_,
      #' @field notes Any notes regarding the disease.
      notes = NA_character_,

      # initialize ----
      #' @description Create a new disease object.
      #' @param name A string with disease name.
      #' @param friendly_name A string with disease friendly name.
      #' @param RR A list of exposure objects.
      #' @param meta A list with the disease type and other information for
      #'   incidence, diagnosis, and mortality.
      #' @param notes A string with any notes.
      #' @param design_ A design object with the simulation parameters.
      #' @return A new `Disease` object.

      # initialise ----
      initialize = function(
        name,
        friendly_name,
        meta,
        notes = NA_character_,
        design_,
        RR
      ) {
        if (!inherits(design_, "Design")) {
          stop("Argument design needs to be a Design object.")
        }
        if (!(is.character(name) && is.character(friendly_name))) {
          stop("Both arguments need to be strings.")
        }
        if (!all(vapply(RR, inherits, "ExposureEffect", FUN.VALUE = logical(1)))) {
          stop("Argument RR needs to be a list of ExposureEffect objects.")
        }

        self$name <- name
        self$friendly_name <- friendly_name
        self$meta <- meta
        self$notes <- notes

        # The model's root, owned by the Design (getwd() when it was built).
        # Every path this object owns -- disease-burden inputs, the PARF
        # cache AND the PARF generation record that says whether that cache
        # is valid -- is built from this one value, so a later change of
        # working directory cannot pair the cache with a record in another
        # folder (which used to delete the real cache; GitHub issue #11).
        private$root_dir <- if (is.function(design_$get_root_dir)) {
          design_$get_root_dir()
        } else {
          getwd()
        }

        # Generate unique name using the relevant RR and lags
        rr <- RR[vapply(RR, `[[`, "outcome", FUN.VALUE = character(1)) == self$name]
        # above only contains exposures for this disease object
        # Reorder risk so smok_status & smok_cig is calculated before quit_yrs
        private$rr <-
          rr[order(match(
            vapply(rr, `[[`, "name", FUN.VALUE = character(1)),
            c("smok_status", "smok_cig", "smok_packyrs")
          ))]

        dqRNGkind("pcg64")
        private$seed <- abs(digest2int(self$name, seed = 230565490L))

        private$sDiseaseBurdenDirPath <- file.path(
          private$root_dir,
          "inputs",
          "disease_burden"
        )
        vsFileTypes <- vector("character")
        if (is.numeric(meta$incidence$type) && meta$incidence$type > 1L) {
          private$filenams$incd <- file.path(
            private$sDiseaseBurdenDirPath,
            paste0(self$name, "_incd") # incidence
          )
          private$filenams$prvl <- file.path(
            private$sDiseaseBurdenDirPath,
            paste0(self$name, "_prvl") # prevalence
          )
          private$filenams$dur <- file.path(
            private$sDiseaseBurdenDirPath,
            paste0(self$name, "_dur") # disease duration
          )
          vsFileTypes <- c(vsFileTypes, "incd", "prvl")
        }

        if (is.numeric(meta$mortality$type)) {
          private$filenams$ftlt <- file.path(
            private$sDiseaseBurdenDirPath,
            paste0(self$name, "_ftlt") # fatality probability
          )
          vsFileTypes <- c(vsFileTypes, "ftlt")
        }

        # TODO add check for stop('For type 1 incidence aggregation of RF need
        # to be "any" or "all".')

        private$incd_colnam <- paste0("prb_", self$name, "_incd")
        private$dgns_colnam <- paste0("prb_", self$name, "_dgns")
        private$mrtl_colnam2 <- paste0("prb_", self$name, "_mrtl2") # Only for mrtl 2

        # TODO add logic to avoid recalculating parf files if years/ages are
        # already included in the existing parf files. I.e. when horizon goes
        # from 2043 to 2040.
        
        # Get RR file paths and compute their checksums for stable hashing
        # Using file checksums instead of get_input_rr() data to avoid 
        # instability from data.table attributes
        # Sort by exposure name to ensure consistent ordering across runs
        rr_names <- vapply(private$rr, `[[`, "name", FUN.VALUE = character(1))
        rr_order <- order(rr_names)
        
        rr_file_checksums <- vapply(private$rr[rr_order], function(x) {
          fp <- x$get_rr_file_path()
          if (!is.na(fp) && file.exists(fp)) digest(file = fp, algo = "md5") else ""
        }, character(1))
        
        rr_lags <- vapply(private$rr[rr_order], `[[`, "lag", FUN.VALUE = integer(1))
        rr_distributions <- vapply(private$rr[rr_order], `[[`, "distribution", FUN.VALUE = character(1))
        
        # The PARF is computed from exposures drawn under the exposure
        # definitions and the bounds rule (.exposure_bounds_key()), so both
        # are part of its key: a cached PARF drawn under other definitions,
        # or before minq became inclusive (2026-11-18), can never match.
        # The random-number addressing rule (.RNG_SEED_RULE, aux_functions.R)
        # enters too: the PARF pseudo-population is drawn by gen_sp_forPARF()
        # and set_init_prvl(), whose dqrng seeding moved mc out of pcg64's
        # stream and into the seed on 2026-11-29, so a PARF built from the old
        # draws must not be reused. This key is also the PARF snapshot hash in
        # simulation/parf_generation_record.csv.
        private$chksum <-
          digest(list(
            design_$sim_prm[c(
              "init_year",
              "sim_horizon_max",
              "ageL",
              "ageH",
              "apply_RR_to_mrtl2",
              "model_trends_in_residual_incd"
            )],
            rr_file_checksums,
            rr_lags,
            rr_distributions,
            .exposure_bounds_key(design_),
            .RNG_SEED_RULE
          ))

        private$parf_dir <- file.path(private$root_dir, "simulation", "parf")
        if (!dir.exists(private$parf_dir)) {
          dir.create(private$parf_dir)
        }
        private$parf_filenam <- file.path(
          private$parf_dir,
          paste0("PARF_", self$name, "_", private$chksum)
        )

        # TODO: refactor for arrow parquet files
        # keys <- sapply(
        #   private$filenams[names(private$filenams) %in% vsFileTypes],
        #   function(x) metadata_fst(x)$keys[[1]]
        # )

        # if (length(keys) > 0 && !all(sapply(keys, identical, "year"))) {
        #   stop("1st key need to be year")
        # }

        invisible(self)
      },

      # gen_parf_files ----
      #' @description Generates Population Attributable Risk Fraction (PARF) and stores it to disk if one does not
      #'   exist already.
      #' @param design_ A Design object with the simulation parameters.
      #' @param diseases_ A list of Disease objects.
      #' @param popsize Integer. The population size for each stratum (default: 100).
      #' @param check Logical. If TRUE, check for NAs in parf_dt (default: design_$sim_prm$logs).
      #' @param keep_intermediate_file Logical. Whether to keep the intermediate synthpop file (default: TRUE).
      #' @param bUpdateExistingDiseaseSnapshot Logical. Update existing disease PARF and snapshot files as necessary (default: TRUE).
      #' @return The PARF data.table if it was created, otherwise `NULL`.

      gen_parf_files = function(
        design_ = design,
        diseases_ = diseases,
        popsize = 100,
        check = design_$sim_prm$logs,
        keep_intermediate_file = TRUE,
        bUpdateExistingDiseaseSnapshot = TRUE
      ) {
        if (
          (is.numeric(self$meta$incidence$type) &&
            self$meta$incidence$type < 2L) ||
            length(private$rr) == 0L
        ) {
          # Early break for type 1 incidence and diseases with no RF
          return(NULL)
        }

        if (!inherits(design_, "Design")) {
          stop("Argument design_ needs to be a Design object.")
        }
        if (!all(vapply(diseases_, inherits, "Disease", FUN.VALUE = logical(1)))) {
          stop("Argument diseases_ needs to be a list of Disease objects.")
        }
        # PARF generation reads relative ./inputs (the correlation matrix and
        # stock exposure tables) while writing into this object's anchored
        # ./simulation/parf: from a sibling checkout it would build a PARF from
        # that tree's inputs under THIS root's cache key (GitHub issue #11).
        # Checked against the root this object actually uses.
        .assert_wd(private$root_dir, "Disease$gen_parf_files()")

        # delete disease PARF file and update snapshot if necessary
        if (bUpdateExistingDiseaseSnapshot) {
          private$UpdateDiseaseSnapshotIfInvalid(TRUE, function() {
            self$del_parf_file()
          })
        }
        if (dir.exists(private$parf_filenam)) {
          return(NULL)
        } # nothing to do

        # Use file checksums for stable intermediate cache file naming
        # Sort by exposure name for deterministic ordering
        rr_names_tmp <- vapply(private$rr, `[[`, "name", FUN.VALUE = character(1))
        rr_order_tmp <- order(rr_names_tmp)
        rr_file_checksums_tmp <- vapply(private$rr[rr_order_tmp], function(x) {
          fp <- x$get_rr_file_path()
          if (!is.na(fp) && file.exists(fp)) digest(file = fp, algo = "md5") else ""
        }, character(1))
        
        # The .qs holds the DRAWN exposure population, so its key needs the
        # exposure definitions and bounds rule too: without them, deleting the
        # PARF directories alone rebuilt PARFs from old draws. The same goes
        # for the random-number addressing rule (.RNG_SEED_RULE): the draws in
        # the .qs come from gen_sp_forPARF() and set_init_prvl(). (It sits
        # before the bounds key so that the key's tail, which
        # test_exposure_min_value.R pins, is unchanged.)
        tmpfile <- file.path(
          private$parf_dir,
          paste0(
            "PARF_",
            self$name,
            "_",
            digest(
              list(
                rr_file_checksums_tmp,
                vapply(private$rr[rr_order_tmp], `[[`, "lag", FUN.VALUE = integer(1)),
                vapply(private$rr[rr_order_tmp], `[[`, "distribution", FUN.VALUE = character(1)),
                .RNG_SEED_RULE,
                .exposure_bounds_key(design_)
              )
            ),
            ".qs"
          )
        )

        if (file.exists(tmpfile)) {
          if (design_$sim_prm$logs) {
            message("Reading file from cache.")
          }
          ans <- qs_read(tmpfile, nthreads = design_$sim_prm$clusternumber)
          setDT(ans$pop)
        } else {
          if (design_$sim_prm$logs) {
            message("No available cached file.")
          }

          self$del_parf_file(invert = TRUE) # Delete old versions

          # start if file not exist
          if (
            !is.null(private$filenams$incd) &&
              file.exists(private$filenams$incd)
          ) {
            ff <- self$get_incd(design_$sim_prm$init_year)
          } else {
            ff <- self$get_ftlt(design_$sim_prm$init_year)
          }

          ff <- CJ(
            age = seq.int(design_$sim_prm$ageL, design_$sim_prm$ageH),
            sex = ff$sex,
            dimd = ff$dimd,
            ethnicity = ff$ethnicity,
            sha = ff$sha,
            year = design_$sim_prm$init_year,
            unique = TRUE
          )

          # Use lookup join instead of fcase for O(n) performance vs O(n×10)
          lv <- c("1 most deprived", as.character(2:4), "5 least deprived")
          qimd_lookup <- data.table(
            dimd = c("1 most deprived", "2", "3", "4", "5", "6", "7", "8", "9", "10 least deprived"),
            qimd = factor(lv[c(1L, 1L, 2L, 2L, 3L, 3L, 4L, 4L, 5L, 5L)], levels = lv)
          )
          ff[qimd_lookup, qimd := i.qimd, on = "dimd"]

          ff <- clone_dt(ff, 10, idcol = NULL)

          data.table::setDTthreads(
            threads = 1L,
            restore_after_fork = FALSE
          )
          fst::threads_fst(
            nr_of_threads = 1L,
            reset_after_fork = FALSE
          )
          arrow::set_cpu_count(1L) # limit Arrow's internal threading

          # NOTE future and mclapply do not work here for some reason
          if (.Platform$OS.type == "windows") {
            cl <-
              makeClusterPSOCK(
                design_$sim_prm$clusternumber,
                dryrun = FALSE,
                quiet = FALSE,
                rscript_startup = quote(local({
                  library(CKutils)
                  library(IMPACTncdEngland)
                  library(digest)
                  library(arrow)
                  library(qs2)
                  library(wrswoR)
                  library(gamlss.dist)
                  library(dqrng)
                  library(data.table)
                })),
                rscript_args = c(
                  "--no-init-file",
                  "--no-site-file",
                  "--no-environ"
                ),
                setup_strategy = "parallel"
              ) # used for clustering. Windows compatible

            on.exit(if (exists("cl")) stopCluster(cl))

            xps_dt <- parLapplyLB(
              cl = cl,
              X = seq(1, (popsize / 10L)),
              fun = function(x) {
                private$gen_sp_forPARF(
                  x,
                  ff = ff,
                  design_ = design_,
                  diseases_ = diseases_
                )
              }
            )
          } else {
            registerDoParallel(design_$sim_prm$clusternumber) # used for forking. Only Linux/OSX compatible

            xps_dt <- foreach(
              mc_iter = seq(1, (popsize / 10L)),
              .inorder = FALSE,
              .options.multicore = list(preschedule = FALSE),
              .verbose = design_$sim_prm$logs,
              .packages = c(
                "R6",
                "gamlss.dist",
                "dqrng",
                "wrswoR",
                "CKutils",
                "IMPACTncdEngland",
                "data.table"
              ),
              .export = NULL,
              .noexport = NULL # c("time_mark")
            ) %dopar%
              {
                private$gen_sp_forPARF(
                  mc_iter,
                  ff,
                  design_ = design_,
                  diseases_ = diseases_
                )
              }
          }

          if (design_$sim_prm$logs) {
            message("End of parallelisation for PARF.")
          }

          ans <- list()
          setattr(ans, "class", "SynthPop") # to dispatch
          ans$pop <- rbindlist(xps_dt)
          ans$pop[, `:=`(pid = .I, pid_mrk = TRUE)] # TODO add check to avoid intmax limit
          ans$mc <- 0L
          ans$mc_aggr <- 0L

          # NOTE xps_dt does not contain disease init prevalence. I simulate
          # here as set_init_prvl expects a synthpop and not a data.table as
          # input. All relevant risk factors for the diseases need to be
          # available in xps_dt.

          # Generate diseases that act as exposures
          xps_dep <- private$get_xps_dependency_tree(
            x = self$name,
            dssl = diseases_
          )
          xps_dep <- xps_dep[grepl("_prvl$", xpscol)]
          setkey(xps_dep, xpscol)

          for (xps in paste0(names(diseases_), "_prvl")) {
            if (xps %in% xps_dep$xpscol) {
              lag <- xps_dep[xps, max(lag)] # See note below in line ~ 1681 about max
              ans$pop[, year := year - lag]
              design_$sim_prm$init_year <-
                design_$sim_prm$init_year - lag
              disnam <- gsub("_prvl$", "", xps)
              diseases_[[disnam]]$set_init_prvl(ans, design_)
              design_$sim_prm$init_year <-
                design_$sim_prm$init_year + lag
              ans$pop[, year := year + lag]
            }
          }
          if (design_$sim_prm$logs) {
            message("Saving parf cache.")
          }
          qs_save(ans, tmpfile, nthreads = design_$sim_prm$clusternumber)
        } # end tmpfile bypass

        self$set_rr(ans, design_, forPARF = TRUE)

        rr_cols <- grep("_rr$", names(ans$pop), value = TRUE)
        # risks <- ans$pop[, .SD, .SDcols = c("pid", "year", rr_cols)]

        # Pre-compute row-wise RR product to avoid per-group Reduce overhead
        ans$pop[, .rr_prod := Reduce(`*`, .SD), .SDcols = rr_cols]

        parf_dt <-
          ans$pop[
            between(age, design_$sim_prm$ageL, design_$sim_prm$ageH),
            .(parf = 1 - .N / sum(.rr_prod)), # mbirkett: #PARF
            keyby = .(age, sex, dimd, ethnicity, sha)
          ]

        ans$pop[, .rr_prod := NULL]

        if (
          !is.null(private$filenams$incd) && file.exists(private$filenams$incd)
        ) {
          if (design_$sim_prm$logs) {
            message("Estimating p0.")
          }

          if (design_$sim_prm$model_trends_in_residual_incd) {
            # TODO calculate PARF per year. Now it is assumed static as in init year
            yrs <- seq(
              design_$sim_prm$init_year,
              design_$sim_prm$init_year + design_$sim_prm$sim_horizon_max
            )
          } else {
            yrs <- design_$sim_prm$init_year
          }

          tt <- self$get_incd(yrs)
          nam <- "p0"

          parf_dt <- clone_dt(parf_dt, length(yrs)) # works even if length(yrs) == 1
          parf_dt[, `:=`(
            year = .id - 1L + design_$sim_prm$init_year,
            .id = NULL
          )]
          lookup_dt(
            parf_dt,
            tt,
            check_lookup_tbl_validity = design_$sim_prm$logs
          )
          setnafill(parf_dt, "c", fill = 0, cols = "mu") # fix for prostate and breast cancer
          parf_dt[, (nam) := mu * (1 - parf)]
          parf_dt[, "mu" := NULL]
        }

        if (
          !is.null(private$filenams$ftlt) && file.exists(private$filenams$ftlt)
        ) {
          if (design_$sim_prm$logs) {
            message("Estimating m0.")
          }

          # Re-estimate parf without exposures and only for diseases when
          # apply_rr_to_mrtl2 is FALSE
          if (!design_$sim_prm$apply_RR_to_mrtl2) {
            # Filter RR columns excluding disease-influenced ones (fixed: was names(nam))
            riskcolnam <- grep(
              paste0(
                "^((?!",
                paste(
                  self$meta$mortality$influenced_by_disease_name,
                  collapse = "|"
                ),
                ").)*_rr$"
              ),
              rr_cols,
              value = TRUE,
              perl = TRUE
            )

            if (length(riskcolnam) > 0) {
              # Pre-compute row-wise product for mortality RR subset
              ans$pop[, .rr_prod_mrtl := Reduce(`*`, .SD), .SDcols = riskcolnam]
              parf_dt_mrtl <-
                ans$pop[
                  between(age, design_$sim_prm$ageL, design_$sim_prm$ageH),
                  .(parf_mrtl = 1 - .N / sum(.rr_prod_mrtl)),
                  keyby = .(age, sex, dimd, ethnicity, sha)
                ]
              ans$pop[, .rr_prod_mrtl := NULL]
              absorb_dt(parf_dt, parf_dt_mrtl)
            }
          }

          yrs <- seq(
            design_$sim_prm$init_year,
            design_$sim_prm$init_year + design_$sim_prm$sim_horizon_max
          )
          tt <- self$get_ftlt(yrs)
          if ("mu" %in% names(tt)) {
            stop("mu in ftlt file. Please rename to mu2.")
          }

          setnames(tt, "mu2", "mu")
          if ("mu1" %in% names(tt)) {
            tt[, mu1 := NULL]
          }
          # nam <- "m0"

          if (!all(yrs %in% parf_dt$year)) {
            # TODO safer logic here
            parf_dt <- clone_dt(parf_dt, length(yrs))
            parf_dt[, year := .id - 1L + design_$sim_prm$init_year]
            parf_dt[, .id := NULL]
          }
          lookup_dt(
            parf_dt,
            tt,
            check_lookup_tbl_validity = design_$sim_prm$logs
          )
          setnafill(parf_dt, "c", fill = 0, cols = "mu") # fix for prostate and breast cancer

          if ("parf_mrtl" %in% names(parf_dt)) {
            parf_dt[, "m0" := mu * (1 - parf_mrtl)]
            parf_dt[, parf_mrtl := NULL]
          } else {
            parf_dt[, "m0" := mu * (1 - parf)]
          }
          parf_dt[, "mu" := NULL]
        }

        if (uniqueN(parf_dt$year) == 1L) {
          parf_dt[, year := NULL]
        }

        if (check && anyNA(parf_dt)) {
          warning("NAs in parf.")
          print(summary(parf_dt))

          # parf_dt[is.na(get(nam)), (nam) := mu]
        }
        if (design_$sim_prm$logs) {
          message("Saving parf file to ", private$parf_filenam)
        }
        write_dataset(parf_dt, private$parf_filenam, format = "parquet")
        if (!keep_intermediate_file) {
          file.remove(tmpfile)
        }

        parf_dt
      },

      # gen_parf ----
      #' @description Read Population Attributable Risk Fraction (PARF) file from disk. If missing, generates PARF and
      #'   writes it to disk.
      #' @param sp A SynthPop object containing the synthetic population.
      #' @param design_ A Design object with the simulation parameters.
      #' @param diseases_ A list of Disease objects.
      #' @param popsize Integer. The population size for each stratum (default: 100).
      #' @param check Logical. If TRUE, check for NAs in parf_dt (default: design_$sim_prm$logs).
      #' @param keep_intermediate_file Logical. Whether to keep the intermediate synthpop file (default: TRUE).
      #' @return The invisible self for chaining.

      gen_parf = function(
        sp = sp,
        design_ = design,
        diseases_ = diseases,
        popsize = 100,
        check = design_$sim_prm$logs,
        keep_intermediate_file = TRUE
      ) {
        # TODO add logic to delete the intermediate synthpop file outside this
        # function

        if (
          (is.numeric(self$meta$incidence$type) &&
            self$meta$incidence$type == 1L) ||
            length(private$rr) == 0L
        ) {
          # Early break for type 1 incidence and diseases with no RF
          return(invisible(self))
        }

        private$validate_sp_design(sp, design_)
        if (!all(vapply(diseases_, inherits, "Disease", FUN.VALUE = logical(1)))) {
          stop("Argument diseases_ needs to be a list of Disease objects.")
        }

        # Logic to ensure parf files are regenerated when disease incidence
        # change.
        private$UpdateDiseaseSnapshotIfInvalid(TRUE, function() {
          self$del_parf_file()
        })

        if (file.exists(private$parf_filenam)) {
          if (design_$sim_prm$logs) {
            message("Reading parf file from disk.")
          }

          tt <- read_parquet_dt(private$parf_filenam)
          colnam <-
            setdiff(names(tt), names(sp$pop))
          private$parf <- tt[sp$pop, on = .NATURAL, ..colnam]
        } else {
          # if file not exist
          if (design_$sim_prm$logs) {
            message("Generating new parf file.")
          }

          # shortcut for when parallel part is successful but function crashes
          # after it. This logic caches the synthpop for parf that is
          # independent of the RR but only depends on the causal structure.
          # Hence this is using another checksam that only depends on the names
          # of xps stored in rr

          parf_dt <- self$gen_parf_files(
            design_,
            diseases_,
            popsize,
            check,
            keep_intermediate_file,
            bUpdateExistingDiseaseSnapshot = FALSE
          )
          colnam <-
            setdiff(names(parf_dt), names(sp$pop))
          private$parf <- parf_dt[sp$pop, on = .NATURAL, ..colnam]
        } # end if file not exist

        invisible(self)
      },

      # set_init_prvl ----
      #' @description Set initial disease prevalence and diagnosis at year ==
      #'   `init_year` for each simulant.
      #'
      #'   For incidence types greater than 0, this method evaluates initial
      #'   prevalence using the simulant state from year ==
      #'   `design_$sim_prm$init_year - 1`, *not* year == `init_year`.
      #'   Specifically, while the prevalence calculation runs, the row at
      #'   year == `init_year` is temporarily populated with the per-pid
      #'   values from year == `init_year - 1` for the following columns
      #'   (where present in `sp$pop`):
      #'
      #'   - all `*_curr_xps` exposure columns
      #'   - strata: `sex`, `dimd` (with its pre-scenario snapshot
      #'     `dimd_orig`), `qimd`, `ethnicity`, `sha`
      #'   - socioeconomic: `income`, `education`
      #'
      #'   `age` is deliberately excluded because it is structurally tied
      #'   to `year` (a row at year == init_year - 1 is by construction
      #'   `age - 1` of the year == init_year row). Buffering it would
      #'   shift the prevalence lookup to a 1-year-younger stratum,
      #'   altering the model baseline rather than merely insulating
      #'   scenario effects.
      #'
      #'   Original year == `init_year` values are restored before this
      #'   method returns (including under error, via `on.exit`) so
      #'   downstream calculation chains (`set_rr`, `set_incd_prb`,
      #'   `simcpp`, ...) see the actual scenario state.
      #'
      #'   **Implication for scenario authors**: a primary-prevention scenario
      #'   that modifies any of the buffered columns *only at year == init_year*
      #'   will not affect init_prvl at all. To influence initial prevalence
      #'   under a scenario, the scenario must alter the relevant columns at
      #'   year == `init_year - 1` (or earlier).
      #'
      #'   The buffer is skipped for incidence type 0 (composite diseases
      #'   whose initial prevalence is just zero) and degrades gracefully if
      #'   `sp$pop` does not contain a row at year == `init_year - 1`.
      #'
      #'   **New-entrant edge case**: simulants who enter the simulation at
      #'   year == `init_year` (`pid_mrk == TRUE` at that row, with no row at
      #'   year == `init_year - 1`) have no prior state to draw from, so the
      #'   buffer's per-pid join finds no match for them and their year ==
      #'   `init_year` row keeps whatever the scenario set. For type > 1
      #'   diseases this is rarely visible because the prevalence table at
      #'   `ageL` is near zero for major NCDs; for type 1 (exposure-
      #'   thresholded) diseases such as `obesity`, scenarios that push
      #'   exposures across the threshold *will* shift init_prvl for these
      #'   new entrants. This is the only case where year == `init_year`
      #'   scenario edits leak into init_prvl, and it is intrinsic to the
      #'   model: a brand-new simulant has no "year before" to defer to.
      #'
      #'   **Common random numbers**: every per-row (`dqrng`) random number
      #'   drawn here belongs to one row of `sp$pop` and is drawn, for all rows
      #'   at once, straight after a `dqset.seed()` (seeds
      #'   `.dq_seed_for("set_init_prvl", <disease seed>, mc, k)` with `k = 1`
      #'   for the initial Bernoulli draw, `3` for the within-stratum
      #'   reallocation, `2` for the duration and `4` for the diagnosis; the
      #'   identity is hashed into the seed, never passed as pcg64's stream).
      #'   Whether a simulant-year is an initial prevalent case, and its
      #'   duration and diagnosis, therefore depend only on its own inputs and
      #'   on those of the other members of its prevalence stratum (which
      #'   includes `year`), never on other strata or on how many other rows
      #'   happened to be prevalent. A scenario that changes only rows with
      #'   `year >= sc_year` thus leaves the initial disease state of every
      #'   earlier simulant-year aged `ageL` or over -- every row that reaches
      #'   the outputs -- identical to the baseline's (GitHub issue #8). (The
      #'   pre-entry rows, aged under `ageL`, of a simulant entering from
      #'   `sc_year` on are back-filled from its entry-year state by
      #'   `carry_backward_decr()`, so they can differ; they are never
      #'   simulated or exported.) This relies on the primary-prevention
      #'   scenario modifying `sp$pop` in place, without adding, removing or
      #'   reordering rows, which `run_sim()` checks.
      #'
      #'   **Deprivation-change scenarios**: the cases are counted and
      #'   reallocated within the prevalence strata, but under
      #'   `parf_deprivation = "scenario"` a simulant whose `dimd` the scenario
      #'   forced is kept apart from the simulants who were in that decile all
      #'   along: the pre-scenario decile `dimd_orig` is then an extra key of
      #'   the allocation strata (not of the prevalence look-up, so movers get
      #'   their new decile's prevalence). Movers therefore never draw cases
      #'   away from, or add cases to, anyone the scenario did not move, whose
      #'   initial disease state stays identical to the baseline's. Nothing
      #'   changes when no decile was forced (the baseline, `"original"`, or a
      #'   scenario that leaves `dimd` alone).
      #'
      #' @param sp A SynthPop object containing the synthetic population.
      #' @param design_ A Design object with the simulation parameters.
      #' @return The invisible self for chaining.
      set_init_prvl = function(sp, design_ = design) {
        # TODO correlate with other diseases prevalence
        if (is.numeric(self$meta$incidence$type)) {
          private$validate_sp_design(sp, design_)

          namprvl <- paste0(self$name, "_prvl")
          if (namprvl %in% names(sp$pop)) {
            stop(
              "A column named ",
              namprvl,
              " already exists in sp$pop.
              Please delete it and run set_init_prvl() afterwards."
            )
          }

          # ===== year == init_year - 1 buffer =====
          # See @description for the contract. Original values are saved
          # before any mutation, on.exit is registered before the swap so a
          # mid-swap error still triggers full restoration, and the swap
          # itself is a (pid, year) join-update per buffered column.
          if (self$meta$incidence$type > 0L) {
            .init_year <- design_$sim_prm$init_year
            .prev_year <- .init_year - 1L
            # Buffered columns: exposures and modifiable strata. `age` is
            # excluded — it is structurally year-1 at year == prev_year, so
            # buffering would shift prevalence lookup to a younger stratum
            # and alter the baseline. `year` and `pid` are row identifiers
            # and never buffered. `dimd_orig` (run_sim()'s pre-scenario
            # snapshot) goes with `dimd`, so that init_prvl_alloc_strata()
            # compares the two on the same year's values.
            .buffer_cols <- unique(c(
              grep("_curr_xps$", names(sp$pop), value = TRUE),
              intersect(
                c(
                  "sex", "dimd", "dimd_orig", "qimd", "ethnicity", "sha",
                  "income", "education"
                ),
                names(sp$pop)
              )
            ))
            if (
              length(.buffer_cols) > 0L &&
                any(sp$pop$year == .prev_year)
            ) {
              .saved_state <- copy(sp$pop[
                year == .init_year,
                c("pid", "year", .buffer_cols),
                with = FALSE
              ])
              on.exit(
                {
                  for (.col in .buffer_cols) {
                    sp$pop[
                      .saved_state,
                      on = .(pid, year),
                      (.col) := get(paste0("i.", .col))
                    ]
                  }
                },
                add = TRUE
              )
              .prev_state <- sp$pop[
                year == .prev_year,
                c("pid", .buffer_cols),
                with = FALSE
              ]
              .prev_state[, year := .init_year]
              for (.col in .buffer_cols) {
                sp$pop[
                  .prev_state,
                  on = .(pid, year),
                  (.col) := get(paste0("i.", .col))
                ]
              }
            }
          }

          if (self$meta$incidence$type == 0L) {
            set(sp$pop, NULL, namprvl, 0L)
          } else if (self$meta$incidence$type == 1L) {
            self$set_rr(sp, design_, forPARF = FALSE)
            # Cache risks data.table to avoid repeated get_risks() calls
            risks_dt <- sp$get_risks(self$name)
            riskcolnam <- grep(
              "_rr$",
              names(risks_dt),
              value = TRUE,
              perl = TRUE
            )
            if (length(riskcolnam) == 1L) {
              thresh <- as.integer(risks_dt[[riskcolnam]])
            }
            if (
              length(riskcolnam) > 1L &&
                self$meta$incidence$aggregation == "any"
            ) {
              thresh <- as.integer(risks_dt[,
                do.call(pmax, .SD),
                .SDcols = riskcolnam
              ])
            }
            if (
              length(riskcolnam) > 1L &&
                self$meta$incidence$aggregation == "all"
            ) {
              thresh <- as.integer(risks_dt[,
                Reduce(`*`, .SD),
                .SDcols = riskcolnam
              ])
            }

            set(sp$pop, NULL, namprvl, thresh)

            sp$pop[
              year > design_$sim_prm$init_year & age > design_$sim_prm$ageL,
              (namprvl) := 0L
            ]

            sp$pop[, carry_forward_incr(
              get((namprvl)),
              pid_mrk,
              recur = self$meta$incidence$can_recur,
              y = 1L,
              byref = TRUE
            )]
            invisible(self)
          } else if (self$meta$incidence$type > 1L) {
            # if incidence type not 0 or 1

            # Common random numbers (GitHub issue #8): every draw below is made
            # for EVERY row of sp$pop, in row order, straight after a
            # dqset.seed(), and each row then uses its own draw (or ignores
            # it). A row's random number therefore depends on its position
            # alone -- the same in every scenario -- never on how many OTHER
            # rows needed one. Drawing only for a data-dependent subset (the
            # prevalent rows, or one stratum after another on a shared stream)
            # let a scenario that edits entrants from sc_year on re-draw the
            # initial prevalence of init_year simulants it never touched.
            #
            # Each of the four sites below seeds dqrng from
            # .dq_seed_for("set_init_prvl", <disease seed>, mc, k), k = 1..4:
            # a function of the disease, mc and site only, so the draws are
            # the same in every scenario (CRN). The identity goes in the SEED:
            # passed as pcg64's stream (`stream = mc * 10 + k`, before
            # 2026-11-29) it correlated the sites with each other and Monte
            # Carlo iterations with each other -- see .dq_seed_for().
            dqRNGkind("pcg64")
            dqset.seed(.dq_seed_for("set_init_prvl", private$seed, sp$mc, 1L)) # not mc_aggr
            # Nothing below consumes the base-R stream (the uncertainty factor
            # draws through with_random(), which needs .Random.seed to exist
            # and restores it). Seeding here, with the `+ 2L` call below last,
            # leaves the base-R state exactly as before issue #8 and
            # independent of the data.
            set.seed(private$seed + sp$mc * 10 + 1L)
            # First find out how many prevalent cases by pop subgroup
            tbl <- rbind(
              self$get_prvl(design_$sim_prm$init_year)[between(
                age,
                design_$sim_prm$ageL,
                design_$sim_prm$ageH
              )],
              self$get_prvl(seq(
                design_$sim_prm$init_year + 1L,
                design_$sim_prm$init_year +
                  design_$sim_prm$sim_horizon_max
              ))[age == design_$sim_prm$ageL]
            )

            # inject uncertainty for initial prvl (type > 1)
            # Note uncertainty for incd type 0 arises from the diseases that
            # form the type 0 disease. Uncertainty for type 1, is currently
            # influenced by uncertainty of exposure only.
            uf <- private$apply_uncertainty_factor(
              design_$sim_prm$uncertainty$prevalence,
              sp,
              "prevalence"
            )
            if (uf != 1) {
              tbl[, mu := mu * uf]
            }

            strata <- setdiff(names(tbl), c("mu"))
            absorb_dt(sp$pop, tbl) # no lookup_dt here as tbl not proper lu_tbl

            setnafill(sp$pop, "c", fill = 0, cols = "mu") # fix for prostate and breast cancer
            sp$pop[, (namprvl) := as.integer(dqrunif(.N) < mu)]
            sp$pop[, mu := NULL]

            # Then select individuals with higher risk to have higher
            # probability to be a prevalent case. I estimate weights based on
            # relevant RF for each disease. Note that RR and sampling weights
            # are equivalent here. The RR are for incident. One would expect
            # prevalent cases to be healthier because of survival of the fittest
            # and because some may have better RF control post diagnosis. For
            # that I will arbitrarily assume that the risk for prevalence is
            # half of that for incidence.

            if (
              length(private$rr) > 0L &&
                any(sp$pop[[namprvl]] > 0L) &&
                !(length(private$rr) == 1L &&
                  paste0(self$name, "_prvl~", self$name) %in% names(private$rr))
            ) {
              # The strata the cases are counted and reallocated in: the
              # prevalence table's keys, plus the pre-scenario decile when a
              # scenario forced dimd (parf_deprivation = "scenario"), so that
              # movers never share -- and draw cases from -- the strata of the
              # simulants they joined. Unchanged when no decile was forced.
              # See init_prvl_alloc_strata(). (mu above stays keyed on the
              # forced dimd: movers get their new decile's prevalence.)
              alloc_strata <- init_prvl_alloc_strata(sp$pop, strata)
              # ncases is the number of prevalent cases expected in each stratum
              tt <- sp$pop[
                get(namprvl) > 0,
                .("ncases" = .N),
                by = eval(alloc_strata)
              ]
              absorb_dt(sp$pop, tt, on = alloc_strata) # no lookup_dt as tt not a lu_tbl
              setnafill(sp$pop, "c", fill = 0, cols = "ncases")

              # Generate unique name using the relevant RR and lags

              # TODO below should apply only to strata with ncases > 0 for efficiency
              self$set_rr(
                sp,
                design_,
                forPARF = TRUE,
                checkNAs = design_$sim_prm$logs
              )

              # Delete rr on self (i.e. for asthma)
              if (paste0(self$name, "_prvl_rr") %in% names(sp$pop)) {
                sp$pop[, (paste0(self$name, "_prvl_rr")) := NULL]
              }

              nam <- grep("_rr$", names(sp$pop), value = TRUE) # necessary because above forPARF = TRUE

              sp$pop[, disease_wt := (Reduce(`*`, .SD)), .SDcols = nam]
              sp$pop[, (nam) := NULL]
              # adjust for prevalent risk half of incident risk to account for reverse causality and survival of the fittest

              sp$pop[, disease_wt := ((disease_wt - 1) * 0.5) + 1]

              # Within each stratum, keep ncases rows by weighted sampling
              # without replacement. One exponential variate per ROW, from a
              # dedicated stream, so that a stratum's selection depends on its
              # own rows only. Same distribution as the per-stratum
              # wrswoR::sample_int_expj() call this replaces, whose single
              # shared stream let a change in any (entrant) stratum re-draw
              # every stratum visited after it -- see select_wrswor_by().
              dqset.seed(.dq_seed_for("set_init_prvl", private$seed, sp$mc, 3L)) # not mc_aggr
              sel <- select_wrswor_by(
                sp$pop,
                by = alloc_strata,
                size = "ncases",
                weight = "disease_wt",
                rexp = dqrexp(nrow(sp$pop))
              )
              sp$pop[, (namprvl) := 0L]
              set(sp$pop, i = sel, j = namprvl, value = 1L)
              sp$pop[, c("ncases", "disease_wt") := NULL]
              rm(sel)
            }

            # set duration
            dqset.seed(.dq_seed_for("set_init_prvl", private$seed, sp$mc, 2L)) # not mc_aggr
            # No base-R draw follows (see the `+ 1L` call above).
            set.seed(private$seed + sp$mc * 10 + 2L)
            # One uniform per ROW, drawn before anything else touches the
            # stream; only the prevalent rows use theirs. Indexing the draws
            # among the prevalent rows alone would hand every later case a
            # different duration whenever one entrant's status changed.
            u_dur <- dqrunif(nrow(sp$pop))
            tbl <- read_parquet_dt(private$filenams$dur)
            col_nam <- setdiff(names(tbl), names(sp$pop))
            tbl[, (namprvl) := 1L]
            lookup_dt(
              sp$pop,
              tbl,
              check_lookup_tbl_validity = design_$sim_prm$logs
            )
            fn <- paste0("q", self$meta$diagnosis$duration_distr_backwards)
            # Plain vectors and set(), no data.table NSE: explicit row numbers
            # (inside j after an i subset with no `by`, .I is 1..(rows
            # selected), which would silently restore the indexing among
            # prevalent rows), and no local name that a column of sp$pop could
            # shadow. set() coerces to the integer column exactly as `:=` does.
            rows <- which(sp$pop[[namprvl]] == 1L)
            if (length(rows) > 0L) {
              prm <- lapply(
                setNames(col_nam, col_nam),
                function(x) sp$pop[[x]][rows]
              )
              set(
                sp$pop,
                i = rows,
                j = namprvl,
                value = 2L + do.call(fn, c(list(p = u_dur[rows]), prm))
              )
              rm(prm)
            }
            sp$pop[, (col_nam) := NULL]
            rm(u_dur, rows)

            if (
              !is.null(self$meta$mortality$cure) &&
                self$meta$mortality$cure > 0L
            ) {
              sp$pop[
                get(namprvl) > self$meta$mortality$cure,
                (namprvl) := self$meta$mortality$cure
              ]
            }

            sp$pop[, (namprvl) := carry_backward_decr(get(namprvl), pid_mrk)] # necessary for c++
          } # End if incidence type not 0 or 1

          # TODO this only makes sense when probability of diagnosis is 1
          namdgns <- paste0(self$name, "_dgns")
          set(sp$pop, NULL, namdgns, 0L)
          # The draw below is one uniform per row (.N inside i is nrow), so it
          # is CRN-safe only from a data-independent stream position. A
          # dedicated stream guarantees that for every incidence type: type 0/1
          # diseases used to continue whatever stream the previous disease had
          # left behind.
          dqRNGkind("pcg64")
          dqset.seed(.dq_seed_for("set_init_prvl", private$seed, sp$mc, 4L)) # not mc_aggr
          sp$pop[
            get(namprvl) > 0 &
              year >= design_$sim_prm$init_year &
              dqrunif(.N) < self$meta$diagnosis$probability,
            (namdgns) := get(namprvl)
          ]

          sp$pop[, (namdgns) := carry_backward_decr(get(namdgns), pid_mrk)]
        }

        invisible(self)
      },

      # set_rr ----
      #' @description Calculate and set relative risks (RR) from exposures for disease incidence.
      #' @param sp A SynthPop object containing the synthetic population.
      #' @param design_ A Design object with the simulation parameters.
      #' @param checkNAs Logical. If `TRUE`, prints the table of NAs before they get
      #'   overwritten with 1. Note that for some exposures, NAs are expected
      #'   for certain levels of exposure (e.g., for active days).
      #' @param forPARF Logical. Set TRUE when applied on the specialized forPARF
      #'   SynthPop (default: FALSE).
      #' @return The invisible self for chaining.

      set_rr = function(
        sp,
        design_ = design,
        checkNAs = design_$sim_prm$logs,
        forPARF = FALSE
      ) {
        # For incd type 1 forPARF = TRUE is meaningless but gen_parf() skips
        # this type so we are good here.

        private$validate_sp_design(sp, design_)

        lapply(private$rr, function(x) {
          # print(x)
          x$xps_to_rr(sp, design_, checkNAs = checkNAs, forPARF = forPARF)
        })

        if (!forPARF && length(private$rr) > 0) {
          sp$store_risks(self$name)
        }

        return(invisible(self))
      },

      # set_incd_prb ----
      #' @description Calculate and set disease incidence probability in a new column in sp$pop.
      #' @param sp A SynthPop object containing the synthetic population.
      #' @param design_ A Design object with the simulation parameters.
      #' @return The invisible self for chaining.
      set_incd_prb = function(sp, design_ = design) {
        private$validate_sp_design(sp, design_)

        if (
          is.numeric(self$meta$incidence$type) &&
            self$meta$incidence$type > 0L
        ) {
          if (private$incd_colnam %in% names(sp$pop)) {
            stop(
              "A column named ",
              private$incd_colnam,
              " already exists in sp$pop. ",
              "Please delete it and run set_incd_prb() afterwards."
            )
          }

          # Cache risks data.table to avoid repeated get_risks() calls
          risks_dt <- sp$get_risks(self$name)
          risks_names <- names(risks_dt)

          # inject uncertainty for incidence (type > 1)
          # Note uncertainty for incd type 0 arises from the diseases that
          # form the type 0 disease. Uncertainty for type 1, is currently
          # influenced by uncertainty of exposure only.
          uf <- private$apply_uncertainty_factor(
            design_$sim_prm$uncertainty$incidence,
            sp,
            "incidence"
          )

          # Get colnames in risk that end with _rr but exclude the influence by
          # diseases
          if (self$meta$incidence$type == 3) {
            # private$rr never NULL here but riskcolnam can be empty if disease
            # only influenced by other diseases but not exposures
            riskcolnam <- grep(
              paste0(
                "^((?!",
                paste(
                  self$meta$incidence$influenced_by_disease_name,
                  collapse = "|"
                ),
                ").)*_rr$"
              ),
              risks_names,
              value = TRUE,
              perl = TRUE
            )
          } else {
            # private$rr may be NULL here but I will cover this case below
            riskcolnam <- grep(
              "_rr$",
              risks_names,
              value = TRUE,
              perl = TRUE
            )
          }

          # Calibration lookup - O(1) instead of O(n) if-chain
          # TODO consider exporting to yaml
          calib <- private$incd_calibration[[self$name]]
          clbtrend <- if (!is.null(calib)) calib$clbtrend else 1
          clbintrc <- if (!is.null(calib)) calib$clbintrc else 1

          if (self$meta$incidence$type == 1L) {
            if (length(riskcolnam) == 1L) {
              thresh <- as.numeric(risks_dt[[riskcolnam]])
            }
            if (
              length(riskcolnam) > 1L &&
                self$meta$incidence$aggregation == "any"
            ) {
              thresh <- as.numeric(risks_dt[,
                do.call(pmax, .SD),
                .SDcols = riskcolnam
              ])
            }
            if (
              length(riskcolnam) > 1L &&
                self$meta$incidence$aggregation == "all"
            ) {
              thresh <- as.numeric(risks_dt[,
                Reduce(`*`, .SD),
                .SDcols = riskcolnam
              ])
            }

            set(sp$pop, NULL, private$incd_colnam, thresh)
          } else if (length(private$rr) > 0L && length(riskcolnam) > 0L) {
            # if incidence$type not 1 and at least 1 associated RF (excludes disease like pain)
            risk_product <-
              risks_dt[, Reduce(`*`, .SD), .SDcols = riskcolnam]

            # Calibrate estimated incidence prbl to init year incidence
            tbl <- self$get_incd(design_$sim_prm$init_year)[between(
              age,
              design_$sim_prm$ageL,
              design_$sim_prm$ageH
            )]
            lookup_dt(
              sp$pop,
              tbl,
              check_lookup_tbl_validity = design_$sim_prm$logs
            )
            sp$pop[,
              rp := private$parf$p0 *
                risks_dt[,
                  Reduce(`*`, .SD),
                  .SDcols = patterns("_rr$")
                ]
            ]
            setnafill(sp$pop, "c", 0, cols = c("rp", "mu"))
            # Above rp includes rr from diseases that risk_product doesn't have
            tbl <- sp$pop[
              year == design_$sim_prm$init_year &
                get(paste0(self$name, "_prvl")) == 0L,
              .(clbfctr = sum(mu) / sum(rp)),
              keyby = .(dimd, sex)
            ] # ,ethnicity, sha

            # NOTE lookup_dt is not safe in the line below because some LA (i.e.
            # Nottingham) do not have all dimd and therefore tbl is not a proper
            # look_up table because it lacks dimd levels
            absorb_dt(sp$pop, tbl)

            sp$pop[
              year >= design_$sim_prm$init_year,
              clbfctr := clbintrc *
                clbfctr *
                (clbtrend^(year - design_$sim_prm$init_year))
            ]

            setnafill(sp$pop, "c", 1, cols = "clbfctr")
            # sp$pop[, clbfctr := 1] # cancels calibration
            # End of calibration

            set(
              sp$pop,
              NULL,
              private$incd_colnam,
              clamp(uf * private$parf$p0 * risk_product * sp$pop$clbfctr)
            )
            # NOTE product above not expected to be equal to incidence because
            # p0 estimated using mean lags and RR, while each mc run samples
            # from their distribution.

            # setnames(sp$pop, "clbfctr", paste0(self$name, "_clbfctr"))
            # sp$pop[, (paste0(self$name, "_risk_product")) := risk_product]
            # sp$pop[, (paste0(self$name, "_p0")) := private$parf$p0]
            sp$pop[, c("mu", "rp", "clbfctr") := NULL]

            if (design_$sim_prm$export_PARF) {
              path <- file.path(design_$sim_prm$output_dir, "parf")
              filenam <- file.path(path, "parf.csv")
              if (!dir.exists(path)) {
                dir.create(path, showWarnings = FALSE, recursive = TRUE)
              }

              parf_dt <-
                cbind(
                  sp$pop[, .(wt_immrtl, age, sex, dimd, ethnicity, sha, year)],
                  "parf" = private$parf$parf
                )[year == design_$sim_prm$init_year]
              parf_dt <-
                parf_dt[
                  !is.na(parf),
                  .(parf = unique(parf), pop_size = sum(wt_immrtl)),
                  keyby = .(age, sex, dimd, ethnicity, sha)
                ]
              parf_dt[, `:=`(disease = self$name, mc = sp$mc)] # not sp$mc_aggr
              # EXAMPLE parf[, weighted.mean(parf, pop_size), keyby = sex]
              fwrite_safe(parf_dt, filenam)
            } # End export PARF
          } else if (length(private$rr) > 0L && length(riskcolnam) == 0L) {
            # if incidence$type not 1 and no associated RF (for disease like pain)
            risk_product <- 1

            # Calibrate estimated incidence prbl to init year incidence
            tbl <- self$get_incd(seq(
              design_$sim_prm$init_year,
              design_$sim_prm$init_year +
                design_$sim_prm$sim_horizon_max
            ))[between(age, design_$sim_prm$ageL, design_$sim_prm$ageH)]
            lookup_dt(
              sp$pop,
              tbl,
              check_lookup_tbl_validity = design_$sim_prm$logs
            )
            # We can only get disease incd for initial year. Other years don't
            # have prevalence of the disease that are influencing the incd

            sp$pop[,
              rp := private$parf$p0 *
                risks_dt[,
                  Reduce(`*`, .SD),
                  .SDcols = patterns("_rr$")
                ]
            ]
            setnafill(sp$pop, "c", 0, cols = c("rp", "mu"))

            ein <- sp$pop[
              year == design_$sim_prm$init_year &
                get(paste0(self$name, "_prvl")) == 0L &
                age >= design_$sim_prm$ageL,
              .(rp, mu, sex, dimd)
            ]
            ein <- ein[,
              .(clbfctr = sum(mu, na.rm = TRUE) / sum(rp, na.rm = TRUE)),
              keyby = .(sex, dimd)
            ] # correction for init year, applies to other ages as well.
            absorb_dt(sp$pop, ein) # not safe for lookup_dt. ein may not be a proper lu_tbl

            # sp$pop[year >= design_$sim_prm$init_year,
            #       summary(clbfctr * (clbtrend^(year - design_$sim_prm$init_year)))]

            sp$pop[
              year >= design_$sim_prm$init_year,
              clbfctr := clbintrc *
                clbfctr *
                (clbtrend^(year - design_$sim_prm$init_year))
            ]

            setnafill(sp$pop, "c", 1, cols = "clbfctr")

            # End of calibration

            set(
              sp$pop,
              NULL,
              private$incd_colnam,
              clamp(uf * private$parf$p0 * risk_product * sp$pop$clbfctr)
            )
            # NOTE product above not expected to be equal to incidence because
            # p0 estimated using mean lags and RR, while each mc run samples
            # from their distribution.

            # setnames(sp$pop, "clbfctr", paste0(self$name, "_clbfctr"))
            # sp$pop[, (paste0(self$name, "_risk_product")) := risk_product]
            # sp$pop[, (paste0(self$name, "_p0")) := private$parf$p0]
            sp$pop[, c("mu", "rp", "clbfctr") := NULL]

            if (design_$sim_prm$export_PARF) {
              path <- file.path(design_$sim_prm$output_dir, "parf")
              filenam <- file.path(path, "parf.csv")
              if (!dir.exists(path)) {
                dir.create(path, showWarnings = FALSE, recursive = TRUE)
              }

              parf_dt <-
                cbind(
                  sp$pop[, .(wt_immrtl, age, sex, dimd, ethnicity, sha, year)],
                  "parf" = private$parf$parf
                )[year == design_$sim_prm$init_year]
              parf_dt <-
                parf_dt[
                  !is.na(parf),
                  .(parf = unique(parf), pop_size = sum(wt_immrtl)),
                  keyby = .(age, sex, dimd, ethnicity, sha)
                ]
              parf_dt[, `:=`(disease = self$name, mc = sp$mc)] # not sp$mc_aggr
              # EXAMPLE parf[, weighted.mean(parf, pop_size), keyby = sex]
              fwrite_safe(parf_dt, filenam)
            } # End export PARF
          } else {
            # End of incident$type not 1 and no associated RF
            # For diseases with no related RF
            tbl <- self$get_incd(seq(
              design_$sim_prm$init_year,
              design_$sim_prm$init_year +
                design_$sim_prm$sim_horizon_max
            ))[between(age, design_$sim_prm$ageL, design_$sim_prm$ageH)]

            lookup_dt(
              sp$pop,
              tbl,
              check_lookup_tbl_validity = design_$sim_prm$logs
            )

            sp$pop[
              year >= design_$sim_prm$init_year,
              clbfctr := clbintrc *
                (clbtrend^(year - design_$sim_prm$init_year))
            ]
            setnafill(sp$pop, "c", 1, cols = "clbfctr")

            sp$pop[, mu := uf * mu * clbfctr]
            setnames(sp$pop, "mu", private$incd_colnam)
            sp$pop[, ("clbfctr") := NULL]
          } # End if no associated RF

          setnafill(sp$pop, "c", 0, cols = private$incd_colnam)
        } # End if incident$type numeric
        invisible(self)
      },

      # set_dgns_prb ----
      #' @description Calculate and set disease diagnosis probability in a new column in sp$pop.
      #' @param sp A SynthPop object containing the synthetic population.
      #' @param design_ A Design object with the simulation parameters.
      #' @return The invisible self for chaining.

      set_dgns_prb = function(sp, design_ = design) {
        if (
          is.numeric(self$meta$diagnosis$type) && self$meta$diagnosis$type > 0L
        ) {
          private$validate_sp_design(sp, design_)

          if (private$dgns_colnam %in% names(sp$pop)) {
            stop(
              "A column named ",
              private$dgns_colnam,
              " already exists in sp$pop. ",
              "Please delete it and run set_dgns_prb() afterwards."
            )
          }

          set(
            sp$pop,
            NULL,
            private$dgns_colnam,
            self$meta$diagnosis$probability
          )
        }

        invisible(self)
      },

      # set_mrtl_prb ----
      #' @description Calculate and set disease case fatality probability when relevant, in a new column in
      #'   sp$pop.
      #' @param sp A SynthPop object containing the synthetic population.
      #' @param design_ A Design object with the simulation parameters.
      #' @return The invisible self for chaining.

      set_mrtl_prb = function(sp, design_ = design) {
        if (is.numeric(self$meta$mortality$type)) {
          private$validate_sp_design(sp, design_)
          if (private$mrtl_colnam2 %in% names(sp$pop)) {
            stop("Column ", private$mrtl_colnam2, " exists already in sp$pop.")
          }

          ftlt <-
            self$get_ftlt(
              seq(
                design_$sim_prm$init_year,
                design_$sim_prm$init_year + design_$sim_prm$sim_horizon_max
              )
            )

          if (!"mu2" %in% names(ftlt)) {
            stop("mu2 need to be present in the ftlt file.")
          }

          # inject uncertainty for mortality
          # Note uncertainty for incd type 0 arises from the diseases that
          # form the type 0 disease. Uncertainty for type 1, is currently
          # influenced by uncertainty of exposure only.
          uf <- private$apply_uncertainty_factor(
            design_$sim_prm$uncertainty$mortality,
            sp,
            "mortality"
          )

          # Deal with mrtl1 if present as it is unaffected by the logic below
          if ("mu1" %in% names(ftlt)) {
            private$mrtl2flag <- TRUE
            nam <- paste0("prb_", self$name, "_mrtl1")
            if (nam %in% names(sp$pop)) {
              stop("Column ", nam, " exists already in sp$pop.")
            }
            setnames(ftlt, "mu1", nam)
            lookup_dt(
              sp$pop,
              ftlt[, .SD, .SDcols = !"mu2"],
              check_lookup_tbl_validity = design_$sim_prm$logs
            )
            setnafill(sp$pop, type = "const", fill = 0, cols = nam)
            sp$pop[, (nam) := uf * get(nam) * mrtl_clbr]
            ftlt[, (nam) := NULL]
          } else {
            private$mrtl2flag <- FALSE
          }

          # if (not apply_RR_to_mrtl2 and not depend on other diseases) or
          # length(private$rr) == 0L
          if (
            (!design_$sim_prm$apply_RR_to_mrtl2 &&
              !self$meta$mortality$type %in% 3:4) ||
              length(private$rr) == 0L
          ) {
            setnames(ftlt, "mu2", private$mrtl_colnam2)
            lookup_dt(
              sp$pop,
              ftlt,
              check_lookup_tbl_validity = design_$sim_prm$logs
            )
          } else {
            # Cache risks data.table to avoid repeated get_risks() calls
            risks_dt <- sp$get_risks(self$name)
            risks_names <- names(risks_dt)

            if (self$meta$mortality$type %in% 3:4) {
              # private$rr never NULL here but riskcolnam can be empty if disease
              # only influenced by other diseases but not exposures
              riskcolnam <- grep(
                paste0(
                  "^((?!",
                  paste(
                    self$meta$mortality$influenced_by_disease_name,
                    collapse = "|"
                  ),
                  ").)*_rr$"
                ),
                risks_names,
                value = TRUE,
                perl = TRUE
              )
            } else {
              # private$rr may be NULL here but I will cover this case
              # below
              riskcolnam <- grep(
                "_rr$",
                risks_names,
                value = TRUE,
                perl = TRUE
              )
            }

            if (length(riskcolnam) > 0) {
              risk_product <-
                risks_dt[,
                  Reduce(`*`, .SD),
                  .SDcols = riskcolnam
                ]
            } else {
              risk_product <- 1
            }

            # Calibrate estimated fatality prbl to init year incidence
            tbl <- self$get_ftlt(design_$sim_prm$init_year)[between(
              age,
              design_$sim_prm$ageL,
              design_$sim_prm$ageH
            )]
            if ("mu1" %in% names(tbl)) {
              tbl[, mu1 := NULL]
            }
            lookup_dt(
              sp$pop,
              tbl,
              check_lookup_tbl_validity = design_$sim_prm$logs
            )
            sp$pop[,
              rp := private$parf$m0 *
                risks_dt[,
                  Reduce(`*`, .SD),
                  .SDcols = patterns("_rr$")
                ]
            ]
            setnafill(sp$pop, "c", 0, cols = c("rp", "mu2"))
            # Above rp includes rr from diseases that risk_product doesn't have

            if (self$name == "nonmodelled") {
              tbl <- sp$pop[
                year == design_$sim_prm$init_year &
                  age >= design_$sim_prm$ageL,
                .(clbfctr = sum(mu2) / sum(rp)),
                keyby = .(sex, dimd)
              ]
            } else {
              tbl <- sp$pop[
                year == design_$sim_prm$init_year &
                  get(paste0(self$name, "_prvl")) > 0L &
                  age >= design_$sim_prm$ageL,
                .(clbfctr = sum(mu2) / sum(rp)),
                keyby = .(sex, dimd)
              ]
            }
            # NOTE the above excludes incident cases. Not appropriate when
            # private$mrtl2flag == FALSE
            absorb_dt(sp$pop, tbl) # No lookup_dt as tbl for prostate and breast ca not proper lu_tbls
            setnafill(sp$pop, "c", 1, cols = "clbfctr")
            # ONS calibration was calculated with this in place. Do not remove
            # or change unless you plan to redo the calibration
            # set(sp$pop, NULL, "clbfctr", 1)

            clbons <- 1.45 # 1.5
            # Mortality calibration lookup - O(1) instead of O(n) if-chain
            mrtl_calib <- private$mrtl_calibration[[self$name]]
            clbtrend <- if (!is.null(mrtl_calib)) mrtl_calib$clbtrend else 1
            clbintrc <- if (!is.null(mrtl_calib)) mrtl_calib$clbintrc else 1
            sp$pop[
              year >= design_$sim_prm$init_year,
              clbfctr := clbfctr *
                clbintrc *
                clbons *
                mrtl_clbr * # mrtl_clbr from  read_fst("./inputs/mortality/mrtl_clb.fst", as.data.table = TRUE)
                (clbtrend^(year - design_$sim_prm$init_year))
            ]
            # End of calibration

            # sp$pop$clbfctr <- 1 # cancels calibration
            set(
              sp$pop,
              NULL,
              private$mrtl_colnam2,
              clamp(uf * private$parf$m0 * risk_product * sp$pop$clbfctr)
            )

            # setnames(sp$pop, "clbfctr", paste0(self$name, "_clbfctr_mrtl"))
            # sp$pop[, (paste0(self$name, "_risk_product_mrtl")) := risk_product]
            # sp$pop[, (paste0(self$name, "_m0")) := private$parf$m0]
            sp$pop[, c("mu2", "rp", "clbfctr") := NULL]
          }

          setnafill(
            sp$pop,
            type = "const",
            fill = 0,
            cols = private$mrtl_colnam2
          )
        } # End numeric mortality type

        invisible(self)
      },

      # calibrate_incd_prb ----
      #' @description Calibrates baseline incidence probability (p0) to account for additional trends in incidence over time.
      #' @param sp A SynthPop object containing the synthetic population.
      #' @param design_ A Design object with the simulation parameters.
      #' @return The invisible self for chaining.
      calibrate_incd_prb = function(sp, design_ = design) {
        # NOTE still problematic

        if (!inherits(design_, "Design")) {
          stop("Argument design_ needs to be a Design object.")
        }
        if (!inherits(sp, "SynthPop")) {
          stop("Argument sp needs to be a SynthPop object.")
        }

        # Cache risks data.table to avoid repeated get_risks() calls
        risks_dt <- sp$get_risks(self$name)

        if (
          is.numeric(self$meta$incidence$type) &&
            self$meta$incidence$type > 1L &&
            !is.null(risks_dt)
        ) {
          # reassign RR after 1st simulation to account for disease prevalence
          self$set_rr(sp, design_, checkNAs = FALSE, forPARF = FALSE)
          # Re-fetch after set_rr may have updated it
          risks_dt <- sp$get_risks(self$name)

          risk_product <-
            risks_dt[,
              Reduce(`*`, .SD),
              .SDcols = patterns("_rr$")
            ]

          # Calibrate estimated incidence prbl to init year incidence
          tbl <- self$get_incd(seq(
            design_$sim_prm$init_year,
            design_$sim_prm$init_year +
              design_$sim_prm$sim_horizon_max
          ))[between(age, design_$sim_prm$ageL, design_$sim_prm$ageH)]
          lookup_dt(
            sp$pop,
            tbl,
            check_lookup_tbl_validity = design_$sim_prm$logs
          )
          sp$pop[, `:=`(p0 = private$parf$p0, rr = risk_product)]
          sp$pop[, mu_trend := mu / shift_bypid(mu, 1L, pid)]
          sp$pop[, rr_trend := rr / shift_bypid(rr, 1L, pid)]
          setnafill(sp$pop, "c", 1, cols = c("mu_trend", "rr_trend"))
          sp$pop[, clbfctr := mu_trend / rr_trend]
          # sp$pop[, clbfctr := cumprod(clbfctr), by = pid]
          private$parf[, p0 := p0 * sp$pop$clbfctr]

          sp$pop[,
            c(
              "mu",
              "rr",
              "p0",
              "mu_trend",
              "rr_trend",
              "clbfctr",
              private$incd_colnam
            ) := NULL
          ]

          self$set_incd_prb(sp, design_)
        } # End if incident$type numeric
        invisible(self)
      },

      # del_parf_file ----
      #' @description Deletes the PARF file (partitioned parquet directory) from disk.
      #' @param invert If TRUE, deletes all other disease-relevant PARF directories
      #'   except the one associated with current settings.
      #' @return The invisible self for chaining.

      del_parf_file = function(invert = FALSE) {
        stopifnot(is.logical(invert))

        if (invert) {
          # Only THIS disease's caches: `PARF_<name>_<32 hex digits>`. The
          # anchored hash keeps a disease whose name extends this one with an
          # underscore (e.g. "lung" vs "lung_ca") out of the match; the
          # earlier "^PARF_<name>_" prefix would have deleted its caches.
          own <- paste0("^PARF_", self$name, "_[0-9a-f]{32}")

          # Find all PARF directories for this disease
          parf_dirs <- list.dirs(
            private$parf_dir,
            full.names = TRUE,
            recursive = FALSE
          )
          # Filter to only PARF directories for this disease
          parf_dirs <- parf_dirs[grepl(paste0(own, "$"), basename(parf_dirs))]
          # Exclude current parf directory
          parf_dirs <- setdiff(parf_dirs, private$parf_filenam)

          # Remove old directories. The intermediate .qs files are kept on
          # purpose: a design whose directory another design evicted rebuilds
          # it cheaply from its own .qs instead of redrawing (deleting them
          # made two designs run in turn regenerate everything every time).
          # del_parfs() clears them all.
          for (d in parf_dirs) {
            if (dir.exists(d)) {
              unlink(d, recursive = TRUE)
            }
          }
        } else {
          # Delete current parf directory
          if (dir.exists(private$parf_filenam)) {
            unlink(private$parf_filenam, recursive = TRUE)
          }
        }

        invisible(self)
      },

      # get_incd ----
      #' @description Get disease incident probability.
      #' @param year_ A vector of years to return. All if missing.
      #' @return A data.table with disease incident probabilities unless
      #'   incidence type: Universal when it returns data.table(NULL).
      get_incd = function(year_) {
        if (
          !is.null(private$filenams$incd) && dir.exists(private$filenams$incd)
        ) {

          if (missing(year_)) {
          out <- read_parquet_dt(private$filenams$incd)
          } else {
            out <- read_parquet_dt(private$filenams$incd,
                     filter = arrow_in("year", year_))
          }

        } else {
          message("Incidence type: ", self$meta$incidence$type)
          out <- data.table(NULL)
        }
        return(out)
      },

      # get_dur ----
      #' @description Get disease duration distribution parameters.
      #' @return A data.table with duration distribution parameters. unless
      #'   incidence type: Universal when it returns data.table(NULL).
      get_dur = function() {
        if (!is.null(private$filenams$dur)) {
          out <- read_parquet_dt(private$filenams$dur)
        } else {
          message("Incidence type: ", self$meta$incidence$type)
          out <- data.table(NULL)
        }
        return(out)
      },

      # get_prvl ----
      #' @description Get disease prevalent probability.
      #' @param year_ A vector of years to return. All if missing.
      #' @return A data.table with disease prevalent probabilities unless
      #'   incidence type: Universal when it returns data.table(NULL).
      get_prvl = function(year_) {
        if (
          !is.null(private$filenams$prvl) && file.exists(private$filenams$prvl)
        ) {
          if (missing(year_)) {
            out <- read_parquet_dt(private$filenams$prvl)
          } else {
            out <- read_parquet_dt(private$filenams$prvl, filter = arrow_in("year", year_))
          }
        } else {
          message("Incidence type: ", self$meta$incidence$type)
          out <- data.table(NULL)
        }
        return(out)
      },

      # get_ftlt ----
      #' @description Get disease case fatality probability data from file.
      #' @param year_ Integer vector. Years to return. If missing, returns all years.
      #' @return A data.table with disease case fatality probabilities, or data.table(NULL)
      #'   for non-fatal diseases.
      get_ftlt = function(year_) {
        if (
          !is.null(private$filenams$ftlt) && file.exists(private$filenams$ftlt)
        ) {
          if (missing(year_)) {
            out <- read_parquet_dt(private$filenams$ftlt)
          } else {
            out <- read_parquet_dt(private$filenams$ftlt, filter = arrow_in("year", year_))
          }
        } else {
          message("Mortality type: ", self$meta$mortality$type)
          out <- data.table(NULL)
        }
        return(out)
      },

      # get_seed ----
      #' @description Get random number generator seed for this disease.
      #' @return Integer. A seed for the RNG produced by hashing the disease name.
      get_seed = function() {
        private$seed
      },

      # get_rr ----
      #' @description Get the list of rr for all relevant exposures.
      #' @return A list of exposure objects.
      get_rr = function() {
        private$rr
      },

      # del_stochastic_effect ----
      #' @description Deletes the stochastic effect files and indices from disk
      #'   for all relevant RR.
      #' @return The invisible self for chaining.
      del_stochastic_effect = function() {
        lapply(private$rr, function(x) x$del_stochastic_effect)
        invisible(self)
      },

      # get_parf ----
      #' @description Get the PARF by age/sex/dimd/ethnicity/sha.
      #' @param what Columns to return (p0, m0, or parf)
      #' @return A data.table with PARF.
      get_parf = function(what) {
        if (sum(dim(private$parf)) > 0L && !missing(what)) {
          private$parf[, ..what]
        } else {
          private$parf
        }
      },

      # get_parf_filename ----
      #' @description Get the PARF filename.
      #' @return A data.table with PARF.
      get_parf_filename = function() {
        private$parf_filenam
      },

      # harmonise_epi_tables ----
      #' @description Harmonises classes and levels between the synthetic
      #'   population and the incidence/prevalence/fatality tables. It saves the
      #'   harmonised table to disk, overwriting the existing one.
      #' @param sp A synthetic population.
      #' @return The invisible self for chaining.

      harmonise_epi_tables = function(sp) {
        if (!inherits(sp, "SynthPop")) {
          stop("Argument sp needs to be a SynthPop object.")
        }

        # TODO add logic to track file changes

        for (i in seq_along(private$filenams)) {
          print(private$filenams[[i]])
          tbl <- read_parquet_dt(private$filenams[[i]])
          val <- setdiff(names(tbl), names(sp$pop))
          com <- sort(intersect(names(tbl), names(sp$pop)))
          # Ensure year is always the first key if present
          com <- com[order(match(com, "year"))]

          # TODO add a property on yaml to recognise diseases apply to only one sex
          if (!"sex" %in% names(tbl) || uniqueN(tbl$sex) == 1L) {
            tbl2 <- copy(tbl)
            if (self$name == "breast_ca") {
              tbl[, sex := factor("women", levels = c("men", "women"))]
              tbl2[, sex := factor("men", levels = c("men", "women"))]
            }

            if (self$name == "prostate_ca") {
              tbl[, sex := factor("men", levels = c("men", "women"))]
              tbl2[, sex := factor("women", levels = c("men", "women"))]
            }

            for (j in val) {
              set(tbl2, NULL, j, 0)
            }

            if (!"sex" %in% com) {
              com <- c(com, "sex")
            }
            tbl <- rbind(tbl, tbl2)
          }

          for (j in com) {
            if (
              inherits(sp$pop[[j]], "integer") &&
                !inherits(tbl[[j]], "integer")
            ) {
              tbl[, (j) := as.integer(get(j))]
            }
            if (
              inherits(sp$pop[[j]], "numeric") &&
                !inherits(tbl[[j]], "numeric")
            ) {
              tbl[, (j) := as.numeric(get(j))]
            }
            if (
              inherits(sp$pop[[j]], "character") &&
                !inherits(tbl[[j]], "character")
            ) {
              tbl[, (j) := as.character(get(j))]
            }
            if (inherits(sp$pop[[j]], "factor")) {
              # irrespective of class(j) to make sure that levels are the same
              # and in the right order.
              if (
                j == "dimd" &&
                  levels(tbl[[j]])[1] != "1 most deprived"
              ) {
                tbl[,
                  (j) := factor(
                    get(j),
                    levels = as.character(10:1),
                    labels = levels(sp$pop[[j]])
                  )
                ]
              } else {
                tbl[, (j) := factor(get(j), levels = levels(sp$pop[[j]]))]
              }
            }
          }

          if (
            grepl("_ftlt$", private$filenams[[i]]) &&
              "mu" %in% names(tbl)
          ) {
            setnames(tbl, "mu", "mu2")
          }
          if (self$name %in% c("breast_ca", "prostate_ca") && anyNA(tbl)) {
            setnafill(tbl, "c", fill = 0, cols = val)
          }

          # if (!self$name %in% c("breast_ca", "prostate_ca") &&  anyNA(tbl))
          if (anyNA(tbl)) {
            stop("NAs in ", private$filenams[[i]])
          }

          setkeyv(tbl, com)

          is_valid_lookup_tbl(tbl, com) # stops if not

          if (
            !identical(
              read_parquet_dt(private$filenams[[i]]),
              tbl
            )
          ) {
            write_dataset(tbl, private$filenams[[i]], partitioning = "year")
          }
        } # End loop over relevant files
      },

      # to_cpp ----
      #' @description Returns a list to pass to the C++ side for Chris' parser.
      #' @param sp A synthetic population.
      #' @param design_ A design object with the simulation parameters.
      #' @param scenario_name A string with the scenario name. Currently is only
      #'   used when kismet == FALSE to generate new seeds for each scenario.
      #' @param scenario_suffix the suffix to identify columns from different
      #'   scenarios.
      #' @return A list.

      to_cpp = function(
        sp,
        design_ = design,
        scenario_name,
        scenario_suffix = ""
      ) {
        private$validate_sp_design(sp, design_)

        out <- list()
        out <-
          list(
            "incidence" = NULL,
            "diagnosis" = NULL,
            "mortality" = NULL,
            "seed" = ifelse(
              design_$sim_prm$kismet, # if Kismet
              private$seed, # then seed the same for all scenarios
              abs(digest2int(
                # else new seed for each scenario
                paste0(self$name, scenario_name),
                seed = 230565490L
              ))
            )
          )

        out[["incidence"]] <- list(
          "type" = fifelse(
            is.numeric(self$meta$incidence$type),
            paste0("Type", self$meta$incidence$type),
            as.character(self$meta$incidence$type)
          ),
          "prevalence" = paste0(self$name, "_prvl", scenario_suffix),
          "probability" = paste0(private$incd_colnam, scenario_suffix),
          "can_recur" = self$meta$incidence$can_recur
        )
        if (is.null(out$incidence$can_recur)) {
          out$incidence <- within(out$incidence, rm("can_recur"))
        }
        if (out$incidence$type == "Universal") {
          out$incidence <- within(
            out$incidence,
            rm("prevalence", "probability")
          )
        }
        if (out$incidence$type == "Type0") {
          out$incidence <- within(out$incidence, rm("probability"))
        }

        # TODO resolve influenced by disease automatically from
        # paste0(names(design_$sim_prm$diseases), "_prvl") %in% private$rr

        if (self$meta$incidence$type == 0L) {
          influenced_by_incd <- list()

          for (i in self$meta$incidence$influenced_by_disease_name) {
            influenced_by_incd[[paste0(i, "_prvl")]] <- list("lag" = 0L)
          } # end for loop over influenced_by_disease_name
          out[["incidence"]][["influenced_by"]] <- influenced_by_incd
        } # end if incidence type 0

        if (self$meta$incidence$type == 3L) {
          influenced_by_incd <- list()

          for (i in self$meta$incidence$influenced_by_disease_name) {
            influenced_by_incd[[paste0(i, "_prvl")]] <-
              list(
                "multiplier" = paste0(self$name, "_incd_", i, "_prvl_mltp"),
                "lag" = private$rr[[paste0(
                  i,
                  "_prvl",
                  "~",
                  self$name
                )]]$get_lag(fifelse(design_$sim_prm$stochastic, sp$mc_aggr, 0L))
              )
          } # end for loop over influenced_by_disease_name
          out[["incidence"]][["influenced_by"]] <- influenced_by_incd
        } # end if incidence type 3

        if (!is.null(self$meta$diagnosis$type)) {
          out[["diagnosis"]] <- list(
            "type" = fifelse(
              is.numeric(self$meta$diagnosis$type),
              paste0("Type", self$meta$diagnosis$type),
              as.character(self$meta$diagnosis$type)
            ),
            "diagnosed" = paste0(self$name, "_dgns", scenario_suffix),
            "probability" = paste0(
              private$dgns_colnam,
              scenario_suffix
            ),
            "mm_wt" = self$meta$diagnosis$mm_wt
          )

          if (!is.null(self$meta$diagnosis$duration_distr_forwards)) {
            out[["diagnosis"]][["duration_distr_forwards"]] <-
              read_yaml(self$meta$diagnosis$duration_distr_forwards)
          }

          if (self$meta$diagnosis$type == 0L) {
            influenced_by_dgns <- list()

            for (i in self$meta$incidence$influenced_by_disease_name) {
              influenced_by_dgns[[paste0(i, "_dgns")]] <- list("lag" = 0L)
            } # end for loop over influenced_by_disease_name

            out[["diagnosis"]][["influenced_by"]] <- influenced_by_dgns

            out$diagnosis <- within(out$diagnosis, rm("probability"))
          }
        } else {
          out <- within(out, rm("diagnosis"))
        }

        if (!is.null(self$meta$mortality$type)) {
          out[["mortality"]] <- list(
            "type" = fifelse(
              is.numeric(self$meta$mortality$type),
              paste0("Type", self$meta$mortality$type),
              as.character(self$meta$mortality$type)
            ),
            "probability" = paste0(
              "prb_",
              self$name,
              "_mrtl2",
              scenario_suffix
            ),
            "code" = self$meta$mortality$code
          )

          if (!is.null(self$meta$mortality$cure)) {
            out[["mortality"]][["cure"]] <- self$meta$mortality$cure
          }

          if (private$mrtl2flag) {
            out[["mortality"]][["probability1styear"]] <-
              paste0("prb_", self$name, "_mrtl1", scenario_suffix)
          }

          if (self$meta$mortality$type %in% 3:4) {
            influenced_by_mrtl <- list()
            for (i in self$meta$mortality$influenced_by_disease_name) {
              influenced_by_mrtl[[paste0(i, "_prvl")]] <-
                list(
                  "multiplier" = paste0(self$name, "_mrtl_", i, "_prvl_mltp"),
                  "lag" = private$rr[[paste0(
                    i,
                    "_prvl",
                    "~",
                    self$name
                  )]]$get_lag(fifelse(
                    design_$sim_prm$stochastic,
                    sp$mc_aggr,
                    0L
                  ))
                )
            } # end for loop over influenced_by_disease_name
            out[["mortality"]][["influenced_by"]] <-
              influenced_by_mrtl
          } # end if mortality type 3
        } else {
          # end of not null mortality
          out <- within(out, rm("mortality"))
        } # end of null mortality
        out
      },

      # print ----
      #' @description Print the simulation parameters.
      #' @return The invisible self for chaining.
      print = function() {
        print(paste0("Disease name:       ", self$name))
        print(paste0("Meta incidence:     ", self$meta$incidence))
        print(paste0("Meta diagnosis:     ", self$meta$diagnosis))
        print(paste0("Meta mortality:     ", self$meta$mortality))
        print(paste0("Notes:              ", self$notes))

        invisible(self)
      }
    ), # end of public

    # private ------------------------------------------------------------------
    private = list(
      seed = NA_integer_,
      filenams = list(),
      mrtl2flag = FALSE, # TRUE if separate mortality for 1st year of disease is present
      incd_colnam = NA,
      dgns_colnam = NA,
      mrtl_colnam2 = NA,
      chksum = NA,
      parf_dir = NA_character_,
      # The model's root, from design_$get_root_dir() (see initialize()).
      root_dir = NULL,
      parf_filenam = NA_character_,
      sDiseaseBurdenDirPath = NA,
      parf = data.table(NULL),
      rr = list(), # holds the list of relevant RR

      # Calibration lookup tables for O(1) access instead of O(n) if-chain
      # Incidence calibration: list(clbtrend, clbintrc)
      incd_calibration = list(
        af          = list(clbtrend = 1.01,  clbintrc = 1.0),
        alcpr       = list(clbtrend = 1,     clbintrc = 1),
        andep       = list(clbtrend = 1,     clbintrc = 1.2),
        asthma      = list(clbtrend = 1.01,  clbintrc = 1),
        breast_ca   = list(clbtrend = 1.0,   clbintrc = 1),
        chd         = list(clbtrend = 1.0,   clbintrc = 0.97),
        ckd         = list(clbtrend = 1.002, clbintrc = 1.0),
        constipation = list(clbtrend = 1,    clbintrc = 1),
        copd        = list(clbtrend = 1.0,   clbintrc = 1),
        ctd         = list(clbtrend = 0.999, clbintrc = 0.9),
        dementia    = list(clbtrend = 1,     clbintrc = 1),
        helo        = list(clbtrend = 1.0,   clbintrc = 0.95),
        hf          = list(clbtrend = 1.01,  clbintrc = 1),
        ibs         = list(clbtrend = 0.99,  clbintrc = 1),
        lung_ca     = list(clbtrend = 1.005, clbintrc = 1.1),
        other_ca    = list(clbtrend = 0.999, clbintrc = 0.98),
        prostate_ca = list(clbtrend = 1.002, clbintrc = 1),
        psychosis   = list(clbtrend = 1,     clbintrc = 0.92),
        pain        = list(clbtrend = 1,     clbintrc = 0.9),
        ra          = list(clbtrend = 1,     clbintrc = 0.95),
        stroke      = list(clbtrend = 1.005, clbintrc = 0.99),
        t1dm        = list(clbtrend = 1,     clbintrc = 1),
        t2dm        = list(clbtrend = 1,     clbintrc = 1.05)
      ),

      # Mortality calibration: list(clbtrend, clbintrc)
      mrtl_calibration = list(
        lung_ca     = list(clbtrend = 1, clbintrc = 0.8),
        prostate_ca = list(clbtrend = 1, clbintrc = 1.1),
        t1dm        = list(clbtrend = 1, clbintrc = 1.1),
        nonmodelled = list(clbtrend = 1, clbintrc = 1)
      ),

      # Registry Management Methods ----
      # Uses parf_generation_record.csv for tracking PARF
      # generation state (replaces fileversion.csv entries).

      # Get or create the PARF generation record
      # @return data.table: snapshot_key, source_file,
      #   source_hash
      get_generation_record = function() {
        rec_path <- private$get_generation_record_path()
        if (!file.exists(rec_path)) {
          rec <- data.table(
            snapshot_key = character(0),
            source_file = character(0),
            source_hash = character(0)
          )
          dir.create(
            dirname(rec_path),
            showWarnings = FALSE, recursive = TRUE
          )
          fwrite(rec, rec_path)
          return(rec)
        }
        rec <- fread(rec_path)
        # Backward compat: migrate from old column names
        if (
          "file_path" %in% names(rec) &&
            !"snapshot_key" %in% names(rec)
        ) {
          setnames(rec, "file_path", "snapshot_key")
        }
        if (
          "checksum" %in% names(rec) &&
            !"source_hash" %in% names(rec)
        ) {
          setnames(rec, "checksum", "source_hash")
        }
        # Migrate absolute paths to relative
        # (handles prefixes from any user/machine;
        # source_file is semicolon-separated)
        if (
          "source_file" %in% names(rec) &&
            nrow(rec) > 0
        ) {
          rec[, source_file := gsub(
            "[^;]*/(?=inputs/)", "", source_file,
            perl = TRUE
          )]
        }
        rec
      },

      # Path to the PARF generation record
      get_generation_record_path = function() {
        # Anchored on the construction-time root, like parf_dir (it used to
        # call getwd() here, so from another folder the record looked
        # missing and del_parf_file() deleted the real cache).
        file.path(
          private$root_or_wd(), "simulation",
          "parf_generation_record.csv"
        )
      },

      # The construction-time root, or getwd() for an object built without
      # one (keeps hand-built test doubles working).
      root_or_wd = function() {
        r <- private$root_dir
        if (is.null(r) || !length(r) || is.na(r)) getwd() else r
      },

      # Convert absolute path to relative (to the model's root, which equals
      # getwd() whenever the working directory is unchanged) for portability
      # across users/machines. Already-relative paths pass through unchanged.
      to_rel_path = function(path) {
        .rel_to_root(path, private$root_or_wd())
      },

      # Get source files for disease snapshot
      # @param bParfSnapshot Logical. If TRUE, only
      #   PARF-related files (incd/ftlt + RR files).
      # @return character vector of source file paths
      get_disease_source_files = function(bParfSnapshot) {
        if (bParfSnapshot) {
          sSourceFilesPattern <- paste0(
            "^", self$name, "_incd|^",
            self$name, "_ftlt"
          )
        } else {
          sSourceFilesPattern <- self$name
        }

        all_files <- list.files(
          private$sDiseaseBurdenDirPath,
          pattern = sSourceFilesPattern,
          full.names = TRUE,
          recursive = TRUE
        )

        source_files_list <- lapply(all_files, function(f) {
          if (dir.exists(f)) {
            list.files(
              f, full.names = TRUE, recursive = TRUE
            )
          } else {
            f
          }
        })
        source_files <- do.call(c, source_files_list)

        if (bParfSnapshot && length(private$rr) > 0) {
          rr_files <- vapply(
            private$rr,
            function(x) x$get_rr_file_path(),
            character(1)
          )
          rr_files <- rr_files[file.exists(rr_files)]
          source_files <- c(source_files, rr_files)
        }

        source_files
      },

      # Compute checksum for a set of source files
      # @param source_files character vector of file paths
      # @return character checksum (MD5 of combined hashes)
      compute_source_checksum = function(source_files) {
        if (length(source_files) == 0) return("")

        source_files <- sort(source_files)

        file_checksums <- vapply(
          source_files, function(f) {
            if (file.exists(f)) {
              digest(file = f, algo = "md5")
            } else {
              ""
            }
          }, character(1)
        )

        digest(
          paste(file_checksums, collapse = ""),
          algo = "md5"
        )
      },

      # Get record key for this disease snapshot
      # @param bParfSnapshot Logical.
      # @return character key
      get_snapshot_registry_key = function(bParfSnapshot) {
        paste0(
          "disease_snapshot:",
          self$name,
          if (bParfSnapshot) ":parf" else ""
        )
      },

      # Check if current disease snapshot is valid
      # @param bParfSnapshot Logical.
      # @return logical
      check_disease_registry_valid = function(
        bParfSnapshot
      ) {
        rec <- private$get_generation_record()
        rec_key <- private$get_snapshot_registry_key(
          bParfSnapshot
        )

        entry <- rec[snapshot_key == rec_key]

        if (nrow(entry) == 0) {
          return(FALSE)
        }

        if (bParfSnapshot) {
          current_hash <- private$chksum
        } else {
          source_files <- private$get_disease_source_files(
            bParfSnapshot
          )
          current_hash <- private$compute_source_checksum(
            source_files
          )
        }

        identical(entry$source_hash[1], current_hash)
      },

      # Update generation record after PARF creation
      # @param bParfSnapshot Logical.
      update_disease_registry = function(bParfSnapshot) {
        rec_path <- private$get_generation_record_path()
        rec <- private$get_generation_record()
        rec_key <- private$get_snapshot_registry_key(
          bParfSnapshot
        )

        rec <- rec[snapshot_key != rec_key]

        if (bParfSnapshot) {
          source_files <- private$get_disease_source_files(
            bParfSnapshot
          )
          current_hash <- private$chksum
        } else {
          source_files <- private$get_disease_source_files(
            bParfSnapshot
          )
          current_hash <- private$compute_source_checksum(
            source_files
          )
        }

        new_entry <- data.table(
          snapshot_key = rec_key,
          source_file = paste(
            private$to_rel_path(source_files), collapse = ";"
          ),
          source_hash = current_hash
        )
        rec <- rbindlist(list(rec, new_entry))

        fwrite(rec, rec_path)
        invisible(NULL)
      },

      # Remove disease from generation record
      # @param bParfSnapshot Logical.
      remove_disease_from_registry = function(
        bParfSnapshot
      ) {
        rec_path <- private$get_generation_record_path()
        if (!file.exists(rec_path)) {
          return(invisible(NULL))
        }

        rec <- private$get_generation_record()
        rec_key <- private$get_snapshot_registry_key(
          bParfSnapshot
        )
        rec <- rec[snapshot_key != rec_key]
        fwrite(rec, rec_path)
        invisible(NULL)
      },

      # deep_clone ----
      # Special deep copy for data.table. Use POP$clone(deep = TRUE) to
      # dispatch. Otherwise a reference is created
      # @param name Character, the name of the object.
      # @param value The object to be cloned.
      #
      # @return A deep clone of the input object.
      #
      # @description
      # The `deep_clone` function is designed to create a duplicate of an object, taking into account the special characteristics of certain object types. If the input object is of class "data.table," the function uses the `copy` function from the data.table package to perform a deep copy. For objects of class "R6," the function utilizes the `clone` method to ensure a proper duplication. For other object types, a shallow copy is returned.
      #
      deep_clone = function(name, value) {
        if ("data.table" %in% class(value)) {
          data.table::copy(value)
        } else if ("R6" %in% class(value)) {
          value$clone()
        } else {
          # For everything else, just return it. This results in a shallow
          # copy of s3.
          value
        }
      },

      # get_xps_dependency_tree ----
      # helper function to get the tree of dependencies to exposures
      # x is a disease name string i.e. x = "other_ca"
      # diseases_ is a list of disease objects
      # TODO test that if (!i %in% out$ds)) allows interdependency (i.e. chd
      # causes t2dm and t2dm causes chd). Current approach will lead to an
      # infinite loop
      # @param x Character, the name of the disease for which the dependency tree is generated. Defaults to the name of the calling object.
      # @param dssl List, disease specification list.
      #
      # @return A data.table representing the dependency tree, including exposure columns, lag periods, and associated diseases.
      #
      # @description
      # The `get_xps_dependency_tree` function traverses the disease specification list of an exposure model to construct a dependency tree for a given disease. The tree includes information about the related diseases, their lag periods, and the specific exposure columns influenced by each disease. The result is returned as a data.table.
      #
      get_xps_dependency_tree = function(x = self$name, dssl = diseases_) {
        rr_list <- dssl[[x]]$get_rr()
        if (length(rr_list) == 0L) {
          out <- data.table(
            xpscol = character(),
            lag = integer(),
            ds = character()
          )
          return(out)
        }
        out <- data.table(
          xpscol = vapply(rr_list, `[[`, "name", FUN.VALUE = character(1)),
          lag = vapply(rr_list, `[[`, "lag", FUN.VALUE = integer(1)),
          ds = x
        )
        allds <-
          unique(
            c(
              dssl[[x]]$meta$incidence$influenced_by_disease_name,
              dssl[[x]]$meta$mortality$influenced_by_disease_name
            )
          )
        if (!is.null(allds)) {
          for (i in allds) {
            if (!i %in% out$ds) {
              out <- unique(rbind(
                out,
                private$get_xps_dependency_tree(i, dssl)
              ))
            }
          }
        }
        return(out)
      },

      # gen_sp_forPARF ----
      # @param mc_ Integer. The Monte Carlo iteration index.
      # @param ff data.table. The input data.table containing individual-level strata information.
      # @param design_ Design object. The design parameters for the simulation.
      # @param diseases_ List. The disease specification list containing Disease objects.
      #
      # @return A data.table containing starting points for the PARF model with generated exposure values.
      #
      # @description
      # The `gen_sp_forPARF` function generates starting points for the
      # Population Attributable Risk Fraction (PARF) model. It incorporates
      # exposure data, correlation matrices, and other parameters to create
      # initial conditions for the simulation. The function uses various
      # exposure tables, distribution functions, and dependency trees to
      # generate exposure levels for different risk factors. The resulting
      # data.table includes initial conditions for variables such as active
      # days, MET, fruit consumption, vegetable consumption, smoking status,
      # BMI, blood pressure, cholesterol levels, statin medication, and blood
      # pressure medication.
      #
      gen_sp_forPARF = function(mc_, ff, design_, diseases_) {
        # Staggered worker startup to reduce memory pressure during parallel runs.
        # Only apply to the first batch of workers (iterations 1 to clusternumber).
        # After the first batch, workers finish at different times and naturally
        # pick up new iterations in a staggered manner.
        n_cores <- design_$sim_prm$clusternumber
        if (n_cores > 1L && mc_ <= n_cores) {
          stagger_delay_sec <- 2L  # seconds between worker startups
          worker_position <- mc_ - 1L
          if (worker_position > 0L) {
            Sys.sleep(worker_position * stagger_delay_sec)
          }
        }

        dqRNGkind("pcg64")
        set.seed(private$seed + mc_)
        # mc_ goes in the SEED, never in pcg64's stream: dqset.seed(seed, mc_)
        # correlated the PARF pseudo-population's batches with each other.
        # See .dq_seed_for() in aux_functions.R.
        dqset.seed(.dq_seed_for("gen_sp_forPARF", private$seed, mc_))

        cm_mean <- as.matrix(
          read_parquet_dt("./inputs/exposure_distributions/exposure_corr_mean/part-0.parquet",),
          rownames = "rn"
        )

        r <-
          which(
            rownames(cm_mean) %in%
              c(
                "education_r",
                "income_r",
                "bp_med_r",
                "af_r",
                "famcvd_r",
                "ckd_r",
                "dm_r",
                "dm_dgn_r"
              )
          )

        # Subset the correlation matrix
        cm_subset <- cm_mean[-r, -r]
        
        # Ensure the subsetted matrix is positive definite
        # Removing rows/columns can break positive definiteness
        if (min(eigen(cm_subset, only.values = TRUE)$values) < 0) {
          cm_subset <- as.matrix(Matrix::nearPD(cm_subset, corr = TRUE)$mat)
        }
        
        rank_mtx <- generate_corr_unifs(nrow(ff), cm_subset)

        # Restrict the range of some RNs to avoid unrealistic exposures
        # This scaling does not affect correlations
        # /0.999 because I multiplied all the columns below
        # rank_mtx <- rank_mtx * 0.999
        # rank_mtx[, "frtpor_r"] <- rank_mtx[, "frtpor_r"] * 0.99 / 0.999
        # rank_mtx[, "vegpor_r"] <- rank_mtx[, "vegpor_r"] * 0.93 / 0.999
        # rank_mtx[, "smok_cig_ex_r"] <-
        #   rank_mtx[, "smok_cig_ex_r"] * 0.99 / 0.999
        # rank_mtx[, "totalwu_r"] <- rank_mtx[, "totalwu_r"] * 0.99 / 0.999
        # rank_mtx[, "smok_quit_yrs_r"] <-
        #   rank_mtx[, "smok_quit_yrs_r"] * 0.99 / 0.999
        # rank_mtx[, "smok_dur_ex_r"] <-
        #   rank_mtx[, "smok_dur_ex_r"] * 0.99 / 0.999
        # rank_mtx[, "smok_dur_curr_r"] <-
        #   rank_mtx[, "smok_dur_curr_r"] * 0.88 / 0.999

        # sum((cor(rank_mtx) - cm_mean) ^ 2)

        rank_mtx <- data.table(rank_mtx)

        # NOTE rankstat_* is unaffected by the RW. Stay constant through the lifecourse
        ff[,
          c(
            # "rank_education",
            # "rank_income",
            "rank_pa",
            "rank_fruit",
            "rank_veg",
            "rankstat_smok",
            "rankstat_smok_quit_yrs",
            "rankstat_smok_dur_ex",
            "rankstat_smok_dur_curr",
            "rankstat_smok_cig_ex",
            "rankstat_smok_cig_curr",
            "rank_ets",
            "rank_alcohol",
            "rank_bmi",
            "rank_sbp",
            "rank_tchol",
            "rank_hdl",
            "rank_statin_px"
          ) := rank_mtx
        ]

        rm(rank_mtx)

        setkeyv(ff, c("year", "age", "sex", "sha", "dimd", "ethnicity"))

        if (max(ff$age) > 90L) {
          ff[, age100 := age]
          ff[age > 90L, age := 90L]
        }

        xps_dep <- private$get_xps_dependency_tree(
          x = self$name,
          dssl = diseases_
        )
        xps_dep <- xps_dep[!grepl("_prvl$", xpscol)]
        setkey(xps_dep, xpscol)

        # NOTE an exposure may appear multiple times because it is a risk for
        # multiple conditions, with potentially different lags. However the
        # current approach allows only one lag time per exposure for efficiency.
        # This is a limitation of this approach. For now, I will pick the
        # highest based on the fact that this is a disease chain. I.e BMI ->5y->
        # t2dm ->9y-> breast_ca ->1y-> other_ca TODO implement a better solution
        # for the above

        # Generate active days ----
        xps <- c("active_days", "met") # t2dm require MET
        if (any(xps %in% xps_dep$xpscol)) {
          if (xps[[1]] %in% xps_dep$xpscol) {
            lag <- xps_dep[xps[[1]], max(lag)]
          } else {
            lag <- 0L
          }
          ff[, year := year - lag]
          tbl <- read_parquet_dt(design_$xps_table_path("active_days"))
          nam <- intersect(names(ff), names(tbl))
          ff[
            tbl,
            active_days_curr_xps := (rank_pa > pa0) +
              (rank_pa > pa1) +
              (rank_pa > pa2) +
              (rank_pa > pa3) +
              (rank_pa > pa4) +
              (rank_pa > pa5) +
              (rank_pa > pa6),
            on = nam
          ]
          ff[, rank_pa := NULL]
          ff[, year := year + lag]
        }

        # Generate MET ----
        xps <- "met"
        if (any(xps %in% xps_dep$xpscol)) {
          if (xps[[1]] %in% xps_dep$xpscol) {
            lag <- xps_dep[xps[[1]], max(lag)]
          } else {
            lag <- 0L
          }
          ff[, year := year - lag]

          ff[,
            met_curr_xps := as.integer(floor(
              active_days_curr_xps *
                (3L + qbinom(dqrunif(.N), 8, 3 / 11)) *
                (30 + qexp(dqrunif(.N), 1 / 7)) /
                100
            ))
          ]
          ff[, year := year + lag]
        }

        # Generate fruit consumption (ZISICHEL) ----
        xps <- "fruit"
        if (any(xps %in% xps_dep$xpscol)) {
          if (xps[[1]] %in% xps_dep$xpscol) {
            lag <- xps_dep[xps[[1]], max(lag)]
          } else {
            lag <- 0L
          }
          ff[, year := year - lag]

          tbl <- read_parquet_dt(design_$xps_table_path("fruit"))
          # The synthpop's bounds (inclusive min_value), not the stored ones
          .refresh_xps_bounds(tbl, design_, "fruit")
          col_nam <-
            setdiff(names(tbl), names(ff))

          lookup_dt(ff, tbl, check_lookup_tbl_validity = design_$sim_prm$logs)
          ff[,
            fruit_curr_xps := fqZISICHEL(
              minq + rank_fruit * (maxq - minq),
              mu,
              sigma,
              nu,
              tau
            ) *
              80L
          ] # g/d
          ff[, (col_nam) := NULL]
          ff[, rank_fruit := NULL]
          ff[, year := year + lag]
        }
        # Generate veg consumption (DEL) ----
        xps <- "veg"
        if (xps %in% xps_dep$xpscol) {
          lag <- xps_dep[xps, max(lag)]
          ff[, year := year - lag]

          tbl <- read_parquet_dt(design_$xps_table_path("veg"))
          .refresh_xps_bounds(tbl, design_, "veg")
          col_nam <-
            setdiff(names(tbl), names(ff))
          lookup_dt(ff, tbl, check_lookup_tbl_validity = design_$sim_prm$logs)
          ff[,
            veg_curr_xps := fqDEL(minq + rank_veg * (maxq - minq), mu, sigma, nu) * 80L
          ] # g/d
          ff[, (col_nam) := NULL]
          ff[, rank_veg := NULL]
          ff[, year := year + lag]
        }

        # Smoking ----
        xps <- c("smok_status", "smok_cig", "smok_packyrs", "ets", "bmi", "sbp")
        if (any(xps %in% xps_dep$xpscol)) {
          if (xps_dep[xps[1:3], ][!is.na(ds), any(duplicated(ds))]) {
            stop(
              "smok_status, smok_cig, & smok_packyrs cannot coexist as risk factors for a disease."
            )
          }

          if (xps[[1]] %in% xps_dep$xpscol) {
            lag <- xps_dep[xps[[1]], max(lag)]
          } else {
            lag <- 0L
          }

          ff[, year := year - lag]
          tbl <- read_parquet_dt(design_$xps_table_path("smok_status"))
          .refresh_xps_bounds(tbl, design_, "smok_status")

          col_nam <-
            setdiff(names(tbl), names(ff))
          lookup_dt(ff, tbl, check_lookup_tbl_validity = design_$sim_prm$logs)
          ff[,
            smok_status_curr_xps := fqMN4(
              minq + rankstat_smok * (maxq - minq),
              mu,
              sigma,
              nu
            )
          ] # for calibration

          ff[, (col_nam) := NULL]
          ff[, smok_status_curr_xps := factor(smok_status_curr_xps)]

          # Assign smok_quit_yrs when pid_mrk == true (the first year an individual enters the simulation)
          # I could use these estimates for calibration but I need to calculate mortality first

          tbl <-
            read_parquet_dt(design_$xps_table_path("smok_quit_yrs"))
          .refresh_xps_bounds(tbl, design_, "smok_quit_yrs")
          col_nam <-
            setdiff(names(tbl), names(ff))
          lookup_dt(ff, tbl, check_lookup_tbl_validity = design_$sim_prm$logs)
          set(ff, NULL, "smok_quit_yrs_curr_xps", 0L)
          ff[
            smok_status_curr_xps %in% 2:3,
            smok_quit_yrs_curr_xps := as.integer(fqDPO(
              minq + rankstat_smok_quit_yrs * (maxq - minq),
              mu,
              sigma
            ))
          ]
          ff[, rankstat_smok_quit_yrs := NULL]
          ff[, (col_nam) := NULL]

          # Assign smok_dur_ex when pid_mrk == true (the first year an individual enters the simulation)
          tbl <- read_parquet_dt(design_$xps_table_path("smok_dur_ex"))
          .refresh_xps_bounds(tbl, design_, "smok_dur_ex")
          setnames(tbl, "smok_status", "smok_status_curr_xps")
          col_nam <-
            setdiff(names(tbl), names(ff))
          absorb_dt(ff, tbl) # not lookup_dt because tbl doesn't have all smok statuses
          set(ff, NULL, "smok_dur_curr_xps", 0L)
          ff[
            smok_status_curr_xps %in% 2:3,
            smok_dur_curr_xps := as.integer(fqDPO(
              minq + rankstat_smok_dur_ex * (maxq - minq),
              mu,
              sigma
            ))
          ]
          ff[, rankstat_smok_dur_ex := NULL]
          ff[, (col_nam) := NULL]

          # Assign smok_dur_curr when pid_mrk == true (the first year an individual enters the simulation)
          tbl <- read_parquet_dt(design_$xps_table_path("smok_dur_curr"))
          .refresh_xps_bounds(tbl, design_, "smok_dur_curr")
          col_nam <-
            setdiff(names(tbl), names(ff))
          lookup_dt(ff, tbl, check_lookup_tbl_validity = design_$sim_prm$logs)
          ff[
            smok_status_curr_xps == 4L,
            smok_dur_curr_xps := as.integer(round(qNBI(
              minq + rankstat_smok_dur_curr * (maxq - minq),
              mu,
              sigma
            )))
          ]
          ff[, rankstat_smok_dur_curr := NULL]
          ff[, (col_nam) := NULL]

          # Smoking histories start from age 12, exactly as the synthetic
          # population makes them (SynthPop gen_synthpop(), right after these
          # draws): until 2026-11-19 the PARF population skipped this, so its
          # quit years and durations (hence pack-years) were not the
          # synthpop's. The true age is used (ages above 90 were folded to 90
          # above for the table look-ups only).
          .age_true <- if ("age100" %in% names(ff)) ff$age100 else ff$age
          ff[, .age12 := .age_true - 12L]
          ff[smok_quit_yrs_curr_xps > .age12, smok_quit_yrs_curr_xps := .age12]
          ff[smok_dur_curr_xps > .age12, smok_dur_curr_xps := .age12]
          ff[
            smok_dur_curr_xps + smok_quit_yrs_curr_xps > .age12,
            `:=`(
              smok_dur_curr_xps = as.integer(
                smok_dur_curr_xps /
                  ((smok_dur_curr_xps + smok_quit_yrs_curr_xps) / .age12)
              ),
              smok_quit_yrs_curr_xps = as.integer(
                smok_quit_yrs_curr_xps /
                  ((smok_dur_curr_xps + smok_quit_yrs_curr_xps) / .age12)
              )
            )
          ]
          # ...and, as there, an ex-smoker has quit for at least a year (the
          # truncation above can make it 0; see SynthPop gen_synthpop()).
          ff[
            smok_status_curr_xps %in% 2:3 & smok_quit_yrs_curr_xps < 1L,
            smok_quit_yrs_curr_xps := 1L
          ]
          ff[, .age12 := NULL]
          rm(.age_true)
          ff[, year := year + lag]
        }

        # Assign smok_cig_curr when pid_mrk == true (the first year an individual enters the simulation)
        xps <- c("smok_cig", "smok_packyrs")
        if (any(xps %in% xps_dep$xpscol)) {
          if (xps[[1]] %in% xps_dep$xpscol) {
            lag <- xps_dep[xps[[1]], max(lag)]
          } else {
            lag <- 0L
          }
          ff[, year := year - lag]
          set(ff, NULL, "smok_cig_curr_xps", 0L)

          tbl <- read_parquet_dt(design_$xps_table_path("smok_cig_curr"))
          .refresh_xps_bounds(tbl, design_, "smok_cig_curr")
          col_nam <-
            setdiff(names(tbl), names(ff))
          lookup_dt(ff, tbl, check_lookup_tbl_validity = design_$sim_prm$logs)
          ff[
            smok_status_curr_xps == 4L,
            smok_cig_curr_xps := qZINBI(
              minq + rankstat_smok_cig_curr * (maxq - minq),
              mu,
              sigma,
              nu
            )
          ]
          ff[, (col_nam) := NULL]

          # Assign smok_cig_ex when pid_mrk == true (the first year an individual enters the simulation)
          # (status 2, occasional ex-smokers, get 1 below, as in the synthpop)

          tbl <- read_parquet_dt(design_$xps_table_path("smok_cig_ex"))
          .refresh_xps_bounds(tbl, design_, "smok_cig_ex")
          col_nam <-
            setdiff(names(tbl), names(ff))
          lookup_dt(ff, tbl, check_lookup_tbl_validity = design_$sim_prm$logs)
          ff[
            smok_status_curr_xps == 3L,
            smok_cig_curr_xps := fqZABNB(
              minq + rankstat_smok_cig_ex * (maxq - minq),
              mu,
              sigma,
              nu,
              tau
            )
          ]
          ff[, (col_nam) := NULL]
          # Every ever-smoker smokes at least 1 cigarette a day, as in the
          # synthetic population (SynthPop gen_synthpop(): `smok_cig == 0L &
          # smok_status != 1L` -> 1L). Until 2026-11-19 the PARF population
          # skipped it, so occasional ex-smokers (status 2, never drawn) kept
          # 0 here but had 1 in the synthpop.
          ff[
            smok_cig_curr_xps == 0L & smok_status_curr_xps != "1",
            smok_cig_curr_xps := 1L
          ]
          ff[, year := year + lag]
        }

        if ("smok_packyrs" %in% xps_dep$xpscol) {
          ff[,
            smok_packyrs_curr_xps := as.integer(round(
              smok_cig_curr_xps *
                smok_dur_curr_xps /
                20
            ))
          ]
        }

        # Generate ETS (BI) ----

        # Note at the moment this is independent of smoking prevalence TODO
        # calculate how many each smoker pollutes by year, SHA (not qimd) to
        # be used in scenarios. Ideally correct for mortality
        xps <- "ets"
        if (any(xps %in% xps_dep$xpscol)) {
          if (xps[[1]] %in% xps_dep$xpscol) {
            lag <- xps_dep[xps[[1]], max(lag)]
          } else {
            lag <- 0L
          }
          ff[, year := year - lag]
          tbl <- read_parquet_dt(design_$xps_table_path("ets"))
          setnames(tbl, "smok_status", "smok_status_curr_xps")

          col_nam <-
            setdiff(names(tbl), names(ff))
          lookup_dt(ff, tbl, check_lookup_tbl_validity = design_$sim_prm$logs)
          ff[, ets_curr_xps := as.integer(rank_ets > (1 - mu))]
          ff[, rank_ets := NULL]
          ff[, (col_nam) := NULL]
          ff[, year := year + lag]
        }
        # Generate alcohol (ZINBI) ----
        xps <- "alcohol"
        if (any(xps %in% xps_dep$xpscol)) {
          if (xps[[1]] %in% xps_dep$xpscol) {
            lag <- xps_dep[xps[[1]], max(lag)]
          } else {
            lag <- 0L
          }
          ff[, year := year - lag]
          tbl <- read_parquet_dt(design_$xps_table_path("alcohol"))
          .refresh_xps_bounds(tbl, design_, "alcohol")
          setnames(tbl, "smok_status", "smok_status_curr_xps")

          col_nam <-
            setdiff(names(tbl), names(ff))
          lookup_dt(ff, tbl, check_lookup_tbl_validity = design_$sim_prm$logs)
          ff[,
            alcohol_curr_xps := as.integer(
              qZINBI(minq + rank_alcohol * (maxq - minq), mu, sigma, nu)
            )
          ]
          ff[, rank_alcohol := NULL]
          ff[, (col_nam) := NULL]
          ff[, year := year + lag]
        }

        # Generate BMI (BCPEo) ----
        xps <- "bmi"
        if (any(xps %in% xps_dep$xpscol)) {
          if (xps[[1]] %in% xps_dep$xpscol) {
            lag <- xps_dep[xps[[1]], max(lag)]
          } else {
            lag <- 0L
          }
          ff[, year := year - lag]
          tbl <- read_parquet_dt(design_$xps_table_path("bmi"))
          .refresh_xps_bounds(tbl, design_, "bmi")
          setnames(tbl, "smok_status", "smok_status_curr_xps")

          col_nam <-
            setdiff(names(tbl), names(ff))
          lookup_dt(ff, tbl, check_lookup_tbl_validity = design_$sim_prm$logs)
          ff[,
            bmi_curr_xps := fqBCPEo(
              minq + rank_bmi * (maxq - minq),
              mu,
              sigma,
              nu,
              tau
            )
          ]
          ff[, rank_bmi := NULL]
          ff[, (col_nam) := NULL]
          ff[, year := year + lag]
        }
        # Generate SBP (BCPEo) ----
        xps <- "sbp"
        if (any(xps %in% xps_dep$xpscol)) {
          if (xps[[1]] %in% xps_dep$xpscol) {
            lag <- xps_dep[xps[[1]], max(lag)]
          } else {
            lag <- 0L
          }
          ff[, year := year - lag]
          tbl <- read_parquet_dt(design_$xps_table_path("sbp"))
          .refresh_xps_bounds(tbl, design_, "sbp")
          setnames(tbl, "smok_status", "smok_status_curr_xps")

          col_nam <-
            setdiff(names(tbl), names(ff))
          lookup_dt(ff, tbl, check_lookup_tbl_validity = design_$sim_prm$logs)
          ff[,
            sbp_curr_xps := fqBCPEo(
              minq + rank_sbp * (maxq - minq),
              mu,
              sigma,
              nu,
              tau
            )
          ]
          ff[, rank_sbp := NULL]
          ff[, (col_nam) := NULL]
          ff[, year := year + lag]
        }
        # Generate tchol (BCT) ----
        xps <- c("tchol", "statin_px")
        if (any(xps %in% xps_dep$xpscol)) {
          if (xps[[1]] %in% xps_dep$xpscol) {
            lag <- xps_dep[xps[[1]], max(lag)]
          } else {
            lag <- 0L
          }
          ff[, year := year - lag]
          tbl <- read_parquet_dt(design_$xps_table_path("tchol"))
          .refresh_xps_bounds(tbl, design_, "tchol")
          col_nam <-
            setdiff(names(tbl), names(ff))
          lookup_dt(ff, tbl, check_lookup_tbl_validity = design_$sim_prm$logs)
          ff[,
            tchol_curr_xps := fqBCT(
              minq + rank_tchol * (maxq - minq),
              mu,
              sigma,
              nu,
              tau
            )
          ]
          ff[, rank_tchol := NULL]
          ff[, (col_nam) := NULL]

          # Generate HDL (to tchol ratio) (GB1) ----

          # NOTE this very highly correlated with hdl level (~0.76) and
          #  highly to tchol (~-0.47). The latter is captured by the correlated RNs
          tbl <- read_parquet_dt(design_$xps_table_path("hdl_to_tchol"))
          .refresh_xps_bounds(tbl, design_, "hdl_to_tchol")
          col_nam <-
            setdiff(names(tbl), names(ff))
          lookup_dt(ff, tbl, check_lookup_tbl_validity = design_$sim_prm$logs)
          ff[, tchol_hdl_ratio := 1 / qGB1(minq + rank_hdl * (maxq - minq), mu, sigma, nu, tau)]
          ff[, rank_hdl := NULL]
          ff[, (col_nam) := NULL]
          ff[, year := year + lag]
        }
        # Generate statins medication (BI) -----
        xps <- "statin_px"
        if (any(xps %in% xps_dep$xpscol)) {
          if (xps[[1]] %in% xps_dep$xpscol) {
            lag <- xps_dep[xps[[1]], max(lag)]
          } else {
            lag <- 0L
          }
          ff[, year := year - lag]

          ff[, `:=`(tchol = as.integer(round(clamp(tchol_curr_xps, 2, 12), 0)))]
          tbl <- read_parquet_dt(design_$xps_table_path("statin_px"))

          col_nam <-
            setdiff(names(tbl), names(ff))
          lookup_dt(ff, tbl, check_lookup_tbl_validity = design_$sim_prm$logs)
          ff[, statin_px_curr_xps := as.integer(rank_statin_px > (1 - mu))]
          ff[, rank_statin_px := NULL]
          ff[, (col_nam) := NULL]
          ff[, `:=`(tchol = NULL)]
          ff[, year := year + lag]
        }

        nam <- grep("rank", names(ff), value = TRUE)
        if (length(nam) > 0) {
          ff[, (nam) := NULL]
        }

        if ("age100" %in% names(ff)) {
          ff[, age := NULL]
          setnames(ff, "age100", "age")
        }

        invisible(ff)
      },

      # FixPathSoRelativeWorkDir ----
      # Fix given path so relative to current work directory.
      # @param sGivenPath Character string. File path, perhaps from another computer with
      #   different root directories, e.g.
      #   /other/server/IMPACTncd_Engl/a/b/c/file.fst
      # @return Character string. File path relevant for this PC's working dir, e.g.
      #   /this/PC/IMPACTncd_Engl_v2/a/b/c/file.fst
      FixPathSoRelativeWorkDir = function(sGivenPath) {
        #return(sGivenPath)
        sProjectTopDir = "IMPACTncd_Engl/"
        iPatternPos <- regexpr(pattern = sProjectTopDir, sGivenPath)[1]
        if (iPatternPos == -1) {
          return(sGivenPath)
        } else {
          #stop(paste0("Failed finding project top directory [",sProjectTopDir,"] in given file path: ",sGivenPath))
          sFileRelativePath <- substring(
            sGivenPath,
            iPatternPos + nchar(sProjectTopDir),
            nchar(sGivenPath)
          )
          return(file.path(getwd(), sFileRelativePath))
        }
      },

      # UpdateDiseaseSnapshotIfInvalid ----
      # Check if disease source files have changed using
      # parf_generation_record.csv.
      # When source files change, the callback is triggered
      # and the record is updated.
      # @param bParfSnapshot Logical. Consider only PARF source files: '<diseaseName>_ftlt*.fst' and '<diseaseName>_incd*.fst'.
      # @param fnOnSnapshotChange Function. Action taken on snapshot invalidation (e.g., delete dependent files).
      # @return Logical. TRUE if a snapshot update occurred, FALSE otherwise.
      UpdateDiseaseSnapshotIfInvalid = function(
        bParfSnapshot,
        fnOnSnapshotChange
      ) {
        # Check if registry entry is valid (source files unchanged)
        is_valid <- private$check_disease_registry_valid(bParfSnapshot)
        
        if (!is_valid) {
          # Source files have changed or no registry entry exists
          # Execute the callback (e.g., delete PARF files)
          fnOnSnapshotChange()
          
          # Update the registry with new checksum
          private$update_disease_registry(bParfSnapshot)
          
          # Also remove any legacy .qs snapshot file if it exists
          sSnapshotFilePath <- file.path(
            private$sDiseaseBurdenDirPath,
            paste0(
              ".",
              self$name,
              "_file_snapshot",
              if (bParfSnapshot) "_parf" else "",
              ".qs"
            )
          )
          if (file.exists(sSnapshotFilePath)) {
            file.remove(sSnapshotFilePath)
          }
          
          return(TRUE)
        } else {
          return(FALSE)
        }
      },

      # validate_sp_design ----
      # Validate SynthPop and Design objects
      # @param sp A SynthPop object to validate.
      # @param design_ A Design object to validate.
      #
      # @return NULL invisibly. Stops with error if validation fails.
      #
      # @description
      # Helper function to validate that sp is a SynthPop object and design_ is a Design object.
      # Reduces code duplication across multiple methods.
      #
      # @keywords internal
      validate_sp_design = function(sp, design_) {
        if (!inherits(sp, "SynthPop")) {
          stop("Argument sp needs to be a SynthPop object.")
        }
        if (!inherits(design_, "Design")) {
          stop("Argument design_ needs to be a Design object.")
        }
        invisible(NULL)
      },

      # apply_uncertainty_factor ----
      # Apply uncertainty factor for epidemiological parameters
      # @param uncertainty_bounds List with upper and lower uncertainty bounds.
      # @param sp A SynthPop object (used for mc_aggr).
      # @param param_type Character. Type of parameter ("prevalence", "incidence", or "mortality").
      #
      # @return Numeric. Uncertainty factor (uf), defaults to 1 if no uncertainty.
      #
      # @description
      # Helper function to calculate uncertainty factor using runif with bounds from design parameters.
      # Eliminates repeated uncertainty injection code blocks across set_init_prvl, set_incd_prb, and set_mrtl_prb.
      #
      # @keywords internal
      apply_uncertainty_factor = function(uncertainty_bounds, sp, param_type) {
        if (
          any(
            uncertainty_bounds$upper != 0,
            uncertainty_bounds$lower != 0
          )
        ) {
          seed_offset <- switch(
            param_type,
            "prevalence" = 3L,
            "incidence" = 4L,
            "mortality" = 5L,
            stop("Invalid param_type")
          )
          uf <- private$with_random(
            runif(
              1,
              1 + uncertainty_bounds$lower,
              1 + uncertainty_bounds$upper
            ),
            private$seed + sp$mc_aggr * 10 + seed_offset
          )
        } else {
          uf <- 1
        }
        return(uf)
      },

      # handle_lag_and_year ----
      # Apply and restore lag to year column in exposure generation
      # @param dt data.table to modify.
      # @param lag Integer. Lag value to apply.
      # @param operation Character. Either "apply" to subtract lag or "restore" to add it back.
      #
      # @return NULL invisibly. Modifies dt by reference.
      #
      # @description
      # Helper function to handle year column lag manipulation in gen_sp_forPARF.
      # Reduces repetitive year := year - lag and year := year + lag operations.
      #
      # @keywords internal
      handle_lag_and_year = function(
        dt,
        lag,
        operation = c("apply", "restore")
      ) {
        operation <- match.arg(operation)
        if (operation == "apply") {
          dt[, year := year - lag]
        } else {
          dt[, year := year + lag]
        }
        invisible(NULL)
      },

      # with_random ----
      # from https://stackoverflow.com/questions/14324096/setting-seed-locally-not-globally-in-r
      # changes the seed temporarily
      # @param expr An R expression to be executed with the fixed random seed.
      # @param seed Numeric, the random seed to be set before executing the expression.
      #
      # @return The result of evaluating the provided expression with the fixed random seed.
      #
      # @description
      # The `with_random` function sets a fixed random seed, executes the provided expression, and then restores the original random seed. This ensures that the same random sequence is used during the execution of the expression, promoting reproducibility in situations involving random number generation.
      #
      with_random = function(expr, seed) {
        old <- .Random.seed # Assumes one exists. Make sure it does
        on.exit({
          .Random.seed <<- old
        })
        set.seed(seed)
        expr
      }
    ) # end of private
  )
