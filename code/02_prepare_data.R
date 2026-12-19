## Prepare protected VIA inputs and CV folds for model search.

source("config.R")
source("read_baseline.R")
source("family_folds.R")

source_main_path <- resolve_private_input_path("VIA_SOURCE_MAIN_PATH",
                                               "main VIA source extract")
source_additional_path <- resolve_private_input_path("VIA_SOURCE_ADDITIONAL_PATH",
                                                     "additional VIA source extract")
predictor_metadata_path <- resolve_private_input_path("VIA_PREDICTOR_METADATA_PATH",
                                                      "predictor metadata")

ccc2_path <- resolve_private_input_path("VIA_CCC2_PATH", "corrected CCC-2 scores")
family_path <- resolve_private_input_path("VIA_FAMILY_PATH", "family linkage")

sav_dat <- read_baseline(source_main_path, source_additional_path, ccc2_path)
linkage <- read_csv(family_path, col_types = cols(famid = col_character()))
id <- match_children(sav_dat$famlbnr, linkage$famlbnr)
famid <- linkage$famid[id]
stopifnot(!anyNA(famid))
family <- match(famid, unique(famid))

## Remove test-completion indicators.
sav_dat <- select(sav_dat, -starts_with("In"), -famlbnr)

predictors_time_tib <- read_csv(predictor_metadata_path)

outcome_v11 <- "CGASx_v11"

## Keep the VIA 11 outcome used in the prediction analyses.
dat <- select(sav_dat, all_of(c(predictors_time_tib$predictor, outcome_v11)))

## Convert labelled survey variables to factors.
dat <- dat |>
    mutate(across(where(~ (is.double(.x) || is.character(.x)) &&
                            !is.null(attr(.x, "labels"))),
                  haven::as_factor))

## BSIT: convert coded-missing label to NA, then integer
dat <- dat |>
    mutate(
        BSIT_sum_child_v7 = as.character(BSIT_sum_child_v7),
        BSIT_sum_child_v7 = na_if(BSIT_sum_child_v7, "children with missing BSIT scores"),
        BSIT_sum_child_v7 = as.integer(BSIT_sum_child_v7)
    )

predictors_time_vec <- predictors_time_tib$time_minutes
names(predictors_time_vec) <- predictors_time_tib$predictor

stopifnot(!any(c("famlbnr", "famid", outcome_v11) %in% predictors_time_tib$predictor))
folds <- family_folds(family, !is.na(dat[[outcome_v11]]), base_seed)

proc <- output_dirs["processed_data"]
save_stage(dat, file.path(proc, "dat.rds"))
save_stage(family, file.path(proc, "family.rds"))
save_stage(predictors_time_vec, file.path(proc, "predictors_time_vec.rds"))
save_stage(predictors_time_tib, file.path(proc, "predictors_time_tib.rds"))
save_stage(folds, file.path(output_dirs["intermediate_results"], "folds.rds"))
