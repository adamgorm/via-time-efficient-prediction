options(warn = 1L)
source("config.R")
set_seed_from_script_id(5)
source("load_processed_data.R")

fold_i <- get_fold_i()

dat_fit_list <- readRDS(file.path(output_dirs["intermediate_results"], str_c("dat_fit_list_", fold_i, ".rds")))

stopifnot(identical(dat_fit_list$impute_pass, "separate"))
forward_search_out <- do_forward_search(dat_fit_list$fit_full,
                                        MAX_TIME_MINUTES = MAX_TIME_MINUTES)

forward_search_out$split <- dat_fit_list$split
forward_search_out$impute_pass <- dat_fit_list$impute_pass
save_stage(forward_search_out,
           file.path(output_dirs["intermediate_results"], str_c("forward_search_fold_", fold_i, ".rds")))
