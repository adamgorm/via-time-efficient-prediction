## Load processed predictor timing objects created by 02_prepare_data.R.

predictors_time_tib <- readRDS(str_c(output_dirs["processed_data"], "/predictors_time_tib.rds"))
predictors_time_vec <- readRDS(str_c(output_dirs["processed_data"], "/predictors_time_vec.rds"))

test_costs_tib <- distinct(predictors_time_tib, test, time_minutes)

tests <- test_costs_tib$test
stopifnot(!anyDuplicated(tests))
test_costs <- test_costs_tib$time_minutes
names(test_costs) <- tests

test_predictors_list <- list()
for (my_test in tests) {
    test_predictors_list[[my_test]] <-
        filter(predictors_time_tib, test == my_test)$predictor
}
