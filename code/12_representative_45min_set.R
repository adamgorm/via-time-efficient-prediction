## Extract and summarize selected 45-minute test sets across seed-fold runs.
## Writes to output/v<version>/representative_sets/.

library(tidyverse)
source("config.R")

budget_minutes <- 45
base_dir <- file.path("output", str_c("v", output_version_nr))
out_dir <- file.path(base_dir, "representative_sets")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

source("reporting.R")

extract_budget_set <- function(fs_out, budget)
{
    chosen_step <- findInterval(budget, as.numeric(fs_out$time_vec))
    chosen_set <- sort(unlist(fs_out$test_list[seq_len(chosen_step)], use.names = FALSE))
    chosen_time <- as.numeric(fs_out$time_vec[chosen_step])
    labels <- publication_test_label(chosen_set)

    tibble(
        chosen_step = chosen_step,
        total_time = chosen_time,
        n_vars = length(chosen_set),
        signature = str_c(chosen_set, collapse = " | "),
        variables = str_c(chosen_set, collapse = "; "),
        signature_display = str_c(labels, collapse = " | "),
        variables_display = str_c(labels, collapse = "; ")
    )
}

candidate_tib <- read_searches(function(fs, seed, fold, inter) {
    extract_budget_set(fs, budget_minutes) |>
        mutate(run_id = str_c(seed, "_", fold), seed = seed, fold = fold, .before = 1)
})

write_csv(
    candidate_tib,
    file.path(out_dir,
              str_c("candidate_set_per_seed_fold_budget_", budget_minutes, ".csv"))
)

n_runs <- nrow(candidate_tib)

## Count identical batteries. Sort ties by the test names in the signature.
summary_by_frequency <- candidate_tib |>
    group_by(signature) |>
    summarize(
        signature_display = first(signature_display),
        variables = first(variables),
        variables_display = first(variables_display),
        freq = n(),
        prop = n() / n_runs,
        n_vars = first(n_vars),
        total_time = first(total_time),
        run_examples = str_c(head(run_id, 10), collapse = ", "),
        .groups = "drop"
    ) |>
    mutate(freq_rank = min_rank(desc(freq)), .before = run_examples) |>
    arrange(desc(freq), signature)

write_csv(
    summary_by_frequency,
    file.path(out_dir,
              str_c("exact_set_summary_by_frequency_budget_", budget_minutes, ".csv"))
)

supp_table3 <- summary_by_frequency |>
    slice_head(n = 2L) |>
    transmute(
        `Test set` = variables_display,
        `Fold-level runs, No./N (%)` = str_c(freq, "/", n_runs, " (", round(100 * prop), "%)")
    )

tables_dir <- file.path(base_dir, "tables")
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)

write_csv(
    supp_table3,
    file.path(tables_dir,
              str_c("supplementary_table3_selected_sets_budget_",
                    budget_minutes, ".csv"))
)

supp_table3_ft <- flextable::flextable(supp_table3) |>
    flextable::set_caption("eTable 3. Most Frequently Selected Test Sets Within the 45-Minute Budget") |>
    flextable::theme_booktabs() |>
    flextable::bold(part = "header") |>
    flextable::align(align = "left", part = "all") |>
    flextable::valign(valign = "top", part = "all") |>
    flextable::fontsize(size = 9, part = "all") |>
    flextable::padding(padding = 2, part = "all") |>
    flextable::width(j = 1, width = 5.2) |>
    flextable::width(j = 2, width = 2.1)

flextable::save_as_docx(
    supp_table3_ft,
    path = file.path(tables_dir,
                     str_c("supplementary_table3_selected_sets_budget_",
                           budget_minutes, ".docx"))
)

run_level_summary_tib <- candidate_tib |>
    summarize(
        n_runs = n(),
        n_unique_sets = n_distinct(signature),
        median_set_size = median(n_vars),
        q25_set_size = quantile(n_vars, 0.25),
        q75_set_size = quantile(n_vars, 0.75),
        median_total_time = median(total_time),
        q25_total_time = quantile(total_time, 0.25),
        q75_total_time = quantile(total_time, 0.75)
    )

write_csv(
    run_level_summary_tib,
    file.path(out_dir,
              str_c("candidate_set_run_level_summary_budget_", budget_minutes, ".csv"))
)
