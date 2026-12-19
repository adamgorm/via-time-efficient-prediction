library(tidyverse)

n_folds <- 5

MAX_TIME_MINUTES <- 362
base_seed <- as.integer(Sys.getenv("SEED", unset = 1442))

output_version_nr <- 14
output_basedir <- str_c("output/v", output_version_nr, "/s", base_seed)
output_subdirs <- c("results", "intermediate_results", "processed_data")
output_dirs <- str_c(output_basedir, "/", output_subdirs)
names(output_dirs) <- output_subdirs

for (dir_name in output_dirs) {
    if (!dir.exists(dir_name))
        dir.create(dir_name, recursive = TRUE)
}

source("helper_functions.R")

set_seed_from_script_id <- function(script_id = 0)
    set.seed(base_seed + script_id)

get_fold_i <- function()
{
    arg <- commandArgs(trailingOnly = TRUE)[1L]
    stopifnot(arg %in% as.character(seq_len(n_folds)))
    as.integer(arg)
}

## A stopped job must not leave a partial file that looks complete on resume.
save_stage <- function(object, path)
{
    tmp <- tempfile(tmpdir = dirname(path))
    on.exit(unlink(tmp))
    saveRDS(object, tmp)
    stopifnot(file.rename(tmp, path))
}
