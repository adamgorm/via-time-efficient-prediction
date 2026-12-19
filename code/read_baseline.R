## Match the supplementary extracts to the original row order.
match_children <- function(id, other_id)
{
    stopifnot(!anyNA(id), !anyNA(other_id), !anyDuplicated(id),
              !anyDuplicated(other_id), setequal(id, other_id))
    match(id, other_id)
}

read_baseline <- function(main_path, additional_path, ccc2_path)
{
    dat <- haven::read_sav(main_path)
    breg <- haven::read_sav(additional_path)
    ccc2 <- readr::read_csv(ccc2_path, show_col_types = FALSE)
    cols <- c("InCCC2_t_v7", "CCC2_tot_t_v7", "CCC2_GC_t_v7", "CCC2_SI_t_v7")
    i <- match_children(dat$famlbnr, ccc2$famlbnr)
    stopifnot(all(cols %in% names(ccc2)), all(ccc2$InCCC2_t_v7 %in% 0:1),
              !anyDuplicated(breg$famlbnr))
    for (nm in cols)
        dat[[nm]] <- ccc2[[nm]][i]

    dplyr::left_join(dat, breg, by = "famlbnr")
}
