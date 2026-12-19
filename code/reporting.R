## Shared labels and graphics settings for the manuscript.
publication_test_label <- function(x)
{
    x <- as.character(x)
    dplyr::recode(
        x,
        ADHDRS = "mADHD-RS",
        Kodning = "WISC-IV Coding",
        Symbol_soegning = "WISC-IV Symbol Search",
        Bogstav_tal_rangordning = "WISC-IV Letter-number sequencing",
        Regning = "WISC-IV Arithmetic",
        Happe = "Happé's Strange Stories Revised",
        Trail_making = "D-KEFS Trail Making Test",
        Ordmobilisering = "D-KEFS Verbal Fluency",
        Stockings_of_Cambridge = "CANTAB Stockings of Cambridge",
        Spatial_Recognition_Memory = "CANTAB Spatial Recognition Memory",
        Intra_Extradimensional_Set_Shift = "CANTAB Intra-Extradimensional Set Shift",
        Spatial_Span = "CANTAB Spatial Span",
        Spatial_Working_Memory = "CANTAB Spatial Working Memory",
        Cambridge_Gambling_Task = "CANTAB Cambridge Gambling Task",
        Rapid_Visual_Info_Processing = "CANTAB Rapid Visual Info-Processing",
        Emotion_Recognition_Task = "CANTAB Emotion Recognition Task",
        Saadan_er_jeg = "Sådan er jeg",
        Pattern_meaning = "Pattern meanings",
        TOMAL2 = "TOMAL-2",
        TROG2 = "TROG-2",
        HOME = "MC-HOME",
        AT = "Animated Triangles",
        Parental_edu = "parental education",
        Risk_status = "familial high-risk status",
        .default = x
    )
}

save_figure <- function(path, plot, width, height, family = "Nimbus Sans")
{
    ggsave(paste0(path, ".png"), plot, device = ragg::agg_png, width = width,
           height = height, units = "in", dpi = 300, bg = "white")
    ggsave(paste0(path, ".pdf"), plot, device = grDevices::cairo_pdf, width = width,
           height = height, units = "in", family = family, bg = "white")
    message("Saved: ", path, ".png and .pdf")
}

## Read every planned search. A partial set of folds would change the denominators.
read_searches <- function(summarize_fold, seeds = NULL)
{
    if (is.null(seeds))
        seeds <- sort(as.character(scan("seeds.txt", integer(), quiet = TRUE)))
    stopifnot(length(seeds) > 0L, !anyDuplicated(seeds))
    runs <- list()
    for (seed in seeds) {
        inter <- file.path("output", paste0("v", output_version_nr), paste0("s", seed),
                           "intermediate_results")
        for (fold in seq_len(n_folds)) {
            fs <- readRDS(file.path(inter, paste0("forward_search_fold_", fold, ".rds")))
            tests <- fs$test_list
            added <- unlist(tests, use.names = FALSE)
            times <- as.numeric(fs$time_vec)
            stopifnot(identical(fs$impute_pass, "separate"), is.list(tests),
                      length(tests) == 37L, setequal(tests[[1]], c("sex", "Risk_status")),
                      length(added) == 38L, all(lengths(tests[-1]) == 1L),
                      !anyNA(added), all(nzchar(added)), !anyDuplicated(added),
                      length(times) == 37L, times[1] == 0, all(diff(times) > 0),
                      tail(times, 1) == MAX_TIME_MINUTES)
            runs[[length(runs) + 1L]] <- summarize_fold(fs, seed, fold, inter)
        }
    }
    bind_rows(runs)
}
