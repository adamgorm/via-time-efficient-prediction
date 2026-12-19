#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(dplyr)
    library(flextable)
    library(haven)
    library(officer)
    library(purrr)
    library(readr)
    library(stringr)
    library(tibble)
})

source("config.R")
source("read_baseline.R")

out_dir <- file.path("output", paste0("v", output_version_nr), "tables")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

raw_main_path <- resolve_private_input_path("VIA_SOURCE_MAIN_PATH",
                                            "main VIA source extract")
raw_breg_path <- resolve_private_input_path("VIA_SOURCE_ADDITIONAL_PATH",
                                            "additional VIA source extract")
predictor_time_path <- resolve_private_input_path("VIA_PREDICTOR_METADATA_PATH",
                                                  "predictor metadata")

fmt_int <- function(x)
{
    format(as.integer(x), big.mark = ",", trim = TRUE)
}

fmt_n_pct <- function(n, denom)
{
    if (is.na(n) || is.na(denom) || denom == 0L) {
        return("NA")
    }

    pct <- 100 * n / denom
    digits <- if (pct > 0 && round(pct) == 0) 1 else 0
    paste0(fmt_int(n), "/", fmt_int(denom), " (", round(pct, digits), "%)")
}

to_numeric <- function(x)
{
    if (inherits(x, "haven_labelled")) {
        return(suppressWarnings(as.numeric(x)))
    }

    if (is.factor(x)) {
        return(suppressWarnings(as.numeric(as.character(x))))
    }

    suppressWarnings(as.numeric(x))
}

fmt_median_iqr <- function(x, digits = 1)
{
    x <- to_numeric(x)
    x <- x[!is.na(x)]
    if (length(x) == 0L) {
        return("NA")
    }

    qs <- stats::quantile(x, probs = c(0.25, 0.50, 0.75), na.rm = TRUE)
    qs[abs(qs) < 0.5 * 10^(-digits)] <- 0
    paste0(
        formatC(qs[[2]], format = "f", digits = digits),
        " [",
        formatC(qs[[1]], format = "f", digits = digits),
        "-",
        formatC(qs[[3]], format = "f", digits = digits),
        "]"
    )
}

as_label_factor <- function(x)
{
    if (inherits(x, "haven_labelled")) {
        return(as.factor(haven::as_factor(x)))
    }

    as.factor(x)
}

clean_known_coded_missing <- function(dat)
{
    if ("BSIT_sum_child_v7" %in% names(dat)) {
        bsit_chr <- as.character(haven::as_factor(dat$BSIT_sum_child_v7))
        bsit_chr[str_detect(str_to_lower(bsit_chr), "missing")] <- NA_character_
        dat$BSIT_sum_child_v7 <- suppressWarnings(as.numeric(bsit_chr))
    }

    dat
}

derive_hrs_group <- function(x)
{
    hrs_code <- suppressWarnings(as.numeric(x))
    hrs_chr <- str_to_lower(as.character(haven::as_factor(x)))

    group <- case_when(
        !is.na(hrs_code) & hrs_code == 1 ~ "FHR-SZ",
        !is.na(hrs_code) & hrs_code == 2 ~ "FHR-BP",
        !is.na(hrs_code) & hrs_code %in% c(0, 3) ~ "Controls",
        str_detect(hrs_chr, "sz|schizo") ~ "FHR-SZ",
        str_detect(hrs_chr, "bp|bip") ~ "FHR-BP",
        str_detect(hrs_chr, "control|kontrol") ~ "Controls",
        TRUE ~ NA_character_
    )

    factor(group, levels = c("FHR-SZ", "FHR-BP", "Controls"))
}

derive_sex <- function(x)
{
    sex_chr <- str_to_lower(as.character(haven::as_factor(x)))
    case_when(
        sex_chr %in% c("female", "f", "kvinde", "k") ~ "Female",
        sex_chr %in% c("male", "m", "mand") ~ "Male",
        TRUE ~ NA_character_
    )
}

count_by_group <- function(dat)
{
    tab <- table(factor(dat$HRS_group, levels = c("FHR-SZ", "FHR-BP", "Controls")),
                 useNA = "no")
    c(Overall = nrow(dat), as.integer(tab)) |>
        setNames(c("Overall", "FHR-SZ", "FHR-BP", "Controls"))
}

split_by_group <- function(dat)
{
    list(
        Overall = dat,
        `FHR-SZ` = filter(dat, HRS_group == "FHR-SZ"),
        `FHR-BP` = filter(dat, HRS_group == "FHR-BP"),
        Controls = filter(dat, HRS_group == "Controls")
    )
}

group_values <- function(dat, value_fun)
{
    split_by_group(dat) |>
        map_chr(value_fun) |>
        unname()
}

make_row <- function(row_type, characteristic, values)
{
    tibble(
        row_type = row_type,
        characteristic = characteristic,
        overall = values[[1]],
        fhr_sz = values[[2]],
        fhr_bp = values[[3]],
        controls = values[[4]]
    )
}

section_row <- function(label)
{
    make_row("section", label, rep("", 4))
}

continuous_row <- function(dat, label, var, digits = 1)
{
    make_row(
        "value",
        label,
        group_values(dat, \(x) fmt_median_iqr(x[[var]], digits = digits))
    )
}

binary_row <- function(dat, label, var, positive_value)
{
    make_row(
        "value",
        label,
        group_values(dat, function(x) {
            y <- x[[var]]
            n <- sum(!is.na(y) & y == positive_value)
            denom <- sum(!is.na(y))
            fmt_n_pct(n, denom)
        })
    )
}

categorical_summary <- function(x)
{
    x <- as_label_factor(x)
    x <- droplevels(x[!is.na(x)])
    denom <- length(x)
    if (denom == 0L) {
        return("NA")
    }

    tab <- table(x)
    paste0(names(tab), ": ", map2_chr(as.integer(tab), denom, fmt_n_pct),
           collapse = "; ")
}

is_categorical_for_supp <- function(x)
{
    if (is.character(x) || is.factor(x)) {
        return(TRUE)
    }

    if (!inherits(x, "haven_labelled")) {
        return(FALSE)
    }

    labels <- attr(x, "labels", exact = TRUE)
    if (is.null(labels) || length(labels) == 0L) {
        return(FALSE)
    }

    label_names <- names(labels)
    if (length(label_names) > 0L &&
        all(str_detect(str_to_lower(label_names), "missing"))) {
        return(FALSE)
    }

    length(labels) <= 10L
}

predictor_summary <- function(dat, var)
{
    x <- if (var == "HRS_spss") dat$HRS_group else dat[[var]]
    if (is_categorical_for_supp(x)) {
        categorical_summary(x)
    } else {
        fmt_median_iqr(x, digits = 1)
    }
}

missing_summary <- function(dat, var)
{
    fmt_n_pct(sum(is.na(dat[[var]])), nrow(dat))
}

instrument_names <- tibble::tribble(
    ~test_key, ~short_instrument,
    "RIST", "RIST",
    "Trail_making", "D-KEFS Trail Making Test",
    "CPT", "CPT",
    "TOMAL2", "TOMAL-2",
    "Flanker", "Flanker",
    "Kodning", "WISC-IV Coding",
    "Symbol_soegning", "WISC-IV Symbol Search",
    "Bogstav_tal_rangordning", "WISC-IV Letter-number sequencing",
    "Regning", "WISC-IV Arithmetic",
    "Ordmobilisering", "D-KEFS Verbal Fluency",
    "Stockings_of_Cambridge", "CANTAB Stockings of Cambridge",
    "Spatial_Recognition_Memory", "CANTAB Spatial Recognition Memory",
    "Intra_Extradimensional_Set_Shift", "CANTAB Intra-Extradimensional Set Shift",
    "Spatial_Span", "CANTAB Spatial Span",
    "Spatial_Working_Memory", "CANTAB Spatial Working Memory",
    "Cambridge_Gambling_Task", "CANTAB Cambridge Gambling Task",
    "Rapid_Visual_Info_Processing", "CANTAB Rapid Visual Info-Processing",
    "RCFT", "RCFT",
    "AT", "Animated Triangles",
    "Happe", "Happé's Strange Stories Revised",
    "Pattern_meaning", "Pattern meanings",
    "Emotion_Recognition_Task", "CANTAB Emotion Recognition Task",
    "BSIT", "BSIT",
    "Saadan_er_jeg", "Sådan er jeg",
    "TROG2", "TROG-2",
    "STAICH", "STAICH",
    "DLSS", "DLSS",
    "Parental_edu", "DISCED education level",
    "CBCL", "CBCL",
    "ADHDRS", "mADHD-RS",
    "HOME", "MC-HOME",
    "PSP", "PSP",
    "SDQ", "SDQ",
    "SRS", "SRS",
    "CCC2", "CCC-2",
    "BRIEF", "BRIEF",
    "sex", "Sex",
    "Risk_status", "Familial high-risk group"
)

predictor_descriptions <- tibble::tribble(
    ~predictor, ~canonical_description,
    "Sex_child", "Child sex",
    "HRS_spss", "Familial high-risk group",
    "RIST_index_child_v7", "Child index score",
    "DKEFS_TMT2_time_child_v7", "Number Order (time in seconds)",
    "DKEFS_TMT3_time_child_v7", "Letter Order (time in seconds)",
    "DKEFS_TMT4_time_child_v7", "Shift (time in seconds)",
    "CPT_hitRTblock_rsc_v7", "Hit reaction time by block",
    "TOMAL2_VSR_delay_rsc_child_v7",
        "Word Selective Reminding (WSR) child delayed raw score",
    "TOMAL2_MFS_delay_totrsc_child_v7",
        "Memory for Stories delayed total raw score",
    "TOMAL2_MFS_imm_totrsc_child_v7",
        "Memory for Stories immediate total raw score",
    "TOMAL2_VSR_delay_ss_child_v7",
        "Word Selective Reminding (WSR) child delayed scale score",
    "TOMAL2_VSR_imm_rsc_child_v7",
        "Word Selective Reminding (WSR) child immediate raw score",
    "TOMAL2_VSR_imm_ss_child_v7",
        "Word Selective Reminding (WSR) child immediate scale score",
    "ATfd_ToMInt_totsc_child_v7", "free description ToM intentionality total score",
    "ATfd_RaInt_totsc_child_v7", "free description Random intentionality total score",
    "BSIT_sum_child_v7", "BSIT-12 item total correct score",
    "SSR_ToM_sc_v7", "Mental (3-10) scores",
    "SSR_ToM_rl_tot_v7", "Total Mental (3-10) response time",
    "Flanker_PES_v7", "Flanker Task PES Post Error Slowing",
    "WISC_code_rsc_child_v7", "Coding child raw score",
    "WISC_sysr_rsc_child_v7", "Symbol searching child raw score",
    "WISC_lns_rsc_child_v7", "LNS child raw score",
    "WISC_arith_rsc_child_v7", "Arithmetic child raw score",
    "DKEFS_VFSW_rsc_child_v7",
        "Verbal Fluency total number correct shifts raw score child",
    "DKEFS_VFPH_FAS_rsc_child_v7",
        "Verbal Fluency (Phonemic) FAS (F+A+S) child total correct answers raw score",
    "DKEFS_VFSEM_rsc_child_v7",
        "Verbal Fluency (Semantic) Animal and boy names child total correct answers raw score",
    "PM_tot_correct_v7", "total number of correct answers",
    "CANTAB_SOC_PSinMM_child_v7", "child problems solved in minimum moves",
    "CANTAB_SRM_PC_child_v7", "child percent correct",
    "CANTAB_ERT_MORL_C_child_v7", "child mean overall response latency correct",
    "CANTAB_ERT_PC_child_v7", "child percent correct",
    "CANTAB_IED_EDS_errors_child_v7", "child EDS Errors",
    "CANTAB_SSP_SL_child_v7", "child Span Length",
    "CANTAB_SWM_TE_child_v7", "Total Errors Child",
    "CANTAB_CGT_OPB_child_v7",
        "child Cambridge gambling task (CGT) overall proportion bet",
    "CANTAB_RVPA_child_v7", "Rapid Visual Information Processing (RVP) A (prime) child",
    "TIM_totsc_v7", "This is Me (TIM) child total score",
    "STAIC_st_anx_v7", "state anxiety score",
    "STAIC_tr_anx_v7", "trait anxiety score",
    "DLSS_tsc_v7", "Daily Life Stressors (DLSS) total score",
    "TROG2_tot_correct_v7", "sum of all correct blocks",
    "RCFT_recall_v7", "Immediate recall after 3 minutes",
    "ANA_edu3_cg_v7", "Highest education primary caregiver",
    "CBCL_totsc_cg_v7", "primary caregiver total (sum of all items) score",
    "ADHDRS_aco_sumsc_cg_v7",
        "primary caregiver total ADHD + conduct disorder score",
    "ADHDRS_odd_sumsc_cg_v7", "primary caregiver conduct score",
    "ADHDRS_ih_sumsc_cg_v7",
        "primary caregiver impulsivity and hyperactivity scores",
    "ADHDRS_ia_sumsc_cg_v7",
        "primary caregiver total ADHD (without conduct disorder) score",
    "ADHDRS_attn_sumsc_cg_v7", "primary caregiver attention score",
    "HOME_tot_v7", "Total score",
    "PSP_sc_cg_v7", "PSP score of the primary caregiver",
    "SDQ_tot_cg_v7", "primary caregiver total problems score",
    "SRS_totr_t_v7", "teacher-rated total raw score",
    "CCC2_tot_t_v7", "teacher-rated total score",
    "BRIEF_emoc_aka_cg_v7", "emotional control subscale primary caregiver",
    "BRIEF_ereg_aka_cg_v7",
        "emotional regulation (flexibility+emotional control) index score primary caregiver",
    "BRIEF_flex_aka_cg_v7", "flexibility subscale primary caregiver",
    "BRIEF_inhib_aka_cg_v7", "inhibition subscale primary caregiver",
    "BRIEF_init_aka_cg_v7", "Initiation subscale primary caregiver",
    "BRIEF_mcog_aka_cg_v7",
        "metacognition (initiation, working memory, planning and organization, organization of materials and task monitor) index score primary caregiver",
    "BRIEF_orgm_aka_cg_v7", "organization of materials subscale primary caregiver",
    "BRIEF_plan_aka_cg_v7", "planning and organization subscale primary caregiver",
    "BRIEF_selfmon_aka_cg_v7", "self monitor subscale primary caregiver",
    "BRIEF_taskmon_aka_cg_v7", "task monitor subscale primary caregiver",
    "BRIEF_totsc_aka_cg_v7",
        "Global Executive Composite (GEC) primary caregiver",
    "BRIEF_totsc_aka_t_v7",
        "Global Executive Composite (GEC) teacher",
    "BRIEF_wm_aka_cg_v7", "working memory subscale primary caregiver",
    "BRIEF_wm_aka_t_v7", "working memory subscale teacher",
    "BRIEF_breg_aka_t_v7",
        "behavioral regulation (self monitor + inhibition) index score teacher",
    "BRIEF_breg_aka_cg_v7",
        "behavioral regulation (self monitor + inhibition) index score primary caregiver",
    "BRIEF_emoc_aka_t_v7", "emotional control subscale teacher",
    "BRIEF_ereg_aka_t_v7",
        "emotional regulation (flexibility+emotional control) index score teacher",
    "BRIEF_flex_aka_t_v7", "flexibility subscale teacher",
    "BRIEF_inhib_aka_t_v7", "inhibition subscale teacher",
    "BRIEF_init_aka_t_v7", "Initiation subscale teacher",
    "BRIEF_mcog_aka_t_v7",
        "metacognition (initiation, working memory, planning and organization, organization of materials and task monitor) index score teacher",
    "BRIEF_orgm_aka_t_v7", "organization of materials subscale teacher",
    "BRIEF_plan_aka_t_v7", "planning and organization subscale teacher",
    "BRIEF_selfmon_aka_t_v7", "self monitor subscale teacher",
    "BRIEF_taskmon_aka_t_v7", "task monitor subscale teacher"
)

canonical_table1_label <- function(key, description, suffix)
{
    short <- instrument_names |>
        filter(test_key == key) |>
        pull(short_instrument)

    if (length(short) != 1L || is.na(short)) {
        stop("Missing canonical Table 1 instrument label for: ", key)
    }

    paste0(short, ": ", description, " ", suffix)
}

wrap_cell <- function(x, width = 28)
{
    x <- as.character(x)
    x[is.na(x)] <- ""

    map_chr(x, function(one) {
        if (one == "") {
            return("")
        }

        leading <- str_extract(one, "^\\s*")
        body <- str_trim(one)
        if (body == "") {
            return("")
        }

        wrapped <- str_wrap(body, width = width)
        if (leading == "") {
            return(wrapped)
        }

        paste0(leading, str_replace_all(wrapped, "\n", paste0("\n", leading)))
    })
}

wrap_summary_cell <- function(x, width = 20)
{
    x <- as.character(x)
    x[is.na(x)] <- ""

    x |>
        str_replace_all("; ", ";\n") |>
        wrap_cell(width = width)
}

## Read and prepare data.

ccc2_path <- resolve_private_input_path("VIA_CCC2_PATH", "corrected CCC-2 scores")
sav_dat <- read_baseline(raw_main_path, raw_breg_path, ccc2_path) |>
    select(-starts_with("In"), -famlbnr)

sav_dat <- clean_known_coded_missing(sav_dat)

predictors_time_tib <- readr::read_csv(predictor_time_path, show_col_types = FALSE)
stopifnot(all(c("predictor", "test") %in% names(predictors_time_tib)))

candidate_vars <- predictors_time_tib$predictor
stopifnot(length(candidate_vars) == 80L, !anyDuplicated(candidate_vars),
          setequal(candidate_vars, predictor_descriptions$predictor))

missing_vars <- setdiff(c(candidate_vars, "CGAS_v7", "CGASx_v11"), names(sav_dat))
if (length(missing_vars) > 0L) {
    stop("Missing table variables: ", paste(missing_vars, collapse = ", "))
}

candidate_missing_count <- rowSums(is.na(sav_dat[, candidate_vars, drop = FALSE]))

education_levels <- c(
    primary = "Primary/lower secondary",
    secondary = "Upper secondary, vocational, short-cycle tertiary",
    degree = "Bachelor degree, equivalent or higher"
)

dat <- sav_dat |>
    mutate(
        HRS_group = derive_hrs_group(HRS_spss),
        sex = derive_sex(Sex_child),
        education = as_label_factor(ANA_edu3_cg_v7),
        cgas11 = to_numeric(CGASx_v11),
        cgas11_le60 = !is.na(cgas11) & cgas11 <= 60,
        n_missing_candidate_predictors = candidate_missing_count,
        any_candidate_predictor_missing = n_missing_candidate_predictors > 0
    )

stopifnot(!anyNA(dat$sex), setequal(na.omit(dat$education), education_levels))
analysis_dat <- filter(dat, !is.na(cgas11))

source_n <- count_by_group(dat)
analysis_n <- count_by_group(analysis_dat)
missing_outcome_n <- source_n - analysis_n

expected_source_n <- c(Overall = 522, `FHR-SZ` = 202, `FHR-BP` = 120, Controls = 200)
expected_analysis_n <- c(Overall = 452, `FHR-SZ` = 173, `FHR-BP` = 104, Controls = 175)
expected_missing_outcome_n <- c(Overall = 70, `FHR-SZ` = 29, `FHR-BP` = 16, Controls = 25)
expected_events_n <- c(Overall = 122, `FHR-SZ` = 66, `FHR-BP` = 30, Controls = 26)

observed_events_n <- split_by_group(analysis_dat) |>
    map_int(\(x) sum(x$cgas11_le60, na.rm = TRUE))

known_count_checks <- list(
    source_n = identical(as.integer(source_n), as.integer(expected_source_n)),
    analysis_n = identical(as.integer(analysis_n), as.integer(expected_analysis_n)),
    missing_outcome_n = identical(as.integer(missing_outcome_n),
                                  as.integer(expected_missing_outcome_n)),
    events_n = identical(as.integer(observed_events_n), as.integer(expected_events_n))
)

if (!all(unlist(known_count_checks))) {
    print(list(
        observed_source_n = source_n,
        expected_source_n = expected_source_n,
        observed_analysis_n = analysis_n,
        expected_analysis_n = expected_analysis_n,
        observed_missing_outcome_n = missing_outcome_n,
        expected_missing_outcome_n = expected_missing_outcome_n,
        observed_events_n = observed_events_n,
        expected_events_n = expected_events_n
    ))
    stop("Known-count check failed; inspect coding before using generated tables.")
}

## Main Table 1

main_rows <- list(
    section_row("Source cohort and analysis availability"),
    make_row("value", "Enrolled source cohort, No.", map_chr(source_n, fmt_int)),
    make_row(
        "value",
        "Missing age-11 CGAS, No./enrolled No. (%)",
        map2_chr(missing_outcome_n, source_n, fmt_n_pct)
    ),
    make_row(
        "value",
        "Included in analysis, No./enrolled No. (%)",
        map2_chr(analysis_n, source_n, fmt_n_pct)
    ),

    section_row("Baseline characteristics in the analysis set"),
    binary_row(analysis_dat, "Female sex, No./total No. (%)", "sex", "Female"),
    binary_row(analysis_dat, "Male sex, No./total No. (%)", "sex", "Male"),
    continuous_row(analysis_dat, "Age-7 CGAS score, median [IQR]",
                   "CGAS_v7", digits = 1),
    section_row("Highest education of primary caregiver, No./total No. (%)"),
    binary_row(analysis_dat, "  Primary/lower secondary", "education", education_levels[["primary"]]),
    binary_row(analysis_dat, "  Upper secondary, vocational, short-cycle tertiary",
               "education", education_levels[["secondary"]]),
    binary_row(analysis_dat, "  Bachelor’s degree, equivalent, or higher",
               "education", education_levels[["degree"]]),

    section_row("Age-7 cognitive- and behavioral-instrument scores in the analysis set"),
    continuous_row(analysis_dat,
                   canonical_table1_label("Kodning", "Coding child raw score,",
                                          "median [IQR]"),
                   "WISC_code_rsc_child_v7", digits = 1),
    continuous_row(analysis_dat,
                   canonical_table1_label("Bogstav_tal_rangordning",
                                          "LNS child raw score,", "median [IQR]"),
                   "WISC_lns_rsc_child_v7", digits = 1),
    continuous_row(analysis_dat,
                   canonical_table1_label("DLSS", "total score,", "median [IQR]"),
                   "DLSS_tsc_v7", digits = 1),
    continuous_row(analysis_dat,
                   canonical_table1_label("STAICH", "trait anxiety score,",
                                          "median [IQR]"),
                   "STAIC_tr_anx_v7", digits = 1),
    continuous_row(analysis_dat,
                   canonical_table1_label("SDQ",
                                          "primary caregiver total problems score,",
                                          "median [IQR]"),
                   "SDQ_tot_cg_v7", digits = 1),
    continuous_row(analysis_dat,
                   canonical_table1_label("ADHDRS",
                                          "primary caregiver total ADHD + conduct disorder score,",
                                          "median [IQR]"),
                   "ADHDRS_aco_sumsc_cg_v7", digits = 1),
    continuous_row(analysis_dat,
                   canonical_table1_label("SRS", "teacher-rated total raw score,",
                                          "median [IQR]"),
                   "SRS_totr_t_v7", digits = 1),
    continuous_row(analysis_dat,
                   canonical_table1_label("BRIEF",
                                          "Global Executive Composite (GEC) primary caregiver,",
                                          "median [IQR]"),
                   "BRIEF_totsc_aka_cg_v7", digits = 1),

    section_row("Outcome and predictor completeness in the analysis set"),
    continuous_row(analysis_dat, "Age-11 CGAS score, median [IQR]",
                   "CGASx_v11", digits = 1),
    make_row(
        "value",
        "CGAS ≤ 60, No./analysis-set No. (%)",
        group_values(analysis_dat, \(x) fmt_n_pct(sum(x$cgas11_le60, na.rm = TRUE), nrow(x)))
    ),
    make_row(
        "value",
        "Any candidate predictor missing before imputation, No./analysis-set No. (%)",
        group_values(analysis_dat, \(x) fmt_n_pct(sum(x$any_candidate_predictor_missing,
                                                     na.rm = TRUE), nrow(x)))
    ),
    make_row(
        "value",
        "No. of missing candidate predictors before imputation, median [IQR]",
        group_values(analysis_dat, \(x) fmt_median_iqr(x$n_missing_candidate_predictors,
                                                       digits = 0))
    )
)

main_table <- bind_rows(main_rows)
main_ft <- main_table |>
    select(-row_type) |>
    flextable() |>
    set_caption("Table 1. Baseline Characteristics and Analysis Availability by Familial Risk Group") |>
    set_header_labels(
        characteristic = "Characteristic",
        overall = paste0("Overall\nN = ", fmt_int(analysis_n[["Overall"]])),
        fhr_sz = paste0("FHR-SZ\nN = ", fmt_int(analysis_n[["FHR-SZ"]])),
        fhr_bp = paste0("FHR-BP\nN = ", fmt_int(analysis_n[["FHR-BP"]])),
        controls = paste0("Controls\nN = ", fmt_int(analysis_n[["Controls"]]))
    ) |>
    theme_booktabs() |>
    set_table_properties(layout = "fixed", width = 1) |>
    bold(part = "header") |>
    align(j = 1, align = "left", part = "all") |>
    align(j = 2:5, align = "right", part = "all") |>
    valign(valign = "top", part = "all") |>
    fontsize(size = 8.5, part = "all") |>
    padding(padding = 1, part = "all") |>
    width(j = 1, width = 2.5) |>
    width(j = 2:5, width = 1.0)

section_rows <- which(main_table$row_type == "section")
for (i in section_rows) {
    main_ft <- main_ft |>
        merge_at(i = i, j = 1:5, part = "body") |>
        bold(i = i, part = "body") |>
        bg(i = i, bg = "#F2F2F2", part = "body")
}

main_ft <- main_ft |>
    add_footer_lines(values = c(
        "Baseline summaries use available observations before imputation among children with age-11 CGAS scores. Predictor completeness refers to the 80 candidates. eTable 1 describes the tests and eTable 2 reports missing counts. Percentages may not sum to 100% because of rounding.",
        "Abbreviations: CGAS, Children’s Global Assessment Scale; FHR-BP, familial high risk of bipolar disorder; FHR-SZ, familial high risk of schizophrenia spectrum disorder; GEC, global executive composite; IQR, interquartile range; LNS, letter-number sequencing; BRIEF, Behavior Rating Inventory of Executive Function; DLSS, Daily Life Stressors Scale; mADHD-RS, modified ADHD Rating Scale; SDQ, Strengths and Difficulties Questionnaire; SRS, Social Responsiveness Scale; STAICH, State-Trait Anxiety Inventory for Children; WISC-IV, Wechsler Intelligence Scale for Children, Fourth Edition."
    )) |>
    padding(padding = 1, part = "footer") |>
    fontsize(size = 7.5, part = "footer")

## Supplementary Table 2

predictor_meta <- predictors_time_tib |>
    mutate(test_key = as.character(test)) |>
    left_join(instrument_names, by = "test_key") |>
    left_join(predictor_descriptions, by = "predictor")

stopifnot(nrow(predictor_meta) == 80L, !anyNA(predictor_meta$short_instrument),
          !anyNA(predictor_meta$canonical_description))

supp_table <- predictor_meta |>
    mutate(
        predictor_label = case_when(
            test_key %in% c("sex", "Risk_status") ~ canonical_description,
            short_instrument == canonical_description ~ short_instrument,
            TRUE ~ paste0(short_instrument, ": ", canonical_description)
        ),
        overall_summary = map_chr(predictor, \(v) predictor_summary(analysis_dat, v)),
        missing = map_chr(predictor, \(v) missing_summary(analysis_dat, v)),
        fhr_sz_summary = map_chr(predictor, \(v) predictor_summary(
            filter(analysis_dat, HRS_group == "FHR-SZ"), v
        )),
        fhr_bp_summary = map_chr(predictor, \(v) predictor_summary(
            filter(analysis_dat, HRS_group == "FHR-BP"), v
        )),
        controls_summary = map_chr(predictor, \(v) predictor_summary(
            filter(analysis_dat, HRS_group == "Controls"), v
        ))
    ) |>
    transmute(
        Predictor = predictor_label,
        Overall = overall_summary,
        `Missing No. (%)` = missing,
        `FHR-SZ` = fhr_sz_summary,
        `FHR-BP` = fhr_bp_summary,
        Controls = controls_summary
    )

supp_table_docx <- supp_table |>
    mutate(
        Predictor = wrap_cell(Predictor, width = 42),
        Overall = wrap_summary_cell(Overall, width = 18),
        `Missing No. (%)` = wrap_cell(`Missing No. (%)`, width = 11),
        `FHR-SZ` = wrap_summary_cell(`FHR-SZ`, width = 18),
        `FHR-BP` = wrap_summary_cell(`FHR-BP`, width = 18),
        Controls = wrap_summary_cell(Controls, width = 18)
    )

supp_ft <- supp_table_docx |>
    flextable() |>
    set_caption("eTable 2. Distributions and Missingness of Candidate Predictors in the Analysis Set") |>
    set_header_labels(
        Overall = paste0("Overall (N = ", analysis_n[["Overall"]], ")"),
        `Missing No. (%)` = "Missing, No./N (%)",
        `FHR-SZ` = paste0("FHR-SZ (N = ", analysis_n[["FHR-SZ"]], ")"),
        `FHR-BP` = paste0("FHR-BP (N = ", analysis_n[["FHR-BP"]], ")"),
        Controls = paste0("Controls (N = ", analysis_n[["Controls"]], ")")
    ) |>
    theme_booktabs() |>
    set_table_properties(layout = "fixed", width = 1, opts_word = list(split = FALSE)) |>
    bold(part = "header") |>
    align(align = "left", part = "all") |>
    valign(valign = "top", part = "all") |>
    fontsize(size = 6.8, part = "all") |>
    padding(padding = 1.5, part = "all") |>
    width(j = "Predictor", width = 3.50) |>
    width(j = "Overall", width = 1.05) |>
    width(j = "Missing No. (%)", width = 0.70) |>
    width(j = c("FHR-SZ", "FHR-BP", "Controls"), width = 1.15) |>
    add_footer_lines(values = c(
        "Summaries are restricted to the analysis set of children with observed age-11 CGAS. Continuous predictors are summarized as median [IQR]. Categorical predictors are summarized as No./total No. (%) among nonmissing values. Missingness is No./analysis-set No. (%) before imputation.",
        "Each Predictor entry combines a short instrument name with the variable description used in eTable 1 so the row can be cross-referenced there for the full instrument name, citations, and the complete list of selected variables. Sex and familial-risk status are model covariates not listed as instruments in eTable 1."
    )) |>
    fontsize(size = 7, part = "footer")

## eTable 4. Compare observed baseline values before imputation.

follow_up_column <- function(x)
{
    ## Suppress small cells as in the original follow-up comparison.
    n_pct <- function(y) {
        n <- sum(!is.na(y))
        k <- sum(y, na.rm = TRUE)
        stopifnot(n >= 30L)
        if (min(k, n - k) < 5L) return("Suppressed")
        fmt_n_pct(k, n)
    }

    score <- function(y, digits = 1) {
        n <- sum(!is.na(y))
        if (n < 30L) return("Insufficient data")
        paste0(fmt_median_iqr(y, digits), " (n = ", n, ")")
    }

    c(
        "Sex and familial risk group, No./total No. (%)" = "",
        "Female sex" = n_pct(x$sex == "Female"),
        "Familial high risk of schizophrenia spectrum disorder" = n_pct(x$HRS_group == "FHR-SZ"),
        "Familial high risk of bipolar disorder" = n_pct(x$HRS_group == "FHR-BP"),
        "Population-based controls" = n_pct(x$HRS_group == "Controls"),

        "Highest educational level of primary caregiver, No./total No. (%)" = "",
        "Primary or lower secondary" = n_pct(x$education == education_levels[["primary"]]),
        "Upper secondary, vocational or short-cycle tertiary" =
            n_pct(x$education == education_levels[["secondary"]]),
        "Bachelor’s degree, equivalent qualification, or higher" =
            n_pct(x$education == education_levels[["degree"]]),

        "Selected age-7 scores, median [IQR] (No. observed)" = "",
        "WISC-IV Coding" = score(x$WISC_code_rsc_child_v7),
        "WISC-IV Letter-Number Sequencing" = score(x$WISC_lns_rsc_child_v7),
        "Daily Life Stressors Scale" = score(x$DLSS_tsc_v7),
        "Trait anxiety (STAICH)" = score(x$STAIC_tr_anx_v7),
        "SDQ, caregiver total problems score" = score(x$SDQ_tot_cg_v7),
        "mADHD-RS, primary caregiver total ADHD + conduct disorder score" =
            score(x$ADHDRS_aco_sumsc_cg_v7),
        "SRS, teacher total raw score" = score(x$SRS_totr_t_v7),
        "BRIEF, caregiver Global Executive Composite" = score(x$BRIEF_totsc_aka_cg_v7),
        "CCC-2, teacher total score" = score(x$CCC2_tot_t_v7),

        "Completeness of the 80 candidate predictors before imputation" = "",
        "At least 1 missing predictor, No./total No. (%)" = n_pct(x$any_candidate_predictor_missing),
        "No. of missing predictors, median [IQR]" = score(x$n_missing_candidate_predictors, digits = 0)
    )
}

missing_dat <- filter(dat, is.na(cgas11))
observed <- follow_up_column(analysis_dat)
follow_up_table <- tibble(
    `Age-7 characteristic` = names(observed),
    "Age-11 CGAS observed (n = {nrow(analysis_dat)})" := unname(observed),
    "Age-11 CGAS missing (n = {nrow(missing_dat)})" := unname(follow_up_column(missing_dat))
)

follow_up_ft <- follow_up_table |>
    mutate(across(-1, \(x) str_replace(x, " [(]n = ", "\n(n = "))) |>
    flextable() |>
    set_caption("eTable 4. Age-7 Characteristics by Availability of Age-11 CGAS Scores") |>
    theme_booktabs() |>
    bold(part = "header") |>
    fontsize(size = 9, part = "all") |>
    padding(padding = 3, part = "all") |>
    width(j = 1, width = 3.1) |>
    width(j = 2:3, width = 1.65)

for (i in which(observed == "")) {
    follow_up_ft <- follow_up_ft |>
        merge_at(i = i, j = 1:3) |>
        bold(i = i)
}

## Save outputs

main_docx_path <- file.path(out_dir, "table1_jama_baseline_characteristics.docx")
supp_docx_path <- file.path(out_dir, "supplementary_table2_candidate_predictors.docx")
combined_docx_path <- file.path(out_dir, "table1_and_supplementary_table2.docx")
main_csv_path <- file.path(out_dir, "table1_jama_baseline_characteristics.csv")
supp_csv_path <- file.path(out_dir, "supplementary_table2_candidate_predictors.csv")
follow_up_csv_path <- file.path(out_dir, "supplementary_table4_follow_up.csv")
follow_up_docx_path <- file.path(out_dir, "supplementary_table4_follow_up.docx")

readr::write_csv(select(main_table, -row_type), main_csv_path)
readr::write_csv(supp_table, supp_csv_path)
readr::write_csv(follow_up_table, follow_up_csv_path)

flextable::save_as_docx(main_ft, path = main_docx_path)

landscape <- officer::prop_section(page_size = officer::page_size(orient = "landscape"))

flextable::save_as_docx(supp_ft, path = supp_docx_path, pr_section = landscape)
flextable::save_as_docx(main_ft, supp_ft, path = combined_docx_path, pr_section = landscape)
flextable::save_as_docx(follow_up_ft, path = follow_up_docx_path)

message("Known-count checks passed.")
message("Wrote: ", main_docx_path)
message("Wrote: ", supp_docx_path)
message("Wrote: ", combined_docx_path)
message("Wrote: ", main_csv_path)
message("Wrote: ", supp_csv_path)
message("Wrote: ", follow_up_docx_path)
message("Wrote: ", follow_up_csv_path)
