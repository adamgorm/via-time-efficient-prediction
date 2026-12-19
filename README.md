# Time-Efficient Prediction of Functional Impairment in Children at Familial High Risk and Controls

R code for the analyses in the manuscript, using data from the Danish High Risk and Resilience Study (VIA). Access to participant-level data is restricted under Danish law and the GDPR.

## Software

The analysis used R 4.4.2 with brms 2.23.0, rstan 2.32.7, projpred 2.10.0, mice 3.19.0, BART 2.9.10, tidyverse, flextable and patchwork.

## Running the analysis

Set the input file paths as specified in [02_prepare_data.R](code/02_prepare_data.R).

Run the following commands from the repository root.

```bash
cd code

bash 01_run_model_search.sh
bash 05_run_projection_oof_exports.sh
Rscript --vanilla 07_pool_projection_auc_by_seed.R
Rscript --vanilla 08_combine_projection_auc.R
Rscript --vanilla 09_plot_projection_auc.R
Rscript --vanilla 10_table_projection_auc.R
Rscript --vanilla 11_plot_predictor_order.R
Rscript --vanilla 12_representative_45min_set.R

bash 13_run_bart_oof_exports.sh
Rscript --vanilla 15_pool_bart_auc_by_seed.R
Rscript --vanilla 16_combine_bart_auc.R
Rscript --vanilla 17_plot_bart_comparison.R
Rscript --vanilla 18_calibration_oof.R
Rscript --vanilla 19_prepare_pairwise_exclusion_inputs.R
Rscript --vanilla 20_pairwise_exclusion_figure.R
Rscript --vanilla 21_generate_jama_table1_supp_table2.R
Rscript --vanilla 22_summarise_predictions.R
```

Results are saved in `code/output/v14/`.
