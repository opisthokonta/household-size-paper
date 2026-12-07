

library(fs)
library(dplyr)
library(tidyr)
library(forcats)
library(purrr)
library(broom)
library(metafor)
library(patchwork)
library(stringr)
library(xtable)
library(openxlsx)
library(nanoparquet)


source('model_hh_size_dependence.R')

# Run parameters ----

FNAME_FORREST_PLOT <- 'plt_forest_combined.png'
FNAME_ETA_OUTBREAK_LATEX <- 'tab_meta_analysis_eta_outbreak.txt'
FNAME_ETA_OUTBREAK_SENSITIVIT_LATEX <- 'tab_meta_analysis_eta_outbreak_sensitivity.txt'
FNAME_THETA_OUTBREAK_LATEX <- 'tab_meta_analysis_theta.txt'
FNAME_ETA_OUTBREAK_LATEX_EXP <- 'tab_meta_analysis_eta_outbreak_exponential.txt'
  
FNAME_DESCRIPTIVES_ALL_MODEL_RESULTS_XLSX <- 'all_model_results_descriptives.xlsx' # Excel file with all parameter estimates from the individual models.

RUN_MODEL_DIAGNOSTICS <- TRUE

cfg <- config::get() # Load configuration file with base folder path.

MODEL_DIAGNOSTICS_FOLDER <- 'model fit diagnostics'
RESULTS_FOLDER <- 'results'

# Load data ----
#base_path <- path('C:', 'Users', 'jcli', 'OneDrive - Folkehelseinstituttet', 'HOUSEHOLD SAR', 'ChainBinomialTools', 'model comparison')
base_path <- path(cfg$base_path)
data_path <- path(base_path, 'data') # where final_size_db_v_1_0.parquet is found.
result_path <- path(base_path, 'household size analysis', RESULTS_FOLDER) # where the output plots and tables are saved.
model_diagnostics_path <- path(base_path, 'household size analysis', MODEL_DIAGNOSTICS_FOLDER)

dta_all <- read_parquet(path(data_path, 'final_size_db_v_1_0.parquet'))

# Prepare data ---- 

cohort_to_case_ascertained <- function(df){
  
  df |> 
    filter(S0 >= 2,
           Ifinal >= 1) |>
    mutate(I0 = 1,
           S0 = S0 - 1,
           Ifinal = pmax(0, (Ifinal - 1))) -> df_res
  
  stopifnot(all(df_res$Ifinal <= df_res$S0))
  stopifnot(all(df_res$Ifinal >= 0))
  

  return(df_res)  
}


dta_all |> 
  filter(data_type %in% c('cohort', 'pseudo case ascertained')) |> 
  group_by(publication, data_set) |> 
  cohort_to_case_ascertained() |> 
  ungroup() -> dta_cohorts_subsetted


dta_all |> 
  filter(data_type == 'case ascertained') |> 
  bind_rows(dta_cohorts_subsetted) |> 
  mutate(data_set = ifelse(is.na(data_set), '', data_set)) -> dta_all_processed00


# Further aggregate the datasets from Beale et al 2020 (seasonal coronaviruses)
dta_beale_2020 <- dta_all_processed00 |> 
  filter(publication == 'Beale, et al. (2020)') |> 
  group_by(publication, disease, data_type, I0, S0, Ifinal) |> 
  summarise(N=sum(N), .groups = 'drop') |> 
  mutate(data_set = '')

dta_all_processed00 |> 
  filter(publication != 'Beale, et al. (2020)') |> 
  bind_rows(dta_beale_2020) -> dta_all_processed01


stopifnot(nrow(dta_all_processed01) < nrow(dta_all))

unique(dta_all$publication)


# Add grouping variable 
dta_all_processed01 |> 
  mutate(analysis_group = ifelse(disease == 'Influenza', 'Influenza', 'NA')) |> 
  mutate(analysis_group = ifelse(disease == 'COVID-19', 'SARS-CoV-2, early studies', analysis_group)) |> 
  mutate(analysis_group = ifelse((publication == 'House, et al. (2022)' & data_set %in% sprintf('Tranche %d', 4:12)) |
           (publication == 'Ji, et al. (2023)' & data_set == 'Phase II') |
           (publication == 'Kleynhans, et al. (2023)')  | 
           (publication == 'Prunas, et al. (2022)')  | 
           (publication == 'Sachdev, et al. (2022)')  | 
           (publication == 'Song, et al. (2022)')  | 
           (publication == 'Toth, et al. (2024)'), 'SARS-CoV-2, later studies', analysis_group)) |> 
  mutate(analysis_group = ifelse(analysis_group == 'NA', 'Other', analysis_group)) -> dta_all_processed02


# For Other diseases, add disease name into data_set variable. 
# The data_set variable happen to be empty in these data sets.
dta_all_processed02 |> 
  mutate(data_set = ifelse(analysis_group == 'Other', disease, data_set)) -> dta_all_processed03


# Remove some data sets 
# because they no variation in data sets or have too few households or problems with 
# model fitting because of little data and few cases.
# Incidentally, these are all influenza data sets. 

dta_all_processed03 |> 
  filter(!(publication == 'Cauchemez, et al. (2014)' & data_set == 'B, 2008')) |> # Almost no cases, model not identifiable. 
  filter(!(publication == 'Cauchemez, et al. (2014)' & data_set == 'H3N2, 2008')) |> # Almost no cases, model not identifiable. 
  filter(!(publication == 'Longini, et al. (1982)' & data_set == 'Households without children')) |> # Model not identifiable.
  filter(!(publication == 'Nishiura, et al.(2007)' & data_set == 'Influenza A (H2N2) Osaka 1957')) |> # Only households of size 3.
  filter(!(publication == 'Peltola, et al. (2011)')) |> # Only 6 households.
  # Only households of size 3.
  filter(!(publication == 'Sugiyama (1960)')) -> dta_all_processed



dta_all_processed |> 
  distinct(analysis_group, disease, publication, data_set) #|> View()


# Fit models ----

datasets <- dta_all_processed |> distinct(analysis_group, disease, publication, data_set)
n_datasets <- nrow(datasets)

all_mod_res_list <- vector(mode = 'list', length = n_datasets)
all_mod_res_list_exp <- vector(mode = 'list', length = n_datasets)

for (ii in 1:n_datasets){
  
  cur_publ <- datasets[ii, 'publication']
  cur_ds <- datasets[ii, 'data_set']
  
  if (cur_ds == ''){
    model_name <- sprintf('%s', cur_publ)
  } else {
    model_name <- sprintf('%s %s', cur_publ, cur_ds)
  }
  
  print(model_name)

  cur_dta <- dta_all_processed |> filter(publication == cur_publ & data_set == cur_ds)
  
  fit_model_res <- fit_hh_model(df = cur_dta, n_minus_1 = TRUE, ip_model = 'constant', model_name = model_name)
  fit_model_res_exp <- fit_hh_model(df = cur_dta, n_minus_1 = TRUE, ip_model = 'exponential', model_name = model_name)
  
  
  # add some additional stuff to the model fit object.
  fit_model_res$dataset <- cur_ds
  fit_model_res$publication <- cur_publ
  fit_model_res$analysis_group <- datasets[ii, 'analysis_group']
  
  fit_model_res_exp$dataset <- cur_ds
  fit_model_res_exp$publication <- cur_publ
  fit_model_res_exp$analysis_group <- datasets[ii, 'analysis_group']
  
  
  all_mod_res_list[[ii]] <- fit_model_res
  all_mod_res_list_exp[[ii]] <- fit_model_res_exp
  
  
  if (RUN_MODEL_DIAGNOSTICS){
    # Only run on the model with constant infectious period. 
    fname <- sprintf('model - %s.html', model_name)
    
    rmarkdown::render(input = fs::path(base_path, 'household size analysis', 'model_fit_diagnostics.Rmd'),
                      output_file = fs::path(model_diagnostics_path, fname),
                      params = list(model_fit = fit_model_res),
                      quiet = TRUE)
  }

}


# Make all modelling results into data frame for further analysis.
all_mod_res_df <- bind_rows(map(all_mod_res_list, .f = model_fit_df))
all_mod_res_exp_df <- bind_rows(map(all_mod_res_list_exp, .f = model_fit_df))

# Meta analysis (eta) ----

all_mod_res_df |> 
  filter(analysis_group == 'Influenza',
         parameter == 'eta') -> all_mod_res_influenza_df_eta

all_mod_res_df |> 
  filter(analysis_group == 'SARS-CoV-2, early studies',
         parameter == 'eta') -> all_mod_res_sc2early_df_eta

all_mod_res_df |> 
  filter(analysis_group == 'SARS-CoV-2, later studies',
         parameter == 'eta') -> all_mod_res_sc2later_df_eta

all_mod_res_df |> 
  filter(analysis_group == 'Other',
         parameter == 'eta') -> all_mod_res_other_df_eta

meta_analysis_res_influenza <- meta_analysis(all_mod_res_influenza_df_eta)
meta_analysis_res_sc2early <- meta_analysis(all_mod_res_sc2early_df_eta)
meta_analysis_res_sc2later <- meta_analysis(all_mod_res_sc2later_df_eta)
meta_analysis_res_other <- meta_analysis(all_mod_res_other_df_eta)


# Forest plots (eta) ----

text_size <- 25
plot(meta_analysis_res_influenza$plt +
       labs(title = '~~ Influenza ~~')) +
  theme(text = element_text(size = text_size)) -> plt_forest_influenza


plot(meta_analysis_res_sc2early$plt +
       labs(title = '~~ SARS-CoV-2, early studies ~~')) +
  theme(text = element_text(size = text_size)) -> plt_forest_sc2early


plot(meta_analysis_res_sc2later$plt +
       labs(title = '~~ SARS-CoV-2, later studies ~~'))+
  theme(text = element_text(size = text_size))  -> plt_forest_sc2later


plot(meta_analysis_res_other$plt +
       labs(title = '~~ Other ~~')) +
  theme(text = element_text(size = text_size)) -> plt_forest_other


# Layout, using the number of studies (y-axis length) as guide.
ww <- 1
new_layout <- c(area(t = 1, l = 1, b = 38, r = ww), # Influenza
                area(t = 40, l = 1, b = 40+7, r = ww), # Other
                area(t = 1, l = ww + 1, b = 31, r = ww + ww),# COVID early
                area(t = 33, l = ww + 1, b = 33+15, r = ww + ww)) # Covid later


plot(new_layout)

plt_forest_combined <- plt_forest_influenza + plt_forest_other + plt_forest_sc2early + plt_forest_sc2later
plt_forest_combined <- plt_forest_combined + plot_layout(design = new_layout, axes = 'collect_x') 

plt_forest_combined    
            
ggsave(filename = path(result_path, FNAME_FORREST_PLOT), plt_forest_combined, height = 20, width = 28)



# Meta analysis, sensitivity analysis (eta) ----

# Plot meta analysis model diagnostics / influence statistics.
plot(influence(meta_analysis_res_influenza$rma_res))
plot(influence(meta_analysis_res_sc2early$rma_res))
plot(influence(meta_analysis_res_sc2later$rma_res))
plot(influence(meta_analysis_res_other$rma_res))


bind_cols(all_mod_res_influenza_df_eta, as.data.frame((influence(meta_analysis_res_influenza$rma_res)[[1]]))) |> 
  mutate(II = 1:n()) #|> View()


bind_cols(all_mod_res_sc2early_df_eta, as.data.frame((influence(meta_analysis_res_sc2early$rma_res)[[1]]))) |> 
  mutate(II = 1:n()) #|> View()


bind_cols(all_mod_res_sc2later_df_eta, as.data.frame((influence(meta_analysis_res_sc2later$rma_res)[[1]]))) |> 
  mutate(II = 1:n()) #|> View()

bind_cols(all_mod_res_other_df_eta, as.data.frame((influence(meta_analysis_res_other$rma_res)[[1]]))) |> 
  mutate(II = 1:n()) #|> View()


# Influential studies, influenza:
# Hsu et al (2014), number 9, probably because of extremely large sample size, and large estimate (0.98)
# Nishiura et al (2007) - Influenza B, Osaka, number 12, probably because very low estimate (-0.66)

# SARS-CoV-2, earlier studies:
# ---Study 21 (Tibebu 2021) seem to be influential.--- not anymore
# Study 6 - Dutta 2020 - Fairly precise and low eta 


# SARS-CoV-2, later studies:
# Study 13 (House 2022, tranche 12) seem to be influential.

# model_name to exclude
to_exclude_influenza <- c('Hsu, et al. (2014)', 'Nishiura, et al.(2007) Influenza B Osaka 1961')
to_exclude_sc2early <- 'Dutta, et al. (2020)' #'Tibebu et al (2021)'
to_exclude_sc2later <- 'House, et al. (2022) Tranche 12'

all_mod_res_influenza_df_eta |> 
  filter(!model %in% to_exclude_influenza) -> all_mod_res_influenza_df_eta_sensitivity

all_mod_res_sc2early_df_eta |> 
  filter(!model %in% to_exclude_sc2early) -> all_mod_res_sc2early_df_eta_sensitivity

all_mod_res_sc2later_df_eta |> 
  filter(!model %in% to_exclude_sc2later) -> all_mod_res_sc2later_df_eta_sensitivity

meta_analysis_res_influenza_sensitivity <- meta_analysis(all_mod_res_influenza_df_eta_sensitivity)
meta_analysis_res_sc2early_sensitivity <- meta_analysis(all_mod_res_sc2early_df_eta_sensitivity)
meta_analysis_res_sc2later_sensitivity <- meta_analysis(all_mod_res_sc2later_df_eta_sensitivity)


# Meta analysis, sensitivity, exponential infectious period (eta) ----


all_mod_res_exp_df |> 
  filter(analysis_group == 'Influenza',
         parameter == 'eta') -> all_mod_res_influenza_df_eta_exp

all_mod_res_exp_df |> 
  filter(analysis_group == 'SARS-CoV-2, early studies',
         parameter == 'eta') -> all_mod_res_sc2early_df_eta_exp

all_mod_res_exp_df |> 
  filter(analysis_group == 'SARS-CoV-2, later studies',
         parameter == 'eta') -> all_mod_res_sc2later_df_eta_exp

all_mod_res_exp_df |> 
  filter(analysis_group == 'Other',
         parameter == 'eta') -> all_mod_res_other_df_eta_exp

meta_analysis_res_influenza_exp <- meta_analysis(all_mod_res_influenza_df_eta_exp)
meta_analysis_res_sc2early_exp <- meta_analysis(all_mod_res_sc2early_df_eta_exp)
meta_analysis_res_sc2later_exp <- meta_analysis(all_mod_res_sc2later_df_eta_exp)
meta_analysis_res_other_exp <- meta_analysis(all_mod_res_other_df_eta_exp)



# Meta analysis (theta) ----

ma_theta_influenza <- meta_analysis(all_mod_res_df |> filter(analysis_group == 'Influenza'), param = 'theta')
ma_theta_sc2early <- meta_analysis(all_mod_res_df |> filter(analysis_group == 'SARS-CoV-2, early studies'), param = 'theta')
ma_theta_sc2later <- meta_analysis(all_mod_res_df |> filter(analysis_group == 'SARS-CoV-2, later studies'), param = 'theta')
ma_theta_other <- meta_analysis(all_mod_res_df |> filter(analysis_group == 'Other'), param = 'theta')



# Tables for the paper ----

# Make a couple of columns with confidence intervals and prediction intervals as strings. 
add_ci_string_columns <- function(df){
  df |> 
    rename(pooled_estimate = pred) |> 
    mutate(ci_string = sprintf('(%0.2f - %0.2f)', ci.lb, ci.ub),
           pi_string = sprintf('(%0.2f - %0.2f)', pi.lb, pi.ub),
           est_ci_string = sprintf('%0.2f (%0.2f - %0.2f)', pooled_estimate, ci.lb, ci.ub)) 
}


## Meta analysis results (eta) ----

bind_rows(meta_analysis_res_influenza$rma_res_estimate_df |> mutate(Group = 'Influenza'),
          meta_analysis_res_sc2early$rma_res_estimate_df |> mutate(Group = 'SARS-CoV-2, early studies'),
          meta_analysis_res_sc2later$rma_res_estimate_df |> mutate(Group = 'SARS-CoV-2, later studies'),
          meta_analysis_res_other$rma_res_estimate_df |> mutate(Group = 'Other')) |> 
  add_ci_string_columns() -> tab_meta_anlysis_summary


tab_meta_anlysis_summary |> 
  select(Group, est_ci_string, i2, pi_string) |> 
  mutate(i2 = sprintf('%0.1f%%', i2)) |> 
  xtable(digits = 2, caption = '', label = 'meta_analysis_eta_outbreak') |> 
  print(file = path(result_path, FNAME_ETA_OUTBREAK_LATEX), include.rownames = FALSE)


tab_meta_anlysis_summary |> 
  select(Group, est_ci_string, i2, pi_string) |> 
  knitr::kable(digits = 2, row.names = FALSE)



## Meta analysis results (eta) Sensitivity analysis ----

# The table with sensitivity analysis results.
bind_rows(meta_analysis_res_influenza_sensitivity$rma_res_estimate_df |> mutate(Group = 'Influenza'),
          meta_analysis_res_sc2early_sensitivity$rma_res_estimate_df |> mutate(Group = 'SARS-CoV-2, early studies'),
          meta_analysis_res_sc2later_sensitivity$rma_res_estimate_df |> mutate(Group = 'SARS-CoV-2, later studies')) |> 
  add_ci_string_columns() -> tab_meta_anlysis_summary_sensitivity


tab_meta_anlysis_summary_sensitivity |> 
  select(Group, est_ci_string, i2, pi_string) |> 
  mutate(i2 = sprintf('%0.1f%%', i2)) |> 
  xtable(digits = 2, caption = '', label = 'app-meta_analysis_eta_outbreak_sensitivity') |> 
  print(file = path(result_path, FNAME_ETA_OUTBREAK_SENSITIVIT_LATEX), include.rownames = FALSE)


tab_meta_anlysis_summary_sensitivity |> 
  select(Group, est_ci_string, i2, pi_string) |> 
  knitr::kable(digits = 2, row.names = FALSE)


## Meta analysis results (eta) Sensitivity analysis, exponential infectious period ----

# The table with sensitivity analysis results.
bind_rows(meta_analysis_res_influenza_exp$rma_res_estimate_df |> mutate(Group = 'Influenza'),
          meta_analysis_res_sc2early_exp$rma_res_estimate_df |> mutate(Group = 'SARS-CoV-2, early studies'),
          meta_analysis_res_sc2later_exp$rma_res_estimate_df |> mutate(Group = 'SARS-CoV-2, later studies'),
          meta_analysis_res_other_exp$rma_res_estimate_df |> mutate(Group = 'Other')) |> 
  add_ci_string_columns() -> tab_meta_anlysis_summary_exp


tab_meta_anlysis_summary_exp |> 
  select(Group, est_ci_string, i2, pi_string) |> 
  mutate(i2 = sprintf('%0.1f%%', i2)) |> 
  xtable(digits = 2, caption = '', label = 'app-meta_analysis_eta_outbreak_exponential') |> 
  print(file = path(result_path, FNAME_ETA_OUTBREAK_LATEX_EXP), include.rownames = FALSE)


tab_meta_anlysis_summary_exp |> 
  select(Group, est_ci_string, i2, pi_string) |> 
  knitr::kable(digits = 2, row.names = FALSE)


## Meta analysis results (theta) ----

# For the supplementary table  report of theta, we report exp(theta). 
# untransformed results are reported in the supplementary excel file. 

bind_rows(ma_theta_influenza$rma_res_estimate_df |> mutate(Group = 'Influenza'),
          ma_theta_sc2early$rma_res_estimate_df |> mutate(Group = 'SARS-CoV-2, early studies'),
          ma_theta_sc2later$rma_res_estimate_df |> mutate(Group = 'SARS-CoV-2, later studies'),
          ma_theta_other$rma_res_estimate_df |> mutate(Group = 'Other')) |> 
  mutate(pred = exp(pred),
         ci.lb = exp(ci.lb),
         ci.ub = exp(ci.ub),
         pi.lb = exp(pi.lb),
         pi.ub = exp(pi.ub),) |> 
  add_ci_string_columns() -> tab_meta_anlysis_summary_theta


tab_meta_anlysis_summary_theta |> 
  select(Group, est_ci_string, i2, pi_string) |> 
  mutate(i2 = sprintf('%0.1f%%', i2)) |> 
  xtable(digits = 2, caption = '', label = 'app-meta_analysis_theta') |> 
  print(file = path(result_path, FNAME_THETA_OUTBREAK_LATEX), include.rownames = FALSE)


tab_meta_anlysis_summary_theta |> 
  select(Group, est_ci_string, i2, pi_string) |> 
  knitr::kable(digits = 2, row.names = FALSE)


# Supplemental spreadsheet tables ----


## All parameter estimates and descriptive stats ----

all_mod_res_df |> 
  mutate(estimate = ifelse(parameter == 'theta', exp(estimate), estimate)) |> 
  mutate(ci_lwr = ifelse(parameter == 'theta', exp(ci_lwr), ci_lwr)) |> 
  mutate(ci_upr = ifelse(parameter == 'theta', exp(ci_upr), ci_upr)) |> 
  mutate(parameter = ifelse(parameter == 'theta', 'exp_theta', parameter)) |> 
  mutate(estimate_ci_string = sprintf('% .2f (% .2f - %.2f)', estimate, ci_lwr, ci_upr)) -> df_parmeter_estimates_combined
  

# Useful if using latex/markdown.
df_parmeter_estimates_combined |> 
  select(analysis_group, model, parameter, estimate_ci_string) |> 
  pivot_wider(names_from = 'parameter', values_from = 'estimate_ci_string') 
  

df_parmeter_estimates_combined |> 
  select(analysis_group, model, parameter, estimate, ci_lwr, ci_upr) |> 
  pivot_wider(names_from = 'parameter', values_from = c('estimate', 'ci_lwr', 'ci_upr')) |> 
  arrange(analysis_group) -> df_parmeter_estimates_combined_wide


# Add Descriptive numbers for each data set
all_mod_res_list |> 
  map(dataset_descriptive_row) |> 
  bind_rows() -> dta_datasets_descriptive


# Table with descriptive stats and parameter estimates.

dta_datasets_descriptive |> 
  left_join(df_parmeter_estimates_combined_wide |> select(-analysis_group), 
            by = c('data_set' = 'model')) |> 
  arrange(analysis_group, data_set) |> 
  select(analysis_group, data_set, Households, S0, I0, Ifinal,
         estimate_eta, ci_lwr_eta, ci_upr_eta,
         estimate_exp_theta, ci_lwr_exp_theta, ci_upr_exp_theta) -> dta_data_descriptive_parameters


## Full Meta analysis results (eta) ----

# glance: get all meta analysis model fit quantities. 

meta_analysis_res_influenza$rma_res_estimate_df |> rename(param_est = pred) |> 
  bind_cols(glance(meta_analysis_res_influenza$rma_res)) |> 
  mutate(analysis_group = 'Influenza') -> dta_ma_glance_influenza

meta_analysis_res_sc2early$rma_res_estimate_df |> rename(param_est = pred) |> 
  bind_cols(glance(meta_analysis_res_sc2early$rma_res)) |> 
  mutate(analysis_group = 'SARS-CoV-2, early studies') -> dta_ma_glance_sc2early

meta_analysis_res_sc2later$rma_res_estimate_df |> rename(param_est = pred) |> 
  bind_cols(glance(meta_analysis_res_sc2later$rma_res)) |> 
  mutate(analysis_group = 'SARS-CoV-2, later studies') -> dta_ma_glance_sc2later

meta_analysis_res_other$rma_res_estimate_df |> rename(param_est = pred) |> 
  bind_cols(glance(meta_analysis_res_other$rma_res)) |> 
  mutate(analysis_group = 'Other') -> dta_ma_glance_other

bind_rows(dta_ma_glance_influenza, dta_ma_glance_sc2early, dta_ma_glance_sc2later, dta_ma_glance_other) |> 
  select(analysis_group,  everything())|> 
  select(-i2) -> dta_ma_summaries_eta

row.names(dta_ma_summaries_eta) <- NULL


## Full Meta analysis results (theta) ----


ma_theta_influenza$rma_res_estimate_df |> rename(param_est = pred) |> 
  bind_cols(glance(ma_theta_influenza$rma_res)) |> 
  mutate(analysis_group = 'Influenza')  -> dta_ma_glance_influenza_theta

ma_theta_sc2early$rma_res_estimate_df |> rename(param_est = pred) |> 
  bind_cols(glance(ma_theta_sc2early$rma_res)) |> 
  mutate(analysis_group = 'SARS-CoV-2, early studies') -> dta_ma_glance_sc2early_theta

ma_theta_sc2later$rma_res_estimate_df |> rename(param_est = pred) |> 
  bind_cols(glance(ma_theta_sc2later$rma_res)) |> 
  mutate(analysis_group = 'SARS-CoV-2, later studies') -> dta_ma_glance_sc2later_theta

ma_theta_other$rma_res_estimate_df |> rename(param_est = pred) |> 
  bind_cols(glance(ma_theta_other$rma_res)) |> 
  mutate(analysis_group = 'Other') -> dta_ma_glance_other_theta

bind_rows(dta_ma_glance_influenza_theta, dta_ma_glance_sc2early_theta, dta_ma_glance_sc2later_theta, dta_ma_glance_other_theta) |> 
  select(analysis_group,  everything()) |> 
  select(-i2) -> dta_ma_summaries_theta

row.names(dta_ma_summaries_theta) <- NULL


## Influence diagnostics (per data set) ----
 
df_influence_influenza <- as.data.frame((influence(meta_analysis_res_influenza$rma_res)[[1]])) |> mutate(analysis_group = 'Influenza')
df_influence_sc2early <- as.data.frame((influence(meta_analysis_res_sc2early$rma_res)[[1]])) |> mutate(analysis_group = 'SARS-CoV-2, early studies')
df_influence_sc2later <- as.data.frame((influence(meta_analysis_res_sc2later$rma_res)[[1]])) |> mutate(analysis_group = 'SARS-CoV-2, later studies')
df_influence_other <- as.data.frame((influence(meta_analysis_res_other$rma_res)[[1]])) |> mutate(analysis_group = 'Other')

df_influence_all0 <- bind_rows(df_influence_influenza,
                              df_influence_sc2early, 
                              df_influence_sc2later, 
                              df_influence_other) 


df_influence_all0$data_set <- row.names(df_influence_all0)
row.names(df_influence_all0) <- NULL

df_influence_all0 |> 
  select(analysis_group, data_set, everything()) |> 
  select(-inf) -> df_influence_all



## Full Meta analysis results (eta) sensitivity analysis ----


meta_analysis_res_influenza_sensitivity$rma_res_estimate_df |> rename(param_est = pred) |> 
  bind_cols(glance(meta_analysis_res_influenza_sensitivity$rma_res)) |> 
  mutate(analysis_group = 'Influenza') -> dta_ma_glance_influenza_eta_sens

meta_analysis_res_sc2early_sensitivity$rma_res_estimate_df |> rename(param_est = pred) |> 
  bind_cols(glance(meta_analysis_res_sc2early_sensitivity$rma_res)) |> 
  mutate(analysis_group = 'SARS-CoV-2, early studies') -> dta_ma_glance_sc2early_eta_sens

meta_analysis_res_sc2later_sensitivity$rma_res_estimate_df |> rename(param_est = pred) |> 
  bind_cols(glance(meta_analysis_res_sc2later_sensitivity$rma_res)) |> 
  mutate(analysis_group = 'SARS-CoV-2, later studies') -> dta_ma_glance_sc2later_eta_sens

bind_rows(dta_ma_glance_influenza_eta_sens, dta_ma_glance_sc2early_eta_sens, dta_ma_glance_sc2later_eta_sens) |> 
  select(analysis_group,  everything()) |> 
  select(-i2) -> dta_ma_summaries_eta_sens

row.names(dta_ma_summaries_eta_sens) <- NULL


## Full Meta analysis results (eta) exponential infectious period ----


meta_analysis_res_influenza_exp$rma_res_estimate_df |> rename(param_est = pred) |> 
  bind_cols(glance(meta_analysis_res_influenza_exp$rma_res)) |> 
  mutate(analysis_group = 'Influenza') -> dta_ma_glance_influenza_eta_exp

meta_analysis_res_sc2early_exp$rma_res_estimate_df |> rename(param_est = pred) |> 
  bind_cols(glance(meta_analysis_res_sc2early_exp$rma_res)) |> 
  mutate(analysis_group = 'SARS-CoV-2, early studies') -> dta_ma_glance_sc2early_eta_exp

meta_analysis_res_sc2later_exp$rma_res_estimate_df |> rename(param_est = pred) |> 
  bind_cols(glance(meta_analysis_res_sc2later_exp$rma_res)) |> 
  mutate(analysis_group = 'SARS-CoV-2, later studies') -> dta_ma_glance_sc2later_eta_exp


meta_analysis_res_other_exp$rma_res_estimate_df |> rename(param_est = pred) |> 
  bind_cols(glance(meta_analysis_res_other_exp$rma_res)) |> 
  mutate(analysis_group = 'Other') -> dta_ma_glance_other_eta_exp

bind_rows(dta_ma_glance_influenza_eta_exp, dta_ma_glance_sc2early_eta_exp, dta_ma_glance_sc2later_eta_exp, dta_ma_glance_other_eta_exp) |> 
  select(analysis_group,  everything()) |> 
  select(-i2) -> dta_ma_summaries_eta_exp

row.names(dta_ma_summaries_eta_exp) <- NULL


# SAVE SUPPLEMENTARY EXCEL SHEET ----

spreadsheet_tables <- list(model_fits = dta_data_descriptive_parameters,
                           meta_analysis_eta = dta_ma_summaries_eta,
                           meta_analysis_theta = dta_ma_summaries_theta,
                           influence_diagnostics = df_influence_all,
                           meta_analysis_eta_sens = dta_ma_summaries_eta_sens,
                           meta_analysis_eta_expoential = dta_ma_summaries_eta_exp)


write.xlsx(spreadsheet_tables, 
           file = path(result_path, 'supplemental_tables.xlsx'))



# Descriptive numbers ----

# Number of publications
length(unique(dta_all_processed$publication))

# Number of data sets, total
dta_all_processed |> 
  distinct(analysis_group, publication, data_set) |> 
  count()

# Number of data sets, by analysis group
dta_all_processed |> 
  distinct(analysis_group, publication, data_set) |> 
  group_by(analysis_group) |> 
  count()


# Number of households and individuals
dta_all_processed |> 
  # remove datasets where the households are duplicated in other data sets (due to different stratifications)
  filter(!(publication == 'Azman, et al. (2013)' & data_set != 'Influenza A')) |> 
  filter(!(publication == 'Azman, et al. (2013)' & data_set != 'Influenza B')) |> 
  filter(!(publication == 'Longini, et al. (1982)' & data_set != 'Households with children')) -> dta_all_processed_no_dupl


dta_all_processed_no_dupl |> 
  summarise(n_households = sum(N),
            n_individuals = sum(I0 * N) + sum(S0*N),
            n_cases = sum(Ifinal*N))


dta_all_processed_no_dupl |> 
  filter(publication == 'Hsu, et al. (2014)') |> 
  summarise(n_households = sum(N),
            n_individuals = sum(I0 * N) + sum(S0*N),
            n_cases = sum(Ifinal*N))


# 81.6 %
3654320 / 4476944       


# Comparison with Tsang et al 2023 ----
# Tsang, et al. (2023), The effect of variation ....

# Han: Same as Reukers 2022, it seems. 

tsang2023_papers <- c('Lyngse, et al. (2020)',
               'Carazo, et al. (2022)',
               'Laxminarayan, et al. (2020)',
               'Dattner, et al. (2021)',
               'Dutta, et al. (2020)',
               'Layan, et al. (2022)',
               'Hart, et al. (2022)',
               'Hubiche, et al. (2021)',
               'Koureas, et al. (2021)',
               'Wilkinson, et al. (2021)',
               'Reukers, et al. (2022)',
               'Mendez-Echevarria, et al. (2021)')

# Number from Tsang, et al. (2023), The effect of variation ....
# Numbers from Appendix table 2, the beta column.
nuu_tsang_2023 <- c(0.72, 0.75, 0.92, 0.65, 0.78, 0.2, 0.72, 0.67, 0.44, 0.43, 0.67, 0.59)

all_mod_res_df |> 
  filter(parameter == 'eta') |> 
  filter(model %in% tsang2023_papers) |> 
  select(model, estimate, ci_lwr, ci_upr) |> 
  mutate(nu = 1 - estimate,
         nu_tsang_2023 = nuu_tsang_2023) -> dta_tsang_2023_nu

# Correlation coefficeint and CI reported in paper.
cor.test(dta_tsang_2023_nu$nu_tsang_2023, dta_tsang_2023_nu$nu) # 0.7 (95% CI: 0.21 - 0.91)

# A regression analysis (not reported in paper)
lm_res_nu <- (lm(nu ~ nu_tsang_2023, data=dta_tsang_2023_nu))
summary(lm_res_nu)

# Intercept not significantly different from 0, slope not significantly different from 1 (but also not very precise).
confint(lm_res_nu) 


dta_tsang_2023_nu |> 
  ggplot(aes(x=nu, y = nu_tsang_2023)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0) +
  ylim(c(0,1.1)) +
  xlim(c(0,1.1))







