

# This script contains functions defining the transmission model, functions to
# fit the model to data, model diagnostics, compute descriptive statistics, 
# meta analysis and so on. 


#library(outbreakdistr) # Distribution and modelling functions, install from here: https://github.com/opisthokonta/outbreakdistr
library(numDeriv)
require(ggplot2)

source('final_size_distr.R') # Final Size Probability Distribution and Transmission Probability. 


# Data set descriptives ----


# Aggregate the data set for descriptive analysis.
hh_data_summary <- function(df, add_name = FALSE){
  
  n_hh <- nrow(df)
  n_s0 <- sum(df$S0)
  n_i0 <- sum(df$I0)
  n_i <- sum(df$Ifinal)
  
  df_res <-   data.frame(Variable = c('Households', 'S0', 'I0', 'Ifinal'),
                         N = c(n_hh, n_s0, n_i0, n_i))
  
  if (add_name){
    df_name <- deparse(substitute(df))
    df_res$name <- df_name
  } 
  
  
  return(df_res)
  
}


# Aggregate the data set for descriptive analysis, this time stratified
# by the number of initial susceptibles (S0) and cases (I0).
hh_data_summary_by_0 <- function(df){
  
  df |>
    group_by(I0, S0) |>
    summarise(N_hh = sum(N),
              Ifinal_total = sum(Ifinal * N) ,
              Ifinal_prop = sum(Ifinal * N) / sum(S0 * N),
              Ifinal_summary_text = sprintf("%d/%d (%.1f%%)", sum(Ifinal), sum(S0), 100 * Ifinal_prop),
              .groups = 'drop')
}




# Household model definition and estimation ----

# The transmission rate parameter beta, as a function of 
# theta (baseline transmission rate when N = 1) and eta (household size contact scaling parameter)
# eta = 0: No density dependence
beta_coef <- function(theta, eta, n, n_minus_1 = FALSE){
  if (n_minus_1){
    exp(theta) * (n-1)^eta
  } else {
    exp(theta) * n^eta
  }
}


# Objective function (negative log likelihood) for fitting the transmission model.
# pars: parameters c(theta, eta)
# df: data frame with aggregated data, columns: S0, I0, Ifinal, N.
model_hh_size_obj <- function(pars, df, n_minus_1 = FALSE, ip_model = 'constant', prec = FALSE){

  probs <- numeric(nrow(df))
  
  if (prec == TRUE){
    pp <- 64
  } else {
    pp = NULL
  }
  
  for (ii in 1:nrow(df)){
    
    # Transmission rate beta.
    N <- df$S0[ii] + df$I0[ii]
    bb <- beta_coef(theta = pars[1], eta = pars[2], n = N, n_minus_1 = n_minus_1)
    
    prob <- fsdistr(s0 = df$S0[ii], i0 = df$I0[ii], beta = bb, ip_model = ip_model, n_minus_1 = n_minus_1, prec = pp, xmax = df$Ifinal[ii])[df$Ifinal[ii] + 1]
    #prob <- fsdistr(s0 = df$S0[ii], i0 = df$I0[ii], beta = bb, ip_model = ip_model, n_minus_1 = n_minus_1, prec = pp)[df$Ifinal[ii] + 1]
    
    probs[ii] <- prob

  }
  
  log_probs_times_n <- log(probs) * df$N
  res <- -sum(log_probs_times_n)
  return(res)
  
}




# df: data frame with data. One row per household.
fit_hh_model <- function(df, model_name = '', n_minus_1 = FALSE, ip_model = 'constant', prec = FALSE, init_pars = NULL){
  
  stopifnot('S0' %in% colnames(df),
            'Ifinal' %in% colnames(df),
            'I0' %in% colnames(df))
  
  stopifnot(all(df$S0 > 0),
            all(df$Ifinal >= 0),
            all(df$I0 >= 0),
            all(df$N >= 0),
            length(n_minus_1) == 1,
            is.logical(n_minus_1))
  
  
  # commence estimation.
  if (is.null(init_pars)){
    init_pars <- c(-0.3, 0.9)
  }
  
  optim_res <- optim(init_pars, 
                     fn = model_hh_size_obj, 
                     df = df, 
                     n_minus_1 = n_minus_1,
                     ip_model = ip_model,
                     prec = prec,
                     method = "L-BFGS-B")
  

  # Standard errors.
  he <- numDeriv::hessian(func = model_hh_size_obj,
                          x = optim_res$par,
                          df = df, 
                          n_minus_1 = n_minus_1,
                          ip_model = ip_model)
  
  he_solved <- solve(he)
  
  pars_se <- sqrt(diag(he_solved))
  
  # Confidence interval
  level <- 0.95
  confint_upr <- optim_res$par + (pars_se * stats::qnorm((1-level)/2, lower.tail = FALSE))
  confint_lwr <- optim_res$par + (pars_se * stats::qnorm((1-level)/2, lower.tail = TRUE))
  
  # simulate joint parameter uncertainty ("posterior")
  par_sim <- MASS::mvrnorm(n = 1000, mu = optim_res$par, Sigma = he_solved)
  

  # Summary stats
  dta_summary_by_0 <- hh_data_summary_by_0(df) # Summary by initial state.
  dta_summary <- hh_data_summary(df) # Summary total.
  
  
  res <- list(optim_res = optim_res,
              hessian = he,
              stderrors = pars_se,
              confint_upr = confint_upr,
              confint_lwr = confint_lwr,
              df_unique = df,
              n_minus_1 = n_minus_1,
              data_summary_by_0 = dta_summary_by_0,
              data_summary = dta_summary,
              par_sim = par_sim,
              model_name = model_name,
              ip_model = ip_model)
  
  
  return(res)
  
}



# Model predictions and diagnostics ----

# Expected outbreak size. 
outbreak_prop_expectation <- function(theta, eta, s0, i0, n_minus_1 = FALSE, ip_model = 'constant'){
  stopifnot(length(theta) == length(s0),
            length(s0) == length(i0),
            length(s0) == length(eta))
  
  res <- numeric(length(s0))
  
  N <- s0 + i0
  
  beta_coefs <- beta_coef(theta = theta, eta = eta, n = N, n_minus_1 = n_minus_1)
  
  for (ii in 1:length(s0)){
    pp <- fsdistr(s0 = s0[ii], i0 = i0[ii], beta = beta_coefs[ii], ip_model = ip_model, n_minus_1 = n_minus_1)
    res[ii] <- sum(0:(s0[ii]) * pp) / s0[ii]
  }
  
  return(res)
  
}


# Compute some model predictions.
# object: Fitted model object (returned by fit_hh_model).
make_model_predicitons <- function(object){
  
  theta <- object$optim_res$par[1]
  eta <- object$optim_res$par[2]
  s0_max <- max(object$df_unique$S0)
  
  i0_for_pred <- 1
  
  s0_max <- min(20, s0_max) # hack because of Laxminarayan, et al. (2020)
  
  # beta as function of s0, for different eta, theta
  dta_beta <- expand.grid(theta = theta,
                          eta = eta,
                          s0 = c(1:s0_max),
                          i0 = i0_for_pred)
  
  dta_beta |> 
    mutate(beta = beta_coef(theta, eta, n = s0 + i0, n_minus_1 = object$n_minus_1),
           expected_i_prop = outbreak_prop_expectation(theta, eta, s0, i0, n_minus_1 = object$n_minus_1, ip_model = object$ip_model),
           tp = transmission_probability(beta = beta, n = s0 + i0, ip_model = object$ip_model, ip_params = 1, n_minus_1 = object$n_minus_1)) -> dta_beta
  
  
  # Also for all simulated parameter values
  beta_lwr <- numeric(s0_max)
  beta_upr <- numeric(s0_max)
  
  ei_lwr <- numeric(s0_max)
  ei_upr <- numeric(s0_max)
  
  tp_lwr <- numeric(s0_max)
  tp_upr <- numeric(s0_max)
  
  nsim <- nrow(object$par_sim)
  
  for (ii in 1:s0_max){
    bb_tmp <- beta_coef(object$par_sim[,1], object$par_sim[,2], n = ii + i0_for_pred, n_minus_1 = object$n_minus_1)
    bb_qq <- quantile(bb_tmp, probs = c(0.025, 0.975))
    beta_lwr[ii] <- bb_qq[1]
    beta_upr[ii] <- bb_qq[2]
    
    
    ei_tmp <- numeric(nsim)
    tp_tmp <- numeric(nsim)
    # expected I and transmission prob need to loop over all sim values.
    for (ss in 1:nsim){
      ei_tmp[ss] <- outbreak_prop_expectation(theta = object$par_sim[ss, 1], eta = object$par_sim[ss, 2], s0 = ii, i0 = i0_for_pred, n_minus_1 = object$n_minus_1, ip_model = object$ip_model)
      tp_tmp[ss] <- transmission_probability(beta = bb_tmp[ss], n = ii + i0_for_pred, ip_model = object$ip_model, ip_params = 1, n_minus_1 = object$n_minus_1)
    }
    
    ei_qq <- quantile(ei_tmp, probs = c(0.025, 0.975))
    ei_lwr[ii] <- ei_qq[1]
    ei_upr[ii] <- ei_qq[2]
    
    tp_qq <- quantile(tp_tmp, probs = c(0.025, 0.975))
    tp_lwr[ii] <- tp_qq[1]
    tp_upr[ii] <- tp_qq[2]
  }
  
  
  dta_beta$beta_lwr <- beta_lwr
  dta_beta$beta_upr <- beta_upr
  dta_beta$expected_i_prop_lwr <- ei_lwr
  dta_beta$expected_i_prop_upr <- ei_upr
  dta_beta$tp_lwr <- tp_lwr
  dta_beta$tp_upr <- tp_upr
  
  return(dta_beta)
}


# Compute some model predictions.
# object: Fitted model object (returned by fit_hh_model).
plot_model_predictions2 <- function(object){
  
  dta_beta <- make_model_predicitons(object)

  dta_beta %>% 
    ggplot(aes(y = beta, x = s0, ymin = beta_lwr, ymax = beta_upr)) +
    geom_ribbon(alpha = 0.3, fill = 'cadetblue') +
    geom_line(linewidth = 1) +
    geom_point(size = 3) +
    geom_hline(yintercept = 1) +
    labs(title = 'Beta') +
    scale_x_continuous(breaks = 1:12) +
    theme_bw() -> plt_beta

  
  dta_beta %>% 
    ggplot(aes(y = expected_i_prop, x = s0)) +
    geom_line(linewidth = 1, color = 'red') +
    geom_point(size = 3) +
    
    geom_line(data = object$data_summary_by_0 |> filter(I0 == 1) ,
              mapping = aes(y = Ifinal_prop, x = S0), linewidth = 1, color = 'cadetblue') +
    
    labs(title = 'Expected proportion infected',
         subtitle = 'Red: expected. Blue: Observed') +
    ylim(c(0,NA)) + 
    scale_x_continuous(breaks = 1:12) +
    theme_bw() -> plt_ei
  
  dta_beta %>% 
    ggplot(aes(y = tp, x = s0, ymin = tp_lwr, ymax = tp_upr)) +
    geom_ribbon(alpha = 0.3, fill = 'cadetblue') +
    geom_line(linewidth = 1) +
    geom_point(size = 3) +
    labs(title = 'Transmission probability') +
    ylim(c(0,NA)) + 
    scale_x_continuous(breaks = 1:12) +
    theme_bw() -> plt_tp
  
  plt_combined <- plt_beta + plt_ei + plt_tp
  plt_combined
}


# Extract the most important quantitites of a fitted model into 
# a data frame.
# object: Fitted model object (returned by fit_hh_model, with additional elements added in post processing).
model_fit_df <- function(object){
  
  data.frame(model = rep(object$model_name, 2),
             publication = rep(object$publication, 2),
             dataset = rep(object$dataset, 2),
             analysis_group = rep(object$analysis_group, 2),
             parameter = c('theta', 'eta'), 
             estimate = object$optim_res$par,
             std_error = object$stderrors,
             ci_lwr = object$confint_lwr,
             ci_upr = object$confint_upr)
}



dataset_descriptive_row <- function(object, pathogen = ''){
  
  object[['data_summary']] |> 
    pivot_wider(names_from = 'Variable', values_from = 'N') |> 
    mutate(data_set = object[['model_name']]) |> 
    mutate(analysis_group = object[['analysis_group']]) |> 
    select(analysis_group, data_set, everything())
  
}



# Meta analysys ----

# Do a meta analysis based on parameter esimates in a data frame, using the rma function from the metafor package.
# data frame must have the following columns:
# parameter (name of the parameter, eta or theta, to be subsetted using the "param" argument)
# estimate: the point estimate
# std_error: standard error of the estimate
# model: A text string (character) with the name of the model/data set. Used as a label in the forest plot. 
# 
# Returns a  list with:
# * a forest plot
# * a data frame with the data used in the forest plot,
# * meta analysis results (rma object)
# * a one-row data frame with meta analysis result summary. 
meta_analysis <- function(df, param = 'eta'){
  
  df |> 
    filter(parameter == param) -> df_eta
  
  
  # Fit random-effects meta analysis model.
  rma_res <- metafor::rma(yi = df_eta$estimate, 
                 sei = df_eta$std_error, 
                 slab = df_eta$model,
                 measure = 'GEN')
  
  # Get eh meta analysis summary.
  rma_res_estimate_df <- as.data.frame(predict(rma_res))
  
  rma_res_estimate_df$tau <- sqrt(rma_res$tau2)
  rma_res_estimate_df$i2 <-   glance(rma_res, ... = )$i.squared

  #  Add meta analysis results to data frame, 
  # prepare for forest plot.
  df_eta |> 
    arrange(model) |> 
    add_row(model = ' Pooled estimate (CI)',
            estimate = rma_res_estimate_df$pred,
            ci_lwr = rma_res_estimate_df$ci.lb,
            ci_upr = rma_res_estimate_df$ci.ub) |> 
    add_row(model = 'Pooled estimate (PI)',
            estimate = rma_res_estimate_df$pred,
            ci_lwr = rma_res_estimate_df$pi.lb,
            ci_upr = rma_res_estimate_df$pi.ub) |> 
    mutate(meta_analysis = as.character(str_detect(model, 'Pooled estimate'))) |> 
    mutate(estimate_label = sprintf('% 0.2f [% 0.2f  - %0.2f]', estimate, ci_lwr, ci_upr)) |> 
    mutate(model_label = factor(model, levels = rev(model), ordered = TRUE)) -> df_plot
  
  
  df_plot |> 
    ggplot(aes(x = estimate, y = model_label, xmin = ci_lwr, xmax = ci_upr, shape = meta_analysis)) +
    geom_errorbar(width = 0) +
    geom_point(size=2) +
    scale_x_continuous(breaks = c(-5:10)) +
    scale_y_discrete(sec.axis = dup_axis(labels = rev(df_plot$estimate_label))) +
    scale_shape_manual(values = c('FALSE' = 19, 'TRUE' = 15)) +
    geom_vline(xintercept = 0, linetype = 'dashed') +
    geom_vline(xintercept = 1, linetype = 'dashed') +
    ylab('') +
    xlab('\u03B7 (estimate, 95% CI) ') +
    theme_minimal() +
    theme(text = element_text(size=13), 
          panel.grid = element_blank(),
          axis.line.x.bottom = element_line(),
          plot.title = element_text(hjust = 0.5),
          legend.position="none") -> plt
  
  
  res <- list(rma_res = rma_res,
              rma_res_estimate_df = rma_res_estimate_df,
              df_plot = df_plot,
              plt = plt)
  
  return(res)
  
}





