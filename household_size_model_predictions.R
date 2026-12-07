


library(dplyr)
library(fs)
library(ggplot2)
library(RColorBrewer)
library(patchwork)

source('model_hh_size_dependence.R')

cfg <- config::get() # Load configuration file with base folder path.

base_path <- path(cfg$base_path)
RESULTS_FOLDER <- 'results'
result_path <- path(base_path, 'household size analysis', RESULTS_FOLDER) # where the output plots and tables are saved.


# Figure 1 - Expected Outbreak Size, Transmission Probability  ----

# beta as function of s0, for different eta, theta
dta_beta <- expand.grid(theta = log(c(0.4, 1.1)),
                        eta = c(0, 0.5, 1, 1.2),
                        s0 = c(1:7),
                        i0 = 1)

dta_beta %>% 
  mutate(beta = beta_coef(theta, eta, n = s0 + i0, n_minus_1 = TRUE),
         expected_i_prop = outbreak_prop_expectation(theta, eta, s0 = s0, i0 = i0, n_minus_1 = TRUE),
         tp = transmission_probability(beta = beta, n = s0 + i0, ip_model = 'constant', ip_params = 1, n_minus_1 = TRUE)) -> dta_beta


dta_beta %>% 
  mutate(theta = exp(theta)) |> 
  mutate(theta_label = sprintf('exp(\u03B8) = %.1f', theta)) |> 
  mutate(eta_ordered = as.character(eta)) %>% 
  mutate(eta_ordered = factor(eta_ordered, levels = c('1.2', '1', '0.5', '0'))) |> 
  mutate(eta_label = sprintf('\u03B7 = %0.1f', eta)) |> 
  mutate(eta_label = ifelse(s0 < max(s0), NA, eta_label)) -> dta_beta_plot


# Figure 1A - Expected proportion infected as function of household size.
dta_beta_plot|> 
  ggplot(aes(y = expected_i_prop, x = s0, color = eta_ordered, label = eta_label)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 2.5) +
  facet_wrap(~ theta_label) +
  theme_bw() +
  theme(text = element_text(size = 16),
        panel.grid = element_blank()) +
  scale_x_continuous(breaks = 1:7) +
  scale_y_continuous(limits = c(0, 1)) +
  scale_color_brewer(palette = "Set1") +
  ylab('E(I)') +
  labs(title = 'Expected proportion infected',
       color = '\u03B7') +
  xlab(expression("Susceptible household members (" * S[0]* ')')) -> plt_prop_i


# Figure 1B - Transmission probability as function of household size.
dta_beta_plot |> 
  ggplot(aes(y = tp, x = s0, color = eta_ordered, label = eta_label)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 2.5) +
  facet_wrap(~ theta_label) +
  theme_bw() +
  theme(text = element_text(size = 16),
        panel.grid = element_blank()) +
  scale_x_continuous(breaks = 1:7) +
  scale_y_continuous(limits = c(0, 1)) +
  scale_color_brewer(palette = "Set1") +
  labs(title = 'Transmission probability',
       color = '\u03B7') +
  ylab('Transmission probability') +
  xlab(expression("Susceptible household members (" * S[0]* ')')) -> plt_tp


plt_ab <- plt_prop_i / plt_tp
plt_ab <- plt_ab + plot_annotation(tag_levels = 'A')
plt_ab

ggsave(filename = path(result_path, 'figure_model_predictions.png'), height = 9, width = 6)


# Scaling beta for different infectious period lengths, so that final size distribution is invariant to eta ----

i0 <- 2
s0 <- 5

theta <- 0.2 # baseline transmission parameter.
eta <- 0.4 # contact scaling parameter.

expected_ip <- c(0.5, 0.8, 1, 1.2, 2, 3, 4) # expected infectious period.


# Print the final size distribution for each expected infectious period length. 
# Try to remove the -log(eip) to see that the distribution changes as expected_ip changes. 

# Constant infectious period.
for (ii in 1:length(expected_ip)){
  eip <- expected_ip[ii]
  ip_param <- eip 
  dd <- fsdistr(s0 = s0, i0 = i0, beta = beta_coef(theta = theta - log(eip), eta = eta, n = s0+i0), ip_model = 'constant', ip_params = ip_param)
  print(dd)
}

# Exponentially distributed infectious period.
for (ii in 1:length(expected_ip)){
  eip <- expected_ip[ii]
  ip_param <- 1/eip # Parameter of the exponential distribution
  dd <- fsdistr(s0 = s0, i0 = i0, beta = beta_coef(theta = theta - log(eip), eta = eta, n = s0+i0), ip_model = 'exponential', ip_params = ip_param)
  print(dd)
}


# Gamma distributed infectious period.
# The gamma distribution has two parameters, shape and rate, but for re-scaling the time dimension according to 
# the expected infectious period, we must use a mean and dispersion parameterization.

# Gamma dispersion parameter.
ip_disperison <-  0.45 # 1 gives exponential distribution. Approaching 0 gives constant. 

for (ii in 1:length(expected_ip)){
  
  # Compute mean and standard deviation for gamma distribution.
  ip_mean <- expected_ip[ii] # expected infectious period
  ip_sd <- ip_mean * ip_disperison
  
  # Compute the rate and shape parameters for the gamma distribution.
  g_rate <- ip_mean / (ip_sd^2)
  g_shape <- (ip_mean / ip_sd)^2
  
  dd <- fsdistr(s0 = s0, i0 = i0, beta = beta_coef(theta = theta - log(ip_mean), eta = eta, n = s0+i0), ip_model = 'gamma', ip_params = c(g_shape, g_rate))
  print(dd)
  
}



