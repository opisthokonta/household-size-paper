
# This script contains  functions used to compute the final size probability distribution
# and the transmission probability. 
# The functions are copied from the outbreakdistr package to keep the implementation
# of the analysis self-contained and reproducible. 
# https://github.com/opisthokonta/outbreakdistr

# Moment generating functions for infectious period distributions.
mgf <- function(t, params, model = "constant") {
  if (model == "constant") {
    # From Addy et al 1991 p 6.
    exp(-t * params)
  } else if (model == "exponential") {
    -params / (-params - t)
  } else if (model == "gamma") {
    (1 - (t / -params[2]))^(-params[1])
  }
}


validate_ip_model_params <- function(model, params) {
  if (!is.numeric(params)) {
    stop("Infectious period parameters must be numeric.")
  }
  
  if (!model %in% c("constant", "exponential", "gamma")) {
    stop('ip_model must be "constant", "exponential", or "gamma".')
  }
  
  if (model == "constant" | model == "exponential") {
    if (length(params) != 1) {
      stop(sprintf(
        "Number of parameters for infectious period must be 1 for %s", model
      ))
    }
    if (params <= 0) {
      stop("Infectious period parameter must be greater than 0.")
    }
  } else if (model == "gamma") {
    if (length(params) != 2) {
      stop(sprintf(
        "Number of parameters for infectious period must be 2 for %s", model
      ))
    }
  }
}




# Functions for precision arithmetic.
choose_precice <- function(a, n, prec){
  choose_res <- Rmpfr::chooseMpfr(a, n)
  new_prec <- max(Rmpfr::getPrec(choose_res), prec)
  Rmpfr::mpfr(choose_res, precBits = new_prec)
}



fsdistr_internal <- function(s0, i0, beta, ip_model, ip_params, xmax = Inf, n_minus_1 = FALSE, prec = NULL) {
  stopifnot(
    s0 > 0,
    length(s0) == 1,
    i0 >= 1,
    length(i0) == 1,
    length(xmax) == 1,
    xmax >= 0,
    ip_model %in% c("constant", "exponential", "gamma"),
    is.numeric(beta),
    beta >= 0
  )
  
  xmax <- min(s0, xmax)
  
  if (n_minus_1){
    N <- i0 + s0 - 1
  } else {
    N <- i0 + s0
  }
  
  
  if (!is.null(prec)){
    beta <- Rmpfr::mpfr(beta, precBits = prec)
    ip_params <- Rmpfr::mpfr(ip_params, precBits = prec)
    probs <- Rmpfr::mpfr(rep(0, xmax + 1), precBits = prec)
  } else {
    probs <- numeric(xmax + 1)
  }
  
  
  for (ll in 0:xmax) {
    idx <- ll + 1
    
    mgf_res <- mgf(
      t = ((beta * (s0 - ll)) / N) ,
      params = ip_params,
      model = ip_model
    )
    
    kk <- 0:ll
    
    if (!is.null(prec)){
      alk <- choose_precice(s0 - kk, ll-kk, prec = prec) / (choose_precice(s0, ll, prec = prec) * (mgf_res^(kk+i0)))
    } else {
      alk <- choose(s0 - kk, ll-kk) / (choose(s0, ll) * (mgf_res^(kk+i0)))
    }
    
    if (ll == 0){
      sk <- 0
    } else {
      sk <- 0
      for (ii in 1:length(alk)){
        sk <- sk + (alk[ii]*probs[ii])
      }
    }
    probs[idx] <- (1 - sk)/ alk[idx]
    
  }
  
  if ((xmax == s0) & (abs(sum(probs) - 1) > 0.0001)) {
    warning("sum not 1")
  }
  if (any(probs < 0)) {
    warning("Some probability negative. Try using greater arithmetic precicion via the 'prec' argument.")
  }
  
  probs <- as.numeric(probs)
  
  return(probs)
}


#' Final size distribution for a single-type stochastic SIR epidemic
#'
#' Computes the exact probability distribution of the number of susceptibles
#' infected during an outbreak, for a closed homogeneously mixing population.
#'
#' @param s0 Integer. Initial number of susceptibles (must be >= 1).
#' @param i0 Integer. Initial number of infectives (must be >= 1).
#' @param beta Numeric. Transmission rate parameter.
#' @param ip_model Character. Infectious period distribution: `"constant"`,
#'   `"exponential"`, or `"gamma"`.
#' @param ip_params Numeric vector. Parameters for the infectious period
#'   distribution. One value for `"constant"` or `"exponential"` (the rate or
#'   duration); two values `(shape, rate)` for `"gamma"`.
#' @param n_minus_1. logical. If N-1 should be used in the force of infection rather than N. Default is FALSE, meaning N is used.
#' @param prec numeric. If multiple precision arithmetic should be used. By default R's built-in
#' double precision arithmetic is used. Set this to 64 or greater to use greater precision for the underlying computation.
#'
#' @return A numeric vector of length `s0 + 1`. Element `k + 1` gives the
#'   probability that exactly `k` susceptibles are infected (k = 0, 1, ...,
#'   s0).
#'
#' @references
#' * Ball, F. (1986). A unified approach to the distribution of total size and
#' total area under the trajectory of infectives in epidemic models.
#' *Advances in Applied Probability*, 18(2), 289–310.
#' * Demiris, N., & O'Neill, P. D. (Eds.). (2006). *Computation of final outcome probabilities for the generalized stochastic epidemic*.
#'
#' @examples
#' # Probability distribution with exponential infectious period
#' fsdistr(s0 = 10, i0 = 1, beta = 1.5)
#'
#' # Constant infectious period of length 0.9
#' fsdistr(s0 = 10, i0 = 1, beta = 1.4, ip_model = "constant", ip_params = 1 / 0.9)
#'
#' @export
fsdistr <- function(s0, i0, beta, ip_model = "exponential", ip_params = 1, n_minus_1 = FALSE, prec = NULL, xmax = Inf) {
  validate_ip_model_params(model = ip_model, params = ip_params)
  stopifnot(length(ip_model) == 1,
            length(n_minus_1) == 1,
            is.logical(n_minus_1))
  
  
  if (!is.null(prec)){
    stopifnot(is.numeric(prec),
              length(prec) == 1)
  }
  
  fsdistr_internal(
    s0 = s0, i0 = i0, beta = beta,
    ip_model = ip_model, ip_params = ip_params, n_minus_1 = n_minus_1,
    xmax = xmax, prec = prec
  )
}



# Transmissio Probability ----
# Internal functions to be used by get_transmission_probability.
# Infectious period functions to integrate.
# ie the expected value of exp(-(beta/s0)*x)
intf_exponential <- function(x, beta, n, ip_params){
  exp(-(beta/n) * x) * dexp(x = x, rate = ip_params)
}

intf_gamma <- function(x, beta, n, ip_params){
  exp(-(beta/n) * x) * dgamma(x = x, shape = ip_params[1], rate = ip_params[2])
}


#' Transmission probability for a stochastic SIR epidemic
#'
#' Computes the probability that a single infected individual infects a given
#' susceptible during their infectious period, in a stochastic SIR model.
#' Supports constant, exponential, and gamma infectious period distributions.
#'
#' @param beta Numeric vector. Transmission rate parameter(s).
#' @param s0 Numeric vector. Initial number of susceptibles. Must be the same
#'   length as `beta`.
#' @param ip_model Character. Infectious period distribution: `"constant"`,
#'   `"exponential"`, or `"gamma"`.
#' @param ip_params Numeric vector. Parameters for the infectious period
#'   distribution. One value for `"constant"` or `"exponential"` (the rate or
#'   duration); two values `(shape, rate)` for `"gamma"`.
#' @param n_minus_1. logical. If N-1 should be used in the calculation rather than N. Default is FALSE, meaning N is used.
#'
#' @return A numeric vector of the same length as `beta`, with each element
#'   giving the transmission probability for the corresponding `beta` and `s0`
#'   values. Values are in the interval \eqn{[0, 1]}.
#'
#' @examples
#' transmission_probability(beta = 1.1, s0 = 1, ip_model = "constant", ip_params = 1)
#' transmission_probability(beta = 1.1, s0 = 1, ip_model = "exponential", ip_params = 1)
#' transmission_probability(beta = 1.1, s0 = 1, ip_model = "gamma", ip_params = c(2, 2))
#'
#' @export
transmission_probability <- function(beta, n, ip_model = 'constant', ip_params = 1, n_minus_1 = FALSE){
  
  stopifnot(length(beta) == length(n))
  
  res <- numeric(length(beta))
  
  if (n_minus_1){
    n <- n - 1
  }
  
  for (ii in 1:length(beta)){
    if (ip_model == 'constant'){
      stopifnot(length(ip_params) == 1)
      res[ii] <- 1 - exp(-(beta[ii]/n[ii])*ip_params)
    } else if (ip_model == 'exponential'){
      stopifnot(length(ip_params) == 1)
      upper_lim <- qexp(0.999, rate = ip_params)
      integrate_res <- integrate(f = intf_exponential,
                                 lower = 0, upper = upper_lim,
                                 beta = beta[ii], n = n[ii],
                                 ip_params = ip_params)
      res[ii] <- 1 - integrate_res$value
    } else if (ip_model == 'gamma'){
      stopifnot(length(ip_params) == 2)
      upper_lim <- qgamma(0.999, shape = ip_params[1],  rate = ip_params[2])
      integrate_res <- integrate(f = intf_gamma,
                                 lower = 0, upper = upper_lim,
                                 beta = beta[ii], n = n[ii],
                                 ip_params = ip_params)
      res[ii] <- 1 - integrate_res$value
    }
  }
  
  return(res)
  
}


