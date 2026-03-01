## code/em_exponential.R  (replace em_exp_censored with this)

obs_loglik_exp <- function(lambda, y, delta) {
  sum(delta) * log(lambda) - lambda * sum(y)
}

# EM "style" iteration for exponential with right-censoring:
# Here there is actually no missing t_i needed; the M-step gives the closed-form MLE immediately.
em_exp_censored <- function(y, delta,
                            lambda0 = 0.01,
                            tol = 1e-12,
                            maxit = 2000) {
  
  d <- sum(delta)
  S <- sum(y)
  
  # closed-form MLE
  lambda_mle <- d / S
  
  trace <- data.frame(iter = 0, lambda = lambda0, loglik = obs_loglik_exp(lambda0, y, delta))
  
  lambda <- lambda0
  for (it in 1:maxit) {
    lambda_new <- lambda_mle
    trace <- rbind(trace, data.frame(iter = it, lambda = lambda_new, loglik = obs_loglik_exp(lambda_new, y, delta)))
    
    if (abs(lambda_new - lambda) < tol) {
      return(list(lambda = lambda_new, it = it, converged = TRUE, trace = trace))
    }
    lambda <- lambda_new
  }
  
  list(lambda = lambda, it = maxit, converged = FALSE, trace = trace)
}

# Wald CI: log-scale is stable
ci_lambda_wald <- function(lambda_hat, delta, level = 0.95) {
  d <- sum(delta)
  z <- qnorm(1 - (1 - level) / 2)
  exp(log(lambda_hat) + c(-1, 1) * z / sqrt(d))
}