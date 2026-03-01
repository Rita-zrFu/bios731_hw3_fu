run_problem4 <- function(lambda0 = 0.01, tol = 1e-10, maxit = 2000) {
  library(survival)
  
  dat <- survival::veteran
  y <- dat$time
  status_vals <- sort(unique(dat$status))
  
  # build event indicator delta robustly
  if (all(status_vals %in% c(0, 1))) {
    delta <- as.integer(dat$status == 1)
  } else if (all(status_vals %in% c(1, 2))) {
    delta <- as.integer(dat$status == 2)
  } else {
    stop("Unexpected status coding in veteran dataset: ", paste(status_vals, collapse = ", "))
  }
  stopifnot(sum(delta) > 0)
  
  # EM (your function)
  em <- em_exp_censored(y, delta, lambda0 = lambda0, tol = tol, maxit = maxit)
  ci_em <- ci_lambda_wald(em$lambda, delta, level = 0.95)
  
  # AFT via survreg (must use the SAME event indicator!)
  aft <- survreg(Surv(time, delta) ~ 1, data = dat, dist = "exponential")
  mu <- as.numeric(coef(aft)[1])
  se_mu <- sqrt(vcov(aft)[1, 1])
  
  lambda_aft <- exp(-mu)
  ci_mu <- mu + c(-1, 1) * qnorm(0.975) * se_mu
  ci_aft <- exp(-rev(ci_mu))  # keep CI_low < CI_high
  
  list(
    data = dat, y = y, delta = delta,
    em = em, ci_em = ci_em,
    aft = aft, lambda_aft = lambda_aft, ci_aft = ci_aft
  )
}