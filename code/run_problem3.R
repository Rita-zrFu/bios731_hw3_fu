## code/run_problem3.R
## Driver for Problem 3: simulate once + run 4 methods

run_problem3 <- function(seed = 1,
                         n = 200,
                         beta_true = c(1, 0.3),
                         beta_start = c(0, 0),
                         tol = 1e-8,
                         maxit_newton = 100,
                         maxit_mm = 200) {
  
  set.seed(seed)
  
  x <- rnorm(n, mean = 0, sd = 1)
  X <- cbind(1, x)
  eta <- as.vector(X %*% beta_true)
  pi <- sigmoid(eta)
  y <- rbinom(n, size = 1, prob = pi)
  
  df <- data.frame(y = y, x = x)
  
  results <- list()
  
  t1 <- system.time({
    fit_newton <- newton_logistic(X, y, beta_start, tol = tol, maxit = maxit_newton)
  })
  ci_newton <- wald_ci(fit_newton$beta, X)$ci
  results$Newton <- list(
    beta = fit_newton$beta, ci = ci_newton,
    time = t1[["elapsed"]],
    it = fit_newton$it,
    conv = fit_newton$converged
  )
  
  t2 <- system.time({
    fit_mm <- mm_logistic(X, y, beta_start, tol = tol, maxit = maxit_mm)
  })
  ci_mm <- wald_ci(fit_mm$beta, X)$ci
  results$MM <- list(
    beta = fit_mm$beta, ci = ci_mm,
    time = t2[["elapsed"]],
    it = fit_mm$it,
    conv = fit_mm$converged
  )
  
  t3 <- system.time({
    fit_g <- fit_glm(df)
  })
  results$GLM <- list(
    beta = fit_g$beta, ci = fit_g$ci,
    time = t3[["elapsed"]],
    it = NA,
    conv = TRUE
  )
  
  t4 <- system.time({
    fit_o <- fit_optim(X, y, beta_start)
  })
  results$Optim_BFGS <- list(
    beta = fit_o$beta, ci = fit_o$ci,
    time = t4[["elapsed"]],
    it = fit_o$it,
    conv = fit_o$converged
  )
  
  method_names <- names(results)
  
  tab <- do.call(rbind, lapply(method_names, function(m) {
    b <- results[[m]]$beta
    ci <- results[[m]]$ci
    c(
      beta0_hat = b[1],
      beta1_hat = b[2],
      beta0_CI_low = ci[1, 1], beta0_CI_high = ci[1, 2],
      beta1_CI_low = ci[2, 1], beta1_CI_high = ci[2, 2],
      time_sec = results[[m]]$time,
      iterations = results[[m]]$it,
      converged = results[[m]]$conv
    )
  }))
  tab <- data.frame(Method = method_names, tab, row.names = NULL)
  
  list(
    data = list(X = X, y = y, df = df, beta_true = beta_true, beta_start = beta_start),
    results = results,
    tab = tab
  )
}