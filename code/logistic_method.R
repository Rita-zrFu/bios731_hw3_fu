## code/logistic_methods.R
## Logistic regression: objective + 4 algorithms

## ---------- helper functions ----------
sigmoid <- function(z) 1 / (1 + exp(-z))

loglik <- function(beta, X, y) {
  eta <- as.vector(X %*% beta)
  sum(y * eta - log1p(exp(eta)))
}

grad_loglik <- function(beta, X, y) {
  eta <- as.vector(X %*% beta)
  pi  <- sigmoid(eta)
  as.vector(t(X) %*% (y - pi))
}

hess_loglik <- function(beta, X, y) {
  eta <- as.vector(X %*% beta)
  pi  <- sigmoid(eta)
  w   <- pi * (1 - pi)
  - t(X) %*% (X * w)   # equals -X'WX
}

## Robust inverse (in case of near-singularity)
safe_solve <- function(A, b) {
  eps <- 1e-8
  tryCatch(
    solve(A, b),
    error = function(e) solve(A + diag(eps, nrow(A)), b)
  )
}

## CI from observed information: Var(beta) = (X' W X)^(-1)
wald_ci <- function(beta_hat, X, level = 0.95) {
  z <- qnorm(1 - (1 - level)/2)
  
  eta <- as.vector(X %*% beta_hat)
  pi  <- sigmoid(eta)
  w   <- pi * (1 - pi)
  XtWX <- t(X) %*% (X * w)
  
  V <- tryCatch(
    solve(XtWX),
    error = function(e) solve(XtWX + diag(1e-8, ncol(X)))
  )
  se <- sqrt(diag(V))
  ci <- cbind(beta_hat - z * se, beta_hat + z * se)
  colnames(ci) <- c("CI_low", "CI_high")
  
  list(se = se, ci = ci, V = V)
}

## ---------- (1) Newton / IRLS ----------
newton_logistic <- function(X, y, beta0, tol = 1e-8, maxit = 100) {
  beta <- beta0
  for (it in 1:maxit) {
    g <- grad_loglik(beta, X, y)
    H <- hess_loglik(beta, X, y)     # concave loglik -> negative definite
    step <- safe_solve(H, g)         # maximizing: beta_new = beta - H^{-1} g
    beta_new <- beta - step
    
    if (sqrt(sum((beta_new - beta)^2)) < tol) {
      return(list(beta = beta_new, it = it, converged = TRUE))
    }
    beta <- beta_new
  }
  list(beta = beta, it = maxit, converged = FALSE)
}

## ---------- (2) MM from 1.2 (coordinate-wise updates) ----------
## Coordinate-wise 1D Newton solving:
##   sum_i pi_k x_ij exp(-p x_ij beta_j^(k)) exp(p x_ij beta_j) = sum_i y_i x_ij
mm_logistic <- function(X, y, beta0, tol = 1e-8, maxit = 200, inner_maxit = 50) {
  n <- nrow(X); p <- ncol(X)
  beta <- beta0
  
  for (it in 1:maxit) {
    eta_k <- as.vector(X %*% beta)
    pi_k  <- sigmoid(eta_k)
    beta_old <- beta
    
    for (j in 1:p) {
      xj <- X[, j]
      rhs <- sum(y * xj)
      
      bj <- beta[j]
      cj <- exp(-p * xj * beta[j])  # beta_j^(k) fixed for outer iter
      
      for (inner in 1:inner_maxit) {
        exp_term <- exp(p * xj * bj)
        fj  <- sum(pi_k * xj * cj * exp_term) - rhs
        dfj <- sum(pi_k * xj * (p * xj) * cj * exp_term)
        
        if (abs(dfj) < 1e-12) break
        
        bj_new <- bj - fj / dfj
        if (is.nan(bj_new) || is.infinite(bj_new)) break
        if (abs(bj_new - bj) < 1e-10) { bj <- bj_new; break }
        bj <- bj_new
      }
      
      beta[j] <- bj
    }
    
    if (sqrt(sum((beta - beta_old)^2)) < tol) {
      return(list(beta = beta, it = it, converged = TRUE))
    }
  }
  list(beta = beta, it = maxit, converged = FALSE)
}

## ---------- (3) glm ----------
fit_glm <- function(df) {
  fit <- glm(y ~ x, data = df, family = binomial())
  b <- coef(fit)
  ci <- suppressMessages(confint.default(fit))  # Wald CI
  list(beta = b, ci = ci, fit = fit)
}

## ---------- (4) optim BFGS (maximize log-likelihood) ----------
fit_optim <- function(X, y, beta0, level = 0.95) {
  fn <- function(beta) -loglik(beta, X, y)
  gr <- function(beta) -grad_loglik(beta, X, y)
  
  fit <- optim(
    par = beta0, fn = fn, gr = gr, method = "BFGS",
    control = list(reltol = 1e-10, maxit = 1000),
    hessian = TRUE
  )
  
  beta_hat <- fit$par
  
  V <- tryCatch(
    solve(fit$hessian),
    error = function(e) solve(fit$hessian + diag(1e-8, ncol(X)))
  )
  se <- sqrt(diag(V))
  z <- qnorm(1 - (1 - level)/2)
  ci <- cbind(beta_hat - z * se, beta_hat + z * se)
  colnames(ci) <- c("CI_low", "CI_high")
  
  list(
    beta = beta_hat, ci = ci,
    it = fit$counts[1],
    converged = (fit$convergence == 0),
    fit = fit
  )
}