## =========================
## Problem 3: Logistic Regression Simulation + 4 Algorithms
## =========================

set.seed(1)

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
  # add tiny ridge if needed
  eps <- 1e-8
  out <- tryCatch(solve(A, b), error = function(e) solve(A + diag(eps, nrow(A)), b))
  out
}

## CI from observed information (W at beta_hat): Var(beta) = (X' W X)^(-1)
wald_ci <- function(beta_hat, X) {
  eta <- as.vector(X %*% beta_hat)
  pi  <- sigmoid(eta)
  w   <- pi * (1 - pi)
  XtWX <- t(X) %*% (X * w)
  V <- tryCatch(solve(XtWX), error = function(e) solve(XtWX + diag(1e-8, ncol(X))))
  se <- sqrt(diag(V))
  ci <- cbind(beta_hat - 1.96 * se, beta_hat + 1.96 * se)
  colnames(ci) <- c("CI_low", "CI_high")
  list(se = se, ci = ci, V = V)
}

## ---------- (1) Newton / IRLS ----------
newton_logistic <- function(X, y, beta0, tol = 1e-8, maxit = 100) {
  beta <- beta0
  for (it in 1:maxit) {
    g <- grad_loglik(beta, X, y)
    H <- hess_loglik(beta, X, y)     # negative definite (concave ll)
    step <- safe_solve(H, g)         # Newton step for maximizing: beta_new = beta - H^{-1} g
    beta_new <- beta - step
    
    if (sqrt(sum((beta_new - beta)^2)) < tol) {
      return(list(beta = beta_new, it = it, converged = TRUE))
    }
    beta <- beta_new
  }
  list(beta = beta, it = maxit, converged = FALSE)
}

## ---------- (2) MM from 1.2 (coordinate-wise updates) ----------
## Uses the minorizer in the prompt (with p = number of parameters).
## For each coordinate j, solve:
##   sum_i a_i x_ij exp(-p x_ij beta_j^(k)) exp(p x_ij beta_j) = sum_i y_i x_ij
## where a_i = exp(eta_k)/(1+exp(eta_k)) = pi_k.
##
## We solve each coordinate equation by 1D Newton.

mm_logistic <- function(X, y, beta0, tol = 1e-8, maxit = 200, inner_maxit = 50) {
  n <- nrow(X); p <- ncol(X)
  beta <- beta0
  
  for (it in 1:maxit) {
    eta_k <- as.vector(X %*% beta)
    pi_k  <- sigmoid(eta_k)                 # exp(eta)/(1+exp(eta))
    beta_old <- beta
    
    # coordinate updates
    for (j in 1:p) {
      xj <- X[, j]
      rhs <- sum(y * xj)
      
      # define f_j(b) = sum_i pi_k x_ij exp(-p x_ij beta_jk) exp(p x_ij b) - rhs
      # and derivative f'_j(b) = sum_i pi_k x_ij (p x_ij) exp(-p x_ij beta_jk) exp(p x_ij b)
      bj <- beta[j]
      cj <- exp(-p * xj * beta[j])  # uses current beta[j] as beta_j^(k) for this outer iteration
      
      for (inner in 1:inner_maxit) {
        exp_term <- exp(p * xj * bj)
        fj  <- sum(pi_k * xj * cj * exp_term) - rhs
        dfj <- sum(pi_k * xj * (p * xj) * cj * exp_term)
        
        # If derivative is tiny, break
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
fit_optim <- function(X, y, beta0) {
  fn <- function(beta) -loglik(beta, X, y)           # minimize negative loglik
  gr <- function(beta) -grad_loglik(beta, X, y)
  
  fit <- optim(par = beta0, fn = fn, gr = gr, method = "BFGS",
               control = list(reltol = 1e-10, maxit = 1000), hessian = TRUE)
  
  beta_hat <- fit$par
  # Use observed information: -H(loglik) = H(neg loglik). Here optim$hessian is Hessian of fn
  V <- tryCatch(solve(fit$hessian), error = function(e) solve(fit$hessian + diag(1e-8, ncol(X))))
  se <- sqrt(diag(V))
  ci <- cbind(beta_hat - 1.96 * se, beta_hat + 1.96 * se)
  colnames(ci) <- c("CI_low", "CI_high")
  
  list(beta = beta_hat, ci = ci, it = fit$counts[1], converged = (fit$convergence == 0), fit = fit)
}

## ---------- simulate data ----------
n <- 200
beta_true <- c(1, 0.3)

x <- rnorm(n, mean = 0, sd = 1)
X <- cbind(1, x)
eta <- as.vector(X %*% beta_true)
pi <- sigmoid(eta)
y <- rbinom(n, size = 1, prob = pi)

df <- data.frame(y = y, x = x)

## ---------- common start and stopping for Newton & MM ----------
beta_start <- c(0, 0)     # choose your own, same for both
tol <- 1e-8
maxit_newton <- 100
maxit_mm <- 200

## ---------- run 4 methods with timing ----------
results <- list()

t1 <- system.time({
  fit_newton <- newton_logistic(X, y, beta_start, tol = tol, maxit = maxit_newton)
})
ci_newton <- wald_ci(fit_newton$beta, X)$ci
results$Newton <- list(beta = fit_newton$beta, ci = ci_newton, time = t1[["elapsed"]], it = fit_newton$it, conv = fit_newton$converged)

t2 <- system.time({
  fit_mm <- mm_logistic(X, y, beta_start, tol = tol, maxit = maxit_mm)
})
ci_mm <- wald_ci(fit_mm$beta, X)$ci
results$MM <- list(beta = fit_mm$beta, ci = ci_mm, time = t2[["elapsed"]], it = fit_mm$it, conv = fit_mm$converged)

t3 <- system.time({
  fit_g <- fit_glm(df)
})
results$GLM <- list(beta = fit_g$beta, ci = fit_g$ci, time = t3[["elapsed"]], it = NA, conv = TRUE)

t4 <- system.time({
  fit_o <- fit_optim(X, y, beta_start)
})
results$Optim_BFGS <- list(beta = fit_o$beta, ci = fit_o$ci, time = t4[["elapsed"]], it = fit_o$it, conv = fit_o$converged)

## ---------- summary table ----------
method_names <- names(results)

tab <- do.call(rbind, lapply(method_names, function(m) {
  b <- results[[m]]$beta
  ci <- results[[m]]$ci
  c(beta0_hat = b[1],
    beta1_hat = b[2],
    beta0_CI_low = ci[1,1], beta0_CI_high = ci[1,2],
    beta1_CI_low = ci[2,1], beta1_CI_high = ci[2,2],
    time_sec = results[[m]]$time,
    iterations = results[[m]]$it,
    converged = results[[m]]$conv)
}))
tab <- data.frame(Method = rownames(tab), tab, row.names = NULL)

print(tab)

## ---------- Plot 1: coefficient estimates ----------
par(mfrow = c(1,2))
barplot(tab$beta0_hat, names.arg = tab$Method, las = 2, main = "beta0 estimates")
abline(h = beta_true[1], lty = 2)
barplot(tab$beta1_hat, names.arg = tab$Method, las = 2, main = "beta1 estimates")
abline(h = beta_true[2], lty = 2)

## ---------- Plot 2: computation time ----------
par(mfrow = c(1,1))
barplot(tab$time_sec, names.arg = tab$Method, las = 2, main = "Computation time (sec)")

## ---------- Table 2: iteration counts (Newton/MM/Optim) ----------
iter_tab <- tab[, c("Method", "iterations", "converged")]
print(iter_tab)

## ---------- one-paragraph summary (prints template) ----------
cat("\nSUMMARY (edit if needed):\n")
cat("Across the single simulated dataset (n=200), all four methods produced very similar coefficient estimates for (beta0, beta1), ",
    "with overlapping 95% Wald confidence intervals. Newton/IRLS typically converged in a small number of iterations and was fast, ",
    "while the MM coordinate-wise update was stable but often required more outer iterations. The built-in glm() matched Newton’s solution ",
    "up to numerical tolerance. The BFGS implementation via optim() also agreed closely, with iteration counts depending on the default line search and tolerance.\n",
    sep="")
