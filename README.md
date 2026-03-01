# BIOS731 Homework 3 – Optimization Algorithms

This repository contains my implementation and analysis for **BIOS731 Homework 3**, focusing on optimization methods for logistic regression and the EM algorithm for censored exponential data.

---

## Topics Covered

- Newton’s method for logistic regression  
- MM (Minorize–Maximization) algorithm  
- Logistic regression via `glm()`  
- Logistic regression via `optim()` (BFGS)  
- EM algorithm for right-censored exponential data  
- Comparison with AFT model using `survreg()`  
- Expected vs. observed information (logistic vs. probit)

---

## Repository Structure

```text
.
├── HW_optimization.qmd        # Main Quarto report (source file)
├── HW_optimization.pdf        # Final rendered PDF submission
├── bios731_hw3_fu.Rproj       # RStudio project file
├── README.md                  # Project overview and instructions
│
├── code/                      # Supporting R scripts
│   ├── logistic_method.R      # Newton, MM, glm, optim implementations
│   ├── run_problem3.R         # Simulation driver for Problem 3
│   ├── em_exponential.R       # EM + closed-form MLE for exponential model
│   └── run_problem4.R         # Veteran dataset analysis + survreg comparison
│
└── .gitignore
```

---

## Problem Summary

### Problem 1 – Newton’s Method

- Derived likelihood, gradient, and Hessian for logistic regression  
- Proved convexity of the negative log-likelihood  
- Derived the Newton update rule  
- Implemented Newton’s method from scratch  

---

### Problem 2 – MM Algorithm

- Constructed a concave minorizing function  
- Applied the arithmetic–geometric mean inequality  
- Derived coordinate-wise MM update equations  
- Implemented MM algorithm with same stopping criteria as Newton  

---

### Problem 3 – Simulation Study

Simulation settings:

- Model:  
  logit(P(Y = 1 | X)) = β₀ + β₁X  
- β₀ = 1  
- β₁ = 0.3  
- X ~ N(0,1)  
- n = 200  
- nsim = 1  

Compared four methods:

- Newton  
- MM  
- `glm()`  
- `optim(method = "BFGS")`  

For each method, reported:

- β̂₀ and β̂₁  
- 95% Wald confidence intervals  
- Computation time  
- Number of iterations to convergence  

---

### Problem 4 – EM for Censored Exponential Data

- Derived EM algorithm for right-censored exponential model  
- Implemented EM algorithm in R  
- Monitored convergence using parameter difference  
- Computed 95% Wald confidence interval for λ  
- Compared results with `survreg(dist = "exponential")`  

Under the intercept-only exponential model with right censoring,  
EM and AFT maximize the same likelihood and therefore return identical estimates (up to numerical tolerance).

---

### Extra Credit – Expected vs. Observed Information

- Proved equivalence of expected and observed information for logistic regression  
- Demonstrated that equivalence does **not** hold for probit regression  
  because the observed Hessian depends explicitly on the data through the normal density term  

---

## Reproducing the Analysis

To reproduce the results:

1. Open `bios731_hw3_fu.Rproj` in RStudio.

2. Install required packages (if needed):

```r
install.packages(c("tidyverse", "dplyr", "here", "kableExtra", "survival"))
```

3. Render the report:

```bash
quarto render HW_optimization.qmd --to pdf
```

or click **Render** inside RStudio.

---

## Notes

- All file paths are handled using the `here()` package to ensure reproducibility across systems.  
- Newton and MM algorithms use identical starting values and convergence criteria for fair comparison.  
- Confidence intervals reported in Problem 3 are Wald-type intervals based on the observed information matrix.  
- In Problem 4, the EM algorithm converges to the closed-form MLE for the intercept-only exponential model with right censoring.  
- The AFT model fitted using `survreg(dist = "exponential")` maximizes the same likelihood, leading to identical parameter estimates (up to numerical tolerance).

---

## Software Environment

This project was developed in:

- R  
- Quarto  
- RStudio  

Packages used:

- tidyverse  
- dplyr  
- here  
- kableExtra  
- survival  

---

## Author

Rita Fu  
BIOS731 – Spring 2026  



