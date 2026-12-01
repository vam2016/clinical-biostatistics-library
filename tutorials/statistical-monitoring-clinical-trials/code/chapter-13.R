# Chapter 13 / Appendices I-II: Logrank tests and group-sequential software
# Proschan, Lan, Wittes (2006)
# Appendix I: printed pages 221-238 (PDF 234-251)
# Appendix II: printed pages 239-246 (PDF 252-259)
#
# Reproduces the appendices' numerical examples and adds teaching calculations
# used in the lecture.

suppressPackageStartupMessages(library(mvtnorm))

## ---------------------------------------------------------------------------
## 1. Life table and Kaplan-Meier
## ---------------------------------------------------------------------------
cat("== Life table ==\n")
N <- c(1000, 950, 912)
d <- c(50, 38, 30)
q <- d / N
p <- 1 - q
S <- cumprod(p)
for (i in 1:3) {
  cat(sprintf("interval %d: N=%d d=%d q=%.4f p=%.4f S=%.4f\n",
              i, N[i], d[i], q[i], p[i], S[i]))
}

cat("\n== Kaplan-Meier, five-person trial ==\n")
km <- function(time, event) {
  ord <- order(time)
  time <- time[ord]; event <- event[ord]
  n <- length(time)
  at_risk <- n - seq_along(time) + 1
  surv <- cumprod(ifelse(event == 1, 1 - 1 / at_risk, 1))
  data.frame(time = time, event = event, at_risk = at_risk,
             S = surv)
}
t5 <- c(.8, 1.3, 2.5, 3.0, 3.7)
e5 <- c(1, 1, 0, 1, 1)
print(km(t5, e5), row.names = FALSE)

## ---------------------------------------------------------------------------
## 2. Hazard, exponential, and probability integral transform
## ---------------------------------------------------------------------------
cat("\n== Exponential checks ==\n")
lambda <- .2
# memoryless: P(T > t + s | T > t) = P(T > s)
t0 <- 3; s0 <- 2
cat(sprintf("P(T>%.0f | T>%.0f) = %.6f; P(T>%.0f) = %.6f\n",
            t0 + s0, t0, exp(-lambda * s0), s0, exp(-lambda * s0)))
# PIT: F(T) uniform; check by simulation
set.seed(13)
Tsim <- rexp(2e5, lambda)
U <- 1 - exp(-lambda * Tsim)
cat(sprintf("PIT check: mean(U)=%.4f, var(U)=%.4f (uniform: .5, 1/12=%.4f)\n",
            mean(U), var(U), 1/12))
# PHM transform: S_E = S_C^R
R <- .7
cat(sprintf("S_E(5)/S_C(5)^R = %.10f\n",
            exp(-R * lambda * 5) / (exp(-lambda * 5))^R))

## ---------------------------------------------------------------------------
## 3. Video game: Savage and Wilcoxon scores
## ---------------------------------------------------------------------------
cat("\n== Video game, no censoring ==\n")
times <- c(67, 121, 254, 517, 795)
names(times) <- c("Pam", "Gordon", "Becky", "Bill", "Mary")
girl <- c(1, 0, 1, 0, 1)

savage_scores <- function(N) cumsum(1 / (N:1)) - 1
wilcox_scores <- function(N) seq_len(N) - (N + 1) / 2

sav <- savage_scores(5)
wil <- wilcox_scores(5)
cat("Savage scores: ", paste(sprintf("%.4f", sav), collapse = " "), "\n")
cat("Wilcoxon scores: ", paste(sprintf("%.1f", wil), collapse = " "), "\n")
cat(sprintf("Girls' Savage sum = %.4f; Wilcoxon sum = %.1f\n",
            sum(sav[girl == 1]), sum(wil[girl == 1])))

# Payment simulation: each death pays according to the scheme; censored
# subjects leave with their current balance and pay nothing.
payment_scores <- function(time, event, scheme = c("savage", "wilcoxon")) {
  scheme <- match.arg(scheme)
  ord <- order(time)
  time <- time[ord]; event <- event[ord]
  n <- length(time)
  bal <- numeric(n)
  alive <- rep(TRUE, n)
  for (i in seq_len(n)) {
    if (!alive[i]) next
    if (event[i] == 1) {
      present <- which(alive)
      k <- length(present)
      if (scheme == "savage") {
        bal[present] <- bal[present] + 1 / k
        bal[i] <- bal[i] - 1
      } else {
        bal[present] <- bal[present] + 1
        bal[i] <- bal[i] - k
      }
      alive[i] <- FALSE
    } else {
      alive[i] <- FALSE
    }
  }
  bal[order(ord)]
}
cat("Payment check (no censoring):\n")
cat("  Savage:   ", paste(sprintf("%.4f", payment_scores(times, rep(1, 5), "savage")), collapse = " "), "\n")
cat("  Wilcoxon: ", paste(sprintf("%.1f", payment_scores(times, rep(1, 5), "wilcoxon")), collapse = " "), "\n")

cat("\n== Video game, Becky censored at 254 ==\n")
e_c <- c(1, 1, 0, 1, 1)
sc <- payment_scores(times, e_c, "savage")
wc <- payment_scores(times, e_c, "wilcoxon")
cat("Savage scores:   ", paste(sprintf("%.4f", sc), collapse = " "), "\n")
cat("Wilcoxon scores: ", paste(sprintf("%.1f", wc), collapse = " "), "\n")
cat(sprintf("Girls' Savage sum = %.4f (logrank); Wilcoxon sum = %.1f (Gehan)\n",
            sum(sc[girl == 1]), sum(wc[girl == 1])))

# How the statistics change with Becky's censoring time.
cat("\nCensoring time sensitivity (Becky censored at c):\n")
for (cc in c(80, 100, 200, 400, 600, 700)) {
  tt <- times; tt["Becky"] <- cc
  ee <- c(1, 1, 0, 1, 1)
  ss <- payment_scores(tt, ee, "savage")
  ww <- payment_scores(tt, ee, "wilcoxon")
  cat(sprintf("c=%3d: Savage girls=%+.4f; Wilcoxon girls=%+.1f\n",
              cc, sum(ss[girl == 1]), sum(ww[girl == 1])))
}

## ---------------------------------------------------------------------------
## 4. Logrank as weighted Mantel-Haenszel
## ---------------------------------------------------------------------------
cat("\n== Logrank via O-E, no censoring ==\n")
logrank_oe <- function(time, event, group) {
  # group = 1 for the X group (boys here); returns sum(O-E) for X.
  # With X=boys, sum(O-E) equals the girls' net gain.
  ord <- order(time)
  time <- time[ord]; event <- event[ord]; group <- group[ord]
  s <- 0
  for (i in seq_along(time)) {
    if (event[i] != 1) next
    at_risk <- which(seq_along(time) >= i)
    m <- sum(group[at_risk] == 1)
    Ni <- length(at_risk)
    O <- group[i]
    s <- s + (O - m / Ni)
  }
  s
}
boy <- 1 - girl
cat(sprintf("No censoring: girls' net gain = %.4f\n",
            logrank_oe(times, rep(1, 5), boy)))
cat(sprintf("Becky censored at 254: girls' net gain = %.4f\n",
            logrank_oe(times, e_c, boy)))

## ---------------------------------------------------------------------------
## 5. Appendix II: drift, boundaries, power
## ---------------------------------------------------------------------------
cat("\n== Appendix II: linear spending, four looks ==\n")
alg <- mvtnorm::GenzBretz(abseps = 1e-9, releps = 1e-9, maxpts = 2e6)
corr_mat <- function(t) outer(t, t, function(a, b) sqrt(pmin(a, b) / pmax(a, b)))

# Sequential upper boundaries from a spending function.
seq_bounds <- function(t, alpha_total = .05, spend = function(t) .025 * t) {
  K <- length(t)
  cvec <- numeric(K)
  cum_spend <- spend(t)
  for (k in seq_len(K)) {
    if (k == 1) {
      cvec[1] <- qnorm(1 - cum_spend[1])
    } else {
      target <- cum_spend[k] - cum_spend[k - 1]
      f <- function(ck) {
        lower <- c(rep(-Inf, k - 1), ck)
        upper <- c(cvec[1:(k - 1)], Inf)
        pmvnorm(lower = lower, upper = upper,
                corr = corr_mat(t[1:k]), algorithm = alg)[1] - target
      }
      cvec[k] <- uniroot(f, c(1, 8), tol = 1e-10)$root
    }
  }
  cvec
}
t4 <- (1:4) / 4
c4 <- seq_bounds(t4)
cat("Four equally spaced boundaries: ", paste(sprintf("%.4f", c4), collapse = " "), "\n")
cat(sprintf("Nominal upper alpha at third look (c=%.4f): %.5f\n",
            c4[3], 1 - pnorm(c4[3])))

# Drift for 90% power.
exit_prob <- function(theta, t, bounds) {
  1 - pmvnorm(lower = -bounds, upper = bounds,
              mean = theta * sqrt(t), corr = corr_mat(t), algorithm = alg)[1]
}
theta90 <- uniroot(function(th) exit_prob(th, t4, c4) - .90,
                   c(2, 5), tol = 1e-10)$root
cat(sprintf("Drift for 90%% power = %.4f (no monitoring: 1.96+1.28=3.24)\n", theta90))
cat(sprintf("Sample-size ratio = (%.4f/3.24)^2 = %.4f; increase %.2f%%\n",
            theta90, (theta90 / 3.24)^2, 100 * ((theta90 / 3.24)^2 - 1)))
cat(sprintf("Cumulative exit probability by third look at drift %.4f = %.5f\n",
            theta90, exit_prob(theta90, t4[1:3], c4[1:3])))

# Actual information fractions .18, .60, .80, 1.
t_act <- c(.18, .60, .80, 1)
c_act <- seq_bounds(t_act)
cat("Actual-time boundaries: ", paste(sprintf("%.4f", c_act), collapse = " "), "\n")

## ---------------------------------------------------------------------------
## 6. Appendix II: p-value and Kim's bias-corrected estimate
## ---------------------------------------------------------------------------
cat("\n== Stagewise p-value and drift estimate ==\n")
# The book uses c1=2.4376, c2=2.2746, c3=2.66 at t=.18,.60,.80.
c_book <- c(2.4376, 2.2746, 2.66)
t3 <- c(.18, .60, .80)
p_two <- 1 - pmvnorm(lower = -c_book, upper = c_book,
                     corr = corr_mat(t3), algorithm = alg)[1]
cat(sprintf("Two-sided stagewise p-value = %.5f (book .03719)\n", p_two))
p_two_alt <- 1 - pmvnorm(lower = -c(c_act[1], c_act[2], 2.66),
                         upper = c(c_act[1], c_act[2], 2.66),
                         corr = corr_mat(t3), algorithm = alg)[1]
cat(sprintf("Same with first boundary %.4f: p = %.5f\n", c_act[1], p_two_alt))

upper_exit <- function(theta, bounds, t) {
  1 - pmvnorm(lower = rep(-Inf, length(bounds)), upper = bounds,
              mean = theta * sqrt(t), corr = corr_mat(t), algorithm = alg)[1]
}
theta_hat <- uniroot(function(th) upper_exit(th, c_book, t3) - .50,
                     c(1, 5), tol = 1e-10)$root
cat(sprintf("Kim median-unbiased drift estimate = %.4f (book 2.6655)\n", theta_hat))
cat(sprintf("Naive drift estimate = 2.66/sqrt(.80) = %.4f\n", 2.66 / sqrt(.80)))
cat(sprintf("Upper-exit probabilities at CI limits .2432, 4.9763: %.5f, %.5f\n",
            upper_exit(.2432, c_book, t3), upper_exit(4.9763, c_book, t3)))

factor_delta <- sqrt(2 * 10.54^2 / 100)
cat(sprintf("delta scale factor = %.4f\n", factor_delta))
cat(sprintf("delta hat = %.4f * %.4f = %.4f mg/dl\n", theta_hat, factor_delta,
            theta_hat * factor_delta))
cat(sprintf("naive delta = %.4f * %.4f = %.4f mg/dl\n", 2.66 / sqrt(.80),
            factor_delta, (2.66 / sqrt(.80)) * factor_delta))
cat(sprintf("delta CI = (%.4f, %.4f)\n", .2432 * factor_delta,
            4.9763 * factor_delta))
cat(sprintf("delta CI if N=200: (%.4f, %.4f)\n",
            .2432 * sqrt(2 * 10.54^2 / 200),
            4.9763 * sqrt(2 * 10.54^2 / 200)))

## ---------------------------------------------------------------------------
## 7. Appendix II: truncation of very large boundaries
## ---------------------------------------------------------------------------
cat("\n== OBF-like five-look boundaries and truncation at 3 ==\n")
t5 <- (1:5) / 5
c5 <- c(4.8769, 3.3569, 2.6803, 2.2898, 2.0310)
alg_fast <- mvtnorm::GenzBretz(abseps = 1e-8, releps = 1e-8, maxpts = 2e6)
cat("Untruncated OBF-like boundaries (book): ",
    paste(sprintf("%.4f", c5), collapse = " "), "\n")
cat(sprintf("Cumulative alpha at looks 3-5: %.5f %.5f %.5f\n",
            1 - pmvnorm(lower = -c5[1:3], upper = c5[1:3],
                        corr = corr_mat(t5[1:3]), algorithm = alg_fast)[1],
            1 - pmvnorm(lower = -c5[1:4], upper = c5[1:4],
                        corr = corr_mat(t5[1:4]), algorithm = alg_fast)[1],
            1 - pmvnorm(lower = -c5, upper = c5,
                        corr = corr_mat(t5), algorithm = alg_fast)[1]))

# Truncate first two at 3, then solve c3, c4, c5 to preserve cumulative alpha
# at looks 3, 4, 5.
cum_target <- c(.00762, .02442, .05)
ct <- c(3, 3, NA, NA, NA)
for (k in 3:5) {
  f <- function(ck) {
    bounds <- c(ct[1:(k - 1)], ck)
    1 - pmvnorm(lower = -bounds, upper = bounds,
                corr = corr_mat(t5[1:k]), algorithm = alg_fast)[1] -
      cum_target[k - 2]
  }
  ct[k] <- uniroot(f, c(1.5, 5), tol = 1e-8)$root
}
cat("Truncated boundaries: ", paste(sprintf("%.4f", ct), collapse = " "), "\n")
cat(sprintf("Cumulative alpha after truncation at looks 3-5: %.5f %.5f %.5f\n",
            1 - pmvnorm(lower = -ct[1:3], upper = ct[1:3],
                        corr = corr_mat(t5[1:3]), algorithm = alg_fast)[1],
            1 - pmvnorm(lower = -ct[1:4], upper = ct[1:4],
                        corr = corr_mat(t5[1:4]), algorithm = alg_fast)[1],
            1 - pmvnorm(lower = -ct, upper = ct,
                        corr = corr_mat(t5), algorithm = alg_fast)[1]))
