# Chapter 11: Adaptive Sample Size Methods
# Proschan, Lan, Wittes (2006), printed pages 185-212 (PDF 198-225)
#
# Reproduces the chapter's numerical examples and adds teaching calculations
# used in the lecture.  Base R except mvtnorm for small multivariate-normal
# probabilities.

suppressPackageStartupMessages(library(mvtnorm))

## ---------------------------------------------------------------------------
## 1. Sample size formulas and Stein's example
## ---------------------------------------------------------------------------

z_a <- qnorm(.975)
z_b <- qnorm(.80)
n_plan <- 2 * 15^2 * (z_a + z_b)^2 / 5^2
cat("== Example 11.1: planned sample size ==\n")
cat(sprintf("2*15^2*(1.96+.84)^2/5^2 = %.3f -> %d per arm\n",
            n_plan, ceiling(n_plan)))

n1C <- 70; n1T <- 72
df1 <- n1C + n1T - 2
t_a <- qt(.975, df1); t_b <- qt(.80, df1)
cat(sprintf("df=%d, t_.975=%.3f, t_.20=%.3f\n", df1, t_a, t_b))

n_stein <- 2 * 144 * (t_a + t_b)^2 / 5^2
cat(sprintf("Stein n = 2*144*(%.3f+%.3f)^2/25 = %.3f -> %d per arm\n",
            t_a, t_b, n_stein, ceiling(n_stein)))

# Final data
nC <- 95; nT <- 94
se_stein <- sqrt(144 * (1/nC + 1/nT))
t_stein <- (-3 - 1) / se_stein
p_stein <- 2 * pt(-abs(t_stein), df1)
se_naive <- sqrt(174 * (1/nC + 1/nT))
t_naive <- (-3 - 1) / se_naive
p_naive <- 2 * pt(-abs(t_naive), nC + nT - 2)
cat(sprintf("Stein t = %.3f, p = %.4f\n", t_stein, p_stein))
cat(sprintf("Naive t = %.3f, p = %.4f (df=%d)\n", t_naive, p_naive, nC + nT - 2))

# Confidence-interval sample size
n_ci <- 2 * t_a^2 * 144 / 3^2
cat(sprintf("CI half-width 3: n = %.2f -> %d per arm\n", n_ci, ceiling(n_ci)))

## ---------------------------------------------------------------------------
## 2. Conditional type I error of Stein's test
## ---------------------------------------------------------------------------
# sigma = 1, delta = 1, 80% power, n1 = 5 per arm.
# t_.025,8 = 2.306, t_.20,8 = .889.
# If s1 <= .495, no second stage is needed.  Conditional on that event,
# the type I error rate is computed exactly by integrating over s1.

cat("\n== Conditional type I error of Stein's test ==\n")
n1 <- 5; df <- 2 * (n1 - 1)
ta8 <- qt(.975, df); tb8 <- qt(.80, df)
s_cut <- sqrt(n1 / (2 * (ta8 + tb8)^2))
cat(sprintf("t_.025,8=%.3f, t_.20,8=%.3f, s1 cutoff=%.3f\n", ta8, tb8, s_cut))

# Density of s1: 2*df*s1*dchisq(df*s1^2, df), because df*s1^2 ~ chi^2_df.
sgrid <- seq(0, s_cut, length.out = 20001)
dens <- 2 * df * sgrid * dchisq(df * sgrid^2, df)
cond_err <- sum(2 * (1 - pnorm(ta8 * sgrid)) * dens) * (sgrid[2] - sgrid[1]) /
  sum(dens * (sgrid[2] - sgrid[1]))
cat(sprintf("Exact conditional type I error given s1 <= %.3f: %.4f\n",
            s_cut, cond_err))
cat(sprintf("Book's lower bound 2{1-Phi(1.141)} = %.4f\n",
            2 * (1 - pnorm(1.141))))

# Unconditional type I error by simulation (should be .05).
set.seed(1101)
B <- 200000
s1 <- sqrt(rchisq(B, df) / df)
n_final <- pmax(n1, 2 * s1^2 * (ta8 + tb8)^2)
dhat <- rnorm(B, 0, sqrt(2 / n_final))
reject <- abs(dhat) / sqrt(2 * s1^2 / n_final) > ta8
cat(sprintf("Simulated unconditional type I error: %.4f\n", mean(reject)))
cat(sprintf("Conditional type I error given n=n1: %.4f\n",
            mean(reject[n_final == n1])))

## ---------------------------------------------------------------------------
## 3. Binary outcome sample sizes
## ---------------------------------------------------------------------------

cat("\n== Binary outcome sample sizes (90% power) ==\n")
n_bin <- function(pC, pT, alpha = .05, power = .90) {
  p <- (pC + pT) / 2
  (qnorm(1 - alpha/2) * sqrt(2 * p * (1 - p)) +
     qnorm(power) * sqrt(pC * (1 - pC) + pT * (1 - pT)))^2 / (pC - pT)^2
}
cat(sprintf("pC=.25, pT=.20: %.1f per arm\n", n_bin(.25, .20)))
cat(sprintf("pC=.22, pT=.176: %.1f per arm\n", n_bin(.22, .176)))
cat(sprintf("pC=.21, pT=.168: %.1f per arm\n", n_bin(.21, .168)))
cat(sprintf("blinded: overall=.321, R=.80 -> pC=%.4f, pT=%.4f, n=%.1f\n",
            2 * .321 / 1.8, 2 * .8 * .321 / 1.8,
            n_bin(2 * .321 / 1.8, 2 * .8 * .321 / 1.8)))

# Identity (11.7) and the blinded variance estimator (11.8)
cat("\n== Blinded variance identity ==\n")
n1b <- 71; s1b2 <- 144; d1 <- 5
lumped <- (n1b * d1^2 / 2 + 2 * (n1b - 1) * s1b2) / (2 * n1b - 1)
cat(sprintf("lumped variance = %.3f; ratio to pooled = %.4f\n",
            lumped, lumped / s1b2))
cat(sprintf("(11.8) with delta0=5: %.4f\n",
            ((2*n1b - 1) * lumped - n1b * 25 / 2) / (2 * (n1b - 1))))
cat(sprintf("approx 1 + e^2/4 = %.4f; exact ratio = %.4f\n",
            1 + (5/12)^2 / 4, lumped / s1b2))

## ---------------------------------------------------------------------------
## 4. Example 11.2: HbA1c trial with monitoring
## ---------------------------------------------------------------------------

cat("\n== Example 11.2: OBF boundaries and sample size ==\n")
# Lan-DeMets OBF spending used in the book's Example 11.2:
# one-sided spend alpha_1(t) = 2{1 - Phi(z_{.0125}/sqrt(t))}, which reaches
# .025 at t = 1.  The two-sided boundary spends 2*alpha_1(t).
spend1 <- function(t) 2 * (1 - pnorm(qnorm(1 - .05/4) / sqrt(t)))
tt <- c(.5, .75, 1)
S <- function(t) outer(t, t, function(a, b) sqrt(pmin(a, b) / pmax(a, b)))
alg <- mvtnorm::GenzBretz(abseps = 1e-12, releps = 1e-12, maxpts = 4e6)

bounds <- numeric(3)
bounds[1] <- qnorm(1 - spend1(tt[1]))
for (j in 2:3) {
  fn <- function(x) {
    bb <- c(bounds[1:(j - 1)], x)
    1 - mvtnorm::pmvnorm(lower = -bb, upper = bb,
                         corr = S(tt[1:j]), algorithm = alg)[1] - 2 * spend1(tt[j])
  }
  bounds[j] <- uniroot(fn, c(1.5, 5), tol = 1e-10)$root
}
cat(sprintf("boundaries: %.4f %.4f %.4f\n", bounds[1], bounds[2], bounds[3]))
cat(sprintf("p-value boundaries: %.4f %.4f %.4f\n",
            2 * (1 - pnorm(bounds[1])), 2 * (1 - pnorm(bounds[2])),
            2 * (1 - pnorm(bounds[3]))))
cat(sprintf("one-sided spending: %.5f %.5f %.5f; two-sided: %.5f %.5f %.5f\n",
            spend1(tt[1]), spend1(tt[2]), spend1(tt[3]),
            2*spend1(tt[1]), 2*spend1(tt[2]), 2*spend1(tt[3])))

drift <- 3.2711
N0 <- 2 * drift^2 / .4^2
cat(sprintf("N = 2*(3.2711)^2/.4^2 = %.2f -> %d per arm\n", N0, ceiling(N0)))
N1 <- 2 * 1.3^2 * drift^2 / .4^2
cat(sprintf("with s=1.3: n = %.2f -> %d per arm\n", N1, ceiling(N1)))

## ---------------------------------------------------------------------------
## 5. Treatment-effect adaptive methods
## ---------------------------------------------------------------------------

cat("\n== Treatment-effect adaptive methods ==\n")
# One-sided .05: maximal type I error of the naive two-stage z test.
alpha <- .05
bound <- alpha + exp(-qnorm(1 - alpha)^2 / 2) / 4
cat(sprintf("alpha + exp(-z_alpha^2/2)/4 = %.4f\n", bound))

# Equally weighted z: Z1=0, Z2=2.5.
z_eq <- (0 + 2.5) / sqrt(2)
cat(sprintf("(0+2.5)/sqrt(2) = %.4f\n", z_eq))

# Example 11.4: cumulative z after changing stage sizes.
z1 <- .20; z2 <- .55
cum2 <- sqrt(100/150) * z1 + sqrt(50/150) * z2
cat(sprintf("cumulative z at look 2 = %.4f\n", cum2))

# Conditional error functions and conditional power.
# A(z1) for the equally weighted z method, Bauer-Kohne, and circular method.
A_eq <- function(z1, alpha = .025) 1 - pnorm(sqrt(2) * qnorm(1 - alpha) - z1)
A_bk <- function(z1, alpha = .025) {
  # Fisher combination with two equal stages: -2 log(p1 p2) >= chi^2_{4,alpha}.
  # Given p1, reject if p2 <= c/p1, where c = exp(-chi^2_{4,alpha}/2).
  c4 <- qchisq(1 - alpha, 4)
  p1 <- 1 - pnorm(z1)
  pmin(1, exp(-c4/2) / p1)
}
k_circ <- sqrt(2 * log(1 / (2 * .025)))
A_circ <- function(z1, k = k_circ) {
  ifelse(z1 >= k, 1, ifelse(z1 <= -k, 0, 1 - pnorm(sqrt(k^2 - z1^2))))
}
for (zz in c(-1, 0, .5, 1, 1.5, 2, 2.5, 3)) {
  cat(sprintf("z1=%4.1f  A_eq=%.4f  A_bk=%.4f  A_circ=%.4f\n",
              zz, A_eq(zz), A_bk(zz), A_circ(zz)))
}
cat(sprintf("circular k = %.4f\n", k_circ))

# Conditional power at n2/n1 = 1 for a standardized effect d = delta/sqrt(2 sigma^2/n1).
CP <- function(z1, n2, d, A) {
  zA <- qnorm(1 - A(z1))
  1 - pnorm(zA - d * sqrt(n2))
}
cat("\nConditional power, d = .5, n2/n1 = 1:\n")
for (zz in c(0, .5, 1, 1.5, 2)) {
  cat(sprintf("z1=%4.1f  CP_eq=%.3f  CP_bk=%.3f  CP_circ=%.3f\n",
              zz, CP(zz, 1, .5, A_eq), CP(zz, 1, .5, A_bk),
              CP(zz, 1, .5, A_circ)))
}

## ---------------------------------------------------------------------------
## 6. Naive t under a restricted adaptive design: a small simulation
## ---------------------------------------------------------------------------
# Design: two-sided alpha=.05, 90% power for effect size e0=.5, n0=84 per arm.
# First stage n1=42 per arm; re-estimate n from s1^2, restricted to n >= n0.
# Under H0, simulate the naive pooled t and the fixed-sample t.

cat("\n== Naive t under a restricted design (simulation) ==\n")
set.seed(1102)
n0 <- ceiling(2 * (qnorm(.975) + qnorm(.90))^2 / .5^2)
n1 <- as.integer(n0 / 2)
B <- 50000
s1 <- sqrt(rchisq(B, 2 * (n1 - 1)) / (2 * (n1 - 1)))
n_re <- pmax(n0, ceiling(2 * s1^2 * (qnorm(.975) + qnorm(.90))^2 / .5^2))
# Generate final data directly: stage-1 mean difference and stage-2 mean difference.
d1 <- rnorm(B, 0, sqrt(2 / n1))
d2 <- rnorm(B, 0, sqrt(2 / (n_re - n1)))
d_final <- (n1 * d1 + (n_re - n1) * d2) / n_re
# Pooled variance from two stages (equal variances, possibly unequal sizes).
# For simplicity simulate the pooled variance as a weighted average of stage
# variances with the appropriate degrees of freedom.
v1 <- rchisq(B, 2 * (n1 - 1)) / (2 * (n1 - 1))
v2 <- rchisq(B, 2 * (n_re - n1 - 1)) / (2 * (n_re - n1 - 1))
sp2 <- ((n1 - 1) * v1 + (n_re - n1 - 1) * v2) / (n_re - 2)
t_naive <- d_final / sqrt(sp2 * 2 / n_re)
p_naive <- 2 * pt(-abs(t_naive), 2 * n_re - 2)
cat(sprintf("n0=%d, n1=%d; simulated naive type I error = %.4f\n",
            n0, n1, mean(p_naive < .05)))
cat(sprintf("mean final n = %.1f; proportion n=n0 = %.3f\n",
            mean(n_re), mean(n_re == n0)))

## ---------------------------------------------------------------------------
## 7. Table 11.5 (transcription check)
## ---------------------------------------------------------------------------
cat("\n== Table 11.5 (book values) ==\n")
cat("Continuous unblinded: pooled variance; independent; Stein/naive t; yes\n")
cat("Dichotomous unblinded: control proportion; negatively correlated; naive proportions; yes\n")
cat("Continuous blinded: lumped variance; naive t; yes\n")
cat("Dichotomous blinded: combined event proportion; naive proportions; yes\n")
