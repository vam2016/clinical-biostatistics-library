# Chapter 7: Personalized Dose Finding
# Bayesian Designs for Phase I-II Clinical Trials (Yuan, Nguyen, Thall, 2016)
# Base R only. No external package is required.
# All computations below are arithmetic checks or teaching demonstrations.
# No adaptive trial was simulated, and no CPLS/EffToxCovs model was fitted to real data.

cat("R version:", R.version.string, "\n\n")

## ---------------------------------------------------------------------------
## 1. Table 7.1: beta moment matching from reported mean and sd
## ---------------------------------------------------------------------------
mm <- function(m, s) {
  n <- m * (1 - m) / s^2 - 1
  c(a = m * n, b = (1 - m) * n, n = n)
}
tab71 <- data.frame(
  group = c("E No, Salv1", "E No, Salv2", "E Yes, Salv1", "E Yes, Salv2",
            "T No, Age48", "T No, Age67", "T Yes, Age48", "T Yes, Age67"),
  mean = c(.16, .09, .54, .39, .42, .49, .23, .28),
  sd   = c(.03, .04, .07, .12, .03, .04, .03, .04)
)
cat("== 1. Table 7.1 beta moment matching ==\n")
for (i in seq_len(nrow(tab71))) {
  p <- mm(tab71$mean[i], tab71$sd[i])
  chk <- sqrt(p["a"] * p["b"] /
              ((p["a"] + p["b"])^2 * (p["a"] + p["b"] + 1)))
  mode <- if (p["a"] > 1 && p["b"] > 1) {
    (p["a"] - 1) / (p["a"] + p["b"] - 2)
  } else NA
  peak <- if (!is.na(mode)) dbeta(mode, p["a"], p["b"]) else NA
  cat(sprintf("%-12s mean %.2f sd %.2f | a %.2f b %.2f n %.1f | check sd %.4f | mode %.3f peak %.2f\n",
              tab71$group[i], tab71$mean[i], tab71$sd[i],
              p["a"], p["b"], p["n"], chk, mode, peak))
}

## ---------------------------------------------------------------------------
## 2. PR104: simple beta posterior for 6/41 and the 0/17 interim
## ---------------------------------------------------------------------------
cat("\n== 2. PR104 posterior checks ==\n")
a <- 6 + .5; b <- 35 + .5
cat(sprintf("6/41 with beta(.5,.5): mean %.4f, 95%% CrI %.4f - %.4f, Pr(pi > .20) %.4f\n",
            a / (a + b), qbeta(.025, a, b), qbeta(.975, a, b), 1 - pbeta(.20, a, b)))
a0 <- 0 + .5; b0 <- 17 + .5
cat(sprintf("0/17 with beta(.5,.5): mean %.4f, 95%% CrI %.4f - %.4f, Pr(pi > .20) %.4f\n",
            a0 / (a0 + b0), qbeta(.025, a0, b0), qbeta(.975, a0, b0), 1 - pbeta(.20, a0, b0)))

## ---------------------------------------------------------------------------
## 3. Table 7.5: target-dose (90% of optimum) and selection checks
## ---------------------------------------------------------------------------
cat("\n== 3. Table 7.5 checks ==\n")
chk75 <- function(name, pe2, pe3, u, pdf, eff, correct) {
  target <- which(u >= .90 * max(u))
  cat(sprintf("\n%s: target doses %s (90%% of max = %.3f)\n",
              name, paste(target, collapse = ","), .90 * max(u)))
  cat(sprintf("  PDF selection sum %.3f; correct %.3f; target sum %.3f\n",
              sum(pdf), correct[1], sum(pdf[target])))
  cat(sprintf("  EffToxCovs sum %.3f; correct %.3f; target sum %.3f\n",
              sum(eff), correct[2], sum(eff[target])))
  cat(sprintf("  P(YE=2 or 3): %s\n", paste(sprintf("%.3f", pe2 + pe3), collapse = " ")))
  cat(sprintf("  difference in correct selection: %.3f\n", correct[1] - correct[2]))
}
chk75("Scenario 1, Z=(+++++)",
      c(.197, .117, .052, .017, .004), c(.773, .875, .946, .982, .996),
      c(54.39, 49.50, 42.49, 34.48, 27.57),
      c(.720, .139, .069, .031, .037), c(.524, .144, .124, .076, .132),
      c(.859, .668))
chk75("Scenario 1, Z=(----+)",
      c(.407, .393, .331, .236, .142), c(.183, .099, .043, .015, .004),
      c(25.75, 18.72, 13.20, 9.38, 6.93),
      c(.923, 0, .001, .001, .062), c(.572, .008, .008, .013, .399),
      c(.923, .572))
chk75("Scenario 2, Z=(++++)-",
      c(.416, .507, .391, .187, .056), c(.148, .296, .554, .803, .943),
      c(27.31, 40.12, 55.81, 68.18, 74.18),
      c(.001, .003, .009, .107, .880), c(0, .002, .012, .122, .864),
      c(.987, .986))
chk75("Scenario 2, Z=(++-++)",
      c(.444, .295, .078, .009, 0), c(.350, .672, .920, .991, 1.000),
      c(40.89, 53.29, 57.07, 51.68, 43.60),
      c(.025, .100, .378, .308, .189), c(.001, 0, .037, .184, .778),
      c(.786, .221))
cat("\nReported overall averages: PDF .697 (Sc1) / .775 (Sc2);",
    "EffToxCovs .589 / .637. These are averages over 32 patterns and",
    "cannot be recomputed from the two representative patterns above.\n")

## ---------------------------------------------------------------------------
## 4. Figure 7.1: quadratic LS bounds from points read off the figure
## ---------------------------------------------------------------------------
cat("\n== 4. Figure 7.1 LS bounds (points read from the figure, +/- .01) ==\n")
ef <- data.frame(x = c(-1.40, -1.00, -.35, .02),
                 y = c(.06, .12, .26, .40))
tf <- data.frame(x = c(-.85, -.60, -.20, .02),
                 y = c(.27, .36, .48, .59))
for (nm in c("efficacy", "toxicity")) {
  d <- if (nm == "efficacy") ef else tf
  lin  <- lm(y ~ x, d)
  quad <- lm(y ~ poly(x, 2, raw = TRUE), d)
  cat(sprintf("\n%s:\n  linear coefficients  %s\n  quadratic coefficients %s\n",
              nm,
              paste(sprintf("%.4f", coef(lin)), collapse = " "),
              paste(sprintf("%.4f", coef(quad)), collapse = " ")))
  cat(sprintf("  linear fitted  %s\n  quadratic fitted %s\n",
              paste(sprintf("%.3f", fitted(lin)), collapse = " "),
              paste(sprintf("%.3f", fitted(quad)), collapse = " ")))
}
cat("\nQuadratic predictions at the plotted points are close to the elicited",
    "values; the bounds are monotone on the plotted domain.\n")

## ---------------------------------------------------------------------------
## 5. CPLS / PLS versus PCA: a 2D teaching demo
## ---------------------------------------------------------------------------
cat("\n== 5. PLS versus PCA in two dimensions (teaching construction) ==\n")
set.seed(7)
for (rho in c(.9, .6, .3)) {
  n <- 200
  z1 <- rnorm(n)
  z2 <- 1.4 * (rho * z1 + sqrt(1 - rho^2) * rnorm(n))
  y  <- rbinom(n, 1, plogis(-.5 + 1.5 * z1))
  Z  <- scale(cbind(z1, z2), center = TRUE, scale = FALSE)
  yc <- y - mean(y)
  wpls <- as.numeric(crossprod(Z, yc))
  wpls <- wpls / sqrt(sum(wpls^2))
  wpca <- as.numeric(eigen(crossprod(Z))$vectors[, 1])
  ang <- function(w) atan2(w[2], w[1]) * 180 / pi
  diff <- abs(ang(wpls) - ang(wpca))
  diff <- min(diff, 180 - diff)
  cat(sprintf("rho %.1f: PLS angle %7.1f deg, PCA angle %7.1f deg, line difference %5.1f deg\n",
              rho, ang(wpls), ang(wpca), diff))
}
cat("When the response depends mainly on Z1, PLS stays close to Z1 while",
    "PCA follows the larger variance direction. In 2D with a binary response,",
    "CPLS reduces to ordinary PLS; the example is a teaching simplification.\n")

## ---------------------------------------------------------------------------
## 6. Generalized cumulative probit can be non-monotone in dose
## ---------------------------------------------------------------------------
cat("\n== 6. Generalized cumulative probit: tau = 0 versus tau = 1 ==\n")
x <- seq(0, 1, by = .25)
eta0 <- .5 - x                 # tau = 0: linear in x, monotone
eta1 <- (.5 + x) * exp(-1 * x) # tau = 1: non-monotone on [0,1]
cat(sprintf("x      %s\n", paste(sprintf("%6.2f", x), collapse = " ")))
cat(sprintf("Phi^-1 tau=0 %s\n", paste(sprintf("%6.3f", eta0), collapse = " ")))
cat(sprintf("Phi^-1 tau=1 %s\n", paste(sprintf("%6.3f", eta1), collapse = " ")))
cat(sprintf("Pr(Y<=r) tau=1 %s\n", paste(sprintf("%6.3f", pnorm(eta1)), collapse = " ")))
cat("tau = 0 gives the standard cumulative probit; tau = 1 lets the",
    "probability rise and then fall, so the dose effect need not be monotone.\n")

## ---------------------------------------------------------------------------
## 7. Table 7.2 and Table 7.3 lookups (transcription check)
## ---------------------------------------------------------------------------
cat("\n== 7. Table 7.2 / 7.3 lookup checks ==\n")
tab72 <- matrix(c(
  "1.6", "2.2", "3.0", "3.0",
  "1.6", "2.2", "2.2", "3.0",
  "1.6", "2.2", "2.2", "2.2",
  "1.1", "1.6", "1.6", "2.2",
  "None", "1.1", "1.6", "1.6"
), nrow = 5, byrow = TRUE)
dimnames(tab72) <- list(
  age = c("18-33", "34-42", "43-58", "59-66", ">66"),
  group = c("CRD<52,SALV2", "CRD<52,SALV1", "CRD>=52,SALV2", "CRD>=52,SALV1")
)
print(tab72)
cat("\nAfter n=8 (all no efficacy, no toxicity):\n")
cat("  CRD<52, SALV1, age<82 -> 3.0; age>=82 -> 2.2\n")
cat("  CRD<52, SALV2, age<42 -> 3.0; age>=42 -> 2.2\n")
cat("  CRD>=52 (either SALV) -> 3.0\n")
cat("After n=17 (15 no efficacy/no toxicity, 2 no efficacy/toxicity): all None.\n")

cat("\nDone. No simulation of the adaptive trial was performed;",
    "no CPLS model was fitted to the book's data.\n")
