# Chapter 1 verification: CAST table, early-trend reversal, DSMB arithmetic.
# Run with Rscript code/chapter-01.R

cat("R:", R.version.string, "\n\n")

## ---- Table 1.1: CAST as of 1988-09-16 ----
cast <- data.frame(
  arm = c("A", "B"),
  event = c(3, 19),
  no_event = c(573, 552)
)
cast$total <- cast$event + cast$no_event
cast$rate <- cast$event / cast$total
print(cast, row.names = FALSE)

pA <- cast$rate[1]; pB <- cast$rate[2]
cat(sprintf("\nEvent rate A = %.4f%%; B = %.4f%%\n", 100*pA, 100*pB))
cat(sprintf("Risk ratio B vs A = %.4f; risk difference = %.4f percentage points\n",
            pB/pA, 100*(pB-pA)))
cat(sprintf("Odds ratio = %.4f\n",
            (cast$event[2]/cast$no_event[2]) / (cast$event[1]/cast$no_event[1])))
ft <- fisher.test(matrix(c(3, 573, 19, 552), nrow = 2, byrow = TRUE))
cat(sprintf("Fisher exact two-sided p = %.6f\n", ft$p.value))
cat(sprintf("Total events = %d of %d (%.2f%%)\n",
            sum(cast$event), sum(cast$total), 100*sum(cast$event)/sum(cast$total)))

## ---- Early trend versus final answer ----
# Brownian motion: B(t) = theta*t + W(t); Z(t) = B(t)/sqrt(t).
# Given Z(t0)=z0, P(Z(1) > c) = 1 - Phi((c - sqrt(t0)*z0 - theta*(1-t0))/sqrt(1-t0)).
cond_power <- function(z0, t0, theta, c = 1.96) {
  1 - pnorm((c - sqrt(t0)*z0 - theta*(1-t0)) / sqrt(1-t0))
}
cat("\nConditional probability of final Z > 1.96 given Z(0.1) = -1.5:\n")
for (th in c(0, 1, 2, 2.5, 3, 4)) {
  cat(sprintf("  theta = %.1f : %.4f\n", th, cond_power(-1.5, 0.1, th)))
}
cat("\nSame, given Z(0.1) = 0:\n")
for (th in c(0, 2, 2.5, 3)) {
  cat(sprintf("  theta = %.1f : %.4f\n", th, cond_power(0, 0.1, th)))
}

## ---- Simulation check of the conditional probability ----
set.seed(20261103)
t0 <- 0.1; z0 <- -1.5; theta <- 2.5; nsim <- 200000
b_t0 <- z0 * sqrt(t0)
b_1 <- b_t0 + theta*(1-t0) + rnorm(nsim, 0, sqrt(1-t0))
cat(sprintf("\nSimulation (%d paths, theta=2.5): P(B(1)>1.96 | B(0.1)=%.4f) = %.4f\n",
            nsim, b_t0, mean(b_1 > 1.96)))
cat(sprintf("Theoretical value: %.4f\n", cond_power(z0, t0, theta)))
