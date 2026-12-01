# Chapter 2 verification: B-values, joint probabilities, information fractions.
# Run with Rscript code/chapter-02.R

cat("R:", R.version.string, "\n\n")

## ---- Example 2.1: paired eye trial ----
z1 <- 1.44; t1 <- 0.50
cat(sprintf("Example 2.1: Z(0.50)=%.3f, B(0.50)=sqrt(0.5)*1.44=%.3f\n\n",
            z1, sqrt(t1)*z1))

## ---- Example 2.2: three looks, boundaries 2.963, 2.359, 2.014 ----
tt <- c(0.50, 0.75, 1.00)
zz <- c(0.55, -0.20, 0.23)
bb <- sqrt(tt) * zz
cat("Example 2.2 B-values:\n"); print(data.frame(t=tt, Z=zz, B=round(bb,3)))

S <- outer(tt, tt, function(a,b) sqrt(pmin(a,b)/pmax(a,b)))
cat("\nCorrelation matrix of Z:\n"); print(round(S, 3))

bnd <- c(2.963, 2.359, 2.014)
p1 <- 1 - pnorm(bnd[1])
p12 <- 1 - mvtnorm::pmvnorm(upper = bnd[1:2], corr = S[1:2,1:2])[1]
p123 <- 1 - mvtnorm::pmvnorm(upper = bnd, corr = S)[1]
cat(sprintf("\nCumulative crossing: first=%.4f, by second=%.4f, by third=%.4f\n",
            p1, p12, p123))
cat(sprintf("Incremental at look 2 = %.4f, at look 3 = %.4f\n",
            p12 - p1, p123 - p12))

## ---- Example 2.3: survival, invariance to final event count ----
n <- c(20, 50, 122); N1 <- 200; N2 <- 190
z <- c(-0.162, 0.258, 1.384)
cat("\nExample 2.3:\n")
cat("B with N=200:", round(sqrt(n/N1)*z, 3), "\n")
cat("B with N=190:", round(sqrt(n/N2)*z, 3), "\n")
cat("Ratios t_i/t_j invariant:",
    all.equal((n/N1)[1]/(n/N1)[2], (n/N2)[1]/(n/N2)[2]), "\n")

## ---- Example 2.4: information fraction corrected at end ----
t_planned <- 1/3
t_correct <- (0.153^-2) / (0.095^-2)
cat(sprintf("\nExample 2.4: planned t=%.3f, corrected t=%.4f\n", t_planned, t_correct))
c1 <- qnorm(1 - 0.01/2)
cat(sprintf("c1 for two-sided 0.01 = %.4f\n", c1))
# solve c2 for P(|Z(t1)|>=c1 union |Z(1)|>=c2)=0.05, t1=0.386
f <- function(c2) {
  r <- sqrt(t_correct)
  S2 <- matrix(c(1, r, r, 1), 2)
  1 - mvtnorm::pmvnorm(lower = c(-c1, -c2), upper = c(c1, c2), corr = S2)[1]
}
c2 <- uniroot(function(x) f(x) - 0.05, c(0.5, 4))$root
cat(sprintf("c2 solving cumulative two-sided 0.05 = %.4f (book: 2.014)\n", c2))

## ---- Example 2.5: mixed model arithmetic ----
RSS <- 45.6373; df <- 42
s2e <- RSS/df
pooled_var <- (9*1.1628 + 9*1.4957)/18
invSSX <- 2.2666
s2b <- pooled_var - s2e*(1/20)*invSSX
SSX1 <- 6.425*5.25
var_b1 <- s2e/SSX1 + s2b
var_d1 <- 2*var_b1/40
I1 <- 1/var_d1
I_t <- 1/(0.5078^2)
t_hat <- I_t/I1
Z_t <- 1.6544/0.5078
B_t <- sqrt(t_hat)*Z_t
cat("\nExample 2.5:\n")
cat(sprintf("sigma_e^2 = %.4f (book 1.0866)\n", s2e))
cat(sprintf("pooled slope variance = %.4f (book 1.3293)\n", pooled_var))
cat(sprintf("sigma_b^2 = %.4f (book 1.2062)\n", s2b))
cat(sprintf("SSX(1) = %.4f (book 33.7313)\n", SSX1))
cat(sprintf("var b(1) = %.4f (book 1.2384)\n", var_b1))
cat(sprintf("var delta(1) = %.4f (book 0.0619)\n", var_d1))
cat(sprintf("I(1) = %.4f (book 16.1551)\n", I1))
cat(sprintf("I(t) = %.4f (book 3.8781), t = %.4f (book 0.24)\n", I_t, t_hat))
cat(sprintf("Z(t) = %.3f (book 3.258), B(t) = %.3f (book 1.596)\n", Z_t, B_t))

## ---- Covariance structure check ----
cat("\nCheck cov{Z(s),Z(t)} = sqrt(s/t):\n")
for (s in c(0.25, 0.5)) for (t in c(0.75, 1)) {
  cat(sprintf("  s=%.2f t=%.2f -> %.3f\n", s, t, sqrt(s/t)))
}
