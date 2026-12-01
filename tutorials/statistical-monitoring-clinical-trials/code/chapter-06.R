# Chapter 6: practical survival monitoring
# Verifies the staggered-entry example, BHAT calculations, and the
# spending-function "fix-up" examples.

S <- function(t) outer(t, t, function(a, b) sqrt(pmin(a, b)/pmax(a, b)))
alg <- mvtnorm::GenzBretz(abseps = 1e-10, releps = 1e-10, maxpts = 4e6)

## ---------------------------------------------------------------
## 1. Staggered entry: three patients, looks at calendar days 20/40
## ---------------------------------------------------------------
# Patient 1: T, entry 0, death at follow-up 7
# Patient 2: C, entry 0, death at follow-up 9
# Patient 3: T, entry 30, alive at calendar 40 (10 days of follow-up)
pat <- data.frame(
  id = 1:3, trt = c(1, 0, 1), entry = c(0, 0, 30),
  death = c(7, 9, Inf)
)

logrank_at <- function(tc, verbose = FALSE) {
  # observed follow-up and death indicator at calendar time tc
  X <- pmax(pmin(pat$death, tc - pat$entry), 0)
  Delta <- as.integer(pat$death <= tc - pat$entry)
  # event times observed by tc
  ev <- sort(unique(X[Delta == 1]))
  OminusE <- 0; V <- 0
  for (u in ev) {
    risk <- X >= u
    n <- sum(risk); nT <- sum(pat$trt[risk])
    d <- sum(Delta == 1 & X == u); dT <- sum(Delta == 1 & X == u & pat$trt == 1)
    OminusE <- OminusE + dT - d * nT / n
    if (n > 1) V <- V + d * (nT / n) * (1 - nT / n) * (n - d) / (n - 1)
    if (verbose) {
      cat(sprintf("  u=%g: risk={%s} (n=%d, nT=%d), deaths=%d (T=%d), O-E=%.4f\n",
                  u, paste(pat$id[risk], collapse = ","), n, nT, d, dT,
                  dT - d * nT / n))
    }
  }
  c(Z = OminusE / sqrt(V), OminusE = OminusE, V = V)
}

cat("== Staggered entry ==\n")
for (tc in c(20, 30, 36.9, 37, 38, 39, 40)) {
  cat(sprintf("calendar day %g:\n", tc))
  z <- logrank_at(tc, verbose = TRUE)
  cat(sprintf("  Z = %.4f  (O-E = %.4f, V = %.4f)\n", z["Z"], z["OminusE"], z["V"]))
}

## ---------------------------------------------------------------
## 2. BHAT: information fraction, B-value, conditional power
## ---------------------------------------------------------------
cat("\n== BHAT ==\n")
t <- 318/398
Z <- 2.82
B <- sqrt(t) * Z
cat(sprintf("t = %.4f, B = %.4f, expected final z = %.4f\n", t, B, B/t))
cp_trend <- 1 - pnorm((1.96 - B - (B/t) * (1 - t)) / sqrt(1 - t))
cp_null  <- 1 - pnorm((1.96 - B) / sqrt(1 - t))
cat(sprintf("CP (current trend) = %.5f\n", cp_trend))
cat(sprintf("CP (null)          = %.5f\n", cp_null))
cat(sprintf("1 - Phi(-2.66) = %.5f; 1 - Phi(-1.25) = %.5f\n",
            1 - pnorm(-2.66), 1 - pnorm(-1.25)))

## ---------------------------------------------------------------
## 3. Power spending function 0.025 t^1.5: fix-up when the final
##    number of deaths is over- or under-estimated
## ---------------------------------------------------------------
sp <- function(t) .025 * t^1.5

cat("\n== Example A: 100 projected, looks after 28, 54, 85 deaths ==\n")
tA <- c(28, 54, 85) / 100
# first look
c1 <- qnorm(1 - sp(tA[1]))
cat(sprintf("spend(%.2f) = %.6f, c1 = %.4f\n", tA[1], sp(tA[1]), c1))
# second look: cumulative alpha at .54, correlation sqrt(28/54)
f2 <- function(x) mvtnorm::pmvnorm(upper = c(c1, x),
                                   corr = S(tA[1:2]), algorithm = alg)[1] -
  (1 - sp(tA[2]))
c2 <- uniroot(f2, c(1, 6))$root
cat(sprintf("spend(%.2f) = %.6f, c2 = %.4f\n", tA[2], sp(tA[2]), c2))
# final look: true information fractions 28/85 and 54/85, t3 = 1
tB <- c(28, 54, 85) / 85
f3 <- function(x) mvtnorm::pmvnorm(upper = c(c1, c2, x),
                                   corr = S(tB), algorithm = alg)[1] - (1 - .025)
c3 <- uniroot(f3, c(1, 5))$root
cat(sprintf("c3 = %.4f (book 2.056)\n", c3))

cat("\n== Example B: 80 projected, 20 and 47 deaths, then revise to 100 ==\n")
t1 <- 20/80; t2 <- 47/80
c1b <- qnorm(1 - sp(t1))
cat(sprintf("spend(%.4f) = %.6f, c1 = %.4f (book 2.7344)\n", t1, sp(t1), c1b))
f2b <- function(x) mvtnorm::pmvnorm(upper = c(c1b, x),
                                    corr = S(c(t1, t2)), algorithm = alg)[1] -
  (1 - sp(t2))
c2b <- uniroot(f2b, c(1, 6))$root
cat(sprintf("spend(%.4f) = %.6f, c2 = %.4f (book 2.3612)\n", t2, sp(t2), c2b))

# fixed-up spending function alpha*'(t) = a + b t^1.5
a2 <- sp(t2)
a <- a2 + ((.025 - a2) / (.025 - sp(47/100))) * (0 - sp(47/100))
b <- ((.025 - a2) / (.025 - sp(47/100))) * .025
cat(sprintf("alpha*'(t) = %.4f + %.4f t^1.5\n", a, b))
cat(sprintf("alpha*'(.71) = %.5f (book 0.0168)\n", a + b * .71^1.5))

# boundary at t = .71 using the ORIGINAL information fractions .20 and .47
f3b <- function(x) mvtnorm::pmvnorm(upper = c(c1b, c2b, x),
                                    corr = S(c(20/100, 47/100, .71)),
                                    algorithm = alg)[1] - (1 - .0168)
c3b <- uniroot(f3b, c(1, 5))$root
cat(sprintf("c3 = %.4f (book 2.3549)\n", c3b))

## ---------------------------------------------------------------
## 4. RALES: nominal p-value and an OBF-like boundary reconstruction
## ---------------------------------------------------------------
cat("\n== RALES ==\n")
cat(sprintf("t = 620/1088 = %.4f\n", 620/1088))
cat(sprintf("two-sided p for z = 3.75: %.6f (book .00018)\n",
            2 * (1 - pnorm(3.75))))
# OBF-like spending, one-sided .025: cumulative alpha at t=.57,
# with an earlier look at t=.40 (teaching assumption)
z2 <- qnorm(1 - .025/2)
sp_obf <- function(t) 2 * (1 - pnorm(z2 / sqrt(t)))
cat(sprintf("OBF cumulative alpha(.40) = %.6f, alpha(.57) = %.6f\n",
            sp_obf(.40), sp_obf(.57)))
cat(sprintf("incremental alpha at .57 = %.6f -> c = %.3f (book 2.79)\n",
            sp_obf(.57) - sp_obf(.40), qnorm(1 - (sp_obf(.57) - sp_obf(.40)))))

## ---------------------------------------------------------------
## 5. Entry-criteria change: when does adding patients reduce power?
## ---------------------------------------------------------------
cat("\n== Entry criteria: threshold for delta* ==\n")
m <- 100; n <- 200; delta <- 1
thr <- (sqrt(m * n) - m) * delta / (n - m)
cat(sprintf("m=%d, n=%d: expected z falls below the m-only value if delta* < %.4f\n",
            m, n, thr))
