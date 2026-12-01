# Chapter 13: Optimizing Intra-Arterial tPA
# Base R only (R 4.6.0). All values from the book are transcribed;
# model calculations use teaching parameters that are NOT the book's
# unreported simulation values. No MCMC and no trial simulation are run.

cat("R version:", R.version$version.string, "\n\n")

## ---------------------------------------------------------------------------
## 1. Table 13.1: elicited utilities and the 15-minute observation intervals
## ---------------------------------------------------------------------------
cat("== 1. Table 13.1 utilities ==\n")
labels <- c("0", "1-15", "16-30", "31-45", "46-60",
            "61-75", "76-90", "91-105", "106-120", ">120")
u_no  <- c(100, 95, 90, 85, 80, 75, 70, 60, 50, 30)
u_sich<- c(7, 6.5, 6, 5, 4.5, 4, 2, 1, 0, 0)
ut <- data.frame(minutes = labels, U_noSICH = u_no, U_SICH = u_sich,
                 diff = u_no - u_sich)
print(ut, row.names = FALSE)
cat("No-SICH non-increasing: ", all(diff(u_no) <= 0),
    "; SICH non-increasing: ", all(diff(u_sich) <= 0),
    "; every no-SICH > SICH: ", all(u_no > u_sich), "\n", sep = "")
cat("Intervals: [0,15], (15,30], ..., (105,120], (120,Inf); 10 utility cells.\n")
cat("Midpoints (minutes):", paste(c(0, 7.5, 22.5, 37.5, 52.5,
                                    67.5, 82.5, 97.5, 112.5, NA), collapse = ", "), "\n\n")

## ---------------------------------------------------------------------------
## 2. Table 13.2: elicited prior means, monotonicity, and a p0 fit
## ---------------------------------------------------------------------------
cat("== 2. Table 13.2 prior mean probabilities ==\n")
cvals <- c(.20, .30, .40, .50)
p0_1  <- c(.10, .15, .15, .25);  p0_2  <- c(.15, .20, .25, .30)
feh_1 <- c(.25, .30, .45, .50);  feh_2 <- c(.40, .45, .50, .60)
fe1_1 <- c(.35, .45, .60, .70);  fe1_2 <- c(.50, .60, .70, .80)
pt0_1 <- c(.02, .03, .03, .03);  pt0_2 <- c(.02, .03, .03, .03)
pt1_1 <- c(.04, .06, .08, .12);  pt1_2 <- c(.04, .06, .08, .12)
tab132 <- data.frame(c = rep(cvals, 2),
                     q = rep(c(.10, .20), each = 4),
                     p0 = c(p0_1, p0_2), FE_half = c(feh_1, feh_2),
                     FE_1 = c(fe1_1, fe1_2),
                     piT_0 = c(pt0_1, pt0_2), piT_1 = c(pt1_1, pt1_2))
print(tab132, row.names = FALSE, digits = 3)
cat("Monotone in c (q=.10): p0 ", all(diff(p0_1) >= 0),
    ", F_E(.5) ", all(diff(feh_1) >= 0), ", F_E(1) ", all(diff(fe1_1) >= 0),
    ", piT(1) ", all(diff(pt1_1) >= 0), "\n", sep = "")
cat("Monotone in c (q=.20): p0 ", all(diff(p0_2) >= 0),
    ", F_E(.5) ", all(diff(feh_2) >= 0), ", F_E(1) ", all(diff(fe1_2) >= 0),
    ", piT(1) ", all(diff(pt1_2) >= 0), "\n", sep = "")
cat("p0 and F_E increase in q at every c: ",
    all(p0_2 >= p0_1) && all(feh_2 >= feh_1) && all(fe1_2 >= fe1_1), "\n", sep = "")

# Fit p0(c,q) = 1 - exp(-a0 * c^a1 * q^a2) to the eight elicited p0 means.
y <- c(p0_1, p0_2)
cc <- rep(cvals, 2); qq <- rep(c(.10, .20), each = 4)
fitfun <- function(par) {
  a0 <- exp(par[1]); a1 <- exp(par[2]); a2 <- exp(par[3])
  1 - exp(-a0 * cc^a1 * qq^a2)
}
obj <- function(par) sum((fitfun(par) - y)^2)
op <- optim(c(log(5), 0, 0), obj, method = "BFGS", control = list(maxit = 5000))
a0 <- exp(op$par[1]); a1 <- exp(op$par[2]); a2 <- exp(op$par[3])
cat("\np0 fit by least squares: alpha0=", round(a0, 3),
    ", alpha1=", round(a1, 3), ", alpha2=", round(a2, 3),
    ", RMSE=", round(sqrt(mean((fitfun(op$par) - y)^2)), 4), "\n", sep = "")
cat("observed:", paste(sprintf("%.2f", y), collapse = " "), "\n")
cat("fitted  :", paste(sprintf("%.2f", fitfun(op$par)), collapse = " "), "\n\n")

## ---------------------------------------------------------------------------
## 3. Cumulative delivered dose, effective dose, hazard and cumulative hazard
## ---------------------------------------------------------------------------
cat("== 3. Dose and hazard at teaching parameters ==\n")
s <- c(0, .25, .5, .75, 1)
dose <- function(s, c, q) c * (q + (1 - q) * s)
c0 <- .30; q0 <- .20
dtab <- data.frame(s = s, d_plain = dose(s, c0, q0))
print(dtab, row.names = FALSE, digits = 4)

al1 <- 1.2; al2 <- .80
d_eff <- function(s, c, q) c^al1 * (q^al2 + (1 - q^al2) * s)
cat("effective d with alpha1=1.2, alpha2=0.8:",
    paste(sprintf("%.4f", d_eff(s, c0, q0)), collapse = " "), "\n")

al <- c(alpha3 = .05, alpha4 = 2.0, alpha5 = 1.2)
lam <- function(s, c, q) {
  dd <- d_eff(s, c, q)
  al[1] + al[2] * al[3] * dd^(al[3] - 1) / (1 + al[2] * dd^al[3])
}
Lam_closed <- function(s, c, q) {
  dd <- d_eff(s, c, q)
  al[1] * s + (1 / (c^al1 * (1 - q^al2))) *
    log((1 + al[2] * dd^al[3]) / (1 + al[2] * (c^al1 * q^al2)^al[3]))
}
lam_tab <- data.frame(s = s, lambda = lam(s, c0, q0),
                      Lambda_closed = Lam_closed(s, c0, q0))
print(lam_tab, row.names = FALSE, digits = 5)
num <- sapply(s, function(ss) integrate(function(x) lam(x, c0, q0), 0, ss,
                                       rel.tol = 1e-10)$value)
cat("closed vs numerical Lambda, max abs diff:",
    format(max(abs(num - Lam_closed(s, c0, q0))), scientific = TRUE), "\n")
cat("p0(c=.3, q=.2) with fitted parameters:",
    round(1 - exp(-a0 * c0^a1 * q0^a2), 4), "\n\n")

# The q = 0 simplification
cat("q=0 check: Lambda(1,.3,0) closed =",
    round(al[1] + c0^-al1 * log(1 + al[2] * (c0^al1)^al[3]), 6),
    "; numerical =", round(integrate(function(x)
      al[1] + al[2] * al[3] * (c0^al1 * x)^(al[3] - 1) /
        (1 + al[2] * (c0^al1 * x)^al[3]), 0, 1)$value, 6), "\n\n")

## ---------------------------------------------------------------------------
## 4. Interval-censored likelihood for one patient
## ---------------------------------------------------------------------------
cat("== 4. One patient with YE in (45,60] minutes ==\n")
sa <- 45 / 120; sb <- 60 / 120
p0x <- 1 - exp(-a0 * c0^a1 * q0^a2)
FE <- function(s, c, q) 1 - (1 - p0x) * exp(-Lam_closed(s, c, q))
piT <- function(ye, c, q) {
  eta <- beta0 + beta2 * c^beta1 * q +
    beta3 * c^beta1 * (1 - q) * min(ye, 1) +
    beta4 * (ye > 1)
  1 - exp(-eta)
}
beta0 <- .05; beta1 <- 1.0; beta2 <- .60; beta3 <- .40; beta4 <- 1.0
cat("F_E(s_a)=", round(FE(sa, c0, q0), 6),
    ", F_E(s_b)=", round(FE(sb, c0, q0), 6),
    ", interval prob=", round(FE(sb, c0, q0) - FE(sa, c0, q0), 6), "\n", sep = "")
cat("piT at s_b, YE=.5:", round(piT(.5, c0, q0), 6), "\n")
pint <- FE(sb, c0, q0) - FE(sa, c0, q0)
cat("yT=0 contribution:", round(pint * (1 - piT(.5, c0, q0)), 6),
    "; yT=1 contribution:", round(pint * piT(.5, c0, q0), 6),
    "; ratio (1 vs 0):", round(piT(.5, c0, q0) / (1 - piT(.5, c0, q0)), 6), "\n")
cat("point-mass at 0 (p0) and continuous density at s=.5, if YE were exact:\n")
cat("  p0=", round(p0x, 6), "; f_E(.5)=",
    round((1 - p0x) * lam(.5, c0, q0) * exp(-Lam_closed(.5, c0, q0)), 6), "\n\n")

## ---------------------------------------------------------------------------
## 5. Table 13.3 transcription and arithmetic checks
## ---------------------------------------------------------------------------
cat("== 5. Table 13.3 simulation results ==\n")
scen <- paste0("S", 1:6)
utrue <- matrix(c(
  46.9, 51.5, 59.2, 64.4,  56.1, 60.5, 65.1, 70.6,
  49.0, 54.9, 62.4, 71.5,  52.6, 58.4, 65.9, 73.8,
  57.3, 68.9, 70.1, 64.0,  57.1, 68.6, 69.7, 63.5,
  61.1, 58.7, 51.6, 48.0,  58.2, 53.9, 49.5, 45.0,
  44.8, 45.2, 45.2, 45.0,  45.2, 45.2, 45.0, 44.3,
  38.2, 40.0, 41.9, 43.3,  39.3, 41.2, 43.1, 44.4), 6, 8, byrow = TRUE)
sel <- matrix(c(
   2, 2, 7, 29,   2, 2, 11, 38,
   1, 1, 4, 17,   1, 1, 13, 60,
   3, 8, 33, 33,  2, 2,  7,  3,
  43, 7, 6, 5,   22, 3,  2,  1,
   4, 1, 1, 1,    1, 0,  0,  0,
   0, 0, 1, 7,    0, 0,  1,  7), 6, 8, byrow = TRUE)
npat <- matrix(c(
  3.2, 1.6, 3.4, 8.7,  .8, .8, 4.5, 11.5,
  2.6, 1.2, 2.3, 5.9,  .5, .6, 5.3, 16.9,
  2.4, 3.6, 9.0, 9.3,  .5, .9, 5.4, 2.8,
  14.4, 3.3, 3.4, 2.8, 5.0, 1.5, 2.2, .9,
  6.5, 1.5, 2.0, 2.2,  .9, .4, .8, .6,
  2.8, 1.1, 1.6, 5.2,  .4, .4, 1.4, 4.3), 6, 8, byrow = TRUE)
nonepct <- c(6, 2, 9, 12, 91, 83)
# Gray cells in Table 13.3 = unacceptable pairs.
unacc <- matrix(FALSE, 6, 8)
unacc[1, c(1, 2, 5, 6)] <- TRUE                     # S1 (c=.2,.3) both q
unacc[2, c(1, 2, 5)] <- TRUE                        # S2 (c=.2,.3,.4,q=.1)
unacc[3, c(1, 2, 7, 8)] <- TRUE                     # S3 c=.2 both q, c=.5 both q
unacc[4, c(3, 4, 7, 8)] <- TRUE                     # S4 c=.4,.5 both q
unacc[5, ] <- TRUE                                 # S5 unsafe
unacc[6, ] <- TRUE                                 # S6 nothing acceptable
cat("scenario  %Sel sum + %none  patient sum  best u  best pair (q,c)  acceptable?\n")
for (i in 1:6) {
  cat(sprintf("%s        %3d + %2d = %3d      %5.1f      %5.1f   ",
              scen[i], sum(sel[i, ]), nonepct[i], sum(sel[i, ]) + nonepct[i],
              sum(npat[i, ]), max(utrue[i, ])))
  b <- which(utrue[i, ] == max(utrue[i, ]))[1]
  qq <- if (b <= 4) .10 else .20
  cc <- c(.20, .30, .40, .50)[(b - 1) %% 4 + 1]
  anyacc <- any(!unacc[i, ])
  cat(sprintf("(%.1f,%.2f)     %s\n", qq, cc,
              if (anyacc) "has acceptable pair" else "none acceptable"))
}
cat("%Sel+%none range:", range(rowSums(sel) + nonepct),
    "; patient sums range:", range(rowSums(npat)), "(N=36)\n")
cat("best acceptable u vs best overall u:\n")
for (i in 1:6) {
  acc <- utrue[i, ][!unacc[i, ]]
  cat(sprintf("  %s: max overall %.1f; max acceptable %s\n", scen[i],
              max(utrue[i, ]), if (length(acc)) sprintf("%.1f", max(acc)) else "NA"))
}
cat("R_select is not defined in the chapter, so it is not computed here.\n\n")

## ---------------------------------------------------------------------------
## 6. Reduced Weibull-type model: parameter count and formulas
## ---------------------------------------------------------------------------
cat("== 6. Reduced model check ==\n")
cat("Full model dim(theta)=11; reduced model has 6 parameters:\n")
cat("  (alpha0, alpha4, alpha3, psi, beta2, beta3)\n")
p0_red <- function(c, q, a0) 1 - exp(-a0 * c * q)
cat("p0 reduced with alpha0=5, c=.3, q=.2:", round(p0_red(.3, .2, 5), 4),
    " (book prints 1 - exp(alpha0*c*q); the minus sign is treated as a typo)\n")
piT_red <- function(ye, c, q, b2, b3) 1 - exp(-b2 * c * q - b3 * c * (1 - q) * min(ye, 1))
cat("piT reduced with beta2=.6, beta3=.4, c=.3, q=.2, YE=.5:",
    round(piT_red(.5, .3, .2, .6, .4), 4), "\n")
lam_red <- function(y, c, q, a3, a4, psi) (a3 * c * q + a4 * c * (1 - q)) * psi * y^(psi - 1)
cat("lambda reduced with alpha3=1, alpha4=2, psi=1.5, c=.3, q=.2, y=.5:",
    round(lam_red(.5, .3, .2, 1, 2, 1.5), 4), "\n")
cat("Reported comparison: best-pair selection 96% (S1), 99% (S2);\n")
cat("early stopping 69% (S5) and 70% (S6), versus 91% and 83% for the full model.\n\n")

## ---------------------------------------------------------------------------
## 7. Figure 13.3 approximate Rselect values (read visually, no table)
## ---------------------------------------------------------------------------
cat("== 7. Figure 13.3 approximate Rselect ==\n")
Rs <- matrix(c(
  78, 80, 88, 98,
  88, 90, 91, 98,
  75, 75, 76, 82,
  78, 82, 87, 91), 4, 4, byrow = TRUE)
dimnames(Rs) <- list(paste0("S", 1:4), paste0("N", c(24, 36, 60, 240)))
print(Rs)
cat("increasing in N:", paste(apply(Rs, 1, function(x) all(diff(x) >= 0)), collapse = " "), "\n")
cat("at N=36 order (high to low):",
    paste(rownames(Rs)[order(Rs[, 2], decreasing = TRUE)], collapse = " > "), "\n")
cat("Book says Scenario 2 easiest and Scenario 3 hardest.\n\n")

cat("NOTE: No MCMC, no adaptive trial simulation, no posterior mean utility.\n")
cat("Table 13.1--13.3 and Figure 13.3 values are transcribed/read visually;\n")
cat("model calculations above use teaching parameters, not the book's values.\n")
