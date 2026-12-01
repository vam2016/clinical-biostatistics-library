# Chapter 11: Optimizing Dose and Schedule
# Base R. This script checks the chapter's arithmetic, tables, and teaching formulas.
# It does NOT fit the trinary-outcome model, does NOT run MCMC or Gibbs sampling,
# does NOT fit the generalized-gamma/copula model, and does NOT simulate the trials.

cat("R version:", R.version.string, "\n\n")

## ------------------------------------------------------------------
## 1. Three MTDs for the same nucleoside analog
## ------------------------------------------------------------------
cat("== 1. Schedule-dependent MTDs ==\n")
sched <- data.frame(
  schedule = c("single 30-min bolus", "weekly x 3 weeks", "twice in weeks 1,3,5"),
  mtd = c(2100, 1000, 300),
  total = c(2100, 3000, 1800),
  days = c(1, 21, 35)
)
sched$intensity <- sched$total / sched$days
print(sched)
cat("MTD range:", min(sched$mtd), "to", max(sched$mtd), "mg/m2; ratio =",
    max(sched$mtd)/min(sched$mtd), "\n")
cat("The same drug has three different MTDs; total dose alone does not identify the MTD.\n\n")

## ------------------------------------------------------------------
## 2. Table 11.1: true probabilities and targets
## ------------------------------------------------------------------
cat("== 2. Table 11.1: acceptable combinations and targets ==\n")
eff <- list(
  S1 = rbind(c(.30,.32,.53,.43), c(.28,.30,.31,.32), c(.29,.31,.46,.43)),
  S2 = rbind(c(.18,.23,.24,.27), c(.24,.27,.33,.40), c(.33,.40,.44,.60)),
  S3 = rbind(c(.28,.30,.32,.52), c(.28,.34,.35,.43), c(.31,.32,.52,.43)),
  S4 = rbind(c(.30,.33,.56,.54), c(.30,.56,.50,.49), c(.48,.49,.46,.42))
)
tox <- list(
  S1 = rbind(c(.02,.06,.10,.50), c(.01,.08,.10,.15), c(.02,.13,.46,.50)),
  S2 = rbind(c(.01,.01,.02,.02), c(.01,.01,.02,.03), c(.01,.02,.03,.10)),
  S3 = rbind(c(.02,.03,.04,.12), c(.02,.05,.08,.40), c(.02,.03,.12,.40)),
  S4 = rbind(c(.01,.02,.10,.40), c(.02,.10,.42,.46), c(.45,.46,.50,.54))
)
piE_lower <- .30; piT_upper <- .20   # book prints an overbar on pi_E; see issue 112
sel <- list(
  S1 = rbind(c(.3,4.6,48.3,3.2), c(0,1.5,4.3,8.7), c(.9,19.2,5.3,.5)),
  S2 = rbind(c(.2,.3,.6,1), c(.9,.9,1.2,10.7), c(2.9,5.1,11.8,63.6)),
  S3 = rbind(c(.1,.3,3,17.1), c(.1,1.1,16.6,7.9), c(.1,1.9,44.1,6.8)),
  S4 = rbind(c(0,1.4,39.1,3.6), c(.4,45,5.6,.1), c(2.9,1.4,.2,.1))
)
pts <- list(
  S1 = rbind(c(2,2,8.2,2.8), c(2,2.2,2.9,3.1), c(2.2,5.2,4.4,1.7)),
  S2 = rbind(c(2.1,2.1,2.2,2.5), c(2.2,2.2,2.4,4), c(2.5,2.8,4.2,10.8)),
  S3 = rbind(c(2,2.1,2.6,4), c(2,2.3,4.5,3.8), c(2,2.6,8.1,3.7)),
  S4 = rbind(c(2,2.4,8.4,2.8), c(2.2,9.1,5,1.6), c(3,2.4,.9,.3))
)
cat("Scenario  acceptable (dose,schedule)          target(s)            printed %Sel\n")
for (s in names(eff)) {
  acc <- which(eff[[s]] >= piE_lower & tox[[s]] <= piT_upper, arr.ind = TRUE)
  if (nrow(acc)) {
    lab <- apply(acc, 1, function(z) sprintf("(%d,%d)", z[2], z[1]))
    best <- max(eff[[s]][acc])
    tgt <- acc[eff[[s]][acc] == best, , drop = FALSE]
    tlab <- apply(tgt, 1, function(z) sprintf("(%d,%d)", z[2], z[1]))
  } else {
    lab <- "none"; tlab <- "none"; best <- NA
  }
  cat(sprintf("S%-7s  %-38s %-20s %s\n", sub("S","",s),
      paste(lab, collapse=", "), paste(tlab, collapse=", "),
      paste(sprintf("%.1f", sel[[s]][acc]), collapse=",")))
}
cat("Acceptability uses pi_E >= .30 and pi_T <= .20 (the printed pi-bar_E is a symbol typo).\n")
for (s in names(eff)) {
  tox_mono <- all(apply(tox[[s]], 1, function(v) all(diff(v) >= 0)))
  eff_mono <- all(apply(eff[[s]], 1, function(v) all(diff(v) >= 0)))
  cat(s, ": toxicity nondecreasing within schedule =", tox_mono,
      "; efficacy nondecreasing =", eff_mono, "\n")
}
cat("Efficacy in Scenarios 1/3/4 is not monotone at every step; the text allows it to rise then fall.\n\n")

## ------------------------------------------------------------------
## 3. Table 11.2: selection and patient totals
## ------------------------------------------------------------------
cat("== 3. Table 11.2 totals ==\n")
cat("Scenario  sum %Sel  missing  sum #Pats  target %Sel  target #Pats\n")
for (s in names(sel)) {
  tgt <- c(S1="(3,1)", S2="(4,3)", S3="(4,1)/(3,3)", S4="(3,1)/(2,2)")
  cat(sprintf("S%-7s  %-8.1f %-8.1f %-9.1f %-11s %s\n",
      sub("S","",s), sum(sel[[s]]), 100 - sum(sel[[s]]), sum(pts[[s]]),
      tgt[[s]], ""))
}
cat("S1 target (3,1): %Sel =", sel$S1[1,3], "; #Pats =", pts$S1[1,3], "\n")
cat("S2 target (4,3): %Sel =", sel$S2[3,4], "; #Pats =", pts$S2[3,4], "\n")
cat("S3 targets (4,1) and (3,3): %Sel =", sel$S3[1,4], "and", sel$S3[3,3], "\n")
cat("S4 targets (3,1) and (2,2): %Sel =", sel$S4[1,3], "and", sel$S4[2,2],
    "; sum =", sel$S4[1,3] + sel$S4[2,2], "\n")
cat("The missing % is not all 'inconclusive': it also contains non-target selections.\n")
cat("Table 11.5/11.6 patient totals are about 71.1-71.7, not 72, consistent with early stopping.\n\n")

## ------------------------------------------------------------------
## 4. Adaptive cut-offs p_k(n)
## ------------------------------------------------------------------
cat("== 4. Adaptive cut-off illustration (N0 = 10 is a teaching assumption) ==\n")
N <- 40; N0 <- 10; pa <- .05; pb <- .18
pfun <- function(n) pa + (n - N0)/(N - N0) * (pb - pa)
for (n in c(10, 20, 30, 40)) cat(sprintf("n=%2d: p_E(n)=p_T(n)=%.4f\n", n, pfun(n)))
cat("The cut-off rises from .05 to .18; a higher cut-off is more stringent for both gates.\n\n")

## ------------------------------------------------------------------
## 5. Trinary-outcome model: link, alpha chain, induced probabilities
## ------------------------------------------------------------------
cat("== 5. Trinary model illustration ==\n")
cat("alpha_0=-1 under probit gives Phi(-1) =", sprintf("%.4f", pnorm(-1)),
    "; under logit it gives", sprintf("%.4f", plogis(-1)), "\n")
cat("The book's 'about 0.15' therefore implies the probit link in the simulation.\n")
doses <- c(210, 273, 336, 395)
x <- doses / max(doses)
gamma <- 8; alpha0 <- -1; delta <- 1.5
alpha <- alpha0 + gamma * (x - x[1])
beta <- delta + alpha
pi2 <- pnorm(alpha)              # Toxicity
pi1 <- pnorm(beta) - pnorm(alpha) # Efficacy and no Toxicity
pi0 <- 1 - pnorm(beta)            # Neither
tab <- data.frame(dose=doses, x=round(x,4), alpha=round(alpha,4),
                  beta=round(beta,4), pi0=round(pi0,4),
                  pi1=round(pi1,4), pi2=round(pi2,4),
                  sum=round(pi0+pi1+pi2,12))
print(tab)
cat("The alpha_j chain is alpha_j = alpha_{j-1} + gamma(x_j-x_{j-1}) in this deterministic illustration.\n")
cat("beta_j = delta + alpha_j; pi1 = Phi(beta)-Phi(alpha), pi2 = Phi(alpha), pi0 = 1-Phi(beta).\n")
cat("Likelihood terms at dose 3: y=0", sprintf("%.4f", pi0[3]),
    "; y=1", sprintf("%.4f", pi1[3]), "; y=2", sprintf("%.4f", pi2[3]), "\n\n")

## ------------------------------------------------------------------
## 6. Table 11.3: recompute the fitted utility surface
## ------------------------------------------------------------------
cat("== 6. Table 11.3: fitted utility from (11.6) ==\n")
c1 <- .0631; c2 <- .1088; b1 <- 9.3557; b2 <- -7.8677; b3 <- .5301
Uo <- function(ye, yt) b1*exp(-c1*ye) + b2*exp(-c2*yt) + b3*exp(-c1*ye - c2*yt)
Umax <- Uo(0, 12); Umin <- Uo(12, 0)
U <- function(ye, yt) 100 * (Uo(ye, yt) - Umin) / (Umax - Umin)
cat(sprintf("Umax = %.4f ; Umin = %.4f ; denominator = %.4f\n", Umax, Umin, Umax-Umin))
mid <- c(.5, 2, 4.5, 7.5, 10.5)
printed <- rbind(
  c(93.9, 86.0, 74.5, 62.8, 53.1),
  c(85.3, 77.4, 65.8, 54.0, 44.3),
  c(73.5, 65.5, 53.8, 41.9, 32.1),
  c(60.2, 52.1, 40.3, 28.3, 18.4),
  c(50.3, 42.2, 30.2, 18.1, 8.1)
)
fit <- t(sapply(rev(mid), function(yt) sapply(mid, function(ye) U(ye, yt))))
cat("Row = months to toxicity [9,12) ... [0,1); column = months to response [0,1) ... [9,12).\n")
print(round(fit, 1))
cat("Maximum absolute difference from Table 11.3:",
    sprintf("%.3f", max(abs(fit - printed))), "\n")
cat("Example: y_E=2, y_T=4.5 gives U =", sprintf("%.2f", U(2, 4.5)), "(book: 65.5).\n")
cat("Monotone in y_E (nonincreasing along increasing y_E):",
    all(apply(fit, 1, function(v) all(diff(v) <= 1e-10))),
    "; monotone in y_T (nondecreasing along increasing y_T):",
    all(apply(fit, 2, function(v) all(diff(rev(v)) >= -1e-10))), "\n\n")

## ------------------------------------------------------------------
## 7. Table 11.4: prior means
## ------------------------------------------------------------------
cat("== 7. Table 11.4: elicited prior means ==\n")
FE <- rbind(c(.05,.08,.10), c(.09,.11,.15), c(.13,.16,.19),
            c(.16,.19,.24), c(.20,.25,.30))
rownames(FE) <- c(30,90,180,270,360)
FT <- rbind(c(.01,.02,.03), c(.05,.07,.09), c(.15,.18,.20),
            c(.25,.30,.32), c(.30,.35,.40), c(.33,.38,.43),
            c(.34,.39,.44), c(.35,.40,.45))
rownames(FT) <- c(1,3,6,10,14,28,180,360)
cat("Prior mean F_E(t|rho): rows = days, columns = dose 140/180/200\n"); print(FE)
cat("Prior mean F_T(t|rho):\n"); print(FT)
cat("F_E increases with dose within each day:", all(apply(FE, 1, function(v) all(diff(v) >= 0))), "\n")
cat("F_E increases with follow-up within each dose:", all(apply(FE, 2, function(v) all(diff(v) >= 0))), "\n")
cat("F_T increases with dose within each day:", all(apply(FT, 1, function(v) all(diff(v) >= 0))), "\n")
cat("F_T increases with follow-up within each dose:", all(apply(FT, 2, function(v) all(diff(v) >= 0))), "\n")
cat("The caption states that the two schedules share the same prior means.\n\n")

## ------------------------------------------------------------------
## 8. Parametrically standardized doses (11.7)
## ------------------------------------------------------------------
cat("== 8. Standardized doses (11.7) ==\n")
d <- c(140, 180, 200); dbar <- mean(d)
for (lam in c(.5, 1, 2)) {
  ds <- d[1]/dbar + ((d - d[1])/(d[3]-d[1]))^lam * ((d[3]-d[1])/dbar)
  cat(sprintf("lambda = %.1f: d_lambda = %s\n", lam,
      paste(sprintf("%.4f", ds), collapse=", ")))
}
cat("At j=1 the value is d1/dbar =", sprintf("%.4f", d[1]/dbar),
    "; at j=J it is dJ/dbar =", sprintf("%.4f", d[3]/dbar), "\n")
cat("The endpoints do not depend on lambda; only the middle dose moves.\n\n")

## ------------------------------------------------------------------
## 9. FGM copula: check the censoring terms by numerical integration
## ------------------------------------------------------------------
cat("== 9. FGM copula terms ==\n")
# Exponential marginals: Y_E ~ Exp(rate .10), Y_T ~ Exp(rate .20)
lamE <- .10; lamT <- .20; zeta <- .5
FE <- function(t) 1 - exp(-lamE*t); fE <- function(t) lamE*exp(-lamE*t)
FT <- function(t) 1 - exp(-lamT*t); fT <- function(t) lamT*exp(-lamT*t)
fET <- function(ye, yt) fE(ye)*fT(yt)*(1 + zeta*(1-2*FE(ye))*(1-2*FT(yt)))
a <- 3; yT0 <- 2
P1_closed <- (1-FE(a))*fT(yT0)*(1 - zeta*FE(a)*(1-2*FT(yT0)))
P1_num <- integrate(function(y) fET(y, yT0), a, Inf)$value
cat(sprintf("P1 closed = %.8f ; numerical = %.8f ; diff = %.2e\n",
            P1_closed, P1_num, abs(P1_closed - P1_num)))
# P2: y_E in A=(1,3], Y_T > yT0=2
P2_closed <- (1-FT(yT0))*(FE(3)-FE(1))*(1 + zeta*FT(yT0)*(FE(3)+FE(1)-1))
P2_num <- integrate(Vectorize(function(w) integrate(function(y) fET(y, w), 1, 3)$value),
                    yT0, Inf)$value
cat(sprintf("P2 closed = %.8f ; numerical = %.8f ; diff = %.2e\n",
            P2_closed, P2_num, abs(P2_closed - P2_num)))
cat("F_ET = F_E F_T [1 + zeta (1-F_E)(1-F_T)] is the FGM copula of (11.11).\n\n")

## ------------------------------------------------------------------
## 10. Table 11.5 and Table 11.6: design comparisons
## ------------------------------------------------------------------
cat("== 10. Tables 11.5-11.6 ==\n")
utrue <- rbind(
  c(52.2,57.5,62.9,52.2,57.5,62.9),
  c(59.0,53.7,48.1,59.0,53.7,48.1),
  c(53.1,58.4,63.8,56.8,62.1,67.6),
  c(58.6,54.6,49.7,55.4,51.4,46.5),
  c(52.9,63.6,50.2,52.9,63.6,50.2),
  c(53.5,48.1,56.5,53.5,48.1,56.5)
)
sel5 <- rbind(
  c(5,8,38,5,8,35), c(39,7,4,39,6,5), c(3,5,16,6,12,58),
  c(54,12,5,18,5,5), c(8,34,6,9,36,6), c(21,4,23,21,4,25)
)
pats <- rbind(
  c(11.6,9.8,14.5,11.6,9.5,14.4), c(22.6,8.2,5.0,22.7,8.2,4.9),
  c(11.1,9.1,12.9,11.6,10.5,16.5), c(23.1,9.0,5.1,21.0,8.3,5.1),
  c(13.0,16.7,6.2,12.8,16.7,6.2), c(17.2,7.3,11.0,17.2,7.2,11.2)
)
regime <- c("1d-1","1d-2","1d-3","2d-1","2d-2","2d-3")
Rsel <- c(.82,.85,.81,.80,.74,.76); Rtr <- c(.54,.75,.54,.69,.54,.62)
cat("Scenario  max true u (regime)      sum %Sel  sum #Pats  Rselect  Rtreat\n")
for (i in 1:6) {
  mx <- which.max(utrue[i,])
  cat(sprintf("S%-7d %-22s %-9d %-10.1f %-8.2f %.2f\n", i,
      paste0(regime[mx], " (", sprintf("%.1f", utrue[i,mx]), ")"),
      sum(sel5[i,]), sum(pats[i,]), Rsel[i], Rtr[i]))
}
cat("\nTable 11.6 comparisons:\n")
D1s <- c(.82,.85,.81,.80,.74,.76); D1t <- c(.54,.75,.54,.69,.54,.62)
D2s <- c(.78,.85,.78,.80,.65,.75); D2t <- c(.45,.84,.48,.77,.48,.62)
Bs  <- c(.85,.85,.83,.80,.77,.77); Bt  <- c(.50,.51,.50,.51,.40,.55)
cat("D1 - D2 Rselect:", paste(sprintf("%+.2f", D1s-D2s), collapse=", "), "\n")
cat("D1 - D2 Rtreat :", paste(sprintf("%+.2f", D1t-D2t), collapse=", "), "\n")
cat("D1 - Balanced Rselect:", paste(sprintf("%+.2f", D1s-Bs), collapse=", "), "\n")
cat("D1 - Balanced Rtreat :", paste(sprintf("%+.2f", D1t-Bt), collapse=", "), "\n")
cat("Design 1 Rselect >= Design 2 in all six scenarios:", all(D1s >= D2s), "\n")
cat("Design 1 Rtreat > balanced in all six scenarios:", all(D1t > Bt), "\n")
cat("Design 2 Rtreat > Design 1 in scenarios:",
    paste(which(D2t > D1t), collapse=","), "; not uniformly superior.\n")

cat("\nDone. No trinary model was fit; no MCMC/Gibbs sampler was run;\n")
cat("no generalized-gamma/copula model was fit; no trial was simulated.\n")
cat("Table values are transcribed and checked for arithmetic and internal consistency.\n")
