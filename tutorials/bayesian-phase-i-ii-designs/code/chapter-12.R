# Chapter 12: Dealing with Dropouts
# Base R. This script checks the chapter's arithmetic and teaching formulas.
# It does NOT reproduce the chapter's simulation, does NOT fit the shared-frailty
# model, does NOT run MCMC, and does NOT use the original simulation parameters
# (which are not reported in the chapter).

cat("R version:", R.version.string, "\n\n")

## ------------------------------------------------------------------
## 1. Table 12.1: transcription and arithmetic checks
## ------------------------------------------------------------------
cat("== 1. Table 12.1: selection % and average treated patients ==\n")
sel <- list(
  S1_30_drop = rbind(c(1.6,8.2,18.0,61.8,7.9), c(1.6,11.2,26.9,54.7,4.0)),
  S1_50_drop = rbind(c(1.1,6.9,20.2,62.9,7.1), c(3.0,15.0,29.2,44.0,5.2)),
  S2_30_drop = rbind(c(2.1,10.8,74.5,11.8,0.1), c(2.9,16.4,74.3,5.7,0.0)),
  S2_50_drop = rbind(c(2.4,13.7,71.7,11.6,0.0), c(4.7,27.9,62.1,4.0,0.0))
)
pats <- list(
  S1_30_drop = rbind(c(3.8,6.4,10.1,21.2,8.7), c(3.9,7.4,12.1,18.9,8.2)),
  S1_50_drop = rbind(c(3.7,6.1,10.5,21.7,8.5), c(4.7,8.6,12.7,17.0,7.2)),
  S2_30_drop = rbind(c(4.0,7.9,25.5,12.2,1.2), c(4.2,9.7,24.1,10.8,1.9)),
  S2_50_drop = rbind(c(4.1,8.8,24.8,11.8,1.2), c(5.2,13.5,21.5,8.6,1.7))
)
designs <- c("EffTox-drop", "EffTox")
target <- c(S1=4, S2=3)
cat("Scenario  dropout  design        %Sel by dose 1..5              sum %Sel  sum Pats  target %Sel  target Pats\n")
for (nm in names(sel)) {
  sc <- substr(nm, 1, 2)
  dr <- sub("_", " ", substr(nm, 4, nchar(nm)))
  for (i in 1:2) {
    cat(sprintf("%-9s %-8s %-12s %-30s %8.1f %9.1f %11.1f %12.1f\n",
        sc, dr, designs[i],
        paste(sprintf("%.1f", sel[[nm]][i, ]), collapse=" "),
        sum(sel[[nm]][i, ]), sum(pats[[nm]][i, ]),
        sel[[nm]][i, target[sc]], pats[[nm]][i, target[sc]]))
  }
}
cat("Selection percentages do not sum to 100; the missing part is not explained.\n")
cat("Patient totals are about 50.2-50.8, not 51; the difference is not explained.\n\n")

## ------------------------------------------------------------------
## 2. Target doses from the true probabilities in Table 12.1
## ------------------------------------------------------------------
cat("== 2. Target doses from true (piE, piT) ==\n")
truth <- list(
  S1 = list(pe=c(.21,.26,.32,.38,.46), pt=c(.01,.04,.10,.23,.47)),
  S2 = list(pe=c(.30,.36,.43,.51,.60), pt=c(.01,.05,.17,.45,.77))
)
for (s in names(truth)) {
  acc <- which(truth[[s]]$pe >= .25 & truth[[s]]$pt <= .30)
  best <- acc[which.max(truth[[s]]$pe[acc])]
  cat(s, "acceptable doses:", paste(acc, collapse=","), "; target dose:", best, "\n")
  cat("  piE at acceptable doses:", paste(sprintf("%.2f", truth[[s]]$pe[acc]), collapse=", "),
      "; piT:", paste(sprintf("%.2f", truth[[s]]$pt[acc]), collapse=", "), "\n")
}
cat("Scenario 1 excludes d5 because piT=.47 > .30; scenario 2 excludes d4/d5 for the same reason.\n\n")

## ------------------------------------------------------------------
## 3. Naive 'dropout = no efficacy' bias illustration
## ------------------------------------------------------------------
cat("== 3. Naive dropout = no efficacy (teaching bound) ==\n")
cat("If dropouts are counted as failures and dropout is independent of response,\n")
cat("the observed response rate is (1 - dropout rate) * piE, not piE.\n")
for (s in c("S1","S2")) {
  d <- target[s]
  for (dr in c(.30,.50)) {
    cat(sprintf("%s d%d: true piE=%.2f, dropout=%.0f%% -> naive rate=%.3f (bias %.3f)\n",
        s, d, truth[[s]]$pe[d], 100*dr, (1-dr)*truth[[s]]$pe[d], (1-dr)*truth[[s]]$pe[d]-truth[[s]]$pe[d]))
  }
}
cat("This is a simple bound, not a simulation; dropout in the trial is informative and dose-dependent.\n\n")

## ------------------------------------------------------------------
## 4. A teaching likelihood for one patient under the shared-frailty model
## ------------------------------------------------------------------
cat("== 4. Shared-frailty likelihood: one-patient teaching example ==\n")
lam <- .05; gam <- .10; bE1 <- .50; bE2 <- -.20; bD <- .30
alpha <- -1; sig <- .50; muT <- -1; bT <- .50
d <- .50; tau <- 3; ctime <- 6; rn <- 5; rmin <- 3; yT <- 1
hE <- function(z) lam * exp(z * (rn > rmin) + bE1*d + bE2*d^2)
hD <- function(z) gam * exp((alpha*z + bD*d) * (rn > rmin))
fT <- exp(yT*(muT + bT*d)) / (1 + exp(muT + bT*d))
like_zeta <- function(z, pat) {
  fT * hE(z)^pat[1] * exp(-hE(z)*pat[2]) * hD(z)^pat[3] * exp(-hD(z)*pat[4])
}
patterns <- list(
  "E observed, D observed" = c(1, 1.0, 1, 4.0),
  "E observed, D censored" = c(1, 1.0, 0, 6.0),
  "E censored at D, D observed" = c(0, 4.0, 1, 4.0),
  "both censored at c" = c(0, 6.0, 0, 6.0)
)
cat("Teaching parameters: lambda=.05, gamma=.10, betaE1=.50, betaE2=-.20, betaD=.30,\n")
cat("alpha=-1, sigma=.50, muT=-1, betaT=.50, d=.50, tau=3, c=6, rn=5 > rmin=3, yT=1.\n")
for (nm in names(patterns)) {
  p <- patterns[[nm]]
  L <- integrate(function(z) like_zeta(z, p) * dnorm(z, 0, sig), -4*sig, 4*sig)$value
  L0 <- like_zeta(0, p)   # naive plug-in zeta=0
  cat(sprintf("%-28s L=%.6e ; L(zeta=0)=%.6e ; ratio=%.4f\n", nm, L, L0, L/L0))
}
cat("The frailty is integrated out; it is not an extra fixed parameter.\n\n")

## ------------------------------------------------------------------
## 5. piE(d) is a frailty-mixture, not a plug-in curve
## ------------------------------------------------------------------
cat("== 5. piE(d) under the shared-frailty model ==\n")
cat("piE(d)=Pr(tE <= tau | d)=E_zeta[1-exp{-lambda*tau*exp(zeta+betaE1*d+betaE2*d^2)}].\n")
piE <- function(dd) integrate(function(z)
  (1 - exp(-lam*tau*exp(z + bE1*dd + bE2*dd^2))) * dnorm(z, 0, sig),
  -4*sig, 4*sig)$value
naive <- function(dd) 1 - exp(-lam*tau*exp(bE1*dd + bE2*dd^2))
cat("dose  piE (mixture)  piE (zeta=0)  difference\n")
for (dd in c(.1,.3,.5,.7,.9)) {
  cat(sprintf("%.1f   %.6f       %.6f      %+.6f\n", dd, piE(dd), naive(dd), piE(dd)-naive(dd)))
}
cat("These values use teaching parameters, not the chapter's unknown simulation truth.\n\n")

## ------------------------------------------------------------------
## 6. Adaptive cut-offs in (12.4)-(12.5)
## ------------------------------------------------------------------
cat("== 6. Adaptive cut-offs (12.4)-(12.5) ==\n")
N <- 51; aE <- .035; bE <- .085; aT <- .035; bT <- .095
cat("n/N   efficacy cutoff aE+bE*n/N   toxicity cutoff aT+bT*n/N\n")
for (fr in c(0,.25,.5,.75,1)) {
  cat(sprintf("%.2f  %.4f                     %.4f\n", fr, aE+bE*fr, aT+bT*fr))
}
cat("The cut-offs start at .035 and rise to .120/.130; acceptability becomes stricter with n.\n\n")

cat("Done. The chapter's simulation was not reproduced: the priors, baseline\n")
cat("hazards, regression coefficients, sigma, dropout-rate generation, and rmin\n")
cat("are not reported in the chapter. No shared-frailty model was fit; no MCMC was run.\n")
cat("Table 12.1 values were transcribed and checked for arithmetic and target consistency.\n")
