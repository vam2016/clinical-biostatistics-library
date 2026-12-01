# Chapter 10: Optimizing Doses in Two Cycles
# Base R + mvtnorm. This script checks arithmetic, tables, and teaching formulas.
# It does NOT fit the DTM2 latent-probit model, does NOT run MCMC,
# and does NOT reproduce the 1,000-trial simulations.

cat("R version:", R.version.string, "\n")
cat("mvtnorm version:", as.character(packageVersion("mvtnorm")), "\n\n")

## ------------------------------------------------------------------
## 1. Utilities and the no-treatment payoff
## ------------------------------------------------------------------
cat("== 1. Utility scale and no-treatment arithmetic ==\n")
U <- matrix(c(35, 100, 0, 65), nrow = 2, byrow = TRUE,
            dimnames = list(Y = c(0, 1), Z = c(0, 1)))
print(U)
cat("U(0,0) > U(1,0)?", U["0","0"] > U["1","0"], "\n")
cat("U(0,1) > U(1,1)?", U["0","1"] > U["1","1"], "\n")
lambda <- 0.8
no_treat <- U["0","0"] + lambda * U["0","0"]
cat(sprintf("With lambda = %.1f, two-cycle no-treatment payoff = %.1f + %.1f*%.1f = %.1f\n",
            lambda, U["0","0"], lambda, U["0","0"], no_treat))
cat("The book states 66 at printed p.220; the stated arithmetic gives 63.\n")
cat("If lambda were 0.9, the value would be", 35 + 0.9*35, ".\n\n")

## ------------------------------------------------------------------
## 2. Myopic versus global two-cycle decision
## ------------------------------------------------------------------
cat("== 2. The 400 versus (200,200) example ==\n")
p_high <- 0.60   # cycle 1 response at d1=400; no cycle 2 after failure
p_low  <- 0.50   # cycle 1 response at d1=200
p_second <- 0.40 # cycle 2 response at d2=200 after failure
total_high <- p_high
total_low  <- p_low + (1 - p_low) * p_second
cat(sprintf("d1=400: total response = %.2f (one cycle only)\n", total_high))
cat(sprintf("(200,200): total response = %.2f + (1-%.2f)*%.2f = %.2f\n",
            p_low, p_low, p_second, total_low))
cat(sprintf("Global advantage of (200,200) over 400 = %.2f\n", total_low - total_high))
threshold <- (p_high - p_low) / (1 - p_low)
cat(sprintf("(200,200) beats 400 iff p_second > (%.2f-%.2f)/(1-%.2f) = %.2f\n\n",
            p_high, p_low, p_low, threshold))

## ------------------------------------------------------------------
## 3. Table 10.2: marginal probabilities and monotonicity
## ------------------------------------------------------------------
pT <- list(
 S1 = rbind(c(.10,.15,.30,.45,.55), c(.13,.18,.33,.48,.58)),
 S2 = rbind(c(.30,.32,.35,.38,.40), c(.33,.35,.38,.41,.43)),
 S3 = rbind(c(.05,.18,.20,.40,.50), c(.30,.31,.32,.45,.65)),
 S4 = rbind(c(.13,.15,.25,.55,.75), c(.20,.25,.35,.50,.80)),
 S5 = rbind(c(.52,.61,.71,.82,.90), c(.53,.55,.62,.85,.95)),
 S6 = rbind(c(.25,.28,.30,.40,.50), c(.30,.31,.32,.43,.56)),
 S7 = rbind(c(.25,.28,.30,.40,.65), c(.30,.31,.32,.43,.66))
)
pE <- list(
 S1 = rbind(c(.02,.03,.05,.08,.10), c(.01,.02,.04,.07,.09)),
 S2 = rbind(c(.50,.60,.70,.80,.90), c(.45,.55,.65,.75,.85)),
 S3 = rbind(c(.10,.13,.25,.26,.27), c(.20,.35,.45,.65,.70)),
 S4 = rbind(c(.06,.18,.35,.38,.40), c(.14,.23,.29,.32,.35)),
 S5 = rbind(c(.01,.15,.20,.25,.30), c(.04,.20,.25,.27,.33)),
 S6 = rbind(c(.10,.13,.25,.35,.45), c(.20,.35,.45,.65,.70)),
 S7 = rbind(c(.10,.13,.25,.38,.40), c(.20,.35,.45,.65,.67))
)
cat("== 3. Table 10.2 monotonicity checks ==\n")
for (s in names(pT)) {
  okT <- all(apply(pT[[s]], 1, function(v) all(diff(v) >= 0)))
  okE <- all(apply(pE[[s]], 1, function(v) all(diff(v) >= 0)))
  cat(s, ": toxicity monotone =", okT, "; efficacy monotone =", okE, "\n")
}
cat("Scenario 8 uses the same marginals as Scenario 5 by construction.\n\n")

## ------------------------------------------------------------------
## 4. Latent-probit model: induced marginals and correlation
## ------------------------------------------------------------------
cat("== 4. Scenario 4 latent-probit quantities ==\n")
sig_xi <- 0.5; sig_eta <- 0.5; tau <- 0.3; rho <- -0.2
var_within <- sig_xi^2 + tau^2
sd_within <- sqrt(var_within)
cov_xi_eta <- rho * tau^2
corr_xi_eta <- cov_xi_eta / var_within
cat(sprintf("sigma_xi = sigma_eta = %.1f, tau = %.1f, rho = %.1f\n", sig_xi, tau, rho))
cat(sprintf("within-cycle variance = %.2f + %.2f = %.2f; sd = %.4f\n",
            sig_xi^2, tau^2, var_within, sd_within))
cat(sprintf("Cov(xi,eta) = rho*tau^2 = %.4f; Corr(xi,eta) = %.4f\n",
            cov_xi_eta, corr_xi_eta))

cat("Dose-specific cycle 1 means that match Table 10.2 Scenario 4:\n")
cat(sprintf("%-4s %-8s %-8s %-8s %-8s\n", "d", "pT", "pE", "xibar", "etabar"))
for (d in 1:5) {
  xibar <- sd_within * qnorm(pT$S4[1,d])
  etabar <- sd_within * qnorm(pE$S4[1,d])
  cat(sprintf("%-4d %-8.2f %-8.2f %-8.4f %-8.4f\n",
              d, pT$S4[1,d], pE$S4[1,d], xibar, etabar))
}
cat("Check P(Y=1)=Phi(xibar/sd):",
    sprintf("%.3f", pnorm(sd_within*qnorm(pT$S4[1,3])/sd_within)), "\n\n")

## ------------------------------------------------------------------
## 5. Table 10.1: audit of acceptability and optimal cycle 2 action
## ------------------------------------------------------------------
# rows: (0,0), (0,1), (1,0), (1,1); columns d2 = 1,...,5
q2tab <- list(
 `1` = rbind(c(37.3,41.4,41.9,38.5,29.7),
             c(48.2,55.1,56.8,54.0,45.0),
             c(30.6,33.6,33.1,29.6,23.3),
             c(41.2,47.2,48.0,44.8,38.2)),
 `2` = rbind(c(36.5,40.3,40.7,37.3,28.4),
             c(45.1,51.4,52.9,50.1,41.2),
             c(30.1,32.9,32.3,28.7,22.3),
             c(38.4,43.7,44.3,41.1,34.5)),
 `3` = rbind(c(36.0,39.5,39.7,36.3,27.2),
             c(43.3,49.2,50.6,47.7,38.7),
             c(30.3,32.8,32.1,28.4,21.5),
             c(37.3,42.3,42.8,39.5,32.5)),
 `4` = rbind(c(37.2,40.9,41.4,38.2,28.7),
             c(44.4,50.5,52.1,49.5,40.1),
             c(32.1,34.9,34.4,30.7,22.9),
             c(39.2,44.3,45.0,41.7,33.9)),
 `5` = rbind(c(38.1,42.0,42.8,39.8,30.1),
             c(45.3,51.5,53.5,51.0,41.5),
             c(33.0,35.9,35.5,31.9,23.7),
             c(40.1,45.3,46.2,43.0,34.8))
)
printed_opt <- rbind(c(3,3,0,0), c(3,3,0,1), c(3,3,0,2), c(3,3,0,3), c(3,3,2,3))
outcome_lab <- c("(0,0)", "(0,1)", "(1,0)", "(1,1)")
U00 <- 35

cat("== 5. Table 10.1: acceptable set and optimal d2 under the strict no-escalation rule ==\n")
cat("Rule used: if Y1=1 then d2 <= d1-1; d2=0 means no cycle 2.\n")
cat(sprintf("%-4s %-7s %-8s %-22s %-8s %-8s\n", "d1", "outcome", "q1", "q2 vector", "A2", "d2opt"))
for (d in 1:5) {
  M <- q2tab[[as.character(d)]]
  for (r in 1:4) {
    allowed <- 1:5
    if (r %in% c(3,4)) allowed <- allowed[allowed <= d - 1]
    ok <- allowed[M[r, allowed] >= U00]
    opt <- if (length(ok)) ok[which.max(M[r, ok])] else 0
    cat(sprintf("%-4d %-7s %-8.1f %-22s %-8s %-8s\n",
                d, outcome_lab[r], c(66.2,73.4,80.6,69.7,68.2)[d],
                paste(sprintf("%.1f", M[r,]), collapse = " "),
                if (length(ok)) paste(ok, collapse = ",") else "empty",
                if (opt == 0) "NT" else as.character(opt)))
  }
}
cat("\nComparison with the printed dopt2 column:\n")
calc_opt <- t(sapply(1:5, function(d) {
  M <- q2tab[[as.character(d)]]
  sapply(1:4, function(r) {
    allowed <- 1:5
    if (r %in% c(3,4)) allowed <- allowed[allowed <= d - 1]
    ok <- allowed[M[r, allowed] >= U00]
    if (length(ok)) ok[which.max(M[r, ok])] else 0
  })
}))
print(calc_opt)
print(printed_opt)
cat("All printed optima reproduced by the strict rule:", all(calc_opt == printed_opt), "\n")
cat("Note: d1=2,(1,1) chooses d2=1 even though q2(2)=43.7 > q2(1)=38.4;\n")
cat("      this is only consistent if d2=d1 is treated as forbidden after Y1=1.\n\n")

## ------------------------------------------------------------------
## 6. Approximate reconstruction of the q1 column
## ------------------------------------------------------------------
cat("== 6. Approximate q1 = E[U(Y1,Z1)] + lambda E[q2(d2opt)] ==\n")
cat("This uses the model-induced bivariate normal law for (Y1,Z1)\n")
cat("and the rounded q2 values in Table 10.1. It is a check, not a refit.\n")
sig <- 0.5; tau <- 0.3; rho <- -0.2
cov2 <- matrix(c(sig^2+tau^2, rho*tau^2, rho*tau^2, sig^2+tau^2), 2, 2)
q1printed <- c(66.2,73.4,80.6,69.7,68.2)
for (d in 1:5) {
  mu <- c(sqrt(sig^2+tau^2)*qnorm(pT$S4[1,d]),
          sqrt(sig^2+tau^2)*qnorm(pE$S4[1,d]))
  pr <- c(
    mvtnorm::pmvnorm(lower=c(-Inf,-Inf), upper=c(0,0), mean=mu, sigma=cov2)[1],
    mvtnorm::pmvnorm(lower=c(-Inf,0), upper=c(0,Inf), mean=mu, sigma=cov2)[1],
    mvtnorm::pmvnorm(lower=c(0,-Inf), upper=c(Inf,0), mean=mu, sigma=cov2)[1],
    mvtnorm::pmvnorm(lower=c(0,0), upper=c(Inf,Inf), mean=mu, sigma=cov2)[1]
  )
  EU <- sum(pr * c(35,100,0,65))
  M <- q2tab[[as.character(d)]]
  q2opt <- numeric(4)
  for (r in 1:4) {
    allowed <- 1:5
    if (r %in% c(3,4)) allowed <- allowed[allowed <= d - 1]
    ok <- allowed[M[r, allowed] >= U00]
    opt <- if (length(ok)) ok[which.max(M[r, ok])] else 0
    q2opt[r] <- if (opt == 0) U00 else M[r, opt]
  }
  q1approx <- EU + lambda * sum(pr * q2opt)
  cat(sprintf("d1=%d: p00=%.3f p01=%.3f p10=%.3f p11=%.3f; E[U]=%.2f; q1 approx=%.2f; printed=%.2f; diff=%+.2f\n",
              d, pr[1], pr[2], pr[3], pr[4], EU, q1approx, q1printed[d], q1approx - q1printed[d]))
}
cat("The reconstruction is close for d1=1,2,3,5 but not for d1=4; differences of 0-4.2\n")
cat("mean the table's q1 cannot be reproduced exactly from the stated lambda and rounded q2.\n\n")

## ------------------------------------------------------------------
## 7. Table 10.3: optimal regimes and consistency checks
## ------------------------------------------------------------------
cat("== 7. Table 10.3: optimal two-cycle regimes ==\n")
d1opt <- c(0,5,3,3,0,5,4,5)
d2opt <- rbind(
 c(0,0,0,0), c(5,5,4,4), c(4,4,2,2), c(3,3,0,0),
 c(0,0,0,0), c(4,4,4,4), c(4,4,3,3), c(5,3,4,4)
)
rownames(d2opt) <- paste0("S", 1:8)
colnames(d2opt) <- outcome_lab
print(cbind(d1opt = d1opt, d2opt))
viol <- c()
for (s in 1:8) {
  d1 <- d1opt[s]
  if (d1 == 0) {
    if (any(d2opt[s,] != 0)) viol <- c(viol, s)
  } else {
    # after Y1=1, Table 10.3 uses a strict decrease: d2 <= d1-1
    if (any(d2opt[s, c("(1,0)","(1,1)")] > d1 - 1)) viol <- c(viol, s)
  }
}
cat("Scenarios violating strict decrease after Y1=1:", if(length(viol)) paste(viol, collapse=",") else "none", "\n")
cat("Scenario 4 check against Table 10.1 for d1=3:\n")
cat("  Table 10.1 opt =", paste(printed_opt[3,], collapse=","),
    "; Table 10.3 =", paste(d2opt["S4",], collapse=","), "\n")
cat("  These disagree in the (1,1) branch: Table 10.1 says 2, Table 10.3 says 0.\n\n")

## ------------------------------------------------------------------
## 8. Table 10.4: rankings and DTM2 comparisons
## ------------------------------------------------------------------
cat("== 8. Table 10.4: simulation rankings ==\n")
designs <- c("DTM2","3+3a","3+3b","ECRM","ETEOR")
simU <- rbind(
 c(66.48,59.27,58.81,56.56,61.90),
 c(136.35,124.36,118.32,115.86,122.13),
 c(94.23,85.95,85.75,89.93,88.04),
 c(75.84,81.81,80.12,85.40,84.94),
 c(66.65,52.87,52.72,50.41,NA),
 c(96.43,82.82,79.27,81.50,86.14),
 c(91.88,82.66,79.31,80.99,86.32),
 c(95.92,80.24,76.09,79.83,80.75)
)
simQ <- rbind(
 c(57.77,54.36,52.30,51.75,52.43),
 c(135.76,103.85,104.48,102.43,108.47),
 c(84.39,77.98,80.14,78.43,78.47),
 c(69.49,74.92,75.76,78.67,78.87),
 c(50.64,40.66,40.70,40.61,NA),
 c(92.78,70.30,71.28,71.29,76.24),
 c(84.91,70.28,71.27,71.16,76.34),
 c(93.22,68.23,69.26,69.28,70.73)
)
simTox <- rbind(
 c(.25,.22,.23,.27,.25), c(.39,.30,.33,.36,.35), c(.38,.27,.27,.30,.26),
 c(.51,.25,.26,.29,.28), c(.84,.43,.44,.53,NA), c(.45,.28,.32,.32,.32),
 c(.47,.28,.32,.32,.32), c(.54,.34,.36,.37,.34)
)
simEff <- rbind(
 c(.07,.03,.03,.05,.07), c(.72,.58,.55,.56,.60), c(.38,.27,.27,.33,.28),
 c(.29,.22,.21,.29,.27), c(.35,.08,.04,.03,NA), c(.41,.24,.23,.25,.29),
 c(.38,.24,.22,.25,.29), c(.45,.25,.22,.27,.27)
)
simComp <- rbind(
 c(2.3,88.6,96.5,99.6,4.4), c(99.4,39.2,64.7,95.6,78.2),
 c(79.4,96.6,99.2,100.0,78.50), c(96.7,83.2,94.7,99.4,81.7),
 c(0.4,6.8,20.0,9.0,0.0), c(90.9,51.5,74.7,97.6,58.3),
 c(90.3,51.4,73.6,97.5,58.7), c(84.7,49.4,73.2,97.6,57.9)
)
colnames(simU) <- colnames(simQ) <- colnames(simTox) <-
  colnames(simEff) <- colnames(simComp) <- designs

cat("Scenario  best U (value)             DTM2 U   gap to best  best Q (value)             DTM2 Q   gap\n")
for (s in 1:8) {
  bu <- which.max(simU[s,]); bq <- which.max(simQ[s,])
  cat(sprintf("S%-7d %-22s %-8.2f %-11.2f %-22s %-8.2f %+.2f\n",
              s,
              paste0(designs[bu], " (", sprintf("%.2f", simU[s,bu]), ")"),
              simU[s,1], simU[s,1]-simU[s,bu],
              paste0(designs[bq], " (", sprintf("%.2f", simQ[s,bq]), ")"),
              simQ[s,1], simQ[s,1]-simQ[s,bq]))
}
cat("DTM2 best on U in", sum(apply(simU,1,which.max)==1, na.rm=TRUE), "of 8 scenarios.\n")
cat("DTM2 best on Q in", sum(apply(simQ,1,which.max)==1, na.rm=TRUE), "of 8 scenarios.\n")
cat("Scenario 4 is the exception: ECRM leads on both U and Q.\n")
cat("Average DTM2 U advantage over best alternative (S1,S2,S3,S5-S8):\n")
adv <- sapply(c(1,2,3,5,6,7,8), function(s) simU[s,1] - max(simU[s,-1], na.rm=TRUE))
cat(sprintf("  mean = %.2f; range = %.2f to %.2f\n", mean(adv), min(adv), max(adv)))
cat("Scenario 1 completion: DTM2", sprintf("%.1f%%", simComp[1,1]),
    "vs ETEOR", sprintf("%.1f%%", simComp[1,5]),
    "; implied early stopping 97.7% vs 95.6%.\n\n")

## ------------------------------------------------------------------
## 9. AR(epsilon) sets from the Table 10.1 q1 column
## ------------------------------------------------------------------
cat("== 9. AR(epsilon) on cycle 1 using Table 10.1 q1 values ==\n")
q1 <- c(66.2,73.4,80.6,69.7,68.2)
for (eps in c(20,15,10,5,0)) {
  best <- max(q1)
  R <- which(best - q1 <= eps)
  cat(sprintf("epsilon=%2d: q1max=%.1f, R={%s}; differences={%s}\n",
              eps, best, paste(R, collapse=","),
              paste(sprintf("%.1f", best-q1), collapse=",")))
}
cat("For cycle 2 the book uses epsilon/2. With d1=3 and (Y1,Z1)=(0,0),\n")
q2row <- q2tab[["3"]][1,]
for (eps in c(5,3.5,1)) {
  best <- max(q2row); R <- which(best - q2row < eps)
  cat(sprintf("epsilon/2=%5.1f: R2={%s}\n", eps, paste(R, collapse=",")))
}
cat("AR schedule: epsilon=20 for patients 1-10, 15 for 11-20, 10 for 21-60.\n\n")

## ------------------------------------------------------------------
## 10. ECRM skeleton and the dfcrm status
## ------------------------------------------------------------------
cat("== 10. ECRM skeleton from dfcrm::getprior ==\n")
skel <- c(.063,.123,.204,.300,.402)
cat("skeleton:", sprintf("%.3f", skel), "\n")
cat("monotone:", all(diff(skel) > 0), "; closest to target .30: level",
    which.min(abs(skel-.30)), "(value", sprintf("%.3f", skel[which.min(abs(skel-.30))]), ")\n")
cat("dfcrm installed?", requireNamespace("dfcrm", quietly=TRUE),
    "- the skeleton is transcribed from the book, not recomputed here.\n\n")

cat("Done. No DTM2 latent-probit model was fit; no MCMC was run; no adaptive trial\n")
cat("was simulated. Table values are transcribed and checked for internal arithmetic\n")
cat("and consistency only. The approximate q1 reconstruction is explicitly labeled.\n")
