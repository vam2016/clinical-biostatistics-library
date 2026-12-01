## chapter-14.R
## Bayesian Designs for Phase I-II Clinical Trials, Chapter 14
## Optimizing Sedative Dose in Preterm Infants
## All computations below use base R only. No MCMC is run here:
## the book's posterior is obtained from a 20-parameter model with
## pseudo-sample priors, which we do not re-implement in this script.
## Printed values from Tables 14.1-14.3 are transcribed for arithmetic checks.

cat("=== R1  Table 14.1: four utility functions ===\n")

## Order: HEM=Yes row first, then HEM=No row.
## Columns: GSS=Yes EXT=Yes, GSS=Yes EXT=No, GSS=No EXT=Yes, GSS=No EXT=No.
U <- rbind(
  Consensus = c(60, 20, 40,  0, 100, 80, 90, 70),
  Alt1_GSS  = c(80, 60, 20,  0, 100, 90, 45, 35),
  Alt2_EXT  = c(80, 10, 70,  0, 100, 40, 95, 35),
  Alt3_HEM  = c(30, 10, 20,  0, 100, 90, 95, 85)
)
colnames(U) <- c("GSSyes_EXTyes_HEMyes", "GSSyes_EXTno_HEMyes",
                 "GSSno_EXTyes_HEMyes",  "GSSno_EXTno_HEMyes",
                 "GSSyes_EXTyes_HEMno",  "GSSyes_EXTno_HEMno",
                 "GSSno_EXTyes_HEMno",   "GSSno_EXTno_HEMno")
rownames(U) <- c("Consensus", "Alt1_GSS", "Alt2_EXT", "Alt3_HEM")
print(U)

cat("\nMinimum and maximum assigned utility:\n")
print(apply(U, 1, range))

cat("\nMonotonicity checks (all should be TRUE):\n")
for (nm in rownames(U)) {
  u <- U[nm, ]
  gss_ok <- all(u[c(5,6,7,8)] > u[c(1,2,3,4)])  # GSS yes -> no lowers U
  ext_ok <- all(u[c(1,3,5,7)] > u[c(2,4,6,8)])  # EXT yes -> no lowers U
  hem_ok <- all(u[c(5,6,7,8)] > u[c(1,2,3,4)])  # HEM no -> yes lowers U
  cat(sprintf("%-10s GSS %s  EXT %s  HEM %s\n", nm, gss_ok, ext_ok, hem_ok))
}

cat("\nUtility differences from the consensus, by cell:\n")
print(sweep(U[-1, , drop = FALSE], 2, U["Consensus", ], "-"))

cat("\n=== R2  Table 14.2: hypothetical two-dose example ===\n")

## Same cell order as Table 14.1.
p20 <- c(.04, .01, .03, .02, .45, .15, .20, .10)
p30 <- c(.14, .08, .04, .04, .40, .18, .06, .06)
u   <- U["Consensus", ]

chk <- function(p, u, dose) {
  stopifnot(abs(sum(p) - 1) < 1e-12)
  pg <- sum(p[c(1, 2, 5, 6)])          # GSS = Yes: EXT yes/no, HEM yes/no
  ph <- p[1] + p[2] + p[3] + p[4]      # HEM = Yes
  umean <- sum(p * u)
  contrib <- p * u
  cat(sprintf("\ndose = %.1f mg/kg: sum(p) = %.1f, pi_G = %.3f, pi_H = %.3f, U_true = %.3f\n",
              dose, sum(p), pg, ph, umean))
  print(data.frame(cell = colnames(U), p = p, U = u, pU = contrib,
                   row.names = NULL), digits = 4)
  invisible(list(pg = pg, ph = ph, U = umean))
}

r20 <- chk(p20, u, 2.0)
r30 <- chk(p30, u, 3.0)

cat(sprintf("\npi_G(3.0) - pi_G(2.0) = %+.3f  (pi_G prefers 3.0)\n",
            r30$pg - r20$pg))
cat(sprintf("U(3.0)   - U(2.0)   = %+.3f  (utility prefers 2.0)\n",
            r30$U - r20$U))
cat(sprintf("pi_H(2.0) = %.3f, pi_H(3.0) = %.3f; difference %+.3f\n",
            r20$ph, r30$ph, r30$ph - r20$ph))

cat("\n=== R3  Beta regression for the latent W and the A distribution ===\n")
cat("Teaching construction only: alpha and gamma below are NOT the\n")
cat("pseudo-sample prior means of the propofol trial.\n")

alpha <- c(.10, .20, .40, .80, 1.60, 3.20)
gamma <- c(.25, 2.0, .50)
doses <- c(.5, 1.0, 1.5, 2.0, 2.5, 3.0)
xstd  <- doses / 1.75

aGrid <- -10:10
piA <- function(a, mu, psi) {
  pbeta((a + 11) / 21, mu * psi, (1 - mu) * psi) -
  pbeta((a + 10) / 21, mu * psi, (1 - mu) * psi)
}

cat("\n j  dose   x      mu      psi    sum(piA)   pi_G\n")
for (j in 1:6) {
  mu  <- 1 / (1 + sum(alpha[1:j]))
  psi <- (mu * (1 - mu))^(1 - 2 * gamma[1]) *
         (2 + gamma[2] * xstd[j]^gamma[3])^2
  pa  <- piA(aGrid, mu, psi)
  pg  <- sum(pa[aGrid >= -7 & aGrid <= -3])
  cat(sprintf("%2d  %4.1f  %5.3f  %6.4f  %6.3f  %9.6f  %6.4f\n",
              j, doses[j], xstd[j], mu, psi, sum(pa), pg))
}

cat("\nFull piA at dose 0.5 and dose 3.0:\n")
mus <- sapply(1:6, function(j) 1 / (1 + sum(alpha[1:j])))
psis <- sapply(1:6, function(j) {
  mu <- mus[j]
  (mu * (1 - mu))^(1 - 2 * gamma[1]) * (2 + gamma[2] * xstd[j]^gamma[3])^2
})
print(rbind(a = aGrid, dose0.5 = piA(aGrid, mus[1], psis[1]),
            dose3.0 = piA(aGrid, mus[6], psis[6])), digits = 5)

cat("\nGSS event = {-7 <= A <= -3}; equivalent W interval [3/21, 8/21].\n")
cat(sprintf("B(8/21) - B(3/21) at dose 0.5 = %.6f\n",
            piA(-3, mus[1], psis[1]) + piA(-4, mus[1], psis[1]) +
            piA(-5, mus[1], psis[1]) + piA(-6, mus[1], psis[1]) +
            piA(-7, mus[1], psis[1])))
cat(sprintf("same check by direct incomplete beta call = %.6f\n",
            pbeta(8/21, mus[1] * psis[1], (1 - mus[1]) * psis[1]) -
            pbeta(3/21, mus[1] * psis[1], (1 - mus[1]) * psis[1])))

cat("\n=== R4  FGM copula: one 2x2 table for fixed marginals ===\n")
fgm <- function(pe, ph, phi) {
  base <- matrix(c(pe * ph, pe * (1 - ph),
                   (1 - pe) * ph, (1 - pe) * (1 - ph)), 2, 2, byrow = TRUE)
  ## yE rows 1,0; yH columns 1,0. Sign (-1)^(yE+yH).
  signs <- matrix(c(1, -1, -1, 1), 2, 2, byrow = TRUE)
  out <- base + phi * signs * pe * (1 - pe) * ph * (1 - ph)
  dimnames(out) <- list(YE = c("1", "0"), YH = c("1", "0"))
  out
}
pe <- .70; ph <- .20
for (phi in c(.60, 0, -.60)) {
  cat(sprintf("\nphi = %+.2f\n", phi))
  print(fgm(pe, ph, phi), digits = 5)
  cat(sprintf("sum = %.10f; marginals YE=(%.6f, %.6f), YH=(%.6f, %.6f)\n",
              sum(fgm(pe, ph, phi)),
              rowSums(fgm(pe, ph, phi))[1], rowSums(fgm(pe, ph, phi))[2],
              colSums(fgm(pe, ph, phi))[1], colSums(fgm(pe, ph, phi))[2]))
}

cat("\n=== R5  Acceptability arithmetic with a teaching posterior ===\n")
cat("Beta posteriors below are teaching constructs, not the book's MCMC output.\n")
piHbar <- c(.05, .06, .07, .09, .14, .22)
piSbar <- c(.78, .76, .74, .66, .52, .40)
concH <- 40; concS <- 60
aH <- piHbar * concH; bH <- (1 - piHbar) * concH
aS <- piSbar * concS; bS <- (1 - piSbar) * concS
pUH <- .95; pUS <- .95; upperH <- .10; lowerS <- .60

cat("\n dose  post mean piH  Pr(piH > .10)  post mean piS  Pr(piS < .60)  acceptable\n")
for (j in 1:6) {
  prH <- 1 - pbeta(upperH, aH[j], bH[j])
  prS <- pbeta(lowerS, aS[j], bS[j])
  ok <- (prH <= pUH) && (prS <= pUS)
  cat(sprintf("%5.1f  %13.3f  %14.4f  %13.3f  %14.4f  %s\n",
              doses[j], piHbar[j], prH, piSbar[j], prS,
              if (ok) "yes" else "no"))
}

cat("\nRaising the HEM limit to .15 changes the HEM verdicts:\n")
for (j in 1:6) {
  prH <- 1 - pbeta(.15, aH[j], bH[j])
  cat(sprintf("dose %.1f: Pr(piH > .15) = %.4f\n", doses[j], prH))
}

cat("\n=== R6  Table 14.3: three designs under seven scenarios ===\n")

sc <- 1:7
acc <- data.frame(Rselect = c(95, 93, 99, 95, 93, 89, 88),
                  Rtreat  = c(96, 92, 98, 92, 79, 69, 64),
                  None    = c(4, 0, 1, 2, 4, 7, 10),
                  Pats    = c(58.9, 59.8, 59.8, 59.4, 59.0, 58.1, 56.9),
                  HEM     = c(4.2, 2.6, 2.4, 2.9, 2.3, 2.6, 2.9),
                  Succ    = c(36.4, 40.6, 39.3, 35.1, 32.2, 28.7, 25.5))
uopt <- data.frame(Rselect = c(96, 93, 99, 90, 73, 49, 30),
                   Rtreat  = c(96, 92, 98, 90, 64, 46, 21),
                   None    = rep(0, 7),
                   Pats    = rep(60.0, 7),
                   HEM     = c(4.1, 2.7, 2.4, 2.8, 2.2, 2.3, 2.1),
                   Succ    = c(36.7, 40.8, 39.6, 33.0, 25.7, 20.2, 9.2))
four <- data.frame(Rselect = c(97, 97, 92, 93, 89, 82, 84),
                   Rtreat  = c(83, 65, 73, 76, 66, 63, 59),
                   None    = rep(0, 7),
                   Pats    = rep(60.0, 7),
                   HEM     = c(8.8, 8.9, 3.2, 5.0, 2.7, 2.9, 2.7),
                   Succ    = c(34.5, 35.4, 33.3, 31.9, 29.8, 28.4, 23.1))
rownames(acc) <- rownames(uopt) <- rownames(four) <- paste0("S", sc)

cat("\nUopt(Acc), model based:\n"); print(acc)
cat("\nUopt, model based:\n");       print(uopt)
cat("\n4-Stage, non model based:\n"); print(four)

cat("\nScenario-wise Rselect differences (Acc minus comparator):\n")
print(data.frame(scenario = sc,
                 Acc_minus_Uopt  = acc$Rselect - uopt$Rselect,
                 Acc_minus_4Stage = acc$Rselect - four$Rselect))
cat("\nScenario-wise Rtreat differences (Acc minus comparator):\n")
print(data.frame(scenario = sc,
                 Acc_minus_Uopt   = acc$Rtreat - uopt$Rtreat,
                 Acc_minus_4Stage = acc$Rtreat - four$Rtreat))

cat("\nAverages across the seven scenarios:\n")
avg <- rbind(Uopt_Acc = colMeans(acc), Uopt = colMeans(uopt),
             Four_Stage = colMeans(four))
print(avg[, c("Rselect", "Rtreat", "None", "Pats", "HEM", "Succ")],
      digits = 3)

cat("\n4-Stage HEM excess relative to Uopt(Acc), by scenario:\n")
print(four$HEM - acc$HEM)

cat("\n=== R7  Figures 14.4-14.5: utility sensitivity ===\n")
cat("Consensus columns equal Table 14.3 exactly. Alternative columns are\n")
cat("read by eye from the printed bars and should be treated as +/-1-2.\n")

sensSel <- rbind(
  Consensus = c(95, 93, 99, 95, 93, 89, 88),
  Alt1_GSS  = c(96, 89, 97, 94, 92, 90, 86),
  Alt2_EXT  = c(88, 94, 99, 89, 95, 89, 90),
  Alt3_HEM  = c(93, 94, 99, 97, 93, 90, 84))
colnames(sensSel) <- paste0("S", 1:7)
sensTr <- rbind(
  Consensus = c(96, 92, 98, 92, 79, 69, 64),
  Alt1_GSS  = c(87, 89, 92, 78, 75, 68, 55),
  Alt2_EXT  = c(96, 91, 100, 94, 85, 72, 72),
  Alt3_HEM  = c(93, 92, 99, 97, 80, 73, 67))
colnames(sensTr) <- paste0("S", 1:7)

cat("\nRselect by utility (rows) and scenario (columns):\n")
print(sensSel)
cat("\nRtreat by utility (rows) and scenario (columns):\n")
print(sensTr)

cat("\nRange across utilities within each scenario (Rselect, Rtreat):\n")
rngSel <- apply(sensSel, 2, function(z) diff(range(z)))
rngTr  <- apply(sensTr, 2, function(z) diff(range(z)))
print(data.frame(scenario = 1:7, range_Rselect = rngSel, range_Rtreat = rngTr))

cat("\nConsensus column matches Table 14.3:\n")
cat("Rselect:", all(sensSel["Consensus", ] == acc$Rselect), "\n")
cat("Rtreat :", all(sensTr["Consensus", ] == acc$Rtreat), "\n")

cat("\n=== R8  Figure 14.3: visual readings of per-dose bars ===\n")
cat("These are NOT tabulated in the book. They are read by eye from the\n")
cat("printed bars, with +/-1-2 error, and are used only to check ordering.\n")

vis <- list(
  S2 = list(util = c(95, 92, 82, 77, 74, 68),
            sel  = c(52, 47.5, .5, 0, 0, 0),
            pat  = c(41, 58.5, .5, 0, 0, 0)),
  S4 = list(util = c(88, 90, 92, 91, 82, 76),
            sel  = c(2, 43, 51, 2, 0, 0),
            pat  = c(8, 57, 33, 2, 0, 0)),
  S6 = list(util = c(84, 87, 89, 90, 94, 89),
            sel  = c(0, 0, 2, 45, 45, 1),
            pat  = c(7, 10, 18, 40, 21, 4)),
  S7 = list(util = c(88, 84, 83, 89, 91, 92),
            sel  = c(0, 0, 3, 2, 45, 40),
            pat  = c(8, 9, 9, 15, 39, 20))
)

cat("\nScenario  sum(selected %)  sum(patient %)  argmax true utility\n")
for (nm in names(vis)) {
  v <- vis[[nm]]
  cat(sprintf("%-8s %14.1f  %14.1f  dose = %.1f mg/kg\n",
              nm, sum(v$sel), sum(v$pat), doses[which.max(v$util)]))
}

cat("\nTrue utility minus the scenario maximum:\n")
for (nm in names(vis)) {
  v <- vis[[nm]]
  cat(sprintf("%-3s", nm)); cat(sprintf(" %6.1f", v$util - max(v$util)), "\n")
}


cat("\n=== R9  One constructed patient: likelihood at three doses ===\n")
cat("Teaching parameters; this is NOT an observed patient from the trial.\n")
thetaE <- c(-1.5, -0.8, -0.4, -0.5, 1.0)
thetaH <- c(-2.0,  1.2,  0.5,  0.8, 1.0)
phiAssoc <- .30
Aobs <- -5; YG <- 1; YEobs <- 1; YHobs <- 0
cat("\n dose   piA(A=-5)   piE    piH   joint(1,0)  likelihood\n")
for (d in c(.5, 1.5, 3.0)) {
  x <- d / 1.75
  j <- which(doses == d)
  mu  <- mus[j]; psi <- psis[j]
  pa  <- piA(Aobs, mu, psi)
  zA  <- ((Aobs + 5) / 15)^2
  etaE <- thetaE[1] + thetaE[2] * x^thetaE[5] + thetaE[3] * zA + thetaE[4] * (1 - YG)
  etaH <- thetaH[1] + thetaH[2] * x^thetaH[5] + thetaH[3] * zA + thetaH[4] * (1 - YG)
  pie <- plogis(etaE); pih <- plogis(etaH)
  joint <- pie * (1 - pih) - phiAssoc * pie * (1 - pie) * pih * (1 - pih)
  lik <- pa * joint
  cat(sprintf("%5.1f  %10.6f  %8.4f  %7.4f  %10.6f  %10.6f\n",
              d, pa, pie, pih, joint, lik))
}

cat("\nDone. No posterior sampling or clinical trial simulation was run.\n")
