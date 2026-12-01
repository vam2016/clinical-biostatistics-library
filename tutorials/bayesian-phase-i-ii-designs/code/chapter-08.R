# Chapter 8: Combination Trials
# Bayesian Designs for Phase I-II Clinical Trials (Yuan, Nguyen, Thall, 2016)
# Base R only. No external package is required.
# All computations are arithmetic checks or small teaching demonstrations.
# No adaptive trial was simulated, and no GCR-GAO / GCR-PDS-AO model was fitted.

cat("R version:", R.version.string, "\n\n")

## ---------------------------------------------------------------------------
## 1. Table 8.1: selection and patient counts in four melanoma scenarios
## ---------------------------------------------------------------------------
cat("== 1. Table 8.1 arithmetic and target dose pairs ==\n")
# rows: B=2 then B=1; columns A=1,2,3
tox <- list(
  S1 = rbind(c(.10,.15,.45), c(.05,.15,.20)),
  S2 = rbind(c(.10,.20,.50), c(.05,.15,.40)),
  S3 = rbind(c(.10,.15,.20), c(.05,.10,.15)),
  S4 = rbind(c(.10,.40,.60), c(.05,.20,.50)))
eff <- list(
  S1 = rbind(c(.20,.40,.60), c(.10,.30,.50)),
  S2 = rbind(c(.20,.40,.55), c(.10,.30,.50)),
  S3 = rbind(c(.20,.30,.50), c(.10,.20,.40)),
  S4 = rbind(c(.30,.50,.60), c(.20,.40,.55)))
sel <- list(
  S1 = rbind(c(1.0,25.2,18.3), c(0.0,10.7,42.8)),
  S2 = rbind(c(4.0,44.5,2.8),  c(0.3,24.0,19.2)),
  S3 = rbind(c(1.7,7.0,67.1),  c(0.0,1.9,19.8)),
  S4 = rbind(c(16.3,25.4,0.2), c(3.9,46.2,3.1)))
pat <- list(
  S1 = rbind(c(8.8,17.0,15.3), c(8.5,11.3,18.0)),
  S2 = rbind(c(11.3,21.2,8.1), c(9.7,15.8,11.4)),
  S3 = rbind(c(8.3,10.9,31.3), c(8.2,7.9,11.9)),
  S4 = rbind(c(16.1,15.1,3.7), c(14.2,22.3,5.7)))
for (s in names(sel)) {
  cat(sprintf("\n%s: selection sum %.1f, patients sum %.1f\n", s, sum(sel[[s]]), sum(pat[[s]])))
  # admissible if true toxicity < .33 and efficacy maximal
  a <- which(tox[[s]] < .33, arr.ind = TRUE)
  ae <- eff[[s]][a]
  mx <- max(ae)
  idx <- a[ae == mx, , drop = FALSE]
  # convert row (1=B2,2=B1) to B level
  bl <- ifelse(idx[,1] == 1, 2, 1)
  cat(sprintf("  target (A,B): %s; true eff %.1f; selection %.1f; patients %.1f\n",
              paste0("(", idx[,2], ",", bl, ")", collapse = " "),
              mx, sel[[s]][idx], pat[[s]][idx]))
}

## ---------------------------------------------------------------------------
## 2. Table 8.2: admissible-set percentages and average size
## ---------------------------------------------------------------------------
cat("\n== 2. Table 8.2 transcription checks ==\n")
tab82 <- list(
  S1 = rbind(c(97.8,95.2,67.9), c(98.1,98.0,91.9)),
  S2 = rbind(c(97.9,92.2,38.2), c(98.8,98.2,72.6)),
  S3 = rbind(c(99.6,99.0,91.8), c(99.7,99.7,98.3)),
  S4 = rbind(c(93.3,75.9,14.6), c(96.5,94.9,52.1)))
Sbar <- c(S1=5.4, S2=4.9, S3=5.9, S4=4.2)
for (s in names(tab82)) {
  cat(sprintf("%s: six percentages %s; Sbar %.1f; min %.1f max %.1f\n",
              s, paste(sprintf("%.1f", tab82[[s]]), collapse = " "),
              Sbar[s], min(tab82[[s]]), max(tab82[[s]])))
}
cat("Scenario 1 text says 5 true admissible doses; the printed box appears to\n",
    "enclose four cells (97.8, 95.2, 98.1, 98.0). The transcription is kept;\n",
    "the count/box mismatch is recorded as an issue.\n")

## ---------------------------------------------------------------------------
## 3. Table 8.3: prior means for the solid tumor trial
## ---------------------------------------------------------------------------
cat("\n== 3. Table 8.3 prior means ==\n")
# each cell: c(pi(1), pi(2)); rows d2=1..3; columns d1=1..4
T83 <- list(
  T = matrix(c(.70,.02,.70,.03,.70,.04,.70,.06,
               .80,.04,.80,.05,.80,.06,.80,.08,
               .85,.10,.85,.11,.85,.12,.82,.15), nrow = 3, byrow = TRUE),
  E = matrix(c(.45,.25,.45,.25,.50,.27,.55,.30,
               .50,.33,.50,.33,.55,.35,.60,.38,
               .50,.33,.50,.33,.55,.35,.60,.38), nrow = 3, byrow = TRUE))
for (k in names(T83)) {
  m <- T83[[k]]
  cat(k, "rows (d2=1,2,3), pairs (pi1,pi2):\n")
  print(m)
  cat(sprintf("  pi1 range %.2f-%.2f; pi2 range %.2f-%.2f\n",
              min(m[,c(1,3,5,7)]), max(m[,c(1,3,5,7)]),
              min(m[,c(2,4,6,8)]), max(m[,c(2,4,6,8)])))
  cat("  monotone in d1 within each d2 row? ",
      all(apply(m[,c(1,3,5,7)], 1, function(x) all(diff(x) >= 0))), "\n")
}

## ---------------------------------------------------------------------------
## 4. Table 8.4 and Table 8.7: utility grids
## ---------------------------------------------------------------------------
cat("\n== 4. Table 8.4 and Table 8.7 utilities ==\n")
u84 <- matrix(c(25,76,100, 10,60,82, 2,40,52), nrow = 3, byrow = TRUE,
              dimnames = list(c("YT=0","YT=1","YT=2"), c("YE=0","YE=1","YE=2")))
print(u84)
cat("  monotone increasing in YE within each YT row? ",
    all(apply(u84,1,function(x) all(diff(x)>0))), "\n")
cat("  monotone decreasing in YT within each YE column? ",
    all(apply(u84,2,function(x) all(diff(x)<0))), "\n")
u87 <- matrix(c(25,55,80,100, 20,35,70,90, 10,25,50,70, 0,10,25,40),
              nrow = 4, byrow = TRUE,
              dimnames = list(c("Mild","Moderate","High","Severe"),
                              c("PD","SD1","SD2","CR/PR")))
print(u87)
cat("  monotone in disease status within each toxicity row? ",
    all(apply(u87,1,function(x) all(diff(x)>0))), "\n")
cat("  monotone decreasing with toxicity within each disease column? ",
    all(apply(u87,2,function(x) all(diff(x)<0))), "\n")

## ---------------------------------------------------------------------------
## 5. Table 8.5: GCR-GAO simulation results
## ---------------------------------------------------------------------------
cat("\n== 5. Table 8.5 arithmetic ==\n")
u85 <- list(
  S1 = rbind(c(57.3,56.9,60.4,64.2), c(60.5,60.1,63.6,67.4), c(54.6,54.2,57.8,61.7)),
  S2 = rbind(c(47.2,46.2,44.2,42.2), c(54.6,65.8,61.8,43.4), c(44.6,44.9,45.1,39.1)),
  S3 = rbind(c(48.6,53.1,59.6,64.9), c(43.9,50.8,55.2,63.5), c(41.4,48.9,53.4,58.8)),
  S4 = rbind(c(61.2,51.0,38.0,26.0), c(65.4,53.6,45.3,37.3), c(73.9,61.9,55.2,44.9)))
sel85 <- list(
  S1 = rbind(c(1,2,6,14), c(4,4,14,29), c(1,0,2,22)),
  S2 = rbind(c(2,1,2,1), c(8,44,34,1), c(3,0,2,1)),
  S3 = rbind(c(1,2,9,23), c(0,1,4,35), c(0,0,1,25)),
  S4 = rbind(c(12,2,1,1), c(19,2,4,4), c(44,0,1,9)))
Rsel85 <- c(S1=.71, S2=.81, S3=.85, S4=.78)
for (s in names(u85)) {
  cat(sprintf("\n%s: %%Sel sum %d; max u %.1f at %s; Rselect %.2f\n",
              s, sum(sel85[[s]]), max(u85[[s]]),
              paste(which(u85[[s]] == max(u85[[s]]), arr.ind = TRUE), collapse = " "),
              Rsel85[s]))
  cat(sprintf("  cor(u, %%Sel) %.3f\n", cor(as.vector(u85[[s]]), as.vector(sel85[[s]]))))
  # sum selections at cells within 10 points of maximum
  thr <- max(u85[[s]]) - 10
  cat(sprintf("  %%Sel sum for u >= max-10: %d\n", sum(sel85[[s]][u85[[s]] >= thr])))
}

## ---------------------------------------------------------------------------
## 6. Table 8.6: toxicity grade mapping
## ---------------------------------------------------------------------------
cat("\n== 6. Table 8.6 toxicity-level mapping ==\n")
tox_rows <- c("Fatigue","Nausea","Neuropathy","Hyperglycemia","Rash","Diarrhea",
              "Stomatitis","Pneumonitis","Febrile neutropenia","Other Non-hematologic",
              "Hyperlipidemia","Anemia","Thrombocytopenia","Neutropenia","AST/ALT",
              "Blindness","Myocardial Infarction","Stroke","Regimen-Related Death")
cat(sprintf("  %d toxicity categories; overall YT = max of individual grades.\n", length(tox_rows)))
cat("  Mild=grade1, Moderate=grade2, High=grade3, Severe=grade4/5 mapping;\n",
    "  anemia/thrombocytopenia/neutropenia use grade 3/4 as Mild/Moderate.\n")

## ---------------------------------------------------------------------------
## 7. Table 8.8: mTOR trial GCR-PDS-AO results
## ---------------------------------------------------------------------------
cat("\n== 7. Table 8.8 arithmetic ==\n")
u88 <- list(
  S1 = rbind(c(56.0,51.8,48.3), c(51.8,47.2,44.7), c(48.3,44.7,39.4)),
  S2 = rbind(c(43.2,44.4,37.9), c(49.7,46.8,38.9), c(45.5,39.7,33.6)),
  S3 = rbind(c(38.8,37.9,34.5), c(46.7,45.3,40.8), c(49.7,47.2,42.7)),
  S5 = rbind(c(30.4,44.4,44.2), c(44.4,51.3,43.0), c(44.2,43.0,39.1)),
  S8 = rbind(c(33.8,45.4,48.2), c(37.2,48.9,53.2), c(41.3,45.9,45.6)))
sel88 <- list(
  S1 = rbind(c(32,25,9), c(15,7,2), c(8,2,0)),
  S2 = rbind(c(8,17,3), c(28,24,2), c(10,5,0)),
  S3 = rbind(c(1,2,1), c(16,19,6), c(25,22,5)),
  S5 = rbind(c(1,16,12), c(9,36,7), c(8,7,1)),
  S8 = rbind(c(1,9,15), c(2,21,33), c(3,9,6)))
pat88 <- list(
  S1 = rbind(c(9.4,14.8,8.4), c(7.4,6.8,3.2), c(6.0,2.6,0.9)),
  S2 = rbind(c(3.5,12.2,5.3), c(8.7,10.5,5.2), c(6.7,5.6,1.7)),
  S3 = rbind(c(1.0,7.9,3.2), c(6.5,9.0,7.2), c(8.7,9.8,5.9)),
  S5 = rbind(c(1.5,12.1,7.4), c(4.7,12.2,7.6), c(4.6,6.9,2.6)),
  S8 = rbind(c(0.8,10.0,7.6), c(2.6,9.7,12.6), c(2.5,6.2,7.9)))
for (s in names(u88)) {
  cat(sprintf("\n%s: %%Sel sum %d; patients sum %.1f; max u %.1f\n",
              s, sum(sel88[[s]]), sum(pat88[[s]]), max(u88[[s]])))
  cat(sprintf("  max u cells (row=dM 4,5,6; col=dP 40,60,80): %s\n",
              paste(which(u88[[s]] == max(u88[[s]]), arr.ind = TRUE), collapse = " ")))
  cat(sprintf("  number of gray/unacceptable cells in Table 8.8: see lecture; table arithmetic only.\n"))
}

## ---------------------------------------------------------------------------
## 8. Table 8.9: PDS versus multiplicative dose-dose interaction
## ---------------------------------------------------------------------------
cat("\n== 8. Table 8.9 comparisons ==\n")
rsel_pds <- c(76,77,77,80,77,78,78,78,78,89,NA,NA)
rtreat_pds <- c(65,63,62,69,69,67,70,70,67,85,79,67)
none_pds <- c(2,2,3,2,1,7,2,1,2,0,95,96)
rsel_mult <- c(83,67,80,69,65,69,84,68,87,92,NA,NA)
rtreat_mult <- c(69,60,62,65,63,64,73,68,68,86,80,68)
none_mult <- c(1,3,4,2,1,6,2,1,2,0,91,94)
dopt <- c("(4,40)","(5,40)","(6,40)","(4,60)","(5,60)","(6,60)",
          "(4,80)","(5,80)","(6,80)","Three","None","None")
cat(sprintf("%-4s %-8s %6s %6s %6s %6s %6s %6s\n",
            "Sc","dopt","PDS_Rs","PDS_Rt","PDS_N","M_Rs","M_Rt","M_N"))
for (i in 1:12) {
  cat(sprintf("%-4d %-8s %6s %6d %6d %6s %6d %6d\n", i, dopt[i],
              ifelse(is.na(rsel_pds[i]), "-", rsel_pds[i]), rtreat_pds[i], none_pds[i],
              ifelse(is.na(rsel_mult[i]), "-", rsel_mult[i]), rtreat_mult[i], none_mult[i]))
}
cat(sprintf("\nDifferences PDS - multiplicative, Rselect: %s\n",
            paste(sprintf("%d", rsel_pds - rsel_mult), collapse = " ")))
cat("Middle-dose scenarios 2,4,5,6,8: PDS is higher by 9 to 12 points.\n")
cat("Corner scenarios 1,3,7,9: PDS is lower by 3 to 9 points.\n")
cat("Rtreat differences are smaller; %None is generally higher under PDS.\n")

## ---------------------------------------------------------------------------
## 9. MRAR versus FRAR: a numerical allocation example
## ---------------------------------------------------------------------------
cat("\n== 9. MRAR one-by-one allocation (teaching example) ==\n")
set.seed(8)
# three arms; posterior draws with different means and sds
post <- list(
  arm1 = rnorm(20000, .20, .08),
  arm2 = rnorm(20000, .42, .12),
  arm3 = rnorm(20000, .55, .15))
means <- sapply(post, mean); sds <- sapply(post, sd)
cat(sprintf("posterior means %s; sds %s\n",
            paste(sprintf("%.3f", means), collapse = " "),
            paste(sprintf("%.3f", sds), collapse = " ")))
# MRAR: reference is mean of remaining arms
remaining <- 1:3; spent <- numeric(0); w <- numeric(3)
while (length(remaining) > 0) {
  ref <- mean(unlist(lapply(post[remaining], mean)))
  R <- sapply(post[remaining], function(x) mean(x > ref))
  j <- which.min(R)
  arm_id <- remaining[j]
  w[arm_id] <- R[j] / sum(R) * (1 - sum(spent))
  spent <- c(spent, w[arm_id])
  cat(sprintf("  remaining arms %s; reference %.3f; R %s; assign arm %d weight %.4f\n",
              paste(remaining, collapse = ","), ref,
              paste(sprintf("%.3f", R), collapse = " "), arm_id, w[arm_id]))
  remaining <- remaining[-j]
}
cat(sprintf("MRAR weights: %.4f %.4f %.4f (sum %.4f)\n", w[1], w[2], w[3], sum(w)))
# FRAR: fixed reference arm 1; R1=.5
Rf <- c(.5, sapply(post[-1], function(x) mean(x > post[[1]])))
wf <- Rf / sum(Rf)
cat(sprintf("FRAR R: %.4f %.4f %.4f; weights %.4f %.4f %.4f\n",
            Rf[1], Rf[2], Rf[3], wf[1], wf[2], wf[3]))
cat("FRAR gives arm 1 a fixed floor; MRAR removes the weakest arm first.\n")

## ---------------------------------------------------------------------------
## 10. GCR-GAO probability example
## ---------------------------------------------------------------------------
cat("\n== 10. GCR-GAO ordinal probability example (teaching values) ==\n")
# logistic link with eta1, eta2; gamma=0; xi = 1 - (1 + lambda*e^eta)^(-1/lambda)
xi <- function(eta, lambda = 1, gamma = 0) 1 - (1 + lambda * exp(eta) * (1 + gamma * exp(eta)))^(-1 / lambda)
# two levels; choose etas for dose pair (5,60)
eta1 <- .8; eta2 <- .6
g1 <- xi(eta1); g2 <- xi(eta2)
p0 <- 1 - g1; p1 <- (1 - g2) * g1; p2 <- g1 * g2
cat(sprintf("eta1 %.2f eta2 %.2f -> gamma1 %.4f gamma2 %.4f\n", eta1, eta2, g1, g2))
cat(sprintf("marginal: P(Y=0) %.4f, P(Y=1) %.4f, P(Y=2) %.4f, sum %.4f\n",
            p0, p1, p2, p0 + p1 + p2))
cat("Under GCR, pi(0)=1-gamma(1), pi(1)=(1-gamma(2))*gamma(1), pi(2)=gamma(1)*gamma(2).\n")

## ---------------------------------------------------------------------------
## 11. Parametric dose standardization (PDS)
## ---------------------------------------------------------------------------
cat("\n== 11. PDS formula: endpoints anchored, middle doses shifted ==\n")
pds <- function(d, d1, dM, lambda) {
  dbar <- (d1 + dM) / 2
  d1 / dbar + ((d - d1) / (dM - d1))^lambda * ((dM - d1) / dbar)
}
for (lambda in c(.2, .5, 1, 2, 8)) {
  dd <- pds(c(4,5,6), 4, 6, lambda)
  cat(sprintf("lambda %4.1f: d^lambda %s; x=log(d^lambda) %s\n",
              lambda, paste(sprintf("%.4f", dd), collapse = " "),
              paste(sprintf("%.4f", log(dd)), collapse = " ")))
}
cat("Endpoints 4/5=.8 and 6/5=1.2 are invariant; only the middle dose moves.\n")
cat("lambda<1 shifts the middle dose up; lambda>1 shifts it down.\n")

cat("\nDone. No adaptive trial was simulated; no GCR-GAO or GCR-PDS-AO model",
    "was fitted; no MCMC was run. Figure 8.2/8.4 readings are visual approximations",
    "and are labelled as such in the lecture.\n")
