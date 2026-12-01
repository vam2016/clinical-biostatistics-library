# Chapter 9: Optimizing Molecularly Targeted Agents
# Base R only. This script checks arithmetic, tables, and teaching formulas.
# It does NOT refit the Bayesian adaptive designs, does NOT run MCMC,
# and does NOT reproduce the simulation operating characteristics.

cat("R version:", R.version.string, "\n\n")

## ------------------------------------------------------------------
## 1. PAVA example on p.181
## ------------------------------------------------------------------
pava <- function(y, w = rep(1, length(y))) {
  n <- length(y)
  vals <- numeric(0); wts <- numeric(0); lens <- integer(0)
  for (i in seq_len(n)) {
    vals <- c(vals, y[i]); wts <- c(wts, w[i]); lens <- c(lens, 1L)
    while (length(vals) >= 2 && vals[length(vals) - 1] > vals[length(vals)]) {
      k <- length(vals)
      v <- (vals[k - 1] * wts[k - 1] + vals[k] * wts[k]) / (wts[k - 1] + wts[k])
      wnew <- wts[k - 1] + wts[k]
      lnew <- lens[k - 1] + lens[k]
      vals <- c(vals[-((k - 1):k)], v)
      wts <- c(wts[-((k - 1):k)], wnew)
      lens <- c(lens[-((k - 1):k)], lnew)
    }
  }
  rep(vals, times = lens)
}

cat("== 1. PAVA on the five-value example ==\n")
x0 <- c(0.1, 0.3, 0.2, 0.4, 0.3)
cat("initial:", sprintf("%.2f", x0), "\n")
cat("PAVA   :", sprintf("%.2f", pava(x0)), "\n")
cat("expected book answer: 0.10 0.25 0.25 0.35 0.35\n\n")

## ------------------------------------------------------------------
## 2. Table 9.1: arithmetic and OBD / OBD-region checks
## ------------------------------------------------------------------
# Each scenario: true efficacy, true toxicity, then design rows:
# selection percentages and patient percentages for doses 1..5.
tab91 <- list(
  S1 = list(
    eff = c(.20,.40,.60,.80,.55), tox = c(.08,.12,.20,.30,.40),
    designs = list(
      `3+3` = list(sel = c(22.8,27.4,27.0,21.6,1.1), pat = c(32.4,26.1,21.8,13.8,5.9), region = 48.6),
      isotonic = list(sel = c(12.5,15.8,23.4,45.6,2.7), pat = c(21.0,22.0,21.0,26.3,9.7), region = 69.0),
      local = list(sel = c(6.8,10.0,24.9,54.4,3.9), pat = c(16.7,19.3,20.3,28.0,15.7), region = 79.3)
    ), obd = 4, region = c(3,4)
  ),
  S2 = list(
    eff = c(.60,.80,.50,.40,.20), tox = c(.01,.05,.10,.15,.30),
    designs = list(
      `3+3` = list(sel = c(4.3,24.4,25.9,40.0,5.4), pat = c(14.9,18.2,22.4,27.0,17.5), region = 28.7),
      isotonic = list(sel = c(14.0,78.6,5.4,2.0,0.0), pat = c(21.8,58.4,15.0,4.1,0.7), region = 92.6),
      local = list(sel = c(11.4,77.0,9.1,2.5,0.0), pat = c(14.9,49.3,22.4,9.8,3.8), region = 88.4)
    ), obd = 2, region = c(1,2)
  ),
  S3 = list(
    eff = c(.20,.40,.60,.80,.55), tox = c(.05,.10,.25,.50,.60),
    designs = list(
      `3+3` = list(sel = c(18.8,41.7,30.4,9.0,0.1), pat = c(30.5,33.9,25.3,8.9,1.4), region = 72.1),
      isotonic = list(sel = c(12.4,25.4,49.5,12.1,0.6), pat = c(20.7,25.0,27.7,19.3,7.7), region = 74.9),
      local = list(sel = c(5.8,21.4,50.0,21.7,1.1), pat = c(15.3,23.3,29.7,21.0,10.7), region = 71.4)
    ), obd = 3, region = c(2,3)
  ),
  S4 = list(
    eff = c(.10,.30,.45,.60,.60), tox = c(.01,.03,.05,.10,.20),
    designs = list(
      `3+3` = list(sel = c(1.6,4.8,21.2,42.7,29.7), pat = c(12.0,13.7,17.8,31.1,25.4), region = 72.4),
      isotonic = list(sel = c(0.7,6.7,14.6,45.5,32.5), pat = c(10.9,13.3,18.4,29.6,27.7), region = 78.0),
      local = list(sel = c(0.6,4.9,20.1,40.4,34.0), pat = c(10.5,11.6,14.0,23.5,40.4), region = 74.4)
    ), obd = 4, region = c(4,5)
  )
)

cat("== 2. Table 9.1 arithmetic ==\n")
for (s in names(tab91)) {
  d <- tab91[[s]]
  cat(s, ": true OBD dose", d$obd, "; region doses", paste(d$region, collapse = ","), "\n")
  for (dn in names(d$designs)) {
    z <- d$designs[[dn]]
    cat(sprintf("  %-8s selection sum %.1f; patient sum %.1f; region reported %.1f; region from table %.1f\n",
                dn, sum(z$sel), sum(z$pat), z$region, sum(z$sel[d$region])))
  }
}
cat("Note: selection sums need not equal 100 because some trials stop early;\n")
cat("patient percentages should sum to 100 by construction.\n\n")

## ------------------------------------------------------------------
## 3. Table 9.2 and Table 9.3: 3 x 4 combination grids
## ------------------------------------------------------------------
# grids are stored as rows B=4,3,2,1 and columns A=1,2,3
tab92 <- list(
  S1 = list(
    tox = rbind(c(.45,.50,.65), c(.30,.45,.55), c(.15,.30,.45), c(.10,.15,.30)),
    eff = rbind(c(.27,.42,.56), c(.26,.41,.56), c(.25,.41,.55), c(.25,.40,.55)),
    plateau = matrix(TRUE, 4, 3), target = c(3,1)
  ),
  S2 = list(
    tox = rbind(c(.10,.15,.30), c(.08,.10,.15), c(.04,.05,.10), c(.01,.03,.07)),
    eff = rbind(c(.32,.46,.61), c(.30,.45,.60), c(.20,.30,.40), c(.05,.10,.20)),
    plateau = rbind(c(TRUE,TRUE,TRUE), c(TRUE,TRUE,TRUE), c(FALSE,FALSE,FALSE), c(FALSE,FALSE,FALSE)),
    target = c(3,3)
  ),
  S3 = list(
    tox = rbind(c(.10,.15,.30), c(.07,.10,.15), c(.05,.08,.10), c(.01,.05,.07)),
    eff = rbind(c(.40,.55,.70), c(.25,.40,.55), c(.15,.30,.40), c(.05,.10,.30)),
    plateau = matrix(FALSE, 4, 3), target = c(3,4)
  )
)
tab93 <- list(
  S1 = list(
    sel = rbind(c(.4,.1,.1), c(.9,1.0,.0), c(.5,7.4,6.0), c(.1,7.9,75.6)),
    pat = rbind(c(2.0,.2,.2), c(4.0,1.3,1.3), c(3.9,5.8,10.3), c(4.0,6.9,35.1)),
    target = c(3,1)
  ),
  S2 = list(
    sel = rbind(c(0,.8,32.5), c(0,.1,51.3), c(0,0,13.9), c(0,0,1.4)),
    pat = rbind(c(3.5,3.3,16.3), c(3.6,3.4,18.1), c(3.4,3.3,9.4), c(3.1,3.2,4.5)),
    target = c(3,3)
  ),
  S3 = list(
    sel = rbind(c(0,1.2,66.4), c(0,0,19.8), c(0,0,9.1), c(0,0,3.5)),
    pat = rbind(c(3.4,3.2,23.1), c(3.5,3.2,13.1), c(3.4,3.4,7.1), c(3.1,3.4,5.1)),
    target = c(3,4)
  )
)

# row index 1 is B=4, so B level = 5 - row
bOfRow <- function(r) 5 - r

cat("== 3. Table 9.2 ODC checks (tox <= 0.30; ties broken by lowest B) ==\n")
for (s in names(tab92)) {
  d <- tab92[[s]]
  ok <- d$tox <= .30
  # find max efficacy among admissible; tie: lowest B level, then lowest A
  cand <- which(ok & d$eff == max(d$eff[ok]), arr.ind = TRUE)
  cand <- cand[order(bOfRow(cand[,1]), cand[,2]), , drop = FALSE]
  j <- cand[1,2]; l <- bOfRow(cand[1,1])
  cat(sprintf("%s: max admissible efficacy %.2f at (A,B) = (%d,%d); printed target (%d,%d)\n",
              s, max(d$eff[ok]), j, l, d$target[1], d$target[2]))
  cat(sprintf("   toxicity at target %.2f; efficacy %.2f; plateau cells %d\n",
              d$tox[5 - d$target[2], d$target[1]],
              d$eff[5 - d$target[2], d$target[1]],
              sum(d$plateau)))
}
cat("\n")

cat("== 4. Table 9.3 arithmetic ==\n")
for (s in names(tab93)) {
  d <- tab93[[s]]
  cat(sprintf("%s: selection sum %.1f; patient sum %.1f; target (A%d,B%d) selection %.1f, patients %.1f\n",
              s, sum(d$sel), sum(d$pat), d$target[1], d$target[2],
              d$sel[5 - d$target[2], d$target[1]],
              d$pat[5 - d$target[2], d$target[1]]))
}
cat("\n")

## ------------------------------------------------------------------
## 4. Table 9.4 and 9.5: two-MTA grids
## ------------------------------------------------------------------
# rows B=4,3,2,1; columns A=1..4
tab94 <- list(
  S1 = list(
    tox = rbind(c(.14,.25,.25,.25), c(.09,.15,.18,.25), c(.04,.08,.13,.18), c(.02,.04,.07,.12)),
    eff = rbind(c(.42,.60,.38,.32), c(.19,.44,.20,.18), c(.12,.29,.15,.10), c(.05,.22,.10,.08)),
    plateau = rbind(c(FALSE,TRUE,TRUE,TRUE), c(FALSE,FALSE,FALSE,TRUE), c(FALSE,FALSE,FALSE,FALSE), c(FALSE,FALSE,FALSE,FALSE)),
    target = c(2,4)
  ),
  S2 = list(
    tox = rbind(c(.23,.42,.43,.44), c(.15,.23,.42,.43), c(.10,.15,.23,.42), c(.05,.10,.18,.25)),
    eff = rbind(c(.05,.08,.15,.10), c(.10,.14,.24,.18), c(.20,.28,.37,.26), c(.30,.40,.60,.37)),
    plateau = rbind(c(FALSE,TRUE,TRUE,TRUE), c(FALSE,FALSE,TRUE,TRUE), c(FALSE,FALSE,FALSE,TRUE), c(FALSE,FALSE,FALSE,FALSE)),
    target = c(3,1)
  )
)

tab95 <- list(
  S1 = list(
    adpt = list(
      sel = rbind(c(26.0,36.2,12.2,8.1), c(1.5,5.0,1.8,1.8), c(.8,1.6,.7,.9), c(.8,1.5,.7,.4)),
      pat = rbind(c(15.3,17.3,9.8,8.7), c(2.4,6.0,7.6,5.3), c(1.3,7.6,3.8,2.7), c(6.9,1.8,1.6,2.0))),
    greedy = list(
      sel = rbind(c(20.0,24.1,6.0,27.1), c(1.8,4.5,1.3,2.8), c(.4,3.9,.7,1.0), c(.7,2.5,.9,2.1)),
      pat = rbind(c(10.0,10.2,5.3,31.3), c(1.3,2.7,10.4,3.6), c(.9,10.0,1.3,1.8), c(7.6,1.6,1.1,.9))),
    target = c(2,4), trap = c(4,4)
  ),
  S2 = list(
    adpt = list(
      sel = rbind(c(.8,.8,.2,.4), c(.4,.8,.9,.2), c(2.2,1.9,3.0,1.8), c(11.6,15.0,36.1,19.4)),
      pat = rbind(c(1.6,1.6,2.5,4.2), c(2.5,4.2,6.9,2.8), c(5.1,8.3,5.1,2.5), c(13.9,11.3,16.4,11.1))),
    greedy = list(
      sel = rbind(c(2.0,.9,.4,.4), c(.6,.9,1.1,.5), c(1.9,3.1,4.3,2.2), c(22.1,7.1,29.8,18.9)),
      pat = rbind(c(1.4,1.4,1.6,5.5), c(1.6,2.5,10.3,1.6), c(2.5,12.8,3.7,2.5), c(26.5,4.8,11.4,10.0))),
    target = c(3,1), trap = c(1,1)
  )
)

cat("== 5. Table 9.4 ODC checks ==\n")
for (s in names(tab94)) {
  d <- tab94[[s]]
  ok <- d$tox <= .30
  cand <- which(ok & d$eff == max(d$eff[ok]), arr.ind = TRUE)
  cand <- cand[order(bOfRow(cand[,1]), cand[,2]), , drop = FALSE]
  j <- cand[1,2]; l <- bOfRow(cand[1,1])
  cat(sprintf("%s: max admissible efficacy %.2f at (A,B) = (%d,%d); printed target (%d,%d)\n",
              s, max(d$eff[ok]), j, l, d$target[1], d$target[2]))
  cat(sprintf("   toxicity at target %.2f; efficacy %.2f; toxicity plateau cells %d\n",
              d$tox[5 - d$target[2], d$target[1]],
              d$eff[5 - d$target[2], d$target[1]],
              sum(d$plateau)))
}
cat("\n")

cat("== 6. Table 9.5 arithmetic and AdptEnc - Greedy ==\n")
for (s in names(tab95)) {
  d <- tab95[[s]]
  a <- d$adpt; g <- d$greedy
  cat(sprintf("%s: AdptEnc selection sum %.1f, patient sum %.1f\n", s, sum(a$sel), sum(a$pat)))
  cat(sprintf("    Greedy  selection sum %.1f, patient sum %.1f\n", sum(g$sel), sum(g$pat)))
  tr <- 5 - d$target[2]
  cat(sprintf("    target (A%d,B%d): selection %.1f vs %.1f (difference %.1f); patients %.1f vs %.1f (difference %.1f)\n",
              d$target[1], d$target[2],
              a$sel[tr, d$target[1]], g$sel[tr, d$target[1]],
              a$sel[tr, d$target[1]] - g$sel[tr, d$target[1]],
              a$pat[tr, d$target[1]], g$pat[tr, d$target[1]],
              a$pat[tr, d$target[1]] - g$pat[tr, d$target[1]]))
  cat(sprintf("    greedy trap (A%d,B%d): selection %.1f, patients %.1f\n",
              d$trap[1], d$trap[2],
              g$sel[5 - d$trap[2], d$trap[1]], g$pat[5 - d$trap[2], d$trap[1]]))
}
cat("\n")

## ------------------------------------------------------------------
## 5. Rule (9.11): threshold (N2-n2)/N2)^alpha
## ------------------------------------------------------------------
cat("== 7. Rule (9.11) threshold, N2 = 30 ==\n")
N2 <- 30; n2 <- c(0,5,10,15,20,25,29,30)
for (a in c(.5,1,2,4)) {
  th <- ((N2 - n2) / N2)^a
  cat(sprintf("alpha=%.1f: ", a), paste(sprintf("%.4f", th), collapse = " "), "\n")
}
cat("n2 values:", paste(n2, collapse = " "), "\n")
cat("At alpha=2 the threshold falls from 1.0000 at n2=0 to 0.0011 at n2=29 (0 at n2=30); exploration pressure decays.\n\n")

## ------------------------------------------------------------------
## 6. Effective-dose illustration (teaching values, not book numbers)
## ------------------------------------------------------------------
cat("== 8. Effective-dose formulas: numerical inversion check ==\n")
# toxicity effective doses, using illustrative prior means
b0 <- -2.0; b1 <- 0.8; b2 <- 0.8
piT_A <- c(.20,.30,.40); piT_B <- c(.12,.20,.30,.40)
x1 <- (qlogis(piT_A) - b0) / b1
x2 <- (qlogis(piT_B) - b0) / b2
cat("toxicity effective doses A:", sprintf("%.3f", x1), "\n")
cat("toxicity effective doses B:", sprintf("%.3f", x2), "\n")
cat("check logit reconstruction A:", sprintf("%.3f", b0 + b1 * x1), " vs ",
    sprintf("%.3f", qlogis(piT_A)), "\n")
cat("check logit reconstruction B:", sprintf("%.3f", b0 + b2 * x2), " vs ",
    sprintf("%.3f", qlogis(piT_B)), "\n")

# efficacy effective doses, exponential baseline, T = 13 weeks
lam0 <- 0.05; T <- 13; g1 <- 0.5; g2 <- 0.5
piE_A <- c(.30,.40,.50); piE_B <- c(.30,.40,.50,.59)
xt1 <- log(-log(1 - piE_A) / (lam0 * T)) / g1
xt2 <- log(-log(1 - piE_B) / (lam0 * T)) / g2
cat("efficacy effective doses A:", sprintf("%.3f", xt1), "\n")
cat("efficacy effective doses B:", sprintf("%.3f", xt2), "\n")
cat("check 1-exp(-lam0*T*exp(g*xt)) A:",
    sprintf("%.3f", 1 - exp(-lam0 * T * exp(g1 * xt1))), "\n")
cat("check 1-exp(-lam0*T*exp(g*xt)) B:",
    sprintf("%.3f", 1 - exp(-lam0 * T * exp(g2 * xt2))), "\n")
cat("These prior means and lambda0 are teaching values, not reported by the book.\n\n")

## ------------------------------------------------------------------
## 7. Zones and g-degree neighborhoods
## ------------------------------------------------------------------
cat("== 9. Stage I zones: anti-diagonals j + l ==\n")
J <- 4; L <- 4
for (s in 2:(J + L)) {
  cells <- which(outer(1:J, 1:L, "+") == s, arr.ind = TRUE)
  if (nrow(cells)) {
    lab <- paste0("(", cells[,1], ",", cells[,2], ")")
    cat("zone", s - 1, ":", paste(lab, collapse = " "), " size", nrow(cells), "\n")
  }
}
cat("\n")

cat("== 10. g-degree neighborhood sizes on a 4 x 4 grid ==\n")
for (g in 1:3) {
  sizes <- matrix(NA, 4, 4)
  for (j in 1:4) for (l in 1:4) {
    jj <- max(1, j - g):min(4, j + g)
    ll <- max(1, l - g):min(4, l + g)
    sizes[j, l] <- length(jj) * length(ll)
  }
  cat("g =", g, "\n")
  print(sizes)
}
cat("\n")

## ------------------------------------------------------------------
## 8. Simple check of the imatinib/paclitaxel retrospective counts
## ------------------------------------------------------------------
cat("== 11. Retrospective trial: crude observed response rates ==\n")
cohorts <- data.frame(
  cohort = 1:4,
  combo = c("(60,400)", "(80,400)", "(80,600)", "(100,600)"),
  n = c(3,3,3,3),
  resp = c(1,2,2,2),
  dlt = c(0,0,0,0)
)
cohorts$crude <- cohorts$resp / cohorts$n
print(cohorts, row.names = FALSE)
cat("Cumulative crude response rate:", sum(cohorts$resp), "/", sum(cohorts$n),
    "=", sprintf("%.3f", sum(cohorts$resp) / sum(cohorts$n)), "\n")
cat("The book's model-based estimates (0.54, 0.56, 0.45) are posterior quantities;\n")
cat("they are not reproduced here because no model was fitted and no posterior was sampled.\n\n")

cat("Done. No adaptive trial was simulated; no isotonic/local-logistic design was run;\n")
cat("no change-point model was fitted; no MCMC was run. Table transcriptions are checked\n")
cat("for arithmetic only, and effective-dose numbers are explicitly teaching values.\n")
