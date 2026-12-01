# ============================================================
# Chapter 6: Utility-Based Designs
# Yuan, Nguyen, Thall (2016)
# 本脚本只做两件事：
#   1. 复算书中可独立核对的算术（示例 1、2×2 均值、等值线代数、
#      Table 6.1/6.2、模型维数、Table 6.4-6.7 的汇总量）；
#   2. 用 Table 6.3 的边际概率 + Gaussian copula 复算情形 1 的
#      真效用 64.6/64.6/57.0 与“好结局”概率、AR 概率。
# 不模拟 5000 次试验，也不实现 UAROET。原书模拟结果不是本脚本输出。
# 运行环境：R 4.6.0；mvtnorm 仅用于二元正态 copula 的 CDF。
# ============================================================

cat("R version:", R.version.string, "\n")
cat("mvtnorm version:", as.character(packageVersion("mvtnorm")), "\n\n")

# ---------- 1. Example 1: three-level ordinal outcome ----------
cat("== 1. Example 1: three-level outcome ==\n")
p_rho1 <- c(.30, .20, .50)   # No response, Partial, Complete
p_rho2 <- c(.10, .50, .40)
U_A <- c(0, 60, 100)
U_B <- c(0, 20, 100)
cat("utility A (0,60,100): rho1 =", sum(U_A * p_rho1),
    " rho2 =", sum(U_A * p_rho2), "\n")
cat("utility B (0,20,100): rho1 =", sum(U_B * p_rho1),
    " rho2 =", sum(U_B * p_rho2), "\n")
# The ranking flips where 50 + .2*u = 40 + .5*u
cat("flip point U(1) =", (50 - 40) / (.5 - .2), "\n\n")

# ---------- 2. Example 2: 2x2 utility ----------
cat("== 2. Example 2: 2x2 mean utility ==\n")
pr2 <- c(.40, .10, .30, .20)  # (0,0), (0,1), (1,0), (1,1)
U2 <- c(40, 0, 100, 70)
cat("mean utility =", sum(U2 * pr2), "\n")
cat("U(1,0)/U(1,1) =", 100 / 70, " U(1,0)/U(0,0) =", 100 / 40, "\n")
cat("differences: U(1,0)-U(1,1) =", 100 - 70,
    " U(1,0)-U(0,0) =", 100 - 40, "\n\n")

# ---------- 3. Approximate trade-off contours (Figure 6.1) ----------
cat("== 3. Contour algebra: U(0,0)=30, U(0,1)=0, U(1,0)=100 ==\n")
U00 <- 30; U01 <- 0; U10 <- 100
contour_t <- function(e, delta, U11) {
  num <- U00 * (1 - e) + U10 * e - delta
  den <- U00 * (1 - e) + e * (U10 - U11)
  num / den
}
for (U11 in c(10, 50, 70, 90)) {
  t40 <- contour_t(.4, 50, U11)
  t50 <- contour_t(.5, 50, U11)
  t60 <- contour_t(.6, 50, U11)
  second_diff <- (t60 - t50) - (t50 - t40)
  # book's bc - ad at the delta=50 contour
  a <- 50 - U00
  b <- U00 - U10
  c <- U01 - U00
  d <- U00 - U01 - U10 + U11
  cat(sprintf("U11=%2d  t(.4)=%7.4f t(.5)=%7.4f t(.6)=%7.4f  2nd diff=% .5f  bc-ad=%6.1f  U10-U11=%3d  U00-U01=%3d\n",
      U11, t40, t50, t60, second_diff, b * c - a * d, U10 - U11, U00 - U01))
}
cat("Straight line when U00+U11 = 100 (here U11 = 70); 2nd diff should be ~0.\n\n")

# ---------- 4. Table 6.1 and Table 6.2 ----------
cat("== 4. Table 6.1 utilities and Table 6.2 collapse ==\n")
Utab <- matrix(c(50, 25, 10,  0,
                 85, 50, 15,  5,
                 92, 60, 20,  7,
                100, 75, 25, 10),
               nrow = 4, byrow = TRUE)
dimnames(Utab) <- list(Efficacy = 0:3,
                       Toxicity = c("Low", "Moderate", "High", "Severe"))
print(Utab)
cat("cells with U >= 25:\n")
print(which(Utab >= 25, arr.ind = TRUE))
cat("Table 6.2, unweighted column-pair averages:\n")
tab62 <- cbind(
  "No Toxicity (Low+Moderate)" = rowMeans(Utab[, 1:2]),
  "Toxicity (High+Severe)"     = rowMeans(Utab[, 3:4])
)
print(tab62)
cat("U(0,Moderate) =", Utab[1, 2], " U(3,High) =", Utab[4, 3], "\n")
cat("dichotomized: (0,Moderate) ->", tab62[1, 1],
    " (3,High) ->", tab62[4, 2], " ratio =",
    tab62[1, 1] / tab62[4, 2], "\n")
cat("text p.111 says (3,High) -> 13.5; Table 6.2 row 3 gives",
    tab62[4, 2], "; 13.5 is the row-2 average:",
    mean(Utab[3, 3:4]), "\n")
cat("so the text's 'roughly three times' is actually 37.5/17.5 =",
    round(tab62[1, 1] / tab62[4, 2], 2), "\n\n")

# ---------- 5. Model dimensions ----------
cat("== 5. Model dimensions p = J(mE+mT)+1 ==\n")
triples <- rbind(c(3, 2, 2), c(3, 3, 3), c(4, 3, 2), c(4, 3, 3),
                 c(5, 2, 2), c(5, 3, 2), c(5, 3, 3))
dimtab <- data.frame(J = triples[, 1], mE = triples[, 2], mT = triples[, 3])
dimtab$p <- dimtab$J * (dimtab$mE + dimtab$mT) + 1
dimtab$bivariate <- dimtab$J * (dimtab$mE * dimtab$mT + dimtab$mE + dimtab$mT)
print(dimtab, row.names = FALSE)
cat("\n")

# ---------- 6. DIPG scenario 1: Table 6.3 + Gaussian copula ----------
cat("== 6. DIPG scenario 1: utilities and AR probabilities ==\n")
tox <- list(c(.65, .20, .12, .03),
            c(.55, .25, .15, .05),
            c(.40, .30, .23, .07))
eff <- list(c(.20, .40, .35, .05),
            c(.10, .30, .45, .15),
            c(.10, .20, .50, .20))

joint_copula <- function(pe, pt, rho) {
  Fe <- cumsum(pe); Ft <- cumsum(pt)
  FEm <- c(0, head(Fe, -1)); FTm <- c(0, head(Ft, -1))
  S <- matrix(c(1, rho, rho, 1), 2, 2)
  C <- function(u, v) {
    if (u <= 0 || v <= 0) return(0)
    if (u >= 1) return(v)
    if (v >= 1) return(u)
    as.numeric(mvtnorm::pmvnorm(upper = c(qnorm(u), qnorm(v)), corr = S))
  }
  out <- matrix(0, 4, 4)
  for (ye in 0:3) for (yt in 0:3) {
    out[ye + 1, yt + 1] <-
      C(Fe[ye + 1], Ft[yt + 1]) - C(Fe[ye + 1], FTm[yt + 1]) -
      C(FEm[ye + 1], Ft[yt + 1]) + C(FEm[ye + 1], FTm[yt + 1])
  }
  out
}

rho <- .10
set.seed(2016)
for (x in 1:3) {
  J <- joint_copula(eff[[x]], tox[[x]], rho)
  indep <- outer(eff[[x]], tox[[x]])
  cat(sprintf("dose %d: sum=% .12f  copula utility=%7.4f  independence=%7.4f  good(G)=%7.4f\n",
      x, sum(J), sum(J * Utab), sum(indep * Utab), sum(J[Utab >= 25])))
}
good <- sapply(1:3, function(x) {
  J <- joint_copula(eff[[x]], tox[[x]], rho)
  sum(J[Utab >= 25])
})
cat("AR probabilities (G = {U >= 25}):", sprintf("%.4f", good / sum(good)), "\n")
cat("raw good-outcome probabilities:", sprintf("%.4f", good), "\n\n")

# ---------- 7. Arithmetic checks on Tables 6.4-6.7 ----------
cat("== 7. Arithmetic checks on simulation tables ==\n")
sel64 <- rbind(
  "S1" = c(50, 32, 17, 1),
  "S2" = c(13, 22, 61, 4),
  "S3" = c(63, 20, 14, 4),
  "S4" = c(31, 51, 15, 3),
  "S5" = c(35,  9, 54, 3),
  "S6" = c( 6,  2,  1, 91)
)
cat("Table 6.4 selection % row sums:\n")
print(rowSums(sel64))
pats64 <- rbind(
  "S1" = c(15.7, 8.5, 5.6),
  "S2" = c(11.3, 8.8, 9.5),
  "S3" = c(17.2, 7.2, 5.0),
  "S4" = c(13.5, 10.4, 5.7),
  "S5" = c(14.7, 6.6, 8.4),
  "S6" = c(10.3, 2.9, 1.4)
)
cat("Table 6.4 mean #patients per scenario (dose sums):\n")
print(rowSums(pats64))

cat("Table 6.5 R_select ranges:\n")
ar <- c(81, 79, 76, 72, 76); noar <- c(100, 12, 99, 68, 54)
cat("  AR range:", range(ar), " No-AR range:", range(noar), "\n")
cat("  text says AR range 72-89; table max =", max(ar), "\n")
cat("Table 6.7 R_select ranges:\n")
po <- c(55, 92, 67, 32, 84); sat <- c(87, 71, 82, 74, 64)
cat("  PO range:", range(po), " saturated range:", range(sat), "\n\n")

cat("Done. No simulation of the adaptive trial was performed.\n")
