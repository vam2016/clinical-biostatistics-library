# 第 2 章 列联表分析
# 全部用 base R 实跑。原书数据按 PDF 印刷页 25–56 转录。
# 说明：Fisher 精确检验、超几何分布与 Pearson 卡方均可由 base R 直接得到；
# mid P 区间与贝叶斯后验区间为教学实现（书中使用 epitools / PropCIs），
# 代码标「教学实现，不是原书代码」，模拟标「教学构造，非原书数据」。

cat("== 1. 表 2.1：联合、边际与条件概率 ==\n")
afterlife <- matrix(c(1230, 357, 859, 413), nrow = 2, byrow = TRUE,
                    dimnames = list(c("Female", "Male"), c("Yes", "No/Und")))
n <- sum(afterlife)
cat("n =", n, "\n")
cat("联合比例：\n"); print(round(afterlife / n, 4))
cat("行边际：\n"); print(round(rowSums(afterlife) / n, 4))
cat("列边际：\n"); print(round(colSums(afterlife) / n, 4))
cat("给定性别的条件比例：\n"); print(round(afterlife / rowSums(afterlife), 4))
cat("优势比（女性 vs 男性 信 vs 不信）：",
    sprintf("%.4f", (1230 * 413) / (357 * 859)), "\n")
cat("独立性检验（本书正文未做，供练习 2.13 参考）：\n")
print(chisq.test(afterlife, correct = FALSE))

cat("\n== 2. 表 2.2：阿司匹林与心肌梗死 ==\n")
asp <- matrix(c(189, 10845, 104, 10933), nrow = 2, byrow = TRUE,
              dimnames = list(c("Placebo", "Aspirin"), c("Yes", "No")))
n1 <- sum(asp[1, ]); n2 <- sum(asp[2, ])
p1 <- asp[1, 1] / n1; p2 <- asp[2, 1] / n2
rd <- p1 - p2
se_rd <- sqrt(p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2)
cat(sprintf("pi1 = %.4f, pi2 = %.4f, 差 = %.4f, SE = %.4f\n", p1, p2, rd, se_rd))
cat(sprintf("95%% Wald 区间 = (%.5f, %.5f)\n",
            rd - 1.959964 * se_rd, rd + 1.959964 * se_rd))
rr <- p1 / p2
cat(sprintf("相对危险度 = %.4f\n", rr))
or <- (asp[1, 1] * asp[2, 2]) / (asp[1, 2] * asp[2, 1])
se_lor <- sqrt(sum(1 / asp))
cat(sprintf("优势比 = %.5f；log OR = %.5f；SE(log OR) = %.5f\n",
            or, log(or), se_lor))
cat(sprintf("OR 的 95%% Wald 区间 = (%.4f, %.4f)\n",
            exp(log(or) - 1.959964 * se_lor), exp(log(or) + 1.959964 * se_lor)))
cat("prop.test 的 Wald 区间（correct=FALSE）：\n")
print(prop.test(c(189, 104), c(n1, n2), correct = FALSE)$conf.int)

cat("\n== 3. 表 2.3：Doll–Hill 病例对照 ==\n")
doll <- matrix(c(688, 650, 21, 59), nrow = 2, byrow = TRUE)
cat(sprintf("OR = %.4f\n", (688 * 59) / (650 * 21)))
cat(sprintf("吸烟者肺癌比例 %.3f，对照 %.3f\n", 688 / 709, 650 / 709))

cat("\n== 4. 表 2.4/2.5：政党认同与性别 ==\n")
party <- matrix(c(495, 272, 590, 330, 265, 498), nrow = 2, byrow = TRUE,
                dimnames = list(c("Female", "Male"), c("Dem", "Rep", "Ind")))
print(party)
cat("期望频数：\n")
print(round(outer(rowSums(party), colSums(party)) / sum(party), 1))
X2 <- chisq.test(party, correct = FALSE)
cat(sprintf("X2 = %.3f, df = %d, p = %.5f\n", X2$statistic, X2$parameter, X2$p.value))
G2 <- 2 * sum(party * log(party / (outer(rowSums(party), colSums(party)) / sum(party))))
cat(sprintf("G2 = %.4f, p = %.5f\n", G2, pchisq(G2, 2, lower.tail = FALSE)))
cat("标准化残差（base R 计算）：\n")
E <- outer(rowSums(party), colSums(party)) / sum(party)
print(round((party - E) / sqrt(E * outer(1 - rowSums(party) / sum(party),
                                         1 - colSums(party) / sum(party))), 5))
cat("R 的 chisq.test$stdres：\n"); print(round(X2$stdres, 5))
cat(sprintf("两党 2x2 优势比 = %.4f\n", (495 * 265) / (272 * 330)))
cat("G2 分解：\n")
g2of <- function(tab) { E <- outer(rowSums(tab), colSums(tab)) / sum(tab)
  2 * sum(tab * log(tab / E)) }
cat(sprintf("  前两列 = %.4f\n", g2of(party[, 1:2])))
cat(sprintf("  合并前两列 vs 独立派 = %.4f\n",
            g2of(matrix(c(767, 590, 595, 498), nrow = 2, byrow = TRUE))))
cat(sprintf("  和 = %.4f（整表 %.4f）\n",
            g2of(party[, 1:2]) + g2of(matrix(c(767, 590, 595, 498), nrow = 2, byrow = TRUE)),
            G2))

cat("\n== 5. 表 2.6：饮酒与婴儿畸形 ==\n")
mal <- matrix(c(17066, 48, 14464, 38, 788, 5, 126, 1, 37, 1), nrow = 5, byrow = TRUE)
colnames(mal) <- c("Absent", "Present")
print(mal)
X2m <- chisq.test(mal, correct = FALSE)
cat(sprintf("X2 = %.4f, df = %d, p = %.4f\n", X2m$statistic, X2m$parameter, X2m$p.value))
E <- outer(rowSums(mal), colSums(mal)) / sum(mal)
G2m <- 2 * sum(mal * log(mal / E))
cat(sprintf("G2 = %.4f, p = %.4f\n", G2m, pchisq(G2m, 4, lower.tail = FALSE)))
pct <- mal[, 2] / rowSums(mal) * 100
cat("畸形百分比：", sprintf("%.2f", pct), "\n")
std <- (mal[, 2] - E[, 2]) / sqrt(E[, 2] * (1 - rowSums(mal) / sum(mal)) *
                                  (1 - colSums(mal)[2] / sum(mal)))
cat("Present 列标准化残差：", sprintf("%.2f", std), "\n")
m2 <- function(u, v = c(0, 1)) {
  tab <- mal
  n <- sum(tab)
  pihat <- tab / n
  ubar <- sum(u * rowSums(pihat)); vbar <- sum(v * colSums(pihat))
  R <- sum(outer(u - ubar, v - vbar) * pihat) /
    sqrt(sum((u - ubar)^2 * rowSums(pihat)) * sum((v - vbar)^2 * colSums(pihat)))
  c(R = R, M2 = (n - 1) * R^2)
}
cat("中点得分 (0,0.5,1.5,4,7)：\n"); print(round(m2(c(0, .5, 1.5, 4, 7)), 5))
cat("等距得分 (1,2,3,4,5)：\n"); print(round(m2(1:5), 5))
cat(sprintf("M = %.4f, 单侧 p = %.5f\n", sqrt(m2(c(0, .5, 1.5, 4, 7))["M2"]),
            1 - pnorm(sqrt(m2(c(0, .5, 1.5, 4, 7))["M2"]))))

cat("\n== 6. Fisher 品茶实验 ==\n")
tea <- matrix(c(3, 1, 1, 3), nrow = 2, byrow = TRUE)
print(fisher.test(tea))
print(fisher.test(tea, alternative = "greater"))
cat("超几何概率（n11 = 0..4）：\n")
dhyper(0:4, 4, 4, 4)
cat(sprintf("P(3) = %.4f, P(4) = %.4f\n", dhyper(3, 4, 4, 4), dhyper(4, 4, 4, 4)))
cat(sprintf("单侧普通 P = %.4f；mid P = %.4f\n",
            sum(dhyper(3:4, 4, 4, 4)), sum(dhyper(3:4, 4, 4, 4)) - .5 * dhyper(3, 4, 4, 4)))

cat("\n教学实现：2x2 表条件精确检验与 mid P 区间（不需要 epitools）\n")
# 固定边际下 n11 的非中心超几何概率（以 OR = theta 为参数）
p11_cond <- function(k, m1, m2, c1, theta) {
  lo <- max(0, c1 - m2); hi <- min(m1, c1)
  ks <- lo:hi
  lw <- lchoose(m1, ks) + lchoose(m2, c1 - ks) + ks * log(theta)
  w <- exp(lw - max(lw))
  if (!(k %in% ks)) return(0)
  w[k - lo + 1] / sum(w)
}
exact_p_two <- function(tab, theta = 1) {
  m1 <- tab[1, 1] + tab[1, 2]; m2 <- tab[2, 1] + tab[2, 2]
  c1 <- tab[1, 1] + tab[2, 1]; k0 <- tab[1, 1]
  lo <- max(0, c1 - m2); hi <- min(m1, c1)
  ps <- sapply(lo:hi, p11_cond, m1 = m1, m2 = m2, c1 = c1, theta = theta)
  p0 <- p11_cond(k0, m1, m2, c1, theta)
  sum(ps[ps <= p0 * (1 + 1e-7)])
}
midp_one <- function(tab, theta = 1) {
  m1 <- tab[1, 1] + tab[1, 2]; m2 <- tab[2, 1] + tab[2, 2]
  c1 <- tab[1, 1] + tab[2, 1]; k0 <- tab[1, 1]
  lo <- max(0, c1 - m2); hi <- min(m1, c1)
  ks <- lo:hi
  ps <- sapply(ks, p11_cond, m1 = m1, m2 = m2, c1 = c1, theta = theta)
  sum(ps[ks > k0]) + .5 * ps[ks == k0]
}
cat(sprintf("教学实现的双侧精确 P：%.5f（R fisher.test：%.5f）\n",
            exact_p_two(tea), fisher.test(tea)$p.value))
# 精确条件区间：用单侧尾概率反演（与 fisher.test 的构造一致）
tail_low <- function(th) {
  m1 <- 4; m2 <- 4; c1 <- 4; k0 <- 3
  sum(sapply(0:k0, p11_cond, m1 = m1, m2 = m2, c1 = c1, theta = th))
}
tail_up <- function(th) {
  m1 <- 4; m2 <- 4; c1 <- 4; k0 <- 3
  sum(sapply(k0:4, p11_cond, m1 = m1, m2 = m2, c1 = c1, theta = th))
}
ci_lo <- uniroot(function(th) tail_up(th) - .025, c(1e-4, 1))$root
ci_hi <- uniroot(function(th) tail_low(th) - .025, c(1, 1e5))$root
cat(sprintf("教学实现的普通精确 95%% CI = (%.3f, %.1f)（fisher.test：0.212, 621.9）\n",
            ci_lo, ci_hi))
mid_low <- function(th) {
  m1 <- 4; m2 <- 4; c1 <- 4; k0 <- 3
  sum(sapply(0:(k0 - 1), p11_cond, m1 = m1, m2 = m2, c1 = c1, theta = th)) +
    .5 * p11_cond(k0, m1, m2, c1, th)
}
mid_up <- function(th) {
  m1 <- 4; m2 <- 4; c1 <- 4; k0 <- 3
  sum(sapply((k0 + 1):4, p11_cond, m1 = m1, m2 = m2, c1 = c1, theta = th)) +
    .5 * p11_cond(k0, m1, m2, c1, th)
}
mci_lo <- uniroot(function(th) mid_up(th) - .025, c(1e-4, 1))$root
mci_hi <- uniroot(function(th) mid_low(th) - .025, c(1, 1e5))$root
cat(sprintf("教学实现的 mid P 95%% CI = (%.3f, %.1f)（书中 or.midp：0.310, 306.6）\n",
            mci_lo, mci_hi))

cat("\n== 7. 表 2.9：死刑判决与种族 ==\n")
dp <- array(c(53, 11, 414, 37, 0, 4, 16, 139), dim = c(2, 2, 2),
            dimnames = list(Defendant = c("White", "Black"),
                            Death = c("Yes", "No"), Victim = c("White", "Black")))
ftable(dp)
or_cond <- function(k) (dp[1, 1, k] * dp[2, 2, k]) / (dp[1, 2, k] * dp[2, 1, k])
cat(sprintf("条件 OR（受害者白人）= %.4f\n", or_cond(1)))
cat(sprintf("条件 OR（受害者黑人）= %.4f\n", or_cond(2)))
marg <- apply(dp, c(1, 2), sum)
print(marg)
cat(sprintf("边际 OR = %.4f\n", (marg[1, 1] * marg[2, 2]) / (marg[1, 2] * marg[2, 1])))
xv <- apply(dp, c(1, 3), sum)  # defendant x victim
cat(sprintf("被告种族 x 受害者种族 OR = %.1f\n",
            (xv[1, 1] * xv[2, 2]) / (xv[1, 2] * xv[2, 1])))
cat("百分比：\n")
tot_rc <- apply(dp, c(1, 3), sum)
print(round(100 * dp[, 1, ] / tot_rc, 1))

cat("\n== 8. 小样本临床试验的贝叶斯区间（模拟，教学复算）==\n")
set.seed(20261120)
B <- 1e6
pi1s <- rbeta(B, 11.5, .5); pi2s <- rbeta(B, .5, 1.5)
ors <- pi1s * (1 - pi2s) / ((1 - pi1s) * pi2s)
cat(sprintf("Jeffreys 先验：OR 95%% 等尾区间 = (%.3f, %.0f)\n",
            quantile(ors, .025), quantile(ors, .975)))
cat(sprintf("  P(pi1 < pi2) = %.4f\n", mean(pi1s < pi2s)))
pi1u <- rbeta(B, 12, 1); pi2u <- rbeta(B, 1, 2)
orsu <- pi1u * (1 - pi2u) / ((1 - pi1u) * pi2u)
cat(sprintf("均匀先验：OR 95%% 等尾区间 = (%.1f, %.0f)，P = %.4f\n",
            quantile(orsu, .025), quantile(orsu, .975), mean(pi1u < pi2u)))

cat("\n全部完成。第 1–7 节为原书数值复算；第 6 节的区间与第 8 节为教学实现/模拟。\n")
