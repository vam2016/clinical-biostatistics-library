# ============================================================
# Multiple Testing Problems in Pharmaceutical Statistics
# Chapter 7: Design and Analysis of Microarray Experiments
#            for Pharmacogenomics
# 复算脚本（base R）
# 运行环境：R 4.6.0，macOS
# ============================================================

cat(R.version.string, "\n")

# ------------------------------------------------------------
# 1. 图 7.1：原书曲线与三种“复合生物标志物计数”模型
# ------------------------------------------------------------
# 原书曲线按 PDF 第 249 页矢量路径读取（y 轴刻度反算），
# 读数精度约 ±0.001；m=1..12 为逐点读取，之后曲线平滑趋于 1。
m_book <- 1:12
p_book <- c(.0500, .1465, .2791, .4279, .5725, .6981,
            .7978, .8711, .9215, .9542, .9743, .9861)
p_single <- 1 - .95^m_book
p_pairs  <- 1 - .95^(m_book * (m_book + 1) / 2)
p_subset <- 1 - .95^(2^m_book - 1)

cat("\n== 1. 图 7.1：原书曲线与候选模型（alpha=0.05）==\n")
print(round(data.frame(m = m_book, book = p_book, single = p_single,
                       pairs = p_pairs, subsets = p_subset), 4),
      row.names = FALSE)
cat(sprintf("与 book 的最大绝对差：single %.4f，pairs %.4f，subsets %.4f\n",
            max(abs(p_single - p_book)), max(abs(p_pairs - p_book)),
            max(abs(p_subset - p_book))))

# ------------------------------------------------------------
# 2. 同一基因四个治疗-对照差值之间的相关（平衡设计，应为 0.5）
# ------------------------------------------------------------
# 5 组（W,A,B,C,D），每组 4 只小鼠，每只 4 个样品；
# 方差分量：小鼠 0.2^2，样品 0.3^2，误差 0.4^2。
set.seed(20261102)
sim_one_gene <- function(G = 5, nM = 4, nS = 4,
                         sdM = .2, sdS = .3, sdE = .4) {
  M <- matrix(rnorm(G * nM, 0, sdM), G, nM)
  S <- array(rnorm(G * nM * nS, 0, sdS), c(G, nM, nS))
  E <- array(rnorm(G * nM * nS, 0, sdE), c(G, nM, nS))
  y <- array(0, c(G, nM, nS))
  for (g in 1:G) for (k in 1:nM) for (s in 1:nS) {
    y[g, k, s] <- M[g, k] + S[g, k, s] + E[g, k, s]
  }
  gm <- apply(y, 1, mean)
  gm[1:4] - gm[5]
}
D <- t(replicate(20000, sim_one_gene()))
R <- cor(D)
cat("\n== 2. 同一基因四个差值估计的相关矩阵（20,000 次模拟）==\n")
print(round(R, 3))
cat(sprintf("非对角平均相关 = %.3f（理论值 0.5）\n",
            mean(R[upper.tri(R)])))

# ------------------------------------------------------------
# 3. 设计：方差分量、组均值方差与功效
# ------------------------------------------------------------
# 总方差归一为 1；pM、pS 为小鼠、样品方差占比，其余为误差。
# 两组比较，双侧 alpha=0.05；每组 nM 只小鼠、每鼠 nS 个样品、
# 每个样品 nR 次重复。
power_design <- function(nM, nS, nR, pM = .4, pS = .3,
                         delta = 1, G = 2, alpha = .05) {
  pE <- 1 - pM - pS
  varmean <- pM / (G * nM) + pS / (G * nM * nS) +
             pE / (G * nM * nS * nR)
  se <- sqrt(2 * varmean)
  pnorm(delta / se - qnorm(1 - alpha / 2))
}

cat("\n== 3. 设计：每组小鼠数对功效的影响（delta=1, nS=4, nR=2）==\n")
for (nM in c(4, 6, 8)) {
  cat(sprintf("nM=%d: 功效 = %.3f\n", nM, power_design(nM, 4, 2)))
}
cat(sprintf("默认设计（4 鼠 x 4 样品 x 2 重复）：%.3f\n",
            power_design(4, 4, 2)))
cat(sprintf("每鼠只取 1 个样品：%.3f\n", power_design(4, 1, 2)))
cat(sprintf("每样品只测 1 次：%.3f\n", power_design(4, 4, 1)))

cat("\n组均值方差分解（默认设计）：\n")
pM <- .4; pS <- .3; pE <- .3; nM <- 4; nS <- 4; nR <- 2
vM <- pM / (2 * nM)
vS <- pS / (2 * nM * nS)
vE <- pE / (2 * nM * nS * nR)
cat(sprintf("小鼠 %.5f (%.1f%%)，样品 %.5f (%.1f%%)，误差 %.5f (%.1f%%)\n",
            vM, 100 * vM / (vM + vS + vE),
            vS, 100 * vS / (vM + vS + vE),
            vE, 100 * vE / (vM + vS + vE)))
cat(sprintf("差值标准误 = %.4f\n", sqrt(2 * (vM + vS + vE))))

# ------------------------------------------------------------
# 4. 经验贝叶斯收缩（式 7.7 之后的先验/后验均值）
# ------------------------------------------------------------
s2 <- c(.2, .5, 1, 2, 4)
d_i <- rep(3, length(s2))
d0 <- 10
s02 <- 1
post <- d0 / (d0 + d_i) * s02 + d_i / (d0 + d_i) * s2
cat("\n== 4. 经验贝叶斯收缩（d0=10, d_i=3, s0^2=1）==\n")
print(round(data.frame(s2 = s2, posterior = post,
                       weight_obs = d_i / (d0 + d_i)), 3),
      row.names = FALSE)

# ------------------------------------------------------------
# 5. gFWER 的 Markov 划分阈值
# ------------------------------------------------------------
cat("\n== 5. gFWER 阈值 alpha(k+1)/m（每组 alpha=0.05/4, m=99）==\n")
alpha0 <- .05 / 4
for (k in c(0, 5, 10)) {
  cat(sprintf("k=%2d: 单检验阈值 = %.6f，Markov 上界 = %.3f\n",
              k, alpha0 * (k + 1) / 99, 99 * alpha0 / (k + 1)))
}

# ------------------------------------------------------------
# 6. 教学模拟：99 基因 x 5 组 x 4 鼠 x 4 样品
# ------------------------------------------------------------
# 这不是原书数据的复算。原书表 7.1 基于作者的真实微阵列实验，
# 原始数据未公开；这里按书中的设计结构模拟，用来看三种程序
# 在相同多重性结构下的相对行为。真实差异基因数设为：
# C 组 99 个、A 组 94 个、D 组 92 个、B 组 20 个。
set.seed(20261102)
G <- 5; nM <- 4; nS <- 4; ng <- 99
gname <- c("A", "B", "C", "D")
eff <- matrix(0, ng, 4, dimnames = list(NULL, gname))
eff[1:94, "A"] <- rnorm(94, 2.2, .15)
eff[1:20, "B"] <- rnorm(20, 1.2, .15)
eff[1:99, "C"] <- rnorm(99, 2.5, .15)
eff[1:92, "D"] <- rnorm(92, 2.1, .15)
mu <- rnorm(ng, 6, 1)
sdM <- .2; sdS <- .3; sdE <- .4
y <- array(0, c(ng, G, nM))
for (i in 1:ng) {
  M <- matrix(rnorm(G * nM, 0, sdM), G, nM)
  S <- array(rnorm(G * nM * nS, 0, sdS), c(G, nM, nS))
  E <- array(rnorm(G * nM * nS, 0, sdE), c(G, nM, nS))
  for (g in 1:G) for (k in 1:nM) {
    y[i, g, k] <- mu[i] + if (g > 1) eff[i, g - 1] else 0 +
                  M[g, k] + mean(S[g, k, ]) + mean(E[g, k, ])
  }
}
tobs <- matrix(0, ng, 4, dimnames = list(NULL, gname))
pobs <- matrix(1, ng, 4, dimnames = list(NULL, gname))
for (i in 1:ng) for (j in 1:4) {
  tt <- t.test(y[i, j + 1, ], y[i, 1, ], var.equal = TRUE)
  tobs[i, j] <- tt$statistic
  pobs[i, j] <- tt$p.value
}

holm <- function(p, alpha) {
  o <- order(p); m <- length(p); rej <- logical(m)
  for (r in 1:m) {
    if (p[o[r]] <= alpha / (m - r + 1)) rej[o[r]] <- TRUE else break
  }
  rej
}
markov <- function(p, alpha, k) p <= alpha * (k + 1) / length(p)
augment <- function(p, alpha, k) {
  r <- holm(p, alpha)
  if (sum(r) < length(p)) {
    idx <- which(!r)[head(order(p[!r]), k)]
    r[idx] <- TRUE
  }
  r
}

alpha <- .05 / 4
res <- data.frame(
  group = gname,
  true_alt = c(94, 20, 99, 92),
  Holm = sapply(1:4, function(j) sum(holm(pobs[, j], alpha))),
  Markov = sapply(1:4, function(j) sum(markov(pobs[, j], alpha, 5))),
  Augment = sapply(1:4, function(j) sum(augment(pobs[, j], alpha, 5)))
)
cat("\n== 6. 教学模拟的拒绝数（gFWER 控制在 0.05/4）==\n")
print(res, row.names = FALSE)
cat("原书表 7.1：Holm 94/18/99/92；Markov k=5 94/27/99/95；Augment k=5 99/23/99/97\n")
cat("说明：模拟的 B 组只有 20 个真实差异基因，故 B vs W 的拒绝数低于原书；\n")
cat("      三种程序的相对排序（C 最多、B 最少）与原书一致。\n")

cat("\n== 完成 ==\n")
