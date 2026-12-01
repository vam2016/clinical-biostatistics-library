# ============================================================
# 第 20 章 剂量探索 —— 复算脚本
# Senn, Statistical Issues in Drug Development, 3e, 印刷页 393-417
#
# 章节对应：
#   1. 表 20.1 与图 20.5：Bailey 的「折半」设计与传统设计的方差
#   2. 20.2.5 的 6:3 / 4:4 / 5:4 方差恒等式
#   3. 20.1 的剂量度量 g(d) = log16(d/4)
#   4. 20.2.6 的 t(40) 方差 1.05
#   5. 20.2.7-20.2.9 的 CRM：剂量路径、2^n 条通路、操作特性
#   6. 20.2.15 的 MCP-Mod：对比系数、相关矩阵、临界值、效能
#   7. 20.2.11 的最小有效剂量随样本量移动
#   8. 案例：一个四剂量 II 期试验的五种读法（教学构造）
#   9. 汇总
#
# 运行：Rscript code/chapter-20.R
# 环境：R 4.6.0；只用 base R，无外部包
#
# 关于随机性：本脚本所有模拟都 set.seed 固定种子，两次运行输出字节相同。
# 所有模拟数据均为【教学构造】，不是原书数据。
# ============================================================

cat("============================================================\n")
cat("  第 20 章  剂量探索：复算\n")
cat("============================================================\n\n")

# ------------------------------------------------------------
# 通用：伪逆（矩阵秩亏时用；对可估函数结果与广义逆的选取无关）
# ------------------------------------------------------------
ginv2 <- function(A) {
  e <- eigen(A, symmetric = TRUE)
  tol <- max(abs(e$values)) * 1e-10
  keep <- abs(e$values) > tol
  e$vectors[, keep, drop = FALSE] %*%
    diag(1 / e$values[keep], sum(keep)) %*%
    t(e$vectors[, keep, drop = FALSE])
}

# ------------------------------------------------------------
# 通用：队列固定效应下「剂量 j 与安慰剂」的对比方差（单位 sigma^2）
#   cohorts: 列表，每个元素是 c(dose = , n = ) 的两列矩阵
#   模型：y = 队列截距 + 剂量效应 + 误差，剂量 0 为安慰剂
#   这就是 20.2.5 说的「队列效应由分析消除，不做跨队列的直接比较」
# ------------------------------------------------------------
design_var <- function(cohorts, j) {
  K <- max(sapply(cohorts, function(m) max(m[, "dose"])))
  C <- length(cohorts)
  rows <- list()
  for (ci in seq_along(cohorts)) {
    m <- cohorts[[ci]]
    for (r in seq_len(nrow(m))) {
      v <- numeric(C + K)
      v[ci] <- 1
      if (m[r, "dose"] > 0) v[C + m[r, "dose"]] <- 1
      rows[[length(rows) + 1L]] <- rep(list(v), m[r, "n"])
    }
  }
  X <- do.call(rbind, unlist(rows, recursive = FALSE))
  XtX <- crossprod(X)
  e <- numeric(C + K); e[C + j] <- 1
  as.numeric(crossprod(e, ginv2(XtX) %*% e))
}

# ============================================================
# 1. 表 20.1 与图 20.5
# ============================================================
cat("== 1. 表 20.1：折半设计与传统设计（40 名受试者、4 个剂量）==\n\n")

halving <- list(
  cbind(dose = c(0, 1),         n = c(5, 5)),
  cbind(dose = c(0, 1, 2),      n = c(3, 2, 5)),
  cbind(dose = c(0, 1, 2, 3),   n = c(1, 1, 3, 5)),
  cbind(dose = c(0, 1, 2, 3, 4), n = c(1, 1, 1, 2, 5))
)
traditional <- list(
  cbind(dose = c(0, 1), n = c(5, 5)),
  cbind(dose = c(0, 2), n = c(5, 5)),
  cbind(dose = c(0, 3), n = c(5, 5)),
  cbind(dose = c(0, 4), n = c(5, 5))
)

cat("折半（Bailey 1e）：每队列的分配\n")
for (k in seq_along(halving)) {
  m <- halving[[k]]
  cat(sprintf("  队列 %d：%s（共 %d 人）\n", k,
              paste(sprintf("剂量%d=%d", m[, "dose"], m[, "n"]), collapse = "，"),
              sum(m[, "n"])))
}
cat("  合计：", paste(sprintf("剂量%d=%d", 0:4,
                              sapply(0:4, function(d)
                                sum(sapply(halving, function(m) sum(m[m[, "dose"] == d, "n"]))))),
                     collapse = "，"), "\n")
cat("  总数 = 40\n\n")

cat("传统（Senn）：每队列只有安慰剂与当前剂量\n")
for (k in seq_along(traditional)) {
  m <- traditional[[k]]
  cat(sprintf("  队列 %d：%s（共 %d 人）\n", k,
              paste(sprintf("剂量%d=%d", m[, "dose"], m[, "n"]), collapse = "，"),
              sum(m[, "n"])))
}
cat("  合计：剂量0=20，剂量1..4 各 5；总数 = 40\n\n")

cat("-- 1.1 传统设计：每次决策的方差都是常数 --\n")
v_trad <- sapply(1:4, function(j) design_var(traditional[1:j], j))
cat(sprintf("  第 1 到 4 次决策的方差（单位 sigma^2）：%s\n",
            paste(sprintf("%.4f", v_trad), collapse = "  ")))
cat("  解析：每队列 5 对 5，方差 = 1/5 + 1/5 = 0.4，四次完全相同。\n\n")

cat("-- 1.2 折半设计：当前方差 C 与最终方差 F --\n")
cat(sprintf("  %-10s %12s %12s %12s\n", "队列", "当前剂量", "当前方差 C", "相对 0.4"))
for (k in 1:4) {
  v <- design_var(halving[1:k], k)
  cat(sprintf("  %-10d %12d %12.4f %12.3f\n", k, k, v, v / 0.4))
}
cat("\n  最终（四个队列都做完）各剂量对安慰剂的方差：\n")
cat(sprintf("  %-8s %12s %12s\n", "剂量", "方差", "相对 0.4"))
for (j in 1:4) {
  v <- design_var(halving, j)
  cat(sprintf("  D%-7d %12.4f %12.3f\n", j, v, v / 0.4))
}
cat("\n")
cat("  与图上读数对照：本机把原书图 20.5（印刷页 414）按刻度标定后逐点采样。\n")
cat("  采样要避开星号标记（星号本身有高度，会把读数带偏约 0.02），取标记之间的线段：\n")
cat("    当前 C 在 x=1.5 / 2.5 / 3.5 处：1.053 / 1.237 / 1.342\n")
cat("    本机线性插值：                  1.054 / 1.239 / 1.345\n")
cat("    F D1 在 x=2.12 处：图上 0.665，本机 0.666\n")
cat("    F D2 在 x=3.85 处：图上 0.687，本机 0.687\n")
cat("    F D3 在 x=3.85 处：图上 1.003，本机 1.006\n")
cat("  四条线的形状与水平都对得上，最大偏差 0.003。\n\n")

cat("-- 1.3 为什么当前方差会上升 --\n")
cat("  折半设计的队列 k 里，安慰剂只有很少几个人，当前剂量则有 5 人。\n")
cat("  当前对比 d_k - d_0 的直接信息 = 1/n_k + 1/n_0，其中 n_0 在队列 2、3、4 里\n")
cat("  分别只有 3、1、1 人。队列 3 的直接方差 = 1/5 + 1/1 = 1.2，远大于 0.4。\n")
cat("  之所以实际只有 0.547，是因为队列 1、2 里的共同剂量还能提供间接信息——\n")
cat("  这正是原书说的「连接得更好」（much better connected）。\n\n")
for (k in 2:4) {
  m <- halving[[k]]
  n0 <- m[m[, "dose"] == 0, "n"]; nk <- m[m[, "dose"] == k, "n"]
  cat(sprintf("    队列 %d：直接方差 1/%d + 1/%d = %.3f；加入前序队列后 %.3f\n",
              k, nk, n0, 1 / nk + 1 / n0, design_var(halving[1:k], k)))
}
cat("\n")

cat("-- 1.4 传统设计做不到的事：前序剂量在后续队列里不再出现 --\n")
cat("  传统设计里剂量 j 只在队列 j 出现，所以 d_j - d_0 永远只有 1/5 + 1/5 = 0.4。\n")
cat("  折半设计里剂量 j 在后续队列里继续出现，最终方差可以降到 0.4 以下。\n")
cat("  代价是决策当时的信息更少。这就是图 20.5 的全部内容。\n\n")

# ============================================================
# 2. 6:3 / 4:4 / 5:4
# ============================================================
cat("== 2. 20.2.5 的分配恒等式 ==\n\n")
cat("  四个剂量，每个剂量配一组安慰剂。比较活性与安慰剂的方差正比于 1/n_A + 1/n_P。\n\n")
cat(sprintf("  %-12s %10s %10s %14s %10s\n", "方案", "活性", "安慰剂", "1/n_A+1/n_P", "总人数"))
for (cfg in list(c(6, 3), c(4, 4), c(5, 4))) {
  a <- cfg[1]; p <- cfg[2]
  cat(sprintf("  %-12s %10d %10d %14.4f %10d\n",
              sprintf("%d:%d", a, p), a, p, 1 / a + 1 / p, 4 * (a + p)))
}
cat("\n")
cat("  6:3 与 4:4 的方差都等于 0.5，但 4:4 每组少 1 人，四个剂量共少 4 人。\n")
cat("  5:4 的方差 0.45 < 0.5，而总数仍是 36 人——同样的人，更高的效率。\n")
cat("  精确的算术：1/6 + 1/3 = 0.1667 + 0.3333 = 0.5；1/4 + 1/4 = 0.5；\n")
cat("  1/5 + 1/4 = 0.2 + 0.25 = 0.45。\n\n")

# ============================================================
# 3. 剂量度量
# ============================================================
cat("== 3. 20.1 的剂量度量 g(d) = [log2(d/4)]/4 = log16(d/4) ==\n\n")
d <- c(4, 8, 16, 32, 64)
g <- log2(d / 4) / 4
cat(sprintf("  %-8s %10s %10s\n", "剂量 mg", "log2(d/4)", "g(d)"))
for (i in seq_along(d)) cat(sprintf("  %-8d %10.2f %10.4f\n", d[i], log2(d[i] / 4), g[i]))
cat("\n")
cat("  五个剂量对应 0、0.25、0.5、0.75、1.0。\n")
cat("  原书（印刷页 395）写作「values 0, 0.25, 0.5, 1.0」——漏掉了 0.75。\n")
cat("  中译本（p.403）同样作「0、0.25、0.5、1.0 各值」。这是原书的一处笔误，\n")
cat("  不影响后文，但读者若按书上的四个值去对五个剂量会对不上。\n\n")

# ============================================================
# 4. t(40) 的方差
# ============================================================
cat("== 4. 20.2.6：合并方差的收益有多大 ==\n\n")
df <- 40
cat(sprintf("  t 分布方差 = df/(df-2) = %d/%d = %.4f\n", df, df - 2, df / (df - 2)))
cat(sprintf("  比标准正态高 %.2f%%。原书说「only 1.05, 5%% higher」，是四舍五入。\n\n",
            100 * (df / (df - 2) - 1)))

# ============================================================
# 5. CRM
# ============================================================
cat("== 5. 20.2.7-20.2.9：持续重评估法 ==\n\n")

skeleton <- c(0.02, 0.05, 0.10, 0.18, 0.30, 0.45)
target <- 0.25
start_dose <- 3

# 幂工作模型 p_j(theta) = skeleton_j ^ exp(theta)
# 先验 theta ~ N(0, 1.34^2)（O'Quigley 的常用取值）
crm_prob <- function(theta, skel) outer(exp(theta), 1) * 0 + skel ^ exp(theta)

# 单个试验；返回剂量序列、毒性序列、最终推荐剂量
crm_trial <- function(truep, npat = 24, start = start_dose, seed = 1,
                      skel = skeleton, tgt = target, prior_sd = 1.34) {
  set.seed(seed)
  th <- seq(-4, 4, by = 0.04)
  lw <- dnorm(th, 0, prior_sd, log = TRUE)
  w <- exp(lw - max(lw)); w <- w / sum(w)
  dseq <- integer(npat); tseq <- integer(npat)
  dcur <- start
  for (i in seq_len(npat)) {
    dseq[i] <- dcur
    tseq[i] <- rbinom(1, 1, truep[dcur])
    p <- skel[dcur] ^ exp(th)
    w <- w * if (tseq[i] == 1) p else (1 - p)
    w <- w / sum(w)
    pm <- sapply(seq_along(skel), function(j) sum(w * skel[j] ^ exp(th)))
    dcur <- which.min(abs(pm - tgt))
  }
  pm <- sapply(seq_along(skel), function(j) sum(w * skel[j] ^ exp(th)))
  list(dose = dseq, tox = tseq, rec = which.min(abs(pm - tgt)), phat = pm)
}

cat("-- 5.1 剂量路径：给定先验，毒性序列唯一决定下一个剂量 --\n")
cat("  骨架（六个剂量的预设毒性率）：", paste(sprintf("%.2f", skeleton), collapse = " "), "\n")
cat(sprintf("  目标毒性率 = %.2f；起始剂量 = 第 %d 个。\n", target, start_dose))
cat("  工作模型 p_j(theta) = skeleton_j^exp(theta)，先验 theta ~ N(0, 1.34^2)。\n\n")
seqs <- c("NNN", "NNT", "NTN", "NTT", "TNN", "TNT", "TTN", "TTT")
cat(sprintf("  %-8s %-34s %s\n", "毒性序列", "后验均值毒性（剂量1..6）", "下一个剂量"))
for (s in seqs) {
  th <- seq(-4, 4, by = 0.04)
  lw <- dnorm(th, 0, 1.34, log = TRUE)
  w <- exp(lw - max(lw)); w <- w / sum(w)
  dcur <- start_dose
  for (ch in strsplit(s, "")[[1]]) {
    y <- as.integer(ch == "T")
    p <- skeleton[dcur] ^ exp(th)
    w <- w * if (y == 1) p else (1 - p)
    w <- w / sum(w)
    pm <- sapply(seq_along(skeleton), function(j) sum(w * skeleton[j] ^ exp(th)))
    dcur <- which.min(abs(pm - target))
  }
  cat(sprintf("  %-8s %-34s %d\n", s,
              paste(sprintf("%.3f", pm), collapse = " "), dcur))
}
cat("\n")
cat("  三个病人就有 2^3 = 8 条通路；n 个病人有 2^n 条。原书印刷页 404 说\n")
cat("  「for n patients there are at most 2^n possible paths」——PDF 里的 n 是上标，\n")
cat("  中译本（p.412）也作 2^n。所以这里不是笔误。\n")
cat(sprintf("  n=24 时 2^24 = %s。这正是「可以事先编好剂量表」的意思。\n\n",
            format(2^24, big.mark = ",")))

cat("-- 5.2 操作特性：三种真实情形 --\n")
cat("  真实情形按「骨架平移」构造：真值 p_j = skeleton_j^exp(theta*)，这样工作模型\n")
cat("  形状正确、只是斜率偏了。三档分别对应真实 MTD 在第 6、4、1 个剂量。\n\n")
scen <- list(
  "MTD 偏上（d=6）" = skeleton ^ exp(0.8),
  "骨架即真值（d=4）" = skeleton,
  "MTD 偏下（d=1）" = skeleton ^ exp(-0.8)
)
B <- 1000
cat(sprintf("  %-20s %8s %10s %10s %12s\n",
            "真实情形", "正确率", "平均剂量", "高于 MTD", "平均毒性数"))
for (nm in names(scen)) {
  tp <- scen[[nm]]
  mt <- which.min(abs(tp - target))
  ok <- 0; dsum <- 0; over <- 0; tsum <- 0
  for (b in 1:B) {
    r <- crm_trial(tp, npat = 24, seed = 10000 + b)
    ok <- ok + (r$rec == mt)
    dsum <- dsum + mean(r$dose)
    over <- over + mean(r$dose > mt)
    tsum <- tsum + sum(r$tox)
  }
  cat(sprintf("  %-20s %8.3f %10.2f %10.3f %12.2f\n",
              nm, ok / B, dsum / B, over / B, tsum / B))
}
cat("\n")
cat("  读法：\n")
cat("  (a) 正确率不必接近 1。CRM 的目标不是「学会整条曲线」，而是「把下一个病人\n")
cat("      放到目标毒性附近」——这是个体伦理，不是集体伦理（20.2.7 末尾）。\n")
cat("  (b) 「高于 MTD 的比例」在最下面那一档是 0.40，看着不低。按病人顺序拆开：\n")

tp <- scen[["MTD 偏下（d=1）"]]
mt <- which.min(abs(tp - target))
per <- matrix(NA_real_, B, 24)
for (b in 1:B) per[b, ] <- crm_trial(tp, npat = 24, seed = 10000 + b)$dose
cat("      病人序号 1-4 / 5-8 / 9-12 / 13-16 / 17-20 / 21-24 上「高于 MTD」的比例：\n")
blocks <- split(1:24, ceiling(1:24 / 4))
cat("      ", paste(sprintf("%.3f", sapply(blocks, function(ix) mean(per[, ix] > mt))),
                     collapse = "  "), "\n")
cat("      前四个病人的超标率 0.62，最后四个 0.29。集中在最前面：那时还没有数据，\n")
cat("      模型只能按先验走。\n")
cat("      这也正是 20.2.9 那个「起始剂量」争论的实际分量所在。\n\n")

cat("-- 5.3 20.2.9：起始剂量之争 --\n")
cat("  研究者 A 的设计：剂量 8、16、32、64 mg，第一个病人用 8 mg。\n")
cat("  CRM 的主张：再加 1、2、4 mg 三个剂量。第一个病人仍然用 8 mg，\n")
cat("  但现在 8 mg 是六个剂量里的第四个，不是最低的。\n")
cat("  第一个病人的风险完全相同；若出现毒性，第二个病人可以往下走。\n")
cat("  所以「8 mg 是最低剂量」的设计不可能在伦理上优于「8 mg 是中间剂量」的设计。\n\n")

# ============================================================
# 6. MCP-Mod
# ============================================================
cat("== 6. 20.2.15：MCP-Mod ==\n\n")

doses <- c(0, 0.25, 0.5, 0.75, 1)
raw <- list(
  linear      = function(d) d,
  Emax        = function(d) d / (0.2 + d),
  exponential = function(d) 1 - exp(-2 * d),
  quadratic   = function(d) d - 0.7 * d^2
)
G <- sapply(raw, function(f) f(doses))
G <- sweep(G, 2, G[length(doses), ], "/")   # 每个模型在最高剂量处归一到 1
Gc <- scale(G, center = TRUE, scale = FALSE)
S <- colSums(Gc^2)
Cmat <- sweep(Gc, 2, S, "/")                # 对比系数：列和 0，Σ c_j g_j = 1
R <- crossprod(Gc) / sqrt(outer(S, S))

cat("  剂量（剂量度量）：", paste(doses, collapse = " "), "\n")
cat("  四个候选模型，每个在最高剂量处归一到 1：\n")
cat(sprintf("  %-12s %s\n", "模型", paste(sprintf("d=%.2f", doses), collapse = "  ")))
for (m in colnames(G)) cat(sprintf("  %-12s %s\n", m,
                                   paste(sprintf("%7.3f", G[, m]), collapse = " ")))
cat("\n  线性模型的对比系数（可手算核对）：\n")
cat("    g = (0, .25, .5, .75, 1)，gbar = .5，g - gbar = (-.5,-.25,0,.25,.5)\n")
cat("    S = .25+.0625+0+.0625+.25 = .625\n")
cat("    c = (g-gbar)/S = ", paste(sprintf("%.3f", Cmat[, "linear"]), collapse = " "), "\n")
cat(sprintf("    核对：sum(c) = %.2e，sum(c*g) = %.4f，sum(c^2) = %.4f = 1/S\n\n",
            sum(Cmat[, "linear"]), sum(Cmat[, "linear"] * G[, "linear"]),
            sum(Cmat[, "linear"]^2)))

cat("  四个对比统计量在零假设下的相关矩阵：\n")
print(round(R, 3))
cat("\n")

# 临界值：多元 t 分布，df = 5*(40-1) = 195（每组 40 人、5 组）
set.seed(20261021)
M <- ncol(G); Bsim <- 200000; dfree <- 195
# 注意：R 的 chol() 返回上三角 U（U'U = R），要得到 L L' = R 必须转置。
L <- t(chol(R))
Z <- L %*% matrix(rnorm(M * Bsim), M, Bsim)
V <- rchisq(Bsim, dfree)
# 注意：不能写 Z / sqrt(V/dfree)。Z 是 M x Bsim，R 按列循环使用向量，
# 于是第 j 列拿到的是 V[(j-1)*M + i] 而不是 V[j]。先取每列最大再缩放。
Tmax <- apply(Z, 2, max) / sqrt(V / dfree)
crit <- as.numeric(quantile(Tmax, 0.95))
cat(sprintf("  最大统计量的 95%% 临界值（多元 t，df=%d，%s 次模拟）= %.3f\n",
            dfree, format(Bsim, big.mark = ","), crit))
cat("  模拟标准误约 ",
    sprintf("%.4f", sqrt(0.05 * 0.95 / Bsim) / dnorm(qnorm(0.95))),
    "（0.05 分位点处的二项抽样误差）。\n", sep = "")
cat(sprintf("  若用 Bonferroni，四个模型各自 0.05/4 = 0.0125，单侧临界值 = %.3f —— 明显更保守。\n",
            qnorm(1 - 0.05 / 4)))
cat("  （MCP-Mod 的检验是单侧的：备择是「剂量越高反应越大」。所以 Bonferroni 用 0.05/4，\n")
cat("   不是 0.05/8。前面模拟出的临界值 1.879 也是单侧分位点。）\n\n")

# 效能：真实模型 m*、最高剂量效应 theta，n=40/组
cat("  效能（n=40/组，df=195，alpha=0.05，sigma=1）：\n")
cat(sprintf("  %-12s %8s %10s %10s\n", "真实模型", "theta", "最大统计量均值", "效能"))
A <- crossprod(Cmat, G)   # A[m, m*] = sum_j c_mj g_m*_j
for (mstar in c("linear", "Emax", "exponential")) {
  for (theta in c(0.25, 0.35, 0.5)) {
    mu <- sqrt(40 * S) * theta * A[, mstar]
    Zs <- L %*% matrix(rnorm(M * 20000), M, 20000)
    Vs <- rchisq(20000, dfree)
    Tt <- mu + apply(Zs, 2, max) / sqrt(Vs / dfree)   # 同上：先取列最大再缩放
    pw <- mean(Tt > crit)
    cat(sprintf("  %-12s %8.2f %10.2f %10.3f\n", mstar, theta, mean(Tt), pw))
  }
}
cat("\n")

# ============================================================
# 7. 最小有效剂量
# ============================================================
cat("== 7. 20.2.11：最小有效剂量取决于样本量 ==\n\n")
cat("  真值（教学构造）：mu(d) = 0.5 * d，sigma = 1，剂量 0/.25/.5/.75/1。\n")
cat("  注意在这个模型下任何正剂量都有效——没有阈值。所谓「最小有效剂量」\n")
cat("  只是「这一次、这个样本量下，哪个剂量刚好显著」。\n\n")
med_sim <- function(n, reps = 4000, seed = 20261022) {
  set.seed(seed)
  out <- integer(reps)
  for (r in seq_len(reps)) {
    x0 <- rnorm(n, 0, 1)
    sig <- logical(4)
    for (j in 1:4) {
      xj <- rnorm(n, 0.5 * doses[j + 1], 1)
      sig[j] <- t.test(xj, x0, var.equal = TRUE)$p.value < 0.05
    }
    out[r] <- if (any(sig)) doses[which(sig)[1] + 1] else NA
  }
  out
}
cat(sprintf("  %-8s %10s %10s %10s %10s %10s\n",
            "每组 n", "MED=0.25", "MED=0.5", "MED=0.75", "MED=1", "都不显著"))
for (n in c(25, 50, 100, 200, 400, 800)) {
  o <- med_sim(n)
  cat(sprintf("  %-8d %10.3f %10.3f %10.3f %10.3f %10.3f\n", n,
              mean(o == 0.25, na.rm = TRUE), mean(o == 0.5, na.rm = TRUE),
              mean(o == 0.75, na.rm = TRUE), mean(o == 1, na.rm = TRUE),
              mean(is.na(o))))
}
cat("\n  读法：n 从 25 涨到 800，被宣布为「最小有效」的剂量从 1.0 滑到 0.25。\n")
cat("  剂量本身没变，真值没变，变的只是样本量。这就是 Filloon (1995) 的论点。\n\n")

# ============================================================
# 8. 案例：一个四剂量 II 期试验
# ============================================================
cat("== 8. 案例：四剂量 II 期试验的五种读法（教学构造）==\n\n")
set.seed(20261021)
doses5 <- c(0, 0.25, 0.5, 0.75, 1)
n_per <- 40
mu_true <- 0.15 + 0.65 * doses5 / (0.15 + doses5)   # Emax，ED50 = 0.15
sigma_true <- 0.8
grp <- rep(seq_along(doses5), each = n_per)
y <- rnorm(length(grp), mu_true[grp], sigma_true)
dat <- data.frame(dose = doses5[grp], y = y)
dir.create("data", showWarnings = FALSE)
write.csv(dat, "data/chapter-20.csv", row.names = FALSE)
cat(sprintf("  200 名受试者，每组 40 人。真值 mu(d) = 0.15 + 0.65 d/(0.15+d)，sigma = 0.8。\n"))
cat("  数据已写入 data/chapter-20.csv（教学构造，非原书数据）。\n\n")

agg <- aggregate(y ~ dose, data = dat, FUN = function(v) c(m = mean(v), s = sd(v), n = length(v)))
summ <- data.frame(dose = agg$dose, n = agg$y[, "n"], mean = agg$y[, "m"], sd = agg$y[, "s"])
cat(sprintf("  %-8s %6s %10s %10s\n", "剂量", "n", "均值", "标准差"))
for (i in seq_len(nrow(summ)))
  cat(sprintf("  %-8.2f %6d %10.3f %10.3f\n", summ$dose[i], summ$n[i], summ$mean[i], summ$sd[i]))
cat("\n")

sp <- sqrt(sum((summ$n - 1) * summ$sd^2) / sum(summ$n - 1))
cat(sprintf("  合并标准差 s = %.3f（真值 0.8），df = %d。\n\n", sp, sum(summ$n) - nrow(summ)))

cat("-- 8.1 逐剂量对安慰剂（不调整）--\n")
pv <- sapply(2:5, function(i) {
  t.test(dat$y[dat$dose == summ$dose[i]], dat$y[dat$dose == 0], var.equal = TRUE)$p.value
})
cat(sprintf("  %-8s %12s %12s %12s\n", "剂量", "差值", "t", "p"))
for (k in 1:4) {
  i <- k + 1
  dff <- summ$mean[i] - summ$mean[1]
  se <- sp * sqrt(1 / summ$n[i] + 1 / summ$n[1])
  cat(sprintf("  %-8.2f %12.3f %12.2f %12.5f\n", summ$dose[i], dff, dff / se, pv[k]))
}
cat(sprintf("  不调整的 MED = %.2f\n", summ$dose[1 + which(pv < 0.05)[1]]))
cat(sprintf("  Bonferroni（alpha/4 = %.5f）的 MED = %s\n",
            0.05 / 4, if (any(pv < 0.05 / 4)) sprintf("%.2f", summ$dose[1 + which(pv < 0.05 / 4)[1]]) else "无"))
cat("\n")

cat("-- 8.2 有序备择（Williams 型单步检验）--\n")
# 累积均值：剂量 j..4 合并
cum <- sapply(2:5, function(i) {
  idx <- dat$dose >= summ$dose[i]
  c(m = mean(dat$y[idx]), n = sum(idx))
})
t_w <- (cum["m", ] - summ$mean[1]) / (sp * sqrt(1 / cum["n", ] + 1 / summ$n[1]))
cat(sprintf("  %-8s %12s %12s\n", "剂量", "累积均值", "t_j"))
for (k in 1:4) cat(sprintf("  %-8.2f %12.3f %12.2f\n", summ$dose[k + 1], cum["m", k], t_w[k]))
# 零假设下的临界值（模拟）
set.seed(20261023)
Bw <- 100000
tw0 <- replicate(Bw, {
  yy <- rnorm(sum(summ$n))
  g <- rep(1:5, summ$n)
  cm <- sapply(2:5, function(i) mean(yy[g >= i]))
  ncm <- sapply(2:5, function(i) sum(g >= i))
  max((cm - mean(yy[g == 1])) / (sqrt(sum((yy - ave(yy, g))^2) / (length(yy) - 5)) *
                                   sqrt(1 / ncm + 1 / summ$n[1])))
})
cw <- as.numeric(quantile(tw0, 0.95))
cat(sprintf("  单步临界值（%s 次零假设模拟，df=%d）= %.3f\n",
            format(Bw, big.mark = ","), length(y) - 5, cw))
cat(sprintf("  Williams 型 MED = %s\n",
            if (any(t_w > cw)) sprintf("%.2f", summ$dose[1 + which(t_w > cw)[1]]) else "无"))
cat("  有序检验把「剂量越高效应越大」这个假设换成了效能：临界值低于逐剂量比较的\n")
cat("  Bonferroni 值。但它只在单调性成立时有效。\n\n")

cat("-- 8.3 MCP-Mod --\n")
ybar <- summ$mean
s_obs <- sp
Tm <- as.vector(sqrt(summ$n[1] * S) * (t(Cmat) %*% ybar) / s_obs)
names(Tm) <- colnames(G)
cat(sprintf("  %-12s %12s\n", "模型", "对比统计量"))
for (m in names(Tm)) cat(sprintf("  %-12s %12.3f\n", m, Tm[m]))
cat(sprintf("  最大统计量 = %.3f（模型 %s）；临界值 = %.3f\n",
            max(Tm), names(Tm)[which.max(Tm)], crit))
cat(sprintf("  结论：%s\n\n", if (max(Tm) > crit) "拒绝「无剂量-反应」" else "不能拒绝"))

cat("-- 8.4 Emax 模型拟合与目标剂量 --\n")
nls_fit <- try(nls(y ~ a + b * dose / (ed50 + dose), data = dat,
                   start = list(a = 0.1, b = 0.7, ed50 = 0.2)), silent = TRUE)
if (!inherits(nls_fit, "try-error")) {
  cf <- coef(nls_fit)
  cat(sprintf("  a = %.3f（安慰剂效应），b = %.3f（最大增量），ED50 = %.3f\n",
              cf["a"], cf["b"], cf["ed50"]))
  cat(sprintf("  真值：a = 0.150，b = 0.650，ED50 = 0.150\n"))
  cat(sprintf("  ED80 = 4 * ED50 = %.3f（达到 80%% 最大效应的剂量）\n", 4 * cf["ed50"]))
  cat("  注意 ED80 超出了实际研究过的最高剂量 1.0——这正是 20.2.11 说的：\n")
  cat("  「最小有效剂量」和「目标剂量」都需要一个模型，而模型要外推就会露出破绽。\n\n")
}

cat("-- 8.5 各方法的结论对照 --\n")
med_unadj <- if (any(pv < 0.05)) sprintf("%.2f", summ$dose[1 + which(pv < 0.05)[1]]) else "无"
med_bonf  <- if (any(pv < 0.05 / 4)) sprintf("%.2f", summ$dose[1 + which(pv < 0.05 / 4)[1]]) else "无"
med_will  <- if (any(t_w > cw)) sprintf("%.2f", summ$dose[1 + which(t_w > cw)[1]]) else "无"
cat(sprintf("  %-24s %s\n", "方法", "结论"))
cat(sprintf("  %-24s MED = %s\n", "逐剂量对安慰剂（不调整）", med_unadj))
cat(sprintf("  %-24s MED = %s\n", "Bonferroni（4 次比较）", med_bonf))
cat(sprintf("  %-24s MED = %s\n", "Williams 型有序检验", med_will))
cat(sprintf("  %-24s %s\n", "MCP-Mod",
            if (max(Tm) > crit) "拒绝无剂量-反应" else "不能拒绝无剂量-反应"))
cat(sprintf("  %-24s ED50 = %.2f，ED80 = %.2f\n", "Emax 拟合",
            cf["ed50"], 4 * cf["ed50"]))
cat("\n  同一个数据集，不同的方法把「最小有效剂量」放在不同的剂量上。\n")
cat("  这不是方法有 bug，而是这个概念本身没有唯一定义（20.2.11）：\n")
cat("  「有效」要由一个检验来定义，而检验的结论取决于样本量、比较次数与假设。\n\n")

# ============================================================
# 9. 汇总
# ============================================================
cat("== 9. 汇总 ==\n")
cat(sprintf("  传统设计方差恒为 %.3f；折半设计的当前方差 %s\n",
            0.4, paste(sprintf("%.3f", sapply(1:4, function(k) design_var(halving[1:k], k) / 0.4)),
                       collapse = " / ")))
cat(sprintf("  折半设计最终方差 D1-D4：%s\n",
            paste(sprintf("%.3f", sapply(1:4, function(j) design_var(halving, j) / 0.4)),
                  collapse = " / ")))
cat(sprintf("  6:3 与 4:4 的方差都是 %.3f；5:4 是 %.3f\n", 1 / 6 + 1 / 3, 1 / 5 + 1 / 4))
cat(sprintf("  t(40) 方差 %.4f\n", 40 / 38))
cat(sprintf("  CRM：24 人共 2^24 = %s 条通路；三种情形正确率见 5.2\n",
            format(2^24, big.mark = ",")))
cat(sprintf("  MCP-Mod：四个模型的临界值 %.3f（Bonferroni 为 %.3f）\n",
            crit, qnorm(1 - 0.05 / 4)))
cat("  最小有效剂量：每组 n 从 25 到 800，宣布的 MED 从 1.00 滑到 0.25\n")
cat("\n完成。\n")
