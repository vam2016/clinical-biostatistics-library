# 第 9 章 联合用药的剂量探寻方法 —— 复现脚本
# 只用 R 基础包；固定种子；数据均为教学构造，非原书数据。
# 对应讲义：图 9.1（偏序枚举）、图 9.2（Clayton Copula）、图 9.3（双药 BOIN 路径）、
#           练习 9.2 / 9.3 / 9.4 / 9.7 / 9.9；9.5 的并概率方向。

cat("R:", R.version.string, "\n")
set.seed(20261209)

## ---- 1. Clayton 并概率：两个极限与交集（图 9.2、练习 9.2 / 9.3） ----
# 原书 (9.3)，取 alpha=beta=1：pi = 1 - ((1-p)^(-g)+(1-q)^(-g)-1)^(-1/g)
clayton_union <- function(p, q, g) {
  if (g < 1e-8) return(p + q - p * q)
  1 - ((1 - p)^(-g) + (1 - q)^(-g) - 1)^(-1 / g)
}
cat("\n[1] Clayton 联合并概率（p=q=0.2）\n")
for (g in c(0.01, 2, 50)) {
  pi <- clayton_union(0.2, 0.2, g)
  cat("  gamma=", g, ": pi=", round(pi, 6),
      "  独立并=", 0.2 + 0.2 - 0.04,
      "  交集=", round(0.2 + 0.2 - pi, 6), "\n", sep = "")
}
cat("  gamma=50, p=0.1,q=0.4 -> pi=", round(clayton_union(0.1, 0.4, 50), 6),
    "（趋近 max(p,q)=0.4）\n", sep = "")
cat("  方向：gamma 越大，并概率越小、交集越大。\n")

## ---- 1b. Wang-Ivanova 独立特例（9.3 节 (9.2)） ----
cat("\n[1b] Wang-Ivanova gamma=0: pi = 1-(1-p)^a(1-q)^b\n")
wi <- function(p, q, a = 1, b = 1) 1 - (1 - p)^a * (1 - q)^b
cat("  p=q=0.2, a=b=1: pi=", round(wi(0.2, 0.2), 6),
    "（与 Clayton gamma->0 一致）\n", sep = "")

## ---- 2. 偏序对枚举（图 9.1、练习 9.7） ----
pairs_count <- function(J, K) {
  cells <- expand.grid(j = 1:J, k = 1:K)
  n <- nrow(cells); cmp <- 0; inc <- 0
  for (a in 1:(n - 1)) for (b in (a + 1):n) {
    j1 <- cells$j[a]; k1 <- cells$k[a]; j2 <- cells$j[b]; k2 <- cells$k[b]
    if ((j1 <= j2 && k1 <= k2) || (j2 <= j1 && k2 <= k1)) cmp <- cmp + 1 else inc <- inc + 1
  }
  c(total = n * (n - 1) / 2, comparable = cmp, incomparable = inc,
    formula_cmp = choose(J + 1, 2) * choose(K + 1, 2) - J * K)
}
cat("\n[2] 剂量矩阵偏序对\n")
for (d in list(c(3, 4), c(4, 4), c(2, 2))) {
  r <- pairs_count(d[1], d[2])
  cat("  J,K=", d[1], ",", d[2], ": 总=", r["total"], " 可比较=", r["comparable"],
      " 不可比较=", r["incomparable"], " 公式=", r["formula_cmp"], "\n")
}

## ---- 3. 分级亚组的降维假设与反例（练习 9.4） ----
cat("\n[3] 分级亚组 s=j+k 的级内差\n")
pi_equiv <- function(j, k) 0.05 + 0.07 * (j - 1) + 0.06 * (k - 1)   # 近似可加
pi_bad <- function(j, k) 0.05 + 0.20 * (j - 1) + 0.01 * (k - 1)     # A 主导反例
cat("  可加曲面 (3,1)=", round(pi_equiv(3, 1), 3),
    " (1,3)=", round(pi_equiv(1, 3), 3), " 级内差=", round(abs(pi_equiv(3, 1) - pi_equiv(1, 3)), 3), "\n")
cat("  反例曲面 (3,1)=", round(pi_bad(3, 1), 3),
    " (1,3)=", round(pi_bad(1, 3), 3), " 级内差=", round(abs(pi_bad(3, 1) - pi_bad(1, 3)), 3), "\n")

## ---- 4. 双药 BOIN 一步决策与决策路径（图 9.3、练习 9.9） ----
boin2 <- function(y, n, le = 0.24, ld = 0.36) {
  ph <- y / n
  if (ph <= le) "升" else if (ph >= ld) "降" else "留"
}
cat("\n[4] 双药 BOIN 三区（教学边界 0.24/0.36）\n")
for (yy in c(1, 2, 3)) cat("  ", yy, "/6 =", round(yy / 6, 3),
    " -> ", boin2(yy, 6), "\n", sep = "")
# 含交互的真实曲面与 MTD 前沿
J <- 4; K <- 4; phi <- 0.3
frontier <- function(inter) {
  p <- outer(1:J, 1:K, Vectorize(function(j, k)
    min(0.95, 0.05 + 0.07 * (j - 1) + 0.06 * (k - 1) + inter * (j - 1) * (k - 1))))
  w <- which(abs(p - phi) < 0.08, arr.ind = TRUE)
  c(n_front = nrow(w), best_j = which(abs(p - phi) == min(abs(p - phi)), arr.ind = TRUE)[1],
    max_tox = max(p))
}
cat("  交互=0.00 前沿格数=", frontier(0)["n_front"],
    " 最大毒性=", round(frontier(0)["max_tox"], 3), "\n")
cat("  交互=0.25 前沿格数=", frontier(0.25)["n_front"],
    " 最大毒性=", round(frontier(0.25)["max_tox"], 3),
    "（尖峰，平滑补全易抹掉）\n")

## ---- 5. 单条双药决策路径（教学构造） ----
path2 <- function(inter, y0, seed = 9001) {
  set.seed(seed)
  p <- outer(1:J, 1:K, Vectorize(function(j, k)
    min(0.95, 0.05 + 0.07 * (j - 1) + 0.06 * (k - 1) + inter * (j - 1) * (k - 1))))
  j <- 1; k <- 1; cnt <- matrix(0, J, K); dlt <- matrix(0, J, K)
  cnt[1, 1] <- 6; dlt[1, 1] <- y0; path <- cbind(1, 1)
  for (s in 1:12) {
    ph <- dlt[j, k] / cnt[j, k]
    if (ph >= 0.36) { if (j > 1 && k > 1) { if (runif(1) < 0.5) j <- j - 1 else k <- k - 1 }
      else if (j > 1) j <- j - 1 else if (k > 1) k <- k - 1 }
    else if (ph <= 0.24) { if (j < J) j <- j + 1 else if (k < K) k <- k + 1 }
    d <- sum(runif(3) < p[j, k]); cnt[j, k] <- cnt[j, k] + 3; dlt[j, k] <- dlt[j, k] + d
    path <- rbind(path, c(j, k))
  }
  c(end_j = j, end_k = k, steps = nrow(path))
}
cat("\n[5] 单条决策路径终点\n")
for (it in c(0, 0.25)) {
  r <- path2(it, 2)
  cat("  交互=", it, ": 终点 (", r["end_j"], ",", r["end_k"], ")\n", sep = "")
}

cat("\n完成。\n")
