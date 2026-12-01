# chapter-05.R
# Multiple Testing Problems in Pharmaceutical Statistics, Chapter 5
# 临床试验中的门控程序
# 运行环境：R 4.6.0（仅用 base R）
# 复算表 5.2、5.3、5.5、5.6 与图 5.8 的关键数值。

cat("R", paste(R.version$major, R.version$minor, sep = "."), "\n\n")

# ---------------------------------------------------------------------------
# 1. 表 5.2：阿尔茨海默试验的单分支串联门控
# ---------------------------------------------------------------------------
cat("== 1. Table 5.2: single-branch serial gatekeeping ==\n")
p1 <- c(P1 = 0.023, P2 = 0.018)
p2 <- c(S1 = 0.014, S2 = 0.106)
adj1 <- rep(max(p1), 2)
# Holm adjusted p-values in F2
o <- order(p2)
holm <- numeric(2)
holm[o[1]] <- min(1, 2 * p2[o[1]])
holm[o[2]] <- max(holm[o[1]], p2[o[2]])
adj2 <- pmax(holm, max(p1))
print(data.frame(family = c("F1", "F1", "F2", "F2"),
                 endpoint = c("P1", "P2", "S1", "S2"),
                 raw = c(p1, p2),
                 adjusted = c(adj1, adj2)), row.names = FALSE)
cat("\n")

# ---------------------------------------------------------------------------
# 2. 表 5.3：2 型糖尿病试验的三分支串联门控
# ---------------------------------------------------------------------------
cat("== 2. Table 5.3: three-branch serial gatekeeping ==\n")
p <- matrix(c(0.0176, 0.0108, 0.0052,
              0.0128, 0.0259, 0.0093,
              0.0511, 0.0058, 0.0099), nrow = 3, byrow = TRUE)
# rows = families E1,E2,E3; columns = branches L,M,H
adj <- matrix(0, 3, 3)
for (j in 1:3) {
  runmax <- 0
  for (i in 1:3) {
    runmax <- max(runmax, p[i, j])
    adj[i, j] <- 3 * runmax
  }
}
out <- data.frame(
  family = rep(c("F1", "F2", "F3"), each = 3),
  endpoint = rep(c("E1", "E2", "E3"), each = 3),
  comparison = rep(c("L vs P", "M vs P", "H vs P"), 3),
  raw = as.vector(t(p)),
  adjusted = as.vector(t(adj))
)
print(out, row.names = FALSE)
cat("\n")

# ---------------------------------------------------------------------------
# 3. 表 5.5：心血管试验的两阶段并联门控
# ---------------------------------------------------------------------------
cat("== 3. Table 5.5: two-stage parallel gatekeeping ==\n")

parallel_reject <- function(alpha, p1, p2, gamma) {
  n <- length(p1)
  o <- order(p1); ps <- p1[o]
  crit <- (gamma / (n - seq_len(n) + 1) + (1 - gamma) / n) * alpha
  rej1 <- logical(n)
  ok <- TRUE
  for (i in seq_len(n)) {
    if (ok && ps[i] <= crit[i]) rej1[o[i]] <- TRUE else ok <- FALSE
  }
  A <- which(!rej1)
  e <- if (length(A) == 0) 0 else (gamma + (1 - gamma) * length(A) / n) * alpha
  alpha2 <- alpha - e
  o2 <- order(p2); ps2 <- p2[o2]
  rej2 <- logical(length(p2))
  if (alpha2 > 0) {
    ok <- TRUE
    for (i in seq_along(ps2)) {
      if (ok && ps2[i] <= alpha2 / (length(ps2) - i + 1)) rej2[o2[i]] <- TRUE else ok <- FALSE
    }
  }
  c(rej1, rej2)
}

adj_parallel <- function(p1, p2, gamma, K = 100000, amax = 0.2) {
  grid <- seq(amax / K, amax, length.out = K)
  rej <- matrix(FALSE, nrow = K, ncol = 4)
  for (k in seq_len(K)) rej[k, ] <- parallel_reject(grid[k], p1, p2, gamma)
  apply(rej, 2, function(z) if (any(z)) grid[which(z)[1]] else NA_real_)
}

p1_sc1 <- c(0.0121, 0.0337); p1_sc2 <- c(0.0121, 0.0872)
p2 <- c(0.0084, 0.0160)
for (g in c(0, 0.25, 0.5, 0.75)) {
  a1 <- adj_parallel(p1_sc1, p2, g)
  a2 <- adj_parallel(p1_sc2, p2, g)
  cat(sprintf("gamma = %.2f\n", g))
  cat("  Scenario 1: ", sprintf("%.4f", a1), "\n")
  cat("  Scenario 2: ", sprintf("%.4f", a2), "\n")
}
cat("\n")

# ---------------------------------------------------------------------------
# 4. 表 5.6：联合治疗试验的 Bonferroni 树结构门控
# ---------------------------------------------------------------------------
cat("== 4. Table 5.6: Bonferroni tree gatekeeping ==\n")
fam <- c(1, 2, 2, 3, 3, 4)
w <- c(1, 0.5, 0.5, 0.5, 0.5, 1)
p <- c(0.011, 0.023, 0.006, 0.018, 0.042, 0.088)
RS <- list(integer(0), 1L, 1L, 3L, 3L, 5L)
n <- 6
subs <- expand.grid(rep(list(0:1), n))
subs <- as.matrix(subs[rowSums(subs) > 0, ])
pH <- numeric(nrow(subs))
for (r in seq_len(nrow(subs))) {
  H <- as.logical(subs[r, ])
  v <- numeric(n)
  vstar <- 1
  for (k in 1:4) {
    idx <- which(fam == k)
    delta <- H[idx]
    xi <- vapply(idx, function(i) {
      if (length(RS[[i]]) == 0) return(1)
      if (any(H[RS[[i]]])) 0 else 1
    }, numeric(1))
    if (k == 1) {
      v[idx] <- vstar * w[idx] * delta
      vstar <- vstar * (1 - sum(w[idx] * delta))
    } else if (k < 4) {
      v[idx] <- vstar * w[idx] * delta * xi
      vstar <- vstar * (1 - sum(w[idx] * delta))
    } else {
      den <- sum(w[idx] * delta * xi)
      v[idx] <- if (den > 0) vstar * w[idx] * delta * xi / den else 0
    }
  }
  ratio <- ifelse(v > 0, p / v, 1)
  pH[r] <- min(1, min(ratio))
}
adj <- vapply(1:n, function(i) max(pH[subs[, i] == 1]), numeric(1))
print(data.frame(hypothesis = c("H11", "H21", "H22", "H31", "H32", "H41"),
                 raw = p, adjusted = round(adj, 4)), row.names = FALSE)
cat("\n")

# ---------------------------------------------------------------------------
# 5. 图 5.8：截断参数 gamma 与显著性水平
# ---------------------------------------------------------------------------
cat("== 5. Figure 5.8: significance levels vs gamma ==\n")
alpha <- 0.05
p12 <- 0.0337
gamma_jump <- 2 * p12 / alpha - 1
cat("P1 critical level:        ", sprintf("%.4f", alpha / 2), "\n")
cat("P2 critical at gamma=0:   ", sprintf("%.4f", alpha / 2), "\n")
cat("P2 critical at gamma=1:   ", sprintf("%.4f", alpha), "\n")
cat("exact jump (P2 significant): gamma =", sprintf("%.4f", gamma_jump), "\n")
for (g in c(0, 0.25, 0.3, 0.35, 0.5, 0.75)) {
  c2 <- (1 + g) * alpha / 2
  a2 <- if (p12 <= c2) alpha else alpha - c2
  cat(sprintf("gamma = %.2f: c2 = %.4f, alpha2 = %.4f\n", g, c2, a2))
}
cat("\n")

# ---------------------------------------------------------------------------
# 6. 朴素并联策略的 FWER（独立检验）
# ---------------------------------------------------------------------------
cat("== 6. Naive parallel strategy: FWER under independence ==\n")
cat("1 - (1 - alpha/2)(1 - alpha) =",
    sprintf("%.4f", 1 - (1 - alpha / 2) * (1 - alpha)), "\n")
