# 第 27 章复算：自适应多组多阶段 Ⅲ 期试验 (MAMS)
# 运行环境：R 4.6.0（2026-11-05 实际运行）
# 依赖：base R。
# 说明：表 27.1/27.2 的分阶段 Z/P 值取自原书示例（印刷页 500）；
#       交集 Dunnett/Simes 检验、累积 Z、调整后 Z 均由本脚本按原书公式复算。
#       表 27.4/27.6/27.9 的调整后 Z 与书中数值逐项核对（四舍五入到 3 位）。

## ---- 0. 工具函数 ----
pd_eq <- function(k, c, rho = 0.5) {
  if (k == 1) return(pnorm(c, lower.tail = FALSE))
  f <- function(u) dnorm(u) * pnorm((c - sqrt(rho) * u) / sqrt(1 - rho))^k
  1 - integrate(f, -9, 9, rel.tol = 1e-11, subdivisions = 1000)$value
}

simes <- function(p) min(sort(p) * length(p) / seq_along(p))

## 给定分阶段 Z 矩阵与每阶段仍在试验中的治疗集合，计算：
## arr = 仅用本阶段数据的交集 Z；cum = 等权反正态累积 Z；
## adj = 对每个元素假设取 min_{I ∋ j} 的调整后 Z。
calc_tab <- function(Z, remaining, K, method = c("dunnett", "simes")) {
  method <- match.arg(method)
  Jn <- nrow(Z)
  subs <- unlist(lapply(seq_len(Jn), function(m) combn(seq_len(Jn), m, simplify = FALSE)),
                 recursive = FALSE)
  arr <- matrix(NA_real_, length(subs), K)
  for (k in seq_len(K)) {
    rem <- remaining[[k]]
    for (i in seq_along(subs)) {
      J <- intersect(subs[[i]], rem)
      if (!length(J)) next
      zz <- Z[J, k]
      if (anyNA(zz)) next
      arr[i, k] <- if (method == "dunnett") {
        qnorm(1 - pd_eq(length(J), max(zz)))
      } else {
        qnorm(1 - simes(pnorm(zz, lower.tail = FALSE)))
      }
    }
  }
  cum <- arr
  for (k in 2:K) {
    for (i in seq_along(subs)) {
      v <- arr[i, 1:k]; ok <- !is.na(v)
      if (any(ok)) cum[i, k] <- sum(v[ok]) / sqrt(sum(ok))
    }
  }
  adj <- matrix(NA_real_, Jn, K)
  for (k in seq_len(K)) {
    for (j in seq_len(Jn)) {
      if (!(j %in% remaining[[k]])) next
      idx <- which(vapply(subs, function(J) j %in% J, logical(1)))
      v <- cum[idx, k]; v <- v[!is.na(v)]
      if (length(v)) adj[j, k] <- min(v)
    }
  }
  list(subs = subs, arr = arr, cum = cum, adj = adj)
}

## ---- 1. 示例 1：J=5, K=4 ----
Z <- matrix(NA_real_, 5, 4)
Z[1, ] <- c(-0.060, 0.270, NA, NA)
Z[2, ] <- c( 1.129, 0.866, 1.461, -0.265)
Z[3, ] <- c( 0.813, 1.054, 2.724,  1.860)
Z[4, ] <- c( 2.401, 2.651, NA, NA)
Z[5, ] <- c( 2.998, NA, NA, NA)

remaining <- list(1:5, 1:4, c(2, 3), c(2, 3))
D <- calc_tab(Z, remaining, 4, "dunnett")

## Simes 分析中治疗 4 在阶段 3 继续观测
Zs <- Z; Zs[4, 3] <- 1.444
remaining_s <- list(1:5, 1:4, c(2, 3, 4), c(2, 3))
S <- calc_tab(Zs, remaining_s, 4, "simes")

b <- 2.024 * (1:4 / 4)^(-1 / 2)
a <- 3.410 * (1:4 / 4)^(1 / 2) - 1.386 * (1:4 / 4)^(-1 / 2)
## 书中表 27.4 展示的是四舍五入后的边界；精确公式给 b1=4.048、a1=-1.067。
b_show <- c(4.049, 2.863, 2.337, 2.024)
a_show <- c(-1.068, 0.451, 1.353, 2.024)

cat("== 27.2 示例 1：边界 ==\n")
cat(sprintf("b = %s\n", paste(sprintf("%.6f", b), collapse = ", ")))
cat(sprintf("a = %s\n", paste(sprintf("%.6f", a), collapse = ", ")))

cat("\n== 27.2.2 阶段 1 Dunnett 示例 ==\n")
cat(sprintf("P_D(3, 1.129) = %.9f, Z = %.9f\n",
            pd_eq(3, 1.129), qnorm(1 - pd_eq(3, 1.129))))
cat(sprintf("调整后 Z: T2=%.3f, T3=%.3f, T4=%.3f, T5=%.3f\n",
            D$adj[2, 1], D$adj[3, 1], D$adj[4, 1], D$adj[5, 1]))

cat("\n== 27.2 表 27.4 Dunnett 调整后 Z ==\n")
print(round(D$adj, 3))

cat("\n== 27.2 表 27.6 Simes 调整后 Z ==\n")
print(round(S$adj, 3))

cat("\n== 27.2 Simes 阶段 1 示例 ==\n")
cat(sprintf("P_{1,2} = %.9f, Z = %.9f\n", min(2 * 0.1294, 0.5239),
            qnorm(1 - min(2 * 0.1294, 0.5239))))
cat(sprintf("P_{1,2,3} = %.9f, Z = %.9f\n",
            min(3 * 0.1294, 1.5 * 0.2081, 0.5239),
            qnorm(1 - min(3 * 0.1294, 1.5 * 0.2081, 0.5239))))

cat("\n== 27.2 关键决策 ==\n")
cat(sprintf("Stage 2: Z4,2 = %.3f vs b2 = %.3f -> %s\n",
            D$adj[4, 2], b[2], ifelse(D$adj[4, 2] > b[2], "reject H4", "continue")))
cat(sprintf("Stage 2: Z1,2 = %.3f vs a2 = %.3f -> %s\n",
            D$adj[1, 2], a[2], ifelse(D$adj[1, 2] < a[2], "drop T1", "continue")))
cat(sprintf("Stage 4: Z3,4 = %.3f vs b4 = %.3f -> %s\n",
            D$adj[3, 4], b[4], ifelse(D$adj[3, 4] > b[4], "reject H3", "continue")))
cat(sprintf("Stage 4: Z2,4 = %.3f vs b4 = %.3f -> %s\n",
            D$adj[2, 4], b[4], ifelse(D$adj[2, 4] > b[4], "reject H2", "not reject")))
cat(sprintf("Simes Stage 2: Z4,2 = %.3f vs b2 = %.3f -> %s\n",
            S$adj[4, 2], b[2], ifelse(S$adj[4, 2] > b[2], "reject H4", "continue")))
cat(sprintf("Simes Stage 3: Z4,3 = %.3f vs b3 = %.3f -> %s\n",
            S$adj[4, 3], b[3], ifelse(S$adj[4, 3] > b[3], "reject H4", "continue")))
cat(sprintf("Simes Stage 4: Z3,4 = %.3f vs b4 = %.3f -> %s\n",
            S$adj[3, 4], b[4], ifelse(S$adj[3, 4] > b[4], "reject H3", "continue")))
cat(sprintf("Simes Stage 4: Z2,4 = %.3f vs b4 = %.3f -> %s\n",
            S$adj[2, 4], b[4], ifelse(S$adj[2, 4] > b[4], "reject H2", "not reject")))

## ---- 2. 示例 2：加入治疗 3 ----
Z2 <- matrix(NA_real_, 3, 3)
Z2[1, ] <- c(-0.098, -0.685, NA)
Z2[2, ] <- c( 0.862,  0.864, 2.048)
Z2[3, ] <- c( NA,     1.615, 2.125)
E2 <- calc_tab(Z2, list(1:2, 1:3, c(2, 3)), 3, "dunnett")
b3 <- c(3.471, 2.454, 2.004)
a3 <- c(-0.421, 1.078, 2.004)

cat("\n== 27.3 示例 2：边界 ==\n")
cat(sprintf("b = %s\n", paste(sprintf("%.3f", b3), collapse = ", ")))
cat(sprintf("a = %s\n", paste(sprintf("%.3f", a3), collapse = ", ")))
cat("\n== 27.3 表 27.9 调整后 Z ==\n")
print(round(E2$adj, 3))
cat(sprintf("H3 final: unadjusted Z_{3},3 = %.3f; adjusted = %.3f; b3 = %.3f; diff = %.3f\n",
            2.645, E2$adj[3, 3], b3[3], 2.645 - E2$adj[3, 3]))

## ---- 3. 导出数据 ----
dir.create("data", showWarnings = FALSE)
fmt <- function(x, d = 6) ifelse(is.na(x), "NA", sprintf(paste0("%.", d, "f"), x))
lab <- function(J) paste0("{", paste(J, collapse = ","), "}")

subtab <- data.frame(
  I = vapply(D$subs, lab, character(1)),
  m = lengths(D$subs),
  Z1 = fmt(D$arr[, 1]), C1 = fmt(D$cum[, 1]),
  Z2 = fmt(D$arr[, 2]), C2 = fmt(D$cum[, 2]),
  Z3 = fmt(D$arr[, 3]), C3 = fmt(D$cum[, 3]),
  Z4 = fmt(D$arr[, 4]), C4 = fmt(D$cum[, 4]),
  stringsAsFactors = FALSE
)
write.csv(subtab, "data/ch27-dunnett.csv", row.names = FALSE)

subtab_s <- data.frame(
  I = vapply(S$subs, lab, character(1)),
  m = lengths(S$subs),
  Z1 = fmt(S$arr[, 1]), C1 = fmt(S$cum[, 1]),
  Z2 = fmt(S$arr[, 2]), C2 = fmt(S$cum[, 2]),
  Z3 = fmt(S$arr[, 3]), C3 = fmt(S$cum[, 3]),
  Z4 = fmt(S$arr[, 4]), C4 = fmt(S$cum[, 4]),
  stringsAsFactors = FALSE
)
write.csv(subtab_s, "data/ch27-simes.csv", row.names = FALSE)

adj <- data.frame(
  treatment = 1:5,
  D1 = fmt(D$adj[, 1], 3), D2 = fmt(D$adj[, 2], 3), D3 = fmt(D$adj[, 3], 3), D4 = fmt(D$adj[, 4], 3),
  S1 = fmt(S$adj[, 1], 3), S2 = fmt(S$adj[, 2], 3), S3 = fmt(S$adj[, 3], 3), S4 = fmt(S$adj[, 4], 3)
)
write.csv(adj, "data/ch27-adjusted.csv", row.names = FALSE)

ex2 <- data.frame(
  I = vapply(E2$subs, lab, character(1)),
  Z1 = fmt(E2$arr[, 1]), C1 = fmt(E2$cum[, 1]),
  Z2 = fmt(E2$arr[, 2]), C2 = fmt(E2$cum[, 2]),
  Z3 = fmt(E2$arr[, 3]), C3 = fmt(E2$cum[, 3]),
  stringsAsFactors = FALSE
)
write.csv(ex2, "data/ch27-ex2.csv", row.names = FALSE)

write.csv(data.frame(k = 1:4, b = fmt(b), a = fmt(a)),
          "data/ch27-boundaries.csv", row.names = FALSE)

## ---- 4. JS 数据 ----
jsnum <- function(x, d = 6) ifelse(is.na(x), "null", sprintf(paste0("%.", d, "f"), x))
jsvec <- function(x, d = 6) paste0("[", paste(jsnum(x, d), collapse = ","), "]")
jsstr <- function(x) paste0('"', x, '"')

subs_js <- paste(vapply(seq_along(D$subs), function(i) {
  sprintf('{label:%s,members:[%s],D:%s,S:%s}',
          jsstr(lab(D$subs[[i]])),
          paste(D$subs[[i]], collapse = ","),
          jsvec(D$cum[i, ], 3),
          jsvec(S$cum[i, ], 3))
}, character(1)), collapse = ",")

paths <- function(M) {
  paste(vapply(1:5, function(j) {
    pts <- which(!is.na(M[j, ]))
    sprintf('{j:%d,pts:[%s]}', j,
            paste(sprintf("[%d,%.3f]", pts, M[j, pts]), collapse = ","))
  }, character(1)), collapse = ",")
}

js <- c(
  "window.CH27 = {",
  "  alpha: 0.025,",
  sprintf("  b: %s, a: %s,", jsvec(b_show, 3), jsvec(a_show, 3)),
  sprintf("  b3: %s, a3: %s,", jsvec(b3, 3), jsvec(a3, 3)),
  sprintf("  z: {1:%s,2:%s,3:%s,4:%s,5:%s},",
          jsvec(Z[1, ], 3), jsvec(Z[2, ], 3), jsvec(Z[3, ], 3),
          jsvec(Z[4, ], 3), jsvec(Z[5, ], 3)),
  sprintf("  p: {1:%s,2:%s,3:%s,4:%s,5:%s},",
          jsvec(pnorm(Z[1, ], lower.tail = FALSE), 4),
          jsvec(pnorm(Z[2, ], lower.tail = FALSE), 4),
          jsvec(pnorm(Z[3, ], lower.tail = FALSE), 4),
          jsvec(pnorm(Z[4, ], lower.tail = FALSE), 4),
          jsvec(pnorm(Z[5, ], lower.tail = FALSE), 4)),
  sprintf("  adjD: [%s],", paths(D$adj)),
  sprintf("  adjS: [%s],", paths(S$adj)),
  sprintf("  subsets: [%s],", subs_js),
  sprintf("  ex2: {z:{1:%s,2:%s,3:%s}, adj:{%s}, b:%s, a:%s},",
          jsvec(Z2[1, ], 3), jsvec(Z2[2, ], 3), jsvec(Z2[3, ], 3),
          paste(vapply(1:3, function(j) sprintf("%d:%s", j, jsvec(E2$adj[j, ], 3)), character(1)), collapse = ","),
          jsvec(b3, 3), jsvec(a3, 3)),
  sprintf("  ex2subs: [%s],", paste(vapply(seq_along(E2$subs), function(i) {
    sprintf('{label:%s,C:%s}', jsstr(lab(E2$subs[[i]])), jsvec(E2$cum[i, ], 3))
  }, character(1)), collapse = ",")),
  sprintf("  notes: {pd123:%.9f, simes12:%.9f, simes123:%.9f, h3unadj:%.3f, h3adj:%.3f, diff:%.3f},",
          pd_eq(3, 1.129), min(2 * 0.1294, 0.5239),
          min(3 * 0.1294, 1.5 * 0.2081, 0.5239), 2.645, E2$adj[3, 3], 2.645 - E2$adj[3, 3]),
  sprintf("  cum: {maxN:388, avgN:343, power:0.647, swMaxN:448, swAvgN:424, swPower:0.592}"),
  "};"
)
writeLines(js, "assets/ch27-data.js")
cat("\n已写出 data/ch27-dunnett.csv、data/ch27-simes.csv、data/ch27-adjusted.csv、data/ch27-ex2.csv、data/ch27-boundaries.csv 与 assets/ch27-data.js\n")
