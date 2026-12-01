# 第 25 章复算：含组合检验的闭合检验程序
# 运行环境：R 4.6.0（2026-11-05 实际运行）
# 依赖：base R + mvtnorm（仅用于 K=4 Pocock 边界的多元正态积分）
# 说明：closure 数值例子与 LW 轨迹均为教学构造，不是原书数据。

simes <- function(p) {
  m <- length(p)
  min(sort(p) * m / seq_len(m))
}

invnorm <- function(p, w) {
  1 - pnorm(sum(w * qnorm(1 - p)))
}

alpha <- 0.025
w <- c(0.6, 0.8)

cat("== 25.1 闭合检验数值例子（教学构造）==\n")
P <- matrix(c(0.01, 0.20, 0.03,
               0.04, 0.30, 0.50), nrow = 3, byrow = FALSE)
dimnames(P) <- list(c("H1", "H2", "H3"), c("stage1", "stage2"))
print(P)

sets <- list("1" = 1, "2" = 2, "3" = 3,
             "12" = c(1, 2), "13" = c(1, 3),
             "23" = c(2, 3), "123" = c(1, 2, 3))
res <- data.frame(J = character(), m = integer(),
                  P1 = numeric(), P2 = numeric(), C = numeric(),
                  reject = logical(), stringsAsFactors = FALSE)
for (nm in names(sets)) {
  idx <- sets[[nm]]
  ps <- apply(P[idx, , drop = FALSE], 2, simes)
  cc <- invnorm(ps, w)
  res <- rbind(res, data.frame(J = nm, m = length(idx),
                               P1 = ps[1], P2 = ps[2], C = cc,
                               reject = cc <= alpha,
                               stringsAsFactors = FALSE))
}
print(res, row.names = FALSE, digits = 7)

cat("\n调整 P 值与元素判定：\n")
for (j in 1:3) {
  idx <- grep(as.character(j), names(sets), fixed = TRUE)
  cat(sprintf("H%d: adjusted p = %.7f; sets = %s; reject = %s\n",
              j, max(res$C[idx]), paste(res$J[idx], collapse = ","),
              ifelse(max(res$C[idx]) <= alpha, "TRUE", "FALSE")))
}

cat("\n== 25.2 反卡方提前停止 ==\n")
c2 <- exp(-qchisq(1 - alpha, 4) / 2)
cat(sprintf("chi2_4(0.975) = %.6f; c2 = exp(-./2) = %.9f\n",
            qchisq(1 - alpha, 4), c2))
cat(sprintf("-log10(c2) = %.6f\n", -log10(c2)))
for (pair in list(c(0.002, 0.003), c(0.002, 0.020))) {
  cat(sprintf("P1^(1)=%.3f, P12^(1)=%.3f: products with stage2=1 are %.6f and %.6f; both inevitable? %s\n",
              pair[1], pair[2], pair[1], pair[2],
              ifelse(pair[2] <= c2, "yes", "no")))
}

cat("\n== 25.3 反正态为何不能保证提前拒绝 ==\n")
w2 <- c(1 / sqrt(2), 1 / sqrt(2))
for (p2 in c(0.001, 0.5, 0.8, 1)) {
  cc <- invnorm(c(0.002, p2), w2)
  cat(sprintf("P1^(1)=0.002, P1^(2)=%.3f: C = %.6f\n", p2, cc))
}

cat("\n== 25.4 Lehmacher-Wassmer 期中拒绝（教学构造）==\n")
library(mvtnorm)
K <- 4
tt <- (1:K) / K
Sigma <- outer(tt, tt, function(a, b) sqrt(pmin(a, b) / pmax(a, b)))
pocock_alpha <- function(b) {
  1 - pmvnorm(lower = rep(-Inf, K), upper = rep(b, K),
              mean = rep(0, K), sigma = Sigma,
              algorithm = Miwa())[1]
}
b <- uniroot(function(x) pocock_alpha(x) - alpha,
             c(2.30, 2.40), tol = 1e-12)$root
cat(sprintf("Pocock boundary b = %.9f; alpha check = %.9f\n",
            b, pocock_alpha(b)))

Z <- list(
  "1"   = c(1.0, 2.8, 1.0, 0.5),
  "2"   = c(0.4, 1.0, 1.8, 1.0),
  "3"   = c(1.0, 1.5, 1.0, 0.8),
  "12"  = c(1.2, 2.0, 1.5, 0.5),
  "13"  = c(1.1, 2.2, 1.2, 0.5),
  "23"  = c(0.8, 1.4, 1.6, 1.0),
  "123" = c(1.3, 2.1, 1.4, 0.5)
)
lw <- data.frame(J = character(), stage = integer(), Zcum = numeric(),
                 stringsAsFactors = FALSE)
for (nm in names(Z)) {
  cum <- cumsum(0.5 * Z[[nm]]) / sqrt(cumsum(rep(0.25, K)))
  cat(sprintf("H%s: %s; crossed at %s\n", nm,
              paste(sprintf("%.4f", cum), collapse = " "),
              paste(which(cum >= b), collapse = ",")))
  lw <- rbind(lw, data.frame(J = nm, stage = 1:K, Zcum = cum,
                             stringsAsFactors = FALSE))
}

cat("\n每个分析时点被拒绝的交集与元素假设：\n")
for (k in 1:K) {
  crossed <- names(Z)[vapply(names(Z), function(nm) {
    cum <- cumsum(0.5 * Z[[nm]]) / sqrt(cumsum(rep(0.25, K)))
    any(cum[1:k] >= b)
  }, logical(1))]
  elem <- character()
  for (j in c("1", "2", "3")) {
    containing <- names(Z)[vapply(names(Z), function(nm) {
      grepl(j, nm, fixed = TRUE)
    }, logical(1))]
    if (all(containing %in% crossed)) elem <- c(elem, j)
  }
  cat(sprintf("k=%d: crossed = {%s}; elementary = {%s}\n",
              k, paste(crossed, collapse = ","), paste(elem, collapse = ",")))
}

# ---------- 导出图数据 ----------
dir.create("data", showWarnings = FALSE)
write.csv(res, "data/ch25-closure.csv", row.names = FALSE)
write.csv(lw, "data/ch25-lw.csv", row.names = FALSE)

fmt <- function(x, d = 9) paste(sprintf(paste0("%.", d, "f"), x), collapse = ",")
js <- c(
  "window.CH25 = {",
  sprintf("  alpha: %.6f, weights: [%.6f, %.6f], c2: %.9f, b: %.9f,", alpha, w[1], w[2], c2, b),
  sprintf("  example: {p: [[%.4f,%.4f],[%.4f,%.4f],[%.4f,%.4f]], sets: [\"%s\"], m: [%s], p1: [%s], p2: [%s], C: [%s], adjusted: [%s]},",
          P[1,1], P[1,2], P[2,1], P[2,2], P[3,1], P[3,2],
          paste(res$J, collapse = "\",\""), paste(res$m, collapse = ","),
          fmt(res$P1, 4), fmt(res$P2, 4), fmt(res$C, 9),
          fmt(c(max(res$C[grep("1", res$J, fixed = TRUE)]),
                max(res$C[grep("2", res$J, fixed = TRUE)]),
                max(res$C[grep("3", res$J, fixed = TRUE)])), 9)),
  sprintf("  lw: {sets: [\"%s\"], Z: {", paste(names(Z), collapse = "\",\"")),
  paste(sprintf("    \"%s\": [%s]", names(Z), vapply(Z, fmt, character(1), d = 1)), collapse = ",\n"),
  "  }}",
  "};"
)
writeLines(js, "assets/ch25-data.js")
cat("\n已写出 data/ch25-closure.csv、data/ch25-lw.csv 与 assets/ch25-data.js\n")
