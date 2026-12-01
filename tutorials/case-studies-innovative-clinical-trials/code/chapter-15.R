#!/usr/bin/env Rscript
# 第 15 章 R 复算：贝叶斯最优区间设计（BOIN）
# 数据来源：Case Studies in Innovative Clinical Trials (2024), Chapter 15,
# 印刷 248-273 / PDF 259-284；译本 chapter23.html。
#
# 本章给出了边界公式、示例 1-4、表 15.2/15.10/15.11 与模拟设定。
# 本脚本：
#   (1) 用式 (4)、(16)、(17) 复算示例 1-4 的 lambda*；
#   (2) 复算表 15.2 的 alpha 分量与约束最小化；
#   (3) 复算表 15.10 的剔除后验概率与表 15.11 的决策阈值；
#   (4) 用 base R 写一个教学版 BOIN 模拟（PAVA + 剔除 + 决策），
#       评估正确 MTD、无 MTD、平均样本、平均 DLT、高于真 MTD 的暴露。
#
# 重要说明：本机未安装 BOIN 包。第 (4) 部分是教学实现，按书中规则
# 手写，不冒充 BOIN::get.boundary / BOIN::select.mtd 的输出；数值仅用于
# 理解运行特性，不能当成监管模拟报告。
#
# 运行：Rscript code/chapter-15.R

cat("============================================================\n")
cat("第 15 章 R 复算：贝叶斯最优区间设计（BOIN）\n")
cat("============================================================\n\n")

phi  <- 0.25
phi1 <- 0.15
phi2 <- 0.35

# ------------------------------------------------------------
# 1. 边界公式：式 (4)、(16)、(17)
# ------------------------------------------------------------
cat("## 1. 示例 1-4 的 lambda*（n=3, phi=.25, phi1=.15, phi2=.35）\n")

ystar <- function(n, phi, phi1, p0, p1) {
  (n * log((1 - phi1) / (1 - phi)) + log(p1 / p0)) /
    log((phi * (1 - phi1)) / (phi1 * (1 - phi)))
}
y2star <- function(n, phi, phi2, p0, p2) {
  (n * log((1 - phi) / (1 - phi2)) + log(p0 / p2)) /
    log((phi2 * (1 - phi)) / (phi * (1 - phi2)))
}

priors <- list(
  `示例 1 (1/3,1/3,1/3)` = c(1/3, 1/3, 1/3),
  `示例 2 (0.3,0.3,0.4)` = c(0.30, 0.30, 0.40),
  `示例 3 (0.25,0.50,0.25)` = c(0.25, 0.50, 0.25),
  `示例 4 (0.25,0.25,0.50)` = c(0.25, 0.25, 0.50)
)
n_j <- 3

boundary_tab <- do.call(rbind, lapply(names(priors), function(nm) {
  pr <- priors[[nm]]
  y1 <- ystar(n_j, phi, phi1, pr[1], pr[2])
  y2 <- y2star(n_j, phi, phi2, pr[1], pr[3])
  data.frame(example = nm, y1 = y1, lambda1 = y1 / n_j,
             y2 = y2, lambda2 = y2 / n_j, stringsAsFactors = FALSE)
}))
print(boundary_tab, row.names = FALSE, digits = 5)

cat("\n检查约束 lambda1 <= lambda2：\n")
for (i in seq_len(nrow(boundary_tab))) {
  ok <- boundary_tab$lambda1[i] <= boundary_tab$lambda2[i]
  cat(sprintf("  %s: %.5f <= %.5f ? %s\n",
              boundary_tab$example[i], boundary_tab$lambda1[i],
              boundary_tab$lambda2[i], ifelse(ok, "是", "否（须约束最小化）")))
}
cat("\n要点：示例 2-4 的点估计违反约束；不能直接拿来定边界。\n\n")

# ------------------------------------------------------------
# 2. 表 15.2：alpha 分量（n=3，离散二项 CDF）
# ------------------------------------------------------------
cat("## 2. 表 15.2 的 alpha 分量（n=3；k 为 floor(n*lambda)）\n")

alpha1 <- function(k, pr, n, phi, phi1) {
  pr[1] * pbinom(k, n, phi) - pr[2] * pbinom(k, n, phi1)
}
alpha2 <- function(k, pr, n, phi, phi2) {
  pr[3] * pbinom(k, n, phi2) - pr[1] * pbinom(k, n, phi)
}

# k = -1,0,1,2,3 对应 (-inf,0), [0,1/3), [1/3,2/3), [2/3,1), [1,inf)
k_vals <- -1:n_j
alpha_tab <- data.frame(
  k = k_vals,
  alpha1 = sapply(k_vals, alpha1, priors[[1]], n_j, phi, phi1),
  alpha2 = sapply(k_vals, alpha2, priors[[1]], n_j, phi, phi2)
)
print(alpha_tab, row.names = FALSE, digits = 4)

cat("\n说明：alpha 可以为负，它是两个加权 CDF 之差，不是概率；\n")
cat("加上 pi0+pi1 后才是式 (13) 的错误决策概率。\n\n")

# ------------------------------------------------------------
# 3. 约束最小化：枚举 k1 <= k2
# ------------------------------------------------------------
cat("## 3. 示例 1-4 的约束最小化（k1 <= k2 对应 lambda1 <= lambda2）\n")

constraint_tab <- do.call(rbind, lapply(names(priors), function(nm) {
  pr <- priors[[nm]]
  best <- Inf; best_k1 <- NA; best_k2 <- NA
  for (k1 in k_vals) {
    for (k2 in k_vals) {
      if (k1 > k2) next
      val <- alpha1(k1, pr, n_j, phi, phi1) +
        alpha2(k2, pr, n_j, phi, phi2) + pr[1] + pr[2]
      if (val < best - 1e-12) {
        best <- val; best_k1 <- k1; best_k2 <- k2
      }
    }
  }
  data.frame(example = nm, k1 = best_k1, k2 = best_k2,
             lambda_interval = sprintf("[%s/n, %s/n)", best_k1, best_k1 + 1),
             min_error = best, stringsAsFactors = FALSE)
}))
print(constraint_tab, row.names = FALSE, digits = 5)
cat("\n与书中对比：示例 1/2/3/4 的约束最小值应为 .5535/.5256/.4599/.4838。\n\n")

# 分别最小化 alpha1、alpha2（不约束），解释违反约束的来源
cat("分别最小化的 alpha 最小值（不约束）：\n")
for (nm in names(priors)) {
  pr <- priors[[nm]]
  a1 <- sapply(k_vals, alpha1, pr, n_j, phi, phi1)
  a2 <- sapply(k_vals, alpha2, pr, n_j, phi, phi2)
  cat(sprintf("  %s: min alpha1=%.4f (k=%d), min alpha2=%.4f (k=%d)\n",
              nm, min(a1), k_vals[which.min(a1)], min(a2), k_vals[which.min(a2)]))
}
cat("\n")

# ------------------------------------------------------------
# 4. 表 15.10：剔除后验 P(p > phi | m) 与阈值
# ------------------------------------------------------------
cat("## 4. 表 15.10 的剔除规则：P(p>phi | m) ~ Beta(m+1, n-m+1)\n")
postprob <- function(m, n, phi) 1 - pbeta(phi, m + 1, n - m + 1)

for (n in c(3, 6, 9, 12, 15)) {
  ps <- sapply(0:n, postprob, n = n, phi = phi)
  hit <- which(ps > 0.95)
  m_trigger <- if (length(hit)) min(hit) - 1 else NA
  cat(sprintf("n=%2d: ", n))
  if (!is.na(m_trigger) && m_trigger > 0) {
    cat(sprintf("m=%d 时 P=%.4f（不剔除）；m=%d 时 P=%.4f（剔除）\n",
                m_trigger - 1, ps[m_trigger], m_trigger, ps[m_trigger + 1]))
  } else if (!is.na(m_trigger)) {
    cat(sprintf("m=0 时 P=%.4f（剔除）\n", ps[1]))
  } else {
    cat("0.95 阈值未达到\n")
  }
}
cat("\n注意 n=3、m=2 的 P=0.9492，严格小于 0.95，不触发剔除。\n\n")

# n=3 的逐格表
cat("n=3 的后验概率逐格：\n")
print(data.frame(m = 0:3, P = sapply(0:3, postprob, n = 3, phi = phi),
                 eliminate = sapply(0:3, postprob, n = 3, phi = phi) > 0.95),
      row.names = FALSE, digits = 4)
cat("\n")

# ------------------------------------------------------------
# 5. 表 15.11：非信息性先验下的决策/剔除阈值
# ------------------------------------------------------------
cat("## 5. 表 15.11 的决策阈值（phi=.25, phi1=.15, phi2=.35）\n")
lam1 <- ystar(n_j, phi, phi1, 1/3, 1/3) / n_j
lam2 <- y2star(n_j, phi, phi2, 1/3, 1/3) / n_j
cat(sprintf("非信息性先验：lambda1*=%.5f, lambda2*=%.5f\n\n", lam1, lam2))

N <- 15
thr <- do.call(rbind, lapply(seq(3, N, by = 3), function(n) {
  m <- 0:n
  phat <- m / n
  esc_max <- max(m[phat <= lam1])
  deesc_min <- if (any(phat > lam2)) min(m[phat > lam2]) else NA
  elim_min <- if (any(sapply(m, postprob, n = n, phi = phi) > 0.95))
    min(m[sapply(m, postprob, n = n, phi = phi) > 0.95]) else NA
  data.frame(n = n, escalate_if_m_le = esc_max,
             deescalate_if_m_ge = deesc_min,
             eliminate_if_m_ge = elim_min)
}))
print(thr, row.names = FALSE)

cat("\n核对书中表 15.11：\n")
print(data.frame(n = c(3, 6, 9, 12, 15), 递增若m小于等于 = c(0, 1, 1, 2, 2),
                 递减若m大于等于 = c(1, 2, 3, 4, 5),
                 剔除若m大于等于 = c(3, 4, 5, 6, 7)),
      row.names = FALSE)
cat("\n")

# ------------------------------------------------------------
# 6. 教学版 BOIN 模拟（base R；非 BOIN 包）
# ------------------------------------------------------------
cat("## 6. 教学版 BOIN 模拟（每情景 1000 次试验，J=5，队列 3，Nmax=15）\n")
cat("规则：E/D/R 按 lambda1/lambda2；剔除用 Beta(1,1) 后验 P(p>phi)>0.95；\n")
cat("MTD 选择用 PAVA 保序估计，取最接近 phi 的剂量；并列按书中规则。\n")
cat("这是教学实现，不是 BOIN 包输出，也不是任何真实试验的复现。\n\n")

pava <- function(y, n) {
  ok <- n > 0
  yy <- y[ok] / n[ok]
  w <- n[ok]
  blocks <- list()
  for (i in seq_along(yy)) {
    blocks[[length(blocks) + 1]] <- list(value = yy[i], w = w[i], idx = i)
    while (length(blocks) >= 2) {
      b2 <- blocks[[length(blocks)]]
      b1 <- blocks[[length(blocks) - 1]]
      if (b1$value <= b2$value) break
      merged <- list(
        value = (b1$value * b1$w + b2$value * b2$w) / (b1$w + b2$w),
        w = b1$w + b2$w,
        idx = c(b1$idx, b2$idx)
      )
      blocks <- blocks[-c(length(blocks) - 1, length(blocks))]
      blocks[[length(blocks) + 1]] <- merged
    }
  }
  fit <- numeric(length(yy))
  for (b in blocks) fit[b$idx] <- b$value
  out <- rep(NA_real_, length(y))
  out[ok] <- fit
  out
}

select_mtd <- function(n, y, phi) {
  fit <- pava(y, n)
  dosed <- which(n > 0)
  if (!length(dosed)) return(NA_integer_)
  fit <- fit[dosed]
  d <- abs(fit - phi)
  cand <- dosed[which(d <= min(d) + 1e-12)]
  if (length(cand) == 1) return(cand)
  # 并列规则：低于 phi 选最高，高于 phi 选最低；恰等于 phi 预先选最高
  target <- fit[dosed == cand[1]]
  if (target < phi) return(max(cand))
  if (target > phi) return(min(cand))
  max(cand)
}

run_boin <- function(p, phi, phi1, phi2, J = 5, cohort = 3, Nmax = 15,
                     lam1, lam2, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  n <- integer(J); m <- integer(J); elim <- rep(FALSE, J)
  current <- 1L
  total_n <- 0L; total_dlt <- 0L; above <- 0L
  true_mtd <- max(which(p <= phi))
  for (cohort_i in seq_len(Nmax / cohort)) {
    active <- which(!elim)
    if (!length(active)) break
    if (!(current %in% active)) {
      lower <- active[active < current]
      if (!length(lower)) break
      current <- max(lower)
    }
    # 治疗当前队列
    n[current] <- n[current] + cohort
    dlt <- rbinom(1, cohort, p[current])
    m[current] <- m[current] + dlt
    total_n <- total_n + cohort
    total_dlt <- total_dlt + dlt
    if (current > true_mtd) above <- above + cohort

    # 剔除检查（只对累积 n>=3 的剂量）
    for (d in which(!elim)) {
      if (n[d] >= 3 && postprob(m[d], n[d], phi) > 0.95) {
        elim[d:J] <- TRUE
        break
      }
    }
    if (elim[current]) {
      active <- which(!elim)
      if (!length(active)) break
      lower <- active[active < current]
      if (!length(lower)) break
      current <- max(lower)
      next
    }

    # 决策
    active <- which(!elim)
    phat <- m[current] / n[current]
    if (current == max(active)) {
      if (phat > lam2 && any(active < current)) {
        current <- max(active[active < current])
      }
    } else if (current == min(active)) {
      if (phat <= lam1 && any(active > current)) {
        current <- min(active[active > current])
      }
    } else {
      if (phat <= lam1) {
        current <- min(active[active > current])
      } else if (phat > lam2) {
        current <- max(active[active < current])
      }
    }
  }
  selected <- select_mtd(n, m, phi)
  if (!length(which(!elim))) selected <- NA_integer_
  c(selected = selected, n = total_n, dlt = total_dlt, above = above,
    eliminated_all = as.integer(!length(which(!elim))))
}

scenarios <- list(
  `balanced（.05,.12,.20,.30,.45）` = c(.05, .12, .20, .30, .45),
  `plateau（.04,.10,.22,.34,.48）`  = c(.04, .10, .22, .34, .48),
  `toxic（.10,.22,.36,.50,.65）`    = c(.10, .22, .36, .50, .65)
)
Rsim <- 1000

sim_tab <- do.call(rbind, lapply(names(scenarios), function(nm) {
  p <- scenarios[[nm]]
  true_mtd <- max(which(p <= phi))
  res <- replicate(Rsim, run_boin(p, phi, phi1, phi2,
                                  lam1 = lam1, lam2 = lam2,
                                  seed = NULL))
  sel <- res["selected", ]
  no_mtd <- is.na(sel) | res["eliminated_all", ] == 1
  correct <- mean(sel == true_mtd, na.rm = TRUE)
  # 若所有剂量被剔除，书中按“无 MTD”报告；下面的 correct 仍按选择结果算
  data.frame(
    scenario = nm,
    true_MTD = true_mtd,
    P_correct = correct,
    P_no_MTD = mean(no_mtd),
    mean_N = mean(res["n", ]),
    mean_DLT_rate = mean(res["dlt", ] / res["n", ]),
    mean_above_MTD_patients = mean(res["above", ]),
    stringsAsFactors = FALSE
  )
}))
print(sim_tab, row.names = FALSE, digits = 3)
cat("\n读法：balanced/plateau 的正确选择率只是教学实现的结果；\n")
cat("与图 15.3 的 600 次模拟不必逐位相同（随机种子/实现细节不同）。\n")
cat("toxic 情景的过量暴露最高，说明运行特性要看正确 MTD、无 MTD、样本与暴露，\n")
cat("不能只看「试验是否完成」。\n\n")

# ------------------------------------------------------------
# 7. 一个固定种子的单次试验轨迹（帮助理解决策/剔除）
# ------------------------------------------------------------
cat("## 7. 单次试验轨迹（balanced 情景，固定种子 20261108）\n")
set.seed(20261108)
p <- scenarios[[1]]
n <- integer(5); m <- integer(5); elim <- rep(FALSE, 5); current <- 1L
for (cohort_i in 1:5) {
  active <- which(!elim)
  if (!length(active)) break
  if (!(current %in% active)) {
    lower <- active[active < current]
    if (!length(lower)) break
    current <- max(lower)
  }
  n[current] <- n[current] + 3
  dlt <- rbinom(1, 3, p[current]); m[current] <- m[current] + dlt
  cat(sprintf("队列 %d：剂量 %d，本队列 %d/3 DLT，累积 %d/%d (%.3f)\n",
              cohort_i, current, dlt, m[current], n[current],
              m[current] / n[current]))
  for (d in which(!elim)) {
    if (n[d] >= 3 && postprob(m[d], n[d], phi) > 0.95) {
      cat(sprintf("  剔除剂量 %d 及以上（P=%.4f）\n", d, postprob(m[d], n[d], phi)))
      elim[d:5] <- TRUE; break
    }
  }
  if (elim[current]) {
    active <- which(!elim)
    if (!length(active)) { cat("  所有剂量被剔除，终止。\n"); break }
    lower <- active[active < current]
    if (!length(lower)) break
    current <- max(lower); next
  }
  active <- which(!elim); phat <- m[current] / n[current]
  if (current == max(active)) {
    if (phat > lam2 && any(active < current)) current <- max(active[active < current])
  } else if (current == min(active)) {
    if (phat <= lam1 && any(active > current)) current <- min(active[active > current])
  } else if (phat <= lam1) {
    current <- min(active[active > current])
  } else if (phat > lam2) {
    current <- max(active[active < current])
  }
}
fit <- pava(m, n)
cat(sprintf("PAVA 拟合：%s\n", paste(sprintf("%.3f", fit), collapse = ", ")))
cat(sprintf("选择 MTD：%s\n", ifelse(is.na(select_mtd(n, m, phi)), "无",
                                     as.character(select_mtd(n, m, phi)))))
cat("\n")

cat("完成。第 6-7 节为教学模拟；原书表格/边界已按公式复算。\n")
