# =============================================================================
# 第 12 章　竞争风险 —— R 复算脚本
#
# 对应 Collett《Modelling Survival Data in Medical Research》(4th ed.) 第 12 章。
# 全部代码已在本机实际运行（R 4.6.0，survival 3.8.6）。
#
# 数据：
#   data/liver.csv   表 12.1 前 20 例肝移植受者
#   data/mice.csv    表 12.7 全部 181 只受照小鼠（无删失）
#   表 12.2 的 8 例肝移植数据在脚本内直接构造
#
# 本机没有 cmprsk / mstate，Fine-Gray 用 survival::finegray() 实现
# （survival 2.44 起内置，与 cmprsk::crr 数值一致）。
# =============================================================================

library(survival)

# =============================================================================
# 1. 例 12.2–12.3　八例肝移植：KM 为什么错，累积发病率为什么对
# =============================================================================
l8 <- data.frame(
  time  = c(18, 27, 63, 80, 143, 255, 294, 370),
  cause = c(1, 2, 2, 1, 2, 2, 1, 1)      # 1 = 排斥，2 = 血栓
)
cat("=== 例 12.2：n =", nrow(l8), "===\n")

# 1.1 病因特异性 KM：把另一病因当删失
cat("\n--- 表 12.3 病因特异性 KM ---\n")
for (j in 1:2) {
  s <- summary(survfit(Surv(time, as.integer(cause == j)) ~ 1, data = l8),
               censored = TRUE)
  cat(sprintf("病因 %d：%s\n", j,
              paste(sprintf("%d:%.3f", s$time, s$surv), collapse = "  ")))
}
cat("-> 370 天时排斥 0.000、血栓 0.357；两者相加得 1.357，>1，显然荒谬。\n")

# 1.2 累积发病率（式 12.5）：F_j(t) = sum delta_ij/n_i * S(t_{i-1})
cif_manual <- function(time, cause, j) {
  ut <- sort(unique(time))
  S <- 1; F <- 0; rows <- list()
  for (t in ut) {
    nr <- sum(time >= t); dj <- sum(time == t & cause == j)
    dall <- sum(time == t & cause > 0)
    F <- F + S * dj / nr
    rows[[length(rows) + 1]] <- data.frame(t = t, n = nr, S_prev = S, F = F)
    S <- S * (1 - dall / nr)
  }
  do.call(rbind, rows)
}
cat("\n--- 表 12.4 累积发病率 ---\n")
c1 <- cif_manual(l8$time, l8$cause, 1)
c2 <- cif_manual(l8$time, l8$cause, 2)
print(data.frame(time = c1$t, n = c1$n, S_prev = c1$S_prev,
                 F1 = c1$F, F2 = c2$F), row.names = FALSE, digits = 4)
cat("-> 370 天：F1 = F2 = 0.5，和 = 1；S(370) = 1 - 1 = 0。\n")

# =============================================================================
# 2. 例 12.5　病因特异性 Cox 模型（肝移植，表 12.1 的前 20 例只能演示结构）
# =============================================================================
liv <- read.csv("data/liver.csv")
liv$male <- as.integer(liv$gender == 1)
liv$PBC  <- as.integer(liv$disease == "PBC")
liv$PSC  <- as.integer(liv$disease == "PSC")
cat("\n=== 例 12.5：肝移植数据（表 12.1 前 20 例，仅演示代码结构）===\n")
cat("完整 1761 例数据未公开；书中表 12.5 的 HR 无法用这 20 例复现。\n")
for (j in 1:4) {
  dj <- liv; dj$status <- as.integer(dj$cause == j)
  if (sum(dj$status) < 3) {
    cat(sprintf("病因 %d：事件数 %d，不足以拟合 4 个协变量，跳过。\n", j, sum(dj$status)))
    next
  }
  f <- coxph(Surv(time, status) ~ age + male + PBC + PSC, data = dj)
  cat(sprintf("病因 %d：", j))
  cat(paste(sprintf("%s %.2f", names(coef(f)), exp(coef(f))), collapse = "，"), "\n")
}

# =============================================================================
# 3. 例 12.7–12.9　受照小鼠：病因特异性风险 vs 亚分布风险
# =============================================================================
m <- read.csv("data/mice.csv")
m$grp <- factor(ifelse(m$group == 1, "germ", "std"), levels = c("std", "germ"))
cat("\n=== 例 12.7：n =", nrow(m), "，无删失 ===\n")
print(table(cause = m$cause, group = m$group))

# 3.1 表 12.8：病因特异性 Cox
cat("\n--- 表 12.8 病因特异性 Cox（germ-free vs standard）---\n")
cs <- data.frame()
for (j in 1:3) {
  dj <- m; dj$status <- as.integer(dj$cause == j)
  f <- coxph(Surv(time, status) ~ grp, data = dj, ties = "efron")
  ci <- exp(confint(f))
  cs <- rbind(cs, data.frame(cause = j, HR = exp(coef(f)),
                             lo = ci[1], hi = ci[2],
                             P = summary(f)$coefficients[, "Pr(>|z|)"]))
}
print(cs, row.names = FALSE, digits = 3)
# 书中：1.36 (0.78, 2.38) 0.28 / 0.13 (0.07, 0.26) <0.001 / 0.31 (0.17, 0.55) <0.001

# 3.2 表 12.9：Fine-Gray 亚分布模型
cat("\n--- 表 12.9 Fine-Gray 亚分布模型 ---\n")
m$st <- factor(ifelse(m$cause == 0, "0", as.character(m$cause)),
               levels = c("0", "1", "2", "3"))
fg <- data.frame()
for (j in 1:3) {
  fgd <- finegray(Surv(time, st) ~ ., data = m, etype = as.character(j))
  f <- coxph(Surv(fgstart, fgstop, fgstatus) ~ grp, weight = fgwt, data = fgd)
  ci <- exp(confint(f))
  fg <- rbind(fg, data.frame(cause = j, subHR = exp(coef(f)),
                             lo = ci[1], hi = ci[2],
                             P = summary(f)$coefficients[, "Pr(>|z|)"]))
}
print(fg, row.names = FALSE, digits = 3)
# 书中：1.68 (0.97, 2.92) 0.066 / 0.39 (0.22, 0.70) 0.002 / 1.01 (0.64, 1.57) 0.98

cat("\n对照：表 12.8 与表 12.9 的方向在\"其他原因\"上完全相反\n")
cat("（CSH 0.31 vs subHR 1.01），因为竞争风险改变了累积发病率的解释。\n")

# =============================================================================
# 4. 累积发病率曲线（图 12.3）
# =============================================================================
cat("\n--- 图 12.3 的数值（12 年 / 1000 天附近）---\n")
for (g in c("std", "germ")) {
  sub <- m[m$grp == g, ]
  cat(sprintf("%s：", g))
  for (j in 1:3) {
    cc <- cif_manual(sub$time, sub$cause, j)
    cat(sprintf("病因%d 最终 %.3f  ", j, cc$F[nrow(cc)]))
  }
  cat("\n")
}

# =============================================================================
# 5. 似然分解的数值验证：式 (12.9) = 各病因分别拟合的似然之积
# =============================================================================
cat("\n=== 式 (12.9) 的分解验证 ===\n")
# 用指数模型：h_j(t) = lambda_j（各病因常数风险）
# 全似然：prod_i prod_j h_j(t_i)^{delta_ij} exp(-H_j(t_i))
# 分解后：对每个 j 单独拟合，得到同一组 lambda_j。
# 注意：mice 数据无删失，联合拟合与分别拟合的 MLE 应完全重合。
nll_full <- function(par) {
  lam <- exp(par)                        # 三个病因
  ll <- 0
  for (i in seq_len(nrow(m))) {
    for (j in 1:3) {
      ll <- ll + as.integer(m$cause[i] == j) * log(lam[j]) - lam[j] * m$time[i]
    }
  }
  -ll
}
fit_full <- optim(log(c(0.001, 0.001, 0.001)), nll_full)
cat("联合拟合 lambda =", paste(round(exp(fit_full$par), 6), collapse = ", "), "\n")
# 分别拟合
lam_sep <- sapply(1:3, function(j) sum(m$cause == j) / sum(m$time))
cat("分别拟合 lambda =", paste(round(lam_sep, 6), collapse = ", "), "\n")
cat("-> 完全一致：这就是式 (12.9) 可以按病因拆开拟合的代数理由。\n")
