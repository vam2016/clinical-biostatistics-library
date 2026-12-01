# chapter-10.R — 第 10 章 靶向治疗设计
# 复算 2×2 生物标志物表、基于标志物策略的稀释、随机停药设计的
# 随机化比例、自适应阈值的总体/亚组 HR 与置换 p 值。仅使用 base R。
# 运行：Rscript code/chapter-10.R

t0 <- Sys.time()
cat("R version:", R.version.string, "\n")
cat("Start:", format(t0, "%Y-%m-%d %H:%M:%S"), "\n\n")
set.seed(20261001)

## ------------------------------------------------------------------
## 1. 四类生物标志物的 2×2 应答率表
## ------------------------------------------------------------------
cat("== 10.2 四类生物标志物的 2×2 应答率 ==\n")
# 行：标准治疗、靶向治疗；列：标志物阴性、阳性
tabs <- list(
  neither = matrix(c(.1, .1, .1, .1), nrow = 2, byrow = TRUE),
  prognostic = matrix(c(.1, .3, .1, .3), nrow = 2, byrow = TRUE),
  predictive = matrix(c(.1, .1, .1, .3), nrow = 2, byrow = TRUE),
  both = matrix(c(.1, .3, .2, .6), nrow = 2, byrow = TRUE)
)
for (nm in names(tabs)) {
  m <- tabs[[nm]]
  prog <- m[1, 2] - m[1, 1]          # 标准治疗下，阳性 - 阴性
  pred <- (m[2, 2] - m[1, 2]) - (m[2, 1] - m[1, 1])
  cat(sprintf("%-10s 标准: %.1f/%.1f  靶向: %.1f/%.1f  预后效应=%.2f  预测效应=%.2f\n",
              nm, m[1,1], m[1,2], m[2,1], m[2,2], prog, pred))
}
cat("\n")

## ------------------------------------------------------------------
## 2. 基于标志物策略的稀释
## ------------------------------------------------------------------
cat("== 10.3 基于标志物策略的应答率 ==\n")
prev <- .3          # 标志物阳性比例
s <- .1             # 标准治疗应答率
tpos <- .3          # 靶向治疗在阳性组的应答率
tneg <- .1          # 靶向治疗在阴性组的应答率（此处无效）
marker_arm <- prev * tpos + (1 - prev) * s
nonmarker <- s
modified <- .5 * (prev * tpos + (1 - prev) * tneg) + .5 * s
cat(sprintf("阳性比例=%.1f, 标准=%.1f, 靶向(阳性)=%.1f, 靶向(阴性)=%.1f\n",
            prev, s, tpos, tneg))
cat(sprintf("基于标志物组应答率 = %.3f\n", marker_arm))
cat(sprintf("非标志物组（全部标准） = %.3f\n", nonmarker))
cat(sprintf("差值 = %.3f\n", marker_arm - nonmarker))
cat(sprintf("改良设计：非标志物组 50/50 随机靶向/标准，应答率 = %.3f\n", modified))
cat(sprintf("改良设计差值 = %.3f（约为原来的 %.0f%%）\n",
            modified - nonmarker, 100 * (modified - nonmarker) / (marker_arm - nonmarker)))
cat("\n")

## ------------------------------------------------------------------
## 3. 随机停药设计：阶段 2 的随机化比例
## ------------------------------------------------------------------
cat("== 10.4 随机停药设计的阶段 2 ==\n")
n <- 100
p_resp <- .2; p_prog <- .3; p_stable <- .5
n_cont <- n * p_resp
n_off <- n * p_prog
n_rand <- n * p_stable
cat(sprintf("n=%d：应答继续 %d 人；进展/过毒退出 %d 人；稳定随机 %d 人（%.0f%%）\n",
            n, round(n_cont), round(n_off), round(n_rand), 100 * p_stable))
# 继续 vs 停药后维持稳定的比例（教学构造）
p_maint_cont <- .7; p_maint_stop <- .4
cat(sprintf("若继续组维持稳定 %.0f%%、停药组 %.0f%%，则维持人数 %.0f vs %.0f，差 %.0f 个百分点\n",
            100 * p_maint_cont, 100 * p_maint_stop,
            n_rand * p_maint_cont, n_rand * p_maint_stop,
            100 * (p_maint_cont - p_maint_stop)))
cat("\n")

## ------------------------------------------------------------------
## 4. 自适应阈值：总体 HR 与亚组 HR
## ------------------------------------------------------------------
cat("== 10.6 自适应阈值：总体 HR 的稀释 ==\n")
hr_sub <- .5        # 敏感组（X > c）的 HR
for (pi in c(.2, .5, .8)) {
  hr_overall <- (1 - pi) * 1 + pi * hr_sub
  cat(sprintf("敏感比例 pi=%.1f：亚组 HR=%.2f，总体 HR=%.3f\n",
              pi, hr_sub, hr_overall))
}
cat("（指数生存、无删失、按人数加权的简化；真实 Cox 估计会受删失与基线风险影响。）\n\n")

## ------------------------------------------------------------------
## 5. 置换 p 值
## ------------------------------------------------------------------
cat("== 10.5/10.6 置换 p 值 ==\n")
Tobs <- 2.1
Tperm <- c(rep(1.2, 979), rep(2.3, 12), rep(2.6, 8))  # 教学构造：999 个置换统计量，其中 20 个 >= 2.1
J <- length(Tperm)
pval <- (1 + sum(Tperm >= Tobs)) / (1 + J)
cat(sprintf("T_obs=%.1f, J=%d, >=T_obs 的次数=%d, p=(1+%d)/(1+%d)=%.3f\n",
            Tobs, J, sum(Tperm >= Tobs), sum(Tperm >= Tobs), J, pval))
cat("\n")

## ------------------------------------------------------------------
## 6. α 拆分
## ------------------------------------------------------------------
cat("== 10.5/10.6 两阶段 α 拆分 ==\n")
a1 <- .04; a2 <- .01
cat(sprintf("alpha1=%.2f, alpha2=%.2f, 合计=%.2f\n", a1, a2, a1 + a2))
cat("若第一阶段显著，停止并宣称全人群有效；否则在第二阶段检验敏感亚组。\n")
cat("这是 Bonferroni 型控制：即使两个检验不独立，FWER <= alpha1 + alpha2 = 0.05。\n\n")

cat("Runtime:", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 3),
    "s\n")
