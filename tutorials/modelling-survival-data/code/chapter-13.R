# ============================================================
# chapter-13.R
# Collett, Modelling Survival Data in Medical Research (4th ed.)
# Chapter 13: Multiple events and event history modelling
#
# 本脚本已用 R 4.6.0 / survival 3.8.6 实际运行。
# 数据：data/rat.csv（48 只大鼠，254 行，212 个事件）
# 运行：Rscript code/chapter-13.R
# ============================================================

library(survival)

rat <- read.csv("data/rat.csv", stringsAsFactors = FALSE)
# group 是字符串；治疗指示变量 x = 1 表示 retinoid
rat$x <- as.integer(rat$group == "retinoid")
cat("rows:", nrow(rat), " rats:", length(unique(rat$id)),
    " events:", sum(rat$status), "\n")

# ------------------------------------------------------------
# 1. 首次事件分析（只用第一个肿瘤时间）
# ------------------------------------------------------------
first <- do.call(rbind, lapply(split(rat, rat$id), function(d) {
  d <- d[order(d$stop), ]
  data.frame(id = d$id[1], x = d$x[1],
             time = d$stop[1], status = d$status[1])
}))
m_first <- coxph(Surv(time, status) ~ x, data = first, ties = "breslow")
cat("\n[First event] beta =", round(coef(m_first), 4),
    " se =", round(sqrt(vcov(m_first)[1,1]), 4),
    " HR =", round(exp(coef(m_first)), 4),
    " CI =", paste(round(exp(confint(m_first)[1, ]), 4), collapse = " "),
    " P =", signif(summary(m_first)$coefficients[1, 5], 3), "\n")

# ------------------------------------------------------------
# 2. AG 模型（counting process + cluster(id)）
#    254 行，每行一个区间；事件后个体仍留在风险集
# ------------------------------------------------------------
m_ag <- coxph(Surv(start, stop, status) ~ x + cluster(id), data = rat,
                 ties = "breslow")
# coxph 的 vcov() 已按 cluster 返回稳健方差；$naive.var 才是模型型
cat("\n[AG] beta =", round(coef(m_ag), 4),
    " model se =", round(sqrt(m_ag$naive.var[1,1]), 4),
    " robust se =", round(sqrt(vcov(m_ag)[1,1]), 4), "\n")
cat("[AG] HR =", round(exp(coef(m_ag)), 4),
    " CI =", paste(round(exp(confint(m_ag)[1, ]), 4), collapse = " "), "\n")

# 基线累积强度（Breslow），用于核对 45 天读数
bh <- basehaz(m_ag, centered = FALSE)
H45 <- bh$hazard[which(bh$time <= 45)[length(which(bh$time <= 45))]]
cat("[AG] H0(45) =", round(H45, 4),
    " control =", round(H45, 3),
    " treated =", round(H45 * exp(coef(m_ag)), 3), "\n")

# 中位复发时间：1 - S0(t)^exp(bx) = 0.5  =>  S0 = 0.5^exp(-bx)
S0 <- exp(-bh$hazard)
med <- function(b) {
  target <- 0.5^exp(-b)
  ok <- which(S0 <= target)
  if (!length(ok)) return(NA)
  bh$time[ok[1]]
}
cat("[AG] median: control =", med(0), " treated =", med(coef(m_ag)), "\n")

# 脆弱性模型（正态随机效应）
m_fr <- coxph(Surv(start, stop, status) ~ x + frailty(id, dist = "gaussian"),
              data = rat, ties = "breslow")
cat("[Frailty] beta =", round(coef(m_fr)[1], 4),
    " se =", round(sqrt(vcov(m_fr)[1,1]), 4),
    " theta (variance of u) =", round(m_fr$history[[1]]$theta, 4), "\n")

# ------------------------------------------------------------
# 3. PWP 模型
#    13 层（每次复发一层），第 5 次及以后共享一个系数
#    删失记录归入"下一次"的层：stratum = ev + (status == 0)
# ------------------------------------------------------------
pwp <- rat
pwp$ev <- ave(pwp$status, pwp$id, FUN = cumsum)
pwp$stratum <- pwp$ev + (pwp$status == 0)
pwp$g <- factor(pwp$stratum)
pwp$g2 <- as.integer(pwp$stratum == 2)
pwp$g3 <- as.integer(pwp$stratum == 3)
pwp$g4 <- as.integer(pwp$stratum == 4)
pwp$g5 <- as.integer(pwp$stratum >= 5)

m_pwp <- coxph(Surv(start, stop, status) ~ x + x:g2 + x:g3 +
                 x:g4 + x:g5 + strata(g), data = pwp, cluster = id,
                 ties = "breslow")
# 合并系数：x 的主效应 = 第 1 层；x:g2 = 第 2 层相对第 1 层
b <- c(coef(m_pwp)[1],
       coef(m_pwp)[1] + c(coef(m_pwp)[2], coef(m_pwp)[3],
                          coef(m_pwp)[4], coef(m_pwp)[5]))
V <- vcov(m_pwp)
idx <- list(1, c(1,2), c(1,3), c(1,4), c(1,5))
se <- sapply(idx, function(ii) sqrt(sum(V[ii, ii])))
cat("\n[PWP] betas =", paste(round(b, 4), collapse = " "), "\n")
cat("[PWP] rob se =", paste(round(se, 4), collapse = " "), "\n")
cat("[PWP] HR     =", paste(round(exp(b), 4), collapse = " "), "\n")
z <- b / se
cat("[PWP] P      =", paste(signif(2 * pnorm(-abs(z)), 3), collapse = " "), "\n")

# 共同系数
m_common <- coxph(Surv(start, stop, status) ~ x + strata(g),
                  data = pwp, cluster = id, ties = "breslow")
cat("[PWP common] beta =", round(coef(m_common), 4),
    " se =", round(sqrt(vcov(m_common)[1,1]), 4),
    " HR =", round(exp(coef(m_common)), 4),
    " CI =", paste(round(exp(confint(m_common)[1, ]), 4), collapse = " "), "\n")

cat("[PWP] -2logL full =", round(m_pwp$loglik[2] * -2, 2),
    " constrained =", round(m_common$loglik[2] * -2, 2), "\n")
lr <- -2 * (m_common$loglik[2] - m_pwp$loglik[2])
cat("[PWP] LR =", round(lr, 2), " df = 4  P =", round(pchisq(lr, 4, lower.tail = FALSE), 3), "\n")

# 对照：把 >=5 合并成一层（共用基线）——这个版本与书中不符
pwp2 <- pwp
pwp2$stratum2 <- pmin(pwp2$stratum, 5)
m_pwp2 <- coxph(Surv(start, stop, status) ~ x + strata(stratum2),
                data = pwp2, cluster = id, ties = "breslow")
cat("[PWP 5 strata, common beta] -2logL =", round(m_pwp2$loglik[2] * -2, 2),
    " beta =", round(coef(m_pwp2), 4), "\n")

# ------------------------------------------------------------
# 4. 多状态模型的记录构造（EBMT 前 20 例，表 13.9）
#    只演示格式，不拟合（2204 例数据未公开）
# ------------------------------------------------------------
bmt <- data.frame(
  id = 1:20,
  leuk = c("CML","CML","CML","AML","AML","ALL","CML","ALL","AML","CML",
           "AML","AML","AML","AML","CML","AML","AML","AML","ALL","CML"),
  age = c(">40",">40",">40","21-40","21-40",">40","21-40","<=20","21-40",">40",
          "21-40",">40","21-40",">40",">40","21-40","21-40","21-40","<=20","21-40"),
  match = c(1,0,0,0,0,0,1,0,0,0,1,1,0,0,0,0,1,0,0,0),
  tcell = 0,
  ptime = c(23,35,26,22,29,38,30,35,1264,1102,50,22,33,29,24,31,87,469,59,1727),
  pcens = c(1,1,1,1,1,1,1,1,0,0,1,1,1,1,1,1,1,0,0,0),
  rdtime = c(744,360,135,995,422,119,590,1448,1264,338,84,114,1427,775,1047,1618,1111,255,59,1392),
  rdcens = c(0,1,1,0,1,1,0,0,0,1,1,1,0,1,1,0,0,1,1,1)
)

ms <- do.call(rbind, lapply(seq_len(nrow(bmt)), function(i) {
  d <- bmt[i, ]
  out <- data.frame(id = d$id, trans = "1->2", start = 0, stop = NA, status = NA)
  # 1->2：若在复发前恢复，Stop = ptime；否则在复发时刻删失
  if (d$pcens == 1) {
    out$stop <- d$ptime; out$status <- 1
  } else {
    out$stop <- min(d$ptime, if (d$rdcens == 1) d$rdtime else Inf)
    out$status <- 0
  }
  # 1->3：Stop = 离开状态 1 的时间
  exit1 <- if (d$pcens == 1) d$ptime else
           if (d$rdcens == 1) d$rdtime else d$ptime
  o2 <- data.frame(id = d$id, trans = "1->3", start = 0, stop = exit1,
                   status = as.integer(d$rdcens == 1 & d$rdtime <= exit1))
  res <- rbind(out, o2)
  # 2->3：只有血小板恢复者
  if (d$pcens == 1) {
    res <- rbind(res, data.frame(id = d$id, trans = "2->3", start = d$ptime,
                                 stop = d$rdtime, status = d$rdcens))
  }
  res
}))
cat("\n[Multistate] rows for 20 patients:", nrow(ms), "\n")
print(head(ms[ms$id %in% c(1, 9, 10), ], 12), row.names = FALSE)

# ------------------------------------------------------------
# 5. 并列时间的处理
#    书中全部结果用 Breslow。用 R 默认的 Efron 会得到：
#      首次事件 beta = -0.743（HR 0.476），AG beta = -0.849
#    用 Breslow 则首次事件 -0.686（HR 0.503，与书中 0.50 一致），
#    AG -0.816（书中 -0.801）。因此本脚本统一用 ties = "breslow"。
# ------------------------------------------------------------
cat("\nDone. 注：AG 点估计 -0.8164 与书中 -0.801 相差 0.015；\n")
cat("PWP 前四层与书中逐位一致，>=5 层为 -0.888（书中 -0.850）。见 README。\n")
