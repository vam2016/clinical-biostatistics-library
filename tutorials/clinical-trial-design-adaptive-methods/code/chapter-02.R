# 第 2 章 复现脚本：PK/PD 曲线与两比例样本量
# 运行环境：R 4.6.0 (2026-04-24)，base R，无外部包
# 所有参数为教学构造，不是原书数据。

t_start <- Sys.time()

## 1. 静脉与口服给药的血药浓度 -------------------------------------------
d  <- 100      # 剂量
V  <- 20       # 分布容积
be <- 0.30     # 消除率
ba <- 1.20     # 吸收率

C_iv <- function(t) (d / V) * exp(-be * t)
C_oral <- function(t) {
  if (abs(ba - be) < 1e-12) return((ba * d / V) * t * exp(-be * t))
  (ba * d / ((ba - be) * V)) * (exp(-be * t) - exp(-ba * t))
}

t_grid <- seq(0, 24, by = 0.1)
iv <- C_iv(t_grid)
oral <- vapply(t_grid, C_oral, numeric(1))

# 口服曲线的峰值：在观测网格上取最大，再用 optimize 精化
i_max <- which.max(oral)
tmax_grid <- t_grid[i_max]
opt <- optimize(C_oral, interval = c(0, 24), maximum = TRUE)
tmax <- opt$maximum
cmax <- opt$objective

cat("== PK 曲线 ==\n")
cat(sprintf("IV 初始浓度 C(0) = %.4f\n", C_iv(0)))
cat(sprintf("口服 Tmax = %.3f h（网格 %.1f h），Cmax = %.4f\n", tmax, tmax_grid, cmax))
cat(sprintf("消除半衰期 t1/2 = %.4f h\n", log(2) / be))
cat(sprintf("24 h 时 IV 浓度 = %.6f，口服浓度 = %.6f\n", C_iv(24), C_oral(24)))
cat(sprintf("口服/静脉 峰值比 = %.4f\n", cmax / C_iv(0)))

# 特殊情形：ba = be 时的极限形式
be2 <- 0.5; ba2 <- 0.5
cat(sprintf("ba=be=0.5 时 t=2 的极限值 = %.6f\n",
            (ba2 * d / V) * 2 * exp(-be2 * 2)))

## 2. Sigmoid Emax 与 logistic 的代数核对 --------------------------------
Emax <- 1; CE50 <- 10; alpha <- 1.5
E_fun <- function(C) Emax * C^alpha / (CE50^alpha + C^alpha)

cat("\n== Emax 模型 ==\n")
cat(sprintf("E(CE50) = %.10f（应为 Emax/2 = %.1f）\n", E_fun(CE50), Emax / 2))
C_test <- c(2, 5, 10, 20, 50)
E_test <- E_fun(C_test)
logit_E <- log(E_test / (1 - E_test))
rhs <- alpha * (log(C_test) - log(CE50))
cat("C, E, logit(E), alpha*(logC-logCE50):\n")
print(data.frame(C = C_test, E = round(E_test, 6),
                 logit = round(logit_E, 6), rhs = round(rhs, 6)))

## 3. 两比例样本量（第 6 章公式预告） ------------------------------------
cat("\n== 两比例样本量 ==\n")
ss <- power.prop.test(p1 = 0.20, p2 = 0.35, sig.level = 0.05, power = 0.80,
                      alternative = "two.sided")
print(ss)
cat(sprintf("每组约 %d 人，两组共 %d 人（未计脱落）。\n",
            ceiling(ss$n), 2 * ceiling(ss$n)))

# 对照率被低估时：真实对照 30%，试验组仍 35%
ss2 <- power.prop.test(p1 = 0.30, p2 = 0.35, sig.level = 0.05, power = 0.80,
                       alternative = "two.sided")
cat(sprintf("若对照真实为 30%%：每组约 %d 人（是前者的 %.2f 倍）。\n",
            ceiling(ss2$n), ss2$n / ss$n))

t_end <- Sys.time()
cat(sprintf("\n运行耗时：%.3f 秒\n", as.numeric(difftime(t_end, t_start, units = "secs"))))
cat(sprintf("R 版本：%s\n", R.version.string))
