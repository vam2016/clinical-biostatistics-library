# chapter-01.R -- 第 1 章《导论》的数值复算
# 教学实现，不是原书代码/SAS 输出。原书不附程序。
# 所有输入均来自原书表格（已回英文 PDF 逐格核对），模拟不存在。
# 印刷页/PDF 页：本章印刷 1-46（46 为空白页），PDF 24-69。
# 运行：Rscript code/chapter-01.R

cat("=== 1. 单侧 vs 双侧：证明强度与样本量代价 ===\n")

z975 <- qnorm(0.975)
z95  <- qnorm(0.95)
z80  <- qnorm(0.80)

cat(sprintf("临界值：z(0.975) = %.6f，z(0.95) = %.6f，z(0.80) = %.6f\n", z975, z95, z80))
cat(sprintf("一次试验的证明强度：单侧 5%% = 1/%d；双侧 5%% = 1/%d\n", 20, 40))
cat(sprintf("两次独立试验（平方）：单侧 1/%d；双侧 1/%d\n", 400, 1600))
cat(sprintf("两种检验的有效性差异（双侧/单侧 临界值平方比）：%.4f\n", z975^2 / z95^2))

# 每组样本量（正态近似，两样本均值差，效应量 d = 0.5，效能 80%）
d <- 0.5
n_two <- 2 * ((z975 + z80) / d)^2
n_one <- 2 * ((z95  + z80) / d)^2
cat(sprintf("效应量 d = %.1f、效能 80%%：双侧每组 %.2f（取整 %d）；单侧每组 %.2f（取整 %d）\n",
            d, n_two, ceiling(n_two), n_one, ceiling(n_one)))
cat(sprintf("双侧相对单侧的样本量增幅：未取整 %.1f%%，取整后 %.1f%%（原书 1.2.3 节引 Chow and Liu 2000 作 27%%）\n\n",
            100 * (n_two / n_one - 1), 100 * (ceiling(n_two) / ceiling(n_one) - 1)))

cat("=== 2. ISIS-2：主效应与交互（原书表 1.1、1.2，印刷 7 / PDF 30）===\n")

# 2x2 因子设计：链激酶（SK）与阿司匹林（ASA），各两个水平
n <- matrix(c(4292, 4295,
              4300, 4300), nrow = 2, byrow = TRUE,
            dimnames = list(c("ASA active", "ASA placebo"),
                            c("SK active", "SK placebo")))
mort <- matrix(c(8.0, 10.7,
                 10.4, 13.2), nrow = 2, byrow = TRUE,
               dimnames = dimnames(n))

cat("随机例数：\n"); print(n)
cat("累计血管死亡率（%，0-35 天）：\n"); print(mort)
cat(sprintf("入组总数：%d（表中合计 %d）\n", sum(n), 17187))

sk_tot  <- (8.0 * 4292 + 10.4 * 4300) / (4292 + 4300)   # 链激酶组
skp_tot <- (10.7 * 4295 + 13.2 * 4300) / (4295 + 4300)  # 链激酶安慰剂组
asa_tot <- (8.0 * 4292 + 10.7 * 4295) / (4292 + 4295)   # 阿司匹林组
asap_tot<- (10.4 * 4300 + 13.2 * 4300) / (4300 + 4300)  # 阿司匹林安慰剂组
cat(sprintf("链激酶组 %.2f%% vs 安慰剂 %.2f%%：主效应 %.2f 个百分点（表中 9.2 / 12.0 / 2.8）\n",
            sk_tot, skp_tot, skp_tot - sk_tot))
cat(sprintf("阿司匹林组 %.2f%% vs 安慰剂 %.2f%%：主效应 %.2f 个百分点（表中 9.4 / 11.8 / 2.4）\n",
            asa_tot, asap_tot, asap_tot - asa_tot))
cat(sprintf("联合给药 8.0%% vs 双安慰剂 13.2%%：合计改善 %.2f 个百分点（表 5.2）\n",
            mort[2,2] - mort[1,1]))
cat(sprintf("两主效应之和：%.2f + %.2f = %.2f（与合计之差 %.2f 个百分点）\n",
            skp_tot - sk_tot, asap_tot - asa_tot,
            (skp_tot - sk_tot) + (asap_tot - asa_tot),
            (mort[2,2] - mort[1,1]) - ((skp_tot - sk_tot) + (asap_tot - asa_tot))))

# 交互：在一个阿司匹林水平下，链激酶的效应
diff_asa  <- mort[1,2] - mort[1,1]   # 阿司匹林阳性：10.7 - 8.0
diff_pl   <- mort[2,2] - mort[2,1]   # 阿司匹林安慰剂：13.2 - 10.4
cat(sprintf("阿司匹林阳性时链激酶效应：%.1f 个百分点；阿司匹林安慰剂时：%.1f 个百分点\n",
            diff_asa, diff_pl))
cat(sprintf("差值之差（加法尺度交互）：%.1f 个百分点（表中给出 2.7 与 2.8，差 0.1）\n\n",
            diff_pl - diff_asa))

cat("=== 3. 表 1.5：六项抗抑郁试验的“测定灵敏度”核算（印刷 16 / PDF 39）===\n")

base <- c(23.9, 26.0, 28.1, 29.6, 37.6, 26.1)
nomi <- c(13.4, 13.0, 19.4, 7.3, 21.9, 11.2)
imi  <- c(12.8, 13.4, 20.3, 9.5, 21.9, 10.8)
pla  <- c(14.8, 13.9, 18.9, 23.5, 22.0, 10.5)
study<- c("R301","G305","C311(1)","V311(2)","F313","K317")

red <- function(x) 100 * (base - x) / base
tab <- data.frame(
  study = study,
  n_total = c(33+33+36, 39+30+36, 11+11+13, 7+8+7, 7+8+8, 37+32+36),
  red_nomi = round(red(nomi), 1),
  red_imi  = round(red(imi), 1),
  red_pla  = round(red(pla), 1),
  gap_nomi = round(pla - nomi, 1),
  gap_imi  = round(pla - imi, 1)
)
cat("相对基线的降幅（%）与安慰剂相对活性药的差值（Ham-D 分，正数 = 活性药更好）：\n")
print(tab, row.names = FALSE)
cat(sprintf("仅 V311(2) 的活性药明显优于安慰剂（安慰剂高出 %.1f / %.1f 分）；该试验总样本量仅 %d 例。\n",
            pla[4] - nomi[4], pla[4] - imi[4], tab$n_total[4]))
cat(sprintf("其余五项安慰剂降幅 %.1f%%-%.1f%%，与活性药接近——这五项没有测定灵敏度。\n",
            min(tab$red_pla[-4]), max(tab$red_pla[-4])))
cat(sprintf("原书正文称五项中两药“降幅均超过 50%%”；按表 1.5 复算，仅 K317 两药均超过 50%%（nomi %.1f%%，imi %.1f%%）。\n\n",
            red(nomi)[6], red(imi)[6]))

cat("=== 4. 表 1.6：再现概率 P̂（n = 30，印刷 19 / PDF 42）===\n")

tobs <- c(1.96, 2.05, 2.17, 2.33, 2.58, 2.81, 3.30)
df   <- 30 - 1

# 已知 sigma^2：估计效能 = Phi(|T| - z_{1-alpha/2})
P_known <- pnorm(tobs - qnorm(0.975))
# 未知 sigma^2：t 检验的估计效能（非中心 t，ncp = 观测 t，df = n-1）
crit <- qt(0.975, df)
P_unknown <- 1 - pt(crit, df, ncp = tobs) + pt(-crit, df, ncp = tobs)
p_unknown <- 2 * pt(-tobs, df)

tab16 <- data.frame(
  absT = tobs,
  p_known = round(2 * (1 - pnorm(tobs)), 3),
  P_known = round(P_known, 3),
  p_unknown = round(p_unknown, 3),
  P_unknown = round(P_unknown, 3)
)
cat("复算值（原书表 1.6 的已知/未知 σ² 两列）：\n")
print(tab16, row.names = FALSE)
cat("与原书对照：已知 σ² 列 0.500/0.536/0.583/0.644/0.732/0.802/0.910；\n")
cat("未知 σ² 列 0.473/0.508/0.554/0.614/0.702/0.774/0.890。末位 ±0.001 为四舍五入与算法差异。\n")
cat(sprintf("p = 0.001（|T| = 3.30）时 P̂ = %.3f（已知）/ %.3f（未知）；p = 0.010 时 %.3f / %.3f。\n\n",
            P_known[7], P_unknown[7], P_known[5], P_unknown[5]))

cat("=== 5. 表 1.7：PANSS 分种族汇总与敏感度指数演示（印刷 21 / PDF 44）===\n")
cat("（教学演示：用表中均值/SD 说明“相似但不同人群”的位置与尺度偏移，不是原书计算）\n")

races <- c("All","White","Black","Oriental","Hispanic")
n_test <- c(177, 81, 67, 2, 24)
n_ctrl <- c(187, 93, 62, 3, 27)
b_test <- c(65.1, 67.6, 63.3, 72.5, 61.4)
b_ctrl <- c(67.5, 69.5, 64.4, 71.3, 67.3)
sd_b   <- c(16.05, 17.88, 12.83, 4.95, 16.78)
e_test <- c(61.8, 64.6, 58.3, 91.5, 61.9)
e_ctrl <- c(69.1, 72.7, 65.2, 61.0, 67.1)
sd_e   <- c(19.28, 21.40, 16.64, 20.51, 16.71)

tab17 <- data.frame(
  race = races,
  n_pair = paste0(n_test, "/", n_ctrl),
  diff_base = round(b_test - b_ctrl, 1),
  diff_end  = round(e_test - e_ctrl, 1),
  C_endpoint = round(sd_e / sd_e[2], 3),   # 以 White 的 SD 为参照的尺度比
  Delta = round(1 / (sd_e / sd_e[2]), 3)   # epsilon = 0 时 Delta = 1/C
)
cat("Test - Active Control 的均值差（基线 / 终点）、终点 SD 比 C（以 White 为参照）、Δ = 1/C：\n")
print(tab17, row.names = FALSE)
cat("注意 Oriental 两组只有 2/3 例，终点均值 91.5 vs 61.0、SD 20.51 vs 20.95，任何推断都不可靠；\n")
cat("表中列为“相似但不同人群”的极端示例，说明为何要评价可推广性，而不是直接合并。\n")
cat(sprintf("若以 White 为参照，Oriental 的 Δ = %.3f；把 |T| = 1.96 的试验搬到该人群，\n", 1/(sd_e[4]/sd_e[2])))
cat(sprintf("已知 σ² 复现概率：%.3f → %.3f（Φ(Δ|T| - z0.975)；Δ > 1 表示该人群信号更强，不是变弱）。\n\n",
            pnorm(1.96 - qnorm(0.975)), pnorm(1.96 * (1/(sd_e[4]/sd_e[2])) - qnorm(0.975))))

cat("=== 6. Lepor 等（1996）：1,344 次比较的多重性算术（印刷 18 / PDF 41）===\n")
m <- 1344
cat(sprintf("每次比较 5%% 水平、真实无差异时的期望假阳性数：%d × 0.05 = %.1f（原书作 67）\n", m, m * 0.05))
cat(sprintf("至少一次假阳性的概率（独立近似）：1 - 0.95^%d = %.6f\n", m, 1 - 0.95^m))
cat(sprintf("作为对照，16 次独立比较：1 - 0.95^16 = %.3f\n\n", 1 - 0.95^16))

cat("=== 7. 完全 n-of-1 设计的序列数（表 1.8，印刷 25 / PDF 48）===\n")
p <- 2:4
cat(sprintf("p = %d 个给药周期、每周期 T 或 R：2^p = %s 个序列\n",
            p, 2^p))
cat("p = 2 → 4×2（Balaam 设计）；p = 3 → 8×3；p = 4 → 16×4（表 1.8 的 16 行）。\n\n")

cat("=== 8. 95% CI vs 90% CI：尾面积与区间宽度 ===\n")
a <- 0.05
cat(sprintf("新药双侧 %.0f%% 区间：每尾 %.4f，临界值 %.4f\n", 100*(1-a), a/2, qnorm(1-a/2)))
cat(sprintf("仿制药/生物类似药双侧 %.0f%% 区间：每尾 %.4f，临界值 %.4f\n", 100*(1-2*a), a, qnorm(1-a)))
cat(sprintf("90%% 区间宽度 / 95%% 区间宽度 = %.4f（约窄 %.1f%%）\n", qnorm(0.95)/qnorm(0.975),
            100 * (1 - qnorm(0.95)/qnorm(0.975))))
cat("注意：宽度不同不等于标准放松；两者的假设结构不同（点假设 vs 区间假设），见第 3 章。\n\n")

cat("=== 9. 两类错误与效能的关系（表 1.3）===\n")
cat("H0 为真：不拒绝 = 正确；拒绝 = I 类错误（概率 alpha）\n")
cat("H0 为假：不拒绝 = II 类错误（概率 beta）；拒绝 = 正确（概率 1 - beta = 效能）\n")
cat(sprintf("在 alpha = 0.05、效能 80%% 下，beta = %.2f；要同时压低 alpha 与 beta，只能增大样本量。\n", 1 - 0.8))

cat("\n完成：以上均为对原书表格数值的复算或教学演示，不是原书 SAS 输出。\n")
