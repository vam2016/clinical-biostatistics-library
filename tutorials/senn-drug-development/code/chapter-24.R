# ============================================================
#  第 24 章  药物经济学与项目组合管理：复算
#  原书：Senn, Statistical Issues in Drug Development, 3e (2021)
#        第 24 章，印刷页 507–539
#  运行：Rscript code/chapter-24.R
#  只用 base R。本机 R 4.6.0。
# ============================================================
# 目录
#  1. 24.2   同一份数据的四种算法：Torrance 的五类研究
#  2. 24.2.13 表 24.1–24.3：掷币游戏
#  3. 24.2.13 式 (24.1)：Pearson 指数
#  4. 24.2.14 并行与序贯：放弃期权值多少钱
#  5. 24.2.21 表 24.4：Star 与 Chain 的方差
#  6. 24.2.5  两试验策略与单试验策略的人数
#  7. 24.2.7  Rutten-van Mölken 的成本-效果比
#  8. 24.2.9–24.2.10 成本-效果平面与可接受性曲线
#  9. 24.2.11 标准博弈：只需要知道符号，不需要知道数值
# 10. 24.2.18 Kwerel 基因分型模型
# 11. 24.2.18 Bhatt ODYSSEY 的 ICER
# 12. 24.2.19 需治数不是「获益比例」
# 13. 24.2.8  成本结局要多大样本
# 14. 24.2.17 风险-回报网格缺了成本这一维
# 15. 汇总
# ============================================================

cat("============================================================\n")
cat(" 第 24 章  药物经济学与项目组合管理：复算\n")
cat(" Senn, Statistical Issues in Drug Development, 3e (2021)\n")
cat(" 印刷页 507–539\n")
cat("============================================================\n\n")

# ============================================================
cat("== 1. 24.2 同一份数据的四种算法：Torrance 的五类研究 ==\n")
cat("    Torrance (1996) 分五类：成本最小化、成本-后果、成本-效果、\n")
cat("    成本-效用、成本-效益。前四类只在「结局怎么算」上不同，\n")
cat("    第五类连结局也折成钱。用一份教学数据把这五种算法并排算一遍。\n\n")

# 教学构造：两臂、各 100 例
n_arm   <- 100
cost_new <- 42000  # 新药每例直接成本（元）
cost_std <- 39000  # 标准治疗每例直接成本
cure_new <- 0.72   # 治愈率
cure_std <- 0.65
qaly_new <- 0.81   # 治愈者的效用权重
qaly_std <- 0.79
life_yr  <- 12     # 治愈后预期寿命（年）
wtp_qaly <- 60000  # 支付意愿（元/QALY）

d_cost <- cost_new - cost_std
d_cure <- cure_new - cure_std
# 最简口径：多治愈的人各得 life_yr 年、权重 qaly_new
d_qaly <- d_cure * life_yr * qaly_new

cat(sprintf("    每例直接成本：新药 %d 元，标准 %d 元，差 %+d 元\n",
            cost_new, cost_std, d_cost))
cat(sprintf("    治愈率：%.2f vs %.2f，绝对差 %+.2f\n", cure_new, cure_std, d_cure))
cat(sprintf("    每例 QALY 增量：%.4f（= %.2f × %d 年 × %.2f）\n",
            d_qaly, d_cure, life_yr, qaly_new))
cat("\n")
cat("    成本最小化分析：结局不同，前提不成立 —— 不能做。\n")
cat("    成本-后果分析：只列账，不做权衡。\n")
cat(sprintf("        增量成本 %+d 元，增量治愈 %+.0f 例/百例\n", d_cost, d_cure*100))
cat("    成本-效果分析：每多治愈一例要多少钱\n")
cat(sprintf("        %d / %.2f = %.1f 元 / 每多治愈一例\n", d_cost, d_cure, d_cost/d_cure))
cat("    成本-效用分析：每多一个 QALY 要多少钱\n")
cat(sprintf("        %d / %.4f = %.0f 元 / QALY\n", d_cost, d_qaly, d_cost/d_qaly))
cat("    成本-效益分析：把 QALY 按支付意愿折成钱\n")
cat(sprintf("        净货币收益 = %.4f × %d − %d = %.0f 元/例\n",
            d_qaly, wtp_qaly, d_cost, d_qaly*wtp_qaly - d_cost))
cat(sprintf("        效益成本比 = %.0f / %d = %.3f\n",
            d_qaly*wtp_qaly, d_cost, d_qaly*wtp_qaly/d_cost))
cat("\n")
cat("    注意：成本-效果比的分子分母都是随机变量，而且分母跨过 0 时\n")
cat("    比值会爆掉。这一条在 8–9 节展开。\n")
cat("    （本节数据为教学构造，非原书数据。）\n\n")

# ============================================================
cat("== 2. 24.2.13 表 24.1–24.3：掷币游戏 ==\n")
cat("    公平硬币抛三次，每次付 1 瑞士法郎，三次全正面才付奖励。\n")
cat("    游戏 1：奖励 25，三个法郎预付。\n")
cat("    游戏 2：奖励 20，每抛一次付一次，可随时停。\n\n")

seqs <- c("HHH","HHT","HTH","HTT","THH","THT","TTH","TTT")

# 游戏 1：先付 3，全正面得 25
g1 <- ifelse(seqs == "HHH", 25 - 3, -3)
# 游戏 2：抛到第一个 T 就停；代价 = 抛了几次
tosses <- numeric(length(seqs))
for (i in seq_along(seqs)) {
  s <- strsplit(seqs[i], "")[[1]]
  k <- which(s == "T")
  tosses[i] <- if (length(k) == 0) 3 else k[1]
}
g2 <- ifelse(seqs == "HHH", 20 - 3, -tosses)

cat("    表 24.2  游戏 1\n")
cat("      结果        净赢\n")
for (i in seq_along(seqs)) cat(sprintf("      %-4s %10.2f\n", seqs[i], g1[i]))
cat(sprintf("      平均 %10.4f\n", mean(g1)))
cat("\n")
cat("    表 24.3  游戏 2（第一次反面就停）\n")
cat("      结果        抛几次     净赢\n")
for (i in seq_along(seqs)) {
  cat(sprintf("      %-4s %8d %10.2f\n", seqs[i], tosses[i], g2[i]))
}
cat(sprintf("      平均 %10.4f\n", mean(g2)))
cat("\n")
cat(sprintf("    期望值：游戏 1 = %.4f，游戏 2 = %.4f\n", mean(g1), mean(g2)))
cat(sprintf("    倍数：%.4f / %.4f = %.2f\n", mean(g2), mean(g1), mean(g2)/mean(g1)))
cat("    书里说「游戏 2 是游戏 1 的六倍」，复算一致。\n\n")

cat("    表 24.1 的朴素汇总把两者的「完成成本」都写成 3。\n")
cat("    但两者的期望成本不同：\n")
cat("        游戏 1 的期望成本 = 3.0000（预付，无论成败）\n")
cat(sprintf("        游戏 2 的期望成本 = 1 + 1/2 + 1/4 = %.4f\n", 1 + 0.5 + 0.25))
cat(sprintf("        期望成本差 %.4f\n", 3 - 1.75))
cat(sprintf("        期望奖励：游戏 1 = 25/8 = %.4f，游戏 2 = 20/8 = %.4f，差 %.4f\n",
            25/8, 20/8, 25/8 - 20/8))
cat(sprintf("        净差 = %.4f − %.4f = %.4f\n", 1.25, 0.625, 0.625))
cat("    所以「完成成本」不是决策该看的成本，「期望成本」才是。\n\n")

cat("    把每抛一次的代价记作 c（书里 c = 1），奖励不变：\n")
cat("      游戏 1 的期望净收益 = 25/8 − 3c\n")
cat("      游戏 2 的期望净收益 = 20/8 − (1 + 1/2 + 1/4)c = 2.5 − 1.75c\n")
cat("    两者相等时：25/8 − 3c = 20/8 − 1.75c  =>  c = 0.5\n")
cat(sprintf("    交点 c* = (25−20)/8 / (3−1.75) = %.4f\n", (25-20)/8/(3-1.75)))
cat("    c 小于 0.5 时游戏 1 更好；c 大于 0.5 时游戏 2 更好。\n")
cat("    所以「哪个游戏更值钱」不是绝对的，取决于代价水平。\n\n")

# ============================================================
cat("== 3. 24.2.13 式 (24.1)：Pearson 指数 ==\n")
cat("    PI = [ r·Π p_i − Σ c_i·Π_{j<i} p_j ] / [ Σ c_i·Π_{j<i} p_j ]\n")
cat("    分母是期望成本（只有走到第 i 阶段才付 c_i），\n")
cat("    分子是期望净现值。p_0 = 1。\n\n")

pearson <- function(cvec, pvec, r) {
  n <- length(cvec)
  reach <- numeric(n)          # 到达第 i 阶段的概率
  acc <- 1
  for (i in seq_len(n)) { reach[i] <- acc; acc <- acc * pvec[i] }
  ecost <- sum(cvec * reach)
  erev  <- r * prod(pvec)
  c(PI = (erev - ecost) / ecost, ECost = ecost, ERev = erev,
    Net = erev - ecost, P = prod(pvec), TotalCost = sum(cvec))
}

# 两个项目：总成本、总成功率、奖励完全相同，架构不同
X <- pearson(c(10, 40, 100), c(0.6, 0.5, 0.4), 1000)
Y <- pearson(c(20, 130),      c(0.6, 0.2),      1000)

cat("    项目 X（三阶段）：c = 10, 40, 100；p = 0.6, 0.5, 0.4；r = 1000\n")
cat(sprintf("      总成本 %.0f，总成功率 %.4f，奖励 %.0f\n",
            X["TotalCost"], X["P"], 1000))
cat(sprintf("      期望成本 %.2f，期望奖励 %.2f，净现值 %.2f\n",
            X["ECost"], X["ERev"], X["Net"]))
cat(sprintf("      PI = %.4f\n", X["PI"]))
cat("\n")
cat("    项目 Y（两阶段）：c = 20, 130；p = 0.6, 0.2；r = 1000\n")
cat(sprintf("      总成本 %.0f，总成功率 %.4f，奖励 %.0f\n",
            Y["TotalCost"], Y["P"], 1000))
cat(sprintf("      期望成本 %.2f，期望奖励 %.2f，净现值 %.2f\n",
            Y["ECost"], Y["ERev"], Y["Net"]))
cat(sprintf("      PI = %.4f\n", Y["PI"]))
cat("\n")
cat("    两个项目在「总成本 / 总成功率 / 奖励」这三个总量上一模一样，\n")
cat(sprintf("    任何只基于总量的排序都必然给它们相同名次。PI 却差 %.2f 倍。\n",
            X["PI"]/Y["PI"]))
cat("    差别全部来自「失败得早还是失败得晚」。\n\n")

cat("    手算核对 X：\n")
cat("      到达概率：阶段1 = 1，阶段2 = 0.6，阶段3 = 0.6×0.5 = 0.3\n")
cat(sprintf("      期望成本 = 10×1 + 40×0.6 + 100×0.3 = %.1f\n", 10 + 24 + 30))
cat(sprintf("      期望奖励 = 1000×0.6×0.5×0.4 = %.1f\n", 120))
cat(sprintf("      PI = (120 − 64)/64 = %.4f\n", 56/64))
cat("\n")

# ============================================================
cat("== 4. 24.2.14 并行与序贯：放弃期权值多少钱 ==\n")
cat("    同一组 c、p，若三个阶段并行推进，成本在 t=0 就全部不可逆地\n")
cat("    承诺出去，于是期望成本从 Σ c_i Π_{j<i} p_j 变成 Σ c_i。\n\n")

c3 <- c(10, 40, 100); p3 <- c(0.6, 0.5, 0.4)
seq_cost  <- sum(c3 * c(1, p3[1], p3[1]*p3[2]))
par_cost  <- sum(c3)
cat(sprintf("    序贯期望成本 = %.1f\n", seq_cost))
cat(sprintf("    并行期望成本 = %.1f\n", par_cost))
cat(sprintf("    放弃期权的价值 = %.1f − %.1f = %.1f\n",
            par_cost, seq_cost, par_cost - seq_cost))
cat(sprintf("    序贯 PI = %.4f，并行 PI = %.4f\n",
            (120 - seq_cost)/seq_cost, (120 - par_cost)/par_cost))
cat("    并行不但没加速出价值，反而把价值做成了负数。\n\n")

cat("    一般地，n 个等成本 c、等成功率 p 的阶段：\n")
cat("      序贯期望成本 = c(1 + p + p^2 + ... + p^{n−1}) = c(1−p^n)/(1−p)\n")
cat("      并行期望成本 = n·c\n")
cat("      比值 = (1−p^n) / (n(1−p))\n\n")
cat("      n\\p")
for (pp in c(0.3, 0.5, 0.7, 0.9)) cat(sprintf("%10.1f", pp))
cat("\n")
for (nn in c(2, 3, 4, 6, 10)) {
  cat(sprintf("    %3d ", nn))
  for (pp in c(0.3, 0.5, 0.7, 0.9)) {
    cat(sprintf("%10.4f", (1 - pp^nn)/(nn*(1 - pp))))
  }
  cat("\n")
}
cat("    比值越小于 1，并行的浪费越大。p 越接近 1、n 越大，浪费越小 ——\n")
cat("    但只有 p = 1 时比值才等于 1，也就是永远没有浪费。\n\n")

# ============================================================
cat("== 5. 24.2.21 表 24.4：Star 与 Chain 的方差 ==\n")
cat("    五个治疗（含共同标准 S），10 个两两比较。\n")
cat("    每项试验都是两臂、等精度，单次头对头比较的方差记为 1。\n")
cat("    间接比较的方差沿路径相加。\n\n")

nodes <- c("S","A","B","C","D")
edges_star  <- list(c("S","A"), c("S","B"), c("S","C"), c("S","D"))
edges_chain <- list(c("S","A"), c("A","B"), c("B","C"), c("C","D"))

pathvar <- function(edges, nodes) {
  m <- matrix(Inf, length(nodes), length(nodes),
              dimnames = list(nodes, nodes))
  diag(m) <- 0
  for (e in edges) {
    m[e[1], e[2]] <- 1
    m[e[2], e[1]] <- 1
  }
  for (k in nodes) for (i in nodes) for (j in nodes) {
    if (m[i, k] + m[k, j] < m[i, j]) m[i, j] <- m[i, k] + m[k, j]
  }
  m
}

mS <- pathvar(edges_star,  nodes)
mC <- pathvar(edges_chain, nodes)

pairs <- t(combn(nodes, 2))
cat(sprintf("    %-10s %8s %8s\n", "比较", "Star", "Chain"))
for (i in seq_len(nrow(pairs))) {
  a <- pairs[i,1]; b <- pairs[i,2]
  cat(sprintf("    %-10s %8.0f %8.0f\n", paste0(a, "–", b), mS[a,b], mC[a,b]))
}
cat(sprintf("    %-10s %8.2f %8.2f\n", "平均",
            mean(mS[pairs]), mean(mC[pairs])))
cat("\n")
cat("    书里说 Star 平均 1.6、Chain 平均 2.0，复算一致。\n")
cat("    Star 里最新治疗 D 与上一个 C 的方差是 2；\n")
cat("    Chain 里 D 与 C 的方差是 1，但 D 与 S 的方差是 4。\n")
cat("    「哪个设计更好」取决于你要回答哪个比较。\n\n")

# ============================================================
cat("== 6. 24.2.5 两试验策略与单试验策略的人数 ==\n")
cat("    两试验：生物学试验 2n_b + 经济学试验 2n_e\n")
cat("    单试验：三臂（试验药 / 活性对照 / 安慰剂），若各臂等例数 3n_e\n\n")

cat(sprintf("    %8s %8s %12s %12s %8s\n",
            "n_b", "n_e", "两试验", "单试验", "谁省"))
for (nb in c(50, 100, 200)) {
  for (ne in c(200, 300, 500)) {
    two <- 2*nb + 2*ne
    one <- 3*ne
    cat(sprintf("    %8d %8d %12d %12d %8s\n", nb, ne, two, one,
                ifelse(two < one, "两试验", ifelse(two > one, "单试验", "相等"))))
  }
}
cat("\n")
cat("    代数：两试验 < 单试验  <=>  2n_b + 2n_e < 3n_e  <=>  n_e > 2n_b\n")
cat("    只要经济学试验的样本量超过生物学试验的两倍，分开做就更省人。\n")
cat("    书里说「这会把天平又倒向两试验方法」，条件就是这一条。\n\n")

# ============================================================
cat("== 7. 24.2.7 Rutten-van Mölken 的成本-效果比 ==\n")
cat("    联合治疗 vs 单药，哮喘儿童。增量直接成本 NLG 207（正文）。\n")
cat("    获益：FEV1 提高 11.85%；PD20 增至 1.53 倍；多 38 个无症状日。\n\n")

dC <- 207; dC2 <- 273
fev  <- 11.85; pd20 <- 1.53; days <- 38

cat("    按书里的三个式子复算：\n")
cat(sprintf("      (NLG273/11.85)×10 = %.2f  -> 书里写 NLG175\n", dC2/fev*10))
cat(sprintf("      (NLG273/1.53)×2   = %.2f  -> 书里写 NLG270\n", dC2/pd20*2))
cat(sprintf("      (NLG273/38)       = %.2f  -> 书里写 NLG7\n", dC2/days))
cat("\n")
cat("    但正文上一句给的增量成本是 NLG 207，不是 273。换成 207：\n")
cat(sprintf("      (NLG207/11.85)×10 = %.2f  -> 175\n", dC/fev*10))
cat(sprintf("      (NLG207/1.53)×2   = %.2f  -> 270\n", dC/pd20*2))
cat(sprintf("      (NLG207/38)       = %.2f  -> 不是 7\n", dC/days))
cat("\n")
cat("    也就是说：前两个比值用的是 207，第三个用的是 273。\n")
cat("    三个比值不能同时成立。原书这一段的成本数字前后不一致（见问题记录）。\n\n")

cat("    另外，「PD20 每翻倍」有两种算法，书里用的是线性外推：\n")
cat(sprintf("      线性外推 (207/1.53)×2      = %.2f\n", dC/pd20*2))
cat(sprintf("      对数刻度 207/log2(1.53)    = %.2f  （1.53 倍 = %.4f 个翻倍）\n",
            dC/log2(pd20), log2(pd20)))
cat(sprintf("      增量法   207/(1.53−1)      = %.2f  （每多一倍成本）\n", dC/(pd20-1)))
cat("    三者差得很远。比值对分母的尺度选择极其敏感。\n\n")

# ============================================================
cat("== 8. 24.2.9–24.2.10 成本-效果平面与可接受性曲线 ==\n")
cat("    R' = ΔC/ΔE。购买方的权衡线斜率 R：ΔC − R·ΔE < 0 时新治疗可取。\n")
cat("    p(R) = P(ΔC − R·ΔE < 0)，(ΔC, ΔE) 取二元正态。\n\n")

muC <- 2000; muE <- 0.020
sdC <- 1200; sdE <- 0.015; rho <- 0.2

cat(sprintf("    ΔC ~ N(%.0f, %.0f^2)，ΔE ~ N(%.3f, %.3f^2)，rho = %.2f\n",
            muC, sdC, muE, sdE, rho))
cat(sprintf("    点估计 R' = %.0f / %.4f = %.0f 元/QALY\n", muC, muE, muC/muE))
cat("\n")
cat("    闭式：p(R) = Phi( (R·muE − muC) / sqrt(sdC^2 − 2R·rho·sdC·sdE + R^2·sdE^2) )\n\n")

pAcc <- function(R, muC, muE, sdC, sdE, rho) {
  num <- R*muE - muC
  den <- sqrt(sdC^2 - 2*R*rho*sdC*sdE + R^2*sdE^2)
  pnorm(num/den)
}

cat(sprintf("    %12s %10s %12s\n", "R(元/QALY)", "z", "p(R)"))
for (R in c(0, 25000, 50000, 75000, 100000, 150000, 200000, 250000)) {
  num <- R*muE - muC
  den <- sqrt(sdC^2 - 2*R*rho*sdC*sdE + R^2*sdE^2)
  cat(sprintf("    %12.0f %10.4f %12.4f\n", R, num/den, pAcc(R, muC, muE, sdC, sdE, rho)))
}
cat("\n")
cat("    注意 p(R) 不是「这个研究里的比值落在可取区域的概率」——\n")
cat("    给定数据，样本比值落不落在里面是确定的。\n")
cat("    只有当被积的是参数的密度、并且把概率理解为信念时，这个积分才讲得通。\n\n")

cat("    用 Delta 法算 R' 的标准误作对照（书里提到的泰勒展开）：\n")
se_ratio <- sqrt(muC^2/muE^2 * (sdC^2/muC^2 + sdE^2/muE^2 - 2*rho*sdC*sdE/(muC*muE)))
cat(sprintf("      SE(R') ≈ %.2f，R' = %.2f，近似 95%% 区间 [%.2f, %.2f]\n",
            se_ratio, muC/muE, muC/muE - 1.96*se_ratio, muC/muE + 1.96*se_ratio))
cat("    区间下界跨到了负数：分母的变异被放大进了比值。\n")
cat(sprintf("    分母的变异系数 = %.3f / %.3f = %.2f —— 分母本身就很不安分。\n",
            sdE, muE, sdE/muE))
cat("    这正是书里说「没有天然零点时比值不稳定」的具体样子。\n\n")

cat("    曲线右端的极限：R -> 无穷时 p(R) -> Phi(muE/sdE)\n")
cat(sprintf("      Phi(%.4f / %.4f) = Phi(%.4f) = %.4f\n",
            muE, sdE, muE/sdE, pnorm(muE/sdE)))
cat("    即使购买方愿意为效果付任何价钱，也只有九成把握说这药「值得」。\n")
cat("    剩下的不确定全部来自效果本身可能为负。\n\n")

# 优势区与劣势区的概率（二元正态，对 u = (dC−muC)/sdC 积分）
pQuad <- function(muC, muE, sdC, sdE, rho, cSign, eSign) {
  f <- function(u) {
    dnorm(u) * pnorm(eSign * (muE + rho * sdE * u) / (sdE * sqrt(1 - rho^2)))
  }
  # cSign*(muC + sdC*u) > 0  <=>  u > -muC/sdC（cSign=+1）或 u < -muC/sdC（cSign=-1）
  bnd <- -muC / sdC
  if (cSign > 0) integrate(f, bnd, Inf, rel.tol = 1e-10)$value
  else           integrate(f, -Inf, bnd, rel.tol = 1e-10)$value
}
p_dom  <- pQuad(muC, muE, sdC, sdE, rho, -1, +1)   # 更便宜且更有效
p_domd <- pQuad(muC, muE, sdC, sdE, rho, +1, -1)   # 更贵且更差
cat(sprintf("    四个象限的概率：新治疗更便宜且更有效 %.4f，更贵且更差 %.4f\n",
            p_dom, p_domd))
cat(sprintf("    合计 %.4f，剩下 %.4f 落在需要权衡的两个象限里。\n\n",
            p_dom + p_domd, 1 - p_dom - p_domd))
cat("    （本节的 (muC, muE, sdC, sdE, rho) 为教学构造，用于演示曲线形状。）\n\n")

# ============================================================
cat("== 9. 24.2.11 标准博弈：只需要知道符号，不需要知道数值 ==\n")
cat("    博弈 G：以概率 p 得到最好结局（效用 1），以 1−p 得到最差（效用 0）。\n")
cat("    EU(G) = p。调 p 直到患者对确定结局 C 与 G 无差异，则 U(C) = p。\n\n")

cat("    透析 vs 手术的例子（Petitti 的经典设定）：\n")
cat("      U(透析) = p_u（由标准博弈定出）\n")
cat("      手术成功概率 = p_s\n")
cat("      手术的期望效用 = p_s×1 + (1−p_s)×0 = p_s\n")
cat("      决策规则：p_s > p_u 就做手术。\n\n")
cat(sprintf("    %8s %8s %8s %10s\n", "p_u", "p_s", "p_s−p_u", "决策"))
tab_sg <- data.frame(pu = c(0.70, 0.70, 0.70, 0.85, 0.85, 0.85),
                     ps = c(0.60, 0.75, 0.90, 0.60, 0.85, 0.95))
for (i in seq_len(nrow(tab_sg))) {
  pu <- tab_sg$pu[i]; ps <- tab_sg$ps[i]
  cat(sprintf("    %8.2f %8.2f %8.2f %10s\n", pu, ps, ps - pu,
              ifelse(ps > pu, "手术", "透析")))
}
cat("\n")
cat("    Senn 的要点：患者做这个决定，只需要知道 p_s 与 p_u 谁大。\n")
cat("    把 p_u 精确到小数点后三位，对决策没有任何额外贡献。\n")
cat("    标准博弈问的是一个假想问题，而假想问题的答案未必比真问题更有分量。\n\n")

# ============================================================
cat("== 10. 24.2.18 Kwerel 基因分型模型 ==\n")
cat("    beta = 1（获益上限），L = 2（副作用损失），C = 0.2（边际成本）\n")
cat("    消费者感知的副作用概率 pi = 0.08\n")
cat("    真实分两组：phi = 0.86 的人 pi1 = 0.05，其余 pi2 = 0.30\n\n")

beta <- 1; L <- 2; Cm <- 0.2
phi <- 0.86; pi1 <- 0.05; pi2 <- 0.30; pi0 <- 0.08

pstar <- function(pi) (Cm + beta - pi*L) / (2*beta)
mrstar <- function(pi) (beta - pi*L - Cm)^2 / (4*beta)
rev_at <- function(p, pi) pmax(0, 1 - (pi*L + p)/beta) * (p - Cm)

cat("    式 (24.4) p* = (C + beta − pi·L) / 2\n")
cat("    式 (24.5) MR* = (beta − pi·L − C)^2 / (4·beta)\n\n")
cat(sprintf("    %-28s %10s %10s\n", "情形", "最优价格", "边际收益"))
cat(sprintf("    %-28s %10.4f %10.4f\n", "消费者感知 pi = 0.08", pstar(pi0), mrstar(pi0)))
cat(sprintf("    %-28s %10.4f %10.4f\n", "全部低风险 pi1 = 0.05", pstar(pi1), mrstar(pi1)))
cat(sprintf("    %-28s %10.4f %10.4f\n", "全部高风险 pi2 = 0.30", pstar(pi2), mrstar(pi2)))
cat("\n")
cat("    书里写 0.52 / 0.102、0.55 / 0.122、0.30 / 0.01，复算一致（末位取整）。\n\n")

cat("    生产者知道的平均风险 = phi·pi1 + (1−phi)·pi2\n")
cat(sprintf("      = %.2f×%.2f + %.2f×%.2f = %.4f\n",
            phi, pi1, 1-phi, pi2, phi*pi1 + (1-phi)*pi2))
cat("    比消费者感知的 0.08 更高。但公开信息仍然更赚钱：\n\n")

cat("    公开后，患者按自己的风险决定买不买，需求曲线在 p = 0.40 处折断：\n")
cat(sprintf("      低风险组在 p < %.2f 时仍有人买\n", beta - pi1*L))
cat(sprintf("      高风险组在 p < %.2f 时仍有人买\n", beta - pi2*L))
cat("\n")
rev_mix <- function(p, phi, pi1, pi2) {
  phi*rev_at(p, pi1) + (1-phi)*rev_at(p, pi2)
}
cat(sprintf("    %10s %14s %14s %14s\n", "价格", "只卖低风险", "混合(不筛)", "混合(公开)"))
for (p in c(0.30, 0.40, 0.50, 0.52, 0.55, 0.60, 0.70)) {
  cat(sprintf("    %10.2f %14.4f %14.4f %14.4f\n", p,
              phi*rev_at(p, pi1), rev_at(p, pi0), rev_mix(p, phi, pi1, pi2)))
}
cat("\n")
cat(sprintf("    公开后的最优价 = %.2f，收益 = %.4f\n",
            pstar(pi1), phi*mrstar(pi1)))
cat(sprintf("    不公开（消费者信 0.08）的最优价 = %.2f，收益 = %.4f\n",
            pstar(pi0), mrstar(pi0)))
cat(sprintf("    差额 = %.4f，相对提升 %.2f%%\n",
            phi*mrstar(pi1) - mrstar(pi0),
            100*(phi*mrstar(pi1) - mrstar(pi0))/mrstar(pi0)))
cat("\n")
cat("    书里写 0.86×0.122 = 0.105，比 0.102 略高，复算一致。\n")
cat("    机制：公开信息后生产者放弃全部高风险患者，把价格提到 0.55，\n")
cat("    只从低风险患者身上赚，反而赚得更多。\n\n")

cat("    补充：如果允许按基因型分别定价（完全价格歧视），\n")
cat(sprintf("      收益 = %.2f×%.4f + %.2f×%.4f = %.4f\n",
            phi, mrstar(pi1), 1-phi, mrstar(pi2),
            phi*mrstar(pi1) + (1-phi)*mrstar(pi2)))
cat("    比单一定价再高一点。书里的模型是单一定价。\n\n")

# ============================================================
cat("== 11. 24.2.18 Bhatt ODYSSEY 的 ICER ==\n")
cat("    阿利西尤单抗 vs 安慰剂，急性冠脉综合征。\n")
cat("    贴现终身成本增量 +61 300 美元；QALY 增量平均 0.66。\n")
cat("    低风险亚组：成本 +60 500，QALY +0.20\n")
cat("    高风险亚组：成本 +61 500，QALY +1.47\n\n")

cat(sprintf("    总体   ICER = 61300 / 0.66 = %8.0f 美元/QALY  （书里 92 200）\n", 61300/0.66))
cat(sprintf("    低风险 ICER = 60500 / 0.20 = %8.0f 美元/QALY\n", 60500/0.20))
cat(sprintf("    高风险 ICER = 61500 / 1.47 = %8.0f 美元/QALY  （书里 41 800）\n", 61500/1.47))
cat("\n")
cat("    总体 92 200 与 61300/0.66 = 92 879 差 0.7%，是四舍五入造成的。\n")
cat("    反过来推：若高风险组占比为 w，则\n")
cat("      0.66 = w×1.47 + (1−w)×0.20  =>  w = 0.46/1.27\n")
w <- (0.66 - 0.20)/(1.47 - 0.20)
cat(sprintf("      w = %.4f，即约 %.0f%% 的患者属高风险\n", w, 100*w))
cat(sprintf("      成本 = %.4f×61500 + %.4f×60500 = %.0f\n", w, 1-w,
            w*61500 + (1-w)*60500))
cat(sprintf("      ICER = %.0f / 0.66 = %.0f  -> 92 200\n",
            w*61500 + (1-w)*60500, (w*61500 + (1-w)*60500)/0.66))
cat("\n")
cat("    成本在两个亚组之间几乎不变（60 500 vs 61 500，差 1.7%），\n")
cat("    QALY 差 7 倍（0.20 vs 1.47）。ICER 从 92 200 掉到 41 800，\n")
cat("    几乎全部来自疗效的异质性，不是成本的异质性。\n\n")

# ============================================================
cat("== 12. 24.2.19 需治数不是「获益比例」 ==\n")
cat("    基线风险 p0 = 0.10，治疗组风险 p1 = 0.08，ARR = 0.02，NNT = 50。\n")
cat("    同一组数字可以对应完全不同的「获益人数」。\n\n")

p0 <- 0.10; p1 <- 0.08; N <- 1000
cat(sprintf("    每 %d 例：对照 %d 例事件，治疗 %d 例事件，少 %d 例\n",
            N, round(N*p0), round(N*p1), round(N*(p0-p1))))
cat(sprintf("    ARR = %.4f，NNT = 1/ARR = %.0f\n\n", p0-p1, 1/(p0-p1)))

cat("    模型 A：治疗对所有人都只降低 20% 的相对风险\n")
cat(sprintf("      事件减少 = %d 人；但风险被改动的对象是全部 %d 人。\n\n",
            round(N*(p0-p1)), N))

cat("    模型 B：治疗只对 20% 的人完全有效，其余人毫无作用\n")
s <- (p0 - p1)/p0
cat(sprintf("      被完全保护的比例 s = ARR/p0 = %.4f / %.4f = %.2f\n", p0-p1, p0, s))
cat(sprintf("      被保护人数 = %d 人\n", round(N*s)))
cat(sprintf("      其中本来会发病的 = %d × %.2f = %d 人（就是那 %d 个事件）\n",
            round(N*s), p0, round(N*s*p0), round(N*(p0-p1))))
cat(sprintf("      另外 %d 人也被「保护」了，但他们本来就不会发病。\n\n",
            round(N*s) - round(N*s*p0)))

cat("    模型 C：5% 的人完全有效，30% 的人效果减半，其余无效\n")
s1 <- 0.05; s2 <- 0.30
arrC <- s1*p0 + s2*p0/2
cat(sprintf("      ARR = %.2f×%.2f + %.2f×%.2f×0.5 = %.4f，NNT = %.0f\n",
            s1, p0, s2, p0, arrC, 1/arrC))
cat(sprintf("      被改动风险的人数 = %d + %d = %d 人\n",
            round(N*s1), round(N*s2), round(N*(s1+s2))))
cat("\n")
cat("    三个模型给出同一个 NNT = 50、同样少 20 个事件，\n")
cat("    但「治疗在多少人身上起了作用」分别是 1000、200、350 人。\n")
cat("    所以 NNT 既不是获益比例，也不是获益人数。\n\n")

# ============================================================
cat("== 13. 24.2.8 成本结局要多大样本 ==\n")
cat("    两臂等样本，n = 2(z_{a/2}+z_b)^2 sigma^2 / Delta^2\n\n")

n_per_arm <- function(sigma, delta, alpha = 0.05, power = 0.80) {
  za <- qnorm(1 - alpha/2); zb <- qnorm(power)
  ceiling(2 * (za + zb)^2 * sigma^2 / delta^2)
}
cat(sprintf("    %-34s %10s %10s\n", "结局", "sigma", "每臂 n"))
cat(sprintf("    %-34s %10.1f %10d\n", "临床：血压下降 (mmHg)，差 2",
            10, n_per_arm(10, 2)))
cat(sprintf("    %-34s %10.0f %10d\n", "成本：NLG 207，sigma = 3000",
            3000, n_per_arm(3000, 207)))
cat(sprintf("    %-34s %10.0f %10d\n", "成本：NLG 207，sigma = 1000",
            1000, n_per_arm(1000, 207)))
cat("\n")
cat(sprintf("    sigma = 3000 时要 %d 例/臂，是临床结局的 %.1f 倍。\n",
            n_per_arm(3000, 207), n_per_arm(3000, 207)/n_per_arm(10, 2)))
cat("    这就是为什么经济学评价很少能靠一项 RCT 单独完成。\n")
cat("    （sigma 的取值为教学构造。）\n\n")

# ============================================================
cat("== 14. 24.2.17 风险-回报网格缺了成本这一维 ==\n")
cat("    20 个便宜而投机的项目 vs 1 个昂贵而稳妥的项目，开发总成本相同。\n\n")

k <- 20; pspec <- 0.05; psole <- 0.50; cunit <- 1
p_any <- 1 - (1 - pspec)^k
cat(sprintf("    组合：%d 个项目，每个成功概率 %.2f，每个花 %d 单位\n",
            k, pspec, cunit))
cat(sprintf("      总成本 = %d\n", k*cunit))
cat(sprintf("      至少一个成功的概率 = 1 − 0.95^20 = %.4f\n", p_any))
cat(sprintf("      每个项目单独看都「高度投机」（成功率 %.0f%%）\n", 100*pspec))
cat("\n")
cat(sprintf("    单项目：成功概率 %.2f（是前者的 %d 倍），花 %d 单位\n",
            psole, round(psole/pspec), k*cunit))
cat(sprintf("      总成本 = %d\n", k*cunit))
cat(sprintf("      成功概率 = %.4f\n", psole))
cat("\n")
cat(sprintf("    成本相同，但组合拿到至少一次成功的概率 %.4f 高于单项目 %.4f。\n",
            p_any, psole))
cat("    风险-回报网格只看「每个项目的成功概率」与「成功时的回报」，\n")
cat("    会把 20 个 5% 的项目全部画在左下角，判为最该剔除的一批。\n")
cat("    但它们合起来反而更安全。缺的那一维就是成本。\n")
cat("    彩票的比喻：中奖概率极低，但只花两块钱，不算大风险。\n\n")

# ============================================================
cat("== 15. 汇总 ==\n")
cat("  表 24.2/24.3：游戏 1 期望 0.125，游戏 2 期望 0.75，正好 6 倍。\n")
cat("  差额来自期望成本 3 vs 1.75，不是「完成成本」的 3 vs 3。\n")
cat("  Pearson 指数能区分总量完全相同、但失败时点不同的两个项目（0.875 vs 0.2245）。\n")
cat("  并行开发把放弃期权扔掉：三阶段例子期望成本从 64 涨到 150，PI 变负。\n")
cat("  表 24.4：Star 平均方差 1.6，Chain 2.0；没有普适的「更好设计」。\n")
cat("  两试验 vs 单试验：n_e > 2n_b 时分开做更省人。\n")
cat("  Rutten-van Mölken 的三个比值不能同时成立：前两个用 207，第三个用 273。\n")
cat("  可接受性曲线 p(R) 只有当概率指「参数」且作贝叶斯解释时才讲得通。\n")
cat("  标准博弈的效用值，对实际决策只需要符号，不需要数值。\n")
cat("  Kwerel：公开基因分型信息后放弃高风险患者、把价提到 0.55，收益 0.105 > 0.102。\n")
cat("  ODYSSEY：ICER 从 92 200 到 41 800，几乎全部来自 QALY 的异质性。\n")
cat("  同一 NNT = 50 可以对应 1000 人、200 人或 350 人被药物改动风险。\n")
cat("  成本结局的样本量：sigma = 3000 时要 3 298 例/臂，是临床结局的 8.4 倍。\n")
cat("  风险-回报网格缺成本这一维：20 个便宜投机项目的组合比 1 个稳妥项目更安全。\n")

cat("\n完成。\n")
