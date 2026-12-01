# 第 11 章　三期临床试验的统计方法

> **一句话地图**：二期说「值得试」，三期要下**确证性结论**并把 $\alpha$ 与功效写成对监管的承诺。本章先把优效、非劣效、等效三类假设与界值 $\Delta$ 讲透，再按连续型、两分类型、生存型三类终点推样本量，最后处理 11.7 的因果推断与目标分析人群（ITT vs PP）。25 页，同一讲内分四个学习单元。先修：第 1 讲检验/区间/样本量、第 4 讲生存、第 5 讲试验语言。**原书章名是「三期临床试验的统计方法」，没有「设计」二字，本讲沿用原题。**

## 学习目标

读完这一讲，你应该能够：

1. 写出优效、非劣效、等效三类假设与相应置信区间判据；
2. 解释非劣效界值 $\Delta$ 的临床来源，说明为什么不能事后定；
3. 推导连续型样本量公式 $n=2\sigma^2(z_{1-\alpha/2}+z_{1-\beta})^2/\delta^2$；
4. 说明 $\delta,\sigma,\alpha,1-\beta$ 四个旋钮对 $n$ 的定量影响；
5. 用正态近似与 arcsine 变换算两分类型样本量，并说出近似边界；
6. 用事件数与 $\log\mathrm{HR}$ 方差算生存型样本量，解释「事件数决定精度」；
7. 说明恒定风险比假设下 Schoenfeld 公式与第 4 章 4.4 的联系；
8. 区分 ITT 与 PP 人群，并解释为什么非劣效下两者结论可能相反；
9. 说出 11.7 因果推断里「目标人群/依从性/估计目标」的对应关系；
10. 用 R 对照公式样本量与模拟功效，识别近似失效的场景；
11. 复现本讲三类样本量公式与非劣效 $\Delta$ 敏感性。

## 先修检查

| 概念 | 在哪补 | 一句话回顾 |
|---|---|---|
| 假设检验 / $\alpha,\beta$ | 第 1 讲 1.6.3 | 双侧检验、置信区间对偶 |
| 正态分位数 / Delta 方法 | 第 1 讲 1.5、1.6.2 | $z_{1-\alpha/2}$、$\var(\bar Y)=\sigma^2/n$ |
| Cox / 事件数 | 第 4 讲 4.3、4.4 | $\se(\ln\widehat{\mathrm{HR}})\approx2/\sqrt D$ |
| 试验分类与盲法 | 第 5 讲 5.1.3、5.2.5 | 三期是确证性、随机双盲 |
| 样本量四旋钮 | 第 5 讲 5.2.4 | 第 5 讲已见过连续型公式 |

> **先修补课（约 12 行）**：三期比较试验组 T 与对照 C，参数 $\theta=\mu_T-\mu_C$（连续）、$p_T-p_C$（二分类）或 $\ln\mathrm{HR}$（生存）。**优效**检验 $H_0:\theta\le0$ vs $H_1:\theta>0$；**非劣效**预先给 $\Delta>0$，检验 $H_0:\theta\le-\Delta$ vs $H_1:\theta>-\Delta$（只要不比对照差超过 $\Delta$ 即可）；**等效**要求 $-\Delta<\theta<\Delta$，用双单侧检验（TOST）。三类的样本量公式形式相似，差别在把 $\delta$ 换成什么、$\alpha$ 用单侧还是双侧、以及界值 $\Delta$ 进不进「效应差」。**关键**：$\Delta$ 是临床判断（要保住对照药的多少疗效），不是统计量；第 5 讲的四旋钮在这里全部仍在，只是多了 $\Delta$ 第五个旋钮。

---

## 单元一　假设检验与试验分类（11.1–11.3）

> **阅读层级**：主线必读。原书印刷页 252–258（PDF 266–272）。

### 11.1 简介 与 11.2 假设检验（11.2.1 分类）

**11.2 分类**（**教学补充**整理）：按目的分优效 / 非劣效 / 等效；按比较方向分单侧 / 双侧；按分析人群分 ITT / PP（11.7）。

> **教学补充推导（原书未展开）**：设 $\hat\theta$ 渐近正态、标准误 $\se$。三类判据（$\alpha$ 双侧，非劣效/TOST 用单侧 $\alpha$）：
> $$
> \begin{aligned}
> \text{优效:}&\quad \hat\theta-z_{1-\alpha/2}\,\se>0;\\
> \text{非劣效:}&\quad \hat\theta-z_{1-\alpha}\,\se>-\Delta;\\
> \text{等效(TOST):}&\quad \hat\theta-z_{1-\alpha}\,\se>-\Delta\ \text{且}\ \hat\theta+z_{1-\alpha}\,\se<\Delta.
> \end{aligned}
> $$
> 等价地看 $(1-2\alpha)$ 置信区间是否整体落在 $(-\Delta,\infty)$ 或 $(-\Delta,\Delta)$。**边界**：非劣效的 $\Delta$ 必须**小于**「对照药相对安慰剂的历史效应」，否则试验可能把「其实无效」的药判成非劣（assay sensitivity 失效）；$\Delta$ 由历史试验的 meta 分析与临床可接受损失共同定，写进方案。

**常见误区**：非劣效不是「证明两药一样」，是「证明没差到不可接受」；把非劣效试验当优效试验解读、或用优效的 $\alpha/2$ 去做单侧非劣效，都会错。

### 11.3 优效与非劣效比较（含等效）

| 类型 | $H_0$ | 拒绝域 | 样本量里的「效应」 | $\Delta$ 从哪来 |
|---|---|---|---|---|
| 优效 | $\theta\le0$ | CI 下界 $>0$ | $\delta=\theta_1$（预期真实差） | 无 |
| 非劣效 | $\theta\le-\Delta$ | CI 下界 $>-\Delta$ | $\delta=\theta_1+\Delta$（若预期 T 略优 $\theta_1$） | 历史对照效应 + 临床 |
| 等效 | $\theta\le-\Delta$ 或 $\theta\ge\Delta$ | CI 落在 $(-\Delta,\Delta)$ | $\delta=\Delta-|\theta_1|$ | 同上 |

> **教学补充**：非劣效里若预期 T 与 C 完全相等（$\theta_1=0$），样本量公式里的「有效应差」就是 $\Delta$ 本身——**$\Delta$ 越小，$n$ 按 $1/\Delta^2$ 爆炸**（练习 11.4）。等效的「有效应差」是 $\Delta-|\theta_1|$，若真实差接近 $\Delta$，需要无穷样本。**领域共识**：非劣效/等效试验通常比优效试验更大、更依赖假设，故监管要求更厚的敏感性分析与依从性论证。

**原书的记号与四类检验**（11.2.1，印刷页 267–269）：原书用 $\delta_N$ 表示非劣效限度、$\delta_E$ 表示等效限度，并明确要求两者在试验启动前设定。四类检验分别为
$$
\text{差异性}:p_1\ne p_2;\quad \text{优效性}:p_1>p_2;\quad \text{非劣效性}:p_1>p_2-\delta_N;\quad \text{等效性}:|p_1-p_2|<\delta_E.
$$
本讲后文统一写 $\Delta$，读者对照原书时把 $\Delta$ 换成 $\delta_N$（非劣效）或 $\delta_E$（等效）即可。**非劣效的动机**（作者观点）：试验药可能疗效略差，但给药更方便（口服/贴片 vs 静脉注射）、毒性更低、副作用更少或价格更便宜；只要疗效损失不超过临床可接受限度，就仍有价值。**非劣效不是优效的后备方案**：它通常以当前标准药为对照（不用安慰剂），设计、执行与解释都更难。

**ITT / PP / AT / IV 四种分析**（11.7，印刷页 287–289）：设 $A_i$ 为随机分配的疗法、$Z_i$ 为实际接受的疗法、$Y_i$ 为反应。原书给出四个估计量：
$$
\hat\theta_{\mathrm{ITT}}=\bar Y_{A=1}-\bar Y_{A=2},\qquad
\hat\theta_{\mathrm{PP}}=\bar Y_{(A=1,Z=1)}-\bar Y_{(A=2,Z=2)},
$$
$$
\hat\theta_{\mathrm{AT}}=\bar Y_{Z=1}-\bar Y_{Z=2},\qquad
\hat\theta_{\mathrm{IV}}=\frac{\hat\theta_{\mathrm{ITT}}}{\bar Z_{A=1}-\bar Z_{A=2}}.
$$
ITT 按最初随机分组，保住随机化；PP 只留完全依从者，估「理想依从下」的效应；AT 按实际接受疗法，最接近「实际服药效果」但因自选择有偏；IV 用随机分配 $A$ 作为实际治疗 $Z$ 的工具变量，估「依从者平均因果效应」（LATE），分母是依从率差。**四种依从类型**：服从者 $(A=1,Z=1)$ 或 $(A=2,Z=2)$、始终受试新药者 $(A=1,Z=1)$ 或 $(A=2,Z=1)$、始终不受试新药者 $(A=1,Z=2)$ 或 $(A=2,Z=2)$、抵抗者 $(A=1,Z=2)$ 或 $(A=2,Z=1)$。IV 只识别服从者的效应，且要求「排除限制」：随机分配只通过实际治疗影响结局。**优效 vs 非劣效的 ITT 方向**（原书 11.3，印刷页 270）：优效下 ITT 偏保守（效应被稀释向 0）；非劣效/等效下 ITT 偏向备择（差异被压向 0，更容易判非劣），故须 PP/AT/IV 作敏感性分析。

**封闭检验原则**（11.3，印刷页 270）：若非劣效试验的 95% CI 下界不仅超过 $-\Delta$，还超过 0，则可直接宣布优效，且无须为「先非劣后优效」的多重检验调整 $\alpha$（Moyé, 2003）。反之，若优效检验未拒绝 $H_0$，**不能**回头再做非劣效检验——因为非劣效限度必须在试验启动前指定，而优效设计通常没有预先设定 $\Delta$。这条「顺序不可逆」是 NI 试验方案常被拒的细节。

## 单元二　连续型样本量（11.4）

> **阅读层级**：主线必读（11.4.1 推导）；推导选读（11.4.2–11.4.4 变体）。原书印刷页 258–264（PDF 272–278）。

### 11.4.1 基本推导

设两组各 $n$ 人，$\bar Y_T-\bar Y_C\sim\mathrm{N}(\theta,2\sigma^2/n)$（方差已知近似）。要 $H_0:\theta\le0$ 下 $\Pr(\text{拒绝})\le\alpha$、$H_1:\theta=\delta$ 下 $\Pr(\text{拒绝})\ge1-\beta$。拒绝域 $\hat\theta>z_{1-\alpha/2}\sqrt{2\sigma^2/n}$，故

$$
\delta=z_{1-\alpha/2}\sqrt{\frac{2\sigma^2}{n}}+z_{1-\beta}\sqrt{\frac{2\sigma^2}{n}}
\ \Longrightarrow\
\boxed{\,n=\frac{2\sigma^2\,(z_{1-\alpha/2}+z_{1-\beta})^2}{\delta^2}\,}\quad(\text{每组}).
$$

> **教学补充推导（原书未展开）**：把 $\sqrt{2\sigma^2/n}$ 记为 $\se$，功效条件即 $\delta/\se=z_{1-\alpha/2}+z_{1-\beta}$，解出上式。**四旋钮**（第 5 讲 5.2.4 已见，此处给推导）：$\delta$ 减半 → $n\times4$；$\sigma$ 翻倍 → $n\times4$；$\alpha$ 从 0.05 到 0.01 → $(z_{0.995}+z_{0.8})^2/(z_{0.975}+z_{0.8})^2\approx1.42$ 倍；功效 0.80→0.95 → $(1.96+1.645)^2/(1.96+0.842)^2\approx1.66$ 倍。
> **边界**：方差未知用 $t$ 分布（$n$ 小略增）；非正态/离群会让 $\bar Y$ 的 CLT 近似变差，须做敏感性分析；单侧 $\alpha$ 时把 $z_{1-\alpha/2}$ 换 $z_{1-\alpha}$。

**精确解与非中心 $t$**（原书 11.4.1，印刷页 271–273）：方差未知时检验统计量 $T_n=(\bar Y_1-\bar Y_2)/(S_n\sqrt{1/n_1+1/n_2})$ 在 $H_1$ 下服从非中心 $t_\nu(c)$，$\nu=n_1+n_2-2$，非中心参数
$$
c=\frac{\theta}{\sigma\sqrt{1/n_1+1/n_2}}.
$$
功效为
$$
1-\beta=1-F_t(t_{\nu,\alpha/2},c)+F_t(-t_{\nu,\alpha/2},c),
$$
该方程没有显示解，须数值求根；当 $n$ 较大或 $\sigma$ 已知时退化为正态公式。**要点**：小样本（每组 <20）用正态公式会略低估 $n$，因为 $t$ 临界值大于 $z$；方案若写「按正态近似」应说明并留余量。

**不等分配**（11.4.1，印刷页 273）：设 $n_1/n_2=r$，则
$$
n_2=\frac{(1+1/r)\sigma^2(z_{1-\alpha/2}+z_{1-\beta})^2}{\theta^2},\qquad n_1=r n_2.
$$
$r=1$ 时总样本最小；$r=1.5,2,3$ 会带来功效损失（原书图 11.2，总 $n=168,\alpha=0.05$），因为信息量按 $1/n_1+1/n_2$ 计算，均衡分配使和最小。**设计效应**：多中心/分层若需分别估计中心效应，要乘 $(1+(m-1)\rho)$ 类设计效应；基线协变量调整（ANCOVA）把 $\sigma^2$ 换成 $\sigma^2(1-\rho^2)$，$\rho$ 为基线-终点相关，可显著减样本。**边界**：这些变体都依赖「方差/相关已知」，须用既往数据估并留余量。

**三类设计的连续型公式**（11.4.2–11.4.4，印刷页 273–277）：优效用单侧 $z_\alpha$：
$$
n=\frac{4\sigma^2(z_\alpha+z_\beta)^2}{\theta^2}\quad(\text{总样本，等分配}).
$$
非劣效把 $\theta$ 换成 $\theta+\delta_N$：
$$
n=\frac{4\sigma^2(z_\alpha+z_\beta)^2}{(\theta+\delta_N)^2},
$$
通常设 $\theta=0$，故 $n=4\sigma^2(z_\alpha+z_\beta)^2/\delta_N^2$。等效用 TOST，保守近似把 $\beta$ 换成 $\beta/2$：
$$
n=\frac{4\sigma^2(z_\alpha+z_{\beta/2})^2}{(\delta_E-|\theta|)^2}.
$$
**读法**：非劣效的「有效应差」是 $\theta+\delta_N$，不是 $\theta$；等效的是 $\delta_E-|\theta|$，真实差越接近界值，样本量越大。三者的单侧/双侧与 $\beta/2$ 差异是最容易抄错的地方。

## 单元三　二分类与生存型样本量（11.5–11.6）

> **阅读层级**：主线必读。原书印刷页 264–272（PDF 278–286）。

### 11.5 两分类型样本量（11.5.1–11.5.6）

设两组响应率 $p_C,p_T$，$\bar p=(p_C+p_T)/2$。**正态近似**（教学补充推导）：$H_0$ 下 $\var=p_C(1-p_C)/n+p_T(1-p_T)/n\approx2\bar p(1-\bar p)/n$，$H_1$ 下均值差 $\delta=p_T-p_C$，故

$$
n\approx\frac{\big[z_{1-\alpha/2}\sqrt{2\bar p(1-\bar p)}+z_{1-\beta}\sqrt{p_C(1-p_C)+p_T(1-p_T)}\big]^2}{(p_T-p_C)^2}.
$$

**arcsine 变换**（11.5 变体）：用 $h(p)=2\arcsin\sqrt p$，则 $\var(h(\hat p))\approx1/n$，样本量 $n\approx(z_{1-\alpha/2}+z_{1-\beta})^2/[h(p_T)-h(p_C)]^2$，在 $p$ 接近 0/1 时比正态近似稳。

**合并方差 vs 单独方差**（11.5.2–11.5.3，印刷页 278–280）：原书先给合并方差版本。检验统计量
$$
T_n=\frac{\bar Y_1-\bar Y_2}{\sqrt{\bar Y(1-\bar Y)(1/n_1+1/n_2)}},\qquad
\bar Y=\frac{n_1\bar Y_1+n_2\bar Y_2}{n_1+n_2},
$$
等分配时
$$
n=\frac{2}{\theta^2}\Big[z_{\alpha/2}\sqrt{2\bar p(1-\bar p)}+z_\beta\sqrt{p_1(1-p_1)+p_2(1-p_2)}\Big]^2 .
$$
若改用单独方差（不合并），等分配下
$$
n=\frac{2(z_{\alpha/2}+z_\beta)^2}{\theta^2}\big[p_1(1-p_1)+p_2(1-p_2)\big],
$$
形式更简洁，但 $H_0$ 下不再严格用合并率。不等分配 $n_1/n_2=r$ 时，组 2 样本为
$$
n_2=\frac{1+1/r}{\theta^2}\Big[z_{\alpha/2}\sqrt{\bar p(1-\bar p)}+z_\beta\sqrt{\frac{p_1(1-p_1)/r+p_2(1-p_2)}{1+1/r}}\Big]^2 .
$$
**三个变体**：优效把 $z_{\alpha/2}$ 换 $z_\alpha$；非劣效把 $\theta$ 换 $\theta+\delta_N$；等效把 $\theta$ 换 $\delta_E-|\theta|$ 且 $z_\beta$ 换 $z_{\beta/2}$。原书 11.5.4–11.5.6 给出六种组合（合并/单独 × 优效/非劣效/等效），抄公式时先确认用的是哪一套。

> **边界**：$p$ 很小或 $n$ 小（期望响应数 <5）时正态/arcsine 都不可靠，应用精确二项或 Fisher 检验的样本量；率差 vs 率比 vs OR 的样本量不同（第 3 章 3.2 的 OR 尺度）；非劣效把 $\delta$ 换成 $p_T-p_C+\Delta$ 并改用单侧 $\alpha$（11.5.4–11.5.6 的主题）。

### 11.6 生存型样本量（11.6.1–11.6.2）

**核心**：第 4 讲 4.4 已给 $\se(\ln\widehat{\mathrm{HR}})\approx2/\sqrt D$（$D$ 为总事件数）。检验 $H_0:\mathrm{HR}=1$ 需

$$
|\ln\mathrm{HR}_1|=(z_{1-\alpha/2}+z_{1-\beta})\cdot\frac{2}{\sqrt D}
\ \Longrightarrow\
\boxed{\,D\approx\frac{4\,(z_{1-\alpha/2}+z_{1-\beta})^2}{(\ln\mathrm{HR}_1)^2}\,}.
$$

再由预期事件发生率/随访时间把 $D$ 换算成**入组人数** $n=D/\Pr(\text{事件})$。

**Log-rank 统计量**（11.6.1，印刷页 284）：把两组死亡时间合并排序，对每个不同死亡时刻 $i$ 构造 $2\times2$ 表：组 1 死亡 $D_{1i}$、组 2 死亡 $D_{2i}$、总死亡 $D_i$、风险集 $R_{1i},R_{2i},R_i$。在 $H_0$ 下固定边际，$D_{1i}$ 服从超几何分布，故
$$
T_n=\frac{\sum_{i=1}^m\big(D_{1i}-R_{1i}D_i/R_i\big)}
{\Big\{\sum_{i=1}^m\frac{R_{1i}R_{2i}D_i(R_i-D_i)}{R_i^2(R_i-1)}\Big\}^{1/2}},
$$
$H_0$ 下渐近 $\mathrm N(0,1)$；比例风险备择 $H_1:\lambda_1(t)=\lambda_2(t)e^\theta$ 下 $T_n\sim\mathrm N(\sqrt D\,\theta/2,1)$。这正是 $\se(\ln\widehat{\mathrm{HR}})\approx2/\sqrt D$ 的来源：方差近似为 $D/4$（当 $R_{1i}\approx R_{2i}\approx R_i/2$ 且 $D_i\ll R_i$）。

**从事件数到入组人数**（11.6.2，印刷页 285–286）：设入组期 $\tau_a$、随访期 $\tau_f$、恒定入组率 $a(t)=a$，则总人数 $n=a\tau_a$，预期事件数
$$
D=a\Big\{\tau_a-\frac{e^{\lambda_1\tau_a}-1}{2\lambda_1e^{\lambda_1(\tau_a+\tau_f)}}-\frac{e^{\lambda_2\tau_a}-1}{2\lambda_2e^{\lambda_2(\tau_a+\tau_f)}}\Big\}.
$$
给定 $D,\tau_f,a$ 解出 $\tau_a$，再得 $n=a\tau_a$。**读法**：同样的 $D$，入组越快（$a$ 大）或随访越长（$\tau_f$ 大），所需人数越少；但事件数不变。指数分布下中位数 $\lambda^{-1}\log2$、均值 $1/\lambda$、方差 $1/\lambda^2$，可直接把中位生存换算成 $\lambda$。

> **教学补充推导（原书未展开）**：Schoenfeld 在恒定风险比、等分配下给出 $D\approx4(z_{1-\alpha/2}+z_{1-\beta})^2/[\ln\mathrm{HR}_1]^2$，与上式一致；更一般地 $D=(z_{1-\alpha/2}+z_{1-\beta})^2/[p_T p_C(\ln\mathrm{HR}_1)^2]$（$p_T,p_C$ 为两组事件比例），等分配 $p_T=p_C=1/2$ 时回到 $4\times$。**要点**：**决定精度的是事件数，不是入组人数**——延长随访可把 $n$ 换小；但删失、非比例风险（第 4 章 4.4 的假设）会让公式失效。**边界**：$\mathrm{HR}_1$ 接近 1 时 $D$ 按 $1/(\ln\mathrm{HR})^2$ 爆炸；非比例风险下应改用 RMST 或分段 HR（拓展选读）。

## 单元四　因果推断与目标人群（11.7）与收束（11.8）

> **阅读层级**：主线必读。原书印刷页 272–276（PDF 286–290）。

### 11.7 因果与目标人群（11.7.1–11.7.2）

**ITT（意向治疗）**：按**随机分组**分析，不管实际是否服药、是否违背方案。保住随机化带来的可比性，估的是「**分配策略**的效果」（effect of assignment），是确证性试验的默认。**PP（符合方案）**：只分析依从者，估的是「**实际服药**的效果」，但因依从性与预后相关，PP 是** observational 式比较**，有选择偏倚。

> **教学补充 / 领域共识**：在**优效**试验里 ITT 偏保守（依从差会把效应稀释向 0），故「ITT 显著」较可信；在**非劣效/等效**试验里方向反了——不依从会让两组都像对照、差异被压向 0，轻易满足「非劣」，所以**ITT 可能假阳性**，须同时报 PP 做敏感性分析，两者一致才稳。这是 11.7 最反直觉的一点。
**反事实与随机化的作用**（11.7.1，印刷页 286–287）：同一病人只能接受一种疗法，故 $\tilde Y_1,\tilde Y_2$ 不可同时观测，称为反事实变量；平均因果效应 $\theta=E(\tilde Y_1)-E(\tilde Y_2)$。随机化保证 $A_i\perp(\tilde Y_{1i},\tilde Y_{2i})$，于是
$$
\theta=E(Y_i\mid A_i=1)-E(Y_i\mid A_i=2),
$$
可用组均值差估计。**注意**：$\theta>0$ 只说明「平均而言」疗法 1 更好，不保证某个具体病人更好；个体最优选择不可识别。

**四种依从类型与 IV**（11.7.2，印刷页 288–289）：设 $A_i$ 为分配、$Z_i$ 为实际接受，病人分为服从者、始终受试新药者、始终不受试新药者、抵抗者。ITT 估「分配策略」效应；PP 估「完全依从者」效应；AT 估「实际接受」效应；IV 估
$$
\hat\theta_{\mathrm{IV}}=\frac{\hat\theta_{\mathrm{ITT}}}{\bar Z_{A=1}-\bar Z_{A=2}},
$$
即用分配 $A$ 作实际治疗 $Z$ 的工具变量。IV 的识别依赖：① 相关性（$A$ 影响 $Z$）；② 排除限制（$A$ 只通过 $Z$ 影响 $Y$）；③ 单调性（无「抵抗者」反向依从）；④ 随机化。它估的是服从者的局部平均效应（LATE），不是全人群效应；依从率差接近 0 时分母趋零、IV 爆炸。

> **因果语言**（教学补充）：11.7 把「目标人群 / 估计目标（estimand）/ 分析集」串起来——先声明要估什么（分配策略 vs 实际服药、是否把死亡/停药当作治疗失败），再选 ITT/PP/AT/IV 与相应缺失数据处理；**估计目标写不清，$\alpha$ 与结论都无从解释**。**边界**：缺失数据、交叉用药（crossover）、竞争风险都会让「估计目标」与「分析集」脱节，须在方案里用敏感性分析兜住。

**一页选择流程**（教学补充）：

1. **先定目标**：问「要证明有差异、优于、不劣于、还是等效？」——四类假设对应四个不同的原假设，不能先用优效设计、失败后再补非劣效（封闭检验原则的顺序不可逆）。
2. **再定终点与尺度**：连续型看均值差与 $\sigma$；二分类看率差、率比或 OR，并确认用合并还是单独方差；生存看 HR 与事件数。尺度不同，公式不能混用。
3. **锁定参数来源**：$\sigma$、$p_C$、$\mathrm{HR}_1$、$\Delta$ 都要来自既往数据或临床判断，并写清点估计、区间与敏感性分析；不能把点估计当已知常数。
4. **选 $\alpha$ 与功效**：优效/差异性用双侧 $\alpha$；非劣效用单侧 $\alpha$；等效用 TOST 的 $z_\alpha$ 与 $z_{\beta/2}$。监管常要求 0.025 单侧，与 0.05 双侧数值相同但概念不同。
5. **算完做三件事**：① 用非中心 $t$ 或模拟核对小样本；② 按参数上下浮动做敏感性表；③ 把入组速度、随访、脱落折算成时间与人数，确认试验可执行。

**参数不确定时怎么办**（承第 12、13 章）：若 $\sigma$ 或事件率在方案阶段无法可靠估计，可在盲态下做样本量重估（blinded sample size re-estimation），或用第 13 章的条件功效/组合检验在预先规则下加样本；不能在揭盲后看到 $p=0.06$ 再临时加人——那会把 $\alpha$ 抬到未知水平。**作者观点**：样本量不是「算一次的数字」，而是一份把假设、风险与可执行性写在一起的论证；公式只是其中最后一步。还有一条常被忽略的检查：所有公式都假设主要分析只做一次、且分析人群与设计一致；若计划做中期分析、亚组分析或多重比较，必须先把 $\alpha$ 的分配写进方案，否则算出的样本量对应的并不是最终要执行的那次检验。

### 11.8 小结（教学补充表）

| 终点 | 关键量 | 每组样本量 / 事件数 | 最敏感假设 |
|---|---|---|---|
| 连续 11.4 | $\delta,\sigma$ | $n=2\sigma^2(z_{1-\alpha/2}+z_{1-\beta})^2/\delta^2$ | 方差、正态 |
| 二分类 11.5 | $p_C,p_T$ | 正态近似或 arcsine | 率靠近 0/1 |
| 生存 11.6 | $\mathrm{HR}_1,D$ | $D=4(z_{1-\alpha/2}+z_{1-\beta})^2/(\ln\mathrm{HR}_1)^2$ | 比例风险、删失 |
| 非劣效 11.3 | $\Delta$ | 把 $\delta\to\delta+\Delta$，单侧 $\alpha$ | $\Delta$ 的历史依据 |

> **作者观点**（承前言）：按终点类型与监管承诺选公式，不偏倚学派；所有公式都要用既往数据估参数并做敏感性分析，不能把点估计当已知常数。

---

## 交互演示：图 11.1　连续型样本量的四旋钮

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 11.1　$n=2\sigma^2(z_{1-\alpha/2}+z_{1-\beta})^2/\delta^2$</p>
    <p class="viz-sub">逐个拉 $\delta,\sigma,\alpha,1-\beta$，看每组样本量按什么倍率变。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c11-d">效应 delta <output id="c11-d-out">5</output></label>
        <input type="range" id="c11-d" min="1" max="15" step="0.5" value="5">
      </div>
      <div class="ctl">
        <label for="c11-s">标准差 sigma <output id="c11-s-out">10</output></label>
        <input type="range" id="c11-s" min="2" max="25" step="1" value="10">
      </div>
      <div class="ctl">
        <label for="c11-a">alpha <output id="c11-a-out">0.05</output></label>
        <input type="range" id="c11-a" min="0.01" max="0.10" step="0.01" value="0.05">
      </div>
      <div class="ctl">
        <label for="c11-pw">功效 1-beta <output id="c11-pw-out">0.80</output></label>
        <input type="range" id="c11-pw" min="0.60" max="0.95" step="0.01" value="0.8">
      </div>
    </div>
    <div id="c11-fig1"></div>
    <div class="viz-readout" id="c11-readout1"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c11-fig1");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var dIn = document.getElementById("c11-d"), sIn = document.getElementById("c11-s"),
        aIn = document.getElementById("c11-a"), pIn = document.getElementById("c11-pw"),
        out = document.getElementById("c11-readout1");
    function nfun(d, s, a, pw) {
      return 2 * s * s * Math.pow(C.qnorm(1 - a / 2) + C.qnorm(pw), 2) / (d * d);
    }
    function draw() {
      var d = +dIn.value, s = +sIn.value, a = +aIn.value, pw = +pIn.value;
      document.getElementById("c11-d-out").textContent = d;
      document.getElementById("c11-s-out").textContent = s;
      document.getElementById("c11-a-out").textContent = C.fmt(a, 2);
      document.getElementById("c11-pw-out").textContent = C.fmt(pw, 2);
      var n0 = nfun(d, s, a, pw);
      var pts = [];
      for (var j = 0; j <= 100; j++) { var dd = 1 + 14 * j / 100; pts.push([dd, nfun(dd, s, a, pw)]); }
      var ymax = Math.min(1200, nfun(1, s, a, pw) * 1.05);
      var chart = new C.Chart(host, { height: 290, xDomain: [1, 15], yDomain: [0, ymax],
        xLabel: "效应 delta", yLabel: "每组 n", xTicks: 6, yTicks: 5,
        xFormat: function (v) { return C.fmt(v, 1); }, yFormat: function (v) { return String(Math.round(v)); } });
      chart.setScales([1, 15], [0, ymax]).axes();
      chart.line(pts, { color: "var(--series-1)", width: 2.4 });
      chart.dots([[d, n0]], { color: "var(--series-2)", r: 6 });
      out.innerHTML = "<p><strong>$\\delta=" + d + ",\\ \\sigma=" + s + ",\\ \\alpha=" + C.fmt(a, 2) + ",\\ 1-\\beta=" + C.fmt(pw, 2) + "$</strong> → 每组 $n=" + C.fmt(n0, 1) + "$（取整 " + Math.ceil(n0) + "），两组共 " + 2 * Math.ceil(n0) + " 人。</p>" +
        "<p>四旋钮：$\\delta$ 减半 → $n\\times4$；$\\sigma$ 翻倍 → $n\\times4$；$\\alpha$ 从 0.05 收到 0.01 → 约 " + C.fmt(nfun(5, 10, 0.01, 0.8) / nfun(5, 10, 0.05, 0.8), 2) + " 倍；功效 0.80→0.95 → 约 " + C.fmt(nfun(5, 10, 0.05, 0.95) / nfun(5, 10, 0.05, 0.8), 2) + " 倍。把 $\\delta$ 拉到 2.5 验证 4 倍关系。</p>";
    }
    dIn.oninput = sIn.oninput = aIn.oninput = pIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 $\delta=5,\sigma=10$，先猜每组 $n$（提示：约 63）。(2) 把 $\delta$ 拉到 2.5，验证是否约 4 倍。(3) 把 $\alpha$ 拉到 0.01、功效拉到 0.95，看两个倍率是否叠乘。

**最后解释**：样本量对「效应」和「噪声」是平方敏感，对 $\alpha$/功效是分位数平方敏感；这就是为什么方案里 $\delta$ 与 $\sigma$ 的既往估计要留余量。

## 交互演示：图 11.2　优效 / 非劣效 / 等效的置信区间位置

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 11.2　同一个 95% CI，三类假设给出三种结论</p>
    <p class="viz-sub">调估计差与标准误、非劣效界值 $\Delta$，看 CI 落在哪个判据里。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c11-th">估计差 theta_hat <output id="c11-th-out">0.0</output></label>
        <input type="range" id="c11-th" min="-3" max="3" step="0.1" value="0">
      </div>
      <div class="ctl">
        <label for="c11-se">标准误 se <output id="c11-se-out">0.8</output></label>
        <input type="range" id="c11-se" min="0.2" max="2" step="0.1" value="0.8">
      </div>
      <div class="ctl">
        <label for="c11-D">非劣效界值 Delta <output id="c11-D-out">1.5</output></label>
        <input type="range" id="c11-D" min="0.5" max="3" step="0.1" value="1.5">
      </div>
    </div>
    <div id="c11-fig2"></div>
    <div class="viz-readout" id="c11-readout2"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c11-fig2");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var tIn = document.getElementById("c11-th"), sIn = document.getElementById("c11-se"),
        DIn = document.getElementById("c11-D"), out = document.getElementById("c11-readout2");
    function draw() {
      var th = +tIn.value, se = +sIn.value, D = +DIn.value, z = 1.96;
      document.getElementById("c11-th-out").textContent = C.fmt(th, 1);
      document.getElementById("c11-se-out").textContent = C.fmt(se, 1);
      document.getElementById("c11-D-out").textContent = C.fmt(D, 1);
      var lo = th - z * se, hi = th + z * se, xmin = -4, xmax = 4;
      var sup = lo > 0, noninf = lo > -D, equiv = (lo > -D && hi < D);
      var chart = new C.Chart(host, { height: 260, xDomain: [xmin, xmax], yDomain: [0, 3],
        xLabel: "theta = T - C", yLabel: "", xTicks: 8, yTicks: 3,
        xFormat: function (v) { return C.fmt(v, 1); }, yFormat: function () { return ""; } });
      chart.setScales([xmin, xmax], [0, 3]).axes();
      chart.vline(0, { color: "var(--ink-3)", dash: "3 3", label: "0" });
      chart.vline(-D, { color: "var(--series-2)", dash: "4 2", label: "-Delta" });
      chart.vline(D, { color: "var(--series-2)", dash: "4 2", label: "Delta" });
      chart.rect(-D, 0.15, 2 * D, 0.5, { color: "var(--series-1)", opacity: 0.10 });
      chart.line([[lo, 1.5], [hi, 1.5]], { color: "var(--accent)", width: 3 });
      chart.dots([[th, 1.5]], { color: "var(--accent)", r: 6 });
      chart.label(th, 1.9, "95% CI [" + C.fmt(lo, 2) + ", " + C.fmt(hi, 2) + "]", { anchor: "middle" });
      out.innerHTML = "<p><strong>$\\hat\\theta=" + C.fmt(th, 1) + ",\\ \\se=" + C.fmt(se, 1) + ",\\ \\Delta=" + C.fmt(D, 1) + "$</strong>：95% CI $=[" + C.fmt(lo, 2) + "," + C.fmt(hi, 2) + "]$。</p>" +
        "<p>优效（CI 下界 $>0$）：<strong>" + (sup ? "成立" : "不成立") + "</strong>；非劣效（下界 $>-\\Delta$）：<strong>" + (noninf ? "成立" : "不成立") + "</strong>；等效（CI 整体在 $(-\\Delta,\\Delta)$）：<strong>" + (equiv ? "成立" : "不成立") + "</strong>。</p>" +
        "<p>把 $\\hat\\theta$ 拉到 0、$\\se$ 拉小：非劣效与等效会成立而优效仍不成立——三类结论不必一致。把 $\\Delta$ 拉大：非劣效更容易成立，但 $\\Delta$ 必须由历史对照效应与临床可接受损失<strong>预先</strong>定，事后放大等于放宽标准。</p>";
    }
    tIn.oninput = sIn.oninput = DIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 $\hat\theta=0,\se=0.8,\Delta=1.5$，先猜三类各成不成立。(2) 把 $\se$ 拉到 0.2，看等效是否成立而优效仍不成立。(3) 把 $\Delta$ 拉到 3，看非劣效是否「变容易」。

**最后解释**：非劣效/等效把「0」换成「临床界值 $\Delta$」；界值不是统计量的自由度，是临床承诺。

## 交互演示：图 11.3　非劣效界值 $\Delta$ 与样本量

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 11.3　$\Delta$ 越小，样本量按 $1/\Delta^2$ 爆炸</p>
    <p class="viz-sub">调 $\Delta$ 与预期真实差 $\theta_1$，看非劣效样本量。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c11-D2">界值 Delta <output id="c11-D2-out">1.5</output></label>
        <input type="range" id="c11-D2" min="0.3" max="3" step="0.1" value="1.5">
      </div>
      <div class="ctl">
        <label for="c11-t1">预期真实差 theta1 <output id="c11-t1-out">0.0</output></label>
        <input type="range" id="c11-t1" min="-1" max="2" step="0.1" value="0">
      </div>
      <div class="ctl">
        <label for="c11-s2">sigma <output id="c11-s2-out">10</output></label>
        <input type="range" id="c11-s2" min="5" max="20" step="1" value="10">
      </div>
    </div>
    <div id="c11-fig3"></div>
    <div class="viz-readout" id="c11-readout3"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c11-fig3");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var DIn = document.getElementById("c11-D2"), tIn = document.getElementById("c11-t1"),
        sIn = document.getElementById("c11-s2"), out = document.getElementById("c11-readout3");
    function nfun(D, t1, s) {
      var eff = D + t1;                          // 非劣效的有效应差
      return 2 * s * s * Math.pow(C.qnorm(0.95) + C.qnorm(0.8), 2) / (eff * eff);
    }
    function draw() {
      var D = +DIn.value, t1 = +tIn.value, s = +sIn.value;
      document.getElementById("c11-D2-out").textContent = C.fmt(D, 1);
      document.getElementById("c11-t1-out").textContent = C.fmt(t1, 1);
      document.getElementById("c11-s2-out").textContent = s;
      var eff = D + t1, n = nfun(D, t1, s);
      var pts = [];
      for (var j = 0; j <= 100; j++) { var dd = 0.3 + 2.7 * j / 100; pts.push([dd, Math.min(2000, nfun(dd, t1, s))]); }
      var chart = new C.Chart(host, { height: 290, xDomain: [0.3, 3], yDomain: [0, 2000],
        xLabel: "非劣效界值 Delta", yLabel: "每组 n", xTicks: 6, yTicks: 5,
        xFormat: function (v) { return C.fmt(v, 1); }, yFormat: function (v) { return String(Math.round(v)); } });
      chart.setScales([0.3, 3], [0, 2000]).axes();
      chart.line(pts, { color: "var(--series-1)", width: 2.4 });
      chart.dots([[D, Math.min(2000, n)]], { color: "var(--series-2)", r: 6 });
      out.innerHTML = "<p><strong>$\\Delta=" + C.fmt(D, 1) + ",\\ \\theta_1=" + C.fmt(t1, 1) + ",\\ \\sigma=" + s + "$</strong>：有效应差 $\\delta=\\Delta+\\theta_1=" + C.fmt(eff, 1) + "$，每组 $n=" + C.fmt(n, 1) + "$（" + Math.ceil(n) + " 人）。</p>" +
        "<p>把 $\\Delta$ 从 1.5 减到 0.75：$n$ 约变 " + C.fmt(nfun(0.75, t1, s) / nfun(1.5, t1, s), 2) + " 倍（$\\theta_1=0$ 时严格 4 倍，$1/\\Delta^2$）。把 $\\theta_1$ 拉到 1（预期试验药略优）：有效应差变大、$n$ 下降；拉到 $-1$（预期略差）：有效应差逼近 0，$n$ 爆炸。</p>" +
        "<p>$\\Delta$ 必须小于对照药相对安慰剂的历史效应，否则 assay sensitivity 失效；样本量对它的平方敏感，是 11.3 最贵的一个旋钮。</p>";
    }
    DIn.oninput = tIn.oninput = sIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 $\Delta=1.5,\theta_1=0$，先猜每组 $n$。(2) 把 $\Delta$ 减半，验证 4 倍。(3) 把 $\theta_1$ 拉到 $-1$，看有效应差趋零时曲线如何冲高。

**最后解释**：非劣效把「临床可接受损失」直接换算成样本量成本；$\Delta$ 定得越严，试验越大。

## 交互演示：图 11.4　生存终点：事件数决定精度

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 11.4　$D=4(z_{1-\alpha/2}+z_{1-\beta})^2/(\ln\mathrm{HR})^2$</p>
    <p class="viz-sub">调目标 HR 与事件发生率，看所需事件数如何换算成入组人数。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c11-hr">目标 HR <output id="c11-hr-out">0.75</output></label>
        <input type="range" id="c11-hr" min="0.5" max="0.95" step="0.01" value="0.75">
      </div>
      <div class="ctl">
        <label for="c11-ev">事件发生率 <output id="c11-ev-out">0.60</output></label>
        <input type="range" id="c11-ev" min="0.2" max="1" step="0.05" value="0.6">
      </div>
      <div class="ctl">
        <label for="c11-a2">alpha <output id="c11-a2-out">0.05</output></label>
        <input type="range" id="c11-a2" min="0.01" max="0.10" step="0.01" value="0.05">
      </div>
    </div>
    <div id="c11-fig4"></div>
    <div class="viz-readout" id="c11-readout4"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c11-fig4");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var hIn = document.getElementById("c11-hr"), eIn = document.getElementById("c11-ev"),
        aIn = document.getElementById("c11-a2"), out = document.getElementById("c11-readout4");
    function Dfun(hr, a) { return 4 * Math.pow(C.qnorm(1 - a / 2) + C.qnorm(0.8), 2) / Math.pow(Math.log(hr), 2); }
    function draw() {
      var hr = +hIn.value, ev = +eIn.value, a = +aIn.value;
      document.getElementById("c11-hr-out").textContent = C.fmt(hr, 2);
      document.getElementById("c11-ev-out").textContent = C.fmt(ev, 2);
      document.getElementById("c11-a2-out").textContent = C.fmt(a, 2);
      var D = Dfun(hr, a), n = D / ev;
      var pts = [];
      for (var j = 0; j <= 100; j++) { var h = 0.5 + 0.45 * j / 100; pts.push([h, Math.min(4000, Dfun(h, a))]); }
      var chart = new C.Chart(host, { height: 290, xDomain: [0.5, 0.95], yDomain: [0, 4000],
        xLabel: "目标 HR", yLabel: "所需事件数 D", xTicks: 6, yTicks: 5,
        xFormat: function (v) { return C.fmt(v, 2); }, yFormat: function (v) { return String(Math.round(v)); } });
      chart.setScales([0.5, 0.95], [0, 4000]).axes();
      chart.line(pts, { color: "var(--series-1)", width: 2.4 });
      chart.dots([[hr, Math.min(4000, D)]], { color: "var(--series-2)", r: 6 });
      out.innerHTML = "<p><strong>$\\mathrm{HR}_1=" + C.fmt(hr, 2) + ",\\ \\alpha=" + C.fmt(a, 2) + ",\\ 1-\\beta=0.80$</strong>：所需事件数 $D=" + C.fmt(D, 1) + "$（取整 " + Math.ceil(D) + "）。</p>" +
        "<p>若随访期内事件发生率 " + C.fmt(ev, 2) + "，需入组 $n=D/\\Pr(\\text{事件})=" + C.fmt(n, 1) + "$（" + Math.ceil(n) + " 人）；事件率提高或延长随访可把入组人数换小，但<strong>事件数不变</strong>。</p>" +
        "<p>把 HR 拉到 0.95：$D$ 按 $1/(\\ln\\mathrm{HR})^2$ 爆炸（约 " + C.fmt(Dfun(0.95, a), 0) + " 事件）；这解释了为什么「轻微获益」的三期试验要数千人。第 4 讲 4.4 的 $\\se(\\ln\\widehat{\\mathrm{HR}})\\approx2/\\sqrt D$ 就是本图的来源。</p>";
    }
    hIn.oninput = eIn.oninput = aIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 HR=0.75，先猜 $D$（提示：约 380）。(2) 把 HR 拉到 0.9，看 $D$ 涨几倍。(3) 把事件率从 0.6 拉到 1，看 $D$ 是否变化（应不变，只有 $n$ 变）。

**最后解释**：生存试验的「样本量」其实是事件数预算；入组人数只是把事件数按随访与删失折算出来的结果。

## 案例

**教学构造，非原书数据**：某确证性三期，连续终点（某评分变化），$\sigma=10$，双侧 $\alpha=0.05$、功效 0.80，比较三种设计目标：

1. **优效**：预期 $\delta=5$ → $n=2\cdot100\cdot(1.96+0.842)^2/25\approx62.8$ → 每组 63 人，共 126 人。
2. **非劣效**：$\Delta=2$（由历史对照效应 6 与「保住 2/3 疗效」的临床判断给出），预期 $\theta_1=0$ → 有效应差 2，单侧 $\alpha=0.025$ 用 $z_{0.975}$（与双侧 0.05 同分位数）→ $n=2\cdot100\cdot(1.96+0.842)^2/4\approx392$ → 每组 393 人，共 786 人。若把 $\Delta$ 收紧到 1，$n$ 变 4 倍（约 1570/组）——图 11.3 的平方律。
3. **等效**：$\Delta=2$、预期 $\theta_1=0$，TOST 需 CI 整体落在 $(-2,2)$，样本量比非劣效更大（$\delta=\Delta-|\theta_1|=2$ 但两个单侧检验各 $\alpha$，用 $z_{1-\alpha}$ 且需同时满足），约需每组 526 人；具体值由 `code/chapter-11.R` 第 2 节公式给出。
4. **生存终点变体**：若主终点换成 PFS、目标 HR=0.75 → 图 11.4 给 $D\approx379$ 事件；事件率 0.6 时需入组约 632 人。
5. **分析人群（11.7）**：主要分析 ITT；因是非劣效，须同时报 PP 做敏感性——若 ITT 与 PP 结论不一致，不能只宣布「非劣成立」，要讨论依从性、交叉用药与缺失数据。**边界**：所有 $\sigma,\Delta,\mathrm{HR}_1$ 都来自既往数据点估计，方案须做敏感性分析（$\sigma$ 上浮 10%、$\Delta$ 收紧、HR 变差）；本例不代替正式样本量论证。

## 原书例题精讲

<div class="box">
<div class="ex-num">例题 11.1　连续型：优效 vs 非劣效的样本量</div>
<p>$\sigma=10,\alpha=0.025$（单侧）、功效 0.80，预期差 $\theta=5$；若非劣效 $\Delta=2,\theta=0$。各需每组多少人？</p>
<details><summary>展开答案</summary>
<div><p>优效：$n=2\cdot100(1.96+0.8416)^2/25=62.8$→每组 63。非劣效：$n=2\cdot100(1.96+0.8416)^2/4=392.4$→每组 393。**读法**：非劣效的「有效应差」是 $\Delta$ 而非 $\theta$；$\Delta=2$ 只有优效应差 5 的 40%，样本量按平方律约为 $25/4=6.25$ 倍。</p></div>
</details>
</div>

<div class="box">
<div class="ex-num">例题 11.2　非中心 $t$ 与正态近似的差</div>
<p>同上优效参数，方差未知。用非中心 $t$ 精确求每组 $n$，与正态近似 62.8 比较。</p>
<details><summary>展开答案</summary>
<div><p>R `power.t.test(delta=5,sd=10,power=0.8,sig.level=0.05,type="two.sample")` 给每组 63.77→64 人，比正态近似多约 1 人。原因：方差未知用 $t_{\nu,\alpha/2}$ 临界值，$\nu=n_1+n_2-2$ 越小，$t$ 比 $z$ 大得越多；每组 60+ 时差约 1%–2%，每组 <20 时差可达 5%–10%。**做法**：小样本方案应直接用非中心 $t$ 或模拟，不要只写正态公式。</p></div>
</details>
</div>

<div class="box">
<div class="ex-num">例题 11.3　不等分配 $r=2$ 的代价</div>
<p>$\sigma=10,\theta=5,\alpha=0.05$ 双侧、功效 0.80，$n_1/n_2=2$。求 $n_1,n_2$ 与总样本，并与等分配比较。</p>
<details><summary>展开答案</summary>
<div><p>$n_2=(1+1/2)\cdot100(1.96+0.8416)^2/25=47.09$→48；$n_1=2n_2=94.2$→95；总 143 人。等分配总 126 人，多 17 人（约 13.5%）。**原因**：信息量按 $1/n_1+1/n_2$ 计，在总样本固定时 $n_1=n_2$ 使和最小；$r=2$ 把更多病人分到试验组，代价是总样本增加。原书图 11.2 给出同样的功效损失曲线。</p></div>
</details>
</div>

<div class="box">
<div class="ex-num">例题 11.4　二分类：合并 vs 单独方差</div>
<p>$p_C=0.2,p_T=0.4,\alpha=0.05$ 双侧、功效 0.80。分别用合并方差与单独方差算每组 $n$。</p>
<details><summary>展开答案</summary>
<div><p>合并：$\bar p=0.3$，$n=\frac{2}{0.04}[1.96\sqrt{2\cdot0.3\cdot0.7}+0.8416\sqrt{0.2\cdot0.8+0.4\cdot0.6}]^2=81.2$→82/组。单独方差：$n=\frac{2(1.96+0.8416)^2}{0.04}(0.16+0.24)=78.5$→79/组。差约 3.4%，在 $p$ 靠近 0/1 时扩大。**要点**：两套公式都常见，方案必须写明用哪套；不能用一套算样本、另一套做检验。</p></div>
</details>
</div>

<div class="box">
<div class="ex-num">例题 11.5　生存终点：事件数与入组人数</div>
<p>目标 $\mathrm{HR}=0.75$，$\alpha=0.05$ 双侧、功效 0.80，随访期事件率 0.6。求 $D$ 与入组人数。</p>
<details><summary>展开答案</summary>
<div><p>$D=4(1.96+0.8416)^2/(\ln0.75)^2=379.4$→380 事件；$n=D/0.6=632.3$→633 人。若事件率提高到 1.0，$n=380$，但 $D$ 不变。**读法**：事件数是精度预算，入组人数只是按随访与删失折算；延长随访或提高事件率可减少入组，但不能减少事件数。</p></div>
</details>
</div>

<div class="box">
<div class="ex-num">例题 11.6　ITT、PP、AT 与 IV 的数</div>
<p>教学构造：分配组 1 共 100 人、组 2 共 100 人。组 1 中 80 人依从、20 人转到组 2；组 2 中 20 人转到组 1、80 人依从。响应数：组 1 依从者 48、组 1 转出者 2；组 2 转入者 8、组 2 依从者 16。算 ITT、PP、AT、IV。</p>
<details><summary>展开答案</summary>
<div><p>ITT：组 1 响应 $48+2=50/100=0.50$；组 2 响应 $8+16=24/100=0.24$；$\hat\theta_{\mathrm{ITT}}=0.26$。PP：组 1 依从者 $48/80=0.60$；组 2 依从者 $16/80=0.20$；$\hat\theta_{\mathrm{PP}}=0.40$。AT：实际接受疗法 1 者 $48+8=56/100=0.56$；实际接受疗法 2 者 $2+16=18/100=0.18$；$\hat\theta_{\mathrm{AT}}=0.38$。IV：$\hat\theta_{\mathrm{IV}}=0.26/(0.8-0.2)=0.433$。**读法**：ITT 0.26 被非依从稀释；PP 0.40 是理想依从下的效应；AT 0.38 受转组选择影响；IV 0.433 估服从者效应，介于 PP 与 AT 之间。四个数回答的是四个不同问题。</p></div>
</details>
</div>

<div class="box">
<div class="ex-num">例题 11.7　等效试验的 $\beta/2$</div>
<p>$\sigma=10,\delta_E=2,\theta=0,\alpha=0.025$ 单侧、功效 0.80。用 TOST 保守近似求每组 $n$。</p>
<details><summary>展开答案</summary>
<div><p>$n=4\cdot100(z_{0.975}+z_{0.90})^2/4=100(1.96+1.2816)^2=1050.7$→每组 526，总 1052。与非劣效 $\Delta=2$ 的 393/组相比，等效约需 2.7 倍：因为 TOST 要同时排除「差于 $-\Delta$」和「优于 $+\Delta$」，$\beta$ 换成 $\beta/2$ 使 $z$ 从 0.8416 升到 1.2816。**边界**：这是保守近似；精确值需对双单侧检验的联合功效数值计算。</p></div>
</details>
</div>

## 练习

<div class="exercise">
<div class="ex-num">练习 11.1　定义：三类假设与判据</div>
<p>写出优效、非劣效、等效的 $H_0$ 与 CI 判据，说明 $\Delta$ 由谁定。</p>
<details><summary>展开答案</summary>
<div><p>优效 $H_0:\theta\le0$，95% CI 下界 $>0$；非劣效 $H_0:\theta\le-\Delta$，CI 下界 $>-\Delta$（单侧 $\alpha$）；等效 $H_0:\theta\le-\Delta$ 或 $\theta\ge\Delta$，CI 整体在 $(-\Delta,\Delta)$（TOST 双单侧）。$\Delta$ 由历史对照药相对安慰剂的效应（meta 分析）+ 临床可接受损失共同预先确定，写进方案；不是统计量，不能事后调。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.2　推导：连续型样本量</div>
<p>从 $\bar Y_T-\bar Y_C\sim\mathrm{N}(\theta,2\sigma^2/n)$ 推导 $n=2\sigma^2(z_{1-\alpha/2}+z_{1-\beta})^2/\delta^2$，并给四个倍率。</p>
<details><summary>展开答案</summary>
<div><p>拒绝域 $\hat\theta>z_{1-\alpha/2}\se$，$\se=\sqrt{2\sigma^2/n}$；功效条件 $\delta/\se=z_{1-\alpha/2}+z_{1-\beta}$，解出 $n$。$\delta$ 减半 ×4，$\sigma$ 翻倍 ×4，$\alpha$:0.05→0.01 约 1.42 倍，功效 0.80→0.95 约 1.66 倍（图 11.1）。R 见 `code/chapter-11.R` 第 1 节。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.3　推导：生存终点事件数</div>
<p>由 $\se(\ln\widehat{\mathrm{HR}})\approx2/\sqrt D$ 推导 $D\approx4(z_{1-\alpha/2}+z_{1-\beta})^2/(\ln\mathrm{HR}_1)^2$，说明为何入组人数不是精度来源。</p>
<details><summary>展开答案</summary>
<div><p>检验 $|\ln\widehat{\mathrm{HR}}|/\se>z_{1-\alpha/2}$，功效要求 $|\ln\mathrm{HR}_1|/\se=z_{1-\alpha/2}+z_{1-\beta}$；代入 $\se=2/\sqrt D$ 得 $D=4(z_{1-\alpha/2}+z_{1-\beta})^2/(\ln\mathrm{HR}_1)^2$。Cox 偏似然的信息只来自**事件时刻的风险集**（第 4 讲 4.4），未发生事件者不贡献 $\ln\mathrm{HR}$ 信息，故精度由 $D$ 定；$n=D/\Pr(\text{事件})$ 只是折算。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.4　数值/代码：$\Delta$ 减半的代价</div>
<p>连续型非劣效，$\sigma=10,\theta_1=0,\alpha=0.05,1-\beta=0.8$，$\Delta=2$ 与 $\Delta=1$ 各需每组多少人？</p>
<details><summary>展开答案</summary>
<div><p>有效应差 $\delta=\Delta+\theta_1=\Delta$，单侧 0.025 用 $z=1.96$：$\Delta=2$ → $n=2\cdot100\cdot(1.96+0.842)^2/4\approx392$；$\Delta=1$ → $\approx1568$，正好 4 倍。R 见 `code/chapter-11.R` 第 2 节。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.5　反例与边界：assay sensitivity 失效</div>
<p>对照药相对安慰剂的历史效应是 1.5，方案把非劣效界值定为 $\Delta=2$。会发生什么？</p>
<details><summary>展开答案</summary>
<div><p>$\Delta$ 大于历史效应，意味着「比安慰剂还差一点」的药也可能被判非劣——试验失去检出「其实无效」的能力（assay sensitivity 失效），结论不可信。$\Delta$ 必须小于历史效应（常取其一部分，如保住 50%–75% 疗效），并由历史 meta 分析 + 临床判断论证；监管审评会直接质疑超界值设定。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.6　反例与边界：非劣效下的 ITT</div>
<p>某非劣效试验 30% 病人停药/交叉到对照，ITT 显示非劣成立、PP 显示差异超出 $-\Delta$。该宣布成功吗？</p>
<details><summary>展开答案</summary>
<div><p>不该直接宣布。非劣效里不依从会把两组差异压向 0，**ITT 偏宽松甚至假阳性**；PP 才是更接近「实际服药效果」的敏感性分析。两结论不一致时须讨论依从性、交叉用药、缺失数据与估计目标（11.7），并做多重敏感性/最差情形分析；通常要求 ITT 与 PP 一致才稳健。这与优效试验「ITT 偏保守」的方向相反。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.7　数值/代码：二分类样本量两种近似</div>
<p>$p_C=0.2,p_T=0.4,\alpha=0.05,1-\beta=0.8$，用正态近似与 arcsine 各算每组 $n$，说明差别。</p>
<details><summary>展开答案</summary>
<div><p>正态近似：$\bar p=0.3$，$n\approx[z_{0.975}\sqrt{2\cdot0.3\cdot0.7}+z_{0.8}\sqrt{0.2\cdot0.8+0.4\cdot0.6}]^2/0.2^2\approx[1.96\cdot0.648+0.842\cdot0.632]^2/0.04\approx79.4$。arcsine：$h(p)=2\arcsin\sqrt p$，$\var(h(\hat p))\approx1/n$（每组），两样本差方差 $2/n$，故 $n\approx2(1.96+0.842)^2/[h(0.4)-h(0.2)]^2\approx72.6$。两者差约 9%，在 $p$ 靠近 0/1 时更大；R 第 3 节给精确值并附模拟功效对照。**要点**：不同近似可差 10%–30%，方案须写明用了哪个、并做功效核对。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.8　反例与边界：非比例风险</div>
<p>目标 HR=0.75 用 11.6 公式定样本量，但真实试验里两组曲线 12 个月后才分开（延迟效应）。会怎样？</p>
<details><summary>展开答案</summary>
<div><p>Schoenfeld 公式假设**恒定风险比**；延迟效应下早期事件几乎不提供 $\ln\mathrm{HR}$ 信息，实际 $\se$ 大于 $2/\sqrt D$，按公式定的 $D$ 会**功效不足**。处理：用分段 HR、RMST（限制平均生存时间）或加权 log-rank 做样本量与主要分析，并在方案里写明；比例风险假设用第 4 讲 4.4 的残差/时变系数检验核查。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.9　方法对比：ITT vs PP</div>
<p>分别说明优效与非劣效下 ITT 的偏倚方向，并说 11.7 的「估计目标」为什么先于分析集。</p>
<details><summary>展开答案</summary>
<div><p>优效：不依从稀释效应 → ITT 偏保守（偏向 0），「ITT 显著」较可信；非劣效：不依从把差异压向 0 → 更易满足非劣，ITT 偏宽松，须 PP 敏感性。估计目标（estimand）先声明「估什么」（分配策略 vs 实际服药、是否把停药/死亡当失败），再决定 ITT/PP 与缺失处理；目标不清，$\alpha$、CI 与结论都无从解释，事后挑分析集等于挑结论。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.10　设计判断：公式与模拟</div>
<p>$\sigma$ 的既往点估计是 10，但不同研究给到 8–14。方案只按 10 定 $n$，风险是什么？怎么做？</p>
<details><summary>展开答案</summary>
<div><p>$n\propto\sigma^2$：$\sigma=14$ 时实际功效从 0.80 掉到约 0.55（约 1.96 倍样本量才补回），试验可能白做。做法：用既往数据的**上置信限**（或 14）定 $n$、做敏感性分析表、必要时用第 12/13 章的盲态样本量重估（在预先规则下保 $\alpha$）；同理 $\Delta,\mathrm{HR}_1,p_C$ 都要留余量。R 的公式值 + 模拟功效对照见 `code/chapter-11.R` 第 4 节。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.11　数值：非中心 $t$ 与正态近似</div>
<p>$\delta=5,\sigma=10,\alpha=0.05$ 双侧、功效 0.80。正态近似给每组 63；非中心 $t$ 给多少？小样本时差为什么更大？</p>
<details><summary>展开答案</summary>
<div><p>非中心 $t$ 给每组约 64（`power.t.test` 63.77）。$t_{\nu,\alpha/2}$ 随 $\nu$ 减小而大于 $z_{\alpha/2}$，且非中心 $t$ 的尾部与正态不同；每组 60+ 时差约 1%，每组 10–20 时可达 5%–10%。**做法**：小样本用非中心 $t$ 或模拟；大样本可用正态近似并说明。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.12　推导：非劣效的有效应差</div>
<p>从 $H_0:\theta\le-\Delta$ 出发，推导为什么样本量公式的分母是 $(\theta+\Delta)^2$，并说明 $\theta=0$ 时简化为 $\Delta^2$。</p>
<details><summary>展开答案</summary>
<div><p>拒绝域为 $(\hat\theta+\Delta)/\se>z_\alpha$。在真实差 $\theta$ 下，$\hat\theta\sim\mathrm N(\theta,\se^2)$，故功效条件为 $(\theta+\Delta)/\se=z_\alpha+z_\beta$，即 $\se=(\theta+\Delta)/(z_\alpha+z_\beta)$。等分配 $\se=\sigma\sqrt{2/n}$，平方解得 $n=2\sigma^2(z_\alpha+z_\beta)^2/(\theta+\Delta)^2$（每组；总样本乘 2 即 $4\sigma^2...$）。$\theta=0$ 时分母为 $\Delta^2$。**注意**：若预期试验药略优 $\theta>0$，分母变大、$n$ 变小；若预期略差 $\theta<0$，分母变小、$n$ 变大。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.13　数值：等效试验的 $\beta/2$</div>
<p>$\sigma=10,\delta_E=2,\theta=0,\alpha=0.025$ 单侧、功效 0.80。算等效试验每组 $n$，并与非劣效比较。</p>
<details><summary>展开答案</summary>
<div><p>$n=4\cdot100(z_{0.975}+z_{0.90})^2/4=100(1.96+1.2816)^2=1050.7$→每组 526。非劣效用 $z_{0.80}=0.8416$，每组 393；等效多约 34%。**原因**：TOST 要两个单侧检验同时显著，保守近似把 $\beta$ 换成 $\beta/2$，$z$ 从 0.8416 升到 1.2816；真实差越接近 $\delta_E$，$n$ 越大。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.14　数值/代码：合并 vs 单独方差</div>
<p>$p_C=0.2,p_T=0.4,\alpha=0.05$ 双侧、功效 0.80。两套公式各给每组多少人？差多少？</p>
<details><summary>展开答案</summary>
<div><p>合并方差 81.2→82/组；单独方差 78.5→79/组；差 3 人（约 3.4%）。$p$ 靠近 0/1 时合并方差与单独方差的差异扩大，因为 $\bar p(1-\bar p)$ 与 $p_1(1-p_1)+p_2(1-p_2)$ 的比值偏离 1 更远。**做法**：方案预先写明用哪套，并与主要检验统计量保持一致。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.15　数值：事件数与入组</div>
<p>$\mathrm{HR}=0.75,\alpha=0.05$ 双侧、功效 0.80，事件率 0.6。求 $D$、$n$；若事件率降到 0.4，$n$ 变多少？</p>
<details><summary>展开答案</summary>
<div><p>$D=379.4$→380；$n=380/0.6=632.3$→633。事件率 0.4 时 $n=380/0.4=950$，但 $D$ 仍 380。**读法**：事件率只影响入组人数，不影响事件数预算；若入组慢或随访短，事件率下降会把试验拖长，而不是降低精度要求。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.16　数值：IV 与依从率</div>
<p>ITT 估计 $\hat\theta_{\mathrm{ITT}}=0.20$，组 1 依从率 0.9、组 2 依从率 0.6（均指实际接受疗法 1 的比例）。算 IV 估计；若组 2 依从率升到 0.8，IV 怎么变？</p>
<details><summary>展开答案</summary>
<div><p>$\hat\theta_{\mathrm{IV}}=0.20/(0.9-0.6)=0.667$。若组 2 依从率升到 0.8，分母 0.1，IV=2.0。**读法**：依从率差越小，IV 分母越接近 0，估计越不稳定、方差越大；当两组依从率相同（分母 0）时 IV 不可识别。IV 估的是服从者效应，不能外推到全人群。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.17　设计判断：ITT 还是 PP 主分析</div>
<p>某非劣效试验，30% 病人停药/交叉，ITT 显示非劣成立、PP 显示超过 $-\Delta$。方案应把哪个当主分析？如何报告？</p>
<details><summary>展开答案</summary>
<div><p>主分析通常仍按 ITT（监管要求保住随机化），但非劣效下 ITT 偏宽松，必须同时报 PP/AT/IV 作敏感性分析，并预先写清「若 ITT 与 PP 不一致如何解释」。本例两结论冲突，不能只宣布成功；应讨论依从性、交叉用药、缺失数据与估计目标，做最差情形/多重敏感性分析，必要时下「结果不稳健」的结论。**要点**：非劣效的 ITT 方向与优效相反，不能套用「ITT 保守所以更可信」的直觉。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 确证性试验 | confirmatory trial | 三期，$\alpha$ 对监管承诺 |
| 优效检验 | superiority test | $H_0:\theta\le0$ |
| 非劣效检验 | non-inferiority test | $H_0:\theta\le-\Delta$ |
| 等效检验 | equivalence test | TOST 双单侧 |
| 非劣效界值 | non-inferiority margin | $\Delta$，临床设定 |
| 双单侧检验 | two one-sided tests (TOST) | 等效的标准方法 |
| 检测灵敏度 | assay sensitivity | 试验能否检出无效药 |
| 置信区间对偶 | CI duality | CI 位置 ↔ 检验结论 |
| 样本量 | sample size | 每组 $n$ |
| 效应量 | effect size | $\delta$ |
| 标准差 | standard deviation | $\sigma$ |
| 检验水准 | significance level | $\alpha$ |
| 功效 | power | $1-\beta$ |
| ANCOVA | analysis of covariance | 基线调整，$\sigma^2(1-\rho^2)$ |
| 设计效应 | design effect | 分层/多中心的放大 |
| arcsine 变换 | arcsine transformation | 二分类样本量变体 |
| 风险比 | hazard ratio (HR) | 生存终点效应量 |
| 事件数 | number of events | $D$，精度来源 |
| Schoenfeld 公式 | Schoenfeld formula | $D=4(z_{1-\alpha/2}+z_{1-\beta})^2/(\ln HR)^2$ |
| 比例风险 | proportional hazards | 恒定 HR 假设 |
| 限制平均生存时间 | RMST | 非比例风险替代 |
| 意向治疗 | intention-to-treat (ITT) | 按随机分组分析 |
| 符合方案 | per-protocol (PP) | 只分析依从者 |
| 估计目标 | estimand | 先声明「估什么」 |
| 交叉用药 | treatment crossover | 依从性偏倚来源 |
| 敏感性分析 | sensitivity analysis | 换假设看结论是否稳 |
| 差异性检验 | test of difference | $H_0:\theta=0$ 双侧 |
| 实际治疗分析 | as-treated (AT) | 按实际接受疗法 |
| 辅助变量 | instrumental variable (IV) | 用随机分配作工具 |
| 局部平均处理效应 | local average treatment effect (LATE) | IV 的目标量 |
| 依从者 | complier | $A=Z$ 的病人 |
| 始终受试者 | always-taker | 无论分配都接受新药 |
| 始终不受试者 | never-taker | 无论分配都不接受新药 |
| 抵抗者 | defier | 反向依从，IV 假设排除 |
| 排除限制 | exclusion restriction | $A$ 只通过 $Z$ 影响 $Y$ |
| 单调性 | monotonicity | 无抵抗者 |
| 封闭检验原则 | closed testing principle | 非劣效后可直接判优效 |
| 非中心 $t$ 分布 | noncentral $t$ distribution | 方差未知时的精确功效 |
| 非中心参数 | noncentrality parameter | $c=\theta/\se$ |
| 合并方差 | pooled variance | $H_0$ 下合并两组率 |
| 单独方差 | unpooled variance | 各组各自估方差 |
| 设计效应 | design effect | 分层/多中心放大 |
| 基线协变量调整 | ANCOVA | $\sigma^2(1-\rho^2)$ |
| 入组期 | accrual period | $\tau_a$ |
| 随访期 | follow-up period | $\tau_f$ |
| 超几何分布 | hypergeometric distribution | Log-rank 的零分布 |
| 竞争风险 | competing risk | 影响估计目标与分析集 |


## 易错点

1. **把非劣效当「证明一样」**：它只证明没差到 $-\Delta$ 以外（11.3）。
2. **$\Delta$ 事后定或放大**：等于放宽标准；且不得大于对照历史效应（练习 11.5）。
3. **非劣效用双侧 $\alpha/2$ 的分位数**：单侧 $\alpha$ 用 $z_{1-\alpha}$（常与双侧 $\alpha$ 的 $z_{1-\alpha/2}$ 数值相同，但概念不同）。
4. **样本量只按点估计 $\sigma,\Delta,\mathrm{HR}_1$**：须留余量 + 敏感性分析（练习 11.10）。
5. **把 $n\propto\delta$ 记成线性**：平方律，$\delta$ 减半 ×4（图 11.1）。
6. **二分类率靠近 0/1 仍用正态近似**：改用 arcsine 或精确二项（练习 11.7）。
7. **生存试验按入组人数定精度**：是事件数 $D$ 决定（图 11.4）。
8. **非比例风险下照用 Schoenfeld 公式**：功效不足（练习 11.8）。
9. **非劣效只看 ITT 就宣布成功**：ITT 在此偏宽松，须 PP 敏感性（练习 11.6）。
10. **估计目标写不清就选分析集**：事后挑 ITT/PP 等于挑结论（11.7）。
11. **优效与非劣效的 ITT 偏倚方向记反**：优效保守、非劣效宽松。
12. **等效样本量照抄非劣效**：TOST 两个单侧检验 + $\delta=\Delta-|\theta_1|$，通常更大。
13. **混淆率差 / 率比 / OR 的样本量尺度**：第 3 章 3.2 的 OR 尺度不同。
14. **编造原书 11.4–11.6 的表内数值**：标「待核」，回 PDF 印刷页 258–272 核对。
15. **沿用上一本英文书的样本量数据/设定**：本书 11.x 独立，按中文原著核对。
16. **把章名写成「三期临床试验设计」**：原书无「设计」二字（见本讲标题）。
17. **非劣效/等效的 $\alpha$ 与优效混用**：非劣效用单侧 $\alpha$；等效用 TOST 的 $z_\alpha$ 与 $z_{\beta/2}$，不是普通双侧 $z_{\alpha/2}$ 与 $z_\beta$（例题 11.7）。
18. **非劣效分母只写 $\Delta$ 而忽略 $\theta$**：有效应差是 $\theta+\Delta$；预期试验药更优（$\theta>0$）时样本量下降，预期更差时上升（练习 11.12）。
19. **合并方差与单独方差两套公式混用**：算样本用一套、做检验用另一套，$\alpha$ 与功效对不上；方案须锁定一套（练习 11.14）。
20. **把 IV 当「全人群效应」**：IV 估的是服从者 LATE；依从率差接近 0 时分母趋零、方差爆炸（练习 11.16）。
21. **非劣效先看优效再回头做非劣效**：优效设计通常没预先指定 $\Delta$，事后补做破坏封闭检验原则；顺序只能「先非劣、显著后再优效」（11.3）。
22. **生存试验把入组人数当精度**：$D$ 才是精度；事件率下降只增加入组/随访时间，不降低事件数要求（例题 11.5）。


## 原书问题记录

| 位置 | 现象 | 处理 |
|---|---|---|
| 11.1 简介 / 11.8 小结 | 整理文本各出现两次同名标题（一次无页码、一次带页码） | 已核：判定为抽取重复；本讲各保留一个 |
| 章名 | 原书为「三期临床试验的统计方法」，不含「设计」 | 本讲标题沿用原题；`CHAPTER_SPECS.md` 已注明，标「已核」 |
| 11.4–11.6 样本量公式（印刷页 270–286） | 文本层有完整公式：连续型非中心 $t$、不等分配、非劣效/等效的 $\beta/2$、二分类合并/单独方差、Log-rank 与指数入组 | 已按文本层重写；原书未给统一数值表，本讲用例题与 `code/chapter-11.R` 重算 |
| 11.7 估计目标/分析集（印刷页 286–289） | 文本层给出反事实、ITT/PP/AT/IV 四个估计量与四类依从者 | 已按文本层重写；「估计目标（estimand）」是现代监管术语，原书用「目标分析人群」，本讲标注为教学补充 |
| 11.2 四类检验（印刷页 267–269） | 原书用 $\delta_N,\delta_E$，本讲统一写 $\Delta$ | 已在正文说明对应关系，避免符号冲突 |

> 说明：正文公式与分析框架已按整理文本层核对；原书 11.4–11.6 的数值示例多为表/图，本讲不照抄未核数字，例题均为按原书公式的计算。

## 复现记录

- 环境：R 4.6.0（2026-04-24），macOS，`/usr/bin/time -p` 计时。
- 脚本：`code/chapter-11.R`，固定种子 `20261211`；只用 R 基础包。
- 复算内容：① 连续型样本量与四旋钮倍率（图 11.1、练习 11.2）；② 优效/非劣效/等效的 CI 判据与 $\Delta$ 平方律（图 11.2/11.3、练习 11.1/11.4）；③ 二分类正态近似、arcsine 与模拟功效（练习 11.7）；④ 生存事件数 $D$ 与入组人数折算（图 11.4、练习 11.3）；⑤ 公式样本量 vs 模拟功效（练习 11.10）；⑥ 非中心 $t$ 精确样本量（例题 11.2）；⑦ 不等分配 $r=2$（例题 11.3）；⑧ 等效试验 $\beta/2$（例题 11.7）；⑨ 二分类合并/单独方差（例题 11.4）；⑩ ITT/PP/AT/IV 数值例（例题 11.6）。
- 实际运行（2026-11-07，命令 `/usr/bin/time -p Rscript code/chapter-11.R`）：

```text
R: R version 4.6.0 (2026-04-24) 

[1] 连续型样本量（每组）
delta=5,sigma=10,alpha=.05,power=.80 -> n = 62.8 
delta 减半 2.5 -> 251.2 (×4)
sigma 翻倍 20  -> 251.2 (×4)
alpha=.01     -> 93.4 (×1.49)
power=.95     -> 104 (×1.66)

[2] 三类判据与 Delta 敏感性
  theta=0 se=0.8 Delta=1.5: CI=[-1.57,1.57] 优效=0 非劣=1 等效=1
  theta=0 se=0.2 Delta=1.5: CI=[-0.39,0.39] 优效=0 非劣=1 等效=1
  theta=2 se=0.4 Delta=1.5: CI=[1.22,2.78] 优效=1 非劣=1 等效=0
  非劣效 Delta=2, theta1=0 -> n/组 = 392.4 
  非劣效 Delta=1, theta1=0 -> n/组 =1569.8 (×4)
  非劣效 Delta=2, theta1=1 -> n/组 = 174.4 

[3] 二分类样本量（pC=0.2, pT=0.4）
  正态近似 n/组 = 81.2 
  arcsine   n/组 = 80.3 
  差 = -0.9 （率靠近 0/1 时近似差异更大，须说明用了哪个）
  正态近似 n=82 模拟功效 =0.807
  arcsine   n=81 模拟功效 =0.803

[4] 生存终点（1-beta=0.8）
  HR=0.6 -> D =120.3
  HR=0.75 -> D =379.4
  HR=0.9 -> D =2828.2
  HR=0.95 -> D =11932.9
  HR=0.75, 事件率 0.6 -> 入组 n =632.3；事件率 1.0 -> n =379.4（D 不变）

[5] sigma 不确定性对功效的影响
  n=63 真 sigma=8 -> 模拟功效 =0.939
  n=63 真 sigma=10 -> 模拟功效 =0.794
  n=63 真 sigma=12 -> 模拟功效 =0.642
  n=63 真 sigma=14 -> 模拟功效 =0.512

[6] 非中心 t 精确样本量（delta=5, sd=10, 双侧 alpha=.05, power=.80）
  每组 n = 64 （正态近似 62.8 ）

[7] 不等分配 r=n1/n2=2（sigma=10, delta=5）
  n2 = 47.09  n1 = 94.19  总 = 141.28 （等分配总 = 125.6 ）

[8] 等效试验（deltaE=2, sigma=10, 单侧 alpha=.025, power=.80）
  总 n = 1050.7 ，每组 = 525.4 （非劣效 Delta=2 每组 = 392.4 ）

[9] 二分类合并/单独方差（pC=0.2, pT=0.4）
  合并方差 总 n = 162.4 （每组 81.2 ）；单独方差 总 n = 157 （每组 78.5 ）

[10] ITT/PP/AT/IV（教学构造）
  ITT = 0.26  PP = 0.4  AT = 0.38  IV = 0.433 

完成。
real 2.29
user 2.24
sys 0.02
```

- 未执行：无。本脚本退出码 0；上方 `real` 行为实际耗时。

## 复习清单

- [ ] 我能写出三类假设与 CI 判据。
- [ ] 我知道 $\Delta$ 由谁、在什么时候定。
- [ ] 我能解释 assay sensitivity 为什么要求 $\Delta$ 小于历史效应。
- [ ] 我能推导连续型样本量公式。
- [ ] 我能说出四旋钮各自的倍率。
- [ ] 我知道不等分配与 ANCOVA 怎么改公式。
- [ ] 我能用正态近似与 arcsine 各算二分类样本量。
- [ ] 我知道率靠近 0/1 时近似失效。
- [ ] 我能由 $\se(\ln HR)\approx2/\sqrt D$ 推事件数公式。
- [ ] 我知道精度由事件数而非入组人数决定。
- [ ] 我知道非比例风险下公式会功效不足。
- [ ] 我能区分 ITT 与 PP 估的是什么效果。
- [ ] 我能说出优效/非劣效下 ITT 的偏倚方向为何相反。
- [ ] 我知道估计目标要先于分析集声明。
- [ ] 我能列出等效试验样本量更大的两个原因。
- [ ] 我能为 $\sigma$ 不确定做敏感性分析。
- [ ] 我能复现 `code/chapter-11.R` 的三类样本量与模拟功效。
- [ ] 我能把 `pagemark p.N` 换算成印刷页（减 14）。
- [ ] 我记得原书章名不含「设计」二字。
- [ ] 我能写出四类检验（差异/优效/非劣效/等效）的原假设。
- [ ] 我能解释非劣效与优效的 ITT 偏倚方向为何相反。
- [ ] 我能写出 ITT、PP、AT、IV 四个估计量。
- [ ] 我能说明 IV 的四个识别假设与 LATE。
- [ ] 我能写出非中心 $t$ 的功效公式与样本量方程。
- [ ] 我能算不等分配 $r=2$ 的样本量与代价。
- [ ] 我能写出非劣效与等效的连续型公式，并解释 $\beta/2$。
- [ ] 我能写出二分类合并/单独方差两套公式。
- [ ] 我能写出 Log-rank 统计量与 $D/4$ 方差近似。
- [ ] 我能由 $D$ 与入组率/随访期算入组人数。
- [ ] 我能解释封闭检验原则与「顺序不可逆」。
- [ ] 我能为 $\sigma$ 不确定、事件率不确定各写一条敏感性分析。
- [ ] 我知道本章哪些内容是「教学补充」而非原书正文。

## 延伸阅读

- Chow, S.-C., Shao, J. & Wang, H. (2007). *Sample Size Calculations in Clinical Research* (2nd ed.). Chapman & Hall/CRC. —— 原书 11.1 引用的样本量标准参考。
- Julious, S. A. (2010). *Sample Sizes for Clinical Trials*. Chapman & Hall/CRC. —— 连续/二分类/生存三类终点的实用公式与案例。
- Schoenfeld, D. A. (1981). The asymptotic properties of nonparametric tests for comparing survival distributions. *Biometrika*, 68(1), 316–319. —— 11.6 事件数公式的来源。
- Collett, D. (1994). *Modelling Survival Data in Medical Research*. Chapman & Hall. —— Log-rank 与指数分布样本量的推导。
- Lachin, J. M. & Foulkes, M. A. (1986). Evaluation of sample size and power for analyses of survival with allowance for nonuniform patient entry, losses to follow-up, noncompliance, and stratification. *Biometrics*, 42(3), 507–519. —— 入组期/随访期折算的经典处理。
- Lakatos, E. (1988). Sample sizes based on the log-rank statistic in complex clinical trials. *Biometrics*, 44(1), 229–241. —— 非恒定入组与删失下的样本量。
- Moyé, L. A. (2003). *Multiple Analyses in Clinical Trials: Fundamentals for Investigators*. Springer. —— 封闭检验原则与非劣效后优效检验。
- Angrist, J. D., Imbens, G. W. & Rubin, D. B. (1996). Identification of causal effects using instrumental variables. *JASA*, 91(434), 444–455. —— 11.7 IV 与 LATE 的原始文献。
- Bang, H. & Davis, C. E. (2007). On estimating treatment effects in randomized trials with noncompliance: a review. *Statistics in Medicine*, 26(9), 1864–1882. —— ITT/PP/AT/IV 的比较综述。
- Fisher, L. D. et al. (1990). Intention to treat in clinical trials. In *Statistical Methods for Clinical Trials*. —— ITT 原则的监管与统计论述。

> **下一讲**：[第 12 章　成组序贯设计](12-group-sequential.html) —— 样本量定好了，能不能中途看数据、提前宣布成功？多次检验会怎样膨胀 $\alpha$，Pocock 与 O'Brien–Fleming 边界又怎么把它按回去。
