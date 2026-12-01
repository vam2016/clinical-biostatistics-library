# 第 10 章　二期临床试验设计的统计方法

> **一句话地图**：一期解决了「给多少剂量」（第 7–9 章），二期要回答「这药值不值得进三期」。本章把第 2 章的后验变成「继续还是停」的决策：从频率学派的 Simon 两阶段，走到贝叶斯两阶段、后验概率设计、预测概率设计、随机化预测监控；再处理二元疗效-毒性结果、单臂转双臂的假设检验转换，最后接上一期二期无缝。38 页，与第 2、12 章并列为全书最长章之一，同一讲内分四个学习单元。先修：第 2 讲后验/预测概率/Beta-Binomial、第 5 讲二期目标、第 7 讲一期（10.9）、第 1 讲假设检验。

## 学习目标

读完这一讲，你应该能够：

1. 写出二期试验的假设 $H_0:p\le p_0$ vs $H_1:p\ge p_1$ 与 $\alpha,\beta$ 的含义；
2. 说明 Simon 两阶段为什么能提前终止无效药、并区分「最优」与「极小极大」设计；
3. 用二项分布枚举一个 Simon 设计的 $r_1/n_1/r/n$ 与 $E[n\mid H_0]$；
4. 写出贝叶斯后验概率停止规则 $\Pr(p>p_0\mid y)>c$ 并算一步；
5. 区分**后验概率**、**预测概率**与**条件功效**，说明各自回答什么问题；
6. 说明随机化预测监控（10.5）如何把「继续」决策与随机化分配结合；
7. 解释二元（疗效 + 毒性）结果的设计如何同时设两条停止边界；
8. 说明单臂转双臂（10.7）的偏倚来源与贝叶斯转换假设检验（10.8）的动机；
9. 说出 10.9 一期二期无缝设计的转换逻辑、与第 9 章 9.10 的关系；
10. 用枚举与模拟比较 Simon 与贝叶斯两阶段的 $E[n\mid H_0]$ 与正确决策率；
11. 复现本讲的 Simon 枚举、后验/预测概率计算与小模拟。

## 先修检查

| 概念 | 在哪补 | 一句话回顾 |
|---|---|---|
| 二项分布 / 假设检验 | 第 1 讲 1.2.1、1.6.3 | $p$ 值、$\alpha,\beta$、功效 |
| Beta-Binomial 后验 | 第 2 讲 2.2.2 | 先验伪计数 + 响应数 |
| 后验预测分布 | 第 2 讲 2.6、2.12 | 对未来数据的积分预测 |
| 二期目标与终点 | 第 5 讲 5.1.2 | 初步疗效、是否值得进三期 |
| 一期 MTD / 无缝 | 第 7、9 讲 | 剂量已定，接着评疗效 |

> **先修补课（约 12 行）**：二期常是单臂、二分类终点（响应/不响应），设历史对照响应率 $p_0$（如 0.2）、期望响应率 $p_1>p_0$（如 0.4），检验
> $$
> H_0:p\le p_0\quad\text{vs}\quad H_1:p\ge p_1,\qquad
> \Pr(\text{拒绝 }H_0\mid p_0)\le\alpha,\ \Pr(\text{拒绝 }H_0\mid p_1)\ge1-\beta.
> $$
> 伦理上不能让太多病人白用无效药，于是设计成**两阶段**：第一阶段 $n_1$ 人，若响应数 $\le r_1$ 就提前停（判无效）；否则再收 $n_2$ 人，最终 $n=n_1+n_2$ 人中响应数 $>r$ 才算成功。所有二期设计都在同一组「提前停无效 / 别错杀有效 / 控制 $\alpha$」约束下换不同的决策量：频率学派用二项尾概率，贝叶斯用后验或后验预测概率。第 12 章会把「多次看数据」的 $\alpha$ 膨胀问题系统化；本章先在两阶段框架内把规则写清。

---

## 单元一　Simon 两阶段与贝叶斯两阶段（10.1–10.2）

> **阅读层级**：主线必读。原书印刷页 214–224（PDF 228–238）。

### 10.1 Simon 二阶段设计

**设计参数**：$(r_1,n_1,r,n)$，$r_1<n_1$，$r<n$。流程：

1. 阶段 1 入组 $n_1$，响应数 $X_1$；若 $X_1\le r_1$ → **提前停，$H_0$ 不拒绝**（判无效）。
2. 否则入组至 $n$，总响应 $X$；若 $X>r$ → 拒绝 $H_0$（值得进三期），否则不拒绝。

**概率约束**（教学补充推导）：在真实响应率 $p$ 下

$$
\Pr(\text{拒绝 }H_0\mid p)=\sum_{x=r_1+1}^{n_1} f(x;n_1,p)\sum_{y=\max(0,r+1-x)}^{n-n_1} f(y;n-n_1,p),
$$

其中 $f(\cdot;n,p)$ 是二项质量。要求 $p=p_0$ 时此式 $\le\alpha$、$p=p_1$ 时 $\ge1-\beta$。

> **教学补充推导（原书未展开）**：提前停的概率 $\mathrm{PET}(p)=\Pr(X_1\le r_1\mid p)=F_{\mathrm{Bin}}(r_1;n_1,p)$；期望样本量
> $$
> E[n\mid p]=n_1+(n-n_1)\,[1-\mathrm{PET}(p)].
> $$
> **Simon 最优设计**：在所有满足 $(\alpha,\beta,p_0,p_1)$ 的 $(r_1,n_1,r,n)$ 里最小化 $E[n\mid p_0]$（因为 $H_0$ 下最该省人）；**极小极大设计**：最小化 $\max(E[n\mid p_0],n)$（即压住最大样本量），常以略高的 $E[n|H_0]$ 换更小的 $n$。枚举法：对 $n=2,\dots,n_{\max}$、$n_1<n$、$r_1,r$ 全扫，用 `pbinom`/`dbinom` 检查两个约束，再按目标函数排序。`code/chapter-10.R` 第 1 节给完整枚举。
> **可手算例子**（教学构造）：$p_0=0.2,p_1=0.4,\alpha=0.05,\beta=0.2$。先看一个候选 $(r_1/n_1=3/13,\ r/n=10/37)$ 的 $\mathrm{PET}(p_0)$ 与 $\mathrm{PET}(p_1)$（用 $F_{\mathrm{Bin}}$），再核 $\alpha$ 与功效——精确最优值由枚举给出，本讲不预填原书表里的数字。**边界**：Simon 的 $\alpha,\beta$ 是**频率学派**保证，依赖 $p_0$ 固定已知；若历史对照率不可靠，整个结论要重算。

**原书表 10.1 的四个设计**（印刷页 231–232，文本层可核）：在 $(\alpha,\beta,p_0,p_1)=(0.05,0.1,0.1,0.3)$ 下，最优设计为 $(n_1,n,r_1,r)=(18,35,2,6)$，极小极大设计为 $(22,33,2,6)$；在 $(0.1,0.1,0.2,0.4)$ 下，最优设计为 $(17,37,3,10)$，极小极大设计为 $(19,36,3,10)$。四者的 $E[n\mid H_0]$ 分别为 22.5、26.2、26.0、28.3，$\mathrm{PET}(p_0)$ 分别为 0.73、0.62、0.55、0.46。读法：第一组 18 人中至多 2 人响应即停；否则补到 35 人，总响应 $\le6$ 判无效、$>6$ 判有前景。极小极大用更大的 $n_1$ 与总 $n$ 换取更小的最坏样本量，代价是无效药上平均多收 3.7 人。`code/chapter-10.R` 第 6 节会把这四个设计的 $\alpha$、功效、$\mathrm{PET}$ 与 $E[n\mid H_0]$ 全部重算一遍，用来核对表 10.1。

**为什么 Simon 设计会被诟病**（原书 10.2 开头，印刷页 232）：$H_0:p\le p_0$ 与 $H_1:p\ge p_1$ 的并集并不覆盖 $[0,1]$，中间隔着 $(p_0,p_1)$。当试验的总响应数刚好越过 $r$ 时，后验密度峰值常落在 $(p_0+p_1)/2$ 附近——数据既不支持 $H_0$，也不支持 $H_1$。以 $p_0=0.1,p_1=0.3$、设计 $(18,35,2,6)$、均匀先验为例（本讲按 Beta(1,1) 重算，对应原书表 10.2 的 $p_0=0.1,p_1=0.3$ 行）：$P(H_0\mid r_1+1)=0.1150$、$P(H_1\mid r_1+1)=0.1332$，两者之和仅 0.2482；$P(H_0\mid r+1)=0.0235$、$P(H_1\mid r+1)=0.1124$，之和仅 0.1359。换句话说，拒绝 $H_0$ 只说明「$p$ 大概率大于 0.1」，远不能说明「$p$ 达到 0.3」。这正是 10.2 贝叶斯二阶段要把第一阶段与 $p_0$、第二阶段与 $p_1$ 分别对应的原因。

### 10.2 贝叶斯二阶段设计

把「响应数阈值」换成**后验概率阈值**。设 $p\sim\mathrm{Beta}(a_0,b_0)$，阶段 1 后 $p\mid X_1\sim\mathrm{Beta}(a_0+X_1,b_0+n_1-X_1)$。

- **10.2.1 二分类终点**：设 $p\sim\mathrm{Beta}(a,b)$，阶段 1 得 $y_1/n_1$，后验 $\mathrm{Beta}(a+y_1,b+n_1-y_1)$。定义
$$
\mathrm{PoP}_1=\Pr(p>p_0\mid y_1,n_1)=\int_{p_0}^1\frac{p^{a+y_1-1}(1-p)^{b+n_1-y_1-1}}{B(a+y_1,b+n_1-y_1)}\,dp .
$$
若 $\mathrm{PoP}_1>\pi_1$ 进入第二阶段；否则因无效提前停。第二阶段再收 $n-n_1$ 人、响应 $y_2$，用**同一个 $p$ 的后验**但把比较对象换成 $p_1$：
$$
\mathrm{PoP}_2=\Pr(p>p_1\mid y_1+y_2,n).
$$
若 $\mathrm{PoP}_2>\pi_2$ 判有前景，否则终止研发。原书表 10.3（印刷页 236）给出 $p_0=0.1,p_1=0.2$、$\ell_1=0.2,\ell_2=0.1$、$\pi_1=\pi_2=0.9$ 的一组设计 $(n_1,n,r_1,r)=(19,45,4,5)$；其定性结论是：通过第一阶段时 $H_0$ 的后验被压到 $1-\pi=0.1$ 以下，通过第二阶段时 $H_1$ 的后验达到 $\pi=0.9$。表中逐格数字受整理文本拼接影响，本讲不照抄；`code/chapter-10.R` 只重算可由 Beta 后验直接验证的 $P(H_0\mid r_1+1)$ 等量，读者可按同一公式复核。
- **HPD 区间定样本量**：贝叶斯二阶段不靠枚举频率错误率，而要求「信息足够」——给定 $y,n$，计算 $p$ 的后验 $\mathrm{Beta}(a+y,b+n-y)$ 的覆盖概率 $\pi$ 的最高后验密度（HPD）区间长度 $l_p(\pi;y,n)$。设计参数 $(n_1,n,r_1,r)$ 由四个条件联立：
$$
l_p(\pi_1;r_1+1,n_1)<\ell_1,\quad \Pr(p>p_0\mid r_1+1,n_1)>\pi_1,
$$
$$
l_p(\pi_2;r+1,n)<\ell_2,\quad \Pr(p>p_1\mid r+1,n)>\pi_2 .
$$
直观解释：前两条说「刚越过第一阶段阈值时，区间已够窄且 $p>p_0$ 已够可信」；后两条说「刚越过最终阈值时，区间更窄且 $p>p_1$ 已够可信」。$\ell_1,\ell_2$ 由资源允许的最大样本量决定；$\ell$ 越小，样本量越大。**注意**：这套设计不含频率 $\alpha,\beta$ 的硬约束，报监管时仍须模拟其频率操作特性。
- **10.2.2 生存终点**：把二项似然换成 Weibull 模型。设 $T\sim\mathrm{Weibull}(\eta,\lambda)$，$f(t\mid\eta,\lambda)=\frac{\eta}{\lambda}t^{\eta-1}\exp(-t^\eta/\lambda)$，中位数 $\theta=(\lambda\log2)^{1/\eta}$；检验 $H_0:\theta\le\theta_0$ vs $H_1:\theta\ge\theta_1$。先验取 $\eta\sim\mathrm{Exp}(0.01)$、$\lambda\sim\mathrm{InvGa}(0.01,0.01)$，则 $\lambda$ 的后验全条件分布仍为逆 Gamma：
$$
\lambda\mid(\eta,D)\sim\mathrm{InvGa}\Big(\sum_i\Delta_i+a_\lambda,\ \sum_i y_i^\eta+b_\lambda\Big).
$$
试验不是先定 $n$，而是每出现一个死亡事件就检查 $\theta$ 的 HPD 区间宽度：宽度大于 $\ell_1$ 继续入组，小于 $\ell_1$ 时再看 $\mathrm{PoP}_1=\Pr(\theta>\theta_0\mid D_1)$ 是否超过 $\pi_1$；第二阶段同理用 $\ell_2,\theta_1,\pi_2$。删失越多，达到同样区间宽度所需样本越大——原书表 10.4（印刷页 240）显示，删失比例从 0.1 升到 0.8 时平均样本量明显上升。**边界**：这套方法把「信息量」而非「错误率」作为主控量，因此不能直接把 $\pi_1,\pi_2$ 当作 $\alpha,\beta$。

> **教学补充**：贝叶斯阈值 $c$ 与频率 $\alpha$ 不是同一个数；同一 $c$ 在不同先验、不同 $p_0$ 下对应不同 $\alpha$。所以「用贝叶斯规则 + 报频率 $\alpha$」必须靠模拟校准（10.4/8.4 同款要求）。**作者观点 / 领域共识**：贝叶斯设计的优势是先验可借用历史信息、停止量可解释（「药有效的概率」），代价是监管常要求补报频率学错误率。

## 单元二　后验概率、预测概率与随机化监控（10.3–10.5）

> **阅读层级**：主线必读（10.3、10.4）；推导选读（预测概率积分）。原书印刷页 224–236（PDF 238–250）。

### 10.3 后验概率设计

Thall–Simon（1994）把单臂二期写成**连续监控**：设试验药与标准药的反应率 $p_E\sim\mathrm{Beta}(\alpha_E,\beta_E)$、$p_S\sim\mathrm{Beta}(\alpha_S,\beta_S)$，当前 $n$ 人中响应 $y$，则 $p_E\mid y\sim\mathrm{Beta}(\alpha_E+y,\beta_E+n-y)$，而「试验药比标准药至少好 $\delta$」的后验概率为
$$
\Pr(p_E>p_S+\delta\mid y)=\int_0^{1-\delta}\big[1-F(p+\delta;\alpha_E+y,\beta_E+n-y)\big]f(p;\alpha_S,\beta_S)\,dp .
$$
给定 $n$，定义两条边界：$U_n$ 是使 $\Pr(p_E>p_S\mid y)\ge\theta_U$ 的最小 $y$；$L_n$ 是使 $\Pr(p_E>p_S+\delta\mid y)\le\theta_L$ 的最大 $y$。决策：$y\ge U_n$ 判有前景；$y\le L_n$ 判无前景；$L_n<y<U_n$ 且 $n<N$ 继续入组；$n=N$ 仍未越界则结论不确定。原书例子（印刷页 242）取 $p_E\sim\mathrm{Beta}(0.6,1.4)$、$p_S\sim\mathrm{Beta}(15,35)$、$\theta_L=0.05$、$\delta=0$、$N=40$，得无效性边界 $L_n/n=0/6,1/13,2/18,3/24,4/29,5/35,6/40$——例如 18 人中至多 2 人响应就停。**注意**：单臂试验通常不因疗效过好而停（继续入组对病人有利），所以原书在例子中把 $\theta_U$ 设为 1，只保留无效性边界。**边界**：后验概率只看「当前参数」，不看「还剩多少人」，信息已足够但趋势不利时可能继续空耗；这正是 10.4 要补的。

### 10.4 预测概率设计

**问题**：现在后验说「有效概率 0.6」，但只剩 5 个病人可招——trial 最终成功的机会其实由「未来数据的后验预测分布」决定。设当前 $n$ 人响应 $y$，未来 $N-n$ 人中响应 $X$；由 Beta-Binomial 共轭性
$$
P(X=x\mid y)=\binom{N-n}{x}\frac{B(\alpha_E+y+x,\ \beta_E+N-y-x)}{B(\alpha_E+y,\ \beta_E+n-y)} .
$$
若最终判有前景的规则是 $\Pr(p_E>p_S\mid y,x)\ge\theta_T$，则**预测概率**（predictive probability, PrP）为
$$
\mathrm{PrP}=\sum_{x=0}^{N-n}P(x\mid y)\,I\{\Pr(p_E>p_S\mid y,x)\ge\theta_T\}.
$$
决策：$\mathrm{PrP}>\theta_U$ 提前判有前景，$\mathrm{PrP}<\theta_L$ 提前判无前景，否则继续到 $N$。**关键恒等式**（原书 10.4，印刷页 243）：若去掉示性函数，
$$
\sum_{x=0}^{N-n}P(x\mid y)\Pr(p_E>p_S\mid y,x)=\Pr(p_E>p_S\mid y),
$$
即「对未来取平均」会还原成 10.3 的后验概率；预测概率的额外信息全在示性函数——它模拟的是「最终会不会越线」这一**决策**，而不是「参数现在多大」。因此剩余样本量 $N-n$ 直接进入 PrP：同样是前 22 人只 1 例响应，$N=25$ 时只剩 3 人，几乎不可能翻盘；$N=50$ 时还剩 28 人，翻盘机会显著更大（原书印刷页 244 的例子）。数值实现可用网格积分或 Monte Carlo：从后验抽 $p^{(s)}$，对每个 $p^{(s)}$ 抽未来二项数据并判决策，再平均。

> **教学补充推导（原书未展开）**：**条件功效**（conditional power）是固定一个假设值 $p=p_1$（或当前 MLE $\hat p$）下的 $\Pr(\text{成功}\mid p)$；**预测概率**把 $p$ 的不确定性再积分掉。故条件功效是预测概率在「后验退化为点质量」时的特例：
> $$
> \mathrm{CP}(p_1)=\Pr(\text{成功}\mid p_1),\qquad
> \mathrm{PP}=\int \mathrm{CP}(p)\,\pi(p\mid\mathcal D)\,dp.
> $$
> 后验越分散，两者差越大；小样本时 CP 用点估计会**过度自信**。**边界**：预测概率依赖「剩余样本量 $n-m$」与「未来入组与已观察人群可比」的假设；若中期改了入组标准，PP 失效（第 13 章自适应设计会正式处理这类改动）。

### 10.5 随机化预测监控

把预测概率用于**随机化**二期：不是「继续/停」二元，而是预测「试验结束时能否拒绝 $H_0:p_1=p_2$」。设两组最大样本 $N_k$、当前响应 $y_k/n_k$、先验 $\mathrm{Beta}(\alpha_k,\beta_k)$，未来响应 $X_k\sim\mathrm{Beta\text{-}Bin}(N_k-n_k,\alpha_k+y_k,\beta_k+n_k-y_k)$。对每个未来组合 $(x_1,x_2)$ 构造合并 $Z$ 统计量
$$
Z=\frac{\hat p_1-\hat p_2}{\sqrt{\hat p(1-\hat p)(1/N_1+1/N_2)}},\qquad
\hat p_k=\frac{y_k+x_k}{N_k},\quad \hat p=\frac{y_1+x_1+y_2+x_2}{N_1+N_2},
$$
则频率学预测概率为 $\sum_{x_1,x_2}P(x_1\mid y_1)P(x_2\mid y_2)I(|Z|\ge z_{\alpha/2})$；贝叶斯版本把示性函数换成 $\Pr(p_1>p_2\mid y_1,y_2,x_1,x_2)\ge\theta_T$。原书表 10.5（印刷页 247）的例子：$N=40$、两组各已入 10 人、响应 $5/10$ vs $2/10$，频率学预测概率 0.5062、贝叶斯 0.6702；把 $N$ 增到 60/80/100，两个概率分别升到 0.6266/0.6915/0.7291 与 0.7225/0.7567/0.7815。**读法**：同样的当前差异，未来样本越大，越有机会把差异做实；两个预测概率之和不等于 1，因为「最终仍无法判定」是第三类结果。**边界**：随机化 + 反复监控会放大 $\alpha$ 膨胀，须用第 12 章成组序贯边界或第 13 章组合检验保住；预测概率本身不是错误率控制工具。

## 单元三　二元结果、单臂转双臂与假设检验转换（10.6–10.8）

> **阅读层级**：主线必读（10.6、10.7 结论）；推导选读（10.8 转换）。原书印刷页 236–246（PDF 250–260）。

### 10.6 二元结果（10.6.1–10.6.2）

二期常要同时看**疗效**与**毒性**两个二分类结局。设每位病人落入四个互斥格子之一：$(T,E)$、$(T,E^c)$、$(T^c,E)$、$(T^c,E^c)$，联合概率 $p_{(T,E)},p_{(T,E^c)},p_{(T^c,E)},p_{(T^c,E^c)}$ 服从 $\mathrm{Dirichlet}(\alpha_{(T,E)},\alpha_{(T,E^c)},\alpha_{(T^c,E)},\alpha_{(T^c,E^c)})$；观测计数 $\mathbf y$ 服从多项分布，后验仍为 Dirichlet（参数逐格加 $y$）。边际毒性率与有效率分别为
$$
p_T=p_{(T,E)}+p_{(T,E^c)},\qquad p_E=p_{(T,E)}+p_{(T^c,E)},
$$
且由 Dirichlet 的聚合性质，$p_T\sim\mathrm{Beta}(\alpha_{(T,E)}+\alpha_{(T,E^c)},\alpha_{(T^c,E)}+\alpha_{(T^c,E^c)})$，$p_E\sim\mathrm{Beta}(\alpha_{(T,E)}+\alpha_{(T^c,E)},\alpha_{(T,E^c)}+\alpha_{(T^c,E^c)})$。**注意**：边际 Beta 只用于逐条边界，联合建模的信息在 Dirichlet 的相关结构中；若只用两个独立 Beta，就等价于假设疗效与毒性独立。

设标准疗法的边际率为 $\eta_E\sim\mathrm{Beta}(\xi_E,\zeta_E)$、$\eta_T\sim\mathrm{Beta}(\xi_T,\zeta_T)$，最小疗效增量 $\delta_E$、最大毒性容忍 $\delta_T$。三条边界：
$$
U_n=\min\{y_E:\Pr(p_E>\eta_E\mid y_E)\ge\theta_U\},\quad
L_n=\max\{y_E:\Pr(p_E>\eta_E+\delta_E\mid y_E)\le\theta_L\},
$$
$$
T_n=\min\{y_T:\Pr(p_T>\eta_T+\delta_T\mid y_T)\ge\theta_T\}.
$$
决策：$y_E\ge U_n$ 判有前景；$y_E\le L_n$ 判无前景；$y_T\ge T_n$ 因毒性过强而停；否则继续。原书例子（印刷页 249–250）取 $p_E\sim\mathrm{Beta}(0.6,1.4)$、$\eta_E\sim\mathrm{Beta}(3,7)$、$p_T\sim\mathrm{Beta}(0.4,1.6)$、$\eta_T\sim\mathrm{Beta}(2,8)$、$\delta_E=\delta_T=0$、$\theta_L=0.05$、$\theta_T=0.95$、$N=30$，得有效性下界 $L_n/n=0/8,1/20,2/30$ 与毒性上界 $T_n/n=3/5,4/7,5/8,5/10,\dots,15/30$：前 8 人无响应或至少 5 人中毒即停。**边界**：这两条边界分别用边际 Beta 计算，未显式建模疗效-毒性相关；若要利用相关结构，须回到 Dirichlet 联合后验或第 9 章 9.6 的列联表模型。阈值须临床预先定，不能事后按数据调（第 6 章 6.12 同戒）。

### 10.7 单臂转双臂（10.7.1–10.7.4）

**动机**：单臂二期便宜快，但历史对照不可比；中期把单臂扩成随机对照双臂，可救回因果解释。设第一阶段 $n_1$ 人全用试验药，响应 $x_1$；若 $x_1>r$ 进入第二阶段，$2n_2$ 人随机分到试验组与标准组，响应分别 $x_2,y_2$。检验
$$
H_0:p_E\le p_S\quad\text{vs}\quad H_1:p_E>p_S,
$$
统计量为
$$
Z=\frac{\hat p_E-\hat p_S}{\sqrt{\hat p(1-\hat p)\big(\frac{1}{n_1+n_2}+\frac{1}{n_2}\big)}},\quad
\hat p_E=\frac{x_1+x_2}{n_1+n_2},\ \hat p_S=\frac{y_2}{n_2},\ \hat p=\frac{x_1+x_2+y_2}{n_1+2n_2}.
$$
第一阶段阈值 $r$ 不是拍脑袋：给定 $x_1$，用 Beta 先验与 Beta-二项预测分布算「第二阶段结束时 $Z>z_\alpha$」的预测概率
$$
\Pr(Z>z_\alpha\mid x_1)=\sum_{x_2=0}^{n_2}\sum_{y_2=0}^{n_2}P(y_2)P(x_2\mid x_1)I(Z>z_\alpha),
$$
选满足该概率 $\ge c_L$（如 0.2）的最小整数为 $r$；若 $x_1\le r$ 提前停。**可测疗效差异** $\Delta(p_S)=\inf\{p_E:h_r(p_E,p_S)\ge1-\beta,\ p_E>p_S\}-p_S$ 是「在给定效能下能分辨的最小差异」。原书 10.7.4（印刷页 254）把 $p_S$ 的不确定性用 Beta 先验积分掉，要求 $\Delta(p_S)$ 的 95% 分位点等于目标 $\delta$，再枚举 $(n_1,n_2,r)$ 最小化期望样本量。两个示例：$p_S\sim\mathrm{Beta}(20,80)$ 时最优 $(n_1,n_2,r)=(21,46,4)$；历史信息少、$p_S\sim\mathrm{Beta}(2,8)$ 时为 $(12,51,1)$。**偏倚来源**：① 单臂阶段入组人群与双臂阶段不同（时间趋势、选择）；② 已观察数据被用于「是否转」的决策，若直接把两段数据合并做常规检验会膨胀 $\alpha$；③ 剂量/终点定义可能变。**处理**：预先写清转换规则、用组合检验（第 13 章 13.2）把两段 p 值组合、或只在第二阶段做随机化比较。

### 10.8 贝叶斯转换假设检验（10.8.1–10.8.3）

把「单臂 vs 历史」的假设在中期转换成「双臂 vs 同期对照」的假设：第一阶段用 Simon 型 $H_0:p_E\le p_0$ vs $H_1:p_E\ge p_1$，第二阶段用 $H_0:p_E\le p_S$ vs $H_1:p_E>p_S$。第一阶段收 $n_1$ 人、响应 $x_1$，设无效下界 $l_1$、有效上界 $u_1$：$x_1\le l_1$ 停（无效），$x_1\ge u_1$ 停（有效），否则进入第二阶段 $2n_2$ 人随机分组。第二阶段末用后验概率
$$
\mathrm{PoP}=\Pr(p_E>p_S\mid x_1,x_2,y_2)
=\int_0^1\int_{p_S}^1 f(p_E\mid x_1,x_2)f(p_S\mid y_2)\,dp_E\,dp_S,
$$
其中 $p_E\mid(x_1,x_2)\sim\mathrm{Beta}(a_E+x_1+x_2,\ b_E+n_1-x_1+n_2-x_2)$，$p_S\mid y_2\sim\mathrm{Beta}(a_S+y_2,\ b_S+n_2-y_2)$；$\mathrm{PoP}\ge c$ 判有前景。**三种错误率**：第一阶段 $\alpha_1=1-F_{\mathrm{Bin}}(u_1-1;n_1,p_0)$、$\beta_1=F_{\mathrm{Bin}}(l_1;n_1,p_1)$；第二阶段 $\alpha_2,\beta_2$ 是在 $l_1<x_1<u_1$ 内对 $x_2,y_2$ 求和、再用 $I(\mathrm{PoP}\ge c)$ 选决策的联合概率，整体 $\alpha=\alpha_1+\alpha_2$、$\beta=\beta_1+\beta_2$。**第三类错误率** $\gamma=\Pr(\text{第一阶段末拒绝或接受}\mid p_0<p_E<p_1)$：本该继续却被提前终止的概率；原书用 $p_m=(p_0+p_1)/2$ 近似，$\gamma=\gamma_R+\gamma_A$，并指出严格版应对 $p_E$ 在 $(p_0,p_1)$ 上按先验积分。设计参数通过枚举 $(n_1,n_2,u_1,l_1)$ 使 $\mathrm{ESS}=n_1+2n_2(1-\mathrm{PET})$ 最小，同时满足 $\alpha,\beta,\gamma$ 约束；$n_2$ 与效能单调，可用二分法加速。原书示例（印刷页 258）：$\alpha=0.05,\beta=0.2,\gamma=0.2,c=0.95$、$p_E,p_S\sim\mathrm{Beta}(0.2,0.8)$，最优 $(n_1,n_2,l_1,u_1)=(15,55,2,8)$——第一阶段至多 2 例响应停（无效），至少 8 例响应停（有效），否则进入每组 55 人的随机对照阶段。

> **教学补充**：原书 10.8 的统一 PoP 与第 13 章 13.2 的 Fisher 组合检验是两条不同路线——前者把两阶段数据写进同一个后验模型，后者把两段独立 p 值组合起来。统一 PoP 的代价是必须正确设定两阶段人群可比与先验；组合检验的代价是丢弃阶段间的部分信息。共同底线：转换规则、阈值与最终分析必须**预先声明**；事后挑转换时点或阈值会破坏 $\alpha$，这是第 12、13 章反复强调的。

## 单元四　一期二期无缝（10.9）与收束（10.10）

> **阅读层级**：主线必读。原书印刷页 246–251（PDF 260–265）。

**10.9 一期二期无缝**（10.9.1–10.9.4）：第 9 章 9.10 已在联合用药里预告——一期找到 MTD 后不另起二期，把后续病人直接随机到「MTD 组合 vs 对照」评疗效。本章把它写成一般设计：同时建模毒性 $p_j$ 与有效性 $q_j$，$j=1,\dots,J$，$p_j$ 随剂量递增（$p_1<\cdots<p_J$），而 $q_j$ 可增、可平、可先增后减。

**联合模型**：每位病人在剂量 $j$ 下落进 $2\times2$ 表 $(X,Y)\in\{0,1\}^2$，$\pi_{j(xy)}=\Pr(X=x,Y=y)$；用 Dale（1986）相关性比值
$$
\gamma_j=\frac{\pi_{j(00)}\pi_{j(11)}}{\pi_{j(01)}\pi_{j(10)}}
$$
把联合概率用边际 $p_j,q_j$ 与 $\gamma_j$ 参数化：
$$
\pi_{j(11)}=\frac{a_j-\sqrt{a_j^2+b_j}}{2(\gamma_j-1)}\ (\gamma_j\ne1),\qquad
a_j=1+(p_j+q_j)(\gamma_j-1),\quad b_j=-4\gamma_j(\gamma_j-1)p_jq_j,
$$
其余三格由 $\pi_{j(10)}=p_j-\pi_{j(11)}$、$\pi_{j(01)}=q_j-\pi_{j(11)}$、$\pi_{j(00)}=1-p_j-q_j+\pi_{j(11)}$ 得到（$\gamma_j=1$ 时退化为独立乘积 $p_jq_j$）。似然为多项分布
$$
L(\mathbf p,\mathbf q,\boldsymbol\gamma\mid D)\propto\prod_{j=1}^J\prod_{x=0}^1\prod_{y=0}^1[\pi_{j(xy)}]^{y_{j(xy)}}.
$$
**保序参数化**：为保证 $p_j$ 递增，令 $\xi_1=\mathrm{logit}(p_1)$、$\xi_j=\log\{\mathrm{logit}(p_j)-\mathrm{logit}(p_{j-1})\}$（$j\ge2$），则 $p_j=\frac{\sum_{l\le j}e^{\xi_l}}{1+\sum_{l\le j}e^{\xi_l}}$；$q_j$ 用类似的 $\zeta_j$，但不加单调约束，因此 $q_j$ 的形状完全由数据决定。$\xi_j,\zeta_j$ 取均值 0、方差 100 的正态先验（近似无信息），$\gamma_j$ 另给先验。

**优势比与可接受集**：定义
$$
\omega_j=\frac{p_j/(1-p_j)}{q_j/(1-q_j)}=\frac{p_j(1-q_j)}{q_j(1-p_j)},
$$
它等于「(有效,无毒) 格 / (无效,有毒) 格」的面积比，越小越好；$\omega_j$ 的等值线把 $(q_j,p_j)$ 平面分成双曲线族。给定毒性上界 $\phi_T$、有效性下界 $\phi_E$ 与阈值 $\theta_T,\theta_E$，可接受剂量集
$$
\mathcal S=\{j:\Pr(p_j<\phi_T\mid D)>\theta_T,\ \Pr(q_j>\phi_E\mid D)>\theta_E\}.
$$
算法：① 第一组用最低剂量；② 当前最高已试剂量 $j^*$ 若 $\Pr(p_{j^*}<\phi_T\mid D)>\theta_T^*$（$\theta_T^*>\theta_T$）则升一级；③ 否则从 $\mathcal S$ 中选 $\omega_j$ 最小者；④ 用满最大样本量后，推荐 $\mathcal S$ 中 $\omega_j$ 最小的剂量；若 $\mathcal S$ 为空则提前终止。原书模拟（印刷页 263–264）取 5 个剂量、每组 3 人、$N=60$、$\phi_T=\phi_E=0.3$、$\theta_T=0.25,\theta_E=0.1,\theta_T^*=0.5$，四个实例各重复 1000 次；实例 1（毒性 0.15→0.55、有效性稳定 0.55–0.65）两种设计都最常选剂量 1，实例 3（高剂量过毒、有效性先增后减）都最常选剂量 3，说明优势比准则在「毒性主导」与「有效性主导」两种情形下都能工作。

**三类风险**（**教学补充**）：剂量选择带来的选择性偏倚、两阶段人群/时间漂移、疗效与毒性终点的观察窗不一致。**领域共识**：无缝能省时间与样本，但方案与模拟必须比分开做两个试验更厚——第 8 章 8.4 的「多场景模拟」在这里是硬性要求。

**10.10 小结（教学补充表）**：

| 设计 | 停止量 | $\alpha$ 怎么保 | 主要代价 |
|---|---|---|---|
| Simon 10.1 | 二项计数阈值 | 枚举约束直接给 | $p_0$ 固定、不借先验 |
| 贝叶斯两阶段 10.2 | $\Pr(p>p_0\mid y)$ | 事前模拟校准 | 先验敏感 |
| 后验概率 10.3 | 同上，连续监控 | 模拟/边界 | 不看剩余样本 |
| 预测概率 10.4 | 后验预测成功概率 | 模拟/边界 | 依赖剩余 $n-m$ |
| 随机化预测监控 10.5 | PP + 分配 | 第 12/13 章工具 | 实现复杂 |
| 二元/无缝 10.6/10.9 | 双边界 / 组合证据 | 组合检验 | 相关结构、人群漂移 |

---

## 交互演示：图 10.1　Simon 两阶段的停止边界

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 10.1　Simon 设计：阶段 1 阈值与提前停概率</p>
    <p class="viz-sub">调 $r_1/n_1$ 与 $p_0,p_1$，看 $\mathrm{PET}(p_0)$（省人）与 $\mathrm{PET}(p_1)$（错杀有效药）如何拉扯。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c10-r1">阶段1阈值 r1 <output id="c10-r1-out">3</output></label>
        <input type="range" id="c10-r1" min="0" max="12" step="1" value="3">
      </div>
      <div class="ctl">
        <label for="c10-n1">阶段1人数 n1 <output id="c10-n1-out">13</output></label>
        <input type="range" id="c10-n1" min="5" max="30" step="1" value="13">
      </div>
      <div class="ctl">
        <label for="c10-p0">p0 <output id="c10-p0-out">0.20</output></label>
        <input type="range" id="c10-p0" min="0.05" max="0.45" step="0.01" value="0.2">
      </div>
      <div class="ctl">
        <label for="c10-p1">p1 <output id="c10-p1-out">0.40</output></label>
        <input type="range" id="c10-p1" min="0.25" max="0.70" step="0.01" value="0.4">
      </div>
    </div>
    <div id="c10-fig1"></div>
    <div class="viz-readout" id="c10-readout1"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>PET(p0) 省人</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>PET(p1) 错杀</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c10-fig1");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var rIn = document.getElementById("c10-r1"), nIn = document.getElementById("c10-n1"),
        p0In = document.getElementById("c10-p0"), p1In = document.getElementById("c10-p1"),
        out = document.getElementById("c10-readout1");
    // CTDSM 未导出 pbinom；用正则化不完全 Beta 恒等式手算二项 CDF：
    // F_Bin(k;n,p) = P(Beta(n-k,k+1) > p) = 1 - I_p(n-k,k+1)
    function ibeta(x, a, b) { return C.pbeta(x, a, b); }
    function binomCDF(k, n, p) {
      if (k < 0) return 0;
      if (k >= n) return 1;
      return 1 - ibeta(p, n - k, k + 1);
    }
    function draw() {
      var r1 = Math.min(+rIn.value, +nIn.value - 1), n1 = +nIn.value,
          p0 = +p0In.value, p1 = Math.max(+p1In.value, p0 + 0.05);
      p1In.min = (p0 + 0.05).toFixed(2); if (+p1In.value < p0 + 0.05) p1In.value = p0 + 0.05;
      document.getElementById("c10-r1-out").textContent = r1;
      document.getElementById("c10-n1-out").textContent = n1;
      document.getElementById("c10-p0-out").textContent = C.fmt(p0, 2);
      document.getElementById("c10-p1-out").textContent = C.fmt(p1, 2);
      var pet0 = binomCDF(r1, n1, p0), pet1 = binomCDF(r1, n1, p1);
      var pts0 = [], pts1 = [];
      for (var r = 0; r <= n1; r++) { pts0.push([r, binomCDF(r, n1, p0)]); pts1.push([r, binomCDF(r, n1, p1)]); }
      var chart = new C.Chart(host, { height: 290, xDomain: [0, n1], yDomain: [0, 1],
        xLabel: "阶段1阈值 r1", yLabel: "提前停概率 PET", xTicks: 6, yTicks: 5,
        xFormat: function (v) { return String(Math.round(v)); }, yFormat: function (v) { return C.fmt(v, 2); } });
      chart.setScales([0, n1], [0, 1]).axes();
      chart.step(pts0, { color: "var(--series-1)", width: 2.2 });
      chart.step(pts1, { color: "var(--series-2)", width: 2.2 });
      chart.vline(r1, { color: "var(--accent)", dash: "3 3", label: "r1" });
      out.innerHTML = "<p><strong>$r_1=" + r1 + ",\\ n_1=" + n1 + ",\\ p_0=" + C.fmt(p0, 2) + ",\\ p_1=" + C.fmt(p1, 2) + "$</strong></p>" +
        "<p>$\\mathrm{PET}(p_0)=" + C.fmt(pet0, 3) + "$（无效药被提前停、省人）；$\\mathrm{PET}(p_1)=" + C.fmt(pet1, 3) + "$（有效药被错杀，直接吃功效）。</p>" +
        "<p>把 $r_1$ 拉高：两条曲线都上升，省人更多但错杀也更多——Simon 的「最优」就是在 $\\alpha,\\beta$ 约束下把 $E[n\\mid H_0]=n_1+(n-n_1)(1-\\mathrm{PET}(p_0))$ 压到最小，同时不让 $\\mathrm{PET}(p_1)$ 吃掉功效。把 $p_1$ 拉到接近 $p_0$，两条曲线靠拢，设计变难。</p>";
    }
    rIn.oninput = nIn.oninput = p0In.oninput = p1In.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 3/13，先猜 $\mathrm{PET}(p_0)$ 是否高于 0.5。(2) 把 $r_1$ 拉到 8，看省人与错杀各变多少。(3) 把 $p_1$ 拉到 0.25，猜两条曲线为什么靠拢。

**最后解释**：Simon 的全部张力就在这两条尾概率之间；频率 $\alpha,\beta$ 约束把它们锁死。

## 交互演示：图 10.2　后验概率 vs 预测概率

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 10.2　当前后验「有效概率」不够，还要看剩余人数</p>
    <p class="viz-sub">调已观察响应数与剩余样本量，比较后验概率、条件功效、预测概率。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c10-x">已观察响应 x/m <output id="c10-x-out">6</output></label>
        <input type="range" id="c10-x" min="0" max="20" step="1" value="6">
      </div>
      <div class="ctl">
        <label for="c10-m">已观察人数 m <output id="c10-m-out">20</output></label>
        <input type="range" id="c10-m" min="10" max="40" step="1" value="20">
      </div>
      <div class="ctl">
        <label for="c10-rem">剩余人数 n-m <output id="c10-rem-out">20</output></label>
        <input type="range" id="c10-rem" min="0" max="60" step="5" value="20">
      </div>
    </div>
    <div id="c10-fig2"></div>
    <div class="viz-readout" id="c10-readout2"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c10-fig2");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var xIn = document.getElementById("c10-x"), mIn = document.getElementById("c10-m"),
        rIn = document.getElementById("c10-rem"), out = document.getElementById("c10-readout2");
    // 二项 CDF 的 Beta 恒等式（与图 10.1 相同）
    function binomCDF(k, n, p) {
      if (k < 0) return 0;
      if (k >= n) return 1;
      return 1 - C.pbeta(p, n - k, k + 1);
    }
    function draw() {
      var m = +mIn.value, x = Math.min(+xIn.value, m), rem = +rIn.value, p0 = 0.2, n = m + rem;
      xIn.max = m; if (+xIn.value > m) xIn.value = m;
      document.getElementById("c10-x-out").textContent = x;
      document.getElementById("c10-m-out").textContent = m;
      document.getElementById("c10-rem-out").textContent = rem;
      var a = 1 + x, b = 1 + m - x;
      var post = 1 - C.pbeta(p0, a, b);            // Pr(p>p0|data)
      var phat = (a) / (a + b);
      // 最终判有效：总响应 X > r_final（教学阈值），需未来 rem 人中至少 r_final-x+1 响应
      function finalThresh(nn) { return Math.floor(nn * (p0 + 0.12)); }
      function successProb(p, nn) {
        var need = finalThresh(nn) - x + 1;
        return 1 - binomCDF(need - 1, nn - m, p);
      }
      var cp = successProb(phat, n);              // 条件功效（点估计）
      // 预测概率：对 Beta 后验做 15 点离散积分
      var pp = 0, ws = 0;
      for (var s = 1; s <= 15; s++) {
        var ps = s / 16;
        var w = Math.pow(ps, a - 1) * Math.pow(1 - ps, b - 1);
        pp += w * successProb(ps, n); ws += w;
      }
      pp = pp / ws;
      var ptsP = [], ptsC = [];
      for (var t = 0; t <= 60; t += 2) {
        var nn = m + t;
        ptsC.push([t, successProb(phat, nn)]);
        var acc = 0, ww = 0;
        for (s = 1; s <= 15; s++) { var q = s / 16; var w2 = Math.pow(q, a - 1) * Math.pow(1 - q, b - 1); acc += w2 * successProb(q, nn); ww += w2; }
        ptsP.push([t, acc / ww]);
      }
      var chart = new C.Chart(host, { height: 290, xDomain: [0, 60], yDomain: [0, 1],
        xLabel: "剩余人数 n-m", yLabel: "成功概率", xTicks: 6, yTicks: 5,
        xFormat: function (v) { return String(Math.round(v)); }, yFormat: function (v) { return C.fmt(v, 2); } });
      chart.setScales([0, 60], [0, 1]).axes();
      chart.hline(post, { color: "var(--series-3)", dash: "3 3", label: "后验 P(p>p0)" });
      chart.line(ptsC, { color: "var(--series-1)", width: 2.2 });
      chart.line(ptsP, { color: "var(--series-2)", width: 2.4 });
      chart.vline(rem, { color: "var(--accent)", dash: "3 3" });
      out.innerHTML = "<p><strong>$x/m=" + x + "/" + m + ",\\ n-m=" + rem + "$</strong>：$\\Pr(p>p_0\\mid y)=" + C.fmt(post, 3) + "$，点估计 $\\hat p=" + C.fmt(phat, 3) + "$。</p>" +
        "<p>剩余 " + rem + " 人时：条件功效 $\\mathrm{CP}(\\hat p)=" + C.fmt(cp, 3) + "$，预测概率 $\\mathrm{PP}=" + C.fmt(pp, 3) + "$。</p>" +
        "<p>后验概率（绿虚线）不随剩余人数变；CP 用点估计会过度自信，PP 把后验不确定性积分掉故通常更低。把剩余人数拉到 0：CP 与 PP 应回到「当前是否已越过阈值」的 0/1；拉到 60，两者都随信息增多而变。这正是 10.3 与 10.4 的分工。</p>";
    }
    xIn.oninput = mIn.oninput = rIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 6/20、剩余 20，先猜 PP 比 CP 高还是低。(2) 把剩余人数拉到 0，看两条曲线是否塌到端点。(3) 把响应数拉到 12，猜后验概率与 PP 是否一起上升。

**最后解释**：预测概率回答「剩下的病人还能不能把 trial 救成阳性」，条件功效只回答「若真值恰是 $\hat p$ 呢」。

## 交互演示：图 10.3　贝叶斯停止边界与 Simon 边界

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 10.3　同一 $\alpha,\beta$ 目标下两条停止边界</p>
    <p class="viz-sub">调后验阈值 $c$，看贝叶斯边界与 Simon 计数边界在「响应数-人数」平面上的位置。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c10-c">后验阈值 c <output id="c10-c-out">0.90</output></label>
        <input type="range" id="c10-c" min="0.5" max="0.99" step="0.01" value="0.9">
      </div>
      <div class="ctl">
        <label for="c10-p0b">p0 <output id="c10-p0b-out">0.20</output></label>
        <input type="range" id="c10-p0b" min="0.05" max="0.45" step="0.01" value="0.2">
      </div>
    </div>
    <div id="c10-fig3"></div>
    <div class="viz-readout" id="c10-readout3"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c10-fig3");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var cIn = document.getElementById("c10-c"), pIn = document.getElementById("c10-p0b"),
        out = document.getElementById("c10-readout3");
    function draw() {
      var c = +cIn.value, p0 = +pIn.value;
      document.getElementById("c10-c-out").textContent = C.fmt(c, 2);
      document.getElementById("c10-p0b-out").textContent = C.fmt(p0, 2);
      // 贝叶斯边界：Pr(p>p0|Beta(1+x,1+m-x))>c 的最小 x
      var bayes = [], simon = [], n1 = 13, r1 = 3, n = 37, r = 10;
      for (var m = 1; m <= n; m++) {
        var bx = 0;
        for (var x = 0; x <= m; x++) if (1 - C.pbeta(p0, 1 + x, 1 + m - x) > c) { bx = x; break; }
        bayes.push([m, bx]);
        simon.push([m, m <= n1 ? r1 + 1 : Math.ceil((m / n) * (r + 1))]);
      }
      var chart = new C.Chart(host, { height: 290, xDomain: [0, n], yDomain: [0, n],
        xLabel: "累积人数 m", yLabel: "所需响应数", xTicks: 6, yTicks: 6,
        xFormat: function (v) { return String(Math.round(v)); }, yFormat: function (v) { return String(Math.round(v)); } });
      chart.setScales([0, n], [0, n]).axes();
      chart.line(bayes, { color: "var(--series-2)", width: 2.4 });
      chart.line(simon, { color: "var(--series-1)", width: 2, dash: "5 3" });
      chart.vline(n1, { color: "var(--ink-3)", dash: "3 3", label: "n1" });
      var b13 = bayes[n1 - 1][1], b37 = bayes[n - 1][1];
      out.innerHTML = "<p><strong>$c=" + C.fmt(c, 2) + ",\\ p_0=" + C.fmt(p0, 2) + "$</strong>（先验 $\\mathrm{Beta}(1,1)$）。</p>" +
        "<p>贝叶斯边界在 $m=13$ 需要 " + b13 + " 例响应、$m=37$ 需要 " + b37 + " 例才判有效；Simon 教学候选在阶段 1 要 $>3$、最终要 $>10$。</p>" +
        "<p>把 $c$ 拉到 0.99：贝叶斯边界整体上移（更保守），频率 $\\alpha$ 会下降但功效也降；拉到 0.5 则相反。<strong>阈值 $c$ 必须靠模拟校准到目标 $\\alpha,\\beta$</strong>，不能把贝叶斯阈值当频率 $\\alpha$（10.2 教学补充）。</p>";
    }
    cIn.oninput = pIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 $c=0.9$，先猜 $m=13$ 时需要几例响应。(2) 把 $c$ 拉到 0.99，看边界上移多少。(3) 把 $p_0$ 拉到 0.4，猜边界为什么整体右移。

**最后解释**：贝叶斯规则更可解释，但换来了「阈值必须模拟校准」的义务；频率规则直接给 $\alpha,\beta$ 却不借先验。

## 交互演示：图 10.4　二元疗效-毒性的双边界

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 10.4　疗效-毒性二维停止区</p>
    <p class="viz-sub">调观察响应数与 DLT 数，看落在「成功 / 继续 / 停止」哪个区。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c10-ye">响应数（20 人） <output id="c10-ye-out">9</output></label>
        <input type="range" id="c10-ye" min="0" max="20" step="1" value="9">
      </div>
      <div class="ctl">
        <label for="c10-yt">DLT 数（20 人） <output id="c10-yt-out">4</output></label>
        <input type="range" id="c10-yt" min="0" max="20" step="1" value="4">
      </div>
    </div>
    <div id="c10-fig4"></div>
    <div class="viz-readout" id="c10-readout4"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c10-fig4");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var eIn = document.getElementById("c10-ye"), tIn = document.getElementById("c10-yt"),
        out = document.getElementById("c10-readout4");
    function draw() {
      var ye = +eIn.value, yt = +tIn.value, n = 20, pE0 = 0.2, pT0 = 0.3;
      document.getElementById("c10-ye-out").textContent = ye;
      document.getElementById("c10-yt-out").textContent = yt;
      var postE = 1 - C.pbeta(pE0, 1 + ye, 1 + n - ye);
      var postT = C.pbeta(pT0, 1 + yt, 1 + n - yt);   // Pr(pT<pT0)
      var c = 0.8;
      var region = (postE > c && postT > c) ? "成功" : ((postE < 1 - c || postT < 1 - c) ? "停止" : "继续");
      var chart = new C.Chart(host, { height: 300, xDomain: [0, 20], yDomain: [0, 20],
        xLabel: "响应数", yLabel: "DLT 数", xTicks: 5, yTicks: 5,
        xFormat: function (v) { return String(Math.round(v)); }, yFormat: function (v) { return String(Math.round(v)); } });
      chart.setScales([0, 20], [0, 20]).axes();
      // 教学分区：右上成功（多响应、少 DLT 在图上为 y 小），左下停止
      chart.rect(12, 0, 8, 8, { color: "var(--series-3)", opacity: 0.3 });
      chart.rect(0, 8, 8, 12, { color: "var(--series-2)", opacity: 0.25 });
      chart.rect(0, 0, 20, 20, { color: "var(--series-1)", opacity: 0.06 });
      chart.dots([[ye, yt]], { color: "var(--accent)", r: 7 });
      chart.label(16, 4, "成功区"); chart.label(3, 14, "停止区"); chart.label(10, 12, "继续区");
      out.innerHTML = "<p><strong>响应 " + ye + "/20、DLT " + yt + "/20</strong>：$\\Pr(p_E>p_{E0}\\mid y)=" + C.fmt(postE, 3) + "$，$\\Pr(p_T<p_{T0}\\mid y)=" + C.fmt(postT, 3) + "$，阈值 $c=" + c + "$。</p>" +
        "<p>判定：<strong>" + region + "</strong>。把响应拉到 15、DLT 降到 1 → 成功；把响应降到 2 或 DLT 升到 12 → 停止。</p>" +
        "<p>注意疗效与毒性常相关（同一病人两个结局），独立相乘会错估联合成功概率，宜用第 1 章 1.4 Copula 或第 9 章 9.6 列联表；两条阈值须临床预先定，不能事后按数据调（10.6 / 第 6 章 6.12）。</p>";
    }
    eIn.oninput = tIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 9 响应 / 4 DLT，先猜落在哪个区。(2) 把响应拉到 15、DLT 降到 1，验证成功区。(3) 把 DLT 拉到 12，看毒性边界是否单独触发停止。

**最后解释**：二元结果把「有效」变成两个都要满足的联合事件；漏掉毒性维度是二期设计最常见的伦理漏洞。

## 案例

**教学构造，非原书数据**：某单臂二期，$p_0=0.2$、$p_1=0.4$、$\alpha=0.05$、$\beta=0.2$，最多 $n_{\max}=40$ 人。

1. **Simon 枚举**（`code/chapter-10.R` 第 1 节）：对 $n\le40$、$n_1<n$、$r_1,r$ 全扫，用 `pbinom`/`dbinom` 检查 $\Pr(\text{拒绝}|p_0)\le0.05$ 与 $\Pr(\text{拒绝}|p_1)\ge0.8$，按 $E[n|H_0]$ 排序取最小；再给极小极大（最小 $\max(E[n|H_0],n)$）变体。输出四个临界值与两个 PET。
2. **贝叶斯两阶段**：先验 $\mathrm{Beta}(1,1)$，阶段 1 若 $\Pr(p>0.2\mid X_1)\le0.1$ 提前停；最终 $\Pr(p>0.2\mid X)>0.9$ 判有效。$c$ 用模拟校准到与 Simon 相近的 $\alpha,\beta$。
3. **中期一次路径**：阶段 1 得 $X_1=3/13$。$\Pr(p>0.2\mid 3,13)=1-F_{\mathrm{Beta}(4,11)}(0.2)$（数值见脚本）；若低于下界则停，否则继续。剩余 24 人时，用图 10.2 算 CP 与 PP：若 PP 已低到不可能翻盘，可以提前停（省人），即使后验概率还没跌破下界。
4. **二元扩展**：同时记录 DLT，若 $\Pr(p_T<0.3\mid y)<0.2$ 则因毒性停；图 10.4 给双边界示意。
5. **无缝（10.9）**：若该药来自第 9 章联合用药的一期，MTD 前沿已定，则把二期直接接上，转换规则与组合检验写进方案；不另起试验可省时间，但须处理人群漂移。

**判断与边界**：$p_0$ 来自历史数据，若历史率被高估（真实 $p_0=0.25$），Simon 的 $\alpha$ 与功效全部失真——这是单臂二期的软肋，也是 10.7 单臂转双臂的动机。所有贝叶斯阈值必须报告「校准后的频率 $\alpha,\beta$」，不能只报 $c$。本例只给结构与脚本，性能结论来自重复模拟。

## 原书例题精讲

<div class="box">
<div class="ex-num">例题 10.1　读原书表 10.1：Simon 设计的四个数</div>
<p>$p_0=0.1,p_1=0.3,\alpha=0.05,\beta=0.1$，最优设计 $(n_1,n,r_1,r)=(18,35,2,6)$。算 $\mathrm{PET}(p_0)$、$E[n\mid H_0]$、$\alpha$ 与功效。</p>
<details><summary>展开答案</summary>
<div><p>$\mathrm{PET}(p_0)=F_{\mathrm{Bin}}(2;18,0.1)=0.7338$；$E[n|H_0]=18+17(1-0.7338)=22.53$（原书表 10.1 记 22.5）。拒绝概率用双重求和：$\alpha=\Pr(\text{拒绝}|0.1)=0.0474\le0.05$，功效 $\Pr(\text{拒绝}|0.3)=0.9016\ge0.9$。读法：18 人中至多 2 人响应即停；否则补到 35 人，总响应 $\le6$ 判无效。**注意**：$\alpha=0.0474$ 不是 0.05，枚举解通常略低于标称值；报告时写实际值。</p></div>
</details>
</div>

<div class="box">
<div class="ex-num">例题 10.2　读原书表 10.2：拒绝 $H_0$ 不等于达到 $p_1$</div>
<p>同上设计，均匀先验。算 $P(H_0\mid r_1+1)$、$P(H_1\mid r_1+1)$、$P(H_0\mid r+1)$、$P(H_1\mid r+1)$（$H_0:p\le0.1$，$H_1:p\ge0.3$）。</p>
<details><summary>展开答案</summary>
<div><p>$r_1+1=3$：后验 $\mathrm{Beta}(4,16)$，$P(H_0)=F_{\mathrm{Beta}(4,16)}(0.1)=0.1150$，$P(H_1)=1-F_{\mathrm{Beta}(4,16)}(0.3)=0.1332$。$r+1=7$：后验 $\mathrm{Beta}(8,29)$，$P(H_0)=0.0235$，$P(H_1)=0.1124$。两组和分别只有 0.2482 与 0.1359，大部分后验质量落在 $(0.1,0.3)$。**结论**：频率拒绝只说明「$p>0.1$ 可信」，并不说明「$p\ge0.3$」；这正是贝叶斯二阶段把第二阶段比较对象改成 $p_1$ 的动机。</p></div>
</details>
</div>

<div class="box">
<div class="ex-num">例题 10.3　Thall–Simon 无效性边界</div>
<p>$p_E\sim\mathrm{Beta}(0.6,1.4)$、$p_S\sim\mathrm{Beta}(15,35)$、$\delta=0$、$\theta_L=0.05$。算 $n=18$ 时的 $L_n$。</p>
<details><summary>展开答案</summary>
<div><p>$\Pr(p_E>p_S\mid y)=\int_0^1[1-F_{\mathrm{Beta}(0.6+y,1.4+18-y)}(p)]f_{\mathrm{Beta}(15,35)}(p)dp$。$y=2$ 时该值为 0.0492≤0.05；$y=3$ 时已大于 0.05，故 $L_{18}=2$。即 18 人中至多 2 人响应就因无效提前停。**注意**：这是后验概率边界，不是频率二项尾概率；同一 $L_n/n$ 在不同先验下对应不同操作特性。</p></div>
</details>
</div>

<div class="box">
<div class="ex-num">例题 10.4　预测概率为什么看剩余人数</div>
<p>教学构造：$p_E\sim\mathrm{Beta}(0.6,1.4)$、$p_S\sim\mathrm{Beta}(15,35)$、$\theta_T=0.9$，已观察 10/22 响应。比较 $N=25$ 与 $N=50$ 的 PrP。</p>
<details><summary>展开答案</summary>
<div><p>按 (10.4) 枚举未来 $X=0,\dots,N-22$：$N=25$ 时 PrP=0.4162，$N=50$ 时 PrP=0.5814。原因：$N=25$ 只剩 3 人，即使全响应也难把后验推到 $\Pr(p_E>p_S)\ge0.9$；$N=50$ 还剩 28 人，翻盘机会更大。**边界**：PrP 不是「当前有效概率」，它依赖 $N-n$ 与「未来人群与已观察人群同质」的假设；中期改入组标准会让它失效。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">例题 10.5　双臂预测概率的两个口径</div>
<p>$N_1=N_2=20$、当前 $5/10$ vs $2/10$、先验 $\mathrm{Beta}(0.2,0.8)$、$\theta_T=0.95$。算「最终 $\Pr(p_1>p_2)\ge0.95$」的贝叶斯预测概率，以及不设阈值的期望后验优势概率。</p>
<details><summary>展开答案</summary>
<div><p>对未来 $(x_1,x_2)$ 用 Beta-二项预测分布加权：带示性函数 $I\{\Pr(p_1>p_2\mid y,x)\ge0.95\}$ 得 0.6702（与原书表 10.5 第一行贝叶斯列一致）；不设阈值、直接对 $\Pr(p_1>p_2\mid y,x)$ 取期望得 0.9258。**区别**：前者是「最终能做出足够强结论」的概率，后者是「平均而言组 1 更好的概率」。报告时必须写清用的是哪一个，不能把 0.93 当成「试验成功的概率」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">例题 10.6　单臂转双臂的三种错误率</div>
<p>10.8 设计 $n_1=15,n_2=55,l_1=2,u_1=8$，$p_0=0.2,p_1=0.4$。算 $\alpha_1,\beta_1$ 与 $p_m=0.3$ 处的第三类错误率 $\gamma$。</p>
<details><summary>展开答案</summary>
<div><p>$\alpha_1=1-F_{\mathrm{Bin}}(7;15,0.2)=0.00424$；$\beta_1=F_{\mathrm{Bin}}(2;15,0.4)=0.0271$。第三类：$\gamma_R=1-F_{\mathrm{Bin}}(7;15,0.3)=0.0500$，$\gamma_A=F_{\mathrm{Bin}}(2;15,0.3)=0.1268$，$\gamma=0.1768$。**读法**：第一阶段单独看 $\alpha_1,\beta_1$ 都很小，但「本该继续却被停」的概率仍有约 18%，所以整体 $\alpha,\beta$ 必须把第二阶段与第三类错误一起算，不能只看第一阶段。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">例题 10.7　无缝设计的优势比</div>
<p>$p_j=0.2,q_j=0.3$ 与 $p_j=0.3,q_j=0.3$ 两个剂量，算 $\omega_j$，哪个更优？若 $\phi_T=0.3,\phi_E=0.3$，后者是否可接受？</p>
<details><summary>展开答案</summary>
<div><p>$\omega_1=\frac{0.2\times0.7}{0.3\times0.8}=0.5833$；$\omega_2=\frac{0.3\times0.7}{0.3\times0.7}=1$。$\omega$ 越小越优，故第一个剂量更优（同样的有效率、更低毒性）。第二个剂量 $p=0.3$ 恰在毒性上界、$q=0.3$ 恰在有效性下界；是否可接受取决于 $\Pr(p<\phi_T\mid D)>\theta_T$ 与 $\Pr(q>\phi_E\mid D)>\theta_E$，点估计等于界值并不自动等于「可接受」——后验不确定性大时两个条件都可能不满足。</p></div>
</details>
</div>

## 练习

<div class="exercise">
<div class="ex-num">练习 10.1　定义：二期的假设与两阶段规则</div>
<p>写出 $H_0,H_1,\alpha,\beta$，并用 $(r_1,n_1,r,n)$ 描述 Simon 流程。</p>
<details><summary>展开答案</summary>
<div><p>$H_0:p\le p_0$ vs $H_1:p\ge p_1>p_0$；$\alpha=\Pr(\text{拒绝}|p_0)$ 上限，$\beta=\Pr(\text{不拒绝}|p_1)$ 上限（功效 $1-\beta$）。流程：阶段 1 收 $n_1$，若 $X_1\le r_1$ 提前停（不拒绝）；否则收满 $n$，若 $X>r$ 拒绝 $H_0$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.2　推导：$\mathrm{PET}$ 与 $E[n\mid H_0]$</div>
<p>推导 $\mathrm{PET}(p)=F_{\mathrm{Bin}}(r_1;n_1,p)$ 与 $E[n\mid p]$，说明 Simon「最优」最小化什么。</p>
<details><summary>展开答案</summary>
<div><p>$\mathrm{PET}(p)=\Pr(X_1\le r_1\mid p)=F_{\mathrm{Bin}}(r_1;n_1,p)$。期望样本量 $E[n|p]=n_1\cdot\mathrm{PET}+n\cdot(1-\mathrm{PET})=n_1+(n-n_1)[1-\mathrm{PET}(p)]$。最优设计在满足 $\alpha,\beta$ 约束的所有 $(r_1,n_1,r,n)$ 里最小化 $E[n|p_0]$（$H_0$ 下最该省人）；极小极大最小化 $\max(E[n|p_0],n)$，以略高的 $E[n|H_0]$ 换更小的最大样本量。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.3　推导：拒绝概率的枚举公式</div>
<p>写出 $\Pr(\text{拒绝 }H_0\mid p)$ 的双重求和，并说明为什么 $p_0$ 与 $p_1$ 各要一个约束。</p>
<details><summary>展开答案</summary>
<div><p>$\sum_{x=r_1+1}^{n_1}f(x;n_1,p)\sum_{y=\max(0,r+1-x)}^{n-n_1}f(y;n-n_1,p)$（$f$ 为二项质量）。$p=p_0$ 时该式 $\le\alpha$ 控假阳性（把无效药推进三期）；$p=p_1$ 时 $\ge1-\beta$ 控假阴性（别错杀有效药）。两个约束缺一不可：只控 $\alpha$ 会让设计永远提前停，只控功效会让 $\alpha$ 爆掉。R 枚举见 `code/chapter-10.R` 第 1 节。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.4　数值/代码：一次后验概率停止判断</div>
<p>先验 $\mathrm{Beta}(1,1)$，阶段 1 得 3/13 响应，算 $\Pr(p>0.2\mid y)$ 并与 $c_1=0.1$ 比较。</p>
<details><summary>展开答案</summary>
<div><p>后验 $\mathrm{Beta}(4,11)$，$\Pr(p>0.2)=1-F_{\mathrm{Beta}(4,11)}(0.2)$。R：<code>1-pbeta(0.2,4,11)</code>，数值见 `code/chapter-10.R` 第 2 节。若结果仍 $>0.1$ 则继续；若 $\le0.1$ 提前停。注意 $c_1$ 须靠模拟校准，不是频率 $\alpha$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.5　推导：条件功效与预测概率的关系</div>
<p>写出 $\mathrm{CP}(p)$、$\mathrm{PP}$ 的公式，说明为何 CP 是 PP 的特例、小样本时 CP 为何过度自信。</p>
<details><summary>展开答案</summary>
<div><p>$\mathrm{CP}(p)=\Pr(\text{最终成功}\mid p,\text{剩余 }n-m)$；$\mathrm{PP}=\int\mathrm{CP}(p)\pi(p\mid\mathcal D_m)dp$。当后验退化为 $\delta_{\hat p}$ 时 $\mathrm{PP}=\mathrm{CP}(\hat p)$。小样本后验分散，把 $p$ 钉在 $\hat p$ 忽略了「真值可能低得多」的尾部质量，故 CP 系统高于 PP、过度自信（图 10.2）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.6　反例与边界：历史对照率被高估</div>
<p>方案按 $p_0=0.2$ 设计，真实历史率其实是 0.25。Simon 的 $\alpha$、功效会怎样？两种补救。</p>
<details><summary>展开答案</summary>
<div><p>真实 $p_0$ 更高 → 在 $H_0$ 边界上响应数本来就更易越过阈值，实际 $\alpha$ **高于**标称 0.05（假阳性增多）；同时 $p_1-p_0$ 有效应差变小，功效下降。补救：① 用同期随机对照（10.7 单臂转双臂）消除对历史率的依赖；② 对 $p_0$ 做敏感性分析/用第 2 讲分层先验把历史不确定性建进去（贝叶斯两阶段 10.2），并重新校准阈值。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.7　反例与边界：预测概率的假设</div>
<p>中期之后试验悄悄放宽了入组标准（后期病人更健康）。用图 10.2 算出的 PP 还可信吗？</p>
<details><summary>展开答案</summary>
<div><p>不可信。PP 假设「未来 $n-m$ 人与已观察人群可比、同一 $p$」；人群漂移让未来响应率系统高于已观察，用旧后验外集会**低估**成功概率（或反向，取决于漂移方向），且最终分析把两段数据合并会破坏 $\alpha$。须分层/把入组时段作协变量、重新估后验预测，或按第 13 章预先规则用组合检验保住错误率。同第 6 章时间趋势之戒。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.8　数值/代码：Simon 枚举</div>
<p>用 `code/chapter-10.R` 第 1 节，说明为什么必须同时报 $E[n\mid H_0]$ 与最大 $n$，而不能只报其中一个。</p>
<details><summary>展开答案</summary>
<div><p>$E[n|H_0]$ 小可能靠「阶段 1 极早停 + 但 $n$ 很大」实现（最优设计），极小极大设计则压住 $n$ 但 $E[n|H_0]$ 略高。只报期望会隐瞒最坏资源占用；只报 $n$ 会隐瞒无效药上的平均浪费。方案须同时报两者 + 两个 PET + 校准后的 $\alpha,\beta$。枚举结果见脚本输出。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.9　方法对比：四种停止量</div>
<p>后验概率 / 条件功效 / 预测概率 / 二项计数阈值各回答什么问题？</p>
<details><summary>展开答案</summary>
<div><p>二项计数阈值（Simon）：「在固定 $p_0$ 的二项模型下，观察数是否越过频率边界」。后验概率：「给定已有数据，药优于 $p_0$ 的概率」（只看当前参数）。条件功效：「若真值恰为某点（常 $\hat p$ 或 $p_1$），剩余数据能否翻盘」。预测概率：「把参数不确定性积分掉后，trial 最终成功的概率」。四者从「计数」到「当前信念」到「点假设下的未来」到「不确定性下的未来」逐级加信息。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.10　设计判断：单臂还是转双臂</div>
<p>① 罕见肿瘤、无可靠历史对照、样本极有限；② 常见病、历史率争议大、要进确证性三期。各选哪种？</p>
<details><summary>展开答案</summary>
<div><p>① 单臂贝叶斯两阶段（可用分层先验借外部信息）+ 预测概率监控，承认历史对照的不确定性并做敏感性分析；但结论标注为探索性。② 单臂转双臂（10.7）或直接随机化二期，用同期对照消除历史率偏倚，并用组合检验/预先规则保 $\alpha$；为确证性三期铺路。承 10.7 与练习 10.6：历史率越不可靠，越该买「同期对照」这份保险。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.11　数值：Simon 设计的 PET 与期望样本量</div>
<p>设计 $(n_1,n,r_1,r)=(17,37,3,10)$，$p_0=0.2$。算 $\mathrm{PET}(p_0)$、$E[n\mid H_0]$，并说明它为什么是「最优」候选。</p>
<details><summary>展开答案</summary>
<div><p>$\mathrm{PET}(0.2)=F_{\mathrm{Bin}}(3;17,0.2)=0.5489$，$E[n|H_0]=17+20(1-0.5489)=26.02$（原书表 10.1 记 26.0）。实际 $\alpha=0.0948\le0.1$、功效 $0.9033\ge0.9$。它是在 $p_0=0.2,p_1=0.4,\alpha=0.1,\beta=0.1$ 约束下 $E[n|H_0]$ 最小的设计（原书表 10.1 第三列）。**注意**：这里的 $\alpha=0.1$ 不是 0.05；比较设计时必须连同 $(\alpha,\beta,p_0,p_1)$ 一起报，否则「最优」没有意义。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.12　推导：贝叶斯二阶段的 PoP 积分</div>
<p>写出 $\mathrm{PoP}_1$ 与 $\mathrm{PoP}_2$ 的积分，说明为什么第一阶段比 $p_0$、第二阶段比 $p_1$。</p>
<details><summary>展开答案</summary>
<div><p>$\mathrm{PoP}_1=\int_{p_0}^1\frac{p^{a+y_1-1}(1-p)^{b+n_1-y_1-1}}{B(a+y_1,b+n_1-y_1)}dp$；$\mathrm{PoP}_2=\int_{p_1}^1\frac{p^{a+y_1+y_2-1}(1-p)^{b+n-y_1-y_2-1}}{B(a+y_1+y_2,b+n-y_1-y_2)}dp$。第一阶段问「值不值得继续」——只要比无临床意义的 $p_0$ 好即可；第二阶段问「够不够好」——必须达到目标 $p_1$ 才判有前景。若第二阶段仍比 $p_0$，就会重蹈 Simon「拒绝 $H_0$ 但达不到 $p_1$」的覆辙。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.13　数值：Thall–Simon 边界随 $n$ 变化</div>
<p>用例题 10.3 的参数，算 $n=6,13,24$ 的 $L_n$，解释为什么 $L_n/n$ 大致稳定在 0.1–0.16。</p>
<details><summary>展开答案</summary>
<div><p>对每个 $n$ 从 $y=0$ 起找最大的满足 $\Pr(p_E>p_S\mid y,n)\le0.05$ 的 $y$：$n=6$ 时 $y=0$ 的概率为 0.0395≤0.05，$y=1$ 已升到 0.2315，故 $L_6=0$；$n=13$ 时 $L=1$（0.0394；下一个 0.1357）；$n=24$ 时 $L=3$（0.0460；下一个 0.1061）。完整序列正是 $0/6,1/13,2/18,3/24,4/29,5/35,6/40$。比例从 0 升到约 0.15：早期样本少、后验宽，只有 0 例响应才敢判无效；随 $n$ 增大，边界按约 10%–15% 的响应率缓慢上移。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.14　反例：PrP 的单调性</div>
<p>已观察响应数固定，为什么剩余人数 $N-n$ 增加时 PrP 不一定单调上升？举一个直觉场景。</p>
<details><summary>展开答案</summary>
<div><p>PrP 是「最终越过 $\theta_T$」的概率。剩余人数增加既给了翻盘机会，也给了继续观察坏结果的机会；若当前数据已经很强地支持有效，增加剩余人数可能让 PrP 略降（更多随机波动可能把后验拉回阈值以下），直到 $N$ 很大时又趋近于 1 或 0。图 10.2 中曲线并非处处单调。**边界**：不能把「多招人」当作必然提高成功概率；PrP 依赖当前数据与阈值。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.15　概念：双臂预测概率为什么两个方向之和小于 1</div>
<p>表 10.5 中「组 1 优于组 2」与「组 2 优于组 1」的预测概率之和远小于 1，第三部分是什么？</p>
<details><summary>展开答案</summary>
<div><p>第三部分是「试验结束时仍无法判定」——未来数据可能让 $|Z|<z_{\alpha/2}$ 或让贝叶斯后验优势达不到 $\theta_T$。两部分之和小于 1 不是计算错误，而是设计允许「不确定」作为最终结论。**设计含义**：若申办方要求「必须分出胜负」，就应提高 $N$ 或放宽阈值，而不是把剩余概率强行分配给某一组。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.16　推导/数值：第三类错误率</div>
<p>用 $n_1=15,l_1=2,u_1=8,p_0=0.2,p_1=0.4,p_m=0.3$ 算 $\gamma_R,\gamma_A,\gamma$，并说明为什么叫「第三类」。</p>
<details><summary>展开答案</summary>
<div><p>$\gamma_R=1-F_{\mathrm{Bin}}(7;15,0.3)=0.0500$，$\gamma_A=F_{\mathrm{Bin}}(2;15,0.3)=0.1268$，$\gamma=0.1768$。它衡量「真实疗效介于 $p_0$ 与 $p_1$ 之间、本该继续收集证据，却在第一阶段被停掉」的概率；既不是假阳性（第一类）也不是假阴性（第二类），而是「把不确定当结论」的错误。原书用 $p_m$ 近似，严格版应对 $p_E\in(p_0,p_1)$ 按其先验积分。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.17　设计判断：无缝设计何时值得做</div>
<p>某靶向药毒性低、一期剂量范围宽、二期想同时看多个剂量；另一细胞毒药毒性陡、一期样本少。分别是否适合 10.9 的无缝设计？</p>
<details><summary>展开答案</summary>
<div><p>前者适合：毒性低意味着剂量探索主要靠有效性，无缝设计可把多个剂量与疗效一起建模，省时且提高剂量选择精度。后者不适合：毒性陡、一期样本少，MTD 估计本身不稳；把二期有效性与一期毒性混在一起，会让剂量选择偏倚直接污染疗效结论。此时应先独立完成一期、确认 MTD，再做二期；或至少用第 9 章的安全边界与更大的模拟场景兜底。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 二期临床试验 | phase II trial | 初步疗效筛选 |
| 单臂试验 | single-arm trial | 无同期对照 |
| 历史对照 | historical control | $p_0$ 的来源 |
| Simon 两阶段设计 | Simon two-stage design | 频率学派枚举设计 |
| 最优设计 | optimal design | 最小 $E[n\mid H_0]$ |
| 极小极大设计 | minimax design | 最小最大样本量 |
| 提前终止概率 | probability of early termination (PET) | $F_{\mathrm{Bin}}(r_1;n_1,p)$ |
| 期望样本量 | expected sample size | $E[n\mid p]$ |
| 临界值 | critical value | $r_1,n_1,r,n$ |
| 后验概率设计 | posterior probability design | $\Pr(p>p_0\mid y)>c$ |
| 贝叶斯两阶段 | Bayesian two-stage design | 后验阈值替代计数 |
| 预测概率 | predictive probability | 后验预测成功概率 |
| 条件功效 | conditional power | 固定 $p$ 下的成功概率 |
| 后验预测分布 | posterior predictive distribution | 对未来数据的积分预测 |
| 随机化预测监控 | randomized predictive monitoring | PP 驱动分配/继续 |
| 二元结果 | bivariate outcome | 疗效 + 毒性 |
| 疗效-毒性边界 | efficacy-toxicity boundary | 双阈值停止 |
| 单臂转双臂 | single-to-double arm transition | 中期加同期对照 |
| 组合检验 | combination test | 合并两阶段 p 值保 $\alpha$ |
| 贝叶斯因子 | Bayes factor | 两阶段证据累乘 |
| 无缝一二期 | seamless phase I/II | 不另起二期 |
| 频率学错误率 | frequentist error rate | $\alpha,\beta$ |
| 模拟校准 | simulation calibration | 贝叶斯阈值 → $\alpha,\beta$ |
| 时间趋势 | time trend | 入组人群漂移 |
| 有效反应率 | response rate | $p_E$ |
| 标准反应率 | standard response rate | $p_S$ |
| 无效性边界 | futility boundary | $L_n$ |
| 有效性边界 | efficacy boundary | $U_n$ |
| 毒性边界 | toxicity boundary | $T_n$ |
| 最小疗效增量 | minimum efficacy increment | $\delta_E$ |
| 最大毒性容忍 | maximum toxicity tolerance | $\delta_T$ |
| 最高后验密度区间 | highest posterior density (HPD) interval | 贝叶斯二阶段定样本量 |
| 后验概率 | posterior probability (PoP) | $\Pr(p>p_0\mid y)$ |
| 预测概率 | predictive probability (PrP) | 对未来数据平均 |
| Beta-二项分布 | beta-binomial distribution | 未来响应的预测分布 |
| 后验预测分布 | posterior predictive distribution | 未来数据的分布 |
| 无信息先验 | non-informative prior | 例如 Beta(0.2,0.8) |
| 信息先验 | informative prior | 历史对照的先验 |
| 单臂转双臂 | single-to-double-arm transition | 10.7 |
| 可测疗效差异 | detectable efficacy difference | $\Delta(p_S)$ |
| 第三类错误率 | type III error rate | 本该继续却提前停 |
| 期望样本量 | expected sample size (ESS) | $n_1+2n_2(1-\mathrm{PET})$ |
| 优势比 | odds ratio | $\omega_j$ |
| 可接受剂量集 | acceptable dose set | $\mathcal S$ |
| Dale 相关性比值 | Dale association ratio | $\gamma_j$ |
| 多项分布 | multinomial distribution | 四格计数 |
| Dirichlet 分布 | Dirichlet distribution | 四格概率的先验 |
| 无缝一期二期 | seamless phase I/II | 毒性+有效性联合建模 |


## 易错点

1. **把贝叶斯阈值 $c$ 当频率 $\alpha$**：同一 $c$ 对应不同 $\alpha$，必须模拟校准（10.2）。
2. **Simon 只控 $\alpha$ 不控功效**：会设计出永远提前停的「省人」方案（练习 10.3）。
3. **$p_0$ 当已知常数**：历史率被高估会让 $\alpha$ 膨胀、功效下降（练习 10.6）。
4. **把条件功效当预测概率**：CP 用点估计、忽略后验不确定性，小样本过度自信（练习 10.5）。
5. **预测概率忽略人群漂移**：中期改入组标准后 PP 失效（练习 10.7）。
6. **只报 $E[n\mid H_0]$ 不报最大 $n$**：隐瞒最坏资源占用（练习 10.8）。
7. **二元结果只看疗效不看毒性**：伦理漏洞，须双边界（图 10.4）。
8. **疗效与毒性独立相乘**：两者相关，宜 Copula / 列联表（第 9 章）。
9. **单臂转双臂后直接合并两段做常规检验**：膨胀 $\alpha$，须组合检验（10.7/10.8）。
10. **事后挑转换时点或阈值**：破坏预先规则（第 12、13 章同戒）。
11. **预测概率不算剩余样本量 $n-m$**：PP 的本质就是「还剩多少人能翻盘」（图 10.2）。
12. **生存终点直接套二项阈值**：须换第 4 章生存模型与第 8 章删失处理（10.2.2）。
13. **无缝设计省了样本却没写方案与模拟**：人群漂移、剂量选择偏倚没兜底（10.9）。
14. **编造原书 Simon 表或 10.8 BF 常数**：标「待核」，回 PDF 印刷页 214–251 核对。
15. **沿用上一本英文书的 Simon 设计/数据**：本书 10.x 独立，按中文原著核对。
16. **拿 PDF 物理页当印刷页**：引用一律物理页减 14。
17. **把 Simon 的 $p_1$ 当作「药物真实达到的目标」**：Simon 的 $p_1$ 只是算样本量的备择值，拒绝 $H_0$ 时后验峰值常落在 $(p_0+p_1)/2$；要保证达到 $p_1$，须用贝叶斯二阶段或把第二阶段比较对象改为 $p_1$（例题 10.2）。
18. **贝叶斯二阶段的 $\pi_1,\pi_2$ 当频率 $\alpha,\beta$**：它们是后验概率阈值，须模拟校准频率错误率；$\pi=0.9$ 不意味着 $\alpha=0.1$。
19. **HPD 区间宽度与样本量方向搞反**：$\ell$ 越小要求信息越多、样本量越大；把 $\ell$ 当「允许的最大宽度」却设得很大，会得到很少的样本和很宽的后验。
20. **Thall–Simon 边界用点估计代替后验积分**：$L_n$ 由 $\Pr(p_E>p_S+\delta\mid y)\le\theta_L$ 定义，必须对 $p_S$ 的先验积分；直接把 $\hat p_E$ 与 $p_S$ 点值比较会错算边界（例题 10.3）。
21. **双臂预测概率把两个方向相加当 1**：还有「无法判定」的第三部分；设计必须允许这一结果，或提高 $N$/放宽阈值（练习 10.15）。
22. **无缝设计只报「省了多少样本」**：不报剂量选择偏倚、人群漂移与第三类错误，等于把省下的时间换成未量化的风险；方案须预先写转换规则与模拟场景（10.9）。


## 原书问题记录

| 位置 | 现象 | 处理 |
|---|---|---|
| 10.10 小结（印刷页 264） | 整理文本出现两次「10.10 小结」，一次无页码、一次带 p.264 | 已核：判定为排版/抽取重复；本讲只保留一个 |
| 表 10.1（印刷页 232） | 四个设计的 $n_1,n,r_1,r$、$E[n\mid H_0]$、$\mathrm{PET}(p_0)$ 在文本层可读 | 已按文本层引用；`code/chapter-10.R` 第 6 节重算 18/35/2/6 的 $\alpha$、功效、PET、$E[n\mid H_0]$ 核对 |
| 表 10.2（印刷页 233） | 部分行数字在文本层被拼接，列对齐不可靠 | 只引用可独立重算的 $p_0=0.1,p_1=0.3$、设计 18/35/2/6 的四个后验概率；其余不照抄 |
| 表 10.3/10.4（印刷页 236–240） | 表体数字拼接严重，难以可靠还原列对齐 | 只保留设计结构与定性结论；不编造逐格数字，脚本只重算可用 Beta 后验直接验证的量 |
| 10.8 转换假设检验（印刷页 255–258） | 文本层有完整 PoP 积分、$\alpha_1,\beta_1,\alpha_2,\beta_2,\gamma$ 与 ESS 公式 | 已按文本层重写；原书无「BF 累乘」公式，旧稿的 BF 说法已删除 |
| 10.9 无缝设计（印刷页 258–264） | 文本层有 Dale 模型、优势比、可接受集、算法与模拟设定；图 10.3–10.6 为位图 | 公式与设定按文本层引用；图中逐点数值不引用，模拟结论只引文本层可核的定性描述 |

> 说明：正文公式、算法步骤与模拟设定均已按整理文本层核对；表 10.3/10.4 的逐格数字因拼接无法可靠对齐，保持「不引用」，不用估计值冒充原书结果。

## 复现记录

- 环境：R 4.6.0（2026-04-24），macOS，`/usr/bin/time -p` 计时。
- 脚本：`code/chapter-10.R`，固定种子 `20261210`；只用 R 基础包。
- 复算内容：① Simon 两阶段全枚举（最优与极小极大）、$\mathrm{PET}(p_0)$、$\mathrm{PET}(p_1)$、$E[n|H_0]$（图 10.1、练习 10.2/10.3/10.8）；② $\mathrm{Beta}(4,11)$ 后验概率与贝叶斯停止边界（图 10.3、练习 10.4）；③ 条件功效与预测概率的离散积分（图 10.2、练习 10.5）；④ 二元疗效-毒性双边界示意（图 10.4）；⑤ 小规模模拟对照 $E[n|H_0]$ 与正确决策率；⑥ 原书表 10.1 四个设计的 $\alpha$、功效、$\mathrm{PET}$、$E[n|H_0]$ 核验；⑦ 原书表 10.2 的四个后验概率；⑧ Thall–Simon 无效性边界 $L_n$。
- 实际运行（2026-11-07，命令 `/usr/bin/time -p Rscript code/chapter-10.R`）：

```text
R: R version 4.6.0 (2026-04-24) 

[1] Simon 枚举（p0=0.2,p1=0.4,alpha=0.05,power=0.8,nmax=40）
  可行设计数 = 698 
  最优(最小 E[n|H0])：n1=14 r1=3 n=38 r=11 alpha=0.0495 power=0.8154 PET(p0)=0.6982 En0=21.24
  极小极大(最小 max(En0,n))：n1=6 r1=0 n=33 r=10 En0=25.92
  参考候选 (3/13, 10/37): PET(p0)=0.7473 PET(p1)=0.1686

[2] Beta(1,1) 先验下的后验概率
  3/13 响应: Pr(p>0.2|y) =0.6982（下界 0.1 -> 继续）
  12/20 响应: Pr(p>0.2|y) = 1 
  c=0.8: m=13 需 5 例, m=37 需 11 例
  c=0.9: m=13 需 6 例, m=37 需 12 例
  c=0.95: m=13 需 6 例, m=37 需 13 例
  c=0.99: m=13 需 8 例, m=37 需 15 例

[3] 条件功效 CP 与预测概率 PP
  x/m=6/20 rem=20: phat=0.318 CP=0.462 PP=0.457 需未来响应>=7
  x/m=6/20 rem=0: phat=0.318 CP=0 PP=0 需未来响应>=1
  x/m=12/20 rem=20: phat=0.591 CP=1 PP=1 需未来响应>=1
  x/m=6/20 rem=60: phat=0.318 CP=0.448 PP=0.454 需未来响应>=20

[4] 二元结果（n=20, c=0.8）
  响应/DLT=9/4: P(E)=0.996 P(T安全)=0.802 -> 成功
  响应/DLT=15/1: P(E)=1 P(T安全)=0.994 -> 成功
  响应/DLT=2/12: P(E)=0.179 P(T安全)=0.002 -> 停止

[5] 教学模拟：Simon 最优设计在 H0/H1 下的表现
  p=0.2: 提前停=0.701 拒绝H0=0.05 平均 n=21.19
  p=0.4: 提前停=0.113 拒绝H0=0.829 平均 n=35.29

[6] 原书表 10.1 的四个设计核验
  n1=18 n=35 r1=2 r= 6: alpha=0.0474 power=0.9016 PET0=0.7338 En0=22.53
  n1=22 n=33 r1=2 r= 6: alpha=0.0409 power=0.9018 PET0=0.6200 En0=26.18
  n1=17 n=37 r1=3 r=10: alpha=0.0948 power=0.9033 PET0=0.5489 En0=26.02
  n1=19 n=36 r1=3 r=10: alpha=0.0861 power=0.9024 PET0=0.4551 En0=28.26

[7] 原书表 10.2 的后验概率（均匀先验）
  P(H0|r1+1)=0.115 P(H1|r1+1)=0.1332 P(H0|r+1)=0.0235 P(H1|r+1)=0.1124

[8] Thall-Simon 无效性边界（Beta(0.6,1.4) vs Beta(15,35), thetaL=0.05）
  n=6: L_n=0 (Pr=0.0395)
  n=13: L_n=1 (Pr=0.0394)
  n=18: L_n=2 (Pr=0.0492)
  n=24: L_n=3 (Pr=0.046)
  n=29: L_n=4 (Pr=0.0497)
  n=35: L_n=5 (Pr=0.0455)
  n=40: L_n=6 (Pr=0.0475)

完成。
real 1.07
user 1.04
sys 0.02
```

- 未执行：无。本脚本退出码 0；上方 `real` 行为实际耗时。

## 复习清单

- [ ] 我能写出二期的 $H_0,H_1$ 与 $\alpha,\beta$。
- [ ] 我能用 $(r_1,n_1,r,n)$ 描述 Simon 流程。
- [ ] 我能推导 $\mathrm{PET}$ 与 $E[n\mid p]$。
- [ ] 我知道「最优」与「极小极大」各最小化什么。
- [ ] 我能写出拒绝概率的双重求和。
- [ ] 我知道两个约束各控什么错。
- [ ] 我能算一次 Beta 后验停止概率。
- [ ] 我知道贝叶斯阈值必须模拟校准到 $\alpha,\beta$。
- [ ] 我能区分后验概率、条件功效、预测概率。
- [ ] 我知道 CP 是 PP 在点质量后验下的特例。
- [ ] 我知道预测概率依赖剩余样本量。
- [ ] 我能说明随机化预测监控与第 6 章的关系。
- [ ] 我能写出二元结果的双停止边界。
- [ ] 我知道疗效与毒性不能独立相乘。
- [ ] 我能列出单臂转双臂的三类偏倚。
- [ ] 我知道组合检验为什么能保 $\alpha$。
- [ ] 我能说出无缝二期的转换逻辑与三类风险。
- [ ] 我能复现 `code/chapter-10.R` 的枚举与概率数值。
- [ ] 我能把 `pagemark p.N` 换算成印刷页（减 14）。
- [ ] 我能背出 Simon 表 10.1 的四个设计并解释最优/极小极大的差别。
- [ ] 我能算出 $\mathrm{PET}(p_0)$、$E[n\mid H_0]$、实际 $\alpha$ 与功效。
- [ ] 我能写出贝叶斯二阶段的 $\mathrm{PoP}_1,\mathrm{PoP}_2$ 积分。
- [ ] 我能说明 HPD 区间宽度如何决定 $n_1,n,r_1,r$。
- [ ] 我能写出 Thall–Simon 的 $L_n,U_n$ 定义并算一个边界。
- [ ] 我能写出 Beta-二项预测分布与 PrP 的求和式。
- [ ] 我能解释 PrP 为什么依赖 $N-n$。
- [ ] 我能写出双臂预测概率的 $Z$ 统计量与两种口径。
- [ ] 我能写出 Dirichlet 联合模型与两条边际 Beta 的关系。
- [ ] 我能算疗效-毒性双边界并说明为何只用边际分布。
- [ ] 我能写出单臂转双臂的 $Z$ 统计量与第一阶段预测概率。
- [ ] 我能解释可测疗效差异与 95% 分位点校准。
- [ ] 我能写出 10.8 的统一 PoP 与三种错误率。
- [ ] 我能写出 10.9 的 Dale 联合模型、优势比与可接受集。
- [ ] 我知道本章哪些内容是「教学补充」而非原书正文。

## 延伸阅读

- Simon, R. (1989). Optimal two-stage designs for phase II clinical trials. *Controlled Clinical Trials*, 10(1), 1–10. —— 10.1 的原始论文，最优/极小极大设计的枚举准则。
- Thall, P. F. & Simon, R. (1994). Practical Bayesian guidelines for phase IIB clinical trials. *Biometrics*, 50(2), 337–349. —— 10.3 的连续后验监控与 $L_n,U_n$ 边界。
- Lee, J. J. & Liu, D. D. (2008). A predictive probability design for phase II cancer clinical trials. *Clinical Trials*, 5(2), 93–106. —— 10.4 的预测概率设计。
- Shi, H. & Yin, G. (2018b). Bayesian two-stage designs for phase II clinical trials. —— 10.2 的贝叶斯二阶段与 HPD 校准（原书引用）。
- Shi, H. & Yin, G. (2018c). Seamless single-arm to double-arm phase II trials. —— 10.7 的单臂转双臂设计（原书引用）。
- Shi, H. & Yin, G. (2017). Conversion of hypothesis testing in seamless phase II trials. —— 10.8 的转换假设检验（原书引用）。
- Thall, P. F. & Cook, J. D. (2004). Dose-finding based on efficacy–toxicity trade-offs. *Biometrics*, 60(3), 684–693. —— 疗效-毒性权衡与等值曲线。
- Yin, G., Li, Y. & Ji, Y. (2006). Bayesian dose-finding in phase I/II clinical trials using toxicity and efficacy odds ratios. *Biometrics*, 62(3), 777–787. —— 10.9 的优势比无缝设计。
- Gehan, E. A. (1961). The determination of the number of patients required in a preliminary and a follow-up trial of a new chemotherapeutic agent. *Journal of Chronic Diseases*, 13(4), 346–353. —— 两阶段设计的早期原型（原书 10.10 提及）。
- Jennison, C. & Turnbull, B. W. (2000). *Group Sequential Methods with Applications to Clinical Trials*. Chapman & Hall/CRC. —— 第 12 章会展开的成组序贯理论；本章的重复监控问题在其中有系统处理。

> **下一讲**：[第 11 章　三期临床试验的统计方法](11-phase3-design.html) —— 二期说「值得试」，三期要下确证性结论：优效、非劣效、等效三类假设，连续/二分类/生存三类样本量，以及 ITT 与 PP 之争。
