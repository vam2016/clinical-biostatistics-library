## 学习目标与先修

本章回答设计阶段的问题：为了检出一个有科学意义的纵向效应，需要多少独立受试者、测几次、随访多久？完成后应能：

1. 区分总样本量、每组人数和观测行数。
2. 把主要研究问题写成具体的效应与检验。
3. 推导连续结局的斜率比较样本量。
4. 解释随机斜率变异给信息量设置的下限。
5. 比较延长随访、增加频次与增加受试者的收益。
6. 为任意线性汇总量计算方差。
7. 区分变化率、时间平均与基线调整后的比较。
8. 根据概率轨迹计算二分类结局所需样本量。
9. 正确使用伪数据的模型方差，识别不能使用经验方差的原因。
10. 为效应、协方差、缺失和实施成本作敏感性分析。

先修：第4章的Wald检验，第7–8章的协方差与随机斜率，第13章的GEE及三明治方差。数学记号中，$N$为**独立受试者总数**，$n$为每人测量次数，$\pi$为治疗组分配比例，$\alpha$为双侧I类错误率，$1-\gamma$为目标效能。$\gamma$不是回归系数。

本章对应原书第20章，已核对印刷页581–609；译本文件编号不是原书章号。[本地中英对照](../../books/Applied%20Longitudinal%20Analysis/中文译本/chapter34.html) · [原书PDF](../../books/Applied%20Longitudinal%20Analysis/Applied%20Longitudinal%20Analysis.pdf)。

## 20.1–20.2 从目标效应到单变量设计公式

效能是在指定备择情形下拒绝原假设的概率，不是结果显著后“结论正确的概率”。先给出最小科学意义效应$\delta$，再给出测量误差与个体异质性的合理范围，不能为了让样本量可接受而反向挑选乐观效应。

两组独立、共同方差$\sigma^2$、人数$N_1=\pi N$及$N_2=(1-\pi)N$时：

$$\operatorname{Var}(\widehat\delta)=\frac{\sigma^2}{N\pi(1-\pi)},\qquad N\approx\frac{(z_{1-\alpha/2}+z_{1-\gamma})^2\sigma^2}{\pi(1-\pi)\delta^2}. $$

这是大样本正态近似。它把方差当作已知的规划输入；小样本实际分析用$t$或其他自由度校正时，应重新验证效能。相同组方差、相同个体成本下，$\pi=.5$最有效。效应缩小一半，其他不变，样本量增至四倍。

**取整规则：**先算连续的$N$，再按随机化比例对每组向上取整，满足区组约束。总数140.10且1∶1分配，得到71人/组、总数142，不能把总数向上取整到141后仍称每组相等。

## 20.3 连续结局：先把一条轨迹化成所需的统计量

### 20.3.1 比较变化率：随机斜率不能被测量次数替代

作者先采用共同测量时间$t_1,\ldots,t_n$、完整平衡数据与线性个体轨迹：

$$Y_{ij}=\beta_{1i}+\beta_{2i}t_j+\epsilon_{ij},\quad \operatorname{Cov}\binom{\beta_{1i}}{\beta_{2i}}=G,\quad\operatorname{Var}(\epsilon_{ij})=\sigma_e^2.$$

假定个体独立、个体内残差独立同方差、残差与随机系数独立。这里个体斜率是随机变量；用每人的普通最小二乘斜率估计它：

$$\widehat\beta_{2i}=\beta_{2i}+\frac{\sum_j(t_j-\bar t)\epsilon_{ij}}{S_{tt}},\qquad S_{tt}=\sum_j(t_j-\bar t)^2.$$

所以规划中的个体斜率估计方差为

$$v_\beta=\operatorname{Var}(\widehat\beta_{2i})=g_{22}+\frac{\sigma_e^2}{S_{tt}}. $$

第一项是人群中真实变化率的异质性，第二项才是单人斜率估计的测量误差。对比两组平均斜率$\delta=E(\beta_{2i}\mid A=1)-E(\beta_{2i}\mid A=0)$，只需把单变量公式的$\sigma^2$换成$v_\beta$：

$$N\approx\frac{K v_\beta}{\pi(1-\pi)\delta^2},\qquad K=(z_{1-\alpha/2}+z_{1-\gamma})^2.$$

截距–斜率协方差$g_{12}$不出现在这个特定的完整、共同设计、OLS斜率方差里；这不意味着它在非平衡GLS设计中始终无关。更一般的随机系数模型$Y_i=Z_i\beta_i+\epsilon_i$给出$\operatorname{Cov}(\widehat\beta_i)=G+\sigma_e^2(Z_i'Z_i)^{-1}$。

只设随机截距相当于$g_{22}=0$。在相同$\sigma_e^2$下，它会漏掉变化率异质性，低估人数。不能把“复合对称下高相关有利于变化率”当成任何真实协方差下的定律。若残差自相关、时间不齐或两组协方差不同，应直接基于实际$\Sigma_i$与设计矩阵计算信息，或模拟拟合计划分析模型。

### 任意线性汇总量：统一推导的入口

令$C_i=a'Y_i$，则

$$v_C=a'\Sigma a=\sum_j\sum_k a_ja_k\sigma_{jk},\qquad \delta_C=a'(\mu_1-\mu_0).$$

共同方差时仍用$N=Kv_C/[\pi(1-\pi)\delta_C^2]$。若两组方差不同，改用$N=K\{v_{C1}/\pi+v_{C0}/(1-\pi)\}/\delta_C^2$。几个常见$a$如下：

| 目标 | 权重与解释 |
|---|---|
| 线性斜率 | $a_j=(t_j-\bar t)/S_{tt}$，单位为结局单位/时间 |
| 四次随访均值减基线 | $a=(-1,1/4,1/4,1/4,1/4)'$ |
| 等间隔五次测量的二次趋势对比 | $a=(2,-1,-2,-1,2)'$，不是未经标度就等于二次回归系数 |
| 选定末次减基线 | $a=(-1,0,\ldots,0,1)'$ |

改变$a$通常也改变效应的科学含义。不能只比较两个汇总量的方差，忽略其效应尺度。

### 20.3.2 时长、频次与间隔

在$0$到$\tau$间作$n$次等间隔测量时：

$$S_{tt}=\frac{\tau^2 n(n+1)}{12(n-1)},\qquad v_\beta=g_{22}+\frac{12(n-1)\sigma_e^2}{\tau^2n(n+1)}.$$

固定次数时，时长翻倍使测量误差项变为四分之一，但不消除$g_{22}$。固定时长增加频次的收益逐渐受到$g_{22}$限制。增加独立受试者则同时降低组均值斜率中两项方差。

对于固定$n,\tau$，把测量集中到两个端点可以增大$S_{tt}$。但这依赖同次重复误差独立等假定，无法检验曲率，也可能不适合临床实施。设计必须兼顾非线性、访视负担与退出。更多测量不等于更多独立样本。

```html
<div class="viz" data-viz="20-design" id="viz-20-design"><div class="viz-head"><p class="viz-title">设计实验室：人数、频次与随机斜率</p></div><div class="viz-body"><div class="viz-controls"><label>每人测量次数 n<input name="n" type="range" min="2" max="15" step="1" value="5"></label><label>总时长（年）<input name="tau" type="range" min="1" max="4" step="0.5" value="2"></label><label>随机斜率方差<input name="g" type="range" min="0" max="5" step="0.25" value="2"></label><label>残差方差<input name="error" type="range" min="1" max="12" step="0.5" value="7"></label></div><div class="plot"></div><div class="viz-readout" aria-live="polite"></div><p class="viz-note">教学计算：效应1.2单位/年、双侧α=.05、效能.90、1∶1分配。曲线表示不同测量次数下按组取整的总人数；不含退出调整。</p></div></div>
```
### 20.3.3 时间平均与基线调整

若主要目标是随访均值，而不是变化率，正相关的作用会改变。对$n$次同方差、等相关测量：

$$\operatorname{Var}(\bar Y_i)=\frac{\sigma^2}{n}\{1+(n-1)\rho\}.$$

正相关使均值包含更多冗余。基线尚未接受随机治疗时，把基线与随访一起平均，会稀释“治疗后平均效应”；若目标本来就定义为全时段均值，这只是另一个估计目标，不能笼统说其对自身目标有偏。

设$C_i$仅为$n-1$次基线后测量的均值。随机化组间比较用基线$Y_{i1}$作ANCOVA调整，在共同线性关系、同方差条件下，规划使用残差方差：

$$v_{C\mid0}=\operatorname{Var}(C_i)-\frac{\operatorname{Cov}(C_i,Y_{i1})^2}{\operatorname{Var}(Y_{i1})}=\operatorname{Var}(C_i)(1-r_{0C}^2).$$

等相关条件下，$\operatorname{Var}(C_i)=\sigma^2\{1+(n-2)\rho\}/(n-1)$，而

$$v_{C\mid0}=\frac{\sigma^2(1-\rho)\{1+(n-1)\rho\}}{n-1}.$$

不要把$r_{0C}$当成任意两次测量的$\rho$。作者也讨论观察性研究采用“随访平均减基线”；教学上须补充：变化分数与基线调整依赖不同假设，因果解释还需要处理混杂，不能仅凭设计非随机就一律选择差值。

### 20.3.4 书中连续结局案例：实际复算

五次测量$0,.5,1,1.5,2$年，$g_{22}=2,\sigma_e^2=7,\delta=1.2$，目标效能90%、双侧5%。$S_{tt}=2.5$，$v_\beta=2+7/2.5=4.8$，精确正态分位数计算$N=140.099$，71人/组、共142。若误设$g_{22}=0$，得到总数82；在真实$v_\beta=4.8$下，它的双侧正态近似效能仅为**.6985**。

书中表20.1也显示：固定两年，增加受试者比单纯增加频次更能突破斜率异质性的限制。相同时长改为3次测量需要约162人；5次测量延长至3年需要约96人。这些比较保持效应的“每年变化率”不变；若研究效应随时长衰减，不能直接套用。

第二个案例：基线加四次随访，$\sigma^2=8$，检出基线后平均差1单位。原书表20.2（已核对PDF印刷页598，对应PDF第609页）及本地R复算如下：

| $\rho$ | 不调整基线，总人数 | ANCOVA，总人数 |
|---|---:|---:|
| .4 | 186 | 132 |
| .5 | 212 | 128 |
| .6 | 236 | 116 |
| .7 | 262 | 96 |
| .8 | 286 | 72 |

不能推广为“ANCOVA人数在所有$\rho\in[0,1)$上都单调递减”。本例残差方差$2(1-\rho)(1+4\rho)$在$\rho=.375$达到峰值，表中只展示其后的一段。

```html
<div class="viz" data-viz="20-ancova" id="viz-20-ancova"><div class="viz-head"><p class="viz-title">相关既制造冗余，也提供可调整的信息</p></div><div class="viz-body"><div class="viz-controls"><label>共同相关 ρ<input name="rho" type="range" min="0.1" max="0.8" step="0.01" value="0.5"></label></div><div class="plot"></div><div class="viz-readout" aria-live="polite"></div><p class="viz-note">原书设计参数的解析复算。蓝线为不调整基线的随访均值比较，橙线为共同线性关系下的ANCOVA；人数均按两组取整。</p></div></div>
```
## 20.4 二分类结局：先规划概率轨迹

### 20.4.1 对数优势变化率的比较

两组分别设$\operatorname{logit}(\mu_j^{(g)})=\beta_1^{(g)}+\beta_2^{(g)}t_j$，目标$\delta=\beta_2^{(1)}-\beta_2^{(2)}$。它是**log odds/单位时间**的差，既非概率斜率之差，也非末次log OR本身。

令$X$每行为$(1,t_j)$，$A_g=\operatorname{diag}\{\mu_j^{(g)}(1-\mu_j^{(g)})\}$，假定真实相关为$R$。正确相关下单人信息与斜率方差系数为

$$I_g=X'A_g^{1/2}R^{-1}A_g^{1/2}X,\quad \nu_g=[I_g^{-1}]_{22},$$

$$\operatorname{Var}(\widehat\delta)\approx\frac{1}{N}\left\{\frac{\nu_1}{\pi}+\frac{\nu_2}{1-\pi}\right\},\qquad N\approx\frac{K}{\delta^2}\left\{\frac{\nu_1}{\pi}+\frac{\nu_2}{1-\pi}\right\}.$$

工作独立估计时仍必须用真实$R$规划稳健方差。令$H=X'A_gX$，$C=X'A_g^{1/2}RA_g^{1/2}X$，此时$\nu_g=[H^{-1}CH^{-1}]_{22}$。等价的闭式写法为

$$\nu_g=\frac{\sum_{jk}\rho_{jk}\sigma_j\sigma_k(t_j-\bar t_g)(t_k-\bar t_g)}{\{\sum_j\sigma_j^2(t_j-\bar t_g)^2\}^2},\quad \bar t_g=\frac{\sum_j\sigma_j^2t_j}{\sum_j\sigma_j^2},\quad \sigma_j^2=\mu_j^{(g)}(1-\mu_j^{(g)}).$$

工作独立并不是假定真实独立；均值变化也使时间中心成为方差加权均值。平衡设计中两种方法可能非常接近。正确协方差下的有效估计与工作独立估计是同一目标的效率比较；不能把这种比较扩展为任何错误相关假设下均保守。

### 20.4.2 恒定概率下的时间平均比较

若各组概率在随访期保持恒定$\mu_g$，$\delta=\operatorname{logit}(\mu_1)-\operatorname{logit}(\mu_2)$，工作独立GEE的规划方差系数为

$$v=\left(\frac{1}{n^2}\sum_{jk}\rho_{jk}\right)\left\{\frac{1}{\pi\mu_1(1-\mu_1)}+\frac{1}{(1-\pi)\mu_2(1-\mu_2)}\right\},\quad N=Kv/\delta^2.$$

等相关时前一括号是$\{1+(n-1)\rho\}/n$。此处$\delta$是恒定组间log OR，与上一节的时间交互作用不是同一个效应。若概率随时间变化，应使用相应时间模型与计划对比，而非用粗平均概率硬套恒定模型。

### 20.4.3 书中二分类案例与相关的可行域

两组基线概率.30，对照两年后仍.30，治疗两年后.15。假定logit随时间线性，则$\beta_1=\operatorname{logit}(.3)=-.84730$，治疗斜率$\delta=-.44365$/年。五次治疗概率约为$(.3000,.2556,.2157,.1805,.1500)$。这条曲线在概率尺度上不是直线。

在$\rho=.5$时，本地矩阵计算得到$\nu_1=1.267549,\nu_2=.952381$，共**238人**；工作独立稳健规划也取整到238。$\rho=.3$时需要**328人**。这里正相关有利于变化对比，不应移植到上一节恒定均值的比较。

二元相关不能随意取到1。任意一对成功概率$p,q$必须满足

$$\max(0,p+q-1)\le P(Y_j=1,Y_k=1)\le\min(p,q).$$

把上下界减$pq$并除$\sqrt{p(1-p)q(1-q)}$即得到相关边界。.30与.15这对的最大相关约为.64169。此外整个$R$需正定，并且存在相容的多元二元联合分布；逐对可行与正定仍不自动保证多元相容。交互图限制到本例的.1–.6，展示规划敏感性，不声称完成了任意高维联合分布存在性证明。

```html
<div class="viz" data-viz="20-binary" id="viz-20-binary"><div class="viz-head"><p class="viz-title">二分类设计：概率轨迹与相关敏感性</p></div><div class="viz-body"><div class="viz-controls"><label>共同相关 ρ<input name="rho" type="range" min="0.1" max="0.6" step="0.05" value="0.5"></label></div><div class="plot"></div><div class="viz-readout" aria-live="polite"></div><p class="viz-note">曲线用左轴显示两组边际概率。下方数值来自实际运行的R矩阵计算，给出当前ρ的样本量及伪数据标准误；未生成真实临床观测。</p></div></div>
```
## 20.5–20.6 退出、伪数据与设计核查

### 缺失不能只靠一个放大系数解决

作者建议粗略以$1/(1-f)$放大样本量。若完整分析需142人，预计15%完全失去有效信息，粗调得到$142/.85=167.06$，再按组取整到168。这个比例忽略缺失时点、部分轨迹的信息、相关结构、差异退出及缺失机制。它既不是MNAR修正，也不保证实际效能。真实设计应模拟合理的退出模式，以计划的ML、MI或IPW分析后估计拒绝率，同时报告蒙特卡洛误差。

### 为什么可以用非0/1的“伪反应”规划二分类研究

作者构造每组一个代表性轨迹，反应直接设为规划均值$\mu_j^{(g)}$，两组权重为$\pi,1-\pi$，工作相关固定为规划$R$。这是计算预期信息的工具，不是拟合真实样本，也不是把分数概率宣称为伯努利观测。

在这些均值处，残差$Y-\mu$为零，经验三明治的“肉”会退化，因此**必须取固定规划协方差下的模型方差**。其斜率差方差为$\nu_1/\pi+\nu_2/(1-\pi)$，不能再除以已经在权重中假想的样本量。真实样本$N$时才除以$N$。

本例$\rho=.5$时，伪数据SE=2.107098，平方约4.43986。$\rho=.3$时SE=2.478337，平方约6.14216。书中表20.5报告的2.1071及人数238、328与本地复算相符。所用是矩阵信息的等价实现，未假称在SAS里重新运行了原书程序。

### 可复算的R实训

[chapter-20.R](code/chapter-20.R)已实际运行，使用R基础函数，无额外包。它输出[连续设计网格](data/ch20-continuous-design.csv)、[ANCOVA比较](data/ch20-ancova.csv)、[二分类设计](data/ch20-binary-design.csv)和[伪数据](data/ch20-pseudo-data.csv)。

```r
t <- seq(0, 2, .5)
Stt <- sum((t - mean(t))^2)
v <- 2 + 7 / Stt
K <- (qnorm(.975) + qnorm(.9))^2
2 * ceiling((K * v / (.5 * .5 * 1.2^2)) / 2) # 142
# 正确相关下单人斜率的渐近方差系数
X <- cbind(1, t)
mu <- plogis(qlogis(.3) + ((qlogis(.15)-qlogis(.3))/2)*t)
D <- X * sqrt(mu * (1-mu))
R <- matrix(.5, 5, 5); diag(R) <- 1
solve(crossprod(D, solve(R, D)))[2, 2] # 1.267549
```

教学补充：更复杂设计可以在备择与原假设下分别构造信息，或作模拟效能分析；本章的简单Wald公式没有自动处理小样本自由度、极端稀疏事件、多重主要终点、集群随机化和非线性随机轨迹。第22章的上层聚类尤其不能用独立受试者公式掩盖。

## 20.7 方法选择与设计报告

一份可审查的设计说明应给出：主要效应及单位、效应的科学理由、时间网格、两组分配、协方差来源与不确定范围、计划分析与检验、缺失情景、取整与可行性。不能只给“相关.5，样本量238”的孤立数字。

本章已核对完整中英内容与关键公式及PDF表20.1、20.2、20.5。原书公式20.3的效能写法忽略远端尾概率；教学计算采用双侧正态拒绝概率$\Phi(d-z_{.975})+\Phi(-d-z_{.975})$，其中$d=|\delta|\sqrt{N\pi(1-\pi)/v}$。目标90%附近差异很小。原文部分公式下标存在排版不一致，本讲义统一为两组人数$N_1,N_2$与斜率$\beta_2^{(1)},\beta_2^{(2)}$。

## 练习

<div class="exercise"><div class="ex-num">练习20.1 · 效应尺度</div><p>把每年变化率效应由1.2改为.6，其他不变，人数怎样变化？</p><details><summary>展开答案</summary><p>未取整人数乘4。需确认改变的是同一单位、同一目标的最小效应。</p></details></div>

<div class="exercise"><div class="ex-num">练习20.2 · 斜率方差</div><p>五次0到2年测量，残差方差7、随机斜率方差2，求规划方差与人数。</p><details><summary>展开答案</summary><p>S_tt=2.5，v=4.8；双侧5%、90%效能、1∶1分配得到140.099，向上取整为142。</p></details></div>

<div class="exercise"><div class="ex-num">练习20.3 · 测量上限</div><p>无限增加频次能否把所需独立人数降到零？</p><details><summary>展开答案</summary><p>不能。固定效应与时长下v趋向g22=2；真实斜率异质性仍需通过独立受试者平均。</p></details></div>

<div class="exercise"><div class="ex-num">练习20.4 · 时间单位</div><p>把时间从年改成月，样本量应改变吗？</p><details><summary>展开答案</summary><p>不应。斜率效应除以12、随机斜率方差除以144、S_tt乘144，最终v/δ²不变。</p></details></div>

<div class="exercise"><div class="ex-num">练习20.5 · ANCOVA</div><p>为什么不能简单用1−ρ²作为基线调整系数？</p><details><summary>展开答案</summary><p>应使用基线与整个随访汇总量的相关r_0C。它通常不同于任意两次测量的ρ。</p></details></div>

<div class="exercise"><div class="ex-num">练习20.6 · 二元轨迹</div><p>基线.30、两年后.15，治疗组概率是否每年减.075？</p><details><summary>展开答案</summary><p>只有概率尺度线性才如此。本例假定logit线性，斜率约−.44365/年，概率变化率随时间变化。</p></details></div>

<div class="exercise"><div class="ex-num">练习20.7 · 相关可行性</div><p>本例把共同相关设为.9会怎样？</p><details><summary>展开答案</summary><p>仅.30和.15这对的相关上界约.64169，.9已违反二元边际约束，不能代入后把结果当作可实施设计。</p></details></div>

<div class="exercise"><div class="ex-num">练习20.8 · 伪数据</div><p>为什么不能读取伪数据的经验稳健SE？</p><details><summary>展开答案</summary><p>伪反应等于规划均值，残差为零，经验方差不反映预期抽样变异。使用固定规划R和Bernoulli方差对应的模型信息。</p></details></div>

<div class="exercise"><div class="ex-num">练习20.9 · 退出</div><p>142人设计预计15%退出，写出粗调人数及限制。</p><details><summary>展开答案</summary><p>142/.85=167.06，1∶1取整为168。该计算只作粗调；部分轨迹、退出时间和机制仍需另行评估。</p></details></div>

<div class="exercise"><div class="ex-num">练习20.10 · 规划审查</div><p>研究者用试验中观察到的效应计算事后效能，并声称不显著是人数不够，是否充分？</p><details><summary>展开答案</summary><p>不充分。设计效能应围绕预先有科学意义的效应；结果解释应报告估计与区间、精度及设计假设，观察效应的事后效能通常不提供独立信息。</p></details></div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 检验效能 | statistical power | 指定备择下拒绝原假设的概率 |
| 随机斜率方差 | random-slope variance | 真实个体变化率异质性 |
| 分配比例 | allocation proportion | 独立个体在治疗组的比例 |
| 时间平均效应 | time-averaged effect | 取决于预先定义的时间权重 |
| 伪数据 | pseudo-data | 计算规划信息的代表性均值轨迹 |
| 方差加权时间 | variance-weighted time | 二分类工作独立斜率信息中的中心 |
| 最小有意义效应 | minimum meaningful effect | 按科学意义而非预算倒推 |
| 可行相关 | feasible correlation | 需满足边际及联合分布约束 |

## 易错点

- 把Nn行当成Nn个独立单位。
- 遗漏随机斜率方差，或用基线ICC代替整个协方差。
- 在年度与月度效应之间混用单位。
- 把共同概率模型的log OR与组×时间交互混为一谈。
- 只检查相关矩阵正定，不检查二元边际限制。
- 把缺失比例放大当作效能保证。

## 复习清单

- [ ] 写出主要效应、单位与原假设。
- [ ] 区分总人数、每组人数和观测数。
- [ ] 解释K中两个正态分位数。
- [ ] 由个体OLS斜率推导vβ。
- [ ] 解释为什么g12在特定公式中消失。
- [ ] 说明随机斜率为设计带来的下限。
- [ ] 计算等间隔S_tt。
- [ ] 比较延长时间与增加频次。
- [ ] 为任意a计算a′Σa。
- [ ] 区分斜率、末次与平均效应。
- [ ] 推导ANCOVA残差方差。
- [ ] 解释ρ与r_0C之别。
- [ ] 复算142与82的差别。
- [ ] 复算.6985实际近似效能。
- [ ] 从两端概率构建logit轨迹。
- [ ] 计算二元相关上界。
- [ ] 区分有效与工作独立方差。
- [ ] 解释伪数据不能用经验方差。
- [ ] 说明退出粗调的限制。
- [ ] 给出可审查的设计敏感性分析。
- [ ] 说明何时需要模拟与小样本校正。

> 下一章：[第21章 重复测量及相关设计](21-repeated-measures.html)，把同一套相关数据方法用于交叉实验和多知情者报告。
