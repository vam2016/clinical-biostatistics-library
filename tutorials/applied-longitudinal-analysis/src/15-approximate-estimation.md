# 第15章 广义线性混合效应模型：近似估计方法

## 学习目标

1. 解释数值积分的维数负担及近似估计的动机。
2. 从逆链接的一阶Taylor展开推导PQL工作反应。
3. 推导工作误差方差、权重与GLS更新式。
4. 区分PQL与MQL的展开位置、残差与推断目标。
5. 说明MQL作为边际估计方程时成立的条件。
6. 区分普通Laplace积分近似、PQL及多点AGHQ。
7. 识别短二元序列、极端比例与大随机方差的近似风险。
8. 正确解读工作模型的伪似然、Wald检验与尺度参数。
9. 对照癫痫和DMPA案例，区分目标差异与算法误差。
10. 用R复算并比较同一资料上的四类估计结果。

## 先修检查、范围与学习单元

先修为第4章GLS／REML与Wald、第8章线性混合模型、第11章GLM的IRLS、第14章GLMM积分似然。微积分补充：可微函数在$a$附近有$h(\eta)\approx h(a)+h'(a)(\eta-a)$。近似在展开点附近较好，离开越远，忽略的曲率越重要；算法反复更新展开点不意味着忽略的曲率自动消失。

覆盖原书15.1–15.8、文献与趾甲感染习题，纸书441–472页。已核对PDF式(15.1)–(15.7)、表15.1–15.8及计算说明。原书案例与模拟表为作者报告；工作权重的一般推导、目标成立条件、Laplace区别与本地R比较为教学补充。本讲可分为“推导—目标—近似偏差—案例与计算”四个学习单元。

[本章中英对照](../../books/Applied%20Longitudinal%20Analysis/中文译本/chapter27.html) · [原书PDF](../../books/Applied%20Longitudinal%20Analysis/Applied%20Longitudinal%20Analysis.pdf)

## 15.1 为什么考虑近似估计

第14章的积分似然准确表达了条件模型，但计算代价随随机效应维数增长。每轴30点、2个随机效应需900个张量积点；10个随机效应需$30^{10}=590490000000000$个。这里的维数是一次个体积分中的随机效应维数，不是研究中有多少个体。简单纵向资料常只有一个嵌套层、1–3个随机系数，因此高维积分问题未必严重到必须放弃准确求积。

PQL和MQL把非线性均值局部线性化，随后反复拟合加权线性混合模型。它们的吸引力是可以使用成熟的LMM计算；代价是额外近似及潜在目标错配。作者对短二元序列尤其谨慎，倾向采用有充分求积精度的积分ML。

**三个不同问题。** “优化器收敛”意味着所用算法停止；“近似准确”涉及算法目标是否足够接近所关心的模型；“目标正确”涉及所估计的参数是否回答研究问题。即使前两项看起来很好，错用MQL系数作条件效应仍会答错问题。

## 15.2 惩罚准似然（PQL）

### 15.2.1 从条件均值到工作反应

记$h=g^{-1}$，$\eta_{ij}^{b}=x_{ij}'\beta+z_{ij}'b_i$，$\mu_{ij}^{b}=h(\eta_{ij}^{b})$。原书式(15.1)–(15.2)可写成

$$g\{E(Y_{ij}\mid b_i)\}=\eta_{ij}^{b},\qquad Y_{ij}=h(\eta_{ij}^{b})+\epsilon_{ij}.$$

这是把误差定义成$Y-\mu^b$的代数表达；对离散反应，$\epsilon$不独立于均值，其条件方差为$\phi v(\mu^b)$，并不是另加一个正态观测误差。

令当前值为$\widehat\eta^b=x'\widehat\beta+z'\widehat b$，$\widehat\mu^b=h(\widehat\eta^b)$，并定义$\delta(\mu)=d\mu/d\eta$。Taylor展开：

$$Y\approx\widehat\mu^b+\widehat\delta\{x'(\beta-\widehat\beta)+z'(b-\widehat b)\}+\epsilon.$$

把已知项移到左边并除以$\widehat\delta$，得到

$$Y^*=\widehat\eta^b+\frac{Y-\widehat\mu^b}{\widehat\delta},\qquad
Y^*\approx x'\beta+z'b+\epsilon^*,\quad\epsilon^*=\epsilon/\widehat\delta. \tag{15.3}$$

这就是工作反应／伪数据。它不要求落在原反应的支持集里；二元$Y$的$Y^*$完全可以小于0或大于1。工作反应只用于当前迭代，最终仍用原来的逆链接解释$Y$。

### 15.2.2 工作权重从方差来

在当前近似下

$$\operatorname{Var}(\epsilon^*)\approx\frac{\phi v(\widehat\mu^b)}{\widehat\delta^2},\qquad
w=\frac{\widehat\delta^2}{\phi v(\widehat\mu^b)}.$$

正则链接下$\delta=v(\mu)$，所以$w=v(\widehat\mu^b)/\phi$，且$Y^*=\widehat\eta^b+(Y-\widehat\mu^b)/v(\widehat\mu^b)$。这里$v^{-1}(\mu)$表示倒数$1/v(\mu)$，不是反函数；它也不同于逆链接$g^{-1}$。

| 条件反应 | $\delta=d\mu/d\eta$ | 工作反应$Y^*$ | 工作权重$w$ |
|---|---|---|---|
| Bernoulli-logit | $p(1-p)$ | $\eta+(Y-p)/\{p(1-p)\}$ | $p(1-p)$，$\phi=1$ |
| Poisson-log | $\mu$ | $\eta+(Y-\mu)/\mu$ | $\mu/\phi$ |
| 正态-恒等 | $1$ | $Y$ | $1/\sigma^2$ |

若有offset$o$，完整线性预测子是$o+x'\beta+z'b$，工作反应构造用完整$\eta$，随后拟合LMM时需保留offset或从$Y^*$减去$o$，不能让offset系数变成待估参数。

### 15.2.3 迭代的两层职责

给定工作反应和权重，拟合LMM，更新$\beta,G$并预测$b$；再用更新的条件预测子构造新的$Y^*$和权重，重复至稳定。若$W_i=\operatorname{diag}(w_{ij})$，工作反应协方差是

$$V_i^*=Z_iGZ_i'+W_i^{-1},$$

$$\widehat\beta=\left(\sum_iX_i'V_i^{*-1}X_i\right)^{-1}
\sum_iX_i'V_i^{*-1}Y_i^*. \tag{15.4}$$

$G$可用工作LMM的ML或REML方程更新。“工作REML”并不意味着已经有了对原离散反应的精确REML似然。LMM步骤里的随机效应预测用于下一次条件展开，不要把整个过程误认成只做了一次普通GLM的IRLS。

```html
<div class="viz" data-viz="15-working" id="viz-15-working"><div class="viz-head"><p class="viz-title">交互15A · 二元工作反应为什么会很极端</p></div><div class="viz-body"><div class="viz-controls"><label>当前条件概率p<input name="p" type="range" min="0.02" max="0.98" step="0.01" value="0.2"></label><label>实际反应Y<select name="y"><option value="0">0</option><option value="1" selected>1</option></select></label></div><div class="plot"></div><div class="viz-readout" aria-live="polite"></div><p class="viz-note">教学构造，φ=1。实线表示Y=1的工作反应，虚线表示Y=0；点标记当前选择。工作反应超出0–1不是数据编码错误。</p></div></div>
```

## 15.3 边际准似然（MQL）

### 15.3.1 改变展开位置并非小改动

MQL在$x'\widehat\beta$、$b=0$处展开，工作均值为$\widehat\mu=h(x'\widehat\beta)$，不使用该人的$\widehat b$：

$$Y^{\ast\ast}=x'\widehat\beta+\frac{Y-\widehat\mu}{\widehat\delta},\qquad
Y^{\ast\ast}\approx x'\beta+z'b+\epsilon^{\ast\ast}. \tag{15.5}$$

工作误差方差和权重的形式类似，但在不同均值上求值。拟合工作LMM后，下一轮只用固定预测子更新工作反应，不能又把随机预测加回去，否则已换成另一种算法。

**作者观点。** 一阶MQL得到的是边际均值关系的回归参数，而不应当作原GLMM的条件固定效应。与PQL相比，它不仅是另一个更粗或更快的条件ML近似；它具有不同的估计方程目标。

### 15.3.2 为什么它能看作GEE

为避免把两个目标都叫$\beta$，记边际参数$\gamma$，$\mu=h(X\gamma)$。令$\Delta=\operatorname{diag}(d\mu/d\eta)$，在原反应尺度定义工作协方差

$$V^{M}=\Delta ZG^{work}Z'\Delta+\phi\operatorname{diag}\{v(\mu)\}.$$

由于$V^{\ast\ast}=ZG^{work}Z'+W^{-1}$，有$V^M=\Delta V^{\ast\ast}\Delta$。工作GLS的固定点满足

$$\sum_iX_i'(V_i^{\ast\ast})^{-1}\Delta_i^{-1}(Y_i-\mu_i)=
\sum_iD_i'V_i^{M-1}(Y_i-\mu_i)=0,\qquad D_i=\Delta_iX_i.$$

右侧正是GEE。随机效应设计在这里提供一种工作协方差的参数化。$G^{work}$不能自动解释成生成GLMM中潜在个体参数的真实方差。

**教学补充：目标解释有条件。** 要把MQL当作有效边际估计，需要所指定的边际均值$h(X\gamma)$正确、外生协变量条件适当、独立簇数充分且缺失处理满足要求。由logistic正态GLMM积分得到的真实边际均值通常不是全域上严格线性的logit模型；因此不能仅因算法叫MQL，就保证存在一组正确的边际logit系数。仅有离散的两种时间取值时，截距加时间可以饱和这两个均值，原书模拟正是这种特殊情形。

MQL不能被理解为第14章“先拟合GLMM，再把其预测积分”。后者保留GLMM的条件分布并计算其诱导边际预测；前者直接用另一套工作均值方程估计边际关系。

### 15.3.3 一个检验展开质量的图

```html
<div class="viz" data-viz="15-taylor" id="viz-15-taylor"><div class="viz-head"><p class="viz-title">交互15B · 局部切线为何不能替代整个概率曲线</p></div><div class="viz-body"><div class="viz-controls"><label>展开点η0<input name="eta" type="range" min="-3" max="3" step="0.1" value="-1"></label><label>该人的随机偏移b<input name="b" type="range" min="-4" max="4" step="0.1" value="2"></label></div><div class="plot"></div><div class="viz-readout" aria-live="polite"></div><p class="viz-note">教学构造：蓝线为expit(η0+b)，金虚线为在b=0处的一阶近似。近似线可以越过0或1；PQL会把展开位置移向当前个体估计，仍需评估剩余曲率。</p></div></div>
```

## 15.4 近似准确性、目标及推断的警示

### 15.4.1 多一些个体与多一些重复观测并不等价

PQL近似的准确性与每个个体的条件信息量有关。原书用$\sum_jx_{ij}Y_{ij}$及$\sum_jz_{ij}Y_{ij}$这类加权和来说明：较大的计数或适度的大分母二项反应更容易接近正态；每人仅少量二元0/1观测时，局部正态近似可能很差。随机效应估计尤易向0衰减，固定效应也可能衰减。

让$N$很大可以降低抽样波动，却不自动消除每个人短序列的近似误差。增大每人$n_i$或每次二项分母才可能提高每个积分／展开的质量。成功数和失败数均不能过于稀少；“期望超过5”只是作者给出的经验线索，不是充分必要定理。极端概率、很大的随机效应方差、稀疏随机斜率等仍可能使近似失真。

### 15.4.2 原书模拟表：究竟相对哪个真值

表15.2使用$N=5000$，一半观测$t=0$、另一半$t=1$，生成模型$\operatorname{logit}p=1.5-3t+b$、$\operatorname{Var}(b)=1$。条件真值为$(1.5,-3)$；边际两个均值诱导的logit真值约$(1.257,-2.514)$。

| 每人n | PQL截距 | PQL时间 | PQL方差 | MQL截距 | MQL时间 |
|---:|---:|---:|---:|---:|---:|
| 4 | 1.310 | −2.619 | .647 | 1.257 | −2.513 |
| 8 | 1.370 | −2.752 | .780 | 1.267 | −2.545 |
| 16 | 1.415 | −2.844 | .864 | 1.263 | −2.539 |
| 32 | 1.443 | −2.902 | .947 | 1.255 | −2.511 |
| 64 | 1.470 | −2.939 | .962 | 1.255 | −2.510 |
| 128 | 1.490 | −2.972 | .971 | 1.263 | −2.519 |

这张表是**原书报告的模拟结果**，并非本教程重新运行了5000人的全部实验，也不是已知重复模拟次数的Monte Carlo平均。大N减少但不会彻底消除抽样变异。n=4时PQL时间效应相对条件真值的衰减约12.7%，方差衰减35.3%；MQL应与−2.514比较，而不是与−3比较。

n=16时，基线二项分母仅8，边际失败期望约$8\times.22=1.76$；n=64时为$32\times.22=7.04$。这解释了为何总共有很多二元观测，仍可能存在每个展开点附近的信息不足。

```html
<div class="viz" data-viz="15-bias" id="viz-15-bias"><div class="viz-head"><p class="viz-title">交互15C · 先选目标，再谈偏差</p></div><div class="viz-body"><div class="viz-controls"><label>查看指标<select name="metric"><option value="slope">时间系数的绝对值</option><option value="variance">PQL随机方差</option></select></label><label>每人测量次数<select name="n"><option>4</option><option>8</option><option>16</option><option>32</option><option selected>64</option><option>128</option></select></label></div><div class="plot"></div><div class="viz-readout" aria-live="polite"></div><p class="viz-note">原书表15.2。蓝线PQL、金线MQL，各自参照条件／边际真值；方差图只比较PQL，不能把MQL工作方差解释成同一潜在方差。</p></div></div>
```

### 15.4.3 PQL与普通Laplace并非同义词

作者以Laplace思想说明PQL的来源，并指出单点自适应求积对应Laplace积分近似。这里需要避免一个常见跳步：**PQL不能普遍等同于对原GLMM完整似然作普通Laplace近似。**

令$\ell_i(b)=\log f(Y_i\mid b)+\log f(b)$，$\widetilde b_i$为其众数，$H_i=-\partial^2\ell_i/\partial b\partial b'$。普通Laplace近似为

$$\log L_i\approx\ell_i(\widetilde b_i)+\frac q2\log(2\pi)-\frac12\log|H_i|.$$

它直接近似积分目标，并包含局部曲率行列式。PQL使用工作反应、近似权重与LMM方程；其具体实现可能涉及修正Laplace和额外近似，结果不必等于普通Laplace ML。[SAS官方方法说明](https://support.sas.com/documentation/cdl/en/statug/63962/HTML/default/statug_glimmix_a0000001430.htm)明确区分两种实现。[glmer官方说明](https://lme4.github.io/lme4/reference/glmer.html)中`nAGQ=1`指Laplace，`nAGQ=0`是另一个更快的近似，也不应直接改名为MQL或MASS的PQL。

### 15.4.4 伪似然、SE与模型比较

PQL/MQL报告的工作LMM对数似然对应变换后的伪数据；变换和权重还依赖拟合值。因此不能把它当作原反应的联合似然，用来进行GLMM的普通LR检验或直接比较不同均值模型的AIC。没有真正似然时，通常转向Wald对比及恰当的估计方程方差；但SE和Wald也不能消除近似造成的系数偏倚。

MQL作边际估计时，可用按人聚合的sandwich，见第13章。PQL条件效应的模型SE依赖近似；短序列时“SE看起来合理”不能证明估计可靠。小簇数、边界方差与不稳定$G$还需额外谨慎。

对不完整结局，准确观测似然的MAR可忽略性结论不能直接移植到PQL／MQL。作者强调这两种近似在MAR但非MCAR时可能严重有偏；合理做法是明确缺失假设、使用合适的观测似然或加权等方法，并做敏感性分析。也不能说“MCAR保证所有PQL都无偏”，因为线性化误差仍在。

## 15.5 两个案例：何时接近，何时失真

### 15.5.1 癫痫计数：PQL在较大计数下接近求积ML

仍用第14章的59人试验，原书为展示方法排除49号患者，得到58人。模型含offset$\log T$，随机截距和随机$Post$效应，$Post=0/1$。每个2周随访平均计数约6–10，比短二元序列更支持局部正态近似。

| 参数 | 积分ML（表14.7） | PQL，φ=1（表15.3） | MQL（表15.4） | 无结构GEE（表15.5） |
|---|---:|---:|---:|---:|
| 截距 | 1.0692 | 1.0869 | 1.3476 | 1.3312 |
| Post | .0078 | .0115 | .1118 | .1141 |
| 治疗 | −.0079 | −.0074 | −.1068 | −.1021 |
| 治疗×Post | −.3461 | −.3415 | −.3024 | −.3167 |
| 交互SE | .1489 | .1490 | .1711 | .1494 |

PQL与积分ML的条件系数相近。PQL典型治疗患者的变化率比为$e^{.0115-.3415}=.719$，约下降28%。释放工作尺度后，原书得到$\widehat\phi=1.94$，随机效应方差下降，交互约−.303（SE .151）。尺度与$G$竞争解释变异，必须在比较前统一它们的处理。

MQL与GEE的边际系数接近，但不能因点估计接近就保证每个检验结论一致：表中MQL交互$z\approx-1.77$，GEE约−2.12。样本量、工作权重与SE估计都影响阈值结论。

**教学补充：log链接的一个重要例外。** 若随机设计只有$z=(1,Post)$，且两治疗组共享相同$G$，则边际化加上$\tfrac12z'Gz$。由于$Post^2=Post$，它仅改变截距与Post主效应，不必改变治疗或治疗×Post系数。因此，不能把表中交互估计差异全都解释为两个理论目标本来不同；近似、不同工作协方差及有限样本也会造成差异。原书关于“目标不同”的一般提醒仍重要，但要按具体模型逐项核对。

### 15.5.2 DMPA二元资料：不能只看趋势方向相同

1151名女性只有最多四个二元间隔，且有约37%退出。仍用$t,t^2,Dt,Dt^2$和随机截距的模型。

| 参数 | 积分ML（表14.2） | PQL（表15.6） | MQL（表15.7） |
|---|---:|---:|---:|
| 截距 | −3.8057 | −2.5859 | −2.2163 |
| 时间 | 1.1332 | .7735 | .6851 |
| 时间平方 | −.0419 | −.0267 | −.0314 |
| 剂量×时间 | .5644 | .3666 | .3080 |
| 剂量×时间平方 | −.1096 | −.0725 | −.0611 |
| 随机／工作方差 | 5.0646 | 1.8488 | 1.2608 |

PQL与积分ML意图估计同一条件模型，但方差仅约为ML的36.5%，固定效应也明显衰减。12个月低剂量组相对外推$t=0$的条件OR，ML约$e^{4(1.1332)+16(-.0419)}=47.5$；PQL约$e^{4(.7735)+16(-.0267)}=14.4$。趋势同向和某些P值相近不足以证明近似可以接受。

MQL一栏按边际工作均值解释，工作方差不再是同一潜在随机截距方差。由于资料有大量退出，一般MAR下不能仅凭这张MQL表声称边际推断有效；作者其他段落的“有效边际估计”表述必须与缺失条件一起读。此处未重拟合DMPA和原书癫痫完整个体资料。

```html
<div class="viz" data-viz="15-dmpa" id="viz-15-dmpa"><div class="viz-head"><p class="viz-title">交互15D · 同向趋势也可能有很不同的效应量</p></div><div class="viz-body"><div class="viz-controls"><label>剂量组<select name="group"><option value="0">100 mg</option><option value="1">150 mg</option></select></label><label>间隔t<input name="time" type="range" min="1" max="4" step="0.1" value="4"></label><label>纵轴<select name="view"><option value="logchange">相对外推t=0的log odds变化</option><option value="probability">对应模型预测概率</option></select></label></div><div class="plot"></div><div class="viz-readout" aria-live="polite"></div><p class="viz-note">原书参数换算：蓝色ML条件、金色PQL条件、第三色MQL边际工作模型。概率图前两条用b=0，第三条是边际工作均值，不能作为同一目标的精度排名。</p></div></div>
```

## 15.6 软件计算：先辨认模型，再辨认估计方法

### 15.6.1 原书SAS选项的两维含义

| 选项 | 展开位置 | 工作协方差更新 | GLMM规格下的回归解释 |
|---|---|---|---|
| RSPL | 当前个体随机预测，PQL | 工作REML | 近似条件固定效应 |
| MSPL | 当前个体随机预测，PQL | 工作ML | 近似条件固定效应 |
| RMPL | b=0，MQL | 工作REML | 边际工作均值参数 |
| MMPL | b=0，MQL | 工作ML | 边际工作均值参数 |
| LAPLACE | 被积函数众数附近 | 积分近似的ML | 条件固定效应 |
| QUAD | 自适应多点积分 | 积分ML | 条件固定效应 |

R/M表示工作协方差方程是否受限，S/M表示subject-specific／marginal展开，PL表示pseudo-likelihood。若一开始指定的就是无G侧随机效应的边际模型，PQL和MQL展开不再有这个区别；匹配的RSPL/RMPL或MSPL/MMPL可等价。**“随机效应方差估计为0”与“事先无随机效应的模型规格”不能在所有边界推断中混为一谈。**

SAS的`RANDOM`既可指定G侧随机效应，也可用`RESIDUAL`或`_RESIDUAL_`指定R侧工作协方差。一个语句名不决定统计目标。`DIST=`在完整GLMM中指条件分布，在边际准似然规格中主要给定链接和方差函数；它不保证整个相关反应向量具有某个联合分布。`EMPIRICAL`请求经验方差并不会修正均值或缺失偏差。

原书计算段一处把加入尺度的语句称为“G-side”变体，但随后示范`RANDOM _RESIDUAL_`，其作用属于R侧尺度。应依模型职责理解。以上是原书语法和[SAS官方估计方法说明](https://support.sas.com/documentation/cdl/en/statug/68162/HTML/default/statug_glimmix_syntax01.htm)的对照，SAS代码未在本机执行。

### 15.6.2 已实际运行的R比较

[本章脚本](code/chapter-15.R)读取第14章的[240人×6次教学二元数据](data/ch14-binary-teaching.csv)。实际运行的R为4.6.0，MASS为7.3-65、nlme为3.1-169；AGHQ与Laplace使用已安装lme4 2.0.1。它们都使用相同观测、相同固定设计和随机截距，便于隔离方法差异。

~~~r
pql <- MASS::glmmPQL(
  y ~ time * group, random = ~ 1 | id,
  family = binomial, data = d, niter = 100,
  control = nlme::lmeControl(sigma = 1), verbose = FALSE)
~~~

`glmmPQL`反复调用`lme`，其职责由[MASS官方说明](https://www.stat.math.ethz.ch/R-manual/R-devel/library/MASS/html/glmmPQL.html)描述。本次还检查了已安装函数：它调用工作ML步骤并使工作`logLik`返回NA。默认会估计工作残差尺度；为与固定$\phi=1$的目标比较，脚本明确用`lmeControl(sigma=1)`固定尺度，并另保存默认自由尺度结果。自由尺度只是工作近似的选择，不能赋予单次Bernoulli观测一个任意真实分散参数。

| 方法 | 截距 | 时间 | 交互 | 随机／工作方差 | 工作尺度 |
|---|---:|---:|---:|---:|---:|
| AGHQ 40点 | −1.080151 | .378020 | −.017961 | 1.682534 | 1 |
| 普通Laplace | −1.076764 | .377100 | −.018603 | 1.545017 | 1 |
| PQL，固定尺度 | −.940404 | .329536 | −.016299 | 1.131896 | 1 |
| PQL，自由尺度 | −.983134 | .344904 | −.015484 | 1.405875 | .824635 |
| 一阶MQL | −.826061 | .288601 | −.017837 | .832185 | 1 |

PQL和Laplace并未给出相同结果。这里PQL时间系数和方差较小，但一次模拟样本的差异不是重复抽样偏倚的估计，更不能给出对所有资料的误差比例。MQL参数目标不同，不应把它的方差.832185称为对真实$\tau^2$的低估。

MQL为本章自写的一阶教学实现：每轮只用固定预测子构造工作反应，采用固定尺度的工作ML，再以原二元尺度的$V^M$计算按人的sandwich。6次更新达到最大变化小于$10^{-7}$；不含高阶MQL、缺失加权或小样本校正。[完整估计表](data/ch15-estimation-results.csv)与[迭代表](data/ch15-mql-iterations.csv)可下载。代码中的工作均值是线性logit近似，不声称与生成GLMM在全部连续时间上的精确边际均值相同。

### 15.6.3 报告时应该交代什么

写明反应分布和链接、固定／随机设计、时间编码和offset；说明使用积分ML、普通Laplace还是哪一种PQL/MQL；说明工作ML／REML和尺度固定与否；记录近似精度或敏感性结果；给出符合目标的效应与方差；说明缺失假设。不要只写“采用混合模型分析”，因为同一软件界面可能产生不同统计对象。

## 15.7 再看推导：PQL与MQL到底差在哪里

原书本节式(15.6)–(15.7)回到条件均值模型，并通过展开推导工作反应。把前面的推导压缩成一张核对表：

| 项目 | PQL | 一阶MQL |
|---|---|---|
| 当前展开点 | $x'\widehat\beta+z'\widehat b$ | $x'\widehat\gamma$ |
| 用于构造工作反应的均值 | 条件$\widehat\mu^b$ | 边际工作$\widehat\mu$ |
| 原反应残差 | $Y-\widehat\mu^b$ | $Y-\widehat\mu$ |
| 下一轮是否使用个体随机预测 | 是 | 否 |
| 回归目标 | 条件GLMM固定效应的近似 | 指定边际均值的估计方程 |
| 工作G的解释 | 试图近似潜在G | 权重／工作协方差参数 |

在一般非正则链接下，不能简单把$\delta$替换成$v$。正确公式始终是$Y^{work}=\eta+(Y-\mu)/\delta$、$w=\delta^2/(\phi v)$。例如probit链接二元资料，$\delta=\varphi(\eta)$，不是$p(1-p)$；于是$w=\varphi(\eta)^2/\{p(1-p)\}$。这既是推导检验，也是避免直接复制logit公式的实务方法。

原书展开中的$\operatorname{Var}(\epsilon)$应理解为给定$b$的条件方差；一处误差缩放记号出现$\widehat\rho$，按上下文及推导应为$\widehat\mu$。条件方差依赖$b$，只有在当前值冻结后，才成为工作LMM使用的已知相对权重。

## 15.8 延伸阅读与迁移练习

作者推荐Breslow（2005）的近似估计综述，并追溯Stiratelli、Laird与Ware（1984）、Schall（1991）、Breslow与Clayton（1993）及Wolfinger（1993）。阅读时应区分对积分的近似、对条件均值的线性化、方差分量更新以及模型目标，不能仅凭“Laplace”或“quasi”名称判断两方法相同。

原书趾甲感染习题要求比较PQL、30点ML和MQL。可按四步完成：使用真实测量月份建立相同固定设计；先比较PQL与足够点数ML以评估条件估计近似；再用GEE核对MQL的边际目标；最后检查不完整测量、两种效应的可比性和SE。未取得该习题完整个体资料时，应停留在分析方案和教学复算，不能报告臆造的软件结果。

## 练习

<div class="exercise"><div class="ex-num">练习15.1 · 计算量</div><p>每轴K=20，q从2增到4，总节点数增加多少倍？</p><details><summary>展开答案</summary><p>20²=400到20⁴=160000，增加400倍。此为张量积节点数，实际优化时间还取决于个体数、步数和单次求值成本。</p></details></div>

<div class="exercise"><div class="ex-num">练习15.2 · 伪数据不是概率</div><p>logit模型当前p=.2，Y=1，φ=1，求η、Y*和工作权重。</p><details><summary>展开答案</summary><p>η=log(.2/.8)=−1.386294；δ=.16；Y*=−1.386294+.8/.16=3.613706；w=.16。Y*大于1不违背概率约束，因为它是线性化反应。</p></details></div>

<div class="exercise"><div class="ex-num">练习15.3 · 工作方差</div><p>为什么正则链接的权重为v(μ)/φ，而不是其倒数？</p><details><summary>展开答案</summary><p>工作误差为ε/v(μ)，其方差=φv(μ)/v(μ)²=φ/v(μ)，权重取该方差的倒数，所以是v(μ)/φ。把原反应方差与工作误差方差混淆会反转权重。</p></details></div>

<div class="exercise"><div class="ex-num">练习15.4 · 变换目标</div><p>MQL在每轮更新中是否应使用x'γ+z'b预测均值？</p><details><summary>展开答案</summary><p>本章一阶MQL不应使用该个体随机预测，而以x'γ构造工作均值。若加回当前b，展开位置和残差发生改变。MQL仍可用Z参数化工作协方差，但这不等于条件均值中保留b。</p></details></div>

<div class="exercise"><div class="ex-num">练习15.5 · 比较真值</div><p>表15.2的MQL时间估计−2.513，相对条件真值−3似乎有16.2%偏差。这个评价对吗？</p><details><summary>展开答案</summary><p>目标错配。此例两个时间均值的边际logit真值约−2.514，应与它比较，差约.001。MQL不能由此被称作精确条件GLMM估计，也不能推广到任意连续协变量的边际logit关系。</p></details></div>

<div class="exercise"><div class="ex-num">练习15.6 · N与n</div><p>为什么把500人各4次改为5000人各4次，不保证消除PQL近似偏差？</p><details><summary>展开答案</summary><p>更多独立个体降低抽样误差，但每个个体的局部展开仍基于4个离散反应，近似误差可能持续。增加每人的信息量与增加独立簇数承担不同职责。</p></details></div>

<div class="exercise"><div class="ex-num">练习15.7 · 模型比较</div><p>能否用两个PQL输出的工作AIC选择二次时间项？</p><details><summary>展开答案</summary><p>不能把工作伪似然AIC当作原GLMM联合似然的普通AIC。工作反应和权重随模型改变。可用合适Wald对比并评估近似，或在同一原资料上以充分精度的完整似然方法比较；还须满足模型比较条件。</p></details></div>

<div class="exercise"><div class="ex-num">练习15.8 · 三个方法名</div><p>“PQL就是Laplace，glmer(nAGQ=0)就是MQL”错在哪里？</p><details><summary>展开答案</summary><p>普通Laplace近似原积分似然，PQL还有工作模型和相关近似，二者不普遍相同。nAGQ=0为glmer的另一个快速近似选项，不能仅凭点数把它等同于本章MQL算法。应核对展开位置、目标函数和实现。</p></details></div>

<div class="exercise"><div class="ex-num">练习15.9 · 病例判断</div><p>DMPA的PQL方差1.8488与ML方差5.0646差多少？趋势同向能否说明近似足够？</p><details><summary>展开答案</summary><p>PQL约为ML的36.5%，相对低约63.5%。这只是同数据两估计的相对差，不能直接当作已知真值下的抽样偏倚。趋势同向不足以支持效应量与异质性估计可靠，且退出还需单独处理。</p></details></div>

<div class="exercise"><div class="ex-num">练习15.10 · 一个log链接反例</div><p>共享G、随机设计(1,Post)，Post为0/1。边际化是否必然改变治疗×Post系数？</p><details><summary>展开答案</summary><p>不必然。额外项为g00/2+g01 Post+g11 Post²/2，因Post²=Post，只影响截距与Post主效应。交互列不在这个修正中；实际估计差还可能来自近似、权重和抽样变异。</p></details></div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 惩罚准似然 | penalized quasi-likelihood, PQL | 在当前个体预测附近线性化 |
| 边际准似然 | marginal quasi-likelihood, MQL | 本章一阶方法的边际工作方程 |
| 工作反应／伪数据 | working response / pseudo-data | 当前值产生的变换反应 |
| 伪似然 | pseudo-likelihood | 工作LMM的近似目标 |
| 一阶展开 | first-order Taylor expansion | 用局部切线替代曲线 |
| 展开位置 | locus of linearization | 近似围绕哪个预测子 |
| 拉普拉斯近似 | Laplace approximation | 以众数和曲率近似积分 |
| 工作尺度 | working scale parameter | 控制工作误差方差的φ |
| 受限伪似然 | restricted pseudo-likelihood | 工作协方差用REML方程 |
| 维数灾难 | curse of dimensionality | 张量积成本K^q增长 |
| 向零衰减 | attenuation toward zero | 效应绝对值或方差减少 |
| 模型目标错配 | mismatch of targets | 用一个参数回答另一问题 |
| 经验方差 | empirical / sandwich variance | 按独立簇估计方程计算 |
| G侧／R侧 | G-side / R-side | 随机参数／残差工作协方差 |

## 易错点

- 把Y*解释成拟合概率：它是伪数据，支持集不同。
- 对所有链接使用δ=v：只有相应正则链接才成立。
- 先对Y算逆方差再用于工作LMM：必须使用变换后误差的方差。
- 把工作REML叫作原离散GLMM的精确REML：它作用于当前伪数据。
- 用MQL方差估计个体异质性：它可能只是边际工作协方差参数。
- 只看PQL与ML显著性是否相同：效应量和方差可能仍明显失真。
- 把N增加视为近似精度保证：个体信息量不足仍会留下误差。
- 使用PQL工作似然做LR或普通AIC比较：目标不是原联合似然。
- 将MQL称为自动有效的边际方法：还需正确均值、外生性和缺失条件。
- 把MASS默认工作尺度与φ=1混合比较：先统一尺度及工作ML／REML。
- 把普通Laplace、修正Laplace、PQL和单点求积直接当同义词：应核对目标函数。

## 复习清单

- [ ] 我能计算K^q并辨认q的含义。
- [ ] 我能说明简单纵向资料何时不必放弃数值求积。
- [ ] 我能写出GLMM条件均值及误差的正确条件方差。
- [ ] 我能从Taylor展开得到Y*。
- [ ] 我能推导一般工作权重δ²/(φv)。
- [ ] 我能核对Bernoulli、Poisson和正态特例。
- [ ] 我能在有offset时正确构造工作反应。
- [ ] 我能解释工作LMM中的β、G和随机预测更新。
- [ ] 我能区分PQL和MQL的展开点。
- [ ] 我能把MQL固定点写成GEE。
- [ ] 我能说明MQL工作G为何不等于潜在G。
- [ ] 我能说出边际均值成立所需条件。
- [ ] 我能区分增加N、n和二项分母的作用。
- [ ] 我能按各自真值解读表15.2。
- [ ] 我能解释大N仍可能留下系统近似误差。
- [ ] 我能区分普通Laplace与PQL。
- [ ] 我能说明伪似然AIC的限制。
- [ ] 我能解释稳健SE不能修复系数偏倚。
- [ ] 我能说明MAR下不能直接移植完整ML结论。
- [ ] 我能对照癫痫模型的log链接例外。
- [ ] 我能量化DMPA的方差及效应量差异。
- [ ] 我能解读RSPL、MSPL、RMPL和MMPL。
- [ ] 我能辨认G侧与R侧的实际职责。
- [ ] 我能说明R脚本实际执行范围与数据来源。
- [ ] 我能报告模型、目标、算法、尺度、SE与敏感性分析。

> **下一讲**：[第16章 边际模型与混合效应模型的对比](16-marginal-versus-mixed.html)——从数学、同一份交叉试验数据和研究问题三个层面决定模型。
