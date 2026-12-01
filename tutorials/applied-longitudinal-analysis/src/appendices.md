## 使用目标与先修

这份配套资料对应原书附录A、B、C，不是第23章。A用于读懂模型的设计矩阵与协方差；B解释相关数据的均值和方差；C连接方差分量在参数边界上的检验。读完应能：

1. 用维数检查判断矩阵运算是否合法。
2. 从长格式数据构造$Y,X,Z$，并识别可估计性。
3. 正确区分矩阵乘积、逐元素乘积与转置。
4. 计算线性预测与线性对比。
5. 区分对称、可逆与正定。
6. 推导线性组合的期望、方差与协方差。
7. 用全期望与全方差解释随机效应。
8. 识别普通卡方检验的边界例外。
9. 使用50∶50混合分布计算临界值与尾概率。
10. 将以上工具用于全书的完整研究问题。

建议第一次阅读第3–4章时先读A/B，学习第7–8章模型选择时读C，学完第22章再做最后的综合验收。以下手算、反例与综合问题为教学补充；原书小型血铅向量与附录C表格注明来源。

## 附录A：向量与矩阵

### A1 数字排列为何能表达一个模型

矩阵$A=(a_{ij})$的维数为“行数×列数”，$a_{ij}$取第$i$行、第$j$列。列向量是$n\times1$矩阵，行向量是$1\times n$矩阵，标量为单个数。原书把向量的元素个数有时称“length”；这与几何长度$\|y\|=\sqrt{y'y}$不同。

原书举一名安慰剂受试者在0、1、4、6周的血铅资料：

$$Y=\begin{pmatrix}30.8\\26.9\\25.8\\23.8\end{pmatrix},\qquad X=\begin{pmatrix}1&0&0\\1&0&1\\1&0&4\\1&0&6\end{pmatrix},\qquad\beta=\begin{pmatrix}\beta_0\\\beta_A\\\beta_t\end{pmatrix}.$$

这里$Y$是4×1，$X$是4×3，$\beta$是3×1，$E(Y)=X\beta$是4条均值方程的合写。这名受试者的组别列全为0，所以仅用此人的资料不能估计$\beta_A$。**表示模型所需的设计矩阵与足以识别全部参数的资料不是同一回事。**

在总体资料里，把不同受试者的$X_i$、$Y_i$逐行堆叠才可能形成满列秩设计。缺失某次结局时选择对应行与协方差子矩阵；不能只从$Y_i$删一行而保留$X_i$或$V_i$原维数。

### A2 转置、对称、对角与单位阵

转置$A'$将行列互换，$(A')'=A$，$(AB)'=B'A'$。协方差矩阵必须对称，因为$\operatorname{Cov}(Y_j,Y_k)=\operatorname{Cov}(Y_k,Y_j)$。对角矩阵只允许主对角线非零，单位阵$I$主对角线全为1，$AI=A$，但$I$的维数需匹配。

对角协方差表示各分量不相关；一般情况下不保证独立。联合多元正态时，不相关才等价于相应分量独立。非对角项为负也不自动非法；应检查整个矩阵半正定。

### A3 算术规则与逐元素运算

同维矩阵才可相加减，结果逐元素相加减；标量$cA$将每个元素乘$c$。矩阵乘法为

$$A_{p\times q}B_{q\times r}=C_{p\times r},\qquad c_{ij}=\sum_{k=1}^q a_{ik}b_{kj}.$$

内维数须相等，结果保留外维数。通常$AB\ne BA$，有时$BA$甚至无定义。R的`A * B`是逐元素乘，`A %*% B`才是矩阵乘法；不要靠R的向量循环补齐本应不匹配的矩阵维数。

教学手算：$A=\begin{pmatrix}1&2\\3&4\end{pmatrix}$、$b=(2,-1)'$，则$Ab=(0,2)'$，而逐元素乘的结果并不是这个线性组合。对纵向模型，$X\beta$每一行都在做“该次测量的协变量行×系数列”。

```html
<div class="viz" data-viz="appendix-matrix" id="viz-appendix-matrix"><div class="viz-head"><p class="viz-title">从设计矩阵读均值：组别列为何重要</p></div><div class="viz-body"><div class="viz-controls"><label>截距 β0<input name="intercept" type="range" min="20" max="40" step="0.5" value="30"></label><label>组效应 βA<input name="groupEffect" type="range" min="-10" max="10" step="0.5" value="-5"></label><label>每周斜率 βt<input name="slope" type="range" min="-2" max="2" step="0.1" value="-1"></label><label>组别<select name="group"><option value="0">安慰剂 A=0</option><option value="1">治疗 A=1</option></select></label></div><div class="plot"></div><div class="viz-readout" aria-live="polite"></div><p class="viz-note">原书给定血铅观测作为背景点；系数为可调整的教学值，均值曲线不是对原受试者拟合。显示的治疗轨迹是教学对照。</p></div></div>
```
### A4 逆矩阵、行列式与可估计性

方阵的逆满足$AA^{-1}=A^{-1}A=I$，但仅在非奇异时存在。2×2情形

$$A=\begin{pmatrix}a&b\\c&d\end{pmatrix},\quad |A|=ad-bc,\quad A^{-1}=\frac1{ad-bc}\begin{pmatrix}d&-b\\-c&a\end{pmatrix}\quad(ad-bc\ne0).$$

逆矩阵不是逐元素取倒数。“除以矩阵”只能作为有先后次序的宽泛比喻。乘积的逆为$(AB)^{-1}=B^{-1}A^{-1}$。实际数值计算优先用线性方程求解，如`solve(V, X)`；即便数学上可逆，近奇异也会导致不稳定。

原书将协方差行列式称为广义方差。它与整体散布体积相关，但依赖单位与维数，不是单个分量的平均方差。对称本身不够：原书用于说明对称性的示例矩阵含元素$s_{11}=2,s_{44}=4,s_{14}=11$，其2×2主子矩阵行列式$2\cdot4-11^2=-113$，所以**该示例不能作为协方差矩阵**；原书仅用它说明对称。

教学补充：协方差必须半正定，因为对任意$a$，$a'Va=\operatorname{Var}(a'Y)\ge0$。常规非退化多元正态密度需正定$V$；其行列式正且可逆。对称矩阵仅有$|V|>0$仍不保证正定，如$-I_2$。正定性可由特征值或Cholesky分解检查，不能只看元素或行列式。

### A5 用维数读懂GLS与对比

若$X$为$n\times p$、$V$为$n\times n$、$Y$为$n\times1$，则

$$X'V^{-1}X:p\times p,\quad X'V^{-1}Y:p\times1,\quad\widehat\beta=(X'V^{-1}X)^{-1}X'V^{-1}Y:p\times1.$$

$X$满列秩且$V$正定时，信息矩阵可逆。固定协方差下$\operatorname{Cov}(\widehat\beta)=(X'V^{-1}X)^{-1}$；协方差估计与小样本的附加不确定性应按正文讨论。

一维对比$L\widehat\beta$中$L$为1×p；多维对比$C\widehat\beta$中$C$为r×p，其协方差为$CVC'$，这里$V$指系数协方差而非原始结局协方差。符号重复时应先说明对象，不能只靠字母猜。

## 附录B：期望、方差与协方差

### B1 定义与单位

离散情形$E(Y)=\sum_y yp(y)$，连续情形$E(Y)=\int yf(y)dy$，需要相应可积条件。均值描述分布中心，方差为

$$\operatorname{Var}(Y)=E\{Y-E(Y)\}^2=E(Y^2)-E(Y)^2.$$

SD为方差平方根，与$Y$同单位；方差单位为$Y$单位的平方。SD是观测分散，SE是估计量抽样分散，不能互换。

$$\operatorname{Cov}(X,Y)=E[(X-EX)(Y-EY)]=E(XY)-E(X)E(Y).$$

协方差有量纲，相关系数除以两SD后无量纲。独立且矩存在时协方差为零；反向不成立。例如$X\sim U(-1,1)$，$Y=X^2$，两者明显依赖但$\operatorname{Cov}(X,Y)=E(X^3)=0$。

原书附录B写“$E(XY)\ne E(X)E(Y)$，除非独立”。严格说独立是等号成立的充分条件而非必要条件，上述反例中两者相等但不独立。本讲义按协方差的精确定义纠正这个概括。

### B2 线性期望与非线性陷阱

对非随机常数$a,b$，$E(a+bY)=a+bE(Y)$，$E(aX+bY)=aE(X)+bE(Y)$，**不需要独立**。但一般$E\{g(Y)\}\ne g\{E(Y)\}$。

这是第16章非线性模型的核心：$E_b[\operatorname{expit}(\eta+b)]$一般不等于$\operatorname{expit}(\eta)$；$E(e^b)=e^{\sigma_b^2/2}$在$b\sim N(0,\sigma_b^2)$时成立，也不等于$e^{E(b)}=1$。不能把线性均值规律扩展到logit或指数变换。

### B3 方差不能像均值那样直接相加

$$\operatorname{Var}(a+bY)=b^2\operatorname{Var}(Y),$$

$$\operatorname{Var}(aX+bY)=a^2\operatorname{Var}(X)+b^2\operatorname{Var}(Y)+2ab\operatorname{Cov}(X,Y).$$

差值对应负号，交叉项不能遗漏。正相关有利于差值精度，却使均值更冗余。它解释了第20章变化与平均目标对相关的不同反应。

教学例$V=\begin{pmatrix}4&3\\3&9\end{pmatrix}$，两时点平均$M=(Y_1+Y_2)/2$、变化$D=Y_2-Y_1$：

$$\operatorname{Var}(M)=\frac{4+9+6}{4}=4.75,\qquad\operatorname{Var}(D)=4+9-6=7.$$

忽略协方差会把均值方差错算为3.25、差值方差错算为13。两者的协方差为$(9-4)/2=2.5$，平均与变化并非永远不相关。

```html
<div class="viz" data-viz="appendix-moments" id="viz-appendix-moments"><div class="viz-head"><p class="viz-title">同一个协方差，平均与变化得到相反影响</p></div><div class="viz-body"><div class="viz-controls"><label>两时点相关<input name="rho" type="range" min="-0.95" max="0.95" step="0.05" value="0.5"></label><label>汇总量<select name="summary"><option value="difference">变化 Y2−Y1</option><option value="mean">两时点平均</option></select></label></div><div class="plot"></div><div class="viz-readout" aria-live="polite"></div><p class="viz-note">教学边际SD分别2和3，协方差为6ρ。曲线给出相关改变时汇总量的方差；正相关不能一概称作好或坏。</p></div></div>
```
### B4 向量形式与随机效应分解

$\mu=E(Y)$为均值列向量，$\Sigma=\operatorname{Cov}(Y)$主对角为各分量方差、非对角为协方差。对固定矩阵$A$和固定向量$c$：

$$E(AY+c)=A\mu+c,\quad\operatorname{Cov}(AY+c)=A\Sigma A',\quad\operatorname{Cov}(AY,BY)=A\Sigma B'.$$

一维$a'Y$的方差为$a'\Sigma a$。例中$A$两行为$(.5,.5)$与$(-1,1)$，故$A\Sigma A'=\begin{pmatrix}4.75&2.5\\2.5&7\end{pmatrix}$。

教学补充的全期望和全方差将这些规则连接到混合模型：

$$E(Y)=E_b\{E(Y\mid b)\},$$

$$\operatorname{Var}(Y)=E_b\{\operatorname{Var}(Y\mid b)\}+\operatorname{Var}_b\{E(Y\mid b)\}.$$

在LMM里给出$V=ZGZ'+R$；在条件独立Bernoulli模型里给出边际$p(1-p)$及不同观测共享$b$产生的协方差。条件独立并不代表把$b$平均掉之后仍独立。

## 附录C：50∶50混合卡方分布

### C1 为什么方差分量的零值是特殊位置

普通似然比检验常用$\chi^2$近似，但它需要可识别、足够正则、原假设参数位于内部等条件。方差$\sigma_b^2\ge0$，检验$H_0:\sigma_b^2=0$时零在边界，因此不能仅按“多了一个参数”就自动用$\chi_1^2$。

在特定正则的单方差分量边界问题中，渐近分布是$\tfrac12\chi_0^2+\tfrac12\chi_1^2$，其中$\chi_0^2$是集中在0的点质量。直觉上，部分样本使受约束的方差估计停在0，另一部分向正方向移动；这是直觉说明，不代替渐近理论。

更一般，原书表C.1给出$T\sim\tfrac12\chi_q^2+\tfrac12\chi_{q+1}^2$的右尾临界值。**q是指定混合分布的自由度参数，不是随意填入“随机效应个数”。**多个方差同时为零、相关参数在原假设下不可识别、有限簇及不同协方差约束，可能得到不同权重或其他分布；应根据具体检验推导或采用合适的bootstrap。

### C2 临界值与P值

对正统计量$c>0$，右尾为

$$S_q(c)=\tfrac12P(\chi_q^2>c)+\tfrac12P(\chi_{q+1}^2>c).$$

选$c_\alpha$满足$S_q(c_\alpha)=\alpha$。$q=0$、$\alpha<.5$时：

$$c_\alpha=F^{-1}_{\chi_1^2}(1-2\alpha).$$

因此5%临界值为2.705543，四舍五入2.71；普通$\chi_1^2$的5%临界值3.841459会更保守。若LRT=3，混合分布P约.04163，普通卡方P约.08326。前提是这个混合律确实适用于当前比较，不能只挑能得到显著结果的参照分布。

统计量恰为0时要处理点质量：$P(T>0)=.5$，但非随机化检验常以$P(T\ge0)=1$作P值。不要不加说明地把正统计量的“卡方P值除2”规则套到0。本页计算器在$q=0,T=0$时显示非随机化P=1，并说明右极限为.5。

### C3 原表全部临界值的数值复算

已核对PDF印刷页670（PDF第677页）的表C.1。下表由R求根复算，显示到两位小数；[完整精度CSV](data/appendix-C-critical-values.csv)可用于核对。列标题为显著性水平，单元格是**临界统计量**，不是概率。

| q | 0.3 | 0.2 | 0.1 | 0.05 | 0.025 | 0.01 | 0.005 | 0.0025 | 0.001 | 0.0005 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.27 | 0.71 | 1.64 | 2.71 | 3.84 | 5.41 | 6.63 | 7.88 | 9.55 | 10.83 |
| 1 | 1.76 | 2.50 | 3.81 | 5.14 | 6.48 | 8.27 | 9.63 | 11.00 | 12.81 | 14.18 |
| 2 | 3.06 | 3.98 | 5.53 | 7.05 | 8.54 | 10.50 | 11.97 | 13.43 | 15.36 | 16.80 |
| 3 | 4.29 | 5.36 | 7.09 | 8.76 | 10.38 | 12.48 | 14.04 | 15.59 | 17.61 | 19.13 |
| 4 | 5.49 | 6.68 | 8.57 | 10.37 | 12.10 | 14.32 | 15.97 | 17.59 | 19.69 | 21.27 |
| 5 | 6.66 | 7.96 | 10.00 | 11.91 | 13.74 | 16.07 | 17.79 | 19.47 | 21.66 | 23.29 |
| 6 | 7.82 | 9.21 | 11.38 | 13.40 | 15.32 | 17.76 | 19.54 | 21.29 | 23.55 | 25.23 |
| 7 | 8.97 | 10.44 | 12.74 | 14.85 | 16.86 | 19.38 | 21.23 | 23.04 | 25.37 | 27.10 |
| 8 | 10.10 | 11.66 | 14.07 | 16.27 | 18.35 | 20.97 | 22.88 | 24.74 | 27.13 | 28.91 |
| 9 | 11.23 | 12.87 | 15.38 | 17.67 | 19.82 | 22.52 | 24.49 | 26.40 | 28.86 | 30.68 |
| 10 | 12.35 | 14.06 | 16.67 | 19.04 | 21.27 | 24.05 | 26.07 | 28.02 | 30.54 | 32.40 |

```html
<div class="viz" data-viz="appendix-boundary" id="viz-appendix-boundary"><div class="viz-head"><p class="viz-title">边界检验计算器：混合分布的右尾</p></div><div class="viz-body"><div class="viz-controls"><label>混合自由度 q<select name="q"><option value="0">0</option><option value="1">1</option><option value="2">2</option><option value="3">3</option><option value="4">4</option><option value="5">5</option><option value="6">6</option><option value="7">7</option><option value="8">8</option><option value="9">9</option><option value="10">10</option></select></label><label>似然比统计量 T<input name="statistic" type="range" min="0" max="30" step="0.05" value="3"></label><label>显著性水平<select name="alpha"><option value=".05">5%</option><option value=".1">10%</option><option value=".01">1%</option></select></label></div><div class="plot"></div><div class="viz-readout" aria-live="polite"></div><p class="viz-note">尾概率曲线来自R基础卡方分布计算，读数在.05网格上线性插值，临界值用R求根的完整精度。该工具不自动判断混合律是否适合你的模型。</p></div></div>
```
### C4 检验前的四步核查

明确原假设下哪些参数为零、是否还有相关/其他参数不可识别；确认比较在同一资料、相同固定效应空间和适合的似然基础上进行；确定适用的参照分布；报告检验假设与区间，而非仅给“随机效应显著”。有限样本下边界问题可能更复杂，单看临界值表不够。

## 实际运行的R计算

[appendices.R](code/appendices.R)只使用基础R，已执行矩阵乘积、设计秩、逆矩阵恒等式、线性变换协方差、对称示例特征值，以及表C.1全部110格临界值的数值求根。

```r
V <- matrix(c(4, 3, 3, 9), 2, 2)
A <- rbind(mean = c(.5, .5), difference = c(-1, 1))
A %*% V %*% t(A)
# mean variance 4.75; difference variance 7; covariance 2.5
qchisq(1 - 2*.05, df = 1) # 2.705543
.5 * pchisq(3, df = 1, lower.tail = FALSE) # .04163226, T>0
```

A、B已读完整中英及公式；血铅向量与C表已核对PDF。A/B数学性质为原书内容的重述和推导，正定反例、全方差、数值实现及下面的综合方法图为教学补充。

## 全书综合验收：从问题到一份可辩护的分析

这不是新增原书章节，也不自动改变学习进度。可用以下方法图复习：

| 需要作出的决定 | 首要返回章节 | 应交付的证据 |
|---|---|---|
| 研究单位、时间和估计目标 | 1–2 | 设计图、长格式字典、主要对比 |
| 连续结局均值与基线策略 | 3、5–6 | 设计矩阵、反应剖面或轨迹、基线理由 |
| 协方差与个体异质性 | 7–9 | 协方差结构、内/间分解、随机效应条件 |
| 推断与模型检查 | 4、10 | 对比区间、残差、影响、小样本限制 |
| 二元、计数、有序结局 | 11–15 | 分布、链接、相关、积分或估计方程 |
| 条件与总体目标 | 16 | 同一尺度的标准化风险或率，清楚的目标人群 |
| 缺失与退出 | 17–18 | 缺失模式、MAR依据、MI/IPW诊断、MNAR敏感性 |
| 非线性时间 | 19 | 平滑惩罚、共享曲线与个人偏离、外推限制 |
| 设计与效能 | 20 | 科学效应、协方差敏感性、时间与人数方案 |
| 重复条件与多来源 | 21 | 直接/携带/来源交互、联合对比 |
| 额外层次 | 22 | 最高独立簇、各层方差、随机化层次 |

综合案例：某多中心随机研究随访0、3、6、12月，结局包括连续功能评分、复发次数及二元达标；个体在中心内随机，后期退出依赖既往反应；目标是12月总体达标率差以及一年平均功能改善。先定义两种目标和多重检验安排，再识别中心/患者/访视层次；连续均值可用分类时间与治疗交互，计数需暴露时间offset，二元总体目标可考虑边际模型或由GLMM标准化风险。缺失处理必须纳入既往反应，MNAR另做情景；不能以随机化为由忽略缺失，也不能把GLMM条件OR当总体风险差。第10题给出可核查的分析提纲，不替代你自己的报告。

## 练习

<div class="exercise"><div class="ex-num">练习附.1 · 维数</div><p>X为20×4，β为4×1，V为20×20，写出Xβ和X′V⁻¹X维数。</p><details><summary>展开答案</summary><p>分别20×1与4×4；中间维数须匹配。</p></details></div>

<div class="exercise"><div class="ex-num">练习附.2 · 可估计性</div><p>一名安慰剂受试者的组别列全为0，是否能估治疗效应？</p><details><summary>展开答案</summary><p>不能。矩阵可用来表示均值，但该列没有信息；需不同组的总体资料及满秩条件。</p></details></div>

<div class="exercise"><div class="ex-num">练习附.3 · 正定</div><p>对称矩阵且行列式大于0，是否一定是协方差矩阵？</p><details><summary>展开答案</summary><p>不一定。−I₂对称且行列式1，但任意非零a的a′Va为负，不是半正定。</p></details></div>

<div class="exercise"><div class="ex-num">练习附.4 · 线性变换</div><p>协方差矩阵为[[4,3],[3,9]]，求变化和平均的方差及二者协方差。</p><details><summary>展开答案</summary><p>变化方差7，平均方差4.75，协方差2.5；可由AΣA′统一算。</p></details></div>

<div class="exercise"><div class="ex-num">练习附.5 · 独立反例</div><p>X在−1到1均匀，Y=X²，为什么协方差为0却不独立？</p><details><summary>展开答案</summary><p>对称性给E(X)=E(X³)=0，因此Cov=0；但Y被X确定，明显不独立。</p></details></div>

<div class="exercise"><div class="ex-num">练习附.6 · 非线性</div><p>E(b)=0为什么不能把GLMM总体概率写成expit(Xβ)？</p><details><summary>展开答案</summary><p>期望只保持线性运算。必须积分expit(Xβ+b)，一般不同于先平均b再取expit。</p></details></div>

<div class="exercise"><div class="ex-num">练习附.7 · 边界临界值</div><p>适用½χ₀²+½χ₁²时5%临界值与T=3的P值是多少？</p><details><summary>展开答案</summary><p>约2.705543与.0416323。仅在这个边界混合律适用且T为正时使用半个χ₁²右尾。</p></details></div>

<div class="exercise"><div class="ex-num">练习附.8 · 零统计量</div><p>q=0且T=0时直接把普通卡方P除2是否恰当？</p><details><summary>展开答案</summary><p>须处理零处质量。严格正尾是.5，但非随机化上尾P(T≥0)=1；应说明采用的约定。</p></details></div>

<div class="exercise"><div class="ex-num">练习附.9 · 复杂边界</div><p>同时删掉随机截距、斜率和协方差，能否自动取q=2的50∶50混合？</p><details><summary>展开答案</summary><p>不能。边界维数、约束与原假设下不可识别参数会改变参照律，需具体理论或适当bootstrap。</p></details></div>

<div class="exercise"><div class="ex-num">练习附.10 · 综合报告</div><p>为上述多中心研究给出一份可审查的分析提纲。</p><details><summary>展开答案</summary><p>写明随机化和独立单位、两个主要目标及多重性；定义各结局尺度和时间权重；连续均值/协方差、计数offset及二元总体效应方案；中心相关和小样本处理；MAR依据、MI或IPW诊断与MNAR情景；模型检查、标准化预测、对比区间及可复算代码。不能只列软件函数或用条件OR替代风险差。</p></details></div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 转置 | transpose | 互换行列 |
| 秩 | rank | 线性独立列或行的数量 |
| 正定 | positive definite | 非零a的二次型严格为正 |
| 奇异矩阵 | singular matrix | 不可逆的方阵 |
| 广义方差 | generalized variance | 协方差行列式，依赖尺度 |
| 线性对比 | linear contrast | 指定研究问题的系数线性组合 |
| 全方差公式 | law of total variance | 条件内变异加条件均值间变异 |
| 边界参数 | boundary parameter | 零方差位于允许空间边界 |
| 零自由度卡方 | chi-squared with zero df | 零处点质量 |
| 混合分布 | mixture distribution | 以给定权重组合分布，不是把临界值取平均 |

## 易错点

- 把矩阵逆写成逐元素倒数。
- 把对称矩阵一律当合法协方差。
- 忽略差值方差中的负协方差交叉项。
- 以不相关证明一般分布中的独立。
- 把期望的线性用于logit与指数。
- 把两个卡方临界值取平均来求混合临界值。
- 按随机效应项数随意选择q。
- 资料生成完毕就把个人状态改成mastered。

## 复习清单

- [ ] 区分行、列、标量与几何长度。
- [ ] 为原书四次观测写出设计矩阵。
- [ ] 说明组别列全零的识别限制。
- [ ] 检查相加与相乘的维数。
- [ ] 手算一个矩阵×向量。
- [ ] 区分逐元素乘与矩阵乘。
- [ ] 说明转置为何颠倒乘积顺序。
- [ ] 计算2×2逆与行列式。
- [ ] 区分对称、可逆、半正定。
- [ ] 用二次型解释方差非负。
- [ ] 说明GLS信息矩阵的维数。
- [ ] 正确计算CVC′。
- [ ] 推导期望线性且不要求独立。
- [ ] 给出不相关但依赖的反例。
- [ ] 推导平均与变化的方差。
- [ ] 用全方差连接随机效应与边际方差。
- [ ] 解释零方差为何处于边界。
- [ ] 读懂附录C的行列与q。
- [ ] 复算2.71和.04163。
- [ ] 处理统计量为零的点质量。
- [ ] 说明混合律不能无条件推广。
- [ ] 完成综合案例的书面分析提纲。

> 返回[全书学习入口](index.html)。建议以练习答案、可复算结果和对假设的说明作为验收证据；当前仅标记资料就绪。
