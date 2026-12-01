# 第11章 广义线性模型回顾

## 学习目标

1. 用随机成分、线性预测子与链接函数完整定义GLM。
2. 区分变换均值与变换每个观测值。
3. 写出Bernoulli、二项、泊松模型的均值—方差关系。
4. 解释logistic系数、优势比、绝对概率及置信区间。
5. 为不同暴露时间的计数设定offset并解释率比。
6. 建立比例优势模型，解释方向、阈值与类别概率。
7. 比较相邻类别、延续比与基线类别logit模型。
8. 推导过离散的尺度调整、泊松—Gamma与泊松—对数正态混合。
9. 从指数族推导均值、方差、得分与信息矩阵。
10. 理解迭代加权最小二乘、收敛与分离问题。
11. 用原书汇总资料复算泊松、准泊松和负二项模型。
12. 说明独立GLM何时需要扩展为纵向边际或混合模型。

## 先修检查与学习单元

需要第4章似然、Wald检验和协方差矩阵；第6章交互和非线性基函数；第9章的推断目标区分。微积分补充：$d\exp(x)/dx=\exp(x)$，$d\log(x)/dx=1/x$；复合函数逐层求导。记$N$为本章**独立**观测数；进入纵向模型后独立单位改为个体，不能把所有重复测量继续视为独立。

按原书11.1–11.8、文献与习题主题展开，纸书291–339页。可分四单元：11.1–11.3二分类与计数；11.4多分类；11.5–11.6过离散与实现；11.7估计推导。已核对PDF表11.2–11.7、指数族与得分公式，并对照表11.4全部16行数据图像。下文IRLS、分离及信息矩阵比较为教学补充；研究结论为历史案例的统计解释，不构成诊疗建议。

[本章中英对照](../../books/Applied%20Longitudinal%20Analysis/中文译本/chapter23.html) · [原书PDF](../../books/Applied%20Longitudinal%20Analysis/Applied%20Longitudinal%20Analysis.pdf)

## 11.1 从连续结局走向离散结局

一个结局只能取0或1时，均值就是事件概率；计数只能取非负整数，其方差往往随均值变化；有序等级可以排序，却不必具有相等间距。直接把这些结局放进正态同方差模型，可能给出不合范围的预测和不恰当的标准误。

GLM先处理**独立观测的一次结局**。第12–13章将把均值结构扩展到纵向资料，并用工作协方差与稳健方差处理相关；第14–15章引入随机效应。作者强调：非线性链接下，两类模型系数往往对应不同的科学目标，不能单靠拟合优度选择解释。

教学补充：线性概率模型并非数学上禁止使用，它直接描述风险差；但必须处理概率范围和异方差等问题。这里先学logistic，是因为它自然保证预测概率位于0与1之间。

## 11.2 GLM的三个组成部分

### 11.2.1 随机成分与方差函数

$Y_i$在给定协变量后服从适当的指数族分布。设$\mu_i=E(Y_i\mid X_i)$，通常

$$\operatorname{Var}(Y_i\mid X_i)=\phi v(\mu_i).$$

| 反应与分布 | 均值 | 方差 | 常用正则链接 |
|---|---|---|---|
| 连续正态 | $\mu$ | $\sigma^2$ | 恒等$g(\mu)=\mu$ |
| Bernoulli 0/1 | $p$ | $p(1-p)$ | logit |
| 二项成功数$S\sim\mathrm{Bin}(m,p)$ | $mp$ | $mp(1-p)$ | 对概率$p$使用logit |
| 泊松计数 | $\mu$ | $\mu$ | log |

Bernoulli和泊松的正式分布具有$\phi=1$，正态$\phi=\sigma^2$需估计。二项**比例**$S/m$的方差是$p(1-p)/m$，不要把成功数、比例与单个二元观测的方差混用。软件中的分母或权重正承担这个角色。

### 11.2.2 线性预测子与链接

$$\eta_i=X_i'\beta,\qquad g(\mu_i)=\eta_i,\qquad \mu_i=g^{-1}(\eta_i).$$

“线性”约束的是参数而非$x$：$\beta_0+\beta_1x+\beta_2x^2$仍是线性预测子，$\beta_0+\exp(\beta_1x)$一般不属于标准GLM。样条和交互也可放入$X$。

链接变换的是**均值**。$\log E(Y\mid X)=X'\beta$不同于$E\{\log Y\mid X\}=X'\beta$；泊松回归可以直接处理$Y=0$，没有必要先把计数取对数并加任意常数。正则链接使$\eta$等于指数族自然参数，便于推导；科学目标更适合其他尺度时也可以用非正则链接。

## 11.3 两个关键模型

### 11.3.1 Logistic：概率、优势和优势比

$$Y_i\sim\mathrm{Bernoulli}(p_i),\qquad \log\frac{p_i}{1-p_i}=\beta_0+X_i'\beta,$$

$$p_i=\frac{\exp(\eta_i)}{1+\exp(\eta_i)}.$$

优势为$p/(1-p)$，不是概率。其他协变量保持相同，$x$增加$\Delta$单位，优势比$\mathrm{OR}=\exp(\Delta\beta_x)$。若含$xz$交互，则OR为$\exp\{\Delta(\beta_x+\beta_{xz}z)\}$，不再是全体共同一个数。

给定参考概率$p_0$与OR=$r$，另一状态的概率为

$$p_1=\frac{r p_0}{1-p_0+r p_0},\quad \mathrm{RR}=p_1/p_0,\quad \mathrm{RD}=p_1-p_0.$$

例如OR=2，$p_0=0.1$时$p_1=0.1818$、RR=1.818；$p_0=0.5$时$p_1=0.6667$、RR=1.333。OR恒定不意味着风险比或风险差恒定；只有相应风险足够低时OR才近似RR。

```html
<div class="viz" data-viz="11-odds" id="viz-11-odds"><div class="viz-head"><p class="viz-title">交互11A · 相同OR，绝对概率会怎样变化？</p></div><div class="viz-body"><div class="viz-controls"><label>OR<input max="4" min="0.25" name="or" step="0.05" type="range" value="2"/></label><label>参考概率p₀<input max="0.9" min="0.02" name="p" step="0.02" type="range" value="0.3"/></label></div><div class="plot"></div><div aria-live="polite" class="viz-readout"></div><p class="viz-note">教学概率换算。实线是由OR换算的p₁，虚线为p₁=p₀；没有使用患者资料。</p></div></div>
```

**推断。** $\widehat\beta_x\pm1.96\operatorname{SE}$给出大样本log OR区间；把两端取指数得到OR区间。不能将OR直接加减1.96倍log系数的SE。预测概率区间可先用$\eta\pm1.96\sqrt{x'\widehat V_\beta x}$，再逆logit，因而自然落在允许范围。

**原书BPD案例。** 223名出生体重低于1750克婴儿，结局按原研究定义为28天时BPD；模型$\operatorname{logit}(p)=4.0343-0.4229\,\mathrm{Weight}$，Weight单位为100克。1200克取12，$p=\operatorname{expit}(-1.0405)\approx0.261$。每增加100克，OR=$e^{-0.4229}\approx0.655$，不代表风险绝对下降34.5个百分点。

调整胎龄与原书toxemia变量后，体重系数−0.2644、胎龄每周−0.3885、toxemia系数−1.3437。最后一个指数为0.261，是**调整后优势比**；原书用“约四分之一风险”作直观表达，严格地说不能把它等同风险比。调整前后OR变化也不必全部归因于混杂，logistic的非可折叠性将在后续模型比较中更重要。

**潜变量解释。** 若$L=X'\beta+e$、$e$为标准logistic误差（方差$\pi^2/3$）、$Y=I(L>0)$，则$P(Y=1)=\operatorname{expit}(X'\beta)$。若误差为标准正态则得到probit。潜变量是一种推导工具，并非数据已经证实存在这种不可观测机制。

### 11.3.2 泊松对数线性模型：把暴露量放对位置

$$P(Y_i=y)=e^{-\mu_i}\mu_i^y/y!,\qquad E(Y_i)=\operatorname{Var}(Y_i)=\mu_i.$$

若$T_i>0$为观测人时或其他暴露量，令$\lambda_i=\mu_i/T_i$：

$$\log\lambda_i=X_i'\beta,\qquad \log\mu_i=\log T_i+X_i'\beta.$$

$\log T_i$称offset，系数固定为1。它表达“相同率下，暴露量加倍，期望计数也加倍”，不是要从资料估计一条暴露弹性曲线。$e^{\Delta\beta_x}$为率比；暴露量不相同时，**计数比**还乘以$T_1/T_0$。事件率不是固定时间窗内发生至少一次事件的概率，即使可以经额外过程假设将二者联系起来。

```html
<div class="viz" data-viz="11-offset" id="viz-11-offset"><div class="viz-head"><p class="viz-title">交互11B · 计数变多，是风险率变高还是观察时间变长？</p></div><div class="viz-body"><div class="viz-controls"><label>组1/组0率比<input max="3" min="0.3" name="rr" step="0.1" type="range" value="0.7"/></label><label>组1暴露量T₁<input max="10" min="1" name="T" step="1" type="range" value="6"/></label></div><div class="plot"></div><div aria-live="polite" class="viz-readout"></div><p class="viz-note">教学构造：组0率=2/单位时间、T₀=3。两条线显示随暴露量增加的期望计数，圆点标记两组实际设定的暴露量。</p></div></div>
```

**原书冠心病案例。** 3154名男性平均随访约8年，表11.4给出按吸烟评分、血压和行为类型分层的16个事件数与人年；这些是分层汇总而非16名受试者。吸烟评分用0、10、20、30表示原书的暴露档位，是有序定量评分，不是每个人精确吸烟支数。未调整斜率约0.0318，调整后0.027344；评分增加20的调整后率比$\exp(20\times0.027344)\approx1.728$。原文一些段落把舍入值0.027用于计算1.704，或在0.0318旁使用0.0316；本教程保留明确的计算口径，表格与脚本见下。

## 11.4 有序与名义多分类模型

### 11.4.1 等级只规定顺序

$Y\in\{1,\ldots,K\}$，编号大表示等级高，不意味着1到2与4到5距离相同。任意给等级打分再作线性回归会加入等距假设。定义累计概率$F_{ik}=P(Y_i\le k\mid X_i)$；$F_{i0}=0,F_{iK}=1$，类别概率为$\pi_{ik}=F_{ik}-F_{i,k-1}$。

### 11.4.2 比例优势与方向约定

原书使用

$$\operatorname{logit}(F_{ik})=\alpha_k+X_i'\beta,\quad k=1,\ldots,K-1. \tag{11.1}$$

$\alpha_1<\cdots<\alpha_{K-1}$保证累计概率有序；模型已有阈值截距，不再另设一个普通公共截距。对所有切点，相同协变量差的累计OR均为$e^{\Delta\beta}$。正系数使“较低编号”更可能；若低编号代表健康好，则正系数有利，反之则不利。

一些软件（包括本附件使用的MASS::polr）写作$\operatorname{logit}F=\zeta_k-X'\beta$，所以其斜率方向与原书的加号约定相反。判断方向应先写公式，再看编码，不能只看正负号。

```html
<div class="viz" data-viz="11-ordinal" id="viz-11-ordinal"><div class="viz-head"><p class="viz-title">交互11C · 累计概率如何变成各等级概率？</p></div><div class="viz-body"><div class="viz-controls"><label>原书加号约定下β<input max="1.5" min="-1.5" name="beta" step="0.1" type="range" value="0.7"/></label><label>协变量x<input max="2" min="-2" name="x" step="0.1" type="range" value="1"/></label><label>显示<select name="view"><option value="category">各等级概率</option><option value="cumulative">累计概率</option></select></label></div><div class="plot"></div><div aria-live="polite" class="viz-readout"></div><p class="viz-note">教学四等级模型，阈值−1.2、0.4、1.7。各等级概率通过相邻累计概率相减得到，系数对各切点的OR相同。</p></div></div>
```

若比例性不成立，可以令$\beta_k$随切点改变（原书式11.2），或只放开部分协变量。对$p$个协变量，完全非比例比比例模型多$(K-2)p$个参数，在常规可识别和渐近条件下可作相应自由度检验。但非比例累计线可能相交，导致$F_{k+1}<F_k$、负的类别概率，需要保证预测域内合法。

比例模型下合并**相邻**等级只删除相应阈值，保留总体模型共同斜率；有限样本重新估计的数值仍可能改变，信息会损失。不能宣称合并后斜率估计逐位完全相同，也不能合并不相邻等级后继续声称原有序含义保持。

多个累计二元指标来自**同一个Y**，彼此相关。把它们当成独立Bernoulli行堆叠会得到错误似然及标准误；联合ML使用$\prod_i\pi_{i,Y_i}$，没有重复计算同一人的信息。

### 11.4.3 替代有序模型及名义模型

| 模型 | 建模的对数比 | 回答的问题 |
|---|---|---|
| 累计logit | $\log\{P(Y\le k)/P(Y>k)\}$ | 位于某阈值以下还是以上 |
| 相邻类别 | $\log\{P(Y=k)/P(Y=k+1)\}$ | 相邻两个等级的比较 |
| 延续比 | $\log\{P(Y=k)/P(Y>k)\}$ | 在已达到$k$级者中停在$k$还是继续向上 |
| 基线类别 | $\log\{P(Y=k)/P(Y=K)\}$ | 任一类别与选定参考类别比较 |

延续比适合具有自然阶段进展的目标，但倒转等级顺序会改变所问的条件事件，结果不具简单反向不变性。名义多分类无自然顺序，基线类别模型令$\eta_k=\alpha_k+X'\beta_k$，通过

$$\pi_k=\frac{e^{\eta_k}}{1+\sum_{h=1}^{K-1}e^{\eta_h}},\quad \pi_K=\frac1{1+\sum_{h=1}^{K-1}e^{\eta_h}}$$

使概率非负且和为1。联合多项估计优于把各参考比较独立拟合后任意拼接；分开估计可能近似接近，但不是一般的数值恒等，也不能忽略共同参考组产生的依赖。

### 11.4.4 关节炎试验例

原书303人随机试验中293人有第6个月评价，1=很好、5=很差。按原书加号公式，年龄单位10年，治疗系数0.6079（SE0.2142），有利方向累计OR=$e^{0.6079}\approx1.84$；年龄系数−0.2048（SE0.0983），每10年有利累计OR约0.815。4个阈值为−1.2118、0.5251、2.1494、4.1364。

比例性检验$G^2=8.55$、df6，来源于$(5-2)\times2$；未发现明显不比例证据。模型描述的是6个月的各等级分布，并未仅因试验随访过就完成纵向相关分析；有缺失的10人也需要另外考虑。本书第13章会分析重复评价。

## 11.5 过离散：三种修正的假设不同

### 11.5.1 一个尺度因子

泊松基准是$\operatorname{Var}(Y)=\mu$；准泊松采用$\phi\mu$，常以

$$\widehat\phi=\frac1{N-p}\sum_i\frac{(y_i-\widehat\mu_i)^2}{\widehat\mu_i}$$

估计尺度。若只改变这个共同常数，均值参数方程中的尺度可以约去，所以系数不变、标准误乘$\sqrt{\widehat\phi}$。这不等于指定了一个新的完整计数分布，通常没有普通意义的完整似然、AIC或泊松LRT。若方差形态并非共同倍数，单一尺度仍可能不足，可使用适当独立单位的sandwich方差。

分组二项计数可使用$\phi mp(1-p)$，例如组内相关引起的额外变异。**单个Bernoulli的边际方差必须是$p(1-p)$**；不能在保持它是单个0/1概率模型时自由指定另一个真实方差。纵向二元的相关问题发生在不同观测间，不能靠每行多估一个离散参数解决。

### 11.5.2 泊松混合的全方差推导

设$Y_i\mid U_i\sim\mathrm{Poisson}(\mu_i U_i)$，$E(U_i)=1$、$\operatorname{Var}(U_i)=a$。则

$$E(Y_i)=\mu_i,\qquad\operatorname{Var}(Y_i)=E(\mu_iU_i)+\operatorname{Var}(\mu_iU_i)=\mu_i+a\mu_i^2.$$

若$U$为Gamma（形状$1/a$、尺度$a$），边际为负二项NB2，$a\to0$趋于泊松。MASS::glm.nb报告的size参数为$1/a$；与原书以$\theta$表示的方差倍数$a$互为倒数，务必读参数定义。

若$e\sim N(0,\sigma_e^2)$且$\log E(Y\mid e)=\log T+X'\beta+e$，则边际均值$\mu=T\exp(X'\beta+\sigma_e^2/2)$，方差$\mu+(e^{\sigma_e^2}-1)\mu^2$。在方差恒定且随机误差独立于协变量的条件下，只调整边际截距；若方差随$x$改变或有随机斜率，这个“斜率不变”结论一般不再成立。

Gamma混合与对数正态混合可拥有同一均值方差关系，却有不同完整分布和尾部。相同前两阶矩不等于同一似然；前者有闭式概率，后者通常需要数值积分。

```html
<div class="viz" data-viz="11-dispersion" id="viz-11-dispersion"><div class="viz-head"><p class="viz-title">交互11D · 共同尺度与负二项：谁更抑制大均值观测的权重？</p></div><div class="viz-body"><div class="viz-controls"><label>准泊松尺度φ<input max="6" min="1" name="phi" step="0.2" type="range" value="3"/></label><label>NB2参数a<input max="1" min="0" name="alpha" step="0.05" type="range" value="0.3"/></label><label>查看<select name="view"><option value="variance">方差</option><option value="weight">log链接IRLS权重</option></select></label></div><div class="plot"></div><div aria-live="polite" class="viz-readout"></div><p class="viz-note">教学理论比较：泊松蓝色、准泊松橙色、NB2第三色。log链接权重μ²/Var(Y)；NB2参数a不是R的size。</p></div></div>
```

### 11.5.3 多零与模型误设

大量零可能来自较低均值、负二项异质性、遗漏协变量或结构性零；不应一看到零就选择零膨胀模型。ZIP设结构性零概率$q$，其余以泊松均值$\lambda$生成，则$P(Y=0)=q+(1-q)e^{-\lambda}$、$E(Y)=(1-q)\lambda$。两个子模型分别回答结构性零和可发事件者的计数过程。它们的参数不等于总体均值模型的同一组系数；机制解释需要依据，不能直接给每个零贴上已知的“恒零”标签。

原书CHD未调整模型$\widehat\phi=7.446$，调整血压与行为类型后降至1.845，说明均值遗漏可表现为额外变异。不能只放大标准误而不检查均值形式；也不能因调整后仍接近2就忽略剩余失配。

## 11.6 计算：从原书SAS职责到可运行R

原书GENMOD章节说明DIST选择分布、LINK选择链接、CLASS声明因子、OFFSET指定已算好的对数暴露量、以及反应事件方向与参照水平。这里转述其历史示例，SAS未执行；实际分析不要凭默认顺序猜事件方向，应在结果中核对“建模的是哪个事件”、等级顺序与参考组。

[完整R脚本](code/chapter-11.R) · [原书表11.4数据](data/chd-table-11-4.csv) · [CHD复算](data/chapter-11-chd-results.csv) · [尺度与算法检查](data/chapter-11-checks.csv) · [负二项信息矩阵比较](data/chapter-11-nb-information.csv)

~~~r
p <- glm(chd ~ smoke + offset(log(person_years)),
         family=poisson(), data=d)
q <- glm(chd ~ smoke + offset(log(person_years)),
         family=quasipoisson(), data=d)
nb <- MASS::glm.nb(chd ~ smoke + offset(log(person_years)), data=d)
~~~

脚本已在R 4.6.0运行，使用stats与MASS。16行原书汇总表复算结果：

| 模型 | 吸烟斜率 | SE | 说明 |
|---|---:|---:|---|
| 泊松、未调整 | 0.0317543 | 0.0056242 | 与表11.7舍入值一致 |
| 准泊松、未调整 | 0.0317543 | 0.0153470 | 尺度7.44604，系数完全不变 |
| NB2、glm.nb输出 | 0.0262617 | 0.0136451 | size约3.399，$a=0.29424$ |
| NB2、联合观测信息 | 0.0262617 | 0.0141339 | 与原书0.0141一致 |
| 泊松、调整血压与行为 | 0.0273441 | 0.0056142 | 与表11.5舍入值一致 |
| 准泊松、同样调整 | 0.0273441 | 0.0076268 | 尺度1.84547 |

NB2两行拟合系数相同，标准误采用不同信息计算：脚本对$\beta$和log(size)的联合负对数似然求观测Hessian并求逆，区别于glm.nb返回的系数协方差。此处不把两种SE混成一套结果。只复算了Gamma混合的NB2，未运行原书泊松—对数正态积分模型。

附件另提供独立的[二分类教学资料](data/chapter-11-binary-teaching.csv)和[有序教学资料](data/chapter-11-ordinal-teaching.csv)，不是BPD或关节炎原始数据。手写logistic IRLS与glm的系数差通过$10^{-7}$容限检查，6次迭代收敛；polr预测各类别概率非负且和为1，并在脚本注明其减号约定。

## 11.7 技术单元：统一的似然、得分和迭代

### 11.7.1 指数族与矩

采用原书记号（$a$在许多教材写作$b$）：

$$f(y_i;\theta_i,\phi)=\exp\left[\frac{y_i\theta_i-a(\theta_i)}{\phi}+b(y_i,\phi)\right]. \tag{11.3}$$

$\theta$是自然参数，未必等于均值。由密度积分为1，对$\theta$求导可得$E\{Y-a'(\theta)\}=0$；再求导得

$$\mu=a'(\theta),\qquad\operatorname{Var}(Y)=\phi a''(\theta)=\phi v(\mu). \tag{11.4}$$

| 分布 | $\theta$ | $a(\theta)$ | $a'(\theta)$ | $a''(\theta)$ |
|---|---|---|---|---|
| 正态 | $\mu$ | $\theta^2/2$ | $\theta$ | 1 |
| Bernoulli | $\log\{p/(1-p)\}$ | $\log(1+e^\theta)$ | $p$ | $p(1-p)$ |
| 泊松 | $\log\mu$ | $e^\theta$ | $\mu$ | $\mu$ |

这里展示的是适用于这些标准GLM的指数离散族形式，不意味着任何广义的多参数指数族都能无条件改写成同样简单的单均值—尺度形式。

### 11.7.2 得分与信息

独立观测的对数似然为$\ell=\sum_i\{y_i\theta_i-a(\theta_i)\}/\phi+\sum_i b(y_i,\phi)$。链式求导得

$$U(\beta)=\sum_i\frac{\partial\theta_i}{\partial\beta}\frac{y_i-\mu_i}{\phi}.$$

设$\dot\mu_i=d\mu_i/d\eta_i$，因$d\mu/d\theta=v(\mu)$，可以写成

$$U(\beta)=\sum_i X_i\frac{\dot\mu_i}{\phi v(\mu_i)}(y_i-\mu_i).$$

正则链接$\eta=\theta$时$\dot\mu=v(\mu)$，于是

$$U(\beta)=\frac1\phi\sum_iX_i(y_i-\mu_i)=0.$$

这解释了为何正态恒等、logistic与泊松log模型能共享估计框架；它们的$\mu(\beta)$不同，因此并不是使用同一组线性方程直接求解。一般期望信息矩阵为

$$I(\beta)=\sum_iX_iX_i'\frac{\dot\mu_i^2}{\phi v(\mu_i)}.$$

均值正确、独立样本和常规识别/矩条件下，这类无偏估计方程即使方差设错也可给出相合系数；模型式$I^{-1}$却不再是正确方差，需要sandwich。相关重复测量下必须以人而非每行构造相应“肉”部分，第13章展开。

### 11.7.3 Fisher scoring与IRLS

在当前估计处计算工作反应与权重：

$$z_i=\eta_i+\frac{y_i-\mu_i}{\dot\mu_i},\qquad w_i=\frac{\dot\mu_i^2}{\phi v(\mu_i)}.$$

再用加权最小二乘更新$\beta^{new}=(X'WX)^{-1}X'Wz$；有offset时对$z-\mathrm{offset}$回归。循环直到系数和似然稳定。logistic中$w=p(1-p)$（$\phi=1$）；泊松log中$w=\mu$；NB2 log中$w=\mu/(1+a\mu)$，高均值观测的权重增长受到限制。

检查最大迭代次数、系数尺度、预测概率、梯度和满秩。完全或近完全分离时，logistic某些ML系数可能趋向无穷，极大标准误与“已收敛”并不代表可靠推断；应核查稀疏模式并采用适当的替代估计，而非继续解释巨大OR。

### 11.7.4 推断与拟合检验的边界

Wald检验使用系数与协方差，LRT比较同一资料的嵌套完整似然；两者在小样本、边界或分离下可能表现不同。泊松偏差可写为$D=2\sum_i\{y_i\log(y_i/\widehat\mu_i)-(y_i-\widehat\mu_i)\}$（$y=0$项按极限处理），Pearson统计量用方差标准化残差。单个Bernoulli且每种协变量模式样本极少时，不能机械把偏差对照$\chi^2_{N-p}$作普适拟合优度检验。

## 11.8 从本章迁移到纵向分析

本章的BPD是一次二元结局、CHD是分层计数、关节炎示例选单个6月评价；它们用于建立GLM基础。把某人的多次二元状态或发作次数加入后，边际分布仍可能是Bernoulli或计数，但独立似然不再是正确联合似然。下一步需指定目标、处理相关与缺失，不能仅靠换一个分布选项完成。

原书推荐McCullagh与Nelder的GLM框架、Agresti的分类资料方法以及计数回归教材作深入阅读。将原书习题迁移到自己的资料时，分别检查：肿瘤的事件编码与时间窗、发作计数的暴露时间及过离散、精神损伤等级的方向与比例性。没有外部原始数据时，不填造这些习题的拟合数值。

## 自测练习

<div class="exercise"><div class="ex-num">练习11.1 · 三个组成部分</div><p>写出二分类logistic的三个GLM成分。</p><details><summary>展开答案</summary><p>Bernoulli反应；η=Xβ；logit(p)=η。方差p(1−p)，正式Bernoulli尺度固定为1。</p></details></div>
<div class="exercise"><div class="ex-num">练习11.2 · OR与RR</div><p>p₀=0.5、OR=2，求p₁、RR、RD。</p><details><summary>展开答案</summary><p>p₁=2×0.5/(0.5+1)=2/3；RR=4/3；RD=1/6。OR=2不意味着风险翻倍。</p></details></div>
<div class="exercise"><div class="ex-num">练习11.3 · 系数单位</div><p>BPD体重系数−0.4229的单位是100克，增加200克的OR是多少？</p><details><summary>展开答案</summary><p>exp(−0.4229×2)约0.429。它是固定其他协变量条件下的优势比，不是概率差。</p></details></div>
<div class="exercise"><div class="ex-num">练习11.4 · Offset</div><p>两个组率相同，T₀=2、T₁=6，期望计数比和率比是多少？</p><details><summary>展开答案</summary><p>计数比3、率比1。若遗漏log(T)偏移项，可能把暴露差异误认为组别率差异。</p></details></div>
<div class="exercise"><div class="ex-num">练习11.5 · 累计概率</div><p>四级结局的累计概率为0.2、0.5、0.8，求各等级概率。</p><details><summary>展开答案</summary><p>(0.2,0.3,0.3,0.2)。由相邻累计概率相减，最后一类为1−0.8。</p></details></div>
<div class="exercise"><div class="ex-num">练习11.6 · 符号与自由度</div><p>原书加号比例优势模型正治疗系数意味着什么？K=5、p=2时放开全部比例性增加多少参数？</p><details><summary>展开答案</summary><p>正系数提高较低编号类别的累计优势，是否有利取决于编码。增加(5−2)×2=6个参数。</p></details></div>
<div class="exercise"><div class="ex-num">练习11.7 · 尺度与SE</div><p>泊松SE=0.006、估计φ=4，准泊松SE是多少，系数是否改变？</p><details><summary>展开答案</summary><p>同一均值与共同尺度设定下，SE=0.012，系数不变。它不自动提供新的完整计数似然。</p></details></div>
<div class="exercise"><div class="ex-num">练习11.8 · 混合方差</div><p>Y给定U为Poisson(5U)，E(U)=1、Var(U)=0.2，求边际均值与方差。</p><details><summary>展开答案</summary><p>均值5；全方差=5+25×0.2=10。边际并非均值5的普通泊松分布。</p></details></div>
<div class="exercise"><div class="ex-num">练习11.9 · IRLS权重</div><p>log链接下，μ=10，泊松、φ=2准泊松、a=0.3 NB2的权重各是多少？</p><details><summary>展开答案</summary><p>分别为10、5、10/(1+3)=2.5。NB2对大均值观测的相对权重更低。</p></details></div>
<div class="exercise"><div class="ex-num">练习11.10 · 边界反例</div><p>同一患者4次二元结果直接做普通glm并用默认SE，问题在哪里？</p><details><summary>展开答案</summary><p>默认把4行视为独立；正确边际均值不保证默认SE正确。需要以个体处理相关，如第13章GEE；还需检查时变协变量与缺失条件。</p></details></div>

## 英汉术语

| English | 中文与含义 |
|---|---|
| generalized linear model | 广义线性模型 |
| canonical link / natural parameter | 正则链接／自然参数 |
| inverse link | 逆链接函数 |
| odds ratio / risk ratio / rate ratio | 优势比／风险比／率比 |
| offset / exposure | 偏移项／暴露量 |
| cumulative logit | 累计logit |
| proportional odds | 比例优势 |
| adjacent-category / continuation-ratio | 相邻类别／延续比 |
| baseline-category logit | 基线类别logit |
| overdispersion / quasi-likelihood | 过离散／准似然 |
| negative binomial / size | 负二项／形状参数 |
| IRLS / separation | 迭代加权最小二乘／分离 |

## 易错点

- 把log E(Y)写成E(log Y)：二者需要不同模型，零值处理也不同。
- 将任何指数系数都叫风险比：先确认链接及分母；logistic给OR，泊松率模型给率比。
- 自由估计单个Bernoulli的真实离散系数：给定p其方差已确定，重复测量相关属于联合层面。
- 独立拟合多个累计logit再把SE直接拼接：它们来自同一个结局，需联合处理。
- 把Gamma混合与对数正态混合视为相同分布：相同矩不保证相同似然。
- 忽略负二项参数化：原书方差倍数与R的size互为倒数。
- 对准泊松使用普通AIC或未经校正的泊松LRT：准似然没有相同的完整似然基础。
- 默认收敛意味着有限可靠ML：检查分离、梯度、极端概率与矩阵秩。

## 复习验收清单

- [ ] 我能列出GLM三个成分。
- [ ] 我能写出四种基础分布的均值方差。
- [ ] 我能区分成功数、比例和Bernoulli观测。
- [ ] 我能区分参数线性和协变量非线性。
- [ ] 我能解释链接作用于均值。
- [ ] 我能将log OR换算成OR及区间。
- [ ] 我能由基线概率和OR求另一概率。
- [ ] 我能解释交互使OR随协变量改变。
- [ ] 我能说明BPD体重单位和预测概率。
- [ ] 我能设定正确的log暴露offset。
- [ ] 我能区分计数比与率比。
- [ ] 我能解释原书吸烟评分含义。
- [ ] 我能由累计概率得到类别概率。
- [ ] 我能检查比例优势的符号约定。
- [ ] 我能计算非比例模型增加的参数数。
- [ ] 我能区分四种多分类logit。
- [ ] 我能说明相邻等级合并的总体与样本区别。
- [ ] 我能估计Pearson尺度并调整SE。
- [ ] 我能用全方差推导NB2方差。
- [ ] 我能比较Gamma与对数正态混合。
- [ ] 我能解释结构性零与随机零。
- [ ] 我能从指数族得到均值、方差和得分。
- [ ] 我能写出IRLS工作反应与权重。
- [ ] 我能说明似然推断和准似然的差别。
- [ ] 我能运行附件并解释不同信息矩阵的SE。

下一章进入[第12章：边际模型引言与概述](12-marginal-overview.html)，明确总体平均效应与相关结构怎样分别建模。
