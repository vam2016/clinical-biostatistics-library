## 学习目标

本讲对应 Gustafson 的原书23.1—23.4及附录A、B。学习后应能：

1. 从共享风险结构写出完整分层模型与后验。
2. 选择分段基线，说明部分似然路线与生成模型路线的不同。
3. 推导Gamma脆弱性的全条件分布与积分簇似然。
4. 比较Gamma、对数正态和正稳定的条件/边际解释。
5. 区分脆弱性标准差、方差与Kendall秩相关。
6. 在变换参数上正确指定先验并加入Jacobian。
7. 区分预测新簇与已有成员资料的簇，避免验证泄漏。
8. 推导逐簇CPO与LPML，理解其数值稳定性限制。
9. 正确使用DIC的偏差尺度及有效参数。
10. 阅读膀胱癌间隔时间案例，解释条件独立、终止及区间宽度。
11. 说明空间、嵌套、动态、治愈与变换模型的扩展假设。
12. 用直接积分核查附录中的分段构造与对数正态求积。

## 先修与路线

需要[第2章](02-bayesian-cox.html)的先验、后验和MCMC，[第14章](14-bayesian-selection.html)的预测比较，[第22章](22-frailty.html)的共享Y及拉普拉斯变换。分四单元：模型与先验；计算与诊断；病例及模型比较；扩展与两个附录。

**记号补充**：原书用W为脆弱性、φ为基线参数、κ为分布参数，另用τ表示SD(W)。本讲主要沿用这些记号；教学R附件中的 `phi` 专指Gamma方差，不能与原书基线φ混淆。这里的τ也不是上一章的Kendall τ；需要秩相关时写 $\tau_K$。

## 23.1 从共享效应到分层贝叶斯

### 23.1.1 为什么一个小簇也能得到风险预测？

第i簇有m_i条事件时间，观察 $(t_{ij},\delta_{ij},x_{ij})$，δ=1为事件、0为右删失。簇可能是家庭、中心，或有多个事件间隔的患者。标准共享脆弱性假设给定W_i后簇内时间条件独立，簇间W_i独立同分布。

簇的风险乘数并不是完全自由的固定参数，而来自同一个总体分布。小簇信息少，其W后验较接近总体；大簇或事件丰富的簇更由本簇资料决定。这是借用信息与收缩，不是把同一簇的多行当作更多独立簇。

贝叶斯分析把固定效应、基线、异质性及潜在W的未知性放入联合后验。它仍需可识别性和观测机制：先验可以使数值后验有限，但不能凭空创造未观察到的事件依赖证据。

### 23.1.2 写完整模型而不只写一条风险式

$$
h_{ij}(t\mid W_i,x_{ij})=W_i e^{\beta^Tx_{ij}}h_0(t;\phi).\tag{23.1}
$$

完整模型还须给出W分布、参数先验、簇独立结构，以及删失/进入机制为何可忽略。基线已包含截距尺度，通常不再给x加入无约束常数项。若W与x相关，应显式建模 $W\mid x$，不能默认同一混合分布。

略去可分离的删失机制，后验为

$$
p(\beta,\phi,\kappa,W\mid d)\propto
p(\beta,\phi,\kappa)\prod_i p(W_i\mid\kappa)
\prod_j\{W_ie^{\beta^Tx_{ij}}h_0(t_{ij})\}^{\delta_{ij}}
e^{-W_ie^{\beta^Tx_{ij}}H_0(t_{ij})}.
$$

用贝叶斯并不自动处理信息性失访、按家族患病者入选或依赖Y的终末死亡；这些机制若不可忽略，要在模型里另外表示。

## 23.2 基本模型的构造与计算

### 23.2.1 基线：部分似然还是完整分布？

第一条路线对累计基线给定特定弥散Gamma过程先验并积分，使剩余似然呈Cox部分似然形式。由此可作β及随机效应推断，但若要绝对生存或完整预测，还要恢复/指定相应基线后验。不能把任意一个部分似然乘任意先验都称为同一个完整生成模型。

第二条路线明确设定分段常数基线：

$$
h_0(t;\phi)=\sum_{k=1}^r\phi_kI_{[c_{k-1},c_k)}(t),\quad \phi_k>0,\tag{23.2}
$$

$$
H_0(t)=\sum_k\phi_k e_k(t),\qquad
e_k(t)=\max\{0,\min(t,c_k)-c_{k-1}\}.
$$

最后一段可延至∞。这给出合法事件分布，并允许对基线高度、平滑程度及外推作明确先验。切点较多不等于无假设：零事件段、短人时及尾部主要依赖先验；相邻段独立先验与平滑先验也不同。

**教学手算**：切点2、5，率(.1,.2,.05)，t=7时H=.1×2+.2×3+.05×2=.9；W=1、x=0的生存为e⁻·⁹。若W=2，生存变e⁻¹·⁸。不能把三个段的生存概率相加，应把累计风险相加或条件生存相乘。

原书关于“BUGS是仅有通用选择”的话是当时的软件背景，不作为当前事实。本讲用透明的base R计算；没有调用WinBUGS或其他后验引擎。

### 23.2.2 Gamma共轭：哪些参数固定后才成立？

令 $W_i\mid\kappa\sim Gamma(1/\kappa,rate=1/\kappa)$，均值1、方差κ。记

$$
D_i=\sum_j\delta_{ij},\quad
g_i=\sum_je^{\beta^Tx_{ij}}H_0(t_{ij};\phi).\tag{23.3}
$$

固定β、φ、κ后，涉及W_i的核为 $W_i^{D_i+1/\kappa-1}e^{-(g_i+1/\kappa)W_i}$，故

$$
W_i\mid\beta,\phi,\kappa,d\sim
Gamma(1/\kappa+D_i,rate=1/\kappa+g_i).
$$

“全条件为Gamma”不是说把β、φ、κ全部积分之后W_i仍为同一Gamma。完整边际后验是这些Gamma分布的后验混合，额外反映总体参数的不确定性。不同簇在固定总体参数后独立，积分掉这些共同参数后其后验也会相关。

若基线段率给Gamma(a_k,b_k)先验，则固定W、β后，段率全条件为Gamma，其形状加该段事件数、率加加权暴露。β与κ一般仍需Metropolis、切片或其他方法。由此可以构成Gibbs中的条件更新；也可将W解析积分后只抽总体参数，称为折叠计算。

### 23.2.3 分布选择与可解释性

Gamma的边际生存为 $(1+\kappa H_0e^{\beta x})^{-1/\kappa}$，总体HR通常随时间变化，β是给定W的条件logHR。其秩相关为 $\tau_K=\kappa/(\kappa+2)$，而标准差为 $\tau=\sqrt\kappa$。

对数正态 $\log W\sim N(0,\kappa^2)$ 的中位数1、均值e^(κ²/2)，标准差 $\{e^{2\kappa^2}-e^{\kappa^2}\}^{1/2}$。它适合扩展为相关随机截距和随机治疗斜率，但不能默认为均值1；若要均值1需改变对数中心及基线解释。

正稳定的 $L(s)=e^{-s^\kappa}$ 保持边际PH，边际logHR为κβ，$\tau_K=1-\kappa$。对原书印刷478页中边际风险的简写，应由生存函数求导：

$$
S(t\mid x)=e^{-H_0(t)^\kappa e^{\kappa\beta x}},\quad
h(t\mid x)=\kappa H_0(t)^{\kappa-1}h_0(t)e^{\kappa\beta x}.
$$

基线是 $\kappa H_0^{\kappa-1}h_0$，不是简单的 $h_0^\kappa$。此外κ<1时EW无限，不能给它套用Gamma的SD先验。

作者认为固定效应对温和随机效应分布失配有时较稳健，这是经验与特定研究支持的判断，不是所有簇大小、删失和强异质性下的保证。预测新簇、尾部依赖和方差后验通常更应检查分布敏感性。

### 23.2.4 先验尺度改变，含义也改变

设τ=SD(W)=√κ，给τ均匀先验U(0,A)，则

$$
p(\kappa)=\frac{1}{2A\sqrt\kappa},\quad0<\kappa<A^2.
$$

它不是κ上的均匀分布，也不是 $\tau_K$ 上均匀。若对logκ作随机游走，目标密度还须乘κ的Jacobian；漏掉它就换了先验。近零处κ密度高不等于先验有“无异质性”的正概率点质量；连续先验下 $P(\kappa=0)=0$，要比较严格无脆弱性需另设模型或混合点质量。

在Gamma与中位数1的对数正态之间匹配相同SD，仍未匹配均值和整个尾部。原书用SD统一先验是一个可理解的比较尺度，但不是两个家族完全同信息。所谓“很弥散”的β或log率正态先验也可能产生极端风险预测；应看先验预测而不只看参数标准差。

```html
<div class="viz" id="c23-prior" data-viz><div class="viz-head"><p class="viz-title">交互23.1 · 在标准差上均匀，不是在方差上均匀</p><p class="viz-sub">教学先验τ~U(0,A)，κ=τ²；画CDF避免零附近密度发散造成视觉误解。</p></div><div class="viz-body"><div class="viz-controls"><div class="ctl"><label for="c23-A">SD上限 A <output id="c23-A-out"></output></label><input id="c23-A" type="range" min="0.5" max="2.5" step="0.1" value="1.5"></div></div><div id="c23-prior-plot"></div><div class="viz-readout" id="c23-prior-readout"></div></div></div>
```

### 23.2.5 原书膀胱癌例：间隔时间不是独立患者

85名有正随访患者，另有零时刻删失者不贡献该连续时间似然。手术切除后反复监测肿瘤，T_i1是到首次复发的时间，T_i2等为复发间隔；190条记录、112次复发，38人用噻替派。基线肿瘤数和大小为协变量；肿瘤数8实际上包含“至少8”的顶端编码，数值线性处理是模型假设。

簇大小1—5的人数为39、19、7、8、12；大多数最后一条是未再复发的删失间隔。7人最后一次复发后无更多观察，不应人为补造一个正长度的无事件间隔。共享模型假设给定W后各间隔分布按指定形式独立，并假设终止机制可忽略；这不同于总时间条件Poisson模型。

作者固定五段切点2.5、4.5、6.5、12.5月，对log段率与β给SD1000的正态先验，SD(W)给U(0,1.5)。原书报告两链、各预热2000、之后20000步、隔次保留。它是历史分析配置；抽稀本身不能保证收敛。

| 原书模型 | 治疗β后验均值及95%等尾可信区间 | SD(W)后验均值及区间 |
|---|---|---|
| 无脆弱性 | −.35 [−.76,.04] | 固定0 |
| 对数正态 | −.37 [−.84,.08] | .41 [.03,1.14] |
| Gamma | −.37 [−.84,.08] | .35 [.02,.80] |

有脆弱性的β区间约宽15%，点估计近似。作者据此强调簇内相关不可随意省去；不能反过来宣称每份资料都会恰宽15%。这里应称贝叶斯可信区间，原表使用“confidence”措辞不改变其后验等尾定义。

### 23.2.6 模型比较先确定预测单位

如果目标是新家庭或新患者的整个事件簇，必须先积分W：

$$
L_i(\theta)=c_iE_\kappa\{W^{D_i}e^{-g_iW}\},\quad
\log c_i=\sum_j\delta_{ij}\{\beta^Tx_{ij}+\log h_0(t_{ij})\}.\tag{23.4}
$$

留一条记录但保留同簇其他记录是在预测已有簇的新成员/间隔，难度不同。把已见过整个簇后估计出的W带入该簇的测试结果，是信息泄漏。

逐簇CPO定义为 $f(d_i\mid d_{-i})$。由后验比恒等式得到

$$
CPO_i=\left[E_{\theta\mid d}\{L_i(\theta)^{-1}\}\right]^{-1},\qquad
LPML=\sum_i\log CPO_i.\tag{23.5}
$$

可以用全数据MCMC估计，但倒数似然常由少数很小L_i主导；对数运算防溢出并不消除尾部方差。需检查分块波动、重要权重，困难时真正留一簇重拟合或采用合适稳定化验证方法。这里不把普通harmonic近似说成精确留一验证。

LPML不是边际似然。后者按顺序分解为先验预测首簇加逐步增加训练量的预测，LPML则每次用n−1簇。比较差Δ时，$e^{\Delta/n}$是实现资料处预测密度几何平均比，并非事件风险比或准确率提升。

```html
<div class="viz" id="c23-lpml" data-viz><div class="viz-head"><p class="viz-title">交互23.2 · LPML差的大小取决于簇数</p><p class="viz-sub">教学换算exp(Δ/n)；原书85簇的Gamma与对数正态差为3，对应约3.6%的密度比。</p></div><div class="viz-body"><div class="viz-controls"><div class="ctl"><label for="c23-n">独立簇数 n <output id="c23-n-out"></output></label><input id="c23-n" type="range" min="20" max="300" step="1" value="85"></div><div class="ctl"><label for="c23-delta">LPML差 Δ <output id="c23-delta-out"></output></label><input id="c23-delta" type="range" min="-10" max="10" step="0.1" value="3"></div></div><div id="c23-lpml-plot"></div><div class="viz-readout" id="c23-lpml-readout"></div></div></div>
```

### 23.2.7 DIC的尺度辨析

采用偏差 $D(\theta)=-2\sum_i\log L_i(\theta)$，常用定义为

$$
p_D=\bar D-D(\bar\theta),\qquad
DIC=\bar D+p_D=D(\bar\theta)+2p_D.
$$

原书印刷482页在已定义−2logL后又把p_D写成差的两倍，存在倍数不一致；本讲采用上式并明确尺度。用对数似然而非偏差定义复杂度时需整体一致地换算，不能混用。

还要确定D是条件于W还是积分W后的簇似然；两者预测层次和有效参数不同。后验均值点受参数化影响，p_D异常大或负值时应检查多峰、偏斜、识别、计算及定义。原书报告无脆弱性8参数模型却得p_D约30，因而更重视CPO；不能把其异常值直接当作普遍证明DIC无效，也不能忽略前述公式疑义。

## 23.3 扩展：每多一个模块，多一组假设

空间脆弱性允许相邻区域的logW更相近，可用适当相关先验；它不等于区域成员都独立，也不能靠光滑地图识别个体因果风险。嵌套脆弱性可区分“同人不同牙”和“同牙多次修复”，需要两个层级都有足够信息。

重复事件与依赖终止可通过共享或相关随机效应联合描述；面板计数需要次数/检查区间的观测似然。时间变化W(t)可用自回归或其他随机过程，已不同于本讲固定W的Gamma共轭，需要处理轨迹及其识别。

模型还可与PH—PO变换、AFT随机效应、治愈概率相结合。应分清随机效应究竟作用于风险、对数时间位置还是优势；名称相近不代表条件HR解释仍成立。治愈平台、弱易感性和随访不足常难分辨，先验敏感性尤为必要。

原书“近期”指2001年后至成书前的研究综述。阅读它是在了解方法发展路径，不将其逐条作为当前最新结论。

## 23.4 实践中的后验验收

至少检查多链是否覆盖相同区域、轨迹是否混合、相关参数的有效样本量、蒙特卡洛误差、后验预测及先验敏感性。链彼此接近不保证识别良好；很窄的后验也可能来自过强先验。方差接近零时尤其要检查是否仅由参数边界或先验截断造成。

对新簇预测，应积分总体参数及新W；对已有资料的簇，应对其W后验积分。若预测条件是“已经活到s”，还需将存活信息纳入W后验，不能直接用初始分布。

```html
<div class="viz" id="c23-predict" data-viz><div class="viz-head"><p class="viz-title">交互23.3 · 新簇与已观察簇，使用不同的潜在风险分布</p><p class="viz-sub">本讲Gamma教学模型的1000个均匀抽取后验样本；蓝为新簇，橙为已有总暴露E、事件D的簇，均预测z=0新成员的未来。</p></div><div class="viz-body"><div class="viz-controls"><div class="ctl"><label for="c23-D">已有簇事件数 D <output id="c23-D-out"></output></label><input id="c23-D" type="range" min="0" max="5" step="1" value="1"></div><div class="ctl"><label for="c23-E">既往总人时 E <output id="c23-E-out"></output></label><input id="c23-E" type="range" min="1" max="40" step="1" value="10"></div></div><div id="c23-predict-plot"></div><div class="viz-readout" id="c23-predict-readout"></div></div></div>
```

对固定λ、κ，后验率为a+λE、形状a+D，其中a=1/κ；新成员未来w年存活为 $\{(a+\lambda E)/(a+\lambda E+\lambda w)\}^{a+D}$。新簇则为 $(1+\kappa\lambda w)^{-1/\kappa}$。两者最后都要在总体参数后验中平均。图中D、E是独立教学条件，不对应某一原书患者，也未将尚未观察到的未来信息用于估计W。

## 附录A：分段风险为何可写成指数暴露？

每段生成独立 $Z_k\sim Exp\{W\phi_ke^{\beta x}\}$，段宽Δ_k。若Z1>Δ1，表示通过第一段未发生事件，进入第二段再用其Z2；首次满足Z_a<Δ_a时，T=c_(a−1)+Z_a。

事件在第a段的观测：前段均贡献 $e^{-W\phi_ke^{\beta x}\Delta_k}$；本段贡献事件率乘已暴露部分的生存；后段未进入，没有暴露，贡献1。删失则本段只有生存贡献。把后段写成“零时刻右删失”是编码技巧，不代表真实新增了患者。

由此可将每条时间展开为“段人时+本段是否事件”。若使用Poisson似然或零技巧，必须保留等价的参数相关核，注意参数化、常数及是否足以计算绝对边际量。不能把展开行的数量当独立抽样量。

## 附录B：Gamma闭式与对数正态求积

Gamma积分为

$$
\log L_i=\log c_i+\log\Gamma(a+D_i)-\log\Gamma(a)
+a\log a-(a+D_i)\log(a+g_i),\quad a=1/\kappa.
$$

对数正态则 $L_i=c_iE_Z\exp\{D_i\kappa Z-g_ie^{\kappa Z}\}$，Z标准正态。可直接用稳定的一维求积；不一定要使用原书的重新配方。

若配方，令 $r(z)=\exp[-g_i\{e^{\kappa z}-1-\kappa z-\kappa^2z^2/2\}]$，$\nu^2=(1+g_i\kappa^2)^{-1}$、$\mu=\nu^2\kappa(D_i-g_i)$，则

$$
L_i=c_i\nu\exp\{\mu^2/(2\nu^2)-g_i\}
E_{Z^*\sim N(\mu,\nu^2)}r(Z^*).
$$

原书印刷485页的余项符号、μ表达式及正态标准化因子有疑义；上式由展开指数和配方直接得到，保留ν是因为方差改变后正态密度的归一化不同。教学D=2、g=3、κ=.7时，直接积分与此式均为.03724304（c_i=1）。不要以错误余项制造一个数值上发散的“求积算法”。

## 独立教学案例与R附件

[完整代码](code/chapter-23.R)、[数值结果](code/chapter-23-results.txt)、[120人教学资料](data/ch23-teaching-pairs.csv)、[模型比较](data/ch23-model-comparison.csv)、[Gamma后验样本](data/ch23-gamma-posterior.csv)。60簇各2人，条件指数λ=.12、β=−.5、Gamma方差.5；独立删失并在12年截止，共68例事件。不是原书膀胱癌再分析。

先验为λ~Gamma(2,rate10)、β~N(0,1.5²)、SD(W)~半正态(1)。解析积分W后，用base R四条Metropolis链，各20000步、前4000步预热并只在预热适应提议尺度，之后保留16000步。变换λ和方差时包含Jacobian。使用相同λ、β先验另拟合无脆弱性模型。

| 本讲模型 | β均值与95%等尾区间 | 方差κ均值与区间 | LPML近似 |
|---|---|---|---:|
| 无脆弱性 | −.555100 [−1.041316,−.077310] | 固定0 | −234.4709 |
| Gamma | −.555637 [−1.141475,.032440] | 1.131791 [.436364,2.073654] | −227.6017 |

Gamma的SD后验均值1.045504，**不等于**方差后验均值开根号。最大经典split Rhat约1.0007，最小基于初始正序列ACF的ESS约5818；这不是现代秩标准化Rhat/尾部ESS。CPO采用普通倒数似然均值，四链分块LPML的Gamma范围约[−227.705,−227.551]；仍不构成尾部稳定性证明，未做真正逐簇留一重拟合。DIC按前述统一偏差尺度计算，结果见附件。

```html
<div class="viz" id="c23-trace" data-viz><div class="viz-head"><p class="viz-title">交互23.4 · 后验链需要看混合，也要看有效信息</p><p class="viz-sub">教学拟合四链各前400个预热后样本；仅为局部轨迹，完整后验与诊断见R附件。</p></div><div class="viz-body"><div class="viz-controls"><div class="ctl"><label for="c23-param">参数</label><select id="c23-param"><option value="beta">条件β</option><option value="lambda">条件基线λ</option><option value="phi">Gamma方差κ</option></select></div></div><div id="c23-trace-plot"></div><div class="viz-readout" id="c23-trace-readout"></div></div></div>
```

R4.6.0；未运行WinBUGS、半参数Gamma过程、对数正态MCMC、空间/动态脆弱性及原书病例。附录B的一维积分已实际核对。更多模型不等于更充分证据，模型复杂度、识别和验证仍需同步评估。

## 练习：先作答，再展开

```html
<div class="exercise"><div class="ex-num">练习23.1 · 全条件与边际</div><p>κ=.5，D=2，g=3时W的全条件是什么？若κ未知，还能称W边际后验就是此分布吗？</p><details><summary>展开答案</summary><div><p>Gamma形状4、率5，均值.8。固定κ及基线、β后才成立；总体参数未知时应在其后验上混合这些Gamma，边际后验不必仍是单个Gamma。</p></div></details></div>
<div class="exercise"><div class="ex-num">练习23.2 · 先验变换</div><p>SD~U(0,1.5)时，P(方差≤.25)是多少？若方差均匀于(0,2.25)呢？</p><details><summary>展开答案</summary><div><p>前者P(SD≤.5)=1/3；后者为.25/2.25=1/9。两种先验不同。连续先验都未给严格零方差正的点质量；对log方差更新还需Jacobian。</p></div></details></div>
<div class="exercise"><div class="ex-num">练习23.3 · 后验函数</div><p>为什么SD的后验均值不等于方差后验均值的平方根？</p><details><summary>展开答案</summary><div><p>先对每个后验样本取平方根再平均，E√κ通常不等于√Eκ；由凹性前者不大于后者。可信区间端点在单调变换下可直接变换，但均值不行。</p></div></details></div>
<div class="exercise"><div class="ex-num">练习23.4 · 新簇验证</div><p>留一条复发记录、保留同患者其余记录，与留一患者是否相同？</p><details><summary>展开答案</summary><div><p>不同。前者可借已有患者资料更新W，预测已知簇的新间隔；后者必须从总体W分布积分，检验新患者预测。不能将全资料W估计带入留出患者的测试。</p></div></details></div>
<div class="exercise"><div class="ex-num">练习23.5 · LPML换算</div><p>85簇两个模型LPML差3，如何解释？</p><details><summary>展开答案</summary><div><p>exp(3/85)=1.0359，是已实现簇资料处预测密度的几何平均比约1.036；不是生存概率提高3.6%、分类准确率提高3.6%，也不是Bayes因子。</p></div></details></div>
<div class="exercise"><div class="ex-num">练习23.6 · DIC尺度</div><p>Dbar=100、D(后验均值)=94时，按D=−2logL求pD与DIC。</p><details><summary>展开答案</summary><div><p>pD=6，DIC=106，等价于94+2×6。若把pD写成12再用94+2pD，会改变复杂度罚项。还需明确用的是积分簇似然还是条件于W的似然。</p></div></details></div>
<div class="exercise"><div class="ex-num">练习23.7 · 分段编码</div><p>切点2、5，7时事件，各段暴露和事件是什么？零时删失后段可否算额外样本？</p><details><summary>展开答案</summary><div><p>暴露(2,3,2)，事件(0,0,1)。若更后有段则暴露0、事件0，贡献1；那是模型编码，不是新独立患者。完整似然的总事件仍为1。</p></div></details></div>
<div class="exercise"><div class="ex-num">练习23.8 · 计算与识别</div><p>四条链轨迹相似，能否宣布异质性已被数据识别？还需什么？</p><details><summary>展开答案</summary><div><p>不能。需检查ESS/蒙特卡洛误差、先验敏感性、参数相关/多峰、簇与事件信息、观测机制及后验预测。先验使后验适定，不等于从一条边际曲线中识别了真实潜在依赖。</p></div></details></div>
```

## 英汉术语

| English | 中文与本章含义 |
|---|---|
| borrowing of strength | 借用信息：通过共同总体分布形成收缩 |
| full conditional | 全条件分布：固定其他未知量后的条件后验 |
| collapsed sampling | 折叠抽样：先积分潜变量再抽总体参数 |
| frailty SD | 脆弱性标准差，与方差及秩相关不同 |
| posterior predictive | 后验预测：对参数与适当潜变量分布积分 |
| leave-one-cluster-out | 留一簇：整簇不进入训练，用于预测新簇 |
| conditional predictive ordinate | 条件预测纵坐标CPO |
| log pseudomarginal likelihood | 对数伪边际似然LPML |
| deviance information criterion | 偏差信息准则DIC，须固定偏差与潜变量层次 |
| Jacobian | 变量变换的密度修正因子 |
| gap time | 间隔时间：从上次事件重新计时 |
| Gauss–Hermite quadrature | Gauss–Hermite求积：针对正态权重的积分 |

## 易错点

- 将“条件共轭”理解成全部未知量积分后仍是一个Gamma。
- 将SD、方差与Kendall相关使用同一个τ却不区分。
- 在log方差上更新时漏Jacobian，或把连续先验下的零点概率当模型概率。
- 匹配SD便认为Gamma与对数正态先验完全等价。
- 将新簇预测与保留同簇资料的留一记录预测混为同一验证。
- 把LPML差当准确率提升，或把LPML当边际似然。
- 在D=−2logL下将p_D又多乘2；混淆条件和积分DIC。
- 用抽稀或短轨迹代替收敛、有效样本量与预测检查。
- 将潜变量展开后的行数当作独立患者数。

## 复习验收

- [ ] 能写出共享模型与删失条件。
- [ ] 能说明借用信息与独立簇数。
- [ ] 能区分条件和边际效应。
- [ ] 能构造分段累计基线。
- [ ] 能比较部分似然与完整生成路线。
- [ ] 能推导Gamma全条件。
- [ ] 能解释折叠积分。
- [ ] 能区分方差与SD。
- [ ] 能区分SD与Kendall相关。
- [ ] 能计算先验Jacobian。
- [ ] 能解释零方差的连续概率。
- [ ] 能正确求正稳定边际风险。
- [ ] 能说明对数正态中心化。
- [ ] 能判断间隔时间的条件独立假设。
- [ ] 能读出原书病例人数和事件数。
- [ ] 能区分新簇与已有簇预测。
- [ ] 能推导逐簇CPO。
- [ ] 能解释普通harmonic估计风险。
- [ ] 能换算LPML密度比。
- [ ] 能统一DIC尺度与预测层次。
- [ ] 能解释空间嵌套动态模块的新增假设。
- [ ] 能核查附录A和B。
- [ ] 能完成八题并限定推断范围。

## 来源与后续

原书第23章 *Bayesian Analysis of Frailty Models*，Paul Gustafson；印刷475—488页，PDF文件479—492页；[中英对照原章](../../books/Handbook%20of%20Survival%20Analysis/中文译本/chapter35.html)。已通读正文及两个附录，核心分层式、表23.1、LPML/DIC和求积公式已回查PDF。公式辨析由生存求导、密度变换与配方给出；所有独立模拟、交互和练习是教学补充。

接着学习[第24章Copula模型](24-copula.html)，直接指定边际生存后再刻画依赖。
