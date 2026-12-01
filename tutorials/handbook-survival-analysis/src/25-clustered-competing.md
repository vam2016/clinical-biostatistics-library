## 学习目标

本讲按 Diao 与 Zeng 的原书25.1—25.7展开。学习后应能：

1. 区分个体内潜在竞争时间与簇内不同成员的可观察结局。
2. 写出边际原因别风险、次分布风险与CIF。
3. 定义二元原因别风险和联合CIF，并说明各自风险条件。
4. 构造联合风险集和双事件计数，说明删失的联合独立要求。
5. 用反例识别错误的二维生存指数公式。
6. 区分局部交叉风险比、区域汇总、累计风险比和联合CIF比。
7. 比较条件Fine–Gray、边际Fine–Gray和混合模型。
8. 为中心相关、删失权重与预测不确定性设计簇推断。
9. 检查各原因CIF的概率相容性和条件/边际解释。
10. 阅读骨髓移植病例，限定亚分布风险比、P值及异质性结论。
11. 用教学模拟贯通回归、联合风险与固定时点方差。

## 先修与路线

需要[第8章](08-competing-risks.html)的竞争风险，[第22章](22-frailty.html)的共享风险，[第24章](24-copula.html)的联合分布。分四单元：目标与二元估计；关联量；回归；案例及验证。

**短补充**：一个中心有多位患者，每人可能先发生GvHD、先复发/死亡，或删失。中心内患者结局可相关；但同一个人的“如果没有死亡会何时GvHD”并未被观察到。这是两种不同的不可忽略结构。

## 25.1 两个问题不能只解决其中一个

普通生存方法若把竞争原因简单当独立删失，再把1−KM称为实际目标原因发生率，会高估该风险。另一方面，即使用了正确竞争风险方法，把同中心所有人当独立进行推断，也可能低估不确定性。

因此需同时明确竞争原因和簇单位。簇可为中心、家庭、双眼所属患者等，n是独立簇数，簇i有m_i名成员。成员有 $(X_{ij},\Delta_{ij}\epsilon_{ij},Z_{ij})$，X=min(T,C)，Δ=1说明观察到首个事件，ε是其原因；Δ=0时原因未观察。

本章关联目标主要针对两名成员各自的首事件与原因，不要求假设同一个人的各潜在原因时间独立。给首事件资料随意加一个潜在时间Copula，不会自动识别其未观察的个体内相关。

## 25.2 一维与二维目标量

### 25.2.1 原因别风险与CIF

$$
\lambda_{k,C}(t\mid Z)=\lim_{h\downarrow0}
\frac{P(t\le T<t+h,\epsilon=k\mid T\ge t,Z)}h,
$$

$$
F_k(t\mid Z)=P(T\le t,\epsilon=k\mid Z),\quad
F_k(t)=\int_0^tS(u-)d\Lambda_{k,C}(u),
$$

$$
S(t)=\exp\{-\sum_k\Lambda_{k,C}(t)\}
$$

最后一式为连续风险情形。原因别风险针对此刻仍无任何事件者；CIF是实际存在其他原因时，到t已发生原因k的概率。单条原因别风险不足以计算其CIF，必须知道其他出口如何消耗风险集。

次分布风险记作 $\tilde\lambda_k(t)=F'_k(t)/\{1-F_k(t)\}$，与CIF有一对一关系。其形式风险集保留已发生其他原因者，是为描述总体CIF而构造的数学集合，不是仍有生物机会发生首个目标事件的人群。

### 25.2.2 两名成员的联合CIF

对同簇两名成员，

$$
F_{kl}(s,t)=P(T_1\le s,\epsilon_1=k,T_2\le t,\epsilon_2=l).
$$

它是“成员1已发生k、成员2已发生l”的联合概率，可以从适当联合观测中识别。不是同一人同时有两个首事件。

令 $S(s,t)=P(T_1>s,T_2>t)$，定义

$$
\lambda_{kl}(s,t)=\frac{f_{kl}(s,t)}{S(s,t)},\qquad
\Lambda_{kl}(s,t)=\int_0^s\int_0^t\lambda_{kl}(u,v)dudv,
$$

$$
F_{kl}(s,t)=\int_0^s\int_0^tS(u-,v-)d\Lambda_{kl}(u,v).
$$

λ_kl的单位是“两种时间单位的乘积之倒数”。它在两名成员均活过各自坐标的风险条件下描述双事件密度；不是把两条边际原因别风险随便相乘。

### 25.2.3 联合目标也有概率约束

设A为成员1到s发生k，B为成员2到t发生l，边际为F1k、F2l，则

$$
\max(F_{1k}+F_{2l}-1,0)\le F_{kl}\le\min(F_{1k},F_{2l}).
$$

不同(k,l)的联合CIF还需与总体二元分布相容。不能给每个原因组合独立拟合一个漂亮曲面，就默认整套多项结局已构成合法概率分布。

## 25.3 二元CSH与CIF的估计

### 25.3.1 风险集是一个二维区域

对第i对，$Y_i(s,t)=I(X_{i1}\ge s,X_{i2}\ge t)$。双事件计数增量 $dN_{i,kl}(s,t)$只在**同一对**的两个相应原因事件都被观察时出现。经验NA型增量为

$$
d\hat\Lambda_{kl}(s,t)=\frac{\sum_i dN_{i,kl}(s,t)}{\sum_iY_i(s,t)}.
$$

不能把成员1的一个病例与另一个家庭成员2的病例组合成同簇双事件；也不能用 $Y_1(s)Y_2(t)$ 的总体边际人数乘积代替同对联合风险数。

此表达的无偏比例关系需要足够的可忽略联合删失及支持条件。只保证每个人的T独立于自身C，未必排除C1依赖另一个人的T2。对联合目标应明确删失向量与结局向量给定协变量后的关系；有信息性中心退出时需更完整处理。

### 25.3.2 原书二维生存公式的辨析

原书印刷514页给出 $\hat S=\exp\{-\sum_{kl}\hat\Lambda_{kl}\}$ 的写法。它不能由本章的双重风险定义一般推出。

**教学独立反例**：两名成员总体事件率都为q=.13，且相互独立。则 $S(s,t)=e^{-q(s+t)}$；双重总风险为q²，累计双重风险是q²st。把后者直接负指数化会得到 $e^{-q^2st}$。s=t=5时分别为.272532与.655406；更明显的是t=0时，错误式恒为1，真实S(s,0)=e⁻ᑫˢ。

因此一维“总累计风险负指数”不能原样搬到二维。用 $\int\int\hat S\,d\hat\Lambda_{kl}$ 时，需要独立合法的二元生存估计及其边际边界；原书所引非参数理论也要按原论文的完整结构读取。本讲不将上述疑义公式用于生成数值。

### 25.3.3 固定时域的IPCW教学替代

作为教学补充，若联合删失生存 $G_{12}(u,v\mid Z)=P(C_1\ge u,C_2\ge v\mid Z)$ 正确且为正，删失向量给定Z独立于结局向量，可直接估计

$$
\hat F_{kl}(s,t)=\frac1n\sum_i
\frac{I(X_{i1}\le s,\Delta_{i1}\epsilon_{i1}=k,
X_{i2}\le t,\Delta_{i2}\epsilon_{i2}=l)}
{\hat G_{12}(X_{i1},X_{i2}\mid Z_i)}.
$$

每个双事件在其实际发生时点加权，而非统一除以G(s,t)。联合C不是独立时，G12也不能简单拆成G1G2。真实估计G及其误差需一并进入推断；本讲小实验采用已知教学删失机制，不冒充完全一般的非参数二元算法。

## 25.4 关联分析：先说明在哪个层面相关

### 25.4.1 局部原因别交叉风险比

在两人均处于指定风险状态时，另定义只有一坐标发生事件的速率λ_k0、λ_0l，则

$$
\xi(s,t;k,l)=\frac{\lambda_{kl}(s,t)}{\lambda_{k0}(s,t)\lambda_{0l}(s,t)}.
$$

它等价于原书的原因别交叉风险比θ_CS。独立成员使整条ξ=1；大于1描述相应局部正关系。不能把这个量叫作治疗HR，也不能由某个区域ξ=1推出所有原因与所有时间都独立。

给定一名成员在某时刻发生特定原因事件，会更新关于共享因素的认识，故另一人的局部风险可改变；这一关系可来自共同潜在因素，不等于前者事件导致后者事件。

### 25.4.2 区域汇总依赖于问题与可观察范围

可以在预先指定Ω内假设ξ为常数，用双事件计数、单坐标事件计数、联合风险人数构造加权估计方程。若不恒定，所得常数是由Ω、权重及相应风险结构决定的汇总目标。

Ω应由年龄区间、临床窗口及足够联合风险人数决定，不能搜寻最大关联区域再当作预设检验。某种逆联合风险权重会强调晚期稀疏区域，可能增加不稳定性。分母接近0时比值和Wald近似都可能失效，不能只报告一个巨大点估计。

家族超过两名成员时可在可交换或明确亲属类型结构下组合成员对；同一家族内多个成员对相关，需要家族层面的U统计量/影响函数或家族bootstrap，不能把全部成员对当独立样本。

### 25.4.3 累计风险比与CIF比并非同一个依赖量

原书还定义

$$
\phi(s,t;k,l)=\frac{\Lambda_{kl}(s,t)}{\Lambda_1^{(k)}(s)\Lambda_2^{(l)}(t)},\qquad
\psi(s,t;k,l)=\frac{F_{kl}(s,t)}{F_1^{(k)}(s)F_2^{(l)}(t)}.
$$

ψ表示联合原因发生概率相对于边际乘积的倍数；φ则基于累计原因别风险。CIF还受其他原因影响，两个比值不必同时为1，更不应与局部ξ混为一谈。固定时点的交叉优势比又是二项事件表的优势比，不等于ψ或ξ。

**共享Gamma教学过程**：所有人的两种条件风险为Yλ1、Yλ2，λ1=.08、λ2=.05；同簇Y均值1、方差v。记q=λ1+λ2、p=λ1/q、L(x)=(1+vx)⁻¹ᐟᵛ，则

$$
F_1(t)=p\{1-L(qt)\},\quad
F_{11}(s,t)=p^2\{1-L(qs)-L(qt)+L(q(s+t))\}.
$$

局部ξ=1+v恒定，但累计比值会变。v=.5、t=5时，F1=.264863、F11=.086386，ψ=1.231410、φ=1.175287、ξ=1.5；t=10时三依赖量约1.135199、1.008718、1.5。不是彼此矛盾，而是条件、累计与竞争选择不同。

```html
<div class="viz" id="c25-joint" data-viz><div class="viz-head"><p class="viz-title">交互25.1 · 竞争原因改变实际联合发生风险</p><p class="viz-sub">教学共享Gamma；λ1=.08，蓝为同簇两人均已发生原因1，橙虚线为边际CIF乘积。方差改变时边际也变化。</p></div><div class="viz-body"><div class="viz-controls"><div class="ctl"><label for="c25-v">共享方差 v <output id="c25-v-out"></output></label><input id="c25-v" type="range" min="0" max="2" step="0.1" value="0.5"></div><div class="ctl"><label for="c25-lambda2">竞争原因率 λ2 <output id="c25-lambda2-out"></output></label><input id="c25-lambda2" type="range" min="0.01" max="0.2" step="0.01" value="0.05"></div></div><div id="c25-joint-plot"></div><div class="viz-readout" id="c25-joint-readout"></div></div></div>
```

```html
<div class="viz" id="c25-association" data-viz><div class="viz-head"><p class="viz-title">交互25.2 · 三种依赖量并排看</p><p class="viz-sub">同一共享Gamma过程；蓝为CIF比ψ、橙为累计原因别风险比φ、绿为局部交叉风险比ξ。</p></div><div class="viz-body"><div class="viz-controls"><div class="ctl"><label for="c25-assoc-v">共享方差 v <output id="c25-assoc-v-out"></output></label><input id="c25-assoc-v" type="range" min="0" max="2" step="0.1" value="0.5"></div></div><div id="c25-association-plot"></div><div class="viz-readout" id="c25-association-readout"></div></div></div>
```

## 25.5 回归：不同模型回答不同问题

### 25.5.1 Fine–Gray风险集与权重

对目标原因1，设

$$
\tilde\lambda_1(t\mid Z)=\tilde\lambda_{10}(t)e^{\beta^TZ},\quad
F_1(t\mid Z)=1-\exp\{-\tilde\Lambda_{10}(t)e^{\beta^TZ}\}.
$$

事件来自实际观察到的原因1；风险分母还包括发生竞争事件者。常见权重形式为

$$
w_i(t)=I\{X_i\ge t\ \text{或已观察到竞争事件}\}
\frac{\hat G(t)}{\hat G(X_i\wedge t)}.
$$

尚在随访者权重为1，已观察竞争事件者继续以相对删失生存权重贡献分母，真正失访者不直接当作未来无事件。原书部分权重分母把X写成Y，应按观察时间X解释；不能把风险指示0/1塞入删失生存的时间参数。

次分布HR不是当前真正无事件者的临床瞬时风险比，也不是固定时点风险比。它为CIF关系服务；实际报告可同时给指定时点CIF、风险差及相应不确定性。

```html
<div class="viz" id="c25-riskset" data-viz><div class="viz-head"><p class="viz-title">交互25.3 · 已发生竞争事件者为什么仍出现在分母？</p><p class="viz-sub">四人教学资料：原因1@2、原因2@3、删失@4、原因1@6；已知删失生存G(t)=exp(−γt)。</p></div><div class="viz-body"><div class="viz-controls"><div class="ctl"><label for="c25-time">查看时间 t <output id="c25-time-out"></output></label><input id="c25-time" type="range" min="2" max="6" step="0.5" value="6"></div><div class="ctl"><label for="c25-gamma">删失率 γ <output id="c25-gamma-out"></output></label><input id="c25-gamma" type="range" min="0" max="0.2" step="0.02" value="0.1"></div></div><div id="c25-riskset-plot"></div><div class="viz-readout" id="c25-riskset-readout"></div></div></div>
```

### 25.5.2 条件模型：随机效应作用于次分布风险

可设 $\tilde\lambda_{1,ij}(t\mid Z,u_i)=\tilde\lambda_{10}(t)e^{\beta^TZ+u_i}$，u_i~N(0,θ)。均值0的是**对数随机效应u**；正脆弱性eᵘ的均值不是0，而为e^(θ/2)。

积分u后，边际CIF及回归形式通常依赖随机效应分布；条件β不再等于总体Fine–Gray β。可用数值积分、惩罚/拉普拉斯近似等特定方法，不能在任意加权Cox中加随机项就宣称已经完成正确的所有权重与方差推断。

无中心效应θ=0在方差边界。原书某一模型下使用50:50零点/χ²₁混合的LR极限，需依其正则与识别条件；不能把这个规则无条件推广到所有随机竞争风险模型。

### 25.5.3 边际模型：保留总体CIF解释

工作独立Fine–Gray可估计指定边际结构，再用以中心为独立单位的方差修正刻画簇内相关。合适方法还应考虑同中心删失相关、删失分布估计和基线/预测误差。

夹心不会修正错误的CIF链接、比例次分布风险、条件删失假设或遗漏协变量；它调整的是正确/工作目标周围的抽样变异。若主要报告预测CIF，可按整中心重抽样，重新计算删失权重并拟合模型。中心数很少时，常规大样本夹心并不因每中心很多人就变可靠。

### 25.5.4 混合模型：先选原因，再选该原因的时间

可将原因概率写成多项logit：

$$
P(\epsilon=l\mid Z)=\pi_l(Z)=
\frac{e^{\beta_l^TZ}}{\sum_ke^{\beta_k^TZ}},
$$

并给定最终原因l后，为其事件时间建立条件模型及随机效应。原书印刷518页分子漏了exp；若照写β_l^TZ，概率可为负且不归一。还需选参考类/参数约束以识别多项logit。

此时 $F_l(t\mid Z)=\pi_l(Z)F(t\mid\epsilon=l,Z)$，给定最终原因的时间风险并不是原因别风险CSH。删失者原因未知，必须在其可能原因上求和；不能仅在有事件者中回归最终原因，再忽略删失选择。

分布可进一步用灵活混合或Dirichlet过程，但并非省去了假设；原因归属、潜在时间和随机效应结构仍需足够信息。多个原因分别拟合任意CIF也要检查总和≤1，尤其随机效应与极端协变量下的全域相容性。

### 25.5.5 直接CIF与相关结构分开建模

原书还介绍允许时变/常效应的CIF均值回归、伪值/GEE，以及先指定边际CIF、再用单独依赖参数解释簇相关的模型。这可避免依赖分布改变边际效应含义，思想与前章Copula相通。

但应明确链接：logit、cloglog、加法结构中的expβ未必全是次分布HR。固定时点二项交叉优势比、随机效应方差、局部交叉风险比各有自己的量纲和解释，不能仅因都用于“关联”就互换。

## 25.6 原书骨髓移植例与教学计算

### 25.6.1 原书结果如何报告

原书400例来自153中心，各中心1—10人；194例GvHD、74例在无GvHD时死亡/复发、132例删失。女供男配型缺失17例后分析383例，其中71例女供男、206例用外周血。400人的事件计数不能未经核对当成383人分析集的事件计数。

表25.1（印刷520页、PDF文件524页）：边际Fine–Gray女供男β=.289、SE=.148、expβ=1.346、P=.050；外周血β=−.225、SE=.138、P=.104。另一模型相应女供男β=.361、SE=.170、expβ=1.435、P=.034；外周血β=−.192、SE=.142。

P=.050与.034不是一项明确的“一个有效、一个无效”分界；系数尺度与模型条件应先比清。中心方差估计.407、SE=.447，对数交叉优势比.334、SE=.313，精度有限；未检出相关不证明中心差异不存在。供受者配型的预测关联也不能直接称作随机治疗因果效应。

### 25.6.2 120中心的独立教学回归

[完整R代码](code/chapter-25.R)、[运行结果](code/chapter-25-results.txt)、[480人教学资料](data/ch25-clustered-data.csv)、[199次整簇bootstrap](data/ch25-cluster-bootstrap.csv)。模拟120中心、各4人，共享Gamma方差.5，条件原因别风险为 $.08e^{.4Z}Y$、$.05e^{-.3Z}Y$；随机独立删失并在10年截止。

本次观察原因1为203例、原因2为107例、删失170例。原因1的簇稳健Cox β=.405674，SE=.137166；Fine–Gray工作β=.476669，中心夹心SE=.143855。生成机制没有假设边际比例次分布风险，因此FG是明确的工作拟合，不将其β与条件原因别真β=.4当作同目标比较。

Fine–Gray展开3199行；重抽120个中心199次，每次重新编号复制的中心和患者，重估删失权重及FG。β百分位区间[.225897,.762274]；5年预测CIF为Z=0时.247194，Z=1时.367044，其bootstrap区间分别[.196148,.295733]和[.310552,.427756]。

```r
# event为因子，首水平censor，其余为各首事件原因
fg <- finegray(Surv(time,event) ~ z + center + id,
               data=d, etype="cause1", id=id)
fit <- coxph(Surv(fgstart,fgstop,fgstatus) ~ z,
             weights=fgwt, data=fg, cluster=center)
# 预测：1-exp{-H0(t)*exp(beta*z)}；bootstrap须重新构造fg
```

实际R4.6.0、survival3.8.6。[finegray官方说明](https://stat.ethz.ch/R-manual/R-devel/library/survival/html/finegray.html)用于核对因子编码、人工延伸、权重及cluster使用；带延迟进入或内部时变指标时不能无条件照搬本基线协变量示例。未运行crrSC/mets、随机次分布风险模型或原书383人再拟合。

### 25.6.3 联合CIF与簇大小的补充案例

另一个独立4000对模拟不含Z，采用同一共享Gamma、两原因率(.08,.05)，独立删失率.03。固定5年F11的已知G12-IPCW估计.084149，解析真值.086386；199次整对bootstrap区间[.076052,.094736]。这是教学机制下的可观察联合目标，不使用每个人未发生原因的潜在时间作估计。

固定时点无删失二项指标 $A_{ij}=I(T_{ij}\le t,\epsilon_{ij}=1)$，若每簇m人可交换，成员间相关ρ，则总体均值方差相对同样总人数独立样本的倍数为 $1+(m-1)\rho$。在该教学机制中 $\rho=(F_{11}-F_1^2)/\{F_1(1-F_1)\}$。它是这一特定比例估计的精确方差关系，**不是所有Cox/FG系数的通用样本量公式**。

```html
<div class="viz" id="c25-clusters" data-viz><div class="viz-head"><p class="viz-title">交互25.4 · 同样总人数，独立簇数为何重要？</p><p class="viz-sub">教学5年原因1二项指标；共享Gamma方差.5、率(.08,.05)，固定120个等大独立簇，无删失。</p></div><div class="viz-body"><div class="viz-controls"><div class="ctl"><label for="c25-m">每簇成员数 m <output id="c25-m-out"></output></label><input id="c25-m" type="range" min="1" max="10" step="1" value="4"></div></div><div id="c25-clusters-plot"></div><div class="viz-readout" id="c25-clusters-readout"></div></div></div>
```

## 25.7 从方法选择到分析验收

先确定目标是原因别速率、实际CIF、成员联合CIF，还是固定时点关联。再选择条件或边际结构，并说明共享单位、独立簇数、原因定义、观测范围、删失及缺失处理。最后同时检查边际与联合预测、比例假设、稀疏中心和小分母。

复杂家族结构、信息性簇大小、中心退出、竞争原因误分类和未知原因会带来额外问题。原书的未来研究讨论是成书时的范围展望；本讲不将某个历史方法清单当作当前完整软件能力。

## 练习：先作答，再展开

```html
<div class="exercise"><div class="ex-num">练习25.1 · 两种相关</div><p>一个人只观察到死亡，另一人同中心发生GvHD。是否能由此观察该死亡者的潜在GvHD时间？</p><details><summary>展开答案</summary><div><p>不能。可观察的是两成员各自首事件及其原因的联合结构；死亡者未发生的潜在GvHD时间仍未观测。同簇信息不自动解决个体内潜在原因相关的识别。</p></div></details></div>
<div class="exercise"><div class="ex-num">练习25.2 · 二维反例</div><p>独立成员总体率q=.13，s=t=5，求真实联合存活与错误exp(−q²st)。</p><details><summary>展开答案</summary><div><p>分别exp(−1.3)=.272532和exp(−.4225)=.655406。错误式还在t=0恒为1，违反S(s,0)=S1(s)边界。应使用合法二元生存，不能套一维公式。</p></div></details></div>
<div class="exercise"><div class="ex-num">练习25.3 · 三种关联</div><p>共享Gamma方差.5时局部ξ=1.5，5年ψ=1.231、累计φ=1.175。是否至少有两个算错？</p><details><summary>展开答案</summary><div><p>没有。ξ给定两人风险条件的局部密度关系，φ累计原因别风险，ψ实际原因CIF比；竞争选择与积分方式不同。需分别报告目标和时间，不应强求数值一致。</p></div></details></div>
<div class="exercise"><div class="ex-num">练习25.4 · Fine–Gray风险集</div><p>4人例t=6时，原因2在3发生者权重多少？删失4者能留到6吗？</p><details><summary>展开答案</summary><div><p>已观察竞争者权重G(6)/G(3)=exp(−3γ)，γ=.1时.740818；真正删失4者不在直接风险集合。目标事件2时发生者已退出，6时事件者仍在事前风险集。</p></div></details></div>
<div class="exercise"><div class="ex-num">练习25.5 · 多项logit</div><p>若βlZ为负，原书漏exp的原因概率分子会怎样？应如何改？</p><details><summary>展开答案</summary><div><p>可能得到负概率，且总和不为1。正确为exp(βlZ)/Σkexp(βkZ)，并需参考类/识别约束。给定最终原因的时间模型也不同于CSH。</p></div></details></div>
<div class="exercise"><div class="ex-num">练习25.6 · 簇抽样</div><p>120中心每中心4人做bootstrap，抽到同一中心两次如何处理？</p><details><summary>展开答案</summary><div><p>两次均保留完整4人内部结构，但作为两个重抽样簇重新编号患者及中心；每次重估删失和FG。不能只重抽480行，也不能让复制中心仍共用一个id被软件当作原单簇。</p></div></details></div>
<div class="exercise"><div class="ex-num">练习25.7 · 联合IPCW</div><p>为何估计F11(5,5)不能把所有双事件统一除以G12(5,5)？</p><details><summary>展开答案</summary><div><p>双事件在各自实际时间(u,v)被观察的概率为G12(u,v)，不是固定终点G12(5,5)。统一除终点概率通常错权。联合删失非独立时也不能随意将G12拆成边际乘积。</p></div></details></div>
<div class="exercise"><div class="ex-num">练习25.8 · 结果解释</div><p>女供男β=.289、SE=.148、P=.050，中心方差P不显著。给出合格结论。</p><details><summary>展开答案</summary><div><p>在明确边际次分布模型及分析集下，女供男与较高GvHD累积发生有关，expβ约1.346；应给时点CIF/区间并保留不确定性和非因果解释。中心差异未被精确检出，不等于证明零相关；P阈值不替代效应大小和模型判断。</p></div></details></div>
```

## 英汉术语

| English | 中文与含义 |
|---|---|
| clustered competing risks | 聚类竞争风险：成员各有首事件竞争，成员间又相关 |
| cause-specific hazard | 原因别风险CSH，条件于尚无任何事件 |
| subdistribution hazard | 次分布风险，联系目标CIF的形式风险 |
| bivariate CIF | 二元CIF，不同成员原因组合的联合发生概率 |
| joint risk set | 联合风险集，两成员均满足各坐标风险条件 |
| cause-specific cross-hazard ratio | 原因别交叉风险比，局部依赖量 |
| cross-odds ratio | 交叉优势比，须说明对应固定事件与链接 |
| marginal / conditional approach | 边际 / 条件途径，β解释不同 |
| mixture model | 混合模型，原因归属与给定原因时间分别建模 |
| cluster bootstrap | 簇自助法，整簇抽取并保留内部结构 |
| informative cluster size | 信息性簇大小，成员数与风险有关 |
| donor–recipient gender match | 供者—受者性别配型 |

## 易错点

- 把不同成员的联合CIF误作同一个人的两个首事件。
- 用目标原因1−KM替代实际存在竞争原因的CIF。
- 把双重累计风险直接取负指数作为二元生存。
- 对二元目标只声明每人与自身删失独立，却忽略跨成员信息性退出。
- 将局部ξ、累计φ、CIF比ψ、二项交叉优势比和治疗HR互换。
- 保留竞争事件者时不给正确权重，或把权重分母的时间错成风险指示。
- 将高斯u均值0说成正乘数eᵘ均值0。
- 不论回归链接都把expβ叫次分布HR。
- 仅修正回归SE却忽略权重估计与CIF预测误差。
- 将未显著的中心方差认定为零，或把383人分析结果混用400人事件口径。

## 复习验收

- [ ] 能区分个体内潜在原因和成员间联合结局。
- [ ] 能写出观察资料编码。
- [ ] 能定义原因别风险。
- [ ] 能由全部原因计算CIF。
- [ ] 能解释次分布风险集合。
- [ ] 能定义二元CIF及概率界。
- [ ] 能定义双重原因别风险。
- [ ] 能构造同对联合风险人数。
- [ ] 能说明联合删失条件。
- [ ] 能用边界反驳错误指数式。
- [ ] 能构造固定时域IPCW。
- [ ] 能说明局部交叉风险比的条件。
- [ ] 能比较区域汇总的目标。
- [ ] 能区分三种依赖比。
- [ ] 能正确处理Fine–Gray竞争事件权重。
- [ ] 能区分随机u与e的u次方。
- [ ] 能比较条件和边际β。
- [ ] 能正确写多项logit。
- [ ] 能检查多原因CIF相容性。
- [ ] 能整簇重估权重与结局模型。
- [ ] 能限定固定时点方差关系。
- [ ] 能核对原书400和383人口径。
- [ ] 能完成八题并说明未执行部分。

## 来源与后续

原书第25章 *Clustered Competing Risks*，Guoqing Diao、Donglin Zeng；印刷511—522页，PDF文件515—526页；[中英对照原章](../../books/Handbook%20of%20Survival%20Analysis/中文译本/chapter37.html)。已通读中英内容，核心定义、关联式、Fine–Gray/混合式及表25.1已回查PDF；二维指数式、多项logit分子和权重下标的疑义按边界条件与代数辨析。IPCW替代示例、解析共享模型、模拟和练习为教学补充。

接着学习[第26章联合模型](26-joint-models.html)：将有误差的纵向标志物与事件过程一起建模。
