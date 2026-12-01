## 学习目标

本讲按原书14.1–14.5组织，区分概率证据、预测评价与搜索算法。学习后应能：

1. 为候选生存模型写出完整观察似然、参数先验与模型先验。
2. 从边际似然推导后验模型概率和贝叶斯因子，识别正规化常数的重要性。
3. 解释参数先验、模型先验、模型空间与多重性的作用。
4. 比较AIC、BIC、DIC各自的目标、复杂度定义及近似条件。
5. 正确构造右删失数据的CPO、LPML，区别伪贝叶斯因子与贝叶斯因子。
6. 解释重复实验预测密度和L损失，包括删失补全与尺度的限制。
7. 写出连续spike-and-slab先验及其包含指示的条件分布。
8. 区分SSVS、伪先验增广和可逆跳跃三条处理模型空间的路径。
9. 核对RJMCMC的维数匹配、正反提议和Jacobian。
10. 用精确共轭案例检验计算，解释模型平均、搜索诊断与剩余不确定性。

## 先修与本章路线

需要[第2章](02-bayesian-cox.html)的先验、后验与积分，[第9章](09-bayesian-competing.html)的后验预测和计算诊断，以及[第13章](13-model-selection.html)的选择乐观与验证。本章不假定“贝叶斯”可以免除删失识别、模型检查或预测验证。

**短补充**：模型参数概率与模型概率是两层不同问题。已知使用M1时某系数的后验区间，不是M1本身正确的概率；“M1后验概率最高”也只是所列候选、所设先验和观察机制中的相对结论。

## 14.1 模型空间必须包括哪些规定？

原书中的模型选择既包含变量子集，也包含Weibull与对数正态、PH与比例优势、有无脆弱性，甚至中位生存是否超过阈值的限制模型。记候选集合为$\mathcal M$，每个模型$m$拥有参数$\theta_m\in\Theta_m$。

一个完整贝叶斯比较至少指定：

- **观察分布** $p(y\mid\theta_m,m)$：观察到的是事件时间还是删失集合，给定哪些协变量。
- **参数先验** $\pi_m(\theta_m)$：包括基线、脆弱性、潜在类别和超参数的必要规定。
- **模型先验** $p(m)$：非负且对所有候选求和为1；若只做准则比较，不一定使用此层。

### 生存似然与共同观察资料

独立右删失、删失过程可忽略且其因素在模型间共同的条件下，$y_i=(u_i,\delta_i,x_i)$对结局模型的贡献为

$$
L_i(\theta_m)=f_m(u_i\mid x_i,\theta_m)^{\delta_i}
S_m(u_i\mid x_i,\theta_m)^{1-\delta_i}.
$$

事件者贡献密度，删失者贡献“超过该时刻”的概率。若比较信息性删失模型，就需把观察过程纳入，不能一律丢掉删失因素。左截断还需给定进入风险集的生存条件；区间删失则贡献相应区间概率。

参数估计常说“似然只差一个常数无妨”，但模型比较必须谨慎：**对参数为常数、对模型却不同的因子不能随意删除**。统一测量单位、事件编码、分析样本和观察分布后才可比较边际量。仅把Cox部分似然与Weibull完整时间似然积分后相除，通常不是两个相同观察资料分布的贝叶斯因子；需给出基线先验和完整构造，或明确另一个部分/条件证据目标。

原书引言误指“26.1节”，对应这里的14.1；这类交叉引用不表示另有必读缺章。

## 14.2 后验模型概率与贝叶斯因子

### 从参数积分到模型概率

模型$m$的先验预测密度（常称边际似然）为

$$
p(y\mid m)=\int_{\Theta_m}p(y\mid\theta_m,m)\pi_m(\theta_m)\,d\theta_m.\tag{14.2}
$$

积分不是把最优拟合值直接代入；它对先验允许的所有参数按质量平均。一个复杂模型即使能达到更高似然，若其大部分先验区域都不能解释观察资料，平均值仍可能较低。这是复杂度权衡的直觉，并不意味着任何先验都给出合理的自动惩罚。

贝叶斯公式给出

$$
p(m\mid y)=\frac{p(y\mid m)p(m)}{\sum_{r\in\mathcal M}p(y\mid r)p(r)}.\tag{14.1}
$$

为避免浮点下溢，计算时在对数尺度求 $a_m=\log p(y\mid m)+\log p(m)$，再用 $e^{a_m-a_{\max}}/\sum_r e^{a_r-a_{\max}}$ 归一化。

### 后验赔率等于证据乘先验赔率

对于M1和M0，

$$
\frac{p(M_1\mid y)}{p(M_0\mid y)}
=\underbrace{\frac{p(y\mid M_1)}{p(y\mid M_0)}}_{\mathrm{BF}_{10}}
\frac{p(M_1)}{p(M_0)}.\tag{14.3}
$$

BF不含**模型**先验赔率，但包含各模型的**参数**先验。BF10=10表示数据把M1对M0的赔率乘10，不表示M1有90%、95%或99%概率；只有给定先验赔率和候选集合后才能换算。两模型先验各半时，后验为10/11；若先验M1=.01，则后验约.0917。

```html
<div class="viz" id="c14-odds" data-viz><div class="viz-head"><p class="viz-title">交互14.1 · 同一个BF，不同的后验判断</p><p class="viz-sub">代数教学：仅有M0、M1，曲线给出不同BF下后验M1概率；滑块指定先验M1。蓝BF=.1、橙BF=1、绿BF=10。</p></div><div class="viz-body"><div class="viz-controls"><div class="ctl"><label for="c14-prior">先验P(M1) <output id="c14-prior-out">0.50</output></label><input id="c14-prior" type="range" min="0.01" max="0.99" step="0.01" value="0.5"></div></div><div id="c14-odds-plot"></div><div class="viz-readout" id="c14-odds-readout" aria-live="polite"></div></div></div>
```

多模型时，任意两项的BF仍为其边际量之比；把M1与“其余全部”比较，则后者是按相应先验权重混合的复合模型，结果依赖这组内部权重。新增候选会改变后验概率的分母，不能把“当前候选中最高”解释为模型绝对正确。

### 正规先验、敏感性与计算

若$\pi(\theta)=c\widetilde\pi(\theta)$是非正规先验，$c$任意，即使模型内后验正规，边际量也会乘上$c$。不同维数模型的任意常数通常不能约掉，所以普通BF未必有定义。共同干扰参数在严格兼容构造下可能处理，但不能据此推广为“所有非正规先验都能直接比较”。

很宽的正规先验也不是无影响的中性选择；它可能把大量质量放到不合理的事件时间或HR。应考察先验预测、临床单位、参数尺度及敏感性。对固定候选做比较，还要认识真机制可能不在集合中。

积分可用解析法、数值积分或适当的Monte Carlo方法；MCMC已收敛不代表边际似然估计稳定。普通调和均值估计可能被极少数低似然抽样支配，应检查尾部和方法误差，而不能只输出一个BF。本章小例采用精确公式并以独立积分及跨模型抽样核对。

## 14.3 基于准则的模型比较

模型后验回答“在给定候选与先验下，相对支持多少”；预测准则回答“按特定损失、对哪类新观察预测得如何”。这两者不必排名一致。准则最小或最大者也不是自动通过整体模型检验。

### 14.3.1 信息准则：同一名称下先统一定义

| 准则 | 典型形式 | 方向与重点 |
|---|---|---|
| AIC | $-2\ell(\widehat\theta)+2k$ | 越小越好，目标与预测对数损失近似有关 |
| BIC | $-2\ell(\widehat\theta)+k\log n_{\rm eff}$ | 越小越好，在规定渐近结构下近似证据 |
| DIC | $D(\overline\theta)+2p_D$ | 越小越好，以后验适应程度计复杂度 |
| LPML | $\sum_i\log\mathrm{CPO}_i$ | 越大越好，观察单位的留一预测 |
| L损失 | 预测方差和预测偏差平方的组合 | 越小越好，依损失、尺度及重复实验定义 |

AIC是式14.4，BIC是式14.5；半参数、随机效应、混合或强收缩模型中的$k$可能难以计数。不能简单把所有潜在变量个数加起来，也不能为方便而只数几个固定效应。

### 14.3.1.1 BIC与BF近似

在固定维数、内部可识别参数、足够信息、合适正规先验及Laplace近似等条件下，

$$
\log\mathrm{BF}_{10}\approx\frac{\mathrm{BIC}_0-\mathrm{BIC}_1}{2}.
$$

注意差的方向：M1的BIC更小，BF10才倾向大于1。原书式14.6表达一种渐近关系；不能把它当成任意样本下指数比值的高精度恒等式。信息准则同名不保证不同软件使用相同似然或有效样本量。

原书讨论删失指数模型与Cox部分似然中以事件数替代总人数的BIC推导。这是特定模型和信息近似的结论，不是说删失者对似然没有贡献：删失者的累计暴露时间进入$S(u)$，会影响参数估计。混合治愈、边界脆弱性方差、未知类别数或维数增长时，常规BIC近似更需单独论证。

### 14.3.1.2 DIC：偏差单位不能漏掉2

采用与原始DIC文献一致的尺度：

$$
D(\theta)=-2\log p(y\mid\theta)+C(y),\quad
\overline D=E\{D(\theta)\mid y\},\quad
p_D=\overline D-D(\overline\theta).
$$

于是

$$
\mathrm{DIC}=D(\overline\theta)+2p_D
=2\overline D-D(\overline\theta)=\overline D+p_D.\tag{14.7}
$$

$C(y)$是对当前比较模型共同的项，可统一取0。**PDF核对**：原书印刷第289页写$D=-\log L$，漏掉2；这样$p_D$在正则弱先验近似中约为参数数的一半，而不是正文声称的参数数。因此本讲统一用$-2\log L$，并明确这项尺度修正。[Spiegelhalter等原始论文](https://doi.org/10.1111/1467-9868.00353)给出相应定义。

计算步骤是：每次后验抽样评价$D$求平均；再求参数后验均值，在该均值处评价一次$D$。**不能把“先平均偏差”替换为“平均参数处偏差”**。局部正态、弱先验和固定参数模型中$p_D$约为参数数；强先验可能降低它。非凹似然、混合分布和不合适后验均值处可能出现负$p_D$，不是一个可以一律截0的程序小错误。

DIC依赖参数化及层次“焦点”：条件于患者脆弱性预测同一患者，与积分掉脆弱性预测新患者是不同任务。不同模型若一个条件似然、一个边际似然，DIC数值不宜直接比较。原书引述空间模型、潜在治愈类别和缺失协变量病例，是说明应用范围；不是这些模型已通过外部预测验证的证据。

## 14.3.2 预测准则：先定义“新观察”

### 14.3.2.1 CPO与LPML

给定除第$i$个观察外的资料$y_{-i}$，

$$
\mathrm{CPO}_i=p(y_i\mid y_{-i})
=\int p(y_i\mid\theta)\pi(\theta\mid y_{-i})d\theta,\tag{14.9}
$$

$$
\mathrm{LPML}=\sum_{i=1}^n\log\mathrm{CPO}_i.\tag{14.8}
$$

对独立患者、相同可忽略删失设定，生存CPO应评价**实际观察到的资料**：

$$
\mathrm{CPO}_i=
\begin{cases}
E_{-i}\{f(u_i\mid\theta)\},&\delta_i=1,\\
E_{-i}\{S(u_i\mid\theta)\},&\delta_i=0.
\end{cases}
$$

删失者不能用事件密度$f(u_i)$，也不能先把其真实死亡时间填成$u_i$再评价。若要预测同一中心新患者、完全新中心、重复事件个体或纵向整段轨迹，应以对应单位留出并对潜在效应作相应积分；逐行留一可能泄漏同一患者的信息。

CPO同时含密度值与概率值，密度值不必≤1，且受时间单位影响。比较须对相同资料、单位、删失观察和预测单位进行；不能跨不同样本或用“LPML为负”判断模型一定错误。

### 计算恒等式与稳定性

在适当正规后验和可积条件下，

$$
\mathrm{CPO}_i^{-1}
=E_{\theta\mid y}\left\{\frac1{p(y_i\mid\theta)}\right\},\qquad
\mathrm{CPO}_i=\frac{p(y)}{p(y_{-i})}.
$$

第一式便于用全资料MCMC近似，却可能因极小似然值而不稳定；第二式在共轭小例中可精确核对。应查看单个CPO及不同模型的逐例logCPO差，识别哪位患者驱动总分。若依赖簇层级，则应重定义联合留簇贡献，而非机械使用独立行的乘积。

原书把 $\exp(\mathrm{LPML}_1-\mathrm{LPML}_0)$ 称作**伪贝叶斯因子**。它来自一系列不同训练集上的留一预测之积，通常不是同一个联合数据分布的边际量之比，不能直接当作BF去更新模型赔率。某些非正规先验下只要每个留一后验合适，CPO仍可定义；这不修复普通边际似然的任意常数问题。

留一并非预测校准的全部；某些尾部很关键的患者可能对预测分数影响很大，且小LPML差需要结合逐例变异和计算误差解读。

### 14.3.2.2 重复实验预测与L度量

设$Z$是假想重复当前设计得到的未来资料，后验预测为

$$
p(z\mid y)=\int p(z\mid\theta)\pi(\theta\mid y)d\theta.\tag{14.10}
$$

与CPO不同，它用全部当前资料拟合，再考察一个复制实验。原书介绍基于KL、欧氏距离和密度纵坐标的K、L、M准则，并重点展开L。原始平方损失为

$$
L^2=E\{(Z-y)^\top(Z-y)\mid y\}
=\sum_i\operatorname{Var}(Z_i\mid y)+\sum_i\{E(Z_i\mid y)-y_i\}^2.\tag{14.11}
$$

推导只用 $E(Z_i-y_i)^2=\operatorname{Var}Z_i+(EZ_i-y_i)^2$；欧氏范数没有交叉乘积，因此该分解本身不需要各$Z_i$独立，但它们的预测分布仍需联合模型正确规定。第一部分惩罚过于分散的预测，第二部分衡量预测均值对当前观察的偏离。

推广为 $L_\nu^2=\sum_i\operatorname{Var}Z_i+\nu\sum_i(EZ_i-y_i)^2$ 后，$\nu$代表决策损失的权衡。它不能在看过排名后任意改到自己喜欢的模型获胜，再把结果称作预设评价。

**教学手算**：两项完整响应$y=(1,3)$，模型A的预测均值$(1,3)$、方差各4；模型B均值$(1.5,2.5)$、方差各1。$\nu=1$时A损失8，B为2+.5=2.5，故精确贴合均值并非自动获胜；$\nu$变化会改变权衡。

### 删失数据中的预测补全

原书以$y_D$表示精确时间和删失集合，以$y^*$表示限制在集合内的潜在完整时间；其思想是对完整资料损失作预测平均：

$$
L^2(y_D)=E_{y^*\mid y_D}\{L^2(y_{pc})\}.
$$

给定参数时，右删失者的补全密度必须为

$$
p(t^*\mid T>u,\theta)
=\frac{f(t^*\mid\theta)I(t^*>u)}{S(u\mid\theta)}.
$$

不能从无条件事件时间直接抽样，也不能把删失下界当真值。若先抽$\theta\mid y_D$再抽截断$T^*$，保留两层不确定性；若损失内还定义了基于补全资料的再拟合，也须明确遵循该定义，不能把几种不同后验混在一个公式中。

对数时间和原时间的平方损失是不同预测任务。长尾、治愈概率导致时间矩不存在时，L度量可能不有限；即使生存概率完全合法，也不保证均值/方差损失可用。可考虑明确截断的时间目标或其他有限损失。本讲不声称已实现原书删失L度量，其计算需要单独规定复制设计、变换、补全及校准方式。

## 14.4 模型太多时，如何搜索？

$p$个二元包含指示对应至多$2^p$模型；$p=20$已有1,048,576个。原书“约20个以内可枚举”是当时的经验规模，实际可行性取决于单次拟合、结构约束和算力，不是固定的软件上限。模型空间也可强制保留临床项、主效应层次或分组变量，因此不一定是任意子集。

搜索算法负责近似目标分布或准则最优值，本身不决定那个目标是否适合问题。两条链都未访问重要模式，也可能看起来平稳；收敛检查应包括模型占据、变量包含、跨模式移动、参数和预测。

### 14.4.1 SSVS：在固定维数里切换先验成分

原书先用正态线性回归说明结构。连续spike-and-slab先验为

$$
\beta_j\mid\gamma_j\sim
(1-\gamma_j)N(0,\tau_j^2)+\gamma_jN(0,s_j^2),\quad
s_j=c_j\tau_j,\quad P(\gamma_j=1)=\rho_j.\tag{14.12}
$$

$\tau_j$小，$s_j$较大。$\gamma_j=0$表示强烈收缩到零附近，**不等于$\beta_j$精确为0**；这与含点质量$\delta_0$的先验不同。不同变量应在可比较尺度上设先验，不能让计量单位决定入选概率。

在独立成分先验及相应条件化下，

$$
P(\gamma_j=1\mid\beta_j,\ldots)
=\frac{\rho_j\phi(\beta_j;0,s_j^2)}
{\rho_j\phi(\beta_j;0,s_j^2)+(1-\rho_j)\phi(\beta_j;0,\tau_j^2)}.
$$

因此

$$
\operatorname{logit}P(\gamma_j=1\mid\beta_j,\ldots)
=\operatorname{logit}\rho_j+\log(\tau_j/s_j)
+\frac{\beta_j^2}{2}(\tau_j^{-2}-s_j^{-2}).
$$

两个正态密度的正规化常数带来$\log(\tau/s)$；若漏掉它，零附近的包含概率会完全错误。这里条件概率不显式含$y$，因为$y$已通过当前$\beta$传递信息；这不表示最终包含概率与数据无关。若先验方差还与$\sigma^2$或其他层共享，条件式要相应保留它们。

```html
<div class="viz" id="c14-ssvs" data-viz><div class="viz-head"><p class="viz-title">交互14.2 · 零附近是“删除”还是“强收缩”？</p><p class="viz-sub">教学单次条件分布：spike标准差.10，slab标准差1；横轴为当前β，蓝线为给定β后的slab概率。它不是对完整数据积分后的PIP。</p></div><div class="viz-body"><div class="viz-controls"><div class="ctl"><label for="c14-inclusion">先验包含概率 ρ <output id="c14-inclusion-out">0.20</output></label><input id="c14-inclusion" type="range" min="0.05" max="0.8" step="0.05" value="0.2"></div></div><div id="c14-ssvs-plot"></div><div class="viz-readout" id="c14-ssvs-readout" aria-live="polite"></div></div></div>
```

SSVS依次更新参数、方差和包含指示。正态线性模型有许多闭式条件；Cox等生存模型通常还要处理基线、删失、非共轭或潜在效应，不能直接把线性回归的Gibbs程序套上去。

### 伪先验：给暂未启用的参数留一个位置

Carlin–Chib思路把各模型参数一起放在增广空间。当前活跃模型的参数按真实后验更新，其他参数按合适的**正规伪先验**更新；再比较模型指示。在构造正确、归一化并按目标更新时，积分掉不活跃参数后应恢复所需模型后验；伪先验主要影响移动效率，而不应改变所声称的目标概率。

伪先验与模型中真实参数先验不是同一层。极不相容的伪先验可能让链卡住；使用数据选择伪先验的计算策略也需说明，不能把它当作对真实先验敏感性无需检查的理由。

### 生存模型例：先积分基线，再更新变量

原书转述Lee–Mallick模型，以 $W_i=X_i^\top\beta+\epsilon_i$、$\epsilon_i\sim N(0,\sigma^2)$ 扩展PH，对累计基线风险放Gamma过程先验，再将基线解析边际化。抽样需更新$W$、$\gamma$、$\beta_\gamma$及$\sigma^2$；这不是只对Cox部分似然给一个普通正态先验。

**原书印刷第293页的抽样式需要谨慎**：模型指示的下标、乘积到$n$还是$p$、条件正态均值中的$\sigma^{-2}$、以及积分参数后产生的维数因子并未一致保留。为避免把排字式当成可执行算法，下面只用该页写明的正态层独立推导，不声称复现其完整Gamma过程生存分析。

令$X_\gamma$有$q$列、满列秩，明确采用

$$
W\mid\beta_\gamma,\sigma^2,\gamma\sim N(X_\gamma\beta_\gamma,\sigma^2I),\quad
\beta_\gamma\mid\sigma^2,\gamma\sim
N\{0,c\sigma^2(X_\gamma^\top X_\gamma)^{-1}\}.
$$

完成平方得

$$
V_\gamma=\sigma^2\frac{c}{1+c}(X_\gamma^\top X_\gamma)^{-1},\quad
E(\beta_\gamma\mid W,\sigma^2,\gamma)
=\frac{V_\gamma X_\gamma^\top W}{\sigma^2}.
$$

如果把均值误写成$V_\gamma X_\gamma^\top W$，会多乘$\sigma^2$。把$\beta_\gamma$积分掉后，

$$
p(\gamma\mid W,\sigma^2)\propto
(1+c)^{-q/2}\exp\{-S_\gamma/(2\sigma^2)\}
\prod_{j=1}^p\rho_j^{\gamma_j}(1-\rho_j)^{1-\gamma_j},
$$

$$
S_\gamma=W^\top W-\frac{c}{1+c}
W^\top X_\gamma(X_\gamma^\top X_\gamma)^{-1}X_\gamma^\top W.
$$

维数因子$(1+c)^{-q/2}$来自正态积分，不能当共同常数删去。若再取$\sigma^2\sim\mathrm{IG}(a_0,b_0/2)$，其中IG密度正比于$v^{-a_0-1}e^{-b_0/(2v)}$：条件于$\beta$时，shape为$a_0+(n+q)/2$，scale为$\{b_0+\|W-X_\gamma\beta\|^2+\beta^\top X_\gamma^\top X_\gamma\beta/c\}/2$；积分$\beta$后的条件则是shape $a_0+n/2$、scale $(b_0+S_\gamma)/2$。

两种方差条件属于**不同条件化层次**，不能把折叠的$\gamma$更新与未折叠方差式随意拼成一个不明目标的循环。实际部分折叠抽样还需合理更新次序。模型编码在本讲统一$\gamma_j=1$为包含；不要沿用原文“指示$\beta=0$”却同时抽取非零系数的歧义。

### 14.4.2 RJMCMC：跨维数的Metropolis–Hastings

记状态$x=(m,\theta_m)$，目标为$p(m,\theta_m\mid y)$。细致平衡要求正反方向的稳态概率流相等，即原书式14.13。普通MH接受率为

$$
\alpha(x,x')=\min\left\{1,
\frac{\pi(x')q(x\mid x')}{\pi(x)q(x'\mid x)}\right\}.\tag{14.14}
$$

不同维数的参数不能直接用普通密度比“跳过去”。先选新模型$m'$，概率$j(m'\mid m)$，再生成辅助量$u$，通过可逆映射

$$
(\theta_{m'},u')=g_{m,m'}(\theta_m,u),\quad
\dim\theta_m+\dim u=\dim\theta_{m'}+\dim u'
$$

匹配维数。接受率为

$$
\alpha=\min\left\{1,
\frac{p(y\mid\theta_{m'},m')\pi_{m'}(\theta_{m'})p(m')}
{p(y\mid\theta_m,m)\pi_m(\theta_m)p(m)}
\frac{j(m\mid m')q_{m',m}(u'\mid\theta_{m'})}
{j(m'\mid m)q_{m,m'}(u\mid\theta_m)}
|J_g|\right\}.\tag{14.15}
$$

后验的共同归一化分母会消去，所以无需事先算出所有模型的边际积分；但各先验密度的正规化常数、提议概率和Jacobian不能消去。维数匹配不保证好混合，接受率高也不等于正确或已探索所有模式。拒绝时原地停留的次数也必须计入模型频率，不能只数接受的跳跃。

## 可手算的完整生存案例

### 十二人教学资料与两个模型

本例全部为**教学构造**，不对应原书病例。共同假定时间单位一致、无左截断、右删失可忽略。两层分别有6人：

| 层 | 观察时间u | 事件指示δ | 事件数d | 总暴露Y |
|---|---|---|---:|---:|
| X=0 | 1,2,3,4,3,5 | 1,1,1,1,0,0 | 4 | 18 |
| X=1 | 2,3,4,5,6,6 | 1,0,1,0,0,0 | 2 | 26 |

M0为共同指数风险率$\lambda$，M1为两个独立风险率$\lambda_0,\lambda_1$。每个启用的风险率先验均为$\mathrm{Gamma}(a,b)$，采用 **shape–rate**：$\pi(\lambda)=b^a\lambda^{a-1}e^{-b\lambda}/\Gamma(a)$。基准$a=1,b=5$，$p(M_1)=p(M_0)=.5$。

一个层的观察似然为 $\lambda^d e^{-Y\lambda}$，后验为$\mathrm{Gamma}(a+d,b+Y)$。M0合并$d=6,Y=44$；M1分别更新两层。这里删失者通过$Y$贡献信息，绝不是把他们删除。

### 精确边际量和后验模型概率

对一个层，

$$
m(d,Y)=\frac{b^a\Gamma(a+d)}{\Gamma(a)(b+Y)^{a+d}}.
$$

因此$m_0=m(6,44)$，$m_1=m(4,18)m(2,26)$。实际运行得到：

| 量 | M0共同风险 | M1分层风险 |
|---|---:|---:|
| log边际量 | −19.0540530 | −18.8893559 |
| 后验模型概率 | .4589185 | .5410815 |

BF10=1.1790359，证据差别很弱；不能因为M1略高就宣布“已证实两组有真实差异”。把b由.5改为5、50时，后验M1约.22217、.54108、.25299；改变的是参数先验及先验预测，而不是计算精度。时间单位变化时，Gamma rate也须一致转换。

### 后验预测与BMA

若某层后验为$\mathrm{Gamma}(A,B)$，

$$
S(t\mid y,m)=E(e^{-\lambda t}\mid y,m)
=\left(\frac{B}{B+t}\right)^A.
$$

它不等于用后验均值代入得到的$e^{-At/B}$，因为先积分和先代入不同。后验预测是Lomax型尾部，而每个条件模型仍是指数。

对X=1患者，BMA生存为

$$
S_{\rm BMA}(t)=p(M_0\mid y)S_0(t)+p(M_1\mid y)S_1(t).
$$

基准下$S_{\rm BMA}(5)=.5779557$。这条曲线合法、非增；不能把两模型风险率先加权平均再取指数来替代它。BMA不一定仍具有PH或指数结构。

```html
<div class="viz" id="c14-bma" data-viz><div class="viz-head"><p class="viz-title">交互14.3 · 参数先验会怎样改变证据与预测？</p><p class="viz-sub">上述十二人教学资料，a=1，两模型先验各半，预测X=1。蓝M0、橙M1、绿BMA；调节Gamma rate b后重新计算精确边际量和预测。</p></div><div class="viz-body"><div class="viz-controls"><div class="ctl"><label for="c14-rate">先验rate b <output id="c14-rate-out">5.0</output></label><input id="c14-rate" type="range" min="0.5" max="50" step="0.5" value="5"></div></div><div id="c14-bma-plot"></div><div class="viz-readout" id="c14-bma-readout" aria-live="polite"></div></div></div>
```

### 在同一案例中核对DIC和CPO

一个层$D(\lambda)=-2d\log\lambda+2Y\lambda$，$A=a+d,B=b+Y$。用$E\log\lambda=\psi(A)-\log B$和$E\lambda=A/B$，

$$
p_D=2d\{\log A-\psi(A)\}.
$$

M1对两层相加。$\psi$是digamma函数；随着事件信息增多，该层$p_D$可接近1，但有限资料和先验下不必精确为1。

留一时先删除该人的事件与暴露，再更新对应Gamma参数为$A_{-i},B_{-i}$：

$$
\mathrm{CPO}_i=
\begin{cases}
\dfrac{A_{-i}B_{-i}^{A_{-i}}}{(B_{-i}+u_i)^{A_{-i}+1}},&\delta_i=1,\\
\left(\dfrac{B_{-i}}{B_{-i}+u_i}\right)^{A_{-i}},&\delta_i=0.
\end{cases}
$$

M1的留一只改变所在层的参数；M0改变共同参数。R代码逐例把它与$m(y)/m(y_{-i})$核对，误差小于10⁻¹²。

| 准则 | M0 | M1 | 本例解释 |
|---|---:|---:|---|
| pD | .877510 | 1.529874 | 不是机械1与2 |
| DIC | 37.677370 | 37.468043 | M1略低，差很小 |
| LPML | −18.845137 | −18.801236 | M1略高，差很小 |

这里排名接近只是此例的结果；BF、DIC、LPML并不因此成为同义词。$\exp(\Delta\mathrm{LPML})$约1.0449，也不等于BF10=1.1790。本讲未把任何一项准则差套成确定的临床决策阈值。

### 真正的RJMCMC：拆分与合并风险率

从M0的一维$\lambda$出发，生成$u\sim N(0,.6^2)$，设

$$
\lambda_0=\lambda e^u,\qquad\lambda_1=\lambda e^{-u}.
$$

逆映射是$\lambda=\sqrt{\lambda_0\lambda_1}$、$u=\frac12\log(\lambda_0/\lambda_1)$，所以$1+1=2+0$匹配。Jacobian为

$$
\left|\det\begin{pmatrix}e^u&\lambda e^u\\e^{-u}&-\lambda e^{-u}\end{pmatrix}\right|=2\lambda.
$$

正反模型提议概率均为1，则拆分的未截断接受比为

$$
R_{01}=\frac{L_1(\lambda_0,\lambda_1)\pi_1(\lambda_0,\lambda_1)p(M_1)}
{L_0(\lambda)\pi_0(\lambda)p(M_0)}\frac{2\lambda}{\phi(u;0,.6^2)}.
$$

合并比为其倒数。即使本例可算精确BF，跨维跳跃本身并未用那个积分作为接受公式。每步先按当前模型的共轭后验刷新风险率，再作跨模型提议；这属于有效的组合转移。

```html
<div class="viz" id="c14-rj" data-viz><div class="viz-head"><p class="viz-title">交互14.4 · 少一个Jacobian，目标就会改变</p><p class="viz-sub">基准教学资料与先验，固定M0当前λ=.15。滑块指定辅助u，蓝/橙点为拆出的λ0、λ1；读数给正反接受比。这里是单步代数，不是整条链的收敛证明。</p></div><div class="viz-body"><div class="viz-controls"><div class="ctl"><label for="c14-u">辅助量 u <output id="c14-u-out">-0.40</output></label><input id="c14-u" type="range" min="-1.2" max="1.2" step="0.05" value="-0.4"></div></div><div id="c14-rj-plot"></div><div class="viz-readout" id="c14-rj-readout" aria-live="polite"></div></div></div>
```

[完整R代码](code/chapter-14.R)实际运行4条链，各80000步、舍弃10000步；保留拒绝停留。四链M1占比约.541243、.540871、.541557、.539643，与精确.541081相符。经典split Rhat约.999989；采用初始正序列估计、自相关ESS上限截于每链70000，MCSE约.00188。该上限用于保守报告，不声称所有保留步完全独立。拆分接受约.619–.628，合并约.527–.531。

收敛证据来自这个简单、可精确核对的模型空间，不能推断复杂Cox/脆弱性/高维选择也会同样混合。附件[诊断表](data/ch14-rj-diagnostics.csv)、[运行占据概率](data/ch14-rj-running-probability.csv)、[逐例CPO](data/ch14-cpo.csv)及[实际运行输出](code/chapter-14-results.txt)保留数值。环境R4.6.0，仅base R；未使用Stan/JAGS，未重拟合原书Gamma过程病例，未运行完整SSVS或删失L损失算法。

## 14.5 模型平均、收缩与多重性

### 模型平均保留哪一层不确定性？

对未来量$Z$，

$$
p(Z\mid y)=\sum_m p(Z\mid y,m)p(m\mid y).
$$

全方差分解为

$$
\operatorname{Var}(Z\mid y)=\sum_m w_m\operatorname{Var}(Z\mid y,m)
+\sum_mw_m\{E(Z\mid y,m)-E(Z\mid y)\}^2.
$$

第一项为模型内，第二项为模型间。只选最高后验模型通常丢掉第二层，但BMA也只在当前候选与先验内平均；遗漏的机制、观测偏差或人群迁移不会自动被覆盖。不同模型若参数含义不同，应平均共同预测量或清楚定义的目标，不宜盲目平均同名系数。

原书倾向可行时使用BMA，这是作者从预测与决策角度的立场。若部署成本、解释或实际操作要求单模型，选择也可合理，但需明确损失与剩余不确定性；不能把最大后验模型叫作唯一真实机制。

### 连续收缩不等于自动精确选择

Laplace先验的负对数与L1惩罚相关，因此在适当似然、参数化和条件化下，**后验众数**可对应Lasso优化。连续先验下通常$P(\beta_j=0\mid y)=0$，后验均值或中位数也不必等于惩罚估计。原书关于“相似估计”的讨论不能改写为所有贝叶斯Lasso点估计都精确稀疏。用区间是否含0作筛选还涉及阈值、损失和同时决策问题。

原书提及Dirichlet过程混合、多点收缩和乘积划分模型，以说明选择还可通过聚类与非参数层次构造；这些不是本章已完整推导或本讲已执行的算法。历史“尚不常见”的应用判断只作为写作时背景，不作为今天软件生态的断言。

### 模型先验如何处理多重性？

若独立$\gamma_j\sim\mathrm{Bernoulli}(.5)$，所有$2^p$子集等先验，但模型大小$K$服从$\mathrm{Binomial}(p,.5)$，先验集中在约$p/2$项；这不等于偏好简约。

**教学补充**：若$\rho\sim\mathrm{Beta}(a,b)$，给定$\rho$时各$\gamma_j$独立，则某个具体子集的先验为

$$
p(\gamma)=\frac{B(a+K,b+p-K)}{B(a,b)},\quad
p(K=k)={p\choose k}\frac{B(a+k,b+p-k)}{B(a,b)}.
$$

$a=b=1$时大小0到$p$各有概率$1/(p+1)$，大小为$k$的每个具体子集概率为$1/\{(p+1){p\choose k}\}$。例如$p=20$时空模型先验1/21，而不是$2^{-20}$；大量中等大小子集要分享该大小的总质量。

这种层次规定改变模型空间的多重性权衡，但不是任意阈值下频率学派FWER/FDR自动达到.05的保证。参数先验也要合理、模型空间和搜索要足够；仅把一个超先验加进去并不会消除所有误设。

## 易错点

| 易错说法 | 正确理解 |
|---|---|
| BF不依赖先验 | 不依赖模型先验赔率，但依赖参数先验 |
| 后验正规，所以普通BF必有定义 | 非正规先验的任意常数可能仍使边际量不确定 |
| 多一个候选不影响模型后验 | 分母和比较集合会变化 |
| DIC用−logL即可直接与AIC比较 | 本讲统一−2logL，原书漏2需修正 |
| CPO是把患者真实死亡时间代入密度 | 删失者评价观察到的生存集合概率 |
| 伪BF可以直接更新模型赔率 | 它一般不是普通联合边际量比 |
| 连续spike就是精确0 | 只是零附近强收缩；点质量先验才有精确排除 |
| 跨维MH只看似然比 | 还要先验、正反提议、维数映射及Jacobian |
| 模型频率只数成功跳跃 | 必须包括拒绝后的原地停留 |
| BMA包括所有现实不确定性 | 只在指定候选、先验与观察结构中平均 |

## 练习（8题，附答案）

```html
<div class="exercise"><div class="ex-num">练习14.1 · 从BF到概率</div><p>仅两个模型，BF10=10，先验P(M1)=.01。求后验P(M1)。若先验各半呢？</p><details><summary>展开答案</summary><div>后验为10×.01/(.99+10×.01)=.091743；各半时10/11=.909091。BF是赔率乘数，不是后验概率。还应说明模型空间与参数先验。</div></details></div>
<div class="exercise"><div class="ex-num">练习14.2 · 删失似然</div><p>指数风险λ，某患者观察到3时删失。他对似然、总暴露Y和事件数d各贡献什么？</p><details><summary>展开答案</summary><div>贡献S(3)=exp(−3λ)，Y增加3、d不变。不能贡献λ exp(−3λ)，那会把删失误记为死亡。可忽略删失还需要对应观察机制条件。</div></details></div>
<div class="exercise"><div class="ex-num">练习14.3 · 边际积分</div><p>Gamma(a,b)为shape–rate先验，d个事件、总暴露Y，推导后验和边际量；若丢掉bᵃ/Γ(a)会怎样？</p><details><summary>展开答案</summary><div>后验Gamma(a+d,b+Y)，边际量bᵃΓ(a+d)/[Γ(a)(b+Y)^(a+d)]。正规化常数在同维参数估计中或可忽略，但共同率模型只有一个先验密度，分层模型有两个，删除后会改变BF和模型概率。</div></details></div>
<div class="exercise"><div class="ex-num">练习14.4 · DIC计算顺序</div><p>在−2logL尺度下D̄=40、D(θ̄)=37。pD、DIC各是多少？能否只报40当DIC？</p><details><summary>展开答案</summary><div>pD=3，DIC=37+2×3=43，也等于2×40−37。40只是后验平均偏差。须统一似然、参数化和潜在效应焦点后才能跨模型比较。</div></details></div>
<div class="exercise"><div class="ex-num">练习14.5 · 留一删失患者</div><p>删除某患者后，指数率后验Gamma(A=3,B=10)。该患者在u=5删失，CPO是多少？若是事件呢？</p><details><summary>展开答案</summary><div>删失CPO=(10/15)³=8/27≈.296296；事件CPO=3×10³/15⁴≈.0592593，单位为时间的倒数。两者对应不同观察；不能把删失下界当实际事件。</div></details></div>
<div class="exercise"><div class="ex-num">练习14.6 · SSVS中的0</div><p>连续spike标准差.1、slab标准差1，先验包含概率.2。β恰为0时条件slab概率是多少？这是否表示P(β=0|y)&gt;0？</p><details><summary>展开答案</summary><div>概率为(.2/1)/[(.2/1)+(.8/.1)]=1/41≈.024390。这里是给定当前β时的成分指示概率；连续混合通常仍无β=0的点质量，不能混同精确排除或完整后验PIP。</div></details></div>
<div class="exercise"><div class="ex-num">练习14.7 · 可逆映射</div><p>λ=.15、u=log2时，拆分得到什么？如何合并回去，Jacobian是多少？</p><details><summary>展开答案</summary><div>λ0=.30、λ1=.075；几何均值sqrt(.30×.075)=.15，半对数比=.5log4=log2；Jacobian绝对值2λ=.30。接受率还需正规先验和正反提议密度，不能只乘Jacobian。</div></details></div>
<div class="exercise"><div class="ex-num">练习14.8 · 大小先验与多重性</div><p>p=20，ρ~Beta(1,1)。空模型先验是多少？大小10的每个具体模型先验是多少？能否据此宣称FWER=.05？</p><details><summary>展开答案</summary><div>空模型1/21；大小10的每个子集为1/[21×C(20,10)]。每个大小共有1/21质量，许多中等子集分享它。它提供贝叶斯模型空间权衡，并未规定频率学派决策阈值，不能直接宣称FWER=.05。</div></details></div>
```

## 英汉术语

| English | 中文 | 本章中的含义 |
|---|---|---|
| model space | 模型空间 | 明确列出的候选结构集合 |
| marginal likelihood | 边际似然 | 参数先验积分后的数据密度 |
| prior odds / posterior odds | 先验/后验赔率 | 两模型概率之比 |
| Bayes factor | 贝叶斯因子 | 后验赔率相对先验赔率的倍数 |
| proper prior | 正规先验 | 总质量为1的参数分布 |
| deviance information criterion | 偏差信息准则 | 后验平均偏差与复杂度的组合 |
| conditional predictive ordinate | 条件预测纵坐标 | 一个观察的留一预测密度/概率 |
| log pseudo-marginal likelihood | 对数伪边际似然 | 逐例logCPO之和 |
| posterior predictive loss | 后验预测损失 | 按明确重复实验与损失定义评价 |
| spike-and-slab | 尖峰与宽分布混合 | 强收缩与较弱收缩/包含成分 |
| posterior inclusion probability | 后验包含概率 | 对其他参数积分后的包含指示概率 |
| pseudo-prior | 伪先验 | 增广空间中不活跃参数的正规分布 |
| detailed balance | 细致平衡 | 稳态正反转移概率流相等 |
| dimension matching | 维数匹配 | 参数与辅助量的总维数可逆对应 |
| reversible jump MCMC | 可逆跳跃MCMC | 跨不同参数维数的采样方法 |
| Bayesian model averaging | 贝叶斯模型平均 | 按后验模型概率混合共同预测量 |

## 复习验收

- [ ] 能说明完整模型还包括哪些先验规定。
- [ ] 能为事件、右删失分别写似然贡献。
- [ ] 能识别不应删除的模型相关常数。
- [ ] 能区分Cox部分证据与完整时间分布比较。
- [ ] 能从边际量得到后验模型概率。
- [ ] 能区分参数先验与模型先验。
- [ ] 能解释非正规先验为何可能破坏普通BF。
- [ ] 能说明BIC与BF近似的方向和限制。
- [ ] 能用正确偏差尺度计算DIC。
- [ ] 能解释DIC的层次焦点和参数化问题。
- [ ] 能写出删失CPO并说明预测单位。
- [ ] 能解释调和均值式的潜在不稳定。
- [ ] 能区分伪BF与普通BF。
- [ ] 能分解L损失并说明时间尺度。
- [ ] 能写出右删失潜在时间的截断分布。
- [ ] 能区分连续spike与精确点质量。
- [ ] 能推导包含指示的条件赔率。
- [ ] 能识别折叠与未折叠条件不能任意混用。
- [ ] 能解释伪先验的目标与效率作用。
- [ ] 能写出RJMCMC的正反提议和Jacobian。
- [ ] 能用十二人例核对BF、CPO和链占据。
- [ ] 能说明BMA的模型内、模型间不确定性。
- [ ] 能解释Beta–Bernoulli大小先验及其保证边界。

## 对照阅读与下一章

依据Purushottam W. Laud原书第14章，中英对照 [chapter24.html](../../books/Handbook%20of%20Survival%20Analysis/%E4%B8%AD%E6%96%87%E8%AF%91%E6%9C%AC/chapter24.html)，PDF文件第295–309页、印刷第285–299页。已回查边际量、DIC/CPO/预测损失、SSVS层次、原书正态条件及RJMCMC接受率。DIC尺度和条件抽样式疑义以相应代数明确说明，不把未执行的原书病例当作复现结果。

[精确准则表](data/ch14-exact-criteria.csv)、[先验敏感性](data/ch14-prior-sensitivity.csv)和[BMA曲线数值](data/ch14-bma-survival.csv)可与公式逐项核对。所有新增患者级数据为教学构造；原书文献中的应用与算法普及程度只按其历史背景转述。

下一讲：[第15章高维模型的模型选择](15-high-dimensional-selection.html)，进一步讨论支持集、筛选、多重检验和事后子集结论。返回[课程目录](index.html)可查看全书安排。
