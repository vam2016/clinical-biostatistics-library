## 学习目标与先修

纵向数据只是多水平数据的一种。最后一章把前面的均值、相关、随机效应与推断目标放进更广的层次结构。应能：

1. 为数据标出观测、抽样、随机化与最高独立单位。
2. 区分嵌套、交叉和重复测量。
3. 写出两水平及三水平线性模型。
4. 从共享随机效应推导不同配对的协方差。
5. 区分各层方差份额与实际的组内相关。
6. 解释小ICC与大簇仍可严重影响推断。
7. 为不同层次的预测保留或积分相应随机效应。
8. 构造带offset的计数模型和二元多水平模型。
9. 区分logistic潜变量ICC与观测二元相关。
10. 正确解释四个原书案例中的效应尺度。
11. 说明多水平GLMM积分与软件近似的限制。
12. 将个体内/间分解、缺失与敏感性检查整合为完整分析方案。

先修：第8章LMM，第9章个体内/间信息，第14–16章GLMM、积分与推断目标，第20章设计信息量。**记号改变：**本章按多水平惯例，$i$为最低层单元，$j$为第二层，$k$为第三层；不是前面“$i$是人、$j$是时间”的约定。

本章对应原书第22章，已核对印刷页627–653；译本文件编号不是原书章号。[本地中英对照](../../books/Applied%20Longitudinal%20Analysis/中文译本/chapter36.html) · [原书PDF](../../books/Applied%20Longitudinal%20Analysis/Applied%20Longitudinal%20Analysis.pdf)。

## 22.1–22.2 什么构成一个层次

| 场景 | 水平1 | 水平2 | 水平3 | 主要独立单位的提示 |
|---|---|---|---|---|
| 一般纵向 | 访视 | 人 | — | 不同人的完整轨迹 |
| 多中心纵向 | 访视 | 人 | 中心 | 如中心共享残余，则中心才是最高独立簇 |
| 发育毒性 | 活胎 | 母鼠/窝 | — | 剂量分给母鼠，不能按胎数算独立重复 |
| 学校干预 | 学生 | 班级 | 学校 | 干预在学校分配，推断不能只依赖学生行数 |
| 区域死亡计数 | 郡 | 地区 | — | 地区内郡共享未测因素 |

聚类可来自自然群体、抽样或干预分配。原书的NHANES III是1988–1994年多阶段抽样的历史例子；不能把它的设计细节当作现行调查说明。**教学补充：**相关模型并不会自动处理复杂抽样的权重、分层和有限总体校正；抽样设计与结局模型需要共同考虑。

嵌套指每个低层单位只属于一个上层单位。若学生同时被不同教师、学校等非唯一结构分类，可能需要交叉随机效应；若一人同时接受多家机构服务，可能涉及多重成员结构。原书本章主要论述嵌套，不应把任意多个分组符号都解释为嵌套。

## 22.3 多水平线性模型

### 22.3.1 两水平：协变量所在层与随机效应所在层

一般形式为

$$Y_{ij}=X_{ij}\beta+Z_{ij}b_j+\epsilon_{ij},\quad E(b_j\mid X)=0,\quad\operatorname{Cov}(b_j)=G,\quad\operatorname{Var}(\epsilon_{ij})=\sigma_1^2.$$

不同簇的$b_j$独立，给定随机效应后的低层残差独立，且与随机效应独立。正态分布是高斯似然的额外假设，不是“随机效应”四个字的定义。$Z_{ij}$是一行适配随机效应的设计；随机斜率的协变量通常须在对应簇内变化，才容易区分随机截距与斜率。

随机截距特例$Y_{ij}=X_{ij}\beta+b_j+\epsilon_{ij}$、$\operatorname{Var}(b_j)=\sigma_2^2$给出

$$\operatorname{Var}(Y_{ij})=\sigma_2^2+\sigma_1^2,\quad\operatorname{Cov}(Y_{ij},Y_{i'j})=\sigma_2^2,\quad\rho=\frac{\sigma_2^2}{\sigma_2^2+\sigma_1^2}\quad(i\ne i').$$

这是给定均值模型与协变量后的残余ICC，可能随纳入协变量而变。存在随机斜率时，协方差为$Z_{ij}GZ_{i'j}'$，不能用一个ICC概括所有配对。

在诊所内分别随机化患者时，治疗与诊所交叉，可写$(\beta_A+b_{Aj})A_{ij}$允许治疗效应因诊所变化。若整家诊所只分到一种治疗，$A_j$在诊所内恒定，不能从同一家诊所识别其两种潜在治疗反应；随机截距与随机治疗斜率的独立分解通常不可辨识，除非加入跨簇方差结构等额外强约束。不能把“每个诊所一个随机斜率”的语法当作设计已提供信息。

两阶段写法$Y_{ij}=Z_{ij}\beta_j+\epsilon_{ij},\beta_j=A_j\beta+b_j$使跨层作用更清楚，但合并后固定效应设计$X_{ij}=Z_{ij}A_j$会施加结构。它不是任意固定、随机设计矩阵的无条件等价替代。

### 22.3.2 三水平：先看两条观测共享了什么

$$Y_{ijk}=X_{ijk}\beta+Z_{ijk}^{(3)}u_k+Z_{ijk}^{(2)}v_{jk}+\epsilon_{ijk}.$$

不同最高层簇独立；各层的随机效应彼此独立；同一层同一单位内的随机截距、斜率等可相关。随机截距例中设$\operatorname{Var}(u_k)=\sigma_3^2$、$\operatorname{Var}(v_{jk})=\sigma_2^2$：

$$V=\sigma_3^2+\sigma_2^2+\sigma_1^2.$$

| 两条不同观测的关系 | 协方差 | 相关 |
|---|---|---|
| 同班同校 | $\sigma_3^2+\sigma_2^2$ | $(\sigma_3^2+\sigma_2^2)/V$ |
| 异班同校 | $\sigma_3^2$ | $\sigma_3^2/V$ |
| 异校 | 0 | 0 |

“班级方差份额”$\sigma_2^2/V$不是同班相关；同班学生还共享学校效应。多中心纵向模型中，把表中学校换成中心、班级换成人，就是同一人重复测量同时共享人和中心随机效应。

矩阵上，一个最高层簇的协方差可以写为

$$V_k=Z_k^{(3)}G^{(3)}Z_k^{(3)'}+\operatorname{blockdiag}_j\{Z_{jk}^{(2)}G^{(2)}Z_{jk}^{(2)'}\}+\sigma_1^2I.$$

这也说明为什么三明治方差的独立得分应按最高独立簇聚合；只按学生或班级聚合而忽略学校，会遗漏跨班相关。

```html
<div class="viz" data-viz="22-hierarchy" id="viz-22-hierarchy"><div class="viz-head"><p class="viz-title">谁与谁共享随机效应：从方差到两类ICC</p></div><div class="viz-body"><div class="viz-controls"><label>学校方差<input name="school" type="range" min="0" max="0.5" step="0.01" value="0.04"></label><label>班级方差<input name="class" type="range" min="0" max="0.5" step="0.01" value="0.07"></label><label>个体残差方差<input name="residual" type="range" min="0.2" max="3" step="0.1" value="1.6"></label></div><div class="plot"></div><div class="viz-readout" aria-live="polite"></div><p class="viz-note">教学随机截距模型；曲线比较同班同校、异班同校与异校配对。均是控制固定协变量后的残余相关，不含随机斜率。</p></div></div>
```
### 22.3.3 估计、预测与诊断

给定协方差参数，GLS为

$$\widehat\beta=\left(\sum_k X_k'V_k^{-1}X_k\right)^{-1}\sum_kX_k'V_k^{-1}Y_k.$$

ML/REML迭代估计各层方差后再代入GLS。比较不同固定效应模型通常使用同一资料上的ML；不能直接比较固定效应空间不同的REML似然。高斯线性模型中的条件与边际固定斜率可一致，但仍需$E(b\mid X)=0$等条件；随机效应与协变量相关会引出第9章的问题。

预测须说明条件化层次：给定学校与班级的预测包含两层经验随机效应；新班级但已有学校时只保留学校效应；新学校总体均值在身份链接下两层都平均为零。新个体观测区间还要包含相应新随机效应与残差变异。对非线性GLMM，设随机效应为零不等于积分后的总体均值。

模型检查应覆盖低层残差、各层随机效应、簇影响、簇大小及异质方差。很少的学校下，普通渐近z或未经小样本修正的sandwich都可能不可靠；参数bootstrap、相应自由度或基于设计的推断要与随机化及模型相匹配。BLUP的收缩值不能直接拿来排列“真实学校质量”。

### 22.3.4 案例1：乙二醇与胎重

94只母鼠、1028只活胎、每窝1–16只；剂量0、750、1500、3000 mg/kg/day。作者采用$d_j=\sqrt{\mathrm{Dose}_j/750}$，胎重模型$Y_{ij}=\beta_1+\beta_2d_j+b_j+\epsilon_{ij}$。

PDF表22.2（印刷页638，PDF第648页）报告截距.984 g、剂量系数−.134 g，剂量SE约.012。**表中两层方差乘了100**，换回实际方差为$\sigma_2^2=.00726$、$\sigma_1^2=.00556$，故ICC=.5663，约.57。不能把.726当作原尺度方差。

最高剂量$d=2$对比对照$d=0$，预测均值差为$2(-.134)=-.268$ g，原书区间−.316至−.220 g。原书的区间基于未取整拟合参数，不能用表内截断值要求逐位相同。二次趋势检验不显著支持更简单的平方根剂量线性描述，但不证明任何剂量范围都线性。

仅分析活胎的体重还涉及存活选择；高剂量如果改变存活，目标是存活胎重而不是所有受孕胎儿的无条件结局。这个目标限制不能靠加入随机窝效应消除。

### 案例2：TVSFP学校干预

原研究47校6695人；书中分析子集为**28校、135班、1600名七年级学生**。CC（课程）与TV（电视）形成2×2学校层随机化。结局为干预后知识评分，用干预前评分作协变量：

$$Y=\beta_1+\beta_2\mathrm{Pre}+\beta_3\mathrm{CC}+\beta_4\mathrm{TV}+\beta_5\mathrm{CC}\mathrm{TV}+u_{school}+v_{class}+\epsilon.$$

PDF表22.3–22.4（印刷页640–641，对应第650–651页）：

| 项 | 三水平估计 | 三水平SE | 忽略聚类估计 | 忽略聚类SE |
|---|---:|---:|---:|---:|
| CC | .641 | .1609 | .641 | .0921 |
| TV | .182 | .1572 | .199 | .0900 |
| CC×TV | −.331 | .2245 | −.322 | .1302 |

随机学校、班级、学生残差方差为.039、.065、1.602；总数1.706。同班相关$.104/1.706=.06096$，异班同校相关$.039/1.706=.02286$。原文正文一处把分母中的.065写成.06，本讲义按表22.3计算。

ICC虽小，忽略聚类却使TV与交互的SE偏小，可能改变显著性标签。三水平模型“不显著”表示证据不足，不能直接断言不存在TV作用。含交互时CC的.641指**TV=0**下的课程效应，TV=1时为$.641-.331=.310$；若删掉交互，书中共享CC效应约.47，SE .113，两者不是同一模型参数。

### 教学补充：用设计效应看小ICC如何累积

平衡设计每校$c$班、每班$m$人，学校均值的真实方差为

$$\operatorname{Var}(\bar Y_{school})=\sigma_3^2+\frac{\sigma_2^2}{c}+\frac{\sigma_1^2}{cm}.$$

相比错误的独立假设方差$V/(cm)$，方差膨胀为

$$\mathrm{DE}=1+(m-1)\rho_{same}+m(c-1)\rho_{school}=\frac{cm\sigma_3^2+m\sigma_2^2+\sigma_1^2}{V}.$$

它针对这一平衡随机截距下的学校均值，不是所有回归系数的通用修正。真实TVSFP簇大小不等，不能直接把这个DE乘到任意SE上当作原数据精确分析。固定学校数时无限增加学生也无法消除学校方差$\sigma_3^2$。

```html
<div class="viz" data-viz="22-design-effect" id="viz-22-design-effect"><div class="viz-head"><p class="viz-title">小ICC的累积：每校更多学生，信息增加多少</p></div><div class="viz-body"><div class="viz-controls"><label>每班人数<input name="m" type="range" min="2" max="40" step="1" value="12"></label><label>每校班级数<input name="classes" type="range" min="1" max="12" step="1" value="5"></label></div><div class="plot"></div><div class="viz-readout" aria-live="polite"></div><p class="viz-note">采用原书方差.039、.065、1.602的平衡教学设计。显示学校均值的真实SE与错误独立SE，给出设计效应；不替代原试验不平衡模型。</p></div></div>
```

```html
<div class="viz" data-viz="22-intervention" id="viz-22-intervention"><div class="viz-head"><p class="viz-title">学校层干预：忽略聚类如何缩窄区间</p></div><div class="viz-body"><div class="viz-controls"><label>干预参数<select name="term"><option value="CC">CC课程</option><option value="TV">TV电视</option><option value="CC:TV">CC×TV交互</option></select></label><label>结果来源<select name="data"><option value="book">原书表22.3–22.4</option><option value="teaching">本地三水平教学模拟</option></select></label></div><div class="plot"></div><div class="viz-readout" aria-live="polite"></div><p class="viz-note">估计±1.96SE，仅为近似点式区间。书中结果与教学模拟分别标识；含交互时主效应是另一因素为0时的效应。</p></div></div>
```
## 22.4 多水平广义线性模型

### 22.4.1–22.4.2 三部分规格与两种尺度

两水平或三水平GLMM都必须交代：给定全部随机效应后的结局分布和方差函数、链接函数与固定/随机设计、各层随机效应的分布及独立性。三水平写为

$$g\{E(Y_{ijk}\mid u_k,v_{jk})\}=X_{ijk}\beta+Z^{(3)}_{ijk}u_k+Z^{(2)}_{ijk}v_{jk}.$$

伯努利的条件方差为$p(1-p)$，泊松为条件均值，通常没有自由的最低层高斯残差方差。额外过离散或额外关联必须另设结构，不是直接把线性模型的每个$\sigma^2$原封不动保留下来。

**计数与offset。**对风险人时或预期事件数$T_{ij}$，

$$Y_{ij}\mid b_j\sim\operatorname{Poisson}(\mu_{ij}),\quad\log\mu_{ij}=\log T_{ij}+X_{ij}\beta+b_j.$$

$\log T$的系数固定为1，定义分母；不是待估协变量。若分母是人时，模型针对率；若分母是标准化预期死亡数，针对SMR。这里log是自然对数，译文一处“常用对数”不准确。

**二分类。**$Y\mid b\sim\operatorname{Bernoulli}(p)$，$\operatorname{logit}p=X\beta+b$。如果协变量在整个簇内恒定，条件系数仍是模型在相同潜在$b$下的对比，但这不是“同一母鼠实际接受不同剂量”的观察证据；跨簇推断需要随机分配或相应混杂控制、$b$分布假设及外推条件。

潜变量表述$L=X\beta+b+e$，$e$服从标准logistic、方差$\pi^2/3$，$Y=1(L>0)$，给出

$$\rho_{latent}=\frac{\sigma_b^2}{\sigma_b^2+\pi^2/3}.$$

这个ICC属于未观察的潜在连续变量。对同一簇、同样协变量的两项二元结局，观测ICC应由积分得到：

$$\bar p=E_b p(b),\quad \rho_Y=\frac{E_b[p(b)^2]-\bar p^2}{\bar p(1-\bar p)}.$$

所以即便$\sigma_b^2$不变，观测二元ICC也可随基线风险而变。协变量不同的两项则用$E_b[p_i(b)p_{i'}(b)]-\bar p_i\bar p_{i'}$作协方差，再除各自边际SD。

### 22.4.3 最高层簇的积分似然

三水平中第$k$个最高层单位的贡献为

$$f(y_k)=\int\left[\prod_j\left\{\int\prod_i f(y_{ijk}\mid u_k,v_{jk})f(v_{jk})\,dv_{jk}\right\}\right]f(u_k)\,du_k.$$

先在同一班/同一人内整合第二层随机效应，再以共享的最高层效应把各班连接。不能在积分前把同校的班级当成无条件独立。边际对数似然是$\sum_k\log f(y_k)$；高斯可解析积分，非线性结局往往需要近似或数值积分。

原书案例用50点自适应高斯求积。现行R演示须区分：`glmer(..., nAGQ=1)`是Laplace；官方文档说明高于1的自适应求积适用于单个标量随机效应结构。本地两层单随机截距例用15点，三层多随机项不能照抄`nAGQ=50`声称已实现高维求积。参见[lme4官方说明](https://lme4.github.io/lme4/reference/glmer.html)。

### 22.4.4 案例3：黑色素瘤死亡与UVB

70郡嵌套11地区，男性死亡计数来自1975–1980年。$T$是按全国年龄/性别特异率算出的预期死亡数，$Y/T$为SMR。模型为$\log E(Y\mid b)=\log T+\beta_1+\beta_2\mathrm{UVB}_c+b$，UVB已减去全国均值10.9。

PDF表22.5报告$\widehat\beta_2=.1301,SE=.0279$，地区方差表内乘100，实际为.006222。相差两个SD即3个UVB单位，条件SMR比为$e^{3(.1301)}=1.477$，原书95%区间约1.25–1.74。它不是相差1SD的比，也不是个体暴露或因果致死风险的估计；郡级潜在UV指数有生态层次与测量限制。跨地区对比还涉及随机效应平均，固定同方差随机截距且暴露独立于随机效应时，log链接的共同乘法修正在率比中可抵消。

### 案例4：乙二醇与胎儿畸形

剂量分给母鼠；本例用$d=\mathrm{Dose}/750$，**不是胎重模型的平方根变换**。原书表22.6中畸形数/活胎数分别为1/297、26/276、89/229、129/226，描述比例不能直接代替聚类模型。

GLMM（表22.7）为$\operatorname{logit}p(b)=-4.360+1.336d+b$，$\sigma_b^2=2.517$。一单位剂量增加对应条件OR约3.80；最高$d=4$对比0为$e^{4(1.336)}\approx209.3$，原书未取整结果209.2，区间56.1–779.9。这是OR，不是风险比209倍。潜变量ICC约.43345，不是观测畸形相关43%。

边际模型（表22.8）为$\operatorname{logit}E(Y)=-3.190+.960d$，最高剂量OR约46.5，原书46.4；其窝内关联log OR1.447，对应关联OR4.25，原书4.26。**剂量OR与窝内关联OR是不同参数**。

两模型都考虑聚类，却有不同推断目标。将GLMM积分可得每个剂量下的边际风险；它通常不会精确落在另一条线性边际logit上。不能用209与46的差异认定某方法“夸大”了同一个效应。

本地对已报告GLMM作一维积分：

| $d$ | 随机效应为0的概率 | GLMM积分后概率 | 原书边际模型概率 | GLMM观测二元ICC |
|---|---:|---:|---:|---:|
| 0 | .01262 | .03531 | .03954 | .12634 |
| 1 | .04635 | .10034 | .09709 | .20624 |
| 2 | .15604 | .23468 | .21926 | .27567 |
| 4 | .72790 | .66399 | .65701 | .29936 |

对照组$b$分布的中央95%给出条件风险约.00058到.222，而不是有限样本置信区间；原书用“约0%至22%”作概括。极低值并非严格的零。

```html
<div class="viz" data-viz="22-logistic" id="viz-22-logistic"><div class="viz-head"><p class="viz-title">条件概率、积分风险与两种ICC</p></div><div class="viz-body"><div class="viz-controls"><label>显示尺度<select name="view"><option value="risk">畸形概率</option><option value="icc">观测二元ICC与潜变量ICC</option></select></label><label>剂量 / 750 mg/kg/day<input name="dose" type="range" min="0" max="4" step="0.05" value="0"></label></div><div class="plot"></div><div class="viz-readout" aria-live="polite"></div><p class="viz-note">原书已报告GLMM参数的一维数值积分，不是重新拟合原始实验。概率模式蓝色为b=0、橙色为GLMM积分、第三条为原书独立拟合的边际logistic；ICC模式比较同一协变量配对。</p></div></div>
```
## 22.5 实践补充：上下文效应、目标人群与完整分析

原书明确将跨层协变量的详细解释留给延伸阅读。作为教学补充，可把个体协变量分为$x_{ij}-\bar x_j$与$\bar x_j$：

$$E(Y_{ij}\mid b_j)=\beta_0+\beta_W(x_{ij}-\bar x_j)+\beta_B\bar x_j+b_j.$$

$\beta_W$是同簇内关联，$\beta_B$是簇均值之间的关联，$\beta_B-\beta_W$常称上下文差异。若用$x_{ij}$和$\bar x_j$表述，后者系数变为$\beta_B-\beta_W$。中心化影响解释，不能把$\beta_B$直接当个体因果效应。

簇大小还可能与结局倾向有关。按所有胎儿/学生加权的平均与对每窝/每校等权的平均不是同一目标；常规随机效应模型不自动解决信息性簇大小。设计、缺失、协变量测量和目标权重应在建模前说明。

建议完整分析按以下顺序组织：画数据层次及随机化单位，定义估计目标，分开固定效应与各层相关，说明缺失和簇大小，选择估计方法并检查数值稳定性，对最高层簇作诊断，报告具有科学意义的对比、风险或率和对应不确定性。多水平不要求一律用GLMM；总体均值问题也可考虑适配多层相关的边际方法，独立簇数量和小样本限制仍然存在。

## R实训与22.6延伸学习

[chapter-22.R](code/chapter-22.R)在R 4.6.0、lme4 2.0.1实际运行。三水平教学模拟为40校×4班×12人，真实生成学校/班级SD为.4/.5、残差SD1.2；拟合的方差分别为.13001、.20624、1.46415。模拟不是原书TVSFP数据，单次结果不等于偏倚评估。

教学模拟CC系数三水平估计.85050、SE .20596；错误独立回归估计.84962、SE .08622。估计与生成真值.5的偏离也提醒读者：有限学校样本的随机变动可以很明显，不能把一组模拟当稳定效应。

第二组教学模拟80窝、每窝10项二元结局，15点AGQ与Laplace剂量系数分别1.26709与1.26705，SE .12646与.12600；本例接近不代表所有稀疏二元资料近似都准确。脚本另外对书中畸形模型积分，未重新拟合乙二醇、TVSFP或黑色素瘤原始资料。

```r
m <- lme4::lmer(y ~ pre + CC*TV + (1|school) + (1|classid),
                data = d, REML = TRUE)
# classid在全体数据唯一；若class只在校内编号，应使用school:class
b <- lme4::glmer(y ~ dose + (1|litter), family = binomial,
                 data = z, nAGQ = 15)
# 单随机截距两层模型；不是三层多维AGQ的通用调用
```

可下载[三水平教学数据](data/ch22-three-level-teaching.csv)、[拟合结果](data/ch22-three-level-fits.csv)、[方差分量](data/ch22-variance-components.csv)、[二元教学数据](data/ch22-logistic-teaching.csv)及[原书参数积分结果](data/ch22-book-logistic-integration.csv)。本章完整中英内容和关键PDF表22.2–22.8已核对；所有病例均为方法教学，未提供现行临床、毒理或监管处置建议。

## 练习

<div class="exercise"><div class="ex-num">练习22.1 · 共享效应</div><p>学校方差.039、班级.065、个体1.602，同班与异班同校相关是多少？</p><details><summary>展开答案</summary><p>总方差1.706；同班.104/1.706≈.06096，异班同校.039/1.706≈.02286。</p></details></div>

<div class="exercise"><div class="ex-num">练习22.2 · 小ICC</div><p>ICC只有.02，能否放心忽略学校？</p><details><summary>展开答案</summary><p>不能。还要看簇大小、层次与处理分配；学校层处理的信息受学校数限制。</p></details></div>

<div class="exercise"><div class="ex-num">练习22.3 · 剂量尺度</div><p>胎重和畸形两个EG模型的d一样吗？</p><details><summary>展开答案</summary><p>不同。胎重用sqrt(Dose/750)，畸形用Dose/750；最高剂量分别为2与4。</p></details></div>

<div class="exercise"><div class="ex-num">练习22.4 · 方差表</div><p>表22.2的.726和.556代表实际方差吗？</p><details><summary>展开答案</summary><p>表标记乘100，应除100，得到.00726与.00556；共同缩放不改变ICC，但会影响原尺度预测不确定性。</p></details></div>

<div class="exercise"><div class="ex-num">练习22.5 · 交互</div><p>含交互模型CC=.641，CC×TV=−.331，TV=1时课程效应是多少？</p><details><summary>展开答案</summary><p>为.310。区间须用两系数的完整协方差，不能只把两个SE相加。</p></details></div>

<div class="exercise"><div class="ex-num">练习22.6 · offset</div><p>UVB模型的T为什么不是直接放进普通线性项？</p><details><summary>展开答案</summary><p>T定义预期死亡分母；log T作为系数固定1的offset，使模型针对SMR而不是未经标准化的死亡数。</p></details></div>

<div class="exercise"><div class="ex-num">练习22.7 · 潜变量ICC</div><p>σb²=2.517时ICC=.433，是否说同窝畸形相关为.433？</p><details><summary>展开答案</summary><p>不是。它是潜变量尺度ICC；观测二元相关需对概率及乘积积分，随风险而变。</p></details></div>

<div class="exercise"><div class="ex-num">练习22.8 · 目标</div><p>GLMM最高剂量OR209与边际模型OR46是否矛盾？</p><details><summary>展开答案</summary><p>不必然。前者条件于相同潜在窝效应，后者总体平均，且两种均值模型不是严格相同的参数化。应比较共同目标下的积分风险等量。</p></details></div>

<div class="exercise"><div class="ex-num">练习22.9 · 上下文</div><p>模型用x和簇均值，簇均值系数能否直接当βB？</p><details><summary>展开答案</summary><p>若原分解为βW(x−均值)+βB均值，则使用x和均值时均值系数是βB−βW。</p></details></div>

<div class="exercise"><div class="ex-num">练习22.10 · 随机化</div><p>学校层只分到一种处理，能否估每校真实治疗反应差？</p><details><summary>展开答案</summary><p>数据没有提供同校两处理的对照。模型可作带假设的预测，但不能把随机斜率参数化视为已获得同校反事实信息。</p></details></div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 多水平数据 | multilevel data | 低层单位在高层单位中聚类 |
| 跨层交互 | cross-level interaction | 某层因素改变另一层效应 |
| 群特异效应 | cluster-specific effect | 给定簇潜在随机效应的比较 |
| 方差分配系数 | variance partition coefficient | 某层方差占总残余方差比例 |
| 潜变量ICC | latent-variable ICC | 不同于观测二元相关 |
| 设计效应 | design effect | 实际方差相对基准独立方差 |
| 信息性簇大小 | informative cluster size | 簇大小与结果生成倾向相关 |
| 上下文效应 | contextual effect | 区分个体与群体均值信息 |
| 偏移项 | offset | 系数预先固定的线性预测子项 |
| 经验最佳线性无偏预测 | empirical BLUP | 代入估计方差分量的随机效应预测 |

## 易错点

- 把随机化单位与结局行数混同。
- 把班级方差份额当同班相关。
- 只按班级计算sandwich，却遗漏校内跨班相关。
- 把随机效应为0预测当成非线性总体平均。
- 把logistic潜变量ICC当观测二元ICC。
- 把整群分配解释成同簇内实测的剂量变化。
- 认为多水平模型自动处理抽样权重或信息性簇大小。
- 对不同固定效应模型直接比较REML似然。

## 复习清单

- [ ] 为研究画出层次和随机化单位。
- [ ] 说明本章索引变化。
- [ ] 写出两水平与三水平模型。
- [ ] 说明随机效应与协变量的关系假设。
- [ ] 推导两类三层协方差。
- [ ] 区分方差份额与配对相关。
- [ ] 说明随机斜率为何不对应一个ICC。
- [ ] 写出最高层簇协方差矩阵。
- [ ] 解释ML与REML比较限制。
- [ ] 区分已有学校、新班级、新学校预测。
- [ ] 复算胎重最高剂量对比。
- [ ] 校正乘100方差尺度。
- [ ] 解释学校干预交互与主效应。
- [ ] 推导平衡设计的DE。
- [ ] 指出小ICC也可能影响显著性。
- [ ] 正确设定Poisson offset。
- [ ] 区分条件概率与边际积分。
- [ ] 计算latent ICC并说明其尺度。
- [ ] 解读嵌套积分似然。
- [ ] 说明多层GLMM数值近似限制。
- [ ] 分开解释剂量OR和关联OR。
- [ ] 考虑上下文、簇大小和缺失。
- [ ] 区分原书报告、参数积分和教学模拟。

> 正文22章已齐备。继续阅读[附录A–C：矩阵、矩与边界检验](appendices.html)，再用综合验收题串联全书方法。资料就绪不代表已经完成个人学习验收。
