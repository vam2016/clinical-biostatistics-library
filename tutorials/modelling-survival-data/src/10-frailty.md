# 第 10 章　脆弱性模型

## 学习目标

读完这一讲，你应该能够：

1. 说清"脆弱性"要解决的是什么问题：**即使把已测变量全部放进模型，个体生存时间仍有残余异质性**；
2. 区分**固定效应**与**随机效应**，并说明为什么把脆弱性当随机效应只需要估一个方差参数；
3. 写出乘性脆弱性模型 (10.2) $h_i(t)=z_i\exp(\beta'x_i)h_0(t)$ 与对数形式 (10.3) $h_i(t)=\exp(\beta'x_i+u_i)h_0(t)$，并说明 $z_i=1$ 与 $u_i=0$ 的含义；
4. 解释**选择效应**：为什么"个体风险恒定 + 脆弱性异质"会产生**递减的总体风险**，以及为什么数据本身无法区分这两种解释；
5. 写出对数正态脆弱性的均值与方差 (10.4)–(10.5)，并说明为什么 $U_i\sim N(0,\sigma_u^2)$ 只让 $Z_i$ 的**中位数**为 1 而均值不为 1；
6. 写出 Gamma 脆弱性 $\Gamma(\theta,\theta)$ 的密度、均值 1 与方差 $1/\theta$，以及 exp-gamma 密度 (10.6)；
7. 写出 exp-gamma 的均值与方差 (10.7)–(10.8)（digamma 与 trigamma），并会数值计算；
8. 从 (10.10) 的积分出发，推出 Gamma 脆弱性的可观测生存函数 (10.12) 与风险函数 (10.13)；
9. 证明常数基线风险下 $h^*(t)=\theta\lambda/(\theta+\lambda t)$ **单调递减到零**，并说明这正是"脆弱性可以制造递减风险"的数学表达；
10. 说明 Weibull 基线 + Gamma 脆弱性可以产生**单峰**可观测风险（图 10.2），从而打破 Weibull 的单调性限制；
11. 推出可观测风险比 (10.14)，说明它**随时间下降**、比例风险不再成立，并解释这与"非比例风险"的建模关系；
12. 写出含随机效应的积分似然 (10.15)–(10.18)，以及 Gamma 情形下的闭合对数似然 (10.23)；
13. 用贝叶斯定理推出脆弱性的后验分布，写出经验贝叶斯估计 $\hat z_i=(\hat\theta+\delta_i)/(\hat\theta+e^{\hat\beta'x_i}\hat H_0(t_i))$ 与 $\se(\hat z_i)=\hat z_i/\sqrt{\hat\theta+\delta_i}$，并解释**收缩**；
14. 写出惩罚偏对数似然 (10.24)–(10.27)、(10.29)，说明对数正态与 Gamma 两种情形的区别，以及为什么 Gamma 的边际似然要加回事件数；
15. 解释"检验脆弱性方差为零"为什么落在参数空间边界上，为什么零分布是 $0.5(\chi_0^2+\chi_1^2)$、P 值要减半；
16. 写出共享脆弱性模型 (10.31)、其 Gamma 闭合似然、组脆弱性估计与标准误，以及 Kendall's $\tau=(1+2\theta)^{-1}$；
17. 读懂例 10.2–10.4 的三组结果，并说明为什么加入脆弱性后**风险比变大、标准误变大、置信区间变宽**；
18. 说出脆弱性模型拟合的四个数值陷阱及应对（换时间尺度、重参数化、好的初值、参数尺度差异）。

## 先修检查

- 第 1 讲：风险函数、生存函数、累积风险 $H(t)=\int_0^t h(u)\dd u$；
- 第 3 讲：Cox 模型、偏似然、$R(t)$ 风险集；
- 第 5 讲：Weibull 模型 $h_0(t)=\lambda\gamma t^{\gamma-1}$、$S_0(t)=\exp(-\lambda t^\gamma)$、Gamma 函数与 Gamma 分布；
- 第 8 讲：时变变量与计数过程格式（本章 10.9 节会用到）；
- 第 12 讲：竞争风险（共享脆弱性与竞争风险的对照）；
- 附录 A：观测信息矩阵、Hessian、Wald 检验；
- 基础：条件期望与全期望公式、积分换元、$\Gamma$ 函数、对数正态分布、Taylor 展开、数值最优化。

> **一句话路线图**：10.1–10.2 说明"为什么要有一个随机效应"并给出模型；10.3 推出**可观测**（边际）风险与风险比，展示脆弱性如何伪造出递减风险与非比例风险；10.4–10.5 讲参数模型的拟合与经验贝叶斯；10.6–10.7 讲半参数版本与"方差为零"的边界检验；10.8 把个体脆弱性推广为**共享**脆弱性，用于聚类数据。

> **本章的贯穿问题**：一个**看不见**的变量，凭什么能被估出来？答案是：它会在**风险集**里留下痕迹。脆弱的人死得早，所以任一时刻仍在风险集中的人平均而言更"结实"——这就是选择效应。可观测风险因此随时间的形状、风险比随时间的衰减，都是这个"风险集成分变化"的直接后果。理解了这一点，本章所有公式都只是在给这句话做账。

---

## 10.1 为什么需要脆弱性

### 10.1.1 残余异质性

生存分析的目标，是用协变量解释事件时间的变异。但**即使把所有已测变量都放进模型**，同一个协变量取值组合下的个体，生存时间仍然不同：

- 乳腺癌数据中，同为阴性染色，生存时间从 23 个月到 224 个月以上；
- 同一年龄、同一性别、同一分期的两位患者，一位 3 个月复发，一位 5 年无病。

这些差异的可能来源有三类：

1. **未测量但真实存在的变量**（基因型、体能状态、依从性）；
2. **测量误差**（把连续变量粗化成分类变量）；
3. **纯粹的个体随机性**（同一硬币的不同抛掷）。

经典模型把这三类都塞进"独立同分布的误差"里，然后假设它们不影响推断。但当异质性**很大**时，这个假设会失效：它会改变**可观测风险的形状**，也会**扭曲风险比的估计**。脆弱性模型就是把这些残余异质性显式地建模成一个**随机效应**。

### 10.1.2 固定效应与随机效应

在第二至九章的模型里，所有效应都是**固定效应**：取值不变、假定无测量误差、我们关心的是这些具体水平之间的比较。性别只有男/女，研究间不变，比较两者才有意义。

**随机效应**则不同：它的水平被看作从某个总体中**抽样**得到的。多中心试验里的中心、动物实验里的窝、同一捐献者的两个肾脏——我们不关心"中心 3 比中心 7 好多少"，我们关心**中心之间的变异有多大**。

| | 固定效应 | 随机效应 |
|---|---|---|
| 取值 | 固定的、可重复的 | 从分布中抽取的实现 |
| 参数个数 | 每个水平一个 | **一个方差** |
| 推断对象 | 特定水平间的差异 | 总体变异的程度 |
| 典型例子 | 治疗、性别、分期 | 中心、窝、家庭、个体 |

把脆弱性取为随机效应，最大的好处是**降维**：$n$ 个个体本来要 $n$ 个参数，现在只要一个方差 $\sigma_u^2$ 或 $1/\theta$。

### 10.1.3 个体脆弱性：选择效应

设第 $i$ 个个体的风险为

$$h_i(t)=z_i\exp(\beta'x_i)h_0(t), \tag{10.2}$$

其中 $z_i>0$ 是**脆弱性**（frailty）。$z_i>1$ 表示比基线更脆弱，$z_i<1$ 表示更"结实"。

关键在**选择效应**。假设每个人的潜在风险**恒定**（指数分布），但脆弱性不同。脆弱的人先死，于是任一时刻 $t$ 仍在风险集中的，是那些 $z_i$ 较小的人。因此**总体**（可观测）的风险随时间下降——不是因为任何个体的风险在下降，而是因为**风险集的成分在变**。

这给出一个重要的方法学结论：

> 观察到递减的风险，**不能**据此推断个体的风险在下降。它完全可能是"个体风险恒定 + 脆弱性异质"的产物。**单靠生存数据，无法区分这两种解释。**

同样的逻辑解释了为什么非致命心肌梗死后的死亡风险随时间下降：既可能是患者真的康复了（个体风险下降），也可能只是高风险者先被"筛掉"了（选择效应）。

### 10.1.4 共享脆弱性

脆弱性更常见的用法，是描述**一组个体共享**的未测因素：

- 多中心试验：同一中心的患者共享医疗团队、护理规范；
- 动物实验：同一窝的动物共享遗传与环境；
- 配对器官（眼、耳、肾）：同一个体的两只器官；
- 同一捐献者的两个肾脏移植给两位受者；
- 同一个体的重复事件（偏头痛发作、牙齿充填物失效）。

此时组内个体的生存时间**不独立**，而共享脆弱性正是对这条相依性的建模：组内所有个体有**同一个** $z_i$。这将在 10.8 节展开。

---

## 10.2 个体脆弱性模型

### 10.2.1 从比例风险到混合模型

标准比例风险模型是

$$h_i(t)=\exp(\beta'x_i)h_0(t). \tag{10.1}$$

引入乘性脆弱性后

$$h_i(t)=z_i\exp(\beta'x_i)h_0(t). \tag{10.2}$$

令 $z_i=\exp(u_i)$，等价地

$$h_i(t)=\exp(\beta'x_i+u_i)h_0(t). \tag{10.3}$$

注意两者的区别：

- $z_i>0$，**不能为负**；$u_i=\log z_i$ 可取任意实数；
- $z_i=1 \iff u_i=0$ 表示"无脆弱性"，退回 (10.1)；
- 在 (10.3) 中，$u_i$ 是**线性预测子里的随机效应**——这正是广义线性混合模型的标准形式。

$u_1,\dots,u_n$ 被看作独立同分布随机变量 $U_i$ 的实现，共享同一个分布。**这个分布的形状，就是模型的关键设定。**

> **术语提醒**：本书严格区分随机效应 $u_i$（可正可负）与脆弱性 $z_i=e^{u_i}$（恒正）。有些软件包（如 R 的 `frailty()`）用 "frailty" 一词泛指两者，读输出时务必确认它报的是哪一个。

### 10.2.2 对数正态脆弱性

最自然的选择是 $U_i\sim N(0,\sigma_u^2)$，于是 $Z_i=e^{U_i}$ 服从**对数正态分布**。为什么均值取 0？因为 $z_i=1$ 代表"无脆弱性"，我们希望分布以 1 为中心。但要注意：

$$z_i=1 \iff u_i=0,$$

而 $u_i$ 的中位数是 0，所以 $Z_i$ 的**中位数**是 1。但**均值**不是 1：

$$\E(Z_i)=\exp(\sigma_u^2/2), \tag{10.4}$$

$$\var(Z_i)=\exp(\sigma_u^2)\{\exp(\sigma_u^2)-1\}. \tag{10.5}$$

这两个式子由对数正态分布的标准结果直接得到（见第 5 章 5.1.4 节）。

> **为什么这很重要**：$\E(Z_i)>1$ 意味着"平均而言"脆弱性把风险**抬高**了。这看似矛盾（我们想让 $z_i=1$ 是"平均"），其实是**对数尺度与算术尺度的差别**：几何平均是 1，算术平均大于 1。若想让 $\E(Z_i)=1$，需取 $U_i\sim N(-\sigma_u^2/2,\sigma_u^2)$，但书中指出这种设定在实践中并不常用——因为它会让"无脆弱性"不再对应分布的**中心**。

### 10.2.3 Gamma 脆弱性

另一个选择是 $Z_i\sim\Gamma(\theta,\theta)$，密度为

$$f(z_i)=\frac{\theta^\theta z_i^{\theta-1}e^{-\theta z_i}}{\Gamma(\theta)},\qquad z_i>0,\ \theta>0. \tag{10.6 的前身}$$

（两个参数都等于 $\theta$，所以均值为 $\theta/\theta=1$，方差为 $\theta/\theta^2=1/\theta$。）

| 性质 | 对数正态 | Gamma |
|---|---|---|
| 参数 | $\sigma_u^2$（$u$ 的方差） | $\theta$（$1/\theta$ 是 $z$ 的方差） |
| $\E(Z)$ | $e^{\sigma_u^2/2}>1$ | $1$ |
| $\var(Z)$ | $e^{\sigma_u^2}(e^{\sigma_u^2}-1)$ | $1/\theta$ |
| 无脆弱性 | $\sigma_u^2\to0$ | $\theta\to\infty$ |
| 密度在 $z\to0$ | $\to0$（单峰） | $\to\infty$（$\theta<1$ 时） |
| 闭合形式 | 无 | **有**（关键优势） |

Gamma 的**均值恒为 1**，这让"$\theta\to\infty$ 即无脆弱性"的解释非常干净。而它最大的技术优势是：积分可以解析完成，从而得到**闭合的可观测生存函数**。

$U_i=\log Z_i$ 的密度由换元得到：

$$f(u_i)=\frac{\theta^\theta e^{\theta u_i}\exp(-\theta e^{u_i})}{\Gamma(\theta)},\qquad -\infty<u_i<\infty, \tag{10.6}$$

称为 **exp-gamma** 分布（也叫 log-gamma，但这个名称与"对数正态"的命名逻辑冲突，容易混淆）。它的**众数是 0**，但分布**不对称**，均值与方差要用特殊函数表示：

$$\E(U_i)=\Psi(\theta)-\log\theta, \tag{10.7}$$

其中 $\Psi(\theta)=\dd\log\Gamma(\theta)/\dd\theta$ 是 **digamma** 函数；而

$$\var(U_i)=\Psi'(\theta)=\sum_{j=0}^{\infty}\frac{1}{(\theta+j)^2}, \tag{10.8}$$

其中 $\Psi'(\theta)$ 是 **trigamma** 函数。

> **数值感受**：取例 10.3 的 $\hat\theta^{-1}=3.015$，即 $\theta=0.3317$。R 给出 $\Psi(0.3317)-\log(0.3317)=-2.045$，$\Psi'(0.3317)=10.188$。所以 exp-gamma 的均值是 **−2.05**（明显小于 0），方差是 **10.19**——而对数正态那边 $\hat\sigma_u^2=2.254$。两个"方差"差了 4.5 倍，**并不是因为数据不同，而是因为两种分布对同一个 $z$ 的离散程度用了不同的尺度**。这正是例 10.3 要说明的核心。

---

## 10.3 可观测的生存函数与风险函数

### 10.3.1 条件模型与无条件模型

给定 $z_i$，个体的生存函数是

$$S_i(t)=\exp\{-z_i e^{\beta'x_i}H_0(t)\}, \tag{10.9}$$

其中 $H_0(t)=\int_0^t h_0(u)\dd u$。这叫**条件模型**（conditional model）：以脆弱性为条件。

但 $z_i$ **观测不到**。我们观测到的是它对**整组人**的平均效应的结果。因此可观测（无条件）生存函数是 $S_i(t)$ 关于脆弱性分布的**期望**：

$$S_i^*(t)=\int_0^\infty S_i(t)f(z_i)\dd z_i=\int_0^\infty \exp\{-z_i e^{\beta'x_i}H_0(t)\}f(z_i)\dd z_i. \tag{10.10}$$

这就是**无条件模型**（unconditional / marginal model）。对应的可观测风险函数由第 1 章的关系给出：

$$h_i^*(t)=-\frac{\dd}{\dd t}\{\log S_i^*(t)\}. \tag{10.11}$$

> **一句话**：条件模型描述"某个具体的人"，无条件模型描述"我们实际能看到的那群人"。前者有因果/个体解释，后者才是与 Kaplan–Meier 曲线可比的对象。**混淆这两者，是本章最常见的错误。**

### 10.3.2 Gamma 脆弱性的闭合形式

把 (10.6) 的密度代入 (10.10)：

$$S_i^*(t)=\int_0^\infty \exp\{-z_i e^{\beta'x_i}H_0(t)\}\frac{\theta^\theta z_i^{\theta-1}e^{-\theta z_i}}{\Gamma(\theta)}\dd z_i.$$

把 $z_i$ 的项归并，令 $y_i=\{\theta+e^{\beta'x_i}H_0(t)\}z_i$，则

$$S_i^*(t)=\frac{\theta^\theta}{\{\theta+e^{\beta'x_i}H_0(t)\}^\theta}\cdot\frac{1}{\Gamma(\theta)}\int_0^\infty y_i^{\theta-1}e^{-y_i}\dd y_i,$$

而最后的积分正是 $\Gamma(\theta)$，于是

$$\boxed{S_i^*(t)=\{1+\theta^{-1}e^{\beta'x_i}H_0(t)\}^{-\theta}}. \tag{10.12}$$

对 (10.12) 取对数再求导（用 (10.11)）：

$$\log S_i^*(t)=-\theta\log\{1+\theta^{-1}e^{\beta'x_i}H_0(t)\},$$

$$h_i^*(t)=\theta\cdot\frac{\theta^{-1}e^{\beta'x_i}h_0(t)}{1+\theta^{-1}e^{\beta'x_i}H_0(t)}=\frac{e^{\beta'x_i}h_0(t)}{1+\theta^{-1}e^{\beta'x_i}H_0(t)}. \tag{10.13}$$

这两个式子是本章的**引擎**：所有关于"脆弱性如何改变风险形状"的结论，都从这里推出来。

> **验算**：令 $\theta\to\infty$（无脆弱性），(10.12) 变成 $\exp(-e^{\beta'x}H_0)$，(10.13) 变成 $e^{\beta'x}h_0$，都退回标准模型。✓

### 10.3.3 可观测风险：从递减到单峰

**情形一：常数基线风险。** 设 $h_0(t)=\lambda$，$H_0(t)=\lambda t$，无协变量。由 (10.13)：

$$h^*(t)=\frac{\lambda}{1+\theta^{-1}\lambda t}=\frac{\theta\lambda}{\theta+\lambda t}.$$

- $t=0$ 时 $h^*(0)=\lambda$；
- $t\to\infty$ 时 $h^*(t)\to0$；
- 单调递减，且是 $t$ 的**非线性**（双曲型）函数。

这就是 10.1.3 节那句话的数学表达：**个体风险恒定，总体风险照样可以递减**。

**情形二：Weibull 基线。** 设 $h_0(t)=\lambda\gamma t^{\gamma-1}$，$H_0(t)=\lambda t^\gamma$，无协变量。由 (10.13)：

$$h^*(t)=\frac{\theta\lambda\gamma t^{\gamma-1}}{\theta+\lambda t^\gamma}.$$

当 $\gamma>1$（个体风险递增）时，这个函数**先升后降**：$t^{\gamma-1}$ 把曲线往上推，分母 $\theta+\lambda t^\gamma$ 把它往下拉，两者竞争的结果是一个**单峰**。峰值位置可由求导得到：

$$\frac{\dd}{\dd t}\log h^*(t)=\frac{\gamma-1}{t}-\frac{\lambda\gamma t^{\gamma-1}}{\theta+\lambda t^\gamma}=0
\ \Longrightarrow\ t_{\text{peak}}=\left(\frac{\theta(\gamma-1)}{\lambda}\right)^{1/\gamma}.$$

> **这是本章最反直觉的结论之一**：Weibull 基线风险是**单调**的（第 5 章的局限），但**可观测**风险可以是单峰的。因此，"数据里看到单峰风险"并不证明基线风险本身单峰——它可能只是脆弱性造成的假象。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 10.1　可观测风险 $h^*(t)$：脆弱性如何制造递减与单峰</p>
    <p class="viz-sub">基线 $h_0(t)=\lambda\gamma t^{\gamma-1}$（书中图 10.2 取 $\lambda=1,\gamma=3$）。拖动 $\theta$：$\theta\to\infty$ 时曲线回到单调的 Weibull 基线；$\theta$ 变小时，曲线被"压"出单峰并整体下降。虚线是基线风险本身，用来对照。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="fr-theta">Gamma 参数 $\theta$（方差 $1/\theta$）</label>
        <input type="range" id="fr-theta" min="0.2" max="20" step="0.1" value="2">
      </div>
      <div class="ctl">
        <label for="fr-gam">Weibull 形状 $\gamma$</label>
        <input type="range" id="fr-gam" min="0.6" max="3.5" step="0.05" value="3">
      </div>
      <div class="ctl">
        <label for="fr-lam">Weibull 尺度 $\lambda$</label>
        <input type="range" id="fr-lam" min="0.3" max="2" step="0.05" value="1">
      </div>
      <div class="ctl">
        <label for="fr-log">纵轴</label>
        <select id="fr-log">
          <option value="lin" selected>线性</option>
          <option value="log">对数</option>
        </select>
      </div>
      <div class="ctl">
        <label for="fr-showbase">叠加基线</label>
        <select id="fr-showbase">
          <option value="no" selected>只看 h*(t)</option>
          <option value="yes">叠加 h₀(t)</option>
        </select>
      </div>
    </div>
    <div id="fr-chart1"></div>
    <div class="viz-readout" id="fr-read1"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fr-chart1");
    if (!host) return;
    var sT = document.getElementById("fr-theta");
    var sG = document.getElementById("fr-gam");
    var sL = document.getElementById("fr-lam");
    var sLog = document.getElementById("fr-log");
    var sBase = document.getElementById("fr-showbase");
    var read = document.getElementById("fr-read1");

    function draw() {
      host.innerHTML = "";
      var th = +sT.value, ga = +sG.value, la = +sL.value;
      var useLog = sLog.value === "log";
      var showBase = sBase.value === "yes";
      var TMAX = 6, N = 240;
      var base = [], obs = [];
      for (var i = 0; i <= N; i++) {
        var t = 0.02 + (TMAX - 0.02) * i / N;
        var h0 = la * ga * Math.pow(t, ga - 1);
        var h = th * la * ga * Math.pow(t, ga - 1) / (th + la * Math.pow(t, ga));
        base.push([t, useLog ? Math.log10(Math.max(h0, 1e-6)) : h0]);
        obs.push([t, useLog ? Math.log10(Math.max(h, 1e-6)) : h]);
      }
      var ymax = 0;
      (showBase ? base.concat(obs) : obs).forEach(function (p) { if (p[1] > ymax) ymax = p[1]; });
      var yDom = useLog ? [Math.log10(0.01), Math.max(0.5, Math.ceil(ymax * 10) / 10)]
                        : [0, Math.max(0.5, Math.ceil(ymax * 1.15 * 10) / 10)];
      var c = new Surv.Chart(host, {
        height: 350,
        xLabel: "时间 t", yLabel: useLog ? "log₁₀ h*(t)" : "风险 h*(t)",
        xDomain: [0, TMAX], yDomain: yDom, xTicks: 7, yTicks: 5,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return useLog ? v.toFixed(1) : v.toFixed(2); }
      });
      c.setScales([0, TMAX], yDom).axes();
      if (showBase) c.line(base, { color: "var(--ink-3)", width: 1.5, dash: "5 4" });
      c.line(obs, { color: "var(--series-1)", width: 2.4 });

      var tpk = Math.pow(th * (ga - 1) / la, 1 / ga);
      if (ga > 1.02 && tpk < TMAX) {
        var hpk = th * la * ga * Math.pow(tpk, ga - 1) / (th + la * Math.pow(tpk, ga));
        var yv = useLog ? Math.log10(hpk) : hpk;
        c.dots([[tpk, yv]], { color: "var(--series-2)", r: 5, ring: true });
        c.label(tpk, yv, "峰 t=" + tpk.toFixed(2), { dy: -13, anchor: "middle", color: "var(--series-2)" });
      }
      if (showBase) {
        var tl = TMAX * 0.72;
        c.label(tl, useLog ? Math.log10(la * ga * Math.pow(tl, ga - 1)) : la * ga * Math.pow(tl, ga - 1),
                "基线 h₀(t)", { color: "var(--ink-3)", anchor: "end", dy: -8 });
      }

      var hEnd = th * la * ga * Math.pow(TMAX, ga - 1) / (th + la * Math.pow(TMAX, ga));
      var hStart = th * la * ga * Math.pow(0.02, ga - 1) / (th + la * Math.pow(0.02, ga));
      var ratio = hEnd / hStart;
      read.innerHTML =
        '<div><span class="k">脆弱性方差</span> $1/\\theta=$ <b>' + (1 / th).toFixed(2) + '</b></div>' +
        '<div><span class="k">$h^*(0.02)$</span> <b>' + hStart.toFixed(3) + '</b>' +
        '　<span class="k">$h^*(' + TMAX + ')$</span> <b>' + hEnd.toFixed(3) + '</b></div>' +
        '<div><span class="k">峰位置</span> $t_{\\text{peak}}=\\{\\theta(\\gamma-1)/\\lambda\\}^{1/\\gamma}=$ <b>' +
        (ga > 1 ? tpk.toFixed(2) : "—（γ≤1 时无峰）") + '</b></div>' +
        '<div><span class="k">末端/起点</span> <b>' + ratio.toFixed(2) + '</b>' +
        (ratio < 1 ? '　<span style="color:var(--ink-3)">（递减：选择效应占上风）</span>' : '　<span style="color:var(--ink-3)">（递增：基线增长占上风）</span>') + '</div>';
    }
    [sT, sG, sL, sLog, sBase].forEach(function (s) { s.addEventListener("input", draw); });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

> **读图要点**：把 $\theta$ 从 20 拖到 0.5，你会看到两件事同时发生：**峰值前移、峰值变高**，然后整条曲线**下降得更快**。峰值前移是因为 $t_{\text{peak}}\propto\theta^{1/\gamma}$；峰值变高是因为分母里的 $\theta$ 变小。把 $\gamma$ 拖到 1 以下（个体风险递减），曲线就完全单调递减——此时脆弱性的选择效应与基线递减**同向叠加**，无法区分。

### 10.3.4 可观测风险比随时间下降

现在加入一个二值协变量 $X\in\{0,1\}$。由 (10.13)，可观测风险比为

$$\psi^*(t)=\frac{h_1^*(t)}{h_0^*(t)}
=\frac{e^\beta h_0(t)/\{1+\theta^{-1}e^\beta H_0(t)\}}{h_0(t)/\{1+\theta^{-1}H_0(t)\}},$$

即

$$\boxed{\psi^*(t)=\frac{1+\theta^{-1}H_0(t)}{1+\theta^{-1}e^\beta H_0(t)}e^\beta}. \tag{10.14}$$

**关键观察**：

1. $t=0$ 时 $H_0(0)=0$，$\psi^*(0)=e^\beta$——**起点就是条件风险比**；
2. $t\to\infty$ 时 $H_0(t)\to\infty$，$\psi^*(t)\to e^\beta\cdot\frac{\theta^{-1}H_0}{\theta^{-1}e^\beta H_0}=1$；
3. 对任意 $\beta\neq0$，$\psi^*(t)$ 从 $e^\beta$ **单调衰减到 1**。

因此**比例风险不再成立**。而且衰减的方向总是"向 1 靠拢"：无论 $e^\beta>1$ 还是 $<1$，可观测的组间差异都会随时间**缩小**。原因是：高风险组里脆弱的人先死，剩下的越来越"结实"，与低风险组的差距就被抹平了。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 10.2　可观测风险比 $\psi^*(t)$ 随时间的衰减（书中图 10.3）</p>
    <p class="viz-sub">基线 $h_0(t)=3t^2$（即 $\lambda=1,\gamma=3$），条件风险比 $e^\beta=3$。四条曲线对应 $\theta=0.5,2,5,\infty$。$\theta=\infty$ 时水平为 3；$\theta$ 越小（脆弱性方差越大），衰减越快、越早贴近 1。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="fr-psi">条件风险比 $e^\beta$</label>
        <input type="range" id="fr-psi" min="1.2" max="6" step="0.1" value="3">
      </div>
      <div class="ctl">
        <label for="fr-psi-gam">Weibull 形状 $\gamma$</label>
        <input type="range" id="fr-psi-gam" min="1" max="4" step="0.1" value="3">
      </div>
    </div>
    <div id="fr-chart2"></div>
    <div class="viz-readout" id="fr-read2"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fr-chart2");
    if (!host) return;
    var sP = document.getElementById("fr-psi");
    var sG = document.getElementById("fr-psi-gam");
    var read = document.getElementById("fr-read2");

    function draw() {
      host.innerHTML = "";
      var psi = +sP.value, ga = +sG.value, beta = Math.log(psi);
      var TH = [0.5, 2, 5, Infinity];
      var COL = ["var(--series-2)", "var(--series-4)", "var(--series-3)", "var(--series-1)"];
      var TMAX = 8, N = 200;
      var c = new Surv.Chart(host, {
        height: 340, xLabel: "时间 t", yLabel: "可观测风险比 ψ*(t)",
        xDomain: [0, TMAX], yDomain: [1, Math.max(psi * 1.05, 1.5)], xTicks: 8, yTicks: 5,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      c.setScales([0, TMAX], [1, psi]).axes();
      c.hline(1, { color: "var(--line-strong)", dash: "3 4" });

      TH.forEach(function (th, k) {
        var pts = [];
        for (var i = 0; i <= N; i++) {
          var t = TMAX * i / N;
          var H0 = Math.pow(t, ga);   /* lambda = 1 */
          var v;
          if (!isFinite(th)) v = psi;
          else v = (1 + H0 / th) / (1 + Math.exp(beta) * H0 / th) * Math.exp(beta);
          pts.push([t, v]);
        }
        c.line(pts, { color: COL[k], width: 2, dash: isFinite(th) ? null : "6 4" });
      });

      /* 图内图例：放在右上角的空白区，避免四条衰减曲线上的标签互相压叠 */
      var lbls = ["θ=0.5", "θ=2", "θ=5", "θ=∞（比例风险）"];
      var ly = psi * 0.94;
      TH.forEach(function (th, k) {
        c.line([[TMAX * 0.70, ly], [TMAX * 0.76, ly]],
               { color: COL[k], width: 2.2, dash: isFinite(th) ? null : "6 4" });
        c.label(TMAX * 0.775, ly, lbls[k], { color: COL[k], anchor: "start", dy: 4 });
        ly -= (psi - 1) * 0.10 + 0.08;
      });

      /* t=0 处的起点 */
      c.dots([[0, psi]], { color: "var(--series-5)", r: 4.5, ring: true });
      read.innerHTML =
        '<div><span class="k">$\\psi^*(0)$</span> <b>' + psi.toFixed(2) + '</b>（= 条件风险比 $e^\\beta$）</div>' +
        '<div><span class="k">$\\psi^*(\\infty)$</span> <b>1.00</b></div>' +
        '<div><span class="k">半衰时间</span> 解 $\\psi^*(t)=1+(e^\\beta-1)/2$：' +
        ['0.5', '2', '5'].map(function (th) {
          var tt = Math.pow(th * (Math.exp(beta) - 1) / (Math.exp(beta) + 1), 1 / ga);
          return 'θ=' + th + ' → <b>' + tt.toFixed(2) + '</b>';
        }).join('；') + '</div>' +
        '<div style="color:var(--ink-3)">衰减速度由 $\\theta$ 与 $\\gamma$ 共同决定：$\\theta$ 小（方差大）或 $\\gamma$ 大（基线累积快）都会让曲线更快贴近 1。</div>';
    }
    [sP, sG].forEach(function (s) { s.addEventListener("input", draw); });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

> **半衰时间怎么来的**：令 $\psi^*(t)=\{1+\theta^{-1}H_0\}/\{1+\theta^{-1}e^\beta H_0\}e^\beta$ 等于 $1+(e^\beta-1)/2=(e^\beta+1)/2$，解出 $H_0(t)=\theta(e^\beta-1)/(e^\beta+1)$，再代入 $H_0=t^\gamma$ 得 $t=\{\theta(e^\beta-1)/(e^\beta+1)\}^{1/\gamma}$。这个式子说明：**脆弱性方差越大（$\theta$ 小），"看起来的疗效"消失得越快**。

> **建模含义**：如果数据里观察到风险比随时间衰减，你不必立刻去拟合时变系数——**加一个脆弱性项**也能解释同样的现象，而且它给出的是**机制性**的解释（残余异质性），而不是描述性的。这两条路线在第 11 章会再次相遇。

---

## 10.4 参数脆弱性模型的拟合

### 10.4.1 积分似然

记观测数据为 $(t_i,\delta_i)$，$i=1,\dots,n$。若 $u_i$ **已知**，似然就是标准形式：

$$\prod_{i=1}^n\{h_i(t_i)\}^{\delta_i}S_i(t_i), \tag{10.15}$$

其中

$$S_i(t_i)=\exp\{-\exp(\beta'x_i+u_i)H_0(t_i)\}. \tag{10.16}$$

但 $u_i$ 未知，且是随机变量。于是对每个个体的似然贡献**关于 $u_i$ 积分**：

$$\prod_{i=1}^n\int_{-\infty}^{\infty}\{h_i(t_i)\}^{\delta_i}S_i(t_i)f(u_i)\dd u_i, \tag{10.17}$$

或等价地用 $z_i$：

$$\prod_{i=1}^n\int_0^\infty\{h_i(t_i)\}^{\delta_i}S_i(t_i)f(z_i)\dd z_i. \tag{10.18}$$

> **为什么必须积分而不是"估出来"**：$u_i$ 是**随机效应**，不是固定参数。把它当固定参数估，会引入 $n$ 个额外参数（incidental parameters），在 $n\to\infty$ 时估计不一致。积分掉它，才是随机效应的正确似然。

一般情形下 (10.17)/(10.18) 需要**数值积分**（Gauss–Hermite 求积、Laplace 近似或自适应积分）。**唯一有闭合形式的情形是 Gamma 脆弱性。**

### 10.4.2 经验贝叶斯：脆弱性怎么估出来

参数估完后，我们还想知道**每个个体的** $z_i$。用贝叶斯定理：

$$\P(A\mid B)=\frac{\P(B\mid A)\P(A)}{\P(B)}. \tag{10.19}$$

把 $A$ 取为"$u_i$ 取某个值"，$B$ 取为"观测到 $t_i$"。记 $L(t_i\mid u_i)$ 为 $u_i$ 固定时的似然：

$$L(t_i\mid u_i)=\{\exp(\beta'x_i+u_i)h_0(t_i)\}^{\delta_i}\exp\{-\exp(\beta'x_i+u_i)H_0(t_i)\}.$$

则后验密度为

$$\pi(u_i\mid t_i)=\frac{L(t_i\mid u_i)f(u_i)}{p(t_i)}, \tag{10.20}$$

其中 $p(t_i)=\int L(t_i\mid u_i)f(u_i)\dd u_i$ 是边际概率（保证后验积分为 1）。

$\pi(u_i\mid t_i)$ 的**均值或众数**就是经验贝叶斯估计 $\hat u_i$，$\hat z_i=e^{\hat u_i}$。其方差给出标准误。

> **"经验贝叶斯"的"经验"二字**：先验 $f(u_i)$ 不是主观设定的，而是**从数据中估出来的**（通过 $\hat\sigma_u^2$ 或 $\hat\theta$）。所以它是"用数据估先验，再用先验估个体"的两步法。

### 10.4.3 Gamma 情形：闭合似然

把 (10.6) 代入 (10.18)，归并 $z_i$ 的幂次，得到形如 $\int z^{\theta+\delta_i-1}e^{-Az}\dd z$ 的积分。利用 Gamma 密度 (10.22)

$$f(y)=\frac{\theta^r y^{r-1}e^{-\theta y}}{\Gamma(r)} \tag{10.22}$$

的归一化条件 $\int_0^\infty y^{r-1}e^{-\theta y}\dd y=\Gamma(r)/\theta^r$，取 $r=\theta+\delta_i$、$\theta_{\text{scale}}=\theta+e^{\beta'x_i}H_0(t_i)$，得

$$\int_0^\infty z_i^{\theta+\delta_i-1}\exp\{-[\theta+e^{\beta'x_i}H_0(t_i)]z_i\}\dd z_i
=\frac{\Gamma(\theta+\delta_i)}{\{\theta+e^{\beta'x_i}H_0(t_i)\}^{\theta+\delta_i}}.$$

于是似然为

$$\prod_{i=1}^n\frac{\theta^\theta}{\Gamma(\theta)}\{e^{\beta'x_i}h_0(t_i)\}^{\delta_i}
\frac{\Gamma(\theta+\delta_i)}{\{\theta+e^{\beta'x_i}H_0(t_i)\}^{\theta+\delta_i}},$$

对数似然

$$\begin{aligned}
\ell(\beta,\theta,\text{baseline})=\sum_{i=1}^n\big\{&\theta\log\theta-\log\Gamma(\theta)+\log\Gamma(\theta+\delta_i)\\
&+\delta_i[\beta'x_i+\log h_0(t_i)]\big\}\\
&-\sum_{i=1}^n(\theta+\delta_i)\log\{\theta+e^{\beta'x_i}H_0(t_i)\}.
\end{aligned} \tag{10.23}$$

**不再有积分**，可以直接用标准数值优化（Newton–Raphson、BFGS）。标准误由信息矩阵给出（附录 A）。

> **注意 $\delta_i$ 的两种角色**：它出现在 $\log\Gamma(\theta+\delta_i)$ 里，也出现在 $(\theta+\delta_i)$ 的幂次里。这体现了"事件提供了关于脆弱性的信息，删失提供得较少"——删失个体的后验分布更接近先验。

### 10.4.4 个体脆弱性的估计与标准误

在 Gamma 情形，直接对 $z_i$ 做贝叶斯更新最方便。忽略不含 $z_i$ 的项，后验密度正比于

$$z_i^{\theta+\delta_i-1}\exp\{-[\theta+e^{\beta'x_i}H_0(t_i)]z_i\},$$

这正是 $\Gamma(\theta+\delta_i,\ \theta+e^{\beta'x_i}H_0(t_i))$ 的核。因此

$$\E(Z_i\mid t_i)=\frac{\theta+\delta_i}{\theta+e^{\beta'x_i}H_0(t_i)},$$

$$\var(Z_i\mid t_i)=\frac{\theta+\delta_i}{\{\theta+e^{\beta'x_i}H_0(t_i)\}^2}.$$

代入估计值：

$$\boxed{\hat z_i=\frac{\hat\theta+\delta_i}{\hat\theta+e^{\hat\beta'x_i}\hat H_0(t_i)}},\qquad
\se(\hat z_i)=\frac{\hat z_i}{\sqrt{\hat\theta+\delta_i}}. \tag{10.21 之后}$$

**收缩（shrinkage）**：当 $\hat\theta$ 很大（脆弱性方差小）时，$\hat z_i\approx1$，所有人都被"拉回"到 1；当 $\hat\theta$ 很小（方差大）时，$\hat z_i$ 才允许远离 1。这就是随机效应的**部分合并**（partial pooling）：数据信息少的人被更多地拉向总体均值。

> **为什么事件个体与删失个体不同**：$\delta_i=1$ 时分子是 $\theta+1$，$\delta_i=0$ 时是 $\theta$。事件个体"证明"了自己至少活到了 $t_i$ 并且在该时刻死亡，所以后验均值更高；删失个体只证明了"活到了 $t_i$"，信息更弱。但注意：**$\hat z_i$ 大不一定代表这个人脆弱**——短生存时间本身就会给出大的 $\hat z_i$，因为 $H_0(t_i)$ 小、分母小。这正是"脆弱性估计与生存时间强烈负相关"的机制，也是为什么不能把 $\hat z_i$ 当作独立的因果量。

有了 $\hat z_i$，个体生存函数与中位生存时间就可以算出来：

$$\hat S_i(t)=\exp\{-\hat z_i e^{\hat\beta'x_i}\hat\lambda t^{\hat\gamma}\},$$

$$\text{median}_i=\left\{\frac{\log2}{\hat\lambda\exp(\hat\beta'x_i+\hat u_i)}\right\}^{1/\hat\gamma}. \tag{10.21}$$

> **区间估计与多重比较**：可以用 $\hat z_i/\se(\hat z_i)$ 与标准正态分位点比较，得到"第 $i$ 个脆弱性为零"的 P 值。但这是 $n$ 次**未预先设定**的检验，必须做 Bonferroni 校正（P 值乘以 $n$）。本书明确指出这一点——实践中绝大多数"某个个体的脆弱性显著"的结论都经不起这个校正。

---

## 10.5 例 10.2：乳腺癌的 Gamma 脆弱性模型

### 10.5.1 数据与模型

例 10.1 的数据（第 1 章例 1.2）：45 位乳腺癌女性，按肿瘤染色阴性/阳性分两组。先拟合**无脆弱性**的 Weibull 比例风险模型，得到

$$\hat h_0(t)=\hat\lambda\hat\gamma t^{\hat\gamma-1},\qquad \hat\lambda=0.00414,\ \hat\gamma=0.937,\ \hat\beta=0.934,$$

风险比 $e^{0.934}=2.545$，95% CI $(0.93,6.98)$。图 10.1 显示 Weibull 对阳性组的拟合**并不好**（曲线与 KM 估计有明显系统偏差）。

### 10.5.2 加入 Gamma 脆弱性

模型变为

$$h_i(t)=z_i\exp(\beta x_i)\lambda\gamma t^{\gamma-1},\qquad Z_i\sim\Gamma(\theta,\theta),$$

用 (10.23) 最大化。结果（书中）：

| 参数 | 估计 |
|---|---|
| $\hat\beta$ | 2.298 |
| 风险比 $e^{\hat\beta}$ | 9.95 |
| 95% CI | (0.86, 115.54) |
| $\hat\lambda$ | 0.00008 |
| $\hat\gamma$ | 1.9091 |
| 脆弱性方差 $\hat\theta^{-1}$ | 3.40 |

**三个必须读懂的现象**：

1. **风险比从 2.55 暴涨到 9.95**。为什么？因为现在的 $\beta$ 是**条件**风险比——它比较的是"具有**相同**脆弱性"的两位女性。无脆弱性模型估的是**边际**（总体平均）风险比，被异质性**稀释**了（向 1 靠拢）。这就是 10.3.4 节 $\psi^*(t)\to1$ 的逆向表述。
2. **置信区间从 (0.93, 6.98) 变成 (0.86, 115.54)**。区间宽了 16 倍。因为条件风险比只能靠"组内"信息估计，而每组只有 13/32 人，信息量骤减；同时 $\beta$ 与 $\theta$ 高度相关，不确定性互相放大。
3. **$\hat\gamma$ 从 0.937 变成 1.9091**。基线形状完全变了：从"风险递减"变成"风险递增"。这正是 10.3.3 节的机制——原来的递减是脆弱性造成的假象；一旦把脆弱性建模，基线就露出递增的真相。

> **这不是"模型变差了"**：图 10.5 显示，加入脆弱性后 Weibull 对**可观测**生存函数的拟合**明显改善**（与图 10.1 对比）。参数变多、区间变宽，换来的是**拟合的实质性改善**和**机制的正确分离**。

### 10.5.3 个体脆弱性与中位生存时间

用 $\hat z_i=(\hat\theta+\delta_i)/(\hat\theta+e^{\hat\beta x_i}\hat\lambda t_i^{\hat\gamma})$ 算出 45 个 $\hat z_i$（表 10.1）。要点：

- 阴性组 $\hat z_i$ 从 3.954（23 个月，事件）降到 0.103（224 个月，删失）；
- 阳性组从 4.147（5 个月，事件）降到 0.011（225 个月，删失）；
- **生存时间越短，$\hat z_i$ 越大**——这是选择效应的直接体现，也是 10.4.4 节提醒的"不要过度解释 $\hat z_i$"的原因。

由 (10.21) 算出的中位生存时间：

- 阴性组：**55–372 个月**；
- 阳性组：**16–355 个月**；
- 32 位阳性女性中，**18 位**的估计中位生存时间低于阴性组的**最小值**（55 个月）。

最后这个数字很有说服力：一旦允许个体脆弱性不同，两组的**个体层面**差异就不再是"整体平移"，而是**大量重叠**。这解释了为什么边际风险比只有 2.55 而条件风险比高达 9.95。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 10.3　经验贝叶斯收缩：$\hat z_i$ 如何被生存时间与事件状态决定</p>
    <p class="viz-sub">用书中例 10.2 的拟合值（$\hat\beta=2.298$、$\hat\lambda=8.36\times10^{-5}$、$\hat\gamma=1.9091$、$\hat\theta=0.294$）与真实的 45 个生存时间。横轴是生存时间，纵轴是 $\hat z_i$（对数刻度）。橙点是事件，蓝点是删失。虚线是 $\theta\to\infty$（无脆弱性）时的 $\hat z_i\equiv1$。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="fr-sh-th">假设的 $\theta$（方差 $1/\theta$）</label>
        <input type="range" id="fr-sh-th" min="0.1" max="3" step="0.05" value="0.294">
      </div>
      <div class="ctl">
        <label for="fr-sh-grp">显示</label>
        <select id="fr-sh-grp">
          <option value="both" selected>两组</option>
          <option value="neg">仅阴性</option>
          <option value="pos">仅阳性</option>
        </select>
      </div>
    </div>
    <div id="fr-chart3"></div>
    <div class="viz-readout" id="fr-read3"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fr-chart3");
    if (!host) return;
    var sT = document.getElementById("fr-sh-th");
    var sG = document.getElementById("fr-sh-grp");
    var read = document.getElementById("fr-read3");

    /* 书中表 10.1 的 45 个生存时间（时间, 事件, 组） */
    var NEG = [[23,1],[47,1],[69,1],[70,0],[71,0],[100,0],[101,0],[148,1],[181,1],
               [198,0],[208,0],[212,0],[224,0]];
    var POS = [[5,1],[8,1],[10,1],[13,1],[18,1],[24,1],[26,1],[26,1],[31,1],[35,1],
               [40,1],[41,1],[48,1],[50,1],[59,1],[61,1],[68,1],[71,1],[76,0],[105,0],
               [107,0],[109,0],[113,1],[116,0],[118,1],[143,1],[154,0],[162,0],[188,0],
               [212,0],[217,0],[225,0]];
    var BETA = 2.298, LAM = 8.36168e-5, GAM = 1.9091;

    function draw() {
      host.innerHTML = "";
      var th = +sT.value, mode = sG.value;
      var pts = [];
      function add(arr, x, col) {
        arr.forEach(function (d) {
          var t = d[0], del = d[1];
          var H0 = LAM * Math.pow(t, GAM);
          var z = (th + del) / (th + Math.exp(BETA * x) * H0);
          pts.push({ t: t, z: z, del: del, x: x, col: col });
        });
      }
      if (mode !== "pos") add(NEG, 0, "var(--series-1)");
      if (mode !== "neg") add(POS, 1, "var(--series-2)");

      var c = new Surv.Chart(host, {
        height: 340, xLabel: "生存时间 t（月）", yLabel: "脆弱性估计 ẑ（对数刻度）",
        xDomain: [0, 240], yDomain: [-2.2, 1.0], xTicks: 6, yTicks: 5,
        yTickValues: [-2, -1, 0, 1],
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return Math.pow(10, v).toFixed(2); }
      });
      c.setScales([0, 240], [-2.2, 1]).axes();
      c.hline(0, { color: "var(--ink-3)", dash: "4 4", label: "ẑ = 1（无脆弱性）" });

      [["var(--series-1)", false], ["var(--series-2)", true]].forEach(function (pair) {
        var col = pair[0], ev = pair[1];
        var arr = pts.filter(function (p) { return (p.del === 1) === ev; })
                     .map(function (p) { return [p.t, Math.log10(p.z)]; });
        if (arr.length) c.dots(arr, { color: col, r: 3.6, ring: false });
      });

      /* 理论曲线：固定 delta 与 x，画 z(t) */
      [[0, "var(--series-1)", "阴性·事件"], [1, "var(--series-2)", "阳性·事件"]].forEach(function (spec) {
        var x = spec[0], arr = [];
        for (var t = 3; t <= 240; t += 2) {
          arr.push([t, Math.log10((th + 1) / (th + Math.exp(BETA * x) * LAM * Math.pow(t, GAM)))]);
        }
        if (mode === "both" || (mode === "neg" && x === 0) || (mode === "pos" && x === 1))
          c.line(arr, { color: spec[1], width: 1.4, dash: "4 3", opacity: 0.75 });
      });

      var zmax = Math.max.apply(null, pts.map(function (p) { return p.z; }));
      var zmin = Math.min.apply(null, pts.map(function (p) { return p.z; }));
      var shrunk = pts.filter(function (p) { return Math.abs(Math.log(p.z)) < 0.05; }).length;
      read.innerHTML =
        '<div><span class="k">$\\hat z$ 范围</span> <b>' + zmin.toFixed(3) + ' – ' + zmax.toFixed(2) + '</b></div>' +
        '<div><span class="k">$|\\log\\hat z|<0.05$</span> <b>' + shrunk + ' / ' + pts.length + '</b> 人被"收缩"到 1 附近</div>' +
        '<div><span class="k">$\\theta$</span> <b>' + th.toFixed(2) + '</b>，方差 $1/\\theta=$ <b>' + (1 / th).toFixed(2) + '</b></div>' +
        '<div style="color:var(--ink-3)">把 $\\theta$ 拖大：所有点向 1 收拢（收缩增强）；拖小：点散开。虚线是固定 $\\delta=1$ 的理论曲线，它说明 <b>短生存时间本身就会给出大 $\\hat z$</b>，不必假定这个人真的更脆弱。</div>';
    }
    [sT, sG].forEach(function (s) { s.addEventListener("input", draw); });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

> **读图要点**：橙点（阳性、事件）整体在蓝点（阴性）之上，因为 $e^{\hat\beta}=9.95$ 把 $\hat z$ 压低了——同样的生存时间，阳性组的 $\hat z$ 只有阴性组的 $1/9.95$。这说明 $\hat z_i$ **不是**纯粹的"个体体质"度量，它混杂了协变量效应。把 $\theta$ 拖到 3，所有点被压向 1；拖到 0.1，点散开到三个数量级。

---

## 10.6 半参数脆弱性模型

### 10.6.1 惩罚偏对数似然

当 $h_0(t)$ **不指定**参数形式时（Cox 模型），(10.15) 不再是完全指定的似然，10.4 节的极大似然方法失效。目前软件中实现最广的做法，是最大化**偏对数似然 + 随机效应的对数密度**：

$$\log L_p(\beta,u)+\sum_{i=1}^n\log f(u_i), \tag{10.24}$$

其中偏对数似然是把第 3 章 (3.6) 中的 $\beta'x_i$ 替换为 $\beta'x_i+u_i$：

$$\log L_p(\beta,u)=\sum_{i=1}^n\delta_i\left\{\beta'x_i+u_i-\log\sum_{l\in R(t_i)}\exp(\beta'x_l+u_l)\right\}. \tag{10.25}$$

> **这不是真正的似然**：$u_i$ 是随机效应，正确做法是积分掉它。这里改为"给它一个惩罚项"，等价于对 $u_i$ 做**惩罚极大似然**（penalised ML），在数值上与"随机效应的 Laplace 近似"密切相关。因此 (10.24) 的最大值**不能**直接当作似然比统计量使用——这就是 10.7 节要引入"边际似然"的原因。

### 10.6.2 对数正态情形

$U_i\sim N(0,\sigma_u^2)$，密度代入 (10.24)：

$$\log L_p(\beta,u)-n\log\{\sigma_u\sqrt{2\pi}\}-\frac{1}{2\sigma_u^2}\sum_{i=1}^n u_i^2. \tag{10.26}$$

由于 (10.26) 只用来估 $\beta$ 与 $u$，**只含 $\sigma_u^2$ 的常数项可以省略**：

$$\log L_{pen}(\beta,u,\sigma_u^2)=\log L_p(\beta,u)-\frac{1}{2\sigma_u^2}\sum_{i=1}^n u_i^2. \tag{10.27}$$

这就是**惩罚偏对数似然**：第二项对偏离 0 的 $u_i$ 施加惩罚，$\sigma_u^2$ 控制惩罚的强度（方差小 → 惩罚重 → $u_i$ 被压向 0）。

$\sigma_u^2$ 本身怎么估？用**边际似然**的 Laplace 近似：

$$\log L_m(\hat\beta,\sigma_u^2)=\log L_{pen}(\hat\beta,\hat u,\sigma_u^2)-\frac12\log(\sigma_u^{2n})-\frac12\log|I_u|, \tag{10.28}$$

其中 $I_u$ 是 $u$ 的观测信息矩阵。前两项来自 Laplace 近似对积分的修正。**比较模型时用的是 $-2\log L_m$，不是 $-2\log L_{pen}$。**

### 10.6.3 Gamma 情形

$Z_i\sim\Gamma(\theta,\theta)$，$u_i=\log z_i$ 服从 exp-gamma。由 (10.6)：

$$\log L_p(\beta,u)+n\theta\log\theta-n\log\Gamma(\theta)-\theta\sum_{i=1}^n(e^{u_i}-u_i).$$

略去只含 $\theta$ 的项：

$$\log L_{pen}(\beta,u,\theta)=\log L_p(\beta,u)-\theta\sum_{i=1}^n\{e^{u_i}-u_i\}. \tag{10.29}$$

注意惩罚项 $\theta\sum(e^{u_i}-u_i)$ **不对称**：$e^{u_i}$ 对正的 $u_i$ 增长极快，所以"高脆弱"比"低脆弱"受罚更重。这与 Gamma 分布右偏的形状一致。

$\theta$ 的估计用 Therneau–Grambsch 的边际对数似然：

$$\begin{aligned}
\log L_m(\hat\beta,\theta)=&\log L_{pen}(\hat\beta,\hat u,\theta)+n\theta(1+\log\theta)\\
&-\sum_{i=1}^n\left\{(\theta+\delta_i)\log(\theta+\delta_i)-\log\frac{\Gamma(\theta+\delta_i)}{\Gamma(\theta)}\right\}.
\end{aligned} \tag{10.30}$$

**关键的可比性技巧**：当 $1/\theta\to0$ 时，(10.30) 趋于

$$\log L_p(\hat\beta)-\sum_{i=1}^n\delta_i.$$

所以为了让"有脆弱性"与"无脆弱性"的边际似然可比，要把事件总数 $\sum\delta_i$ **加回** $\log L_m$。这就是书中反复强调的"Gamma 情形要加 $d$"的由来。

> **为什么两种情形的处理不同**：对数正态的 $u$ 密度在 $u=0$ 处取有限值，积分退化时没有额外的常数；Gamma 的 $u$ 密度在退化时产生 $-\sum\delta_i$ 的偏移。**这不是数学上的美学问题，而是会让模型比较的 $\chi^2$ 统计量偏移一个常数**——加错了，结论就会错。

---

## 10.7 含脆弱性模型的比较

### 10.7.1 边界上的检验

比较含/不含脆弱性的模型，看 $-2\log\hat L$ 的下降。但这里有一个**微妙而重要**的问题：

> 原假设是 $H_0:\var(Z)=0$。而方差**不能为负**，所以 0 是参数空间的**边界**。

标准似然比理论要求原假设落在参数空间的**内部**。在边界上，零分布不再是 $\chi_1^2$，而是

$$0.5(\chi_0^2+\chi_1^2),$$

即"一半概率取 0，一半概率取 $\chi_1^2$"的混合分布。因此：

$$\boxed{\text{正确的 P 值} = \tfrac12\times\chi_1^2\text{ 给出的 P 值}}$$

这就是书中反复出现的"P 值减半"规则。

**两个后果**：

1. 直接用 $\chi_1^2$ 的 P 值是**保守**的（偏大），会**低估**脆弱性的显著性；
2. 若观测到的下降量很大或很小，两种口径的结论一致；只有在**临界**情形（比如 $P=0.06$ vs $0.03$）才需要精确处理，此时可用 **bootstrap**：有放回重抽 $n$ 个生存时间，重拟合，得到方差估计的分布，取 2.5%/97.5% 分位数作为区间。

### 10.7.2 例 10.3：肺移植登记患者的生存

**数据**：2004 年英国登记等待肺移植的 196 位患者，123 人死亡。协变量：登记时年龄、性别、BMI、原发疾病（纤维化 / COPD / 化脓性疾病 / 其他）。生存从登记日算到死亡，在退出名单、最后随访或 2012-04-30 删失。

**Weibull 模型的结果**（表 10.3 的核心）：

| | 无脆弱性 | 对数正态 | Gamma |
|---|---|---|---|
| $-2\log\hat L$ | 2043.73 | 2026.85 | 2023.69 |
| 下降量 | — | 16.88 | 20.04 |
| $\widehat{\var}(u_i)$ | — | 2.254 | 10.19 |
| $\widehat{\var}(z_i)$ | — | 81.20 | 3.015 |

三个要点：

1. **两种脆弱性都高度显著**（$P<0.001$，按 $\chi_1^2$ 算；按混合分布更显著）；
2. **Gamma 的拟合略好**（2023.69 < 2026.85），所以书中倾向 Gamma；
3. **$\var(u)$ 与 $\var(z)$ 不能直接比较**。对数正态的 $\var(z)=81.20$ 与 Gamma 的 $\var(z)=3.015$ 差 27 倍，但这不是"对数正态的异质性更大"——因为两者的 $u$ 尺度不同（$u=\log z$，对数正态的 $u$ 方差 2.254，Gamma 的 $u$ 方差 10.19）。**比较异质性要在同一个尺度上**。

**Cox 模型的结果**（表 10.4）：

| | 无脆弱性 | 对数正态 | Gamma |
|---|---|---|---|
| $-2\log\hat L_m$ | 1159.10 | 1157.48 | 1153.31 |
| 下降量 | — | 1.62 ($P=0.203$) | 5.80 ($P=0.016$) |

**结论完全反转**：在半参数模型下，对数正态脆弱性**不显著**，Gamma 才勉强显著。书中给出的解释是：**Cox 模型本身已经吸收了更多变异**（因为它不强制 Weibull 形状），留给脆弱性的残余异质性更少。这也是一个重要的方法学教训：

> 脆弱性的显著性**依赖于基线风险的设定**。同一个数据集，Weibull 下 $P<0.001$，Cox 下 $P=0.016$。报告时必须说明基线模型。

**表 10.3 的另一个规律**：加入脆弱性后，**所有系数的绝对值都变大、标准误也都变大**。这与例 10.2 的机制相同——条件效应比边际效应强，但信息更少。不过，关于"哪个因素重要"的**定性结论不变**：只有原发疾病显著，COPD 的死亡风险低于其他疾病。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 10.4　两种脆弱性分布：同一个 $z$，不同的 $u$</p>
    <p class="viz-sub">用例 10.3 的拟合值：对数正态 $\hat\sigma_u^2=2.254$，Gamma $\hat\theta^{-1}=3.015$（即 $\hat\theta=0.3317$）。左图是 $z$ 的密度（书中图 10.8），右图是 $u=\log z$ 的密度（书中图 10.7）。切换"横轴尺度"看两张图如何对应。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="fr-dens">横轴</label>
        <select id="fr-dens">
          <option value="z" selected>脆弱性 z</option>
          <option value="u">随机效应 u = log z</option>
        </select>
      </div>
      <div class="ctl">
        <label for="fr-dens-xmax">z 的上限</label>
        <input type="range" id="fr-dens-xmax" min="2" max="12" step="0.5" value="5">
      </div>
    </div>
    <div id="fr-chart4"></div>
    <div class="viz-readout" id="fr-read4"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fr-chart4");
    if (!host) return;
    var sel = document.getElementById("fr-dens");
    var sX = document.getElementById("fr-dens-xmax");
    var read = document.getElementById("fr-read4");

    var SU2 = 2.254, TH = 1 / 3.015;
    var lgnorm = Math.log(SU2);          /* log(sigma_u) */
    var su = Math.sqrt(SU2);

    function lgamma(x) {
      /* Lanczos 近似 */
      var g = [76.18009172947146, -86.50532032941677, 24.01409824083091,
               -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5];
      var y = x, tmp = x + 5.5;
      tmp -= (x + 0.5) * Math.log(tmp);
      var ser = 1.000000000190015;
      for (var j = 0; j < 6; j++) ser += g[j] / ++y;
      return -tmp + Math.log(2.5066282746310005 * ser / x);
    }

    function draw() {
      host.innerHTML = "";
      var mode = sel.value;
      var xmax = +sX.value;
      var N = 300, ptsL = [], ptsG = [];
      var yDom, xDom, xlab, ylab;

      if (mode === "z") {
        xDom = [0, xmax]; xlab = "脆弱性 z"; ylab = "密度 f(z)";
        yDom = [0, 1.2];
        for (var i = 0; i <= N; i++) {
          var z = 1e-4 + (xmax - 1e-4) * i / N;
          var fl = Math.exp(-Math.pow(Math.log(z), 2) / (2 * SU2)) / (z * su * Math.sqrt(2 * Math.PI));
          var fg = Math.exp(TH * Math.log(TH) + (TH - 1) * Math.log(z) - TH * z - lgamma(TH));
          if (fl <= 1.199) ptsL.push([z, fl]);
          /* Gamma 在 z→0 发散；超过绘图区就停笔，让曲线明确"冲出"顶边 */
          if (fg <= 1.199) ptsG.push([z, fg]);
        }
      } else {
        xDom = [-8, 5]; xlab = "随机效应 u = log z"; ylab = "密度 f(u)";
        for (var j = 0; j <= N; j++) {
          var u = xDom[0] + (xDom[1] - xDom[0]) * j / N;
          var fl2 = Math.exp(-u * u / (2 * SU2)) / (su * Math.sqrt(2 * Math.PI));
          var e = Math.exp(u);
          var fg2 = Math.exp(TH * Math.log(TH) + TH * u - TH * e - lgamma(TH));
          ptsL.push([u, fl2]); ptsG.push([u, fg2]);
        }
        yDom = [0, 0.75];
      }

      var c = new Surv.Chart(host, {
        height: 340, xLabel: xlab, yLabel: ylab,
        xDomain: xDom, yDomain: yDom,
        xTicks: 6, yTicks: 5,
        xFormat: function (v) { return mode === "z" ? v.toFixed(1) : v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      c.setScales(xDom, yDom).axes();
      c.area(ptsL, { color: "var(--series-1)", opacity: 0.10 });
      c.area(ptsG, { color: "var(--series-2)", opacity: 0.10 });
      c.line(ptsL, { color: "var(--series-1)", width: 2.2 });
      c.line(ptsG, { color: "var(--series-2)", width: 2.2, dash: "6 3" });

      if (mode === "z") {
        c.vline(1, { color: "var(--ink-3)", dash: "3 4", label: "z=1" });
        c.label(xmax * 0.97, 0.30, "对数正态", { color: "var(--series-1)", anchor: "end" });
        c.label(xmax * 0.97, 0.16, "Gamma", { color: "var(--series-2)", anchor: "end" });
        c.label(xmax * 0.12, 1.10, "Gamma 在 z→0 处发散（曲线冲出顶边）",
                { color: "var(--series-2)", anchor: "start", dy: 0 });
      } else {
        c.vline(0, { color: "var(--ink-3)", dash: "3 4", label: "u=0" });
        c.label(-1.0, 0.62, "对数正态", { color: "var(--series-1)", anchor: "end" });
        c.label(-1.0, 0.50, "exp-gamma", { color: "var(--series-2)", anchor: "end" });
      }

      var eL = Math.exp(SU2 / 2), vL = Math.exp(SU2) * (Math.exp(SU2) - 1);
      var dig = digamma(TH) - Math.log(TH), tri = trigamma(TH);
      read.innerHTML =
        '<div><span class="k">对数正态</span> $\\E(Z)=$ <b>' + eL.toFixed(2) + '</b>，$\\var(Z)=$ <b>' + vL.toFixed(1) +
        '</b>；$\\var(U)=$ <b>' + SU2.toFixed(3) + '</b></div>' +
        '<div><span class="k">Gamma</span> $\\E(Z)=$ <b>1.00</b>，$\\var(Z)=$ <b>' + (1 / TH).toFixed(3) +
        '</b>；$\\var(U)=$ <b>' + tri.toFixed(2) + '</b>，$\\E(U)=$ <b>' + dig.toFixed(2) + '</b></div>' +
        '<div style="color:var(--ink-3)">左图（z 尺度）：Gamma 在 $z\\to0$ 处发散，对数正态单峰；但 $z>0.2$ 时两者很接近。右图（u 尺度）：exp-gamma 右偏、众数在 0，均值 −2.05，这正是它方差远大于对数正态的原因。</div>';
    }

    function digamma(x) {
      var r = 0;
      while (x < 6) { r -= 1 / x; x += 1; }
      var f = 1 / (x * x);
      return r + Math.log(x) - 0.5 / x - f * (1 / 12 - f * (1 / 120 - f * (1 / 252 - f * (1 / 240 - f / 132))));
    }
    function trigamma(x) {
      var r = 0;
      while (x < 6) { r += 1 / (x * x); x += 1; }
      var f = 1 / (x * x);
      return r + 1 / x + f / 2 + f / x * (1 / 6 - f * (1 / 30 - f * (1 / 42 - f / 30)));
    }

    [sel, sX].forEach(function (s) { s.addEventListener("input", draw); });
    sel.addEventListener("change", function () { sX.disabled = sel.value === "u"; });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

> **读图要点**：在 $z$ 尺度上，两条密度在 $z>0.2$ 之后几乎重合，但 Gamma 在 $z\to0$ 处发散、对数正态趋于 0。在 $u$ 尺度上，差异就一目了然：exp-gamma 严重右偏，均值 −2.05，方差 10.19；正态对称，均值 0，方差 2.25。**"同一个 $z$ 分布"在两种尺度上看起来完全不同**——这就是为什么表 10.3 里 $\var(z)$ 与 $\var(u)$ 的数值不能混着比较。

---

## 10.8 共享脆弱性模型

### 10.8.1 模型与似然

设 $g$ 组，第 $i$ 组有 $n_i$ 个个体。第 $i$ 组第 $j$ 个个体的风险为

$$h_{ij}(t)=z_i\exp(\beta'x_{ij})h_0(t), \tag{10.31}$$

其中 $z_i$ 是**组内所有个体共享**的脆弱性。等价地 $h_{ij}(t)=\exp(\beta'x_{ij}+u_i)h_0(t)$，$u_i=\log z_i$。

给定 $z_i$，第 $i$ 组的似然为

$$L_i(\beta)=\prod_{j=1}^{n_i}h_{ij}(t_{ij})^{\delta_{ij}}S_{ij}(t_{ij}),$$

对 $u_i$ 积分：

$$L(\beta)=\prod_{i=1}^g\int_{-\infty}^{\infty}L_i(\beta)f(u_i)\dd u_i.$$

**Gamma 情形有闭合形式**。令 $d_i=\sum_j\delta_{ij}$ 为第 $i$ 组的事件数，则

$$\prod_{j=1}^{n_i}\{e^{\beta'x_{ij}}h_0(t_{ij})\}^{\delta_{ij}}
\cdot\frac{\theta^\theta\Gamma(\theta+d_i)}{\Gamma(\theta)\{\theta+\sum_j e^{\beta'x_{ij}}H_0(t_{ij})\}^{\theta+d_i}},$$

对数似然

$$\begin{aligned}
\log L(\beta)=\sum_{i=1}^g&\{\log\Gamma(\theta+d_i)-\log\Gamma(\theta)-d_i\log\theta\}\\
&-\sum_{i=1}^g(\theta+d_i)\log\left[1+\theta^{-1}\sum_{j=1}^{n_i}e^{\beta'x_{ij}}H_0(t_{ij})\right]\\
&+\sum_{i=1}^g\sum_{j=1}^{n_i}\delta_{ij}[\beta'x_{ij}+\log h_0(t_{ij})].
\end{aligned}$$

**组脆弱性的估计**与个体情形完全平行：

$$\hat z_i=\frac{\hat\theta+d_i}{\hat\theta+\sum_{j=1}^{n_i}\exp(\hat\beta'x_{ij})\hat H_0(t_{ij})},\qquad
\se(\hat z_i)=\frac{\hat z_i}{\hat\theta+d_i}.$$

> **与个体情形的唯一区别**：把 $\delta_i$（0/1）换成 $d_i$（组内事件数），把对 $i=1..n$ 的求和换成对 $i=1..g$ 的求和。**逻辑完全一样**：事件多的组被估为更脆弱，但分母里的累积风险会抵消"随访长"带来的假象。

### 10.8.2 例 10.4：肾移植后的移植物生存

**数据**：某年全部肾移植，434 例移植、270 位捐献者（106 位捐一个肾，164 位捐两个）。结局是移植物生存（移植物失效或在移植物有功能状态下死亡，取较早者）。协变量：受者年龄、糖尿病状态、冷缺血时间 CIT。**捐献者作为共享脆弱性**。

**结果**：

| | 无脆弱性 | 对数正态 | Gamma |
|---|---|---|---|
| $-2\log\hat L$ | 831.87 | 831.46 | 831.51 |
| 下降量 | — | 0.41 ($P=0.52$) | ~0.36 |

**结论：没有证据表明存在捐献者效应。** 而且三个模型的系数几乎相同（年龄 0.019，SE 0.010；糖尿病与 CIT 不显著）。这是一个**阴性结果**的范例：即便在理论上"同一捐献者的两个肾应该相关"，数据也不支持。书中还指出，Weibull 版本给出几乎相同的结果。

> **为什么这个阴性结果重要**：它说明共享脆弱性模型不是"总能找到显著性"的机器。当组内相关很弱时，$\hat\theta$ 会趋于很大的值（方差趋于 0），模型自动退化为普通 Cox。**这正是一个好模型该有的行为。**

### 10.8.3 用 R 拟合：一个可运行的类比

书中用 `parfm`、`coxme`、`coxph + frailty.gamma` 等。本教程的环境没有 `parfm`/`coxme`，但 `survival` 包自带 `frailty.gamma()` 与 `frailty.gaussian()`，并且自带 `kidney` 数据（38 位患者、76 条观测，按患者聚类）——这是共享脆弱性的标准教学数据。

```r
library(survival)
# kidney：time 是感染时间，status 是事件，id 是患者
m0 <- coxph(Surv(time, status) ~ age + sex, data = kidney, ties = "breslow")
m1 <- coxph(Surv(time, status) ~ age + sex + frailty.gamma(id),
            data = kidney, ties = "breslow")
summary(m1)
```

本教程实际运行的结果（R 4.6.0，survival 3.8-6）：

| | 无脆弱性 | Gamma 共享脆弱性 |
|---|---|---|
| age 系数 (SE) | 0.0022 (0.0092) | 0.0055 (0.0118) |
| sex 系数 (SE) | −0.821 (0.299) | −1.557 (0.456) |
| 脆弱性检验 | — | $\chi^2=22.33$，$P=0.045$ |
| $\widehat{\var}(z)$（R 报告值） | — | 0.397 |
| 书中参数 $\hat\theta=1/\widehat{\var}(z)$ | — | 2.517 |
| $\var(u)=\Psi'(\hat\theta)$ | — | 0.486 |
| Kendall's $\tau$ | — | 0.166 |

**读法**：加入共享脆弱性后，`sex` 的系数从 −0.82 变成 −1.56（绝对值几乎翻倍），标准误从 0.30 变成 0.46（增大约 50%）——与例 10.2、10.3 的方向完全一致（条件效应更强、信息更少）。$\widehat{\var}(z)=0.397$ 是中等程度的组间异质性；换算成书中的 Gamma 参数是 $\hat\theta=2.517$，对应 Kendall's $\tau=0.166$，即同一患者两次感染时间呈弱到中等的正相关。`frailty.gamma(id)` 那一行的 $\chi^2$ 检验是"无脆弱性"的 Wald 检验，$P=0.045$ 处于临界。

> **⚠ 软件参数化陷阱**：`survival::frailty.gamma()` 打印的 "Variance of random effect" 是 $\var(z)$，也就是书中的 $1/\theta$，**不是** $\theta$。本教程用模拟验证过这一点：生成 $\var(z)=0.5$ 的 Gamma 脆弱性数据（600 组、1200 条记录），`coxph` 报告 0.522，而不是 2。若直接把 R 的输出当 $\theta$ 代入 $\tau=(1+2\theta)^{-1}$，会得到 $\tau=0.557$——**错了一个量级的方向**。Gaussian 情形则相反：`frailty.gaussian()` 报告的是 $\var(u)$，与书中的 $\sigma_u^2$ 同尺度（本数据 $\widehat{\var}(u)=0.551$）。

> **注意**：`kidney` 的 `id` 是**患者**，每位患者有 1–2 次感染记录，所以这是"同一患者的重复事件"意义上的共享脆弱性，与例 10.4 的"同一捐献者的两个肾"结构相同。**但数据本身不同**，这里的数字不能与表 10.6 对照，只用于演示方法。

### 10.8.4 相依性度量与 Kendall's $\tau$

共享脆弱性模型的一个副产品是**组内事件时间的相依性**。在 Gamma 情形下，Kendall 秩相关系数有简单形式：

$$\tau=\frac{1}{1+2\theta}. \tag{10.8 节}$$

- $\theta\to\infty$（无脆弱性）：$\tau\to0$；
- $\theta\to0$（极强异质性）：$\tau\to1$。

它的好处是取值范围在 $(0,1)$，且**不依赖基线风险**，因此可以跨模型比较"组内相关有多强"。

> **为什么是 $\tau$ 而不是普通相关系数**：生存时间有删失，普通 Pearson 相关无法定义（删失值不知道真实大小）。Kendall's $\tau$ 只依赖**顺序**，可以用可比较的配对来估计，因此在生存数据中更稳健。

---

## 10.9 脆弱性建模的其他方面

### 10.9.1 模型检查

1. **可观测生存函数 vs KM**：像例 10.2 那样，把 (10.12) 的 $\hat S^*(t)$ 叠在 KM 上。这是 Gamma 情形特有的便利——其他分布只能数值计算。
2. **与 Cox 基线比较**：把 Cox 模型（同样协变量）的基线生存函数，与"所有协变量取 0"的个体的可观测生存函数比较。
3. **脆弱性分布的选择**：Gamma 与对数正态只是两种可能。**PVF（power variance function）分布**把两者作为特例：

$$\E(Z)=\delta\theta^{\alpha-1},\qquad \var(Z)=\delta(1-\alpha)\theta^{\alpha-2},\qquad 0<\alpha\le1.$$

取 $\delta=\theta^{1-\alpha}$ 得均值 1、方差 $(1-\alpha)/\theta$。$\alpha=0$ 退化为 Gamma，$\alpha=0.5$ 为逆高斯。**检验 $\alpha$ 的取值就是在检验分布族**。
4. **敏感性分析**：把参数模型与半参数模型的风险比放在一起看。例 10.3 已经显示，两者的结论可以不同。

### 10.9.2 相关脆弱性

共享脆弱性假设组内 $z_i$ **完全相同**。更强的推广是"**相关但不相同**"：配对器官、双生子。

$$h_{ij}(t)=z_{ij}\exp(\beta'x_{ij})h_0(t),\qquad j=1,2,$$

对 $(Z_{i1},Z_{i2})$ 用二元分布。对数正态情形可取二元正态 $U_{ij}=\log Z_{ij}$，$\mathrm{corr}(U_{i1},U_{i2})=\rho$。这种模型可用似然、惩罚似然或 MCMC（第 16 章）拟合。

### 10.9.3 数值问题

脆弱性模型 = **数值积分 + 最优化**，因此对初值与参数尺度极其敏感。书中给出四条实用建议：

1. **好的初值**：先拟合无脆弱性模型，用其估计作初值，脆弱性方差初值取小；
2. **换时间尺度**：例 10.3 中 Weibull 尺度参数 $\lambda\approx0.0003$，与其他参数差 4 个数量级，导致不收敛。把天数换成月（除以 30.44）或年（除以 365.25）通常就能收敛；
3. **重参数化**：用 $\lambda'=10000\lambda$，或用 $\omega=\log\sigma_u^2$ 代替 $\sigma_u^2$；
4. **调整数值积分与收敛准则**：增加求积节点、放宽容差、改用不同的优化器。

> **本教程的复现经验**：在例 10.2 的复算中，直接对 $(\beta,\lambda,\gamma,\theta)$ 用 BFGS，若不对 $\lambda$ 做尺度变换，有限差分步长会落在机器精度之外，导致"non-finite finite-difference value"。解决办法是**在对数尺度上参数化** $(\beta,\log\lambda,\log\gamma,\log\theta)$——这正是书中"重参数化"建议的具体实现。

### 10.9.4 与第 11、12、13 章的关系

- **第 11 章（非比例风险）**：脆弱性产生的 $\psi^*(t)$ 衰减，是"非比例风险"的一种**机制性**解释。若真实机制是脆弱性，拟合时变系数只是描述现象。
- **第 12 章（竞争风险）**：竞争风险中的**病因特异性风险**与**亚分布风险**的关系，与本章"条件 vs 边际"的关系结构相同。
- **第 13 章（多重事件）**：同一患者的重复事件，正是共享脆弱性的天然应用；AG 与 PWP 模型可以看作"用稳健标准误处理组内相关"的另一种路线。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 10.1　书中，10.2 节</div>
<div>
写出 (10.2) 与 (10.3)，说明 $z_i$、$u_i$ 的取值范围，以及 $z_i=1$、$u_i=0$ 各自的含义。为什么说 (10.3) 是"线性预测子里的随机效应"？
</div>
<details><summary>展开答案</summary>
<div>
(10.2)：$h_i(t)=z_i\exp(\beta'x_i)h_0(t)$，$z_i>0$。(10.3)：$h_i(t)=\exp(\beta'x_i+u_i)h_0(t)$，$u_i\in\mathbb{R}$，$u_i=\log z_i$。

$z_i=1$ 与 $u_i=0$ 都表示"无脆弱性"，模型退回 (10.1)。区别在于尺度：$z$ 是乘性因子，$u$ 是可加项。

(10.3) 中 $\beta'x_i+u_i$ 整体是线性预测子，$u_i$ 是加在其中的随机效应——这与广义线性混合模型的固定部分 + 随机部分结构完全一致。取对数后，乘性脆弱性变成加性随机效应，这正是"混合模型"视角的来源。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.2　书中，10.2.1 节</div>
<div>
设 $U\sim N(0,\sigma_u^2)$，$Z=e^U$。证明 (10.4) 与 (10.5)。若 $\sigma_u^2=2.254$，求 $\E(Z)$ 与 $\var(Z)$，并与书中"3.09 与 81.20"比较。
</div>
<details><summary>展开答案</summary>
<div>
$\E(Z)=\E(e^U)=e^{\sigma_u^2/2}$（正态的矩母函数在 $t=1$ 处取值）。

$\var(Z)=\E(Z^2)-\{\E(Z)\}^2=e^{2\sigma_u^2}-e^{\sigma_u^2}=e^{\sigma_u^2}(e^{\sigma_u^2}-1)$。

代入 $\sigma_u^2=2.254$：$\E(Z)=e^{1.127}=3.086$；$\var(Z)=e^{2.254}(e^{2.254}-1)=9.527\times8.527=81.21$。与书中 3.09、81.20 一致（舍入差异）。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.3　书中，10.2.1 节</div>
<div>
为什么 $U\sim N(0,\sigma_u^2)$ 只保证 $Z$ 的**中位数**为 1，而不保证均值为 1？若想让均值为 1，应取什么分布？书中为什么说这种设定"不常用"？
</div>
<details><summary>展开答案</summary>
<div>
$Z=e^U$ 是单调变换，所以中位数满足 $\mathrm{med}(Z)=e^{\mathrm{med}(U)}=e^0=1$。但期望不是单调变换下的不变量：$\E(e^U)=e^{\sigma_u^2/2}>1$。

要让均值为 1，取 $U\sim N(-\sigma_u^2/2,\sigma_u^2)$，则 $\E(e^U)=\exp(-\sigma_u^2/2+\sigma_u^2/2)=1$。

书中说"不常用"的理由：这样设定后，$z=1$（无脆弱性）不再对应分布的**中心**（中位数变成 $e^{-\sigma_u^2/2}<1$），"无脆弱性"的解释变得不自然。而且 $\sigma_u^2$ 同时控制均值位置与离散度，参数解释更复杂。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.4　书中，10.2.1 节</div>
<div>
用 R 验证 $\theta=1/3.015$ 时 $\Psi(\theta)-\log\theta=-2.045$、$\Psi'(\theta)=10.188$。解释为什么 exp-gamma 的方差远大于对数正态的 $\sigma_u^2=2.254$。
</div>
<details><summary>展开答案</summary>
<div>
```r
th <- 1/3.015
digamma(th) - log(th)   # -2.045252
trigamma(th)            # 10.18769
```

原因：Gamma 脆弱性在 $z\to0$ 处密度发散（$\theta<1$ 时），意味着有相当一部分个体的 $z$ 非常接近 0，即 $u=\log z\to-\infty$。这些极端负值把 $u$ 的方差拉得很大。对数正态在 $z\to0$ 处密度趋于 0，没有这种"左尾堆积"。**两者对 $z$ 的右尾描述相似，但对左尾的处理截然不同**，这就是方差差异的来源。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.5　书中，10.3 节</div>
<div>
从 (10.10) 出发，完整推出 Gamma 脆弱性的 (10.12) 与 (10.13)。指出哪一步用了 Gamma 函数的定义。
</div>
<details><summary>展开答案</summary>
<div>
$$S_i^*(t)=\int_0^\infty e^{-z_i A}\frac{\theta^\theta z_i^{\theta-1}e^{-\theta z_i}}{\Gamma(\theta)}\dd z_i,\qquad A=e^{\beta'x_i}H_0(t).$$

合并指数：$e^{-(\theta+A)z_i}$。令 $y=(\theta+A)z_i$，$\dd z_i=\dd y/(\theta+A)$：

$$S_i^*=\frac{\theta^\theta}{\Gamma(\theta)(\theta+A)^\theta}\int_0^\infty y^{\theta-1}e^{-y}\dd y.$$

**最后一步用了 Gamma 函数的定义** $\int_0^\infty y^{\theta-1}e^{-y}\dd y=\Gamma(\theta)$，于是

$$S_i^*=\frac{\theta^\theta}{(\theta+A)^\theta}=\left(1+\frac{A}{\theta}\right)^{-\theta}=\{1+\theta^{-1}e^{\beta'x_i}H_0(t)\}^{-\theta}.$$

对 $\log S_i^*=-\theta\log(1+\theta^{-1}A)$ 求导：

$$h_i^*=-\frac{\dd}{\dd t}\log S_i^*=\theta\cdot\frac{\theta^{-1}\dd A/\dd t}{1+\theta^{-1}A}=\frac{e^{\beta'x_i}h_0(t)}{1+\theta^{-1}e^{\beta'x_i}H_0(t)}.$$
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.6　书中，10.3.1 节</div>
<div>
设 $h_0(t)=\lambda$ 为常数，无协变量。证明 $h^*(t)=\theta\lambda/(\theta+\lambda t)$，并求 $h^*(0)$、$h^*(\infty)$ 与半衰时间（$h^*$ 降到 $\lambda/2$ 的时刻）。
</div>
<details><summary>展开答案</summary>
<div>
由 (10.13) 取 $e^{\beta'x}=1$、$H_0=\lambda t$：$h^*(t)=\lambda/(1+\lambda t/\theta)=\theta\lambda/(\theta+\lambda t)$。

$h^*(0)=\lambda$；$t\to\infty$ 时 $h^*\to0$。

半衰：$\theta\lambda/(\theta+\lambda t)=\lambda/2\Rightarrow 2\theta=\theta+\lambda t\Rightarrow t=\theta/\lambda$。

注意半衰时间与 $\lambda$ 成反比、与 $\theta$ 成正比：基线风险越高，衰减越快（因为风险集消耗得快）；脆弱性方差越大（$\theta$ 小），衰减越慢（因为异质性持续存在）。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.7　书中，10.3.1 节</div>
<div>
对 Weibull 基线 $h_0(t)=\lambda\gamma t^{\gamma-1}$，求可观测风险 $h^*(t)$ 的峰值位置，并证明 $\gamma\le1$ 时无峰（单调递减）。
</div>
<details><summary>展开答案</summary>
<div>
$$h^*(t)=\frac{\theta\lambda\gamma t^{\gamma-1}}{\theta+\lambda t^\gamma}.$$

$$\frac{\dd}{\dd t}\log h^*=\frac{\gamma-1}{t}-\frac{\lambda\gamma t^{\gamma-1}}{\theta+\lambda t^\gamma}=0.$$

乘以 $t(\theta+\lambda t^\gamma)$：$(\gamma-1)(\theta+\lambda t^\gamma)-\lambda\gamma t^\gamma=0$，即 $\theta(\gamma-1)=\lambda t^\gamma$，故

$$t_{\text{peak}}=\left(\frac{\theta(\gamma-1)}{\lambda}\right)^{1/\gamma}.$$

$\gamma>1$ 时 $t_{\text{peak}}>0$ 且有限，存在内点极大；$\gamma\le1$ 时方程无正解，$h^*$ 单调递减（$\gamma=1$ 时退化为 $h^*=\theta\lambda/(\theta+\lambda t)$）。

二阶导在 $t_{\text{peak}}$ 处为负，确认为极大。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.8　书中，10.3.2 节</div>
<div>
推导 (10.14)，并证明 $\psi^*(0)=e^\beta$、$\psi^*(\infty)=1$、且 $\psi^*(t)$ 在 $\beta\ne0$ 时严格单调。若 $e^\beta=3$、$\theta=2$、$H_0(t)=t^3$，求 $\psi^*(t)=2$ 的时刻。
</div>
<details><summary>展开答案</summary>
<div>
$$\psi^*(t)=\frac{e^\beta h_0/(1+\theta^{-1}e^\beta H_0)}{h_0/(1+\theta^{-1}H_0)}=\frac{1+\theta^{-1}H_0}{1+\theta^{-1}e^\beta H_0}e^\beta.$$

$H_0(0)=0\Rightarrow\psi^*(0)=e^\beta$。$H_0\to\infty$ 时分子分母同阶，比值 $\to e^\beta\cdot(1/e^\beta)=1$。

单调性：令 $x=\theta^{-1}H_0>0$，$g(x)=(1+x)/(1+e^\beta x)$，$g'(x)=(1-e^\beta)/(1+e^\beta x)^2$。$\beta>0$ 时 $g'<0$（递减），$\beta<0$ 时 $g'>0$（递增）。两种情形都**朝 1 靠拢**。

数值：$(1+t^3/2)/(1+3t^3/2)\times3=2$，即 $3(1+0.5t^3)=2(1+1.5t^3)$，$3+1.5t^3=2+3t^3$，$1=1.5t^3$，$t^3=2/3$，$t=0.874$。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.9　书中，10.4.1 节</div>
<div>
写出 (10.17)/(10.18)，并说明为什么不能把 $u_i$ 当作固定参数直接估计（提示：incidental parameters）。
</div>
<details><summary>展开答案</summary>
<div>
(10.17)：$\prod_i\int\{h_i(t_i)\}^{\delta_i}S_i(t_i)f(u_i)\dd u_i$。(10.18) 是 $z_i$ 版本。

若把 $u_i$ 当固定参数，模型有 $p+n$ 个参数，而 $n\to\infty$。每个 $u_i$ 只由**一个**观测 $t_i$ 提供信息，估计的方差不会随 $n$ 增大而缩小（每个参数的信息量固定）。更严重的是，$\beta$ 与 $u_i$ 不可分（$u_i$ 可以吸收任何个体层面的偏差），导致 $\hat\beta$ 不一致——这就是 Neyman–Scott 的 incidental parameters problem。

积分掉 $u_i$ 后，参数个数固定为 $p+1$（$\beta$ 加方差），$\hat\beta$ 才有一致性。代价是需要数值积分或闭合形式（Gamma）。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.10　书中，10.4.3 节</div>
<div>
从 (10.18) 出发推出 Gamma 情形的 (10.23)。说明 $\delta_i$ 在式中出现的两个位置，以及各自的含义。
</div>
<details><summary>展开答案</summary>
<div>
代入 $h_i=z_ie^{\beta'x_i}h_0$、$S_i=e^{-z_ie^{\beta'x_i}H_0}$、$f(z)=\theta^\theta z^{\theta-1}e^{-\theta z}/\Gamma(\theta)$：

被积函数 $\propto z^{\theta+\delta_i-1}\exp\{-[\theta+e^{\beta'x_i}H_0(t_i)]z\}$。

用 $\int_0^\infty z^{r-1}e^{-az}\dd z=\Gamma(r)/a^r$（$r=\theta+\delta_i$，$a=\theta+e^{\beta'x_i}H_0$）：

$$\text{贡献}=\frac{\theta^\theta}{\Gamma(\theta)}\{e^{\beta'x_i}h_0(t_i)\}^{\delta_i}\frac{\Gamma(\theta+\delta_i)}{\{\theta+e^{\beta'x_i}H_0(t_i)\}^{\theta+\delta_i}}.$$

取对数即 (10.23)。

$\delta_i$ 的两处：① $\log\Gamma(\theta+\delta_i)$——事件个体的后验归一化常数不同；② $(\theta+\delta_i)$ 作为分母的幂次——事件个体对累积风险更"敏感"。两者共同体现"事件比删失提供更多关于 $z_i$ 的信息"。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.11　书中，10.4.4 节</div>
<div>
推出 $\hat z_i$ 与 $\se(\hat z_i)$。为什么 $\delta_i=1$ 的个体 $\hat z_i$ 比同样生存时间的删失个体大？这是否意味着"事件个体更脆弱"？
</div>
<details><summary>展开答案</summary>
<div>
后验 $\propto z^{\theta+\delta_i-1}e^{-az}$，$a=\theta+e^{\beta'x_i}H_0(t_i)$，即 $\Gamma(\theta+\delta_i,a)$。均值 $=(\theta+\delta_i)/a$，方差 $=(\theta+\delta_i)/a^2$。

$\hat z=(\theta+\delta_i)/(\theta+e^{\beta'x}H_0)$；$\se=\sqrt{\theta+\delta_i}/a=\hat z/\sqrt{\theta+\delta_i}$。

$\delta_i=1$ 时分子多 1，所以 $\hat z$ 更大。但这**不**意味着"事件个体更脆弱"：它是贝叶斯更新的必然结果——事件个体在 $t_i$ 时刻死亡，这个信息比"活过 $t_i$"更强，后验分布更集中于高 $z$。而且短生存时间本身就让 $H_0(t_i)$ 小、分母小、$\hat z$ 大。所以 $\hat z_i$ 混杂了"真实脆弱性"与"生存时间短"两件事，不能当因果量解释。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.12　书中，例 10.2</div>
<div>
例 10.2 中风险比从 2.545（无脆弱性）变成 9.95（Gamma 脆弱性），置信区间从 (0.93, 6.98) 变成 (0.86, 115.54)。解释这两个变化的方向与原因。
</div>
<details><summary>展开答案</summary>
<div>
**点估计变大**：无脆弱性模型估的是**边际**风险比，它被个体异质性"稀释"（向 1 靠拢，见 10.3.4 节 $\psi^*(t)\to1$）。加入脆弱性后估的是**条件**风险比（相同 $z$ 下的比较），因此更大。这是"边际 vs 条件"的经典差异，不是模型不稳定。

**区间变宽**：条件风险比只能靠组内（同一 $z$ 下）的信息估计，而每组只有 13/32 人；同时 $\hat\beta$ 与 $\hat\theta$ 强相关，联合不确定性互相放大。区间宽 16 倍是信息量骤减的直接反映。

**注意**：区间下界 0.86 仍包含 1，所以"染色效应显著"这个结论在条件模型下**不再成立**。这是本章最重要的实践教训之一：**换一个模型，显著性可能消失**，报告时必须说明模型。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.13　书中，10.7.1 节</div>
<div>
为什么检验"脆弱性方差为零"时，P 值要用 $\chi_1^2$ 的一半？写出零分布，并说明 $0.5(\chi_0^2+\chi_1^2)$ 的分布函数。
</div>
<details><summary>展开答案</summary>
<div>
原假设 $H_0:\var(Z)=0$ 落在参数空间（方差 $\ge0$）的**边界**上。标准 LRT 理论要求原假设在内部，此时 $-2\log$ LR $\to\chi_1^2$。在边界上，渐近分布是 $\chi_0^2$ 与 $\chi_1^2$ 的等权混合：$0.5(\chi_0^2+\chi_1^2)$。

$\chi_0^2$ 是在 0 处的点质量。若 $W\sim0.5(\chi_0^2+\chi_1^2)$，则 $\P(W=0)=0.5$，且对 $w>0$：

$$\P(W>w)=0.5\P(\chi_1^2>w).$$

所以 P 值恰好是用 $\chi_1^2$ 算出的 P 值的**一半**。直接用 $\chi_1^2$ 会**高估** P 值（保守），低估显著性。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.14　书中，例 10.3</div>
<div>
例 10.3 中 Weibull 模型下脆弱性 $P<0.001$，Cox 模型下对数正态脆弱性 $P=0.203$。为什么同一个数据集、同一组协变量，结论会反转？这对实践有什么启示？
</div>
<details><summary>展开答案</summary>
<div>
Weibull 模型强制基线风险为 $\lambda\gamma t^{\gamma-1}$（单调）。若真实基线不是这个形状，模型设定误差会被"吸收"进脆弱性项，表现为大的 $\hat\sigma_u^2$ 与高度显著。Cox 模型不限制基线形状，能吸收更多变异，留给脆弱性的残余异质性就少，因此不显著。

启示：
1. **脆弱性的显著性依赖于基线模型**，报告必须说明；
2. 不能把"脆弱性显著"直接解释为"存在个体异质性"——它也可能是模型设定不足的信号；
3. 模型比较要看**边际似然**（$-2\log L_m$），并且要在**同一基线族**内比较；
4. 最稳妥的做法是同时报告参数与半参数两套结果，并做敏感性分析。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.15　书中，10.8 节</div>
<div>
写出共享脆弱性模型的 Gamma 闭合似然、$\hat z_i$ 与 $\se(\hat z_i)$，并与个体脆弱性情形逐项对照。若某组 $d_i=0$（无事件），$\hat z_i$ 是什么？
</div>
<details><summary>展开答案</summary>
<div>
似然：
$$\prod_i\{e^{\beta'x_{ij}}h_0(t_{ij})\}^{\delta_{ij}}\frac{\theta^\theta\Gamma(\theta+d_i)}{\Gamma(\theta)\{\theta+\sum_je^{\beta'x_{ij}}H_0(t_{ij})\}^{\theta+d_i}}.$$

$$\hat z_i=\frac{\hat\theta+d_i}{\hat\theta+\sum_j e^{\hat\beta'x_{ij}}\hat H_0(t_{ij})},\qquad \se=\frac{\hat z_i}{\hat\theta+d_i}.$$

对照：个体情形把 $d_i$ 换成 $\delta_i$（0/1），把组内求和换成单个 $H_0(t_i)$。

$d_i=0$ 时 $\hat z_i=\hat\theta/(\hat\theta+\sum_j e^{\beta'x}H_0)$，即**小于 1**：该组一个人都没死，说明他们比平均更"结实"。但 $\se=\hat z_i/\hat\theta$，若 $\hat\theta$ 很小（方差大），标准误会很大——数据对该组的脆弱性几乎没有信息。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.16　书中，10.8 节</div>
<div>
Gamma 共享脆弱性下 $\tau=(1+2\theta)^{-1}$。本教程 kidney 数据的 `coxph` 输出报告 "Variance of random effect = 0.397"。求书中的 $\hat\theta$、$\tau$，并解释其含义。$\theta\to\infty$ 时 $\tau$ 趋于多少？
</div>
<details><summary>展开答案</summary>
<div>
先做参数化换算：`frailty.gamma()` 报告的是 $\var(z)=1/\theta$，所以 $\hat\theta=1/0.397=2.517$（**不是** 0.397）。

$$\tau=\frac{1}{1+2\times2.517}=\frac{1}{6.034}=0.166.$$

含义：同一患者两次感染时间之间呈弱到中等正相关（Kendall's $\tau$ 定义为 $\P(\text{concordant})-\P(\text{discordant})$，取值 $(-1,1)$）。

若误把 0.397 当 $\theta$，会得到 $\tau=0.557$——把"弱相关"夸大成"强相关"。这是本章最隐蔽的软件陷阱。

$\theta\to\infty$（无脆弱性、组内独立）时 $\tau\to0$。✓
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.17　书中，10.9.3 节</div>
<div>
例 10.3 的 Weibull 拟合为什么会出现数值问题？书中给出哪四种解决办法？本教程在复算例 10.2 时遇到了什么问题，怎么解决的？
</div>
<details><summary>展开答案</summary>
<div>
问题：$\hat\lambda\approx0.0003$，与其他参数（年龄系数 0.003、形状 1.304）相差 3–4 个数量级。有限差分/数值积分的步长按相对尺度选取时，$\lambda$ 方向上的扰动会落到机器精度以下，导致梯度失真、Hessian 奇异、不收敛。

四种办法：① 换时间尺度（天→月/年）；② 重参数化（$\lambda'=10000\lambda$）；③ 方差参数取对数（$\omega=\log\sigma_u^2$）；④ 调整数值积分设置与收敛准则。

本教程复算例 10.2 时，直接在 $(\beta,\lambda,\gamma,\theta)$ 上用 BFGS 会报 `non-finite finite-difference value`。解决办法是**全部在对数尺度上参数化**：$(\beta,\log\lambda,\log\gamma,\log\theta)$，这样四个参数的尺度都在 $O(1)$，BFGS 稳定收敛，且点估计与书中完全一致（$\hat\beta=2.2977$、$\hat\lambda=8.36\times10^{-5}$、$\hat\gamma=1.9091$、$\hat\theta^{-1}=3.4009$）。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.18　书中，10.9.1 节</div>
<div>
PVF 分布如何把 Gamma 与逆高斯作为特例？若拟合得到 $\hat\alpha=0.02$，你会选择哪个脆弱性分布？
</div>
<details><summary>展开答案</summary>
<div>
PVF：$\E(Z)=\delta\theta^{\alpha-1}$，$\var(Z)=\delta(1-\alpha)\theta^{\alpha-2}$。取 $\delta=\theta^{1-\alpha}$ 得均值 1、方差 $(1-\alpha)/\theta$。

$\alpha=0$：方差 $=1/\theta$，密度退化为 Gamma。
$\alpha=0.5$：方差 $=1/(2\theta)$，退化为逆高斯。

$\hat\alpha=0.02$ 非常接近 0，且其置信区间很可能包含 0，因此 Gamma 是合适的选择；逆高斯（$\alpha=0.5$）被数据拒绝。若 $\hat\alpha$ 接近 0.5 且区间排除 0，则应考虑逆高斯。
</div>
</details>
</div>

---

## 英汉术语对照

| 英文 | 中文 | 说明 |
|---|---|---|
| frailty | 脆弱性 | $z_i>0$，乘性作用于风险 |
| frailty model | 脆弱性模型 | 含随机效应的生存模型 |
| random effect | 随机效应 | $u_i=\log z_i$，可正可负 |
| fixed effect | 固定效应 | 传统模型中的 $\beta$ |
| heterogeneity | 异质性 | 个体间未解释的差异 |
| selection effect | 选择效应 | 脆弱者早死，风险集成分改变 |
| shared frailty | 共享脆弱性 | 组内个体共享同一 $z_i$ |
| correlated frailty | 相关脆弱性 | 组内 $z$ 相关但不相同 |
| lognormal frailty | 对数正态脆弱性 | $Z=e^U$，$U\sim N(0,\sigma_u^2)$ |
| gamma frailty | Gamma 脆弱性 | $Z\sim\Gamma(\theta,\theta)$，均值 1 |
| exp-gamma distribution | exp-gamma 分布 | $U=\log Z$ 的分布，又称 log-gamma |
| digamma function | digamma 函数 | $\Psi(\theta)=\dd\log\Gamma(\theta)/\dd\theta$ |
| trigamma function | trigamma 函数 | $\Psi'(\theta)=\sum_j(\theta+j)^{-2}$ |
| conditional model | 条件模型 | 给定 $z_i$ 的生存模型 |
| unconditional / marginal model | 无条件/边际模型 | 对 $z_i$ 积分后的模型 |
| observable hazard | 可观测风险 | $h^*(t)=-\dd\log S^*/\dd t$ |
| observable hazard ratio | 可观测风险比 | $\psi^*(t)$，随时间衰减 |
| integrated likelihood | 积分似然 | 对随机效应积分后的似然 |
| empirical Bayes | 经验贝叶斯 | 用估计的先验做后验推断 |
| shrinkage | 收缩 | 个体估计向总体均值靠拢 |
| posterior density | 后验密度 | $\pi(u_i\mid t_i)$ |
| penalised partial log-likelihood | 惩罚偏对数似然 | (10.27)、(10.29) |
| marginal log-likelihood | 边际对数似然 | (10.28)、(10.30) |
| Laplace approximation | Laplace 近似 | 积分的一类渐近近似 |
| REML | 受限极大似然 | 方差分量估计的常用方法 |
| boundary test | 边界检验 | 零方差检验，$0.5(\chi_0^2+\chi_1^2)$ |
| bootstrap | 自助法 | 重抽样估计方差区间 |
| PVF distribution | 幂方差函数分布 | 含 Gamma 与逆高斯为特例 |
| inverse Gaussian | 逆高斯分布 | PVF 在 $\alpha=0.5$ 的特例 |
| Kendall's tau | Kendall 秩相关系数 | $\tau=(1+2\theta)^{-1}$ |
| incidental parameters | 伴随参数 | 随 $n$ 增长的冗余参数 |
| multicentre trial | 多中心试验 | 共享脆弱性的典型场景 |
| paired organs | 配对器官 | 眼、耳、肾等 |
| recurrent events | 重复事件 | 同一个体的多次事件 |

---

## 易错点

1. **把条件风险比当边际风险比**。例 10.2 的 9.95 是"相同脆弱性下"的比较，不能直接与普通 Cox 的 2.55 比较。报告时必须注明"条件于脆弱性"。

2. **以为加入脆弱性一定让风险比变大**。方向取决于边际化：一般条件效应比边际效应**更远离 1**，所以 $|\beta|$ 变大。但若协变量与脆弱性相关，方向可能反转。

3. **以为置信区间变宽说明模型变差**。区间变宽是**信息量减少**的诚实反映（条件比较只用组内信息）。宽区间比虚假的窄区间更可信。

4. **把 $\hat z_i$ 当因果量**。$\hat z_i$ 与生存时间强烈负相关（短生存→小 $H_0$→大 $\hat z$），它混杂了"真实脆弱性"与"观测时间短"。不能据此说"这个人天生脆弱"。

5. **忽略收缩**。$\hat z_i$ 是**经验贝叶斯**估计，已经被拉向 1。把它当作"真实 $z_i$"会系统性低估极端值。

6. **对 $n$ 个 $\hat z_i$ 逐个做检验而不校正**。这是 $n$ 次未预设检验，必须 Bonferroni（P 值乘以 $n$）。书中明确指出这一点。

7. **混淆 $\var(u)$ 与 $\var(z)$**。例 10.3 中 $\var(u)$ 是 2.254（对数正态）vs 10.19（Gamma），$\var(z)$ 是 81.20 vs 3.015。**同一模型内**两者由 (10.5) 或 (10.8) 联系；**跨模型**比较必须用同一尺度。

8. **以为 Gamma 的 $\var(z)=1/\theta$ 与对数正态的 $\var(z)$ 可直接比大小**。它们来自不同的 $u$ 分布，数值不可比。要比"异质性程度"，应比较 $\var(u)$ 或 Kendall's $\tau$。

9. **把 R `frailty.gamma()` 的 "Variance of random effect" 当作书中的 $\theta$**。它报告的是 $\var(z)=1/\theta$；`frailty.gaussian()` 报告的才是 $\var(u)$。同一个数字在不同函数里含义不同，读输出前先看文档。这是本教程用模拟验证过的（见 10.8.3 节）。

10. **用 $\chi_1^2$ 的 P 值直接判断脆弱性**。零分布是 $0.5(\chi_0^2+\chi_1^2)$，P 值应减半。用 $\chi_1^2$ 会低估显著性。

11. **在 Gamma 的边际似然比较中忘记加回 $d$**。(10.30) 的 $\log L_m$ 必须加 $\sum\delta_i$ 才能与无脆弱性的偏对数似然可比。加错了，$\chi^2$ 统计量会偏移。

12. **把惩罚偏对数似然当真正的似然**。(10.27)、(10.29) 的最大值**不能**用于似然比检验，必须用 (10.28)、(10.30) 的边际似然。

13. **以为 $\theta\to\infty$ 时 Gamma 模型"消失"**。它是**平滑退化**到无脆弱性，但数值上 $\theta$ 很大时 $\log\Gamma(\theta)$ 会溢出，需要 `lgamma` 与重参数化。

14. **在共享脆弱性中把 $\delta_i$ 与 $d_i$ 搞混**。个体情形用 0/1 的 $\delta_i$，共享情形用组内事件数 $d_i$。公式结构相同，但代入的量不同。

15. **以为共享脆弱性一定显著**。例 10.4 的 $P=0.52$ 就是反例。当组内相关弱时，$\hat\theta$ 很大、方差趋于 0，模型自动退化。

16. **忽略基线模型对脆弱性显著性的影响**。例 10.3 中 Weibull 下 $P<0.001$，Cox 下 $P=0.203$。这不是矛盾，而是"模型设定误差被脆弱性吸收"的体现。

17. **在数值优化时不对参数做尺度变换**。$\lambda\sim10^{-4}$ 与其他参数差几个数量级，直接优化会失败。对数参数化或换时间尺度是标准做法。

18. **把单峰可观测风险解释为"基线单峰"**。Weibull 基线是单调的，但加 Gamma 脆弱性后**可观测**风险可以单峰（图 10.2）。看到单峰不能反推基线形状。

19. **把脆弱性模型当成"万能修正"**。它只能处理**乘性、独立同分布**的异质性。若异质性随时间变化、或与协变量相关、或来自未建模的交互作用，脆弱性模型可能给出误导性的"修正"。

---

## 复习验收清单

- [ ] 我能解释"残余异质性"以及它为什么会扭曲边际风险比；
- [ ] 我能区分固定效应与随机效应，并说明随机效应"只估一个方差"的好处；
- [ ] 我能写出 (10.2)、(10.3)，并说明 $z_i=1$ 与 $u_i=0$ 的含义；
- [ ] 我能用选择效应解释"个体风险恒定但总体风险递减"；
- [ ] 我能写出对数正态的 $\E(Z)$、$\var(Z)$，并说明为什么均值不是 1；
- [ ] 我能写出 Gamma 脆弱性的密度、均值、方差，以及 exp-gamma 的密度；
- [ ] 我能用 digamma/trigamma 算出 $\E(U)$、$\var(U)$；
- [ ] 我能从 (10.10) 推出 (10.12) 与 (10.13)；
- [ ] 我能证明常数基线下 $h^*(t)=\theta\lambda/(\theta+\lambda t)$ 单调递减；
- [ ] 我能推出 Weibull 基线下 $h^*(t)$ 的峰值位置，并说明 $\gamma\le1$ 时无峰；
- [ ] 我能推出 (10.14)，并证明 $\psi^*(t)$ 从 $e^\beta$ 衰减到 1；
- [ ] 我能写出积分似然 (10.17)/(10.18)，并说明为什么不能把 $u_i$ 当固定参数；
- [ ] 我能推出 Gamma 情形的闭合对数似然 (10.23)；
- [ ] 我能推出 $\hat z_i$ 与 $\se(\hat z_i)$，并解释收缩；
- [ ] 我能复述例 10.2 的三个关键现象（HR 变大、CI 变宽、$\gamma$ 从 0.94 变 1.91）；
- [ ] 我能写出惩罚偏对数似然 (10.27)、(10.29)，并说明两者的区别；
- [ ] 我能解释为什么 Gamma 的边际似然要加回事件数；
- [ ] 我能解释边界检验与 $0.5(\chi_0^2+\chi_1^2)$；
- [ ] 我能读懂例 10.3 的 Weibull vs Cox 结论反转；
- [ ] 我能写出共享脆弱性模型、其 Gamma 似然、$\hat z_i$ 与 $\se$；
- [ ] 我能用 $\tau=(1+2\theta)^{-1}$ 算 Kendall's $\tau$；
- [ ] 我能说出 PVF 分布如何包含 Gamma 与逆高斯；
- [ ] 我能说出四个数值陷阱及应对；
- [ ] 我能识别本章至少 15 个易错点。

---

> **下一讲**：第 11 章转向**非比例风险与机构间比较**。本章已经埋下伏笔：脆弱性会让可观测风险比随时间衰减到 1（10.3.4 节）。第 11 章会从**诊断**（Schoenfeld 残差、$tt()$ 检验）和**建模**（时变系数、分段 Cox、分层）两条路线处理非比例风险，并把"机构间比较"作为共享脆弱性与固定效应中心模型的对照——你会发现，例 10.4 的肾移植数据与第 11 章的多中心数据，本质上是同一个统计问题的两个侧面。

<p class="muted">本讲依据 Collett《Modelling Survival Data in Medical Research》(4th ed.) 第 10 章编写。正文公式 (10.1)–(10.31)、表 10.1–10.6 与图 10.1–10.8 的数值已与 PDF 原文（纸书 pp. 318–347）逐页核对。例 10.2 的 Gamma 脆弱性模型已用 R 4.6.0 独立复算：$\hat\beta=2.2977$（书中 2.298）、$\hat\lambda=8.36\times10^{-5}$（书中 0.00008）、$\hat\gamma=1.9091$（书中 1.9091）、$\hat\theta^{-1}=3.4009$（书中 3.40），表 10.1 的 45 个 $\hat z_i$ 与书中逐位一致（如 23 个月→3.954、5 个月→4.147），中位生存时间范围 54.9–371.5 与 16.1–354.7（书中 55–372、16–355），"18/32"的计数也一致。书中 95% CI (0.86, 115.54) 与本教程由数值 Hessian 得到的 (0.92, 107.5) 略有差异（$\se$ 1.25 vs 1.21），源于信息矩阵的数值求法不同，点估计与区间中心完全一致。例 10.3 的 $\var(u)=10.19$、$\E(U)=-2.05$、$\var(z)$ 换算已用 R 的 <code>trigamma</code>/<code>digamma</code> 复算。10.8.3 节的 kidney 数据结果是**本教程新增的可运行示例**，不是书中例 10.4 的复现（书中数据未公开），已在正文中明确标注。复现脚本见 <code>code/chapter-10.R</code>。</p>
