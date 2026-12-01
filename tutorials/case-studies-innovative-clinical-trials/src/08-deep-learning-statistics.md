# 第 8 章　深度学习构造统计量及其在自适应设计中的应用

> 前七章讨论的都是「用哪个终点、哪个效应量、哪个样本量规则」。这一章把问题再往前推一步：**检验统计量本身能不能针对一个具体设计去学习？** 标准做法是先选一个统计量（z 检验、加权组合、非参数检验……），再为它推导或模拟临界值。自适应设计一旦改变了随机化比例、样本量或阶段结构，统计量的零分布往往不再是教科书里的标准分布；用不够贴合的近似，轻则浪费功效，重则让 Ⅰ 类错误偏离。
>
> Tianyu Zhan 在本章综述 Zhan 与 Kang（2022）的两阶段方法：先用模拟数据训练一个 **TS-DNN**，学习「数据来自 H0 还是 H1」的对数后验比；再用零假设模拟训练一个 **CV-DNN**，学习「这个统计量的临界值应该随设计参数怎样变化」。最后在观测数据上比较两个网络的输出。案例是应答自适应区组随机化（RABR）与 MUSEC 样本量重评估；结果是 DNN 的检验效能略高于加权统计量 WS，明显高于保守的非加权统计量 UWS，代价是可解释性与算力。
>
> 作者：Tianyu Zhan（印刷 149–155；8.1 方法 149–152、8.2 案例 152–154、8.3 讨论 154–155）。
>
> **先说明一句**：本章表 8.1、8.2 都是**模拟研究**，不是真实试验的受试者级结果；RABR 的设定受 ACTT 启发，MUSEC 是样本量重评估的引例。原书没有给出网络权重、训练代码或模拟种子，因此**不能从这一章逐位复现 DNN 的数字**。本讲逐格转录表格并复算差值；R 脚本只做「设计算术 + 明确标注的教学代理」，不冒充原书 DNN。

## 学习目标

学完这一讲，你应该能：

1. 说出为什么自适应设计会让「先定统计量、再查临界值」的传统流程变复杂；
2. 写出复合假设 $H_0:\theta_1=\theta_2$ 与 $H_1:\theta_1\lt\theta_2$，并解释单侧 Ⅰ 类错误控制的对象；
3. 写出充分统计量 $t^{(s)}=\{\hat\theta(x_1),\hat\theta(x_2),\hat\eta(x_1),\hat\eta(x_2)\}$，说明 $\theta$ 与 $\eta$ 各是什么；
4. 解释为什么把假设检验写成「数据集来自 H0 还是 H1」的二分类问题；
5. 写出 $d\{t^{(s)}\}=\operatorname{logit}[\Pr\{y=1\mid t^{(s)}\}]$，说明 logit 与后验概率的关系；
6. 说出 TS-DNN 的输入、输出、标签、损失函数与训练数据构造；
7. 说出 CV-DNN 的输入 $t^{(c)}=(\theta_1,\eta_1,\eta_2)$、标签「上 $\alpha$ 分位数」与线性输出/MSE；
8. 写出观测数据上的拒绝规则 $q\{\tilde t^{(s)};\hat\psi^{(s)}\}\gt q\{\tilde t^{(c)};\hat\psi^{(c)}\}$；
9. 复述 RABR 的 $M=400$、$\theta_1=0.47$、$\theta_2=0.60$、$R_2-R_1\gt1.9$、第二阶段 400 vs 40、2/3 vs 1/2；
10. 逐格复述表 8.1，并算出 DNN 相对 WS、UWS 的百分点增益；
11. 逐格复述表 8.2，解释为什么在 $\theta_2=0.39$ 时 UWS 反而略高于 WS；
12. 解释「fine-tuned critical value 0.034」是统计量尺度上的阈值，不是 $\alpha=0.034$；
13. 说出 DNN 方法的三个主要局限：没有直观函数形式、算力成本、模拟设计假设；
14. 说出它可以往哪些方向推广，以及为什么「DNN 提高功效」不等于「DNN 没有假设」。

## 先修检查

| 概念 | 一句话回顾 | 本讲用在哪里 |
|---|---|---|
| 复合假设 | 原假设/备择假设中含有 nuisance 参数 | $H_0$ 要对所有 $\eta$ 成立 |
| 单侧 Ⅰ 类错误 | 只在 $\theta_1=\theta_2$ 边界控制错误率 | $H_1:\theta_1\lt\theta_2$ |
| 充分统计量 | 包含样本中关于参数的全部信息 | TS-DNN 的输入 |
| nuisance 参数 | 不直接关心、但影响分布的参数 | $\eta_1,\eta_2$ |
| 后验概率 / 贝叶斯分类 | 给定特征判断样本来自哪一类 | $d\{t^{(s)}\}$ 的 classification 解释 |
| logit / sigmoid | $\operatorname{logit}(p)=\log[p/(1-p)]$，互为反函数 | DNN 输出层 |
| 二元交叉熵 | $-\{y\log p+(1-y)\log(1-p)\}$ | 式 (4) 的损失 |
| 神经网络 | 多层线性变换 + 非线性激活 | TS-DNN / CV-DNN |
| ReLU | $\max(0,u)$ | 内层激活 |
| 交叉验证 | 用留出数据选超参数 | 6 个网络结构的比较 |
| dropout | 训练时随机丢弃节点 | 防止过拟合 |
| 应答自适应随机化 | 根据累积应答调整后续分配 | RABR 案例 |
| 样本量重评估 | 期中根据条件功效等调整样本量 | MUSEC 案例 |
| 模拟校准 | 用零假设模拟确定临界值 | CV-DNN 的核心 |
| Ⅰ 类错误 / 功效 | 零假设下错误拒绝率 / 备择下正确拒绝率 | 表 8.1、8.2 的两半 |
| 决策函数 | 把观测数据映射为「拒绝/不拒绝」 | 试验前必须预先设定 |

## 8.1　把假设检验写成「数据集分类」

### 8.1.1　设定：两组、复合假设与充分统计量

考虑典型的两组试验。$x_j$ 是第 $j$ 组的数据，$j=1$ 为安慰剂，$j=2$ 为试验治疗。感兴趣的参数 $\theta_j$ 是标量（例如应答率、均值差），nuisance 参数 $\eta_j$ 是 $w$ 维向量（例如基线协变量分布、离散度、其它模型参数）。要检验（印刷 150，式 (1)）：

$$
H_0:\theta_1=\theta_2
\quad\text{versus}\quad
H_1:\theta_1\lt\theta_2,
$$

单侧 Ⅰ 类错误率控制在 $\alpha$。这里「单侧」很重要：备择只允许治疗组更好；如果实际治疗更差，不进入功效计算，但 Ⅰ 类错误只在边界 $\theta_1=\theta_2$ 处定义。复合假设的「复合」来自 nuisance：H0 不是「某一个固定分布」，而是「所有满足 $\theta_1=\theta_2$ 的 $\eta_1,\eta_2$ 组合」。因此一个检验要对整个 nuisance 空间都保持水平 $\alpha$，不能只对某个方便的点成立。

定义充分统计量（印刷 150）：

$$
t^{(s)}
=\left\{\hat\theta(x_1),\hat\theta(x_2),\hat\eta(x_1),\hat\eta(x_2)\right\},
$$

维数记为 $w^{(s)}$。$\hat\theta(x_j)$ 与 $\hat\eta(x_j)$ 分别是 $\theta_j$ 与 $\eta_j$ 的充分统计量/估计，基于分布 $f(x;\theta_j,\eta_j)$。上标 $(s)$ 表示「用于构造 statistics」。

> **读法**：这里的 $t^{(s)}$ 不是某一位患者的协变量，而是**整个试验的汇总特征**。在后面的 RABR 例子里，它是四个阶段应答率加两个第二阶段样本量；不是把患者基线变量逐行喂给网络。本章的「深度学习」学的是「试验级统计量」，不是「患者级预测模型」。

### 8.1.2　分类视角：为什么 logit 后验概率可以当统计量

把「数据来自 H0 还是 H1」看成一个二分类问题。设潜变量 $y\in\{0,1\}$，$y=k$ 表示数据由 $H_k$ 生成。我们想找一个统计量 $d\{t^{(s)}\}$，使它逼近（印刷 150，式 (2)）：

$$
d\{t^{(s)}\}=\operatorname{logit}\left[\Pr\{y=1\mid t^{(s)}\}\right]
=\log\frac{\Pr\{y=1\mid t^{(s)}\}}{\Pr\{y=0\mid t^{(s)}\}}.
$$

为什么是 logit？由贝叶斯公式，

$$
\log\frac{\Pr\{y=1\mid t\}}{\Pr\{y=0\mid t\}}
=\log\frac{f_1(t)}{f_0(t)}+\log\frac{\Pr(y=1)}{\Pr(y=0)}.
$$

右边第一项是**似然比**，第二项是训练集里 H0/H1 的先验比。在 Neyman–Pearson 意义下，似然比是最有功效的检验统计量（简单对简单）；对复合假设，它至少给出一个自然的「证据方向」。所以 $d$ 本质上是「学一个对数似然比（差一个常数）」。$d$ 越大，越像 H1。

临界值 $c$ 要在 H0 下满足（印刷 150，式 (3)）：

$$
\Pr_{H_0}\left[d\{t^{(s)}\}\gt c\right]=\alpha.
$$

两个难点随之出现：

1. **函数形式未知**：$d\{t^{(s)}\}$ 的解析式可能根本写不出来，尤其当设计带自适应、阶段间相关、样本量随数据变化时；
2. **零分布未知**：即使写出 $d$，有限样本下它在 H0 下的分布也可能没有闭式；渐近正态在样本量小、随机化比例偏、参数接近边界时未必可靠。

这两点正是两个 DNN 要解决的对象：**第一个网络学 $d$，第二个网络学 $c$。**

### 8.1.3　TS-DNN：用 H0/H1 模拟数据学统计量

先定义参数邻域。原书写 $\Theta_1,\Theta_2\subseteq\mathbb R$ 与 $H_1,H_2\subseteq\mathbb R^w$ 分别是 $\theta_1,\theta_2,\eta_1,\eta_2$ 真值附近的邻域。这里的 $H_1,H_2$ 是**nuisance 参数空间**，不是假设 $H_1$；原书符号与备择假设重名，读的时候必须靠上下文区分（见「原书问题记录」）。

训练数据这样构造（印刷 150–151）：

1. 从各自的参数空间均匀抽取 $A$ 组参数
   $$\{\theta_{1,a},\theta_{2,a},\eta_{1,a},\eta_{2,a}\}_{a=1}^A;$$
2. 对每组 $a$，在 H0 下模拟 $B_0$ 个数据集：第 1 组用 $f(x;\theta_{1,a},\eta_{1,a})$，第 2 组用 $f(x;\theta_{1,a},\eta_{2,a})$（两组 $\theta$ 相同）；
3. 在 H1 下模拟 $B_1$ 个数据集：第 1 组仍用 $f(x;\theta_{1,a},\eta_{1,a})$，第 2 组用 $f(x;\theta_{2,a},\eta_{2,a})$，且 $\theta_{2,a}\gt\theta_{1,a}$；
4. 对每个模拟数据集 $b$，计算 $t_b^{(s)}$，打标签
   $$y_b^{(s)}=\begin{cases}0,& \text{来自 }H_0,\\1,& \text{来自 }H_1.\end{cases}$$
   注意标签是**数据集级**的，不是患者级应答。

训练样本总数是 $A(B_0+B_1)$。TS-DNN 是一个映射 $q(t;\psi)$：内层用 ReLU，末层用 sigmoid，于是

$$
p\{t^{(s)};\psi^{(s)}\}=\operatorname{sigmoid}\left[q\{t^{(s)};\psi^{(s)}\}\right],
$$

$q$ 是线性预测子（linear predictor），$\psi^{(s)}$ 是各层权重与偏置的堆叠。训练目标是最大化对数似然（印刷 151，式 (4)）：

$$
\hat\psi^{(s)}
=\arg\max_{\psi^{(s)}}\sum_{b=1}^{A(B_0+B_1)}
\Bigl\{(1-y_b^{(s)})\log\left[1-p\{t_b^{(s)};\psi^{(s)}\}\right]
+y_b^{(s)}\log p\{t_b^{(s)};\psi^{(s)}\}\Bigr\}.
$$

这就是二元交叉熵（取负号即最小化）。训练时对输入做均值 0、标准差 1 的标准化；超参数按 Zhan（2022）的流程调。最终用

$$
q\{t^{(s)};\hat\psi^{(s)}\}
$$

作为检验统计量。它和 sigmoid 后的概率 $p$ 是单调关系，因此用哪个做检验都等价，只要临界值同步变换；用 $q$ 的好处是取值范围为整个实数轴，便于和 CV-DNN 的输出比较。

> **为什么不是普通 logistic 回归？** 如果 $d$ 近似线性，logistic 回归就够了；DNN 的用处是学非线性、阶段间的交互、随机化比例带来的分布变化。但「更深」不等于「更好」：本章的输入只有 6 维，DNN 的优势要靠设计特定的有限样本结构，而不是靠参数量。

### 8.1.4　CV-DNN：让临界值随设计参数变化

TS-DNN 只解决了「统计量长什么样」；临界值还要单独学。定义临界值网络的输入（印刷 151）：

$$
t_a^{(c)}=(\theta_{1,a},\eta_{1,a},\eta_{2,a}),
$$

维数 $1+2w$，规模 $A$，和上面的参数组一一对应。对每个 $t_a^{(c)}$：

1. 在 H0 下模拟 $B'$ 个零假设数据集：第 1 组 $f(x;\theta_{1,a},\eta_{1,a})$，第 2 组 $f(x;\theta_{1,a},\eta_{2,a})$；
2. 用已经训练好的 TS-DNN 计算每个数据集的统计量
   $$q\{t_{b'}^{(s)};\hat\psi^{(s)}\}_{b'=1}^{B'};$$
3. 取这些统计量的**经验上侧 $\alpha$ 分位数**作为标签
   $$y_a^{(c)}=\operatorname{Quantile}_{1-\alpha}\left(\{q\{t_{b'}^{(s)};\hat\psi^{(s)}\}\}\right).$$
   这样标签本身就让式 (3) 在该参数组下成立；
4. 训练 CV-DNN $q\{t^{(c)};\psi^{(c)}\}$，末层用**线性**激活（回归而不是分类），损失用均方误差 MSE。

于是 CV-DNN 学到的是「给定设计参数，这个统计量的临界值应该是多少」，而不是一个对所有参数组通用的常数。为什么不能用一个常数？因为零分布随 $\theta_1$、nuisance、样本量、随机化比例变化；固定阈值在某些参数组会偏松（Ⅰ 类错误升高），在另一些组会偏紧（功效损失）。CV-DNN 把这部分变化也纳入了学习。

> **关键区别**：TS-DNN 用 H0 与 H1 两边的数据训练（学「方向」）；CV-DNN 只用 H0 数据训练（学「多高才算异常」）。两者不能混用训练集，否则临界值会把 H1 的信息带进来，失去 Ⅰ 类错误控制的意义。

### 8.1.5　观测数据上的检验

有了两个网络，实际试验的分析只有三步（印刷 151–152）：

1. 由观测数据 $\tilde x_1,\tilde x_2$ 计算 TS-DNN 输入
   $$\tilde t^{(s)}=\{\hat\theta(\tilde x_1),\hat\theta(\tilde x_2),\hat\eta(\tilde x_1),\hat\eta(\tilde x_2)\};$$
2. 计算 TS-DNN 统计量与 CV-DNN 临界值
   $$q\{\tilde t^{(s)};\hat\psi^{(s)}\},\qquad
   q\{\tilde t^{(c)};\hat\psi^{(c)}\},$$
   其中
   $$\tilde t^{(c)}=\{\tilde\theta(\tilde x_{12}),\tilde\eta(\tilde x_1),\tilde\eta(\tilde x_2)\},\quad
   \tilde x_{12}=(\tilde x_1,\tilde x_2).$$
   $\tilde\theta(\tilde x_{12})$ 用两组数据共同估计 H0 下的公共 $\theta_1$（比单用一组更稳）；$\tilde\eta$ 用相合估计；
3. 若
   $$q\{\tilde t^{(s)};\hat\psi^{(s)}\}\gt q\{\tilde t^{(c)};\hat\psi^{(c)}\},$$
   拒绝 $H_0$；否则不拒绝。

注意右边是**临界值**，不是 p 值，也不是 $\alpha$。如果 $q$ 是 logit 尺度，临界值可能是 0.034 这样的数；它对应的概率约为 $\operatorname{sigmoid}(0.034)=0.508$，但这只是尺度换算，不代表「Ⅰ 类错误 = 3.4%」。真正的 Ⅰ 类错误要由零假设模拟校准。

### 8.1.6　为什么可能提高功效

标准 WS/UWS 都是**预先固定的线性组合**：阶段统计量按权重合并，或直接用末次数据。它们没有利用「这个设计在有限样本下会怎样分配患者」这一信息。DNN 统计量则把设计特征（阶段样本量、随机化比例、阶段间关系）一起作为输入，学到的是一个**针对该设计**的决策边界。它没有增加数据，而是把同样数据里的设计信息用得更充分。

但收益是**有限且设计依赖的**：表 8.1 中 DNN 相对 WS 只高 0.3–1.1 个百分点；表 8.2 中高 4.5–5.6 个百分点。前者接近功效天花板，后者离 90% 还有空间，所以增益更大。**不能把「DNN 更高」理解成「任何设计都能大幅提效」；它首先是一个「把统计量校准到设计」的方法。**

## 图 8.1　两阶段 DNN 的工作流

```html
<div class="viz" data-viz id="viz-08-flow">
  <div class="viz-head">
    <p class="viz-title">图 8.1　先学统计量，再学临界值</p>
    <p class="viz-sub">原书图 8.1（印刷 152）的教学重绘。切换阶段查看输入、标签、输出与关键公式。注意 TS-DNN 用 H0+H1 训练，CV-DNN 只用 H0 训练。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v8-step">查看阶段</label>
        <select id="v8-step">
          <option value="ts">① TS-DNN：学检验统计量</option>
          <option value="cv">② CV-DNN：学临界值</option>
          <option value="test">③ 观测数据：做检验</option>
        </select>
      </div>
    </div>
    <div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(230px,1fr));gap:12px;margin:4px 0 14px">
      <div id="v8-box-ts" style="border:1px solid var(--line);border-radius:12px;padding:14px 16px;background:var(--surface-2);transition:border-color .15s,box-shadow .15s">
        <div style="font-weight:650;font-size:.88rem;margin-bottom:6px">TS-DNN · 阶段 1</div>
        <div style="font-size:.82rem;color:var(--ink-2);line-height:1.65">输入：H0/H1 模拟数据集 → t<sup>(s)</sup><br>标签：数据集来自 H0=0、H1=1<br>输出：q(t<sup>(s)</sup>; ψ̂<sup>(s)</sup>)</div>
      </div>
      <div id="v8-box-cv" style="border:1px solid var(--line);border-radius:12px;padding:14px 16px;background:var(--surface-2);transition:border-color .15s,box-shadow .15s">
        <div style="font-weight:650;font-size:.88rem;margin-bottom:6px">CV-DNN · 阶段 2</div>
        <div style="font-size:.82rem;color:var(--ink-2);line-height:1.65">输入：设计参数 t<sup>(c)</sup> = (θ₁, η₁, η₂)<br>标签：H0 下统计量的上 α 分位数<br>输出：临界值 q(t<sup>(c)</sup>; ψ̂<sup>(c)</sup>)</div>
      </div>
      <div id="v8-box-test" style="grid-column:1/-1;border:1px solid var(--line);border-radius:12px;padding:14px 16px;background:var(--surface-2);transition:border-color .15s,box-shadow .15s">
        <div style="font-weight:650;font-size:.88rem;margin-bottom:6px">观测数据 · 阶段 3</div>
        <div style="font-size:.82rem;color:var(--ink-2);line-height:1.65">计算 t̃<sup>(s)</sup> 与 t̃<sup>(c)</sup> → 比较 q(t̃<sup>(s)</sup>) 与 q(t̃<sup>(c)</sup>)：前者大则拒绝 H0。</div>
      </div>
    </div>
    <div class="viz-readout prose" id="v8-flow-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("viz-08-flow");
    if (!host) return;
    var sel = document.getElementById("v8-step");
    var read = document.getElementById("v8-flow-readout");
    var boxes = {
      ts: document.getElementById("v8-box-ts"),
      cv: document.getElementById("v8-box-cv"),
      test: document.getElementById("v8-box-test")
    };
    function text(kind) {
      if (kind === "ts") {
        return "<b>TS-DNN 的输入与输出。</b> 从参数邻域抽 A 组 {θ1,a, θ2,a, η1,a, η2,a}，每组在 H0 下模拟 B0 个、H1 下模拟 B1 个数据集；对每个数据集算 t(s)，标签 y=0/1。网络内层 ReLU、末层 sigmoid，最大化式 (4) 的对数似然，得到 q(t(s); ψ̂(s))。训练样本总数是 A(B0+B1)。";
      }
      if (kind === "cv") {
        return "<b>CV-DNN 的输入与输出。</b> 输入是设计参数 t(c) = (θ1, η1, η2)，维数 1+2w。对每组参数在 H0 下模拟 B′ 个数据集，用已训练的 TS-DNN 算统计量，取上 α 分位数作为标签；CV-DNN 末层线性、损失 MSE，输出临界值 q(t(c); ψ̂(c))。它学的是「给定设计参数，多高才算异常」，不是 p 值。";
      }
      return "<b>观测数据上的决策。</b> 由 x̃1, x̃2 算 t̃(s)；由公共 θ1 与 nuisance 估计算 t̃(c)。若 q(t̃(s); ψ̂(s)) > q(t̃(c); ψ̂(c))，拒绝 H0。两个 q 必须用同一尺度；阈值由零假设模拟校准，不能把它读成 α。";
    }
    function update() {
      var kind = sel.value;
      Object.keys(boxes).forEach(function (k) {
        var b = boxes[k];
        if (!b) return;
        if (k === kind) {
          b.style.borderColor = "var(--accent)";
          b.style.boxShadow = "0 0 0 2px color-mix(in srgb, var(--accent) 18%, transparent)";
        } else {
          b.style.borderColor = "var(--line)";
          b.style.boxShadow = "none";
        }
      });
      read.innerHTML = text(kind);
      if (window.Cases && window.Cases.typeset) window.Cases.typeset(host);
    }
    sel.addEventListener("change", update);
    update();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 8.1 读法**：先看 TS-DNN 的标签是「数据集来自 H0 还是 H1」——这不是患者应答。再看 CV-DNN 的标签是「零假设统计量的上 $\alpha$ 分位数」——它把「临界值」变成一个回归目标。最后看观测数据的比较：两个 $q$ 在同一尺度上，临界值不是 p 值。

## 8.2　案例研究

### 8.2.1　案例一：应答自适应区组随机化（RABR）

#### 设计：先 400 例预热，再一次期中调整

RABR（response adaptive block randomization）按预先设定的区组随机化向量，让受试者更可能进入表现较好的治疗组（Zhan et al., 2021）。它的优点是仍能保证每组最终样本量、便于用 IRT（交互式应答技术）实施；代价是零分布随随机化比例变化，标准统计量未必贴合。原书说，通常的**非加权统计量 UWS** 在 RABR 的两两比较中能控制单侧 Ⅰ 类错误；它比**加权统计量 WS** 更易计算、在序贯自适应中更可行。但 UWS 往往偏保守，所以作者用 DNN 再构造一个统计量，试图在同样 Ⅰ 类错误下提高功效（印刷 152–153）。

具体设计（印刷 152–153）：

| 元素 | 设定 |
|---|---|
| 组别 | 1 个安慰剂组 + 1 个试验治疗组 |
| 终点 | 二分类应答 |
| 真实应答率 | $\theta_1=0.47$（安慰剂）、$\theta_2=0.60$（治疗），受 ACTT 启发 |
| 预热期 | $M=400$，两组 1:1 |
| 期中 | 计算标准化应答率 $R_2$（治疗）与 $R_1$（安慰剂） |
| 促效分支 | 若 $R_2-R_1\gt1.9$：第二阶段 $N=400$，治疗随机化概率从 $1/2$ 提高到 $2/3$ |
| 无效分支 | 否则：第二阶段 $N=40$，两组仍 1:1 |

这里的 1.9 是「标准化治疗效应大于某个临床有意义差异」的门槛；原书没有给出 $R_1,R_2$ 的计算式，只引 Zhan et al. (2021)。因此**不能凭 0.13 的原始率差直接判断分支**：标准化会考虑样本量与零假设方差。作为量级直觉（不是原书公式）：若以 200 例/组的二项标准误约 0.049 做粗略标准化，0.13 的差约 2.6 个标准误，仍大于 1.9；H0 下差约 0，通常不会触发。实际实施必须按 Zhan et al. (2021) 的定义算。

第二阶段样本量是 400 或 40；加上预热期 400，试验总样本量是 **800**（促效分支）或 **440**（无效分支）。促效分支按 2:1 分配到治疗/安慰剂：第二阶段约 267/133，加上预热期各 200，最终约 **467/333**；无效分支第二阶段 20/20，最终 **220/220**。这些是设计算术，不是原书表格里的实际入组数。

#### DNN 的训练设定

RABR 的 TS-DNN 输入（印刷 153）：

$$
t^{(s)}=\left[
\hat\theta\{x_1^{(1)}\},\hat\theta\{x_2^{(1)}\},
\hat\theta\{x_1^{(2)}\},\hat\theta\{x_2^{(2)}\},
n_1^{(2)},n_2^{(2)}
\right],
$$

其中 $\hat\theta\{x\}$ 是样本均值（二分类即应答率）；$x_j^{(h)}$ 是第 $j$ 组在第 $h$ 阶段的二值数据，$n_j^{(2)}$ 是第二阶段各组样本量。**注意最后两个输入不是「充分统计量」**：它们是设计特征，用来告诉网络「期中分支实际把多少患者分到了哪一组」。自适应设计下，零分布依赖这些样本量；不喂给网络，统计量就无法贴合。

训练与网络设定（印刷 153）：

| 项目 | 设定 |
|---|---|
| 参数邻域 | $\Theta=(0.15,0.8)$，覆盖 $\theta_1=0.47$、$\theta_2=0.60$ |
| 参数组数 | $A=500$，$\theta_1$ 从 $\Theta$ 均匀抽取 |
| H1 的 $\theta_2$ | 选一个使方法约达 90% 功效的值（案例用 0.60 附近） |
| 模拟样本 | $B_0=B_1=10^4$ |
| TS-DNN 结构 | 2 或 3 层 × 每层 50/100/150 节点，共 6 个候选；交叉验证选验证误差最小 |
| TS-DNN 训练 | 10 epochs，batch $10^4$，dropout 0.1 |
| CV-DNN 输入 | $t^{(c)}=(\theta_1)$，维数 1（二分类无额外 nuisance） |
| CV-DNN 标签 | 每组参数下 $B'=10^6$ 个 H0 样本的统计量上 $\alpha$ 分位数 |
| CV-DNN 训练 | $10^3$ epochs，batch 10，dropout 0.1 |
| 实际检验 | 用第一阶段观测数据的 $\hat\theta\{\tilde x_{12}^{(1)}\}$ 估临界值 |

训练规模值得单独算一笔账：TS-DNN 的训练样本是

$$
A(B_0+B_1)=500\times(10^4+10^4)=10^7
$$

个模拟数据集；每个数据集仅第一阶段就有 400 例，第二阶段还有 400 或 40 例。这不是「跑几次模拟」，而是千万级试验模拟。CV-DNN 的 $B'=10^6$ 原书没有说明是「每个参数组」还是「总计」；若按每组，总量是 $A B'=5\times10^8$ 个零假设数据集。无论哪种读法，算力门槛都远高于传统统计量（见 8.3.2 的局限）。

#### 表 8.1：Ⅰ 类错误与功效

表 8.1（印刷 153）分两半：上半是 H0 下 $\theta_1=\theta_2$ 取 0.37、0.47、0.57 的 Ⅰ 类错误；下半是 $\theta_1=0.47$、$\theta_2$ 取 0.58、0.60、0.62 的功效。逐格转录：

| $\theta_1$ | $\theta_2$ | DNN | WS | UWS |
|---|---|---|---|---|
| 0.37 | 0.37 | 5.1% | 5.1% | 3.6% |
| 0.47 | 0.47 | 4.8% | 5.1% | 3.3% |
| 0.57 | 0.57 | 4.8% | 5.1% | 3.7% |

| $\theta_1$ | $\theta_2$ | DNN | WS | UWS |
|---|---|---|---|---|
| 0.47 | 0.58 | 83.0% | 81.9% | 80.0% |
| 0.47 | 0.60 | 92.4% | 91.8% | 90.6% |
| 0.47 | 0.62 | 97.2% | 96.9% | 96.3% |

原书表题：DNN 在 RABR 中始终比 WS（加权统计量）与 UWS（非加权统计量）有更高功效。读表要点：

- **Ⅰ 类错误**：DNN 4.8–5.1%，WS 5.1%，UWS 3.3–3.7%。三者都在 5% 附近或以下；UWS 明显保守（3.3–3.7%），不是「更安全」，而是「把该用的 $\alpha$ 没用满」，因此功效最低。
- **功效**：DNN 83.0/92.4/97.2%，WS 81.9/91.8/96.9%，UWS 80.0/90.6/96.3%。DNN 相对 WS 的增益是 **+1.1、+0.6、+0.3 个百分点**；相对 UWS 是 **+3.0、+1.8、+0.9 个百分点**。
- **增益随功效接近天花板而缩小**：$\theta_2=0.58$ 时 DNN 比 WS 高 1.1 pp；到 0.62 时只高 0.3 pp。这不是「DNN 变差」，而是三者都接近 97%，可提升空间只剩 3 pp。
- **表题说「始终更高」**：在三行里确实 DNN 每一行都最高；但「更高」是模拟点估计，不能据此推断在所有设计/参数下都成立。

> **不要把 UWS 的低 Ⅰ 类错误当成优点**。一个检验的水平是「上限」；在 H0 下只有 3.3% 拒绝率，意味着它把 5% 的预算浪费了 1.7 个百分点，功效自然低。监管上通常要求「不超过 5%」，但统计学上要区分「保守」与「精确」。

### 8.2.2　案例二：MUSEC 样本量重评估

MUSEC（Multiple Sclerosis and Extract of Cannabis）是一项多发性硬化与大麻提取物的试验；Zhan 与 Kang（2022）把它作为「样本量重评估」的引例。本章没有展开 MUSEC 的入组数、重评估规则与终点细节，只给出模拟设定：安慰剂真实应答率 $\theta_p=0.27$（印刷 154–155）。这提醒我们：**本章的案例是方法演示，不是对 MUSEC 试验的再分析；不能把表 8.2 当作该试验的实际结果。**

表 8.2（印刷 154）分两半。上半是 H0 下两组共同 $\theta$ 取 0.17、0.27、0.37、0.47 的 Ⅰ 类错误；下半是 $\theta_1=0.27$、$\theta_2$ 取 0.39、0.40、0.41 的功效。逐格转录：

| $\theta_1$ | $\theta_2$ | DNN | WS | UWS |
|---|---|---|---|---|
| 0.17 | 0.17 | 4.9% | 5.0% | 4.5% |
| 0.27 | 0.27 | 5.1% | 5.0% | 4.8% |
| 0.37 | 0.37 | 4.9% | 5.0% | 4.8% |
| 0.47 | 0.47 | 4.9% | 5.0% | 5.2% |

| $\theta_1$ | $\theta_2$ | DNN | WS | UWS |
|---|---|---|---|---|
| 0.27 | 0.39 | 87.4% | 82.9% | 83.6% |
| 0.27 | 0.40 | 91.3% | 85.9% | 86.4% |
| 0.27 | 0.41 | 93.8% | 88.2% | 88.5% |

原书表题：在带样本量重评估的自适应设计中，把临界值精细调整到 **0.034** 后，DNN 的检验效能始终高于 WS 与 UWS。读表要点：

- **Ⅰ 类错误**：DNN 4.9–5.1%，WS 5.0%，UWS 4.5–5.2%。四组都在 5% 附近；0.47 组的 UWS 5.2% 是模拟波动，不应读成「UWS 一定失控」。
- **功效**：DNN 87.4/91.3/93.8%，WS 82.9/85.9/88.2%，UWS 83.6/86.4/88.5%。DNN 相对 WS 的增益是 **+4.5、+5.4、+5.6 个百分点**；相对 UWS 是 **+3.8、+4.9、+5.3 个百分点**。
- **$\theta_2=0.39$ 时 UWS 略高于 WS**（83.6% vs 82.9%）。所以「WS 一定优于 UWS」不成立；DNN 才是三行都最高。读表要逐行看，不要用一个平均排序替代。
- **0.034 不是 $\alpha$**。表题说「fine-tuned critical value of 0.034」；它是 DNN 统计量 $q$ 上的阈值，不是 3.4% 的 Ⅰ 类错误。原书没有给出这个 0.034 的调参过程；本讲把它解释为「在统计量尺度上校准后的临界值」，并提醒读者不要把它代进 $(3)$ 式当 $\alpha$。
- **MUSEC 的功效增益大于 RABR**：4.5–5.6 pp vs 0.3–1.1 pp。一个合理读法是：标准方法（WS/UWS）约 83–88%，离 90% 还有空间；RABR 在 $\theta_2=0.60$ 已到 92%，接近天花板。**增益大小取决于设计离目标有多远，而不是 DNN 本身有多「强」。**

## 图 8.2　表 8.1 / 8.2 的 DNN、WS、UWS 对比

```html
<div class="viz" data-viz id="viz-08-performance">
  <div class="viz-head">
    <p class="viz-title">图 8.2　两种设计下的 Ⅰ 类错误与功效</p>
    <p class="viz-sub">数据逐格取自表 8.1（RABR，印刷 153）与表 8.2（MUSEC，印刷 154）。切换设计与指标；柱高为百分比。Ⅰ 类错误图有 5% 参考线，功效图有 90% 参考线。所有数字是原书模拟结果，不是本讲重跑。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v8-case">设计 / 表</label>
        <select id="v8-case">
          <option value="rabr">RABR · 表 8.1</option>
          <option value="musec">MUSEC · 表 8.2</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v8-metric">指标</label>
        <select id="v8-metric">
          <option value="typeI">Ⅰ 类错误</option>
          <option value="power">功效</option>
        </select>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v8-perf" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v8-perf-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>DNN</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>WS（加权）</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>UWS（非加权）</span>
    </div>
  </div>
</div>
<script>
(function () {
  var DATA = {
    rabr: {
      typeI: {
        labels: ["0.37 / 0.37", "0.47 / 0.47", "0.57 / 0.57"],
        dnn: [5.1, 4.8, 4.8], ws: [5.1, 5.1, 5.1], uws: [3.6, 3.3, 3.7],
        title: "RABR：H0 下共同 θ 取 0.37 / 0.47 / 0.57"
      },
      power: {
        labels: ["θ2=0.58", "θ2=0.60", "θ2=0.62"],
        dnn: [83.0, 92.4, 97.2], ws: [81.9, 91.8, 96.9], uws: [80.0, 90.6, 96.3],
        title: "RABR：θ1=0.47，θ2 取 0.58 / 0.60 / 0.62"
      }
    },
    musec: {
      typeI: {
        labels: ["0.17 / 0.17", "0.27 / 0.27", "0.37 / 0.37", "0.47 / 0.47"],
        dnn: [4.9, 5.1, 4.9, 4.9], ws: [5.0, 5.0, 5.0, 5.0], uws: [4.5, 4.8, 4.8, 5.2],
        title: "MUSEC：H0 下共同 θ 取 0.17 / 0.27 / 0.37 / 0.47"
      },
      power: {
        labels: ["θ2=0.39", "θ2=0.40", "θ2=0.41"],
        dnn: [87.4, 91.3, 93.8], ws: [82.9, 85.9, 88.2], uws: [83.6, 86.4, 88.5],
        title: "MUSEC：θ1=0.27，θ2 取 0.39 / 0.40 / 0.41"
      }
    }
  };
  function init() {
    var host = document.getElementById("viz-08-performance");
    var canvas = document.getElementById("v8-perf");
    if (!host || !canvas || !window.Cases) return;
    var C = window.Cases;
    var caseSel = document.getElementById("v8-case");
    var metricSel = document.getElementById("v8-metric");
    var read = document.getElementById("v8-perf-readout");

    function fmtPct(v) { return v.toFixed(1) + "%"; }
    function gains(a, b) {
      return a.map(function (v, i) { return v - b[i]; });
    }
    function draw() {
      var c = DATA[caseSel.value];
      var metric = metricSel.value;
      var d = c[metric];
      var n = d.labels.length;
      var isTypeI = metric === "typeI";
      var chart = new C.Chart(canvas, {
        height: 320,
        margin: { top: 18, right: 18, bottom: 58, left: 56 },
        xDomain: [-0.55, n - 0.45],
        yDomain: isTypeI ? [0, 8] : [70, 100],
        yTickValues: isTypeI ? [0, 2, 4, 6, 8] : [70, 80, 90, 100],
        xTickValues: d.labels.map(function (_, i) { return i; }),
        xFormat: function (v) {
          var i = Math.round(v);
          return i >= 0 && i < n ? d.labels[i] : "";
        },
        yFormat: function (v) { return v.toFixed(0) + "%"; },
        xLabel: isTypeI ? "零假设参数组" : "备择参数组",
        yLabel: isTypeI ? "Ⅰ 类错误率" : "功效"
      }).setScales([], []).axes();
      var w = 0.23;
      var offs = [-0.29, -0.03, 0.23];
      var series = [d.dnn, d.ws, d.uws];
      var colors = ["var(--series-1)", "var(--series-2)", "var(--series-3)"];
      var base = isTypeI ? 0 : 70;
      for (var s = 0; s < 3; s++) {
        var arr = series[s];
        for (var i = 0; i < n; i++) {
          chart.rect(i + offs[s], base, w, arr[i] - base, { color: colors[s], radius: 2 });
          chart.text(chart.x(i + offs[s] + w / 2), chart.y(arr[i]) - 6,
                     fmtPct(arr[i]), { anchor: "middle", size: 9, color: "var(--ink-2)" });
        }
      }
      chart.hline(isTypeI ? 5 : 90, {
        color: "var(--line-strong)",
        dash: "4 4",
        label: isTypeI ? "5% 标称" : "90% 参考"
      });
      var gWs = gains(d.dnn, d.ws);
      var gUws = gains(d.dnn, d.uws);
      var minDnn = Math.min.apply(null, d.dnn);
      var maxDnn = Math.max.apply(null, d.dnn);
      var minWs = Math.min.apply(null, d.ws);
      var maxWs = Math.max.apply(null, d.ws);
      var minUws = Math.min.apply(null, d.uws);
      var maxUws = Math.max.apply(null, d.uws);
      if (isTypeI) {
        read.innerHTML = "<b>" + d.title + "。</b> DNN 的 Ⅰ 类错误在 <b>" +
          minDnn.toFixed(1) + "–" + maxDnn.toFixed(1) + "%</b>；WS 为 <b>" +
          (minWs === maxWs ? minWs.toFixed(1) : minWs.toFixed(1) + "–" + maxWs.toFixed(1)) + "%</b>；UWS 在 <b>" +
          minUws.toFixed(1) + "–" + maxUws.toFixed(1) + "%</b>。" +
          (caseSel.value === "rabr"
            ? "UWS 只有 3.3–3.7%，明显保守；它低功效的一部分原因就是把 5% 的预算没用满。"
            : "UWS 在 0.47 时 5.2% 略高于 5%，说明模拟点估计有抽样波动；不能把单格 0.2 pp 的超出当成真实水平失控。") +
          " 表题说三种方法都控制在 0.05，是按模拟误差与实际校准而言，不是每一格都精确等于 5%。";
      } else {
        var g1 = gWs.map(function (v) { return (v >= 0 ? "+" : "") + v.toFixed(1); }).join(" / ");
        var g2 = gUws.map(function (v) { return (v >= 0 ? "+" : "") + v.toFixed(1); }).join(" / ");
        var note = caseSel.value === "rabr"
          ? "增益随功效接近 97% 而收窄：θ2=0.58 时 DNN 比 WS 高 1.1 pp，0.62 时只高 0.3 pp。"
          : "θ2=0.39 时 UWS（83.6%）反而略高于 WS（82.9%），但 DNN 仍以 87.4% 最高；这说明 WS 并非在每个参数点都优于 UWS。";
        read.innerHTML = "<b>" + d.title + "。</b> DNN 为 <b>" + minDnn.toFixed(1) + "–" +
          maxDnn.toFixed(1) + "%</b>，WS 为 " + Math.min.apply(null, d.ws).toFixed(1) + "–" +
          Math.max.apply(null, d.ws).toFixed(1) + "%，UWS 为 " + minUws.toFixed(1) + "–" +
          maxUws.toFixed(1) + "%。DNN−WS 逐点：<b>" + g1 + " pp</b>；DNN−UWS：<b>" +
          g2 + " pp</b>。" + note;
      }
    }
    caseSel.addEventListener("change", draw);
    metricSel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 8.2 读法**：先切到「Ⅰ 类错误」，确认三组都在 5% 附近，UWS 在 RABR 明显偏低；再切到「功效」，用读数里的逐点增益看 DNN 相对 WS/UWS 高多少。注意柱高是模拟结果，不是本讲重跑；表 8.2 的 5.2% 与 83.6% 都是原书数字，不要和本讲 R 代理的输出混在一起。

## 8.3　讨论：DNN 统计量能走多远

### 8.3.1　可推广到哪里

原书讨论（印刷 154–155）给出几个方向：

1. **成组序贯设计**：同样的「学统计量 + 学校准」框架可以用于多阶段、多 looks 的设计；阶段间相关与 alpha spending 都可以通过模拟纳入。
2. **其它两样本检验**：不限于二分类终点；连续、生存、计数终点只要可以模拟，都可以构造 $t^{(s)}$。
3. **多个终点**：可沿 Zhan et al. (2022) 的历史数据借用计算框架推广；多个终点之间的相关结构也要进入模拟。
4. **非参数检验、贝叶斯假设检验**：作者列为 future work；不是本章已完成的结论。

### 8.3.2　三个主要局限

原书明确列出三点（印刷 155）：

- **没有直观的函数形式**：DNN 统计量是一个黑箱，外部沟通（监管、DSMB、临床团队）很难用一句话解释「为什么这个数大于阈值就拒绝」。可以尝试「逆向工程」出一个近似函数形式，提高可解释性，但那只是近似，不是原网络。
- **算力成本高**：TS-DNN 要千万级模拟数据集，CV-DNN 还要百万级零假设样本；每次设计变更、参数邻域调整、网络结构重选，都要重跑。对小团队、早期开发、时间紧的试验，这是实打实的门槛。
- **模拟假设依赖**：训练参数邻域、H1 的 $\theta_2$、nuisance 分布、样本量/随机化规则，都是设计阶段写死的。实际试验若偏离（入组慢、随机化比例因供应问题改变、缺失比预期多、终点定义调整），校准就可能失效。**DNN 不是「无假设」，而是「把假设搬进了模拟器」。**

### 8.3.3　教学补充：DNN 统计量与经典统计量的关系

**（1）它学的是对数似然比，不是「魔法」。** 在平衡训练集（H0/H1 各一半）下，贝叶斯后验 log-odds 等于对数似然比加常数。TS-DNN 最小化交叉熵，就是在逼近这个量。若真实 $d$ 是线性的，logistic 回归可以做得一样好；DNN 的增量来自非线性与设计特征交互。**不要因为用了神经网络，就以为它自动优于 z 检验；必须用模拟比较，且比较时 Ⅰ 类错误要对齐。**

**（2）训练集与校准集必须独立。** TS-DNN 用 H0+H1 训练；CV-DNN 用**另一批** H0 模拟训练。若把 TS-DNN 训练时的 H0 分位数直接当临界值，就是「用训练集的分位数校准训练集」，会乐观。图 8.3 用一个人工构造的零分布演示这一点：当零分布随 $\theta_1$ 变化时，拿训练 $\theta$ 的阈值去套测试 $\theta$，Ⅰ 类错误会偏离 5%。

**（3）临界值随设计参数变化，不能用一个常数。** CV-DNN 的输入 $t^{(c)}=(\theta_1,\eta_1,\eta_2)$ 就是为此存在。二分类 RABR 没有额外 nuisance，所以 $t^{(c)}$ 退化成 $\theta_1$；一般情形下还要包含 $\eta$。这也解释了为什么表 8.2 的 0.034 只能用于那个设计/那个统计量尺度，不能搬到另一个试验。

**（4）它只做检验，不做估计。** DNN 给的是「拒绝/不拒绝」，没有直接给效应量、置信区间或临床解释。要报告获益大小，仍需另做估计（例如风险差、响应率差、WIN 比值等）。监管沟通通常要求「检验 + 估计 + 敏感性分析」成套，不能只交一个黑箱阈值。

**（5）算力账本。** 以 RABR 为例：

$$
\text{TS 训练数据集}=A(B_0+B_1)=500\times 20{,}000=10^7,
$$

$$
\text{CV 训练数据集}=A B'=500\times 10^6=5\times 10^8\quad(\text{若 }B'\text{ 按每组理解}).
$$

若每个数据集平均 600 例，后者对应 $3\times10^{11}$ 级别的患者模拟；即使向量化、并行化，也不是普通笔记本能随手完成的任务。**这就是为什么原书把「extensive computational resources」列为局限，而不是一句客套话。**

## 图 8.3　临界值为什么必须随设计参数校准

```html
<div class="viz" data-viz id="viz-08-calibration">
  <div class="viz-head">
    <p class="viz-title">图 8.3　固定阈值 vs 随参数校准</p>
    <p class="viz-sub">教学构造，不是原书 DNN 的模拟。令零假设统计量 S ~ N(0, σ²(θ))，σ(θ)=1+3(θ−0.47)²。若用训练参数 θ<sub>train</sub> 的 95% 分位数作阈值，却在 θ<sub>test</sub> 的数据上使用，Ⅰ 类错误会偏离 5%；CV-DNN 相当于按 θ<sub>test</sub> 重新校准。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v8-theta-train">训练参数 θ<sub>train</sub></label>
        <input id="v8-theta-train" type="range" min="0.15" max="0.80" step="0.01" value="0.47">
        <span class="ctl-val" id="v8-theta-train-val">0.47</span>
      </div>
      <div class="ctl">
        <label for="v8-theta-test">测试参数 θ<sub>test</sub></label>
        <input id="v8-theta-test" type="range" min="0.15" max="0.80" step="0.01" value="0.27">
        <span class="ctl-val" id="v8-theta-test-val">0.27</span>
      </div>
      <div class="ctl">
        <label for="v8-cal-mode">校准方式</label>
        <select id="v8-cal-mode">
          <option value="fixed">固定阈值（按 θ<sub>train</sub>）</option>
          <option value="cv">随 θ<sub>test</sub> 更新（CV-DNN 类比）</option>
        </select>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v8-cal" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v8-cal-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch dash" style="color:var(--series-1)"></span>训练零分布（虚线）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>测试零分布</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>临界值</span>
    </div>
  </div>
</div>
<script>
(function () {
  function erf(x) {
    var s = x < 0 ? -1 : 1;
    x = Math.abs(x);
    var t = 1 / (1 + 0.3275911 * x);
    var y = 1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x);
    return s * y;
  }
  function ncdf(z) { return 0.5 * (1 + erf(z / Math.SQRT2)); }
  function sigma(th) { return 1 + 3 * Math.pow(th - 0.47, 2); }
  function pdf(z, sd) { return Math.exp(-0.5 * z * z / (sd * sd)) / (sd * Math.sqrt(2 * Math.PI)); }
  function init() {
    var host = document.getElementById("viz-08-calibration");
    var canvas = document.getElementById("v8-cal");
    if (!host || !canvas || !window.Cases) return;
    var C = window.Cases;
    var train = document.getElementById("v8-theta-train");
    var test = document.getElementById("v8-theta-test");
    var trainVal = document.getElementById("v8-theta-train-val");
    var testVal = document.getElementById("v8-theta-test-val");
    var mode = document.getElementById("v8-cal-mode");
    var read = document.getElementById("v8-cal-readout");

    function draw() {
      var thTr = parseFloat(train.value);
      var thTe = parseFloat(test.value);
      trainVal.textContent = thTr.toFixed(2);
      testVal.textContent = thTe.toFixed(2);
      var sdTr = sigma(thTr), sdTe = sigma(thTe);
      var z95 = 1.6448536269514722;
      var cFixed = z95 * sdTr;
      var cCv = z95 * sdTe;
      var cUse = mode.value === "cv" ? cCv : cFixed;
      var typeI = 1 - ncdf(cUse / sdTe);

      var chart = new C.Chart(canvas, {
        height: 300,
        margin: { top: 18, right: 18, bottom: 46, left: 52 },
        xDomain: [-4, 4],
        yDomain: [0, 0.55],
        xTickValues: [-4, -2, 0, 2, 4],
        yTickValues: [0, 0.1, 0.2, 0.3, 0.4, 0.5],
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(1); },
        xLabel: "统计量 S",
        yLabel: "零假设密度"
      }).setScales([], []).axes();
      var ptsTr = [], ptsTe = [];
      for (var i = 0; i <= 160; i++) {
        var x = -4 + (8 * i) / 160;
        ptsTr.push([x, pdf(x, sdTr)]);
        ptsTe.push([x, pdf(x, sdTe)]);
      }
      chart.line(ptsTr, { color: "var(--series-1)", width: 2, dash: "5 3", opacity: 0.9 });
      chart.line(ptsTe, { color: "var(--series-2)", width: 2.4 });
      chart.vline(cFixed, { color: "var(--series-3)", dash: "4 4" });
      chart.vline(cCv, { color: "var(--series-3)", dash: "2 3" });
      chart.text(chart.x(cFixed) + 4, chart.m.top + 10, "固定", { size: 10, color: "var(--series-3)" });
      chart.text(chart.x(cCv) + 4, chart.m.top + 25, "CV", { size: 10, color: "var(--series-3)" });

      read.innerHTML = "<b>训练 θ=" + thTr.toFixed(2) + "，测试 θ=" + thTe.toFixed(2) +
        "。</b> 零分布标准差：训练 <b>" + sdTr.toFixed(3) + "</b>，测试 <b>" + sdTe.toFixed(3) +
        "</b>。固定阈值 <b>" + cFixed.toFixed(2) + "</b>；按测试参数校准 <b>" + cCv.toFixed(2) +
        "</b>。当前使用 <b>" + (mode.value === "cv" ? "CV 类比" : "固定阈值") + "</b>，测试集 Ⅰ 类错误 = <b>" +
        (100 * typeI).toFixed(1) + "%</b>。" +
        (mode.value === "cv"
          ? " 因为阈值随测试 θ 更新，错误率恒为 5%（教学构造）。"
          : (Math.abs(thTr - thTe) < 0.005
              ? " 训练与测试相同，固定阈值正好 5%。"
              : " 训练与测试不同，固定阈值偏离 5%；这就是 CV-DNN 要解决的事。"));
    }
    train.addEventListener("input", draw);
    test.addEventListener("input", draw);
    mode.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 8.3 读法**：先把 $\theta_{\text{train}}$ 固定在 0.47，拖动 $\theta_{\text{test}}$ 从 0.47 到 0.17 或 0.80：固定阈值下 Ⅰ 类错误会低于或高于 5%；切到「CV-DNN 类比」，阈值随测试参数走，错误率回到 5%。这是**教学构造的零分布**，用来说明「为什么临界值要随设计参数变」，不是原书 TS-DNN 的真实分布。不要把图中的 $\sigma(\theta)$ 当成本章模型的公式。

## 案例复盘

| 问题 | 作者的做法 | 结果 | 教训 |
|---|---|---|---|
| RABR 下 UWS 保守、WS 固定权重未必贴合 | 用 TS-DNN 学统计量，CV-DNN 学临界值 | 表 8.1：Ⅰ 类错误 4.8–5.1%，功效 83.0/92.4/97.2%，高于 WS/UWS | 统计量可以针对设计学习；但增益只有 0.3–1.1 pp 相对 WS |
| 样本量重评估改变零分布 | 同一两阶段框架，MUSEC 引例 | 表 8.2：DNN 87.4/91.3/93.8%，比 WS 高 4.5–5.6 pp | 设计越偏离目标，DNN 的相对增益越大；0.034 是尺度阈值，不是 α |
| DNN 黑箱、算力大、模拟假设多 | 原书讨论局限与推广 | 可扩展到成组序贯、其它两样本、多终点 | 用之前要问：模拟设计是否覆盖真实场景？校准是否独立？阈值是否预先指定？ |

**一句话总结**：本章不是「深度学习替代统计学家」，而是「把统计量的选择与临界值的校准，变成一个可以用模拟数据监督学习的函数逼近问题」。它把设计知识显式地放进网络输入，换来有限但可测的功效增益；代价是黑箱、算力和对模拟假设的依赖。

## 教学补充：如果要在真实项目里评估这类方法

下面是一份「审阅清单」，不是原书内容，但把本章的风险点落到可操作问题上：

1. **设计是否写死？** 训练时的随机化比例、阶段样本量、期中规则、终点定义，必须和方案一致；任何可能改变这些规则的操作（供应中断、入组慢、方案修订）都要在敏感性模拟里覆盖。
2. **参数邻域是否覆盖真实值？** 本章 RABR 用 $\Theta=(0.15,0.8)$；如果真实 $\theta_1$ 或 $\theta_2$ 落在边界外，CV-DNN 可能外推。要求训练/校准网格覆盖 H0 与 H1 的合理范围，并在边界附近加密。
3. **训练与校准是否独立？** TS-DNN 的 H0/H1 模拟、CV-DNN 的 H0 模拟、最终验证的测试集，三者不能共用随机种子或同一批数据。否则 Ⅰ 类错误会被乐观地低估。
4. **网络结构与超参数是否预先指定？** 6 个候选结构、交叉验证、epochs、batch、dropout 都应在揭盲前确定；揭盲后调结构等于偷看数据。
5. **Ⅰ 类错误是否在多个零假设参数下检查？** 不能只报一个 $\theta$ 点的 5%；要像表 8.1/8.2 一样扫多个 H0 参数，并报告模拟的蒙特卡洛误差。
6. **功效比较是否对齐 Ⅰ 类错误？** 如果 DNN 的 Ⅰ 类错误是 5.1%、WS 是 5.1%、UWS 是 3.3%，比较功效时要说明 UWS 的低错误率；不能把「保守」当成「差」或「好」，要同时报水平与功效。
7. **有没有效应量/CI？** DNN 只给检验；临床团队还需要风险差、响应率差、NNT 等估计。方案里要写清「检验用 DNN，估计用什么」。
8. **监管沟通材料是否足够？** 至少要有：模拟设计、参数网格、网络结构、训练/校准流程、Ⅰ 类错误表、功效表、敏感性分析、可解释性说明。只交一个黑箱阈值通常不够。

## 练习

<div class="exercise">
<div class="ex-num">练习 8.1　写出假设与参数</div>
<p>写出本章的 $H_0$、$H_1$，说明 $\theta_j$ 与 $\eta_j$ 的角色；为什么说这是「复合」假设？单侧 $\alpha$ 在哪个参数点上定义？</p>
<details><summary>展开答案</summary>
<div>
<p>$H_0:\theta_1=\theta_2$，$H_1:\theta_1\lt\theta_2$，$j=1$ 安慰剂、$j=2$ 治疗。$\theta_j$ 是感兴趣的标量（如应答率），$\eta_j$ 是 nuisance 向量（如基线分布、离散度）。说「复合」是因为 H0 不是单个分布，而是所有满足 $\theta_1=\theta_2$ 的 $\eta_1,\eta_2$ 组合；检验要对整个 nuisance 空间控制水平。单侧 Ⅰ 类错误在边界 $\theta_1=\theta_2$ 处定义；H1 只放治疗更好的方向。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.2　$t^{(s)}$ 与 $t^{(c)}$ 的维数</div>
<p>一般情形下 $t^{(s)}$ 与 $t^{(c)}$ 各含什么？RABR 二分类案例中 $t^{(s)}$ 的 6 个分量是什么？为什么最后两个分量不是「充分统计量」？</p>
<details><summary>展开答案</summary>
<div>
<p>一般 $t^{(s)}=\{\hat\theta(x_1),\hat\theta(x_2),\hat\eta(x_1),\hat\eta(x_2)\}$，维数 $w^{(s)}$；$t^{(c)}=(\theta_1,\eta_1,\eta_2)$，维数 $1+2w$。RABR 的 6 个分量是 $\hat\theta\{x_1^{(1)}\},\hat\theta\{x_2^{(1)}\},\hat\theta\{x_1^{(2)}\},\hat\theta\{x_2^{(2)}\},n_1^{(2)},n_2^{(2)}$。前四个是阶段应答率，后两个是第二阶段样本量；样本量不是 $\theta$ 的充分统计量，但自适应设计下零分布依赖实际分配，必须作为设计特征输入。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.3　logit 与后验概率</div>
<p>证明 $\operatorname{logit}\Pr(y=1\mid t)=\log[f_1(t)/f_0(t)]+\log[\Pr(y=1)/\Pr(y=0)]$。若训练集 H0/H1 各一半，第二项是什么？为什么 $q$ 与 $p=\operatorname{sigmoid}(q)$ 给出同一个检验？</p>
<details><summary>展开答案</summary>
<div>
<p>由贝叶斯公式，$\Pr(y=1\mid t)/\Pr(y=0\mid t)=[f_1(t)\Pr(y=1)]/[f_0(t)\Pr(y=0)]$，取对数即得。若两类先验各 1/2，第二项为 0，logit 后验等于对数似然比。$p=\operatorname{sigmoid}(q)$ 是严格单调变换，$q\gt c$ 等价于 $p\gt\operatorname{sigmoid}(c)$；只要临界值同步变换，拒绝域相同。用 $q$ 只是数值上方便。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.4　TS-DNN 的训练样本量</div>
<p>RABR 设定 $A=500$、$B_0=B_1=10^4$。TS-DNN 训练样本总数是多少？若每个数据集平均 600 例，总共模拟多少患者人次？这说明什么？</p>
<details><summary>展开答案</summary>
<div>
<p>$A(B_0+B_1)=500\times(10^4+10^4)=10^7$ 个数据集；按 600 例/数据集，约 $6\times10^9$ 患者人次。还没算 CV-DNN 的 $B'=10^6$（若每组则是 $5\times10^8$ 个零假设数据集）。这说明计算成本是该方法的主要限制之一，不是「跑一次代码」的量级。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.5　CV-DNN 的标签与独立性</div>
<p>CV-DNN 的输出标签 $y_a^{(c)}$ 是什么？为什么不能直接用 TS-DNN 训练集的 H0 统计量分位数做临界值？</p>
<details><summary>展开答案</summary>
<div>
<p>对每组设计参数 $t_a^{(c)}$，在 H0 下模拟 $B'$ 个新数据集，用已训练 TS-DNN 算统计量，取上 $\alpha$ 分位数作为 $y_a^{(c)}$。TS-DNN 的 H0 训练样本已经参与了网络拟合；再用同一批样本的分位数，会让临界值「见过」训练数据，产生乐观偏差，测试集 Ⅰ 类错误可能高于 5%。CV-DNN 必须用独立模拟的 H0 数据校准。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.6　决策规则与 0.034</div>
<p>写出观测数据上的拒绝规则。表 8.2 表题中的 0.034 是什么？如果把它当成 $\alpha$，会犯什么错？</p>
<details><summary>展开答案</summary>
<div>
<p>若 $q\{\tilde t^{(s)};\hat\psi^{(s)}\}\gt q\{\tilde t^{(c)};\hat\psi^{(c)}\}$，拒绝 H0。0.034 是 DNN 统计量 $q$ 上的临界值，不是 Ⅰ 类错误率；它由零假设模拟校准到名义 5% 附近。把它当 $\alpha$ 会误以为试验只允许 3.4% 的错误率，或反过来以为实际 Ⅰ 类错误就是 3.4%；两者都不对。真正的水平要看表 8.2 的 4.9–5.1% 模拟结果。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.7　表 8.1 的增益</div>
<p>算 DNN 相对 WS、UWS 在 $\theta_2=0.58,0.60,0.62$ 的百分点增益；为什么增益随 $\theta_2$ 增大而缩小？UWS 的功效为什么最低？</p>
<details><summary>展开答案</summary>
<div>
<p>DNN−WS：83.0−81.9=+1.1；92.4−91.8=+0.6；97.2−96.9=+0.3 pp。DNN−UWS：83.0−80.0=+3.0；92.4−90.6=+1.8；97.2−96.3=+0.9 pp。随着 $\theta_2$ 增大，三者都逼近 97–100% 的天花板，可提升空间变小，所以绝对增益收窄。UWS 的 Ⅰ 类错误只有 3.3–3.7%，明显保守，浪费了 5% 预算，因此功效最低；这不是「UWS 更安全」，而是「水平没用满」。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.8　表 8.2 的排序细节</div>
<p>表 8.2 在 $\theta_2=0.39$ 时 WS=82.9%、UWS=83.6%，UWS 反而更高。这能否推翻「DNN 始终更高」？读表时还应报告什么？</p>
<details><summary>展开答案</summary>
<div>
<p>不能。表题说的是 DNN 相对 WS 与 UWS 始终更高；三行 DNN 分别是 87.4、91.3、93.8，确实都最高。UWS 在 0.39 时略高于 WS 只说明「WS 并非每个参数点都优于 UWS」，不冲突。读表还应报告：每个点的 Ⅰ 类错误、模拟的蒙特卡洛误差、参数邻域、功效目标；不能只用一个平均排序或单点结论。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.9　RABR 的设计算术</div>
<p>RABR 预热 400 例 1:1；促效分支第二阶段 400 例、治疗:安慰剂=2:1；无效分支第二阶段 40 例 1:1。分别算两条分支的总样本量与最终两组人数（按期望分配取整）。</p>
<details><summary>展开答案</summary>
<div>
<p>促效：总 N=400+400=800；预热各 200；第二阶段治疗 400×2/3≈267、安慰剂 133；最终治疗 467、安慰剂 333。无效：总 N=400+40=440；预热各 200；第二阶段各 20；最终 220/220。注意 2:1 是第二阶段才启用，不是整个试验；取整会因区组设计略有差异。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.10　给方案审阅者的三个问题</div>
<p>如果你要在真实 Ⅲ 期方案里采用本章方法，列出至少三个必须提前写进 SAP/模拟报告的问题，并说明不写会有什么后果。</p>
<details><summary>展开答案</summary>
<div>
<p>示例：①训练/校准/验证三套模拟是否独立？不独立会高估 Ⅰ 类错误控制。②参数邻域与 H1 的 $\theta_2$ 是否覆盖真实可能值？不覆盖会外推，校准失效。③网络结构、超参数、临界值调参是否在揭盲前预先指定？揭盲后调会破坏 Ⅰ 类错误。还可加：设计规则变更的敏感性模拟、效应量/CI 的单独估计、监管沟通材料。答案不唯一，关键是把「模拟假设、独立性、预先指定」说清。</p>
</div>
</details>
</div>

## 英汉术语

| 英文 | 中文 | 一句话 |
|---|---|---|
| deep neural network (DNN) | 深度神经网络 | 多层非线性映射 |
| test statistic DNN (TS-DNN) | 检验统计量 DNN | 学「数据像 H1 还是 H0」的网络 |
| critical value DNN (CV-DNN) | 临界值 DNN | 学「给定设计参数，阈值多少」的网络 |
| composite hypothesis | 复合假设 | 含 nuisance 参数的假设 |
| nuisance parameter | 滋扰参数 | 不直接关心但影响分布 |
| sufficient statistic | 充分统计量 | 含样本中关于参数的全部信息 |
| logit | 对数几率 | $\log[p/(1-p)]$ |
| sigmoid | S 型函数 | $1/[1+\exp(-u)]$ |
| linear predictor | 线性预测子 | 网络末层前的线性组合 |
| ReLU | 修正线性单元 | $\max(0,u)$ |
| binary cross-entropy | 二元交叉熵 | 式 (4) 的损失 |
| Monte Carlo simulation | 蒙特卡洛模拟 | 用随机模拟逼近分布 |
| parameter neighborhood | 参数邻域 | 训练时抽参数的取值范围 |
| empirical quantile | 经验分位数 | 由模拟样本排序得到的分位点 |
| critical value | 临界值 | 拒绝域的边界 |
| type I error rate | Ⅰ 类错误率 | H0 下错误拒绝的概率 |
| power | 功效 | H1 下正确拒绝的概率 |
| response adaptive block randomization (RABR) | 应答自适应区组随机化 | 按应答调整后续分配 |
| weighted statistic (WS) | 加权统计量 | 阶段统计量按权重合并 |
| unweighted statistic (UWS) | 非加权统计量 | 不加权/取标称临界值的统计量 |
| sample size reassessment | 样本量重评估 | 期中根据数据调整样本量 |
| MUSEC | 多发性硬化与大麻提取物试验 | 本章样本量重评估引例 |
| ACTT | 适应性 COVID-19 治疗试验 | RABR 参数的启发来源 |
| interactive response technology (IRT) | 交互式应答技术 | 用于随机化与药物分配 |
| cross-validation | 交叉验证 | 选网络结构的留出法 |
| dropout | 随机失活 | 训练时丢弃节点防过拟合 |
| epoch | 轮次 | 训练集过一遍 |
| batch size | 批大小 | 每次参数更新的样本数 |
| calibration | 校准 | 用零假设模拟定阈值 |
| decision function | 决策函数 | 数据到拒绝/不拒绝的映射 |
| transfer learning | 迁移学习 | 用已学知识解新问题 |
| backward engineering | 逆向工程 | 从网络近似出可解释函数 |
| group sequential design | 成组序贯设计 | 多次期中分析的设计 |
| multiple endpoints | 多个终点 | 同时检验多个结局 |
| nonparametric testing | 非参数检验 | 不依赖分布族的检验 |
| Bayesian hypothesis testing | 贝叶斯假设检验 | 用先验/后验做检验 |

## 易错点

1. **把 $q$ 当概率**。$q$ 是线性预测子/对数几率，可正可负；$p=\operatorname{sigmoid}(q)$ 才是概率。比较 $q$ 与临界值，不要比较 $p$ 与 0.034。
2. **把 0.034 当 $\alpha$**。表 8.2 的 0.034 是统计量尺度上的阈值；真正的 Ⅰ 类错误是表里的 4.9–5.1%。
3. **以为 DNN 没有假设**。训练参数邻域、H1 的 $\theta_2$、nuisance 分布、设计规则都是假设；偏离就会失效。
4. **用训练集的分位数做临界值**。TS-DNN 的 H0 训练样本已经参与拟合；必须用独立 H0 模拟（CV-DNN）校准。
5. **把 TS-DNN 与 CV-DNN 的训练集混用**。前者用 H0+H1 学方向，后者只用 H0 学阈值；混用会泄漏 H1 信息。
6. **以为标签是患者应答**。$y=1/0$ 标记的是「整个数据集来自 H1/H0」，不是患者是否缓解。
7. **把 UWS 的低 Ⅰ 类错误当优点**。3.3–3.7% 是保守，浪费了 5% 预算，直接导致功效最低。
8. **只比功效、不比 Ⅰ 类错误**。UWS 功效低部分因为它保守；比较时必须同时报水平与功效。
9. **把表 8.2 的 0.034 搬到另一个设计**。阈值依赖统计量尺度、设计参数、训练网络；不能通用。
10. **以为 DNN 结果可以从本章复现**。原书没给权重、代码、种子；表 8.1/8.2 是模拟结果，不是可逐位重跑的公开分析。
11. **把 WS 当「总是优于 UWS」**。表 8.2 在 $\theta_2=0.39$ 时 UWS 83.6% > WS 82.9%；要逐点看。
12. **把 RABR 的 2:1 用到整个试验**。2:1 只在促效分支的第二阶段；预热期是 1:1。
13. **把 400/40 当成总样本量**。第二阶段是 400 或 40，加上预热 400，总 N 是 800 或 440。
14. **把「DNN 更高」推广到所有设计**。增益依赖设计离目标有多远；RABR 高功效区只有 0.3–1.1 pp。
15. **把检验统计量当效应量**。DNN 只给拒绝/不拒绝，不给风险差、CI、NNT；临床解释要另做估计。

## 原书问题记录

1. **引言交叉引用与章内小节不一致**（印刷 149）：正文说方法在「Section 2」、案例在「Section 3」、讨论在「Section 4」，但本章小节编号是 8.1、8.2、8.3；这是原书沿用论文式编号留下的错位。本讲按 8.1/8.2/8.3 定位（source_issues #20）。
2. **译本英文块拼写错误**（印刷 151，PDF 162）：译本英文原文写「we computer the vector of sufficient statistics」，英文 PDF 为「we compute」。这是译本转录/OCR 的拼写错误，不影响中文理解；本讲按「compute/计算」表述（source_issues #21）。
3. **符号重名与组别记号不一致**（印刷 150）：$H_1,H_2\subseteq\mathbb R^w$ 被用来表示 nuisance 参数邻域，和备择假设 $H_1$ 重名；同段又写 $x_j,j=p,t$，随后改用 $j=1,2$。本讲把邻域改称「参数邻域」，组别统一用 $j=1,2$；读原书时靠上下文区分（source_issues #22）。
4. **表 8.2 的 0.034 未说明尺度**（印刷 154）：表题说「fine-tuned critical value of 0.034」，正文没有定义这个数在哪个尺度、如何调出。读者容易误当 $\alpha$。本讲明确它是 $q$ 上的阈值，并说明不是 3.4% 的 Ⅰ 类错误（source_issues #23）。
5. **$B'=10^6$ 的口径不明**（印刷 153）：原书说 CV-DNN 的 output 在 $B'=10^6$ 个 H0 样本上计算，但没说明这是每个参数组还是总计；若按每组，总量是 $A B'=5\times10^8$。本讲两种读法都给出，不把算力账写成唯一版本（记录为表述不清，不单列为编号问题）。

## 复习清单

- [ ] 能说出为什么自适应设计让传统「统计量 + 临界值」流程变复杂
- [ ] 能写出 $H_0:\theta_1=\theta_2$ 与 $H_1:\theta_1\lt\theta_2$，解释复合假设
- [ ] 能写出 $t^{(s)}$ 的四个分量与 $t^{(c)}$ 的三类分量
- [ ] 能解释 $d\{t^{(s)}\}=\operatorname{logit}\Pr(y=1\mid t^{(s)})$ 与似然比的关系
- [ ] 能说出 TS-DNN 的标签、损失、激活函数与训练样本总数
- [ ] 能说出 CV-DNN 的标签是「上 $\alpha$ 分位数」，损失是 MSE
- [ ] 能写出观测数据的拒绝规则
- [ ] 能说出 RABR 的 400 预热、1.9 门槛、400/40、2:1 与总 N 800/440
- [ ] 能逐格复述表 8.1 的 Ⅰ 类错误与功效
- [ ] 能算 DNN−WS 的 +1.1/+0.6/+0.3 pp 与 DNN−UWS 的 +3.0/+1.8/+0.9 pp
- [ ] 能逐格复述表 8.2，并指出 $\theta_2=0.39$ 时 UWS > WS
- [ ] 能算表 8.2 的 DNN−WS +4.5/+5.4/+5.6 pp
- [ ] 能解释 0.034 是统计量尺度阈值，不是 $\alpha$
- [ ] 能说出 TS-DNN 与 CV-DNN 训练集为什么必须分开
- [ ] 能说出三个主要局限：无直观函数形式、算力、模拟假设依赖
- [ ] 能说出可推广方向：成组序贯、其它两样本、多终点、非参数/贝叶斯
- [ ] 能说出 DNN 只做检验、不做效应量/CI
- [ ] 能说出下一讲的主题

## 下一讲

第 9 章 **借助 BART 扩展纳入历史数据预测 Ⅲ 期结果**（印刷 156–172，PDF 167–183；译本 `chapter17.html`）。第 8 章用模拟数据训练一个「设计专用」的检验统计量；第 9 章换一个方向：用 BART（Bayesian additive regression trees）把历史对照信息纳入 Ⅲ 期结果的预测，重点在 CoxBART、借用强度与预测校准。两章的共同点是都用机器学习/贝叶斯非参数方法处理「标准方法不够贴合」的问题；区别是第 8 章学的是**检验统计量与临界值**，第 9 章学的是**结局预测与历史 borrowing**。

> **读法建议**：先读 8.1.2–8.1.4，把「TS-DNN 学方向、CV-DNN 学阈值」两句话记住；再看表 8.1/8.2，用图 8.2 切换设计核对每一格。最后把图 8.3 的 $\theta_{\text{train}}$ 固定、拖动 $\theta_{\text{test}}$，看固定阈值怎样偏离 5%——这比记「DNN 提高功效」更重要：**功效的前提是校准；校准的前提是设计假设被写清楚。**
