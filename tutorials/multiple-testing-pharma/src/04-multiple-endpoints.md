# 第 4 章　临床试验中的多终点分析

<div class="meta">
<p><strong>原书</strong>：第 4 章，Ajit C. Tamhane、Alex Dmitrienko，印刷页 131–164（PDF 145–178）。</p>
<p><strong>定位</strong>：第 3 章处理「多个剂量」，本章处理「多个终点」。同样是多重性问题，但推断目标从「哪一个剂量有效」变成「哪些终点有效、能否合并成一个总体结论」。本章把多终点问题分成四类：至少一个、全局、全或无、优效-非劣效；每类对应不同的原假设结构与不同的程序。</p>
<p><strong>读法</strong>：先读 4.2 的四个推断目标与 (4.1)–(4.3) 的集合结构，这是全章的骨架；4.3 的 p 值程序与第 2 章高度重叠，重点看固定序列、fallback 与 4A 的 α 分配；4.4 的 OLS/GLS 是本章的数学核心，抓住 $t_{\mathrm{OLS}}=J't/\sqrt{J'RJ}$ 与操作化效应量；4.5 的 min 检验与 4.6 的 Tamhane–Logan 程序是两种相反的取舍，放在一起读。</p>
</div>

本讲继续区分<strong>作者观点</strong>（原书立场）、<strong>领域共识</strong>（定义、定理、监管惯例）与<strong>教学补充</strong>（本教程的推导、R 复算、跨章连接）。本章的公式编号只沿用原书的 (4.1)–(4.3)；4.3 之后原书多用不编号的显示公式，本讲按小节引用，不虚构编号。

## 学习目标

读完这一讲，你应该能够：

1. 用自己的话区分多终点分析的四类推断目标：至少一个、全局、全或无、优效-非劣效。
2. 写出 (4.1)–(4.3) 的 UI、全局点原假设与 IU 结构，并解释为什么它们的多重性调整方向相反。
3. 说明 FDR 为什么通常不适用于确证性多终点试验。
4. 构造加权 Bonferroni 与 PAAS 的 α 分配，并计算 Carvedilol 例中的 $\alpha_2$。
5. 写出固定序列与 fallback 的检验规则，解释「use it or lose it」以及两者的功效差异。
6. 解释 4A 程序的 $\alpha_2(p_{(m_1)})$ 曲线，并说明它与 fallback 的区别。
7. 写出单步参数化程序与参数化 fallback 的临界值递归，说明广义多元 $t$ 分布为什么难算。
8. 复述 bootstrap 至少一个程序的算法，并说明它相对 Bonferroni 的功效增益来源。
9. 写出 OLS/GLS 统计量、操作化效应量与样本量公式，并解释 GLS 的负权重问题。
10. 用骨关节炎例子计算 $t_{\mathrm{OLS}}$、p 值与所需样本量。
11. 说明 Läuter 与 Follmann 程序的局限，以及似然比程序为什么可能非单调。
12. 写出 min 检验、最不利配置与样本量乘子，解释全或无为什么保守。
13. 写出 Tamhane–Logan 的 $t_{\max}^{(S)}$、$t_{\min}^{(N)}$ 与拒绝规则，并用阿尔茨海默例子判断哪个终点优效、哪个非劣效。
14. 比较 min 检验与优效-非劣效程序在同一个例子上的结论差异。
15. 说明全局程序显著之后，如何用闭合原则对单个终点作校正推断。

## 先修检查

- <strong>第 2 章</strong>：FWER 强控制、闭合原则、Bonferroni/Holm/Hochberg、固定序列、fallback、bootstrap 校正 p 值。本章会直接复用这些程序；不熟的话先回看 2.3、2.6、2.8。
- <strong>第 3 章</strong>：对比检验、$t_{\max}$、多元 $t$ 分布、同时置信区间。本章的 $t_{\mathrm{OLS}}$ 与 $t_{\max}$ 是同一类「并交」思想的不同聚合方式。
- <strong>多元正态</strong>：协方差矩阵 $\boldsymbol\Sigma$、相关矩阵 $\mathbf R$、多元正态的线性组合、非中心 $t$ 分布。4.4 的 OLS/GLS 与 4.5 的 min 检验都建立在多元正态模型上。
- <strong>矩阵</strong>：$\mathbf R^{-1}$、二次型 $J'\mathbf R J$、加权最小二乘。若只记得「$J$ 是全 1 向量」，也够开始。
- <strong>R 基础</strong>：`pt()`、`qnorm()`、`pmvnorm()`、`uniroot()`。本章的 R 脚本会用 `mvtnorm::pmvnorm()` 复算 min 检验的样本量乘子。

缺先修时，先补这五行：

$$t_k=\frac{\bar X_{1\cdot k}-\bar X_{2\cdot k}}{s_k\sqrt{1/n_1+1/n_2}},\qquad k=1,\ldots,m.$$

$$\text{UI：}H_I=\bigcap_{i=1}^m H_i\quad\text{对}\quad K_U=\bigcup_{i=1}^m K_i.$$

$$\text{IU：}H_U=\bigcup_{i=1}^m H_i\quad\text{对}\quad K_I=\bigcap_{i=1}^m K_i.$$

$$\text{OLS：}t_{\mathrm{OLS}}=\frac{J't}{\sqrt{J'\mathbf R J}},\qquad \text{GLS：}t_{\mathrm{GLS}}=\frac{J'\mathbf R^{-1}t}{\sqrt{J'\mathbf R^{-1}J}}.$$

$$\text{min 检验：}t_{\min}=\min_{1\le i\le m}t_i\ge t_\alpha(\nu).$$

---

## 4.1 引言：四个例子，四条路线

多终点问题不是「多个终点各做一次检验」这么简单。终点之间的关系、试验要回答的问题、监管声明的结构，决定了应该用哪一类程序。原书用四个例子把路线分开（印刷页 131–132）：

1. **至少一个**：每个终点都能独立提供疗效证据，只要至少一个终点显著，试验就算阳性。VEST 试验的死亡率与死亡率+心衰患病率、PRAISE-I 的死亡率+心血管患病率与死亡率，都是这种结构。
2. **复合终点**：把多个事件合并成一个终点，患者经历任一事件即算达到。LIFE 试验把心血管死亡、心肌梗死与卒中合成一个主要终点。
3. **全局**：各终点在生物学上相关，关心的是治疗的总体效应，而不是某一个终点的大效应。米托蒽醌多发性硬化试验用五个临床指标的总体效应评价治疗。
4. **全或无**：只有所有终点都显著，试验才算阳性。偏头痛、阿尔茨海默病、骨关节炎的若干试验采用这种严格标准。

这四类对应四种原假设结构：

| 目标 | 原假设 | 备择 | 多重性方向 |
|---|---|---|---|
| 至少一个 | 所有终点都无效（交集） | 至少一个有效（并集） | 控制「错误宣称至少一个有效」的 FWER |
| 全局 | 所有终点都无差异（点原假设） | 至少一个有效、其余不劣 | 用一个总体统计量汇集证据 |
| 全或无 | 至少一个终点无效（并集） | 所有终点都有效（交集） | 每个终点都要在 $\alpha$ 下显著，极保守 |
| 优效-非劣效 | 没有优效，或至少一个终点劣效 | 至少一个优效且全部非劣效 | 优效部分做多重性调整，非劣效部分用 IU |

本章假定所有终点都是主要终点或共同主要终点。主要、次要、探索性的层次结构属于第 5 章的门控程序；本章不处理「先看主要、再看次要」的逻辑限制。

<figure class="note">
<p><strong>教学补充：复合终点与全局程序的区别。</strong>复合终点是把多个事件合并成一个变量，再做单次检验；全局程序是保留多个变量，用一个统计量汇集它们的证据。前者不利用终点间的相关性，后者利用；前者的效应定义依赖合并规则（例如死亡与心梗谁先发生），后者依赖多元分布假定。两者都能降低维数，但代价不同。</p>
</figure>

---

## 4.2 推断目标

设 $\delta_i$ 是第 $i$ 个终点的真实治疗效应（均值差、比值比、对数风险比等），$i=1,\ldots,m$。治疗在第 $i$ 个终点上有效，就是 $\delta_i>0$（方向按「越大越好」统一）。四类目标如下。

### 4.2.1 至少一个程序

如果每个终点都独立具有临床意义、并可能对应各自的监管声明，多终点问题就是一个标准的多重检验问题。全局假设是各终点原假设的交：

$$H_I=\bigcap_{i=1}^m(\delta_i\le0)\quad\text{对}\quad K_U=\bigcup_{i=1}^m(\delta_i>0). \tag{4.1}$$

只要有一个 $H_i$ 被拒绝，$H_I$ 就被拒绝。这是并交（UI）问题，需要多重性调整，把 FWER

$$\mathrm{FWER}=P\{\text{拒绝至少一个真假设}\}$$

控制在 $\alpha$ 以下，而且是强控制：不论哪些假设真、哪些假，都不超过 $\alpha$。

**FDR 为什么通常不适用。** Benjamini–Hochberg 的 FDR 适合检验大量假设、允许一定比例的假阳性；多终点试验通常只有几个终点，且是确证性的，用于药物审批与标签。FDR 也不是为「主要/共同主要/次要的层次结构」与「优效-非劣效混合决策」设计的。把 FDR 用在确证性多终点试验上，是把探索性工具放到了确证性场景。

### 4.2.2 全局程序

如果关心的是治疗的总体效应，而不是某一个终点的大效应，原假设是「所有终点都没有差异」的点原假设，备择是「所有终点都不劣、至少一个有效」：

$$H_I^*:\delta_i=0\ \text{对所有 }i\quad\text{对}\quad K_U^*:\delta_i\ge0\ \text{对所有 }i,\ \text{且至少一个 }\delta_i>0. \tag{4.2}$$

Hotelling 的 $T^2$ 检验不适合这个方向，因为它是双侧的，对单侧备择缺乏功效。全局程序用一个单侧统计量汇集各终点的 $t$ 统计量，并利用它们的相关性；这一点与复合终点不同：复合终点把多个变量合并成一个，全局程序保留多个变量、在多元分布下汇集证据。

### 4.2.3 全或无程序

如果要求治疗在所有终点上都有效，全局假设是各终点原假设的并：

$$H_U=\bigcup_{i=1}^m(\delta_i\le0)\quad\text{对}\quad K_I=\bigcap_{i=1}^m(\delta_i>0). \tag{4.3}$$

要拒绝 $H_U$，必须证明所有 $H_i$ 都为假。这是交并（IU）问题，对应 4.5 节的 min 检验。它不需要多重性调整，但非常保守：每个终点都必须在 $\alpha$ 下显著，而最不利配置会让其中一个终点恰好无效、其余终点效应无穷大。

### 4.2.4 优效性-非劣效性程序

全或无太严，至少一个又太松。折中方案是：至少一个终点优效，其余所有终点非劣效。

设 $\eta_k\ge0$ 是优效性阈值（通常为 0），$\varepsilon_k>0$ 是非劣效性阈值。第 $k$ 个终点的优效性检验为

$$H_k^{(S)}:\delta_k\le\eta_k\quad\text{对}\quad K_k^{(S)}:\delta_k>\eta_k,$$

非劣效性检验为

$$H_k^{(N)}:\delta_k\le-\varepsilon_k\quad\text{对}\quad K_k^{(N)}:\delta_k>-\varepsilon_k.$$

两者的区别只是一个平移：优效性的门槛更高。总体优效性是交集对并集：

$$H_I^{(S)}=\bigcap_{k=1}^m H_k^{(S)}\quad\text{对}\quad K_U^{(S)}=\bigcup_{k=1}^m K_k^{(S)};$$

总体非劣效性是并集对交集：

$$H_U^{(N)}=\bigcup_{k=1}^m H_k^{(N)}\quad\text{对}\quad K_I^{(N)}=\bigcap_{k=1}^m K_k^{(N)}.$$

把两者组合成优效-非劣效问题：

$$H_U^{(SN)}=H_I^{(S)}\cup H_U^{(N)}\quad\text{对}\quad K_I^{(SN)}=K_U^{(S)}\cap K_I^{(N)}.$$

也就是说，试验阳性要求「至少一个终点优效」且「所有终点非劣效」。若所有 $\varepsilon_k=0$，非劣效退化为「不差于对照」，优效-非劣效问题就等价于全或无问题。4.6 节给出 Tamhane–Logan 程序。

---

## 4.3 至少一个程序

至少一个程序分两类：只使用单变量 p 值的程序，以及利用终点间相关性的参数化或重抽样程序。前者稳健、易解释；后者功效更高，但依赖分布假定。

### 4.3.1 基于单变量 p 值的程序

不同终点的度量尺度不同，检验统计量可能是 $t$、对数秩、卡方；把它们放到同一尺度的标准做法是 p 值。第 2 章已经讲了 Bonferroni、Holm、Hochberg、固定序列、fallback 等程序，本节只讲多终点特有的部分。

#### 加权 Bonferroni 与 PAAS

加权 Bonferroni 给第 $i$ 个终点分配 $\alpha_i=w_i\alpha$，其中 $w_i>0$、$\sum_i w_i=1$。Carvedilol 心血管试验中，运动能力+生活质量是主要终点，死亡率是关键次要终点。若把死亡率前瞻性地定义为共同主要终点，就可以给运动能力分配接近 $\alpha$ 的份额，把剩余部分留给死亡率：

$$\alpha_1\approx\alpha,\qquad \alpha_2=\alpha-\alpha_1.$$

Moyé (2000) 的 PAAS 把这一步再精细化。假定各终点的 p 值独立，要求

$$\prod_{i=1}^m(1-\alpha_i)=1-\alpha.$$

两个共同主要终点时，

$$\alpha_2=1-\frac{1-\alpha}{1-\alpha_1}.$$

若 $\alpha=0.05$、$\alpha_1=0.045$，则 $\alpha_2=1-0.95/0.955=0.0052$，只比加权 Bonferroni 的 $0.005$ 略大。PAAS 的独立性假定是它的软肋；终点相关时，实际 FWER 可能偏离名义水平。

#### 固定序列

固定序列把终点按先验重要性排序，依次在**未调整的 $\alpha$** 上检验；只要显著就继续，一旦不显著就停止。它的逻辑是「use it or lose it」：显著时 $\alpha$ 没有被用掉，可以结转给下一个终点；不显著时 $\alpha$ 全部用尽，后面没有 $\alpha$ 可用。

固定序列在监管上被广泛接受（CPMP, 2002），阿达木单抗类风湿关节炎试验就用它依次检验 ACR 应答率、改良 Sharp 评分与 HAQ 评分。它的优点是每个检验都在 $\alpha$ 下进行，单个检验的功效最大；缺点是总体功效高度依赖靠前终点的真实效应。若第一个终点功效不足，程序很可能提前停止，后面真正有用的终点就错过了。排序应把预期效应最大的终点放在最前（Huque and Alosh, 2008）。

#### Fallback

Wiens (2003) 的 fallback 是固定序列的推广。给有序终点分配权重 $w_1,\ldots,w_m$，$\sum w_i=1$。第一个终点在 $\alpha_1=\alpha w_1$ 上检验；第 $i$ 个终点在

$$\alpha_i=\begin{cases}\alpha_{i-1}+\alpha w_i,&\text{前一个终点显著},\\[2pt]\alpha w_i,&\text{前一个终点不显著}\end{cases}$$

上检验。换句话说，显著时把当前水平结转给下一个终点，不显著时只给下一个终点它自己的份额，检验仍可继续。fallback 一致强于 Bonferroni；当 $w_1=1$、其余权重为 0 时，它退化为固定序列。

Wiens 的两终点例子：$w_1=0.8$、$w_2=0.2$、双侧 $\alpha=0.05$。与同样权重的 Bonferroni 相比，死亡率终点的功效从 50% 提高到 88%，运动能力终点只从 95% 降到 94%。这就是把 $\alpha$ 从「平均分配」改为「按重要性+序贯结转」的收益。

#### 固定序列与 fallback 的模拟比较

原书用 10,000 次模拟比较了两个程序（表 4.1，印刷页 141）。设定是两臂、三个有序终点、单侧 0.025、每组 $n=98$、等相关多元正态；$n=98$ 使真实效应 0.4 时每个单变量检验有 80% 功效。三种情形：

- 情形 1：$e_1=e_2=e_3=0.4$；
- 情形 2：$e_1=0.3$，$e_2=e_3=0.4$（第一个检验功效不足）；
- 情形 3：$e_1=0.5$，$e_2=e_3=0.4$（第一个检验功效过剩）。

表 4.1 的关键数字（固定序列 / fallback，$\rho=0.5$）：

| 情形 | 终点 1 | 终点 2 | 终点 3 |
|---|---|---|---|
| 1 | 79.6 / 69.5 | 68.1 / 70.7 | 61.0 / 72.0 |
| 2 | 54.9 / 43.2 | 49.4 / 66.1 | 45.7 / 69.5 |
| 3 | 94.0 / 89.9 | 77.1 / 74.7 | 67.2 / 74.2 |

读法：

- 固定序列的第一个检验有标称 80% 功效，但后面逐个衰减；$\rho=0.5$ 时最后一个只剩 61%。相关性越低，衰减越快（$\rho=0$ 时只剩 50.8%）。
- 情形 2 的「多米诺效应」很明显：第一个检验只有 54.9%，最后一个跌到 45.7%。
- fallback 把第一个检验的功效压低（69.5%），换取后面两个接近 72%，而且对第一个检验是否显著不那么敏感。
- 固定序列的后端功效随相关性**升高**而改善；fallback 的后端功效随相关性**升高**而略降。这是两种 α 结转方式对相关结构的不同反应。

<figure class="note">
<p><strong>教学补充：为什么固定序列的后端功效随 $\rho$ 升高而改善？</strong>固定序列的后端检验要等前面全部显著才轮得到。$\rho$ 越高，前面几个 $t$ 统计量同向波动的程度越大；一旦前面的检验通过，后面的 $t$ 也更可能同向偏大。fallback 不要求前面全部通过，后端检验的 $\alpha$ 只依赖前一个是否显著，相关性的这种「同向带动」作用就弱，反而因为相关性减少了独立信息而略降。</p>
</figure>

#### 4A 程序

Li and Mehrotra (2008) 的自适应 α 分配（4A）把终点分成两族：第一族 $m_1$ 个功效充分，第二族 $m_2$ 个可能功效不足，$m_1+m_2=m$。第一族在 $\alpha_1=\alpha-\varepsilon$ 上用任一 FWER 程序检验（例如 $\alpha=0.05$、$\varepsilon=0.005$）。第二族的水平 $\alpha_2$ 依赖第一族的最大 p 值 $p_{(m_1)}$：

$$\alpha_2(p_{(m_1)})=\begin{cases}\alpha,&p_{(m_1)}\le\alpha_1,\\[3pt]\min\left(\dfrac{\alpha^*}{p_{(m_1)}^2},\ \alpha_1\right),&p_{(m_1)}>\alpha_1,\end{cases}$$

其中

$$\alpha^*=\begin{cases}\alpha_1\left(1-\sqrt{2-\alpha_1/m_1-\alpha/\alpha_1}\right)^2,&\alpha_1+\alpha_1^2/m_1-\alpha_1^3/m_2\le\alpha,\\[4pt]\dfrac{\alpha_1(\alpha-\alpha_1)}{m_1-\alpha_1},&\alpha_1+\alpha_1^2/m_1-\alpha_1^3/m_2>\alpha.\end{cases}$$

推导假定 p 值独立；终点服从多元正态时，Li–Mehrotra 还给出 $\alpha^*$ 的经验调整。

两个独立终点、$\alpha=0.05$、$\alpha_1=0.045$ 时：$\alpha_2=0.05$ 当 $p_1\le0.045$；$\alpha_2=0.045$ 当 $0.045\le p_1\le0.081$；$p_1=0.244$ 时 $\alpha_2\approx0.005$，仍高于 PAAS 的 0.0052 附近。与 fallback 相比，4A 的 $\alpha_2$ 不是只取两个值，而是随 $p_1$ 连续变化：$0.045\le p_1\le0.244$ 时比 fallback 宽松，$p_1>0.244$ 时比 fallback 严格。

```html
<div class="viz" data-viz id="viz-04-alpha">
  <div class="viz-head">
    <p class="viz-title">图 4.1　三种 α 分配：PAAS、fallback 与 4A</p>
    <p class="viz-sub">两个独立终点，总水平 $\alpha$ 可调。横轴是终点 1 的 p 值 $p_1$，纵轴是终点 2 分配到的水平 $\alpha_2$。虚线为 PAAS 的常数分配；阶梯线为 fallback；曲线为 4A。原书图 4.1 的重新绘制（印刷页 142–143）。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v4-alpha">总水平 $\alpha$ <output id="v4-alpha-out">0.050</output></label>
        <input type="range" id="v4-alpha" min="0.02" max="0.10" step="0.001" value="0.05">
      </div>
      <div class="ctl">
        <label for="v4-a1">第一族水平 $\alpha_1$ <output id="v4-a1-out">0.045</output></label>
        <input type="range" id="v4-a1" min="0.01" max="0.09" step="0.001" value="0.045">
      </div>
    </div>
    <div id="v4-alpha-chart"></div>
    <div class="viz-readout prose" id="v4-alpha-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>4A</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>fallback</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>PAAS</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v4-alpha-chart");
    if (!host || !window.MTest) return;
    var T = window.MTest;
    var aEl = document.getElementById("v4-alpha");
    var a1El = document.getElementById("v4-a1");
    var aOut = document.getElementById("v4-alpha-out");
    var a1Out = document.getElementById("v4-a1-out");
    var read = document.getElementById("v4-alpha-readout");

    function paas(a, a1) { return 1 - (1 - a) / (1 - a1); }

    function astar(a, a1, m1, m2) {
      var cond = a1 + a1 * a1 / m1 - a1 * a1 * a1 / m2;
      if (cond <= a) {
        var inner = 2 - a1 / m1 - a / a1;
        if (inner < 0) return NaN;
        return a1 * Math.pow(1 - Math.sqrt(inner), 2);
      }
      return a1 * (a - a1) / (m1 - a1);
    }

    function a2_4a(p, a, a1) {
      if (p <= a1) return a;
      var st = astar(a, a1, 1, 1);
      if (!isFinite(st) || st <= 0) return a1;
      return Math.min(st / (p * p), a1);
    }

    function a2_fb(p, a, a1) {
      if (p <= a1) return a;
      return a - a1; // w2 = 1 - w1 = 1 - a1/a, so alpha*w2 = a - a1
    }

    function draw() {
      var a = +aEl.value, a1 = +a1El.value;
      if (a1 >= a) { a1 = a - 0.001; a1El.value = a1; }
      aOut.textContent = a.toFixed(3);
      a1Out.textContent = a1.toFixed(3);
      var pMax = 0.5;
      var chart = new T.Chart(host, {
        height: 340,
        margin: { top: 22, right: 24, bottom: 52, left: 66 },
        xLabel: "终点 1 的 p 值 p1",
        yLabel: "终点 2 的水平 α2",
        xDomain: [0, pMax],
        yDomain: [0, 0.11],
        xTickValues: [0, 0.1, 0.2, 0.3, 0.4, 0.5],
        yTickValues: [0, 0.02, 0.04, 0.06, 0.08, 0.10],
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([0, pMax], [0, 0.11]).axes();

      var pa = paas(a, a1);
      chart.hline(pa, { color: "var(--line-strong)", dash: "6 4" });

      var fb = [], f4 = [];
      for (var i = 0; i <= 500; i++) {
        var p = pMax * i / 500;
        fb.push([p, a2_fb(p, a, a1)]);
        f4.push([p, a2_4a(p, a, a1)]);
      }
      chart.line(fb, { color: "var(--series-2)", width: 2, dash: "5 4" });
      chart.line(f4, { color: "var(--series-1)", width: 2.4 });

      var st = astar(a, a1, 1, 1);
      var cross = isFinite(st) && st > 0 ? Math.sqrt(st / pa) : NaN;
      var msg = "当前 $\\alpha=" + a.toFixed(3) + "$、$\\alpha_1=" + a1.toFixed(3) + "$。";
      msg += "PAAS 给终点 2 的固定水平为 $\\alpha_2=" + pa.toFixed(4) + "$；";
      msg += "fallback 在 $p_1\\le\\alpha_1$ 时给 $\\alpha$，否则给 $\\alpha-\\alpha_1=" + (a - a1).toFixed(3) + "$。";
      msg += "4A 的 $\\alpha^*=" + (isFinite(st) ? st.toFixed(5) : "NA") + "$，";
      msg += "在 $p_1=0.10$ 处给 $" + a2_4a(0.10, a, a1).toFixed(4) + "$，在 $p_1=0.24$ 处给 $" + a2_4a(0.24, a, a1).toFixed(4) + "$。";
      if (isFinite(cross)) {
        msg += "<br>4A 曲线与 PAAS 水平线在 $p_1\\approx" + cross.toFixed(3) + "$ 处相交：交点之前 4A 更宽松，之后更严格。";
      }
      msg += "<br><span class='muted'>4A 的公式按两个独立终点（$m_1=m_2=1$）计算；$\\alpha_1$ 必须小于 $\\alpha$，否则 PAAS 无定义。</span>";
      read.innerHTML = msg;
    }

    [aEl, a1El].forEach(function (e) { e.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 4.3.2 参数化与基于重抽样的程序

p 值程序只用 p 值，丢掉了终点间的相关性。若 $m$ 个终点服从多元正态，$t_i$ 的联合分布包含相关矩阵的信息；利用它可以把临界值放宽，提高功效。代价是要估计相关矩阵、假定分布。

#### 单步参数化程序

设 $t_i$ 是第 $i$ 个终点的 $t$ 统计量。单步参数化程序同时检验 $m$ 个假设，拒绝全局原假设当且仅当

$$t_{\max}=\max(t_1,\ldots,t_m)\ge c,$$

其中 $c$ 由 $P\{t_{\max}<c\}=1-\alpha$ 在全局原假设下计算。全局原假设是最不利配置，$c$ 是 $\delta_1=\cdots=\delta_m=0$ 时 $t_{\max}$ 的 $1-\alpha$ 分位数。

困难在于 $t_1,\ldots,t_m$ 的联合分布是**广义多元 $t$ 分布**：每个 $t_i$ 的分母用不同的 $s_i$，不同于 Dunnett 程序所用的标准多元 $t$。除 $m=2$ 外，这个分布没有已知的闭式；分子与分母的联合分布还依赖未知的相关矩阵。所以单步参数化程序在实际中很难直接算临界值。

#### 参数化 fallback

Huque and Alosh (2008) 把 fallback 参数化：利用 $t_1,\ldots,t_m$ 的联合分布，逐个计算临界值，避免同时处理 $m$ 维分布。设权重 $w_1,\ldots,w_m>0$、$\sum w_i=1$，$t_i$ 服从标准多元正态。临界值 $c_1,\ldots,c_m$ 由递归定义：

$$P(t_1\ge c_1)=\alpha w_1,$$

$$P(t_1<c_1,\ldots,t_{i-1}<c_{i-1},\ t_i\ge c_i)=\alpha w_i,\qquad i=2,\ldots,m.$$

显著性水平为 $\gamma_i=1-\Phi(c_i)$。检验算法：第一个终点在 $\gamma_1=\alpha w_1$ 上检验；第 $i$ 步的水平由前面最后一个不显著终点的下标 $s$ 决定：

$$\text{第 }i\text{ 个终点的水平}=\max(\alpha w_{s+1}+\cdots+\alpha w_i,\ \gamma_i).$$

也就是说，前面连续显著的终点越多，当前水平越高；若第 $i-1$ 个终点不显著，第 $i$ 个终点退回 $\gamma_i$。$\gamma_i$ 是「即使前面全不显著，当前终点也能拿到的保底水平」，它比常规 fallback 的 $\alpha w_i$ 大，因为联合分布允许把前面未用的 $\alpha$ 部分转移过来。

Wiens 的两终点例子（$w_1=0.8$、$w_2=0.2$、双侧 $\alpha=0.05$）：第一个终点在 $\gamma_1=0.04$ 上检验；若显著，第二个在 0.05 上检验；若不显著，第二个在 $\rho=0$、$0.3$、$0.6$ 时分别为 0.0104、0.0112、0.0146，而不是常规 fallback 的 0.01。相关性越高，保底水平越高。

表 4.2（印刷页 145）给出三终点、权重 $(0.5,0.25,0.25)$ 的模拟功效。与表 4.1 的常规 fallback 相比，参数化版本在三种情形下都略高，但差异不到两个百分点；关键特征相同：对单调性稳健、第一个检验功效不足时表现好、后端功效随相关性升高而下降。

#### 基于重抽样的程序

单步参数化程序的难处是联合分布依赖未知相关矩阵。Westfall–Young 的重抽样思路绕过解析分布：在全局原假设下用 bootstrap 估计 $t$ 的联合分布。Reitmeir and Wassmer (1999) 把这一思路用于多终点，构造 Bonferroni、Hommel 等程序的 bootstrap 版本。

算法：

1. 对每个终点计算原始 p 值 $p_i$。
2. 生成 $K$ 个 bootstrap 样本（有放回、与原样本同规模），对每个样本计算 $p_i(k)$。
3. 第 $i$ 个终点的 bootstrap 校正 p 值定义为

$$\hat p_i^{\mathrm{boot}}=\frac{1}{K}\sum_{k=1}^K I\left\{\min_{1\le j\le m}p_j(k)\le p_i\right\}.$$

4. 若 $\hat p_i^{\mathrm{boot}}\le\alpha$，第 $i$ 个终点显著。

这里的核心是 $\min_j p_j(k)$：在全局原假设下，$m$ 个终点的 p 值联合分布被 bootstrap 复制，取最小值就得到「至少一个终点偶然显著」的零分布。它与单步参数化程序的 $t_{\max}$ 是同一思想，只是用重抽样代替了多元 $t$ 分布。

原书文字把第 3 步写成「$p_i(k)\le p_i,\ 1,\ldots,m$」，下标与量词有歧义；按 Westfall–Young 的 minP 算法，应是「存在某个 $j$ 使 $p_j(k)\le p_i$」，即 $\min_j p_j(k)\le p_i$。本讲按后者叙述，并在「原书问题记录」中注明。

Reitmeir–Wassmer 的模拟显示：bootstrap 版本相对原检验有一致的功效增益；Bonferroni 的增益很小，Hommel 的增益较大。原因不难理解：Bonferroni 本来就只依赖最小 p 值，重抽样能改善的空间有限；Hommel 利用 p 值的联合结构，重抽样正好补上了它需要的相关性信息。

---

## 4.4 全局检验程序

全局程序的目标不是「哪个终点显著」，而是「治疗在总体上有没有效应」。它把 $m$ 个终点的证据汇集成一个统计量，因此当各终点效应一致但都不大时，比单终点程序更有功效。代价是：全局显著不保证任一单终点显著；若要推断单个终点，还要做闭合程序（4.4.4）。

### 4.4.1 正态理论模型

两臂平行组，治疗组 $i=1$、对照组 $i=2$，第 $j$ 个患者在第 $k$ 个终点的应答为 $X_{ijk}$，$j=1,\ldots,n_i$，$k=1,\ldots,m$。每个患者的 $m$ 维应答向量服从多元正态，均值 $(\mu_{i1},\ldots,\mu_{im})$，共同协方差 $\boldsymbol\Sigma$。对角元 $\sigma_k^2=\operatorname{var}(X_{ijk})$，相关矩阵 $\mathbf R=(\rho_{kl})$。

第 $k$ 个终点的平均治疗差异 $\delta_k=\mu_{1k}-\mu_{2k}$，越大表示疗效越好。合并样本协方差矩阵 $\mathbf S$ 的对角元为 $s_1^2,\ldots,s_m^2$。检验统计量为

$$t_k=\frac{\bar X_{1\cdot k}-\bar X_{2\cdot k}}{s_k\sqrt{1/n_1+1/n_2}},\qquad k=1,\ldots,m.$$

在原假设下，$t=(t_1,\ldots,t_m)'$ 近似服从多元 $t$，相关矩阵为 $\mathbf R$；大样本下近似多元正态。注意：终点之间的相关在临床试验中通常不高，$\rho_{kl}$ 很少超过 0.6（Sankoh, D'Agostino and Huque, 2003）。独立终点不是坏事，它们提供的信息更多；高度相关的终点互为代理，合并不增加多少信息。

### 4.4.2 OLS 与 GLS 程序

先看 Bonferroni 的全局版本：它拒绝 $H_I$ 当且仅当

$$p_{\min}=\min(p_1,\ldots,p_m)\le\alpha/m.$$

这个程序只看最小的 p 值，忽略其余 p 值。若所有终点都有小到中等效应，它就不敏感。O'Brien (1984) 的思路是假定各终点的标准化效应量相等：

$$\frac{\delta_1}{\sigma_1}=\cdots=\frac{\delta_m}{\sigma_m}=\lambda.$$

于是原来的多元检验问题化为一维问题

$$H^*:\lambda=0\quad\text{对}\quad K^*:\lambda>0.$$

#### OLS 与 GLS 统计量

对标准化应答 $Y_{ijk}=X_{ijk}/\sigma_k$ 建立回归模型

$$Y_{ijk}=\frac{\mu_k}{\sigma_k}+\frac{\lambda}{2}I_i+e_{ijk},$$

其中 $\mu_k=(\mu_{1k}+\mu_{2k})/2$，$I_1=+1$、$I_2=-1$，$e_{ijk}\sim N(0,1)$，同一患者不同终点间的相关为 $\rho_{kk'}$。$\lambda$ 的 OLS 估计给出

$$t_{\mathrm{OLS}}=\frac{\hat\lambda_{\mathrm{OLS}}}{\operatorname{SE}(\hat\lambda_{\mathrm{OLS}})}=\frac{J't}{\sqrt{J'\mathbf R J}},$$

其中 $J=(1,\ldots,1)'$，$t=(t_1,\ldots,t_m)'$。GLS 估计给出

$$t_{\mathrm{GLS}}=\frac{\hat\lambda_{\mathrm{GLS}}}{\operatorname{SE}(\hat\lambda_{\mathrm{GLS}})}=\frac{J'\mathbf R^{-1}t}{\sqrt{J'\mathbf R^{-1}J}}.$$

两者的区别在权重：OLS 给每个 $t_k$ 相同权重；GLS 用 $\mathbf R^{-1}$ 加权，与其他终点高度相关的终点信息少，权重就低。GLS 的问题是权重可能为负：一个终点与其余终点高度相关、自身效应又小，$\mathbf R^{-1}J$ 的对应分量可能为负。负权重会导致反常结论，例如所有终点的治疗效应都为负，$t_{\mathrm{GLS}}$ 仍可能显著。

#### 原假设分布与自由度

大样本下 $t_{\mathrm{OLS}}$、$t_{\mathrm{GLS}}$ 在 $H^*$ 下趋于标准正态；GLS 收敛更慢，因为分子分母都含随机矩阵 $\hat{\mathbf R}$。小样本时正态近似偏宽松，精确分布未知。O'Brien 建议用自由度 $\nu=n_1+n_2-2m$ 的 $t$ 分布；它在 $m=1$ 时精确，$m>1$ 时保守。Logan and Tamhane (2004) 建议

$$\nu=\frac12(n_1+n_2-2)\left(1+\frac{1}{m^2}\right),$$

更精确。骨关节炎例子用这个公式得到 $\nu=110$。

#### 骨关节炎试验

表 4.3（印刷页 150）：疼痛亚量表，治疗组 $n_1=88$、均值 59、合并 SD 96；对照组 $n_2=90$、均值 35。躯体功能亚量表，治疗组均值 202、对照组 111、合并 SD 278。

$$t_1=\frac{59-35}{96\sqrt{1/88+1/90}}=1.67,\qquad t_2=\frac{202-111}{278\sqrt{1/88+1/90}}=2.18.$$

样本相关矩阵

$$\hat{\mathbf R}=\begin{pmatrix}1&0.36\\0.36&1\end{pmatrix}.$$

两个终点时 GLS 与 OLS 等价：

$$t_{\mathrm{OLS}}=t_{\mathrm{GLS}}=\frac{1.67+2.18}{\sqrt{1+0.36+0.36+1}}=2.334.$$

用 Logan–Tamhane 自由度 110，单侧 p 值为 0.0107，在 0.025 水平显著。

一个值得注意的性质：OLS 的功效随两终点相关性升高而下降。若样本相关系数大于 0.91，$t_{\mathrm{OLS}}$ 在单侧 0.025 下就不显著了。原因是相关性越高，两个终点包含的独立信息越少。用精确计算，临界值其实在 $\rho\approx0.888$ 附近（见代码复现）；0.91 是书中的近似说法，量级正确，但不够精确。

#### 操作化效应量与样本量

Dallow, Leonov and Roger (2008) 引入操作化效应量，把多终点的综合效应压缩成一个数。设 $\lambda_k=\delta_k/\sigma_k$，$\lambda=(\lambda_1,\ldots,\lambda_m)'$。在备择下，$t_{\mathrm{OLS}}$、$t_{\mathrm{GLS}}$ 近似非中心 $t$，非中心性参数为

$$\Delta_{\mathrm{OLS}}=\sqrt{\frac{n_1n_2}{n_1+n_2}}\frac{J'\lambda}{\sqrt{J'\mathbf R J}},\qquad \Delta_{\mathrm{GLS}}=\sqrt{\frac{n_1n_2}{n_1+n_2}}\frac{J'\mathbf R^{-1}\lambda}{\sqrt{J'\mathbf R^{-1}J}}.$$

操作化效应量定义为去掉样本量因子的部分：

$$\Lambda_{\mathrm{OLS}}=\frac{J'\lambda}{\sqrt{J'\mathbf R J}},\qquad \Lambda_{\mathrm{GLS}}=\frac{J'\mathbf R^{-1}\lambda}{\sqrt{J'\mathbf R^{-1}J}}.$$

$\Lambda$ 的作用与单终点的标准化效应量相同：它等于一个「等价单终点」的效应量，该终点在同样样本量下给出相同的总体功效。$\Lambda_{\mathrm{OLS}}$ 的分子是各终点效应量之和，所以 OLS 的功效对每个 $\lambda_k$ 都是增函数；分母随相关性升高而增大，所以相关性越高、$\Lambda_{\mathrm{OLS}}$ 越小。GLS 在效应量相等时优于 OLS，但一般情形下可能更差，例如强相关终点的效应大、弱相关终点的效应小时。

样本量公式与单终点相同：

$$n=\frac{2(z_\alpha+z_\beta)^2}{\Lambda^2},$$

其中 $n$ 是每臂样本量，$z_x$ 是标准正态的 $(1-x)$ 分位数。

骨关节炎例子：假设疼痛与躯体功能的标准化效应量为 0.25 与 0.33，相关 0.36，单侧 $\alpha=0.025$、功效 90%：

$$\Lambda_{\mathrm{OLS}}=\Lambda_{\mathrm{GLS}}=\frac{0.25+0.33}{\sqrt{1+0.36+0.36+1}}=0.35,$$

$$n=\frac{2(1.96+1.28)^2}{0.35^2}\approx170.$$

每臂约 170 例。

#### 非参数全局程序

若无法假定多元正态，但大样本下 $t$ 仍近似多元正态（二分类、时间-事件），OLS/GLS 仍可用。若连这个也没有，可以用 O'Brien 的全局秩和程序：在每个终点上把两组数据合并编秩，得到 $r_{ijk}$，对每个患者求和

$$r_{ij}=\sum_{k=1}^m r_{ijk},$$

再对 $r_{ij}$ 做两样本 $t$ 检验。这个程序在数据非正态时是 OLS 的可行替代；阿奇霉素冠心病研究用它评价四个炎症标志物的总体效应，因为变化分数预计不正态。

```html
<div class="viz" data-viz id="viz-04-ols">
  <div class="viz-head">
    <p class="viz-title">图 4.2　OLS 与 GLS 的权重：相关性如何改变聚合</p>
    <p class="viz-sub">三个终点，效应量固定为 $\lambda=(0.5,0.2,0.2)$，相关矩阵为 $\rho_{12}=\rho_{13}=\rho$、$\rho_{23}=0.1$。横轴是终点，纵轴是归一化权重（权重和为 1）；OLS 恒为 $1/3$，GLS 随 $\rho$ 变化。$\rho$ 较高时 GLS 给冗余终点负权重，这是它的反常之处。教学构造，用于展示 $\mathbf R^{-1}J$ 的行为。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v4-rho">相关 $\rho_{12}=\rho_{13}$ <output id="v4-rho-out">0.90</output></label>
        <input type="range" id="v4-rho" min="0" max="0.95" step="0.01" value="0.90">
      </div>
    </div>
    <div id="v4-ols-chart"></div>
    <div class="viz-readout prose" id="v4-ols-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>GLS 权重</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>OLS 权重</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v4-ols-chart");
    if (!host || !window.MTest) return;
    var T = window.MTest;
    var rhoEl = document.getElementById("v4-rho");
    var rhoOut = document.getElementById("v4-rho-out");
    var read = document.getElementById("v4-ols-readout");
    var lam = [0.5, 0.2, 0.2];
    var labels = ["终点 1", "终点 2", "终点 3"];

    function calc(rho) {
      var R = [[1, rho, rho], [rho, 1, 0.1], [rho, 0.1, 1]];
      var inv = T.invert(R);
      var J = [1, 1, 1];
      var RinvJ = inv.map(function (row) { return row[0] + row[1] + row[2]; });
      var den = J.reduce(function (a, b, i) { return a + b * RinvJ[i]; }, 0);
      var w = RinvJ.map(function (v) { return v / den; });
      var sumLam = lam.reduce(function (a, b) { return a + b; }, 0);
      var denO = Math.sqrt(3 + 2 * rho + 2 * rho + 2 * 0.1);
      var lamO = sumLam / denO;
      var numG = RinvJ.reduce(function (a, b, i) { return a + b * lam[i]; }, 0);
      var lamG = numG / Math.sqrt(den);
      return { w: w, lamO: lamO, lamG: lamG, den: den };
    }

    function draw() {
      var rho = +rhoEl.value;
      rhoOut.textContent = rho.toFixed(2);
      var res = calc(rho);
      var chart = new T.Chart(host, {
        height: 340,
        margin: { top: 22, right: 24, bottom: 52, left: 70 },
        xLabel: "终点",
        yLabel: "归一化权重",
        xDomain: [0.4, 3.6],
        yDomain: [-0.6, 1.6],
        xTickValues: [1, 2, 3],
        yTickValues: [-0.5, 0, 0.5, 1, 1.5],
        xFormat: function (v) { return labels[Math.round(v) - 1]; },
        yFormat: function (v) { return v.toFixed(1); }
      });
      chart.setScales([0.4, 3.6], [-0.6, 1.6]).axes();
      chart.hline(0, { color: "var(--line)", dash: "3 3" });

      for (var i = 0; i < 3; i++) {
        var x = i + 1;
        chart.line([[x - 0.13, 0], [x - 0.13, 1 / 3]], { color: "var(--series-2)", width: 9, opacity: 0.85 });
        chart.dots([[x - 0.13, 1 / 3]], { color: "var(--series-2)", r: 4 });
        chart.line([[x + 0.13, 0], [x + 0.13, res.w[i]]], { color: "var(--series-1)", width: 9, opacity: 0.85 });
        chart.dots([[x + 0.13, res.w[i]]], { color: "var(--series-1)", r: 4 });
        chart.label(x + 0.13, res.w[i], res.w[i].toFixed(2), {
          anchor: res.w[i] >= 0 ? "start" : "end",
          dx: res.w[i] >= 0 ? 8 : -8,
          dy: -6,
          color: "var(--series-1)"
        });
      }

      var neg = res.w.filter(function (v) { return v < 0; }).length;
      var msg = "当前 $\\rho=" + rho.toFixed(2) + "$。";
      msg += "OLS 权重恒为 $(1/3,1/3,1/3)$；GLS 权重为 $(" +
        res.w.map(function (v) { return v.toFixed(3); }).join(", ") + ")$。";
      msg += "操作化效应量 $\\Lambda_{\\mathrm{OLS}}=" + res.lamO.toFixed(3) +
        "$、$\\Lambda_{\\mathrm{GLS}}=" + res.lamG.toFixed(3) + "$。";
      if (neg > 0) {
        msg += "<br><b>出现 " + neg + " 个负权重。</b>GLS 把与终点 1 高度相关的终点 2、3 视为冗余，给它们负权重以「扣除」重复信息；这时若所有终点效应都为正，$t_{\\mathrm{GLS}}$ 仍可能因负权重而变小甚至变号。";
      } else {
        msg += "<br>当前没有负权重，但 GLS 已把与其余终点高度相关的终点 1 压到 0.09，权重与 OLS 的等权差别很大。";
      }
      msg += "<br><span class='muted'>GLS 权重为 $\\mathbf R^{-1}J/(J'\\mathbf R^{-1}J)$，只依赖相关矩阵，不依赖 $\\lambda$；$\\Lambda$ 才同时依赖 $\\lambda$ 与 $\\mathbf R$。</span>";
      read.innerHTML = msg;
    }

    rhoEl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 4.4.3 似然比、Läuter 与 Follmann 程序

这三类程序在临床试验中不常用，但它们的缺陷很有教学价值：它们说明「全局检验」不是只有一种定义，原假设的选择会改变程序的性质。

#### 精确似然比程序

在点原假设 (4.2) 与单侧备择下，Kudô (1963) 在 $\boldsymbol\Sigma$ 已知时给出单样本精确 LR 程序，可推广到两样本。Perlman (1969) 把它推广到 $\boldsymbol\Sigma$ 未知，但原假设分布依赖 $\boldsymbol\Sigma$，且程序有偏；Perlman 给出与 $\boldsymbol\Sigma$ 无关的紧下界与上界。Wang and McDermott (1998) 以样本协方差 $\mathbf S$ 为条件，绕开未知 $\boldsymbol\Sigma$。

LR 程序的基本问题不是计算，而是**原假设设定**：即使所有均值差都为负，它也可能拒绝 $H_I^*$（Silvapulle, 1997）；它还是非单调的——均值差变得更负，统计量反而可能变大。Perlman and Wu (2002) 指出，根源是把原假设设为点原假设：LR 比较的是 $K_U^*$ 下的似然与 $H_I^*$ 下的似然；当样本深入 $K_U^*$ 区域时，两个似然都增大，比值反而变小。若把原假设设为 $K_U^*$ 的完整补集，这些困难消失，但计算与原假设分布又变得棘手。Cohen–Sackrowitz 的锥序单调（COM）准则也不能完全解决：双变量时，只要另一个均值差高度为正，一个高度为负的均值差仍可能被拒绝。

#### Läuter 程序

Läuter (1996) 构造一类在点原假设下**精确**服从 $t$ 分布的统计量。设 $\bar X_{\cdot\cdot k}$ 是第 $k$ 个终点的总样本均值，$\mathbf V$ 是总交叉乘积矩阵，元素为

$$v_{kl}=\sum_{i=1}^2\sum_{j=1}^{n_i}(X_{ijk}-\bar X_{\cdot\cdot k})(X_{ijl}-\bar X_{\cdot\cdot l}).$$

取只依赖 $\mathbf V$ 的权重向量 $w$（$w\ne0$ 几乎必然），则

$$t_w=\sqrt{\frac{n_1n_2}{n_1+n_2}}\frac{w't}{\sqrt{w'\mathbf S w}}$$

在点原假设下服从自由度 $n_1+n_2-2$ 的 $t$ 分布。最简单的取法是 $w_k=1/\sqrt{v_{kk}}$，得到标准化和（SS）统计量

$$t_{\mathrm{SS}}=\sqrt{\frac{n_1n_2}{n_1+n_2}}\frac{\bar Y_{1\cdot}-\bar Y_{2\cdot}}{s_y},$$

其中 $\bar Y_{i\cdot}$ 是标准化观测 $Y_{ij}=\sum_k X_{ijk}/\sqrt{v_{kk}}$ 的均值。

Läuter 的缺陷：当只有少数终点有效应时，SS 统计量先用合并的**总组**标准差标准化，这个标准差包含组间均值差，高估了真实误差，导致功效有上界。即使一个终点的效应趋于无穷，Läuter 的功效仍严格小于 1；OLS 的功效则趋于 1。所有终点效应大致相等时，两者功效相当。这个对比说明：标准化用组内 SD 还是总 SD，不是细节，而是决定程序能否在「少数终点驱动」的场景下保持功效。

#### Follmann 程序

Follmann (1996) 的临时程序：若双侧 Hotelling $T^2$ 在 $2\alpha$ 水平显著，且各终点均值差的平均值为正，

$$\sum_{k=1}^m(\bar X_{1\cdot k}-\bar X_{2\cdot k})>0,$$

则拒绝点原假设。它对应的备择是 $\sum_k(\mu_{1k}-\mu_{2k})>0$，这个量依赖终点的度量尺度：把其中一个终点单位放大 10 倍，结论可能改变。所以它不是一个尺度不变的全局检验。

### 4.4.4 全局显著之后：单个终点的推断

全局程序回答「总体有没有效应」，不回答「哪个终点有效」。若全局显著，申办方通常还想知道哪些终点驱动了总体结论。LIFE 试验就是一个例子：总体效应主要由卒中终点驱动，单个终点的分析揭示了获益的本质。

Lehmacher, Wassmer and Reitmeir (1991) 用闭合原则把全局程序推广到单个终点。做法是：对 $m$ 个终点的所有非空子集，用同一个 $\alpha$ 水平全局程序检验该子集的交集假设；若某个子集的检验不显著，它的所有超集都不显著。终点 $k$ 显著，当且仅当所有包含 $k$ 的子集的全局检验都显著。这个框架可以套在任何全局程序上：OLS、GLS、Follmann 都可以。

Logan and Tamhane (2001) 的混合程序把 Bonferroni 全局程序（对少数终点大效应敏感）与 OLS（对所有终点中小效应敏感）组合：每个交集假设的检验统计量取两者 p 值的较小者，再用 bootstrap 估计校正 p 值。它对多种备择都保持较高功效，代价是计算量大。

骨关节炎例子：全局 OLS 的 p=0.0107，在单侧 0.025 显著。两个终点各自的 $t$ 为 1.67、2.18，自由度 172（这里用 $n_1+n_2-2$，不是 Logan–Tamhane 的 110；原书在单终点检验处用 172）。单侧 p 值为 0.0486 与 0.0152。闭合原则下，每个终点的校正 p 值取「全局 p」与「该终点 p」的较大者：

- 疼痛：$\max(0.0107,0.0486)=0.0486>0.025$，不显著；
- 躯体功能：$\max(0.0107,0.0152)=0.0152<0.025$，显著。

所以总体阳性结果主要由躯体功能驱动，疼痛终点在多重性调整后不显著。这个例子提醒：**全局显著不等于每个终点都显著**；把全局 p 值当成每个终点的 p 值，是最常见的误读。

---

## 4.5 全或无程序

全或无的目标是证明治疗在所有终点上都有效。原假设是各终点原假设的并 (4.3)，备择是交集。对应的程序是 min 检验（Laska and Meisner, 1989）：

$$\text{拒绝所有 }H_i\quad\text{当且仅当}\quad t_{\min}=\min_{1\le i\le m}t_i\ge t_\alpha(\nu),$$

其中 $t_\alpha(\nu)$ 是自由度 $\nu=n_1+n_2-2$ 的 $t$ 分布的 $1-\alpha$ 分位数。每个 $H_i$ 都在 $\alpha$ 下检验，看起来没有多重性调整，应该很有功效；实际上它非常保守。

### 最不利配置

min 检验的最不利配置是：

- 某一个终点毫无治疗效应：$\delta_i=0$；
- 其余终点的治疗效应无穷大：$\delta_j\to\infty$，$j\ne i$。

在这个配置下，$t_i$ 只是一个边际 $\alpha$ 水平的 $t$ 检验，而其余 $t_j$ 趋于无穷、必然通过。于是 min 检验的拒绝概率就是 $P(t_i\ge t_\alpha(\nu))=\alpha$。换句话说，只要有一个终点可能无效，整个程序就被它拖住；其余终点的无穷大效应完全帮不上忙。

这个配置在临床上不可信：它允许某些终点效应无穷大、另一些为负。但原假设 $H_U$ 确实包含它，所以 min 检验的保守性不是程序写错了，而是原假设太宽。

### 样本量代价

原书图 4.2（印刷页 158）给出 min 检验的样本量乘子：若基准样本量使每个单终点检验有 80% 功效，min 检验要达到 80% 功效需要乘以多少。计算假定各终点等相关、标准化效应量相同。乘子随终点数增加而增大，随相关性降低而增大。

两个例子：

- 阿尔茨海默试验要求两个终点（ADAS-Cog 与 CIBIC-Plus）都显著，二者相关约 0.2，乘子 1.29，样本量几乎增加 30%。
- 四个弱相关终点，乘子 1.58，样本量几乎增加 60%。

用 R 的 `pmvnorm()` 复算：$m=2$、$\rho=0.2$ 得 1.293；$m=4$、$\rho=0.2$ 得 1.579，与书中 1.29、1.58 一致（见代码复现）。

### 放宽原假设的努力

既然保守性来自原假设太宽，研究者尝试限制原假设空间：

- **负象限**：Hochberg and Mosier (2001) 把 $H_U$ 限制在 $\delta_k\le0$ 对所有 $k$ 的负象限；此时最不利配置是整体零配置 $\delta_1=\cdots=\delta_m=0$。
- **有界区间**：Chuang-Stein et al. (2007) 限制 $-\varepsilon_k\le\delta_k\le\varepsilon_k$，$\varepsilon_k$ 由临床预先设定。
- **估计值版本**：Snapinn (1987) 用估计的均值差 $\bar X_{1\cdot k}-\bar X_{2\cdot k}$ 做类似限制。
- **分终点水平**：Capizzi and Zhang (1996) 要求 $m_1$ 个终点在更严的 $\alpha_1$ 下显著、其余 $m_2$ 个在更松的 $\alpha_2$ 下显著。但 Neuhäuser, Steinijans and Bretz (1999) 指出，这个规则不能把 FWER 控制在 0.05。
- **平均 Ⅰ 类错误率**：Chuang-Stein et al. (2007) 改用原假设空间上的平均 Ⅰ 类错误率，调整各终点水平使平均值不超过预设值。

这些方法都还比较新，适用性需要进一步评估。原书的立场是：全或无问题本身很严格，放宽原假设会改变推断的含义，不能只看功效数字。

---

## 4.6 优效性-非劣效性程序

全或无要求所有终点都优效，往往过强；至少一个又太弱。优效-非劣效的要求是：至少一个终点优效，其余所有终点非劣效。

### Tamhane–Logan 程序

第 $k$ 个终点的优效性与非劣效性 $t$ 统计量分别为

$$t_k^{(S)}=\frac{\bar X_{1\cdot k}-\bar X_{2\cdot k}-\eta_k}{s_k\sqrt{1/n_1+1/n_2}},\qquad t_k^{(N)}=\frac{\bar X_{1\cdot k}-\bar X_{2\cdot k}+\varepsilon_k}{s_k\sqrt{1/n_1+1/n_2}}.$$

优效性用并交统计量

$$t_{\max}^{(S)}=\max(t_1^{(S)},\ldots,t_m^{(S)}),$$

非劣效性用交并统计量

$$t_{\min}^{(N)}=\min(t_1^{(N)},\ldots,t_m^{(N)}).$$

Tamhane and Logan (2004) 的程序：拒绝全局优效-非劣效假设 $H_U^{(SN)}$，当且仅当

$$t_{\max}^{(S)}\ge c^{(S)}\quad\text{且}\quad t_{\min}^{(N)}\ge c^{(N)},$$

其中 $c^{(S)}$、$c^{(N)}$ 使整个程序具有水平 $\alpha$。按交并原则，优效性与非劣效性两部分都必须是水平 $\alpha$ 的检验。保守取法：

$$c^{(S)}=t_{1-\alpha/m}(\nu),\qquad c^{(N)}=t_{1-\alpha}(\nu),\qquad \nu=n_1+n_2-2.$$

$c^{(S)}$ 的精确值涉及广义多元 $t$ 分布，难以计算；可以在「所有终点通过非劣效性检验」这个事件上条件化，得到更尖锐的 $c^{(S)}$，但要用 bootstrap 评估。Röhmel et al. (2006) 反对这种条件化，理由是它让优效性检验的显著性受非劣效界值变动影响，而界值变动没有临床依据；Logan and Tamhane (2008) 则论证，在更严的界值下通过非劣效性，会为「至少一个终点优效」增添更多可信度，因此更容易被保留。这个争论没有纯粹统计的答案，取决于监管对「非劣效性证据能否支持优效性声明」的立场。

若全局假设被拒绝，下一步是判断哪些终点优效。Logan and Tamhane (2008) 给出一个闭合程序，同时控制 $H_U^{(SN)}$ 族与各终点优效性假设 $H_k^{(S)}$ 的 FWER，可用 $m+1$ 步实现。

### 阿尔茨海默试验

表 4.4（印刷页 162）：治疗组 $n_1=167$，对照组 $n_2=161$；ADAS-Cog 均值 0.5 vs 2.5，合并 SD 7.4；CIBIC-Plus 均值 4.2 vs 4.4，合并 SD 1.1。ADAS-Cog 越低越好，所以治疗效应取「对照−治疗」；CIBIC-Plus 越高越好，取「治疗−对照」。优效性界值为 0，非劣效界值为 0.8 与 0.1。

$$t^{(S)}=\begin{pmatrix}2.45\\1.65\end{pmatrix},\qquad t^{(N)}=\begin{pmatrix}3.43\\2.47\end{pmatrix}.$$

单侧 $\alpha=0.025$ 时，

$$c^{(S)}=t_{0.0125}(326)=2.25,\qquad c^{(N)}=t_{0.025}(326)=1.97.$$

判定：

- $t_{\max}^{(S)}=2.45\ge2.25$，优效性部分通过；
- $t_{\min}^{(N)}=2.47\ge1.97$，非劣效性部分通过；
- 全局优效-非劣效假设被拒绝。

进一步判断哪个终点优效：把 $t_1^{(S)}=2.45$、$t_2^{(S)}=1.65$ 与 $t_{0.025}(326)=1.97$ 比较。只有 ADAS-Cog 超过 1.97，所以**只在 ADAS-Cog 上证明优效**；CIBIC-Plus 只证明非劣效。这正是「至少一个优效、其余非劣效」的含义：不是所有终点都优效。

### 与 min 检验的对比

同样的数据，min 检验要求

$$\min(t_1^{(S)},t_2^{(S)})\ge1.97.$$

$t_2^{(S)}=1.65<1.97$，所以 min 检验**不能拒绝**全局优效假设。优效-非劣效程序却可以拒绝，因为它只要求一个终点优效、另一个非劣效。这个对比说明：全或无与优效-非劣效不是「同一个问题的不同算法」，而是两个不同的推断目标；前者要求所有终点都优效，后者允许用非劣效替代优效。

```html
<div class="viz" data-viz id="viz-04-sn">
  <div class="viz-head">
    <p class="viz-title">图 4.3　min 检验与优效-非劣效的拒绝域</p>
    <p class="viz-sub">横轴与纵轴是两个终点的优效性统计量 $t_1^{(S)}$、$t_2^{(S)}$。非劣效性由单独的门槛 $\min_k t_k^{(N)}$ 判定，不在这张平面内；紫色区域表示「优效条件 $\max_k t_k^{(S)}\ge c^{(S)}$」在非劣效门槛通过时的拒绝域。灰色区域是 min 检验的拒绝域（两个 $t^{(S)}$ 都不低于 $c^{(N)}$）。拖动滑块，观察两个程序何时分岔。原书图 4.4/4.5 的教学重绘（印刷页 163）。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v4-cs">优效临界 $c^{(S)}$ <output id="v4-cs-out">2.25</output></label>
        <input type="range" id="v4-cs" min="1.50" max="3.50" step="0.01" value="2.25">
      </div>
      <div class="ctl">
        <label for="v4-cn">非劣效临界 $c^{(N)}$ <output id="v4-cn-out">1.97</output></label>
        <input type="range" id="v4-cn" min="1.00" max="2.50" step="0.01" value="1.97">
      </div>
      <div class="ctl">
        <label for="v4-t1">$t_1^{(S)}$ <output id="v4-t1-out">2.45</output></label>
        <input type="range" id="v4-t1" min="0" max="4" step="0.05" value="2.45">
      </div>
      <div class="ctl">
        <label for="v4-t2">$t_2^{(S)}$ <output id="v4-t2-out">1.65</output></label>
        <input type="range" id="v4-t2" min="0" max="4" step="0.05" value="1.65">
      </div>
      <div class="ctl">
        <label for="v4-tn">非劣效门槛 $\min_k t_k^{(N)}$ <output id="v4-tn-out">2.47</output></label>
        <input type="range" id="v4-tn" min="0" max="4" step="0.01" value="2.47">
      </div>
    </div>
    <div id="v4-sn-chart"></div>
    <div class="viz-readout prose" id="v4-sn-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>min 检验拒绝域</span>
      <span class="item"><span class="swatch" style="background:var(--accent)"></span>优效-非劣效拒绝域（门槛通过时）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>当前点</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v4-sn-chart");
    if (!host || !window.MTest) return;
    var T = window.MTest;
    var csEl = document.getElementById("v4-cs");
    var cnEl = document.getElementById("v4-cn");
    var t1El = document.getElementById("v4-t1");
    var t2El = document.getElementById("v4-t2");
    var tnEl = document.getElementById("v4-tn");
    var csOut = document.getElementById("v4-cs-out");
    var cnOut = document.getElementById("v4-cn-out");
    var t1Out = document.getElementById("v4-t1-out");
    var t2Out = document.getElementById("v4-t2-out");
    var tnOut = document.getElementById("v4-tn-out");
    var read = document.getElementById("v4-sn-readout");

    function draw() {
      var cs = +csEl.value, cn = +cnEl.value, t1 = +t1El.value, t2 = +t2El.value, tn = +tnEl.value;
      if (cs < cn + 0.05) { cs = cn + 0.05; csEl.value = cs; }
      csOut.textContent = cs.toFixed(2);
      cnOut.textContent = cn.toFixed(2);
      t1Out.textContent = t1.toFixed(2);
      t2Out.textContent = t2.toFixed(2);
      tnOut.textContent = tn.toFixed(2);

      var chart = new T.Chart(host, {
        height: 380,
        margin: { top: 22, right: 24, bottom: 54, left: 64 },
        xLabel: "t1(S)",
        yLabel: "t2(S)",
        xDomain: [0, 4],
        yDomain: [0, 4],
        xTickValues: [0, 1, 2, 3, 4],
        yTickValues: [0, 1, 2, 3, 4],
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(0); }
      });
      chart.setScales([0, 4], [0, 4]).axes();

      var gate = tn >= cn;
      // min test region
      chart.rect(cn, cn, 4 - cn, 4 - cn, { color: "var(--line-strong)", opacity: 0.16 });
      // SN region: union of two rectangles, shown strongly only if the NI gate passes
      chart.rect(cs, cn, 4 - cs, 4 - cn, { color: "var(--accent)", opacity: gate ? 0.28 : 0.08 });
      chart.rect(cn, cs, 4 - cn, 4 - cs, { color: "var(--accent)", opacity: gate ? 0.28 : 0.08 });
      chart.vline(cn, { color: "var(--line-strong)", dash: "4 4" });
      chart.hline(cn, { color: "var(--line-strong)", dash: "4 4" });
      chart.vline(cs, { color: "var(--accent)", dash: "5 4" });
      chart.hline(cs, { color: "var(--accent)", dash: "5 4" });

      chart.dots([[t1, t2]], { color: "var(--series-2)", r: 6 });
      chart.label(t1, t2, "(" + t1.toFixed(2) + ", " + t2.toFixed(2) + ")", {
        anchor: "start", dx: 8, dy: -8, color: "var(--series-2)"
      });

      var minRej = Math.min(t1, t2) >= cn;
      var supRej = Math.max(t1, t2) >= cs;
      var snRej = gate && supRej;
      var msg = "当前点 $(" + t1.toFixed(2) + "," + t2.toFixed(2) + ")$，非劣效门槛 $\\min_k t_k^{(N)}=" + tn.toFixed(2) + "$。";
      msg += "min 检验：" + (minRej ? "<b>拒绝</b>" : "<b>不拒绝</b>") +
        "（$\\min(t_1,t_2)=" + Math.min(t1, t2).toFixed(2) + "$ 对 $c^{(N)}=" + cn.toFixed(2) + "$）。";
      msg += "非劣效门槛：" + (gate ? "<b>通过</b>" : "<b>未通过</b>") +
        "（$" + tn.toFixed(2) + "$ 对 $c^{(N)}=" + cn.toFixed(2) + "$）。";
      msg += "优效条件：" + (supRej ? "<b>满足</b>" : "<b>不满足</b>") +
        "（$\\max(t_1,t_2)=" + Math.max(t1, t2).toFixed(2) + "$ 对 $c^{(S)}=" + cs.toFixed(2) + "$）。";
      msg += "所以优效-非劣效程序：" + (snRej ? "<b>拒绝</b>" : "<b>不拒绝</b>") + "。";
      if (snRej && !minRej) {
        msg += "<br><b>两者分岔：</b>优效-非劣效拒绝，但 min 检验不拒绝。这正是阿尔茨海默例子的情形——一个终点优效、另一个非劣效，足以支持优效-非劣效结论，但不足以支持全或无结论。";
      }
      if (!gate) {
        msg += "<br><span class='muted'>非劣效门槛未通过时，紫色区域只是优效条件的形式区域，程序整体不拒绝。</span>";
      }
      read.innerHTML = msg;
    }

    [csEl, cnEl, t1El, t2El, tnEl].forEach(function (e) { e.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

---

## 4.7 软件实现

原书写作时（2010 年），本章的算例用 SAS 完成，程序可从作者网站 `http://www.multxpert.com` 下载：

- **程序 2.1**：实现 4.3 节的至少一个程序，包括 Bonferroni、固定序列与 fallback；它还包含第 2 章 2.6 节的其他基于 p 值的程序。
- **程序 4.1**：在骨关节炎试验中实现 OLS 与 GLS 程序。
- **程序 4.2**：为同一试验做 OLS/GLS 的样本量计算。
- **程序 4.3**：在阿尔茨海默试验中实现 Tamhane–Logan 优效-非劣效程序。

原书明确指出：参数化 fallback 与 4A 程序在写作时**没有现成软件**，临界值分别见 Huque and Alosh (2008) 与 Li and Mehrotra (2008)。这句话有时效性：十几年后可能有新的实现，引用前应查当前软件文档，不能把 2010 年的状态当成今天的事实。

本教程的 R 脚本 `code/chapter-04.R` 是**教学补充**，不是原书 SAS 程序的翻译。它只复算确定性的公式与临界值：

- 骨关节炎的 $t$、OLS、Logan–Tamhane 自由度、单侧 p 值与相关阈值；
- 阿尔茨海默的 $t^{(S)}$、$t^{(N)}$、$c^{(S)}$、$c^{(N)}$ 与判定；
- PAAS、4A 的 $\alpha$ 分配；
- min 检验的样本量乘子（用 `mvtnorm::pmvnorm()` 数值积分）；
- GLS 权重与操作化效应量。

它**没有**复算表 4.1、4.2 的模拟结果（那些是 10 万次模拟的功效表，随机种子与模拟设置未完全给出，逐格复现没有意义），也没有运行原书 SAS 程序。讲义中的 R 输出是 2026-11-02 在本机 R 4.6.0 上实际运行的结果。

---

## 案例：同一组数据，四种问题

把本章的两个例子并排看，可以看清「推断目标决定程序」这件事。

### 骨关节炎试验：全局与单终点

表 4.3 的数据给出 $t=(1.67,2.18)$，相关 0.36。四个目标分别问：

| 目标 | 程序 | 结果 | 解释 |
|---|---|---|---|
| 至少一个 | 单步参数化或 Bonferroni | 最小 p 对应躯体功能，Bonferroni 校正后 $2\times0.0152=0.0304>0.025$ | 若只控制「至少一个」的 FWER，按 Bonferroni 不显著；若用 OLS 全局程序则显著 |
| 全局 | OLS | $t_{\mathrm{OLS}}=2.335$，$\nu=110$，单侧 $p=0.0107$ | 总体效应显著 |
| 全或无 | min 检验 | $\min(t)=1.67<1.97$ | 不能证明两个终点都有效 |
| 优效-非劣效 | 不适用 | 没有预设非劣效界值 | 不能事后补界值 |

全局显著后做单终点闭合：疼痛的校正 p 值为 $\max(0.0107,0.0486)=0.0486$，不显著；躯体功能为 $\max(0.0107,0.0152)=0.0152$，显著。所以「总体有效」主要由躯体功能驱动。这个结论比「两个终点都有效」弱，但比「至少一个有效」更具体。

注意表中的「至少一个」一行：Bonferroni 与 OLS 给出不同答案，不是算错了，而是它们控制不同的全局假设、对不同备择有不同的功效。**选程序之前先写清推断目标**，否则数字无法比较。

### 阿尔茨海默试验：全或无与优效-非劣效

表 4.4 的数据给出 $t^{(S)}=(2.45,1.65)$、$t^{(N)}=(3.43,2.47)$，$\alpha=0.025$：

| 目标 | 程序 | 结果 | 解释 |
|---|---|---|---|
| 全或无 | min 检验 | $\min(t^{(S)})=1.65<1.97$ | 不能证明两个终点都优效 |
| 优效-非劣效 | Tamhane–Logan | $\max(t^{(S)})=2.45\ge2.25$，$\min(t^{(N)})=2.47\ge1.97$ | 全局拒绝 |
| 单终点优效 | 闭合/逐步 | 只有 $t_1^{(S)}=2.45\ge1.97$ | ADAS-Cog 优效，CIBIC-Plus 非劣效 |

同一个试验，全或无说不显著，优效-非劣效说显著。差异不在数据，而在问题：前者要求两个终点都优效，后者允许「一个优效 + 一个非劣效」。监管沟通中必须预先写明采用哪一个，不能看到 min 检验不显著再改用优效-非劣效。

### 教学构造：如果相关更高

假设骨关节炎的两个终点相关不是 0.36 而是 0.8，$t$ 不变。OLS 统计量变为

$$t_{\mathrm{OLS}}=\frac{1.67+2.18}{\sqrt{2+2\times0.8}}=\frac{3.85}{1.897}=2.03,$$

单侧 p 值约 0.022（$\nu=110$），仍在 0.025 边缘显著；相关 0.9 时 $t_{\mathrm{OLS}}=1.96$，p 约 0.026，不显著。这就是「相关性越高，独立信息越少」的代价。注意这是**教学构造**：只改相关系数、固定 $t$ 与自由度，用来说明 OLS 的性质，不是原书数据。

---

## 代码复现

运行 `Rscript code/chapter-04.R`，实际输出如下（R 4.6.0，mvtnorm 1.4.1）：

```text
R 4.6.0 | mvtnorm 1.4.1 

== 1. Osteoarthritis: t, OLS, p, correlation threshold ==
t1, t2:                    1.6676 2.1835 
t_OLS:                     2.3351 
df (Logan-Tamhane):        110.00 
one-sided p:               0.0107 
rho at p = 0.025:          0.8881 

== 2. Alzheimer: superiority and noninferiority t ==
tS:                        2.447 1.646 
tN:                        3.426 2.469 
cS = t(0.9875, 326):       2.2518 
cN = t(0.975, 326):        1.9673 
SN reject:                 TRUE 
superior endpoints:        1 
min test reject:           FALSE 

== 3. PAAS and 4A alpha allocation ==
PAAS alpha2:               0.00524 
4A alpha*:                 0.000298 
p1 = 0.050: alpha2 = 0.04500
p1 = 0.100: alpha2 = 0.02979
p1 = 0.244: alpha2 = 0.00500

== 4. Min test sample size multipliers ==
m = 2, rho = 0.0: multiplier = 1.313
m = 2, rho = 0.2: multiplier = 1.293
m = 2, rho = 0.5: multiplier = 1.247
m = 4, rho = 0.0: multiplier = 1.619
m = 4, rho = 0.2: multiplier = 1.579
m = 4, rho = 0.5: multiplier = 1.483

== 5. GLS weights and operational effect sizes ==
rho = 0.5
  GLS weights:             0.091 0.455 0.455 
  Lambda_OLS, Lambda_GLS:  0.395 0.308 
rho = 0.9
  GLS weights:             1.400 -0.200 -0.200 
  Lambda_OLS, Lambda_GLS:  0.345 0.608 
```

逐项对照：

- 骨关节炎 $t_1=1.6676$、$t_2=2.1835$，与原书 1.67、2.18 一致；$t_{\mathrm{OLS}}=2.3351$ 对 2.334（原书四舍五入），p=0.0107 对 0.0107。
- 相关阈值：原书说「大于 0.91」，精确根为 0.8881。按精确根，0.89 已经不显著；原书的 0.91 是把阈值粗略取整还是笔误，无法从文中确定，但数值上不一致。教程以精确计算为准，并在「原书问题记录」中保留这一差异。
- 阿尔茨海默 $t^{(S)}=(2.447,1.646)$、$t^{(N)}=(3.426,2.469)$，与原书 2.45、1.65、3.43、2.47 一致；$c^{(S)}=2.2518$、$c^{(N)}=1.9673$，与原书 2.25、1.97 一致。
- PAAS $\alpha_2=0.00524$，原书 0.0052；4A $\alpha^*=0.000298$，原书 $3.0\times10^{-4}$；$p_1=0.244$ 处 $\alpha_2=0.00500$，与原书 0.005 一致。
- min 检验乘子：$m=2,\rho=0.2$ 得 1.293（原书 1.29），$m=4,\rho=0.2$ 得 1.579（原书 1.58）。
- GLS：$\rho=0.9$ 时权重 $(1.400,-0.200,-0.200)$、$\Lambda_{\mathrm{GLS}}=0.608$，与图中读数一致；$\rho=0.5$ 时权重 $(0.091,0.455,0.455)$，没有负权重，但终点 1 的权重已经被压得很低。

没有复现的部分：

- 表 4.1、4.2 的模拟功效：原书给出 10 万次模拟的结果，但未给出随机数种子与完整的模拟代码；用不同的种子会得到小数点后第二位的差异。本教程不把模拟表当作可逐格复现的确定性结果。
- SAS 程序 4.1–4.3：本机没有 SAS，未运行。R 脚本按公式重写了关键计算，但不保证与原 SAS 程序的输出格式或数值细节完全一致。
- 参数化 fallback 与 4A 的临界值：原书说没有现成软件；本脚本只复算 $\alpha$ 分配，不复算其临界值。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 4.1　加权 Bonferroni 与 PAAS</div>
<p>一项试验有两个终点，总单侧 $\alpha=0.05$，预先给第一个终点权重 0.8、第二个 0.2。(a) 写出加权 Bonferroni 的两个水平。(b) 若两个 p 值独立，用 PAAS 计算第二个终点的水平。(c) 两者差多少？PAAS 的独立性假定在这里起什么作用？</p>
<details><summary>展开答案</summary>
<div>
<p>(a) $\alpha_1=0.8\times0.05=0.04$，$\alpha_2=0.2\times0.05=0.01$。</p>
<p>(b) PAAS 要求 $\prod_{i=1}^2(1-\alpha_i)=1-\alpha$，所以</p>
<p>$$\alpha_2=1-\frac{1-0.05}{1-0.04}=1-\frac{0.95}{0.96}=0.0104167.$$</p>
<p>(c) 差 0.00042，约 4%。PAAS 把第二个终点的水平略微调高，是因为它用「两个终点至少一个假阳性」的联合概率来分配 $\alpha$；这个计算只在两个 p 值独立时严格成立。若终点正相关，$\alpha_2$ 的可用份额会变小，PAAS 的 0.0104 可能偏宽松。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.2　固定序列、fallback 与 PAAS 的分岔</div>
<p>两个终点，单侧 $\alpha=0.05$。fallback 取 $\alpha_1=0.04$、$\alpha_2=0.01$。观测到 $p_1=0.045$、$p_2=0.02$。分别用固定序列、fallback、PAAS 判定，并解释为什么固定序列与另外两个不同。fallback 与 PAAS 在这里结果相同，是巧合还是必然？在什么参数下它们会分岔？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>固定序列：</strong>$p_1=0.045<0.05$，拒绝 $H_1$；$p_2=0.02<0.05$，拒绝 $H_2$。两个都显著。</p>
<p><strong>Fallback：</strong>$p_1=0.045>0.04$，$H_1$ 不拒绝；$H_2$ 只能用 $\alpha_2=0.01$，$p_2=0.02>0.01$，也不拒绝。没有终点显著。</p>
<p><strong>PAAS：</strong>$\alpha_2=1-0.95/0.96=0.0104$；$H_1$ 在 0.04 上不拒绝，$H_2$ 在 0.0104 上也不拒绝。没有终点显著。</p>
<p>固定序列与另外两个不同，是因为它不在第一个终点上「预留」$\alpha$：它直接用全 $\alpha=0.05$ 检验 $H_1$，所以 0.045 能通过；fallback 和 PAAS 必须为 $H_2$ 保留份额，要求 $H_1$ 在 0.04 上显著，0.045 就过不了。</p>
<p>fallback 与 PAAS 在这里相同，是因为 $H_1$ 都没通过，两者都只用 $\alpha_2$ 检验 $H_2$。这不是必然：若 $p_1=0.03$、$p_2=0.02$，fallback 会拒绝 $H_1$ 并把份额转给 $H_2$，$H_2$ 在 0.05 上显著；PAAS 不转移，$H_2$ 仍在 0.0104 上，不显著。分岔出现在「第一个终点通过、第二个 p 值落在 $\alpha_2$ 与 $\alpha_1+\alpha_2$ 之间」的时候。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.3　4A 的 $\alpha_2$</div>
<p>$\alpha=0.05$、$\alpha_1=0.04$，两个独立终点（$m_1=m_2=1$）。(a) 计算 4A 的 $\alpha^*$。(b) 求 $p_1=0.15$、$0.20$、$0.25$ 时的 $\alpha_2$。(c) 与 fallback 的 $\alpha_2=0.01$ 比较，4A 在什么范围内更宽松？</p>
<details><summary>展开答案</summary>
<div>
<p>(a) 先检验条件：$\alpha_1+\alpha_1^2/m_1-\alpha_1^3/m_2=0.04+0.0016-0.000064=0.041536\le0.05$，条件满足。</p>
<p>$$\alpha^*=0.04\left(1-\sqrt{2-0.04-\frac{0.05}{0.04}}\right)^2=0.04(1-\sqrt{0.71})^2\approx0.000991.$$</p>
<p>(b) $p_1=0.15$：$\alpha^*/p_1^2=0.000991/0.0225=0.0440$，超过 $\alpha_1$，取 $\alpha_2=0.04$。$p_1=0.20$：$0.000991/0.04=0.0248$。$p_1=0.25$：$0.000991/0.0625=0.0159$。</p>
<p>(c) 4A 在 $p_1<\sqrt{0.000991/0.01}\approx0.315$ 时给出比 0.01 更大的 $\alpha_2$；超过这个点后 4A 更严。注意 $p_1\le\alpha_1$ 时 4A 直接把 $\alpha$ 全给第二族，这是它的「第一族通过后不惩罚」性质。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.4　OLS 统计量与自由度</div>
<p>两个终点，$t_1=2.0$、$t_2=1.5$，样本相关 $\hat\rho=0.3$，每组 $n=50$。(a) 计算 $t_{\mathrm{OLS}}$。(b) 用 Logan–Tamhane 自由度公式计算 $\nu$。(c) 求单侧 p 值，并判断在 0.025 水平是否显著。</p>
<details><summary>展开答案</summary>
<div>
<p>(a) $t_{\mathrm{OLS}}=(2.0+1.5)/\sqrt{2+2(0.3)}=3.5/\sqrt{2.6}=2.171$。</p>
<p>(b) $\nu=\frac12(50+50-2)(1+1/2^2)=\frac12(98)(1.25)=61.25$。</p>
<p>(c) 单侧 p 值 $=1-F_{t}(2.171;61.25)\approx0.0169<0.025$，显著。</p>
<p>注意：若误用 $n_1+n_2-2=98$，p 值会略小（约 0.0162），结论不变但数字不同。OLS 的自由度不是普通的合并两样本自由度，这是本章最容易抄错的一处。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.5　GLS 的负权重</div>
<p>三个终点，相关矩阵</p>
<p>$$\mathbf R=\begin{pmatrix}1&0.84&0.84\\0.84&1&0.2\\0.84&0.2&1\end{pmatrix}.$$</p>
<p>(a) 计算 $\mathbf R^{-1}J$ 与归一化 GLS 权重。(b) 解释为什么会出现负权重。(c) 负权重为什么会让「所有终点效应都为负」时仍可能拒绝全局原假设？</p>
<details><summary>展开答案</summary>
<div>
<p>(a) 用 R 或手算得 $\mathbf R^{-1}J=(2.273,-0.758,-0.758)'$，和为 $0.758$，归一化权重为</p>
<p>$$w=(3.0,-1.0,-1.0)'.$$</p>
<p>(b) 终点 1 与终点 2、3 的相关都是 0.84，而 2 与 3 之间只有 0.2。终点 1 的独立信息最少，GLS 反而给它最大正权重、给 2 和 3 负权重，用「2 与 3 的对比」来抵消终点 1 的冗余。负权重是线性无偏估计在强相关下的一种代数结果，不是数据错误。</p>
<p>(c) 若三个终点效应都为负且大致相等，$t\approx(-a,-a,-a)$，则 $w't=-3a+a+a=-a<0$，不会拒绝。反常出现在效应方向不一致时：取 $t=(3,-1,-1)$，则 $w't=3\times3+(-1)(-1)+(-1)(-1)=11$，全局显著，但终点 2、3 的效应为负。负权重把「终点 2、3 比终点 1 差」编码成了正信号，即使它们的绝对效应为负。所以 GLS 的拒绝不能读成「所有终点都有效」，必须回到各终点的方向与权重符号。</p>
<p class="muted">教学要点：GLS 的拒绝域不是「所有终点都为正」的并集，负权重使它可能被「方向不一致」的模式触发。解释 GLS 结果时必须同时看权重与各终点方向。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.6　min 检验的样本量</div>
<p>一项试验有两个共同主要终点，相关约 0.2。单终点检验每臂需要 120 例才能达到 80% 功效。(a) 用本章乘子估算 min 检验所需样本量。(b) 若有四个终点，乘子 1.58，样本量是多少？(c) 这个代价是否值得？给出两种替代设计。</p>
<details><summary>展开答案</summary>
<div>
<p>(a) $120\times1.293\approx155$ 例/臂。</p>
<p>(b) $120\times1.579\approx190$ 例/臂。</p>
<p>(c) 没有标准答案。若两个终点都必须是共同主要终点、监管要求全或无，这个代价是必须付的。替代方案：其一，把其中一个终点改为次要终点，用固定序列或门控（第 5 章），只对主要终点做全或无；其二，若临床可接受「一个优效 + 其余非劣效」，改用优效-非劣效设计，样本量通常低于 min 检验。代价是否值得，取决于「所有终点都有效」这个结论对临床决策的必要性，而不是统计上的方便。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.7　Tamhane–Logan 判定</div>
<p>取 $c^{(S)}=2.25$、$c^{(N)}=1.97$。对下列三组统计量判断：(i) 全局优效-非劣效是否拒绝；(ii) min 检验是否拒绝；(iii) 哪些终点可声明优效。A：$t^{(S)}=(2.6,1.2)$，$t^{(N)}=(2.0,1.5)$。B：$t^{(S)}=(2.0,2.4)$，$t^{(N)}=(2.1,2.0)$。C：$t^{(S)}=(2.3,1.0)$，$t^{(N)}=(2.2,2.1)$。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>A：</strong>$\max t^{(S)}=2.6\ge2.25$，但 $\min t^{(N)}=1.5<1.97$，非劣效门槛未过，全局不拒绝。min 检验：$\min t^{(S)}=1.2<1.97$，不拒绝。不能声明任何终点优效——全局程序没通过，闭合程序不启动。</p>
<p><strong>B：</strong>$\max t^{(S)}=2.4\ge2.25$，$\min t^{(N)}=2.0\ge1.97$，全局拒绝。min 检验：$\min t^{(S)}=2.0\ge1.97$，也拒绝。两个终点都可声明优效（$2.0$ 与 $2.4$ 都超过 1.97）。</p>
<p><strong>C：</strong>$\max t^{(S)}=2.3\ge2.25$，$\min t^{(N)}=2.1\ge1.97$，全局拒绝。min 检验：$\min t^{(S)}=1.0<1.97$，不拒绝。只有终点 1 可声明优效（$2.3\ge1.97$）；终点 2 只证明非劣效。</p>
<p>B 与 C 的对比说明：优效-非劣效程序不要求所有终点优效，但要求所有终点非劣效；C 是本章阿尔茨海默例子的抽象版本。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.8　全局显著后的闭合</div>
<p>三个终点，全局 OLS 检验的 p 值为 0.02，单终点单侧 p 值为 $p_1=0.03$、$p_2=0.01$、$p_3=0.04$，$\alpha=0.025$。用「全局 p 与单终点 p 取较大者」的简化闭合规则，判断哪些终点显著。这个规则在什么条件下才是精确的？</p>
<details><summary>展开答案</summary>
<div>
<p>终点 1：$\max(0.02,0.03)=0.03>0.025$，不显著。终点 2：$\max(0.02,0.01)=0.02<0.025$，显著。终点 3：$\max(0.02,0.04)=0.04>0.025$，不显著。</p>
<p>只有终点 2 显著。这个简化规则假定：全局检验与单终点检验的 p 值可以直接比较，且全局 p 值对每个终点的交集假设都是有效的。精确的闭合程序要对每个包含该终点的子集做全局检验，取所有相关 p 值的最大值；简化规则只在「全局程序对子集假设的 p 值都等于全集的 p 值」或某些单调结构下才精确。实际应用应使用 Lehmacher–Wassmer–Reitmeir 的闭合程序，而不是手工取 max。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.9　最不利配置与保守性</div>
<p>解释 min 检验的最不利配置为什么是「一个终点效应为 0，其余终点效应为无穷大」。在这个配置下，min 检验的拒绝概率是多少？这个论证说明了 min 检验的什么性质？</p>
<details><summary>展开答案</summary>
<div>
<p>设第 1 个终点 $\delta_1=0$，其余 $\delta_j\to\infty$。则 $t_1$ 的分布是标准 $t$（非中心参数为 0），$t_j\to\infty$ 几乎必然。min 检验要求 $\min_j t_j\ge c$；由于其余 $t_j$ 必然超过 $c$，这个事件等价于 $t_1\ge c$，概率为 $P(t_1\ge t_\alpha(\nu))=\alpha$。</p>
<p>也就是说，只要原假设允许「某个终点完全无效、其他终点效应无穷大」，min 检验的拒绝概率就被这个无效终点卡在 $\alpha$，其他终点的无穷大效应完全帮不上忙。这不是程序算错，而是原假设 $H_U$ 太宽：它包含临床上不可信、但数学上允许的配置。因此 min 检验是水平 $\alpha$ 的，但在实际备择下功效远低于 $\alpha$ 所暗示的水平；样本量乘子 1.29–1.58 就是这种保守性的代价。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.10　设计选择（开放题）</div>
<p>某试验有两个共同主要终点，相关约 0.2，单终点 80% 功效需每臂 100 例。申办方希望「至少有一个终点显著」就能申报。你会建议哪种程序？如果监管要求「两个终点都显著」，方案要改多少？如果临床团队坚持样本量不能超过每臂 120 例，有哪些可行的让步？</p>
<details><summary>展开答案</summary>
<div>
<p>「至少一个」对应 4.3 节的至少一个程序。若两个终点都按单终点 $\alpha$ 检验，FWER 会膨胀到约 $1-(1-0.025)^2\approx0.049$（单侧 0.025 时）；应使用 Bonferroni（每个 0.0125）、Holm 或利用相关性的参数化/重抽样程序。若相关 0.2，参数化程序比 Bonferroni 略宽，但增益有限。</p>
<p>「两个都显著」对应 min 检验，乘子 1.293，样本量约 $100\times1.293\approx130$ 例/臂。若上限 120，缺口约 8%。可行让步：提高效应量假设（若临床可接受）、降低功效目标（如 80%→75%，需说明理由）、把其中一个终点改为次要终点并用固定序列/门控、或改用优效-非劣效设计（若临床可接受「一个优效 + 一个非劣效」）。不能做的是：先按「至少一个」设计，看到结果后再改称「两个都显著」——这会破坏 FWER 控制。</p>
<p>评分要点：是否明确写出推断目标、是否区分「至少一个」与「全或无」的样本量代价、是否给出至少两种有临床依据的让步，而不是只调数字。</p>
</div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 多终点 | multiple endpoints | 同一试验测量多个临床结局 |
| 共同主要终点 | co-primary endpoints | 每个都必须达到才支持阳性结论 |
| 至少一个程序 | at-least-one procedure | 控制「至少一个假阳性」的 FWER |
| 全局程序 | global procedure | 汇集多个终点证据检验总体效应 |
| 全或无程序 | all-or-none procedure | 要求所有终点都显著 |
| 优效-非劣效 | superiority-noninferiority | 至少一个优效、其余非劣效 |
| 交集假设 | intersection hypothesis | 所有单终点原假设的交 |
| 并集假设 | union hypothesis | 至少一个单终点原假设成立 |
| 并交检验 | union-intersection test | 用于至少一个目标 |
| 交并检验 | intersection-union test | 用于全或无/优效-非劣效 |
| 闭环检验 | closed testing procedure | 对所有交集假设做水平 $\alpha$ 检验 |
| 加权 Bonferroni | weighted Bonferroni | 按权重分配 $\alpha$ |
| PAAS | prespecified adaptive alpha allocation | 按独立 p 值联合分配 $\alpha$ |
| 固定序列 | fixed-sequence | 按预设顺序逐次检验，不显著即停 |
| 回退程序 | fallback procedure | 显著后把 $\alpha$ 转给下一个 |
| 4A 程序 | adaptive alpha allocation approach | 第一族通过后自适应调整第二族水平 |
| 参数化回退 | parametric fallback | 用联合分布计算临界值 |
| 单步参数化 | single-step parametric | 同时检验所有终点，用联合分布定临界值 |
| OLS 统计量 | ordinary least squares statistic | 等权汇总 $t$ |
| GLS 统计量 | generalized least squares statistic | 用 $\mathbf R^{-1}$ 加权汇总 $t$ |
| 操作化效应量 | operational effect size | 去掉样本量因子的标准化效应量 $\Lambda$ |
| 负权重 | negative weights | GLS 在强相关下可能出现的权重 |
| min 检验 | min test | 全或无的并交检验 |
| 最不利配置 | least favorable configuration | 使功效最小的参数配置 |
| 优效性 | superiority | 治疗优于对照 |
| 非劣效性 | noninferiority | 治疗不差于对照超过界值 |
| 广义多元 $t$ 分布 | generalized multivariate t | 各 $t$ 分母不同的联合分布 |
| 重抽样 | resampling | 用 bootstrap 估计联合分布 |
| 条件化 | conditioning | 在非劣效通过的事件上计算临界值 |
| 单调性 | monotonicity | 统计量更极端时拒绝结论不变 |

## 易错点

- **把全局 p 值当成每个终点的 p 值。** 全局显著只说明「总体有效应」，不说明每个终点都显著。骨关节炎的全局 p=0.0107，但疼痛终点校正后 p=0.0486，不显著。
- **用 FDR 做确证性多终点。** FDR 控制的是「拒绝中假阳性的期望比例」，不是 FWER；确证性试验的监管要求通常是 FWER。第 2 章已讨论，本章不再展开。
- **固定序列的顺序事后改。** 固定序列的顺序必须预先写进方案；看到 p 值后再排序，等于数据驱动地选择检验顺序，FWER 不再受控。
- **PAAS 当成万能分配。** PAAS 的推导假定 p 值独立；终点正相关时它可能偏宽松。相关结构已知时，参数化或重抽样程序更合适。
- **4A 与 fallback 混淆。** 4A 的第一族通过后把整个 $\alpha$ 给第二族，fallback 只转移第一族用剩的份额；两者的 $\alpha_2$ 曲线不同（图 4.1）。
- **OLS 自由度用 $n_1+n_2-2$。** 多终点 OLS 的自由度应按 Logan–Tamhane 公式或 O'Brien 的 $n_1+n_2-2m$，不是普通两样本 $t$ 的自由度。
- **忽略 GLS 负权重。** 负权重会让「方向不一致」的数据触发全局显著；解释 GLS 结果时必须同时看权重符号与各终点方向。
- **min 检验不乘样本量。** 两个终点、相关 0.2 时乘子约 1.29；四个终点约 1.58。按单终点样本量直接做全或无，功效会远低于目标。
- **优效/非劣效界值事后设定。** 界值必须在揭盲前、方案中预先规定；事后挑一个使结果显著的界值，推断无效。
- **优效-非劣效拒绝后声称所有终点优效。** 程序只保证「至少一个优效、其余非劣效」；哪些终点优效要用闭合程序逐个判断。

## 原书问题记录

1. **印刷页 150：OLS 的相关阈值。** 原书说样本相关系数大于 0.91 时 OLS 在单侧 0.025 不显著。用书中同一组 $t=(1.67,2.18)$ 与 $\nu=110$ 精确求解，阈值是 $\hat\rho=0.8881$，不是 0.91。0.91 可能是粗略取整或笔误；教程以 0.888 为准，并在图 4.2 的读数中保留这一差异。差异不影响「相关性越高、OLS 越不敏感」的定性结论。
2. **印刷页 147：bootstrap 校正 p 值的公式残缺。** 英文原书与译本都显示为「满足 $p_i(k)\le p_i,\,1,\ldots,m$ 的比例」，缺少对 $j$ 的最小化。按上下文与 Westfall–Young 的算法，应为
   $$\hat p_i^{\mathrm{boot}}=\frac1K\sum_{k=1}^K I\left\{\min_{1\le j\le m}p_j(k)\le p_i\right\}.$$
   教程按补全后的公式讲解；引用原书时需注意这一处排版缺失。
3. **印刷页 164：软件可用性有时效性。** 原书说参数化 fallback 与 4A「目前没有软件实现」，这是 2010 年的状态。今天可能有新的 R 包或 SAS 宏；引用前应查当前文档，不能把原书这句话当作永久结论。这不是原书错误，而是需要标注时效的陈述。

## 复习清单

- [ ] 我能用自己的话区分至少一个、全局、全或无、优效-非劣效四个目标，并各举一个临床试验例子。
- [ ] 我能写出 (4.1)–(4.3) 的 $H_I$、$H_U$、$H_U^{(SN)}$，并说明哪个用 UI、哪个用 IU。
- [ ] 我知道为什么确证性多终点通常控制 FWER 而不是 FDR。
- [ ] 我能计算加权 Bonferroni 的 $\alpha_i=w_i\alpha$，并解释权重必须预先设定。
- [ ] 我能推导 PAAS 的两终点公式 $\alpha_2=1-(1-\alpha)/(1-\alpha_1)$，并说明独立性假定的作用。
- [ ] 我能写出固定序列与 fallback 的检验规则，并解释「use it or lose it」与 $\alpha$ 回收的差别。
- [ ] 我能画出 4A 的 $\alpha_2(p_1)$ 曲线，说明它与 fallback、PAAS 的交点。
- [ ] 我能写出单步参数化程序的 $t_{\max}$ 与临界值定义，并说明广义多元 $t$ 分布为什么难算。
- [ ] 我能复述参数化 fallback 的递归临界值定义。
- [ ] 我能写出 bootstrap 校正 p 值的公式，并说明它为什么利用了终点间的相关性。
- [ ] 我能写出 OLS/GLS 统计量、$\mathbf R^{-1}J$ 权重与操作化效应量 $\Lambda$。
- [ ] 我能解释 GLS 负权重的来源，并给出一个方向不一致导致反常拒绝的例子。
- [ ] 我能用骨关节炎数据复算 $t_{\mathrm{OLS}}$、$\nu=110$、p=0.0107。
- [ ] 我能说明 OLS 的相关阈值精确值是 0.888，而不是原书的 0.91。
- [ ] 我能写出 min 检验的规则、最不利配置与样本量乘子。
- [ ] 我能解释 min 检验为什么保守，以及负象限、有界区间等放宽原假设的思路。
- [ ] 我能写出 Tamhane–Logan 的 $t^{(S)}$、$t^{(N)}$、$t_{\max}^{(S)}$、$t_{\min}^{(N)}$ 与拒绝规则。
- [ ] 我能用阿尔茨海默数据判断全局是否拒绝、哪个终点优效、哪个只非劣效。
- [ ] 我能解释为什么 min 检验与优效-非劣效程序在同一数据上给出不同结论。
- [ ] 我能用闭合原则在全局显著后判断单个终点，并说明简化 max 规则的局限。
- [ ] 我知道参数化 fallback 与 4A 在原书写作时没有现成软件，引用前要查当前实现。
- [ ] 我能区分「原书数据」「教学构造」「教学补充」，不把模拟表当成可逐格复现的确定性结果。
- [ ] 我能说明本章 R 脚本复算了什么、没复算什么。
- [ ] 我能为一个具体的多终点试验选择程序，并写出选择理由与样本量代价。

> **下一讲**：[第 5 章　临床试验中的门控程序](05-gatekeeping.html) —— 多终点程序处理「并列的多个假设」；门控程序处理「有先后、有父子结构的多组假设」，把 $\alpha$ 在终点族之间传递，同时保持 FWER。
