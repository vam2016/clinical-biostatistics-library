# 第 15 章　样本量

## 学习目标

读完这一讲，你应该能够：

1. 说清生存研究样本量计算为什么**先算事件数、再算患者数**，并解释"信息来自事件而不是人"这句话的确切含义；
2. 写出比例风险假定下的 $h_N(t)=\psi h_S(t)$ 与 $\theta=\log\psi$，并说明 $\theta$ 的符号方向；
3. 写出所需死亡数公式 (15.1) $d=4(z_{\alpha/2}+z_\beta)^2/\theta_R^2$ 与 (15.2) $d=4c(\alpha,\beta)/\theta_R^2$；
4. 从表 15.1 查出常用的 $c(\alpha,\beta)$，并说明为什么 $c$ 只依赖 $\alpha$ 与功效；
5. 写出不平衡分配的修正 $d=c(\alpha,\beta)/\{\pi(1-\pi)\theta_R^2\}$，并说明为什么失衡会**增加**所需死亡数；
6. 复述 (15.3)–(15.8) 的推导主线：对数秩统计量 $U\sim N(\theta V,V)$、$k=z_{\alpha/2}\sqrt V$、$V=(z_{\alpha/2}+z_\beta)^2/\theta_R^2$、$V\approx d/4$；
7. 解释为什么 $V\approx d/4$ 只需要"两组人数相近"，而**不需要**任何生存分布假定；
8. 用 (15.9) $S_N(t)=[S_S(t)]^{\psi}$ 把"五年生存率从 0.41 提高到 0.60"翻译成 $\psi_R=0.57$、$\theta_R=-0.562$、$d=133\to140$；
9. 反过来，由"中位生存期从 3.3 年延长到 5 年"求出 $\psi_R=0.78$、$d\approx680$，并解释为什么同一个试验对不同的目标效应量给出完全不同的样本量；
10. 写出 (15.10) $n=d/\P(\text{death})$ 与 (15.11) 的 Simpson 三点公式，说明 $a$、$f$ 的含义；
11. 独立推导 (15.15)：均匀入组下 $\P(\text{death})=1-\frac1a\int_f^{a+f}S(u)\dd u$；
12. 复算例 15.2 的三个情景（400 / 393 / 903），并解释"没有随访期"为什么让患者数增加一倍多；
13. 写出近似式 $n=2d/\{2-S_S(\tau)-S_N(\tau)\}$，取 $\tau=f+a/2$，并说明它**倾向于**高估样本量、但在 $f=0$ 这类配置下可能低估；
14. 用 (15.12) 把招募速率 $m$、入组期 $a$ 与所需死亡数联系起来，会读"$a$–$f$ 双向设计表"；
15. 说出本章公式失效的三种情形（非比例风险、预期有依赖性删失、复合终点/竞争风险），并知道替代做法。

## 先修检查

- 第 1 讲：风险函数、生存函数、删失；
- 第 2 讲：对数秩检验的 $U$ 与方差 $V$；
- 第 3 讲：Cox 模型、得分检验与对数秩检验的等价性（3.14 节）；
- 第 5 讲：Weibull 模型与 $S(t)=\exp(-\lambda t^\gamma)$；
- 第 12 讲：竞争风险（本章末会提到它的样本量问题）；
- 第 13、14 讲：偏似然的信息量、删失对信息的影响；
- 基础：标准正态分位数 $z_p$、$\Phi(\cdot)$、定积分与 Simpson 数值积分、一元二次不等式的解法。

> **一句话路线图**：15.1 定义要检测的效应量 $\theta_R$；15.2 只用 $\theta_R$、$\alpha$、功效算出**需要多少死亡**；15.3 再用入组期 $a$、随访期 $f$ 与生存曲线算出**每个人在研究中死亡的概率**，把死亡数换算成**患者数**。

> **本章的贯穿问题**：为什么样本量公式里**没有生存分布**？因为对数秩检验的方差近似只取决于**死亡数**：$V\approx d/4$。这是生存试验设计最重要的一个事实——**事件是货币，患者只是携带事件的容器**。理解了这一点，后面所有的公式都只是"如何用患者去凑够事件"的会计。

---

## 15.1 区分两个治疗组

### 15.1.1 设定与效应量

设第 I 组接受**标准治疗**（standard），第 II 组接受**新治疗**（new）。在比例风险假定下

$$
h_N(t)=\psi\,h_S(t),
$$

其中 $\psi$ 是未知的**风险比**（hazard ratio），$\theta=\log\psi$ 是**对数风险比**。

- $\theta=0$：两组无差异；
- $\theta<0$：新治疗风险更低、生存更长；
- $\theta>0$：标准治疗更好。

本章一律用**双侧**检验。若新治疗被预期更好，$\theta_R<0$；但公式里 $\theta_R$ 只以平方出现，所以符号不影响 $d$。

### 15.1.2 为什么用对数秩检验作为设计基准

第 2 章的对数秩检验与第 3 章 Cox 模型的**得分检验**（score test）在两组情形下完全等价（3.14 节）。因此：

- 以对数秩检验推导出的样本量，对"用 Cox 模型做分析"同样适用；
- 分析阶段若调整了协变量，Schoenfeld (1983) 证明 (15.1) 仍然成立——**调整协变量不改变所需事件数的一阶近似**（它改变的是检验的实际功效，通常略有提高）。

> **教学补充（一个常见误解）**：Cox 模型里还有一条"每个协变量至少 10 个事件"的经验法则（events per variable, EPV）。那条法则管的是**参数估计的稳定性/过拟合**，与本章的**检验功效**是两件事。一个研究可以满足 EPV=10 却仍然功效不足，反之亦然。不要把它们混为一谈。

### 15.1.3 事件是货币

生存数据有删失，所以"随访了 400 人"不等于"获得了 400 人的完整生存时间"。分析真正用到的信息，是**死亡发生的那一瞬间**：每一个死亡时间点贡献一次"谁在风险集中"的比较。

因此设计分两步：

1. **先算需要多少死亡** $d$——这一步只依赖 $\theta_R,\alpha,\beta$，与入组速度、随访长短、生存分布都无关；
2. **再算需要多少患者** $n$——这一步才需要生存曲线、入组期 $a$、随访期 $f$。

这就是本章 15.2 与 15.3 的分工。

---

## 15.2 计算所需的死亡人数

### 15.2.1 公式

设真实但未知的对数风险比为 $\theta_R$（**参考值**，reference value）。要求的死亡数 $d$ 满足：当 $\theta=\theta_R$ 时，以 $1-\beta$ 的概率在显著性水平 $\alpha$ 下判定 $\theta\ne0$。

$$
d=\frac{4(z_{\alpha/2}+z_\beta)^2}{\theta_R^2},\tag{15.1}
$$

其中 $z_{\alpha/2}$ 与 $z_\beta$ 分别是标准正态分布的**上** $\alpha/2$ 与上 $\beta$ 分位点。记

$$
c(\alpha,\beta)=(z_{\alpha/2}+z_\beta)^2,
$$

则

$$
d=\frac{4c(\alpha,\beta)}{\theta_R^2}.\tag{15.2}
$$

表 15.1 给出常用的 $c(\alpha,\beta)$：

<div class="table-wrap">

| $\alpha$ \ $1-\beta$ | 0.80 | 0.90 | 0.95 | 0.99 |
|:---:|---:|---:|---:|---:|
| 0.10 | 6.18 | 8.56 | 10.82 | 15.77 |
| 0.05 | 7.85 | 10.51 | 13.00 | 18.37 |
| 0.01 | 11.68 | 14.88 | 17.81 | 24.03 |
| 0.001 | 17.08 | 20.90 | 24.36 | 31.55 |

</div>

> **表 15.1 的来历**：$c$ 就是两个分位数之和的平方。例如 $\alpha=0.05$、功效 $0.90$：$z_{0.025}=1.9600$、$z_{0.10}=1.2816$，和 $3.2416$，平方 $10.508$，四舍五入 $10.51$。本讲用 R 的 `qnorm` 重算了整张表，与书中一致到小数点后两位（个别格差 0.01，见章末复现说明）。

**典型取值**：$\alpha=0.05$、$1-\beta=0.90$，即"90% 的机会在 5% 水平上检出差异"。这是肿瘤临床试验最常见的设定。

**为什么功效不取 0.95？** 因为 $d$ 与 $(z_{\alpha/2}+z_\beta)^2$ 成正比：从 0.90 提到 0.95，$c$ 从 10.51 涨到 13.00，多 24% 的事件；从 0.90 提到 0.99，多 75%。样本量的边际成本上升得很快，所以 0.90 是成本与把握的常用折中。

### 15.2.2 不平衡分配

(15.1) 假定两组人数相等。若第 I 组的分配比例为 $\pi$、第 II 组为 $1-\pi$，则

$$
d=\frac{c(\alpha,\beta)}{\pi(1-\pi)\,\theta_R^2}.
$$

验证：$\pi=0.5$ 时 $\pi(1-\pi)=0.25$，$1/0.25=4$，回到 (15.2)。$\pi=0.6$ 时 $\pi(1-\pi)=0.24$，$d$ 增加 $0.25/0.24-1=4.17\%$。

> **直觉**：检验比较的是两组的**期望死亡数之差**，其方差与 $1/n_1+1/n_2$ 成正比。在总人数固定时，$1/n_1+1/n_2$ 在 $n_1=n_2$ 处最小。任何失衡都在"浪费"信息，只能用更多事件补偿。

**实践**：2:1 随机（$\pi=2/3$）时 $\pi(1-\pi)=2/9$，$d$ 增加 $12.5\%$。这个代价常常是可以接受的（例如对照组样本稀缺、或新药毒性未知时多分配对照），但设计时必须算进去。

### 15.2.3 推导：从对数秩统计量到 $d$

这一段是本章唯一需要动笔的地方，但它的结论极其重要：**$d/4$ 就是 $\hat\theta$ 的方差倒数（Fisher 信息）**。

设共有 $r$ 个不同的死亡时间 $t_{(1)}<\cdots<t_{(r)}$。在第 $j$ 个死亡时间：

- 第 $i$ 组死亡 $d_{ij}$，风险人数 $n_{ij}$（$i=1,2$）；
- 合计 $n_j=n_{1j}+n_{2j}$，$d_j=d_{1j}+d_{2j}$；
- 第 I 组的期望死亡数 $e_{1j}=n_{1j}d_j/n_j$。

对数秩统计量

$$
U=\sum_{j=1}^r(d_{1j}-e_{1j}),
$$

其方差

$$
V=\sum_{j=1}^r\frac{n_{1j}n_{2j}\,d_j\,(n_j-d_j)}{n_j^2\,(n_j-1)}.\tag{15.3}
$$

**第一步：拒绝域。** 双侧检验在 $|U|>k$ 时拒绝，要求

$$
\P(|U|>k;\theta=0)=\alpha,\tag{15.4}
$$

且在 $\theta=\theta_R$ 时

$$
\P(|U|>k;\theta=\theta_R)=1-\beta.
$$

**第二步：$U$ 的分布。** Sellke 与 Siegmund (1983) 证明，$\theta$ 较小时

$$
U\;\dot\sim\;N(\theta V,\;V).
$$

注意均值是 $\theta V$ 而不是 $\theta$——这是"得分检验"的尺度：$U$ 是**得分函数**，它的量纲由信息 $V$ 决定。

**第三步：由 $\alpha$ 定 $k$。** 在 $\theta=0$ 下 $U\sim N(0,V)$ 且分布对称，故

$$
\P(U>k;\theta=0)=\P(U<-k;\theta=0)=\frac{\alpha}{2}.\tag{15.5}
$$

标准化得

$$
\frac{k}{\sqrt V}=z_{\alpha/2}\quad\Longrightarrow\quad k=z_{\alpha/2}\sqrt V.\tag{15.6}
$$

**第四步：由功效定 $V$。** 在 $\theta=\theta_R$ 下，若 $\theta_R<0$（新治疗更好），$U$ 的均值 $\theta_RV<0$，拒绝几乎只可能发生在左尾：

$$
\P(U<-k;\theta=\theta_R)\approx1-\beta.
$$

标准化：

$$
\frac{-k-\theta_RV}{\sqrt V}=z_\beta.
$$

代入 (15.6)：

$$
-z_{\alpha/2}\sqrt V-\theta_RV=z_\beta\sqrt V,
$$

两边除以 $\sqrt V$（$V>0$）并移项：

$$
V=\frac{(z_{\alpha/2}+z_\beta)^2}{\theta_R^2}.\tag{15.7}
$$

**第五步：把 $V$ 换成 $d$。** 当死亡数相对于风险人数较少时，$n_j-d_j\approx n_j$、$n_j-1\approx n_j$，(15.3) 近似为

$$
V\approx\sum_{j=1}^r\frac{n_{1j}n_{2j}d_j}{n_j^2}.\tag{15.8}
$$

若两组入组速度相近，$n_{1j}\approx n_{2j}$，则

$$
\frac{n_{1j}n_{2j}}{(n_{1j}+n_{2j})^2}\approx\frac{n_{1j}^2}{(2n_{1j})^2}=\frac14,
$$

于是

$$
V\approx\sum_{j=1}^r\frac{d_j}{4}=\frac d4.
$$

代入 (15.7)：

$$
\frac d4=\frac{(z_{\alpha/2}+z_\beta)^2}{\theta_R^2}
\quad\Longrightarrow\quad
d=\frac{4(z_{\alpha/2}+z_\beta)^2}{\theta_R^2}.
$$

这就是 (15.1)。

> **推导里最值得记住的一句**：$V\approx d/4$ 意味着 **$\hat\theta$ 的方差约为 $4/d$**，标准误约为 $2/\sqrt d$。所以：
> - $d=100$ → $\se(\hat\theta)\approx0.20$；
> - $d=400$ → $\se(\hat\theta)\approx0.10$；
> - 要让标准误减半，事件数要翻四倍。
>
> 这就是"事件是货币"的定量版本，也是第 13 章"信息量 = $\int Y\lambda\,\dd t$"在设计层面的特例。

### 15.2.4 为什么公式会低估

(15.8) 用了两个近似：$n_j-d_j\approx n_j$ 与 $n_{1j}\approx n_{2j}$。在**较晚**的死亡时间，两组风险人数都变少，且常常不再相等，于是

$$
\frac{n_{1j}n_{2j}}{n_j^2}<\frac14,
$$

从而 $V<d/4$。而 (15.7) 要求的 $V$ 是固定的，所以真实的 $d$ 必须**大于**公式给出的值。Collett 因此建议**向上取整**：例 15.1 算出 133，取 140。

> **教学补充**：向上取整不是迷信。若算出的 $d=133$，按 140 入组，实际功效略高于 0.90（本讲复算约 0.914）；若严格按 133，实际功效可能因上述近似而略低于 0.90。取整是给近似留余量。

### 15.2.5 例 15.1　慢性活动性肝炎

慢性活动性肝炎患者很快死于肝功能衰竭。现有一个新治疗，计划做临床试验。第一步：收集接受标准治疗、年龄相近的患者的生存时间，得到图 15.1 的 Kaplan–Meier 曲线。

从该曲线读出：

- 中位生存时间 **3.3 年**；
- $S_S(2)=0.70$，$S_S(4)=0.45$，$S_S(6)=0.25$；
- 五年生存率 $S_S(5)=0.41$。

**目标**：新治疗把五年生存率从 0.41 提高到 0.60。

**第一步：由生存率反推 $\psi_R$。** 在比例风险下

$$
S_N(t)=[S_S(t)]^{\psi},\tag{15.9}
$$

因为 $S(t)=\exp\{-H(t)\}$ 且 $H_N=\psi H_S$，所以 $S_N=\exp(-\psi H_S)=S_S^\psi$。于是

$$
\psi=\frac{\log S_N(t)}{\log S_S(t)}.
$$

代入 $S_S(5)=0.41$、$S_N(5)=0.60$：

$$
\psi_R=\frac{\log 0.60}{\log 0.41}=\frac{-0.5108}{-0.8916}=0.5729\approx0.57.
$$

**第二步：由 $\psi_R$ 得其余时点的生存率。**

$$
S_N(2)=0.70^{0.5729}=0.816\approx0.82,\quad
S_N(4)=0.45^{0.5729}=0.633\approx0.63,\quad
S_N(6)=0.25^{0.5729}=0.452\approx0.45.
$$

**第三步：中位生存时间。** $S_N(t)=0.5$ 给出新治疗的中位生存约 **6 年**（从 3.3 年延长到 6 年）。

**第四步：算死亡数。** 取 $\alpha=0.05$、$1-\beta=0.90$，查表 $c=10.51$，$\theta_R=\log0.57=-0.562$：

$$
d=\frac{4\times10.51}{0.562^2}=\frac{42.04}{0.3158}=133.1\to133.
$$

考虑低估，向上取整为 **140 例死亡**，即每组约 70 例。

> **一个小的数值口径**：书中先把 $\psi_R$ 四舍五入到 0.57，再取 $\log0.57=-0.562$。若直接用未舍入的 $0.5729$，$\theta_R=-0.5570$，$d=135.5$。两者都向上取整到 140，结论不变。本讲在复算时两种口径都列出，见 `code/chapter-15.R`。

**第五步：如果目标没那么乐观。** 若新治疗只把中位生存从 3.3 年延长到 5 年，则 $S_N(5)=0.5$，而 $S_S(5)=0.41$，于是

$$
\psi_R=\frac{\log0.5}{\log0.41}=\frac{-0.6931}{-0.8916}=0.7774\approx0.78,
$$

$$
d=\frac{4\times10.51}{(\log0.78)^2}=\frac{42.04}{0.06173}=681\approx680.
$$

> **数值口径提示**：与前面一样，书中先把 $\psi_R$ 舍入到 0.78 再取对数。若用未舍入的 $0.7774$，$\log\psi_R=-0.2518$，$d=663$。两者都写作"约 680"——这是 Collett 对样本量的表述方式（**样本量计算不需要精确到个位**）。`code/chapter-15.R` 同时打印两个值。

**从 140 到 680：目标效应量缩小不到 30%，事件数涨了近 5 倍。** 因为 $d\propto1/\theta_R^2$，而 $\theta_R\to0$ 时 $\theta_R^2$ 衰减得极快。这是样本量计算里最容易被低估的杠杆。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 15.1　所需死亡数 $d$ 对风险比 $\psi$（对数纵轴）</p>
    <p class="viz-sub">四条实线是 $\alpha=0.10/0.05/0.01/0.001$（功效由下方选择），灰虚线是 Freedman (1982) 的变体（取 $\alpha=0.05$）。拖动功效，看四条线整体上移；把 $\psi$ 从 0.57 拖到 0.78，看 $d$ 如何从 133 跳到 681。灰虚线几乎贴着 $\alpha=0.05$ 的蓝线——这就是原书说两个表达式"往往给出相近结果"的意思。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="pw-power">功效 $1-\beta$</label>
        <select id="pw-power">
          <option value="0.80">0.80</option>
          <option value="0.90" selected>0.90</option>
          <option value="0.95">0.95</option>
          <option value="0.99">0.99</option>
        </select>
      </div>
      <div class="ctl">
        <label for="pw-free">Freedman 近似</label>
        <select id="pw-free">
          <option value="on" selected>显示</option>
          <option value="off">隐藏</option>
        </select>
      </div>
    </div>
    <div id="pw-chart"></div>
    <div class="viz-readout" id="pw-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("pw-chart");
    if (!host) return;
    var D = window.SurvData && window.SurvData.ch15;
    if (!D) return;
    var selP = document.getElementById("pw-power");
    var selF = document.getElementById("pw-free");
    var readout = document.getElementById("pw-readout");

    /* 标准正态上分位点：Acklam 有理逼近 */
    function zq(p) {
      var a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
               1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00];
      var b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
               6.680131188771972e+01, -1.328068155288572e+01];
      var c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
               -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00];
      var d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
               3.754408661907416e+00];
      var pl = 0.02425, q, r;
      if (p < pl) {
        q = Math.sqrt(-2 * Math.log(p));
        return (((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) /
               ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1);
      }
      if (p <= 1 - pl) {
        q = p - 0.5; r = q * q;
        return (((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r+a[5])*q /
               (((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r+1);
      }
      q = Math.sqrt(-2 * Math.log(1 - p));
      return -(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) /
              ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1);
    }

    var ALPHA = [0.10, 0.05, 0.01, 0.001];
    var COL = ["var(--series-4)", "var(--series-1)", "var(--series-3)", "var(--series-5)"];
    var PSI = [];
    for (var v = 0.42; v <= 0.951; v += 0.01) PSI.push(+v.toFixed(2));

    function draw() {
      host.innerHTML = "";
      var power = +selP.value;
      var zb = zq(1 - power);
      var c = new Surv.Chart(host, {
        height: 340, xLabel: "风险比 ψ = h_N/h_S", yLabel: "所需死亡数 d（对数刻度）",
        xDomain: [0.42, 0.95], yDomain: [1.4, 3.6], xTicks: 6,
        yTickValues: [1.5, 2, 2.5, 3, 3.5],
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) {
          var p = Math.pow(10, v);
          return p >= 1000 ? (p / 1000).toFixed(0) + "k" : p.toFixed(0);
        }
      });
      c.setScales([0.42, 0.95], [1.4, 3.6]).axes();

      ALPHA.forEach(function (al, k) {
        var cc = Math.pow(zq(al / 2) + zb, 2);
        var pts = PSI.map(function (ps) {
          var th = Math.log(ps);
          return [ps, Math.log10(4 * cc / (th * th))];
        }).filter(function (q) { return q[1] <= 3.58; });
        c.line(pts, { color: COL[k], width: 2 });
      });

      if (selF.value === "on") {
        /* Freedman (1982)：把 (15.1) 中的 4/(log psi)^2 换成 {(1+psi)/(1-psi)}^2，
           即 d = c(alpha,beta) * {(1+psi)/(1-psi)}^2。取 alpha=0.05。 */
        var c05 = Math.pow(zq(0.025) + zb, 2);  /* zq 返回下分位点（负值），两者相加即 -(z_{a/2}+z_b) */
        var pts2 = PSI.map(function (ps) {
          var fr = Math.pow((1 + ps) / (1 - ps), 2);
          return [ps, Math.log10(c05 * fr)];
        }).filter(function (q) { return q[1] <= 3.58; });
        c.line(pts2, { color: "var(--ink-3)", width: 1.6, dash: "5 4" });
      }

      /* 书中的两个锚点 */
      var c05b = Math.pow(zq(0.025) + zb, 2);
      [0.57, 0.78].forEach(function (ps) {
        var th = Math.log(ps);
        var dd = 4 * c05b / (th * th);
        c.dots([[ps, Math.log10(dd)]], { color: "var(--series-2)", r: 5, ring: true });
        c.label(ps, Math.log10(dd), "d=" + Math.round(dd), { dy: -12, anchor: "middle" });
      });

      var th57 = Math.log(0.57), th78 = Math.log(0.78);
      var d57 = 4 * c05b / (th57 * th57), d78 = 4 * c05b / (th78 * th78);
      readout.innerHTML =
        '<div>当前功效 <b>' + power.toFixed(2) + '</b>，$\\alpha=0.05$ 时 $c=' + c05b.toFixed(2) +
        '$。在书中的目标 $\\psi_R=0.57$（$\\theta_R=' + th57.toFixed(3) + '$）下，需要 <b>d = ' +
        Math.round(d57) + '</b> 例死亡。</div>' +
        '<div>若目标改为 $\\psi_R=0.78$（中位 3.3→5 年），<b>d = ' + Math.round(d78) + '</b>。' +
        '目标效应缩小 ' + ((1 - Math.abs(th78 / th57)) * 100).toFixed(0) + '%，事件数变为 ' +
        (d78 / d57).toFixed(1) + ' 倍。</div>' +
        '<div style="color:var(--ink-3)">虚线是 Freedman (1982)：$d=c(\\alpha,\\beta)\\{(1+\\psi)/(1-\\psi)\\}^2$，' +
        '即在 (15.1) 中用 $\\{(1+\\psi)/(1-\\psi)\\}^2$ 替换 $4/(\\log\\psi)^2$。' +
        '$\\psi\\to1$ 时两者渐近相等（$\\log\\psi\\approx\\psi-1$）；$\\psi$ 越小，Freedman 给出的事件数越多。</div>';
    }
    selP.addEventListener("change", draw);
    selF.addEventListener("change", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

> **读图要点**：四条线在 $\psi$ 接近 1 时都急剧上升——因为 $d\propto1/(\log\psi)^2$，$\psi\to1$ 时 $\log\psi\to0$。这解释了为什么"想检出很小的疗效"需要天文数字的事件数。图上的两个橙点就是例 15.1 的两次计算：0.57→133，0.78→681。

---

## 15.3 计算所需的患者数

### 15.3.1 从事件数到患者数

大多数试验不是"一直做到死够 140 人为止"，而是"入组 400 人，然后等"。于是必须回答：**这 400 人里，在研究结束前会死多少个？**

设定：

- **入组期** $a$：患者在这段时间内陆续进入研究；
- **随访期** $f$：入组结束后再等 $f$；
- **研究总时长** $a+f$。

一位在时刻 $t\in(0,a)$ 入组的患者，到研究结束时已被随访 $a+f-t$。所以研究期间的死亡概率是

$$
n=\frac{d}{\P(\text{death})},\tag{15.10}
$$

而

$$
\P(\text{death})=1-\frac16\left\{\bar S(f)+4\bar S(0.5a+f)+\bar S(a+f)\right\},\tag{15.11}
$$

其中

$$
\bar S(t)=\frac{S_S(t)+S_N(t)}{2}
$$

是两组生存率的平均。

> **注意 $\bar S$ 的下标**：三项分别在 $f$、$0.5a+f$、$a+f$ 处取值。这是**最早入组者**（随访 $a+f$）、**最晚入组者**（随访 $f$）、**中点入组者**（随访 $0.5a+f$）三个随访时长。Simpson 法则用这三点近似整条曲线的积分。

### 15.3.2 推导：均匀入组 + Simpson 法则

从分布论的一般结果出发，患者在研究期间死亡的边际概率，等于"死亡且于时刻 $t$ 入组"对全部入组时刻的积分：

$$
\P(\text{death})=\int_0^a\P(\text{death and entry at }t)\,\dd t.\tag{15.13}
$$

联合概率拆成条件概率乘边际概率：

$$
\P(\text{death and entry at }t)=\P(\text{death}\mid\text{entry at }t)\times\P(\text{entry at }t).\tag{15.14}
$$

**假定入组速率均匀**，则入组时刻在 $(0,a)$ 上均匀分布，$\P(\text{entry at }t)=a^{-1}$。于是

$$
\P(\text{death})=\int_0^a\P(\text{death}\mid\text{entry at }t)\,a^{-1}\dd t
=1-\frac1a\int_0^a\P(\text{survival}\mid\text{entry at }t)\,\dd t.
$$

在 $t$ 入组、活到研究结束（$a+f$）的人，入组后活了 $a+f-t$。所以条件生存概率就是 $S(a+f-t)$：

$$
\P(\text{death})=1-\frac1a\int_0^aS(a+f-t)\,\dd t.
$$

换元 $u=a+f-t$（$\dd u=-\dd t$，$t=0\Rightarrow u=a+f$，$t=a\Rightarrow u=f$）：

$$
\boxed{\ \P(\text{death})=1-\frac1a\int_f^{a+f}S(u)\,\dd u\ }\tag{15.15}
$$

**Simpson 法则**（三点）：

$$
\int_u^vf(x)\,\dd x\approx\frac{v-u}{6}\left\{f(u)+4f\!\left(\frac{u+v}{2}\right)+f(v)\right\}.
$$

取 $u=f$、$v=a+f$，则 $(v-u)/6=a/6$，中点 $0.5a+f$：

$$
\int_f^{a+f}S(u)\,\dd u\approx\frac a6\left\{S(f)+4S(0.5a+f)+S(a+f)\right\}.
$$

代回 (15.15)，$1/a$ 与 $a$ 抵消：

$$
\P(\text{death})=1-\frac16\{S(f)+4S(0.5a+f)+S(a+f)\}.
$$

对两组分别算再平均（等概率随机化），就得到 (15.11)。

> **为什么是 Simpson 而不是梯形？** 生存函数是凸的（下降越来越慢），梯形法则会低估积分、从而高估死亡概率、低估样本量。Simpson 对三次以下多项式精确，对生存曲线这种光滑单调函数误差小得多。这是 Collett 选择它的实际理由。

> **教学补充（一般分配比例）**：若第 I 组比例 $\pi$，则
> $$\P(\text{death})=\pi\P(\text{death};\text{I})+(1-\pi)\P(\text{death};\text{II}),$$
> 即把 $\bar S$ 换成加权平均 $\pi S_S+(1-\pi)S_N$。(15.11) 是 $\pi=1/2$ 的特例。

### 15.3.3 招募速率与设计表

实际规划时，通常已知**每月能入组多少人** $m$。入组 $a$ 个月能招到 $ma$ 人，期望死亡数

$$
ma\times\P(\text{death}).
$$

要让这个数接近所需死亡数 $d$，可以数值求解

$$
d-\{ma\times\P(\text{death})\}\tag{15.12}
$$

关于 $a$（给定 $f$）或关于 $f$（给定 $a$）的零点。把结果排成 $a\times f$ 的双向表，就是研究设计时最有用的那张表。

### 15.3.4 例 15.2　三个情景

沿用例 15.1：$d=140$。从图 15.2 读出两组生存率。

**情景一：$a=18$、$f=24$（总 42 个月）**

$$
\bar S(24)=\frac{0.70+0.82}{2}=0.76,\quad
\bar S(33)=\frac{0.57+0.73}{2}=0.65,\quad
\bar S(42)=\frac{0.45+0.63}{2}=0.54.
$$

$$
\P(\text{death})=1-\frac16\{0.76+4(0.65)+0.54\}
=1-\frac{4.90}{6}=0.350.
$$

$$
n=\frac{140}{0.350}=400.
$$

18 个月招 400 人，即每月约 **22 人**。

**情景二：招募只有 18 人/月，延长入组到 $a=24$、$f=24$**

$$
\bar S(24)=0.76,\quad\bar S(36)=0.65,\quad\bar S(48)=0.50,
$$

$$
\P(\text{death})=1-\frac16\{0.76+4(0.65)+0.50\}=0.357,
\qquad n=\frac{140}{0.357}=393.
$$

每月 18 人 × 24 个月 = 432 人的招募能力，足以覆盖 393。**结论：延长入组 6 个月，就能用更慢的招募速度完成。**

**情景三：完全不设随访期（$a=20$、$f=0$）**

$$
\bar S(0)=1.00,\quad\bar S(10)=0.82,\quad\bar S(20)=0.79,
$$

$$
\P(\text{death})=1-\frac16\{1.00+4(0.82)+0.79\}=0.155,
\qquad n=\frac{140}{0.155}=903.2\approx903.
$$

需要每月 **45 人**，是情景一的两倍多。

> **这三个数字放在一起，就是本章最重要的一条设计直觉**：**随访期比入组期更"便宜"**。多等 24 个月（不花招募成本）把样本量从 903 降到 400；而入组期从 18 延到 24 个月只把样本量从 400 降到 393。原因是死亡概率由**随访时长**决定，而随访时长的下限由 $f$ 决定。**没有随访期，晚期死亡根本来不及发生。**

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 15.2　入组期 $a$ 与随访期 $f$ 如何决定患者数</p>
    <p class="viz-sub">左：两条生存曲线与 Simpson 三点（拖动 $a$、$f$，三点沿曲线滑动，阴影是 $\int_f^{a+f}\bar S$）。右：固定 $a$ 或 $f$ 时，所需患者数随另一个参数的变化；橙线是 400（例 15.2 情景一）。曲线由书中印出的 $\bar S$ 锚点（0、10、20、24、33、36、42、48 月）在 log 尺度上分段线性插值、再按 $S_N=S_S^{\psi}$ 反解重建——见下方"复现说明"。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ss-a">入组期 a（月）<output id="ss-a-out">18</output></label>
        <input id="ss-a" type="range" min="6" max="36" step="1" value="18">
      </div>
      <div class="ctl">
        <label for="ss-f">随访期 f（月）<output id="ss-f-out">24</output></label>
        <input id="ss-f" type="range" min="0" max="36" step="1" value="24">
      </div>
      <div class="ctl">
        <label for="ss-d">所需死亡数 d</label>
        <select id="ss-d">
          <option value="140" selected>140（例 15.1）</option>
          <option value="133">133（未取整）</option>
          <option value="680">680（ψ=0.78）</option>
        </select>
      </div>
    </div>
    <div id="ss-chart"></div>
    <div id="ss-chart2"></div>
    <div class="viz-readout" id="ss-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ss-chart");
    var host2 = document.getElementById("ss-chart2");
    if (!host) return;
    var inA = document.getElementById("ss-a");
    var inF = document.getElementById("ss-f");
    var outA = document.getElementById("ss-a-out");
    var outF = document.getElementById("ss-f-out");
    var selD = document.getElementById("ss-d");
    var readout = document.getElementById("ss-readout");

    /* 书里直接印出的是 Sbar(t)（例 15.2 的 0.76/0.65/0.54、情景三的 0.82/0.79）。
       先对 Sbar 做 log 尺度分段线性插值，再由 Sbar=(S_S+S_S^psi)/2 反解 S_S。 */
    var ANCH = [[0, 1], [10, 0.82], [20, 0.79], [24, 0.76],
                [33, 0.65], [36, 0.65], [42, 0.54], [48, 0.50]];
    var PSI = 0.5729;
    function lnSbar(t) {
      if (t <= 0) return 0;
      if (t >= 48) {
        var sl = (Math.log(0.50) - Math.log(0.76)) / (48 - 24);
        return Math.log(0.50) + sl * (t - 48);
      }
      for (var i = 1; i < ANCH.length; i++) {
        if (t <= ANCH[i][0]) {
          var f = (t - ANCH[i - 1][0]) / (ANCH[i][0] - ANCH[i - 1][0]);
          return Math.log(ANCH[i - 1][1]) + f * (Math.log(ANCH[i][1]) - Math.log(ANCH[i - 1][1]));
        }
      }
      return Math.log(0.5);
    }
    function Sbar(t) { return Math.exp(lnSbar(t)); }
    /* 二分反解 (s + s^psi)/2 = Sbar */
    function sS(sb) {
      var lo = 0, hi = 1;
      for (var k = 0; k < 60; k++) {
        var m = (lo + hi) / 2;
        if ((m + Math.pow(m, PSI)) / 2 < sb) lo = m; else hi = m;
      }
      return (lo + hi) / 2;
    }
    function SS(t) { return sS(Sbar(t)); }
    function SN(t) { return Math.pow(SS(t), PSI); }
    /* 用 S_S 的锚点再插值一遍，保证两条曲线在锚点处与书中的 S_S/S_N 一致 */
    var SSA = [[0, 1], [10, 0.776], [20, 0.739], [24, 0.703],
               [33, 0.573], [36, 0.573], [42, 0.448], [48, 0.405]];
    function SSa(t) {
      if (t <= 0) return 1;
      if (t >= 48) {
        var sl = (Math.log(0.405) - Math.log(0.703)) / (48 - 24);
        return Math.exp(Math.log(0.405) + sl * (t - 48));
      }
      for (var i = 1; i < SSA.length; i++) {
        if (t <= SSA[i][0]) {
          var f = (t - SSA[i - 1][0]) / (SSA[i][0] - SSA[i - 1][0]);
          return Math.exp(Math.log(SSA[i - 1][1]) +
                 f * (Math.log(SSA[i][1]) - Math.log(SSA[i - 1][1])));
        }
      }
      return 0.4;
    }
    function SNa(t) { return Math.pow(SSa(t), PSI); }
    function pdeath(a, f) { return 1 - (Sbar(f) + 4 * Sbar(0.5 * a + f) + Sbar(a + f)) / 6; }

    function draw() {
      var a = +inA.value, f = +inF.value, d = +selD.value;
      outA.textContent = a; outF.textContent = f;
      host.innerHTML = ""; host2.innerHTML = "";

      /* ---------- 左：生存曲线 + 三点 ---------- */
      var c = new Surv.Chart(host, {
        height: 320, xLabel: "研究时间（月）", yLabel: "生存率 S(t)",
        xDomain: [0, 48], yDomain: [0, 1], xTicks: 6, yTicks: 5,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      c.setScales([0, 48], [0, 1]).axes();
      var g1 = [], g2 = [], gb = [];
      for (var t = 0; t <= 48; t += 0.5) {
        g1.push([t, SSa(t)]); g2.push([t, SNa(t)]); gb.push([t, (SSa(t) + SNa(t)) / 2]);
      }
      c.line(g1, { color: "var(--series-1)", width: 2.2 });
      c.line(g2, { color: "var(--series-2)", width: 2.2, dash: "6 4" });
      c.line(gb, { color: "var(--series-3)", width: 1.4, opacity: 0.75 });

      /* 积分区间 [f, a+f] 的阴影：以 Sbar 为上界 */
      var sh = [];
      for (var u = f; u <= a + f; u += 0.5) sh.push([u, Sbar(u)]);
      if (sh.length > 1) c.area(sh, { color: "var(--series-3)", opacity: 0.16, baseline: 0 });
      c.vline(f, { color: "var(--line-strong)", dash: "3 3", label: "f" });
      c.vline(a + f, { color: "var(--line-strong)", dash: "3 3", label: "a+f" });

      [[f, "f"], [0.5 * a + f, "中点"], [a + f, "a+f"]].forEach(function (q, k) {
        var tt = q[0];
        c.dots([[tt, Sbar(tt)]], { color: "var(--series-3)", r: 5, ring: true });
        c.label(tt, Sbar(tt), q[1] + "：" + Sbar(tt).toFixed(2),
                { dy: k === 0 ? 20 : -12, anchor: "middle" });
      });

      /* ---------- 右：n 对 a / n 对 f ---------- */
      var c2 = new Surv.Chart(host2, {
        height: 300, xLabel: "入组期 a（蓝）或随访期 f（橙），月", yLabel: "所需患者数 n",
        xDomain: [6, 36], yDomain: [0, 1400], xTicks: 6, yTicks: 5,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v >= 1000 ? (v / 1000).toFixed(1) + "k" : v.toFixed(0); }
      });
      c2.setScales([6, 36], [0, 1400]).axes();
      var ca = [], cf = [];
      for (var x = 6; x <= 36; x += 0.5) {
        ca.push([x, Math.min(1400, d / pdeath(x, f))]);
        cf.push([x, Math.min(1400, d / pdeath(a, x))]);
      }
      c2.line(ca, { color: "var(--series-1)", width: 2.2 });
      c2.line(cf, { color: "var(--series-2)", width: 2.2, dash: "6 4" });
      c2.vline(a, { color: "var(--series-1)", dash: "3 3" });
      c2.dots([[a, Math.min(1400, d / pdeath(a, f))]], { color: "var(--series-1)", r: 5, ring: true });
      c2.dots([[f, Math.min(1400, d / pdeath(a, f))]], { color: "var(--series-2)", r: 5, ring: true });
      c2.hline(400, { color: "var(--series-4)", dash: "5 4", label: "400" });

      var P = pdeath(a, f), n = d / P, rate = n / a;
      var approx = d / (1 - Sbar(f + a / 2));
      readout.innerHTML =
        '<div><span class="k">Simpson 三点</span> $\\bar S(' + f + ')=$ <b>' + Sbar(f).toFixed(3) +
        '</b>，$\\bar S(' + (0.5 * a + f).toFixed(0) + ')=$ <b>' + Sbar(0.5 * a + f).toFixed(3) +
        '</b>，$\\bar S(' + (a + f) + ')=$ <b>' + Sbar(a + f).toFixed(3) + '</b>。</div>' +
        '<div><span class="k">死亡概率</span> $\\P(\\text{death})=$ <b>' + P.toFixed(4) +
        '</b>；所需患者 <b>n = ' + Math.round(n) + '</b>（每月需入组 <b>' + rate.toFixed(1) + '</b> 人）。</div>' +
        '<div><span class="k">近似法</span> $\\tau=f+a/2=$ ' + (f + a / 2) +
        '，$n=2d/\\{2-S_S(\\tau)-S_N(\\tau)\\}=$ <b>' + Math.round(approx) + '</b>。' +
        (Math.abs(approx / n - 1) < 0.01
          ? '此处近似法与精确法几乎相同。'
          : (approx > n
              ? '近似法<b>高估</b>了 ' + ((approx / n - 1) * 100).toFixed(0) + '%。'
              : '近似法<b>低估</b>了 ' + ((1 - approx / n) * 100).toFixed(0) + '%。')) + '</div>' +
        '<div style="color:var(--ink-3)">蓝色实线：固定 $f=' + f + '$ 时 $n$ 随 $a$ 的变化；橙色虚线：固定 $a=' + a + '$ 时 $n$ 随 $f$ 的变化。$f=0$ 时橙线左端冲出图外（$n>1400$）——没有随访期，患者数会爆炸。</div>';
    }
    inA.addEventListener("input", draw);
    inF.addEventListener("input", draw);
    selD.addEventListener("change", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

> **复现说明（重要）**：书中的图 15.2 是印刷曲线，没有给出数据。本讲用的是**书中明确印出的数字**：$\bar S(24)=0.76$、$\bar S(33)=0.65$、$\bar S(42)=0.54$（例 15.2），$\bar S(0)=1.00$、$\bar S(10)=0.82$、$\bar S(20)=0.79$（情景三），$\bar S(36)=0.65$、$\bar S(48)=0.50$（情景二）。先对 $\bar S(t)$ 在 log 尺度上分段线性插值，再由 $\bar S=(S_S+S_N)/2$ 与 $S_N=S_S^{\psi}$ 反解 $S_S$。用这套曲线，例 15.2 的三个情景复现为 **0.3500 / 0.3567 / 0.1550**，与书中的 0.350 / 0.357 / 0.155 一致到小数点后三位；患者数 400 / 392.5 / 903.2，与书中的 400 / 393 / 903 一致（书中的 903 与精确值 903.2 的差异来自原书取整）。**锚点之间的曲线形状是重建的，不是原图**；书中未印的 $(a,f)$ 组合只应视为"同量级的示意"。`code/chapter-15.R` 里有这套插值的完整定义。

> **读图要点**：把 $f$ 从 24 拖到 0，看右图橙线怎么整体抬起来、左图阴影怎么缩成 $[0,a]$ 的一小段——死亡概率从 0.35 掉到 0.155，患者数从 400 涨到 903。再把 $a$ 从 18 拖到 36，看蓝线在 $f=24$ 时几乎躺平：**入组期延长对患者数的边际收益很小**，因为多招的人随访时间短、死亡概率低。

### 15.3.5 近似方法

一个更简单的公式。注意到 $\{S_S(\tau)+S_N(\tau)\}/2$ 是"活过 $\tau$ 的平均概率"，于是 0 到 $\tau$ 的死亡概率近似为

$$
1-\frac{S_S(\tau)+S_N(\tau)}{2},
$$

代入 (15.10)：

$$
n=\frac{2d}{2-S_S(\tau)-S_N(\tau)}.
$$

$\tau$ 的自然取法是**平均随访时长** $\tau=f+a/2$。

**例 15.3**：$a=18$、$f=24$，$\tau=24+9=33$ 月。图中 $S_S(33)=0.57$、$S_N(33)=0.73$，死亡概率 $=1-0.65=0.35$，$n=140/0.35=400$。**与例 15.2 完全相同**——但这只是巧合，书中也明说了"通常不会如此"。

> **近似法为什么"倾向于"高估？** Collett 的理由是：它只算到 $\tau=f+a/2$，**忽略了随访超过 $\tau$ 的那部分人还会继续死亡**，于是低估死亡概率、高估 $n$。
>
> 但这个论证只在 $1-S(t)$ 于随访区间上**凸**时成立。用本讲的重建曲线验算：
>
> | $(a,f)$ | 精确法（Simpson） | 近似法 | 差异 |
> |:---|---:|---:|---:|
> | (18, 24) | 400 | 400 | 0% |
> | (24, 12) | 562 | 583 | +3.7%（高估） |
> | (20, 0) | 903 | 778 | −13.9%（**低估**） |
>
> $f=0$ 时随访区间是 $[0,a]$，生存曲线前段陡降、后段变平，$1-S$ 是**凹**的，中点值**高于**区间平均值。近似法用的正是中点，于是它**高估**死亡概率、**低估** $n$。所以：**近似法是快速核对工具，不是保守上界**。两个方法都算，差距大就说明随访时间分布对结果影响很大，应回到精确法。

### 15.3.6 设计表

用重建曲线，固定 $d=140$、$\alpha=0.05$、功效 0.90，得到 $a\times f$ 的患者数表：

<div class="table-wrap">

| $a$ \ $f$ | 0 | 6 | 12 | 18 | 24 | 30 | 36 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 2446 | 882 | 718 | 640 | 504 | 407 | 345 |
| 9 | 1663 | 813 | 699 | 601 | 473 | 396 | 328 |
| 12 | 1323 | 792 | 677 | 568 | 454 | 387 | 313 |
| 15 | 1123 | 769 | 647 | 528 | 425 | 364 | 305 |
| **18** | 979 | 742 | 613 | 504 | **400** | 344 | 298 |
| 21 | 891 | 707 | 579 | 467 | 397 | 326 | 292 |
| 24 | 854 | 676 | 562 | 437 | 393 | 311 | 286 |
| 30 | 767 | 631 | 478 | 400 | 348 | 297 | 273 |
| 36 | 721 | 549 | 432 | 391 | 315 | 285 | 261 |

</div>

> **这张表怎么读**：
> 1. **横向看**（固定 $a$，加长随访）：$f$ 从 0 到 36，患者数几乎单调下降，但收益递减；
> 2. **纵向看**（固定 $f$，加长入组）：$a$ 从 6 到 36，患者数也下降，但在 $f$ 较大时降得很慢；
> 3. **左上角**（$a=6$、$f=0$）是灾难区：2446 人，因为所有人都在极短时间内入组、又立刻截止，几乎没有死亡；
> 4. 表中加粗的 **400** 是例 15.2 情景一；同一行 $f=24$、$a=24$ 的 **393** 是情景二。
>
> **这张表是本讲重建的**（见上一条复现说明），只用于展示表的读法。真实设计表必须用你自己的生存曲线重算。

### 15.3.7 招募速率反解

若每月只能招 $m$ 人，则需要在 $a$ 个月内招到 $n$ 人：$ma\ge n$。用本讲重建曲线：

- $m=18$、$f=24$：需要 $a=22$ 个月（$n=395$，容量 $18\times22=396$，刚好够）；
- $m=15$、$f=24$：需要 $a=26$ 个月（$n=376$，容量 $15\times26=390$）；
- $m=22$、$f=24$：需要 $a=19$ 个月（$n=399$，容量 $22\times19=418$；$a=18$ 时容量 396 差 3 人）；
- $m=30$、$f=24$：需要 $a=15$ 个月（$n=424$，容量 450）。

> **教学补充（一个实务细节）**：$ma\ge n$ 里的 $n$ 本身也依赖 $a$（因为入组期越长，早期入组者随访越久、死亡概率越高）。所以这是一个**隐式方程**，不能一步算出。实践中用试算或 (15.12) 的数值求根——这正是 Collett 说"这一算法可以编成程序"的原因。


```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 15.3　设计取舍：功效、事件数与分配比例</p>
    <p class="viz-sub">左：固定目标 HR，改变事件数 $d$，实际功效如何变化（三条线是 $\alpha=0.10/0.05/0.01$）。右：2:1 与 3:1 分配相对 1:1 的事件数膨胀，随分配比例 $\pi$ 连续变化。拖动"目标 HR"，看左图的交点如何左右移动——功效 0.90 对应的事件数就是 (15.1)。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="pw2-hr">目标风险比 ψ<output id="pw2-hr-out">0.57</output></label>
        <input id="pw2-hr" type="range" min="0.40" max="0.95" step="0.01" value="0.57">
      </div>
      <div class="ctl">
        <label for="pw2-alpha">显著性水平 α</label>
        <select id="pw2-alpha">
          <option value="0.10">0.10</option>
          <option value="0.05" selected>0.05</option>
          <option value="0.01">0.01</option>
        </select>
      </div>
    </div>
    <div id="pw2-chart"></div>
    <div id="pw2-chart2"></div>
    <div class="viz-readout" id="pw2-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("pw2-chart");
    var host2 = document.getElementById("pw2-chart2");
    if (!host) return;
    var inHR = document.getElementById("pw2-hr");
    var outHR = document.getElementById("pw2-hr-out");
    var selA = document.getElementById("pw2-alpha");
    var readout = document.getElementById("pw2-readout");

    function zq(p) {
      var a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
               1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00];
      var b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
               6.680131188771972e+01, -1.328068155288572e+01];
      var c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
               -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00];
      var d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
               3.754408661907416e+00];
      var pl = 0.02425, q, r;
      if (p < pl) { q = Math.sqrt(-2*Math.log(p));
        return (((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) /
               ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1); }
      if (p <= 1-pl) { q = p-0.5; r = q*q;
        return (((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r+a[5])*q /
               (((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r+1); }
      q = Math.sqrt(-2*Math.log(1-p));
      return -(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) /
              ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1);
    }
    /* 标准正态 CDF：Abramowitz–Stegun 7.1.26 的 erf 近似，绝对误差 < 1.5e-7 */
    function erf(x) {
      var s = x < 0 ? -1 : 1; x = Math.abs(x);
      var t = 1 / (1 + 0.3275911 * x);
      var y = 1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t
                   - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x);
      return s * y;
    }
    function Phi(x) { return 0.5 * (1 + erf(x / Math.SQRT2)); }

    var ALPHA = [0.10, 0.05, 0.01];
    var COL = ["var(--series-4)", "var(--series-1)", "var(--series-3)"];

    function draw() {
      var hr = +inHR.value;
      outHR.textContent = hr.toFixed(2);
      var th = Math.log(hr);
      host.innerHTML = ""; host2.innerHTML = "";

      /* ---- 左：功效 vs d ---- */
      var c = new Surv.Chart(host, {
        height: 300, xLabel: "观测到的死亡数 d", yLabel: "功效 1−β",
        xDomain: [20, 500], yDomain: [0, 1], xTicks: 5, yTicks: 5,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      c.setScales([20, 500], [0, 1]).axes();
      var pts = [];
      for (var d = 20; d <= 500; d += 5) pts.push([d, d]);
      ALPHA.forEach(function (al, k) {
        var line = pts.map(function (q) {
          var dd = q[0], V = dd / 4;
          var kk = Math.abs(zq(al / 2)) * Math.sqrt(V);  /* zq 返回的是下分位点，取绝对值得到临界值 */
          /* U ~ N(theta*V, V)：标准化时分子分母都除 sqrt(V) */
          var pw = Phi((-kk - th * V) / Math.sqrt(V)) +
                   (1 - Phi((kk - th * V) / Math.sqrt(V)));
          return [dd, Math.max(0, Math.min(1, pw))];
        });
        c.line(line, { color: COL[k], width: 2 });
      });
      c.hline(0.90, { color: "var(--line-strong)", dash: "4 4", label: "0.90" });
      var alSel = +selA.value;
      var need = 4 * Math.pow(zq(alSel / 2) + zq(0.10), 2) / (th * th);
      c.vline(Math.min(500, need), { color: "var(--series-2)", dash: "4 4" });
      c.dots([[Math.min(500, need), 0.90]], { color: "var(--series-2)", r: 5, ring: true });

      /* ---- 右：分配失衡的膨胀因子 ---- */
      var c2 = new Surv.Chart(host2, {
        height: 280, xLabel: "第 I 组分配比例 π", yLabel: "事件数膨胀因子",
        xDomain: [0.2, 0.8], yDomain: [0.9, 2.2], xTicks: 5, yTicks: 5,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      c2.setScales([0.2, 0.8], [0.9, 2.2]).axes();
      var line2 = [];
      for (var p = 0.2; p <= 0.801; p += 0.005) line2.push([p, 0.25 / (p * (1 - p))]);
      c2.line(line2, { color: "var(--series-1)", width: 2.2 });
      c2.vline(0.5, { color: "var(--line-strong)", dash: "3 3", label: "1:1" });
      c2.vline(2 / 3, { color: "var(--series-2)", dash: "3 3", label: "2:1" });
      c2.vline(0.75, { color: "var(--series-5)", dash: "3 3", label: "3:1" });
      c2.dots([[0.5, 1.0]], { color: "var(--series-1)", r: 4.5, ring: true });
      c2.dots([[2 / 3, 1.125]], { color: "var(--series-2)", r: 4.5, ring: true });
      c2.dots([[0.75, 1.333]], { color: "var(--series-5)", r: 4.5, ring: true });

      var dNeed = 4 * Math.pow(zq(alSel / 2) + zq(0.10), 2) / (th * th);
      var dNeedStr = dNeed > 2000 ? ">2000" : dNeed.toFixed(0);
      readout.innerHTML =
        '<div>目标 $\\psi=' + hr.toFixed(2) + '$（$\\theta=' + th.toFixed(3) + '$），$\\alpha=' +
        alSel + '$、功效 0.90：需要 <b>d = ' + dNeedStr + '</b> 例死亡（橙点）。</div>' +
        '<div>若观测到的事件数少于这个值，功效就达不到 0.90——左图中曲线穿过 0.90 横线的位置就是设计值。</div>' +
        '<div>右图：2:1 分配需多 12.5% 的事件，3:1 需多 33.3%。分配越失衡，代价增长得越快（$\\pi\\to0$ 或 1 时发散）。</div>' +
        '<div style="color:var(--ink-3)">三条线对应 $\\alpha=0.10/0.05/0.01$：把 $\\alpha$ 从 0.05 收紧到 0.01，同样事件数下功效明显下降——这就是"更严格"的代价。</div>';
    }
    inHR.addEventListener("input", draw);
    selA.addEventListener("change", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

> **读图要点**：左图把 (15.1) 反过来读——不是"给定 $\theta_R$ 求 $d$"，而是"给定 $d$ 看功效"。两条曲线在 0.90 处的交点就是设计值。把 $\psi$ 从 0.57 拖到 0.78，交点从 133 移到 681，整条曲线右移。右图是一个常被忽略的会计：**分配失衡直接吃掉信息**。

---

## 15.4 延伸阅读与本章的边界

Collett 在 15.4 节点了几条线，每一条都值得知道它解决什么问题：

| 文献 | 解决的问题 |
|:---|:---|
| Friedman, Furberg & DeMets (2010)；Matthews (2006)；Pocock (1983) | 临床试验设计的完整框架（本章只讲样本量） |
| Whitehead (1997) | **序贯试验**：边做边看，够了就停 |
| Jennison & Turnbull (2000) | **成组序贯**：期中分析的多重比较校正 |
| Machin et al. (2009)；Julious (2010) | 各类终点的样本量表 |
| PASS、nQuery Advisor | 商用样本量软件 |
| Bernstein & Lagakos (1978)；Schoenfeld (1981, 1983) | (15.1) 的不同推导与推广 |
| Schoenfeld & Richter (1982) | 指数分布下的简化 |
| Freedman (1982) | $\{(\mathrm{1}+\psi)/(1-\psi)\}^2$ 变体与近似法 |
| Lakatos (1988)；Lakatos & Lan (1992) | 分批入组、不依从、失访、**非比例风险** |
| Latouche, Porcher & Chevret (2004) | **竞争风险**下的亚分布风险样本量 |

### 15.4.1 公式失效的三种情形

本章所有公式都建立在三个假定上。任何一条不成立，算出来的 $n$ 就不可信：

**① 比例风险不成立。** (15.1) 的推导用了 $U\sim N(\theta V,V)$，其中 $\theta$ 是**单一**的对数风险比。若 HR 随时间变化（第 11 章），"检出 HR=0.57"这句话本身就没有唯一含义。此时应：
- 用**加权 log-rank**（如 Gehan–Wilcoxon，对早期差异更敏感）并按其方差重算；
- 或用 Lakatos 方法（基于马尔可夫模型，允许分段 HR）；
- 或把目标改为**限制平均生存时间差**（第 11 章），用 RMST 的方差公式算。

**② 预期存在依赖性删失。** 第 14 章的结论在这里变成设计问题：若高危者更早退出，实际观测到的事件会**少于**设计值，功效低于 0.90。应对：
- 在设计时把预期删失率**上调**（等效于把 $d$ 上调）；
- 或预先规定用 IPCW 做主要分析，并按加权估计量的方差（通常更大）重算 $n$。

**③ 复合终点 / 竞争风险。** 若主要终点是"死亡或进展"，而进展后死亡被视为竞争事件，则病因特异性 HR 与亚分布 HR 是两个不同的量，所需事件数也不同。Latouche et al. (2004) 给出了亚分布情形的公式；实践中常需要模拟。

> **教学补充（依从性稀释）**：若预期有 $p$ 比例的患者不依从（对照组转用新药，或新药组停药），观测到的效应会被**稀释**：$\theta_{\text{obs}}\approx(1-p)\,\theta_{\text{true}}$（对两组都如此时更复杂）。按 $\theta_{\text{obs}}$ 算 $d$，会让 $d$ 增加 $1/(1-p)^2$ 倍。例如 $\psi=0.57$、20% 不依从，$d$ 从 133 涨到约 208。这是"意向性分析"（ITT）原则的直接代价，设计时必须预留。

---

## 15.5 本章小结

<div class="box key">
<div class="box-title">五条主线</div>
<p><strong>1. 事件是货币。</strong> $V\approx d/4$，所以 $\se(\hat\theta)\approx2/\sqrt d$。样本量的第一问永远是"要多少事件"，不是"要多少人"。</p>
<p><strong>2. 事件数只由三个数决定。</strong> $d=4(z_{\alpha/2}+z_\beta)^2/\theta_R^2$。$\theta_R$ 是设计者选的，$\alpha$、$\beta$ 是设计者定的——<em>没有一个是数据估出来的</em>。</p>
<p><strong>3. 患者数 = 事件数 ÷ 死亡概率。</strong> 死亡概率由生存曲线、入组期 $a$、随访期 $f$ 共同决定；Simpson 三点公式把这三者缝在一起。</p>
<p><strong>4. 随访期比入组期更划算。</strong> $f$ 从 0 到 24 把 $n$ 从 903 降到 400；$a$ 从 18 到 24 只从 400 降到 393。</p>
<p style="margin-bottom:0"><strong>5. 效应量缩小，样本量爆炸。</strong> $d\propto1/\theta_R^2$。$\psi$ 从 0.57 到 0.78，$d$ 从 133 到 681。</p>
</div>

### 15.5.1 与其他各讲的接口

| 本讲的概念 | 在哪一讲被用到/来自哪一讲 |
|:---|:---|
| 对数秩统计量 $U$、方差 $V$ | 第 2 讲（定义）、第 3 讲（与得分检验等价） |
| $\se(\hat\theta)\approx2/\sqrt d$ | 第 13 讲（信息量 = 观测信息）、第 3 讲（偏似然） |
| 比例风险 $S_N=S_S^\psi$ | 第 1 讲（$S=e^{-H}$）、第 3 讲（PH 假定） |
| 删失对信息的影响 | 第 14 讲（依赖性删失会偷走事件） |
| 非比例风险下的替代 | 第 11 讲（RMST、时变 HR） |
| 竞争风险下的样本量 | 第 12 讲（亚分布 HR） |
| R 实现 | 第 17 讲（`survival`、`gsDesign`、`powerSurvEpi`） |

---

## 练习

> 标注"书中"的题目答案可在原书对应例题中找到；标注"补充"的是教学扩展。

<div class="exercise">
<div class="ex-num">练习 15.1　书中，15.2 节</div>
<div>
写出 (15.1) 并说明其中每个符号的含义。为什么公式里没有生存分布、没有删失比例、没有入组速度？
</div>
<details><summary>展开答案</summary>
<div>
$$d=\frac{4(z_{\alpha/2}+z_\beta)^2}{\theta_R^2}.$$

$z_{\alpha/2}$：标准正态上 $\alpha/2$ 分位点（双侧检验的临界值）；$z_\beta$：上 $\beta$ 分位点（功效 $1-\beta$）；$\theta_R=\log\psi_R$：要检出的对数风险比。

**为什么没有分布/删失/入组**：因为推导只用到对数秩统计量的渐近分布 $U\sim N(\theta V,V)$ 与 $V\approx d/4$。这两个结果只依赖"每个死亡时间点两组风险人数相近"，不依赖生存时间的分布形状，也不依赖删失如何产生——删失只通过"减少事件数"影响 $d$，而 $d$ 已经是公式的**输出**。入组速度影响的是"多久能攒够 $d$"，那是 15.3 的问题。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.2　书中，表 15.1</div>
<div>
用 $z_{0.025}=1.9600$、$z_{0.10}=1.2816$ 验证表 15.1 中 $\alpha=0.05$、功效 0.90 的格子是 10.51。再算 $\alpha=0.01$、功效 0.99 的格子，与表中 24.03 比较。
</div>
<details><summary>展开答案</summary>
<div>
第一格：$(1.9600+1.2816)^2=3.2416^2=10.508\approx10.51$。

第二格：$z_{0.005}=2.5758$，$z_{0.01}=2.3263$，和 $4.9021$，平方 $24.031\approx24.03$。✓

**注意**：表中个别格子与精确值差 0.01（如 $\alpha=0.05$、功效 0.95：精确值 12.995，表中 13.00；$\alpha=0.001$、功效 0.80：精确值 17.07，表中 17.08）。这是原书四位小数的舍入，不影响任何实际计算。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.3　书中，15.2 节</div>
<div>
某试验计划 2:1 随机（新药:对照），$\alpha=0.05$、功效 0.90、$\psi_R=0.60$。求所需死亡数，并与 1:1 比较。
</div>
<details><summary>展开答案</summary>
<div>
$\theta_R=\log0.60=-0.5108$，$c=10.51$。

1:1：$d=4\times10.51/0.5108^2=42.04/0.2609=161.1\to162$。

2:1（$\pi=2/3$）：$\pi(1-\pi)=2/9=0.2222$，
$$d=\frac{10.51}{0.2222\times0.2609}=181.3\to182.$$

**增加 12.5%**（$0.25/0.2222-1=0.125$）。一般地，比例为 $\pi:(1-\pi)$ 时，相对 1:1 的膨胀因子是 $0.25/\{\pi(1-\pi)\}$。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.4　书中，15.2.1 节</div>
<div>
从 $U\sim N(\theta V,V)$ 出发，完整推导 $V=(z_{\alpha/2}+z_\beta)^2/\theta_R^2$。指出哪一步用了"$\theta_R<0$"。
</div>
<details><summary>展开答案</summary>
<div>
1. 在 $\theta=0$ 下，$|U|>k$ 的概率为 $\alpha$；由对称性，$\P(U>k)=\alpha/2$，标准化得 $k/\sqrt V=z_{\alpha/2}$，即 $k=z_{\alpha/2}\sqrt V$。

2. 在 $\theta=\theta_R$ 下，$U\sim N(\theta_RV,V)$。要求 $\P(|U|>k)=1-\beta$。

3. **这里用了 $\theta_R<0$**：若新治疗更好，$\theta_RV<0$，分布整体左移，$|U|>k$ 几乎只由左尾 $U<-k$ 贡献，右尾可忽略。于是
$$\P(U<-k)\approx1-\beta
\;\Longrightarrow\;
\frac{-k-\theta_RV}{\sqrt V}=z_\beta.$$

（若 $\theta_R>0$，则改为右尾，得到同一个方程，因为两边同乘 $-1$ 后形式不变。）

4. 代入 $k=z_{\alpha/2}\sqrt V$：
$$-z_{\alpha/2}\sqrt V-\theta_RV=z_\beta\sqrt V
\;\Longrightarrow\;
-\theta_RV=(z_{\alpha/2}+z_\beta)\sqrt V
\;\Longrightarrow\;
V=\frac{(z_{\alpha/2}+z_\beta)^2}{\theta_R^2}.$$

最后一步两边除以 $\sqrt V>0$ 再除以 $-\theta_R>0$。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.5　书中，例 15.1</div>
<div>
验证 $\psi_R=\log0.60/\log0.41=0.57$，并算出 $S_N(2)$、$S_N(4)$、$S_N(6)$。若新治疗把五年生存率提高到 0.70 而不是 0.60，$\psi_R$ 与 $d$ 各是多少？
</div>
<details><summary>展开答案</summary>
<div>
$$\psi_R=\frac{-0.5108}{-0.8916}=0.5729\approx0.57.$$

$S_N(2)=0.70^{0.5729}=e^{0.5729\times(-0.3567)}=e^{-0.2043}=0.815$；
$S_N(4)=0.45^{0.5729}=e^{0.5729\times(-0.7985)}=e^{-0.4575}=0.633$；
$S_N(6)=0.25^{0.5729}=e^{0.5729\times(-1.3863)}=e^{-0.7942}=0.452$。

与书中 0.82 / 0.63 / 0.45 一致。

**提高到 0.70**：$\psi_R=\log0.70/\log0.41=(-0.3567)/(-0.8916)=0.400$，
$$d=\frac{4\times10.51}{(\log0.400)^2}=\frac{42.04}{0.8396}=50.1\to51.$$

只需约 51 例死亡（取整后 60）。**效应越大，事件越少**——但这也意味着试验更快结束、更少机会观察长期安全性。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.6　书中，例 15.1</div>
<div>
由"中位生存从 3.3 年延长到 5 年"求 $\psi_R$ 与 $d$，并与 $\psi_R=0.57$ 的情形比较。为什么 $d$ 增加这么多？
</div>
<details><summary>展开答案</summary>
<div>
中位 5 年意味着 $S_N(5)=0.5$；标准治疗下 $S_S(5)=0.41$。

$$\psi_R=\frac{\log0.5}{\log0.41}=\frac{-0.6931}{-0.8916}=0.7774\approx0.78.$$

$$d=\frac{4\times10.51}{(\log0.78)^2}=\frac{42.04}{(-0.2485)^2}=\frac{42.04}{0.06173}=681.$$

**为什么涨这么多**：$d\propto1/\theta_R^2$。$\theta_R$ 从 $-0.562$ 变到 $-0.248$，绝对值缩小到 44%，平方后缩小到 19.5%，$d$ 就变成 $1/0.195=5.1$ 倍。**样本量对效应量是二次反比**，这是设计中最需要谨慎的地方。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.7　书中，例 15.2</div>
<div>
复算情景一：$a=18$、$f=24$，三个 $\bar S$ 为 0.76 / 0.65 / 0.54。求死亡概率与患者数。若把 $f$ 改成 12（$a$ 仍 18），$\bar S(12)=0.82$、$\bar S(21)=0.72$、$\bar S(30)=0.59$，患者数变成多少？
</div>
<details><summary>展开答案</summary>
<div>
情景一：
$$\P=1-\frac{0.76+4(0.65)+0.54}{6}=1-\frac{4.90}{6}=0.350,\qquad n=\frac{140}{0.350}=400.$$

$f=12$：
$$\P=1-\frac{0.82+4(0.72)+0.59}{6}=1-\frac{4.29}{6}=0.285,\qquad n=\frac{140}{0.285}=491.$$

**随访期减半，患者数增加 23%**。注意三个取值点变成 $f=12$、$0.5a+f=21$、$a+f=30$——Simpson 三点始终是"最早/中点/最晚入组者的随访时长"。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.8　书中，15.3.2 节</div>
<div>
从 (15.15) 出发，用 Simpson 法则推出 (15.11)。说明为什么积分限是 $f$ 到 $a+f$ 而不是 $0$ 到 $a+f$。
</div>
<details><summary>展开答案</summary>
<div>
推导见 15.3.2。要点：

$$\P(\text{death})=1-\frac1a\int_0^aS(a+f-t)\,\dd t
\;\xrightarrow{u=a+f-t}\;
1-\frac1a\int_f^{a+f}S(u)\,\dd u.$$

**积分限的含义**：$u$ 是"入组后存活时长"，不是日历时间。最晚入组者（$t=a$）只可能活 $f$ 这么长，最早入组者（$t=0$）可以活 $a+f$。所以所有患者入组后的存活时长落在 $[f,a+f]$，而不是 $[0,a+f]$。$[0,f]$ 这段**没有任何患者能贡献**——那是在研究开始前就"应该"发生的时间。

Simpson 取 $u=f$、$v=a+f$、中点 $(u+v)/2=0.5a+f$，步长 $(v-u)/6=a/6$，即得 (15.11)。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.9　书中，例 15.2</div>
<div>
为什么"没有随访期"（$f=0$）会让患者数从 400 涨到 903？用死亡概率的公式解释，并说明如果 $f=0$ 且 $a\to\infty$ 会怎样。
</div>
<details><summary>展开答案</summary>
<div>
$f=0$、$a=20$ 时，三点是 $S(0)=1$、$S(10)=0.82$、$S(20)=0.79$。**第一点 $S(0)=1$ 意味着最早入组的人才刚刚开始随访就截止了**，贡献的死亡概率为 0。整条曲线的积分被 $[0,20]$ 这段"低死亡"区间主导，$\P=0.155$。

$f=24$ 时，三点是 $S(24)=0.76$、$S(33)=0.65$、$S(42)=0.54$——每个人都至少被随访 24 个月，晚期死亡被捕捉到，$\P=0.350$。

**$f=0$ 且 $a\to\infty$**：$\P\to1-\frac1a\int_0^aS(u)\dd u\to1-\bar S(\infty)$，即最终死亡率。但 $a\to\infty$ 意味着无限长的招募期，实际不可行。这说明了极限：**即使无限招募，也需要 $\int S$ 收敛得足够快**（即不能有太多"永不死亡"的人）。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.10　书中，例 15.3</div>
<div>
用近似法算 $a=18$、$f=24$ 的患者数，与例 15.2 比较。再用本讲的重建曲线算 $a=20$、$f=0$ 的近似值与精确值，判断近似法在这里是高估还是低估，并解释原因。
</div>
<details><summary>展开答案</summary>
<div>
$a=18$、$f=24$：$\tau=33$，$S_S(33)=0.57$、$S_N(33)=0.73$，
$$n=\frac{2\times140}{2-0.57-0.73}=\frac{280}{0.70}=400.$$
与例 15.2 相同（巧合，书中也明说"通常不会如此"）。

$a=20$、$f=0$：$\tau=10$。按本讲重建的锚点，$\bar S(10)=0.82$，且由 $(\bar S+S_N)/2$ 与 $S_N=S_S^{0.5729}$ 反解得 $S_S(10)=0.776$、$S_N(10)=0.864$（$\bar S=0.820$）。于是
$$n=\frac{280}{2-0.776-0.864}=\frac{280}{0.360}=778.$$
精确值（Simpson 三点，用同一重建曲线）是 **903.2**。**近似法低估了 13.9%**。

**为什么这次是低估**：近似法只用 $\tau=10$ 处的生存率代表 $[0,20]$ 的全部经历。当 $1-S(t)$ 在随访区间上是**凹**的（生存曲线先陡后平），中点值**高于**区间平均值；近似法用的正是中点，于是**高估**死亡概率、**低估**患者数。$f=0$ 恰好是这种情形；$f$ 较大时（如 (24,12)）近似法表现为高估（+3.7%）。

**结论**：Collett 说近似法"倾向于高估"是一般倾向，不是定理。**两种方法都算**，差异大就说明结果对随访时间分布敏感，应以精确法为准。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.11　补充，15.3.3 节</div>
<div>
某研究每月能招 15 人，计划随访 24 个月，$d=140$。用本讲的重建曲线求所需入组期 $a$，并说明为什么不能直接用 $n=400$ 除以 15。
</div>
<details><summary>展开答案</summary>
<div>
$400/15=26.7$ 个月——但这假定 $n$ 不随 $a$ 变。实际上 $a$ 越长，早期入组者随访越久、死亡概率越高，所需 $n$ **略小于** 400。

本讲复算：$a=26$ 时 $n=375.6$，容量 $15\times26=390\ge376$，可行；$a=25$ 时 $n=383.8$、容量 375，不够。所以 **$a=26$ 个月**。

**为什么不能直接除**：$n=d/\P(\text{death};a,f)$，而 $\P$ 是 $a$ 的函数。这是一个隐式方程 $ma=d/\P(a,f)$，需要用 (15.12) 数值求根。Collett 说"这一算法可以编成程序"正是这个意思。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.12　补充，15.4 节</div>
<div>
某试验预期 20% 的患者不依从，真实 $\psi=0.57$。若按"观测到的 $\psi$"设计，需要多少死亡？与 133 比较，并说明这个代价是否值得。
</div>
<details><summary>展开答案</summary>
<div>
依从性稀释的近似：$\theta_{\text{obs}}\approx(1-p)\theta_{\text{true}}=0.8\times(-0.562)=-0.450$。

$$d=\frac{4\times10.51}{0.450^2}=\frac{42.04}{0.2025}=207.6\to208.$$

**比 133 多 56%**。

**是否值得**：这取决于不依从能否被减少。若加强随访管理能把不依从从 20% 降到 10%，$d$ 降到 $\frac{42.04}{(0.9\times0.562)^2}=164$——省下 44 个事件，可能相当于少招 100 多人。**在设计阶段投入资源提高依从性，往往比扩大样本量更经济。**

注意：这个近似假定不依从是**随机**的（与预后无关）。若停药者恰恰是病情恶化者，稀释效应与依赖性删失（第 14 章）会叠加，情况更复杂。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.13　补充，15.4.1 节</div>
<div>
说出本章公式失效的三种情形，并各给一个替代做法。
</div>
<details><summary>展开答案</summary>
<div>
1. **非比例风险**：HR 随时间变化，"单一 $\psi_R$"无意义。替代：加权 log-rank、Lakatos 方法（分段 HR）、或改用 RMST 差（第 11 章）并按其方差算 $n$。

2. **依赖性删失**：高危者更早退出，实际事件少于设计值。替代：上调预期删失率（等效上调 $d$）、或用 IPCW 的方差重算（第 14 章）。

3. **竞争风险 / 复合终点**：病因特异性 HR 与亚分布 HR 是两个量。替代：Latouche et al. (2004) 的亚分布公式，或模拟（第 12 章）。

补充第四种：**分批入组 + 长期随访**（Lakatos 1988），以及**成组序贯**（Jennison & Turnbull 2000）——后者用 $\alpha$ 消耗函数调整每次期中分析的界，样本量通常略增。
</div>
</details>
</div>

---

## 英汉术语对照

| 英文 | 中文 | 说明 |
|---|---|---|
| sample size | 样本量 | 本章主题 |
| power | 功效 | $1-\beta$，正确拒绝错误原假设的概率 |
| type I error | I 型错误 | $\alpha$，错误拒绝正确原假设 |
| type II error | II 型错误 | $\beta$，未拒绝错误原假设 |
| reference value | 参考值 | $\theta_R$，设计时要检出的效应 |
| hazard ratio | 风险比 | $\psi=e^\theta$ |
| log-hazard ratio | 对数风险比 | $\theta=\log\psi$ |
| required number of deaths | 所需死亡数 | $d$，(15.1) |
| events per variable (EPV) | 每个变量的事件数 | 模型稳定性经验法则，与功效不同 |
| log-rank test | 对数秩检验 | 设计基准 |
| score test | 得分检验 | 与对数秩等价 |
| accrual period | 入组期 | $a$ |
| follow-up period | 随访期 | $f$ |
| recruitment rate | 招募速率 | $m$，人/月 |
| probability of death | 死亡概率 | (15.11) |
| Simpson's rule | Simpson 法则 | 三点数值积分 |
| uniform recruitment | 均匀入组 | 入组时刻 $\sim U(0,a)$ |
| Freedman's formula | Freedman 公式 | $\{(\mathrm{1}+\psi)/(1-\psi)\}^2$ 变体 |
| non-compliance | 不依从 | 稀释效应 |
| dilution | 稀释 | 观测效应小于真实效应 |
| intention-to-treat (ITT) | 意向性治疗 | 按随机分组分析 |
| sequential design | 序贯设计 | 边做边看 |
| group sequential | 成组序贯 | 期中分析 |
| interim analysis | 期中分析 | 数据监查 |
| adaptive design | 自适应设计 | 允许计划内修改 |
| restricted mean survival time (RMST) | 限制平均生存时间 | 非 PH 的替代终点 |
| subdistribution hazard | 亚分布风险 | 竞争风险 |
| Lakatos method | Lakatos 方法 | 允许非 PH、不依从、失访 |

---

## 易错点

1. **把 $d$ 当成患者数**。(15.1) 给的是**死亡数**。患者数还要除以死亡概率。看到"需要 140 人"就知道错了。

2. **忘了向上取整**。(15.8) 的两个近似都倾向于**低估** $d$（晚期风险集失衡使 $V<d/4$）。算出 133 就按 133 入组，实际功效会低于 0.90。

3. **把 $\theta_R$ 当成估计值**。$\theta_R$ 是**设计者选的目标**，不是从数据估的。报告时必须说"设计为检出 HR=0.57"。

4. **把 $\psi_R$ 的符号搞反**。$\psi<1$ 表示新治疗更好，$\theta=\log\psi<0$。但 $d$ 只依赖 $\theta_R^2$，符号不影响计算——只影响你对结果的叙述。

5. **以为 $d$ 依赖生存分布**。不依赖。$V\approx d/4$ 只要求两组风险人数相近。这是本章最反直觉、也最重要的结论。

6. **以为 $d$ 依赖删失比例**。不依赖——删失只通过"减少事件"影响你需要招多少人，不影响你需要多少事件。**事件数是目标，删失是成本。**

7. **混淆 EPV 与功效**。"每变量 10 个事件"管的是过拟合，不是检验功效。一个满足 EPV 的研究仍可能功效不足。

8. **在 (15.11) 里用错三个时点**。是 $f$、$0.5a+f$、$a+f$（最早/中点/最晚入组者的**随访时长**），不是 $0$、$0.5a$、$a$。

9. **把 $\bar S$ 当成 $S$ 的算术平均后再取幂**。$\bar S(t)=\{S_S(t)+S_N(t)\}/2$ 是**先算两组各自的 $S$ 再平均**，不是先平均参数再算 $S$。

10. **忘了 (15.9) 的 $S_N=S_S^\psi$ 要求 PH**。若 HR 随时间变化，这个换算不成立，$\psi_R$ 无定义。

11. **用中位生存期反推 $\psi$ 时忘记 $S_N(t_{\text{med},N})=0.5$**。中位 5 年意味着 $S_N(5)=0.5$，不是 $S_N(3.3)=0.5$。$3.3$ 是**标准治疗**的中位。

12. **把近似法的 $\tau$ 取成 $a+f$**。$\tau=f+a/2$ 是**平均随访时长**：入组期内均匀分布，平均入组时刻 $a/2$，所以平均随访 $f+a/2$。

13. **以为近似法一定高估**。一般倾向是高估（忽略 $\tau$ 后的死亡），但极端配置下可能低估。两种方法都算，差距大就检查。

14. **用 $n/a$ 当招募速率而不检查 $ma\ge n$**。$n/a$ 是"需要达到的速率"，$m$ 是"能达到的速率"。两者必须比较。

15. **忘了分配比例的影响**。2:1 随机让 $d$ 增加 12.5%，3:1 增加 33%。设计时必须用 $\pi(1-\pi)$ 修正。

16. **把"没有随访期"理解成"随访到研究结束"**。$f=0$ 意味着入组一结束就截止，最后入组的人随访时间为 0。这就是 $n$ 爆炸的原因。

17. **忽略不依从的稀释**。20% 不依从让 $d$ 增加 56%。ITT 分析下这是必然代价，设计时必须预留。

18. **在非比例风险下硬套 (15.1)**。若 HR 随时间变化，"检出 HR=0.57"没有唯一含义。应改用 RMST、加权 log-rank 或 Lakatos 方法。

19. **把本章公式用到单臂研究**。所有推导都基于**两组比较**的 log-rank。单臂研究（如与历史对照比较）的样本量需要不同的框架（通常基于精确的二项/生存概率）。

20. **把重建曲线算出的数字当成书中数字**。本讲的 $a\times f$ 表与近似法对照是**用重建曲线**算的，只在书中明确印出的锚点上与书一致。书中未印的组合，本讲数字只用于演示读表方法。

---

## 复习验收清单

- [ ] 我能解释为什么样本量计算分"事件数"与"患者数"两步；
- [ ] 我能写出 (15.1) 与 (15.2)，并说明每个符号；
- [ ] 我能从表 15.1 查出 $c(\alpha,\beta)$，并手算验证一个格子；
- [ ] 我能写出不平衡分配的修正公式，并算出 2:1 的膨胀因子；
- [ ] 我能从 $U\sim N(\theta V,V)$ 推导到 $V=(z_{\alpha/2}+z_\beta)^2/\theta_R^2$；
- [ ] 我能解释 $V\approx d/4$ 需要什么假定、不需要什么假定；
- [ ] 我能用 (15.9) 把"五年生存率 0.41→0.60"翻译成 $\psi_R=0.57$、$d=133$；
- [ ] 我能由"中位 3.3→5 年"算出 $\psi_R=0.78$、$d\approx680$；
- [ ] 我能写出 (15.10) 与 (15.11)，并说明三个时点的含义；
- [ ] 我能从 (15.15) 用 Simpson 法则推出 (15.11)；
- [ ] 我能复算例 15.2 的三个情景（400 / 393 / 903）；
- [ ] 我能写出近似法 $n=2d/\{2-S_S(\tau)-S_N(\tau)\}$，$\tau=f+a/2$；
- [ ] 我能解释近似法为什么倾向于高估，并说明它在什么情况下会低估；
- [ ] 我能用 (15.12) 反解招募期，并说明为什么是隐式方程；
- [ ] 我能读懂 $a\times f$ 设计表；
- [ ] 我能说出本章公式失效的三种情形及替代做法；
- [ ] 我能算出 20% 不依从对 $d$ 的影响（133→208）；
- [ ] 我能识别本章至少 12 个易错点。

---

> **下一讲**：第 16 章转向**贝叶斯生存分析**。第 15 章的所有推断都是频率派的：$\theta_R$ 是固定的未知常数，功效是"重复实验下拒绝原假设的频率"。贝叶斯框架把 $\theta$ 看成随机变量，用先验与后验取代 $P$ 值与功效——这会让我们重新回答"需要多少数据"这个问题（后验精度、贝叶斯功效、预测分布）。

<p class="muted">本讲依据 Collett《Modelling Survival Data in Medical Research》(4th ed.) 第 15 章编写。正文公式 (15.1)–(15.15) 与表 15.1 已与 PDF 原文（纸书 pp. 407–418）逐页核对；表 15.1 的 16 个格子用 R 的 <code>qnorm</code> 独立重算，与书中一致到两位小数（个别格差 0.01，系原书舍入）。例 15.1、15.2、15.3 的算术（$\psi_R=0.5729$、$d=133.1$、0.350/0.3567/0.1550、400/393/903、$\tau=33$）已用 R 复算。图 15.1/15.2 的原始数据未公开；本讲的生存曲线由书中明确印出的锚点在 log 尺度上分段线性重建，例 15.2 的三个情景与书完全一致，但 $a\times f$ 表与近似法对照是**重建曲线的产物**，只在书中印出的锚点上可信，已在 15.3.6 与练习 15.10 中逐处标明。复现细节见 <code>code/chapter-15.R</code> 与 README。</p>
