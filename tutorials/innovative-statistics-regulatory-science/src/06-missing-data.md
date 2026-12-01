# 第 6 章　缺失数据

> 第 5 章处理「界值」这一设计参数，第 6 章转向「数据不在那里」这一分析现实。作者的主线不是「找一个万能填补法」，而是：**先判断缺失机制，再决定分析策略；填补值不是观测值，填补后的方差必须另算。** 本章从 LOCF 的偏倚-方差权衡讲起，经过均值/中位数/回归填补、列联表的边际与条件热卡填补、独立性检验，最后落到 ICH E9(R1) 估计目标与 2×3 交叉设计的不完整数据 WLS。6.5.3 的 2×3 交叉设计是全书少见的「用不完全数据结构直接推断」范例，也是本讲 R 复算的重点。
>
> 本章印刷 153–178 / PDF 176–201，译本 `chapter13.html`；章末 PDF 201 为出版方页，正文到印刷 200。原书本章**没有编号图**，只有一张数据表（Table 6.1，68 名受试者的抑郁评分）。本讲重画 **3 幅教学图**，均非原书图片；表 6.1 逐格转录。原书没有随书数据或程序；`code/chapter-06.R` 是教学实现，不是原书代码/SAS 输出。

**建议分三遍读**：第一遍读 6.1–6.2（机制、LOCF、均值/中位数/回归填补）；第二遍读 6.3–6.4（列联表热卡填补、拟合优度、独立性检验）；第三遍读 6.5（近期方法、估计目标、2×3 交叉设计）。6.5.3 的矩阵记号较密，第一次只需抓住三件事：**只保留至少两个周期的受试者；用受试者内差消掉随机个体效应；δ 与 γ 由 d₁/d₂ 的联合结构估计。**

**图号提醒**：本讲的图 6.1–6.3 是教程重画的教学图，与原书没有对应编号图。原书 Table 6.1 是本讲唯一逐格转录的数据表。

## 学习目标

学完这一讲，你应该能：

1. 用「与观测/缺失值是否有关」区分 MCAR、MAR、MNAR，并说出各自允许的分析策略；
2. 区分 unit non-respondent 与 item non-respondent，说明为什么剔除后者违背 ITT；
3. 写出 LOCF 模型 (6.1)，推导完成者估计与 LOCF 估计的偏倚/方差；
4. 解释 LOCF 的偏倚-方差权衡，并说明「退出越早、偏倚越大」；
5. 复述 Shao–Zhong 的 ITT 假设 (6.2) 与 LOCF 渐近水平的三条性质；
6. 说明均值/中位数填补各自的优点与偏倚方向；
7. 写出回归填补模型 (6.4) 与预测均值填补的步骤；
8. 区分边际热卡填补与条件热卡填补，说明前者只保边际、后者保联合；
9. 写出 Theorem 6.1 的渐近分布，并解释 $M$、$P$、$1-\pi_C$ 的来源；
10. 写出拟合优度 $X_W^2$、$X_G^2$ 与尺度修正 $\lambda=D/(ab-1)$；
11. 写出独立性检验在条件/边际填补下的渐近分布，以及分层抽样下的 $\Sigma$；
12. 说出 MMRM、GEE、MI-GEE、CC-ANCOVA 的适用场景与 DeSouza 等的模拟结论；
13. 用 ICH E9(R1) 四要素定义估计目标，并解释「敏感性分析针对同一 estimand」；
14. 写出 2×3 交叉设计模型 (6.5)、变换 (6.9)、WLS 估计与特殊情形 (6.11)–(6.13)；
15. 用表 6.1 复算 δ、γ、σ_e²，并指出书中示例数字不可复现。

## 先修检查

| 概念 | 在哪讲过 | 一句话回顾 |
|---|---|---|
| ITT 原则 | 第 01、02 讲 | 主要分析包含全部随机化受试者；剔除项目无应答者会破坏随机化 |
| 假设检验与 CI | 第 03 讲 | 填补后的方差不能用完整数据公式；CI 宽度会失真 |
| 非中心 t / 卡方 | 第 03 讲 Appendix | WLS 的 t 检验、列联表的卡方分布 |
| 交叉设计 | 第 02 讲 2.4 | 2×2、2×3 交叉、携带效应、受试者内比较 |
| 随机效应与混合模型 | 第 02 讲 | $r_{ki}\sim N(0,\sigma_a^2)$；受试者内相关 |
| 广义估计方程 | 第 02 讲 2.3 | GEE 用工作相关矩阵；MI-GEE 先多重填补再 GEE |
| 列联表独立性检验 | 第 03 讲 | Pearson $X^2$、自由度 $(a-1)(b-1)$ |
| 估计目标 | 第 01 讲 1.4 | 目标人群、终点、干预效应、汇总度量 |

**术语约定**：**imputation** 译「填补」，**hot deck** 译「热卡」，**unit/item non-respondent** 译「单元/项目无应答者」，**estimand** 译「估计目标」，**sensitivity analysis** 译「敏感性分析」。原书的 $\pi_A,\pi_B,\pi_C$ 分别表示「B 缺失但 A 观测」「A 缺失但 B 观测」「两者都观测」的概率。

## 6.1 引言：缺失机制与两条路线

（印刷 153–156 / PDF 176–179）

临床试验中的缺失多由退出造成：撤回知情同意、自感无效、搬迁、不良事件、程序不适、病情恶化、无关疾病、不依从、使用禁用药物、死亡（DeSouza et al., 2009）。Little 和 Rubin（1987）的三类机制：

- **MCAR**（missing completely at random）：退出与观测数据、缺失数据都独立；
- **MAR**（missing at random）：退出依赖观测数据，但在给定观测数据的条件下与缺失数据独立；
- **MNAR**（missing not at random）：退出依赖缺失数据本身（也可能依赖观测数据）。

**机制不是数据自己贴上的标签**。MAR 与 MNAR 的区别在于「给定观测后，缺失是否还与未观测值有关」；这通常不可检验，只能靠设计、临床知识和敏感性分析论证。

实践中还可把缺失成因分为两类：与研究无直接关系（如迁出本地区）→ 可视为 MCAR；与研究相关（如因不良事件退出）→ 通常不是 MCAR。按观测模式：

- **unit non-respondent**：所有观测都缺失，通常剔除；
- **item non-respondent**：部分观测缺失，**不能剔除**；剔除会违背 ITT，并严重降低效能。

处理 item non-respondent 的两条路线：

1. **基于似然**：对缺失响应积分，得到观测数据的边际似然，再求 MLE；优点是效率高，缺点是积分/计算困难（EM 算法是常用解法）。
2. **填补**：把填补值当作观测值，再跑标准软件；优点是简单，缺点是估计量的方差与完整数据不同，完整数据的方差公式不能直接套用。方差的替代估计有线性化（Taylor 展开）与重抽样（bootstrap/jackknife）两条路线。

**LOCF**（last observation carried forward）是临床试验最常用的简单填补：把受试者最后一次观测值带到终点。作者的态度很明确：**LOCF 缺乏统计论证，不应作为主要分析**；它的效度已被研究者与 FDA 质疑。

## 6.2 缺失数据填补

### 6.2.1 末次观测结转（LOCF）

（印刷 156–159 / PDF 179–182）

考虑 $r$ 个治疗、$s$ 次访视的平行组试验，$y_{ijk}$ 为第 $i$ 组第 $k$ 名受试者第 $j$ 次访视的观测：

$$
y_{ijk}=\mu_{ij}+\varepsilon_{ijk},\qquad
\varepsilon_{ijk}\sim N(0,\sigma^2). \tag{6.1}
$$

若没有缺失，主要比较基于最后一次访视 $j=s$，因为它反映治疗期末的差异。若第 $k$ 名受试者最后一次可评估访视为 $j^*<s$，LOCF 用 $y_{ij^*k}$ 填补 $y_{isk}$，再按普通 ANOVA 分析。LOCF 通常按 ITT 原则使用，ITT 人群包含全部随机化受试者。

#### 6.2.1.1 偏倚-方差权衡

为简化，考虑一个治疗组、两次访视，$n=n_1+n_2$，$n_1$ 名完成，$n_2$ 名只有第 1 次访视。设 $y_{ik}$ 为第 $k$ 名受试者第 $i$ 次访视的响应，$\mu_i=E(y_{ik})$，参数为 $\mu_2$。

完成者估计：

$$
\bar y_c=\frac{1}{n_1}\sum_{k=1}^{n_1}y_{i2k}.
$$

LOCF 估计：

$$
\bar y_{\mathrm{LOCF}}
=\frac{1}{n}\left(\sum_{k=1}^{n_1}y_{i2k}+\sum_{k=n_1+1}^{n}y_{i1k}\right).
$$

可以验证：

- $\bar y_c$：偏倚 0，方差 $\sigma^2/n_1$；
- $\bar y_{\mathrm{LOCF}}$：偏倚 $n_2(\mu_1-\mu_2)/n$，方差 $\sigma^2/n$。

> **原书问题（第 73 条）**：PDF 179 把完成者方差印成 “$\sigma^2=n_1$”，应为 $\sigma^2/n_1$；下一句 LOCF 方差 $\sigma^2/(n_1+n_2)$ 才是对的（即 $\sigma^2/n$）。这是明显的公式排版错误。

**读法**：LOCF 用「更小的方差」换「可能很大的偏倚」。若 $\mu_1\approx\mu_2$（退出发生在治疗末期，早期与末期均值接近），偏倚小，LOCF 的方差优势有意义；若受试者在研究刚开始就退出，$\mu_1$ 与 $\mu_2$ 相差大，偏倚可能压倒方差优势。作者因此建议：LOCF 结果要谨慎解读。

#### 6.2.1.2 假设检验

LOCF 被视为一种纯填补方法，用于检验

$$
H_0:\mu_{1s}=\cdots=\mu_{rs},
$$

其中 $\mu_{ij}$ 如 (6.1)。Shao 和 Zhong（2003）按退出时间把总人群分成 $s$ 个亚群体（完成者视为「在研究结束时退出」的特例），$\mu_{ij}$ 为治疗 $i$ 下第 $j$ 个亚群体的均值，第 $j$ 个亚群体占治疗 $i$ 总人群的 $p_{ij}\times100\%$。ITT 分析的目标假设是

$$
H_0:\mu_1=\cdots=\mu_r,\qquad
\mu_i=\sum_{j=1}^{s}p_{ij}\mu_{ij}. \tag{6.2}
$$

Shao–Zhong 的三条性质：

1. $r=2$ 时，LOCF 在 $H_0$ 下的渐近水平 $\le\alpha$ **当且仅当**
$$
\lim\left(\frac{n_2\tau_1^2}{n}+\frac{n_1\tau_2^2}{n}\right)
\le
\lim\left(\frac{n_1\tau_1^2}{n}+\frac{n_2\tau_2^2}{n}\right),
$$
其中 $\tau_i^2=\sum_{j=1}^{s}p_{ij}(\mu_{ij}-\mu_i)^2$。若 $\lim(n_1/n)=n_2/n$ 或 $\tau_1^2=\tau_2^2$，LOCF 的渐近水平为 $\alpha$。$n_1=n_2$ 在实践中很常见，因此这种情形下 LOCF 仍有效。
2. $r=2$、$\tau_1^2\ne\tau_2^2$、$n_1\ne n_2$ 时，LOCF 的渐近水平小于 $\alpha$，若
$$
(n_2-n_1)\tau_1^2<(n_2-n_1)\tau_2^2; \tag{6.3}
$$
不等号反向则大于 $\alpha$。
3. $r\ge3$ 时，除 $\tau_1^2=\cdots=\tau_r^2=0$ 等特殊情形外，LOCF 的渐近水平一般不是 $\alpha$。

由于 $r\ge3$ 时 LOCF 通常无法给出渐近水平 $\alpha$ 的检验，Shao–Zhong 提出基于**事后分层**（post-stratification）的检验：当

$$
T=\sum_{i=1}^{r}\frac{1}{\hat V_i}
\left(\bar y_{i\cdot\cdot}
-\frac{\sum_{i=1}^{r}\bar y_{i\cdot\cdot}/\hat V_i}
{\sum_{i=1}^{r}1/\hat V_i}\right)^2
>\chi^2_{1-\alpha,r-1}
$$

时拒绝 $H_0$，其中

$$
\hat V_i=\frac{1}{n_i(n_i-1)}
\sum_{j=1}^{s}\sum_{k=1}^{n_{ij}}
(y_{ijk}-\bar y_{i\cdot\cdot})^2.
$$

在模型 (6.1) 与 $H_0$ (6.2) 下，该程序有精确的 I 类错误 $\alpha$。

> **原书问题（第 74 条）**：PDF 181 说「在模型 (6.1) 与式 (6.3) 的原假设下」，应为式 (6.2)；式 (6.3) 是性质 2 的不等式，不是原假设。

### 6.2.2 均值/中位数填补

（印刷 158–159 / PDF 181–182）

设 $x_i$ 为第 $i$ 个受试者的有序响应，$i=1,\ldots,n$，参数 $\mu=E(x_i)$；前 $n_1<n$ 个观测，其余缺失。

- **中位数填补**：用观测响应的中位数填补。优点是填补值仍在原始样本空间内；缺点是目标参数是总体均值，中位数填补可能有偏。
- **均值填补**：用观测均值 $\frac{1}{n_1}\sum_{i=1}^{n_1}x_i$ 填补。缺点是填补值可能落在样本空间外；但填补后样本均值是总体均值的相合估计，方差可用 Rao–Shao（1987）的 jackknife 估计。

若每名受试者有多条有序响应，常把总分作为主要疗效参数，在各治疗组内对每条响应分别做均值/中位数填补。

### 6.2.3 回归填补

（印刷 159 / PDF 182）

有协变量时，回归填补假定响应与协变量之间线性：

$$
y_{ijk}=\mu_i+\beta_i x_{ij}+\varepsilon_{ijk}, \tag{6.4}
$$

其中 $x_{ij}$ 是第 $i$ 组第 $k$ 名受试者的协变量（人口学变量、基线特征等）。用完整数据估计 $\hat\mu_i,\hat\beta_i$；若 $y_{ijk}$ 缺失，用预测均值

$$
y_{ijk}^*=\hat\mu_i+\hat\beta_i x_{ij}
$$

填补，再把填补值当作真实响应跑 ANOVA。**注意**：预测均值填补通常低估变异（因为填补值没有加残差），后续方差要用专门方法校正。

### 6.2.4 教学图：LOCF 的偏倚-方差权衡

图 6.1 把 6.2.1.1 的公式画成 RMSE 曲线：横轴是退出比例 $p=n_2/n$，纵轴是 RMSE；LOCF 的 RMSE 含偏倚 $p\Delta$（$\Delta=\mu_2-\mu_1$）与方差 $1/n$，完成者的 RMSE 只含方差 $1/[n(1-p)]$。拖动 $\Delta$、$n$、$p$，可以看到两条曲线交叉：**LOCF 不是永远更差，也不是永远更好；它取决于退出比例与退出早晚。** 这是教学图，不是原书图片的复制。

```html
<div class="viz" data-viz id="viz-06-locf">
  <div class="viz-head">
    <p class="viz-title">图 6.1　LOCF 的偏倚-方差权衡（据 6.2.1.1 重绘）</p>
    <p class="viz-sub">横轴为退出比例 p=n₂/n；纵轴为 RMSE。LOCF 的 RMSE=√[(pΔ)²+1/n]；完成者的 RMSE=√[1/(n(1−p))]。默认 Δ=.50、p=.35 时完成者更优；把 Δ 降到 .10 附近可看到 LOCF 反超。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v6l-d">Δ=μ₂−μ₁</label>
        <input type="range" id="v6l-d" min="0.10" max="1.00" step="0.01" value="0.50">
        <span class="ctl-val" id="v6l-d-val">0.50</span>
      </div>
      <div class="ctl">
        <label for="v6l-n">总样本量 n</label>
        <select id="v6l-n">
          <option value="50">50</option>
          <option value="100" selected>100</option>
          <option value="200">200</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v6l-p">退出比例 p</label>
        <input type="range" id="v6l-p" min="0.05" max="0.55" step="0.01" value="0.35">
        <span class="ctl-val" id="v6l-p-val">0.35</span>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v6l-fig" class="chart-scroll"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>LOCF</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>完成者</span>
    </div>
    <div class="viz-readout prose" id="v6l-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v6l-fig");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var dIn = document.getElementById("v6l-d");
    var nIn = document.getElementById("v6l-n");
    var pIn = document.getElementById("v6l-p");
    var dVal = document.getElementById("v6l-d-val");
    var pVal = document.getElementById("v6l-p-val");
    var read = document.getElementById("v6l-readout");

    function rmseL(p, D, n) { return Math.sqrt(Math.pow(p * D, 2) + 1 / n); }
    function rmseC(p, n) { return Math.sqrt(1 / (n * (1 - p))); }

    function draw() {
      var D = +dIn.value, n = +nIn.value, p = +pIn.value;
      dVal.textContent = D.toFixed(2);
      pVal.textContent = p.toFixed(2);
      var chart = new P.Chart(host, {
        height: 310,
        margin: { top: 30, right: 28, bottom: 54, left: 66 },
        xDomain: [0, 0.6], yDomain: [0, 0.75],
        xTicks: 6, yTicks: 6,
        xFormat: function (v) { return (100 * v).toFixed(0) + "%"; },
        yFormat: function (v) { return v.toFixed(2); },
        xLabel: "退出比例 p", yLabel: "RMSE"
      });
      chart.setScales().axes();

      var xs = [], locf = [], comp = [];
      for (var k = 1; k <= 59; k++) {
        var q = k / 100;
        xs.push(q);
        locf.push([q, rmseL(q, D, n)]);
        comp.push([q, rmseC(q, n)]);
      }
      chart.line(locf, { color: "var(--series-1)", width: 2.2 });
      chart.line(comp, { color: "var(--series-2)", width: 2.2, dash: "7 5" });
      chart.vline(p, { color: "var(--line-strong)", dash: "4 4" });
      chart.dots([[p, rmseL(p, D, n)], [p, rmseC(p, n)]], { color: "var(--ink)", r: 4.5 });

      var l = rmseL(p, D, n), c = rmseC(p, n);
      var better = l < c ? "LOCF" : (c < l ? "完成者" : "两者相同");
      read.innerHTML =
        "<span class='k'>LOCF</span>偏倚 <b>" + (p * D).toFixed(2) +
        "</b>，RMSE <b>" + l.toFixed(3) + "</b>；" +
        "<span class='k'>完成者</span>RMSE <b>" + c.toFixed(3) + "</b>。" +
        "当前更小的是 <b>" + better + "</b>。" +
        "<br><span class='k'>读法</span>p 很小时 LOCF 的偏倚小、方差也小；p 增大后完成者样本减少，RMSE 上升，但 LOCF 的偏倚以 pΔ 增长。把 p 拖到 0.4 以上、Δ 拖到 0.5 以上，通常完成者反而更稳。";
    }

    dIn.addEventListener("input", draw);
    nIn.addEventListener("change", draw);
    pIn.addEventListener("input", draw);
    document.getElementById("viz-06-locf").__redraw = draw;
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

## 6.3 列联表的边际/条件填补

（印刷 159–162 / PDF 182–185）

观察性研究常用双向列联表汇总二维分类变量 $(A,B)$，$A\in\{1,\ldots,a\}$，$B\in\{1,\ldots,b\}$。每层内，抽中的单元独立地以概率 $\pi_A$ 出现「B 缺失、A 观测」，$\pi_B$ 出现「A 缺失、B 观测」，$\pi_C$ 出现「A、B 都观测」；A、B 都缺失的单元是 unit non-respondent，剔除。无妨设 $\pi_A+\pi_B+\pi_C=1$。

对列联表填补，**填补值必须留在原样本空间内**；否则会产生无实际意义的新类别。Shao 和 Wang（2002）研究两种热卡填补：

- **边际（无条件）随机热卡**：对 B 缺失、A=i 的单元，从**所有 B 观测**的单元中随机选一个，用其 B 值填补；
- **条件随机热卡**：对 B 缺失、A=i 的单元，从**所有 B 观测且 A=i** 的单元中随机选一个，用其 B 值填补。

所有无应答单元独立填补。填补后按普通列联表公式估计 $p_{ij}=P(A=i,B=j)$，记为 $\hat p^I$。

**直觉**：边际热卡能保住边际 $p_{i\cdot}$、$p_{\cdot j}$，但保不住联合 $p_{ij}$；条件热卡能保住联合。Shao–Wang 证明：条件热卡下 $\hat p^I$ 相合、渐近无偏、渐近正态。

### 6.3.1 条件热卡的渐近分布

**Theorem 6.1**（$\pi_C>0$）：在条件热卡填补下，

$$
\sqrt n(\hat p^I-p)\to_d N(0,\,MPM'+(1-\pi_C)P), \tag{T6.1}
$$

其中 $P=\operatorname{diag}\{p\}-pp'$，

$$
M=\frac{1}{\sqrt{\pi_C}}
\left(I_{ab}-\pi_A\operatorname{diag}\{p_{B|A}\}I_a\otimes U_b
-\pi_B\operatorname{diag}\{p_{A|B}\}U_a\otimes I_b\right),
$$

$p_{A|B}$、$p_{B|A}$ 为按条件概率排列的向量，$I_a$ 为 $a$ 维单位阵，$U_b$ 为 $b$ 维全 1 方阵（原书此处 $a\_b$ 的记号有排版问题），$\otimes$ 为 Kronecker 积。

> **原书问题（第 75 条）**：PDF 184 的 $U_b$ 说明写成 “$a\_b$-dimensional square matrix”，把 $a$ 与 $b$ 拼在一起；按上下文应为 $b$ 维（或 $ab$ 维，视 Kronecker 位置而定）。这是记号排版问题，不影响定理结构。

### 6.3.2 拟合优度检验

$H_0:p=p_0$ 下，Wald 型检验：

$$
X_W^2=n(\hat p^*-p_0^*)'\hat\Sigma^{*-1}(\hat p^*-p_0^*)
\to_d\chi^2_{ab-1},
$$

其中 $\hat p^*$（$p_0^*$）是删去最后一个分量；$\hat\Sigma^*$ 是 $\hat p^*$ 的渐近协方差估计（由 $\hat\Sigma$ 删去最后一行/列）。由于 $\hat\Sigma^{*-1}$ 计算复杂，Shao–Wang 用 Rao–Scott（1987）的一阶矩匹配给出简单修正：

$$
X_G^2=n\sum_{j=1}^{b}\sum_{i=1}^{a}
\frac{(\hat p_{ij}^I-p_{ij})^2}{p_{ij}},
$$

条件填补下其渐近期望为

$$
D=\frac{1}{\pi_C}\left(ab+\pi_A^2a+\pi_B^2b-2\pi_Aa-2\pi_Bb+2\pi_A\pi_B+2\pi_A\pi_B\delta\right)
-\pi_Cab+(ab-1).
$$

令 $\lambda=D/(ab-1)$，则 $X_G^2/\lambda$ 的渐近期望为 $ab-1$，可与普通卡方统计量一样使用。

> **原书问题（第 82 条）**：$D$ 中的 $\delta$ 未定义。按字面无法复算 $\lambda$；若把 $\delta$ 强行理解成「两分类变量的关联/相关系数」，$D$ 又缺一个明确出处。读者只能用 $D$ 的结构判断「条件填补下 $X_G^2$ 被放大」，不应把它当可复算公式。但这不是渐近精确检验，只是近似；Shao–Wang 的模拟显示中等样本量下表现尚可。

> **原书问题（第 76 条）**：$X_G^2$ 的分母写成 $p_{ij}$，在复合原假设下应为 $p_{0,ij}$（或 $\hat p_{ij}$ 的零假设值）。若用观测 $p_{ij}$，统计量在 $p$ 偏离 $p_0$ 时不再是拟合优度统计量。这是表述不严，不是致命错误。

### 6.3.3 教学图：边际 vs 条件热卡

图 6.2 用 2×2 表把「边际保边际、条件保联合」画出来：真实四格概率由 $p_{11}$ 与边际 .5 决定；边际热卡的期望为 $\pi_Cp_{ij}+(1-\pi_C)p_{i\cdot}p_{\cdot j}$，条件热卡的期望为 $p_{ij}$。拖动 $p_{11}$ 与「两者都观测」的比例 $\pi_C$，可以看到边际填补把联合分布拉向独立，条件填补仍落在真实格子上。**这是教学图，不是原书图片的复制。**

```html
<div class="viz" data-viz id="viz-06-hotdeck">
  <div class="viz-head">
    <p class="viz-title">图 6.2　边际 vs 条件热卡：谁保住了联合分布（据 6.3 重绘）</p>
    <p class="viz-sub">2×2 表，边际均为 0.5；p₁₁ 由滑块决定。条形为真实概率与边际热卡的期望；圆点为条件热卡的期望（等于真实值）。π_C 越低，边际填补把格子拉向 0.25 越明显。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v6h-p11">p₁₁</label>
        <input type="range" id="v6h-p11" min="0.05" max="0.45" step="0.01" value="0.35">
        <span class="ctl-val" id="v6h-p11-val">0.35</span>
      </div>
      <div class="ctl">
        <label for="v6h-pc">π_C（两者都观测）</label>
        <input type="range" id="v6h-pc" min="0.40" max="0.90" step="0.01" value="0.60">
        <span class="ctl-val" id="v6h-pc-val">0.60</span>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v6h-fig" class="chart-scroll"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>真实 p</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>边际热卡期望</span>
      <span class="item"><span class="swatch dot" style="background:var(--series-2)"></span>条件热卡期望</span>
    </div>
    <div class="viz-readout prose" id="v6h-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v6h-fig");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var pIn = document.getElementById("v6h-p11");
    var cIn = document.getElementById("v6h-pc");
    var pVal = document.getElementById("v6h-p11-val");
    var cVal = document.getElementById("v6h-pc-val");
    var read = document.getElementById("v6h-readout");

    function draw() {
      var q = +pIn.value, piC = +cIn.value;
      pVal.textContent = q.toFixed(2);
      cVal.textContent = piC.toFixed(2);
      var piA = (1 - piC) / 2, piB = (1 - piC) / 2;
      var truth = [q, 0.5 - q, 0.5 - q, q];
      var marg = truth.map(function (v) { return piC * v + (piA + piB) * 0.25; });
      var cond = truth.slice();

      var chart = new P.Chart(host, {
        height: 300,
        margin: { top: 30, right: 24, bottom: 58, left: 62 },
        xDomain: [-0.5, 3.5], yDomain: [0, 0.5],
        xTicks: 4, xTickValues: [0, 1, 2, 3],
        yTicks: 5,
        xFormat: function (v) { return ["p₁₁", "p₁₂", "p₂₁", "p₂₂"][v] || ""; },
        yFormat: function (v) { return v.toFixed(2); },
        yLabel: "格子概率"
      });
      chart.setScales().axes();

      truth.forEach(function (v, i) {
        chart.rect(i - 0.30, 0, 0.26, v, { color: "var(--series-1)", opacity: 0.55, radius: 2 });
        chart.rect(i - 0.02, 0, 0.26, marg[i], { color: "var(--series-4)", opacity: 0.55, radius: 2 });
        chart.dots([[i + 0.20, cond[i]]], { color: "var(--series-2)", r: 4.5, ring: false });
        chart.text(chart.x(i - 0.17), chart.y(v) - 6, v.toFixed(2), {
          anchor: "middle", size: 9.5, color: "var(--ink-2)"
        });
        chart.text(chart.x(i + 0.11), chart.y(marg[i]) - 6, marg[i].toFixed(2), {
          anchor: "middle", size: 9.5, color: "var(--series-4)"
        });
      });

      var maxdev = Math.max.apply(null, marg.map(function (v, i) { return Math.abs(v - truth[i]); }));
      read.innerHTML =
        "<span class='k'>π_C</span><b>" + piC.toFixed(2) + "</b>；" +
        "<span class='k'>π_A=π_B</span><b>" + piA.toFixed(2) + "</b>。" +
        "真实 p₁₁=<b>" + truth[0].toFixed(2) + "</b>；边际热卡 p₁₁=<b>" + marg[0].toFixed(2) + "</b>；" +
        "条件热卡 p₁₁=<b>" + cond[0].toFixed(2) + "</b>。" +
        "边际期望的最大偏差 <b>" + maxdev.toFixed(3) + "</b>。" +
        "<br><span class='k'>读法</span>边际热卡保持每行/每列的和，却把联合分布拉向 p(i·)×p(·j)（本例为 0.25）；条件热卡在 MAR 下相合。π_C 越低，边际填补的联合偏差越大。";
    }

    pIn.addEventListener("input", draw);
    cIn.addEventListener("input", draw);
    document.getElementById("viz-06-hotdeck").__redraw = draw;
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

**读图提示**：把 π_C 从 .90 拖到 .40，边际填补的条形明显向 .25 收缩；条件热卡的点仍在真实值上。这不是说条件热卡「总是正确」——它依赖 MAR 与「层内同分布」；若缺失机制是 MNAR，两类热卡都可能偏。

## 6.4 独立性检验

（印刷 162–164 / PDF 185–187）

无缺失时，$A$ 与 $B$ 的独立性检验用

$$
X^2=n\sum_{j=1}^{b}\sum_{i=1}^{a}
\frac{(\hat p_{ij}-\hat p_{i\cdot}\hat p_{\cdot j})^2}
{\hat p_{i\cdot}\hat p_{\cdot j}}
\to_d\chi^2_{(a-1)(b-1)}.
$$

在 $H_0$（独立）下：

- 条件热卡：$X^2\to_d(\pi_C^{-1}+1-\pi_C)\chi^2_{(a-1)(b-1)}$；
- 边际热卡：$X_{MI}^2\to_d\chi^2_{(a-1)(b-1)}$。

**读法**：条件填补把卡方统计量放大了约 $1/\pi_C+1-\pi_C$ 倍；若直接查普通卡方表，会严重高估显著性。边际填补的零分布仍为普通卡方，但它对联合分布的估计不相合——**检验水平对了，估计目标错了**。

### 6.4.1 分层简单随机抽样

层数较少、层内样本量大时（如多中心流行病学研究），在各层内填补。设第 $h$ 层样本量 $n_h$，总样本 $n=\sum n_h$，整体格子概率 $p=\sum w_hp_h$。条件填补估计 $\hat p^I=\sum w_h\hat p_h^I$；若 $n_h/n\to p_h$，则

$$
\sqrt n(\hat p^I-p)\to_dN(0,\Sigma),\qquad
\Sigma=\sum_{h=1}^{H}\frac{w_h^2}{p_h}\Sigma_h,
$$

$\Sigma_h$ 为 Theorem 6.1 的 $\Sigma$ 限制在第 $h$ 层。

### 6.4.2 层数很多

层数 $H$ 很大、层内样本很小（如按家庭调查）时，层内填补不可行（可能没有完成者）。Shao–Wang 提出**跨层填补**，假定各层的 $(\pi_{h,A},\pi_{h,B},\pi_{h,C})$ 相同。对观测 $B=j$、$A$ 缺失的单元，按

$$
p_{ij\mid B,k}
=\frac{\sum_h w_hn_{h,ij}^C/n_h}
{\sum_h w_hn_{h,\cdot j}^C/n_h}
$$

以 $i$ 填补；对观测 $A=i$、$B$ 缺失的单元，按

$$
p_{ij\mid A,k}
=\frac{\sum_h w_hn_{h,ij}^C/n_h}
{\sum_h w_hn_{h,i\cdot}^C/n_h}
$$

以 $j$ 填补。**Theorem 6.2**：在层内概率相同、$H\to\infty$、$n_h\le c_1$、$c_2\le Hw_h\le c_3$、$p_{h,ij}\ge c_4$ 下，

$$
\sqrt n(\hat p^I-p)\to_dN(0,\Sigma),
$$

$\Sigma$ 为 $n(\sum_h w_h^2\Sigma_h/n_h+\Sigma_A+\Sigma_B)$ 的极限。

## 6.5 近期进展

（印刷 164–176 / PDF 187–199）

### 6.5.1 其他方法

除前述方法外，常用：

- **MMRM**（mixed-effects model for repeated measures）：在 MAR 下利用全部观测，对纵向正态连续数据常给出最小偏倚；
- **GEE**（加权/非加权）：总体平均模型，对相关矩阵误设稳健；
- **MI-GEE**：先多重填补，再 GEE；
- **CC-ANCOVA**：完整病例协方差分析。

DeSouza et al.（2009）的大规模 Monte Carlo 结论：MAR 退出、小到中等样本、纵向正态连续数据，**MMRM 最优**；非正态数据，**MI-GEE** 优于加权 GEE。

其他近期工作：

- Kong et al.（2009）：时间饱和治疗效应模型 + 信息性退出（只通过随机系数依赖未观测结局）的分组纠偏；
- Zhang 和 Paik（2009）：成对条件技术的无偏估计方程，处理良性不可忽略缺失的 GLMM；
- Moore 和 van der Laan（2009）：targeted maximum likelihood，利用协变量，删失无信息时不需超出 log-rank 的假定；
- Shardell 和 El-Kamary（2009）：粗化数据框架下的敏感性分析，允许偏离 coarsening at random；
- Alosh（2009）：计数数据的转移模型；
- Rothmann et al.（2009）：FDA 抗癌生物制品申请中失访对 ITT 疗效终点的影响；
- Yan et al.（2009）：医疗器械试验的 tipping-point 分析；
- Wang et al.（2009）：结局/辅助依赖抽样下的半参数经验似然；
- Nie et al.（2009）：检测限删失实验室数据的边际 vs 方差分量混合模型。

### 6.5.2 估计目标（estimand）

estimand 是「统计分析要估计的参数」，与 estimator（估计量）、estimate（估计值）区分。ICH E9(R1) 用四个要素定义 estimand：

1. **目标人群**（target population）；
2. **感兴趣的结局**（outcome）；
3. **随机化后事件如何反映在研究问题中**（treatment policy、hypothetical、composite、while-on-treatment 等策略）；
4. **终点的汇总度量**（summary measure）。

缺失数据本身不直接定义 estimand；estimand 先回答「我们要估计什么」，缺失机制与估计量再回答「怎么估」。所有敏感性分析应针对**同一个主要 estimand**，只变动作假设；若敏感性分析换了 estimand，就不是敏感性分析，而是另一个问题。

> **教学评注**：原书 6.5.2 说 estimand「通常不含关于缺失数据的具体假定」；这句话要配合 ICH E9(R1) 读。estimand 的 intercurrent event 策略（如 treatment policy vs hypothetical）本身就会改变缺失值的含义；不能把「estimand 与缺失无关」理解成「缺失机制不重要」。

### 6.5.3 不完全数据结构下的统计方法

#### 6.5.3.1 引言

作者的核心主张：**缺失数据下应基于不完全数据的概率结构直接推断，而不是先填补再套完整数据方法。** 以 2×3 交叉设计为例（Chow and Shao, 1997）。

标准 2×2 交叉：序列 1 为 A→B，序列 2 为 B→A。模型：

$$
y_{kij}=\mu+p_j+q_k+t_{g(k,j)}+c_{h(k,j)}+r_{ki}+e_{kij}, \tag{6.5}
$$

其中 $\mu$ 总均值；$p_j$ 周期固定效应（$p_1+p_2=0$）；$q_k$ 序列固定效应（$q_1+q_2=0$）；$t_{g(k,j)}$ 治疗固定效应（$g(k,j)=A$ 若 $k=j$，否则 B；$t_A+t_B=0$）；$c_{h(k,j)}$ 携带效应（$c_{h(1,1)}=c_{h(2,1)}=0$，$h(1,2)=A,h(2,2)=B$，$c_A+c_B=0$）；$r_{ki}$ 随机个体效应；$e_{kij}$ 测量误差。

2×2 有五个独立固定参数 $\mu,p_1,q_1,t_A,c_A$，一般不能全部无偏估计；若有足够洗脱期，可令 $c_A=c_B=0$，用四个样本均值 $\bar y_{kj}$ 的线性组合估计 $\mu,p_1,q_1,t_A$。由于携带效应存在时 2×2 无法无偏估计治疗与携带效应，推荐**重复交叉设计**；最简单的是 2×3：序列 1 为 A,B,B，序列 2 为 B,A,A。此时 $j=1,2,3$，$p_1+p_2+p_3=0$，$g(k,j)=A$ 当 $k=j$ 或 $(k,j)=(2,3)$，否则 $g(k,j)=B$；$c_{h(k,1)}=0$，$h(1,2)=h(2,3)=A$，$h(2,2)=h(1,3)=B$。2×3 有六个独立固定参数，可用 $\bar y_{kj}$（$j=1,2,3$，$k=1,2$）的线性组合无偏估计。

#### 6.5.3.2 不完整 2×3 的 WLS

设第 $k$ 序列前 $m_{k1}$ 名受试者三期齐全，接下来 $m_{k2}-m_{k1}$ 名有第 1、2 期，接下来 $m_{k3}-m_{k2}$ 名有第 2、3 期，最后 $n_k-m_{k3}$ 名有第 1、3 期；$0\le m_{k1}\le m_{k2}\le m_{k3}\le n_k$。只有一期的受试者剔除。样本量 $m_{kl}$ 可能随机，缺失可能依赖 $y$；但假定缺失与测量误差 $e_{kij}$ 独立（只与随机个体效应 $r_{ki}$ 有关）。

将模型写成

$$
y=X\beta+Zr+e,
$$

取 $HZ=0$ 的线性变换，则

$$
Hy=HX\beta+He. \tag{6.9}
$$

在 $HZ=0$ 下，随机个体效应被消掉；在 $e$ 正态且与缺失指示独立时，$Hy$ 的条件分布仍正态。对 2×3，主要参数是治疗效应 $\delta=t_A-t_B$ 与携带效应 $\gamma=c_A-c_B$。取受试者内差：

- $d_{1i1}=y_{1i1}-y_{1i2}=p_1-p_2+t_A-t_B-c_A+e_{1i1}-e_{1i2}$；
- $d_{1i2}=y_{1i2}-y_{1i3}=p_2-p_3+c_A-c_B+e_{1i2}-e_{1i3}$；
- $d_{1i3}=y_{1i1}-y_{1i3}=p_1-p_3+t_A-t_B-c_B+e_{1i1}-e_{1i3}$；
- 序列 2 类似，符号按治疗顺序调整。

> **原书问题（第 77 条）**：PDF 193 的 $d_{1i3}$ 印成 `p1 = p3`，应为 `p1 − p3`；这是 OCR/排版层面的等号误植。

令 $d$ 为这些差的向量，则

$$
d\sim N(W\theta,\sigma_e^2G), \tag{6.10}
$$

其中 $\theta=(p_1-p_2,p_2-p_3,\delta,\gamma)'$，$W$ 由各缺失模式的行拼成，$G$ 为对角块矩阵（完整受试者的两块为 $[[2,-1],[-1,2]]$，只有两期者为 $2I$）。$\theta$ 的 MLE 即加权最小二乘：

$$
\hat\theta_H=(W'G^{-1}W)^{-1}W'G^{-1}d,
$$

协方差估计为 $\hat\sigma_e^2(W'G^{-1}W)^{-1}$，其中

$$
\hat\sigma_e^2
=\frac{d'[G^{-1}-G^{-1}W(W'G^{-1}W)^{-1}W'G^{-1}]d}
{n_1+m_{11}+n_2+m_{21}-4}.
$$

对固定向量 $l$，$l'\hat\theta_H$ 的精确 t 区间基于

$$
\frac{l'\hat\theta_H-l'\theta}
{\hat\sigma_e\sqrt{l'(W'G^{-1}W)^{-1}l}}
\sim t_{n_1+m_{11}+n_2+m_{21}-4}.
$$

#### 6.5.3.3 特殊情形

前两期无缺失：$1\le m_{k1}\le m_{k2}=m_{k3}=n_k$。令 $m_k=m_{k1}$，

$$
\bar d_{kj}=\frac{1}{n_k}\sum_{i=1}^{n_k}d_{kij},\qquad
\tilde d_{kj}=\frac{1}{m_k}\sum_{i=1}^{m_k}d_{kij}.
$$

则

$$
\hat\theta_H=\frac12
\begin{bmatrix}
\bar d_{11}+\bar d_{21}\\
-\frac12\bar d_{11}+\frac12\tilde d_{11}+\tilde d_{12}
-\frac12\bar d_{21}+\frac12\tilde d_{21}+\tilde d_{22}\\
\frac34\bar d_{11}+\frac14\tilde d_{11}+\frac12\tilde d_{12}
-\frac34\bar d_{21}-\frac14\tilde d_{21}-\frac12\tilde d_{22}\\
-\frac12\bar d_{11}+\frac12\tilde d_{11}+\tilde d_{12}
+\frac12\bar d_{21}-\frac12\tilde d_{21}-\tilde d_{22}
\end{bmatrix}, \tag{6.11}
$$

$$
\hat\sigma_e^2=
\frac{\sum_{k=1}^{2}\left[
\frac23\sum_{i=1}^{m_k}(d_{ki1}^2+d_{ki2}^2+d_{ki1}d_{ki2})
+\frac12\sum_{i=m_k+1}^{n_k}d_{ki1}^2
-\frac{n_k}{2}\bar d_{k1}^2
-\frac{m_k}{6}(\tilde d_{k1}+2\tilde d_{k2})^2
\right]}
{n_1+m_1+n_2+m_2-4}. \tag{6.12}
$$

$(W'G^{-1}W)^{-1}$ 的上三角部分为

$$
\begin{bmatrix}
\frac12(\frac1{n_1}+\frac1{n_2}) & -\frac14(\frac1{n_1}+\frac1{n_2}) & \frac38(\frac1{n_1}-\frac1{n_2}) & -\frac14(\frac1{n_1}-\frac1{n_2})\\
& \frac18(\frac1{n_1}+\frac1{n_2}+\frac3{m_1}+\frac3{m_2}) & -\frac3{16}(\frac1{n_1}-\frac1{n_2}-\frac1{m_1}+\frac1{m_2}) & \frac18(\frac1{n_1}-\frac1{n_2}+\frac3{m_1}-\frac3{m_2})\\
& & \frac3{32}(\frac3{n_1}+\frac3{n_2}+\frac1{m_1}+\frac1{m_2}) & -\frac3{16}(\frac1{n_1}+\frac1{n_2}-\frac1{m_1}-\frac1{m_2})\\
& & & \frac18(\frac1{n_1}+\frac1{n_2}+\frac3{m_1}+\frac3{m_2})
\end{bmatrix}.
$$

若 $m_k=n_k$（三期全齐），$\bar d=\tilde d$，(6.11) 退化为

$$
\hat\theta_H=\frac12
\begin{bmatrix}
\bar d_{11}+\bar d_{21}\\
\bar d_{12}+\bar d_{22}\\
\bar d_{11}+\frac12\bar d_{12}-\bar d_{21}-\frac12\bar d_{22}\\
\bar d_{12}-\bar d_{22}
\end{bmatrix}, \tag{6.13}
$$

且 $\hat\theta_H=\hat\theta_{LS}=B\hat\beta_{LS}$，其中

$$
B=\begin{bmatrix}
0&1&-1&0&0&0\\
0&1&2&0&0&0\\
0&0&0&0&2&0\\
0&0&0&0&0&2
\end{bmatrix}.
$$

**两个要点**：(i) 无缺失时方法退化为 LS；(ii) LS 估计不依赖随机个体效应，因此其性质不依赖 $r_{ki}$ 的正态性。

#### 6.5.3.4 表 6.1 的示例

一项 2×3 交叉试验比较两种治疗（晚黄体期心境不良障碍/经前期综合征），疗效终点为 13 个症状的总分。表 6.1 为 68 名受试者的抑郁评分；前两期无缺失，$n_1=32,n_2=36,m_1=24,m_2=18$。

书称：$\hat\delta_H=-3.65$，$\hat\gamma_H=-1.94$，$\hat\sigma_e^2=60.62$，$\delta$ 的 95% CI $(-6.13,-1.18)$，$\gamma$ 的 95% CI $(-5.17,1.29)$，$\delta=0$ 的 p=.004，$\gamma=0$ 的 p=.234。

**逐格转录后的复算**（R 输出第 3 节）：用 (6.11)/(6.12) 与全 WLS 独立核对，得到

- $\hat\delta_H=-3.446$（不是 −3.65）；
- $\hat\gamma_H=-1.527$（不是 −1.94）；
- $\hat\sigma_e^2=59.44$（不是 60.62）；
- $\delta$ 的 95% CI $(-5.897,-0.995)$，p=.0063；
- $\gamma$ 的 95% CI $(-4.727,1.673)$，p=.3463。

公式 (6.11) 与 WLS 完全一致（$\sigma_e^2$ 差 0），所以差异不来自矩阵实现，而来自书中的数值/数据。CI 宽度接近（δ 约 4.9、γ 约 6.4），中心偏移约 0.2/0.4。

> **原书问题（第 78 条）**：表 6.1 + (6.11)/(6.12) 不能复现书中的 −3.65/−1.94/60.62 及 CI/p。可能是个别数据格转录差异或算术错误；本讲按表 6.1 逐格复算并明确标注。

**2×2 比较**：作者从完成三期者中丢弃第 3 期，按 2×2 分析，书称 $\hat\delta=-2.38$，95% CI $(-5.30,0.53)$，p=.108。复算：

- 用全部 68 名受试者的前两期（2×2 标准方法）：$\hat\delta=-2.682$，95% CI $(-8.546,3.181)$，p=.364；
- 只用完成者（24+18）：$\hat\delta=-3.583$，CI 更宽。

书中的 −2.38 与两种算法都不符（R 输出第 4 节）。

> **原书问题（第 79 条）**：书称两序列退出率「75% 与 50%」；表 6.1 实际是 seq1 32→24（25%）、seq2 36→18（50%）。75% 与 50% 与表不符。
>
> **原书问题（第 80 条）**：2×2 比较的 −2.38/CI/p 无法由表 6.1 复现；书未说明用的是全部 68 例还是完成者，也未给方差公式。

### 6.5.4 教学图：2×3 用了哪些差

图 6.3 把 6.5.3 的「受试者内差」画出来：序列 1 为 A→B→B，序列 2 为 B→A→A；完成三期的受试者贡献 $d_1=y_1-y_2$ 与 $d_2=y_2-y_3$，只有前两期的受试者只贡献 $d_1$。切换到 2×2，第三期被丢弃，$d_2$ 消失，携带效应 $\gamma$ 不可估。**这是教学图，不是原书图片的复制。**

```html
<div class="viz" data-viz id="viz-06-crossover">
  <div class="viz-head">
    <p class="viz-title">图 6.3　2×3 不完整交叉设计：用了哪些受试者内差（据 6.5.3 重绘）</p>
    <p class="viz-sub">上方两行为序列 1（A→B→B），下方两行为序列 2（B→A→A）。实心点=观测，×=第 3 期缺失。d₁ 用第 1、2 期之差，d₂ 用第 2、3 期之差；2×2 模式丢弃第 3 期后只剩 d₁。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v6c-mode">分析模式</label>
        <select id="v6c-mode">
          <option value="3">2×3（保留第 3 期）</option>
          <option value="2">2×2（丢弃第 3 期）</option>
        </select>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v6c-fig" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v6c-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v6c-fig");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var modeIn = document.getElementById("v6c-mode");
    var read = document.getElementById("v6c-readout");

    function draw() {
      var mode = +modeIn.value;
      var rows = [
        { y: 3.45, label: "序列 1 完成 3 期 (m₁=24)", seq: 1, trt: ["A", "B", "B"], complete: true },
        { y: 2.65, label: "序列 1 缺第 3 期 (8)", seq: 1, trt: ["A", "B", "×"], complete: false },
        { y: 1.80, label: "序列 2 完成 3 期 (m₂=18)", seq: 2, trt: ["B", "A", "A"], complete: true },
        { y: 1.00, label: "序列 2 缺第 3 期 (18)", seq: 2, trt: ["B", "A", "×"], complete: false }
      ];

      var chart = new P.Chart(host, {
        height: 330,
        margin: { top: 34, right: 30, bottom: 52, left: 170 },
        xDomain: [0.5, mode === 3 ? 3.5 : 2.5], yDomain: [0.6, 3.9],
        xTicks: 3, xTickValues: [1, 2, 3].slice(0, mode === 3 ? 3 : 2),
        yTickValues: [],
        xFormat: function (v) { return "周期 " + v; },
        yFormat: function () { return ""; }
      });
      chart.setScales().axes();

      rows.forEach(function (r) {
        var color = r.seq === 1 ? "var(--series-1)" : "var(--series-2)";
        var xmax = mode === 3 ? 3 : 2;
        chart.line([[1, r.y], [xmax, r.y]], { color: color, width: 2, opacity: 0.8 });
        for (var j = 1; j <= xmax; j++) {
          var lab = r.trt[j - 1];
          if (lab === "×") {
            chart.text(chart.x(j), chart.y(r.y), "×", {
              anchor: "middle", size: 19, weight: 700, color: "var(--series-4)"
            });
          } else {
            chart.dots([[j, r.y]], { color: color, r: 6 });
            chart.text(chart.x(j), chart.y(r.y) + 17, lab, {
              anchor: "middle", size: 11, weight: 650, color: "var(--ink)"
            });
          }
        }
        chart.text(160, chart.y(r.y) + 4, r.label, {
          anchor: "end", size: 10.5, color: r.complete ? "var(--ink)" : "var(--ink-3)"
        });

        // d1 bracket
        chart.line([[1, r.y - 0.16], [2, r.y - 0.16]], { color: "var(--ink-3)", width: 1 });
        chart.line([[1, r.y - 0.10], [1, r.y - 0.22]], { color: "var(--ink-3)", width: 1 });
        chart.line([[2, r.y - 0.10], [2, r.y - 0.22]], { color: "var(--ink-3)", width: 1 });
        chart.text(chart.x(1.5), chart.y(r.y - 0.16) - 10, "d₁", {
          anchor: "middle", size: 10, color: "var(--ink-3)"
        });

        if (mode === 3 && r.complete) {
          chart.line([[2, r.y - 0.30], [3, r.y - 0.30]], { color: "var(--ink-3)", width: 1 });
          chart.line([[2, r.y - 0.24], [2, r.y - 0.36]], { color: "var(--ink-3)", width: 1 });
          chart.line([[3, r.y - 0.24], [3, r.y - 0.36]], { color: "var(--ink-3)", width: 1 });
          chart.text(chart.x(2.5), chart.y(r.y - 0.30) - 10, "d₂", {
            anchor: "middle", size: 10, color: "var(--ink-3)"
          });
        }
      });

      chart.text(chart.x(2), chart.y(3.88), "序列 1：A→B→B　　序列 2：B→A→A", {
        anchor: "middle", size: 10.5, color: "var(--ink-3)"
      });

      if (mode === 3) {
        read.innerHTML = "<span class='k'>模式</span><b>2×3</b>：d₁ 用于全部 68 人（n₁+n₂=68）；d₂ 只用于 42 名三期完成者（m₁+m₂=42）。" +
          "δ=t_A−t_B 由 d₁、d₂ 联合估计；γ=c_A−c_B 只由 d₂ 识别，因此没有第 3 期就无法估 γ。" +
          "<br><span class='k'>代价</span>第 3 期缺失的 26 人仍贡献 d₁，所以样本效率高于「只分析完成者」。";
      } else {
        read.innerHTML = "<span class='k'>模式</span><b>2×2</b>：只剩 d₁=y₁−y₂。书中比较只取 42 名三期完成者、丢弃其第 3 期，因此丢掉 42 个观测；本图保留四种缺失模式以展示结构。" +
          "δ 仍可估，但 γ 不可估；若直接用 2×2 标准方法，隐含假定 γ=0。" +
          "<br><span class='k'>代价</span>这就是书中所说「2×2 无法评价携带效应，且 γ=0 是使用该设计所必需的假定」。";
      }
    }

    modeIn.addEventListener("change", draw);
    document.getElementById("viz-06-crossover").__redraw = draw;
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

### 表 6.1（逐格转录；* 为原书缺失标记，本表用「—」）

| 患者 | 序列 | 周期1 | 周期2 | 周期3 | 患者 | 序列 | 周期1 | 周期2 | 周期3 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 20 | 22 | 26 | 35 | 2 | 26 | 18 | 15 |
| 2 | 1 | 18 | 38 | 22 | 36 | 2 | 21 | 23 | 23 |
| 3 | 1 | 49 | 49 | 53 | 37 | 2 | 35 | 26 | 38 |
| 4 | 1 | 26 | 41 | 35 | 38 | 2 | 13 | 18 | 15 |
| 5 | 1 | 30 | 23 | 22 | 39 | 2 | 13 | 13 | 26 |
| 6 | 1 | 14 | 18 | 15 | 40 | 2 | 24 | 16 | 13 |
| 7 | 1 | 38 | 20 | 50 | 41 | 2 | 23 | 30 | 18 |
| 8 | 1 | 30 | 33 | 31 | 42 | 2 | 25 | 36 | 29 |
| 9 | 1 | 20 | 13 | 16 | 43 | 2 | 18 | 29 | 17 |
| 10 | 1 | 13 | 15 | 16 | 44 | 2 | 33 | 34 | 24 |
| 11 | 1 | 21 | 25 | 32 | 45 | 2 | 45 | 21 | 35 |
| 12 | 1 | 27 | 34 | 28 | 46 | 2 | 36 | 16 | 15 |
| 13 | 1 | 13 | 24 | 17 | 47 | 2 | 36 | 36 | 26 |
| 14 | 1 | 20 | 20 | 16 | 48 | 2 | 21 | 39 | 34 |
| 15 | 1 | 34 | 37 | 36 | 49 | 2 | 33 | 25 | 29 |
| 16 | 1 | 25 | 32 | 27 | 50 | 2 | 28 | 13 | 21 |
| 17 | 1 | 42 | 37 | 40 | 51 | 2 | 47 | 24 | — |
| 18 | 1 | 18 | 22 | 18 | 52 | 2 | 17 | 16 | — |
| 19 | 1 | 15 | 45 | 31 | 53 | 2 | 42 | 50 | — |
| 20 | 1 | 22 | 40 | 47 | 54 | 2 | 19 | 31 | — |
| 21 | 1 | 37 | 22 | 28 | 55 | 2 | 25 | 26 | — |
| 22 | 1 | 22 | 32 | 52 | 56 | 2 | 24 | 21 | — |
| 23 | 1 | 10 | 23 | 25 | 57 | 2 | 19 | 34 | — |
| 24 | 1 | 32 | 35 | 46 | 58 | 2 | 47 | 35 | — |
| 25 | 1 | 16 | 21 | — | 59 | 2 | 40 | 26 | — |
| 26 | 1 | 36 | 54 | — | 60 | 2 | 43 | 33 | — |
| 27 | 1 | 39 | 43 | — | 61 | 2 | 28 | 47 | — |
| 28 | 1 | 40 | 46 | — | 62 | 2 | 34 | 14 | — |
| 29 | 1 | 29 | 41 | — | 63 | 2 | 22 | 16 | — |
| 30 | 1 | 17 | 16 | — | 64 | 2 | 21 | 23 | — |
| 31 | 1 | 46 | 28 | — | 65 | 2 | 29 | 17 | — |
| 32 | 1 | 52 | 27 | — | 66 | 2 | 42 | 28 | — |
| 33 | 2 | 26 | 29 | 21 | 67 | 2 | 44 | 59 | — |
| 34 | 2 | 38 | 21 | 27 | 68 | 2 | 15 | 34 | — |

**表 6.1 读法**：seq1 前 24 名有第 3 期，seq2 前 18 名（患者 33–50）有第 3 期；其余第 3 期为「—」。$n_1=32,n_2=36,m_1=24,m_2=18$，因此 seq2 的完成者不是 35–52，而是 33–50。R 复算按此顺序取前 $m_k$ 名。

## 6.6 结语

作者列出三个争议：

1. **「数据缺失就是缺失，怎能编造？」** 临床科学家的观点是尽量不填补；统计学家的观点是可在模型假定下利用缺失周围的信息，剔除不完整数据不一定是 GSP。
2. **LOCF 的效度**：LOCF 不应作为缺失数据的主要分析方法。
3. **高缺失比例**：若缺失率超过预设阈值，不建议填补；但阈值本身缺乏统一标准。

作者引 Soon（2009）：处理缺失应聚焦**预防**与**分析**；预防靠 GCP 与培训，减少偏倚、提高效率、降低对模型与敏感性分析的依赖。缺失无法完全避免，但可以管理。

## 教学补充

1. **机制决定方法，不是方法决定机制**：先问「缺失与未观测值有关吗」，再选 LOCF/MMRM/MI/MNAR 模型。把 MNAR 数据套 MAR 方法，会得到「精确但错误」的答案。
2. **填补值不是观测值**：填补后的样本均值可以相合，但方差通常偏小；CI 与 p 值不能直接用完整数据公式。
3. **LOCF 的方差小是假象**：它把缺失值当常数，忽略了「这个值本来会变」的变异；偏倚-方差权衡不等于「LOCF 更好」。
4. **条件热卡保联合，边际热卡保边际**：列联表分析的目标是 $p_{ij}$，所以条件热卡更合适；若目标只是边际，边际热卡也可用。
5. **独立性检验的尺度会被填补改变**：条件填补把 $X^2$ 放大 $1/\pi_C+1-\pi_C$ 倍；不修正会高估显著性。
6. **MMRM 的优势依赖 MAR**：DeSouza 的模拟是 MAR 退出；MNAR 下 MMRM 也可能偏。
7. **estimand 先于估计量**：先定义「要估什么」，再谈「怎么补」；敏感性分析必须针对同一 estimand。
8. **2×3 的 d₂ 只由完成者识别**：γ 的信息来自第 3 期，丢弃第 3 期就无法估 γ；这也是 2×2 设计必须假定 γ=0 的原因。

## R 复算

`code/chapter-06.R` 用 R 4.6.0 实跑，exit 0；下面原样贴入输出。脚本覆盖：LOCF 偏倚/方差的 20,000 次模拟、边际/条件热卡的 2×2 模拟、表 6.1 的 2×3 WLS 与 2×2 比较。**这是教学实现，不是原书代码/SAS 输出。**

```text
============================================================
第 6 章《缺失数据》复算 —— 教学实现，不是原书代码/SAS 输出
============================================================

=== 1. LOCF 与完成者估计的偏倚/方差（教学模拟）===
真值 mu2=1.0, mu1=0.0, sigma=1.0, n1=60, n2=40, n=100
完成者：理论 bias=0，var=sigma^2/n1=0.0167；模拟 bias=-0.0009，var=0.0165
LOCF：理论 bias=n2(mu1-mu2)/n=-0.4000，var=sigma^2/n=0.0100；模拟 bias=-0.4005，var=0.0098
注意：书印『var = sigma^2 = n1』，应为 sigma^2/n1；这是明显的排版/公式错误。
LOCF 方差更小，但偏倚随 n2/n 与 |mu1-mu2| 增大；若退出很早，偏倚可压倒方差优势。

=== 2. 边际/条件热卡填补的 2×2 模拟（6.3 节）===
真实格子概率：
     [,1] [,2]
[1,] 0.35 0.15
[2,] 0.15 0.35
边际热卡填补的平均估计：
   
         1      2
  1 0.3100 0.1901
  2 0.1903 0.3096
条件热卡填补的平均估计：
   
         1      2
  1 0.3499 0.1499
  2 0.1503 0.3499
边际填补的期望公式：piC*pij + (piA+piB)*pi.*pj
条件填补的期望公式：(piC+piA+piB)*pij = pij（相合）
在存在关联（p11=.35）时，独立性检验均值：边际 35.29，条件 97.70；
这两个均值含非中心参数，不能直接与卡方均值比较；下面把真实关联设为 0 再核对尺度。
独立真值下：边际 0.99（理论 1）；条件 2.05（理论 1/piC+1-piC=2.07）

=== 3. 表 6.1 的 2×3 交叉设计复算（式 6.11/6.12）===
n1=32, n2=36, m1=24, m2=18; 退出率 seq1=25%, seq2=50%
bar d11=-3.2812, tilde d11=-4.3333, tilde d12=-1.2083 (seq1)
bar d21=2.0833, tilde d21=2.8333, tilde d22=0.9444 (seq2)
式(6.11)：p1-p2=-0.5990, p2-p3=-0.2075, delta=-3.4457, gamma=-1.5269
式(6.12)：sigma_e^2=59.4399（书 60.62），df=106
WLS：delta=-3.4457 (se 1.2364, 95% CI -5.8969..-0.9946, p=0.0063)
WLS：gamma=-1.5269 (se 1.6142, 95% CI -4.7272..1.6734, p=0.3463)
WLS：sigma_e^2=59.4399；与式(6.12)差 0.000000
书印 delta=-3.65, gamma=-1.94, sigma2=60.62, CI delta=(-6.13,-1.18), CI gamma=(-5.17,1.29), p=.004/.234。
按表 6.1 与书中公式复算得不到这些数；上表是逐格转录后的结果。

=== 4. 丢弃第 3 期的 2×2 比较（PDF 198 / 印刷 175）===
全部 68 例：delta_2x2=-2.6823 (se 2.9368, 95% CI -8.5457..3.1811, p=0.3644)
书印 delta=-2.38, CI=(-5.30,0.53), p=.108；与全部 68 例或仅完成者都无法复现。
书称两序列退出率 75% 与 50%；表 6.1 实际为 25% 与 50%（seq1 32→24，seq2 36→18）。

=== 复算结束 ===
```

**数值说明**：表 6.1 的 WLS 复算与 (6.11)/(6.12) 完全一致；书中 −3.65/−1.94/60.62 无法由逐格数据复现。差异可能是原书个别数据格或算术错误，本讲不把书中示例数字当作可复算结果。

## 案例 6.1　2×2 列联表的边际/条件填补（教学构造，不是原书数据）

**背景**：某观察性研究有两分类暴露 $A$ 与结局 $B$，真实联合概率为 $p_{11}=.35,p_{12}=.15,p_{21}=.15,p_{22}=.35$；60% 的单元两者都观测（$\pi_C=.6$），20% 只有 $A$ 观测（B 缺失），20% 只有 $B$ 观测（A 缺失）。

**边际热卡**：B 缺失时从所有 B 观测者中随机抽 B；A 缺失时从所有 A 观测者中随机抽 A。期望格子概率为

$$
p_{ij}^M=\pi_Cp_{ij}+(\pi_A+\pi_B)p_{i\cdot}p_{\cdot j}.
$$

代入 $p_{i\cdot}=p_{\cdot j}=.5$：$p_{11}^M=.6\times.35+.4\times.25=.31$，$p_{12}^M=.6\times.15+.4\times.25=.19$。联合分布被拉向独立（.25），但边际仍是 .5。

**条件热卡**：B 缺失时从「A=i 且 B 观测」中抽 B；A 缺失时从「B=j 且 A 观测」中抽 A。期望格子概率为

$$
p_{ij}^C=(\pi_C+\pi_A+\pi_B)p_{ij}=p_{ij}.
$$

在 MAR 与层内同分布下，条件热卡保联合；边际热卡只保边际。

**设计含义**：若研究目标是 $p_{ij}$（联合）或 $A,B$ 的关联，用条件热卡；若只关心边际，边际热卡也可，但不要用它做独立性检验而不修正尺度。

## 练习（10 道，答案折叠）

<details>
<summary>练习 6.1　区分三种机制</summary>

一名受试者因「搬到另一个城市」失访；另一名因「治疗无效、症状加重」退出。分别最可能属于哪种机制？为什么不能只看退出原因就断言？

**答案**：搬迁通常与观测/缺失值无关，可视为 MCAR；症状加重与未观测的疗效有关，可能是 MNAR（也可能 MAR，若症状加重已被基线/中间观测解释）。机制不能仅凭退出原因断言，需要设计、临床知识与敏感性分析。
</details>

<details>
<summary>练习 6.2　LOCF 的偏倚</summary>

$n=100,n_1=60,n_2=40,\mu_1=0,\mu_2=1$。求 LOCF 的偏倚与方差（σ=1），并与完成者比较。

**答案**：LOCF 偏倚 $n_2(\mu_1-\mu_2)/n=40(-1)/100=-.4$；方差 $1/100=.01$。完成者偏倚 0，方差 $1/60=.0167$。LOCF 方差小但偏倚 .4。
</details>

<details>
<summary>练习 6.3　完成者方差的公式错误</summary>

书印「完成者方差 σ²=n1」，为什么错？正确公式是什么？

**答案**：方差量纲应为 σ²/n1，不是 σ² 等于 n1；书把除号漏了。n1=60、σ=1 时正确方差 .0167。
</details>

<details>
<summary>练习 6.4　Shao–Zhong 的 n1=n2 结论</summary>

为什么 $n_1=n_2$ 时 LOCF 的渐近水平为 α？用 (6.3) 或性质 1 解释。

**答案**：性质 1 的条件在 $n_1=n_2$ 时左右相等，故水平 ≤α；性质 2 的不等式在 $n_2-n_1=0$ 时也为 0，无法给出「小于 α」，所以等于 α。直观上，两组退出人数相同，LOCF 的偏差结构与方差结构对称。
</details>

<details>
<summary>练习 6.5　均值填补的相合性</summary>

为什么均值填补的样本均值是总体均值的相合估计，而中位数填补可能有偏？

**答案**：均值填补把缺失值用观测均值代替，填补后总均值等于观测均值；当缺失机制允许（如 MCAR/MAR）且样本量增大时收敛到总体均值。中位数填补用中位数代替，除非分布对称，否则填补后的均值不等于原均值。
</details>

<details>
<summary>练习 6.6　回归填补的方差</summary>

回归填补用预测均值 $\hat\mu_i+\hat\beta_ix_{ij}$ 填补。为什么后续方差通常偏小？

**答案**：预测均值没有加残差，填补值落在回归线上，忽略了个体围绕均值的变异；填补后的数据看起来比真实数据更「整齐」，方差被低估。需要加残差或做多重填补/校正。
</details>

<details>
<summary>练习 6.7　边际热卡的期望</summary>

2×2 表，$p_{11}=.35,p_{12}=p_{21}=.15,p_{22}=.35$，$\pi_C=.6,\pi_A=\pi_B=.2$。求边际热卡下 $p_{11}$ 的期望，并解释为什么不是 .35。

**答案**：$p_{11}^M=.6\times.35+.4\times.5\times.5=.21+.10=.31$。因为 40% 的单元按边际分布独立抽 B/A，联合被拉向 $p_{i\cdot}p_{\cdot j}=.25$。
</details>

<details>
<summary>练习 6.8　条件热卡的相合性</summary>

续上题，条件热卡下 $p_{11}$ 的期望是多少？在什么假定下成立？

**答案**：$p_{11}^C=(.6+.2+.2)\times.35=.35$。成立需要 MAR（缺失给定观测后与未观测值独立）与层内同分布，使「A=i 且 B 观测」的条件分布等于 $p_{B|A=i}$。
</details>

<details>
<summary>练习 6.9　独立性检验的尺度</summary>

$\pi_C=.6$，条件热卡下 $X^2$ 的渐近分布是什么？若直接查 $\chi^2_1$ 表，会怎样？

**答案**：$X^2\to_d(.6^{-1}+1-.6)\chi^2_1=2.0667\chi^2_1$。直接查普通卡方表会把统计量当作未缩放，p 值偏小、显著性被高估。
</details>

<details>
<summary>练习 6.10　2×3 的 d₁ 与 d₂</summary>

在 2×3 设计（A,B,B / B,A,A）中，$d_1=y_1-y_2$、$d_2=y_2-y_3$ 各消掉了什么？为什么 γ 只由 d₂ 识别？

**答案**：取受试者内差消掉随机个体效应 $r_{ki}$ 与总均值/序列效应；$d_2$ 含 $c_A-c_B=\gamma$，而 $d_1$ 只含治疗效应与周期效应（不含 γ）。因此没有第 3 期就没有 d₂，γ 不可估。
</details>

<details>
<summary>自检 A　MCAR/MAR/MNAR 的判断</summary>

为什么 MAR 与 MNAR 通常不可由数据单独检验？敏感性分析在这里起什么作用？

**答案**：因为缺失值本身没有观测，无法直接验证「给定观测后缺失是否与未观测值有关」；只能用不同 MNAR 假定重复分析，看结论是否稳健。敏感性分析不是证明 MAR，而是量化偏离 MAR 的后果。
</details>

<details>
<summary>自检 B　LOCF 与 MMRM 的差别</summary>

同样在 MAR 下，LOCF 与 MMRM 对缺失值的处理有何本质差别？

**答案**：LOCF 把最后一次观测当常数填补，忽略了后续变化，方差不反映填补不确定性；MMRM 用观测数据的似然直接推断，利用相关结构，在 MAR 下相合并给出较合理的方差。LOCF 的方差小是「假小」。
</details>

<details>
<summary>自检 C　为什么不能先填补再跑完整数据方差</summary>

用「填补值当作观测值」跑 ANOVA，为什么 p 值通常偏小？

**答案**：填补值没有独立变异，且填补的不确定性未计入；残差平方和与自由度按完整数据计算，方差被低估，检验统计量被放大。需要用多重填补、bootstrap 或专门方差校正。
</details>

## 英汉术语

| English | 中文 | 读法 |
|---|---|---|
| missing completely at random (MCAR) | 完全随机缺失 | 与观测、缺失都独立 |
| missing at random (MAR) | 随机缺失 | 给定观测后与缺失独立 |
| missing not at random (MNAR) | 非随机缺失 | 依赖缺失值本身 |
| unit non-respondent | 单元无应答者 | 全部观测缺失 |
| item non-respondent | 项目无应答者 | 部分观测缺失 |
| dropout | 退出 | 缺失的主要来源 |
| LOCF | 末次观测结转 | 终点填补 |
| completer analysis | 完成者分析 | 只分析完整病例 |
| imputation | 填补 | 用预测值/抽取值代替缺失 |
| hot deck | 热卡 | 从相似单元中抽值填补 |
| marginal hot deck | 边际热卡 | 从所有观测中抽 |
| conditional hot deck | 条件热卡 | 按层/条件抽 |
| regression imputation | 回归填补 | 用协变量预测 |
| mean/median imputation | 均值/中位数填补 | 用观测均值/中位数 |
| EM algorithm | 期望最大化 | 求缺失数据 MLE |
| multiple imputation | 多重填补 | 多次填补 + 合并方差 |
| MMRM | 混合效应重复测量模型 | MAR 下常用 |
| GEE | 广义估计方程 | 总体平均模型 |
| MI-GEE | 多重填补 GEE | 先填补再 GEE |
| CC-ANCOVA | 完整病例协方差分析 | 只分析完整病例 |
| estimand | 估计目标 | 要估计的参数 |
| estimator | 估计量 | 由数据计算的函数 |
| estimate | 估计值 | 具体数值 |
| sensitivity analysis | 敏感性分析 | 变假定看稳健性 |
| tipping point | 零点分析 | 找到结论翻转的缺失程度 |
| coarsening at random | 随机粗化 | MAR 的推广 |
| pattern mixture model | 模式混合模型 | MNAR 常用 |
| selection model | 选择模型 | MNAR 另一路径 |
| WLS | 加权最小二乘 | 2×3 交叉设计估计 |
| carry-over effect | 携带效应 | 前一周期残留效应 |
| sequence effect | 序列效应 | 给药顺序的影响 |

## 易错点（20 条）

1. **把 MCAR 当成「随机缺失」**：MCAR 是完全随机；MAR 才是「给定观测后随机」。
2. **用退出原因直接断定机制**：同一原因在不同设计下可能是 MAR 或 MNAR。
3. **剔除 item non-respondent**：违背 ITT，且严重降低效能。
4. **把 LOCF 当无偏**：它用偏倚换方差，退出越早偏倚越大。
5. **抄书印的方差 σ²=n1**：正确是 σ²/n1。
6. **把 LOCF 当主要分析**：作者明确不建议；应做敏感性分析。
7. **均值填补后直接用完整数据方差**：方差偏小，p 值偏小。
8. **中位数填补估均值**：目标参数是均值时，中位数填补可能有偏。
9. **回归填补不加残差**：低估个体变异。
10. **边际热卡保联合**：它只保边际，联合被拉向独立。
11. **条件热卡在 MNAR 下也相合**：相合性依赖 MAR/层内同分布。
12. **列联表填补值超出样本空间**：会产生无意义的新类别。
13. **条件热卡后直接查普通卡方**：尺度被放大 $1/\pi_C+1-\pi_C$ 倍。
14. **把 $\pi_A+\pi_B+\pi_C$ 忘了等于 1**：unit non-respondent 已剔除。
15. **分层填补忽略层权重**：整体 $p=\sum w_hp_h$，不是简单平均。
16. **层数很多还做层内填补**：可能没有完成者，需跨层填补。
17. **把 MMRM 当成 MNAR 方法**：它的标准实现依赖 MAR。
18. **把 estimand 与估计量混为一谈**：estimand 是要估什么，estimator 是怎么估。
19. **敏感性分析换了 estimand**：那就不是同一问题的敏感性分析。
20. **2×2 设计中假定 γ=0 却不说明**：2×2 无法估携带效应，γ=0 是使用该设计的必要假定。

## 原书问题记录（第 73–82 条）

73. **完成者方差的公式错误**：PDF 179 / 印刷 156 印 “$\sigma^2=n_1$”，应为 $\sigma^2/n_1$。
74. **假设编号误引**：PDF 181 / 印刷 158 说「模型 (6.1) 与式 (6.3) 的原假设」，应为 (6.2)。
75. **$U_b$ 的维数记号**：PDF 184 / 印刷 161 写 “$a\_b$-dimensional square matrix”，$a$ 与 $b$ 拼接；按上下文应为 $b$ 维或 $ab$ 维。
76. **$X_G^2$ 的分母**：PDF 184 / 印刷 161 用 $p_{ij}$，复合原假设下应为 $p_{0,ij}$ 或零假设值。
77. **$d_{1i3}$ 的等号误植**：PDF 193 / 印刷 170 印 `p1 = p3`，应为 `p1 − p3`。
78. **表 6.1 示例的估计不可复现**：PDF 197 / 印刷 174 印 δ=-3.65、γ=-1.94、σ²=60.62、CI(-6.13,-1.18)/(-5.17,1.29)、p=.004/.234；逐格复算为 -3.446/-1.527/59.44、CI(-5.897,-0.995)/(-4.727,1.673)、p=.0063/.3463。
79. **退出率与表不符**：PDF 197 / 印刷 174 称两序列退出率 75% 与 50%；表 6.1 为 25%（32→24）与 50%（36→18）。
80. **2×2 比较数字不可复现**：PDF 198 / 印刷 175 印 δ=-2.38、CI(-5.30,0.53)、p=.108；全部 68 例复算 -2.682、CI(-8.546,3.181)、p=.364；仅完成者 -3.583。书未说明用哪一子集与方差公式。
81. **6.5.2 的 estimand 表述**：PDF 188–189 / 印刷 165–166 说 estimand「通常不含缺失数据的具体假定」，容易被读成「estimand 与缺失无关」；ICH E9(R1) 的 intercurrent event 策略本身就改变缺失的含义。
82. **$D$ 公式中的 $\delta$ 未定义**：PDF 184 / 印刷 161 的 $D$ 含 $2\pi_A\pi_B\delta$，但 6.3 全节从未定义该 $\delta$（它不是 6.5.3 的 $\delta=t_A-t_B$，也不是 $\pi_A+\pi_B+\pi_C-1$）；同一节的 $X_G^2$、$\lambda$ 因此无法按字面复算。

> 说明：第 73–82 条是本讲核对英文 PDF 后新增的记录；第 61–72 条见第 05 讲。第 78–80 条是数值不一致，不是排版笔误；已在正文与 R 输出中逐项标注。

## 复习验收清单（25 项）

- [ ] 能定义 MCAR/MAR/MNAR；
- [ ] 能区分 unit/item non-respondent；
- [ ] 能写 LOCF 模型 (6.1)；
- [ ] 能推导完成者与 LOCF 的偏倚/方差；
- [ ] 能指出书印 σ²=n1 的错误；
- [ ] 能解释 LOCF 的偏倚-方差权衡；
- [ ] 能复述 Shao–Zhong 的 (6.2) 与 (6.3)；
- [ ] 能说出均值/中位数/回归填补的优缺点；
- [ ] 能写回归填补模型 (6.4)；
- [ ] 能区分边际/条件热卡；
- [ ] 能写 Theorem 6.1 的渐近分布；
- [ ] 能写 $X_W^2$ 与 $X_G^2$；
- [ ] 能解释 $\lambda=D/(ab-1)$；
- [ ] 能写条件/边际填补下 $X^2$ 的尺度；
- [ ] 能写分层与跨层填补的 $\Sigma$；
- [ ] 能说出 MMRM/GEE/MI-GEE/CC 的适用场景；
- [ ] 能用 ICH E9(R1) 四要素定义 estimand；
- [ ] 能写 2×3 模型 (6.5)；
- [ ] 能解释 $HZ=0$ 的作用；
- [ ] 能写 (6.10) 与 WLS；
- [ ] 能写特殊情形 (6.11)–(6.13)；
- [ ] 能复算 δ=-3.45、γ=-1.53、σ²=59.44；
- [ ] 能指出书中 -3.65/-1.94/60.62 不可复现；
- [ ] 能指出退出率 25%/50% 与书称 75%/50% 不符；
- [ ] 能解释 2×2 为何不能估 γ。

## 下一讲

**第 7 章　多重性**（印刷 179–194 / PDF 202–217，译本 `chapter14.html`）。第 6 章处理「数据缺了怎么办」，第 7 章处理「检验做了很多次怎么办」。预习时先回看第 3 章的 TOST/CI 与第 4 章的复合终点，把「family、gatekeeping、alpha allocation」三个词带进去。
