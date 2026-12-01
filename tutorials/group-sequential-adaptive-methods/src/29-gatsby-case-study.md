# 第 29 章　自适应无缝设计：以中间与长期生存终点为例的个案研究

> **本讲范围**：原书第 29 章，印刷页 541–550（PDF 物理页 566–575），译本 `chapter40.html`。第 26 讲给出了无缝 Ⅱ/Ⅲ 期设计与治疗选择的一般框架；第 28 讲 §28.4 讨论了中间终点触发富集时“按分析时点切数据”的偏倚。这一讲把这两条线合在一起：**选择依据是中间终点 PFS，确证终点是长期终点 OS，而且两个终点来自同一批患者。**
>
> **一句话概括**：GATSBY 式的自适应无缝设计，难点不在“选哪个剂量”，而在**选择之后，长期终点还能不能按组合检验的独立增量结构来分析**。Jenkins–Stone–Jennison 的队列划分把“Ⅱ 期入组患者”和“Ⅲ 期新入组患者”分开，使第二阶段统计量来自全新受试者；代价是Ⅱ期队列的 OS 必须随访到预先固定的时点或事件数，因而不能在期中提前做阳性停止。
>
> **译本情况**：`chapter40.html` 的文字基本完整，但页首把 PDF 物理页 566–575 标成了“原书第 566–575 页”（应为印刷页 541–550）；表 29.1–29.3、图 29.1–29.3 与 (29.1)–(29.4) 等关键公式缺失或只剩零散符号。本讲以 PDF 印刷页 541–550 逐段核对，公式、表格与图注按原书重建。详见问题记录 137–141。
>
> **数据说明**：表 29.1、表 29.2、表 29.3 是**原书模拟结果**（每格 100 万次，印刷页 546–548）。本讲的 R 复算 `code/chapter-29.R` 在 R 4.6.0 下实际运行（2026-11-05），耗时约 **4.0 秒**；复算使用与原书一致的汇总统计量模型，Simes/Dunnett 两列与表 29.1–29.3 吻合到约 0.01。合并数据列的原书模拟模型未写明，本讲只引用原书数值并标注“未复现”（问题记录 141）。所有随机模拟固定种子 `20261105`。

## 学习目标

读完这一讲，你应该能够：

1. 说明 GATSBY 试验的疾病背景、OS 与 PFS 的定义，以及为什么期中用 PFS 而不是 OS 做选择。
2. 写出 $H_1:\theta_1\le0$、$H_2:\theta_2\le0$ 与交集假设 $H_{12}$，并解释闭合检验程序为什么需要三者。
3. 列出Ⅱ期与Ⅲ期各自的 $Z_1,Z_2,Z_{12}$，并说明“按分析时点切”为什么会让 $Z_{12}^{(2)}$ 产生正偏倚。
4. 说明 Jenkins–Stone–Jennison 队列划分的定义：队列 1 的**全部 OS** 进入 $Z^{(1)}$，队列 2 的 OS 进入 $Z^{(2)}$。
5. 解释条件“队列 1 的数据集合不能依赖期中看到的 OS/PFS”为什么必须成立，以及固定日历时间/固定事件数如何实现它。
6. 用 Simes 与 Dunnett 两种方法从 $(Z_1^{(1)},Z_2^{(1)})$ 构造 $Z_{12}^{(1)}$，并写出对应的 $P_{12}^{(1)}$。
7. 说明合并数据检验为什么对 $H_{12}$ 本身很有效、却在闭合程序中表现差——即**相容性（consonance）**问题。
8. 写出加权反正态组合检验 (29.1) 与 (29.2)，并解释为什么拒绝 $H_{i^*}$ 需要两式同时成立。
9. 识别原书 $w_1=w_2=\sqrt2$ 的笔误：由 $w_1^2+w_2^2=1$ 应为 $1/\sqrt2$，并计算错误权重下的Ⅰ类错误。
10. 写出模拟模型 $(Z_i^{(1)},Y_i)$ 的均值、方差与相关结构，并说明 $n_i,m_i,\rho$ 的含义。
11. 解释表 29.1 中 Pooled/Simes/Dunnett 三列的差异，尤其是 $\theta_2=0$ 时 Pooled 为什么最差。
12. 解释表 29.2 中自适应设计在 $\theta_1\gg\theta_2$ 时占优、在 $\theta_1\approx\theta_2$ 时仍靠 $P(2)$ 维持 $E(\text{Gain})$ 的机制。
13. 解释表 29.3 中 $\gamma$ 与 $\xi$ 的作用，并指出自适应设计相对非自适应设计的交叉点。
14. 说明 IDMC 防火墙、选择规则预先写死、无效停止与阳性提前停止的区别。
15. 用 R 复算表 29.1–29.3 的关键格，并如实报告哪些列复现、哪些列未复现。

## 先修检查

这一讲默认你已经掌握以下内容；不熟悉时先回到对应讲次：

- **闭合检验程序**：第 25 讲 §25.2–25.3。拒绝 $H_j$ 需要所有含 $j$ 的交集假设都被拒绝；本章只有 $H_1,H_2,H_{12}$ 三个。
- **无缝 Ⅱ/Ⅲ 期设计**：第 26 讲。治疗选择会带来选择偏倚；组合检验需要阶段间独立增量。
- **中间终点与队列划分**：第 28 讲 §28.4。按分析时点切数据会让同一批患者的短期应答影响长期数据；按入组队列切可以避免。
- **对数秩统计量与比例风险模型**：第 17 讲 §17.2。标准化对数秩统计量近似 $N(\beta\sqrt{d/4},1)$，$d$ 为事件数。
- **Simes 与 Dunnett**：第 20–21 讲。Simes 在正依赖下有效；Dunnett 利用共同对照下的等相关结构。
- **加权反正态组合**：第 22–23 讲。$w_1^2+w_2^2=1$，$Z=w_1Z^{(1)}+w_2Z^{(2)}$。
- **R 的多元正态模拟**：`mvtnorm::rmvnorm`；本章的复算不需要生成个体生存时间。

**如果只记得一句话**：这一讲的所有技术细节，都是为了回答一个问题——**当选择依据（PFS）和确证依据（OS）相关、而且同一批患者同时贡献两者时，怎样切数据才能让第二阶段统计量在零假设下仍然是 $N(0,1)$？**

---

## 29.1 引例：GATSBY 试验

### 29.1.1 疾病、治疗与终点

GATSBY 是一项在既往接受过治疗的 HER2 阳性进展期胃癌患者中开展的试验，比较曲妥珠单抗 emtansine（trastuzumab emtansine）与标准治疗。标准治疗由医生酌情选择紫杉烷类或紫杉醇。试验的主要终点是**总生存**（overall survival, OS）：

$$
\text{OS}=\text{从随机化到全因死亡的经过时间}.
$$

若受试者未报告死亡，则在最后已知存活日期处删失。OS 是“硬”终点，但它的数据成熟慢：患者入组后要等足够多的死亡事件，才能有稳定的信息量。

### 29.1.2 两阶段设计

试验采用自适应无缝 Ⅱ/Ⅲ 期设计（adaptive seamless Phase II/III design, ASD）：

- **Ⅱ 期阶段**：受试者随机分配到高剂量试验组、低剂量试验组与对照组。实际随机比例为 $2:2:1$。
- **期中分析**：独立数据监查委员会（IDMC）从两个剂量中选出一个，进入 Ⅲ 期阶段。
- **Ⅲ 期阶段**：继续入组新受试者，随机分配到所选剂量与对照组；最终分析比较所选剂量的 OS 与对照的 OS。

原书图 29.1 画出了这个流程：Ⅱ 期患者在三臂之间随机，期中分析后继续随访 PFS 与 OS；Ⅲ 期新患者只在所选剂量与对照之间随机，随访 OS。

> **作者观点**：原书把 GATSBY 作为“动机示例”（motivating example），而不是把它当作一个成功的自适应设计案例。GATSBY 最终是阴性结果；作者关心的是**设计与推断方法是否诚实**，而不是“这个设计能不能救活一个无效治疗”。

### 29.1.3 为什么用 PFS 做选择

期中决策时，OS 数据尚不成熟：死亡事件太少，直接用 OS 选择剂量会非常不稳定。原书说，选择主要依据**药代动力学数据**与中间终点**无进展生存**（progression-free survival, PFS）：

$$
\text{PFS}=\text{从随机化到疾病进展或全因死亡，两者先发生者的经过时间}.
$$

PFS 同样会在“既不知晓进展、也不知晓死亡”时删失。PFS 与 OS 正相关：进展快的患者通常也死得早。因此，PFS 较好的剂量，更可能对应较好的 OS。这是用 PFS 做选择的生物学/临床基础。

但“正相关”正是麻烦的来源。设被选中的试验治疗为 $i^*$。选择依据是 PFS，而 PFS 与 OS 正相关；于是，Ⅱ 期中接受 $i^*$ 的患者，其后续 OS 数据对对数秩统计量的贡献**容易偏正**。如果把这些继续随访的 OS 数据算进 Ⅲ 期的 $Z^{(2)}$，就会产生与 §28.4 同类的偏倚。

### 29.1.4 两个偏倚来源

这一章要同时处理两个偏倚来源，必须区分清楚：

1. **选择偏倚（selection bias）**：我们选的是“在 Ⅱ 期看起来更好”的剂量。即使两个剂量真实效果相同，被选中的那个也倾向于在 Ⅱ 期数据上表现更好。第 26 章已经讨论过：最终分析不能把选择当成“事先指定”。
2. **同一批患者的后续随访（continuing patients）**：Ⅱ 期患者在期中之后仍然活着，继续提供 OS 信息。他们的 PFS 已经参与了选择，他们的 OS 又进入最终分析；这部分数据不是“新数据”，不能当作独立的第二阶段信息。

第 26 章的组合检验主要处理第一个问题；本章的队列划分主要处理第二个问题。两者叠加，才是完整的生存数据无缝设计。

### 交互演示：图 29.1　Ⅱ/Ⅲ 期数据应该怎么切

下面的示意图把两种切法放在一起。切换“按分析时点切”与“按入组队列切”，拖动期中时点，观察Ⅱ期患者的 OS 随访被分到哪个 $Z$ 里。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 29.1　Ⅱ/Ⅲ 期数据应该怎么切</p>
    <p class="viz-sub">切换两种数据划分，拖动期中时点；观察Ⅱ期患者的期中后 OS 随访是否进入 $Z^{(2)}$。示意图，非原书图。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch29-scheme">数据划分</label>
        <select id="ch29-scheme">
          <option value="naive" selected>按分析时点切（有偏）</option>
          <option value="cohort">按入组队列切（JST 方案）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="ch29-t">期中时点 <output id="ch29-t-out">50%</output></label>
        <input type="range" id="ch29-t" min="0.35" max="0.65" step="0.01" value="0.5">
      </div>
    </div>
    <div id="ch29-fig1"></div>
    <div class="viz-readout prose" id="ch29-read1"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Ⅱ 期队列</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>Ⅲ 期队列</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>偏倚来源</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ch29-fig1");
    var scheme = document.getElementById("ch29-scheme");
    var tIn = document.getElementById("ch29-t");
    var tOut = document.getElementById("ch29-t-out");
    if (!host || !scheme || !tIn) return;
    var NS = "http://www.w3.org/2000/svg";

    function E(tag, attrs, parent) {
      var e = document.createElementNS(NS, tag);
      for (var k in attrs) e.setAttribute(k, attrs[k]);
      parent.appendChild(e);
      return e;
    }

    function draw() {
      var panel = host.closest("[data-viz]");
      if (panel) panel.__redraw = draw;
      var t = +tIn.value;
      tOut.textContent = Math.round(t * 100) + "%";
      var W = 880, H = 360;
      var x0 = 110, x1 = 700;
      var X = function (v) { return x0 + v * (x1 - x0); };
      host.innerHTML = "";
      var svg = E("svg", { viewBox: "0 0 " + W + " " + H, width: "100%", role: "img" }, host);

      // baseline
      E("line", { x1: x0, x2: x1, y1: 300, y2: 300, stroke: "var(--line-strong)", "stroke-width": 1 }, svg);
      E("text", { x: x0, y: 322, "text-anchor": "middle", "font-size": 11, fill: "var(--ink-3)" }, svg).textContent = "入组开始";
      E("text", { x: X(1), y: 322, "text-anchor": "middle", "font-size": 11, fill: "var(--ink-3)" }, svg).textContent = "最终分析";

      // interim line
      E("line", { x1: X(t), x2: X(t), y1: 46, y2: 288, stroke: "var(--accent)", "stroke-width": 1.4, "stroke-dasharray": "5 4" }, svg);
      E("text", { x: X(t), y: 38, "text-anchor": "middle", "font-size": 12, fill: "var(--accent)" }, svg).textContent = "期中分析";
      E("text", { x: X(t) + 6, y: 56, "font-size": 11, fill: "var(--accent)" }, svg).textContent = "按 PFS 选 i*";

      // row labels
      E("text", { x: x0 - 12, y: 96, "text-anchor": "end", "font-size": 12, fill: "var(--ink-2)" }, svg).textContent = "Ⅱ 期队列";
      E("text", { x: x0 - 12, y: 196, "text-anchor": "end", "font-size": 12, fill: "var(--ink-2)" }, svg).textContent = "Ⅲ 期队列";

      // top row (Phase II cohort)
      E("rect", { x: X(0), y: 76, width: X(t) - X(0), height: 36, rx: 4, fill: "var(--series-1)", opacity: 0.80 }, svg);
      E("text", { x: (X(0) + X(t)) / 2, y: 99, "text-anchor": "middle", "font-size": 11, fill: "#fff" }, svg).textContent = "Ⅱ 期入组：高/低剂量+对照";

      // bottom row (Phase III cohort)
      E("rect", { x: X(0), y: 176, width: X(t) - X(0), height: 36, rx: 4, fill: "none", stroke: "var(--line-strong)", "stroke-width": 1, "stroke-dasharray": "4 3" }, svg);
      E("text", { x: (X(0) + X(t)) / 2, y: 199, "text-anchor": "middle", "font-size": 11, fill: "var(--ink-3)" }, svg).textContent = "尚未入组";

      if (scheme.value === "naive") {
        // Phase II continuing OS follow-up, biased
        E("rect", { x: X(t), y: 76, width: X(1) - X(t), height: 36, rx: 4, fill: "var(--series-3)", opacity: 0.75 }, svg);
        E("text", { x: (X(t) + X(1)) / 2, y: 99, "text-anchor": "middle", "font-size": 11, fill: "var(--ink-1)" }, svg).textContent = "Ⅱ 期患者继续随访 OS";
        // Phase III new cohort
        E("rect", { x: X(t), y: 176, width: X(1) - X(t), height: 36, rx: 4, fill: "var(--series-2)", opacity: 0.80 }, svg);
        E("text", { x: (X(t) + X(1)) / 2, y: 199, "text-anchor": "middle", "font-size": 11, fill: "#fff" }, svg).textContent = "Ⅲ 期新入组：所选治疗+对照";

        // Z labels
        E("text", { x: x1 + 16, y: 99, "font-size": 12, fill: "var(--ink-2)" }, svg).textContent = "Z1(1), Z2(1), Z12(1)";
        E("text", { x: x1 + 16, y: 199, "font-size": 12, fill: "var(--ink-2)" }, svg).textContent = "Zi*(2), Z12(2)";

        // arrow from top continuing block to bottom Z
        E("path", {
          d: "M " + (X(1) - 6) + " 112 C " + (X(1) + 34) + " 140, " + (X(1) + 34) + " 168, " + (x1 + 10) + " 186",
          fill: "none", stroke: "var(--series-3)", "stroke-width": 1.8, "stroke-dasharray": "5 4"
        }, svg);
        E("text", { x: X(1) - 2, y: 146, "text-anchor": "end", "font-size": 11, fill: "var(--series-3)" }, svg).textContent = "同一批患者也进入 Z(2)";

        document.getElementById("ch29-read1").innerHTML =
          "<strong>按分析时点切：</strong>Ⅱ 期患者在期中之后继续随访的 OS 被算进 $Z^{(2)}$，" +
          "但他们的 PFS 已经参与了剂量选择。PFS 与 OS 正相关，因此这部分 OS 对对数秩统计量的贡献偏正；" +
          "即使 $\\theta_{i^*}=0$，$Z_{i^*}^{(2)}$ 在给定 Ⅱ 期数据下也不再是 $N(0,1)$。";
      } else {
        // Cohort 1: all OS, before and after interim
        E("rect", { x: X(0), y: 76, width: X(1) - X(0), height: 36, rx: 4, fill: "var(--series-1)", opacity: 0.80 }, svg);
        E("text", { x: (X(0) + X(t)) / 2, y: 99, "text-anchor": "middle", "font-size": 11, fill: "#fff" }, svg).textContent = "队列 1：Ⅱ 期入组";
        E("text", { x: (X(t) + X(1)) / 2, y: 99, "text-anchor": "middle", "font-size": 11, fill: "#fff" }, svg).textContent = "继续随访 OS（固定时长）";
        // bracket label: all into Z(1)
        E("path", { d: "M " + X(0) + " 64 L " + X(0) + " 58 L " + X(1) + " 58 L " + X(1) + " 64", fill: "none", stroke: "var(--series-1)", "stroke-width": 1.4 }, svg);
        E("text", { x: (X(0) + X(1)) / 2, y: 52, "text-anchor": "middle", "font-size": 11, fill: "var(--series-1)" }, svg).textContent = "队列 1 的全部 OS 都进入 Z(1)";

        // Cohort 2
        E("rect", { x: X(t), y: 176, width: X(1) - X(t), height: 36, rx: 4, fill: "var(--series-2)", opacity: 0.80 }, svg);
        E("text", { x: (X(t) + X(1)) / 2, y: 199, "text-anchor": "middle", "font-size": 11, fill: "#fff" }, svg).textContent = "队列 2：Ⅲ 期新入组，随访 OS";

        E("text", { x: x1 + 16, y: 99, "font-size": 12, fill: "var(--ink-2)" }, svg).textContent = "Z1(1), Z2(1), Z12(1)";
        E("text", { x: x1 + 16, y: 199, "font-size": 12, fill: "var(--ink-2)" }, svg).textContent = "Zi*(2), Z12(2)";

        document.getElementById("ch29-read1").innerHTML =
          "<strong>按入组队列切（Jenkins–Stone–Jennison）：</strong>队列 1 是Ⅱ期入组患者，他们的全部 OS" +
          "（期中前与期中后、随访到固定时长或固定事件数）只进入 $Z^{(1)}$；队列 2 是Ⅲ期新入组患者，只进入 $Z^{(2)}$。" +
          "两组患者不同，$Z_{i^*}^{(2)}$ 在 $\\theta_{i^*}=0$ 下条件于 Ⅱ 期数据仍为 $N(0,1)$。";
      }
    }
    scheme.addEventListener("change", draw);
    tIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(function () { init(); });
})();
</script>
```

**读图提示**：

- 在“按分析时点切”里，橙色块是偏倚来源：它同时含“PFS 已用于选择”和“OS 进入 $Z^{(2)}$”两层信息。
- 在“按队列切”里，Ⅱ 期患者的全部 OS 都留在 $Z^{(1)}$，Ⅲ 期新患者才进入 $Z^{(2)}$；两条队列在图上完全分开。
- 关键的附加条件不是“按队列切”四个字，而是**队列 1 的随访时长/事件数必须预先固定**。如果随访多久要看期中结果，$Z^{(1)}$ 的分布同样会被污染。
- 这也是为什么本设计**不能在期中做阳性提前停止**：$Z^{(1)}$ 要等队列 1 的 OS 随访完成才算得出来。期中能做的只有选择，以及（可选的）无效停止。

> **教学补充**：把“队列”理解成“入组批次”而不是“分析时点”。同一个患者可能跨越期中时点，但他属于哪个队列在入组时就定了；他贡献的 OS 全部归入该队列的 $Z$。这一点是理解 §29.2.2 的关键。

---

## 29.2 生存数据的闭合检验程序与组合检验

### 29.2.1 比例风险模型与假设

对 OS 假定比例风险模型（§4.5、§17.2）。设 $\lambda_i$ 为试验治疗 $i$ 相对对照的风险比，$i=1,2$。原书的约定是 $\lambda_i>1$ 表示试验治疗生存更优。定义

$$
\theta_1=\log(\lambda_1),\qquad \theta_2=\log(\lambda_2).
$$

关注单侧假设

$$
H_1:\theta_1\le0\quad\text{对}\quad \theta_1>0,
\qquad
H_2:\theta_2\le0\quad\text{对}\quad \theta_2>0.
$$

交集假设是

$$
H_{12}:\theta_1\le0\ \text{且}\ \theta_2\le0.
$$

只有两个元素假设，闭合检验程序由三个水平 $\alpha$ 检验组成：$H_1$、$H_2$、$H_{12}$。要拒绝 $H_i$，必须同时拒绝 $H_i$ 与 $H_{12}$；这正是第 25 讲的闭合原则。

> **记号提醒**：本章的 $\theta_i$ 是**对数风险比**，不是风险比本身。$\theta=0.3$ 对应 $\lambda=e^{0.3}=1.35$；新治疗的风险率是对照的 $e^{-0.3}=0.74$ 倍。后面所有“效应量”都指 $\theta$，不是 $\lambda$。

### 29.2.2 分阶段的 Z 值

把闭合程序需要的统计量排成一张表：

| 假设 | Ⅱ 期数据 | Ⅲ 期数据 |
|---|---|---|
| $H_1$ | $Z_1^{(1)}$ | $Z_1^{(2)}$ |
| $H_2$ | $Z_2^{(1)}$ | $Z_2^{(2)}$ |
| $H_{12}$ | $Z_{12}^{(1)}$ | $Z_{12}^{(2)}$ |

**自然的（但有偏的）做法**：$Z_1^{(1)},Z_2^{(1)},Z_{12}^{(1)}$ 用截至期中分析的数据；$Z_1^{(2)},Z_2^{(2)},Z_{12}^{(2)}$ 用期中之后的数据。$Z_{12}^{(1)}$ 可由 $Z_1^{(1)},Z_2^{(1)}$ 用 Simes 或 Dunnett 构造。由于 Ⅲ 期只保留一个治疗 $i^*$，$Z_{12}^{(2)}$ 就设成 $Z_{i^*}^{(2)}$。

这个做法的问题：组合检验 $H_{12}$ 要求，在给定 Ⅱ 期统计量 $Z_1^{(1)},Z_2^{(1)},Z_{12}^{(1)}$ 的条件下，$Z_{12}^{(2)}$ 在 $H_{12}$ 下服从 $N(0,1)$ 或随机更小。但 $i^*$ 是按 PFS 选的，Ⅱ 期患者在期中之后继续贡献 OS；这部分贡献与 PFS 正相关，因而 $Z_{i^*}^{(2)}$ 偏正。条件分布不再是 $N(0,1)$，组合检验的Ⅰ类错误可能膨胀。

**Jenkins–Stone–Jennison 的队列划分**：

- **队列 1**：在 Ⅱ 期阶段入组的患者。
- **队列 2**：在 Ⅲ 期阶段入组的患者。
- $Z_1^{(1)}$ 与 $Z_2^{(1)}$：基于**队列 1 的全部 OS 数据**，将治疗 1、2 分别与对照比较的对数秩统计量。注意“全部”包括期中之前与期中之后的随访。
- $Z_{12}^{(1)}$：由 $Z_1^{(1)},Z_2^{(1)}$ 用 Simes 或 Dunnett 构造。
- 若 $i^*$ 被选入 Ⅲ 期，$Z_{i^*}^{(2)}$：在**队列 2** 中把 $i^*$ 与对照比较的对数秩统计量。
- $Z_{12}^{(2)}=Z_{i^*}^{(2)}$。

**为什么有效**：$Z_{i^*}^{(2)}$ 来自一组全新的受试者，与队列 1 的数据独立。在 $\theta_{i^*}=0$ 下，给定 Ⅱ 期队列数据，它近似 $N(0,1)$；在 $\theta_{i^*}<0$ 下，由 §23.2 的论证，它随机地小于 $N(0,1)$。因此 $H_{12}$ 的组合检验有效。

**必须附加的条件**：$Z_1^{(1)}$ 与 $Z_2^{(1)}$ 用到期中分析之后观测到的数据，所以必须保证这部分数据的“数据集合”不依赖期中看到的 OS/PFS。Jenkins–Stone–Jennison 的条件是：**队列 1 的全部受试者（两个试验组与对照）都随访到一个固定的日历时间，或随访到发生固定数目的事件为止。** 这样，随访多久与期中结果无关，$Z^{(1)}$ 的分布才不会被选择污染。

> **作者观点**：原书把这一条件放在很重的位置。它不是技术细节，而是设计能否成立的前提。Carreras, Gutjahr & Brannath (2015, §3.2) 进一步讨论了如何设定最终分析时点来满足这个约束。

> **教学补充**：为什么不能“期中看到 PFS 好就多随访一段时间”？因为那样队列 1 的 OS 数据集合本身就依赖于期中结果；$Z^{(1)}$ 的零分布不再是可以事先算出的那个分布。固定日历时间/固定事件数是把“看数据”与“定随访”彻底分开的两种办法。

### 29.2.3 交集假设的检验

Ⅱ 期队列的 $Z_{12}^{(1)}$ 有三种常见构造。

#### Simes 检验

令

$$
P_1^{(1)}=1-\Phi(Z_1^{(1)}),\qquad
P_2^{(1)}=1-\Phi(Z_2^{(1)}),
$$

并设

$$
P_{12}^{(1)}=\min\left\{2\min(P_1^{(1)},P_2^{(1)}),\ \max(P_1^{(1)},P_2^{(1)})\right\}.
$$

然后

$$
Z_{12}^{(1)}=\Phi^{-1}\left(1-P_{12}^{(1)}\right).
$$

Simes 在这里是合适的，因为两个试验组共享同一个对照，$Z_1^{(1)}$ 与 $Z_2^{(1)}$ 正相关；Simes 在正依赖下有效。它的缺点是**不利用相关结构的精确大小**，因此偏保守。

#### Dunnett 检验

在 $H_{12}$ 下（$\theta_1=\theta_2=0$），三个治疗组的生存分布相同。大样本近似下，

$$
(Z_1^{(1)},Z_2^{(1)})^\top\sim N\left(\begin{pmatrix}0\\0\end{pmatrix},
\begin{pmatrix}1&0.5\\0.5&1\end{pmatrix}\right).
$$

相关系数 $0.5$ 来自等分配与共同对照。于是 Dunnett P 值为

$$
P_{12}^{(1)}=\Pr\left\{\max(Z_1^{(1)},Z_2^{(1)})>\max(z_1^{(1)},z_2^{(1)})\right\},
$$

其中 $z_1^{(1)},z_2^{(1)}$ 是观测值。再令

$$
Z_{12}^{(1)}=\Phi^{-1}\left(1-P_{12}^{(1)}\right).
$$

直观上，Dunnett 把“两个统计量的较大者”与它在零分布下的分位数比较，因此比 Simes 更有效地利用了 $0.5$ 的相关。若各治疗组的事件数不同，相关不再是精确的 $0.5$；Di Scala & Glimm (2011, §3) 给出了按观测事件数计算相关的方法。

#### 合并数据比较

由于 $H_{12}$ 下三个组的生存分布相同，也可以把两个试验组合并，做一个“合并试验组 vs 对照”的对数秩检验。这个检验对 $H_{12}$ **本身**很有效，因为它用了全部事件；但它在闭合程序中表现差。原因下一节用表 29.1 说明：**它对 $H_{12}$ 有效，却与 $H_1,H_2$ 的检验不相容（not consonant）**。

Ⅲ 期只有一个治疗，所以不存在“怎么定义 $Z_{12}^{(2)}$”的问题：直接令 $Z_{12}^{(2)}=Z_{i^*}^{(2)}$。

### 29.2.4 组合检验

对每个假设，用预先给定的权重 $w_1,w_2$，满足

$$
w_1^2+w_2^2=1,
$$

做加权反正态组合。当治疗 $i^*$ 进入 Ⅲ 期时，要在闭合程序中拒绝 $H_{i^*}$，需要对 $H_{i^*}$ 与 $H_{12}$ 的两个水平 $\alpha$ 检验都得到阳性结果。具体地，需要

$$
w_1Z_{i^*}^{(1)}+w_2Z_{i^*}^{(2)}\ge\Phi^{-1}(1-\alpha)
\tag{29.1}
$$

且

$$
w_1Z_{12}^{(1)}+w_2Z_{12}^{(2)}\ge\Phi^{-1}(1-\alpha).
\tag{29.2}
$$

两式缺一不可：式 (29.1) 是“所选治疗自身有效”，式 (29.2) 是“交集假设被拒绝”。如果只满足 (29.1)，闭合程序不允许拒绝 $H_{i^*}$。

> **关于提前停止**：这个程序不允许在期中做**阳性**提前停止。主要原因是 $Z_1^{(1)}$ 与 $Z_2^{(1)}$ 在期中时还不知道——它们要等队列 1 的 OS 随访完成。原则上可以把 Ⅱ 期患者的数据再切成两部分，构造三个 $Z$ 的序列，但期中前死亡事件很少，OS 信息量太小，阳性提前停止几乎不可能。相反，**无效停止**（futility）总是可以做的，而且不会膨胀Ⅰ类错误。

#### 权重：原书的 $\sqrt2$ 是笔误

原书 §29.3（印刷页 545）写“组合检验中的权重取 $w_1=w_2=\sqrt2$”。这与同页的约束 $w_1^2+w_2^2=1$ 矛盾：

$$
(\sqrt2)^2+(\sqrt2)^2=2+2=4\ne1.
$$

正确的等权是

$$
w_1=w_2=\frac{1}{\sqrt2}.
$$

若真的用 $\sqrt2$，组合统计量

$$
C=\sqrt2\,(Z^{(1)}+Z^{(2)})
$$

的方差是 $4$，不是 $1$。在零假设下 $C\sim N(0,4)$，用 $1.96$ 判阳性，单检验的Ⅰ类错误是

$$
\Pr\{C\ge1.96\}=\Pr\{N(0,1)\ge0.98\}=0.1635,
$$

而不是 $0.025$。在闭合程序中，H0 下模拟得到的 $P(1)+P(2)\approx0.152$（见 `code/chapter-29.R`），约为名义 $0.025$ 的六倍。原书表 29.1–29.3 的数值只能用 $1/\sqrt2$ 复现；这也反证了 $\sqrt2$ 是排版笔误。详见问题记录 138。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 29.2　组合权重写错会把Ⅰ类错误放大多少</p>
    <p class="viz-sub">两条曲线是 $C=w_1Z^{(1)}+w_2Z^{(2)}$ 在零假设下的密度：正确权重 $w=1/\sqrt2$ 给出 $N(0,1)$，错误权重 $w=\sqrt2$ 给出 $N(0,4)$。拖动临界值，观察尾概率。教学构造。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch29-c">临界值 <output id="ch29-c-out">1.96</output></label>
        <input type="range" id="ch29-c" min="1.5" max="3.0" step="0.01" value="1.96">
      </div>
    </div>
    <div id="ch29-fig2"></div>
    <div class="viz-readout prose" id="ch29-read2"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>正确：$w=1/\sqrt2$，$N(0,1)$</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>错误：$w=\sqrt2$，$N(0,4)$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ch29-fig2");
    var cIn = document.getElementById("ch29-c");
    var cOut = document.getElementById("ch29-c-out");
    if (!host || !cIn || !window.Sequential) return;

    function phi(x) { return Math.exp(-0.5 * x * x) / Math.sqrt(2 * Math.PI); }
    function pnorm(x) {
      // Abramowitz-Stegun 7.1.26 近似，足够画图
      var t = 1 / (1 + 0.2316419 * Math.abs(x));
      var d = 0.3989423 * Math.exp(-x * x / 2);
      var p = d * t * (0.3193815 + t * (-0.3565638 + t * (1.781478 + t * (-1.821256 + t * 1.330274))));
      return x > 0 ? 1 - p : p;
    }

    function draw() {
      var panel = host.closest("[data-viz]");
      if (panel) panel.__redraw = draw;
      var c = +cIn.value;
      cOut.textContent = c.toFixed(2);

      var xs = [];
      for (var x = -7; x <= 7.0001; x += 0.04) xs.push(+x.toFixed(2));
      var d1 = xs.map(function (x) { return [x, phi(x)]; });
      var d2 = xs.map(function (x) { return [x, phi(x / 2) / 2]; });
      var tail1 = d1.filter(function (p) { return p[0] >= c; });
      var tail2 = d2.filter(function (p) { return p[0] >= c; });

      var chart = new Sequential.Chart(host, {
        height: 320,
        xLabel: "组合统计量 c", yLabel: "密度",
        xDomain: [-7, 7], yDomain: [0, 0.45],
        xTicks: 7, yTicks: 5,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([-7, 7], [0, 0.45]).axes();

      chart.area(tail2, { color: "var(--series-3)", opacity: 0.18 });
      chart.area(tail1, { color: "var(--series-1)", opacity: 0.22 });
      chart.line(d2, { color: "var(--series-3)", width: 2, dash: "6 4" });
      chart.line(d1, { color: "var(--series-1)", width: 2.2 });
      chart.vline(c, { color: "var(--accent)", dash: "4 3", label: c.toFixed(2) });

      var p1 = 1 - pnorm(c);
      var p2 = 1 - pnorm(c / 2);
      document.getElementById("ch29-read2").innerHTML =
        "在临界值 <strong>" + c.toFixed(2) + "</strong> 处：正确权重的尾概率为 <strong>" +
        (p1 * 100).toFixed(2) + "%</strong>；错误权重的尾概率为 <strong>" +
        (p2 * 100).toFixed(2) + "%</strong>，是前者的 " +
        (p2 / Math.max(p1, 1e-6)).toFixed(1) + " 倍。设计名义水平是 2.5%；" +
        "错误权重下，仅单个组合检验就已经远超名义水平，闭合程序的 FWER 会更高。";
    }
    cIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(function () { init(); });
})();
</script>
```

**读图提示**：

- 正确权重下，曲线是标准正态，$1.96$ 以外的面积正好 $2.5\%$。
- 错误权重下，曲线是 $N(0,2^2)$，同样在 $1.96$ 以外，面积约 $16.35\%$。
- 这不是“稍微保守/激进”的问题，而是把检验水平改了一个数量级；看到 $w_1=w_2=\sqrt2$ 就应当立刻检查 $w_1^2+w_2^2$ 是否等于 1。

---

## 29.3 设计考量：模拟研究

### 29.3.1 模拟设定

原书没有为每位患者生成 PFS 与 OS 时间，而是**直接模拟汇总统计量**。这样做快，而且足够回答“哪种设计在哪些情景下更好”。

对 OS 假定比例风险模型，对数风险比为 $\theta_1,\theta_2$；对 PFS 假定对数风险比为 $\psi_1,\psi_2$。原书特别提醒：由于进展时间与生存时间的关系，很难定义一个联合模型让两个比例风险假定同时精确成立；但只要能把 PFS 数据概括成 $\hat\psi_1,\hat\psi_2$，模拟就可以按“假定的对数风险比”来解释。

大样本近似：基于 $d$ 个事件的标准化的对数秩统计量近似

$$
N\left(\beta\sqrt{d/4},\ 1\right),
$$

其中 $\beta$ 是对数风险比。对治疗 $i$，记Ⅱ期队列中治疗 $i$ 与对照合计的 OS 事件数为 $n_i$，期中时治疗 $i$ 与对照合计的 PFS 事件数为 $m_i$。令 $Y_i$ 为基于期中 PFS 数据的标准化对数秩统计量。则近似有

$$
\begin{pmatrix}
Z_i^{(1)}\\
Y_i
\end{pmatrix}
\sim
N\left(
\begin{pmatrix}
\theta_i\sqrt{n_i/4}\\
\psi_i\sqrt{m_i/4}
\end{pmatrix},
\begin{pmatrix}
1&\rho\\
\rho&1
\end{pmatrix}
\right),
$$

其中 $\rho$ 是同一治疗比较下 OS 与 PFS 对数秩统计量的相关系数。

等分配时，共同对照导致

$$
\operatorname{Corr}(Z_1^{(1)},Z_2^{(1)})=0.5,
\qquad
\operatorname{Corr}(Y_1,Y_2)=0.5.
$$

**完整的四维协方差**：原书没有写出 $\operatorname{Corr}(Z_1^{(1)},Y_2)$ 与 $\operatorname{Corr}(Z_2^{(1)},Y_1)$。本讲的复算按共同对照的 Kronecker 结构取

$$
\operatorname{Corr}(Z_1^{(1)},Y_2)=\operatorname{Corr}(Z_2^{(1)},Y_1)=0.5\rho=0.3.
$$

这是一个**教学假设**；换用其他交叉相关，表 29.1–29.3 的数值会略变，但定性结论不变（问题记录 140）。

**模拟参数**（表 29.1 的设定）：

- Ⅱ 期队列共 300 个 OS 事件，对照 100 个，两个试验组各 100 个，因此 $n_1=n_2=200$。
- 期中时 PFS 事件也是 300 个，对照 100 个，两个试验组各 100 个，因此 $m_1=m_2=200$。
- $\rho=0.6$，$\psi_1=\theta_1$，$\psi_2=\theta_2$。
- $\alpha=0.025$，$w_1=w_2=1/\sqrt2$。
- 选择规则：$i^*=\arg\max_i Y_i$，即选 PFS 对数秩统计量较大的治疗。
- Ⅲ 期新队列的 OS 事件数：原书没有明说。由“非自适应设计共 600 个 OS 事件，与自适应设计总事件数相同”反推，Ⅱ 期 300 个、Ⅲ 期 300 个，因此 $n_2=300$。本讲的复算用 $n_2=300$，表 29.1–29.3 与书中吻合；若取 $n_2=200$ 或 $400$，表 29.2 的 $P(1)$ 会明显偏离（问题记录 140）。

**收益函数**：

$$
P(1)=\Pr\{\text{选治疗 1 且拒绝 }H_1\},\qquad
P(2)=\Pr\{\text{选治疗 2 且拒绝 }H_2\},
$$

$$
E(\text{Gain})=\theta_1P(1)+\theta_2P(2).
$$

“Gain”是一种效用：阳性结果的价值与推荐治疗的效应量成正比。原书强调，这只是**一种**可能的效用；也可以定义其他收益函数。

### 29.3.2 表 29.1：三种交集检验的比较

表 29.1 固定 $\theta_1=0.3$，让 $\theta_2$ 从 $0$ 变到 $0.295$，比较 Pooled、Simes、Dunnett 三种 $Z_{12}^{(1)}$ 构造。每格 100 万次模拟。

**表 29.1（原书，印刷页 546）**

| $\theta_1=\psi_1$ | $\theta_2=\psi_2$ | Pooled $P(1)$ | Simes $P(1)$ | Dunnett $P(1)$ | Pooled $E$ | Simes $E$ | Dunnett $E$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.3 | 0.0 | 0.78 | 0.85 | 0.87 | 0.234 | 0.256 | 0.261 |
| 0.3 | 0.1 | 0.79 | 0.81 | 0.82 | 0.239 | 0.246 | 0.249 |
| 0.3 | 0.2 | 0.69 | 0.69 | 0.69 | 0.238 | 0.238 | 0.239 |
| 0.3 | 0.25 | 0.59 | 0.58 | 0.58 | 0.251 | 0.250 | 0.250 |
| 0.3 | 0.295 | 0.48 | 0.48 | 0.48 | 0.276 | 0.274 | 0.274 |

> **表的读法**：原书表题说表中展示 $P(1)$ 与 $P(2)$，但实际表只有 $P(1)$ 与 $E(\text{Gain})$ 两列；$P(2)$ 没有列出，它的贡献通过 $E(\text{Gain})=\theta_1P(1)+\theta_2P(2)$ 进入最后一列。这是原书表题与表身的轻微不一致，见问题记录 139。

**三个观察**：

1. **Pooled 在 $\theta_2=0$ 时最差**：$P(1)=0.78$，比 Dunnett 的 $0.87$ 低 0.09。合并数据检验对 $H_{12}$ 本身很有效，但它不保证“$H_{12}$ 被拒绝时，$H_1$ 也被拒绝”。若 $Z_{12}^{(1)}$ 很高而 $Z_1^{(1)}$ 不够高，式 (29.2) 过了、式 (29.1) 没过，闭合程序仍然不拒绝 $H_1$。这就是**缺乏相容性**。
2. **$\theta_2$ 接近 $\theta_1$ 时，三种方法几乎一样**：$\theta_2=0.2$ 时都是 $0.69$；$\theta_2=0.295$ 时都是 $0.48$。当两个治疗都有效、效应接近时，合并数据与单治疗检验的结论趋于一致，相容性问题不再突出。
3. **Dunnett 略优于 Simes**：$\theta_2=0$ 时 $0.87$ vs $0.85$，$\theta_2=0.1$ 时 $0.82$ vs $0.81$。这与 Hampson & Jennison (2015)（§26.4 引用）以及 §27.4.3 的 MAMS 研究一致：利用相关结构比只用 Simes 的保守界更有效。

### 交互演示：图 29.3　三种交集检验的 $P(1)$ 与 $E(\text{Gain})$

```html
<script src="assets/ch29-data.js"></script>
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 29.3　三种交集检验的 $P(1)$ 与 $E(\text{Gain})$</p>
    <p class="viz-sub">数据为原书表 29.1（每格 100 万次模拟，印刷页 546）。切换指标与 $\theta_2$，比较 Pooled、Simes、Dunnett。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch29-m291">指标</label>
        <select id="ch29-m291">
          <option value="P1" selected>$P(1)$</option>
          <option value="E">$E(\text{Gain})$</option>
        </select>
      </div>
      <div class="ctl">
        <label for="ch29-th291">$\theta_2$</label>
        <select id="ch29-th291">
          <option value="0" selected>0.000</option>
          <option value="1">0.100</option>
          <option value="2">0.200</option>
          <option value="3">0.250</option>
          <option value="4">0.295</option>
        </select>
      </div>
    </div>
    <div id="ch29-fig3"></div>
    <div class="viz-readout prose" id="ch29-read3"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Pooled</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>Simes</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>Dunnett</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ch29-fig3");
    var metric = document.getElementById("ch29-m291");
    var thSel = document.getElementById("ch29-th291");
    var D = window.CH29;
    if (!host || !metric || !thSel || !D || !window.Sequential) return;

    function draw() {
      var panel = host.closest("[data-viz]");
      if (panel) panel.__redraw = draw;
      var key = metric.value;
      var idx = +thSel.value;
      var T = D.table291;
      var series = [
        { name: "Pooled", vals: T.pooled[key], color: "var(--series-1)" },
        { name: "Simes", vals: T.simes[key], color: "var(--series-2)" },
        { name: "Dunnett", vals: T.dunnett[key], color: "var(--series-3)" }
      ];
      var all = [];
      series.forEach(function (s) { all = all.concat(s.vals); });
      var ymax = Math.max.apply(null, all) * 1.18;
      if (key === "P1") ymax = Math.max(ymax, 0.2);

      var chart = new Sequential.Chart(host, {
        height: 330,
        xLabel: "θ2（对数风险比）", yLabel: key === "P1" ? "P(1)" : "E(Gain)",
        xDomain: [-0.5, 4.5], yDomain: [0, ymax],
        xTicks: 5, yTicks: 5,
        xTickValues: [0, 1, 2, 3, 4],
        xFormat: function (v) {
          var t = T.theta2[Math.round(v)];
          return t === 0 ? "0" : t.toFixed(3).replace(/0+$/, "").replace(/\.$/, "");
        },
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([-0.5, 4.5], [0, ymax]).axes();

      for (var i = 0; i < T.theta2.length; i++) {
        series.forEach(function (s, j) {
          var x = i - 0.30 + j * 0.20;
          var val = s.vals[i];
          chart.rect(x, 0, 0.18, val, { color: s.color, opacity: 0.88, radius: 1 });
          if (i === idx) {
            chart.label(x + 0.09, val, val.toFixed(key === "P1" ? 2 : 3), {
              anchor: "middle", dy: -5, color: s.color
            });
          }
        });
      }
      chart.vline(idx, { color: "var(--line-strong)", dash: "2 4" });

      document.getElementById("ch29-read3").innerHTML =
        "在 θ2 = <strong>" + T.theta2[idx].toFixed(3) + "</strong> 处：" +
        "Pooled " + (key === "P1" ? "P(1)" : "E(Gain)") + " = <strong>" + series[0].vals[idx].toFixed(3) + "</strong>；" +
        "Simes = <strong>" + series[1].vals[idx].toFixed(3) + "</strong>；" +
        "Dunnett = <strong>" + series[2].vals[idx].toFixed(3) + "</strong>。" +
        (idx === 0
          ? " 两个治疗效应相差最大时，合并数据检验的相容性最差，Pooled 明显落后。"
          : (idx === 2
            ? " 两个治疗都有效且效应接近时，三种方法几乎重合；相容性问题不再突出。"
            : " 随着 θ2 接近 θ1，三列差距缩小。"));
    }
    metric.addEventListener("change", draw);
    thSel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(function () { init(); });
})();
</script>
```

**读图提示**：

- 把指标切到 $E(\text{Gain})$，Pooled 在 $\theta_2=0$ 处仍然最低（0.234 vs 0.261），因为 $P(1)$ 低。
- 把 $\theta_2$ 拉到 $0.2$，三根柱几乎一样高；这说明“Pooled 差”不是因为它检验 $H_{12}$ 的能力差，而是因为它在 $H_1$ 与 $H_{12}$ 之间缺乏相容性。
- 在 $\theta_2=0.25$ 与 $0.295$，Simes 与 Dunnett 的 $P(1)$ 略低于 Pooled，$E(\text{Gain})$ 的排序也随之变化；不要只看 $P(1)$，还要看 $E(\text{Gain})$ 中 $\theta_2$ 的权重。

### 29.3.3 表 29.2：自适应 vs 非自适应

非自适应设计（原书图 29.3）：整个试验期间患者在三臂之间随机，最终分析时做闭合检验。为了公平比较，非自适应设计也使用 Dunnett 检验，并保持**相同的 600 个 OS 事件**。等分配下，每个比较有 400 个事件，$Z_i\sim N(10\theta_i,1)$。

非自适应的成功概率定义为

$$
P(1)=\Pr\{\hat\theta_1>\hat\theta_2\ \text{且}\ H_1\ \text{被拒绝}\},
$$

$$
P(2)=\Pr\{\hat\theta_2>\hat\theta_1\ \text{且}\ H_2\ \text{被拒绝}\}.
$$

若两个 $H$ 都被拒绝，选择观测效应量较大的治疗用于注册和上市；这正是 $P(1),P(2)$ 中 $\hat\theta_1>\hat\theta_2$ 与 $\hat\theta_2>\hat\theta_1$ 的来源。

**表 29.2（原书，印刷页 547）**

| $\theta_1$ | $\theta_2$ | 非自适应 $P(1)$ | 非自适应 $P(2)$ | 非自适应 $E$ | 自适应 $P(1)$ | 自适应 $P(2)$ | 自适应 $E$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.3 | 0.0 | 0.78 | 0.00 | 0.235 | 0.87 | 0.00 | 0.261 |
| 0.3 | 0.1 | 0.78 | 0.01 | 0.234 | 0.82 | 0.02 | 0.249 |
| 0.3 | 0.2 | 0.70 | 0.12 | 0.234 | 0.69 | 0.16 | 0.239 |
| 0.3 | 0.25 | 0.60 | 0.25 | 0.244 | 0.58 | 0.30 | 0.250 |
| 0.3 | 0.295 | 0.47 | 0.43 | 0.267 | 0.48 | 0.45 | 0.274 |

**怎么读**：

- $\theta_2=0$：自适应 $P(1)=0.87$ vs 非自适应 $0.78$，$E=0.261$ vs $0.235$。自适应明显更好：它把 Ⅲ 期资源集中到唯一有效的治疗上。
- $\theta_2=0.1$：自适应 $P(1)=0.82$ vs $0.78$，$P(2)=0.02$ vs $0.01$，$E=0.249$ vs $0.234$。自适应仍占优。
- $\theta_2=0.2$：自适应 $P(1)=0.69$ **低于**非自适应 $0.70$，但 $P(2)=0.16$ **高于** $0.12$，$E=0.239$ vs $0.234$。自适应可能选错治疗，但它给了第二个治疗一次机会；$E(\text{Gain})$ 仍然略高。
- $\theta_2=0.25$：同样，自适应 $P(1)$ 更低（0.58 vs 0.60），$P(2)$ 更高（0.30 vs 0.25），$E$ 更高（0.250 vs 0.244）。
- $\theta_2=0.295$：两个治疗几乎一样好，自适应 $P(1)=0.48$、$P(2)=0.45$，非自适应 $0.47$、$0.43$，$E=0.274$ vs $0.267$。自适应仍略优。

> **作者观点**：原书用这张表说明，自适应设计的价值不一定是“提高 $P(1)$”。当两个治疗接近时，它可能选错，但它把 Ⅲ 期集中在“被选中的那个”上，并让另一个治疗也有机会被选中；从 $E(\text{Gain})$ 看，这种“选择期权”仍然有价值。

**教学补充：非自适应的 0.78 从哪里来？** 600 个事件三等分，每个比较 400 个事件，$Z_1\sim N(3.0,1)$。Dunnett 的临界值（两个治疗、相关 0.5、单侧 0.025）约为 $2.21$，所以

$$
\Pr\{Z_1\ge2.21\}=\Phi(3.0-2.21)=\Phi(0.79)\approx0.785,
$$

与表中的 $0.78$ 吻合。自适应设计的组合检验名义临界值是 $1.96$，但还要过交集检验 (29.2)，且选择可能出错；两个因素把 $P(1)$ 从“理论上的 0.92”拉回到 $0.87$。

### 交互演示：图 29.4　自适应与非自适应的 $P(1)$、$P(2)$、$E(\text{Gain})$

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 29.4　自适应与非自适应的收益比较</p>
    <p class="viz-sub">数据为原书表 29.2（每格 100 万次模拟，印刷页 547）。切换指标与 $\theta_2$，比较两种设计。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch29-m292">指标</label>
        <select id="ch29-m292">
          <option value="P1" selected>$P(1)$</option>
          <option value="P2">$P(2)$</option>
          <option value="E">$E(\text{Gain})$</option>
        </select>
      </div>
      <div class="ctl">
        <label for="ch29-th292">$\theta_2$</label>
        <select id="ch29-th292">
          <option value="0" selected>0.000</option>
          <option value="1">0.100</option>
          <option value="2">0.200</option>
          <option value="3">0.250</option>
          <option value="4">0.295</option>
        </select>
      </div>
    </div>
    <div id="ch29-fig4"></div>
    <div class="viz-readout prose" id="ch29-read4"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>自适应无缝设计</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>非自适应三臂设计</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ch29-fig4");
    var metric = document.getElementById("ch29-m292");
    var thSel = document.getElementById("ch29-th292");
    var D = window.CH29;
    if (!host || !metric || !thSel || !D || !window.Sequential) return;

    function draw() {
      var panel = host.closest("[data-viz]");
      if (panel) panel.__redraw = draw;
      var key = metric.value;
      var idx = +thSel.value;
      var T = D.table292;
      var ada = T.ada[key], non = T.non[key];
      var ymax = Math.max.apply(null, ada.concat(non)) * 1.18;
      if (key !== "E") ymax = Math.max(ymax, 0.35);

      var chart = new Sequential.Chart(host, {
        height: 330,
        xLabel: "θ2（对数风险比）", yLabel: key === "P1" ? "P(1)" : (key === "P2" ? "P(2)" : "E(Gain)"),
        xDomain: [-0.5, 4.5], yDomain: [0, ymax],
        xTicks: 5, yTicks: 5,
        xTickValues: [0, 1, 2, 3, 4],
        xFormat: function (v) {
          var t = T.theta2[Math.round(v)];
          return t === 0 ? "0" : t.toFixed(3).replace(/0+$/, "").replace(/\.$/, "");
        },
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([-0.5, 4.5], [0, ymax]).axes();

      for (var i = 0; i < T.theta2.length; i++) {
        chart.rect(i - 0.27, 0, 0.22, non[i], { color: "var(--series-1)", opacity: 0.82, radius: 1 });
        chart.rect(i + 0.05, 0, 0.22, ada[i], { color: "var(--series-2)", opacity: 0.88, radius: 1 });
        if (i === idx) {
          chart.label(i - 0.16, non[i], non[i].toFixed(2), { anchor: "middle", dy: -5, color: "var(--series-1)" });
          chart.label(i + 0.16, ada[i], ada[i].toFixed(2), { anchor: "middle", dy: -5, color: "var(--series-2)" });
        }
      }
      chart.vline(idx, { color: "var(--line-strong)", dash: "2 4" });

      var diff = ada[idx] - non[idx];
      document.getElementById("ch29-read4").innerHTML =
        "在 θ2 = <strong>" + T.theta2[idx].toFixed(3) + "</strong> 处，自适应 = <strong>" +
        ada[idx].toFixed(3) + "</strong>，非自适应 = <strong>" + non[idx].toFixed(3) +
        "</strong>，差 " + (diff >= 0 ? "+" : "") + diff.toFixed(3) + "。" +
        (key === "P1" && idx >= 2
          ? " 注意：自适应的 P(1) 可能低于非自适应；它的优势来自 P(2) 与 E(Gain)。"
          : (key === "E" && idx >= 2
            ? " 即使 P(1) 不占优，E(Gain) 仍可能因 P(2) 更高而占优。"
            : ""));
    }
    metric.addEventListener("change", draw);
    thSel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(function () { init(); });
})();
</script>
```

**读图提示**：

- 指标选 $P(1)$：$\theta_2=0.2$ 时自适应反而低于非自适应；不要据此说自适应“更差”。
- 切到 $P(2)$：自适应在 $\theta_2\ge0.2$ 时明显更高；这是“选择期权”的价值。
- 切到 $E(\text{Gain})$：自适应在所有五行都不低于非自适应，尽管差距在 $\theta_2=0.2$ 时只有 0.005。

### 29.3.4 表 29.3：PFS 效应与信息量的敏感性

表 29.2 假设 $\psi_i=\theta_i$（PFS 效应与 OS 效应一样大），且 PFS 事件数固定为 300。现实中这两个条件都未必成立。原书令

$$
\psi_1=\gamma\theta_1,\qquad \psi_2=\gamma\theta_2,
$$

并把期中 PFS 事件数改为 $\xi\times300$。等分配下，每个比较的 PFS 事件数为

$$
m_i=\frac{2}{3}\times\xi\times300=200\xi.
$$

$\gamma$ 衡量 PFS 作为 OS 替代终点的**可靠性**：$\gamma=1$ 表示 PFS 效应与 OS 效应一样大；$\gamma<1$ 表示 PFS 效应被稀释。$\xi$ 衡量期中时 PFS 的**信息量**：$\xi=1$ 是 300 个 PFS 事件；$\xi<1$ 信息更少，选择更不可靠。

固定 $\theta_1=0.3,\theta_2=0.1$。非自适应设计不用 PFS，所以它的 $P(1),P(2),E$ 在所有 $\gamma,\xi$ 下都不变：$0.78,0.01,0.234$。

**表 29.3（原书，印刷页 548）**

| $\gamma$ | $\xi$ | 非自适应 $P(1)$ | 非自适应 $P(2)$ | 非自适应 $E$ | 自适应 $P(1)$ | 自适应 $P(2)$ | 自适应 $E$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.5 | 1.2 | 0.78 | 0.01 | 0.234 | 0.88 | 0.00 | 0.264 |
| 1.2 | 1.1 | 0.78 | 0.01 | 0.234 | 0.86 | 0.01 | 0.258 |
| 1.0 | 1.0 | 0.78 | 0.01 | 0.234 | 0.82 | 0.02 | 0.249 |
| 0.9 | 0.9 | 0.78 | 0.01 | 0.234 | 0.79 | 0.03 | 0.241 |
| 0.8 | 0.8 | 0.78 | 0.01 | 0.234 | 0.76 | 0.04 | 0.231 |
| 0.7 | 0.7 | 0.78 | 0.01 | 0.234 | 0.72 | 0.05 | 0.220 |
| 0.6 | 0.6 | 0.78 | 0.01 | 0.234 | 0.67 | 0.06 | 0.208 |

**交叉点**：在 $\gamma=\xi=0.9$ 时，自适应 $E=0.241>0.234$；在 $0.8$ 时，$0.231<0.234$。所以自适应设计大约需要 **PFS 效应达到 OS 效应的 90%、且 PFS 事件数达到 300 的 90%**，才稳定优于非自适应设计。低于这个水平，选择太不可靠，自适应反而浪费了 Ⅱ 期数据。

> **作者观点**：原书把结论说得很直接：自适应设计要有效，必须满足两个条件——PFS 的治疗效应是 OS 效应的可靠指示；期中时有足够的 PFS 信息来可靠地选择。缺一个，自适应都可能不如简单的非自适应设计。

### 交互演示：图 29.5　$\gamma$ 与 $\xi$ 的敏感性

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 29.5　PFS 效应与信息量的敏感性</p>
    <p class="viz-sub">数据为原书表 29.3（每格 100 万次模拟，印刷页 548）。$\xi=\gamma$（除前两行外）；切换指标，拖动 $\gamma$，观察自适应设计何时输给非自适应。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch29-m293">指标</label>
        <select id="ch29-m293">
          <option value="E" selected>$E(\text{Gain})$</option>
          <option value="P1">$P(1)$</option>
          <option value="P2">$P(2)$</option>
        </select>
      </div>
      <div class="ctl">
        <label for="ch29-g293">$\gamma$ <output id="ch29-g293-out">1.0</output></label>
        <input type="range" id="ch29-g293" min="0" max="6" step="1" value="2">
      </div>
    </div>
    <div id="ch29-fig5"></div>
    <div class="viz-readout prose" id="ch29-read5"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>自适应</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>非自适应</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ch29-fig5");
    var metric = document.getElementById("ch29-m293");
    var gIn = document.getElementById("ch29-g293");
    var gOut = document.getElementById("ch29-g293-out");
    var D = window.CH29;
    if (!host || !metric || !gIn || !D || !window.Sequential) return;

    function draw() {
      var panel = host.closest("[data-viz]");
      if (panel) panel.__redraw = draw;
      var key = metric.value;
      var idx = +gIn.value;
      var T = D.table293;
      var ada = T.ada[key], non = T.non[key];
      var ymax = Math.max.apply(null, ada.concat(non)) * 1.15;
      if (key === "P1") ymax = Math.max(ymax, 0.3);
      if (key === "P2") ymax = Math.max(ymax, 0.2);

      var chart = new Sequential.Chart(host, {
        height: 330,
        xLabel: "γ（PFS 效应 / OS 效应）", yLabel: key === "P1" ? "P(1)" : (key === "P2" ? "P(2)" : "E(Gain)"),
        xDomain: [0.55, 1.55], yDomain: [0, ymax],
        xTicks: 5, yTicks: 5,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([0.55, 1.55], [0, ymax]).axes();

      // sort ascending for line drawing
      var order = T.gamma.map(function (g, i) { return i; }).sort(function (a, b) { return T.gamma[a] - T.gamma[b]; });
      var ptsA = order.map(function (i) { return [T.gamma[i], ada[i]]; });
      var ptsN = order.map(function (i) { return [T.gamma[i], non[i]]; });

      chart.line(ptsN, { color: "var(--series-1)", width: 2, dash: "6 4" });
      chart.line(ptsA, { color: "var(--series-2)", width: 2.4 });
      chart.dots(ptsA, { color: "var(--series-2)", r: 3.6 });
      chart.dots([[T.gamma[idx], ada[idx]]], { color: "var(--series-2)", r: 6 });
      chart.vline(T.gamma[idx], { color: "var(--accent)", dash: "4 3", label: "γ=" + T.gamma[idx].toFixed(1) });

      var diff = ada[idx] - non[idx];
      document.getElementById("ch29-read5").innerHTML =
        "在 γ = <strong>" + T.gamma[idx].toFixed(1) + "</strong>、ξ = <strong>" +
        T.xi[idx].toFixed(1) + "</strong> 处：自适应 = <strong>" + ada[idx].toFixed(3) +
        "</strong>，非自适应 = <strong>" + non[idx].toFixed(3) + "</strong>，差 " +
        (diff >= 0 ? "+" : "") + diff.toFixed(3) + "。" +
        (key === "E"
          ? (diff >= 0 ? " 自适应仍占优。" : " 自适应已经输给非自适应；PFS 太弱或信息太少时，选择不可靠。")
          : "");
    }
    metric.addEventListener("change", draw);
    gIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(function () { init(); });
})();
</script>
```

**读图提示**：

- 指标保持 $E(\text{Gain})$，把 $\gamma$ 从 $1.5$ 拉到 $0.6$：自适应曲线从 $0.264$ 降到 $0.208$，在 $\gamma=0.8$ 附近穿过非自适应的 $0.234$。
- 两条曲线在 $\gamma=1.5$ 处差距最大（0.264 vs 0.234），在 $\gamma=0.6$ 处反向（0.208 vs 0.234）。
- 注意 $\xi$ 不是独立变化的：表 29.3 让 $\xi=\gamma$（前两行是 $\xi=1.2,1.1$）。现实设计可以分别设定 $\gamma$ 与 $\xi$；这张表只考察“PFS 效应与信息量同时变好/变坏”的路径。

---

## 29.4 规划过程

### 29.4.1 关于模拟的一般性评述

规划这类试验的最大困难是：**决定自适应设计是否优于非自适应设计的参数是未知的**。研究者必须判断哪些情景最可能出现，并在多数情景下比较两种设计。评判标准（收益函数、效用）也要事先定好。

原书讨论了第三种选项：一开始就选定一个试验治疗，做“该治疗 vs 对照”的两臂试验。在贝叶斯决策框架下，如果先验分布准确反映了研究者对 $(\theta_1,\theta_2)$ 的信念，这个选项可能更优。但原书提醒：还要考虑两种试验治疗中**可能导致因安全性终止的不良事件**的相对风险；同时纳入两个治疗的设计，对这类意外有更多保护。换句话说，保留两个治疗不是“免费”的，但它买了一份安全性保险。

关于模拟方法：直接模拟汇总统计量很快；更彻底的做法是为每位患者生成进展时间与死亡时间，做真正的生存分析。原书的观点是，只要数据生成过程的重要方面被建模，简单的汇总模拟就足以识别关键因素。对规划阶段来说，速度很重要，因为要跑很多情景。

### 29.4.2 IDMC、防火墙与 GATSBY 的实际执行

当试验过程中要做“选哪个治疗组”这样的决策时，任务落在**独立数据监查委员会**（IDMC）身上。原书强调：必须事先写清楚决策规则。一旦 IDMC 看了试验数据，防火墙就立起来了；此时再问“到底应该以药代动力学为主，还是以 PFS 为主”已经太晚。申办方与 IDMC 的**启动会议**（在任何数据被看到之前）是解决这些问题的理想时机。

GATSBY 的实际执行（原书 §29.4，印刷页 549）：

- Ⅱ 期：2012 年 9 月 3 日至 2013 年 10 月 14 日，高剂量 70 例、低剂量 75 例、对照 37 例，共 182 例；随机比例 $2:2:1$。
- 2013 年 10 月 14 日期中分析：IDMC 基于 OS、PFS 与安全性等全部信息，选择**低剂量**进入 Ⅱ 期。
- Ⅲ 期：另入组低剂量 153 例、对照 80 例，共 233 例。
- 2015 年 6 月最终分析：OS 阴性，低剂量相对对照无显著获益；PFS 作为次要疗效终点，结果一致。

> **作者观点**：GATSBY 的阴性结果引出一个问题：试验是否本可以提前终止？原书说，IDMC 通常会定期开会审查安全性数据，因此在试验过程中若干次考虑一条**无效停止**规则并不困难。注意：无效停止不会膨胀Ⅰ类错误；它影响的是功效，而不是检验水平。

**教学补充：2:2:1 的算术**。182 例按 $2:2:1$ 分配，理论上是 $72.8/72.8/36.4$；实际 $70/75/37$，与理论值非常接近。Ⅲ 期的 $153:80$ 约等于 $1.91:1$，不是精确的 $2:1$；实际试验的分配比例可能因时间、中心与供应而略有变化。不要用实际比例反推“设计比例一定没变”。

---

## 29.5 文献与注释

原书 §29.5 的几条线索：

- **Koenig et al. (2008)**：带治疗选择的自适应 Dunnett 检验，用条件错误进路（§23.6）合并阶段数据。
- **Irle & Schäfer (2012)**：针对生存数据的条件错误方法，目的是克服 §29.2.2 的偏倚。但生存数据下“未来事件的条件概率”很难算：计算这个概率时，最终事件数与对数风险比的信息量还未知。
- **Jenkins, Stone & Jennison (2011)**：带预定权重的组合检验，避开“最终事件数未知”的问题；本章的队列划分就来自这里。
- **Magirr, Jaki, Koenig & Posch (2016)**：指出自适应分析中重新评估样本量时，上述方法可能漏掉相当一部分已观测事件；提出纳入所有事件时间的替代检验。
- **Friede et al. (2011)**：多发性硬化试验，短期终点是 1 年时的 MRI 指标，长期终点是 3 年时的 EDSS 评分。治疗选择基于短期应答；作出选择时，部分患者只有短期应答，但之后会提供长期应答。由于短期与长期相关，被选治疗的患者长期结果容易偏正。他们采用与 Jenkins–Stone–Jennison 类似的队列组合检验。

> **教学补充**：Friede et al. 的例子说明，这套“短期选择 + 长期确证”的结构不限于生存终点。只要短期与长期终点相关、且同一批患者同时贡献两者，就需要同样的队列划分与固定随访条件。

---

## 案例

### 案例 29.1　GATSBY 的两阶段样本量与随机比例

GATSBY Ⅱ 期共 182 例，随机比例 $2:2:1$。理论上三组分别为

$$
182\times\frac{2}{5}=72.8,\qquad
182\times\frac{2}{5}=72.8,\qquad
182\times\frac{1}{5}=36.4.
$$

实际为高剂量 70、低剂量 75、对照 37，与理论值非常接近。Ⅲ 期另入组 153 例低剂量与 80 例对照，共 233 例；全试验共 $182+233=415$ 例。

这个案例说明两点：

1. **实际随机比例可以与设计比例略有偏差**，不要用实际数反推设计数。
2. **Ⅱ 期的样本量只占总样本量的一部分**；自适应设计的“无缝”在于两阶段共享同一个试验框架与对照，而不是把 Ⅱ 期数据丢掉。

### 案例 29.2　表 29.1 的相容性算术

在 $\theta_2=0$ 时：

- Pooled $P(1)=0.78$，Dunnett $P(1)=0.87$；差 $0.09$。
- 因为 $\theta_1=0.3$，$E(\text{Gain})$ 的差约为 $0.3\times0.09=0.027$；表中 $0.261-0.234=0.027$，吻合。

这 $0.09$ 不是“Pooled 检验 $H_{12}$ 的能力差”，而是“Pooled 拒绝了 $H_{12}$，但没能同时拒绝 $H_1$”的概率。换句话说，**合并数据检验的损失来自闭合程序的相容性，而不是来自 $H_{12}$ 检验本身**。

在 $\theta_2=0.2$ 时，三种方法都是 $0.69$。因为两个治疗都有效、效应接近，$H_{12}$ 被拒绝时 $H_1$ 或 $H_2$ 通常也被拒绝，相容性不再卡住程序。

### 案例 29.3　表 29.2 的 $E(\text{Gain})$ 分解

在 $\theta_2=0.1$：

- 自适应：$E=0.3\times0.82+0.1\times0.02=0.246+0.002=0.248$。
- 非自适应：$E=0.3\times0.78+0.1\times0.01=0.234+0.001=0.235$。
- 差 $0.013$：其中 $P(1)$ 的贡献约 $0.3\times0.04=0.012$，$P(2)$ 的贡献约 $0.1\times0.01=0.001$。

在 $\theta_2=0.295$：

- 自适应：$E=0.3\times0.48+0.295\times0.45=0.144+0.13275=0.27675$（表中 $0.274$，舍入）。
- 非自适应：$E=0.3\times0.47+0.295\times0.43=0.141+0.12685=0.26785$（表中 $0.267$）。
- 差约 $0.009$：$P(1)$ 的贡献很小，主要来自 $P(2)$ 更高。

这张表的教学价值在于：**不要只盯 $P(1)$**。自适应设计在 $\theta_2$ 较大时可能“选错”，但它给了第二个治疗机会；$E(\text{Gain})$ 把两个治疗的效应都算进去，才看出自适应仍略优。

### 案例 29.4　PFS 失败情景：$\gamma=\xi=0.6$

此时 $\psi_1=0.18,\psi_2=0.06$，PFS 事件数 $m=200\times0.6=120$。选择统计量 $Y_i$ 的均值约为

$$
0.18\sqrt{120/4}=0.986,\qquad
0.06\sqrt{120/4}=0.329.
$$

两者相差 $0.657$，而 $Y_1-Y_2$ 的标准差约为 $\sqrt{2(1-0.5)}=1$。所以“选对”的概率只有约 $\Phi(0.657)\approx0.74$，远低于 $\gamma=1$ 时的可靠性。选错后，Ⅲ 期把资源集中在较差的治疗上，$P(1)$ 降到 $0.67$，$E(\text{Gain})$ 降到 $0.208$，低于非自适应的 $0.234$。

这个案例说明：**自适应设计的收益不是无条件的**。PFS 与 OS 的关联太弱，或期中 PFS 信息太少，选择就会变成“掷硬币”，自适应反而浪费了Ⅱ期数据。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 29.1　假设与闭合程序</div>
<p>写出 $H_1,H_2,H_{12}$，并说明：当治疗 $i^*$ 被选入 Ⅲ 期时，闭合程序拒绝 $H_{i^*}$ 需要哪两个检验同时阳性？为什么缺一不可？</p>
<details><summary>展开答案</summary>
<div><p>$H_1:\theta_1\le0$，$H_2:\theta_2\le0$，$H_{12}:\theta_1\le0$ 且 $\theta_2\le0$。拒绝 $H_{i^*}$ 需要 (29.1) 与 (29.2) 同时成立：前者是 $H_{i^*}$ 自身的组合检验，后者是交集假设 $H_{12}$ 的组合检验。闭合程序要求“所有含 $i^*$ 的假设都被拒绝”；含 $i^*$ 的只有 $H_{i^*}$ 与 $H_{12}$，所以两个都要过。只过 (29.1) 说明所选治疗自身显著，但交集假设没被拒绝，闭合程序不承认 $H_{i^*}$ 被拒绝。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 29.2　朴素切法的偏倚</div>
<p>在“按分析时点切”的方案中，为什么 $Z_{i^*}^{(2)}$ 在 $H_{12}$ 下不再是 $N(0,1)$？请用 PFS 与 OS 的相关性解释。</p>
<details><summary>展开答案</summary>
<div><p>因为 $Z_{i^*}^{(2)}$ 包含Ⅱ期患者在期中之后继续随访的 OS。$i^*$ 是按 PFS 选的；PFS 与 OS 正相关，所以被选中的 $i^*$ 组的后续 OS 也倾向于更好。即使 $\theta_{i^*}=0$，给定Ⅱ期数据后，这部分 OS 对对数秩统计量的贡献也偏正，条件均值大于 0。于是 $Z_{i^*}^{(2)}$ 的条件分布不是 $N(0,1)$，组合检验的Ⅰ类错误可能膨胀。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 29.3　队列划分</div>
<p>写出队列 1 与队列 2 的定义，并说明 $Z_1^{(1)},Z_2^{(1)},Z_{12}^{(1)},Z_{i^*}^{(2)},Z_{12}^{(2)}$ 分别用哪些患者的数据。附加的固定随访条件是什么？</p>
<details><summary>展开答案</summary>
<div><p>队列 1 是Ⅱ期入组患者；队列 2 是Ⅲ期入组患者。$Z_1^{(1)}$ 与 $Z_2^{(1)}$ 用队列 1 的**全部 OS**（期中前与期中后，随访到固定日历时间或固定事件数），分别比较治疗 1、2 与对照；$Z_{12}^{(1)}$ 由这两个统计量用 Simes 或 Dunnett 构造；$Z_{i^*}^{(2)}$ 用队列 2 中 $i^*$ 与对照的 OS；$Z_{12}^{(2)}=Z_{i^*}^{(2)}$。固定随访条件：队列 1 的全部受试者（两个试验组与对照）随访到预先固定的日历时间，或随访到固定数目的事件；随访时长不能依赖期中看到的 OS/PFS。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 29.4　Simes 交集检验</div>
<p>设 $z_1^{(1)}=2.0$，$z_2^{(1)}=1.0$。用 Simes 方法计算 $P_{12}^{(1)}$ 与 $Z_{12}^{(1)}$。</p>
<details><summary>展开答案</summary>
<div><p>$P_1=1-\Phi(2.0)=0.02275$，$P_2=1-\Phi(1.0)=0.15866$。$2\min(P_1,P_2)=0.0455$，$\max(P_1,P_2)=0.15866$，所以 $P_{12}=\min(0.0455,0.15866)=0.0455$。$Z_{12}=\Phi^{-1}(1-0.0455)=\Phi^{-1}(0.9545)\approx1.690$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 29.5　Dunnett 交集检验</div>
<p>仍设 $z_1=2.0,z_2=1.0$，相关 $\rho=0.5$。用 Dunnett 方法计算 $P_{12}=\Pr\{\max(Z_1,Z_2)>2.0\}$ 与 $Z_{12}$，并与练习 29.4 比较。</p>
<details><summary>展开答案</summary>
<div><p>$\max(z_1,z_2)=2.0$。$P_{12}=1-\Phi_2(2.0,2.0;0.5)$。二维正态计算得 $\Phi_2(2,2;0.5)=0.95855$，所以 $P_{12}=0.04145$，$Z_{12}=\Phi^{-1}(0.95855)=1.734$。Dunnett 的 P 值比 Simes 的 $0.0455$ 小，$Z_{12}$ 更大；这是利用了 $0.5$ 相关的结果，因此在同一数据下更容易通过交集检验。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 29.6　合并数据的相容性反例</div>
<p>构造一个例子：合并数据检验拒绝了 $H_{12}$，但 $H_1$ 没有被拒绝，因此闭合程序不拒绝 $H_1$。说明这与“合并检验对 $H_{12}$ 最有效”是否矛盾。</p>
<details><summary>展开答案</summary>
<div><p>例如 $z_1=1.5,z_2=1.5$，合并统计量 $z_{12}=2.2$。若 $H_{12}$ 的临界值是 $1.96$，则 $H_{12}$ 被拒绝；但 $z_1,z_2$ 都小于 $1.96$，$H_1,H_2$ 都不被拒绝。闭合程序要求 $H_1$ 与 $H_{12}$ 同时被拒绝，所以 $H_1$ 最终不被拒绝。这不矛盾：合并检验对 $H_{12}$ 本身可能很有效，但它与 $H_1,H_2$ 的检验不相容（not consonant）；闭合程序要的是“同时阳性”，不是“交集阳性”。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 29.7　权重笔误</div>
<p>原书写 $w_1=w_2=\sqrt2$。验证它是否满足 $w_1^2+w_2^2=1$；若不满足，计算错误权重下单个组合检验在 $1.96$ 处的Ⅰ类错误，并给出正确权重。</p>
<details><summary>展开答案</summary>
<div><p>$(\sqrt2)^2+(\sqrt2)^2=2+2=4\ne1$。错误权重下 $C=\sqrt2(Z_1+Z_2)$，若 $Z_1,Z_2$ 独立标准正态，则 $C\sim N(0,4)$。$\Pr\{C\ge1.96\}=\Pr\{N(0,1)\ge0.98\}=0.1635$。正确权重是 $w_1=w_2=1/\sqrt2$，此时 $C\sim N(0,1)$，$\Pr\{C\ge1.96\}=0.025$。本讲模拟还给出：错误权重下闭合程序的 $P(1)+P(2)\approx0.152$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 29.8　表 29.1 的模式</div>
<p>解释：为什么 $\theta_2=0$ 时 Pooled 的 $P(1)$ 明显低于 Dunnett，而 $\theta_2=0.2$ 时两者几乎相同？</p>
<details><summary>展开答案</summary>
<div><p>$\theta_2=0$ 时只有一个治疗有效。合并数据检验把两个试验组合并，有效治疗被无效治疗“稀释”；它可能拒绝 $H_{12}$，但 $Z_1$ 或 $Z_2$ 不够大，式 (29.1) 不过，闭合程序不拒绝 $H_1$。Dunnett 直接看 $\max(Z_1,Z_2)$，与 $H_1,H_2$ 更相容，所以 $P(1)$ 更高。$\theta_2=0.2$ 时两个治疗都有效、效应接近，合并检验与单治疗检验的结论趋于一致，三种方法都约 $0.69$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 29.9　$E(\text{Gain})$ 的计算</div>
<p>用表 29.2 的数值，计算 $\theta_2=0.1$ 与 $\theta_2=0.295$ 时自适应与非自适应的 $E(\text{Gain})$，并分解差异来源。</p>
<details><summary>展开答案</summary>
<div><p>$\theta_2=0.1$：自适应 $0.3\times0.82+0.1\times0.02=0.248$；非自适应 $0.3\times0.78+0.1\times0.01=0.235$；差 $0.013$，主要来自 $P(1)$（约 $0.012$）。$\theta_2=0.295$：自适应 $0.3\times0.48+0.295\times0.45=0.27675$；非自适应 $0.3\times0.47+0.295\times0.43=0.26785$；差约 $0.009$，主要来自 $P(2)$（约 $0.006$）与 $P(1)$（约 $0.003$）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 29.10　PFS 太弱</div>
<p>当 $\gamma=\xi=0.7$ 时，自适应与非自适应哪个 $E(\text{Gain})$ 更高？为什么？</p>
<details><summary>展开答案</summary>
<div><p>自适应 $E=0.3\times0.72+0.1\times0.05=0.221$（表中 $0.220$）；非自适应 $0.234$。非自适应更高。因为 PFS 效应只有 OS 的 $70\%$，且 PFS 事件只有 $210$ 个，选择统计量 $Y_i$ 的差异小、噪声大，选错概率上升；Ⅲ 期可能集中在较差的治疗上，自适应优势消失。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 29.11　Ⅲ 期事件数</div>
<p>原书说自适应与非自适应设计总 OS 事件数相同（600），Ⅱ 期队列有 300 个 OS 事件。由此推断 Ⅲ 期每个比较的 OS 事件数 $n_2$，并说明这个数在复现表 29.2 时的作用。</p>
<details><summary>展开答案</summary>
<div><p>总事件 600，Ⅱ 期 300，所以 Ⅲ 期新队列 300 个事件。若Ⅲ期在所选治疗与对照之间等分配，每个比较有 300 个事件，即 $n_2=300$。用 $n_2=300$ 的模拟复现表 29.2 的 $P(1)\approx0.82$（$\theta_2=0.1$）；若用 $n_2=200$，$P(1)$ 会偏低，若用 $n_2=400$，会偏高。原书没有明说 $n_2$，见问题记录 140。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 29.12　如果 PFS 与 OS 不相关</div>
<p>若 $\rho=0$，自适应设计的选择还有信息吗？$E(\text{Gain})$ 会怎样变化？</p>
<details><summary>展开答案</summary>
<div><p>若 $\rho=0$，PFS 统计量 $Y_i$ 与 OS 统计量 $Z_i$ 独立；按 PFS 选择对 OS 没有信息，选择相当于随机挑一个治疗（或按噪声挑）。自适应设计的 $P(1),P(2)$ 会下降，$E(\text{Gain})$ 可能低于非自适应。自适应设计的收益依赖于 PFS 与 OS 的正相关，以及 PFS 效应能可靠反映 OS 效应；$\rho=0$ 时这两个条件都不成立。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 29.13　IDMC 防火墙</div>
<p>哪些决策必须在 IDMC 看到数据之前写清楚？如果看完数据再讨论，会有什么问题？</p>
<details><summary>展开答案</summary>
<div><p>至少包括：选择规则（按 PFS、PK、安全性还是综合判断）、选择时点、主要与次要终点、随机比例、样本量与事件数、无效停止规则、平局/不确定时的处理、谁有权做最终决定。IDMC 一旦看到数据，防火墙就立起来；此时再讨论规则，等于用数据定规则，会破坏试验的完整性，也可能引入操作偏倚。启动会议是写清这些规则的最佳时机。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 29.14　GATSBY 的随机比例</div>
<p>GATSBY Ⅱ 期 182 例，按 $2:2:1$ 随机。理论三组人数是多少？实际 70/75/37 是否明显偏离？Ⅲ 期 153:80 是否等于 $2:1$？</p>
<details><summary>展开答案</summary>
<div><p>理论值为 $72.8/72.8/36.4$；实际 $70/75/37$ 很接近，差异在随机波动范围内。Ⅲ 期 $153:80=1.9125:1$，不是精确的 $2:1$；实际分配可能因时间、中心、供应等因素略有变化。不要用实际比例反推设计比例。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 29.15　无效停止与阳性停止</div>
<p>为什么本设计允许无效停止，却不允许期中阳性停止？无效停止会不会膨胀Ⅰ类错误？</p>
<details><summary>展开答案</summary>
<div><p>阳性停止需要知道 $Z_1^{(1)},Z_2^{(1)}$，但它们要等队列 1 的 OS 随访完成才算得出来；期中时 OS 信息太少，阳性提前停止几乎不可能，而且会破坏队列划分的固定随访条件。无效停止只会在治疗看起来很差时停止，不会增加“错误拒绝真原假设”的机会，因此不膨胀Ⅰ类错误；但它会降低功效，规则必须预先设定并评估。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 自适应无缝 Ⅱ/Ⅲ 期设计 | adaptive seamless Phase II/III design (ASD) | Ⅱ 期选择治疗、Ⅲ 期确证，共享试验框架 |
| 总生存 | overall survival (OS) | 随机化到全因死亡的时间 |
| 无进展生存 | progression-free survival (PFS) | 随机化到进展或死亡先发生者的时间 |
| 中间终点 | intermediate endpoint | 期中用于选择的短期终点，如 PFS |
| 长期终点 | long-term endpoint | 最终确证终点，如 OS |
| 比例风险模型 | proportional hazards model | 风险比不随时间变化 |
| 风险比 | hazard ratio | $\lambda=e^\theta$ |
| 对数风险比 | log hazard ratio | 本章的 $\theta_i$ |
| 对数秩统计量 | log-rank statistic | 比较生存分布的标准统计量 |
| 事件数 | event count | 对数秩信息量的主要来源 |
| 删失 | censoring | 未观察到事件的时间 |
| 闭合检验程序 | closed testing procedure (CTP) | 通过交集假设控制 FWER |
| 交集假设 | intersection hypothesis | $H_{12}:\theta_1\le0$ 且 $\theta_2\le0$ |
| 族错误率 | family-wise error rate (FWER) | 至少一个真原假设被拒绝的概率 |
| 加权反正态组合检验 | weighted inverse normal combination test | $w_1Z^{(1)}+w_2Z^{(2)}$ |
| 分阶段 Z 值 | stage-wise Z-value | 各阶段、各假设的标准化统计量 |
| 队列 | cohort | 按入组时期划分的患者群 |
| 数据划分 | data partition | 决定哪些数据进入哪个 $Z$ |
| 选择偏倚 | selection bias | 选“看起来更好”的治疗带来的偏倚 |
| 相容性 | consonance | 交集检验与元素检验结论一致 |
| Simes 检验 | Simes test | 基于排序 P 值的交集检验 |
| Dunnett 检验 | Dunnett test | 利用共同对照相关结构的检验 |
| 合并数据分析 | pooled analysis | 把试验组合并后与对照比较 |
| 收益 / 效用 | gain / utility | 阳性结果的价值函数 |
| 独立数据监查委员会 | independent data monitoring committee (IDMC) | 负责期中决策的独立机构 |
| 防火墙 | firewall | 看过数据后不再与申办方讨论规则 |
| 无效停止 | futility stopping | 治疗不太可能成功时提前停止 |
| 日历时间 | calendar time | 固定随访时点的一种锚 |
| 随机分配比例 | randomization ratio | 如 $2:2:1$ |
| 替代终点 | surrogate endpoint | 用来推断长期效果的短期终点 |
| 治疗选择 | treatment selection | 期中从多个治疗中选一个 |
| 确证性分析 | confirmatory analysis | 最终检验主要假设的分析 |
| 固定随访 | fixed follow-up | 随访时长预先固定，不依赖期中数据 |

## 易错点

1. **把 OS 与 PFS 混为一谈**。OS 是最终确证终点，PFS 是期中选择依据；两者的角色、成熟度与偏倚结构都不同。
2. **以为期中可以用 OS 做选择**。期中 OS 事件太少，选择会极不稳定；原书用 PFS/PK/安全性。
3. **按分析时点切数据**。这会让Ⅱ期患者的期中后 OS 进入 $Z^{(2)}$，而他们的 PFS 已经参与了选择，造成正偏倚。
4. **以为“按队列切”就够了**。还必须固定队列 1 的随访时长/事件数；否则 $Z^{(1)}$ 的分布仍会被期中结果污染。
5. **让随访时长依赖期中结果**。即使按队列切，这也会破坏 $Z^{(1)}$ 的零分布。
6. **把 $Z_{12}^{(2)}$ 当成独立的新数据**。它等于 $Z_{i^*}^{(2)}$，但只有在队列 2 是新患者时才独立。
7. **只检查 (29.1)，不检查 (29.2)**。闭合程序要求两个都阳性；只过 (29.1) 不能拒绝 $H_{i^*}$。
8. **Simes 公式写错**。应是 $\min\{2\min(P_1,P_2),\max(P_1,P_2)\}$，不是简单的 $2\min$。
9. **Dunnett 相关用 0 或 1**。等分配、共同对照下是 $0.5$；事件数不等时要按实际事件数估计。
10. **以为合并数据检验“最有效”所以最好**。它对 $H_{12}$ 本身有效，但与 $H_1,H_2$ 缺乏相容性，闭合程序中可能吃亏。
11. **把“相容性”与“多重性控制”混为一谈**。相容性不是 FWER；它影响的是闭合程序把交集拒绝转化为元素拒绝的能力。
12. **照抄 $w_1=w_2=\sqrt2$**。这违反 $w_1^2+w_2^2=1$；正确是 $1/\sqrt2$。
13. **忘记权重平方和为 1**。任何组合检验先检查这个条件。
14. **把 $P(1)$ 当成 power**。$P(1)$ 还包含“选治疗 1”的概率；选错治疗时，$P(1)$ 不计。
15. **只看 $P(1)$ 判断设计优劣**。自适应设计可能在 $P(1)$ 上不占优，但 $P(2)$ 与 $E(\text{Gain})$ 更高。
16. **非自适应比较的事件数不相等**。公平比较要保持总事件数相同（600）。
17. **假设 PFS 效应一定等于 OS 效应**。表 29.3 的 $\gamma$ 就是用来打破这个假设的。
18. **忽略期中 PFS 信息量**。$\xi$ 太小，选择不可靠，自适应可能输给非自适应。
19. **期中做阳性提前停止**。$Z^{(1)}$ 还不知道，且会破坏固定随访条件；阳性停止不可行，无效停止可以。
20. **IDMC 看完数据才讨论规则**。防火墙一旦立起，再讨论就晚了；规则必须在启动会议前写清。
21. **GATSBY 阴性就断言“自适应设计失败”**。阴性结果说明治疗无效或效应太小，不等于设计方法错误；设计的目标是诚实选择与确证，不是保证成功。
22. **不报告 $n_2$ 与交叉相关**。这些是复现表 29.1–29.3 的必要设定；原书未写明，复现时必须标注假设。

## 复习清单

- [ ] 我能用一句话说明 GATSBY 的 Ⅱ 期与 Ⅲ 期分别在做什么。
- [ ] 我能写出 OS 与 PFS 的定义，并解释为什么期中用 PFS 选择。
- [ ] 我能写出 $H_1,H_2,H_{12}$，并说明闭合程序的拒绝条件。
- [ ] 我能列出 $Z_1^{(1)},Z_2^{(1)},Z_{12}^{(1)},Z_1^{(2)},Z_2^{(2)},Z_{12}^{(2)}$ 各用哪些数据。
- [ ] 我能解释“按分析时点切”为什么会让 $Z_{12}^{(2)}$ 偏正。
- [ ] 我能解释队列 1/队列 2 的划分，以及为什么 $Z_{i^*}^{(2)}$ 来自新患者。
- [ ] 我能说明固定日历时间/固定事件数的条件为什么必要。
- [ ] 我能写出 Simes 的 $P_{12}$ 公式并从 $z_1,z_2$ 算出 $Z_{12}$。
- [ ] 我能写出 Dunnett 的 $P_{12}$ 公式，并说明相关 $0.5$ 的来源。
- [ ] 我能解释合并数据检验的相容性问题，并给出一个反例。
- [ ] 我能写出组合检验 (29.1) 与 (29.2)，并说明为什么两者缺一不可。
- [ ] 我能检查 $w_1^2+w_2^2=1$，并识别 $\sqrt2$ 的笔误。
- [ ] 我能计算错误权重下的Ⅰ类错误 $0.1635$。
- [ ] 我能写出模拟模型的均值、方差与相关结构。
- [ ] 我能说明 $n_1,m_1,n_2,\rho,\gamma,\xi$ 的含义。
- [ ] 我能解释表 29.1 中 Pooled 在 $\theta_2=0$ 时最差的原因。
- [ ] 我能解释表 29.2 中自适应在 $\theta_2=0.2$ 时 $P(1)$ 更低但 $E(\text{Gain})$ 更高的原因。
- [ ] 我能复算表 29.2 的 $E(\text{Gain})$。
- [ ] 我能说明表 29.3 的交叉点大约在 $\gamma=0.8$–$0.9$。
- [ ] 我能解释 $\gamma$ 与 $\xi$ 分别控制什么。
- [ ] 我能说明为什么本设计不能做期中阳性停止，但可以做无效停止。
- [ ] 我能说出 IDMC 防火墙的作用，以及启动会议为什么重要。
- [ ] 我能复述 GATSBY 的实际样本量与阴性结果。
- [ ] 我能指出原书 $w_1=w_2=\sqrt2$ 的问题，并说明复现时用了什么权重。

## 原书与译本问题记录

| # | 位置 | 问题 | 处理 |
|---|---|---|---|
| 137 | 译本 `chapter40.html`（印刷页 541–550） | 页首写“原书第 566–575 页”是 PDF 物理页；原书印刷页为 541–550。表 29.1–29.3、图 29.1–29.3 与 (29.1)–(29.4) 等公式缺失或只剩零散符号 | 第 29 讲页码一律用印刷页；公式、表格与图注按 PDF 印刷页 541–550 重建 |
| 138 | 原书 §29.3（印刷页 545） | 写组合权重 $w_1=w_2=\sqrt2$，与同页 $w_1^2+w_2^2=1$ 矛盾；正确值为 $1/\sqrt2$。若用 $\sqrt2$，单检验Ⅰ类错误 $0.1635$，H0 下闭合程序 $P(1)+P(2)\approx0.152$ | 第 29 讲统一用 $1/\sqrt2$；模拟复现表 29.1–29.3 验证了正确权重 |
| 139 | 原书表 29.1（印刷页 546） | 表题说展示 $P(1)$ 与 $P(2)$，但表身只有 $P(1)$ 与 $E(\text{Gain})$ 两列，$P(2)$ 未列出 | 第 29 讲照表身讲解，并说明 $P(2)$ 通过 $E(\text{Gain})=\theta_1P(1)+\theta_2P(2)$ 进入最后一列 |
| 140 | 原书 §29.3（印刷页 545–546） | 未写明Ⅲ期新队列的 OS 事件数 $n_2$，也未写出完整的四维协方差（$Z_1$ 与 $Y_2$ 的交叉相关） | 复现按“总事件 600、Ⅱ期 300”取 $n_2=300$，交叉相关取 $0.5\rho=0.3$；表 29.1–29.3 与书中吻合，假设已在正文标注 |
| 141 | 原书 §29.3（印刷页 546） | 合并数据检验的模拟模型未说明（如何从汇总统计量生成 pooled log-rank），Pooled 列无法按现有信息精确复现 | 第 29 讲引用原书 Pooled 数值并标注“未复现”；Simes/Dunnett 两列已复现；正文只解释 Pooled 的定性相容性问题 |

## 复现记录

- **环境**：R 4.6.0（2026-11-05），macOS；`mvtnorm` 已安装；`jsonlite` 用于导出。
- **脚本**：`code/chapter-29.R`，实际运行耗时约 **4.01 秒**（`time Rscript`）。
- **复算内容**：
  - 表 29.1：Simes 与 Dunnett 两列，$\theta_2=0,0.1,0.2,0.25,0.295$，每格 100 万次。
  - 表 29.2：自适应与非自适应两种设计，每格 100 万次。
  - 表 29.3：$\gamma/\xi$ 七行，每格 100 万次。
  - 权重检查：正确权重 $1/\sqrt2$ 与错误权重 $\sqrt2$ 的单检验Ⅰ类错误；错误权重下 H0 的闭合程序 FWER（20 万次）。
- **关键输出**（与书中对照）：

| 量 | 本讲复算 | 原书 |
|---|---:|---:|
| 表 29.1 Simes $P(1)$，$\theta_2=0$ | 0.843 | 0.85 |
| 表 29.1 Dunnett $P(1)$，$\theta_2=0$ | 0.864 | 0.87 |
| 表 29.1 Dunnett $P(1)$，$\theta_2=0.2$ | 0.687 | 0.69 |
| 表 29.2 自适应 $P(1)$，$\theta_2=0.1$ | 0.818 | 0.82 |
| 表 29.2 自适应 $E$，$\theta_2=0.1$ | 0.248 | 0.249 |
| 表 29.2 非自适应 $P(1)$，$\theta_2=0.1$ | 0.777 | 0.78 |
| 表 29.2 非自适应 $E$，$\theta_2=0.1$ | 0.234 | 0.234 |
| 表 29.3 自适应 $E$，$\gamma=1.5$ | 0.262 | 0.264 |
| 表 29.3 自适应 $E$，$\gamma=0.6$ | 0.207 | 0.208 |
| 权重 $1/\sqrt2$ 单检验Ⅰ类 | 0.025000 | 名义 0.025 |
| 权重 $\sqrt2$ 单检验Ⅰ类 | 0.163548 | — |
| 权重 $\sqrt2$ 的 CTP FWER（H0） | 0.1524 | — |

- **导出**：`data/ch29-table291.csv`、`data/ch29-table292.csv`、`data/ch29-table293.csv`、`assets/ch29-data.js`。
- **未复现**：
  - 表 29.1 的 Pooled 列：原书未说明 pooled log-rank 的汇总模拟模型；本讲只引用原书数值。
  - GATSBY 的受试者级数据与最终分析：原书只报告样本量与阴性结论，没有事件数、风险比与置信区间。
  - 原书 100 万次模拟的逐格随机误差：本讲用固定种子复算，差异在约 $0.01$ 以内。
  - Koenig et al.、Irle & Schäfer、Magirr et al.、Friede et al. 的方法：本讲只做文献定位，未数值实现。
  - 条件错误进路与样本量重估：本讲未展开。

> **下一讲**：[第 30 章　应答自适应治疗分配](30-response-adaptive.html) —— 从“选择治疗”转向“按应答调整分配比例”：CARA、随机化比例、功效与伦理的权衡。


