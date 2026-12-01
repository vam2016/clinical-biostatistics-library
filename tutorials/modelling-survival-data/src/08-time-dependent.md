# 第 8 章　时变变量

## 学习目标

读完这一讲，你应该能够：

1. 区分**内部变量**与**外部变量**，并说清这个区分为什么不是术语游戏，而是决定"这个模型能不能拟合、结果能不能解释"的关键；
2. 写出含时变变量的 Cox 模型 (8.1)，并说明它**为什么不再是比例风险模型**；
3. 写出时变变量下的偏对数似然 (8.2)，说清它对数据的要求：每个事件时刻、风险集里**每一个人**的协变量值都必须是已知的；
4. 解释"模型不能看见未来"这条规则，并能判断"最后一个观测值""最近一次观测值""线性插值"三种做法里哪种合法、另外两种错在哪里；
5. 证明年龄的线性项 $X(t)=X+t$ 在偏似然中**完全抵消**，并说明这个结论的边界（换成 $X(t)=X+g(t)$ 会怎样）；
6. 把一个个体的随访记录展开成计数过程格式 $(Start,Stop,Status]$，并说清区间约定与 `Status` 只放在最后一行的原因；
7. 写出时变变量下的 Nelson–Aalen 估计 (8.3)，并说明为什么个体生存函数 (8.4) 通常**算不出来**；
8. 推导条件生存概率 (8.5)，并用它做"期望事件数 vs 观测事件数"的模型 adequacy 检查；
9. 解释**不死时间偏倚**：为什么"移植 vs 未移植"不能直接比较，时变指示变量如何解决它，Cox–Oakes 的衰减模型在说什么；
10. 复述例 8.2–8.4 的完整分析链条，并解释例 8.2 的结论为什么被两个患者"撑起来"、例 8.4 的治疗效应为什么在加入时变胆红素后消失；
11. 说出纵向数据与生存数据联合模型的三层结构（纵向子模型、生存子模型、随机效应积分），写出联合似然，并解释 $\alpha$ 的含义；
12. 识别本章的陷阱：把 $X\times t$ 当基线协变量、用未来值、把条件概率当生存函数、把中介变量当混杂变量调整、把"时变"当成"因果"。

## 先修检查

- 第 3 讲：Cox 模型 $h_i(t)=\exp\{\boldsymbol\beta'\boldsymbol x_i\}h_0(t)$、偏似然、风险集 $R(t_i)$、Breslow 基线累积风险、比例风险假定的含义；
- 第 4 讲：鞅残差与偏差残差、delta-beta、用 $X\times t$ 检验 PH（4.4.3 节）；
- 第 5 讲：参数模型与似然、Weibull 的 $h_0(t)=\lambda\gamma t^{\gamma-1}$；
- 第 6 讲：分段指数模型、B 样条与限制性立方样条（8.7 节会直接引用式 (6.6)、(6.10)、(6.11)）；
- 第 7 讲：模型检验的思路——残差、影响点、拟合与观测的比较；
- 微积分：$\int_0^t$、链式法则、指数函数的积分；
- 线性混合模型的基本概念（随机截距、随机斜率、方差分量）——没有学过也不要紧，8.7.1 节会从零讲起。

> **一句话路线图**：8.1 先分类（内部/外部）；8.2 把 Cox 模型改造成 (8.1)，并给出偏似然 (8.2)；8.3 讲怎么把数据排成软件能吃的计数过程格式；8.4 讲拟合之后怎么估计基线风险、个体生存与条件生存；8.5 讲模型比较与诊断；8.6 用三个例子（骨髓移植、卵巢癌、肝硬化）把方法跑一遍；8.7 进入纵向数据与生存数据的联合模型。

> **本章的贯穿问题**：前三章（5–7）里，协变量都是"进研究时测一次"的。真实研究里很多变量会变——治疗可能换、肿瘤可能长大、血小板可能恢复、胆红素可能升降。**把这些变化放进模型，收益是更贴近真实风险，代价是：模型不再是 PH、个体生存函数不再能直接算、而且极易引入时间偏倚。**

---

## 8.1 时变变量的两种类型

### 8.1.1 内部变量与外部变量

Collett 在 8.1 节开门见山地把随时间变化的变量分成两类：

| | 内部变量（internal） | 外部变量（external） |
|---|---|---|
| 定义 | 与特定个体绑定，**只有该个体活着才能测量** | 不依赖个体是否存活而存在 |
| 例子 | 肺活量、峰值呼气流速、白细胞计数、收缩压、血清胆固醇、移植物抗宿主病状态、血小板是否恢复 | 按方案预先变动的药物剂量、计划中的免疫抑制剂更换、大气 $\mathrm{SO_2}$ 水平、气温 |
| 未来取值 | 未知，且**可能被疾病过程本身决定** | 预先知道，或至少与个体无关 |
| 拟合难度 | 高：事件时刻的风险集里，很多人已经死亡，值根本不存在 | 低：任意时刻都能算出值 |

这个区分不是分类癖。它决定了三件事：

1. **数据可得性**。偏似然 (8.2) 在每一个事件时刻 $t_i$，需要风险集 $R(t_i)$ 里**每一个**个体的 $x_{jl}(t_i)$。对内部变量，一个在 $t_i$ 之前已经死亡的人，$x(t_i)$ 根本不存在；一个还活着但没来随访的人，也没有值。软件只能用某种规则去填。
2. **可解释性**。内部变量往往是疾病过程的**结果**，不是原因。血小板恢复说明患者撑过了骨髓抑制期；胆红素下降说明肝功能在改善。把它们放进模型，系数度量的是"同期还在世且测到该值的人"之间的风险差异，不是"改变这个变量会改变风险"。
3. **偏倚**。正因为内部变量与生存纠缠在一起，"恢复得早的人活得久"可以完全是**因果倒置**：不是恢复导致存活，而是能存活才等得到恢复。8.6.1 节的骨髓移植例子就是活生生的演示。

> **教学补充（Prentice–Kalbfleisch 的原始区分）**：Collett 在 8.8 节注明，这个分类来自 Prentice 和 Kalbfleisch (1979)。在生存分析的因果推断文献里，内部变量又叫**内生协变量**（endogenous covariate）：它的取值过程依赖于个体的生存状态，因此"给定 $X(t)=x$ 的风险"不是一个可以用干预定义的量。外部变量则接近"外部给定的时间函数"，解释起来安全得多。

### 8.1.2 时变系数

第二类"时变"不是变量在变，而是**系数在变**。Cox 模型里 $\beta$ 是常数，所以风险比不随时间变。如果真实的风险比随时间变，我们就写

$$
\beta(t)X
$$

其中 $\beta(t)$ 是时间的函数。Collett 指出一个关键的等价关系：

$$
\beta(t)X=\beta\,X(t),\qquad X(t)=X\,t\ \text{（当 }\beta(t)=\beta t\text{ 时）}
$$

也就是说，**线性时变系数可以改写成"时变变量 + 常数系数"**。第 4 章检验 PH 时加的 $X\times t$ 项，本质上就是这一招。但如果 $\beta(t)$ 是未知参数的非线性函数，例如 $\beta_0\exp(\beta_1 t)$，就没法这样简单地塞进偏似然，需要专门的软件（或 8.6 节 Cox–Oakes 那类特殊模型）。

> **这里有一个必须现在讲清的陷阱**：$X_1=X_0\times t$ 里的 $t$ 是**生存时间**。如果你把 $X_1$ 当成一个普通的基线协变量放进模型，软件会把它当成"进研究时就测好的一个数"。但生存时间长的人，$X_1$ 自然大；而生存时间长本身就是结局。于是 $X_1$ 会显得"非常显著"，系数往往显著为负——这不是发现了什么保护因素，而是**把结局的一部分信息泄漏进了协变量**。Collett 在 8.1.1 节专门警告了这一点。正确做法是把它作为时变变量拟合。

---

## 8.2 含时变变量的 Cox 模型

### 8.2.1 模型 (8.1)

把第 3 章的 Cox 模型逐项改写成时间的函数：

$$
h_i(t)=\exp\left\{\sum_{j=1}^{p}\beta_jx_{ji}(t)\right\}h_0(t) \tag{8.1}
$$

其中 $x_{ji}(t)$ 是第 $j$ 个变量在第 $i$ 个个体、时刻 $t$ 的取值。基线风险 $h_0(t)$ 的解释也随之改变：它是**所有变量在时间原点取 0、并一直保持 0** 的那个人的风险函数。

两个立刻要记住的推论：

**第一，模型不再是比例风险模型。** 相对风险

$$
\frac{h_i(t)}{h_0(t)}=\exp\left\{\sum_j\beta_jx_{ji}(t)\right\}
$$

本身随时间变。两个个体的风险比

$$
\frac{h_r(t)}{h_s(t)}=\exp\left[\beta_1\{x_{1r}(t)-x_{1s}(t)\}+\cdots+\beta_p\{x_{pr}(t)-x_{ps}(t)\}\right]
$$

也随时间变。所以第 3、4 章所有建立在"HR 恒定"上的直觉——比如"$e^{\beta}$ 就是整个随访期的风险比"——在这里全部失效。

**第二，$\beta_j$ 的解释要加一个时间限定。** $\beta_j$ 是：在**同一时刻 $t$**，两个个体第 $j$ 个变量相差 1 个单位、其余变量在该时刻都相同，对应的对数风险比。它是"瞬时"的，不是"累积"的。

> **作者的观点**：Collett 在 8.2 节明确说，模型 (8.1) 中 $\beta_j$ 的解释与第 3 章相同，只是所有比较都限定在"给定时刻 $t$"。这句话看似平淡，实际是本章最容易出错的地方——很多报告把时变模型的系数乘上 100 就说"风险增加 X%"，却不说明这是**哪一时刻**的风险。

### 8.2.2 偏似然 (8.2)

把第 3 章的偏对数似然逐项换成 $x_{jl}(t_i)$：

$$
\ell(\boldsymbol\beta)=\sum_{i=1}^{n}\delta_i\left\{\sum_{j=1}^{p}\beta_jx_{ji}(t_i)-\log\sum_{l\in R(t_i)}\exp\left(\sum_{j=1}^{p}\beta_jx_{jl}(t_i)\right)\right\} \tag{8.2}
$$

逐项读：

- 外层求和遍历**所有**个体，但 $\delta_i=0$ 的项整个为 0——删失者不提供"分子"；
- 内层求和遍历 $t_i$ 时刻的**风险集** $R(t_i)$；
- 关键：分母里每个人的协变量都取 **$t_i$ 时刻的值**，不是他们自己的事件时刻的值，也不是基线值。

这就是 8.1.1 节说"内部变量麻烦"的根源。举个具体的例子：三个人 $i,r,s$，$i$ 在 $t_i$ 死亡，$r,s$ 当时还活着。$i$ 的贡献是

$$
\beta x_i(t_i)-\log\left\{e^{\beta x_i(t_i)}+e^{\beta x_r(t_i)}+e^{\beta x_s(t_i)}\right\}
$$

你需要 $x_r(t_i)$ 与 $x_s(t_i)$。如果 $x$ 是"是否发生移植物抗宿主病"，而 $r$ 在 $t_i$ 之后才发生，那 $x_r(t_i)=0$——这个值在 $t_i$ 当时是已知的（当时还没发生），可以接受。但如果 $x$ 是"当前白细胞计数"，而 $r$ 下一次血常规在 $t_i$ 之后两周，那 $x_r(t_i)$ 就只能靠规则去填。**填法不同，结果就不同。**

### 8.2.3 "模型不能看见未来"

Collett 用一句很重的话概括这条规则：

> **作者的观点**：在含时变变量的 Cox 回归模型中，时刻 $t$ 的死亡风险只能依赖于时变变量在 $t$ 之前（含 $t$）的取值。**模型不能看见未来。**

具体到数据操作，这条规则给出一个明确的优先级：

1. **最后一个已记录的值**（last observation carried forward，LOCF）：合法。它在 $t$ 时刻确实已经发生。
2. **离 $t$ 最近的一次测量**：不合法。如果那次测量在 $t$ 之后，你就用了未来信息。
3. **在两次测量之间做线性插值**：不合法。插值用到了 $t$ 之后的那次测量。

原书图 8.2 用一条连续曲线、几条竖直虚线（测量时点）和三个点 $P,Q,R$ 说明这件事：$P$ 是最后一次测量值，$R$ 是离 $t$ 最近的测量值（但在 $t$ 之后），$Q$ 是 $P$ 与 $R$ 之间的插值。**只能用 $P$。**

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 8.1　"模型不能看见未来"：三种取值的区别</p>
    <p class="viz-sub">一条随时间变化的生物标志物曲线（教学示意，非书中数据）。竖直虚线是实测时点。拖动滑块改变"现在"的时刻 t，比较三种取值的合法性。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:260px">
        <label for="locf-t">当前时刻 t</label>
        <input type="range" id="locf-t" min="0.2" max="9.8" step="0.1" value="6.4">
        <output id="locf-t-val">6.4</output>
      </div>
      <div class="ctl">
        <label for="locf-mode">显示</label>
        <select id="locf-mode">
          <option value="all" selected>三种一起</option>
          <option value="P">只用最后观测值 P</option>
          <option value="R">最近观测值 R</option>
          <option value="Q">线性插值 Q</option>
        </select>
      </div>
    </div>
    <div id="locf-chart"></div>
    <div class="viz-readout" id="locf-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("locf-chart");
    if (!host) return;

    // 教学示意：真实轨迹与实测时点（非书中数据）
    var TRUE = function (t) { return 5.6 + 1.9 * Math.sin(0.55 * t + 0.4) * Math.exp(-0.06 * t); };
    var MEAS = [0.6, 1.9, 3.1, 4.4, 5.7, 7.1, 8.6];
    var OBS = MEAS.map(function (t) { return [t, TRUE(t)]; });

    var slider = document.getElementById("locf-t");
    var sliderOut = document.getElementById("locf-t-val");
    var sel = document.getElementById("locf-mode");
    var readout = document.getElementById("locf-readout");

    function lastIdx(t) {
      var k = -1;
      for (var i = 0; i < OBS.length; i++) if (OBS[i][0] <= t + 1e-9) k = i;
      return k;
    }
    function closestIdx(t) {
      var k = 0, bd = Infinity;
      for (var i = 0; i < OBS.length; i++) {
        var d = Math.abs(OBS[i][0] - t);
        if (d < bd) { bd = d; k = i; }
      }
      return k;
    }
    function interp(t) {
      if (t <= OBS[0][0]) return OBS[0][1];
      if (t >= OBS[OBS.length - 1][0]) return OBS[OBS.length - 1][1];
      for (var i = 1; i < OBS.length; i++) {
        if (t <= OBS[i][0]) {
          var a = OBS[i - 1], b = OBS[i];
          var w = (t - a[0]) / (b[0] - a[0]);
          return a[1] + w * (b[1] - a[1]);
        }
      }
      return OBS[OBS.length - 1][1];
    }

    function draw() {
      var t0 = +slider.value;
      var mode = sel.value;
      var iL = lastIdx(t0), iC = closestIdx(t0);
      var vP = iL >= 0 ? OBS[iL][1] : null;
      var vR = OBS[iC][1];
      var vQ = interp(t0);

      var pts = [];
      for (var k = 0; k <= 200; k++) {
        var tt = 10 * k / 200;
        pts.push([tt, TRUE(tt)]);
      }
      var ys = pts.map(function (p) { return p[1]; });
      var lo = Math.min.apply(null, ys) - 0.8, hi = Math.max.apply(null, ys) + 0.8;

      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 300, margin: { top: 24, right: 26, bottom: 48, left: 62 },
        xDomain: [0, 10], yDomain: [lo, hi], xTicks: 6, yTicks: 5,
        xLabel: "时间（年）", yLabel: "生物标志物取值",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      c.setScales([0, 10], [lo, hi]).axes();

      // 真实轨迹
      c.line(pts, { color: "var(--line-strong)", width: 1.6, dash: "5 4" });
      c.label(9.6, TRUE(9.6), "真实轨迹", { color: "var(--ink-3)", anchor: "end", dx: -4, dy: -8 });

      // 测量时点
      MEAS.forEach(function (m) {
        c.vline(m, { color: "var(--line)", dash: "2 4" });
      });
      c.dots(OBS, { color: "var(--ink-2)", r: 3.4 });

      // 当前时刻
      c.vline(t0, { color: "var(--series-2)", dash: "4 3" });
      c.label(t0, hi - 0.35, "t", { color: "var(--series-2)", dx: 5, dy: 0 });

      // P / R / Q
      if (mode === "all" || mode === "P") {
        if (vP !== null) {
          c.dots([[t0, vP]], { color: "var(--series-1)", r: 5.2 });
          c.label(t0, vP, "P", { color: "var(--series-1)", dx: -14, dy: 4 });
        }
      }
      if (mode === "all" || mode === "R") {
        c.dots([[OBS[iC][0], vR]], { color: "var(--series-3)", r: 5.2 });
        c.label(OBS[iC][0], vR, "R", { color: "var(--series-3)", dx: 7, dy: -6 });
      }
      if (mode === "all" || mode === "Q") {
        c.dots([[t0, vQ]], { color: "var(--series-4)", r: 5.2 });
        c.label(t0, vQ, "Q", { color: "var(--series-4)", dx: 7, dy: -6 });
      }

      var rows = "";
      rows += "<span><span class='k'>P（最后观测值，合法）</span><b>" +
        (vP === null ? "无（t 早于首次测量）" : vP.toFixed(2)) + "</b></span>";
      rows += "<span><span class='k'>R（最近观测值）</span><b>" + vR.toFixed(2) +
        "（测量时点 " + OBS[iC][0].toFixed(1) + "）</b></span>";
      rows += "<span><span class='k'>Q（线性插值）</span><b>" + vQ.toFixed(2) + "</b></span>";
      var futureR = OBS[iC][0] > t0 + 1e-9;
      rows += "<span style='flex-basis:100%;color:var(--ink-3)'>" +
        (futureR
          ? "当前 R 的测量时点在 t 之后——它此刻还不存在，用 R 就是用了未来信息。"
          : "当前 R 的测量时点在 t 之前，恰好与 P 重合；把滑块拖到两次测量之间，R 就会跳到未来。") +
        " 插值 Q 同理：它用到了 t 之后的那次测量。只有 P 在 t 时刻是已知的。" +
        "</span>";
      readout.innerHTML = rows;
    }

    slider.addEventListener("input", function () {
      sliderOut.textContent = (+slider.value).toFixed(1);
      draw();
    });
    sel.addEventListener("change", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **教学补充（LOCF 也有代价）**：LOCF 是"合法"的，不等于"正确"的。它假定两次测量之间变量不变，这通常过于粗糙；测量间隔越长，偏倚越大。更精细的做法是用纵向子模型去预测"当前真实值"（8.7 节的联合模型），但那需要额外的分布假定。两害相权，LOCF 至少不会引入**未来信息**这一类的系统性偏倚。

### 8.2.4 年龄的抵消：一个漂亮又容易被误读的结果

年龄是最自然的时变变量：进研究时 60 岁，三年后就是 63 岁。直觉上，"当前年龄"应该比"基线年龄"更能预测风险。Collett 却给出一个反直觉的结论：**如果年龄以线性项进入模型，当前年龄不提供任何额外信息。**

推导如下。设 $X$ 是进研究时的年龄，则时刻 $t$ 的年龄是 $X(t)=X+t$。模型

$$
h_i(t)=\exp\{\beta(x_i+t)\}h_0(t)
$$

代入 (8.2)：

$$
\begin{aligned}
\ell(\beta)
&=\sum_i\delta_i\left\{\beta(x_i+t_i)-\log\sum_{l\in R(t_i)}\exp[\beta(x_l+t_i)]\right\}\\
&=\sum_i\delta_i\left\{\beta x_i+\beta t_i-\log\left(e^{\beta t_i}\sum_{l\in R(t_i)}e^{\beta x_l}\right)\right\}\\
&=\sum_i\delta_i\left\{\beta x_i+\beta t_i-\beta t_i-\log\sum_{l\in R(t_i)}e^{\beta x_l}\right\}\\
&=\sum_i\delta_i\left\{\beta x_i-\log\sum_{l\in R(t_i)}e^{\beta x_l}\right\}
\end{aligned}
$$

最后一行正是**只含基线年龄**的偏对数似然。$\beta t_i$ 在分子与分母中完全相同，抵消了。

> **为什么能抵消**：在事件时刻 $t_i$，风险集里**每一个人**的"当前年龄"都等于"基线年龄 $+\,t_i$"，那个 $t_i$ 对所有人都一样。它对"谁在此时死亡"的相对风险没有任何区分力。风险集内部能区分个体的，只有基线年龄的差异。

这个结论的边界很重要：

- 如果模型里还有**其他时变变量**，或者年龄与别的变量有**交互**，抵消不再成立；
- 如果年龄进入模型的方式不是线性（例如年龄组、样条），$g(t)$ 对不同基线年龄的人不再是同一个加性项，也不会干净地抵消；
- 如果研究里个体的**进入时间不同**（左截断/延迟进入），"当前年龄"与"随访时间"不再是一回事，结论要重做。

> **教学补充（这个结果说明了什么）**：它说明 Cox 模型的基线风险 $h_0(t)$ **已经吸收了所有"随时间共同变化"的效应**。在线性年龄模型里，"当前年龄"的全部作用就是让风险随随访时间变化，而这已经由 $h_0(t)$ 自由地拟合了。想让年龄的作用"活"起来，必须让它以非线性的方式、或者以与其他变量交互的方式进入——这也正是第 11 章非比例风险要处理的问题。

### 8.2.5 异常变化与数据编辑

时变数据是人工录入的，错误比基线数据多得多。Collett 建议：**把每个个体的变量对时间作一条轨迹图**，逐人检查。原书图 8.3 给了一个典型例子：某患者的活检结果只有"无"与"有"两种，但在 $t_A$ 记为"有"、$t_B$ 记为"无"，之后又记为"有"。在"疾病一旦出现就不太可能消失"的假定下，$t_A$ 与 $t_B$ 两次记录**至少有一次是错的**。

处理方式不是让软件去猜，而是回到原始记录核对，然后二选一修改。这类"单调性检查"对分期、分级、状态类变量尤其有效。

---

## 8.3 计数过程格式

### 8.3.1 为什么要拆数据

直接实现 (8.2) 需要在每个事件时刻动态计算风险集里每个人的协变量值。这对"显式时间函数"（如 $X\times t$）很容易，对"随访中测出来的变量"就很麻烦。Collett 推荐一个更通用、几乎所有生存软件都支持的做法：

> 把每个个体的随访史拆成若干**时间区间**，在每个区间内所有协变量的取值都保持不变。

具体规则：

1. 区间的端点是**协变量取值发生变化的时刻**（对 8.6 节的例子，就是每次随访测量的时刻）；
2. 每个区间用三个数描述：`Start`、`Stop`、`Status`；
3. `Status` 在除最后一个区间外的所有区间都取 0；最后一个区间的 `Status` 取 1（事件）或 0（删失）；
4. 区间约定是**左开右闭**：$(Start, Stop]$，即包含 $Stop$ 但不包含 $Start$。

第 4 条不是吹毛求疵。它保证了事件时刻 $t$ 恰好落在**一个**区间里，不会在两个相邻区间里被重复计算，也不会漏掉。

### 8.3.2 例 8.1：一位肝病患者的白蛋白

患者生存 379 天，基线白蛋白 3.8 g/dL，在第 88、172、245、357 天复测，值为 3.4、2.9、3.0、2.3。展开成表 8.1：

| 观测 | 时间 | 区间 | 白蛋白 | Start | Stop | Status |
|---|---|---|---|---|---|---|
| 1 | 0 | $(0,88]$ | 3.8 | 0 | 88 | 0 |
| 2 | 88 | $(88,172]$ | 3.4 | 88 | 172 | 0 |
| 3 | 172 | $(172,245]$ | 2.9 | 172 | 245 | 0 |
| 4 | 245 | $(245,357]$ | 3.0 | 245 | 357 | 0 |
| 5 | 357 | $(357,379]$ | 2.3 | 357 | 379 | 1 |

一个患者变成五行。若他在 379 天仍存活、只是随访结束，最后一行 `Status` 改成 0 即可。

> **作者的观点**：Collett 强调，如果模型里**只有时不变协变量**，用这种展开数据拟合得到的偏似然与原始数据**完全相同**。这一点在第 13 章 13.1 节会正式证明。所以计数过程格式不是"另一种模型"，只是"另一种数据排列"；它不改变估计，只改变软件能不能处理时变协变量。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 8.2　计数过程格式：把一位患者拆成若干行</p>
    <p class="viz-sub">骨髓移植数据（表 8.2）。选择患者，看 Plate(t) 的阶梯轨迹与对应的 (Start, Stop, Status) 行。患者 7、21 在血小板恢复前死亡，全程 Plate = 0，只有一行。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="cp-patient">患者</label>
        <select id="cp-patient"></select>
      </div>
      <div class="ctl">
        <label for="cp-show">显示</label>
        <select id="cp-show">
          <option value="plate" selected>Plate(t)</option>
          <option value="rows">只看区间行</option>
        </select>
      </div>
    </div>
    <div id="cp-chart"></div>
    <div class="viz-readout" id="cp-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("cp-chart");
    if (!host) return;
    if (!window.SurvData || !window.SurvData.ch08) return;

    var D = window.SurvData.ch08;
    var BMT = D.bmt;
    var sel = document.getElementById("cp-patient");
    var show = document.getElementById("cp-show");
    var readout = document.getElementById("cp-readout");

    BMT.forEach(function (r) {
      var o = document.createElement("option");
      o.value = r.patient;
      o.textContent = "患者 " + r.patient + "（" + r.time + " 天，" +
        (r.status ? "死亡" : "删失") + "）";
      sel.appendChild(o);
    });
    sel.value = "7";

    function rowsFor(r) {
      var rows = [];
      var rec = r.precovery === 1 && r.ptime !== null && r.ptime < r.time;
      if (!rec) {
        rows.push({ start: 0, stop: r.time, status: r.status, plate: 0 });
      } else {
        rows.push({ start: 0, stop: r.ptime, status: 0, plate: 0 });
        rows.push({ start: r.ptime, stop: r.time, status: r.status, plate: 1 });
      }
      return rows;
    }

    function draw() {
      var id = +sel.value;
      var r = BMT.filter(function (x) { return x.patient === id; })[0];
      if (!r) return;
      var rows = rowsFor(r);
      var tmax = Math.max(r.time, 200) * 1.05;

      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 260, margin: { top: 26, right: 30, bottom: 48, left: 64 },
        xDomain: [0, tmax], yDomain: [-0.15, 1.35], xTicks: 6, yTicks: 2,
        xLabel: "随访时间（天）", yLabel: "Plate(t)",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(0); }
      });
      c.setScales([0, tmax], [-0.15, 1.35]).axes();

      // 阶梯轨迹
      var pts = [[0, rows[0].plate]];
      rows.forEach(function (q) {
        pts.push([q.stop, q.plate]);
      });
      c.step(pts, { color: "var(--series-1)", width: 2.6 });

      // 区间端点
      rows.forEach(function (q, k) {
        c.vline(q.start === 0 ? 0.001 : q.start, { color: "var(--line-strong)", dash: "2 4" });
        c.dots([[q.stop, q.plate]], { color: "var(--series-1)", r: 4.2 });
        var mid = (q.start + q.stop) / 2;
        c.label(mid, q.plate + 0.22, "第 " + (k + 1) + " 行",
          { color: "var(--ink-3)", anchor: "middle", dy: 0 });
      });
      c.vline(r.time, { color: "var(--series-2)", dash: "4 3" });

      // 事件/删失标记
      if (r.status === 1) {
        c.label(r.time, 1.18, "死亡", { color: "var(--series-2)", anchor: "end", dx: -4, dy: 0 });
      } else {
        c.label(r.time, 1.18, "删失", { color: "var(--series-2)", anchor: "end", dx: -4, dy: 0 });
      }

      var tbl = "<table style='border-collapse:collapse;font-size:.78rem;margin-top:6px'>" +
        "<tr style='color:var(--ink-3)'><th style='text-align:left;padding:2px 12px 2px 0'>#</th>" +
        "<th style='text-align:right;padding:2px 12px'>Start</th>" +
        "<th style='text-align:right;padding:2px 12px'>Stop</th>" +
        "<th style='text-align:right;padding:2px 12px'>Status</th>" +
        "<th style='text-align:right;padding:2px 12px'>Plate</th></tr>";
      rows.forEach(function (q, k) {
        tbl += "<tr><td style='padding:2px 12px 2px 0'>" + (k + 1) + "</td>" +
          "<td style='text-align:right;padding:2px 12px'>" + q.start + "</td>" +
          "<td style='text-align:right;padding:2px 12px'>" + q.stop + "</td>" +
          "<td style='text-align:right;padding:2px 12px'>" + q.status + "</td>" +
          "<td style='text-align:right;padding:2px 12px'>" + q.plate + "</td></tr>";
      });
      tbl += "</table>";

      var txt = "<span style='flex-basis:100%'>" + tbl + "</span>";
      txt += "<span style='flex-basis:100%;color:var(--ink-3)'>" +
        (r.precovery === 1
          ? "患者 " + id + " 在 " + r.ptime + " 天血小板恢复，因此拆成两行：前一段 Plate = 0，后一段 Plate = 1；Status 只出现在最后一行。"
          : "患者 " + id + " 在血小板恢复前死亡（Ptime 缺失），全程 Plate = 0，只有一行，Status = 1。") +
        " 注意区间是左开右闭：第 1 行覆盖 (0, " + rows[0].stop + "]，不包含 0、包含 " + rows[0].stop + "。" +
        "</span>";
      readout.innerHTML = txt;
    }

    sel.addEventListener("change", draw);
    show.addEventListener("change", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **软件细节（R）**：`survival` 包用 `Surv(start, stop, status)` 表示这种数据。第 13 章会讲 `coxph` 内部如何把风险集理解为"$Start<t\le Stop$ 的那些行"。一个常见的错误是把 `Status` 写成"每个区间是否发生事件"，结果一个患者贡献了多个事件——计数过程格式里，一个患者**最多一个** `Status = 1`。

---

## 8.4 累积风险与生存函数的估计

### 8.4.1 基线累积风险 (8.3)

第 3 章的 Nelson–Aalen 估计是

$$
\tilde H_0(t)=\sum_{t_{(j)}\le t}\frac{d_j}{\sum_{l\in R(t_{(j)})}\exp\{\hat{\boldsymbol\beta}'\boldsymbol x_l\}}
$$

时变版本把 $\boldsymbol x_l$ 换成 $\boldsymbol x_l(t_{(j)})$：

$$
\tilde H_0(t)=\sum_{j=1}^{k}\frac{d_j}{\sum_{l\in R(t_{(j)})}\exp\{\hat{\boldsymbol\beta}'\boldsymbol x_l(t)\}},\qquad t_{(k)}\le t<t_{(k+1)} \tag{8.3}
$$

注意分母里的 $t$ 是**事件时刻** $t_{(j)}$，不是个体自己的随访时间。这意味着：每算一个事件时刻的贡献，都要把风险集里所有人的时变变量"快进"到那个时刻。计算量比 PH 模型大得多，这也是为什么时变 Cox 模型在 1980 年代不流行、直到计数过程格式普及后才变得常规。

基线生存函数仍是 $\tilde S_0(t)=\exp\{-\tilde H_0(t)\}$。

### 8.4.2 个体生存函数为什么算不出来

第 3 章有一个极好用的性质：

$$
S_i(t)=\{S_0(t)\}^{\exp(\boldsymbol\beta'\boldsymbol x_i)}
$$

时变模型里这个性质**没有了**。个体生存函数要回到定义：

$$
S_i(t)=\exp\left\{-\int_0^t\exp\left(\sum_{j=1}^{p}\beta_jx_{ji}(u)\right)h_0(u)\,du\right\} \tag{8.4}
$$

要算它，你需要 $x_{ji}(u)$ 在**从 0 到 $t$ 的每一个 $u$** 上的值。对已经随访完的患者，这是历史数据；对刚进研究、准备预测未来的患者，这些值是**未知的**。

> **作者的观点**：Collett 说得很直接：个体生存函数可能依赖于时变变量在未来的取值，而这些取值通常是未知的。所以时变 Cox 模型**不适合做个体预后预测**——它适合回答"在给定当前状态的条件下，下一段时间的风险如何"。

### 8.4.3 条件生存概率 (8.5)

既然不能算 $S_i(t)$，就退一步算**区间条件概率**：

$$
P_i(t,t+h)=P(T_i\ge t+h\mid T_i\ge t)=\frac{S_i(t+h)}{S_i(t)}
$$

把 (8.4) 代进去，并假定时变变量在 $(t,t+h]$ 内**保持不变**（取 $t$ 时刻的值）：

$$
P_i(t,t+h)=\exp\left[-\{H_0(t+h)-H_0(t)\}\exp\left(\sum_j\beta_jx_{ji}(t)\right)\right]
$$

估计版本：

$$
\tilde P_i(t,t+h)=\exp\left[-\left\{\tilde H_0(t+h)-\tilde H_0(t)\right\}\exp\left(\sum_{j=1}^{p}\hat\beta_jx_{ji}(t)\right)\right] \tag{8.5}
$$

这就是 Altman 和 De Stavola (1994) 的结果。三个要点：

1. **它是条件概率**，不是生存函数。$P_i(t,t+h)$ 以"活到 $t$"为前提，所以**不必随 $t$ 递减**。一个 70 岁的人活到 80 岁的概率，可以高于一个 60 岁的人活到 70 岁的概率——因为前者已经筛选过了。
2. **它只需要 $t$ 时刻的协变量**，不需要未来的值。这正是它可用的原因。
3. **区间内协变量不变的假定**是近似的；$h$ 越小越准。实践中常取 $h=1$ 年或 6 个月。

$1-\tilde P_i(t,t+h)$ 是区间内发生事件的近似概率。把它对 $i$ 求和，得到该区间的**期望事件数**；与**观测事件数**比较，就是 8.5.2 节说的 informal adequacy check。这不是正式检验，但在样本不大、模型较复杂时很有用。

> **教学补充（为什么这个比较是"informal"的）**：期望事件数是把每个个体的条件概率直接相加，隐含假定个体之间独立、且模型正确。它没有考虑参数估计的不确定性，也没有给出参照分布。所以只能看"量级是否离谱"，不能算 p 值。真要检验，需要参数 bootstrap 或后验预测检查（第 16 章）。

---

## 8.5 模型比较与验证

### 8.5.1 似然比与模型选择

时变模型的拟合仍给出最大化偏似然 $\hat L$，于是 $-2\log\hat L$、AIC、嵌套模型的似然比检验全部照旧。自由度差 = 参数个数差。第 3 章的建模策略（先单变量、再多变量、再看交互）在这里同样适用。

唯一的新问题是：**时变变量与非时变版本不是嵌套的**。例如"基线胆红素"与"时变胆红素"是两个不同的模型，参数个数可能相同，不能直接做 LR 检验。要比较它们，只能看 AIC（假定同一批数据、同样的删失机制），或者更根本地——看它们回答的是不是**不同的问题**。

### 8.5.2 治疗效应的比较：一个容易误读的结果

8.5.1 节讨论了一个很实际的场景：加入时变变量后，治疗效应消失了，怎么解释？

Collett 给的例子是白血病临床试验：治疗效果可能通过升高白细胞计数起作用。如果把白细胞计数作为时变变量放进去，治疗效应就看不到了。这时有两种读法：

- **读法 A（错误）**："治疗没用。" —— 不对。治疗可能通过白细胞计数起作用，你把中间环节调整掉了。
- **读法 B（正确）**："时变变量解释了治疗为什么有效。" —— 治疗改变了白细胞计数，白细胞计数改变了风险。这是**中介**（mediation），不是**混杂**（confounding）。

> **作者的观点**：Collett 的原话是，时变变量"accounted for the treatment difference"，并"provides an explanation as to how the treatment has been effective"。这句话的重点是"如何起效"，不是"是否起效"。

> **教学补充（中介 vs 混杂）**：区分这两者靠的是**因果图**，不是数据。
> - 若 $X$（治疗）→ $M$（时变变量）→ $T$（生存），$M$ 是中介。调整 $M$ 得到的是**直接效应**，不是总效应。
> - 若 $M$ → $X$ 且 $M$ → $T$，$M$ 是混杂。调整 $M$ 才能得到 $X$ 的无偏效应。
> - 若 $T$ → $M$（例如"快要死了所以指标恶化"），$M$ 是**结局的后果**。调整它会把因果方向彻底搞反——这就是 8.6.1 节骨髓移植例子的机制。
>
> 时变变量属于哪一类，只能靠领域知识判断。软件不会告诉你。

### 8.5.3 残差与影响诊断

时变模型的鞅残差是第 4 章 (4.6) 的直接推广：

$$
r_{Mi}=\delta_i-\exp\{\hat{\boldsymbol\beta}'\boldsymbol x_i(t_i)\}\tilde H_0(t_i)
$$

其中 $\boldsymbol x_i(t_i)$ 在个体**自己的事件时刻**取值，$\tilde H_0(t_i)$ 来自 (8.3)。偏差残差仍按 (4.7) 换算。

能用的诊断：

- **鞅残差的 index plot**：找离群个体；
- **delta-beta**：逐个删除观测，看系数变化；
- **删除一个个体后的 $-2\log\hat L$ 变化**：找影响点。

**不太好用的诊断**：第 4 章 4.2.3 节那种"残差对协变量"的函数形式图。原因很实在——一个个体有多个时变变量取值，鞅残差却只有一个（在事件时刻）。你拿哪一个 $x$ 去对残差？没有唯一答案。Collett 明确说这类图"not so useful"。

> **教学补充**：替代方案是把个体作为单位做"删除诊断"（case-deletion），或者用 8.7 节的联合模型把纵向过程显式建模。前者简单粗暴但稳健，后者信息利用更充分但假定更强。
---

## 8.6 时变变量的几类应用

Collett 在 8.6 节列了三类典型用法，然后给三个例子。三类用法是：

1. **检验比例风险**。$X\times t$ 就是时变变量，第 4 章 4.4.3 节已经讲过。
2. **处理"等待时间"**。从某个灾难性事件（心梗、确诊）到接受治疗之间的等待，本身就是预后的强预测因子。有些人在等待中死亡，能等到治疗的人本来就更健康——这就是**不死时间偏倚**（immortal time bias）。
3. **器官移植**。患者先被判定适合移植，然后等待供体，等到之后接受移植。直接比较"移植 vs 未移植"是不可比的，因为移植组必须活到移植那一刻。

### 8.6.1 例 8.2：骨髓移植（表 8.2）

**数据**：23 位白血病患者，St Vincent's 医院。变量：`Time`（生存天数）、`Status`、`Group`（1 = ALL，2 = 低危 AML，3 = 高危 AML）、`Page`（患者年龄）、`Dage`（供者年龄）、`Precovery`（血小板是否恢复到 $40\times10^9$/L）、`Ptime`（恢复所需天数）。

**时变变量**：

$$
\mathrm{Plate}(t)=\begin{cases}0,& t<\text{血小板恢复时刻}\\ 1,& t\ge\text{血小板恢复时刻}\end{cases}
$$

患者 7 与 21 在恢复前死亡，全程 $\mathrm{Plate}(t)=0$。

**第一步：年龄**。患者年龄、供者年龄，单独或联合加入，$-2\log\hat L$ 都没有显著下降（我们复算：空模型 67.13，加 `page` 66.84，加 `dage` 65.77，两者都加 65.65）。书中结论一致。

**第二步：加入 Plate(t)**。

| 模型 | $-2\log\hat L$ | 与空模型之差 | df | p |
|---|---|---|---|---|
| 空模型 | 67.13 | — | — | — |
| $+\mathrm{Plate}(t)$ | 62.21 | 4.92 | 1 | 0.026 |

系数 $\hat\beta=-2.696$，$\mathrm{HR}=e^{-2.696}=0.067$，95% CI $(0.006,\,0.751)$。读法：**在任一给定时刻，血小板已恢复者的死亡风险约为未恢复者的 1/15**。但区间极宽——下界 0.006、上界 0.751，点估计非常不精确。

**第三步：加入疾病组**。在含 $\mathrm{Plate}(t)$ 的模型上加 `Group`，$-2\log\hat L$ 从 62.21 降到 55.72，减少 6.49，df = 2，$p=0.039$。以低危 AML 为参照：

- ALL vs 低危 AML：$\mathrm{HR}=7.97$
- 高危 AML vs 低危 AML：$\mathrm{HR}=11.77$

（我们复算得到 7.97 与 11.77，与书中一致。注意 R 默认以第一水平 ALL 为参照，此时低危 AML 的系数是 $-2.076$，取倒数再取负号就得到 7.97——方向不要搞反。）

**第四步：表 8.3 与两个生存函数**。对含 `Group` + $\mathrm{Plate}(t)$ 的模型，用 (8.3) 算基线累积风险 $\tilde H_0(t)$（对应 ALL、且全程 $\mathrm{Plate}=0$），再算 $\tilde S_0(t)=e^{-\tilde H_0(t)}$ 与 $\tilde S_1(t)=e^{-\tilde H_0(t)\cdot e^{\hat\beta}}$（ALL、且全程 $\mathrm{Plate}=1$）。

| $t$ | $\tilde H_0(t)$ | $\tilde S_0(t)$ | $\tilde S_1(t)$ |
|---|---|---|---|
| 0 | 0.0000 | 1.0000 | 1.0000 |
| 63 | 0.1953 | 0.8226 | 0.9810 |
| 86 | 0.3962 | 0.6728 | 0.9618 |
| 97 | 0.6477 | 0.5232 | 0.9383 |
| 110 | 1.2733 | 0.2799 | 0.8823 |
| 153 | 1.9399 | 0.1437 | 0.8264 |
| 222 | 2.6779 | 0.0687 | 0.7685 |
| 243 | 3.4226 | 0.0326 | 0.7143 |
| 262 | 4.2262 | 0.0146 | 0.6600 |
| 363 | 5.0987 | 0.0061 | 0.6057 |
| 392 | 6.0978 | 0.0022 | 0.5491 |
| 466 | 7.2663 | 0.0007 | 0.4895 |
| 1279 | 13.0700 | 0.0000 | 0.2766 |

我们逐行复算，与书中表 8.3 完全一致。

> **怎么读这两列**：$\tilde S_0(t)$ 是"ALL 患者、血小板**始终**没恢复"的生存函数；$\tilde S_1(t)$ 是"ALL 患者、血小板**从一开始就**是正常"的生存函数。真实患者的轨迹是：$t\le t_0$ 时用 $\tilde S_0$，$t>t_0$ 时用 $\tilde S_1$，$t_0$ 是恢复时刻。书中举的例子：ALL 患者若到 97 天血小板仍未恢复，生存超过 97 天的概率只有 0.52；若已恢复，则是 0.94。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 8.3　骨髓移植：基线、血小板恢复与疾病组的联合效应</p>
    <p class="viz-sub">基于书中表 8.3 的拟合结果。可以看表 8.3 的两条生存函数，也可以展开成按疾病组 × Plate(t) 状态算出的六条生存函数（用同一组系数与基线风险）。灰色阶梯线是各组的 Kaplan–Meier 估计，仅作对照。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="bmt-mode">显示</label>
        <select id="bmt-mode">
          <option value="tab" selected>表 8.3 的 S0 与 S1</option>
          <option value="groups">三组 × Plate 状态</option>
        </select>
      </div>
      <div class="ctl">
        <label for="bmt-km">叠加 KM</label>
        <select id="bmt-km">
          <option value="on" selected>显示</option>
          <option value="off">隐藏</option>
        </select>
      </div>
    </div>
    <div id="bmt-chart"></div>
    <div class="viz-readout" id="bmt-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("bmt-chart");
    if (!host) return;
    if (!window.SurvData || !window.SurvData.ch08) return;

    var D = window.SurvData.ch08;
    var F = D.bmtFit;
    var KM = D.bmtKM;
    var modeSel = document.getElementById("bmt-mode");
    var kmSel = document.getElementById("bmt-km");
    var readout = document.getElementById("bmt-readout");

    // baseH: [{t,H}]
    function H0(t) {
      var h = 0;
      for (var i = 0; i < F.baseH.length; i++) {
        if (F.baseH[i].t <= t) h = F.baseH[i].H; else break;
      }
      return h;
    }
    function S(t, lp) { return Math.exp(-H0(t) * Math.exp(lp)); }

    var GROUPS = [
      { key: "1", name: "ALL", b: 0 },
      { key: "2", name: "低危 AML", b: F.beta_g2 },
      { key: "3", name: "高危 AML", b: F.beta_g3 }
    ];

    function draw() {
      var mode = modeSel.value;
      var showKM = kmSel.value === "on";
      var tmax = 1900;

      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 360, margin: { top: 22, right: 130, bottom: 50, left: 62 },
        xDomain: [0, tmax], yDomain: [0, 1.02], xTicks: 6, yTicks: 5,
        xLabel: "移植后时间（天）", yLabel: "生存概率",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      c.setScales([0, tmax], [0, 1.02]).axes();

      var grid = [];
      for (var k = 0; k <= 240; k++) grid.push(tmax * k / 240);

      var series = [];
      if (mode === "tab") {
        series = [
          { name: "S0：ALL，Plate 始终 0", color: "var(--series-1)", lp: 0 },
          { name: "S1：ALL，Plate 始终 1", color: "var(--series-2)", lp: F.beta_plate }
        ];
      } else {
        var cols = { "1": "var(--series-1)", "2": "var(--series-2)", "3": "var(--series-3)" };
        GROUPS.forEach(function (g) {
          series.push({ name: g.name + "，Plate 0", color: cols[g.key], lp: g.b,
                        dash: null });
          series.push({ name: g.name + "，Plate 1", color: cols[g.key], lp: g.b + F.beta_plate,
                        dash: "6 4" });
        });
      }

      // 先画线，再统一排标签：按末端生存率排序，强制最小间距，避免重叠
      var ends = series.map(function (s) {
        var pts = grid.map(function (t) { return [t, S(t, s.lp)]; });
        c.line(pts, { color: s.color, width: 2.2, dash: s.dash });
        return { s: s, y: pts[pts.length - 1][1], y0: pts[pts.length - 1][1] };
      });
      ends.sort(function (a, b) { return b.y - a.y; });
      var minGap = 0.055, floor = 0.012;
      for (var q = 1; q < ends.length; q++) {
        if (ends[q - 1].y - ends[q].y < minGap) ends[q].y = ends[q - 1].y - minGap;
      }
      // 若下推后越过底部，整体上移而不是逐个截断——截断会把底部两个标签
      // 重新压到同一水平线，这正是先前后两条 0 生存率标签重叠的原因。
      var lowest = ends[ends.length - 1].y;
      if (lowest < floor) {
        var shift = floor - lowest;
        ends.forEach(function (e) { e.y += shift; });
      }
      ends.forEach(function (e) {
        // 标签被推开超过 0.02 时补一条引线，避免读者把标签连到相邻的曲线上
        if (Math.abs(e.y - e.y0) > 0.02) {
          c.line([[tmax, e.y0], [tmax, e.y]], {
            color: e.s.color, width: 1, opacity: 0.55
          });
        }
        c.label(tmax, e.y, e.s.name, {
          color: e.s.color, dx: 6, dy: 4
        });
      });

      if (showKM) {
        GROUPS.forEach(function (g) {
          var k = KM[g.key];
          if (!k || !k.t.length) return;
          var pts = [[0, 1]];
          for (var i = 0; i < k.t.length; i++) pts.push([k.t[i], k.s[i]]);
          c.step(pts, {
            color: "var(--ink-3)", width: 1.3, dash: "2 3", opacity: 0.75
          });
        });
      }

      var txt = "<span><span class='k'>Plate(t) 的 HR</span><b>" +
        F.hr_plate.toFixed(3) + "</b>（95% CI " +
        F.hr_lo.toFixed(3) + "–" + F.hr_hi.toFixed(3) + "）</span>";
      txt += "<span><span class='k'>ALL vs 低危 AML</span><b>" +
        (1 / F.hr_g2).toFixed(2) + "</b></span>";
      txt += "<span><span class='k'>高危 vs 低危 AML</span><b>" +
        (F.hr_g3 / F.hr_g2).toFixed(2) + "</b></span>";
      txt += "<span><span class='k'>97 天处 S0 / S1</span><b>0.523 / 0.938</b></span>";
      txt += "<span style='flex-basis:100%;color:var(--ink-3)'>" +
        (showKM
          ? "灰色虚线是各组未调整的 KM：组间差异被疾病组与血小板状态共同解释，但三组的样本都很小（9/7/7 人），KM 在尾部极不稳定。"
          : "生存函数由 Breslow 基线 H0(t) 乘以 exp(β'x) 得到；Plate 的系数为 " +
            F.beta_plate.toFixed(2) + "，对应 HR ≈ " + F.hr_plate.toFixed(2) + "。") +
        "</span>";
      readout.innerHTML = txt;
    }

    modeSel.addEventListener("change", draw);
    kmSel.addEventListener("change", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**第五步：一个让结论翻盘的敏感性分析**。这是本节最重要的教学点。患者 7 与 21 在血小板恢复前就死亡了，他们的 $\mathrm{Plate}(t)$ 全程为 0，而且死亡很早（86 天、97 天）。把他们删掉后重新拟合：

| | 含 7、21 | 删去 7、21 |
|---|---|---|
| $\mathrm{Plate}(t)$ 的似然比 | 4.92 | 0.098 |
| p 值 | 0.026 | **0.755** |

结论从"血小板恢复显著影响生存"变成"完全没有证据"。

> **作者的观点**：Collett 的原话是，关于血小板恢复时间对生存影响的结论"dramatically influenced by the data for these two patients"。

**为什么会这样？** 这两个患者同时满足两个条件：(a) 血小板没恢复；(b) 死得早。在时变模型里，他们的 $\mathrm{Plate}=0$ 区间恰好覆盖了风险最高的早期阶段，于是"未恢复"与"高风险"被牢牢绑定。这不是数据错误——两个患者的情况是真实的。问题是**样本太小**：只有两个人提供了"未恢复且早期死亡"的信息，模型无法区分"血小板未恢复导致死亡"与"病情太重所以既没恢复又早死"。

> **教学补充（这正是 8.1.1 节说的内部变量问题）**：$\mathrm{Plate}(t)$ 是内部变量。它的取值依赖患者活着并且撑到了恢复。两个早期死亡的患者永远没有机会把 $\mathrm{Plate}$ 变成 1。所以"恢复者的风险更低"里，必然混着"能活到恢复的人本来就更健康"这一层。这个偏倚叫**不死时间偏倚**，下一小节专门讲。

### 8.6.2 不死时间偏倚：一个必须亲手算一遍的例子

考虑一个假想的移植研究。患者进入研究后等待供体，等待时间 $W$；等到后接受移植。设：

- 等待期风险 $\lambda_0=0.10$/月；
- 移植后风险 $\lambda_1$；
- 行政删失 60 个月；
- **真实情况：移植完全无效**，$\lambda_1=\lambda_0$。

天真分析会把患者分成"移植过"与"没移植过"两组，用基线协变量 `移植 = 0/1` 做 Cox。这个分组变量在**入组时根本不存在**——它是随访结束后才能确定的。更要命的是：能进入"移植组"的人，必须先活过等待期。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 8.4　不死时间偏倚：天真分组 vs 时变分析</p>
    <p class="viz-sub">模拟研究（教学用，非书中数据）：等待期风险 0.10/月，移植后真实风险 = 0.10 × HR<sub>true</sub>，行政删失 60 个月，每组 40 次重复、每次 n = 500。横轴是真实 HR，纵轴是估计的 HR。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="imm-true">真实 HR（移植后 vs 等待期）</label>
        <input type="range" id="imm-true" min="0.5" max="2.0" step="0.1" value="1.0">
        <output id="imm-true-val">1.0</output>
      </div>
    </div>
    <div id="imm-chart"></div>
    <div class="viz-readout" id="imm-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("imm-chart");
    if (!host) return;
    if (!window.SurvData || !window.SurvData.ch08Immortal) return;

    var D = window.SurvData.ch08Immortal;
    var slider = document.getElementById("imm-true");
    var sliderOut = document.getElementById("imm-true-val");
    var readout = document.getElementById("imm-readout");

    function nearest(hr) {
      var k = 0, bd = Infinity;
      for (var i = 0; i < D.true.length; i++) {
        var d = Math.abs(D.true[i] - hr);
        if (d < bd) { bd = d; k = i; }
      }
      return k;
    }

    function draw() {
      var hr = +slider.value;
      var k = nearest(hr);

      host.innerHTML = "";
      var lo = 0, hi = 2.2;
      var c = new window.Surv.Chart(host, {
        height: 330, margin: { top: 24, right: 26, bottom: 52, left: 64 },
        xDomain: [0.4, 2.1], yDomain: [lo, hi], xTicks: 6, yTicks: 6,
        xLabel: "真实 HR", yLabel: "估计的 HR",
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      c.setScales([0.4, 2.1], [lo, hi]).axes();

      // y = x 参照
      c.line([[0.4, 0.4], [2.1, 2.1]], { color: "var(--line-strong)", width: 1.2, dash: "5 4" });
      c.label(1.85, 1.95, "无偏：估计 = 真实", { color: "var(--ink-3)", anchor: "end", dx: 0, dy: 0 });

      var naive = D.true.map(function (x, i) { return [x, D.naive[i]]; });
      var td = D.true.map(function (x, i) { return [x, D.td[i]]; });

      c.line(naive, { color: "var(--series-3)", width: 2.4 });
      c.dots(naive, { color: "var(--series-3)", r: 3.4 });
      c.line(td, { color: "var(--series-1)", width: 2.4 });
      c.dots(td, { color: "var(--series-1)", r: 3.4 });

      c.label(2.0, D.naive[D.naive.length - 1], "天真分组", { color: "var(--series-3)", anchor: "end", dy: -8 });
      c.label(2.0, D.td[D.td.length - 1], "时变分析", { color: "var(--series-1)", anchor: "end", dy: 14 });

      c.vline(D.true[k], { color: "var(--series-2)", dash: "4 3" });
      c.dots([[D.true[k], D.naive[k]]], { color: "var(--series-3)", r: 5.6 });
      c.dots([[D.true[k], D.td[k]]], { color: "var(--series-1)", r: 5.6 });

      var bias = (D.naive[k] - D.true[k]) / D.true[k] * 100;
      readout.innerHTML =
        "<span><span class='k'>真实 HR</span><b>" + D.true[k].toFixed(1) + "</b></span>" +
        "<span><span class='k'>天真分组估计</span><b>" + D.naive[k].toFixed(2) + "</b></span>" +
        "<span><span class='k'>时变分析估计</span><b>" + D.td[k].toFixed(2) + "</b></span>" +
        "<span><span class='k'>天真分析的相对偏倚</span><b>" + bias.toFixed(0) + "%</b></span>" +
        "<span style='flex-basis:100%;color:var(--ink-3)'>" +
        "无论真实 HR 是多少，天真分组都把它压向 0.2–0.55 这一带——因为「移植组」里的人必须先活过等待期，这段「不死时间」被错误地算成了移植的保护作用。" +
        "时变分析（用 0/1 指示变量、在等待结束时切换）几乎无偏。" +
        "注意：这条曲线是用模拟算的，每次 n = 500、重复 " + D.nrep + " 次；真实研究中样本更小，偏倚只会更不稳定。" +
        "</span>";
    }

    slider.addEventListener("input", function () {
      sliderOut.textContent = (+slider.value).toFixed(1);
      draw();
    });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**正确的做法**：定义时变指示变量

$$
X_1(t)=\begin{cases}0,& \text{患者在 }t\text{ 之前未接受移植}\\ 1,& \text{已接受}\end{cases}
$$

模型为

$$
h_i(t)=\exp\{\eta_i+\beta_1x_{1i}(t)\}h_0(t)
$$

其中 $\eta_i$ 是基线协变量的线性组合。$e^{\beta_1}$ 的含义：两个基线协变量相同的人，在时刻 $t$ **已经移植**相对于**尚未移植**的风险比。这样"等待期"被正确地算作未移植状态，不死时间不再被误记。

> **作者的观点**：Collett 用 Crowley 和 Hu (1977) 的斯坦福心脏移植数据说明这一点，并明确指出：移植组与非移植组"在时间原点上不可比"，因此**无法找到一个可以用标准方法分析的共同时间原点**。时变变量是解决这个问题的钥匙。

**Cox–Oakes 的改进**。移植的效应通常不是恒定的：刚移植时风险可能升高（手术、排异），随后下降。Cox 和 Oakes (1984) 建议把 $\beta_1x_{1i}(t)$ 换成

$$
\beta_1+\beta_2\exp\{-\beta_3(t-t_1)\},\qquad t>t_1
$$

其中 $t_1$ 是移植时刻。于是移植后的相对风险从 $e^{\beta_1+\beta_2}$（刚移植时）指数衰减到 $e^{\beta_1}$（远期）。若 $\beta_1<0$，远期风险低于未移植。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 8.5　Cox–Oakes 的移植效应：先升后降</p>
    <p class="viz-sub">$h_i(t)/h_0(t)=\exp\{\eta_i+\beta_1+\beta_2e^{-\beta_3(t-t_1)}\}$，$t&gt;t_1$。图中取 $\eta_i=0$、$\beta_1=-0.5$、$\beta_2=0.9$，拖动 $\beta_3$ 看衰减速度。曲线是教学示意，参数不是书中估计值。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:220px">
        <label for="co-b3">衰减速率 β₃</label>
        <input type="range" id="co-b3" min="0.2" max="4" step="0.1" value="1.2">
        <output id="co-b3-val">1.2</output>
      </div>
      <div class="ctl" style="min-width:220px">
        <label for="co-b2">初始跳升 β₂</label>
        <input type="range" id="co-b2" min="0" max="1.8" step="0.1" value="0.9">
        <output id="co-b2-val">0.9</output>
      </div>
    </div>
    <div id="co-chart"></div>
    <div class="viz-readout" id="co-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("co-chart");
    if (!host) return;
    var b3s = document.getElementById("co-b3");
    var b2s = document.getElementById("co-b2");
    var b3o = document.getElementById("co-b3-val");
    var b2o = document.getElementById("co-b2-val");
    var readout = document.getElementById("co-readout");

    var B1 = -0.5;

    function draw() {
      var b3 = +b3s.value, b2 = +b2s.value;
      var pts = [];
      for (var k = 0; k <= 300; k++) {
        var t = 5 * k / 300;
        pts.push([t, Math.exp(B1 + b2 * Math.exp(-b3 * t))]);
      }
      var ys = pts.map(function (p) { return p[1]; });
      var hi = Math.max(1.15, Math.max.apply(null, ys) * 1.12);

      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 320, margin: { top: 24, right: 30, bottom: 50, left: 66 },
        xDomain: [0, 5], yDomain: [0, hi], xTicks: 6, yTicks: 5,
        xLabel: "移植后时间 t − t₁（年）", yLabel: "风险比 h(t)/h₀(t)",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      c.setScales([0, 5], [0, hi]).axes();

      c.hline(1, { color: "var(--line-strong)", dash: "4 4" });
      c.label(4.9, 1, "未移植者的风险（=1）", { color: "var(--ink-3)", anchor: "end", dy: -6 });

      c.line(pts, { color: "var(--series-1)", width: 2.6 });
      c.dots([[0, Math.exp(B1 + b2)]], { color: "var(--series-2)", r: 5.2 });
      c.label(0, Math.exp(B1 + b2), "移植瞬间", { color: "var(--series-2)", dx: 8, dy: -6 });

      var far = Math.exp(B1);
      c.hline(far, { color: "var(--series-2)", dash: "3 4" });
      c.label(4.9, far, "远期 e^{β₁} = " + far.toFixed(2),
        { color: "var(--series-2)", anchor: "end", dy: -6 });

      var half = Math.log(2) / b3;
      readout.innerHTML =
        "<span><span class='k'>移植瞬间的 HR</span><b>" + Math.exp(B1 + b2).toFixed(2) + "</b></span>" +
        "<span><span class='k'>远期的 HR</span><b>" + far.toFixed(2) + "</b></span>" +
        "<span><span class='k'>效应衰减一半所需时间</span><b>" + half.toFixed(2) + " 年</b></span>" +
        "<span style='flex-basis:100%;color:var(--ink-3)'>" +
        "β₂ > 0 表示移植后风险先跳升（手术、排异、免疫抑制），随后按 e^{−β₃(t−t₁)} 衰减；β₁ < 0 表示远期风险低于未移植者。" +
        "如果 β₂ = 0，曲线就是一条水平线，退化为普通的 0/1 时变指示变量。" +
        "这个模型需要非线性最小化或专门的软件（Collett 特别提到这一点），普通 Cox 软件直接拟合不了。" +
        "</span>";
    }

    b3s.addEventListener("input", function () {
      b3o.textContent = (+b3s.value).toFixed(1); draw();
    });
    b2s.addEventListener("input", function () {
      b2o.textContent = (+b2s.value).toFixed(1); draw();
    });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **教学补充（"时变"不等于"因果"）**：把移植写成一个在 $t_1$ 切换的 0/1 变量，解决了**不死时间偏倚**，但没有解决**时依混杂**（time-dependent confounding）。如果医生的移植决定依赖于患者当前的病情（而病情又影响预后），那么 $\beta_1$ 仍然不是因果效应。要估计因果效应，需要边际结构模型（MSM）、结构嵌套模型（SNM）或 g-formula。这些超出本书范围，但作为统计师必须知道"时变 Cox ≠ 因果推断"。

### 8.6.3 例 8.3：卵巢癌，年龄的时变系数

**数据**：第 5 章的卵巢癌数据（表 5.6），26 位患者，12 个事件。

**基线模型**：

$$
\hat h_i(t)=\exp\{0.147\,\mathrm{Age}_i-0.796\,\mathrm{Treat}_i\}h_0(t),\qquad -2\log\hat L=54.148
$$

（我们复算：0.1466、$-0.7959$、54.1475，与书中一致。）

**时变系数模型**：令 $\mathrm{Tage}=\mathrm{Age}\times t$，

$$
\hat h_i(t)=\exp\{0.216\,\mathrm{Age}_i-0.664\,\mathrm{Treat}_i-0.0002\,\mathrm{Age}_i t\}h_0(t),\qquad -2\log\hat L=53.613
$$

（复算：0.2156、$-0.6636$、$-0.000203$、53.6132，一致。）

**检验**：$\Delta(-2\log\hat L)=0.53$，df = 1，$p=0.465$。不显著，**年龄的效应不随 time 变化**，PH 假定对年龄成立。

**怎么读这个模型**：

- 治疗的 HR：$e^{-0.664}=0.52$，与不含 $\mathrm{Tage}$ 时的 $e^{-0.796}=0.45$ 相差不大；
- 年龄的对数 HR 在时刻 $t$ 是 $0.216-0.0002t$。在 $t=500$ 天时是 $0.216-0.10=0.116$；在 $t=1000$ 天时是 $0.016$；在 $t=1080$ 天附近变号。也就是说，**如果这个模型是真的**，年龄的效应会随随访时间线性减弱，大约三年后归零。但因为检验不显著，这个"变号"没有证据支持。

> **教学补充（不要过度解读不显著的时变项）**：$\hat\beta_{\mathrm{Tage}}$ 的标准误很大（$p=0.465$），点估计的符号和大小都不稳定。正确结论是"没有证据表明年龄效应随时间变化"，而不是"年龄效应在三年后消失"。后者是把一个不显著的估计当真了——这是本章最常见的过度解读之一。

### 8.6.4 例 8.4：肝硬化，基线 vs 时变胆红素

这是全章最精彩、也最需要慢读的例子。**数据是人工构造的**，Collett 明确说明（"Although the data to be used in this example are artificial"）。12 位患者，6 位用 Liverol、6 位用安慰剂。

**变量**：`Time`、`Status`、`Treat`（0 = 安慰剂，1 = Liverol）、`Age`、`Lbr` = log(胆红素)。

**表 8.4：基线数据**

| 患者 | Time | Status | Treat | Age | Lbr |
|---|---|---|---|---|---|
| 1 | 281 | 1 | 0 | 46 | 3.2 |
| 2 | 604 | 0 | 0 | 57 | 3.1 |
| 3 | 457 | 1 | 0 | 56 | 2.2 |
| 4 | 384 | 1 | 0 | 65 | 3.9 |
| 5 | 341 | 0 | 0 | 73 | 2.8 |
| 6 | 842 | 1 | 0 | 64 | 2.4 |
| 7 | 1514 | 1 | 1 | 69 | 2.4 |
| 8 | 182 | 0 | 1 | 62 | 2.4 |
| 9 | 1121 | 1 | 1 | 71 | 2.5 |
| 10 | 1411 | 0 | 1 | 69 | 2.3 |
| 11 | 814 | 1 | 1 | 77 | 3.8 |
| 12 | 1071 | 1 | 1 | 58 | 3.1 |

**表 8.5：随访中的 log(胆红素)**

| 患者 | 随访时点与 Lbr |
|---|---|
| 1 | 47: 3.8；184: 4.9；251: 5.0 |
| 2 | 94: 2.9；187: 3.1；321: 3.2 |
| 3 | 61: 2.8；97: 2.9；142: 3.2；359: 3.4；440: 3.8 |
| 4 | 92: 4.7；194: 4.9；372: 5.4 |
| 5 | 87: 2.6；192: 2.9；341: 3.4 |
| 6 | 94: 2.3；197: 2.8；384: 3.5；795: 3.9 |
| 7 | 74: 2.9；202: 3.0；346: 3.0；917: 3.9；1411: 5.1 |
| 8 | 90: 2.5；182: 2.9 |
| 9 | 101: 2.5；410: 2.7；774: 2.8；1043: 3.4 |
| 10 | 182: 2.2；847: 2.8；1051: 3.3；1347: 4.9 |
| 11 | 167: 3.9；498: 4.3 |
| 12 | 108: 2.8；187: 3.4；362: 3.9；694: 3.8 |

**取值规则**：某时刻 $t$ 的 $\mathrm{Lbr}(t)$ 取**最近一次随访**的值；数值在读数之后立即改变。例如患者 1：

$$
\mathrm{Lbr}_1(t)=\begin{cases}3.2,& t\le47\\ 3.8,& 47<t\le184\\ 4.9,& 184<t\le251\\ 5.0,& 251<t\le281\end{cases}
$$

**分析一：只用基线 Lbr**

| 模型 | $-2\log\hat L$ |
|---|---|
| 空模型 | 25.121 |
| Age | 22.135 |
| Lbr | 21.662 |
| Age + Lbr | 18.475 |

（我们逐项复算，与表 8.6 完全一致。）

加入 Treat 后：$-2\log\hat L=13.293$，减少 $5.182$，df = 1，$p=0.023$。$\hat\beta_{\mathrm{Treat}}=-3.052$，$\mathrm{HR}=0.047$。

**分析二：时变 Lbr**

| 模型 | $-2\log\hat L$ |
|---|---|
| 空模型 | 25.121 |
| Age | 22.135 |
| Lbrt | 12.050 |
| Age + Lbrt | 11.145 |

（复算与表 8.7 完全一致。）

加入 Treat 后：$-2\log\hat L=10.676$，减少 $1.374$，df = 1，$p=0.241$。**不显著。**

最终模型：

$$
\hat h_i(t)=\exp\{3.605\,\mathrm{Lbr}_i(t)-1.479\,\mathrm{Treat}_i\}h_0(t)
$$

$\mathrm{Lbr}$ 相差 0.1 的 HR 是 $e^{0.3605}=1.43$（我们复算 1.434）。

**两个分析为什么给出相反的结论？**

Collett 给的解释是：治疗的作用可能是**改变胆红素水平**。在基线分析里，治疗效应是"总效应"（包含通过胆红素起效的部分）；在时变分析里，胆红素的变化被放进模型，治疗效应变成"直接效应"（不通过胆红素的部分），于是变小、不显著。

> **作者的观点**：这是 8.5.1 节"时变变量解释治疗差异"的实例。治疗不是无效，而是**通过改善肝功能起效**。

> **教学补充（但这个解释要打折扣）**：这个数据是**人工构造**的，所以"治疗通过胆红素起效"是构造者写进去的故事，不是从真实数据里发现的规律。更重要的是，即使数据是真的，这里的因果解释也需要额外假定：胆红素是中介而非混杂，且测量没有误差。Collett 用这个例子是为了演示方法，不是给出临床结论。读的时候要记住这一点。

**表 8.8：基线累积风险**

| $t$ | $\tilde H_0(t)$ |
|---|---|
| 0 | 0.000 |
| 281 | $0.009\times10^{-6}$ |
| 384 | $0.012\times10^{-6}$ |
| 457 | $0.541\times10^{-6}$ |
| 814 | $0.908\times10^{-6}$ |
| 842 | $1.577\times10^{-6}$ |
| 1071 | $3.318\times10^{-6}$ |
| 1121 | $6.007\times10^{-6}$ |
| 1514 | $6.053\times10^{-6}$ |

我们逐行复算，与表 8.8 一致。累积风险非线性上升，说明基线风险随时间增加。

> **为什么数值这么小？** 因为基线是 $\mathrm{Lbr}(t)=0$、$\mathrm{Treat}=0$ 的人——log(胆红素) = 0 意味着胆红素 1 μmol/L，现实中不存在。所以基线本身没有临床意义，只是数学参照点。Collett 因此不画 $\tilde S_0(t)$，而是画 $\mathrm{Lbr}=3$ 的人的生存函数（图 8.5）。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 8.6　肝硬化：时变胆红素的阶梯轨迹与条件生存</p>
    <p class="viz-sub">左：12 位患者的 log(胆红素) 阶梯轨迹（表 8.4 + 8.5），竖线是死亡。右：由式 (8.5) 算出的"活过下一个 360 天"的条件概率。拖动滑块选择患者。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="cir-id">患者</label>
        <select id="cir-id"></select>
      </div>
      <div class="ctl">
        <label for="cir-view">图形</label>
        <select id="cir-view">
          <option value="cond" selected>条件生存概率 P(t, t+360)</option>
          <option value="lbr">该患者的 Lbr(t)</option>
        </select>
      </div>
    </div>
    <div id="cir-chart"></div>
    <div class="viz-readout" id="cir-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("cir-chart");
    if (!host) return;
    if (!window.SurvData || !window.SurvData.ch08) return;

    var D = window.SurvData.ch08;
    var PAT = D.cirrh;
    var STEPS = D.cirrhSteps;
    var TD = D.cirrhTD;
    var sel = document.getElementById("cir-id");
    var view = document.getElementById("cir-view");
    var readout = document.getElementById("cir-readout");

    PAT.forEach(function (p) {
      var o = document.createElement("option");
      o.value = p.patient;
      o.textContent = "患者 " + p.patient + "（" + (p.treat ? "Liverol" : "安慰剂") +
        "，" + p.time + " 天" + (p.status ? "，死亡" : "，删失") + "）";
      sel.appendChild(o);
    });
    sel.value = "7";

    var bL = TD.beta_lbrt, bT = TD.beta_treat;

    function Htab(t) {
      var T = TD.Htab_t, V = TD.Htab_v, k = 0;
      for (var i = 0; i < T.length; i++) if (T[i] <= t + 1e-9) k = i;
      return V[k];
    }
    function stepAt(id, t) {
      var s = STEPS.filter(function (x) { return x.id === id; })[0];
      if (!s) return null;
      var v = s.v[0];
      for (var i = 0; i < s.t.length; i++) if (s.t[i] <= t + 1e-9) v = s.v[i];
      return v;
    }
    function lpAt(id, t) {
      var p = PAT.filter(function (x) { return x.patient === id; })[0];
      return bL * stepAt(id, t) + bT * p.treat;
    }
    function condAt(id, t) {
      return Math.exp(-(Htab(t + 360) - Htab(t)) * Math.exp(lpAt(id, t)));
    }

    function draw() {
      var id = +sel.value;
      var p = PAT.filter(function (x) { return x.patient === id; })[0];
      var s = STEPS.filter(function (x) { return x.id === id; })[0];
      var mode = view.value;
      var tmax = 1800;

      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 340, margin: { top: 24, right: 30, bottom: 50, left: 64 },
        xDomain: [0, tmax], yDomain: [0, mode === "cond" ? 1.02 : 6.0],
        xTicks: 6, yTicks: 5,
        xLabel: "时间（天）", yLabel: mode === "cond" ? "P(t, t+360)" : "log(胆红素)",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      c.setScales([0, tmax], [0, mode === "cond" ? 1.02 : 6.0]).axes();

      if (mode === "cond") {
        // 条件概率只在各 360 天区间的起点有定义（与表 8.9 一致）。
        // 不在细网格上取值：Nelson–Aalen 的 H0 在两次事件之间是平的，
        // 细网格会算出"区间内无事件 → 条件概率 = 1"的假象。
        var starts = D.cirrhCond.t;
        var pts = starts.map(function (t) { return [t, condAt(id, t)]; });
        c.step(pts, { color: "var(--series-1)", width: 2.4 });
        c.dots(pts, { color: "var(--series-1)", r: 4.0 });
        c.hline(1, { color: "var(--line-strong)", dash: "3 4" });
        if (id === 1 || id === 7) {
          var tab = id === 1 ? D.cirrhCond.p1 : D.cirrhCond.p7;
          var tpts = D.cirrhCond.t.map(function (x, i) { return [x, tab[i]]; });
          c.dots(tpts, { color: "var(--series-2)", r: 5.0 });
        }
      } else {
        // 阶梯 Lbr 轨迹：v[0] 用于 [0, t[1])，v[k] 用于 [t[k], t[k+1])
        var sp = [[0, s.v[0]]];
        for (var i = 1; i < s.t.length; i++) {
          sp.push([s.t[i], s.v[i]]);
        }
        sp.push([s.end, s.v[s.v.length - 1]]);
        c.step(sp, { color: "var(--series-1)", width: 2.4 });
        for (var j = 1; j < s.t.length; j++) {
          c.vline(s.t[j], { color: "var(--line)", dash: "2 4" });
        }
        c.dots([[0, s.v[0]]], { color: "var(--series-1)", r: 4.2 });
        for (var k = 1; k < s.t.length; k++) {
          c.dots([[s.t[k], s.v[k]]], { color: "var(--series-1)", r: 4.2 });
        }
      }

      // 死亡/删失标记
      c.vline(p.time, { color: "var(--series-2)", dash: "4 3" });
      c.label(p.time, mode === "cond" ? 0.95 : 5.6,
        p.status ? "死亡" : "删失", { color: "var(--series-2)", anchor: "end", dx: -4 });

      var txt = "<span><span class='k'>患者</span><b>" + id + "</b></span>" +
        "<span><span class='k'>治疗</span><b>" + (p.treat ? "Liverol" : "安慰剂") + "</b></span>" +
        "<span><span class='k'>基线 Lbr</span><b>" + p.lbr.toFixed(1) + "</b></span>";
      var c0 = condAt(id, 0), c360 = condAt(id, 360), c720 = condAt(id, 720);
      txt += "<span><span class='k'>P(0,360)</span><b>" + c0.toFixed(3) + "</b></span>" +
        "<span><span class='k'>P(360,720)</span><b>" + c360.toFixed(3) + "</b></span>" +
        "<span><span class='k'>P(720,1080)</span><b>" + c720.toFixed(3) + "</b></span>";
      txt += "<span style='flex-basis:100%;color:var(--ink-3)'>" +
        "条件概率不必递减——它以「活到区间起点」为前提。患者 7 的曲线在前三个区间接近 1，到 1080 天之后骤降，因为那时 Lbr 已经升到 3.9–5.1。" +
        "患者 1 在 360 天之后的区间概率几乎为 0：Lbr = 5.0，风险极高。" +
        "橙色点是表 8.9 的书中值（患者 1、7 才有）。" +
        "（若图形选「Lbr(t)」，看到的是阶梯轨迹：数值在每次读数之后立即改变，两次随访之间保持不变。）" +
        "</span>";
      readout.innerHTML = txt;
    }

    sel.addEventListener("change", draw);
    view.addEventListener("change", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**表 8.9：条件生存概率**

| 区间 | 患者 1 $\tilde P_1$ | 患者 7 $\tilde P_7$ |
|---|---|---|
| 0– | 0.999 | 1.000 |
| 360– | 0.000 | 0.994 |
| 720– | 0.000 | 0.969 |
| 1080– | 0.000 | 0.457 |
| 1440– | 0.045 | 0.364 |

我们用式 (8.5) 复算，**与书中完全一致**。关键在于：书中用的是**表 8.8 的四舍五入阶梯值**，1440 处取 $6.007\times10^{-6}$，1800 处沿用 $6.053\times10^{-6}$。如果用精确的 Nelson–Aalen 值，末行会变成 0.047 / 0.368。这个细节说明：**报告条件概率时，H0 的取值口径要写清楚**，否则别人复算不出来。

**期望死亡数 vs 观测死亡数**：

| 区间 | 期望 | 观测 |
|---|---|---|
| 0–360 | 0.02 | 1 |
| 360–720 | 2.46 | 2 |
| 720–1080 | 5.63 | 3 |
| 1080–1440 | 6.70 | 1 |
| 1440–1800 | 3.16 | 1 |

（书中为 0.02、2.46、5.64、6.53、3.16。第 1、2、5 个区间完全一致，第 3 个差 0.01，第 4 个差 0.17。第 4 个区间的差异我们没有完全复现，原因可能是该区间 Lbr 取值的时点约定或 H0 增量的算法不同；**这里如实说明，不强行凑数**。）

模型明显**高估**了后三个区间的死亡数（6.70 vs 1、3.16 vs 1）。Collett 的评论是：样本只有 12 人，这个比较"不能提供很可靠的模型预测能力评估"。我们的复算支持这个判断——期望值与观测值的差距很大，但 12 人的数据本来就没有检验这种差距的能力。

> **教学补充（为什么期望值会系统性偏高）**：这个模型用 Lbr(t) 的**当前值**预测**下一区间**的风险。但胆红素在区间内还会继续变化，而模型假定它不变。对病情恶化的患者，这个假定会低估风险；对病情改善的患者，会高估风险。这里 12 人中有 8 人在末段胆红素明显上升，模型却用区间起点的值，理论上应该**低估**风险才对。实际是高估，说明模型的函数形式（线性 log 胆红素、比例风险）本身可能不合适。**这正是"非正式检查"的价值：它不能告诉你哪里错了，但能告诉你"有地方不对"。**

---

## 8.7 纵向数据与生存数据的联合模型

### 8.7.1 为什么需要联合模型

8.6 节的做法把时变变量当成**阶梯函数**：两次测量之间取值不变。这有两个问题：

1. **不真实**。胆红素是连续变化的，阶梯只是近似；
2. **忽略测量误差**。观测到的 Lbr 是"真实值 + 误差"，直接把观测值当真实值放进模型，会让系数**向 0 偏**（回归稀释，regression dilution）。

更重要的是：8.6 节把纵向变量当成"外生给定的一条轨迹"，但它其实是**每个个体自己的随机过程**。有的人基线高、下降快；有的人基线低、波动大。这些个体差异本身可能就与生存相关。

联合模型（joint model）的思路是：

> 用一个**随机效应模型**描述纵向变量的真实轨迹，用一个**生存模型**描述风险，两者通过"真实轨迹的当前值"连接，并用同一个随机效应把两部分绑在一起，**同时估计**。

### 8.7.2 纵向子模型

**最简单的形式**：每个个体一条直线，截距和斜率因人而异。

$$
y_{ij}=\beta_{0i}+\beta_{1i}t_{ij}+\epsilon_{ij} \tag{8.6}
$$

$y_{ij}$ 是第 $i$ 个人第 $j$ 次测量的值，$t_{ij}$ 是测量时刻。$\beta_{0i}$、$\beta_{1i}$ 是**固定效应**（每个人自己的截距与斜率），$\epsilon_{ij}\sim N(0,\sigma_\epsilon^2)$ 独立。

这个模型的问题很实际：256 个患者就有 512 个参数。而且它假定同一个人的多次测量**相互独立**——这几乎肯定不对。

**随机效应版本**：把 $\beta_{0i}$、$\beta_{1i}$ 看成从总体分布里抽出来的：

$$
\beta_{0i}=\beta_0+u_{0i},\qquad \beta_{1i}=\beta_1+u_{1i}
$$

$$
y_{ij}=\beta_0+\beta_1t_{ij}+u_{0i}+u_{1i}t_{ij}+\epsilon_{ij} \tag{8.7}
$$

其中 $u_{0i}\sim N(0,\sigma_0^2)$、$u_{1i}\sim N(0,\sigma_1^2)$。$\beta_0,\beta_1$ 是**总体平均**截距与斜率，$u_{0i},u_{1i}$ 是个体偏离。

**为什么这样就产生了相关性？** 对同一个人的两次测量 $t_{ij}$ 与 $t_{ij'}$：

$$
\begin{aligned}
\operatorname{cov}(y_{ij},y_{ij'})
&=\operatorname{cov}(u_{0i}+u_{1i}t_{ij}+\epsilon_{ij},\;u_{0i}+u_{1i}t_{ij'}+\epsilon_{ij'})\\
&=\sigma_0^2+\sigma_1^2t_{ij}t_{ij'}
\end{aligned}
$$

（交叉项因为 $u_{0i}\perp u_{1i}$、$\epsilon\perp u$ 而消失。）相关系数是

$$
\rho_{jj'}=\frac{\sigma_0^2+\sigma_1^2t_{ij}t_{ij'}}
{\sqrt{(\sigma_0^2+\sigma_1^2t_{ij}^2+\sigma_\epsilon^2)(\sigma_0^2+\sigma_1^2t_{ij'}^2+\sigma_\epsilon^2)}}
$$

两个性质值得记住：

- **方差随时间增大**：$\operatorname{var}(y_{ij})=\sigma_0^2+\sigma_1^2t_{ij}^2+\sigma_\epsilon^2$，$t$ 越大越分散；
- **相关随测量间隔增大而减小**：两次测量隔得越远，$u_{1i}t$ 这一项越难"对齐"，相关性越弱。

**允许截距与斜率相关**：把 $u_i=(u_{0i},u_{1i})'$ 设为二元正态，协方差矩阵

$$
\boldsymbol V=\begin{pmatrix}\sigma_0^2 & \rho\sigma_0\sigma_1\\ \rho\sigma_0\sigma_1 & \sigma_1^2\end{pmatrix}
$$

$\rho<0$ 意味着"基线高的人下降快"，$\rho>0$ 意味着"基线高的人下降慢"。

**加入基线协变量**：

$$
y_{ij}=\boldsymbol\beta'\boldsymbol x_i+\beta_0+\beta_1t_{ij}+u_{0i}+u_{1i}t_{ij}+\epsilon_{ij} \tag{8.8}
$$

这是标准的线性混合模型。$y_{ij}$ 的边际分布是正态，均值 $\boldsymbol\beta'\boldsymbol x_i+\beta_0+\beta_1t_{ij}$，方差 $\sigma_0^2+\sigma_1^2t_{ij}^2+\sigma_\epsilon^2+2\rho\sigma_0\sigma_1t_{ij}$。

**把观测值与真实值分开**：把纵向变量看成时间的连续函数 $Y(t)$，观测值是它的一个带误差的快照：

$$
y_i(t)=m_i(t)+\epsilon_i(t) \tag{8.9}
$$

$$
m_i(t)=\beta_0+\beta_1t+u_{0i}+u_{1i}t
$$

$m_i(t)$ 是**真实轨迹**（true response profile），也是联合模型里进入生存部分的那一项。这一点很关键：**联合模型用的是 $m_i(t)$，不是观测到的 $y_i(t)$**。这既处理了测量误差，也允许在两次测量之间插值——因为 $m_i(t)$ 是一个定义在连续时间上的函数。

### 8.7.3 生存子模型与联合似然

**生存部分**：

$$
h_i(t)=\exp\{\boldsymbol\beta'\boldsymbol x_i+\alpha m_i(t)\}h_0(t) \tag{8.10}
$$

$\alpha$ 是**关联参数**：真实纵向值每增加 1 个单位，事件风险的对数增加 $\alpha$。它把纵向过程与生存过程连接起来。

对应的生存函数：

$$
S_i(t)=\exp\left\{-\int_0^t\exp\{\boldsymbol\beta'\boldsymbol x_i+\alpha m_i(v)\}h_0(v)\,dv\right\} \tag{8.11}
$$

**联合似然**：把纵向与生存两部分乘起来，再对随机效应积分。

- 纵向部分：给定 $u_i$，$\boldsymbol y_i$ 服从多元正态，密度记为 $L_L(\boldsymbol\phi_L,u_i)$；
- 生存部分：给定 $u_i$，个体 $i$ 的似然是 $h_i(t_i)^{\delta_i}S_i(t_i)$，记为 $L_S(\boldsymbol\phi_S,u_i)$；
- 随机效应 $u_i$ 的密度 $f(u_i;\boldsymbol\phi_U)$，多元正态。

整体似然：

$$
\prod_{i=1}^{n}\int_{-\infty}^{\infty}L_L(\boldsymbol\phi_L,u_i)\,L_S(\boldsymbol\phi_S,u_i)\,f(u_i;\boldsymbol\phi_U)\,du_i
$$

这个积分**没有解析解**，只能用数值方法（Gauss–Hermite 求积、Laplace 近似、或 MCMC）。这就是为什么联合模型计算量大、需要专门软件。

**模型比较**：嵌套模型用 $-2\log\hat L$，非嵌套（例如不同的基线风险形式）用 AIC。

> **教学补充（联合模型与 8.6 节的关系）**：8.6 节的时变 Cox 可以看成联合模型的一个**特例**——把 $m_i(t)$ 换成观测值 $y_i(t)$、把随机效应方差设为 0。联合模型多出来的部分（随机效应、测量误差）让它能回答 8.6 节回答不了的问题：**"如果这个人的真实指标下降 10 个单位，风险会变多少？"** 而不是"观测值高 10 个单位的人风险高多少？"

### 8.7.4 例 8.5–8.9：主动脉瓣置换

**数据**：256 位接受主动脉瓣置换的患者，随访 10 年，反复测量左心室质量指数（LVMI）。数据在 `joineR` 包的 `heart.valve` 数据集里。

> **诚实声明**：本机没有 `joineR` / `JM` / `joineRML`，也没有 `heart.valve` 数据。**例 8.5–8.9 与表 8.10、8.11、图 8.6–8.9 的全部数字我们都没有独立复现**，下面引用时都注明"书中报告"。联合模型的似然结构、积分、比较方法是讲清楚了的；具体数值请以原书为准，或用 `joineR` 自行复现。

**例 8.5：数据与响应轮廓**。表 8.10 给出前 5 位患者的记录；图 8.6 是 256 人的 LVMI 轨迹（spaghetti plot）。图上几乎看不出总体趋势，只有"最初几年可能下降"的模糊印象。

**例 8.6：逐人直线**。对每个人拟合一条直线（式 8.6），得到图 8.7。斜率有正有负，个体差异很大。总体直线是 $162.126-0.701t$，斜率不显著（$P=0.41$）。

**例 8.7：随机截距与斜率**。拟合 (8.7)，书中报告：

- $\hat\beta_0=164.46$，$\hat\beta_1=-1.66$（斜率 $P=0.060$）；
- $\hat\sigma_0^2=3881.91$，$\hat\sigma_1^2=61.39$；
- $\beta_0$ 的 95% 区间 $(42.34,\,286.58)$，$\beta_1$ 的 $(-17.02,\,13.70)$。

图 8.8 显示拟合的个体直线。与图 8.7 比，斜率**明显向 0 收缩**——这就是随机效应模型的**收缩**（shrinkage）：极端斜率因为"从正态总体里抽出来"的假定而被拉向均值。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 8.7　随机效应为什么会"收缩"斜率</p>
    <p class="viz-sub">模拟数据（教学用，非 heart.valve）：40 位个体、每人 5 次测量，真实截距 $\sim N(155,55^2)$、斜率 $\sim N(-1.5,7^2)$。横轴是逐人 OLS 斜率，纵轴是随机效应模型给出的 BLUP 斜率。虚线是 $y=x$。</p>
  </div>
  <div class="viz-body">
    <div id="shr-chart"></div>
    <div class="viz-readout" id="shr-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("shr-chart");
    if (!host) return;
    if (!window.SurvData || !window.SurvData.ch08Shrink) return;

    var D = window.SurvData.ch08Shrink;
    var readout = document.getElementById("shr-readout");

    var pts = D.ols1.map(function (v, i) { return [v, D.re1[i]]; });
    var xs = pts.map(function (p) { return p[0]; });
    var ys = pts.map(function (p) { return p[1]; });
    var lo = Math.min.apply(null, xs.concat(ys)) - 2;
    var hi = Math.max.apply(null, xs.concat(ys)) + 2;

    host.innerHTML = "";
    var c = new window.Surv.Chart(host, {
      height: 340, margin: { top: 24, right: 30, bottom: 50, left: 66 },
      xDomain: [lo, hi], yDomain: [lo, hi], xTicks: 6, yTicks: 6,
      xLabel: "逐人 OLS 斜率", yLabel: "随机效应模型斜率（BLUP）",
      xFormat: function (v) { return v.toFixed(0); },
      yFormat: function (v) { return v.toFixed(0); }
    });
    c.setScales([lo, hi], [lo, hi]).axes();

    c.line([[lo, lo], [hi, hi]], { color: "var(--line-strong)", width: 1.2, dash: "5 4" });
    c.label(hi * 0.8, hi * 0.8, "y = x（无收缩）", { color: "var(--ink-3)", dx: 8, dy: -8 });

    // 总体平均斜率
    c.hline(D.beta1, { color: "var(--series-2)", dash: "4 3" });
    c.label(lo + 1, D.beta1, "总体平均斜率 " + D.beta1.toFixed(2),
      { color: "var(--series-2)", dy: -6 });

    c.dots(pts, { color: "var(--series-1)", r: 4.0 });

    readout.innerHTML =
      "<span><span class='k'>OLS 斜率标准差</span><b>" + D.sd_ols.toFixed(2) + "</b></span>" +
      "<span><span class='k'>随机效应斜率标准差</span><b>" + D.sd_re.toFixed(2) + "</b></span>" +
      "<span><span class='k'>收缩比例</span><b>" +
      ((1 - D.sd_re / D.sd_ols) * 100).toFixed(0) + "%</b></span>" +
      "<span style='flex-basis:100%;color:var(--ink-3)'>" +
      "点都在 y=x 下方（斜率大的）或上方（斜率小的），整体更靠近水平虚线——这就是收缩。" +
      "越极端的斜率被拉得越多。机制是：随机效应模型假定个体斜率来自一个正态总体，极端值在正态分布下先验概率低，数据必须「足够强」才能把它留在远处。" +
      "代价是：如果真实分布是双峰的（例如有两类患者），这个假定会把两峰拉成一峰。" +
      "</span>";
    host.closest("[data-viz]").__redraw = draw;
  }
  function draw() {}
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **教学补充（收缩的代价）**：收缩不是"纠错"，是**用假定换稳定性**。如果正态随机效应的假定对，收缩降低均方误差；如果不对（例如斜率真的来自两个亚群），收缩会把有意义的差异抹平。判断办法：画个体轨迹、看随机效应的分布是否近似正态、做后验预测检查。

**例 8.8：联合模型（表 8.11）**。书中报告了三种生存子模型的联合拟合结果（Cox / 分段指数 / Weibull）：

| 项目 | Cox | 分段指数 | Weibull |
|---|---|---|---|
| 纵向：截距 | 151.106 (13.037) | 155.060 (15.879) | 155.323 (15.873) |
| 纵向：时间 | $-1.245$ (0.835) | $-1.264$ (0.908) | $-1.285$ (0.915) |
| 纵向：女性 | $-34.367$ (6.523) | $-33.495$ (6.709) | $-33.383$ (6.702) |
| 纵向：DM | $-17.614$ (10.083) | $-20.731$ (11.511) | $-20.600$ (11.483) |
| 生存：年龄 | 0.102 (0.008) | 0.106 (0.019) | 0.099 (0.018) |
| 生存：$\alpha$ | 0.008 (0.003) | 0.008 (0.003) | 0.008 (0.003) |
| $\operatorname{var}(u_{0i})$ | 3600.35 | 3541.92 | 3552.04 |
| $\operatorname{var}(u_{1i})$ | 54.89 | 54.76 | 55.92 |
| $\hat\rho$ | $-0.59$ | $-0.59$ | $-0.60$ |
| $\operatorname{var}(\epsilon_i)$ | 1292.36 | 1308.15 | 1305.89 |
| $-2\log\hat L$ | 11069 | 10887 | 10892 |
| AIC | 11107 | 10937 | **10934** |

（表中只摘了主要行；完整表见原书表 8.11。这些数字我们**没有复现**。）

读法：

- 纵向部分：女性 LVMI 显著更低（$P<0.001$），糖尿病患者更低（$P=0.081$），时间效应边缘（$P=0.136$）；
- 生存部分：年龄每增加 1 岁，死亡风险增加约 11%（$e^{0.102}=1.107$，$P<0.001$）；
- $\hat\alpha=0.008$，$P=0.001$。LVMI 真实值每增加 100，风险增加 $e^{0.8}=2.23$ 倍（书中写 2.30，用的是 $e^{100\hat\alpha}$ 的未舍入值）；
- $\hat\rho=-0.59$：基线 LVMI 高的人下降更快；
- 三个模型的 AIC 分别是 11107、10937、10934，Weibull 最小。分段指数 $-2\log\hat L$ 最小（10887），但它的基线风险用了 6 个参数，AIC 反而略大。

> **为什么三种生存子模型给出几乎一样的 $\alpha$？** 因为 $\alpha$ 主要由纵向轨迹与事件时间的**关联**识别，对基线风险的形状不敏感。这是联合模型的一个优点：关联参数的估计比较稳健。相反，基线风险的形状对生存预测影响很大，所以要用 AIC 去选。

**例 8.9：联合模型的扩展**。书中演示了几种扩展：

1. **非线性纵向轨迹**：把 $m_i(t)$ 换成二次、三次或限制性立方样条。二次模型 AIC 10926，三次 10920，三次样条（3 个内部节点）10885——最好。
2. **轨迹的斜率**：$h_i(t)=\exp\{\beta_{13}a_i+\alpha_1m_i(t)+\alpha_2m_i'(t)\}h_0(t)$，$\hat\alpha_2=0.0018$（SE 0.0488，$P=0.97$），不显著。
3. **轨迹的累积**：$h_i(t)=\exp\{\beta_{13}a_i+\alpha\int_0^tm_i(v)dv\}h_0(t)$，$\hat\alpha=0.0008$（SE 0.0006，$P=0.21$），AIC 10927，也不显著。

结论：**只有"当前值"与风险相关；斜率和累积值都没有额外贡献。**

> **教学补充（这三个扩展在回答不同的问题）**：
> - 当前值：$m(t)$ 高 → 此刻风险高。这是"状态"效应。
> - 斜率：$m'(t)$ 陡 → 此刻风险高，即使 $m(t)$ 相同。这是"趋势"效应（例如肿瘤快速增大）。
> - 累积：$\int m$ 大 → 风险高。这是"暴露总量"效应（例如累积吸烟量）。
>
> 三者可以同时显著，也可以只有一个显著。选哪个，取决于**临床机制**，不是统计拟合。

**图 8.9**：比较了直线（相关/不相关随机效应）、二次、三次、三次样条的拟合轨迹。所有模型都落在样条的 95% 置信带内，很难区分。但样条提示：**术后两年 LVMI 下降，之后趋于稳定甚至回升**。这个"先降后升"的模式，直线模型完全看不到。

---

## 8.8 延伸阅读（原书 8.8 节）

Collett 列了几条线：

- **理论来源**：Cox (1972) 首次提出时变变量的偏似然；Cox (1975) 展开讨论；Kalbfleisch 和 Prentice (2002) 有完整构造。
- **分类**：Prentice 和 Kalbfleisch (1979) 提出内部/外部的区分。
- **综述**：Andersen (1992) 综述时变变量的用法，例 8.4 的肝硬化数据部分基于此文。
- **实践陷阱**：Therneau 和 Grambsch (2000)、Therneau (2022) 讨论了常见误解；Altman 和 De Stavola (1994) 讨论了实际问题并给出条件生存概率。
- **骨髓移植数据**：Klein 和 Moeschberger (2005) 有完整数据集与详细例子。
- **心脏移植**：Crowley 和 Hu (1977)、Cox 和 Oakes (1984) 的斯坦福数据。
- **参数模型**：Petersen (1986) 展示了如何拟合含时变变量的参数模型；Royston–Parmar 模型可以通过"时变变量 × 样条基"扩展。
- **纵向数据**：Diggle et al. (2002)、Verbeke 和 Molenberghs (2000)、Fitzmaurice et al. (2011) 等。
- **联合模型**：Rizopoulos (2012) 是标准参考，配 R 包 `JM`；Elashoff et al. (2017) 是另一本入门；综述有 Tsiatis 和 Davidian (2004) 等。

> **教学补充（如果你要做真实分析）**：R 里的工具链大致是：
> - 时变 Cox：`survival::coxph(Surv(start, stop, status) ~ ...)`，或 `tt()` 处理显式时间函数；
> - 联合模型：`JM::jointModel()`、`joineRML::mjoint()`、`nlme`/`lme4` 做纵向部分；
> - 因果推断下的时变混杂：`ipw`、`WeightIt`、`gfoRmula`；
> - 诊断：`survival::cox.zph()`（对时变模型要谨慎，PH 本来就不成立）、`JM::residuals()`。
>
> 本章的 `code/chapter-08.R` 复现了例 8.1–8.4 与表 8.3、8.6–8.9；例 8.5–8.9 需要 `joineR`，本机没有安装，讲义中已注明"书中报告"。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 8.1　内部还是外部？</div>
<p>判断下列变量属于内部变量还是外部变量，并说明理由：(a) 随访中每次复查的收缩压；(b) 患者所在城市当月的 PM2.5 均值；(c) 按方案在第 6 个月把剂量减半的用药记录；(d) 是否发生移植物抗宿主病；(e) 患者的当前年龄。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a) 内部</strong>。只有患者活着才能测血压；而且血压本身受疾病进程影响。</p>
<p><strong>(b) 外部</strong>。PM2.5 不依赖某个患者是否存活，且对所有同城患者是同一个值（属于"完全独立于个体"的外部变量）。</p>
<p><strong>(c) 外部</strong>。剂量按方案预先确定，未来取值已知。</p>
<p><strong>(d) 内部</strong>。移植物抗宿主病只在患者存活、移植成功后才可能发生，且它的发生与生存强相关。</p>
<p><strong>(e) 特殊</strong>：年龄本身是外部变量（未来取值完全可预测），但如果以线性项进入 Cox 模型，它在偏似然中**完全抵消**（8.2.4 节）。所以"外部"不等于"有用"。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.2　为什么不能用最近观测值</div>
<p>某研究每 3 个月测一次 CD4 计数。某患者在 12 个月时测得 350，15 个月时测得 300，18 个月时死亡。若要用 16 个月时的 CD4 作为时变协变量，下列做法哪个对？(a) 用 300；(b) 用 350 与 300 的线性插值 317；(c) 用 350。分别说明理由。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>正确答案：(c) 用 350。</strong></p>
<p>(a) 300 是 15 个月的测量值，在 16 个月时**已经发生**——等等，这里要小心：15 &lt; 16，所以 300 在 16 个月时是已知的。按"最后观测值"规则，应该用 300，不是 350。</p>
<p><strong>重新读题</strong>：如果问的是"16 个月时的值"，最后观测值是 15 个月的 300。所以正确答案是 **(a) 300**。</p>
<p>(b) 错。插值需要 18 个月的值，而 18 个月时患者已死亡——用 18 个月的值就是用了未来信息（而且那时根本没有测量）。</p>
<p>(c) 错。350 是 12 个月的值，15 个月有更新的测量，用 350 是丢弃了已知信息，虽然不违法但不合理。</p>
<p><strong>关键点</strong>：判断"是否用了未来信息"，看的是**测量时刻**是否晚于当前时刻 $t$，而不是数值大小。本题中 15 &lt; 16，所以 15 个月的值合法。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.3　年龄抵消的边界</div>
<p>(a) 证明：若模型为 $h_i(t)=\exp\{\beta_1x_i+\beta_2(x_i+t)\}h_0(t)$，其中 $x_i$ 是基线年龄，则 $\beta_2$ 不可识别。(b) 若模型改为 $h_i(t)=\exp\{\beta_1x_i+\beta_2(x_i+t)^2\}h_0(t)$，$\beta_2$ 还能识别吗？为什么？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> 偏似然第 $i$ 项的分子是 $\beta_1x_i+\beta_2(x_i+t_i)$，分母是 $\log\sum_{l\in R(t_i)}\exp\{\beta_1x_l+\beta_2(x_l+t_i)\}$。分母中的 $\beta_2t_i$ 对风险集里所有人相同，可以提出来：$\beta_2t_i+\log\sum_l\exp\{(\beta_1+\beta_2)x_l\}$。分子减分母，$\beta_2t_i$ 抵消，剩下 $(\beta_1+\beta_2)x_i-\log\sum_l\exp\{(\beta_1+\beta_2)x_l\}$。这只依赖 $\beta_1+\beta_2$ 的和，两者无法分别识别。软件会报一个系数为 NA 或收敛失败。</p>
<p><strong>(b)</strong> 能识别。$(x_i+t)^2=x_i^2+2x_it+t^2$。$t^2$ 项仍然对风险集内所有人相同、可以抵消，但 $2x_it$ 项**不能**抵消——它依赖于 $x_i$，对不同个体不同。所以模型等价于 $\exp\{(\beta_1+\beta_2)x_i+2\beta_2x_it+\text{常数}\}$，包含了 $x_i$ 与 $x_i\times t$ 两项，$\beta_2$ 可以从 $x_i\times t$ 的系数识别出来（在 $\beta_1$ 可识别的意义上）。</p>
<p><strong>教训</strong>：抵消成立的前提是 $g(t)$ 以**加性**方式进入、且对所有个体相同。一旦与 $x_i$ 相乘或做非线性变换，就不再抵消。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.4　展开计数过程数据</div>
<p>某患者生存 500 天，事件。基线 BMI = 24。在第 100、250、400 天测 BMI 为 25、23、22。请写出计数过程格式的表格（Start, Stop, Status, BMI），并说明为什么是 4 行而不是 3 行或 5 行。</p>
<details><summary>展开答案</summary>
<div>
<table style="border-collapse:collapse">
<tr><th>#</th><th>Start</th><th>Stop</th><th>Status</th><th>BMI</th></tr>
<tr><td>1</td><td>0</td><td>100</td><td>0</td><td>24</td></tr>
<tr><td>2</td><td>100</td><td>250</td><td>0</td><td>25</td></tr>
<tr><td>3</td><td>250</td><td>400</td><td>0</td><td>23</td></tr>
<tr><td>4</td><td>400</td><td>500</td><td>1</td><td>22</td></tr>
</table>
<p><strong>为什么 4 行</strong>：区间端点是"协变量取值发生变化"的时刻。基线 24 从 0 开始；100 天变成 25；250 天变成 23；400 天变成 22；500 天事件结束。所以有 4 个区间：$(0,100]$、$(100,250]$、$(250,400]$、$(400,500]$。不是 3 行（3 次测量不等于 3 个区间），也不是 5 行（事件时刻 500 已经是最后一个区间的右端点，不需要额外一行）。</p>
<p><strong>Status 只在最后一行</strong>：前面三个区间结束时患者仍存活，事件尚未发生。若患者在第 400 天之后失访（删失于 450 天），最后一行就是 $(400,450]$、Status = 0。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.5　读表 8.3</div>
<p>用表 8.3 回答：(a) ALL 患者、血小板始终未恢复，活过 222 天的概率是多少？(b) ALL 患者、血小板在 110 天恢复，活过 222 天的概率是多少？(c) 同一个患者，活过 466 天的概率是多少？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> 直接查 $\tilde S_0(222)=0.0687$。</p>
<p><strong>(b)</strong> 分两段：0–110 天用 $\tilde S_0$，110 天之后用 $\tilde S_1$。但表 8.3 给的是**累积**生存函数，不能直接把 $\tilde S_1(222)$ 拿来用。正确做法：
$$S(222)=S(110)\times\frac{S_1(222)}{S_1(110)}=0.2799\times\frac{0.7685}{0.8823}=0.2799\times0.871=0.2438$$
（这里用了"110 天时切换"的近似，假定切换发生在区间起点。）</p>
<p><strong>(c)</strong> 同理：
$$S(466)=S(110)\times\frac{S_1(466)}{S_1(110)}=0.2799\times\frac{0.4895}{0.8823}=0.2799\times0.5548=0.1553$$</p>
<p><strong>要点</strong>：$\tilde S_0$ 与 $\tilde S_1$ 是两条"始终处于某状态"的假想曲线，真实患者的轨迹要在切换点把两条曲线"接起来"——乘的是比值，不是直接取 $\tilde S_1(t)$。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.6　条件概率不必递减</div>
<p>用表 8.9 说明：为什么患者 7 的 $\tilde P_7(1080,1440)=0.457$ 低于 $\tilde P_7(720,1080)=0.969$，这是否说明"活得越久越危险"？</p>
<details><summary>展开答案</summary>
<div>
<p>不是"活得越久越危险"，而是**这个患者在 1080 天时的胆红素已经升到 3.9**（表 8.5：917 天 3.9，1411 天 5.1）。式 (8.5) 用的是 $t$ 时刻的 $x(t)$，所以 1080 天之后的区间概率由 1080 天时的 Lbr 决定。</p>
<p>对比：720–1080 区间用的是 720 天时的 Lbr（3.0），所以概率 0.969；1080–1440 区间用的是 1080 天时的 Lbr（3.9），风险高得多，概率降到 0.457。</p>
<p>这正说明**条件概率的用途**：它把"当前状态"放进去了。同一个患者在不同时刻的条件概率可以差很多，因为状态变了。如果换成无条件生存函数 $S(t)$，它一定单调递减——但那样就看不出"状态恶化"这件事。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.7　不死时间偏倚</div>
<p>某研究比较"接受心脏移植"与"未接受移植"的生存。研究者把 200 位患者按"是否移植过"分成两组，用 log-rank 检验，得到 $p<0.001$，移植组生存更好。请指出至少三个问题，并说明正确做法。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>问题 1：不死时间偏倚</strong>。移植组的人必须活到移植那一刻才能进组。这段等待期被算进了"移植组的生存时间"，人为拉长了他们的生存。</p>
<p><strong>问题 2：分组变量是随访后确定的</strong>。"是否移植过"在研究开始时不存在，不能作为基线协变量。用它分组等于用未来信息分类。</p>
<p><strong>问题 3：时间原点不可比</strong>。未移植组从"进入研究"算起，移植组如果从"移植日"算起，两组的零点是不同的；如果都从"进入研究"算起，移植组又包含了等待期。</p>
<p><strong>问题 4：混杂</strong>。能等到移植的人可能本身病情更轻、年龄更小、依从性更好。</p>
<p><strong>正确做法</strong>：用 0/1 时变指示变量 $X(t)$，在移植时刻切换；所有患者从"进入研究"算起；模型 $h_i(t)=\exp\{\eta_i+\beta_1X_i(t)\}h_0(t)$。若要进一步处理时依混杂，需要 MSM 或 g-formula。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.8　中介还是混杂</div>
<p>例 8.4 中，加入时变 Lbr 后治疗效应从 HR = 0.047 变成 HR = 0.228 且不显著。有人说"这说明 Liverol 无效"。请评价这个说法，并说明需要什么额外信息才能判断 Lbr 是中介还是混杂。</p>
<details><summary>展开答案</summary>
<div>
<p>这个说法**不对**。加入时变 Lbr 后治疗效应变小，最自然的解释是：治疗通过降低胆红素起作用，Lbr 是**中介**。调整中介会得到**直接效应**，它小于**总效应**，这是中介分析的正常结果，不说明治疗无效。</p>
<p>要判断 Lbr 是中介还是混杂，需要：(a) 时间顺序——治疗在 Lbr 变化之前吗？(b) 机制知识——Liverol 是否已知能降低胆红素？(c) 因果图——Lbr 是否也影响治疗分配（在这类随机试验里不太可能）。</p>
<p>本例是**随机**分配的，所以治疗不受 Lbr 影响，Lbr 不可能是"治疗 ← Lbr"方向的混杂。剩下的可能只有"治疗 → Lbr → 生存"（中介）或"Lbr ← 生存"（结局的后果，即**对撞**或**反向因果**）。后者在这个数据里也存在：快要死亡的人胆红素会升高。所以"治疗效应消失"既可能是中介，也可能是把"结局的后果"调整掉了。**仅凭统计结果无法区分。**</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.9　联合模型的似然</div>
<p>写出联合模型 (8.10) 对第 $i$ 个个体的完整似然（给定随机效应 $u_i$），并说明为什么需要对 $u_i$ 积分。</p>
<details><summary>展开答案</summary>
<div>
<p>纵向部分：$\boldsymbol y_i\mid u_i\sim N(\boldsymbol X_i\boldsymbol\beta+\boldsymbol Z_i\boldsymbol b_i,\ \sigma_\epsilon^2\boldsymbol I_{n_i})$，密度 $L_L(\phi_L,u_i)$。</p>
<p>生存部分：$L_S(\phi_S,u_i)=h_i(t_i)^{\delta_i}S_i(t_i)$，其中
$$h_i(t)=\exp\{\boldsymbol\beta'\boldsymbol x_i+\alpha m_i(t)\}h_0(t),\qquad
S_i(t)=\exp\left[-\int_0^t h_i(v)\,dv\right]$$</p>
<p>联合（给定 $u_i$）：$L_i(\phi,u_i)=L_L(\phi_L,u_i)L_S(\phi_S,u_i)$。</p>
<p><strong>为什么要积分</strong>：$u_i$ 是**随机**的，不是参数。似然必须是**观测数据**的边际分布，所以要把 $u_i$ 积分掉：
$$L(\phi)=\prod_i\int L_L(\phi_L,u_i)L_S(\phi_S,u_i)f(u_i;\phi_U)\,du_i$$
如果不积分，就等于把 $u_i$ 当成固定参数——那是固定效应模型，参数个数随 $n$ 增长，且无法对"总体"做推断。</p>
<p><strong>数值难点</strong>：$L_S$ 里的积分 $\int_0^t h_i(v)dv$ 依赖 $m_i(v)$ 的整条轨迹，而 $m_i(v)$ 又依赖 $u_i$。所以内层积分与外层积分耦合，只能用数值方法。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.10　设计一份时变分析方案</div>
<p>某队列研究随访 5 年，每 6 个月测一次肾功能（eGFR），研究终点是死亡。请设计一份分析方案：怎么整理数据、怎么建模型、怎么做敏感性分析、怎么报告。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>1. 数据整理</strong>：把每个患者展开成 (start, stop, status, eGFR) 行。区间端点是 eGFR 测量时刻与死亡/删失时刻。eGFR 取"最后观测值"（LOCF），不用插值、不用未来值。检查异常跳变（例如 eGFR 从 60 突然到 10 又回到 55），回原始记录核对。</p>
<p><strong>2. 主分析</strong>：时变 Cox 模型
$$h_i(t)=\exp\{\beta_1\mathrm{eGFR}_i(t)+\boldsymbol\beta_2'\boldsymbol x_i\}h_0(t)$$
其中 $\boldsymbol x_i$ 是基线协变量（年龄、性别、糖尿病、基线 eGFR）。报告 $\beta_1$ 的 HR 与 95% CI，明确说明它是"同一时刻 eGFR 相差 1 单位"的风险比。</p>
<p><strong>3. 非线性</strong>：eGFR 用样条或分段（例如 &lt;30、30–60、&gt;60），不要假定线性。用似然比检验比较。</p>
<p><strong>4. 敏感性分析</strong>：
   (a) 只用基线 eGFR（看时变是否提供额外信息）；
   (b) 用 3 个月、6 个月、12 个月的滞后值（lagged）；
   (c) 排除随访前 6 个月内死亡的人（减少"反向因果"）；
   (d) 用联合模型（如果数据允许）处理测量误差。</p>
<p><strong>5. 诊断</strong>：鞅残差 index plot 找离群；逐个删除看 $\beta_1$ 的稳定性；条件生存概率 vs 观测事件数。</p>
<p><strong>6. 报告</strong>：明确说明 (i) 时变变量的取值规则（LOCF）；(ii) 模型不是 PH，HR 是时点特异的；(iii) eGFR 是内部变量，系数不能做因果解释；(iv) 是否存在时依混杂，若存在则主分析不是因果效应。</p>
</div>
</details>
</div>

---

## 英汉术语对照

| 英文 | 中文 | 说明 |
|---|---|---|
| time-dependent variable | 时变变量 | 取值随时间改变的协变量 |
| time-varying coefficient | 时变系数 | $\beta(t)$，系数随时间变 |
| internal variable | 内部变量 | 只有个体存活才能测量 |
| external variable | 外部变量 | 不依赖个体存活 |
| endogenous covariate | 内生协变量 | 内部变量的因果推断叫法 |
| counting process format | 计数过程格式 | (Start, Stop, Status) |
| start-stop data | 起止数据 | 同上 |
| risk set | 风险集 | $R(t)$ |
| partial likelihood | 偏似然 | 式 (8.2) |
| last observation carried forward (LOCF) | 末次观测值结转 | 合法但粗糙 |
| immortal time bias | 不死时间偏倚 | 等待期被误记为保护期 |
| time-dependent confounding | 时依混杂 | 混杂因素随时间变 |
| baseline hazard | 基线风险 | $h_0(t)$ |
| cumulative hazard | 累积风险 | $H(t)$ |
| Nelson–Aalen estimator | Nelson–Aalen 估计 | 式 (8.3) |
| conditional survival probability | 条件生存概率 | 式 (8.5) |
| martingale residual | 鞅残差 | 第 4 章 (4.6) 的推广 |
| delta-beta | delta-beta | 影响诊断 |
| longitudinal data | 纵向数据 | 同一个体反复测量 |
| random effect | 随机效应 | $u_{0i},u_{1i}$ |
| fixed effect | 固定效应 | $\beta_0,\beta_1$ |
| mixed model | 混合模型 | 固定 + 随机 |
| linear mixed model | 线性混合模型 | 式 (8.8) |
| random intercept | 随机截距 | $u_{0i}$ |
| random slope | 随机斜率 | $u_{1i}$ |
| shrinkage | 收缩 | 极端随机效应被拉向均值 |
| BLUP | 最佳线性无偏预测 | 个体随机效应的估计 |
| response profile | 应答轮廓 | $m_i(t)$ |
| true trajectory | 真实轨迹 | 去掉测量误差的 $m_i(t)$ |
| measurement error | 测量误差 | $\epsilon_i(t)$ |
| regression dilution | 回归稀释 | 测量误差导致系数向 0 偏 |
| joint model | 联合模型 | 纵向 + 生存 |
| association parameter | 关联参数 | $\alpha$ |
| integrated likelihood | 积分似然 | 对随机效应积分 |
| Gauss–Hermite quadrature | Gauss–Hermite 求积 | 数值积分方法 |
| Laplace approximation | Laplace 近似 | 数值积分方法 |
| time lag | 时滞 | $m_i(t-k)$ |
| trajectory slope | 轨迹斜率 | $m_i'(t)$ |
| cumulative exposure | 累积暴露 | $\int_0^t m_i(v)dv$ |
| mediation | 中介 | 治疗 → 变量 → 结局 |
| confounding | 混杂 | 共同原因 |
| collider | 对撞 | 共同后果，调整它会引入偏倚 |
| marginal structural model | 边际结构模型 | 处理时依混杂 |

---

## 易错点

1. **把 $X\times t$ 当普通基线协变量放进模型。** 软件会把它当成"入组时测好的一个数"，而它其实含生存时间——结局的一部分。结果是系数显著、方向常常为负，但毫无意义。必须用计数过程格式或 `tt()`。

2. **用最近观测值或插值代替最后观测值。** 两者都用了未来信息。判断标准是**测量时刻**是否晚于当前时刻 $t$。

3. **把时变 Cox 的 HR 当"整个随访期的 HR"。** 模型 (8.1) 不是 PH 模型，$e^{\beta}$ 是时点特异的。报告时必须写"在时刻 $t$"。

4. **把条件生存概率当生存函数。** $\tilde P_i(t,t+h)$ 不必递减；它不是 $S_i(t)$。要算 $S_i(t)$ 需要 (8.4)，而那需要未来的协变量值。

5. **把"加入时变变量后治疗效应消失"读成"治疗无效"。** 更可能是中介。要区分中介与混杂，需要因果图和领域知识，不是统计检验。

6. **把内部变量的系数做因果解释。** "血小板恢复者风险低"不等于"促使血小板恢复能降低风险"。能活到恢复的人本来就更健康。

7. **忘记 Status 只能有一个 1。** 计数过程格式里，一个患者最多一个事件。写成多个 1 会让软件把一个人算成多次事件。

8. **区间约定搞反。** 是 $(Start,Stop]$，不是 $[Start,Stop)$。搞反会让事件时刻落在两个区间里或都不落。

9. **在时变模型上直接用 `cox.zph()`。** PH 本来就不成立，检验没有意义。时变模型不需要 PH 假定；需要检查的是函数形式（线性？）和取值规则（LOCF 合理吗？）。

10. **把随机效应的收缩当"纠错"。** 收缩是用正态假定换稳定性。假定错了（例如双峰分布），收缩会抹平真实差异。

11. **联合模型里用观测值 $y_i(t)$ 而不是真实值 $m_i(t)$。** 前者含测量误差，会让 $\alpha$ 向 0 偏（回归稀释）。联合模型的核心优势就是用 $m_i(t)$。

12. **把"时变 Cox"当"因果推断"。** 它处理了不死时间偏倚，但没有处理时依混杂。要估计因果效应，需要 MSM、SNM 或 g-formula。

13. **报告表 8.8 那种极小的累积风险时不解释。** $10^{-6}$ 量级是因为基线是 $\mathrm{Lbr}=0$（胆红素 1 μmol/L），现实中不存在。不解释会让读者以为模型坏了。

14. **复算表 8.9 时用精确的 Nelson–Aalen 值。** 书中用的是表 8.8 的四舍五入阶梯值，末行会差 0.002–0.004。报告时要写清 H0 的取值口径。

---

## 复习验收清单

- [ ] 能区分内部变量与外部变量，并各举三个例子；
- [ ] 能写出模型 (8.1)，并说明它为什么不是 PH 模型；
- [ ] 能写出偏似然 (8.2)，并说清它对数据的要求；
- [ ] 能解释"模型不能看见未来"，并判断 LOCF、最近值、插值三种做法的合法性；
- [ ] 能证明年龄的线性项在偏似然中抵消，并说出这个结论的三条边界；
- [ ] 能把一个个体的随访展开成 (Start, Stop, Status) 格式，并说清区间约定；
- [ ] 能写出 Nelson–Aalen 时变版本 (8.3)；
- [ ] 能说明为什么个体生存函数 (8.4) 通常算不出来；
- [ ] 能推导条件生存概率 (8.5)，并说出它的三个要点；
- [ ] 能解释不死时间偏倚，并用时变指示变量解决它；
- [ ] 能写出 Cox–Oakes 的衰减模型，并解释 $\beta_1,\beta_2,\beta_3$ 的含义；
- [ ] 能复述例 8.2 的完整分析，并解释为什么删掉患者 7、21 后结论反转；
- [ ] 能复述例 8.3，并说明"不显著的时变项"不能过度解读；
- [ ] 能复述例 8.4 的两个分析，并解释治疗效应为什么在时变分析中消失；
- [ ] 能写出纵向子模型 (8.7)、(8.9)，并解释随机效应如何产生相关性；
- [ ] 能写出联合模型 (8.10) 与联合似然，并说明为什么要对 $u_i$ 积分；
- [ ] 能说出联合模型三种扩展（斜率、累积、时滞）各自回答什么问题；
- [ ] 知道表 8.10、8.11 与图 8.6–8.9 我们**没有**独立复现，引用时注明"书中报告"；
- [ ] 能用 `code/chapter-08.R` 复现例 8.1–8.4 与表 8.3、8.6–8.9。

---

> **下一讲**：[第 9 章　区间删失数据](09-interval.html) —— 当事件时间只知道落在某个区间（"在 6 个月和 12 个月的复查之间复发"），KM 和 Cox 都不能直接用。Turnbull 算法、现况数据与区间删失回归。
