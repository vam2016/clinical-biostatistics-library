# 第 4 章　基于疗效–毒性权衡的设计

> “人生是一连串的权衡。”
>
> —— Jennifer Kunst（原书第 4 章题记）
>
> 第 3 章解决了“先验怎么定”。现在把先验放进一个真正的 Ⅰ–Ⅱ 期设计：同一名患者同时记录**疗效**与**毒性**，用双变量概率模型描述两者的联合分布，用两条后验概率规则筛掉“太毒”或“太无效”的剂量，再用一族**疗效–毒性权衡等值线**把剩下的剂量排出优劣。这个设计叫 **EffTox**（Efficacy–Toxicity trade-off design），由 Thall 与 Cook（2004）提出，本章采用 Thall 等（2014a）的先验校准与目标等值线校准。
>
> 本讲依据原书第 4 章（印刷 59–87，PDF 74–102，译本 `chapter07.html`；印刷 88 是章末空白页）。原书这一章有 6 张表（Table 4.1–4.6）与 6 张正文图（Figure 4.1–4.6，Figure 4.2 为四面板）。译本里的 17 个 `<img>` 是这些表和图的多面板/图片版，不是 17 张不同图。教程把 6 张表全部重画为 HTML 表；Figure 4.2、4.4、4.5、4.6 重画为教学交互图，Figure 4.1 的软件界面改画为字段示意，Figure 4.3 只做定性示意并标注原图与正文数值不一致。**不拷贝原书图片。**

## 学习目标

读完这一讲，你应该能够：

1. 说出 EffTox 的三个基本构件：双变量概率模型、两条剂量可接受性规则、一族权衡等值线；
2. 写出标准化剂量、疗效与毒性的线性项、logit 边际概率，以及 FGM copula 的四格联合概率；
3. 解释为什么可接受性规则写成“后验概率大于一个小界值”，并能把它等价地改写成“很可能无效或很可能过毒”；
4. 由三个同等可取的概率对构造目标权衡等值线，写出可取度函数 (4.1)，并用二分法解出 $r$；
5. 说明为什么目标等值线必须“足够陡”，以及等值线过缓时设计会卡在中间剂量；
6. 复述 EffTox 先验校准的四个超均值、四个超标准差、目标函数 (4.2) 与 Nelder–Mead 算法；
7. 解释 ESS 目标为什么取 .3–1.5、为什么推荐 .9，并能读懂“三只小熊”准则；
8. 按 4.6 节的八步构造一个 EffTox 设计，并说明每一步需要医生提供什么；
9. 读懂 Table 4.1–4.4，能区分“真值概率”“trade-off 分数”“选中率”“治疗例数”四类数字；
10. 说明三分结局的 CR 与 PO 模型、三角可行域、Thall–Russell 的六条实施规则，以及 MSC/ARDS 案例；
11. 说明 TTE EffTox 为什么用 Weibull + 混合治愈率 + Clayton copula，以及 AUSC 比值怎样同时刻画“发生率”和“发生快慢”；
12. 复述 TTE 设计的启动规则与 AUSC 主算法，读懂 Table 4.6 与 Figure 4.6 的剂量分配；
13. 识别本章若干公式/表格/记号的不一致，并说明教程如何处理。

## 先修检查

这一讲把第 2、3 章的工具放进一个具体设计。下面这些概念会反复出现；不熟的先回看对应讲次。

| 概念 | 一句话回顾 | 本讲哪里用到 |
|---|---|---|
| 后验分布 | $p(\theta\mid\mathcal D_n)\propto \mathcal L(\mathcal D_n\mid\theta)p(\theta)$ | 4.2、4.3、4.4 |
| logit / logistic | $\operatorname{logit}(p)=\log\{p/(1-p)\}$，$\operatorname{logit}^{-1}(\eta)=e^\eta/(1+e^\eta)$ | 4.2、4.5、4.10、4.11 |
| 双变量二元结局 | 两个 0/1 结局的四种组合 | 4.2 的 FGM copula |
| 边际概率与联合概率 | 边际决定各自发生率，联合还要决定相关性 | 4.2、4.3 |
| 后验概率门控 | $\Pr\{\text{参数满足条件}\mid\mathcal D_n\}>p$ | 4.3 的两条规则 |
| ESS | 先验相当于多少个伪观测 | 4.5、4.9 |
| 矩匹配 | 用均值/方差反推 beta 的 ESS | 4.5、第 3 章 |
| 数值优化 | Nelder–Mead、二分法、网格搜索 | 4.4、4.5 |
| 运行特性（OC） | 正确选择率、平均样本量、停止率、毒性/疗效暴露 | 4.7–4.9、4.11 |
| 生存曲线与风险 | $S(t)=\exp\{-H(t)\}$，风险函数决定下降快慢 | 4.11 |
| 删失与混合治愈 | 未观察到事件按删失；一部分人永远不响应 | 4.11 |
| R 基础 | `integrate`、`qlogis`、`plogis`、矩阵求解、`optim` | `code/chapter-04.R` |

**补丁（三到五行）**：若记不清 logit，记住 $\operatorname{logit}(.25)=-1.0986$、$\operatorname{logit}(.75)=1.0986$。若记不清双变量二元结局，记住四种组合 $(Y_E,Y_T)=(1,1),(1,0),(0,1),(0,0)$；边际只告诉你“各列/各行合计”，联合还要告诉你“四格怎么分”。若记不清生存曲线，记住 $S(t)$ 是“到 $t$ 还没发生事件”的概率；曲线下降越快，事件发生越早。

---

## 4.0 本章地图：一个模型、两道门、一族等值线

第 4 章 30 页，可以分成两个单元：

| 单元 | 小节 | 印刷页 | 主题 |
|---|---|---|---|
| 第一单元：双变量二元结局的 EffTox | 4.1–4.9 | 59–75 | 模型、可接受性、权衡等值线、先验、构造步骤、AML/MDS 示例、两类敏感性 |
| 第二单元：结局推广 | 4.10–4.11 | 76–87 | 三分结局（MSC/ARDS）；事件时间结局（前列腺癌） |

第一单元的逻辑可以压成一句话：

$$
\text{双变量模型} \;\longrightarrow\; \text{两条可接受性门控} \;\longrightarrow\; \text{等值线排序} \;\longrightarrow\; \text{下一队列选最可取的可接受剂量}.
$$

三个构件各自回答一个问题：

1. **概率模型**：给定剂量 $x_j$，$(Y_E,Y_T)$ 的四个联合概率是多少？边际 $\pi_E,\pi_T$ 与关联参数 $\psi$ 一起决定。
2. **可接受性**：这个剂量“不太可能无效、也不太可能过毒”吗？用两个后验概率不等式做门控。
3. **权衡等值线**：在可接受的剂量里，哪一个最好？把 $(\pi_E,\pi_T)$ 映射到一个可取度分数 $\phi(\pi)$，分数最高者胜出。

<div class="box key">
<div class="box-title">先记住这三句话</div>
<p><strong>模型负责“看见什么”，门控负责“允许什么”，等值线负责“更喜欢什么”。</strong>三者不能混：模型再准，门控太松会选过毒剂量；门控太严会全部停止；等值线太缓会把高效剂量误判为“不值得递增”。本章后半的敏感性分析，主要就是在调门控与等值线。</p>
</div>

### 4.0.1 符号表

| 符号 | 含义 | 备注 |
|---|---|---|
| $d_1<\cdots<d_J$ | 原始剂量 | 本章 AML 例为 20/30/40/50 mg/m² |
| $x_j$ | 标准化剂量 | $x_j=\log d_j-J^{-1}\sum_r\log d_r$ |
| $Y_E,Y_T$ | 疗效、毒性指示变量 | 1 = 发生，0 = 未发生 |
| $\pi_{E,j},\pi_{T,j}$ | 剂量 $j$ 的疗效/毒性边际概率 | $\pi_{k,j}=\operatorname{logit}^{-1}(\eta_{k,j})$ |
| $\theta_E=(\mu_E,\beta_{E,1},\beta_{E,2})$ | 疗效子向量 | $\beta_{E,2}$ 允许非单调 |
| $\theta_T=(\mu_T,\beta_{T,1})$ | 毒性子向量 | 要求 $\beta_{T,1}>0$ |
| $\psi$ | FGM 关联参数 | 实值；$\psi=0$ 为独立 |
| $\underline{\pi}_E,\overline{\pi}_T$ | 疗效下界、毒性上界 | 由医生给定 |
| $p_E,p_T$ | 可接受性概率界值 | 常取 .05–.20 |
| $\mathcal C,\mathcal C_\delta$ | 目标等值线、等值线族 | $\phi(\pi)=0$ 为目标 |
| $\phi(\pi)$ | 可取度函数 | 越大越可取 |
| $\widetilde\mu,\widetilde\sigma$ | 先验超均值、超标准差 | 4.5 节校准 |
| $\mathrm{ESS}$ | 先验有效样本量 | 目标常 .3–1.5 |

---

## 4.1 一般结构

EffTox 的第一个构件是**双变量概率模型**：疗效与毒性各自是剂量的显式函数，但两者并非独立，联合分布还要一个关联参数。第二个构件是**两条后验概率标准**：一条以疗效下界 $\underline{\pi}_E$ 为基准，一条以毒性上界 $\overline{\pi}_T$ 为基准。第三个构件是**权衡等值线族**：把单位正方形 $[0,1]^2$ 里的每个 $(\pi_E,\pi_T)$ 对分配一个可取度，等值线上的点同等可取。

为什么需要等值线？因为“可接受”只是门槛，门槛内仍有很多剂量：一个毒性 .40、疗效 .45 的剂量与一个毒性 .10、疗效 .42 的剂量都可接受，但医生对它们的偏好显然不同。等值线把这种偏好显式写出来，而不是藏在“先递增到最高剂量”之类的隐含规则里。

原书强调，等值线反映**主观的风险–获益权衡**：在疗效带来的希望与毒性引发的恐惧之间权衡。这不是统计模型能自动学出来的东西，必须由医生参与设定；但一旦设定，它就能在每一队列的决策中一致地执行。

Thall 等（2008）加入患者协变量，Jin 等（2014）适配迟发性结局；这两项扩展分别在第 7 章与第 5 章。Thall 等（2014a）给出先验与目标等值线的数值校准指南，是本章 4.5、4.8、4.9 的主线。

---

## 4.2 概率模型

### 4.2.1 四种结局，四种体验

双变量二元结局 $Y=(Y_E,Y_T)$ 有四个可能值：

| $(Y_E,Y_T)$ | 患者体验 | 治疗评价 |
|---|---|---|
| $(1,0)$ | 有疗效、无毒性 | 最好的“双赢” |
| $(0,0)$ | 无疗效、无毒性 | 可能是不治疗，也可能是极低剂量 |
| $(1,1)$ | 有疗效、有毒性 | 既好又坏：成功但有代价 |
| $(0,1)$ | 无疗效、有毒性 | 最坏的“双输” |

注意 $(1,1)$ 的特殊性：它既不是简单的“成功”，也不是简单的“失败”。如果医生把疗效看得极重，$(1,1)$ 可能仍值得；如果毒性是不可逆的器官损伤，$(1,1)$ 可能比 $(0,0)$ 更糟。EffTox 不替医生做这个价值判断，而是把判断放进等值线。

### 4.2.2 标准化剂量与线性项

给定 $d_1<d_2<\cdots<d_J$，为稳定数值计算，使用中心化对数剂量

$$
x_j=\log(d_j)-J^{-1}\sum_{r=1}^{J}\log(d_r),\qquad j=1,\dots,J. \tag{4.0}
$$

原书 p.49（第 3 章）曾把求和下标印成 $d_j$，本章沿用同一中心化思想；对 AML 例 $d=(20,30,40,50)$，

$$
x=(-.5037,\,-.0983,\,.1894,\,.4126),
$$

且 $\sum_j x_j=0$。

疗效与毒性的线性项分别为

$$
\eta_{E,j}(\theta_E)=\mu_E+\beta_{E,1}x_j+\beta_{E,2}\,2x_j^2, \tag{4.1a}
$$

$$
\eta_{T,j}(\theta_T)=\mu_T+\beta_{T,1}x_j. \tag{4.1b}
$$

疗效的二次项让剂量–疗效关系可以非单调：低剂量可能疗效不足，中间剂量最佳，更高剂量因毒性或耐受性反而下降。毒性只含线性项，并要求 $\beta_{T,1}>0$，保证毒性随剂量递增——这是细胞毒性药物的典型情形。

采用 logit 链接：

$$
\pi_{k,j}(\theta_k)=\operatorname{logit}^{-1}\{\eta_{k,j}(\theta_k)\}
=\frac{e^{\eta_{k,j}}}{1+e^{\eta_{k,j}}},\qquad k=E,T. \tag{4.1c}
$$

若要让 $\pi_E$ 单调递增，令 $\beta_{E,2}=0$ 并要求 $\beta_{E,1}>0$。若认为疗效概率有一个小于 1 的未知上界，可把 $\pi_{k,j}$ 乘以 $0<\alpha_k<1$；本章主模型不这么做，保持边际在 $(0,1)$ 内。Bretz 等（2005）给出其他函数形式。

### 4.2.3 FGM copula：把边际拼成联合

给定边际 $\pi_E,\pi_T$，联合概率记为

$$
\pi(a,b\mid x_j,\theta)=\Pr(Y_E=a,Y_T=b\mid x_j,\theta),\qquad (a,b)\in\{0,1\}^2.
$$

Fairlie–Gumbel–Morgenstern（FGM）copula 的联合概率为

$$
\pi(a,b)=\pi_E^{a}(1-\pi_E)^{1-a}\pi_T^{b}(1-\pi_T)^{1-b}
+(-1)^{a+b}\left(\frac{e^{\psi}-1}{e^{\psi}+1}\right)
\pi_E(1-\pi_E)\pi_T(1-\pi_T). \tag{4.2a}
$$

记

$$
\kappa=\frac{e^{\psi}-1}{e^{\psi}+1}\in(-1,1).
$$

则四格概率为

$$
\begin{aligned}
\pi(1,1)&=\pi_E\pi_T+\kappa\,\pi_E(1-\pi_E)\pi_T(1-\pi_T),\\
\pi(1,0)&=\pi_E(1-\pi_T)-\kappa\,\pi_E(1-\pi_E)\pi_T(1-\pi_T),\\
\pi(0,1)&=(1-\pi_E)\pi_T-\kappa\,\pi_E(1-\pi_E)\pi_T(1-\pi_T),\\
\pi(0,0)&=(1-\pi_E)(1-\pi_T)+\kappa\,\pi_E(1-\pi_E)\pi_T(1-\pi_T).
\end{aligned} \tag{4.2b}
$$

$\kappa=0$（$\psi=0$）对应独立；$\kappa>0$ 让 $(1,1)$ 与 $(0,0)$ 变大、两个“不一致格”变小，即疗效与毒性正相关；$\kappa<0$ 反之。四种概率之和恒为 1，边际也自动保持：

$$
\pi(1,1)+\pi(1,0)=\pi_E,\qquad
\pi(1,1)+\pi(0,1)=\pi_T.
$$

FGM 的优点是解析简单：给定边际与一个标量 $\psi$，四格概率立刻算出来。缺点是它只能表达有限范围的相关性；对极端关联（接近完全同生同灭）不够灵活。本章用它作主模型；第 8 章的联合试验会用更灵活的有序结局模型。

### 4.2.4 似然与后验

记 $Y_i=(Y_{i,E},Y_{i,T})$，第 $i$ 名患者的数据为 $(Y_i,x_{[i]})$，其中 $x_{[i]}$ 是其接受剂量。观测数据

$$
\mathcal D_n=\{(Y_i,x_{[i]}),i=1,\dots,n\}.
$$

似然为

$$
\mathcal L(\mathcal D_n\mid\theta)=\prod_{i=1}^{n}\pi(Y_i\mid x_{[i]},\theta), \tag{4.2c}
$$

后验为

$$
p(\theta\mid\mathcal D_n,\widetilde\theta)\propto
\mathcal L(\mathcal D_n\mid\theta)\,p(\theta\mid\widetilde\theta). \tag{4.2d}
$$

总体参数向量 $\theta=(\theta_T,\theta_E,\psi)$ 共 6 个分量：$\mu_T,\beta_{T,1},\mu_E,\beta_{E,1},\beta_{E,2},\psi$。其中 $\beta_{E,2}$ 与 $\psi$ 的先验在 4.5 节固定，其余四个由专家取值校准。

### 交互演示：图 4.1　FGM copula 的四格概率

```html
<div class="viz" data-viz id="viz-04-copula">
  <div class="viz-head">
    <p class="viz-title">图 4.1（教程图）　FGM copula：边际不变，联合随关联参数改变</p>
    <p class="viz-sub">拖动疗效边际 $\pi_E$、毒性边际 $\pi_T$ 与关联参数 $\psi$，观察四格概率怎样重新分配。数据是教学构造的模型输出，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="pe-04">疗效边际 $\pi_E$：<output id="pe-04-out">0.60</output></label>
        <input type="range" id="pe-04" min="0.05" max="0.95" step="0.01" value="0.60">
      </div>
      <div class="ctl">
        <label for="pt-04">毒性边际 $\pi_T$：<output id="pt-04-out">0.30</output></label>
        <input type="range" id="pt-04" min="0.05" max="0.95" step="0.01" value="0.30">
      </div>
      <div class="ctl">
        <label for="psi-04">关联参数 $\psi$：<output id="psi-04-out">1.10</output></label>
        <input type="range" id="psi-04" min="-3" max="3" step="0.05" value="1.10">
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="fig-04-copula" class="chart-scroll"></div>
    <div class="viz-readout prose" id="ro-04-copula"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>(1,1) 有疗效有毒性</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>(1,0) 有疗效无毒性</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>(0,1) 无疗效有毒性</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>(0,0) 两者皆无</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-04-copula");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var pe = document.getElementById("pe-04");
    var pt = document.getElementById("pt-04");
    var ps = document.getElementById("psi-04");
    var out = document.getElementById("ro-04-copula");
    var chart = new Chart(host, {
      height: 330,
      xDomain: [0, 4],
      yDomain: [0, 1],
      xTickValues: [0.5, 1.5, 2.5, 3.5],
      xFormat: function (v) {
        var names = ["(1,1)", "(1,0)", "(0,1)", "(0,0)"];
        var i = Math.round(v - 0.5);
        return names[i] || "";
      },
      xLabel: "四种联合结局",
      yLabel: "联合概率",
      yFormat: function (v) { return v.toFixed(2); }
    }).setScales([0, 4], [0, 1]).axes();

    function fgm(e, t, psi) {
      var k = (Math.exp(psi) - 1) / (Math.exp(psi) + 1);
      var base = e * (1 - e) * t * (1 - t);
      return [
        e * t + k * base,
        e * (1 - t) - k * base,
        (1 - e) * t - k * base,
        (1 - e) * (1 - t) + k * base
      ];
    }

    function draw() {
      var e = +pe.value, t = +pt.value, psi = +ps.value;
      document.getElementById("pe-04-out").textContent = e.toFixed(2);
      document.getElementById("pt-04-out").textContent = t.toFixed(2);
      document.getElementById("psi-04-out").textContent = psi.toFixed(2);
      chart = new Chart(host, {
        height: 330,
        xDomain: [0, 4],
        yDomain: [0, 1],
        xTickValues: [0.5, 1.5, 2.5, 3.5],
        xFormat: function (v) {
          var names = ["(1,1)", "(1,0)", "(0,1)", "(0,0)"];
          var i = Math.round(v - 0.5);
          return names[i] || "";
        },
        xLabel: "四种联合结局",
        yLabel: "联合概率",
        yFormat: function (v) { return v.toFixed(2); }
      }).setScales([0, 4], [0, 1]).axes();
      var p = fgm(e, t, psi);
      var colors = ["var(--series-1)", "var(--series-2)", "var(--series-3)", "var(--series-4)"];
      for (var i = 0; i < 4; i++) {
        chart.rect(i + 0.14, 0, 0.72, p[i], { color: colors[i], radius: 3, opacity: 0.88 });
        chart.text(chart.x(i + 0.5), chart.y(p[i]) - 8, p[i].toFixed(3), { anchor: "middle", size: 12, weight: 600 });
      }
      var k = (Math.exp(psi) - 1) / (Math.exp(psi) + 1);
      out.innerHTML =
        "<strong>κ = (e<sup>ψ</sup>−1)/(e<sup>ψ</sup>+1) = " + k.toFixed(3) + "</strong>；" +
        "P(1,1)=" + p[0].toFixed(3) + "，P(1,0)=" + p[1].toFixed(3) +
        "，P(0,1)=" + p[2].toFixed(3) + "，P(0,0)=" + p[3].toFixed(3) + "。<br>" +
        "边际检查：P(E=1)=" + (p[0] + p[1]).toFixed(3) +
        "，P(T=1)=" + (p[0] + p[2]).toFixed(3) + "。" +
        "κ>0 时 (1,1) 与 (0,0) 变大，表示疗效与毒性正相关；κ<0 时相反。";
    }
    [pe, pt, ps].forEach(function (x) { x.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**怎么读这张图**：先把 $\psi$ 拖到 0，四格乘积就是独立情形；再把 $\psi$ 拖到 3，观察 $(1,1)$ 与 $(0,0)$ 同时变大、$(1,0)$ 与 $(0,1)$ 同时变小。无论怎么拖，四格之和都是 1，边际 $\pi_E,\pi_T$ 都不变。**关联参数改变的是“联合怎么分”，不是“各自多少”。** 这一点是后面理解可接受性规则的关键：两条门控只看边际，等值线也只看边际的后验均值；copula 的 $\psi$ 影响似然与后验，却不直接进入可取度分数。

---

## 4.3 剂量可接受性标准

### 4.3.1 两条门控

设 $\underline{\pi}_E$ 是疗效概率的固定下界，$\overline{\pi}_T$ 是毒性概率的固定上界。两者都要向医生获取，取决于疾病、入选标准、标准治疗的疗效/毒性与试验治疗可能达到的效果。

设 $p_E,p_T$ 是固定的概率界值，通常取 .05–.20。给定当前数据，剂量 $x_j$ 满足

$$
\Pr\{\pi_{E,j}(\theta_E)>\underline{\pi}_E\mid\mathcal D_n,\widehat\theta\}>p_E \tag{4.3a}
$$

则称其**疗效可接受**；满足

$$
\Pr\{\pi_{T,j}(\theta_T)<\overline{\pi}_T\mid\mathcal D_n,\widehat\theta\}>p_T \tag{4.3b}
$$

则称其**毒性可接受**。同时满足两条的剂量才是**可接受剂量**。

这里的 $\widehat\theta$ 表示后验（原书用 $\widehat\theta$ 或 $\tilde\theta$，本章统一理解为“给定当前数据与先验”）。

### 4.3.2 等价改写：把“小概率”说成人话

初看之下，$p_E=p_T=.10$ 很小，似乎“只要后验概率超过 10% 就接受”太宽松。原书把它改写成等价的不接受规则，直觉就清楚了。取 $p_E=p_T=.10$，剂量 $x_j$ 不可接受，当且仅当

$$
\Pr\{\pi_{E,j}(\theta_E)<\underline{\pi}_E\mid\mathcal D_n,\tilde\theta\}>1-p_E=.90 \tag{4.3c}
$$

或

$$
\Pr\{\pi_{T,j}(\theta_T)>\overline{\pi}_T\mid\mathcal D_n,\tilde\theta\}>1-p_T=.90. \tag{4.3d}
$$

也就是说：**如果当前数据已经让你有 90% 的把握说“这个剂量很可能无效”或“这个剂量很可能过毒”，就把它踢出候选池。** 反过来，只有当你至少有 10% 的把握它可能达标时，才保留它。这个“10%”不是对疗效/毒性的要求，而是对“不要把可能有效的剂量过早扔掉”的容忍度。

<div class="box">
<div class="box-title">教学补充：为什么不能用 .90 作为接受界值</div>
<p>如果把 (4.3a) 写成 $\Pr\{\pi_E>\underline{\pi}_E\}>0.90$，等价于要求“有 90% 把握达标才接受”。在试验早期，样本量只有 3–9 例，几乎没有任何剂量能达到这个门槛；设计会在第一、二队列就把所有剂量判为不可接受，试验提前停止。原书因此强调：<strong>接受规则用一个小界值（.05–.20），拒绝规则用一个大界值（.80–.95）</strong>；两者是同一件事的两种说法。</p>
</div>

### 4.3.3 门控是动态的

后验概率是统计量，会随数据积累而变化。一个剂量在某个时刻被判为不可接受，后来可能因新数据被判为可接受；反之亦然。这不是设计缺陷，而是贝叶斯序贯决策的正常现象。重要的是：**每一次决策都只用当时已经观察到的数据**，不能偷看未来。

原书给出两个数值直觉：

- $\overline{\pi}_T=.10$ 大致是可得到合理设计的最小毒性上限；若取 .01，观察到一例毒性就很可能停止，等于宣称“任何毒性都不可接受”。
- $\underline{\pi}_E=.90$ 或 .95 实质上要求几乎每位患者都应答才能继续；在大多数肿瘤试验中不可行。

### 4.3.4 门控只决定“候选池”，不决定“排序”

两条规则把剂量分成“可接受/不可接受”，但不告诉你可接受剂量里哪个最好。一个毒性 .44、疗效 .41 的剂量与一个毒性 .12、疗效 .40 的剂量都可能通过门控（若 $\overline{\pi}_T=.45$、$\underline{\pi}_E=.40$），但医生显然更偏好后者。排序交给 4.4 节的等值线。

---

## 4.4 权衡等值线

### 4.4.1 目标等值线由三个“同等可取”的点确定

EffTox 的目标等值线 $\mathcal C$ 由三个用户指定的、同等可取的概率对确定：

$$
\pi_1^*=(\pi_{1,E}^*,0),\qquad
\pi_2^*=(1,\pi_{2,T}^*),\qquad
\pi_3^*=(\pi_{3,E}^*,\pi_{3,T}^*),
$$

并受约束

$$
\pi_{1,E}^*<\pi_{3,E}^*,\qquad \pi_{3,T}^*<\pi_{2,T}^*.
$$

三个点的含义：

- $\pi_1^*$：在**无毒性**时，医生认为“最低可接受”的疗效概率；再低就不值得治。
- $\pi_2^*$：在**疗效 100%** 时，医生愿意付出的最高毒性概率；再高就不值得。
- $\pi_3^*$：两者之间的一个折中点，用来把曲线弯成想要的形状。

只用两个端点会得到一条直线；第三个点让曲线可以凸向理想点 $(1,0)$，从而表达“疗效与毒性的边际交换率不是常数”。

### 4.4.2 可取度函数 (4.1)

给定 $\mathcal C$，对任意 $\pi=(\pi_E,\pi_T)\in[0,1]^2$，定义可取度

$$
\begin{aligned}
\phi(\pi)&=1-\|\pi-(1,0)\|_r\\
&=1-\left\{\left(\frac{\pi_E-1}{\pi_{1,E}^*-1}\right)^r
+\left(\frac{\pi_T-0}{\pi_{2,T}^*-0}\right)^r\right\}^{1/r},
\end{aligned} \tag{4.1}
$$

其中 $r>0$。这个定义把 $\pi$ 到理想点 $(1,0)$ 的“加权距离”做成了一个分数：理想点处 $\phi=1$；目标等值线 $\mathcal C$ 上 $\phi=0$；越靠近理想点，$\phi$ 越大。

$r$ 由目标等值线经过第三个点确定：

$$
\phi(\pi_{3,E}^*,\pi_{3,T}^*)=0.
$$

EffTox 用二分法解这个关于 $r$ 的方程。$r$ 一旦确定，整族等值线就由

$$
\mathcal C_\delta=\{\pi\in[0,1]^2:\phi(\pi)=\delta\} \tag{4.4a}
$$

生成。$\delta=0$ 是目标等值线；$\delta>0$ 的等值线更靠近 $(1,0)$，$\delta<0$ 的更远离。

$r$ 的几何意义：$r=1$ 时等值线是直线；$r>1$ 时等值线向理想点凸；$r$ 越大，曲线越“陡”，对“提高疗效”的相对回报越大。**目标等值线是否足够陡，直接决定设计会不会卡在中间剂量**——这是 4.8 节的主题。

### 4.4.3 用后验均值给剂量打分

试验中每次要选剂量时，计算每个剂量的后验均值边际概率

$$
\mu_{E,j,n}=E\{\pi_{E,j}(\theta_E)\mid\mathcal D_n\},\qquad
\mu_{T,j,n}=E\{\pi_{T,j}(\theta_T)\mid\mathcal D_n\}. \tag{4.4b}
$$

剂量 $x_j$ 的可取度定义为

$$
\phi_j=\phi(\mu_{E,j,n},\mu_{T,j,n}). \tag{4.4c}
$$

在可接受剂量集合中，取 $\phi_j$ 最大者治疗下一队列。若所有剂量都不可接受，停止试验且不选剂量。

注意：这里用的是**后验均值**，不是后验分布的全貌。两个剂量可能有相同的后验均值但不同的后验方差；EffTox 的排序只看均值，方差通过可接受性门控间接体现（方差大时，$\Pr\{\pi_E>\underline{\pi}_E\}$ 与 $\Pr\{\pi_T<\overline{\pi}_T\}$ 更难同时过线）。这是设计的一个简化，也是它运行特性的来源之一。

### 4.4.4 替代构造：欧氏距离比

原书还给出一种更简单的等值线构造。对给定 $\pi$，记 $\pi_{\mathcal C}$ 为从 $\pi$ 到 $(1,0)$ 的直线与目标等值线 $\mathcal C$ 的交点，则可取度定义为

$$
\phi(\pi)=\frac{\|\pi_{\mathcal C}-(1,0)\|_2}{\|\pi-(1,0)\|_2}. \tag{4.4d}
$$

它的意思是：把“当前点到理想点的距离”与“目标等值线到理想点的距离”相比。目标等值线上比值为 1；越靠近理想点比值越大。为避免无穷，可用 $1-e^{-\phi(\pi)}$ 或任何单调变换；单调变换不改变排序。

本章交互图与 R 复算使用 (4.1)，因为它的参数 $r$ 可以由三个目标点直接解出；欧氏距离比只作为理解“等值线是等可取线”的辅助。

### 交互演示：图 4.2　权衡等值线与可取度

```html
<div class="viz" data-viz id="viz-04-contour">
  <div class="viz-head">
    <p class="viz-title">图 4.2（教程重画原书 Figure 4.2）　目标等值线与可取度：C1–C4 为什么越变越缓</p>
    <p class="viz-sub">切换 Table 4.3 的四组目标等值线，拖动候选概率点，观察 $r$、$\phi$ 与“可接受/不可接受”。曲线由 (4.1) 实时重算；原书 Table 4.3 的 trade-off 分数是 EffTox 程序的内部尺度，不能逐点复现。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:260px">
        <label>目标等值线预设</label>
        <div style="display:flex;gap:6px;flex-wrap:wrap;margin-top:6px">
          <button type="button" class="btn" data-preset="C1">C1（AML 校准）</button>
          <button type="button" class="btn" data-preset="C2">C2</button>
          <button type="button" class="btn" data-preset="C3">C3</button>
          <button type="button" class="btn" data-preset="C4">C4</button>
        </div>
      </div>
      <div class="ctl">
        <label for="ce-04">候选 $\pi_E$：<output id="ce-04-out">0.65</output></label>
        <input type="range" id="ce-04" min="0" max="1" step="0.01" value="0.65">
      </div>
      <div class="ctl">
        <label for="ct-04">候选 $\pi_T$：<output id="ct-04-out">0.25</output></label>
        <input type="range" id="ct-04" min="0" max="1" step="0.01" value="0.25">
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="fig-04-contour" class="chart-scroll"></div>
    <div class="viz-readout prose" id="ro-04-contour"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>目标等值线 $\mathcal C$</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>其他 $\delta$ 等值线</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>候选剂量</span>
      <span class="item"><span class="swatch" style="background:var(--series-1);opacity:.18"></span>可接受区域（示例界值）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-04-contour");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var pe = document.getElementById("ce-04");
    var pt = document.getElementById("ct-04");
    var out = document.getElementById("ro-04-contour");
    var presets = {
      C1: { p1E: 0.40, p2T: 0.75, p3E: 0.60, p3T: 0.30, label: "C1" },
      C2: { p1E: 0.35, p2T: 0.60, p3E: 0.60, p3T: 0.30, label: "C2" },
      C3: { p1E: 0.30, p2T: 0.50, p3E: 0.60, p3T: 0.40, label: "C3" },
      C4: { p1E: 0.20, p2T: 0.45, p3E: 0.45, p3T: 0.35, label: "C4" }
    };
    var cur = presets.C1;

    function solveR(p) {
      var f = function (r) {
        return Math.pow((p.p3E - 1) / (p.p1E - 1), r) +
               Math.pow(p.p3T / p.p2T, r) - 1;
      };
      var lo = 1e-6, hi = 60;
      for (var i = 0; i < 200; i++) {
        var mid = (lo + hi) / 2;
        if (f(mid) > 0) lo = mid; else hi = mid;
      }
      return (lo + hi) / 2;
    }
    function phi(e, t, p, r) {
      var n = Math.pow(
        Math.pow((e - 1) / (p.p1E - 1), r) + Math.pow(t / p.p2T, r), 1 / r);
      return 1 - n;
    }

    function draw() {
      var r = solveR(cur);
      var e = +pe.value, t = +pt.value;
      document.getElementById("ce-04-out").textContent = e.toFixed(2);
      document.getElementById("ct-04-out").textContent = t.toFixed(2);
      var chart = new Chart(host, {
        height: 360,
        xDomain: [0, 1], yDomain: [0, 1],
        xTicks: 6, yTicks: 6,
        xLabel: "疗效概率 πE", yLabel: "毒性概率 πT",
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(1); }
      }).setScales([0, 1], [0, 1]).axes();

      // 可接受区域（原书 AML 例：πE ≥ .40，πT ≤ .45）
      chart.rect(0.40, 0, 0.60, 0.45, { color: "var(--series-1)", opacity: 0.12 });
      chart.vline(0.40, { color: "var(--line-strong)", dash: "3 3", label: "πE 下限 .40" });
      chart.hline(0.45, { color: "var(--line-strong)", dash: "3 3", label: "πT 上限 .45" });

      // 等值线：δ = -0.4, -0.2, 0, 0.2, 0.4, 0.6
      var levels = [-0.4, -0.2, 0, 0.2, 0.4, 0.6];
      levels.forEach(function (d) {
        var pts = [];
        for (var i = 0; i <= 120; i++) {
          var ee = i / 120;
          var N = 1 - d;
          if (N <= 0) continue;
          var A = (ee - 1) / (cur.p1E - 1);
          var ar = Math.pow(Math.abs(A), r);
          if (Math.pow(N, r) - ar < 0) continue;
          var B = Math.pow(Math.pow(N, r) - ar, 1 / r);
          var tt = cur.p2T * B;
          if (tt >= 0 && tt <= 1) pts.push([ee, tt]);
        }
        if (pts.length > 1) {
          chart.line(pts, {
            color: d === 0 ? "var(--series-1)" : "var(--series-3)",
            width: d === 0 ? 2.6 : 1.3,
            opacity: d === 0 ? 1 : 0.55,
            dash: d === 0 ? "none" : "5 4"
          });
        }
      });

      // 三个目标点
      chart.dots([[cur.p1E, 0], [1, cur.p2T], [cur.p3E, cur.p3T]],
                 { color: "var(--series-1)", r: 4 });
      chart.text(chart.x(cur.p3E) - 8, chart.y(cur.p3T) + 14,
                 "π3=(" + cur.p3E.toFixed(2) + "," + cur.p3T.toFixed(2) + ")",
                 { size: 11, anchor: "end" });
      // 候选点
      chart.dots([[e, t]], { color: "var(--series-2)", r: 6 });
      chart.text(chart.x(e) + 9, chart.y(t) + 24,
                 "候选 (" + e.toFixed(2) + "," + t.toFixed(2) + ")",
                 { size: 11, weight: 600 });
      var ph = phi(e, t, cur, r);
      var acceptable = e >= 0.40 && t <= 0.45;
      out.innerHTML =
        "<strong>" + cur.label + "：r = " + r.toFixed(3) + "</strong>；" +
        "目标点 π1=(" + cur.p1E.toFixed(2) + ",0)，π2=(1," + cur.p2T.toFixed(2) +
        ")，π3=(" + cur.p3E.toFixed(2) + "," + cur.p3T.toFixed(2) + ")。<br>" +
        "候选点 φ = " + ph.toFixed(3) + "；" +
        (ph > 0 ? "在目标等值线内侧（比目标更可取）" : ph < 0 ? "在目标等值线外侧（不如目标可取）" : "恰在目标等值线上") +
        "。" + (acceptable ? "按示例界值（πE≥.40 且 πT≤.45）属于可接受区域。" : "按示例界值不属于可接受区域。") +
        "<br><span class='muted'>预设 C1–C4 的 target pairs 来自 Table 4.3；原书把 π2 与 π3 的数值顺序写反，本图按 (4.1) 的定义重排。</span>";
    }

    var buttons = host.parentNode.querySelectorAll("[data-preset]");
    Array.prototype.forEach.call(buttons, function (b) {
      b.addEventListener("click", function () {
        cur = presets[b.getAttribute("data-preset")];
        draw();
      });
    });
    [pe, pt].forEach(function (x) { x.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**怎么读这张图**：先点 C1，目标等值线穿过 $(.40,0)$、$(1,.75)$ 与 $(.60,.30)$。把候选点拖到 $(.65,.25)$：它在目标线内侧，$\phi\approx+.14$，且落在可接受区域。再点 C2–C4，目标点逐步向“低疗效、低毒性”移动，曲线变缓；同一个候选点的 $\phi$ 会变小，甚至变成负值。C3、C4 的问题不是“模型算错”，而是**它们给递增到高剂量的回报太小**：从 $(.50,.30)$ 升到 $(.60,.30)$ 的 $\phi$ 增量不足以抵消不确定性，算法就停在中间剂量。

---

## 4.5 建立先验

### 4.5.1 哪些参数固定，哪些要校准

EffTox 先验采用

$$
\psi\sim N(0,1),\qquad \beta_{E,2}\sim N(0,.20). \tag{4.5a}
$$

$\psi$ 的 $N(0,1)$ 对应 $\kappa$ 大致在 $(-.46,.46)$ 之间，表达“允许中等正/负相关，但不极端”。$\beta_{E,2}\sim N(0,.20)$ 让二次项通常很小，疗效曲线“接近单调但允许轻微弯曲”。这两个先验在一般情形下效果良好，不再校准。

其余四个参数采用独立正态先验：

$$
\mu_k\sim N(\widetilde\mu_{k,\mu},\widetilde\sigma_{k,\mu}^2),\qquad
\beta_{k,1}\sim N(\widetilde\mu_{k,\beta},\widetilde\sigma_{k,\beta}^2),\qquad k=E,T. \tag{4.5b}
$$

于是要确定八个超参数：

$$
\widetilde\mu=(\widetilde\mu_{E,\mu},\widetilde\mu_{T,\mu},\widetilde\mu_{E,\beta},\widetilde\mu_{T,\beta}),
$$

$$
\widetilde\sigma=(\widetilde\sigma_{E,\mu},\widetilde\sigma_{E,\beta},\widetilde\sigma_{T,\mu},\widetilde\sigma_{T,\beta}).
$$

按结局重排，每个结局一组：

$$
\widetilde\theta_k=(\widetilde\mu_{k,\mu},\widetilde\mu_{k,\beta},\widetilde\sigma_{k,\mu},\widetilde\sigma_{k,\beta}),\qquad k=E,T. \tag{4.5c}
$$

### 4.5.2 超均值由专家取值确定

对每个剂量 $j$，专家给出疗效与毒性的先验均值概率：

$$
(\mu_{E,1}^{(e)},\mu_{T,1}^{(e)}),\dots,(\mu_{E,J}^{(e)},\mu_{T,J}^{(e)}).
$$

模型诱导的先验均值概率为

$$
\mu_{k,j}(\widetilde\theta_k)=E\{\pi_{k,j}(\theta_k)\mid\widetilde\theta_k\}
=\int_{\theta_k}\pi_{k,j}(\theta_k)\,p(\theta_k\mid\widetilde\theta_k)\,d\theta_k. \tag{4.5d}
$$

注意 $\mu_{k,j}(\widetilde\theta_k)$ 不是 $\operatorname{logit}^{-1}(\widetilde\mu_{k,\mu}+\widetilde\mu_{k,\beta}x_j)$：由于 $\mu$ 与 $\beta$ 都有方差，logistic 是非线性变换，$E[\pi(\theta)]\neq\pi(E[\theta])$。原书用数值积分/蒙特卡洛近似 (4.5d)；本章的 R 复算用 delta 近似演示方向，不冒充 EffTox 的完整积分。

一个技术要点：即使 $J=3$，也有 $2J=6$ 个专家均值，而 $\dim(\widetilde\mu)=4$，所以方程超定。简单做法是只取 4 个值；但这样会丢掉信息。原书改用**最小二乘**：让模型诱导的均值尽量接近全部 $2J$ 个专家值。

### 4.5.3 超标准差由 ESS 校准

给定 $\widetilde\mu$，$\widetilde\sigma$ 决定先验的信息强度。但 $\widetilde\sigma=.65$、$2.8$ 或 $6.5$ 本身没有直观含义；**必须先定 ESS 目标，再反解 $\widetilde\sigma$**。

对每个结局 $k$ 与剂量 $j$，把先验 $\pi_{k,j}(\theta_k\mid\widetilde\theta_k)$ 用 beta 分布近似，得到近似 ESS：

$$
\mathrm{ESS}_{k,j}(\widetilde\theta_k)
=\frac{\widetilde\mu_{k,j}(1-\widetilde\mu_{k,j})}{\widetilde\sigma_{k,j}^2}-1, \tag{4.5e}
$$

其中 $\widetilde\mu_{k,j}$ 与 $\widetilde\sigma_{k,j}$ 分别是 $\pi_{k,j}$ 的先验均值与先验标准差。对 $J$ 个剂量取平均：

$$
\overline{\mathrm{ESS}}_k(\widetilde\theta_k)
=J^{-1}\sum_{j=1}^{J}\mathrm{ESS}_{k,j}(\widetilde\theta_k). \tag{4.5f}
$$

目标函数为

$$
\begin{aligned}
\phi_k(\widetilde\theta_k)
={}&\sum_{j=1}^{J}\{\mu_{k,j}^{(e)}-\mu_{k,j}(\widetilde\theta_k)\}^2\\
&+0.1\{\overline{\mathrm{ESS}}_k(\widetilde\theta_k)-\mathrm{ESS}_{\text{target},k}\}^2
+0.02(\widetilde\sigma_{k,\mu}-\widetilde\sigma_{k,\beta})^2.
\end{aligned} \tag{4.2}
$$

三项各管一件事：

1. **拟合专家均值**：让模型诱导的 $\mu_{k,j}$ 接近 $\mu_{k,j}^{(e)}$；
2. **校准信息强度**：让平均 ESS 接近目标；
3. **稳定数值优化**：防止 $\widetilde\sigma_{k,\mu}$ 与 $\widetilde\sigma_{k,\beta}$ 相差几个数量级，导致 Nelder–Mead 失稳。

使 (4.2) 最小的 $\widetilde\theta_k$ 用 Nelder–Mead 算法求。初值由两步给出：先用最低与最高剂量的 logit 方程解 $\widetilde\mu$，

$$
\operatorname{logit}\{\mu_{k,j}^{(e)}\}=\widetilde\mu_{k,\mu}+\widetilde\mu_{k,\beta}x_j,\qquad j=1,J, \tag{4.5g}
$$

再用一阶泰勒展开近似方差，解 $\widetilde\sigma$：

$$
\operatorname{var}\{\pi_{k,j}(\theta_k\mid\widetilde\theta_k)\}
\doteq[\{\operatorname{logit}^{-1}\}'(\widetilde\mu_{k,\mu}+\widetilde\mu_{k,\beta}x_j)]^2
(\widetilde\sigma_{k,\mu}^2+\widetilde\sigma_{k,\beta}^2x_j^2). \tag{4.5h}
$$

右端用 beta 近似

$$
\operatorname{var}\{\pi_{k,j}\}\doteq
\frac{\mu_{k,j}^{(e)}(1-\mu_{k,j}^{(e)})}{\mathrm{ESS}_{\text{target},k}+1}. \tag{4.5i}
$$

在 $x_1$ 与 $x_J$ 处分别求值，左端取几何平均、右端取算术平均，令二者相等解 $\widetilde\sigma$。这只是初值；Nelder–Mead 会用完整目标函数 (4.2) 修正。

<div class="box">
<div class="box-title">重要更正：$\widetilde\sigma$ 越大不是“越有信息”</div>
<p>原书 p.65 有一句“较大的 $\widetilde\sigma_{k,\mu}$ 与 $\widetilde\sigma_{k,\beta}$ 给出关于 $\mu$ 与 $\beta$ 信息性更强的先验”。这在方向上写反了：<strong>标准差越大，先验越弥散，信息越弱；标准差越小，先验越集中，信息越强。</strong>原书自己在 p.74 的数值也证明了这一点：$\mathrm{ESS}_{\text{target}}=10$ 对应 $\widetilde\sigma\approx.65$–.70（强先验），$\mathrm{ESS}=.9$ 对应 $2.8$–2.9，$\mathrm{ESS}=.3$ 对应 $6.5$–6.9（弱先验）。本讲按“$\widetilde\sigma$ 小 = 强先验”讲解，并在问题记录中标注原文方向错误。不要因为追求“大 $\widetilde\sigma$”而把先验做得过弱；过弱的先验同样会产生病态设计。</p>
</div>

### 4.5.4 ESS 目标取多少

原书建议 $\mathrm{ESS}_{\text{target}}$ 取 .3–1.5，通常令 $\mathrm{ESS}_{\text{target},E}=\mathrm{ESS}_{\text{target},T}$。实践中 .9 左右效果良好。为什么不是越大越好？

- **ESS 太大**（如 10）：先验相当于 10 名患者，早期数据难以纠正错误信念；若医生对毒性过于乐观，设计会在过毒剂量上停留太久。Table 4.4 的 ESS=10 行为就是例子。
- **ESS 太小**（如 .3）：先验几乎不提供信息，早期决策噪声大；设计容易在剂量间来回跳，甚至选中次优剂量。
- **ESS≈.9** 满足“三只小熊”准则：不像 10 那样过大，也不像 .3 那样过小，“恰到好处”。

### 交互演示：图 4.3　用 ESS 校准先验强度

```html
<div class="viz" data-viz id="viz-04-ess">
  <div class="viz-head">
    <p class="viz-title">图 4.3（教程图）　$\widetilde\sigma$ 与近似 ESS：先验越集中，ESS 越大</p>
    <p class="viz-sub">用 AML/MDS 例的四个专家均值（Table 4.1 情景 1）演示 delta 近似。拖动 $\widetilde\sigma$ 或目标 ESS，观察毒性/疗效的平均 ESS 与四个剂量的 95% 先验区间。教学简化：$\beta_{E,2}=0$，且用 delta 方法而非 EffTox 的完整数值积分。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="sig-04">先验超标准差 $\widetilde\sigma$：<output id="sig-04-out">1.50</output></label>
        <input type="range" id="sig-04" min="0.30" max="4.00" step="0.05" value="1.50">
      </div>
      <div class="ctl">
        <label for="ess-04">目标 ESS：<output id="ess-04-out">0.90</output></label>
        <input type="range" id="ess-04" min="0.30" max="5.00" step="0.10" value="0.90">
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="fig-04-ess" class="chart-scroll"></div>
    <div class="viz-readout prose" id="ro-04-ess"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>毒性平均 ESS</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>疗效平均 ESS</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>目标 ESS</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-04-ess");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var sig = document.getElementById("sig-04");
    var target = document.getElementById("ess-04");
    var out = document.getElementById("ro-04-ess");
    var doses = [20, 30, 40, 50];
    var logs = doses.map(function (d) { return Math.log(d); });
    var meanLog = logs.reduce(function (a, b) { return a + b; }, 0) / logs.length;
    var x = logs.map(function (v) { return v - meanLog; });
    var muT = [0.20, 0.25, 0.35, 0.60];
    var muE = [0.25, 0.35, 0.55, 0.60];
    var logit = function (p) { return Math.log(p / (1 - p)); };
    var expit = function (v) { return 1 / (1 + Math.exp(-v)); };
    function endpointFit(eta) {
      var n = eta.length;
      var b = (eta[n - 1] - eta[0]) / (x[n - 1] - x[0]);
      var a = eta[0] - b * x[0];
      return [a, b];
    }
    var fitT = endpointFit(muT.map(logit));
    var fitE = endpointFit(muE.map(logit));

    function essAt(mu, beta, s, xj) {
      var p = expit(mu + beta * xj);
      var d = p * (1 - p);
      var v = d * d * (s * s + s * s * xj * xj);
      var e = p * (1 - p) / v - 1;
      return isFinite(e) ? Math.max(0, e) : 0;
    }
    function avgEss(mu, beta, s) {
      var z = 0;
      for (var i = 0; i < x.length; i++) z += essAt(mu, beta, s, x[i]);
      return z / x.length;
    }
    function solveSigma(mu, beta, targetEss) {
      var f = function (s) { return avgEss(mu, beta, s) - targetEss; };
      var lo = 0.05, hi = 8;
      for (var i = 0; i < 200; i++) {
        var mid = (lo + hi) / 2;
        if (f(mid) > 0) lo = mid; else hi = mid;
      }
      return (lo + hi) / 2;
    }

    function draw() {
      var s = +sig.value;
      var te = +target.value;
      document.getElementById("sig-04-out").textContent = s.toFixed(2);
      document.getElementById("ess-04-out").textContent = te.toFixed(2);
      var sT = solveSigma(fitT[0], fitT[1], te);
      var sE = solveSigma(fitE[0], fitE[1], te);
      var chart = new Chart(host, {
        height: 330,
        xDomain: [0.3, 4], yDomain: [0, 16],
        xTicks: 6, yTicks: 6,
        xLabel: "先验超标准差 σ̃", yLabel: "平均近似 ESS",
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(0); }
      }).setScales([0.3, 4], [0, 16]).axes();
      var tPts = [], ePts = [];
      for (var i = 0; i <= 120; i++) {
        var ss = 0.3 + (4 - 0.3) * i / 120;
        tPts.push([ss, Math.min(16, avgEss(fitT[0], fitT[1], ss))]);
        ePts.push([ss, Math.min(16, avgEss(fitE[0], fitE[1], ss))]);
      }
      chart.line(tPts, { color: "var(--series-1)", width: 2 });
      chart.line(ePts, { color: "var(--series-2)", width: 2, dash: "6 4" });
      chart.hline(te, { color: "var(--line-strong)", dash: "4 4", label: "目标 " + te.toFixed(2) });
      chart.vline(s, { color: "var(--series-3)", dash: "3 3" });
      chart.dots([[s, Math.min(16, avgEss(fitT[0], fitT[1], s))]], { color: "var(--series-1)", r: 4.5 });
      chart.dots([[s, Math.min(16, avgEss(fitE[0], fitE[1], s))]], { color: "var(--series-2)", r: 4.5 });
      chart.text(chart.x(s) + 6, chart.m.top + 18,
                 "当前 σ̃=" + s.toFixed(2), { size: 11 });

      var rows = "";
      for (var j = 0; j < 4; j++) {
        var pT = expit(fitT[0] + fitT[1] * x[j]);
        var pE = expit(fitE[0] + fitE[1] * x[j]);
        var etaT = fitT[0] + fitT[1] * x[j];
        var etaE = fitE[0] + fitE[1] * x[j];
        var dEta = Math.sqrt(s * s + s * s * x[j] * x[j]);
        rows += "<tr><td>d" + (j + 1) + " = " + doses[j] + "</td>" +
                "<td>" + muT[j].toFixed(2) + "</td>" +
                "<td>" + pT.toFixed(2) + "</td>" +
                "<td>[" + expit(etaT - 1.96 * dEta).toFixed(2) + ", " + expit(etaT + 1.96 * dEta).toFixed(2) + "]</td>" +
                "<td>" + muE[j].toFixed(2) + "</td>" +
                "<td>" + pE.toFixed(2) + "</td>" +
                "<td>[" + expit(etaE - 1.96 * dEta).toFixed(2) + ", " + expit(etaE + 1.96 * dEta).toFixed(2) + "]</td></tr>";
      }
      out.innerHTML =
        "<strong>当前 σ̃=" + s.toFixed(2) + "：毒性平均 ESS≈" + avgEss(fitT[0], fitT[1], s).toFixed(2) +
        "，疗效平均 ESS≈" + avgEss(fitE[0], fitE[1], s).toFixed(2) + "。</strong> " +
        "要把平均 ESS 校准到 " + te.toFixed(2) + "，delta 近似给出毒性 σ̃≈" + sT.toFixed(2) +
        "、疗效 σ̃≈" + sE.toFixed(2) + "。<br>" +
        "<table class='mini'><thead><tr><th>剂量</th><th>πT 专家</th><th>πT 拟合</th><th>πT 95% 先验</th>" +
        "<th>πE 专家</th><th>πE 拟合</th><th>πE 95% 先验</th></tr></thead><tbody>" + rows + "</tbody></table>" +
        "<span class='muted'>95% 区间是 delta 近似（正态→logistic 的一阶传播），两端截断到 [0,1]；" +
        "原书 EffTox 用完整数值积分，数值会不同。关键是方向：σ̃ 越小，ESS 越大，区间越窄。</span>";
    }
    [sig, target].forEach(function (z) { z.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**怎么读这张图**：把 $\widetilde\sigma$ 从 0.5 拖到 3，平均 ESS 从约 15 掉到接近 0；四个剂量的 95% 先验区间同步变宽。再把目标 ESS 从 .9 拖到 2，标出的“校准 $\widetilde\sigma$”会变小。**先验强度不是靠拍脑袋定一个 $\widetilde\sigma$，而是先定 ESS 目标，再让 $\widetilde\sigma$ 去满足它。** 图中 delta 近似给出 ESS=.9 时 $\widetilde\sigma\approx1.48$，而原书完整算法给出约 2.8–2.9；两者的数值差别正说明“ESS 依赖近似口径”，方向与单调性则一致。

---

## 4.6 构造设计的步骤

原书给出八步。把它当成一张“和医生开设计会”的清单，而不是统计软件的操作手册。

### 步骤 1：定义临床问题

确定疾病、入选标准、治疗、待研究剂量、疗效与毒性的定义，以及可接受性规则使用的 $\overline{\pi}_T$ 与 $\underline{\pi}_E$。

这一步最容易被统计学家草率对待。原书用 AML 与实体瘤的对比说明为什么不能套模板：

- AML 起源于骨髓。化疗对癌细胞的毒性只略高于正常细胞，要让 AML 有效，必须用更激进的剂量，因此骨髓毒性（如白细胞降低导致的感染）在 AML 患者中可能被视为“可接受”。
- 实体瘤患者的同样骨髓毒性可能不可接受；恶心呕吐也更可能限制实体瘤化疗的递增。
- AML 的“应答”常定义为治疗开始 42 天内完全缓解（白细胞/血小板恢复到指定水平、原始细胞 <5%）；实体瘤的“应答”常定义为 MRI/PET 上肿瘤缩小 ≥50%。

因此，AML 试验可能取 $\overline{\pi}_T=.45$，乳腺癌试验可能取 .20；$\underline{\pi}_E$ 也会完全不同。**界值是临床判断，不是统计常数。**

### 步骤 2：定样本量、队列规模、入组速率

$N$ = 最大样本量，$c$ = 队列规模（1、2 或 3），以及预期入组速率。$J$ 个剂量需要足够多的队列 $N/c$ 才能可靠探索。原书经验：

- $N=18$–24 大致是 EffTox 能可行运行的最小试验，且只适合 $J=3$ 或 4；
- $J=3$、$N=18$ 可行，但整体可靠性非常有限；
- EffTox 同时完成 Ⅰ 期与 Ⅱ 期，所以不能按传统 Ⅰ 期的 18–24 例“够用”来理解；它还要给出疗效证据。

### 步骤 3：提炼先验均值与初始目标等值线

请医生给出每个剂量的疗效/毒性先验均值，以及确定目标等值线的三对概率。要提醒医生：**初始等值线通常需要根据模拟调整得更陡**，否则设计可能卡在中间剂量。这一点必须事先说明，避免医生觉得“我给的曲线被偷偷改了”。

### 步骤 4：定 ESS 目标并导出先验超参数

ESS 目标通常 .4–1.5，推荐 .9 左右；用 4.5 节算法导出 $\widetilde\mu,\widetilde\sigma$。

### 步骤 5：指定模拟情景

用假定真值 $(\pi_{E,j},\pi_{T,j})$，$j=1,\dots,J$ 描述一组情景。情景要覆盖：

- 最可取剂量在低、中、高位置；
- 剂量–疗效曲线陡/平；
- 毒性随剂量升/平；
- 没有可用剂量（应高概率停止）。

### 步骤 6：初步模拟校准设计参数

每个情景 100–400 次重复即可，先重点调 $\mathcal C$。原书的校准目标是：**在所有 $\pi_{T,j}$ 都低、$\pi_{E,j}$ 随 $j$ 大幅增大的情景中，设计仍能可靠递增到高剂量。** 如果等值线太缓，设计会停在中间剂量，正确选择率高不了。

### 步骤 7：迭代

必要时重复步骤 1–6，直到运行特性可接受。这里没有“一次算对”的公式；设计是校准出来的。

### 步骤 8：最终模拟

每情景 1000–4000 次重复，确定最终运行特性，写进试验方案。情景数通常 4–12 个。

### 4.6.1 Figure 4.1 的软件界面

原书 Figure 4.1 是 EffTox 程序的图形界面截图。教程不复制截图，只把界面上需要填的字段重画成下表：

| 界面区域 | 字段 | 作用 |
|---|---|---|
| Doses | Number=5；Units=mcl/kg；Values=1,2,4,6.6,10；Starting value=1 | 剂量个数、单位、具体剂量、起始剂量 |
| Dose “x” is acceptable if | Toxicity: $\Pr\{\pi_T(x,\theta)<\pi_T^*\mid\text{data}\}\ge p_{T,L}$；$\pi_T^*=.30000$，$p_{T,L}=.10000$ | 毒性可接受性门控 |
| 同上 | Efficacy: $\Pr\{\pi_E(x,\theta)>\pi_E^*\mid\text{data}\}\ge p_{E,L}$；$\pi_E^*=.50000$，$p_{E,L}=.10000$ | 疗效可接受性门控 |
| Trade-off Function Parameters | Calculator…；小图显示等值线族 | 由三对目标概率生成 $\mathcal C$ 与 $r$ |
| Prior Hyperparameters | Calculator…；每个剂量的 elicited mean P(T)、P(E) | 由专家均值 + ESS 反解 $\widetilde\mu,\widetilde\sigma$ |
| Patients in Trial | Max sample size=39；Cohort size=3 | 样本量与队列规模 |

这张表说明：**EffTox 程序不是“黑箱自动设计”，而是把本章所有参数显式摆在一个界面上**。医生/统计师要填剂量、界值、目标点、专家均值、ESS、样本量；程序负责计算等值线、后验与分配。

---

## 4.7 示例：丙戊酸 + 伊达比星治疗 AML/MDS

### 4.7.1 设计设定

原书用一项 Ⅰ–Ⅱ 期试验说明 EffTox：

- 患者：预后不良的 AML 或骨髓增生异常综合征（MDS）。
- 治疗：伊达比星固定 12 mg/m²，每日静脉推注，连用 3 天；丙戊酸（VA）口服，每日一次，连用 21 天。
- VA 剂量：20、30、40、50 mg/m²（$J=4$）。
- 毒性：治疗开始 42 天内死亡或严重感染。
- 疗效：第 42 天达到完全缓解（CR）。
- 先验均值：Table 4.1 情景 1 的真值概率（原书把这个情景同时用作先验均值）。
- 先验信息强度：$\mathrm{ESS}_{\text{target}}=.90$。
- 疗效下界 $\underline{\pi}_E=.40$；毒性上界 $\overline{\pi}_T=.45$。
- 可接受性概率界值：$p_E=p_T=.10$（原书印成 $p_{L,T}=p_{L,T}$，疑为排版重复）。
- 目标等值线：三对同等可取概率 $(.40,0)$、$(.60,.30)$、$(1,.75)$。
- 最大样本量 $N=60$，队列规模 3，首队列在最低剂量 20 mg/m²。

按 (4.1) 的定义，三对点应重排为

$$
\pi_1^*=(.40,0),\qquad \pi_2^*=(1,.75),\qquad \pi_3^*=(.60,.30).
$$

原书把 $\pi_2^*$ 与 $\pi_3^*$ 的数值顺序写反；若按字面顺序代入，$\pi_2^*=(.60,.30)$ 不满足“疗效=1”的定义，且 $\pi_3^*=(1,.75)$ 不满足 $\pi_{3,T}^*<\pi_{2,T}^*$。本讲按定义重排，并在问题记录中标注。

### 4.7.2 Table 4.1：四个情景的运行特性

把原表逐格重画如下。列是剂量（含“None”=停止且不选剂量）；每个情景四行：真值 $(\pi_T,\pi_E)$、trade-off 分数、选中率（%）、治疗例数。

| 剂量 (mg/m²) | 20 | 30 | 40 | 50 | None |
|---|---:|---:|---:|---:|---:|
| **情景 1** | | | | | |
| 真值 $(\pi_T,\pi_E)$ | (.20, .25) | (.25, .35) | (.35, .55) | (.60, .60) | — |
| Trade-off | 63 | 71 | 87 | 69 | — |
| 选中率 % | 3 | 20 | **50** | 14 | 13 |
| 治疗例数 | 7 | 15 | 21 | 11 | — |
| **情景 2** | | | | | |
| 真值 $(\pi_T,\pi_E)$ | (.10, .30) | (.15, .45) | (.20, .60) | (.25, .80) | — |
| Trade-off | 77 | 93 | 113 | 146 | — |
| 选中率 % | 4 | 22 | 21 | **53** | 0 |
| 治疗例数 | 6 | 16 | 14 | 24 | — |
| **情景 3** | | | | | |
| 真值 $(\pi_T,\pi_E)$ | (.30, .60) | (.55, .65) | (.70, .70) | (.80, .75) | — |
| Trade-off | 100 | 78 | 68 | 64 | — |
| 选中率 % | **83** | 8 | 0 | 0 | 9 |
| 治疗例数 | 46 | 9 | 1 | 0 | — |
| **情景 4** | | | | | |
| 真值 $(\pi_T,\pi_E)$ | (.65, .50) | (.70, .60) | (.75, .65) | (.80, .70) | — |
| Trade-off | 55 | 59 | 59 | 60 | — |
| 选中率 % | 5 | 0 | 0 | 0 | **95** |
| 治疗例数 | 13 | 2 | 0 | 0 | — |

**怎么读**：

- 情景 1：目标剂量 $d_3=40$，选中率 50%；$d_4=50$ 的 trade-off 分数 69 低于 $d_3$ 的 87，因为它毒性 .60 太高，尽管疗效 .60 也高。选中率 14% 仍存在，说明后验波动会让部分试验选到 $d_4$。
- 情景 2：目标剂量 $d_4=50$，选中率 53%，治疗 24 例；这是一个“高剂量疗效明显更好、毒性还可接受”的情景。
- 情景 3：目标剂量 $d_1=20$，选中率 83%，治疗 46 例；所有更高剂量的毒性都太高，设计很快退回最低剂量。
- 情景 4：没有任何剂量同时满足疗效与毒性；95% 的试验停止且不选剂量。这是设计**必须**具备的能力：不是每个试验都能选出一个“最佳剂量”。

**行和检查**：四个情景的选中率行和都是 100；治疗例数分别为 54、60、56、15。情景 1、3、4 因提前停止而少于 60；情景 2 用满 60。教程的 `chapter-04.R` 复算了这些加总。

### 4.7.3 Table 4.2：样本量的影响

| 决策 | $N=24$ | 36 | 48 | 60 | 72 | 84 |
|---|---:|---:|---:|---:|---:|---:|
| 情景 1 选 $d_3$ | 35 | 38 | 47 | 50 | 52 | 56 |
| 情景 2 选 $d_4$ | 45 | 47 | 47 | 50 | 52 | 53 |
| 情景 3 选 $d_1$ | 78 | 80 | 81 | 83 | 86 | 86 |
| 情景 4 提前停止 | 78 | 88 | 92 | 95 | 95 | 96 |

表中数字是“作出最佳可能决策”的概率（%）。原书结论：对这个试验，$N\ge48$ 表现相当好；随 $N$ 减小可靠性稳步下降；$N=36$ 或 24 时可靠性、安全性或两者大幅下降。注意情景 4 的停止率对 $N$ 最敏感：$N=24$ 时只有 78%，意味着 22% 的试验会在证据不足时选一个剂量；$N=60$ 时升到 95%。

### 4.7.4 为什么 trade-off 分数不能逐点复算

原表情景 1 的 trade-off 分数是 63、71、87、69；按 (4.1) 与 C1 的目标点复算，四个真值点的 $\phi$ 是 −.589、−.623、−.701、−.371，排序为 $d_3<d_2<d_1<d_4$。这与原表的排序 $d_1<d_4<d_2<d_3$ 不同。可能的原因：

1. EffTox 程序内部用的不是 (4.1) 的原始 $\phi$，而是另一种 0–100 尺度（例如把可取度映射到百分制、或换用欧氏距离比）；
2. 目标点/参数在模拟时与正文列出的略有不同；
3. 表格的 trade-off 列是“设计内部排序分”，不是 (4.1) 的数值。

教程不能从原表反推出程序内部的精确公式，因此**只使用 trade-off 列的定性排序与选中率**，不把 63/71/87/69 当作 (4.1) 的输出。`chapter-04.R` 明确打印了这一差异。

---

## 4.8 对目标等值线的敏感性

### 4.8.1 四族等值线

Table 4.3 给出四个目标等值线在情景 2 下的行为。按 (4.1) 的定义重排三对点后：

| 等值线 | $\pi_1^*$ | $\pi_2^*$ | $\pi_3^*$ | 形状 |
|---|---|---|---|---|
| $\mathcal C_1$ | (.40, 0) | (1, .75) | (.60, .30) | 最陡（校准后） |
| $\mathcal C_2$ | (.35, 0) | (1, .60) | (.60, .30) | 较缓 |
| $\mathcal C_3$ | (.30, 0) | (1, .50) | (.60, .40) | 更缓 |
| $\mathcal C_4$ | (.20, 0) | (1, .45) | (.45, .35) | 最缓 |

用二分法解 (4.1) 得到

$$
r_1=1.1087,\quad r_2=1.1891,\quad r_3=1.8993,\quad r_4=2.2450.
$$

$r$ 越大，曲线在目标点附近越“弯”，但对“从中间剂量往高剂量走”的回报越小——这正是“变缓”的数学表现。

### 4.8.2 Table 4.3：最高剂量选中率从 53% 掉到 9%

| 等值线 | 20 | 30 | 40 | 50 | None | 行和 |
|---|---:|---:|---:|---:|---:|---:|
| $\mathcal C_1$ | 4 | 22 | 21 | **53** | 0 | 100 |
| $\mathcal C_2$ | 5 | 34 | 28 | **33** | 0 | 100 |
| $\mathcal C_3$ | 4 | 36 | **39** | 20 | 0 | 99 |
| $\mathcal C_4$ | 6 | **47** | 38 | 9 | 0 | 99 |

（$\mathcal C_3$ 行和 99 是四舍五入；原表如此。）

原书结论：$\mathcal C_2$ 已经不够陡，把最高剂量选中率从 .53 降到 .33；$\mathcal C_3$、$\mathcal C_4$ 可视为病态，因为设计性质很差。问题不是“模型不会算”，而是这些等值线对递增到 $d_3$ 或 $d_4$ 没有提供足够大的回报，算法停在 $d_2$ 或 $d_3$。

### 4.8.3 为什么“陡”很重要

设想两个剂量：$d_2=(\pi_E=.45,\pi_T=.15)$，$d_3=(\pi_E=.55,\pi_T=.18)$。疗效提高 .10，毒性只增加 .03。医生多半愿意换。若等值线很缓，$\phi(d_3)-\phi(d_2)$ 可能很小，后验噪声足以让算法在两者间摇摆；若等值线足够陡，$d_3$ 的分数明显更高，算法会稳定递增。**等值线的陡度就是“用多少毒性换多少疗效”的汇率。** 汇率定得太低，高效剂量永远“不划算”。

### 4.8.4 校准方法

原书步骤 6 说：先在所有 $\pi_T$ 低、$\pi_E$ 随剂量大幅增加的情景中模拟；逐步调高三对目标点中的 $\pi_{1,E}^*$ 或降低 $\pi_{2,T}^*$，让曲线变陡；直到设计能可靠递增到高剂量。这不是“优化一个统计量”，而是**用运行特性反推临床汇率**。医生最初给的点只作为起点。

---

## 4.9 对先验 ESS 的敏感性

### 4.9.1 Table 4.4：三种 ESS 的选中率

| 情景 | ESS | 20 | 40 | 60 | 80 | None | 行和 |
|---|---|---:|---:|---:|---:|---:|---:|
| 1 | 10 | 1 | **69** | 30 | 0 | 1 | 101 |
| 1 | .9 | 3 | 20 | **50** | 14 | 13 | 100 |
| 1 | .3 | 5 | **37** | **37** | 2 | 19 | 100 |
| 2 | 10 | 0 | **46** | 50 | 4 | 0 | 100 |
| 2 | .9 | 4 | 22 | 21 | **53** | 0 | 100 |
| 2 | .3 | 8 | **43** | 32 | 15 | 3 | 101 |
| 3 | 10 | **99** | 0 | 0 | 0 | 1 | 100 |
| 3 | .9 | **83** | 8 | 0 | 0 | 9 | 100 |
| 3 | .3 | **88** | 2 | 0 | 0 | 10 | 100 |
| 4 | 10 | 15 | 1 | 0 | 0 | **84** | 100 |
| 4 | .9 | 5 | 0 | 0 | 0 | **95** | 100 |
| 4 | .3 | 6 | 0 | 0 | 0 | **94** | 100 |

（行和 101 是四舍五入；原表如此。）

读法：

- **ESS=10（先验太强）**：情景 1 有 69% 选次优 $d_2=40$（正确是 $d_3=60$）；情景 2 在 $d_2$ 与 $d_3$ 之间过度停留，正确 $d_4$ 只有 4%；情景 4 停止率只有 84%，不如 ESS=.9 的 95%，安全性受损。
- **ESS=.3（先验太弱）**：情景 1 在 $d_2$ 与 $d_3$ 各 37%，正确率没比 ESS=.9 高；情景 2 正确 $d_4$ 只有 15%，大量跑到 $d_2$；情景 4 停止率 94%，略低于 .9 的 95%。弱先验让早期决策噪声大。
- **ESS=.9（推荐）**：在四个情景中取得较平衡的正确率与停止率。

### 4.9.2 $\widetilde\sigma$ 的数值范围

原书报告：

| $\mathrm{ESS}_{\text{target}}$ | $\widetilde\sigma$ 范围 |
|---|---:|
| 10 | .65–.70 |
| .90 | 2.8–2.9 |
| .30 | 6.5–6.9 |

这些数值本身没有直观含义；它们只在“相互比较”时有意义，而且换一组先验均值就会变。原书用这组数说明一个反直觉点：**不能随意取一个很大的 $\widetilde\sigma$（如 10）**，因为那会比 $\widetilde\sigma=6$ 或 7 的设计更差。为什么？过弱的先验让后验在早期被数据噪声主导，剂量选择在相邻剂量间剧烈摇摆；这不是“更客观”，而是“更不稳定”。

### 4.9.3 “三只小熊”准则

原书把 ESS=.9 的先验称为“三只小熊”先验：

- 不像 ESS=10 那样**太大**（先验压过数据，错误信念难以纠正）；
- 不像 ESS=.3 那样**太小**（先验几乎不提供结构，早期决策噪声大）；
- “刚刚好”。

这不是说 .9 是普遍最优；它是**在 EffTox 的典型样本量（N=40–60）与典型剂量数（J=3–5）下**的经验推荐。换样本量、换剂量数、换临床情景，最优 ESS 可能不同；但“接近 1”的起点比“10”或“.3”都更稳。

---

## 4.10 三分结局

### 4.10.1 什么时候用三分结局

双变量二元结局允许 $(1,1)$（有疗效也有毒性）。但有些临床情景中，疗效与毒性**互斥**：患者要么在第 42 天存活且完全缓解（E），要么在第 42 天内死亡（T），要么存活但未缓解（N = neither）。典型例子是复发/难治急性白血病的补救化疗：疾病进展迅速，死亡与缓解在 42 天内基本穷尽。

此时

$$
Y=(Y_E,Y_T)\in\{(1,0),(0,0),(0,1)\},
$$

分别对应 E、N、T。可能概率对构成三角区域

$$
\{(\pi_E,\pi_T):\pi_E+\pi_T\le1\},\qquad \pi_N=1-\pi_E-\pi_T.
$$

注意：三角区域意味着 $\pi_E$ 与 $\pi_T$ 不能同时接近 1；这是与双变量二元模型的重要区别。若用双变量模型强行拟合三分数据，会把 $(1,1)$ 的概率浪费掉，模型与数据不匹配。

### 4.10.2 四参数续比（CR）模型

把三个事件按 $N<E<T$ 排序（剂量越高，结局在有序尺度上越高）。线性项

$$
\eta_k(x,\theta)=\beta_{k,0}+\beta_{k,1}x,\qquad k=E,T, \tag{4.10a}
$$

约束 $\beta_{T,1}>0$、$\beta_{E,1}>0$。三个结局概率为

$$
\begin{aligned}
\pi_T(x,\theta)&=\frac{e^{\eta_T(x,\theta)}}{1+e^{\eta_T(x,\theta)}},\\
\pi_E(x,\theta)&=\frac{e^{\eta_E(x,\theta)}}{(1+e^{\eta_T(x,\theta)})(1+e^{\eta_E(x,\theta)})},\\
\pi_N(x,\theta)&=\frac{1}{\{1+e^{\eta_T(x,\theta)}\}\{1+e^{\eta_E(x,\theta)}\}}.
\end{aligned} \tag{4.4}
$$

这里 $\eta_E$ 解释为“在未发生毒性的患者中，达到缓解的 log-odds”：

$$
\eta_E(x,\theta)=\operatorname{logit}\left\{
P(Y_E=1\mid Y_E=1\text{ or }Y_N=1,x,\theta)
\right\}. \tag{4.10b}
$$

原书 (4.3) 把 $\eta_T$ 写成 $\operatorname{logit}^{-1}\{\pi_T\}$、把 $\eta_E$ 写成 $\operatorname{logit}^{-1}\{P(\cdots)\}$，方向写反了：$\eta$ 是线性预测子，应该是 $\operatorname{logit}\{\pi\}$，不是 $\operatorname{logit}^{-1}\{\pi\}$。本讲按 (4.10b) 的正确方向讲解；否则 (4.4) 的 $e^{\eta_T}$ 无法与 $\beta_{T,0}+\beta_{T,1}x$ 连起来。

要求 $\beta_{T,1}>0$ 保证 $\pi_T$ 随剂量上升；$\pi_E$ 一般不必单调（因为条件概率与 $1-\pi_T$ 的乘积可能非单调）。

### 4.10.3 三参数比例优势（PO）模型

PO 模型对 $\pi_T$ 的形式与 CR 相同，但

$$
\operatorname{logit}^{-1}\{\pi_E(x,\theta)+\pi_T(x,\theta)\}
=\beta_{T,0}+\beta_E+\beta_{T,1}x, \tag{4.10c}
$$

并加约束 $\beta_E>0$ 以保证 $\pi_E>0$。参数向量为 $\theta=(\beta_{T,0},\beta_{T,1},\beta_E)$。

原书引用 Mandrekar 等（2007）说三参数 PO 不够、四参数 CR 更好；但 Thall 与 Cook（2004）的模拟情景 3 给出了反例：PO 反而优于 CR，因为 PO 更接近真实剂量–应答函数，CR 过参数化。**模型好坏取决于它是否接近真实生成机制，不是参数越多越好。**

### 4.10.4 Thall–Russell 设计：没有权衡的三分设计

Thall 与 Russell（1998）先提出一个不含疗效–毒性权衡的三分设计。最佳可接受剂量定义为使

$$
\Pr\{\pi_E(x,\theta)\ge\overline{\pi}_E\mid\mathcal D_n\}
$$

最大的剂量。六条实施规则：

1. 首个队列在最低剂量治疗。
2. 递增时不得跳过未经试用的剂量。
3. 疗效或毒性任一不可接受的剂量上，绝不治疗队列。
4. 若所有剂量都不可接受，停止试验且不选剂量。
5. 在当前可接受剂量中，下一队列在最佳可接受剂量治疗。
6. 试验结束时，选择最佳可接受剂量。

这套规则与 EffTox 的门控、递增、停止一致，但没有等值线排序；它只按“疗效达标后验概率”排序。Thall 与 Cook（2004）随后把权衡等值线引入三分结局，形成“三分 EffTox”。

### 4.10.5 三分 EffTox 的先验与软件

对 CR 模型，先验

$$
\beta_{k,r}\sim N(\widetilde\mu_{k,r},\widetilde\sigma_{k,r}^2),\qquad k=E,T,\ r=0,1,
$$

并令 $\widetilde\sigma_{k,0}=\widetilde\sigma_{k,1}=\widetilde\sigma_k$。超参数向量

$$
\widetilde\theta=(\widetilde\mu_{E,0},\widetilde\mu_{E,1},\widetilde\mu_{T,0},\widetilde\mu_{T,1},\widetilde\sigma_E,\widetilde\sigma_T)
$$

共 6 个，可用与双变量模型相同的算法计算。原书提到命令行程序 `EffToxTrinaryPriorSolver.txt` 与 EffTox v2.1 的“Trinary”结局类型；两个程序都可从 MD Anderson 网站免费下载。本机没有这些程序，教程不冒充其输出。

使用 CR 模型软件时有一个**必须检查**的约束：

$$
P(Y_E=1\mid Y_E=1\text{ or }Y_N=1,x,\theta)=\frac{\pi_E(x,\theta)}{1-\pi_T(x,\theta)} \tag{4.10d}
$$

应随剂量增大。设定模拟情景时，若指定的 $(\pi_E^{true},\pi_T^{true})$ 不满足这个约束，模拟可能显示“病态行为”。原书说得很直接：如果你不相信这个条件概率随剂量增加，就不该用这个 CR 模型/软件，应换模型。

`chapter-04.R` 对 Table 4.5 的四个情景反解 $\eta_T,\eta_E$，确认条件概率都随剂量增大（情景 4 的第 3 剂量达到 1.0 边界，$\eta_E=+\infty$；实际建模时应避免把真值设在边界）。

### 4.10.6 MSC 治疗 ARDS 的案例

原书用同种异体人骨髓间充质干细胞（MSC）治疗急性呼吸窘迫综合征（ARDS）的试验说明三分 EffTox：

- MSC 剂量：$10^6$、$5\times10^6$、$10^7$ 个细胞/kg，每周静脉输注一次，共四周；标准化 $x=1,2,3$。
- 疗效 E：首次输注后 30 天存活，且无 3/4 级（重度）输注毒性。
- 毒性 T：首次输注后 30 天内死亡，或重度输注毒性。
- N：首次输注后 30 天存活，但伴重度输注毒性。
- ARDS 进展迅速，标准治疗（主要靠类固醇）历史 30 天死亡率 64%。
- $\overline{\pi}_T=.50$，$\underline{\pi}_E=.25$。
- 专家均值：$\mu_T=(.10,.15,.20)$，$\mu_E=(.20,.25,.30)$；先验 ESS=1。
- 目标等值线三对点：$(.50,0),(.53,.25),(.39,.61)$（原书值；见下面的问题）。
- 最大 60 例，队列 3，从最低剂量开始。

**定义上的重叠问题**：按原文，T 包括“死亡或重度输注毒性”，N 又是“存活但伴重度输注毒性”。这样 N 是 T 的子集，E、N、T 不互斥，违反三分结局的前提。要让三分模型成立，必须把 T 解释为“死亡”（N 为“存活但伴重度毒性”），或把 N 定义为“存活且无重度毒性但未达疗效标准”（但本案例 E 已经是“存活且无重度毒性”，N 就只剩“存活但伴重度毒性”，仍与 T 重叠）。本讲在讲解模型时按**E、N、T 互斥**的数学前提；对原文定义照录并标注矛盾（问题记录）。实际设计时必须先和医生把三个结局改成真正互斥。

**目标点的问题**：三对 $(.50,0),(.53,.25),(.39,.61)$ 无法直接代入 (4.1)：按定义需要 $\pi_2^*=(1,\pi_{2,T}^*)$，但没有一对的 $\pi_E=1$；第三对 $\pi_E+\pi_T=1.00$，落在三角边界（N=0）；且原书 Figure 4.3 上标记的三个点约为 $(.25,0)$、$(.35,.20)$、$(.54,.45)$，与正文数值也不一致。教程因此**不声称精确复现 Figure 4.3**，只把它当“三分结局的等值线在三角可行域内弯曲”的定性示意。实际使用时应按 (4.1) 的定义重新提炼 $\pi_1^*,\pi_2^*,\pi_3^*$ 并检查三角约束。

### 4.10.7 Table 4.5：MSC/ARDS 的运行特性

| 剂量 (cells/kg/week) | $10^6$ | $5\times10^6$ | $10^7$ | None |
|---|---:|---:|---:|---:|
| **情景 1** | | | | |
| 真值 $(\pi_T,\pi_E)$ | (.30, .40) | (.50, .30) | (.70, .20) | — |
| Trade-off | .70 | .54 | .38 | — |
| 选中率 % | **88** | 2 | 0 | 1 |
| 治疗例数 | 47.2 | 6.3 | 1.4 | — |
| **情景 2** | | | | |
| 真值 $(\pi_T,\pi_E)$ | (.10, .20) | (.15, .50) | (.40, .40) | — |
| Trade-off | .66 | **1.04** | .70 | — |
| 选中率 % | 0 | **76** | 21 | 3 |
| 治疗例数 | 4.2 | 34.1 | 20.2 | — |
| **情景 3** | | | | |
| 真值 $(\pi_T,\pi_E)$ | (.10, .10) | (.15, .45) | (.20, .75) | — |
| Trade-off | .56 | .96 | **1.50** | — |
| 选中率 % | 0 | 18 | **81** | 1 |
| 治疗例数 | 3.0 | 10.0 | 46.5 | — |
| **情景 4** | | | | |
| 真值 $(\pi_T,\pi_E)$ | (.70, .10) | (.75, .15) | (.80, .20) | — |
| Trade-off | .33 | .34 | .35 | — |
| 选中率 % | 1 | 2 | 0 | **97** |
| 治疗例数 | 11.4 | 3.4 | 0.5 | — |

**读法**：

- 情景 1：目标 $d_1$，选中 88%，治疗 47.2 例；剂量越高毒性越大、疗效反而下降，设计迅速退回最低剂量。
- 情景 2：目标 $d_2$，选中 76%；$d_3$ 的 trade-off .70 低于 $d_2$ 的 1.04，因为毒性 .40 已太高。
- 情景 3：目标 $d_3$，选中 81%；这是一个“高剂量疗效显著、毒性仍可接受”的情景。
- 情景 4：所有剂量毒性都很高（.70–.80），97% 停止且不选剂量；设计的安全门控有效。

**Table 4.5 的行和问题**：情景 1 的选中率印为 $88+2+0+1=91$，缺 9 个百分点；其余情景行和为 100。原表如此，教程照录并标疑点（问题记录）。不要为了“凑 100”擅自改数。

---

## 4.11 事件时间结局

### 4.11.1 为什么二元结局不够

EffTox 把疗效与毒性当作双变量二元结局，实施简单，但有两个局限：

1. **丢掉时间信息**：同样是有毒性，第 1 天发生与第 40 天发生，对患者生活质量与后续治疗的含义完全不同；同样是有疗效，第 10 天缓解与第 42 天缓解也不同。
2. **迟发结局的操作困难**：二元设计要求前一队列的结局“完全观察到”才能给下一队列做决策。若入组快、评价窗口长，试验要么暂停入组等待，要么只统计已完全评估的患者（浪费信息）。这就是第 5 章的“迟发性结局”问题。

TTE EffTox（Yuan 与 Yin，2009）把毒性时间与疗效时间建模为事件时间。已治疗但事件尚未观察到的患者，其时间在当前决策时刻按右删失处理。

### 4.11.2 毒性：Weibull 比例风险

设 $x$ 是标准化后均值 0、方差 1 的剂量。毒性时间风险

$$
h_T(t_T\mid x,\beta_T)=h_{0T}(t_T)\exp(\beta_T x). \tag{4.11a}
$$

基线风险取 Weibull，生存函数

$$
S_T(t_T\mid x,\theta_T)=\exp\{-\lambda_T t_T^{\alpha_T}\exp(\beta_T x)\}, \tag{4.5}
$$

其中 $\lambda_T$ 是尺度参数，$\alpha_T$ 是形状参数，$\theta_T=(\beta_T,\lambda_T,\alpha_T)$。$\alpha_T<1$ 表示风险随时间下降（早期事件多、后期平缓）；$\alpha_T>1$ 表示风险随时间上升；$\alpha_T=1$ 是指数分布（恒定风险）。

### 4.11.3 疗效：混合治愈率模型

疗效与毒性不同：一部分患者可能永远不会响应。把目标人群分成两个亚群：

- **易感**（susceptible）：可能响应，比例为 $\omega$；
- **非易感**（non-susceptible）：永远不会响应，比例为 $1-\omega$。

易感者的疗效时间生存函数取 Weibull：

$$
S_E(t_E\mid x,\theta_E)=\exp\{-\lambda_E t_E^{\alpha_E}\exp(\beta_E x)\}. \tag{4.7}
$$

总体（非正常）生存函数为

$$
S_E^*(t_E\mid x,\theta_E)=1-\omega+\omega S_E(t_E\mid x,\theta_E). \tag{4.6}
$$

因为

$$
\lim_{t_E\to\infty}S_E^*(t_E\mid x,\theta_E)=1-\omega>0,
$$

它不是正常的生存分布：概率质量 $\omega$ 分布在正实数轴上（易感者），质量 $1-\omega$ 落在 $+\infty$（非易感者）。这正是“治愈率模型”的名字来源。

### 4.11.4 Clayton copula 与似然

给定边际 $S_T$ 与 $S_E$，用 Clayton copula 描述 $(t_T,t_E)$ 的联合生存：

$$
S(t_T,t_E\mid x,\theta)=
\left\{S_T(t_T\mid x,\theta_T)^{-1/\phi}
+S_E(t_E\mid x,\theta_E)^{-1/\phi}-1\right\}^{-\phi}. \tag{4.8}
$$

$\phi>0$ 刻画关联；Kendall 的 $\tau=1/(2\phi+1)$。$\phi\to0$ 时相关趋近 1，$\phi\to\infty$ 时趋近 0；$\phi$ 小 = 相关高。

参数向量

$$
\theta=(\beta_T,\alpha_T,\lambda_T,\beta_E,\alpha_E,\lambda_E,\omega,\phi).
$$

原书在参数向量里把易感概率写成 $\pi$，正文又用 $\omega$；本讲统一用 $\omega$，避免与疗效概率 $\pi_E$ 混淆。

第 $i$ 名患者的数据为

$$
\mathcal D_{[i]}=(Y_{i,T},Y_{i,E},\epsilon_{i,T},\epsilon_{i,E},x_{[i]}),
$$

其中 $Y_k$ 是观测到的事件时间或右删失时间，$\epsilon_k$ 是“事件未被右删失”的示性变量。似然为

$$
\mathcal L_{[i]}(\mathcal D_{[i]}\mid\theta)
=L_1^{\epsilon_T\epsilon_E}
L_2^{\epsilon_T(1-\epsilon_E)}
L_3^{(1-\epsilon_T)\epsilon_E}
L_4^{(1-\epsilon_T)(1-\epsilon_E)}, \tag{4.11b}
$$

其中

$$
\begin{aligned}
L_1&=\omega\frac{\partial^2 S(Y_T,Y_E\mid x)}{\partial Y_T\partial Y_E},\\
L_2&=-(1-\omega)\frac{\partial S_T(Y_T\mid x)}{\partial Y_T}
-\omega\frac{\partial S(Y_T,Y_E\mid x)}{\partial Y_T},\\
L_3&=-\omega\frac{\partial S(Y_T,Y_E\mid x)}{\partial Y_E},\\
L_4&=(1-\omega)S_T(Y_T\mid x)+\omega S(Y_T,Y_E\mid x).
\end{aligned} \tag{4.11c}
$$

四种情形对应：

1. 毒性与疗效都观察到：$L_1$；
2. 毒性观察到、疗效删失：$L_2$；
3. 毒性删失、疗效观察到：$L_3$；
4. 两者都删失：$L_4$。

疗效删失有两种可能：患者非易感（永远不响应），或易感但事件尚未发生。因此 $L_2$ 与 $L_4$ 各由两部分组成：非易感部分 + 易感但删失部分。这是混合治愈率模型似然的核心。

先验：$\lambda_k,\alpha_k,\beta_k$ 独立 gamma 先验；$\phi$ 与 $\omega$ 用均匀先验。后验全条件没有闭式，原书用 Gibbs 抽样 + 自适应拒绝 Metropolis 抽样（ARMS；Gilks、Best、Tan，1995）。本机没有 `rjags`/`rstan`，教程不实现完整 MCMC，只用数值积分演示 AUSC。

### 4.11.5 AUSC 比值：同时看“发生率”和“快慢”

二元 EffTox 的权衡在 TTE 情形不适用，因为 $Y_T,Y_E$ 现在是时间。理想剂量应是：

- 疗效出现得快（至疗效生存曲线急剧下降）；
- 毒性出现得慢（至毒性生存曲线缓慢衰减）；
- 随访期末的疗效概率高、毒性概率低。

原书用**生存曲线下面积（AUSC）之比**概括这些目标。设 $A_T$ 与 $A_E$ 分别是毒性、疗效在随访期 $[0,\tau]$ 内的 AUSC：

$$
A_T=\int_0^\tau S_T(t\mid x,\theta_T)\,dt,\qquad
A_E=\int_0^\tau S_E^*(t\mid x,\theta_E)\,dt.
$$

比值为

$$
\frac{A_T}{A_E}=
\frac{
\alpha_T^{-1}\{\lambda_T e^{\beta_T x}\}^{-1/\alpha_T}
\Gamma(\alpha_T^{-1},\lambda_T e^{\beta_T x}\tau^{\alpha_T})
}{
(1-\omega)\tau+\omega\alpha_E^{-1}\{\lambda_E e^{\beta_E x}\}^{-1/\alpha_E}
\Gamma(\alpha_E^{-1},\lambda_E e^{\beta_E x}\tau^{\alpha_E})
}. \tag{4.9}
$$

其中 $\Gamma(a,b)=\int_0^b e^{-z}z^{a-1}dz$。注意：这是**下不完全 gamma 函数**；标准记号常用 $\gamma(a,b)$ 表示下不完全、$\Gamma(a,b)$ 表示上不完全。原书用 $\Gamma$ 但定义成下不完全积分；按它的定义，(4.9) 是对的。引用时要说清口径。

为什么比值越高越可取？

- 毒性发生越慢 → $S_T$ 越大 → $A_T$ 越大 → 比值越大；
- 疗效发生越快 → $S_E^*$ 越小 → $A_E$ 越小 → 比值越大。

所以“毒性晚、疗效快”给出高比值。若 $\omega=1$ 且 $\tau\to\infty$，$A_T/A_E$ 可解释为毒性与疗效的平均生存时间之比；原书这里印“$\pi=1$”，应是 $\omega=1$。

### 4.11.6 Figure 4.4 与 Figure 4.5：为什么 AUSC 能区分“概率相同但快慢不同”

Figure 4.4 画出两条生存曲线：上面的曲线是至毒性时间，下面的曲线是至疗效时间；$A_T$ 是毒性曲线下的面积，$A_E$ 是疗效曲线下的面积。两条曲线都从 1 开始，分别在随访期末降到某个值。

Figure 4.5 用三个面板说明 AUSC 的独特价值：

- **(a)** 高剂量毒性概率更高、发生更早：高剂量生存曲线始终在低剂量之下。无论看 $\pi_T(\tau)$ 还是 $A_T$，都会选低剂量。
- **(b)** 两个剂量在 $\tau$ 处的毒性概率相同，但高剂量下降更快（更早发生毒性）。只看 $\pi_T(\tau)$ 会认为两者相同；$A_T$ 能区分：高剂量面积更小，因此 $A_T/A_E$ 更低，低剂量更可取。
- **(c)** 两条曲线相交：高剂量更早发生毒性，但总体概率反而更低。这在实践中少见；AUSC 仍能给出综合排序。

同样的逻辑适用于疗效：两个剂量在随访期末应答率相同，AUSC 会偏向“更早应答”的剂量。脐血移植中，植入概率与平均植入时间都重要（Thall、Wooten、Shpall，2006），就是一个例子。

### 交互演示：图 4.4　AUSC 比值与“同终点、不同快慢”

```html
<div class="viz" data-viz id="viz-04-ausc">
  <div class="viz-head">
    <p class="viz-title">图 4.4（教程重画原书 Figure 4.4–4.5）　AUSC：毒性曲线越高越好，疗效曲线越低越好</p>
    <p class="viz-sub">实线为毒性生存曲线（低/高剂量），虚线为疗效生存曲线。拖动形状参数、风险比或随访期，观察 $\pi_T(\tau)$、$A_T$、$A_T/A_E$。曲线与积分由浏览器实时计算；这是教学示例，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="tau-04">随访期 $\tau$：<output id="tau-04-out">3.0</output></label>
        <input type="range" id="tau-04" min="1.5" max="6" step="0.1" value="3">
      </div>
      <div class="ctl">
        <label for="ah-04">高剂量毒性形状 $\alpha_{T,high}$：<output id="ah-04-out">0.70</output></label>
        <input type="range" id="ah-04" min="0.4" max="2.5" step="0.05" value="0.7">
      </div>
      <div class="ctl">
        <label for="hr-04">高/低剂量风险比：<output id="hr-04-out">2.50</output></label>
        <input type="range" id="hr-04" min="0.5" max="4" step="0.1" value="2.5">
      </div>
      <div class="ctl" style="min-width:220px">
        <label><input type="checkbox" id="match-04" checked> 在 $\tau$ 处令两剂量毒性概率相同</label>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="fig-04-ausc" class="chart-scroll"></div>
    <div class="viz-readout prose" id="ro-04-ausc"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>毒性：低剂量</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>毒性：高剂量</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>疗效（两剂量相同，虚线）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-04-ausc");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var tau = document.getElementById("tau-04");
    var ah = document.getElementById("ah-04");
    var hr = document.getElementById("hr-04");
    var match = document.getElementById("match-04");
    var out = document.getElementById("ro-04-ausc");

    function weib(t, lambda, alpha) { return Math.exp(-lambda * Math.pow(t, alpha)); }
    function integrate(fn, a, b, n) {
      n = n || 240;
      var h = (b - a) / n, s = fn(a) + fn(b);
      for (var i = 1; i < n; i++) s += fn(a + i * h) * (i % 2 ? 4 : 2);
      return s * h / 3;
    }

    function draw() {
      var T = +tau.value, aHigh = +ah.value, ratio = +hr.value;
      document.getElementById("tau-04-out").textContent = T.toFixed(1);
      document.getElementById("ah-04-out").textContent = aHigh.toFixed(2);
      document.getElementById("hr-04-out").textContent = ratio.toFixed(1);

      var aLow = 1.5;
      var target = 0.60;   // S(tau)=.60，故 pi_T(tau)=.40
      var lambdaLow = -Math.log(target) / Math.pow(T, aLow);
      var lambdaHigh = match.checked
        ? -Math.log(target) / Math.pow(T, aHigh)
        : lambdaLow * ratio;

      // 疗效：易感者 Weibull + 治愈比例
      var omega = 0.60;
      var aE = 1.2;
      var lambdaE = -Math.log(0.55) / Math.pow(T, aE);
      var betaE = 0.0;   // 为聚焦毒性，令两剂量疗效相同
      function SE(t, high) {
        var doseFactor = high ? Math.exp(betaE) : 1;
        return 1 - omega + omega * Math.exp(-lambdaE * doseFactor * Math.pow(t, aE));
      }

      var chart = new Chart(host, {
        height: 330,
        xDomain: [0, T], yDomain: [0, 1],
        xTicks: 6, yTicks: 5,
        xLabel: "时间（月）", yLabel: "生存概率",
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(1); }
      }).setScales([0, T], [0, 1]).axes();

      var ptsTL = [], ptsTH = [], ptsEL = [], ptsEH = [];
      for (var i = 0; i <= 120; i++) {
        var t = T * i / 120;
        ptsTL.push([t, weib(t, lambdaLow, aLow)]);
        ptsTH.push([t, weib(t, lambdaHigh, aHigh)]);
        ptsEL.push([t, SE(t, false)]);
        ptsEH.push([t, SE(t, true)]);
      }
      chart.line(ptsTL, { color: "var(--series-1)", width: 2.3 });
      chart.line(ptsTH, { color: "var(--series-2)", width: 2.3 });
      chart.line(ptsEL, { color: "var(--series-3)", width: 2, dash: "7 5" });
      // 两剂量疗效相同时，虚线重合，只画一条
      // chart.line(ptsEH, { color: "var(--series-4)", width: 2, dash: "7 5" });
      chart.vline(T, { color: "var(--line-strong)", dash: "4 4" });
      chart.text(chart.x(T) - 6, chart.m.top + 14, "τ", { anchor: "end", size: 12, weight: 600 });

      var ATlow = integrate(function (t) { return weib(t, lambdaLow, aLow); }, 0, T);
      var AThigh = integrate(function (t) { return weib(t, lambdaHigh, aHigh); }, 0, T);
      var AElow = integrate(function (t) { return SE(t, false); }, 0, T);
      var AEhigh = integrate(function (t) { return SE(t, true); }, 0, T);
      var piTlow = 1 - weib(T, lambdaLow, aLow);
      var piThigh = 1 - weib(T, lambdaHigh, aHigh);
      var rLow = ATlow / AElow, rHigh = AThigh / AEhigh;
      var better = rLow > rHigh ? "低剂量" : rHigh > rLow ? "高剂量" : "两者相同";
      out.innerHTML =
        "<strong>τ=" + T.toFixed(1) + "：</strong>" +
        "低剂量 πT(τ)=" + piTlow.toFixed(3) + "，AT=" + ATlow.toFixed(3) + "，AT/AE=" + rLow.toFixed(3) + "；" +
        "高剂量 πT(τ)=" + piThigh.toFixed(3) + "，AT=" + AThigh.toFixed(3) + "，AT/AE=" + rHigh.toFixed(3) + "。<br>" +
        "按 AUSC 比值，更可取的是<strong>" + better + "</strong>。" +
        (Math.abs(piTlow - piThigh) < 0.01
          ? " 注意：两个剂量的 πT(τ) 几乎相同，但 AT 不同——这正是二元结局看不见、AUSC 能看见的“快慢”信息。"
          : "") +
        "<br><span class='muted'>AT 是毒性生存曲线下面积；AE 是疗效（含非易感者平台）生存曲线下面积。比值越高 = 毒性越晚/疗效越快。</span>";
    }
    [tau, ah, hr, match].forEach(function (z) { z.addEventListener("input", draw); });
    draw();
  }
  (function () { (window.__viz = window.__viz || []).push(init); })();
})();
</script>
```

**怎么读这张图**：勾选“在 τ 处令两剂量毒性概率相同”时，两条实线在 $t=\tau$ 处交于同一点；把 $\alpha_{T,\text{high}}$ 从 1.5 拖到 0.7，高剂量曲线在早期下降更快、后期更平，$A_T$ 变小，$A_T/A_E$ 也变小——虽然 $\pi_T(\tau)$ 没变。取消勾选、把风险比调到 2.5，高剂量曲线整体更低，$A_T$ 更小，结论仍是低剂量更可取。把风险比调到 0.8、形状调到 2.5，可出现两条曲线相交（Figure 4.5(c) 的情形）；此时只看终点概率会误判，AUSC 给出综合排序。

### 4.11.7 TTE 设计的启动规则

研究开始时信息极少，不能一上来就用 AUSC 模型做决策。TTE EffTox 先按 3 人队列进行启动阶段，当前患者完全评估前不分配新患者；首队列在最低剂量 $x_1$。给定当前剂量 $j$：

1. 若有 2 例毒性：切换到 AUSC 剂量探索，从 $j-1$ 开始；若 $j$ 已是最低剂量，终止试验。
2. 若有 1 例毒性：切换到 AUSC，从 $j$ 开始。
3. 若无毒性：下一队列递增到 $j+1$；若 $j$ 已是最高剂量，从 $j$ 开始切换到 AUSC。

启动阶段会延长试验时间，但它避免在毒性过大的剂量上治疗患者。随着数据积累，AUSC 算法无缝接管。

### 4.11.8 AUSC 主算法

设 $x_h$ 是迄今试过的最高剂量，已治疗 $n$ 例。设 $p_T^\dagger$ 是递增概率界值（如 .85 或 .90）。

1. 若

$$
\Pr\{\pi_T(x_h)<\overline{\pi}_T\mid\mathcal D_n,\theta\}>p_T^\dagger \tag{4.10}
$$

则递增到 $h+1$；若 $h=J$，下一队列仍在 $x_J$。

2. 若不满足 (4.10)，确定满足两条传统可接受性规则的剂量集合

$$
\mathcal A_n=\{x_j:\Pr\{\pi_T(x_j)<\overline{\pi}_T\mid\mathcal D_n\}>p_T,\
\Pr\{\pi_E(x_j)>\underline{\pi}_E\mid\mathcal D_n\}>p_E\}. \tag{4.11}
$$

   (i) 若 $\mathcal A_n$ 为空，终止试验，不选剂量。
   (ii) 否则，在 $\mathcal A_n$ 中选使 $A_T/A_E$ 最大的剂量治疗下一队列。

3. 达到最大样本量后，推荐 $\mathcal D_N$ 中使 $A_T/A_E$ 最大的剂量。

$p_T^\dagger,p_T,p_E$ 由初步模拟确定，使设计有良好运行特性。

### 4.11.9 前列腺癌案例

原书用一项新型有丝分裂抑制剂治疗前列腺癌的 Ⅰ–Ⅱ 期试验说明 TTE EffTox：

- 五个剂量：0.1、0.3、0.5、0.7、0.9 g/m²。
- 最大 48 例，队列 3。
- $\overline{\pi}_T=.30$，$\underline{\pi}_E=.40$。
- 可接受性界值 $p_T=.30$，$p_E=.25$；递增界值 $p_T^\dagger=.80$。
- 每例随访 3 个月；入组速度每月 3 例。

### 4.11.10 Table 4.6：三种疗效风险形状下的运行特性

原表纵轴按情景分组，每组五行：真值 $(\pi_T,\pi_E)$（在 $\tau$ 处）、$A_T/A_E$，然后疗效真实风险**递减 / 恒定 / 递增**三种形状下的“选中率（治疗例数）”。目标剂量列加粗。

| 剂量 (g/m²) | 0.1 | 0.3 | 0.5 | 0.7 | 0.9 |
|---|---:|---:|---:|---:|---:|
| **情景 1** | | | | | |
| $(\pi_T,\pi_E)$ | (.05, .22) | (.11, .41) | (.23, .65) | (.44, .82) | (.72, .85) |
| $A_T/A_E$ | 1.11 | 1.24 | 1.54 | 2.06 | 2.44 |
| $\downarrow\lambda_E$ | 0.4 (3.7) | 13.0 (9.2) | **74.4 (22.4)** | 4.2 (9.8) | 0.0 (1.0) |
| 恒定 $\lambda_E$ | 0.0 (3.7) | 8.8 (8.9) | **67.6 (22.4)** | 16.0 (9.8) | 1.2 (0.9) |
| $\uparrow\lambda_E$ | 0.0 (3.8) | 7.2 (9.0) | **67.0 (21.5)** | 17.6 (10.0) | 0.8 (1.0) |
| **情景 2** | | | | | |
| $(\pi_T,\pi_E)$ | (.11, .41) | (.24, .53) | (.45, .65) | (.74, .75) | (.95, .82) |
| $A_T/A_E$ | 1.24 | 1.31 | 1.34 | 1.26 | 1.02 |
| $\downarrow\lambda_E$ | 10.4 (9.4) | **70.6 (25.1)** | 10.6 (9.9) | 0.2 (0.7) | 0.0 (0.0) |
| 恒定 $\lambda_E$ | 11.6 (9.6) | **71.6 (25.3)** | 8.2 (9.6) | 0.0 (0.7) | 0.0 (0.0) |
| $\uparrow\lambda_E$ | 9.8 (9.1) | **68.4 (25.0)** | 10.4 (9.5) | 0.2 (0.6) | 0.0 (0.0) |
| **情景 3** | | | | | |
| $(\pi_T,\pi_E)$ | (.07, .15) | (.08, .35) | (.10, .65) | (.12, .83) | (.15, .85) |
| $A_T/A_E$ | 1.06 | 1.20 | 1.64 | 2.78 | 4.36 |
| $\downarrow\lambda_E$ | 0.0 (3.6) | 0.2 (4.9) | 0.4 (6.9) | 2.6 (7.1) | **92.2 (23.8)** |
| 恒定 $\lambda_E$ | 0.0 (3.7) | 0.2 (5.0) | 0.4 (7.1) | 2.6 (6.9) | **88.8 (22.3)** |
| $\uparrow\lambda_E$ | 0.0 (3.6) | 0.2 (4.9) | 0.4 (6.9) | 2.4 (7.1) | **89.0 (22.6)** |

**读法**：

- 情景 1：目标 $d_3=0.5$，选中率约 67–74%，治疗约 22 例；原始 $A_T/A_E$ 最大是 $d_5=2.44$，但它的毒性 .72 超过 .30，被门控排除。**AUSC 排序必须在可接受集 $\mathcal A_n$ 内做**，不是全局取最大。
- 情景 2：目标 $d_2=0.3$，选中率约 68–72%，治疗约 25 例；$d_3$ 的 $A_T/A_E=1.34$ 略高于 $d_2$ 的 1.31，但 $d_3$ 毒性 .45 超过 .30，也被排除。这是“原始比值最大 ≠ 目标剂量”的另一个例子。
- 情景 3：目标 $d_5=0.9$，选中率约 89–92%，治疗约 23 例；$A_T/A_E$ 随剂量单调上升，$d_5$ 最高，门控也通过。
- 三种疗效风险形状（$\lambda_E$ 递减/恒定/递增）下，选中率相差不大（最多几个百分点），说明 TTE 设计对疗效风险的形状较稳健。

**行和**：Table 4.6 没有 None 列；各行选中率之和为 92、91.8、95.4、92 等，未列出的百分比为提前停止/未选剂量。原书用“选中率（治疗例数）”表达，不是完整的决策分布。

### 4.11.11 Figure 4.6：一次试验的剂量分配

原书 Figure 4.6 画了 16 个队列的剂量分配时间线。教程不复制图，重画为下面的可逐步查看的示意图。数据是**按正文叙述重构的教学示意**；事件时点为近似，不是原书受试者级数据（原书没有公开受试者级数据）。

```html
<div class="viz" data-viz id="viz-04-timeline">
  <div class="viz-head">
    <p class="viz-title">图 4.5（教程重画原书 Figure 4.6）　TTE EffTox 试验的剂量分配</p>
    <p class="viz-sub">数字是 3 人队列的入组顺序；横线是 3 个月随访；圆圈=疗效，叉号=毒性。逐步查看启动阶段、AUSC 切换、剂量 4 的过度毒性与最终回到剂量 3。事件时点为按正文重构的近似值，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:240px">
        <label>显示到第 <output id="step-04-out">16</output> 个队列</label>
        <input type="range" id="step-04" min="1" max="16" step="1" value="16">
      </div>
      <div class="ctl" style="min-width:200px">
        <button type="button" class="btn" id="play-04">重放</button>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="fig-04-timeline" class="chart-scroll"></div>
    <div class="viz-readout prose" id="ro-04-timeline"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>3 个月随访线</span>
      <span class="item"><span class="swatch" style="background:var(--series-2);border-radius:50%"></span>疗效</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>毒性（×）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-04-timeline");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var step = document.getElementById("step-04");
    var play = document.getElementById("play-04");
    var out = document.getElementById("ro-04-timeline");
    // 按正文重构：dose, start month, tox times, eff times
    var cohorts = [
      { n: 1,  dose: 1, start: 0.0,  tox: [],          eff: [] },
      { n: 2,  dose: 2, start: 3.0,  tox: [],          eff: [] },
      { n: 3,  dose: 3, start: 6.0,  tox: [0.6, 1.4],  eff: [0.5, 2.4] },
      { n: 4,  dose: 2, start: 9.0,  tox: [],          eff: [0.8] },
      { n: 5,  dose: 2, start: 10.5, tox: [],          eff: [0.7] },
      { n: 6,  dose: 3, start: 11.5, tox: [0.4],       eff: [0.9, 2.2] },
      { n: 7,  dose: 3, start: 13.0, tox: [1.1],       eff: [0.5, 2.0] },
      { n: 8,  dose: 3, start: 14.0, tox: [0.8],       eff: [0.6] },
      { n: 9,  dose: 3, start: 15.0, tox: [1.6],       eff: [0.4, 1.8] },
      { n: 10, dose: 3, start: 16.0, tox: [0.5],       eff: [0.9] },
      { n: 11, dose: 4, start: 17.5, tox: [0.4, 1.0],  eff: [0.7] },
      { n: 12, dose: 4, start: 18.0, tox: [0.5, 1.2],  eff: [0.8] },
      { n: 13, dose: 3, start: 19.5, tox: [0.9],       eff: [0.7, 1.9] },
      { n: 14, dose: 3, start: 20.5, tox: [1.2],       eff: [0.6] },
      { n: 15, dose: 3, start: 21.5, tox: [0.8],       eff: [0.5, 1.7] },
      { n: 16, dose: 3, start: 22.5, tox: [],          eff: [0.9, 2.1] }
    ];
    var narrative = {
      1: "启动阶段：队列 1 在剂量 1，完成 3 个月随访。",
      2: "队列 2 在剂量 2，未见事件，准备继续递增。",
      3: "队列 3 在剂量 3；出现 2 例毒性与 2 例疗效，触发切换到 AUSC 算法，并退回剂量 2。",
      4: "AUSC 阶段：队列 4 在剂量 2。",
      5: "队列 5 在剂量 2；观察到疗效后准备递增。",
      6: "队列 6 升到剂量 3，此后大部分患者在剂量 3 治疗。",
      7: "队列 7 在剂量 3。",
      8: "队列 8 在剂量 3。",
      9: "队列 9 在剂量 3。",
      10: "队列 10 在剂量 3。",
      11: "队列 11 在剂量 4；出现多例毒性，提示剂量 4 过毒。",
      12: "队列 12 在剂量 4；仍见毒性。",
      13: "设计退回剂量 3，队列 13 在剂量 3。",
      14: "队列 14 在剂量 3。",
      15: "队列 15 在剂量 3。",
      16: "队列 16 在剂量 3；试验结束，结论为剂量 3 最理想。"
    };

    function draw() {
      var k = +step.value;
      document.getElementById("step-04-out").textContent = k;
      var chart = new Chart(host, {
        height: 360,
        xDomain: [-1, 26], yDomain: [0.5, 5.5],
        xTicks: 7, yTicks: 4,
        xLabel: "时间（月）", yLabel: "剂量水平",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(0); }
      }).setScales([0, 26], [1, 5]).axes();
      // 启动/AUSC 分隔线
      chart.vline(9, { color: "var(--line-strong)", dash: "5 4", label: "启动阶段 | AUSC" });
      var lastLabelX = {};
      for (var i = 0; i < k; i++) {
        var c = cohorts[i];
        chart.line([[c.start, c.dose], [c.start + 3, c.dose]],
                   { color: "var(--series-1)", width: 2.2 });
        var lx = c.start + 0.42;
        if (lastLabelX[c.dose] !== undefined && lx - lastLabelX[c.dose] < 1.0) {
          lx = lastLabelX[c.dose] + 1.0;
        }
        lastLabelX[c.dose] = lx;
        chart.text(chart.x(lx), chart.y(c.dose) + 16,
                   String(c.n), { size: 11, weight: 600, color: "var(--ink)" });
        c.eff.forEach(function (t) {
          chart.dots([[c.start + t, c.dose]], { color: "var(--series-2)", r: 3.2 });
        });
        c.tox.forEach(function (t) {
          chart.text(chart.x(c.start + t), chart.y(c.dose) - 10, "×",
                     { anchor: "middle", size: 15, weight: 700, color: "var(--series-3)" });
        });
      }
      out.innerHTML = "<strong>队列 " + k + "：</strong>" + (narrative[k] || "") +
        "<br><span class='muted'>横线长度固定为 3 个月随访；纵轴是剂量水平 1–5。数字与事件位置为教学重构，非原书受试者级数据。</span>";
    }
    step.addEventListener("input", draw);
    play.addEventListener("click", function () {
      step.value = 1; draw();
      var timer = setInterval(function () {
        step.value = Math.min(16, +step.value + 1);
        draw();
        if (+step.value >= 16) clearInterval(timer);
      }, 700);
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**怎么读这张图**：把滑块拖到 3，看到启动阶段：队列 1、2 在低剂量无事件，队列 3 升到剂量 3 后出现两例毒性与两例疗效，触发切换并退回剂量 2。拖到 11–12，看到剂量 4 的毒性过多；拖到 13–16，设计回到剂量 3 并稳定。**TTE 设计的“剂量分配”不是一条单调递增线，而是“启动规则 + AUSC 排序 + 门控”三者交互的结果。**

---

## 4.12 把本章压成一条决策链

$$
\boxed{
\begin{aligned}
&\text{专家定结局、界值、目标点}\\
&\to \text{ESS 校准先验}\\
&\to \text{每个队列：算后验}\\
&\to \text{两条门控筛出 }\mathcal A_n\\
&\to \text{在 }\mathcal A_n\text{ 内用等值线/AUSC 排序}\\
&\to \text{选最优剂量或停止}
\end{aligned}}
$$

这条链在双变量二元、三分、TTE 三种结局下都成立，只是“模型”和“排序分数”不同：

| 结局类型 | 模型 | 排序分数 | 案例 |
|---|---|---|---|
| 双变量二元 | logit 边际 + FGM copula | $\phi(\pi_E,\pi_T)$（4.1） | AML/MDS（4.7） |
| 三分 | CR 或 PO | 三角域内的权衡等值线 | MSC/ARDS（4.10） |
| 事件时间 | Weibull + 混合治愈率 + Clayton | $A_T/A_E$（4.9） | 前列腺癌（4.11） |

---

## 案例

### 案例 A：AML/MDS 设计审查（按原书设定，不伪造个体数据）

把 4.7 节的设定逐项核对一遍。这个案例没有受试者级数据，原书报告的是模拟运行特性；我们只做“设计参数是否自洽”的审查，不声称复现某一次试验。

**第一步：标准化剂量。** $d=(20,30,40,50)$，$\log d=(2.9957,3.4012,3.6889,3.9120)$，均值 $3.4995$，所以

$$
x=(-.5038,-.0983,.1894,.4125).
$$

R 复算给出 $(-.5037,-.0983,.1894,.4126)$，差异来自四舍五入；$\sum x_j=0$。

**第二步：目标等值线。** 三对点按 (4.1) 的定义重排为 $(.40,0)$、$(1,.75)$、$(.60,.30)$。解

$$
\left(\frac{.60-1}{.40-1}\right)^r+\left(\frac{.30}{.75}\right)^r=1
\quad\Longrightarrow\quad
(.6667)^r+(.4)^r=1.
$$

数值解 $r=1.1087$。代回 $\pi_3$：$.6667^{1.1087}+.4^{1.1087}=.639+.362=1.001$，误差来自 $r$ 的舍入。于是整族等值线由 $\phi(\pi)=\delta$ 生成。

**第三步：候选剂量打分。** 若某剂量的后验均值是 $(\pi_E,\pi_T)=(.65,.25)$，

$$
\begin{aligned}
\phi&=1-\left\{\left(\frac{.65-1}{.40-1}\right)^{1.1087}
+\left(\frac{.25}{.75}\right)^{1.1087}\right\}^{1/1.1087}\\
&=1-\left\{(.5833)^{1.1087}+(.3333)^{1.1087}\right\}^{1/1.1087}\\
&\approx1-\{.551+.296\}^{.902}
=1-.847^{.902}\\
&\approx1-.861=.139.
\end{aligned}
$$

$\phi\approx+.139$，与图 4.2 的读数一致。第一步必须用 $\pi_{1,E}^*-1=.40-1=-.60$ 作分母，而不是把分子写成 $-.65$ 后再找分母；手算等值线时要逐步核对分子、分母与指数。

**第四步：门控。** $\underline{\pi}_E=.40$、$\overline{\pi}_T=.45$、$p_E=p_T=.10$。若当前数据对某剂量的后验是 $\Pr\{\pi_E>.40\}=.55$、$\Pr\{\pi_T<.45\}=.35$，则它通过门控（两个都大于 .10）。若后验是 $\Pr\{\pi_E>.40\}=.08$、$\Pr\{\pi_T<.45\}=.90$，则因疗效门控失败而不可接受；此时不论等值线分数多高，都不能选它。

**第五步：读 Table 4.1。** 情景 1 的目标 $d_3=40$ 选中 50%，但 $d_4=50$ 也有 14%。这不是“设计错了”，而是后验波动：有些试验的早期数据会让 $d_4$ 看起来可取。运行特性报告的是这种波动的分布，不是单次试验的确定性结论。

### 案例 B：MSC/ARDS 三分设计的三处核对

1. **结局互斥**：原文的 T 包含“重度输注毒性”，N 又是“存活但伴重度输注毒性”，导致 $N\subset T$。三分模型要求 E、N、T 互斥；实际设计必须先把 T 改成“死亡”或把 N 改成“存活且无重度毒性但未达 E 标准”，否则三角域上的概率解释不成立。
2. **条件概率单调**：用 Table 4.5 的真值反解 $\pi_E/(1-\pi_T)$：情景 1 为 .571、.600、.667；情景 2 为 .222、.588、.667；情景 3 为 .111、.529、.938；情景 4 为 .333、.600、1.000。四组都随剂量上升，满足 CR 模型的可识别约束；情景 4 的第 3 个剂量到达 1.0 边界，实际建模应避免把真值设在边界。
3. **目标点**：正文三对 $(.50,0),(.53,.25),(.39,.61)$ 缺少 $\pi_E=1$ 的点，且第三对在三角边界上；Figure 4.3 的标记点又与正文不一致。这个案例的等值线只能作定性示意，不能声称“按正文参数精确复现”。

### 案例 C：前列腺癌 TTE 试验的读图

按 Figure 4.6 的叙述（教学重画，非受试者级数据）：

- 启动阶段队列 1–3 各随访 3 个月；前两队列无事件，队列 3 在剂量 3 出现 2 例毒性、2 例疗效，触发 AUSC 并退回剂量 2。
- 队列 4–5 在剂量 2；观察到疗效后升到剂量 3。
- 队列 6–10 主要在剂量 3；队列 11–12 在剂量 4，但毒性过多。
- 队列 13–16 回到剂量 3；试验结束结论为剂量 3。

这段叙述的要点不是“事件时点精确”，而是**启动规则与 AUSC 算法如何交替接管**：前 3 个队列靠固定规则保护患者，之后靠后验 + AUSC 排序；剂量 4 的过度毒性由门控与后验共同识别，设计退回剂量 3。

---

## R 复算

`code/chapter-04.R` 只使用 base R（R 4.6.0），实际运行 exit 0。它复算标准化剂量、四个目标等值线的 $r$、FGM 四格概率、delta 近似的 ESS、Table 4.1–4.6 的加总与一致性、三分 CR 模型的条件概率、以及“同终点概率、不同风险形状”的 AUSC 示例。输出原样如下：

```text
============================================================
chapter-04.R  《Bayesian Designs for Phase I-II Clinical Trials》
R 4.6.0；base R；无第三方包
============================================================

== 1. AML/MDS 试验的标准化剂量 ==
d = 20, 30, 40, 50 mg/m2
x = -0.5037, -0.0983, 0.1894, 0.4126 
sum(x) = 0.0e+00（中心化后应为 0）

== 2. 权衡等值线 r 与取值 ==
C1: pi1=(0.40,0), pi2=(1,0.75), pi3=(0.60,0.30), r=1.1087
C2: pi1=(0.35,0), pi2=(1,0.60), pi3=(0.60,0.30), r=1.1891
C3: pi1=(0.30,0), pi2=(1,0.50), pi3=(0.60,0.40), r=1.8993
C4: pi1=(0.20,0), pi2=(1,0.45), pi3=(0.45,0.35), r=2.2450

Table 4.1 情形 1 的真值概率与 C1 的 phi：
  dose (piT,piE)        phi table trade-off
    20 (0.20,0.25)     -0.589           63
    30 (0.25,0.35)     -0.623           71
    40 (0.35,0.55)     -0.701           87
    50 (0.60,0.60)     -0.371           69
phi 的排序： 40 < 30 < 20 < 50 
原表 trade-off 的排序： 20 < 50 < 30 < 40 
两者不是同一个数值尺度；原表分数由 EffTox 程序内部实现给出，
不能由 (4.1) 的三对目标概率直接复现。教程只采用其定性排序。

Table 4.3 情形 2：四个目标等值线下最高剂量的选中率 ==
C1->C4 最高剂量(50 mg/m2)选中率： C1=53%, C2=33%, C3=20%, C4=9% 
C2 相对 C1 下降：20 个百分点（原书正文说 .53 -> .33）

目标点约束检查（重排后）：
C1: p1E < p3E? TRUE；p3T < p2T? TRUE
C2: p1E < p3E? TRUE；p3T < p2T? TRUE
C3: p1E < p3E? TRUE；p3T < p2T? TRUE
C4: p1E < p3E? TRUE；p3T < p2T? TRUE

== 3. FGM copula 的四格概率 ==
psi=-2.0000 kappa=-0.7616  P11=0.1416 P10=0.4584 P01=0.1584 P00=0.2416  和=1.0000
psi= 0.0000 kappa=+0.0000  P11=0.1800 P10=0.4200 P01=0.1200 P00=0.2800  和=1.0000
psi= 1.0986 kappa=+0.5000  P11=0.2052 P10=0.3948 P01=0.0948 P00=0.3052  和=1.0000
psi= 3.0000 kappa=+0.9051  P11=0.2256 P10=0.3744 P01=0.0744 P00=0.3256  和=1.0000
边际检查 psi=1.0986：P(E=1)= 0.6000 ，P(T=1)= 0.3000 
kappa 与 psi 一一对应：kappa=(e^psi-1)/(e^psi+1)，psi=0 即独立。

== 4. 先验 ESS 的 delta 近似（教学简化：betaE2=0） ==
毒性端点拟合：muT=-0.4013, betaT=+1.9554
疗效端点拟合：muE=-0.2718, betaE1=+1.6415
四个剂量的专家均值与端点拟合值：
  dose        x piT elicit    piT fit piE elicit    piE fit
    20   -0.504      0.200      0.200      0.250      0.250
    30   -0.098      0.250      0.356      0.350      0.393
    40    0.189      0.350      0.492      0.550      0.510
    50    0.413      0.600      0.600      0.600      0.600

sigma 与平均近似 ESS（毒性 / 疗效）：
   sigma    avg ESS T    avg ESS E
     0.5       15.729       14.828
     0.7        7.535        7.075
     1.0        3.182        2.957
     1.5        0.859        0.759
     2.0        0.046       -0.011
     2.8       -0.467       -0.495
     4.0       -0.739       -0.753
     6.5       -0.901       -0.906
    10.0       -0.958       -0.960
delta 近似下 ESS_target=.90 的 sigma：毒性 1.484，疗效 1.443
原书 p.74 报告 ESS=.90 时 sigma 约 2.8–2.9；
本讲 delta 近似是简化口径，数值不同，只用于演示“sigma 越小先验越强”的方向。

== 5. Table 4.1–4.4 检查 ==
Table 4.1 选中率行和： 100, 100, 100, 100 
Table 4.1 治疗例数行和（不含 None）： 54, 60, 56, 15 
注：情景 1、3、4 提前停止，故治疗例数少于 N=60；情景 2 用满 60 例。
Table 4.2 每行随 N 单调不减： TRUE, TRUE, TRUE, TRUE 
N=48 与 N=60 的差： -3, -3, -2, -3 
N=24 -> N=84 的增量： 21, 8, 8, 18 
Table 4.3 选中率行和： 100, 100, 99, 100 
Table 4.3 最高剂量选中率： 53, 33, 20, 9 （C1 到 C4 依次下降）
Table 4.4 各情景、各 ESS 的选中率行和：
S1 : 101, 100, 100 
S2 : 100, 100, 101 
S3 : 100, 100, 100 
S4 : 100, 100, 100 

== 6. 三分结局的 CR 模型与 Table 4.5 ==
每个情景的 etaT、etaE 与 P(E|E or N)：
S1 :
  dose 1: etaT=-0.847 etaE= +0.288  P(E|E or N)=0.571
  dose 2: etaT=+0.000 etaE= +0.405  P(E|E or N)=0.600
  dose 3: etaT=+0.847 etaE= +0.693  P(E|E or N)=0.667
S2 :
  dose 1: etaT=-2.197 etaE= -1.253  P(E|E or N)=0.222
  dose 2: etaT=-1.735 etaE= +0.357  P(E|E or N)=0.588
  dose 3: etaT=-0.405 etaE= +0.693  P(E|E or N)=0.667
S3 :
  dose 1: etaT=-2.197 etaE= -2.079  P(E|E or N)=0.111
  dose 2: etaT=-1.735 etaE= +0.118  P(E|E or N)=0.529
  dose 3: etaT=-1.386 etaE= +2.708  P(E|E or N)=0.938
S4 :
  dose 1: etaT=+0.847 etaE= -0.693  P(E|E or N)=0.333
  dose 2: etaT=+1.099 etaE= +0.405  P(E|E or N)=0.600
  dose 3: etaT=+1.386 etaE=   +Inf  P(E|E or N)=1.000
四个情景中条件概率均随剂量增大，满足 CR 模型的可识别约束。
若条件概率不随剂量增大，按 p.77 的说明不应使用该 CR 模型。
Table 4.5 选中率行和： 91, 100, 100, 100 
注意：情景 1 印为 88+2+0+1=91，缺 9 个百分点；原表如此，教程照录并标疑点。
Table 4.5 各情景治疗例数（三剂量之和）： 54.9, 58.5, 59.5, 15.3 

== 7. AUSC：毒性概率相同但发生更早 ==
低剂量形状 alpha=1.5, lambda=0.0983
高剂量形状 alpha=0.7, lambda=0.2367
两条曲线在 tau=3.0 处的 S：0.6000 / 0.6000（相同）
A_T（低剂量）=2.4739；A_T（高剂量）=2.2422；高/低=0.9064
若只看 pi_T(tau)，两剂量完全相同（均为 .40，因为 S(tau)=.60）；
AUSC 能区分：高剂量毒性发生更早，A_T 更小，因而 A_T/A_E 更小、更不理想。
这正是 Figure 4.5(b) 的机制。

疗效混合治愈率模型示例（omega=.60）：
A_E=2.5931（包含 40% 非易感者的平台面积）
A_T/A_E=0.9540

== 8. Table 4.6 检查 ==
Table 4.6 选中率行和： 92, 91.8, 95.4, 92 
表中没有 None 列；未列出的百分比为提前停止/未选剂量。
Table 4.6 各情景 A_T/A_E：
S1 : 1.11  1.24  1.54  2.06  2.44 
S2 : 1.24  1.31  1.34  1.26  1.02 
S3 : 1.06  1.20  1.64  2.78  4.36 
情景 1、2、3 的 AUSC 最大剂量分别是 5, 3, 5；目标剂量分别为 3, 2, 5。
情景 1 的最高原始比值在剂量 5（2.44），但其毒性概率 .72 已超过 .30，
故目标剂量是按可接受性约束后的剂量 3；这正是 AUSC 与门控规则的分工。

完成：所有输出均由本次 Rscript 运行产生。
```

说明：脚本中的 `phi` 排序与 Table 4.1 的 trade-off 列不一致，是原表使用 EffTox 程序内部尺度所致；脚本没有篡改原表，也没有把复算值冒充原表值。Table 4.5 情景 1 的选中率和为 91，是原表印刷值；脚本照录并标注。Table 4.6 没有 None 列，行和小于 100 的部分是提前停止/未选剂量。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 4.1　标准化剂量与线性项</div>
<p>对 $d=(20,30,40,50)$ mg/m²，计算 $x_j=\log d_j-\frac14\sum_r\log d_r$。若 $\mu_T=-.4013$、$\beta_{T,1}=1.9554$，求四个剂量的 $\eta_{T,j}$ 与 $\pi_{T,j}$。$\beta_{T,1}>0$ 保证了什么？</p>
<details><summary>展开答案</summary>
<div><p>$x\approx(-.5037,-.0983,.1894,.4126)$。$\eta_T$ 分别约为 $-1.386,-.594,-.031,.405$，$\pi_T=\operatorname{logit}^{-1}(\eta_T)$ 约为 $.200,.356,.492,.600$。$\beta_{T,1}>0$ 保证毒性概率随剂量递增；这是细胞毒性药物的典型假设。注意这四个 $\pi_T$ 是端点线性拟合值，不是 Table 4.1 的专家均值（专家均值在后两个剂量是 .35、.60，拟合值 .492、.600；中间剂量有偏差，说明两端拟合不能自动匹配全部专家值，需要 4.5 节的最小二乘）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.2　FGM copula 的四格概率</div>
<p>取 $\pi_E=.60$、$\pi_T=.30$、$\psi=0$，写出四格概率并验证边际。再取 $\psi=1.0986$（$\kappa=.5$），重算四格；解释 $(1,1)$ 与 $(0,0)$ 为什么同时变大。</p>
<details><summary>展开答案</summary>
<div><p>$\psi=0$ 时 $\kappa=0$，四格为 $.18,.42,.12,.28$；边际 $P(E)=.18+.42=.60$，$P(T)=.18+.12=.30$。$\psi=1.0986$ 时 $\kappa=.5$，基准项 $\pi_E(1-\pi_E)\pi_T(1-\pi_T)=.6\times.4\times.3\times.7=.0504$，所以 $(1,1)=.18+.0252=.2052$，$(0,0)=.28+.0252=.3052$，$(1,0)=.42-.0252=.3948$，$(0,1)=.12-.0252=.0948$。$\kappa>0$ 把质量从两个“不一致格”搬到两个“一致格”，所以 $(1,1)$ 与 $(0,0)$ 同时变大；边际不变。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.3　可接受性规则的两种说法</div>
<p>设 $\underline{\pi}_E=.40$、$\overline{\pi}_T=.45$、$p_E=p_T=.10$。写出“疗效可接受”和“毒性可接受”的原始不等式，并改写成“不可接受”的等价形式。为什么不能把接受界值改成 .90？</p>
<details><summary>展开答案</summary>
<div><p>原始：$\Pr\{\pi_E>.40\mid\mathcal D_n\}>.10$ 与 $\Pr\{\pi_T<.45\mid\mathcal D_n\}>.10$。不可接受等价形式：$\Pr\{\pi_E<.40\mid\mathcal D_n\}>.90$ 或 $\Pr\{\pi_T>.45\mid\mathcal D_n\}>.90$。若把接受界值改成 .90，等于要求“有 90% 把握达标才保留”；早期只有 3–9 例时，几乎没有剂量能达到，设计会在前几队列停止。小界值的作用是“不要把可能达标的剂量过早扔掉”，不是“降低达标标准”。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.4　解目标等值线的 $r$</div>
<p>对 $\pi_1^*=(.40,0)$、$\pi_2^*=(1,.75)$、$\pi_3^*=(.60,.30)$，解方程 $(.6667)^r+(.4)^r=1$。用二分法或试算给出 $r$ 到三位小数，并计算 $(\pi_E,\pi_T)=(.65,.25)$ 的 $\phi$。</p>
<details><summary>展开答案</summary>
<div><p>$r\approx1.109$（试算：$r=1.1$ 时 $.6667^{1.1}+.4^{1.1}=.640+.364=1.004$；$r=1.12$ 时 $.635+.358=.993$，故 $r\approx1.109$）。$(.65,.25)$：$(.35/.60)=.5833$，$.5833^{1.109}=.550$；$(.25/.75)=.3333$，$.3333^{1.109}=.296$；和 $.846$，$1/.846^{1.109}=.846^{.902}=.860$，$\phi=.140$。$\phi>0$ 表示比目标等值线更可取；但仍需通过两条门控才能成为候选剂量。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.5　等值线过缓的后果</div>
<p>Table 4.3 中 $\mathcal C_1$ 到 $\mathcal C_4$ 的最高剂量选中率从 53% 降到 9%。用“汇率”解释这一现象，并说明为什么 $\mathcal C_3$、$\mathcal C_4$ 被称为病态。</p>
<details><summary>展开答案</summary>
<div><p>等值线的陡度是“用多少毒性换多少疗效”的汇率。曲线越缓，从中间剂量升到高剂量的 $\phi$ 增量越小；后验噪声足以让算法在相邻剂量间摇摆，于是停在 $d_2$ 或 $d_3$，最高剂量选中率下降。$\mathcal C_3$、$\mathcal C_4$ 的汇率低到“高效剂量永远不划算”，设计性质很差，故称病态。解决办法不是换模型，而是校准目标点，把曲线调陡（步骤 6）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.6　$\widetilde\sigma$ 与 ESS 的方向</div>
<p>原书 p.65 说“较大的 $\widetilde\sigma$ 给出信息性更强的先验”。这句话对吗？用 Table 4.4 的 $\widetilde\sigma$ 数值（ESS=10 时 .65–.70；ESS=.9 时 2.8–2.9；ESS=.3 时 6.5–6.9）说明正确方向。</p>
<details><summary>展开答案</summary>
<div><p>不对。$\widetilde\sigma$ 是超标准差；标准差越大，先验越弥散，信息越弱。ESS=10（强先验）对应 $\widetilde\sigma\approx.65$–.70；ESS=.9 对应 2.8–2.9；ESS=.3（弱先验）对应 6.5–6.9。方向是“$\widetilde\sigma$ 小 = ESS 大 = 先验强”。原书这句话应改为“较小的 $\widetilde\sigma$ 给出信息性更强的先验”。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.7　读 Table 4.1 的四类数字</div>
<p>Table 4.1 情景 1 中，$d_3=40$ 的 trade-off 是 87、选中率 50%、治疗 21 例；$d_4=50$ 的 trade-off 是 69、选中率 14%、治疗 11 例。解释这三类数字各是什么，并说明为什么选中率不等于 trade-off 的归一化。</p>
<details><summary>展开答案</summary>
<div><p>trade-off 是设计内部给剂量打的可取度分数（0–100 尺度，原表如此）；选中率是该情景 1000+ 次模拟中最终选该剂量的试验比例；治疗例数是该情景下平均有多少患者在该剂量接受治疗。三者不是同一件事：trade-off 是“真值概率下的排序分”，选中率是“带后验噪声的决策频率”，治疗例数是“实际分配”。选中率也不等于 trade-off 的归一化，因为不同剂量的可接受性、后验波动、提前停止都会改变分母。情景 1 的选中率 3+20+50+14+13=100，治疗例数 7+15+21+11=54（另 6 例因提前停止未治疗）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.8　样本量选择</div>
<p>Table 4.2 中，情景 4 的提前停止率从 $N=24$ 的 78% 升到 $N=60$ 的 95%。如果试验的主要伦理目标是“没有可用剂量时不要选错”，你会选 $N=24$ 还是 60？还需要考虑什么？</p>
<details><summary>展开答案</summary>
<div><p>仅从情景 4 的停止率看，$N=60$ 明显更安全（95% vs 78%）。但样本量还要考虑：情景 1–3 的正确选择率提升（35→50、45→50、78→83）、总样本量/时间/成本、入组速度、毒性暴露。原书结论是 $N\ge48$ 表现相当好；$N=36$ 或 24 时可靠性、安全性或两者大幅下降。因此不能只看一个情景；若资源允许，60 是合理选择，48 是可接受的下限。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.9　三分结局的互斥性</div>
<p>MSC/ARDS 案例中，原文定义 E=[30 天存活且无重度输注毒性]，T=[30 天内死亡或重度输注毒性]，N=[30 天存活且伴重度输注毒性]。这三者互斥吗？若不互斥，给出一种修正方案，并说明对模型的影响。</p>
<details><summary>展开答案</summary>
<div><p>不互斥。N 是“存活且伴重度毒性”，而 T 包含“重度毒性”，所以 N 是 T 的子集；E、N、T 没有划分整个样本空间。修正方案之一：把 T 定义为“30 天内死亡”，N 定义为“30 天存活且伴重度毒性”；这样 E、N、T 互斥且完备。另一种：把 T 定义为“死亡或重度毒性”，N 定义为“存活、无重度毒性但未达 E 标准”（但本案例 E 已经是“存活且无重度毒性”，N 就为空）。选择哪种取决于临床想把“重度毒性但存活”算作毒性还是算作中间结局；无论哪种，都必须先让三个结局互斥，再套 CR/PO 模型。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.10　AUSC 与“同终点、不同快慢”</div>
<p>两个剂量在 $\tau=3$ 处的毒性概率都是 .40，但高剂量用 Weibull 形状 $\alpha=0.7$、低剂量 $\alpha=1.5$。用 $S(t)=\exp\{-\lambda t^\alpha\}$、$\lambda=-\log(.6)/3^\alpha$ 计算 $A_T$，说明哪个剂量更可取。若只看 $\pi_T(3)$，会得到什么错误结论？</p>
<details><summary>展开答案</summary>
<div><p>低剂量 $\lambda=.0983$，$A_T=\int_0^3 S\,dt\approx2.474$；高剂量 $\lambda=.2367$，$A_T\approx2.242$。高剂量的 $A_T$ 更小，说明毒性发生更早（曲线早期下降更快），因此 $A_T/A_E$ 更小、更不可取。只看 $\pi_T(3)$ 会认为两个剂量毒性相同，从而忽略“高剂量让患者更早受苦”的差别；AUSC 能区分这一点。注意：$\alpha<1$ 表示早期风险高、后期平缓；$\alpha>1$ 表示早期风险低、后期升高。这里的数值来自 `chapter-04.R` 的实跑输出。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 疗效–毒性权衡设计 | efficacy–toxicity trade-off design (EffTox) | 本章主设计 |
| 疗效 / 应答 | efficacy / response | $\pi_E$ |
| 毒性 | toxicity | $\pi_T$ |
| 双变量二元结局 | bivariate binary outcome | $(Y_E,Y_T)$ 四格 |
| 边际概率 | marginal probability | $\pi_E,\pi_T$ |
| 联合概率 | joint probability | 四格概率 |
| copula | copula | 把边际拼成联合 |
| FGM copula | Fairlie–Gumbel–Morgenstern copula | 本章解析 copula |
| 关联参数 | association parameter | $\psi$ 或 $\kappa$ |
| 标准化剂量 | standardized dose | 中心化对数剂量 |
| 线性预测子 | linear predictor | $\eta_{k,j}$ |
| logit 链接 | logit link | $\operatorname{logit}(p)=\log\{p/(1-p)\}$ |
| 可接受性 | admissibility / acceptability | 两条门控 |
| 可接受剂量 | acceptable dose | 同时通过疗效与毒性门控 |
| 疗效下界 | efficacy lower limit | $\underline{\pi}_E$ |
| 毒性上界 | toxicity upper limit | $\overline{\pi}_T$ |
| 概率界值 | probability cutoff | $p_E,p_T$ |
| 门控 | gatekeeper | 可接受性规则的形象说法 |
| 权衡等值线 | trade-off contour | 同等可取的概率对 |
| 目标等值线 | target contour | $\phi(\pi)=0$ |
| 可取度 | desirability | $\phi(\pi)$ |
| 等值线族 | family of contours | $\mathcal C_\delta$ |
| 理想点 | ideal point | $(1,0)$ |
| 后验均值 | posterior mean | $\mu_{E,j,n},\mu_{T,j,n}$ |
| 后验概率 | posterior probability | 门控用的 $\Pr\{\cdot\mid\mathcal D_n\}$ |
| 先验均值 | prior mean | 专家取值 $\mu_{k,j}^{(e)}$ |
| 超参数 | hyperparameter | $\widetilde\mu,\widetilde\sigma$ |
| 超均值 | hyper-mean | $\widetilde\mu_{k,\mu},\widetilde\mu_{k,\beta}$ |
| 超标准差 | hyper-standard deviation | $\widetilde\sigma_{k,\mu},\widetilde\sigma_{k,\beta}$ |
| 有效样本量 | effective sample size (ESS) | 先验信息强度 |
| 三只小熊准则 | Three Bears criterion | ESS≈.9 的折中 |
| Nelder–Mead | Nelder–Mead algorithm | 无导数优化 |
| 惩罚项 | penalty term | (4.2) 后两项 |
| 运行特性 | operating characteristics (OC) | 正确率、样本量、停止率等 |
| 选中率 | selection percentage | 最终选某剂量的试验比例 |
| 提前停止 | early stopping | 没有可接受剂量时停止 |
| 模拟情景 | simulation scenario | 假定真值组合 |
| 敏感性分析 | sensitivity analysis | 换等值线/ESS 看结果 |
| 三分结局 | trinary outcome | E/N/T |
| 续比模型 | continuation ratio (CR) model | 四参数 |
| 比例优势模型 | proportional odds (PO) model | 三参数 |
| 互斥 | disjoint | E、N、T 不重叠 |
| 三角可行域 | triangular region | $\pi_E+\pi_T\le1$ |
| 混合治愈率模型 | mixture cure rate model | 易感/非易感 |
| 易感 | susceptible | 可能响应 |
| 非易感 | non-susceptible | 永不响应 |
| 非正常生存分布 | improper survival distribution | 极限 $1-\omega>0$ |
| Weibull 分布 | Weibull distribution | 尺度 $\lambda$、形状 $\alpha$ |
| 比例风险 | proportional hazards | $e^{\beta x}$ |
| Clayton copula | Clayton copula | 事件时间联合 |
| Kendall $\tau$ | Kendall's tau | 与 $\phi$ 关联 |
| 事件时间结局 | time-to-event (TTE) outcome | 本章第二单元 |
| 右删失 | right censoring | 事件尚未观察 |
| 随访期 | follow-up time | $\tau$ |
| 生存曲线下面积 | area under the survival curve (AUSC) | $A_T,A_E$ |
| 启动阶段 | start-up phase | 前几个队列固定规则 |
| 递增界值 | escalation cutoff | $p_T^\dagger$ |
| 剂量分配 | dose allocation | 每队列接受的剂量 |
| 吉布斯抽样 | Gibbs sampler | 后验计算 |
| 自适应拒绝 Metropolis 抽样 | adaptive rejection Metropolis sampling (ARMS) | 原书 MCMC 组件 |

---

## 易错点

1. **把 trade-off 分数当成概率。** Table 4.1 的 63、71、87 是程序内部可取度分数，不是疗效/毒性概率，也不是选中率。
2. **只看 $\phi$ 排序，不看门控。** 一个 $\phi$ 很高的剂量可能毒性 .70，早已被 $\overline{\pi}_T$ 踢出；必须在可接受集内排序。
3. **用真值概率代替后验均值。** 试验中决策用的是 $\mu_{E,j,n},\mu_{T,j,n}$，不是未知真值；Table 4.1 的“真值”只用于模拟生成数据。
4. **把接受界值设成 .90。** 这会让早期试验几乎必然停止；接受规则用 .05–.20，拒绝规则才用 .80–.95。
5. **把 $\pi_E$ 与 $\pi_T$ 的轴画反。** 等值线图的横轴是疗效、纵轴是毒性；理想点在右下 $(1,0)$，不是右上。
6. **把目标等值线三对点的顺序乱套。** 按 (4.1)，$\pi_1=(\pi_{1E},0)$、$\pi_2=(1,\pi_{2T})$、$\pi_3$ 是内部点；原书/Table 4.3 的数值列表把 $\pi_2,\pi_3$ 顺序写反，必须先重排。
7. **认为 $\widetilde\sigma$ 越大越有信息。** 方向相反：$\widetilde\sigma$ 小 = 先验强；Table 4.4 的数值是证据。
8. **把 ESS 当可加量。** 边际 ESS 不能相加；联合先验的 ESS 不是各边际 ESS 之和。
9. **直接让专家给 $\widetilde\sigma$。** 方差没有临床直观含义；应先定 ESS 目标，再校准 $\widetilde\sigma$。
10. **把目标等值线画得太缓。** 设计会卡在中间剂量，正确选择率低；必须在“低毒性、疗效随剂量大幅增加”的情景中校准陡度。
11. **忽略样本量。** $N=18$–24 只适合 $J=3$–4，且可靠性有限；$N$ 太小会让情景 4 的停止率大幅下降。
12. **在三分结局里让 E/N/T 重叠。** MSC 案例原文的 T 与 N 就重叠；套 CR 模型前必须先修定义。
13. **在条件概率不随剂量增加时硬用 CR 模型。** 原书明确说这种情况应换模型，否则模拟会出现病态行为。
14. **把 AUSC 比值当成概率。** 它是面积之比，可以大于 1；只用于排序，不是 $\pi$。
15. **在 TTE 设计里全局取 $A_T/A_E$ 最大。** 必须先过可接受性门控；情景 1、2 的原始最大剂量都因毒性过高被排除。
16. **忽略非易感者。** 疗效 AUSC 的分母含 $(1-\omega)\tau$ 平台；把所有人都当易感会低估 $A_E$、高估疗效。
17. **把删失当缺失。** 右删失提供“到当前时刻仍未发生”的信息，不是“没有信息”；似然 $L_2$–$L_4$ 正是在处理这种信息。
18. **强行让表格行和等于 100。** Table 4.3、4.4 的四舍五入可给 99/101；Table 4.5 情景 1 原表只有 91；Table 4.6 无 None 列，行和小于 100。照录并标疑点，不要改数。
19. **把 Table 4.1 的 trade-off 列当作 (4.1) 的输出。** 两者排序不一致；教程只采用定性排序，不冒充精确复现。
20. **把 Figure 4.6 的事件时点当成受试者级数据。** 原书没有公开受试者级数据；教程重画的是教学示意。

---

## 原书问题记录

1. **p.65 的超标准差方向写反。** 原文说“较大的 $\widetilde\sigma_{k,\mu}$ 与 $\widetilde\sigma_{k,\beta}$ 给出信息性更强的先验”；正确应为“较小的 $\widetilde\sigma$ 给出更强的先验”。p.74 的数值（ESS=10→$\widetilde\sigma=.65$–.70；ESS=.9→2.8–2.9；ESS=.3→6.5–6.9）与此一致。本讲按正确方向讲解，并在图 4.3、练习 4.6 验证。
2. **p.69 与 Table 4.3 的三对目标点顺序与定义不符。** 正文写 $\pi_1^*=(.40,0)$、$\pi_2^*=(.60,.30)$、$\pi_3^*=(1,.75)$，但 (4.1) 的定义要求 $\pi_2^*=(1,\pi_{2,T}^*)$、$\pi_3^*$ 为内部点。按定义应重排为 $(.40,0)$、$(1,.75)$、$(.60,.30)$；C2–C4 同理。本讲全部按重排后的顺序计算。
3. **p.69 的 $p_{L,T}=p_{L,T}$ 重复。** 原文“with acceptability cut-offs probability $p_{L,T}=p_{L,T}=.10$”应为 $p_E=p_T=.10$（或 $p_{L,E}=p_{L,T}$）。本讲按 $p_E=p_T=.10$ 讲解。
4. **式 (4.2) 的下标与 (4.5h)/(4.5i) 的记号不一致。** (4.2) 印 $\mathrm{ESS}_{\text{target},j}$，应为 $\mathrm{ESS}_{\text{target},k}$；(4.5h) 印 $x_k^2$，应为 $x_j^2$；步骤 2 用 $K$ 表示剂量数，正文其余处用 $J$。本讲统一为 $J$ 与 $k$ 的结局下标。
5. **式 (4.3) 的 logit 方向写反。** 原书印 $\eta_T=\operatorname{logit}^{-1}\{\pi_T\}$、$\eta_E=\operatorname{logit}^{-1}\{P(\cdots)\}$；但 (4.4) 用 $e^{\eta_T}$ 表示 odds，说明 $\eta$ 应是 $\operatorname{logit}\{\pi\}$，不是 $\operatorname{logit}^{-1}\{\pi\}$。本讲按 $\eta=\operatorname{logit}\{\pi\}$ 讲解。
6. **p.77–78 的 MSC/ARDS 三分结局不互斥。** T 包含“重度输注毒性”，N 又是“存活但伴重度输注毒性”，故 $N\subset T$，不满足 E/N/T 划分。本讲照录定义并标注；实际设计必须先改定义（见练习 4.9）。
7. **p.78 的三对目标点无法代入 (4.1)。** $(.50,0),(.53,.25),(.39,.61)$ 中没有 $\pi_E=1$ 的点，第三对 $\pi_E+\pi_T=1.00$ 落在三角边界；Figure 4.3 的标记点约为 $(.25,0),(.35,.20),(.54,.45)$，与正文数值不一致。本讲不声称精确复现 Figure 4.3，只作定性示意。
8. **p.82 的易感概率记号混用。** 参数向量写 $\theta=(\beta_T,\alpha_T,\lambda_T,\beta_E,\alpha_E,\lambda_E,\pi,\phi)$，正文与 (4.9) 又用 $\omega$；p.83 的“When $\pi=1$ and $\tau\to\infty$”应为 $\omega=1$。本讲统一用 $\omega$。
9. **p.82 的 $\Gamma(a,b)$ 是下不完全 gamma。** 原书定义 $\Gamma(a,b)=\int_0^b e^{-z}z^{a-1}dz$，这是下不完全 gamma 的积分；标准记号常用 $\gamma(a,b)$ 表示下不完全、$\Gamma(a,b)$ 表示上不完全。按原书定义，(4.9) 正确；引用时需说明口径。
10. **Table 4.5 情景 1 的选中率和为 91。** 原表印 88、2、0、1（None），合计 91，缺 9 个百分点；其余情景行和为 100。教程照录并标疑点，不擅自把 None 改成 10 或把 $d_1$ 改成 97。
11. **Table 4.1 的 trade-off 分数不能由 (4.1) 逐点复现。** 按 C1 目标点与四个真值概率复算，$\phi$ 的排序与表中 63、71、87、69 的排序不同；原表分数很可能是 EffTox 程序内部 0–100 尺度，而非 (4.1) 的原始输出。本讲只使用其定性排序与选中率，`chapter-04.R` 打印了差异。
12. **p.61 的四格取值排版小错。** 原文“$(1,1),(1,0),(0,1),(0,0.)$”多一个小数点；不影响含义。p.68/67 的 $K/J$ 混用同第 4 条。

> 说明：以上问题不影响本章主线（模型 → 门控 → 等值线 → 序贯决策）。不能精确复现的是个别表格分数、目标点与三分案例的定义；教程保留原书数值时，均标注“原书报告”或“不可按文中参数精确复现”。

---

## 复习清单

- [ ] 能说出 EffTox 的三个基本构件，并各用一句话解释
- [ ] 能写出标准化剂量 $x_j$、$\eta_{E,j}$、$\eta_{T,j}$ 与 $\pi_{k,j}$ 的公式
- [ ] 能写出 FGM copula 的四格概率，并验证边际与总和
- [ ] 能解释 $\psi$ 与 $\kappa$ 的对应关系，以及 $\kappa>0$ 时四格怎样变化
- [ ] 能写出两条可接受性规则及其等价“不可接受”形式
- [ ] 能解释为什么接受界值取 .05–.20，而不是 .90
- [ ] 能由三对目标点写出 $\phi(\pi)$，并用二分法解 $r$
- [ ] 能说明 $\phi>0$、$\phi=0$、$\phi<0$ 各表示什么
- [ ] 能解释目标等值线太缓时设计为什么卡在中间剂量
- [ ] 能复述 4.5 节的先验校准：哪些参数固定、哪些由专家均值/ESS 校准
- [ ] 能写出目标函数 (4.2) 的三项，并说明每一惩罚项的作用
- [ ] 能说明 $\widetilde\sigma$ 与 ESS 的正确方向（$\widetilde\sigma$ 小 = 先验强）
- [ ] 能解释 ESS 目标为什么取 .3–1.5、为什么推荐 .9
- [ ] 能按 4.6 节八步说出构造 EffTox 设计的流程
- [ ] 能读懂 Table 4.1 的四类数字（真值、trade-off、选中率、治疗例数）
- [ ] 能说明 Table 4.2 中 $N$ 对正确决策概率的影响
- [ ] 能解释 Table 4.3 的 $\mathcal C_1$–$\mathcal C_4$ 为什么越来越病态
- [ ] 能读懂 Table 4.4 的 ESS=10/.9/.3 的行为差异
- [ ] 能写出三分结局的 CR 模型 (4.4)，并说明 $\eta_E$ 的条件概率解释
- [ ] 能说出 Thall–Russell 的六条实施规则
- [ ] 能说明 MSC/ARDS 案例的三处问题（互斥、目标点、条件概率边界）
- [ ] 能写出 TTE 的 Weibull 毒性生存、混合治愈率疗效生存与 Clayton copula
- [ ] 能说明 $L_1$–$L_4$ 各对应哪种观察/删失组合
- [ ] 能写出 AUSC 比值 (4.9)，并解释“毒性晚、疗效快 → 比值高”
- [ ] 能说明 TTE 启动规则与 AUSC 主算法的三步
- [ ] 能读懂 Table 4.6 的三行风险形状与目标剂量
- [ ] 能说明 Figure 4.6 的剂量分配为什么不是单调递增
- [ ] 能列出本章至少五条“不可精确复现”的数值/定义，并说明原因
- [ ] 能用自己的话把本章压成“模型 → 门控 → 等值线 → 决策”四步

> **下一讲**：[第 5 章　含迟发性结局的设计](05-late-onset-outcomes.html) —— 本章把结局当作“已完全观察”的二元/三分/事件时间；下一讲处理更现实的情况：毒性或疗效要等到几周甚至几个月后才出现，而患者已经入组。第 5 章会把本章的 TTE 思路推广为一般的“迟发结局 → 缺失数据 → 填补 → 决策”框架。

