# 学习规划与工作流

> 这一讲不讲任何一个具体案例，也不推导任何检验公式。它回答四个问题：这本书在讲什么、17 讲怎么排、每一讲怎么用、以及这套教程里的页码与数字是怎么核对的。**先读这一页，再决定从哪一章开始。**
>
> 本书是两位主编组织的**案例集**，不是一位作者的专著。16 章由不同作者撰写，记号、数据与论证方式各不相同。教程顺着「案例—方法—监管—教训」这条线讲，不把 16 章压成一套统一的理论，也不把作者的一家之言写成监管指南。

## 学习目标

学完这一讲，你应该能：

1. 用一句话说出这本书与系统教材的区别，并说明为什么讲义不强行统一 16 章的记号；
2. 列出全书 16 章的四条主线，指出每一章落在哪条线上；
3. 说出 16 章的印刷页范围，以及三个最长章（第 6、7、15 章）为什么要在同一讲内分单元；
4. 用全书恒定的 +11 偏移，在印刷页与 PDF 物理页之间换算；
5. 说出 25 个译本 HTML 文件与 16 章正文的对应关系，不拿文件编号当章号；
6. 说出译本「原书第 A–B 页」元信息的错误，以及「已译 n/n」为什么不等于整章覆盖；
7. 说出第 1 章的两个 `1.5`、一个 `1.4.2` 与第 14 章的 `13.1–13.3` 这几处原书编号问题；
8. 说出四条主线各自回答的设计或分析问题，以及每条线的代价；
9. 在完整路径、实务最小路径与方法学路径之间做出选择；
10. 按手头的工作场景，用查表方式定位到具体章节；
11. 说出每讲的固定骨架，以及交互图「先预测—再操作—后解释」的三步用法；
12. 说出 R 缺包时的对策，以及「教学构造」数据的标注规则；
13. 区分五档进度，不把「资料已生成」当成「已掌握」；
14. 用 17 讲、每讲 3–6 小时估算全书的学习负担；
15. 说出下一讲的主题与它在全书中的位置。

## 先修检查

这一讲是规划，不需要先修。但后面 16 章会用到下面这些概念；哪一项不熟，先补哪一项，不要硬读第 2 章。

| 概念 | 在哪讲过 | 一句话回顾 |
|---|---|---|
| 假设检验、P 值、I/II 类错误 | 基础统计；《Clinical Trials: A Methodologic Perspective》相关章 | 原假设为真时错误拒绝的概率控制在 $\alpha$；效能是备择假设为真时正确拒绝的概率 |
| 贝叶斯基础：先验、似然、后验、可信区间 | 《Clinical Trial Design: Bayesian and Frequentist Adaptive Methods》 | 后验 $\propto$ 先验 $\times$ 似然；贝叶斯推断把先验与当前数据加权，因此先验会影响结论 |
| 自适应设计与中期分析 | 《Group Sequential and Adaptive Methods for Clinical Trials》第 22–24 章 | 组合检验、条件效能、样本量重估；期中改设计要预先指定并控制 I 类错误 |
| 生存与纵向终点 | 《Modelling Survival Data》《Applied Longitudinal Analysis》 | 生存终点看事件数与风险集；纵向终点用混合模型处理相关观测 |
| 替代终点与 estimand | 《Estimands in Clinical Trials》 | 先定义要估计的效应，再讨论终点与缺失；替代终点是代理，不是同一件事 |
| 一期剂量寻找 | 《临床试验设计的统计方法》一期部分 | 3+3、CRM、mTPI 等设计在 DLT 与 MTD 之间做决策；BOIN 是其中一种 |
| R 基础 | 任意 R 入门 | 能写脚本、调用 `rbinom`/`pnorm`/`uniroot`，看懂 `data.frame` 即可 |
| RWD/RWE 的基本概念 | 《Statistical Issues in Drug Development》相关章 | 真实世界数据不是随机试验数据；混杂、选择偏倚与数据质量决定它能不能支持因果结论 |

## 这本书是什么

《Case Studies in Innovative Clinical Trials》由 Kristine Broglio 与 Binbing Yu 主编，CRC Press / Chapman & Hall/CRC 2024 年出版，属 *Chapman & Hall/CRC Biostatistics Series*。精装 ISBN 978-1-032-26265-9，平装 978-1-032-26518-6，电子书 978-1-003-28864-0；DOI 10.1201/9781003288640。

两位主编都来自阿斯利康肿瘤统计创新组。Kristine Broglio 在华盛顿大学获生物统计硕士，曾在 MD 安德森癌症中心做乳腺癌应用统计，后在 Berry Consultants 主持 100 余项贝叶斯自适应与复杂试验的设计与实施。Binbing Yu 在乔治华盛顿大学获统计学博士，研究兴趣包括临床试验设计与分析、癌症流行病学、观察性研究、PKPD 与贝叶斯分析。16 章的作者来自药企、学术机构、临床研究组织与监管相关岗位——这解释了为什么同一本书里既有预测概率的公式，也有项目管理的会议清单。

全书 **303 个 PDF 页、292 个印刷页**；正文 **16 章**，印刷页 1–282；Index 印刷页 283–292。**本书没有把附录单独编成一章**：第 6 章有一个编号的 6.5 附录，第 7 章正文后有一个很长的**附录 A（获胜优势）**，印刷页 116–144；两者都随所在章同一讲学习，不单独成讲。

### 全书地图

| 章 | 印刷页 | 页数 | 一句话 |
|---|---|---|---|
| 1 复杂创新试验研究进展综述 | <span class="nowrap">1–18</span> | 18 | 创新试验为什么出现；设计谱系、终点与 RWD/AI 三条技术线；挑战与机遇 |
| 2 ANBL1531：COG 运用贝叶斯方法的经验 | <span class="nowrap">19–27</span> | 9 | 五臂伞式 Ⅲ 期；预测概率、期中监测与删臂；先验与模拟校准 |
| 3 让慢性病管理的行为干预试验做到 SMART | <span class="nowrap">28–44</span> | 17 | 两次随机化回答「先给什么、不响应再换什么」；序贯决策与估计量 |
| 4 TULIP 2 主要终点的适应性调整 | <span class="nowrap">45–55</span> | 11 | 贝叶斯-频率派混合框架；把既往研究信息借入确证性试验 |
| 5 非盲样本量重新估计：一项案例研究 | <span class="nowrap">56–67</span> | 12 | 按条件效能重估样本量；信息分数、权重与最终分析 |
| 6 确证性 Ⅲ 期试验的样本量重新估计：两种试验治疗与对照 | <span class="nowrap">68–94</span> | 27 | 两个试验治疗对对照；多臂多比较下的 SSR 与模拟评估（含 6.5 附录） |
| 7 COVID-19 中的层级复合终点：DARE-19 | <span class="nowrap">95–148</span> | 54 | 层级复合终点与获胜优势；共享随访期、成对比较、NNT；附录 A 的完整理论 |
| 8 深度学习构造统计量及其在自适应设计中的应用 | <span class="nowrap">149–155</span> | 7 | 从基线协变量训练检验统计量；在应答自适应与样本量重估中提高效能 |
| 9 借助 BART 扩展纳入历史数据预测 Ⅲ 期结果 | <span class="nowrap">156–172</span> | 17 | BART/CoxBART；用历史数据预测 Ⅲ 期，借用强度与校准 |
| 10 释放临床试验中数字工具的力量：数字测量考量系统综述 | <span class="nowrap">173–190</span> | 18 | 数字测量的系统综述；实施考量、验证与监管 |
| 11 临床开发中替代终点的使用 | <span class="nowrap">191–204</span> | 14 | MRD、PFS 等替代终点的验证框架与多重比较程序 |
| 12 利用真实世界证据的先进临床试验设计 | <span class="nowrap">205–220</span> | 16 | 外部对照、混合设计与贝叶斯借用；FDA 框架、偏倚与可解释性 |
| 13 统计安全性监测案例研究 | <span class="nowrap">221–236</span> | 16 | 不良事件、实验室指标与 DSMB；监测计划、信号检测与案例 |
| 14 贝叶斯动态借用信息与监管考量 | <span class="nowrap">237–247</span> | 11 | 幂先验、MAP 先验、有效样本量；监管接受的条件（原书小节编号 13.1–13.3） |
| 15 贝叶斯最优区间设计（BOIN） | <span class="nowrap">248–273</span> | 26 | 剂量寻找的边界公式、剂量决策表与模拟；15.1–15.2 与 15.3–15.5 两单元 |
| 16 创新临床试验设计中的项目管理 | <span class="nowrap">274–282</span> | 9 | PMBOK 十二原则如何落到创新试验设计；范围、利益相关方、风险与沟通 |

篇幅很不均匀：最短的第 8 章只有 7 页，最长的第 7 章 54 页；第 6、7、15 章合计 **107 页，占正文的 37.9%**（`code/chapter-00.R` 实跑）。**页数不等于难度**：第 8 章的深度学习构造统计量只有 7 页，但需要神经网络的基础；第 16 章的项目管理 9 页，公式很少，却要求你把流程、角色与决策点排清楚。

### 这本书不是什么

- **不是系统教材。** 它不按「假设检验—功效—样本量」的谱系讲，而是按 16 个真实问题组织。同一符号在不同章可能指不同东西（见下文「关于公式与记号」）。
- **不是软件手册。** 书里有 SAS/R 的实现片段（第 7 章附录 A 的 `hce` 包），但重心是方法与案例，不是点按钮。
- **不是监管指南。** 多章讨论 FDA/EMA 互动、预先设定与可解释性；这些是作者观点或领域共识，不是监管条款本身。教程会把三者分开标注。
- **不是数据档案。** 原书没有受试者级数据，只有已发表试验的汇总结果与模拟设定；教程里所有模拟数据都标「教学构造」。
- **不是 16 个互不相干的故事。** 四条主线把它们串起来；方法本身在别的教程里已有系统讲解，这本书回答的是「落地时会遇到什么」。

## 四条主线

| 主线 | 章节 | 页数 | 回答的问题 | 主要代价 |
|---|---|---|---|---|
| 贝叶斯自适应与主方案 | 2、4、14 | 31（11.0%） | 怎样用先验、预测概率与期中调整提高效率？历史信息能借多少？ | I 类错误、先验敏感性、监管可解释性 |
| 终点与分析方法 | 5、6、7、11 | 107（37.9%） | 怎样定义「更好」？复合终点、获胜优势、替代终点与样本量重估如何保持有效性？ | 终点解释、多重性、效率损失 |
| RWD/RWE、数字工具与 AI/ML | 8、9、10、12 | 58（20.6%） | 外部数据、数字测量与机器学习能否进入确证性证据链？ | 偏倚、验证、泛化与监管接受 |
| 早期剂量、安全与运营 | 3、13、15、16 | 68（24.1%） | 剂量怎么找、安全怎么监、行为干预怎么序贯决策、复杂设计怎么管？ | 决策错误、信号漏检、执行复杂度 |

第 1 章是总览（18 页，占 6.4%），不归入四条主线。四条的页数加起来是 282 页，与正文总量吻合。

**每读一讲，问自己：这个案例想省下什么（样本、时间、成本）？它把风险转移到了哪里（I 类错误、偏倚、解释难度）？监管与实施团队为此做了什么准备？** 这三个问题能让 16 章不散。

## 三条学习路径

### 路径 A：完整路径（推荐）

按原书顺序：**00 → 01 → 02 → … → 16**。

节奏是：先看全景与设计谱系（第 1 章），再进入贝叶斯自适应（第 2、4 章），用 SMART 看序贯决策（第 3 章），然后处理样本量重估（第 5–6 章）与全书最长的层级复合终点（第 7 章），再读 AI/ML、数字工具、替代终点与 RWE（第 8–12 章），最后收束到安全监测、动态借用、BOIN 与项目管理（第 13–16 章）。

**第 7 章是枢纽。** 它把「复合终点的定义」「成对比较」「获胜优势」与「样本量计算」放在同一个案例里；附录 A 是全书最完整的方法推导。读透这一章，再看第 11 章的替代终点与第 12 章的外部对照，会容易得多。

### 路径 B：实务最小路径（约 30–50 小时）

目标：能在方案讨论里判断一个创新设计是否站得住，并说出它控制了什么、代价是什么。

**00 → 01 → 02 → 04 → 05 → 07（先读附录 A 的 A.1–A.4）→ 15 → 13 → 16**。

这条路径覆盖：全景（01）、贝叶斯期中监测与删臂（02）、混合框架与历史信息（04）、非盲 SSR（05）、层级复合终点与获胜优势（07）、BOIN（15）、安全监测（13）、项目管理（16）。**这几块是方案评审、DSMB 会议与跨职能启动会里最常出现的组合。**

### 路径 C：方法学深入

目标：理解「为什么能控制错误率、为什么能借信息」，而不只是会套公式。

**00 → 07（附录 A 全部）→ 05 → 02 → 04 → 14 → 08 → 09 → 11 → 15 → 12**。

先读附录 A 的估计、检验与样本量理论，再回头看第 5 章的 SSR 与第 2、4 章的贝叶斯设计，然后进入第 14 章的动态借用、第 8–9 章的机器学习、第 11 章的替代终点、第 15 章的 BOIN 与第 12 章的 RWE。第 3、6、10、13、16 章可以第二遍再读。

### 按工作场景查阅

| 你手头的问题 | 先读 |
|---|---|
| 方案要写贝叶斯期中监测、预测概率或删臂 | 第 2 章；第 4 章 |
| 历史对照能不能借、借多少、怎么和监管沟通 | 第 4、14 章；第 12 章 |
| 样本量估错了，想非盲重估 | 第 5、6 章 |
| 复合终点、COVID 试验、获胜优势、NNT | 第 7 章（先读附录 A 的 A.1–A.4） |
| 可穿戴设备、数字终点、分散式试验 | 第 10 章 |
| 替代终点、加速批准、MRD/PFS | 第 11 章 |
| 外部对照、混合设计、真实世界证据 | 第 12 章；第 14 章 |
| 一期剂量寻找、MTD、DLT | 第 15 章 |
| DSMB、不良事件、实验室信号 | 第 13 章 |
| 行为干预、慢病管理、序贯多次赋值 | 第 3 章 |
| AI/ML 预测 Ⅲ 期、历史数据建模 | 第 8、9 章 |
| 复杂设计延期、跨职能团队、风险管理 | 第 16 章 |

## 每讲的结构

每一讲遵循同一骨架：

| 部分 | 内容 | 用法 |
|---|---|---|
| **学习目标** | 学完能做什么，动词开头、可检验 | 先读，带着问题往下看 |
| **先修检查** | 需要的前置概念，注明在第几讲 | 有不懂的先补，不硬读 |
| **按节讲解** | 对应原书各节，讲清「为什么」 | 主体，配合原书阅读 |
| **教学补充** | 原书没展开的推导或与其他教程的对接 | 明确标注，不混入作者原意 |
| **交互演示** | 可操作的图，先预测再动手 | 建立不动手就得不到的直觉 |
| **案例** | 用原书案例或明确标注的教学构造走一遍 | 跟着算 |
| **练习** | 8–10 题，答案折叠 | 先独立作答，再展开 |
| **英汉术语** | 中英对照 | 读英文文献、写方案时查 |
| **易错点** | 每条说清错在哪、为什么错 | 复习时优先看 |
| **原书问题记录** | 印刷错误、内部不一致、编号问题 | 如实记录，不替原书修正 |
| **复习清单** | 20–25 条自检问题 | 能全部回答才算掌握 |

## 交互图怎么用

这套教程的交互图不是装饰，每一个都对应一个**需要动手才能建立直觉**的概念。用法固定三步：

1. **先预测**：看到图和控件，先想「如果我把这个参数调大，结果会往哪走」。
2. **再操作**：拖动滑块、切换选项，观察变化。
3. **后解释**：用文字说出为什么。说不出来，回去读对应的讲解。

本书的图会反复出现在四个地方：

- **贝叶斯期中决策**（第 2、4、14 章）：预测概率、先验强度、借用权重怎样改变「继续/停止/删臂」；
- **样本量与信息**（第 5、6 章）：条件效能、重估后的样本量与最终检验的代价；
- **复合终点**（第 7、11 章）：获胜优势、NNT、替代终点的验证；
- **剂量与安全**（第 13、15 章）：BOIN 边界、剂量决策与安全信号。

**这些图要观察的不是曲线形状，是「证据如何被重新分配」这件事。**

### 图 0.1　16 章的篇幅与四条主线

```html
<div class="viz" data-viz id="viz-00-map">
  <div class="viz-head">
    <p class="viz-title">图 0.1　16 章的篇幅与四条主线</p>
    <p class="viz-sub">每条横条是一章的印刷页范围（1–282），长度按页数缩放；颜色按四条主线，第 1 章是总览。白色刻度是同一讲内的学习单元边界。原书页码地图的教学重绘，非原书图片。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v0-thread">主线</label>
        <select id="v0-thread">
          <option value="all">全部</option>
          <option value="overview">总览（第 1 章）</option>
          <option value="bayes">贝叶斯自适应与主方案</option>
          <option value="endpoint">终点与分析方法</option>
          <option value="data">RWD/RWE、数字工具与 AI/ML</option>
          <option value="early">早期剂量、安全与运营</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v0-units">学习单元</label>
        <label style="font-weight:400;color:var(--ink-2)"><input type="checkbox" id="v0-units" checked> 显示单元边界</label>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v0-map" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v0-map-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>总览</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>贝叶斯自适应</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>终点与方法</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>数据与 AI</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>早期与运营</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v0-map");
    if (!host || !window.Cases) return;
    var C = window.Cases;
    var sel = document.getElementById("v0-thread");
    var units = document.getElementById("v0-units");
    var read = document.getElementById("v0-map-readout");

    function draw() {
      var chosen = sel.value;
      var chart = new C.Chart(host, {
        height: 560,
        margin: { top: 32, right: 58, bottom: 50, left: 200 },
        xDomain: [0, 292],
        yDomain: [0, 16],
        yGrid: false,
        yTickValues: [],
        xTickValues: [0, 50, 100, 150, 200, 250],
        xFormat: function (v) { return v; },
      });
      chart.setScales().axes();
      chart.text((chart.m.left + chart.W - chart.m.right) / 2, chart.H - 8, "印刷页", { anchor: "middle", color: "var(--ink-3)", size: 12 });

      /* 索引区 */
      chart.rect(283, 0, 9, 16, { color: "var(--ink-3)", opacity: 0.07 });
      chart.text(chart.x(287.5), chart.m.top - 10, "Index 283–292", { anchor: "middle", size: 10, color: "var(--ink-3)" });

      for (var i = 0; i < C.CHAPTERS.length; i++) {
        var c = C.CHAPTERS[i];
        var yb = 16 - (i + 1) + 0.14;
        var cy = chart.y(16 - (i + 1) + 0.5);
        var dim = chosen !== "all" && c.thread !== chosen;
        var op = dim ? 0.16 : 0.96;
        chart.rect(c.start, yb, c.end - c.start + 1, 0.72, { color: C.threadColor(c.thread), opacity: op, radius: 2 });

        if (units.checked && !dim && c.units) {
          for (var u = 0; u < c.units.length; u++) {
            var us = c.units[u].start;
            if (us > c.start) {
              var ux = chart.x(us);
              C.el("line", { x1: ux, x2: ux, y1: chart.y(yb), y2: chart.y(yb + 0.72), stroke: "var(--surface-1)", "stroke-width": 1.8 }, chart.plotG);
            }
          }
        }

        var txColor = dim ? "var(--ink-3)" : "var(--ink-2)";
        chart.text(8, cy, (c.num < 10 ? "0" + c.num : "" + c.num), { size: 12, weight: 700, mono: true, color: dim ? "var(--ink-3)" : "var(--accent)", opacity: dim ? 0.45 : 1 });
        chart.text(34, cy, c.short + " · " + (c.end - c.start + 1) + " pp", { size: 11, color: txColor, opacity: dim ? 0.45 : 1 });
      }

      var arr = chosen === "all" ? C.CHAPTERS : C.CHAPTERS.filter(function (c) { return c.thread === chosen; });
      var pages = arr.reduce(function (s, c) { return s + (c.end - c.start + 1); }, 0);
      var longest = arr.reduce(function (a, c) { return (c.end - c.start) > (a.end - a.start) ? c : a; }, arr[0]);
      var msg = "";
      if (chosen === "all") {
        msg += "全书 <b>16 章</b>、正文 <b>282</b> 页（另 Index 283–292）。最长的是第 <b>7</b> 章 DARE-19：<b>54</b> 页，占正文 <b>19.1%</b>。";
        msg += " 第 6、7、15 章合计 <b>107</b> 页，占正文 <b>37.9%</b>：这三讲要在同一讲内分单元，不要按平均速度硬推。";
      } else {
        msg += "主线「<b>" + C.threadLabel(chosen) + "</b>」：<b>" + arr.length + "</b> 章（" + arr.map(function (c) { return c.num; }).join("、") + "），";
        msg += "合计 <b>" + pages + "</b> 页，占正文 <b>" + (100 * pages / 282).toFixed(1) + "%</b>；最长的是第 <b>" + longest.num + "</b> 章（" + (longest.end - longest.start + 1) + " 页）。";
      }
      if (units.checked) {
        var shown = arr.filter(function (c) { return c.units && c.units.length > 1; });
        if (shown.length) {
          msg += "<br>显示单元边界：" + shown.map(function (c) {
            return "第 " + c.num + " 章 " + c.units.map(function (u) {
              return u.label + "（" + (u.end - u.start + 1) + " 页）";
            }).join(" + ");
          }).join("；") + "。";
        }
      }
      read.innerHTML = msg;
    }

    sel.addEventListener("change", draw);
    units.addEventListener("change", draw);
    document.getElementById("viz-00-map").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **第 7 章有多长。** 它的 54 页几乎等于第 1–4 章的总和（18+9+17+11 = 55 页）。这决定了第 07 讲必须分 7.1、7.2、附录 A 三个单元，而不是一次读完。
2. **三条主线并不等宽。** 终点与方法线 107 页，占正文 37.9%；贝叶斯线只有 31 页，占 11.0%。**页数少不等于不重要**：第 2、4 章的方法密度很高，每一页都有设计决策。
3. **单元边界在哪。** 打开「显示单元边界」后，第 6 章分成 19+6 页（正文 + 附录），第 7 章分成 12+8+29 页（7.1、7.2、附录 A），第 15 章分成 12+13 页。**附录 A 比 7.1 与 7.2 加起来还长**——先读它，正文才读得动。

### 图 0.2　印刷页 ↔ PDF 物理页换算器

```html
<div class="viz" data-viz id="viz-00-page">
  <div class="viz-head">
    <p class="viz-title">图 0.2　印刷页 ↔ PDF 物理页换算器</p>
    <p class="viz-sub">拖动或输入印刷页，图上的红线标出位置，读数给出 PDF 物理页、所在章、译本文件与章内页序。全书偏移恒为 +11；译本标的「原书第 A–B 页」是 PDF 页，不是印刷页。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v0-page-num">印刷页</label>
        <input type="number" id="v0-page-num" min="1" max="292" step="1" value="95">
      </div>
      <div class="ctl">
        <label for="v0-page-range">拖动 <output id="v0-page-out">95</output></label>
        <input type="range" id="v0-page-range" min="1" max="292" step="1" value="95">
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v0-page-fig" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v0-page-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v0-page-fig");
    if (!host || !window.Cases) return;
    var C = window.Cases;
    var num = document.getElementById("v0-page-num");
    var range = document.getElementById("v0-page-range");
    var out = document.getElementById("v0-page-out");
    var read = document.getElementById("v0-page-readout");

    function clampPage(v) {
      v = Math.round(+v);
      if (!isFinite(v)) v = 1;
      return Math.max(1, Math.min(292, v));
    }

    function draw() {
      var page = clampPage(num.value);
      num.value = page;
      range.value = page;
      out.textContent = page;

      var chart = new C.Chart(host, {
        height: 230,
        margin: { top: 34, right: 22, bottom: 46, left: 22 },
        xDomain: [1, 292],
        yDomain: [0, 3],
        yGrid: false,
        yTickValues: [],
        xTickValues: [1, 50, 100, 150, 200, 250, 292],
        xFormat: function (v) { return v; },
      });
      chart.setScales().axes();
      chart.text((chart.m.left + chart.W - chart.m.right) / 2, chart.H - 8, "印刷页", { anchor: "middle", color: "var(--ink-3)", size: 12 });

      var yb = 1.05, hh = 0.78;
      for (var i = 0; i < C.CHAPTERS.length; i++) {
        var c = C.CHAPTERS[i];
        chart.rect(c.start, yb, c.end - c.start + 1, hh, { color: C.threadColor(c.thread), opacity: 0.92, radius: 1 });
        var mid = chart.x((c.start + c.end) / 2);
        var wpx = chart.x(c.end) - chart.x(c.start);
        if (wpx >= 12) chart.text(mid, chart.y(yb + hh / 2), (c.num < 10 ? "0" + c.num : "" + c.num), { anchor: "middle", size: 8.5, weight: 600, color: "var(--surface-1)" });
      }
      chart.rect(283, yb, 10, hh, { color: "var(--ink-3)", opacity: 0.45, radius: 1 });
      chart.text(chart.x(288), chart.y(yb + hh / 2), "索引", { anchor: "middle", size: 9, color: "var(--surface-1)" });

      /* 单元边界 */
      for (var j = 0; j < C.CHAPTERS.length; j++) {
        var cj = C.CHAPTERS[j];
        if (!cj.units) continue;
        for (var u = 0; u < cj.units.length; u++) {
          var us = cj.units[u].start;
          if (us > cj.start) {
            var ux = chart.x(us);
            C.el("line", { x1: ux, x2: ux, y1: chart.y(yb), y2: chart.y(yb + hh), stroke: "var(--surface-1)", "stroke-width": 1.5 }, chart.plotG);
          }
        }
      }

      var px = chart.x(page);
      C.el("line", { x1: px, x2: px, y1: chart.m.top - 6, y2: chart.y(yb) - 5, stroke: "var(--danger)", "stroke-width": 2 }, chart.plotG);
      C.el("path", { d: "M " + (px - 6) + " " + (chart.m.top - 8) + " L " + (px + 6) + " " + (chart.m.top - 8) + " L " + px + " " + (chart.m.top + 1) + " Z", fill: "var(--danger)" }, chart.plotG);
      chart.text(px, chart.m.top - 16, "p." + page, { anchor: "middle", size: 11, weight: 700, color: "var(--danger)" });

      var info = C.chapterAt(page);
      var msg = "";
      if (info && info.kind === "chapter") {
        var ch = info.chapter;
        var tr = 9 + (ch.num - 1);
        msg += "印刷 <b>p." + page + "</b> = PDF 物理页 <b>p." + (page + C.OFFSET) + "</b>；第 <b>" + ch.num + "</b> 章《" + ch.title + "》的第 <b>" + info.pageInChapter + "</b> 页（共 " + info.pages + " 页，印刷 " + ch.start + "–" + ch.end + "）。";
        msg += "<br>译本文件：<b>chapter" + (tr < 10 ? "0" + tr : tr) + ".html</b>；该文件头标『原书第 " + (ch.start + C.OFFSET) + "–" + (ch.end + C.OFFSET) + " 页』——那是 PDF 物理页，换算成印刷页是 " + ch.start + "–" + ch.end + "。";
      } else if (info && info.kind === "index") {
        msg += "印刷 <b>p." + page + "</b> = PDF 物理页 <b>p." + (page + C.OFFSET) + "</b>；这是 <b>Index（索引）</b>的首页之后的第 " + info.pageInChapter + " 页（索引共 " + info.pages + " 页，印刷 283–292）。索引不单独成讲。";
      } else {
        msg += "印刷 p." + page + " 不属于正文或索引；检查输入。";
      }
      msg += "<br><strong>换算方向</strong>：印刷页 <strong>加</strong> 11 得 PDF 页；PDF 页 <strong>减</strong> 11 得印刷页。章首页最上方的大号数字是章号，不是页码——看页脚或运行页眉。";
      read.innerHTML = msg;
    }

    num.addEventListener("input", draw);
    range.addEventListener("input", function () { num.value = range.value; draw(); });
    document.getElementById("viz-00-page").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **偏移是 +11，不是 −11。** 印刷 p.95（第 7 章首页）对应 PDF p.106；印刷 p.274（第 16 章首页）对应 PDF p.285。方向写反，翻页就会差 22 页。
2. **译本文件号与章号错位 8。** 印刷 p.95 在第 7 章，译本却是 `chapter15.html`：`chapter09` 才是第 1 章。图上的读数会直接给出文件号，别按 `chapter + 章号` 推。
3. **索引在 283–292。** 正文到 282 结束；283 起是索引。第 16 章正文结束于 p.282，不要把它算进第 17 章。

> **注意**：这张图只处理「全书恒定偏移」的正文与索引。论文、参考文献、图表所在的 PDF 页仍按同一偏移换算；但如果 PDF 中夹了空白页或扫描页，先看图上的章名与页脚再判断。

## 关于公式与记号

16 章的作者不同，**同一符号在不同章可能指不同东西**。教程不强行统一记号，只保留每章自己的符号，并在首次出现时给英文名。

| 记号 | 常见含义 | 出现在 | 注意 |
|---|---|---|---|
| $\theta$ / $\delta$ | 治疗效应；目标效应 | 第 2、4、5、6 章 | 第 4 章用 $\theta$ 表示效应；第 15 章的 $\delta_1,\delta_2$ 是剂量决策边界，不是治疗效应 |
| $Z$ | 标准化检验统计量 | 第 5、6 章 | 第 8 章的 $Z$ 是深度学习构造的统计量，分布未必是标准正态 |
| $I_k$, $t_k$ | 信息水平、信息分数 | 第 5、6 章 | $t_k$ 是已积累的信息比例，不是日历时间比例 |
| $p$, $\pi$ | 概率、响应率 | 第 2、11、15 章 | 第 2 章用 $\pi$ 表示后验预测概率；第 15 章用 $\pi$ 表示 DLT 概率 |
| OR, HR | 优势比、风险比 | 第 6、11、12 章 | 不要把 OR 当成 RR；生存终点用 HR |
| $W$ / win odds | 获胜优势 | 第 7 章（附录 A） | 与 win ratio 不是同一个量；NNT 由获胜优势换算 |
| NNT | 需治数 | 第 7 章 | 依赖基线风险与终点定义，不能跨试验直接比较 |
| PPoS / PoS | 成功预测概率 | 第 2、4 章 | 依赖先验与假设的效应分布，不是频率派效能 |
| MAP prior, ESS | 最大后验先验、有效样本量 | 第 14 章 | ESS 不是实际样本量，是「先验相当于多少例」的度量 |
| DLT, MTD | 剂量限制毒性、最大耐受剂量 | 第 15 章 | MTD 是决策目标，不等于最优生物学剂量 |
| $\lambda_e$, $\lambda_d$ | BOIN 的升级/降级边界 | 第 15 章 | 与 $\delta_1,\delta_2$ 配套使用 |

**记住一条：读每一章前先看它的符号表或首次定义。** 把上一章的 $\delta$ 带进第 15 章，会把剂量边界当成治疗效应，整个决策表都会读错。

## 关于代码与数据

原书没有受试者级数据，也没有统一的配套软件；部分章给出 SAS/R 片段（第 7 章附录 A 的 `hce` 包、第 8 章的深度学习流程），但教程必须离线可读，不把网络依赖写进讲义。处理原则：

- **只用 R**，不依赖商业软件；East、SAS 只作对照，不要求安装。
- **每一讲配 R 复算脚本**，放在 `code/chapter-NN.R`，用来把该讲的例子跑成数字。
- **交互图在浏览器内用 JavaScript 实时计算**，计算库是 `assets/cases.js`（导出 `window.Cases`）；关键函数用 node 冒烟测试，并与 R 对照。
- **凡依赖未安装包的，要么装、要么手写实现并注明。** 本机 R 4.6.0 的安装情况见 `README.md` 的「环境」一节。
- **绝不伪造输出。** 讲义里写的每个数字，要么来自实际运行，要么明确标注为书中报告值。
- 原书没有受试者级数据，**所有模拟数据都标「教学构造」**，并写清生成参数。

与本书相关、当前**没装**的包：`BART`/`dbarts`（第 9 章）、`BOIN`（第 15 章）、`gsDesign`/`rpact`（第 5–6 章对照）、`torch`/`keras`（第 8 章）、`ordinal`/`hce`/`winratio`（第 7 章）、`smartsurv`（第 3 章）。**装不上就手写**：预测概率、获胜优势、BOIN 边界、两次随机化的均值估计都不长，手写反而更容易看清每一步。手写实现一律注明「本机未安装 X，此处为自写实现」，不冒充原书或原包的结果。

## 学习产出与进度

建议每讲学完后写一份简短笔记：

1. 这个案例**要解决什么问题**（效率、样本、终点、监管、运营？）；
2. 作者用了**什么方法**，它的关键假设是什么；
3. 它的**代价与失效条件**（I 类错误、偏倚、解释难度、实施复杂度）；
4. 练习题中**做错**的题及原因。

进度状态分五档：

| 状态 | 含义 |
|---|---|
| `not_started` | 未开始 |
| `material_ready` | 资料已就绪，尚未学习 |
| `in_progress` | 学习中 |
| `review_needed` | 需要复习 |
| `mastered` | 已掌握（有作答或应用证据） |

**生成资料本身不代表掌握。** 只有你实际作答、应用或讨论之后，状态才会从 `material_ready` 往上走。

## 建议的学习节奏

全书 17 讲（00 + 16 章），按每讲 3–6 小时（含练习）估算，完整学习约需 **51–102 小时**；只算 16 章是 48–96 小时（`code/chapter-00.R` 实跑）。

- **每周 1 讲**：约 17 周，适合工作之余系统学习；
- **每周 2 讲**：约 8.5 周，适合有项目驱动时；
- **只读路径 B（九讲左右）**：约 30–50 小时，三到五周可以读完。

页数不等于难度。正文平均每章 17.6 页，但第 7 章 54 页、第 6 章 27 页、第 15 章 26 页，必须分单元；第 8 章只有 7 页，却需要神经网络基础，建议配合第 9 章的 BART 一起读。第 10、16 章偏定性，不要硬造公式，用清单、决策表与流程图把可操作步骤讲清楚。

## 这套教程是怎么做出来的

为了让内容可核查，说明制作流程：

1. **章节映射**：中文译本有 25 个 HTML 文件，但**只有 16 章正文**。`chapter01.html`–`chapter08.html` 是封面、半扉页、Series Information、扉页、版权页、目录、主编简介、撰稿人名单（PDF 1–11）；`chapter09.html`–`chapter24.html` 是第 1–16 章；`chapter25.html` 是 Index。**HTML 文件编号不是章号：`chapter09.html` 才是第 1 章。**
2. **页码核对**：用 PyMuPDF 逐页提取 PDF 文本，核对每章首页的章号与标题；16 个章首锚点 + 2 个索引锚点全部满足 offset = 11。
3. **中英对照**：以中文译本为底本，遇歧义回查英文原文；公式、表格、图注回查 PDF。
4. **数值核对**：原书给出的例子逐位复算；原书没有数据的论证，构造教学数据并标注。
5. **代码**：R 脚本实际运行，输出原样贴；交互图在浏览器内用 JavaScript 实时计算，并用可手算的小例子与 R 对照。

### 页码偏移：全书 +11

**PDF 物理页 = 印刷页 + 11。全书恒定，章界处不跳变。** 抽样锚点：

| 内容 | 印刷页 | PDF 页 |
|---|---|---|
| 第 1 章首页 | 1 | 12 |
| 第 4 章首页 | 45 | 56 |
| 第 7 章首页 | 95 | 106 |
| 第 11 章首页 | 191 | 202 |
| 第 16 章首页 | 274 | 285 |
| 正文末页 | 282 | 293 |
| Index 首页 | 283 | 294 |
| Index 末页 | 292 | 303 |

完整 18 个锚点与核对方法见 `progress.json` 的 `page_offset`。

**注意**：每章 PDF 首页最上方有一个很大的章号（1、2、3…），章首页又常常没有页脚。朴素地取「页首第一个数字」会把它当印刷页，算出 +23、+46 之类的假偏移。**必须看页脚或运行页眉的页码**；章首页没有页脚时，用相邻页减 11 推算。

### 已核实的译本问题

译本每个文件顶部标注的「原书第 A–B 页」以及标题后缀 `p.N` 都是 **PDF 物理页，不是印刷页**。三个例子：

- `chapter09.html` 标「原书第 12–29 页」→ 第 1 章印刷页 **1–18**；
- `chapter15.html` 标「原书第 106–159 页」→ 第 7 章印刷页 **95–148**；
- `chapter24.html` 标「原书第 285–293 页」→ 第 16 章印刷页 **274–282**。

教程一律用印刷页；这条已记入 `README.md` 的「原书问题记录」。

**覆盖核对**：16 章的 `<span class="pagemark">p.N</span>` 从 PDF 12 到 293 连续，无缺页号；但文件头的「已译 n/n」只统计 HTML 里已有的块，**不代表覆盖整章**。公式、表格、图题仍须回英文 PDF 核对后才能引用。第 6 章 12 张表、第 7 章 13 张表、第 11 章 3 张表、第 15 章 13 张表，引用前必须回 PDF 看原表。

### 原书编号问题

- **第 1 章**：1.4 之后出现两个 `1.5`（「去中心化与多样性」「挑战与机遇」）；「去中心化与多样性」之下还有一个标成 `1.4.2` 的小节（「去中心化与多样性的案例研究」）。
- **第 14 章**：正文小节编号为 `13.1–13.3`，与章号 14 不一致。
- **第 3、4 章的译本目录标题未译**：仍是英文原题，正文有中文标题。教程用正文中文标题。

这三条都按原书保留，在第 01 讲、第 14 讲与 README 的「原书问题记录」中说明；引用时用标题定位，不要用编号硬推。

## 练习

<div class="exercise">
<div class="ex-num">练习 0.1　页数核算</div>
<p>用本讲的表计算：16 章正文一共多少印刷页？第 7 章占正文的百分比是多少？第 6、7、15 章合计多少页、占多少？最短的是哪一章？</p>
<details><summary>展开答案</summary>
<div>
<p>16 章合计 282 页（与 Index 起始页 283 吻合）。第 7 章 54 页，占 54/282 = 19.1%。第 6、7、15 章合计 27+54+26 = 107 页，占 107/282 = 37.9%。最短的是第 8 章，7 页。这些数字由 <code>code/chapter-00.R</code> 实跑得到，并做了 282 = 282 的合计核对。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.2　页码换算</div>
<p>译本 <code>chapter10.html</code> 标「原书第 30–38 页」。这是第几章？印刷页是多少？如果你想看第 6 章 6.5 附录的起始页（PDF 第 98 页），印刷页是第几页？</p>
<details><summary>展开答案</summary>
<div>
<p><code>chapter10.html</code> 是第 2 章（文件号减 8 才是章号，chapter09 才是第 1 章）。它标的 30–38 是 PDF 物理页，对应印刷页 19–27（减 11）。PDF 98 对应印刷页 87，正是第 6 章 6.5 附录的起始页（第 6 章印刷页 68–94）。注意：章首页最上方的大号「2」是章号，不是页码。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.3　文件号与章号</div>
<p>不看映射表，回答：<code>chapter17.html</code> 是原书第几章？<code>chapter24.html</code> 是第几章？<code>chapter01.html</code>–<code>chapter08.html</code> 是什么？<code>chapter25.html</code> 是什么？</p>
<details><summary>展开答案</summary>
<div>
<p><code>chapter17.html</code> 是第 9 章（17 − 8 = 9），印刷页 156–172；<code>chapter24.html</code> 是第 16 章，印刷页 274–282。<code>chapter01</code>–<code>chapter08</code> 是前置材料：封面、半扉页、Series Information、扉页、版权页、目录、主编简介、撰稿人名单（PDF 1–11）。<code>chapter25.html</code> 是 Index（印刷 283–292）。**HTML 文件编号不是章号。**</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.4　主线归类</div>
<p>把第 5、6、7、11 章归入「终点与分析方法」的理由是什么？第 1 章为什么不归入任何一条主线？第 2、4、14 章的共同点是什么？</p>
<details><summary>展开答案</summary>
<div>
<p>第 5、6 章是样本量重估，第 7 章是层级复合终点与获胜优势，第 11 章是替代终点：它们都在回答「怎样定义并分析终点、怎样在期中调整样本量而不破坏有效性」。第 1 章是全书综述，介绍设计谱系、终点、RWD、AI 与挑战，不针对一个方法线，所以单独作为「总览」。第 2、4、14 章的共同点是贝叶斯信息利用：预测概率与删臂（2）、把既往研究信息借入确证性试验（4）、动态借用与监管考量（14）。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.5　第 7 章的三单元</div>
<p>第 7 章 54 页，分 7.1（12 页）、7.2（8 页）、附录 A（29 页），其余 5 页是引言与参考文献。为什么教程建议先读附录 A 再读正文？如果只有两天时间，应该怎么分配？</p>
<details><summary>展开答案</summary>
<div>
<p>附录 A 定义了获胜优势、NNT、假设检验与样本量计算，正文 7.1 与 7.2 的终点定义、成对比较和结果解释都依赖这些定义；先读附录 A 的 A.1–A.4（估计、NNT、检验、效能与样本量），再读 7.1、7.2，最后回附录 A 的 A.5–A.8（并列、校正、软件）。两天分配可按：第一天 7.1 + A.1–A.4，第二天 7.2 + A.5–A.8；不要按页数平均，附录 A 的 29 页里有大量公式与表格，需要慢慢核。剩余的 5 页（引言与参考文献）可以在读正文前先扫一遍。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.6　「已译 n/n」的含义</div>
<p>译本某章文件头写「已译 163/163」，页标从 PDF 79 到 105 连续。能不能据此说「这一章完整、可以只依据译本写讲义」？为什么？</p>
<details><summary>展开答案</summary>
<div>
<p>不能。「已译 n/n」只统计 HTML 里已有的块（段落或块级元素），不等于覆盖整章；公式、表格、图题可能被合并、简化或漏掉。页标连续只能说明页码没有跳号，不能保证每一页的内容都完整。第 6 章有 12 张表、第 7 章 13 张表、第 11 章 3 张表、第 15 章 13 张表，引用前必须回英文 PDF 看原表；重要公式与图注也要回查。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.7　原书编号问题</div>
<p>第 1 章有两个 1.5，还有一个 1.4.2；第 14 章的小节编号是 13.1–13.3。引用这些内容时，应该怎样写才不误导？</p>
<details><summary>展开答案</summary>
<div>
<p>保留原书编号，同时用标题定位，并注明编号问题。例如：「第 1 章 1.5 节『去中心化与多样性』（原书有两个 1.5，按标题区分）」；「第 1 章 1.5 节下的 1.4.2『去中心化与多样性的案例研究』（原书编号如此）」；「第 14 章 13.1 节『贝叶斯动态借用信息概述』（原书小节编号为 13.x，与章号 14 不一致）」。不要自作主张改成 1.6 或 14.1，否则读者按改后的编号回原书会找不到。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.8　缺包对策</div>
<p>你要写第 9 章（BART）与第 15 章（BOIN）。本机没有 <code>BART</code>/<code>dbarts</code> 与 <code>BOIN</code>。应该怎样做才算合格？哪些做法不合格？</p>
<details><summary>展开答案</summary>
<div>
<p>合格：用简化教学实现（例如单树或浅层 BART 代理、手写 BOIN 边界公式与模拟），在讲义中明确写「本机未安装 BART/BOIN，此处为自写实现」，并把能精确复算的书中数字（BOIN 的 δ1/δ2 边界）与自写实现对照；说明代理与真包的差异。不合格：写「运行结果」却没跑；用代理结果冒充原书 BART 或 BOIN 包输出；为了让结果好看改种子；把教学构造数据说成原书数据。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.9　路径选择</div>
<p>你手头正在评审一个用历史对照 + 外部数据支持单臂试验的方案，只有四周时间。选哪条路径？按顺序列出要读的讲次，并说明每一讲解决什么问题。</p>
<details><summary>展开答案</summary>
<div>
<p>路径 B（实务最小）最合适：00 → 01 →（第 12 章）→（第 14 章）→（第 4 章）→（第 7 章 A.1–A.4）→（第 5 章）→（第 13 章）。具体：00 规划与页码；01 全景；12 RWE 外部对照与偏倚；14 动态借用、MAP 先验与 ESS；04 TULIP 2 的混合框架与监管沟通；07 附录 A 的获胜优势与样本量（若用复合终点）；05 SSR 的条件效能（若样本量不确定）；13 安全监测（若单臂试验需要 DSMB）。四周可按每周 2–3 讲，先 12+14，再 04+07，最后 05+13。若时间只够三讲，优先 12、14、04。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.10　进度状态</div>
<p>你已读完第 2 讲并做对 8 道练习，但有一道关于先验选择的题答错了，还没复习。第 2 讲应标什么状态？如果只是打开页面浏览了一遍，又该标什么？</p>
<details><summary>展开答案</summary>
<div>
<p>读完并作答、有一题答错且未复习，可标 <code>in_progress</code> 或 <code>review_needed</code>（取决于你是否计划近期复习）；不能标 <code>mastered</code>，因为还有薄弱点。只打开页面浏览一遍，没有任何作答或应用证据，应保持 <code>material_ready</code>（资料已生成）或 <code>not_started</code>，不能算学习完成。掌握状态必须由实际作答或应用证据支持。</p>
</div>
</details>
</div>

## 英汉术语

| 英文 | 中文 | 一句话 |
|---|---|---|
| complex innovative trial design (CID) | 复杂创新试验设计 | 用主方案、自适应、贝叶斯等方法提高试验效率的设计总称 |
| master protocol | 主方案 | 一个方案下同时评估多个治疗、多个亚人群或多个阶段 |
| umbrella trial | 伞式试验 | 同一疾病下按生物标志物分多个子研究，每个子研究比较不同治疗 |
| basket trial | 篮式试验 | 同一靶点/治疗跨多个疾病或亚型评估 |
| platform trial | 平台试验 | 长期运行、可随数据加入或退出治疗臂的试验结构 |
| Bayesian adaptive design | 贝叶斯自适应设计 | 用后验/预测概率指导期中决策与分配 |
| predictive probability of success (PPoS) | 成功预测概率 | 给定当前数据与先验，未来试验达到成功的概率 |
| response-adaptive randomization | 应答自适应随机化 | 按已观察的应答调整后续分配概率 |
| sequential multiple assignment randomized trial (SMART) | 序贯多次赋值随机试验 | 对同一受试者按应答进行多次随机分配，比较动态治疗方案 |
| dynamic treatment regimen (DTR) | 动态治疗方案 | 根据中间应答决定下一步治疗的一组规则 |
| estimand | 估计目标 | 精确定义要估计的治疗效应，包括人群、变量、处理与汇总方式 |
| hierarchical composite endpoint | 层级复合终点 | 按优先级依次比较多个结局的复合终点 |
| win odds | 获胜优势 | 成对比较中「胜」与「负」的优势比，含并列处理 |
| win ratio | 获胜比 | 成对比较中胜对数与负对数的比，不考虑并列 |
| number needed to treat (NNT) | 需治数 | 预防一例事件需要治疗的人数 |
| surrogate endpoint | 替代终点 | 用短期或易测指标代替临床终点，需验证其代理关系 |
| real-world data (RWD) | 真实世界数据 | 来自常规诊疗、注册、理赔、电子病历等非试验数据 |
| real-world evidence (RWE) | 真实世界证据 | 由 RWD 分析得到的、用于监管或临床决策的证据 |
| external control | 外部对照 | 用试验外的人群作为对照，需处理混杂与偏倚 |
| dynamic borrowing | 动态借用 | 按当前数据与历史数据的一致性调整借用强度 |
| meta-analytic predictive (MAP) prior | 元分析预测先验 | 用历史研究的分层模型构造先验 |
| effective sample size (ESS) | 有效样本量 | 先验或借用信息相当于多少例当前数据 |
| Bayesian optimal interval (BOIN) design | 贝叶斯最优区间设计 | 用升级/降级边界做剂量寻找的设计 |
| dose-limiting toxicity (DLT) | 剂量限制毒性 | 定义剂量是否可耐受的关键毒性事件 |
| maximum tolerated dose (MTD) | 最大耐受剂量 | 剂量寻找的目标剂量，通常是 DLT 率接近目标的那一档 |
| safety monitoring | 安全性监测 | 对不良事件、实验室指标等做持续或定期监查 |
| data safety monitoring board (DSMB) | 数据安全监查委员会 | 独立审阅期中安全与效能数据的小组 |
| digital endpoint | 数字终点 | 由可穿戴设备、传感器或 App 采集的终点 |
| project management body of knowledge (PMBOK) | 项目管理知识体系 | 项目管理协会的指南，第 16 章用其十二原则 |

## 易错点

1. **拿 HTML 文件编号当章号。** 25 个文件 = 8 个前置 + 16 章 + 1 个索引；`chapter09.html` 才是第 1 章。
2. **把译本标的 `p.N` 当印刷页。** 它是 PDF 物理页；印刷页 = PDF 页 − 11。
3. **相信「已译 n/n」等于整章完整。** 它只是块计数；公式、表格、图注必须回 PDF 核对。
4. **把 16 章当统一教材，强行统一记号。** 第 15 章的 $\delta_1,\delta_2$ 是剂量边界，不是治疗效应；第 8 章的 $Z$ 不是标准 Wald 统计量。
5. **把作者观点写成监管要求。** 多章讨论 FDA/EMA 互动，但作者的单位、立场与措辞不等于监管条款。
6. **把教学构造当原书数据。** 原书没有受试者级数据；所有模拟都要标「教学构造，非原书数据」。
7. **以为长章一定难、短章一定容易。** 第 7 章长但结构清楚；第 8 章只有 7 页，却需要神经网络基础。
8. **跳过附录 A 直接读第 7 章正文。** 获胜优势、NNT、检验与样本量的定义都在附录 A，跳过会读不懂正文的比较。
9. **R 包没装却写「运行结果」。** 手写实现要注明「本机未安装 X，此处为自写实现」，不冒充原包输出。
10. **把 `material_ready` 当成 `mastered`。** 生成资料不等于学习完成；掌握要有作答或应用证据。

## 原书问题记录

本讲核对的是元信息与编号，尚未逐章核对正文数值。已记录：

1. **译本页码元信息**：文件头与管理页的「原书第 A–B 页」是 PDF 物理页，不是印刷页（chapter01–25 全部）。
2. **第 1 章编号**：两个 `1.5` 与一个 `1.4.2`（印刷 10–12 附近，`1.4.2` 小节在印刷 11；详见 `progress.json` source_issues #2）。
3. **第 14 章小节编号**：`13.1–13.3`（印刷 237–242 附近；source_issues #3）。
4. **第 3、4 章译本目录标题未译**：正文有中文标题，教程用正文标题（source_issues #4）。
5. **「已译 n/n」是块计数**：不代表整章覆盖；16 章 pagemark 连续，但公式/表/图仍需回 PDF（source_issues #5）。
6. **附录 A 不单独成章**：第 7 章的附录 A 印刷 116–144，随第 07 讲学习（README「原书问题记录」#6）。

正文中的印刷错误、表格不一致、公式编号问题从第 01 讲开始逐条积累，按编号追加到 `README.md` 与 `progress.json`。

## 复习清单

- [ ] 能用一句话说出这本书与系统教材的区别
- [ ] 能说出两位主编与本书的出版信息（2024、CRC Press、Biostatistics Series）
- [ ] 能列出 16 章的标题与印刷页范围
- [ ] 能说出四条主线及每条线包含的章节
- [ ] 能说出第 1 章为什么是总览、不归入四条主线
- [ ] 能说出三个长章（6、7、15）各自的单元划分
- [ ] 能说出第 7 章为什么先读附录 A
- [ ] 能写出 `PDF = 印刷 + 11`，并做三个换算
- [ ] 能说出 25 个译本 HTML 与 16 章正文的对应关系
- [ ] 能说出「已译 n/n」的含义与局限
- [ ] 能说出第 1 章两个 `1.5`、一个 `1.4.2` 与第 14 章 `13.1–13.3` 的处理方式
- [ ] 能说出四条主线各自的「省下什么」与「风险转移到哪里」
- [ ] 能在完整路径、实务路径、方法学路径之间选择
- [ ] 能按工作场景查表定位章节
- [ ] 能说出每讲的固定骨架
- [ ] 能说出交互图的三步用法
- [ ] 能说出本书的三类数字与标注规则
- [ ] 能说出 R 缺包时的对策（以 BART/BOIN 为例）
- [ ] 能说出五档进度的含义
- [ ] 能用 17 讲、每讲 3–6 小时估算学习时间
- [ ] 能说出第 8 章为什么不能因页数少而轻视
- [ ] 能说出第 10、16 章为什么偏定性
- [ ] 能说出下一讲的主题与位置

## 开工前自检

<div class="check">
<div class="check-q"><span class="label">自检 1</span>为什么第 1 章是总览，而不是四条主线中的一条？读它时应该带着什么问题？</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>因为第 1 章不针对某一个方法线，而是把全书要用的设计谱系（主方案、自适应、贝叶斯）、终点与分析（复合终点、替代终点）、RWD/RWE 与 AI/ML 一次铺开，并讨论去中心化、多样性与挑战。它是地图，不是一条路。读它时带着三个问题：这 16 个案例分别属于哪条线？每条线想省下什么、把风险转移到哪里？我自己的工作场景最需要哪一条线？读完再决定从第 2 章还是第 7 章进入。</p></div>
</details></div>
</div>

<div class="check">
<div class="check-q"><span class="label">自检 2</span>为什么第 7 章建议先读附录 A？附录 A 与正文的关系是什么？</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>附录 A 是获胜优势的方法核心：A.1 估计、A.2 NNT、A.3 假设检验、A.4 效能与样本量、A.5 并列、A.6 校正与分层、A.7 相关统计量、A.8 软件实现。正文 7.1 定义层级复合终点与获胜优势，7.2 用 DARE-19 展示设计与结果；两者都依赖附录 A 的成对比较、共享随访期与检验方法。先读 A.1–A.4 建立定义与公式，再读正文，最后回 A.5–A.8 处理并列、分层与实现。附录 A 的 29 页比 7.1 与 7.2 加起来还长，不能当「附带的附录」跳过。</p></div>
</details></div>
</div>

<div class="check">
<div class="check-q"><span class="label">自检 3</span>为什么页码换算是「印刷页 + 11 = PDF 页」，而查译本时又要先减 11？哪一步最容易出错？</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>印刷页是纸书上的页码；PDF 物理页是阅读器里的第几页。全书 PDF 比印刷多 11 页前置材料，所以 PDF = 印刷 + 11。译本文件头抄的是 PDF 页，所以看到「原书第 106–159 页」要先减 11 得印刷 95–148，再按印刷页引用。最容易错的是方向：把 +11 做成 −11，翻页会差 22 页；其次是拿章首页最上方的大号章号当页码。正确做法是看页脚或运行页眉；章首页没有页脚时，用相邻页减 11 推算。</p></div>
</details></div>
</div>

## 开始学习

准备好了就从第 01 讲：复杂创新试验研究进展综述开始（该讲生成后，页底的「下一讲」会直接连过去）。

如果你只想先判断这本书合不合胃口，可以读第 1 章的设计谱系与挑战，再跳到第 7 章的 DARE-19——那是全书方法最完整、也最能看出「案例集」写法的一章。

> **下一讲**：第 1 章　复杂创新试验研究进展综述（待生成）—— 创新试验为什么出现，设计谱系、终点与 RWD/AI 三条技术线，以及全书 16 个案例如何对应四条主线。
