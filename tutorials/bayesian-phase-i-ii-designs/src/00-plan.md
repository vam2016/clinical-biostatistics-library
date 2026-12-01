# 学习规划与工作流

> 这一讲不讲任何一个具体设计，也不推导任何后验公式。它回答四个问题：这本书在讲什么、15 讲怎么排、每一讲怎么用、以及这套教程里的页码、图表与数字是怎么核对的。**先读这一页，再决定从哪一章开始。**
>
> 本书是三位作者（均来自 MD 安德森癌症中心）的**专著**，不是案例集，也不是 Ⅰ–Ⅱ 期设计的全面综述。它有一条很清楚的主张：早期试验应当同时看疗效与毒性，在小型相继队列中用贝叶斯后验做序贯决策。教程顺着这条主张讲，不把 14 章压成一套统一模型，也不把作者的一家之言写成监管指南。

## 学习目标

学完这一讲，你应该能：

1. 用一句话说出这本书的主题：实验性治疗方案首次用于人体时的贝叶斯 Ⅰ–Ⅱ 期设计；
2. 说出“治疗方案（regime）”的五种可能成分：单药剂量、剂量对、两周期剂量、给药方案、（剂量，给药方案）组合；
3. 解释为什么把 Ⅰ 期与 Ⅱ 期分开做会丢失信息，以及合并设计的伦理动机；
4. 列出全书 14 章的标题、印刷页范围与页数，并指出最长与最短的章；
5. 说出教程的五段学习结构，以及每一段回答的核心问题与主要代价；
6. 用“当前数据 → 后验 → 可接受集 → 下一队列决策 → 模拟评估”这条主线复述任一设计；
7. 说出第 4、8 章各约 30 页，为什么仍各只设一讲，以及各讲内如何分学习单元；
8. 用全书恒定的 +15 偏移，在印刷页与 PDF 物理页之间双向换算；
9. 说出 19 个译本 HTML 与 14 章正文的对应关系，不拿文件编号当章号；
10. 说出译本“原书第 A–B 页”元信息的错误，以及“已译 n/n”为什么不等于整章覆盖；
11. 说出三张章末空白页与缺失的 Index 301 的处理方式；
12. 说出本书没有随书 R 代码、EffTox/UAROET/U2OET 是外部程序，以及本机缺包时的对策；
13. 区分“130 张正文图”与“264 个图/图片元素”，并说出逐图重画的规则；
14. 在完整路径、实务路径与方法路径之间做出选择，并按工作场景查表定位章节；
15. 区分五档进度，不把“资料已生成”当成“已掌握”，并能估算全书学习负担。

## 先修检查

这一讲是规划，不需要先修。但后面 14 章会反复用到下面这些概念；哪一项不熟，先补哪一项，不要硬读第 4 章。

| 概念 | 在哪讲过 | 一句话回顾 |
|---|---|---|
| 贝叶斯基础：先验、似然、后验、可信区间 | 《Clinical Trial Design: Bayesian and Frequentist Adaptive Methods》；《Statistical Monitoring of Clinical Trials》相关章 | 后验 $\propto$ 先验 $\times$ 似然；先验与当前数据加权，先验会影响小样本决策 |
| Ⅰ 期剂量寻找：3+3、CRM、MTD、DLT | 《临床试验设计的统计方法》Ⅰ 期部分；《Case Studies in Innovative Clinical Trials》第 15 章（BOIN） | 3+3 按固定规则升降；CRM 用模型后验选剂量；MTD 是决策目标，不是生物学最优剂量 |
| Ⅱ 期设计：Simon 两阶段、响应率、无效性停止 | 《Clinical Trials: A Methodologic Perspective》相关章 | Ⅱ 期通常只看疗效；单臂或随机两阶段，目标是筛掉无效治疗 |
| 生存与事件时间结局 | 《Modelling Survival Data in Medical Research》；《Handbook of Survival Analysis》 | 事件时间看风险集与删失；不要把它当二元结局硬切 |
| 有序与多元结局 | 《An Introduction to Categorical Data Analysis》；《Applied Longitudinal Analysis》 | 有序结局有多个阈值/累积概率；多元结局要建联合分布，不只看边际 |
| 缺失数据与信息性缺失 | 《Clinical Trials with Missing Data》；《Estimands in Clinical Trials》 | MCAR/MAR/MNAR 决定填补是否有效；“退出者=无疗效”通常过保守 |
| 效用与期望效用 | 基础决策理论；本教程第 06 讲会从零讲 | 效用是把不同结局映射成一个数值；期望效用是对后验分布取平均 |
| R 基础 | 任意 R 入门 | 能写脚本、调用 `rbinom`/`pnorm`/`uniroot`、看懂 `data.frame` 即可；本书不要求装 MCMC 包 |

**建议**：如果只做过 Ⅰ 期剂量寻找，先读第 1、2 章，再读第 3 章；不要从第 4 章的 EffTox 公式直接开始。第 1、2 章的语言刻意少用技术术语，是全书的地基。

## 这本书是什么

《Bayesian Designs for Phase I–II Clinical Trials》由 Ying Yuan、Hoang Q. Nguyen、Peter F. Thall 合著，CRC Press / Chapman & Hall/CRC Biostatistics Series 2016 年出版。电子书 ISBN 978-1-4987-0956-9；PDF Version Date 20160309。三位作者均来自德克萨斯大学 MD 安德森癌症中心（Houston, Texas, USA）。

### 一本关于“首次用于人体”的书

前言把主题说得很清楚：本书讨论**实验性治疗方案首次用于人体**时的临床试验设计。一个方案（regime）的成分可以是：

- 单药剂量；
- 两药联合的**剂量对**；
- 同一药物连续**两个周期**中的给药剂量；
- **给药方案**（schedule）；
- （剂量，给药方案）的组合。

方案可以构成给予患者的全部治疗，也可以与固定剂量/方案的其他药物联合，或与手术之类的程序联合。科学目标是**探索、修正，并在理想情况下优化**方案。全书所有设计都针对相继入组的小型队列做**序贯自适应决策**，依据是既往患者极少量方案–结局数据。

伦理动机有两个，缺一不可：

1. 某些方案可能因**过度毒性**而不安全；
2. 某些方案可能在**抗疾病疗效**上无效。

如果不需要同时考虑这两件事，本可以把患者随机分配到各方案，问题会简单得多。Ⅰ–Ⅱ 期设计的全部复杂性，来自这两个结局必须在同一个决策规则里同时出现。

### 作者的写作定位

前言明确划分了阅读难度：

- **第 1、2 章**：写得让非统计学家也能读懂——传统范式为什么错、Ⅰ–Ⅱ 期范式的一般结构。
- **第 3 章**：技术性更强——实践中如何构造先验，并给出“聪明人如何在不知不觉中犯蠢”的例子。
- **第 4–14 章**：具体设计，“满是希腊字母和数学公式”。医生可以只看一般结构，把细节交给统计学家。
- 本书**不是全面综述**：现有文献太大，作者主要讲**自己发展起来的设计**。
- 方法学跑在软件前面：作者呼吁一套完整的模拟/实施软件包，并注明哪些设计有较易用的程序。

### 这本书不是什么

- **不是系统教材。** 它不按“假设检验—功效—样本量”的谱系讲，而是按“设计问题—概率模型—决策规则—运行特性”组织。
- **不是 Ⅰ–Ⅱ 期设计的全集。** 作者明确说不是 survey；很多重要方法（例如 BOIN、mTPI）只在对照处出现，不是本书主线。
- **不是软件手册。** 本书没有随书 R 代码；EffTox、UAROET、U2OET 是 MD 安德森的外部程序，`dfcrm::getprior`/`crm` 是外部 R 包函数。
- **不是监管指南。** 书中讨论设计选择与监管沟通，但作者的单位、立场与措辞不等于监管条款。
- **不是数据档案。** 原书没有受试者级数据；图表多为模拟结果或已发表案例汇总。教程中所有模拟数据都标“教学构造，非原书数据”。

### 全书地图

| 章 | 印刷页 | 页数 | 图/表 | 一句话与主要案例 |
|---|---|---|---|---|
| 1 为什么要开展 Ⅰ–Ⅱ 期试验？ | <span class="nowrap">1–28</span> | 28 | 6/5 | 传统 3+3、MTD 与 CRM；只看毒性、忽略疗效、迟发结局、拓展队列、猜测给药方案、患者异质性的后果 |
| 2 Ⅰ–Ⅱ 期范式 | <span class="nowrap">29–42</span> | 14 | 2/2 | 疗效+毒性、治疗方案与结局、序贯自适应、风险–获益权衡、黏性与自适应随机化、模拟作为设计工具 |
| 3 设定先验 | <span class="nowrap">43–58</span> | 16 | 1/1 | 病态先验、先验有效样本量 ESS、由专家取值反推先验的最小二乘与伪抽样算法（58 为空白页） |
| 4 基于疗效–毒性权衡的设计 | <span class="nowrap">59–88</span> | 30 | 17/6 | EffTox：模型、可接受性、权衡等值线、先验、敏感性、三分/事件时间；AML/MDS 的丙戊酸+伊达比星示例，4.11 的前列腺癌 TTE 示例（88 为空白页） |
| 5 含迟发性结局的设计 | <span class="nowrap">89–104</span> | 16 | 10/1 | 把迟发结局当缺失数据：评价窗口、入组速率、缺失机制、填补；急性白血病与多发性骨髓瘤示例 |
| 6 基于效用的设计 | <span class="nowrap">105–128</span> | 24 | 10/7 | 效用、效用的主观性、序贯决策；DIPG 脑肿瘤放疗剂量优化 |
| 7 个体化剂量探索 | <span class="nowrap">129–148</span> | 20 | 17/6 | 含协变量的 EffToxCovs、PR104 试验、生物标志物与 CPLS 成分、基于生物标志物的剂量探索 |
| 8 药物联合试验 | <span class="nowrap">149–178</span> | 30 | 15/9 | 二维剂量对的二元/有序结局模型、广义连续比与 Aranda–Ordaz 联系、mTOR 抑制剂三药联合、黑色素瘤地西他滨示例、参数化剂量标准化 |
| 9 分子靶向药物的优化 | <span class="nowrap">179–202</span> | 24 | 8/5 | 非单调剂量–疗效；单药、靶向+细胞毒、两种靶向药联合；Royal Marsden 135 例、PI3K/mTOR 淋巴瘤试验 |
| 10 两个周期中的剂量优化 | <span class="nowrap">203–222</span> | 20 | 4/4 | 多周期动态治疗方案、贝叶斯层次潜变量模型、周期 1/2 决策标准、数值示例与模拟 |
| 11 剂量与给药方案的最优化 | <span class="nowrap">223–244</span> | 22 | 7/6 | 方案依赖效应、三分结局与事件时间结局；吉西他滨 + 白消安/美法仑 allosct、auto-SCT 骨髓瘤 |
| 12 处理退出 | <span class="nowrap">245–252</span> | 8 | 6/1 | 疗效信息性缺失、退出过程模型、含退出校正的剂量探索算法；plerixafor 治疗 AML 的模拟 |
| 13 动脉内 tPA 的优化 | <span class="nowrap">253–266</span> | 14 | 13/3 | 卒中快速治疗、剂量–输注时间–疗效/毒性模型、决策标准与试验实施、先验、模拟（266 为空白页） |
| 14 早产儿镇静剂剂量的优化 | <span class="nowrap">267–282</span> | 16 | 14/7 | INSURE、丙泊酚六档剂量、五项有序镇静评估、效用联合结局、先验与模拟 |

正文 14 章合计 **282 页**（含 3 张章末空白页，有正文 **279 页**）；参考文献印刷 283–300（18 页）；原书目录标 Index 301，但 PDF/译本缺索引页；封底 PDF 316。

### 篇幅与五段结构

教程把 14 章分成五段。**这是教学组织，不是原书分部**；原书没有“第几部分”的标题。

| 段 | 章 | 页数 | 占正文 | 图/表 | 回答的问题 | 主要代价 |
|---|---|---|---|---|---|---|
| 基础与动机 | 1–3 | 58 | 20.6% | 9/8 | 传统范式为什么错？Ⅰ–Ⅱ 期设计由哪些要素构成？先验怎么来？ | 先验主观性、建模假设、与临床团队沟通成本 |
| 疗效–毒性权衡的核心 | 4–6 | 70 | 24.8% | 37/14 | 怎样把疗效与毒性放进同一个可接受性与决策规则？迟发结局与效用怎么处理？ | 模型/先验/效用敏感性、计算复杂、结局定义争议 |
| 个体化与联合 | 7–8 | 50 | 17.7% | 32/15 | 患者异质性与生物标志物怎么进入剂量决策？两药/三药联合的二维剂量空间怎么搜？ | 维数灾难、交互作用、样本量、剂量对的可解释性 |
| 靶向、周期与方案 | 9–11 | 66 | 23.4% | 19/15 | 剂量–疗效非单调怎么办？两个周期怎么决策？剂量与给药方案两个维度怎么一起优化？ | 非单调模型、周期依赖、方案维度爆炸 |
| 退出与临床案例 | 12–14 | 38 | 13.5% | 33/11 | 疗效信息性缺失怎么校正？完整的设计怎样落到 tPA 卒中与早产儿镇静？ | 信息性缺失、案例特定的结局定义、外部程序不可得 |
| **合计** | 1–14 | **282** | **100%** | **130/63** | | |

**页数不等于难度。** 最短的第 12 章只有 8 页，却要处理信息性退出与似然校正；第 4、8 章各 30 页，前者是全书方法核心，后者是联合试验的二维模型；第 10 章 20 页，但层次潜变量模型与两周期决策比页数看起来难。第 13、14 章是案例，页数不多，但要把设计逻辑、先验、决策标准与模拟结果连起来。

图也集中在少数章：第 4、7 章各 17 图，第 8 章 15 图，第 14 章 14 图，第 13 章 13 图。**这些图的坐标、轴、图例与数值都要逐图核对**；原书图不能直接拷进教程。

### 主线：五步决策环

把 14 章压成一条线，每一次序贯决策都在走这五步。**这是教程的教学提炼，不是作者在前言里逐字给出的框架**；但每个设计都能放进来。

| 步 | 做什么 | 典型问题 | 哪些章在讲 |
|---|---|---|---|
| 1 当前数据 | 收集已入组患者的方案、$Y_E$、$Y_T$；有些结局还没观察到 | 数据够不够？哪些结局仍在评价窗口内？ | 1、5、12；各章的模拟 |
| 2 后验 | 在概率模型与先验下计算 $p(\theta\mid\mathcal D_n)$ | 模型是否拟合？先验是否过强/过弱？ | 3、4、6、8、10 |
| 3 可接受集 | 用疗效下限、毒性上限、权衡等值线或效用筛出可接受剂量/方案 | 哪些剂量既安全又有效？没有可接受剂量时怎么办？ | 2、4、6、7、8、9、11 |
| 4 下一队列决策 | 在可接受集中选最优；有时用自适应随机化；必要时停止 | 选最高效用还是随机分配？要不要等迟发结局？ | 2、4、5、7、10、12 |
| 5 模拟评估 | 在多个真值情景下模拟整个试验，计算运行特性 | 正确选择率、平均样本量、毒性/疗效暴露、提前停止率、试验时长 | 全书各章的 Simulation 节 |

**每一步都可能失败。** 模型错了，后验会自信地错；先验过强，早期数据拉不回来；可接受性界值定得太松，设计会选中过毒剂量；决策规则太贪心，会“黏”在一个早期看起来好的剂量上；模拟情景不覆盖真实不确定性，运行特性就是纸面数字。

> **记住这条主线**：当前数据 → 后验 → 可接受剂量/方案集 → 下一队列决策 → 模拟评估。后面每一讲都会回到它；不要逐章堆公式而丢掉这条线。

## 三条学习路径

### 路径 A：完整路径（推荐）

按原书顺序：**00 → 01 → 02 → … → 14**。

节奏是：先看传统范式为什么错（第 1 章），再建立 Ⅰ–Ⅱ 期范式（第 2 章），把先验校准好（第 3 章）；然后用第 4–6 章打核心（EffTox、迟发结局、效用）；第 7–8 章进入个体化与联合；第 9–11 章处理靶向药、两周期、剂量–方案；第 12–14 章用退出与两个临床案例收束。

**第 4 章是枢纽。** EffTox 的模型、可接受性标准与权衡等值线，后面第 5–14 章反复借用或扩展；读透第 4 章，第 5 章的缺失数据、第 6 章的效用、第 7 章的协变量都会容易得多。

### 路径 B：实务设计路径（约 30–50 小时）

目标：能在一个具体的 Ⅰ–Ⅱ 期方案讨论里判断设计是否站得住，并说出它控制了什么、代价是什么。

**00 → 01 → 02 → 03 → 04 → 05 → 06 → 12 → 14**（如果做联合试验，插入 08；如果做生物标志物，插入 07）。

这条路径覆盖：传统范式的问题（01）、Ⅰ–Ⅱ 期范式（02）、先验校准（03）、EffTox（04）、迟发结局（05）、效用（06）、退出（12）、完整案例（14）。**这几块是单药 Ⅰ–Ⅱ 期方案评审里最常见的组合。**

### 路径 C：方法学深入

目标：理解“为什么能控制决策错误、为什么后验会这样走”，而不只是会套决策规则。

**00 → 01 → 03 → 04 → 06 → 07 → 08 → 10 → 11 → 13 → 14**。

先读先验与 EffTox，再读效用、协变量、联合、周期、方案，最后用 tPA 与早产儿案例检验。第 2、5、9、12 章可以第二遍再读；第 2 章的概念在路径 A 里已经打过底。

### 按工作场景查阅

| 你手头的问题 | 先读 |
|---|---|
| 方案要写 Ⅰ–Ⅱ 期合并设计、疗效–毒性权衡 | 第 2、4 章；需要效用时第 6 章 |
| 先验怎么设、专家取值怎么变成先验、ESS 怎么校准 | 第 3 章 |
| 疗效要等几个月、患者可能在评价前退出 | 第 5、12 章 |
| 患者有生物标志物、想做个体化剂量 | 第 7 章 |
| 两药/三药联合、剂量对怎么搜 | 第 8 章 |
| 靶向药、剂量–疗效非单调或平台 | 第 9 章 |
| 治疗分两个周期、每周期都要决策 | 第 10 章 |
| 剂量与给药方案两个维度一起优化 | 第 11 章 |
| 卒中、tPA、输注时间 | 第 13 章 |
| 早产儿、INSURE、丙泊酚镇静 | 第 14 章 |
| 传统 3+3/CRM 为什么不够 | 第 1 章 |

## 每讲的结构

每一讲遵循同一骨架：

| 部分 | 内容 | 用法 |
|---|---|---|
| **学习目标** | 学完能做什么，动词开头、可检验 | 先读，带着问题往下看 |
| **先修检查** | 需要的前置概念，注明在第几讲 | 有不懂的先补，不硬读 |
| **按节讲解** | 对应原书各节，讲清“为什么” | 主体，配合原书阅读 |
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

1. **先预测**：看到图和控件，先想“如果我把这个参数调大，结果会往哪走”。
2. **再操作**：拖动滑块、切换选项，观察变化。
3. **后解释**：用文字说出为什么。说不出来，回去读对应的讲解。

本书的图会反复出现在四个地方：

- **疗效–毒性权衡**（第 2、4、6 章）：可接受性边界、权衡等值线、效用怎样改变“选哪个剂量”；
- **迟发与缺失**（第 5、12 章）：评价窗口、入组速率、填补与退出怎样改变后验；
- **个体化与联合**（第 7、8 章）：协变量、二维剂量对、有序结局；
- **周期、方案与案例**（第 9–14 章）：非单调曲线、两周期决策、剂量–方案矩阵、tPA 与早产儿。

**这些图要观察的不是曲线形状，是“证据如何被重新分配”这件事。**

### 图 0.1　14 章的篇幅与五段结构

```html
<div class="viz" data-viz id="viz-00-map">
  <div class="viz-head">
    <p class="viz-title">图 0.1　14 章的篇幅与五段结构</p>
    <p class="viz-sub">每条横条是一章的印刷页范围（1–282），长度按页数缩放；颜色按教程的五段结构。灰色区是参考文献 283–300，红色虚线标出章末空白页。原书页码地图的教学重绘，非原书图片。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v0-part">只看某一段</label>
        <select id="v0-part">
          <option value="all">全部</option>
          <option value="foundation">基础与动机（第 1–3 章）</option>
          <option value="core">疗效–毒性权衡的核心（第 4–6 章）</option>
          <option value="personalized">个体化与联合（第 7–8 章）</option>
          <option value="optimize">靶向、周期与方案（第 9–11 章）</option>
          <option value="cases">退出与临床案例（第 12–14 章）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v0-labels">右侧标签</label>
        <select id="v0-labels">
          <option value="pages">章名与页数</option>
          <option value="figs">图/表数量</option>
        </select>
      </div>
      <div class="ctl">
        <label style="font-weight:400;color:var(--ink-2)"><input type="checkbox" id="v0-blank" checked> 显示章末空白页</label>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v0-map" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v0-map-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>基础</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>权衡核心</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>个体化</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>优化</span>
      <span class="item"><span class="swatch" style="background:var(--series-5)"></span>案例</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3);opacity:.25"></span>参考文献</span>
      <span class="item"><span class="swatch" style="background:var(--danger);opacity:.55"></span>红色虚线 = 空白页 58 / 88 / 266</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v0-map");
    if (!host || !window.Phase12) return;
    var P = window.Phase12;
    var sel = document.getElementById("v0-part");
    var labels = document.getElementById("v0-labels");
    var blank = document.getElementById("v0-blank");
    var read = document.getElementById("v0-map-readout");
    var blanks = [58, 88, 266];

    function draw() {
      var chosen = sel.value;
      var chart = new P.Chart(host, {
        height: 560,
        margin: { top: 34, right: 58, bottom: 50, left: 200 },
        xDomain: [0, 304],
        yDomain: [0, 14],
        yGrid: false,
        yTickValues: [],
        xTickValues: [0, 50, 100, 150, 200, 250, 300],
        xFormat: function (v) { return v; },
      });
      chart.setScales().axes();
      chart.text((chart.m.left + chart.W - chart.m.right) / 2, chart.H - 8, "印刷页", { anchor: "middle", color: "var(--ink-3)", size: 12 });

      /* 参考文献区 */
      chart.rect(283, 0, 18, 14, { color: "var(--ink-3)", opacity: 0.10, radius: 0 });
      chart.text(chart.x(292), chart.y(7), "参考文献", { anchor: "middle", size: 9, color: "var(--ink-3)" });

      /* Index 301 缺页 */
      chart.rect(301, 0, 1.6, 14, { color: "var(--danger)", opacity: 0.16, radius: 1, stroke: "var(--danger)", strokeWidth: 0.8 });
      chart.text(chart.x(303) - 2, chart.m.top - 12, "Index 301 缺", { anchor: "end", size: 9, color: "var(--danger)" });

      /* 章末空白页：贯穿全图的红色虚线 */
      if (blank.checked) {
        for (var b = 0; b < blanks.length; b++) {
          var bx = chart.x(blanks[b] + 0.5);
          P.el("line", {
            x1: bx, x2: bx, y1: chart.m.top, y2: chart.H - chart.m.bottom,
            stroke: "var(--danger)", "stroke-width": 1, "stroke-dasharray": "3 4", opacity: 0.55,
          }, chart.plotG);
        }
      }

      for (var i = 0; i < P.CHAPTERS.length; i++) {
        var c = P.CHAPTERS[i];
        var yb = 14 - (i + 1) + 0.14;
        var cy = chart.y(14 - (i + 1) + 0.5);
        var dim = chosen !== "all" && c.part !== chosen;
        var op = dim ? 0.15 : 0.95;
        chart.rect(c.start, yb, c.end - c.start + 1, 0.72, { color: P.partColor(c.part), opacity: op, radius: 2 });

        var num = (c.num < 10 ? "0" : "") + c.num;
        chart.text(8, cy, num, { size: 12, weight: 700, mono: true, color: dim ? "var(--ink-3)" : "var(--accent)", opacity: dim ? 0.45 : 1 });
        var lab = labels.value === "figs"
          ? (c.figures + " 图 / " + c.tables + " 表")
          : (c.short + " · " + (c.end - c.start + 1) + " pp");
        chart.text(34, cy, lab, { size: 10.5, color: dim ? "var(--ink-3)" : "var(--ink-2)", opacity: dim ? 0.45 : 1 });
      }

      var arr = chosen === "all" ? P.CHAPTERS : P.CHAPTERS.filter(function (c) { return c.part === chosen; });
      var pages = arr.reduce(function (s, c) { return s + (c.end - c.start + 1); }, 0);
      var figs = arr.reduce(function (s, c) { return s + c.figures; }, 0);
      var tabs = arr.reduce(function (s, c) { return s + c.tables; }, 0);
      var longest = arr.reduce(function (a, c) { return (c.end - c.start) > (a.end - a.start) ? c : a; }, arr[0]);
      var shortest = arr.reduce(function (a, c) { return (c.end - c.start) < (a.end - a.start) ? c : a; }, arr[0]);
      var msg = "";
      if (chosen === "all") {
        msg += "全书 <b>14 章</b>、正文 <b>282</b> 页（含 3 张章末空白页，有正文 <b>279</b> 页）。最长的是第 <b>4、8</b> 章，各 <b>30</b> 页；最短的是第 <b>12</b> 章，<b>8</b> 页。";
        msg += "<br>五段：基础 <b>58</b> 页（20.6%）、权衡核心 <b>70</b> 页（24.8%）、个体化 <b>50</b> 页（17.7%）、优化 <b>66</b> 页（23.4%）、案例 <b>38</b> 页（13.5%）。";
      } else {
        msg += "这一段是「<b>" + P.partLabel(chosen) + "</b>」：<b>" + arr.length + "</b> 章（" + arr.map(function (c) { return c.num; }).join("、") + "），";
        msg += "合计 <b>" + pages + "</b> 页，占正文 <b>" + (100 * pages / 282).toFixed(1) + "%</b>；图 <b>" + figs + "</b>、表 <b>" + tabs + "</b>。";
        msg += "<br>最长的是第 <b>" + longest.num + "</b> 章（" + (longest.end - longest.start + 1) + " 页）；最短的是第 <b>" + shortest.num + "</b> 章（" + (shortest.end - shortest.start + 1) + " 页）。";
      }
      if (blank.checked) {
        msg += "<br><b>章末空白页</b>：第 3 章印刷 58、第 4 章印刷 88、第 13 章印刷 266（PDF 73、103、281）。它们计入章范围，但没有正文。";
      }
      read.innerHTML = msg;
    }

    sel.addEventListener("change", draw);
    labels.addEventListener("change", draw);
    blank.addEventListener("change", draw);
    document.getElementById("viz-00-map").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **第 4 章与第 8 章各 30 页，几乎一样长。** 第 4 章是 EffTox 的方法核心，第 8 章是联合试验的二维模型；两章都要在同一讲内分两个单元，不要按平均速度硬推。
2. **五段并不等宽。** 权衡核心 70 页、优化 66 页、基础 58 页、个体化 50 页、案例 38 页。**页数少不等于简单**：第 12 章 8 页，却要处理信息性退出；第 13 章 14 页，却有两个结局、剂量与输注时间两个维度。
3. **红色虚线标出三张空白页。** 印刷 58、88、266 分别是第 3、4、13 章的章末空白页。看到译本页标跳号时，先确认是不是这三页，不要当缺页。

### 图 0.2　印刷页 ↔ PDF 物理页换算器

```html
<div class="viz" data-viz id="viz-00-page">
  <div class="viz-head">
    <p class="viz-title">图 0.2　印刷页 ↔ PDF 物理页换算器</p>
    <p class="viz-sub">拖动或输入印刷页，图上的红线标出位置，读数给出 PDF 物理页、所在章、译本文件与文件头的页标。全书偏移恒为 +15；译本标的「原书第 A–B 页」是 PDF 页，不是印刷页。PDF 1–15 是前置材料，图上无法定位，读数栏会单独说明。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v0-page-num">印刷页</label>
        <input type="number" id="v0-page-num" min="1" max="301" step="1" value="59">
      </div>
      <div class="ctl">
        <label for="v0-pdf-num">PDF 物理页</label>
        <input type="number" id="v0-pdf-num" min="1" max="316" step="1" value="74">
      </div>
      <div class="ctl">
        <label for="v0-page-range">拖动 <output id="v0-page-out">59</output></label>
        <input type="range" id="v0-page-range" min="1" max="301" step="1" value="59">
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
    if (!host || !window.Phase12) return;
    var P = window.Phase12;
    var num = document.getElementById("v0-page-num");
    var pdf = document.getElementById("v0-pdf-num");
    var range = document.getElementById("v0-page-range");
    var out = document.getElementById("v0-page-out");
    var read = document.getElementById("v0-page-readout");

    function clamp(v, lo, hi) {
      v = Math.round(+v);
      if (!isFinite(v)) v = lo;
      return Math.max(lo, Math.min(hi, v));
    }

    function draw(page) {
      page = clamp(page, 1, 301);
      range.value = page;
      out.textContent = page;

      var chart = new P.Chart(host, {
        height: 250,
        margin: { top: 38, right: 22, bottom: 46, left: 22 },
        xDomain: [0, 303],
        yDomain: [0, 3],
        yGrid: false,
        yTickValues: [],
        xTickValues: [0, 50, 100, 150, 200, 250, 300],
        xFormat: function (v) { return v; },
      });
      chart.setScales().axes();
      chart.text((chart.m.left + chart.W - chart.m.right) / 2, chart.H - 8, "印刷页", { anchor: "middle", color: "var(--ink-3)", size: 12 });

      var yb = 1.05, hh = 0.78;
      for (var i = 0; i < P.CHAPTERS.length; i++) {
        var c = P.CHAPTERS[i];
        chart.rect(c.start, yb, c.end - c.start + 1, hh, { color: P.partColor(c.part), opacity: 0.92, radius: 1 });
        var mid = chart.x((c.start + c.end) / 2);
        var wpx = chart.x(c.end) - chart.x(c.start);
        if (wpx >= 12) chart.text(mid, chart.y(yb + hh / 2), (c.num < 10 ? "0" : "") + c.num, { anchor: "middle", size: 8.5, weight: 600, color: "var(--surface-1)" });
      }
      chart.rect(283, yb, 18, hh, { color: "var(--ink-3)", opacity: 0.45, radius: 1 });
      chart.text(chart.x(292), chart.y(0.55), "参考文献", { anchor: "middle", size: 8.5, color: "var(--ink-3)" });
      chart.rect(301, yb, 1.6, hh, { color: "var(--danger)", opacity: 0.18, radius: 1, stroke: "var(--danger)", strokeWidth: 0.8 });
      if (page < 290) chart.text(chart.x(303) - 2, chart.m.top - 12, "Index 301 缺", { anchor: "end", size: 8.5, color: "var(--danger)" });

      var px = chart.x(page);
      P.el("line", { x1: px, x2: px, y1: chart.m.top - 6, y2: chart.y(yb) - 5, stroke: "var(--danger)", "stroke-width": 2 }, chart.plotG);
      P.el("path", { d: "M " + (px - 6) + " " + (chart.m.top - 8) + " L " + (px + 6) + " " + (chart.m.top - 8) + " L " + px + " " + (chart.m.top + 1) + " Z", fill: "var(--danger)" }, chart.plotG);
      chart.text(px, chart.m.top - 16, "p." + page, { anchor: "middle", size: 11, weight: 700, color: "var(--danger)" });

      var info = P.chapterAt(page);
      var msg = "";
      if (info && info.kind === "chapter") {
        var ch = info.chapter;
        var pdfPage = page + P.OFFSET;
        msg += "印刷 <b>p." + page + "</b> = PDF 物理页 <b>p." + pdfPage + "</b>；第 <b>" + ch.num + "</b> 章《" + ch.title + "》的第 <b>" + info.pageInChapter + "</b> 页（共 " + info.pages + " 页，印刷 " + ch.start + "–" + ch.end + "）。";
        msg += "<br>译本文件：<b>" + ch.translation + "</b>；该文件头标『原书第 " + (ch.start + P.OFFSET) + "–" + (ch.end + P.OFFSET) + " 页』——那是 PDF 物理页，换算成印刷页是 " + ch.start + "–" + ch.end + "。";
        if (info.blank) msg += "<br><b>注意</b>：这一页是章末空白页，没有正文。";
      } else if (info && info.kind === "bibliography") {
        msg += "印刷 <b>p." + page + "</b> = PDF 物理页 <b>p." + (page + P.OFFSET) + "</b>；这是<b>参考文献</b>的第 " + info.pageInChapter + " 页（共 " + info.pages + " 页，印刷 283–300）。";
        msg += "<br>译本文件：<b>chapter18.html</b>；文件头标『原书第 298–315 页』——那是 PDF 物理页。";
      } else if (info && info.kind === "index_missing") {
        msg += "印刷 <b>p.301</b> 是原书目录标出的 <b>Index</b> 首页；但 PDF 在印刷 300 的参考文献后直接结束于封底（PDF 316），<b>索引页缺失</b>，译本也没有索引。";
        msg += "<br>不要把 301 当正文；引用时写『原书目录有 Index 301，PDF/译本缺该页』。";
      } else {
        msg += "印刷 p." + page + " 不属于正文、参考文献或索引；检查输入。";
      }
      msg += "<br><strong>换算方向</strong>：印刷页 <strong>加</strong> 15 得 PDF 页；PDF 页 <strong>减</strong> 15 得印刷页。章首页最上方的大号数字是章号，不是页码——看页脚或运行页眉。";
      read.innerHTML = msg;
    }

    function fromPdf(p) {
      p = clamp(p, 1, 316);
      var page = p >= 16 && p <= 315 ? p - P.OFFSET : null;
      var info = "";
      if (p <= 8) {
        var fm = P.frontMatterAt(p);
        info = "PDF p." + p + " 是<b>前置材料</b>：" + (fm ? fm.label : "封面/扉页") + "；没有印刷页码。译本文件：<b>chapter01.html</b>。";
      } else if (p === 9) {
        info = "PDF p.9 是<b>空白页</b>；没有印刷页码。";
      } else if (p <= 13) {
        info = "PDF p." + p + " 是<b>目录</b>（印刷 ix–xii）；译本文件：<b>chapter02.html</b>。";
      } else if (p <= 15) {
        info = "PDF p." + p + " 是<b>前言</b>（印刷 xiii–xiv）；译本文件：<b>chapter03.html</b>。";
      } else if (p === 316) {
        info = "PDF p.316 是<b>封底</b>，没有印刷页码；译本文件：<b>chapter19.html</b>。Index 301 缺失。";
        page = 301;
      } else {
        info = "";
      }
      num.value = page === null ? "" : page;
      if (page !== null) {
        range.value = page;
        out.textContent = page;
        draw(page);
      } else {
        read.innerHTML = info;
      }
    }

    num.addEventListener("input", function () {
      var page = clamp(num.value, 1, 301);
      num.value = page;
      pdf.value = page <= 300 ? page + 15 : "";
      draw(page);
    });
    range.addEventListener("input", function () {
      num.value = range.value;
      pdf.value = +range.value <= 300 ? +range.value + 15 : "";
      draw(+range.value);
    });
    pdf.addEventListener("input", function () {
      fromPdf(pdf.value);
    });
    document.getElementById("viz-00-page").__redraw = function () { draw(+num.value || 1); };
    draw(59);
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **偏移是 +15，不是 −15。** 印刷 p.59（第 4 章首页）对应 PDF p.74；印刷 p.283（参考文献首页）对应 PDF p.298；印刷 p.300 对应 PDF p.315。方向写反，翻页会差 30 页。
2. **译本文件号与章号错位 3。** 印刷 p.59 在第 4 章，译本却是 `chapter07.html`：`chapter04` 才是第 1 章，`chapter17` 是第 14 章。图上的读数会直接给出文件号，别按 `chapter + 章号` 推。
3. **301 不是一个可换算的印刷页。** 原书目录标 Index 301，但 PDF 316 是封底；索引页缺失。看到 301 时，回答“缺页”，不要把它加 15 当成 PDF 316。

> **注意**：这张图只处理“全书恒定偏移”的正文、参考文献与索引标注。PDF 1–15 是前置材料，没有印刷页码；PDF 316 是封底。若 PDF 中夹了空白页，先看图上的章名与页脚再判断。

## 关于公式与记号

本书是专著，不是 14 位作者的案例集，记号比案例集统一；但**同一符号在不同章仍可能指不同东西**。教程保留每章自己的符号，在首次出现时给英文名。

| 记号 | 常见含义 | 出现在 | 注意 |
|---|---|---|---|
| $x$, $d_j$ | 剂量；标准化剂量或实际剂量 | 1–14 | $x$ 常是标准化剂量，$d_j$ 是第 $j$ 个实际剂量；看该章定义 |
| $\rho$ | 治疗方案（regime） | 2、10、11 | 可以是单药、剂量对、两周期剂量、给药方案；不是单个剂量 |
| $d=(d_1,d_2)$ | 联合试验的剂量对 | 8 | 两个药物的剂量同时变，不是两个独立单药 |
| $Y_E$, $Y_T$ | 疗效、毒性结局 | 4–14 | 可以是二元、有序或事件时间；不要默认都是 0/1 |
| $\pi_E$, $\pi_T$ | 疗效/毒性概率 | 4–14 | 通常是剂量或方案的函数，不是常数 |
| $\pi_T^*$ | 目标毒性概率 | 1、3 | 是设计目标，不是观测到的毒性率 |
| $\underline{\pi}_E$, $\overline{\pi}_T$ | 疗效下限、毒性上限 | 4–14 | 由医生按疾病与标准治疗设定，不是统计显著性阈值 |
| $\theta$ | 模型参数向量 | 3–14 | 维数与含义随模型变；不要跨章套用 |
| $U(y_E,y_T)$ | 效用 | 6、10、14 | 效用是主观的，必须做敏感性分析 |
| $\mathrm{ESS}$ | 先验有效样本量 | 3–4 | 不是实际受试者数，是先验“相当于多少例”的度量 |
| $Q_E$, $Q_T$ | 结局评价窗口 | 5、12 | 与入组速率共同决定“迟发”是否成为问题 |
| $Z$ | 协变量/生物标志物 | 7、9 | 可能是多个生物标志物或降维后的成分 |
| $\mathcal D_n$ | 当前数据 | 全书 | 包含已观察与未观察结局；未观察部分要建模或填补 |

**记住一条：读每一章前先看它的符号表或首次定义。** 把第 4 章的 $\theta$ 带进第 10 章的层次模型，或把第 6 章的 $U$ 当成第 4 章的权衡值，整个决策规则都会读错。

## 关于代码与数据

原书没有受试者级数据，也没有随书 R 代码；部分设计指向外部程序。处理原则：

- **只用 R**，不依赖商业软件；East、SAS 只作对照，不要求安装。
- **每一讲配 R 复算脚本**，放在 `code/chapter-NN.R`，用来把该讲的例子跑成数字。
- **交互图在浏览器内用 JavaScript 实时计算**，计算库是 `assets/phase12.js`（导出 `window.Phase12`）；关键函数用 node 冒烟测试，并与 R 对照。
- **凡依赖未安装包的，要么装、要么手写实现并注明。** 本机 R 4.6.0 的安装情况见 `README.md` 的「环境」一节。
- **绝不伪造输出。** 讲义里写的每个数字，要么来自实际运行，要么明确标注为书中报告值。
- 原书没有受试者级数据，**所有模拟数据都标「教学构造」**，并写清生成参数。

本书会用到的包与程序，**本机未装**：

| 包或程序 | 用在哪 | 对策 |
|---|---|---|
| `dfcrm` | 第 3 章先验校准（`getprior`）；第 13 章 CRM | 用 base R 重写最小二乘与伪抽样教学版，标注“不是 dfcrm 输出” |
| `BOIN` | 作为 Ⅰ 期对照提及，不是本书主线 | 手写边界公式与模拟，不冒充 BOIN 包输出 |
| `bcrm` / `crmPack` | 第 1、3 章 CRM 对照 | 手写 CRM 骨架与网格后验，明确标注教学近似 |
| `rstan` / `rjags` / `runjags` | 第 8 章双变量模型、第 10 章层次模型等 | 网格积分、重要性采样或简化 MCMC 手写；明确标注教学近似 |
| EffTox / UAROET / U2OET | 第 4、6、7 章及后续设计 | 外部程序不可得；按书中模型手写决策规则与模拟，不冒充原程序 |

**手写不是降级，而是把每一步摊开。** 例如 EffTox 的后验在剂量数不多时可以网格积分；CRM 的后验是一维的；BOIN 边界有闭式公式。手写反而更容易看清“当前数据怎样变成下一队列决策”。

## 页码与译本

### 19 个译本 HTML 与 14 章正文

| 译本文件 | 内容 | PDF 物理页 | 印刷页 |
|---|---|---|---|
| `chapter01.html` | 封面、扉页、丛书信息、版权页、献词 | 1–8 | 无 |
| `chapter02.html` | 目录 | 10–13 | ix–xii |
| `chapter03.html` | 前言 | 14–15 | xiii–xiv |
| `chapter04.html` | 第 1 章 | 16–43 | 1–28 |
| `chapter05.html` | 第 2 章 | 44–57 | 29–42 |
| `chapter06.html` | 第 3 章 | 58–73 | 43–58（58 空白） |
| `chapter07.html` | 第 4 章 | 74–103 | 59–88（88 空白） |
| `chapter08.html` | 第 5 章 | 104–119 | 89–104 |
| `chapter09.html` | 第 6 章 | 120–143 | 105–128 |
| `chapter10.html` | 第 7 章 | 144–163 | 129–148 |
| `chapter11.html` | 第 8 章 | 164–193 | 149–178 |
| `chapter12.html` | 第 9 章 | 194–217 | 179–202 |
| `chapter13.html` | 第 10 章 | 218–237 | 203–222 |
| `chapter14.html` | 第 11 章 | 238–259 | 223–244 |
| `chapter15.html` | 第 12 章 | 260–267 | 245–252 |
| `chapter16.html` | 第 13 章 | 268–281 | 253–266（266 空白） |
| `chapter17.html` | 第 14 章 | 282–297 | 267–282 |
| `chapter18.html` | 参考文献 | 298–315 | 283–300 |
| `chapter19.html` | 封底 | 316 | 无 |

**19 个文件不是 19 章。** 正文只有 14 章；`chapter04`–`chapter17` 才是第 1–14 章。`chapter01`–`chapter03` 是前置，`chapter18` 是参考文献，`chapter19` 是封底。

### 页码偏移：全书 +15

**PDF 物理页 = 印刷页 + 15。全书恒定，章界处不跳变。**

| 内容 | 印刷页 | PDF 页 |
|---|---|---|
| 第 1 章首页 | 1 | 16 |
| 第 2 章首页 | 29 | 44 |
| 第 3 章首页 | 43 | 58 |
| 第 4 章首页 | 59 | 74 |
| 第 5 章首页 | 89 | 104 |
| 第 6 章首页 | 105 | 120 |
| 第 7 章首页 | 129 | 144 |
| 第 8 章首页 | 149 | 164 |
| 第 9 章首页 | 179 | 194 |
| 第 10 章首页 | 203 | 218 |
| 第 11 章首页 | 223 | 238 |
| 第 12 章首页 | 245 | 260 |
| 第 13 章首页 | 253 | 268 |
| 第 14 章首页 | 267 | 282 |
| 参考文献首页 | 283 | 298 |
| 参考文献末页 | 300 | 315 |

完整 16 个锚点与核对方法见 `progress.json` 的 `page_offset`。**坑**：每章 PDF 首页最上方有一个很大的章号（1、2、3…），章首页又常常没有页脚。朴素地取“页首第一个数字”会把它当印刷页，算出 +18、+26 之类的假偏移。**必须看页脚或运行页眉的页码**；章首页没有页脚时，用相邻页减 15 推算。

### 译本页码元信息的错误

译本每个文件顶部标注的“原书第 A–B 页”以及标题后缀 `p.N` 都是 **PDF 物理页，不是印刷页**。三个例子：

- `chapter04.html` 标“原书第 16–43 页” → 第 1 章印刷页 **1–28**；
- `chapter07.html` 标“原书第 74–103 页” → 第 4 章印刷页 **59–88**；
- `chapter17.html` 标“原书第 282–297 页” → 第 14 章印刷页 **267–282**。

教程一律用印刷页；这条已记入 `README.md` 的「原书问题记录」。

### 空白页与缺失的索引

- **空白页**：印刷 58、88、266（PDF 73、103、281）是章末空白页。第 3 章正文到印刷 57、第 4 章到 87、第 13 章到 265。PDF 9 也是前置空白页。
- **索引**：原书目录（PDF 13）标 Index 301，但 PDF 在印刷 300 的参考文献后直接结束于封底（PDF 316）。**没有索引页，译本也没有。** 不为索引单独设讲；引用时写“原书目录有 Index 301，PDF/译本缺该页”。

### 图表计数：130 张图，不是 264 张

译本正文有 **63 个 `<table>` 与 130 个 `<figure>`**。每个 `<figure>` 含 1 个 `<img>`，所以：

- 按**不同的图**计：正文 **130 张**；
- 按**图/图片元素**计：130 figure + 130 img = 260；再加封面/封底各 1 对，共 **264 个元素**。

**264 是元素计数，不是 264 张不同的正文图。** 教程按 130 张正文图逐图核对并重画；引用计数时区分“图”与“图/图片元素”。图最多的章是第 4、7 章（各 17 图），表最多的章是第 8 章（9 表）。

## 学习产出与进度

建议每讲学完后写一份简短笔记：

1. 这个设计**要解决什么问题**（剂量、方案、个体化、联合、周期、退出？）；
2. 它用了**什么模型与先验**，关键假设是什么；
3. 它的**可接受性标准与决策规则**是什么；
4. 它的**代价与失效条件**（先验敏感性、模型错设、信息性缺失、计算复杂度）；
5. 练习题中**做错**的题及原因。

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

全书 15 讲（00 + 14 章），按每讲 3–6 小时（含练习）估算，完整学习约需 **45–90 小时**；只算 14 章是 42–84 小时（`code/chapter-00.R` 实跑）。

- **每周 1 讲**：约 15 周，适合工作之余系统学习；
- **每周 2 讲**：约 8 周，适合有项目驱动时；
- **只读路径 B（九讲左右）**：约 30–50 小时，三到五周可以读完。

页数不等于难度。第 4、8 章各 30 页，建议各分两次读；第 12 章只有 8 页，但信息性退出与似然校正需要慢慢推；第 13、14 章是案例，先读设计逻辑，再回公式。

## 这套教程是怎么做出来的

为了让内容可核查，说明制作流程：

1. **章节映射**：中文译本有 19 个 HTML 文件，但只有 14 章正文；用 PDF 逐章首页核对章号与标题，建立真实章号 → 译本文件 → 印刷页 → PDF 页的映射。
2. **页码核对**：用 PyMuPDF 逐页提取 PDF 文本，核对 14 个章首页、参考文献首页/末页与封底；16 个锚点全部满足 offset = 15。
3. **中英对照**：以中文译本为底本，遇歧义回查英文原文；公式、表格、图注回查 PDF。
4. **数值核对**：原书给出的例子逐位复算；原书没有数据的论证，构造教学数据并标注。
5. **代码**：R 脚本实际运行，输出原样贴；交互图在浏览器内用 JavaScript 实时计算，并用可手算的小例子与 R 对照。

### R 实跑：`code/chapter-00.R`

本讲只做页码、篇幅、图表密度与学习负担的算术核对，不依赖任何第三方包。实际运行（R 4.6.0，exit 0）输出原样如下：

```text
== 1. 14 章页数与占比 ==
 num          short                 part start end pages share figures tables
   1     为什么合并           基础与动机     1  28    28   9.9       6      5
   2  Ⅰ–Ⅱ 期范式           基础与动机    29  42    14   5.0       2      2
   3       设定先验           基础与动机    43  58    16   5.7       1      1
   4 疗效–毒性权衡 疗效–毒性权衡的核心    59  88    30  10.6      17      6
   5       迟发结局 疗效–毒性权衡的核心    89 104    16   5.7      10      1
   6       效用设计 疗效–毒性权衡的核心   105 128    24   8.5      10      7
   7     个体化剂量         个体化与联合   129 148    20   7.1      17      6
   8       联合试验         个体化与联合   149 178    30  10.6      15      9
   9       分子靶向     靶向、周期与方案   179 202    24   8.5       8      5
  10       两个周期     靶向、周期与方案   203 222    20   7.1       4      4
  11     剂量与方案     靶向、周期与方案   223 244    22   7.8       7      6
  12       处理退出       退出与临床案例   245 252     8   2.8       6      1
  13     动脉内 tPA       退出与临床案例   253 266    14   5.0      13      3
  14     早产儿镇静       退出与临床案例   267 282    16   5.7      14      7

正文合计页数： 282 
其中章末空白页数：3（印刷 58、88、266）
有正文的页数： 279 
最短章：第 12 章（8 页）；最长章：第 4、8 章（30 页）

== 2. 五段结构 ==
                 part   chapters pages figures tables share
           基础与动机    1、2、3    58       9      8  20.6
 疗效–毒性权衡的核心    4、5、6    70      37     14  24.8
         个体化与联合       7、8    50      32     15  17.7
     靶向、周期与方案  9、10、11    66      19     15  23.4
       退出与临床案例 12、13、14    38      33     11  13.5
五段页数合计：282；占比合计：100%

== 3. 图表密度 ==
正文 <table>：63
正文 <figure>：130（每个 figure 含 1 个 <img>）
按图/图片元素计：260；再加封面/封底各 1 对：264
图最多的章：第 4 章（17 图）；表最多的章：第 8 章（9 表）
平均每章：9.29 图、4.5 表

== 4. 页码偏移锚点核对 ==
 printed pdf        label offset
       1  16  第 1 章首页     15
      29  44  第 2 章首页     15
      43  58  第 3 章首页     15
      59  74  第 4 章首页     15
      89 104  第 5 章首页     15
     105 120  第 6 章首页     15
     129 144  第 7 章首页     15
     149 164  第 8 章首页     15
     179 194  第 9 章首页     15
     203 218 第 10 章首页     15
     223 238 第 11 章首页     15
     245 260 第 12 章首页     15
     253 268 第 13 章首页     15
     267 282 第 14 章首页     15
     283 298 参考文献首页     15
     300 315 参考文献末页     15
全部 16 个锚点偏移为 +15：通过

== 5. 译本文件号换算 ==
 chapter           file
       1 chapter04.html
       2 chapter05.html
       3 chapter06.html
       4 chapter07.html
       5 chapter08.html
       6 chapter09.html
       7 chapter10.html
       8 chapter11.html
       9 chapter12.html
      10 chapter13.html
      11 chapter14.html
      12 chapter15.html
      13 chapter16.html
      14 chapter17.html
前置：chapter01 封面、chapter02 目录、chapter03 前言；后置：chapter18 参考文献、chapter19 封底

== 6. 学习负担（按每讲 3–6 小时）==
15 讲：45–90 小时
14 章：42–84 小时
每周 1 讲：约 15 周；每周 2 讲：约 8 周

== 7. 三项一致性检查 ==
页数和 = 282：TRUE
参考文献 283–300 共 18 页；正文末页 282 + 1 = 283：TRUE
图元素计数 2×130 + 4 = 264：TRUE
```

## 练习

<div class="exercise">
<div class="ex-num">练习 0.1　页数核算</div>
<p>用本讲的表计算：14 章正文一共多少印刷页？其中有正文的页数是多少？最长与最短的章分别是哪一章、多少页？五段各多少页、占正文多少？</p>
<details><summary>展开答案</summary>
<div>
<p>14 章合计 282 页；减去 3 张章末空白页（印刷 58、88、266），有正文 279 页。最长的是第 4、8 章，各 30 页；最短的是第 12 章，8 页。五段：基础 58 页（20.6%）、权衡核心 70 页（24.8%）、个体化 50 页（17.7%）、优化 66 页（23.4%）、案例 38 页（13.5%）；合计 282 页、100%。这些数字由 <code>code/chapter-00.R</code> 实跑得到。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.2　页码换算</div>
<p>译本 <code>chapter04.html</code> 标“原书第 16–43 页”。这是第几章？印刷页是多少？PDF 第 103 页对应印刷第几页、属于哪一章？它是正文页吗？</p>
<details><summary>展开答案</summary>
<div>
<p><code>chapter04.html</code> 是第 1 章；它标的 16–43 是 PDF 物理页，对应印刷 1–28（减 15）。PDF 103 对应印刷 88，是第 4 章的最后一页；这一页是章末空白页，没有正文（第 4 章正文到印刷 87）。注意：章首页最上方的大号“1”是章号，不是页码。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.3　文件号与章号</div>
<p>不看映射表，回答：<code>chapter10.html</code> 是原书第几章？<code>chapter17.html</code> 是第几章？<code>chapter01.html</code>–<code>chapter03.html</code> 是什么？<code>chapter18.html</code> 与 <code>chapter19.html</code> 是什么？</p>
<details><summary>展开答案</summary>
<div>
<p><code>chapter10.html</code> 是第 7 章（10 − 3 = 7），印刷 129–148；<code>chapter17.html</code> 是第 14 章，印刷 267–282。<code>chapter01</code>–<code>chapter03</code> 是前置材料：封面/扉页/版权页、目录、前言（PDF 1–15，印刷 ix–xiv）。<code>chapter18.html</code> 是参考文献（印刷 283–300）；<code>chapter19.html</code> 是封底（PDF 316）。<strong>HTML 文件编号不是章号。</strong></p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.4　五段归类</div>
<p>把第 4、5、6 章放在“疗效–毒性权衡的核心”的理由是什么？第 1–3 章为什么是“基础与动机”？第 9–11 章的共同点是什么？</p>
<details><summary>展开答案</summary>
<div>
<p>第 4 章建立 EffTox 的模型、可接受性与权衡等值线；第 5 章处理迟发结局（把未观察到的疗效/毒性当作缺失数据）；第 6 章把疗效与毒性映射成效用。三者都在回答“怎样把两个结局放进同一个决策规则”。第 1–3 章分别回答“传统范式为什么错”“Ⅰ–Ⅱ 期设计由哪些要素构成”“先验怎么来”，是后面所有设计的地基。第 9–11 章都在扩展“方案”的维度：非单调的靶向药、两个周期的剂量、剂量与给药方案两个维度。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.5　缺失的索引</div>
<p>原书目录标 Index 301。你可以在 PDF 或译本里找到它吗？如果读者需要按索引查一个术语，应该怎样处理？教程为什么不为索引单独设讲？</p>
<details><summary>展开答案</summary>
<div>
<p>找不到。PDF 在印刷 300 的参考文献后直接结束于封底（PDF 316），没有 Index 301；译本也没有索引。读者只能按章标题、术语表或本教程的英汉术语表查找。索引不承载正文内容，且原书缺页，所以不为它单独设讲；引用时写“原书目录有 Index 301，PDF/译本缺该页”。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.6　“264 个图”是什么意思</div>
<p>译本正文有 63 个 <code>&lt;table&gt;</code> 与 130 个 <code>&lt;figure&gt;</code>。为什么有人说“约 264 个图/图片元素”？这是 264 张不同的图吗？教程应该怎样处理原书图？</p>
<details><summary>展开答案</summary>
<div>
<p>不是 264 张不同的图。每个 <code>&lt;figure&gt;</code> 含 1 个 <code>&lt;img&gt;</code>，所以 130 个 figure + 130 个 img = 260 个元素；再加封面/封底各 1 对，共 264 个元素。正文实际是 130 张图。教程逐图核对坐标、轴、图例与数值，自己重画，不把原书图片拷进教程；引用时区分“130 张正文图”与“264 个图/图片元素”。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.7　缺包对策</div>
<p>你要在第 4 章复算一个 EffTox 设计，并在第 3 章复算 <code>getprior</code> 的先验校准。本机没有 EffTox 程序，也没有 <code>dfcrm</code>。应该怎样做才算合格？哪些做法不合格？</p>
<details><summary>展开答案</summary>
<div>
<p>合格：按书中模型手写后验与可接受性/决策规则（剂量数不多时用网格积分），明确写“本机未安装 EffTox/dfcrm，此处为自写教学实现”；用书中能核对的数字（如目标毒性 0.30、剂量数、N）校验实现；固定随机种子；说明与原创程序的差异。不合格：写“运行了 EffTox/dfcrm”却没装；用自写结果冒充原程序输出；为了让曲线好看改种子；把教学构造说成原书模拟结果。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.8　路径选择</div>
<p>你正在评审一个方案：靶向药 + 化疗联合、患者有生物标志物、疗效要在第 90 天评价、预计会有 20% 退出。只有四周时间。选哪条路径？按顺序列出要读的讲次，并说明每一讲解决什么问题。</p>
<details><summary>展开答案</summary>
<div>
<p>选路径 B 的扩展：00 → 01 → 02 → 03 → 04 → 05 → 07 → 08 → 12。00 规划与页码；01 传统范式的问题；02 Ⅰ–Ⅱ 期范式；03 先验校准；04 EffTox 的模型/可接受性/决策；05 迟发结局与评价窗口；07 生物标志物与个体化剂量；08 联合试验的二维剂量对；12 退出与信息性缺失。四周可按每周 2–3 讲：先 00–02，再 03–05，再 07–08，最后 12。若时间只够三讲，优先 04、05、12。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.9　进度状态</div>
<p>你已读完第 4 讲并做对 7 道练习，有 2 道关于先验敏感性的题答错了，还没复习。第 4 讲应标什么状态？如果只是打开页面浏览了一遍，又该标什么？</p>
<details><summary>展开答案</summary>
<div>
<p>读完并作答、有错题且未复习，可标 <code>in_progress</code> 或 <code>review_needed</code>（取决于你是否计划近期复习）；不能标 <code>mastered</code>，因为还有薄弱点。只打开页面浏览一遍，没有任何作答或应用证据，应保持 <code>material_ready</code> 或 <code>not_started</code>，不能算学习完成。掌握状态必须由实际作答或应用证据支持。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.10　五步决策环</div>
<p>把“当前数据 → 后验 → 可接受集 → 下一队列决策 → 模拟评估”这五步按顺序写出来，并解释：为什么模拟评估是最后一步，而不是第一步？如果第 3 步的可接受集为空，第 4 步应该做什么？</p>
<details><summary>展开答案</summary>
<div>
<p>顺序：1 收集当前数据（含未观察结局）；2 在模型与先验下计算后验；3 用疗效下限、毒性上限、权衡等值线或效用筛出可接受剂量/方案；4 在可接受集中选最优（或自适应随机化），必要时停止或等待迟发结局；5 在多个真值情景下模拟整个试验，计算运行特性。模拟是最后一步，因为它评估的是“整套规则”在不同情景下的行为，不是单个患者的一次决策；先有规则，才能模拟。第 3 步可接受集为空时，第 4 步应停止试验或按预先规定的规则处理（例如继续观察、降剂量、停止入组），不能强行选一个不可接受的剂量。</p>
</div>
</details>
</div>

## 英汉术语

| 英文 | 中文 | 一句话 |
|---|---|---|
| phase I–II design | Ⅰ–Ⅱ 期设计 | 在同一试验中同时利用疗效与毒性做序贯决策的早期设计 |
| treatment regime | 治疗方案 | 剂量、剂量对、两周期剂量、给药方案或它们的组合 |
| dose pair | 剂量对 | 两药联合试验中两个药物剂量组成的点 |
| schedule | 给药方案 | 给药的时点、间隔、持续时间；与剂量是两个维度 |
| dose-limiting toxicity (DLT) | 剂量限制毒性 | 定义剂量是否可耐受的关键毒性事件 |
| maximum tolerated dose (MTD) | 最大耐受剂量 | 传统 Ⅰ 期的目标剂量；不等于最优生物学剂量 |
| 3+3 algorithm | 3+3 算法 | 按固定升降规则在 3 人队列中找 MTD 的一族算法 |
| continual reassessment method (CRM) | 持续重评估法 | 用模型后验逐队列更新剂量毒性概率的 Ⅰ 期设计 |
| EffTox | 疗效–毒性权衡设计 | 用疗效/毒性后验与权衡等值线选剂量的 Ⅰ–Ⅱ 期设计 |
| efficacy–toxicity trade-off | 疗效–毒性权衡 | 在“更有效”与“更安全”之间做显式取舍 |
| dose admissibility | 剂量可接受性 | 同时满足疗效下限与毒性上限的剂量资格 |
| trade-off contour | 权衡等值线 | 在疗效–毒性概率平面上连接同等可取点的曲线 |
| target contour | 目标等值线 | 设计用来定义“可接受”的权衡等值线 |
| prior distribution | 先验分布 | 在观察当前数据前对模型参数的分布 |
| pathological prior | 病态先验 | 数学上合法但导致设计行为很差的先验 |
| effective sample size (ESS) | 有效样本量 | 先验信息“相当于多少例”的度量，不是实际样本量 |
| prior elicitation | 先验提炼 | 把专家的临床判断转成先验分布参数的过程 |
| least squares algorithm | 最小二乘算法 | 用专家给出的概率拟合先验矩的一种校准方法 |
| pseudo sampling algorithm | 伪抽样算法 | 通过伪数据抽样校准先验的一种方法 |
| late-onset outcome | 迟发性结局 | 在入组后较晚才能观察到的疗效或毒性 |
| missing data | 缺失数据 | 本应观察到但未观察到的数据；迟发结局可视为缺失 |
| imputation | 填补 | 用模型或规则补出未观察到的结局 |
| utility | 效用 | 把不同结局映射成一个数值的偏好函数 |
| mean utility | 平均效用 | 对后验分布取平均的效用，用于比较方案 |
| dynamic treatment regime (DTR) | 动态治疗方案 | 按既往周期结局决定下一周期治疗的一组规则 |
| combination trial | 联合试验 | 同时探索两个或多个药物剂量的试验 |
| dose standardization | 剂量标准化 | 把不同药物的剂量映射到共同尺度以便联合建模 |
| molecularly targeted agent (MTA) | 分子靶向药物 | 针对特定分子靶点的药物；剂量–疗效可能非单调 |
| non-monotone dose–response | 非单调剂量–反应 | 疗效不随剂量单调增加，可能出现平台或下降 |
| two-cycle design | 两周期设计 | 在连续两个治疗周期中分别决策的设计 |
| dose–schedule optimization | 剂量–给药方案优化 | 同时优化剂量与给药时点/间隔 |
| informative dropout | 信息性退出 | 退出概率与未观察到的疗效有关，不能当随机缺失 |
| CPLS | 规范偏最小二乘 | 用于从高维生物标志物中提取少量预测成分 |
| good sedation state (GSS) | 良好镇静状态 | 早产儿镇静试验中的复合疗效结局 |
| INSURE | 插管–表面活性物质–拔管 | 早产儿呼吸窘迫综合征的一项程序 |
| symptomatic intracranial hemorrhage (SICH) | 症状性脑内出血 | tPA 试验中的毒性结局 |
| tissue plasminogen activator (tPA) | 组织型纤溶酶原激活剂 | 用于溶栓的药物；第 13 章优化动脉内给药 |
| operating characteristics (OCs) | 运行特性 | 模拟评估得到的正确选择率、样本量、暴露、停止率等 |
| stickiness | 黏性 | 自适应随机化过度停留在早期看起来好的剂量，减少探索 |
| adaptive randomization | 自适应随机化 | 按当前后验调整后续患者分配概率 |
| simulation study | 模拟研究 | 在多个真值情景下重复生成试验，评估设计行为 |

## 易错点

1. **拿 HTML 文件编号当章号。** 19 个文件 = 3 个前置 + 14 章 + 1 个参考文献 + 1 个封底；`chapter04.html` 才是第 1 章。
2. **把译本标的 `p.N` 当印刷页。** 它是 PDF 物理页；印刷页 = PDF 页 − 15。方向写反会差 30 页。
3. **相信“已译 n/n”等于整章完整。** 它只是块计数；公式、表格、图注必须回 PDF 核对。
4. **把“264 个图/图片元素”当成 264 张不同的图。** 正文实际 130 张图；264 是 figure + img + 封面封底的元素计数。
5. **以为 Index 301 存在。** 原书目录标了，但 PDF/译本缺该页；不要把 301 加 15 当成 PDF 316（封底）。
6. **把“Ⅰ–Ⅱ 期设计”理解成“先做 Ⅰ 期、再做 Ⅱ 期”。** 合并设计的核心是同一个决策规则里同时使用疗效与毒性；不是把两个阶段的文件装订在一起。
7. **把 MTD 当成最优剂量。** MTD 只是毒性约束下的剂量；靶向药的疗效可能在中位剂量最高，或在 MTD 以下出现平台。
8. **以为先验越强越安全。** 过强先验会让早期数据拉不回来；过弱先验会让设计在少量数据上剧烈摇摆。第 3 章的 ESS 校准就是为此。
9. **把退出者当成“无疗效”。** 这通常过保守，且忽略信息性退出；第 12 章会把它当缺失/删失建模。
10. **把手写教学实现当成原程序，或把模拟结果当临床证据。** 必须标注“本机未安装 X，此处为自写实现”和“教学构造，非原书数据”。

## 原书问题记录

本讲核对的是元信息、页码与图表计数，尚未逐章核对正文数值。已记录：

1. **译本页码元信息**：文件头与标题后缀的“原书第 A–B 页”是 PDF 物理页，不是印刷页（chapter01–19 全部）。
2. **19 个 HTML ≠ 19 章**：chapter01 封面、chapter02 目录、chapter03 前言、chapter04–17 第 1–14 章、chapter18 参考文献、chapter19 封底。
3. **索引缺失**：原书目录标 Index 301，但 PDF 止于印刷 300 的参考文献和封底（PDF 316）；译本也没有索引。
4. **空白页**：印刷 58、88、266（PDF 73、103、281）是章末空白页；PDF 9 是前置空白页。
5. **“已译 n/n”只是块计数**：不等于整章覆盖；公式、表格、图题仍需回 PDF。
6. **“264 个图/图片元素”不是 264 张图**：130 个 `<figure>` + 130 个 `<img>` + 封面/封底 4 个元素；正文实际 130 张图。
7. **本书无随书 R 代码**：EffTox/UAROET/U2OET 是外部程序；`dfcrm::getprior`/`crm` 是外部 R 包函数；本机缺 dfcrm/BOIN/bcrm/crmPack/rstan/rjags。
8. **第 4、8 章各约 30 页**：仍是两个独立真实章节，各一讲，不合并。

正文中的印刷错误、表格不一致、公式编号问题从第 01 讲开始逐条积累，按编号追加到 `README.md` 与 `progress.json`。

## 复习清单

- [ ] 能用一句话说出这本书的主题（首次用于人体的治疗方案、贝叶斯 Ⅰ–Ⅱ 期设计）
- [ ] 能说出 regime 的五种成分
- [ ] 能说出“只做 Ⅰ 期、再做 Ⅱ 期”丢失了什么信息
- [ ] 能列出 14 章的标题与印刷页范围
- [ ] 能说出最长与最短的章，以及三张章末空白页
- [ ] 能说出五段结构及每段的核心问题与代价
- [ ] 能复述五步决策环
- [ ] 能说出每讲的固定骨架
- [ ] 能写出 `PDF = 印刷 + 15`，并做三个换算
- [ ] 能说出 19 个译本 HTML 与 14 章正文的对应关系
- [ ] 能说出“已译 n/n”的含义与局限
- [ ] 能说出索引缺失的处理方式
- [ ] 能说出第 4、8 章各 30 页为什么仍各一讲
- [ ] 能说出 130 张图与 264 个元素的区别
- [ ] 能说出本书没有随书 R 代码、哪些是外部程序
- [ ] 能说出缺包时的对策（以 EffTox/dfcrm 为例）
- [ ] 能在完整路径、实务路径、方法路径之间选择
- [ ] 能按工作场景查表定位章节
- [ ] 能说出三类数字与标注规则
- [ ] 能说出五档进度的含义
- [ ] 能用 15 讲、每讲 3–6 小时估算学习时间
- [ ] 能说出第 12 章为什么不能因页数少而轻视
- [ ] 能说出第 4 章为什么是全书枢纽
- [ ] 能说出下一讲的主题与位置

## 开工前自检

<div class="check">
<div class="check-q"><span class="label">自检 1</span>为什么第 1、2 章可以让医生细读，而第 4–14 章只建议医生看“一般结构”？</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>第 1、2 章讲的是“为什么传统范式错”和“Ⅰ–Ⅱ 期设计由哪些要素构成”，用的是临床与伦理语言，公式少；医生需要参与的是结局定义、毒性/疗效界值、风险–获益取舍，这些都在前两章。第 4–14 章是具体模型与决策算法，满是希腊字母和公式；医生只需看懂“这个设计需要我提供什么、它会怎样决策、代价是什么”，细节交给统计学家。原书前言明确这样建议。</p></div>
</details></div>
</div>

<div class="check">
<div class="check-q"><span class="label">自检 2</span>为什么“疗效随剂量单调增加”这个隐含假设对分子靶向药物特别危险？它和 Ⅰ 期只找 MTD 有什么关系？</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>传统 Ⅰ 期只找 MTD，隐含假设是“剂量越高，疗效越好”，所以选毒性可接受的最高剂量。分子靶向药物常出现平台或非单调剂量–疗效：疗效可能在 MTD 以下达到平台，甚至在更高剂量下降（第 9 章 Royal Marsden 135 例的未进展率 21%/50%/31% 就是非单调）。如果仍按 MTD 选剂量，可能选到疗效并不最高的剂量，还让患者承担更高毒性。第 1 章讲传统范式的问题，第 9 章讲靶向药的非单调模型。</p></div>
</details></div>
</div>

<div class="check">
<div class="check-q"><span class="label">自检 3</span>为什么先验有效样本量（ESS）是“校准旋钮”，而不是“先验有多真”的度量？</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>ESS 衡量的是先验信息相当于多少例当前数据，不是先验与真实参数有多接近。一个 ESS 很小的先验可能方向很准，也可能很偏；一个 ESS 很大的先验可能很稳，也可能把设计锁死在错误剂量上。第 3 章用 ESS 校准先验强度，第 4 章会展示 ESS 取 10、0.90、0.30 时设计行为如何变化；所以 ESS 是设计参数，要结合模拟运行特性来选择，不能当成“先验正确性”的证据。</p></div>
</details></div>
</div>

## 开始学习

准备好了就从第 01 讲：为什么要开展 Ⅰ–Ⅱ 期试验？开始（该讲生成后，页底的“下一讲”会直接连过去）。

如果你只想先判断这本书合不合胃口，可以读第 1 章的传统范式批判，再跳到第 4 章的 EffTox——那是全书方法最集中、也最能看出“贝叶斯 Ⅰ–Ⅱ 期设计”写法的一章。

> **下一讲**：第 1 章　为什么要开展 Ⅰ–Ⅱ 期试验？（待生成）—— 3+3、MTD 与 CRM 的局限，忽略疗效、迟发结局、拓展队列、猜测给药方案与患者异质性为什么会让传统 Ⅰ 期在 Ⅱ 期失效。
