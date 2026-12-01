# 第 18 章　罕见病药物开发

> 第 17 章把「一项试验」放进大数据中心；第 18 章把「一项试验」压缩到**几十位、甚至几位患者**。监管标准没有变，样本量却常常不够。罕见病开发因此成为整个监管科学里最尖锐的压力测试：**当效能算不出来时，用什么来支撑「实质性证据」？**
>
> 本章印刷 457–482 / PDF 480–505，译本 `chapter25.html`。原书本章有 **Table 18.1–18.8、Figure 18.1** 与编号公式 **(18.1)–(18.23)**。本讲做 3 幅教学图（均非原书图片）：图 18.1 把 Table 18.4/18.5 的 16×4 系数画成可切换的热图；图 18.2 把 Table 18.6–18.8 的两阶段停止边界画成可切换的曲线；图 18.3 把「有效果 / 并非无效果 / 无定论」画成可调的区间分类图（对应原书 Figure 18.1 的概念）。原书没有随书程序；`code/chapter-18.R` 是**教学实现，不是原书代码或 SAS 输出**。
>
> 一句话主线：**罕见病试验不是「降低标准」，而是「用更少的人、更聪明的设计，去回答同一个问题」。** 本章给出四种设计（完全 n-of-1、两阶段无缝自适应、主方案/平台、贝叶斯借用）和一套共同的语言：把「有效果」与「并非无效果」分开，把「停止边界」与「校正 p 值」算清楚。读的时候要一直问：**这个设计省下的是样本量，还是省掉了推断的严格性？**

**建议分三遍读**：第一遍读 18.1–18.2（孤儿药法、实质性证据、历史数据、伦理、生物标志物、可推广性、样本量）；第二遍读 18.3–18.4（n-of-1、两阶段无缝、主方案、贝叶斯借用；模型、矩估计、系数表、检验、样本量、停止边界）；第三遍读 18.5–18.7（PCI、再现概率、有效果 vs 并非无效果、两阶段提案、概率监测、结语）。本章的**公式密度**高于第 17 章，但真正的新统计思想只有两个：**完全 n-of-1 的对比系数**与**基于逐阶段 p 值的停止边界**。其余内容多半是把这两件事放进监管语境。

**数据说明**：原书没有公开的受试者级数据；Table 18.1 是 16 条序列的设计表，Table 18.4/18.5 是矩估计的整数系数表，Table 18.6–18.8 是停止边界的数值表，Figure 18.1 是概念示意图（原书只给图，没有给数据或程序）。本讲的数值例子、模拟与交互图读数均为**教学构造**，不是原书数据，也不构成监管或临床建议。公式、表格与页码以英文 PDF（印刷 457–482 / PDF 480–505）为准；译本 `chapter25.html` 用于对照中文表述。原书与译本的部分公式、下标、表格行序有明显错误或缺失，本讲逐处标注；不能确认的地方会明说。

## 学习目标

学完这一讲，你应该能：

1. 说明《孤儿药法》的罕见病定义（美国少于 200,000 人）、FDA 的四项激励，以及「FDA 不为孤儿药另设法定标准」的含义；
2. 说明实质性证据与 21 CFR 314.126(a) 的「充分且良好对照的研究」要求；
3. 说明自然史研究/历史数据能提供什么（疾病人群、终点、生物标志物、外部对照），以及外部对照不能自动等同于随机对照；
4. 列出罕见病试验的伦理考量，解释为什么在已有有效治疗时安慰剂对照可能不合伦理，以及 2:1 分配、n-of-1、自适应设计如何缓解；
5. 说明生物标志物富集的逻辑、生物标志物相对硬终点的五个特点与三个优势；
6. 说明可推广性概率（Shao–Chow）要回答的问题：成人结果能否推广到儿科/老年/不同种族；
7. 说明罕见病样本量的四种替代进路（精密度、再现性、概率监测、贝叶斯），以及「分析与样本量方法一致」的要求；
8. 写出完全 n-of-1 设计的序列数 \(2^p\)，说明 \(p=2\) 的 Balaam 4×2、\(p=3\) 的 8×3、\(p=4\) 的 16×4，并读懂 Table 18.1；
9. 说明完全 n-of-1 的五个优点与两个局限，以及它与 (RTR, TRT)、(RTRT, RRRR) 等切换设计的关系与书中的表述问题；
10. 说明两阶段无缝自适应的 SS/SD/DS/DD 四类（Table 18.2），以及学习阶段/确证阶段的数据如何合并；
11. 说明主方案的 umbrella / basket / platform 三种类型（Table 18.3 的四行图），以及贝叶斯借用的敏感性分析与先验争议；
12. 写出 K×J 交叉设计的模型，理解矩估计 \(\beta=(X'X)^-X'L\)，并说明 Table 18.4/18.5 的系数如何从设计矩阵得到；
13. 写出 \(\tilde D\) 的期望与方差、检验统计量与置信区间，说明 \(\pm20\%\) 规则、样本量公式与比值/对数尺度；
14. 写出基于逐阶段 p 值的 \(T_k=\sum p_i\)、停止规则、继续概率、误差消耗与校正 p 值，并复算 Table 18.6–18.8；
15. 说明 PCI、相对效率、再现概率、有效果 vs 并非无效果、两阶段监管提案与概率监测，并能对一份罕见病开发声明做结构化审查。

## 先修检查

| 概念 | 在哪讲过 | 一句话回顾 |
|---|---|---|
| 两样本 t 检验与置信区间 | 第 1、3、8 章 | \(T=\sqrt{n_1n_0/(n_1+n_0)}(\hat\mu_1-\hat\mu_0)/\hat\sigma\)；双侧 95% 用 \(t_{.975}\) |
| 交叉设计与携带效应 | 第 5、7 章 | 同一受试者按序列接受 T/R；前一周期治疗可能遗留效应，需要洗脱期或模型调整 |
| 方差分析与线性模型 | 第 2、5 章 | 固定效应、随机效应、残差均方；\(E(\hat\sigma^2)=\sigma^2\) |
| 矩估计与线性对比 | 第 2、4 章 | 用样本矩匹配总体矩；对比 \(L'P\) 可由 \(\beta'Y\) 估计 |
| 多重检验与成组序贯 | 第 9、12 章 | 期中分析多次比较会膨胀 I 类错误；\(\alpha\) 消耗函数控制总体错误率 |
| p 值组合 | 第 12 章 | Fisher 合并、加权/线性组合；独立均匀 p 值是构造基础 |
| 贝叶斯后验 | 第 11、14 章 | \(\pi(\theta\mid x)\propto f(x\mid\theta)\pi(\theta)\)；先验影响后验 |
| 生物等效性/TOST | 第 7 章 | 两个单侧检验；90% 置信区间完全落在 \((-\theta,\theta)\) 内判等效 |
| 罕见病监管基础 | 第 1、9 章 | 孤儿药认定、加速批准、实质性证据、风险/获益 |
| R 与模拟 | 第 1、17 章 | 固定随机种子；报告 sessionInfo；教学模拟不能冒充原书结果 |

**术语约定**：本章的 **rare disease** 译作「罕见病」；**orphan drug** 译作「孤儿药」；**substantial evidence** 译作「实质性证据」；**natural history study** 译作「自然史研究」；**enrichment** 译作「富集」；**generalizability probability** 译作「可推广概率」；**complete n-of-1 design** 译作「完全 n-of-1 设计」；**two-stage seamless adaptive design** 译作「两阶段无缝自适应设计」；**master protocol** 译作「主方案」；**umbrella / basket / platform trial** 译作「伞式 / 篮式 / 平台试验」；**borrowing** 译作「借用（历史信息）」；**method of moments** 译作「矩估计」；**carryover effect** 译作「携带效应」；**stopping boundary** 译作「停止边界」；**proceeding probability** 译作「继续概率」；**adjusted p-value** 译作「校正 p 值」；**predictive confidence interval (PCI)** 译作「预测置信区间」；**reproducibility probability** 译作「再现概率」；**not ineffectiveness** 译作「并非无效果」；**inconclusiveness** 译作「无定论」。书里的 **effectiveness** 有时指「有效果」这一临床概念，有时指假设检验的备择；读到时要看它是在点假设、区间假设还是非劣效假设里。

## 18.1 引言：同一个标准，更少的人

（印刷 457 / PDF 480）

《孤儿药法》（Orphan Drug Act, 1983）把罕见病定义为**在美国影响少于 200,000 人**的疾病或病症。书里引 FDA 草案指南说，大多数罕见病是遗传性的，因此可能贯穿一生；许多在生命早期出现，约 30% 的患病儿童在五岁前死亡。自 1983 年以来，孤儿药激励计划已促成 600 多种药物和生物制品上市（这是书中的历史陈述；具体数字应以 FDA 最新资料为准）。

FDA 的四项激励是：

1. **快速通道认定**（fast track designation）；
2. **突破性疗法认定**（breakthrough therapy designation）；
3. **优先审评认定**（priority review designation）；
4. **加速批准**（accelerated approval）。

但书里反复强调：**FDA 不会为孤儿药创设一套不同于其他药物的法定批准标准**。批准仍要求关于有效性与安全性的**实质性证据**；实质性证据来自**充分且良好对照的研究**（21 CFR 314.126(a)）。这句话是整章的支点：罕见病可以改设计、改样本量、改分析方法，但不能改「证据要能支撑结论」这件事。

罕见病的核心困难是**可用的潜在受试者很少**。在样本量有限时，检出临床有意义差异的效能可能不足；书里说，罕见病试验的效能计算「可能不可行」（may not be feasible），尤其当预期治疗效应较小时。替代进路包括：

- **精密度分析**（precision analysis，或置信区间进路）：不追求「80% 效能」，而追求「估计足够精确」；
- **再现性分析**（reproducibility analysis）：看观测结果在未来研究中重现的概率；
- **概率监测**（probability monitoring）：把「越过安全性/有效性边界」的概率控制在预设水平；
- **贝叶斯进路**：借用历史信息，形成后验结论。

书里提醒：这些方法**算出的样本量可能相差很大**，达到的统计保证度也不同；因此不能把「效能分析」「精密度分析」「再现性分析」「概率监测」「贝叶斯」混为一谈。**用哪种方法选样本量，就用与它一致的方法做分析**；分析必须反映该设计下所声称的统计保证度。

## 18.2 基本考量

（印刷 458–460 / PDF 481–483）

### 18.2.1 历史数据与自然史研究

FDA 草案指南鼓励申办方在制定开发计划时评估已有的**自然史知识**。自然史研究可以帮助：

1. 界定疾病人群；
2. 选择临床终点（敏感且特异的测量）；
3. 在早期开发新的或优化的生物标志物；
4. **提供外部对照组**——这对患者很少的罕见病试验尤其重要。

自然史研究可以**前瞻性**或**回顾性**开展（例如基于病历）。数据可以来自**横断面**（cross-sectional）或**纵向**（longitudinal）队列。书里引 FDA 说：前瞻性设计下，横断面研究可能比纵向研究更快；但横断面研究无法全面描述**进展性或复发性疾病**的病程。

**教学补充（不是原书结论）**：外部对照能提供「如果不治疗会怎样」的背景，但它不是随机对照。自然史队列与试验人群在年代、诊断标准、支持治疗、转诊路径上可能不同；这些差异会混入治疗效应的估计。书里没有展开外部对照的偏倚结构，读的时候要自己补上：**历史对照的第一个问题不是样本量，而是可比性。**

### 18.2.2 伦理考量

书里引 Grady (2017) 的伦理原则：与利益相关方的协作伙伴关系、社会价值、科学效度、公平的受试者评估、风险与获益的平衡、知情同意、尊重参与者、独立审查。独立审查通常由**机构审查委员会（IRB）**执行；IRB 要确保伦理要求得到满足，包括消除偏倚、平衡研究者与参与者的伦理问题、避免剥削个体或群体。

罕见病临床研究的特殊伦理挑战包括：

- 参与者人数很少；
- 需要多中心研究；
- 需要创新设计；
- 在封闭的研究环境中保护隐私。

书里举了两个例子：

1. **安慰剂对照**：当已有有效治疗时，对罕见病开展安慰剂对照可能不合伦理；但当风险已最小化、安慰剂组没有增加的严重伤害风险时，安慰剂对照通常可以接受。为减少伦理顾虑，可以采用**不等分配**，例如试验治疗:安慰剂 = 2:1。
2. **创新设计**：由于可入组的潜在受试者很少，n-of-1 交叉设计与自适应设计可能有助于获得有效性与安全性的实质性证据。

**注意**：2:1 分配减少的是「有多少人接受安慰剂」，不是「安慰剂对照的推断问题」。它不能替代对盲法、洗脱期、挽救治疗与退出处理的讨论。

### 18.2.3 生物标志物的使用

生物标志物在临床试验中通常用于**选择最可能应答的患者人群**；这一过程称为**富集**（enrichment），前提是生物标志物能预测临床结局。生物标志物也用于早期诊断，并服务于个体化/精准医学。

与生存这样的**硬终点**（或金标准终点）相比，生物标志物通常：

1. 可以更早、更容易、更频繁地测量；
2. 较少受到竞争风险的影响；
3. 较少受到其他治疗方式的影响；
4. 能够检测更大的效应量（因此所需样本量更小）；
5. 能预测临床终点。

使用生物标志物的优势是：

1. 更好的目标人群；
2. 以更小的样本量检测更大的效应量（临床获益）；
3. 更早、更快的决策。

书里的结论是：在「生物标志物与临床结局之间存在已被充分确立的关系」这一假定下，生物标志物不仅能在富集阶段筛查可能的应答者，还能尽早发现潜在安全性信号，并在患者很少时提供疗效的支持性证据。

**教学补充**：生物标志物的「更大效应量」不是免费午餐。它把效应量放大，也可能把**替代终点与临床获益之间的差距**放大；如果生物标志物与硬终点的关系不成立，样本量再小也只是「精确地估计了一个不重要的量」。书里把「well-established relationship」作为前提，读的时候要把它当作**可证伪的假定**，而不是背景事实。

### 18.2.4 可推广性

书里引 FDA 草案指南说，约一半受罕见病影响的人是儿童；因此儿科临床试验对罕见病开发至关重要，药物才能恰当地标注儿科用途。儿科人群定义为**出生到 17 岁**。

在药物被证明对目标患者人群有效且安全之后，人们常关心：临床结果能否在**不同但相似、患同一种病**的人群中重现？例如，已批准用于成人的罕见病药物，对儿科或老年患者是否同样有效？不同种族之间能否推广？Shao 与 Chow (2002) 提出**可推广概率**（probability of generalizability）：它度量的是「未来试验的人群与当前试验的目标人群略有偏离时，结果仍能重现」的概率。可推广概率可用于判断临床结果能否从目标人群推广到同病的另一相似人群。

**注意**：可推广性不是「外推」的同义词。外推是监管决定；可推广概率是一个**统计量**，它需要人群差异的模型与数据。书里在 18.5 与 18.7 节又提到用**敏感度指数**（Lu et al., 2017）评价可推广性；本章没有给出完整公式，读的时候不要把「可推广概率」当成一个已经算好的数。

### 18.2.5 样本量

《孤儿药法》的激励使患者很少的罕见病药物开发在经济上可行；但 FDA 不打算为孤儿药另设法定标准。于是**样本量要求**成为罕见病试验最具挑战性的问题之一。

书里的逻辑链是：

1. 患者少 → 效能计算可能不可行；
2. 特别当预期治疗效应较小时；
3. 可考虑精密度分析、再现性分析、概率监测、贝叶斯；
4. 但这些方法算出的样本量与统计保证度可能差很多；
5. 因此应在**有效的试验设计**下选择适当的样本量，以达到**一定的统计保证度**；
6. 分析与样本量方法要一致；概念不要混用。

这一段没有给出「如何选」的算法，只给了原则。**教学补充**：在实际项目中，可以把问题拆成三问：**(i) 主要估计量是什么？(ii) 监管要的是效能、精密度还是后验保证？(iii) 设计能否支持这个保证？** 如果三问答不上来，换哪种样本量公式都只是数字游戏。

## 18.3 创新性试验设计

（印刷 461–465 / PDF 484–488）

书里介绍四类设计：完全 n-of-1、两阶段无缝自适应、主方案（含平台试验）、贝叶斯设计。它们的共同目标不是「降低证据标准」，而是**在更少受试者上获得可解释的对比**。

### 18.3.1 n-of-1 试验设计

n-of-1 试验是在**同一个体**的不同给药周期施用不同治疗（包括安慰剂），相邻周期之间设**足够的洗脱期**。**完全 n-of-1 设计**则由所有可能的治疗分配组合构成。

设 \(p\) 个给药周期、两种治疗 T（试验）与 R（参照/对照）。完全设计有
\[
2^p
\]
条序列（每个周期取 T 或 R）。书里写：

- \(p=2\)：\(4\times2\) 交叉设计，序列为 (RR, RT, TT, TR)，即典型的 **Balaam 设计**；
- \(p=3\)：\(8\times3\) 交叉设计；
- \(p=4\)：\(16\times4\) 交叉设计，见 Table 18.1。

Table 18.1（印刷 461 / PDF 484）的 16 条序列是：

| 组 | 周期 1 | 周期 2 | 周期 3 | 周期 4 |
|---:|:---:|:---:|:---:|:---:|
| 1 | R | R | R | R |
| 2 | R | T | R | R |
| 3 | T | T | R | R |
| 4 | T | R | R | R |
| 5 | R | R | T | R |
| 6 | R | T | T | T |
| 7 | T | R | T | R |
| 8 | T | T | T | T |
| 9 | R | R | R | T |
| 10 | R | R | T | T |
| 11 | R | T | R | T |
| 12 | R | T | T | R |
| 13 | T | R | R | T |
| 14 | T | R | T | T |
| 15 | T | T | R | T |
| 16 | T | T | T | R |

**读表要点**：这 16 行正好是 4 个周期的全部 \(2^4=16\) 种 T/R 组合，但**行序不是二进制字典序**；它是按后几个周期的组合分块排列的。书里的注解说第一块是 2 周期的完全设计、第二块是 3 周期的完全设计；读的时候不要把它误当成「前 4 行就是全部 2 周期设计、接下来 4 行就是全部 3 周期设计」——3 周期完全设计有 \(2^3=8\) 条序列。**行序问题在 18.4 节会再次出现**：Table 18.4/18.5 的 16 行顺序与 Table 18.1 不同（问题 275）。

书里说，FDA 草案指南常把**双序列双重设计** (RTR, TRT) 与一个 \(4\times2\) 交叉设计 (RTRT, RRRR) 视为生物类似药可互换性评价的切换设计；这两种设计是 \(p=3\) 或 \(p=4\) 完全 n-of-1 设计的特例。完全 \(p=4\) 设计能评估所有可能的切换与交替，结果可在同一组患者内和不同组患者间比较。

**这里有两个表述问题**（问题 270–271）：书里紧接着写「In this case, \(n=p\)」——如果 \(n\) 指序列数，应是 \(2^p\)；如果指每序列受试者数，则与 \(p\) 无关。另外，\(4\times2\) 交叉设计是「4 个周期、2 条序列」，典型序列是 (RTRT, TRTR)，不是 (RTRT, RRRR)；RRRR 不是切换序列。读原书时要把「周期数」「序列数」「每序列受试者数」三个 \(n\) 分开。

**优点**（书里列了五条）：

1. 每位受试者自身对照；
2. 若研究是安慰剂对照，允许受试制剂与安慰剂比较——缓解了在危重患者中使用安慰剂的伦理问题；
3. 允许估计**受试者内变异度**；
4. 在可能存在携带效应时仍能提供治疗效应估计；
5. 达到同一研究目标所需受试者更少。

**局限**：

1. 可能退出或缺失数据；
2. 患者疾病状态可能在每个给药周期给药前发生变化。

**教学补充**：完全 n-of-1 的「少」来自**交叉**，不是来自「把一个人当多人」。它的推断单位仍是个体内的周期对比；如果疾病随时间快速变化、携带效应不可忽略、或退出与疾病状态相关，那么「自身对照」也会变成偏倚来源。书里把携带效应放进模型（18.4.1），但没有讨论**疾病状态随时间变化**与**周期性效应**的区分；这是读 n-of-1 时最需要追问的地方。

### 18.3.2 两阶段无缝自适应设计

FDA 草案指南把**自适应设计**定义为：研究包含一个**前瞻性规划的机会**，可基于对研究中受试者数据（通常是期中数据）的分析，修改研究设计与假设的一个或多个规定方面。书里说，该指南自 2010 年发布以来一直是官方文件，但目前正在修订。

书里认为，**两阶段无缝自适应设计**可能是临床试验中最常考虑的自适应设计。**无缝设计**是在单一试验内实现那些传统上要通过独立试验才能实现的研究目标；**自适应无缝设计**会在最终分析中使用适应性调整前后入组患者的数据。两阶段无缝设计由：

- **学习（探索）阶段**（Stage 1）；
- **确证阶段**（Stage 2）

组成。学习阶段提供因安全性、无效性/有效性而提前停止、样本量重估等适应机会；两阶段设计缩短了学习与确证之间的前期时间；两阶段数据合并用于最终分析。

按**研究目标**与**研究终点**是否相同，书里把两阶段无缝设计分成四类（Table 18.2，印刷 463 / PDF 486）：

| 研究目标 | 研究终点相同 (S) | 研究终点不同 (D) |
|---|---|---|
| 相同 (S) | I = SS | II = SD |
| 不同 (D) | III = DS | IV = DD |

- **I (SS)**：目标相同、终点相同；
- **II (SD)**：目标相同、终点不同；
- **III (DS)**：目标不同、终点相同；
- **IV (DD)**：目标不同、终点不同。

书里说，「目标不同」通常指第一阶段剂量探索/选择、第二阶段疗效确证；「终点不同」通常指生物标志物 vs 临床终点，或同一临床终点但治疗持续时间不同。**Category I** 常被视为「含一次期中分析的成组序贯设计」的相似设计，尽管二者有差异；本章重点放在 **Category II**，结果经修改可应用于 III/IV，以控制总体 I 类错误。典型例子是两阶段自适应无缝 **I/II 期**（第一阶段生物标志物开发，第二阶段早期疗效）与 **II/III 期**（第一阶段治疗选择/剂量探索，第二阶段疗效确证）。

**教学补充**：SS 类可以借用成组序贯的现成方法；SD/DS/DD 类不能直接套用，因为不同阶段的终点/目标不同，最终分析的「合并」不是简单地把两段数据堆在一起。书里在 18.4.2 节用**逐阶段 p 值**给出一个统一框架，但该框架主要针对「同一终点、同一目标」的 SS/SD 情形；对 DD 类，书里在 18.4.2.2 节自己列出了三个未解决问题（总体 I 类错误、O'Brien–Fleming 型边界是否可行、如何合并不同阶段数据）。

### 18.3.3 其他设计

#### 18.3.3.1 主方案

Woodcock 与 LaVange (2017) 提出**主方案**（master protocol）的概念：在单一方案下研究多种疗法、多种疾病，或二者兼有，以更高效、更及时地回答更多问题。主方案包括：

- **伞式试验**（umbrella trial）：在**单一疾病**背景下研究**多种靶向治疗**；
- **篮式试验**（basket trial）：在**多种疾病或疾病亚型**背景下研究**单一治疗**；
- **平台试验**（platform trial）：在**单一疾病**背景下、以持续进行的方式研究**多种靶向治疗**，允许疗法按决策算法进入或退出平台。

书里说，设计得当时，主方案可以带来精简的后勤、更好的数据质量/采集/共享，以及使用创新统计方法的机会。主方案可以是若干子研究的集合，也可以是用于快速学习与决策的复杂统计设计或平台。

实践中，主方案是为了增加或删去药物、组与研究假设；因此它**可能**是自适应的、伞式的或篮式的，也可能不是。它能组合多种后勤、创新与相关性要素，从而从更小的患者人群中学习更多。书里认为，主方案与自适应设计结合，可能对罕见病临床研究有用，尽管它在肿瘤学中应用最频繁。罕见病开发中常考虑**带主方案的平台试验**：平台试验是一种探索性多组试验，在一个或多个队列/人群上评价一种或多种治疗，目的是筛选并识别有前景的治疗，供进一步研究；平台试验之后通常还要开展确证性研究。

**Table 18.3**（印刷 465 / PDF 488）列出四类平台试验的图与描述：

| 设计类型（书里未命名，本讲按图意标注） | 描述 |
|---|---|
| 篮式型（一个 T，多个 P） | 对多个队列或人群评价**一种**新治疗 |
| 伞式型（多个 T，一个 P） | 对同一队列或人群评价**多种**新治疗 |
| 联合型（多个 T/SOC，一个 P） | 对同一队列或人群评价一种或多种新治疗与**不同标准治疗（SOC）**的联合 |
| 平台型（多个 T，多个 P） | 对多个队列或人群评价**多种**新治疗 |

**重要说明**：原书 Table 18.3 的第一列只有示意图（T1/T2/T3 与 P1/P2/P3 的箭头），**没有印出「伞式/篮式/平台」的名称**；中文译本 `chapter25.html` 的第一列甚至是空的（问题 290）。上表的名称是本讲根据 18.3.3.1 正文定义与图形结构加的**教学标注**，不是原书表格的文字。读原书时不要把「图」当成「已命名的设计」。

#### 18.3.3.2 贝叶斯进路

在可获得历史数据（既往研究、经验）的假定下，贝叶斯方法可以从不同数据源**借用信息**。数据源包括（但不限于）自然史研究，以及专家关于终点与临床结局关系的先验分布。借用对结果的影响可以通过**敏感性分析**评估。研究者与监管审阅者最关心的问题是：**借多少**，才能既达到实质性证据所需的统计保证，又保持研究的质量、效度与完整性？

书里的态度很谨慎：

- 贝叶斯提供了借用历史信息的正式框架，对罕见病试验有用；
- 但借用只能建立在「患者人群之间（既往研究到当前研究）存在已被充分确立的关系」这一假定上；
- 实践中，**只要可能，就不从既往研究借用任何数据**；主要分析应依赖当前研究的数据；
- 借用时，要审慎评估对最终结论科学性/统计效度的风险；
- 若没有先验经验或研究，贝叶斯进路可能行不通；
- 先验的确定总是有争议，因为所选先验的主要假定往往很难验证，甚至无法验证。

**教学补充**：这一段其实是「借用的治理清单」：**借什么、借多少、怎么验证、借错了怎么办**。书里没有给出「借多少」的算法；敏感性分析是必须的，但敏感性分析本身不能证明先验正确。读的时候要把「贝叶斯」与「借用历史数据」分开：贝叶斯是一种计算后验的框架，借用是一个**设计选择**；两者常常一起出现，但不是同义词。

## 18.4 数据分析的统计方法

（印刷 466–476 / PDF 489–499）

书里先给原则：**分析用的统计方法应与样本量计算用的方法一致**；统计方法要能处理小样本并达到一定的统计保证；方法要能确认观察到的治疗效应已提供实质性证据。

### 18.4.1 完全 n-of-1 设计下的分析

#### 18.4.1.1 统计模型

把含 4 个给药周期的完全 n-of-1 设计写成 \(K\) 序列、\(J\) 周期（\(K\times J\)）的交叉设计。书里的模型（原书未编号，本讲记为 18.M）是
\[
Y_{ijk}=\mu+G_k+S_{ik}+P_j+D_{d(j,k)}+C_{d(j-1,k)}+e_{ijk},
\qquad
\begin{array}{l}
i=1,\dots,n_k;\ j=1,\dots,J;\\
k=1,\dots,K;\ d=T\text{ 或 }R,
\end{array}
\tag{18.M}
\]
其中：

- \(\mu\)：总均值；
- \(G_k\)：第 \(k\) 序列的固定效应；
- \(S_{ik}\)：第 \(k\) 序列内第 \(i\) 个受试者的随机效应，均值 0、方差 \(\sigma_S^2\)；
- \(P_j\)：第 \(j\) 周期的固定效应；
- \(D_{d(j,k)}\)：第 \(k\) 序列第 \(j\) 周期所用药物 \(d\) 的药物效应；
- \(C_{d(j-1,k)}\)：携带效应（前一周期药物 \(d\) 的遗留效应）；
- \(e_{ijk}\)：均值 0、方差 \(\sigma_e^2\) 的随机误差。

假定 \(S_{ik}\) 与 \(e_{ijk}\) 相互独立。

**两个立即可见的问题**（问题 272–273）：

1. 当 \(j=1\) 时，\(C_{d(j-1,k)}\) 的下标 \(j-1=0\) 没有定义。模型必须补充「第一周期无携带效应，\(C_{\cdot,0}=0\)」，否则第一周期的期望值无法写。
2. 书里把参数向量写成
   \[
   P=(\mu,G_1,G_2,P_1,P_2,P_3,P_4,D_T,D_R,C_T,C_R)',
   \]
   但 \(K=16\) 条序列，只有 \(G_1,G_2\) 两个序列效应显然不够；而且同时放入 \(D_T,D_R\) 与 \(C_T,C_R\) 会与 \(\mu\) 及彼此共线，需要可识别约束（例如 \(D_R=C_R=0\)）。本讲在重构系数时采用 \(D_R=C_R=0\)，即 \(D\) 表示 \(D_T-D_R\)、\(C\) 表示 \(C_T-C_R\)。

#### 18.4.1.2 矩估计与系数表

设 \(\omega_{jk}\) 为第 \(k\) 序列第 \(j\) 周期的期望值，\(\omega=X'P\)，\(X\) 为设计矩阵。若想估计线性对比 \(L'P\)，用观测单元均值的线性组合 \(\tilde Y=\beta'\bar Y\)，并要求
\[
E(\beta'\bar Y)=L'P.
\]
由 \(\beta'\omega=\beta'X'P=L'P\)，得到 \(\beta'X'=L'\)，即 \(L=X\beta\)。于是矩估计为
\[
\tilde Y=\beta'\bar Y,\qquad
\beta=(X'X)^-X'L.
\tag{18.2*}
\]
（书里把 \(L=X\beta\) 写成 \(L=X\beta\) 的转置形式，推导本身是对的；这里的星号编号是本讲为区分原书 (18.2) 加的。）

对 \(K=16,J=4\) 的设计，取 \(L\) 为 \(D_T-D_R\) 的对比，解出的系数 \(\beta_{jk}\) 乘以 264 后正好是 **Table 18.4** 的整数；取 \(L\) 为 \(C_T-C_R\)，得到 **Table 18.5**。本讲的 R 脚本用设计矩阵重构了这两张表，逐格最大绝对差为 0。关键数值是：

\[
\sum_{j,k}\beta_{jk}^2=\frac{1}{11}\quad(D\text{ 系数}),\qquad
\sum_{j,k}\beta_{jk}^2=\frac{4}{33}\quad(C\text{ 系数}).
\]

因此，若表中整数系数记作 \(b_{jk}\)，则
\[
\tilde D=\frac{1}{264}\sum_{j,k}b_{jk}\bar Y_{jk},
\qquad
\operatorname{Var}(\tilde D)=\frac{\sigma_e^2}{11n},
\tag{18.3*}
\]
\[
\tilde C=\frac{1}{264}\sum_{j,k}b_{jk}\bar Y_{jk},
\qquad
\operatorname{Var}(\tilde C)=\frac{4\sigma_e^2}{33n}.
\tag{18.4*}
\]
这里 \(n\) 是**每条序列**的受试者数（假定等分配），总受试者数为 \(16n\)。如果用的是个体值而不是单元均值，则估计量写成 \(\frac{1}{264n}\sum b_{jk}Y_{ijk}\)。**书里没有写出这个 \(1/264\) 的归一化常数**，只给系数表与方差；读者必须从方差反推（问题 274）。

**Table 18.4 的 16 行系数**（表中行序，不是 Table 18.1 的行序；转写自印刷 467 / PDF 490）：

| 表中行 | 周期 I | II | III | IV |
|---:|---:|---:|---:|---:|
| 1 | 3 | −1 | −1 | −1 |
| 2 | −3 | −7 | −7 | 17 |
| 3 | −5 | −9 | 15 | −1 |
| 4 | −11 | −15 | 9 | 17 |
| 5 | −5 | 15 | −1 | −9 |
| 6 | −11 | 9 | −7 | 9 |
| 7 | −13 | 7 | 15 | −9 |
| 8 | −19 | 1 | 9 | 9 |
| 9 | 19 | −1 | −9 | −9 |
| 10 | 13 | −7 | −15 | 9 |
| 11 | 11 | −9 | 7 | −9 |
| 12 | 5 | −15 | 1 | 9 |
| 13 | 11 | 15 | −9 | −17 |
| 14 | 5 | 9 | −15 | 1 |
| 15 | 3 | 7 | 7 | −17 |
| 16 | −3 | 1 | 1 | 1 |

**Table 18.5 的 16 行系数**（转写自印刷 468 / PDF 491）：

| 表中行 | 周期 I | II | III | IV |
|---:|---:|---:|---:|---:|
| 1 | 12 | −4 | −4 | −4 |
| 2 | 10 | −6 | −6 | 2 |
| 3 | 2 | −14 | −6 | 18 |
| 4 | 0 | −16 | −8 | 24 |
| 5 | 2 | −6 | 18 | −14 |
| 6 | 0 | −8 | 16 | −8 |
| 7 | −8 | −16 | 16 | 8 |
| 8 | −10 | −18 | 14 | 14 |
| 9 | 10 | 18 | −14 | −14 |
| 10 | 8 | 16 | −16 | −8 |
| 11 | 0 | 8 | −16 | 8 |
| 12 | −2 | 6 | −18 | 14 |
| 13 | 0 | 16 | 8 | −24 |
| 14 | −2 | 14 | 6 | −18 |
| 15 | −10 | 6 | 6 | −2 |
| 16 | −12 | 4 | 4 | 4 |

**表头写的是「132 βs」**（问题 274）：每张表实际只有 \(16\times4=64\) 个系数，不是 132；「132」既不是系数个数，也不是归一化常数（本讲从方差反推为 264）。读表时以系数与方差公式为准，不要用表头数字做计算。

**行序问题**（问题 275）：Table 18.4/18.5 的 16 行与 Table 18.1 的 16 条序列**不是同一顺序**。经逐行比对，表中第 \(r\) 行对应 Table 18.1 的第
\[
(1,9,5,10,2,11,12,6,4,13,7,14,3,15,16,8)_r
\]
行。例如表中第 2 行 \((-3,-7,-7,17)\) 对应 Table 18.1 的第 9 行 RRRT，而不是第 2 行 RTRR。书里没有说明这个置换；如果不做映射，会把系数套到错误的序列上。本讲的图 18.1 把这个行序显式画出来。

**不含一阶携带效应**时，用同一个设计矩阵去掉 \(C\) 列，得到另一个无偏估计量，\(\sum\beta^2=1/12\)，因此
\[
\operatorname{Var}(\tilde D)=\frac{\sigma_e^2}{12n}.
\tag{18.5*}
\]

#### 18.4.1.3 检验、置信区间与 \(\pm20\%\) 规则

书里要检验
\[
H_0:|D_T-D_R|>\theta
\quad\text{versus}\quad
H_1:|D_T-D_R|\le\theta,
\tag{18.6*}
\]
当统计量
\[
T_D=\frac{\tilde D-\theta}{\hat\sigma_e\sqrt{1/(11n)}}>
t\!\left(\frac{\alpha}{2},16n-5\right)
\tag{18.7*}
\]
时拒绝 \(H_0\)，判定生物等效。相应的置信区间是
\[
\tilde D\pm
t\!\left(\frac{\alpha}{2},16n-5\right)
\hat\sigma_e\sqrt{\frac{1}{11n}}.
\tag{18.8*}
\]

**这里有四个问题**（问题 276–278）：

1. **分母印成 \(\hat\sigma_e^2\)**。书里的检验统计量与置信区间都写成 \(\hat\sigma_e^2\sqrt{1/(11n)}\)，量纲不对；应是 \(\hat\sigma_e\sqrt{1/(11n)}\)（标准差，不是方差）。本讲按正确形式写。
2. **自由度 \(16n-5\) 没有推导**。若每个受试者有 4 个周期观测、受试者效应固定，总观测 \(64n\)，参数为 \(16n\) 个受试者效应 + 3 个周期 + 1 个直接效应 + 1 个携带效应，残差自由度是 \(64n-(16n+5)=48n-5\)；若用每个受试者的汇总值，自由度至多 \(16n-3\)（取决于参数化）。\(16n-5\) 对应的是「\(16n\) 个独立观测、5 个参数」，与「每人 4 周期」的设定不符。书里没有说明它从哪来。
3. **检验用 \(t(\alpha/2)\)，效能/样本量却用 \(t(\alpha)\)**。生物等效性的 TOST 在水平 \(\alpha\) 下用两个单侧检验，每个用 \(t(\alpha)\)；等价地，看 \(100(1-2\alpha)\%\) 置信区间（\(\alpha=.05\) 时是 90% CI）。书里的检验/CI 用 \(t(\alpha/2)\)，相当于 95% CI，偏保守；而 18.4.1.3 的效能函数与样本量公式又用 \(t(\alpha)\) 和 \(t(\beta/2)\)。两套尺度不一致，读者无法判断表中的样本量对应哪一个检验。
4. **携带效应的检验没有给出**。书里说「检验携带效应生物等效性的统计量见 Table 18.5」，但 Table 18.5 只有系数，没有统计量、标准误或 CI（问题 279）。

按 \(\pm20\%\) 规则，若试验药的平均生物利用度落在参照药的 \(\pm20\%\) 以内并具有一定保证度，则判定生物等效。因此取 \(\theta=\nabla\mu_R\)，\(\nabla=20\%\)，并把假设写成
\[
H_0:\mu_T-\mu_R<-\nabla\mu_R\ \text{或}\ \mu_T-\mu_R>\nabla\mu_R
\quad\text{versus}\quad
H_a:-\nabla\mu_R\le\mu_T-\mu_R\le\nabla\mu_R.
\tag{18.9*}
\]
书里的效能函数是
\[
P(\theta)=F_v\!\left(
\frac{\nabla-R}{\mathrm{CV}\sqrt{b/n}}-t(\alpha,v)
\right)
-
F_v\!\left(
t(\alpha,v)-\frac{\nabla+R}{\mathrm{CV}\sqrt{b/n}}
\right),
\tag{18.10*}
\]
其中 \(R=(\mu_T-\mu_R)/\mu_R\) 是相对变化，\(\mathrm{CV}=S/\mu_R\)，\(S\) 是方差分析表均方误差的平方根，\(b\) 是药物效应方差的常数。对完全 n-of-1 设计，\(b=1/11\)（含携带效应调整）或 \(1/12\)（不含）；\(v\) 是自由度（书里用 \(16n-5\)）。

样本量公式：

- 当 \(R=0\)（精确式）：
\[
n\ge b\left[t(\alpha,v)+t\!\left(\frac{\beta}{2},v\right)\right]^2
\left(\frac{\mathrm{CV}}{\nabla}\right)^2;
\tag{18.11*}
\]
- 当 \(R>0\)（近似式）：
\[
n\ge b\left[t(\alpha,v)+t(\beta,v)\right]^2
\left(\frac{\mathrm{CV}}{\nabla-R}\right)^2.
\tag{18.12*}
\]

另一条路是检验**比值** \(\mu_T/\mu_R\)。设 \(\delta\in(0.8,1.25)\) 是生物等效范围，假设为
\[
H_0:\frac{\mu_T}{\mu_R}<0.8\ \text{或}\ >1.25
\quad\text{versus}\quad
H_a:0.8\le\frac{\mu_T}{\mu_R}\le1.25.
\tag{18.13*}
\]
分布偏斜时取对数：
\[
H_0:\log\mu_T-\log\mu_R<\log0.8\ \text{或}\ >\log1.25
\quad\text{versus}\quad
H_a:\log0.8\le\log\mu_T-\log\mu_R\le\log1.25.
\tag{18.14*}
\]
样本量（书中附录给出）：

\[
n\ge b\left[t(\alpha,v)+t\!\left(\frac{\beta}{2},v\right)\right]^2
\left(\frac{\mathrm{CV}}{\ln1.25}\right)^2
\quad(\delta=1);
\tag{18.15*}
\]
\[
n\ge b\left[t(\alpha,v)+t(\beta,v)\right]^2
\left(\frac{\mathrm{CV}}{\ln1.25-\ln\delta}\right)^2
\quad(1<\delta<1.25);
\tag{18.16*}
\]
\[
n\ge b\left[t(\alpha,v)+t(\beta,v)\right]^2
\left(\frac{\mathrm{CV}}{\ln0.8-\ln\delta}\right)^2
\quad(0.8<\delta<1).
\tag{18.17*}
\]

**教学算例**（R 脚本第 5 节；\(\alpha=.05\)、power \(=.80\)、\(\nabla=.20\)、\(b=1/11\)，自由度按书里的 \(16n-5\)）：

| CV | \(n\)/序列 | 总 \(N=16n\) |
|---:|---:|---:|
| 0.20 | 1 | 16 |
| 0.25 | 2 | 32 |
| 0.30 | 2 | 32 |
| 0.40 | 4 | 64 |

比值终点（CV \(=0.30\)）时，\(\delta=1.10\) 需要 \(n=5\)/序列、总 \(N=80\)；\(\delta=1.00\) 需要 \(n=2\)、总 \(N=32\)。**注意**：这些数依赖于书里的 \(b=1/11\) 与 \(16n-5\) 自由度；若改用本讲认为更合理的 \(48n-5\)，数值会略变，但量级不变。它们是教学复算，不是原书表格。

## 图 18.1　完全 n-of-1 设计的 16×4 系数热图（教学重绘）

<div class="viz" data-viz id="viz-18-coef">
  <div class="viz-head">
    <p class="viz-title">图 18.1　Table 18.4/18.5 的 16×4 系数（教学重绘，不是原书图片）</p>
    <p class="viz-sub">每一行是原书系数表的一行，每一列是一个给药周期。切换「药物效应 D」与「携带效应 C」，看正负系数如何分布；选择表中行，看它对应的 Table 18.1 序列与行和。红为正、蓝为负，颜色深浅按 |系数|/19 缩放。表中行序与 Table 18.1 不同（原书未说明）；本图把映射显式化。数值来自原书 Table 18.4/18.5 的转录，不是模拟数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v18a-type">系数类型</label>
        <select id="v18a-type">
          <option value="D" selected>药物效应 D（Table 18.4）</option>
          <option value="C">携带效应 C（Table 18.5）</option>
        </select>
      </div>
      <div class="ctl"><label for="v18a-row">表中行（1–16）</label>
        <select id="v18a-row">
          <option value="1">1</option><option value="2">2</option><option value="3">3</option>
          <option value="4">4</option><option value="5">5</option><option value="6">6</option>
          <option value="7">7</option><option value="8">8</option><option value="9" selected>9</option>
          <option value="10">10</option><option value="11">11</option><option value="12">12</option>
          <option value="13">13</option><option value="14">14</option><option value="15">15</option>
          <option value="16">16</option>
        </select>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v18a-fig" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v18a-readout"></div>
    <div class="viz-legend">
      <div class="item"><span class="swatch" style="background:var(--series-2)"></span>正系数</div>
      <div class="item"><span class="swatch" style="background:var(--series-1)"></span>负系数</div>
      <div class="item"><span class="swatch" style="background:var(--ink-3)"></span>选中行边框</div>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v18a-fig");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var typeIn = document.getElementById("v18a-type");
    var rowIn = document.getElementById("v18a-row");
    var read = document.getElementById("v18a-readout");
    var dataD = [
      [3,-1,-1,-1],[-3,-7,-7,17],[-5,-9,15,-1],[-11,-15,9,17],
      [-5,15,-1,-9],[-11,9,-7,9],[-13,7,15,-9],[-19,1,9,9],
      [19,-1,-9,-9],[13,-7,-15,9],[11,-9,7,-9],[5,-15,1,9],
      [11,15,-9,-17],[5,9,-15,1],[3,7,7,-17],[-3,1,1,1]
    ];
    var dataC = [
      [12,-4,-4,-4],[10,-6,-6,2],[2,-14,-6,18],[0,-16,-8,24],
      [2,-6,18,-14],[0,-8,16,-8],[-8,-16,16,8],[-10,-18,14,14],
      [10,18,-14,-14],[8,16,-16,-8],[0,8,-16,8],[-2,6,-18,14],
      [0,16,8,-24],[-2,14,6,-18],[-10,6,6,-2],[-12,4,4,4]
    ];
    var perm = [1,9,5,10,2,11,12,6,4,13,7,14,3,15,16,8];
    var seqs = [
      ["R","R","R","R"],["R","T","R","R"],["T","T","R","R"],["T","R","R","R"],
      ["R","R","T","R"],["R","T","T","T"],["T","R","T","R"],["T","T","T","T"],
      ["R","R","R","T"],["R","R","T","T"],["R","T","R","T"],["R","T","T","R"],
      ["T","R","R","T"],["T","R","T","T"],["T","T","R","T"],["T","T","T","R"]
    ];
    var NS = "http://www.w3.org/2000/svg";
    function cellRect(chart, x, y, w, h, opts) {
      var px = chart.x(x), px2 = chart.x(x + w);
      var py = chart.y(y), py2 = chart.y(y + h);
      var r = document.createElementNS(NS, "rect");
      r.setAttribute("x", Math.min(px, px2));
      r.setAttribute("y", Math.min(py, py2));
      r.setAttribute("width", Math.abs(px2 - px));
      r.setAttribute("height", Math.abs(py2 - py));
      r.setAttribute("fill", opts.color || "var(--series-1)");
      r.setAttribute("opacity", opts.opacity === undefined ? 1 : opts.opacity);
      if (opts.stroke) {
        r.setAttribute("stroke", opts.stroke);
        r.setAttribute("stroke-width", opts.strokeWidth || 1);
      }
      chart.plotG.appendChild(r);
    }
    function draw() {
      var vals = typeIn.value === "D" ? dataD : dataC;
      var sel = parseInt(rowIn.value, 10);
      var yTicks = [];
      for (var q = 1; q <= 16; q++) yTicks.push(q);
      var chart = new P.Chart(host, {
        height: 560,
        margin: { top: 18, right: 24, bottom: 58, left: 92 },
        xDomain: [0.5, 4.5], yDomain: [16.5, 0.5],
        xTickValues: [1, 2, 3, 4],
        xFormat: function (v) { return "周期 " + v; },
        yTickValues: yTicks,
        yFormat: function (v) { return "行 " + v; },
        yGrid: false,
        xLabel: "给药周期",
        yLabel: "Table 18.4/18.5 的表中行"
      });
      chart.setScales().axes();
      for (var r = 1; r <= 16; r++) {
        for (var j = 1; j <= 4; j++) {
          var v = vals[r - 1][j - 1];
          var alpha = 0.12 + 0.80 * Math.min(1, Math.abs(v) / 19);
          cellRect(chart, j - 0.44, r - 0.42, 0.88, 0.84, {
            color: v >= 0 ? "var(--series-2)" : "var(--series-1)",
            opacity: alpha,
            stroke: "var(--surface-1)",
            strokeWidth: 1
          });
          chart.text(chart.x(j), chart.y(r), (v > 0 ? "+" : "") + v, {
            anchor: "middle", size: 11,
            weight: Math.abs(v) >= 10 ? 600 : 500,
            color: Math.abs(v) >= 10 ? "#ffffff" : "var(--ink-2)"
          });
        }
      }
      cellRect(chart, 0.52, sel - 0.48, 3.96, 0.96, {
        color: "none", stroke: "var(--ink-2)", strokeWidth: 2
      });
      var seq = seqs[perm[sel - 1] - 1].join("");
      var row = vals[sel - 1];
      var rowSum = row.reduce(function (a, b) { return a + b; }, 0);
      var rowSS = row.reduce(function (a, b) { return a + b * b; }, 0);
      read.innerHTML = "<b>表中第 " + sel + " 行</b> 对应 Table 18.1 第 " +
        perm[sel - 1] + " 行：<b>" + seq + "</b>。系数为 [" +
        row.join(", ") + "]，行和 = <b>" + rowSum + "</b>，行平方和 = <b>" +
        rowSS + "</b>。<br><span class='muted'>表中 16 行顺序是 " +
        perm.join(", ") + "；原书没有说明这个置换。估计量 = (1/264)·Σ b<sub>jk</sub>·单元均值；" +
        (typeIn.value === "D" ? "D 的 Σb² = 6336" : "C 的 Σb² = 8448") +
        "。热图是教学重绘，不是原书图片。</span>";
      host.__redraw = draw;
    }
    [typeIn, rowIn].forEach(function (el) { el.addEventListener("change", draw); });
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>

<p><strong>这张图要看三件事</strong>：</p>
<ol>
<li><strong>行序不是序列号</strong>：热图的第 1 行是 Table 18.4 的第 1 行，对应 Table 18.1 的第 1 行 RRRR；但第 2 行对应第 9 行 RRRT。若直接把「第 2 行」当成「RTRR」，系数会套错。</li>
<li><strong>每行系数和为 0</strong>：因此受试者随机效应 \(S_{ik}\) 在估计中被消去；这也是为什么方差只含 \(\sigma_e^2\)，不含 \(\sigma_S^2\)。</li>
<li><strong>正负号成对出现</strong>：例如 D 表第 9 行 (19,−1,−9,−9) 与第 1 行 (3,−1,−1,−1) 结构相似，但幅度不同；系数的大小由设计矩阵与对比决定，不能凭直觉「T 周期取正、R 周期取负」。</li>
</ol>

### 18.4.2 自适应试验设计下的分析

书里说，**Category I (SS)** 两阶段无缝设计的统计分析类似于含一次期中分析的成组序贯设计，可以用标准成组序贯方法；**其他类别不能直接套用**。本节用逐阶段 p 值给出一个统一框架（Chow and Chang, 2011）。

#### 18.4.2.1 n 阶段自适应设计的一般框架

考虑含 \(K\) 次期中分析的试验，最终分析视为第 \(K\) 次期中分析。每次期中分析做一次假设检验，然后根据结果采取行动（因无效性/有效性/安全性提前停止、样本量重估、修改随机化等）。全局假设是各阶段原假设的交集：
\[
H_0=H_{01}\cap H_{02}\cap\cdots\cap H_{0K},
\tag{18.0}
\]
其中
\[
H_{0i}:\eta_{i1}\ge\eta_{i2}
\quad\text{versus}\quad
H_{ai}:\eta_{i1}<\eta_{i2},
\tag{18.0*}
\]
\(\eta_{i1},\eta_{i2}\) 是第 \(i\) 阶段两个治疗组的应答。书里要求：拒绝任何一个 \(H_{0i}\) 都导致相同的临床含义（例如「药物有效」），且所有 \(H_{0i}\) 检验同一终点；否则全局假设无法解释。

在 \(H_0\) 下，第 \(i\) 阶段子样本的 p 值 \(p_i\) 在 \([0,1]\) 上均匀分布（Bauer and Kohne, 1994）。利用这个性质，Chang (2007) 考虑 p 值的线性组合
\[
T_k=\sum_{i=1}^{K}w_{ki}p_i,\qquad i=1,\dots,K,
\tag{18.1}
\]
其中 \(w_{ki}>0\)，\(K\) 是计划分析次数。取 \(w_{ki}=1\)，得到
\[
T_k=\sum_{i=1}^{K}p_i,\qquad i=1,\dots,K.
\tag{18.2}
\]
书里紧接着说「等价地」可把检验统计量定义为 \(T_k=\sum p_i/K\)，即平均证据。**这两者并不等价**（问题 280）：除非把 \(\alpha_k,\beta_k\) 也除以 \(K\)，否则「和」与「平均」的停止边界不同；而 18.4.2.1.1 的两阶段推导用的正是「和」\(T_2=p_1+p_2\)，不是平均。本讲按「和」讲；若要用平均，必须整套边界一起缩放。

停止规则是
\[
\begin{cases}
\text{因有效性停止}, & T_k\le\alpha_k,\\
\text{因无效性停止}, & T_k\ge\beta_k,\\
\text{继续}, & \text{其他},
\end{cases}
\tag{18.3}
\]
其中 \(T_k,\alpha_k,\beta_k\) 是 \(k\) 的单调递增函数，\(\alpha_k<\beta_k\)（\(k=1,\dots,K-1\)），\(\alpha_K=\beta_K\)。\(\alpha_k\) 是有效性边界，\(\beta_k\) 是无效性边界。

要到达第 \(k\) 阶段，试验必须通过前 \(k-1\) 个阶段。**继续概率**定义为
\[
\psi_k(t)=P\big(T_k<t,\ \alpha_1<T_1<\beta_1,\dots,
\alpha_{k-1}<T_{k-1}<\beta_{k-1}\big)
=\int_{\alpha_1}^{\beta_1}\cdots\int_{\alpha_{k-1}}^{\beta_{k-1}}
\int_{-\infty}^{t} f_{T_1\cdots T_k}(t_1,\dots,t_k)\,
dt_k\,dt_{k-1}\cdots dt_1,
\tag{18.4}
\]
其中 \(t\ge0\)；\(f_{T_1\cdots T_k}\) 是联合密度。第 \(k\) 阶段的错误率是
\[
\pi_k=\psi_k(\alpha_k).
\tag{18.5}
\]
由于有效性停止后试验结束，各阶段的 I 类错误互斥，总错误率为
\[
\alpha=\sum_{k=1}^{K}\pi_k.
\tag{18.6}
\]
校正 p 值定义为
\[
p(t;k)=\sum_{i=1}^{k-1}\pi_i+\psi_k(t),\qquad k=1,\dots,K.
\tag{18.7}
\]
书里强调：当 \(T_k=t=\alpha_k\)（恰在有效性边界上）时，校正 p 值等于已消耗的 \(\alpha\)，即 \(\sum_{i=1}^{k}\pi_i\)；这与经典成组序贯设计的 p 值定义一致。若在较晚阶段拒绝 \(H_0\)，校正 p 值较大（因为前面已消耗 \(\alpha\)），证据显得较弱；若在较早阶段拒绝，校正 p 值较小，证据显得较强。

#### 18.4.2.2 两阶段设计：三种停止方式

**（i）仅提前因有效性停止**（\(K=2,\beta_1=1\)）。

第 1、2 阶段消耗的错误率是
\[
\pi_1=\psi_1(\alpha_1)=\int_0^{\alpha_1}dt_1=\alpha_1,
\tag{18.8}
\]
\[
\pi_2=\psi_2(\alpha_2)=\int_{\alpha_1}^{\alpha_2}\int_0^{\alpha_2-t_1}
dt_2\,dt_1=\frac12(\alpha_2-\alpha_1)^2.
\tag{18.9}
\]
于是
\[
\alpha=\alpha_1+\frac12(\alpha_2-\alpha_1)^2,
\tag{18.10}
\]
解得
\[
\alpha_2=\sqrt{2(\alpha-\alpha_1)}+\alpha_1.
\tag{18.11}
\]
书里的 (18.9) 把内层积分写成 \(\int_t^{\alpha_1}\)，上下限都错（问题 281）：按印刷的积分，结果不是正的 \(\frac12(\alpha_2-\alpha_1)^2\)。正确的区域是「\(p_1\in(\alpha_1,\alpha_2)\)，\(p_2\in(0,\alpha_2-p_1)\)」，即本讲写的 \(\int_{\alpha_1}^{\alpha_2}\int_0^{\alpha_2-t_1}\)。

**Table 18.6**（印刷 474 / PDF 497；转写）：

| 单侧 \(\alpha\) | \(\alpha_1\) | 0.005 | 0.010 | 0.015 | 0.020 | 0.025 | 0.030 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.025 | \(\alpha_2\) | 0.2050 | 0.1832 | 0.1564 | 0.1200 | 0.0250 | — |
| 0.05 | \(\alpha_2\) | 0.3050 | 0.2928 | 0.2796 | 0.2649 | 0.2486 | 0.2300 |

R 脚本用 (18.11) 逐格复算，与表中数值一致；\(\alpha=.025,\alpha_1=.030\) 时 \(\alpha_1>\alpha\)，无解，表中记「—」。

校正 p 值：
\[
p(t;k)=
\begin{cases}
t, & k=1,\\
\alpha_1+\frac12(t-\alpha_1)^2, & k=2,
\end{cases}
\tag{18.12}
\]
其中若第 1 阶段停止则 \(t=p_1\)，若第 2 阶段停止则 \(t=p_1+p_2\)。书里 (18.12) 的 \(k=2\) 后有一个多余的撇号（\(2'\)），是排版问题（问题 283）。

书里还指出：若 \(t_1=p_1>\alpha_2\)，则必有 \(t_2=p_1+p_2>\alpha_2\)，所以试验应在 \(p_1>\alpha_2\) 时因无效性停止。这个「隐式无效性边界」是该方法的一个特点；但它不是预先设定的 \(\beta_1\)，而是由「和」检验自动产生的。读的时候不要把「\(p_1>\alpha_2\) 停止」与「\(\beta_1\) 边界」混为一谈。

**（ii）提前因有效性或无效性停止**。

若 \(\beta_1\ge\alpha_2\)，无效性边界不起作用，停止边界与「仅有效性」设计相同；但 \(\beta_1\) 仍会影响效能，所以书里保留它。此时
\[
\pi_1=\int_0^{\alpha_1}dt_1=\alpha_1,
\tag{18.13}
\]
\[
\pi_2=
\begin{cases}
\displaystyle\int_{\alpha_1}^{\beta_1}\int_0^{\alpha_2-t_1}dt_2\,dt_1,
& \beta_1<\alpha_2,\\[4pt]
\displaystyle\int_{\alpha_1}^{\alpha_2}\int_0^{\alpha_2-t_1}dt_2\,dt_1,
& \beta_1\ge\alpha_2.
\end{cases}
\tag{18.14}
\]
书里 (18.14) 的第一个分支把内层下限写成 \(t_1\)，应为 0（问题 282）；否则积分区域与 (18.15) 不一致。把积分算出来，得到
\[
\alpha=
\begin{cases}
\alpha_1+\alpha_2(\beta_1-\alpha_1)-\frac12(\beta_1^2-\alpha_1^2),
& \beta_1<\alpha_2,\\[4pt]
\alpha_1+\frac12(\alpha_2-\alpha_1)^2,
& \beta_1\ge\alpha_2.
\end{cases}
\tag{18.15}
\]
校正 p 值：
\[
p(t;k)=
\begin{cases}
t, & k=1,\\
\alpha_1+t(\beta_1-\alpha_1)-\frac12(\beta_1^2-\alpha_1^2),
& k=2,\ \beta_1<\alpha_2,\\[4pt]
\alpha_1+\frac12(t-\alpha_1)^2,
& k=2,\ \beta_1\ge\alpha_2.
\end{cases}
\tag{18.16}
\]

**Table 18.7**（印刷 475 / PDF 498；转写）：

| 单侧 \(\alpha\) | \(\beta_1\) | \(\alpha_1\) | 0.005 | 0.010 | 0.015 | 0.020 | 0.025 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.025 | 0.15 | \(\alpha_2\) | 0.2154 | 0.1871 | 0.1566 | 0.1200 | 0.0250 |
| 0.05 | 0.20 | \(\alpha_2\) | 0.3333 | 0.3155 | 0.2967 | 0.2767 | 0.2554 |

**表中 \(\alpha_1=.020,\beta_1=.15\) 的 \(\alpha_2=.1200\) 看起来像笔误，其实是正确的**：先按第一分支算候选值
\[
\frac{\alpha-\alpha_1+\frac12(\beta_1^2-\alpha_1^2)}{\beta_1-\alpha_1}
=\frac{.025-.020+\frac12(.0225-.0004)}{.15-.02}
=\frac{.01605}{.13}=.12346,
\]
它大于 \(\beta_1=.15\)？不，\(.12346<.15\)，所以第一分支的前提 \(\beta_1<\alpha_2\) 不成立；必须切换到第二分支
\[
\alpha_2=\sqrt{2(\alpha-\alpha_1)}+\alpha_1
=\sqrt{.01}+.02=.1200.
\]
这个「先算候选、再检查是否落在本分支」的步骤，是读 Table 18.7 时最容易漏掉的。R 脚本按这个逻辑复算，表中 10 个数值全部一致。

**（iii）仅提前因无效性停止**。

这是前一种设计的特例，取 \(\alpha_1=0\)。于是
\[
\alpha=
\begin{cases}
\alpha_2\beta_1-\frac12\beta_1^2, & \beta_1<\alpha_2,\\[4pt]
\frac12\alpha_2^2, & \beta_1\ge\alpha_2.
\end{cases}
\tag{18.17}
\]
解得
\[
\alpha_2=
\begin{cases}
\displaystyle\frac{\alpha}{\beta_1}+\frac12\beta_1,
& \beta_1<\sqrt{2\alpha},\\[6pt]
\sqrt{2\alpha}, & \beta_1\ge\alpha_2.
\end{cases}
\tag{18.18}
\]
书里 (18.18) 的第二个条件写成 \(\beta_1\ge\alpha_2\)，这是**循环的**：\(\alpha_2\) 正是要求的未知量（问题 284）。应写成 \(\beta_1\ge\sqrt{2\alpha}\)；两个条件是等价的，但后者可直接判断。R 脚本用「候选值是否大于 \(\beta_1\)」实现分支，复算 Table 18.8 全部一致。

**Table 18.8**（印刷 476 / PDF 499；转写）：

| 单侧 \(\alpha\) | \(\beta_1\) | 0.1 | 0.2 | 0.3 | \(\ge0.4\) |
|---:|---:|---:|---:|---:|---:|
| 0.025 | \(\alpha_2\) | 0.3000 | 0.2250 | 0.2236 | 0.2236 |
| 0.05 | \(\alpha_2\) | 0.5500 | 0.3500 | 0.3167 | 0.3162 |

例如 \(\alpha=.025,\beta_1=.3\)：第一分支候选
\[
\frac{.025+.045}{.3}=.2333,
\]
但 \(.2333<.3=\beta_1\)，前提 \(\beta_1<\alpha_2\) 不成立，切换到第二分支
\[
\sqrt{2(.025)}=.2236.
\]
表中给的是 .2236，正确。\(\beta_1=.4\) 同理，第二分支给 .2236；\(\alpha=.05,\beta_1=.3\) 时候选 .3167 大于 \(\beta_1=.3\)，第一分支成立，所以表中是 .3167。

#### 18.4.2.3 评述：样本量、DD 类与未解决问题

书里指出，应用两阶段无缝设计时最常被问的是**样本量计算/分配**。对第一类（SS）设计，可以用 Chow and Chang (2006) 的逐阶段 p 值方法；但这些方法**不适用于 Category IV (DD)**（各阶段目标与终点都不同）。对 DD 类，书里列出三个挑战：

1. 如何把总体 I 类错误控制在预指定水平？
2. 典型的 O'Brien–Fleming 型边界是否可行？
3. 如何做一次有效的最终分析，把不同阶段的数据合并？

这三个问题在本章没有给出完整答案。读的时候要记住：**逐阶段 p 值框架不是万能的**；它建立在「各阶段检验同一终点、拒绝任一原假设有相同临床含义」这个前提上。DD 类恰恰破坏这个前提。

## 图 18.2　两阶段停止边界：Table 18.6–18.8 的曲线（教学重绘）

<div class="viz" data-viz id="viz-18-bounds">
  <div class="viz-head">
    <p class="viz-title">图 18.2　两阶段设计的 \(\alpha_2\) 边界（教学重绘，不是原书图片）</p>
    <p class="viz-sub">切换「仅有效性」「有效性+无效性」「仅无效性」三种设计，改变单侧 \(\alpha\)、第一阶段边界 \(\alpha_1\) 或无效性边界 \(\beta_1\)，看第二阶段有效性边界 \(\alpha_2\) 如何变化。圆点是 Table 18.6–18.8 的印刷值。曲线按书中的分段公式计算；切换设计时横轴会从 \(\alpha_1\) 变为 \(\beta_1\)。数值是教学重算，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v18b-mode">设计类型</label>
        <select id="v18b-mode">
          <option value="eff" selected>仅有效性停止</option>
          <option value="both">有效性 + 无效性停止</option>
          <option value="fut">仅无效性停止</option>
        </select>
      </div>
      <div class="ctl"><label for="v18b-alpha">单侧 α</label>
        <select id="v18b-alpha">
          <option value="0.025" selected>0.025</option>
          <option value="0.05">0.05</option>
        </select>
      </div>
      <div class="ctl" id="v18b-a1-wrap"><label for="v18b-a1">第一阶段边界 α₁</label>
        <input type="range" id="v18b-a1" min="0.001" max="0.025" step="0.001" value="0.010">
        <span id="v18b-a1v">0.010</span>
      </div>
      <div class="ctl" id="v18b-b1-wrap"><label for="v18b-b1">无效性边界 β₁</label>
        <select id="v18b-b1">
          <option value="0.10">0.10</option>
          <option value="0.15" selected>0.15</option>
          <option value="0.20">0.20</option>
          <option value="0.30">0.30</option>
        </select>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v18b-fig" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v18b-readout"></div>
    <div class="viz-legend">
      <div class="item"><span class="swatch" style="background:var(--series-1)"></span>公式曲线</div>
      <div class="item"><span class="swatch dot" style="background:var(--series-2)"></span>原书表格印刷值</div>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v18b-fig");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var modeIn = document.getElementById("v18b-mode");
    var alphaIn = document.getElementById("v18b-alpha");
    var a1In = document.getElementById("v18b-a1");
    var a1v = document.getElementById("v18b-a1v");
    var b1In = document.getElementById("v18b-b1");
    var a1Wrap = document.getElementById("v18b-a1-wrap");
    var read = document.getElementById("v18b-readout");
    function a2Eff(alpha, a1) {
      if (a1 > alpha) return NaN;
      return Math.sqrt(2 * (alpha - a1)) + a1;
    }
    function a2Both(alpha, a1, b1) {
      var cand = (alpha - a1 + (b1 * b1 - a1 * a1) / 2) / (b1 - a1);
      return cand > b1 ? cand : Math.sqrt(2 * (alpha - a1)) + a1;
    }
    function a2Fut(alpha, b1) {
      var cand = (alpha + b1 * b1 / 2) / b1;
      return cand > b1 ? cand : Math.sqrt(2 * alpha);
    }
    function draw() {
      var mode = modeIn.value;
      var alpha = parseFloat(alphaIn.value);
      var a1 = parseFloat(a1In.value);
      var b1 = parseFloat(b1In.value);
      a1v.textContent = a1.toFixed(3);
      var isFut = mode === "fut";
      a1Wrap.style.opacity = isFut ? "0.45" : "1";
      a1In.disabled = isFut;
      var xDomain, xLabel, curve = [], marks = [];
      var i, x, y;
      if (isFut) {
        xDomain = [0.05, 0.50];
        xLabel = "无效性边界 β₁";
        for (i = 0; i <= 120; i++) {
          x = 0.05 + 0.45 * i / 120;
          curve.push([x, a2Fut(alpha, x)]);
        }
        [0.1, 0.2, 0.3, 0.4].forEach(function (b) {
          marks.push([b, a2Fut(alpha, b)]);
        });
      } else if (mode === "both") {
        xDomain = [0, 0.025];
        xLabel = "第一阶段边界 α₁";
        for (i = 0; i <= 120; i++) {
          x = 0.001 + 0.023 * i / 120;
          if (x < alpha) curve.push([x, a2Both(alpha, x, b1)]);
        }
        [0.005, 0.010, 0.015, 0.020, 0.025].forEach(function (a) {
          if (a <= alpha) marks.push([a, a2Both(alpha, a, b1)]);
        });
      } else {
        xDomain = [0, 0.025];
        xLabel = "第一阶段边界 α₁";
        for (i = 0; i <= 120; i++) {
          x = 0.001 + 0.023 * i / 120;
          if (x <= alpha) curve.push([x, a2Eff(alpha, x)]);
        }
        [0.005, 0.010, 0.015, 0.020, 0.025].forEach(function (a) {
          if (a <= alpha) marks.push([a, a2Eff(alpha, a)]);
        });
      }
      var chart = new P.Chart(host, {
        height: 360,
        margin: { top: 24, right: 30, bottom: 56, left: 72 },
        xDomain: xDomain, yDomain: [0, 0.60],
        xTickValues: isFut ? [0.1, 0.2, 0.3, 0.4, 0.5] : [0, 0.005, 0.010, 0.015, 0.020, 0.025],
        yTickValues: [0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6],
        xFormat: function (v) { return isFut ? v.toFixed(1) : v.toFixed(3); },
        yFormat: function (v) { return v.toFixed(2); },
        xLabel: xLabel,
        yLabel: "第二阶段有效性边界 α₂"
      });
      chart.setScales().axes();
      chart.line(curve, { color: "var(--series-1)", width: 2.4 });
      chart.dots(marks, { color: "var(--series-2)", size: 4.5 });
      var cur, curName;
      if (isFut) {
        cur = a2Fut(alpha, b1); curName = "β₁ = " + b1.toFixed(2);
      } else if (mode === "both") {
        cur = a2Both(alpha, a1, b1); curName = "α₁ = " + a1.toFixed(3) + "，β₁ = " + b1.toFixed(2);
      } else {
        cur = a2Eff(alpha, a1); curName = "α₁ = " + a1.toFixed(3);
      }
      read.innerHTML = "<b>当前</b>：单侧 α = " + alpha.toFixed(3) + "，" + curName +
        "，<b>α₂ = " + (isNaN(cur) ? "—" : cur.toFixed(4)) + "</b>。<br>" +
        (isFut ? "仅无效性设计取 α₁ = 0；曲线在 β₁ ≥ √(2α) 后进入第二分支 √(2α)。" :
         (mode === "both" ? "有效性+无效性设计的分段公式：若第一分支候选值大于 β₁，则用第一分支，否则切换到 √(2(α−α₁))+α₁。" :
          "仅有效性设计：α₂ = √(2(α−α₁))+α₁；当 α₁ ≥ α 时无解。")) +
        "<br><span class='muted'>原书表格值：Table 18.6（仅有效性）、Table 18.7（有效性+无效性）、Table 18.8（仅无效性）。圆点是表中 α₁=0.005/0.010/0.015/0.020/0.025 或 β₁=0.1/0.2/0.3/0.4 的位置；曲线是教学重算，不是原书图片。</span>";
      host.__redraw = draw;
    }
    [modeIn, alphaIn, a1In, b1In].forEach(function (el) {
      el.addEventListener("change", draw);
      el.addEventListener("input", draw);
    });
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>

<p><strong>这张图要看三件事</strong>：</p>
<ol>
<li><strong>\(\alpha_2\) 不是 p 值</strong>：它是「第二阶段累积证据 \(T_2=p_1+p_2\)」的停止边界，可以大于 .05，甚至大于 .5；不要把它当成「第二阶段检验的显著性水平」。</li>
<li><strong>分支会跳</strong>：Table 18.7 的 .1200、Table 18.8 的 .2236 都不是第一分支直接算出的数，而是「候选值不满足本分支前提」后切换的结果。看图时把鼠标停在 \(\alpha_1\) 或 \(\beta_1\) 的关键点上，读数会显示当前分支。</li>
<li><strong>三种设计的边界不同</strong>：同样的 \(\alpha\) 与 \(\alpha_1\)，仅有效性、有效性+无效性、仅无效性给出的 \(\alpha_2\) 不一样；不能把一张表的数值套到另一种设计上。</li>
</ol>

## 18.5 罕见病临床试验的评价

（印刷 476–478 / PDF 499–501）

由于罕见病试验样本量小，结论可能达不到期望的统计推断水平（如效能或置信区间）。书里建议用以下方法评价试验是否已获得安全性与有效性的实质性证据。令：

- \(n_1\)：拟开展试验在期中时的样本量；
- \(n_2\)：从既往研究借用数据所对应的样本量；
- \(N\)：为达到期望效能（如 80%）所需的样本量。

### 18.5.1 预测置信区间（PCI）

令 \(\bar T_i,\bar R_i\) 为第 \(i\) 个样本中受试制剂与参比制剂的样本均值；\(\sigma_1,\sigma_2,\hat\sigma_*\) 分别为基于第一个样本（\(n_1\)）、第二个样本（\(n_1+n_2\)）、第三个样本（\(N\)）的「受试制剂与参比制剂均值之差」的合并样本标准差。平行组设计下，治疗效应的置信区间为
\[
CI_i=\bar T_i-\bar R_i\pm z_{1-\alpha}\hat\sigma_i,
\qquad i=1,2,N.
\tag{18.19*}
\]
书里说，实践中可以比较这些置信区间的**相对效率**，从而获得完整的临床图景。相对效率定义为
\[
R_{ij}=\frac{\hat\sigma_i}{\hat\sigma_j},
\tag{18.20*}
\]
其中 \(i,j\) 分别表示第 \(i\)、第 \(j\) 个样本。

**这里有三个问题**（问题 288–291）：

1. **\(z_{1-\alpha}\) 与双侧区间不匹配**。若 \(CI_i\) 是双侧 \(100(1-\alpha)\%\) 区间，应使用 \(z_{1-\alpha/2}\)；用 \(z_{1-\alpha}\) 得到的是 \(100(1-2\alpha)\%\) 区间（\(\alpha=.05\) 时是 90%，不是 95%）。书里没有说明它用的是单侧还是双侧。
2. **\(\hat\sigma_i\) 的量纲**。书里把 \(\hat\sigma_i\) 描述为「均值之差的合并样本标准差」，但公式里直接用它作为标准误，没有除以 \(\sqrt{n_i}\) 或 \(\sqrt{2/n_i}\)。若 \(\hat\sigma_i\) 是单个观测的标准差，\(CI_i\) 的宽度会随 \(n\) 增大而不缩小；若它是标准误，书中又没写清楚。
3. **相对效率的定义反了**。若 \(\hat\sigma_i\) 是标准差，标准相对效率通常是**方差比**（\(\sigma_j^2/\sigma_i^2\)）或信息比；按书中定义 \(R_{ij}=\sigma_i/\sigma_j\)，样本 \(i\) 越精确（\(\sigma_i\) 越小），\(R_{ij}\) 反而越小，与「效率」的直觉相反。若坚持用标准差比，应说明它是「相对精度」而不是「相对效率」，或者取倒数/平方。

另外，\(CI_2\) 基于 \(n_1+n_2\)，包含了 \(CI_1\) 的样本；\(CI_N\) 又可能包含前两者。**这些区间不是独立样本**，直接比较宽度会重复计算信息（问题 291）。书里没有讨论重叠校正。

### 18.5.2 再现概率

罕见病试验的效能往往不足；替代思路是看**经验效能**（empirical power）：用观测到的治疗效应与变异度，按达到期望效能所需的样本量调整，估计未来研究重现阳性结果的概率。若未来研究在相似实验条件下开展，这个经验效能就是临床结果的**再现概率**（reproducibility probability）。Shao 与 Chow (2002) 在均值比较（方差相等与不等）的若干设计下研究了这个进路。

书里提醒：当再现概率被用来提供「药物有效」的实质性证据时，**估计效能进路可能偏乐观**。Shao 与 Chow 建议把再现概率定义为**第二个试验效能的下置信限**，而不是点估计。再现概率可用于判断既往研究的结果能否在未来研究中重现。

贝叶斯进路下，未知参数 \(\theta\) 有先验 \(\pi(\theta)\)（假定已知）；给定既往试验数据 \(x\)，再现概率是未来试验中 \(|T|>C\) 的条件概率：
\[
P\{|T|>C\mid x\}
=\int P(|T|>C\mid\theta)\,\pi(\theta\mid x)\,d\theta,
\tag{18.21*}
\]
其中 \(T=T(y)\) 基于未来试验数据 \(y\)，\(\pi(\theta\mid x)\) 是后验密度。

**教学补充**：书里没有给出经验效能/再现概率的具体公式（问题 292）。常用的正态近似是
\[
p\approx\Phi\!\left(\frac{\hat d}{\hat\sigma_d\sqrt{2/n_{\text{future}}}}
-z_{1-\alpha/2}\right),
\]
本讲 R 脚本第 7 节用 \(\hat d/\hat\sigma_d=0.6\)、未来总 \(N=20/40/80\) 算出 \(0.4750/0.7653/0.9667\)。这是**教学构造**，不是原书例子；公式也不是原书公式。它只说明「同样的观测效应，未来样本量越大，再现概率越高」，不能直接用于监管声明。

### 18.5.3 可推广性

书里说，类似的思想可用于评价从一个患者人群（成人）到另一个（儿科/老年）的可推广性。第 18.2.4 节已给出 Shao–Chow 的**可推广概率**概念；18.7 节又说可以用**敏感度指数**（Lu et al., 2017）评价目标人群与不同人群之间的差异。本章没有给出可推广概率的完整公式；读的时候要把「可推广概率」「敏感度指数」「再现概率」三个概念分开：

- **再现概率**：同一人群、相似实验条件下，未来试验重现阳性的概率；
- **可推广概率**：人群略有偏离时，结果仍能重现的概率；
- **敏感度指数**：人群/条件变化对效应量影响的度量（第 10 章）。

## 18.6 供监管考虑的若干建议

（印刷 478–481 / PDF 501–504）

书里先重复：孤儿药激励使患者很少的开发在经济上可行，但 FDA 不打算另设法定标准；因此「实质性证据的水平」与「样本量」是最具挑战的两个问题。随后提出三条建议。

### 18.6.1 证明「有效果」还是证明「并非无效果」

批准新药要求关于安全性与有效性的实质性证据。典型做法是开展充分且良好对照的研究，检验点假设：
\[
H_0:\text{无效果}\quad\text{versus}\quad H_a:\text{有效果}.
\tag{18.19}
\]
拒绝「无效果」的原假设，支持「有效果」的备择假设。但书里强调：**「支持有效果」不等于「证明有效果」**。多数研究者把「拒绝 \(H_0\)」解读为「证明了 \(H_a\)」，这是过度解读。实践中，(18.19) 应写成
\[
H_0:\text{无效果}\quad\text{versus}\quad H_a:\text{并非无效果}.
\tag{18.20}
\]
拒绝 \(H_0\) 只能得出「并非 \(H_0\)」，即「并非无效果」；而「并非无效果」**不等于**「有效果」。传统临床评价只能证明「并非无效果」，不能证明「有效果」。

**译本缺失 (18.20)**（问题 285）：中文译本 `chapter25.html` 的公式抽取里没有 (18.20) 这一行；英文 PDF（p.502）有。本讲按 PDF 补上。

对安慰剂对照试验，令 \(\theta=\mu_T-\mu_R\) 为试验治疗相对安慰剂的效应（\(\mu_R\) 是安慰剂均值；书里用 \(R\) 表示 placebo，容易与「参照制剂」混淆，问题 287）。给定样本（如既往研究或预试验），令 \((\theta_L,\theta_U)\) 是 \(\theta\) 的 \(100(1-\alpha)\%\) 置信区间。于是「有效果」的假设可写成
\[
H_0:\theta\le\theta_L
\quad\text{versus}\quad
H_a:\theta>\theta_U,
\tag{18.21}
\]
而「并非无效果」的假设是
\[
H_0:\theta\le\theta_L
\quad\text{versus}\quad
H_a:\theta>\theta_L.
\tag{18.22}
\]
书里 (18.21) 的下标印成 \(\theta_{UI}\)，未定义；按上下文与 Simon 两阶段设计，应是 \(\theta_U\)（问题 286）。

- (18.21) 类似 Simon 两阶段最优设计：第一阶段检验应答率是否超过预设的**不理想**水平 \(\theta_L\)；若是，再检验是否达到预设的**理想**水平 \(\theta_U\)。这是一个**区间假设**：中间 \((\theta_L,\theta_U)\) 是「无定论」区。
- (18.22) 是典型的单侧**非劣效**检验（相对安慰剂）；拒绝劣效，只能得出「非劣效」，而非劣效包含**等效/无定论**（\(\theta_L<\theta<\theta_U\)）与**优效/有效果**（\(\theta>\theta_U\)）。

书里的 Figure 18.1（印刷 479 / PDF 502）把这条数轴画成三段：

| 区域 | 范围 | 含义 |
|---|---|---|
| 无效果（ineffectiveness） | \(\theta\le\theta_L\) | 不能排除无效果 |
| 无定论（inconclusiveness） | \(\theta_L<\theta<\theta_U\) | 并非无效果，但未达到有效果 |
| 有效果（effectiveness） | \(\theta\ge\theta_U\) | 可宣称有效果 |

书里说，「并非无效果」由「无定论」与「有效果」两部分组成；传统点检验只能证明「并非无效果」；要证明「有效果」，需要再做一次检验，排除无定论（降低无定论概率）。

书里还批评实践中的混淆：通常用 \(\alpha=5\%\) 检验「相等」的点假设，拒绝就宣称有治疗效应；也有研究者用 \(\alpha=1\%\) 来「顾及无定论」，把 \(1\%<p<5\%\) 称为无定论。但**点假设检验、区间假设检验、非劣效单侧检验是三种不同的东西**，在药物研发中常被混用。读这一段时要把三种假设写在纸上，分别问：原假设是什么？拒绝后能宣称什么？

## 图 18.3　「有效果」与「并非无效果」的区间分类（原书 Figure 18.1 的重新绘制，教学构造）

<div class="viz" data-viz id="viz-18-effect">
  <div class="viz-head">
    <p class="viz-title">图 18.3　有效果、无定论与无效果的区间关系（教学重绘，不是原书图片）</p>
    <p class="viz-sub">横轴是治疗效应 θ = μ_T − μ_P；三条色带分别是无效果 θ ≤ θ_L、无定论 θ_L &lt; θ &lt; θ_U、有效果 θ ≥ θ_U。拖动观测估计 θ̂ 与 95% CI 半宽，看置信区间落在哪一段、能宣称什么。本图是原书 Figure 18.1 概念的重新绘制；边界与数值为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v18c-bound">边界组合 (θ_L, θ_U)</label>
        <select id="v18c-bound">
          <option value="1.0,2.5" selected>(1.0, 2.5)</option>
          <option value="1.5,3.0">(1.5, 3.0)</option>
          <option value="0.5,2.0">(0.5, 2.0)</option>
        </select>
      </div>
      <div class="ctl"><label for="v18c-est">观测估计 θ̂</label>
        <input type="range" id="v18c-est" min="0" max="4" step="0.1" value="1.8">
        <span id="v18c-estv">1.8</span>
      </div>
      <div class="ctl"><label for="v18c-ci">95% CI 半宽</label>
        <input type="range" id="v18c-ci" min="0.2" max="1.0" step="0.1" value="0.5">
        <span id="v18c-civ">0.5</span>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v18c-fig" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v18c-readout"></div>
    <div class="viz-legend">
      <div class="item"><span class="swatch" style="background:var(--series-2)"></span>无效果</div>
      <div class="item"><span class="swatch" style="background:var(--series-4)"></span>无定论</div>
      <div class="item"><span class="swatch" style="background:var(--series-3)"></span>有效果</div>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v18c-fig");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var boundIn = document.getElementById("v18c-bound");
    var estIn = document.getElementById("v18c-est");
    var ciIn = document.getElementById("v18c-ci");
    var estv = document.getElementById("v18c-estv");
    var civ = document.getElementById("v18c-civ");
    var read = document.getElementById("v18c-readout");
    function draw() {
      var parts = boundIn.value.split(",");
      var thL = parseFloat(parts[0]), thU = parseFloat(parts[1]);
      var est = parseFloat(estIn.value), ci = parseFloat(ciIn.value);
      estv.textContent = est.toFixed(1);
      civ.textContent = ci.toFixed(1);
      var lo = est - ci, hi = est + ci;
      var chart = new P.Chart(host, {
        height: 330,
        margin: { top: 22, right: 26, bottom: 56, left: 58 },
        xDomain: [-0.5, 4.5], yDomain: [0, 1],
        xTickValues: [0, 1, 2, 3, 4],
        yTickValues: [],
        xFormat: function (v) { return v.toFixed(0); },
        xLabel: "治疗效应 θ = μ_T − μ_P"
      });
      chart.setScales().axes();
      chart.rect(-0.5, 0.46, thL + 0.5, 0.30, {
        color: "var(--series-2)", opacity: 0.16
      });
      chart.rect(thL, 0.46, thU - thL, 0.30, {
        color: "var(--series-4)", opacity: 0.16
      });
      chart.rect(thU, 0.46, 4.5 - thU, 0.30, {
        color: "var(--series-3)", opacity: 0.16
      });
      chart.text(chart.x((thL - 0.5) / 2), chart.y(0.64), "无效果", {
        anchor: "middle", size: 12, weight: 600, color: "var(--ink-2)"
      });
      chart.text(chart.x((thL + thU) / 2), chart.y(0.64), "无定论", {
        anchor: "middle", size: 12, weight: 600, color: "var(--ink-2)"
      });
      chart.text(chart.x((thU + 4.5) / 2), chart.y(0.64), "有效果", {
        anchor: "middle", size: 12, weight: 600, color: "var(--ink-2)"
      });
      chart.vline(thL, { color: "var(--ink-2)", dash: "4 4", label: "θ_L" });
      chart.vline(thU, { color: "var(--ink-2)", dash: "4 4", label: "θ_U" });
      chart.line([[lo, 0.24], [hi, 0.24]], {
        color: "var(--ink-2)", width: 3
      });
      chart.dots([[lo, 0.24], [hi, 0.24]], { color: "var(--ink-2)", size: 4 });
      chart.dots([[est, 0.24]], { color: "var(--series-1)", size: 5.5 });
      chart.text(chart.x(est), chart.y(0.34), "θ̂ = " + est.toFixed(1), {
        anchor: "middle", size: 11, color: "var(--ink-2)"
      });
      chart.text(chart.x(lo), chart.y(0.14), lo.toFixed(2), {
        anchor: "middle", size: 10, color: "var(--ink-3)"
      });
      chart.text(chart.x(hi), chart.y(0.14), hi.toFixed(2), {
        anchor: "middle", size: 10, color: "var(--ink-3)"
      });
      var cls, why;
      if (hi < thL) {
        cls = "无效果";
        why = "整个 CI 都在 θ_L 以下：结论偏向「与安慰剂无异」；这通常不是审批想要的结果。";
      } else if (lo > thU) {
        cls = "有效果";
        why = "整个 CI 都在 θ_U 以上：可以宣称有效果（effectiveness）。";
      } else if (lo > thL) {
        cls = "并非无效果，但有无定论";
        why = hi < thU
          ? "CI 下限超过 θ_L、上限低于 θ_U：整个 CI 都在无定论区。只能宣称「并非无效果」，不能宣称「有效果」。"
          : "CI 下限超过 θ_L、上限达到或超过 θ_U：拒绝了「无效果」，但 CI 仍跨过 θ_U，尚未能宣称「有效果」。";
      } else {
        cls = "不能排除无效果";
        why = "CI 跨过 θ_L：连「并非无效果」也不能宣称。";
      }
      read.innerHTML = "<b>当前</b>：θ̂ = " + est.toFixed(1) + "，95% CI = [" +
        lo.toFixed(2) + ", " + hi.toFixed(2) + "]，θ<sub>L</sub> = " + thL.toFixed(1) +
        "，θ<sub>U</sub> = " + thU.toFixed(1) + "。<br><b>分类：</b>" + cls + "。" + why +
        "<br><span class='muted'>原书 Figure 18.1 只画了三段区域；本图加上可调的 CI，是为了把「拒绝无效果 ≠ 证明有效果」变成可操作的判断。教学构造，不是原书数据。</span>";
      host.__redraw = draw;
    }
    [boundIn, estIn, ciIn].forEach(function (el) {
      el.addEventListener("change", draw);
      el.addEventListener("input", draw);
    });
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>

<p><strong>这张图要看三件事</strong>：</p>
<ol>
<li><strong>拒绝 \(H_0\) 只买到「并非无效果」</strong>：CI 下限超过 \(\theta_L\)，不等于上限超过 \(\theta_U\)；后者才是「有效果」。</li>
<li><strong>无定论区是区间假设的产物</strong>：点假设检验没有「无定论」这个正式区域，所以研究者才会用「\(1\%<p<5\%\)」这种临时说法；书里批评的正是这种混用。</li>
<li><strong>样本量影响的是 CI 宽度</strong>：把半宽从 0.5 拉到 0.2，同一个 \(\hat\theta\) 可能从「无定论」变成「有效果」；但若 \(\hat\theta\) 本身低于 \(\theta_U\)，再窄的 CI 也不会把中心推到有效果区。</li>
</ol>

### 18.6.2 罕见病产品开发的两阶段自适应试验设计

书里提出一个针对罕见病的**两阶段自适应设计**：第一阶段证明「并非无效果」，第二阶段证明「有效果」（Chow and Huang, 2019）。

**第一阶段**：

1. 基于既往研究/预试验/文献，为 \(\theta\) 构造 \(100(1-\alpha)\%\) 置信区间；
2. 基于第一阶段可获得的 \(n_1\) 例受试者，在水平 \(\alpha_1\) 检验非劣效假设 (18.22)（即「并非无效果」）；
3. 若不能拒绝「无效果」的原假设，则因无效性停止；否则进入第二阶段。

**第二阶段**：

1. 额外招募 \(n_2\) 例受试者；
2. 可进行样本量重估，以达到期望的统计保证（如 80%）；
3. 在水平 \(\alpha_2\) 做统计检验，确认「无定论区域」的概率在可接受范围内（书里写「area of inclusiveness」，应为「inconclusiveness」，问题 293）。

书里声称：该设计下总体 I 类错误是 \(\alpha_1\) 与 \(\alpha_2\) 的函数（见 Chow and Huang, 2019）；适当选择 \(\alpha_1\) 可以降低证明「并非无效果」所需的样本量。但 \(\alpha_1,\alpha_2\) 的选择应**预先写进方案**，**不鼓励研究结束后再调整**。

**教学补充**：书里没有给出总体 I 类错误的具体函数，也没有给出第二阶段的检验统计量（问题 293）。因此这一段是**提案**，不是可直接执行的 SOP。真正落地至少要补：

- 第一阶段与第二阶段的样本是否独立/重叠？
- 第二阶段的「有效果」检验用哪个估计量与标准误？
- \(\alpha_1,\alpha_2\) 如何分配总体 \(\alpha\)？
- 若第二阶段样本量重估，重估规则是否依赖第一阶段结果？如何保持盲态/控制错误率？

### 18.6.3 针对样本量的概率监测程序

书里再次说：罕见病试验的效能计算可能不可行，可考虑精密度、再现性、概率监测、贝叶斯。作为例子，可以基于**概率监测**选样本量，使「越过安全性边界」的概率被控制在预指定水平。

设研究者计划在 \(t_i,i=1,\dots,K\) 序贯监测安全性；\(n_i\) 与 \(P_i\) 分别是时点 \(t_i\) 的样本量与观察到事件的概率。选取样本量，使
\[
p_k=P\{\text{越过安全性停止边界}\mid n_k,P_k\}<\alpha,
\qquad k=1,\dots,K.
\tag{18.23}
\]
书里没有定义「安全性停止边界」的具体形式、事件概率模型，也没有给出序贯监测的算法（问题 294）。本讲 R 脚本第 8 节给了一个**单次监测**的教学演示：可接受不良事件率 \(p_0=.10\)，取最小的 \(k\) 使 \(P(X\ge k\mid p_0)\le.05\)，得到 \(n=20\) 时 \(k=5\)、实际概率 .0432；\(n=30\) 时 \(k=7\)、.0258；等等。这只是说明「用二项尾概率选边界」的算术，不是原书的序贯程序，也不能直接用于安全性声明。

## 18.7 结语

（印刷 482 / PDF 505）

书里的结语可以概括为四层：

1. **效能计算可能不可行**：罕见病患者少，尤其当预期效应小时；FDA 仍要求同样的批准标准，因此罕见病试验常常效能不足。
2. **样本量要靠别的保证**：建议基于精密度分析、再现性分析或概率监测进行样本量计算/论证，以达到一定的统计保证度。
3. **创新设计与统计方法**：完全 n-of-1、自适应无缝、主方案/平台、贝叶斯；它们有助于加快开发、识别信号/模式/趋势、找到最佳临床获益。
4. **可推广性与操作偏倚**：可用可推广概率判断结果能否从目标人群（成人）推广到儿科/老年；可用敏感度指数评价人群差异。创新而复杂的设计可能引入**操作偏倚**，从而提高犯错概率；因此要维护试验的质量、效度与完整性。

**本讲的最后提醒**：罕见病开发最容易出现的两个错误，不是「样本量太小」，而是：

- **把「并非无效果」当成「有效果」**（18.6.1）；
- **把「设计复杂」当成「推断严格」**（18.7 的操作偏倚）。

前者是解释问题，后者是执行问题。书里给了很多设计和方法，但没有一个能替代这两条底线。

## 案例 18.1　一个完全 n-of-1 试验的「差一点」

> **教学构造，非原书数据。** 下面的数据由 `code/chapter-18.R` 第 9 节用固定种子 `20261117` 生成；模型是 18.M，16 条序列、每条 3 例受试者（总 48 例）、4 个周期。真实参数设为 \(\mu=10\)、\(D_T-D_R=1.5\)、\(C_T-C_R=0.4\)、\(\sigma_e^2\) 的生成值为 2.25（拟合估计 2.7195）。这不是原书案例，也不构成任何临床结论。

**设计**：Table 18.1 的 16×4 完全 n-of-1 设计；每条序列 \(n=3\) 例，总 \(N=48\)。主要对比是 \(D_T-D_R\)，生物等效限度按 \(\pm20\%\) 规则取 \(\theta=.20\times\mu_R=2.0\)。

**16 条序列的单元均值**（行=Table 18.1 序列，列=周期）：

| 序列 | 周期 1 | 周期 2 | 周期 3 | 周期 4 |
|---:|:---:|:---:|:---:|:---:|
| RRRR | 9.420 | 9.794 | 9.965 | 10.388 |
| RTRR | 10.537 | 15.389 | 13.644 | 12.313 |
| TTRR | 10.664 | 12.006 | 11.353 | 9.694 |
| TRRR | 12.844 | 11.540 | 13.625 | 13.004 |
| RRTR | 11.563 | 8.438 | 10.817 | 9.881 |
| RTTT | 12.207 | 13.031 | 12.830 | 14.371 |
| TRTR | 14.082 | 12.284 | 14.027 | 12.412 |
| TTTT | 6.907 | 7.448 | 9.361 | 9.333 |
| RRRT | 8.696 | 7.714 | 9.905 | 11.749 |
| RRTT | 11.108 | 9.955 | 12.954 | 15.156 |
| RTRT | 9.740 | 13.050 | 10.633 | 11.839 |
| RTTR | 8.400 | 12.328 | 12.707 | 12.086 |
| TRRT | 13.206 | 11.343 | 10.682 | 14.653 |
| TRTT | 10.635 | 10.399 | 12.050 | 12.876 |
| TTRT | 13.073 | 16.318 | 12.115 | 14.251 |
| TTTR | 12.068 | 13.900 | 14.534 | 13.183 |

**用 Table 18.4/18.5 的系数计算**（按书中行序映射到 Table 18.1 行序）：

| 量 | 估计值 | 标准误 | 90% CI | 95% CI |
|---|---:|---:|---|---|
| \(D_T-D_R\) | 2.1028 | 0.2871 | [1.6275, 2.5782] | [1.5352, 2.6704] |
| \(C_T-C_R\) | 0.7676 | 0.3315 | — | — |

\(\hat\sigma_e^2=2.7195\)；残差自由度 \(=139\)（按本讲修正的 \(48n-5=48\times3-5\)，不是书里的 \(16n-5=43\)）；TOST 的两个单侧 p 值为 \((0.00000,\ 0.63961)\)，取最大 \(0.63961\)。

**问题与讨论**：

1. **点估计 2.1028 高于 \(\theta=2.0\)**。90% CI 的上限 2.5782 超出等效限度，因此**不能判定生物等效**。这不是「样本量不够」这么简单：即使把 CI 缩窄，只要点估计仍在 2.10 附近，区间仍会跨过 2.0。样本量能减少不确定性，不能把中心拉回等效界内。
2. **真实效应是 1.5，为什么估出 2.10？** 48 例、每条序列 3 例，受试者随机效应与残差都不小；这次抽样恰好偏高。这个例子说明：**小样本的「失败」既可能是真无效，也可能只是估计不准**；不能把一次不显著/不等效当成机制结论。
3. **携带效应估计 0.7676**，比生成值 0.4 高；在 \(n=3\) 时，携带效应与直接效应的分离本来就很弱。书里虽然给了携带效应的系数与方差，但没有讨论「携带效应估计不稳时，直接效应检验会怎样」。
4. **自由度**：若按书里的 \(16n-5=43\)，CI 会更宽，结论仍是「不能判定等效」；但 \(16n-5\) 与「每人 4 周期」的模型不符。这个案例用本讲修正的 \(48n-5=139\)，并把两种自由度都当作教学对照。
5. **如果重做**：先问「真实效应是否可能接近 2.0」。若可能，增加 \(n\) 只会更精确地显示「不等效」；若机制数据支持 1.5，则应检查入组、洗脱期、携带效应与终点测量，而不是盲目加样本量。

## 练习（10 题，答案折叠）

<details>
<summary>练习 1　罕见病定义与四项激励</summary>
<p><strong>题</strong>：写出《孤儿药法》的罕见病定义（美国人数门槛），列出 FDA 的四项激励，并说明「FDA 不为孤儿药另设法定标准」意味着什么。</p>
<p><strong>答</strong>：定义是美国影响少于 200,000 人。四项激励：快速通道认定、突破性疗法认定、优先审评认定、加速批准。它意味着孤儿药仍要提供关于有效性与安全性的实质性证据，依据充分且良好对照的研究（21 CFR 314.126(a)）；激励改变的是开发路径与时间，不是批准的证据标准。</p>
</details>

<details>
<summary>练习 2　自然史研究作为外部对照</summary>
<p><strong>题</strong>：自然史研究能为罕见病试验提供哪四类信息？为什么它不能自动替代随机对照？</p>
<p><strong>答</strong>：界定疾病人群、选择临床终点、开发/优化生物标志物、提供外部对照组。它不是随机对照：自然史队列与试验人群在年代、诊断标准、支持治疗、转诊路径、疾病严重度上可能不同；这些差异会混入治疗效应。书里没有展开这些偏倚，读时要自己补上「可比性」问题。</p>
</details>

<details>
<summary>练习 3　完全 n-of-1 的序列数</summary>
<p><strong>题</strong>：\(p=2,3,4\) 的完全 n-of-1 设计各有多少条序列？若每条序列 \(n=4\) 例，总受试者数是多少？写出 \(p=2\) 的四条序列。</p>
<p><strong>答</strong>：序列数为 \(2^p\)：4、8、16。总受试者数为 \(n\cdot2^p\)：16、32、64。\(p=2\) 的四条序列是 RR、RT、TT、TR（Balaam 4×2）。注意书里「n=p」的写法是错的：序列数是 \(2^p\)，不是 p。</p>
</details>

<details>
<summary>练习 4　n-of-1 模型的第一周期携带效应</summary>
<p><strong>题</strong>：写出 18.M 中 \(C_{d(j-1,k)}\) 在 \(j=1\) 时的问题，并给出两种修正方式。</p>
<p><strong>答</strong>：\(j=1\) 时 \(j-1=0\)，没有「前一周期药物」，下标无定义。修正方式：(i) 规定 \(C_{\cdot,0}=0\)，即第一周期无携带效应；(ii) 把携带效应项写成 \(\mathbf{1}_{j>1}C_{d(j-1,k)}\)，显式乘一个指示函数。书里没有写这个约定，导致第一周期期望值无法定义。</p>
</details>

<details>
<summary>练习 5　系数行与行和</summary>
<p><strong>题</strong>：Table 18.4 第 9 行是 (19, −1, −9, −9)。它对应 Table 18.1 的哪条序列？行和是多少？为什么行和必须为 0？</p>
<p><strong>答</strong>：表中第 9 行对应 Table 18.1 第 4 行 TRRR（置换为 1,9,5,10,2,11,12,6,4,13,7,14,3,15,16,8；第 9 个是 4）。行和 \(19-1-9-9=0\)。行和为 0 使受试者随机效应 \(S_{ik}\) 在每个序列内被消去，因此 \(\tilde D\) 的方差只含 \(\sigma_e^2\)，不含 \(\sigma_S^2\)。</p>
</details>

<details>
<summary>练习 6　仅有效性停止的边界</summary>
<p><strong>题</strong>：单侧 \(\alpha=.05\)、\(\alpha_1=.01\)，用 (18.11) 求 \(\alpha_2\)；若第二阶段观测到 \(T_2=.25\)，校正 p 值是多少？是否拒绝 \(H_0\)？</p>
<p><strong>答</strong>：\(\alpha_2=\sqrt{2(.05-.01)}+.01=\sqrt{.08}+.01=.2828+.01=.2928\)。\(T_2=.25<.2928\)，拒绝 \(H_0\)。校正 p 值 \(=.01+\frac12(.25-.01)^2=.01+.0288=.0388\)，小于 .05。若 \(T_2=.30>.2928\)，则因无效性停止，校正 p 值为 \(.01+\frac12(.29)^2=.05205\)。</p>
</details>

<details>
<summary>练习 7　有效性 + 无效性停止的分支</summary>
<p><strong>题</strong>：\(\alpha=.025\)、\(\alpha_1=.01\)、\(\beta_1=.15\)。用 (18.15) 求 \(\alpha_2\)，并说明为什么不能直接用第一分支的候选值。</p>
<p><strong>答</strong>：第一分支候选 \((.025-.01+\frac12(.0225-.0001))/(.15-.01)=(.015+.0112)/.14=.1871\)。它大于 \(\beta_1=.15\)，所以第一分支的前提 \(\beta_1<\alpha_2\) 成立，取 \(\alpha_2=.1871\)。若候选值小于 \(\beta_1\)（如 Table 18.7 的 \(\alpha_1=.020\) 情形，候选 .1235<.15），则须切换到第二分支 \(\sqrt{2(.005)}+.02=.1200\)。Table 18.7 的 .1200 不是笔误。</p>
</details>

<details>
<summary>练习 8　仅无效性停止</summary>
<p><strong>题</strong>：\(\alpha=.05\)、\(\beta_1=.20\)，用 (18.18) 求 \(\alpha_2\)；若 \(T_2=.30\)，校正 p 值是多少？</p>
<p><strong>答</strong>：候选 \(\alpha/.20+.10=.25+.10=.35\)；它大于 \(\beta_1=.20\)，第一分支成立，\(\alpha_2=.35\)。\(T_2=.30<.35\)，拒绝 \(H_0\)。校正 p 值（\(\alpha_1=0\)）\(=t\beta_1-\frac12\beta_1^2=.30(.20)-.02=.04<.05\)。</p>
</details>

<details>
<summary>练习 9　PCI 与相对效率</summary>
<p><strong>题</strong>：\(n_1=12\)、\(n_1+n_2=30\)、\(N=40\)，\(\hat\sigma_1=5\)、\(\hat\sigma_2=4.5\)、\(\hat\sigma_*=4.2\)。按书里的 \(CI_i=\bar T_i-\bar R_i\pm z_{1-\alpha}\hat\sigma_i\)（取 \(\alpha=.05\)）计算三个区间宽度，并说明相对效率定义的问题。</p>
<p><strong>答</strong>：若把 \(\hat\sigma_i\) 当作标准误并粗略按 \(\sqrt{2/n}\) 缩放，宽度为 \(2(1.96)(5)\sqrt{2/12}=8.00\)、\(2(1.96)(4.5)\sqrt{2/30}=4.55\)、\(2(1.96)(4.2)\sqrt{2/40}=3.68\)。问题：(i) 双侧 95% 应用 \(z_{.975}=1.96\)，书里写 \(z_{1-\alpha}\) 会得到 90%；(ii) \(\hat\sigma_i\) 若是观测标准差，不能直接当标准误；(iii) \(R_{ij}=\sigma_i/\sigma_j\) 与「效率」反向，标准相对效率应取方差比或信息比；(iv) \(CI_1,CI_2,CI_N\) 的样本重叠，不能按独立样本比较。</p>
</details>

<details>
<summary>练习 10　有效果还是并非无效果</summary>
<p><strong>题</strong>：\(\theta_L=1.0\)、\(\theta_U=2.5\)，某试验的 95% CI 为 \([1.2,3.1]\)。能宣称什么？如果 CI 是 \([2.6,3.4]\) 呢？如果是 \([0.6,1.8]\) 呢？</p>
<p><strong>答</strong>：\([1.2,3.1]\)：下限超过 \(\theta_L\)，可以拒绝「无效果」，宣称「并非无效果」；但上限超过 \(\theta_U\)，仍有无定论部分，不能宣称「有效果」。\([2.6,3.4]\)：整个区间在 \(\theta_U\) 以上，可以宣称有效果。\([0.6,1.8]\)：区间跨过 \(\theta_L\)，连「并非无效果」也不能宣称。关键：拒绝点假设只买到「并非无效果」，不等于「有效果」。</p>
</details>

## 自检（3 题）

<details>
<summary>自检 1　用一句话说清本章的监管张力</summary>
<p><strong>参考</strong>：罕见病患者少，效能常常不够；但 FDA 不降低法定标准，仍要实质性证据。于是问题变成：用完全 n-of-1、两阶段无缝、主方案/平台、贝叶斯借用等设计，在更少受试者上获得可解释的对比；同时把「有效果」与「并非无效果」分开，把「设计复杂」与「推断严格」分开。</p>
</details>

<details>
<summary>自检 2　为什么 \(\alpha_2\) 可以大于 .05？</summary>
<p><strong>参考</strong>：\(\alpha_2\) 不是第二阶段检验的显著性水平，而是「累积证据 \(T_2=p_1+p_2\)」的停止边界。\(p_1,p_2\) 都在 \([0,1]\)，\(T_2\) 最大为 2；为了让总 I 类错误为 \(\alpha\)，\(\alpha_2\) 必须按第一阶段已消耗的 \(\alpha_1\) 调整，可能达到 .2–.5。把它当成 p 值阈值，会误以为「a=.05 却用了 .3 的边界」。正确理解是：它是一个**边界**，不是一次检验的水平。</p>
</details>

<details>
<summary>自检 3　给一份罕见病方案做审查，你先问哪五个问题？</summary>
<p><strong>参考</strong>：(1) 主要估计量与目标人群是什么？(2) 样本量/保证度用哪种进路（效能、精密度、再现性、概率监测、贝叶斯），分析与它一致吗？(3) 设计是 n-of-1、两阶段无缝、主方案还是贝叶斯借用？携带效应、洗脱期、季节/疾病变化处理了吗？(4) 结论是「有效果」还是「并非无效果」？区间假设与点假设有没有混用？(5) 借用/外部对照/期中调整会不会引入操作偏倚？质量、效度、完整性如何维护？</p>
</details>

## 术语表

| 英文 | 中文 | 一句话 |
|---|---|---|
| rare disease | 罕见病 | 美国定义：影响少于 200,000 人 |
| Orphan Drug Act | 《孤儿药法》 | 1983 年，美国孤儿药激励的法律基础 |
| orphan drug | 孤儿药 | 用于罕见病的药物/生物制品 |
| substantial evidence | 实质性证据 | 批准所需的有效性与安全性证据 |
| adequate and well-controlled investigations | 充分且良好对照的研究 | 21 CFR 314.126(a) 的要求 |
| natural history study | 自然史研究 | 描述疾病自然病程，可作外部对照 |
| external control | 外部对照 | 非随机化的对照，需讨论可比性 |
| enrichment | 富集 | 用生物标志物选择可能应答者 |
| biomarker | 生物标志物 | 可测量、可预测结局的指标 |
| generalizability probability | 可推广概率 | 人群略偏离时结果重现的概率 |
| sensitivity index | 敏感度指数 | 人群/条件变化对效应的影响度量 |
| precision analysis | 精密度分析 | 用置信区间宽度而非效能选样本量 |
| reproducibility analysis | 再现性分析 | 用未来研究重现阳性的概率评价 |
| probability monitoring | 概率监测 | 控制越过安全性/有效性边界的概率 |
| complete n-of-1 design | 完全 n-of-1 设计 | 所有 \(2^p\) 种周期分配 |
| Balaam design | Balaam 设计 | \(p=2\) 的 4×2 交叉设计 |
| carryover effect | 携带效应 | 前一周期治疗的遗留效应 |
| washout | 洗脱期 | 两周期之间清除前一治疗的时间 |
| sequence effect | 序列效应 | 不同给药顺序带来的固定效应 |
| period effect | 周期效应 | 不同给药周期的固定效应 |
| intra-subject variability | 受试者内变异 | 同一个体内重复测量的变异 |
| two-stage seamless adaptive design | 两阶段无缝自适应设计 | 学习阶段 + 确证阶段，数据合并分析 |
| study objective | 研究目标 | 探索/确证、剂量选择等 |
| study endpoint | 研究终点 | 生物标志物或临床终点 |
| SS / SD / DS / DD | 同目标同终点/同目标异终点/异目标同终点/异目标异终点 | Table 18.2 四类 |
| master protocol | 主方案 | 单一方案下研究多疗法/多疾病 |
| umbrella trial | 伞式试验 | 单一疾病、多种靶向治疗 |
| basket trial | 篮式试验 | 单一治疗、多种疾病/亚型 |
| platform trial | 平台试验 | 单一疾病、多疗法持续进出 |
| Bayesian borrowing | 贝叶斯借用 | 用历史信息构造先验/后验 |
| prior | 先验 | 参数在观测前的分布 |
| posterior | 后验 | 观测后的参数分布 |
| sensitivity analysis | 敏感性分析 | 改变先验/借用程度看结论稳健性 |
| method of moments | 矩估计 | 用样本矩匹配总体矩 |
| design matrix | 设计矩阵 | 把模型写成 \(\omega=X'P\) 的矩阵 |
| linear contrast | 线性对比 | \(L'P\) 形式的参数组合 |
| direct effect | 直接效应 | 当前周期药物的效应 |
| \(\pm20\%\) rule | ±20% 规则 | 生物等效的经典限度 |
| TOST | 两个单侧检验 | 生物等效性的标准检验 |
| coefficient of variation (CV) | 变异系数 | \(S/\mu_R\) |
| ratio hypothesis | 比值假设 | \(\mu_T/\mu_R\in(0.8,1.25)\) |
| log scale | 对数尺度 | 偏斜分布下检验比值 |
| p-value combination | p 值组合 | 把逐阶段 p 值合成统计量 |
| stopping boundary | 停止边界 | 有效性/无效性边界 |
| proceeding probability | 继续概率 | 到达第 k 阶段的无条件概率 |
| error spending | 错误消耗 | 各阶段分配总 \(\alpha\) |
| adjusted p-value | 校正 p 值 | 考虑期中分析与 \(\alpha\) 消耗后的 p 值 |
| futility | 无效性 | 继续试验也不可能成功 |
| PCI | 预测置信区间 | 用不同样本量构造的置信区间 |
| relative efficiency | 相对效率 | 通常为方差/信息比 |
| reproducibility probability | 再现概率 | 未来研究重现阳性的概率 |
| effectiveness | 有效果 | 优于对照的临床效应 |
| not ineffectiveness | 并非无效果 | 拒绝「无效果」后的弱结论 |
| inconclusiveness | 无定论 | 不能判无效也不能判有效 |
| non-inferiority | 非劣效 | 不劣于对照 |
| point hypothesis | 点假设 | 原假设为一个点（如 \(\theta=0\)） |
| interval hypothesis | 区间假设 | 原假设/备择为区间 |
| operational bias | 操作偏倚 | 设计/执行引入的系统误差 |
| quality / validity / integrity | 质量/效度/完整性 | 试验证据的三个治理维度 |

## 易错点（25 条）

1. **200,000 是「美国人数」**，不是全球患病人数；不要把流行病学患病率直接套进孤儿药定义。
2. **孤儿药激励 ≠ 降低批准标准**。快速通道、突破性疗法、优先审评、加速批准改变的是路径/时间，不是实质性证据的门槛。
3. **实质性证据 ≠ 一个显著 p 值**。它要求充分且良好对照的研究，以及可解释的效应估计。
4. **自然史外部对照不是随机对照**。它能提供背景，但不能自动平衡年代、诊断、支持治疗与转诊差异。
5. **「约一半罕见病患者是儿童」是书中的陈述**；儿科定义是 0–17 岁，具体标签与外推仍需监管判断。
6. **富集的前提是生物标志物能预测临床结局**；没有这个前提，「富集」只是选择了一个更方便的人群。
7. **效能不可行时，替代方法不是彼此等价的**。精密度、再现性、概率监测、贝叶斯给出的样本量与保证度不同；分析与样本量方法要一致。
8. **完全 n-of-1 的序列数是 \(2^p\)，不是 p**。书里「n=p」是错的；每序列受试者数另记为 n。
9. **\(p=2\) 是 4×2 Balaam 设计**（RR, RT, TT, TR）；\(p=3\) 是 8×3；\(p=4\) 是 16×4。
10. **4×2 交叉设计不是 (RTRT, RRRR)**。标准 4×2 是 4 周期、2 序列（如 RTRT/TRTR）；RRRR 不是切换序列。
11. **n-of-1 的「少」来自交叉，不是把一个人当多人**。推断单位仍是个体内对比；携带效应、退出、疾病状态变化都会破坏自身对照。
12. **两阶段无缝的 SS 类可以借成组序贯方法，其他三类不能直接套**。SD/DS/DD 的终点/目标不同，最终分析的合并不是简单堆数据。
13. **主方案的三种类型不要混**：umbrella = 一病多药；basket = 一药多病；platform = 一病多药、持续进出。
14. **Table 18.3 没有印出设计名称**；中文译本第一列还是空的。名称是本讲按正文与图意加的，不是原书文字。
15. **贝叶斯借用不是免费午餐**。主要分析应依赖当前研究数据；借用需要敏感性分析，先验假定往往无法验证。
16. **模型第一周期没有携带效应**；\(C_{d(j-1,k)}\) 在 \(j=1\) 必须约定为 0。
17. **Table 18.4/18.5 的行序不是 Table 18.1 的行序**。置换是 1, 9, 5, 10, 2, 11, 12, 6, 4, 13, 7, 14, 3, 15, 16, 8；不映射会套错系数。
18. **表头「132 βs」不可信**。每表 64 个系数；估计量的归一化常数是 264（由方差 \(1/11\) 与 \(\sum\beta^2=6336\) 反推）。
19. **检验统计量分母是 \(\hat\sigma_e\)，不是 \(\hat\sigma_e^2\)**；书里印成平方，量纲不对。
20. **\(16n-5\) 自由度与「每人 4 周期」不匹配**；按受试者固定效应应为 \(48n-5\)。引用书里的样本量时要把这个差异说清楚。
21. **TOST 在 \(\alpha=.05\) 下看 90% CI**，不是 95% CI。书里检验用 \(t(\alpha/2)\)，效能/样本量又用 \(t(\alpha)\)，两套尺度不要混。
22. **\(T_k=\sum p_i\) 与 \(\sum p_i/K\) 不等价**；用平均就必须把 \(\alpha_k,\beta_k\) 一起缩放。两阶段推导用的是「和」。
23. **\(\alpha_2\) 是边界，不是 p 值**；它可以大于 .05。Table 18.7 的 .1200、Table 18.8 的 .2236 是分支切换的结果，不是笔误。
24. **「并非无效果」≠「有效果」**。CI 下限超过 \(\theta_L\) 只买到前者；要宣称有效果，CI 下限要超过 \(\theta_U\)。
25. **点假设、区间假设、非劣效单侧检验是三件事**；把 \(1\%<p<5\%\) 叫「无定论」只是临时说法，不是正式的区间假设程序。

## 原书问题记录（续：问题 270–294）

> 编号接第 17 讲的 269。位置以英文 PDF 为准；括号内为印刷页。只记录能在原文/PDF 复核的文本、公式、表格或译本问题；有些是排版/表述问题，不一定是统计错误，已分别注明。

1. **270**（§18.3.1.1，PDF 484 / 印刷 461）：原文「In this case, \(n=p\)」把序列数写成 \(p\)。完全设计有 \(2^p\) 条序列；\(n\) 又被用来表示每序列受试者数，符号冲突。应改为「序列数 \(=2^p\)，每序列 \(n\) 例」。
2. **271**（§18.3.1.1，PDF 484 / 印刷 461）：把 \((RTRT, RRRR)\) 称为「a \(4\times2\) crossover design」。4×2 是 4 周期、2 序列；典型切换序列是 RTRT/TRTR，RRRR 不是切换序列。原文的序列例子与「4×2」不匹配。
3. **272**（§18.4.1.1 模型，PDF 490 / 印刷 467）：\(C_{d(j-1,k)}\) 在 \(j=1\) 时下标为 0，未定义；模型没有写「第一周期无携带效应」的约定。
4. **273**（§18.4.1.1 参数向量，PDF 490 / 印刷 467）：参数向量只列 \(G_1,G_2\)，但 \(K=16\) 条序列；同时放入 \(D_T,D_R,C_T,C_R\) 会与 \(\mu\) 共线，缺少可识别约束。
5. **274**（Table 18.4/18.5，PDF 490–491 / 印刷 467–468）：表头写「132 βs」，但每表只有 64 个系数；「132」既不是系数个数，也不是归一化常数。估计量应为 \((1/264)\sum b_{jk}\bar Y_{jk}\)；书里未写 264，只能由方差反推。
6. **275**（Table 18.4/18.5 行序，PDF 490–491 / 印刷 467–468）：表中 16 行与 Table 18.1 的 16 条序列顺序不同；置换为 1, 9, 5, 10, 2, 11, 12, 6, 4, 13, 7, 14, 3, 15, 16, 8，原书未说明。
7. **276**（§18.4.1.2 检验/CI，PDF 490 / 印刷 467）：统计量与置信区间分母印成 \(\hat\sigma_e^2\sqrt{1/(11n)}\)，应为 \(\hat\sigma_e\sqrt{1/(11n)}\)。这是量纲错误。
8. **277**（同上）：自由度 \(16n-5\) 没有推导，且与「每人 4 周期」的模型不符；按受试者固定效应，残差自由度应为 \(48n-5\)。若按每受试者汇总，也至多 \(16n-3\)（取决于参数化）。
9. **278**（§18.4.1.2–18.4.1.3，PDF 490–493 / 印刷 467–470）：检验/CI 用 \(t(\alpha/2,16n-5)\)，效能与样本量公式却用 \(t(\alpha,v)\) 与 \(t(\beta/2,v)\)；TOST 在 \(\alpha=.05\) 下对应 90% CI，书里两套尺度不一致。
10. **279**（§18.4.1.2，PDF 491 / 印刷 468）：原文说「检验携带效应生物等效性的统计量见 Table 18.5」，但 Table 18.5 只有系数，没有统计量、标准误或 CI；携带效应的检验实际上没有给出。
11. **280**（§18.4.2.1，PDF 494–495 / 印刷 471–472）：(18.2) 定义 \(T_k=\sum p_i\)，紧接着的正文说「等价地」可定义 \(T_k=\sum p_i/K\)。两者只有在 \(\alpha_k,\beta_k\) 同步缩放时才等价；两阶段推导用的是「和」，不是平均。
12. **281**（(18.9)，PDF 496 / 印刷 473）：内层积分印成 \(\int_t^{\alpha_1}dt_2\)，下限是外层变量、上限 \(\alpha_1<\alpha_2\)，按印刷区域积分不为正；正确区域是 \(p_1\in(\alpha_1,\alpha_2)\)、\(p_2\in(0,\alpha_2-p_1)\)。
13. **282**（(18.14)，PDF 497 / 印刷 474）：第一个分支内层下限印成 \(t_1\)，应为 0（上限应为 \(\alpha_2-t_1\)）；否则与 (18.15) 的结果不一致。
14. **283**（(18.12)，PDF 497 / 印刷 474）：\(k=2\) 后有一个多余的撇号（\(2'\)），是排版问题，不影响公式。
15. **284**（(18.18)，PDF 498 / 印刷 475）：第二个分支条件写成 \(\beta_1\ge\alpha_2\)，而 \(\alpha_2\) 是待求量，条件循环；应写成 \(\beta_1\ge\sqrt{2\alpha}\)（两者等价，但后者可直接判断）。
16. **285**（(18.20)，PDF 502 / 印刷 479）：英文 PDF 有 (18.20)「\(H_0\): Ineffectiveness versus \(H_a\): Not ineffectiveness」，中文译本 `chapter25.html` 的公式抽取中缺失这一行；本讲按 PDF 补上。
17. **286**（(18.21)，PDF 502 / 印刷 479）：备择假设印成 \(\theta>\theta_{UI}\)，下标「UI」未定义；按上下文与 Simon 两阶段设计应为 \(\theta_U\)。
18. **287**（§18.6.1，PDF 502 / 印刷 479）：令 \(\theta=\mu_T-\mu_R\)，其中 \(\mu_R\) 被定义为安慰剂均值；但 \(R\) 在本章通常表示参照制剂，符号冲突。建议用 \(\mu_P\) 表示安慰剂。
19. **288**（§18.5.1 PCI，PDF 500 / 印刷 477）：双侧 \(100(1-\alpha)\%\) 区间应为 \(z_{1-\alpha/2}\)，书里写 \(z_{1-\alpha}\)；若 \(\alpha=.05\)，得到的是 90% 而非 95%。另外 \(\hat\sigma_i\) 被当作标准误使用，但没有除以 \(\sqrt{n_i}\) 或 \(\sqrt{2/n_i}\)。
20. **289**（§18.5.1，PDF 500 / 印刷 477）：相对效率定义 \(R_{ij}=\hat\sigma_i/\hat\sigma_j\) 与「效率」反向；标准相对效率通常用方差比 \(\sigma_j^2/\sigma_i^2\) 或信息比。若坚持标准差比，应说明是「相对精度」。
21. **290**（Table 18.3，PDF 488 / 印刷 465）：表的第一列只有 T/P 示意图，没有印出 design type 名称；中文译本 `chapter25.html` 第一列是空的。本讲的「篮式型/伞式型/联合型/平台型」是按正文定义与图意加的教学标签，不是原书表格文字。
22. **291**（§18.5.1，PDF 500 / 印刷 477）：\(CI_1,CI_2,CI_N\) 分别基于 \(n_1,n_1+n_2,N\)，样本重叠、不独立；直接比较宽度会重复计算信息，书里没有重叠校正。
23. **292**（§18.5.2，PDF 500–501 / 印刷 477–478）：经验效能/再现概率只有文字描述与文献引用，没有给出公式；读者无法从本章复算。
24. **293**（§18.6.2，PDF 503–504 / 印刷 480–481）：两阶段提案没有给出 \(\alpha_1,\alpha_2\) 如何分配总体 I 类错误，也没有给出第二阶段「有效果」检验的统计量；「area of inclusiveness」应为「inconclusiveness」（无定论区域）。
25. **294**（(18.23)，PDF 504 / 印刷 481）：概率监测只写 \(P\{\text{越过安全性停止边界}\mid n_k,P_k\}<\alpha\)，没有定义边界、事件概率模型或序贯算法；无法直接执行。

**另记拼写/排版**：PDF 490 的「132β s」缺空格；PDF 497 的 (18.12) 有 \(2'\)；PDF 502 的 \(\theta_{UI}\)；译本 `chapter25.html` 的 Table 18.3 第一列空白、(18.20) 缺失。以上均为排版/译本问题，不改变统计内容。

## 复习验收清单（25 项）

1. 我能说出《孤儿药法》的 200,000 人定义、四项激励，以及「不另设法定标准」的含义。
2. 我能解释实质性证据与 21 CFR 314.126(a) 的关系。
3. 我能列出自然史研究的四类用途，并说明外部对照的至少三个可比性问题。
4. 我能复述 Grady (2017) 的伦理原则，并解释 2:1 分配与 n-of-1 的伦理作用。
5. 我能说明生物标志物富集的前提、五个特点与三个优势。
6. 我能区分再现概率、可推广概率与敏感度指数。
7. 我能列出罕见病样本量的四种替代进路，并说明「分析与样本量方法一致」。
8. 我能写出完全 n-of-1 的 \(2^p\) 序列数，并画出 \(p=2\) 的四条序列。
9. 我能读懂 Table 18.1，并说明 \(p=3\) 与 \(p=4\) 的序列数。
10. 我能说出 n-of-1 的五个优点与两个局限。
11. 我能区分两阶段无缝的 SS/SD/DS/DD，并说明哪一类可借成组序贯方法。
12. 我能区分 umbrella / basket / platform，并指出 Table 18.3 的名称是教学标注。
13. 我能说明贝叶斯借用的三个风险与敏感性分析的作用。
14. 我能写出 18.M 的模型，并指出 \(j=1\) 携带效应的问题。
15. 我能写出矩估计 \(\beta=(X'X)^-X'L\)，并解释 \(\sum\beta^2=1/11\) 与 \(1/12\) 的来源。
16. 我能把 Table 18.4/18.5 的行序映射到 Table 18.1，并说明置换。
17. 我能写出 \(\tilde D\) 的期望、方差、检验统计量与置信区间，并指出书里的 \(\hat\sigma_e^2\) 与 \(16n-5\) 问题。
18. 我能解释 \(\pm20\%\) 规则、样本量公式与比值/对数尺度。
19. 我能复算 Table 18.6–18.8 的至少三个边界，并说明分支切换。
20. 我能写出 \(T_k=\sum p_i\)、停止规则、继续概率、误差消耗与校正 p 值。
21. 我能说明 \(\alpha_2\) 是边界而不是 p 值，并能解释为什么它可以大于 .05。
22. 我能说明 PCI 的三个问题（\(z\)、\(\hat\sigma_i\) 量纲、相对效率反向）与样本重叠问题。
23. 我能说明再现概率的点估计为什么偏乐观，以及下置信限/贝叶斯定义的作用。
24. 我能区分「有效果」「并非无效果」「无定论」，并用 CI 与 \(\theta_L,\theta_U\) 判断能宣称什么。
25. 我能对一份罕见病开发方案做结构化审查，至少问出样本量进路、设计类别、携带效应、结论措辞、操作偏倚五个问题。

## R 运行输出（原样）

`code/chapter-18.R` 在 R 4.6.0 下运行，退出码 0。以下为 `/tmp/ch18-out.txt` 的原样输出；**教学实现，不是原书代码/SAS 输出**。

```text
== 1. 完全 n-of-1 设计的序列数 ==
p = 2: 4 条序列（2^p = 4），每条 p 个给药周期
p = 3: 8 条序列（2^p = 8），每条 p 个给药周期
p = 4: 16 条序列（2^p = 16），每条 p 个给药周期
原书 Table 18.1 的 16 条 4 周期序列（按书中行号）：
      [,1] [,2] [,3] [,4]
 [1,] "R"  "R"  "R"  "R" 
 [2,] "R"  "T"  "R"  "R" 
 [3,] "T"  "T"  "R"  "R" 
 [4,] "T"  "R"  "R"  "R" 
 [5,] "R"  "R"  "T"  "R" 
 [6,] "R"  "T"  "T"  "T" 
 [7,] "T"  "R"  "T"  "R" 
 [8,] "T"  "T"  "T"  "T" 
 [9,] "R"  "R"  "R"  "T" 
[10,] "R"  "R"  "T"  "T" 
[11,] "R"  "T"  "R"  "T" 
[12,] "R"  "T"  "T"  "R" 
[13,] "T"  "R"  "R"  "T" 
[14,] "T"  "R"  "T"  "T" 
[15,] "T"  "T"  "R"  "T" 
[16,] "T"  "T"  "T"  "R" 

== 2. 设计矩阵与秩 ==
X 的维数： 64 x 21 ；秩： 21 
sum(beta_D^2) = 0.09090909  => Var = sigma_e^2 * 0.09090909 / n
sum(beta_C^2) = 0.1212121  => Var = sigma_e^2 * 0.1212121 / n
若按原书方差 sigma_e^2/(11n) 与 4sigma_e^2/(33n)，系数应除以 264：
  D: sum((264*beta_D)^2)/264^2 = 0.09090909 
  C: sum((264*beta_C)^2)/264^2 = 0.1212121 

按原书 Table 18.4 行顺序重排后的 D 系数：
      [,1] [,2] [,3] [,4]
 [1,]    3   -1   -1   -1
 [2,]   -3   -7   -7   17
 [3,]   -5   -9   15   -1
 [4,]  -11  -15    9   17
 [5,]   -5   15   -1   -9
 [6,]  -11    9   -7    9
 [7,]  -13    7   15   -9
 [8,]  -19    1    9    9
 [9,]   19   -1   -9   -9
[10,]   13   -7  -15    9
[11,]   11   -9    7   -9
[12,]    5  -15    1    9
[13,]   11   15   -9  -17
[14,]    5    9  -15    1
[15,]    3    7    7  -17
[16,]   -3    1    1    1

按原书 Table 18.5 行顺序重排后的 C 系数：
      [,1] [,2] [,3] [,4]
 [1,]   12   -4   -4   -4
 [2,]   10   -6   -6    2
 [3,]    2  -14   -6   18
 [4,]    0  -16   -8   24
 [5,]    2   -6   18  -14
 [6,]    0   -8   16   -8
 [7,]   -8  -16   16    8
 [8,]  -10  -18   14   14
 [9,]   10   18  -14  -14
[10,]    8   16  -16   -8
[11,]    0    8  -16    8
[12,]   -2    6  -18   14
[13,]    0   16    8  -24
[14,]   -2   14    6  -18
[15,]  -10    6    6   -2
[16,]  -12    4    4    4

Table 18.4 最大绝对差： 0 
Table 18.5 最大绝对差： 0 
Table 18.4/18.5 的 16 行顺序对应 Table 18.1 的行号：
1 9 5 10 2 11 12 6 4 13 7 14 3 15 16 8 

不含携带效应：sum(beta_D0^2) = 0.08333333  => Var = sigma_e^2/(12n)

== 3. 两阶段停止边界 ==
Table 18.6 复算（行：单侧 alpha；列：alpha1）：
alpha = 0.025: 0.2050 0.1832 0.1564 0.1200 — — 
alpha = 0.05 : 0.3050 0.2928 0.2796 0.2649 0.2486 0.2300 
Table 18.7 复算（b1 = 0.15, alpha = 0.025）：
0.2154 0.1871 0.1566 0.1200 0.0250 
Table 18.7 复算（b1 = 0.20, alpha = 0.05）：
0.3333 0.3155 0.2967 0.2767 0.2554 
Table 18.8 复算（futility only）：
alpha = 0.025, b1 = 0.1/0.2/0.3/0.4:  0.3000 0.2250 0.2236 0.2236 
alpha = 0.050, b1 = 0.1/0.2/0.3/0.4:  0.5500 0.3500 0.3167 0.3162 
注：b1 = 0.3 在 alpha = 0.025 时，第一分支的候选值 0.2333 小于 b1，
    须切换到第二分支 sqrt(2*alpha) = 0.2236；表中数值与此一致。

== 4. 两阶段设计的校正 p 值 ==
仅有效性停止：alpha1 = 0.01, alpha2 = 0.2928
  T = 0.04 -> 校正 p = 0.01045
  T = 0.08 -> 校正 p = 0.01245
  T = 0.25 -> 校正 p = 0.03880
  T = 0.30 -> 校正 p = 0.05205（因无效性停止）
有效性+无效性：alpha1 = 0.01, b1 = 0.15, alpha2 = 0.1871
  T = 0.15 -> 校正 p = 0.0198（< 0.025）
仅无效性：b1 = 0.20, alpha2 = 0.3500
  T = 0.30 -> 校正 p = 0.0400（< 0.05）

== 5. 完全 n-of-1 设计的样本量 ==
CV = 0.20, nabla = 0.20: n = 1/序列, df = 11, 总 N = 16
CV = 0.25, nabla = 0.20: n = 2/序列, df = 27, 总 N = 32
CV = 0.30, nabla = 0.20: n = 2/序列, df = 27, 总 N = 32
CV = 0.40, nabla = 0.20: n = 4/序列, df = 59, 总 N = 64
正态近似（不迭代 df）：
  CV = 0.20: n >= 0.779 => 总 N = 16
  CV = 0.25: n >= 1.216 => 总 N = 32
  CV = 0.30: n >= 1.752 => 总 N = 32
  CV = 0.40: n >= 3.114 => 总 N = 64
比值终点（CV = 0.30）：
  delta = 0.90: n = 1/序列, 总 N = 16
  delta = 0.95: n = 1/序列, 总 N = 16
  delta = 1.00: n = 2/序列, 总 N = 32
  delta = 1.10: n = 5/序列, 总 N = 80

== 6. PCI 与相对效率（教学构造）==
CI 宽度：n1 = 12: 8.002；n1+n2 = 30: 4.555；N = 40: 3.681
宽度比：w1/w2 = 1.757；w1/wN = 2.174
方差比（标准相对效率）：(s1/s2)^2 = 1.235；(s1/sN)^2 = 1.417
注：原书定义 R_ij = sigma_i/sigma_j；按方差比应取平方或倒数。

== 7. 再现概率（教学构造）==
未来总 N = 20（每组 10）：再现概率 = 0.4750
未来总 N = 40（每组 20）：再现概率 = 0.7653
未来总 N = 80（每组 40）：再现概率 = 0.9667

== 8. 概率监测：单次安全性边界（教学构造）==
n = 20: 边界 k = 5, P(X >= k | p0 = .10) = 0.0432
n = 30: 边界 k = 7, P(X >= k | p0 = .10) = 0.0258
n = 40: 边界 k = 8, P(X >= k | p0 = .10) = 0.0419
n = 50: 边界 k = 10, P(X >= k | p0 = .10) = 0.0245
n = 60: 边界 k = 11, P(X >= k | p0 = .10) = 0.0342
注：原书 (18.23) 只给出原则，没有给出边界与序贯监测的具体算法；
    这里是单次监测的教学演示，不是原书例子。

== 运行结束 ==

== 9. 案例 18.1（教学构造，非原书数据）==
16 条序列的单元均值（行=序列，列=周期）：
        [,1]   [,2]   [,3]   [,4]
 [1,]  9.420  9.794  9.965 10.388
 [2,] 10.537 15.389 13.644 12.313
 [3,] 10.664 12.006 11.353  9.694
 [4,] 12.844 11.540 13.625 13.004
 [5,] 11.563  8.438 10.817  9.881
 [6,] 12.207 13.031 12.830 14.371
 [7,] 14.082 12.284 14.027 12.412
 [8,]  6.907  7.448  9.361  9.333
 [9,]  8.696  7.714  9.905 11.749
[10,] 11.108  9.955 12.954 15.156
[11,]  9.740 13.050 10.633 11.839
[12,]  8.400 12.328 12.707 12.086
[13,] 13.206 11.343 10.682 14.653
[14,] 10.635 10.399 12.050 12.876
[15,] 13.073 16.318 12.115 14.251
[16,] 12.068 13.900 14.534 13.183
D_tilde = 2.1028；C_tilde = 0.7676
sigma_e^2 = 2.7195；df = 139；se(D) = 0.2871；se(C) = 0.3315
90% CI for D: [1.6275, 2.5782]；95% CI: [1.5352, 2.6704]
TOST p (lower, upper) = (0.00000, 0.63961)；max = 0.63961
theta = 20% x mu_R = 2.00；90% CI 是否完全落在 ±theta 内：否
```




