# 第 16 章　精准医学

> 第 15 章讲的是「同一个分子」不成立时，怎样用统计证据说明两个产品可以互相替代；第 16 章换了一个问题：**当「同一种病」这个前提也不成立时，怎样把治疗效应定义在一个由诊断检验筛出来的亚组上？**
>
> 本章印刷 411–432 / PDF 434–455（印刷 432、PDF 455 为章末空白页），译本 `chapter23.html`。原书本章有 **Table 16.1–16.4、Figure 16.1–16.4** 与编号公式 **(16.1)–(16.5)**。本讲做 3 幅教学图（均非原书图片）：图 16.1 用交互流程图重绘原书 Figure 16.1–16.4 的四种设计；图 16.2 把 PPV、患病率与误分类偏倚放在同一张图上；图 16.3 演示误分类下朴素区间覆盖率为什么会塌到接近零。原书没有随书程序；`code/chapter-16.R` 是教学实现，不是原书代码/SAS 输出。
>
> 一句话主线：**精准医学把「平均患者」换成「生物标志物阳性的亚组」，但诊断检验并不完美；于是治疗效应的估计目标（真阳性人群的 ATE）与可观测数据（诊断阳性人群的对比）之间，差了一个阳性预测值 \(\gamma\)。** 本章的统计难点不是「亚组分析」，而是**误分类**：谁被纳入、谁被算作阳性、\(\gamma\) 从哪里来、它能不能与治疗效应同时估计。

**建议分三遍读**：第一遍读 16.1–16.2（传统医学、精准医学、个体化医学、Table 16.1–16.2）；第二遍读 16.3（四种设计、误分类偏倚 (16.2)、混合模型 (16.3)、EM 与自助法 (16.4)–(16.5)、模拟结果）；第三遍读 16.4–16.5（替代富集设计、Table 16.4、\(\theta_1\)–\(\theta_5\)、贝叶斯后验、文献评述）。本章的公式密度低于第 14–15 章，但**概念陷阱最多**：设计字母与图号错位、混合密度写成乘积、后验均值写成相加、\(\theta_1\)–\(\theta_5\) 的下标错位。读的时候要同时问三件事：**这个设计能估什么？这个估计量对应哪个总体？这个 \(\gamma\) 是从数据里估的还是外部给的？**

**数据说明**：原书没有公开的受试者级数据；Table 16.1 是 FDA 说明书中的汇总表，Table 16.2 是定性对照表，Table 16.3–16.4 是总体均值的记号表，16.3.3 是 Liu et al. (2009) 的模拟结果（原书只给文字，没有给模拟数据）。本讲的数值例子、模拟与交互图读数均为**教学构造**，不是原书数据，也不构成监管或临床建议。公式与表格以英文 PDF（印刷 411–432 / PDF 434–455）为准；译本 `chapter23.html` 用于对照中文表述。原书部分公式的排版/下标有误，本讲逐处标注；不能确认的地方会明说。

## 学习目标

学完这一讲，你应该能：

1. 区分传统医学、精准医学与个体化（个性化）医学，并说明三者在**推断单位**上的差别（平均患者 / 亚组 / 个体）；
2. 说明生物标志物驱动的富集设计与靶向临床试验的基本结构，以及为什么诊断检验的准确性是试验设计的一部分；
3. 逐行读出 Table 16.1 的 HER2 亚组结果，解释相对危险度小于 1 的含义、2+ 与 3+ 的差别、以及亚组计数与合计不一致的 18 例；
4. 说明 HercepTest 在 2+ 与 3+ 之间约 10% 的不一致为什么是误分类问题的现实来源；
5. 写出误分类偏倚公式 (16.2)，推导偏倚方向，并说明它在什么条件下会**低估**真阳性人群的治疗效应；
6. 用敏感度、特异度与患病率计算 PPV，复算书里的 67.86%，并说明 PPV 随患病率递增；
7. 写出朴素两样本 t 检验与置信区间，说明为什么在误分类下覆盖率会崩溃；
8. 写出两成分混合模型与完全数据对数似然 (16.4)，指出书里 (16.3) 的乘积形式为什么不是混合密度；
9. 写出 EM 的 E 步与 M 步，说明 \(\gamma\) 的可识别性问题，以及为什么验证得到的 \(\gamma\) 必须固定而不是只当初始值；
10. 说明参数化自助法的步骤与检验 (16.5)，解释 \(\hat\theta/S_B\ge z_{\alpha/2}\) 的含义；
11. 读出 16.3.3 的模拟结论，核对 288 个组合的来源，并指出「14.6%」与门槛不一致的问题；
12. 读出 Table 16.4 的四格结构，说明 \(\theta_1\)–\(\theta_5\) 各自想估计什么，并指出印刷公式的下标/权重错误；
13. 说明设计 C 与设计 D 的区别，以及设计 D 为什么能提供 \(\gamma_1,\gamma_2,\delta\) 的信息；
14. 写出贝叶斯模型的三组先验与条件后验，说明 \(\theta\) 的后验均值为什么是**差**而不是和；
15. 对一份靶向治疗的富集试验做结构化审查：诊断检验、目标总体、\(\gamma\) 来源、设计、估计量、敏感度分析与监管声明。

## 先修检查

| 概念 | 在哪讲过 | 一句话回顾 |
|---|---|---|
| 两样本 t 检验与合并方差 | 第 1、3 章 | \(s_p^2\) 是两组样本方差的加权平均；CI 与双侧 t 检验对偶 |
| 混合分布 | 第 10 章 | 两个正态按比例混合；均值是加权平均，方差多了成分间差异项 |
| EM 算法 | 第 10 章 | E 步算潜变量的条件期望，M 步最大化完全数据似然；可能停在局部极大 |
| 贝叶斯后验 | 第 9、11 章 | 先验 × 似然 → 后验；共轭先验给出闭式条件后验 |
| 参数化自助法 | 第 9、15 章 | 用拟合模型生成 \(B\) 个样本，重复估计得到标准误 |
| 诊断检验指标 | 第 2、11 章 | 敏感度、特异度、PPV、NPV；PPV 依赖患病率 |
| 富集设计 | 第 13 章 | 只纳入最可能应答的亚组；提高效率但限制外推 |
| 自适应设计 | 第 13 章 | 期中依据生物标志物或早期结局调整人群/治疗 |
| 亚组分析 | 第 7、11 章 | 亚组效应估计与交互检验；多重性与假阳性 |
| 监管证据标准 | 第 1、2 章 | 充分且良好对照的研究；终点、人群、分析预设定 |

**术语约定**：本章的 **precision medicine (PM)** 译作「精准医学」；**personalized medicine / individualized medicine** 译作「个体化医学 / 个性化医学」；**biomarker-driven clinical trial** 译作「生物标志物驱动的临床试验」；**enrichment design** 译作「富集设计」；**targeted clinical trial** 译作「靶向临床试验」；**molecular target** 译作「分子靶点」；**companion diagnostic** 译作「伴随诊断」；**positive predictive value (PPV)** 译作「阳性预测值」；**negative predictive value (NPV)** 译作「阴性预测值」；**sensitivity / specificity** 译作「敏感度 / 特异度」；**misclassification** 译作「误分类」；**latent variable** 译作「潜变量」；**mixture model** 译作「混合模型」；**complete-data log-likelihood** 译作「完全数据对数似然」；**parametric bootstrap** 译作「参数化自助法」；**adaptive signature design** 译作「自适应特征设计」（也译「自适应标签设计」）；**drop-the-losers** 译作「弃输家设计」。书里的 **precision** 有时指「精密度」，有时指「精准医学」的「精准」，读的时候要看清。

## 16.1 引言：从「平均患者」到「特定亚组」

（印刷 411–412 / PDF 434–435）

在临床试验中，评价在研试验治疗安全性与疗效的典型做法是：先依据充分且良好对照的临床研究数据，检验「疗效上无治疗差异」的原假设；若结果显著，拒绝原假设，接受「存在有利于试验治疗的差异」的备择假设。当差异确实存在时，若试验有足够效能检出临床重要差异，便宣称试验治疗有效；若耐受性良好且无明显安全性顾虑，监管机构（如 FDA）审评并批准。书里把基于这一典型做法开发的医学称为**传统医学**（traditional medicine）。

传统路径的核心是**平均效应**：在入组的总体中估计一个平均治疗效应，用假设检验与置信区间判断它是否为零或是否超过界值。它默认入组总体是同质的——至少，治疗效应在总体内不存在按生物学特征的系统性差异。精准医学挑战的正是这个默认。

2015 年 1 月 20 日，奥巴马总统在国情咨文中宣布启动**精准医学倡议**（Precision Medicine Initiative）：一项旨在革新健康改善与疾病治疗方式的研究努力。书里引用的表述是：精准医学考虑人们在基因、环境与生活方式上的个体差异；传统路径下多数治疗是为「平均患者」设计的，这种「一刀切」的做法对某些患者很成功，对另一些却不然；精准医学则让医务人员能够针对具体疾病实施靶向治疗（News Release, 2015）。作为响应，NIH 随后启动了精准医学队列资助项目，依据个体的遗传学与其他个人特征开发治疗（McCarthy, 2015）。

这里要区分三个层次，后面的所有统计问题都从这里长出来：

| 层次 | 推断单位 | 目标 | 统计问题 |
|---|---|---|---|
| 传统医学 | 入组总体 | 平均治疗效应 | 假设检验、置信区间、样本量 |
| 精准医学 | 生物标志物阳性的**亚组** | 亚组平均治疗效应 | 诊断准确性、误分类、亚组识别、外推 |
| 个体化医学 | **单个患者** | 个体治疗效应 | n-of-1、个体内变异、动态治疗 regime |

书里把 precision medicine 与 personalized medicine 当作两个不同的概念（16.2.3）；但在监管文件与媒体中，两者常被混用。本讲按书里的区分讲，并在 16.2.3 指出这个区分在统计上意味着什么、哪里不成立。

**本章路线**：16.2 讲精准医学的概念、生物标志物驱动的试验与 Table 16.1–16.2；16.3 讲设计与分析（Figure 16.1–16.4、Table 16.3、误分类偏倚、混合模型、EM、自助法、模拟）；16.4 讲替代富集设计（Table 16.4、\(\theta_1\)–\(\theta_5\)、贝叶斯方法、文献评述）；16.5 是结语。

## 16.2 精准医学的概念

（印刷 412–415 / PDF 435–438）

### 16.2.1 定义：分类到亚组，不是为每个人造一种药

书里引用美国国家研究委员会（NRC, 2011）的定义：精准医学是一种医学模式，主张对医疗保健加以定制，使医学决策、实践和/或产品切合个体患者。在这个模式中，常采用诊断检验，在患者的遗传学或其他分子或细胞分析背景下选择适宜且最优的疗法。可用的工具包括分子诊断、影像学与分析/软件。

NRC 的定义有一个容易被忽略的限定：精准医学**不是**字面意义上为某一位患者创造独有的药物或器械，而是**把个体划分到若干亚组**的能力——这些亚组在对特定疾病的易感性、疾病的生物学和/或预后、或对特定治疗的应答上不同。换句话说，精准医学的统计对象仍然是**组**，只是这个组比传统试验的入组总体更窄、更同质。

由此产生两个关键点：

1. **生物标志物是入选/分层变量，不是普通基线协变量。** 它决定谁进入试验、谁被分析；它的测量误差直接改变估计目标。
2. **诊断检验不完美。** 书里说：实践中可能不存在能够判定某一给定患者是否带有分子靶点的完美诊断工具；可能出现的误分类会在靶向临床试验的治疗效应评价中造成显著偏倚，它「或许是精准医学中最具挑战性的问题」。

这句话是本章的题眼。后面的 (16.2)、混合模型、EM、贝叶斯，都是为了处理「诊断阳性 ≠ 真阳性」这一件事。

### 16.2.2 生物标志物驱动的临床试验：Herceptin 的例子

（印刷 412–414 / PDF 435–437）

随着「-组学」（基因组学、蛋白质组学等）技术的发展，把生物标志物信息纳入期中决策的临床试验设计受到广泛关注。书里把生物标志物的作用分成两类：

- **期中研究人群选择**：生物标志物富集设计（biomarker-enrichment design）——只纳入标志物阳性的患者；
- **期中治疗选择**：生物标志物引导的自适应设计（biomarker-informed adaptive design）——用标志物信息在多个治疗/剂量中选。

生物标志物通常是提示主要终点行为的**短期终点**。在富集设计中，临床医生最关心的是识别「带有在研疾病靶点、且最可能对在研治疗产生应答」的患者。实践中用**富集过程**（enrichment process）识别目标人群；使用富集设计的临床试验称为**靶向临床试验**（targeted clinical trials）。

人类基因组计划完成后，可以在分子水平识别疾病靶点；微阵列、聚合酶链反应（PCR）、mRNA 转录谱分析等生物技术使疾病检测的诊断器械成为可能（FDA, 2005, 2007）。随后可以针对最可能受益的患者开发特异于特定分子靶点的治疗。书里的典型例子是 **Herceptin（曲妥珠单抗）**：靶向 HER2（人表皮生长因子受体）蛋白过表达的转移性乳腺癌患者。

原书用 **Table 16.1** 汇总 HER2 过表达/扩增与治疗效应的关系。下表逐行转录（印刷 413 / PDF 436）：

| HER2 检定结果 | 患者例数 | 死亡率的相对危险度（95% CI） |
|---|---:|---:|
| CTA 2+ 或 3+ | 469 | 0.80 (0.64, 1.00) |
| FISH (+) | 325 | 0.70 (0.53, 0.91) |
| FISH (−) | 126 | 1.06 (0.70, 1.63) |
| CTA 2+ | 120 | 1.26 (0.82, 1.94) |
| FISH (+) | 32 | 1.31 (0.53, 3.27) |
| FISH (−) | 83 | 1.11 (0.68, 1.82) |
| CTA 3+ | 349 | 0.70 (0.51, 0.89) |
| FISH (+) | 293 | 0.67 (0.51, 0.89) |
| FISH (−) | 43 | 0.88 (0.39, 1.98) |

资料来源：U.S. FDA Annotated Redlined Draft Package Insert for Herceptin, Rockville, Maryland, 2006。

**怎么读这张表**：

1. **相对危险度小于 1 表示获益**（死亡率降低）。CTA 3+ 的 RR=0.70 (0.51, 0.89)，区间不含 1，说明 Herceptin 加化疗在 3+ 患者中显著降低死亡风险；CTA 2+ 的 RR=1.26 (0.82, 1.94)，区间含 1，未见显著获益。书里的文字结论是：3+ 患者有统计学显著的附加生存获益，2+ 患者没有。
2. **CTA 2+ 或 3+ 合计**的 RR=0.80 (0.64, 1.00)，上限恰好等于 1.00。按 95% CI 判定，它处在「不显著」的边界；原表列出该合计行，但正文没有讨论它的边界与解释。这是一个值得注意的细节（问题 227）。
3. **FISH 亚组与 CTA 亚组的计数对不上**：CTA 2+ 或 3+ 共 469 例，但 FISH(+) 325 + FISH(−) 126 = 451，差 18 例；CTA 2+ 120 例，FISH(+) 32 + FISH(−) 83 = 115，差 5 例；CTA 3+ 349 例，FISH(+) 293 + FISH(−) 43 = 336，差 13 例。18 = 5 + 13，说明有 18 例没有 FISH 结果。原表没有说明这 18 例如何处理（问题 227）。
4. **FISH(−) 的 3+ 亚组只有 43 例**，RR=0.88 (0.39, 1.98)，区间很宽；FISH(+) 的 2+ 亚组只有 32 例，RR=1.31 (0.53, 3.27)，更宽。这些小亚组的「不显著」不能直接解读为「无效」，因为效能很低。
5. **FISH 不是 IHC 评分**：FISH 检测 HER2 基因扩增，结果是阳性/阴性；CTA（clinical trial assay）是研究性免疫组化（IHC）检定，采用 0、1+、2+、3+ 四点有序评分。书里的文字说「FISH 或 CTA 评分为 2+ 的患者」，把两种检定的读数混在一起；FISH 没有 2+ 评分（问题 228）。

**10% 的不一致**：HercepTest（商业化的 HER2 蛋白过表达 IHC 检定）的决定摘要指出，约 10% 的样本在 2+ 与 3+ 染色强度之间结果不一致。换言之，某些被测评分为 3+ 的患者实际可能是 2+，反之亦然。这正是 16.3 的误分类模型要处理的情形：**入组依据的是检验读数，不是真实靶点状态**。

靶向治疗的开发涉及一个转化链：从分子靶点诊断器械的准确性与精密度，转化到针对带靶点患者人群的治疗效果与安全性。因此，靶向治疗的评价远比传统药物复杂。2005 年 4 月，FDA 发布《药物与诊断协同开发概念文件》（The Drug-Diagnostic Co-development Concept Paper），把诊断器械与治疗药物放在同一个开发计划里。

书里还指出一个关键的效率问题：带靶点与不带靶点的受试者可能对治疗有不同效应量——带靶点者效应大，不带靶点者效应小；检出较大效应量所需样本量较少。传统试验若只检出**合并**效应量，可能得出「无效」的结论，而事实上治疗对靶点阳性患者有效。因此，识别靶点阳性患者是精准医学的前提。反过来，富集设计把资源集中在最可能受益的亚组，但也把**诊断检验的准确性**变成了试验成败的一部分。

### 16.2.3 精准医学与个体化医学：一个统计上不成立的二分法？

（印刷 414–415 / PDF 437–438）

书里先引用 NRC 的区分：精准医学是把个体分类到亚组，个体化（personalized/individualized）医学是针对单个患者的定制。然后给出一个**统计学**读法：

> 统计学上，precision 通常指观测数据与真值接近的程度；接近程度高即精密度高。因此，精密度与观测数据相关的变异度有关。实践中，与观测数据相关的变异度包括：(i) 受试者内变异度，(ii) 受试者间变异度，(iii) 受试者与治疗交互作用引起的变异度。于是，精准医学可以被视为在均值反应之差固定的假定下，识别具有更大效应量（即更小变异度）的亚组人群。因此，精准医学着眼于最小化受试者间变异度，而个体化医学着眼于最小化受试者内变异度。

这段话有两个问题。第一，**术语混用**：统计学上 precision 通常指估计量的重复性/方差，accuracy 才指「与真值接近」；书里把 precision 定义成 accuracy，再用变异度解释 precision（问题 231）。第二，**「最小化变异度」不是治疗效应**：精准医学的收益来自亚组**效应量更大**（或风险-获益更优），不是把方差变小；把 precision medicine 说成「最小化受试者间变异度」是把**估计精度**与**效应异质性**混为一谈。

原书用 **Table 16.2** 对照三种医学。下表逐行转录（印刷 415 / PDF 438）：

| 特征 | 传统医学 | 精准医学 | 个体化医学$^a$ |
|---|---|---|---|
| 活性成分 | 单一 | 单一 | 多种 |
| 目标人群 | 人群 | 人群 | 个体 |
| 主要关注点 | 均值 | 受试者间变异度 | 受试者内变异度 |
| 剂量/给药方案 | 固定 | 固定 | 灵活 |
| 受益者 | 平均患者 | 患者亚组 | 个体患者 |
| 统计方法 | 假设检验 / 置信区间 | 假设检验 / 置信区间 | 假设检验 / 置信区间 |
| 生物标志物的使用 | 否 | 是 | 是 |
| 盲法 | 是 | 是 | 可能难以实现 |
| 目标 | 准确性 | 准确性 / 精密度 | 准确性 / 精密度 / 再现性 |
| 研究设计 | 平行 / 交叉 | 平行 / 交叉 / 自适应设计 | 平行 / 交叉 / 自适应设计 |
| 成功概率 | 低 | 偏低至中等 | 高 |

$^a$ Personalized medicine = individualized medicine（个体化医学）。

**表格的三个内部矛盾**（问题 226、230）：

1. **目标人群行**：精准医学列写「人群」（Population），但受益者行写「患者亚组」，16.2.1 的定义也说精准医学是「分类到亚组」。若目标人群仍是「人群」，精准医学与传统医学在这一行没有区别；按定义应写「亚组」。
2. **统计方法行**：三列完全相同（假设检验/置信区间），既不能支持精准医学 vs 个体化医学的区分，也与 16.4 的贝叶斯方法不一致。表格想表达的是「推断单位变了」，但统计方法一栏没有体现。
3. **成功概率行**：「Mild-to-moderate」不是规范的概率术语（mild 通常形容不良事件），三档（low / mild-to-moderate / high）也没有定义或数据来源。

**教学补充：三种「精度」要分开**：

- **准确度（accuracy）**：估计量或检验结果与真值的接近程度，偏倚是它的反面；
- **精密度（precision）**：重复测量/重复试验的接近程度，方差是它的反面；
- **再现性（reproducibility）**：换一个团队、换一个时间、换一个数据集，结论是否还能复现（第 9 章）。

精准医学的统计收益主要来自**效应异质性**：如果亚组的治疗效应更大，同样的样本量可以得到更高的效能；代价是**亚组识别**与**诊断准确性**。个体化医学的统计收益主要来自**个体内变异**的建模：如果个体内变异小、个体间变异大，n-of-1 或交替设计可以更精确地估计个体效应；代价是**可推广性**与**监管接受度**。把两者都归结为「最小化某种变异度」会掩盖这些取舍。

**监管含义**：精准医学的标签通常写着「用于 HER2 过表达的乳腺癌患者」这类**伴随诊断**限定；个体化医学目前没有成熟的监管路径（除了 n-of-1 试验的探索性使用）。书里在 16.5 把个体化医学与中医药（第 12 章）联系起来，这是作者的观点，不是监管统计的结论；本讲把它标为「作者观点」。

## 16.3 精准医学的设计与分析

（印刷 415–423 / PDF 438–446）

### 16.3.1 研究设计：四种图、四个问题

（印刷 415–417 / PDF 438–440）

FDA 的药物与诊断协同开发概念文件指出，评价靶向治疗的有用设计之一是**富集设计**。富集设计下，靶向临床试验分两个阶段：第一阶段是**富集阶段**，用诊断器械检测每位患者的预定分子靶点；然后，诊断阳性的患者随机接受靶向治疗或同期对照。

书里指出：实践中没有诊断检验是完美的、具有 100% 的 PPV。因此，富集设计下入组的一些患者可能并不带靶点，药物对分子靶点的治疗效应可能因误分类而被**低估**（Liu and Chow, 2008）。Liu et al. (2009) 提出用 EM 算法结合自助法获得治疗效应的推断；但他们的方法依赖诊断器械的准确性与可靠性。差的器械可能导致大比例误分类，影响真实治疗效应的评估。本书作者提出：为克服（校正）诊断器械不准确的问题，可以用**贝叶斯方法 + EM + 自助法**，在 FDA 推荐的各种设计下获得更准确、更可靠的估计。

FDA 概念文件里的四个设计，原书转录为 Figure 16.1–16.4。先按原书顺序列出（图号按英文 PDF）：

| 原书图 | 原书名称 | 结构与问题 |
|---|---|---|
| Figure 16.1 | Design A — Targeted clinical trials under an enrichment design | 所有受试者都诊断，但**结果不用于随机化**；全部受试者随机到 T 或 C。目标是**未选择总体**的平均效应。 |
| Figure 16.2 | Design B — Enrichment design for patients with positive results | 所有受试者诊断；**只有诊断阳性者**随机到 T 或 C，阴性者不入组。目标是**诊断阳性总体**的效应。 |
| Figure 16.3 | Design C — Enrichment design for patients with and without molecular targets | 所有受试者在随机化时已诊断；阳性者随机到 T/C，阴性者也随机到 T/C。可以分别估阳性/阴性亚组的效应。 |
| Figure 16.4 | Design D — Alternative enrichment design for targeted clinical trials | 一部分受试者**不做诊断**直接随机；另一部分（子集）诊断，阳性者随机、阴性者随机。用来同时获得 \(\gamma_1,\gamma_2,\delta\) 的信息。 |

**一个必须先说的错位**：原书 16.3.1 的正文在讲「设计 A」时写「诊断阳性者按 1:1 随机……（see Figure 16.2）」，但 Figure 16.2 的图题是 Design B；紧接着 16.3.2 开头说「Under Design B (Figure 16.2)……估计真正带靶点患者的效应」。也就是说，**设计 A 的图（Figure 16.1）画的是「全部随机」，但正文把设计 A 描述成「只随机阳性者」——那其实是 Figure 16.2/Design B 的结构**（问题 232）。按图题与本讲的重绘：Figure 16.1/Design A 是「全员诊断、全员随机、诊断结果不用于随机化」；Figure 16.2/Design B 是「全员诊断、阳性才随机」。读原书时要按**图**而不是按正文的字母。

另外，书里把 Liu et al. (2009) 的方法说成「在富集设计（设计 A）下」，后面又写「Under Design B (Figure 16.2)……」，两个字母指同一件事（16.3.2 的分析针对的是「诊断阳性者被随机」的设计，即 Figure 16.2）。本讲统一用**图号**指代设计，避免字母歧义。

**Table 16.3** 给出 Design B 下按治疗与诊断划分的总体均值（印刷 417 / PDF 440）：

| 诊断阳性 | 真实靶点状态 | 诊断指示 | 试验组 | 对照组 | 差值 |
|---|---|---|---|---|---|
| + | + | \(\gamma_1\) | \(\mu_{T+}\) | \(\mu_{C+}\) | \(\mu_{T+}-\mu_{C+}\) |
| + | − | \(1-\gamma_1\) | \(\mu_{T-}\) | \(\mu_{C-}\) | \(\mu_{T-}-\mu_{C-}\) |

注：\(\gamma\) 为阳性预测值。

这里出现了本章第一个记号不一致：**Table 16.3 写 \(\gamma_1\)，正文 (16.2) 写 \(\gamma\)**；到 Table 16.4 又出现 \(\gamma_1\)（诊断阳性）与 \(\gamma_2\)（诊断阴性）。按 Table 16.4 的注，\(\gamma_1\) 是诊断阳性者的 PPV，\(\gamma_2\) 是诊断阴性者的「PPV」——但诊断阴性者中真阳性的比例**不是** PPV，而是 1−NPV。书里把两个方向都叫 positive predictive value（问题 233）。本讲在 16.4 用 \(P(真+|诊断+)=\gamma_1\)、\(P(真+|诊断-)=\gamma_2\) 的记号，并注明 \(\gamma_2\) 不是 PPV。

## 图 16.1　四种富集设计的重绘（原书 Figure 16.1–16.4 的结构重绘）

<div class="viz" data-viz id="viz-16-designs">
  <div class="viz-head">
    <p class="viz-title">图 16.1　Design A–D 的纳入、诊断与随机化结构（原书 Figure 16.1–16.4 的结构重绘）</p>
    <p class="viz-sub">每一行是一条受试者流向：诊断 → 随机化 → 治疗。选择设计后，下方给出该设计能估的总体、需要的诊断信息与主要偏倚来源。结构按英文 PDF 印刷 416–417、424 的图；措辞与交互为本教程增补。原书图是方框流程图，本图改为流向矩阵以便比较，不是原书图片。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v16b-design">设计</label>
        <select id="v16b-design">
          <option value="A" selected>Design A（Fig 16.1）</option>
          <option value="B">Design B（Fig 16.2）</option>
          <option value="C">Design C（Fig 16.3）</option>
          <option value="D">Design D（Fig 16.4）</option>
        </select>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v16b-fig" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v16b-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v16b-fig");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var sel = document.getElementById("v16b-design");
    var read = document.getElementById("v16b-readout");
    /* 行：阳性诊断→随机、阴性诊断→随机、阴性诊断→不入组、未诊断→随机 */
    var rows = [
      { key: "pos", label: "诊断阳性 → 随机到 T/C", short: "诊断+" },
      { key: "neg", label: "诊断阴性 → 随机到 T/C", short: "诊断−" },
      { key: "negx", label: "诊断阴性 → 不入组", short: "诊断− 排除" },
      { key: "none", label: "未诊断 → 随机到 T/C", short: "未诊断" },
      { key: "all", label: "全员随机（诊断不用）", short: "全员" }
    ];
    var designs = {
      A: { name: "Design A", fig: "Figure 16.1",
        cells: { pos: null, neg: null, negx: null, none: null, all: "诊断结果不用于随机化；全部受试者随机到 T/C" },
        target: "未选择的入组总体（平均效应）",
        info: "诊断信息不进入分析；无法估计 PPV 的作用",
        bias: "若真阳性亚组效应更大，平均效应被稀释——不是误分类偏倚，而是目标总体本身更宽",
        note: "原书正文把「只随机阳性者」写成设计 A，与图不符（问题 232）。" },
      B: { name: "Design B", fig: "Figure 16.2",
        cells: { pos: "T/C 随机；分析纳入全部诊断阳性者", neg: null, negx: "诊断阴性者不入组", none: null },
        target: "诊断阳性总体；想估真阳性总体 θ=μT+−μC+",
        info: "PPV γ 由外部验证试验给出；试验内不可识别",
        bias: "误分类向下偏倚 (16.2)：−(1−γ)(θ−θ−)",
        note: "16.3.2–16.3.3 的 EM 与模拟都针对这个设计。" },
      C: { name: "Design C", fig: "Figure 16.3",
        cells: { pos: "T/C 随机；阳性亚组分析", neg: "T/C 随机；阴性亚组分析", negx: null, none: null },
        target: "阳性与阴性两个亚组各自的效应；也可合并",
        info: "两个亚组的 PPV 仍需外部信息；但亚组内部对比可直接估计",
        bias: "亚组内仍有误分类；阴性组的「真阳性」比例不是 PPV（问题 233）",
        note: "设计 C 让阴性者也随机，代价是样本量与伦理考量。" },
      D: { name: "Design D", fig: "Figure 16.4",
        cells: { pos: "子集诊断阳性 → T/C", neg: "子集诊断阴性 → T/C", negx: null, none: "一部分受试者不诊断、直接 T/C" },
        target: "同时获得 γ1、γ2 与 δ 的信息；可估计 θ1–θ5",
        info: "未诊断组提供总体参照；诊断子集提供 γ 的信息",
        bias: "仍需假定诊断子集的代表性；未诊断组的治疗效应是总体平均",
        note: "16.4.1 的 θ1–θ5 与 Table 16.4 针对设计 C/D 的亚组结构。" }
    };
    function draw() {
      var d = designs[sel.value];
      var chart = new P.Chart(host, {
        height: 320, margin: { top: 24, right: 24, bottom: 40, left: 200 },
        xDomain: [0, 10], yDomain: [0, rows.length],
        xTickValues: [], yTickValues: [], yGrid: false,
        xLabel: "", yLabel: ""
      });
      chart.setScales().axes();
      for (var i = 0; i < rows.length; i++) {
        var y = rows.length - 1 - i;
        var cell = d.cells[rows[i].key];
        var active = !!cell;
        chart.rect(0.15, y + 0.10, 9.5, 0.80, {
          color: active ? "var(--series-1)" : "var(--surface-2)",
          opacity: active ? 0.14 : 0.5, radius: 3,
          stroke: active ? "var(--series-1)" : "none", strokeWidth: active ? 1 : 0
        });
        chart.text(chart.m.left - 12, chart.y(y + 0.5), rows[i].label, {
          size: 10.5, anchor: "end", color: active ? "var(--ink)" : "var(--ink-3)"
        });
        chart.text(chart.x(0.35), chart.y(y + 0.5), cell || "不适用", {
          size: 11, weight: active ? 500 : 400,
          color: active ? "var(--ink-2)" : "var(--ink-3)",
          opacity: active ? 1 : 0.55
        });
      }
      read.innerHTML = "<b>" + d.name + "（" + d.fig + "）</b><br>" +
        "<b>目标总体</b>：" + d.target + "<br>" +
        "<b>诊断信息</b>：" + d.info + "<br>" +
        "<b>主要偏倚</b>：" + d.bias + "<br>" +
        "<span class='muted'>" + d.note + "</span>";
      host.__redraw = draw;
    }
    sel.addEventListener("change", draw);
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>

**这张图要看三件事**：

1. **四个设计的差别在「谁被随机」和「诊断信息进不进分析」**：A 全员随机、诊断不进分析；B 只随机阳性；C 阳性阴性都随机；D 一部分不诊断、一部分诊断。目标总体随设计改变，不是同一个 \(\theta\) 的四种估计方法。
2. **B 的偏倚最小化需要外部 \(\gamma\)**：B 的分析本质上是一个混合模型，\(\gamma\) 不由试验内部识别。C/D 用「多一个亚组」换取识别信息，代价是样本量与伦理。
3. **图号 > 字母**：原书正文的字母与图号有错位（问题 232），本图按图题重绘，并保留「正文怎么说」的注记。

### 16.3.2 统计方法：误分类把估计目标换了

（印刷 417–422 / PDF 440–445）

**估计目标**。在 Figure 16.2 的设计下，关心的是**真正带靶点**患者的治疗效应：

\[
\theta=\mu_{T+}-\mu_{C+}.
\]

但可观测的是「诊断阳性」患者的对比。令 \(\bar y_T,\bar y_C\) 为试验组与对照组的样本均值，\(\gamma=P(真+|诊断+)\) 为 PPV，则

\[
E(\bar y_T-\bar y_C)=\gamma(\mu_{T+}-\mu_{C+})+(1-\gamma)(\mu_{T-}-\mu_{C-}). \tag{16.2}
\]

**逐项读 (16.2)**：

- 第一项是**真阳性**患者的效应，权重是 PPV \(\gamma\)；
- 第二项是**假阳性**（诊断阳性但实际不带靶点）患者的效应，权重是 \(1-\gamma\)；
- 观测到的对比是两者的**加权平均**，不是 \(\theta\) 本身。

书里的论证：开发靶向治疗基于的假定是，靶向治疗在真阳性患者中的疗效高于假阳性患者，且靶向治疗在真阳性人群中优于非靶向对照，即

\[
\mu_{T+}-\mu_{C+}>\mu_{T-}-\mu_{C-}.
\]

于是 \(\bar y_T-\bar y_C\) **低估**了 \(\theta\)。偏倚为

\[
E(\bar y_T-\bar y_C)-\theta=-(1-\gamma)\left[(\mu_{T+}-\mu_{C+})-(\mu_{T-}-\mu_{C-})\right]. \tag{16.2'}
\]

**这个偏倚恒为负（向下）**，只要 (i) \(\gamma<1\) 且 (ii) 真阳性效应大于假阳性效应。偏倚的大小随 \(\gamma\) 增大而减小；\(\gamma=1\) 时偏倚为零。

**PPV 与患病率**。书里说 PPV 随疾病患病率增大而增大（Fleiss et al., 2003）。对患病率大于 10% 的疾病，即便诊断器械的敏感度与特异度都达 95%，PPV 也只有约 67.86%。复算：

\[
\text{PPV}=\frac{Se\cdot\pi}{Se\cdot\pi+(1-Sp)(1-\pi)}
=\frac{.95\times.10}{.95\times.10+.05\times.90}
=\frac{.095}{.095+.045}=0.67857\ldots
\]

四舍五入即 67.86%。**但书里的表述有方向问题**：PPV 是患病率的**递增**函数，67.86% 是 \(\pi=10\%\) 这一点的值；\(\pi>10\%\) 时 PPV 更高（\(\pi=20\%\) 时 82.61%，\(\pi=30\%\) 时 89.06%）。书里写「患病率大于 10%……PPV 仅约 67.86%」，读起来像「患病率越高 PPV 越低」或「67.86% 是上界」，与公式相反（问题 229）。正确的表述应是「即使患病率达到 10%，PPV 也只有约 67.86%」。

**朴素 t 检验**。书里给出传统的非配对两样本 t 检验：

\[
t=\left|\frac{\bar y_T-\bar y_C}{\sqrt{s_p^2(1/n_T+1/n_C)}}\right|\ge t_{\alpha/2,\,n_T+n_C-2},
\]

其中 \(s_p^2\) 是合并样本方差。对应的 \((1-\alpha)\times100\%\) 置信区间为

\[
(\bar y_T-\bar y_C)\pm t_{\alpha/2,\,n_T+n_C-2}\sqrt{s_p^2\left(\frac1{n_T}+\frac1{n_C}\right)}.
\]

书里指出：由于 \(\bar y_T-\bar y_C\) 低估 \(\mu_{T+}-\mu_{C+}\)，计划的样本量可能不足以在真阳性患者中检出真实效应。这句话只说对了一半：**偏倚不是「效能不足」，而是「区间中心错了」**。即使样本量无限大，朴素区间也只覆盖 \(\gamma\theta+(1-\gamma)\theta_-\)，不覆盖 \(\theta\)；覆盖率随 \(\gamma\) 下降而趋近于零，不是「效能下降」可以描述的（问题 236）。本讲的图 16.3 与 `code/chapter-16.R` 第 3 节复算了这一点：\(\gamma=.5,\ \theta=20,\ \theta_-=0,\ \sigma=20,\ n=200\) 时，朴素 95% 区间的覆盖率约 0.6%（书里的模拟给 0.28%，差异来自 t 分布与混合方差；数量级一致）。

**混合模型**。Design B 下所有随机化患者诊断都是阳性，但真实靶点状态未知。在方差齐性假定下，\(Y_{ij}\) 独立地服从两个正态分布的混合，均值为 \(\mu_{i+}\) 与 \(\mu_{i-}\)，共同方差 \(\sigma^2\)（McLachlan and Peel, 2000）：

\[
\varphi(y_{ij}\mid\mu_{i+},\sigma^2)^{\gamma}\,
\varphi(y_{ij}\mid\mu_{i-},\sigma^2)^{1-\gamma},\qquad i=T,C;\ j=1,\dots,n_i. \tag{16.3}
\]

**这里有一个实质错误**：混合密度是

\[
f(y)=\gamma\,\varphi(y\mid\mu_{i+},\sigma^2)+(1-\gamma)\,\varphi(y\mid\mu_{i-},\sigma^2),
\]

即两个密度的**加权和**，不是**加权几何平均**。(16.3) 写成了 \(\varphi_+^{\gamma}\varphi_-^{1-\gamma}\)，它不对 \(y\) 积分到 1，不是概率密度；在 \(\gamma=.5,\ \mu_+=120,\ \mu_-=100,\ \sigma=20\) 时，全轴积分为 0.8825 而不是 1（`code/chapter-16.R` 第 4 节；问题 234）。书里紧接着说「其中 \(\varphi(\cdot\mid\cdot)\) 表示正态变量的密度」，说明作者想写的是混合密度，但排版/转写成了乘积形式。

**EM 算法**。书里的做法：

- 每名患者有 \((Y_{ij},X_{ij})\)，\(X_{ij}\) 是真实靶点状态的潜变量，\(X_{ij}\sim\text{Bernoulli}(\gamma)\) i.i.d.；
- 参数向量 \(\Psi=(\gamma,\mu_{T+},\mu_{T-},\mu_{C+},\mu_{C-},\sigma^2)'\)；
- \(\gamma\) 未知，通常从数据估计；但诊断器械已在诊断有效性试验中验证，所以 \(\gamma\) 的估计可以**作为初值**；
- 完全数据对数似然 (16.4) 是 \(x_{ij}\) 的线性函数：

\[
\log L_c(\Psi)=\sum_{j=1}^{n_T}x_{Tj}\left[\log\gamma+\log\varphi(y_{Tj}\mid\mu_{T+},\sigma^2)\right]
+\sum_{j=1}^{n_T}(1-x_{Tj})\left[\log(1-\gamma)+\log\varphi(y_{Tj}\mid\mu_{T-},\sigma^2)\right]
+\cdots
\]

（后两项是 \(C\) 组的对应项；书里的 (16.4) 把 \(\sigma^2\) 排版成了 \(0^2\)，问题 235。）

**E 步**：用当前拟合 \(\hat\Psi^{(k)}\) 把 \(x_{ij}\) 替换为后验概率

\[
\hat x_{ij}^{(k)}=\frac{\gamma^{(k)}\varphi(y_{ij}\mid\hat\mu_{i+}^{(k)},(\hat\sigma^2)^{(k)})}
{\gamma^{(k)}\varphi(y_{ij}\mid\hat\mu_{i+}^{(k)},(\hat\sigma^2)^{(k)})+(1-\gamma^{(k)})\varphi(y_{ij}\mid\hat\mu_{i-}^{(k)},(\hat\sigma^2)^{(k)})}.
\]

**M 步**：加权样本比例、加权均值、加权方差。书里给的是

\[
\gamma_i^{(k+1)}=\frac{\sum_{j=1}^{n_i}\hat x_{ij}^{(k)}}{n_i},\qquad
\hat\mu_{i+}^{(k+1)}=\frac{\sum_j\hat x_{ij}^{(k)}y_{ij}}{\sum_j\hat x_{ij}^{(k)}},\qquad
\hat\mu_{i-}^{(k+1)}=\frac{\sum_j(1-\hat x_{ij}^{(k)})y_{ij}}{\sum_j(1-\hat x_{ij}^{(k)})},
\]

以及合并方差

\[
(\hat\sigma^2)^{(k+1)}=\frac{(n_T-2)(\hat\sigma_T^2)^{(k+1)}+(n_C-2)(\hat\sigma_C^2)^{(k+1)}}{n_T+n_C-4}.
\]

**这里有三个问题**（问题 237）：

1. **\(\gamma\) 按组分别估计**：书里先给 \(\gamma_i^{(k+1)}=\sum_j\hat x_{ij}^{(k)}/n_i\)，再说「在 \(n_T=n_C\) 的假定下，总体 PPV 估计为 \((\gamma_T+\gamma_C)/2\)」。但真实的 \(\gamma=P(真+|诊断+)\) 是一个**总体参数**，两组应该共享；按组估计再平均是为了让两组各有一个参数，代价是 \(\gamma\) 与各组均值纠缠。
2. **可识别性**：在 Design B 下，对照组也是「诊断阳性」的混合，两组各有 \(\gamma\) 和两个均值。模型有 \(2\gamma\) + 4 个均值 + 1 个方差 = 7 个参数，但观测分布只提供 2 个均值、2 个方差与 1 个混合形状的信息；\(\gamma\) 与成分均值高度相关。书里把验证得到的 \(\gamma\) **只当初始值**，然后让 EM 自由估计——这恰恰放弃了外部信息，模型可能沿似然脊漂移。
3. **模拟设定与模型不一致**：16.3.3 的模拟令 \(\mu_{T-}=\mu_{C+}=\mu_{C-}=100\)，即对照组是**单成分**（两个成分均值相同）。在这个设定下，对照组的混合比例不可识别，但 EM 仍会去估计它；`code/chapter-16.R` 第 5 节对一份教学数据跑书式 EM（\(\gamma\) 也估计），得到 \(\hat\mu_{C+}=108.9,\ \hat\mu_{C-}=86.8\)（真值都是 100），\(\hat\theta=15.9\)（真值 20），且迭代到上限仍未收敛。把 \(\gamma\) 固定为验证值后（第 6 节），\(\hat\theta=23.4\)，模型可识别、迭代收敛。**这不是调参问题，是识别问题**：\(\gamma\) 必须外部固定，或者至少有外部先验（16.4.2 的贝叶斯方法就是干这个的）。书里没有讨论这一点。

**参数化自助法与检验**。Liu et al. (2009) 用参数化自助法估计 \(\hat\theta\) 的标准误：

- **Step 1**：取大 \(B\)（如 1,000），按 (16.3) 的概率模型生成自助样本 \(y_{obs}^b\)，参数用 EM 的估计值；
- **Step 2**：对每个 \(y_{obs}^b\) 跑 EM，得到 \(\hat\theta_b^*\)；
- **Step 3**：\(S_B^2=\sum_b(\hat\theta_b^*-\overline{\hat\theta^*})^2/(B-1)\)。

检验：

\[
t=\left|\hat\theta\big/\sqrt{S_B^2}\right|\ge z_{\alpha/2}, \tag{16.5}
\]

对应的渐近置信区间为 \(\hat\theta\pm z_{1-\alpha/2}\sqrt{S_B^2}\)。

**要让自助法成立，需要满足三件事**，书里都没有展开：

1. **生成模型要对**：自助样本按 (16.3) 生成，但 (16.3) 本身写错了（应为混合密度）；若用乘积形式生成，样本的分布不是拟合的混合模型。
2. **EM 要收敛到同一类解**：若模型不可识别，每次自助的 EM 可能收敛到不同的似然脊，\(S_B\) 会把「识别不确定性」混进「抽样不确定性」，区间失去意义。
3. **\(\hat\theta\) 的渐近正态**：书里引 Nityasuddhi and Böhning (2003) 说 EM 估计量渐近无偏；但混合模型的正则条件（成分可分、参数在参数空间内部）在 \(\gamma\) 接近 0 或 1、或两个成分均值接近时不成立。

**教学补充：三种「校正」思路的区别**：

| 思路 | 做法 | 需要什么 | 风险 |
|---|---|---|---|
| 外部固定 \(\gamma\) | 用诊断有效性试验的 \(\gamma\)，只估均值 | 验证充分的诊断器械 | 器械换代/阈值改变后 \(\gamma\) 失效 |
| 联合估计 \(\gamma\) | EM 同时估 \(\gamma\) 与均值 | 可识别性（多设计、多组、先验） | 似然脊、标签互换、区间失真 |
| 贝叶斯 | 给 \(\gamma\) 一个先验，后验积分 | 先验的可辩护性 | 先验敏感性；书里没做敏感度分析 |

## 16.3.3 模拟结果：书里的数字与它的自洽性

（印刷 422–423 / PDF 445–446）

Liu et al. (2009) 的模拟设定：

- \(\mu_{T-}=\mu_{C+}=\mu_{C-}=100\)（统一取 100）；
- PPV \(\gamma\in\{0.5,0.7,0.8,0.9\}\)；
- \(\sigma\in\{20,40,60\}\)；
- 每组样本量 \(n\in\{50,100,200\}\)；
- 均值差取标准差的 10%–60%（步长 10%），再加 75% 与 100%，共 **8 个**；
- 每个组合生成 **5,000** 个随机样本，自助样本数 **B=1,000**。

组合数：\(4\times3\times3\times8=288\)（`code/chapter-16.R` 第 10 节复算）。

书里的结论：

1. **现行方法（朴素差）的绝对相对偏倚 10% 到 50% 以上，随 PPV 降低而增大**；
2. **EM 的绝对相对偏倚大多小于 0.05%**，少数组合（均值差 = 2 时）可高达 10%；
3. **变异度对两种方法的偏倚影响都很小**；
4. **EM 的相对偏倚随样本量增大而减小**；
5. **现行方法的 95% CI 覆盖率最低只有 0.28%**（PPV=.5、均值差 20、\(\sigma=20\)、\(n=200\)）；
6. **覆盖率是 PPV 的递增函数**；
7. **现行方法 288 个覆盖率中只有 36 个（12.5%）超过 0.9449**，其中 24 个发生在 PPV=.9；
8. **EM 方法 288 个覆盖率中只有 14.6% 低于 0.9449**；277 个高于 0.94；没有一个低于 0.91。

**逐条核对**（问题 238–239）：

- **结论 7 与结论 6 自洽**：覆盖率随 PPV 递增，所以高覆盖率集中在高 PPV；36/288 = 12.5%，24 个在 PPV=.9，其余 12 个分散在 .8/.7。
- **结论 8 的算术不对**：若 277/288 高于 0.94，则低于（或等于）0.94 的只有 11 个，即 3.8%；书里说「只有 14.6% 低于 0.9449」，14.6%×288≈42 个，与 277 个高于 0.94 矛盾（277 + 42 = 319 > 288）。可能的读法是「14.6% 低于 0.9449」是错的，应为 3.8%；或者「277 个高于 0.94」是错的。书里没有给表，无法判定哪个数字对（问题 238）。
- **「没有一个低于 0.91」与「277 个高于 0.94」一致**（11 个在 0.91–0.94 之间），但与 14.6% 矛盾。
- **最坏点 0.28%**：本讲按正态近似算得 0.6%，书里是 0.28%；差异来自 t 分布与混合方差（混合分布的方差是 \(\sigma^2+\gamma(1-\gamma)\Delta^2\)，比 \(\sigma^2\) 大）。数量级一致，方向一致。
- **「绝对相对偏倚大多小于 0.05%」**：这个精度对 5,000 次模拟、B=1,000 的自助法来说过于乐观——自助法本身的蒙特卡洛误差（\(1/\sqrt{B}\approx3.2\%\)）就远大于 0.05%。若「偏倚」指 EM 估计量相对真值的偏差，0.05% 在 \(\theta=20\) 时相当于 0.01，低于自助法的分辨率；这个数字更像「与朴素法相比的相对改进」或被四舍五入过（问题 239）。

**教学模拟**（`code/chapter-16.R` 第 8 节，60 次重复、B=80，不是书里的 288 组合）：

| PPV | 朴素偏倚 | 朴素覆盖率 | 固定 \(\gamma\) EM 偏倚 | EM 覆盖率 |
|---|---:|---:|---:|---:|
| 0.5 | −10.00（−50.0%） | 0.017 | −0.83 | 0.900 |
| 0.8 | −3.92（−19.6%） | 0.567 | −0.15 | 0.917 |

趋势与书一致：PPV 越低，朴素法偏倚越大、覆盖率越差；固定 \(\gamma\) 的 EM 接近无偏、覆盖率接近名义水平（0.90–0.92，略低于 0.95 是因为自助区间偏窄）。**这些数字是教学构造，不能当作书里的模拟结果引用**。

## 图 16.2　PPV、患病率与误分类偏倚（教学构造）

<div class="viz" data-viz id="viz-16-ppv">
  <div class="viz-head">
    <p class="viz-title">图 16.2　诊断准确性、患病率与 PPV；以及误分类下的偏倚 (16.2)</p>
    <p class="viz-sub">横轴为阳性预测值 PPV，纵轴为朴素均值差的偏倚 \(-(1-\gamma)(\theta-\theta_-)\)。切换敏感度、特异度、真阳性效应与假阳性效应，看偏倚如何随 PPV 变化；读出行同时给出患病率 10% 与 30% 处的 PPV。数据为教学构造，不是原书数据；本图不是原书图片。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v16a-se">敏感度 Se</label>
        <select id="v16a-se">
          <option value="0.85">0.85</option>
          <option value="0.90">0.90</option>
          <option value="0.95" selected>0.95</option>
          <option value="0.99">0.99</option>
        </select>
      </div>
      <div class="ctl"><label for="v16a-sp">特异度 Sp</label>
        <select id="v16a-sp">
          <option value="0.85">0.85</option>
          <option value="0.90">0.90</option>
          <option value="0.95" selected>0.95</option>
          <option value="0.99">0.99</option>
        </select>
      </div>
      <div class="ctl"><label for="v16a-dt">真阳性效应 θ</label>
        <select id="v16a-dt">
          <option value="10">10</option>
          <option value="20" selected>20</option>
          <option value="30">30</option>
          <option value="40">40</option>
        </select>
      </div>
      <div class="ctl"><label for="v16a-dm">假阳性效应 θ−</label>
        <select id="v16a-dm">
          <option value="0" selected>0</option>
          <option value="5">5</option>
          <option value="10">10</option>
          <option value="-5">−5</option>
        </select>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v16a-fig" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v16a-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v16a-fig");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var seIn = document.getElementById("v16a-se");
    var spIn = document.getElementById("v16a-sp");
    var dtIn = document.getElementById("v16a-dt");
    var dmIn = document.getElementById("v16a-dm");
    var read = document.getElementById("v16a-readout");
    function ppvOf(pi, se, sp) { return (se * pi) / (se * pi + (1 - sp) * (1 - pi)); }
    function draw() {
      var se = parseFloat(seIn.value), sp = parseFloat(spIn.value);
      var dt = parseFloat(dtIn.value), dm = parseFloat(dmIn.value);
      var chart = new P.Chart(host, {
        height: 360, margin: { top: 26, right: 24, bottom: 56, left: 62 },
        xDomain: [0, 1], yDomain: [-60, 60],
        xTickValues: [0, 0.2, 0.4, 0.6, 0.8, 1],
        xFormat: function (v) { return (100 * v).toFixed(0) + "%"; },
        yTickValues: [-60, -40, -20, 0, 20, 40, 60],
        yFormat: function (v) { return v.toFixed(0); },
        xLabel: "阳性预测值 PPV",
        yLabel: ""
      });
      chart.setScales().axes();
      var pts = [];
      for (var i = 0; i <= 100; i++) {
        var g = 0.05 + 0.95 * i / 100;
        var bias = -(1 - g) * (dt - dm);
        pts.push([g, bias]);
      }
      chart.line(pts, { color: "var(--series-1)", width: 2.5 });
      chart.hline(0, { color: "var(--ink-3)", dash: "4 4" });
      /* 书里 67.86% 的位置 */
      var gBook = ppvOf(0.10, se, sp);
      chart.vline(gBook, { color: "var(--series-2)", dash: "5 4" });
      chart.dots([[gBook, -(1 - gBook) * (dt - dm)]], { color: "var(--series-2)", r: 5 });
      chart.text(chart.x(gBook) + 6, chart.y(-(1 - gBook) * (dt - dm)) - 12,
        "PPV=" + (100 * gBook).toFixed(2) + "%", { size: 11, color: "var(--series-2)", weight: 600 });
      read.innerHTML = "<b>当前</b>：Se=" + se.toFixed(2) + "，Sp=" + sp.toFixed(2) +
        "；真阳性效应 θ=" + dt + "，假阳性效应 θ−=" + dm + "。<br>" +
        "<b>患病率 10% 时</b>：PPV=" + (100 * gBook).toFixed(2) + "%，误分类偏倚=" +
        (-(1 - gBook) * (dt - dm)).toFixed(2) + "（相对 θ 为 " +
        (100 * (1 - gBook) * (dt - dm) / dt).toFixed(1) + "%）。<br>" +
        "<b>患病率 30% 时</b>：PPV=" + (100 * ppvOf(0.30, se, sp)).toFixed(2) + "%，偏倚=" +
        (-(1 - ppvOf(0.30, se, sp)) * (dt - dm)).toFixed(2) + "。<br>" +
        "<span class='muted'>读法：偏倚 = −(1−PPV)×(θ−θ−)。只要 PPV&lt;1 且 θ&gt;θ−，偏倚恒为负（低估）。书里 67.86% 是患病率 10%、Se=Sp=.95 的点值，不是上界。教学构造。</span>";
      host.__redraw = draw;
    }
    [seIn, spIn, dtIn, dmIn].forEach(function (el) { el.addEventListener("change", draw); });
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>

**这张图要看三件事**：

1. **偏倚是线性的**：\((1-\gamma)(\theta-\theta_-)\)，PPV 越低偏倚越大；\(\theta=\theta_-\) 时偏倚为零（靶向治疗与假阳性患者效应相同，误分类不产生偏倚——但这时开发的理由本身也就不存在了）。
2. **67.86% 不是特殊点**：它只是 \(\pi=10\%\)、Se=Sp=.95 的 PPV；换成 Se=.90/Sp=.90，\(\pi=10\%\) 时 PPV=50%。
3. **PPV 依赖患病率，而患病率是试验入组之外的信息**：富集设计把「诊断阳性」的人全数入组，但真实人群的患病率决定了 PPV；试验结果的外推必须带上这一点。

## 图 16.3　误分类下朴素区间的覆盖率（教学构造）

<div class="viz" data-viz id="viz-16-coverage">
  <div class="viz-head">
    <p class="viz-title">图 16.3　真实效应 θ 固定时，朴素 95% 区间的覆盖率随 PPV 与样本量变化（教学构造）</p>
    <p class="viz-sub">纵轴为真实 θ 被 95% 区间覆盖的概率（正态近似 + 混合方差；不是模拟）。横轴为 PPV。三条曲线对应每组 n=50/100/200。切换真阳性效应与假阳性效应，看覆盖率如何塌陷。数据为教学构造，不是原书数据；本图不是原书图片。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v16c-dt">真阳性效应 θ</label>
        <select id="v16c-dt">
          <option value="10">10</option>
          <option value="20" selected>20</option>
          <option value="30">30</option>
        </select>
      </div>
      <div class="ctl"><label for="v16c-dm">假阳性效应 θ−</label>
        <select id="v16c-dm">
          <option value="0" selected>0</option>
          <option value="5">5</option>
          <option value="10">10</option>
        </select>
      </div>
      <div class="ctl"><label for="v16c-sig">σ</label>
        <select id="v16c-sig">
          <option value="20" selected>20</option>
          <option value="40">40</option>
          <option value="60">60</option>
        </select>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v16c-fig" class="chart-scroll"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>n=50</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>n=100</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>n=200</span>
      <span class="item"><span class="swatch dash" style="color:var(--ink-3)"></span>名义 95%</span>
    </div>
    <div class="viz-readout prose" id="v16c-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v16c-fig");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var dtIn = document.getElementById("v16c-dt");
    var dmIn = document.getElementById("v16c-dm");
    var sigIn = document.getElementById("v16c-sig");
    var read = document.getElementById("v16c-readout");
    function erf(x) {
      var s = x < 0 ? -1 : 1; x = Math.abs(x);
      var t = 1 / (1 + 0.3275911 * x);
      var y = 1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x);
      return s * y;
    }
    function ncdf(z) { return 0.5 * (1 + erf(z / Math.SQRT2)); }
    var ns = [50, 100, 200];
    var colors = ["var(--series-4)", "var(--series-2)", "var(--series-1)"];
    function cover(g, dt, dm, sig, n) {
      var muObs = g * dt + (1 - g) * dm;
      var varMix = sig * sig + g * (1 - g) * Math.pow(dt - dm, 2);
      var se = Math.sqrt(2 * varMix / n);
      return ncdf((muObs + 1.96 * se - dt) / se) - ncdf((muObs - 1.96 * se - dt) / se);
    }
    function draw() {
      var dt = parseFloat(dtIn.value), dm = parseFloat(dmIn.value);
      var sig = parseFloat(sigIn.value);
      var chart = new P.Chart(host, {
        height: 340, margin: { top: 26, right: 24, bottom: 54, left: 82 },
        xDomain: [0, 1], yDomain: [0, 1],
        xTickValues: [0, 0.2, 0.4, 0.6, 0.8, 1],
        xFormat: function (v) { return (100 * v).toFixed(0) + "%"; },
        yTickValues: [0, 0.25, 0.5, 0.75, 1],
        yFormat: function (v) { return (100 * v).toFixed(0) + "%"; },
        xLabel: "阳性预测值 PPV",
        yLabel: ""
      });
      chart.setScales().axes();
      chart.hline(0.95, { color: "var(--ink-3)", dash: "4 4", label: "95%" });
      for (var k = 0; k < ns.length; k++) {
        var pts = [];
        for (var i = 0; i <= 100; i++) {
          var g = 0.05 + 0.95 * i / 100;
          pts.push([g, cover(g, dt, dm, sig, ns[k])]);
        }
        chart.line(pts, { color: colors[k], width: 2.2 });
      }
      var rows = "";
      var gs = [0.5, 0.7, 0.9];
      for (var j = 0; j < gs.length; j++) {
        rows += "<br>PPV=" + (100 * gs[j]).toFixed(0) + "%：覆盖率 " +
          ns.map(function (n) { return "n=" + n + " " + (100 * cover(gs[j], dt, dm, sig, n)).toFixed(1) + "%"; }).join("；");
      }
      read.innerHTML = "<b>当前</b>：θ=" + dt + "，θ−=" + dm + "，σ=" + sig +
        "；单组样本量 n=50/100/200。<br>偏倚 = −(1−PPV)(θ−θ−)。" + rows +
        "<br><span class='muted'>读法：增大 n 只能把区间变窄，不能把中心移回 θ；覆盖率不会随 n 恢复，反而在中等 PPV 时略降（区间更窄，反而更少覆盖到偏倚外的 θ）。只有 PPV→1 时覆盖率才回到 95%。教学构造。</span>";
      host.__redraw = draw;
    }
    [dtIn, dmIn, sigIn].forEach(function (el) { el.addEventListener("change", draw); });
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>

**这张图要看三件事**：

1. **覆盖率不随 n 恢复**：偏倚是系统性的，区间中心错了；增大 n 只缩小区间宽度，覆盖率反而可能从「部分覆盖」掉到「全不覆盖」。
2. **PPV 高时覆盖率接近 95%**：\(\gamma\to1\) 时偏倚消失，这解释了书里「现行方法的覆盖率是 PPV 的递增函数」。
3. **书里 0.28% 的量级**：在本图的参数（θ=20、θ−=0、σ=20、n=200、PPV=.5）下，覆盖率约 0.6%；书里 0.28% 略低，因为书里的模拟用 t 分布且混合模型的经验方差更大。**量级一致，方向一致**。

## 16.4 替代性富集设计

（印刷 423–431 / PDF 446–454）

### 16.4.1 带/不带分子靶点的设计：Table 16.4 与 \(\theta_1\)–\(\theta_5\)

（印刷 423–425 / PDF 446–448）

书里先给出对 Liu et al. (2009) 方法的批评：他们的方法缺少「患者人群中真正带分子靶点的受试者比例」的信息，且 PPV 未知；因此从收集数据得出的结论可能有偏、有误导。除 Figure 16.1–16.2 的设计外，2005 年 FDA 概念文件还推荐了两种设计：

- **Design C（Figure 16.3）**：所有受试者在随机化时已诊断；阳性者随机到 T/C，阴性者也随机到 T/C。可以在阳性/阴性亚组内评价治疗效应。
- **Design D（Figure 16.4）**：一组受试者**不做诊断**直接随机；另一个子集在筛查阶段诊断，阳性者随机；阴性者不随机（按原图；书里的文字只说「a subset of subjects who will be diagnosed at the screening stage」，没有说明阴性分支的处理）。设计 D 的目的是同时获得 \(\gamma_1,\gamma_2,\delta\) 的信息。

**Table 16.4** 给出设计 C/D 下按治疗与诊断划分的总体均值（印刷 425 / PDF 448）：

| 诊断阳性 | 真实靶点状态 | 诊断指示 | 试验组 | 对照组 | 差值 |
|---|---|---|---|---|---|
| + | + | \(\gamma_1\) | \(\mu_{T++}\) | \(\mu_{C++}\) | \(\mu_{T++}-\mu_{C++}\) |
| + | − | \(1-\gamma_1\) | \(\mu_{T+-}\) | \(\mu_{C+-}\) | \(\mu_{T+-}-\mu_{C+-}\) |
| − | + | \(\gamma_2\) | \(\mu_{T-+}\) | \(\mu_{C-+}\) | \(\mu_{T-+}-\mu_{C-+}\) |
| − | − | \(1-\gamma_2\) | \(\mu_{T--}\) | \(\mu_{C--}\) | \(\mu_{T--}-\mu_{C--}\) |

注：\(\gamma_i\) 为阳性预测值，\(i=1\)（诊断阳性）与 \(i=2\)（诊断阴性）；\(\mu_{ijk}\) 为第 \(i\) 组中真实靶点状态为第 \(k\) 类但诊断结果为第 \(j\) 类的受试者的均值。

**记号读法**：\(\mu_{T+-}\) 的第一个下标 \(T\) 是组别，第二个 \(+\) 是**诊断结果**，第三个 \(-\) 是**真实靶点状态**。表里的四行分别对应「诊断+/真+」「诊断+/真−」「诊断−/真+」「诊断−/真−」。书里的注写「\(k\)th true target status but with \(j\)th diagnosed result」，与这个顺序一致；但正文有些地方把下标顺序写反，读的时候要按表。

书里随后给出五个治疗效应：

\[
\begin{aligned}
\theta_1&=\gamma_1(\mu_{T++}-\mu_{C++})+(1-\gamma_1)(\mu_{T+-}-\mu_{C+-});\\
\theta_2&=\gamma_2(\mu_{T-+}-\mu_{C-+})+(1-\gamma_2)(\mu_{T-}-\mu_{C-});\\
\theta_3&=\delta\gamma_1(\mu_{T++}-\mu_{C++})+(1-\delta)\gamma_2(\mu_{T+-}-\mu_{C+-});\\
\theta_4&=\delta\gamma_1(\mu_{T+-}-\mu_{C+-})+(1-\delta)\gamma_1(\mu_{T-}-\mu_{C--});\\
\theta_5&=\delta\left[\gamma_1(\mu_{T+-}-\mu_{C+-})+(1-\gamma_1)(\mu_{T+-}-\mu_{C+-})\right]\\
&\quad+(1-\delta)\left[\gamma_2(\mu_{T-+}-\mu_{C-+})+(1-\gamma_2)(\mu_{T-}-\mu_{C--})\right],
\end{aligned}
\]

其中 \(\delta\) 是带有阳性分子靶点的受试者比例。

**这五个公式的意图与错误**（问题 240）：

| 公式 | 想估什么 | 印刷公式的问题 |
|---|---|---|
| \(\theta_1\) | 诊断阳性亚组的效应，按 PPV \(\gamma_1\) 加权真阳性/假阳性 | 与 Table 16.4 一致；可读 |
| \(\theta_2\) | 诊断阴性亚组的效应，按 \(\gamma_2=P(真+|诊断-)\) 加权 | 第二项 \(\mu_{T-}-\mu_{C-}\) 缺真值下标，应为 \(\mu_{T--}-\mu_{C--}\) |
| \(\theta_3\) | 可能是「全人群效应」 | 用了 \(\delta\)（真阳性比例）作为诊断阳性/阴性的权重；第二个成分用 \(\mu_{T+-}\)（诊断阳性/真阴性）配 \(\gamma_2\)（诊断阴性），下标与权重都错 |
| \(\theta_4\) | 可能是「真阳性人群效应」 | 两项都用 \(\gamma_1\)；首项用 \(\mu_{T+-}\)（假阳性），不是真阳性；\(\delta\) 也不能当敏感度权重 |
| \(\theta_5\) | 全人群的合并效应 | 第一个方括号内 \(\gamma_1\) 与 \(1-\gamma_1\) 乘**同一个**对比 \(\mu_{T+-}-\mu_{C+-}\)，整项退化为该对比；第二项 \(\mu_{T-}-\mu_{C--}\) 缺下标 |

**正确的写法**。令

\[
\pi=P(\text{诊断}+),\quad \delta=P(\text{真}+),\quad
\gamma_1=P(\text{真}+\mid\text{诊断}+),\quad
\gamma_2=P(\text{真}+\mid\text{诊断}-).
\]

诊断阳性亚组的效应是

\[
\theta_{+}=\gamma_1\theta_{++}+(1-\gamma_1)\theta_{+-},\qquad
\theta_{++}=\mu_{T++}-\mu_{C++},\ \theta_{+-}=\mu_{T+-}-\mu_{C+-};
\]

诊断阴性亚组是

\[
\theta_{-}=\gamma_2\theta_{-+}+(1-\gamma_2)\theta_{--},\qquad
\theta_{-+}=\mu_{T-+}-\mu_{C-+},\ \theta_{--}=\mu_{T--}-\mu_{C--}.
\]

全人群效应是**按诊断比例 \(\pi\)** 加权，不是按真阳性比例 \(\delta\)：

\[
\theta=\pi\,\theta_{+}+(1-\pi)\,\theta_{-}. \tag{16.6}
\]

\(\delta\) 与 \(\pi\) 的关系是

\[
\delta=\pi\gamma_1+(1-\pi)\gamma_2
\quad\Longrightarrow\quad
\pi=\frac{\delta-\gamma_2}{\gamma_1-\gamma_2}. \tag{16.7}
\]

只有在 \(\gamma_1=\gamma_2\)（诊断对真阳性无信息）时，\(\pi\) 才不可由 \(\delta\) 反解；否则 \(\delta\) 必须与 \(\gamma_1,\gamma_2\) 一起才能确定混合权重。书里把 \(\delta\) 直接当混合权重，等价于默认 \(\pi=\delta\)，即默认诊断没有误分类——这与整章的误分类主题矛盾（问题 240）。

**数值例子**（`code/chapter-16.R` 第 9 节，教学构造）：

取 \(\mu_{T++}=110,\mu_{C++}=100,\mu_{T+-}=102,\mu_{C+-}=100,\mu_{T-+}=104,\mu_{C-+}=100,\mu_{T--}=101,\mu_{C--}=100\)，\(\gamma_1=.8,\gamma_2=.3,\delta=.4\)。则：

- \(\theta_1=8.40\)，\(\theta_2=1.90\)；
- 印刷 \(\theta_3=3.56\)，但按「诊断阳性子组」读应得 8.40；
- 印刷 \(\theta_5=1.94\)；补全下标但仍用 \(\delta\) 当权重得 4.50；按诊断比例 \(\pi\) 加权应为 3.20（\(\pi=(.4-.3)/(.8-.3)=.2\)）；
- 印刷 \(\theta_4=1.12\)，但它没有清晰的总体解释。

**设计 D 的作用**：未诊断组给出全人群的平均效应参照；诊断子集给出 \(\gamma_1,\gamma_2\)（以及由 \(\delta\) 反解 \(\pi\)）的信息。书里说「这些估计量同时依赖 \(\gamma_i\) 与 \(\delta\)；为获得 \(\gamma_i\) 与 \(\delta\) 的信息，FDA 推荐设计 D」——这是对的，但书里没有给出设计 D 的估计方程或样本量分配。

### 16.4.2 贝叶斯方法：把诊断的不确定性放进后验

（印刷 425–428 / PDF 448–451）

书里的动机：Liu et al. (2009) 的方法缺少「诊断器械准确性的不确定性」的信息。作为替代，作者建议用**贝叶斯方法**，把诊断器械的准确性与可靠性不确定性纳入靶向药物治疗效应的推断。

模型与 16.3 相同：每名患者有 \((y_{ij},x_{ij})\)，\(x_{ij}\) 是真实靶点状态的潜变量，\(x_{ij}\sim\text{Bernoulli}(\gamma)\)；若 \(x_{ij}=1\)，\(y_{ij}\sim N(\mu_{i+},\sigma^2)\)；若 \(x_{ij}=0\)，\(y_{ij}\sim N(\mu_{i-},\sigma^2)\)。

**似然**：

\[
L(\Psi\mid Y_{obs},x_{ij})=\prod_{j:x_{Tj}=1}\gamma\varphi(y_{Tj}\mid\mu_{T+},\sigma^2)
\prod_{j:x_{Tj}=0}(1-\gamma)\varphi(y_{Tj}\mid\mu_{T-},\sigma^2)
\times\cdots
\]

（\(C\) 组对应项；这个似然把 \(x\) 当作已知，和 EM 的完全数据似然是同一个东西。）

**先验**：

\[
f(\gamma)\sim\text{Beta}(\alpha_r,\beta_r),\quad
f(\mu_{i\pm})\sim N(\lambda_{i\pm},\sigma_0^2),\quad
f(\sigma^{-2})\sim\text{Gamma}(\alpha_g,\beta_g),
\]

且 \(\mu_{i+},\mu_{i-},\gamma\) 相互独立，\(\alpha_r,\beta_r,\alpha_g,\beta_g,\lambda_{i\pm},\sigma_0^2\) 已知。

**条件后验**：

\[
f(x_{ij}\mid\gamma,\mu_{i+},\mu_{i-},Y_{obs})\sim\text{Bernoulli}\left(
\frac{\gamma\varphi(y_{ij}\mid\mu_{i+},\sigma_0^2)}
{\gamma\varphi(y_{ij}\mid\mu_{i+},\sigma_0^2)+(1-\gamma)\varphi(y_{ij}\mid\mu_{i-},\sigma_0^2)}
\right),
\]

以及

\[
\begin{aligned}
f(\gamma\mid\cdot)&\sim\text{Beta}\left(\sum_j x_{Tj}+\sum_j x_{Cj}+\alpha_\gamma,\ 
\sum_j(1-x_{Tj})+\sum_j(1-x_{Cj})+\beta_\gamma\right),\\
f(\mu_{i+}\mid\cdot)&\sim N\left(
\frac{\sigma^{-2}\sum_j x_{ij}y_{ij}+\sigma_0^{-2}\lambda_{i+}}
{\sigma^{-2}\sum_j x_{ij}+\sigma_0^{-2}},\ 
\frac{1}{\sigma^{-2}\sum_j x_{ij}+\sigma_0^{-2}}
\right),\\
f(\mu_{i-}\mid\cdot)&\sim N\left(
\frac{\sigma^{-2}\sum_j(1-x_{ij})y_{ij}+\sigma_0^{-2}\lambda_{i-}}
{\sigma^{-2}\sum_j(1-x_{ij})+\sigma_0^{-2}},\ 
\frac{1}{\sigma^{-2}\sum_j(1-x_{ij})+\sigma_0^{-2}}
\right),\\
f(\sigma^{-2}\mid\cdot)&\sim\text{Gamma}\left(
\frac{n_T+n_C}{2}+\alpha_g,\ 
\frac12\sum_{i=T,C}\left[\sum_j x_{ij}(y_{ij}-\mu_{i+})^2+\sum_j(1-x_{ij})(y_{ij}-\mu_{i-})^2\right]+\beta_g
\right).
\end{aligned}
\]

**这里有一串符号与结构问题**（问题 242–244）：

1. **先验写 \(\alpha_r,\beta_r\)，后验写 \(\alpha_\gamma,\beta_\gamma\)**：同一组 Beta 参数两套符号。若按先验的 \(\alpha_r,\beta_r\)，后验应是 \(\sum x+\alpha_r\)，不是 \(\alpha_\gamma\)。
2. **\(x_{ij}\) 的条件后验用 \(\sigma_0^2\)**（\(\mu\) 的先验方差），而紧接着的 E 步期望公式用 \(\sigma^2\)（残差方差）。同一个条件概率在同一页出现两次，方差不同；正确应是 \(\sigma^2\)，因为 \(y_{ij}\mid x_{ij},\mu_{i\pm},\sigma^2\) 的方差是 \(\sigma^2\)，\(\sigma_0^2\) 是 \(\mu\) 的先验方差，不是观测方差。
3. **联合后验缺 \(\sigma^{-2}\) 的 Gamma 先验因子**：书里列出的联合分布只有 \(\gamma\) 的 Beta 先验、四个 \(\mu\) 的正态先验，没有 \(f(\sigma^{-2})\)；但下一行又给出 \(\sigma^{-2}\) 的 Gamma 条件后验。前后不一致。
4. **\(\sigma^{-2}\) 条件后验的 shape 印成 \((n_T+n_c)/2+\sigma_g\)**：应为 \(\alpha_g\)；\(n_c\) 的大小写也不统一。
5. **\(\theta\) 的后验均值写成了两个分式相加**：

\[
f(\hat\theta\mid\cdot)\sim N\left(
\frac{\sigma^{-2}\sum_j x_{Tj}y_{Tj}+\sigma_0^{-2}\lambda_{T+}}{\sigma^{-2}\sum_j x_{Tj}+\sigma_0^{-2}}
+\frac{\sigma^{-2}\sum_j x_{Cj}y_{Cj}+\sigma_0^{-2}\lambda_{C+}}{\sigma^{-2}\sum_j x_{Cj}+\sigma_0^{-2}},\ 
\frac{1}{\sigma^{-2}\sum_j x_{Tj}+\sigma_0^{-2}}+\frac{1}{\sigma^{-2}\sum_j x_{Cj}+\sigma_0^{-2}}
\right).
\]

\(\theta=\mu_{T+}-\mu_{C+}\)，若两个 \(\mu\) 先验独立，后验均值应是**两个分式之差**，方差才是**两个方差之和**。书里把均值写成了和；按这个公式，\(\mu_{T+}\approx110,\mu_{C+}\approx102\) 的数据会给出后验均值约 212，而不是 8（`code/chapter-16.R` 第 11 节：差为 8.27，和为 211.71）。这是本章最严重的公式错误之一（问题 244）。另外左端写 \(f(\hat\theta\mid\cdot)\)，应为 \(f(\theta\mid\cdot)\)。

**Gibbs 抽样的概念**：有了条件后验，就可以交替抽 \(x_{ij}\to\gamma\to\mu_{i\pm}\to\sigma^{-2}\)，得到 \(\theta\) 的后验样本。书里没有给 Gibbs 的迭代细节、收敛诊断或模拟结果；本讲不把它当作已实现的方法。**贝叶斯方法的监管难点**不是算后验，而是先验的可辩护性：\(\gamma\) 的先验中心、\(\mu\) 的先验宽度、\(\sigma^{-2}\) 的先验都会改变后验；不同治疗领域的先验不能通用。书里最后一句也承认：「不同的先验假定将导致不同的统计推断。」

### 16.4.3 评述：方法很多，证据很少

（印刷 428–430 / PDF 451–453）

书里用两页篇幅综述了靶向试验的自适应设计文献：

| 文献 | 方法 | 解决的问题 |
|---|---|---|
| Freidlin and Simon (2005) | 自适应特征设计（adaptive signature design） | 研究开始时没有可用的分类器；前瞻性开发基因表达分类器 + 总体效应检验 |
| Jiang et al. (2007) | 生物标志物自适应阈值设计 | 生物标志物是连续/分级尺度；同时检验总体效应与确立切点 |
| Freidlin et al. (2010) | 交叉验证扩展 | 优化分类器开发与验证的效率 |
| Zhou et al. (2008); Lee et al. (2010) | 贝叶斯自适应随机化富集设计 | 靶向药物开发 |
| Todd and Stallard (2005) | 成组序贯 + 期中治疗选择 | 基于生物标志物选择治疗；控制 I 类错误 |
| Stallard (2010) | 成组序贯 + 生物标志物/主要终点信息 | 强控制 I 类错误 |
| Shun et al. (2008) | 两阶段选赢家设计 | 正态终点；生物标志物信息 |
| Di Scala and Glimm (2011) | 相关时间-事件终点 | 贝叶斯预测效能用于期中选择；I 类错误控制条件 |
| Friede et al. (2011) | 无缝 II/III 期 + 弃输家 | 早期结局选择；组合检验 + 闭合原则 |

书里列出的潜在收益：缩短试验时间、允许更小样本、提高试验成功概率、改善获益-风险、缓解开发成本。**这些是定性主张，没有给出模拟比较或适用条件**；书里没有说明哪个设计在什么参数下优于哪个（问题 245）。

**模拟模型**：书里指出，用生物标志物信息做自适应设计时，应在规划阶段做统计模拟，理解设计的运行特性（包括目标效能所需的样本量）。因此需要指定模拟模型：

- Friede et al. (2011)：基于标准化检验统计量的模拟模型，直接模拟检验统计量，不模拟个体数据；
- Shun et al. (2008)：若两个终点都服从正态，用双变量正态分布；
- Wang et al. (2014)：只考虑个体水平相关的双变量正态模型不够；提出**双层相关**（个体水平相关 + 均值水平相关）模型，新增一个描述两个终点均值关系的变量，反映历史数据样本量小带来的不确定性。

这一段是文献综述，没有给出可复现的模拟设置；本讲把它标为「文献指引」，不当作方法验证。

## 16.5 结语：PPV 是精准医学的「阿喀琉斯之踵」

（印刷 430–431 / PDF 453–454）

书里的结语可以压成四句：

1. 传统医学只能使平均患者受益；精准医学还能使具有特定特征（基因型、分子靶点）的亚组受益。
2. Herceptin 是典型例子：3+ 患者有显著附加生存获益（Table 16.1）。
3. 在有效设计（B、C、D）下，分析结果的准确性与可靠性取决于 PPV 的准确、可靠估计；EM + 贝叶斯可能有用；但设计 C/D 下的替代估计方法仍需发展。
4. 个体化医学的最终目标是治愈个体患者；中医药（多组分、整体动态调和）预计成为下个世纪的中心（Chow, 2015）；多组分药物的监管要求与定量方法仍需发展（详见第 12 章）。

**哪些是统计结论，哪些是作者观点**：

- **统计结论**：误分类导致偏倚；PPV 依赖患病率；朴素区间覆盖率会崩溃；EM 在 \(\gamma\) 已知/可识别时可以校正；设计 C/D 提供更多识别信息。
- **作者观点**：中医药将成为下个世纪中心；个体化医学的最终目标是治愈；精准医学倡议是「迈向个体化医学的一步」。这些是价值判断与政策主张，不是从数据或定理推出的结论。读的时候要分开。

**本讲的五点底线**：

1. **先写估计目标**：是「真阳性人群的 ATE」还是「诊断阳性人群的 ATE」？两者差一个 PPV，不能混着报告。
2. **\(\gamma\) 必须有外部来源**：诊断有效性试验、伴随诊断注册数据或可辩护的先验；不能只当 EM 的初始值。
3. **设计决定可识别性**：B 最省样本但最依赖 \(\gamma\)；C 多一个亚组；D 多一个未诊断组。没有免费的信息。
4. **区间覆盖率比点估计更重要**：误分类下点估计的偏倚会直接摧毁覆盖率；报告 CI 时要说明它覆盖的是哪个总体。
5. **贝叶斯不是免死金牌**：先验敏感性、可识别性、监管可接受性都要单独论证；书里的贝叶斯部分没有模拟，不能当作已验证的方法。

## 教学补充：混合模型、误分类与监管的五个接口

书里的方法链是「误分类 → 偏倚 → EM 校正 → 自助法推断」。这条链在监管语境里有五个接口，书里都没有展开；本讲补上，作为读第 10 章（外推）与第 13 章（自适应设计）的接口。

### 接口 1：估计目标（estimand）必须写清

ICH E9(R1) 要求预先定义估计目标：治疗、人群、终点、伴发事件处理、汇总方式。精准医学试验的「人群」有两个候选：

- **真阳性人群**（\(\delta\) 定义的人群）：估计目标是 \(\theta=\mu_{T+}-\mu_{C+}\)；
- **诊断阳性人群**（\(\pi\) 定义的人群）：估计目标是 \(\gamma_1\theta_{++}+(1-\gamma_1)\theta_{+-}\)。

两者的差别不是「谁更准确」，而是**标签写给谁**。伴随诊断把药物限定给「检验阳性」的患者，监管标签的人群就是诊断阳性人群；药效学上想说的「真正获益的是真阳性人群」需要额外的 \(\gamma\) 信息。**同一份数据，两个估计目标，两个样本量，两个结论**——这必须在方案里预先写明，不能事后挑。

### 接口 2：诊断器械的「分析验证」与「临床验证」

FDA 对伴随诊断有两条证据线：

- **分析验证**（analytical validation）：检出的准确性、精密度、可重复性、检出限、干扰；
- **临床验证**（clinical validation）：与临床结局的关联；PPV/NPV 属于这一层，且依赖患病率。

书里把 \(\gamma\) 当作一个已知或可估的参数，但**没有区分这两层**：分析验证再好，临床验证不足（例如阈值定错），\(\gamma\) 仍然可能很低。富集设计的样本量计算如果把 \(\gamma\) 当作确定值，会低估不确定性；把 \(\gamma\) 当作随机变量（贝叶斯或敏感度分析）才诚实。

### 接口 3：富集设计的伦理与效率

富集设计只纳入诊断阳性者，效率高，但：

- **诊断阴性但可能获益的患者被排除**：如果药物对假阳性患者也有部分效应（\(\theta_->0\)），排除他们就减少了可及性；
- **诊断失败的患者**：筛查失败者不进入试验，但承担了筛查风险与费用；
- **标签外使用**：上市后医生可能给诊断阴性者开药；标签人群与实际用药人群不一致时，PPV 的信息更关键。

书里只讲效率，没有讲这三条；监管审评时它们会影响设计选择。

### 接口 4：设计 C/D 的多重性

设计 C 同时估计阳性/阴性亚组效应，设计 D 同时估计诊断/未诊断组效应。每个亚组一个检验、一个置信区间，就产生多重性：

- 若目标是「至少一个亚组有效」，用第 7 章的闭合检验或 Holm；
- 若目标是「两个亚组都有效」，用交集-并集检验（IUT），不需要额外的 α 分配；
- 若目标是「全人群有效且亚组一致」，需要预设的一致性判据（第 11 章）。

书里没有讨论设计 C/D 的多重性；这是把设计图变成可执行方案时必须补的一步。

### 接口 5：上市后证据与诊断漂移

诊断器械的阈值、试剂批次、判读培训都可能随时间变化；上市时的 \(\gamma\) 不等于上市后的 \(\gamma\)。若药物标签固定写「HER2 3+」，而临床实践中 3+ 的判读标准漂移，真实治疗效应也会漂移。书里没有讨论**诊断漂移**（diagnostic drift）；第 17 章的大数据分析与真实世界证据会再次遇到这个问题。

## 案例 16.1　一份靶向治疗富集试验的统计审查（教学构造）

**背景（虚构）**：某公司开发靶向药物 ABC-01，用于「生物标志物 M 阳性」的晚期实体瘤。伴随诊断是 IHC 4 级评分（0/1+/2+/3+），入组标准为 2+ 或 3+。II 期单臂试验显示 ORR 35%，公司拟开展 III 期富集试验，主要终点 PFS，计划每组 220 例。你被要求审查统计部分。

**送审材料摘录**：

1. 设计：所有筛查者做 IHC；2+/3+ 者 1:1 随机到 ABC-01 + 化疗或安慰剂 + 化疗；1+/0 者不入组。主要分析：ITT（全部随机化者）的 PFS 比较。
2. 样本量：按 HR=0.70、双侧 α=.05、power 80% 计算，每组 220 例；假设 2+/3+ 占筛查人群 40%。
3. 诊断：IHC 2+ 与 3+ 合并为「阳性」；2+ 与 3+ 之间的判读不一致率约 15%。
4. 分析：Cox 模型，未分层；亚组分析按 2+ / 3+ 分层，未做多重性调整。
5. 结论声明：「ABC-01 在 M 阳性患者中显著改善 PFS，支持附条件批准。」

**审查清单（10 项）**：

| # | 审查点 | 这份材料的问题 | 建议 |
|---|---|---|---|
| 1 | 估计目标是否预先定义 | 只写「ITT」，没写真阳性 vs 诊断阳性 | 明确主估计目标；若写诊断阳性，标签人群与之一致 |
| 2 | PPV 是否有来源 | 没有报告 \(\gamma\)；2+ 与 3+ 合并后 \(\gamma\) 更低 | 提供诊断有效性数据；按 2+/3+ 分层报告 \(\gamma\) |
| 3 | 样本量是否计入误分类 | 按 HR=0.70 算，没说明这是诊断阳性人群还是真阳性人群 | 用 (16.2) 换算：真阳性 HR 需更小才能观测到 HR=0.70 |
| 4 | 2+ 与 3+ 是否应合并 | 合并掩盖了 Table 16.1 式的异质性（3+ 有效、2+ 可能无效） | 预设 3+ 为主分析、2+ 为支持性；或做交互检验 |
| 5 | 15% 不一致率怎么处理 | 只描述，没有敏感度分析 | 按 15% 误分类做敏感度分析；报告 \(\gamma\) 的区间 |
| 6 | 亚组分析是否预设 | 2+/3+ 分层是事后还是预设不明 | 方案中预设；多重性用层级检验（先 3+，再 2+） |
| 7 | 未分层 Cox | 筛查中心、地区、基线因素未分层 | 按方案预设的分层因素分层；报告敏感性分析 |
| 8 | 单臂 II 期到 III 期的桥接 | 35% ORR 是单臂，没有对照 | III 期主要终点应独立；II 期只作剂量/人群选择依据 |
| 9 | 「附条件批准」的证据要求 | PFS 单独是否足够 | 附条件批准通常需要确证性试验承诺；PFS 的临床意义需与 OS 趋势一致 |
| 10 | 诊断漂移与标签外使用 | 没有上市后诊断质控计划 | 提交上市后诊断一致性监测与标签外用药的风险管理 |

**模型答案要点**：

- **主问题不是「试验做不做」，而是「标签写给谁」**。若标签写「IHC 2+ 或 3+」，则主估计目标是诊断阳性人群的效应，\(\gamma\) 只影响对真阳性效应的解释，不影响主分析的合法性；但结论不能声称「真阳性患者获益更大」——那需要 \(\gamma\) 与分层数据。
- **2+/3+ 合并的风险**：若 3+ 有效、2+ 无效（如 Table 16.1 的 Herceptin），合并后的平均效应可能显著但临床意义被稀释；应预设 3+ 为主、2+ 支持，或做交互检验并控制多重性。
- **15% 不一致率的处理**：报告 \(\gamma\) 的估计与区间；做误分类敏感度分析（把 \(\gamma\) 下移 15%，看结论是否稳健）；若 \(\gamma\) 低到使结论翻转，试验设计需要在入组时增加重复检测或中央判读。
- **样本量**：按 (16.2)，观测效应 \(\approx\gamma\theta+(1-\gamma)\theta_-\)；若 \(\gamma=.7,\ \theta_->0\)，观测 HR 会比真阳性 HR 更接近 1；样本量按观测效应算，结论只能外推到诊断阳性人群。
- **附条件批准**：PFS 作为替代终点需要确证性试验；审查意见应要求承诺 OS 或长期随访，并说明诊断质控。

## 练习

**练习 1**（概念）用自己的话解释：为什么富集设计下「诊断阳性人群的对比」不是「真阳性人群的治疗效应」？用 (16.2) 写出两者的关系。

<details><summary>参考答案</summary>

因为诊断检验不完美：诊断阳性者中只有比例 \(\gamma\)（PPV）真正带靶点，其余 \(1-\gamma\) 是假阳性。随机化对比的是「诊断阳性」这个混合人群，两组之差是

\[
E(\bar y_T-\bar y_C)=\gamma(\mu_{T+}-\mu_{C+})+(1-\gamma)(\mu_{T-}-\mu_{C-}),
\]

即真阳性效应与假阳性效应的加权平均。只有 \(\gamma=1\)（完美诊断）或 \(\mu_{T+}-\mu_{C+}=\mu_{T-}-\mu_{C-}\)（靶向治疗对假阳性也同样有效）时，两者才相等。若靶向治疗对假阳性效应更小（\(\theta>\theta_-\)），混合对比**低估**真阳性效应。

</details>

**练习 2**（计算）某诊断检验 Se=.90、Sp=.95，疾病患病率 8%。(a) 求 PPV 与 NPV；(b) 若患病率升到 20%，PPV 变为多少？(c) 书里说「患病率大于 10% 时 PPV 仅约 67.86%」，这个说法哪里不准确？

<details><summary>参考答案</summary>

(a) \(PPV=\dfrac{.90\times.08}{.90\times.08+.05\times.92}=\dfrac{.072}{.072+.046}=0.6102\)；\(NPV=\dfrac{.95\times.92}{.95\times.92+.10\times.08}=\dfrac{.874}{.874+.008}=0.9909\)。

(b) \(PPV=\dfrac{.90\times.20}{.90\times.20+.05\times.80}=\dfrac{.18}{.18+.04}=0.8182\)。

(c) PPV 是患病率的**递增**函数；67.86% 是 \(\pi=10\%\)、Se=Sp=.95 这一点的值，不是「大于 10%」的上界。正确说法是「即使患病率达到 10%，PPV 也只有约 67.86%」。

</details>

**练习 3**（推导）从 (16.2) 推出偏倚公式 (16.2′)，并说明偏倚为零的两个条件。

<details><summary>参考答案</summary>

\[
E(\bar y_T-\bar y_C)-\theta
=\gamma\theta+(1-\gamma)\theta_--\theta
=-(1-\gamma)(\theta-\theta_-),
\]

其中 \(\theta=\mu_{T+}-\mu_{C+}\)，\(\theta_-=\mu_{T-}-\mu_{C-}\)。偏倚为零当且仅当：(i) \(\gamma=1\)（完美诊断），或 (ii) \(\theta=\theta_-\)（靶向治疗对真阳性与假阳性效应相同）。条件 (ii) 下误分类不产生偏倚，但靶向治疗的存在理由也消失了。

</details>

**练习 4**（识别）书里的 (16.3) 写成 \(\varphi_+^{\gamma}\varphi_-^{1-\gamma}\)。说明这不是混合密度，并给出正确的表达式。

<details><summary>参考答案</summary>

混合密度是两个成分密度的**加权和**：

\[
f(y)=\gamma\varphi(y\mid\mu_{i+},\sigma^2)+(1-\gamma)\varphi(y\mid\mu_{i-},\sigma^2).
\]

书里的乘积形式是**加权几何平均**，它一般不对 \(y\) 积分到 1（在 \(\gamma=.5,\mu_+=120,\mu_-=100,\sigma=20\) 时积分为 0.8825），所以不是概率密度。它的对数 \(\gamma\log\varphi_++(1-\gamma)\log\varphi_-\) 与混合模型的对数似然 \(\log[\gamma\varphi_++(1-\gamma)\varphi_-]\) 也不同；EM 的 E 步、M 步都依赖后者。

</details>

**练习 5**（EM）写出两成分混合模型的 E 步与 M 步，并说明为什么在这份数据里 \(\gamma\) 不可由试验内部识别。

<details><summary>参考答案</summary>

E 步：\(\hat x_{ij}=\dfrac{\gamma\varphi(y_{ij}\mid\mu_{i+},\sigma^2)}{\gamma\varphi(y_{ij}\mid\mu_{i+},\sigma^2)+(1-\gamma)\varphi(y_{ij}\mid\mu_{i-},\sigma^2)}\)。

M 步：\(\hat\gamma=\frac1{2}(\bar{\hat x}_T+\bar{\hat x}_C)\)（或按书里分组估计），\(\hat\mu_{i+}=\frac{\sum\hat x_{ij}y_{ij}}{\sum\hat x_{ij}}\)，\(\hat\mu_{i-}=\frac{\sum(1-\hat x_{ij})y_{ij}}{\sum(1-\hat x_{ij})}\)，\(\hat\sigma^2\) 用加权残差平方和除以 \(n_T+n_C-4\)。

不可识别：观测数据只给两个组各一个边际分布（均值、方差、偏度等），而模型有 \(\gamma\)、四个均值、一个方差；\(\gamma\) 增大可由「两个成分均值差变大」补偿，似然几乎不变。书里的模拟令 \(\mu_{C+}=\mu_{C-}=100\)（对照组单成分），这时对照组的 \(\gamma\) 完全不可识别；试验组的 \(\gamma\) 也与 \(\mu_{T\pm}\) 纠缠。把 \(\gamma\) 固定为诊断有效性试验的验证值，模型才可识别。

</details>

**练习 6**（自助法）说明参数化自助法的三步，并指出若 EM 不可识别，\(S_B\) 会包含什么、区间会怎样。

<details><summary>参考答案</summary>

Step 1：按拟合的混合模型生成 \(B\) 个自助样本；Step 2：对每个样本跑 EM，得 \(\hat\theta_b^*\)；Step 3：\(S_B^2=\sum_b(\hat\theta_b^*-\overline{\hat\theta^*})^2/(B-1)\)。

若 EM 不可识别，不同自助样本可能收敛到不同的似然脊（成分标签互换、\(\gamma\) 漂移）；\(S_B\) 会把「识别不确定性」与「抽样不确定性」混在一起，通常**偏大**，也可能因每次都在同一条脊上而**偏小**。无论哪种，\(\hat\theta\pm zS_B\) 都不再覆盖固定的总体参数，覆盖率没有保证。

</details>

**练习 7**（模拟结果核对）书里说 EM 方法 288 个覆盖率中「277 个高于 0.94」「只有 14.6% 低于 0.9449」。这两个数字能同时成立吗？

<details><summary>参考答案</summary>

不能。若 277 个高于 0.94，则低于或等于 0.94 的只有 \(288-277=11\) 个，占 3.8%，不是 14.6%。14.6%×288≈42 个，42+277=319>288，矛盾。可能的解释：其中一个数字是笔误，或「低于 0.9449」的分母不是 288。书里没有给表，无法判定；引用时应以「277/288 高于 0.94」为准并注明另一个数字不自洽。

</details>

**练习 8**（设计）设计 D 比设计 C 多了一个「未诊断组」。说明这个组提供什么信息、代价是什么。

<details><summary>参考答案</summary>

未诊断组直接随机到 T/C，给出**全人群（不分诊断）**的平均治疗效应，作为诊断阳性/阴性亚组效应的参照；结合诊断子集的 \(\gamma_1,\gamma_2\) 与 \(\delta\)，可反解诊断阳性比例 \(\pi=(\delta-\gamma_2)/(\gamma_1-\gamma_2)\)，从而把亚组效应加权成全人群效应。

代价：(i) 未诊断者不接受诊断，可能不符合临床实践（医生通常会检测）；(ii) 样本量需要分给未诊断组，亚组估计的精度下降；(iii) 伦理上，已知有诊断手段却对部分患者不检测，需要有辩护理由。

</details>

**练习 9**（公式纠错）书里 \(\theta_5\) 的第一个方括号内，\(\gamma_1\) 与 \(1-\gamma_1\) 乘的是同一个对比 \(\mu_{T+-}-\mu_{C+-}\)。说明这会导致什么，并写出你认为正确的形式。

<details><summary>参考答案</summary>

同一对比乘 \(\gamma_1+(1-\gamma_1)=1\)，方括号退化为 \(\mu_{T+-}-\mu_{C+-}\)，即只保留假阳性对比，真阳性对比 \(\mu_{T++}-\mu_{C++}\) 完全消失。正确的诊断阳性亚组效应应是

\[
\gamma_1(\mu_{T++}-\mu_{C++})+(1-\gamma_1)(\mu_{T+-}-\mu_{C+-}),
\]

即 \(\theta_1\)。全人群效应再按诊断比例 \(\pi\) 加权：\(\theta=\pi\theta_1+(1-\pi)\theta_2\)，其中 \(\theta_2=\gamma_2(\mu_{T-+}-\mu_{C-+})+(1-\gamma_2)(\mu_{T--}-\mu_{C--})\)。用 \(\delta\) 当权重只有在 \(\pi=\delta\)（即诊断无信息）时才成立。

</details>

**练习 10**（贝叶斯）书里 \(\theta\) 的条件后验均值写成两个分式之和。说明为什么应为差，并给出后验方差。

<details><summary>参考答案</summary>

\(\theta=\mu_{T+}-\mu_{C+}\)。若 \(\mu_{T+}\) 与 \(\mu_{C+}\) 的先验独立，后验也独立（条件于 \(x,\sigma^2\) 时），则

\[
E[\theta\mid\cdot]=E[\mu_{T+}\mid\cdot]-E[\mu_{C+}\mid\cdot],
\]

即两个后验均值之差。方差 \(\mathrm{Var}(\theta\mid\cdot)=\mathrm{Var}(\mu_{T+}\mid\cdot)+\mathrm{Var}(\mu_{C+}\mid\cdot)\)，即两个后验方差之和（书里方差部分写对了）。若写成均值之和，得到的是 \(E[\mu_{T+}+\mu_{C+}]\)，不是 \(\theta\)。

</details>

## 自检

**自检 1**（概念图）不看讲义，画出传统医学、精准医学、个体化医学的「推断单位—目标—统计问题」三层对照表，并标出精准医学特有的两个统计问题。

<details><summary>参考答案</summary>

| 层次 | 推断单位 | 目标 | 统计问题 |
|---|---|---|---|
| 传统医学 | 入组总体 | 平均治疗效应 | 假设检验、置信区间、样本量 |
| 精准医学 | 生物标志物阳性亚组 | 亚组平均治疗效应 | **诊断准确性/误分类**、**亚组识别与外推** |
| 个体化医学 | 单个患者 | 个体治疗效应 | n-of-1、个体内变异、动态治疗 regime |

精准医学特有的两个问题：误分类（诊断阳性 ≠ 真阳性，PPV 未知）与亚组识别（生物标志物阈值、多重性、标签人群）。

</details>

**自检 2**（公式链）从 (16.2) 出发，写出偏倚、PPV 的贝叶斯公式、以及「覆盖率崩溃」的机制，三步各用一句话。

<details><summary>参考答案</summary>

1. (16.2)：\(E(\bar y_T-\bar y_C)=\gamma\theta+(1-\gamma)\theta_-\)，观测对比是混合效应。
2. 偏倚：\(-(1-\gamma)(\theta-\theta_-)\)，\(\gamma<1\) 且 \(\theta>\theta_-\) 时恒为负；PPV 由 \(Se,Sp,\pi\) 决定，\(\pi\) 越低 PPV 越低。
3. 覆盖率：朴素区间中心是混合效应而非 \(\theta\)；\(n\) 增大只缩小区间宽度，覆盖率不恢复，\(\gamma\to1\) 才回到名义水平。

</details>

**自检 3**（监管判断）一份精准医学试验的报告写「ITT 人群显著，亚组 3+ 显著，2+ 不显著，结论：药物对 M 阳性患者有效」。指出三个需要追问的问题。

<details><summary>参考答案</summary>

1. **M 阳性的定义**：2+ 与 3+ 合并为阳性吗？合并后的 PPV 是多少？「M 阳性」的标签人群与 ITT 是否一致？
2. **亚组分析是否预设、是否控制多重性**：3+/2+ 分层是方案预设还是事后？两个亚组检验的 α 如何分配？2+ 不显著是「无效」还是「效能不足」？
3. **「有效」的估计目标**：ITT 显著对应的是诊断阳性人群；真阳性人群的效应需要 \(\gamma\) 与分层数据。结论不能从「ITT 显著」直接跳到「真阳性患者获益」，也不能用 2+ 的不显著否定整个 M 阳性人群。

</details>

## 英汉术语

| 英文 | 中文 | 备注 |
|---|---|---|
| precision medicine (PM) | 精准医学 | 本书的核心概念；与 personalized medicine 区分 |
| personalized medicine / individualized medicine | 个体化医学 / 个性化医学 | 书里视为同义；NRC 区分「亚组」与「个体」 |
| traditional medicine | 传统医学 | 书里的用法指「为平均患者设计」的常规路径，不是「传统医学（TCM）」 |
| biomarker | 生物标志物 | 提示主要终点行为的短期终点 |
| molecular target | 分子靶点 | 诊断检验检测的对象 |
| targeted clinical trial | 靶向临床试验 | 使用富集设计的试验 |
| enrichment design | 富集设计 | 只纳入诊断阳性者（或按标志物分层） |
| enrichment process | 富集过程 | 用诊断器械筛选目标人群 |
| biomarker-enrichment design | 生物标志物富集设计 | 期中研究人群选择 |
| biomarker-informed adaptive design | 生物标志物引导的自适应设计 | 期中治疗选择 |
| companion diagnostic | 伴随诊断 | 与药物共同开发的诊断器械 |
| diagnostic device / assay | 诊断器械 / 检定 | IHC、FISH、PCR 等 |
| immunohistochemistry (IHC) | 免疫组化 | HER2 评分 0/1+/2+/3+ |
| fluorescence in situ hybridization (FISH) | 荧光原位杂交 | HER2 基因扩增，阳性/阴性 |
| clinical trial assay (CTA) | 临床试验检定 | 研究性 IHC 检定 |
| HercepTest | HercepTest | 商业化 HER2 IHC 检定 |
| human epidermal growth factor receptor 2 (HER2) | 人表皮生长因子受体 2 | Herceptin 的靶点 |
| trastuzumab / Herceptin | 曲妥珠单抗 / 赫赛汀 | 靶向 HER2 的单抗 |
| positive predictive value (PPV) | 阳性预测值 | \(P(真+|诊断+)\)；依赖患病率 |
| negative predictive value (NPV) | 阴性预测值 | \(P(真-|诊断-)\) |
| sensitivity | 敏感度 | \(P(诊断+|真+)\) |
| specificity | 特异度 | \(P(诊断-|真-)\) |
| prevalence | 患病率 | 决定 PPV 的人群参数 |
| misclassification | 误分类 | 诊断阳性 ≠ 真阳性 |
| latent variable | 潜变量 | \(x_{ij}\)，真实靶点状态 |
| mixture model | 混合模型 | 两个正态按 \(\gamma\) 混合 |
| mixture density | 混合密度 | 加权**和**，不是加权几何平均 |
| complete-data log-likelihood | 完全数据对数似然 | \(L_c(\Psi)\) |
| EM algorithm | EM 算法 | E 步 + M 步 |
| E-step | E 步 | 潜变量的条件期望 |
| M-step | M 步 | 最大化完全数据似然 |
| identifiability | 可识别性 | 参数能否由观测分布唯一确定 |
| likelihood ridge | 似然脊 | 不可识别时似然几乎不变的参数方向 |
| label switching | 标签互换 | 混合模型成分标签不唯一 |
| parametric bootstrap | 参数化自助法 | 按拟合模型生成样本 |
| standard error | 标准误 | 估计量的抽样标准差 |
| asymptotic confidence interval | 渐近置信区间 | \(\hat\theta\pm z\sqrt{S_B^2}\) |
| adaptive signature design | 自适应特征设计 | Freidlin–Simon；也译「自适应标签设计」 |
| biomarker-adaptive threshold design | 生物标志物自适应阈值设计 | Jiang et al. (2007) |
| drop-the-losers design | 弃输家设计 | 期中丢弃劣效治疗 |
| seamless phase II/III design | 无缝 II/III 期设计 | 第 13 章 |
| enrichment phase | 富集阶段 | 诊断筛选 |
| randomization | 随机化 | 1:1 或分层随机 |
| subgroup | 亚组 | 诊断阳性/阴性、真阳性/假阴性 |
| estimand | 估计目标 | ICH E9(R1)；本讲接口 1 |
| intercurrent event | 伴发事件 | 估计目标五要素之一 |
| diagnostic drift | 诊断漂移 | 上市后阈值/批次变化 |
| analytical validation | 分析验证 | 诊断器械的检测性能 |
| clinical validation | 临床验证 | 诊断与临床结局的关联 |
| coverage probability | 覆盖率 | 区间覆盖真值的概率 |
| relative risk (RR) | 相对危险度 | Table 16.1 的效应量 |
| confidence interval (CI) | 置信区间 | 与检验对偶 |
| Bayes factor | 贝叶斯因子 | 本讲未用；与后验概率区分 |
| prior / posterior | 先验 / 后验 | 贝叶斯推断 |
| conjugate prior | 共轭先验 | Beta-Bernoulli、Normal-Normal、Gamma |
| Gibbs sampling | Gibbs 抽样 | 交替抽条件后验 |
| pre-test probability | 检验前概率 | 与 PPV 的关系 |
| spectrum bias | 谱偏倚 | 诊断准确性研究的人群选择偏倚 |

## 易错点

1. **把「诊断阳性人群」当「真阳性人群」**：这是本章所有错误的源头；(16.2) 的加权平均必须写出来。
2. **把 PPV 当固定属性**：PPV 依赖患病率；同一检验在不同人群的 PPV 不同。书里「患病率大于 10% 时 PPV 仅约 67.86%」的方向说反了。
3. **把 PPV 当敏感度**：敏感度是 \(P(诊断+|真+)\)，PPV 是 \(P(真+|诊断+)\)；两者在患病率低时差别巨大。
4. **把 \(\gamma_2\) 当 PPV**：诊断阴性者中真阳性的比例不是 PPV，而是 1−NPV；书里 Table 16.4 的注把两者都叫 PPV。
5. **把混合密度写成乘积**：加权**和** vs 加权**几何平均**；书里 (16.3) 是后者，积分不为 1。
6. **把 EM 当「一定能估 \(\gamma\)」**：混合模型的可识别性需要额外信息；书里的 EM 让 \(\gamma\) 自由估计，会在似然脊上漂移。
7. **把 \(\gamma\) 的验证值只当初始值**：如果模型可识别，初始值只影响收敛速度；如果不可识别，初始值决定了停在哪个局部解。书里把验证值当初始值，没有固定它。
8. **把偏倚说成「效能不足」**：偏倚是区间中心错了，增大样本量不能修复覆盖率。
9. **把设计字母当图号**：原书正文的设计 A/B 与 Figure 16.1/16.2 有错位；按图题读。
10. **把 \(\delta\) 当诊断阳性比例**：\(\delta=P(真+)\)，\(\pi=P(诊断+)\)；两者由 \(\delta=\pi\gamma_1+(1-\pi)\gamma_2\) 联系。
11. **把 \(\theta_5\) 的印刷式当正确**：方括号内 \(\gamma_1\) 与 \(1-\gamma_1\) 乘同一对比，退化为假阳性对比。
12. **把 \(\theta\) 的后验均值写成和**：应为两个后验均值之差，方差才是和。
13. **把自助法区间当有保证**：EM 不可识别时 \(S_B\) 混入识别不确定性；区间覆盖率没有保证。
14. **把 288 组合当唯一可能**：4 PPV × 3 SD × 3 n × 8 均值差；若书里还包括别的因子，组合数会变。
15. **把「14.6% 低于 0.9449」与「277 个高于 0.94」当自洽**：两者矛盾，引用时只取一个。
16. **把 Table 16.2 的成功概率当数据**：「Mild-to-moderate」不是规范术语，三档没有定义。
17. **把 Table 16.1 的 2+ 与 3+ 当同质**：3+ 显著、2+ 不显著；合并会稀释效应。
18. **把 FISH 当 IHC 评分**：FISH 是阳性/阴性，没有 2+。
19. **把「显著」当「真阳性患者获益」**：显著回答的是诊断阳性人群的问题；真阳性人群需要 \(\gamma\) 与分层。
20. **把贝叶斯当免费午餐**：先验敏感性、可识别性、监管可接受性都要单独论证。
21. **把设计 C/D 当「更多信息、没有代价」**：多亚组需要样本量、多重性控制与伦理辩护。
22. **把个体化医学的「最小化个体内变异」当精准医学的收益**：精准医学的收益是亚组效应异质性，不是方差变小。

## 原书问题记录

以下是核对第 16 章英文 PDF（印刷 411–432 / PDF 434–455）与译本 `chapter23.html` 后记录的问题，编号接第 15 讲的 206–225，从 **226** 开始。每条注明位置、原文、问题与建议；不能确认的标「待核」。

- **226**（Table 16.2，印刷 415 / PDF 438）目标人群行：精准医学列写「Population」，但受益者行写「Subgroup of patients」，16.2.1 的定义也说「分类到亚组」。表内自相矛盾；按定义应写「亚组」。另，「Mild-to-moderate」不是规范的成功概率术语。

- **227**（Table 16.1，印刷 413 / PDF 436）(a) 亚组计数与合计不一致：CTA 2+ 或 3+ 469 例，FISH(+)325+FISH(−)126=451，差 18；CTA 2+ 120 vs 32+83=115，差 5；CTA 3+ 349 vs 293+43=336，差 13；18=5+13，表未说明 18 例缺 FISH 结果如何处理。(b) CTA 2+ 或 3+ 的 RR=0.80 (0.64, 1.00)，上限恰为 1.00，书里未讨论边界。

- **228**（16.2.2，印刷 413 / PDF 436）正文说「FISH 或 CTA 评分为 2+ 的患者」，但 FISH 是阳性/阴性，没有 2+ 评分；2+ 是 CTA（IHC）的读数。两种检定的读数被混写。

- **229**（16.3.2，印刷 418 / PDF 441）「对一种患病率大于 10% 的疾病……PPV 也仅约为 67.86%」：PPV 是患病率的递增函数；67.86% 是 \(\pi=10\%\)、Se=Sp=.95 的点值，不是「大于 10%」时的值或上界。正确说法是「即使患病率达到 10%，PPV 也只有约 67.86%」。

- **230**（Table 16.2，印刷 415 / PDF 438）统计方法行三列完全相同（假设检验/置信区间），不能支持精准医学 vs 个体化医学的区分，也与 16.4 的贝叶斯方法不一致。

- **231**（16.2.3，印刷 414 / PDF 437）「统计学上，precision 通常指观测数据与真值接近的程度」：precision 通常指重复性/方差，accuracy 才指与真值接近；书里把 precision 定义成 accuracy，再用变异度解释 precision。「精准医学 = 最小化受试者间变异度」也把估计精度与效应异质性混为一谈。

- **232**（16.3.1，印刷 416 / PDF 439；Figure 16.1–16.2）正文在讲「设计 A（富集设计）」时写「诊断阳性者按 1:1 随机……（see Figure 16.2）」，但 Figure 16.2 是 Design B；紧接着 16.3.2 又写「Under Design B (Figure 16.2)」。设计 A 的图（Figure 16.1）画的是全员随机、诊断结果不用于随机化，与正文描述不符。另，16.4.1 写「Similar to Table 16.2 for the study design given in Figure 16.1」，把 Table 16.2（精准医学 vs 个体化医学的对照表）当作均值表引用；按上下文应为 Table 16.3。

- **233**（Table 16.4 注，印刷 425 / PDF 448）\(\gamma_i\) 被统称为 positive predicted value，\(i=1\)（诊断阳性）、\(i=2\)（诊断阴性）；但 \(P(真+|诊断-)\) 是 1−NPV，不是 PPV。正文 \(\gamma_2\) 的用法与注不一致。

- **234**（16.3.2，印刷 419 / PDF 441）(16.3) 写成两个正态密度的加权几何平均 \(\varphi_+^{\gamma}\varphi_-^{1-\gamma}\)，不是混合密度（加权和）；该表达式不对 \(y\) 积分到 1（\(\gamma=.5,\mu_+=120,\mu_-=100,\sigma=20\) 时积分 0.8825）。

- **235**（16.3.2，印刷 420 / PDF 442）(16.4) 中 \(\sigma^2\) 排版成 \(0^2\)（多处）；完全数据对数似然里的方差符号应为 \(\sigma^2\)。

- **236**（16.3.2，印刷 418–419 / PDF 441–442）「由于 \(\bar y_T-\bar y_C\) 低估 \(\mu_{T+}-\mu_{C+}\)，计划的样本量可能不足以检出真实效应」：偏倚不是效能不足；即使样本量无限大，朴素区间也只覆盖混合效应，覆盖率会趋近零。书里把「中心错位」说成「效能不足」。

- **237**（16.3.2，印刷 420–421 / PDF 443–444）EM 的 M 步：(a) \(\gamma\) 按组分别估计再平均，但 \(\gamma=P(真+|诊断+)\) 是总体参数；(b) 书里把验证得到的 \(\gamma\) **只当初始值**，让 EM 自由估计；模型在 Design B 下不可识别，书里没有讨论；(c) 模拟设定令 \(\mu_{C+}=\mu_{C-}=100\)（对照组单成分），对照组的 \(\gamma\) 完全不可识别。

- **238**（16.3.3，印刷 423 / PDF 446）「288 个覆盖率中只有 14.6% 低于 0.9449」与「277 个高于 0.94」矛盾：277+42=319>288。两者只能取一个；书里没有给表，无法判定哪个是笔误。

- **239**（16.3.3，印刷 423 / PDF 446）「EM 的绝对相对偏倚大多小于 0.05%」：对 5,000 次模拟、B=1,000 的自助法，蒙特卡洛误差约 \(1/\sqrt{1000}\approx3.2\%\)，0.05% 的精度不可信；更像「相对改进」或被四舍五入。

- **240**（16.4.1，印刷 424 / PDF 447）\(\theta_1\)–\(\theta_5\) 的下标/权重错误：(a) \(\theta_2\) 第二项缺真值下标；(b) \(\theta_3\) 用 \(\delta\)（真阳性比例）当混合权重，且 \(\mu_{T+-}\) 配 \(\gamma_2\)；(c) \(\theta_4\) 两项都用 \(\gamma_1\)，首项用假阳性对比；(d) \(\theta_5\) 第一个方括号内 \(\gamma_1\) 与 \(1-\gamma_1\) 乘同一对比，整项退化。正确混合权重是 \(\pi=P(诊断+)\)，由 \(\delta=\pi\gamma_1+(1-\pi)\gamma_2\) 反解。

- **241**（16.4.1，印刷 425 / PDF 448）「为获得 \(\gamma_i\) 与 \(\delta\) 的信息，FDA 推荐设计 D」：书里没有给出设计 D 的估计方程、样本量分配，也没有说明未诊断组的代表性假设。

- **242**（16.4.2，印刷 427 / PDF 450）先验写 Beta\((\alpha_r,\beta_r)\)，后验写 Beta\((\cdot+\alpha_\gamma,\cdot+\beta_\gamma)\)：同一组参数两套符号；若按先验，后验应为 \(\alpha_r,\beta_r\)。

- **243**（16.4.2，印刷 426–427 / PDF 449–450）\(x_{ij}\) 的条件后验用 \(\sigma_0^2\)（\(\mu\) 的先验方差），紧接着的 E 步期望用 \(\sigma^2\)（残差方差）；同一条件概率两处方差不同，正确应为 \(\sigma^2\)。

- **244**（16.4.2，印刷 428 / PDF 451）\(\theta\) 的条件后验均值写成两个分式之**和**；\(\theta=\mu_{T+}-\mu_{C+}\) 应为**差**（方差才是和）。按书中公式，\(\mu_{T+}\approx110,\mu_{C+}\approx102\) 的数据会得到后验均值约 212。左端还写成 \(f(\hat\theta\mid\cdot)\)，应为 \(f(\theta\mid\cdot)\)。

- **245**（16.4.3，印刷 428–430 / PDF 451–453）文献综述列出的「潜在收益」（缩短时间、更小样本、更高成功率、改善获益-风险、降低成本）是定性主张，没有给出模拟比较、适用条件或反例；读者无法判断哪个设计在什么参数下更好。

- **另记拼写与排版**：印刷 419 / PDF 442「ate the at the α level of significance level」重复；「date types」应为「data types」（印刷 417 / PDF 440）；「immunohistochemica」缺 s（印刷 413 / PDF 436）；「positive predicted value」在书里与「positive predictive value」混用（多处）；「Nityasuddhi and Böhning (2003)」的拼写按原书，未核原文；「Personalized Medicine^a」表头与注的对应关系在译本中丢失。

**待核**：16.4.2 的 Gibbs 抽样书里没有给迭代细节与模拟结果，本讲未当作已实现方法；「Nityasuddhi and Böhning (2003)」的渐近无偏结论需查原文；Table 16.1 的 18 例缺失是否在 FDA 原始说明书中有说明，需查一手资料。

## 复习清单

- [ ] 能说出传统医学、精准医学、个体化医学的推断单位与目标差异，并指出 Table 16.2 的三处内部矛盾。
- [ ] 能复述 NRC 对精准医学的定义：分类到亚组，不是为每个人造一种药。
- [ ] 能说出富集设计的两个阶段（富集阶段、随机化）与靶向临床试验的定义。
- [ ] 能逐行读出 Table 16.1：RR<1 的含义、3+ 显著/2+ 不显著、18 例缺失、FISH 与 CTA 的区别、10% 不一致。
- [ ] 能写出 (16.2) 并解释两项的权重与含义。
- [ ] 能推导偏倚公式 (16.2′)，说出偏倚为零的两个条件。
- [ ] 能用 Se、Sp、患病率计算 PPV，复算 67.86%，并指出书里「大于 10%」的方向错误。
- [ ] 能写出朴素两样本 t 检验与 CI，说明为什么覆盖率会崩溃而不是「效能不足」。
- [ ] 能写出两成分混合密度，指出 (16.3) 的乘积形式错在哪里、积分是多少。
- [ ] 能写出完全数据对数似然 (16.4) 的四项结构。
- [ ] 能写出 EM 的 E 步与 M 步，说明 \(\gamma\) 的可识别性问题。
- [ ] 能说明为什么验证得到的 \(\gamma\) 必须固定（或给先验），不能只当初始值。
- [ ] 能复述参数化自助法三步与检验 (16.5)。
- [ ] 能核对 288 = 4×3×3×8，并指出「14.6%」与「277」的矛盾。
- [ ] 能复述 16.3.3 的八条结论，区分哪些自洽、哪些不自洽。
- [ ] 能读出 Table 16.4 的四格结构与 \(\mu_{ijk}\) 的下标顺序。
- [ ] 能说出 \(\theta_1\)–\(\theta_5\) 各自想估什么，并指出印刷式的下标/权重错误。
- [ ] 能用 \(\delta=\pi\gamma_1+(1-\pi)\gamma_2\) 反解诊断阳性比例 \(\pi\)。
- [ ] 能说出设计 C 与设计 D 的区别，以及设计 D 的未诊断组提供什么信息。
- [ ] 能写出贝叶斯模型的三组先验与四个条件后验的**正确**形式。
- [ ] 能指出 \(\theta\) 的后验均值应为差，并解释为什么。
- [ ] 能列出贝叶斯方法的三个监管难点：先验可辩护性、可识别性、先验敏感性。
- [ ] 能完成案例 16.1 的 10 项审查，并写出三条核心审查意见。
- [ ] 能用自己的话向非统计人员解释「显著 ≠ 真阳性患者获益」。
- [ ] 能说出本章的五点底线：估计目标、\(\gamma\) 外部来源、设计可识别性、覆盖率、贝叶斯不是免死金牌。

## 代码与运行结果

`code/chapter-16.R` 是本讲的教学实现（不是原书代码/SAS 输出），覆盖 11 节：Table 16.1 计数、PPV/NPV、误分类偏倚与覆盖率、混合密度核对、书式 EM、固定 \(\gamma\) EM、剖面似然、参数化自助法与 (16.5)、小规模模拟、\(\theta_1\)–\(\theta_5\)、288 组合、贝叶斯后验符号。运行：

```
Rscript code/chapter-16.R
```

完整输出（R 4.6.0，2026-11-17 运行）：

```
R version: R version 4.6.0 (2026-04-24) 

== 1. 表 16.1 的计数与区间 ==
     subgroup   n   rr   lo   hi
 CTA 2+ or 3+ 469 0.80 0.64 1.00
     FISH (+) 325 0.70 0.53 0.91
     FISH (-) 126 1.06 0.70 1.63
       CTA 2+ 120 1.26 0.82 1.94
     FISH (+)  32 1.31 0.53 3.27
     FISH (-)  83 1.11 0.68 1.82
     CTA 3+ 349 0.70 0.51 0.89
     FISH (+) 293 0.67 0.51 0.89
     FISH (-)  43 0.88 0.39 1.98

亚组计数与合计的差：
CTA 2+ or 3+: 325+126=451，表列 469，差 18
CTA 2+:       32+83 =115，表列 120，差 5
CTA 3+:      293+43 =336，表列 349，差 13
三处差额合计 18 = 5 + 13；表里没有说明缺 FISH 结果的 18 例（问题 227）。
RR<1 表示死亡率降低（获益）；CTA 2+ or 3+ 的上限恰为 1.00（问题 227）。

== 2. PPV/NPV：书里的 67.86% ==
患病率 1%，Se=Sp=.95：PPV=0.1610，NPV=0.9995
患病率 5%，Se=Sp=.95：PPV=0.5000，NPV=0.9972
患病率 10%，Se=Sp=.95：PPV=0.6786，NPV=0.9942
患病率 20%，Se=Sp=.95：PPV=0.8261，NPV=0.9870
患病率 30%，Se=Sp=.95：PPV=0.8906，NPV=0.9779
π=.10 时 PPV=0.678571，四舍五入即 67.86%。
书里说「患病率大于 10%……PPV 仅约 67.86%」；实际上 PPV 随患病率递增，
67.86% 是 π=10% 这一点的值，>10% 时 PPV 更高（问题 229）。

== 3. 误分类下的偏倚与覆盖率 ==
PPV=0.5, Δ=20, σ=20, n=200：偏倚=-10.00，覆盖率=0.0060
PPV=0.7, Δ=20, σ=20, n=200：偏倚=-6.00，覆盖率=0.2214
PPV=0.8, Δ=20, σ=20, n=200：偏倚=-4.00，覆盖率=0.5410
PPV=0.9, Δ=20, σ=20, n=200：偏倚=-2.00，覆盖率=0.8401
PPV=1.0, Δ=20, σ=20, n=200：偏倚=0.00，覆盖率=0.9500
书里的最坏点（PPV=.5, Δ=20, σ=20, n=200）覆盖率 0.28%；
按正态近似算得 0.0060（差异来自 t 分布与有限样本）。
覆盖率不是「略低」，而是在 γ 较小时几乎归零：区间中心偏离 θ 达 (1−γ)Δ。

== 4. (16.3)：混合密度还是密度的几何平均？ ==
y=120, μ+=120, μ−=100, σ=20, γ=.5：
正确的混合密度 = 0.01602283
(16.3) 的乘积形式 = 0.01553483
在全轴上的积分：正确形式 1.000000；书里的形式 0.882497。
书里的形式不是混合密度：它不对 y 积分到 1（问题 234）。

== 5. 书里的 EM：γ 与均值一起估计 ==
真值 θ=20；朴素差=11.856；书式 EM θ̂=15.879（γ̂=0.510，σ̂=16.24，迭代 3000）
对照组两个成分均值：μ̂_C+=108.92，μ̂_C−=86.78（真值都是 100）
书里的模拟令 μ_C+=μ_C−=100，对照组是单成分；但 EM 允许两个成分分开，
对照组的混合比例不可识别，EM 会沿似然脊漂移，从而拖偏 μ̂_C+ 与 θ̂。
这是模型的可识别性问题，不是初始值问题（换初始值仍会漂移）；书里没有讨论。

== 5b. 固定 γ 时的剖面似然 ==
γ=0.44：θ̂(γ)=24.80（μ̂_T+=123.0，μ̂_T−=99.8）
γ=0.48：θ̂(γ)=23.87（μ̂_T+=122.0，μ̂_T−=98.9）
γ=0.50：θ̂(γ)=23.40（μ̂_T+=121.6，μ̂_T−=98.5）
γ=0.54：θ̂(γ)=22.48（μ̂_T+=120.7，μ̂_T−=97.6）
γ=0.58：θ̂(γ)=21.57（μ̂_T+=119.7，μ̂_T−=96.7）
γ=0.62：θ̂(γ)=20.68（μ̂_T+=118.8，μ̂_T−=95.7）
同一份数据，γ 每变动 .04，θ̂ 就反向变动约 0.9：γ 与 θ 强相关。
所以 γ 不能由同一份试验数据自由估计，必须外部固定；这是识别性的实质。

== 6. 固定 γ 的 EM（γ 由诊断有效性试验给出） ==
固定 γ=.5（验证值）：θ̂=23.401（真值 20），μ̂_T+=121.57，μ̂_T−=98.46，μ̂_C=98.17，σ̂=19.27
固定 γ 后，对照组的两个成分合成一个均值；试验组的混合比例已知，模型可识别。

== 7. 参数化自助法与检验 (16.5) ==
θ̂=23.401；S_B=3.760；t=|θ̂|/S_B=6.224；z_.975=1.960 → 拒绝 H0
95% 渐近 CI：23.401 ± 1.96×3.760 = (16.032, 30.771)

== 8. 小规模模拟（教学构造，不是书里的 288 组合） ==
PPV=0.5：朴素偏倚=-10.00（相对 -50.0%），覆盖率=0.017；EM 偏倚=-0.83，覆盖率=0.900
PPV=0.8：朴素偏倚=-3.92（相对 -19.6%），覆盖率=0.567；EM 偏倚=-0.15，覆盖率=0.917
趋势与书一致：PPV 越低，朴素法偏倚越大、覆盖率越差；固定 γ 的 EM 接近无偏。
书里的 288 组合、5,000 样本/组合、B=1,000 未复刻；这里是 60 次重复、B=80。

== 9. θ1–θ5 的下标与权重 ==
θ1=8.40；θ2=1.90（按表 16.4 补全下标后）
θ3：印刷式 3.56；按「诊断阳性子组」读法 8.40
θ4：印刷式 1.12；按「真阳性人群」读法需另给敏感度权重，不能只用 δ 和 γ1
θ5：印刷式 1.94；补全下标但仍用 δ 当权重 4.50
θ5 印刷式第一个方括号内 γ1 与 (1−γ1) 乘同一个对比，退化为 μT+− − μC+−。
δ 是真阳性比例，不是诊断阳性的比例；混合权重需要 P(诊断+)。
由 δ=πγ1+(1−π)γ2 反解：π=(δ−γ2)/(γ1−γ2)=0.200。
按 π 加权的全人群效应 = 3.20；按 δ 当权重（即补全后的 θ5）= 4.50。
两者只有在诊断无信息（γ1=γ2）或 δ=π 时才一致。

== 10. 288 个组合 ==
4 PPV × 3 SD × 3 n × 8 个均值差 = 288
36/288 = 0.1250（12.5%）；14.6% × 288 = 42.05，不是整数（问题 238）。

== 11. 贝叶斯后验：θ 的均值是差还是和？ ==
μ_T+ 后验均值 109.988；μ_C+ 后验均值 101.721
θ 的后验均值应为差：8.267；书里印的「两个分式相加」会得到 211.709。
后验方差 = 两者方差之和： 10.900 。

== 完 ==
```
