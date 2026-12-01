# 第 23 章　运用估计目标框架应对临床试验中断

> 原书第 23 章，印刷页 463–478（正文 463–475，参考文献 475–476，索引 477–478）。作者：Frank Bretz、Jiawei Wei、Xiaoling Wei，三人均属诺华。
>
> 前面二十二讲都在问「估计目标怎么写」。这一讲换一个问法：**当试验被外力打断时，你写好的那份估计目标，还成立吗？**
>
> 中断的特殊之处在于：它不改变你想问的问题，却改变了你能观察到什么。中心关了，访视没了，药送不到，患者感染了——这些都不是新的伴发事件类型，而是已有类型突然变多、并且集中出现在某一侧。框架要做的只有一件事：给每一个新出现的伴发事件指定策略，然后诚实地说出这个策略要求你相信什么。
>
> 本章的主线：**中断考验的不是你对五种策略的记忆，而是你敢不敢把「假设」两个字写清楚。**

## 学习目标

读完这一讲，你应该能够：

1. 定义临床试验中断，并说明它为什么既不等同于方案偏离，也不等同于伴发事件。
2. 复述 COVID-19 给试验带来的五类挑战，以及每一类首先冲击估计目标的哪个要素。
3. 说明 Physio4FMD 中「33% 无法及时治疗」对应哪一类伴发事件，以及治疗策略与假设策略各自的临床含义。
4. 复述风险评估的六项关键要素，并把每一项映射到五要素或估计量。
5. 写出 Van Lancker 等三个估计目标的五要素，指出两两之间究竟哪一格不同。
6. 说明为什么「不调整原估计目标」等价于对所有未预见伴发事件采用治疗策略。
7. 说明操作性伴发事件与健康状态伴发事件在策略选择上的不对称，并给出两条理由。
8. 说明「可估计性」为什么能反过来否决一个估计目标。
9. 说明缺失数据的「比例」为什么不能单独构成论据，以及敏感性分析在这里补的是什么。
10. 复述 Vansteelandt 的条件：什么情况下标准分析能保护零假设，以及它保护的究竟是哪个零假设。
11. 说明竞争风险如何把总生存的风险比拉向 1，并判断这是偏倚还是估计目标差异。
12. 说明人群漂移如何在试验进行中悄悄改掉人群要素，以及三种补救。
13. 说明为什么把一个伴发事件按严重程度拆成两个，会让估计值非单调地移动。

## 先修检查

| 概念 | 你需要知道的最小版本 | 出处 |
|---|---|---|
| 估计目标五要素 | 治疗条件、人群、变量、伴发事件、人群层面汇总 | 第 2 讲 2.3 |
| 五种伴发事件策略 | 治疗、假设、复合、治疗期间、主要层 | 第 2 讲 2.5 |
| 伴发事件 | intercurrent event；本教程统一译作「伴发事件」 | 第 2 讲 2.5 |
| 假设策略的「假设情形」 | 必须写明假想世界长什么样，不能只写「假设未发生」 | 第 2 讲 2.5 |
| 缺失数据机制 | MCAR / MAR / MNAR 的含义与区别 | 第 15 讲 15.2 |
| 参照基准填补 | 用对照臂的观测分布填补试验臂的缺失 | 第 15 讲 |
| 竞争风险 | 病因别风险与累积发生函数不是一回事 | 第 18 讲 |
| 边际 HR 与条件 HR | 两者不等，且边际 HR 不是常数 | 第 20 讲 20.2 |
| 逆概率删失加权 | 用删失概率的倒数给仍被观察到的人加权 | 第 22 讲 22.5 |
| 安全性估计目标 | 治疗期间策略与「在研」策略的区别 | 第 21 讲 21.3 |
| 去中心化试验 | 远程访视、居家给药对五要素的影响 | 第 22 讲 22.6 |
| I 类错误与期中分析 | 重复检验需要控制总 I 类错误 | 第 11 讲 |

> **缺先修时**　记住三句话：**（1）** 中断只是让伴发事件变多，不会发明第六种策略——五种策略仍然够用，不够用的是数据；**（2）** 每选一个策略，就等于承诺了一个假想世界，而假想世界必须能被描述、被相信、被敏感性分析检验；**（3）** 一个估计目标再漂亮，如果估不出来，就得换掉——可估计性是硬约束，不是软偏好。

---

## 23.1 引言

原书（印刷页 464）给的定义是：临床试验中断指**打断或阻碍临床试验正常进程与实施的不可预见事件或情形**，它们可能拖延试验，甚至使其完全停摆。后果是三件事：数据采集不一致、缺失数据、偏倚。三者叠加，试验数据的完整性与质量就难以保证。

本章主要聚焦 COVID-19，因为它在全球范围内造成了独特的挑战与前所未有的中断；但原书明确说，本章的考量同样适用于其他中断情形（印刷页 464）。

> **教学补充：中断、方案偏离、伴发事件，是三个不同层次的概念**　这三个词在日常讨论里经常被混用，但它们在框架里各占一个位置：
>
> - **中断**（disruption）是**外部事件**：某个外力让方案没法按原样执行。它是原因，不是估计目标里的任何一格。
> - **方案偏离**（protocol deviation）是**操作与合规**概念：实际做法偏离了方案。它是记录，不是估计目标里的任何一格。
> - **伴发事件**（intercurrent event）是**估计目标**概念：发生在治疗开始之后、影响结局测值的存在性或可解释性的事件。它才是框架直接处理的对象。
>
> 一次中断会产生许多伴发事件；一次伴发事件不一定构成方案偏离（方案允许的停药就不是）；一次方案偏离也可能与中断毫无关系。**框架只处理第三层。** 这也是为什么本章读起来不像「应急管理」，而像「重新写一遍估计目标」——中断本身不进模型，进模型的是它留下的伴发事件。

本章结构（印刷页 464–474）：

| 节 | 主题 | 本讲对应 |
|---|---|---|
| 23.1 | 引言 | 23.1 |
| 23.2 | COVID-19 大流行的影响 | 23.2 |
| 23.3 | 估计目标考量 | 23.3 |
| 23.4 | 估计方面的考量 | 23.4 |
| 23.5 | 特定疾病领域（卒中、肿瘤、CNS） | 23.5 |
| 23.6 | 对未来临床试验中断的启示 | 23.6 |
| 23.7 | 结束语 | 23.7 |

需要先说明一件事：**这一章在原书里没有任何表格，也没有任何插图**（本讲核对过 PDF 印刷页 463–476，无图像、无「Table 23」「Fig. 23」字样）。它是一个纯论述章节。所以本讲的所有图都是教学构造，不是原书图。

---

## 23.2 COVID-19 大流行的影响

### 23.2.1 时间线与挑战清单

原书（印刷页 464）从病毒本身讲起：SARS-CoV-2 是此前未被识别的冠状病毒株；2020 年 1 月 30 日 WHO 宣布「全球公共卫生紧急事件」，2020 年 3 月 11 日定性为「大流行」。

随后是挑战清单（Akacha 等, 2020，印刷页 464–465）：

1. 许多地区医疗系统不堪重负，医务人员大量投入 COVID-19 相关工作。
2. 政府管控措施直接影响试验监查、数据采集与药品供应。
3. 部分患者因担心接触病患、出行或身处公共场所，对出席计划访视迟疑不决。
4. 部分患者因 COVID-19 相关健康问题（住院、死亡）或管控措施（自我隔离、集中隔离、封控）无法出席访视。
5. 部分患者需要额外药物治疗 COVID-19 症状，或应对居家限制带来的其他健康问题——这些在设计阶段均未预见。

这些挑战最终都落到同一个地方：**难以遵守方案规定的程序**——给药、访视、有效性评估、实验室检测。于是数据受损（评估漏做、虚拟评估取代现场程序），解读变难（特定合并症或年龄组代表性不足）。

> **教学补充：把「挑战」翻译成「要素」**　上面五条是运营语言。要在框架里用，必须翻译成估计目标语言。这张表是本讲自己做的映射，不是原书表格：

| 挑战 | 典型伴发事件 | 首先冲击的要素 |
|---|---|---|
| 中心关停 | 无法到中心访视；关键评估缺失 | 变量（测值不存在） |
| 出行限制、封控 | 访视延迟；远程评估替代现场评估 | 变量（测量方式改变） |
| 药品供应中断 | 治疗中断、剂量减少 | 治疗条件（实际接受的治疗变了） |
| 患者感染 | 停药、住院、死亡 | 伴发事件；严重时改变变量本身 |
| 额外用药 | 合并用药 | 治疗条件（附加用药是否算方案的一部分） |
| 医疗系统超载 | 卒中患者不再就诊、不再入组 | 人群（入组人群构成改变） |

这张表的价值在于：**同一场中断，会在不同试验里落在不同格子上。** 一个以死亡为终点的肿瘤试验，中心关停主要伤变量；一个以功能评分为终点的卒中试验，中心关停同时伤变量与人群；一个依赖静脉给药的试验，供应中断直接改治疗条件。所以「疫情对试验有什么影响」这句话没法统一回答，只能逐试验翻译。

### 23.2.2 Physio4FMD：一次中断的完整切片

原书（印刷页 465）用 Physio4FMD 试验做例子（Marston 等, 2023）。这是一个纳入功能性神经障碍成人患者的随机对照试验；干预是一套专门的物理治疗方案，对照是常规治疗；评估在基线、6 个月、12 个月进行，主要变量是随机后 12 个月的躯体功能问卷；主要目标是评估专门物理治疗相对常规治疗在减轻残疾上的有效性。

疫情造成的具体后果：**2020 年 3 月前入组的患者中，33% 无法及时获得治疗**。于是有人没在预期随访期内接受分配的治疗，有人出现明显延迟。试验的应对是：改用远程评估、提供线上资源、延长随访期；同时必须讨论预先计划的统计分析要不要改、怎么改。

> **教学补充：「33% 无法及时治疗」是哪一类伴发事件？**　这是「治疗延迟或未接受分配治疗」，属于**操作性**伴发事件（因为原因是中心关停与出行限制），不是健康状态伴发事件。它对应两种完全不同的临床问题：
>
> - **治疗策略**：延迟算作「提供这套物理治疗服务」在真实世界里的实际表现。问的是「在会发生中断的医疗系统里提供这套服务，效果如何」。
> - **假设策略**：假定这 33% 按时接受了治疗。问的是「这套治疗本身，如果按时足量给予，效果如何」。
>
> 原书没有替这个试验选边，只说「必须讨论」。这个谨慎是对的：两个问题都合理，但答案不同，而且**只有第二个需要额外假设**——它要求你能对「如果按时治疗会怎样」做出可信的推断。
>
> 还有一处容易被忽略：试验把评估方式从现场改成了远程。这**不是伴发事件**，是**变量要素的测量方式变了**。远程躯体功能问卷与现场问卷是否可互换，是一个测量学问题（第 22 讲 22.6 讨论过「切合用途」与「切合使用」），不能靠选一个伴发事件策略来解决。

### 23.2.3 风险评估与六项关键要素

原书（印刷页 465–466）接着综述了文献里的应对思路。Meyer 等（2020）建议用**汇总的盲态数据**做风险评估，判断受影响的试验还能不能产出可解释的结果；Hemmings（2020）、Collins 与 Levenson（2020）有类似讨论。原书补了一句很关键的话：这种风险评估若能**前瞻性地**预判尚未显现但很可能出现的效应，并在整个试验期间持续保持，会更有帮助。

然后是六项关键要素（印刷页 466）。原书用「包括但不限于」引出，说明它不是清单的终点：

1. 判定是否需要修改试验，以保障患者安全、维持试验完整性。
2. 识别受疫情影响的患者，并了解疫情对他们造成的影响。
3. 决定应当采集哪些额外信息，以便有效监测、记录并处理疫情相关问题。
4. 在远程数据采集的优势，与「新方法可能无法同原方法完全互换」的风险之间取得平衡。
5. 评估缺失数据的程度以及造成缺失的具体原因。
6. 判定预先计划的分析方法与分析人群定义有无改动，以及有哪些额外的敏感性分析需要在揭盲前预先设定。

> **教学补充：六项要素分别落在哪里**　这张映射表也是本讲做的：

| 关键要素 | 落在哪 | 产出物 |
|---|---|---|
| 1 是否修改试验 | 设计层，不进估计目标 | 方案修订记录 |
| 2 识别受影响患者 | 伴发事件的定义 | 伴发事件的可操作定义（日期、原因、是否归因于疫情） |
| 3 采集哪些额外信息 | 伴发事件的定义 + 策略选择的前提 | 事件日期、原因、是否归因于疫情 |
| 4 远程 vs 现场 | 变量要素（测量方式） | 测量等价性论证 |
| 5 缺失程度与原因 | 估计量的假定 | 缺失机制假设、敏感性分析 |
| 6 分析与人选定义改动 | 估计目标 + 估计量 | 揭盲前锁定的分析计划 |

第 3 项值得多说一句：**「能否把事件明确归因于疫情」不是分析阶段能回答的问题，它取决于当时有没有采数据。** 后面 23.5.3 会看到，监管方接受假设策略时，往往附带「必须能明确且唯一地归因于疫情」这个条件——而这个条件能不能满足，在第 3 项就已经决定了。

### 23.2.4 监管指南与文献地图

原书（印刷页 466）列了监管侧的动作：MHRA（2020）、EMA（2020a）、FDA（2021）都发布了针对疫情影响的指南；Bacchieri 等（2020）提出了一套风险与缓解措施计划（RiMiCOPa），以 EMA（2020b）与 FDA（2021）指南为基础，并建立在估计目标框架之上；Leahy 等（2020）讨论了疫情对卫生技术评估的影响——治疗效应、成本、生命年、效用、中止率、证据合成与外推都可能变，而且疫情造成的财政缺口会让新治疗的资金更紧张。

文献地图可以整理成一张表：

| 文献 | 关注点 | 与本讲的关系 |
|---|---|---|
| Meyer 等（2020） | 盲态汇总数据的风险评估；统计问题的系统梳理 | 23.2.3 六要素的来源 |
| Akacha 等（2020） | 完整性与可解释性的挑战清单 | 23.2.1 五类挑战 |
| Degtyarev 等（2020） | 肿瘤试验；TTE 终点；假设策略 | 23.5.2 |
| Cro 等（2020） | 缺失数据的四步策略 | 23.4.3 |
| Kahan 等（2020） | COVID 住院患者试验的估计目标定义 | 23.4.3 |
| Van Lancker 等（2023） | 三个假设型估计目标及其估计量 | 23.3.2、23.4.3 |
| Vansteelandt（2023） | I 类错误；伴发事件率相等时的标准分析 | 23.4.4 |
| Yassi 等（2021） | 卒中试验 | 23.5.1 |
| Mészáros 等（2023） | CNS 试验的监管策略调查 | 23.5.3 |

---

## 23.3 估计目标考量

### 23.3.1 五要素，以及「不调整」意味着什么

原书（印刷页 467）先复述定义：估计目标由五个要素的精确规定来描述——治疗条件、人群、变量、伴发事件、人群层面汇总（第 2 章）。五要素要与试验目的匹配，并且要涵盖每个要素的定义，连同处理伴发事件的适宜策略。

接着是一个很容易被读快的判断（印刷页 467）：

> 不对原有估计目标作出调整，就意味着对所有不可预见的伴发事件一律采用**治疗策略**。

这句话值得展开。**「不调整」不是「什么都不做」，而是「默认选了一个策略」。** 因为如果你不写策略，分析时的默认行为是：不管患者中途发生了什么，都按随机分组比较最终观测到的结局——这正是治疗策略的定义（伴发事件被视为治疗条件在真实世界中实施的一部分，事件后的数据照用）。所以「我们没改估计目标」这句话，实际上等于「我们对所有新出现的伴发事件都用了治疗策略」。这个默认值是否合适，需要单独论证，不能因为「没改」就免检。

原书随即给出方向性判断：当伴发事件与**操作性挑战**相关时，用假设策略表述临床问题「似乎是合理的」（Meyer 等, 2020；Akacha 等, 2020）；当伴发事件与**健康状况**相关时，假设策略的相关性与可接受性「可能就不那么明确了」——原书举的例子是：在死亡属于感兴趣结局的心血管试验里，由 COVID-19 导致的死亡。

> **教学补充：这个不对称从哪来**　原书只给了结论，没给理由。至少两条理由可以支撑它：
>
> **第一，假想世界的可描述性不同。**「如果没有封控，这位患者会按时来访视」是一个窄假设：改变的只是就医通道，患者的疾病进程基本不变。「如果这位患者没有感染 COVID」是一个宽假设：改变的是他的整个风险剖面，包括可能致命的急性事件。前者容易描述也容易辩护，后者很难。
>
> **第二，更隐蔽的一条：伴发事件可能是治疗效应的通道。** 如果试验药降低了感染风险，那么「感染」就是治疗起作用的一条路径。用假设策略把感染抹掉，等于把这条路径上的效应也一起抹掉了；用治疗策略保留它，才是「这个药在真实世界里带来的全部后果」。当伴发事件本身可能是效应的一部分时，假设策略会系统性低估疗效。这条在原书里没有明说，是本讲的补充。

### 23.3.2 Van Lancker 等的三个估计目标

原书（印刷页 467–468）详细介绍了 Van Lancker 等（2023）提出的三个估计目标。三个都用了假设策略，但**假设的情形与人群不同**。这是本章最需要读细的一段。

**估计目标 1：整体人群，操作性事件假设、健康事件治疗策略。**

人群是疫情前、疫情中、疫情后入组的**全部**患者。假想世界是：个体从疫情暴发起仍可能感染 COVID-19，但**不会经历疫情造成的管理与操作挑战**——没有封控、没有行政限制、没有因疫情原因退出试验用药、没有因疫情原因的不依从。在这个世界里，与操作性和管理性挑战相关的伴发事件用假设策略处理。但个体仍可能感染、仍可能接种疫苗；这些**健康相关**的伴发事件可能造成退出或中断用药，用**治疗策略**处理。

**估计目标 2：大流行后世界的人群，策略同估计目标 1。**

人群换成「社会与医疗系统已经适应与 COVID-19 共存」的世界里的患者。原书说这一定义「颇为务实」，因为该人群内部会因疫苗接种水平、感染率等因素而有差异。假想设定与估计目标 1 相同（可以感染，但没有管理与操作挑战）。**它与估计目标 1 的唯一区别是人群要素。**

**估计目标 3：COVID-19 不存在的世界，全部假设策略。**

这个估计目标对应试验最初的目标。所有 COVID-19 相关事件都用假设策略。原书给了三个具体的假设情形（印刷页 468）：

- 因疫情原因退出随机化用药的患者，如果继续留在随机化治疗上，结局会如何；
- 因疫情原因中断用药的患者，如果未中断、继续接受随机化治疗，结局会如何；
- 感染了 COVID-19、或因 COVID-19 接受治疗或接种疫苗的患者，如果未被感染、未接受治疗或未接种，结局会如何。

人群聚焦于**疫情之前实际入组**的那部分人。

三个估计目标的五要素对照如下（本讲据原书正文整理）：

| 要素 | 估计目标 1 | 估计目标 2 | 估计目标 3 |
|---|---|---|---|
| 治疗条件 | 随机分配的治疗 | 同左 | 同左 |
| 人群 | 疫情前、中、后入组的全部患者 | 大流行后世界中的患者人群 | 疫情前实际入组的患者 |
| 变量 | 试验原定有效性终点 | 同左 | 同左 |
| 伴发事件 · 操作性 | 假设策略 | 假设策略 | 假设策略 |
| 伴发事件 · 健康状态 | 治疗策略 | 治疗策略 | 假设策略 |
| 人群层面汇总 | 原方案指定的组间对比 | 同左 | 同左 |

> **教学补充：三个估计目标其实是一个 2×2 表里的三个格子**　把「人群」和「健康状态伴发事件的策略」两个维度交叉，会得到四个格子：
>
> | | 健康事件用治疗策略 | 健康事件用假设策略 |
> |---|---|---|
> | **整体人群** | 估计目标 1 | （原书未列） |
> | **大流行后人群** | 估计目标 2 | （原书未列） |
> | **疫情前人群** | （原书未列） | 估计目标 3 |
>
> 原书自己也说这不是穷举清单（印刷页 468）。空格子里至少有一个是合理的问题：「疫情前入组的人 + 健康事件用治疗策略」，问的是「这批人里，如果不发生操作性中断，包括 COVID 在内的所有健康事件照常发生，效应是多少」。它没被列出来，但不违法。这说明**三个估计目标不是三种策略，而是三个问题**；策略只是问题的一部分。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 23-A　三个估计目标：谁被假设掉，谁的数值就变</p>
    <p class="viz-sub">教学构造：$\tau=0.30$ 为无伴发事件时的治疗效应；$d_O=-0.20$ 为操作性伴发事件对结局的影响，$d_H=-0.30$ 为健康状态伴发事件的影响。加法模型下三条线都是直线，差别只在斜率与截距。数值与 <code>code/chapter-23.R</code> 第 1 节一致。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls" style="flex-wrap:wrap">
      <div class="ctl"><label for="e3-po">操作性伴发事件比例 π_O <output id="e3-po-out">0.25</output></label><input type="range" id="e3-po" min="0" max="60" step="1" value="25"></div>
      <div class="ctl"><label for="e3-ph">健康状态伴发事件比例 π_H <output id="e3-ph-out">0.10</output></label><input type="range" id="e3-ph" min="0" max="50" step="1" value="10"></div>
    </div>
    <div class="viz-controls" style="margin-top:6px">
      <button class="btn on" id="e3-p1">默认</button>
      <button class="btn" id="e3-p2">疫情很重</button>
      <button class="btn" id="e3-p3">只有操作性中断</button>
      <button class="btn" id="e3-p4">健康事件很多</button>
    </div>
    <div id="e3-f1"></div>
    <div id="e3-f2"></div>
    <div class="viz-readout" id="e3-out"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>全治疗策略（不调整）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>估计目标 1 / 2</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>估计目标 3</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var poIn = document.getElementById("e3-po"), phIn = document.getElementById("e3-ph");
    var h1 = document.getElementById("e3-f1"), h2 = document.getElementById("e3-f2");
    var out = document.getElementById("e3-out");
    if (!poIn || !phIn || !h1 || !h2 || !out) return;
    var Est = window.Est;
    if (!Est || !Est.Chart) return;

    var TAU = 0.30, DO = -0.20, DH = -0.30;
    function f3(v) { return (Math.round(v * 1000) / 1000).toFixed(3); }
    function f2s(v) { return (v >= 0 ? "+" : "") + (Math.round(v * 1000) / 1000).toFixed(3); }

    function draw() {
      var po = +poIn.value / 100, ph = +phIn.value / 100;
      document.getElementById("e3-po-out").textContent = po.toFixed(2);
      document.getElementById("e3-ph-out").textContent = ph.toFixed(2);

      var tpNow = TAU + po * DO + ph * DH;
      var e12Now = TAU + ph * DH;
      var e3Now = TAU;

      var aTP = [], aE12 = [], aE3 = [], bTP = [], bE12 = [], bE3 = [];
      var i, x;
      for (i = 0; i <= 60; i++) {
        x = 0.6 * i / 60;
        aTP.push([x, TAU + x * DO + ph * DH]);
        aE12.push([x, TAU + ph * DH]);
        aE3.push([x, TAU]);
      }
      for (i = 0; i <= 60; i++) {
        x = 0.5 * i / 60;
        bTP.push([x, TAU + po * DO + x * DH]);
        bE12.push([x, TAU + x * DH]);
        bE3.push([x, TAU]);
      }

      var c1 = new Est.Chart(h1, {
        height: 230, margin: { top: 14, right: 18, bottom: 44, left: 58 },
        xDomain: [0, 0.6], yDomain: [0, 0.36], xTicks: 6, yTicks: 4,
        xLabel: "操作性伴发事件比例 π_O（π_H 固定在当前值）", yLabel: "估计值",
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      c1.setScales([0, 0.6], [0, 0.36]).axes();
      c1.line(aE3, { color: "var(--series-3)", width: 2, dash: "5 4" });
      c1.line(aE12, { color: "var(--series-2)", width: 2.2, dash: "4 3" });
      c1.line(aTP, { color: "var(--series-1)", width: 2.6 });
      c1.dots([[po, tpNow]], { color: "var(--series-1)" });
      c1.dots([[po, e12Now]], { color: "var(--series-2)" });
      c1.dots([[po, e3Now]], { color: "var(--series-3)" });

      var c2 = new Est.Chart(h2, {
        height: 230, margin: { top: 14, right: 18, bottom: 44, left: 58 },
        xDomain: [0, 0.5], yDomain: [0, 0.36], xTicks: 5, yTicks: 4,
        xLabel: "健康状态伴发事件比例 π_H（π_O 固定在当前值）", yLabel: "估计值",
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      c2.setScales([0, 0.5], [0, 0.36]).axes();
      c2.line(bE3, { color: "var(--series-3)", width: 2, dash: "5 4" });
      c2.line(bE12, { color: "var(--series-2)", width: 2.2, dash: "4 3" });
      c2.line(bTP, { color: "var(--series-1)", width: 2.6 });
      c2.dots([[ph, tpNow]], { color: "var(--series-1)" });
      c2.dots([[ph, e12Now]], { color: "var(--series-2)" });
      c2.dots([[ph, e3Now]], { color: "var(--series-3)" });

      var msg = "当前 π_O = " + po.toFixed(2) + "、π_H = " + ph.toFixed(2) + "：" +
        "全治疗策略 = <b>" + f3(tpNow) + "</b>；估计目标 1/2 = <b>" + f3(e12Now) + "</b>；估计目标 3 = <b>" + f3(e3Now) + "</b>。" +
        " 1/2 与 3 的差 = " + f2s(e12Now - e3Now) + "（= π_H·d_H）；" +
        " 全治疗策略与 1/2 的差 = " + f2s(tpNow - e12Now) + "（= π_O·d_O）。" +
        " 左图三条线里只有红色随 π_O 动；右图蓝色与红色一起动，绿色不动。";
      out.innerHTML = msg;
    }

    function apply(idx, po, ph) {
      poIn.value = String(Math.round(po * 100));
      phIn.value = String(Math.round(ph * 100));
      var ids = ["e3-p1", "e3-p2", "e3-p3", "e3-p4"];
      for (var j = 0; j < ids.length; j++) document.getElementById(ids[j]).classList.remove("on");
      if (idx >= 0) document.getElementById(ids[idx]).classList.add("on");
      draw();
    }
    poIn.addEventListener("input", draw);
    phIn.addEventListener("input", draw);
    document.getElementById("e3-p1").addEventListener("click", function () { apply(0, 0.25, 0.10); });
    document.getElementById("e3-p2").addEventListener("click", function () { apply(1, 0.50, 0.30); });
    document.getElementById("e3-p3").addEventListener("click", function () { apply(2, 0.40, 0.00); });
    document.getElementById("e3-p4").addEventListener("click", function () { apply(3, 0.15, 0.45); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

读数（与 `code/chapter-23.R` 第 1 节一致）：默认参数下，全治疗策略 $=0.220$，估计目标 1/2 $=0.270$，估计目标 3 $=0.300$。两个差值分别是 $\pi_H d_H=-0.030$ 与 $\pi_O d_O=-0.050$。

这张图要说的是：**三个估计目标的差别不是「保守程度」，而是「哪些事件被计入」。** 左图里，操作性事件比例从 0 涨到 0.6，两个假设型估计目标一动不动——因为操作性事件在它们里面已经被假设掉了，比例再大也不进数值。右图里，健康事件比例一涨，估计目标 1/2 跟着往下走（它用治疗策略保留了这部分），估计目标 3 仍然不动。**一条线动不动，就是它「记不记这笔账」的体检。**

### 23.3.3 三个估计目标怎么选

原书（印刷页 468）给了三条判断：

1. **估计目标 2 对未来试验设计是相关的。** 理由：即便大多数人群已接种疫苗、免疫水平很高，未来医疗实践仍可能与疫情前略有不同。
2. **当相当比例受试者在疫情前或疫情期间入组并接受治疗时，估计目标 1 往往是务实的选择。** 因为你的数据主要来自那批人。
3. **清单不是穷举。** 例如鉴于新变异株不断出现，在处理「COVID-19 相关治疗中止」这类伴发事件时，治疗策略也可能是恰当的。

第 3 条值得停一下：它说明**同一个伴发事件在不同试验里可以配不同策略**，判断依据是「你想回答什么」以及「你能估什么」，不是事件本身的名称。

> **教学补充：估计目标 2 有一个原书没有展开的困难**　估计目标 2 的人群是「大流行后世界中的患者人群」。但试验实际入组的人横跨疫情前、中、后——如果后段入组的人很少，这个人群就没有足够的直接数据。这时要么限制入组期（那主要分析就只能用一小部分数据），要么从实际样本外推（那需要一个原书没有提供的可迁移性假设）。**换句话说，估计目标 2 的「务实」是对未来试验而言的，对已经做完的试验未必务实。** 这句话原书没说，是本讲的判断，读者可以不同意，但需要正面处理这个问题。

### 23.3.4 可估计性：唯一能否决估计目标的硬约束

原书在 23.3 节末尾（印刷页 468）写了一段很重的话：

> 无论选定哪个估计目标，关键都在于：所靶向的结局必须能够凭借有依据的假定和合理可信的敏感性分析得到可靠估计。若这一点做不到，例如由于对疾病或药物了解有限、无法对缺失数据或假设情境下的数据进行填补，就应当改选另一个估计目标。具体而言，在与 COVID-19 相关的伴发事件数量很多的情形下，治疗策略可能比假设策略更适于作出可靠估计。

这段话把「可估计性」放在了「相关性」之上。通常我们按「这个问题有没有临床意义」选估计目标；原书说，还要加一道闸：**这个问题在这个试验里估得出来吗？** 估不出来，再相关也得换。

这条约束在疫情场景里特别容易触发，因为假设策略要求你填补两类东西：

- **缺失的结局**：患者没来随访，12 个月的问卷没有。
- **反事实的结局**：患者感染了 COVID 并停药，你要假定「如果没感染、没停药」会怎样。

第一类靠缺失数据方法，第二类靠对疾病与药物的理解。当伴发事件比例很高时，第二类填补会主导估计值——**你估的其实主要是你的假设，不是数据**。这时治疗策略反而更可靠：它不需要填补反事实，只需要接受「事件后的数据也算数」。

---

## 23.4 估计方面的考量

### 23.4.1 三条一般原则，在疫情下不变

原书（印刷页 468–469）把估计问题交给第四部分（第 15–18 章），并说那些原则**对疫情特有的估计问题仍然适用**。然后列了三条：

1. **为每个估计目标选一个相匹配的估计量**，使它能给出可作为可靠解读基础的估计值。
2. **起点是假定**：明确伴发事件的发生及其对结局的影响（包括对结局缺失的影响）的关键假定。
3. **主估计量之后必须有敏感性估计量**，并说明其假定与主估计量的假定**有何不同**。

第 3 条里「有何不同」四个字是重点。一个敏感性分析如果只是换了个软件、换了个协变量，而假定没变，它就不是敏感性分析，是重复计算。**敏感性分析的价值等于它改变了哪个假定。**

原书接着讲缺失数据（印刷页 469）：受疫情影响的试验，缺失量很可能大幅增加；疫情相关缺失必须在**每个估计目标和每种分析方法**的语境下分别处理。Van Lancker 等（2023）指出他们文章里讨论的所有估计方法都对缺失量高度敏感。原书随后写了一句很谨慎的话：

> 无法规定一个缺失数据比例阈值、超过它分析就失效；方法的表现取决于关于未观测数据的底层假定是否成立。

这句话是本讲要重点展开的（见 23.4.2）。它的意思不是「缺失多少都无所谓」，而是「**比例本身不是判据，机制才是**」。

### 23.4.2 缺失比例为什么不能单独当论据

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 23-B　缺失比例一模一样，偏倚可以差出 0.3 个标准差</p>
    <p class="viz-sub">教学构造：结局 $Y\sim N(0,1)$，两臂真值相同（真差 = 0）。两臂的边际观测率都固定为 80%，只有「观测与否对 $Y$ 的依赖强度」不同：对照组 $\beta_0=0$（完全随机缺失），试验组 $\beta_1=b$。曲线为数值积分得到的解析偏倚，非模拟；与 <code>code/chapter-23.R</code> 第 9 节一致。纵轴上限固定为 1，便于在不同观测率下比较；观测率调到 50% 时偏倚可以更大。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls" style="flex-wrap:wrap">
      <div class="ctl"><label for="ms-b">试验组缺失对结局的依赖 β₁ <output id="ms-b-out">1.0</output></label><input type="range" id="ms-b" min="0" max="30" step="1" value="10"></div>
      <div class="ctl"><label for="ms-r">两臂共同观测率 <output id="ms-r-out">80%</output></label><input type="range" id="ms-r" min="40" max="95" step="5" value="80" data-scale="pct"></div>
    </div>
    <div class="viz-controls" style="margin-top:6px">
      <button class="btn on" id="ms-p1">默认（20% 缺失）</button>
      <button class="btn" id="ms-p2">完全随机缺失</button>
      <button class="btn" id="ms-p3">强依赖</button>
      <button class="btn" id="ms-p4">缺失 50%</button>
    </div>
    <div id="ms-f1"></div>
    <div class="viz-readout" id="ms-out"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>完成者均值之差（= 偏倚）</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>0</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var bIn = document.getElementById("ms-b"), rIn = document.getElementById("ms-r");
    var host = document.getElementById("ms-f1"), out = document.getElementById("ms-out");
    if (!bIn || !rIn || !host || !out) return;
    var Est = window.Est;
    if (!Est || !Est.Chart) return;

    function simpson(f, a, b, n) {
      if (n % 2) n += 1;
      var h = (b - a) / n, s = f(a) + f(b), i;
      for (i = 1; i < n; i++) s += (i % 2 ? 4 : 2) * f(a + i * h);
      return s * h / 3;
    }
    function lg(x) { return 1 / (1 + Math.exp(-x)); }
    var NORM = 1 / Math.sqrt(2 * Math.PI);
    function dens(y) { return Math.exp(-0.5 * y * y) * NORM; }
    function obsMean(a, b) {
      var num = simpson(function (y) { return y * lg(a + b * y) * dens(y); }, -7, 7, 1200);
      var den = simpson(function (y) { return lg(a + b * y) * dens(y); }, -7, 7, 1200);
      return num / den;
    }
    function rate(a, b) {
      return simpson(function (y) { return lg(a + b * y) * dens(y); }, -7, 7, 1200);
    }
    function solveA(b, target) {
      // rate(a, b) 随 a 单调递增：a 小 → 观测率低。二分时若中点在目标下方，向左收。
      var lo = -12, hi = 12, i, mid;
      for (i = 0; i < 80; i++) {
        mid = 0.5 * (lo + hi);
        if (rate(mid, b) < target) lo = mid; else hi = mid;
      }
      return 0.5 * (lo + hi);
    }
    function f3(v) { return (Math.round(v * 1000) / 1000).toFixed(3); }

    function draw() {
      var b = +bIn.value / 10;
      var r = +rIn.value > 1 ? +rIn.value / 100 : +rIn.value;
      document.getElementById("ms-b-out").textContent = b.toFixed(1);
      document.getElementById("ms-r-out").textContent = Math.round(r * 100) + "%";

      var a0 = solveA(0, r), a1 = solveA(b, r);
      var biasNow = obsMean(a1, b) - obsMean(a0, 0);

      var pts = [], i, x, v;
      for (i = 0; i <= 60; i++) {
        x = 3 * i / 60;
        v = obsMean(solveA(x, r), x) - obsMean(a0, 0);
        pts.push([x, v]);
      }

      var c = new Est.Chart(host, {
        height: 260, margin: { top: 16, right: 20, bottom: 46, left: 62 },
        xDomain: [0, 3], yDomain: [0, 1], xTicks: 6, yTicks: 5,
        xLabel: "试验组缺失对结局的依赖强度 β₁（对照组 β₀ = 0）", yLabel: "完成者均值之差",
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      c.setScales([0, 3], [0, 1]).axes();
      c.hline(0, { color: "var(--ink-3)", dash: "3 4" });
      c.line(pts, { color: "var(--series-1)", width: 2.6 });
      c.dots([[b, biasNow]], { color: "var(--series-1)", r: 5.5 });
      c.vline(b, { color: "var(--series-2)", dash: "3 3" });

      var msg = "两臂观测率都 = " + Math.round(r * 100) + "%，缺失比例完全相同。" +
        " 当前 β₁ = " + b.toFixed(1) + "：完成者均值之差 = <b>" + f3(biasNow) + "</b>，" +
        "而真实差是 0。";
      if (b === 0) msg += " β₁ = 0 时缺失完全随机，偏倚为 0——<b>缺失比例再高也不偏</b>。";
      else msg += " 偏倚全部来自「谁更容易被观测到」与结局的关系。";
      out.innerHTML = msg;
    }

    function apply(idx, b, r) {
      bIn.value = String(Math.round(b * 10));
      rIn.value = String(Math.round(r * 100));
      var ids = ["ms-p1", "ms-p2", "ms-p3", "ms-p4"];
      for (var j = 0; j < ids.length; j++) document.getElementById(ids[j]).classList.remove("on");
      if (idx >= 0) document.getElementById(ids[idx]).classList.add("on");
      draw();
    }
    bIn.addEventListener("input", draw);
    rIn.addEventListener("input", draw);
    document.getElementById("ms-p1").addEventListener("click", function () { apply(0, 1.0, 0.80); });
    document.getElementById("ms-p2").addEventListener("click", function () { apply(1, 0.0, 0.80); });
    document.getElementById("ms-p3").addEventListener("click", function () { apply(2, 3.0, 0.80); });
    document.getElementById("ms-p4").addEventListener("click", function () { apply(3, 1.5, 0.50); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

读数（与 `code/chapter-23.R` 第 9 节一致，两臂观测率均 80%）：

| 试验组 $\beta_1$ | 偏倚 | 含义 |
|---|---|---|
| 0 | 0.000 | 完全随机缺失，20% 缺失也不偏 |
| 0.5 | +0.096 | 结局好的人更容易被观测到 |
| 1.0 | +0.173 | |
| 1.5 | +0.227 | |
| 2.0 | +0.262 | |
| 3.0 | +0.301 | 接近 0.3 个标准差 |

（观测率降到 50% 时，同样的 $\beta_1=3.0$ 给出的偏倚是 +0.689——**缺失比例越高，机制造成的偏倚越大**。两者不是独立的两件事：比例是机制的放大器。）

这张图是对「缺失 20%，在可接受范围内」这句话的直接反驳。**20% 这个数字本身不携带任何关于偏倚的信息**；同样的 20%，偏倚可以从 0 到 0.3 个标准差。原书说「无法规定阈值」，说的就是这个：阈值只能针对机制，不能针对比例。

> **教学补充：那为什么审评里还是有「缺失超过 X% 要额外说明」的做法？**　因为那是**风险分诊**，不是**有效性判据**。高缺失比例意味着「你需要更认真地论证机制」，不意味着「结果一定不可信」。两者混淆时会出现两种错误：一是把高缺失但机制良好的试验一票否决，二是把低缺失但机制糟糕的试验直接放行。后一种更危险，因为它看起来干净。

### 23.4.3 具体的估计方法

原书（印刷页 469）列了一串文献，每篇对应一类方法：

| 文献 | 方法/问题 |
|---|---|
| Van Lancker 等（2023） | 三个假设型估计目标的潜在估计量；基于似然的分析、多重填补、简单与增广逆概率加权 |
| Lasch 与 Guizzaro（2022） | 模拟研究，比较「COVID 相关伴发事件用假设策略」的估计目标的不同估计量 |
| Guo 等（2020） | 疫情期间因方案修订导致人群变化所引发的统计问题 |
| Wiens 与 Lipkovich（2020） | 非劣效试验、二元主要变量下，多重填补 vs 非应答者填补 vs 观测病例分析 |
| Jin 等（2021） | 改进的参照基准填补 + 转折点分析 |
| Kahan 等（2020） | COVID 住院患者试验中关键变量的估计目标定义 |

Guo 等（2020）那条对应本章 23.2 的「人群漂移」问题——方案修订会改变入选标准，于是入组人群的构成在试验中途变了。这不是缺失数据，是**人群要素在试验进行中被悄悄改写**。第 23.6 节会给补救办法；这里先用一个算式说明后果。

设目标人群中重症占 $w$，重症的治疗效应为 $\tau_1$，轻症为 $\tau_0$。目标效应是

$$
\theta=w\tau_1+(1-w)\tau_0 .
$$

疫情使轻症入组减少比例 $r$，则实际入组中重症占比变为

$$
w'=\frac{w}{w+(1-r)(1-w)},
$$

试验估计的是 $\theta'=w'\tau_1+(1-w')\tau_0$，偏倚为 $(w'-w)(\tau_1-\tau_0)$。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 23-C　人群漂移：入组构成一变，人群要素就换了</p>
    <p class="viz-sub">教学构造：目标人群中重症占 $w=40\%$，重症效应 $\tau_1=0.50$、轻症效应 $\tau_0=0.20$，目标效应 $0.32$。疫情使轻症入组减少比例 $r$。曲线为解析式，非模拟；与 <code>code/chapter-23.R</code> 第 4 节一致。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls" style="flex-wrap:wrap">
      <div class="ctl"><label for="pd-w">目标人群中重症占比 w <output id="pd-w-out">40%</output></label><input type="range" id="pd-w" min="10" max="80" step="5" value="40"></div>
      <div class="ctl"><label for="pd-d">两亚型效应差 τ₁ − τ₀ <output id="pd-d-out">0.30</output></label><input type="range" id="pd-d" min="0" max="60" step="5" value="30"></div>
      <div class="ctl"><label for="pd-r">轻症入组减少比例 r <output id="pd-r-out">50%</output></label><input type="range" id="pd-r" min="0" max="90" step="5" value="50"></div>
    </div>
    <div class="viz-controls" style="margin-top:6px">
      <button class="btn on" id="pd-p1">默认</button>
      <button class="btn" id="pd-p2">无漂移</button>
      <button class="btn" id="pd-p3">轻症几乎不入组</button>
      <button class="btn" id="pd-p4">两亚型效应相同</button>
    </div>
    <div id="pd-f1"></div>
    <div class="viz-readout" id="pd-out"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>试验估计值</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>目标效应 θ</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>偏倚</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var wIn = document.getElementById("pd-w"), dIn = document.getElementById("pd-d"), rIn = document.getElementById("pd-r");
    var host = document.getElementById("pd-f1"), out = document.getElementById("pd-out");
    if (!wIn || !dIn || !rIn || !host || !out) return;
    var Est = window.Est;
    if (!Est || !Est.Chart) return;

    var TAU0 = 0.20;
    function f3(v) { return (Math.round(v * 1000) / 1000).toFixed(3); }
    function sgn(v) { return (v >= 0 ? "+" : "") + (Math.round(v * 1000) / 1000).toFixed(3); }

    function draw() {
      var w = +wIn.value / 100, d = +dIn.value / 100, r = +rIn.value / 100;
      document.getElementById("pd-w-out").textContent = Math.round(w * 100) + "%";
      document.getElementById("pd-d-out").textContent = d.toFixed(2);
      document.getElementById("pd-r-out").textContent = Math.round(r * 100) + "%";

      var tau1 = TAU0 + d;
      var theta = w * tau1 + (1 - w) * TAU0;
      var wp = w / (w + (1 - r) * (1 - w));
      var est = wp * tau1 + (1 - wp) * TAU0;
      var bias = est - theta;

      var pts = [], i, x, wpx, ex;
      for (i = 0; i <= 90; i++) {
        x = 0.9 * i / 90;
        wpx = w / (w + (1 - x) * (1 - w));
        ex = wpx * tau1 + (1 - wpx) * TAU0;
        pts.push([x, ex]);
      }

      var c = new Est.Chart(host, {
        height: 260, margin: { top: 16, right: 20, bottom: 46, left: 62 },
        xDomain: [0, 0.9], yDomain: [0, 1], xTicks: 6, yTicks: 5,
        xLabel: "轻症入组减少比例 r", yLabel: "效应估计",
        xFormat: function (v) { return Math.round(v * 100) + "%"; },
        yFormat: function (v) { return v.toFixed(1); }
      });
      c.setScales([0, 0.9], [0, 1]).axes();
      c.hline(theta, { color: "var(--ink-3)", dash: "5 4" });
      c.line(pts, { color: "var(--series-1)", width: 2.6 });
      c.dots([[r, est]], { color: "var(--series-1)", r: 5.5 });
      c.vline(r, { color: "var(--series-2)", dash: "3 3" });
      if (Math.abs(bias) > 0.004) {
        c.path("M " + c.x(r) + " " + c.y(est) + " L " + c.x(r) + " " + c.y(theta),
               { color: "var(--series-3)", width: 3 });
      }
      c.label(r + 0.03, Math.max(est, theta) + 0.06, "偏倚 " + sgn(bias), { color: "var(--series-3)" });

      var msg = "目标效应 θ = " + f3(theta) + "（重症 " + Math.round(w * 100) + "% × " + tau1.toFixed(2) +
        " + 轻症 " + Math.round((1 - w) * 100) + "% × " + TAU0.toFixed(2) + "）。" +
        " 轻症减少 " + Math.round(r * 100) + "% 后，入组中重症占 <b>" + (Math.round(wp * 1000) / 10).toFixed(1) + "%</b>，" +
        "试验估计 " + f3(est) + "，偏倚 <b>" + sgn(bias) + "</b>。";
      if (Math.abs(d) < 1e-9) msg += " 两亚型效应相同，构成怎么变都不偏——漂移只在亚型效应不同时才有害。";
      else if (r === 0) msg += " 无漂移时不偏。";
      out.innerHTML = msg;
    }

    function apply(idx, w, d, r) {
      wIn.value = String(Math.round(w * 100));
      dIn.value = String(Math.round(d * 100));
      rIn.value = String(Math.round(r * 100));
      var ids = ["pd-p1", "pd-p2", "pd-p3", "pd-p4"];
      for (var j = 0; j < ids.length; j++) document.getElementById(ids[j]).classList.remove("on");
      if (idx >= 0) document.getElementById(ids[idx]).classList.add("on");
      draw();
    }
    wIn.addEventListener("input", draw);
    dIn.addEventListener("input", draw);
    rIn.addEventListener("input", draw);
    document.getElementById("pd-p1").addEventListener("click", function () { apply(0, 0.40, 0.30, 0.50); });
    document.getElementById("pd-p2").addEventListener("click", function () { apply(1, 0.40, 0.30, 0.00); });
    document.getElementById("pd-p3").addEventListener("click", function () { apply(2, 0.40, 0.30, 0.90); });
    document.getElementById("pd-p4").addEventListener("click", function () { apply(3, 0.40, 0.00, 0.50); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

读数（$w=0.40$、$\tau_1=0.50$、$\tau_0=0.20$，目标效应 0.320，与 `code/chapter-23.R` 第 4 节一致）：

| 轻症入组减少 $r$ | 入组重症占比 | 试验估计 | 偏倚 |
|---|---|---|---|
| 0 | 40.0% | 0.320 | 0.000 |
| 20% | 45.5% | 0.336 | +0.016 |
| 40% | 52.6% | 0.358 | +0.038 |
| 50% | 57.1% | 0.371 | +0.051 |
| 60% | 62.5% | 0.388 | +0.068 |
| 80% | 76.9% | 0.431 | +0.111 |

这张图的重点不是数值大小，而是**偏倚的方向与条件**：

- 偏倚 $=(w'-w)(\tau_1-\tau_0)$，**只在亚型效应不同时存在**。若两亚型效应相同，构成怎么变都不偏。
- 方向取决于「哪一类人少入了」与「哪一类人效应更大」。本例轻症少入、重症效应大，所以偏倚为正。
- 它**不是缺失数据问题**。没有一个人的结局缺失，只是**入组的人换了**。用任何缺失数据方法都修不好——只能改人群定义，或改分析（按目标人群的构成加权）。

### 23.4.4 Vansteelandt 的条件：标准分析保护的是哪个零假设

原书（印刷页 469）引了 Vansteelandt（2023）的评论，有两条主张：

1. 只要有可能，随机化试验的分析在检验「无治疗」的零假设时，都应在事先设定的显著性水平上保护 I 类错误率。
2. 如果伴发事件在**两臂的发生率相同**，那么以治疗策略估计目标为靶向的标准分析（即忽略伴发事件的分析）就能保护「无治疗效应」的零假设。

第二条需要读得很仔细，因为它太容易被误读成「伴发事件两臂相同，所以随便分析都行」。**不是。** 它说的是：标准分析保护的那个零假设，恰好是「治疗策略估计目标为零」。如果两臂伴发事件率相同，那么治疗策略估计目标与「直接效应」同为零或同不为零，于是保护前者就等于保护后者。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 23-D　伴发事件率相等时，标准分析守住的是「治疗策略问题」的零</p>
    <p class="viz-sub">教学构造：$Y=\delta\cdot\text{ICE}+\varepsilon$，$\delta=0.5$，直接效应 $\tau=0$，$n=2000$，每种设定 3000 次重复。蓝线是两臂伴发事件率之差 $\Delta p$；三条曲线是三种分析的拒绝率。数值与 <code>code/chapter-23.R</code> 第 3 节一致。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls" style="flex-wrap:wrap">
      <div class="ctl"><label for="vs-dp">两臂伴发事件率之差 Δp <output id="vs-dp-out">0.00</output></label><input type="range" id="vs-dp" min="0" max="20" step="1" value="0"></div>
    </div>
    <div class="viz-controls" style="margin-top:6px">
      <button class="btn on" id="vs-p1">两臂相同</button>
      <button class="btn" id="vs-p2">差 5 个百分点</button>
      <button class="btn" id="vs-p3">差 10 个百分点</button>
      <button class="btn" id="vs-p4">差 20 个百分点</button>
    </div>
    <div id="vs-f1"></div>
    <div class="viz-readout" id="vs-out"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>治疗策略（未调整）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>正确填补</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>完成者分析</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var dpIn = document.getElementById("vs-dp");
    var host = document.getElementById("vs-f1"), out = document.getElementById("vs-out");
    if (!dpIn || !host || !out) return;
    var Est = window.Est;
    if (!Est || !Est.Chart) return;

    // 与 R 第 3 节同一组数（B=3000, n=2000, delta=0.5, p0=0.30）
    var TABLE = [
      { dp: 0.00, tp: 0.0480, imp: 0.0477, cc: 0.0490 },
      { dp: 0.05, tp: 0.0857, imp: 0.0477, cc: 0.0487 },
      { dp: 0.10, tp: 0.1907, imp: 0.0477, cc: 0.0513 },
      { dp: 0.20, tp: 0.5857, imp: 0.0477, cc: 0.0423 }
    ];
    function f3(v) { return (Math.round(v * 1000) / 1000).toFixed(3); }
    function interp(key, dp) {
      var i, a, b, w;
      for (i = 0; i < TABLE.length - 1; i++) {
        a = TABLE[i]; b = TABLE[i + 1];
        if (dp >= a.dp && dp <= b.dp) {
          w = (dp - a.dp) / (b.dp - a.dp);
          return a[key] + w * (b[key] - a[key]);
        }
      }
      return TABLE[TABLE.length - 1][key];
    }

    function draw() {
      var dp = +dpIn.value / 100;
      document.getElementById("vs-dp-out").textContent = dp.toFixed(2);

      var c = new Est.Chart(host, {
        height: 260, margin: { top: 16, right: 20, bottom: 46, left: 62 },
        xDomain: [0, 0.20], yDomain: [0, 0.62], xTicks: 5, yTicks: 4,
        xLabel: "两臂伴发事件率之差 Δp（治疗组更低）", yLabel: "拒绝率",
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      c.setScales([0, 0.20], [0, 0.62]).axes();
      c.hline(0.05, { color: "var(--ink-3)", dash: "5 4" });
      var sTP = [], sIMP = [], sCC = [], i, x;
      for (i = 0; i <= 40; i++) {
        x = 0.20 * i / 40;
        sTP.push([x, interp("tp", x)]);
        sIMP.push([x, interp("imp", x)]);
        sCC.push([x, interp("cc", x)]);
      }
      c.line(sCC, { color: "var(--series-3)", width: 2, dash: "4 3" });
      c.line(sIMP, { color: "var(--series-2)", width: 2.4 });
      c.line(sTP, { color: "var(--series-1)", width: 2.8 });
      c.vline(dp, { color: "var(--series-2)", dash: "2 4" });
      var tp = interp("tp", dp), im = interp("imp", dp), cc = interp("cc", dp);
      c.dots([[dp, tp]], { color: "var(--series-1)", r: 5 });
      c.dots([[dp, im]], { color: "var(--series-2)", r: 5 });
      c.dots([[dp, cc]], { color: "var(--series-3)", r: 5 });

      var msg = "Δp = " + dp.toFixed(2) + "：治疗策略拒绝率 <b>" + f3(tp) + "</b>，正确填补 <b>" + f3(im) +
        "</b>，完成者 <b>" + f3(cc) + "</b>（名义 5%）。";
      if (dp < 0.005) {
        msg += " 两臂伴发事件率相同——Vansteelandt 的条件成立，标准分析守住 5%。";
      } else {
        msg += " 两臂不再相同：治疗策略估计目标本身已经不为零，拒绝率上升<b>不是</b> I 类错误膨胀，" +
          "而是「治疗策略问题」的正确答案不为零。正确填补始终守住 5%。";
      }
      out.innerHTML = msg;
    }

    function apply(idx, dp) {
      dpIn.value = String(Math.round(dp * 100));
      var ids = ["vs-p1", "vs-p2", "vs-p3", "vs-p4"];
      for (var j = 0; j < ids.length; j++) document.getElementById(ids[j]).classList.remove("on");
      if (idx >= 0) document.getElementById(ids[idx]).classList.add("on");
      draw();
    }
    dpIn.addEventListener("input", draw);
    document.getElementById("vs-p1").addEventListener("click", function () { apply(0, 0.00); });
    document.getElementById("vs-p2").addEventListener("click", function () { apply(1, 0.05); });
    document.getElementById("vs-p3").addEventListener("click", function () { apply(2, 0.10); });
    document.getElementById("vs-p4").addEventListener("click", function () { apply(3, 0.20); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

读数（与 `code/chapter-23.R` 第 3 节一致）：

| 两臂伴发事件率之差 | 治疗策略 | 正确填补 | 完成者 |
|---|---|---|---|
| 0.00 | 0.0480 | 0.0477 | 0.0490 |
| 0.05 | 0.0857 | 0.0477 | 0.0487 |
| 0.10 | 0.1907 | 0.0477 | 0.0513 |
| 0.20 | 0.5857 | 0.0477 | 0.0423 |

这张图要纠正一个非常常见的误读。看到治疗策略那行从 5% 涨到 59%，第一反应是「I 类错误爆炸了」。但**这里的零假设不是「直接效应为零」，而是「治疗策略估计目标为零」**。由于治疗组伴发事件更少，而伴发事件本身拉低结局，治疗策略估计目标 $=\delta\Delta p$ 本身就不为零——所以拒绝率上升是**正确地拒绝了一个错误的零假设**。

真正该问的是：**你想检验哪个零假设？** 如果你想检验「治疗本身有没有直接效应」，那就得用能估计出直接效应的分析（正确填补，或用假设策略的估计量），而不是治疗策略分析。Vansteelandt 的主张是：**在报告里写清楚你保护的是哪个零**，而不是笼统地说「保护了 I 类错误」。

> **教学补充：完成者分析那一行为什么守在 5% 附近**　因为本例中 $Y$ 不含与伴发事件相关的预后因子（$Y=\delta\cdot\text{ICE}+\varepsilon$），剔除 ICE = 1 的人不改变剩余者的分布。所以完成者分析守住的**也是一个真实为零的对比**——只是那个对比既不是治疗策略问题，也不是直接效应问题，而是「从不发生伴发事件的人里的效应」。三行数字的差别，本质是**三个不同的问题**，不是三种「保守程度」。这一点在 `code/chapter-23.R` 第 3 节的注释里也写了。

---


## 23.5 特定疾病领域

原书（印刷页 470）说，某些疾病领域在疫情下会有特殊的估计目标考量，下面「示例性地」回顾卒中、肿瘤、CNS 三个领域，且这些考量**超出了第二部分已经呈现的内容**。这句话的潜台词是：第二部分按变量类型讲（连续、二元、复发、TTE），这一节按**疾病领域的临床逻辑**讲，两者是交叉的。

### 23.5.1 卒中临床试验

Yassi 等（2021）的核心论点是：疫情期间卒中试验需要**周密规划**，而估计目标框架能帮助保证规划、实施与解读都不走样。原书（印刷页 470）转述了三层影响：

**第一层，人群。** 许多辖区里医院被 COVID 患者挤满，卒中患者不愿或无法寻求急性期救治。结果是**最初随机化的人群与最终的人群不同**——不是随机化之后有人退出，而是**随机化之前入组的人就换了一批**。这比 23.4.3 的人群漂移更隐蔽：漂移是「某类人入组变少」，这里是「某类人根本没到医院」。

**第二层，变量测量。** 除了感染对功能学变量或替代变量的直接影响，疫情期间的限制还可能使某个变量**根本无法采集**——患者既不能到现场，也无法通过远程评估或远程医疗完成。注意这跟「测量值不同」是两件事：前者是**测值不存在**，后者是**测值存在但不可比**。前者靠缺失数据方法，后者靠测量等价性论证。

**第三层，生物学交互。** COVID 感染与卒中之间的生物学交互，可能混淆卒中的自然史或治疗效应的解读。这一层最难，因为它不是数据问题，是**疾病机制问题**：如果感染改变了卒中的病程，那么「感染者的卒中结局」与「未感染者的卒中结局」本来就不可直接比较。

Yassi 等的建议是把缓解策略归为两类因素（印刷页 470）：一类与**疑似或确诊的 COVID 感染**有关，一类与**疫情的后勤影响**有关。这个二分与本章 23.3 的「健康状态 vs 操作性」是同一个切法，只是换了个名字。他们还给了一个假设性试验示例，说明如何用框架在受影响的卒中试验里提供**统计应急预案**。

原书在这一节末尾写了一句可以当整章座右铭的话（印刷页 470）：

> 同一个伴发事件可以用不同策略来处理，而针对某一具体试验选择最恰当的策略，取决于该试验总体的临床与科学目标。

### 23.5.2 肿瘤临床试验

Degtyarev 等（2020）识别出肿瘤试验里由 COVID 引发的**三个关键伴发事件**（印刷页 470–471）：

1. 因 COVID-19 感染导致的死亡；
2. 因 COVID-19 感染导致的治疗中止；
3. 因**与 COVID-19 感染无关**的原因导致的治疗中止。

第三个值得注意：它不是「疫情相关事件」，但它被列进来了，因为疫情期间它的**发生率与构成**会变（比如因医院资源紧张而中止）。这说明伴发事件的清单不是「疫情相关事件清单」，而是「**在疫情下行为发生变化的事件清单**」。

原书接着讲论证逻辑（印刷页 471）：无疫情世界中的试验目标依然值得关注，因为疫情前启动的试验，设计初衷就是为没有疫情的世界里的临床实践提供依据。所以 Degtyarev 等主张**假设策略**，以与试验最初的目标一致。但他们也留了口子：**如果伴发事件发生频率较低，用治疗策略处理也能对原目标给出近似回答。**

这个「频率低时可以近似」的说法值得单独拎出来。它其实是一条**近似论证**：当 $p\to 0$ 时，治疗策略估计目标 $\tau+p\,d$ 趋近于 $\tau$。它成立的前提是 $p$ 确实小、且 $d$ 有界。当疫情把 $p$ 推到 20%–30% 时，这条近似就不成立了。

分析层面（印刷页 471）：用假设策略估计风险类度量（如风险比）时，若假定**不存在信息性删失**，只需在伴发事件发生时**简单删失**。若不能排除信息性删失（例如患者在治疗中止后、开始新治疗时被删失，而中止可归因于疾病），则宜采用**逆概率删失加权**等方法。

原书还承认了一个未解决的问题：**客观缓解率的假设性估计目标似乎尚无理想方法**，只讨论了若干途径。

#### 竞争风险：为什么「总生存」的 HR 会被疫情拉向 1

肿瘤试验里最容易被忽略的一处，是「因 COVID 死亡」这个伴发事件对**总生存**这个变量的作用。它不是缺失，也不是删失——它是一次**真实发生的死亡**，只是死因不是肿瘤。

设肿瘤死亡风险为 $\lambda_1$（试验组乘 $\text{HR}_1$），COVID 死亡风险为 $\lambda_2$（试验组乘 $\text{HR}_2$）。若两者都是指数、且相互独立，则总生存时间服从风险为两者之和的指数分布，于是

$$
\text{HR}_{\text{OS}}=\frac{\lambda_1\text{HR}_1+\lambda_2\text{HR}_2}{\lambda_1+\lambda_2}
=w\,\text{HR}_1+(1-w)\,\text{HR}_2,\qquad w=\frac{\lambda_1}{\lambda_1+\lambda_2}.
$$

也就是说，**总生存的 HR 是两因 HR 的加权平均，权重是各死因的风险占比**。疫情抬高 $\lambda_2$，$w$ 下降，$\text{HR}_{\text{OS}}$ 就被拉向 $\text{HR}_2$。若 $\text{HR}_2=1$（COVID 死亡与治疗无关），$\text{HR}_{\text{OS}}$ 就被拉向 1——**药物看起来更没用**，而这不是偏倚，是变量变了。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 23-E　COVID 死亡占比越高，总生存的 HR 越靠近 1</p>
    <p class="viz-sub">教学构造：肿瘤死亡风险 $\lambda_1=0.06$、$\text{HR}_1=0.70$；COVID 死亡 $\text{HR}_2=1.00$。实线为解析式 $\text{HR}_{\text{OS}}=w\,\text{HR}_1+(1-w)\,\text{HR}_2$；虚线为「在 COVID 死亡处删失」的假设策略结果。与 <code>code/chapter-23.R</code> 第 5 节一致（该节另用 20 万例 Cox 模拟逐点核对）。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls" style="flex-wrap:wrap">
      <div class="ctl"><label for="cr-l2">COVID 死亡风险 λ₂ <output id="cr-l2-out">0.040</output></label><input type="range" id="cr-l2" min="0" max="200" step="5" value="40"></div>
      <div class="ctl"><label for="cr-h2">COVID 死亡的 HR₂ <output id="cr-h2-out">1.00</output></label><input type="range" id="cr-h2" min="50" max="150" step="5" value="100"></div>
    </div>
    <div class="viz-controls" style="margin-top:6px">
      <button class="btn on" id="cr-p1">默认</button>
      <button class="btn" id="cr-p2">无疫情</button>
      <button class="btn" id="cr-p3">疫情很重</button>
      <button class="btn" id="cr-p4">COVID 死亡对试验组更不利</button>
    </div>
    <div id="cr-f1"></div>
    <div class="viz-readout" id="cr-out"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>总生存 HR（治疗策略）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>在 COVID 死亡处删失（假设策略）</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>HR = 1</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var l2In = document.getElementById("cr-l2"), h2In = document.getElementById("cr-h2");
    var host = document.getElementById("cr-f1"), out = document.getElementById("cr-out");
    if (!l2In || !h2In || !host || !out) return;
    var Est = window.Est;
    if (!Est || !Est.Chart) return;

    var L1 = 0.06, HR1 = 0.70;
    function f3(v) { return (Math.round(v * 1000) / 1000).toFixed(3); }

    function draw() {
      var l2 = +l2In.value / 1000, h2 = +h2In.value / 100;
      document.getElementById("cr-l2-out").textContent = l2.toFixed(3);
      document.getElementById("cr-h2-out").textContent = h2.toFixed(2);

      var w = L1 / (L1 + l2);
      var hr = w * HR1 + (1 - w) * h2;

      var pts = [], i, x, wx, hx;
      for (i = 0; i <= 40; i++) {
        x = 0.20 * i / 40;
        wx = L1 / (L1 + x);
        hx = wx * HR1 + (1 - wx) * h2;
        pts.push([x, hx]);
      }

      var yTop = Math.max(1.02, hr * 1.04, h2 * 1.04);
      var c = new Est.Chart(host, {
        height: 260, margin: { top: 16, right: 20, bottom: 46, left: 62 },
        xDomain: [0, 0.20], yDomain: [0.65, yTop], xTicks: 5, yTicks: 4,
        xLabel: "COVID 死亡风险 λ₂（肿瘤死亡 λ₁ = 0.060）", yLabel: "风险比",
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      c.setScales([0, 0.20], [0.65, yTop]).axes();
      c.hline(1, { color: "var(--ink-3)", dash: "4 4" });
      c.line(pts, { color: "var(--series-1)", width: 2.8 });
      c.line([[0, HR1], [0.20, HR1]], { color: "var(--series-2)", width: 2.2, dash: "5 4" });
      c.dots([[l2, hr]], { color: "var(--series-1)", r: 5.5 });
      c.vline(l2, { color: "var(--series-2)", dash: "2 4" });

      var msg = "λ₂ = " + l2.toFixed(3) + "：COVID 死亡占总死亡的 <b>" + Math.round((1 - w) * 100) + "%</b>，" +
        "总生存 HR = " + f3(hr) + "（解析）。在 COVID 死亡处删失则恒为 " + HR1.toFixed(2) + "。";
      if (l2 === 0) msg += " 无疫情时两者重合。";
      else if (h2 === 1) msg += " 两因 HR 差 " + f3(1 - HR1) + "，权重一变，结论就跟着变——<b>这不是偏倚，是变量换了</b>。";
      else msg += " 注意 HR₂ ≠ 1 时，删失与不删失的差别同时含「变量选择」与「治疗对 COVID 死亡的作用」两部分。";
      out.innerHTML = msg;
    }

    function apply(idx, l2, h2) {
      l2In.value = String(Math.round(l2 * 1000));
      h2In.value = String(Math.round(h2 * 100));
      var ids = ["cr-p1", "cr-p2", "cr-p3", "cr-p4"];
      for (var j = 0; j < ids.length; j++) document.getElementById(ids[j]).classList.remove("on");
      if (idx >= 0) document.getElementById(ids[idx]).classList.add("on");
      draw();
    }
    l2In.addEventListener("input", draw);
    h2In.addEventListener("input", draw);
    document.getElementById("cr-p1").addEventListener("click", function () { apply(0, 0.040, 1.00); });
    document.getElementById("cr-p2").addEventListener("click", function () { apply(1, 0.000, 1.00); });
    document.getElementById("cr-p3").addEventListener("click", function () { apply(2, 0.200, 1.00); });
    document.getElementById("cr-p4").addEventListener("click", function () { apply(3, 0.080, 1.30); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

读数（$\lambda_1=0.06$、$\text{HR}_1=0.70$、$\text{HR}_2=1.00$，与 `code/chapter-23.R` 第 5 节一致）：

| $\lambda_2$ | COVID 死亡占比 | 解析 $\text{HR}_{\text{OS}}$ | 20 万例模拟 |
|---|---|---|---|
| 0.00 | 0% | 0.700 | 0.6992 |
| 0.01 | 14.3% | 0.743 | 0.7433 |
| 0.02 | 25.0% | 0.775 | 0.7762 |
| 0.04 | 40.0% | 0.820 | 0.8209 |
| 0.08 | 57.1% | 0.871 | 0.8721 |
| 0.20 | 76.9% | 0.931 | 0.9292 |

而在 COVID 死亡处删失，Cox HR 恒为 0.700 左右（$\lambda_2=0.01/0.04/0.20$ 分别给出 0.7008/0.6988/0.6981）。**删失掉的是另一个死因，不是信息性删失**，所以删失本身不引入偏倚。

> **教学补充：这里有三件事必须分开**　初学者常把它们混成一团：
>
> 1. **变量变了**：从「总生存」换成「肿瘤特异生存」，估计目标换了，$0.820\to0.700$ 是**换问题**，不是纠偏。
> 2. **删失不是偏倚**：在 COVID 死亡处删失，只要删失与肿瘤死亡独立，Cox 就一致。这一点与「删失总是有偏」的直觉相反。
> 3. **信息性删失才是偏倚**：如果删失与结局相关（比如病情恶化者更容易失访），才需要 IPCW。
>
> 三者的区别在第 22 讲 22.5 讲过一遍，这里换了个疾病场景又出现一次。**同一个机制在不同领域有不同名字，这是读文献时最大的坑之一。**

### 23.5.3 中枢神经系统临床试验

Mészáros 等（2023）做了一件很具体的事：检索 EMA 在 2017–2022 年间发布的**科学建议函**，按伴发事件类别归纳申办方提出、监管方支持的策略，并对选择依据做定性分析。原书（印刷页 471–472）转述了结果：

- 调查不专门针对疫情，但共报告 **5 个试验**，含 **10 个疫情相关伴发事件**。
- 多数情况下，监管方推荐的策略是**假设策略**。
- 但有一个试验把「疫情对漏服的影响」**拆成两个不同的伴发事件**，拆分依据是**漏服的剂量数**；对漏服数较少的那个事件，认可的是**治疗策略**。

原书接着总结了倾向（印刷页 472）：调查结果凸显了一种倾向——认可假设方法来反映「不存在 COVID-19 早期各波次急性影响的世界」中的治疗效应；这种认可**往往还伴随一条建议**：伴发事件必须能够**明确且唯一地归因于疫情**，而不能归因于（例如）患者的健康状况。

#### 为什么按漏服剂量数拆成两个事件会改变估计值

把「漏服」拆成「少量漏服（≤k 剂）」与「大量漏服（>k 剂）」两个伴发事件，并给前者治疗策略、后者假设策略，得到的是一个**以 k 为参数的估计目标族**。

设漏服剂数 $D_a\sim\text{Poisson}(\lambda_a)$，每漏一剂使结局变化 $\delta$。少量漏服用治疗策略（计入 $\delta D$），大量漏服假设掉（不计入）。则

$$
\theta(k)=\tau+\delta\Big[\lambda_1P(D_1\le k-1)-\lambda_0P(D_0\le k-1)\Big].
$$

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 23-F　按漏服剂量数拆事件：阈值 k 一动，估计值不是单调移动</p>
    <p class="viz-sub">教学构造：漏服剂数 $D_a\sim\text{Poisson}(\lambda_a)$，$\lambda_1=1.0$（试验组）、$\lambda_0=2.0$（对照组）；每漏一剂效应 $\delta=0.10$；无漏服时的效应 $\tau=-0.30$。$k$ 为「少量漏服」的上限，$k=\infty$ 即全部用治疗策略。与 <code>code/chapter-23.R</code> 第 7 节一致。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls" style="flex-wrap:wrap">
      <div class="ctl"><label for="md-k">阈值 k（≤k 剂用治疗策略） <output id="md-k-out">2</output></label><input type="range" id="md-k" min="0" max="7" step="1" value="2"></div>
      <div class="ctl"><label for="md-d">每漏一剂的效应 δ <output id="md-d-out">0.10</output></label><input type="range" id="md-d" min="0" max="30" step="1" value="10"></div>
    </div>
    <div class="viz-controls" style="margin-top:6px">
      <button class="btn on" id="md-p1">k = 2</button>
      <button class="btn" id="md-p2">全部假设（k = 0）</button>
      <button class="btn" id="md-p3">全部治疗（k → ∞）</button>
      <button class="btn" id="md-p4">漏服无影响（δ = 0）</button>
    </div>
    <div id="md-f1"></div>
    <div class="viz-readout" id="md-out"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>θ(k)</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>θ(0) 全部假设</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>θ(∞) 全部治疗</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var kIn = document.getElementById("md-k"), dIn = document.getElementById("md-d");
    var host = document.getElementById("md-f1"), out = document.getElementById("md-out");
    if (!kIn || !dIn || !host || !out) return;
    var Est = window.Est;
    if (!Est || !Est.Chart) return;

    var TAU = -0.30, L1 = 1.0, L0 = 2.0;
    function ppois(k, lam) {          // P(D <= k)
      if (k < 0) return 0;
      var s = 0, p = Math.exp(-lam), t = p, i;
      s = p;
      for (i = 1; i <= k; i++) { t = t * lam / i; s += t; }
      return s;
    }
    function theta(k, d) {
      return TAU + d * (L1 * ppois(k - 1, L1) - L0 * ppois(k - 1, L0));
    }
    function f3(v) { return (Math.round(v * 1000) / 1000).toFixed(3); }

    function draw() {
      var k = +kIn.value, d = +dIn.value / 100;
      document.getElementById("md-k-out").textContent = String(k);
      document.getElementById("md-d-out").textContent = d.toFixed(2);

      var t0 = theta(0, d), tInf = TAU + d * (L1 - L0), tNow = theta(k, d);

      var pts = [], i;
      for (i = 0; i <= 60; i++) pts.push([i / 10, theta(i / 10, d)]);

      var c = new Est.Chart(host, {
        height: 260, margin: { top: 16, right: 20, bottom: 46, left: 62 },
        xDomain: [0, 6], yDomain: [-0.44, -0.26], xTicks: 7, yTicks: 5,
        xLabel: "阈值 k（≤k 剂用治疗策略，>k 剂用假设策略）", yLabel: "θ(k)",
        xFormat: function (v) { return String(Math.round(v)); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      c.setScales([0, 6], [-0.44, -0.26]).axes();
      c.hline(t0, { color: "var(--ink-3)", dash: "5 4" });
      c.hline(tInf, { color: "var(--series-2)", dash: "5 4" });
      c.line(pts, { color: "var(--series-1)", width: 2.8 });
      c.dots([[k, tNow]], { color: "var(--series-1)", r: 5.5 });
      c.vline(k, { color: "var(--series-2)", dash: "2 4" });

      var msg = "k = " + k + "：" + "θ(k) = <b>" + f3(tNow) + "</b>。" +
        " 全部假设 θ(0) = " + f3(t0) + "，全部治疗 θ(∞) = " + f3(tInf) + "。";
      if (Math.abs(d) < 1e-9) msg += " δ = 0 时三者重合——漏服不影响结局时，怎么拆都不改变估计。";
      else if (tNow > t0 + 1e-9) msg += " <b>注意 θ(k) 先往上走</b>：小阈值下试验组被计入的漏服更多，估计反而靠近零。";
      else msg += " 越过 k = 1 之后一路向下，最终停在全部治疗策略上。";
      out.innerHTML = msg;
    }

    function apply(idx, k, d) {
      kIn.value = String(k);
      dIn.value = String(Math.round(d * 100));
      var ids = ["md-p1", "md-p2", "md-p3", "md-p4"];
      for (var j = 0; j < ids.length; j++) document.getElementById(ids[j]).classList.remove("on");
      if (idx >= 0) document.getElementById(ids[idx]).classList.add("on");
      draw();
    }
    kIn.addEventListener("input", draw);
    dIn.addEventListener("input", draw);
    document.getElementById("md-p1").addEventListener("click", function () { apply(0, 2, 0.10); });
    document.getElementById("md-p2").addEventListener("click", function () { apply(1, 0, 0.10); });
    document.getElementById("md-p3").addEventListener("click", function () { apply(2, 7, 0.10); });
    document.getElementById("md-p4").addEventListener("click", function () { apply(3, 2, 0.00); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

读数（$\lambda_1=1.0$、$\lambda_0=2.0$、$\delta=0.10$、$\tau=-0.30$，与 `code/chapter-23.R` 第 7 节一致）：

| $k$ | $\theta(k)$ |
|---|---|
| 0（全部假设） | −0.3000 |
| 1 | −0.2903 |
| 2 | −0.3076 |
| 3 | −0.3434 |
| 4 | −0.3733 |
| 5 | −0.3898 |
| 6 | −0.3967 |
| ∞（全部治疗） | −0.4000 |

这张图要打掉一个直觉：**「阈值越松，估计越接近全部治疗策略」是对的，但中间不是单调的。** $k=1$ 时估计值反而比 $k=0$ 更靠近零（−0.290 vs −0.300）。原因是试验组漏服少（$\lambda_1=1.0$），$k=1$ 时被计入的主要是**试验组**那部分人，而对照组几乎全在 $k>1$ 里被假设掉——于是「计入的损害」偏向试验组，估计被推高。等 $k$ 再大，对照组的长尾（$\lambda_0=2.0$）开始进来，估计才越过起点一路向下。

> **教学补充：这说明「拆事件」不是技术细节，是改问题**　把一个伴发事件拆成两个，等于在同一份数据上定义了**一族估计目标**，参数就是阈值 $k$。$k$ 选在哪里，不是一个统计决定，是一个临床决定：几剂漏服算「偶发」、几剂算「实质性偏离」？监管方在 Mészáros 等的调查里接受「少量漏服用治疗策略、大量漏服用假设策略」，隐含的判断是：少量漏服属于正常用药波动，大量漏服属于方案失效。这个判断可以讨论，但**必须写进方案**，因为它在数据揭盲之前就该定下来。

---

## 23.6 对未来临床试验中断的启示

### 23.6.1 中断的来源不止疫情

原书（印刷页 472）把中断来源分了三类：

| 类别 | 例子 | 首先冲击什么 |
|---|---|---|
| 外部因素 | 自然灾害、大流行、政治冲突（如乌克兰战争）、监管变化 | 全部要素，且常伴人群漂移 |
| 研究中心相关问题 | 中心关闭、人员无法到位、资源受限 | 变量（测值缺失）、人群（入组停滞） |
| 供应链中断 | 试验用药品、研究材料、实验室耗材的延迟或中断 | 治疗条件（实际治疗变了） |

然后原书说了一句很实务的话：许多申办方已经建立了**标准化的试验运行状态指标**——漏访率、中止治疗与退出研究率、方案偏离率、不良事件率——用来做一致的风险监测与评估。这类指标有助于识别**未来哪些试验受中断影响更严重**。

> **教学补充：这些指标是「预警」，不是「判据」**　漏访率突然上升，说明有事情发生了，值得去查；但它本身不告诉你偏倚有多大。理由与 23.4.2 相同：比例不携带机制信息。指标的作用是**触发调查**，不是**替代调查**。

### 23.6.2 Van Lancker 等的四条前瞻建议

原书（印刷页 472–473）沿用 Van Lancker 等（2023）的建议，从四个要素给出对未来试验的启示。这四条可以看成「把应急预案写进方案」的具体清单。

**（a）试验人群。** 纳入/排除标准应当写明**疫情状态及其他风险因素**；入选资格标准应把任何限制性条件交代清楚，而这些限制可能取决于目标疾病（例如疫情期间对 COVID 感染患者所设的限制）。可考虑的患者因素包括：试验所在的地理区域、受试人群的种族多样性、基础疾病状况、试验时长。

这条针对的是 23.4.3 的人群漂移：**如果入选标准里没有写「疫情期间是否排除感染者」，那么疫情期间入组的人与疫情前入组的人就不是同一个定义下的人群**，而这一点在分析阶段无法补救。

**（b）主要变量。** 新试验的主要变量应当反映临床实践、能衡量临床获益。中断可能因中心关闭、人员不到位、资源受限而影响主要变量测量的可靠性；此时可能需要能可靠衡量临床获益的**替代变量**，例如取**地标时间点**或**较早时间点**（而非较晚时间点）的估计值。依据当地法规与运营能力，电话、虚拟联系（远程会诊）、或由中心人员/院外医疗专业人员**上门访视**，可以在某些评估中替代现场访视；这一安排持续到患者可以安全返回中心为止。

这条里「较早时间点」值得注意：把主要变量从 12 个月改到 6 个月，**不是同一个变量的不同测量，而是换了一个变量**。它改变了估计目标，需要重新论证，不能当作「测量上的妥协」。

**（c）治疗条件。** 考虑到患者可能受突发公共卫生事件影响并需要用药，**清楚界定所关注的治疗范围**至关重要，特别是要说明**任何附加用药是否构成治疗方案不可分割的一部分**。此外，中断可能导致药品供应问题；在中断限制或阻止现场访视的情况下，依据当地法规，可以允许**把研究治疗直接配送至患者家中**——如果研究者认为到中心不切实际或不安全，且认为居家给药最符合患者健康利益。

「附加用药是否算方案的一部分」这一句是治疗条件要素的核心。同一个合并用药，算进去与不算进去，治疗条件就不同，估计目标就不同。这件事**必须在揭盲前定**，否则会被质疑是看了数据再选口径。

**（d）伴发事件。** 新试验可能面临患者暴露于突发公共卫生事件、地缘政治冲突或其他中断所带来的挑战，包括区域性行政出行限制、公共卫生危机对患者健康的影响。因此，**识别相关的伴发事件**（例如与中断有关的限制措施、此类中断期间的合并用药），并**制定管理这些事件的策略**，对于回答当下的科学问题至关重要；同时需要考虑管理中断相关伴发事件**以及其他类型**伴发事件的各种策略。

最后半句容易被漏读：不是只为「中断相关事件」定策略，而是要为**所有**伴发事件定策略，并保证它们之间不冲突。一个试验里同时有「因不良事件停药」（常规事件）与「因封控无法到访」（中断事件），两者的策略要能并存。

---

## 23.7 结束语

原书（印刷页 474–475）的收束有四层。

**第一层，机制。** 疫情相关的操作性挑战（中心关闭、出行限制、供应链中断）与健康相关挑战（感染）都造成了未预见的伴发事件，这些事件**影响与临床问题相关联的测值的存在性或可解释性**。估计目标框架为讨论这些中断、并把它们放回试验目标与设计要素的背景中，提供了严谨的基础。

**第二层，策略的方向性。** 对操作性挑战相关的伴发事件用假设策略，多位作者认为合理可行——但**假设情形必须被充分描述**（23.3 节）。对健康状态相关的伴发事件，假设策略的相关性与可接受性就不那么明确，例如心血管结局试验里由 COVID 导致的死亡，而死亡本身就是感兴趣的结局。

**第三层，可估计性的硬约束。** 必须在合理且可信的假定下估计出所关注的结局；若做不到（对疾病或药物认识有限，难以填补或预测缺失/假想数据），就应改选其他估计目标。原书还补了一句：由于疫情影响不断变化、各方认识也在深化，**临床试验问题的相关性本身可能已经改变**。

**第四层，决策机制。** 合适的估计目标（以及经各方商定的分析方法）最终要靠所有干系人——申办方、监管机构等——**开展跨职能讨论**来确定。

最后一段（印刷页 475）把视角推到安全性：本章聚焦有效性相关问题，但正如 Buchanan 等（2023）所倡导的，框架也提升了处理**随机化后事件混杂效应**的能力——疫情引发的这类事件可能使人们对药物安全性特征的认识发生偏移。Nilsson 等（2020）给了疫情期间安全性分析与报告的调整指导，并指出可以借助框架更新安全性计划（第 21 章 21.3）。Wang 等（2023）讨论了用**安全性估计目标**应对疫情相关伴发事件：COVID 感染会增加发热、咳嗽等不良事件的发生，给准确的人群层面汇总带来挑战；在框架下可以用**治疗期间估计目标**，把发生在感染之前与之后的不良事件分开，从而准确界定治疗中出现的不良事件与 COVID 相关不良事件。

> **教学补充：为什么安全性问题在这一章收尾时出现**　因为安全性结局有一个有效性结局没有的麻烦：**它的「伴发事件」常常就是结局本身**。发热既可能是药物不良反应，也可能是 COVID 症状。用治疗期间策略把感染前后切开，本质上是承认「感染后的发热不算药物的账」——这是一个估计目标决定，不是一个统计调整。第 21 讲 21.3 讲过同一件事的三种版本（治疗期间 vs 在研 vs 治疗中），这里只是多了一个疫情背景。

---

## 跨节对照

| 主题 | 本讲的处理 | 相关讲次 |
|---|---|---|
| 五种伴发事件策略 | 中断不发明新策略；只让已有策略的选择变难 | 第 2 讲 2.5 |
| 假设策略的「假设情形」 | 三个估计目标的差别全在假设情形与人群 | 第 2 讲 2.5 |
| 治疗策略 = 默认值 | 「不调整」等于对所有未预见事件用治疗策略 | 第 2 讲 2.5 |
| 缺失数据机制 | 比例不携带信息，机制才携带 | 第 15 讲 15.2 |
| 参照基准填补 | Jin 等（2021）的改进版 + 转折点分析 | 第 15 讲 |
| 竞争风险 | 总生存 HR 是两因 HR 的加权平均 | 第 18 讲 |
| 边际 HR 不是常数 | 观察窗一变，边际 HR 就变 | 第 20 讲 20.2 |
| 逆概率删失加权 | 时变权重 1/G(t)，不是固定权重 1/G(T) | 第 22 讲 22.5 |
| 安全性估计目标 | 治疗期间策略把感染前后切开 | 第 21 讲 21.3 |
| 去中心化 | 远程评估是变量要素问题，不是伴发事件问题 | 第 22 讲 22.6 |
| 主要层策略 | 本章未用；「从不发生伴发事件的人」是它的近亲 | 第 19 讲 |
| 目标试验框架 | 估计目标 2 的人群定义相当于换了一个目标试验 | 第 21 讲 21.4 |
| 检测敏感性 | 非劣效试验在疫情下还要额外担心对照反应漂移 | 第 22 讲 22.2 |

---

## 本章可核实的问题

| 位置 | 问题 | 本讲的处理 |
|---|---|---|
| 译本元信息 | 译稿标「原书第 461–474 页」，但 461 是 PDF 物理页；按章首 folio 核对，印刷页为 463–478（偏移 −2） | 全讲按印刷页 463–478 引用，逐节用 PDF folio 核对过 |
| 印刷页 466 | 六项「关键要素」中第 4、6 项在 PDF 里没有项目符号（bullet），译本也同样缺失 | 本讲按内容补齐为六项，并注明这是排版问题而非内容缺失 |
| 印刷页 467–468 | 三个估计目标中，估计目标 1 与 2 的「操作性事件假设、健康事件治疗策略」是同一策略组合，差别只在人群；但原文先说「三个假设策略」，易被读成三种策略 | 本讲用五要素表与 2×2 交叉表说明：只有**两个**策略组合 + **三个人群** |
| 印刷页 468 | 「第二个估计目标对未来试验的设计似乎是相关的」——未说明对**已完成**的试验是否可用 | 本讲补注：已完成试验若后段入组很少，该人群缺少直接数据（教学补充，非原书观点） |
| 印刷页 470 | 卒中一节说「COVID 感染与卒中之间的生物学交互作用可能混淆自然史」，未说明这在框架里算哪一格 | 本讲归为「变量与伴发事件的交互」，并指出它不是数据问题而是机制问题 |
| 印刷页 471 | Degtyarev 等称「伴发事件频率低时治疗策略可近似原目标」，未给「低」的量化标准 | 本讲给出近似条件 $\tau+p\,d\approx\tau$ 当 $p\to0$，并用第 22 讲的 $p$ 量级说明 20%–30% 时近似失效 |
| 印刷页 471 | 客观缓解率的假设性估计目标「似乎尚无理想方法」，未展开 | 本讲如实标注为原书承认的未解决问题，不代拟方法 |
| 印刷页 472 | Mészáros 等的调查说「多数情况下推荐假设策略」，但 5 个试验 10 个事件中具体几个用假设策略未给 | 本讲只复述「多数」与「一个试验拆成两个事件」两个可核实的事实 |
| 全章 | 译本 37 处「伴随事件」、0 处「伴发事件」 | 本教程统一用「伴发事件」 |
| 全章 | 本章无任何表格、无任何插图（PDF 印刷页 463–476 无图像、无 Table/Fig 字样） | 本讲六张图全部标注为教学构造 |
| 参考文献 | ICH（2019）条目拼作「Hamonisation」（应为 Harmonisation） | 本讲引用时按正确拼写，并在术语表注明 |

---

## 练习

<div class="exercise">
<div class="ex-num">练习 23.1　中断、偏离、伴发事件</div>
<p>某试验因中心关停，有 40 名患者在 3 个月内无法到中心做 12 个月随访。方案规定「访视窗口 ±14 天」。</p>
<p>（1）「中心关停」本身是伴发事件吗？</p>
<p>（2）「12 个月随访缺失」是伴发事件吗？它属于五要素里的哪一格？</p>
<p>（3）如果这些患者改用了电话随访并拿到了问卷分数，情况有什么不同？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>（1）</strong> 不是。中心关停是**外部事件**，是原因，不是估计目标里的任何一格。它会产生伴发事件，但它本身不进模型。</p>
<p><strong>（2）</strong> 严格说，「随访缺失」不是一个伴发事件，而是**变量要素的测值不存在**。伴发事件的定义是「发生在治疗开始之后、影响结局测值存在性或可解释性的事件」——「无法到中心」可以算伴发事件（操作性），「测值不存在」是它的后果，落在变量格。这个区分重要，因为两者的补救手段不同：前者靠选策略，后者靠缺失数据方法。</p>
<p><strong>（3）</strong> 情况从「测值不存在」变成「测值存在但测量方式不同」。这时问题落在**变量的测量等价性**上，而不是缺失数据上。电话问卷与现场问卷是否可互换，需要测量学论证（第 22 讲 22.6 的「切合用途」），不能靠选伴发事件策略解决。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 23.2　「不调整」等于选了什么</div>
<p>某申办方在疫情后声明：「我们没有修改原估计目标，仍按原方案分析。」</p>
<p>（1）这句话在策略层面等价于什么？</p>
<p>（2）如果疫情期间出现了大量「因封控无法到访」的事件，这个默认选择是否合适？为什么？</p>
<p>（3）申办方要证明「不调整」是合理的，需要额外提供什么？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>（1）</strong> 等价于**对所有未预见的伴发事件一律采用治疗策略**。因为不写策略时的默认分析行为是「不管中途发生什么，都按随机分组比较最终观测到的结局」——这正是治疗策略的定义。</p>
<p><strong>（2）</strong> 多半不合适。封控导致无法到访是**操作性**伴发事件，原书与多位作者认为这类事件用假设策略表述临床问题更合理。用治疗策略意味着「把封控造成的随访缺失也算作治疗方案在真实世界里的表现」，这会把运营问题混进疗效估计。</p>
<p><strong>（3）</strong> 需要证明：治疗策略所对应的临床问题确实是想要的（即「在会发生封控的医疗系统里提供这个治疗，效果如何」是有意义的问题）；并且要说明事件后的数据仍然可解释（比如停药后换用其他治疗，结局还能不能归因于原治疗）。仅仅声明「没改」不构成论证。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 23.3　三个估计目标差在哪一格</div>
<p>Van Lancker 等（2023）的三个估计目标中，估计目标 1 与估计目标 2 的策略组合相同，估计目标 3 不同。</p>
<p>（1）估计目标 1 与 2 差在哪一格？</p>
<p>（2）估计目标 1 与 3 差在哪一格？</p>
<p>（3）如果试验的全部患者都在疫情前入组，三个估计目标里哪两个会重合？为什么？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>（1）</strong> **人群**。估计目标 1 是疫情前、中、后入组的全部患者；估计目标 2 是大流行后世界中的患者人群。</p>
<p><strong>（2）</strong> **伴发事件策略**——具体是健康状态伴发事件：估计目标 1 用治疗策略，估计目标 3 用假设策略。（操作性事件两者都用假设策略。）</p>
<p><strong>（3）</strong> 估计目标 1 与 3 的人群会重合，因为「全部患者」就等于「疫情前入组的患者」。但两者**不会完全重合**，因为健康状态伴发事件的策略仍不同（1 用治疗策略、3 用假设策略）。只有在疫情前入组且从未发生任何健康状态伴发事件时，三者的数值才会相同。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 23.4　操作性 vs 健康状态：为什么不对称</div>
<p>原书说：操作性伴发事件用假设策略「似乎合理」，健康状态伴发事件用假设策略「相关性不那么明确」。</p>
<p>（1）举一个操作性伴发事件的例子，写出它的假设情形。</p>
<p>（2）举一个健康状态伴发事件的例子，说明它的假设情形为什么更难写。</p>
<p>（3）「伴发事件可能是治疗效应的通道」这个理由，支持哪一边？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>（1）</strong> 例：「因封控无法到中心接受第 3 次给药」。假设情形：假定没有封控，患者按时到中心接受了第 3 次给药，其余一切不变。这个假设很窄——改变的只是就医通道。</p>
<p><strong>（2）</strong> 例：「感染 COVID 并住院」。假设情形要写成「假定未感染」，但这会连带改变患者的整个风险剖面：住院、用药、活动能力、甚至死亡风险都跟着变。你没法只把「感染」这一个节点拿掉而让其他一切不变——这正是「一致性」假设难以成立的地方。</p>
<p><strong>（3）</strong> 支持「健康状态事件应偏向治疗策略」。如果试验药降低了感染风险，感染就是治疗起作用的路径之一；用假设策略抹掉感染，等于把这条路径上的效应也抹掉了，会系统性低估疗效。操作性事件一般不是疗效路径（封控不是药物作用），所以假设掉它不会删掉效应。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 23.5　缺失 20% 意味着什么</div>
<p>某试验两臂各有 20% 的患者主要终点缺失。审评会上有人说：「20% 在可接受范围内。」</p>
<p>（1）这句话缺了什么关键信息？</p>
<p>（2）用本讲图 23-B 的设定，说明同样 20% 缺失下偏倚可以从多少到多少。</p>
<p>（3）如果两臂缺失率**不同**（比如 15% vs 25%），是否一定更有问题？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>（1）</strong> 缺了**缺失机制**：缺失与结局有什么关系、两臂的机制是否相同。比例本身不携带偏倚信息。</p>
<p><strong>（2）</strong> 在两臂观测率都 80%、对照组完全随机缺失、试验组 $\logit P(\text{obs})=\alpha+\beta Y$ 的设定下，偏倚从 $\beta=0$ 时的 0 到 $\beta=3$ 时的约 +0.30 个标准差（`code/chapter-23.R` 第 9 节）。同样的 20%，偏倚可以差出 0.3 个标准差。</p>
<p><strong>（3）</strong> 不一定。如果两臂的缺失机制相同（同样的 $\beta$），缺失率不同只会损失效率，不会引入偏倚——完成者分析仍是无偏的。反过来，缺失率相同但机制不同（本讲图 23-B 的设定），偏倚可以很大。**所以「两臂缺失率不同」不是判据，「两臂缺失机制不同」才是。**</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 23.6　Vansteelandt 的条件</div>
<p>某试验中，治疗组 12% 的患者发生伴发事件，对照组 12%。伴发事件会显著降低结局值。分析用标准方法（忽略伴发事件）得到 $p=0.03$。</p>
<p>（1）按 Vansteelandt 的论证，这个分析保护的是哪个零假设？</p>
<p>（2）如果两臂发生率变成 8% vs 16%，标准分析还能保护「无直接效应」这个零假设吗？</p>
<p>（3）这时正确的做法是什么？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>（1）</strong> 保护的是「**治疗策略估计目标为零**」这个零假设。当两臂伴发事件率相同，治疗策略估计目标与直接效应同为零或同不为零，所以保护前者就等于保护后者。</p>
<p><strong>（2）</strong> 不能。两臂率不同时，治疗策略估计目标 $=\tau+p_1d-p_0d$ 一般不为零，即便直接效应 $\tau=0$。这时标准分析的拒绝率会高于名义水平——但这不是 I 类错误膨胀，而是**它检验的零假设本身不成立**。</p>
<p><strong>（3）</strong> 明确你要回答哪个问题。若要「无直接效应」，需要能估计出直接效应的分析（假设策略的估计量、正确填补、或用伴发事件率做调整）；若要「治疗策略问题」，标准分析可以，但报告里必须写清楚它检验的是治疗策略估计目标，而不是笼统说「保护了 I 类错误」。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 23.7　总生存的 HR 被拉向 1</div>
<p>某肿瘤试验，肿瘤死亡 $\lambda_1=0.06$、$\text{HR}_1=0.70$；疫情期间 COVID 死亡 $\lambda_2=0.04$、$\text{HR}_2=1.00$。</p>
<p>（1）用加权公式算总生存的 HR。</p>
<p>（2）如果疫情更重，$\lambda_2=0.20$，HR 变成多少？</p>
<p>（3）这是偏倚吗？如果审评要求「排除 COVID 死亡的影响」，应该改什么？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>（1）</strong> $w=0.06/(0.06+0.04)=0.60$，$\text{HR}_{\text{OS}}=0.60\times0.70+0.40\times1.00=0.42+0.40=0.82$。</p>
<p><strong>（2）</strong> $w=0.06/0.26=0.2308$，$\text{HR}_{\text{OS}}=0.2308\times0.70+0.7692\times1.00=0.1615+0.7692=0.9308$。</p>
<p><strong>（3）</strong> **不是偏倚**，是变量变了。总生存这个变量本身就包含所有死因；疫情改变了死因构成，所以同一个药物在「总生存」上的表现自然改变。若要排除 COVID 死亡的影响，应当把变量换成「肿瘤特异生存」并在 COVID 死亡处删失（假设策略）——这时 Cox HR 回到 0.70 左右（`code/chapter-23.R` 第 5 节：0.6988）。注意这是**换了一个估计目标**，不是「校正了偏倚」。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 23.8　人群漂移</div>
<p>某试验目标人群中重症占 40%，重症效应 0.50，轻症效应 0.20。疫情期间轻症入组减少 60%。</p>
<p>（1）目标效应是多少？</p>
<p>（2）实际入组中重症占多少？试验估计多少？偏倚多少？</p>
<p>（3）如果两亚型效应相同，偏倚是多少？这说明什么？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>（1）</strong> $\theta=0.4\times0.50+0.6\times0.20=0.20+0.12=0.32$。</p>
<p><strong>（2）</strong> $w'=\dfrac{0.4}{0.4+(1-0.6)\times0.6}=\dfrac{0.4}{0.64}=0.625$。试验估计 $=0.625\times0.50+0.375\times0.20=0.3125+0.075=0.3875$，偏倚 $=+0.0675$。与 <code>code/chapter-23.R</code> 第 4 节 $r=0.6$ 那一行一致（$w'=0.6250$、估计 $0.3875$、偏倚 $+0.0675$）。</p>
<p><strong>（3）</strong> 偏倚 $=(w'-w)(\tau_1-\tau_0)=0$。这说明**人群漂移只在亚型效应不同时才有害**；如果所有亚型效应一样，入组构成怎么变都不影响估计。反过来说，判断漂移是否要紧，要先问「亚型效应有没有差异」。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 23.9　按漏服剂量拆事件</div>
<p>某 CNS 试验把「漏服」拆成两个伴发事件：≤2 剂用治疗策略，&gt;2 剂用假设策略。</p>
<p>（1）这相当于定义了什么样的估计目标族？</p>
<p>（2）用 $\lambda_1=1.0$、$\lambda_0=2.0$、$\delta=0.10$、$\tau=-0.30$，算 $\theta(0)$、$\theta(2)$、$\theta(\infty)$。</p>
<p>（3）为什么 $\theta(2)$ 比 $\theta(0)$ 更靠近零？这是不是说明「拆得越细越保守」？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>（1）</strong> 一个以阈值 $k$ 为参数的估计目标族 $\theta(k)$。$k$ 的选择是**临床判断**（几剂算偶发、几剂算实质偏离），不是统计决定，必须在揭盲前写进方案。</p>
<p><strong>（2）</strong> $\theta(0)=-0.30$；$\theta(2)=-0.3076$；$\theta(\infty)=-0.30+0.10\times(1.0-2.0)=-0.40$。</p>
<p><strong>（3）</strong> 因为试验组漏服少（$\lambda_1=1.0$），$k=2$ 时被计入治疗策略的主要是试验组的人，对照组几乎全被假设掉——「计入的损害」偏向试验组，估计被推高。这不说明「拆得越细越保守」；恰恰相反，**拆法会系统性地偏向某一臂**。所以阈值不能凭「看起来保守」来选，要凭临床定义来选。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 23.10　把四条前瞻建议用一遍（边界题）</div>
<p>某公司计划在 2027 年启动一项针对某慢性病的 3 年期试验，主要终点是 24 个月的功能评分。上一次同类试验在疫情期间损失了 30% 的随访。</p>
<p>（1）按 23.6.2 的四条建议，分别写一句可执行的方案条文。</p>
<p>（2）四条里哪一条最难执行？为什么？</p>
<p>（3）如果公司决定「不写任何应急预案，等发生了再说」，最坏的结果是什么？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>（1）</strong> 示例（不必逐字一致，但每条要落在对应要素上）：</p>
<p>（a）人群：「若发生公共卫生紧急事件，入选标准将排除[具体定义]的感染者；已入组者的疫情状态作为分层因素记录。」</p>
<p>（b）变量：「主要终点为 24 个月功能评分；若现场评估不可行，允许远程评估，并预先规定远程与现场评分的等价性判据与敏感性分析。」</p>
<p>（c）治疗条件：「合并使用[某类]药物视为方案的一部分；若供应链中断，允许居家给药，需记录给药方式。」</p>
<p>（d）伴发事件：「预先定义三类伴发事件（因不良事件停药、因公共卫生限制无法到访、因感染住院），并分别指定策略；策略在揭盲前锁定。」</p>
<p><strong>（2）</strong> 最难的通常是（d）——因为它要求**预判会发生什么**。中断的类型无法穷举，而策略必须对「未预见」的事件也有默认规则。可行的做法是写一条元规则（例如「未列明的操作性事件默认用假设策略，未列明的健康事件默认用治疗策略」），并说明这条元规则的依据。</p>
<p><strong>（3）</strong> 最坏的结果不是「分析做不出来」，而是**分析做出来了但没法辩护**。因为所有策略选择都发生在揭盲之后，任何选择都会被质疑是「看了数据再选口径」；而监管方无法区分「合理的预先判断」与「事后择优」。这就是为什么 23.2.3 的第 6 项要素强调「敏感性分析必须在揭盲前预先设定」。</p>
</div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 临床试验中断 | clinical trial disruption | 打断或阻碍试验正常进程的不可预见事件；是原因层概念，不是估计目标要素 |
| 伴发事件 | intercurrent event | 译本作「伴随事件」，本教程统一用「伴发事件」 |
| 治疗策略 | treatment policy strategy | 伴发事件被视为治疗条件的一部分，事件后数据照用 |
| 假设策略 | hypothetical strategy | 假定某情形未发生；必须写明假想世界 |
| 复合策略 | composite strategy | 伴发事件被纳入变量定义 |
| 治疗期间策略 | while-on-treatment strategy | 只用到伴发事件为止的数据 |
| 主要层策略 | principal stratum strategy | 限定在某个潜在子人群 |
| 估计目标 | estimand | 五要素定义 |
| 估计量 | estimator | 与估计目标匹配的分析方法 |
| 敏感性分析 | sensitivity analysis | 改变假定，检验结论稳健性 |
| 可估计性 | estimability | 能否在可信假定下可靠估计；可反过来否决估计目标 |
| 操作性挑战 | operational challenge | 中心关停、出行限制、供应中断 |
| 健康状态挑战 | health status challenge | 感染、住院、死亡 |
| 人群漂移 | population drift | 入组构成在试验中途改变，人群要素被悄悄改写 |
| 竞争风险 | competing risk | 多个死因；总生存 HR 是各因 HR 的加权平均 |
| 病因别风险 | cause-specific hazard | 把其他死因当删失 |
| 累积发生函数 | cumulative incidence function | 竞争风险下的绝对风险 |
| 信息性删失 | informative censoring | 删失与结局相关 |
| 逆概率删失加权 | inverse probability of censoring weighting (IPCW) | 权重须为时变 1/G(t) |
| 非应答者填补 | non-responder imputation | 二元终点常用；对应最悲观的假设 |
| 观测病例分析 | observed case analysis | 即完成者分析 |
| 转折点分析 | tipping point analysis | 找出让结论翻转的假设偏离量 |
| 参照基准填补 | reference-based imputation | 用对照臂分布填补试验臂缺失 |
| 盲态汇总数据 | aggregated blinded data | 风险评估的输入 |
| 地标时间点 | landmark time point | 固定时点的估计，替代较晚时点 |
| 去中心化 | decentralization | 远程访视、居家给药 |
| 卫生技术评估 | health technology assessment (HTA) | 疫情也影响其成本与效用参数 |
| 检测敏感性 | assay sensitivity | 非劣效结论的前提 |
| 标准化运行指标 | operational status metrics | 漏访率、中止率、偏离率；用于预警而非判据 |
| 数据完整性与可解释性 | data integrity and interpretability | 疫情讨论的两个靶子 |
| 治疗期间估计目标（安全性） | while-on-treatment estimand | 把感染前后 AE 切开 |
| 监管科学建议函 | scientific advice letter | Mészáros 等的数据来源（EMA） |
| 主方案 | master protocol | 第 22 讲 |
| 国际协调理事会 | International Council for Harmonisation (ICH) | 原书参考文献拼作「Hamonisation」，为笔误 |

---

## 易错点

- **把「中断」当伴发事件。** 中断是外部事件，伴发事件是估计目标要素。一次中断会产生多个伴发事件，但中断本身不进模型。混淆的后果是：以为「处理了中断」就等于「处理了伴发事件」，实际上什么都没定义。
- **以为「不调整估计目标」就是「没做选择」。** 不调整 = 默认对所有未预见事件用治疗策略。这是一个实质性的策略选择，需要论证，不能因为「没改」就免检。
- **把「三个估计目标」记成「三种策略」。** 实际是两个策略组合 + 三个人群。估计目标 1 与 2 策略相同、人群不同；1 与 3 人群部分重合、健康事件策略不同。
- **以为操作性事件与健康事件的不对称是「保守 vs 激进」。** 不对称来自假想世界的可描述性，以及伴发事件是否可能是疗效通道。它不是一个保守性排序。
- **用缺失比例当有效性判据。** 20% 缺失可以偏 0，也可以偏 0.3 个标准差。比例只用于风险分诊，机制才决定偏倚。
- **以为两臂缺失率相同就没问题。** 两臂缺失率相同但机制不同，偏倚照样存在（本讲图 23-B 的设定就是两臂观测率都 80%）。
- **以为两臂伴发事件率不同就是「I 类错误膨胀」。** 标准分析检验的是治疗策略估计目标的零；两臂率不同时，这个零本身不成立，拒绝率上升是正确行为。要问的是「你想检验哪个零」。
- **把「总生存 HR 被拉向 1」当偏倚。** 它是变量本身包含所有死因的结果。要排除 COVID 影响，应换变量（肿瘤特异生存）并删失，而不是「校正」。
- **以为在竞争风险里删失一定有偏。** 在 COVID 死亡处删失，只要与肿瘤死亡独立，Cox 就一致。删失不是偏倚；信息性删失才是。
- **把人群漂移当缺失数据问题。** 漂移里没有一个人的结局缺失，是入组的人换了。缺失数据方法修不好它，只能改人群定义或按目标构成加权。
- **以为按剂量拆事件「越细越保守」。** 阈值会系统性地偏向某一臂（本讲图 23-F：$\theta(1)>\theta(0)$）。阈值必须凭临床定义选，不能凭「看起来保守」。
- **把远程评估当伴发事件处理。** 远程评估是变量要素的测量方式问题，需要测量等价性论证，不是选一个策略就能解决的。
- **以为 IPCW 的权重可以用终点时刻的 G(T)。** Cox 的风险集在时刻 t，权重必须是 1/G(t)。用固定权重会严重偏离（本讲第 6 节：0.598 vs 0.702）。
- **以为「可估计性」是软偏好。** 原书把它写成硬约束：估不出来就换估计目标。假设策略在事件比例很高时，估的其实主要是假设。

---

## 复习清单

- [ ] 我能用一句话区分「中断」「方案偏离」「伴发事件」三个概念，并说明框架只处理哪一个。
- [ ] 我能复述 COVID-19 给试验带来的五类挑战，并把每一类映射到五要素中的一格。
- [ ] 我能说明 Physio4FMD 的「33% 无法及时治疗」属于哪类伴发事件，以及两种策略各自的临床问题。
- [ ] 我能默写风险评估的六项关键要素，并指出第 3 项（采集额外信息）为什么决定了后面能否做假设策略。
- [ ] 我能说明「不调整估计目标」等价于什么策略选择。
- [ ] 我能写出 Van Lancker 等三个估计目标的五要素，并指出两两之间哪一格不同。
- [ ] 我能解释操作性事件与健康状态事件在策略选择上的不对称，并给出两条理由。
- [ ] 我能说明「可估计性」为什么能反过来否决一个估计目标。
- [ ] 我能解释为什么缺失比例本身不能作为判据，以及敏感性分析在这里补的是什么。
- [ ] 我能复述 Vansteelandt 的条件，并说明标准分析保护的是哪个零假设。
- [ ] 我能用加权公式算出给定 $\lambda_1,\lambda_2,\text{HR}_1,\text{HR}_2$ 下的总生存 HR。
- [ ] 我能说明在 COVID 死亡处删失为什么不引入偏倚，以及它改变了什么。
- [ ] 我能写出人群漂移的偏倚公式 $(w'-w)(\tau_1-\tau_0)$，并说明它在什么条件下为零。
- [ ] 我能说明为什么人群漂移不能靠缺失数据方法补救。
- [ ] 我能说明 Degtyarev 等的三个肿瘤伴发事件，以及「频率低时治疗策略可近似」的成立条件。
- [ ] 我能说明 Mészáros 等的调查发现了什么，以及「明确且唯一归因于疫情」这个附加条件为什么重要。
- [ ] 我能解释按漏服剂量拆事件为什么会形成一族估计目标，以及 $\theta(k)$ 为什么非单调。
- [ ] 我能复述 23.6.2 的四条前瞻建议，并各写一句可执行的方案条文。
- [ ] 我能说明为什么应急预案必须在揭盲前写，而不能「等发生了再说」。
- [ ] 我能说明安全性估计目标（治疗期间策略）如何把感染前后的不良事件分开。
- [ ] 我能指出本章在原书里没有任何图表，本讲所有图都是教学构造。
- [ ] 我能区分「删失带来的偏倚」与「变量本身包含竞争风险导致的数值变化」。

> **下一讲**：本章是全书正文的最后一章。[返回总目录](index.html) 可以按学习路径重排讲次；如果想回头补基础，[第 2 讲](02-estimands.html) 的五要素与五种策略是所有后续讨论的地基。
