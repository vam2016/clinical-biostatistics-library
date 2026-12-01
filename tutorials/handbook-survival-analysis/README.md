# Handbook of Survival Analysis：统计师精读课程

[课程入口](index.html) · [学习路线](00-plan.html) · [第 1 章](01-cox.html)

目标：按真实章序学习全书30章，贯通研究问题、观测机制、目标量、假设、推导、估计、诊断和报告。全书第1–30章完整正文已齐备，长章在同一讲内分单元。没有证据表明用户已学习或掌握。

## 文件与使用

直接在浏览器打开 index.html，公式和交互图无需联网。src/ 是 Markdown 源稿，HTML由 build.py 生成；assets/ 保存页面样式、离线 KaTeX、绘图库与原图。共享基础样式使用 ../shared/style.css。本书专属布局在 assets/book.css。

code/chapter-01.R 与 data/ 是可复算学习附件，第1章个体数据为教学构造；第9章另附明确标注来源的公开 AIDSSI 数据。第1章代码已实际运行，环境 R 4.6.0、survival 3.8.6；结果见 code/chapter-01-results.txt。NKI为原书报告结果及原图带读，没有原始患者级数据重新拟合，不把教学数据当NKI数据。

学习状态保存在 progress.json；只生成资料记 material_ready，不代记学习日期、答题、薄弱点或掌握。浏览器复习勾选只属于自检。

## 章节与来源映射

正式目录为30个正文章，译本44个HTML还包含前后置材料与六部分导言。译本“原书第x页”标记对应PDF文件页，不能直接当印刷页。以下印刷起页已对照各章章首；完整来源字段见 chapters.json。印刷末内容页不把后续部分导言算入本章，空白页也不算内容。

| 真实章 | 标题 | 译本文件 | PDF文件起页 | 印刷起页 | 讲义 |
|---|---|---|---:|---:|---|
| 1 | Cox 回归模型 | chapter09.html | 20 | 5 | [01-cox.html](01-cox.html) |
| 2 | Cox 模型的贝叶斯分析 | chapter10.html | 42 | 27 | [02-bayesian-cox.html](02-bayesian-cox.html) |
| 3 | Cox 模型的替代模型 | chapter11.html | 64 | 49 | [03-alternatives.html](03-alternatives.html) |
| 4 | 变换模型 | chapter12.html | 91 | 77 | [04-transformation.html](04-transformation.html) |
| 5 | 高维回归模型 | chapter13.html | 106 | 93 | [05-high-dimensional.html](05-high-dimensional.html) |
| 6 | 治愈模型 | chapter14.html | 126 | 113 | [06-cure.html](06-cure.html) |
| 7 | 因果模型 | chapter15.html | 148 | 135 | [07-causal.html](07-causal.html) |
| 8 | 竞争风险的经典回归模型 | chapter17.html | 170 | 157 | [08-competing-risks.html](08-competing-risks.html) |
| 9 | 竞争风险的贝叶斯回归模型 | chapter18.html | 191 | 179 | [09-bayesian-competing.html](09-bayesian-competing.html) |
| 10 | 伪观测值回归模型 | chapter19.html | 211 | 199 | [10-pseudo-values.html](10-pseudo-values.html) |
| 11 | 二项回归模型 | chapter20.html | 232 | 221 | [11-binomial.html](11-binomial.html) |
| 12 | 骨髓移植中的回归模型：案例研究 | chapter21.html | 254 | 243 | [12-transplant-case.html](12-transplant-case.html) |
| 13 | 经典模型选择 | chapter23.html | 276 | 265 | [13-model-selection.html](13-model-selection.html) |
| 14 | 贝叶斯模型选择 | chapter24.html | 295 | 285 | [14-bayesian-selection.html](14-bayesian-selection.html) |
| 15 | 高维模型的模型选择 | chapter25.html | 310 | 301 | [15-high-dimensional-selection.html](15-high-dimensional-selection.html) |
| 16 | 比例风险回归的稳健性 | chapter26.html | 332 | 323 | [16-robustness.html](16-robustness.html) |
| 17 | 嵌套病例对照与病例队列研究 | chapter28.html | 351 | 343 | [17-nested-designs.html](17-nested-designs.html) |
| 18 | 区间删失 | chapter29.html | 376 | 369 | [18-interval-censoring.html](18-interval-censoring.html) |
| 19 | 现况数据：雪崩遇难者案例 | chapter30.html | 398 | 391 | [19-current-status.html](19-current-status.html) |
| 20 | 多状态模型 | chapter32.html | 423 | 417 | [20-multistate.html](20-multistate.html) |
| 21 | 地标分析 | chapter33.html | 446 | 441 | [21-landmark.html](21-landmark.html) |
| 22 | 脆弱性模型 | chapter34.html | 462 | 457 | [22-frailty.html](22-frailty.html) |
| 23 | 脆弱性模型的贝叶斯分析 | chapter35.html | 479 | 475 | [23-bayesian-frailty.html](23-bayesian-frailty.html) |
| 24 | Copula 模型 | chapter36.html | 493 | 489 | [24-copula.html](24-copula.html) |
| 25 | 聚类竞争风险 | chapter37.html | 515 | 511 | [25-clustered-competing.html](25-clustered-competing.html) |
| 26 | 纵向数据与生存数据的联合模型 | chapter38.html | 527 | 523 | [26-joint-models.html](26-joint-models.html) |
| 27 | 家族研究 | chapter39.html | 552 | 549 | [27-familial.html](27-familial.html) |
| 28 | 临床试验的样本量计算 | chapter41.html | 574 | 571 | [28-sample-size.html](28-sample-size.html) |
| 29 | 生存数据的成组序贯设计 | chapter42.html | 598 | 595 | [29-group-sequential.html](29-group-sequential.html) |
| 30 | 配对生存数据的推断 | chapter43.html | 617 | 615 | [30-paired-survival.html](30-paired-survival.html) |

## 第 2–4 章复算情况

三章各含 3 个离线交互图、8 道折叠答案练习及 Markdown 源稿。代码 chapter-02.R、chapter-03.R、chapter-04.R 均已实际运行，结果各保存为 chapter-NN-results.txt；新增 data/ch02-*、ch03-*、ch04-* 均为教学数据或其计算结果。

- 第 2 章：base R 的 Gamma 共轭、后验一维积分及条件独立抽样；积分网格精度核对通过。不是 MCMC，未重拟合 ECOG 患者级资料。
- 第 3 章：自写 Aalen 事件时点最小二乘；survival::survreg 和 quantreg::crq 的 Peng–Huang 删失分位数拟合。环境 R 4.6.0、survival 3.8.6、quantreg 6.1；未安装或使用 timereg。未重拟合原书胃癌及透析数据。
- 第 4 章：八人教学数据上直接优化基线跳跃 NPMLE，三组初值目标一致，PH 系数与 coxph 差约 2.52e-8；共享正态脆弱性动态预测经一维积分复算。未重拟合原书肺癌、结肠癌或 HIV 联合模型。

## 第 5–6 章复算情况

第 5 章含 3 个交互图，第 6 章含 4 个交互图；两章各 8 道带折叠答案的练习，附 Markdown 源稿。脚本 chapter-05.R、chapter-06.R 均实际运行，结果各保存为 chapter-NN-results.txt。

- 第 5 章：180 个相关基因，120 名训练患者与 240 名独立测试患者；自写近端梯度 Cox，实现 Ridge/Lasso/弹性网络，4 折训练内调参及折内标准化；用 Uno 型 3 年 C 评价。所有拟合 KKT 残差小于 1e-6，梯度差分及无惩罚 coxph 特例核对通过；另有固定 5 PC 对照。本机未安装或执行 glmnet/pls，未重拟合原书乳腺癌病例。
- 第 6 章：500 人教学混合 Weibull 直接最大似然、多初值和联合信息检查；另以 12 人无协变量指数混合资料比较 EM 与直接优化，观察似然单调且结果相符。附易感权重、EM 轨迹和随访截断后的轮廓值。未安装或执行 smcure，未重拟合原书扁桃体癌资料及簇、纵向或真实相对生存扩展。

新增 data/ch05-*、ch06-* 均为明确标注的教学数据或其计算结果。ch06-simulation-truth.csv 的潜在组别仅用于说明模拟机制，未参与拟合。全书共110个离线交互图、242道带答案练习（含导读自检）。

## 第 7–9 章复算情况

三章各含3个离线交互图、8道带折叠答案的练习、Markdown源稿及实际运行的R代码。原书重要公式、表格与选用图已回查PDF，疑义在对应小节给出定义或代数依据。历史医疗案例不作当前治疗建议。

- 第7章：4000人基线教学模拟，未调整/条件/IPTW Cox及加权KM；两期反馈16历史精确枚举，IPTW与g公式核对；四人微型试验展开表仅用于数据结构教学，人工删失零长度标记行不得直接送入Cox。未重拟合原书Whitehall或瑞士HIV病例，未执行完整bootstrap。
- 第8章：六人AJ手算、3000人独立删失教学模拟、原因别Cox及survival::finegray加权Cox；指数转移概率守恒与Aalen加法核对。未安装或执行cmprsk/timereg，未重拟合ONKO-KISS。
- 第9章：从mstate作者公开仓库取得aidssi原始329行，按原书删除5个基因型未知者后分析324人；附件数据保留329行。固定4段，正规先验，CS/M/以AIDS为主要原因的FS；各4链，预热6000、保留18000次，base R Metropolis。含经典split Rhat、自相关ESS、逐点等尾区间、DIC和普通harmonic CPO近似LPML及分块波动。不是原书K=10、非正规先验、Gibbs/FORTRAN分析的逐数复现；未执行敏感性研究或真正留一重拟合。所有模型预测质量守恒检查通过。

运行环境R4.6.0，7–8章用survival3.8.6；9章仅base R。code/chapter-07.R至chapter-09.R及各自chapter-NN-results.txt为可复算附件。data/ch07-*和ch08-*为教学数据，data/ch09-aidssi.csv为公开真实数据，其余ch09-*为本讲教学再分析结果。

## 第 10–12 章复算情况

三章各有3个离线交互图、8道带答案练习、Markdown源稿和实际运行的R附件。已通读各章中英内容，重要公式、表格和使用的原图已对照PDF核验。术语、条件、易错点及复习验收均在各章展开。

- 第10章：精确删除一人的KM、AJ与RMST伪值，六人手算核对；1200人教学CIF伪值均值回归，以及状态占据与质量调整生存的解析计算。工作Huber–White标准误仅为方法演示，未作为已校正的正式伪值推断；未重拟合CIBMTR原始病例。
- 第11章：实际使用MASS::Melanoma的205名患者，明确重编码结局和毫米单位；条件删失Cox、3/5/7年加权响应及logit/cloglog/受约束log均值回归。399次患者bootstrap重拟合删失与结局模型，399次成功；另以300次教学模拟演示忽略条件删失的偏差。不是原书约155时点网格的逐数复现。
- 第12章：900人独立教学移植过程；分段Cox、PH诊断与切点对照；最终OS使用治疗×耐药四层基线直接标准化，TRM采用治疗分层Fine–Gray。199次患者bootstrap均成功，重新估计结局、删失权重与共同目标分布；TRM共同耐药效应仍为待进一步验证的工作假设。不是原书916名患者或SAS宏的重拟合。

环境R4.6.0、survival3.8.6、MASS7.3-65；未安装或执行pseudo、geepack、timereg、riskRegression。code/chapter-10.R至chapter-12.R及各自chapter-NN-results.txt为运行附件，code/probability-tools.R提供精确留一与工作均值方程。data/ch11-melanoma.csv为公开真实资料，其余新增数据明确区分教学构造与计算结果。

## 第 13–14 章复算情况

第13章有3个交互图，第14章有4个；两章各8道带答案练习，附Markdown源稿、实际运行的R脚本与数值附件。已通读中英内容，重要公式、表格和使用的原图已回查PDF；第13章表13.2模型编号冲突、第14章DIC尺度及抽样条件疑义在正文中给出核对与推导。

- 第13章：使用survival::pbc公开418人资料，明确161例死亡、25例移植删失、232例其他删失。209/209按来源分层划分；40次开发内139/70重复验证，比较前向AIC、事件BIC与全16项，各次独立学习填补值；锁定全模型后评价8年IPCW C。399次固定规则留出bootstrap均成功；另有300次纯噪声最佳单变量选择实验。不是原书200次集成或5000次逐步置换的逐数复现，未执行glmnet/UnoC包或真正外部验证；移植与缺失机制仍有限制。
- 第14章：12名教学右删失患者，比较共同指数率与两层指数率，Gamma正规先验。精确边际量、后验概率、DIC、逐例CPO/LPML、BMA与先验敏感性；CPO留一解析式与边际量比核对，边际量另经数值积分核验。4条真正RJMCMC链各80000步、舍弃10000，含共轭模型内更新、维数匹配与Jacobian，占据概率对照精确结果。SSVS仅有条件概率演示，未执行完整SSVS、Gamma过程病例或删失L损失。

环境R4.6.0、survival3.8.6；第14章仅base R。code/chapter-13.R、chapter-14.R及各自chapter-NN-results.txt为运行附件；data/ch13-pbc.csv为公开病例，其余ch13-*为教学再分析或明确的模拟，ch14-*患者资料均为教学构造及计算结果。7个新交互图的解析数值另以独立R计算核对。

## 第 15–16 章复算情况

两章各4个离线交互图、8道带答案练习、23项复习验收，附Markdown源稿和实际运行的R附件。已通读中英内容，重要公式、表格与选用原图已回查PDF。第15章明确支持集与边际检验、Simes局部条件与BH条件的区别；第16章按定义重新推导秩方差，并区分删失稳健、夹心方差及有限支持目标。

- 第15章：120名训练/240名独立测试、240个相关教学基因和30个弱条件信号；Lasso/Ridge四折CVPL、折内标准化、不惩罚临床指标、优化KKT与测试C/Brier。另有3000人正态抑制变量Cox例、8项P值六种校正、255个交集的完整闭合与事后真发现下界，单项结果核对stats::p.adjust；2000次独立P值BH教学模拟。未重拟合Van de Vijver原数据，未运行glmnet/penalized/cherry/hommel包。
- 第16章：两组分段指数过程，固定τ=8，以独立总体积分计算普通Cox及KM残差加权的目标；4个随机删失率各1600人、200次模拟。1800人例的399次患者bootstrap重新计算KM与风险集，重复患者按并列处理且未加抖动。另有独立/相关干扰项非PH的各200次模拟，对比工作模型、夹心方差与正确时间展开；有限秩枚举、比例优势组比例敏感性及Gamma边际HR解析核对。未重拟合原书表16.1–16.3或PHMM模型，未执行phmm/coxme。

环境R4.6.0、survival3.8.6；code/chapter-15.R、chapter-16.R及各自chapter-NN-results.txt为可复算附件，code/highdim-tools.R复用已验证的教学近端梯度实现。data/ch15-*、ch16-*全部为明确的教学机制或计算结果；assets/chapter15-data.js仅内嵌2000次P值模拟的前60次及总体均值。8个交互图的数值与R逐项核对，图中不使用未提供的原病例患者级资料。

## 第 17–19 章复算情况

三章各4个离线交互图、8道带答案练习与23项复习验收，附Markdown源稿。已通读中英内容，核心公式、原书表和选用原图已回查PDF；第17章条件绝对风险的符号/区间、第18章F与S及条件原因时间模型、第19章PO系数与筛选指标等疑义在正文逐项辨析。第18章经典94人乳腺资料的终点是外观恶化/回缩，另经官方数据说明核实。

- 第17章：2000人教学队列，183例事件；完整Cox、每例2对照NCC、250人子队列Prentice/LinYing、分层Estimator II；手写风险集得分核对cch点估计，比较设计SE与逆曲率；120套重新生成队列及重新抽样的设计实验。另含IPW基线跳跃与交互手算资料。未重拟合原书辐射病例，未执行NCC复用、校准、部分病例抽样或缺失X完整似然。
- 第18章：十人六格质量EM，280次迭代、似然单调、KKT检查，独立softmax/BFGS目标核对；survfit区间曲线；700人教学Weibull区间回归，手写PH概率差似然核对survreg，delta法含尺度协方差。另有120套较宽检查间距的中点比较、二维Clayton矩形及竞争风险解析概率。未重拟合CMV或94人乳房资料，未执行半参数区间PH、信息检查联合模型或非参数逐点区间。
- 第19章：80人教学PAVA及独立单调二项优化核对；1400人条件独立现况Weibull，cloglog GLM与survreg转换一致；2400人加法风险筛选过程，手写时间变化得分对照250人tt()拟合，199次患者bootstrap重估两阶段。另有ARE、漏报、误分类与死因未知的解析例。未取得并重拟合1247人雪崩原始资料，未执行Tang自适应区间或多原因CIF联合NPMLE。

环境R4.6.0、survival3.8.6；code/chapter-17.R至chapter-19.R及各自chapter-NN-results.txt为实际运行附件。新增data/ch17-*、ch18-*、ch19-*均为明确的教学构造或计算结果。12个新交互图的解析读数、EM轨迹与R附件逐项核对，PH/PO图中的风险率比另经R数值求导核对；原书报告与教学模拟分开标注。

## 第 20–22 章复算情况

三章各4个离线交互图、8道带答案练习与23项复习验收，附Markdown源稿。已通读中英内容，核心公式、病例表格及历史过程图已回查PDF；第20章透析人数/表内分母、第21章累计风险起点、第22章Gamma率与尺度、固定Y及边界推断等疑义在对应正文辨析。

- 第20章：1200人三状态教学过程，1846条实际状态区间，转移别Cox与常率Poisson；六人手算AJ与完整模拟AJ均独立核对survfit，最大概率差2.56e-15。另有疾病—死亡路径积分、相等率极限和非交换矩阵例。未重拟合原书132人病例，未执行半Markov回归、面板似然或原书全套伪值回归。
- 第21章：1000人响应/死亡独立模拟，错误曾响应、时间依赖及15地标Cox；另1500人三状态动态预测，先分1000训练/500测试再展开，地标分层基线、线性状态交互、患者夹心SE和已知教学删失机制的IPCW Brier。未重拟合AHEAD，未执行dynpred、变量筛选或完整bootstrap。
- 第22章：300独立簇、600人共享Gamma教学资料，条件指数基线的精确积分MLE；多初值、数值积分、联合Hessian/梯度及方差轮廓，199次簇bootstrap均成功。比较普通Cox、cluster方差与Gamma frailty；另有2000人混合Poisson负二项计数。未执行EM、coxme/frailtypack、非Gamma拟合或信息删失联合模型。

环境R4.6.0、survival3.8.6；code/chapter-20.R至chapter-22.R及各自结果为实际运行附件。code/chapters-20-22-checks.R以积分、阶段矩阵等独立计算246个参考值，12个交互图的解析函数与R最大差2.94e-12，15个地标读数与R附件一致。新增data/ch20-*、ch21-*、ch22-*均为教学机制或计算结果，assets/chapter21-data.js内嵌实际地标估计；原书表21.2系数仅用于明确标注的历史点估计图。

## 第 23–30 章复算情况

八章各4个离线交互图、8道折叠答案练习、23项复习验收及Markdown源稿；新增共32图、64题。各章已通读中英全文，关键公式和表格已回查PDF，原书歧义、符号及印刷问题在相关小节按定义辨析。全部新增患者/家族资料为明确标注的教学构造；原书病例只作历史报告带读，不冒充原始资料重拟合。

- 第23章：60簇120人；未知基线、回归与Gamma异质性四链Metropolis，经典split Rhat与自相关ESS、CPO近似LPML及后验预测。普通harmonic CPO不等于真正留一重拟合；未重拟合原书膀胱病例。
- 第24章：400对Clayton删失数据；两阶段MLE与199次整对重抽样，四种删失似然导数核验。未重拟合NAS-NRC双胞胎，未运行原书正式拟合优度检验。
- 第25章：120中心480人；原因别Cox、Fine–Gray展开及199次中心bootstrap，另4000对的联合CIF IPCW验证。未重拟合原书GvHD，未运行原书全部相关估计器。
- 第26章：180人642次纵向测量96事件；六参数完整联合MLE，多初值、45/90节点求积、完整Hessian；比较末值结转与两阶段，独立积分核对个人动态预测。未执行JM/JMbayes/lcmm或AIDS重拟合。
- 第27章：5000家庭生成1743个病例先证者富集样本；未校正、已知概率IPW及正确选择密度MLE，99次家庭bootstrap。该抽样例完全观察、没有死亡竞争；未执行Cache County或非参数CCSHR重分析。
- 第28章：事件数、观察概率与原书4D规划复算；独立积分核对；零效应与备择各1000次患者级病因log-rank模拟。多臂与非劣效只做解析计算，未运行整群或时变协变量功效模拟。
- 第29章：正态马尔可夫递归求积同时校准alpha/beta边界和最大信息；六种rho/无效规则设计，120/240点核对，两个情景各200000次典范分布模拟。未运行患者级生存模拟、East/gsDesign、调整Cox或停止后P值/区间。
- 第30章：300对；普通/配对稳健/分层/Gamma四种Cox，PPW，固定时间KM影响函数及499次整对bootstrap和RMST。权重导数差分及完整二元退化核对；未运行原书HCT、Akritas/GSR/Dabrowska/Murray解析方差或伪值GEE。

运行环境R4.6.0；涉及Cox和生存拟合使用survival3.8.6。code/chapter-23.R至chapter-30.R及chapter-NN-results.txt为实际运行附件，data/ch23-*至ch30-*为教学资料或计算结果。交互图只使用解析函数或固定导出的计算数据，离线可用；网页控制不执行新的随机拟合。所有状态只记material_ready，学习日期、作答与掌握证据仍为空。另附[第27—30章图形独立R参照](code/chapters-27-30-checks.R)及[141项参照值](data/ch27-30-plot-checks.csv)，浏览器解析函数逐值最大绝对差3.28e-11；第30章41个KM评价时点与R表逐列一致。

## 内容边界

原书第1章的数值辨析融入相应公式讲解：印刷第7页的负对数KM和式漏负号，第10页轮廓似然常数缺少事件数乘因子，第23页PI时变公式在第10年的代数值为0.543515，与文中0.44不一致。病例与模型解释按正文明确的条件使用。

全书30个真实章节均为material_ready；下一章字段为空。复习时先读项目AGENTS.md、共享学习计划及本书chapters/progress，按自己的作答和应用证据更新学习状态；没有学习证据则不代记掌握。books/与pdf-pipeline/保持原样，学习HTML不包含制作过程记录。
