# 分类数据分析：统计师精读课

书籍：Alan Agresti，*An Introduction to Categorical Data Analysis*，第三版，Wiley，2019。

- [课程入口](index.html)
- [全书路线与能力地图](00-plan.html)
- [第 1 章：引言与比例推断](01-introduction.html)
- [第 2 章：列联表分析](02-contingency-tables.html)
- [第 3 章：广义线性模型](03-glm.html)
- [第 4 章：logistic 回归](04-logistic-regression.html)
- [第 5 章：logistic 模型的建立与应用](05-model-building.html)
- [第 6 章：多分类 logit 模型](06-multicategory-logit.html)
- [第 7 章：列联表与计数的对数线性模型](07-loglinear.html)
- [第 8 章：配对数据模型](08-matched-pairs.html)
- [第 9 章：相关聚类反应的边际模型](09-marginal-models.html)
- [第 10 章：随机效应与广义线性混合模型](10-glmm.html)
- [第 11 章：分类与平滑](11-classification-smoothing.html)
- [第 12 章：分类数据分析的历史巡览](12-history.html)
- [软件附录：R、SAS、Stata、SPSS 对照](appendix-software.html)

## 学习范围

按真实原书第 1–12 章与软件附录顺序推进；包含星号节。每次完成一个真实章节，长章在页面内分单元。当前第 1–12 章与软件附录均为 material_ready。没有用户学习日期、作答或掌握证据。

## 章节入口与原书定位

| 原书章 | 主题 | 印刷页 | PDF物理页 | 中英源文件 | 学习入口 |
|---|---|---|---|---|---|
| 1 | Introduction | 1–24 | 16–39 | chapter08.html | [01-introduction.html](01-introduction.html) |
| 2 | Analyzing Contingency Tables | 25–64 | 40–79 | chapter09.html | [02-contingency-tables.html](02-contingency-tables.html) |
| 3 | Generalized Linear Models | 65–88 | 80–103 | chapter10.html | [03-glm.html](03-glm.html) |
| 4 | Logistic Regression | 89–122 | 104–137 | chapter11.html | [04-logistic-regression.html](04-logistic-regression.html) |
| 5 | Building and Applying Logistic Regression Models | 123–158 | 138–173 | chapter12.html | [05-model-building.html](05-model-building.html) |
| 6 | Multicategory Logit Models | 159–192 | 174–207 | chapter13.html | [06-multicategory-logit.html](06-multicategory-logit.html) |
| 7 | Loglinear Models for Contingency Tables and Counts | 193–226 | 208–241 | chapter14.html | [07-loglinear.html](07-loglinear.html) |
| 8 | Models for Matched Pairs | 227–252 | 242–267 | chapter15.html | [08-matched-pairs.html](08-matched-pairs.html) |
| 9 | Marginal Modeling of Correlated, Clustered Responses | 253–272 | 268–287 | chapter16.html | [09-marginal-models.html](09-marginal-models.html) |
| 10 | Random Effects: Generalized Linear Mixed Models | 273–298 | 288–313 | chapter17.html | [10-glmm.html](10-glmm.html) |
| 11 | Classification and Smoothing | 299–324 | 314–339 | chapter18.html | [11-classification-smoothing.html](11-classification-smoothing.html) |
| 12 | A Historical Tour of Categorical Data Analysis | 325–330 | 340–345 | chapter19.html | [12-history.html](12-history.html) |
| appendix | Software for Categorical Data Analysis | 331–348 | 346–363 | chapter20.html | [appendix-software.html](appendix-software.html) |

前言、版权、目录、配套网站说明、正文、软件附录、习题简答、参考文献、案例索引与主题索引分别映射在 `source-map.json`。译稿页头所谓“原书第16–39页”实际对应 PDF 物理页，不能直接当印刷页；本课第1章对应印刷页1–24。

## 复算附件

`code/chapter-01.R` 与 `code/chapter-02.R` 仅依赖 R 自带函数（base R），已在 R 4.6.0 实际执行；`code/chapter-03.R` 除用 `glmbb` 包提供鲎数据外也只依赖 base R（IRLS 为手写教学实现）；`code/chapter-04.R` 同样用 `glmbb` 提供鲎数据，并调用本次从 CRAN 安装的 `mfx` 与 `pROC` 复核平均边际效应与 AUC。`code/chapter-07.R` 依赖本机已装的 `MASS`、`car`、`MCMCpack`，已在 R 4.6.0 实跑：表 7.1、7.5、7.8、7.10、7.11 按 PDF 逐格转录并核对（表 7.1 与 7.8 合计均为 2276；表 7.11 死亡 353、风险月数 3475）；事故数据 $(GLS,GI,LI,SI)$ 的偏差 7.4645、相异指数 0.0025/0.0082、条件优势比 0.44/0.47/0.58 均与书一致；贝叶斯部分用 50 万次抽样复算，后验区间 $(9.1,60.0)$ 与书一致（Monte Carlo 误差）。**表 7.9 的模型标签与偏差对不上**：复算显示 15.78 对应去掉 $CG$、19.91 对应去掉 $GM$，正文写的 $CR$/$MR$ 顺序随之错位；本课按偏差数值复原为 $CG\to CR\to GM$，详见讲稿 7.4.3 与练习 7.11。鲎数据（`Crabs`，173 行）本机不可得（`MASS::crabs` 是 200 只蟹的物理测量，无卫星数），7.6.4 只引用原书输出；负二项的行为用明确标注「教学构造」的模拟演示。教学数据与数值表位于 `data/`：玩具试验CSV、表1.1概率、9/10区间表、覆盖率网格与浏览器计算参照表。R脚本可从任意工作目录运行。

mid P和LR区间采用本课明确定义的尾概率／似然比求根；并非声称执行了原书所用的 exactci、PropCIs 或 binom 扩展包。9/10等尾mid P区间精确反演为(0.5965238443, 0.9949985247)；原书印刷页20所列旧软件结果(0.5966,0.9946)与该反演数值有小差别。本课采用明确定义的反演结果，不将差别归因于未经查明的软件版本。

核心公式(1.1)–(1.3)、表1.1、区间调整脚注、三种检验、mid P及贝叶斯例子已对照PDF。R函数语义同时参考官方文档，链接位于讲义。

第2章复算表2.1–2.6、表2.9与Fisher品茶实验，X²、G²、残差、M²、条件优势比与边际优势比均与书中排印值一致；仅有个别末位差异（如G²=3.2035 对书中3.2032），已写入讲义「原书问题记录」。Fisher精确区间用自写尾概率反演（书中用 epitools/PropCIs），普通精确区间(0.212, 626.2) 对 fisher.test (0.212, 621.9)，mid P区间(0.310, 308.6) 对书中(0.310, 306.6)。

第4章按PDF印刷页89–122核对全部系数与偏差；鲎数据的颜色类别按 glmbb 文档映射为原书 1–4（light=medium light,…），重拟合后截距 −11.385、颜色系数 0.072/−0.224/−1.330、偏差 187.46 与书中一致。`mfx` 的 AME 点估计一致、宽度 SE 与直接 delta 法不同（0.02447 对 0.01465），`pROC` 的 AUC 0.7714 与自写 Mann–Whitney 一致；两处差异与处理写入讲义「原书问题记录」与练习。

第5章按PDF印刷页123–158核对表5.1–5.7、图5.1–5.3与习题5.1–5.21；全部数值用 `code/chapter-05.R` 在 R 4.6.0 实跑。本次从 CRAN 安装 `brglm2`、`logistf`、`profileModel`、`MCMCpack`、`detectseparation`（`survival` 为 R 自带）。`glmbb::crabs` 的体重单位是克，讲义先除以1000再拟合，之后全模型系数与书中逐位一致。`brglm2::endometrial` 与书表5.4的79例数据一致；书网站数据文件链接已失效，因此习题5.2、5.3、5.10、5.13、5.17 只给分析计划，未伪造输出。8张交互图均为本课自绘，未复制原书插图。第4讲练习4.9原先误用190例旧表，现按表2.9的674例重写并与本章习题5.8一致。


第6章按PDF印刷页159–192核对表6.1–6.5、6.8、6.9、6.12与正文/习题数值；`code/chapter-06.R` 在 R 4.6.0 实跑，`VGAM 1.1.14` 本次从 CRAN 安装（`MASS`、`nnet` 为自带推荐包）。表6.1–6.5、6.9 按 PDF 逐格转录；表6.5 另用 `brglm2::alligators` 核对，合计219条一致。Mental数据（40行个体）本机不可得（网站文件失效，已装包中也没有），6.3.4–6.3.9 的数值只引用原书输出并明确标注“未复算”。4张交互图均为本课自绘：短吻鳄概率曲线、比例优势演示、政治意识形态经验累积logit、潜在变量组间比较。译稿页眉把“原书第174–207页”误写成物理页，实际印刷页为159–192。毒性研究的 `sratio` 默认 `parallel=FALSE`；若强行比例优势，偏差从11.84升到129.48，差异来源是斜率约束而非数据错误。

第8章按PDF印刷页227–252核对表8.1、8.3、8.5–8.8，`code/chapter-08.R` 在 R 4.6.0 实跑。表8.1（1144）、8.3（203）、8.5（541）、8.6（1230）、8.7（118）逐格转录并核对合计；表8.8 只使用上三角10对。McNemar 2.6151（精确二项 P=0.1204）、比例差 0.02185（SE 0.01350）、聚类稳健边际 logit 0.10353（稳健SE 0.06401）、条件 logistic OR 1.2336、咖啡对称 22.47293/准对称 9.974047、有序准对称 4.413875（β 2.3936）、表8.7 独立性 117.9569 与准独立 13.17806、Bradley–Terry 4.395812（Djokovic 1.1761、Federer 1.1358）、未加权 κ 0.4930 与二次加权 κ 0.7838 均复算与书一致。`multgee`、`BradleyTerry2`、`psych` 本机未安装：二元边际/条件模型用 `sandwich::vcovCL` 与 `survival::clogit` 复算，名义/有序稳健SE、kappa 区间与 BradleyTerry2 专项输出只引用原书并已标注；表8.7 的准对称拟合因零格落在边界（偏差 1.0，系数 ±∞）。McNemar 用 `correct=FALSE` 对齐原书，R 默认的连续性校正差异写入问题记录。2张交互图为本课自绘，未复制原书插图。

第9章按PDF印刷页253–272核对表9.1–9.4，`code/chapter-09.R` 实跑。本次从 CRAN 安装 `geepack`、`gee`、`multgee`（`multgee` 依赖 gnm/RcppArmadillo 等，一并安装）。表9.1（1850人、5550观测）、表9.2（239人、478观测）、表9.4（537人）逐格转录核对。independence 与 exchangeable 的点估计相同（sit1 0.14935），naive SE 0.06585 vs 0.02814，robust SE 0.02974；exchangeable 工作相关 0.81733；Wald 26.0171（df=2）、性别×情形交互 1.0951（df=2, P=0.578）。失眠 multgee 输出 occasion 1.03808、treat 0.03361、交互 0.70776（san.se 0.24352）与书逐位一致；朴素交互 SE 0.33418；边际均值 49.96/50.33、差值 22.18/12.96。呼吸道模型 −0.293/2.211/0.296/−0.243，偏差 3.1186、LR 192.331/3.546/6.649 与书一致；Insomnia2 累积 logit 0.88468（SE 0.24555）、initial −0.04211。`mice` 未安装，9.5.2 只讲原理未演示填补。3张交互图为本课自绘，未复制原书插图。

第10章按PDF印刷页273–298核对表10.1、10.2、10.4、10.5、10.7–10.9，`code/chapter-10.R` 实跑（`lme4`、`ordinal` 本机已有，`poLCA` 本次从 CRAN 安装）。环境配对 GLMM β=0.210（SE 0.130）、σ=2.854；罚球 α=1.174（0.181）、σ=0.4251，拟合比例 0.659–0.809、平均绝对距离 0.0655；堕胎 GLMM 0.8348/0.2924/0.0126、σ=8.746、1595/1850 三题全同；失眠 clmm −1.60158/−0.05785/−1.08129（SE 0.38045）、σ=1.905、初始-随访相关 0.443；poLCA 三类别 G2=15.262、AIC=633.41、比例 0.445/0.182/0.374，均与书一致。表10.5 的 41 项 Ulcers 数据与表10.6 的 1600 行 Smoking 数据本机不可得，只引用原书并明确标注，未伪造 41 项/1600 行拟合。书中罚球 LR 的「P=0.21」实为未校正右尾，边界校正应为 0.105，已写入问题记录。5张交互图为本课自绘，未复制原书插图。

第11章按PDF印刷页299–324核对表11.1–11.3、图11.1–11.5与式(11.1)–(11.8)，`code/chapter-11.R` 在 R 4.6.0 实跑（`gam`、`rpart.plot`、`gplots` 本次从 CRAN 安装；`glmbb::crabs` 提供 173 行鲎数据）。LDA 系数 0.429035/−0.551714、线性概率模型 −1.236/0.081/−0.104 与等值阈值 0.6148、留一交叉验证分类表 72/39/19/43（正确率 0.665）、logistic 在 0.614 阈值下 77/34/21/41（0.682）均与书一致；图11.1 四问计数 78/95、7/88、37/41、8/33，灵敏度 0.865、特异度 0.597、正确率 0.769；14 州选举相异度 6、0、2.8、两簇解与合并高度 0/0/0/1/1/1/1/1.5/1.5/2.5/2.8/3.5/5.542 全部复现；FDR 的 $j^*=4$ 与 Bonferroni 拒绝 3 个、$\alpha=0.10$ 时 9 vs 3 也复现。原书 `Kyphosis.dat`（n=40）本机不可得，用 `gam::kyphosis`（n=81，同一研究）做同构演示：二次优于线性（P=0.005）、三次不优（P=0.218），方向与书中 0.0215/0.3210 一致但数值不可直接比对；`Students.dat` 与完整 `Elections2.dat` 不可得，lasso 用明确标注「教学构造」的 n=80/p=14 模拟演示路径与一倍标准误规则，未冒充书中 −1.638/−0.725/1.387。rpart 在第三层选出 25.75（5/36）而非书中 25.55（8/33），根结点与两层主分裂的计数一致，差异归因于软件先验/切点网格，已写入问题记录。5 张交互图为本课自绘，未复制原书插图。

第12章（历史章，印刷页325–330）原书无数据集、无公式编号、无图，`code/chapter-12.R` 只作两项教学复算：`r2dtable` 生成 11,688 张 2×2 表，边际 5/10/20/50/100 的平均 X² 为 1.125/1.050/1.036/1.007/1.031，接近 df=1 而远离 Pearson 的 rc−1=3；肾结石例子（Charig et al. 1986，非原书数据）分层 OR 2.08/1.23、合并 OR 0.75，Fisher 条件 OR 2.0733/1.2284/0.7487、P 0.1266/0.4786/0.154。原书 11,688 表的 1.00001 依赖当年的表生成方式，无法逐位复现，已如实注明。Fisher 精确检验（1934）、品茶实验（1935）、Mendel P=0.99996 等按原书叙述，未独立核对史学文献。3 张自绘图（时间线、自由度公式、Simpson 悖论）均为教学构造，未复制原书插图。

软件附录（印刷页331–348，表A.1–A.22）按PDF全文转录SAS/Stata/SPSS代码与菜单，`code/appendix.R` 在 R 4.6.0 实跑 R 侧对照：品茶表样本 OR 9、`fisher.test` 条件 MLE 6.4083（95% CI 0.2117–621.93，P=0.4857）、卡方 P=0.1573；9/10 的 Wilson 0.596–0.982、Agresti–Coull 0.574–1.004、Jeffreys 0.6187–0.9890、精确 0.5550–0.9975；政党表 X²=12.5693（df=2，P=0.001865）、标准化残差 3.272/−2.499/−1.032。SAS、Stata、SPSS 本机均未安装，三套代码只作语法对照、未运行；原书附录示例数据多带省略号，不能直接运行。3 张自绘图（参数化编码、调用查找器、数据形状）为本课自绘。

## 阅读与维护

直接打开HTML即可离线阅读。Markdown源稿在 `src/`，离线KaTeX与交互计算在 `assets/`，复用 `../shared/style.css`。修改源稿后可用 `python3 build.py 00 01` 重建当前页面；先保留个人笔记。

进度仅依实际作答或应用反馈调整，页面勾选不写回掌握记录。
