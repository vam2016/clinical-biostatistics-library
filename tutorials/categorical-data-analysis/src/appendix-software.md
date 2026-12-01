# 附录　分类数据分析软件

## 学习目标

读完这一讲，你应该能够：

1. 说出 R、SAS、Stata、SPSS 在分类数据分析中的主要过程/函数；
2. 把本书每一类分析映射到至少两种软件的调用方式；
3. 解释 SAS 中 `PROC FREQ`、`GENMOD`、`LOGISTIC`、`CATMOD`、`GLIMMIX`、`NLMIXED` 的分工；
4. 说明分组计数数据与个体层数据在四种软件中的输入差异（`WEIGHT` / `fweight` / `WEIGHT CASES` / `xtabs`）；
5. 识别因子参数化的三个陷阱：参照类、和为零编码、响应水平顺序；
6. 解释为什么同一模型在不同软件中会给出符号相反或数值不同的系数；
7. 说出精确检验、条件 logistic、GEE、GLMM 在商业软件与 R 中的对应实现；
8. 用 R 复算附录中的二项比例与品茶表例子，并解释精确条件 OR 与样本 OR 的差别；
9. 在跨软件复现时列出至少 6 项核对清单；
10. 判断哪些结果可以跨软件直接比较，哪些必须换算尺度后才能比较。

## 先修检查

这一讲默认你已经学完本书第 1–12 讲，尤其熟悉：

- 第 2 讲的列联表、卡方、优势比、Fisher 精确检验；
- 第 3–5 讲的 GLM、logistic、贝叶斯与 Firth；
- 第 6–7 讲的多分类 logit、对数线性模型；
- 第 8–10 讲的配对、GEE、GLMM；
- 第 11 讲的判别分析、聚类、GAM、lasso。

这一讲不引入新方法，只讨论**同一方法在不同软件中的表达**。若某个方法本身不熟，先回到对应讲次；否则容易把「软件差异」误当成「方法差异」。

---

## 学习定位

本讲对应原书附录，**印刷页 331–348**，PDF 物理页 346–363（偏移 15）。译稿对应 `chapter20.html`。原书附录共 18 页，主体是三套商业软件的代码示例：SAS（表 A.1–A.22）、Stata、SPSS；R 只在 A.1 节作简要介绍。

**本讲的处理方式**：

- R 示例在本机 R 4.6.0 实际运行；输出来自 `code/appendix.R` 这一次运行；
- **SAS、Stata、SPSS 本机均未安装**。本讲中的这三套代码按原书附录转录，只作语法对照，**没有实际运行**；凡涉及具体输出的地方，不冒充运行结果；
- 原书附录没有数据集；表 A.1–A.22 的示例数据大多只给前几行加省略号，不能直接运行；
- 本讲的 3 张图都是**教学构造**：软件调用查找器、因子参数化对照、数据形状对照；不复制原书插图。

> **页码说明**：译稿页眉写「原书第 346–363 页」，这是 PDF 物理页；纸书印刷页是 331–348。本讲引用一律用印刷页。

---

## A.1 R：本书的主语言

原书正文全部用 R 演示，附录只把 R 作为「免费、可扩展」的选项介绍。对自学者，R 的优势是：

- 所有方法都有开源实现，能直接看到算法；
- 图形与模拟可以复现；
- 教材、论文、软件包之间的术语可以逐层对照。

原书提到的 R 资源包括：

- R 官网 `www.r-project.org`：下载与文档；
- Laura Thompson 为 Agresti (2013) 更进阶教材编写的手册；
- Bilder 与 Loughin (2015)、Kateri (2014) 的分类数据专著；
- 本书配套网站 `www.stat.ufl.edu/~aa/cda/cda.html`。

本教程实际用到的 R 包与讲次对应如下（安装情况以各讲记录为准）：

| 任务 | 主要包/函数 | 讲次 |
|---|---|---|
| 列联表、卡方、Fisher、McNemar | `stats::chisq.test`、`fisher.test`、`mcnemar.test`、`prop.test`、`binom.test` | 2、5、8 |
| 对数线性模型 | `stats::loglin`、`glm(..., family = poisson)` | 7 |
| 二分类与计数 GLM | `stats::glm` | 3–4 |
| 名义/有序多分类 | `nnet::multinom`、`MASS::polr`、`ordinal::clm`、`clmm` | 6、10 |
| GEE | `geepack::geeglm`、`gee::gee`、`multgee` | 9 |
| GLMM | `lme4::glmer`、`ordinal::clmm` | 10 |
| 判别、树、聚类、GAM、lasso | `MASS::lda`、`rpart`、`hclust`、`gam`、`glmnet` | 11 |
| 贝叶斯与惩罚似然 | `MCMCpack`、`brglm2`、`logistf` | 5 |
| 精确条件 logistic | `logistf`、`elrm`（本教程未安装） | 5、8 |

**R 的局限**：精确检验的某些推广、复杂条件 logistic 的大规模计算，商业软件（如 StatXact、LogXact）或专门包更成熟；R 的因子参数化默认也与 SAS/SPSS 不同（见 A.2.4）。

---

## A.2 SAS：过程驱动

### A.2.1 主要过程

原书列出七个核心 PROC：

| PROC | 用途 | 对应本书 |
|---|---|---|
| `FREQ` | 列联表、卡方、关联度量、精确检验、McNemar、kappa | 2、5、8 |
| `GENMOD` | GLM、累积 logit、对数线性、GEE | 3–4、6–7、9 |
| `LOGISTIC` | 二分类 logistic、累积 logit、基线类别 logit、条件 logistic | 3–6、8 |
| `PROBIT` | probit 模型 | 3 |
| `CATMOD` | 分类数据的边际模型、加权最小二乘 | 8 |
| `GLIMMIX` | 广义线性混合模型 | 10 |
| `NLMIXED` | 非线性混合模型、GLMM | 10 |

第 11 章还用到：

- `PROC DISCRIM`：判别分析；
- `PROC HPSPLIT`：分类树；
- `PROC DISTANCE` + `PROC CLUSTER`：距离与聚类；
- `PROC GAM`：广义加法模型；
- `PROC HPGENSELECT`：高维惩罚回归（含 lasso）。

### A.2.2 语法要点

- 所有 SAS 语句以**分号**结尾；
- 数据跟在 `DATALINES;` 之后，每个个体一行；若 `INPUT` 以 `@@` 结尾，则一行可含多个观测；
- 字符变量在 `INPUT` 中要加 `$`；
- `PROC FREQ` 的 `TABLES` 默认按字母数字排序；要按数据出现顺序，用 `ORDER=DATA`；
- 分组计数数据必须用 `WEIGHT count;`；个体层数据不用；
- `CLASS` 声明分类因子；`MODEL` 写线性预测量；
- `DIST=` 指定分布，`LINK=` 指定链接；
- `TYPE3` 给每个效应的似然比检验，`LRCI` 给轮廓似然置信区间；
- `DESCENDING` 把响应水平顺序颠倒，从而改变 logit 的符号。

### A.2.3 表 A.1–A.22 索引

原书用 22 张表覆盖全书方法。下表按「表号—分析—关键选项—对应本书」整理；完整代码见原书印刷页 332–342。

| 表 | 分析 | 关键选项 | 本书 |
|---|---|---|---|
| A.1 | 单个比例的检验与置信区间 | `BINOMIAL(WILSON AC JEFFREYS)`、`EXACT BINOMIAL` | 2 |
| A.2 | 列联表卡方、关联度量、残差 | `CHISQ EXPECTED MEASURES CMH1`；`GENMOD` 泊松 | 2、7 |
| A.3 | Fisher 精确检验、OR 置信区间 | `EXACT FISHER OR` | 2 |
| A.4 | 泊松与负二项回归 | `DIST=POI/NEGBIN`、`LINK=LOG`、`LRCI TYPE3` | 3–4 |
| A.5 | 分组数据的线性概率与 logistic | `DIST=BIN`、`LINK=IDENTITY/LOGIT` | 3 |
| A.6 | logistic、预测概率、ROC、GAM | `DESCENDING`、`OUTPUT`、`PLOTS=ALL/ROC`、`PROC GAM` | 3–4、11 |
| A.7 | 分组调查数据的 logistic | `AGGREGATE SCALE=NONE`、`CLPARM=BOTH` | 4 |
| A.8 | 贝叶斯与 Firth 惩罚似然 | `BAYES`、`FIRTH` | 5 |
| A.9 | 基线类别 logit | `LINK=GLOGIT` | 6 |
| A.10 | 累积 logit、非比例优势 | `DIST=MULTINOMIAL LINK=CLOGIT`、`UNEQUALSLOPES` | 6 |
| A.11 | 对数线性模型 \((AC, AM, CM)\) | `CLASS` + 泊松 `MODEL` | 7 |
| A.12 | 线性—线性关联 | `assoc = u*v`、`DIST=POI` | 7 |
| A.13 | McNemar、kappa、比例差 | `AGREE`、`EXACT MCNEM`、`CATMOD` | 8 |
| A.14 | 相关二项比例差（GEE） | `REPEATED`、`LINK=IDENTITY` | 8–9 |
| A.15 | 名义边际齐性 | `CATMOD`、`RESPONSE MARGINALS`、`REPEATED TIME 2` | 8 |
| A.16 | 有序边际的累积 logit GEE | `DIST=MULTINOMIAL LINK=CUMULOGIT`、`REPEATED` | 8–9 |
| A.17 | 方阵列联表的 QI/QS/对称 | `qi` 因子；`above/trials` + `NOINT` | 8 |
| A.18 | Bradley–Terry 模型 | 人造变量 + `NOINT` | 8 |
| A.19 | 堕胎意见：GEE 与 GLMM | `REPEATED`；`GLIMMIX` + `RANDOM INTERCEPT` | 9–10 |
| A.20 | 失眠数据：GEE 与 GLMM | `CUMULOGIT` + `REPEATED`；`GLIMMIX` | 9–10 |
| A.21 | 篮球罚球：NLMIXED | `RANDOM u ~ NORMAL(0, sigma*sigma)` | 10 |
| A.22 | 判别分析 | `PROC DISCRIM`、`PRIORS PROP/EQUAL`、`CROSSVALIDATE` | 11 |

### A.2.4 参数化：最容易出错的地方

原书专门用一段提醒：

- 在 `PROC GENMOD` 中，`CLASS` 因子的**最后一个类别**参数固定为 0（即默认以最后类为参照，类似 R 的 `contr.treatment`）；
- 在 `PROC LOGISTIC` 中，`CLASS` 因子默认使用**和为零编码**（`(1, -1)`），即各水平参数之和为 0；
- `PARAM=REF` 让 `LOGISTIC` 改用 `(1, 0)` 指示变量，默认以最后类为参照；
- `REF=FIRST` 把第一类设为参照；
- 响应变量的水平顺序由字母数字排序决定，`DESCENDING` 反转；这会让 logit 的符号整体变号。

这意味着：**同一个模型、同一份数据，`GENMOD` 与 `LOGISTIC` 的截距和因子系数可能不同，但拟合值、OR、似然完全相同**。跨软件比较时，先比较拟合值或 OR，再比较系数；不要直接比较截距。

<div class="viz" id="viz-par" data-viz>
<div class="viz-head"><p class="viz-title">图 A.1　三水平因子的两种参数化</p><p class="viz-sub">教学构造。以水平 A、B、C 为例，切换编码方案，查看设计矩阵与系数含义。R 的 <code>contr.treatment</code> 与 SAS <code>PARAM=REF</code> 同属参照类编码；SAS <code>LOGISTIC</code> 默认是和为零编码。具体列名随软件排序变化。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="par-scheme">编码方案</label><select id="par-scheme"><option value="ref" selected>参照类编码（R treatment / SAS REF）</option><option value="sum">和为零编码（SAS LOGISTIC 默认）</option></select></div>
</div><div id="par-table"></div>
<div class="viz-readout" id="par-read" aria-live="polite"></div>
</div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-par');
    if(!host) return;
    var schemes={
      ref:{
        cols:['(Intercept)','B','C'],
        rows:[['A',1,0,0],['B',1,1,0],['C',1,0,1]],
        text:'截距 = 水平 A 的均值；B 系数 = B − A；C 系数 = C − A。参照类是 A。'
      },
      sum:{
        cols:['(Intercept)','B','C'],
        rows:[['A',1,1,0],['B',1,0,1],['C',1,-1,-1]],
        text:'截距 = 三水平总均值；B 系数 = B − 总均值；C 系数 = C − 总均值。三个水平的参数之和为 0。'
      }
    };
    function draw(){
      var key=document.getElementById('par-scheme').value;
      var s=schemes[key];
      var html='<table style="width:100%;border-collapse:collapse;font-size:13px">';
      html+='<thead><tr><th style="text-align:left;padding:6px;border-bottom:1px solid var(--line-strong)">水平</th>';
      s.cols.forEach(function(c){html+='<th style="text-align:right;padding:6px;border-bottom:1px solid var(--line-strong)">'+c+'</th>';});
      html+='</tr></thead><tbody>';
      s.rows.forEach(function(r){
        html+='<tr><td style="padding:6px;border-bottom:1px solid var(--line)"><strong>'+r[0]+'</strong></td>';
        r.slice(1).forEach(function(v){html+='<td style="text-align:right;padding:6px;border-bottom:1px solid var(--line)">'+v+'</td>';});
        html+='</tr>';
      });
      html+='</tbody></table>';
      document.getElementById('par-table').innerHTML=html;
      document.getElementById('par-read').innerHTML='<p>'+s.text+'</p><p>若换一种编码，截距与系数会变，但<b>拟合值、OR、似然不变</b>。跨软件比较应先对齐拟合值或 OR。</p>';
    }
    host.__redraw=draw;
    document.getElementById('par-scheme').addEventListener('change',draw);
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>

### A.2.5 三段示例

**单个比例的置信区间（表 A.1）**：

```sas
data clinical;
input response $ count;
datalines;
no 1
yes 9
;
proc freq data=clinical; weight count;
tables response / binomial(wilson ac jeffreys) alpha=.05;
proc freq data=clinical; weight count; exact binomial;
tables response / binomial(P=0.4);
```

WILSON 是得分检验反演区间，AC 是 Agresti–Coull 调整区间，JEFFREYS 是 Beta 后验区间。三者在小样本下都比 Wald 区间稳。

**列联表与对数线性（表 A.2）**：

```sas
proc freq order=data; weight count;
tables gender*party / chisq expected measures cmh1;
proc genmod order=data;
class gender party;
model count = gender party / dist=poi link=log residuals;
```

第一段是卡方与关联度量；第二段把独立性模型写成泊松对数线性模型。两者检验统计量相同，但后者给出残差与可扩展的模型框架。

**GEE 与 GLMM（表 A.19）**：

```sas
proc genmod descending;
class case question;
model response = gender question / dist=bin link=logit type3;
repeated subject=case / type=exch corrw;

proc glimmix method=quad(qpoints=1000) data=abortion;
class question case;
model response = question gender / dist=binomial link=logit solution;
random intercept / subject=case;
```

`REPEATED` 给总体平均（GEE）估计；`GLIMMIX` 的 `RANDOM INTERCEPT` 给条件（个体特定）估计。两者回答不同问题，系数不可直接互换。

---

## A.3 Stata：命令驱动

Stata 的函数名区分大小写；用 `help glm` 查帮助。除命令行外，也可用 `Statistics` 菜单。15 版起支持 `bayes:` 前缀。

| 任务 | 命令 | 说明 |
|---|---|---|
| 比例 CI 与检验 | `cii proportions 10 9, wilson`；`prtesti 10 0.90 0.50` | `wilson`/`wald`/`agresti`/`jeffreys` |
| 列联表 | `tab x y, row expected chi2 exact` | `row` 行百分比；`exact` Fisher |
| 录入格计数 | `tabi 495 272 590 \ 330 265 498, row expected chi2 exact` | 反斜杠分行 |
| 调整残差 | `ssc install tab_chi`；`tabchii ..., adjust` | 需额外安装 |
| OR 置信区间 | `csi 3 1 1 3, or woolf` | Woolf 区间 |
| GLM | `glm y x, family(binomial) link(logit)` | `identity`/`probit` 换链接 |
| logistic | `logit y x1 x2 x3`；`logistic y x1 x2 x3` | 后者直接给 OR |
| 分组计数 | `logit y x1 x2 [fweight = count]` | `fweight` 频数权重 |
| LR 检验 | `estimates store full`；`lrtest full` | 先存全模型 |
| 轮廓似然 CI | `pllf` | profile likelihood |
| Wald 检验 | `test x1` | |
| 贝叶斯 | `bayes, normalprior(10): logit y x1 x2` | 15 版起 |
| 条件 logistic | `clogit y x1, group(x2)` | 对 x2 取条件 |
| 多项 logit | `mlogit y x1 x2, base(3)` | 基线类别 3 |
| 累积 logit | `ologit y x1 x2` | 潜变量参数化 (6.6) |
| 对数线性 | `glm count i.x i.y i.z i.x#i.y, family(poisson) link(log)` | `i.` 因子 |
| McNemar | `mcc y1 y2`；`mcci 227 132 107 678` | 个体/汇总 |
| GEE | `xtgee response gender i.situation, family(binomial) link(logit) corr(exchangeable)` | |
| GLMM | `melogit response gender i.situation || person: intpoints(100)` | 求积点 |
| 判别 | `discrim lda width color, group(y) priors(proportional) lootable` | 留一 CV 表 |
| 聚类 | `cluster averagelinkage e1-e10, measure(matching)`；`cluster dendrogram` | 简单匹配 |

**参数化提醒**：Stata 的 `ologit` 使用潜变量参数化，系数符号与 R 的 `MASS::polr` 可能相反（取决于阈值的参数化）；比较时看拟合概率或 OR，不要只看系数。`mlogit` 的 `base(3)` 指定基线类别；R 的 `nnet::multinom` 默认以第一类为基线。

---

## A.4 SPSS：菜单驱动

SPSS 的结构是「数据编辑器 + Analyze 菜单 + 对话框」。原书强调两件事：

1. 在 Variable View 中检查变量类型：定量变量应为 `NUMERIC`/`SCALE`，分类变量应为 `STRING`/`NOMINAL` 或 `ORDINAL`；不要把本应 `SCALE` 的变量误标为 `NOMINAL`。
2. 分组计数数据要用 `Data → Weight Cases` 按计数变量加权。

| 任务 | 菜单路径 | 关键选项 |
|---|---|---|
| 列联表、卡方、Fisher | `Analyze → Descriptive Statistics → Crosstabs` | `Statistics → Chi-square`；`Exact → Exact`；`Cells → Adjusted standardized` |
| 2×2 的 OR | `Crosstabs → Statistics → Risk` | 输出 OR 与 CI |
| 加权个案 | `Data → Weight Cases` | 选计数变量 |
| GLM / logistic | `Analyze → Generalized Linear Models → Generalized Linear Models` | Binary response；Response 可选 events/trials |
| 二元 logistic | `Analyze → Regression → Binary Logistic` | `Categorical` 定义分类协变量；`Method` 逐步；`Save` 预测；`Options` CI |
| 多项 logit | `Analyze → Regression → Multinomial Logistic` | 基线类别 logit |
| 累积 logit | `Analyze → Regression → Ordinal` | 潜变量参数化；也可在 GENLIN 中 |
| 对数线性 | `Analyze → Loglinear → General` | 默认饱和；`Model → Custom` 选非饱和 |
| McNemar | `Analyze → Nonparametric Tests` | 相关样本 |
| kappa | `Crosstabs → Statistics → Kappa` | |
| GEE | `Analyze → Generalized Linear Models → Generalized Estimating Equations` | 指定分布、链接、subject |
| 判别 | `Analyze → Classify → Discriminant` | 组别与解释变量 |
| 层次聚类 | `Analyze → Classify → Hierarchical Cluster` | |
| 分类树 | `Decision Trees` 模块 | |

**版本提醒**：SPSS 的菜单名称与对话框在不同版本中会变（例如 `Nonparametric Tests` 在旧版是 `Analyze → Nonparametric Tests → 2 Related Samples`）。原书给的是 2019 年前后的界面；照做时以本机版本为准。

---

## A.5 软件调用查找器

同一个分析，在四种软件里的「入口」不同：R 是函数，SAS 是 PROC + 选项，Stata 是命令 + 选项，SPSS 是菜单 + 对话框。下图按任务查四种写法。

<div class="viz" id="viz-callmap" data-viz>
<div class="viz-head"><p class="viz-title">图 A.2　同一分析在四种软件中的入口</p><p class="viz-sub">教学整理。R 列为本书实际使用的函数；SAS/Stata/SPSS 列按原书附录转录，本机未安装、未运行。SPSS 的菜单名随版本变化，标「—」表示附录未列。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="cm-task">分析任务</label><select id="cm-task">
<option value="binom" selected>单个比例：检验与置信区间</option>
<option value="chisq">列联表：卡方与关联度量</option>
<option value="fisher">2×2 表：Fisher 精确检验</option>
<option value="logistic">二分类 logistic 回归</option>
<option value="ordinal">有序反应：累积 logit</option>
<option value="loglinear">多维列联表：对数线性模型</option>
<option value="mcnemar">配对二元：McNemar</option>
<option value="gee">聚类数据：GEE</option>
<option value="glmm">聚类数据：GLMM</option>
<option value="lda">判别分析</option>
<option value="cluster">聚类分析</option>
</select></div>
</div><div id="cm-cards" style="display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:10px"></div>
<div class="viz-readout" id="cm-read" aria-live="polite"></div>
</div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-callmap');
    if(!host) return;
    var d={
      binom:{r:'binom.test(9, 10)\nprop.test(9, 10, correct = FALSE)',sas:'proc freq;\n tables response / binomial(wilson ac jeffreys);',stata:'cii proportions 10 9, wilson\nprtesti 10 0.90 0.50',spss:'—（附录未列比例 CI 路径）',tip:'区间方法必须报告；Wald 在小样本下不稳。'},
      chisq:{r:'chisq.test(tab)',sas:'proc freq;\n tables gender*party / chisq expected measures;',stata:'tab x y, row expected chi2 exact',spss:'Analyze → Descriptive Statistics → Crosstabs → Statistics',tip:'分组计数要先按 count 加权。'},
      fisher:{r:'fisher.test(tab)',sas:'exact fisher or / alpha=.05;',stata:'tab x y, exact',spss:'Crosstabs → Exact → Exact',tip:'精确条件 OR 与样本 OR 可能不同。'},
      logistic:{r:'glm(y ~ x1 + x2, family = binomial)',sas:'proc logistic descending;\n model y = x1 x2;',stata:'logit y x1 x2\nlogistic y x1 x2',spss:'Analyze → Regression → Binary Logistic',tip:'DESCENDING / 事件水平决定符号。'},
      ordinal:{r:'MASS::polr(y ~ x, method = "logistic")',sas:'proc genmod;\n model y = x / dist=multinomial link=clogit;',stata:'ologit y x',spss:'Analyze → Regression → Ordinal',tip:'比例优势假设要检验；参数化可能不同。'},
      loglinear:{r:'glm(count ~ a*c + b*c, family = poisson)',sas:'proc genmod;\n class a b c;\n model count = a b c a*b / dist=poi link=log;',stata:'glm count i.a i.b i.c i.a#i.b, family(poisson) link(log)',spss:'Analyze → Loglinear → General',tip:'默认饱和模型；要手动选非饱和模型。'},
      mcnemar:{r:'mcnemar.test(tab)',sas:'proc freq;\n tables taxes*living / agree;\n exact mcnem;',stata:'mcc y1 y2\nmcci 227 132 107 678',spss:'Analyze → Nonparametric Tests → Related Samples',tip:'配对表与个体数据给出同一检验。'},
      gee:{r:'geepack::geeglm(y ~ x, id = person,\n family = binomial, corstr = "exchangeable")',sas:'proc genmod;\n repeated subject=person / type=exch corrw;',stata:'xtgee y x, family(binomial) link(logit) corr(exchangeable)',spss:'Analyze → Generalized Linear Models → Generalized Estimating Equations',tip:'GEE 估总体平均效应；用稳健 SE。'},
      glmm:{r:'lme4::glmer(y ~ x + (1 | person), family = binomial)',sas:'proc glimmix;\n model y = x / dist=binomial solution;\n random intercept / subject=person;',stata:'melogit y x || person: intpoints(100)',spss:'—（附录未列）',tip:'GLMM 估条件效应；系数通常比 GEE 大。'},
      lda:{r:'MASS::lda(y ~ width + color)',sas:'proc discrim crossvalidate;\n priors prop; class y;\n var width color;',stata:'discrim lda width color, group(y) priors(proportional) lootable',spss:'Analyze → Classify → Discriminant',tip:'先验与交叉验证选项要一致。'},
      cluster:{r:'hclust(dist(x, method = "manhattan"), method = "average")',sas:'proc distance ...;\n proc cluster ...;',stata:'cluster averagelinkage e1-e10, measure(matching)',spss:'Analyze → Classify → Hierarchical Cluster',tip:'距离度量与连接方法要一致。'}
    };
    var names=[['R','var(--series-1)'],['SAS','var(--series-2)'],['Stata','var(--series-3)'],['SPSS','var(--series-4)']];
    function draw(){
      var key=document.getElementById('cm-task').value, o=d[key];
      var vals=[o.r,o.sas,o.stata,o.spss];
      var html='';
      names.forEach(function(nm,i){
        html+='<div style="border:1px solid var(--line);border-radius:10px;padding:10px;background:var(--surface-2)">';
        html+='<div style="font-weight:700;color:'+nm[1]+';margin-bottom:6px">'+nm[0]+'</div>';
        html+='<pre style="margin:0;white-space:pre-wrap;font-size:12px;line-height:1.5;color:var(--ink)">'+vals[i]+'</pre>';
        html+='</div>';
      });
      document.getElementById('cm-cards').innerHTML=html;
      document.getElementById('cm-read').innerHTML='<p><strong>共同点：</strong>'+o.tip+'</p><p><strong>差异：</strong>R 的函数直接返回估计；SAS 通过 PROC/选项控制输出；Stata 的 <code>logit</code> 与 <code>logistic</code> 分别给系数与 OR；SPSS 通过对话框勾选。跨软件比较前先对齐分布、链接、参照类与数据形状。</p>';
    }
    host.__redraw=draw;
    document.getElementById('cm-task').addEventListener('change',draw);
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>

## A.6 跨软件对照总表

下表把本书的核心任务映射到四种软件。R 列的函数在本教程中实际使用；SAS/Stata/SPSS 列按原书附录转录，**未在本机运行**。

| 任务 | R | SAS | Stata | SPSS |
|---|---|---|---|---|
| 列联表卡方 | `chisq.test(tab)` | `PROC FREQ` + `CHISQ` | `tab x y, chi2` | `Crosstabs → Chi-square` |
| Fisher 精确 | `fisher.test(tab)` | `EXACT FISHER` | `tab x y, exact` | `Crosstabs → Exact` |
| logistic | `glm(y ~ x, family = binomial)` | `PROC LOGISTIC` / `GENMOD` | `logit` / `logistic` | `Binary Logistic` |
| 累积 logit | `MASS::polr` / `ordinal::clm` | `LINK=CLOGIT` | `ologit` | `Ordinal` |
| 多项 logit | `nnet::multinom` | `LINK=GLOGIT` | `mlogit` | `Multinomial Logistic` |
| 对数线性 | `loglin` / `glm(poisson)` | `PROC GENMOD` | `glm ..., family(poisson)` | `Loglinear → General` |
| McNemar | `mcnemar.test` | `AGREE` / `EXACT MCNEM` | `mcc` / `mcci` | `Nonparametric Tests` |
| GEE | `geepack::geeglm` | `REPEATED` | `xtgee` | `Generalized Estimating Equations` |
| GLMM | `lme4::glmer` | `GLIMMIX` / `NLMIXED` | `melogit` | 附录未列 |
| 判别分析 | `MASS::lda` | `PROC DISCRIM` | `discrim` | `Discriminant` |
| 聚类 | `hclust` | `PROC DISTANCE` + `CLUSTER` | `cluster` | `Hierarchical Cluster` |
| GAM | `gam::gam` | `PROC GAM` | 附录未列 | 附录未列 |
| lasso | `glmnet::cv.glmnet` | `PROC HPGENSELECT` | 附录未列 | 附录未列 |
| 分类树 | `rpart::rpart` | `PROC HPSPLIT` | 附录未列 | `Decision Trees` |

**读法**：先找任务，再确认「同一估计目标」。例如 GEE 与 GLMM 都在表里，但一个是总体平均、一个是条件效应；跨软件对照不能把两列的系数直接相等。

---

## A.7 数据形状：分组计数 vs 个体记录

附录反复提醒：教材示例常以列联表输入，真实数据常以个体记录存放。四种软件的处理方式不同：

- **SAS**：分组数据用 `WEIGHT count;`；个体数据不用。
- **Stata**：分组数据用 `[fweight = count]`；个体数据不用。
- **SPSS**：`Data → Weight Cases`，按计数变量加权。
- **R**：分组数据可用 `xtabs(count ~ row + col, data = d)` 或 `table()`；个体数据可直接 `table(d$row, d$col)`；也可用 `expandRows()` 展开。

<div class="viz" id="viz-shape" data-viz>
<div class="viz-head"><p class="viz-title">图 A.3　同一份品茶数据的两种形状</p><p class="viz-sub">教学构造，数据为原书表 2.7 的品茶实验（3、1、1、3）。切换「分组计数」与「个体记录」，观察四种软件如何加权/展开。分组计数不是「另一个数据集」，只是同一信息的紧凑写法。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="shape-view">数据形状</label><select id="shape-view"><option value="grouped" selected>分组计数（4 行）</option><option value="long">个体记录（8 行）</option></select></div>
</div><div id="shape-table"></div>
<div class="viz-readout" id="shape-read" aria-live="polite"></div>
</div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-shape');
    if(!host) return;
    var grouped=[['先茶', '猜茶', 3],['先茶', '猜奶', 1],['先奶', '猜茶', 1],['先奶', '猜奶', 3]];
    var long=[];
    grouped.forEach(function(r){
      for(var i=0;i<r[2];i++) long.push([r[0],r[1]]);
    });
    function draw(){
      var v=document.getElementById('shape-view').value;
      var html='<table style="width:100%;border-collapse:collapse;font-size:13px">';
      if(v==='grouped'){
        html+='<thead><tr><th style="text-align:left;padding:6px;border-bottom:1px solid var(--line-strong)">倒序</th><th style="text-align:left;padding:6px;border-bottom:1px solid var(--line-strong)">猜测</th><th style="text-align:right;padding:6px;border-bottom:1px solid var(--line-strong)">count</th></tr></thead><tbody>';
        grouped.forEach(function(r){
          html+='<tr><td style="padding:6px;border-bottom:1px solid var(--line)">'+r[0]+'</td><td style="padding:6px;border-bottom:1px solid var(--line)">'+r[1]+'</td><td style="text-align:right;padding:6px;border-bottom:1px solid var(--line)">'+r[2]+'</td></tr>';
        });
        html+='</tbody></table>';
      } else {
        html+='<thead><tr><th style="text-align:left;padding:6px;border-bottom:1px solid var(--line-strong)">#</th><th style="text-align:left;padding:6px;border-bottom:1px solid var(--line-strong)">倒序</th><th style="text-align:left;padding:6px;border-bottom:1px solid var(--line-strong)">猜测</th></tr></thead><tbody>';
        long.forEach(function(r,i){
          html+='<tr><td style="padding:6px;border-bottom:1px solid var(--line)">'+(i+1)+'</td><td style="padding:6px;border-bottom:1px solid var(--line)">'+r[0]+'</td><td style="padding:6px;border-bottom:1px solid var(--line)">'+r[1]+'</td></tr>';
        });
        html+='</tbody></table>';
      }
      document.getElementById('shape-table').innerHTML=html;
      document.getElementById('shape-read').innerHTML=
        '<p>分组计数：SAS <code>WEIGHT count;</code>；Stata <code>[fweight = count]</code>；SPSS <code>Data → Weight Cases</code>；R <code>xtabs(count ~ poured + guess)</code>。</p>'+
        '<p>个体记录：四种软件都直接按行分析；R 可先 <code>table()</code> 再检验。两种形状给出同一张 2×2 表与同一个 Fisher 检验。</p>';
    }
    host.__redraw=draw;
    document.getElementById('shape-view').addEventListener('change',draw);
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>

---

## A.8 案例：分茶实验，四种软件

原书表 2.7 的品茶数据：

| 倒序 \ 猜测 | 猜「先茶」 | 猜「先奶」 |
|---|---:|---:|
| 先茶 | 3 | 1 |
| 先奶 | 1 | 3 |

**R 实际运行**（`code/appendix.R`）：

```r
tea <- matrix(c(3, 1, 1, 3), 2, byrow = TRUE)
fisher.test(tea)
chisq.test(tea, correct = FALSE)
```

本机输出：

- Fisher 精确检验：样本 OR = 9；**条件 MLE OR = 6.4083**；95% CI = [0.2117, 621.93]；P = 0.4857。
- 卡方（无连续性校正）：\(X^2 = 2\)，df = 1，P = 0.1573。

**SAS**（原书表 A.3）：

```sas
data fisher;
input poured guess count @@;
datalines;
1 1 3  1 2 1  2 1 1  2 2 3
;
proc freq;
weight count;
tables poured*guess / measures;
exact fisher or / alpha=.05;
```

**Stata**：

```stata
tabi 3 1 \ 1 3, exact
csi 3 1 1 3, or woolf
```

**SPSS**：

`Analyze → Descriptive Statistics → Crosstabs`，行、列分别放倒序与猜测；`Statistics → Risk` 给 OR，`Exact → Exact` 给 Fisher 精确检验。

**关键教学点**：为什么 R 的 `fisher.test` 报 6.408，而样本 OR 是 9？

- 样本 OR 是 \(ad/bc = (3\times3)/(1\times1)=9\)；
- Fisher 精确检验在固定边际下计算，条件似然对 OR 的估计不是简单的 \(ad/bc\)，而是**条件 MLE**；它还依赖边际。
- `fisher.test` 默认报告条件 MLE 与精确 CI；SAS 的 `EXACT FISHER OR` 也会同时给样本 OR 与精确区间，输出标签要看清。

这不是软件错误，而是**估计目标不同**。跨软件比较时，先确认对方报的是样本 OR、条件 MLE，还是校正后的 OR。

**二项比例的四种区间（表 A.1 的对应）**：

R 的本机结果（9/10）：

| 方法 | 95% 区间 | R 调用 |
|---|---|---|
| Wald（正态近似） | 0.714–1.086（上限超过 1） | 手算 |
| Wilson 得分 | 0.596–0.982 | `prop.test(9, 10, correct = FALSE)` |
| Agresti–Coull | 0.574–1.004（截断到 1） | 手算 |
| Jeffreys | 0.619–0.989 | `qbeta(c(.025,.975), 9.5, 1.5)` |
| 精确 Clopper–Pearson | 0.555–0.997 | `binom.test(9, 10)` |

SAS 用 `BINOMIAL(WILSON AC JEFFREYS)` 一次给出前三种；Stata 用 `cii proportions 10 9, wilson` 等切换。**四种区间在小样本下不同，报告时必须写清方法**。

---

## 原书问题记录

1. **页码**：译稿页眉写「原书第 346–363 页」，这是 PDF 物理页；纸书印刷页是 331–348。本讲引用印刷页。
2. **表 A.1 的公式 OCR**：译稿把 `H0: π = 0.4` 排成 `$H _ { 0 } ; \pi = 0 . 4 )$`，分号与右括号是排版噪声；SAS 代码里实际是 `P = 0.4`。
3. **表 A.2 的 `...`**：原书数据行用省略号省略，不能直接运行；本讲只引用代码结构，不假装跑过。
4. **表 A.6 的 `PROC GAM`**：GAM 代码与 logistic 代码放在同一 ODS 块里；`model y (event='1')` 的写法依赖 SAS 版本，照抄前先查本机文档。
5. **表 A.9 的 `PROC MDC`**：正文提到 `PROC MDC` 可拟合多项离散选择模型，但没有给示例；本讲不补写未验证的代码。
6. **表 A.19 的双重用途**：A.19 同时演示 GEE 与 GLMM（堕胎数据）；正文说「表 A.19 用 GLIMMIX」，指的是同表下半段。读表时注意分段。
7. **`qpoints =` 缺失值**：正文「设定求积点的个数（例如 qpoints = ）」在 PDF 中数值缺失；A.19 的代码给的是 `qpoints=1000`，A.20 是 `qpoints=50`。
8. **`PROC PROBIT` 无示例**：附录把 `PROBIT` 列为主要过程，但没有给代码；本讲只列名，不编示例。
9. **SPSS 菜单版本差异**：原书给的是 2019 年前后的界面；`Nonparametric Tests`、`Generalized Linear Models` 等路径在新版本中可能改名。照做时以本机版本为准。
10. **精确条件 OR 未解释**：附录表 A.3 用 `EXACT FISHER OR`，但没有说明样本 OR 与条件 MLE 的差别；本讲在 A.8 补了这一点，并标注为教学补充。
11. **R 部分过短**：A.1 只给资源链接，没有 R 代码；本教程的 R 示例来自正文各讲与 `code/appendix.R`，不是附录原文。
12. **非 R 代码未运行**：SAS、Stata、SPSS 三套代码按原书转录，本机未安装这些软件；凡涉及输出的比较，只用 R 实跑结果与代码语义，不冒充其他软件输出。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 A.1　过程分工</div>
<p>对下列任务，各选一个最合适的 SAS PROC，并说明为什么： (a) 2×2 表的 Fisher 精确检验；(b) 有序反应的累积 logit；(c) 聚类数据的 GEE；(d) 含随机截距的 GLMM。</p>
<details><summary>展开答案</summary>
<div><p>(a) `PROC FREQ` + `EXACT FISHER`：列联表与精确检验是 FREQ 的核心功能。 (b) `PROC LOGISTIC`（默认多分类时拟合累积 logit）或 `PROC GENMOD`（`DIST=MULTINOMIAL LINK=CLOGIT`）。 (c) `PROC GENMOD` + `REPEATED`。 (d) `PROC GLIMMIX`（或 `PROC NLMIXED`）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 A.2　参数化换算</div>
<p>某三水平因子 A、B、C 的组均值为 10、12、14。分别写出参照类编码（以 C 为参照）与和为零编码下的截距和两个系数。</p>
<details><summary>展开答案</summary>
<div><p>参照类编码（C 为参照）：截距 = A 的均值 = 10；B 系数 = 12−10 = 2；C 系数 = 14−10 = 4（若软件以 A 为参照；若以 C 为参照，则截距 = 14，A 系数 = −4，B 系数 = −2）。和为零编码：截距 = 总均值 = 12；B 系数 = 12−12 = 0；C 系数 = 14−12 = 2；A 的系数为 −2（由和为零约束得到）。关键是先确认参照类，再写系数。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 A.3　分组数据</div>
<p>一份数据有变量 `count`、`x`、`y`（y 为 0/1）。分别写出 SAS、Stata、SPSS、R 中把它按分组计数处理的语句。</p>
<details><summary>展开答案</summary>
<div><p>SAS：`weight count;`。Stata：`[fweight = count]`。SPSS：`Data → Weight Cases`，按 `count` 加权。R：`xtabs(count ~ x + y, data = d)`，或 `glm(cbind(success, failure) ~ x, family = binomial)`（若已分成成功/失败两列）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 A.4　区间方法</div>
<p>9/10 的四种 95% 区间中，哪一种最宽？哪一种在 \(p\) 接近 1 时可能超过 1？报告时应注意什么？</p>
<details><summary>展开答案</summary>
<div><p>精确 Clopper–Pearson 通常最宽（0.555–0.997）；Wald 与 Agresti–Coull 的上限可能超过 1（本例 AC 为 1.004），需截断或改用变换尺度。报告时必须写明区间方法；小样本下不要默认 Wald。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 A.5　样本 OR 与条件 OR</div>
<p>品茶表的样本 OR 是 9，`fisher.test` 报 6.408。解释两者为什么不同，并说明何时应报告哪一个。</p>
<details><summary>展开答案</summary>
<div><p>样本 OR = ad/bc = 9，是未约束的 plug-in 估计；Fisher 精确检验在固定行、列边际下计算，条件似然对 OR 的估计是条件 MLE，受边际约束影响，故为 6.408。若研究设计固定边际（如配对/回顾性设计）或需要精确推断，报告条件 MLE；若只描述样本关联，报告样本 OR，但两者不能混用。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 A.6　Stata 与 R 的有序 logit</div>
<p>Stata `ologit y x` 与 R `MASS::polr(y ~ x)` 都拟合比例优势模型，但系数符号可能相反。为什么？比较时应该看什么？</p>
<details><summary>展开答案</summary>
<div><p>两者对潜变量与阈值的参数化不同：Stata 的 `ologit` 常把线性预测量写成 \(x\beta\) 并配 cutpoints，R 的 `polr` 可能把系数定义为使累积概率随 x 增加而增加的方向；符号取决于软件对「更高类别」的定义。比较时应看拟合概率、OR（取指数并统一方向）或对数似然，不要直接比较系数符号。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 A.7　GEE 还是 GLMM</div>
<p>研究问题是「戒烟项目在整个人群中的平均效果」。应选 GEE 还是 GLMM？写出 SAS 与 R 的对应语句，并说明系数含义。</p>
<details><summary>展开答案</summary>
<div><p>选 GEE，因为目标是总体平均（population-averaged）效应。SAS：`PROC GENMOD` + `REPEATED SUBJECT=person / TYPE=EXCH`；R：`geepack::geeglm(y ~ treat, id = person, family = binomial, corstr = "exchangeable")`。系数是边际 logit 效应；若用 GLMM（`GLIMMIX`/`glmer`），系数是条件/个体特定效应，通常绝对值更大，不能直接比较。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 A.8　判别分析的交叉验证</div>
<p>SAS `PROC DISCRIM` 的 `CROSSVALIDATE`、Stata `discrim` 的 `lootable`、R `MASS::lda` 的 `CV=TRUE` 分别在做什么？它们的结果为什么可能不同？</p>
<details><summary>展开答案</summary>
<div><p>三者都做留一交叉验证：每次留一个观测，用其余观测拟合，再预测被留者。但判别规则、先验概率、方差-协方差假设与数值实现可能不同（如是否 pooled、先验是样本比例还是 0.5），所以错误率可能不同。比较时要对齐先验与协方差结构。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 A.9　默认值检查</div>
<p>列出跨软件比较 logistic 输出前必须检查的至少 5 项默认值。</p>
<details><summary>展开答案</summary>
<div><p>（1）响应水平顺序（哪个是事件）；（2）因子参照类与编码（treatment vs sum-to-zero）；（3）链接与分布（logit/probit；binomial/Poisson）；（4）分组 vs 个体数据与权重；（5）精确/渐近方法与连续性校正；（6）输出是 logit 还是 OR；（7）缺失数据删除方式；（8）版本差异。任一项不同，系数或 P 值都可能不同。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 A.10　复现清单</div>
<p>设计一份 6 步清单，用于把一篇论文的 logistic 结果在另一种软件中复现。</p>
<details><summary>展开答案</summary>
<div><p>（1）确认数据形状与权重；（2）对齐响应水平与事件定义；（3）对齐因子参照类/编码；（4）对齐分布与链接；（5）先比较拟合值/对数似然，再比较系数与 OR；（6）对齐标准误方法（ML/稳健/精确）与 CI 方法，记录差异。若拟合值一致而系数不同，优先检查参数化；若拟合值不同，检查数据与模型设定。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 过程 | procedure (PROC) | SAS 的分析模块 |
| 数据行 | datalines | SAS 的内嵌数据 |
| 权重语句 | WEIGHT statement | SAS 分组计数加权 |
| 频数权重 | frequency weight | Stata `fweight` |
| 加权个案 | weight cases | SPSS 菜单 |
| 参照类 | reference category | 因子编码的基线 |
| 指示变量 | indicator variable | 0/1 哑变量 |
| 和为零编码 | sum-to-zero coding | SAS LOGISTIC 默认 |
| 参数化 | parameterization | 系数与截距的定义方式 |
| 响应水平 | response level | 因变量的取值顺序 |
| 分离 | separation | ML 估计不存在的情形 |
| 惩罚似然 | penalized likelihood | Firth 等 |
| 精确条件 logistic | exact conditional logistic regression | LogXact 等 |
| 边际模型 | marginal model | GEE 的估计目标 |
| 条件模型 | conditional model | GLMM 的估计目标 |
| 三明治标准误 | sandwich standard error | 稳健 SE |
| 工作相关 | working correlation | GEE 的假定 |
| 求积点 | quadrature points | GLMM 数值积分 |
| 留一交叉验证 | leave-one-out cross-validation | LDA 误差估计 |
| 分类表 | classification table | 预测正确率 |
| 轮廓似然 | profile likelihood | CI 方法 |
| 得分检验 | score test | Wilson 区间的基础 |
| 条件 MLE | conditional MLE | Fisher 精确检验的 OR 估计 |
| 数据形状 | data shape | 分组计数 vs 个体记录 |

---

## 易错点

1. **把 `GENMOD` 与 `LOGISTIC` 的系数直接比较**。默认编码不同；先比拟合值或 OR。
2. **忘记 `DESCENDING`**。SAS 默认按字母数字排序，事件可能变成「0」；logit 符号整体反。
3. **分组数据不写权重**。SAS/Stata/SPSS 会把每行当成一个个体，样本量虚增。
4. **把 `fweight` 当成 `pweight`**。频数权重与抽样权重含义不同；本书的 `count` 是频数。
5. **把样本 OR 与条件 MLE 混用**。品茶表 9 vs 6.408 是典型例子。
6. **把 Wald 区间当默认**。小样本、极端比例下应使用 Wilson/AC/Jeffreys/精确区间。
7. **忽略 SPSS 的变量度量**。把 `SCALE` 误标为 `NOMINAL` 会改变模型。
8. **以为 Stata `ologit` 与 R `polr` 系数一定同号**。参数化不同。
9. **把 GEE 与 GLMM 的系数互相换算**。估计目标不同，没有简单换算。
10. **把 `PROC MDC`/`PROC PROBIT` 当成已演示**。附录只列名，没有代码。
11. **照抄带省略号的示例数据**。表 A.2 等只给前几行，不能直接运行。
12. **忽略软件版本**。Stata 15 才有 `bayes:`；SPSS 菜单随版本变化。
13. **把精确检验的 P 值与卡方 P 值当同一个东西**。固定边际与渐近近似不同。
14. **不报告标准误方法**。ML、稳健、精确的 SE 不同，P 值也不同。

---

## 复习清单

- [ ] 能说出 SAS 七个核心 PROC 的分工。
- [ ] 能把本书每章方法映射到至少一个 SAS PROC。
- [ ] 能解释 `ORDER=DATA`、`WEIGHT`、`CLASS`、`DIST`、`LINK` 的作用。
- [ ] 能说出表 A.1–A.22 中至少 10 张表的分析内容。
- [ ] 能解释 SAS `GENMOD` 与 `LOGISTIC` 的默认编码差异。
- [ ] 能写出 R、SAS、Stata、SPSS 的分组数据加权语句。
- [ ] 能写出 Stata 的 `logit`、`ologit`、`mlogit`、`xtgee`、`melogit` 语句。
- [ ] 能说出 SPSS 的 CROSSTABS、GENLIN、LOGISTIC、ORDINAL、GEE 菜单路径。
- [ ] 能复述 9/10 的四种区间并说明差异。
- [ ] 能解释品茶表样本 OR 9 与条件 MLE 6.408 的差别。
- [ ] 能解释为什么跨软件比较要先看拟合值。
- [ ] 能列出至少 6 项跨软件核对清单。
- [ ] 能说明 GEE 与 GLMM 的估计目标差异。
- [ ] 能说明 LDA 交叉验证在三种软件中的对应选项。
- [ ] 能指出附录中哪些代码不能直接运行。
- [ ] 能区分原书叙述、R 实跑结果与教学补充。
- [ ] 能用自己的话说明「软件默认值也是模型假设」。
- [ ] 能在遇到系数符号相反时，优先检查响应顺序与参照类。

> **全书完**：回到[总目录](index.html)可查看全部讲次与复现记录。若要把本书的方法用于自己的数据，建议从第 2 讲的列联表描述与第 3 讲的 GLM 语法开始，把「数据形状—模型—估计目标—软件默认值」四件事逐项写清，再运行任何检验。
