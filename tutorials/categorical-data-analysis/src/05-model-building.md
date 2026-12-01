# 第 5 章　logistic 回归模型的建立与应用

## 学习目标

读完这一讲，你应该能够：

1. 说明「每个解释变量至少 10 个结局」这条经验准则的含义、用途与局限，并判断一个数据集的反应变量是否非平衡。
2. 识别多重共线性的征兆：整体检验显著、单个效应不显著、相关解释变量的系数符号或大小不稳定；说明它为什么使标准误变大。
3. 描述后向剔除与前向选择的基本步骤，并说出三条纪律：分类变量整体进出、只检验最高阶项、交互作用必须包含其构成主效应。
4. 按 Hosmer 等人的「有目的选择」五步，为一个含多个候选变量的 logistic 模型建立分析路径。
5. 读懂表 5.1 的七个模型，复算偏差差、自由度与 AIC，说明为什么 $C+W$ 在 AIC 准则下胜出。
6. 写出 $AIC=-2\log L+2p$，解释偏倚—方差权衡；区分 AIC、AICc 与 BIC 的惩罚强度与适用场合。
7. 对分组数据用残差偏差做拟合优度检验，写出 $G^2$ 与 Pearson $X^2$，并说明「拟合值至少约为 5」这个卡方近似条件。
8. 区分分组数据与未分组数据：系数相同，偏差与自由度不同；连续解释变量下残差偏差不近似服从卡方分布。
9. 计算分组二项数据的标准化残差，识别 $|r|>2$ 或 $3$ 的格，并用它定位拟合不足的来源。
10. 解释标准化残差、Pearson 残差、偏差残差与 Dfbeta 的差别，说明为什么残差自由度较小时应优先看标准化残差。
11. 识别完全分离与准完全分离，解释为什么 ML 估计为无穷、软件却报告一个很大的有限值与巨大的标准误；用似然比检验与轮廓似然区间做仍然有效的推断。
12. 说明贝叶斯先验、Firth 惩罚似然与条件似然三种补救方法的思路；解释先验标准差如何影响子宫内膜癌数据中无穷效应的后验收缩。
13. 写出线性概率模型与 probit 模型，解释 probit 系数的潜在变量含义，并把 probit 参数与正态 cdf 的 $(\mu,\sigma)$ 互相换算。
14. 用两比例公式与 Hsieh 公式做样本量/检验效能计算，说明公式中的假定与「粗略数量级」的性质。

## 先修检查

你需要已经掌握：

- 第 2 章的优势、优势比、条件优势比、Simpson 悖论与三维列联表；
- 第 3 章的 GLM 三成分、二项随机成分、logit 链接、偏差、Wald／似然比／得分检验、Fisher 得分；
- 第 4 章的 logistic 模型解释、指示变量、交互、边际效应、分类表与 ROC。

**五分钟补充。** 本章反复用到四件事：

1. **偏差差就是似然比统计量。** 若模型 $M_0\subset M_1$，则
$$G^2=2[L(\hat\beta_1)-L(\hat\beta_0)]=D_0-D_1,$$
自由度是两个模型参数个数之差。$D$ 越小拟合越好，但参数越多 $D$ 必然越小；所以不能只比 $D$。
2. **分组二项数据的偏差。** 若第 $i$ 格有 $n_i$ 次试验、$y_i$ 次成功、拟合概率 $\hat\pi_i$，则
$$G^2=2\sum_i\left[y_i\log\frac{y_i}{n_i\hat\pi_i}+(n_i-y_i)\log\frac{n_i-y_i}{n_i(1-\hat\pi_i)}\right].$$
它比较观测计数与拟合计数，自由度 = 格数 − 参数个数。
3. **标准误与曲率。** ML 估计的标准误来自对数似然在最大值处的曲率；曲率越小（似然越平），标准误越大。无穷估计的似然在高处几乎水平，所以软件会给出巨大的 SE。
4. **AIC 的惩罚。** $AIC=-2\log L+2p$。$p$ 是模型参数个数（含截距）；AIC 越小越好。它估计的是「拟合值到真实期望值的某种期望距离」，不是 $P(\text{模型为真})$。

> **学习定位。** 本章对应原书第 5 章，印刷页 123–158（PDF 物理页 138–173，偏移 15）。第 4 章回答「给定模型怎么解释」，本章回答「模型从哪里来、拟合够不够、估计不存在时怎么办、链接换掉会怎样、样本要多大」。数据表按 PDF 转录；R 复算在 `code/chapter-05.R`，全部实跑；`brglm2`、`logistf`、`profileModel`、`MCMCpack`、`detectseparation` 是本次从 CRAN 安装的（`survival` 为 R 自带推荐包）。

---

## 5.1 模型选择的策略

面对一个二元反应和许多候选解释变量，模型应该建多大？原书给出一句很实用的原则：**模型要复杂到能合理拟合数据，但越简单越容易解释。** 这两句话彼此拉扯，模型选择就是在这条张力上做决定。

研究通常不是从零开始探索。多数研究有明确问题，确证性分析只使用一组受限的模型：要检验某个效应，就比较含该效应与不含该效应的模型；只要一个是另一个的特例，就可以用偏差差做似然比检验。没有理论支撑时，研究可能是探索性的；此时在众多模型间搜索能提供线索，但线索不等于确证，后续研究需要验证。

### 5.1.1 模型能容纳多少个解释变量？

若 $y=1$ 或 $y=0$ 出现得很少，数据在反应变量上是**非平衡**的。这限制了能精确估计的解释变量个数。一条经验准则建议：**每个解释变量，两类反应各至少要有 10 个结局。** 例如 $n=1000$ 中只有 30 个 $y=1$，则模型中的解释变量不宜超过 $p=3$ 个——尽管总样本量看起来很大。

这条准则过于简单，也略保守。不满足时软件通常仍能拟合；实践中 $p$ 常常很大，有时甚至与 $n$ 相当。但严重违反时，ML 估计与标准误可能有严重偏倚。它应该当作「红灯」而不是「法律」：样本不平衡时，宁可少放变量、使用惩罚或贝叶斯方法，也不要把所有候选变量一股脑塞进模型。

**多重共线性。** 普通回归的所有警告对 GLM 都成立。最常遇到的是解释变量之间的相关：当其余变量都在模型中时，似乎没有一个变量重要。某个变量看似几乎没有效应，可能只是因为它与模型中其他变量高度重叠，本身能被其他变量很好地预测。删除冗余变量常常有益——它能减小其他效应的标准误，也能让系数更稳定。

### 5.1.2 示例：再论雌鲎的卫星鲎

第 4 章分析了 $n=173$ 只雌鲎是否有至少一只卫星鲎（$y=1$）或没有（$y=0$）。Crabs 数据有四个解释变量：颜色（四类）、棘刺状况（三类）、壳宽与体重。现在把四个都放进主效应模型，颜色与棘刺当作名义因子。记 $(c_2,c_3,c_4)$ 为颜色的三个指示变量，$(s_2,s_3)$ 为棘刺状况的两个指示变量，省略第一类的指示变量：

$$\operatorname{logit}[P(Y=1)]=\alpha+\beta_1\text{weight}+\beta_2\text{width}+\beta_3c_2+\beta_4c_3+\beta_5c_4+\beta_6s_2+\beta_7s_3.$$

**单位提醒。** 原书 Crabs 数据的体重以 kg 计；`glmbb::crabs` 的 `weight` 以 g 计（3050、1550、…）。本课先除以 1000 得到 `weight_kg`，再拟合，否则体重系数会差 1000 倍。这个换算不影响 $z$、P 值、偏差与 AIC，只影响系数的数值与解释。

R 输出（本机实跑，因子水平已按原书顺序重编码）：

```text
                    Estimate Std. Error z value Pr(>|z|)
(Intercept)         -8.06501    3.92855  -2.053   0.0401
weight_kg            0.82578    0.70383   1.173   0.2407
width                0.26313    0.19530   1.347   0.1779
color42_medium      -0.10290    0.78259  -0.131   0.8954
color43_medium_dark -0.48886    0.85312  -0.573   0.5666
color44_dark        -1.60867    0.93553  -1.720   0.0855
spine32_middle      -0.09598    0.70337  -0.136   0.8915
spine33_bad          0.40029    0.50270   0.796   0.4259

Null deviance: 225.76  on 172  degrees of freedom
Residual deviance: 185.20  on 165  degrees of freedom
AIC: 201.2
```

对「$Y$ 与四个解释变量联合独立」的检验是 $H_0:\beta_1=\cdots=\beta_7=0$。统计量是空偏差减残差偏差：

$$225.76-185.20=40.56,\qquad df=172-165=7.$$

$P<0.0001$，有极强的证据说明至少有一个解释变量有效应。

**但单个变量的检验都不显著。** 体重与宽度的估计值只略大于各自的 SE；颜色最大差异不到两个标准误；棘刺状况最大差异不到一个标准误。`car::Anova()` 的 LR 检验也显示：体重 $P=0.235$、宽度 $P=0.180$、颜色 $P=0.055$、棘刺 $P=0.604$。整体显著而单个不显著，正是多重共线性的预警。

体重与宽度的相关是 $0.887$。它们实际上测量的是同一个「体型」维度；同时放进模型近乎冗余。第 4 章单独用宽度时，宽度效应非常强（$z=4.89$）；调整体重、颜色、棘刺后，宽度的证据只剩很弱的一点。后续分析删去体重，用宽度、颜色、棘刺作为候选变量。

```html
<div class="viz" id="viz-model-select" data-viz>
<div class="viz-head"><p class="viz-title">图 5.1　表 5.1 的七个模型：偏差与 AIC 的取舍</p><p class="viz-sub">原书表 5.1 的重新绘制（数值来自本课 R 实跑）。切换「偏差」与「AIC」，观察：偏差随参数增加单调下降，AIC 先降后升。$C+W$ 的 AIC 最小；$C+W+C^*W$ 偏差更低但 AIC 更高。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="ms-crit">准则</label><select id="ms-crit"><option value="dev">残差偏差 G²</option><option value="aic">AIC</option></select></div>
</div><div id="ms-plot"></div>
<div class="viz-readout" id="ms-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>模型</span><span class="item"><span class="swatch" style="background:var(--series-2)"></span>该准则下的最优模型</span></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-model-select');
    if(!host||!window.CDAChart) return;
    var names=['无','C','S','W','C+W','C+W+S','C+W+C*W'];
    var dev=[225.7585,212.0608,223.2324,194.4527,187.4570,186.6119,183.0806];
    var aic=[227.7585,220.0608,229.2324,198.4527,197.4570,200.6119,199.0806];
    function draw(){
      var crit=document.getElementById('ms-crit').value;
      var vals=crit==='dev'?dev:aic;
      var base=crit==='dev'?0:190;
      var lo=crit==='dev'?0:190, hi=235;
      var best=Math.min.apply(null,vals);
      var C=window.CDAChart.Chart;
      var c=new C(document.getElementById('ms-plot'),{
        height:330,xDomain:[0.4,7.6],yDomain:[lo,hi],
        xLabel:'模型',yLabel:crit==='dev'?'残差偏差 G²':'AIC',
        xTickValues:[1,2,3,4,5,6,7],xFormat:function(v){return names[v-1]},
        yFormat:function(v){return v.toFixed(0)}
      });
      c.setScales([0.4,7.6],[lo,hi]).axes();
      for(var i=0;i<7;i++){
        var isbest=Math.abs(vals[i]-best)<1e-9;
        c.rect(i+1-0.32,base,0.64,vals[i]-base,{color:isbest?'var(--series-2)':'var(--series-1)',opacity:isbest?0.9:0.55,radius:3});
        c.label(i+1,vals[i],vals[i].toFixed(1),{anchor:'middle',dy:-7,color:isbest?'var(--series-2)':'var(--ink-2)'});
      }
      c.hline(best,{color:'var(--series-2)',dash:'4 4'});
      var besti=vals.indexOf(best);
      document.getElementById('ms-read').innerHTML='<p>当前准则：<b>'+(crit==='dev'?'残差偏差':'AIC')+'</b>，最优模型是 <b>'+names[besti]+'</b>（'+best.toFixed(2)+'）。</p>'+
        '<p>AIC 的定义是 $AIC=-2\\log L+2p$。$C+W$ 的 $-2\\log L=187.46$，参数 $p=5$（截距、宽度、颜色三个指示），所以 $AIC=187.46+10=197.46$。$C+W+C^*W$ 的偏差少 $4.38$，但多 3 个参数，AIC 反而升到 $199.08$。</p>'+
        '<p>偏差从不因增加参数而上升，所以「偏差最小」总会选最复杂的模型；AIC 用 $2p$ 惩罚把「过拟合」折算进去。'+(crit==='dev'?'切到 AIC 看看排序如何变化。':'切到偏差看看它为什么偏好最复杂的模型。')+'</p>';
    }
    host.__redraw=draw;
    host.querySelectorAll('select').forEach(function(x){x.addEventListener('change',draw)});
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>
```

### 5.1.3 逐步变量选择算法

逐步算法以机械方式加入或剔除变量。探索性研究中，谨慎使用可以提供线索。

- **后向剔除（backward elimination）**：从复杂模型开始，每一步剔除「参数等于零」检验 P 值最大的项；当再剔除任何项都会使拟合显著变差时停止。
- **前向选择（forward selection）**：从空模型开始，每一步加入改善拟合最多的项；直到再加入不再显著改善。

无论哪种，对多分类变量要**整体进出**。如果只看单个指示变量，结果会依赖于你选哪个基线类别；换一个参照组，可能就换一个「显著」的指示变量。正确做法是每次检验整个变量的联合效应（$df=$ 类别数 $-1$）。

第二，**只检验最高阶项**。后向剔除中，若模型含 $x_1x_2$ 交互，不应先删 $x_1$ 的主效应；一个含交互却不含构成主效应的模型不满足层次原则（hierarchy principle），高阶项的显著性与解释会依赖编码方式。把构成交互的所有低阶项都纳入，换编码方式时结果不变。

第三，**对结果保持怀疑**。考察许多项时，一两个本来不重要的项可能仅凭偶然显得突出；被挑出来的「最显著」或「最不显著」效应的真实显著性并不容易判断。统计显著性不应该是纳入模型的唯一标准：

- 若某变量对研究目的重要，即使不显著，也值得纳入并报告其估计效应；
- 若它是潜在混杂因素，纳入可能减小关键变量效应的偏倚，也使结果能与其他研究比较；
- 若 $n$ 很大，某效应可能统计显著但实际不重要；此时为了解释简单，可以删掉它（尤其是复杂交互）。

### 5.1.4 有目的地选择解释变量

Hosmer 等（2013，第 4 章）提出一个兼顾研究目标、显著性、共线性与混杂的「有目的选择」流程，简述如下：

1. **建初始主效应模型**：纳入已知重要的变量，以及单独作为预测变量时显示出任何相关证据的变量（例如 $P<0.20$）。
2. **后向剔除**：若某变量在稍严格的水平上显著，或者删掉它会使关键变量的估计效应发生实质变化（混杂证据），就保留。
3. **补入变量**：把第 1 步未纳入、但在调整第 2 步模型后变得显著的变量加入——某个变量可能与 $y$ 的边际关联很弱，却在其他变量存在时作出重要贡献。
4. **考察交互**：在第 3 步模型上，用常规水平（如 $0.05$）检验变量之间「合理的」交互，而不是所有可能的交互。
5. **后续诊断**：残差、拟合优度、影响点，如 5.2 节。

这套流程不是算法，而是把「统计显著性」放回研究背景中的一种纪律。它的每一步都应记录，便于别人复核。

### 5.1.5 示例：鲎数据的变量选择

用表 5.1 说明有目的选择。表 5.1 汇总了以壳宽 $W$、颜色 $C$、棘刺状况 $S$ 为候选变量（$C,S$ 为因子）的七个模型。模型用项表示：$(C+W)$ 是颜色与宽度主效应，$(C+W+C^*W)$ 再加交互。

| 模型 | 解释变量 | 偏差 | df | AIC | 比较 | 偏差差 |
|---|---|---|---:|---:|---|---|
| 1 | 无 | 225.8 | 172 | 227.8 |  |  |
| 2 | C | 212.1 | 169 | 220.1 | (2)−(1) | 13.7 (df=3) |
| 3 | S | 223.2 | 170 | 229.2 | (3)−(1) | 2.5 (df=2) |
| 4 | W | 194.5 | 171 | 198.5 | (4)−(1) | 31.3 (df=1) |
| 5 | C+W | 187.5 | 168 | 197.5 | (5)−(2) | 24.6 (df=1) |
|  |  |  |  |  | (5)−(4) | 7.0 (df=3) |
| 6 | C+W+S | 186.6 | 166 | 200.6 | (6)−(5) | 0.9 (df=2) |
| 7 | C+W+C*W | 183.1 | 165 | 199.1 | (7)−(5) | 4.4 (df=3) |

**第 1 步**：空模型分别与 $C$、$S$、$W$ 单独模型比较。颜色与宽度显著（$13.7$ 与 $31.3$），棘刺不显著（$2.5$）。初始变量取颜色与宽度，即模型 5。

**第 2 步**：后向剔除。模型 5 去掉宽度得模型 2（$C$），偏差增加 $24.6$（$df=1$）；去掉颜色得模型 4（$W$），偏差增加 $7.0$（$df=3$，$P=0.07$）。两者都保留。

**第 3 步**：把未入选的棘刺加入模型 5，得模型 6；偏差只减少 $0.9$（$df=2$），不显著，棘刺不纳入。

**第 4 步**：加入宽度 × 颜色的三个交叉乘积，得模型 7；偏差减少 $4.4$（$df=3$，$P=0.22$），不显著。最终模型是 $C+W$ 主效应。

**原书在这里有一处笔误。** 英文原文说「models 2 and 4 that remove weight or remove color」；模型 2 是 $C$，去掉的是**宽度**（width），不是体重（weight）。中文译本把它译成「剔除壳宽或剔除颜色」，反而正确。本课按「去掉宽度或去掉颜色」理解。这个错误不影响数值，但会让读者对模型 2/4 的对应关系产生困惑。

**定量编码的旁证。** 若把颜色与棘刺当作等距得分，有目的选择仍得到颜色 + 宽度的最终模型；第 4 章还显示「深色 vs 较浅」的二元指示几乎同样好。这说明模型选择对「颜色的具体编码」不敏感，但对「是否保留颜色」有稳定结论。

### 5.1.6 AIC 与偏倚／方差权衡

通过某个流程选出的模型，不是「正确模型」。任何模型都是现实的简化。我们不应指望壳宽对 logit 恰好线性、且四种颜色的斜率完全相同；但一个拟合足够的简单模型有**简约**的优点：若偏倚较小，它能给出良好的结果概率与优势比估计。

**偏倚—方差权衡。** 设两个模型，一个更简单。简单模型潜在偏倚更大：真实概率与「把模型拟合到总体时对应的值」相差更远。但它的参数少，估计感兴趣特征的方差更小。因此，更复杂的模型未必更好，即使偏差更小、显著性检验更漂亮。

**AIC。** 赤池信息准则用「拟合值到真实期望值的某种期望距离」评价模型，最小化

$$AIC=-2\log L+2p,\tag{5.1}$$

其中 $p$ 是模型参数个数（含截距）。AIC 越小越好；$2p$ 是对参数过多的惩罚。简单模型的对数似然必然更小（偏差更大），但它仍可能给出更接近真实期望值的估计。

对 $C+W$，$-2\log L=187.46$，$p=5$，所以 $AIC=187.46+2(5)=197.46$。在由三个基本变量构造的模型中，这个 AIC 最小。模型 7 的偏差更低（183.08），但 $p=8$，AIC $=199.08$；模型 6 的 AIC $=200.61$。AIC 选择了更简单的 $C+W$。

AIC 也可以驱动逐步选择：从全模型出发，每一步删掉使 AIC 下降最多的变量，直到删任何变量都会使 AIC 上升。本机 `MASS::stepAIC()` 的路径是：

```text
Start: AIC=201.2
 y ~ weight_kg + width + color4 + spine3
       Df Deviance    AIC
- spine3  2   186.21 198.21
- weight_kg 1 186.61 200.61
- width   1   187.00 201.00
<none>        185.20 201.20
- color4  3   192.80 202.80
Step: AIC=198.21
 y ~ weight_kg + width + color4
- weight_kg 1 187.46 197.46
Step: AIC=197.46
 y ~ width + color4
```

最后停在 $C+W$。用 `bestglm` 搜索子集也得到同一个模型。

**AICc 与 BIC。** 参数相对较多时，Burnham 与 Anderson 建议用偏倚校正版 $AIC_c$；它在小样本时惩罚更重。另一个准则是 BIC，把惩罚乘数 $2$ 换成 $\log(n)$：

$$BIC=-2\log L+\log(n)\,p.$$

BIC 在 $n$ 很大时更强地惩罚参数，倾向更简约的模型，目标是选出「正确」模型（在候选集中）。AIC 的目标不是选「真模型」，而是选预测期望值更接近的模型；两者回答的问题不同，不能简单说谁「更对」。对鲎数据，这些准则选出的都是 $C+W$。

```html
<div class="viz" id="viz-collinearity" data-viz>
<div class="viz-head"><p class="viz-title">图 5.2　多重共线性：加入体重后，宽度效应发生了什么</p><p class="viz-sub">教学构造，使用原书 Crabs 数据的 173 只雌鲎与本章 R 实跑结果。三行分别是「仅宽度」「宽度 + 体重」「宽度 + 体重 + 颜色 + 棘刺」模型中宽度的估计与 95% Wald 区间。加入高度相关的体重后，点估计缩小、区间变宽，Wald $z$ 从 4.89 降到 1.35。</p></div>
<div class="viz-body"><div id="mc-plot"></div>
<div class="viz-readout" id="mc-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>宽度系数估计</span><span class="item"><span class="swatch" style="background:var(--series-2)"></span>95% Wald 区间</span><span class="item"><span class="swatch" style="background:var(--ink-3)"></span>零效应</span></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-collinearity');
    if(!host||!window.CDAChart) return;
    var rows=[
      {lab:'仅宽度',est:0.4972,se:0.1017,y:3},
      {lab:'宽度 + 体重',est:0.3068,se:0.1819,y:2},
      {lab:'宽度 + 体重 + 颜色 + 棘刺',est:0.2631,se:0.1953,y:1}
    ];
    function draw(){
      var C=window.CDAChart.Chart;
      var c=new C(document.getElementById('mc-plot'),{
        height:300,margin:{top:16,right:20,bottom:44,left:170},xDomain:[-0.15,0.75],yDomain:[0.4,3.6],
        xLabel:'宽度的 logit 斜率 β',yLabel:'模型',
        yTickValues:[1,2,3],yFormat:function(v){return rows[3-v].lab},
        xTickValues:[-0.1,0,0.2,0.4,0.6],xFormat:function(v){return v.toFixed(1)}
      });
      c.setScales([-0.15,0.75],[0.4,3.6]).axes();
      c.vline(0,{color:'var(--ink-3)',dash:'4 4',label:'β = 0'});
      rows.forEach(function(r){
        var lo=r.est-1.96*r.se, hi=r.est+1.96*r.se;
        c.errorBar(r.est,lo,hi,r.y,{color:'var(--series-2)',width:3,cap:6,size:5});
        c.dots([[r.est,r.y]],{color:'var(--series-1)',r:6,ring:true});
        c.label(r.est,r.y,r.est.toFixed(3)+'  ['+lo.toFixed(2)+', '+hi.toFixed(2)+']',{anchor:'middle',dy:-13,color:'var(--ink-2)'});
      });
      document.getElementById('mc-read').innerHTML='<p>仅宽度：$\\hat\\beta=0.497$，$SE=0.102$，$z=4.89$。加入体重：$\\hat\\beta=0.307$，$SE=0.182$，$z=1.69$。再加入颜色与棘刺：$\\hat\\beta=0.263$，$SE=0.195$，$z=1.35$。</p><p>宽度与体重的相关是 $0.887$。体重携带了几乎相同的「体型」信息，所以一旦控制体重，宽度的独立贡献就变得难以精确估计。点估计向 0 收缩、标准误增大、区间跨 0，三者同时出现是共线性的典型征兆。</p><p>这不表示「宽度没有效应」，而是「在这组变量与这个样本里，宽度与体重的效应无法分开」。若研究问题只需要一个体型变量，删掉其中一个（第 4 章保留宽度）会让剩余系数更稳定。</p>';
    }
    host.__redraw=draw;
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>
```

**这一节的小结。** 模型选择不是「找 p 值最小的变量」，而是在研究问题、共线性、混杂、简约与预测之间做权衡。表 5.1 的路径可以背下来作为模板：先单变量筛选，再后向剔除，再补入，再检验交互，最后诊断；每一步都记录偏差差、df 与 AIC。

---

## 5.2 模型核查

任何 logistic 模型都可能拟合得好，也可能拟合得不好。模型核查有两个互补的方向：

1. **相对比较**：把工作模型与更复杂的模型比较，看新增项是否带来有实际意义的改进。这是第 5.1 节已经用过的武器。
2. **绝对拟合**：把拟合值与观测值直接比较，寻找模型失效的任何方式。这需要拟合优度检验、残差与影响诊断。

### 5.2.1 拟合优度：用偏差作模型比较

检测拟合不足的一种方式，是用似然比检验把初步模型与更复杂的模型比较。含多个预测变量的模型要考虑交互项。如果更复杂的模型并没有拟合得更好，这在一定程度上保证所选模型是充分的。表 5.1 的过程正是如此：$C+W$ 与 $C+W+C^*W$ 的偏差差 $4.4$（$df=3$，$P=0.22$），没有证据说交互必要。

如果更复杂的模型确实拟合更好，要评估改进是否在统计与实际上都显著。假设加入一组交互后 P 值很小，但多重相关 $R$ 只从 $0.455$ 增到 $0.463$，AIC 只略降；那么为了解释简单，不要这些附加项也可能更好。**统计显著不等于实际显著**，尤其在 $n$ 很大时。

**更一般的拟合优度检验。** 把数据看成「最复杂模型」——饱和模型——的拟合。饱和模型对每个观测（或每个分组）设一个参数。检验的是：饱和模型中有、工作模型中没有的参数是否全为 0。这个似然比统计量就是工作模型的**残差偏差**。在某些情形下，它有大样本卡方原假设分布。

当解释变量全是分类变量时，数据可以汇总成列联表的计数形式。对第 $i$ 种解释变量组合的 $n_i$ 个个体，设 $\hat\pi_i$ 为模型拟合的成功概率。成功数的拟合值是 $n_i\hat\pi_i$，失败数是 $n_i(1-\hat\pi_i)$。残差偏差为

$$G^2=2\sum_i\left[y_i\log\frac{y_i}{n_i\hat\pi_i}+(n_i-y_i)\log\frac{n_i-y_i}{n_i(1-\hat\pi_i)}\right],\tag{5.2}$$

对表中所有格求和。模型成立时，$G^2$ 近似服从卡方分布，自由度就是模型的残差 $df$。$G^2$ 大提供拟合不足的证据，P 值是右尾概率。**卡方近似充分的条件**：所有或几乎所有拟合值至少约为 5。

对应的 Pearson 统计量是

$$X^2=\sum_i\frac{(y_i-n_i\hat\pi_i)^2}{n_i\hat\pi_i(1-\hat\pi_i)}=\sum_i\frac{(\text{observed}-\text{fitted})^2}{\text{fitted}}.\tag{5.3}$$

$G^2$ 与 $X^2$ 在大样本下都趋近同一个卡方分布，数值通常接近；$G^2$ 直接来自似然，$X^2$ 更接近「计数与期望的平方和」。

### 5.2.2 示例：大麻使用调查的拟合优度

用 5.2 节的方法核查第 4 章的大麻模型。数据是四个二项观测（性别 × 种族），模型有三个参数（截距、性别、种族），所以残差 $df=4-3=1$。本机输出：

```text
Coefficients:
            Estimate Std. Error z value Pr(>|z|)
(Intercept) -0.83035    0.16854  -4.927 8.37e-07
gendermale   0.20261    0.08519   2.378  0.01739
racewhite    0.44374    0.16766   2.647  0.00813

Null deviance: 12.7528  on 3  degrees of freedom
Residual deviance: 0.0580  on 1  degrees of freedom
```

残差偏差 $G^2=0.0580$，$df=1$，$P=0.8097$。这个值很小，提示模型拟合得不错。但拟合值够大吗？白人女性使用大麻的估计概率是 $0.40453$；样本有 1040 名白人女性，拟合使用人数 $1040(0.40453)=420.71$，未使用人数 $1040(1-0.40453)=619.29$。其余六格的拟合值也都大于 24。卡方近似可信。

```html
<div class="viz" id="viz-marijuana-fit" data-viz>
<div class="viz-head"><p class="viz-title">图 5.3　大麻数据：观测计数与拟合计数</p><p class="viz-sub">原书表 4.2 的四格数据与本课 R 实跑拟合值。四组分别是白人女性（WF）、白人男性（WM）、其他种族女性（OF）、其他种族男性（OM）。每组的左柱为观测，右柱为拟合；切换「使用」与「未使用」看八个拟合值。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="mj-out">结局</label><select id="mj-out"><option value="yes">使用过大麻（yes）</option><option value="no">未使用（no）</option></select></div>
</div><div id="mj-plot"></div>
<div class="viz-readout" id="mj-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>观测计数</span><span class="item"><span class="swatch" style="background:var(--series-2)"></span>拟合计数</span></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-marijuana-fit');
    if(!host||!window.CDAChart) return;
    var grp=['WF','WM','OF','OM'];
    var obsYes=[420,483,25,32], fitYes=[420.7143,482.2857,24.2857,32.7143];
    var obsNo=[620,579,55,62],  fitNo=[619.2857,579.7143,55.7143,61.2857];
    function draw(){
      var out=document.getElementById('mj-out').value;
      var obs=out==='yes'?obsYes:obsNo;
      var fit=out==='yes'?fitYes:fitNo;
      var hi=Math.max.apply(null,obs.concat(fit))*1.18;
      var C=window.CDAChart.Chart;
      var c=new C(document.getElementById('mj-plot'),{
        height:320,xDomain:[0.4,4.6],yDomain:[0,hi],xLabel:'性别 × 种族组',
        yLabel:'人数',xTickValues:[1,2,3,4],xFormat:function(v){return grp[v-1]},
        yFormat:function(v){return v.toFixed(0)}
      });
      c.setScales([0.4,4.6],[0,hi]).axes();
      for(var i=0;i<4;i++){
        c.rect(i+1-0.32,0,0.30,obs[i],{color:'var(--series-1)',opacity:0.65,radius:2});
        c.rect(i+1+0.02,0,0.30,fit[i],{color:'var(--series-2)',opacity:0.75,radius:2});
        c.label(i+1-0.17,obs[i],obs[i].toFixed(0),{anchor:'middle',dy:-6,color:'var(--series-1)'});
        c.label(i+1+0.17,fit[i],fit[i].toFixed(1),{anchor:'middle',dy:-6,color:'var(--series-2)'});
      }
      document.getElementById('mj-read').innerHTML='<p>当前结局：<b>'+(out==='yes'?'使用过大麻':'未使用')+'</b>。观测与拟合几乎重合，最大差异约 $0.71$ 人。</p><p>整个模型的 $G^2=0.0580$，$df=1$，$P=0.810$；Pearson $X^2=0.0581$。八个拟合值都大于 24，远高于「至少约为 5」的经验门槛，所以卡方近似可用。</p><p>注意：$df=1$ 的拟合优度检验只能检验「性别 + 种族两个主效应是否足够」；它没有检验函数形式、也没有检验其他未观测变量。残差自由度这么小，检验功效很低，不能因为 $P=0.81$ 就宣称模型「正确」。</p>';
    }
    host.__redraw=draw;
    host.querySelectorAll('select').forEach(function(x){x.addEventListener('change',draw)});
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>
```

### 5.2.3 拟合优度：分组数据、未分组数据与连续预测变量

当解释变量离散时，数据文件可以是**未分组**（原始 0/1）或**分组**（每个预测变量组合的成功数/失败数）。两种形式的参数 ML 估计相同，但**偏差不同**：

- 分组偏差只衡量「组间」拟合不足；
- 未分组偏差还包含组内 0/1 变异，饱和模型对每个个体拟合 0 或 1，对数似然为 0，因而偏差更大。

因此，**偏差拟合优度检验只对分组数据有意义**，因为大样本列联表理论适用于分组计数。对未分组 0/1 数据，残差偏差的自由度接近 $n$，它不近似服从卡方分布；把 $0.058$ 与 $\chi^2_1$ 比较是合法的（分组），把未分组偏差与 $\chi^2_{n-p}$ 比较则不是。

当任何解释变量连续或近似连续时，数据文件是未分组的，残差偏差不近似卡方。怎么办？

1. 把预测变量或估计概率离散化，再做拟合优度检验（如 Hosmer–Lemeshow 检验）。这是近似，分组方式会影响结果。
2. **更推荐**：把工作模型与更复杂的模型比较（加入非线性项、交互项），看附加项是否带来实际改进。大偏差只说明「有某种拟合不足」，不说明「哪种」；模型比较能提示具体类型。

无论哪种，拟合差时，影响诊断可以描述单个观测的作用，并揭示不足的原因。

### 5.2.4 含分类预测变量的 logistic 模型的残差

当解释变量是分类变量、数据文件是分组形式时，残差可以比较观测计数与拟合计数。设第 $i$ 组有 $n_i$ 次试验、$y_i$ 次成功。二项 GLM 的标准化残差是

$$r_i=\frac{y_i-n_i\hat\pi_i}{SE(y_i-n_i\hat\pi_i)}=\frac{y_i-n_i\hat\pi_i}{\sqrt{n_i\hat\pi_i(1-\hat\pi_i)}}.\tag{5.4}$$

模型成立时，$r_i$ 近似标准正态。$|r_i|$ 大致超过 2 或 3，就提供了拟合不足的证据。这样的观测可能以某种可识别的方式不同于其他观测，或许暗示模型中还应纳入另一个变量。有时删去它后实质结果不变；那它是异常，但不是有影响的。

当拟合值非常小时，残差意义有限。对未分组二元数据，每个 $n_i=1$，$y_i$ 只能是 0 或 1，原始残差只能取两个值，作图没有信息量。**残差对分组数据比对单个受试者更有意义。**

### 5.2.5 示例：佛罗里达大学研究生录取

表 5.2 是佛罗里达大学文理学院 23 个系的研究生申请数据，按是否录取（$y$）、性别、系列交叉分类。对第 $k$ 个系、性别 $i$ 的 $n_{ik}$ 份申请，$y_{ik}$ 是被录取人数，$\pi_{ik}$ 是录取概率；把 $\{Y_{ik}\}$ 视为相互独立的二项变量。

「给定系，录取与性别无关」的模型是

$$\operatorname{logit}(\pi_{ik})=\alpha+\beta_k.\tag{5.5}$$

也就是说，每个系有自己的截距，但没有性别项。这个模型的残差偏差是 $44.74$，$df=23$（46 个格 − 23 个系参数），$P=0.0043$，拟合相当差。

表 5.2 还报告了女性「录取」格的标准化残差。天文系录取了 6 名女性，比模型预测高 $2.87$ 个标准误；地理系 $+2.17$；心理系 $-2.27$。每个系有 $df=1$（$2\times2$ 表独立性的自由度），只有一个非冗余的标准化残差；男性与女性的标准化残差绝对值相同、符号相反。天文系录取 3 名男性，其标准化残差为 $-2.87$。标准化残差大的系应对拟合不足负责。

去掉天文、地理、心理三个系后，残差偏差降到 $24.37$，$df=20$。**注意：这里「去掉三个系」不是模型选择的合法步骤**，它只是诊断：用于确认这三个系是拟合不足的来源。若要根据这个发现修改模型，应该加入「系 × 性别」交互，或把「系」的某些特征纳入，而不是删数据。

加入性别主效应的模型：

$$\operatorname{logit}(\pi_{ik})=\alpha+\beta_k+\gamma\,\text{male}_{ik}.$$

残差偏差 $42.36$，$df=22$，只比无性别模型少 $2.37$；性别系数 $-0.173$（SE 约 $0.15$），P 约 $0.24$，没有显著改善。原因：前面三个系的关联方向不同、强度更大，其他系的方向相反，平均下来互相抵消。

有趣的是，这个模型对「$Y$ 与性别」的条件优势比的 ML 估计是 $1.19$（女性相对男性；本机 $1/0.841=1.189$）：**给定系**，女性录取的估计优势高于男性。相比之下，把 23 个系压缩成性别 × 录取的边际表，样本优势比是 $0.936$（女性相对男性）：**总体**上女性录取的优势更低。这是 Simpson 悖论（2.7.3 节）：条件关联与边际关联方向相反。原因是各系的录取率差异很大，且女性更多申请录取率低的系。

```html
<div class="viz" id="viz-admissions" data-viz>
<div class="viz-head"><p class="viz-title">图 5.4　佛罗里达大学 23 个系的标准化残差</p><p class="viz-sub">原书表 5.2 的重新绘制（本课 R 实跑复核，数值与书中一致）。模型为「仅学系、无性别」。横轴是女性「录取」格的标准化残差；虚线为 $\pm2$。天文（astr）、地理（geog）显著为正，心理（psyc）显著为负；去掉这三个系后 $G^2$ 从 44.74 降到 24.37。</p></div>
<div class="viz-body"><div id="adm-plot"></div>
<div class="viz-readout" id="adm-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>$|r|<2$</span><span class="item"><span class="swatch" style="background:var(--series-2)"></span>$|r|\ge2$</span><span class="item"><span class="swatch" style="background:var(--ink-3)"></span>$\pm2$ 参考线</span></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-admissions');
    if(!host||!window.CDAChart) return;
    var dept=['anth','astr','chem','clas','comm','comp','engl','geog','geol','germ','hist','lati','ling','math','phil','phys','poli','psyc','reli','roma','soci','stat','zool'];
    var r=[-0.765,2.871,-0.268,-1.069,-0.633,1.158,0.942,2.166,-0.261,1.887,-0.176,1.646,1.373,1.288,1.342,1.325,-0.233,-2.272,1.265,0.140,0.301,-0.012,-1.759];
    function draw(){
      var C=window.CDAChart.Chart;
      var c=new C(document.getElementById('adm-plot'),{
        height:590,margin:{top:16,right:20,bottom:44,left:84},xDomain:[-2.9,3.9],yDomain:[0.4,23.6],xLabel:'标准化残差（女性「录取」格）',
        xTickValues:[-2,0,2],yTickValues:Array.from({length:23},function(_,i){return i+1}),
        yFormat:function(v){return dept[v-1]},xFormat:function(v){return v.toFixed(0)}
      });
      c.setScales([-2.9,3.9],[0.4,23.6]).axes();
      c.vline(-2,{color:'var(--ink-3)',dash:'4 4',label:'-2'});
      c.vline(2,{color:'var(--ink-3)',dash:'4 4',label:'+2'});
      for(var i=0;i<23;i++){
        var big=Math.abs(r[i])>=2;
        c.line([[0,i+1],[r[i],i+1]],{color:big?'var(--series-2)':'var(--line-strong)',width:big?3:2});
        c.dots([[r[i],i+1]],{color:big?'var(--series-2)':'var(--series-1)',r:big?5:4,ring:true});
      }
      c.label(2.871,2,'astr +2.87',{anchor:'start',dx:7,dy:0,color:'var(--series-2)'});
      c.label(2.166,8,'geog +2.17',{anchor:'start',dx:7,dy:0,color:'var(--series-2)'});
      c.label(-2.272,18,'psyc -2.27',{anchor:'end',dx:-7,dy:0,color:'var(--series-2)'});
      document.getElementById('adm-read').innerHTML='<p>仅学系模型：$G^2=44.74$，$df=23$，$P=0.0043$；Pearson $X^2$ 略小，结论相同。23 个系中，天文、地理、心理三个系的 $|r|>2$；其余大多数在 $\pm2$ 以内。</p><p>去掉这三个系：$G^2=24.37$，$df=20$，$P=0.23$，拟合明显改善。加入性别主效应：$G^2=42.36$，$df=22$，只减少 $2.37$，性别系数 $-0.173$（SE 约 $0.15$），不显著。</p><p>条件优势比（女性 vs 男性，给定系）$=1.19$；边际优势比（女性 vs 男性，压缩 23 个系）$=0.94$。方向相反是 Simpson 悖论：女性更多申请录取率低的系，而各系内部女性略占优势。</p>';
    }
    host.__redraw=draw;
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>
```

### 5.2.6 标准化残差与 Pearson 残差、偏差残差

R 的 `summary(glm)` 默认显示**偏差残差**。对大麻模型：

```text
Deviance Residuals:
      1        2        3        4
-0.04513  0.04402  0.17321 -0.15493
```

残差 $df=1$，却显示了 4 个各不相同的偏差残差——这就是「没有恰当地考虑参数冗余」。标准化（Pearson）残差则只出现一个绝对值：

```text
  std.pearson     pearson    deviance std.deviance
1  -0.2409612 -0.04512876 -0.04513287   -0.2409831
2   0.2409612  0.04402293  0.04402111    0.2409512
3   0.2409612  0.17368497  0.17321334    0.2403069
4  -0.2409612 -0.15466480 -0.15493163   -0.2413769
```

四个标准化残差的绝对值都是 $0.24096$，符号按格变化。因为 $df=1$，只有一个独立的残差；它的平方就是 Pearson 拟合优度统计量 $X^2=0.0581$。标准化偏差残差近似但不完全等于标准化 Pearson 残差（$0.24098,0.24095,0.24031,-0.24138$）。

**三种残差的用途：**

| 残差 | 定义 | 用途 | 局限 |
|---|---|---|---|
| Pearson | $(y-n\hat\pi)/\sqrt{n\hat\pi(1-\hat\pi)}$ | 分组数据的拟合优度；与 $X^2$ 直接相关 | 未考虑参数冗余；小拟合值时不稳定 |
| 偏差 | 每个观测对偏差的贡献，带符号 | 与似然直接相连；GLM 默认输出 | 同样未考虑冗余；未分组时信息量低 |
| 标准化 | Pearson 残差除以 $\sqrt{1-h_i}$（杠杆） | 分组数据中最接近标准正态；可比较 | 依赖杠杆；$df$ 很小时仍只有一个独立值 |

**结论：** 当残差 $df$ 很小、数据是分组二项时，优先看标准化残差；当数据是未分组 0/1 时，残差图的信息量很低，应转向模型比较、影响诊断与校准图。

### 5.2.7 logistic 回归的影响诊断

普通回归中，一个观测可能对参数估计有很大影响；logistic 回归也一样。每当残差表明模型对某个观测拟合不佳，删去它再拟合往往能提供信息。不过，普通回归中单个观测可能产生更离谱的影响，因为 $y_i$ 与期望值的距离没有上界；logistic 回归的 $y_i$ 只有 0/1，单个观测的影响相对受限。因此，**logistic 回归的影响度量在分组数据中最有用**：每个观测是一组具有相同预测变量取值的受试者的二项反应。

常用的诊断量：

1. **标准化残差**及其派生量（如 Cook 距离）：描述每个观测对拟合不足的贡献。
2. **Dfbeta**：对每个参数，删去该观测后参数估计的变化量除以标准误。值越大，影响越大。
3. **偏差减少量**：删去该观测后偏差下降多少。值越大，影响越大。

对每个诊断量，值越大，影响越大。但「大」不等于「错」：观测多时，少数百分比仅凭机遇也会偏大。诊断的目的是理解，不是自动删点。

### 5.2.8 示例：心脏病与血压

表 5.3 来自 Framingham 研究：40–59 岁男性按血压 $x$（区间中点）与六年内是否发生心脏病 $y$ 分类。线性 logistic 模型为

$$\operatorname{logit}(\hat\pi_i)=-6.0820+0.0243x_i.$$

本机拟合：

```text
             Estimate Std. Error z value Pr(>|z|)
(Intercept) -6.082033   0.724320  -8.397  < 2e-16
bp           0.024338   0.004843   5.025 5.03e-07

Null deviance: 30.0226  on 7  degrees of freedom
Residual deviance: 5.9092  on 6  degrees of freedom
```

残差偏差 $5.91$（$df=6$）不表明拟合不足。表 5.3 的标准化残差、Dfbeta 与偏差减少量都指向第二个观测（$x=121.5$，252 人中 17 人患病）：$r=2.37$，删去后偏差减少约 $5.14$（书中 SAS 给出 $5.04$）。删除第二个观测后，截距变化 $-1.00$，血压系数变化 $+0.0060$，确实有影响，但其余观测的结论不变。

```html
<div class="viz" id="viz-heartbp" data-viz>
<div class="viz-head"><p class="viz-title">图 5.5　心脏病观察比例与拟合概率</p><p class="viz-sub">原书图 5.1 的重新绘制（数据来自原书表 5.3，曲线由本课 R 实跑拟合）。点为各血压组的观察比例，曲线为 $\operatorname{logit}^{-1}(-6.0820+0.0243x)$。第二个观测（121.5 mmHg）明显高于曲线，是影响最大的点。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label><input type="checkbox" id="hb-resid" checked> 显示观测与拟合的竖线</label></div>
</div><div id="hb-plot"></div>
<div class="viz-readout" id="hb-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>观察比例</span><span class="item"><span class="swatch" style="background:var(--series-2)"></span>拟合概率</span></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-heartbp');
    if(!host||!window.CDAChart) return;
    var bp=[111.5,121.5,131.5,141.5,151.5,161.5,176.5,191.5];
    var obs=[0.01923,0.06746,0.04225,0.05904,0.08633,0.09412,0.16162,0.18605];
    var fit=[0.03330,0.04209,0.05307,0.06672,0.08357,0.10420,0.14352,0.19446];
    function draw(){
      var show=document.getElementById('hb-resid').checked;
      var C=window.CDAChart.Chart;
      var c=new C(document.getElementById('hb-plot'),{
        height:320,xDomain:[105,197],yDomain:[0,0.22],xLabel:'血压（mmHg，区间中点）',yLabel:'心脏病概率',
        xTickValues:[110,130,150,170,190],yTickValues:[0,0.05,0.10,0.15,0.20],
        yFormat:function(v){return v.toFixed(2)}
      });
      c.setScales([105,197],[0,0.22]).axes();
      if(show){
        for(var i=0;i<bp.length;i++){
          c.line([[bp[i],fit[i]],[bp[i],obs[i]]],{color:'var(--line-strong)',dash:'3 3',width:1.5});
        }
      }
      var pts=[];
      for(var j=0;j<=200;j++){
        var x=105+92*j/200;
        pts.push([x,1/(1+Math.exp(-(-6.082033+0.024338*x)))]);
      }
      c.line(pts,{color:'var(--series-2)',width:3});
      c.dots(bp.map(function(x,i){return [x,obs[i]]}),{color:'var(--series-1)',r:5,ring:true});
      c.label(121.5,obs[1],'17/252',{anchor:'middle',dy:-12,color:'var(--series-1)'});
      document.getElementById('hb-read').innerHTML='<p>拟合方程：$\\operatorname{logit}(\\hat\\pi)=-6.0820+0.0243x$。血压每增加 1 mmHg，心脏病优势乘以 $\\exp(0.0243)=1.025$。</p><p>观察比例与曲线总体接近；第二个点（121.5 mmHg，17/252 = 0.0675）高于拟合值 $0.0421$，标准化残差 $+2.37$。删去它后偏差从 $5.91$ 降到约 $0.77$，是表中影响最大的观测。</p><p>但 $G^2=5.91$ 与 $df=6$ 并不表明拟合不足；单个 $|r|>2$ 在 8 个观测中并不罕见。诊断的价值在于提示「这个血压组的风险可能高于线性趋势」，而不是自动删点。</p>';
    }
    host.__redraw=draw;
    host.querySelectorAll('input').forEach(function(x){x.addEventListener('change',draw)});
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>
```

**关于 Dfbeta 的软件差异。** 表 5.3 的 Dfbeta 是 SAS `PROC LOGISTIC` 报告的近似值；R 的 `influence.measures()` 给出的 `dfb.bp` 数值不同（第二个观测为 $-3.17$，而不是书中的 $-1.14$）。两者都把第二个观测排在第一，但数值不可直接对照。报告时应写明软件与定义；不要为了「对上书中数字」而修改数据或公式。

**关于「删除一个观测」的层级。** 表 5.3 的删除诊断删掉的是「一个血压水平上的整个二项样本」，不是单个受试者。若要评估单个受试者的影响，应使用未分组的 0/1 数据；对这个模型，受试者层面的删除几乎不影响系数，因为每个血压组内的个体共享同一个拟合概率。

---

## 5.3 logistic 回归中的无穷估计

Fisher 得分通常很快收敛。但当成功与失败在解释变量取值范围内「彼此分开」时，ML 估计会是无穷大，甚至不存在。这不是软件 bug，而是似然函数本身的性质。理解它，才能读懂软件给出的巨大系数与巨大标准误，并用仍然有效的方法做推断。

### 5.3.1 完全分离与准完全分离：完美区分

只有一个解释变量 $x$ 时，若所有 $y=0$ 的 $x$ 值都完全低于或完全高于所有 $y=1$ 的 $x$ 值，$x$ 的效应 ML 估计为无穷大。

图 5.2（原书）给出一个玩具例子：$x=10,20,30,40$ 处 $y=0$，$x=60,70,80,90$ 处 $y=1$。这组 $x$ 值呈现**完全分离**：可以把 $x$ 分成两部分，$x$ 较小时恒有 $y=0$，$x$ 较大时恒有 $y=1$。于是存在**完美区分**：只要知道 $x$ 低于还是高于 50，就能完全准确地预测样本的 $y$。

稍弱的条件叫**准完全分离**：两种类型的观测都出现在分离点上。例如在 $x=50$ 处再放两个观测，一个 $y=1$、一个 $y=0$。

对图 5.2 的数据，理想拟合是 $x\le40$ 时 $\hat\pi=0$，$x\ge60$ 时 $\hat\pi=1$。让 $\hat\beta$ 无限增大、同时保持 $\hat\alpha=-50\hat\beta$，就得到一列趋近理想的 logistic 曲线；$\hat\alpha=-50\hat\beta$ 使 $\hat\pi=0.5$ 恰好出现在 $x=50$。似然函数沿这列曲线不断增大，所以 $\hat\beta=\infty$。

**多个解释变量时**：若数据的多维空间中存在一个平面，平面一侧所有观测 $y=0$、另一侧所有观测 $y=1$，则至少有一个 ML 参数估计为无穷。实践中软件通常报告一个「不恰当」的有限值：迭代若干轮后，对数似然在工作估计处看起来很平，收敛准则被满足；由于曲率接近 0，标准误被报告得极大。

```html
<div class="viz" id="viz-separation" data-viz>
<div class="viz-head"><p class="viz-title">图 5.6　完全分离：数据、拟合曲线与轮廓对数似然</p><p class="viz-sub">原书图 5.2 的重新绘制（玩具数据，非原书真实研究）。左视图拖动 $\beta$，曲线越来越接近阶跃函数；右视图把 $\beta$ 的轮廓对数似然画出来，它单调上升趋向 0，说明最大值在 $\beta=\infty$。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="sep-mode">视图</label><select id="sep-mode"><option value="data">数据与拟合曲线</option><option value="lik">轮廓对数似然</option></select></div>
<div class="ctl" id="sep-beta-ctl"><label for="sep-beta">斜率 $\beta$ <output id="sep-beta-out"></output></label><input id="sep-beta" type="range" min="0.05" max="2.5" step="0.01" value="0.5"></div>
</div><div id="sep-plot"></div>
<div class="viz-readout" id="sep-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>$y=0$</span><span class="item"><span class="swatch" style="background:var(--series-2)"></span>$y=1$</span><span class="item"><span class="swatch" style="background:var(--series-3)"></span>拟合曲线 / 轮廓似然</span></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-separation');
    if(!host||!window.CDAChart) return;
    var x=[10,20,30,40,60,70,80,90], y=[0,0,0,0,1,1,1,1];
    var tb=[0.0050,0.0351,0.0652,0.0953,0.1254,0.1555,0.1856,0.2157,0.2458,0.2759,0.3060,0.3361,0.3662,0.3963,0.4264,0.4565,0.4866,0.5167,0.5468,0.5769,0.6070,0.6371,0.6672,0.6973,0.7274,0.7575,0.7876,0.8177,0.8478,0.8779,0.9080,0.9381,0.9682,0.9983,1.0284,1.0585,1.0886,1.1187,1.1488,1.1789,1.2090,1.2391,1.2692,1.2993,1.3294,1.3595,1.3896,1.4197,1.4498,1.4799,1.5100,1.5401,1.5702,1.6003,1.6304,1.6605,1.6906,1.7207,1.7508,1.7809,1.8110,1.8411,1.8712,1.9013,1.9314,1.9615,1.9916,2.0217,2.0518,2.0819,2.1120,2.1421,2.1722,2.2023,2.2324,2.2625,2.2926,2.3227,2.3528,2.3829,2.4130,2.4431,2.4732,2.5033,2.5334,2.5635,2.5936,2.6237,2.6538,2.6839,2.7140,2.7441,2.7742,2.8043,2.8344,2.8645,2.8946,2.9247,2.9548,2.9849];
    var tl=[-5.06390,-2.90878,-1.72576,-1.08465,-0.71779,-0.49319,-0.34752,-0.24894,-0.18023,-0.13140,-0.09625,-0.07071,-0.05206,-0.03839,-0.02834,-0.02093,-0.01547,-0.01144,-0.00846,-0.00625,-0.00463,-0.00342,-0.00253,-0.00187,-0.00139,-0.00103,-0.00076,-0.00056,-0.00042,-0.00031,-0.00023,-0.00017,-0.00012,-0.00009,-0.00007,-0.00005,-0.00004,-0.00003,-0.00002,-0.00002,-0.00001,-0.00001,-0.00001,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,-0.00000,0.00000];
    function draw(){
      var mode=document.getElementById('sep-mode').value;
      var beta=+document.getElementById('sep-beta').value;
      document.getElementById('sep-beta-out').textContent=beta.toFixed(2);
      document.getElementById('sep-beta-ctl').style.display=(mode==='data')?'':'none';
      var C=window.CDAChart.Chart;
      if(mode==='data'){
        var c=new C(document.getElementById('sep-plot'),{
          height:320,xDomain:[0,100],yDomain:[-0.06,1.06],xLabel:'解释变量 x',yLabel:'y 与 P(Y = 1)',
          xTickValues:[0,20,40,60,80,100],yTickValues:[0,0.5,1],yFormat:function(v){return v.toFixed(1)}
        });
        c.setScales([0,100],[-0.06,1.06]).axes();
        c.vline(50,{color:'var(--ink-3)',dash:'4 4',label:'x = 50'});
        var pts=[];
        for(var j=0;j<=240;j++){
          var xx=100*j/240;
          pts.push([xx,1/(1+Math.exp(-(beta*(xx-50))))]);
        }
        c.line(pts,{color:'var(--series-3)',width:3});
        c.dots(x.filter(function(v,i){return y[i]===0}).map(function(v){return [v,0]}),{color:'var(--series-1)',r:5,ring:true});
        c.dots(x.filter(function(v,i){return y[i]===1}).map(function(v){return [v,1]}),{color:'var(--series-2)',r:5,ring:true});
        var p40=1/(1+Math.exp(-(beta*(40-50)))), p60=1/(1+Math.exp(-(beta*(60-50))));
        document.getElementById('sep-read').innerHTML='<p>当前 $\\beta='+beta.toFixed(2)+'$，取 $\\alpha=-50\\beta$，使 $\\pi=0.5$ 落在 $x=50$。$\\hat\\pi(40)='+p40.toFixed(4)+'$，$\\hat\\pi(60)='+p60.toFixed(4)+'$。</p><p>$\\beta$ 越大，曲线越接近「$x\\le40$ 时 0、$x\\ge60$ 时 1」的阶跃函数；对数似然随之增大。把滑块拉到最大，仍只是有限近似——真正的 ML 估计是 $\\beta=\\infty$。</p>';
      }else{
        var c=new C(document.getElementById('sep-plot'),{
          height:320,xDomain:[0,3.05],yDomain:[-5.8,0.2],xLabel:'β',yLabel:'归一化轮廓对数似然 L(β) − L(∞)',
          xTickValues:[0,0.5,1,1.5,2,2.5,3],yTickValues:[-5,-4,-3,-2,-1,0],
          yFormat:function(v){return v.toFixed(0)}
        });
        c.setScales([0,3.05],[-5.8,0.2]).axes();
        c.hline(-1.92,{color:'var(--series-2)',dash:'5 4',label:'95% 阈值 −1.92'});
        c.vline(0.0588,{color:'var(--series-2)',dash:'3 4',label:'下界 0.059'});
        var pts=[[0,-5.545]];
        for(var k=0;k<tb.length;k++) pts.push([tb[k],tl[k]]);
        c.line(pts,{color:'var(--series-3)',width:3});
        c.dots([[2.363,0]],{color:'var(--series-1)',r:5,ring:true});
        c.label(2.363,0,'R 报告 2.36',{anchor:'end',dx:-8,dy:-10,color:'var(--series-1)'});
        document.getElementById('sep-read').innerHTML='<p>轮廓对数似然随 $\\beta$ 单调上升，越来越接近 0，但永远达不到 0（只有 $\\beta=\\infty$ 才达到）。曲线与 $-1.92$ 的交点约在 $\\beta=0.059$。</p><p>LR 统计量：$H_0:\\beta=0$ 处 $2[L(\\infty)-L(0)]=11.09$，$df=1$，$P=0.00087$。轮廓 95% 区间是 $(0.059,\\infty)$：下界有限，上界无穷。R 报告的 $\\hat\\beta=2.36$、$SE=5805.94$ 只是有限迭代的产物；Wald $z=0$、$P=1$ 完全没有意义。</p>';
      }
    }
    host.__redraw=draw;
    host.querySelectorAll('select,input').forEach(function(x){x.addEventListener('input',draw);x.addEventListener('change',draw)});
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>
```

### 5.3.2 示例：玩具数据中的无穷估计

对图 5.2 的数据，R 经 25 次 Fisher 得分迭代后给出：

```text
              Estimate Std. Error z value Pr(>|z|)
(Intercept)   -118.158 296046.187       0        1
x                2.363   5805.939       0        1

Null deviance: 1.1090e+01  on 7  degrees of freedom
Residual deviance: 2.1827e-10  on 6  degrees of freedom
Number of Fisher Scoring iterations: 25
```

尽管 $\hat\beta=\infty$，R 报告 $2.36$，SE $=5805.94$。巨大的 SE 使 Wald 统计量 $z=\hat\beta/SE$ 毫无用处：本例 $z=0$，P 值为 1。

**但似然比检验仍然有效。** 空模型偏差 $11.09$，残差偏差约 $0$，差 $11.09$，$df=1$，$P=0.00087$。这为「$\beta>0$」提供了极强证据。$\beta$ 的 95% 轮廓似然区间是 $(0.059,\infty)$，对应「$x$ 增加 1 单位，优势至少乘以 $e^{0.059}=1.06$」。上端点无穷，反映似然函数一路增大到 $\hat\beta=\infty$。

**要点：** 当估计无穷时，不要看 Wald；用 LR 检验与轮廓似然区间。软件报告的有限系数只是数值近似的「停靠点」，不是 ML 估计。

### 5.3.3 分类预测变量下的稀疏数据与无穷效应

无穷估计也会出现在分类解释变量上。只有一个二元解释变量 $x$ 时，数据是 $2\times2$ 列联表；logistic 模型的 $\hat\beta$ 就是样本对数优势比。

- 四个格子计数之一为 0：$\hat\beta=\pm\infty$，呈现**准完全分离**（一组有两种结局，另一组只有失败或只有成功）。
- 一组只有成功、另一组只有失败：**完全分离**，同样 $\hat\beta=\pm\infty$。
- 两组都没有成功或都没有失败：样本优势比是 $0/0$，$\hat\beta$ **不存在**。

多个分类解释变量时，数据是多维列联表。格子数很多时，多数格子计数很小，许多可能为 0。这样的表叫**稀疏表**；计数为 0 的格子叫**空格子**。空格子在总体中的真实概率几乎总是正的；若样本足够大，就会出现正计数。为了强调这一点，常称为**抽样零**（sampling zero）。

取决于模型，抽样零可能也可能不导致无穷估计。**当与模型中某项对应的任一边际计数为 0 时，该项就会出现无穷估计。** 例如模型含 $p$ 个主效应因子时，若把 $Y$ 与某个因子联系起来的二维边际表中有一个零计数，就会出现无穷 ML 估计；若模型还含 $x_1x_2$ 交互，则三维表中某个格子计数为 0 时，相应效应可能为无穷。当所有格子计数都为正时，所有参数估计必定有限。

### 5.3.4 示例：子宫内膜癌分级的危险因素

一项纳入 79 名患者的子宫内膜癌研究分析 $y=$ 组织学分级（0=低，1=高）与三个危险因素：$x_1=$ 新血管生成（1=存在，0=不存在）、$x_2=$ 子宫动脉搏动指数（0–49）、$x_3=$ 子宫内膜高度（0.27–3.61）。表 5.4 只展示部分数据；完整 79 行可从 `brglm2::endometrial` 获得，本课已核对：$\mathrm{NV}=1$ 的 13 名患者全部 $y=1$，$\mathrm{NV}=0$ 的 66 名中 49 名 $y=0$、17 名 $y=1$。

主效应模型：

$$\operatorname{logit}[P(Y=1)]=\beta_0+\beta_1x_1+\beta_2x_2+\beta_3x_3.\tag{5.6}$$

由于 $\mathrm{NV}=1$ 组没有 $y=0$，数据呈现**准完全分离**，$\beta_1$ 的 ML 估计为 $\infty$。R 输出：

```text
              Estimate Std. Error z value Pr(>|z|)
(Intercept)    4.30452    1.63730   2.629 0.008563
NV            18.18556 1715.75089   0.011 0.991543
PI            -0.04218    0.04433  -0.952 0.341333
EH            -2.90261    0.84555  -3.433 0.000597

Null deviance: 104.903  on 78  degrees of freedom
Residual deviance:  55.393  on 75  degrees of freedom
```

尽管 $\hat\beta_1=\infty$，仍可对 $\beta_1$ 做推断：

- LR 统计量 $9.36$，$df=1$，$P=0.0022$；
- 95% 轮廓似然区间 $(1.28,\infty)$；
- 结论：$\beta_1>0$，效应很大——**不要看 Wald P 值 $0.9915$**。

其余 ML 估计不受准完全分离影响。预测能力大部分来自 EH：完整模型的 $R=0.745$，仅 EH 的模型 $R=0.692$；AUC 分别为 $0.907$ 与 $0.895$。更复杂的模型没有改善拟合。

**这条数据的教学价值。** 它同时展示了三件事：(1) 分离不罕见，尤其是小样本、强效应、稀疏分类变量；(2) Wald 与 LR 可以给出完全相反的结论；(3) 分离只影响与「零边际」对应的那个参数，其他参数仍可估计。下一节的三种方法，都是在这种情形下给出有限、可解释的估计。

---

## 5.4 logistic 回归的贝叶斯推断、惩罚似然与条件似然

拟合 logistic 模型并做推断，除了 ML 频率学派，还有别的选择。它们产生的估计量偏倚更小，并且在 ML 估计无穷时能取有限值。本节介绍三类：贝叶斯建模、Firth 惩罚似然、条件似然。

### 5.4.1 贝叶斯建模：先验分布的设定

贝叶斯推断把 $\{\beta_j\}$ 视为随机变量，通常取相互独立的正态先验：

$$\beta_j\sim N(\mu_j,\sigma_j^2).$$

多数分析取 $\mu_j=0$，并取较大的 $\sigma_j$，使先验对结果影响较小；此时结果在实质上与频率学派接近。但「较大」是相对的：当似然在某一个参数方向上非常平坦时，后验均值会高度依赖先验的 $\sigma$。下一个例子就展示这种敏感性。

### 5.4.2 示例：子宫内膜癌的危险因素（再论）

沿用 5.3.4 的 79 例数据。为了让两个定量变量的效应大小可比，先把 PI 与 EH 标准化；为了贝叶斯先验的对称性，把 $x_1$ 从 $(0,1)$ 编码改为 $(-0.5,0.5)$，记作 NV2。这样两个新生血管组的 logit 有相同的先验均值与先验方差，而 $\beta_1$ 仍是条件对数优势比。

标准化后的 ML 拟合：

```text
             Estimate Std. Error z value Pr(>|z|)
(Intercept)    7.8411   857.8755   0.009   0.9927
NV2           18.1856  1715.7509   0.011   0.9915
PI2           -0.4217     0.4432  -0.952   0.3413
EH2           -1.9219     0.5599  -3.433   0.0006
```

NV2 的 ML 估计仍是无穷；标准化只改变尺度，不改变分离。

**贝叶斯拟合（MCMC，10,000,000 次迭代）。** 取 $\mu=0$，先验标准差 $\sigma=10$（先验方差 100）：

```text
               Mean     SD    2.5%     97.5%
(Intercept)  3.2114 2.5585 -0.3453   9.3351
NV2          9.1134 5.0921  2.1065  21.3190
PI2         -0.4723 0.4540 -1.4132   0.3664
EH2         -2.1381 0.5935 -3.4015  -1.0815
```

后验均值 $9.12$（SD $5.10$），95% 等尾后验区间 $(2.1,21.3)$。基于后验均值，有新生血管时高组织学分级的估计优势是无新生血管时的 $\exp(9.12)=9136$ 倍。区间不延伸到 $\infty$，但很宽，反映似然很平、先验也相对平坦。$\beta_2,\beta_3$ 的推断与 ML 实质相同。

对应频率学派单侧检验 $H_0:\beta_1=0$ 对 $H_a:\beta_1>0$ 的 P 值，贝叶斯给出后验概率 $P(\beta_1\le0\mid\text{data})\approx0.0002$。这与单侧 LR P 值 $0.001$ 方向一致：都提供很强的证据。

**信息先验。** 若取 $\sigma=1$、$\mu=0$，几乎全部先验概率使 $\exp(\beta_1)$ 落在 $\exp(-3)=0.05$ 与 $\exp(3)=20$ 之间。后验均值变为 $1.65$（SD $0.69$），95% 区间 $(0.33,3.05)$。样本里 13 例 NV=1 全部 $y=1$，频率学派说「不能排除任意大的正值」；但若先验强烈相信 $|\beta_1|<3$，后验上界就被拉到约 3。

**这不是「贝叶斯更对」或「频率学派更对」。** 两者回答的问题不同：频率学派报告「在重复抽样下，哪些 $\beta_1$ 值与数据相容」；贝叶斯报告「在给定先验下，$\beta_1$ 的后验分布」。先验的强弱必须报告，否则读者无法判断结果的来源。

### 5.4.3 惩罚似然减小 logistic 回归的偏倚

正则化方法修改 ML，在可能不稳定的情形（高度稀疏的列联表、分离）下给出合理估计。一种做法是在对数似然上加一项：

$$L^*(\beta)=L(\beta)-s(\beta),\tag{5.7}$$

其中 $s(\cdot)$ 在 $\beta$ 的各元素「越平滑」（例如一致地越接近 0）时越小。最大化 $L^*$ 称为**惩罚似然**，它把 ML 估计向 0 收缩。

David Firth（1993）指出，logistic 回归的 ML 估计量偏向远离 0 的一侧，并提出一种减小该偏倚的惩罚项。最大化 Firth 惩罚对数似然得到的估计**始终存在且唯一**。惩罚似然估计通常比 ML 更可信，尤其在 ML 估计无穷或严重受多重共线性影响时。

**教学补充：Firth 惩罚的形式。** 对参数 $\beta$，Firth 惩罚为 $s(\beta)=\tfrac12\log|I(\beta)|$，其中 $I(\beta)$ 是 Fisher 信息矩阵。它不是随意选的「岭惩罚」，而是使估计的一阶偏倚消失的 Jeffreys 先验型惩罚。实现上，`logistf` 用修正得分方程迭代；`brglm2` 也提供 Firth 拟合。本书不要求推导，只要求知道它「把 ML 向 0 收缩、在分离时仍有限」。

### 5.4.4 示例：子宫内膜癌的危险因素（再论）

对标准化数据拟合 Firth 惩罚 logistic：

```text
                  coef  se(coef) lower 0.95 upper 0.95
(Intercept)  0.3080221 0.7585398 -0.9754702  2.7888475
NV2          2.9292730 1.4649738  0.6097244  7.8546317
PI2         -0.3474416 0.3788410 -1.2443165  0.4044667
EH2         -1.7243006 0.4990014 -2.8903284 -0.8162243
```

$\beta_1$ 的最大惩罚似然估计是 $2.93$，95% 轮廓惩罚似然区间 $(0.61,7.85)$。与 ML 的 $\hat\beta_1=\infty$、普通轮廓区间 $(1.28,\infty)$ 相比，明显向 0 收缩；其余估计变化不大。

```html
<div class="viz" id="viz-endo-shrink" data-viz>
<div class="viz-head"><p class="viz-title">图 5.7　子宫内膜癌 NV 效应：ML、贝叶斯与 Firth 的收缩</p><p class="viz-sub">原书表 5.5 与图 5.3 的重新绘制（本课 R 实跑，MCMC 10,000,000 次）。左视图比较四种估计与区间；右视图是 NV2 的归一化轮廓对数似然，单调上升趋向 0，说明 ML 在 $\beta=\infty$。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="es-mode">视图</label><select id="es-mode"><option value="shrink">估计与区间</option><option value="prof">轮廓似然</option></select></div>
</div><div id="es-plot"></div>
<div class="viz-readout" id="es-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>点估计</span><span class="item"><span class="swatch" style="background:var(--series-2)"></span>95% 区间</span><span class="item"><span class="swatch" style="background:var(--ink-3)"></span>$\beta=0$</span></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-endo-shrink');
    if(!host||!window.CDAChart) return;
    var eb=[0.0,0.2,0.4,0.6,0.8,1.0,1.2,1.4,1.6,1.8,2.0,2.2,2.4,2.6,2.8,3.0,3.2,3.4,3.6,3.8,4.0,4.2,4.4,4.6,4.8,5.0,5.2,5.4,5.6,5.8,6.0,6.2,6.4,6.6,6.8,7.0,7.2,7.4,7.6,7.8,8.0,8.2,8.4];
    var el=[-4.6788,-4.1252,-3.6199,-3.1615,-2.7482,-2.3778,-2.0480,-1.7560,-1.4993,-1.2747,-1.0796,-0.9109,-0.7659,-0.6419,-0.5363,-0.4469,-0.3715,-0.3082,-0.2551,-0.2109,-0.1740,-0.1434,-0.1181,-0.0971,-0.0798,-0.0656,-0.0538,-0.0442,-0.0362,-0.0297,-0.0243,-0.0200,-0.0164,-0.0134,-0.0110,-0.0090,-0.0074,-0.0060,-0.0049,-0.0040,-0.0033,-0.0027,-0.0022];
    function draw(){
      var mode=document.getElementById('es-mode').value;
      var C=window.CDAChart.Chart;
      if(mode==='shrink'){
        var rows=[
          {lab:'ML',est:21.6,lo:1.284,hi:21.6,y:4,inf:true},
          {lab:'Bayes σ=10',est:9.113,lo:2.107,hi:21.319,y:3,inf:false},
          {lab:'Bayes σ=1',est:1.650,lo:0.327,hi:3.049,y:2,inf:false},
          {lab:'Firth',est:2.929,lo:0.610,hi:7.855,y:1,inf:false}
        ];
        var c=new C(document.getElementById('es-plot'),{
          height:330,margin:{top:16,right:20,bottom:44,left:120},xDomain:[0,22.6],yDomain:[0.4,4.6],xLabel:'β₁（NV 效应）',yLabel:'方法',
          xTickValues:[0,5,10,15,20],yTickValues:[1,2,3,4],
          yFormat:function(v){return rows[4-v].lab},xFormat:function(v){return v.toFixed(0)}
        });
        c.setScales([0,22.6],[0.4,4.6]).axes();
        c.vline(0,{color:'var(--ink-3)',dash:'4 4',label:'β = 0'});
        c.vline(1.284,{color:'var(--series-2)',dash:'2 4'});
        rows.forEach(function(r){
          if(r.inf){
            c.line([[r.lo,r.y],[r.hi,r.y]],{color:'var(--series-2)',width:3});
            c.dots([[r.lo,r.y],[r.hi,r.y]],{color:'var(--series-2)',r:4,ring:true});
            c.label(r.hi,r.y,'∞',{anchor:'start',dx:4,dy:0,color:'var(--series-2)'});
            c.label(r.lo,r.y,'1.28',{anchor:'middle',dy:14,color:'var(--ink-2)'});
          }else{
            c.errorBar(r.est,r.lo,r.hi,r.y,{color:'var(--series-2)',width:3,cap:6,size:5});
            c.dots([[r.est,r.y]],{color:'var(--series-1)',r:6,ring:true});
            c.label(r.est,r.y,r.est.toFixed(2)+' ['+r.lo.toFixed(2)+', '+r.hi.toFixed(2)+']',{anchor:'middle',dy:-13,color:'var(--ink-2)'});
          }
        });
        document.getElementById('es-read').innerHTML='<p>ML：$\\hat\\beta_1=\\infty$，轮廓区间 $(1.28,\\infty)$。Bayes $\\sigma=10$：均值 $9.11$，区间 $(2.11,21.32)$。Bayes $\\sigma=1$：均值 $1.65$，区间 $(0.33,3.05)$。Firth：$2.93$，区间 $(0.61,7.85)$。</p><p>三种方法都把无穷拉回有限，但机制不同：贝叶斯靠先验把后验收缩；Firth 靠惩罚似然修正一阶偏倚；频率学派的轮廓区间仍然保留 $\\infty$ 作为上界。先验越强（$\\sigma$ 越小），收缩越厉害——这不是「数据说了算」，而是先验与数据的合成。</p><p>报告时必须同时写清方法与先验（或惩罚）。只说「估计为 2.93」而不说是 Firth，读者会误以为是 ML。</p>';
      }else{
        var c=new C(document.getElementById('es-plot'),{
          height:330,xDomain:[0,8.5],yDomain:[-5,0.3],xLabel:'β₁（NV2）',yLabel:'归一化轮廓对数似然',
          xTickValues:[0,2,4,6,8],yTickValues:[-5,-4,-3,-2,-1,0],
          yFormat:function(v){return v.toFixed(0)}
        });
        c.setScales([0,8.5],[-5,0.3]).axes();
        c.hline(-1.92,{color:'var(--series-2)',dash:'5 4',label:'95% 阈值 −1.92'});
        c.vline(1.284,{color:'var(--series-2)',dash:'3 4',label:'下界 1.28'});
        c.vline(2.929,{color:'var(--series-1)',dash:'2 4',label:'Firth 2.93'});
        var pts=[];
        for(var k=0;k<eb.length;k++) pts.push([eb[k],el[k]]);
        c.line(pts,{color:'var(--series-3)',width:3});
        c.label(8.2,el[el.length-1],'→ 0（β→∞）',{anchor:'end',dx:-4,dy:-10,color:'var(--series-3)'});
        document.getElementById('es-read').innerHTML='<p>曲线在 $\\beta_1=0$ 处为 $-4.68$，即 $2[L(\\infty)-L(0)]=9.36$；在 $\\beta_1=1.28$ 处约为 $-1.92$，对应 $2\\Delta L=3.84$。曲线随 $\\beta_1$ 增大单调上升趋向 0，所以 95% 轮廓区间是 $(1.28,\\infty)$。</p><p>Firth 估计 $2.93$ 落在曲线较平的区域；它的惩罚区间 $(0.61,7.85)$ 是另一条曲线（惩罚似然）的反演，不是这条普通轮廓曲线的水平截距。两条曲线不能混读。</p>';
      }
    }
    host.__redraw=draw;
    host.querySelectorAll('select').forEach(function(x){x.addEventListener('change',draw)});
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>
```

### 5.4.5 条件似然与条件 logistic 回归

当 $n$ 相对参数个数较大时，ML 通常表现良好；当 $n$ 小或参数非常多时，条件极大似然可以改进推断。

条件似然用一个**条件似然函数**处理主要关心的参数，同时消去其他参数——所谓的**滋扰参数**。消去的方法是：寻找一个以「潜在样本」为条件的数据概率分布，这些潜在样本关于滋扰参数提供的信息与观测样本相同。于是条件分布只依赖于感兴趣的参数，常规的似然比检验和置信区间仍可使用。

**典型情形：大量个体截距。** 纵向研究中，设 $y_{it}$ 与 $x_{it}$ 是个体 $i$ 在时刻 $t$ 的反应与解释变量。模型

$$\operatorname{logit}[P(Y_{it}=1)]=\alpha_i+\beta x_{it}\tag{5.8}$$

给每个人一个自己的截距 $\alpha_i$，允许在给定 $x$ 时个体之间的成功概率不同（可能因为未纳入的其他变量）。对 $n$ 个人，模型有 $n+1$ 个参数。条件似然可以在对 $\beta$ 做推断之前消去 $\{\alpha_i\}$。第 8 章将在配对与病例对照研究中使用这样的模型。

**为什么能消去？** 以配对二分类数据为例，把「一个个体的两次观测」或「一对配对个体」视为一层；在每层内，条件于「总共出现多少个 $y=1$」，$\alpha_i$ 从条件概率中约掉，只剩 $\beta$。这就是条件 logistic 回归（clogit）的计算基础。R 的 `survival::clogit()` 与 SAS 的 `PROC LOGISTIC`（strata 语句）都实现它。

### 5.4.6 条件 logistic 回归与列联表的精确检验

对分类解释变量，条件似然可以产生**精确抽样分布**，P 值不再依赖正态或卡方近似。之所以可能，是因为条件化把滋扰参数从似然中消去。寻找并使用精确分布计算量大，但已有软件（SAS `PROC LOGISTIC`、StatXact、LogXact、R 的 `clogit` 与 `logistix` 等）。

**$2\times2$ 表的例子。** 当 $x$ 是二元指示变量时，模型 $\operatorname{logit}[P(Y=1)]=\alpha+\beta x$ 适用于 $2\times2$ 列联表。通常的抽样模型把两行的 $Y$ 视为独立二项样本，行合计固定。检验 $H_0:\beta=0$ 时，$\alpha$ 是滋扰参数，它对应列合计（$y=1$ 与 $y=0$ 的相对数目）。再对列合计条件化，就把 $\alpha$ 从似然中消去；同时固定两组边际合计，$n_{11}$ 服从**超几何分布**，其概率不依赖 $\alpha$。由此得到的精确检验就是 **Fisher 精确检验**（2.6.1 节）。

对多维列联表，条件 logistic 回归可以消去其他模型参数，对感兴趣的参数做精确推断。细节超出本书范围，参见 Agresti (2013, Section 7.3)。

**三种补救方法的定位：**

| 方法 | 核心思路 | 何时优先 | 代价 |
|---|---|---|---|
| 贝叶斯 | 先验 + 后验，收缩到有限值 | 有合理先验；需要概率陈述 | 结果依赖先验；MCMC 计算 |
| Firth 惩罚 | 修正一阶偏倚，估计总存在 | 分离、稀疏表、共线性；想要频率学派性质 | 惩罚区间需专门软件 |
| 条件似然 | 消去滋扰参数，精确推断 | 大量个体截距；配对/分层；精确检验 | 只对特定参数；计算量大 |

---

## 5.5 替代链接函数：线性概率模型与 probit 模型

logistic 回归是二元反应最常用的模型，但不是唯一。其他链接有时更合适，解释也可能更简单。本节介绍两种：线性概率模型（identity 链接）与 probit 模型（正态分位数链接）。

### 5.5.1 线性概率模型

含多个解释变量时，线性概率模型（LPM）为

$$P(Y=1)=\alpha+\beta_1x_1+\cdots+\beta_px_p.\tag{5.9}$$

成功概率对每个 $x_j$ 线性变化。它是二项随机成分 + **恒等链接**的 GLM。

**根本限制：值域。** 线性预测子可以取整个实数轴，但概率必须在 $[0,1]$。当某些观测的估计概率越界时，二项 ML 的迭代算法会失败，软件通常报「lack of convergence」。若忽略 $Y$ 的二元性、直接用普通最小二乘，$\{\hat\beta_j\}$ 是最小二乘估计；它们存在，因为正态随机变量的均值可以是任意实数。但拟合概率仍可能越界。

**优点：** 效应就是概率尺度上的斜率，直接、好解释；它的数值通常与对应 logistic 模型的平均边际效应（4.5.2 节）相近。**缺点：** 可能给出无意义的概率；误差方差非恒定；对 $y$ 的二元性利用不充分。

### 5.5.2 示例：政治意识形态与对进化论的信仰

2016 年综合社会调查问：「人类由早期动物物种进化而来，对还是错？」令 $y=1$ 为「对」，$x=$ 政治意识形态（1=极保守，…，7=极自由）。分组数据为：

| 意识形态 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 相信（true） | 11 | 46 | 70 | 241 | 78 | 89 | 36 |
| 不相信（false） | 37 | 104 | 72 | 214 | 36 | 24 | 6 |

线性概率模型的 ML 拟合：

$$\hat P(Y=1)=0.1084+0.1101x.$$

本机输出：

```text
             Estimate Std. Error z value Pr(>|z|)
(Intercept) 0.108437   0.038932   2.785  0.00535
ideology    0.110102   0.008971  12.273  < 2e-16
```

意识形态每向自由方向增加 1 个单位，相信进化论的估计概率增加 $0.110$。对应的 logistic 拟合是

$$\operatorname{logit}[\hat P(Y=1)]=-1.7566+0.4942x,$$

平均边际效应为 $0.1108$（按样本量加权），与 LPM 的斜率 $0.1101$ 几乎相同。LPM 的拟合概率从极保守的 $0.2185$ 到极自由的 $0.8791$，很好地描述了样本比例；分组版本的 LPM 偏差为 $3.45$（$df=5$），与 logistic 的 $3.72$（$df=5$）接近。

**注意：** 这里的 LPM 是在分组数据上用二项 ML 拟合的（`quasi(link=identity, variance="mu(1-mu)")`），不是普通 OLS。若用 OLS，系数会略有不同（截距 $0.1055$、斜率 $0.1109$），但解释相同。书中两条都报告，是为了说明「收敛失败时可以用 OLS 兜底」。

### 5.5.3 probit 模型与正态潜在变量模型

probit 模型为

$$\operatorname{probit}[P(Y=1)]=\alpha+\beta_1x_1+\cdots+\beta_px_p,\tag{5.10}$$

其中 $\operatorname{probit}(p)=\Phi^{-1}(p)$，$\Phi$ 是标准正态 cdf。例如 $\operatorname{probit}(0.05)=-1.645$，因为标准正态有 5% 落在 $-1.645$ 以下；$\operatorname{probit}(0.5)=0$，$\operatorname{probit}(0.95)=1.645$，$\operatorname{probit}(0.975)=1.96$。

**潜在变量解释。** 许多二元变量是对一个不可观测连续变量的粗略测量。设潜在变量 $y^*$ 满足

$$y^*=\alpha+\beta_1x_1+\cdots+\beta_px_p+\epsilon,\qquad y=\begin{cases}0,&y^*\le\tau,\\1,&y^*>\tau,\end{cases}\tag{5.11}$$

其中 $\tau$ 是未知阈值。若 $\epsilon$ 在所有 $x$ 上同方差且服从正态分布，则观测到的二元反应必然满足 probit 模型。进一步，若把潜在反应缩放使 $\operatorname{var}(\epsilon)=1$，则 probit 系数与潜在变量模型中的系数相同。于是 $\hat\beta_j$ 可解释为：调整其他变量后，$x_j$ 每增加 1 单位，$E(y^*)$ 的估计变化；等价地，是 $y^*$ 分布平移的「标准差个数」。

若 $\operatorname{var}(\epsilon)$ 不是 1，则 $\hat\beta_j$ 是「标准差个数」的估计，需要除以 $\sqrt{\operatorname{var}(\epsilon)}$ 才能还原潜在尺度；本书约定 $\operatorname{var}(\epsilon)=1$。

### 5.5.4 示例：打鼾与心脏病（再论）

表 3.1 的数据：$x=$ 打鼾水平得分 $(0,2,4,5)$，$y=$ 是否有心脏病。probit 的 ML 拟合为

$$\operatorname{probit}[\hat P(Y=1)]=-2.0606+0.1878x.$$

本机输出：

```text
             Estimate Std. Error z value Pr(>|z|)
(Intercept) -2.06055    0.07017 -29.367  < 2e-16
x            0.18777    0.02348   7.997 1.28e-15

Null deviance: 65.9045  on 3  degrees of freedom
Residual deviance:  1.8716  on 2  degrees of freedom
```

对潜在变量 $y^*$，$x$ 每增加 1 单位，$E(y^*)$ 增加 $0.188$ 个标准差；从 $x=0$ 到 $x=5$，潜在分布上移 $5(0.188)=0.94$ 个标准差。

$x=0$ 时 probit $=-2.06$，对应概率 $\Phi(-2.06)=0.0197$；$x=5$ 时 probit $=-1.12$，对应概率 $0.1310$。本机拟合概率为 $0.01967,0.04599,0.09519,0.13100$。

**logit 与 probit 的比较。** 同一数据的 logit 拟合为 $\operatorname{logit}[\hat P]=-3.8662+0.3973x$，残差偏差 $2.81$（$df=2$）；probit 偏差 $1.87$（$df=2$）。两者都拟合得不错，probit 略好，但差异很小。logit 斜率 $0.3973$ 是 probit 斜率 $0.1878$ 的 $2.12$ 倍。

```html
<div class="viz" id="viz-links" data-viz>
<div class="viz-head"><p class="viz-title">图 5.8　三种链接：线性概率、logit 与 probit</p><p class="viz-sub">两套原书数据的重新绘制（进化论数据来自 3.4.2 节，打鼾数据来自表 3.1；曲线由本课 R 实跑拟合）。切换数据集与曲线，比较同一数据上三种链接的拟合与解释。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="lk-data">数据</label><select id="lk-data"><option value="evo">进化论数据（7 个水平）</option><option value="snore">打鼾数据（4 个水平）</option></select></div>
<div class="ctl"><label><input type="checkbox" id="lk-lpm" checked> 线性概率</label></div>
<div class="ctl"><label><input type="checkbox" id="lk-logit" checked> logit</label></div>
<div class="ctl"><label><input type="checkbox" id="lk-probit" checked> probit</label></div>
</div><div id="lk-plot"></div>
<div class="viz-readout" id="lk-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>观察比例</span><span class="item"><span class="swatch" style="background:var(--series-2)"></span>线性概率</span><span class="item"><span class="swatch" style="background:var(--series-3)"></span>logit</span><span class="item"><span class="swatch" style="background:var(--series-4)"></span>probit</span></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-links');
    if(!host||!window.CDAChart) return;
    var data={
      evo:{x:[1,2,3,4,5,6,7],p:[0.22917,0.30667,0.49296,0.52967,0.68421,0.78761,0.85714],
        lpm:[0.21854,0.32864,0.43874,0.54885,0.65895,0.76905,0.87915],
        logit:[-1.75658,0.49422],probit:[-1.07874,0.30361],
        xd:[0.8,7.2],yd:[0,1],xt:[1,2,3,4,5,6,7],yt:[0,0.25,0.5,0.75,1],xl:'政治意识形态（1=极保守，7=极自由）'},
      snore:{x:[0,2,4,5],p:[0.01740,0.05486,0.09859,0.11811],
        lpm:[0.01687,0.05695,0.09703,0.11707],
        logit:[-3.8662,0.3973],probit:[-2.06055,0.18777],
        xd:[-0.1,5.2],yd:[0,0.15],xt:[0,1,2,3,4,5],yt:[0,0.05,0.10,0.15],xl:'打鼾水平得分'}
    };
    function draw(){
      var key=document.getElementById('lk-data').value;
      var d=data[key];
      var showL=document.getElementById('lk-lpm').checked;
      var showG=document.getElementById('lk-logit').checked;
      var showP=document.getElementById('lk-probit').checked;
      var C=window.CDAChart.Chart;
      var c=new C(document.getElementById('lk-plot'),{
        height:330,xDomain:d.xd,yDomain:d.yd,xLabel:d.xl,yLabel:'P(Y = 1)',
        xTickValues:d.xt,yTickValues:d.yt,
        yFormat:function(v){return v.toFixed(key==='snore'?2:2)}
      });
      c.setScales(d.xd,d.yd).axes();
      var grid=[];for(var j=0;j<=180;j++){grid.push(d.xd[0]+(d.xd[1]-d.xd[0])*j/180)}
      if(showL){
        var lp=grid.map(function(xx){
          var i=(key==='evo')?(xx-1):(xx/1.25);
          var v=d.lpm[0];
          if(key==='evo'){v=d.lpm[0]+(d.lpm[6]-d.lpm[0])*(xx-1)/6}
          else{v=d.lpm[0]+(d.lpm[3]-d.lpm[0])*(xx)/5}
          return [xx,v];
        });
        c.line(lp,{color:'var(--series-2)',width:2.5,dash:'6 4'});
      }
      if(showG){
        var lg=grid.map(function(xx){return [xx,1/(1+Math.exp(-(d.logit[0]+d.logit[1]*xx)))]});
        c.line(lg,{color:'var(--series-3)',width:3});
      }
      if(showP){
        var pg=grid.map(function(xx){return [xx,0.5*(1+erf((d.probit[0]+d.probit[1]*xx)/Math.SQRT2))]});
        c.line(pg,{color:'var(--series-4)',width:2.5});
      }
      c.dots(d.x.map(function(xx,i){return [xx,d.p[i]]}),{color:'var(--series-1)',r:5,ring:true});
      function erf(z){
        var t=1/(1+0.5*Math.abs(z));
        var ans=1-t*Math.exp(-z*z-1.26551223+t*(1.00002368+t*(0.37409196+t*(0.09678418+t*(-0.18628806+t*(0.27886807+t*(-1.13520398+t*(1.48851587+t*(-0.82215223+t*0.17087277)))))))));
        return z>=0?ans:-ans;
      }
      if(key==='evo'){
        document.getElementById('lk-read').innerHTML='<p>进化论数据：LPM 斜率 $0.1101$；logit 斜率 $0.4942$，平均边际效应 $0.1108$；probit 斜率 $0.3036$。三者在概率尺度上给出几乎相同的「每增加 1 个意识形态单位」的效应。</p><p>LPM 的拟合概率范围 $0.219$–$0.879$，没有越界；这是它在这组数据上可用的原因。若 $x$ 的范围更宽，LPM 的直线迟早会越过 0 或 1。</p><p>logit 与 probit 曲线几乎重合；它们的系数不同，是因为链接的尺度不同，不是效应不同。比较模型时应看拟合概率、偏差或 AIC，而不是直接比较系数大小。</p>';
      }else{
        document.getElementById('lk-read').innerHTML='<p>打鼾数据：LPM 斜率 $0.0200$；logit 斜率 $0.3973$；probit 斜率 $0.1878$。概率都很小（$<0.14$），三条曲线在观测范围内接近，LPM 也还没有越界。</p><p>probit 的潜在变量解释：$x$ 每增加 1，$E(y^*)$ 增加 $0.188$ 个标准差；正态 cdf 的参数 $\\hat\\mu=-\\hat\\alpha/\\hat\\beta=10.97$，$\\hat\\sigma=1/|\\hat\\beta|=5.33$。也就是说，$P(Y=1)=\\Phi((x-10.97)/5.33)$。</p><p>logit 斜率约是 probit 的 $2.12$ 倍。书里说「约 1.8 倍」是标准 logistic 分布 $\\sigma=\\pi/\\sqrt3\\approx1.81$ 对标准正态的尺度比；实际数据的倍数会随拟合不同而偏离这个名义值。</p>';
      }
    }
    host.__redraw=draw;
    host.querySelectorAll('select,input').forEach(function(x){x.addEventListener('input',draw);x.addEventListener('change',draw)});
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>
```

### 5.5.5 潜在变量模型蕴含二元回归模型

对 $\epsilon$ 换一个分布，潜在变量结构会产生不同的二元回归模型。**logistic 分布**看起来与正态相似，但尾部略厚；若 $\epsilon$ 服从 logistic 分布，则潜在变量模型蕴含 logit 链接与 logistic 回归。

实际中 probit 与 logistic 的拟合非常接近，因为正态与 logistic 分布本身很相似。若 logistic 拟合良好，probit 通常也良好，反之亦然。就打鼾数据，logit 偏差 $2.81$、probit 偏差 $1.87$（各 $df=2$），都不算差。

**系数尺度的关系。** 标准正态 $\mu=0,\sigma=1$；标准 logistic 分布 $\mu=0,\sigma=\pi/\sqrt3\approx1.814$。当两个模型都拟合良好时，logistic 系数约为 probit 系数的 $1.8$ 倍。这个 $1.8$ 是**分布尺度比**，不是每条数据的精确倍数：打鼾数据的实际比值是 $2.12$，因为两个模型的拟合并不完全相同。报告时应说「约」，并给出实际拟合。

### 5.5.6 二元回归模型的累积分布函数与曲线形状

潜在变量所假设的分布还决定 $P(Y=1)$ 曲线的形状。对随机变量 $Z$，其累积分布函数（cdf）$F$ 给出

$$F(z)=P(Z\le z),\qquad -\infty<z<\infty.$$

$z$ 增大时，$F(z)$ 从 0 增到 1；对连续 $Z$，cdf 曲线呈 S 形，与 logistic 曲线相似。这提示一类二元模型：

$$P(Y=1)=F(\alpha+\beta_1x_1+\cdots+\beta_px_p),\tag{5.12}$$

其中 $F$ 是某个连续分布的 cdf。此时 $F^{-1}$ 就是施加于 $P(Y=1)$ 的链接函数。

- $F=\Phi$：probit 链接；曲线呈正态 cdf 形状。
- $F$ 为标准 logistic 的 cdf：logit 链接；曲线呈 logistic cdf 形状。
- $F$ 为均匀分布的 cdf（在 $[0,1]$ 上）：恒等链接；曲线是直线（LPM）。

只有一个解释变量时，$P(Y=1)$ 的正态 cdf 参数 $(\mu,\sigma)$ 与 probit 模型参数的关系是

$$\mu=-\frac{\alpha}{\beta},\qquad \sigma=\frac{1}{|\beta|}.\tag{5.13}$$

每个 $\alpha$ 与 $\beta>0$ 的选择对应一个不同的正态分布。打鼾数据：$\hat\mu=-(-2.06055)/0.18777=10.97$，$\hat\sigma=1/0.18777=5.33$。在 $x=10.97$ 处，心脏病的估计概率为 $0.5$；但数据中打鼾水平只到 5，远低于 11，所以观测范围内的拟合概率都很小。**这是外推的典型例子：$\mu$ 在数据范围外，不能把「$x=11$ 时概率为 0.5」当作实际结论。**

---

## 5.6 logistic 回归的样本量与检验效能

许多研究的主要目的是判断某个变量是否对二元反应有影响。研究设计应确定所需样本量，以便以较高概率检测出「实际显著」大小的效应。

### 5.6.1 比较两个比例时的样本量

两组成功概率 $\pi_1,\pi_2$，检验 $H_0:\pi_1=\pi_2$。指定：

- 显著性水平 $\alpha=P(\text{Type I error})$；
- $\beta=P(\text{Type II error})$，即未能检出某个实际重要差异的概率；
- 检验效能 $=1-\beta$。

两组样本量相等时，所需样本量近似为

$$n_1=n_2=\frac{(z_{\alpha/2}+z_\beta)^2[\pi_1(1-\pi_1)+\pi_2(1-\pi_2)]}{(\pi_1-\pi_2)^2}.\tag{5.14}$$

**例：** $\pi_1=0.20$，$\pi_2=0.30$，$\alpha=0.05$，$\beta=0.10$。$z_{0.025}=1.96$，$z_{0.10}=1.28$：

$$n_1=n_2=\frac{(1.96+1.28)^2[(0.2)(0.8)+(0.3)(0.7)]}{(0.2-0.3)^2}
=\frac{10.4976\times0.37}{0.01}=388.4.$$

向上取整为 $389$ 人/组。书中说「约 400」，是同一公式的粗略说法。

同一公式也给出「对 $\pi_1-\pi_2$ 构造置信区间」所需的样本量：此时 $1-\alpha$ 是置信水平，$\beta$ 是区间包含 0（提示「可能没有效应」）的概率。因此，当实际 $\pi_1=0.20,\pi_2=0.30$ 时，要让 95% 区间只有 $0.10$ 的机会包含 0，每组约需 $400$ 人。

### 5.6.2 logistic 回归建模中的样本量

考虑检验 $H_0:\beta_1=0$，模型

$$\operatorname{logit}[P(Y=1)]=\beta_0+\beta_1x.\tag{5.15}$$

$x$ 为二元时，就是上面的两比例问题；$x$ 为连续时，所需样本量取决于 $x$ 的分布，难以精确确定。

在假定 $X$ 随机且服从正态分布时，所需样本量取决于：

- $\bar\pi$：$X$ 均值处的成功概率；
- $\theta$：均值处与「均值以上一个标准差」处的优势比；
- $\lambda=\log\theta$。

对单侧检验（Hsieh, 1989）：

$$n=\frac{[z_\alpha+z_\beta\exp(-\lambda^2/4)]^2(1+2\bar\pi\delta)}{\bar\pi\lambda^2},\tag{5.16}$$

其中

$$\delta=\frac{1+(1+\lambda^2)\exp(5\lambda^2/4)}{1+\exp(-\lambda^2/4)}.\tag{5.17}$$

$\bar\pi$ 越接近 $0.50$、$|\lambda|$ 离 0 越远，$n$ 越小。

**多元模型。** 要检测同样大小的偏效应，需要更大的 $n$。设 $R$ 是首要解释变量 $x_j$ 与模型中其余变量的多重相关，则在 (5.16) 中除以 $(1-R^2)$；$\bar\pi$ 取所有解释变量均值处的概率，$\theta$ 是 $x_j$ 在其余变量取均值时的效应。但这个结论用处有限：即使 $R=0$，向模型加入变量也会改变 logistic 模型中效应的大小（非坍缩性），所以「控制 $R^2$」只是近似。

这些公式至多给出粗略的数量级。多数应用对 $\bar\pi,\theta,R$ 只有粗糙猜测，且首要变量很可能远非正态。

### 5.6.3 示例：对心脏病的概率建模

一项研究计划考察中年人群严重心脏病概率如何依赖胆固醇 $x$。先前研究提示 $\bar\pi\approx0.08$。研究者希望检验 $H_0:\beta_1=0$ 对 $H_a:\beta_1>0$ 时，对「胆固醇每增加一个标准差带来 50% 增长」足够敏感。

均值处优势：$0.08/0.92=0.0870$。均值以上一个标准差处概率 $0.12$，优势 $0.12/0.88=0.1364$。优势比 $\theta=0.1364/0.0870=1.57$，$\lambda=\log(1.57)=0.451$。代入 (5.17) 得 $\delta\approx1.308$。取 $\alpha=0.05$（单侧 $z=1.645$）、$\beta=0.10$（$z=1.28$）：

$$n=\frac{[1.645+1.28\exp(-0.451^2/4)]^2[1+2(0.08)(1.308)]}{(0.08)(0.451^2)}
\approx608.9.$$

向上取整约 $609$。书中报告 $612$，是因为它用 $\lambda=0.450$、$\delta=1.306$ 的四舍五入值计算，得到 $611.2$，再取整为 $612$。差异来自中间舍入，不是公式不同；报告时写「约 610」即可，不必假装精确到个位。

**解释与局限。** 这个样本量是「检验一个预先指定的单侧效应」的近似，不是「模型建立」的样本量。它假定 $X$ 正态、效应在 $\log$ 尺度上恒定、没有其他变量。实际研究还要考虑失访、测量误差、混杂与多重比较；这些都会使所需样本量更大。

---


## 完整案例：子宫内膜癌危险因素的可复算分析

**问题。** 对子宫内膜癌患者，组织学分级（低级别 / 高级别）与三个候选危险因素有关：新血管生成（NV，有 / 无）、子宫动脉搏动指数（PI）与子宫内膜高度（EH）。哪些因素是独立预测因子？若某个因素的 ML 估计发散，应如何报告效应？

**数据。** 79 名患者，30 例高级别。数据取自 R 包 `brglm2::endometrial`，与书表 5.4 的变量定义一致；表 5.4 只印了部分行，包内是完整 79 行。本书网站的数据文件链接已失效，本课用包内数据复算，并逐项核对过书中的 ML 输出。NV=1 的 13 名患者全部为高级别；NV=0 的 66 名中 17 例高级别、49 例低级别。这个「一组没有失败」的结构是后面分离问题的根源。

### 步骤 1：单变量筛查

先分别拟合三个单变量 logistic 模型，用似然比检验筛掉明显无关的变量。为了让系数可比，这里把 PI 与 EH 中心化（减去 0.5），NV 也编码为 $(-0.5,0.5)$；中心化只改变截距，不改变斜率。

| 变量 | 系数 | SE | 单变量 LR | df | P |
|---|---:|---:|---:|---:|---:|
| NV（有 / 无） | 19.625 | 1809.1 | 29.596 | 1 | $5.3\times10^{-8}$ |
| PI（每单位） | 0.0127 | 0.0231 | 0.301 | 1 | 0.583 |
| EH（每单位） | −3.650 | 0.827 | 39.826 | 1 | $2.8\times10^{-10}$ |

PI 没有证据；NV 与 EH 都很强。但 NV 的 SE 已经大得离谱（1809），说明单变量模型就出现了分离：NV=1 组全部 $y=1$，似然在 $\beta_{\mathrm{NV}}\to\infty$ 方向单调上升。这个警告不能忽略。

### 步骤 2：主效应模型与准完全分离

把三个变量同时放入：

$$\operatorname{logit}[P(Y=1)]=\beta_0+\beta_1\,\mathrm{NV}+\beta_2\,\mathrm{PI}+\beta_3\,\mathrm{EH}.\tag{5.18}$$

R 的 `glm()` 输出：

```text
              Estimate Std. Error z value Pr(>|z|)
(Intercept)    4.30452    1.63730   2.629 0.008563
NV            18.18556 1715.75089   0.011 0.991543
PI            -0.04218    0.04433  -0.952 0.341333
EH            -2.90261    0.84555  -3.433 0.000597

Null deviance: 104.903  on 78  degrees of freedom
Residual deviance:  55.393  on 75  degrees of freedom
AIC: 63.393
```

NV 的 Wald 检验给出 $z=0.011$、$P=0.9915$，与「NV 完全预测结局」的直觉相反。原因不是 NV 没用，而是 $\hat\beta_{\mathrm{NV}}$ 发散：软件迭代到 18.19 就停了，SE 随之膨胀到 1716，Wald 统计量被 SE 抵消。**这时 Wald 检验没有意义。**

仍然有效的是似然比与轮廓似然：

- NV 的 LR 统计量 $9.3576$，$df=1$，$P=0.0022$；
- PI 的 LR 统计量 $0.9851$，$df=1$，$P=0.321$；
- EH 的 LR 统计量 $19.7606$，$df=1$，$P=8.8\times10^{-6}$；
- NV 的 95% 轮廓似然区间 $(1.284,\infty)$。

结论：NV 与 EH 是独立预测因子，PI 可以去掉。**但 NV 的效应大小无法由 ML 确定**——数据只说「正效应，且下界约 1.28」。

### 步骤 3：三种有限估计

对同一个模型，用三种方法处理分离。为便于设定先验，把 NV、PI、EH 都中心化；斜率与上面的模型相同，截距会变。

| 方法 | NV 估计 | 95% 区间 | 对应 OR |
|---|---:|---|---:|
| ML（数值停靠点） | 18.186 | $(1.284,\infty)$（轮廓） | $\infty$ |
| Firth 惩罚 | 2.929 | $(0.610,7.855)$ | 18.7（1.84–2578） |
| 贝叶斯，$\sigma=10$ | 9.113 | $(2.107,21.319)$ | 9080 |
| 贝叶斯，$\sigma=1$ | 1.650 | $(0.327,3.049)$ | 5.21 |

Firth 的完整输出：

```text
                  coef  se(coef) lower 0.95 upper 0.95
(Intercept)  0.3080221 0.7585398 -0.9754702  2.7888475
NV2          2.9292730 1.4649738  0.6097244  7.8546317
PI2         -0.3474416 0.3788410 -1.2443165  0.4044667
EH2         -1.7243006 0.4990014 -2.8903284 -0.8162243
```

贝叶斯用 `MCMCpack::MCMClogit()`，先验 $\beta_j\sim N(0,\sigma^2)$；$\sigma=10$ 对应弱信息先验，$\sigma=1$ 对应较强先验。10,000,000 次迭代的后验均值与 95% 等尾区间如上；NV2 的后验概率 $P(\beta_{\mathrm{NV}}\le0\mid\text{data})$ 分别为 $0.00022$ 与 $0.0068$。MCMC 的时间序列标准误约 $0.005$，所以后验均值应报成 $9.113\pm0.005$ 这一精度，不必写更多位。

**这张表最重要的信息不是「哪个数对」，而是「同一个数据、同一套假设，NV 的效应可以从 1.65 到 9.11 再到 18.19」。** 数据只能确定「NV 有正效应」；效应大小取决于惩罚强度或先验。报告时必须写明方法，并把区间一起给出。

### 步骤 4：其余系数与拟合

在 Firth 模型中，EH 的系数是 $-1.724$（95% CI $-2.890$ 至 $-0.816$），对应每增加 1 个单位，高级别的优势乘以 $e^{-1.724}=0.178$（95% CI $0.056$–$0.442$）。PI 的系数 $-0.347$（95% CI $-1.244$ 至 $0.404$），OR $0.707$（$0.288$–$1.499$），仍无证据。注意 PI 的 Firth 估计与 ML 的 $-0.042$ 相差很大：分离不仅影响发散的那个参数，也会通过参数间的相关性影响其他估计；不能把 ML 的其余系数当作「不受影响」而照单全收。

ML 模型的残差偏差 $55.393$，$df=75$，拟合优度检验 $P=0.956$，没有 lack of fit 的证据。AUC 约 $0.908$，McFadden 伪 $R^2=1-55.393/104.903=0.472$。这些是样本内指标；79 例、13 例 NV=1，不足以谈外部验证。

### 步骤 5：一份可复算的报告

> 在 79 名子宫内膜癌患者中，30 例（38.0%）为高级别。单变量分析显示 EH 与 NV 均与分级强相关，PI 无证据（LR $\chi^2_1=0.30$，$P=0.58$）。主效应模型因 NV=1 的 13 例全部为高级别而出现准完全分离：NV 的 ML 系数发散（数值输出 18.19，SE 1716），Wald 检验无效（$P=0.99$）；似然比检验仍显示 NV 效应（$\chi^2_1=9.36$，$P=0.0022$），轮廓似然区间 $(1.28,\infty)$。采用 Firth 惩罚似然后，NV 的估计为 2.93（95% CI 0.61–7.85；OR 18.7，95% CI 1.84–2578），EH 为 $-1.72$（95% CI $-2.89$ 至 $-0.82$；每单位 OR 0.18，95% CI 0.06–0.44），PI 为 $-0.35$（95% CI $-1.24$ 至 $0.40$）。模型残差偏差 55.39（$df=75$，$P=0.96$），AUC 0.91。NV 的效应大小对惩罚强度/先验敏感（贝叶斯 $\sigma=10$ 时后验均值 9.11，$\sigma=1$ 时 1.65），本数据只能确定其方向与下界，不能确定其精确大小。研究为观察性设计，不能作因果解释；NV=1 仅 13 例，外推需谨慎。

### 这个案例的局限

- **分离不是异常，而是设计的结果。** 13 例 NV=1 全部高级别，说明样本在该变量上没有「失败」信息；再多加几个 NV=1 的低级别病例，估计就会变成有限值。
- **三种方法的区间回答不同的问题。** Firth 区间是惩罚似然区间；贝叶斯区间依赖先验；ML 轮廓区间上界无穷。把三者混在一起比较「谁更显著」没有意义。
- **AUC 与伪 $R^2$ 是样本内描述。** 没有交叉验证，不能当作预测能力。
- **PI 的测量单位。** 「每增加 1 个单位」在 PI 的 0–49 量纲上很小；若报告临床意义，应改用四分位距或标准差的变化。

---

## 原书问题记录

这一节记录复算中发现的、值得读者知道的书内不一致或版本差异。**不修改书，只标注。**

1. **§5.1.5 英文原文的「weight」是笔误。** 英文说「models 2 and 4 that remove weight or remove color」；模型 2 是 $C$，去掉的是宽度（width），不是体重（weight）。中文译本译成「剔除壳宽或剔除颜色」，反而正确。本课按「宽度」理解；数值不受影响。

2. **`glmbb::crabs` 的体重单位是克。** 书中的体重以 kg 计（1.2–5.2），包里 `weight` 是 1200–5200 克。直接拟合会得到放大 1000 倍的系数与错误的 SE。本课统一构造 `weight_kg = weight/1000`，之后全模型与书完全一致（0.82578、0.70383 等）。这是复现本书时最容易踩的坑。

3. **表 5.1 的一位小数是四舍五入。** 书印 $187.5$、$197.5$，R 的精确值是 $187.4570$、$197.4570$；$225.8$ 的精确值是 $225.7585$。用一位小数做差会得到 $0.1$ 级的误差，不要用书上的舍入值反推更精确的偏差差。

4. **表 5.3 的 Dfbeta 与 R 的 `dfbeta()` 不可直接对齐。** 书中第 2 个观测的 Dfbeta 为 $-1.14$，R 给出约 $-3.17$。两者都指出第 2 个观测影响最大，但定义与缩放不同：SAS 的 Dfbeta 常按参数标准误缩放，R 的 `dfbeta()` 是「删除该观测后系数变化」的一步近似，数值与符号都依赖参数化。**不要把一个软件的 Dfbeta 当作另一个软件的同名量。**

5. **§5.5.5 的「logit/probit 系数比约 1.8」是经验值，不是本数据的精确比值。** 对打鼾数据，$0.3973/0.18777=2.12$。$1.8$ 来自标准 logistic 与标准正态的尺度比 $\pi/\sqrt3\approx1.814$，但实际比值取决于链接函数在数据范围内的形状、样本量与协变量分布；不能拿 1.8 去「校正」probit 系数。

6. **§5.6.3 的 $n=612$ 来自舍入。** 用书中舍入后的 $\lambda=0.450$、$\delta=1.306$ 计算得 $611.2$，取整 612；用未舍入的 $\lambda=0.451$、$\delta=1.308$ 得 $608.9$。两者差 3 人，不是公式不同。报告写「约 610」即可，不必假装精确到个位。

7. **§5.6.1 的「约 400」是 $389$ 的粗略说法。** 精确计算 $388.77$，向上取整 $389$。书中用「约 400」帮助记忆，但若写样本量预算，应按 389（或更保守）而不是 400 反推。

8. **表 5.4 只印了部分数据。** 完整 79 行在 `brglm2::endometrial`。书中 ML 输出的截距 $4.30452$ 与 NV 系数 $18.18556$ 可以用包内数据逐位复现；若只按表中可见行拟合，会得到不同结果。这不是书错，而是版面限制。

9. **习题 5.14 的 Wald 与 LR 结论相反，是分离的典型表现。** 单变量 lymph 的 LR $P=0.0010$，Wald $P=0.9963$；主模型 lymph 的 Wald $P=0.9985$。书要求「解释为什么 ML 估计实际无穷」，答案就是 8 例 high lymph 全部无病生存、0 例失败。**看到这种矛盾，先查列联表的零格，不要怀疑软件。**

10. **习题 5.15 的无截距模型给出的 center 1/3 系数是数值停靠点。** R 报 $-24.59$，SE 约 $2.3\times10^4$；实际 ML 是 $-\infty$。条件 logistic 的处理效应 $1.4706$（OR 4.35）在删除中心 1、3 后完全不变；而无截距非条件模型的 treatment 系数是 $1.5460$（OR 4.69）。书中要求条件估计，正文的 $1.546$ 不应与 $1.471$ 混用。

11. **分组数据与个体数据的残差偏差不同。** 例如死刑数据按 4 个「被告 × 受害者」格拟合，偏差 $0.3798$（$df=1$）；若展开成 674 行个体数据，偏差会变成另一个数（自由度 $673$）。系数相同，偏差与自由度不同，因为饱和模型的参数个数不同。报告拟合优度时必须说明数据是分组的还是个体的。

12. **`brglm2` 的分离检测 API 已变。** `brglm2::detect_separation` 在 0.8.0 版被移除，现由 `detectseparation` 包维护；且必须用 `glm(..., method="detect_separation")`，并在脚本里 `library(detectseparation)`。直接调用 `detectseparation::detect_separation(y ~ x, data=...)` 会报「参数没有用」。

13. **MCMC 的输出要报 Monte Carlo 误差。** 10,000,000 次迭代的 `Time-series SE` 约 $0.0054$（NV2），所以后验均值 $9.1134$ 的有效精度约到小数点后两位；再多的位数是噪声。书中示例没有强调这一点，复现时应补上。

14. **本教程第 4 讲练习 4.9 的旧数据已更正。** 该练习原先引用了一个 190 例的旧表；本书表 2.9 与本章习题 5.8 用的是佛罗里达 674 例数据。现已按 674 例重写，系数为 $-2.0595+0.8678d-2.4044v$，与本章的复算一致。这里记下，避免读者在两讲之间对不上数。

---

## 练习：先写自己的解释，再展开答案

> 原书习题 5.2、5.3、5.10、5.13、5.17 依赖书网站的数据文件（Substance2、Crabs2、Students、Lungs、SoreThroat）。这些链接在本机已失效，本讲**没有**这些数据，因此不伪造输出；相关题目只给分析计划，不冒充「已运行」。其余题目均用本讲 R 脚本复算，数字来自 `code/chapter-05.R` 的实际输出。

<div class="exercise"><div class="ex-num">练习 5.1　体重与宽度：共线性下的联合检验</div><p>对 173 只雌鲎，以 $y=$ 是否有卫星鲎为反应，拟合 $\operatorname{logit}[\hat P]=\alpha+\beta_1\,\text{weight}_{kg}+\beta_2\,\text{width}$。(a) 检验 $H_0:\beta_1=\beta_2=0$，解释结果。(b) 分别检验两个偏效应；为什么两个都不显著，而联合检验极显著？(c) 以体重、棘刺状况、颜色为候选变量，用 AIC 或有目的选择建模型，并与第 4 章的「宽度 + 颜色」模型比较。</p><details><summary>展开答案</summary><div><p>(a) 空模型偏差 $225.7585$，全模型 $192.89$，LR $=32.8666$，$df=2$，$P=7.3\times10^{-8}$：至少一个变量有强效应。</p><p>(b) 控制另一个变量后，weight 的 LR $=1.5608$（$P=0.212$），width 的 LR $=2.8453$（$P=0.092$）。但单独放入时，weight 的 LR $=30.02$（$P=4.3\times10^{-8}$），width 的 LR $=31.31$。体重与宽度的相关系数 $0.887$，几乎在测量同一件事；各自单独都能解释 $y$，同时放入后彼此抢走信息，偏效应的 SE 被放大（共线性）。联合检验问「这一组变量是否解释了一部分变异」，不受单个系数 SE 膨胀的影响，所以仍显著。**这不是「两个变量都不重要」，而是「数据无法区分两者的独立贡献」。**</p><p>(c) 全模型 weight + color + spine 的 AIC $=201.0$；`stepAIC()` 去掉 spine，得到 weight + color：偏差 $188.5$，$df=168$，AIC $=198.5$。系数为 $-3.2572+1.6928\,\text{weight}_{kg}$，颜色 medium $0.1448$、dark $-0.1861$、darker $-1.2694$（参照 medium light）。体重每 kg 的 OR 为 $e^{1.6928}=5.44$；深色相对中浅色的 OR 为 $e^{-1.2694}=0.281$。与第 4 章的 width + color（AIC $197.5$）相比，weight + color 的 AIC 高 1.0：两者几乎等价，宽度略优。结论应写成「体重或宽度保留一个即可」，而不是两个都放。</p><p>注意体重单位：`glmbb::crabs` 的 `weight` 是克，必须先除以 1000；否则系数与 SE 会差三个数量级。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 5.2　联合显著而单个不显著；连续预测变量的拟合优度</div><p>(a) 原书习题 5.4(d) 说：某个模型对 $\beta_{14}=0$ 的 LR 检验 $P<0.001$，但用 0.05 准则的前向 Wald 选择却停在空模型。解释这如何可能。(b) 判断：若二元 $y$ 的模型含连续解释变量，且模型真实成立，残差偏差随 $n$ 增大趋近卡方分布，可用于拟合优度检验。</p><details><summary>展开答案</summary><div><p>(a) 前向选择每一步只检验「在当前模型上加入一个变量」的 Wald 统计量；当候选变量高度相关、或效应分散在多个变量上时，每个单变量的偏效应都很小、SE 很大，没有任何一个能单独过 0.05 的门槛，算法就停在空模型。但把所有相关变量合起来做联合 LR 检验，$H_0:\beta_{14}=0$（即第 14 个系数为零，或一组系数为零）可能被强烈拒绝。**联合检验与逐步单变量检验问的不是同一个问题**；逐步算法的路径依赖和多重检验使它可能错过联合信号。类似地，本章练习 5.1 的 weight 与 width 就是「单独都强、同时都不显著」的镜像例子。</p><p>(b) 错。连续解释变量意味着每个观测有各自的协变量值，协变量模式数随 $n$ 增长，每个「格」只有 1 个观测；残差偏差不趋近卡方分布，偏差拟合优度检验无效。只有分组数据（协变量模式数固定、每组有足够重复）时，偏差才近似卡方。连续预测变量下应看残差图、影响诊断、平滑项或校准，而不是偏差 P 值。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 5.3　Myers–Briggs 四量表与饮酒</div><p>表 5.6 的 SAS 输出：主效应模型残差偏差 $11.1491$，$df=11$；四个量表的 Wald 卡方为 EI $6.54$、SN $3.36$、TF $9.71$、JP $0.80$。软件报告 AIC：四个主效应 $637.5$，四个主效应加六个交互 $642.1$，空模型 $648.8$。(a) 做拟合优度检验；若要删一个预测变量，删哪个，为什么？(b) 按 AIC 选哪个模型？解释 AIC 的道理。</p><details><summary>展开答案</summary><div><p>(a) $G^2=11.1491$，$df=11$，$P=0.43$：没有拟合不足的证据。删 JP 最合理：它的 Wald 卡方最小（$0.80$，$df=1$，$P\approx0.37$），对模型贡献最小；其余三个量表的卡方都更大。删变量时应看整体贡献与简约性，不能只按 P 值排序；但这里 JP 既最小又不显著，是明确的候选。</p><p>(b) 主效应模型 AIC $=637.5$ 最小；交互模型 $642.1$，空模型 $648.8$。AIC $=-2\log L+2p$，用 $2p$ 惩罚参数个数，目标近似是「预测新数据的 KL 损失」；它不要求模型嵌套，适合在拟合与复杂度之间做权衡。交互模型比主效应多 6 个参数，$-2\log L$ 只改善 $7.4$，小于惩罚 $12$，所以 AIC 反而更差（差 $4.6$）；空模型比主效应少 4 个参数，但 $-2\log L$ 差 $19.3$，远大于惩罚 $8$，所以主效应更好（差 $11.3$）。差异 $4.6$ 与 $11.3$ 都属于「有信息到较强」的范围；结论是主效应模型，不需要交互。</p><p>注意：AIC 是相对比较，不是绝对拟合优度；不同软件对常数项是否计入的约定可能不同，但同一软件内的排序可用。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 5.4　三个模型的 AIC</div><p>吸烟频率数据：空模型 $-2\log L=1130.23$（1 个参数），主效应模型 $1124.86$（5 个参数），加全部二因子交互 $1119.87$（11 个参数）。(a) 写出三个模型并核对参数个数。(b) 算 AIC，哪个模型最好？(c) 用 LR 检验比较主效应与空模型、交互与主效应，和 AIC 结论一致吗？</p><details><summary>展开答案</summary><div><p>(a) 空模型：$\operatorname{logit}(\pi)=\alpha$，1 个参数。主效应：$\alpha+\beta_1x_1+\beta_2x_2+\beta_3x_3+\beta_4x_4$，5 个参数。交互模型：主效应加 $\binom{4}{2}=6$ 个二因子乘积，$5+6=11$ 个参数。</p><p>(b) AIC：空 $1130.23+2=1132.23$；主效应 $1124.86+10=1134.86$；交互 $1119.87+22=1141.87$。**空模型最小**。主效应比空模型差 $2.63$（弱证据），交互比主效应差 $7.01$（较强证据）。</p><p>(c) 主效应 vs 空：LR $=5.37$，$df=4$，$P=0.251$，不显著。交互 vs 主效应：LR $=4.99$，$df=6$，$P=0.545$，不显著。两个 LR 都不显著，与 AIC 选空模型一致；但注意 AIC 允许「空模型与主效应都合理」的解释——$2.63$ 的差距不足以断言主效应无用。若研究问题是「有没有任何预测变量」，应报告 LR 的 $P=0.25$ 与效应大小，而不是只说「AIC 选了空模型」。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 5.5　AIDS 症状模型的残差</div><p>表 4.10 的 $2\times2\times2$ 表拟合 $\operatorname{logit}[\hat P]=-1.0736-0.7195\,\text{azt}+0.0555\,\text{white}$（参照：安慰剂、黑人）。输出：残差偏差 $1.3835$（$df=1$），fitted 依次为 $0.1496$（AZT yes/white）、$0.2654$（no/white）、$0.1427$（yes/black）、$0.2547$（no/black）。(a) 做拟合优度检验并解释。(b) 拟合值如何反映 AZT 与种族的效应？(c) 标准化残差为 $-1.1794,1.1794,1.1794,-1.1794$，Pearson 残差为 $-1.1794,0.4282,0.7239,-0.6220$，偏差残差为 $-0.5547,0.4253,0.7035,-0.6326$；说明标准化残差的优点。</p><details><summary>展开答案</summary><div><p>(a) $G^2=1.3835$，$df=1$，$P=0.2395$：没有足够证据说模型拟合不足。$2\times2\times2$ 表有 8 个格，模型含截距、AZT、种族 3 个参数，剩 $8-3=5$ 个格内自由度？这里输出的是「残差偏差 $1.3835$ on 1 df」，因为 4 个观测（按 AZT × 种族组合的汇总）减 3 个参数 = 1。两种算法一致，别把 $8-3=5$ 与 $4-3=1$ 混用；关键是按实际输入的数据行数算。</p><p>(b) AZT yes 的拟合值（$0.1496$、$0.1427$）明显低于 AZT no（$0.2654$、$0.2547$），差约 $0.11$，对应 AZT 的负系数与 $P=0.0099$；同一条 AZT 水平下，白人比黑人高约 $0.007$–$0.011$，对应种族系数 $0.0555$ 与 $P=0.848$，几乎可以忽略。拟合值的大小顺序与两个单项检验的方向一致。</p><p>(c) 标准化残差把每个残差除以其估计标准误（并校正杠杆），在模型正确时近似标准正态，因此**跨协变量模式可比**：绝对值大于 2 才值得注意。Pearson 与偏差残差的分母依赖 $n_i\hat\pi_i$，不同模式的尺度不同，直接比大小会误导；它们的分布也偏斜，尤其在小计数时。本例四个模式的杠杆相同，所以标准化残差绝对值都等于 $1.1794$，但符号仍指出方向：AZT yes 的观测低于拟合（负），AZT no 高于拟合（正）；种族方向的符号则反映黑人略低于白人。标准化残差不是「更大的残差」，而是「同一把尺子下的残差」。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 5.6　死刑判决的残差分析</div><p>表 2.9 的 674 名被告数据，拟合 $\operatorname{logit}[\hat P]=-2.0595+0.8678d-2.4044v$，其中 $d=1$ 为黑人被告，$v=1$ 为黑人受害者。(a) 做残差分析：偏差 $0.3798$（$df=1$），标准化残差为 $\pm0.4447$；解释。(b) 与表 2.9 的条件 OR、边际 OR 对照，说明模型系数为何不能直接当边际效应。</p><details><summary>展开答案</summary><div><p>(a) 偏差 $0.3798$，$df=1$，$P=0.538$：模型拟合很好。四个格的拟合概率为 $0.1131$（白人/白人）、$0.2330$（黑人/白人）、$0.0114$（白人/黑人）、$0.0267$（黑人/黑人）；观测比例为 $0.1135$、$0.2292$、$0$、$0.0280$。标准化残差都在 $\pm0.445$ 以内，没有影响点或 lack of fit 的迹象。只有 4 个格、1 个残差自由度，残差能提供的信息有限；不要因为「残差都小」就认为模型一定对，还要看设计是否有未测变量。</p><p>(b) 模型的 $d$ 系数 $0.8678$ 是**控制受害者种族后**的条件 log OR：$\exp(0.8678)=2.38$。但表 2.9 的两个条件 OR 分别是 $0.431$（白人受害者）与 $0$（黑人受害者），并不等于 $2.38$；边际 OR 是 $1.446$，又是另一个数。原因：logistic 模型假设两个条件下的 OR 相同（无交互），而 $2\times2\times2$ 表的两个条件 OR 相差很大（$0.431$ vs $0$），所以模型只是「平均」了它们；系数不是任何一个条件 OR 的精确再现。若要报告条件 OR，应分受害者种族报告，或拟合含 $d\times v$ 的模型。**「调整后 OR」不是「边际 OR」，也不是「每个层内 OR」；它依赖模型的可加性假设。**</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 5.7　伯克利录取：学系残差与 Simpson 悖论</div><p>表 5.7 的 2×2×6 表，$y=$ 录取，六个最大的研究生院。(a) 仅用学系作解释变量，偏差 $21.7355$（$df=6$，$P=0.00135$）；女性在第 1 系的标准化残差为 $+4.153$，其余五系为 $0.504,-0.868,0.546,-1.001,0.620$。描述 lack of fit。(b) 加入性别后，男性系数 $-0.09987$（条件 OR $0.905$）；边际表男性 $1198/2691$、女性 $557/1835$，边际 OR $1.841$。解释两个 OR 为何方向相反。</p><details><summary>展开答案</summary><div><p>(a) 仅学系模型假设每个系内男女录取率相同；偏差 $21.74$（$df=6$）说明这个假设不成立。第 1 系的女性残差 $+4.15$ 是主要来源：该系女性录取 $89/108=0.824$，男性 $512/825=0.621$，女性反而更高；模型用该系的平均录取率拟合女性，严重低估。第 3、5 系的女性残差为负（$-0.87,-1.00$），说明这两个系女性略低于模型。整体 lack of fit 由第 1 系主导，不是六个系均匀地差。</p><p>(b) 条件 OR $0.905$ 是「同一系内，男性相对女性的录取优势」；它略小于 1，即控制学系后女性略占优势（或男性略低）。边际 OR $1.841$ 是「不分系，男性相对女性」；它大于 1，因为女性申请者更多集中在录取率低的第 3–6 系，男性更多集中在录取率高的第 1–2 系。构成差异造成 Simpson 悖论：每个系内女性不差，合并后却显得男性更易录取。**边际 OR 与条件 OR 回答不同问题；报告时必须说明是否调整了学系。**</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 5.8　分离的三种变体</div><p>数据：$x=0,10,20,30$ 处 $y=0$，$x=70,80,90,100$ 处 $y=1$。(a) 解释为什么 $\hat\beta=\infty$；R 报告 $\hat\beta=2.363$，SE $=5805.9$，这是不是 ML 估计？(b) 在 $x=50$ 处加一个 $y=1$ 和一个 $y=0$，R 报告 $1.963$（SE $785.8$）；把这两个点改为 $x=49.9,y=1$ 与 $x=50.1,y=0$，R 报告 $0.5277$（SE $0.9816$）。分别解释。</p><details><summary>展开答案</summary><div><p>(a) 所有 $y=0$ 的 $x$ 都小于所有 $y=1$ 的 $x$，存在一个切点（如 50）把两类完全分开；让 $\beta\to\infty$、$\alpha=-50\beta$，拟合曲线趋近阶跃函数，似然单调上升，所以真 ML 是 $\infty$。R 的 $2.363$、SE $5805.9$ 是 Fisher 得分迭代在「数值上看起来收敛」时的停靠点，不是 ML 估计；巨大的 SE 是警告信号。LR 检验仍有效：$G^2=11.09$，$df=1$，$P=0.00087$；轮廓区间 $(0.059,\infty)$。</p><p>(b) 在 $x=50$ 同时放 $y=1$ 与 $y=0$，两类在切点处重叠，但切点仍可把 $x<50$ 与 $x>50$ 完全分开（准完全分离）；似然仍沿 $\beta\to\infty$ 上升，真 ML 仍是 $\infty$，$1.963$ 只是数值停靠点，SE $785.8$ 同样不可信。改为 $49.9$（$y=1$）与 $50.1$（$y=0$）后，$y=1$ 的点反而在 $y=0$ 的点左边，两类不再可分，ML 有限：$\hat\beta=0.5277$，SE $0.9816$。**0.1 的位移就改变了估计的存在性**；这说明分离是数据配置的性质，不是模型或软件的错误。实际分析中若怀疑分离，应先跑 `detect_separation`，再用 Firth 或贝叶斯。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 5.9　骨肉瘤：单个显著、联合分离</div><p>表 5.8 的 46 例骨肉瘤，反应为三年无病生存。(a) 分别用 lymph、sex、path 作唯一预测变量，LR 的 $P$ 分别为 $0.0010,0.0153,0.0186$，但 lymph 的 Wald $P=0.9963$；解释后一个数。(b) 主效应模型中 lymph 的估计 $21.384$（SE $11084$），Wald $P=0.9985$；`detect_separation` 报告 lymphHigh 为 Inf。为什么？(c) Firth 的结果为 lymph $2.461$（$0.189,7.363$）、sex $-1.415$、path $-1.104$；解释并给出 OR。</p><details><summary>展开答案</summary><div><p>(a) 高淋巴浸润组 10 例全部无病生存（yes=10，no=0）；低淋巴浸润组 19 例生存、17 例失败。单变量 lymph 的 2×2 表有一个零格，ML 系数发散，Wald 统计量被巨大 SE 抵消，$P$ 接近 1；LR 检验不依赖 SE，仍能拒绝 $H_0$，给出 $P=0.0010$。**Wald 与 LR 的矛盾是分离的典型信号。**</p><p>(b) 主模型中 lymphHigh 仍对应「全部成功」的组，似然沿 $\beta_{\mathrm{lymph}}\to\infty$ 上升；软件迭代停在 $21.384$，SE 为 $11084$，真 ML 是 $+\infty$。`detect_separation` 明确报告 `lymphHigh Inf`，其余系数有限。此时不能报告 Wald $P=0.9985$ 为「无效应」。</p><p>(c) Firth 惩罚把 lymph 收缩到 $2.461$（95% CI $0.189$–$7.363$），OR $=e^{2.461}=11.7$（95% CI $1.21$–$1575$）；sex 的 OR $=e^{-1.415}=0.243$（$0.039$–$1.122$）；path 的 OR $=e^{-1.104}=0.332$（$0.074$–$1.324$）。整体惩罚 LR $=14.18$，$df=3$，$P=0.0027$。解释：高淋巴浸润与更高的无病生存优势相关，男性与骨母细胞病理与更低的优势相关；但 lymph 的区间很宽，效应大小仍不确定。Firth 的区间比 ML 的 Wald 区间可信，因为后者在分离下没有意义。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 5.10　五个中心：准完全分离与条件 logistic</div><p>表 5.9 的五个中心试验，$y=$ 治疗成功。(a) 为什么模型 $\operatorname{logit}[P(Y=1)]=\alpha+\beta x+\beta_k^z$ 出现准完全分离？(b) 用无截距选项拟合，center 1、3 的系数与 SE 是多少？实际 ML 是什么？(c) 条件 logistic 的处理 log OR 为 $1.4706$（OR $4.352$），删除中心 1、3 后不变；边际 OR 为 $3.50$。解释这三个数。</p><details><summary>展开答案</summary><div><p>(a) 中心 1 的 active 为 $0/5$、placebo 为 $0/9$；中心 3 的 active 为 $0/7$、placebo 为 $0/5$：这两个中心的所有患者都失败，中心效应 $\beta_1^z,\beta_3^z\to-\infty$。但处理在中心 2、4、5 内有成功也有失败，所以不是完全分离，而是准完全分离（空的是「中心 × 结局」边际格，不是所有处理格）。</p><p>(b) 无截距拟合：center1 $=-24.5922$，SE $=23296.4$；center3 $=-24.5874$，SE $=21523.6$。这些是数值停靠点，实际 ML 是 $-\infty$；巨大的 SE 说明 Wald 推断无效。其余中心与处理的系数有限。</p><p>(c) 条件 logistic 在中心内比较处理，自动消去中心效应；中心 1、3 没有任何成功，对处理效应不提供信息，所以删除它们后 $1.4706$ 完全不变。边际 OR $3.50$ 是把五个中心合并成 $2\times2$ 表得到的，受中心构成与中心效应影响，不等于条件 OR。无截距非条件模型的 treatment 系数 $1.5460$（OR $4.69$）也不是条件估计，且受分离影响。**报告时应明确「条件 OR $4.35$」与「边际 OR $3.50$」的区别；前者是中心内比较，后者是合并比较。**</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 5.11　癌症缓解的 probit 模型</div><p>表 5.10：$\Phi^{-1}(\hat\pi)=-2.31777+0.08785\,LI$。(a) 求 $\hat\pi=0.50$ 的 $LI$。(b) 求 $LI=14$ 与 $LI=28$ 的拟合概率及差。(c) 写出对应的正态潜在变量模型，给出潜在变量的均值与标准差。(d) 用正态 cdf 的形状解释斜率。</p><details><summary>展开答案</summary><div><p>(a) $-2.31777+0.08785\,LI=0$，$LI=2.31777/0.08785=26.383$。</p><p>(b) $\hat\pi(14)=\Phi(-2.31777+1.2299)=\Phi(-1.08787)=0.1383$；$\hat\pi(28)=\Phi(-2.31777+2.4598)=\Phi(0.14203)=0.5565$；差 $0.4181$。</p><p>(c) 令 $Y^*=\mu+\sigma x+\varepsilon$，$\varepsilon\sim N(0,1)$，$Y=1$ 当 $Y^*>0$。则 $P(Y=1)=\Phi((\mu+\sigma x))$（把阈值吸收进 $\mu$），与 probit 对照得 $\mu=26.383$，$\sigma=1/0.08785=11.383$。$x$ 每增加 1，潜在均值增加 $1/11.383=0.08785$ 个潜在标准差；在 $x=26.383$ 处潜在均值恰在阈值 0，概率为 0.5。</p><p>(d) 正态 cdf 在 0 处斜率最大，等于 $\varphi(0)=0.3989$；概率尺度上的最大斜率是 $0.3989\times0.08785=0.03505$ 每单位 $LI$。两侧尾部斜率趋于 0，曲线对称。与 logit 相比，probit 的尾部更薄（更接近 0/1），所以在极端概率处两种链接的拟合可能不同；不能简单用一个常数比互相换算。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 5.12　线性概率模型、样本量与 Hsieh 公式</div><p>(a) 对鲎数据拟合 $P(Y=1)=\alpha+\beta\,\text{width}$ 的线性概率模型，得 $\hat P=-1.76553+0.09153\,\text{width}$。求宽度 21 与 33.5 处的拟合概率；有多少 fitted 值超过 1？这个模型适合外推吗？(b) 两组成功概率约 $0.20$ 与 $0.30$，希望以 90% 置信区间有 80% 把握检出差异；每组需多少人？与 (i) 90% 区间、90% 把握，(ii) 95% 区间、80% 把握比较。(c) 鲎宽度均值 26.3、标准差 2.1，真实关系为 $\operatorname{logit}[\pi(x)]=-12.351+0.497x$；用 Hsieh 公式求 $\alpha=0.05$ 单侧、把握 90% 所需的 $n$，并说明假设。</p><details><summary>展开答案</summary><div><p>(a) $x=21$：$-1.76553+1.92213=0.1566$；$x=33.5$：$-1.76553+3.0663=1.3007$。有 5 个 fitted 值超过 1。线性概率模型在两端必然越界；它只能在均值附近做粗略的效应近似，不适合外推到 $x=33.5$ 或更大。logistic 模型的值域保证是 $(0,1)$，所以在极端 $x$ 处更合理。</p><p>(b) 用 (5.14) 的 $z_{\alpha/2}$ 与 $z_\beta$：90% 区间 $z=1.645$，80% 把握 $z=0.842$，$n=(1.645+0.842)^2[(0.2)(0.8)+(0.3)(0.7)]/0.1^2=228.8$，向上取整 $229$ 人/组。(i) 90% 区间、90% 把握：$z_\beta=1.282$，$n=(1.645+1.282)^2(0.37)/0.01=316.9$，取 $317$。(ii) 95% 区间、80% 把握：$z_{\alpha/2}=1.96$，$n=(1.96+0.842)^2(0.37)/0.01=290.5$，取 $291$。把把握从 80% 提到 90% 或把置信水平从 90% 提到 95% 都会增加样本量；前者增加约 38%，后者约 27%。</p><p>(c) 在均值处 $\bar\pi=0.6738$；均值以上一个标准差处 $\pi=0.8544$，$\theta=(0.8544/0.1456)/(0.6738/0.3262)=2.841$，$\lambda=\log\theta=1.044$。代入 (5.16)–(5.17) 得 $n=74.9$，取 $75$。假设：$X$ 正态（均值 26.3、标准差 2.1）、logit 线性、效应在 $\log$ 尺度上恒定、单侧 $\alpha=0.05$、把握 90%、没有其他协变量或混杂。这个计算还是「用同一批数据估计的效应」做的设计，属于循环使用；真正的前瞻研究应取更保守的效应值。</p></div></details></div>

---

## 英汉术语

| 中文 | English | 本章含义 |
|---|---|---|
| 模型建立 | model building | 从候选变量中选出既拟合数据又可解释的模型 |
| 有目的选择 | purposeful selection | 结合研究目标、显著性、共线性与混杂的选变量流程 |
| 逐步选择 | stepwise selection | 按固定准则逐步加入或剔除变量的算法 |
| 后向剔除 | backward elimination | 从全模型开始逐个删除最不显著的项 |
| 前向选择 | forward selection | 从空模型开始逐个加入最显著的项 |
| 层次原则 | hierarchy principle | 含交互项时必须保留其构成主效应 |
| 共线性 | collinearity | 解释变量之间高度相关，导致偏效应 SE 膨胀 |
| 方差膨胀因子 | variance inflation factor (VIF) | 共线性使系数方差放大的倍数 |
| 混杂 | confounding | 第三变量同时与解释变量和反应相关，扭曲效应 |
| 残差偏差 | residual deviance | $-2\log L$ 与饱和模型之差，衡量拟合不足 |
| 饱和模型 | saturated model | 参数个数等于数据自由度的模型 |
| 拟合优度检验 | goodness-of-fit test | 用残差偏差与卡方比较，检验模型是否充分 |
| 分组数据 | grouped data | 协变量模式有重复观测、可用比例表示的数据 |
| 未分组数据 | ungrouped data | 每个观测有各自协变量值的数据 |
| AIC | Akaike information criterion | $-2\log L+2p$，权衡拟合与复杂度 |
| 过拟合 | overfitting | 模型过度追随样本噪声，预测新数据变差 |
| 残差 | residual | 观测与拟合值之差 |
| Pearson 残差 | Pearson residual | 原始残差除以 $\sqrt{n_i\hat\pi_i(1-\hat\pi_i)}$ |
| 偏差残差 | deviance residual | 每个观测对残差偏差的贡献带符号平方根 |
| 标准化残差 | standardized residual | 校正杠杆后的残差，近似标准正态 |
| 杠杆 | leverage | 观测对自身拟合值的影响程度 |
| 影响点 | influential observation | 删除后显著改变估计的观测 |
| DFBETA | DFBETA | 删除一个观测对某个系数的影响度量 |
| 完全分离 | complete separation | 存在超平面把 $y=0$ 与 $y=1$ 完全分开 |
| 准完全分离 | quasi-complete separation | 分离超平面上有重叠，但某些边际格为零 |
| 稀疏表 | sparse table | 多数格子计数很小或为零的列联表 |
| 抽样零 | sampling zero | 样本中为零、总体中概率为正的格子 |
| 无穷估计 | infinite estimate | 似然在参数趋于无穷时达到上确界 |
| 轮廓似然 | profile likelihood | 把其余参数固定在 MLE 后得到的单参数似然 |
| 惩罚似然 | penalized likelihood | 在对数似然上加惩罚项以稳定估计 |
| Firth 惩罚 | Firth's penalty | 用 $\tfrac12\log|I(\beta)|$ 减小一阶偏倚的惩罚 |
| 贝叶斯推断 | Bayesian inference | 用先验与似然得到后验分布 |
| 先验分布 | prior distribution | 观测数据前对参数的分布假设 |
| 后验分布 | posterior distribution | 观测数据后参数的分布 |
| 条件似然 | conditional likelihood | 在分层内比较、消去层效应的似然 |
| 条件 logistic 回归 | conditional logistic regression | 用条件似然拟合分层配对/分层数据 |
| 线性概率模型 | linear probability model (LPM) | 用恒等链接对二元反应做线性回归 |
| probit 模型 | probit model | 用正态 cdf 的逆作为链接函数 |
| 潜在变量 | latent variable | 不可直接观测、由阈值产生二元反应的变量 |
| 链接函数 | link function | 把均值与线性预测子联系起来的函数 |
| 样本量 | sample size | 达到指定精度/把握所需的观测数 |
| 检验效能 | power | $1-P(\text{Type II error})$，正确拒绝错误零假设的概率 |
| 效应量 | effect size | 标准化后的效应大小，用于样本量计算 |
| 非坍缩性 | noncollapsibility | 调整其他变量后 OR 不一定等于边际 OR |

## 易错点

- **把「单个系数不显著」当成「变量不重要」。** 共线性下偏效应的 SE 膨胀，联合检验才回答「这组变量是否有贡献」。练习 5.1 的 weight 与 width 是标准例子。
- **先删主效应，再删交互。** 含交互的模型必须保留构成主效应，否则模型不满足层次原则，换编码方式结论就变。
- **对多分类变量逐个指示变量检验。** 正确做法是整体进出；只删一个指示变量会让结果依赖参照组。
- **用 Wald 检验判断分离时的效应。** 分离下 SE 巨大，Wald $z$ 接近 0、P 接近 1；应看 LR 与轮廓似然。练习 5.9 的 lymph 是典型。
- **把软件报告的有限系数当成 ML 估计。** 分离时软件给的是迭代停靠点（如 18.19、21.38、$-24.59$），真 ML 是 $\pm\infty$；SE 是「曲率接近 0」的副产品。
- **把巨大 SE 当成「估计很精确但不确定」。** 它其实在说「这个参数没有被数据定住」；不要用它做 Wald 区间。
- **忽略分组与未分组的差别。** 同一模型，分组数据的残差偏差与自由度不同于个体数据；报告拟合优度时必须说明数据形式。
- **用 AIC 比较不同数据或不同响应变量的模型。** AIC 只在同一数据、同一响应、同一常数约定下可比；跨数据集比较没有意义。
- **把 AIC 差小于 2 当成「没有差异」。** 它只是「相对支持度接近」；不能据此断言模型等价，更不能替代研究判断。
- **把 OR 解释成风险比。** OR 是优势之比；只有当结局罕见（$\pi<0.1$）时 OR 才近似 RR。本章的死刑、录取、癌症分级都不是罕见结局。
- **把条件 OR 当成边际 OR。** 调整变量后 OR 可能远离边际 OR（Simpson 悖论）；报告时必须写清「条件」还是「边际」。
- **忘记体重单位。** `glmbb::crabs` 用克，书用千克；不换算会得到差 1000 倍的系数。
- **把 probit 系数直接当概率。** probit 系数是「潜在变量标准差」尺度；概率要过 $\Phi$。斜率与概率的关系还依赖 $x$ 的位置。
- **用线性概率模型外推。** LPM 在样本两端会给出负概率或大于 1 的概率；练习 5.12 的 5 个 fitted 值超过 1。
- **把样本量公式当成精确预算。** (5.14)–(5.17) 都依赖粗略的 $\bar\pi,\theta$ 与分布假设；实际研究还要加失访、测量误差、多重比较的余量。
- **贝叶斯分析不报告先验。** 先验强弱直接改变后验区间；不写先验，读者无法判断结果是数据驱动还是先验驱动。
- **MCMC 不报告 Monte Carlo 误差。** 后验均值的小数位数不能超过时间序列 SE 支持的精度；本例 SE 约 $0.005$。
- **把「模型拟合优度 P 值大」当成「模型正确」。** 不拒绝只是「没有足够证据说拟合不足」；连续预测变量下这个 P 值本身无效。

## 复习清单

- [ ] 我能解释为什么模型选择不能只看统计显著性，还要看研究目的、混杂与共线性。
- [ ] 我能写出 AIC 的定义，并说明 $2p$ 惩罚的作用。
- [ ] 我能用偏差差做嵌套模型的 LR 检验，并算对自由度。
- [ ] 我能说明后向剔除与前向选择的步骤、停止规则与各自的路径依赖。
- [ ] 我能解释层次原则，并说明为什么不能先删主效应。
- [ ] 我能用有目的选择的五步流程分析一个数据集。
- [ ] 我能识别共线性：相关矩阵、VIF、偏效应 SE 膨胀、联合检验显著而单个不显著。
- [ ] 我能区分分组数据与未分组数据，并说明偏差拟合优度检验何时有效。
- [ ] 我能计算 Pearson、偏差、标准化残差，并解释标准化残差为什么可比。
- [ ] 我能用残差与杠杆识别影响点，并说明 Dfbeta 的定义依赖软件。
- [ ] 我能解释完全分离与准完全分离的区别，并给出一个 $2\times2$ 表的例子。
- [ ] 我能说明为什么分离时 ML 估计是无穷，而软件报告有限值。
- [ ] 我能用 LR 检验与轮廓似然在分离下做有效推断。
- [ ] 我能解释 Firth 惩罚的形式与作用，并读出 `logistf` 的输出。
- [ ] 我能设定正态先验、读出后验均值与 95% 区间，并说明先验敏感性。
- [ ] 我能解释条件 logistic 回归如何消去分层效应，以及它与边际 OR 的区别。
- [ ] 我能写出线性概率模型、logit、probit 三种链接，并比较值域与尾部行为。
- [ ] 我能从 probit 系数反推潜在变量的均值与标准差。
- [ ] 我能用正态 cdf 的斜率解释 probit 模型在 $\pi=0.5$ 处的最大效应。
- [ ] 我能用 (5.14) 计算两比例比较的样本量，并说明 $\alpha$、把握、$\pi_1,\pi_2$ 的作用。
- [ ] 我能用 Hsieh 公式 (5.16)–(5.17) 计算单变量 logistic 的样本量，并列出假设。
- [ ] 我能解释为什么样本量计算中的效应值必须来自外部或保守假设，不能用同一数据「自证」。
- [ ] 我能写一份包含模型选择、分离处理、效应区间、拟合优度与局限的报告。
- [ ] 我能判断一张表或一段输出是否足以支持「某变量有独立效应」的结论。

> **下一讲**：[第 6 章　多分类 Logit 模型](06-multicategory-logit.html) —— 当反应不是二分类而是名义或有序多分类时，logit 会扩展为基线类别 logit 与累积 logit；我们将处理多项反应、有序反应、比例优势假设与相应的模型选择。
