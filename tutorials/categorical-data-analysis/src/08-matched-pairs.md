# 第 8 章　配对数据模型

## 学习目标

读完这一讲，你应该能够：

1. 识别配对数据：同一批个体测量两次、匹配的病例—对照、两位评定者对同一批对象评分，以及两两偏好比较；
2. 写出 $2\times2$ 配对表的边际齐性假设，并说明它为什么等价于 $\pi_{12}=\pi_{21}$；
3. 手算 McNemar 统计量 $z=(n_{12}-n_{21})/\sqrt{n_{12}+n_{21}}$，并解释它只使用**不一致对**；
4. 为配对比例之差构造 Wald 与得分区间，说明小样本时为什么要校正；
5. 区分**边际模型**与**个体特定模型**：前者的参数是总体平均的对数优势比，后者是同一体内比较的条件对数优势比；
6. 解释为什么边际优势比通常比个体特定优势比更接近 1，并说明这不是偏倚，而是「平均」与「条件」的区别；
7. 用基线类别 logit 描述名义多分类配对表，用对称/准对称模型检验边际齐性；
8. 用累积 logit 边际模型与有序准对称模型分析有序配对表，说明为什么有序检验的 $df=1$ 更有功效；
9. 用准独立、准对称模型与 kappa 描述评定者一致性，并区分「一致」与「关联」；
10. 写出 Bradley–Terry 模型 $\operatorname{logit}(\Pi_{ij})=\beta_i-\beta_j$，由两两胜负估计选手排序与胜率。

## 先修检查

这一讲默认你已经掌握：

- **第 2 讲**：$2\times2$ 表的优势比、边际概率、条件概率、独立性卡方检验；
- **第 4 讲**：logistic 回归、条件 logistic 回归（5.4.5 节）、病例对照研究中优势比的可估计性；
- **第 6 讲**：基线类别 logit、累积 logit 与比例优势；
- **第 7 讲**：对数线性模型、独立性、准独立/准对称的思想、偏差差检验。

如果「边际」与「条件」这两个词还容易混，先记住一句话：**边际模型比较的是两个总体分布；个体特定模型比较的是同一个人体内的两次反应。** 本讲后面所有的「两个优势比为什么不同」，都源于这句话。

---

## 学习定位

本讲对应原书第 8 章，**印刷页 227–252**，PDF 物理页 242–267（偏移 15）。译稿页眉写「原书第 242–267 页」，这仍是 PDF 物理页，不是纸书页码。

第 7 章把所有变量放进同一张列联表，关心的是**关联结构**；第 8 章把「同一个人身上测两次」这一结构单独拿出来，关心的是**两个边际分布是否相同**。这两件事看起来接近，其实问题不同：

- 第 7 章的 $(AM,CM)$ 问：「控制大麻后，饮酒与吸烟是否还相关？」——这是关联问题；
- 第 8 章的 McNemar 问：「同一批人对两个问题的『是』比例是否相同？」——这是边际问题。

配对结构会同时影响这两类问题：它让两个边际相关，因此不能把两行当独立样本；它也让「总体平均效应」与「个体内效应」分开。本章的核心，就是把这两个层次讲清楚。

本讲 R 输出来自 `code/chapter-08.R` 在 R 4.6.0 的实跑。表 8.1、8.3、8.5、8.6、8.7、8.8 按 PDF 转录，总和与书中一致（1144、203、541、1230、118）。`multgee`、`BradleyTerry2`、`psych` 本机未安装：二元边际模型用 `sandwich` 聚类稳健标准误复算；名义/有序点估计用 `nnet`、`VGAM` 与手写二项似然复算；稳健标准误与 kappa 的区间只引用原书输出，均已在正文标注。

---

## 8.1 二元配对：McNemar 检验

### 8.1.1 配对表与边际齐性

表 8.1 是 1144 个美国成年人对两个环境问题的回答：

| | 降低生活水平：是 | 降低生活水平：否 | 合计 |
|---|---:|---:|---:|
| 提高税收：是 | 227 | 132 | 359 |
| 提高税收：否 | 107 | 678 | 785 |
| 合计 | 334 | 810 | 1144 |

每个个体贡献一对反应 $(Y_1,Y_2)$。行边际给出问题 1 的「是」比例 $359/1144=0.314$，列边际给出问题 2 的「是」比例 $334/1144=0.292$。两个比例来自**同一批人**，所以它们相关：样本优势比

$$
\frac{227\times678}{132\times107}=10.9
$$

显示两个态度高度正相关。

记 $\pi_{ij}=P(Y_1=i,Y_2=j)$。边际齐性（marginal homogeneity）是

$$
P(Y_1=1)=P(Y_2=1)
\iff \pi_{11}+\pi_{12}=\pi_{11}+\pi_{21}
\iff \pi_{12}=\pi_{21}.
$$

也就是说：**两个问题回答不一致的两种方向，概率相同**。对角格 $\pi_{11},\pi_{22}$（两个都「是」或都「否」）完全不进入检验——它们对「哪个问题的『是』更多」没有信息。

### 8.1.2 McNemar 统计量

设 $n^*=n_{12}+n_{21}$ 为不一致对的总数。在 $H_0:\pi_{12}=\pi_{21}$ 下，每一个不一致对方向为「1 是、2 否」的概率都是 $1/2$，所以

$$
n_{12}\mid n^*\sim\mathrm{Binomial}(n^*,1/2).
$$

当 $n^*$ 较大时，用正态近似：

$$
z=\frac{n_{12}-n_{21}}{\sqrt{n_{12}+n_{21}}},
\qquad
z^2=\frac{(n_{12}-n_{21})^2}{n_{12}+n_{21}}\ \dot\sim\ \chi^2_1.
$$

这就是 **McNemar 检验**。对表 8.1：

$$
z=\frac{132-107}{\sqrt{132+107}}=1.617,\qquad
z^2=2.615,\qquad P=0.106.
$$

证据较弱，不能拒绝边际齐性。R 的 `mcnemar.test(..., correct=FALSE)` 给出 $\chi^2=2.6151$、$df=1$、$P=0.1059$；若用连续性校正，统计量略小、$P$ 略大。原书用未校正版本。

**为什么只看不一致对？** 因为一致对（都「是」或都「否」）在 $H_0$ 下对两个边际的贡献完全相同，抵消掉了。把 227 和 678 加进检验不会增加信息，只会让计算看起来更「大」。这也解释了为什么 $n=1144$ 很大，McNemar 的有效样本量却只有 $n^*=239$。

精确版本：在 $H_0$ 下 $n_{12}\sim\mathrm{Binomial}(239,0.5)$。双侧精确 $P=0.120$（`binom.test(132,239,0.5)`），与渐近的 0.106 接近但不相同。小样本或 $n^*<10$ 时，优先用精确二项。

### 8.1.3 比例差的估计与区间

记 $p_1=\hat P(Y_1=1)$、$p_2=\hat P(Y_2=1)$，差值 $\hat\delta=p_1-p_2$。它的标准误不是独立样本的 $\sqrt{p_1(1-p_1)/n+p_2(1-p_2)/n}$，而是

$$
\mathrm{SE}(\hat\delta)
=\frac{\sqrt{(n_{12}+n_{21})-(n_{12}-n_{21})^2/n}}{n}.
$$

推导要点：$\hat\delta=(n_{12}-n_{21})/n$，而 $n_{12}-n_{21}$ 的方差是 $n_{12}+n_{21}-(n_{12}-n_{21})^2/n$（多项式方差）。对表 8.1：

$$
\hat\delta=0.314-0.292=0.022,\qquad
\mathrm{SE}=0.0135,
$$

Wald 95% 区间

$$
0.022\pm1.96(0.0135)=(-0.005,\,0.048).
$$

R 复算：`vcovCL` 聚类稳健的标准误为 0.013504，区间 $(-0.0046,0.0483)$，与书一致。

解释：两个「是」比例之差最多低 0.005、最多高 0.048。即使有差异，也很小。注意区间包含 0，与 McNemar 的 $P=0.106$ 一致；但区间还告诉我们**效应大小的可能范围**，这是检验做不到的。

**小样本问题**：当 $n^*$ 小，或两个比例都接近 0/1 时，Wald 区间覆盖率不足。原书给出两种改进：

1. 在 $2\times2$ 表的四格各加 2 个观测（Agresti–Min 校正），再做 Wald；
2. 用与得分检验对偶的得分区间（R 的 `PropCIs::diffpropci.mp`）。

本讲不展开公式，但记住：**小样本下不要直接信 Wald 区间**。

### 交互演示：配对表的四格与 McNemar

<div class="viz" id="viz-mcnemar" data-viz>
<div class="viz-head"><p class="viz-title">图 8.1　配对表的四格：不一致对决定 McNemar</p><p class="viz-sub">教学构造：固定「都同意」227 与「都不同意」678，只改变两种不一致对 $n_{12}$ 与 $n_{21}$。默认 132/107 复现表 8.1。观察：对角格怎么变都不影响 $z$；只有两条不一致柱的高度差进入检验。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="mcn-n12">问题 1 是、问题 2 否 $n_{12}$ <output id="mcn-n12-out">132</output></label><input type="range" id="mcn-n12" min="0" max="300" step="1" value="132"></div>
<div class="ctl"><label for="mcn-n21">问题 1 否、问题 2 是 $n_{21}$ <output id="mcn-n21-out">107</output></label><input type="range" id="mcn-n21" min="0" max="300" step="1" value="107"></div>
</div><div id="mcn-plot"></div>
<div class="viz-readout" id="mcn-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>一致对（不参与检验）</span><span class="item"><span class="swatch" style="background:var(--series-3)"></span>不一致对（进入检验）</span></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-mcnemar');
    if(!host||!window.CDAChart) return;
    var C=window.CDAChart.Chart;
    function draw(){
      var n12=+document.getElementById('mcn-n12').value;
      var n21=+document.getElementById('mcn-n21').value;
      document.getElementById('mcn-n12-out').textContent=n12;
      document.getElementById('mcn-n21-out').textContent=n21;
      var n11=227,n22=678,n=n11+n12+n21+n22;
      var p1=(n11+n12)/n,p2=(n11+n21)/n,d=p1-p2;
      var z=(n12-n21)/Math.sqrt(Math.max(n12+n21,1));
      var p=2*(1-pnorm(Math.abs(z)));
      function pnorm(x){ // Phi via erf approximation
        var t=1/(1+0.2316419*Math.abs(x));
        var d=0.3989423*Math.exp(-x*x/2);
        var pr=d*t*(0.3193815+t*(-0.3565638+t*(1.781478+t*(-1.821256+t*1.330274))));
        return x>0?1-pr:pr;
      }
      var c=new C(document.getElementById('mcn-plot'),{
        height:330,xDomain:[0.3,4.7],yDomain:[0,760],
        xLabel:'四种配对结果',yLabel:'人数',
        xTickValues:[1,2,3,4],
        xFormat:function(v){return ['都同意','仅问题1','仅问题2','都不同意'][Math.round(v)-1]||''},
        yTickValues:[0,200,400,600],
        yFormat:function(v){return String(Math.round(v))}
      });
      c.setScales([0.3,4.7],[0,760]).axes();
      var vals=[n11,n12,n21,n22], cols=['var(--series-1)','var(--series-3)','var(--series-3)','var(--series-1)'];
      for(var i=0;i<4;i++){
        c.rect(i+1-0.32,0,0.64,vals[i],{color:cols[i],opacity:0.85,radius:4});
        c.label(i+1,vals[i]+18,String(vals[i]),{anchor:'middle',color:'var(--ink-2)'});
      }
      document.getElementById('mcn-read').innerHTML=
        '<p>$p_1='+p1.toFixed(3)+'$，$p_2='+p2.toFixed(3)+'$，差 $='+d.toFixed(3)+'$。</p>'+
        '<p>$z=('+n12+'-'+n21+')/\\sqrt{'+n12+'+'+n21+'})='+z.toFixed(3)+'$，双侧 $P='+(isFinite(p)?p.toFixed(3):'—')+'$。</p>'+
        '<p>当前 $n^*='+(n12+n21)+'$。一致对 $n_{11}+n_{22}='+(n11+n22)+'$ 不进入 $z$：拖动上方两条不一致柱，才改变检验结果。</p>';
    }
    host.__redraw=draw;
    host.querySelectorAll('input[type=range]').forEach(function(s){s.addEventListener('input',draw)});
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>

---

## 8.2 边际模型与个体特定模型

### 8.2.1 两个模型，两个问题

对配对二元反应，有两种看似相同、实则不同的 logistic 模型。

**边际模型**（marginal model）：

$$
\operatorname{logit}[P(Y_t=1)]=\alpha+\beta x_t,
\qquad t=1,2, \tag{8.2}
$$

其中 $x_1=1$、$x_2=0$。这里 $P(Y_t=1)$ 是**边际**概率，把个体差异平均掉。$\beta$ 是两个边际分布的对数优势比：

$$
\beta=\log\frac{P(Y_1=1)/P(Y_1=0)}{P(Y_2=1)/P(Y_2=0)}.
$$

**个体特定模型**（subject-specific model）：

$$
\operatorname{logit}[P(Y_{it}=1\mid \alpha_i)]=\alpha_i+\beta x_t. \tag{8.3}
$$

每个个体有自己的截距 $\alpha_i$，描述他/她的总体「倾向」。$\beta$ 是**同一个体**在两个时点上的条件对数优势比：对每个 $i$，$Y_{i1}$ 的成功优势是 $Y_{i2}$ 成功优势的 $e^\beta$ 倍。

两个 $\beta$ 回答不同问题：

- 边际 $\beta$：「总体来说，问题 1 的『是』优势是问题 2 的多少倍？」
- 个体特定 $\beta$：「对同一个人，问题 1 的『是』优势是问题 2 的多少倍？」

在表 8.1 中：

- 边际 $\hat\beta=\log[(359/785)/(334/810)]=0.104$，$e^{0.104}=1.11$；
- 个体特定 $\hat\beta=\log(n_{12}/n_{21})=\log(132/107)=0.210$，$e^{0.210}=1.23$。

为什么不同？因为 $\alpha_i$ 的异质性把个体分成「容易说是」和「容易说否」的两群。边际模型把这些差异平均掉，个体特定模型则把它们吸收进 $\alpha_i$。平均后的优势比通常更接近 1——这就是**不可合并性**（noncollapsibility）在配对数据中的表现。

### 8.2.2 环境数据：边际模型的稳健推断

原书用 GEE 拟合边际模型。GEE 的输出有两套标准误：

- **naive**：把同一个人的两次观测当独立，错误；
- **robust**：用聚类 Sandwich 估计，考虑了配对相关。

本机没有 `multgee`，但二元情形可以用 `glm` + `sandwich::vcovCL` 复算：

```
朴素 logistic：question = 0.1035 (SE 0.0910)
聚类稳健：      question = 0.1035 (SE 0.0640)
```

点估计 0.1035 与书一致；稳健 SE 0.0640 比朴素 SE 0.0910 小，因为配对正相关（样本 OR 10.9）意味着「同一个人提供的两条信息」有冗余，但远小于把两个人当独立时的方差。原书 multgee 的稳健 SE 为 0.0640 左右（书中四舍五入为 0.064），完全吻合。

同一批数据用恒等链接：

```
question = 0.02185 (稳健 SE 0.01350)
```

这就是 8.1.3 的比例差。恒等链接的系数直接是 $P(Y_1=1)-P(Y_2=1)$，比 logit 更好解释；但它的拟合值可能超出 $[0,1]$，且方差不稳定。二元边际模型常用 logit；需要直接报告比例差时，可以另拟合恒等链接，或用 8.1.3 的公式。

**GEE 的直觉**：它不假设完整的联合分布，只假设边际模型正确、工作相关结构大致合理，然后用稳健 Sandwich 修正标准误。工作相关结构选错，点估计仍一致，SE 仍近似正确——这是 GEE 的最大优点，也是它在大样本下流行的原因。

### 8.2.3 个体特定表与总体平均表

把每个个体的两条反应写成一个 $2\times2$ 部分表：

| 问题 | 是 | 否 |
|---|---|---:|
| $y_{i1}$：提高税收 | 1 | 0 |
| $y_{i2}$：降低生活水平 | 1 | 0 |

1144 个人就有 1144 张这样的部分表，叠成一张 $2\times2\times1144$ 的**个体特定表**。把这张三维表沿个体维消去，就得到表 8.1 的**总体平均表**。

这个视角解释了两件事：

1. 为什么表 8.1 的 227、132、107、678 只是「部分表类型」的计数：227 张是两行都 (1,0)，132 张是第一行 (1,0)、第二行 (0,1)，等等；
2. 为什么条件 logistic 只依赖 $n_{12}$ 与 $n_{21}$：每个个体的 $\alpha_i$ 在条件似然中被消掉，剩下的信息只来自「两个反应不一致」的个体。

### 8.2.4 条件 logistic 回归

模型 (8.3) 有 $n$ 个 $\alpha_i$，参数个数随样本量增长。直接做 ML 会有严重偏倚（甚至趋于 $2\beta$）。**条件 logistic 回归**的做法是：在「个体内」比较，把 $\alpha_i$ 消掉。

对二元配对，条件似然只使用不一致对：

$$
P(Y_{i1}=1,Y_{i2}=0\mid \text{不一致})=\frac{e^\beta}{1+e^\beta},
\qquad
P(Y_{i1}=0,Y_{i2}=1\mid \text{不一致})=\frac{1}{1+e^\beta}.
$$

于是条件 MLE 为

$$
e^{\hat\beta}=\frac{n_{12}}{n_{21}}.
$$

对表 8.1：$132/107=1.234$，$\hat\beta=0.210$。用 `survival::clogit` 复算：

```
question  coef 0.20997  exp(coef) 1.2336  se 0.1301  P 0.1065
```

与手算完全一致。条件 logistic 的 $P=0.1065$ 与 McNemar 的 $P=0.1059$ 几乎相同——这不是巧合：McNemar 正是条件 logistic 中 $\beta=0$ 的得分检验。

**条件 logistic 与 McNemar 的关系**：

- McNemar 检验 $\beta=0$；
- 条件 logistic 估计 $\beta$ 并给出区间；
- 两者都只用不一致对，因此有效样本量都是 $n^*$。

### 8.2.5 配对病例对照研究

表 8.3 是出生体重研究：每个低体重儿（病例）按母亲年龄配一个正常体重儿（对照），询问母亲是否吸烟。

| | 对照：不吸烟 | 对照：吸烟 |
|---|---:|---:|
| 病例：不吸烟 | 159 | 22 |
| 病例：吸烟 | 8 | 14 |

在配对病例对照中，每个配对贡献一个病例和一个对照；$X$（吸烟）的角色与 8.1 节相反。条件 logistic 仍给出

$$
e^{\hat\beta}=\frac{n_{12}}{n_{21}}=\frac{22}{8}=2.75.
$$

解释：吸烟者成为病例的优势，是不吸烟者的 2.75 倍。McNemar 检验 $z=(22-8)/\sqrt{30}=2.56$，$\chi^2=6.53$，$P=0.011$；精确二项 $P=0.016$。

**为什么回顾性数据也能估计 $e^\beta$？** 因为优势比是对称的：$P(Y\mid X)$ 的优势比等于 $P(X\mid Y)$ 的优势比。病例对照研究固定了 $Y$（病例/对照），观察 $X$（吸烟），但 $\exp(\beta)$ 仍是 $XY$ 关联的优势比。这是第 2、4 讲反复强调的性质；配对设计不改变它，只是把「独立样本」换成了「配对样本」。

---

## 8.3 名义多分类配对反应

### 8.3.1 基线类别边际模型

当反应有 $c>2$ 个名义类别，配对表是 $c\times c$ 方阵。边际齐性为

$$
\pi_{i+}=\pi_{+i},\qquad i=1,\ldots,c.
$$

边际模型用基线类别 logit：

$$
\log\frac{P(Y_t=j)}{P(Y_t=c)}=\alpha_j+\beta_j x_t,
\qquad j=1,\ldots,c-1.
$$

边际齐性等价于 $H_0:\beta_1=\cdots=\beta_{c-1}=0$，$df=c-1$。注意这里的 $\beta_j$ 是**边际**对数优势比，不是条件优势比；与二元情形一样，它把个体异质性平均掉。

### 8.3.2 例：咖啡品牌市场份额

表 8.5 是 541 位速溶咖啡购买者在两次购买时选择的品牌（5 类）。对角线上计数很大，说明多数人没有换品牌。两次购买的边际比例为：

| 品牌 | 第一次 | 第二次 |
|---|---:|---:|
| High Point | 0.32 | 0.25 |
| Taster's | 0.14 | 0.15 |
| Sanka | 0.38 | 0.43 |
| Nescafe | 0.07 | 0.06 |
| Brim | 0.10 | 0.11 |

原书用 GEE 拟合基线类别模型，整体检验 $H_0:\beta_1=\cdots=\beta_4=0$ 的 Wald 统计量为 $12.49$（$df=4$，$P=0.014$），CMH 统计量为 $12.29$（$P=0.015$）。两者都表明边际分布有变化。

变化主要来自 High Point 与 Sanka：

- High Point 从 0.32 降到 0.25。把其余品牌合并成「其他」，得到 $2\times2$ 表 $(93,78/42,328)$，McNemar $z=(78-42)/\sqrt{120}=3.29$，$P=0.001$；
- Sanka 从 0.38 升到 0.43，$z=-2.42$，$P=0.016$；
- Taster's、Nescafe、Brim 的变化不显著（$P=0.39,0.63,0.52$）。

**为什么整体检验显著，但只有两个品牌显著？** 整体检验有 4 个自由度，把「任何品牌有任何变化」都算进备择；逐品牌检验只看一个对比。多个品牌同时做检验还有多重比较问题。原书的结论是描述性的：High Point 降、Sanka 升，其余品牌证据弱。

### 8.3.3 Cochran–Mantel–Haenszel 检验

边际齐性的另一种检验是得分检验。对 $c=2$，它退化为 McNemar；对一般 $c$，它近似 $\chi^2_{c-1}$。R 的 `mantelhaen.test` 在个体特定数据上给出 CMH 统计量。对咖啡数据：$12.29$（$df=4$，$P=0.015$），与 GEE 的 Wald 检验接近。

CMH 与 GEE 的关系，类似 McNemar 与条件 logistic：前者是得分检验，后者是估计/ Wald。两者渐近等价，有限样本下略有差异。

### 8.3.4 对称模型与准对称模型

另一条路是对**联合分布**建模，而不是边际。

**对称模型**（symmetry）：

$$
\pi_{ij}=\pi_{ji}\quad\text{对所有 }i,j.
$$

它比边际齐性更强：不仅两个边际相同，连联合分布都关于对角线镜像。$c>2$ 时，边际齐性可以在不对称的情况下成立，所以对称 $\Rightarrow$ 边际齐性，但反过来不成立。

对称模型的 logit 形式：

$$
\log(\pi_{ij}/\pi_{ji})=0.
$$

它的标准化残差为

$$
r_{ij}=\frac{n_{ij}-n_{ji}}{\sqrt{n_{ij}+n_{ji}}}.
$$

对 $c=2$，这就是 McNemar 的 $z$；$r_{ij}^2$ 就是 McNemar 统计量。

**准对称模型**（quasi-symmetry, QS）：

$$
\log(\pi_{ij}/\pi_{ji})=\beta_i-\beta_j. \tag{8.4}
$$

它允许边际不同，但要求「行 $i$ 相对行 $j$ 的优势」只依赖于 $i,j$，不依赖于其他类别。有一个参数冗余，通常设 $\beta_1=0$ 或 $\beta_c=0$。

对 QS，边际齐性等价于所有 $\beta_i=0$，即对称模型。因此检验边际齐性可以写成：

$$
H_0:\text{对称}\quad\text{vs}\quad H_1:\text{准对称},
$$

用两个模型的偏差差，$df=c-1$。

**怎么拟合 QS？** 把每一对相反格 $(n_{ij},n_{ji})$ 当成一个二项观测，成功概率为 $n_{ij}/(n_{ij}+n_{ji})$，logit 为 $\beta_i-\beta_j$。构造 $c$ 个人造变量，第 $i$ 个取 $+1$、第 $j$ 个取 $-1$，其余 0；强制截距为 0。用 `glm(cbind(nij,nji) ~ -1 + ...)` 即可。

### 8.3.5 咖啡数据的对称与准对称

对表 8.5：

- 对称模型偏差 $22.47$（$df=10$）；
- 准对称模型偏差 $9.97$（$df=6$）；
- 偏差差 $12.50$（$df=4$，$P=0.014$），拒绝边际齐性。

对称模型的失拟主要来自 High Point → Sanka：$n_{13}=44$、$n_{31}=17$，标准化残差

$$
\frac{44-17}{\sqrt{44+17}}=3.46.
$$

准对称模型给出 $\hat\beta_1=0.595$、$\hat\beta_3=-0.113$，所以

$$
\hat\beta_1-\hat\beta_3=0.709,\qquad e^{0.709}=2.03.
$$

即从 High Point 转到 Sanka 的估计概率是从 Sanka 转到 High Point 的 2.03 倍。这与边际比例「High Point 降、Sanka 升」一致。

### 交互演示：咖啡品牌边际比例的变化

<div class="viz" id="viz-coffee" data-viz>
<div class="viz-head"><p class="viz-title">图 8.2　五个咖啡品牌在两次购买中的边际比例</p><p class="viz-sub">原书表 8.5 的重新绘制。横轴为两次购买，纵轴为选择比例；选择品牌，读数给出该品牌「该品牌 vs 其他」的 $2\times2$ McNemar 检验。观察 High Point 与 Sanka 的相反走势。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="coffee-brand">品牌</label><select id="coffee-brand"><option value="0" selected>High Point</option><option value="1">Taster's</option><option value="2">Sanka</option><option value="3">Nescafe</option><option value="4">Brim</option></select></div>
</div><div id="coffee-plot"></div>
<div class="viz-readout" id="coffee-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>High Point</span><span class="item"><span class="swatch" style="background:var(--series-2)"></span>Taster's</span><span class="item"><span class="swatch" style="background:var(--series-3)"></span>Sanka</span><span class="item"><span class="swatch" style="background:var(--series-4)"></span>Nescafe</span><span class="item"><span class="swatch" style="background:var(--series-5)"></span>Brim</span></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-coffee');
    if(!host||!window.CDAChart) return;
    var C=window.CDAChart.Chart;
    var first=[0.32,0.14,0.38,0.07,0.10], second=[0.25,0.15,0.43,0.06,0.11];
    var names=['High Point',"Taster's",'Sanka','Nescafe','Brim'];
    var cells=[[93,42,78,328],[46,36,29,430],[155,76,49,261],[15,18,21,487],[27,33,28,453]];
    function draw(){
      var b=+document.getElementById('coffee-brand').value;
      var c=new C(document.getElementById('coffee-plot'),{
        height:360,xDomain:[0,1.22],yDomain:[0,0.48],
        xLabel:'购买时点',yLabel:'选择比例',
        xTickValues:[0,1],xFormat:function(v){return v<0.5?'第一次':'第二次'},
        yTickValues:[0,0.1,0.2,0.3,0.4],
        yFormat:function(v){return v.toFixed(2)}
      });
      c.setScales([0,1.22],[0,0.48]).axes();
      for(var k=0;k<5;k++){
        c.line([[0,first[k]],[1,second[k]]],{color:'var(--series-'+(k+1)+')',width:k===b?3.4:1.8,opacity:k===b?1:0.55});
        c.dots([[0,first[k]],[1,second[k]]],{color:'var(--series-'+(k+1)+')',r:k===b?5:3.5});
        c.label(1.06,second[k],names[k],{color:'var(--ink-2)',dx:0,anchor:'start'});
      }
      var cc=cells[b], n12=cc[2], n21=cc[1];
      var z=(n12-n21)/Math.sqrt(Math.max(n12+n21,1));
      var p=2*(1-pnorm(Math.abs(z)));
      function pnorm(x){var t=1/(1+0.2316419*Math.abs(x)),d=0.3989423*Math.exp(-x*x/2);var pr=d*t*(0.3193815+t*(-0.3565638+t*(1.781478+t*(-1.821256+t*1.330274))));return x>0?1-pr:pr;}
      document.getElementById('coffee-read').innerHTML=
        '<p>'+names[b]+'：第一次 '+first[b].toFixed(2)+'，第二次 '+second[b].toFixed(2)+'，差 $='+(second[b]-first[b]).toFixed(2)+'$。</p>'+
        '<p>折叠成「该品牌 vs 其他」：$n_{12}='+n12+'$，$n_{21}='+n21+'$，$z='+z.toFixed(2)+'$，双侧 $P='+(isFinite(p)?p.toFixed(3):'—')+'$。</p>'+
        '<p>整体边际齐性检验（4 个自由度）$P=0.014$；逐品牌检验只回答单个品牌的对比，不能代替整体检验，也要考虑多重比较。</p>';
    }
    host.__redraw=draw;
    document.getElementById('coffee-brand').addEventListener('change',draw);
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>

---

## 8.4 有序配对反应

### 8.4.1 累积 logit 边际模型

当类别有序，把类别当名义做边际齐性检验会浪费信息。累积 logit 边际模型为

$$
\operatorname{logit}[P(Y_1\le j)]=\alpha_j+\beta,\qquad
\operatorname{logit}[P(Y_2\le j)]=\alpha_j,
$$

即

$$
\operatorname{logit}[P(Y_t\le j)]=\alpha_j+\beta x_t,
\qquad x_1=1,\ x_2=0.
$$

它假定**比例优势**：$\beta$ 对每个累积概率都相同。$e^\beta$ 是「$Y_1$ 落在 $j$ 或以下而非以上」的优势，相对于 $Y_2$ 的同一优势。$P(Y_1\le j)>P(Y_2\le j)$ 表示 $Y_1$ 的类别更低（更频繁）；$\beta>0$ 表示 $Y_1$ 更偏向低类别。

这个模型只有 $df=1$，比名义检验的 $c-1$ 更省参数、更有功效。代价是比例优势假设；若不成立，需要改序贯模型或相邻类别模型（第 6 章）。

### 8.4.2 例：回收与少开车

表 8.6 是 1230 人对两个环保行为的频率评分（1=总是，4=从不）：

| 回收 \ 少开车 | 总是 | 经常 | 有时 | 从不 |
|---|---:|---:|---:|---:|
| 总是 | 12 | 43 | 163 | 233 |
| 经常 | 4 | 21 | 99 | 185 |
| 有时 | 4 | 8 | 77 | 230 |
| 从不 | 0 | 1 | 18 | 132 |

原书 GEE 给出 $\hat\beta=2.754$（稳健 SE 0.081），$e^{2.754}=15.7$。解释：回收上「总是」而非其余三类的估计优势，是少开车上「总是」的 15.7 倍。Wald $z=2.754/0.081=34.0$，极强证据。

本机用 `VGAM::vglm` 把配对当独立拟合累积 logit，点估计为 2.7536，与书一致；朴素标准误 0.093 **偏大**（配对正相关使差值的实际方差更小），稳健 SE 0.081 需 GEE（`multgee` 未安装）。这里再次看到：**点估计可以由朴素似然得到，标准误必须考虑配对相关**。

### 8.4.3 有序准对称模型

有序版本的准对称模型为

$$
\log(\pi_{ij}/\pi_{ji})=\beta(u_j-u_i), \tag{8.5}
$$

其中 $u_i$ 是类别得分。它把 QS 的 $\beta_i-\beta_j$ 换成「得分差 × 一个斜率」，参数从 $c-1$ 个降到 1 个。

拟合方法：把 $(n_{ij},n_{ji})$ 当二项，预测变量 $x=u_j-u_i$，强制截距为 0：

```r
glm(cbind(nij, nji) ~ -1 + x, family = binomial, data = d)
```

对称/边际齐性是 $\beta=0$。检验用对称模型与有序 QS 的偏差差，$df=1$。

### 8.4.4 回收数据的再分析

对表 8.6：

- 对称模型偏差 $1106.12$（$df=6$）；
- （名义）准对称模型偏差 $2.68$（$df=3$）——本课复算为 2.6751，与书一致；
- 有序准对称偏差 $4.41$（$df=5$），$\hat\beta=2.394$（SE 0.151）。

对称 vs 有序 QS 的 LR：

$$
1106.12-4.41=1101.71,\qquad df=1,\qquad P<0.0001.
$$

$\hat\beta>0$ 表示列变量（少开车）的类别更高（更不频繁）。边际均值：回收 2.14（接近「经常」），少开车 3.54（介于「有时」与「从不」）。这与「人们回收比少开车更频繁」的常识一致。

**为什么有序 QS 的偏差（4.41）比一般 QS（2.68）大？** 因为有序模型只用一个参数，约束更强；但它仍然拟合良好（$df=5$，$P\approx0.49$）。如果有序趋势是主要模式，牺牲一点拟合换取 1 个自由度的简洁是值得的。

---

## 8.5 评定者一致性

### 8.5.1 数据与问题

表 8.7 是两位病理学家对 118 张宫颈玻片的诊断，类别 1–4 有序：

$$
\begin{matrix}
22&2&2&0\\
5&7&14&0\\
0&2&36&0\\
0&1&17&10
\end{matrix}
$$

对角线是一致，非对角线是不一致。**一致性不同于关联**：若一位观察者总比另一位高一个等级，关联可以很强，但完全不一致。所以不能只看优势比或相关系数。

### 8.5.2 独立性模型的残差

把独立性模型当基线：若两位观察者的评定独立，预期计数为 $n_{i+}n_{+j}/n$。表 8.7 的独立性偏差 $118.0$（$df=9$），拟合极差。标准化残差为

$$
\begin{matrix}
8.49&-0.47&-5.95&-1.76\\
-0.50&3.20&-0.54&-1.76\\
-4.08&-1.22&5.51&-2.28\\
-3.30&-1.32&0.28&5.93
\end{matrix}
$$

对角线全为正（8.49、3.20、5.51、5.93），非对角线大多为负。这说明一致比偶然预期多，不一致比预期少；但第 1 类的一致特别强，第 2 类较弱。

### 8.5.3 准独立模型

准独立（quasi-independence, QI）模型：

$$
\log\mu_{ij}=\lambda+\lambda_i^X+\lambda_j^Y+\delta_i I(i=j).
$$

它对每个对角格加一个参数 $\delta_i$，允许该格的一致超出独立性预期。性质：

- 对角格完美拟合：$\hat\mu_{ii}=n_{ii}$；
- 非对角格仍服从独立性：**在观察者不一致的条件下，X 与 Y 独立**。

对表 8.7，QI 偏差 $13.18$（$df=5$），比独立性模型的 118.0 好得多，但仍有余量。$\hat\delta=(3.86,0.60,1.90,20.99)$；最后一个趋于无穷，因为第 4 类非对角格只有 (4,3)=17 与 (3,4)=0，边界解。原书也注明「ML actually infinite」。

QI 的不足：它假定不一致时 X 与 Y 独立，但有序评定的不一致往往仍有正关联（相邻类别更容易混淆）。准对称模型允许非对角格也有关联，偏差降到 $0.978$（书中记作 1.0；$df=2$），明显更好。注意这里的准对称拟合落在边界：$(1,4)$ 与 $(4,1)$ 两格都为 0，导致部分系数趋于 $\pm\infty$、标准误无意义。偏差值可用，系数不应逐个解释。

对称模型偏差 $39.2$（$df=5$），与 QS 的差 $38.2$（$df=3$）说明两个观察者的边际分布不同——一致性不完美，部分来自「一位观察者更倾向于给高/低类别」。

### 8.5.4 汇总一致性的优势比

对类别 $a,b$，定义

$$
\tau_{ab}=\frac{\pi_{aa}\pi_{bb}}{\pi_{ab}\pi_{ba}}.
$$

它衡量「两位观察者在『哪个个体属于 a、哪个属于 b』上一致而非不一致」的优势。$\tau_{ab}>1$ 表示一致更可能。

在 QI 模型下，

$$
\tau_{ab}=\exp(\delta_a+\delta_b).
$$

例如 $\hat\delta_2=0.60$、$\hat\delta_3=1.90$，所以

$$
\hat\tau_{23}=\exp(0.60+1.90)=12.3.
$$

一致程度很强。注意这是**类别对**的一致性，不是单个类别的边际比例；它把「a 与 b 混淆」的方向性考虑进去了。

### 8.5.5 kappa

Cohen 的 kappa：

$$
\kappa=\frac{\sum_i\pi_{ii}-\sum_i\pi_{i+}\pi_{+i}}
{1-\sum_i\pi_{i+}\pi_{+i}}.
$$

分子是「实际一致 − 独立性下预期一致」，分母是「最大可能一致 − 独立性下预期一致」。$\kappa=0$ 表示一致仅达到偶然水平；$\kappa=1$ 表示完全一致。

对表 8.7：

$$
\sum_i\hat\pi_{ii}=\frac{22+7+36+10}{118}=0.636,\qquad
\sum_i\hat\pi_{i+}\hat\pi_{+i}=0.281,
$$

$$
\hat\kappa=\frac{0.636-0.281}{1-0.281}=0.49.
$$

原书 `psych::cohen.kappa` 给出未加权 $\kappa=0.49$（95% CI 0.38–0.60），二次加权 $\kappa=0.78$（0.71–0.86）。本机未装 `psych`，用公式复算未加权 $\kappa=0.4930$，二次加权 $\kappa=0.7838$，与书一致。

**kappa 的争议**：它强烈依赖边际分布。同一诊断过程，若病例构成不同，kappa 会变。比如两位观察者都把 90% 的片子判为阴性，偶然一致会很高，kappa 被压低；反之亦然。所以 kappa 不能单独作为「一致性好坏」的绝对标准，最好与 QI/QS 模型、具体的不一致模式一起报告。

---

## 8.6 Bradley–Terry 配对偏好模型

### 8.6.1 模型

表 8.8 是五位男子网球选手 2014–2018 年的交手记录（胜者行 × 负者列）。Bradley–Terry 模型：

$$
\operatorname{logit}(\Pi_{ij})
=\log\frac{\Pi_{ij}}{\Pi_{ji}}
=\beta_i-\beta_j,
$$

其中 $\Pi_{ij}$ 是 $i$ 战胜 $j$ 的概率。没有截距，有一个参数冗余（设 $\beta_5=0$）。$\beta_i>\beta_j$ 表示 $i$ 更强；$\beta_i=\beta_j$ 时胜率 $1/2$。

它与准对称模型 (8.4) 是同一个模型：把 $(n_{ij},n_{ji})$ 当二项，成功概率 $\Pi_{ij}$，logit 为 $\beta_i-\beta_j$。因此也可以用 `glm(cbind(nij,nji) ~ -1 + ...)` 拟合。

### 8.6.2 男子网球排名

R 输出（以 Wawrinka 为基线）：

```
Djokovic  1.1761 (SE 0.4995)
Federer   1.1358 (SE 0.5109)
Murray   -0.5685 (SE 0.5683)
Nadal    -0.0618 (SE 0.5149)
Wawrinka  0 (baseline)
Residual deviance: 4.3958 on 6 df
```

排序：Djokovic ≈ Federer > Nadal > Murray > Wawrinka（注意 Nadal 与 Murray 的区间重叠，排序不唯一）。模型偏差 $4.40$（$df=6$），拟合良好。

预测胜率：

- Federer vs Djokovic：$\exp(1.1358-1.1761)/(1+\exp(\cdots))=0.490$；
- Federer vs Murray：$\exp(1.1358+0.5685)/(1+\exp(\cdots))=0.846$。

样本中 Federer 对 Murray 是 5 胜 0 负，但模型给 0.846 而不是 1.00——这就是**平滑**：小样本的极端比例被拉回合理范围。

Federer 与 Djokovic 的差 $\hat\beta_2-\hat\beta_1=-0.040$，SE $=0.417$，95% CI $(-0.858,0.778)$，对应胜率区间 $(0.30,0.69)$，差异不显著。

**模型假设的局限**：独立同分布的二项试验假定过于简单。胜率可能随场地（红土/草地/硬地）和时间变化；球员状态、伤病、赛制也会影响。Bradley–Terry 给出的是一个**平均**排序，不是每场比赛的精确预测。若要纳入协变量，可用 Bradley–Terry 回归或广义线性混合模型。

---

## 完整案例：配对数据该用哪条路？

配对数据的形式很多，模型选择的第一步不是「拟合什么」，而是「问什么问题」。下面给出一棵决策树。

### 第一步：反应是二元、名义还是有序？

- 二元 → 8.1–8.2；
- 名义多分类 → 8.3；
- 有序多分类 → 8.4；
- 两位评定者的同一批评定 → 8.5；
- 两两偏好/胜负 → 8.6。

### 第二步：问的是边际分布，还是关联/一致结构？

- **边际分布是否相同**（两个问题的「是」比例、两次购买的品牌份额、两种行为的频率）→ 边际模型、McNemar、累积 logit 边际模型、对称/准对称；
- **两个变量如何关联/一致**（评定者一致性、类别间的转移模式）→ 对数线性模型、QI/QS、kappa、Bradley–Terry。

这两类问题可以同时问，但不要用一个模型的 $P$ 值回答另一个问题。例如咖啡数据：

- 「品牌份额变了吗？」→ 边际齐性检验（$P=0.014$）；
- 「换品牌的模式是什么？」→ 对称/QS 的残差与 $\beta_i-\beta_j$（High Point → Sanka 更多）。

### 第三步：平均还是个体内？

- 想要**总体平均**的效应（公共卫生、政策）→ 边际模型 + GEE 稳健 SE；
- 想要**同一个体内**的效应（临床、个体化）→ 条件 logistic / 个体特定模型；
- 两者数值不同是正常的，不要强行让它们相等。

### 第四步：报告什么？

至少报告：

1. 配对表的完整计数（不要只报两个边际比例）；
2. 不一致对的数量（McNemar 的有效样本量）；
3. 效应大小及其区间（比例差、OR、kappa）；
4. 模型拟合（偏差、残差、对称性检验）；
5. 配对结构带来的推断修正（稳健 SE、条件似然）。

### 第五步：一个常见错误的诊断

若有人把表 8.1 的两行当独立样本，做两比例 $z$ 检验，会得到

$$
z=\frac{0.314-0.292}{\sqrt{0.314(0.686)/1144+0.292(0.708)/1144}}\approx1.14,
$$

比 McNemar 的 1.62 小。为什么？因为独立样本公式忽略了两个比例的正相关；配对正相关使差值的方差**变小**，检验更有效。把配对当独立，不仅标准误错，连结论方向都可能错。**配对数据的第一条纪律：永远不要把配对拆成独立样本。**

---

## 原书问题记录

1. **译稿页眉页码错误**：本章译稿页眉写「原书第 242–267 页」，这是 PDF 物理页；纸书印刷页是 227–252，偏移 15。本讲页码引用均已换算。
2. **表 8.1 的「未知单元概率」**：表中括号内是 $\pi_{ij}$，不是拟合值；阅读时不要把它当模型输出。原书标题已注明「unknown cell probabilities」。
3. **McNemar 的连续性校正**：R 的 `mcnemar.test` 默认 `correct=TRUE`，会给出略小的统计量；原书用未校正的 $z^2$。本讲统一用 `correct=FALSE`，并注明差异。
4. **表 8.1 的精确检验**：原书只给渐近 $P=0.106$；本课补算精确二项 $P=0.120$。两者接近，但小样本时应以精确为准。
5. **8.1.2 的 Wald 区间与得分区间**：原书说「这也是得分置信区间」。本课按书中公式把它作为 Wald 区间复算，数值与书中一致；两种区间在此例几乎重合，但反演目标不同（Wald 用 $\hat\delta$ 处的方差，得分区间在 $H_0$ 处评估方差），小样本时不应假定总相同。
6. **8.2.2 的稳健 SE**：原书 multgee 的 `san.se` 是稳健 SE；本课用 `sandwich::vcovCL` 复算二元情形，得到 0.0640，与书一致。名义/有序的稳健 SE 因 `multgee` 未安装，只引用原书输出。
7. **条件 OR 与边际 OR 的差别**：表 8.1 的条件 OR 1.23、边际 OR 1.11。原书用「个体特定 vs 边际」解释；这不是估计偏倚，而是两个不同的目标量。报告时必须说清是哪一个。
8. **8.2.4 的「$\hat\beta$ 趋于 $2\beta$」**：这是无条件 ML 在个体截距随 $n$ 增长时的渐近偏倚（incidental parameters problem），不是有限样本偏差。条件 ML 消除它。
9. **表 8.5 的 5×5 表**：原书正文说「主对角线较大」，但第 4 行第 3 列（Nescafe → Sanka）为 9、第 3 行第 4 列（Sanka → Nescafe）为 9，恰好相等；不要误以为所有非对角都小。
10. **对称模型的 $df$**：$c\times c$ 表有 $c(c-1)/2$ 对相反格；若某一对两格都为 0（如表 8.7 的 (1,4)/(4,1)），该对不提供信息，$df$ 减 1。表 8.7 的对称 $df=5$、QS $df=2$ 就是这个原因。
11. **表 8.7 的 QI 边界解**：$\hat\delta_4=20.99$（SE 4988.9）是数值上的无穷大，因为第 4 类只有一个非对角观测。原书注明「ML actually infinite」，不要把这个数当有限估计解释。
12. **加权 kappa 的权重**：`psych::cohen.kappa` 默认的加权方式与二次权重不同；原书报 0.78，本课按二次权重复算 0.7838，数值接近但定义要写清。报告 kappa 时必须注明加权方案。
13. **Bradley–Terry 的基线**：原书设 $\beta_5=0$（Wawrinka）；换基线会改变所有 $\beta_i$ 的数值，但 $\beta_i-\beta_j$ 与胜率不变。比较软件输出时先看基线。
14. **表 8.8 的「—”**：对角线不是 0 场比赛，而是「自己对自己」无定义；拟合时只使用上三角的 10 对。不要把它当缺失数据删除整行。
15. **本课未复算的内容**：`multgee` 的名义/有序稳健 SE、`psych` 的 kappa 区间、`BradleyTerry2` 的进阶输出均未在本机运行；相关数值只引用原书，正文已标注。`VGAM` 的累积 logit 点估计与书一致，但朴素 SE 不可用于配对推断。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 8.1　McNemar 的手算</div>
<p>某配对表 $n_{11}=40$、$n_{12}=25$、$n_{21}=10$、$n_{22}=25$。求两个边际比例、差值、McNemar $z$ 与双侧 $P$；并解释为什么 $n_{11}+n_{22}=65$ 不进入检验。</p>
<details><summary>展开答案</summary>
<div><p>$p_1=(40+25)/100=0.65$，$p_2=(40+10)/100=0.50$，差 $0.15$。$z=(25-10)/\sqrt{35}=2.536$，$P=0.0112$。一致对只说明两个问题「同向」，对「哪个问题『是』更多」没有信息；在 $H_0$ 下它们对两个边际的贡献相同，因而抵消。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.2　比例差的区间</div>
<p>续 8.1，求差值 $\hat\delta$ 的标准误与 95% Wald 区间；若 $n^*=35$ 较小，你会怎么改进？</p>
<details><summary>展开答案</summary>
<div><p>$\mathrm{SE}=\sqrt{35-(15)^2/100}/100=\sqrt{32.75}/100=0.0572$；区间 $0.15\pm1.96(0.0572)=(0.038,0.262)$，不包含 0。$n^*$ 较小时，Wald 覆盖率可能不足；可用 Agresti–Min 加 2 校正，或用得分/精确区间。另注意 $n^*=35$ 刚过常用的 10，但两个比例不算极端，渐近尚可。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.3　边际 vs 条件</div>
<p>表 8.1 的边际 OR 为 1.11，条件 OR 为 1.23。哪个更大？为什么？若个体异质性 $\alpha_i$ 的方差增大，两个 OR 会怎么变？</p>
<details><summary>展开答案</summary>
<div><p>条件 OR 更大（1.23 > 1.11）。边际 OR 把个体「容易说是/否」的异质性平均掉，平均后的优势比被拉向 1；条件 OR 在同一个人体内比较，不受这种异质性影响。若 $\alpha_i$ 方差增大，边际 OR 会更接近 1，条件 OR 基本不变。这是不可合并性（noncollapsibility），不是偏倚。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.4　条件 logistic 与 McNemar</div>
<p>对 $n_{12}=18$、$n_{21}=6$ 的配对表，求条件 OR、条件 logistic 的 $\hat\beta$ 与 McNemar 统计量；验证 $z^2$ 与 McNemar 卡方相同。</p>
<details><summary>展开答案</summary>
<div><p>条件 OR $=18/6=3$，$\hat\beta=\log 3=1.099$。McNemar $z=(18-6)/\sqrt{24}=2.449$，$z^2=6.0$，$P=0.0143$。条件 logistic 的得分检验正是 McNemar，所以 $z^2$ 相同；条件 MLE 的 Wald 检验 $z=1.099/\mathrm{SE}$ 在有限样本下略有不同。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.5　病例对照的方向</div>
<p>表 8.3 的条件 OR 为 2.75。若把「病例/对照」的行列互换，OR 会变吗？若把「吸烟/不吸烟」互换呢？</p>
<details><summary>展开答案</summary>
<div><p>病例/对照互换：$n_{12}$ 与 $n_{21}$ 互换，OR 变成 $8/22=0.364=1/2.75$，方向反转，但「吸烟与病例正相关」的结论不变（取倒数即可）。吸烟/不吸烟互换：同样取倒数。优势比的方向依赖于参照类，报告时必须写清参照。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.6　咖啡品牌的整体检验</div>
<p>咖啡数据整体 Wald 检验 $12.49$（$df=4$，$P=0.014$），但只有 High Point 与 Sanka 的逐品牌检验显著。能否说「整体检验只反映这两个品牌」？</p>
<details><summary>展开答案</summary>
<div><p>不能直接这么说。整体检验的备择是「至少一个 $\beta_j\neq0$」，它把四个对比合在一起；显著可能由两个强信号驱动，也可能由多个弱信号累积。要支持「主要是 High Point 与 Sanka」，需要看各品牌的效应大小与方向（High Point 降 0.07、Sanka 升 0.05，其余变化小），并承认逐品牌检验没有做多重比较校正。描述性结论可以，但不要把它当成严格证明。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.7　对称 vs 准对称</div>
<p>对 $3\times3$ 表，对称模型与准对称模型的自由度各是多少？若某一对相反格两格都为 0，自由度怎么变？</p>
<details><summary>展开答案</summary>
<div><p>$3\times3$ 有 $3$ 对相反格。对称模型无参数，$df=3$；准对称模型有 $c-1=2$ 个自由参数，$df=3-2=1$。若某一对两格都为 0，该对不提供二项信息，从分析中删除，两个模型的 $df$ 都减 1：对称 $df=2$、QS $df=0$（饱和）。表 8.7 的 $4\times4$ 正是这种情况（(1,4) 与 (4,1) 都为 0），所以对称 $df=5$、QS $df=2$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.8　对称模型的残差</div>
<p>某 $2\times2$ 配对表 $n_{12}=30$、$n_{21}=12$。求对称模型的标准化残差与 McNemar 统计量；两者是什么关系？</p>
<details><summary>展开答案</summary>
<div><p>$r=(30-12)/\sqrt{42}=2.777$；McNemar $z^2=7.714$，恰好是 $r^2$。对 $2\times2$，对称模型的残差就是 McNemar 的 $z$；$r^2$ 就是 McNemar 卡方。这也是「McNemar 是条件 logistic 的得分检验」的另一种表述。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.9　有序检验的功效</div>
<p>表 8.6 的名义边际齐性检验 $df=3$，有序累积 logit 检验 $df=1$。为什么有序检验通常更有功效？什么时候它会失效？</p>
<details><summary>展开答案</summary>
<div><p>有序检验把「类别越高/越低」的方向信息合成一个趋势参数，$df=1$，不分散到多个方向；若真实效应是单调趋势，同样的样本量下 $z$ 更大。失效情形：效应不是单调的（例如中间类别变化最大、两端不变），此时比例优势假设不成立，单参数模型会低估或漏掉效应，应改用名义检验或相邻类别模型。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.10　kappa 的边际依赖</div>
<p>两位观察者对 100 个对象评分，边际均为 (50,50)，观察一致 70。求 kappa。若边际改为 (90,10)，观察一致仍为 70（对角线 65 与 5），kappa 变成多少？说明什么？</p>
<details><summary>展开答案</summary>
<div><p>第一种：$p_o=0.70$，$p_e=0.5^2+0.5^2=0.50$，$\kappa=(0.70-0.50)/(1-0.50)=0.40$。第二种：$p_o=0.70$，$p_e=0.9^2+0.1^2=0.82$，$\kappa=(0.70-0.82)/(1-0.82)=-0.667$。观察一致相同，kappa 却从 0.40 变成负值，因为偶然一致的比例大幅上升。这说明 kappa 强烈依赖边际分布，不能脱离边际谈「一致性好坏」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.11　准独立模型</div>
<p>表 8.7 的 QI 偏差 13.18（$df=5$），QS 偏差 1.0（$df=2$）。QI 与 QS 的差别是什么？为什么 QS 拟合更好？</p>
<details><summary>展开答案</summary>
<div><p>QI 只对对角格加参数，非对角格仍假定 X 与 Y 独立；QS 允许非对角格也有关联（$\log(\pi_{ij}/\pi_{ji})=\beta_i-\beta_j$）。有序评定的不一致往往集中在相邻类别，非对角格仍有正关联，所以 QI 不够；QS 多估计 3 个参数，偏差从 13.18 降到 1.0，改善显著。代价是 QS 的参数更多、解释更复杂。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.12　Bradley–Terry 的胜率</div>
<p>三位选手 $\beta=(1.2,0.4,0)$。求 A 胜 B、A 胜 C、B 胜 C 的概率；若 A 与 B 的 $\beta$ 差的标准误为 0.5，差异显著吗？</p>
<details><summary>展开答案</summary>
<div><p>$P(A>B)=e^{0.8}/(1+e^{0.8})=0.690$；$P(A>C)=e^{1.2}/(1+e^{1.2})=0.769$；$P(B>C)=e^{0.4}/(1+e^{0.4})=0.599$。$\beta_A-\beta_B=0.8$，$z=0.8/0.5=1.6$，$P=0.11$，不显著。点估计看起来 A 更强，但样本不足以排除「两人实力相同」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.13　配对 vs 独立</div>
<p>把表 8.1 当独立样本做两比例检验，$z\approx1.14$；McNemar $z=1.62$。为什么配对检验更敏感？如果两个反应负相关，结论会反过来吗？</p>
<details><summary>展开答案</summary>
<div><p>配对正相关使差值 $p_1-p_2$ 的方差小于独立样本公式，因此同样的差值给出更大的 $z$。若两个反应负相关，差值的方差会变大，McNemar 可能比独立检验更不敏感；但 McNemar 仍使用正确的方差，独立检验则高估或低估。关键不是「配对一定更显著」，而是「配对必须用配对的方法」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.14　模型选择</div>
<p>一位研究者有两位放射科医生对同一批 CT 的 5 级有序评分，想问「两位医生的一致性有多强」。你会推荐哪些方法？如果还想问「医生 A 是否系统性地给分更高」，又该用什么？</p>
<details><summary>展开答案</summary>
<div><p>一致性强弱：加权 kappa（有序，二次或线性权重）+ 准独立/准对称模型看对角线与非对角模式；若关注不一致的具体类别，用 QS 的 $\beta_i-\beta_j$ 或 $\tau_{ab}$。系统性偏高：用有序准对称模型 $\log(\pi_{ij}/\pi_{ji})=\beta(u_j-u_i)$，检验 $\beta=0$；或直接用配对 Wilcoxon 符号秩检验/累积 logit 边际模型。两者回答不同问题，应同时报告。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 配对数据 | matched pairs | 同一或匹配个体的两次观测 |
| 边际齐性 | marginal homogeneity | 两个边际分布相同 |
| McNemar 检验 | McNemar test | 二元配对边际齐性的检验 |
| 不一致对 | discordant pairs | $n_{12}$ 与 $n_{21}$ |
| 边际模型 | marginal model | 对总体平均概率建模 |
| 个体特定模型 | subject-specific model | 每个个体有独立截距 |
| 条件 logistic | conditional logistic regression | 消去个体截距的似然 |
| 总体平均表 | population-averaged table | 把个体特定表消去个体维 |
| 个体特定表 | subject-specific table | 每个配对一张 $2\times2$ 部分表 |
| 不可合并性 | noncollapsibility | 平均后优势比趋向 1 |
| 广义估计方程 | GEE | 边际模型 + 稳健标准误 |
| 工作相关结构 | working correlation | GEE 中的相关假设 |
| 基线类别 logit | baseline-category logit | 名义多分类的 logit |
| 对称模型 | symmetry model | $\pi_{ij}=\pi_{ji}$ |
| 准对称模型 | quasi-symmetry model | $\log(\pi_{ij}/\pi_{ji})=\beta_i-\beta_j$ |
| 准独立模型 | quasi-independence model | 对角格加参数，非对角独立 |
| 有序准对称 | ordinal quasi-symmetry | $\log(\pi_{ij}/\pi_{ji})=\beta(u_j-u_i)$ |
| 累积 logit | cumulative logit | 有序反应的边际模型 |
| 比例优势 | proportional odds | 效应对所有累积概率相同 |
| 评定者一致性 | inter-rater agreement | 两位评定者的一致程度 |
| kappa | Cohen's kappa | 校正偶然一致后的指数 |
| 加权 kappa | weighted kappa | 按类别距离加权 |
| Bradley–Terry 模型 | Bradley–Terry model | 两两偏好的 logistic 模型 |
| 对数优势比 | log odds ratio | 关联强度的尺度 |
| 得分检验 | score test | 在 $H_0$ 处评估的检验 |

---

## 易错点

1. **把配对当独立**。这会用错标准误，甚至改变结论。看到「同一批人/匹配/两位评定者」，先想配对。
2. **McNemar 用了全部四格**。检验只用 $n_{12}$ 与 $n_{21}$；$n_{11}+n_{22}$ 不影响统计量。
3. **忘记连续性校正**。R 默认 `correct=TRUE`，与原书未校正结果略有差异；报告时注明。
4. **把边际 OR 与条件 OR 混为一谈**。表 8.1 是 1.11 vs 1.23；两个目标量，不是两个估计。
5. **认为条件 OR 一定更「真」**。取决于问题：政策关心总体平均，临床关心个体内；没有哪个天然更正确。
6. **GEE 的 naive SE 当稳健 SE**。naive 把配对当独立，通常偏大或偏小；必须看 robust/san.se。
7. **认为 GEE 需要正确的相关结构**。点估计对工作相关结构稳健；SE 也只要求近似正确，但极端错误会降低效率。
8. **在配对病例对照中把 OR 解释成风险比**。OR 是优势比，不是风险比；病例对照设计无法估计基线风险。
9. **对称模型 = 边际齐性**。$c=2$ 时两者等价；$c>2$ 时对称更强，边际齐性可以在不对称下成立。
10. **准对称模型的正规方程写错**。每对 $(i,j)$ 的 logit 是 $\beta_i-\beta_j$，构造变量时第 $i$ 个 +1、第 $j$ 个 −1，截距强制 0。
11. **忽略零格**。两格都为 0 的相反对不提供信息，$df$ 要减；一格为 0 会导致边界解（QI 的 $\hat\delta_4$）。
12. **把 kappa 当绝对标准**。kappa 依赖边际；同一个 $p_o$ 在不同边际下可以给出完全不同的 kappa。
13. **加权 kappa 不写权重**。线性、二次、Fleiss–Cohen 权重给出不同数值；不注明就无法比较。
14. **一致性 = 关联**。强关联可以伴随差一致性（系统性偏移）；要看对角线与非对角模式。
15. **有序检验用在非单调效应上**。比例优势假设不成立时，单自由度检验会失效；先看各累积 logit 的效应是否同向。
16. **Bradley–Terry 的基线混淆**。换基线改变 $\beta_i$ 数值，不改变胜率；比较输出时先看谁被设为 0。
17. **把 Bradley–Terry 当因果模型**。它只描述两两胜率，不解释为什么强；场地、时间、伤病都可能破坏独立性假设。
18. **小样本用渐近 McNemar**。$n^*<10$ 时用精确二项；$n^*$ 小且比例极端时，Wald 区间不可靠。
19. **忘记报告不一致对数量**。$n=1144$ 但 $n^*=239$；有效样本量远小于总样本，读者需要知道。
20. **把「不显著」当「无差异」**。表 8.1 的 $P=0.106$ 只说明证据不足，区间仍可包含有实际意义的差异；要结合区间与效应大小。

---

## 复习清单

- [ ] 能写出边际齐性的三种等价表述，并说明为什么只看 $n_{12}$ 与 $n_{21}$。
- [ ] 能手算 McNemar $z$、$z^2$ 与精确二项 $P$。
- [ ] 能推导比例差的标准误，并构造 Wald 区间。
- [ ] 能说出小样本时两种改进区间的方法。
- [ ] 能写出边际模型 (8.2) 与个体特定模型 (8.3)，并解释两个 $\beta$ 的区别。
- [ ] 能解释为什么边际 OR 比条件 OR 更接近 1。
- [ ] 能说明 GEE 的 naive 与 robust SE 的区别。
- [ ] 能用条件 logistic 复算 $n_{12}/n_{21}$，并说明它与 McNemar 的关系。
- [ ] 能解释配对病例对照中 OR 为什么仍可估计。
- [ ] 能写出基线类别边际模型与边际齐性的 $H_0$。
- [ ] 能复述咖啡数据的整体检验与逐品牌检验结果。
- [ ] 能写出对称模型、准对称模型及其自由度。
- [ ] 能用偏差差检验边际齐性，并解释 $df=c-1$。
- [ ] 能写出累积 logit 边际模型，解释 $e^\beta$。
- [ ] 能写出有序准对称模型，说明它与一般 QS 的参数个数差异。
- [ ] 能解释为什么有序检验通常比名义检验更有功效。
- [ ] 能写出准独立模型，说明对角格为什么完美拟合。
- [ ] 能计算 $\tau_{ab}=\exp(\delta_a+\delta_b)$ 并解释。
- [ ] 能计算未加权 kappa，并说明它对边际的依赖。
- [ ] 能写出 Bradley–Terry 模型，解释 $\beta_i-\beta_j$ 与胜率。
- [ ] 能说明 Bradley–Terry 与准对称模型的等价性。
- [ ] 能根据研究问题选择边际模型、条件模型、对称/QS 或一致性模型。
- [ ] 能列出配对数据分析至少五项报告内容。

> **下一讲**：[第 9 章　相关聚类反应的边际模型](09-marginal-models.html) —— 当配对从「两个人」扩展到「一个 cluster 内的多个人」、从「两个时点」扩展到「多次随访」时，GEE 与边际模型成为主线；下一讲把本章的「总体平均」思想推广到聚类数据，并系统处理工作相关结构与稳健推断。
