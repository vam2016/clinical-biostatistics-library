# 第 2 章　列联表分析

## 学习目标

读完本章，你应该能够：

1. 在 $r\times c$ 列联表中区分联合、边际与条件概率，并由单元格计数算出三者。
2. 判断一张表应当按「固定行合计的二项抽样」还是「固定总样本量的多项抽样」来分析。
3. 计算并解释比例差、相对危险度与优势比，说明三者各自回答什么问题。
4. 写出比例差的标准误 (2.1)，构造 Wald 区间，并说明小样本与边界比例下的失效方式。
5. 由交叉乘积比计算优势比，解释调换行、列时取倒数、转置时不变的对称性。
6. 在对数尺度上构造优势比的 Wald 区间，说明为什么要先取对数再反变换。
7. 说明优势比与相对危险度的关系，以及病例对照研究为什么只能估计优势比。
8. 计算 Pearson $X^2$ (2.3) 与似然比 $G^2$ (2.4)，用自由度 $(r-1)(c-1)$ 求 P 值。
9. 计算标准化残差 (2.5)，识别关联主要来自哪些单元格，并解释 $G^2$ 的可加分解。
10. 对有序表计算得分相关系数 $R$ 与 $M^2$ (2.6)，说明得分选择对结论的影响。
11. 在 $2\times2$ 表中手算 Fisher 精确检验的超几何概率、单双侧 P 值与 mid P 值。
12. 用部分表、条件优势比与边际优势比解释 Simpson 悖论，并说明同质关联的含义。

## 先修检查

你需要已经掌握第 1 章的二项与多项分布、样本比例的标准误、Wald／得分／似然比三种检验，以及 Wald 区间在边界处失效的原因。本章把这些工具从「一个比例」扩展到「两个比例」和「两张分类变量的交叉表」。

**三分钟补充。** 若 $Y\sim\operatorname{Bin}(n,\pi)$，则 $\hat\pi=y/n$ 的标准误是 $\sqrt{\hat\pi(1-\hat\pi)/n}$；两个独立样本的估计量方差可以相加。卡方分布 $\chi^2_\nu$ 的均值是 $\nu$、标准差是 $\sqrt{2\nu}$，右尾概率记作 $P(\chi^2_\nu>X^2)$。本章的「成功」仍只是被编码为 1 的那一类结果。

> **学习定位。** 本章对应原书 2.1–2.7 节，印刷页 25–56（PDF 物理页 40–71），带星号的 2.6 节也纳入。建议分四次学习：概率结构与三种度量 → 卡方检验与残差 → 有序趋势与精确检验 → 三维表与 Simpson 悖论。数据表全部按 PDF 印刷页转录；R 复算在 `code/chapter-02.R`。

---

## 2.1 列联表的概率结构

### 2.1.1 联合、边际与条件概率

把两个分类变量 $X$（行，$r$ 类）与 $Y$（列，$c$ 类）交叉分类，$rc$ 个单元格显示所有结果组合。单元格计数 $\{n_{ij}\}$ 构成的表叫**列联表**；$r$ 行 $c$ 列的表读作 $r\times c$ 表。

设 $\pi_{ij}=P(X=i,Y=j)$ 是单元格概率，$\sum_{ij}\pi_{ij}=1$。样本对应量是单元格比例 $\hat\pi_{ij}=n_{ij}/n$，其中 $n=\sum_{ij}n_{ij}$。行边际 $\pi_{i+}=\sum_j\pi_{ij}$、列边际 $\pi_{+j}=\sum_i\pi_{ij}$ 分别描述单个变量；给定 $X=i$ 时 $Y$ 的条件分布是 $\pi_{j|i}=\pi_{ij}/\pi_{i+}$。

**表 2.1（2016 GSS，性别与死后世界信仰）**：女性 1230 信、357 不信或未定（1587 人）；男性 859 信、413 不信或未定（1272 人）；合计 2089 与 770，$n=2859$。

$$(\hat\pi_{11},\hat\pi_{12},\hat\pi_{21},\hat\pi_{22})=(0.4302,0.1249,0.3005,0.1445).$$

列边际（信仰）为 $(2089/2859,770/2859)=(0.731,0.269)$；给定性别的条件分布，女性 $(0.775,0.225)$、男性 $(0.675,0.325)$。原书把这些数四舍五入写成 $(0.78,0.22)$ 与 $(0.68,0.32)$，并把 $(0.73,0.27)$ 作为边际分布。

**这里已经出现三个不同的概率对象。** 联合概率回答「同时属于这一行这一列的机会」；边际概率回答「只看一个变量时的分布」；条件概率回答「已知行变量取值后，列变量的分布」。三者由同一张表导出，但不是同一个量，也不能互相替换。

### 2.1.2 灵敏度、特异度与阳性预测值

诊断检验中，$X$ 是真实疾病状态（1=患病，2=未患病），$Y$ 是检验结果（1=阳性，2=阴性）。**灵敏度**是 $P(Y=1\mid X=1)$，**特异度**是 $P(Y=2\mid X=2)$。临床上拿到阳性结果后真正关心的是**阳性预测值** $P(X=1\mid Y=1)$——条件方向反了过来。

设患病率 $\gamma=P(X=1)$、灵敏度 $\pi_1$、假阳性率 $\pi_2=P(Y=1\mid X=2)$。由 Bayes 定理，

$$P(X=1\mid Y=1)=\frac{\pi_1\gamma}{\pi_1\gamma+\pi_2(1-\gamma)}.$$

乳腺 X 线摄影的典型值：灵敏度 0.86、特异度 0.88（即 $\pi_2=0.12$）、$\gamma=0.01$。代入得

$$PPV=\frac{0.86(0.01)}{0.86(0.01)+0.12(0.99)}=\frac{0.0086}{0.1274}=0.0675.$$

原书用 100 名女性的树状图说明：1 人患病且被检出；99 名未患病者中约 12 人假阳性；13 个阳性中只有 1 个真患病，$1/13=0.077$。正文写「只有 0.07」，树状图取整后写 $0.08$——这是**先取整再相除**与**用精确概率直接算**的差别，不是两种方法给出不同结论。**低患病率会把高灵敏度、高特异度的检验压成很低的阳性预测值**，这是 Bayes 公式的算术后果，不是检验「变差了」。

### 2.1.3 统计独立性

若两个反应变量的全部联合概率都等于边际概率之积，

$$\pi_{ij}=\pi_{i+}\pi_{+j}\quad\text{对所有 }i,j,$$

称 $X$ 与 $Y$ **统计独立**。当 $Y$ 是反应、$X$ 是解释变量时，独立性等价于「$Y$ 的条件分布在 $X$ 的每个水平上都相同」，此时也称为条件分布的**齐性**。表 2.1 中女性信教比例 0.775、男性 0.675，样本上不相同；2.4 节将给出检验。

### 2.1.4 二项抽样与多项抽样

若各行是不同的组、组样本量由设计固定（如随机化试验的两个治疗组），则行合计固定，$X$ 与 $Y$ 的联合分布没有意义，但给定 $X$ 的条件分布有意义；每一行是一个二项样本（二元 $Y$）或多项样本（多类 $Y$）。

若总样本量 $n$ 固定、个体被随机抽中再在两个分类变量上交叉分类（如 GSS 调查），则 $rc$ 个单元格计数服从多项分布。**这两种抽样模型对本章的检验统计量给出相同的零分布**（在固定边际下），但对「谁是反应变量」和「能否估计联合概率」有不同含义。原书在表 2.1 中把信仰当反应、性别当解释变量，因此可以按两个独立二项样本分析；这并不改变数据，只改变解释框架。

## 2.2 在 $2\times2$ 表中比较比例

### 2.2.1 比例差

记第 1、2 行的成功概率为 $\pi_1,\pi_2$，样本比例为 $\hat\pi_1,\hat\pi_2$。比例差 $\pi_1-\pi_2$ 落在 $[-1,1]$，等于 0 时对应独立性。两个独立二项样本下，估计标准误为

$$SE=\sqrt{\frac{\hat\pi_1(1-\hat\pi_1)}{n_1}+\frac{\hat\pi_2(1-\hat\pi_2)}{n_2}}.\tag{2.1}$$

大样本 $100(1-\alpha)\%$ Wald 区间是

$$(\hat\pi_1-\hat\pi_2)\pm z_{\alpha/2}SE.$$

检验 $H_0:\pi_1=\pi_2$ 的 z 统计量用**原假设下的合并标准误**，它的平方就是 2.4 节 Pearson 卡方的特例。**分母不同**正是 Wald 检验与得分检验在 2×2 表中的第一个分歧点。

小样本或比例接近 0/1 时，Wald 区间表现差。原书给出一个简单修正：在使用 Wald 公式前给每个单元格加 1.0（Agresti–Caffo 调整），并指出得分区间可由软件给出。

### 2.2.2 阿司匹林与心肌梗死

表 2.2（医师健康研究，五年随机双盲）：安慰剂组 189/11034 发生 MI，阿司匹林组 104/11037。

$$\hat\pi_1=0.0171,\quad \hat\pi_2=0.0094,\quad \hat\pi_1-\hat\pi_2=0.0077.$$

$$SE=\sqrt{\frac{0.0171(0.9829)}{11034}+\frac{0.0094(0.9906)}{11037}}=0.0015.$$

95% Wald 区间为 $0.0077\pm1.96(0.0015)$，即 $(0.005,0.011)$。区间全为正，故 $\pi_1>\pi_2$：服用阿司匹林对应 MI 风险降低。

**数量级要分开报告。** 绝对差只有 0.77 个百分点；是否「重要」取决于基线风险与临床后果，不能由 P 值或区间是否排除 0 直接读出。

### 2.2.3 相对危险度

两个概率之比

$$RR=\frac{\pi_1}{\pi_2}$$

称为**相对危险度**，取值非负，等于 1 对应独立性。表 2.2 的样本 $RR=0.0171/0.0094=1.82$：安慰剂组的 MI 比例高 82%。同样是这份数据，绝对差 0.0077 看起来微不足道，相对比 1.82 却提示公共卫生意义——**当两个比例都接近 0 时，只报告绝对差会造成误导**。

失败概率之比 $(1-\pi_1)/(1-\pi_2)$ 与成功概率之比一般不相等；报告 RR 必须说明分子分母各是什么事件。

### 2.2.4 用 R 比较两个比例

```r
placebo <- c(189, 11034); aspirin <- c(104, 11037)
prop.test(c(189, 104), c(11034, 11037), correct = FALSE)
```

本机 R 4.6.0 实跑得到 95% 区间 $(0.00469,0.01072)$。`prop.test` 的区间是得分型（与 Wald 略有差异），默认还会做连续性校正；复现教材数值必须写 `correct=FALSE`。原书还用了 `PropCIs` 包的 `diffscoreci` 与 `riskscoreci`；**本机未装 `PropCIs`**，本课用 `prop.test` 与手写公式替代，代码标「教学实现」。

```html
<div class="viz" id="viz-assoc" data-viz>
<div class="viz-head"><p class="viz-title">图 2.1　同一份 2×2 表，三种关联度量</p><p class="viz-sub">教学构造的交互图：拖动两组的成功概率，观察比例差、相对危险度与优势比如何随基线变化。默认值复现表 2.2（0.0171 与 0.0094）。原书没有这张图。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="a-p1">第 1 组成功率 π₁ <output id="a-p1-out"></output></label><input id="a-p1" type="range" min="0.0005" max="0.5" step="0.0001" value="0.0171"></div>
<div class="ctl"><label for="a-p2">第 2 组成功率 π₂ <output id="a-p2-out"></output></label><input id="a-p2" type="range" min="0.0005" max="0.5" step="0.0001" value="0.0094"></div>
</div><div id="a-plot"></div>
<div class="viz-readout" id="a-read" aria-live="polite"></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-assoc');
    if(!host||!window.CDAChart) return;
    function draw(){
      var p1=+document.getElementById('a-p1').value;
      var p2=+document.getElementById('a-p2').value;
      document.getElementById('a-p1-out').textContent=p1.toFixed(3);
      document.getElementById('a-p2-out').textContent=p2.toFixed(3);
      var C=window.CDAChart.Chart;
      var c=new C(document.getElementById('a-plot'),{height:260,xDomain:[0.4,2.6],yDomain:[0,Math.max(0.06,p1,p2)*1.25],xTickValues:[1,2],xFormat:function(v){return v===1?'第 1 组':'第 2 组'},yLabel:'成功概率',yFormat:function(v){return v.toFixed(3)}});
      c.setScales([1,2],[p1,p2]).axes();
      c.rect(0.68,0,0.64,p1,{color:'var(--series-1)'});
      c.rect(1.68,0,0.64,p2,{color:'var(--series-2)'});
      c.label(1,p1,(100*p1).toFixed(2)+'%',{anchor:'middle',dy:-7});
      c.label(2,p2,(100*p2).toFixed(2)+'%',{anchor:'middle',dy:-7});
      var rd=p1-p2, rr=p1/p2, or=p1*(1-p2)/(p2*(1-p1));
      document.getElementById('a-read').innerHTML='<p>比例差 <b>'+rd.toFixed(4)+'</b>；相对危险度 <b>'+rr.toFixed(3)+'</b>；优势比 <b>'+or.toFixed(3)+'</b>；log 优势比 <b>'+Math.log(or).toFixed(3)+'</b>。</p><p>把两组同时减半（例如 0.0171→0.00855、0.0094→0.0047）时，比例差也减半，相对危险度与优势比基本不变。度量的选择取决于「固定的是绝对差还是相对比」。</p>';
    }
    host.__redraw=draw;
    host.querySelectorAll('input').forEach(function(x){x.addEventListener('input',draw)});
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>
```

**观察任务。** 把两个滑块同时乘以 10 或除以 10：比例差随之缩放，相对危险度与优势比几乎不动。这不是巧合——RR 与 OR 是**比**，对共同的比例缩放不敏感；RD 是**差**，会跟着缩放。原书用 0.010 与 0.001 对 0.410 与 0.401 的例子，说的正是这一点。

## 2.3 优势比

### 2.3.1 优势与优势比

成功概率 $\pi$ 的**优势**是

$$\operatorname{odds}=\frac{\pi}{1-\pi},\qquad \pi=\frac{\operatorname{odds}}{1+\operatorname{odds}}.$$

$\pi=0.75$ 时 odds $=3.0$，即每 1 次失败对应 3 次成功。两行的优势之比

$$\theta=\frac{\operatorname{odds}_1}{\operatorname{odds}_2}=\frac{\pi_1/(1-\pi_1)}{\pi_2/(1-\pi_2)}$$

就是**优势比**。它取值非负，$\theta=1$ 对应独立性；$\theta=4$ 与 $\theta=1/4$ 表示同强度、反方向的关联。

**对称性。** 转置表（行变列）$\theta$ 不变；调换两行或两列，$\theta$ 变为倒数。由于行、列的排序通常任意，$\theta=4$ 还是 $0.25$ 只取决于标签怎么放。估计 $\theta$ 时**不必指定哪个变量是反应**——这也是它能用于病例对照研究的原因。

样本优势比等于交叉乘积比：

$$\hat\theta=\frac{\hat\pi_1/(1-\hat\pi_1)}{\hat\pi_2/(1-\hat\pi_2)}=\frac{n_{11}n_{22}}{n_{12}n_{21}}.\tag{2.2}$$

在四项多项分布或两行独立二项分布下，这是 $\theta$ 的极大似然估计。

### 2.3.2 阿司匹林数据的优势比

安慰剂组估计优势 $189/10845=0.0174$（每 100 个无 MI 对应 1.74 个 MI）；阿司匹林组 $104/10933=0.0095$。于是

$$\hat\theta=\frac{0.0174}{0.0095}=1.832=\frac{189\times10933}{10845\times104}.$$

安慰剂组的 MI 估计优势比阿司匹林组高 83%。注意不能读成「风险是 1.83 倍」——那是 RR 的读法；本例 RR 是 1.82，两者接近只是因为事件很稀少。

### 2.3.3 对数优势比的推断

$\hat\theta$ 的抽样分布右偏（$\hat\theta\ge0$，但可以远大于 $\theta$），所以推断在 $\log\theta$ 尺度上做。$\log\hat\theta$ 的近似标准误为

$$SE=\sqrt{\frac{1}{n_{11}}+\frac{1}{n_{12}}+\frac{1}{n_{21}}+\frac{1}{n_{22}}}.$$

$\log\theta$ 的 Wald 区间是 $\log\hat\theta\pm z_{\alpha/2}SE$，再取指数回到 $\theta$。表 2.2：

$$\log(1.832)=0.605,\quad SE=\sqrt{\tfrac1{189}+\tfrac1{10933}+\tfrac1{104}+\tfrac1{10845}}=0.123,$$

$$\log\theta\in(0.365,0.846)\ \Longrightarrow\ \theta\in(e^{0.365},e^{0.846})=(1.44,2.33).$$

区间不含 1，且端点与 $\hat\theta=1.83$ 不等距——右偏的直接体现。小样本或零单元格时 Wald 失效（$n_{ij}=0$ 时 $\log\hat\theta=\pm\infty$），得分区间仍可用；本机未装 `epitools`／`PropCIs`，本课不声称复现该区间。

### 2.3.4 优势比与相对危险度

由 (2.2) 与样本 RR，

$$OR=RR\times\frac{1-\hat\pi_2}{1-\hat\pi_1}.$$

当两个比例都接近 0 时，修正因子接近 1，OR 近似 RR。表 2.2 的 1.83 与 1.82 就是这种情形；如果比例在 0.2 以上，两者可以差很多，不能互相替代。原书脚注提醒：$\hat\pi_1,\hat\pi_2>0.20$ 时，$\sqrt{OR}$ 只是 RR 的粗略近似。

### 2.3.5 病例对照研究：Doll–Hill 数据

表 2.3：709 名肺癌病例中 688 人吸烟、21 人不吸；709 名对照中 650 人吸烟、59 人不吸。

$$\hat\theta=\frac{688\times59}{650\times21}=2.9738\approx3.0.$$

原书正文写 3.0（保留一位），复算精确值是 2.9738——这是四舍五入，不是数据不一致。

**为什么病例对照也能估 OR？** 研究固定了肺癌的边际分布（各 709），无法估计 $P(\text{肺癌}\mid\text{吸烟})$，因此算不出 RD 或 RR。但 OR 在「给定吸烟看肺癌」与「给定肺癌看吸烟」两个方向取同一个值，所以回顾性设计仍能估计它。若肺癌概率很小，OR 约等于 RR，可以粗略解释为「吸烟者肺癌的相对频数约 3 倍」。

**作者观点（2.3.6）。** 临床试验通过随机化平衡潜伏变量，观察性研究（病例对照、队列、横断面）不能；从观察性关联断言因果是不恰当的。这句话在本书后续模型章节会反复出现。

## 2.4 独立性的卡方检验

### 2.4.1 Pearson 统计量与卡方分布

原假设 $H_0:\pi_{ij}$ 等于某些固定值，期望频数 $\mu_{ij}=n\pi_{ij}$。Pearson 统计量

$$X^2=\sum_{i,j}\frac{(n_{ij}-\mu_{ij})^2}{\mu_{ij}}.\tag{2.3}$$

$H_0$ 下大样本近似 $\chi^2_{df}$；$\chi^2_\nu$ 的均值 $\nu$、标准差 $\sqrt{2\nu}$，右偏，随 $\nu$ 增大趋于钟形。经验条件：所有 $\mu_{ij}\ge5$ 时近似通常尚可；原书强调这是经验规则，不是定理。

### 2.4.2 似然比统计量

$$G^2=2\sum_{i,j}n_{ij}\log\frac{n_{ij}}{\hat\mu_{ij}}.\tag{2.4}$$

$X^2$ 是得分型统计量，$G^2$ 来自似然比；两者在 $H_0$ 且期望频数大时同分布、数值接近，但小样本行为不同。

### 2.4.3 独立性检验与自由度

独立性下 $\mu_{ij}=n\pi_{i+}\pi_{+j}$，用样本边际估计：

$$\hat\mu_{ij}=\frac{n_{i+}n_{+j}}{n}.$$

自由度推导：$H_a$ 下 $rc-1$ 个自由参数；$H_0$ 下 $(r-1)+(c-1)$ 个；两者之差

$$df=(rc-1)-[(r-1)+(c-1)]=(r-1)(c-1).$$

**自由度不是单元格数，也不是样本量。** 它数的是「从一般模型到原假设少估了几个参数」。

### 2.4.4 政党认同与性别

表 2.4：女性 495/272/590（民主党/共和党/独立），男性 330/265/498；合计 825/537/1088，$n=2450$。第一格期望

$$\hat\mu_{11}=\frac{1357\times825}{2450}=456.9.$$

复算得 $X^2=12.569$、$G^2=12.60$，$df=2$，P 值约 0.0019。$\chi^2_2$ 的均值是 2、标准差是 2，12.6 已在很远的右尾。两个统计量结论一致：政党认同与性别存在关联。

### 2.4.5 标准化残差

原始差 $n_{ij}-\hat\mu_{ij}$ 会随期望频数变大而变大，不能直接比较。标准化残差

$$r_{ij}=\frac{n_{ij}-\hat\mu_{ij}}{\sqrt{\hat\mu_{ij}(1-\hat\pi_{i+})(1-\hat\pi_{+j})}}.\tag{2.5}$$

$H_0$ 下大样本标准正态。绝对值超过约 2（单元格少）或约 3（单元格多）提示该格拟合不佳。

表 2.5：女性民主党 $3.27$、女性共和党 $-2.50$、女性独立 $-1.03$；男性符号相反。**同一列的两格残差必然等值反号**，因为观测与期望的行、列合计都相同：一格多了，另一格必然少同样的量。两党 2×2 表的优势比为 $(495\times265)/(272\times330)=1.46$：女性认同民主党的优势比男性高 46%。

```html
<div class="viz" id="viz-chi2" data-viz>
<div class="viz-head"><p class="viz-title">图 2.2　卡方分布：自由度决定「多大算大」</p><p class="viz-sub">教学构造的交互图：拖动自由度和统计量，观察右尾 P 值。默认 df=2、统计量 12.57 复现表 2.4 的 Pearson 检验。原书图 2.2 的重新绘制（只画分布，不复制原图）。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="c-df">自由度 df <output id="c-df-out"></output></label><input id="c-df" type="range" min="1" max="10" step="1" value="2"></div>
<div class="ctl"><label for="c-x">观测统计量 X² <output id="c-x-out"></output></label><input id="c-x" type="range" min="0" max="30" step="0.1" value="12.57"></div>
</div><div id="c-plot"></div>
<div class="viz-readout" id="c-read" aria-live="polite"></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-chi2');
    if(!host||!window.CDAChart) return;
    function pdf(x,df){
      if(x<=0) return 0;
      var k=df/2;
      return Math.exp((k-1)*Math.log(x)-x/2-k*Math.log(2)-window.CDA.lgamma(k));
    }
    function tail(x0,df){
      var hi=Math.max(x0+25,df+25),n=3000,h=(hi-x0)/n,s=0;
      for(var i=0;i<=n;i++){var x=x0+i*h,w=(i===0||i===n)?1:(i%2?4:2);s+=w*pdf(x,df)}
      return Math.min(1,s*h/3);
    }
    function draw(){
      var df=+document.getElementById('c-df').value;
      var x0=+document.getElementById('c-x').value;
      document.getElementById('c-df-out').textContent=df;
      document.getElementById('c-x-out').textContent=x0.toFixed(1);
      var xs=[],ys=[],hi=Math.max(20,df*3);
      for(var i=1;i<=240;i++){var x=hi*i/240;xs.push(x);ys.push(pdf(x,df))}
      var C=window.CDAChart.Chart;
      var c=new C(document.getElementById('c-plot'),{height:250,xDomain:[0,hi],yDomain:[0,Math.max.apply(null,ys)*1.12],xLabel:'统计量取值',yLabel:'密度',yFormat:function(v){return v.toFixed(2)}});
      c.setScales(xs,ys).axes();
      c.area(xs.map(function(x,i){return [x,ys[i]]}),{color:'var(--series-1)',opacity:0.12});
      c.line(xs.map(function(x,i){return [x,ys[i]]}),{color:'var(--series-1)'});
      c.vline(x0,{label:'观测值 '+x0.toFixed(1)});
      var p=tail(x0,df);
      document.getElementById('c-read').innerHTML='<p>df = '+df+'，均值 '+df+'，标准差 '+Math.sqrt(2*df).toFixed(2)+'；右尾 P 值 <b>'+p.toFixed(4)+'</b>。阴影用数值积分计算，不是查表。</p><p>把 df 从 1 调到 10、统计量固定在 12.57：P 值会从极小变大。同一个数字在不同自由度下不是同一件事。</p>';
    }
    host.__redraw=draw;
    host.querySelectorAll('input').forEach(function(x){x.addEventListener('input',draw)});
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>
```

**图 2.2 的观察任务。** 固定 $X^2=12.57$，把 $df$ 从 1 调到 10：P 值迅速变大。**「12.6 很大」只在特定自由度下成立**；卡方检验必须同时报告 $df$，否则数字没有意义。

### 2.4.6 卡方统计量的分解

若两个独立的卡方统计量自由度分别为 $df_1,df_2$，其和服从 $df_1+df_2$。表 2.4 的 $G^2=12.60$ 可分成：

- 前两列（民主 vs 共和）的 $2\times2$ 表：$G^2=11.536$，$df=1$，P<0.001；
- 合并前两列后与独立派比较：$G^2=1.065$，$df=1$，无证据。

$11.536+1.065=12.60$。**$G^2$ 可精确相加，$X^2$ 不能**——各分量的 Pearson 统计量不是整表 $X^2$ 的代数分解。这一区别在后续对数线性模型（第 7 章）中会反复用到。

### 2.4.7 卡方检验的局限

卡方检验只回答「有没有证据」，不回答「关联多强、在哪些格」；应配合标准化残差与优势比。它要求大样本：$X^2$ 收敛比 $G^2$ 快，至少一个期望频数小于 5 时就应改用小样本方法。统计量对行、列顺序不敏感，因此把有序变量当名义处理，会浪费次序信息（下一节）。

## 2.5 有序变量的独立性检验

### 2.5.1 线性趋势备择

给行、列类别赋有序得分 $u_i$、$v_j$。样本相关系数

$$R=\frac{\sum_{i,j}(u_i-\bar u)(v_j-\bar v)\hat\pi_{ij}}{\sqrt{\sum_i(u_i-\bar u)^2\hat\pi_{i+}}\sqrt{\sum_j(v_j-\bar v)^2\hat\pi_{+j}}}.$$

检验 $H_0$：独立性 对 $H_a:\rho\ne0$，统计量

$$M^2=(n-1)R^2\tag{2.6}$$

在大样本下近似 $\chi^2_1$；$M=\sqrt{n-1}R$ 近似标准正态，可用于单侧 $H_a:\rho>0$。$M^2$ 对行、列互换不变，也不区分反应与解释变量。

### 2.5.2 饮酒与婴儿畸形

表 2.6（$n=32574$）：五个饮酒档次（0、<1、1–2、3–5、≥6 杯/天），畸形数分别为 48、38、5、1、1，畸形率 0.28%、0.26%、0.63%、0.79%、2.63%。

取类别中点得分 $v=(0,0.5,1.5,4.0,7.0)$（最后一档 6+ 用 7 略任意），得 $R=0.0142$，

$$M^2=(32573)(0.0142)^2=6.57,\quad P=0.010;\qquad M=2.56,\quad P_{\text{单侧}}=0.005.$$

同一张表，$G^2=6.2$（$P=0.19$）与 $X^2=12.1$（$P=0.02$）给出混杂信号，而且都忽略有序性。$R=0.0142$ 看似很弱，但二元变量边际极不平衡时 $R$ 本来就不可能大；它在这里只用于汇总趋势信息，不适合描述关联强度。

### 2.5.3 有序检验的效能

$X^2$ 与 $G^2$ 的 $df=(r-1)(c-1)$，对应最一般的备择；$M^2$ 只用 1 个参数描述线性趋势。**当真实关联确实有单调趋势时，$df=1$ 的 $M^2$ 比 $df=(r-1)(c-1)$ 的卡方更容易落在右尾**，因此效能更高。代价是：若关联不是线性趋势（例如 U 形），$M^2$ 可能漏掉。

### 2.5.4 得分的选择

保持相对间距的线性变换不改变 $R$ 与 $M^2$：$(1,2,3,4,5)$、$(0,1,2,3,4)$、$(10,20,30,40,50)$ 给出相同结果。但**间距本身会改变结果**：表 2.6 用等距得分 $(1,2,3,4,5)$ 时 $M^2=1.83$（$P=0.18$），与中点得分的 6.57 相差很大。数据极不平衡时尤其敏感。稳妥做法：选两三种有依据的得分做敏感性分析，并说明选择理由；类别标签没有自然间距时，等距得分是常见折中。

### 2.5.5 $r\times2$、$2\times c$ 与名义—有序表

- $Y$ 二元、$X$ 有序（$r\times2$）：$M^2$ 检测成功比例的线性趋势，这个特例叫 **Cochran–Armitage 趋势检验**，与 3.2.1 的模型相连。
- $X$ 二元、$Y$ 有序（$2\times c$）：$M^2$ 检测两行得分均值之差。
- $X$ 名义（$r>2$）、$Y$ 有序：$M^2$ **不适用**，因为它把 $X$ 也当成有序；应使用第 6 章的有序反应模型，独立性检验的 $df=r-1$。

## 2.6 精确频率学派与贝叶斯推断（带星号）

### 2.6.1 Fisher 精确检验

$2\times2$ 表中独立性对应 $\theta=1$。固定行、列边际后，$n_{11}$ 决定其余三格；$H_0$ 下

$$P(n_{11}=k)=\frac{\binom{n_{1+}}{k}\binom{n_{2+}}{n_{+1}-k}}{\binom{n}{n_{+1}}},\tag{2.7}$$

超几何分布，不含未知参数。对 $H_a:\theta>1$，P 值是 $n_{11}$ 至少与观测一样大的右尾概率。

### 2.6.2 品茶实验

Fisher 的八杯茶：四杯先加奶、四杯先加茶，她挑出四杯先加奶的。表 2.7 是「四杯中对三杯」的一种可能结果。行、列边际都是 $(4,4)$。

$$P(3)=\frac{\binom43\binom41}{\binom84}=\frac{16}{70}=0.229,\qquad P(4)=\frac{1}{70}=0.014.$$

单侧 $P=P(3)+P(4)=0.243$。双侧按「概率不大于观测表」求和：$P(0)+P(1)+P(3)+P(4)=0.486$。边际相等时超几何分布对称，双侧恰好是单侧的两倍。

```html
<div class="viz" id="viz-exact" data-viz>
<div class="viz-head"><p class="viz-title">图 2.3　精确检验的零分布只取几个值</p><p class="viz-sub">教学构造的交互图：固定边际 (4,4)，拖动「猜对几杯」，观察超几何概率、单双侧 P 与 mid P。默认 3 杯复现表 2.7/2.8。原书表 2.8 的重新绘制。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="e-k">猜对（先加奶）的杯数 n₁₁ <output id="e-k-out"></output></label><input id="e-k" type="range" min="0" max="4" step="1" value="3"></div>
</div><div id="e-plot"></div>
<div class="viz-readout" id="e-read" aria-live="polite"></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-exact');
    if(!host||!window.CDAChart) return;
    function lchoose(n,k){return window.CDA.lgamma(n+1)-window.CDA.lgamma(k+1)-window.CDA.lgamma(n-k+1)}
    function hyp(k){return Math.exp(lchoose(4,k)+lchoose(4,4-k)-lchoose(8,4))}
    function draw(){
      var k0=+document.getElementById('e-k').value;
      document.getElementById('e-k-out').textContent=k0;
      var ks=[0,1,2,3,4],ps=ks.map(hyp),pk=ps[k0];
      var C=window.CDAChart.Chart;
      var c=new C(document.getElementById('e-plot'),{height:250,xDomain:[-0.6,4.6],yDomain:[0,0.62],xTickValues:ks,xLabel:'n₁₁（猜对先加奶的杯数）',yLabel:'H₀ 下的概率',xFormat:function(v){return v.toFixed(0)}});
      c.setScales(ks,ps).axes();
      ks.forEach(function(k){
        var col=k===k0?'var(--series-2)':(k>k0?'var(--series-1)':'var(--line-strong)');
        c.rect(k-0.32,0,0.64,ps[k],{color:col});
        c.label(k,ps[k],ps[k].toFixed(3),{anchor:'middle',dy:-7});
      });
      var p1=ps.slice(k0).reduce(function(a,b){return a+b},0);
      var p2=ps.filter(function(p){return p<=pk+1e-12}).reduce(function(a,b){return a+b},0);
      var pmid=p1-0.5*pk;
      document.getElementById('e-read').innerHTML='<p>P(n₁₁='+k0+') = <b>'+pk.toFixed(4)+'</b>；单侧 P = <b>'+p1.toFixed(4)+'</b>；双侧 P = <b>'+p2.toFixed(4)+'</b>；单侧 mid P = <b>'+pmid.toFixed(4)+'</b>。</p><p>n₁₁ 只能取 0–4 五个值，所以 P 值也只能取有限个值。普通精确检验因此偏保守；mid P 把观测点只计一半，减轻保守性，但不再保证逐点控制Ⅰ类错误率。</p>';
    }
    host.__redraw=draw;
    host.querySelectorAll('input').forEach(function(x){x.addEventListener('input',draw)});
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>
```

**观察任务。** 把 $n_{11}$ 从 3 调到 4：单侧 P 从 0.243 降到 0.014，双侧从 0.486 降到 0.029 附近——**同样的实验，只差一杯，结论完全不同**。小样本的「显著」与「不显著」可能只隔一个计数，这正是精确检验必须报告全部分布的原因。

### 2.6.3 mid P

mid P 的定义与第 1 章相同：观测点概率只算一半。品茶数据单侧 mid P $=0.229/2+0.014=0.129$，双侧 $0.257$。离散性使普通精确检验保守；mid P 减轻保守性，但可能超过名义水平。原书明确推荐 mid P 作为折中。

### 2.6.4 优势比的小样本区间

精确区间是所有「精确检验 P>0.05」的 $\theta_0$；离散性使它偏保守。用 mid P 检验反演得到更短、覆盖率更接近名义的区间。品茶数据的 mid P 95% 区间为 $(0.31,306.6)$。本课用 base R 手写反演（教学实现），得到 $(0.310,308.6)$，与书中软件结果的差异来自端点定义与数值精度，量级一致。

### 2.6.5–2.6.6 贝叶斯估计

两行独立二项、Beta 先验 $\pi_i\sim\operatorname{Beta}(\alpha_i,\beta_i)$ 下，后验独立地为

$$\pi_i\mid y_i\sim\operatorname{Beta}(y_i+\alpha_i,n_i-y_i+\beta_i).$$

由后验抽样可直接得到 RD、RR、OR 的后验分布与等尾区间。原书提醒：**HPD 区间对 OR、RR 这类非线性变换不合适**——$\theta$ 的 HPD 区间取倒数不等于 $1/\theta$ 的 HPD 区间，调换组标签会得到不一致的区间；应使用等尾后验区间。

小样本临床试验：试验组 11/11 成功，对照组 0/1。Jeffreys 先验下后验为 Beta(11.5,0.5) 与 Beta(0.5,1.5)，OR 的 95% 等尾区间为 $(3.3,1{,}361{,}274)$；均匀先验下为 $(1.7,4677)$；$P(\pi_1\le\pi_2)=0.006$（均匀先验 0.011）。本课模拟 $10^6$ 次得到 $(3.26,1.38\times10^6)$ 与 $P=0.0059$——**区间宽到没有实用上界**，这本身就是小样本的诚实结论。

## 2.7 三维表中的关联

### 2.7.1 部分表

引入控制变量 $Z$ 后，三维表在每个 $Z=k$ 上给出一个 $X\times Y$ 的**部分表**。部分表中的关联叫**条件关联**；把部分表合并得到的 $X\times Y$ 边际表给出**边际关联**。两者方向可以不同。

### 2.7.2 死刑判决与种族

表 2.9（佛罗里达 674 名被告）：$Y$=死刑判决，$X$=被告种族，$Z$=受害者种族。

| 受害者 | 被告 | 死刑 | 非死刑 | 比例 |
|---|---|---|---|---|
| 白人 | 白人 | 53 | 414 | 11.3% |
| 白人 | 黑人 | 11 | 37 | 22.9% |
| 黑人 | 白人 | 0 | 16 | 0.0% |
| 黑人 | 黑人 | 4 | 139 | 2.8% |

条件上，黑人被告的死刑比例在每个受害者种族内都更高（+11.6、+2.8 个百分点）。边际上，白人被告 53/483=11.0%，黑人被告 15/191=7.9%——方向反了。

条件优势比：受害者白人时 $(53\times37)/(414\times11)=0.43$；受害者黑人时 $(0\times139)/(16\times4)=0$。边际优势比 $(53\times176)/(430\times15)=1.45$。**每一个条件 OR 都小于 1，边际 OR 却大于 1。**

### 2.7.3 Simpson 悖论

边际关联方向与条件关联方向相反，称为 **Simpson 悖论**。机制有两部分：

1. 控制变量与分组变量强关联：被告种族与受害者种族的边际 OR 高达 87.0——白人被告绝大多数杀害白人，黑人被告多数杀害黑人。
2. 控制变量与反应强关联：杀害白人更可能判死刑（不论被告种族）。

于是白人被告的案子大量落在「高死刑率」的白人受害者格，边际汇总把这一构成效应算到了「白人被告」头上。

```html
<div class="viz" id="viz-simpson" data-viz>
<div class="viz-head"><p class="viz-title">图 2.4　构成效应如何反转边际关联</p><p class="viz-sub">教学构造的交互图：固定各格的条件死刑率（表 2.9 的观测值），只拖动两组被告的受害者种族构成，观察条件 OR 不变而边际 OR 翻转。原书图 2.5 的重新绘制（用可调构成代替圆面积）。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="s-w">白人被告的受害者是白人的比例 <output id="s-w-out"></output></label><input id="s-w" type="range" min="0.02" max="0.98" step="0.001" value="0.967"></div>
<div class="ctl"><label for="s-b">黑人被告的受害者是白人的比例 <output id="s-b-out"></output></label><input id="s-b" type="range" min="0.02" max="0.98" step="0.001" value="0.251"></div>
</div><div id="s-plot"></div>
<div class="viz-readout" id="s-read" aria-live="polite"></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-simpson');
    if(!host||!window.CDAChart) return;
    function draw(){
      var w=+document.getElementById('s-w').value, b=+document.getElementById('s-b').value;
      document.getElementById('s-w-out').textContent=(100*w).toFixed(1)+'%';
      document.getElementById('s-b-out').textContent=(100*b).toFixed(1)+'%';
      var pWW=0.113,pBW=0.229,pWB=0.0,pBB=0.028;
      var mW=w*pWW+(1-w)*pWB, mB=b*pBW+(1-b)*pBB;
      var N=1000;
      var DW=N*mW, DB=N*mB;
      var orMarg=(DW/(N-DW))/(DB/(N-DB));
      var C=window.CDAChart.Chart;
      var c=new C(document.getElementById('s-plot'),{height:280,xDomain:[0.4,2.4],yDomain:[0,0.30],xTickValues:[1,2],xFormat:function(v){return v===1?'白人被告':'黑人被告'},yLabel:'死刑比例'});
      c.setScales([1,2],[0,0.3]).axes();
      c.line([[1,pWW],[2,pBW]],{color:'var(--series-1)'});
      c.line([[1,pWB],[2,pBB]],{color:'var(--series-3)'});
      c.line([[1,mW],[2,mB]],{color:'var(--series-2)',dash:'5 4',width:2.5});
      c.dots([[1,pWW],[2,pBW]],{color:'var(--series-1)',r:4});
      c.dots([[1,pWB],[2,pBB]],{color:'var(--series-3)',r:4});
      c.dots([[1,mW],[2,mB]],{color:'var(--series-2)',r:5});
      c.vline(1,{color:'var(--line-strong)',dash:'2 3'});
      c.vline(2,{color:'var(--line-strong)',dash:'2 3'});
      c.label(1.03,0.285,'白人受害者',{color:'var(--series-1)'});
      c.label(1.03,0.265,'黑人受害者',{color:'var(--series-3)'});
      c.label(1.03,0.245,'边际',{color:'var(--series-2)'});
      var condW=(pWW/(1-pWW))/(pBW/(1-pBW));
      var condB=pWB===0?0:(pWB/(1-pWB))/(pBB/(1-pBB));
      document.getElementById('s-read').innerHTML='<p>条件 OR（白人受害者）= <b>'+condW.toFixed(2)+'</b>；条件 OR（黑人受害者）= <b>'+condB.toFixed(2)+'</b>；边际 OR = <b>'+orMarg.toFixed(2)+'</b>。</p><p>当前边际比例：白人被告 <b>'+(100*mW).toFixed(1)+'%</b>，黑人被告 <b>'+(100*mB).toFixed(1)+'%</b>。两条实线几乎不动（条件关联不变），虚线随构成变化；当两个构成接近时，边际差异消失，Simpson 悖论也随之消失。</p>';
    }
    host.__redraw=draw;
    host.querySelectorAll('input').forEach(function(x){x.addEventListener('input',draw)});
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>
```

**观察任务。** 先把两个滑块都调到约 50%：边际 OR 接近 1，条件 OR 仍是 0.43。再把白人被告的受害者白人比例调到 0.97、黑人被告调到 0.10：条件 OR 不变，边际 OR 升到 1 以上。**不是数据变了，是权重变了。**

### 2.7.4 条件与边际优势比

记 $\theta_{XY(k)}$ 为第 $k$ 层部分表的优势比。条件独立是 $\theta_{XY(k)}=1$ 对所有 $k$ 成立；它**不蕴含**边际独立——所有条件 OR 等于 1 时，边际 OR 仍可远离 1（习题 2.28）。

### 2.7.5 同质关联

若 $\theta_{XY(1)}=\theta_{XY(2)}=\cdots$，称 $X$ 与 $Y$ 有**同质关联**。条件独立是每个条件 OR 都等于 1 的特例。吸烟—肺癌—年龄的例子：OR 1.2、4.8、12.2 表示关联随年龄增强，非同质；若 Z 是性别且两层都是 4.0，则同质。第 4、7 章的模型将以「同质关联」为可检验的结构假设。

## 完整案例：把阿司匹林数据写成一份可审阅的分析

**数据与设计。** 医师健康研究，五年随机双盲，11034 名安慰剂、11037 名阿司匹林，结局为是否发生 MI。

**主结果。** $\hat\pi_1=1.71\%$、$\hat\pi_2=0.94\%$。RD $=0.77$ 个百分点，95% CI $(0.47,1.07)$ 个百分点；RR $=1.82$，95% CI $(1.43,2.30)$；OR $=1.83$，95% CI $(1.44,2.33)$。三个度量都排除「无差异」，但回答的问题不同：RD 描述绝对负担，RR 描述相对风险，OR 是 logistic 模型的自然参数。

**不能写的结论。** 「阿司匹林把心脏病风险降低了 45%」——45% 来自 $1-1/1.82$，是把 RR 转成相对降幅；这个数本身没错，但必须说明基线风险，否则读者无法判断绝对收益。也不能写「OR=1.83，所以风险是 1.83 倍」——OR 是优势之比。

**设计边界。** 随机双盲支持因果解释；但这是 1980 年代男性医师人群，外推到其他人群需要额外论证。P 值不描述效应量级，区间宽度才描述不确定性。

## R 复算（R 4.6.0 实跑）

```text
pi1 = 0.0171, pi2 = 0.0094, 差 = 0.0077, SE = 0.0015
95% Wald 区间 = (0.00469, 0.01072)
相对危险度 = 1.8178
优势比 = 1.83205；log OR = 0.60544；SE(log OR) = 0.12284
OR 的 95% Wald 区间 = (1.4400, 2.3308)

X2 = 12.569, df = 2, p = 0.00186
G2 = 12.6009, p = 0.00184
标准化残差：3.27237 / -2.49856 / -1.03220（女性），男性符号相反
G2 分解：11.5357 + 1.0652 = 12.6009

表 2.6：X2 = 12.0821, df = 4, p = 0.0168；G2 = 6.2020, p = 0.1846
中点得分 R = 0.01420, M2 = 6.56993；等距得分 M2 = 1.82776
Fisher 单侧 P = 0.2429；mid P = 0.1286
mid P 区间（教学实现）= (0.310, 308.6)
死刑：条件 OR = 0.4306 / 0，边际 OR = 1.4462，被告×受害者 OR = 87.0
贝叶斯：OR 95% 区间 (3.263, 1,376,313)，P(pi1<pi2) = 0.0059
```

完整脚本与全部输出见 [R 附件](code/chapter-02.R)。脚本只依赖 base R；`PropCIs`、`epitools`、`exact2x2` 均未安装，凡涉及这些包的区间都标为本课的手写实现。

## 练习：先写自己的解释，再展开答案

<div class="exercise"><div class="ex-num">练习 2.1　三种概率</div><p>表 2.1 中 $n_{11}=1230$、$n=2859$、女性 1587 人。分别写出联合概率、边际概率与「给定女性时信仰」的条件概率，并说明三者分母各是什么。</p><details><summary>展开答案</summary><div><p>联合：$1230/2859=0.430$；边际（信仰）：$2089/2859=0.731$；条件：$1230/1587=0.775$。分母分别是总样本、列合计、行合计。三者不能互换。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 2.2　PPV 为什么低</div><p>灵敏度 0.86、特异度 0.88、患病率 0.01。用 Bayes 公式算 PPV。若患病率升到 0.10，PPV 变成多少？解释变化。</p><details><summary>展开答案</summary><div><p>患病率 0.01 时 PPV $=0.0086/(0.0086+0.1188)=0.0675$；0.10 时 $=0.086/(0.086+0.108)=0.443$。假阳性的绝对数量随非患病者人数增加而膨胀，所以低患病率把 PPV 压低。灵敏度、特异度本身没有变。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 2.3　三个度量的尺度</div><p>第 1 组 0.010、第 2 组 0.001；另一组 0.410 与 0.401。分别算 RD、RR、OR，并说明哪一组「差异更大」取决于什么。</p><details><summary>展开答案</summary><div><p>第一组 RD=0.009、RR=10、OR≈10.09；第二组 RD=0.009、RR=1.022、OR≈1.037。绝对差相同，但第一组的相对风险高 10 倍。说「差异更大」必须先说明用绝对尺度还是相对尺度。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 2.4　交叉乘积比</div><p>表 2.2 的四个计数是 189、10845、104、10933。写出交叉乘积比，算 OR；若把阿司匹林放第一行，OR 是多少？</p><details><summary>展开答案</summary><div><p>$(189\times10933)/(10845\times104)=1.832$。交换两行后 OR 变为倒数 $0.546$；关联强度不变，方向标签变。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 2.5　对数尺度</div><p>为什么优势比的区间要在 $\log$ 尺度上构造？$OR=1.83$ 的 95% 区间 $(1.44,2.33)$ 为什么两端到 1.83 的距离不等？</p><details><summary>展开答案</summary><div><p>$\hat\theta$ 右偏且下界为 0，$\log\hat\theta$ 更接近正态，对称的 Wald 区间在指数变换后自然不对称。$(1.44,2.33)$ 相对 1.83 的对数距离相等：$\log(1.83/1.44)=0.24$，$\log(2.33/1.83)=0.24$。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 2.6　病例对照</div><p>Doll–Hill 数据为什么不能估计 RD 与 RR？OR 为什么可以？若肺癌在吸烟者中的概率约 0.001，OR=3.0 如何解释为 RR？</p><details><summary>展开答案</summary><div><p>研究固定了病例与对照各 709 人，$P(\text{肺癌}\mid\text{吸烟})$ 的边际被设计固定，无法估计人群中的绝对风险，所以 RD、RR 不可识别。OR 对两个方向对称，条件在同样的边际上估计。稀有事件下 $(1-\pi_2)/(1-\pi_1)\approx1$，故 RR≈OR=3.0。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 2.7　期望频数与自由度</div><p>表 2.4 第一格期望 456.9 是怎么算的？整表 $df=2$ 是怎么来的？若把独立派拆成两个子类，$df$ 变成多少？</p><details><summary>展开答案</summary><div><p>$1357\times825/2450=456.9$。$df=(2-1)(3-1)=2$。把独立派拆成两类后列数为 4，$df=(2-1)(4-1)=3$；每增加一个列类别，多 1 个自由度。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 2.8　标准化残差</div><p>表 2.5 中女性民主党残差 3.27、女性共和党 −2.50。为什么同一列男性残差正好相反？这对解释「哪些格驱动了关联」有什么帮助？</p><details><summary>展开答案</summary><div><p>观测与期望的行、列合计相同，故 $n_{1j}-\hat\mu_{1j}=-(n_{2j}-\hat\mu_{2j})$；标准化分母相同，残差等值反号。正值格表示该组合比独立性预测得更多；3.27 与 −2.50 / 2.50 指出关联主要来自民主/共和两党的性别构成，而非独立派。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 2.9　精确检验</div><p>品茶实验 $n_{11}=3$。写出 $P(3)$ 与 $P(4)$，求单侧、双侧 P 与单侧 mid P。为什么普通精确检验偏保守？</p><details><summary>展开答案</summary><div><p>$P(3)=16/70=0.229$，$P(4)=1/70=0.014$；单侧 0.243；双侧 0.486；mid P $=0.229/2+0.014=0.129$。$n_{11}$ 只取 5 个值，拒绝域只能由整数值构成，实际Ⅰ类错误率跳变，通常低于名义水平。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 2.10　Simpson 悖论</div><p>表 2.9 中白人被告的边际死刑率 11.0%、黑人 7.9%，但每个受害者种族内黑人被告都更高。用条件 OR 与边际 OR 说明机制，并写出至少两个不能从这张表得出的因果结论。</p><details><summary>展开答案</summary><div><p>条件 OR：白人受害者 0.43、黑人受害者 0；边际 OR 1.45。机制是受害者种族与被告种族强关联（OR 87），且杀白人更易判死刑，构成效应压过条件效应。不能得出：被告种族导致死刑（观察性资料、可能有未控制混杂）；死刑制度整体歧视某一 group（方向依受害者种族而变）。</p></div></details></div>

## 英汉术语

| 中文 | English | 本章含义 |
|---|---|---|
| 列联表 | contingency table | 两个分类变量交叉分类的计数表 |
| 联合／边际／条件概率 | joint / marginal / conditional probability | 单元格／行或列合计／给定行后的分布 |
| 统计独立性 | statistical independence | 所有格 $\pi_{ij}=\pi_{i+}\pi_{+j}$ |
| 条件分布齐性 | homogeneity of conditional distributions | 各行条件分布相同 |
| 二项／多项抽样 | binomial / multinomial sampling | 行合计固定／总样本量固定 |
| 比例差 | difference of proportions | $\pi_1-\pi_2$，绝对尺度 |
| 相对危险度 | relative risk | $\pi_1/\pi_2$，比尺度 |
| 优势 | odds | $\pi/(1-\pi)$ |
| 优势比 | odds ratio | 两个优势之比，交叉乘积比 |
| 对数优势比 | log odds ratio | 推断用的对称尺度 |
| 病例对照研究 | case-control study | 按结局抽样的回顾性设计 |
| 队列研究 | cohort study | 按暴露分组随访 |
| 横断面研究 | cross-sectional study | 同时测量分组与结局 |
| 期望频数 | expected frequency | $H_0$ 下的 $\mu_{ij}$ |
| Pearson 卡方 | Pearson chi-squared | 得分型统计量 $X^2$ |
| 似然比卡方 | likelihood-ratio chi-squared | $G^2=2\sum n\log(n/\hat\mu)$ |
| 自由度 | degrees of freedom | 参数个数之差 |
| 标准化残差 | standardized residual | 单元格偏离除以原假设标准误 |
| 卡方分解 | partitioning chi-squared | 把 $G^2$ 拆成独立分量 |
| 线性趋势 | linear trend | 有序得分的相关结构 |
| 得分 | score | 赋给有序类别的数值 |
| Cochran–Armitage 趋势检验 | Cochran–Armitage trend test | $r\times2$ 表的趋势检验 |
| 超几何分布 | hypergeometric distribution | 固定边际下 $n_{11}$ 的精确零分布 |
| Fisher 精确检验 | Fisher's exact test | 基于超几何分布的检验 |
| 保守性 | conservatism | 实际错误率低于名义水平 |
| mid P 值 | mid P-value | 观测点概率计一半 |
| 后验区间 | posterior interval | 贝叶斯参数区间 |
| HPD 区间 | highest posterior density interval | 最短后验区间，非线性变换不适用 |
| 部分表 | partial table | 固定 $Z$ 后的 $X\times Y$ 表 |
| 条件／边际优势比 | conditional / marginal odds ratio | 分层内／合并后的 OR |
| Simpson 悖论 | Simpson's paradox | 边际与条件方向相反 |
| 同质关联 | homogeneous association | 各层条件 OR 相同 |

## 易错点

1. **把条件概率当联合概率。**「女性中信教的比例」与「女性且信教的比例」分母不同；前者是 $1230/1587$，后者是 $1230/2859$。
2. **把 RR 与 OR 混读。** OR=1.83 不是「风险高 83%」；事件稀少时两者接近，比例大时差别很大。
3. **说「OR 是风险的比」。** OR 是优势之比；只有在稀有事件或特定设计下才近似 RR。
4. **在边界比例上用 Wald。** $\hat\pi=0$ 或 1 时标准误为 0，区间退化；应改用得分或精确方法。
5. **忘了 RR 的分子分母方向。** 交换两组会得到倒数；报告必须写明「谁相对谁」。
6. **把卡方检验当关联强度的度量。** $X^2$ 随 $n$ 增大，只回答证据强弱；强度要看 OR、RD 等。
7. **忘记报告自由度。** 同一个 $X^2$ 在不同 $df$ 下 P 值不同。
8. **在期望频数小于 5 时硬用卡方。** 应改用精确检验或合并类别，并说明选择。
9. **把标准化残差当成独立检验。** 多个残差同时看会多重比较；它用于描述模式，不是逐格正式检验。
10. **用等距得分处理所有有序变量。** 间距选择会改变 $M^2$；极不平衡数据尤其敏感，应做敏感性分析。
11. **把双侧 Fisher P 当成两倍单侧。** 只有边际相等且分布对称时才成立；一般按「概率不大于观测表」求和。
12. **把 mid P 当严格控制。** mid P 减轻保守性，但可能超过名义Ⅰ类错误率。
13. **认为条件独立蕴含边际独立。** Simpson 悖论正是反例；反之边际独立也不蕴含条件独立。
14. **从观察性关联直接写因果。** 病例对照与横断面研究不能替代随机化；「控制变量」也不能消除未测量混杂。

## 原书问题记录

1. **表 2.1 的百分比取整**：正文把女性条件比例 $1230/1587=0.7750$ 写成 0.78、男性 $859/1272=0.6753$ 写成 0.68；四舍五入正确，但用这些取整值反算会得到略有差异的 OR（1.65 附近）。
2. **PPV 的两种算法**：正文用精确概率得 0.0675 并写「0.07」；图 2.1 用取整计数 $1/13=0.077$ 写「0.08」。这是取整路径不同，不是矛盾。
3. **Doll–Hill OR**：正文写 3.0，精确复算为 2.9738；属一位小数取整。
4. **表 2.4 的 $X^2$**：正文写 12.57，R 输出 12.569；四舍五入一致。
5. **表 2.6 的 $X^2$ 与 $G^2$**：正文写 $X^2=12.1$、$G^2=6.2$；复算 12.0821 与 6.2020，取整一致。正文说「$G^2$ 的 P=0.19」复算 0.1846，一致。
6. **$M^2$ 的取整**：正文 $(32573)(0.0142)^2=6.57$；用未取整的 $R=0.014201$ 得 6.5699，一致。
7. **Fisher 品茶概率**：正文 $P(3)=16/70=0.229$、$P(4)=1/70=0.014$；复算 0.2286 与 0.0143，取整一致。
8. **mid P 双侧**：正文未给数值；复算单侧 0.1286、双侧 0.2571，与 `epitools` 的 0.12857/0.25714 一致。
9. **mid P 区间端点**：书中 `or.midp` 给 (0.310, 306.6)；本课手写反演得 (0.310, 308.6)。上界对端点定义与数值精度敏感，报告时应写明方法。
10. **小样本贝叶斯区间**：书中 (3.3, 1,361,274)；本课 $10^6$ 次模拟得 (3.263, 1,376,313)，模拟误差量级符合。
11. **译本页码**：译本页头「原书第 40–79 页」是 PDF 物理页；本章印刷页为 25–56（正文），2.6 节带星号。
12. **R 包缺失**：书中使用 `PropCIs`、`epitools`、`vcd`、`vcdExtra`；本机均未安装。凡依赖这些包的精确区间、得分区间与马赛克图，本课用 base R 手写或明确写「未执行」，不伪造输出。
13. **图 2.5 的圆面积**：原图用圆面积表示各格例数；本课的图 2.4 以「受害者种族构成」为滑块，保留机制但改变了交互方式，已标「重新绘制」。
14. **2.6 节的星号**：原书把 2.6 节标为可选（星号），但它是后续精确方法与贝叶斯章节的基础，本课完整纳入。

## 复习验收

- [ ] 能由单元格计数写出联合、边际、条件概率，并说明三者分母。
- [ ] 能默写灵敏度、特异度与 PPV 的定义，并用 Bayes 公式算 PPV。
- [ ] 能解释为什么低患病率会压低 PPV。
- [ ] 能判断一张表是二项抽样还是多项抽样。
- [ ] 能写出比例差的标准误 (2.1) 并构造 Wald 区间。
- [ ] 能计算并解释 RD、RR、OR，说明三者尺度不同。
- [ ] 能由交叉乘积比算 OR，并说明换行/换列取倒数、转置不变。
- [ ] 能写出 $\log\hat\theta$ 的标准误并构造 OR 的区间。
- [ ] 能说明小样本与零单元格时 Wald 为何失效。
- [ ] 能写出 OR 与 RR 的关系式并解释稀有事件近似。
- [ ] 能解释病例对照研究为什么只能估计 OR。
- [ ] 能写出 $X^2$、$G^2$、$\hat\mu_{ij}$ 与 $df$ 的公式。
- [ ] 能计算标准化残差并解释同列反号现象。
- [ ] 能说明 $G^2$ 可分解而 $X^2$ 不可精确分解。
- [ ] 能列出卡方检验的三条主要局限。
- [ ] 能写出 $R$ 与 $M^2$，并说明得分选择的影响。
- [ ] 能解释有序检验为何在趋势备择下效能更高。
- [ ] 能手算品茶实验的超几何概率与单双侧 P。
- [ ] 能解释 Fisher 精确检验为何保守、mid P 如何折中。
- [ ] 能用后验 Beta 分布构造 OR 的等尾区间，并说明 HPD 的缺陷。
- [ ] 能用部分表、条件 OR、边际 OR 解释 Simpson 悖论。
- [ ] 能说明条件独立与边际独立互不蕴含。
- [ ] 能定义同质关联并给出一个数值例子。

**独立验收任务。** 不看正文，为表 2.2 写一份不超过 250 字的报告：给出 RD、RR、OR 及至少一个区间，说明三者的解释差异，并指出不能从这份数据得出的结论。如果只能背出数字而说不出度量的尺度差别，应回到 2.2–2.3 节重读。

**下一章：第 3 章《广义线性模型》。** 把本章的 2×2 比较放进 GLM 框架：logistic 回归、对数线性模型与 Poisson 计数模型共享同一个「链接函数 + 方差函数」结构。可在[全书路线](00-plan.html)查看位置。

<p class="source-line">阅读对照：<a href="../../books/An%20Introduction%20to%20Categorical%20Data%20Analysis/中文译本/chapter09.html">第 2 章中英对照</a> · <a href="../../books/An%20Introduction%20to%20Categorical%20Data%20Analysis/An%20Introduction%20to%20Categorical%20Data%20Analysis,%20Third%20Edition.pdf#page=40">原书 PDF，第 2 章</a>。公式 (2.1)–(2.7) 沿用原书编号；图 2.1–2.4 为教学重绘或教学构造。数据表按 PDF 印刷页 25–56 转录，R 输出为本机 R 4.6.0 实跑。</p>
