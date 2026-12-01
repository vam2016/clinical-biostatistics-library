# 第 6 章　多分类 logit 模型

## 学习目标

读完这一讲，你应该能够：

1. 写出名义反应的基线类别 logit 模型，说明为什么有 $c-1$ 个方程、每个方程各有自己的截距与斜率，以及换基线不改变同一类别对的 ML 估计。
2. 从基线类别 logit 的拟合结果还原任意两个类别之间的对数优势，并正确解释「条件优势」的含义。
3. 把基线类别 logit 参数换算成 $c$ 个反应概率，验证它们非负且和为 1；会用参数方程而不是只靠软件输出算概率。
4. 对分组多项数据用残差偏差做整体拟合优度检验，正确计算自由度；知道连续解释变量或稀疏列联表下这个检验失效。
5. 写出比例优势形式的累积 logit 模型，把 $\beta$ 解释为累积优势比，说明「比例优势」到底比例的是什么。
6. 区分累积 logit、相邻类别 logit 与序贯 logit：它们各自用哪些类别构造 logit，优势比是全局、局部还是条件优势比。
7. 用潜在变量线性模型推出累积链接模型，解释切点、链接函数与效应符号的关系；说明为什么累积 logit 对反应类别的合并具有不变性。
8. 用非比例优势模型检验比例优势假设，读懂偏差差与自由度；能识别分离导致的无穷估计。
9. 用两端类别概率、平均边际效应与 $P(Y_2^*>Y_1^*)$ 三种方式解释有序模型的效应，而不只会说「OR 是多少」。
10. 比较累积 logit 与基线类别 logit 的参数个数、检验效能与解释方式，判断什么时候有序模型更合适。
11. 读懂累积 probit 的系数（潜在变量标准差尺度），并由潜在变量模型近似 $R^2$。
12. 对一个真实多分类数据集完成「定模型—拟合—检验—解释—写报告」的全过程，并如实报告拟合不足、参数过多或数据不支持的部分。

## 先修检查

你需要已经掌握：

- 第 2 章的优势、优势比、条件优势比与三维列联表；
- 第 3 章的 GLM 三成分、二项随机成分、logit 链接、偏差、Wald／似然比／得分检验；
- 第 4 章的 logistic 回归解释、指示变量、交互与边际效应；
- 第 5 章的模型比较、残差偏差、分离与无穷估计、probit 与线性概率模型。

**五分钟补充。** 本章反复用到四件事：

1. **多项分布。** 若 $n$ 次独立观测落在 $c$ 个类别中，计数 $(n_1,\ldots,n_c)$ 服从多项分布，参数是 $(\pi_1,\ldots,\pi_c)$，且 $\sum_j\pi_j=1$。二项分布是 $c=2$ 的特例。本章所有模型都假定：在解释变量的每个取值组合下，计数服从多项分布。
2. **logit 仍然是「优势的对数」。** 二元时 $\operatorname{logit}(\pi)=\log[\pi/(1-\pi)]$。多分类时，只要选定两个类别 $a,b$，$\log(\pi_a/\pi_b)$ 就是在「结果只可能是 $a$ 或 $b$」这一条件下的对数优势。基线类别 logit 只是把 $b$ 固定成同一个基线。
3. **偏差差仍是似然比检验。** 若模型 $M_0\subset M_1$，则 $G^2=D_0-D_1$，自由度是参数个数之差。多分类模型的偏差由所有类别、所有观测的观测计数与拟合计数共同构成，不只是某一列。
4. **「有序」不是「数值」。** 有序类别的数字 $1,2,\dots,c$ 只表示次序，不表示距离。累积 logit 用「$\le j$」利用次序；相邻类别 logit 用「$j$ 对 $j+1$」利用次序；基线类别 logit 完全不用次序。把有序类别当成等距数值去算均值，是另一类更强的假设。

> **学习定位。** 本章对应原书第 6 章，**印刷页 159–192**（PDF 物理页 174–207，偏移 15）。译稿页眉把「原书第 174–207 页」写成了物理页，实为印刷页 159–192；本讲引用页码一律用印刷页。数据表按 PDF 转录；R 复算在 `code/chapter-06.R`，全部实跑。`VGAM 1.1.14` 是本次从 CRAN 安装的；`MASS`、`nnet` 为 R 自带推荐包。原书网站的数据文件多已失效，凡不能复算的地方都明确标注。

---

## 6.1 名义反应：基线类别 logit

### 6.1.1 模型：把每个类别与基线配对

设反应 $Y$ 有 $c$ 个类别，解释变量为 $x_1,\ldots,x_p$。基线类别 logit 模型把每个类别 $j$ 与同一个基线类别 $c$ 配对：

$$
\log\left(\frac{\pi_j}{\pi_c}\right)
=\alpha_j+\beta_{j1}x_1+\cdots+\beta_{jp}x_p,
\qquad j=1,\ldots,c-1.
\tag{6.1}
$$

只有一个解释变量 $x$ 时，就是

$$
\log\left(\frac{\pi_j}{\pi_c}\right)=\alpha_j+\beta_jx,
\qquad j=1,\ldots,c-1.
\tag{6.1'}
$$

这里有三个容易忽略的要点。

**第一，方程有 $c-1$ 个，不是 $c$ 个。** 第 $c$ 个类别是基线，它的参数恒为 $0$：$\alpha_c=\beta_{c1}=\cdots=\beta_{cp}=0$。如果把第 $c$ 个方程也写出来，左边是 $\log(\pi_c/\pi_c)=0$，没有新信息。

**第二，每个方程有自己的参数。** $\beta_{1k}$ 是 $x_k$ 对「类别 1 对基线」的优势的效应，$\beta_{2k}$ 是 $x_k$ 对「类别 2 对基线」的效应；两者一般不相等，也不能直接相减来解释某个总体效应。

**第三，任意两类之间的 logit 由两个基线方程相减得到。** 当 $c=3$ 时，

$$
\log\left(\frac{\pi_1}{\pi_2}\right)
=\log\left(\frac{\pi_1/\pi_3}{\pi_2/\pi_3}\right)
=(\alpha_1-\alpha_2)+(\beta_1-\beta_2)x.
\tag{6.2}
$$

所以「鱼对无脊椎动物」的斜率是「鱼对其他」的斜率减去「无脊椎动物对其他」的斜率。这也是为什么换基线不会改变同一类别对的估计：换基线只是把同一组方程重新线性组合。

**基线可以任意选。** 软件默认把最后一个类别当基线，但选择不影响模型本身，只影响你读到哪几个参数。实际分析中应选一个**解释起来最自然**的类别：如果关心「是否患病」，就把「健康」当基线；如果关心「吃鱼」，就把「其他食物」当基线。

**参数个数。** 模型有 $(c-1)(p+1)$ 个参数。$c=5,p=3$ 时就是 $4\times4=16$ 个；而比例优势累积 logit 只有 $4+3=7$ 个。这个差距是本章后半部分「有序模型更精简、更有检验效能」的根源。

### 6.1.2 示例：短吻鳄吃什么

表 6.1 记录佛罗里达州乔治湖 59 条短吻鳄的体长 $x$（米）与胃中按体积计的主要食物类型 $Y$：鱼（F）、无脊椎动物（I）、其他（O）。样本计数为鱼 31、无脊椎动物 20、其他 8。令「其他」为基线，$c=3$，模型是

$$
\log\left(\frac{\pi_F}{\pi_O}\right)=\alpha_F+\beta_Fx,\qquad
\log\left(\frac{\pi_I}{\pi_O}\right)=\alpha_I+\beta_Ix.
$$

用 `VGAM::vglm` 以 `multinomial(refLevel = "O")` 拟合，R 实跑给出

$$
\log\left(\frac{\hat\pi_F}{\hat\pi_O}\right)=1.6177-0.1101x,
\qquad
\log\left(\frac{\hat\pi_I}{\hat\pi_O}\right)=5.6974-2.4654x.
$$

第二式的斜率 $-2.4654$ 很强：体长每增加 1 米，「无脊椎动物对其他」的优势乘以 $e^{-2.4654}=0.085$。换句话说，大短吻鳄相对更少吃无脊椎动物。第一式的斜率 $-0.1101$ 很小，但它的标准误 $0.5171$ 很大，单看这一个系数不能说明「体长对鱼没有影响」——鱼的变化主要是相对于无脊椎动物而言的。

把基线换成无脊椎动物，软件给出

$$
\log\left(\frac{\hat\pi_F}{\hat\pi_I}\right)=-4.0797+2.3553x.
$$

这个 $2.3553$ 正是 $1.6177-5.6974$ 的差（在四舍五入误差内），也正是「鱼对无脊椎动物」的斜率。它说明：在主要食物是鱼或无脊椎动物这一条件下，体长每增加 1 米，吃鱼而非无脊椎动物的估计优势乘以 $e^{2.3553}=10.5$。

整体检验「食物选择与体长独立」是 $H_0:\beta_F=\beta_I=0$。空模型偏差 $115.1419$，工作模型偏差 $98.3412$，似然比统计量

$$
G^2=115.1419-98.3412=16.8006,\qquad df=2,\qquad P=0.000225.
$$

证据很强：至少有一个 logit 上存在体长效应。但 $n=59$ 不大，效应估计很不精确。以无脊椎动物为基线时，$\beta_F$ 的 95% 轮廓似然区间是 $(1.011,4.199)$，对应乘数效应 $(e^{1.011},e^{4.199})=(2.7,66.6)$——方向明确，大小却可以从「中等」到「极强」。**小样本下，显著不等于精确。**

<div class="viz" id="viz-gator" data-viz>
<div class="viz-head"><p class="viz-title">图 6.1　短吻鳄体长与主要食物选择的估计概率</p><p class="viz-sub">原书图 6.1 的重新绘制：曲线由本课 R 实跑的基线类别 logit 系数计算，不是复制原图。拖动体长，观察鱼、无脊椎动物、其他三条曲线的相对位置；在 $x=3.89$ 米处读数为 $(0.763,0.005,0.232)$。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="gator-x">体长 $x$（米） <output id="gator-x-out">2.00</output></label><input type="range" id="gator-x" min="1.24" max="3.89" step="0.01" value="2.00"></div>
</div><div id="gator-plot"></div>
<div class="viz-readout" id="gator-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>鱼 F</span><span class="item"><span class="swatch" style="background:var(--series-2)"></span>无脊椎动物 I</span><span class="item"><span class="swatch" style="background:var(--series-3)"></span>其他 O</span></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-gator');
    if(!host||!window.CDAChart) return;
    var C=window.CDAChart.Chart;
    var xmin=1.24, xmax=3.89;
    function probs(x){
      var e1=Math.exp(1.6177-0.1101*x), e2=Math.exp(5.6974-2.4654*x), den=1+e1+e2;
      return [e1/den,e2/den,1/den];
    }
    function draw(){
      var xv=+document.getElementById('gator-x').value;
      document.getElementById('gator-x-out').textContent=xv.toFixed(2);
      var fish=[],inv=[],oth=[];
      for(var i=0;i<=120;i++){
        var x=xmin+(xmax-xmin)*i/120, p=probs(x);
        fish.push([x,p[0]]); inv.push([x,p[1]]); oth.push([x,p[2]]);
      }
      var c=new C(document.getElementById('gator-plot'),{
        height:340,xDomain:[1.2,3.98],yDomain:[0,1],
        xLabel:'体长 x（米）',yLabel:'估计概率',
        xTickValues:[1.5,2,2.5,3,3.5],yTickValues:[0,0.25,0.5,0.75,1],
        yFormat:function(v){return v.toFixed(2)}
      });
      c.setScales([1.2,3.98],[0,1]).axes();
      c.line(fish,{color:'var(--series-1)',width:2.4});
      c.line(inv,{color:'var(--series-2)',width:2.4});
      c.line(oth,{color:'var(--series-3)',width:2.4});
      var p=probs(xv);
      c.vline(xv,{color:'var(--line-strong)',dash:'3 3'});
      c.dots([[xv,p[0]]],{color:'var(--series-1)',r:4.5});
      c.dots([[xv,p[1]]],{color:'var(--series-2)',r:4.5});
      c.dots([[xv,p[2]]],{color:'var(--series-3)',r:4.5});
      var lf=1.6177-0.1101*xv, li=5.6974-2.4654*xv;
      document.getElementById('gator-read').innerHTML=
        '<p>当前 $x='+xv.toFixed(2)+'$ 米：鱼 '+p[0].toFixed(3)+'，无脊椎动物 '+p[1].toFixed(3)+'，其他 '+p[2].toFixed(3)+'。</p>'+
        '<p>基线 logit：$\\log(\\hat\\pi_F/\\hat\\pi_O)='+lf.toFixed(3)+'$，$\\log(\\hat\\pi_I/\\hat\\pi_O)='+li.toFixed(3)+'$。</p>'+
        '<p>三个概率之和为 '+(p[0]+p[1]+p[2]).toFixed(3)+'。曲线交叉不代表模型矛盾：它们只是同一组概率的不同类别。</p>';
    }
    host.__redraw=draw;
    var s=host.querySelector('input[type=range]');
    s.addEventListener('input',draw);
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>

### 6.1.3 从 logit 回到概率

给定参数，反应概率是

$$
\pi_j=
\frac{\exp(\alpha_j+\beta_{j1}x_1+\cdots+\beta_{jp}x_p)}
{\sum_{h=1}^{c}\exp(\alpha_h+\beta_{h1}x_1+\cdots+\beta_{hp}x_p)},
\qquad j=1,\ldots,c,
$$

其中基线的分子取 $\exp(0)=1$。对短吻鳄模型，以「其他」为基线时

$$
\hat\pi_F=\frac{e^{1.6177-0.1101x}}{1+e^{1.6177-0.1101x}+e^{5.6974-2.4654x}},
$$

$$
\hat\pi_I=\frac{e^{5.6974-2.4654x}}{1+e^{1.6177-0.1101x}+e^{5.6974-2.4654x}},
\qquad
\hat\pi_O=\frac{1}{1+e^{1.6177-0.1101x}+e^{5.6974-2.4654x}}.
$$

分母相同，分子相加等于分母，所以概率自动满足 $\sum_j\hat\pi_j=1$。在最大观测体长 $x=3.89$ 米处，R 给出

$$
(\hat\pi_F,\hat\pi_I,\hat\pi_O)=(0.763,0.005,0.232).
$$

体形极大的短吻鳄几乎只吃鱼。注意：这是**模型在观测范围端点**的估计，不是对更大体长的外推；$x=3.89$ 已经是样本最大值。

**一个常见错误**：把 $\exp(\hat\beta_F)=e^{-0.1101}=0.896$ 解释成「体长增加 1 米，吃鱼的概率乘以 0.896」。不对。$\exp(\beta_F)$ 是「鱼对其他」的优势乘数；概率的变化还取决于当前概率水平，且鱼的概率实际上随体长上升（因为无脊椎动物的概率下降得更快）。要谈概率，就用上面的公式算两个 $x$ 处的概率差。

### 6.1.4 拟合优度：分组数据才有可用的整体检验

当解释变量全是离散变量时，数据可以写成列联表：每个解释变量组合下，$Y$ 的 $c$ 个计数。此时残差偏差

$$
G^2=2\sum_i\sum_{j=1}^{c}y_{ij}
\log\left(\frac{y_{ij}}{\hat\mu_{ij}}\right)
$$

比较观测计数 $y_{ij}$ 与拟合计数 $\hat\mu_{ij}=n_i\hat\pi_{ij}$。若大多数单元格的期望计数至少约为 5，在模型成立的原假设下，$G^2$ 近似服从卡方分布，自由度等于「独立的多项概率个数」减去「模型参数个数」：

$$
df=\sum_i(c-1)-\#\text{参数}.
$$

对短吻鳄数据，解释变量是连续的体长，每个观测自成一格，$c-1=2$，共 $59\times2=118$ 个多项概率；模型有 $2\times2=4$ 个参数，所以 $df=118-4=114$。R 报告偏差 $98.3412$、$df=114$，但这**不是**可用的拟合优度检验，因为体长是连续变量、每格只有一个观测。它只能用来与更复杂的模型做偏差差比较。

对分组数据，例如 6.1.5 的死后世界数据，整体检验才有效。连续解释变量或稀疏列联表下，偏差不近似卡方，不要报告「$P=0.85$，模型拟合很好」。

### 6.1.5 示例：对死后世界的信仰

表 6.2 是综合社会调查数据。$Y$ = 对死后世界的信仰，三类：是、尚未决定、否；$x_1$ = 性别（1 = 男，0 = 女），$x_2$ = 种族（1 = 白人，0 = 黑人）。以「否」为基线：

$$
\log\left(\frac{\pi_1}{\pi_3}\right)=\alpha_1+\beta_1^Gx_1+\beta_1^Rx_2,
\qquad
\log\left(\frac{\pi_2}{\pi_3}\right)=\alpha_2+\beta_2^Gx_1+\beta_2^Rx_2.
$$

R 实跑结果：

| 参数 | 估计 | SE | z | P |
|---|---:|---:|---:|---:|
| $\alpha_1$ | 1.3016 | 0.2265 | 5.75 | <0.0001 |
| $\alpha_2$ | -0.6529 | 0.3405 | -1.92 | 0.055 |
| $\beta_1^G$（男） | -0.4186 | 0.1713 | -2.44 | 0.015 |
| $\beta_2^G$（男） | -0.1051 | 0.2465 | -0.43 | 0.670 |
| $\beta_1^R$（白人） | 0.3418 | 0.2370 | 1.44 | 0.149 |
| $\beta_2^R$（白人） | 0.2710 | 0.3541 | 0.77 | 0.444 |

解释：

- 调整种族后，男性回答「是」而非「否」的估计优势是女性的 $e^{-0.4186}=0.658$ 倍；男性更不相信死后世界。
- 调整性别后，白人回答「是」而非「否」的估计优势是黑人的 $e^{0.3418}=1.408$ 倍，但标准误较大，证据不强。
- 「尚未决定」对「否」的性别效应是 $e^{-0.1051}=0.900$，很弱。

整体拟合：四个（性别，种族）组合，每格有 $3-1=2$ 个独立多项概率，共 8 个；模型有 6 个参数，所以 $df=8-6=2$。偏差 $G^2=0.8539$，$P=0.653$，模型拟合充分。

性别效应的 LR 检验：删去性别后偏差升到 $8.0465$（$df=4$），

$$
G^2=8.0465-0.8539=7.1926,\qquad df=2,\qquad P=0.0274.
$$

种族效应：删去种族后偏差 $2.8481$（$df=4$），

$$
G^2=2.8481-0.8539=1.9942,\qquad df=2,\qquad P=0.369.
$$

种族效应不显著。部分原因是种族两类的样本量严重不平衡（白人远多于黑人），估计的标准误更大；不能把「不显著」直接读成「没有种族差异」。

拟合概率为：

| 种族 | 性别 | 是 | 尚未决定 | 否 |
|---|---|---|---:|---:|---:|
| 白人 | 女 | 0.7546 | 0.0996 | 0.1459 |
| 白人 | 男 | 0.6783 | 0.1224 | 0.1993 |
| 黑人 | 女 | 0.7074 | 0.1002 | 0.1925 |
| 黑人 | 男 | 0.6222 | 0.1206 | 0.2573 |

白人女性最可能相信死后世界，黑人男性最不可能。

### 6.1.6 离散选择模型（选读）

基线类别 logit 的一个重要推广是**离散选择模型**。普通模型中，解释变量描述「选择者」，对同一个选择者的所有备选项取值相同；离散选择模型还允许解释变量描述「备选项」，即同一个选择者在不同 $Y$ 类别下看到不同的 $x$ 值。例如选择汽车品牌时，价格随品牌而变化；选择购物目的地时，出行价格与购物机会随目的地而变化。

这类模型的形式是

$$
\log\left(\frac{\pi_j}{\pi_b}\right)
=(\mathbf z_j-\mathbf z_b)'\boldsymbol\gamma,
$$

其中 $\mathbf z_j$ 是第 $j$ 个备选项的特征。它的一个关键性质是**对无关备选项的独立性**（independence from irrelevant alternatives, IIA）：选择 $a$ 对 $b$ 的优势不依赖于选择集合中还有哪些其他备选项。这个性质在备选项彼此差异明显时近似成立，在「红巴士／蓝巴士」这类高度相似的备选项下会失效。原书用匹兹堡购物目的地数据说明：出行价格越低、购物机会越多，目的地越有吸引力；价格系数标准误 0.28，购物机会系数标准误 0.23。更详细的离散选择模型见 Train (2009)。

---

## 6.2 有序反应：累积 logit

### 6.2.1 比例优势模型

当 $Y$ 的类别有次序时，可以把「$Y$ 落在第 $j$ 类或更低」作为事件，构造累积概率

$$
P(Y\le j)=\pi_1+\cdots+\pi_j,\qquad j=1,\ldots,c-1.
$$

累积概率随 $j$ 单调不减：$P(Y\le1)\le P(Y\le2)\le\cdots\le P(Y\le c)=1$。累积 logit 是

$$
\operatorname{logit}[P(Y\le j)]
=\log\left(\frac{P(Y\le j)}{1-P(Y\le j)}\right)
=\log\left(\frac{\pi_1+\cdots+\pi_j}{\pi_{j+1}+\cdots+\pi_c}\right).
$$

比例优势模型假设**同一个 $\beta$ 适用于所有 $j$**：

$$
\operatorname{logit}[P(Y\le j)]=\alpha_j+\beta x,
\qquad j=1,\ldots,c-1.
\tag{6.4}
$$

这就是「比例优势」的含义：对 $x$ 的两个取值 $a,b$，累积优势比

$$
\frac{P(Y\le j\mid x=a)/P(Y>j\mid x=a)}
{P(Y\le j\mid x=b)/P(Y>j\mid x=b)}
=e^{\beta(a-b)}
$$

与 $j$ 无关。$x$ 每增加 1 个单位，$Y$ 落在任一给定类别之下的优势都乘以 $e^\beta$。不同的 $j$ 只改变截距 $\alpha_j$，不改变斜率。

**符号。** 若 $\beta>0$，$x$ 增大使 $P(Y\le j)$ 增大，即反应偏向低类别；若 $\beta<0$，反应偏向高类别。把反应类别次序颠倒，拟合不变，但 $\beta$ 的符号反转。用「高端对低端」而不是「低端对高端」构造 logit，也会反转符号。读软件输出前必须先确认它用的是哪一种参数化。

有多个解释变量时，

$$
\operatorname{logit}[P(Y\le j)]
=\alpha_j+\beta_1x_1+\cdots+\beta_px_p,
\qquad j=1,\ldots,c-1.
\tag{6.5}
$$

模型有 $(c-1)+p$ 个参数，比基线类别 logit 的 $(c-1)(p+1)$ 少得多。

<div class="viz" id="viz-po" data-viz>
<div class="viz-head"><p class="viz-title">图 6.2　比例优势：累积概率与类别概率</p><p class="viz-sub">教学构造，用四类别、三个切点 $\alpha_1=0,\alpha_2=1.2,\alpha_3=2.4$ 演示。拖动 $\beta$：三条累积曲线同时变陡或变缓，形状相同、次序不变；下图的四种颜色对应 $Y=1,2,3,4$ 的类别概率，显示两端概率如何此消彼长。这是原书图 6.2、6.3 的思想重绘，不是原图。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="po-beta">斜率 $\beta$ <output id="po-beta-out">1.0</output></label><input type="range" id="po-beta" min="-2.5" max="2.5" step="0.05" value="1"></div>
<div class="ctl"><label for="po-x">读数的 $x$ <output id="po-x-out">1.0</output></label><input type="range" id="po-x" min="-3" max="3" step="0.1" value="1"></div>
</div><div id="po-cum"></div><div id="po-cat"></div>
<div class="viz-readout" id="po-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>$P(Y\le1)$</span><span class="item"><span class="swatch" style="background:var(--series-2)"></span>$P(Y\le2)$</span><span class="item"><span class="swatch" style="background:var(--series-3)"></span>$P(Y\le3)$（上图）</span><span class="item"><span class="swatch" style="background:var(--series-4)"></span>下图四色为 $Y=1,2,3,4$ 的类别概率</span></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-po');
    if(!host||!window.CDAChart) return;
    var C=window.CDAChart.Chart;
    var a=[0,1.2,2.4];
    function cum(x,b){
      var out=[];
      for(var j=0;j<3;j++) out.push(1/(1+Math.exp(-(a[j]+b*x))));
      return out;
    }
    function draw(){
      var b=+document.getElementById('po-beta').value;
      var xv=+document.getElementById('po-x').value;
      document.getElementById('po-beta-out').textContent=b.toFixed(2);
      document.getElementById('po-x-out').textContent=xv.toFixed(1);
      var c1=[],c2=[],c3=[],p1=[],p2=[],p3=[],p4=[];
      for(var i=0;i<=120;i++){
        var x=-3+6*i/120, u=cum(x,b), q=[u[0],u[1]-u[0],u[2]-u[1],1-u[2]];
        c1.push([x,u[0]]); c2.push([x,u[1]]); c3.push([x,u[2]]);
        p1.push([x,q[0]]); p2.push([x,q[1]]); p3.push([x,q[2]]); p4.push([x,q[3]]);
      }
      var cc=new C(document.getElementById('po-cum'),{
        height:250,xDomain:[-3,3],yDomain:[0,1],xLabel:'x',yLabel:'累积概率',
        xTickValues:[-3,-2,-1,0,1,2,3],yTickValues:[0,0.25,0.5,0.75,1],
        yFormat:function(v){return v.toFixed(2)}
      });
      cc.setScales([-3,3],[0,1]).axes();
      cc.line(c1,{color:'var(--series-1)',width:2.2});
      cc.line(c2,{color:'var(--series-2)',width:2.2});
      cc.line(c3,{color:'var(--series-3)',width:2.2});
      var u=cum(xv,b);
      cc.vline(xv,{color:'var(--line-strong)',dash:'3 3'});
      cc.dots([[xv,u[0]]],{color:'var(--series-1)',r:4});
      cc.dots([[xv,u[1]]],{color:'var(--series-2)',r:4});
      cc.dots([[xv,u[2]]],{color:'var(--series-3)',r:4});
      var pc=new C(document.getElementById('po-cat'),{
        height:250,xDomain:[-3,3],yDomain:[0,1],xLabel:'x',yLabel:'类别概率',
        xTickValues:[-3,-2,-1,0,1,2,3],yTickValues:[0,0.25,0.5,0.75,1],
        yFormat:function(v){return v.toFixed(2)}
      });
      pc.setScales([-3,3],[0,1]).axes();
      pc.line(p1,{color:'var(--series-1)',width:2.2});
      pc.line(p2,{color:'var(--series-2)',width:2.2});
      pc.line(p3,{color:'var(--series-3)',width:2.2});
      pc.line(p4,{color:'var(--series-4)',width:2.2});
      var q=[u[0],u[1]-u[0],u[2]-u[1],1-u[2]];
      pc.vline(xv,{color:'var(--line-strong)',dash:'3 3'});
      document.getElementById('po-read').innerHTML=
        '<p>当前 $\\beta='+b.toFixed(2)+'$，$x='+xv.toFixed(1)+'$：$P(Y\\le1)='+q[0].toFixed(3)+'$，$P(Y\\le2)='+u[1].toFixed(3)+'$，$P(Y\\le3)='+u[2].toFixed(3)+'$。</p>'+
        '<p>类别概率：'+q.map(function(v){return v.toFixed(3)}).join(' / ')+'（从左到右 $Y=1,2,3,4$），四舍五入前总和为 1。</p>'+
        '<p>累积优势比 $e^{\\beta}='+Math.exp(b).toFixed(2)+'$：$x$ 每增加 1，落在任一给定类别之下的优势乘以这个数。三条累积曲线被同一个 $\\beta$ 控制，所以它们不会改变相对次序，只会一起变陡或变缓。</p>';
    }
    host.__redraw=draw;
    host.querySelectorAll('input[type=range]').forEach(function(s){s.addEventListener('input',draw)});
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>

### 6.2.2 示例：政治意识形态与政党归属

表 6.3 是 2016 年综合社会调查数据，只取自认「强民主党人」或「强共和党人」的受试者。$Y$ = 政治意识形态，五类：极自由、略自由、温和、略保守、极保守；$x_1$ = 政党（0 = 民主党，1 = 共和党），$x_2$ = 性别（0 = 女，1 = 男）。

比例优势模型有四个截距和两个斜率。R 实跑结果：

| 参数 | 估计 | SE | z | P |
|---|---:|---:|---:|---:|
| $\alpha_1$ | -2.1223 | 0.1688 | -12.58 | <0.0001 |
| $\alpha_2$ | 0.1689 | 0.1148 | 1.47 | 0.141 |
| $\alpha_3$ | 1.8572 | 0.1510 | 12.30 | <0.0001 |
| $\alpha_4$ | 4.6501 | 0.2350 | 19.79 | <0.0001 |
| 共和党 | -3.6337 | 0.2179 | -16.68 | <0.0001 |
| 男性 | 0.0473 | 0.1496 | 0.32 | 0.752 |

政党效应 $\hat\beta_1=-3.634$。对任一固定的 $j$，共和党人的反应落在自由方向而非保守方向（$Y\le j$ 而非 $Y>j$）的估计优势，是民主党人的 $e^{-3.634}=0.0026$ 倍；反过来，共和党人落在保守方向而非自由方向的估计优势，是民主党人的 $e^{3.634}=37.9$ 倍。强共和党人比强民主党人保守得多。

性别效应 $0.047$，标准误 $0.150$，$z=0.32$，$P=0.75$：没有性别效应证据。

整体拟合：分组数据有 4 个（政党，性别）组合，每格 $5-1=4$ 个独立多项概率，共 16 个；模型有 $4+2=6$ 个参数，所以 $df=16-6=10$。偏差 $9.8072$，$P=0.458$，拟合充分。

政党效应的 LR 检验：删去政党后偏差 $413.054$（$df=11$），

$$
G^2=413.054-9.807=403.247,\qquad df=1,\qquad P<0.0001.
$$

Wald 检验 $z^2=(3.634/0.218)^2=278.2$，同样极强。$\beta_1$ 的 95% 轮廓似然区间 $(-4.072,-3.218)$；取相反号后 $-\beta_1$ 的区间是 $(3.218,4.072)$，累积优势比区间 $(e^{3.218},e^{4.072})=(25.0,58.6)$。强共和党人偏向保守方向的优势至少是强民主党人的 25 倍。

R 给出的拟合类别概率：

| 政党 | 性别 | 极自由 | 略自由 | 温和 | 略保守 | 极保守 |
|---|---|---|---:|---:|---:|---:|---:|
| 民主 | 女 | 0.1069 | 0.4352 | 0.3228 | 0.1256 | 0.0095 |
| 共和 | 女 | 0.0031 | 0.0272 | 0.1144 | 0.5895 | 0.2657 |
| 民主 | 男 | 0.1115 | 0.4423 | 0.3165 | 0.1206 | 0.0090 |
| 共和 | 男 | 0.0033 | 0.0284 | 0.1189 | 0.5927 | 0.2566 |

民主党人最常见的是「略自由」，且极可能落在第 3 类或更低；共和党人最常见的是「略保守」，极可能落在第 4 或第 5 类。男女分布几乎重合。

<div class="viz" id="viz-pol" data-viz>
<div class="viz-head"><p class="viz-title">图 6.3　政治意识形态：经验累积 logit 的平行性</p><p class="viz-sub">原书表 6.3 数据的重新绘制（不是复制原图）。实线连接四个经验累积 logit，虚线是比例优势模型的拟合值。切换性别：两条实线大致平行，拟合差值固定为 3.63，经验差值在 2.8–3.6 之间波动；这就是「比例优势」在数据上的样子。共和党 $j=1$ 的计数为 0，经验 logit 用了 0.5 校正，该点只作示意。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="pol-gender">性别</label><select id="pol-gender"><option value="female">女</option><option value="male">男</option></select></div>
</div><div id="pol-plot"></div>
<div class="viz-readout" id="pol-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>民主党（经验）</span><span class="item"><span class="swatch" style="background:var(--series-2)"></span>共和党（经验）</span><span class="item"><span class="swatch" style="background:var(--line-strong)"></span>拟合（虚线）</span></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-pol');
    if(!host||!window.CDAChart) return;
    var C=window.CDAChart.Chart;
    var emp={
      female:{dem:[-2.171,0.096,1.896,3.995],rep:[-5.602,-3.167,-1.729,1.158]},
      male:{dem:[-1.918,0.341,1.759,3.800],rep:[-5.476,-4.369,-1.908,0.990]}
    };
    var alpha=[-2.12233,0.16892,1.85716,4.65005];
    function fit(g){
      var off=(g==='male'?0.04731:0), out={dem:[],rep:[]};
      for(var j=0;j<4;j++){out.dem.push(alpha[j]+off); out.rep.push(alpha[j]-3.63366+off);}
      return out;
    }
    function draw(){
      var g=document.getElementById('pol-gender').value;
      var e=emp[g], f=fit(g);
      var c=new C(document.getElementById('pol-plot'),{
        height:340,xDomain:[0.8,4.2],yDomain:[-6.2,4.8],
        xLabel:'累积切点 j',yLabel:'累积 logit',
        xTickValues:[1,2,3,4],xFormat:function(v){return '≤'+v},
        yTickValues:[-6,-4,-2,0,2,4],yFormat:function(v){return v.toFixed(0)}
      });
      c.setScales([0.8,4.2],[-6.2,4.8]).axes();
      var pts=function(a){return a.map(function(v,i){return [i+1,v]})};
      c.line(pts(f.dem),{color:'var(--line-strong)',width:1.4,dash:'5 4',opacity:0.7});
      c.line(pts(f.rep),{color:'var(--line-strong)',width:1.4,dash:'5 4',opacity:0.7});
      c.line(pts(e.dem),{color:'var(--series-1)',width:2.2});
      c.line(pts(e.rep),{color:'var(--series-2)',width:2.2});
      c.dots(pts(e.dem),{color:'var(--series-1)',r:4.5});
      c.dots(pts(e.rep),{color:'var(--series-2)',r:4.5});
      var diffs=e.dem.map(function(v,i){return v-e.rep[i]});
      var mean=diffs.reduce(function(a,b){return a+b},0)/4;
      document.getElementById('pol-read').innerHTML=
        '<p>当前性别：<b>'+(g==='female'?'女':'男')+'</b>。四个切点上的经验差值：'+diffs.map(function(v){return v.toFixed(2)}).join(' / ')+'，平均 '+mean.toFixed(2)+'。</p>'+
        '<p>拟合模型把差值固定为 $3.634$（政党系数的大小）。经验值围绕它波动，主要来自抽样误差；样本量较小的共和党 $j=1$ 格（计数 0）波动最大。</p>'+
        '<p>若两条线明显不平行（例如一端差 1、另一端差 6），比例优势假设就值得怀疑；此时应拟合 6.3.2 的非比例优势模型，或改用相邻类别／序贯 logit。</p>';
    }
    host.__redraw=draw;
    host.querySelector('select').addEventListener('change',draw);
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>

### 6.2.3 关于参数的推断

对 $H_0:\beta_1=0$，LR 统计量是完整模型与删去政党模型的偏差差 $403.25$（$df=1$）。Wald 统计量是 $(\hat\beta_1/SE)^2=278.2$。两者都极显著，但不要因此以为它们总是一样：对分类反应模型，LR 通常比 Wald 更有检验效能，真实效应很强时尤其如此；Wald 还依赖标准误的估计，在分离或大系数时可能失真。

轮廓似然区间比 Wald 区间更可靠，尤其在效应强或样本不大时。原书给出 $-\beta_1$ 的轮廓区间 $(3.207,4.061)$，对应累积优势比 $(24.7,58.0)$；我们用 VGAM 的 `confint(..., method="profile")` 得到 $\beta_1$ 的区间 $(-4.072,-3.218)$，取反后 $(3.218,4.072)$，对应 $(25.0,58.6)$。两组端点相差约 $0.01$，来自轮廓似然算法的数值误差；方向与结论完全一致。

### 6.2.4 有序分析为什么更有检验效能

对二维有序列联表，比例优势模型只用**一个**参数描述关联；基线类别 logit 要用 $c-1$ 个参数。即使比例优势模型有一点拟合不足，只要它抓住了效应的主体，检验就集中在一个自由度上，往往给出更小的 $P$ 值。反过来，如果你把有序反应合并成二元反应再用普通 logistic，虽然模型简单，但丢掉了类别内部的信息，标准误通常变大。原书明确说：**当观测在各类别间分布较均匀时，把很多类别合并到 4–5 类损失很小；合并成二分类损失可能很严重，不建议。**

### 6.2.5 示例：幸福感与家庭收入

表 6.4 是美国黑人样本，$Y$ = 幸福感（不太幸福、比较幸福、非常幸福），$x$ = 家庭收入（低于平均、平均、高于平均），取得分 $(1,2,3)$。累积 logit 模型

$$
\operatorname{logit}[P(Y\le j)]=\alpha_j+\beta x,\qquad j=1,2.
$$

R 实跑：

| 参数 | 估计 | SE | z | P |
|---|---:|---:|---:|---:|
| $\alpha_1$ | -1.1023 | 0.2754 | -4.00 | <0.0001 |
| $\alpha_2$ | 1.3048 | 0.2775 | 4.70 | <0.0001 |
| 收入 | -0.2668 | 0.1510 | -1.77 | 0.077 |

$\hat\beta=-0.2668$：收入越高，「不太幸福」方向的累积优势越低，即倾向于更幸福。偏差 $1.0168$（$df=3$），空模型偏差 $4.1258$（$df=4$），

$$
G^2=4.1258-1.0168=3.109,\qquad df=1,\qquad P=0.0779.
$$

双侧 $P=0.078$，单侧（预先假设收入越高越幸福）$P=0.039$。证据处于边缘。

作为对比，把收入当**名义变量**、用指示变量 $x_1=1$（第一类）、$x_2=1$（第二类）的基线类别 logit 模型，把 $Y$ 也当名义，等价于一个饱和模型：偏差 $0$（$df=0$），与空模型比较的 LR 为 $4.1258$（$df=4$），$P=0.389$。同一个数据集，名义分析不显著，有序分析边缘显著。差别不在数据，而在**检验把效应集中到 1 个自由度还是分散到 4 个自由度**。

### 6.2.6 潜在变量线性模型推出累积链接模型

比例优势模型为什么合理？一个简单的潜在变量模型可以解释。

设 $Y^*$ 是连续潜在变量，$-\infty=\alpha_0<\alpha_1<\cdots<\alpha_c=\infty$ 是切点，观测到的有序类别满足

$$
Y=j\quad\Longleftrightarrow\quad \alpha_{j-1}<Y^*\le\alpha_j.
$$

再设 $Y^*$ 与解释变量满足普通线性模型

$$
Y^*=\beta_1x_1+\cdots+\beta_px_p+\epsilon,
$$

其中 $\epsilon$ 均值为 0、方差在所有 $x$ 处相同。于是可推出

$$
\operatorname{link}[P(Y\le j)]
=\alpha_j-\beta_1x_1-\cdots-\beta_px_p,
\qquad j=1,\ldots,c-1.
\tag{6.6}
$$

链接函数取决于 $\epsilon$ 的分布：$\epsilon$ 正态 → probit；$\epsilon$ 为 logistic → logit。**注意符号**：式 (6.6) 里的效应是 $-\beta$，而式 (6.5) 里是 $+\beta$。这不是矛盾，而是两种参数化的差别：$Y^*$ 越大表示越高的类别，所以 $x$ 增大使 $Y^*$ 增大时，$P(Y\le j)$ 下降，累积 logit 的斜率是负的。软件（如 R 的 `polr`）常用式 (6.6)，`VGAM::vglm` 常用式 (6.5)；读系数前先看文档。

这个联系有三个实用推论：

1. **比例优势不是凭空假设。** 只要潜在变量的条件分布形状相同、只发生位置移动，比例优势就成立。
2. **效应的单位是潜在变量标准差。** probit 系数 2.03 意味着两组潜在均值差 2.03 个标准差；logit 系数要除以 $\pi/\sqrt3\approx1.814$ 才能与 probit 系数近似比较。
3. **切点变化不影响效应。** 这就是下一节的「不变性」。

### 6.2.7 对反应类别选择的不变性

在潜在变量模型中，无论切点 $\{\alpha_j\}$ 怎样把实数轴切成 3 类还是 5 类，效应参数 $\{\beta_k\}$ 都相同。把表 6.3 的五类合并成三类（两个自由类合一、两个保守类合一），政党效应从 $-3.634$（SE 0.218）变为 $-3.728$（SE 0.229），实质结论不变。我们实跑三类模型，得到 $-3.7281$（SE 0.2290），与书一致。

这个性质使不同研究即使使用不同的反应量表，也可以比较效应估计。但它**不意味着可以随意二分**：二分后标准误会变大，检验效能下降；不变性说的是潜在效应，不是估计精度。

---

## 6.3 累积链接模型：核查与推广

### 6.3.1 有序模型的拟合优度

与二元 logistic 一样，若解释变量全是离散变量、分组列联表不稀疏，残差偏差可以检验整体拟合。政治意识形态数据的分组表不稀疏，$G^2=9.8072$（$df=10$，$P=0.458$），模型拟合充分。

更有针对性的检查是加入交互项。我们在 R 中拟合 `~ party * gender`（比例优势结构保持不变），偏差降到 $8.4528$（$df=9$），

$$
G^2=9.8072-8.4528=1.3544,\qquad df=1,\qquad P=0.244.
$$

交互不显著，不需要更复杂的模型。原书报告偏差 $8.45$、$P=0.24$，与我们的实跑一致。

### 6.3.2 不含比例优势的累积 logit

比例优势意味着：在任一解释变量取值下，$Y$ 的分布相对于另一取值只是整体上移或下移，或者完全相同。若两组的**变异度**不同——例如民主党人多为温和、共和党人既有极保守又有极自由——分布形状不同，比例优势就不成立。

更一般的模型让每个累积 logit 有自己的斜率：

$$
\operatorname{logit}[P(Y\le j)]
=\alpha_j+\beta_{j1}x_1+\cdots+\beta_{jp}x_p,
\qquad j=1,\ldots,c-1.
$$

它用 $(c-1)(p+1)$ 个参数，和基线类别 logit 一样多。代价是：不同 $j$ 的曲线可以以不同速率上升或下降，因而可能相交，违反 $P(Y\le2)\le P(Y\le3)$ 的次序。软件有时无法拟合，或拟合出的曲线在样本范围外交叉；解释时要检查单调性。

对政治意识形态数据，非比例优势模型的偏差 $3.5861$（$df=4$），与比例优势模型比较：

$$
G^2=9.8072-3.5861=6.2211,\qquad df=10-4=6,\qquad P=0.399.
$$

没有证据反对比例优势。注意：$P=0.399$ 只是「没有足够证据说比例优势不成立」，不是「比例优势已被证明成立」。样本量、切点数量和效应大小都会影响这个检验的效能。

**分离。** 表 6.3 的 $2\times5$ 边际表中，「极自由的共和党人」计数为 0。仅用第一个累积 logit 拟合时，政党效应出现准完全分离：VGAM 报告 $-20.76$，标准误约 $3458$，而真正的 ML 估计是 $-\infty$。这与第 5 章二元数据的分离完全同源：一个单元格为 0，似然在参数趋向无穷时仍不下降，软件停在某个很大的有限值。**不要报告这个 $-20.76$ 和它的 Wald 检验**；应使用 LR 检验、轮廓似然，或 Firth／贝叶斯方法。`brglm2` 已把 Firth 偏差校正推广到多分类模型。

当比例优势模型拟合不佳、而非比例优势模型又拟合不了时，原书建议可以退回基线类别 logit，并在解释时非正式地利用次序。但这条退路的参数更多，优势比或类别概率的估计可能反而更差。**除非拟合不足在实际意义上很严重，不要轻易放弃有序模型。**

### 6.3.3 用概率解释效应

优势比不是唯一语言。对有序模型，更有信息量的做法是直接报告**两端类别**（最低与最高）的概率：

- 定量变量 $x$：比较 $x$ 取最小值与最大值时 $P(Y=1)$ 与 $P(Y=c)$；
- 分类变量：比较不同组的 $P(Y=1)$ 与 $P(Y=c)$；
- 控制其他变量：定量变量设在均值，分类变量固定类别（或多个指示变量取均值）。

对只含主效应的有序模型，当某个解释变量增大时，两端概率单调变化（中间类别不一定），所以可以分别报告这两个效应。平均边际效应（AME）则是在所有观测处求曲线斜率的平均，回答「平均来看，$x$ 每增加一个单位，$P(Y=1)$ 变化多少」。

### 6.3.4 示例：精神受损（原书输出，本机未复算）

原书使用教材网站的 Mental 数据：$n=40$ 名佛罗里达州 Alachua 县成年居民，$Y$ = 精神受损（1 = 良好，2 = 轻度症状，3 = 中度症状，4 = 受损），$x_1$ = 生活事件指数（0–9，均值 4.3，标准差 2.7），$x_2$ = 社会经济地位 SES（0 = 低，1 = 高）。模型用 `MASS::polr` 的潜在变量参数化：

$$
\operatorname{logit}[P(Y\le j)]=\alpha_j-\beta_1x_1-\beta_2x_2.
$$

**本机没有这份 40 行个体数据**（`MASS`、`VGAM`、`brglm2` 等已安装包中都没有；原书网站文件已失效），所以下面只引用原书输出，**没有冒充复算**：

| 参数 | 估计 | SE | z |
|---|---:|---:|---:|
| 生活事件 $x_1$ | 0.3189 | 0.1210 | 2.64 |
| SES $x_2$ | -1.1112 | 0.6109 | -1.82 |

$\hat\beta_2=-1.111$：SES 高一层，精神受损往往减轻。在生活事件取均值 4.3 时，低 SES 的 $\hat P(Y=4)=0.300$，高 SES 为 $0.124$；良好结局 $\hat P(Y=1)$ 分别为 $0.162$ 与 $0.370$。

$\hat\beta_1=0.319$：生活事件越多，精神受损往往越重。低 SES 下，生活事件从 0 增到 9，$\hat P(Y=4)$ 从 $0.099$ 升到 $0.659$；高 SES 下从 $0.035$ 升到 $0.389$。在生活事件最小值处比较 $0.099$ 与 $0.035$，在最大值处比较 $0.659$ 与 $0.389$，可以看出 SES 的保护性效应在每个生活事件水平上都存在。

在 40 个观测处，生活事件每增加 1 单位，$P(Y=1)$ 的平均变化为 $-0.057$，$P(Y=4)$ 为 $+0.048$；SES 由低变高，$P(Y=1)$ 平均增加 $0.198$，$P(Y=4)$ 平均减少 $0.171$。这些是原书报告的 AME，本讲未独立复算。

### 6.3.5 潜在变量上比较两组

比较两组时，一个有用的汇总量是「组 2 的潜在反应大于组 1」的概率：

$$
P(Y_2^*>Y_1^*).
$$

在比例优势累积 logit 的潜在变量参数化下，若指示变量对组 1 取 0、组 2 取 1，估计系数为 $\hat\beta$，则

$$
\hat P(Y_2^*>Y_1^*)
=\frac{\exp(\hat\beta/\sqrt2)}{1+\exp(\hat\beta/\sqrt2)}.
$$

当两组的拟合分布完全相同时，$\hat\beta=0$，概率为 $1/2$；$\hat\beta$ 离 0 越远，概率越接近 0 或 1。对精神受损数据，$\hat\beta_2=-1.111$，

$$
\hat P=\frac{e^{-1.111/\sqrt2}}{1+e^{-1.111/\sqrt2}}=0.31.
$$

在生活事件的任一固定取值处，高 SES 组的精神受损重于低 SES 组的估计概率为 $0.31$。注意这个概率不是「高 SES 更差的概率」，而是「随机抽一个高 SES 者、一个低 SES 者，前者的潜在受损程度更高」的概率；它把整个分布的位置差折算成一个 0–1 的汇总量。

<div class="viz" id="viz-latent" data-viz>
<div class="viz-head"><p class="viz-title">图 6.4　潜在变量上两组比较的概率</p><p class="viz-sub">教学构造：两个标准差为 1 的 logistic 分布，均值相差 $\beta$。左图是密度，右图是 $P(Y_2^*>Y_1^*)$ 随 $\beta$ 的变化。拖动 $\beta$：均值差越大，右图越接近 1 或 0；$\beta=0$ 时正好 0.5。这就是 6.3.5 的公式在视觉上的含义。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="lat-beta">均值差 $\beta$ <output id="lat-beta-out">1.0</output></label><input type="range" id="lat-beta" min="-3" max="3" step="0.05" value="1"></div>
</div><div id="lat-den"></div><div id="lat-prob"></div>
<div class="viz-readout" id="lat-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>组 1（均值 0）</span><span class="item"><span class="swatch" style="background:var(--series-2)"></span>组 2（均值 $\beta$）</span></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-latent');
    if(!host||!window.CDAChart) return;
    var C=window.CDAChart.Chart;
    function dens(z,mu){var e=Math.exp(-(z-mu)); return e/((1+e)*(1+e));}
    function pgt(b){var u=Math.exp(b/Math.SQRT2); return u/(1+u);}
    function draw(){
      var b=+document.getElementById('lat-beta').value;
      document.getElementById('lat-beta-out').textContent=b.toFixed(2);
      var d1=[],d2=[];
      for(var i=0;i<=140;i++){var z=-6+12*i/140; d1.push([z,dens(z,0)]); d2.push([z,dens(z,b)]);}
      var cd=new C(document.getElementById('lat-den'),{
        height:220,xDomain:[-6,6],yDomain:[0,0.28],xLabel:'潜在变量 y*',yLabel:'密度',
        xTickValues:[-6,-4,-2,0,2,4,6],yTickValues:[0,0.1,0.2],yFormat:function(v){return v.toFixed(2)}
      });
      cd.setScales([-6,6],[0,0.28]).axes();
      cd.line(d1,{color:'var(--series-1)',width:2.2});
      cd.line(d2,{color:'var(--series-2)',width:2.2});
      cd.vline(0,{color:'var(--series-1)',dash:'3 3',opacity:0.5});
      cd.vline(b,{color:'var(--series-2)',dash:'3 3',opacity:0.5});
      var pp=[];
      for(var k=0;k<=120;k++){var bb=-3+6*k/120; pp.push([bb,pgt(bb)]);}
      var cp=new C(document.getElementById('lat-prob'),{
        height:220,xDomain:[-3,3],yDomain:[0,1],xLabel:'均值差 β',yLabel:'P(Y₂* > Y₁*)',
        xTickValues:[-3,-2,-1,0,1,2,3],yTickValues:[0,0.25,0.5,0.75,1],
        yFormat:function(v){return v.toFixed(2)}
      });
      cp.setScales([-3,3],[0,1]).axes();
      cp.line(pp,{color:'var(--series-1)',width:2.2});
      cp.hline(0.5,{color:'var(--line-strong)',dash:'4 4'});
      cp.dots([[b,pgt(b)]],{color:'var(--series-2)',r:5});
      var p=pgt(b);
      document.getElementById('lat-read').innerHTML=
        '<p>当前 $\\beta='+b.toFixed(2)+'$：$P(Y_2^*>Y_1^*)='+p.toFixed(3)+'$。公式为 $e^{\\beta/\\sqrt2}/(1+e^{\\beta/\\sqrt2})$。</p>'+
        '<p>$\\beta=0$ 时概率为 0.5；$\\beta>0$ 时组 2 的潜在反应倾向于更大，概率大于 0.5；$\\beta<0$ 时相反。精神受损例中 $\\beta=-1.111$，概率 0.31。</p>'+
        '<p>这个汇总量把「两组分布的位置差」压缩成一个概率，适合向非专业读者报告；但它不告诉你差在分布的哪个部分，也不替代两端类别概率。</p>';
    }
    host.__redraw=draw;
    host.querySelector('input[type=range]').addEventListener('input',draw);
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>

### 6.3.6 累积 probit 模型

把 logit 链接换成 probit（标准正态 cdf 的逆），就得到累积 probit 模型：

$$
\Phi^{-1}[P(Y\le j)]=\alpha_j+\beta x.
$$

它比 logit 模型更直接地对应「潜在变量正态、残差标准差 1」的模型。对政治意识形态数据，用 `MASS::polr(..., method="probit")` 拟合，政党系数为 $2.03$（SE 约 $0.11$）。解释：在正态潜在变量尺度上（$y^*$ 越大越保守），共和党人的估计均值比民主党人高 $2.03$ 个残差标准差。这是一个极大的效应。

probit 与 logit 的拟合通常很接近，但系数不能直接互换：logit 系数约等于 $1.6$–$1.8$ 倍的 probit 系数（在 $\pi=0.5$ 附近，$1.814$ 是常用换算）。报告时要写清链接，不要把两种系数混在一张表里比较。

### 6.3.7 基于潜在变量模型的 $R^2$

对潜在变量模型，定义

$$
R_L^2
=\frac{\widehat{\operatorname{Var}}(\hat y^*)}
{\widehat{\operatorname{Var}}(\hat y^*)+\operatorname{Var}(\epsilon)}.
$$

分母近似 $y^*$ 的总方差：$\hat y^*$ 的方差（用不含截距的线性预测子的方差估计）加上残差方差。logit 链接取 $\operatorname{Var}(\epsilon)=\pi^2/3=3.29$；probit 链接取 $1.0$。$R_L^2$ 的平方根近似潜在变量模型的多重相关。

对政治意识形态的累积 logit 模型（政党 + 性别），原书报告 $R^2=0.487$。我们用分组数据按样本量加权计算线性预测子的方差，得到 $R_L^2=0.4866$，与书一致；只放政党时也是 $0.487$，加入性别和交互只升到 $0.488$。这说明：**政党几乎解释了全部可解释的变异，性别在这个样本里没有增加预测力。** 注意 $R_L^2$ 是潜在变量尺度的近似，不是「正确分类率」，也不能与线性回归的 $R^2$ 直接比。

### 6.3.8 多项模型的贝叶斯推断

贝叶斯做法与第 5 章二元回归相同：给效应参数取弥散正态先验，用 MCMC 从「先验密度 × 多项似然」抽样。有序模型有两个额外问题：

1. **截距的排序约束。** $\alpha_1<\alpha_2<\cdots<\alpha_{c-1}$。若先验不尊重这个约束，后验会把概率质量放在无效区域；通常用截断先验或重新参数化。
2. **基线选择的影响。** 对基线类别 logit，若给每个 $\beta_{jk}$ 相同的先验方差，则非基线类别之间的差 $\beta_{jk}-\beta_{j'k}$ 的先验方差是单个参数的两倍，后验会轻微依赖基线选择。解决办法是重新参数化（例如让每个 logit 的先验方差相同），或对二因子用 $+1/2,-1/2$ 代替 $1,0$。

原书对精神受损数据取均值 0、标准差 10 的正态先验，报告（潜在变量参数化）：高 SES 的受损优势与低 SES 相应优势之比，95% 后验区间为 $(\exp(-2.470),\exp(0.0146))=(0.08,1.01)$；$\beta_2\ge0$ 的后验概率为 $0.026$，而 Wald 单侧 $P=0.070/2=0.035$。贝叶斯区间与频率学派结论方向一致，但解释不同：前者说「给定数据和先验，比值落在这个区间的后验概率是 0.95」，后者说「重复抽样下区间的覆盖率为 95%」。

$n=40$ 时先验选择可能有实质影响。原书习题 6.11 要求把 $\sigma=10$ 换成 $\sigma=1$ 重做，观察后验收缩；这是一个很好的敏感性练习。

### 6.3.9 精神受损（再论）

把 6.3.4 的频率学派结果与 6.3.8 的贝叶斯结果并排看：

- 频率学派：$\hat\beta_2=-1.111$（SE 0.611），Wald 双侧 $P=0.070$，单侧 $0.035$；
- 贝叶斯（$\sigma=10$）：$\beta_2\ge0$ 的后验概率 $0.026$，95% 区间对应优势比 $(0.08,1.01)$。

两者都不认为 SES 效应「铁证如山」，但都提示方向一致、证据边缘。差别来自方法：贝叶斯把先验信息显式写进模型，频率学派把「长期重复」作为推断框架。报告时应说明用的是哪一种，不要把后验概率直接叫成 P 值。

---

## 6.4 有序反应的配对类别 logit

### 6.4.1 相邻类别 logit

累积 logit 在构造每个 logit 时用了整条反应尺度。相邻类别 logit 只配对相邻类别：

$$
\log\left(\frac{\pi_j}{\pi_{j+1}}\right),
\qquad j=1,\ldots,c-1.
$$

带比例优势结构的模型是

$$
\log\left(\frac{\pi_j}{\pi_{j+1}}\right)=\alpha_j+\beta x,
\qquad j=1,\ldots,c-1.
\tag{6.7}
$$

$\beta$ 表示 $x$ 对「作出较低反应而非较高反应」的优势的效应，对每一对相邻类别都相同。它只有一个斜率参数，比基线类别 logit 精简。

相邻类别 logit 也能确定任意两类的 logit：

$$
\log\left(\frac{\pi_a}{\pi_b}\right)=\beta(b-a)+\text{截距差}.
$$

所以 $x$ 的系数是 $\beta(b-a)$，依赖两类之间的距离；这就是它利用次序的方式。$\exp(\beta)$ 是**局部优势比**（local odds ratio）：只针对反应尺度上一个相邻区间，而不是累积的「$\le j$ 对 $>j$」。

### 6.4.2 示例：政治意识形态（再论）

对表 6.3 拟合相邻类别 logit（`VGAM::vglm(..., family=acat(parallel=TRUE, reverse=TRUE))`），政党效应 $\hat\beta_1=-2.235$。民主党人的意识形态处于类别 $j$ 而非 $j+1$ 的估计优势，是共和党人的 $\exp(-\hat\beta_1)=9.34$ 倍。对每一性别，这就是表 6.3 中相邻两列构成的四个 $2\times2$ 表的估计优势比。

对任意两列 $a<b$，估计优势比是 $\exp[\hat\beta_1(b-a)]$。例如民主党人为「极自由」（1）而非「极保守」（5）的优势，是共和党人的

$$
\exp[2.235(5-1)]=(9.34)^4=7624
$$

倍。这个数大得惊人，但它是从四个相邻局部 OR 连乘出来的，样本量小的一列（极自由共和党人计数 0）会把不确定性放大；不要把它当作精确到个位的估计。模型偏差 $G^2=13.47$（$df=10$），拟合充分，实质结论与累积 logit 相近。

### 6.4.3 序贯 logit

序贯 logit（continuation-ratio logit）把每个类别与「所有更高类别」对比：

$$
\log\left(\frac{\pi_j}{\pi_{j+1}+\cdots+\pi_c}\right),
\qquad j=1,\ldots,c-1.
$$

等价地，令 $\omega_j=P(Y=j\mid Y\ge j)$，序贯 logit 是 $\operatorname{logit}(\omega_j)$。带比例优势结构的模型：

$$
\operatorname{logit}(\omega_j)=\alpha_j+\beta x.
$$

它适合有**序贯机制**的结局：例如扁桃体从「未增大」→「增大」→「明显增大」，或研究对象按年龄段存活。每一阶段只在前一阶段已经发生的条件下建模，所以是条件概率，不是累积概率。

### 6.4.4 示例：扁桃体大小与链球菌

一项研究把儿童按扁桃体大小（未增大、增大、明显增大）与是否为化脓性链球菌携带者交叉分类。携带者计数 $(19,29,24)$，非携带者 $(497,60,269)$。$x=1$ 表示携带者。

序贯 logit 模型拟合：

$$
\operatorname{logit}(\omega_1)=\alpha_1+\beta x,\qquad
\operatorname{logit}(\omega_2)=\alpha_2+\beta x.
$$

R 实跑给出 $\hat\beta=-0.5285$（SE $0.1978$），$\exp(\hat\beta)=0.590$，偏差 $0.0057$（$df=1$），拟合极好。

解释：在已知扁桃体已经增大的条件下，携带者出现「增大」而非「明显增大」的估计优势，是非携带者的 $0.59$ 倍。也就是说，携带者更倾向于向更严重的类别发展。

原书还比较了另外两种有序模型：

| 模型 | 共同 OR | 偏差（df=1） |
|---|---:|---:|
| 累积 logit（比例优势） | $\exp(-0.603)=0.55$ | 0.30 |
| 相邻类别 logit（比例优势） | $\exp(-0.429)=0.65$ | 0.24 |
| 序贯 logit（比例优势） | $\exp(-0.528)=0.59$ | 0.006 |

三个模型的偏差都合理，OR 都在 0.55–0.65 之间；数据对「有关联」提供了强证据（Wald $P=0.008$）。选哪个模型取决于你想回答的问题：累积 OR 回答「携带者是否整体偏向更严重」；相邻 OR 回答「相邻两级之间的局部推移」；序贯 OR 回答「在已经增大之后，是否继续恶化」。**不要因为三个模型都拟合就随便挑一个；先想清楚机制和解释目标。**

---

## 完整案例：短吻鳄食物选择的两套分析

这个案例把本章两条主线放在同一份数据上：名义模型（基线类别 logit）与有序模型（累积 logit／相邻类别 logit／序贯 logit），看它们如何回答不同的问题。

### 第一步：明确反应变量的性质

短吻鳄的主要食物类型是鱼、无脊椎动物、其他。这三个类别**没有自然次序**——「其他」不是「最重」或「最轻」。所以名义模型是默认选择。但如果研究者关心「随体长增长，食物是否从无脊椎动物转向鱼」，可以把类别按「体型／营养级」粗排成有序：无脊椎动物 < 其他 < 鱼，或者无脊椎动物 < 鱼 < 其他。**有序化本身是一个建模决定，必须有外部理由，不能因为软件能跑就假装有次序。**

### 第二步：拟合名义模型

以「其他」为基线，R 实跑：

$$
\log\left(\frac{\hat\pi_F}{\hat\pi_O}\right)=1.6177-0.1101x,
\qquad
\log\left(\frac{\hat\pi_I}{\hat\pi_O}\right)=5.6974-2.4654x.
$$

偏差 $98.3412$（$df=114$）。整体 LR 检验 $G^2=16.8006$（$df=2$，$P=0.0002$）。以无脊椎动物为基线时，「鱼对无脊椎动物」的斜率 $2.3553$，轮廓区间 $(1.011,4.199)$。

**报告句子。** 体长与主要食物选择显著相关（LR $G^2=16.80$，$df=2$，$P<0.001$）。在主要食物为鱼或无脊椎动物的条件下，体长每增加 1 米，吃鱼而非无脊椎动物的估计优势乘以 $10.5$（95% 轮廓区间 $2.7$–$66.6$）。样本仅 59 条，区间很宽，效应大小的不确定性很大。

### 第三步：用概率而不是只用 OR 解释

在 $x=2.0$ 米处，模型给出 $(0.562,0.299,0.139)$；在 $x=3.89$ 米处给出 $(0.763,0.005,0.232)$。从 2 米到 3.89 米，无脊椎动物的概率从约 $0.30$ 掉到 $0.005$，鱼从约 $0.56$ 升到 $0.76$。**OR 说「相对优势」，概率说「实际发生频率」；两者都报告，读者才能判断效应有多大。**

### 第四步：如果强行做有序模型

把三类排成「无脊椎动物（1）< 其他（2）< 鱼（3）」，拟合累积 logit。这个排序把「其他」放在中间，等价于假设体长增长使食物从无脊椎动物经「其他」到鱼单向移动。数据是否支持？我们没有理论依据，所以**不把这个模型当作主分析**；它只用来演示。

R 实跑这个人为排序的累积 logit：$\hat\alpha_1=1.831$、$\hat\alpha_2=2.492$，$\hat\beta=-1.2154$（SE 0.4405），偏差 $104.939$（$df=115$）。$\exp(\hat\beta)=0.297$：体长每增加 1 米，落在更低食物类别（更靠近无脊椎动物）的累积优势乘以 $0.30$。非比例优势版本的偏差 $100.282$（$df=114$），LR $=4.66$（$df=1$，$P=0.031$）——比例优势在 5% 水平上勉强被拒绝，说明这个人为排序连「平行」都不太成立。换成另一种排序（无脊椎动物 < 鱼 < 其他），$\hat\beta=-1.242$，偏差 $103.634$。数值相近，但符号的实质含义随排序改变：第一种排序说「大鳄远离鱼」，第二种说「大鳄远离其他」。同一个负号，配上不同次序就得到不同的结论，**这正说明人为排序不可靠**；名义模型不需要在两种解释之间做选择。

这解释了原书为什么在 6.1 节对短吻鳄用名义模型，而在 6.2 节对政治意识形态、幸福感用有序模型：**模型类型由反应变量的测量尺度与问题决定，不由软件菜单决定。** 强行有序化会少一个参数，但代价是一个没有依据的假设。

### 第五步：分组数据的补充分析（表 6.5）

表 6.5 把短吻鳄按体长（≤2.3 米、>2.3 米）与四个湖泊交叉分类，食物分五类：鱼、无脊椎动物、爬行动物、鸟、其他，合计 219 条。以鱼为基线拟合基线类别 logit：

- 偏差 $17.0798$（$df=12$），$P=0.147$，拟合可行；
- 体长效应 LR $21.087$（$df=4$，$P=0.0003$）；
- 湖泊效应 LR $49.133$（$df=12$，$P<0.0001$）。

体长对「无脊椎动物对鱼」的系数是 $-1.4582$，$\exp(-1.4582)=0.233$：体长超过 2.3 米的短吻鳄，吃无脊椎动物而非鱼的估计优势只有小短吻鳄的 $0.23$ 倍。方向与 6.1 节的连续体长分析一致，但这里把体长二分，信息有损失；两个分析不能逐位比较。

### 第六步：这份数据能支持什么、不能支持什么

**能支持：**

- 体长与食物选择有关，且主要表现为「大短吻鳄相对少吃无脊椎动物、多吃鱼」；
- 湖泊之间食物构成有差异（表 6.5 的分组分析）；
- 名义模型对这份数据是合适的，因为食物类别没有自然次序。

**不能支持：**

- 「体长增加 1 米，吃鱼的概率增加 $X$ 个百分点」——概率随起点变化，必须给具体 $x$；
- 对 3.89 米以上体长的外推——样本最大值就是 3.89；
- 因果解释——这是观察数据，体长与食物可能同时受年龄、栖息地、猎物可得性影响；
- 精确的效应大小——$n=59$，轮廓区间跨一个数量级。

---

## 原书问题记录

1. **译稿页眉页码错误。** 译稿写「原书第 174–207 页」，实为 PDF 物理页 174–207；印刷页是 159–192，偏移 15。本讲引用一律用印刷页。
2. **教材网站数据文件失效。** 表 6.1、6.2、6.3、6.4、6.5、6.9 的原始 `.dat` 链接已不可用；本讲数据按 PDF 表格逐格转录，表 6.5 另用 `brglm2::alligators`（80 行分组计数）逐格核对，合计 219 一致。
3. **Mental 数据不可得。** 40 行个体数据不在任何已安装包中；6.3.4、6.3.5、6.3.8、6.3.9 的数值均引自原书输出，脚本中明确标注「未复算」，没有伪造 R 输出。
4. **表 6.3 与正文数字的四舍五入。** 原书正文写 $\hat\beta_1=-3.634$、SE $0.218$；R 输出给 $-3.63366$、$0.21785$。译文与原文在个别末位有差异，本讲统一用 R 实跑值并在正文标注。
5. **轮廓区间的符号。** 原书说 $-\beta_1$ 的区间是 $(3.207,4.061)$，而 VGAM 直接给 $\beta_1$ 的区间 $(-4.072,-3.218)$。两者取反后端点略有差异（$3.218$ 对 $3.207$），属于轮廓似然算法的数值误差；本讲同时给出两种写法，不强行统一。
6. **「极自由共和党人」计数为 0。** 表 6.3 中该格为 0，导致只用第一个累积 logit 时准完全分离，VGAM 给 $-20.76$、SE 约 $3458$。原书括注「真正的 ML 估计是 $-\infty$」；本讲照录并说明不要使用该 Wald 结果。
7. **比例优势检验的 $P=0.399$。** 这是「没有证据反对」，不是「证明成立」。原书行文有时把「模型充分」说得过强；本讲在正文中加了限定。
8. **相邻类别 OR 的 $7624$。** 这个数由 $(9.34)^4$ 得到，依赖四个局部 OR 的连乘；其中「极自由共和党人」格为 0，估计不确定性极大。原书用感叹号强调其大，但未讨论该格的稀疏性。本讲补充了这一保留。
9. **精神受损 AME 未复算。** 原书报告生活事件对 $P(Y=1)$ 的平均边际效应 $-0.057$、对 $P(Y=4)$ 的 $+0.048$，SES 对 $P(Y=1)$ 的 $+0.198$、对 $P(Y=4)$ 的 $-0.171$。本机无数据，无法验证；本讲只引用，不声称复算。
10. **贝叶斯软件。** 原书使用 BayesOrd 包（随文致谢），本机未安装；6.3.8 的后验数值全部引自原书，未用其他软件替代。
11. **表 6.5 的变量名。** 原书数据文件用 `food`、`size`、`lake` 等长格式；本讲用宽格式 `cbind(Fish, Invertebrate, Reptile, Bird, Other)`，因为 `vglm` 的 `weights=freq` 配合因子反应会报错。两种写法拟合等价，但输出布局不同。
12. **习题 6.17 的毒性数据。** 原书表 6.11 的 `sratio` 默认 `parallel=FALSE`，浓度按**数值**进入，两个 logit 各有斜率，偏差 $11.8384$（$df=6$）。若强行 `parallel=TRUE`，偏差升到 $129.4765$（$df=7$），单一斜率 $0.009252$；若把浓度当 5 水平因子且斜率分开，模型饱和（$df=0$）。差异来源是**斜率约束与变量类型**，不是数据错误。本讲练习 6.8 给出三种参数化的对比。
13. **习题 6.6／6.7 的婚姻幸福数据。** 表 6.6 的基线 logit 输出对应「收入得分 $1,2,3$」的数值模型，不是 `factor(income)` 的饱和模型。本讲用数值收入复算，得到 $-2.5552,-0.3513,-0.2275,-0.0962$，与书一致；用因子收入会得到饱和模型（偏差约 0），那是另一个模型。
14. **「原书第 6 章」与「本教程第 06 讲」的编号。** 本教程讲次从 00 开始，第 06 讲对应原书第 6 章，但 HTML 文件名、`chapters.json` 的 `num` 与书内节号是三套编号，引用时要分清。

---

## 练习

<div class="exercise"><div class="ex-num">练习 6.1　基线类别 logit 的基本换算</div>
<p>某三项反应（民主党 D、共和党 R、无党派 I）的拟合模型为 $\log(\hat\pi_D/\hat\pi_I)=3.3-0.2x$，$\log(\hat\pi_R/\hat\pi_I)=1.0+0.3x$，$x$ = 年收入（万美元）。(a) 写出 $\log(\hat\pi_R/\hat\pi_D)$ 的预测方程并解释斜率。(b) 求使 $\hat\pi_R>\hat\pi_D$ 的 $x$ 范围。(c) 写出 $\hat\pi_I$ 的表达式。</p>
<details><summary>展开答案</summary><div>
<p>(a) $\log(\hat\pi_R/\hat\pi_D)=\log(\hat\pi_R/\hat\pi_I)-\log(\hat\pi_D/\hat\pi_I)=(1.0-3.3)+(0.3+0.2)x=-2.3+0.5x$。斜率 $0.5$：收入每增加 1 万美元，在「只可能是共和党或无党派」的条件下，共和党对民主党的对数优势增加 $0.5$，优势乘以 $e^{0.5}=1.65$。</p>
<p>(b) $\hat\pi_R>\hat\pi_D\iff\log(\hat\pi_R/\hat\pi_D)>0\iff x>2.3/0.5=4.6$，即年收入超过 4.6 万美元。</p>
<p>(c) $\hat\pi_I=1/[1+e^{3.3-0.2x}+e^{1.0+0.3x}]$；分母三项分别是 I、D、R 的相对权重，I 为基线故取 1。</p>
</div></details></div>

<div class="exercise"><div class="ex-num">练习 6.2　短吻鳄的另一个 OR</div>
<p>用 6.1.2 的拟合结果，估计并解释体长对「主要食物为无脊椎动物而非其他」的优势的效应。</p>
<details><summary>展开答案</summary><div>
<p>以「其他」为基线时，$\log(\hat\pi_I/\hat\pi_O)=5.6974-2.4654x$，所以体长每增加 1 米，「无脊椎动物对其他」的估计优势乘以 $e^{-2.4654}=0.085$（95% 轮廓区间由 $(-4.464,-0.878)$ 取指数得 $(0.012,0.416)$）。体形越大，越不倾向以无脊椎动物为主食。</p>
<p>注意：这个 OR 与练习 6.3 的「无脊椎动物对鱼」不同，因为基线不同；两组 OR 之间差一个「鱼对其他」的因子。</p>
</div></details></div>

<div class="exercise"><div class="ex-num">练习 6.3　表 6.5 的体长效应</div>
<p>用表 6.5 的 8 行分组数据，以鱼为基线拟合基线类别 logit，报告体长对「无脊椎动物对鱼」的 OR，并解释。</p>
<details><summary>展开答案</summary><div>
<p>R 实跑：`size>2.3` 在第一个 logit（无脊椎动物对鱼）上的系数 $-1.4582$（SE $0.3959$），$\exp(-1.4582)=0.233$。体长超过 2.3 米的短吻鳄，吃无脊椎动物而非鱼的估计优势只有小短吻鳄的 $0.23$ 倍（95% 区间约 $(0.11,0.50)$）。</p>
<p>整体：偏差 $17.0798$（$df=12$），体长 LR $21.087$（$df=4$，$P=0.0003$），湖泊 LR $49.133$（$df=12$，$P<0.0001$）。两个因素都显著。</p>
</div></details></div>

<div class="exercise"><div class="ex-num">练习 6.4　死后世界的条件 OR</div>
<p>用 6.1.5 的结果，报告性别对 (a)「尚未决定」对「否」、(b)「是」对「尚未决定」的条件 OR，并解释。</p>
<details><summary>展开答案</summary><div>
<p>(a) $\exp(-0.1051)=0.900$：调整种族后，男性回答「尚未决定」而非「否」的估计优势是女性的 $0.90$ 倍。很弱。</p>
<p>(b) 由 (6.2)，$\log(\pi_1/\pi_2)=\log(\pi_1/\pi_3)-\log(\pi_2/\pi_3)$，性别系数为 $-0.4186-(-0.1051)=-0.3135$，$\exp(-0.3135)=0.731$。调整种族后，男性回答「是」而非「尚未决定」的估计优势是女性的 $0.73$ 倍。</p>
<p>两个 OR 都指向「男性更不相信」，但「是／尚未决定」的对比比「尚未决定／否」更强。</p>
</div></details></div>

<div class="exercise"><div class="ex-num">练习 6.5　累积 logit 的效应方向</div>
<p>工作满意度 $Y$（4 个有序类别，1 = 最不满意）的累积 logit 拟合为 $\operatorname{logit}[\hat P(Y\le j)]=\hat\alpha_j-0.54x_1+0.60x_2+1.19x_3$，其中 $x_1$ = 收入比同职位者高多少（1 = 少得多，4 = 多得多），$x_2$ = 决定工作方式的自由（1 = 非常属实，4 = 毫不属实），$x_3$ = 工作环境允许提高效率（1 = 非常同意，4 = 非常不同意）。(a) 分别说明三个变量增大时更满意还是更不满意。(b) 给出最可能具有最高满意度的取值组合。</p>
<details><summary>展开答案</summary><div>
<p>(a) $x_1$ 增大（收入相对更高）使累积 logit 下降，$P(Y\le j)$ 下降，即偏向更高类别——更满意。$x_2$ 增大（自由更少）使累积 logit 上升，更不满意。$x_3$ 增大（越不同意「环境允许提高效率」）也使累积 logit 上升，更不满意。</p>
<p>(b) 最高满意度对应 $Y=4$，应让 $P(Y\le j)$ 尽可能小：$x_1$ 取 4（收入多得多），$x_2$ 取 1（自由非常属实），$x_3$ 取 1（非常同意环境允许提高效率）。</p>
<p>注意：这是「预测方程在观测范围端点」的组合，不代表现实中一定存在这样的人；也不要把系数大小直接当成重要性，三个变量的尺度与分布不同。</p>
</div></details></div>

<div class="exercise"><div class="ex-num">练习 6.6　婚姻幸福的基线模型</div>
<p>表 6.6 的基线类别 logit（非常幸福为基线，收入得分 1,2,3）输出为：截距 $-2.5552$、$-0.3513$；收入斜率 $-0.2275$、$-0.0962$。写一份简短报告。</p>
<details><summary>展开答案</summary><div>
<p>模型：$\log(\hat\pi_{\text{不太}}/\hat\pi_{\text{非常}})=-2.5552-0.2275x$，$\log(\hat\pi_{\text{比较}}/\hat\pi_{\text{非常}})=-0.3513-0.0962x$。</p>
<p>收入每增加 1 个类别，「不太幸福对非常幸福」的优势乘以 $e^{-0.2275}=0.797$，「比较幸福对非常幸福」乘以 $e^{-0.0962}=0.908$。两个斜率的方向都表示收入越高越幸福，但都不显著（Wald $P=0.505$ 与 $0.431$）。偏差 $3.1909$（$df=2$），整体拟合尚可。</p>
<p>这个模型把 $Y$ 和 $x$ 都当名义处理（收入只用得分进入，但每个 logit 各有斜率），参数 4 个；与练习 6.7 的累积模型（3 个参数）相比不够精简。单看这个输出，结论是「方向符合预期，但样本不足以确认」。</p>
</div></details></div>

<div class="exercise"><div class="ex-num">练习 6.7　累积模型与基线模型的比较</div>
<p>同一数据的累积 logit（收入得分 1,2,3）给出 $\hat\alpha_1=-3.2466$、$\hat\alpha_2=-0.2378$、$\hat\beta=-0.1117$，偏差 $3.2472$（$df=3$）。(a) 说明它相对练习 6.6 的优点。(b) 拟合充分吗？为什么两个截距只有一个收入效应？(c) 报告独立性检验的统计量与 P 值。</p>
<details><summary>展开答案</summary><div>
<p>(a) 参数从 4 个减到 3 个；把收入当有序，检验集中在一个自由度上，通常更有检验效能；解释也更简洁：一个累积 OR 概括整个趋势。</p>
<p>(b) 偏差 $3.2472$（$df=3$），$P=0.355$，没有拟合不足的证据。两个截距对应 $P(Y\le1)$ 与 $P(Y\le2)$ 两个累积 logit；比例优势假设下斜率共用一个 $\beta$，所以只有一个收入效应。</p>
<p>(c) 空模型偏差 $4.1348$（$df=4$），LR $=4.1348-3.2472=0.8876$（$df=1$，$P=0.346$）。没有证据表明婚姻幸福与收入有关。与练习 6.6 的结论一致，但这里的检验更集中。</p>
<p>提醒：$P=0.346$ 是「没有证据」，不是「证明无关」；样本量、收入只取 3 个粗类别都限制了效能。</p>
</div></details></div>

<div class="exercise"><div class="ex-num">练习 6.8　毒性研究的序贯模型：比例优势还是分开斜率</div>
<p>表 6.11 的发育毒性数据：5 个浓度（0, 62.5, 125, 250, 500），结局（死亡、畸形、正常），序贯 logit 输出为截距 $-3.2479$、$-5.7019$，`concentration` 的两个斜率 $0.00639$、$0.01737$，偏差 $11.8384$（$df=6$）。(a) 这说明浓度是以什么形式进入模型的？(b) 若强行施加比例优势（`parallel=TRUE`），偏差和斜率会怎样变？(c) 解释两个斜率为什么不同。</p>
<details><summary>展开答案</summary><div>
<p>(a) 浓度以**数值**进入，且两个 logit 各有自己的斜率（`sratio` 默认 `parallel=FALSE`）。5 个浓度 $	imes(3-1)=10$ 个独立多项概率；模型有 2 个截距 + 2 个斜率 = 4 个参数，所以 $df=10-4=6$。如果把它当 5 水平因子且斜率分开，模型会饱和（$df=0$），不会得到这张输出。</p>
<p>(b) R 实跑 `sratio(parallel=TRUE)`：截距 $-4.2051$、$-3.6219$，单一斜率 $0.009252$，偏差 $129.4765$（$df=7$）。与分开斜率模型比较，LR $=129.4765-11.8384=117.638$（$df=1$，$P<0.0001$）。比例优势被强烈拒绝：两个阶段的浓度效应不同。</p>
<p>(c) 第一个 logit 是「死亡对（畸形或正常）」，斜率 $0.006389$；浓度每增加 100 单位，死亡对存活/畸形的优势乘以 $e^{0.6389}=1.894$。第二个 logit 是「畸形对正常（在存活胎儿中）」，斜率 $0.017375$；浓度每增加 100 单位，畸形对正常的优势乘以 $e^{1.7375}=5.683$。浓度对畸形的影响远陡于对死亡的影响。若强行用一个共同斜率，会既低估畸形效应、又高估死亡效应，偏差从 11.84 暴涨到 129.48。</p>
<p>教训：`sratio` 的默认是 `parallel=FALSE`；看到「一个变量有两个斜率」不要惊讶，先确认模型有没有施加比例优势约束。</p>
</div></details></div>

<div class="exercise"><div class="ex-num">练习 6.9　宗教与政治意识形态</div>
<p>累积 logit 拟合给出 $\hat\alpha_1=-1.03,\hat\alpha_2=-0.13,\hat\alpha_3=1.57,\hat\alpha_4=2.41$；以「其他」为参照，$\hat\beta_{\text{新教}}=-1.27,\hat\beta_{\text{天主教}}=-1.22,\hat\beta_{\text{犹太教}}=-0.44$。(a) $Y$ 有几个类别？哪组最自由、哪组最保守？(b) 用 OR 比较新教与天主教。</p>
<details><summary>展开答案</summary><div>
<p>(a) 四个截距对应 $c-1=4$，所以 $c=5$ 类（极自由到极保守）。系数越负，越偏向低类别（自由）：新教 $-1.27$ 最负，最自由；参照组「其他」的系数为 0，最保守；犹太教 $-0.44$ 介于两者之间，是三个非参照组里最保守的，但仍比「其他」自由。</p>
<p>(b) $\log(\text{OR}_{\text{新教对天主教}})=-1.27-(-1.22)=-0.05$，$\text{OR}=e^{-0.05}=0.951$。在累积意义上，新教组落在任一给定类别之下的优势是天主教组的 $0.95$ 倍，几乎无差别。</p>
<p>注意：这里「最保守」是相对于其他三组而言，不是说犹太教组真的保守；要判断绝对位置，需要看截距与拟合概率。</p>
</div></details></div>

<div class="exercise"><div class="ex-num">练习 6.10　交互项与分层效应</div>
<p>精神受损数据加入交互后，$\operatorname{logit}[\hat P(Y\le j)]=\hat\alpha_j-0.420x_1+0.371x_2+0.181x_1x_2$，交互系数 SE $=0.238$。(a) 求低 SES 与高 SES 组的生活事件效应。(b) 为什么这提示低 SES 组受影响更严重？(c) 差异显著吗？</p>
<details><summary>展开答案</summary><div>
<p>(a) 低 SES（$x_2=0$）：效应 $-0.420$；高 SES（$x_2=1$）：$-0.420+0.181=-0.239$。符号为负是因为这里的参数化把效应写成 $-\beta$；大小上低 SES 组更强。</p>
<p>(b) 生活事件每增加 1 单位，低 SES 组的累积 logit 下降 $0.420$，高 SES 组只下降 $0.239$；低 SES 组的精神受损随生活事件恶化得更快。</p>
<p>(c) 交互系数 $0.181$，SE $0.238$，$z=0.76$，$P\approx0.45$。没有显著差异；$n=40$ 的样本对交互的检验效能很低，不能据此断言「两组效应相同」，只能说「没有证据说不同」。</p>
</div></details></div>

<div class="exercise"><div class="ex-num">练习 6.11　潜在变量比较</div>
<p>用 6.2.2 的累积 logit 输出，求强共和党人与强民主党人在潜在变量上的 $\hat P(Y_2^*>Y_1^*)$（调整性别），并解释。</p>
<details><summary>展开答案</summary><div>
<p>政党系数 $-3.634$（以民主党为 0、共和党为 1 的参数化）。按 6.3.5 的公式，$\hat P=\exp(\hat\beta/\sqrt2)/[1+\exp(\hat\beta/\sqrt2)]$。若用 $\hat\beta=3.634$（共和党在潜在变量上更大），$\hat P=e^{3.634/\sqrt2}/(1+e^{3.634/\sqrt2})=e^{2.569}/(1+e^{2.569})=0.929$。</p>
<p>解释：在任一固定性别下，随机抽一个强共和党人与一个强民主党人，前者潜在意识形态更保守的概率约为 $0.93$。这个数接近 1，说明两组分布几乎不重叠；但它不告诉你差在分布的哪个部分，也不替代累积 OR。</p>
<p>注意符号：若软件把共和党编码为 0、民主党为 1，则 $\hat\beta=-3.634$，概率变为 $0.071$，解释为「民主党人更保守的概率」——这显然与数据相反，说明编码方向必须核对。</p>
</div></details></div>

<div class="exercise"><div class="ex-num">练习 6.12　环境威胁</div>
<p>表 6.9：共和党人回答「同意／中立／不同意」为 $(172,57,82)$，民主党人为 $(111,78,283)$。以「不同意」为基线拟合基线类别 logit，报告并解释政党效应。</p>
<details><summary>展开答案</summary><div>
<p>R 实跑：$\log(\hat\pi_{\text{同意}}/\hat\pi_{\text{不同意}})=-0.9359+1.6767x$，$\log(\hat\pi_{\text{中立}}/\hat\pi_{\text{不同意}})=-1.2887+0.9251x$，$x=1$ 表示共和党。</p>
<p>共和党人「同意对不同意」的优势是民主党人的 $e^{1.6767}=5.35$ 倍；「中立对不同意」是 $e^{0.9251}=2.52$ 倍。共和党人更倾向认为环境威胁被夸大。</p>
<p>这是饱和模型（2 组 $\times$ 2 个 logit = 4 个参数，偏差 $\approx0$），所以没有拟合优度可谈，只有效应大小。报告时应给出 OR 与置信区间，而不是只写「显著」。</p>
</div></details></div>

<div class="exercise"><div class="ex-num">练习 6.13　三种有序模型</div>
<p>对表 6.2 的死后世界数据分别拟合累积 logit、相邻类别 logit、序贯 logit，比较偏差与系数，说明如何选择。</p>
<details><summary>展开答案</summary><div>
<p>R 实跑（均含性别与种族，比例优势结构）：</p>
<ul>
<li>累积 logit：偏差 $1.1370$（$df=4$），性别 $-0.3786$，种族 $0.2657$；</li>
<li>相邻类别 logit：偏差 $1.2272$（$df=4$），性别 $-0.2193$，种族 $0.1631$；</li>
<li>序贯 logit：偏差 $1.8529$（$df=4$），性别 $-0.3081$，种族 $0.2461$。</li>
</ul>
<p>三个模型都拟合充分（$P$ 均大于 $0.6$），系数方向一致（男性更不信、白人更信），大小不同是因为它们回答的问题不同：累积 OR 是「$\le j$ 对 $>j$」，相邻 OR 是「$j$ 对 $j+1$」，序贯 OR 是「$j$ 对 $>j$，在 $Y\ge j$ 条件下」。</p>
<p>选择依据：若关心整体的「信／不信」倾向，用累积；若关心「是」与「尚未决定」之间的推移，用相邻；若假设存在「先决定信不信、再决定是否确定」的序贯机制，用序贯。不要只看偏差最小。</p>
</div></details></div>

<div class="exercise"><div class="ex-num">练习 6.14　判断正误</div>
<p>(a) 「有序变量应该用利用次序的方法，因为卡方统计量自由度更小、更有检验效能。」(b) 「累积 logit 假定 $Y$ 有序，不能用于名义 $Y$；基线类别 logit 可用于有序 $Y$，但忽略次序。」(c) 「新西兰政治意识形态多在温和，澳大利亚多在自由与保守两端，比例优势模型适合比较两国。」</p>
<details><summary>展开答案</summary><div>
<p>(a) 基本正确，但表述要小心：不是「卡方统计量」本身自由度小，而是有序模型把效应集中到少量参数上，检验的自由度小、效能高；若有序假设严重错误，效能优势可能消失甚至反转。</p>
<p>(b) 正确。累积 logit 的「$\le j$」需要有意义的次序；名义类别强行排序会得到无意义的累积概率。基线类别 logit 不要求次序，所以对有序 $Y$ 也能用，只是没用上次序信息。</p>
<p>(c) 错误。比例优势要求两组分布形状相同、只发生位置移动。新西兰集中在温和、澳大利亚集中在两端，说明两组的**变异度**不同，分布形状不同，比例优势很可能不成立；应拟合非比例优势模型或改用其他模型。</p>
</div></details></div>

<div class="exercise"><div class="ex-num">练习 6.15　事故严重程度</div>
<p>表 6.12 的 68694 起事故，按性别、地点、安全带使用与伤害严重程度（1 = 未受伤到 5 = 死亡）分类。(a) 拟合比例优势累积 logit，报告三个因素的 OR 并说明方向。(b) 检验比例优势假设。(c) 写一句报告结论。</p>
<details><summary>展开答案</summary><div>
<p>(a) R 实跑：偏差 $159.6062$（$df=25$）。性别（男对女）$0.5449$，$\exp=1.72$；地点（农村对城市）$-0.7732$，$\exp=0.46$；安全带（用对不用）$0.8241$，$\exp=2.28$。</p>
<p>方向要按参数化读：VGAM 的 `cumulative` 默认建模 $P(Y\le j)$，而 $Y=1$ 是「未受伤」、$Y=5$ 是「死亡」。正系数表示更偏向低类别（更轻），负系数表示更偏向高类别（更重）。所以：系安全带是保护性的（在任一给定切点上，落在更轻类别的优势是未系的 2.28 倍）；农村地点与更重的伤害相关（落在更轻类别的优势只有城市的 0.46 倍）；调整地点与安全带后，男性仍倾向于更轻的伤害（OR 1.72）。后者不必解释成「男性更安全」；它可能反映体型、碰撞方式、车速等未纳入因素，是调整后的关联，不是因果。</p>
<p>(b) 非比例优势模型偏差 $23.786$（$df=16$），LR $=159.606-23.786=135.82$（$df=9$，$P<0.0001$）。比例优势假设被强烈拒绝：三个因素的效应随切点变化。具体地，安全带的 OR 从 $2.26$ 升到 $3.28$（对严重结局保护更强），农村的 OR 从 $0.47$ 降到 $0.18$（对严重结局风险更大），男性的 OR 从 $1.73$ 降到 $1.30$（最后一个切点的置信区间包含 1）。</p>
<p>(c) 报告应写：「比例优势假设不成立（LR $=135.8$，$df=9$，$P<0.001$），因此不能用单一 OR 概括三个因素；应报告各切点的效应，或明确说明所报告的是哪一种累积 OR。描述性上，系安全带与更轻的伤害相关，农村地点与更重的伤害相关；男性在调整后的方向与未调整的边际方向可能不同，解释时应给出调整变量。」</p>
<p>这个练习的教训：**先检验比例优势，再解释单一 OR；同时核对 $Y$ 的编码方向。**</p>
</div></details></div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 多分类 logit 模型 | multicategory logit model | 反应有 $c>2$ 个类别的 logit 模型总称 |
| 基线类别 logit | baseline-category logit | 每个类别与同一基线配对的 logit |
| 累积 logit | cumulative logit | $\log[P(Y\le j)/P(Y>j)]$ |
| 累积链接模型 | cumulative link model | 累积概率经链接函数与线性预测子相连 |
| 比例优势 | proportional odds | 同一个 $\beta$ 适用于所有累积 logit |
| 相邻类别 logit | adjacent-categories logit | $\log(\pi_j/\pi_{j+1})$ |
| 序贯 logit | sequential logit / continuation-ratio logit | $\log[\pi_j/(\pi_{j+1}+\cdots+\pi_c)]$ |
| 局部优势比 | local odds ratio | 相邻两类之间的 OR |
| 累积优势比 | cumulative odds ratio | $\le j$ 对 $>j$ 的 OR |
| 名义尺度 | nominal scale | 类别无序 |
| 有序尺度 | ordinal scale | 类别有次序但间距无意义 |
| 多项分布 | multinomial distribution | $n$ 次观测落入 $c$ 类的计数分布 |
| 潜在变量 | latent variable | 不可观测的连续变量，经切点产生有序类别 |
| 切点 | cutpoint | 潜在变量尺度上划分类别的阈值 |
| 链接函数 | link function | logit、probit 等 |
| 累积 probit | cumulative probit | 用正态 cdf 的逆作链接 |
| 离散选择模型 | discrete-choice model | 备选项特征随类别变化的 logit 模型 |
| 对无关备选项的独立性 | independence from irrelevant alternatives | 选择 $a$ 对 $b$ 的优势不依赖其他备选项 |
| 非比例优势模型 | non-proportional-odds model | 每个累积 logit 有独立斜率 |
| 分离 | separation | 某格计数为 0 导致 ML 估计无穷 |
| 准完全分离 | quasi-complete separation | 部分对比上的分离 |
| 平均边际效应 | average marginal effect | 各观测处斜率变化的平均 |
| 潜在变量 $R^2$ | latent-variable $R^2$ | 线性预测子方差占总方差的比例 |
| 不变性 | invariance | 效应参数不随反应类别合并而变 |
| 轮廓似然区间 | profile likelihood interval | 基于似然函数的置信区间 |

## 易错点

- **把基线类别 logit 的斜率当成「该变量对 $Y$ 的效应」。** 每个斜率只描述「该类别对基线」；要谈两个非基线类别，必须相减。
- **换基线后重新解释一遍。** 换基线不改变模型，只改变你读到的参数；同一类别对的估计不变，不要报告两套互相矛盾的结论。
- **把 $\exp(\beta)$ 直接当概率乘数。** OR 是优势的乘数；概率变化取决于起点，必须代公式算。
- **对连续解释变量报告残差偏差的 P 值。** 每格一个观测时，偏差不近似卡方；$P=0.85$ 没有意义。
- **把比例优势当成「已经检验过」。** 比例优势是一个假设，要用非比例优势模型或图形检查；不检验就报告单一 OR 是常见错误。
- **用 Wald 检验处理分离。** 分离下 SE 巨大，Wald $z$ 接近 0、P 接近 1；应看 LR 与轮廓似然。
- **把「极自由共和党人计数 0」的 $-20.76$ 当成估计。** 真 ML 是 $-\infty$；软件给的是迭代停靠点。
- **把累积 logit 的 $\beta$ 符号读反。** 不同软件用 $+\beta$ 或 $-\beta$ 参数化；读输出前先看 `Names of linear predictors`。
- **把有序类别当等距数值算均值。** 类别编码 $1,2,3$ 只是标签；除非有外部依据，不要算「平均类别」。
- **把二分当成「更简单的有序分析」。** 二分丢失信息、增大 SE，通常降低效能。
- **把 $P>0.05$ 当成「比例优势成立」。** 不拒绝只是没有证据反对；效能低时尤其不能当证明。
- **用相邻类别 OR 解释「整体倾向」。** 局部 OR 只描述相邻区间；整体倾向要用累积 OR。
- **把序贯 logit 的条件概率当成边际概率。** $\omega_j=P(Y=j\mid Y\ge j)$ 有条件的；不能直接乘出类别概率而不考虑前面的阶段。
- **把潜在变量 $R^2$ 与线性回归 $R^2$ 比。** 前者是近似、在潜在尺度上，依赖链接函数的残差方差假设。
- **贝叶斯分析不报告先验与 MCMC 误差。** 后验区间依赖先验；小数位数不能超过 Monte Carlo 精度。
- **把「模型拟合充分」当成「模型正确」。** 拟合优度检验只排除某些方向的不足，不证明模型是真理。
- **忽略分组数据的稀疏性。** 期望计数小于 5 的格子多时，卡方近似失效；应合并类别或用精确方法。
- **把多分类模型当成多个二元模型的拼凑。** 各 logit 共享同一组观测，参数联合估计；分开拟合二元模型会得到不同（且通常更差）的估计。

## 复习清单

- [ ] 我能写出基线类别 logit 模型，说明为什么有 $c-1$ 个方程。
- [ ] 我能从两个基线方程相减得到任意两类的 logit，并解释「条件优势」。
- [ ] 我能把基线参数换算成 $c$ 个概率，并验证它们和为 1。
- [ ] 我能解释为什么换基线不改变同一类别对的 ML 估计。
- [ ] 我能对分组多项数据算残差偏差与自由度，并判断检验是否有效。
- [ ] 我能写出比例优势累积 logit，解释 $\beta$ 与 $e^\beta$ 的含义。
- [ ] 我能说明「比例优势」比例的是什么，以及它什么时候不成立。
- [ ] 我能画（或读懂）累积概率与类别概率随 $x$ 变化的曲线。
- [ ] 我能用非比例优势模型检验比例优势，算对偏差差与自由度。
- [ ] 我能识别分离，并说明为什么不能报告 Wald 结果。
- [ ] 我能从潜在变量线性模型推出累积链接模型，解释符号差异。
- [ ] 我能说明为什么累积 logit 对类别合并具有不变性。
- [ ] 我能用两端类别概率、AME、$P(Y_2^*>Y_1^*)$ 三种方式解释效应。
- [ ] 我能写出相邻类别 logit 与序贯 logit，说明它们各自的 OR 含义。
- [ ] 我能根据研究问题在三种有序模型之间做选择，而不是只看偏差。
- [ ] 我能解释累积 probit 系数的「潜在变量标准差」含义。
- [ ] 我能计算潜在变量 $R^2$ 并说明它的局限。
- [ ] 我能说明有序模型相对基线模型在参数个数与效能上的优势。
- [ ] 我能写出多项模型的贝叶斯分析要点：先验、排序约束、基线选择。
- [ ] 我能对一个真实多分类数据集写出完整的分析报告，包括拟合不足与局限。
- [ ] 我能判断一份输出是否足以支持「某变量有独立效应」的结论。

> **下一讲**：[第 7 章　对数线性模型](07-loglinear.html) —— 当反应变量不止一个、且我们关心它们之间的关联结构时，logit 模型不再够用；对数线性模型把全部单元格计数放在同一框架下，用交互项描述关联，并自然引出独立性、条件独立性与均匀关联等概念。
