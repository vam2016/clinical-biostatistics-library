# 第 4 章　logistic 回归

## 学习目标

读完这一讲，你应该能够：

1. 写出只有一个定量解释变量的 logistic 回归模型 (4.1) 及其等价形式 (4.2)，说明 $\beta$ 的符号、大小与 S 形曲线陡峭程度的关系。
2. 把 $\exp(\beta)$ 解释为「$x$ 增加 1 个单位时优势乘以的倍数」，并在给定 $x$ 处计算拟合概率与优势。
3. 用切线斜率 $\beta\pi(x)[1-\pi(x)]$ 解释概率尺度上的瞬时变化率，说明它在 $\pi=0.5$ 处最大，并求中位有效水平 $-\alpha/\beta$。
4. 对 logistic 回归系数构造 Wald 区间与轮廓似然区间，解释为什么小样本或强效应时两者可能不同。
5. 计算拟合概率的标准误与置信区间，区分「模型标准误」与「样本比例的标准误」。
6. 用指示变量把二分类与多分类解释变量纳入 logistic 模型，写出参照组的预测方程，并把系数差指数化为条件优势比。
7. 用偏差差（似然比检验）比较嵌套的 logistic 模型，说明自由度如何由参数个数之差决定。
8. 对有序分类解释变量比较「因子」「定量得分」「二元合并」三种建模方式，权衡功效与拟合不足。
9. 在多元 logistic 回归中解释「调整其他变量后」的条件优势比，说明 logistic 回归的效应为什么依赖模型中的其他变量。
10. 用概率尺度、平均边际效应与标准化系数三种方式总结效应，并说明各自的适用条件。
11. 构造分类表，计算敏感度、特异度与总正确率；解释为什么样本内分类表偏乐观，以及留一交叉验证的作用。
12. 画 ROC 曲线，把曲线下面积理解为 concordance 概率；计算并解释多重相关系数 $R$，说明它为什么不能当作 $R^2$。

## 先修检查

你需要已经掌握：

- 第 2 章的优势、优势比、条件优势比与 Simpson 悖论；
- 第 3 章的 GLM 三成分、二项随机成分、logit 链接、偏差、Wald／似然比／得分检验；
- R 的 `glm()` 基本写法，以及 `predict(..., type="response")` 与 `confint()` 的用法。

**三分钟补充。** 若 $\pi\in(0,1)$，则 $\operatorname{logit}(\pi)=\log[\pi/(1-\pi)]$；反函数是 $\pi=e^{\eta}/(1+e^{\eta})=1/(1+e^{-\eta})$。若 $\hat\beta$ 是 logit 尺度上的斜率，则 $\exp(\hat\beta)$ 是优势比；概率尺度上的切线斜率是 $\hat\beta\hat\pi(1-\hat\pi)$，在 $\hat\pi=0.5$ 处等于 $0.25\hat\beta$。

> **学习定位。** 本章对应原书第 4 章，印刷页 89–122（PDF 物理页 104–137，偏移 15）。它是第 3 章二元 GLM 的展开：第 3 章回答「怎么拟合」，本章回答「怎么解释、怎么推断、怎么比较模型、怎么评价预测」。数据表按 PDF 转录；R 复算在 `code/chapter-04.R`，全部实跑；`mfx` 与 `pROC` 是本次从 CRAN 安装的。

---

## 4.1 logistic 回归模型

### 4.1.1 模型与反函数

设 $Y$ 为二元反应，$Y=1$ 表示成功，$Y=0$ 表示失败。只有一个解释变量 $x$ 时，记

$$\pi(x)=P(Y=1\mid x).$$

logistic 回归模型对成功概率的 logit 设定线性形式：

$$\operatorname{logit}[\pi(x)]=\log\frac{\pi(x)}{1-\pi(x)}=\alpha+\beta x.\tag{4.1}$$

解出 $\pi(x)$，得到等价的概率形式：

$$\pi(x)=\frac{\exp(\alpha+\beta x)}{1+\exp(\alpha+\beta x)}.\tag{4.2}$$

这两个式子是同一个模型的两面。**(4.1) 在 logit 尺度上是直线，(4.2) 在概率尺度上是 S 形曲线。** 统计软件通常拟合 (4.1)，解释时则常在 (4.1) 与 (4.2) 之间来回换算。

$\beta$ 的符号决定曲线方向：$\beta>0$ 时 $\pi(x)$ 随 $x$ 上升，$\beta<0$ 时下降。$|\beta|$ 越大，曲线在中段越陡。$\beta=0$ 时 logit 恒为 $\alpha$，$\pi(x)$ 恒为常数，$Y$ 与 $x$ 独立。**注意：$\beta=0$ 是「条件独立」的模型表述，不是对样本相关性的检验。**

为什么用 logit，而不用恒等链接或 log 链接？三个原因：

1. **值域。** logit 把 $(0,1)$ 映射到 $(-\infty,\infty)$，线性预测子取任何实数都不会让拟合概率越界；线性概率模型没有这个保证。
2. **优势的乘性结构。** 由 (4.1)，
$$\frac{\pi(x)}{1-\pi(x)}=e^{\alpha}(e^{\beta})^{x}.$$
$x$ 每增加 1，优势乘以 $e^{\beta}$，与 $x$ 的当前水平无关。这是「优势比」解释的来源。
3. **与二项分布的自然参数一致。** logit 是二项分布的正则链接；在 GLM 理论中，它使充分统计量与 Fisher 信息有简洁形式（第 3 章）。

**教学补充。** logit 不是唯一可用的链接。probit 链接用正态分位数，互补 log-log 链接常用于生存分析；三者在中段很接近，主要在尾部不同。本书选 logit，是因为优势比解释最直接，且与第 2 章的列联表方法衔接。

### 4.1.2 优势比解释与线性近似

对 (4.1) 两边取指数：

$$\operatorname{odds}(x)=\frac{\pi(x)}{1-\pi(x)}=e^{\alpha+\beta x}.$$

因此

$$\operatorname{odds}(x+1)=e^{\beta}\operatorname{odds}(x),\qquad \frac{\operatorname{odds}(x+1)}{\operatorname{odds}(x)}=e^{\beta}.$$

**$\exp(\beta)$ 是 $x$ 增加 1 个单位时的优势比。** 若 $\beta=0.5$，$\exp(0.5)=1.65$：每增加 1 个单位，优势估计乘以 1.65；若 $\beta=-0.3$，$\exp(-0.3)=0.74$：优势变为原来的 74%。

优势比不是概率比，也不是风险比。$\exp(\beta)=2$ 不表示「概率翻倍」；它表示优势翻倍。在低概率端，优势比与相对危险度接近；在概率接近 1 时，两者可以差很远。报告时要写清尺度。

很多人更习惯概率。概率尺度上的变化率是曲线的切线斜率。对 (4.2) 求导：

$$\frac{d\pi(x)}{dx}=\beta\pi(x)[1-\pi(x)].\tag{4.3}$$

这条公式说明：**同样的 $\beta$，在不同 $x$ 处对应的概率变化不同。** 当 $\pi=0.5$ 时斜率最大，等于 $0.25\beta$；当 $\pi=0.9$ 或 $0.1$ 时斜率只有 $0.09\beta$；当 $\pi\to 0$ 或 $1$ 时斜率趋于 0。

使 $\pi(x)=0.5$ 的 $x$ 满足 $\alpha+\beta x=0$，即

$$x=-\frac{\alpha}{\beta}.$$

这个值称为**中位有效水平**（median effective level），记作 $LD_{50}$ 或 $ED_{50}$ 的来源；它表示两种结果各有 50% 可能性的那个解释变量水平。只有 $\beta\neq0$ 时才有定义；若 $x$ 的取值范围不包含它，这个值只是模型外推，不能当作实验结论。

```html
<div class="viz" id="viz-logit" data-viz>
<div class="viz-head"><p class="viz-title">图 4.1　logistic 曲线、切线与中位有效水平</p><p class="viz-sub">原书图 4.1 的重新绘制（示意，非原书数据）。拖动截距与斜率，观察 S 形曲线如何移动、切线斜率如何随 $\pi$ 变化；虚线标出中位有效水平 $-\alpha/\beta$。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="lg-a">截距 $\alpha$ <output id="lg-a-out"></output></label><input id="lg-a" type="range" min="-6" max="2" step="0.1" value="-5"></div>
<div class="ctl"><label for="lg-b">斜率 $\beta$ <output id="lg-b-out"></output></label><input id="lg-b" type="range" min="0.1" max="2" step="0.05" value="0.5"></div>
</div><div id="lg-plot"></div>
<div class="viz-readout" id="lg-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>$\pi(x)=\operatorname{logit}^{-1}(\alpha+\beta x)$</span><span class="item"><span class="swatch" style="background:var(--series-2)"></span>$\pi=0.5$ 处的切线</span><span class="item"><span class="swatch" style="background:var(--ink-3);border-radius:50%"></span>中位有效水平</span></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-logit');
    if(!host||!window.CDAChart) return;
    function draw(){
      var a=+document.getElementById('lg-a').value;
      var b=+document.getElementById('lg-b').value;
      document.getElementById('lg-a-out').textContent=a.toFixed(1);
      document.getElementById('lg-b-out').textContent=b.toFixed(2);
      var C=window.CDAChart.Chart;
      var c=new C(document.getElementById('lg-plot'),{
        height:300,xDomain:[0,20],yDomain:[0,1],xLabel:'解释变量 x',yLabel:'P(Y = 1)',
        xTickValues:[0,5,10,15,20],yTickValues:[0,0.25,0.5,0.75,1],
        yFormat:function(v){return v.toFixed(2)}
      });
      c.setScales([0,20],[0,1]).axes();
      c.hline(0.5,{color:'var(--line-strong)',dash:'2 4',label:'π = 0.5'});
      var pts=[];
      for(var j=0;j<=240;j++){
        var x=20*j/240;
        pts.push([x,1/(1+Math.exp(-(a+b*x)))]);
      }
      c.line(pts,{color:'var(--series-1)',width:3});
      var xm=-a/b;
      if(xm>=0&&xm<=20){
        var slope=0.25*b;
        var tan=[];
        for(var k=-8;k<=8;k+=0.5){
          var xx=xm+k;
          var yy=0.5+slope*(xx-xm);
          if(xx>=0&&xx<=20&&yy>=0&&yy<=1) tan.push([xx,yy]);
        }
        c.line(tan,{color:'var(--series-2)',dash:'6 4',width:2});
        c.vline(xm,{color:'var(--ink-3)',dash:'3 4'});
        c.dots([[xm,0.5]],{color:'var(--series-2)',r:5,ring:true});
        c.label(xm,0.5,'中位有效水平',{anchor:'end',dx:-9,dy:-12,color:'var(--series-2)'});
        document.getElementById('lg-read').innerHTML='<p>$\\alpha=$ <b>'+a.toFixed(1)+'</b>，$\\beta=$ <b>'+b.toFixed(2)+'</b>；中位有效水平 $-\\alpha/\\beta=$ <b>'+xm.toFixed(2)+'</b>。</p><p>$\\pi=0.5$ 处切线斜率 $0.25\\beta=$ <b>'+slope.toFixed(3)+'</b>；$\\pi=0.9$ 处只有 $0.09\\beta=$ <b>'+(0.09*b).toFixed(3)+'</b>。$\\exp(\\beta)=$ <b>'+Math.exp(b).toFixed(3)+'</b>：x 每增加 1，优势乘以这个数。</p><p>把 $\\beta$ 调小：曲线变平，中位水平向右移；把 $\\alpha$ 调大：曲线整体左移，中位水平变小。$\\beta$ 控制「陡不陡」，$\\alpha$ 控制「在哪」。<p>';
      }else{
        document.getElementById('lg-read').innerHTML='<p>当前参数下中位有效水平 $-\\alpha/\\beta=$ <b>'+xm.toFixed(2)+'</b> 落在图外。曲线在 $[0,20]$ 上仍可画，但 $x=-\\alpha/\\beta$ 的外推没有数据支持。</p>';
      }
    }
    host.__redraw=draw;
    host.querySelectorAll('input').forEach(function(x){x.addEventListener('input',draw)});
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>
```

**观察任务。** 先保持 $\alpha=-5$，把 $\beta$ 从 0.5 调到 1.5：中位有效水平从 $-(-5)/0.5=10$ 变成 $-(-5)/1.5=3.33$，曲线更陡，同时整体左移。再保持 $\beta=0.5$，把 $\alpha$ 从 $-5$ 调到 $-2$：曲线继续左移，中位水平从 10 变成 4。**$\alpha$ 与 $\beta$ 不是「位置」和「陡度」的完全独立参数，因为位置由 $-\alpha/\beta$ 共同决定。** 这是读 logistic 输出时最常见的误解之一。

### 4.1.3 例：雌鲎是否拥有卫星鲎

继续第 3 章的鲎数据。反应变量改为

$$y=\begin{cases}1,&\text{雌鲎至少有一只卫星鲎},\\0,&\text{没有卫星鲎}.\end{cases}$$

173 只雌鲎中 111 只 $y=1$，样本比例 $111/173=0.6416$。甲壳宽度 $x$ 的范围是 21.0–33.5 cm，均值 26.30 cm，标准差 2.11 cm。

以宽度为唯一解释变量，R 的 `glm(y ~ width, family=binomial)` 给出

$$\operatorname{logit}[\hat P(Y=1)]=-12.3508+0.4972x.\tag{4.4}$$

输出摘要：

```text
            Estimate Std. Error z value Pr(>|z|)
(Intercept) -12.3508     2.6287  -4.698 2.62e-06
width         0.4972     0.1017   4.887 1.02e-06

Null deviance: 225.76  on 172  degrees of freedom
Residual deviance: 194.45  on 171  degrees of freedom
```

$\hat\beta=0.4972>0$：宽度越大，拥有卫星鲎的估计概率越高。$\exp(0.4972)=1.64$：宽度每增加 1 cm，拥有卫星鲎的估计优势乘以 1.64。这是**优势比**，不是概率比。

代入几个宽度：

| $x$ (cm) | $\operatorname{logit}$ | $\hat\pi(x)$ |
|---:|---:|---:|
| 21.0 | $-1.910$ | 0.129 |
| 26.3 | $0.726$ | 0.674 |
| 26.5 | $0.826$ | 0.695 |
| 33.5 | $4.305$ | 0.987 |

在平均宽度 26.3 cm 处，$\hat\pi=0.674$；在最大宽度 33.5 cm 处，$\hat\pi=0.987$。曲线在两端变平，符合 S 形。

中位有效水平：

$$-\frac{\hat\alpha}{\hat\beta}=-\frac{-12.3508}{0.4972}=24.84\text{ cm}.$$

在这个宽度上，模型估计拥有卫星鲎的概率为 0.50。平均宽度处的切线斜率：

$$\hat\beta\hat\pi(1-\hat\pi)=0.4972(0.674)(0.326)=0.109.$$

即在该处宽度每增加 1 cm，概率约增加 0.11。这个近似只在 $x=26.3$ 附近有效；在两端会明显高估。

**关于数据与模型的两点说明。** 第一，这里的 $y$ 是「是否至少有一只卫星鲎」，不是卫星鲎的计数；计数模型是第 3 章的泊松回归。第二，宽度与颜色、体重相关，单变量模型的 $\hat\beta$ 是**边际**效应，不是调整其他变量后的效应；4.4 节会加入颜色。

```html
<div class="viz" id="viz-crab-width" data-viz>
<div class="viz-head"><p class="viz-title">图 4.2　鲎的宽度与「是否拥有卫星鲎」：数据与 logistic 拟合</p><p class="viz-sub">原书图 4.2 与 4.3 的重新绘制；数据为原书 Crabs 数据的全部 173 只雌鲎（经 R 包 glmbb 取得，变量与书配套文件一致）。曲线与 95% 置信带由本课 R 实跑的系数与协方差矩阵重绘；点为原始 0/1 反应，已做微小抖动。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="cw-x">甲壳宽度 $x$ <output id="cw-x-out"></output> cm</label><input id="cw-x" type="range" min="21" max="33.5" step="0.1" value="26.5"></div>
</div><div id="cw-plot"></div>
<div class="viz-readout" id="cw-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>拟合曲线</span><span class="item"><span class="swatch" style="background:var(--series-1);opacity:0.2"></span>95% 置信带</span><span class="item"><span class="swatch" style="background:var(--ink-3);border-radius:50%"></span>观测（抖动）</span></div></div></div>
<script>
(function(){
  var W=[28.3,22.5,26.0,24.8,26.0,23.8,26.5,24.7,23.7,25.6,24.3,25.8,28.2,21.0,26.0,27.1,25.2,29.0,24.7,27.4,23.2,25.0,22.5,26.7,25.8,26.2,28.7,26.8,27.5,24.9,29.3,25.8,25.7,25.7,26.7,23.7,26.8,27.5,23.4,27.9,27.5,26.1,27.7,30.0,28.5,28.9,28.2,25.0,28.5,30.3,24.7,27.7,27.4,22.9,25.7,28.3,27.2,26.2,27.8,25.5,27.1,24.5,27.0,26.0,28.0,30.0,29.0,26.2,26.5,26.2,25.6,23.0,23.0,25.4,24.2,22.9,26.0,25.4,25.7,25.1,24.5,27.5,23.1,25.9,25.8,27.0,28.5,25.5,23.5,24.0,29.7,26.8,26.7,28.7,23.1,29.0,25.5,26.5,24.5,28.5,28.2,24.5,27.5,24.7,25.2,27.3,26.3,29.0,25.3,26.5,27.8,27.0,25.7,25.0,31.9,23.7,29.3,22.0,25.0,27.0,23.8,30.2,26.2,24.2,27.4,25.4,28.4,22.5,26.2,24.9,24.5,25.1,28.0,25.8,27.9,24.9,28.4,27.2,25.0,27.5,33.5,30.5,29.0,24.3,25.8,25.0,31.7,29.5,24.0,30.0,27.6,26.2,23.1,22.9,24.5,24.7,28.3,23.9,23.8,29.8,26.5,26.0,28.2,25.7,26.5,25.8,24.1,26.2,26.1,29.0,28.0,27.0,24.5];
  var Y=[1,0,1,0,1,0,0,0,0,0,0,0,1,0,1,1,1,1,0,1,1,1,1,1,1,0,1,1,0,0,1,0,0,1,1,0,0,1,0,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,0,0,0,1,1,1,1,1,1,0,0,1,1,1,0,1,0,0,1,1,0,1,0,0,0,1,0,1,0,0,0,0,1,0,0,0,0,1,0,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,0,1,1,0,1,0,1,1,1,1,0,1,1,0,1,1,1,1,1,0,1,1,1,0,1,1,1,1,1,1,1,0,0,1,1,1,1,1,1,0,0,0,0,1,0,1,0,1,1,1,1,0,1,0,0,1,1,1,0,0,0];
  var A=-12.3508177,B=0.4972306;
  var V00=6.9101575523,V01=-0.2668476097,V11=0.0103501201;
  function init(){
    var host=document.getElementById('viz-crab-width');
    if(!host||!window.CDAChart) return;
    function draw(){
      var X=+document.getElementById('cw-x').value;
      document.getElementById('cw-x-out').textContent=X.toFixed(1);
      var C=window.CDAChart.Chart;
      var c=new C(document.getElementById('cw-plot'),{
        height:320,xDomain:[21,33.5],yDomain:[-0.03,1.03],xLabel:'甲壳宽度 x (cm)',yLabel:'P(拥有卫星鲎)',
        xTickValues:[21,23,25,27,29,31,33],yTickValues:[0,0.25,0.5,0.75,1],
        yFormat:function(v){return v.toFixed(2)}
      });
      c.setScales([21,33.5],[-0.03,1.03]).axes();
      var up=[],lo=[],fit=[];
      for(var j=0;j<=250;j++){
        var x=21+12.5*j/250;
        var eta=A+B*x;
        var se=Math.sqrt(V00+2*x*V01+x*x*V11);
        var p=1/(1+Math.exp(-eta));
        fit.push([x,p]);
        up.push([x,1/(1+Math.exp(-(eta+1.96*se)))]);
        lo.push([x,1/(1+Math.exp(-(eta-1.96*se)))]);
      }
      c.band(up,lo,{color:'var(--series-1)',opacity:0.16});
      c.line(fit,{color:'var(--series-1)',width:3});
      var pts=[];
      for(var i=0;i<W.length;i++){
        var jx=(((i*37)%17)-8)*0.026;
        var jy=(((i*13)%9)-4)*0.018;
        pts.push([W[i]+jx,Y[i]+jy]);
      }
      c.dots(pts,{color:'var(--ink-3)',r:2.1,ring:false});
      var etaX=A+B*X, pX=1/(1+Math.exp(-etaX));
      c.vline(X,{color:'var(--line-strong)',dash:'3 4'});
      c.dots([[X,pX]],{color:'var(--series-2)',r:5,ring:true});
      var odds=pX/(1-pX);
      var slope=B*pX*(1-pX);
      var ss=W.filter(function(w){return Math.abs(w-X)<0.051;}).length;
      var sy=0;
      for(var q=0;q<W.length;q++) if(Math.abs(W[q]-X)<0.051) sy+=Y[q];
      document.getElementById('cw-read').innerHTML='<p>$x=$ <b>'+X.toFixed(1)+'</b> cm：$\\hat\\pi=$ <b>'+pX.toFixed(4)+'</b>，估计优势 $=$ <b>'+odds.toFixed(3)+'</b>。</p><p>该处切线斜率 $\\hat\\beta\\hat\\pi(1-\\hat\\pi)=$ <b>'+slope.toFixed(4)+'</b>：宽度每增加 1 cm，概率约增加 '+slope.toFixed(3)+'。$\\exp(\\hat\\beta)=$ <b>'+Math.exp(B).toFixed(3)+'</b>。</p><p>附近（±0.05 cm）有 '+ss+' 个观测，其中 '+sy+' 个 $y=1$，样本比例 '+(ss? (sy/ss).toFixed(3):'—')+'，标准误 0.192；模型拟合 0.695，响应尺度标准误约 0.040。模型借用了整条曲线的信息，所以更平滑，但它的标准误依赖模型假设。</p>';
    }
    host.__redraw=draw;
    host.querySelectorAll('input').forEach(function(x){x.addEventListener('input',draw)});
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>
```

**观察任务。** 把宽度拖到 21 cm：$\hat\pi\approx0.129$，置信带较宽；拖到 33.5 cm：$\hat\pi\approx0.987$，置信带在概率尺度上又变窄。**置信带在概率尺度上不是等宽的**，因为 logit 尺度上的对称区间经反函数变换后不对称。再看 $x=26.5$：拟合 0.695，而同一宽度的 6 只鲎中只有 4 只 $y=1$。模型没有必要「穿过」每一个局部比例；它用整条曲线估计趋势。

### 4.1.4 病例对照研究与截距

在病例对照研究中，研究者按 $Y$ 抽样本：病例与对照的数目是人为固定的，样本中 $Y=1$ 的比例不等于总体患病率。这时 logistic 模型的**截距 $\alpha$ 会有偏**，但斜率 $\beta$ 仍可一致估计。原因是抽样只改变 $P(Y=1)$ 的先验比例，而 logit 中的常数项正好吸收这个比例；$\beta$ 反映的是 $x$ 与 $Y$ 的条件关联，不受「按 $Y$ 抽样」影响。

因此：

- 病例对照数据可以解释 $\exp(\beta)$ 为优势比；
- 不能把拟合的 $\hat\pi(x)$ 当作总体患病率；
- 若要知道绝对风险，需要额外信息（总体患病率或抽样比例）来校正截距。

本书不在第 4 章展开抽样设计，但这个区别在流行病学应用中很关键。

### 4.1.5 正态解释变量为什么常给出 logistic 形状

假设在 $Y=1$ 与 $Y=0$ 两类中，某个潜在连续变量 $X$ 分别服从等方差正态分布：

$$X\mid Y=1\sim N(\mu_1,\sigma^2),\qquad X\mid Y=0\sim N(\mu_0,\sigma^2).$$

由 Bayes 公式，

$$
\log\frac{P(Y=1\mid x)}{P(Y=0\mid x)}
=\log\frac{\pi_1}{\pi_0}+\frac{\mu_1-\mu_0}{\sigma^2}x
+\frac{\mu_0^2-\mu_1^2}{2\sigma^2}.
$$

这正是 $x$ 的线性 logit。因此，**当解释变量在两类中近似正态且方差相同时，logistic 回归不是随意选的，而是 Bayes 分类器的自然结果。** 这也解释了为什么 logistic 回归在许多生物医学数据上「看起来合适」：它对应一个潜在的线性判别结构。

反过来，若两类方差相差很大，logit 会出现二次项；若分布严重偏斜，线性 logit 可能只是近似。第 4 章不展开诊断，但读者应知道「S 形」不是万能拟合。

---

## 4.2 统计推断

### 4.2.1 Wald 检验与 Wald 区间

对单个系数 $\beta$，Wald 统计量是

$$z=\frac{\hat\beta}{SE(\hat\beta)},$$

大样本下近似标准正态；$z^2$ 近似 $\chi^2_1$。$100(1-\alpha)\%$ Wald 区间是

$$\hat\beta\pm z_{1-\alpha/2}SE(\hat\beta).$$

对鲎宽度模型，$\hat\beta=0.4972$，$SE=0.1017$：

$$z=\frac{0.4972}{0.1017}=4.887,\qquad z^2=23.89,$$

P 值约 $1.0\times10^{-6}$。Wald 95% CI：

$$0.4972\pm1.96(0.1017)=(0.298,0.697).$$

指数化得到优势比的区间：

$$(e^{0.298},e^{0.697})=(1.36,2.03).$$

解释：宽度每增加 1 cm，拥有卫星鲎的优势估计至少增加 36%，至多翻倍。区间不包含 1，与检验结论一致。

**Wald 区间的局限。** 它假设 $\hat\beta$ 的抽样分布对称且近似正态。当 $|\beta|$ 很大、样本小、或事件数很少时，似然函数不对称，Wald 区间可能覆盖不足，甚至给出荒谬的下界。此时应使用轮廓似然区间。

### 4.2.2 似然比检验与轮廓似然区间

似然比统计量比较完整模型与令 $H_0$ 成立后的简化模型：

$$2(L_1-L_0)=D_0-D_1,$$

其中 $D_0$ 是空模型偏差，$D_1$ 是完整模型残差偏差。对宽度模型：

$$D_0-D_1=225.76-194.45=31.31,$$

$df=1$，P $=2.2\times10^{-8}$。这个 P 值比 Wald 的 $1.0\times10^{-6}$ 更小，因为似然比使用了整个似然函数，而不是只在 $\hat\beta$ 处的曲率。

轮廓似然区间不是「$\hat\beta\pm1.96SE$」，而是找所有使似然比检验不拒绝的 $\beta$ 值：

$$\{\beta:2[L(\hat\beta)-L(\beta)]\le\chi^2_{1,0.95}\}.$$

R 的 `confint(fit)` 给出

$$(0.3084,0.7090).$$

指数化：

$$(e^{0.3084},e^{0.7090})=(1.36,2.03).$$

与 Wald 区间很接近，但略向右侧偏移，反映似然函数的轻微不对称。样本更大时两者趋于一致。

**三种检验的分工。** Wald 只需 $\hat\beta$ 与 $SE$，计算最方便；似然比需要拟合两个模型，但在小样本与强效应下更可靠；得分检验只需在 $H_0$ 下拟合一个模型，常用于列联表的独立性检验（第 2 章的 Pearson 卡方就是得分检验的特例）。三者在大样本下渐近等价，报告时应说明用的是哪一种。

### 4.2.3 拟合概率与置信区间

软件可以给出每个观测的拟合概率

$$\hat\pi_i=\frac{\exp(\hat\alpha+\hat\beta x_i)}{1+\exp(\hat\alpha+\hat\beta x_i)}.$$

在 $x=26.5$ 处，$\hat\pi=0.69546$。它的标准误不能直接把 $\operatorname{logit}$ 尺度的 SE 拿来用；要用 delta 法：

$$SE(\hat\pi)\approx \hat\pi(1-\hat\pi)SE(\hat\eta).$$

本课 R 输出 $\operatorname{logit}$ 尺度 $SE=0.1887$，于是

$$SE(\hat\pi)\approx0.6955(0.3045)(0.1887)=0.0400.$$

95% CI（在 logit 尺度上构造再变换）：

$$\operatorname{logit}^{-1}(0.8258\pm1.96(0.1887))=(0.612,0.768).$$

同一宽度 $x=26.5$ 有 6 只鲎，其中 4 只 $y=1$，样本比例 $0.667$，标准误

$$\sqrt{\frac{0.667(0.333)}{6}}=0.192.$$

**模型标准误 0.040 远小于样本比例标准误 0.192。** 这不是因为模型「更准」，而是因为它借用了整条曲线的形状：模型假设 logit 线性，从而把邻近宽度的信息也用来估计这个点。若模型设定错误，这个 0.040 会低估真实不确定性。样本比例不依赖曲线形状，但只用了 6 个观测。两者回答的是不同问题：

- 样本比例：这个宽度上的局部频率，模型自由；
- 模型拟合：在「logit 线性」假设下，这个宽度的概率估计。

报告时应同时给出模型假设与样本量，不能只报一个很小的 SE。

### 4.2.4 偏差与模型拟合

宽度模型的残差偏差 $D=194.45$，$df=171$。对**未分组二元数据**，残差偏差的零分布不是 $\chi^2_{171}$，不能直接用 $P=P(\chi^2_{171}>194.45)$ 做拟合优度检验。原因是每个观测的 $y_i$ 只有 0 或 1，饱和模型可以完全拟合每个点，偏差只反映模型与 0/1 数据的差异，渐近分布退化。

偏差的正确用途是**比较嵌套模型**：

$$D_{\text{简化}}-D_{\text{完整}}\overset{H_0}{\sim}\chi^2_{df_{\text{差}}}.$$

例如，检验宽度是否有影响，就是 $D_0-D_1=225.76-194.45=31.31$，$df=1$。这个用法不需要「每组有足够多的成功与失败」。

若数据是分组的（每个协变量组合有 $n_i$ 次试验，记录成功数 $y_i$），残差偏差才近似 $\chi^2$，但要求每组的 $n_i$ 不太小。第 3 章已讨论过这个条件，本章不再重复。

---

## 4.3 分类解释变量

### 4.3.1 指示变量与参照组

分类解释变量不能直接作为一个数值进入模型，除非它是有序且等距的。标准做法是选一个**参照组**（reference level），为其余每个类别设一个 0/1 指示变量。

以表 4.2 的大麻使用数据为例。反应是「过去一年是否使用过大麻」，解释变量是性别与种族：

| 种族 | 性别 | 使用 $y=1$ | 未使用 $y=0$ | 总数 | 比例 |
|---|---|---:|---:|---:|---:|
| 白人 | 女 | 420 | 620 | 1040 | 0.404 |
| 白人 | 男 | 483 | 579 | 1062 | 0.455 |
| 其他 | 女 | 25 | 55 | 80 | 0.313 |
| 其他 | 男 | 32 | 62 | 94 | 0.340 |

以「其他种族、女性」为参照，设

$$g=\begin{cases}1,&\text{男性}\\0,&\text{女性}\end{cases},\qquad
r=\begin{cases}1,&\text{白人}\\0,&\text{其他}\end{cases}.$$

模型为

$$\operatorname{logit}[\pi(g,r)]=\alpha+\beta_1g+\beta_2r.$$

R 输出：

```text
            Estimate Std. Error z value Pr(>|z|)
(Intercept) -0.83035    0.16854  -4.927 8.37e-07
gendermale   0.20261    0.08519   2.378  0.01739
racewhite    0.44374    0.16766   2.647  0.00813

Null deviance: 12.7528  on 3  degrees of freedom
Residual deviance: 0.0580  on 1  degrees of freedom
```

预测方程：

$$\operatorname{logit}[\hat\pi]=-0.8304+0.2026g+0.4437r.$$

解释：

- 在控制种族后，男性使用大麻的估计优势是女性的 $\exp(0.2026)=1.225$ 倍（95% CI 约 1.04–1.45；P $=0.017$）。
- 在控制性别后，白人使用大麻的估计优势是其他种族的 $\exp(0.4437)=1.559$ 倍（P $=0.008$）。
- 截距 $-0.8304$ 是参照组（其他种族女性）的 logit；对应概率 $\operatorname{logit}^{-1}(-0.8304)=0.304$，接近该格的样本比例 $25/80=0.3125$。

**条件优势比。** 这里的 $\exp(\beta_1)$ 是「在种族相同的两个人之间」的性别优势比；它不是把两个性别的边际比例直接相除。若把表 4.2 压缩成性别×使用的 2×2 表，得到的边际优势比会与 1.225 略有不同，因为种族分布在不同性别间不完全相同。第 2 章的 Simpson 悖论就是这种差别的极端情形。

### 4.3.2 因子编码与方差分析表

R 中若把 `race` 与 `gender` 声明为 `factor()`，`glm` 会自动使用第一个水平为参照，并输出 `gendermale`、`racewhite` 这样的系数名。参照组的选择不改变模型拟合、偏差或预测值，只改变系数的含义与标准误；**报告时必须写清参照组**。

对多分类变量，例如颜色四类，需要三个指示变量：

$$\operatorname{logit}[\pi]=\alpha+\beta_1x+\beta_2c_2+\beta_3c_3+\beta_4c_4,$$

其中 $c_2,c_3,c_4$ 分别表示第 2、3、4 类，参照组是第 1 类。每个 $\beta_j$ 是第 $j$ 类相对第 1 类的 log 优势比（在固定其他变量时）。任意两类 $j$ 与 $k$ 的比较是 $\beta_j-\beta_k$；其指数是条件优势比。

检验「颜色是否有影响」是联合检验

$$H_0:\beta_2=\beta_3=\beta_4=0.$$

用偏差差：完整模型与去掉颜色的简化模型的偏差之差，$df=3$。这就是「方差分析表」式的整体检验；R 的 `car::Anova(fit)` 或 `drop1(fit, test="LRT")` 可以给出。

### 4.3.3 分组数据的拟合与偏差

4.3.1 的模型用的是**分组数据**：每个种族×性别组合一行，成功数 `yes`、失败数 `no`，用 `glm(yes/n ~ g + r, weights=n, family=binomial)` 拟合。分组与未分组（每个受试者一行，$y=0/1$）给出的系数与标准误相同，因为二项似然只依赖每组的成功数与样本量；但**偏差不同**，原因在 4.3.4 解释。

本模型的残差偏差 $0.058$，$df=1$。这个值很小，说明「性别 + 种族」两个主效应已经解释了四格中的几乎全部结构；若加入性别×种族交互项，模型会饱和，残差偏差为 0，$df=0$。$0.058$ 相对于 $\chi^2_1$ 的 P 值约 0.81，没有交互作用的证据。但要注意：这里只有 4 个格，$df=1$ 的检验功效很低，不能把「不显著」当作「交互作用不存在」的强证据。

### 4.3.4 分组与未分组的偏差为什么不同

设某组有 $n_i$ 次试验、$y_i$ 次成功，模型给该组同一个拟合概率 $\hat\pi_i$。

- **未分组**：每个个体是一个伯努利观测，饱和模型对每个个体拟合 $p=0$ 或 $1$，对数似然为 0；偏差是
$$D_U=2\sum_i\left[y_i\log\frac{1}{\hat\pi_i}+(n_i-y_i)\log\frac{1}{1-\hat\pi_i}\right].$$
- **分组**：把该组视为一个二项观测，饱和模型拟合 $p=y_i/n_i$；偏差是
$$D_G=2\sum_i\left[y_i\log\frac{y_i/n_i}{\hat\pi_i}+(n_i-y_i)\log\frac{(n_i-y_i)/n_i}{1-\hat\pi_i}\right].$$

两者之差是

$$D_U-D_G=-2\sum_i\left[y_i\log\frac{y_i}{n_i}+(n_i-y_i)\log\frac{n_i-y_i}{n_i}\right],$$

即组内比例的经验熵项。以表 4.5 的缓解数据为例，未分组偏差 $26.073$（$df=25$），分组偏差 $15.662$（$df=12$），差 $10.411$，正好等于这个组内项。**系数相同、拟合概率相同，但偏差与自由度不同**：分组偏差只衡量组间拟合不足，未分组偏差还包含组内 0/1 变异。报告偏差时必须说明数据形式，不能把两个数直接比较。

---

## 4.4 多元 logistic 回归

### 4.4.1 宽度与颜色：平行曲线

在宽度之外加入颜色。颜色有四类：1=中浅、2=中、3=中深、4=深。先把它当作名义因子，设三个指示变量 $c_2,c_3,c_4$，参照组为颜色 1：

$$\operatorname{logit}[\pi(x,c)]=\alpha+\beta_1x+\beta_2c_2+\beta_3c_3+\beta_4c_4.\tag{4.5}$$

R 输出（`glm(y ~ width + factor(color), family=binomial)`）：

```text
                     Estimate Std. Error z value Pr(>|z|)
(Intercept)         -11.38519    2.87346  -3.962 7.43e-05
width                 0.46796    0.10554   4.434 9.26e-06
color2_medium         0.07242    0.73989   0.098    0.922
color3_medium_dark   -0.22380    0.77708  -0.288    0.773
color4_dark          -1.32992    0.85252  -1.560    0.119

Residual deviance: 187.46  on 168  degrees of freedom
```

预测方程：

$$\operatorname{logit}[\hat\pi]=-11.385+0.468x+0.072c_2-0.224c_3-1.330c_4.$$

对颜色 1（中浅）：

$$\operatorname{logit}[\hat\pi]=-11.385+0.468x.$$

对颜色 4（深）：

$$\operatorname{logit}[\hat\pi]=(-11.385-1.330)+0.468x=-12.715+0.468x.$$

**四条曲线的斜率相同，只是截距不同。** 因此它们在水平方向上互相平移，永不相交。这是「无交互作用」的直接含义：宽度每增加 1 cm，四种颜色的优势都乘以 $\exp(0.468)=1.60$。

在平均宽度 26.3 cm 处：

- 颜色 1：$\hat\pi=0.715$；
- 颜色 4：$\hat\pi=0.399$。

颜色 1 与颜色 4 的 logit 差是 $0-(-1.330)=1.330$，优势比

$$\exp(1.330)=3.78\approx3.8.$$

在任意固定宽度上，中浅色鲎拥有卫星鲎的估计优势是深色鲎的约 3.8 倍。用概率验证：颜色 4 的优势 $0.399/0.601=0.664$，颜色 1 的优势 $0.715/0.285=2.509$，比值 $2.509/0.664=3.78$。

**注意颜色系数的标准误很大**（0.74–0.85），因为颜色 1 只有 12 只，颜色 4 只有 22 只。单个系数的 Wald 检验不显著（颜色 4 的 P $=0.119$），不代表颜色整体不重要；联合检验见 4.4.2。

```html
<div class="viz" id="viz-crab-color" data-viz>
<div class="viz-head"><p class="viz-title">图 4.3　宽度与颜色：因子、定量与二元三种模型的曲线</p><p class="viz-sub">原书图 4.4 的重新绘制；数据为原书 Crabs 数据的 173 只雌鲎。曲线由本课 R 实跑的三种模型重绘：颜色因子（四条平行曲线）、颜色得分 1–4（四条平行曲线）、深色指示变量（两条曲线）。切换模型与宽度，比较同一只鲎在不同模型下的估计概率。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="cc-model">颜色编码</label><select id="cc-model"><option value="factor">因子（4 类）</option><option value="quant">定量得分 1–4</option><option value="binary">深色 vs 较浅</option></select></div>
<div class="ctl"><label for="cc-w">甲壳宽度 $x$ <output id="cc-w-out"></output> cm</label><input id="cc-w" type="range" min="21" max="33.5" step="0.1" value="26.3"></div>
</div><div id="cc-plot"></div>
<div class="viz-readout" id="cc-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>颜色 1</span><span class="item"><span class="swatch" style="background:var(--series-2)"></span>颜色 2</span><span class="item"><span class="swatch" style="background:var(--series-3)"></span>颜色 3</span><span class="item"><span class="swatch" style="background:var(--series-4)"></span>颜色 4</span></div></div></div>
<script>
(function(){
  var W=[28.3,22.5,26.0,24.8,26.0,23.8,26.5,24.7,23.7,25.6,24.3,25.8,28.2,21.0,26.0,27.1,25.2,29.0,24.7,27.4,23.2,25.0,22.5,26.7,25.8,26.2,28.7,26.8,27.5,24.9,29.3,25.8,25.7,25.7,26.7,23.7,26.8,27.5,23.4,27.9,27.5,26.1,27.7,30.0,28.5,28.9,28.2,25.0,28.5,30.3,24.7,27.7,27.4,22.9,25.7,28.3,27.2,26.2,27.8,25.5,27.1,24.5,27.0,26.0,28.0,30.0,29.0,26.2,26.5,26.2,25.6,23.0,23.0,25.4,24.2,22.9,26.0,25.4,25.7,25.1,24.5,27.5,23.1,25.9,25.8,27.0,28.5,25.5,23.5,24.0,29.7,26.8,26.7,28.7,23.1,29.0,25.5,26.5,24.5,28.5,28.2,24.5,27.5,24.7,25.2,27.3,26.3,29.0,25.3,26.5,27.8,27.0,25.7,25.0,31.9,23.7,29.3,22.0,25.0,27.0,23.8,30.2,26.2,24.2,27.4,25.4,28.4,22.5,26.2,24.9,24.5,25.1,28.0,25.8,27.9,24.9,28.4,27.2,25.0,27.5,33.5,30.5,29.0,24.3,25.8,25.0,31.7,29.5,24.0,30.0,27.6,26.2,23.1,22.9,24.5,24.7,28.3,23.9,23.8,29.8,26.5,26.0,28.2,25.7,26.5,25.8,24.1,26.2,26.1,29.0,28.0,27.0,24.5];
  var Y=[1,0,1,0,1,0,0,0,0,0,0,0,1,0,1,1,1,1,0,1,1,1,1,1,1,0,1,1,0,0,1,0,0,1,1,0,0,1,0,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,0,0,0,1,1,1,1,1,1,0,0,1,1,1,0,1,0,0,1,1,0,1,0,0,0,1,0,1,0,0,0,0,1,0,0,0,0,1,0,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,0,1,1,0,1,0,1,1,1,1,0,1,1,0,1,1,1,1,1,0,1,1,1,0,1,1,1,1,1,1,1,0,0,1,1,1,1,1,1,0,0,0,0,1,0,1,0,1,1,1,1,0,1,0,0,1,1,1,0,0,0];
  var C=[4,1,3,1,1,4,3,1,4,1,1,4,4,2,4,3,4,4,2,4,4,3,4,1,2,2,4,4,2,4,3,3,4,4,4,2,4,4,2,4,1,3,3,4,1,1,4,4,4,4,2,4,3,4,4,4,4,1,4,2,1,1,1,4,4,4,4,4,4,4,1,1,1,4,1,4,1,4,1,4,1,2,1,1,4,2,4,2,2,4,4,4,2,4,1,4,1,1,1,1,4,4,4,4,4,1,4,4,4,4,4,4,1,4,4,2,2,1,4,1,1,3,1,4,4,4,1,2,4,4,3,4,4,2,4,4,4,1,4,4,4,4,1,4,4,2,4,4,1,4,4,4,4,4,2,4,4,4,1,1,4,4,4,2,4,4,1,1,1,1,3,2,4];
  var COL=['var(--series-1)','var(--series-2)','var(--series-3)','var(--series-4)'];
  var NAMES=['1 中浅','2 中','3 中深','4 深'];
  var A_F=-11.38519, B_F=0.46796;
  var CF=[0.07242,-0.22380,-1.32992];
  var A_Q=-10.07080, B_Q=0.45830, C_Q=-0.50900;
  var A_B=-11.67903, B_B=0.47822, C_B=-1.30051;
  function init(){
    var host=document.getElementById('viz-crab-color');
    if(!host||!window.CDAChart) return;
    function draw(){
      var model=document.getElementById('cc-model').value;
      var X=+document.getElementById('cc-w').value;
      document.getElementById('cc-w-out').textContent=X.toFixed(1);
      var Cc=window.CDAChart.Chart;
      var c=new Cc(document.getElementById('cc-plot'),{
        height:330,xDomain:[21,33.5],yDomain:[-0.03,1.03],xLabel:'甲壳宽度 x (cm)',yLabel:'P(拥有卫星鲎)',
        xTickValues:[21,23,25,27,29,31,33],yTickValues:[0,0.25,0.5,0.75,1],
        yFormat:function(v){return v.toFixed(2)}
      });
      c.setScales([21,33.5],[-0.03,1.03]).axes();
      // jittered observations, colored by category
      for(var i=0;i<W.length;i++){
        var jx=(((i*37)%17)-8)*0.024;
        var jy=(((i*13)%9)-4)*0.017;
        c.dots([[W[i]+jx,Y[i]+jy]],{color:COL[C[i]-1],r:1.9,ring:false});
      }
      function curve(a,b,color,width,dash){
        var pts=[];
        for(var j=0;j<=220;j++){
          var x=21+12.5*j/220;
          pts.push([x,1/(1+Math.exp(-(a+b*x)))]);
        }
        c.line(pts,{color:color,width:width||2.5,dash:dash||null});
      }
      var probs=[];
      if(model==='factor'){
        curve(A_F,B_F,COL[0],3);
        for(var k=1;k<=3;k++){
          curve(A_F+CF[k-1],B_F,COL[k],3);
        }
        for(var q=0;q<4;q++){
          var eta=A_F+B_F*X+(q===0?0:CF[q-1]);
          probs.push(1/(1+Math.exp(-eta)));
        }
      }else if(model==='quant'){
        for(var q2=0;q2<4;q2++){
          var aq=A_Q+C_Q*(q2+1);
          curve(aq,B_Q,COL[q2],3);
          probs.push(1/(1+Math.exp(-(aq+B_Q*X))));
        }
      }else{
        curve(A_B,B_B,COL[0],3);
        curve(A_B+C_B,B_B,COL[3],3);
        probs.push(1/(1+Math.exp(-(A_B+B_B*X))));
        probs.push(1/(1+Math.exp(-(A_B+C_B+B_B*X))));
      }
      c.vline(X,{color:'var(--line-strong)',dash:'3 4'});
      var txt='<p>$x=$ <b>'+X.toFixed(1)+'</b> cm，'+ (model==='factor'?'颜色因子模型':model==='quant'?'颜色得分 1–4 模型':'深色指示变量模型')+' 的估计概率：</p><ul>';
      if(model==='binary'){
        txt+='<li>较浅色（颜色 1–3）：<b>'+probs[0].toFixed(3)+'</b></li><li>深色（颜色 4）：<b>'+probs[1].toFixed(3)+'</b></li>';
      }else{
        for(var q3=0;q3<4;q3++) txt+='<li>'+NAMES[q3]+'：<b>'+probs[q3].toFixed(3)+'</b></li>';
      }
      txt+='</ul>';
      if(model==='factor'){
        txt+='<p>四条曲线斜率都是 0.468，只有截距不同，所以互相平行。颜色 1 与颜色 4 的 logit 差 1.330，优势比 $\\exp(1.330)=3.78$。</p>';
      }else if(model==='quant'){
        txt+='<p>颜色每加深一个类别，优势乘以 $\\exp(-0.509)=0.60$；相邻曲线在水平方向平移约 $0.509/0.458=1.11$ cm。</p>';
      }else{
        txt+='<p>深色相对较浅色的优势比 $\\exp(-1.3005)=0.272$；两条曲线平行，因为模型仍假设无交互。</p>';
      }
      document.getElementById('cc-read').innerHTML=txt;
    }
    host.__redraw=draw;
    host.querySelectorAll('input,select').forEach(function(x){x.addEventListener('input',draw);x.addEventListener('change',draw)});
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>
```

**观察任务。** 切到「定量得分 1–4」：四条曲线的间距变得均匀（因为假设颜色等距），而因子模型的间距（0、0.07、−0.22、−1.33）明显不等。切到「深色 vs 较浅」：只剩两条曲线，颜色 1–3 被合并。三种模型在 $x=26.3$ 处给出的颜色 4 概率都约 0.40，但对颜色 2、3 的拟合不同。**模型越简单，参数越少、功效越高，但可能把不同的颜色错并在一起。** 4.4.3 会用似然比检验比较这三个模型。

### 4.4.2 模型比较：颜色是否需要

检验颜色是否对模型有贡献：

$$H_0:\beta_2=\beta_3=\beta_4=0.$$

比较完整模型 (4.5) 与去掉颜色的宽度模型：

$$D_{\text{宽}}-D_{\text{宽+色}}=194.45-187.46=6.99,\qquad df=3.$$

P 值：

$$P(\chi^2_3>6.99)=0.072.$$

只有轻微证据（P $=0.07$），不是强证据。这与单个颜色系数不显著一致，但联合检验的 P 值更小，因为三个系数一起提供了信息。

**报告时的措辞。** 不要说「颜色没有影响」；应说「在控制宽度后，颜色效应的证据较弱（LR $\chi^2_3=6.99$，P $=0.07$），但考虑到颜色 4 的估计概率明显较低，且样本量小，保留颜色作为协变量是稳妥的」。P $=0.07$ 不是「证明无效应」，也不是「证明有效应」。

### 4.4.3 颜色作为定量或二元变量

颜色是有序的（中浅→深）。若假设颜色各类别在 logit 尺度上等距，可以用得分 $c=1,2,3,4$：

$$\operatorname{logit}[\pi]=\alpha+\beta_1x+\beta_2c.\tag{4.6}$$

拟合：

$$\operatorname{logit}[\hat\pi]=-10.0708+0.4583x-0.5090c.$$

颜色系数 $-0.5090$：在固定宽度下，颜色每加深一个类别，拥有卫星鲎的估计优势乘以 $\exp(-0.509)=0.60$。三类的累计效应：$\exp[3(-0.509)]=0.217$，即深色（$c=4$）相对中浅（$c=1$）的优势约为 22%。

残差偏差 $189.12$，$df=170$。与因子模型比较：

$$D_{\text{定量}}-D_{\text{因子}}=189.12-187.46=1.66,\qquad df=2,$$

P $=0.435$。没有证据表明颜色效应偏离线性趋势。定量模型更简单（少 2 个参数），解释更直接，检验功效更高；代价是若真实关系非线性，它会拟合不足。这里 P 值较大，定量模型看来足够。

再考虑二元合并：设 $c_4=1$ 表示颜色 4（深），0 表示颜色 1–3：

$$\operatorname{logit}[\pi]=\alpha+\beta_1x+\beta_2c_4.$$

拟合：

$$\operatorname{logit}[\hat\pi]=-11.6790+0.4782x-1.3005c_4.$$

深色相对较浅色的优势比 $\exp(-1.3005)=0.272$。残差偏差 $187.96$，$df=170$；与因子模型比较：

$$D_{\text{二元}}-D_{\text{因子}}=187.96-187.46=0.50,\qquad df=2,$$

P $=0.778$。二元模型也足够。

**三种模型的选择不是「哪个 P 值大就选哪个」。** 因子模型最灵活但参数多、标准误大；定量模型假设等距；二元模型把颜色 1–3 合并。若研究问题是「深色是否不同」，二元模型最直接；若关心颜色深浅的渐变，定量模型更合适；若颜色类别之间可能有非单调模式，因子模型更稳妥。**模型选择应由问题与设计决定，P 值只是证据之一。**

### 4.4.4 交互作用：曲线是否会相交

前面的模型都假设宽度与颜色无交互：四条曲线平行。若允许交互，模型为

$$\operatorname{logit}[\pi]=\alpha+\beta_1x+\beta_2c_4+\beta_3x c_4.$$

拟合：

$$\operatorname{logit}[\hat\pi]=-12.8117+0.5222x+6.9578c_4-0.3217x c_4.$$

对深色（$c_4=1$）：

$$\operatorname{logit}[\hat\pi]=(-12.8117+6.9578)+(0.5222-0.3217)x=-5.854+0.200x.$$

对较浅色（$c_4=0$）：

$$\operatorname{logit}[\hat\pi]=-12.812+0.522x.$$

两条曲线在

$$-5.854+0.200x=-12.812+0.522x
\Longrightarrow x=\frac{6.958}{0.322}=21.63\text{ cm}$$

处相交。样本宽度范围是 21.0–33.5 cm，交点几乎在最小值处；在几乎整个范围内，较浅色鲎的估计概率更高。

交互项的似然比检验：

$$D_{\text{无交互}}-D_{\text{交互}}=187.96-186.79=1.17,\qquad df=1,$$

P $=0.279$。没有强证据支持交互。但注意：深色组只有 22 只，$c_4$ 主效应的 SE 是 $7.318$（估计 $6.958$），交互项的 SE 是 $0.286$（估计 $-0.322$），检验功效低。**「不显著」不等于「交互不存在」；在小组中，缺乏证据与证据缺乏要分清。**

### 4.4.5 效应为什么依赖模型中的其他变量

在普通线性回归中，若加入一个与 $x_1$ 不相关的 $x_2$，$x_1$ 的系数不变。logistic 回归没有这个性质：加入 $x_2$ 后，$x_1$ 的系数通常会变，即使 $x_1$ 与 $x_2$ 在样本中不相关。

原因是 logit 链接是非线性的，模型是**条件**优势的模型。$x_1$ 的系数描述的是「在其他变量固定时」的优势比；改变模型中的其他变量，就是在改变「固定」的内容。若 $x_2$ 与 $Y$ 有关，即使它与 $x_1$ 独立，加入它也会改变 $x_1$ 的条件效应。这与第 2 章的 Simpson 悖论同源：边际优势比与条件优势比可以不同。

**实践含义：**

- 不能把不同模型中的系数直接相减来「分解」效应；
- 报告「调整后」的 OR 时，要列出调整了哪些变量；
- 若研究问题是边际效应，应使用边际模型或标准化方法（4.5 节），而不是把条件 OR 当作边际 OR；
- 比较不同研究的 OR 时，要确认调整变量集合相同。

---

## 4.5 总结效应

### 4.5.1 概率尺度

优势比在数学上方便，但很多读者更懂概率。一种简单的总结是：把其他变量固定在样本均值，报告 $x_j$ 在最小值与最大值处的拟合概率，或两者的差。

对宽度 + 深色指示变量的模型

$$\operatorname{logit}[\hat\pi]=-11.679+0.478x-1.300c_4,$$

在平均宽度 26.3 cm 处：

- $c_4=1$（深色）：$\hat\pi=0.40063$；
- $c_4=0$（较浅）：$\hat\pi=0.71047$。

颜色效应在概率尺度上是 $0.710-0.401=0.310$。这个数比 OR $=0.272$ 更容易向非统计读者解释，但它依赖于「宽度固定在均值」这个条件。

宽度的效应：把 $c_4$ 固定在其均值 $0.127$，在宽度的最小值、四分位数、最大值处计算：

| 宽度分位 | $x$ (cm) | $\hat\pi$ |
|---|---:|---:|
| 最小 | 21.0 | 0.14164 |
| 25% | 24.9 | 0.51583 |
| 50% | 26.1 | 0.65412 |
| 75% | 27.7 | 0.80256 |
| 最大 | 33.5 | 0.98487 |

全距变化 $0.985-0.142=0.843$；四分位距变化 $0.803-0.516=0.287$。**全距变化很大，但它依赖极端值；四分位距变化更稳健，描述中间 50% 的样本。** 报告时两者都可以给，但要说明用的是哪一个。

**注意表 4.3 的一个细节。** 书中在计算分位数概率时，把 $c_4$ 固定在其均值 $0.127$，不是固定在 0。若固定在 0，概率会更高（例如最小值处 0.163 而不是 0.142）。这个选择影响数值，但不影响「宽度效应很强」的结论。报告时要写清其他变量的取值。

### 4.5.2 边际效应与平均边际效应

对连续变量 $x_j$，在给定其他变量时，概率的瞬时变化率是

$$\frac{\partial\pi}{\partial x_j}=\beta_j\pi(1-\pi).$$

在 $\pi=0.5$ 处，这个值是 $0.25\beta_j$。对宽度模型，$\beta_1=0.478$，所以在 $\pi=0.5$ 处每厘米约增加 $0.120$。

但样本中 $\pi$ 不等于 0.5。**平均边际效应**（average marginal effect, AME）在 $n$ 个观测处平均这个斜率：

$$\text{AME}_j=\frac{1}{n}\sum_{i=1}^n\hat\beta_j\hat\pi_i(1-\hat\pi_i).$$

对宽度，R 的 `mfx::logitmfx(fit, atmean=FALSE)` 给出

$$\text{AME}_{\text{width}}=0.08748,\qquad SE=0.02447.$$

解释：在 173 个观测的宽度上，宽度每增加 1 cm，拥有卫星鲎的估计概率平均增加 0.087，调整颜色。

对二元变量 $c_4$，不能直接用导数；应计算**离散变化**：

$$\text{AME}_{c_4}=\frac{1}{n}\sum_{i=1}^n[\hat\pi_i(c_4=1)-\hat\pi_i(c_4=0)].$$

`mfx` 给出 $-0.26142$，$SE=0.10569$。解释：在同样的宽度分布下，深色鲎的估计概率平均比浅色低 0.261。

本课手写的连续导数版本给出 $-0.23791$，与离散变化 $-0.26142$ 不同；**对二元变量，应该用离散变化，而不是把 0/1 当成连续变量求导。** 这是 `mfx` 输出中「dF/dx is for discrete change」提示的含义。

**关于标准误的一个问题记录。** 本课手写的 delta 法对宽度的 AME 给出 $SE=0.01465$，而 `mfx` 给出 $0.02447$；点估计完全相同。检查 `mfx` 源码可见其梯度公式与直接 delta 法不同（符号与平均方式），本课不把 `mfx` 的 SE 当作「正确答案」，而是如实记录两者差异。若论文要报告 AME 的 SE，应说明用的是哪个软件、哪个版本；更稳妥的做法是用 bootstrap 复核。

### 4.5.3 标准化系数

当多个定量解释变量的单位不同，直接比较 $\hat\beta_j$ 的大小没有意义。**标准化系数**把每个 $x_j$ 除以它的样本标准差：

$$x_j^{*}=\frac{x_j-\bar x_j}{s_{x_j}}.$$

对标准化变量拟合模型，得到的系数表示「$x_j$ 增加一个标准差」的 logit 变化。它与未标准化系数的关系是

$$\hat\beta_j^{*}=\hat\beta_j s_{x_j}.$$

对宽度 + 定量颜色的模型：

$$\operatorname{logit}[\hat\pi]=-10.071+0.458x-0.509c.$$

宽度 $s_x=2.11$，颜色 $s_c=0.80$。标准化系数：

$$\hat\beta_{\text{width}}^{*}=0.458(2.11)=0.97,\qquad
\hat\beta_{\text{color}}^{*}=-0.509(0.80)=-0.41.$$

宽度一个标准差的变化，其 logit 效应约为颜色一个标准差的 2.4 倍（绝对值）。**这不是说宽度「更重要」的因果结论**；它只是把两个变量的样本变异放到同一把尺子上。若变量的取值范围被人为限制，标准差会变小，标准化系数也会变小；跨研究比较时要小心。

标准化只对定量变量有意义。对二元变量，一个标准差的变化没有自然解释；对分类变量，标准化依赖于编码。报告时应给出原始单位与标准差，让读者能还原。

---

## 4.6 预测能力

### 4.6.1 分类表

把拟合概率 $\hat\pi_i$ 与阈值 $\pi_0$ 比较，预测

$$\hat y_i=\begin{cases}1,&\hat\pi_i>\pi_0,\\0,&\hat\pi_i\le\pi_0.\end{cases}$$

把 $\hat y$ 与真实 $y$ 交叉分类，得到**分类表**。

对宽度 + 颜色因子模型，样本中 $y=1$ 的比例是 $111/173=0.6416$。取 $\pi_0=0.6416$：

| 实际 \ 预测 | $\hat y=1$ | $\hat y=0$ | 合计 |
|---|---:|---:|---:|
| $y=1$ | 75 | 36 | 111 |
| $y=0$ | 19 | 43 | 62 |
| 合计 | 94 | 79 | 173 |

敏感度（sensitivity）：

$$\frac{75}{111}=0.676.$$

特异度（specificity）：

$$\frac{43}{62}=0.694.$$

总正确率：

$$\frac{75+43}{173}=0.682.$$

总正确率是敏感度与特异度的加权平均：

$$0.676(0.6416)+0.694(1-0.6416)=0.682.$$

取 $\pi_0=0.50$：

| 实际 \ 预测 | $\hat y=1$ | $\hat y=0$ | 合计 |
|---|---:|---:|---:|
| $y=1$ | 96 | 15 | 111 |
| $y=0$ | 31 | 31 | 62 |

敏感度 $96/111=0.865$，特异度 $31/62=0.500$，总正确率 $127/173=0.734$。阈值降低，更多观测被预测为 1：敏感度上升，特异度下降。**分类表的结果强烈依赖阈值，而阈值的选择没有唯一正确答案。**

**样本内分类表偏乐观。** 上面的 $\hat\pi_i$ 来自包含第 $i$ 个观测的模型；模型「见过」这个点，预测自然偏好。留一交叉验证（每次去掉一个观测，用其余 $n-1$ 个拟合，再预测被去掉的点）给出总正确率 $0.671$，比 $0.682$ 低。差异不大，但方向符合预期。样本越小、模型越复杂，乐观偏差越大。

分类表的其他局限：

- 把连续的 $\hat\pi$ 压成 0/1，丢失信息；
- 对类别不平衡敏感：若 $y=1$ 很少，模型可能从不预测 1，总正确率仍很高；
- 阈值 $\pi_0$ 的选择应结合漏诊与误诊的代价，而不是默认 0.5。

### 4.6.2 ROC 曲线与 AUC

ROC 曲线把**所有可能阈值**下的敏感度与 $(1-\text{特异度})$ 画出来：

- 横轴：$1-\text{特异度}$（假阳性率）；
- 纵轴：敏感度（真阳性率）。

阈值从 0 到 1 变化，点从 $(1,1)$ 移到 $(0,0)$。曲线越靠近左上角，预测越好。对角线对应随机猜测。

对宽度 + 颜色因子模型，AUC（曲线下面积）为 $0.7714$。本课用 Mann–Whitney 形式计算，与 `pROC::auc` 的输出一致。不同模型的 AUC：

| 模型 | AUC |
|---|---:|
| 仅颜色（因子） | 0.639 |
| 仅宽度 | 0.742 |
| 宽度 + 颜色因子 | 0.771 |
| 宽度 + 深色指示 | 0.772 |

AUC 有一个直观解释：随机取一个 $y=1$ 的观测与一个 $y=0$ 的观测，模型给前者的预测概率更高的概率，就是 AUC（结时算 0.5）。因此 AUC 也叫 **concordance index**。AUC $=0.5$ 相当于随机猜；AUC $=1$ 是完全分开。

**AUC 的局限：**

- 它汇总所有阈值，但不告诉你哪个阈值适合你的临床决策；
- 它对类别不平衡不敏感，但可能掩盖高假阳性率；
- 比较两个模型的 AUC 时，需要检验差异是否显著，不能只看小数点后第三位；
- AUC 高不代表模型校准好：预测概率可能系统偏高或偏低。

```html
<div class="viz" id="viz-roc" data-viz>
<div class="viz-head"><p class="viz-title">图 4.4　ROC 曲线与分类阈值</p><p class="viz-sub">原书图 4.5 的重新绘制；数据为原书 Crabs 数据的 173 只雌鲎，模型为宽度 + 颜色因子。拖动阈值，观察敏感度、特异度与分类表如何变化；AUC 固定为 0.771。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="roc-t">阈值 $\pi_0$ <output id="roc-t-out"></output></label><input id="roc-t" type="range" min="0.02" max="0.98" step="0.0001" value="0.6416"></div>
</div><div id="roc-plot"></div>
<div class="viz-readout" id="roc-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>ROC 曲线（宽度 + 颜色因子）</span><span class="item"><span class="swatch" style="background:var(--series-2);border-radius:50%"></span>当前阈值</span><span class="item"><span class="swatch" style="background:var(--ink-3)"></span>随机猜测</span></div></div></div>
<script>
(function(){
  var P=[0.87329,0.25351,0.68604,0.49908,0.63596,0.45626,0.73412,0.48738,0.44467,0.59162,0.44086,0.68146,0.86802,0.05275,0.70142,0.78523,0.61768,0.90533,0.23929,0.81895,0.38789,0.57779,0.31351,0.70795,0.34483,0.38825,0.89260,0.77355,0.53834,0.58403,0.91100,0.66554,0.67122,0.67122,0.76524,0.16458,0.77355,0.82578,0.14617,0.85109,0.77899,0.69603,0.82881,0.93854,0.84913,0.87157,0.86802,0.59535,0.88329,0.94615,0.23929,0.83884,0.80796,0.35513,0.67122,0.87329,0.80465,0.65734,0.84506,0.31384,0.74509,0.46404,0.73610,0.70142,0.85693,0.93854,0.90533,0.72065,0.74802,0.72065,0.59162,0.30027,0.30027,0.63953,0.42936,0.35513,0.63596,0.63953,0.60288,0.60657,0.46404,0.53834,0.31020,0.62506,0.68146,0.47994,0.88329,0.31384,0.15211,0.47955,0.92992,0.77355,0.44505,0.89260,0.31020,0.90533,0.58027,0.68823,0.46404,0.84913,0.86802,0.53796,0.82578,0.56113,0.61768,0.76246,0.72997,0.90533,0.62867,0.74802,0.84506,0.78952,0.60288,0.59535,0.97379,0.16458,0.73027,0.21183,0.59535,0.73610,0.38423,0.93975,0.65734,0.50294,0.81895,0.63953,0.84303,0.10101,0.72065,0.58403,0.51992,0.60657,0.85693,0.34483,0.85109,0.58403,0.87838,0.75388,0.59535,0.82578,0.98743,0.95073,0.87672,0.51463,0.68146,0.26577,0.97129,0.92357,0.40660,0.93854,0.83241,0.72065,0.37684,0.35513,0.22267,0.56113,0.87329,0.46789,0.38423,0.91182,0.74802,0.70142,0.86802,0.33433,0.74802,0.68146,0.41794,0.65734,0.64672,0.87672,0.84782,0.47994,0.53796];
  var Y=[1,0,1,0,1,0,0,0,0,0,0,0,1,0,1,1,1,1,0,1,1,1,1,1,1,0,1,1,0,0,1,0,0,1,1,0,0,1,0,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,0,0,0,1,1,1,1,1,1,0,0,1,1,1,0,1,0,0,1,1,0,1,0,0,0,1,0,1,0,0,0,0,1,0,0,0,0,1,0,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,0,1,1,0,1,0,1,1,1,1,0,1,1,0,1,1,1,1,1,0,1,1,1,0,1,1,1,1,1,1,1,0,0,1,1,1,1,1,1,0,0,0,0,1,0,1,0,1,1,1,1,0,1,0,0,1,1,1,0,0,0];
  function init(){
    var host=document.getElementById('viz-roc');
    if(!host||!window.CDAChart) return;
    function rocPoints(){
      var out=[];
      for(var j=0;j<=200;j++){
        var t=j/200;
        var tp=0,fp=0,n1=0,n0=0;
        for(var i=0;i<P.length;i++){
          if(Y[i]===1){n1++; if(P[i]>=t) tp++;}
          else{n0++; if(P[i]>=t) fp++;}
        }
        out.push([fp/n0,tp/n1]);
      }
      out.push([1,1]);
      out.sort(function(a,b){return a[0]-b[0]||a[1]-b[1]});
      return out;
    }
    var ROC=rocPoints();
    function draw(){
      var T=+document.getElementById('roc-t').value;
      document.getElementById('roc-t-out').textContent=T.toFixed(4);
      var C=window.CDAChart.Chart;
      var c=new C(document.getElementById('roc-plot'),{
        height:360,xDomain:[0,1],yDomain:[0,1],xLabel:'1 − 特异度（假阳性率）',yLabel:'敏感度（真阳性率）',
        xTickValues:[0,0.25,0.5,0.75,1],yTickValues:[0,0.25,0.5,0.75,1],
        xFormat:function(v){return v.toFixed(2)},yFormat:function(v){return v.toFixed(2)}
      });
      c.setScales([0,1],[0,1]).axes();
      c.line([[0,0],[1,1]],{color:'var(--ink-3)',dash:'5 4',width:1.5});
      c.line(ROC,{color:'var(--series-1)',width:3});
      var tp=0,fp=0,fn=0,tn=0;
      for(var i=0;i<P.length;i++){
        var pred=P[i]>=T?1:0;
        if(Y[i]===1){ if(pred) tp++; else fn++; }
        else{ if(pred) fp++; else tn++; }
      }
      var sens=tp/(tp+fn), spec=tn/(tn+fp), fpr=1-spec, corr=(tp+tn)/P.length;
      c.vline(fpr,{color:'var(--series-2)',dash:'3 4'});
      c.hline(sens,{color:'var(--series-2)',dash:'3 4'});
      c.dots([[fpr,sens]],{color:'var(--series-2)',r:6,ring:true});
      document.getElementById('roc-read').innerHTML='<p>阈值 $\\pi_0=$ <b>'+T.toFixed(4)+'</b>：敏感度 $=$ <b>'+sens.toFixed(3)+'</b>，特异度 $=$ <b>'+spec.toFixed(3)+'</b>，总正确率 $=$ <b>'+corr.toFixed(3)+'</b>，AUC $=$ <b>0.771</b>。</p><p>分类表：TP $=$ '+tp+'，FN $=$ '+fn+'，FP $=$ '+fp+'，TN $=$ '+tn+'。点坐标为 $(1-\\text{特异度},\\text{敏感度})=('+fpr.toFixed(3)+','+sens.toFixed(3)+')$。</p><p>把阈值调低：点向右上移动，敏感度上升、特异度下降；调高：点向左下移动。阈值 $\\pi_0=0.6416$（样本中 $y=1$ 的比例）对应的点约为 $(0.31,0.68)$，与书中图 4.5 的描述一致。</p>';
    }
    host.__redraw=draw;
    host.querySelectorAll('input').forEach(function(x){x.addEventListener('input',draw)});
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>
```

**观察任务。** 把阈值拖到 0.50：敏感度约 0.865，特异度约 0.500；拖到 0.80：敏感度约 0.423，特异度约 0.919。**没有哪个阈值同时最大化敏感度与特异度**；选择取决于漏诊与误诊的相对代价。ROC 曲线把所有这些权衡一次性画出来，但不能替你选阈值。

### 4.6.3 多重相关系数

对二元反应，定义多重相关系数

$$R=\operatorname{cor}(y,\hat\pi),$$

即观测的 0/1 反应与拟合概率之间的 Pearson 相关。对本数据：

| 模型 | $R$ |
|---|---:|
| 仅宽度 | 0.402 |
| 宽度 + 颜色因子 | 0.452 |
| 宽度 + 深色指示 | 0.447 |
| 宽度 + 定量颜色 | 0.445 |

宽度 + 颜色因子模型的 $R=0.45221$；宽度 + 深色指示略低，$0.447$；仅宽度 $R=0.402$。

$R$ 的优点：

- 在原始尺度上，单位与 $y$ 一致；
- 与效应大小近似成比例；对单个定量变量，$R$ 等于「斜率 × 两个变量的标准差之比」；
- 可用于比较同一数据上不同模型的预测能力。

**$R^2$ 不能按普通线性回归解释。** 对二元 $y$，$R^2$ 不是「解释的变异比例」；$y$ 的方差由 $p(1-p)$ 决定，拟合概率的方差不能像连续变量那样分解。$R$ 的取值也受 $y$ 的 0/1 比例限制：类别越不平衡，$R$ 的上限越低。因此，$R$ 只适合**同一数据、同一反应变量**的模型比较，不适合跨研究比较，也不适合当作「拟合优度」的绝对标准。

若需要类似 $R^2$ 的统计量，可以使用第 3 章提到的偏差解释比例、Nagelkerke $R^2$ 或 Tjur $R^2$；它们各有定义与局限，本章不展开。

---

## 完整案例：从鲎数据到一份可复算的报告

**问题。** 雌鲎的甲壳宽度与颜色是否与「至少拥有一只卫星鲎」的概率相关？在控制宽度后，颜色是否还有贡献？模型的预测能力如何？

**数据。** 173 只雌鲎，$y=1$ 表示至少一只卫星鲎；$x$ 为甲壳宽度（cm）；颜色四类。数据取自 R 包 `glmbb::crabs`，与书配套 `Crabs.dat` 的变量一致；颜色类别按原书 1–4 重编码。

**模型。** 先拟合宽度单变量模型，再加入颜色因子：

```r
fit_w  <- glm(y ~ width, family = binomial, data = crabs)
fit_cf <- glm(y ~ width + color4, family = binomial, data = crabs)
```

**结果。**

```text
# 宽度模型
(Intercept) -12.3508  2.6287  -4.698  2.62e-06
width         0.4972  0.1017   4.887  1.02e-06
Null deviance: 225.76 on 172 df
Residual deviance: 194.45 on 171 df

# 宽度 + 颜色因子
(Intercept) -11.3852  2.8735  -3.962  7.43e-05
width         0.4680  0.1055   4.434  9.26e-06
color2        0.0724  0.7399   0.098    0.922
color3       -0.2238  0.7771  -0.288    0.773
color4       -1.3299  0.8525  -1.560    0.119
Residual deviance: 187.46 on 168 df
```

**推断。** 宽度的效应很强：Wald $z=4.89$，$P<0.0001$；LR $=31.31$，$df=1$。95% Wald CI $(0.298,0.697)$；轮廓似然 CI $(0.308,0.709)$；OR 的 CI 约 $(1.36,2.03)$。颜色整体的 LR $=6.99$，$df=3$，$P=0.07$，证据较弱；颜色 4 的系数 $-1.33$（SE $0.85$）提示深色鲎的概率较低，但单个系数的 Wald 检验不显著。

**效应总结。** 在平均宽度 26.3 cm 处，颜色 1 的估计概率 0.715，颜色 4 为 0.399；优势比约 3.8。宽度的平均边际效应为每厘米 0.087（`mfx` 的 SE $0.024$）；深色的平均离散变化为 $-0.261$（SE $0.106$）。标准化系数：宽度 $0.97$，颜色 $-0.41$。

**预测能力。** 以 $\pi_0=0.6416$ 分类：敏感度 0.676，特异度 0.694，总正确率 0.682；留一交叉验证 0.671。AUC $=0.771$。宽度 + 深色指示的 AUC 为 0.772，几乎相同；仅宽度的 AUC 为 0.742，仅颜色为 0.639。

**报告写法。** 「在 173 只雌鲎中，甲壳宽度与拥有卫星鲎的概率显著正相关（logistic 斜率 0.497，SE 0.102；Wald $z=4.89$，$P<0.0001$；LR $\chi^2_1=31.31$）。宽度每增加 1 cm，优势估计乘以 1.64（95% CI 1.36–2.03）。在平均宽度处，中浅色鲎的估计概率为 0.715，深色为 0.399，优势比约 3.8。控制宽度后，颜色的整体证据较弱（LR $\chi^2_3=6.99$，$P=0.07$），但深色组样本仅 22 只，不能排除重要效应。模型的 AUC 为 0.771，分类正确率 0.682（留一 0.671）。数据为观察性研究，不能推断因果。」

**这个案例的局限。** 颜色是年龄的代理变量，宽度也与年龄相关；「控制宽度后的颜色效应」不是颜色的因果效应。样本中颜色 1 只有 12 只、颜色 4 只有 22 只，子组推断不稳定。模型假设 logit 线性、无交互；交互检验 P $=0.28$，但功效低。报告应把这些限制写进去。

---

## 原书问题记录

1. **页码偏移。** 本章印刷页 89–122 对应 PDF 物理页 104–137，偏移 15。译稿页头写的是 PDF 物理页；本课引用一律用印刷页。章首表格与 PDF 抽查一致。
2. **颜色类别命名与 R 包不一致。** `glmbb::crabs` 的颜色水平是 `light`、`medium`、`dark`、`darker`，文档说明它们分别对应原书的 medium light、medium、medium dark、dark。若直接按英文单词把 `dark` 当成原书「深色」，会把第 3 类与第 4 类对调。本课显式重命名为 1–4，重拟合后截距 $-11.385$、系数 $0.072/-0.224/-1.330$、偏差 $187.46$ 与书中完全一致。
3. **表 4.3 的分位数概率把 $c_4$ 固定在其均值。** 书中 R 代码用 `c4=mean(c4)`，均值 $0.127$，不是 0。若固定在 0，最小宽度处概率为 0.163 而非 0.142。书中表 4.3 的 0.84、0.29、0.31 都基于均值；正文引用时不能忽略这个条件。
4. **`mfx` 的 AME 标准误与直接 delta 法不同。** 点估计完全一致（宽度 0.08748，深色 $-0.26142$），但宽度的 SE：`mfx` 0.02447，本课直接 delta 法 0.01465。检查 `mfx` 源码可见其梯度公式与直接求导不同；本课保留两个数并注明，不擅自「修正」书中输出。深色的 SE 0.10569 与直接 delta 法一致。
5. **`pROC` 与自写 AUC 一致。** 本课先用 Mann–Whitney 形式算得 0.7714，安装 `pROC` 后 `auc()` 也是 0.7714。书中报告 0.7714，无差异。
6. **Wald $z^2$ 的舍入。** 书中写 $z=4.887$、$z^2=23.88$；$4.8875^2=23.8875$，按四位小数是 23.89。本课用 23.89，差异来自舍入。
7. **轮廓似然区间的小数位。** 书中 $(0.308,0.709)$；本机 `confint()` 给出 $(0.30838,0.70902)$。四舍五入一致。
8. **26.5 cm 处的样本比例。** 书说 6 只中 4 只 $y=1$，样本比例 0.667，SE 0.19；本机数据在 26.5 cm 正好 6 只、4 只，SE $0.1925$。拟合概率 0.69546，响应尺度 SE 约 0.040，与书一致。注意 26.3 cm 处本数据只有 1 只，不能拿 26.3 复算「4/6」。
9. **分组与未分组偏差不同。** 习题 4.3 的缓解数据：系数相同，但未分组偏差 $26.073$（$df=25$）、分组偏差 $15.662$（$df=12$），差 $10.411$ 等于组内比例熵项。书中问「为什么」，答案不是「舍入」，而是饱和模型不同；本课在 4.3.4 详述。
10. **交互模型的系数很大但标准误更大。** $c_4$ 的主效应 $6.958$，SE $7.318$；交互 $-0.322$，SE $0.286$。这不是数值错误，而是深色组只有 22 只、且 $c_4$ 与宽度高度相关造成的共线性。报告时不应单独解释主效应，而应看两条曲线的交点与整体拟合。
11. **`mfx` 默认 `atmean=TRUE`。** 书中明确写 `atmean=FALSE`；若省略，得到的不是平均边际效应，而是均值处的边际效应（宽度 0.1049，深色 $-0.3098$）。本课在 R 脚本中显式写了 `atmean=FALSE`。
12. **偏差拟合优度的适用条件。** 本章的残差偏差用于模型比较，不用于未分组 0/1 数据的绝对拟合优度；书中也没有把 $194.45$ 与 $\chi^2_{171}$ 比较。读者不要把第 3 章的分组条件丢掉。

---

## 练习：先写自己的解释，再展开答案

<div class="exercise"><div class="ex-num">练习 4.1　缓解数据的 logistic 拟合</div><p>表 4.5 的 27 个观测中，$LI$ 为标记指数，$y$ 为是否缓解。拟合结果为 $\operatorname{logit}[\hat P(Y=1)]=-3.77714+0.14486\,LI$。(a) 求 $LI=26$ 的拟合概率；(b) 解释 $LI$ 增加 1 时优势的变化；(c) 求 $LI=8$ 处的切线斜率；(d) 用四分位距与全距总结概率变化；(e) 求平均边际效应。</p><details><summary>展开答案</summary><div><p>(a) $\operatorname{logit}^{-1}(-3.77714+0.14486\times26)=\operatorname{logit}^{-1}(-0.01078)=0.4973\approx0.50$。(b) $\exp(0.14486)=1.156$：$LI$ 每增加 1，缓解的估计优势乘以 1.16。(c) $\hat\pi(8)=\operatorname{logit}^{-1}(-2.6183)=0.0680$；斜率 $0.14486(0.0680)(0.9320)=0.00918$。(d) $LI$ 的四分位数是 13 与 25，四分位距 12；概率从 0.1308 升到 0.4612，差 0.3304。全距 8–38，概率从 0.0680 升到 0.8491，差 0.7811。(e) 平均边际效应 $\frac1n\sum\hat\beta\hat\pi_i(1-\hat\pi_i)=0.02258$：$LI$ 每增加 1，缓解概率平均增加约 0.023。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 4.2　Wald、似然比与轮廓区间</div><p>对练习 4.1 的模型，$\hat\beta=0.14486$，$SE=0.05934$。构造 $\beta$ 与优势比的 95% Wald 区间；计算 Wald $z$ 与似然比统计量；轮廓似然区间为 $(0.04252,0.28467)$，比较两种区间。</p><details><summary>展开答案</summary><div><p>Wald 区间：$0.14486\pm1.96(0.05934)=(0.02855,0.26117)$；优势比区间 $(e^{0.02855},e^{0.26117})=(1.029,1.299)$。$z=0.14486/0.05934=2.441$，$z^2=5.96$。似然比 $=34.372-26.073=8.299$，$df=1$，P $=0.0040$。轮廓区间 $(0.0425,0.2847)$，比 Wald 区间更宽且略右移，反映似然函数不对称与小样本。两者都不包含 0/1，结论一致：$LI$ 有正效应。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 4.3　分组与未分组</div><p>把缓解数据按 $LI$ 的 14 个取值整理成分组数据，拟合同一个模型。系数是否相同？偏差是否相同？自由度呢？为什么？</p><details><summary>展开答案</summary><div><p>系数相同：$-3.77714$ 与 $0.14486$。未分组偏差 $26.073$（$df=25$），分组偏差 $15.662$（$df=12$）。差异 $10.411$ 来自组内比例项 $-2\sum[y_i\log(y_i/n_i)+(n_i-y_i)\log((n_i-y_i)/n_i)]$。分组偏差只衡量组间拟合不足；未分组偏差还包含组内 0/1 变异。似然函数在两种数据下只差一个与参数无关的常数，所以系数相同；但饱和模型不同，所以偏差与自由度不同。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 4.4　打鼾的优势比</div><p>表 3.1 的打鼾数据拟合为 $\operatorname{logit}[\hat P]=-3.866+0.397x$，$x$ 取 $0,2,4,5$。解释 $x$ 增加 1 时优势的变化；若比较「每晚」与「从不」，优势比是多少？</p><details><summary>展开答案</summary><div><p>$\exp(0.397)=1.487$：打鼾得分每增加 1，心脏病的估计优势乘以 1.49。每晚（$x=5$）相对从不（$x=0$）的 logit 差是 $5(0.397)=1.985$，优势比 $\exp(1.985)=7.28$。注意得分 $0,2,4,5$ 不是等距；「每增加 1 分」的效应是模型内的线性假设，不是每个相邻类别之间的实际比较。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 4.5　航天飞机热损伤</div><p>表 4.6 的 23 次飞行中，$TD$ 为是否至少一个 O 形环热损伤，$Temp$ 为发射温度。拟合结果为 $\operatorname{logit}[\hat P]=15.0429-0.2322\,Temp$。(a) 解释温度效应；(b) 估计 31°F 时的概率；(c) 求 $P=0.5$ 的温度与该处斜率；(d) 检验温度效应。</p><details><summary>展开答案</summary><div><p>(a) $\exp(-0.2322)=0.793$：温度每降低 1°F，热损伤的优势乘以 $1/0.793=1.26$；等价地，温度每升高 1°F，优势乘以 0.793。(b) $\operatorname{logit}^{-1}(15.0429-0.2322\times31)=\operatorname{logit}^{-1}(7.845)=0.9996$，模型几乎预测必然发生。(c) $Temp=15.0429/0.2322=64.79$°F；斜率 $0.25(-0.2322)=-0.0580$，即在该温度每升高 1°F，概率约下降 0.058。(d) 空偏差 $28.267$，残差偏差 $20.315$，LR $=7.952$，$df=1$，P $=0.0048$；Wald $z=-2.145$，P $=0.032$。两种检验都显示温度效应，但 LR 更强。注意：23 次飞行中只有 7 次热损伤，样本小，31°F 是远低于观测范围的极端外推。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 4.6　体重预测卫星鲎</div><p>以体重（kg）为唯一解释变量，拟合结果为 $\operatorname{logit}[\hat P]=-3.6947+1.8151\,wt$。求平均体重 2.437 kg 处的切线斜率；换算为每 0.10 kg 与每 0.58 kg（一个标准差）的概率变化；求每 0.10 kg 的平均边际效应；构造分类表与 ROC 的 AUC。</p><details><summary>展开答案</summary><div><p>$\hat\pi(2.437)=\operatorname{logit}^{-1}(0.730)=0.675$；斜率 $1.8151(0.675)(0.325)=0.398$ 每 kg。每 0.10 kg 为 $0.0398$；每 0.58 kg 为 $0.231$。平均边际效应每 0.10 kg 为 $0.03495$。以样本比例 $0.6416$ 为阈值：敏感度 $0.613$，特异度 $0.726$，总正确率 $0.653$；AUC $=0.738$，$R=0.396$。体重模型的 AUC 低于宽度模型（0.742），因为体重与宽度高度相关但测量噪声更大。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 4.7　仅用颜色</div><p>只用颜色（因子）预测卫星鲎：写出预测方程，解释颜色 4 相对颜色 1 的系数；做整体检验；再把颜色当作得分 1–4，比较两个模型。</p><details><summary>展开答案</summary><div><p>因子模型：$\operatorname{logit}[\hat\pi]=1.0986-0.1226c_2-0.7309c_3-1.8608c_4$。颜色 4 相对颜色 1 的 logit 差 $-1.8608$，优势比 $\exp(-1.8608)=0.156$。整体 LR $=225.76-212.06=13.70$，$df=3$，P $=0.0033$。定量模型：$\operatorname{logit}[\hat\pi]=2.3635-0.7147c$；LR $=12.46$，$df=1$，P $=0.00042$。定量模型少 2 个参数，LR 只少 1.24，说明线性趋势假设可接受。但两个模型都没有调整宽度，颜色效应可能部分反映宽度差异。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 4.8　AZT 与 AIDS 症状</div><p>表 4.10 的 $2\times2\times2$ 表拟合为 $\operatorname{logit}[\hat P]=-1.0736-0.7195\,\text{azt}+0.0555\,\text{white}$（参照：安慰剂、黑人）。(a) 解释 AZT 效应；(b) 解释种族效应；(c) 整体检验的零假设是什么？(d) 为什么截距不能解释为总体发病率？</p><details><summary>展开答案</summary><div><p>(a) 控制种族后，立即服用 AZT 的相对等待组的症状优势比为 $\exp(-0.7195)=0.487$：AZT 使症状优势约减半（P $=0.0099$）。(b) 控制 AZT 后，白人相对黑人的优势比为 $\exp(0.0555)=1.057$，P $=0.848$，没有证据。(c) $H_0$：AZT 与种族两个系数都为 0，即这两个变量对症状概率没有联合效应；LR $=8.3499-1.3835=6.966$，$df=2$，P $=0.031$。(d) 这是随机临床试验的 2×2×2 表，截距对应「安慰剂、黑人」格；它不是总体发病率，因为样本的组间分配与基线风险由试验设计决定，且模型只含两个分类变量。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 4.9　死刑判决</div><p>表 2.9 的佛罗里达 674 名被告数据：白人被告/白人受害者 53 死刑、414 非死刑；黑人被告/白人受害者 11/37；白人被告/黑人受害者 0/16；黑人被告/黑人受害者 4/139。设 $d=1$ 为黑人被告，$v=1$ 为黑人受害者。拟合 $\operatorname{logit}[\hat P]=-2.0595+0.8678d-2.4044v$。(a) 解释两个系数；(b) 哪个组估计概率最高、哪个最低？(c) 分别检验被告种族与受害者种族效应，并与表 2.9 的条件优势比、边际优势比对照。</p><details><summary>展开答案</summary><div><p>(a) 控制受害者种族后，黑人被告的死刑优势是白人被告的 $\exp(0.8678)=2.38$ 倍（LR $=5.01$，$df=1$，P $=0.025$）；控制被告种族后，黑人受害者的死刑优势是白人受害者的 $\exp(-2.4044)=0.090$ 倍（LR $=20.35$，$df=1$，P $<0.0001$）。(b) 黑人被告 + 白人受害者：拟合概率 $0.233$，最高；白人被告 + 黑人受害者：$0.011$，最低。(c) 受害者白人的条件 OR 为 $(53\times37)/(414\times11)=0.431$；受害者黑人的条件 OR 为 $(0\times139)/(16\times4)=0$；边际 OR 为 $(53\times176)/(430\times15)=1.446$。条件关联都指向「黑人被告更可能死刑」，边际却反过来，是 Simpson 悖论。0/16 格使第二个条件 OR 恰为 0，估计不稳定；LR 仍给出强证据，因为 0 格与 4/139 一起把「黑人受害者」的效应压得很低。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 4.10　分类表与阈值</div><p>对宽度 + 颜色因子模型，173 只鲎中 111 只 $y=1$。取 $\pi_0=0.50$ 时分类表为 TP=96、FN=15、FP=31、TN=31。求敏感度、特异度、总正确率；与 $\pi_0=0.6416$ 的结果比较；为什么不能只看总正确率选阈值？</p><details><summary>展开答案</summary><div><p>$\pi_0=0.50$：敏感度 $96/111=0.865$，特异度 $31/62=0.500$，总正确率 $127/173=0.734$。$\pi_0=0.6416$：敏感度 $0.676$，特异度 $0.694$，总正确率 $0.682$。阈值 0.50 的总正确率更高，但特异度只有 0.50，意味着近一半的阴性被误判为阳性；阈值 0.6416 更平衡。总正确率依赖 $y=1$ 的比例，且把两类错误同权；若漏诊代价高，应选低阈值；若误诊代价高，应选高阈值。应同时报告敏感度、特异度与阈值，而不是只报一个正确率。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 4.11　由两点反推斜率</div><p>你预计 Facebook 会员概率在 18 岁约 0.80，在 65 岁约 0.20。假设 logit 线性，求 $\beta$。若把 18 岁与 65 岁对调，$\beta$ 的符号如何变化？</p><details><summary>展开答案</summary><div><p>$\operatorname{logit}(0.80)=1.386$，$\operatorname{logit}(0.20)=-1.386$。$\beta=(-1.386-1.386)/(65-18)=-0.05899$：年龄每增加 1 岁，会员优势乘以 $\exp(-0.059)=0.943$。若把年龄与概率对调（18 岁 0.2、65 岁 0.8），$\beta=+0.05899$。这题说明：logistic 斜率由两个概率的 logit 差除以 $x$ 的差决定；概率的绝对水平不影响斜率，影响截距。</p></div></details></div>

---

## 英汉术语

| 中文 | English | 本章含义 |
|---|---|---|
| logistic 回归 | logistic regression | 二项反应 + logit 链接的 GLM |
| logit | logit | $\log[\pi/(1-\pi)]$ |
| 优势 | odds | $\pi/(1-\pi)$ |
| 优势比 | odds ratio | 两个优势之比；logistic 中为 $\exp(\beta)$ |
| 中位有效水平 | median effective level | 使 $\pi=0.5$ 的 $x=-\alpha/\beta$ |
| 线性近似 | linear approximation | 切线斜率 $\beta\pi(1-\pi)$ |
| Wald 检验 | Wald test | 用 $\hat\beta/SE$ 的检验 |
| 似然比检验 | likelihood-ratio test | 两个嵌套模型偏差之差 |
| 轮廓似然区间 | profile likelihood interval | 反演似然比检验得到的区间 |
| 偏差 | deviance | 饱和模型与当前模型对数似然差的两倍 |
| 指示变量 | indicator variable | 0/1 分类变量 |
| 参照组 | reference level | 指示变量全为 0 的类别 |
| 条件优势比 | conditional odds ratio | 调整其他变量后的优势比 |
| 交互作用 | interaction | 一个变量的效应随另一个变量变化 |
| 平行曲线 | parallel curves | 无交互时 logit 曲线只有截距不同 |
| 概率尺度 | probability scale | 直接解释 $\hat\pi$ 的变化 |
| 平均边际效应 | average marginal effect (AME) | 各观测处边际效应的平均 |
| 离散变化 | discrete change | 二元变量从 0 到 1 的概率差 |
| 标准化系数 | standardized coefficient | 变量除以标准差后的系数 |
| 分类表 | classification table | 预测 0/1 与真实 0/1 的交叉表 |
| 敏感度 | sensitivity | $P(\hat y=1\mid y=1)$ |
| 特异度 | specificity | $P(\hat y=0\mid y=0)$ |
| 总正确率 | overall correct classification | 对角线和除以总数 |
| 留一交叉验证 | leave-one-out cross-validation | 每次去掉一个观测拟合再预测 |
| ROC 曲线 | receiver operating characteristic curve | 敏感度对 1−特异度 |
| 曲线下面积 | area under the curve (AUC) | 一致概率；concordance index |
| 多重相关系数 | multiple correlation | $\operatorname{cor}(y,\hat\pi)$ |
| 病例对照研究 | case-control study | 按 $Y$ 抽样的设计；截距有偏、斜率可估 |
| 非坍缩性 | noncollapsibility | logistic 条件效应随调整变量变化 |

## 易错点

1. **把 $\exp(\beta)$ 说成「概率乘以」。** 它是**优势**乘以。概率的变化取决于当前 $\pi$，由 $\beta\pi(1-\pi)$ 给出。OR $=2$ 不等于概率翻倍。
2. **把截距解释为「$x=0$ 时的概率」。** 截距是 $x=0$ 时的 **logit**；概率是 $\operatorname{logit}^{-1}(\alpha)$。若 $x=0$ 在数据范围外，截距没有实际意义。
3. **认为 $\beta$ 越大，概率变化越大。** 在 $\pi$ 接近 0 或 1 时，即使 $\beta$ 很大，概率变化也很小；切线斜率还乘了 $\pi(1-\pi)$。
4. **把中位有效水平当作「平均有效剂量」。** 它是 $\pi=0.5$ 的点，不是平均剂量；若曲线不对称或数据范围不覆盖，它可能没有实际意义。
5. **把 Wald 区间与轮廓区间当成一回事。** 小样本或强效应时两者可以明显不同；报告时应说明用哪一种。
6. **把未分组二元数据的偏差按 $\chi^2$ 读 P 值。** 残差偏差只能用于嵌套模型比较；绝对拟合优度需要分组数据或别的统计量。
7. **把分组与未分组的偏差直接比较。** 系数相同，但偏差与自由度不同；分组偏差不含组内变异。
8. **忘记参照组。** 每个分类系数都是相对参照组的；参照组换了，系数与解释都变，但模型拟合不变。
9. **把条件 OR 当作边际 OR。** 调整其他变量后的 OR 不能与压缩表的边际 OR 混用；logistic 回归是非坍缩的。
10. **在交互模型中单独解释主效应。** 有交互时，$c_4$ 的系数是「宽度为 0 时」的效应，通常没有意义；应解释曲线或特定宽度处的对比。
11. **把「交互不显著」当作「交互不存在」。** 小组、强共线性、测量误差都会降低功效；要看标准误与样本量。
12. **把分类表的总正确率当作模型好坏的唯一标准。** 它对阈值与类别比例敏感；应同时报告敏感度、特异度、AUC 与校准。
13. **把 AUC 当作校准。** AUC 只衡量排序，不衡量预测概率是否接近真实频率；AUC 高可以校准差。
14. **把 $R^2$ 当作「解释变异比例」。** 对二元 $y$，普通 $R^2$ 的解释不成立；$R$ 只适合同一数据的模型比较。
15. **把标准化系数当作「重要性」的因果结论。** 它依赖样本标准差与变量范围；跨研究比较要谨慎。

## 复习清单

- [ ] 我能写出 (4.1) 与 (4.2)，并互相换算。
- [ ] 我能解释 $\beta$ 的符号、$|\beta|$ 与曲线陡度的关系。
- [ ] 我能把 $\exp(\beta)$ 解释为优势比，并说明它不是概率比。
- [ ] 我能用 $\beta\pi(1-\pi)$ 计算给定点的切线斜率。
- [ ] 我能求中位有效水平 $-\alpha/\beta$，并说明它的适用条件。
- [ ] 我能解释为什么 logistic 回归适合病例对照数据，而截距不能当患病率。
- [ ] 我能构造 Wald 区间与优势比区间。
- [ ] 我能用偏差差做似然比检验，并算对自由度。
- [ ] 我能解释轮廓似然区间与 Wald 区间的差异。
- [ ] 我能计算拟合概率的响应尺度标准误（delta 法）。
- [ ] 我能说明模型标准误与样本比例标准误的区别。
- [ ] 我能为分类变量设指示变量，写清参照组。
- [ ] 我能把系数差指数化为两类之间的条件优势比。
- [ ] 我能做颜色整体效应的联合检验，并正确解释 P $=0.07$。
- [ ] 我能比较因子、定量、二元三种颜色编码，说明各自的优缺点。
- [ ] 我能解释交互模型中的曲线交点，并说明为什么不能单独解释主效应。
- [ ] 我能说明 logistic 回归的效应为什么依赖其他变量（非坍缩性）。
- [ ] 我能用概率尺度、AME、标准化系数总结效应。
- [ ] 我能区分连续变量的 AME 与二元变量的离散变化。
- [ ] 我能构造分类表，算敏感度、特异度、总正确率。
- [ ] 我能解释留一交叉验证为什么比样本内分类更保守。
- [ ] 我能画 ROC 曲线，把 AUC 解释为 concordance 概率。
- [ ] 我能计算多重相关系数 $R$，并说明它不能当 $R^2$。
- [ ] 我能写出一份包含模型、推断、效应总结、预测能力与局限的报告。

> **下一讲**：[第 5 章　Logistic 模型的建立与应用](05-model-building.html) —— 模型选择与 AIC、拟合优度与残差、影响诊断、完全分离与无穷估计、Firth／贝叶斯／条件似然、线性概率与 probit、样本量。
