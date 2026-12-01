# 第 3 章　广义线性模型

## 学习目标

读完这一讲，你应该能够：

1. 说出广义线性模型（GLM）的三个成分：随机成分、线性预测子与链接函数，并各举一个例子。
2. 区分正态、二项、泊松随机成分，写出对应的正则链接（identity、logit、log）。
3. 解释「对反应作变换」与「对均值的一个函数建模」的区别，说明 GLM 为什么不要求方差恒定。
4. 写出线性概率模型，指出它的结构性缺陷，并判断什么时候它仍能作为效应概要使用。
5. 由 logistic 回归函数 (3.1) 与 logit 形式互相换算，解释 $\beta$ 的符号、大小与曲线陡峭程度。
6. 对分组与未分组二元数据拟合同一个 logistic 模型，说明两种数据文件为什么给出相同的 ML 估计与标准误。
7. 写出泊松对数线性模型，用 (3.2) 计算给定 $x$ 的拟合均值，并把 $\exp(\beta)$ 解释为乘性效应。
8. 说明泊松模型的「均值等于方差」为什么使计数数据容易过离散，以及异质性如何造成过离散。
9. 用 Wald、似然比与得分三种方法检验 $H_0:\beta=0$，说清它们分别使用对数似然函数的哪一部分。
10. 构造并解释 Wald 区间与轮廓似然区间，说明小样本或大效应时 Wald 方法为什么会失效。
11. 定义偏差、饱和模型与残差自由度，用偏差差比较嵌套模型，并解释拟合优度检验的适用条件。
12. 区分 Pearson 残差、偏差残差与标准化残差，说明标准化残差的分母为什么要包含杠杆。
13. 描述 Fisher 得分算法与迭代重加权最小二乘，解释「迭代次数」为什么不是模型本身的性质。
14. 说明 GLM 贝叶斯分析中先验尺度的选择，以及为什么通常要先把定量解释变量标准化。

## 先修检查

你需要已经掌握：

- 第 1 章的二项分布、似然函数、Wald／得分／似然比三种检验，以及区间与检验的对偶关系；
- 第 2 章的列联表、优势比、Pearson 卡方与似然比卡方；
- 基本的指数函数与对数运算，特别是 $\log\{p/(1-p)\}$ 在 $p\in(0,1)$ 上的单调性。

**三分钟补充。** 若 $Y$ 是二元变量，$P(Y=1)=\pi$，则 $\operatorname{logit}(\pi)=\log[\pi/(1-\pi)]$ 把 $(0,1)$ 单调映射到整个实数轴；反函数是 $\pi=e^\eta/(1+e^\eta)=1/(1+e^{-\eta})$。若 $Y\sim\operatorname{Poisson}(\mu)$，则 $E(Y)=\operatorname{var}(Y)=\mu$，标准差是 $\sqrt{\mu}$。本章反复用到这两件事。

> **学习定位。** 本章对应原书 3.1–3.5 节，印刷页 65–88（PDF 物理页 80–103）。全书第一次把「模型」作为分析单位：第 2 章的卡方检验可以被看成某些模型的得分检验，第 4 章起的 logistic 回归则是本章二元 GLM 的展开。数据表按 PDF 转录；R 复算在 `code/chapter-03.R`，全部实跑。

---

## 3.1 广义线性模型的三个成分

### 3.1.1 随机成分

**随机成分**（random component）指明反应变量 $Y$ 及其概率分布。标准 GLM 把 $n$ 个观测 $y_1,\ldots,y_n$ 视为相互独立。

- 若每个观测是「成功／失败」，或固定次数试验中的成功数，取二项分布；
- 若每个观测是计数，取定义在非负整数上的分布，常用泊松或负二项；
- 若每个观测是连续变量（如体重），可取正态或 Gamma。

随机成分不是「数据的实际分布」的断言，而是分析者在模型里选择的工作假设。选择它会影响方差结构、拟合值与推断的有效性；3.3.4 节会看到，计数数据用泊松方差往往不够。

### 3.1.2 线性预测子

**线性预测子**（linear predictor）把解释变量以线性形式放在方程右边：

$$\eta=\alpha+\beta_1x_1+\cdots+\beta_px_p.$$

对模型作推断时，把解释变量的观测值视为固定，而不是随机变量。这与普通回归相同。某些 $x_j$ 可以由其他变量构造，例如令 $x_3=x_1x_2$ 表示交互作用；此时「线性」指的是对参数 $\beta_j$ 线性，不是对原始变量线性。

### 3.1.3 链接函数

记 $\mu=E(Y)$。**链接函数** $g$ 把均值与线性预测子连接起来：

$$g(\mu)=\eta=\alpha+\beta_1x_1+\cdots+\beta_px_p.$$

三个最常用的链接：

| 链接 | $g(\mu)$ | 适用情形 | 反函数 |
|---|---|---|---|
| identity | $\mu$ | $\mu$ 可在实数轴取值 | $\mu=\eta$ |
| log | $\log\mu$ | $\mu>0$，如计数均值 | $\mu=e^\eta$ |
| logit | $\log[\mu/(1-\mu)]$ | $0<\mu<1$，如概率 | $\mu=e^\eta/(1+e^\eta)$ |

每个分布都有一个**自然参数**：正态是均值本身，二项是成功概率的 logit，泊松是均值的对数。把自然参数取作 $g(\mu)$ 的链接叫**正则链接**（canonical link）。软件默认使用正则链接，但并非必须；本章后面会同时拟合 log 与 identity 链接的泊松模型，以及 logit 与 identity 链接的二项模型。

**关键区分：链接不是对 $Y$ 作变换。** 早期做法常对离散的 $Y$ 作变换，希望它近似正态、方差恒定，再用最小二乘；GLM 则保持 $Y$ 的原分布，只对均值的一个函数建模。链接的选择服务于「效应如何进入模型」，不是为了把数据变成正态。

```html
<div class="viz" id="viz-link" data-viz>
<div class="viz-head"><p class="viz-title">图 3.1　三种链接函数把 μ 映射到实数轴</p><p class="viz-sub">本课自绘的交互图（不是原书图 3.1）：拖动 μ，比较 identity、log 与 logit 给出的 η。注意 logit 在 μ→0 与 μ→1 时分别趋向 −∞ 与 +∞。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="lk-mu">均值 μ <output id="lk-mu-out"></output></label><input id="lk-mu" type="range" min="0.002" max="0.998" step="0.001" value="0.300"></div>
</div><div id="lk-plot"></div>
<div class="viz-readout" id="lk-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>logit</span><span class="item"><span class="swatch" style="background:var(--series-2)"></span>identity</span><span class="item"><span class="swatch" style="background:var(--series-3)"></span>log</span></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-link');
    if(!host||!window.CDAChart) return;
    function draw(){
      var mu=+document.getElementById('lk-mu').value;
      document.getElementById('lk-mu-out').textContent=mu.toFixed(3);
      var C=window.CDAChart.Chart;
      var c=new C(document.getElementById('lk-plot'),{height:300,xDomain:[0,1],yDomain:[-6,6],xLabel:'μ',yLabel:'η = g(μ)',xTickValues:[0,0.25,0.5,0.75,1],yTickValues:[-6,-3,0,3,6],xFormat:function(v){return v.toFixed(2)},yFormat:function(v){return v.toFixed(1)}});
      c.setScales([0,1],[-6,6]).axes();
      var id=[],lg=[],lt=[];
      for(var i=0;i<=300;i++){
        var m=0.002+0.996*i/300;
        id.push([m,m]); lg.push([m,Math.log(m)]); lt.push([m,Math.log(m/(1-m))]);
      }
      c.line(id,{color:'var(--series-2)',dash:'5 4',width:2});
      c.line(lg,{color:'var(--series-3)',width:2});
      c.line(lt,{color:'var(--series-1)',width:3});
      var e1=Math.log(mu/(1-mu)), e2=Math.log(mu);
      c.vline(mu,{color:'var(--line-strong)'});
      c.dots([[mu,mu]],{color:'var(--series-2)',r:4,ring:false});
      c.dots([[mu,e2]],{color:'var(--series-3)',r:4,ring:false});
      c.dots([[mu,e1]],{color:'var(--series-1)',r:5,ring:false});
      c.label(mu,mu,'identity η = '+mu.toFixed(2),{anchor:'start',dx:7,dy:-9,color:'var(--series-2)'});
      c.label(mu,e1,'logit η = '+e1.toFixed(2),{anchor:'start',dx:7,dy:18,color:'var(--series-1)'});
      c.label(mu,e2,'log η = '+e2.toFixed(2),{anchor:'end',dx:-7,dy:14,color:'var(--series-3)'});
      document.getElementById('lk-read').innerHTML='<p>μ = <b>'+mu.toFixed(3)+'</b>；identity η = <b>'+mu.toFixed(3)+'</b>；log η = <b>'+e2.toFixed(3)+'</b>；logit η = <b>'+e1.toFixed(3)+'</b>。</p><p>identity 的 η 被限制在 (0,1)，log 只对正数有定义，logit 则把 (0,1) 映到整条实轴。logistic 模型因此可以让线性预测子取任意实数，而拟合概率始终留在 (0,1)。</p>';
    }
    host.__redraw=draw;
    host.querySelectorAll('input').forEach(function(x){x.addEventListener('input',draw)});
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>
```

**观察任务。** 把 μ 从 0.5 拖到 0.99：logit 从 0 增到 4.6，log 只从 −0.69 增到 −0.01，identity 增到 0.99。三种链接对「接近边界」的敏感度完全不同。logit 的陡峭正是 logistic 曲线两端变平的原因。

### 3.1.4 普通线性模型是 GLM 的特例

普通线性模型假定 $Y$ 正态、使用 identity 链接：

$$\mu=\alpha+\beta_1x_1+\cdots+\beta_px_p.$$

GLM 从两方面推广它：第一，允许 $Y$ 服从正态以外的分布；第二，允许对均值的某个函数建模，而不是只对均值本身建模。两者对分类数据都关键。

---

## 3.2 二元数据的 GLM

二元反应 $Y\in\{1,0\}$ 的分布由 $\pi=P(Y=1)$ 与 $1-\pi$ 给定，$E(Y)=\pi$。每个二元观测是 $n=1$ 的二项变元；分组数据则是若干次独立试验的成功计数。

### 3.2.1 线性概率模型

用 identity 链接直接对概率建模：

$$P(Y=1)=\alpha+\beta_1x_1+\cdots+\beta_px_p.$$

这叫**线性概率模型**（linear probability model）。它的优点是简单：$\beta_1$ 就是调整其他变量后 $x_1$ 每增加一个单位时 $P(Y=1)$ 的变化量。

它的结构缺陷是：概率必须在 $[0,1]$，而线性预测子可以取任何实数。因此对某些 $x$，模型会预测出负概率或大于 1 的概率。它在解释变量取值的一个有限范围内可能拟合得很好，也能提供有用的效应概要；但用于外推或含多个解释变量时，通常需要更合适的模型形式。

原书习题 3.2 给出一个干净的例子：用线性概率模型拟合 1904–2014 年先发投手完投比例，$\hat P(Y=1)=0.6930-0.0662x$（$x$ 是自 1904 年起的十年数）。代入 $x=12$（2024 年）得 $0.6930-0.7944=-0.1014$——一个负概率。同一数据的 logistic 模型给出 $0.034$。这不是「线性模型算错了」，而是它的值域本来就不受约束。

### 3.2.2 logistic 回归模型

实践中 $P(Y=1)$ 常随 $x$ 连续上升或下降，形状像 S 形。具有这种形状的函数是

$$P(Y=1)=\frac{\exp(\alpha+\beta x)}{1+\exp(\alpha+\beta x)}=\frac{e^{\alpha+\beta x}}{1+e^{\alpha+\beta x}}.\tag{3.1}$$

这叫 **logistic 回归函数**。含多个解释变量时，模型写成

$$\log\left[\frac{P(Y=1)}{1-P(Y=1)}\right]=\alpha+\beta_1x_1+\cdots+\beta_px_p.$$

左边是**logit** 链接。logistic 模型是 GLM：随机成分为二项，链接为 logit。$P(Y=1)$ 被限制在 $(0,1)$，而 logit 可以取任何实数，正好与线性预测子的值域匹配，所以没有线性概率模型的结构缺陷。

$\beta$ 的符号决定方向：$\beta>0$ 时概率随 $x$ 增大；$\beta<0$ 时减小。$|\beta|$ 越大，曲线在中间段越陡。注意 $\beta$ 不是「概率每单位变化多少」——logit 尺度上的斜率要经过反函数才变成概率尺度，且概率变化量依赖起点。

### 3.2.3 示例：打鼾与心脏病

表 3.1 来自一项流行病学调查，考查打鼾是否为心脏病的危险因素。四行视为四个独立的二项样本，打鼾水平赋分为 $(0,2,4,5)$：把最后两类看得比其余相邻类更接近。

**表 3.1　打鼾与心脏病，以及两种模型的拟合比例**

| 打鼾 | 心脏病 是 | 否 | 样本比例 | 线性概率拟合 | logistic 拟合 |
|---|---:|---:|---:|---:|---:|
| 从不 | 24 | 1355 | 0.0174 | 0.0172 | 0.0205 |
| 偶尔 | 35 | 603 | 0.0549 | 0.0568 | 0.0443 |
| 几乎每晚 | 21 | 192 | 0.0986 | 0.0964 | 0.0931 |
| 每晚 | 30 | 224 | 0.1181 | 0.1161 | 0.1324 |

数据来源：P. G. Norton 与 E. V. Dunn，*Brit. Med. J.* 291: 630–632 (1985)。

线性概率模型的 ML 拟合是

$$\hat P(Y=1)=0.017+0.020x.$$

解释很直接：不打鼾者（$x=0$）的估计概率为 0.017；偶发打鼾者（$x=2$）增加 $2(0.020)=0.04$；几乎每晚者（$x=4$）再增加 0.04；每晚者（$x=5$）再增加 0.02。

logistic 模型的 ML 拟合是

$$\operatorname{logit}[\hat P(Y=1)]=-3.866+0.397x.$$

$\hat\beta=0.397>0$，估计概率随打鼾水平升高。两种模型在这段很窄的概率范围（约 0.02–0.13）内给出的拟合值非常接近，线性拟合看起来也「足够好」。**这正是线性概率模型容易误导的地方**：在一个局部范围内拟合好，不代表它在范围外仍然是一个概率模型。

**教学补充（原书没有比较 AIC）。** 本课实跑的两个模型 AIC 为：线性 24.32、logistic 27.06。AIC 在这段窄范围内偏向线性模型，但 AIC 只衡量样本内拟合与复杂度，不检查值域约束；结构缺陷与局部拟合优劣是两个问题。

```html
<div class="viz" id="viz-snore" data-viz>
<div class="viz-head"><p class="viz-title">图 3.2　表 3.1 的样本比例与两种模型拟合</p><p class="viz-sub">原书图 3.2 的重新绘制；数据为原书表 3.1，曲线由本课用 R 实跑的系数重绘。切换打鼾得分的编码，观察拟合概率是否改变，以及线性模型会不会越出概率范围。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="sn-scheme">打鼾得分方案 <output id="sn-scheme-out"></output></label><input id="sn-scheme" type="range" min="0" max="4" step="1" value="0"></div>
</div><div id="sn-plot"></div>
<div class="viz-readout" id="sn-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>logistic 拟合</span><span class="item"><span class="swatch" style="background:var(--series-2)"></span>线性概率拟合</span><span class="item"><span class="swatch" style="background:var(--ink-3);border-radius:50%"></span>样本比例</span></div></div></div>
<script>
(function(){
  var names=['(0,2,4,5)','(0,2,4,6)','(0,1,2,3)','(1,2,3,4)','(0,2,6,7)'];
  var xs=[[0,2,4,5],[0,2,4,6],[0,1,2,3],[1,2,3,4],[0,2,6,7]];
  var prop=[0.017404,0.054859,0.098592,0.118110];
  var fits=[[-3.866248,0.397337,0.020507,0.044295,0.093054,0.132439],[-3.777376,0.327265,0.022371,0.042175,0.078109,0.140181],[-3.777376,0.654530,0.022371,0.042175,0.078109,0.140181],[-4.431905,0.654530,0.022371,0.042175,0.078109,0.140181],[-3.754011,0.262252,0.022887,0.038070,0.101515,0.128057]];
  var lpm=[[0.017247,0.019778,0.017247,0.056802,0.096358,0.116136],[0.017602,0.018123,0.017602,0.053848,0.090094,0.126340],[0.017602,0.036246,0.017602,0.053848,0.090094,0.126340],[-0.018644,0.036246,0.017602,0.053848,0.090094,0.126340],[0.018253,0.014883,0.018253,0.048020,0.107553,0.122436]];
  function init(){
    var host=document.getElementById('viz-snore');
    if(!host||!window.CDAChart) return;
    function draw(){
      var k=+document.getElementById('sn-scheme').value;
      document.getElementById('sn-scheme-out').textContent=names[k];
      var C=window.CDAChart.Chart;
      var c=new C(document.getElementById('sn-plot'),{height:300,xDomain:[0,7],yDomain:[-0.03,0.16],xLabel:'打鼾得分 x',yLabel:'P(心脏病 = 是)',xTickValues:[0,1,2,3,4,5,6,7],yTickValues:[0,0.05,0.10,0.15],yFormat:function(v){return v.toFixed(2)}});
      c.setScales([0,7],[-0.03,0.16]).axes();
      var pts=[];
      for(var i=0;i<4;i++) pts.push([xs[k][i],prop[i]]);
      c.dots(pts,{color:'var(--ink-3)',r:5,ring:true});
      var a=fits[k][0],b=fits[k][1],la=lpm[k][0],lb=lpm[k][1];
      var lg=[],ln=[];
      for(var j=0;j<=140;j++){
        var x=7*j/140;
        lg.push([x,1/(1+Math.exp(-(a+b*x)))]);
        ln.push([x,la+lb*x]);
      }
      c.line(ln,{color:'var(--series-2)',dash:'6 4',width:2});
      c.line(lg,{color:'var(--series-1)',width:3});
      c.hline(0,{color:'var(--line-strong)',dash:'2 4'});
      c.label(6.9,1/(1+Math.exp(-(a+b*6.9))),'logistic',{anchor:'end',dy:-8,color:'var(--series-1)'});
      c.label(6.9,la+lb*6.9,'线性',{anchor:'end',dy:-8,color:'var(--series-2)'});
      var fv=fits[k].slice(2), lv=lpm[k].slice(2);
      var neg=lv[0]<0;
      document.getElementById('sn-read').innerHTML='<p>logistic：α = <b>'+a.toFixed(4)+'</b>，β = <b>'+b.toFixed(4)+'</b>；拟合概率 '+fv.map(function(v){return v.toFixed(4)}).join(' / ')+'。</p><p>线性概率：α = <b>'+la.toFixed(4)+'</b>，β = <b>'+lb.toFixed(4)+'</b>；拟合概率 '+lv.map(function(v){return v.toFixed(4)}).join(' / ')+'。</p><p>'+(neg?'注意：在这个编码下，x=0 处的线性拟合概率为负——模型在样本点之外已经越出概率范围。':'在观测范围内线性拟合没有越界，但外推到 x 更大时仍可能越界。')+' 方案 (0,2,4,6)、(0,1,2,3)、(1,2,3,4) 互为线性变换，拟合概率完全相同，只是 β 按尺度改变；方案 (0,2,6,7) 改变了间距，拟合才真正改变。</p>';
    }
    host.__redraw=draw;
    host.querySelectorAll('input').forEach(function(x){x.addEventListener('input',draw)});
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>
```

**观察任务。** 先把方案切到 $(0,2,4,6)$，再切到 $(0,1,2,3)$：拟合概率一模一样，但 β 从 0.327 变成 0.655。因为两种编码相差一个线性变换 $x'=(x-0)/2$，logit 方程只是换了一把尺子。切到 $(0,2,6,7)$ 时，最后两类之间的间距从 1 变成 1，但前两类间距从 2 变成 4，拟合概率才改变。**得分编码只在线性变换下保持拟合不变；改变间距就是在改变模型。**

### 3.2.4 用 R 拟合二元 GLM

对表 3.1 的分组数据，R 的写法是：

```r
Heart <- data.frame(x = c(0, 2, 4, 5),
                    yes = c(24, 35, 21, 30),
                    no = c(1355, 603, 192, 224))
Heart$n <- Heart$yes + Heart$no
fit <- glm(yes / n ~ x, family = binomial(link = "logit"),
           weights = n, data = Heart)
summary(fit)
fitted(fit)
```

`weights = n` 表示 `yes/n` 是建立在 $n$ 次观测上的样本比例；若写成 `cbind(yes, no) ~ x`，结果相同，输入形式不同。

线性概率模型可以用恒等链接：

```r
lpm <- glm(yes / n ~ x, family = binomial(link = "identity"),
           weights = n, data = Heart, start = c(0.017, 0.020))
```

原书说 R 的 `glm` 在二项随机成分下「不提供恒等链接」。在本机 R 4.6.0 中，这个写法实际可以运行，但需要给初值；不给初值时可能报「找不到有效的系数」或不收敛。**版本与实现细节会变，书上的软件说明要按手头版本复核。** 本课不把「能跑」当成「推荐」：恒等链接的二项 GLM 仍然受概率越界的结构约束，只在受限范围或作为效应概要时使用。

### 3.2.5 分组与未分组数据

标准数据文件每个受试者一行，二元反应列取 1 或 0，这叫**未分组数据**（ungrouped）。当解释变量全离散时，也可以每个协变量组合一行，记录成功数与失败数，这叫**分组数据**（grouped）。表 3.1 的分组文件只有 4 行；未分组文件有 2484 行。

两种文件给出的 ML 估计与标准误相同，因为二项似然只依赖每组的成功数 $y_i$ 与样本量 $n_i$，不依赖 2484 个 0/1 的排列顺序。分组数据的拟合值就是每组的估计概率；未分组数据的拟合值在协变量相同的个体上相同。**数据文件的形式不是模型的一部分。**

---

## 3.3 计数与率的 GLM

### 3.3.1 计数的泊松分布

泊松随机变量取 $0,1,2,\ldots$，概率为

$$P(y)=\frac{e^{-\mu}\mu^y}{y!},\qquad y=0,1,2,\ldots$$

它只有一个参数 $\mu>0$，同时是均值与方差：

$$E(Y)=\operatorname{var}(Y)=\mu,\qquad \sigma(Y)=\sqrt{\mu}.$$

泊松分布单峰、右偏；众数是 $\mu$ 的整数部分；$\mu$ 越大，偏斜越小，越接近钟形。计数平均水平越大，个体间变异通常也越大——这不是额外假设，而是方差等于均值的直接后果。

### 3.3.2 泊松对数线性模型

泊松 GLM 可以用 identity 链接，但更常见的是对均值的对数建模：

$$\log\mu=\alpha+\beta x.$$

这叫**泊松对数线性模型**。均值为

$$\mu=\exp(\alpha+\beta x)=e^\alpha(e^\beta)^x.\tag{3.2}$$

$x$ 每增加 1，均值乘以 $e^\beta$：$\mu(x+1)=e^\beta\mu(x)$。若 $\beta=0$，$e^\beta=1$，均值不变；$\beta>0$ 时均值随 $x$ 增大；$\beta<0$ 时减小。**乘性效应**是 log 链接的核心解释，也是它与 identity 链接的加性效应的根本区别。

### 3.3.3 示例：雌鲎与卫星鲎

表 3.2 来自一项筑巢鲎研究。每只雌鲎的巢内附有一只雄鲎；研究关心是否有其他雄鲎（卫星鲎）留在附近。反应是卫星鲎数，解释变量包括颜色、棘刺状况、甲壳宽度与体重。完整数据有 173 只雌鲎；表 3.2 只展示 12 只。

**表 3.2　12 只雌鲎的颜色、棘刺、宽度、体重与卫星鲎数（原书表 3.2 摘录）**

| C | S | Wi (cm) | Wt (kg) | Sa | C | S | Wi (cm) | Wt (kg) | Sa |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 3 | 28.3 | 3.05 | 8 | 3 | 3 | 22.5 | 1.55 | 0 |
| 1 | 1 | 26.0 | 2.30 | 9 | 3 | 3 | 26.0 | 2.60 | 4 |
| 2 | 3 | 23.8 | 2.10 | 0 | 3 | 2 | 24.7 | 1.90 | 0 |
| 3 | 3 | 25.6 | 2.15 | 0 | 3 | 3 | 24.3 | 2.15 | 0 |
| 2 | 3 | 25.8 | 2.65 | 0 | 4 | 2 | 21.0 | 1.85 | 0 |
| 2 | 1 | 26.0 | 2.30 | 14 | 1 | 1 | 27.1 | 2.95 | 8 |

样本中宽度均值 26.3 cm、标准差 2.1 cm。以宽度 $x$ 为解释变量，泊松对数线性模型的 ML 拟合为

$$\log\hat\mu=-3.305+0.164x.$$

在均值宽度 $x=26.3$ 处，

$$\hat\mu=\exp[-3.305+0.164(26.3)]=2.74.$$

$\exp(\hat\beta)=\exp(0.164)=1.178$：宽度每增加 1 cm，估计均值乘以 1.178，即增加 17.8%。$x=27.3$ 处的拟合值为 $\exp[-3.305+0.164(27.3)]=3.23=1.178(2.74)$。

同一数据用 identity 链接的泊松模型拟合为

$$\hat\mu=-11.53+0.550x.$$

效应是加性的：宽度每增加 1 cm，期望卫星鲎数增加约 0.55；$x=26.3$ 处 $\hat\mu=2.93$，$x=27.3$ 处 $3.48$。在观测宽度范围内拟合值都为正；两条曲线在大部分观测所在区间相近，只在两端略有分歧。

```html
<div class="viz" id="viz-crabs" data-viz>
<div class="viz-head"><p class="viz-title">图 3.3　鲎的卫星数随甲壳宽度的变化与两种链接的拟合</p><p class="viz-sub">原书图 3.3 与 3.4 的重新绘制；数据为原书 Crabs 数据的全部 173 只雌鲎（经 R 包 glmbb 取得，与书配套文件变量一致）。曲线为本课 R 实跑的 log 与 identity 链接泊松模型；点为原始计数。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="cr-w">甲壳宽度 x <output id="cr-w-out"></output> cm</label><input id="cr-w" type="range" min="21" max="33.5" step="0.1" value="26.3"></div>
</div><div id="cr-plot"></div>
<div class="viz-readout" id="cr-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>log 链接</span><span class="item"><span class="swatch" style="background:var(--series-2)"></span>identity 链接</span><span class="item"><span class="swatch" style="background:var(--ink-3);border-radius:50%"></span>原始计数</span></div></div></div>
<script>
(function(){
  var CRABS=[[28.3,8],[22.5,0],[26.0,9],[24.8,0],[26.0,4],[23.8,0],[26.5,0],[24.7,0],[23.7,0],[25.6,0],[24.3,0],[25.8,0],[28.2,11],[21.0,0],[26.0,14],[27.1,8],[25.2,1],[29.0,1],[24.7,0],[27.4,5],[23.2,4],[25.0,3],[22.5,1],[26.7,2],[25.8,3],[26.2,0],[28.7,3],[26.8,5],[27.5,0],[24.9,0],[29.3,4],[25.8,0],[25.0,0],[27.0,5],[24.0,0],[26.0,0],[26.0,0],[26.0,0],[26.0,0],[25.0,0],[25.0,0],[27.3,2],[24.5,0],[24.0,0],[26.0,0],[26.0,0],[28.0,6],[28.3,0],[26.0,0],[26.0,2],[26.0,0],[25.0,0],[25.0,0],[25.0,0],[25.0,0],[27.0,2],[27.0,0],[26.0,0],[26.0,0],[26.0,0],[26.0,0],[27.0,3],[27.0,0],[27.0,0],[26.0,0],[27.0,0],[26.0,0],[26.0,0],[27.0,0],[27.0,0],[27.0,0],[27.0,0],[27.0,0],[27.0,0],[27.0,0],[27.0,0],[27.0,0],[28.0,0],[28.0,0],[28.0,0],[28.0,0],[28.0,0],[28.0,0],[28.0,0],[28.0,0],[28.0,0],[28.0,0],[29.0,0],[29.0,0],[29.0,0],[29.0,0],[29.0,0],[29.0,0],[29.0,0],[29.0,0],[29.0,0],[29.0,0],[30.0,0],[30.0,0],[30.0,0],[30.0,0],[30.0,0],[30.0,0],[30.0,0],[30.0,0],[30.0,0],[30.0,0],[31.0,0],[31.0,0],[31.0,0],[31.0,0],[31.0,0],[31.0,0],[31.0,0],[31.0,0],[31.0,0],[31.0,0],[32.0,0],[32.0,0],[32.0,0],[32.0,0],[32.0,0],[32.0,0],[32.0,0],[32.0,0],[32.0,0],[32.0,0],[33.0,0],[33.0,0],[33.0,0],[33.0,0],[33.0,0],[33.0,0],[33.0,0],[33.0,0],[33.0,0],[33.0,0],[33.5,7],[30.5,3],[29.0,3],[24.3,0],[25.8,0],[25.0,8],[31.7,4],[29.5,4],[24.0,10],[30.0,9],[27.6,4],[26.2,0],[23.1,0],[22.9,0],[24.5,0],[24.7,4],[28.3,0],[23.9,2],[23.8,0],[29.8,4],[26.5,4],[26.0,3],[28.2,8],[25.7,0],[26.5,7],[25.8,0],[24.1,0],[26.2,2],[26.1,3],[29.0,4],[28.0,0],[27.0,0],[24.5,0]];
  function init(){
    var host=document.getElementById('viz-crabs');
    if(!host||!window.CDAChart) return;
    function draw(){
      var w=+document.getElementById('cr-w').value;
      document.getElementById('cr-w-out').textContent=w.toFixed(1);
      var C=window.CDAChart.Chart;
      var c=new C(document.getElementById('cr-plot'),{height:320,xDomain:[20,34],yDomain:[0,16],xLabel:'甲壳宽度 (cm)',yLabel:'卫星鲎数',xTickValues:[20,22,24,26,28,30,32,34],yTickValues:[0,4,8,12,16],xFormat:function(v){return v.toFixed(0)},yFormat:function(v){return v.toFixed(0)}});
      c.setScales([20,34],[0,16]).axes();
      c.dots(CRABS,{color:'rgba(49,90,197,0.45)',r:2.2,ring:false});
      var lg=[],id=[];
      for(var i=0;i<=140;i++){
        var x=20+14*i/140;
        lg.push([x,Math.exp(-3.30476+0.16405*x)]);
        id.push([x,-11.52541+0.54924*x]);
      }
      c.line(id,{color:'var(--series-2)',dash:'6 4',width:2});
      c.line(lg,{color:'var(--series-1)',width:3});
      var ml=Math.exp(-3.30476+0.16405*w), mi=-11.52541+0.54924*w;
      c.vline(w,{color:'var(--line-strong)'});
      c.dots([[w,ml]],{color:'var(--series-1)',r:5,ring:false});
      c.dots([[w,mi]],{color:'var(--series-2)',r:5,ring:false});
      var s=0,cnt=0;
      for(var j=0;j<CRABS.length;j++){if(Math.abs(CRABS[j][0]-w)<=0.5){s+=CRABS[j][1];cnt++}}
      var obs=cnt? (s/cnt).toFixed(2) : '无';
      document.getElementById('cr-read').innerHTML='<p>宽度 '+w.toFixed(1)+' cm：log 链接拟合均值 <b>'+ml.toFixed(2)+'</b>；identity 链接拟合均值 <b>'+mi.toFixed(2)+'</b>；宽度在 ±0.5 cm 内的 '+cnt+' 只鲎，平均卫星数 <b>'+obs+'</b>。</p><p>173 只鲎的 Pearson $X^2/df=3.18$，偏差/df $=3.32$：方差远大于泊松所要求的「均值=方差」，存在过离散。这里的曲线只描述均值，不能据此认为计数服从泊松。</p>';
    }
    host.__redraw=draw;
    host.querySelectorAll('input').forEach(function(x){x.addEventListener('input',draw)});
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>
```

> **数据来源说明。** 书只印出 12 行；完整 173 行由 `glmbb` 包的 `crabs` 数据取得，变量为 `satell`、`width`、`weight`（克），与书配套网站的 Crabs 数据一致。图 3.3 的点是原始计数，未作抖动；同一宽度上的重叠点会叠在一起。

### 3.3.4 过离散：变异大于预期

计数数据常表现出比泊松模型预期更大的变异。**过离散**（overdispersion）指数据相对于某个 GLM 的方差假设变异过大。

一个常见成因是受试者异质性。假设宽度、体重、颜色、棘刺都影响卫星鲎数，且在每个四元组合下计数服从泊松；但模型只用宽度。给定宽度的蟹是各种体重、颜色、棘刺的混合，因而该宽度处的总体是若干泊松总体的混合，每个泊松总体有自己的均值。混合后的方差大于均值。**若控制全部相关变量时方差等于均值，只控制一部分变量时方差就会超过均值。**

普通正态回归没有这个问题，因为正态分布有一个独立于均值的方差参数 $\sigma^2$。泊松分布只有一个参数，方差被迫等于均值；用泊松 GLM 拟合计数时，过离散很常见。第 7 章 7.6 节会给出处理办法（如拟泊松、负二项、稳健标准误）。本课在鲎数据上算得 Pearson $X^2/df=3.18$，偏差/df $=3.32$，两者都远大于 1。

**过离散的后果不是「均值估计错了」，而是标准误被低估、检验过于乐观。** 点估计仍可能合理，但置信区间会过窄，P 值会偏小。

---

## 3.4 统计推断与模型核查

大样本下，GLM 参数的 ML 估计近似正态。第 1 章的三种推断方法适用于任何 GLM。这里以单个解释变量 $x$ 的模型为例。

### 3.4.1 Wald、似然比与得分推断

考虑 $H_0:\beta=0$（$x$ 对反应没有效应）。

**Wald 检验**使用

$$z=\frac{\hat\beta}{SE},$$

其中 $SE$ 是 $\hat\beta$ 的无约束标准误。$H_0$ 下 $z$ 近似标准正态，$z^2$ 近似 $\chi^2_1$。

**似然比检验**比较两个模型：$H_0$ 下只有截距的空模型，与 $\beta$ 不必为 0 的模型。设 $L_0$、$L_1$ 为两个模型的最大化对数似然，统计量为

$$2\log(\ell_1/\ell_0)=2(L_1-L_0),$$

$H_0$ 下近似 $\chi^2_1$。

**得分检验**只看对数似然在 $\beta=0$ 处的行为：用 $L(\beta)$ 在 0 处切线的斜率，除以该处的标准误，平方后近似 $\chi^2_1$。三类统计量都依赖同一个似然函数，但使用的位置不同：

- Wald：在 $\hat\beta$ 处用曲率（信息）；
- 似然比：用 $\hat\beta$ 与 0 两处的函数值之差；
- 得分：在 0 处用斜率。

```html
<div class="viz" id="viz-irls" data-viz>
<div class="viz-head"><p class="viz-title">图 3.4　对数似然、Fisher 得分与迭代路径</p><p class="viz-sub">原书图 3.5 的重新绘制（教学实现），用表 3.1 的打鼾数据：曲线是 profile 对数似然（每个 β 下把 α 最大化），竖线是联合 Fisher 得分迭代得到的 β 值。拖动初值，观察迭代次数与路径。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="ir-b0">β 的初值 <output id="ir-b0-out"></output></label><input id="ir-b0" type="range" min="0" max="1.2" step="0.1" value="0"></div>
</div><div id="ir-plot"></div>
<div class="viz-readout" id="ir-read" aria-live="polite"></div></div></div>
<script>
(function(){
  var PROF=[[0.000,-450.4136],[0.025,-446.6781],[0.050,-443.1527],[0.075,-439.8446],[0.100,-436.7607],[0.125,-433.9072],[0.150,-431.2900],[0.175,-428.9140],[0.200,-426.7839],[0.225,-424.9033],[0.250,-423.2752],[0.275,-421.9017],[0.300,-420.7840],[0.325,-419.9226],[0.350,-419.3170],[0.375,-418.9659],[0.400,-418.8672],[0.425,-419.0199],[0.450,-419.4227],[0.475,-420.0730],[0.500,-420.9671],[0.525,-422.1005],[0.550,-423.4684],[0.575,-425.0650],[0.600,-426.8842],[0.625,-428.9193],[0.650,-431.1632],[0.675,-433.6084],[0.700,-436.2473],[0.725,-439.0723],[0.750,-442.0758],[0.775,-445.2505],[0.800,-448.5893]];
  var MAXLL=-418.8672;
  function init(){
    var host=document.getElementById('viz-irls');
    if(!host||!window.CDAChart) return;
    var X=[0,2,4,5], Y=[24,35,21,30], N=[1379,638,213,254];
    function ll(b){
      var s=0;
      for(var i=0;i<4;i++){var e=b[0]+b[1]*X[i];s+=Y[i]*e-N[i]*Math.log(1+Math.exp(e))}
      return s;
    }
    function irls(b0){
      var beta=[0,b0], hist=[];
      for(var it=1;it<=30;it++){
        var a=0,b=0,d=0,r0=0,r1=0;
        for(var i=0;i<4;i++){
          var e=beta[0]+beta[1]*X[i], p=1/(1+Math.exp(-e));
          var w=N[i]*p*(1-p), z=e+(Y[i]-N[i]*p)/w;
          a+=w; b+=w*X[i]; d+=w*X[i]*X[i]; r0+=w*z; r1+=w*X[i]*z;
        }
        var det=a*d-b*b;
        if(Math.abs(det)<1e-14) break;
        var nb=[(d*r0-b*r1)/det,(a*r1-b*r0)/det];
        var d0=nb[0]-beta[0], d1=nb[1]-beta[1], s=1, l0=ll(beta), trial=l0;
        while(s>1e-8){
          trial=ll([beta[0]+s*d0,beta[1]+s*d1]);
          if(trial>=l0-1e-12) break;
          s/=2;
        }
        beta=[beta[0]+s*d0,beta[1]+s*d1];
        hist.push({a:beta[0],b:beta[1],ll:trial,s:s});
        if(Math.max(Math.abs(s*d0),Math.abs(s*d1))<1e-8) break;
      }
      return hist;
    }
    function draw(){
      var b0=+document.getElementById('ir-b0').value;
      document.getElementById('ir-b0-out').textContent=b0.toFixed(1);
      var hist=irls(b0);
      var C=window.CDAChart.Chart;
      var c=new C(document.getElementById('ir-plot'),{height:320,xDomain:[0,0.8],yDomain:[MAXLL-32,MAXLL+2],xLabel:'β（打鼾得分斜率）',yLabel:'profile 对数似然',xTickValues:[0,0.2,0.4,0.6,0.8],yTickValues:[MAXLL-30,MAXLL-20,MAXLL-10,MAXLL],yFormat:function(v){return v.toFixed(0)}});
      c.setScales([0,0.8],[MAXLL-32,MAXLL+2]).axes();
      c.line(PROF,{color:'var(--series-1)',width:3});
      c.hline(MAXLL,{color:'var(--line-strong)',dash:'3 4',label:'profile 最大值'});
      for(var i=0;i<hist.length;i++){
        c.vline(hist[i].b,{color:'var(--series-2)',dash:'2 4'});
      }
      var last=hist[hist.length-1];
      c.dots([[last.b,MAXLL]],{color:'var(--series-2)',r:5,ring:false});
      c.label(last.b,MAXLL,'β̂ = '+last.b.toFixed(3),{anchor:'end',dx:-8,dy:-10,color:'var(--series-2)'});
      var rows='';
      for(var k=0;k<Math.min(hist.length,5);k++){
        rows+='<tr><td>'+(k+1)+'</td><td>'+hist[k].a.toFixed(4)+'</td><td>'+hist[k].b.toFixed(4)+'</td><td>'+hist[k].ll.toFixed(3)+'</td></tr>';
      }
      document.getElementById('ir-read').innerHTML='<p>初值 β₀ = <b>'+b0.toFixed(1)+'</b>，迭代 <b>'+hist.length+'</b> 次收敛；最终 α = <b>'+last.a.toFixed(5)+'</b>，β = <b>'+last.b.toFixed(5)+'</b>，对数似然 = <b>'+last.ll.toFixed(4)+'</b>。R 的 <code>glm</code> 用内部初值，对本题报告 4 次迭代；从 (0,0) 出发需要 8 次。</p><table><thead><tr><th>迭代</th><th>α</th><th>β</th><th>logLik</th></tr></thead><tbody>'+rows+'</tbody></table><p>曲线把 α 在每个 β 处都取到最大，因此它高于联合迭代中任意一步的实际对数似然；竖线只标出 β 的位置，便于观察「逐步靠近轮廓最大值」。迭代次数取决于初值与步长策略，不是模型的性质。</p>';
    }
    host.__redraw=draw;
    host.querySelectorAll('input').forEach(function(x){x.addEventListener('input',draw)});
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>
```

**三种方法的偏好。** 多数软件不轻易给出 GLM 的得分检验与得分区间；本书主要用似然比与 Wald。Wald 简单，和正态模型的 $t$ 方法相似，任何报告 ML 估计与 SE 的软件都能直接给出。似然比在某些软件中较麻烦，但 $n$ 小或效应很大时通常更有功效、更可信。**Wald 方法有时会彻底失效**，例如 logistic 回归出现分离（分离时 $\hat\beta\to\pm\infty$、SE 爆炸），或二项参数接近边界；此时不要机械地报告 Wald P 值。

三种方法都有对应的区间。$\beta$ 的 95% 区间由所有使 $H_0:\beta=\beta_0$ 的 P 值大于 0.05 的 $\beta_0$ 组成。Wald 区间是 $\hat\beta\pm z_{\alpha/2}SE$；基于似然比检验反演得到的是**轮廓似然区间**（profile likelihood interval）。后者在 $\hat\beta$ 附近与 Wald 接近，但在小样本或强非线性时更可靠，且不一定关于 $\hat\beta$ 对称。

### 3.4.2 示例：政治意识形态与对进化论的信仰

2016 年综合社会调查问：「人类作为我们今天所知的样子，是由早期动物物种进化而来的。对还是错？」令 $y=1$ 表示「对」，$x=1,\ldots,7$ 表示从极保守到极自由。七个二项观测为：

| 意识形态 $x$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 相信（true） | 11 | 46 | 70 | 241 | 78 | 89 | 36 |
| 不相信（false） | 37 | 104 | 72 | 214 | 36 | 24 | 6 |
| 样本量 $n$ | 48 | 150 | 142 | 455 | 114 | 113 | 42 |
| 样本比例 | 0.229 | 0.307 | 0.493 | 0.530 | 0.684 | 0.788 | 0.857 |

logistic 回归的 ML 拟合为

$$\operatorname{logit}[\hat P(y=1)]=-1.757+0.494x.$$

$\hat\beta=0.494$，$SE=0.051$。Wald 检验：

$$z=\frac{0.494}{0.051}=9.71,\qquad z^2=94.21.$$

$H_0$ 下视为标准正态或 $\chi^2_1$，P 值远小于 0.0001。似然比检验给出 $2(L_1-L_0)=109.48$，$df=1$，P 值同样极小。得分检验（在空模型处）给出 $z^2=104.10$，也是 $\chi^2_1$。三个统计量都很大，但数值不同——它们使用似然函数的不同位置，不能期待相等。

$\beta$ 的 Wald 95% 区间为 $0.494\pm1.96(0.051)=(0.394,0.594)$；轮廓似然区间为 $(0.396,0.596)$。两者接近，说明在本例的大样本下 Wald 近似良好。

**解释的边界。** 数据支持「政治意识形态越自由，报告相信进化论的概率越高」这一**关联**。这是观察性调查，不能据此断言意识形态导致信仰；可能存在教育、宗教、年龄等未控制混杂。模型的 $x$ 是类别得分，线性 logit 假设本身也需要核查（残差与偏差在后面讨论）。

### 3.4.3 GLM 的偏差

设 $L_M$ 是模型 $M$ 的最大化对数似然，$L_S$ 是**饱和模型**的最大化对数似然。饱和模型对每个观测各设一个参数，完美拟合数据。偏差定义为

$$\text{Deviance}=2(L_S-L_M).$$

它是把模型 $M$ 与饱和模型比较的似然比统计量，检验「饱和模型里有而 $M$ 里没有的参数都等于 0」。

对某些 GLM，偏差近似 $\chi^2$。例如二元 GLM 在解释水平数固定、每个观测是成功与失败计数都较多的二项变元时，偏差可作为拟合优度检验。残差自由度等于观测数减去模型参数数；P 值取右尾概率。统计量大、P 值小，说明模型拟合不足。

对 Evolution 数据，logistic 模型用 2 个参数描述 7 个二项观测，残差偏差 $3.72$，$df=7-2=5$，P 值 $0.59$，模型看起来充分。**注意：未分组的二元数据（每个观测是 0/1）偏差的零分布不是 $\chi^2$，不能这样读 P 值。** 这是本章最容易误用的地方之一。

### 3.4.4 用偏差比较嵌套模型

对嵌套模型 $M_0\subset M_1$，若 $M_1$ 成立，检验 $M_0$ 的似然比统计量为 $2(L_1-L_0)$。由于

$$2(L_1-L_0)=2(L_S-L_0)-2(L_S-L_1)=\text{Deviance}_0-\text{Deviance}_1,$$

可以直接比较两个模型的偏差。大样本下它近似 $\chi^2$，自由度等于两个残差自由度之差，即 $M_1$ 比 $M_0$ 多出的参数个数。

Evolution 数据：空模型偏差 $113.20$（$df=6$），logistic 模型偏差 $3.72$（$df=5$），差 $109.48$（$df=1$），正是 $H_0:\beta=0$ 的似然比统计量。**一个模型的空模型偏差与残差偏差之差，就是检验模型中所有 $\beta$ 效应为 0 的似然比统计量。**

### 3.4.5 残差

拟合优度统计量只笼统概括整体拟合；逐观测比较能看得更细。原始差 $y_i-\hat\mu_i$ 用处有限：泊松计数的标准差是 $\sqrt{\mu_i}$，均值大时变异也大。**Pearson 残差**标准化为

$$e_i=\frac{y_i-\hat\mu_i}{\sqrt{\operatorname{var}(y_i)}}.\tag{3.3}$$

对泊松 GLM，$\operatorname{var}(y_i)=\mu_i$，所以

$$e_i=\frac{y_i-\hat\mu_i}{\sqrt{\hat\mu_i}}.$$

之所以叫 Pearson 残差，是因为 $\sum_i e_i^2=\sum_i(y_i-\hat\mu_i)^2/\hat\mu_i$；当 GLM 对应双向列联表的独立性模型时，这就是 Pearson $X^2$。因此 $X^2$ 可以分解成各观测的拟合不足项。偏差残差则是分解偏差的另一类度量。

Pearson 残差的分母只考虑 $y_i$ 的变异，没有考虑 $\hat\mu_i$ 本身的变异。**标准化残差**（standardized Pearson residual）把 $y_i-\hat\mu_i$ 除以其估计标准误：

$$\text{标准化残差}=\frac{y_i-\hat\mu_i}{SE},\qquad SE=\sqrt{\widehat{\operatorname{var}}(y_i)(1-h_i)},$$

其中 $h_i$ 是杠杆。它同时考虑两类变异，通常优于 Pearson 与偏差残差。$\mu_i$ 大时标准化残差近似标准正态；绝对值大于约 2 或 3 值得关注，但观测多时纯随机也会出现几个。5.2 节会把标准化残差用于 logistic 回归；5.2.6 节说明它们比 Pearson 或偏差残差更能反映残差自由度。

Evolution 数据的标准化残差（按书中输出）为 0.161、−0.352、1.648、−1.500、0.325、0.541、0.221；绝对值都小于 2，没有明显拟合不足。**不要把 `residuals(fit, type="pearson")` 与 `rstandard(fit)` 混为一谈**：前者没有杠杆调整，后者才有；本例中两者数值不同（见 R 附件）。

---

## 3.5 拟合广义线性模型

### 3.5.1 Fisher 得分算法

GLM 的似然方程通常没有闭式解，软件用迭代算法。**Fisher 得分**从参数初值出发，每轮把问题化成一次加权最小二乘：

- 用当前参数算拟合均值 $\hat\mu_i$ 与方差；
- 权重与方差成反比：方差小的地方权重大；
- 用工作反应变量 $z_i$ 对 $X$ 作加权最小二乘，得到新的参数；
- 重复，直到对数似然不再有实际增加。

因此 GLM 的 ML 估计也叫**迭代重加权最小二乘**（iteratively reweighted least squares, IRLS）。对二项 logistic 与泊松对数线性模型（正则链接），Fisher 得分简化为 **Newton–Raphson**：在初值附近用一条有相同斜率与曲率的凹抛物线近似对数似然，取抛物线顶点作为下一次猜测，再重复。

迭代通常几轮收敛。R 对 Evolution 的 logistic 模型报告 3 次；对表 3.1 报告 4 次；对鲎的 identity 链接泊松模型报告 20 次。**迭代次数依赖初值、步长策略与链接，不是模型好坏的指标。** 图 3.4 中从 $(0,0)$ 出发需要 8 次，而 `glm` 用内部初值只需 4 次。

图 3.4 还展示了三种推断在似然函数上的位置：Wald 用 $\hat\beta$ 处的曲率，似然比用两处的竖直距离，得分用 0 处的切线斜率。

### 3.5.2 贝叶斯方法

GLM 的效应参数 $\beta_j$ 可在整个实数轴取值。贝叶斯推断常用多元正态先验；一个简单、相对无信息的选择是每个参数独立 $N(0,\sigma^2)$，$\sigma$ 取较大值（如 10）。

当所有参数用同一个先验标准差时，**应先把定量解释变量标准化**（均值 0、标准差 1），否则先验在不同尺度上含义不同。例如 $x_j$ 从「年」改成「月」，新的 $\beta_j$ 只有原来的 $1/12$；若仍用原来的 $\sigma$，先验就相当于在原尺度上紧了 12 倍。应把 $\sigma$ 乘以 $1/12$，或直接标准化变量。

现代软件用蒙特卡洛模拟使 GLM 的贝叶斯分析可行。本书在 5.4 节（logistic）与 7.2.5 节（对数线性）举例。本章只需建立两个观念：先验必须与变量尺度匹配；后验推断与 ML 推断在大样本、弱先验下通常接近，但在小样本或分离问题上，先验能提供稳定的正则化。

### 3.5.3 GLM：统计分析的统一进路

20 世纪 70 年代中期 GLM 理论把许多模型统一起来：

**表 3.3　统计分析中的广义线性模型**

| 随机成分 | 链接 | 解释变量 | 模型 | 原书章 |
|---|---|---|---|---|
| 正态 | identity | 连续 | 回归 | — |
| 正态 | identity | 分类 | 方差分析 | — |
| 正态 | identity | 混合 | 协方差分析 | — |
| 二项 | logit | 混合 | logistic 回归 | 4–5, 8–10 |
| 多项 | logits | 混合 | 多项 logit | 6, 8–10 |
| 泊松 | log | 混合 | 对数线性 | 7 |

最重要的统一性是：**同一个 Fisher 得分算法对所有这些模型都适用**，不论 $Y$ 取什么分布、用什么链接。软件因此能用一套接口拟合范围极广的模型。

---

## 完整案例：从 Evolution 数据到一份可复算的报告

**问题。** 2016 GSS 中，政治意识形态（1=极保守，7=极自由）是否与「相信人类由早期动物进化而来」相关？

**模型。** 令 $y=1$ 表示相信，$x$ 为意识形态得分。七个二项观测，样本量 48–455。拟合

$$\operatorname{logit}[P(y=1)]=\alpha+\beta x.$$

**结果。**

```text
Coefficients:
            Estimate Std. Error z value Pr(>|z|)
(Intercept) -1.75658    0.20500  -8.569   <2e-16
ideology     0.49422    0.05092   9.706   <2e-16

Null deviance: 113.20  on 6  degrees of freedom
Residual deviance: 3.72  on 5  degrees of freedom
Number of Fisher Scoring iterations: 3
```

**推断。** $\hat\beta=0.494$，$SE=0.051$。Wald $z=9.71$，$z^2=94.21$；似然比 $109.48$（$df=1$）；得分 $104.10$（$df=1$）。三者 P 值都小于 0.0001。Wald 95% CI $(0.394,0.594)$；轮廓似然 CI $(0.396,0.596)$。

**拟合优度。** 残差偏差 $3.72$，$df=5$，$P=0.59$，没有拟合不足的证据。标准化残差绝对值最大 1.65，逐点看也没有异常。

**解释。** 意识形态每向自由端移动 1 分，相信进化论的优势估计乘以 $\exp(0.494)=1.64$。这是**调整了其他变量吗？** 没有——模型只有一个解释变量，所以是边际关联。数据是观察性调查，不能作因果解释；线性 logit 与得分等距也是工作假设。

**报告写法。** 「在 2016 年 GSS 样本中，政治意识形态与相信进化论显著相关（logistic 回归斜率 0.494，SE 0.051；Wald $z=9.71$，$P<0.0001$；似然比 $\chi^2_1=109.48$）。意识形态每增加 1 分，相信进化论的优势估计为原来的 1.64 倍（95% CI 1.49–1.81）。模型残差偏差 3.72（$df=5$，$P=0.59$），未见拟合不足。由于是横断面观察数据，不能推断因果方向。」

置信区间 1.49–1.81 由 $\exp(0.396)$ 与 $\exp(0.596)$ 得到；若用 Wald 区间则约 1.48–1.81。报告时应说明用的是哪一种。

---

## 原书问题记录

1. **Wald $z^2$ 与 $z$ 不自洽。** 书中写 $z=9.71$，随后写 $z^2=96.2$；但 $9.71^2=94.28$，而按书中 $\hat\beta=0.494$、$SE=0.051$ 精确计算为 $94.21$。$96.2$ 对应的 SE 约为 $0.0504$。本课采用 $z^2=94.21$，并保留原书 $9.71$ 的两位小数。这个差异不影响结论，但报告时应以软件输出为准。
2. **「R 不提供恒等链接」的说法需要按版本复核。** 原书 3.2.4 节说 R 的 `glm` 在二项随机成分下不提供 identity 链接；本机 R 4.6.0 实际可以拟合，但必须给初值，且可能不收敛。书中给的替代代码未在 PDF 中完整显示。本课标为「可运行但不推荐」，不把版本差异当成书中错误。
3. **表 3.1 的拟合值有舍入。** 书中线性拟合 0.017、0.057、0.096、0.116，logistic 0.021、0.044、0.093、0.132；本课实跑为 0.01725、0.05680、0.09636、0.11614 与 0.02051、0.04430、0.09305、0.13244。差异来自四舍五入，不是模型不同。
4. **标准化残差的两种口径。** 书中代码写 `rstandard(fit, type="pearson")`，输出值与 `rstandard(fit)` 相同；但 `residuals(fit, type="pearson")`（未做杠杆调整）给出不同数值，例如第一格 0.1437 而非 0.1611。书中没有区分这两件事，读者容易把 `residuals` 当成标准化残差。本课在正文与 R 附件中分别列出。
5. **表 3.2 只印了 12 行。** 完整 173 行不在书中，需用配套数据。本课从 `glmbb` 包取得完整 `crabs` 数据，变量名 `satell`、`width`、`weight` 与书一致；`weight` 单位为克，书中表 3.2 用千克，已除以 1000。
6. **Evolution 输出在书中被截断。** PDF 第 93–94 页只显示了第 5–7 行及部分前四行；本课用第 97 页残差表的七行计数补全。计数与书中样本比例、拟合比例、残差一致，可交叉核对。
7. **迭代次数不可直接比较。** 书中 Evolution 报告 3 次、表 3.1 报告 4 次、鲎 identity 链接报告 20 次；本课手写 IRLS 从 $(0,0)$ 出发对表 3.1 需要 8 次。初值与步长不同，次数就不同；这不是模型或数据的问题。
8. **偏差拟合优度的适用条件。** 书中明确说偏差近似 $\chi^2$ 需要「固定解释水平、每个二项观测的成功与失败计数较多」。未分组 0/1 数据的偏差不能按 $\chi^2_5$ 读 P 值；本课在正文中重复了这一限制。
9. **翻译页头的页码是 PDF 物理页。** 译稿页头写「原书第 80–103 页」，对应 PDF 物理页；印刷页码是 65–88（偏移 15）。本课引用一律用印刷页。
10. **表 3.4 的数据未全部录入。** 原书习题 3.9 的 24 行信用卡数据没有逐行抄进讲义；本课只复算了 $\hat P=0.5$ 对应的收入 33.4 与系数符号的解释（见 R 附件），没有声称重建了完整数据文件。

---

## 练习：先写自己的解释，再展开答案

<div class="exercise"><div class="ex-num">练习 3.1　三个成分</div><p>对下面三个模型，分别写出随机成分、链接函数与线性预测子：(a) 体重对身高的普通回归；(b) 打鼾对心脏病概率的 logistic 回归；(c) 卫星鲎数对甲壳宽度的泊松回归。</p><details><summary>展开答案</summary><div><p>(a) 正态；identity；$\mu=\alpha+\beta x$。(b) 二项；logit；$\log[\pi/(1-\pi)]=\alpha+\beta x$。(c) 泊松；log；$\log\mu=\alpha+\beta x$。三者的随机成分决定方差结构，链接决定效应如何进入线性预测子。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 3.2　线性概率模型的外推</div><p>完投比例数据中，$\hat P(Y=1)=0.6930-0.0662x$。求 $x=12$ 的预测值；logistic 模型在同一 $x$ 给出 0.034。哪一个预测更合理？为什么不能简单地说「线性模型错了」？</p><details><summary>展开答案</summary><div><p>$0.6930-0.0662(12)=-0.1014$，是负概率；logistic 的 0.034 在 $(0,1)$ 内。线性模型在观测范围（$x=0,\ldots,11$）内可能拟合得不错，但它的值域不受约束，外推到 $x=12$ 就越界。说「线性模型在观测范围内是有效的效应概要，但不适合外推」比笼统说「错了」更准确。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 3.3　表 2.6 的线性概率模型</div><p>用得分 $(0,0.5,1.5,4,7)$ 拟合表 2.6，得到 $\hat P=0.00255+0.00110x$。求 $x=0$ 与 $x=7$ 的拟合概率及相对危险度。改用得分 $(0,1,2,3,4)$ 后，$x=0$ 与 $x=4$ 的拟合概率和 RR 是多少？结果对得分敏感吗？</p><details><summary>展开答案</summary><div><p>原得分：$\hat P(0)=0.002554$，$\hat P(7)=0.010228$，RR $=4.005$。改用 $0$–$4$：$\hat P(0)=0.002604$，$\hat P(4)=0.004635$，RR $=1.780$。RR 从 4.0 降到 1.78，说明线性概率模型的斜率与 RR 对得分间距敏感；同一组数据换一把尺子，结论的量级会变。这正是需要报告得分定义、并用 logistic 模型复核的原因。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 3.4　两种模型的拟合值</div><p>表 3.1 中，$x=3$ 处线性概率与 logistic 的拟合概率分别是多少？用表中的系数计算，保留四位小数。为什么两者在 $x=0$ 与 $x=5$ 处差异更大？</p><details><summary>展开答案</summary><div><p>线性：$0.01725+0.01978(3)=0.07659$。logistic：$\operatorname{logit}^{-1}(-3.86625+0.39734(3))=\operatorname{logit}^{-1}(-2.67423)=0.06426$。在两端，logistic 曲线弯曲，线性近似偏离；在中间概率约 0.05–0.10 的窄范围内，两者接近。表中 $x=0$：0.0172 对 0.0205；$x=5$：0.1161 对 0.1324，差异约 0.016。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 3.5　泊松模型的乘性效应</div><p>鲎的宽度模型为 $\log\hat\mu=-3.305+0.164x$。求 $x=26.3$ 与 $x=27.3$ 的拟合均值；解释 $\exp(0.164)$；若宽度增加 5 cm，均值乘以多少？</p><details><summary>展开答案</summary><div><p>$\hat\mu(26.3)=2.745$，$\hat\mu(27.3)=3.234$。$\exp(0.164)=1.178$：每增加 1 cm，估计均值乘以 1.178，即增加 17.8%。增加 5 cm 时乘 $1.178^5=2.27$，约为原来的 2.27 倍。注意这是乘性效应，不是「每厘米增加 0.178 只」。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 3.6　Wald 与似然比</div><p>Evolution 数据中 $\hat\beta=0.494$、$SE=0.051$。算 Wald $z$ 与 $z^2$；若似然比统计量为 109.48，为什么它不等于 $z^2$？在什么情况下两者会更接近？</p><details><summary>展开答案</summary><div><p>$z=9.706$，$z^2=94.21$。Wald 只用 $\hat\beta$ 处的曲率，似然比用两处的对数似然差；似然函数不对称或样本不够大时，两者不同。$n\to\infty$ 且 $\hat\beta$ 离 0 不太远时，二次近似变好，两者趋于一致。本例 $z^2=94.21$ 与 LR $=109.48$ 的差距提示似然函数在 0 与 $\hat\beta$ 之间并不完全二次。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 3.7　偏差与拟合优度</div><p>Evolution 模型的空模型偏差 113.20（$df=6$），残差偏差 3.72（$df=5$）。求偏差差与自由度差；P 值约多少？这个 P 值检验的是什么？能否据此说「模型是因果正确的」？</p><details><summary>展开答案</summary><div><p>差 $=109.48$，$df=1$；$\chi^2_1$ 的右尾 P 约 $1.3\times10^{-25}$。它检验 $H_0:\beta=0$（意识形态无效应），不是因果正确性。P 值小只说明线性 logit 斜率不为 0 的证据强；模型是否因果正确、是否遗漏混杂、得分是否等距，都不是这个检验能回答的。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 3.8　残差的口径</div><p>某观测 $y_i=30$，$\hat\mu_i=20$。分别算原始残差、Pearson 残差（泊松）与近似标准化残差（忽略杠杆）。若杠杆 $h_i=0.2$，标准化残差变成多少？哪个更能判断「30 算不算大」？</p><details><summary>展开答案</summary><div><p>原始残差 $10$；Pearson $=10/\sqrt{20}=2.236$；忽略杠杆的标准化也是 2.236。若 $h_i=0.2$，$SE=\sqrt{20(0.8)}=4$，标准化残差 $=10/4=2.5$。原始残差没有尺度，Pearson 只考虑 $y$ 的变异，标准化同时考虑 $\hat\mu$ 的变异与杠杆；判断「大不大」应看标准化残差，并结合观测数与多重比较。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 3.9　过离散</div><p>鲎宽度模型的 Pearson $X^2/df=3.18$。这个比值说明什么？若忽略过离散，Wald 标准误、P 值与区间会怎样偏？列出至少两种处理办法。</p><details><summary>展开答案</summary><div><p>比值远大于 1，说明观测方差约为泊松方差的 3 倍，模型低估了变异。忽略它会使 SE 偏小、P 值偏小、区间偏窄，显著性被高估。处理办法：拟泊松（用 Pearson $X^2/df$ 估计离散参数并放大 SE）、负二项 GLM、稳健（sandwich）标准误；也可加入遗漏的解释变量或随机效应，从异质性来源上建模。第 7 章 7.6 节会展开。</p></div></details></div>

<div class="exercise"><div class="ex-num">练习 3.10　判断对错</div><p>(a) 普通正态回归是 GLM 的特例，随机成分为正态、链接为 identity。(b) GLM 要求 $Y$ 的方差在所有解释变量取值下恒定，才能得到 ML 估计。(c) 未分组二元数据的偏差可以按 $\chi^2$ 读拟合优度 P 值。(d) 迭代次数越少说明模型越好。</p><details><summary>展开答案</summary><div><p>(a) 对。(b) 错。GLM 的方差由随机成分决定，随均值变化；ML 估计不要求方差恒定。要求方差恒定的是普通最小二乘的经典假设，不是 GLM 的一般要求。(c) 错。未分组 0/1 数据的偏差零分布不是 $\chi^2$；需要分组且每组成功/失败计数较多时才近似。(d) 错。迭代次数取决于初值、步长与链接，不是模型拟合优劣的指标。</p></div></details></div>

---

## 英汉术语

| 中文 | English | 本章含义 |
|---|---|---|
| 广义线性模型 | generalized linear model (GLM) | 随机成分、线性预测子、链接三部分组成的模型族 |
| 随机成分 | random component | 指明 $Y$ 的分布与独立性假设 |
| 线性预测子 | linear predictor | $\alpha+\sum\beta_jx_j$ |
| 链接函数 | link function | 把 $\mu=E(Y)$ 与线性预测子连接起来的 $g$ |
| 正则链接 | canonical link | 以分布的自然参数作为 $g(\mu)$ |
| 自然参数 | natural parameter | 正态为均值，二项为 logit，泊松为 log |
| 恒等链接 | identity link | $g(\mu)=\mu$ |
| logit 链接 | logit link | $g(\mu)=\log[\mu/(1-\mu)]$ |
| 对数链接 | log link | $g(\mu)=\log\mu$ |
| 线性概率模型 | linear probability model | 二项反应 + identity 链接 |
| logistic 回归 | logistic regression | 二项反应 + logit 链接 |
| logit 模型 | logit model | logistic 回归的另一个名称 |
| 分组数据 | grouped data | 每个协变量组合一行，记录成功/失败计数 |
| 未分组数据 | ungrouped data | 每个受试者一行，反应为 0/1 |
| 泊松分布 | Poisson distribution | 计数分布，均值=方差 |
| 泊松对数线性模型 | Poisson loglinear model | 泊松反应 + log 链接 |
| 乘性效应 | multiplicative effect | $\exp(\beta)$，$x$ 每增 1 单位均值所乘的因子 |
| 加性效应 | additive effect | identity 链接下均值的变化量 |
| 过离散 | overdispersion | 数据方差大于模型所假设的方差 |
| 异质性 | heterogeneity | 个体间未观测差异，混合泊松造成过离散 |
| Wald 检验 | Wald test | 用 $\hat\beta/SE$ 的检验 |
| 似然比检验 | likelihood-ratio test | $2(L_1-L_0)$ |
| 得分检验 | score test | 用零假设处对数似然斜率的检验 |
| 轮廓似然区间 | profile likelihood interval | 由似然比检验反演得到的区间 |
| 偏差 | deviance | $2(L_S-L_M)$，与饱和模型比较的似然比 |
| 饱和模型 | saturated model | 每个观测一个参数、完美拟合的模型 |
| 残差自由度 | residual df | 观测数减模型参数数 |
| 偏差分析 | analysis of deviance | 用偏差差比较嵌套模型 |
| Pearson 残差 | Pearson residual | $(y-\hat\mu)/\sqrt{\operatorname{var}(y)}$ |
| 偏差残差 | deviance residual | 分解偏差的残差 |
| 标准化残差 | standardized residual | 除以含杠杆的估计标准误 |
| 杠杆 | leverage | 观测对自身拟合值的影响程度 |
| Fisher 得分 | Fisher scoring | 每轮解加权最小二乘的拟合算法 |
| 迭代重加权最小二乘 | iteratively reweighted least squares | Fisher 得分的另一名称 |
| Newton–Raphson | Newton–Raphson algorithm | 用二次近似求似然最大值的算法 |
| 贝叶斯 GLM | Bayesian GLM | 对 $\beta$ 设先验、用后验推断的 GLM |
| 多项 logit | multinomial logit | 多类别反应的 GLM |
| 对数线性模型 | loglinear model | 计数反应 + log 链接的模型 |

---

## 易错点

- **把链接当成对 $Y$ 的变换。** logit 链接是对 $E(Y)$ 的函数建模，不是把 0/1 数据变成连续数据；$Y$ 的分布仍是二项。
- **认为 GLM 要求方差恒定。** 方差由随机成分决定，二项方差 $\mu(1-\mu)$、泊松方差 $\mu$ 都随均值变；GLM 恰恰允许非恒定方差。
- **用线性概率模型外推。** 它在观测范围内可以拟合得好，但线性预测子无界，外推会产生负概率或大于 1 的概率；习题 3.2 的 2024 年预测就是反例。
- **把 logit 斜率直接读成概率变化。** $\beta$ 是 log 优势的变化；概率变化量依赖起点，需用 $\operatorname{logit}^{-1}$ 计算。
- **把 $\exp(\beta)$ 一律叫风险比。** 泊松模型里它是均值比；logistic 模型里它是优势比；只有在稀有事件且对照组风险可忽略时，优势比才近似风险比。
- **以为分组与未分组数据会给出不同拟合。** 似然相同，ML 估计与 SE 相同；变的只是数据文件的行数与计算方式。
- **对未分组二元数据读偏差 P 值。** 偏差的 $\chi^2$ 近似需要分组且每组计数较多；0/1 数据的偏差不能按 $\chi^2$ 解释。
- **用偏差比较非嵌套模型。** 偏差差只对嵌套模型有似然比解释；非嵌套模型要用 AIC、交叉验证或其他准则。
- **把 Pearson 残差与标准化残差混同。** 前者没有杠杆调整，后者有；`residuals(type="pearson")` 与 `rstandard()` 不是同一个量。
- **用迭代次数判断模型好坏。** 迭代次数由初值、步长、链接决定，不反映拟合优度或效应大小。
- **忽略过离散。** 泊松模型在计数数据上常低估 SE；Pearson $X^2/df$ 远大于 1 时，应改用拟泊松、负二项或稳健 SE。
- **把观察性关联当因果。** Evolution 例子的 $\beta>0$ 只说明关联；调查数据可能有教育、宗教、年龄等混杂。
- **先验尺度不随变量单位调整。** 把 $x$ 从年改成月，$\beta$ 变成 $1/12$；若先验 $\sigma$ 不变，先验强度就变了 12 倍。标准化变量或同步缩放 $\sigma$。
- **在分离或极端效应下迷信 Wald。** 分离时 $\hat\beta$ 与 SE 都可能发散，Wald P 值无意义；应使用似然比、惩罚似然或贝叶斯方法。
- **把「拟合优度 P 大」当成「模型正确」。** P 大只说明没有足够证据拒绝当前模型；它不证明没有遗漏变量、没有错误链接、没有因果问题。

---

## 复习清单

- [ ] 我能不看书画出 GLM 的三个成分，并各举一个二项与泊松的例子。
- [ ] 我能写出 identity、log、logit 三个链接及其反函数，并说明各自的值域。
- [ ] 我能解释「正则链接」与「自然参数」，并说出三个分布的自然参数。
- [ ] 我能写出线性概率模型，说明它的结构缺陷，并给出一个外推越界的例子。
- [ ] 我能由 (3.1) 与 logit 形式互相推导，解释 $\beta$ 的符号与陡峭程度。
- [ ] 我能解释为什么 logistic 模型不需要对 $Y$ 作变换。
- [ ] 我能区分分组与未分组二元数据，并说明它们为什么给出相同拟合。
- [ ] 我能写出泊松对数线性模型，并用 (3.2) 计算给定 $x$ 的拟合均值。
- [ ] 我能把 $\exp(\beta)$ 解释为乘性效应，并与 identity 链接的加性效应比较。
- [ ] 我能说明泊松分布「均值=方差」的含义，以及它为什么容易导致过离散。
- [ ] 我能用异质性混合解释过离散，并说出至少两种处理办法。
- [ ] 我能写出 Wald、似然比、得分三个统计量，并说清它们使用似然函数的哪一部分。
- [ ] 我能构造 Wald 区间与轮廓似然区间，并解释两者何时接近、何时不同。
- [ ] 我能说明小样本、大效应或分离时 Wald 方法为什么可能失效。
- [ ] 我能定义偏差、饱和模型与残差自由度，并解释偏差拟合优度的适用条件。
- [ ] 我能用偏差差比较嵌套模型，并把它与似然比统计量对应起来。
- [ ] 我能区分原始残差、Pearson 残差、偏差残差与标准化残差。
- [ ] 我能解释标准化残差的分母为什么包含杠杆，以及 $|残差|>2$ 或 3 的含义与局限。
- [ ] 我能描述 Fisher 得分与 IRLS 的一轮步骤，并解释「方差小的地方权重大」。
- [ ] 我能说明迭代次数为什么不是模型性质，并举出初值影响次数的例子。
- [ ] 我能说明贝叶斯 GLM 的先验尺度问题，以及为什么要标准化定量解释变量。
- [ ] 我能背出表 3.3 的六种 GLM，并说明它们共同的拟合算法。
- [ ] 我能把 Evolution 案例完整复述为「模型—推断—拟合优度—残差—解释边界」五步。
- [ ] 我能指出本章至少三个「看起来像错误、其实是舍入或软件差异」的细节。

> **下一讲**：[第 4 章　Logistic 回归](04-logistic-regression.html) —— 本章给出二元 GLM 的骨架；下一讲展开系数的解释、多变量调整、预测与模型评价。

---

> **原书对应**：第 3 章「Generalized Linear Models」，印刷页 65–88（PDF 物理页 80–103）。公式 (3.1)–(3.3)、表 3.1–3.3 已对照 PDF；表 3.2 的 12 行与习题数据按 PDF 转录；表 3.4 只取用于解释的数值。R 复算见 `code/chapter-03.R`，在 R 4.6.0 实际执行；鲎的完整 173 行数据取自 R 包 `glmbb`，已在本次制作时从 CRAN 安装。翻译页头所标「原书第 80–103 页」是 PDF 物理页，不是印刷页。
