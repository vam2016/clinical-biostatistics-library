# 第 9 章　相关聚类反应的边际模型

## 学习目标

读完这一讲，你应该能够：

1. 说明什么是**聚类**（cluster）：同一个体的重复测量、同一家庭的兄弟姐妹、同一医院的病人；
2. 写出聚类二元反应的边际主效应模型，并解释 $\beta_t$ 与 $\gamma$ 的总体平均含义；
3. 写出对应的个体特定模型，说明 $\alpha_i$ 如何吸收个体异质性，以及为什么两个模型的效应不同；
4. 复述 GEE 的五个步骤：边际模型、方差函数、工作相关、估计方程、稳健标准误；
5. 区分 independence、exchangeable、AR(1) 与 unstructured 四种工作相关结构，并说明「工作」二字的含义；
6. 解释 naive 标准误与 robust（三明治）标准误的差别，以及群间效应与群内效应为什么朝相反方向变化；
7. 用 `geepack`/`gee` 拟合二元 GEE，用 Wald 检验做调整后的整体检验；
8. 用 `multgee` 拟合有序多项 GEE，解释累积 logit 的交互效应与局部优势比；
9. 写出一阶马尔可夫转移模型，说明它与边际模型在解释和效应大小上的区别；
10. 区分 MCAR、MAR 与 MNAR，说明完整病例分析、GEE、ML 与多重填补各自依赖什么假设。

## 先修检查

这一讲默认你已经掌握：

- **第 4 讲**：logistic 回归、优势比、Wald 与似然比检验；
- **第 6 讲**：累积 logit、比例优势、基线类别 logit；
- **第 8 讲**：配对数据、边际模型与个体特定模型、McNemar、条件 logistic、准对称；
- **第 3 讲**：GLM 的链接函数、方差函数、迭代加权最小二乘。

如果「边际」与「条件」还分不清，先回看第 8 讲 8.2 节。本讲把「配对」推广到「一个 cluster 内有 $T$ 次观测」，核心思想没有变，只是相关结构从 $2\times2$ 变成 $T\times T$。

---

## 学习定位

本讲对应原书第 9 章，**印刷页 253–272**，PDF 物理页 268–287（偏移 15）。译稿页眉写「原书第 268–287 页」，仍是 PDF 物理页。

第 7 章把关联结构放进列联表，第 8 章处理「同一个人测两次」。本章把这两条线合起来：**反应按 cluster 相关，同时又要纳入解释变量**。典型场景：

- 纵向研究：每个病人在多个时点测量；
- 家庭研究：同一家庭的多个孩子；
- 整群抽样：同一学校、同一医院的一组病人；
- 交叉试验：同一受试者在多个周期接受不同治疗。

这些数据的共同点是：cluster 内的观测正相关。忽略它，点估计可能还对，但标准误会错——而且错的方向有规律：**群间效应（如男女比较）的 SE 偏小，群内效应（如前后比较）的 SE 偏大**。本章的主线就是理解并修正这件事。

本讲 R 输出来自 `code/chapter-09.R` 在 R 4.6.0 的实跑。表 9.1、9.2、9.3、9.4 按 PDF 转录并核对合计。`geepack`、`gee`、`multgee` 为本次从 CRAN 安装，全部数值可直接复现；安装信息写入 README 与进度记录。

---

## 9.1 边际模型与个体特定模型

### 9.1.1 聚类与边际模型

把一个 cluster 内的反应记为 $(Y_1,\ldots,Y_T)$。$T$ 可以是个体重复测量的次数，也可以是家庭内孩子数。对二元反应，边际模型只描述每个 $P(Y_t=1)$ 如何依赖解释变量：

$$
\operatorname{logit}[P(Y_t=1)]=\alpha+\beta_t+\gamma x,
\qquad t=1,\ldots,T.
$$

这里 $\beta_t$ 是时点/情形效应，$\gamma$ 是协变量效应。为了可识别，软件会对 $\beta_t$ 施加约束，例如 $\beta_1=0$。

**关键点**：模型只涉及**边际概率** $P(Y_t=1)$，不涉及 $(Y_1,\ldots,Y_T)$ 的联合分布。两个时点的反应可以任意相关，只要各自的边际均值服从这个模型。这就是「边际」的含义：把 cluster 内的相关「积分掉」，只看总体平均。

对第 8 讲的配对数据，$T=2$，这个模型退化为式 (8.2)。本章把它推广到 $T>2$，并允许协变量。

### 9.1.2 例：三种情形下的堕胎意见

表 9.1 是 1850 位美国成年人对三种情形下堕胎合法化的态度：

| 性别 | (1,1,1) | (1,1,0) | (0,1,1) | (0,1,0) | (1,0,1) | (1,0,0) | (0,0,1) | (0,0,0) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 男 | 342 | 26 | 6 | 21 | 11 | 32 | 19 | 356 |
| 女 | 440 | 25 | 14 | 18 | 14 | 47 | 22 | 457 |

三种情形是：(1) 家庭收入极低、无力再抚养孩子；(2) 女性未婚且不愿与该男子结婚；(3) 女性因任何理由想要堕胎。每个个体贡献三次观测，构成一个 cluster。男 813 人、女 1037 人，合计 1850 人、5550 条观测。

设 $x=1$ 为女性、$0$ 为男性，边际主效应模型为

$$
\operatorname{logit}[P(Y_t=1)]=\alpha+\beta_t+\gamma x,
\qquad t=1,2,3.
$$

软件取 $\beta_3=0$ 后，$\beta_1$ 比较情形 1 与情形 3，$\beta_2$ 比较情形 2 与情形 3。

**估计值**（把 5550 条观测当独立，即 independence GEE 的 naive 结果）：

| 参数 | 估计 | 朴素 SE | $z$ | $P$ |
|---|---:|---:|---:|---:|
| 截距 | $-0.1254$ | 0.0556 | $-2.26$ | 0.024 |
| 情形 1 vs 3 | $0.1493$ | 0.0658 | 2.27 | 0.023 |
| 情形 2 vs 3 | $0.0520$ | 0.0658 | 0.79 | 0.430 |
| 女性 vs 男性 | $0.0036$ | 0.0541 | 0.07 | 0.947 |

点估计告诉我们：情形 1 的支持率略高（$e^{0.149}=1.16$），情形 2 与情形 3 接近，性别差异几乎为零。但**这些标准误是错的**：它们把同一个人的三次回答当成了三个独立的人。稳健标准误见 9.2.3。

### 9.1.3 个体特定模型

对应的个体特定模型为

$$
\operatorname{logit}[P(Y_{it}=1\mid \alpha_i)]
=\alpha_i+\beta_t+\gamma x_i.
$$

每个人有自己的截距 $\alpha_i$，反映他/她总体上的支持倾向。$\beta_t$ 是**同一个体**在情形 $t$ 与情形 1 之间的条件对数优势比。$\gamma$ 是性别效应：它比较 $\alpha_i$ 相同的两个人（一个反事实），因此是「调整个体倾向后」的群间效应；它不能理解为同一个人的体内变化，也不是「同性别内部」的差异。

对第 8 讲的配对数据，个体特定模型的条件 ML 给出 $n_{12}/n_{21}$；对 $T>2$，条件似然更复杂，但思想相同：每个个体的 $\alpha_i$ 在条件似然中被消掉，剩下的信息来自个体内的比较。

**边际与个体特定的区别，可以总结成三句话**：

1. 边际模型比较**两个总体分布**；个体特定模型比较**同一个体内的两次反应**。
2. 边际效应是总体平均的；个体特定效应是条件于个体的。
3. 当个体异质性大时，边际优势比更接近 1；这不是偏倚，而是「平均」的数学后果（不可合并性）。

本章其余部分只讨论边际模型；第 10 章讨论个体特定模型（随机效应）。

### 交互演示：边际曲线与个体曲线

<div class="viz" id="viz-marginal" data-viz>
<div class="viz-head"><p class="viz-title">图 9.1　个体特定曲线与总体平均曲线</p><p class="viz-sub">教学构造。每个个体有自己的截距 $\alpha_i$，共同斜率 $\beta$；粗线是把个体曲线按 $\alpha_i\sim N(0,\sigma^2)$ 平均后的边际曲线。拖动 $\beta$ 与 $\sigma$，观察边际优势比如何被拉向 1。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="mg-beta">个体特定斜率 $\beta$ <output id="mg-beta-out">1.50</output></label><input type="range" id="mg-beta" min="0.2" max="3" step="0.05" value="1.5"></div>
<div class="ctl"><label for="mg-sd">个体异质性 $\sigma$ <output id="mg-sd-out">1.00</output></label><input type="range" id="mg-sd" min="0" max="2.5" step="0.05" value="1"></div>
</div><div id="mg-plot"></div>
<div class="viz-readout" id="mg-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-3)"></span>五个代表性个体</span><span class="item"><span class="swatch" style="background:var(--series-1)"></span>总体平均（边际）曲线</span></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-marginal');
    if(!host||!window.CDAChart) return;
    var C=window.CDAChart.Chart;
    function logistic(z){return 1/(1+Math.exp(-z));}
    function marginal(x,b,sd){
      if(sd<1e-6) return logistic(b*x);
      var lo=-6*sd, hi=6*sd, n=121, num=0, den=0;
      for(var k=0;k<n;k++){
        var a=lo+(hi-lo)*k/(n-1);
        var w=Math.exp(-a*a/(2*sd*sd));
        num+=w*logistic(a+b*x); den+=w;
      }
      return num/den;
    }
    function draw(){
      var b=+document.getElementById('mg-beta').value;
      var sd=+document.getElementById('mg-sd').value;
      document.getElementById('mg-beta-out').textContent=b.toFixed(2);
      document.getElementById('mg-sd-out').textContent=sd.toFixed(2);
      var c=new C(document.getElementById('mg-plot'),{
        height:340,xDomain:[-2,2],yDomain:[0,1],
        xLabel:'暴露 / 时点（标准化）',yLabel:'P(Y = 1)',
        xTickValues:[-2,-1,0,1,2],yTickValues:[0,0.25,0.5,0.75,1],
        yFormat:function(v){return v.toFixed(2)}
      });
      c.setScales([-2,2],[0,1]).axes();
      var mult=[-1.5,-0.75,0,0.75,1.5];
      for(var k=0;k<mult.length;k++){
        var a=mult[k]*sd, pts=[];
        for(var j=0;j<=40;j++){var x=-2+4*j/40;pts.push([x,logistic(a+b*x)]);}
        c.line(pts,{color:'var(--series-3)',width:1.2,opacity:0.55});
      }
      var mp=[];
      for(var j2=0;j2<=60;j2++){var x2=-2+4*j2/60;mp.push([x2,marginal(x2,b,sd)]);}
      c.line(mp,{color:'var(--series-1)',width:3});
      var p0=marginal(0,b,sd), p1=marginal(1,b,sd);
      var mor=(p1/(1-p1))/(p0/(1-p0));
      document.getElementById('mg-read').innerHTML=
        '<p>个体特定优势比 $e^{\\beta}='+Math.exp(b).toFixed(2)+'$；边际优势比 $='+mor.toFixed(2)+'$。</p>'+
        '<p>当 $\\sigma='+sd.toFixed(2)+'$ 时，边际 OR '+(mor<Math.exp(b)-0.01?'小于':'接近')+'个体 OR。异质性越大，平均曲线越平，边际 OR 越靠近 1。</p>'+
        '<p>这不是估计偏倚：两个参数回答不同问题。边际模型估的是总体平均效应，个体特定模型估的是同一个体内的条件效应。</p>';
    }
    host.__redraw=draw;
    host.querySelectorAll('input[type=range]').forEach(function(s){s.addEventListener('input',draw)});
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>

---

## 9.2 边际建模：GEE 进路

### 9.2.1 准似然

GLM 的似然方程只通过**方差函数** $\operatorname{var}(Y\mid x)$ 依赖分布假设。准似然（quasi-likelihood）把这个事实推到极限：不指定 $Y$ 的完整分布，只指定均值与方差的关系，然后解估计方程。

- 二元反应：$E(Y)=\pi$，$\operatorname{var}(Y)=\pi(1-\pi)$；
- 计数反应：$\operatorname{var}(Y)=\mu$；
- 过离散：$\operatorname{var}(Y)=\phi\,\mu(1-\mu)$，$\phi$ 由数据估计。

准似然允许方差偏离标准分布，也允许相关。对聚类数据，估计方程从「每个观测一个方程」变成「每个 cluster 一组方程」，这就是 GEE。

### 9.2.2 GEE 的步骤与工作相关

GEE 的五个步骤：

1. **边际模型**：选链接函数，写线性预测子，例如 $\operatorname{logit}[P(Y_t=1)]=\alpha+\beta_t+\gamma x$。
2. **方差函数**：按数据类型选，例如二元用 $\mu(1-\mu)$。
3. **工作相关矩阵**：对 $\operatorname{corr}(Y_s,Y_t)$ 作一个有依据的猜测。
4. **解估计方程**：用边际模型、方差与工作相关构造广义估计方程，解出 $\hat\beta$。
5. **稳健标准误**：用经验协变（三明治）修正，即使工作相关猜错，SE 仍近似有效。

四种常见工作相关结构（$T=3$ 为例）：

- **independence**：非对角全为 0。等价于把观测当独立，点估计与普通 GLM 相同，但 GEE 仍给稳健 SE。
- **exchangeable**（可交换/等相关）：所有非对角都等于同一个 $\rho$：
$$
\begin{pmatrix}
1&\rho&\rho\\
\rho&1&\rho\\
\rho&\rho&1
\end{pmatrix}.
$$
- **AR(1)**：$\operatorname{corr}(Y_s,Y_t)=\rho^{|t-s|}$，间隔越远相关越弱。
- **unstructured**：每对相关都不同，需要 $T(T-1)/2$ 个参数。

**「工作」是什么意思？** 它只是估计方程里的一个权重猜测，不是最终模型的一部分。点估计对工作相关的误设**稳健**（一致性），稳健 SE 也近似稳健；工作相关选得好，效率更高、naive SE 更接近真实。选得不好，点估计仍对，但 naive SE 会错，必须看 robust SE。

实践中，除非有明确的时间结构，默认用 **exchangeable**：它只估一个相关参数，$T$ 大时也不至于参数爆炸。

### 交互演示：工作相关矩阵与两种标准误

<div class="viz" id="viz-working" data-viz>
<div class="viz-head"><p class="viz-title">图 9.2　工作相关矩阵：naive SE 变，robust SE 不变</p><p class="viz-sub">数据为表 9.1 的堕胎意见。切换工作相关结构，观察 $3\times3$ 矩阵与情形 1 系数的两种 SE。independence 的 naive SE 是 0.0659，exchangeable 降到 0.0281；robust SE 始终约 0.0297。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="wk-struct">工作相关结构</label><select id="wk-struct"><option value="ind" selected>independence</option><option value="exch">exchangeable</option><option value="unstr">unstructured</option></select></div>
</div><div id="wk-plot"></div>
<div class="viz-readout" id="wk-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>相关越强，颜色越深</span></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-working');
    if(!host||!window.CDAChart) return;
    var C=window.CDAChart.Chart;
    var mats={
      ind:[[1,0,0],[0,1,0],[0,0,1]],
      exch:[[1,0.8173,0.8173],[0.8173,1,0.8173],[0.8173,0.8173,1]],
      unstr:[[1,0.8248,0.7959],[0.8248,1,0.8313],[0.7959,0.8313,1]]
    };
    var naive={ind:0.06585,exch:0.02814,unstr:null};
    var robust={ind:0.02974,exch:0.02974,unstr:0.02974};
    function draw(){
      var key=document.getElementById('wk-struct').value, M=mats[key];
      var c=new C(document.getElementById('wk-plot'),{
        height:340,xDomain:[0.4,3.6],yDomain:[0.4,3.6],
        xLabel:'列类别',yLabel:null,
        xTickValues:[1,2,3],yTickValues:[1,2,3],
        xFormat:function(v){return '情形'+Math.round(v)},
        yFormat:function(v){return '情形'+(4-Math.round(v))}
      });
      c.setScales([0.4,3.6],[0.4,3.6]).axes();
      for(var r=0;r<3;r++)for(var s=0;s<3;s++){
        var v=M[r][s], y=3-r;
        var op=0.12+0.78*Math.abs(v);
        c.rect(s+1-0.42,y-0.42,0.84,0.84,{color:'var(--series-1)',opacity:op,radius:6});
        c.label(s+1,y,v.toFixed(3),{anchor:'middle',color:Math.abs(v)>0.5?'var(--surface-1)':'var(--ink-2)'});
      }
      var nv=naive[key];
      document.getElementById('wk-read').innerHTML=
        '<p>工作相关：'+(key==='ind'?'非对角为 0':key==='exch'?'所有非对角为 0.817':'三对分别为 0.825、0.796、0.831')+'。</p>'+
        '<p>情形 1 系数的 naive SE $='+(nv===null?'未计算（geepack 只报稳健 SE）':nv.toFixed(4))+'$；robust SE $='+robust[key].toFixed(4)+'$。</p>'+
        '<p>工作相关只是估计方程中的权重：换结构会改变 naive SE，点估计与 robust SE 基本不变。</p>';
    }
    host.__redraw=draw;
    document.getElementById('wk-struct').addEventListener('change',draw);
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>

### 9.2.3 堕胎数据的 GEE 分析

用 `gee` 包拟合 independence 与 exchangeable：

```
independence：sit1 0.1493（naive SE 0.0658；robust SE 0.0297）
              sit2 0.0520（naive 0.0659；robust 0.0270）
              gender 0.0036（naive 0.0542；robust 0.0878）

exchangeable：sit1 0.1493（naive 0.0281；robust 0.0297）
              sit2 0.0520（naive 0.0282；robust 0.0270）
              gender 0.0034（naive 0.0879；robust 0.0878）
              工作相关 0.8173
```

三个现象：

1. **点估计几乎不变**：independence 与 exchangeable 的 sit1 都是 0.14935。这是 GEE 的稳健性。
2. **群内效应的 naive SE 被高估**：sit1 从 0.0658（independence）降到 0.0281（exchangeable），robust 是 0.0297。因为同一个人的三次回答高度相关（0.817），三次回答提供的独立信息远少于三条独立观测；independence 的 naive SE 把冗余信息当新信息，所以偏大。
3. **群间效应的 naive SE 被低估**：gender 从 0.0542（independence）升到 0.0879（exchangeable），robust 是 0.0878。因为性别是**个体间**变量，同一 cluster 内的三次回答对「男女差异」没有额外信息；正相关使有效样本量从 5550 缩回 1850，SE 变大。

**这就是本章最重要的直觉**：

- **群内效应**（不同情形、不同时点的比较）受益于聚类内的对照，相关越强，SE 越小；
- **群间效应**（不同性别、不同治疗组的比较）受制于 cluster 数，相关越强，SE 越大。

**调整性别后的情形效应**：用 `geepack` 的 Wald 检验：

```
gender              df=1  X2=0.0017  P=0.968
factor(situation)   df=2  X2=26.017  P=2.2e-06
```

Wald $=26.02$（$df=2$）给出极强证据：调整性别后，三种情形的支持率并不相同。注意这是 **Wald** 检验，不是似然比——GEE 没有似然，9.2.4 会解释。

性别 × 情形交互：Wald $=1.095$（$df=2$，$P=0.578$），没有显著改善。原书说「这样的模型拟合并未显著更好」，与我们的结果一致。

### 9.2.4 GEE 的局限

GEE 没有完整联合分布，因此：

- **没有似然函数**，估计不是 ML；
- **没有偏差（deviance）**，不能用偏差差做似然比检验；
- 模型比较与参数推断主要靠 **Wald**，依赖大样本正态近似；
- 小样本时，经验（robust）SE 往往**低估**真实 SE；群数很少时尤其明显。

所以报告 GEE 时，不要写「残差偏差」「似然比检验」；应写「Wald 检验」「稳健（三明治）标准误」，并说明 cluster 数与每群观测数。

---

## 9.3 聚类多项反应的边际建模

### 9.3.1 失眠研究：累积 logit GEE

表 9.2 是 239 位失眠患者的两周双盲试验。反应是入睡时间的有序四分类（<20、20–30、30–60、>60 分钟），治疗前与治疗后各测一次。试验药组 119 人，安慰剂组 120 人。

表 9.3 是四个治疗 × 时点组合的边际分布（本课复算）：

| 治疗 | 时点 | <20 | 20–30 | 30–60 | >60 |
|---|---|---:|---:|---:|---:|
| 试验药 | 初始 | 0.101 | 0.168 | 0.336 | 0.395 |
| 试验药 | 随访 | 0.336 | 0.412 | 0.160 | 0.092 |
| 安慰剂 | 初始 | 0.117 | 0.167 | 0.292 | 0.425 |
| 安慰剂 | 随访 | 0.258 | 0.242 | 0.292 | 0.208 |

从初始到随访，两组的入睡时间都向下移动；试验药的移动更大，提示交互。

设 $t=0$ 为初始、$t=1$ 为随访，$x=1$ 为试验药、$x=0$ 为安慰剂。累积 logit 边际模型：

$$
\operatorname{logit}[P(Y_t\le j)]
=\alpha_j+\beta_1 t+\beta_2 x+\beta_3(t\times x),
\qquad j=1,2,3.
$$

它假定比例优势：效应对每个切点相同。

用 `multgee`（`LORstr="independence"`，即局部优势比 = 1）拟合：

| 参数 | 估计 | 稳健 SE（san.se） | $z$ | $P$ |
|---|---:|---:|---:|---:|
| occasion | 1.038 | 0.168 | 6.19 | $<0.001$ |
| treat | 0.034 | 0.238 | 0.14 | 0.888 |
| occasion:treat | 0.708 | 0.244 | 2.91 | 0.004 |

**解释**：

- 初始时（$t=0$），治疗效应为 $e^{0.034}=1.03$：两组分布几乎相同，符合随机化预期；
- 随访时（$t=1$），治疗效应为 $e^{0.034+0.708}=2.10$：试验药组「在某一时点前入睡」的优势是安慰剂组的 2.10 倍；
- 交互 $z=0.708/0.244=2.91$，$P=0.004$：治疗效应随时间出现，证据强。

**与朴素分析的对比**：如果把 478 条观测当独立，点估计完全相同（0.708），但交互的 SE 是 **0.334** 而不是 0.244。配对正相关使群内效应更精确；忽略它会把 SE 高估约 37%。

**边际均值**：用评分 (10,25,45,75)：

- 初始：试验药 50.0，安慰剂 50.3；
- 初始 − 随访：试验药 22.2，安慰剂 13.0。

这与累积 logit 的结论一致，而且更容易向临床读者解释。

### 9.3.2 局部优势比与 `multgee`

对多项反应，相关系数不太好用：二元相关的范围受边际概率限制，多项相关更别扭。`multgee` 改用**局部优势比**（local odds ratio）描述相邻类别之间的关联：

$$
\theta_{ab}=\frac{\pi_{ab}\pi_{a+1,b+1}}{\pi_{a,b+1}\pi_{a+1,b}}.
$$

选项：

- `LORstr="independence"`：所有局部 OR = 1；
- `LORstr="uniform"`：所有局部 OR 相同但未知；
- 也可指定其他结构。

与二元 GEE 一样，工作关联的选择影响 naive SE 与效率，点估计和稳健 SE 近似不变。原书推荐在无明显结构时用 `uniform` 或 `independence` 做敏感性分析。

### 交互演示：失眠数据的边际分布

<div class="viz" id="viz-insomnia" data-viz>
<div class="viz-head"><p class="viz-title">图 9.3　失眠患者的入睡时间分布：初始 vs 随访</p><p class="viz-sub">原书表 9.2/9.3 的重新绘制。实线为随访、虚线为初始；选择治疗组查看读数。观察两组初始几乎重合、随访分开，以及试验药移动更大。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="ins-treat">治疗组</label><select id="ins-treat"><option value="1" selected>试验药</option><option value="0">安慰剂</option></select></div>
</div><div id="ins-plot"></div>
<div class="viz-readout" id="ins-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>试验药</span><span class="item"><span class="swatch" style="background:var(--series-2)"></span>安慰剂</span><span class="item"><span class="swatch" style="background:var(--line-strong)"></span>虚线 = 初始，实线 = 随访</span></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-insomnia');
    if(!host||!window.CDAChart) return;
    var C=window.CDAChart.Chart;
    var dist={
      active:{init:[0.101,0.168,0.336,0.395],follow:[0.336,0.412,0.160,0.092]},
      placebo:{init:[0.117,0.167,0.292,0.425],follow:[0.258,0.242,0.292,0.208]}
    };
    function draw(){
      var tr=document.getElementById('ins-treat').value;
      var d=tr==='1'?dist.active:dist.placebo;
      var c=new C(document.getElementById('ins-plot'),{
        height:350,xDomain:[0.5,4.5],yDomain:[0,0.46],
        xLabel:'入睡时间（分钟）',yLabel:'比例',
        xTickValues:[1,2,3,4],
        xFormat:function(v){return ['<20','20-30','30-60','>60'][Math.round(v)-1]},
        yTickValues:[0,0.1,0.2,0.3,0.4],
        yFormat:function(v){return v.toFixed(2)}
      });
      c.setScales([0.5,4.5],[0,0.46]).axes();
      var mk=function(arr,col,dash){var p=[];for(var k=0;k<4;k++)p.push([k+1,arr[k]]);return p;};
      c.line(mk(d.init),{color:'var(--line-strong)',width:2,dash:'6 4'});
      c.line(mk(d.follow),{color:tr==='1'?'var(--series-1)':'var(--series-2)',width:3});
      c.dots(mk(d.init),{color:'var(--line-strong)',r:4});
      c.dots(mk(d.follow),{color:tr==='1'?'var(--series-1)':'var(--series-2)',r:5});
      var scores=[10,25,45,75];
      var mean0=d.init.reduce(function(s,v,k){return s+v*scores[k]},0);
      var mean1=d.follow.reduce(function(s,v,k){return s+v*scores[k]},0);
      document.getElementById('ins-read').innerHTML=
        '<p>'+(tr==='1'?'试验药':'安慰剂')+'：初始均值 $='+mean0.toFixed(1)+'$，随访均值 $='+mean1.toFixed(1)+'$，差 $='+(mean0-mean1).toFixed(1)+'$。</p>'+
        '<p>交互效应的估计为 $e^{0.708}=2.03$：随访时试验药「更早入睡」的优势约为安慰剂的 2 倍。</p>'+
        '<p>两组初始分布接近（$e^{0.034}=1.03$），说明随机化起了作用；差异主要出现在随访。</p>';
    }
    host.__redraw=draw;
    document.getElementById('ins-treat').addEventListener('change',draw);
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>

---

## 9.4 转移模型：给定过去

### 9.4.1 一阶马尔可夫模型

边际模型关心「总体平均的现在」，转移模型关心「给定过去的现在」。一阶马尔可夫模型：

$$
\operatorname{logit}[P(Y_t=1)]
=\alpha+\beta y_{t-1}+\beta_1x_{1t}+\cdots+\beta_px_{pt}.
$$

**马尔可夫性质**：给定 $y_{t-1}$，$Y_t$ 与 $Y_1,\ldots,Y_{t-2}$ 条件独立。知道最近一次观测后，更早的观测不再提供预测信息。

在给定 $y_{t-1}$ 与解释变量的条件下，同一个体的重复观测被视为独立；因此**普通 GLM 软件就能拟合**，把每条观测当独立。这听起来像「忽略相关」，但这里没有忽略：相关已经被 $y_{t-1}$ 解释掉了。剩下的是条件独立，这是模型假设，不是错误。

**转移模型与边际模型的区别**：

- 转移模型的 $x$ 效应以 $y_{t-1}$ 为条件；边际模型忽略 $y_{t-1}$。
- 因此转移模型的效应通常**更弱**：$y_{t-1}$ 吸收了一部分本来会归给 $x$ 的变异。
- 两者回答不同问题：边际问「总体中 $x$ 与 $Y_t$ 的关联」，转移问「已知上一次反应，$x$ 还能预测下一次吗」。

### 9.4.2 例：呼吸道疾病与母亲吸烟

表 9.4 来自哈佛空气污染与健康研究：537 名儿童在 7–10 岁每年评估是否患呼吸道疾病。解释变量是年龄 $t=7,8,9,10$ 与母亲是否吸烟 $s$。

模型：

$$
\operatorname{logit}[P(Y_t=1)]
=\alpha+\beta y_{t-1}+\beta_1s+\beta_2t,
\qquad t=8,9,10.
$$

数据整理成 12 个二项：$2\times3\times2$ 的 $(s,t,y_{t-1})$ 组合。例如 $(s,t,y_{t-1})=(0,8,0)$ 有 266 人 $y_8=0$、28 人 $y_8=1$。

拟合结果：

$$
\operatorname{logit}[\hat P(Y_t=1)]
=-0.293+2.211y_{t-1}+0.296s-0.243t.
$$

| 参数 | 估计 | SE | $z$ | LR $\chi^2$ | $P$ |
|---|---:|---:|---:|---:|---:|
| 截距 | $-0.293$ | 0.846 | $-0.35$ | — | 0.730 |
| $y_{t-1}$ | $2.211$ | 0.158 | 13.98 | 192.33 | $<0.001$ |
| 母亲吸烟 $s$ | $0.296$ | 0.156 | 1.89 | 3.55 | 0.060 |
| 年龄 $t$ | $-0.243$ | 0.095 | $-2.57$ | 6.65 | 0.010 |

解释：

- 上一次患病使本次患病的优势乘以 $e^{2.211}=9.1$，极强的持续性；
- 控制 $y_{t-1}$ 与年龄后，母亲吸烟的效应为 $e^{0.296}=1.34$，但 LR 只有 3.55（$P=0.06$），证据较弱；
- 年龄每增加一岁，患病优势乘以 $e^{-0.243}=0.78$，即随年龄下降。

**与边际模型的对比**：若用边际模型，母亲吸烟的效应可能更大，因为它不控制 $y_{t-1}$；转移模型问的是「已知上一次患病，吸烟是否还能预测下一次」，这是更严格的问题。

### 9.4.3 把初始反应作为协变量

对配对数据，转移模型特别有用：把随访反应 $Y_2$ 当一元反应，把初始反应 $y_1$ 当协变量。失眠试验中，设 $y_1$ 的评分为 (10,25,45,75)，模型为

$$
\operatorname{logit}[P(Y_2\le j)]
=\alpha_j+\beta_1x+\beta_2y_1. \tag{9.1}
$$

这是普通累积 logit（不是 GEE），因为每个受试者只有一个随访反应；初始反应作为协变量调整。

拟合结果：

| 参数 | 估计 | SE | $z$ | $P$ |
|---|---:|---:|---:|---:|
| 治疗 $x$ | $0.885$ | 0.246 | 3.60 | $<0.001$ |
| 初始评分 $y_1$ | $-0.042$ | 0.0058 | $-7.26$ | $<0.001$ |

调整初始入睡时间后，试验药组「在某一时点前入睡」的优势是安慰剂组的 $e^{0.885}=2.42$ 倍。初始评分越高（入睡越慢），随访也越慢（$\beta_2<0$），符合预期。

**与 9.3.1 的 GEE 对比**：GEE 的随访治疗效应是 $e^{0.034+0.708}=2.10$，调整初始反应后是 2.42。两者接近但不等：前者是边际（不调整 $y_1$），后者是条件（调整 $y_1$）。如果初始反应在两组间不平衡，调整后的效应会更可信；随机化下两组初始分布接近，所以差异不大。

---

## 9.5 缺失数据

### 9.5.1 MCAR、MAR 与 MNAR

设 $R$ 为缺失指示（1 = 缺失）。三种机制：

- **MCAR（完全随机缺失）**：$R$ 与 $Y$ 及所有协变量独立。缺失样本像全体中的一个简单随机样本。完整病例分析无偏。
- **MAR（随机缺失）**：$R$ 可以依赖**已观测**的变量（包括过去的 $Y$），但不依赖**未观测**的 $Y$。例如退出研究取决于退出前的观测值，而不取决于退出后的值。
- **MNAR（非随机缺失）**：$R$ 依赖未观测的 $Y$ 本身。例如抑郁越重的人越不愿报告。

**方法依赖的假设**：

| 方法 | 无偏所需假设 |
|---|---|
| 完整病例分析 | MCAR（一般情形） |
| 普通 GEE | MCAR |
| ML / 随机效应 | MAR |
| 多重填补 | MAR（或 MCAR） |

**为什么 GEE 需要 MCAR？** GEE 的估计方程用观测到的边际与经验协变；若缺失依赖未观测的 $Y$，观测样本不能代表总体，估计方程的解会有偏。ML 则对完整联合分布建模，MAR 下似然仍可分解出可忽略的缺失机制，所以只需 MAR。

**实践中无法检验 MCAR/MAR**，因为缺失值看不到。但可以找反证：若缺失比例随初始严重程度大幅变化，MCAR 可疑；若缺失与未测量的变量（如婚姻状况）相关，MAR 也可能不成立。敏感性分析是必须的。

### 9.5.2 多重填补

多重填补（multiple imputation, MI）的步骤：

1. 对每个缺失值，用以观测数据拟合的条件分布模拟一个值；
2. 重复 $M$ 次，得到 $M$ 个完整数据集；
3. 对每个数据集拟合模型，得到 $M$ 组估计；
4. 用 Rubin 规则合并：点估计取平均，方差 = 填补内方差平均 + $(1+1/M)\times$ 填补间方差。

**为什么不能只填补一次？** 单次填补把模拟值当真实值，低估不确定性；多重填补的「填补间方差」正是用来捕捉「缺失值本身不确定」这一部分。$M$ 通常取 20–100；缺失比例越高，$M$ 应越大。

**软件**：R 的 `mice`、SAS 的 `PROC MI`、Stata 的 `mi`。本机未安装 `mice`，本讲不演示具体填补；只说明原理与假设。

**报告建议**：

- 报告缺失比例与缺失模式；
- 比较完整病例、全部可用数据（GEE/ML）与多重填补的结果；
- 若差异明显，结论只能是暂定的，直到缺失机制被研究清楚。

---

## 完整案例：聚类数据该用哪条路？

### 第一步：识别 cluster 与问题

- cluster 是什么？（病人、家庭、学校、匹配组）
- 每个 cluster 有多少观测？是否等长？
- 研究问题是**边际**（总体平均）、**个体内**（条件）、还是**预测下一次**（转移）？

### 第二步：选模型

| 问题 | 模型 | R 工具 |
|---|---|---|
| 总体平均的 $x$ 效应，二元 | 边际 logit + GEE | `geepack::geeglm`、`gee::gee` |
| 总体平均的 $x$ 效应，有序 | 累积 logit + GEE | `multgee::ordLORgee` |
| 总体平均的 $x$ 效应，名义 | 基线类别 logit + GEE | `multgee::nomLORgee` |
| 同一个体内的 $x$ 效应 | 个体特定/随机效应 | 第 10 章 |
| 已知过去，预测下一次 | 转移模型 | 普通 `glm`/`vglm` |
| 评定者一致性 | QI/QS、kappa | 第 8 章 |

### 第三步：选工作相关

- 默认 exchangeable；
- 有时间结构且间隔不等，考虑 AR(1)；
- $T$ 小、相关模式不明，可用 unstructured 做敏感性分析；
- 报告时说明工作相关，并确认 robust SE 与 naive SE 的差异。

### 第四步：拟合与检验

- 二元：`geeglm(..., id=cluster, corstr="exchangeable")`；
- 有序：`ordLORgee(..., id=cluster, LORstr="independence")`；
- 整体检验：`anova(fit)` 给 Wald；
- 不要用偏差/LR；
- 报告 cluster 数、每群观测数、工作相关、robust SE。

### 第五步：敏感性分析

1. 换工作相关（independence vs exchangeable vs unstructured），看点估计与 robust SE 是否稳定；
2. 比较 GEE 与转移模型/随机效应（第 10 章）；
3. 检查缺失：完整病例 vs 全部可用 vs 多重填补；
4. 检查 influential clusters（删除少数 cluster 后结论是否改变）。

### 第六步：一个常见错误的诊断

若有人对表 9.1 直接跑普通 logistic，报告 gender 的 $P=0.947$、sit1 的 $P=0.023$，看起来「性别无差异、情形 1 略高」。但普通 logistic 的 SE 是 independence naive SE：

- sit1 的 naive SE 0.0658，稳健 0.0297，前者大了一倍多；用 naive 会**低估**情形效应的显著性（实际 $z=5.02$，不是 2.27）；
- gender 的 naive SE 0.0542，稳健 0.0878，前者小了近 40%；用 naive 会**高估**性别差异的精度（虽然此处点估计接近 0，结论没变）。

**结论**：聚类数据的第一条纪律，不是「一定要用 GEE」，而是「先问清楚哪些效应是群内、哪些是群间，再决定标准误怎么算」。

---

## 原书问题记录

1. **译稿页眉页码**：写「原书第 268–287 页」，是 PDF 物理页；纸书印刷页为 253–272，偏移 15。本讲引用已换算。
2. **表 9.2 的方向**：行是初始反应，列是随访反应；不要把行、列读反。两组各 119/120 人，合计 239 人、478 条观测——478 是观测数，不是人数。
3. **表 9.3 的性质**：它是表 9.2 的行/列边际比例，不是模型拟合值。初始与随访的边际分布不能直接做配对检验，因为同一批人被测了两次。
4. **`multgee` 的 `LORstr="independence"`**：指局部优势比为 1，不是「工作相关系数矩阵为单位阵」的另一种说法；两者在二元情形等价，在多项情形含义不同。
5. **`gee` 与 `geepack` 的输出不同**：`gee` 同时给 naive 与 robust SE；`geepack` 只给 robust SE，但提供 `anova` 的 Wald 检验。两者点估计一致，SE 在四舍五入内一致。
6. **naive SE 依赖工作相关**：independence 的 naive SE（0.0658）与 exchangeable 的 naive SE（0.0281）差很多；robust SE（0.0297）几乎不变。报告时必须说清是哪一个。
7. **Wald 检验的自由度**：`anova(geeglm)` 对 `factor(situation)` 给 $df=2$，因为情形有 3 类、参照类 1 个。不要按 3 个参数报告。
8. **交互检验**：本课复算 gender × situation 的 Wald 为 1.095（$df=2$，$P=0.578$），与书中「未显著更好」一致；书中未给统计量。
9. **`multgee` 的截距参数化**：输出 `beta10, beta20, beta30` 是三个累积切点；符号与 `vglm` 的 `(Intercept):1..3` 相同（本课复算均为 $-2.267,-0.951,0.352$），但软件文档的符号约定要看清。
10. **失眠的「478」**：数据文件每个受试者两行，478 行 = 239 人 × 2 次；不要把它当 478 人。
11. **交互 SE 的朴素值**：把 478 条观测当独立，交互 SE 为 0.3342（书中 0.334）；GEE 稳健 SE 为 0.2435（书中 0.244）。前者高估约 37%，这正是聚类内正相关的代价。
12. **边际均值**：本课复算初始均值 49.96/50.33、差值 22.18/12.96；书中四舍五入为 50.0/50.3、22.2/13.0。差异来自评分与四舍五入，不是数据错误。
13. **表 9.4 的结构**：12 个二项按 $(s,t,y_{t-1})$ 排列，不是完整的 $2^4$ 表；每个 $t$ 的行合计为 537 人。不要试图从表中直接读出每个孩子的四次序列。
14. **年龄 $t$ 的编码**：模型中 $t=8,9,10$，系数 $-0.243$ 是「每增加一岁」的效应；若编码为 $1,2,3$，系数变为 $-0.243$ 不变（线性变换只改截距），但若编码为年份差，解释要相应调整。
15. **9.4.3 用的是普通累积 logit**：不是 GEE，因为每个受试者只有一个随访反应；初始反应是协变量，不是重复测量。不要在这里套 `id=` 聚类。
16. **GEE 没有偏差**：`geeglm` 对象的 `deviance` 不是似然偏差，不能用于 LR 检验；模型比较用 Wald，或改用 ML/随机效应。
17. **缺失数据假设**：普通 GEE 需要 MCAR，ML 需要 MAR；这不是「GEE 更差」，而是两类方法的目标不同。若数据 MAR 且缺失较多，应考虑 ML、多重填补或加权 GEE。
18. **多重填补的 $M$**：$M$ 不是越大越好到无限；20–100 通常足够，关键是填补模型要包含与缺失相关的变量。只填补一次会低估 SE。
19. **本课安装的包**：`geepack`、`gee`、`multgee` 为本次从 CRAN 安装；`gee` 提示「用 R 4.6.1 建造」，在 R 4.6.0 下运行正常。`mice` 未安装，9.5.2 只讲原理，未演示。
20. **未复算的练习数据**：表 9.5、9.6、9.7 只出现在习题中，本讲未转录、未拟合；相关练习只给分析计划，不伪造输出。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 9.1　边际 vs 个体特定</div>
<p>某 cluster 有 $T=2$ 次二元观测，边际模型给出 $\hat\beta=0.4$，个体特定模型给出 $\hat\beta=0.7$。哪个是总体平均效应？为什么两者不等？若个体异质性增大，哪一个会更接近 0？</p>
<details><summary>展开答案</summary>
<div><p>0.4 是边际（总体平均）效应，0.7 是个体特定（条件）效应。个体异质性使边际优势比被平均掉、向 1 靠拢，所以边际效应更小。若异质性增大，边际 $\hat\beta$ 会更接近 0，个体特定 $\hat\beta$ 基本不变。这是不可合并性，不是偏倚。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.2　工作相关矩阵</div>
<p>设 $T=3$，exchangeable 工作相关为 $\rho=0.8$。写出 $3\times3$ 相关矩阵；若把三条观测当独立，群内均值 $\bar Y$ 的方差会被高估还是低估？为什么？</p>
<details><summary>展开答案</summary>
<div><p>矩阵对角为 1、非对角全为 0.8。$\operatorname{var}(\bar Y)=\frac{1}{T^2}[\sum_t\operatorname{var}(Y_t)+2\sum_{s<t}\operatorname{cov}(Y_s,Y_t)]=\frac{\sigma^2}{T}[1+(T-1)\rho]$。独立假设用 $\sigma^2/T$，漏掉 $[1+(T-1)\rho]$ 因子；$\rho>0$ 时低估方差，因而高估精度（SE 偏小）。但对**群内对比**（如 $Y_1-Y_2$），方差是 $2\sigma^2(1-\rho)$，独立假设用 $2\sigma^2$，反而高估方差（SE 偏大）。方向取决于效应是群内还是群间。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.3　堕胎数据的解释</div>
<p>表 9.1 的 GEE 结果为 sit1 $=0.149$（稳健 SE 0.030）、sit2 $=0.052$（0.027）、gender $=0.003$（0.088）。求情形 1 相对情形 3 的优势比及其 95% 区间；性别差异的区间说明什么？</p>
<details><summary>展开答案</summary>
<div><p>$e^{0.149}=1.16$，95% CI $e^{0.149\pm1.96(0.030)}=(1.09,1.24)$。情形 1 的支持优势比情形 3 高约 16%，区间不含 1。性别：$e^{0.003}=1.00$，CI $e^{0.003\pm1.96(0.088)}=(0.84,1.19)$，包含 1；数据与「男女无差异」相容，但区间也允许最多约 19% 的差异，不能断言完全相等。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.4　Wald 检验</div>
<p>调整性别后情形效应的 Wald 统计量为 26.02，$df=2$。写出原假设，求 $P$ 值，并说明为什么不用似然比检验。</p>
<details><summary>展开答案</summary>
<div><p>$H_0:\beta_1=\beta_2=0$（以情形 3 为参照，调整性别后无情形效应）。$P=P(\chi^2_2>26.02)<0.0001$。GEE 没有完整似然，因而没有偏差与 LR 统计量；推断只能用基于稳健协方差的 Wald 检验。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.5　失眠的累积概率</div>
<p>失眠模型为 $\operatorname{logit}[P(Y_t\le j)]=\alpha_j+1.038t+0.034x+0.708tx$，取 $\alpha_1=-2.267$。求初始时试验药与安慰剂组 $P(Y\le1)$；求随访时两组的 $P(Y\le1)$。解释交互。</p>
<details><summary>展开答案</summary>
<div><p>初始（$t=0$）：两组 $\operatorname{logit}=-2.267$，$P=0.094$，相同。随访（$t=1$）：安慰剂 $\operatorname{logit}=-2.267+1.038=-1.229$，$P=0.226$；试验药再加 0.708，$\operatorname{logit}=-0.521$，$P=0.373$。试验药在随访时更可能早入睡；交互 0.708 就是两组随访对数优势之差。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.6　边际均值</div>
<p>用表 9.2 与评分 (10,25,45,75)，手算试验药组初始与随访的边际均值及差值；与书中 50.0、27.8、22.2 比较。</p>
<details><summary>展开答案</summary>
<div><p>初始行和：12,20,40,47，均值 $(12×10+20×25+40×45+47×75)/119=5945/119=49.96$。随访列和：40,49,19,11，均值 $(40×10+49×25+19×45+11×75)/119=3305/119=27.77$。差 22.19。与书中 50.0、27.8、22.2 在四舍五入内一致。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.7　转移模型的解释</div>
<p>呼吸道模型为 $\operatorname{logit}\hat P=-0.293+2.211y_{t-1}+0.296s-0.243t$。求 $y_{t-1}=1$ 相对 $0$ 的优势比、吸烟相对不吸烟的优势比、年龄每增一岁的优势比；为什么吸烟效应比边际模型弱？</p>
<details><summary>展开答案</summary>
<div><p>$e^{2.211}=9.1$；$e^{0.296}=1.34$；$e^{-0.243}=0.78$。转移模型以 $y_{t-1}$ 为条件，而 $y_{t-1}$ 与吸烟相关、又与本次患病强相关；控制它后，吸烟能额外解释的变异减少，所以效应被削弱。这不是「吸烟无害」，而是「已知上一次患病后，吸烟的增量预测作用较小」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.8　马尔可夫性质</div>
<p>判断：「一阶马尔可夫 logistic 模型中，$Y_t$ 与 $Y_{t-2}$ 相互独立。」这句话错在哪？正确的表述是什么？</p>
<details><summary>展开答案</summary>
<div><p>错。模型只说**给定 $y_{t-1}$ 时** $Y_t$ 与 $Y_{t-2}$ 条件独立；边缘上 $Y_t$ 与 $Y_{t-2}$ 通常相关（通过 $y_{t-1}$ 的传递）。正确表述：$Y_t\perp Y_{t-2}\mid y_{t-1}$（以及协变量）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.9　GEE 与 ML</div>
<p>列出 GEE 与 ML 的三个区别；为什么 GEE 不能做似然比检验？如果研究者想比较两个嵌套的边际模型，你会建议什么？</p>
<details><summary>展开答案</summary>
<div><p>区别：(1) GEE 不需要完整联合分布，ML 需要；(2) GEE 用稳健 SE，ML 用信息矩阵；(3) GEE 对工作相关误设稳健，ML 依赖分布假设。GEE 没有似然，故无偏差与 LR。比较嵌套边际模型可用 Wald 检验（稳健协方差），或改用 ML/随机效应模型做 LR；也可用 GEE 的 Wald 多参数检验。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.10　缺失机制</div>
<p>判断下列情形是 MCAR、MAR 还是 MNAR：(a) 随机抽取 10% 的问卷直接丢弃；(b) 病情较重的患者在随访前退出，退出概率只取决于基线严重程度；(c) 抑郁越重的患者越不愿报告当前抑郁评分。</p>
<details><summary>展开答案</summary>
<div><p>(a) MCAR；(b) MAR（缺失依赖已观测的基线严重程度，不依赖未观测的随访值）；(c) MNAR（缺失依赖未观测的当前评分本身）。注意 (b) 若退出还依赖随访时的病情，则为 MNAR。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.11　多重填补</div>
<p>为什么单次填补会低估标准误？Rubin 规则中的「填补间方差」起什么作用？若 $M$ 增大，哪一部分方差会变？</p>
<details><summary>展开答案</summary>
<div><p>单次填补把模拟值当确定值，忽略了「缺失值本身不确定」，所以方差偏小。填补间方差度量不同填补数据集给出的估计波动，正是缺失值不确定性的体现。$M$ 增大时，填补间方差的估计更稳定，$(1+1/M)$ 因子趋近 1；总方差趋于「填补内 + 填补间」的极限，不会无限增大。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.12　设计选择</div>
<p>一项研究比较两种降压药，每个病人在 0、3、6 个月测量血压（连续），另有基线年龄、性别。研究问题是「两种药的总体平均降压效果是否不同」。你会用边际模型、随机效应还是转移模型？说明理由。</p>
<details><summary>展开答案</summary>
<div><p>若重点是**总体平均**的药效差异，用边际模型 + GEE（连续反应可用广义估计方程，identity 链接）；工作相关选 exchangeable 或 AR(1)。随机效应模型估的是条件于个体的效应，若研究问题是群体平均，边际模型更直接。转移模型适合「已知上次血压，预测下次」或「调整基线后比较随访」，不是这里的主要问题。实际分析中常同时报告边际与随机效应结果，作为敏感性分析。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.13　局部优势比</div>
<p>对 $2\times2$ 表，局部优势比与普通优势比相同吗？对 $3\times3$ 表，局部优势比有几个？为什么多项 GEE 偏好用局部 OR 而不是相关？</p>
<details><summary>展开答案</summary>
<div><p>$2\times2$ 只有一个相邻对，局部 OR 就是普通 OR。$3\times3$ 有 $(3-1)(3-1)=4$ 个局部 OR（相邻行 × 相邻列）。多项反应的相关受边际概率约束、解释不直观；局部 OR 直接度量相邻类别的关联，且与累积/基线类别模型的参数化更协调。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.14　效应方向</div>
<p>为什么群内效应的稳健 SE 通常小于 naive SE，而群间效应的稳健 SE 通常大于 naive SE？用 $T=3$、$\rho=0.8$ 的 exchangeable 结构说明。</p>
<details><summary>展开答案</summary>
<div><p>群内对比（如 $Y_1-Y_2$）的方差含 $2\sigma^2(1-\rho)$，正相关使其变小；naive 用 $2\sigma^2$，故 naive SE 偏大。群间对比（如男女均值之差）的方差按 cluster 计，每个 cluster 只提供一份「群间」信息；正相关使 3 条观测的有效信息接近 1 条，naive 却按 3 条算，故 naive SE 偏小。表 9.1 的 sit1（群内）与 gender（群间）正是这两个方向。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 聚类 | cluster | 一组相关观测 |
| 聚类数据 | clustered data | 同一 cluster 内观测相关 |
| 边际模型 | marginal model | 只对边际均值建模 |
| 个体特定模型 | subject-specific model | 每个个体有独立截距 |
| 总体平均 | population-averaged | 边际效应的解释 |
| 广义估计方程 | generalized estimating equations (GEE) | 聚类数据的准似然方法 |
| 准似然 | quasi-likelihood | 只指定均值与方差 |
| 工作相关矩阵 | working correlation matrix | GEE 中的相关猜测 |
| 可交换相关 | exchangeable correlation | 所有对相同 |
| 自回归相关 | AR(1) correlation | $\rho^{|t-s|}$ |
| 无结构相关 | unstructured correlation | 每对不同 |
| 朴素标准误 | naive standard error | 基于工作相关，未修正 |
| 稳健标准误 | robust standard error | 三明治估计 |
| 三明治估计 | sandwich estimator | 夹心公式 |
| 群内效应 | within-cluster effect | 同一 cluster 内比较 |
| 群间效应 | between-cluster effect | 不同 cluster 比较 |
| 局部优势比 | local odds ratio | 相邻类别关联 |
| 累积 logit | cumulative logit | 有序反应模型 |
| 比例优势 | proportional odds | 效应对所有切点相同 |
| 转移模型 | transitional model | 以过去反应为解释变量 |
| 一阶马尔可夫 | first-order Markov | 只依赖最近一次 |
| 条件独立 | conditional independence | 给定 $y_{t-1}$ 后独立 |
| 完全随机缺失 | MCAR | 缺失与一切无关 |
| 随机缺失 | MAR | 缺失只依赖已观测 |
| 非随机缺失 | MNAR | 缺失依赖未观测值 |
| 完整病例分析 | complete-case analysis | 删除有缺失的个体 |
| 多重填补 | multiple imputation | 多次模拟缺失值 |
| 填补间方差 | between-imputation variance | 缺失不确定性的度量 |
| 群 | cluster | 同 cluster |
| 稳健协方差 | robust covariance | 经验修正 |

---

## 易错点

1. **把 cluster 内的观测当独立**。这不会改变点估计（在 independence GEE 下），但会让 naive SE 错得离谱。
2. **以为 GEE 一定需要正确的相关结构**。点估计对工作相关稳健；稳健 SE 也只要求近似正确。选错的代价主要是效率。
3. **把 naive SE 当稳健 SE**。`gee` 输出两列，`geepack` 只给稳健列；报告时必须写清。
4. **以为群内、群间 SE 都朝同一方向变**。正相关使群内 SE 变小、群间 SE 变大。
5. **用偏差或 LR 比较 GEE 模型**。GEE 没有似然；用 Wald。
6. **把 `LORstr="independence"` 当成工作相关 independence**。前者指局部 OR=1，后者是相关矩阵；在二元情形数值等价，在多项情形不是一回事。
7. **忘记 `id=`**。没有 cluster 标识，软件无法聚类；`geeglm` 会报错或按错误分组。
8. **把 478 当人数**。失眠数据是 239 人 × 2 次 = 478 行。
9. **把表 9.3 当拟合值**。它是样本边际比例，不是模型预测。
10. **累积 logit 的切点方向搞反**。`P(Y≤j)` 的系数为正表示更偏向低类别；解释前先确认软件参数化。
11. **在多分类 GEE 中套二元相关**。多项反应的相关受边际约束，应使用局部 OR 或专门的多项 GEE。
12. **转移模型与边际模型混用解释**。转移模型的 $x$ 效应以 $y_{t-1}$ 为条件，通常更弱；不能说「边际模型高估」。
13. **把马尔可夫性质说成边缘独立**。是给定 $y_{t-1}$ 的条件独立，不是 $Y_t\perp Y_{t-2}$。
14. **在 9.4.3 里加 `id=` 聚类**。每个受试者只有一个随访反应，没有重复测量；普通累积 logit 即可。
15. **认为 GEE 在 MAR 下也无偏**。普通 GEE 需要 MCAR；MAR 下应使用 ML、多重填补或加权 GEE。
16. **把 MNAR 当 MAR**。缺失依赖未观测值时，标准和 MI 都可能偏；需要敏感性分析或联合模型。
17. **单次填补后当完整数据分析**。单次填补低估 SE；必须多重填补并合并。
18. **忘记报告 cluster 数**。稳健 SE 的大样本性质取决于 cluster 数，不只是总观测数。
19. **在小样本中迷信 robust SE**。群数少时稳健 SE 可能低估；可用小样本校正或 bootstrap。
20. **把「不显著」当「无效应」**。堕胎数据的 gender 区间仍允许约 19% 的差异；失眠的 treat 主效应不显著，但交互显著，随访时效应明确。

---

## 复习清单

- [ ] 能举例说明什么是 cluster，以及 cluster 内为什么正相关。
- [ ] 能写出聚类二元反应的边际主效应模型。
- [ ] 能写出对应的个体特定模型，并解释 $\alpha_i$。
- [ ] 能说明边际效应与个体特定效应的区别，以及不可合并性。
- [ ] 能复述 GEE 的五个步骤。
- [ ] 能写出 exchangeable、AR(1)、unstructured 的相关矩阵。
- [ ] 能解释「工作」相关为什么不影响点估计的一致性。
- [ ] 能区分 naive SE 与 robust SE。
- [ ] 能解释群内效应与群间效应的 SE 为什么朝相反方向变化。
- [ ] 能复算表 9.1 的 sit1、sit2、gender 估计与稳健 SE。
- [ ] 能解释 Wald 26.02（$df=2$）的含义。
- [ ] 能说明 GEE 为什么不能做 LR 检验。
- [ ] 能写出失眠研究的累积 logit 边际模型。
- [ ] 能解释 occasion、treat、交互的估计。
- [ ] 能复算失眠的边际均值与差值。
- [ ] 能说明 naive 交互 SE 0.334 与稳健 0.244 的差异来源。
- [ ] 能说出 `multgee` 的局部 OR 结构与选项。
- [ ] 能写出一阶马尔可夫转移模型。
- [ ] 能解释转移模型效应通常比边际模型弱的原因。
- [ ] 能复算呼吸道模型的 $e^{2.211}$、$e^{0.296}$、$e^{-0.243}$。
- [ ] 能说明 9.4.3 为什么用普通累积 logit 而不是 GEE。
- [ ] 能定义 MCAR、MAR、MNAR，并各举一例。
- [ ] 能说出完整病例、GEE、ML、多重填补各自需要的假设。
- [ ] 能解释多重填补的填补内/填补间方差。
- [ ] 能根据研究问题选择边际、个体特定或转移模型。

> **下一讲**：[第 10 章　随机效应与广义线性混合模型](10-glmm.html) —— 本章把个体差异「平均掉」，下一讲把个体差异「建模」：用随机截距与随机斜率描述 cluster 间的异质性，并在 MAR 下用似然而不是稳健 SE 做推断。
