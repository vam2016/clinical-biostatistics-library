# 第 10 章　随机效应：广义线性混合模型

## 学习目标

读完这一讲，你应该能够：

1. 写出广义线性混合模型（GLMM）的一般形式，说明固定效应与随机效应的区别；
2. 解释随机截距 $u_i$、方差分量 $\sigma^2$ 与组内相关的关系；
3. 说明为什么随机效应模型给出**条件（个体特定）**效应，而边际模型给出**总体平均**效应；
4. 用 logistic-正态模型分析配对二元数据，并解释 $\hat\beta$ 与 $\hat\sigma$；
5. 解释小域估计中的**收缩**：为什么样本比例会被拉向总体比例；
6. 用 Gauss–Hermite 求积、Laplace 近似与自适应求积拟合 GLMM，并知道 $q$ 的作用；
7. 解释随机效应方差检验的边界问题，以及为什么 $P$ 值是卡方右尾的一半；
8. 用累积 logit 随机截距模型分析有序重复测量，并处理软件符号约定；
9. 写出随机截距 + 随机斜率的模型，解释荟萃分析中效应异质性的汇总；
10. 写出两水平/多水平模型，说明忽略层次结构会如何影响标准误；
11. 写出潜在类别模型的条件独立分解，解释 $q$ 的选择与参数含义。

## 先修检查

这一讲默认你已经掌握：

- **第 4 讲**：logistic 回归、优势比、Wald 与 LR；
- **第 6 讲**：累积 logit、比例优势、潜在变量表示；
- **第 8 讲**：配对数据的边际与个体特定模型、条件 logistic；
- **第 9 讲**：聚类数据、GEE、工作相关、稳健标准误；
- **第 3 讲**：GLM 的链接与方差函数。

如果「随机效应」第一次出现，先记住一句话：**随机效应是把「组」当作从总体中抽出的样本，用一个小方差参数概括组间异质性；固定效应是把组当作固定的、各自独立的参数。** 本讲后面的所有模型都是这句话的展开。

---

## 学习定位

本讲对应原书第 10 章，**印刷页 273–298**，PDF 物理页 288–313（偏移 15）。译稿页眉写「原书第 288–313 页」，仍是 PDF 物理页。

第 9 章把个体差异「平均掉」，用 GEE 估总体平均效应。本章反过来：**把个体差异建模**。每个 cluster 有一个随机截距 $u_i$，它来自 $N(0,\sigma^2)$；给定 $u_i$，cluster 内的观测条件独立。这样：

- 固定效应有**条件**解释：同一个体（或同一 cluster）内的比较；
- 方差分量 $\sigma^2$ 描述 cluster 间的异质性；
- 边际效应可以通过对 $u_i$ 积分得到，但通常比条件效应更接近 1。

本章的数据与 R 输出：表 10.1、10.2、10.5、10.6、10.7 按 PDF 转录；`lme4`、`ordinal` 为本机已有，`poLCA` 为本次从 CRAN 安装。表 10.5 的 41 项研究完整数据与表 10.6 的 1600 行吸烟数据本机不可得，相关汇总只引用原书并明确标注，不伪造拟合。

---

## 10.1 随机效应建模

### 10.1.1 GLMM 的一般形式

设 $y_{it}$ 为 cluster $i$ 的第 $t$ 次观测，$x_{itk}$ 为第 $k$ 个解释变量。给定随机效应 $u_i$，GLMM 为

$$
g[E(Y_{it}\mid u_i)]
=\alpha+\beta_1x_{it1}+\cdots+\beta_px_{itp}+u_i. \tag{10.1}
$$

最常见的 $u_i$ 是随机截距，假定

$$
u_i\sim N(0,\sigma^2),\qquad u_i\perp u_{i'}.
$$

$\sigma^2$ 称为**方差分量**。它只有一个参数，却概括了 $n$ 个组的异质性。

**为什么不把 $u_i$ 当固定效应？**

1. 观测到的组通常是从感兴趣的总体中抽出的样本；随机效应才能把推断推广到总体。
2. 组数可能很大，固定效应会引入大量参数（incidental parameters problem）。
3. 随机效应只增加一个方差参数，模型更简洁，预测可以收缩。

**条件独立假设**：给定 $u_i$ 与解释变量，同一 cluster 内的观测独立。边际上它们正相关，因为共享 $u_i$。这正是随机效应产生相关性的机制。

### 10.1.2 二元配对：logistic-正态模型

对配对 $(y_{i1},y_{i2})$，模型为

$$
\operatorname{logit}[P(Y_{it}=1\mid u_i)]
=u_i+\alpha+\beta x_{it},
\qquad x_{i1}=1,\ x_{i2}=0. \tag{10.2}
$$

$u_i\sim N(0,\sigma^2)$。固定效应 $\beta$ 是**同一个体**两个时点的条件对数优势比；$e^\beta$ 是条件优势比。$\sigma$ 越大，个体异质性越强，两个反应的相关也越强。

这个模型与第 8 讲的条件 logistic 有什么关系？

- 条件 logistic 把 $\alpha_i$ 当固定参数，用条件似然消掉；
- GLMM 把 $u_i$ 当随机变量，用边际似然积分掉；
- 对二元配对，当样本对数优势比非负时，两者的 $\beta$ 估计**完全相同**。环境数据就是例子：GLMM 的 $\hat\beta=0.210$，条件 ML 的 $\log(132/107)=0.210$。

### 10.1.3 例：环境意见（再论）

表 10.1（与表 8.1 相同）中，1144 人对「提高税收」与「降低生活水平」分别回答是/否。拟合模型 (10.2)：

$$
\hat\beta=0.210\ (\mathrm{SE}=0.130),\qquad \hat\sigma=2.85.
$$

解释：

- 对每个个体，提高税收答「是」的估计优势是降低生活水平答「是」的 $e^{0.210}=1.23$ 倍；
- $\hat\sigma=2.85$ 很大，反映两个反应强关联（样本 OR 10.9）。

**与边际模型对比**：

- 边际模型（GEE）的 $\hat\beta=0.104$，$e^{0.104}=1.11$；
- GLMM 的 $\hat\beta=0.210$，$e^{0.210}=1.23$。

符号相同，绝对值不同。GLMM 是「同一个体内」的比较；边际模型是「随机抽一个人问问题 1，再随机抽一个人问问题 2」的比较。后者把个体异质性平均掉，所以更接近 1。

### 10.1.4 为什么条件效应更大

当链接函数非线性（logit、probit）时，对 $u_i$ 取平均会**压缩**效应。直观理解：

- 每个个体的曲线很陡（条件效应大）；
- 不同个体的截距 $\alpha_i$ 分散；
- 把许多条陡曲线平均，得到的边际曲线更平（边际效应小）。

$\sigma$ 越大，压缩越强；$\sigma=0$ 时两者相等。

### 交互演示：条件曲线与边际曲线

<div class="viz" id="viz-cond" data-viz>
<div class="viz-head"><p class="viz-title">图 10.1　GLMM 的条件曲线与总体平均曲线</p><p class="viz-sub">教学构造。细线为不同 $u_i$ 下的条件 logistic 曲线，粗线为对 $u_i\sim N(0,\sigma^2)$ 平均后的边际曲线。拖动 $\beta$ 与 $\sigma$，观察条件 OR 与边际 OR 的差距。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="cd-beta">条件斜率 $\beta$ <output id="cd-beta-out">1.50</output></label><input type="range" id="cd-beta" min="0.2" max="3" step="0.05" value="1.5"></div>
<div class="ctl"><label for="cd-sd">随机效应 $\sigma$ <output id="cd-sd-out">1.00</output></label><input type="range" id="cd-sd" min="0" max="2.5" step="0.05" value="1"></div>
</div><div id="cd-plot"></div>
<div class="viz-readout" id="cd-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-3)"></span>条件曲线（不同 $u_i$）</span><span class="item"><span class="swatch" style="background:var(--series-1)"></span>边际曲线</span></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-cond');
    if(!host||!window.CDAChart) return;
    var C=window.CDAChart.Chart;
    function logistic(z){return 1/(1+Math.exp(-z));}
    function marg(x,b,sd){
      if(sd<1e-6) return logistic(b*x);
      var lo=-6*sd, hi=6*sd, n=121, num=0, den=0;
      for(var k=0;k<n;k++){
        var a=lo+(hi-lo)*k/(n-1), w=Math.exp(-a*a/(2*sd*sd));
        num+=w*logistic(a+b*x); den+=w;
      }
      return num/den;
    }
    function draw(){
      var b=+document.getElementById('cd-beta').value;
      var sd=+document.getElementById('cd-sd').value;
      document.getElementById('cd-beta-out').textContent=b.toFixed(2);
      document.getElementById('cd-sd-out').textContent=sd.toFixed(2);
      var c=new C(document.getElementById('cd-plot'),{
        height:340,xDomain:[-2,2],yDomain:[0,1],
        xLabel:'x',yLabel:'P(Y = 1)',
        xTickValues:[-2,-1,0,1,2],yTickValues:[0,0.25,0.5,0.75,1],
        yFormat:function(v){return v.toFixed(2)}
      });
      c.setScales([-2,2],[0,1]).axes();
      var mult=[-1.5,-0.9,-0.3,0.3,0.9,1.5];
      for(var k=0;k<mult.length;k++){
        var a=mult[k]*sd, pts=[];
        for(var j=0;j<=40;j++){var x=-2+4*j/40;pts.push([x,logistic(a+b*x)]);}
        c.line(pts,{color:'var(--series-3)',width:1.2,opacity:0.5});
      }
      var mp=[];
      for(var j2=0;j2<=60;j2++){var x2=-2+4*j2/60;mp.push([x2,marg(x2,b,sd)]);}
      c.line(mp,{color:'var(--series-1)',width:3});
      var p0=marg(0,b,sd), p1=marg(1,b,sd);
      var mor=(p1/(1-p1))/(p0/(1-p0));
      document.getElementById('cd-read').innerHTML=
        '<p>条件 OR $e^{\\beta}='+Math.exp(b).toFixed(2)+'$；边际 OR $='+mor.toFixed(2)+'$。</p>'+
        '<p>$\\sigma='+sd.toFixed(2)+'$：条件与边际的差距'+(Math.exp(b)-mor>0.05?'明显':'很小')+'。$\\sigma\\to0$ 时两者重合。</p>'+
        '<p>差别不是偏倚：条件效应回答「同一个体」，边际效应回答「总体平均」。</p>';
    }
    host.__redraw=draw;
    host.querySelectorAll('input[type=range]').forEach(function(s){s.addEventListener('input',draw)});
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>

### 10.1.5 模型拟合

GLMM 的边际似然：

$$
L(\alpha,\beta,\sigma^2)
=\prod_i\int \prod_t f(y_{it}\mid u_i;\alpha,\beta)\,
\phi(u_i;0,\sigma^2)\,du_i.
$$

积分没有闭式解。常用方法：

- **Gauss–Hermite 求积**：用有限和近似积分，$q$ 为求积点数。$q$ 越大越精确；默认值常很小（如 5），应检查增大 $q$ 后估计是否稳定。本课例子用 `nAGQ=100`（环境、堕胎）、`nAGQ=50`（罚球）、`nAGQ=20`（失眠）。
- **Laplace 近似**：用二次近似替代被积函数，快但可能不准；多水平模型常用。
- **自适应 Gauss–Hermite**：把求积点集中在被积函数高的区域，效率更高。
- **蒙特卡洛 / MCMC**：模拟积分；贝叶斯方法把固定与随机效应统一为带先验的参数。

### 10.1.6 推断与预测

固定效应：Wald、LR（嵌套模型）都可用，因为 GLMM 有似然。

随机效应方差 $\sigma^2$：检验 $H_0:\sigma=0$ 有边界问题。$\sigma$ 不能为负，$H_0$ 在参数空间边界；通常的 Wald 检验无效，LR 统计量的零分布是

$$
\tfrac12\chi^2_0+\tfrac12\chi^2_1,
$$

即 $P$ 值是 $\chi^2_1$ 右尾概率的一半。若 $\hat\sigma=0$，LR=0。

随机效应的预测 $\hat u_i$：用给定数据的条件均值（BLUP/经验贝叶斯）。它依赖全部数据，不只 cluster $i$。

---

## 10.2 二元数据的随机效应模型

### 10.2.1 小域估计

设区域 $i$ 有 $T_i$ 次观测、$y_i$ 次成功，$\pi_i$ 为总体成功比例。固定效应模型把区域当因子，样本比例 $p_i=y_i/T_i$ 就是 $\pi_i$ 的 ML 估计。当 $T_i$ 很小时，$p_i$ 的 SE 很大。

随机效应模型：

$$
\operatorname{logit}(\pi_i)=\alpha+u_i,\qquad u_i\sim N(0,\sigma^2). \tag{10.3}
$$

它用所有区域的数据「借信息」：估计

$$
\hat\pi_i=\frac{e^{\hat u_i+\hat\alpha}}{1+e^{\hat u_i+\hat\alpha}},
$$

这是把 $p_i$ 向总体比例**收缩**的结果。$T_i$ 越大、$\hat\sigma^2$ 越大，收缩越少；$\hat\sigma^2=0$ 时全部收缩到总体比例。

### 10.2.2 例：NBA 罚球

表 10.2 是 2016–2017 赛季第一周 20 位中锋的罚球数据。$T_i$ 只有 3–49 次，样本比例从 0.33 到 1.00，极端值很多。

拟合模型 (10.3)：

$$
\hat\alpha=1.174\ (\mathrm{SE}=0.181),\qquad \hat\sigma=0.425.
$$

对 $u_i=0$ 的球员，罚中概率为 $e^{1.174}/(1+e^{1.174})=0.764$。总体样本比例为 $222/293=0.758$。

**收缩效果**：

- 样本比例范围 $[0.33,1.00]$；
- 模型拟合比例范围 $[0.66,0.81]$。

Towns 3 次罚球中 1 次（0.33），模型估计 0.72；Adams 7 次全中（1.00），模型估计 0.81。极端样本比例被大幅拉回。

**与赛季末真实比例的差距**：

- 样本比例的平均绝对距离 0.124；
- 模型拟合比例的平均绝对距离 0.065。

收缩确实改进了估计。

### 交互演示：罚球比例的收缩

<div class="viz" id="viz-shrink" data-viz>
<div class="viz-head"><p class="viz-title">图 10.2　样本比例向模型估计的收缩</p><p class="viz-sub">原书表 10.2 的重新绘制。横轴为样本比例 $p_i$，纵轴为随机效应模型估计 $\hat\pi_i$；45° 线表示不收缩。选择球员，观察其垂直移动。$T_i$ 越小、$p_i$ 越极端，收缩越大。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="sh-player">球员</label><select id="sh-player"></select></div>
</div><div id="sh-plot"></div>
<div class="viz-readout" id="sh-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>模型估计</span><span class="item"><span class="swatch" style="background:var(--line-strong)"></span>45° 线（无收缩）</span></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-shrink');
    if(!host||!window.CDAChart) return;
    var C=window.CDAChart.Chart;
    var names=['Davis','Cousins','Whiteside','Turner','Gasol','Valanciunas','Monroe','Horford','Embiid','Nurkic','Muscala','Gobert','Lopez','Jokic','Dieng','Adams','Kanter','Towns','Vucevic','Drummond'];
    var T=[39,49,21,13,19,14,13,6,12,19,10,14,13,3,6,7,8,3,8,16];
    var p=[0.82,0.78,0.52,0.77,0.84,0.86,0.92,0.67,0.83,0.63,0.80,0.79,0.92,0.67,1.00,1.00,0.62,0.33,0.62,0.50];
    var ph=[0.79,0.77,0.66,0.77,0.79,0.79,0.81,0.75,0.78,0.71,0.77,0.77,0.81,0.76,0.80,0.81,0.73,0.72,0.73,0.67];
    var sel=document.getElementById('sh-player');
    for(var i=0;i<names.length;i++){
      var o=document.createElement('option');o.value=i;o.textContent=names[i]+'（T='+T[i]+'）';sel.appendChild(o);
    }
    function draw(){
      var k=+sel.value;
      var c=new C(document.getElementById('sh-plot'),{
        height:380,xDomain:[0.3,1.05],yDomain:[0.3,1.05],
        xLabel:'样本比例 p',yLabel:'模型估计 π̂',
        xTickValues:[0.3,0.5,0.7,0.9,1.0],yTickValues:[0.3,0.5,0.7,0.9,1.0],
        xFormat:function(v){return v.toFixed(2)},yFormat:function(v){return v.toFixed(2)}
      });
      c.setScales([0.3,1.05],[0.3,1.05]).axes();
      c.line([[0.3,0.3],[1.05,1.05]],{color:'var(--line-strong)',width:1.4,dash:'5 4'});
      for(var i=0;i<p.length;i++){
        c.dots([[p[i],ph[i]]],{color:i===k?'var(--series-1)':'var(--series-2)',r:i===k?6:3.5});
      }
      c.line([[p[k],p[k]],[p[k],ph[k]]],{color:'var(--series-1)',width:1.6,dash:'3 3'});
      c.label(p[k],ph[k],names[k],{color:'var(--series-1)',dx:6,dy:-6});
      var shrink=p[k]-ph[k];
      document.getElementById('sh-read').innerHTML=
        '<p>'+names[k]+'：$T='+T[k]+'$，样本比例 $='+p[k].toFixed(2)+'$，模型估计 $='+ph[k].toFixed(3)+'$。</p>'+
        '<p>收缩量 $='+shrink.toFixed(3)+'$'+((p[k]>0.758&&ph[k]<p[k])||(p[k]<0.758&&ph[k]>p[k])?'（向总体比例 0.758 移动）':'')+'。</p>'+
        '<p>样本量越小、比例越极端，收缩越大；这是随机效应「借信息」的直接表现。</p>';
    }
    host.__redraw=draw;
    sel.addEventListener('change',draw);
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>

### 10.2.3 例：堕胎意见（再论）

对表 9.1 的 1850 人 × 3 种情形，拟合随机截距模型：

$$
\operatorname{logit}[P(Y_{it}=1\mid u_i)]
=u_i+\alpha+\beta_t+\gamma x_i.
$$

结果：

| 参数 | 估计 | SE | $z$ | $P$ |
|---|---:|---:|---:|---:|
| 截距 | $-0.619$ | 0.378 | $-1.64$ | 0.102 |
| 情形 1 vs 3 | $0.835$ | 0.160 | 5.22 | $<0.001$ |
| 情形 2 vs 3 | $0.292$ | 0.157 | 1.87 | 0.062 |
| 女性 vs 男性 | $0.013$ | 0.490 | 0.03 | 0.979 |
| $\sigma$ | $8.75$ | — | — | — |

解释：

- 对任一个体，情形 1 支持合法化的优势是情形 3 的 $e^{0.835}=2.30$ 倍；
- 女性与「随机效应相同」的男性相比，支持概率几乎相同（$\hat\gamma=0.013$）；
- $\hat\sigma=8.75$ 极高：人们在任一情形下的支持概率高度异质。1850 人中有 1595 人在三种情形下给出完全相同的回答（全支持或全反对）。

**与 GEE 对比**（表 10.3）：

| 效应 | GLMM | GEE |
|---|---:|---:|
| $\beta_1-\beta_3$ | 0.835 (0.160) | 0.149 (0.030) |
| $\beta_1-\beta_2$ | 0.542 (0.157) | 0.097 (0.028) |
| $\beta_2-\beta_3$ | 0.292 (0.157) | 0.052 (0.027) |
| 性别 $\gamma$ | 0.013 (0.490) | 0.003 (0.088) |
| $\sigma$ | 8.75 | — |

GLMM 的估计约是 GEE 的 5–6 倍，SE 也约是 5–6 倍。**这是「条件 vs 边际」的尺度差异，不是哪个模型估错了**。两者的实质结论相同：情形 1 支持率略高，性别差异很小；但 GLMM 的「略高」是就同一个体而言，边际模型是就总体平均而言。

### 交互演示：GLMM 与 GEE 的系数对比

<div class="viz" id="viz-ab" data-viz>
<div class="viz-head"><p class="viz-title">图 10.3　堕胎数据：随机效应模型与边际模型的系数</p><p class="viz-sub">原书表 10.3 的重新绘制。蓝色为 GLMM（条件）估计，橙色为 GEE（边际）估计；误差棒为 95% 区间。选择效应查看比值。GLMM 的估计与 SE 同步放大，所以 z 值相近。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="ab-eff">效应</label><select id="ab-eff"><option value="0" selected>情形 1 vs 3</option><option value="1">情形 2 vs 3</option><option value="2">性别</option></select></div>
</div><div id="ab-plot"></div>
<div class="viz-readout" id="ab-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>GLMM（条件）</span><span class="item"><span class="swatch" style="background:var(--series-2)"></span>GEE（边际）</span></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-ab');
    if(!host||!window.CDAChart) return;
    var C=window.CDAChart.Chart;
    var eff=['情形 1 vs 3','情形 2 vs 3','性别'];
    var gb=[0.835,0.542,0.292,0.013], gs=[0.160,0.157,0.157,0.490];
    var mb=[0.149,0.097,0.052,0.003], ms=[0.030,0.028,0.027,0.088];
    function draw(){
      var k=+document.getElementById('ab-eff').value;
      var c=new C(document.getElementById('ab-plot'),{
        height:320,xDomain:[-1.0,1.2],yDomain:[0.5,3.5],
        xLabel:'估计值（对数优势比尺度）',yLabel:null,
        margin:{top:16,right:20,bottom:44,left:150},
        xTickValues:[-1,-0.5,0,0.5,1.0],
        yTickValues:[1,2,3],yFormat:function(v){return eff[3-Math.round(v)]}
      });
      c.setScales([-1.0,1.2],[0.5,3.5]).axes();
      function bar(y,b,s,col,off){
        c.errorBar(b,b-1.96*s,b+1.96*s,y+off,{color:col,width:2.4,cap:6,size:4});
        c.dots([[b,y+off]],{color:col,r:5});
      }
      bar(3,gb[0],gs[0],'var(--series-1)',0.12);
      bar(3,mb[0],ms[0],'var(--series-2)',-0.12);
      bar(2,gb[1],gs[1],'var(--series-1)',0.12);
      bar(2,mb[1],ms[1],'var(--series-2)',-0.12);
      bar(1,gb[3],gs[3],'var(--series-1)',0.12);
      bar(1,mb[3],ms[3],'var(--series-2)',-0.12);
      var b=gb[k],s=gs[k],bm=mb[k],sm=ms[k];
      document.getElementById('ab-read').innerHTML=
        '<p>'+eff[k]+'：GLMM $='+b.toFixed(3)+'$（SE '+s.toFixed(3)+'），GEE $='+bm.toFixed(3)+'$（SE '+sm.toFixed(3)+'）。</p>'+
        '<p>估计比值 $='+(bm!==0?(b/bm).toFixed(1):'—')+'$，SE 比值 $='+(sm!==0?(s/sm).toFixed(1):'—')+'$；两者接近，所以 $z$ 值相近。</p>'+
        '<p>条件效应的绝对值更大，是因为它比较同一个体；边际效应被个体异质性平均后更接近 0。</p>';
    }
    host.__redraw=draw;
    document.getElementById('ab-eff').addEventListener('change',draw);
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>

### 10.2.4 Rasch 模型

不含性别效应的 GLMM

$$
\operatorname{logit}[P(Y_{it}=1)]=u_i+\alpha+\beta_t
$$

是心理测量学中的 **Rasch 模型**：$u_i$ 是个体能力，$\beta_t$ 是题目容易度。Rasch  originally 把个体项当固定效应、用条件 ML；现代做法多把个体项当随机效应。两者在配对/二分情形下估计相同（10.1.2 的条件 ML 等价），但随机效应版本可以推广到多题目、多组。

### 10.2.5 边际模型还是随机效应模型？

没有绝对答案，取决于问题：

**选随机效应模型，如果**：

- 想估计 cluster 特定项（如每个球员的罚球概率）或它们的变异度；
- 想对联合分布/相关机制建模；
- 关注「群内」效应，且愿意假定随机效应分布；
- 要做预测/收缩。

**选边际模型（GEE），如果**：

- 主要关注总体平均效应（政策、公共卫生）；
- 想比较独立样本的组（群间效应）；
- 不愿假定随机效应的正态分布或条件独立；
- 需要稳健标准误，且 cluster 数较大。

**同时报告两者**是常见做法：它们回答不同问题，结论方向一致即可；若方向不一致，说明「条件」与「边际」的差异本身有实质意义，需要解释。

---

## 10.3 多项反应与多个随机效应

### 10.3.1 失眠研究（再论）

第 9 章用 GEE 拟合了累积 logit 边际模型：

$$
\operatorname{logit}[P(Y_{it}\le j)]
=\alpha_j+\beta_1t+\beta_2x+\beta_3(t\times x).
$$

对应的随机截距模型：

$$
\operatorname{logit}[P(Y_{it}\le j)]
=u_i+\alpha_j+\beta_1t+\beta_2x+\beta_3(t\times x),
\qquad u_i\sim N(0,\sigma^2).
$$

`ordinal::clmm` 使用另一种参数化（潜在变量表示），把效应符号反过来：

$$
\operatorname{logit}[P(Y_{it}\le j)]
=u_i+\alpha_j-\beta_1t-\beta_2x-\beta_3(t\times x).
$$

结果：

| 参数 | 估计 | SE | $z$ | $P$ |
|---|---:|---:|---:|---:|
| occasion | $-1.602$ | 0.283 | $-5.65$ | $<0.001$ |
| treat | $-0.058$ | 0.366 | $-0.16$ | 0.875 |
| occasion:treat | $-1.081$ | 0.380 | $-2.84$ | 0.004 |
| $\sigma$ | 1.905 | — | — | — |

符号与 GEE 相反，但结论相同：

1. 初始时两组分布相近（treat 接近 0）；
2. 安慰剂组随访时更快入睡（occasion 为负，按 clmm 的参数化）；
3. 试验药的时间效应更大（交互为负）。

**与边际模型对比**（表 10.4）：

| 效应 | GEE | GLMM |
|---|---:|---:|
| Occasion | 1.038 (0.168) | 1.602 (0.283) |
| Treatment | 0.034 (0.238) | 0.058 (0.366) |
| Treatment×Occasion | 0.708 (0.244) | 1.081 (0.380) |

GLMM 的估计和 SE 约大 50%，反映中等异质性（$\hat\sigma=1.90$）。用评分 (10,25,45,75)，初始与随访的样本相关为 0.44，与 $\hat\sigma=1.90$ 的随机截距模型相符。

### 交互演示：失眠的边际与条件估计

<div class="viz" id="viz-ins2" data-viz>
<div class="viz-head"><p class="viz-title">图 10.4　失眠数据：GEE 与 GLMM 的效应估计</p><p class="viz-sub">原书表 10.4 的重新绘制。蓝色为 GLMM，橙色为 GEE；误差棒为 95% 区间。选择效应对照数值。GLMM 的估计约大 50%，SE 也约大 50%，所以显著性结论相近。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="in-eff">效应</label><select id="in-eff"><option value="0" selected>Occasion</option><option value="1">Treatment</option><option value="2">Treatment×Occasion</option></select></div>
</div><div id="in-plot"></div>
<div class="viz-readout" id="in-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>GLMM</span><span class="item"><span class="swatch" style="background:var(--series-2)"></span>GEE</span></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-ins2');
    if(!host||!window.CDAChart) return;
    var C=window.CDAChart.Chart;
    var eff=['Occasion','Treatment','Treatment×Occasion'];
    var gb=[1.602,0.058,1.081], gs=[0.283,0.366,0.380];
    var mb=[1.038,0.034,0.708], ms=[0.168,0.238,0.244];
    function draw(){
      var k=+document.getElementById('in-eff').value;
      var c=new C(document.getElementById('in-plot'),{
        height:320,xDomain:[-0.9,2.25],yDomain:[0.5,3.5],
        xLabel:'估计值（累积 logit 尺度）',yLabel:null,
        margin:{top:16,right:20,bottom:44,left:170},
        xTickValues:[-0.5,0,0.5,1,1.5,2],
        yTickValues:[1,2,3],yFormat:function(v){return eff[3-Math.round(v)]}
      });
      c.setScales([-0.9,2.25],[0.5,3.5]).axes();
      function bar(y,b,s,col,off){
        c.errorBar(b,b-1.96*s,b+1.96*s,y+off,{color:col,width:2.4,cap:6,size:4});
        c.dots([[b,y+off]],{color:col,r:5});
      }
      bar(3,gb[0],gs[0],'var(--series-1)',0.12); bar(3,mb[0],ms[0],'var(--series-2)',-0.12);
      bar(2,gb[1],gs[1],'var(--series-1)',0.12); bar(2,mb[1],ms[1],'var(--series-2)',-0.12);
      bar(1,gb[2],gs[2],'var(--series-1)',0.12); bar(1,mb[2],ms[2],'var(--series-2)',-0.12);
      document.getElementById('in-read').innerHTML=
        '<p>'+eff[k]+'：GLMM $='+gb[k].toFixed(3)+'$（SE '+gs[k].toFixed(3)+'），GEE $='+mb[k].toFixed(3)+'$（SE '+ms[k].toFixed(3)+'）。</p>'+
        '<p>比值：估计 $'+(gb[k]/mb[k]).toFixed(2)+'$，SE $'+(gs[k]/ms[k]).toFixed(2)+'$。</p>'+
        '<p>两者结论一致；GLMM 的条件效应更大，SE 也更大，$z$ 值相近。</p>';
    }
    host.__redraw=draw;
    document.getElementById('in-eff').addEventListener('change',draw);
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>

### 10.3.2 荟萃分析：随机截距与随机斜率

表 10.5 是 41 项溃疡手术研究中的 3 项。每项研究比较新式与旧式手术，反应为复发出血。随机截距模型：

$$
\operatorname{logit}[P(Y_{i1}=1)]=u_i+\alpha+\beta,\qquad
\operatorname{logit}[P(Y_{i2}=1)]=u_i+\alpha.
$$

$\beta$ 是每项研究共同的对数优势比。书中 41 项研究的拟合：$\hat\beta=-1.173$（SE 0.118），$\hat\sigma=0.820$。与把研究当固定效应的估计 $-1.220$（SE 0.119）接近。

允许治疗效应随研究变化：

$$
\operatorname{logit}[P(Y_{i1}=1)]=u_i+\alpha+(\beta+v_i),\qquad
\operatorname{logit}[P(Y_{i2}=1)]=u_i+\alpha. \tag{10.4}
$$

$(u_i,v_i)$ 二元正态，$v_i$ 是随机斜率。书中 41 项研究的拟合：$\hat\beta=-1.2965$（SE 0.272），$\hat\sigma_v=1.50$。Wald $z=-4.76$，比随机截距模型的 $z=-9.97$ 弱得多。原因：治疗效应在各研究间变异大，均值更难精确估计。

**注意**：41 项研究的完整数据本机不可得（教材网站文件未获取），本讲只复现表 10.5 的 3 项研究与样本 OR，不伪造 41 项汇总。书中数值均明确标注为引用。

---

## 10.4 多水平（层次）模型

### 10.4.1 两水平模型

学生嵌套于学校，学校嵌套于学区……层次模型为每个水平设随机效应。

第一水平（学生）：

$$
\operatorname{logit}[P(Y_{ijt}=1)]
=u_{ij}+\alpha_j+\beta_1x_{1ij}+\beta_2x_{2ijt}.
$$

第二水平（学校）：

$$
\alpha_j=s_j+\alpha+\beta_3x_{3j}+\beta_4x_{4j}.
$$

代入得

$$
\operatorname{logit}[P(Y_{ijt}=1)]
=u_{ij}+s_j+\alpha+\beta_1x_{1ij}+\beta_2x_{2ijt}+\beta_3x_{3j}+\beta_4x_{4j}.
$$

$u_{ij}$ 是学生随机截距，$s_j$ 是学校随机截距。两个方差分量分别描述学生间与学校间的异质性。

### 10.4.2 例：吸烟预防研究

1600 名七年级学生，135 个班级，28 所学校。干预为校本课程（SC）与电视项目（TV）的 $2\times2$ 析因。反应为随访 THK 是否 $>2$。

模型：

$$
\operatorname{logit}[P(Y_{ijk}=1)]
=c_{jk}+s_k+\alpha+\beta_1\mathrm{PTHK}_{ijk}+\beta_2\mathrm{SC}_{ijk}+\beta_3\mathrm{TV}_{ijk}.
$$

书中结果：

| 参数 | 估计 | SE | $z$ |
|---|---:|---:|---:|
| 截距 | $-1.132$ | 0.178 | $-6.35$ |
| PTHK | $0.395$ | 0.046 | 8.54 |
| SC | $0.800$ | 0.169 | 4.74 |
| TV | $0.108$ | 0.168 | 0.64 |

随机效应：班级 SD 0.409，学校 SD 0.253。SC 高度显著，TV 不显著。

**忽略层次会怎样？** 普通 logistic 的固定效应估计接近（SC 0.765、TV 0.123），但 SC 的 SE 从 0.169 降到 0.106，TV 从 0.168 降到 0.105。**群间效应的 SE 被严重低估**——这与第 9 章的规律一致。

**注意**：表 10.6 只给出 3 行示例，完整 1600 行数据本机不可得；上述多水平输出为原书引用，未在本机重拟合。

---

## 10.5 潜在类别模型

### 10.5.1 条件独立分解

潜在类别模型假定存在一个**定性**潜在变量 $Z$（$q$ 个类别），使得给定 $Z=z$，$T$ 个反应变量条件独立：

$$
P(Y_1=y_1,\ldots,Y_T=y_T)
=\sum_{z=1}^{q}P(Z=z)\prod_{t=1}^{T}P(Y_t=y_t\mid Z=z).
$$

它与 GLMM 的差别：GLMM 的潜在变量是**连续正态**的随机效应；潜在类别模型的潜在变量是**离散类别**的混合。两者都是「未观测异质性」的建模方式。

模型参数：

- 类别比例 $P(Z=z)$，$q-1$ 个自由参数；
- 条件反应概率 $P(Y_t=y_t\mid Z=z)$。

$q$ 通常取 2–4；从 $q=2$ 开始，若拟合不足再增加。$q$ 增大时似然可能多峰，应用不同起始值多次拟合。

### 10.5.2 例：七位病理医师的评定一致性

表 10.7 是 7 位病理医师对 118 张宫颈切片的癌判定（1 = 有，0 = 无）。表中有 20 个非空格，108 个空格。

拟合潜在类别模型（`poLCA`，本课实跑）：

| $q$ | $G^2$ | $df$ | AIC |
|---:|---:|---:|---:|
| 1（相互独立） | 476.78 | 111 | 1062.93 |
| 2 | 62.37 | 103 | 664.51 |
| 3 | 15.26 | 95 | 633.41 |
| 4（书中） | 6.4 | 87 | 640.6 |

$q=1$ 拟合极差；$q=2$ 仍有明显失拟（全阴性格的拟合值 23.0，观测 34）；$q=3$ 拟合充分，AIC 最小；$q=4$ 的 AIC 反而更大。

**三类别模型的条件概率**（本课 poLCA 输出，与表 10.9 一致）：

| 类别 | 比例 | A | B | C | D | E | F | G |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.445 | 1.000 | 0.981 | 0.858 | 0.586 | 1.000 | 0.476 | 1.000 |
| 2 | 0.182 | 0.513 | 1.000 | 0.000 | 0.058 | 0.751 | 0.000 | 0.631 |
| 3 | 0.374 | 0.057 | 0.138 | 0.000 | 0.000 | 0.055 | 0.000 | 0.000 |

解释：

- 类别 1：多数医师判为癌（A、B、E、G 几乎一致，C、D 也偏高）；
- 类别 2：强烈分歧（C、D、F 很少判癌，B、E、G 常判癌）；
- 类别 3：几乎全部判无癌。

模型估计 18.2% 的病例落在「分歧」类别。这个类别值得进一步调查（切片质量？诊断标准？）。

**警告**：潜在类别是统计构造，不要把类别 1 直接等同于「真正患癌」。这是具体化（reification）错误。

### 交互演示：潜在类别的条件概率剖面

<div class="viz" id="viz-latent" data-viz>
<div class="viz-head"><p class="viz-title">图 10.5　三类别模型：七位医师的条件判癌概率</p><p class="viz-sub">本课 poLCA 复算，与表 10.9 一致。横轴为七位病理医师，纵轴为 $P(\text{判癌}=1\mid Z=z)$。类别 1 整体高、类别 2 分歧、类别 3 整体低。选择类别查看读数。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="lc-class">潜在类别</label><select id="lc-class"><option value="0" selected>类别 1（44.5%）</option><option value="1">类别 2（18.2%）</option><option value="2">类别 3（37.4%）</option></select></div>
</div><div id="lc-plot"></div>
<div class="viz-readout" id="lc-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>类别 1</span><span class="item"><span class="swatch" style="background:var(--series-2)"></span>类别 2</span><span class="item"><span class="swatch" style="background:var(--series-3)"></span>类别 3</span></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-latent');
    if(!host||!window.CDAChart) return;
    var C=window.CDAChart.Chart;
    var names=['A','B','C','D','E','F','G'];
    var P=[[1.000,0.981,0.858,0.586,1.000,0.476,1.000],
           [0.513,1.000,0.000,0.058,0.751,0.000,0.631],
           [0.057,0.138,0.000,0.000,0.055,0.000,0.000]];
    var prop=[0.445,0.182,0.374];
    function draw(){
      var k=+document.getElementById('lc-class').value;
      var c=new C(document.getElementById('lc-plot'),{
        height:340,xDomain:[0.5,7.5],yDomain:[0,1.05],
        xLabel:'病理医师',yLabel:'P(判癌 = 1 | 类别)',
        xTickValues:[1,2,3,4,5,6,7],
        xFormat:function(v){return names[Math.round(v)-1]},
        yTickValues:[0,0.25,0.5,0.75,1],
        yFormat:function(v){return v.toFixed(2)}
      });
      c.setScales([0.5,7.5],[0,1.05]).axes();
      for(var z=0;z<3;z++){
        var pts=[];for(var j=0;j<7;j++)pts.push([j+1,P[z][j]]);
        c.line(pts,{color:'var(--series-'+(z+1)+')',width:z===k?3.2:1.4,opacity:z===k?1:0.45});
        c.dots(pts,{color:'var(--series-'+(z+1)+')',r:z===k?5:3});
      }
      document.getElementById('lc-read').innerHTML=
        '<p>类别 '+(k+1)+'（比例 $'+prop[k].toFixed(3)+'$）：最高为 '+names[P[k].indexOf(Math.max.apply(null,P[k]))]+
        '（$'+Math.max.apply(null,P[k]).toFixed(2)+'$），最低为 '+names[P[k].indexOf(Math.min.apply(null,P[k]))]+
        '（$'+Math.min.apply(null,P[k]).toFixed(2)+'$）。</p>'+
        '<p>类别 2 的剖面最分散：C、D、F 接近 0，B 为 1.00；这就是「分歧类别」。</p>'+
        '<p>潜在类别是统计构造，不是「真实病种」；不要把它直接具体化。</p>';
    }
    host.__redraw=draw;
    document.getElementById('lc-class').addEventListener('change',draw);
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>

---

## 完整案例：GLMM 建模的六步

### 第一步：确定 cluster 与目标

- cluster 是什么？个体、家庭、班级、研究？
- 目标是估计 cluster 特定效应、方差分量，还是总体平均？
- 若目标是总体平均，先考虑第 9 章的 GEE；若目标是 cluster 特定/异质性，考虑 GLMM。

### 第二步：写模型

- 固定效应：研究问题关心的协变量；
- 随机效应：至少随机截距；若效应可能随 cluster 变化，加随机斜率；
- 分布：二元用 logit/probit；有序用累积 logit；计数用 Poisson/NB。

### 第三步：拟合与检查

- `lme4::glmer`（二元/计数）、`ordinal::clmm`（有序）；
- 增大 `nAGQ` 检查估计稳定性；
- 检查收敛、奇异拟合（方差估计为 0）；
- 多水平模型可用 Laplace，但要注意其近似误差。

### 第四步：推断

- 固定效应：Wald/LR；
- 方差分量：边界检验，$P$ 值为 $\chi^2_1$ 右尾的一半；
- 随机效应预测：BLUP，依赖全部数据；
- 报告 $\hat\sigma$ 与 cluster 数。

### 第五步：与边际模型对照

- 同时拟合 GEE 与 GLMM；
- 比较条件/边际估计的比值是否与 $\hat\sigma$ 一致；
- 若结论方向不同，解释「条件 vs 边际」的实质含义。

### 第六步：敏感性分析

- 改变随机效应结构（随机截距 vs 随机斜率）；
- 改变链接/分布；
- 检查 influential clusters；
- 缺失数据：GLMM 在 MAR 下无偏（需正确建模），GEE 需 MCAR。

### 一个诊断例子

罚球数据中，Towns 3 次中 1 次（0.33），样本比例极端。若直接报告 0.33，会误导；GLMM 给 0.72，并把所有球员压缩到 0.66–0.81。**收缩不是「篡改数据」，而是明确假定球员来自一个总体、用总体信息改进小样本估计。** 如果研究问题是「Towns 的真实罚球概率是多少」，GLMM 的估计更合理；如果问题是「这 3 次罚球的描述性比例」，0.33 就是答案。模型选择取决于问题。

---

## 原书问题记录

1. **译稿页眉页码**：写「原书第 288–313 页」，是 PDF 物理页；纸书印刷页为 273–298，偏移 15。
2. **表 10.2 的重构**：表中只给 $T_i$、$p_i$、$\hat\pi_i$ 与赛季末比例；$p_i$ 四舍五入到两位。本课用 $y_i=\mathrm{round}(p_iT_i)$ 重构，20 人合计 222/293，与书中总比例一致；个别球员的 $y_i$ 可能因四舍五入有 ±1 的歧义。
3. **罚球 LR 的 $P$ 值**：书中说「$P$ 值是 1.56 以上卡方右尾概率的一半，即 0.21」。但 $\chi^2_1$ 在 1.56 以上的右尾是 0.2107，一半是 **0.105**；0.21 是未校正的右尾。句子的指代不清（「which is 0.21」指 P 值还是右尾概率？）。本课 R 同时打印两者；结论（不拒绝 $\sigma=0$）不变，但严格按边界检验应报告 0.105。
4. **`deviance(glmer)` 不是 $-2\log L$**：`lme4` 的 `deviance()` 对 `glmer` 返回条件偏差（本课为 16.78），而 `summary()` 里的 deviance 是 $-2\log L$（29.8）。做 LR 时必须用 $-2\log L$ 的差，否则会得到 14.54 而不是 1.57。
5. **GLMM 与条件 ML 的等价**：二元配对、样本对数优势比非负时，GLMM 的 $\hat\beta$ 等于条件 ML 的 $\log(n_{12}/n_{21})$。环境数据 0.210 与 $\log(132/107)$ 完全一致。
6. **堕胎 GLMM 的 $\hat\sigma=8.75$**：极高，反映 1595/1850 人三种情形回答完全相同。这个数不要当「精确的总体标准差」解释；它说明模型用极大的随机效应吸收了个体异质性。
7. **性别 SE 的差异**：GLMM 的 gender SE 0.490，GEE 0.088。两者都说明「性别差异证据弱」，但对精度的表述完全不同；报告时必须说明模型类型。
8. **表 10.4 的「约大 50%」**：指失眠数据，不是堕胎数据的 5–6 倍。不同数据的异质性不同，倍数也不同。
9. **`clmm` 的符号**：`ordinal` 用潜在变量参数化，效应符号与 GEE 相反；SE 与 $z$ 的绝对值相同。不要因为符号为负就说「治疗有害」。
10. **相关系数 0.44**：用评分 (10,25,45,75) 计算初始与随访的 Pearson 相关，本课复算 0.443；这是描述性相关，不是随机效应模型参数。
11. **表 10.5 只有 3 项研究**：完整 41 项数据本机不可得；书中 $\hat\beta=-1.173$、$\hat\sigma_v=1.50$ 等为引用，本课未重新拟合，也未伪造 41 项汇总。
12. **随机斜率模型的 $z$**：$\hat\beta=-1.2965$（SE 0.272），$z=-4.76$；随机截距模型 $z=-9.97$。加入随机斜率后 SE 变大，是因为治疗效应在研究间异质；不是模型变差。
13. **表 10.6 只有 3 行**：完整 1600 行吸烟数据本机不可得；多水平输出为引用。普通 logistic 的 SC/TV SE（0.106/0.105）明显小于多水平（0.169/0.168），这是忽略层次的后果。
14. **潜在类别的 $G^2$**：表 10.7 高度稀疏（128 格中 108 空），$G^2$ 的卡方近似偏保守，$P$ 值偏大；不要只看 $P$ 值，要结合 AIC、拟合值与剖面解释。本课 poLCA 复算 $q=1,2,3$ 的 $G^2$ 与 AIC 与书一致。
15. **$q=2$ 的「小偏差」**：书中 $G^2=62.4$ 看起来不大，但全阴性格的拟合值 23.0 对观测 34，仍有实质失拟。稀疏表的偏差不能当唯一标准。
16. **poLCA 的 1/2 编码**：`poLCA` 要求响应为 1/2；本课用 `2 - car` 转换，使 1 = 判癌、2 = 无癌。`probs[[nm]][,1]` 才是 $P(Y=1\mid Z)$。
17. **潜在类别比例**：本课 poLCA 得 0.445/0.182/0.374，与书一致；不同起始值可能收敛到不同局部解，需 `nrep` 多次拟合。
18. **Gauss–Hermite 的 $q$**：书中环境/堕胎用 `nAGQ=100`、罚球 50、失眠 20；本课沿用。默认 $q$ 很小，可能低估方差分量或使估计不稳；应做 $q$ 敏感性检查。
19. **`ordinal` 的警告**：包用 R 4.6.1 建造，本机 R 4.6.0 运行正常；结果与书一致。
20. **未复算项**：Ulcers 41 项、Smoking 1600 行、Table 10.6 完整数据本机不可得；相关数值均标注为原书引用。`lme4`、`ordinal` 本机已有，`poLCA` 为本次安装。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 10.1　条件 vs 边际</div>
<p>某 GLMM 的固定效应 $\hat\beta=0.8$，$\hat\sigma=1.5$。若边际模型的对应估计约为 $\beta/\sqrt{1+0.346\sigma^2}$，求近似边际 $\beta$ 与两个 OR；说明差距的来源。</p>
<details><summary>展开答案</summary>
<div><p>$\sqrt{1+0.346(2.25)}=\sqrt{1.7785}=1.334$，边际 $\beta\approx0.8/1.334=0.600$。条件 OR $e^{0.8}=2.23$，边际 OR $e^{0.6}=1.82$。差距来自对个体异质性取平均：logit 非线性，平均后的曲线更平，OR 更接近 1。这是不可合并性，不是偏倚。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.2　收缩</div>
<p>罚球数据总体比例 0.758。Towns 3 次中 1 次（0.33），模型估计 0.72；Adams 7 次全中（1.00），模型估计 0.81。哪个收缩更大？为什么？</p>
<details><summary>展开答案</summary>
<div><p>Towns 收缩 $0.33\to0.72$，绝对 0.39；Adams $1.00\to0.81$，绝对 0.19。Towns 的样本量更小（3 vs 7）且比例更极端，收缩更大。收缩量随 $T_i$ 减小、$|p_i-0.758|$ 增大而增大；这是经验贝叶斯/随机效应「借信息」的体现。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.3　边界检验</div>
<p>罚球模型与零模型的 LR 为 1.57。求正确的边界校正 $P$ 值与未校正右尾 $P$ 值；书中的 0.21 是哪一个？结论是什么？</p>
<details><summary>展开答案</summary>
<div><p>$\chi^2_1$ 右尾 $P=0.2107$；边界校正 $P=0.1054$。书中的 0.21 是未校正右尾，不是「一半」。两者都不拒绝 $\sigma=0$；但严格按边界分布应报告 0.105。结论：没有足够证据说明球员间存在异质性（部分因为 $T_i$ 太小）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.4　堕胎 GLMM 的解释</div>
<p>堕胎 GLMM 为 $\operatorname{logit}[P(Y_{it}=1\mid u_i)]=u_i-0.619+0.835I(t=1)+0.292I(t=2)+0.013x_i$。求情形 1 vs 3、情形 2 vs 3 的条件 OR；性别 OR 的 95% 区间说明什么？</p>
<details><summary>展开答案</summary>
<div><p>$e^{0.835}=2.30$，$e^{0.292}=1.34$。性别：$e^{0.013}=1.01$，95% CI $e^{0.013\pm1.96(0.490)}=(0.39,2.63)$，极宽，说明在个体异质性极大的情况下，性别效应几乎无法精确估计；数据与「无性别差异」相容，但也不排除很大差异。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.5　GLMM 与 GEE 的比值</div>
<p>堕胎数据中，GLMM 的 sit1 估计 0.835（SE 0.160），GEE 0.149（SE 0.030）。求估计比值与 SE 比值；为什么 $z$ 值接近？</p>
<details><summary>展开答案</summary>
<div><p>估计比值 5.60，SE 比值 5.33。$z$ 分别为 $0.835/0.160=5.22$ 与 $0.149/0.030=4.97$，接近。因为条件效应放大时，其不确定性也同比例放大；两者的标准化距离相似，实质结论一致。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.6　clmm 的符号</div>
<p>失眠 clmm 的 occasion 估计为 $-1.602$，GEE 为 $+1.038$。为什么符号相反？随访时入睡时间是更快还是更慢？</p>
<details><summary>展开答案</summary>
<div><p>clmm 使用潜在变量参数化，模型写成 $P(Y\le j)=u_i+\alpha_j-\beta t$，所以系数符号与 GEE 的 $+\beta t$ 相反。occasion 为负意味着随访时 $P(Y\le j)$ 更大（更偏向低类别），即入睡更快。两种参数化的实质结论相同。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.7　随机斜率</div>
<p>溃疡荟萃分析中，随机截距模型的治疗 $z=-9.97$，随机斜率模型 $z=-4.76$。为什么加入随机斜率后证据变弱？这是否说明治疗无效？</p>
<details><summary>展开答案</summary>
<div><p>随机斜率允许治疗效应在各研究间变化；$\hat\sigma_v=1.50$ 很大，均值 $\beta$ 的 SE 从 0.118 增到 0.272，$z$ 变小。这不是「治疗无效」，而是「平均效应仍显著为负，但各研究效应异质，均值的精确度下降」。$z=-4.76$ 仍是强证据。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.8　多水平 SE</div>
<p>吸烟研究中，多水平模型 SC 的 SE 0.169，普通 logistic 0.106。为什么差距这么大？TV 呢？</p>
<details><summary>展开答案</summary>
<div><p>SC 与 TV 是学校/班级层面的群间效应；同一班级学生的反应相关，有效样本量接近班级数而非学生数。普通 logistic 把 1600 人当独立，严重低估 SE。TV 的 SE 也从 0.168 降到 0.105，同样被低估。群间效应受 cluster 数限制，这是第 9 章规律的再次体现。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.9　潜在类别的解释</div>
<p>三类别模型中，某病例的七位医师评定为 (1,1,0,0,1,0,1)。用表 10.9 的条件概率，粗略判断它更可能属于哪个类别；若属于类别 2，说明什么？</p>
<details><summary>展开答案</summary>
<div><p>该模式 A、B、E、G 判癌，C、D、F 判无癌，正是类别 2 的典型「分歧」模式。类别 2 的条件概率为 A 0.513、B 1.000、C 0、D 0.058、E 0.751、F 0、G 0.631，与该模式吻合。若属于类别 2，说明该病例处于诊断标准不一致的情形，需要复核而非简单判为有病/无病。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.10　AIC 与 q</div>
<p>表 10.8 中 $q=1,2,3,4$ 的 AIC 为 1062.9、664.5、633.4、640.6。选哪个 $q$？为什么 $q=2$ 的 $G^2=62.4$ 看起来不大却仍不够？</p>
<details><summary>展开答案</summary>
<div><p>AIC 最小的是 $q=3$（633.4），$q=4$ 反而略大，所以选 3。$q=2$ 的 $G^2=62.4$ 相对 103 自由度不算大，但全阴性格的拟合值 23.0 对观测 34 显示实质失拟；稀疏表的 $G^2$ 卡方近似偏保守，不能只看 $P$ 值。还应看拟合值与剖面的可解释性。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.11　Rasch 模型</div>
<p>Rasch 模型 $\operatorname{logit}[P(Y_{it}=1)]=u_i+\alpha+\beta_t$ 中，$u_i$ 与 $\beta_t$ 各代表什么？若把 $u_i$ 当固定效应，用什么方法估计？</p>
<details><summary>展开答案</summary>
<div><p>$u_i$ 是个体能力（随机效应），$\beta_t$ 是题目容易度（固定效应）；$\alpha$ 是总体截距。把 $u_i$ 当固定效应时，用条件 logistic/条件 ML 消掉个体项（Rasch 的原始做法）。现代随机效应版本用边际 ML 积分掉 $u_i$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.12　模型选择</div>
<p>一项多中心临床试验，主要问题是「新药相对安慰剂的总体平均疗效」。中心数 40，每中心 20–50 人。你会用 GEE 还是 GLMM？若还想知道「中心间疗效差异有多大」，又该用什么？</p>
<details><summary>展开答案</summary>
<div><p>总体平均疗效：GEE（边际模型）更直接，稳健 SE；40 个中心不算太少。若要估计中心间疗效差异，用随机斜率 GLMM，报告 $\hat\sigma_v$；也可同时报告 GEE 与 GLMM 作为敏感性分析。两者回答不同问题，不冲突。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.13　$\sigma=0$ 的边界</div>
<p>为什么检验 $H_0:\sigma=0$ 不能用普通 Wald $z=\hat\sigma/\mathrm{SE}$？LR 的零分布是什么？若 LR=3.84，$P$ 是多少？</p>
<details><summary>展开答案</summary>
<div><p>$\sigma$ 不能为负，$H_0$ 在参数空间边界；$\hat\sigma$ 在 $H_0$ 下不服从围绕 0 的正态分布，Wald 检验无效。LR 的零分布是 $\frac12\chi^2_0+\frac12\chi^2_1$；$P=0.5P(\chi^2_1>3.84)=0.025$。若 $\hat\sigma=0$，LR=0，$P=1$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.14　潜在类别的具体化</div>
<p>有人说「类别 1 就是真正患癌的病例，类别 3 就是真正没病的」。这句话有什么问题？应该怎样表述？</p>
<details><summary>展开答案</summary>
<div><p>这是具体化（reification）：潜在类别是模型为了解释条件独立而构造的统计类别，不一定对应真实的疾病状态。类别 1 只表示「多数医师倾向于判癌」的模式，类别 3 表示「多数判无癌」的模式；它们可能混合了真实病例、切片质量、诊断标准等因素。应表述为「与判癌模式一致的潜在类别」，而不是「真正患癌」。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 广义线性混合模型 | generalized linear mixed model (GLMM) | 含随机效应的 GLM |
| 固定效应 | fixed effect | 适用于所有类别 |
| 随机效应 | random effect | 从总体抽出的组效应 |
| 随机截距 | random intercept | 每组一个截距 |
| 随机斜率 | random slope | 每组一个斜率 |
| 方差分量 | variance component | 随机效应的方差 |
| 条件独立 | conditional independence | 给定 $u_i$ 后独立 |
| 边际模型 | marginal model | 总体平均 |
| 个体特定 | subject-specific | 条件于个体 |
| logistic-正态模型 | logistic-normal model | logit + 正态随机效应 |
| 小域估计 | small-area estimation | 小样本区域估计 |
| 收缩 | shrinkage | 向总体均值拉回 |
| 借信息 | borrowing strength | 用总体信息改进入估计 |
| Gauss–Hermite 求积 | Gauss–Hermite quadrature | 数值积分 |
| 自适应求积 | adaptive quadrature | 更高效的求积 |
| Laplace 近似 | Laplace approximation | 二次近似 |
| BLUP | best linear unbiased prediction | 随机效应预测 |
| 边界检验 | boundary test | $\sigma=0$ 的 LR |
| 项目反应模型 | item response model | Rasch 等 |
| Rasch 模型 | Rasch model | 能力 + 容易度 |
| 荟萃分析 | meta-analysis | 汇总多项研究 |
| 随机斜率模型 | random-slope model | 效应随研究变化 |
| 多水平模型 | multilevel model | 嵌套随机效应 |
| 层次模型 | hierarchical model | 同多水平 |
| 潜在类别模型 | latent class model | 定性潜在变量 |
| 条件独立分解 | conditional independence factorization | 潜在类别核心 |
| 具体化 | reification | 把构造当实体 |
| AIC | Akaike information criterion | 模型选择 |
| 稀疏表 | sparse table | 空格多 |

---

## 易错点

1. **把随机效应当固定效应解释**。随机效应是总体抽样的组效应；固定效应是固定类别的参数。
2. **把 GLMM 的 $\beta$ 当总体平均效应**。GLMM 是条件效应；总体平均要用边际模型或对 $u_i$ 积分。
3. **以为 GLMM 与 GEE 应该给出相同数值**。它们回答不同问题；数值不同是正常的。
4. **忽略 $\sigma$ 的尺度**。$\sigma$ 大不代表模型「差」，而代表异质性强；但它会使条件/边际差距变大。
5. **用 Wald 检验 $\sigma=0$**。边界问题；用 LR 并取半。
6. **LR 的自由度**。$\sigma=0$ 的检验是 $0.5\chi^2_0+0.5\chi^2_1$，不是普通 $\chi^2_1$。
7. **把 `deviance(glmer)` 当 $-2\log L$**。`lme4` 的 `deviance()` 可能返回条件偏差；LR 要用 `-2*logLik`。
8. **Gauss–Hermite $q$ 太小**。默认 $q=5$ 可能不够；增大 $q$ 检查稳定性。
9. **把 `clmm` 的负号当治疗有害**。符号取决于参数化；看 $P(Y\le j)$ 的方向。
10. **忽略随机效应的收缩**。小样本、极端比例的估计会被拉向总体；报告时要说明。
11. **把收缩当「伪造数据」**。收缩是模型假定 + 借信息的后果；若问题只要描述性比例，就不要用 GLMM。
12. **随机斜率模型与随机截距模型混比**。加入随机斜率后 SE 变大是正常的；不是模型失败。
13. **多水平模型忽略层次**。普通 GLM 的群间效应 SE 会被低估；必须用多水平/聚类方法。
14. **潜在类别的 $q$ 靠 $G^2$ 单独决定**。稀疏表 $G^2$ 偏保守；结合 AIC、拟合值、可解释性。
15. **把潜在类别具体化**。类别是统计构造，不是真实病种；不要直接等同。
16. **poLCA 的 1/2 编码搞反**。`probs[[nm]][,1]` 是第一个编码的概率；本课用 1=判癌、2=无癌。
17. **忽略局部解**。潜在类别模型多峰；用 `nrep` 多次拟合，比较似然。
18. **随机效应预测当真实值**。BLUP 依赖模型与全部数据，有收缩；不是每个 cluster 的「真值」。
19. **以为 GLMM 在 MAR 下自动无偏**。需要正确建模缺失机制/联合分布；普通 GLMM 的 MAR 性质依赖模型正确。
20. **忘记报告 cluster 数与每群观测数**。GLMM 的方差分量与 SE 依赖它们；只报总样本量不够。

---

## 复习清单

- [ ] 能写出 GLMM 的一般形式 (10.1)。
- [ ] 能说明固定效应与随机效应的区别。
- [ ] 能解释随机截距如何产生组内正相关。
- [ ] 能写出二元配对的 logistic-正态模型 (10.2)。
- [ ] 能说明 GLMM 与条件 logistic 的等价条件。
- [ ] 能解释条件 OR 与边际 OR 的差异，以及不可合并性。
- [ ] 能复述 Gauss–Hermite、Laplace、自适应求积的差别。
- [ ] 能解释 $\sigma=0$ 的边界检验与半卡方 $P$ 值。
- [ ] 能说明小域估计的收缩机制。
- [ ] 能复算罚球数据的 $\hat\alpha$、$\hat\sigma$ 与收缩范围。
- [ ] 能解释罚球 LR 1.57 的两种 $P$ 值（0.21 与 0.105）。
- [ ] 能复述堕胎 GLMM 的 $\hat\beta_t$、$\hat\gamma$、$\hat\sigma$。
- [ ] 能比较堕胎 GLMM 与 GEE 的估计和 SE 比值。
- [ ] 能写出 Rasch 模型并解释 $u_i$ 与 $\beta_t$。
- [ ] 能说明边际模型与随机效应模型各自的适用场景。
- [ ] 能写出累积 logit 随机截距模型。
- [ ] 能解释 `clmm` 符号与 GEE 相反的原因。
- [ ] 能比较失眠 GEE 与 GLMM 的估计（约 50% 差异）。
- [ ] 能写出随机截距 + 随机斜率模型 (10.4)。
- [ ] 能解释荟萃分析中 $\sigma_v$ 与治疗效应 SE 的关系。
- [ ] 能写出两水平模型并解释两个方差分量。
- [ ] 能说明忽略层次结构对群间 SE 的影响。
- [ ] 能写出潜在类别模型的条件独立分解。
- [ ] 能解释 $q$ 的选择、AIC 与稀疏表的注意事项。
- [ ] 能说明潜在类别「具体化」的危险。

> **下一讲**：[第 11 章　分类与平滑](11-classification-smoothing.html) —— 本章用随机效应处理异质性；下一讲转向另一类「未观测结构」：用核、样条、惩罚与贝叶斯方法平滑概率，处理分类与预测中的非线性与高维问题。
