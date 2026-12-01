# 第 12 章　分类数据分析的历史巡览

## 学习目标

读完这一讲，你应该能够：

1. 按时间顺序说出分类数据分析（CDA）从 1900 年到当代的关键节点；
2. 复述 Pearson–Yule 之争的核心：连续潜在变量 vs 离散格计数，以及「关联度量」应如何定义；
3. 说明 Pearson 的 $rc-1$ 与 Fisher 的 $(r-1)(c-1)$ 自由度之争，并解释为什么 Fisher 是对的；
4. 用 $2\times2$ 表手算优势比，并说明 Simpson 悖论：分层与合并的关联方向可以相反；
5. 说出 Fisher 在精确检验、品茶实验、判别分析与列联表评分上的贡献；
6. 叙述 logistic 回归的谱系：Bliss 的 probit、Berkson 的 logit、Rasch 模型、McFadden 的离散选择、McCullagh 的累积 logit；
7. 说明 Nelder–Wedderburn 的 GLM 统一、Liang–Zeger 的 GEE 与 GLMM 的出现如何连接本书各章；
8. 叙述对数线性模型在 Goodman、Cochran、Bishop–Fienberg–Holland、Koch 等人手中的发展；
9. 解释「历史争论」如何塑造成今天的软件默认值与术语（如自由度、优势比、边际 vs 条件）；
10. 用自己的话说明：为什么统计方法的历史不是花边，而是理解方法假设与争议的来源。

## 先修检查

这一讲默认你已经学完：

- **第 2 讲**：列联表、卡方检验、优势比、Simpson 悖论；
- **第 4 讲**：logistic 回归；
- **第 7 讲**：对数线性模型与图模型；
- **第 8–10 讲**：配对数据、GEE、GLMM；
- **第 11 讲**：LDA、分类树、GAM、lasso。

这一讲没有新的数学推导，但会反复调用这些概念。若某个术语陌生，回到对应讲次；历史讲的作用是**把分散的方法串成一条线**。

---

## 学习定位

本讲对应原书第 12 章，**印刷页 325–330**，PDF 物理页 340–345（偏移 15）。译稿对应 `chapter19.html`。原书章标题带星号（`*`），表示选读；它没有数据、没有公式编号，只有一篇约六页的历史综述。

**本讲的处理方式**：

- 历史事实、人名、年份按原书叙述；**未独立核对外部史学文献**，凡是原书未展开的细节，本讲不补写；
- 原书没有图。本讲的 3 张图都是**教学构造**：时间线、自由度对照、Simpson 悖论示意；数据来源在每张图下注明；
- 原书没有可复算的数据集。本讲用一个 R 小脚本做两件事：模拟 Fisher 的 11,688 张表，核对 $E(X^2)\approx df$；复算肾结石例子的分层/合并优势比。这两项都是**教学复算**，不是原书数据。

> **关于页码**：译稿页眉写「原书第 340–345 页」，这是 PDF 物理页；纸书印刷页是 325–330。本讲引用一律用印刷页。

---

## 12.1 Pearson–Yule 关联之争

### 12.1.1 1900：Pearson 的卡方

1900 年，Karl Pearson（1857–1936）在伦敦提出卡方统计量

$$
X^2=\sum_{\text{cells}}\frac{(O-E)^2}{E}. \tag{12.1}
$$

动机之一听起来很现代：检验蒙特卡洛轮盘的结果是否随机；另一个动机是检验二维列联表的独立性。

四年后，Pearson 引入 **contingency**（列联）一词，把它定义为「分类偏离独立概率的总程度」，并提出度量来描述这种偏离、估计潜在的相关。

**Pearson 的立场**：列联表背后存在一个**连续的双变量分布**；分类只是对这个连续统的粗化。因此，关联应当用「潜在连续变量之间的相关」来刻画，度量应逼近这个相关。

### 12.1.2 Yule：离散就是离散

George Udny Yule（1871–1951）是 Pearson 的同时代英国人。1900–1912 年间，他走另一条路：

- 许多分类变量**本质上就是离散的**；
- 不必假设背后有连续统；
- 直接用格计数定义度量，例如**优势比**。

Yule 对 Pearson 的「假设正态」度量有一段著名的批评：

> 「正态系数在这类情形下所能给我们的，充其量只是虚构变量之间的一个假想相关。在科学工作中引入不必要且无法检验的假说，在我看来并不可取。」

用今天的话说：**如果数据只有 0/1，为什么非要假设一个看不见的正态变量？** 优势比只用格计数，不需要分布假设，这就是它的吸引力。

Yule 还指出：列联表中的**边际关联**与**条件关联**可能不一致。这个问题后来由 E.H. Simpson 在 1951 年系统研究，今天称为 **Simpson 悖论**。

### 12.1.3 1913：150 页的论战

Pearson 对批评并不客气。他声称 Yule 的度量「不稳定」：把 $r\times c$ 表以不同方式合并成 $2\times2$ 表，可能得到很不同的值。

1913 年，Pearson 与 D. Heron 在 *Biometrika*（Pearson 参与创办并主编）上发表了超过 150 页的反击。原文措辞极其激烈，甚至说若接受 Yule 的观点，「现代统计理论的发展将遭受无可弥补的损害」，并断言 Yule 若想保住统计学家的声誉，就必须收回自己的想法。

这段历史提醒我们：**关联度量从来没有唯一的「正确答案」**。选择哪种度量，取决于你接受什么模型、关心什么尺度、是否需要可合并性。今天的优势比、相对风险、卡方、$\phi$、Cramér's $V$、$\kappa$ 等并存，正是这场争论的遗产。

### 12.1.4 后来的综合：Goodman–Kruskal

Half a century later，芝加哥大学的 Leo Goodman 与 William Kruskal 综合了列联表关联度量的发展，并自己作出许多贡献。他们 1979 年的书 *Measures of Association for Cross Classifications* 重印了四篇有影响的论文。

书中还提到更早的源头：比利时社会统计学家 Adolphe Quetelet 在 1849 年使用**相对危险度**；M.H. Doolittle 在 1887 年的一篇文章里，用一段绕口的文字描述 $2\times2$ 表的四格：

> 「已分别给出事物『既此且彼』、『是此而非彼』、『是彼而非此』以及『非此亦非彼』的例数，所要求者，乃是剔除事物之为物所固有的总体数量相对性，并确定事物之『此性』与『彼性』之间存在的特殊数量相对性。」

翻译成现代语言：给定 $a,b,c,d$，要找一个不受总量影响的关联指标。这段话说明，即使对 $2\times2$ 表，早期对「关联」的定量刻画也多么缺乏精确性。

### 交互演示：CDA 时间线

<div class="viz" id="viz-timeline" data-viz>
<div class="viz-head"><p class="viz-title">图 12.1　分类数据分析大事时间线</p><p class="viz-sub">教学构造。横轴为年份；点按主题着色。拖动年份，查看截至该年已发生的事件。事件年份与人名按原书第 12 章叙述，未独立核对外部史料。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="tl-year">截至年份 <output id="tl-year-out">2020</output></label><input type="range" id="tl-year" min="1840" max="2020" step="5" value="2020"></div>
</div><div id="tl-plot"></div>
<div class="viz-readout" id="tl-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>关联度量</span><span class="item"><span class="swatch" style="background:var(--series-2)"></span>推断与检验</span><span class="item"><span class="swatch" style="background:var(--series-3)"></span>模型</span><span class="item"><span class="swatch" style="background:var(--series-4)"></span>计算与高维</span></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-timeline');
    if(!host||!window.CDAChart) return;
    var C=window.CDAChart.Chart;
    var ev=[
      [1849,1,'Quetelet 使用相对危险度'],
      [1887,1,'Doolittle 描述 2×2 表的四格'],
      [1900,2,'Pearson 提出卡方统计量'],
      [1904,1,'Pearson 引入 contingency 一词'],
      [1913,1,'Pearson–Heron 150 页论战'],
      [1922,2,'Fisher 引入自由度'],
      [1926,2,'Fisher 用 11,688 张表验证 df'],
      [1934,2,'Fisher 精确检验；1935 年品茶实验；Bliss 推广 probit'],
      [1936,3,'Fisher 判别分析与 Mendel 数据批评'],
      [1944,3,'Berkson 引入 logit 一词'],
      [1951,1,'Simpson 悖论'],
      [1969,3,'Koch–Grizzle–Starmer 的 WLS'],
      [1972,3,'Nelder–Wedderburn 提出 GLM'],
      [1975,3,'Bishop–Fienberg–Holland 的离散多元分析'],
      [1979,1,'Goodman–Kruskal 关联度量专著'],
      [1980,3,'McCullagh 累积 logit；Darroch 等图模型'],
      [1986,3,'Liang–Zeger 提出 GEE'],
      [2000,3,'McFadden 获诺贝尔经济学奖'],
      [2010,4,'高维数据与算法方法兴起']
    ];
    var theme=['var(--series-1)','var(--series-2)','var(--series-3)','var(--series-4)'];
    function draw(){
      var yr=+document.getElementById('tl-year').value;
      document.getElementById('tl-year-out').textContent=yr;
      var c=new C(document.getElementById('tl-plot'),{
        height:300,xDomain:[1840,2025],yDomain:[0.5,4.5],
        xLabel:'年份',yLabel:null,
        xTickValues:[1850,1900,1950,2000],
        yTickValues:[1,2,3,4],
        yFormat:function(v){return ['关联','推断','模型','计算'][Math.round(v)-1]||''},
        margin:{top:16,right:20,bottom:44,left:64}
      });
      c.setScales([1840,2025],[0.5,4.5]).axes();
      // 年份参考线
      c.vline(1900,{color:'var(--line-strong)',dash:'3 5'});
      c.vline(1950,{color:'var(--line-strong)',dash:'3 5'});
      c.vline(2000,{color:'var(--line-strong)',dash:'3 5'});
      var labelYears={1849:1,1900:1,1913:1,1926:1,1944:1,1951:1,1969:1,1980:1,2000:1,2010:1};
      ev.forEach(function(e,i){
        var past=e[0]<=yr;
        var y=e[1];
        c.dots([[e[0],y]],{color:past?theme[e[1]-1]:'var(--line-strong)',r:past?5:3.2});
        if(past && labelYears[e[0]]) c.label(e[0],y+0.18,String(e[0]),{color:'var(--ink-3)',anchor:'middle',dy:-2});
      });
      c.vline(yr,{color:'var(--series-4)',dash:'4 3'});
      var reached=ev.filter(function(e){return e[0]<=yr;});
      var latest=reached.length?reached[reached.length-1]:null;
      document.getElementById('tl-read').innerHTML=
        '<p>截至 '+yr+' 年，已有 '+reached.length+' / '+ev.length+' 个节点。'+
        (latest?'最近：<strong>'+latest[0]+'</strong>，'+latest[2]+'。':'还没有节点。')+'</p>'+
        '<p>主题分布：关联 '+reached.filter(function(e){return e[1]===1;}).length+'，推断 '+
        reached.filter(function(e){return e[1]===2;}).length+'，模型 '+
        reached.filter(function(e){return e[1]===3;}).length+'，计算 '+
        reached.filter(function(e){return e[1]===4;}).length+'。</p>';
    }
    host.__redraw=draw;
    document.getElementById('tl-year').addEventListener('input',draw);
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>

---

## 12.2 Fisher 的贡献

### 12.2.1 自由度之争

1922 年，Ronald A. Fisher（1890–1962）用几何表示引入**自由度**，用来刻画卡方分布族。他主张：$r\times c$ 表独立性检验的卡方统计量服从

$$
df=(r-1)(c-1). \tag{12.2}
$$

而 Pearson 在 1900 年主张：任何应用里，自由度都等于**格子数减 1**；对双向表就是 $rc-1$。

**Fisher 的论证**：拟合独立性模型时，行概率与列概率是用样本比例估计的。这些估计给拟合值带来

$$
(r-1)+(c-1)
$$

个额外约束；因此自由度要减去它们：

$$
rc-1-\big[(r-1)+(c-1)\big]=(r-1)(c-1).
$$

**Pearson 的反应**：他完全不能接受，称 Fisher 的观点「完全错误」，并把自己比作堂吉诃德，说 Fisher「要么毁灭自己，要么毁掉整个可能误差理论」。Fisher 的反驳文章没能被皇家统计学会发表，他最终退出了该学会。

**历史裁决**：统计学家很快站在 Fisher 一边。1926 年，Fisher 用 E.S. Pearson（Karl Pearson 之子）随机生成的 **11,688 张 $2\times2$ 表**做经验验证：样本平均 $X^2=1.00001$，接近 $df=1$ 时的 $E(X^2)=1$，而 Pearson 的 $rc-1=3$ 显然不符。

**本机教学复算**：用 R 的 `r2dtable` 在固定边际下各生成 11,688 张 $2\times2$ 表。边际为 5、10、20、50、100 时，平均 $X^2$ 分别为 1.125、1.050、1.036、1.007、1.031。它们都在 $df=1$ 的 1 附近，与 Pearson 的 3 相差甚远；边际 100 的均值没有比边际 50 更接近 1，是离散性与模拟噪声所致，不是理论问题。**注意**：这是教学模拟，不是复现 Fisher 的原始随机表；原书给的 1.00001 依赖他当年的表生成方式与种子，无法逐位复现。

### 12.2.2 精确检验与品茶实验

1934 年，Fisher 的 *Statistical Methods for Research Workers* 第五版引入 $2\times2$ 表的 **Fisher 精确检验**：在固定边际下，用超几何分布计算「观察到的表或更极端表」的概率，不依赖大样本卡方近似。

1935 年，他在 *The Design of Experiments* 中描述**品茶实验**（第 2 讲 §2.6.2）：一位女士声称能分辨「先倒茶」与「先倒奶」。Fisher 用 $2\times2$ 表和精确检验设计了实验；这个例子后来成为「实验设计 + 精确推断」的经典。

Fisher 与 CDA 相关的工作还包括：

- 提出**线性判别分析**（第 11 讲）；
- 说明如何给列联表的行、列赋分，使相关最大（对应分析的前身）；
- 用 Pearson 拟合优度检验检查 Mendel 的遗传数据，发现 $P=0.99996$——拟合「好得过分」，并评论 Mendel 可能被助手欺骗。这段公案至今仍有争议；本讲只转述原书叙述，不裁决历史真相。

### 交互演示：自由度到底该减多少

<div class="viz" id="viz-df" data-viz>
<div class="viz-head"><p class="viz-title">图 12.2　Pearson 与 Fisher 的自由度公式</p><p class="viz-sub">教学构造。拖动行数 $r$ 与列数 $c$，比较 Pearson 的 $rc-1$ 与 Fisher 的 $(r-1)(c-1)$。差额正好是行、列边际估计带来的约束数。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="df-r">行数 r <output id="df-r-out">2</output></label><input type="range" id="df-r" min="2" max="6" step="1" value="2"></div>
<div class="ctl"><label for="df-c">列数 c <output id="df-c-out">2</output></label><input type="range" id="df-c" min="2" max="6" step="1" value="2"></div>
</div><div id="df-plot"></div>
<div class="viz-readout" id="df-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>Pearson rc−1</span><span class="item"><span class="swatch" style="background:var(--series-2)"></span>Fisher (r−1)(c−1)</span></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-df');
    if(!host||!window.CDAChart) return;
    var C=window.CDAChart.Chart;
    function draw(){
      var r=+document.getElementById('df-r').value, c=+document.getElementById('df-c').value;
      document.getElementById('df-r-out').textContent=r;
      document.getElementById('df-c-out').textContent=c;
      var p=r*c-1, f=(r-1)*(c-1), top=Math.max(p,f,3)+2;
      var ch=new C(document.getElementById('df-plot'),{
        height:320,xDomain:[0.4,2.6],yDomain:[0,top],
        xLabel:null,yLabel:'自由度',
        xTickValues:[1,2],xFormat:function(v){return v===1?'Pearson':'Fisher'},
        yTickValues:[0,Math.round(top/2),top]
      });
      ch.setScales([0.4,2.6],[0,top]).axes();
      ch.rect(0.75,0,0.5,p,{color:'var(--series-1)',opacity:0.85});
      ch.rect(1.75,0,0.5,f,{color:'var(--series-2)',opacity:0.85});
      ch.label(1,p+0.4,String(p),{color:'var(--series-1)',anchor:'middle'});
      ch.label(2,f+0.4,String(f),{color:'var(--series-2)',anchor:'middle'});
      document.getElementById('df-read').innerHTML=
        '<p>$r='+r+'$，$c='+c+'$：Pearson $rc-1='+p+'$；Fisher $(r-1)(c-1)='+f+'$。</p>'+
        '<p>差额 $='+(p-f)+'=(r-1)+(c-1)='+(r-1)+'+'+(c-1)+'$，正是行、列边际估计所占掉的约束。</p>'+
        '<p>Fisher 的公式在大样本下正确；Pearson 的 $rc-1$ 只在行、列概率已知（不是估计）时才成立。</p>';
    }
    host.__redraw=draw;
    document.getElementById('df-r').addEventListener('input',draw);
    document.getElementById('df-c').addEventListener('input',draw);
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>

### 12.2.3 Simpson 悖论：Yule 的洞见

Yule 在 1900–1912 年就指出边际与条件关联可能不一致；1951 年 Simpson 正式研究了这一现象。今天它被称为 **Simpson 悖论**：在每一层内，A 都比 B 好；把层合并后，B 反而比 A 好。

经典例子是肾结石治疗（Charig et al., 1986；本讲教学引用）：

| 结石大小 | 治疗 A | 治疗 B | A 成功率 | B 成功率 | A vs B 的 OR |
|---|---|---|---|---|---|
| 小结石 | 81/87 | 234/270 | 0.931 | 0.867 | 2.08 |
| 大结石 | 192/263 | 55/80 | 0.730 | 0.688 | 1.23 |
| 合并 | 273/350 | 289/350 | 0.780 | 0.826 | 0.75 |

**分层看**：小结石 OR=2.08，大结石 OR=1.23，A 都更好。
**合并看**：OR=0.75，B 更好。

**为什么反转**：A 被更多地用于**大结石**（263/350），而大结石的基线成功率低；B 被更多地用于**小结石**（270/350），而小结石成功率高。分层变量「结石大小」与治疗选择、结局都相关，合并时它成了混杂因素。

**与本章历史的关系**：Yule 用这个现象反驳「用一个数概括关联」的做法；今天我们知道，**报告边际 OR 还是条件 OR，必须说明分层变量**。这也是第 2 讲、第 7 讲反复强调「边际 vs 条件」的历史根源。

<div class="viz" id="viz-simpson" data-viz>
<div class="viz-head"><p class="viz-title">图 12.3　Simpson 悖论：分层与合并的 OR 反转</p><p class="viz-sub">教学构造，数据为经典肾结石例子（Charig et al. 1986）。柱高为成功率；选择查看某一层或合并的 OR。两层内 A 都更好，合并后 B 更好。</p></div>
<div class="viz-body"><div class="viz-controls">
<div class="ctl"><label for="sp-view">查看</label><select id="sp-view"><option value="all" selected>三层都显示</option><option value="small">仅小结石</option><option value="large">仅大结石</option><option value="comb">仅合并</option></select></div>
</div><div id="sp-plot"></div>
<div class="viz-readout" id="sp-read" aria-live="polite"></div>
<div class="viz-legend"><span class="item"><span class="swatch" style="background:var(--series-1)"></span>治疗 A</span><span class="item"><span class="swatch" style="background:var(--series-2)"></span>治疗 B</span></div></div></div>
<script>
(function(){
  function init(){
    var host=document.getElementById('viz-simpson');
    if(!host||!window.CDAChart) return;
    var C=window.CDAChart.Chart;
    var lab=['小结石','大结石','合并'];
    var pa=[81/87,192/263,273/350], pb=[234/270,55/80,289/350];
    var oa=[2.077,1.229,0.748];
    function draw(){
      var v=document.getElementById('sp-view').value;
      var keep=v==='all'?[0,1,2]:v==='small'?[0]:v==='large'?[1]:[2];
      var ch=new C(document.getElementById('sp-plot'),{
        height:340,xDomain:[-0.6,2.6],yDomain:[0,1.08],
        xLabel:null,yLabel:'成功率',
        xTickValues:[0,1,2],xFormat:function(x){return lab[Math.round(x)]||''},
        yTickValues:[0,0.25,0.5,0.75,1],
        yFormat:function(y){return y.toFixed(2)}
      });
      ch.setScales([-0.6,2.6],[0,1.08]).axes();
      keep.forEach(function(i){
        var colA=pa[i], colB=pb[i];
        ch.rect(i-0.32,0,0.28,colA,{color:'var(--series-1)',opacity:0.9});
        ch.rect(i+0.04,0,0.28,colB,{color:'var(--series-2)',opacity:0.9});
        ch.label(i-0.18,colA+0.03,colA.toFixed(3),{color:'var(--series-1)',anchor:'middle'});
        ch.label(i+0.18,colB+0.03,colB.toFixed(3),{color:'var(--series-2)',anchor:'middle'});
      });
      var txt=keep.map(function(i){
        return '<p>'+lab[i]+'：A '+ (pa[i]).toFixed(3)+'，B '+(pb[i]).toFixed(3)+
          '，OR $='+oa[i].toFixed(2)+'$'+(oa[i]>1?'（A 更好）':'（B 更好）')+'。</p>';
      }).join('');
      document.getElementById('sp-read').innerHTML=txt+
        '<p>小结石与大结石的 OR 都大于 1；合并 OR 小于 1。原因是治疗分配与结石大小相关：A 更多用于大结石，B 更多用于小结石。</p>';
    }
    host.__redraw=draw;
    document.getElementById('sp-view').addEventListener('change',draw);
    draw();
  }
  (window.__viz=window.__viz||[]).push(init);
})();
</script>

---

## 12.3 logistic 回归的谱系

原书把 logistic 回归的历史压缩成几段，但线索很清楚：**先有 probit，再有 logit；先有单变量，再有广义线性模型；先有独立数据，再有聚类数据。**

### 12.3.1 从 probit 到 logit

- **1935**：Chester Bliss 把 **probit** 模型推广到毒理学中的二元反应；
- Fisher 展示了如何用**迭代重加权最小二乘**（iteratively reweighted least squares）求其 ML 估计；这套算法今天叫 **Fisher scoring**；
- **1944**：医生兼统计学家 Joseph Berkson 引入 **logit** 一词，表示 $\log[\pi/(1-\pi)]$，并说明 logistic 回归与 probit 的拟合很接近。

所以 logistic 回归并不是「突然发明」的；它是在 probit 的实用传统中，换了一个计算更方便、解释更直接的链接函数。

### 12.3.2 Rasch 与多分类

1970 年代初，丹麦统计学家兼数学家 Georg Rasch 的工作引发了**项目反应模型**（item response models）的大量文献。最重要的是含受试者参数与项目参数的 logit 模型，即今天的 **Rasch 模型**（第 10 讲 §10.2.4）。它对北欧心理测量学界影响极大，并推动了美国教育测量领域的推广。

多分类 logistic 的扩展：

- 名义反应：早期主要在计量经济学；**Daniel McFadden** 因 1970–80 年代的离散选择模型（第 6 讲 §6.1.6）获 2000 年诺贝尔经济学奖；
- 累积 logit：1960–70 年代已有零散工作，但直到 **Peter McCullagh 1980** 年的文章给出一般累积概率模型的 Fisher scoring 算法、并允许多种链接函数，才真正流行。

### 12.3.3 病例对照、条件 ML 与精确推断

1970 年代，logistic 回归被大量用于**病例对照研究**。这类研究有很多「滋扰参数」（nuisance parameters），普通 ML 在大样本下也不稳定。华盛顿大学的 **Norman Breslow** 与 **Ross Prentice** 推动了**条件 ML** 方法。

后来，**Cyrus Mehta** 与 **Nitin Patel** 把条件方法用于小样本精确推断，创立 CyTel Software，开发 StatXact 与 LogXact。这条线对应第 8 讲的条件 logistic 与第 5 讲的精确检验。

### 12.3.4 GLM：一次大统一

1972 年，英国统计学家 **John Nelder** 与 **R.W.M. Wedderburn** 提出**广义线性模型**（GLM）。它把：

- 二项反应的 logistic 与 probit 回归；
- 泊松/负二项反应的对数线性模型；
- 正态反应的回归与方差分析；

统一成「分布 + 链接函数 + 线性预测量」的框架。这是本书第 3 讲的核心，也是后面所有章节的语法基础。

### 12.3.5 聚类数据：GEE 与 GLMM

近几十年，研究重点转向**聚类数据的相关反应**：

- **1986**：约翰霍普金斯大学的 **Kung-Yee Liang** 与 **Scott Zeger** 提出**广义估计方程**（GEE），用于纵向数据的边际建模（第 9 讲）；
- 另一条线是**广义线性混合模型**（GLMM）与多水平模型（第 10 讲）。

两条线的区别，正是第 9、10 讲反复强调的：**GEE 估计总体平均效应，GLMM 估计条件（个体特定）效应。**

---

## 12.4 多维列联表与对数线性模型

### 12.4.1 Goodman 学派

1950–1975 年间，对数线性模型与关联/交互结构的方法快速发展。芝加哥大学的 **Leo Goodman** 是最高产的贡献者之一。他与博士生 **Shelby Haberman**、**Clifford Clogg** 发表了一系列开创性论文：

- 对数线性模型与相关 logit 模型；
- 方阵列联表的专门模型（如准独立性）；
- 有序数据的模型；
- 潜在类别模型（第 10 讲）。

### 12.4.2 Harvard 与 Cochran

与此同时，哈佛大学有相关研究：**Frederick Mosteller** 的学生（如 **Stephen Fienberg**）与 **William Cochran** 研究 loglinear–logit 模型的 ML 方法。

Cochran 在 1950 年代初处理过多种 CDA 问题：

- 引入 **Cochran's Q**，把 McNemar 检验推广到多个配对样本（第 8 讲）；
- 卡方统计量的分割；
- $2\times2\times K$ 表的条件独立性检验。

很多后续研究受 **National Halothane Study** 启发：该研究分析氟烷是否比其他麻醉剂更容易导致肝损伤死亡。**Yvonne Bishop、Stephen Fienberg、Paul Holland** 1975 年的 *Discrete Multivariate Analysis* 是把对数线性模型引入统计学主流界的里程碑。

### 12.4.3 Koch 与 WLS

北卡罗来纳大学的 **Gary Koch** 及同事在生物医学领域影响很大。他们发展了分类数据模型的**加权最小二乘**（WLS）方法。1969 年 Koch 与 **J. Grizzle**、**F. Starmer** 的文章使这一进路流行；后续工作把 WLS 用于 ML 难以实现的重复分类测量。

### 12.4.4 图模型

某些具有条件独立结构的对数线性模型，就是列联表的**图模型**（第 7 讲 §7.4.1 的条件独立图）。**John Darroch、Steffen Lauritzen、Terry Speed** 1980 年的文章是这一领域大量工作的开端。

---

## 12.5 结语：历史如何帮助今天的分析

原书最后说：CDA 仍在发展。过去三十年活跃的方向包括：

- 聚类数据的建模（GLMM、边际模型、多水平模型）；
- 贝叶斯方法（因为后验数值计算的发展而复兴）；
- 面向海量变量数据集的算法方法（第 11 讲的分类树、lasso、FDR 等）。

把本章的历史与前面各讲对照，可以看到几条反复出现的主线：

1. **离散 vs 连续**：Yule 坚持离散格计数，Pearson 假设潜在连续分布。今天的优势比与潜变量模型并存，选择取决于问题。
2. **边际 vs 条件**：Simpson 悖论、GEE vs GLMM、条件 logistic vs 边际 logit，都是同一主题的不同表现。
3. **精确 vs 渐近**：Fisher 精确检验 vs 卡方；小样本精确推断 vs 大样本 ML。
4. **模型 vs 算法**：GLM 用模型概括；树、lasso、聚类用算法搜索。第 11 章是这条线的现代延续。
5. **统一 vs 专门**：GLM 统一了一大片；但聚类数据、高维数据又逼出 GEE、GLMM、正则化等新工具。

**历史不是花边**：它解释了为什么软件默认值是这样、为什么同一个「OR」在不同模型里有不同含义、为什么「控制了什么变量」必须写清楚。

---

## 案例：一条数据线，从 1900 到 2020

用本书反复出现的鲎数据（173 只雌蟹，是否有卫星）做一条「历史线」：

| 年代 | 方法 | 在本课的位置 | 对这份数据的问法 |
|---|---|---|---|
| 1900 | 卡方独立性检验 | 第 2 讲 | 颜色与是否有卫星独立吗？ |
| 1900–1912 | 优势比 | 第 2 讲 | 深色 vs 浅色的 OR 是多少？ |
| 1936 | 判别分析 | 第 11 讲 | 用壳宽与颜色画一条线性边界 |
| 1944/1972 | logistic / GLM | 第 3–4 讲 | 壳宽每增加 1 cm，logit 增加多少？ |
| 1980 | 累积 logit | 第 6 讲 | 若颜色视为有序，如何建模？ |
| 1986 | GEE | 第 9 讲 | 若同一只蟹有多次观测，边际效应如何估？ |
| 1990s | GLMM | 第 10 讲 | 若个体有随机截距，条件效应多大？ |
| 2010s | 树/lasso | 第 11 讲 | 若有很多预测变量，哪些真正重要？ |

**同一个问题，不同年代的工具给出不同的「答案尺度」**：卡方给独立性检验，OR 给关联强度，logistic 给条件 logit 系数，GEE 给边际效应，GLMM 给条件效应，树给矩形规则。历史上这些工具是相继出现的；今天它们同时摆在分析者面前，**选择本身就是建模决策**。

---

## 原书问题记录

1. **译稿页眉页码**。译稿写「原书第 340–345 页」，这是 PDF 物理页；纸书印刷页为 325–330，偏移 15。本讲引用印刷页。
2. **「Fisher 在 1922 年引入自由度」的表述**。原书说 Fisher 用几何表示引入自由度；更准确的历史是 Fisher 在 1922 年 *On the interpretation of χ² from contingency tables, and the calculation of P* 中系统论证了 $(r-1)(c-1)$。本讲按原书，不展开文献细节。
3. **11,688 张表的来源**。原书说这些表由 E.S. Pearson 随机生成，Fisher 1926 年用它们验证。本机的 `r2dtable` 模拟（边际 5–100，各 11,688 张）得到均值 1.007–1.125，均接近 $df=1$ 的 1，不是 1.00001；这是模拟设置（固定边际、表的大小、随机种子）不同，不是原书错误。书中数字无法逐位复现。
4. **Mendel 公案**。原书转述 Fisher 的怀疑（助手造假），但这是历史争议，不是统计定论。本讲只转述，不裁决。
5. **「Pearson 的 $rc-1$」**。原书说 Pearson 主张任何应用自由度都是格子数减 1；这在行、列概率已知时是对的，在估计时不对。书中没有展开这个条件，本讲补了一句。
6. **Simpson 悖论的例子**。原书没有给具体数值；本讲用 Charig et al. (1986) 的肾结石数据做教学演示，并明确标注来源。该数据不是原书数据。
7. **时间线的年份**。原书叙述较略，部分年份（如 Quetelet 1849、Doolittle 1887）来自原书；本讲未独立核对外部史料，时间线只用于建立顺序感。
8. **「GLM 统一了 ANOVA」**。严格说，GLM 统一了正态线性模型的**均值结构**；方差分析中的某些多元检验（如 Hotelling）不在 GLM 框架内。原书用「unifies」是宏观说法，本讲保留但提醒读者。
9. **「McFadden 2000 年诺贝尔奖」**。准确名称是「瑞典中央银行纪念阿尔弗雷德·诺贝尔经济学奖」，不是诺贝尔奖原始五类之一。原书说 Prize in Economic Sciences in Memory of Alfred Nobel；中译「诺贝尔经济学奖」是通行简称。
10. **历史章没有数据**。本讲所有图与模拟均为教学构造；凡引用原书数字（11,688、1.00001、P=0.99996）都注明是原书叙述，未冒充本机复现。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 12.1　自由度</div>
<p>对 $3\times4$ 表，Pearson 会主张多少自由度？Fisher 会主张多少？差额是多少？差额对应哪些约束？</p>
<details><summary>展开答案</summary>
<div><p>Pearson：$rc-1=12-1=11$。Fisher：$(r-1)(c-1)=2\times3=6$。差额 $5=(r-1)+(c-1)=2+3$，对应估计行概率（2 个独立比例）与列概率（3 个独立比例）所占的约束。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.2　为什么 Fisher 对</div>
<p>用一句话解释：为什么用样本行、列比例估计期望格计数，会减少卡方分布的自由度？</p>
<details><summary>展开答案</summary>
<div><p>因为拟合值不再自由：给定行合计、列合计与总数后，只有 $(r-1)(c-1)$ 个格计数可以自由变动，其余由边际决定。卡方统计量的大小由这些自由变动决定，所以自由度是 $(r-1)(c-1)$，而不是 $rc-1$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.3　优势比与 Simpson</div>
<p>用 12.2.3 的肾结石表：(a) 手算小结石的 OR；(b) 手算合并的 OR；(c) 解释为什么方向反转。</p>
<details><summary>展开答案</summary>
<div><p>(a) 小结石：A 81/87，B 234/270。OR $=\frac{81/6}{234/36}=\frac{13.5}{6.5}=2.08$。</p>
<p>(b) 合并：A 273/350，B 289/350。OR $=\frac{273/77}{289/61}=\frac{3.545}{4.738}=0.748$。</p>
<p>(c) 治疗分配与结石大小相关：A 更多用于大结石（263/350），B 更多用于小结石（270/350）。小结石基线成功率高，B 因此占便宜；分层后（同结石大小比较）A 的 OR 都大于 1。结石大小是混杂因素。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.4　Yule 与 Pearson 的立场</div>
<p>用 3–4 句话概括：Pearson 与 Yule 对「关联度量」的根本分歧是什么？各自会如何回应「OR 不可合并」的批评？</p>
<details><summary>展开答案</summary>
<div><p>Pearson 假设列联表背后有连续双变量分布，关联应逼近潜在相关；Yule 认为分类变量本质离散，应直接用格计数定义度量（如 OR），不引入不可检验的正态假设。对「OR 不可合并」，Pearson 会说这正是离散度量不稳定的证据，应使用基于连续模型的度量；Yule 会说可合并性不是度量优劣的标准，边际与条件本来就是不同的科学问题，强行合并才掩盖结构。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.5　精确检验的适用场景</div>
<p>Fisher 精确检验与 Pearson 卡方检验各适合什么样本量？在 $2\times2$ 表中，什么情况下两者结论可能明显不同？</p>
<details><summary>展开答案</summary>
<div><p>卡方依赖大样本正态近似，适合期望格计数较大（经验规则：均 $\ge5$）的情形；Fisher 精确检验在固定边际下用超几何分布，适合小样本、稀疏表。当期望计数小、表中有 0 或接近 0 的格、或边际极端时，两者 $P$ 值可能明显不同；此外卡方默认的连续性校正也会造成差异。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.6　GLM 的统一</div>
<p>列出 GLM 的三个组成部分，并用它们说明：为什么 logistic 回归、泊松对数线性模型、正态线性回归可以放进同一个框架。</p>
<details><summary>展开答案</summary>
<div><p>三部分：随机成分（$Y$ 的分布）、系统成分（线性预测量 $\eta=X\beta$）、链接函数（$g(\mu)=\eta$）。logistic：二项分布 + logit；泊松对数线性：泊松分布 + log；正态线性回归：正态分布 + identity。三者共享「分布 + 链接 + 线性预测量」的结构，所以 GLM 能统一拟合与推断。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.7　GEE 与 GLMM 的历史位置</div>
<p>1986 年 GEE 与 1990 年代的 GLMM 分别解决什么问题？为什么它们不是「谁替代谁」的关系？</p>
<details><summary>展开答案</summary>
<div><p>GEE 解决聚类/纵向数据的**总体平均**效应估计：只指定边际均值与工作相关，用稳健 sandwich SE，不要求随机效应分布。GLMM 解决**条件/个体特定**效应与组间异质性：显式建模随机效应及其方差。两者回答不同科学问题（总体平均 vs 条件），估计目标不同，不能互相替代；选择取决于推断目标与假设可信度。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.8　时间线排序</div>
<p>把下列事件按时间排序：Fisher 精确检验；Pearson 卡方；Nelder–Wedderburn GLM；Liang–Zeger GEE；Berkson 的 logit；Simpson 悖论；McCullagh 累积 logit；McFadden 获诺贝尔奖。</p>
<details><summary>展开答案</summary>
<div><p>完整顺序：Pearson 卡方（1900）→ Fisher 精确检验（1934）→ Berkson 的 logit（1944）→ Simpson 悖论（1951）→ Nelder–Wedderburn GLM（1972）→ McCullagh 累积 logit（1980）→ Liang–Zeger GEE（1986）→ McFadden 获诺贝尔经济学奖（2000）。记忆线索：先有卡方与精确检验，再有 logit 命名与 Simpson 悖论，最后是 GLM 统一及其后续扩展。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.9　历史与软件默认值</div>
<p>为什么今天的软件在拟合 $2\times2$ 表时会默认报告 Fisher 精确检验，而在 $r\times c$ 表时通常只给卡方？这与本章哪场争论有关？</p>
<details><summary>展开答案</summary>
<div><p>Fisher 精确检验在 $2\times2$ 表中计算简单（超几何分布），且小样本/稀疏表常见；$r\times c$ 的精确检验计算量大、有时不存在唯一解，所以软件多以卡方渐近检验为默认，精确检验作为可选。这与 Fisher–Pearson 的自由度与精确/渐近之争有关：Fisher 的精确路线在小表中胜出，但大表仍以渐近方法为主。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.10　用历史解释「边际 vs 条件」</div>
<p>用 Simpson 悖论、GEE vs GLMM、条件 logistic vs 边际 logit 三个例子，写一段 5–6 句话的说明：为什么「控制了什么」必须写清楚。</p>
<details><summary>展开答案</summary>
<div><p>要点：同一个数据在不同分层/模型下可以给出方向相反的关联；Simpson 悖论说明合并会引入混杂；GEE 估总体平均效应，GLMM 估同一 cluster 内的条件效应，两者数值不同且都「对」；条件 logistic 消掉个体效应，边际 logit 保留总体平均，估计目标不同。因此报告 OR 或回归系数时，必须说明是边际还是条件、控制了哪些变量、在什么分层下比较，否则读者无法判断数字的含义。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 列联表 | contingency table | 二维交叉分类计数表 |
| 列联 | contingency | Pearson 1904 年引入的关联度量概念 |
| 卡方统计量 | chi-squared statistic | $\sum(O-E)^2/E$ |
| 自由度 | degrees of freedom | 卡方分布族参数；$r\times c$ 表为 $(r-1)(c-1)$ |
| 优势比 | odds ratio | $2\times2$ 表的关联度量 |
| 相对危险度 | relative risk | 风险比；Quetelet 1849 年使用 |
| Simpson 悖论 | Simpson's paradox | 分层与合并关联方向相反 |
| 精确检验 | exact test | 固定边际下的超几何/组合计算 |
| 品茶实验 | tea-tasting experiment | Fisher 1935 年的实验设计经典 |
| 判别分析 | discriminant analysis | Fisher 1936 年提出 |
| probit 模型 | probit model | 正态潜变量链接 |
| logit | logit | $\log[\pi/(1-\pi)]$；Berkson 1944 年命名 |
| 项目反应模型 | item response model | Rasch 模型等 |
| 离散选择模型 | discrete-choice model | McFadden 的经济学工作 |
| 广义线性模型 | generalized linear model (GLM) | Nelder–Wedderburn 1972 |
| 广义估计方程 | generalized estimating equations (GEE) | Liang–Zeger 1986 |
| 广义线性混合模型 | generalized linear mixed model (GLMM) | 随机效应 + GLM |
| 对数线性模型 | loglinear model | 多维列联表的泊松回归 |
| 加权最小二乘 | weighted least squares (WLS) | Koch 学派的方法 |
| 图模型 | graphical model | 条件独立图 |
| 潜在类别模型 | latent class model | Goodman 学派 |

---

## 易错点

1. **把 Pearson 的 $rc-1$ 当成「错公式」**。在行、列概率**已知**时它是对的；错在把估计概率当成已知。理解条件比记口号重要。
2. **把 Fisher 精确检验当成「所有表都适用」**。$r\times c$ 表的精确检验计算复杂，且「更极端表」的定义不唯一；软件通常用蒙特卡洛或特定排序。
3. **把 Simpson 悖论当成「数据造假」**。它是真实的聚合现象；关键是识别分层变量与因果结构。
4. **用合并 OR 代替分层 OR**。若分层变量是混杂因素，合并 OR 不能回答「同层内 A vs B」的问题。
5. **把「边际」与「条件」当成同义词**。在非线性链接下，两者数值不同（第 9、10 讲）；报告时必须说明。
6. **把历史年份当精确考据**。本讲年份按原书叙述；不同史料可能有一两年的出入，不影响方法理解。
7. **把 Mendel 公案当定论**。Fisher 的怀疑是历史争议；现代研究有不同解释，不能简单说「Mendel 造假」。
8. **以为 GLM 能统一一切**。GLM 统一的是「分布 + 链接 + 线性预测量」的均值模型；随机效应、惩罚、非参数光滑不在其中。
9. **把 GEE 与 GLMM 的系数直接比较**。它们回答不同问题；数值差异不是「谁估错了」。
10. **把「诺贝尔经济学奖」当成原始诺贝尔奖**。正式名称是「瑞典中央银行纪念阿尔弗雷德·诺贝尔经济学奖」。
11. **忽略软件默认的参数化**。SAS、Stata、R、SPSS 对因子的参照类与符号约定不同；同一模型可能给出符号相反、数值不同的系数。
12. **把历史时间线当因果链**。方法是社会、计算、数据需求共同演化的结果，不是单线进步。

---

## 复习清单

- [ ] 能说出 Pearson 1900 年卡方的两个动机。
- [ ] 能复述 Pearson 与 Yule 对关联度量的根本分歧。
- [ ] 能解释 1913 年论战的规模与后果。
- [ ] 能写出 Pearson 与 Fisher 的自由度公式并解释差额。
- [ ] 能复述 11,688 张表的验证逻辑。
- [ ] 能说明 Fisher 精确检验的适用条件。
- [ ] 能讲出品茶实验的设计要点。
- [ ] 能手算肾结石例子的分层与合并 OR。
- [ ] 能解释 Simpson 悖论的混杂机制。
- [ ] 能说出 Bliss、Berkson、Rasch、McFadden、McCullagh 各自的贡献。
- [ ] 能解释 Nelder–Wedderburn GLM 的三成分统一。
- [ ] 能说明 GEE 与 GLMM 的估计目标差异。
- [ ] 能复述 Goodman、Cochran、Bishop–Fienberg–Holland、Koch 的工作。
- [ ] 能说出 Darroch–Lauritzen–Speed 与图模型的关系。
- [ ] 能用自己的话解释「历史如何帮助今天的分析」。
- [ ] 能把本书各章方法放进一条时间线。
- [ ] 能识别「边际 vs 条件」在三个不同场景中的表现。
- [ ] 能说明为什么历史章没有原书数据与图。
- [ ] 能指出本讲哪些数字是原书叙述、哪些是本机教学复算。
- [ ] 能解释为什么软件默认值会因参数化不同而给出不同系数。

> **下一讲**：[软件附录与综合分析](appendix-software.html) —— 历史讲把方法串成线；最后一讲回到工具：R、SAS、Stata、SPSS 如何完成同一件事，以及如何避免「换了软件就换了答案」的参数化陷阱。
