# 第 5 章　消耗函数

<div class="meta">
<p><strong>原书</strong>：第 5 章，印刷页 81–98（PDF 94–111），18 页。</p>
<p><strong>定位</strong>：第 4 章的历史边界都要求「事先定好查看次数与等距时点」。本章去掉这个限制：只规定「到信息分数 $t$ 为止最多花掉多少 I 类错误」，边界随实际查看时点现算。这就是 Lan–DeMets 的消耗函数。</p>
<p><strong>读法</strong>：5.1 是核心，务必弄懂「消耗函数」与「边界」的区别；5.1.1 的三种函数与表 5.3 是本章的数值骨架；5.1.2 的日历分数与 5.1.3 的数据驱动查看是实践中最常用的两节；5.2 讨论上、下边界是否独立；5.4 是证明与 R 程序，第一遍可跳过程序细节。</p>
</div>

本讲区分三类内容：<strong>作者观点</strong>（上、下边界应彼此自主；无效边界应保持咨询性）、<strong>领域共识</strong>（Lan–DeMets 消耗函数、三种常用函数、反射原理）、<strong>教学补充</strong>（本教程的 R 复算、图形与跨章连接）。「上、下边界自主」是作者明确的实践主张，不是所有监管机构的硬性规定。

## 学习目标

读完这一讲，你应该能够：

1. 写出消耗函数的定义：定义在 $[0,1]$ 上、从 0 增到 $\alpha$ 的累积 I 类错误函数 $\alpha^*(t)$。
2. 说明为什么消耗函数不要求预先指定查看次数与时点，而只要求查看时点与 B 值过程独立。
3. 用 (5.2) 或 (5.3) 由消耗函数迭代求出各次查看的边界。
4. 写出类 O'Brien–Fleming 消耗函数 $\alpha_1^*(t)=2\{1-\Phi(z_{\alpha/2}/\sqrt t)\}$，并用结论 5.1 推导它。
5. 写出线性消耗函数与类 Pocock 消耗函数，比较三者早期与终点的花钱速度。
6. 解释为什么 Pocock 边界在 $k\to\infty$ 时没有可用的极限消耗函数，而 O'Brien–Fleming 有。
7. 说明日历分数作为信息分数替代量的理由，并复算生存试验的 $c_1=5.36$、$c_2=3.72$、$c_3=1.96$。
8. 说出数据驱动查看对 I 类错误的影响，以及结论 5.2 为什么让「查看时点非常接近」不再可怕。
9. 解释作者为什么主张上、下边界自主，以及对称双侧边界如何用两个单侧 $\alpha/2$ 边界逼近。
10. 说明附录 R 程序的迭代逻辑，并能复算 $c_4=2.26$。

## 先修检查

- <strong>布朗运动与信息分数</strong>：$B(t)\sim N(\theta t,t)$，独立增量，$Z(t)=B(t)/\sqrt t$。第 2 章。
- <strong>O'Brien–Fleming 边界</strong>：B 尺度常数 $a(k)$，Z 尺度 $a(k)/\sqrt t$；五次查看、$\alpha=.05$ 时 $a(5)=2.040$。第 4 章。
- <strong>条件效能与结论 3.1</strong>：原假设下条件效能超过 $1/2$ 等价于 $B(t)>a$；连续监测的越界概率是终点越界概率的两倍。第 3 章。
- <strong>数值积分</strong>：由独立增量做一维递推，或用 `mvtnorm` 算多元正态。第 4 章附录。
- <strong>R 基础</strong>：`uniroot()`、`pmvnorm()`、函数闭包。5.4 节的程序会用到。

---

## 5.1 上边界：从「固定次数」到「固定预算」

第 4 章的 Pocock 与 O'Brien–Fleming 边界都要求预先指定查看次数 $k$，且默认等距。现实中数据安全监测委员会（DSMB）往往做不到：会议可能因成员日程推迟，也可能因为出现安全性信号而临时加看。Lan 与 DeMets（1983）的办法是只规定「到信息分数 $t$ 为止允许花掉多少 I 类错误」，具体边界等看到实际时点再算。

关键观察来自第 4 章的累积 I 类错误。表 5.1 给出单侧 $\alpha=.025$ 的 O'Brien–Fleming 边界在四次与八次查看下的累积错误率。

| 信息分数 $t$ | .125 | .25 | .375 | .5 | .625 | .75 | .875 | 1 |
|---|---|---|---|---|---|---|---|---|
| 4 次查看 | — | .0000 | — | .0021 | — | .0105 | — | .0250 |
| 8 次查看 | .0000 | .0000 | .0004 | .0018 | .0050 | .0101 | .0168 | .0250 |

在两次查看共有的时点 $t=.25,.5,.75,1$ 上，两行的累积错误率几乎相同。查看次数翻倍只是把函数定义得更密，并没有明显改变已有支撑点上的取值。把查看次数不断翻倍，就得到一条定义在连续时间上的累积错误率曲线——这就是消耗函数。

### 定义

设 $\alpha^*(t)$ 是定义在 $[0,1]$ 上的非降函数，满足

$$\alpha^*(0)=0,\qquad \alpha^*(1)=\alpha.$$

它表示「到信息分数 $t$ 为止，最多允许花掉的累积 I 类错误」。给定实际查看时点 $t_1<\cdots<t_k$，边界 $c_1,\ldots,c_k$ 由

$$\Pr\left(\bigcup_{i=1}^j Z(t_i)>c_i\right)=\alpha^*(t_j),\qquad j=1,\ldots,k\tag{5.2}$$

迭代确定。注意：<strong>消耗函数规定的是累积概率，不是边界本身</strong>；同样的 $\alpha^*$，查看时点不同，边界就不同。

(5.2) 可以直接算，也可以改写成等价的「首次越界」形式。令 $i_f$ 为首个使 $Z(t_i)>c_i$ 的下标，则 $\cup_{i=1}^j\{Z(t_i)>c_i\}$ 可拆成「首次越界早于 $j$」与「恰在 $j$ 首次越界」两部分，于是

$$\Pr\left\{\left(\bigcap_{i=1}^{j-1}Z(t_i)\le c_i\right)\cap Z(t_j)>c_j\right\}
=\alpha^*(t_j)-\alpha^*(t_{j-1}),\qquad j=1,\ldots,k.\tag{5.3}$$

多数软件用 (5.3)：每步只需求「此前都没越界、这次越界」的概率，数值上更稳定。两种写法在数学上完全等价。

### 线性消耗的例子

取单侧 $\alpha=.025$，线性消耗函数

$$\alpha_2^*(t)=\alpha t.$$

假设三次查看在 $t_1=.20,t_2=.50,t_3=1$。

- 第一次：$\alpha_2^*(.20)=.005$，所以 $c_1=\Phi^{-1}(.995)=2.576$。
- 第二次：累积预算 $\alpha_2^*(.50)=.0125$。解
  $$\Pr(Z(.20)>2.576\ \cup\ Z(.50)>c_2)=.0125,$$
  得 $c_2=2.377$。
- 第三次：累积预算 $.025$。解
  $$\Pr(Z(.20)>2.576\ \cup\ Z(.50)>2.377\ \cup\ Z(1)>c_3)=.025,$$
  得 $c_3=2.141$。

这正是表 5.3 的线性列。第三次的 2.141 比不监测时的 1.96 高，因为前两次已经花掉了一部分预算；但比 Pocock 的终点代价低。

<div class="box key">
<div class="box-title">消耗函数与边界的区别</div>
<p>消耗函数是「预算表」，边界是「按实际查看时点算出的门槛」。同一张预算表，若第一次查看在 $t=.2$，$c_1=2.576$；若推迟到 $t=.3$，$c_1$ 会变小，因为到 .3 为止允许花的 α 更多。把消耗函数当成固定的边界曲线，是最常见的误解。</p>
</div>

---

## 5.1.1 三种常用消耗函数

### 类 O'Brien–Fleming 消耗函数

第 4 章的 O'Brien–Fleming 边界在 B 尺度上是常数 $a(k)$，$k\to\infty$ 时 $a(k)\to a$。设标准布朗运动首次碰到水平线 $a$ 的时间为 $\tau_a$，则到 $t$ 为止的穿越概率是

$$\alpha_1^*(t)=\Pr\{B(s)>a\text{ 对某个 }s\le t\}.$$

结论 5.1（反射原理）给出

$$\Pr\left\{\sup_{0\le s\le t}B(s)>a\right\}
=2\Pr\{B(t)>a\}
=2\left\{1-\Phi\left(\frac{a}{\sqrt t}\right)\right\}.$$

要让 $t=1$ 时花掉全部 $\alpha$，取 $a=z_{\alpha/2}$（注意这里是上 $\alpha/2$ 分位数；单侧 $\alpha=.025$ 时 $z_{.0125}=2.241$）。于是

$$\alpha_1^*(t)=2\left\{1-\Phi\left(\frac{z_{\alpha/2}}{\sqrt t}\right)\right\}.\tag{5.4}$$

这就是类 O'Brien–Fleming 消耗函数。它在 $t$ 很小时几乎为 0，临近终点才迅速上升；因此终点边界接近 $z_{\alpha/2}$。三次查看、$\alpha=.025$、$t=.2,.5,1$ 时，边界为 4.877、2.963、1.969（表 5.3）。

<div class="box">
<div class="box-title">教学补充：为什么 $a=z_{\alpha/2}$ 而不是 $z_\alpha$</div>
<p>结论 5.1 是双侧反射：布朗运动在 $[0,t]$ 内碰到 $+a$ 或 $-a$ 的概率是 $2\Pr\{B(t)>a\}$。单侧检验只关心上侧，但为了让 $t=1$ 的总概率等于单侧 $\alpha$，需要 $2\{1-\Phi(a)\}=\alpha$，即 $a=z_{\alpha/2}$。若误用 $z_\alpha$，终点会花掉 $2\alpha$。</p>
</div>

### 线性消耗函数

$$\alpha_2^*(t)=\alpha t.$$

它在 $[0,1]$ 上均匀花钱：$t=.2$ 花掉 20%，$t=.5$ 花掉 50%。它既凹又凸（二阶导数为 0），边界介于类 O'Brien–Fleming 与类 Pocock 之间。表 5.3 中它的终点边界是 2.141。

### 类 Pocock 消耗函数

Pocock 边界不能直接取极限：第 4 章说过，$k\to\infty$ 时 $c_k\to\infty$，累积错误率对任何 $t>0$ 都趋于 $\alpha$。极限函数是 $\alpha I(t>0)$——在第一次查看就把全部预算花光，边界为 $\infty$，无法使用。

Lan 与 DeMets 转而用一条对数曲线模拟「查看次数合理」时的 Pocock 累积错误率。先把 $\ln$ 函数平移、缩放，使其在 $[0,1]$ 上从 0 增到 1：

$$\ln\{1+(e-1)t\},$$

再乘以 $\alpha$，得

$$\alpha_3^*(t)=\alpha\ln\{1+(e-1)t\}.$$

它在 $t=.2$ 时花掉约 .0074，$t=.5$ 时约 .0155，比线性函数更早花钱；因此终点边界更高（表 5.3 为 2.225）。

### 三个函数与两个极端

表 5.2 汇总三个函数。

| 名称 | 消耗函数 | $t=.2$ | $t=.5$ | $t=1$ |
|---|---|---|---|---|
| 类 O'Brien–Fleming | $\alpha_1^*(t)=2\{1-\Phi(z_{\alpha/2}/\sqrt t)\}$ | ≈0 | .0015 | .025 |
| 线性 | $\alpha_2^*(t)=\alpha t$ | .0050 | .0125 | .025 |
| 类 Pocock | $\alpha_3^*(t)=\alpha\ln\{1+(e-1)t\}$ | .0074 | .0155 | .025 |

两个极端是：

- $\alpha^*(t)=\alpha I(t>0)$：第一次查看就花光全部预算；除非那是唯一一次查看，否则边界为 $\infty$。
- $\alpha^*(t)=\alpha I(t=1)$：最后一次查看之前一分不花；所有期中边界为 $\infty$，终点边界与不监测完全相同。

表 5.3 给出 $t_1=.20,t_2=.50,t_3=1$、单侧 $\alpha=.025$ 时三种函数的边界。

| 信息时间 | 类 O'Brien–Fleming | 线性 | 类 Pocock |
|---|---|---|---|
| $t_1=.20$ | 4.877 | 2.576 | 2.438 |
| $t_2=.50$ | 2.963 | 2.377 | 2.333 |
| $t_3=1.00$ | 1.969 | 2.141 | 2.225 |

读法：类 O'Brien–Fleming 早期几乎不花钱，所以第一次边界高达 4.877；终点只比 1.96 高 .009。类 Pocock 早期花得多，第一次边界 2.438，终点却被推到 2.225。线性居中。

<strong>注意</strong>：表 5.3 的 1.969 不是 1.96。虽然类 O'Brien–Fleming 消耗函数在 $t=1$ 只花 $\alpha$，但前两次查看已经花掉了一部分；为了把总概率压回 .025，终点边界必须略高于 1.96。这正是「消耗函数在 $t=1$ 等于 $\alpha$」与「终点边界等于 $z_{\alpha/2}$」的区别。

---

## 5.1.2 用另一个时间尺度消耗

消耗函数按信息分数 $t$ 花钱。生存试验的信息分数取决于「到试验结束会有多少例事件」，而这个数只能估计。如果估计得偏小，就会在试验真正结束前到达 $t=1$，把 $\alpha$ 提前花光。Lan 与 DeMets（1989a）建议改用另一个与数据无关的时间尺度，例如日历分数 $s$。

### 生存试验的例子

一项试验计划招募 2 年、最少随访 4 年，总时长 6 年；预计试验结束时有 100 例死亡。用类 O'Brien–Fleming 消耗函数 $\alpha_1^*$，按日历分数花钱。

- 第 1 年第一次查看：$s=1/6$。允许花 $\alpha_1^*(1/6)$，四位小数约为 0；对应临界值 $c_1=5.36$。此时已发生 25 例死亡，估计信息分数 $t=25/100=.25$；若 $Z(.25)>5.36$ 就停止。
- 第 2 年第二次查看：$s=2/6$，已发生 60 例死亡，$t=.60$。累积预算 $\alpha_1^*(2/6)=.0001$；解
  $$\Pr(Z(.25)>5.36\ \cup\ Z(.60)>c_2)=.0001,$$
  得 $c_2=3.72$。
- 试验终点：$t=1$，累积预算 $.025$；前两次边界极高，解得 $c_3=1.96$。

这里最关键的一点是：<strong>即使最终死亡数估计错了，联合分布也不变</strong>。若最终实际有 150 例死亡，前两次的真实信息分数是 $25/150$ 与 $60/150$；相关系数只依赖比值

$$\left(\frac{25/150}{60/150}\right)^{1/2}=\left(\frac{25}{60}\right)^{1/2},$$

与最初估计的 100 无关。因此，按日历分数花钱、按实际事件数算 $Z$，不需要知道未来会有多少事件。这也是「信息分数可以估计错，但联合分布不受影响」的精确含义。

### 指数族消耗函数

若患者都在试验开始时入组，生存时间服从指数分布，事件率参数为 $\gamma$，则到日历分数 $t$ 为止的事件比例期望为

$$\frac{1-e^{-\gamma t}}{1-e^{-\gamma}}.$$

按这个比例线性花钱，得到 Hwang、Shih 与 DeCani（1990）提出的一族消耗函数：

$$\alpha_4^*(t)=\alpha\left\{\frac{1-e^{-\gamma t}}{1-e^{-\gamma}}\right\}.\tag{5.5}$$

$\gamma$ 可取负值。三个极限很有用：

- $\gamma\to0$：$\alpha_4^*(t)\to\alpha t$（线性）；
- $\gamma\to\infty$：$\alpha_4^*(t)\to\alpha I(t>0)$（第一次查看就花光）；
- $\gamma\to-\infty$：$\alpha_4^*(t)\to\alpha I(t=1)$（最后一次才花）。

因此，调 $\gamma$ 就能在「极早花钱」与「极晚花钱」之间连续移动，覆盖从类 Pocock 到类 O'Brien–Fleming 的整个范围。

---

## 5.1.3 数据驱动的查看

消耗函数的最大优点是灵活：不必预先指定查看次数与时点。但它的理论保证有一个前提——<strong>查看时点与 B 值过程独立</strong>。实践中，这个前提常被打破：如果 $Z$ 接近边界，DSMB 可能提前开会；如果离边界很远，可能推迟开会。伦理与可行性往往压倒统计纯粹性。

好消息是，这种「数据驱动查看」造成的 I 类错误膨胀通常很小。

- Lan 与 DeMets（1989b）让查看时点依赖数据：若 $0.8c(t)<Z(t)<c(t)$（接近但未越过边界），就把未来查看次数加倍。结果效能与 I 类错误率几乎不变。
- Proschan、Follmann 与 Waclawiw（1992）考虑更极端的「意图作弊」：固定首末查看时点，用网格搜索选择第二次查看的时点，使后续拒绝的条件概率最大。即便如此，I 类错误率也只膨胀约 10%。

### 结论 5.2：查看时点非常接近会怎样

有人担心：若下一次查看紧挨着上一次，$\alpha^*(L+\Delta)-\alpha^*(L)$ 极小，边界会不会爆炸？直觉上似乎必须用极大的 $c$ 才能只花极少的额外 $\alpha$。但另一方面，既然到 $L$ 为止没有拒绝，我们知道 $Z(L)\le c_L$；下一次的临界值也许只需比 $c_L$ 略高。

结论 5.2（Proschan, 1999）给出答案：固定此前各次查看时点，若 $\alpha^*$ 在 $L$ 处有有限、非零导数，则

$$c_{L+\Delta}\to c_L\qquad(\Delta\downarrow0).$$

也就是说，边界不会爆炸，而是连续地贴近上一条边界。表 5.4 是一个数值例子：前三次查看在 $t=.20,.40,.60$，第四次分别在 $.61,.601,.6001$。

| 信息时间 | 类 O'Brien–Fleming | 线性 | 类 Pocock |
|---|---|---|---|
| $t_1=.20$ | 4.88 | 2.58 | 2.44 |
| $t_2=.40$ | 3.36 | 2.49 | 2.43 |
| $t_3=.60$ | 2.68 | 2.41 | 2.41 |
| $t_4=.61$ | 2.73 | 2.51 | 2.52 |
| $t_4=.601$ | 2.73 | 2.47 | 2.47 |
| $t_4=.6001$ | 2.71 | 2.44 | 2.44 |

类 O'Brien–Fleming 在 $t_4=.6001$ 处的边界是 2.71，与 $c_3=2.68$ 只差 .03。线性与类 Pocock 也同样贴近。结论 5.2 的证明思路是：若边界跳到更小的值，$\alpha^*$ 就会在该点不连续；若跳到更大的值，则用 $1-\Phi(x)\le\phi(x)/x$ 可推出 $\alpha^*$ 的导数为 0，与假设矛盾。

<div class="box key">
<div class="box-title">实践含义</div>
<p>数据驱动查看不是「免费」的，但代价通常小于统计学家担心的程度。真正需要避免的是「看到结果后再决定是否继续看」的极端做法；只要查看规则事先有大致框架，消耗函数仍然稳健。作者的态度是：承认现实，量化膨胀，而不是假装查看时点与数据独立。</p>
</div>

---

## 5.2 上边界与下边界

多数试验的目标是证明新治疗优于对照。但治疗也可能有害，CAST 就是例子（第 1 章）。有人据此主张必须用固定总体 I 类错误率的双侧检验。作者不同意：对一种真正无效的治疗，「错误地认为有效」与「错误地认为有害」是两类不同的错误，尤其当我们想给两类错误不同的错误率时，把两者分开更自然。

CAST II 的做法是：用 $\alpha=.05$ 的消耗函数构造「危害」下边界，用 $\alpha=.025$ 的消耗函数构造「获益」上边界。总体错误率超过 .05，研究者并不在意，因为这个总体率把苹果（获益）与橘子（危害）混在了一起。

### 上、下边界应当自主

一个自然的问题是：构造获益上边界时，是否应把「可能因无效而停止」考虑进去？作者的答案是<strong>不应当</strong>，并给出三条理由。

1. 若把无效边界纳入上边界的计算，一旦越过无效边界，就必须停止并接受原假设，不能再推翻它；否则错误宣称获益的概率会超过 .025。
2. DSMB 通常把无效边界当作<strong>咨询性</strong>的，而不是像上边界那样必须遵守。把咨询性边界写进上边界的概率计算，会高估实际严格程度。
3. 若试验没有越过无效边界，我们永远不知道「假如越过了，DSMB 会怎么做」。这个反事实事件无法观测，边界穿越概率也就无法唯一计算。

因此，作者强烈主张上、下边界彼此自主：上边界只按获益的 $\alpha$ 计算，下边界只按危害或无效的 $\alpha$ 计算。代价是总体 I 类错误率不再是单一的 .05，但作者认为这个「总体率」本来就没有临床意义。

### 对称双侧边界的近似

当确实需要把两类错误合并——例如两组都是活性治疗，使用对称的上、下边界——可以用两个单侧 $\alpha/2$ 边界非常接近地逼近双侧 $\alpha$ 边界。规范的对称双侧边界 $\pm c_1,\pm c_2,\ldots$ 满足

$$\begin{aligned}
\Pr(|Z(t_1)|>c_1)&=\alpha^*(t_1),\\
\Pr(|Z(t_1)|>c_1\ \cup\ |Z(t_2)|>c_2)&=\alpha^*(t_2),\\
&\vdots
\end{aligned}\tag{5.6}$$

若改用同一个消耗函数、在水平 $\alpha/2$ 上构造单侧上边界 $c_i'$，再令下边界为 $-c_i'$，则除非 $\alpha$ 异常大，$c_i'$ 与 $c_i$ 几乎相同（Proschan, 1999）。实务上可以放心地把双侧问题拆成两个单侧问题。

---

## 5.3 小结

消耗函数规定「到信息分数 $t$ 为止花掉多少累积 I 类错误」，从而把「查看几次、何时查看」从设计阶段解放出来。它特别适合 DSMB：委员会通常想按固定日历间隔开会，但实际日程受成员档期甚至数据本身影响。

选择消耗函数就是选择「错误预算的花法」：

- 早期几乎不花、临近终点才花 → 类 O'Brien–Fleming，早期极严，终点接近 $z_{\alpha/2}$；
- 早期就大量花 → 类 Pocock，早期较易停止，终点代价高；
- 线性或指数族 → 介于两者之间。

数据驱动查看会带来一定膨胀，但通常不大；结论 5.2 进一步保证「查看时点非常接近」不会让边界失控。上、下边界是否自主，是实践主张而非数学定理；本书作者明确主张自主，并给出了三条理由。

---

## 5.4 附录：证明与 R 程序

### 5.4.1 结论 5.1 的证明

先看 $t=1$。连续监测并在 $B(s)>a$ 时立即停止，等价于「终点临界值取 $a$，且一旦原假设下的条件效能超过 $1/2$ 就提前停止」。而原假设下条件效能在时刻 $s$ 超过 $1/2$，当且仅当 $B(s)>a$。由第 3 章的结论 3.1，条件效能曾经超过 $1/2$ 的概率是 $B(1)>a$ 概率的两倍。因此 $t=1$ 时结论成立。

对 $t<1$，令 $B^*(u)=B(tu)/\sqrt t$。标准布朗运动在时间尺度变换后仍是标准布朗运动，于是

$$\begin{aligned}
\Pr\left\{\sup_{0\le s\le t}B(s)>a\right\}
&=\Pr\left\{\sup_{0\le s\le t}\frac{B(s)}{\sqrt t}>\frac{a}{\sqrt t}\right\}\\
&=\Pr\left\{\sup_{0\le u\le1}B^*(u)>\frac{a}{\sqrt t}\right\}
=2\left\{1-\Phi\left(\frac{a}{\sqrt t}\right)\right\}.
\end{aligned}\tag{5.7}$$

### 5.4.2 结论 5.2 的证明思路

若 $c_{L+\Delta}$ 收敛到 $c<c_L$，则 $\alpha^*(L+\Delta)-\alpha^*(L)$ 趋于一个非零极限，$\alpha^*$ 在 $L$ 处不连续，与可微矛盾。

若 $c_{L+\Delta}\to c>c_L$，考虑「到 $L$ 未拒绝」条件下在 $L+\Delta$ 拒绝的概率。它不超过

$$1-\Phi\left\{\frac{\sqrt{L+\Delta}\,c_{L+\Delta}-\sqrt L\,c_L}{\sqrt{\Delta}}\right\}
\le1-\Phi\left\{\sqrt L\left(\frac{c_{L+\Delta}-c_L}{\sqrt{\Delta}}\right)\right\}.$$

右边随 $\Delta\downarrow0$ 趋于 0（用 $1-\Phi(x)\le\phi(x)/x$），于是 $\alpha^*$ 在 $L$ 处的导数为 0，与「有限、非零」矛盾。两条路都排除，故 $c_{L+\Delta}\to c_L$。

### 5.4.3 迭代计算边界的 R 程序

给定此前边界 $c_1,\ldots,c_{j-1}$ 与时点 $t_1,\ldots,t_{j-1}$，程序用 `uniroot()` 解出 $c_j$，使累积越界概率等于 $\alpha^*(t_j)$。核心逻辑是：

```r
S <- function(t) outer(t, t, function(a, b) sqrt(pmin(a, b) / pmax(a, b)))

bound_j <- function(t, c_prev, target) {
  f <- function(x) {
    mvtnorm::pmvnorm(upper = c(c_prev, x), corr = S(t))[1] - (1 - target)
  }
  uniroot(f, c(1, 12))[["root"]]
}
```

其中 `target = 1 - alpha_star(t_j)` 是「到 $t_j$ 为止不越界」的概率。完整脚本见 `code/chapter-05.R`，它复算了表 5.3、表 5.4 与日历分数例子。

书中的程序示例：前三次边界为 $c_1=3.5,c_2=2.75,c_3=2.50$，时点为 $t=.20,.45,.65$，要在 $t=.80$ 处使累积 $\alpha=.015$，运行得 $c_4=2.26$。若下一次查看在 $t=1$，累积 $\alpha=.025$，则 $c_5=2.08$。

<div class="box">
<div class="box-title">原书这里有一处笔误</div>
<p>5.4.3 节的文字说「希望累积 I 类错误率为 0.05」，但紧接着的代码写的是 <code>cumulal&lt;-.025</code>。本章从头到尾用单侧 $\alpha=.025$，代码是对的；文字中的 0.05 应为 0.025。复算 $c_5=2.08$ 也用 .025。</p>
</div>

---

## 交互图 5.1　消耗函数与它生成的边界

左图是三种消耗函数在单侧 $\alpha=.025$ 下的累积错误率；右图是由同一张预算表、在 $t_1=.20,t_2=.50,t_3=1$ 三次查看时生成的 z 边界。切换按钮可以突出某一种函数，观察「早期花钱速度」与「终点边界高低」的对应关系。

```html
<div class="viz" data-viz id="viz-05-spending">
  <div class="viz-head">
    <p class="viz-title">图 5.1　三种消耗函数与对应的 z 边界</p>
    <p class="viz-sub">单侧 $\alpha=.025$，查看时点 $t_1=.20,t_2=.50,t_3=1$。左图曲线为 $\alpha^*(t)$；右图边界由 (5.3) 用一维递推迭代解出。<strong>教学构造，数值与表 5.3 一致。</strong></p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="flex-direction:row;flex-wrap:wrap">
        <button type="button" class="viz-btn is-active" data-fn="obf">类 O'Brien–Fleming</button>
        <button type="button" class="viz-btn" data-fn="lin">线性</button>
        <button type="button" class="viz-btn" data-fn="poc">类 Pocock</button>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-pair">
      <div>
        <p class="viz-sub" style="margin:0 0 4px">累积消耗 $\alpha^*(t)$</p>
        <div id="v5-spend" class="chart-scroll"></div>
      </div>
      <div>
        <p class="viz-sub" style="margin:0 0 4px">z 边界（$t=.20,.50,1$）</p>
        <div id="v5-bound" class="chart-scroll"></div>
      </div>
    </div>
    <div class="viz-readout prose" id="v5-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>类 O'Brien–Fleming</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>线性</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>类 Pocock</span>
    </div>
  </div>
</div>
<script>
(function () {
  const ALPHA = 0.025;
  const Z2 = 2.241402727604947; // qnorm(1 - .025/2)
  const TS = [0.20, 0.50, 1.00];
  const COLORS = {
    obf: "var(--series-1)",
    lin: "var(--series-2)",
    poc: "var(--series-3)",
  };
  const NAMES = {
    obf: "类 O'Brien–Fleming",
    lin: "线性",
    poc: "类 Pocock",
  };
  const SPEND = {
    obf: (t) => (t <= 0 ? 0 : 2 * (1 - Monitor.pnorm(Z2 / Math.sqrt(t)))),
    lin: (t) => ALPHA * t,
    poc: (t) => ALPHA * Math.log(1 + (Math.E - 1) * t),
  };

  function phi(z) { return Math.exp(-0.5 * z * z) / Math.sqrt(2 * Math.PI); }
  function grid(lo, hi, n) {
    const out = new Array(n), h = (hi - lo) / (n - 1);
    for (let i = 0; i < n; i++) out[i] = lo + i * h;
    return out;
  }
  function simpson(vals, x) {
    const n = vals.length, h = (x[n - 1] - x[0]) / (n - 1);
    let s = vals[0] + vals[n - 1];
    for (let i = 1; i < n - 1; i++) s += (i % 2 ? 4 : 2) * vals[i];
    return s * h / 3;
  }

  // Probability of staying below all B-scale boundaries b_j = c_j sqrt(t_j).
  function noCross(cs, tt) {
    const n = 161, lo = -8;
    let hi = cs[0] * Math.sqrt(tt[0]);
    let x = grid(lo, hi, n);
    let dens = x.map((b) => phi(b / Math.sqrt(tt[0])) / Math.sqrt(tt[0]));
    for (let j = 1; j < tt.length; j++) {
      const dt = tt[j] - tt[j - 1], sq = Math.sqrt(dt);
      hi = cs[j] * Math.sqrt(tt[j]);
      const xn = grid(lo, hi, n), nd = new Array(n);
      for (let q = 0; q < n; q++) {
        const y = xn[q], vals = new Array(n);
        for (let i = 0; i < n; i++) {
          const d = y - x[i];
          vals[i] = dens[i] * phi(d / sq) / sq;
        }
        nd[q] = simpson(vals, x);
      }
      x = xn; dens = nd;
    }
    return simpson(dens, x);
  }

  function solveBounds(spend) {
    const cs = [];
    for (let j = 0; j < TS.length; j++) {
      const target = spend(TS[j]);
      let lo = 0, hi = 12;
      for (let it = 0; it < 55; it++) {
        const mid = (lo + hi) / 2;
        cs[j] = mid;
        const cross = 1 - noCross(cs.slice(0, j + 1), TS.slice(0, j + 1));
        if (cross > target) lo = mid; else hi = mid;
      }
      cs[j] = (lo + hi) / 2;
    }
    return cs;
  }

  const cache = {};
  function bounds(key) {
    if (!cache[key]) cache[key] = solveBounds(SPEND[key]);
    return cache[key];
  }

  let selected = "obf";
  const readout = document.getElementById("v5-readout");

  function draw() {
    const cs = new Monitor.Chart(document.getElementById("v5-spend"), {
      height: 330,
      margin: { top: 16, right: 18, bottom: 46, left: 62 },
      xLabel: "信息分数 t",
      xDomain: [0, 1], yDomain: [0, 0.026], xTicks: 5, yTicks: 5,
      yFormat: (v) => v.toFixed(3),
    });
    cs.setScales([0, 1], [0, 0.026]).axes();
    cs.hline(ALPHA, { color: "var(--line-strong)", dash: "4 4", label: "0.025" });
    for (const key of ["obf", "lin", "poc"]) {
      const pts = [];
      for (let i = 1; i <= 100; i++) {
        const t = i / 100;
        pts.push([t, SPEND[key](t)]);
      }
      cs.line(pts, {
        color: COLORS[key],
        width: key === selected ? 3 : 1.3,
      });
    }

    const cb = new Monitor.Chart(document.getElementById("v5-bound"), {
      height: 330,
      margin: { top: 16, right: 18, bottom: 46, left: 56 },
      xLabel: "信息分数 t",
      xDomain: [0, 1], yDomain: [1.8, 5.2], xTicks: 5, yTicks: 5,
      yFormat: (v) => v.toFixed(1),
    });
    cb.setScales([0, 1], [1.8, 5.2]).axes();
    cb.hline(1.96, { color: "var(--line-strong)", dash: "4 4", label: "1.96" });
    for (const key of ["obf", "lin", "poc"]) {
      const b = bounds(key);
      const pts = TS.map((t, i) => [t, b[i]]);
      cb.line(pts, { color: COLORS[key], width: key === selected ? 3 : 1.2 });
      cb.dots(pts, { color: COLORS[key], r: key === selected ? 4.5 : 2.5 });
    }

    const b = bounds(selected);
    const parts = TS.map((t, i) =>
      "t=" + t.toFixed(2) + "：α*=" + SPEND[selected](t).toFixed(4) +
      "，c=" + b[i].toFixed(3)
    );
    const finals = ["obf", "lin", "poc"].map((key) =>
      NAMES[key] + " " + bounds(key)[2].toFixed(3)
    ).join("；");
    readout.innerHTML =
      '<span class="k">当前函数</span>' + NAMES[selected] + "。" +
      parts.join("；") + "。" +
      '<br><span class="k">终点比较</span>' + finals +
      "。早期花钱越多，终点边界越高；类 O'Brien–Fleming 的终点几乎就是 1.96。";
  }

  const buttons = Array.from(document.querySelectorAll("[data-fn]"));
  for (const btn of buttons) {
    btn.addEventListener("click", function () {
      selected = btn.getAttribute("data-fn");
      for (const b of buttons) b.classList.toggle("is-active", b === btn);
      draw();
    });
  }
  (window.__viz = window.__viz || []).push(draw);
})();
</script>
```

读图要点：

1. 左图三条曲线在 $t=1$ 都到达 .025，但路径完全不同。类 O'Brien–Fleming 在 $t=.2$ 几乎为 0，所以右图第一个边界高达 4.877；类 Pocock 在 $t=.2$ 已花掉 .0074，第一个边界只有 2.438。
2. 右图三条折线在终点处的高低顺序是类 O'Brien–Fleming（1.969）< 线性（2.141）< 类 Pocock（2.225）。早期越慷慨，终点越昂贵。
3. 类 O'Brien–Fleming 的终点 1.969 仍略高于 1.96：前两次查看已经花掉了一点预算，终点必须补回来。

---

## 案例与 R 复算

### 案例 5.1　表 5.3 的三种边界

`code/chapter-05.R` 用 `mvtnorm` 逐次解 (5.2)，单侧 $\alpha=.025$、$t=.20,.50,1$：

| 函数 | $c_1$ | $c_2$ | $c_3$ |
|---|---|---|---|
| 类 O'Brien–Fleming | 4.877 | 2.963 | 1.969 |
| 线性 | 2.576 | 2.377 | 2.141 |
| 类 Pocock | 2.438 | 2.333 | 2.225 |

与表 5.3 逐位一致。

### 案例 5.2　表 5.4 的「查看时点非常接近」

R 复算（前三次 $t=.20,.40,.60$）：

| $t_4$ | 类 O'Brien–Fleming | 线性 | 类 Pocock |
|---|---|---|---|
| .61 | 2.731 | 2.510 | 2.518 |
| .601 | 2.724 | 2.467 | 2.469 |
| .6001 | 2.701 | 2.436 | 2.436 |

与表 5.4 的 2.73/2.73/2.71、2.51/2.47/2.44、2.52/2.47/2.44 一致（第三位小数有舍入差异）。$t_4\to.60$ 时，边界确实连续地回到 $c_3=2.68$（类 OBF）、2.41（线性与类 Pocock）。

### 案例 5.3　日历分数与生存试验

R 复算：

- $\alpha_1^*(1/6)=4.01\times10^{-8}$，$c_1=\Phi^{-1}(1-4.01\times10^{-8})=5.367$（原书 5.36）；
- 在 $t=.60$、累积 $\alpha=.0001$、前次 $c_1=5.36$ 下，$c_2=3.719$（原书 3.72）；
- 在 $t=1$、累积 $\alpha=.025$ 下，$c_3=1.960$。

### 案例 5.4　附录程序示例

给定 $c_1=3.5,c_2=2.75,c_3=2.50$，$t=.20,.45,.65$，在 $t=.80$ 处使累积 $\alpha=.015$：

$$c_4=2.259\approx2.26.$$

若下一次在 $t=1$、累积 $\alpha=.025$，得 $c_5=2.08$。与书中程序输出一致。

### 案例 5.5　表 5.1 的累积错误率

用 O'Brien–Fleming 的 $a(4)=2.0243$、$a(8)=2.0722$ 与 $z$ 边界 $a/\sqrt{t}$ 复算：

- 4 次查看：.0001、 .0021、 .0105、 .0250；
- 8 次查看：.0000、 .0000、 .0004、 .0018、 .0050、 .0101、 .0168、 .0250。

与表 5.1 一致。两行在 $t=.25,.5,.75,1$ 上的接近，正是「消耗函数在查看次数翻倍时保持稳定」的数值证据。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 5.1　线性消耗</div>
<p>单侧 $\alpha=.025$，线性消耗函数，查看时点 $t=.2,.5,1$。求三次的累积预算与 $c_1$。为什么 $c_3=2.141$ 而不是 1.96？</p>
<details><summary>展开答案</summary>
<p>预算为 .005、.0125、.025；$c_1=\Phi^{-1}(.995)=2.576$。终点 2.141 高于 1.96，是因为前两次已经花掉了一部分 $\alpha$；要把总概率压回 .025，终点门槛必须略高。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.2　类 O'Brien–Fleming 消耗函数</div>
<p>单侧 $\alpha=.025$，$\alpha_1^*(t)=2\{1-\Phi(z_{.0125}/\sqrt t)\}$。求 $t=.25$ 处的消耗与边界。与线性消耗相比，哪个更早花钱？</p>
<details><summary>展开答案</summary>
<p>$z_{.0125}=2.241$，$\alpha_1^*(.25)=2\{1-\Phi(2.241/.5)\}=2\{1-\Phi(4.483)\}\approx7.4\times10^{-6}$；$c_1\approx\Phi^{-1}(1-7.4\times10^{-6})\approx4.33$。线性在 $t=.25$ 已花 .00625，远多于类 OBF；类 OBF 早期几乎不花钱。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.3　类 Pocock 消耗函数</div>
<p>单侧 $\alpha=.025$，$\alpha_3^*(t)=.025\ln\{1+(e-1)t\}$。求 $t=.2$ 与 $t=.5$ 的消耗，并与线性比较。</p>
<details><summary>展开答案</summary>
<p>$t=.2$：$\ln(1.3436)=.2955$，消耗 .00739；线性为 .005。$t=.5$：$\ln(1.859)=.620$，消耗 .0155；线性为 .0125。类 Pocock 在早期和中期都比线性花得多。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.4　首次越界等价</div>
<p>证明 (5.2) 与 (5.3) 等价。提示：把并集拆成「首次越界早于 $j$」与「恰在 $j$ 首次越界」。</p>
<details><summary>展开答案</summary>
<p>令 $i_f$ 为首个越界下标。$\cup_{i=1}^j\{Z(t_i)>c_i\}=\{i_f<j\}\cup\{i_f=j\}$，两者互斥。$\{i_f<j\}=\cup_{i=1}^{j-1}\{Z(t_i)>c_i\}$，概率为 $\alpha^*(t_{j-1})$；$\{i_f=j\}=(\cap_{i=1}^{j-1}\{Z(t_i)\le c_i\})\cap\{Z(t_j)>c_j\}$。相减即得 (5.3)。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.5　日历分数</div>
<p>总时长 6 年的试验，第一次查看在 1.5 年，日历分数是多少？若预计 100 例死亡、实际已发生 30 例，估计信息分数是多少？应该用哪个 $\alpha^*$ 值？</p>
<details><summary>展开答案</summary>
<p>日历分数 $s=1.5/6=.25$；估计信息分数 $t=30/100=.30$。按日历分数花钱，用 $\alpha_1^*(.25)$（若用类 OBF），而不是 $\alpha_1^*(.30)$。这正是「按日历分数花钱、按实际信息分数算 Z」的分工。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.6　数据驱动查看</div>
<p>为什么「看到 $Z$ 接近边界就加看」不会像朴素重复检验那样把 $\alpha$ 抬高很多？结论 5.2 在其中起什么作用？</p>
<details><summary>展开答案</summary>
<p>因为消耗函数已经把预算按信息分数分配好；加看只是把同样的预算切得更细，且结论 5.2 保证相邻查看的边界连续，不会因为 $\Delta$ 很小而爆炸。Lan–DeMets 的模拟显示效能与 $\alpha$ 几乎不变；即使按「意图作弊」优化查看时点，膨胀也只有约 10%。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.7　终点的 1.969</div>
<p>表 5.3 中类 O'Brien–Fleming 的终点边界是 1.969，而不是 1.96。解释原因，并说明为什么它仍然接近「不监测」的 1.96。</p>
<details><summary>展开答案</summary>
<p>前两次查看（4.877 与 2.963）虽然很高，但仍有一点点越界概率；这部分概率已经花掉，终点必须把剩余预算补回来，所以 1.969>1.96。因为早期边界极高，花掉的量极小，所以只高出 .009。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.8　两个极端</div>
<p>说明 $\alpha^*(t)=\alpha I(t>0)$ 与 $\alpha^*(t)=\alpha I(t=1)$ 生成的边界。它们分别对应什么样的监测策略？</p>
<details><summary>展开答案</summary>
<p>前者在第一次查看就花光全部 $\alpha$，除非那是唯一一次查看，否则边界为 $\infty$——等于「一看就停」，不可用。后者在最后一次之前一分不花，所有期中边界为 $\infty$，终点边界等于不监测的 $z_{\alpha/2}$——等于「不做期中分析」。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.9　上、下边界自主</div>
<p>CAST II 为什么用 $\alpha=.05$ 的下边界和 $\alpha=.025$ 的上边界，而不担心总体 $\alpha$ 超过 .05？作者为什么反对在构造上边界时纳入无效边界？</p>
<details><summary>展开答案</summary>
<p>作者认为获益与危害是两类不同的错误，把两者混成一个总体率没有临床意义。若在上边界计算中纳入无效边界，一旦越过无效边界就必须停止并接受原假设，不能再推翻；否则错误宣称获益的概率会超过 .025。加之 DSMB 通常把无效边界当咨询性意见，且「假如越过会怎么做」是不可观测的反事实，所以作者主张上、下边界自主。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.10　指数族消耗函数</div>
<p>写出 $\alpha_4^*(t)$，并验证 $\gamma\to0$、$\gamma\to\infty$、$\gamma\to-\infty$ 三个极限。</p>
<details><summary>展开答案</summary>
<p>$\alpha_4^*(t)=\alpha\{1-e^{-\gamma t}\}/\{1-e^{-\gamma}\}$。$\gamma\to0$ 时用 $e^{-x}\approx1-x$，得 $\alpha t$；$\gamma\to\infty$ 时对 $t>0$ 分子分母都趋于 1，得 $\alpha I(t>0)$；$\gamma\to-\infty$ 时比值趋于 $e^{\gamma(t-1)}$，$t<1$ 为 0、$t=1$ 为 1，得 $\alpha I(t=1)$。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.11　概念辨析</div>
<p>判断对错并说明理由：（1）消耗函数就是边界曲线；（2）类 OBF 消耗函数在 $t=1$ 的边界是 1.96；（3）Pocock 边界有可用的极限消耗函数；（4）按日历分数花钱后，最终事件数估计错误会破坏联合分布；（5）数据驱动查看完全不增加 I 类错误。</p>
<details><summary>展开答案</summary>
<div>
<p>（1）错。消耗函数是累积预算；边界要按实际查看时点现算。</p>
<p>（2）错。通常略高于 1.96（表 5.3 为 1.969），因为前期已花掉少量 $\alpha$。</p>
<p>（3）错。$k\to\infty$ 时 Pocock 边界趋于 $\infty$，极限消耗函数是 $\alpha I(t>0)$，不可用。</p>
<p>（4）错。相关系数只依赖信息分数之比，最终事件数在比值中约去；联合分布不受影响。</p>
<p>（5）错。会增加，只是通常很小；极端「意图作弊」也只约 10%。</p>
</div>
</details>
</div>

---

## 英汉术语

| 英文 | 中文 | 一句话 |
|---|---|---|
| spending function | 消耗函数 | 到信息分数 $t$ 为止的累积 I 类错误预算 |
| cumulative type I error rate | 累积 I 类错误率 | 到某次查看为止用掉的 $\alpha$ |
| information fraction | 信息分数 | $t=I(\tau)/I(1)$ |
| calendar fraction | 日历分数 | 按日历时间占总时长的比例 |
| alpha spending | α 消耗 | 按预算分配错误率 |
| O'Brien–Fleming-like spending | 类 OBF 消耗函数 | $2\{1-\Phi(z_{\alpha/2}/\sqrt t)\}$ |
| Pocock-like spending | 类 Pocock 消耗函数 | $\alpha\ln\{1+(e-1)t\}$ |
| linear spending | 线性消耗 | $\alpha t$ |
| first-exit formulation | 首次越界表述 | 每步只算「此前未越界、这次越界」 |
| data-driven looks | 数据驱动查看 | 查看时点依赖数据 |
| reflection principle | 反射原理 | 布朗运动首次碰到水平的概率是终点概率的两倍 |
| autonomous boundaries | 自主边界 | 上、下边界各自独立计算 |
| futility boundary | 无效边界 | 因不太可能显著而停止的下边界 |
| Hwang–Shih–DeCani spending | HSD 消耗函数 | 指数族 $\alpha\{1-e^{-\gamma t}\}/\{1-e^{-\gamma}\}$ |
| boundary | 边界 | 按查看时点算出的拒绝门槛 |

## 易错点

1. **把消耗函数当成边界曲线。** 消耗函数只给累积预算；同样 $\alpha^*$，查看时点不同，边界不同。
2. **忘记 $\alpha^*(0)=0$ 与 $\alpha^*(1)=\alpha$。** 不满足这两条的函数不能直接当消耗函数。
3. **把类 OBF 消耗函数里的 $z_{\alpha/2}$ 写成 $z_\alpha$。** 单侧 $\alpha=.025$ 时用 $z_{.0125}=2.241$，不是 1.96。
4. **认为类 OBF 的终点边界一定等于 1.96。** 前期花掉少量 $\alpha$ 后，终点略高（1.969）。
5. **认为 Pocock 边界可以取 $k\to\infty$ 的极限。** 极限是 $\alpha I(t>0)$，边界为 $\infty$，不可用。
6. **在生存试验中把「预计事件数」当成已知。** 信息分数会估错；按日历分数花钱可以避免提前花光 $\alpha$。
7. **以为最终事件数估错会破坏联合分布。** 相关系数只依赖比值，未来事件数约去。
8. **认为数据驱动查看完全无害。** 膨胀通常小，但不是零；极端作弊约 10%。
9. **把上、下边界强行合成一个总体 $\alpha$。** 作者主张自主；纳入无效边界会使无效边界变成必须遵守的停止规则。

## 原书问题记录

| # | 位置 | 问题 | 处理 |
|---|---|---|---|
| 1 | 5.1 节（印刷页 82） | 译文把 $\alpha_1^*(1)=\alpha$ 排成 $\alpha_*(1)=\alpha$，漏了上标 1，星号位置也不对 | 教程写作 $\alpha_1^*(1)=\alpha$ |
| 2 | 5.1 节（印刷页 82） | 译文「其中 a 使得对某个 $s\le1)=\alpha$ 有 $\Pr(B(s)>a$」语序错乱、括号不配对 | 按英文原意重写为「其中 $a$ 满足 $\Pr(B(s)>a\text{ 对某个 }s\le1)=\alpha$」 |
| 3 | 5.1 节（印刷页 83） | 译文混入「在 $t=1$ is 0.025(1)=0.025 处的累积 I 类错误率」 | 教程按中文重写，删去未译片段 |
| 4 | 5.1.1 节（印刷页 85） | 译文「对 $0\le t\le1:\ln\{1+(e-1)t\}$」把冒号放在公式前，语义不清 | 教程改为「使其在 $[0,1]$ 上从 0 增到 1：$\ln\{1+(e-1)t\}$」 |
| 5 | 5.1.3 节（印刷页 90） | 结论 5.2 中「$the$ 下一次查看」未译 | 教程删去该词 |
| 6 | 5.4.2 节（印刷页 93） | 译文把 $c_{L+\Delta}\to c_L$ 排成 $\alpha^*(L+\Delta)\to c_L$，且句末留下「$\vert\Delta\downarrow0.\vert\vert$」 | 教程统一写 $c_{L+\Delta}\to c_L$，删去多余符号 |
| 7 | 5.4.3 节（印刷页 97） | 正文说「希望累积 I 类错误率为 0.05」，代码却是 `cumulal<-.025`；本章通篇用单侧 .025 | 以代码为准，正文按 .025 处理并注明 |
| 8 | 表 5.3（印刷页 87） | 表头「O-Brien-Fleming-like」拼写不一致 | 教程统一写 O'Brien–Fleming |

## 复习清单

- [ ] 能写出消耗函数的定义与两个端点条件
- [ ] 能说明消耗函数与边界的区别
- [ ] 能写出 (5.2) 与 (5.3)，并说明两者等价
- [ ] 能复算线性消耗的三次边界 2.576/2.377/2.141
- [ ] 能写出类 OBF 消耗函数并用结论 5.1 推导
- [ ] 能说明为什么用 $z_{\alpha/2}$ 而不是 $z_\alpha$
- [ ] 能写出类 Pocock 消耗函数并解释它只是近似
- [ ] 能说出 Pocock 边界 $k\to\infty$ 的退化行为
- [ ] 能画出三种消耗函数的相对位置
- [ ] 能复算表 5.3 的三列边界
- [ ] 能解释表 5.4 中 $t_4=.6001$ 的边界为何接近 $c_3$
- [ ] 能说明日历分数的作用与生存试验例子
- [ ] 能复算 $c_1=5.36$、$c_2=3.72$、$c_3=1.96$
- [ ] 能解释为什么最终事件数估错不影响联合分布
- [ ] 能写出指数族消耗函数并验证三个极限
- [ ] 能说明数据驱动查看的膨胀量级
- [ ] 能陈述结论 5.2 及其证明思路
- [ ] 能解释 CAST II 为什么分开上、下边界
- [ ] 能说出作者反对把无效边界纳入上边界的三条理由
- [ ] 能说明对称双侧边界如何用两个单侧 $\alpha/2$ 边界逼近
- [ ] 能复算附录程序的 $c_4=2.26$

## 下一讲

第 6 章把这些边界用到生存试验：交错入组、事件数驱动的信息分数、线性趋势检验、非线性趋势与早期终止的实际考量。第 5 章解决「预算怎么花」，第 6 章解决「生存数据里预算按什么时间花、检验统计量怎么来」。
