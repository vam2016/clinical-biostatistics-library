# 第 4 章　历史监测边界

<div class="meta">
<p><strong>原书</strong>：第 4 章，印刷页 67–80（PDF 80–93），14 页。</p>
<p><strong>定位</strong>：第 3 章讲「看完数据后还能不能救」，本章讲「事先把线画在哪里」。核心问题：反复查看数据会抬高 I 类错误；如何在控制总 $\alpha$ 的前提下，把有限的错误预算分配到各次查看。</p>
<p><strong>读法</strong>：4.1–4.5 是三种历史边界（Pocock、Haybittle、O'Brien–Fleming）的来龙去脉；4.6 讲监测对效能的影响；4.7 是数值积分附录，第一遍可跳过，但要理解「递推」的思想。</p>
</div>

本讲区分三类内容：<strong>作者观点</strong>（原书对三种边界的取舍与批评）、<strong>领域共识</strong>（Pocock、Haybittle、O'Brien–Fleming 的定义与数值）、<strong>教学补充</strong>（本教程的 R 复算、图形与跨章连接）。本章的历史边界都是领域共识；「O'Brien–Fleming 常被当作默认选择」是本教程的教学建议，不是原书的原话。

## 学习目标

读完这一讲，你应该能够：

1. 说明为什么每次都用 $\pm1.96$ 会把 I 类错误抬高，并复述 $k$ 次等距查看的错误率。
2. 写出最坏情形上界 $1-(1-\alpha)^k$，并解释为什么最坏情形由「很晚才开始、间隔极大」的查看时点逼近。
3. 写出 Pocock 程序的定义，说明它为什么在终点处代价高。
4. 写出 Haybittle 程序及其 Bonferroni 修正，说明「终点边界陡降」导致的逻辑不一致。
5. 写出 O'Brien–Fleming 程序：B 尺度上的常数边界，Z 尺度上 $a(k)/\sqrt{t}$。
6. 比较 Pocock 与 O'Brien–Fleming：一个在 Z 尺度平坦，一个在 B 尺度平坦；一个是「最小降幅」，一个是「最大降幅」。
7. 解释为什么 O'Brien–Fleming 边界与「原假设下 50% 条件效能」边界几乎相同。
8. 用 (4.2) 给出监测对效能的上下界，并用 (4.3) 把带漂移的效能计算转化为标准布朗运动的穿越概率。
9. 复算两次查看的 Pocock 边界 2.178、效能 0.813、维持 85% 效能所需漂移 3.150、样本量增加 10%。
10. 说明数值积分递推 (4.4)–(4.8) 的基本思想。

## 先修检查

- <strong>布朗运动的联合分布</strong>：$Z(t_1),\ldots,Z(t_k)$ 多元正态，相关 $\sqrt{t_i/t_j}$。第 2 章。
- <strong>多元正态的穿越概率</strong>：知道 $\Pr(\cup)$ 与 $\Pr(\cap)$ 的互补关系；第 2、3 章已用 `mvtnorm` 算过。
- <strong>条件效能</strong>：第 3 章的 $\mathrm{CP}_0(t)$ 公式；知道它随 $t$ 与 $z$ 变化。
- <strong>样本量与漂移</strong>：$\theta=z_{\alpha/2}+z_\beta$，样本量与 $\theta^2$ 成反比。第 3 章。
- <strong>数值积分</strong>：Simpson 法则、网格近似。4.7 节会用到；不熟可先跳过附录。

---

## 4.1 朴素做法能坏到什么程度

上一章主要讨论因无效而停止；但许多试验有伦理义务在获益证据确凿时停止。统计外行可能这样做：每次期中分析算 z 分数，只要有一次超过 1.96 就宣布有效。问题在于，正如飞镖投手投 10 次才命中靶心并不说明他技艺高超，众多 z 分数中有一个达到 1.96 也不说明治疗真的有效。

先考虑信息等距的期中分析。至少一次 $|Z(i/k)|>z_{\alpha/2}$ 的概率，可以用数值积分或模拟计算。表 4.1 给出双侧检验在 $\alpha=.01$ 与 $.05$ 下的实际 I 类错误率。

| 查看次数 $k$ | $\alpha=.01$ 等距 | $\alpha=.01$ 最坏 | $\alpha=.05$ 等距 | $\alpha=.05$ 最坏 |
|---|---|---|---|---|
| 2 | .018 | .020 | .083 | .098 |
| 3 | .024 | .030 | .107 | .143 |
| 5 | .033 | .049 | .142 | .226 |
| 10 | .047 | .096 | .193 | .401 |
| 20 | .064 | .182 | .248 | .642 |
| 50 | .088 | .395 | .319 | .923 |
| 100 | .107 | .634 | .373 | .994 |
| 1000 | .172 | 1 | .531 | 1 |
| $\infty$ | 1 | 1 | 1 | 1 |

仅五次等距查看，$\alpha=.05$ 的实际错误率已达 .142，接近名义值的 3 倍。查看次数趋于无穷时，错误率极其缓慢地趋于 1；最坏时点安排下则快得多。

### 最坏情形上界

设 $t_1<\cdots<t_k$。$Z(t_i)$ 与 $Z(t_j)$ 的相关为 $(t_i/t_j)^{1/2}>0$，所以它们更可能「一起大」或「一起小」，而不是相互独立。Hochberg 与 Tamhane（1987）证明

$$\Pr\left(\bigcap_i Z_{t_i}\le c_i\right)\ge\prod_i\Pr\{Z(t_i)\le c_i\},$$

对绝对值也成立。由此

$$\Pr\left(\bigcup_{i=1}^k Z(t_i)>z_\alpha\right)\le1-(1-\alpha)^k,\qquad
\Pr\left(\bigcup_{i=1}^k|Z(t_i)|>z_{\alpha/2}\right)\le1-(1-\alpha)^k.\tag{4.1}$$

最坏情形由这样的时点序列逼近：取很小的 $\epsilon>0$，令

$$t_1=\epsilon^{k-1},\ t_2=\epsilon^{k-2},\ \ldots,\ t_k=\epsilon^0=1.$$

此时任意两次查看的相关至多 $\epsilon^{1/2}$，诸 $Z(t_i)$ 近似独立，上界 (4.1) 被逼近（Proschan、Follmann、Waclawiw，1992）。五次查看、$\alpha=.05$ 时上界为 $1-.95^5=.226$，与表 4.1 的 .226 一致。

<div class="box key">
<div class="box-title">罪魁祸首是「很早就开始看」</div>
<p>由于联合分布只依赖信息分数之比，$k$ 次等距查看在 $[0,1]$ 上的错误率，与在 $[0,\epsilon]$ 上完全相同。换句话说，一个八次查看试验的前半段，其错误率就等于一个四次查看试验的全程。连续监测、恒定 z 边界时，错误率必然为 1：在 B 尺度上边界是 $c\sqrt{t}$，$t\to0$ 时趋于 0，布朗运动从 0 出发几乎必然在起点附近穿越。若约定信息分数 0.20 之前不看，膨胀就小得多（Delong, 1981）。</p>
</div>

---

## 4.2 Pocock 程序

最直接的补救是「等距查看 + 抬高门槛」。双侧 Pocock 程序（Pocock, 1977）在第 $i$ 次查看时，若

$$|Z(i/k)|>c_P(k)$$

则拒绝，其中 $c_P(k)$ 满足

$$\Pr\left(\bigcup_{i=1}^k|Z(i/k)|>c_P(k)\right)=\alpha.$$

表 4.2 给出双侧 $\alpha=.01,.05,.10$ 的常数。

| 查看次数 $k$ | $\alpha=.01$ | $\alpha=.05$ | $\alpha=.10$ |
|---|---|---|---|
| 1 | 2.576 | 1.960 | 1.645 |
| 2 | 2.772 | 2.178 | 1.875 |
| 3 | 2.873 | 2.289 | 1.992 |
| 4 | 2.939 | 2.361 | 2.067 |
| 5 | 2.986 | 2.413 | 2.122 |
| 10 | 3.117 | 2.555 | 2.270 |
| 20 | 3.225 | 2.672 | 2.392 |
| $\infty$ | $\infty$ | $\infty$ | $\infty$ |

例如 $\alpha=.05$、五次查看，每次都要 $|Z|>2.413$，包括最后一次。这就是实际困难：终点仍要用 2.413 而不是 1.96，相当于要求终点标称 p 值不超过

$$2\{1-\Phi(2.413)\}=0.016.$$

为监测付出的代价太高。$k\to\infty$ 时 $c_P(k)\to\infty$，虽然增长很慢。问题的根源是 Pocock 对早晚查看要求同等强度的证据；临床工作者更愿意在早期要求更强的证据。另一个较小缺点是要求等距查看。Pocock 本人后来也告诫不要用他的程序，尽管仍有人用它监测安全性（第 9 章）。

---

## 4.3 Haybittle 程序及其变体

Haybittle（1971）建议：期中分析用 $z=3$，末次分析仍用 1.96。因为期中边界很高，除非查看次数很多，I 类错误膨胀很小。它有两个优点：实现简单；终点检验与不监测时完全相同。但第二个优点并不完全成立，因为程序确实略有膨胀。

可以用 Bonferroni 修正消除膨胀：除末次外，每次要求标称 $p<.001$；末次要求

$$p<.05-.001(k-1).$$

五次查看时，前四次要求 $p<.001$，末次要求 $p<.05-4(.001)=.046$。Bonferroni 修正与 Pocock 一样要求事先指定查看次数，但不要求等距，也不依赖 $Z(t_1),\ldots,Z(t_k)$ 的联合分布。因此它可以用于任何检验统计量，而不只是能化为布朗运动的统计量。

有些使用者用非正式办法处理膨胀：前半段要求 $z=4$、之后 $z=3$，或要求连续两次查看都越界。

### 终点陡降的逻辑不一致

Haybittle 程序（以及把 4 改成 3 的变体）的问题是边界在终点陡然下降。这会导致逻辑矛盾。设五次等距查看，第四次 $z=2.8$，未越界。假设第四次到第五次趋势完全逆转，新增数据的 z 分数为

$$\sqrt{1/5}\{B(1)-B(4/5)\}=-1.$$

末次累积 z 分数为

$$\sqrt{4/5}(2.8)+\sqrt{1/5}(-1)=2.06,$$

反而显著了。也就是说，第四次 $z=2.8$ 时证据「不够」，随后观察到的<strong>负向</strong>趋势反倒让我们相信效应为真。这说不通。

---

## 4.4 O'Brien–Fleming 程序

Haybittle 边界「早期很高、终点接近 1.96」是优点：存在很大变异（统计上的与非统计上的，例如医生需要时间熟悉方案）时，我们希望避免提前停止；同时也不想像 Pocock 那样在终点付出高昂代价。我们希望保留这两个性质，同时避免终点陡降的逻辑不一致。

设查看等距，$a_1,\ldots,a_k$ 是 B 值过程的边界。要避免

$$B(i/k)<a_i,\qquad B((i+1)/k)-B(i/k)<0,\qquad B((i+1)/k)>a_{i+1}$$

同时成立，显然需要 $a_1\ge a_2\ge\cdots\ge a_k$。在所有避免这种矛盾的边界中，使提前停止最困难的是

$$a_{i+1}=a_i,\qquad i=1,\ldots,k-1.$$

O'Brien 与 Fleming（1979）正是对 B 值过程提出这一常数边界。

表 4.3 给出双侧 $\alpha=.01,.05,.10$ 的 B 值边界 $a(k)$。

| 查看次数 $k$ | $\alpha=.01$ | $\alpha=.05$ | $\alpha=.10$ |
|---|---|---|---|
| 1 | 2.576 | 1.960 | 1.645 |
| 2 | 2.580 | 1.977 | 1.678 |
| 3 | 2.595 | 2.004 | 1.710 |
| 4 | 2.609 | 2.024 | 1.733 |
| 5 | 2.621 | 2.040 | 1.751 |
| 10 | 2.660 | 2.087 | 1.801 |
| 20 | 2.695 | 2.126 | 1.842 |
| $\infty$ | 2.807 | 2.241 | 1.960 |

第 $i$ 次查看的 z 边界为

$$c_{O-F}(i/k)=\frac{a(k)}{(i/k)^{1/2}}.$$

五次查看、$\alpha=.05$ 时 $a(5)=2.040$，于是 z 边界为

$$2.040/\sqrt{1/5}=4.562,\quad
2.040/\sqrt{2/5}=3.226,\quad\ldots,\quad
2.040/\sqrt{5/5}=2.040.$$

早期极高，终点只比 1.96 高一点。这正是我们想要的两端行为。

### 与 50% 条件效能边界的关系

O'Brien–Fleming 边界还有另一种看法。考虑单侧检验。第 3 章说过，原假设下 50% 条件效能的边界也使提前停止非常困难。事实上，这条边界与 O'Brien–Fleming 边界非常接近，只是 I 类错误率超过 .05。把最终的 z 边界从 1.96 稍微调大，就能修正。于是规则变成：若 $B(1)>a$ 则在终点拒绝；若原假设下条件效能至少 0.50 则在更早时拒绝。但「原假设下条件效能至少 0.50」等价于 $B(i/k)>a$，所以修正后的边界是 B 值过程的常数边界，正好就是 O'Brien–Fleming。

---

## 4.5 Pocock 与 O'Brien–Fleming 的比较

Pocock 与 O'Brien–Fleming 都提出常数边界，但常数所在的尺度不同：Pocock 在 Z 尺度上常数，O'Brien–Fleming 在 B 尺度上常数。它们可以看成 z 边界陡峭程度的两个实用极端。

一方面，我们希望 z 边界随 $t$ 下降：终点处的 $z=3$ 应比中点处的 $z=3$ 更有说服力。因此，Pocock 的平坦 z 边界是我们能接受的最小降幅。另一方面，随 $t$ 下降的 B 边界可能带来 Haybittle 式的逻辑不一致：在 $t_1$ 处 B 低于边界，$t_1$ 到 $t_2$ 之间出现负趋势，$B(t_2)$ 却高于其边界（图 4.1）。因此，O'Brien–Fleming 的平坦 B 边界对应 Z 尺度上最陡的下降；在 Z 尺度上，这是我们能接受的最大降幅。

四次等距查看、$\alpha=.05$ 时：

- Pocock：所有查看的 z 边界都是 2.361；
- O'Brien–Fleming：$a(4)=2.024$，z 边界为

$$2.024/\sqrt{0.25}=4.048,\quad
2.024/\sqrt{0.50}=2.862,\quad
2.024/\sqrt{0.75}=2.337,\quad
2.024/\sqrt{1}=2.024.$$

O'Brien–Fleming 使早期停止比 Pocock 困难得多，因此在终点索取的代价小得多（2.024 vs 2.361）。

### 累积 I 类错误率

另一种比较是看「到第 $j$ 次查看为止用掉了多少 I 类错误」：

$$\alpha_j=\Pr\left(\bigcup_{i=1}^j|Z(t_i)|>c_i\right).$$

两者都满足 $\alpha_0=0$、$\alpha_k=\alpha$。Pocock 的 $\alpha_j$ 在早期急剧上升，越接近终点上升越慢；O'Brien–Fleming 恰好相反，早期上升极慢，终点骤然跃升。这正是「错误预算怎么花」的差别：Pocock 早期就把大部分预算花掉，O'Brien–Fleming 把大部分留到终点。

<div class="box key">
<div class="box-title">实践中的默认选择</div>
<p><strong>教学建议，非原书结论。</strong>如果要在三种历史边界里选一个默认值，本教程建议 O'Brien–Fleming：它符合「早期要求更强证据」的临床直觉，终点代价小，且避免了 Haybittle 的逻辑不一致。Pocock 更适合安全性监测或确实希望早期有停止机会的场景；Haybittle 适合检验统计量无法化为布朗运动、只能用 p 值边界的场景（第 8 章）。</p>
</div>

---

## 4.6 监测对效能的影响

监测必然降低效能。无监测试验的充分统计量是最终 z 分数；给定它，各期中 z 分数是辅助统计量。允许提前停止换来的灵活性，必须以效能为代价。代价有多大？

对单侧检验，

$$P_\theta(Z(1)\ge c_k)\le\text{Power}=P_\theta\left(\bigcup_{i=1}^k Z(t_i)\ge c_i\right)\le P_\theta(Z(1)\ge z_\alpha).$$

即

$$\Phi(\theta-c_k)\le\text{Power}\le\Phi(\theta-z_\alpha).\tag{4.2}$$

对 O'Brien–Fleming 这类边界，最终临界值 $c_k$ 很接近 $z_\alpha$，所以上下界几乎相等。对 Pocock，$c_k$ 可能明显大于 $z_\alpha$：两次查看时 $c_2=2.178$，与 1.96 差不少。

### 用标准布朗运动计算带漂移的效能

即便程序只在原假设下计算穿越概率，也能算效能。带漂移 $\theta$ 的布朗运动可以写成 $B(t)+\theta t$，其中 $B(t)$ 是标准布朗运动。于是

$$\Pr\left(\bigcup_{i=1}^k B(t_i)+\theta t_i\ge a_i\right)
=\Pr\left(\bigcup_{i=1}^k B(t_i)>a_i-\theta t_i\right).\tag{4.3}$$

也就是说，把边界平移 $a_i-\theta t_i$，再调用原假设下的穿越概率程序即可。

<strong>两次查看的 Pocock 例子</strong>：$\alpha=.05$、两次查看、Pocock 边界 $c=2.178$。若无监测，85% 效能需要 $\theta=1.96+1.04=3$。在 $\theta=3$ 下，用 (4.3) 计算两次查看的穿越概率：

$$\text{Power}=0.813.$$

也就是说，只加一次期中查看，效能就从 85% 降到约 81%。要维持 85% 效能，漂移必须增加到 3.150；样本量与 $\theta^2$ 成反比，因此相对样本量为

$$\left(\frac{3.150}{3}\right)^2=1.10,$$

即样本量增加约 10%（表 4.4 记 11%，见「原书问题记录」）。

用 O'Brien–Fleming 边界重复：两次查看的 $a(2)=1.977$，z 边界为 $1.977/\sqrt{0.5}=2.796$ 与 1.977。维持 85% 效能所需漂移为 3.007，样本量只增加约

$$\left(\frac{3.007}{3}\right)^2=1.005,$$

即约 0.5%–1%。

表 4.4 与表 4.5 给出更多查看次数下的漂移与样本量增加。

| Pocock，$\alpha=.05$ | 80% | 85% | 90% |
|---|---|---|---|
| 2 次 | 2.952 (11%) | 3.150 (11%) | 3.399 (10%) |
| 3 次 | 3.025 (17%) | 3.225 (16%) | 3.477 (15%) |
| 5 次 | 3.105 (23%) | 3.307 (22%) | 3.561 (21%) |
| 10 次 | 3.196 (30%) | 3.400 (29%) | 3.656 (27%) |

| O'Brien–Fleming，$\alpha=.05$ | 80% | 85% | 90% |
|---|---|---|---|
| 2 次 | 2.812 (1%) | 3.007 (1%) | 3.253 (1%) |
| 3 次 | 2.826 (2%) | 3.022 (2%) | 3.268 (2%) |
| 5 次 | 2.841 (3%) | 3.037 (3%) | 3.284 (3%) |
| 10 次 | 2.858 (4%) | 3.055 (4%) | 3.302 (4%) |

读法：Pocock 的代价随查看次数迅速上升（10 次查看要增加 29% 样本量），O'Brien–Fleming 的代价很小且增长缓慢（10 次查看只增加 4%）。这是 O'Brien–Fleming 成为默认选择的另一个原因。

---

## 4.7 附录：用数值积分计算边界

Armitage、McPherson 与 Rowe（1969）给出递推积分法。$k=1$ 时 $\Pr(Z(t_1)\le c_1)=\Phi(c_1)$。$k=2$ 时，

$$\begin{aligned}
&\Pr(Z(t_1)\le c_1,\ Z(t_2)\le c_2)\\
&=\int_{-\infty}^{c_1}\Pr\{Z(t_2)\le c_2\mid Z(t_1)\in(x,x+dx)\}\Pr\{Z(t_1)\in(x,x+dx)\}\\
&=\int_{-\infty}^{c_1}\Phi\left(\frac{c_2t_2^{1/2}-xt_1^{1/2}}{\sqrt{t_2-t_1}}\right)\phi(x)\,dx.
\end{aligned}\tag{4.4}$$

这里用了 $B(t_2)=B(t_1)+\{B(t_2)-B(t_1)\}$，增量独立、方差 $t_2-t_1$。

把 $c_1$ 固定，把 (4.4) 看成 $c_2$ 的函数 $F_{c_1}(c_2)$。它像分布函数，只是 $F_{c_1}(\infty)=\Pr(Z(t_1)\le c_1)<1$。其导数

$$f_{c_1}(c_2)=\int_{-\infty}^{c_1}\sqrt{\frac{t_2}{t_2-t_1}}\,
\phi\left(\frac{c_2t_2^{1/2}-xt_1^{1/2}}{\sqrt{t_2-t_1}}\right)\phi(x)\,dx\tag{4.5}$$

像密度，且 $F_{c_1}(c_2)=\int_{-\infty}^{c_2}f_{c_1}(x)\,dx$。直观上，$f_{c_1}(x)dx$ 是「第一次不越界、第二次落在 $x$ 附近」的概率。

对 $k=3$，

$$F_{c_1,c_2}(c_3)=\int_{-\infty}^{c_2}\Phi\left(\frac{c_3t_3^{1/2}-xt_2^{1/2}}{\sqrt{t_3-t_2}}\right)f_{c_1}(x)\,dx,\tag{4.6}$$

$$f_{c_1,c_2}(c_3)=\int_{-\infty}^{c_2}\sqrt{\frac{t_3}{t_3-t_2}}\,
\phi\left(\frac{c_3t_3^{1/2}-xt_2^{1/2}}{\sqrt{t_3-t_2}}\right)f_{c_1}(x)\,dx.\tag{4.7}$$

一般地，对 $k\ge2$，

$$f_{c_1,\ldots,c_{k-1}}(c_k)=\int_{-\infty}^{c_{k-1}}\sqrt{\frac{t_k}{t_k-t_{k-1}}}\,
\phi\left(\frac{c_kt_k^{1/2}-xt_{k-1}^{1/2}}{\sqrt{t_k-t_{k-1}}}\right)
f_{c_1,\ldots,c_{k-2}}(x)\,dx,\tag{4.8}$$

其中 $k=2$ 时 $f_{c_1,\ldots,c_{k-2}}(x)$ 定义为 $\phi(x)$。

数值实现：在 $[-7,7]$ 上取 100 个等距网格点，用 Simpson 法则逐层计算 $f$，最后再积分一次得到 $\Pr(\cap\{Z(t_i)\le c_i\})$。把下界 $-\infty$ 换成 $-7$ 是足够的，因为标准正态在 $-7$ 以下的概率约 $10^{-12}$。

<div class="box">
<div class="box-title">教学补充：为什么不用高维数值积分</div>
<p>直接对 $k$ 维多元正态积分，计算量随 $k$ 指数增长；递推法把 $k$ 维积分降成 $k$ 次一维积分，每次只需在网格上做 Simpson。代价是网格误差，但取 100–200 个点通常足够。现代软件（`mvtnorm`、`gsDesign`）用更复杂的准蒙特卡洛或密度递推，思想相同：利用独立增量，把高维问题拆成一维。</p>
</div>

---

## 交互图 4.1　三种边界与错误预算

下图把 Pocock、O'Brien–Fleming 与 Haybittle 的 z 边界画在一起，并画出到每次查看为止累积用掉的 I 类错误。拖动查看次数 $k$，看三种边界如何随 $k$ 变化。

- 左图纵轴是 z 边界。Pocock 是一条水平线；O'Brien–Fleming 从高处陡降，终点接近 1.96；Haybittle 在期中恒为 3，终点突降到 1.96。
- 右图纵轴是累积 I 类错误。Pocock 早期花得快；O'Brien–Fleming 早期几乎不花，终点才跃升；Haybittle 居中，但终点会略微超过 .05。

```html
<div class="viz" data-viz id="viz-04-boundaries">
  <div class="viz-head">
    <p class="viz-title">图 4.1　Pocock、O'Brien–Fleming 与 Haybittle 的边界与累积 α</p>
    <p class="viz-sub">双侧 $\alpha=.05$，等距信息。Pocock 与 O'Brien–Fleming 常数取自原书表 4.2、4.3；Haybittle 取期中 3、终点 1.96。累积 $\alpha$ 用独立增量递推（`Monitor.crossProb`）计算。<strong>教学构造，非原书数据。</strong></p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v4-k">查看次数 k <output id="v4-k-out">5</output></label>
        <input type="range" id="v4-k" min="2" max="10" step="1" value="5">
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-pair">
      <div>
        <p class="viz-sub" style="margin:0 0 4px">z 边界</p>
        <div id="v4-z" class="chart-scroll"></div>
      </div>
      <div>
        <p class="viz-sub" style="margin:0 0 4px">累积 I 类错误</p>
        <div id="v4-a" class="chart-scroll"></div>
      </div>
    </div>
    <div class="viz-readout prose" id="v4-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Pocock</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>O'Brien–Fleming</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>Haybittle</span>
    </div>
  </div>
</div>
<script>
(function () {
  const kIn = document.getElementById("v4-k");
  const kOut = document.getElementById("v4-k-out");
  const readout = document.getElementById("v4-readout");
  const POC = [1.960, 2.178, 2.289, 2.361, 2.413, 2.453, 2.485, 2.512, 2.535, 2.555];
  const OBF = [1.960, 1.977, 2.004, 2.024, 2.040, 2.053, 2.063, 2.072, 2.080, 2.087];

  function bounds(k, type) {
    const ts = Array.from({ length: k }, (_, i) => (i + 1) / k);
    if (type === "poc") return ts.map(() => POC[k - 1]);
    if (type === "obf") return ts.map((t) => OBF[k - 1] / Math.sqrt(t));
    return ts.map((_, i) => (i === k - 1 ? 1.96 : 3));
  }

  function draw() {
    const k = +kIn.value;
    kOut.textContent = k;
    const ts = Array.from({ length: k }, (_, i) => (i + 1) / k);
    const bp = bounds(k, "poc"), bo = bounds(k, "obf"), bh = bounds(k, "hay");

    const cz = new Monitor.Chart(document.getElementById("v4-z"), {
      height: 320,
      margin: { top: 16, right: 16, bottom: 46, left: 52 },
      xLabel: "信息分数 t",
      xDomain: [0, 1], yDomain: [1.5, 7.2], xTicks: 5, yTicks: 5,
    });
    cz.setScales([0, 1], [1.5, 7.2]).axes();
    cz.hline(1.96, { color: "var(--line-strong)", dash: "4 4" });
    const series = [
      { b: bp, c: "var(--series-1)" },
      { b: bo, c: "var(--series-2)" },
      { b: bh, c: "var(--series-3)" },
    ];
    for (const s of series) {
      cz.line(ts.map((t, i) => [t, s.b[i]]), { color: s.c, width: 2.2 });
      cz.dots(ts.map((t, i) => [t, s.b[i]]), { color: s.c, r: 3.5 });
    }

    const ca = new Monitor.Chart(document.getElementById("v4-a"), {
      height: 320,
      margin: { top: 16, right: 16, bottom: 46, left: 58 },
      xLabel: "信息分数 t",
      xDomain: [0, 1], yDomain: [0, 0.08], xTicks: 5, yTicks: 4,
      yFormat: (v) => v.toFixed(2),
    });
    ca.setScales([0, 1], [0, 0.08]).axes();
    ca.hline(0.05, { color: "var(--line-strong)", dash: "4 4", label: "0.05" });
    const alphas = {};
    for (const s of series) {
      const pts = [];
      for (let j = 1; j <= k; j++) {
        const a = Monitor.crossProb(s.b.slice(0, j), ts.slice(0, j));
        pts.push([ts[j - 1], a]);
      }
      alphas[s.c] = pts[pts.length - 1][1];
      ca.line(pts, { color: s.c, width: 2.2 });
      ca.dots(pts, { color: s.c, r: 3.5 });
    }

    readout.innerHTML =
      '<span class="k">k=' + k + '</span>' +
      'Pocock 常数 <b>' + POC[k - 1].toFixed(3) + '</b>（总 α ' + alphas["var(--series-1)"].toFixed(3) + '）；' +
      'O\'Brien–Fleming <b>a=' + OBF[k - 1].toFixed(3) + '</b>，首末 z 边界 ' +
      bo[0].toFixed(2) + ' / ' + bo[k - 1].toFixed(2) + '（总 α ' + alphas["var(--series-2)"].toFixed(3) + '）；' +
      'Haybittle 期中 3、终点 1.96（总 α ' + alphas["var(--series-3)"].toFixed(3) + '）。' +
      '<br><span class="k">读图</span>右图曲线越陡，说明该程序在这一段「花掉」的 α 越多。Pocock 前段陡、后段平；O\'Brien–Fleming 前段几乎水平、终点跳升。Haybittle 的总 α 略高于 .05，这正是它需要 Bonferroni 修正的原因。';
  }
  kIn.addEventListener("input", draw);
  (window.__viz = window.__viz || []).push(draw);
})();
</script>
```

读图要点：

1. $k=5$ 时 Pocock 的 z 边界是 2.413，O'Brien–Fleming 的首个边界是 $2.040/\sqrt{0.2}=4.562$，终点 2.040。Pocock 让早期更容易停止，代价是终点门槛高。
2. Haybittle 的累积 α 在 $k=5$ 时约 .053，$k=10$ 时约 .056；数值不大，但确实超过 .05。Bonferroni 修正把终点改成 .046 后，总 α 回到 .05 以内。
3. $k$ 增大时，Pocock 常数缓慢上升；O'Brien–Fleming 的 $a(k)$ 也缓慢上升，但终点 z 始终接近 1.96。两者的样本量代价差别（表 4.4/4.5）正来自这里。

---

## 案例与 R 复算

### 案例 4.1　朴素查看的错误率

`code/chapter-04.R` 复算表 4.1（等距、双侧、每次 $\pm1.96$）：

| $k$ | 2 | 3 | 5 | 10 | 20 |
|---|---|---|---|---|---|
| 实际 $\alpha$（$\alpha=.05$） | .0831 | .1073 | .1417 | .1934 | .248 |

与表 4.1 的 .083/.107/.142/.193/.248 一致。$\alpha=.01$ 时 $k=5$ 为 .0327、$k=10$ 为 .0474，也与 .033/.047 一致。

### 案例 4.2　Pocock 与 O'Brien–Fleming 常数

R 复算：

- Pocock $\alpha=.05$：$k=2,3,5,10$ 为 2.1783、2.2895、2.4132、2.5550；
- O'Brien–Fleming $\alpha=.05$：$k=2,3,5,10$ 为 1.9774、2.0040、2.0400、2.0866。

与表 4.2、4.3 逐位一致（四位小数）。五次查看的 OBF z 边界复算为 4.562、3.226、2.634、2.281、2.040。

### 案例 4.3　Haybittle 的膨胀

R 复算总 α：$k=2$ 为 .0508，$k=5$ 为 .0533，$k=10$ 为 .0564。原书说「除非分析次数很多，膨胀很小」，数值支持这一说法：10 次查看也只多出 .0064。Bonferroni 修正（期中 .001、终点 .046）把总 α 拉回 .05 以内。

### 案例 4.4　监测的效能代价

两次查看、Pocock 边界 2.178、漂移 3：

- 效能 0.81295（原书 0.81296）；
- 维持 85% 效能所需漂移 3.1503；
- 相对样本量 $(3.1503/3)^2=1.103$，即增加约 10%。

两次查看、O'Brien–Fleming 边界 $a=1.977$：

- 效能 0.8483；
- 维持 85% 所需漂移 3.0071；
- 相对样本量 $(3.0071/3)^2=1.005$，即增加约 0.5%。

后者与表 4.5 的 3.007（1%）一致；表 4.5 的百分比按四舍五入报为 1%。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 4.1　朴素查看的膨胀</div>
<p>五次等距查看，每次双侧 $\alpha=.05$ 用 $\pm1.96$。实际 I 类错误是多少？若改为十次，约是多少？</p>
<details><summary>展开答案</summary>
<p>五次约 .142，十次约 .193。不是 .05 的五倍或十倍，因为各次查看高度相关；但仍接近名义值的三到四倍。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.2　最坏情形上界</div>
<p>用 (4.1) 计算 $k=5$、$\alpha=.05$ 的上界。为什么这个上界能被逼近？</p>
<details><summary>展开答案</summary>
<p>$1-.95^5=.2262$。取 $t_1=\epsilon^4$、$t_2=\epsilon^3$、…、$t_5=1$，任意两次查看的相关至多 $\sqrt{\epsilon}$；$\epsilon\to0$ 时诸 Z 近似独立，联合概率趋近乘积，上界被逼近。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.3　Pocock 的终点代价</div>
<p>五次查看、$\alpha=.05$ 的 Pocock 常数是 2.413。求对应的双侧标称 p 值。与 1.96 相比，终点要求严格了多少？</p>
<details><summary>展开答案</summary>
<p>$2\{1-\Phi(2.413)\}=.0158$，约 .016。无监测时终点只需 p≤.05；Pocock 要求 p≤.016，即终点证据必须强约三倍。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.4　Haybittle 的逻辑矛盾</div>
<p>五次查看，第四次 $z=2.8$，第五次新增数据的 z 为 $-1$。求最终累积 z，并解释为什么这「说不通」。</p>
<details><summary>展开答案</summary>
<p>最终</p>
<div class="formula">$$\begin{aligned}
z&=\sqrt{4/5}(2.8)+\sqrt{1/5}(-1)\\
&=2.504-0.447=2.057.
\end{aligned}$$</div>
<p>若终点边界是 1.96，则最终显著。但第四次 2.8 未越过 3，说明当时证据不足；随后出现负趋势，反而使结论显著。负向数据不应增加证据。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.5　O'Brien–Fleming 的 z 边界</div>
<p>五次查看、$\alpha=.05$，$a(5)=2.040$。求五次查看的 z 边界。为什么早期边界这么高？</p>
<details><summary>展开答案</summary>
<p>$2.040/\sqrt{0.2}=4.562$，$/\sqrt{0.4}=3.226$，$/\sqrt{0.6}=2.634$，$/\sqrt{0.8}=2.281$，$/\sqrt{1}=2.040$。早期信息少、噪声大，要在 B 尺度上保持同一条水平线，Z 尺度就必须很高。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.6　B 尺度与 Z 尺度</div>
<p>说明为什么 Pocock 在 Z 尺度上是常数，O'Brien–Fleming 在 B 尺度上是常数。两者分别在哪个尺度上「公平」？</p>
<details><summary>展开答案</summary>
<p>Pocock 要求每次查看有同等强度的 z 证据，所以 z 边界恒定。O'Brien–Fleming 要求 B 值（累积证据）达到同一水平，所以 B 边界恒定；换算成 z 就是 $a/\sqrt{t}$，随 t 下降。Pocock 在「Z 证据强度」上公平，O'Brien–Fleming 在「累积证据量」上公平。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.7　监测的效能上界</div>
<p>单侧 $\alpha=.025$、$\theta=3$。用 (4.2) 给出监测效能的上下界。若边界终值为 2.178，实际效能约多少？</p>
<details><summary>展开答案</summary>
<p>下界 $\Phi(3-2.178)=\Phi(0.822)=0.794$；上界 $\Phi(3-1.96)=\Phi(1.04)=0.851$。实际两次查看 Pocock 效能 0.813，落在区间内，靠近下界。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.8　样本量代价</div>
<p>两次查看 Pocock 要维持 85% 效能，漂移从 3 增到 3.1503。样本量增加多少？若十次查看，漂移 3.400，增加多少？</p>
<details><summary>展开答案</summary>
<p>两次：$(3.1503/3)^2=1.103$，增加约 10.3%。十次：$(3.400/3)^2=1.284$，增加约 28.4%，与表 4.4 的 29% 一致。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.9　Haybittle 的 Bonferroni 修正</div>
<p>五次查看，Bonferroni 修正要求期中 $p<.001$、终点 $p<.046$。总 I 类错误为什么不超过 .05？</p>
<details><summary>展开答案</summary>
<p>四次期中各用掉至多 .001，共 .004；终点用掉至多 .046；总和 .050。Bonferroni 不等式保证总错误不超过各部分之和，不依赖各次查看的联合分布，因此对任意检验统计量都成立。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.10　数值积分递推</div>
<p>说明 (4.4) 如何利用独立增量把二维积分化为一维积分。为什么可以把 $-\infty$ 换成 $-7$？</p>
<details><summary>展开答案</summary>
<p>给定 $Z(t_1)=x$，$B(t_2)-B(t_1)$ 与 $B(t_1)$ 独立、方差 $t_2-t_1$，所以 $Z(t_2)\le c_2$ 的条件概率是一个正态分布函数；再对 $x$ 的密度 $\phi(x)$ 积分，就只剩一维。标准正态在 $-7$ 以下的概率约 $10^{-12}$，换成 $-7$ 的误差可忽略。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.11　概念辨析</div>
<p>判断对错并说明理由：（1）Pocock 边界在 B 尺度上是常数；（2）O'Brien–Fleming 早期比 Pocock 更容易停止；（3）Haybittle 的终点检验与不监测时相同；（4）监测不降低效能；（5）O'Brien–Fleming 的累积 α 在早期上升很快。</p>
<details><summary>展开答案</summary>
<div>
<p>（1）错。Pocock 在 Z 尺度上常数，在 B 尺度上随 $\sqrt{t}$ 增大。</p>
<p>（2）错。O'Brien–Fleming 早期 z 边界更高，更难停止。</p>
<p>（3）对。终点仍用 1.96，但总 α 略膨胀，需 Bonferroni 修正。</p>
<p>（4）错。监测降低效能，Pocock 的代价尤其大。</p>
<p>（5）错。O'Brien–Fleming 早期几乎不花 α，终点才跃升。</p>
</div>
</details>
</div>

---

## 英汉术语

| 英文 | 中文 | 一句话 |
|---|---|---|
| monitoring boundary | 监测边界 | 事先规定的停止门槛 |
| nominal significance level | 标称显著性水平 | 未考虑监测时单次检验的 α |
| type I error rate | I 类错误率 | 原假设为真时拒绝的概率 |
| Pocock procedure | Pocock 程序 | Z 尺度上的常数边界 |
| Haybittle procedure | Haybittle 程序 | 期中 3、终点 1.96 |
| O'Brien–Fleming procedure | O'Brien–Fleming 程序 | B 尺度上的常数边界 |
| spending function | 消耗函数 | 把总 α 按信息分数分配的规则（第 5 章） |
| cumulative type I error | 累积 I 类错误 | 到某次查看为止用掉的 α |
| curtailment | 截断 | 最终结果已确定时停止 |
| drift parameter | 漂移参数 | $\theta=\operatorname{E}\{Z(1)\}$ |
| power loss | 效能损失 | 监测导致的效能下降 |
| sample size inflation | 样本量膨胀 | 为维持效能而增加的样本量 |
| numerical integration | 数值积分 | 用网格与 Simpson 法则近似积分 |
| independent increments | 独立增量 | 不重叠时间段增量独立 |
| Brownian motion | 布朗运动 | 连续、独立增量、方差与时间成正比 |

## 易错点

1. **认为「每次都用 1.96」仍控制 5%。** 五次查看实际约 14.2%，十次约 19.3%。
2. **把 Pocock 常数记成 B 尺度。** Pocock 是 Z 尺度常数；B 尺度上它随 $\sqrt{t}$ 增大。
3. **把 O'Brien–Fleming 的 $a(k)$ 直接当 z 边界。** z 边界是 $a(k)/\sqrt{t}$，早期远高于 $a(k)$。
4. **认为 Haybittle 终点检验完全不受监测影响。** 终点仍用 1.96，但总 α 略膨胀；Bonferroni 修正后才是严格 .05。
5. **忽略 Haybittle 终点陡降的逻辑矛盾。** 负趋势可能导致最终显著，这与证据累积的直觉冲突。
6. **认为监测不损失效能。** Pocock 五次查看要增加约 22% 样本量才能维持 85% 效能。
7. **把 (4.2) 的上下界当成精确值。** 它是界；精确效能要用 (4.3) 或软件计算。
8. **在 (4.3) 中把边界平移方向弄反。** 带漂移 $B(t)+\theta t$ 超过 $a_i$ 等价于标准 $B(t)$ 超过 $a_i-\theta t$，边界要减去 $\theta t$。
9. **认为数值积分递推需要多元正态分布函数。** 递推只用一维正态密度与分布函数，靠独立增量把高维拆开。

## 原书问题记录

| # | 位置 | 问题 | 处理 |
|---|---|---|---|
| 1 | 表 4.1（印刷页 67–68） | 译本以图片呈现；原书 PDF 有文本层 | 按 PDF 文本转录；R 复算 k=5/10 等关键行 |
| 2 | 表 4.2（印刷页 69–70） | 译本以图片呈现 | 按 PDF 文本转录；R 复算 k=2/3/5/10 |
| 3 | 表 4.3（印刷页 71–72） | 译本以图片呈现 | 按 PDF 文本转录；R 复算 k=2/5 |
| 4 | 表 4.4（印刷页 77） | 译本以图片呈现 | 按 PDF 文本转录；两次查看的 3.1503 已复算 |
| 5 | 表 4.5（印刷页 78） | 译本以图片呈现 | 按 PDF 文本转录；两次查看的 3.007 已复算 |
| 6 | 4.2 节（印刷页 69） | 译文把「z 统计量」排成「$Z^-$ 统计量」 | 教程统一写「z 统计量」 |
| 7 | 4.3 节（印刷页 71） | 译文「校正的 Haybittle 方法于任何检验统计量」漏了「适用」 | 教程写作「适用于任何检验统计量」 |
| 8 | 4.7 节（印刷页 79） | 译文把「replace $-\infty$ by $-7$」第二次写成「replace $-\infty$ by 7」，漏了负号 | 教程统一写 $-7$ |
| 9 | 4.6 节与表 4.4（印刷页 77） | 正文按 $(3.1503/3)^2=1.10$ 说样本量增加 10%，表 4.4 的 85%、两次查看一格记 11% | 正文用 10%，表照原书转录，并注明两者舍入不一致 |

## 复习清单

- [ ] 能说出五次等距查看、每次 ±1.96 的实际 I 类错误约 .142
- [ ] 能写出最坏情形上界 $1-(1-\alpha)^k$
- [ ] 能解释为什么连续监测、恒定边界时 α=1
- [ ] 能写出 Pocock 程序的定义与 $c_P(k)$
- [ ] 能说出五次查看 Pocock 常数 2.413 及终点标称 p=.016
- [ ] 能写出 Haybittle 程序与 Bonferroni 修正
- [ ] 能复现 Haybittle 的逻辑矛盾例子
- [ ] 能写出 O'Brien–Fleming 的 B 常数边界与 z 换算
- [ ] 能复算五次查看的 OBF z 边界 4.562/3.226/2.634/2.281/2.040
- [ ] 能解释 OBF 与 50% 条件效能边界的关系
- [ ] 能比较 Pocock 与 OBF 的累积 α 曲线
- [ ] 能写出效能上下界 (4.2)
- [ ] 能用 (4.3) 把带漂移效能转化为标准布朗运动
- [ ] 能复算两次查看 Pocock 的效能 0.813
- [ ] 能复算样本量增加约 10%
- [ ] 能说出 OBF 两次查看的样本量代价约 1%
- [ ] 能解释表 4.4/4.5 的趋势
- [ ] 能写出数值积分递推 (4.4)–(4.8)
- [ ] 能说明为什么用 $-7$ 代替 $-\infty$
- [ ] 能说出三种边界各自的适用场景

## 下一讲

第 5 章把「事先指定查看次数」这个限制去掉：Lan–DeMets 的 α 消耗函数允许查看次数与时机在试验中调整，只要按信息分数分配错误预算。Pocock 与 O'Brien–Fleming 都会成为消耗函数的两个特例。
