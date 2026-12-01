# 第 12 章　成组序贯设计

> **一句话地图**：第 11 章把样本量 $n$ 定死、只在最后检验一次；但伦理与效率都要求「中途看一眼」——疗效特别好就早停宣布成功，明显无效就早停止损。问题是**每多看一次数据，$\alpha$ 就膨胀一次**。本章把「多次检验」放进 Brownian 运动的信息分数框架，给出 Pocock、O'Brien–Fleming 两类边界、$\alpha$ 消耗函数、样本量膨胀、无效性边界与重复置信区间；再转向贝叶斯与决策论视角，最后接上适应性成组序贯。37 页，与第 2、10 章并列为最长章之一，同一讲内分四个学习单元。先修：第 1 讲正态分布/检验、第 11 讲样本量、第 2 讲后验与决策论。

## 学习目标

读完这一讲，你应该能够：

1. 解释「多次看数据」为什么使第一类错误率从 0.05 膨胀，并定量说明 $K=2$ 时约到 0.083；
2. 写出信息分数 $t_k=\mathcal I_k/\mathcal I_K$ 与 $Z(t_k)$ 的独立增量结构；
3. 推导 $\mathrm{Cov}(Z(t_j),Z(t_k))=\sqrt{t_j/t_k}$ 并说明它为何让边界可校准；
4. 区分 Pocock 恒定界值与 O'Brien–Fleming 递减界值 $c_k=c/\sqrt{t_k}$，说出各自早停代价；
5. 写出 $\alpha$ 消耗函数并解释「按信息花 $\alpha$」而非「按次数花 $\alpha$」；
6. 说明样本量膨胀因子从哪来、与最大样本量的关系；
7. 区分绑定/非绑定无效性边界，说明为什么非绑定更保守；
8. 解释重复置信区间如何与序贯边界配套，避免用朴素 CI 报结论；
9. 说明贝叶斯序贯设计为何仍要核算频率 $\alpha$（12.3）、以及决策论与适应性序贯的差别；
10. 用模拟校准 Pocock / OF 常数并复现 $\alpha$ 膨胀与消耗曲线；
11. 复现本讲的错误率模拟、边界校准与膨胀因子。

## 先修检查

| 概念 | 在哪补 | 一句话回顾 |
|---|---|---|
| 正态检验 / $\alpha$ | 第 1 讲 1.6.3 | $|Z|>1.96$ 拒绝，单次 $\alpha=0.05$ |
| 样本量与信息 | 第 11 讲 11.4–11.6 | 信息 $\mathcal I\propto n$ 或事件数 $D$ |
| 后验 / 贝叶斯因子 | 第 2 讲 2.6、2.7 | 贝叶斯停止量 |
| 决策论 / 损失 | 第 2 讲 2.11 | 后验期望损失最小化 |
| 适应性随机化 | 第 6 讲 6.11 | 改分配会再添一层 $\alpha$ 风险 |

> **先修补课（约 12 行）**：把试验按信息累积切成 $K$ 次期中分析。第 $k$ 次的信息分数 $t_k=\mathcal I_k/\mathcal I_K\in(0,1]$，$\mathcal I_K$ 是第 11 章定下的「满信息」（如总事件数 $D$ 或 $1/\se^2$）。标准化统计量 $Z(t_k)=\hat\theta(t_k)\sqrt{\mathcal I_k}$。若 $\hat\theta$ 的增量独立（得分函数/Brownian 运动结构），则
> $$
> Z(t_k)=\frac{B(t_k)}{\sqrt{t_k}},\qquad \mathrm{Cov}\big(Z(t_j),Z(t_k)\big)=\sqrt{\frac{t_j}{t_k}}\quad(j\le k).
> $$
> 于是「任一次 $|Z(t_k)|$ 越过界」的概率可以精确算或模拟校准。**核心结论**：不能用固定的 1.96 连续看 $K$ 次；必须把界值整体抬高或前紧后松，使**整体** $\alpha$ 仍为 0.05。第 13 章会用组合检验给「改设计也保 $\alpha$」的另一条路，本章先把固定边界这条路走完。

---

## 单元一　经典成组序贯（12.1）

> **阅读层级**：主线必读（12.1.1–12.1.3、12.1.6–12.1.8）；推导选读（12.1.4–12.1.5 的 Brownian 与临界常量推导）。原书印刷页 277–298（PDF 291–312）。

### 12.1.1 多重检验：为什么 $\alpha$ 会膨胀

设 $H_0$ 为真，每次看都算一个 $Z_k$，只要**任一次** $|Z_k|>c$ 就拒绝。$K$ 次检验的并集概率

$$
\alpha_K=\Pr\Big(\bigcup_{k=1}^K\{|Z_k|>c\}\Big)>\Pr(|Z_K|>c)=\alpha.
$$

> **教学补充推导（原书未展开）**：$K=2$、等信息、$c=1.96$ 时，若两次统计量独立（极端参照），$\alpha_2=1-(1-0.05)^2=0.0975$；真实序贯里 $Z_1,Z_2$ 正相关（$\mathrm{Corr}=\sqrt{1/2}=0.707$），用二维正态算得约 **0.083**（见 `code/chapter-12.R` 第 1 节与图 12.2）。相关性让膨胀比独立情形小，但**远未消失**。$K=5$ 时约 0.14，$K=10$ 时约 0.19——「想看就看」会把假阳性翻近四倍。
> **边界**：这里的「看」必须是**预先写进方案的期中分析**；事后按数据挑时点看，等价于无穷次看，$\alpha$ 无法控制。

### 12.1.1（续）　Holm 与 Hochberg：只在能一次拿到全部 $p$ 值时可用

原书在进入序贯边界前，先交代一般多重检验的两件工具。**Bonferroni 校正**把整体 $\alpha$ 平均分给 $K$ 个检验，每个用 $\alpha/K$；它控制整体错误率，但通常偏保守。**Holm（1979）逐步递减**略松：先把 $p$ 值升序排列 $p_{(1)}\le\cdots\le p_{(K)}$，第 $j$ 步把 $p_{(j)}$ 与 $\alpha/(K-j+1)$ 比较；一旦某步不能拒绝，就停止并接受该假设及其后所有假设。**Hochberg（1988）逐步递增**方向相反：从最大的 $p_{(K)}$ 开始，第 $j$ 步把 $p_{(K-j+1)}$ 与 $\alpha/j$ 比较；一旦某步不能拒绝，就停止并接受该假设及其后所有（更小的）假设。

> **教学补充**：Holm 在任意相关结构下都能控制整体 $\alpha$；Hochberg 需要检验统计量满足一定的正相关条件（联合正态、同向单侧检验等），但功效通常更高。两者的共同前提是**同时拥有全部 $K$ 个 $p$ 值**再排序。成组序贯恰恰是「看一次、算一个 $p$、立刻决定继续还是停」，未来的 $p$ 值还不存在，所以不能直接套用；这正是需要下一节 $\alpha$ 消耗函数的原因。
>
> **小例子（教学构造）**：$K=4$、$\alpha=0.05$，$p=(0.001,0.020,0.030,0.040)$。Holm 第一步 $0.001<0.0125$ 拒绝，第二步 $0.020>0.0167$ 停止，只拒绝第一个；Hochberg 从 $0.040<0.05$ 开始，四步都通过，四个全拒绝。同一组数据，Hochberg 更「敢」，代价是额外的相关结构假设。

### 12.1.2–12.1.3 Pocock 与 O'Brien–Fleming

两类经典边界（整体 $\alpha=0.05$，双侧）：

| 设计 | 界值 | 形状 | 早停 | 最大样本量 |
|---|---|---|---|---|
| **Pocock** | $c_k\equiv c_P$（常数，$K=5$ 时约 2.41） | 水平线 | 早期较易停 | 略大 |
| **O'Brien–Fleming (OF)** | $c_k=c_{\mathrm{OF}}/\sqrt{t_k}$ | 前期极高、末期约 2.04 | 早期极难停 | 接近固定设计 |

> **教学补充推导（原书未展开）**：OF 界值 $c_k=c/\sqrt{t_k}$ 来自「保持不变的名义 $p$ 值门槛在信息尺度上等价」——$Z_k>c/\sqrt{t_k}$ 等价于 $B(t_k)>c$ 的**Brownian 首达边界**，即「累积得分必须越过一条水平线」；信息少时 $Z_k$ 要非常大才能越过，故前期保守。**Pocock** 则让每次名义 $\alpha$ 相同（常数 $c_P$）。两者都要靠**模拟/数值积分**把 $c$ 校准到整体 $\alpha$；图 12.1 用独立增量 + 二分法在浏览器里实时校准，不预填原书常数。

**原书表 12.1–12.2 的读法（印刷页 281–282）**。$K=5$、双侧 $\alpha=0.05$ 时，Pocock 常数 $c_{\mathrm{Po}}=2.413$，OF 末期常数 $c_{\mathrm{OF}}(5,0.05)=2.040$；OF 的首期界值是 $2.040\sqrt5=4.56$。随着 $K$ 从 1 增到 5，Pocock 常数从 1.960 升到 2.413；OF 末期只从 1.960 升到 2.040，但首期从 1.960 升到 4.56。**这正是两种设计的性格**：Pocock 把「多看」的代价平摊到每次，OF 把代价几乎全压在早期。$K$ 越大，两者差异越明显；$K=10$ 时 Pocock 为 2.555，OF 末期为 2.087、首期为 $2.087\sqrt{10}=6.60$。

**Wang–Tsiatis 族（印刷页 282–283）**。原书用形状参数 $\gamma$ 把两类设计统一起来。第 $k$ 次分析的界值写成

$$
c_{\mathrm{WT}}(k,\alpha,\gamma)=c_{\mathrm{WT}}(K,\alpha,\gamma)\left(\frac{k}{K}\right)^{\gamma-1/2},\qquad 0\le\gamma\le\frac12 .
$$

当 $\gamma=1/2$ 时指数为 0，界值恒定，就是 Pocock；当 $\gamma=0$ 时指数为 $-1/2$，即 $c(K)\sqrt{K/k}$，就是 OF；介于两者之间则得到折中的边界。原书表 12.3 给 $\alpha=0.05$、$K=5$ 时：$\gamma=0.1$ 的末期常数为 2.068，$\gamma=0.25$ 为 2.136，$\gamma=0.4$ 为 2.267；$\gamma$ 越大，越接近 Pocock 的 2.413。**边界**：$\gamma$ 必须在揭盲前写进方案，不能看到期中数据后再挑一个「好看的 $\gamma$」。

### 12.1.4 信息累积与渐近分布

**教学补充推导**：设增量 $Y_i=Z(t_i)\sqrt{t_i}-Z(t_{i-1})\sqrt{t_{i-1}}\sim\mathrm{N}(0,t_i-t_{i-1})$ 独立（$B(t)$ 的独立增量）。于是 $Z(t_k)=\sum_{i\le k}Y_i/\sqrt{t_k}$，

$$
\mathrm{Cov}\big(Z(t_j),Z(t_k)\big)=\frac{\var(B(t_j))}{\sqrt{t_jt_k}}=\frac{t_j}{\sqrt{t_jt_k}}=\sqrt{\frac{t_j}{t_k}}.
$$

等信息的 $t_k=k/K$ 时，取 $S_k=\sum_{i\le k}\varepsilon_i$（$\varepsilon_i$ iid 标准正态），则 $Z_k=S_k/\sqrt k$，$\mathrm{Corr}(Z_j,Z_k)=\sqrt{j/k}$——这就是 `code/chapter-12.R` 与图 12.1 的模拟生成器。**边界**：该结构依赖「独立增量 + 信息按预设累积」；若中期改了样本量或入组标准，见 12.5 与第 13 章。

**原书公式 (12.3) 的完整写法**。记 $\mathcal I_k=[\mathrm{Var}(\hat\theta_k)]^{-1}$ 为第 $k$ 次分析时的 Fisher 信息，则

$$
Z(t_k)=\hat\theta_k\sqrt{\mathcal I_k}\sim\mathrm N\!\left(\theta\sqrt{\mathcal I_k},1\right),\qquad
\mathrm{Cov}\{Z(t_j),Z(t_k)\}=\sqrt{\frac{\mathcal I_j}{\mathcal I_k}}=\sqrt{\frac{t_j}{t_k}}\quad(j\le k).
$$

引入漂移参数 $\eta=\theta\sqrt{\mathcal I_K}$ 与 $W(t_k)=\sqrt{t_k}Z(t_k)$，就得到

$$
W(t_k)\sim\mathrm N(\eta t_k,t_k),\qquad \mathrm{Cov}\{W(t_j),W(t_k)\}=t_j\quad(j\le k),
$$

且 $W(t_k)-W(t_{k-1})$ 与 $W(t_1),\dots,W(t_{k-1})$ 独立。**这就是「独立增量」的全部内容**：所有边界计算、样本量公式与重复 CI 都建立在这一条上。对生存终点，$\mathcal I_k$ 由累积事件数 $D_k$ 决定，而不是入组人数 $N_k$；因此「信息分数」应按事件数算，不能按日历时间或入组数算。若把 $t$ 算错，后面所有界值都会错位。

### 12.1.5 临界常量与 12.1.6 样本量与扩充倍数

给定 $K$、$t_k$、边界形状与整体 $\alpha$，用二分法解 $c$ 使 $\Pr(\text{任一次越界}\mid H_0)=\alpha$。原书进一步把边界写成 **Lan–DeMets $\alpha$ 消耗函数**：预先指定单调递增的 $\alpha(t)$，满足 $\alpha(0)=0$、$\alpha(1)=\alpha$，再递推解出各次界值

$$
\begin{aligned}
\alpha(t_1)&=\Pr\{|Z(t_1)|\ge c_1\mid H_0\},\\
\alpha(t_k)-\alpha(t_{k-1})&=\Pr\{|Z(t_1)|<c_1,\dots,|Z(t_{k-1})|<c_{k-1},|Z(t_k)|\ge c_k\mid H_0\},\quad k=2,\dots,K.
\end{aligned}
$$

两类经典选择是

$$
\alpha_{\mathrm{Po}}(t)=\alpha\log[1+(e-1)t],\qquad
\alpha_{\mathrm{OF}}(t)=2-2\Phi\!\left(\frac{z_{\alpha/2}}{\sqrt t}\right).
$$

前者对应 Pocock 的恒定界值，后者对应 OF 的前紧后松。**关键不是公式长相，而是「按信息花 $\alpha$」**：$t=0.4$ 时 OF 型只累计花掉约 3.9% 的整体 $\alpha$，到 $t=0.8$ 才花到 56.9%，最后 20% 信息花掉剩下的 43.1%。这与「每次花 $\alpha/K$」完全不同。消耗函数一旦写进方案，中途不能改；否则等于事后换规则。

**样本量膨胀因子**：因序贯设计可能早停，为达到同样的功效，最大信息 $\mathcal I_K$ 要乘

$$
R=\frac{\mathcal I_K^{\text{seq}}}{\mathcal I^{\text{fixed}}}>1,
$$

Pocock 的 $R$ 较大，OF 较小。原书表 12.4（印刷页 290）给 $\alpha=0.05$、功效 80% 时：Pocock $K=2,3,4,5$ 分别为 1.11、1.17、1.20、1.23；OF 分别为 1.01、1.02、1.02、1.03。功效 90% 时 Pocock 为 1.10、1.15、1.18、1.21，OF 为 1.01、1.02、1.02、1.03；功效 95% 时 Pocock 为 1.09、1.14、1.17、1.19，OF 为 1.01、1.02、1.02、1.02。**教学补充**：$R$ 来自「早停会在 $H_1$ 下也提前消耗信息」，不是 $\alpha$ 校正的直接后果；方案里报的是**最大样本量** $n_{\max}=R\cdot n_{\text{fixed}}$ 与**期望样本量** $E[n]$（$H_1$ 下因早停小于 $n_{\max}$）。**边界**：报「省样本」时须说清是期望还是最大，不能把 $E[n|H_1]$ 当预算上限。

**连续型与两分类型的显式公式**（原书 12.1.6）。连续型、等分配、方差已知时，

$$
N_K=\frac{4\sigma^2(z_{\alpha/2}+z_\beta)^2}{\theta^2}\times\mathrm{IF};
$$

两分类型、有效率 $p_1,p_2$、差值 $\theta=p_1-p_2$ 时，

$$
N_K=\frac{2(z_{\alpha/2}+z_\beta)^2}{\theta^2}\big[p_1(1-p_1)+p_2(1-p_2)\big]\times\mathrm{IF}.
$$

两式都是「固定设计样本量 × IF」，区别只在方差项。**常见错误**：把 IF 当成 $\alpha$ 校正因子乘到界值上；IF 乘的是**样本量/信息量**，界值由 $\alpha$ 消耗函数另行决定，两者不能混用。

### 12.1.7 无效性停止（futility）

除了疗效边界，还可设**无效性边界**：若期中趋势已不可能最终阳性，提前停。分两种：

- **绑定（binding）**：方案规定「必须」在越过无效边界时停；因为它会**减少**拒绝 $H_0$ 的机会，校准 $\alpha$ 时可把它算进去（界值可略松）。
- **非绑定（non-binding）**：无效边界只是建议，研究者可因安全性等理由继续；此时**不能**把「停」计入 $\alpha$ 校准，疗效界值须按「从不因无效而停」校准，故更保守。

> **领域共识**：监管多偏好非绑定无效性边界——它把「$\alpha$ 承诺」与「临床判断」解耦；若用绑定边界，必须在方案里写死不可偏离。**边界**：无效性停止**不保护** $\alpha$ 膨胀，它只省 $H_0$ 下的样本；保护 $\alpha$ 的永远是疗效边界。

**原书的构造算法（印刷页 290–291）**。有效性边界与无效性边界要同时校准，使 $\alpha$ 和 $\beta$ 都按信息分数逐步耗尽。记第 $k$ 次分析的有效性界为 $u_k$、无效性界为 $l_k$，预先给定 $\alpha(t)$ 与 $\beta(t)$，并猜一个漂移参数 $\eta$：

1. 第 1 次分析解
$$
\alpha(t_1)=\Pr\{Z(t_1)\ge u_1\mid H_0\},\qquad
\beta(t_1)=\Pr\{Z(t_1)\le l_1\mid H_1\};
$$
2. 对 $k=2,\dots,K$，解
$$
\begin{aligned}
\alpha(t_k)-\alpha(t_{k-1})&=\Pr\{l_1<Z(t_1)<u_1,\dots,l_{k-1}<Z(t_{k-1})<u_{k-1},Z(t_k)\ge u_k\mid H_0\},\\
\beta(t_k)-\beta(t_{k-1})&=\Pr\{l_1<Z(t_1)<u_1,\dots,l_{k-1}<Z(t_{k-1})<u_{k-1},Z(t_k)\le l_k\mid H_1\};
\end{aligned}
$$
3. 调整 $\eta$ 重做 1–2，直到末期 $l_K=u_K$——两条边界在试验结束时交于一点，保证最终一定得到一个「有效」或「无效」的结论，而不是悬而未决。

> **教学补充**：最后一条「$l_K=u_K$」是原书设计的关键。若两线在末期仍分开，落在 $l_K<Z_K<u_K$ 的结果既不能拒绝也不能接受，试验花了钱却没有结论。实际方案里也可以让两线在末期非常接近，但不能留出很宽的「灰带」。

### 12.1.8 重复置信区间

序贯试验在每个信息分数都可报一个**重复置信区间**（repeated CI）：其覆盖率是**整体** $(1-\alpha)$ 意义下的（任意时点、任意次看都成立），构造需与序贯边界对偶。原书的写法是：第 $k$ 次分析若检验界值为 $c_k$、信息为 $\mathcal I_k$，则

$$
\left(\hat\theta_k-\frac{c_k}{\sqrt{\mathcal I_k}},\ \hat\theta_k+\frac{c_k}{\sqrt{\mathcal I_k}}\right),
$$

并满足

$$
\Pr\!\left(\hat\theta_k-\frac{c_k}{\sqrt{\mathcal I_k}}<\theta<\hat\theta_k+\frac{c_k}{\sqrt{\mathcal I_k}},\ k=1,\dots,K\right)=1-\alpha .
$$

也就是说，**所有 $K$ 个区间同时覆盖真值的概率**是 $1-\alpha$，而不是每个区间各自 95%。朴素地每次报 $\hat\theta\pm1.96\se$ 会<strong>低估</strong>不确定性（因为没校正多次看）。**教学补充**：实践上常用「按 $\alpha$ 消耗函数反解每次的名义置信水平」，或用 Jennison–Turnbull 的 RCIs；结论须与边界一致——若边界判「早停成功」，RCIs 在该时点应排除 0，否则报告自相矛盾（图 12.4）。**边界**：重复 CI 的宽度随 $t$ 变化，早期信息少时区间很宽；不能把末期区间宽度拿去评价期中结果。

## 单元二　贝叶斯设计与第一类错误率（12.2–12.3）

> **阅读层级**：主线必读（12.3 结论）；拓展选读（12.2 贝叶斯随机化试验）。原书印刷页 298–305（PDF 312–319）。

### 12.2 贝叶斯随机化试验

把第 6 章 6.11 的贝叶斯适应性随机化与期中监控结合：后验概率既驱动分配，也驱动停止。原书用一个两分类型的两臂试验说明基本框架。设试验药与标准药的反应率为 $p_1,p_2$，单边检验

$$
H_0:p_1\le p_2\quad\text{vs}\quad H_1:p_1>p_2,
$$

等分配、每组 $n/2$ 人。频率学派的样本量公式是

$$
n=\frac{2(z_\alpha+z_\beta)^2}{\delta^2}\big[p_1(1-p_1)+p_2(1-p_2)\big],\qquad \delta=p_1-p_2. \tag{12.5}
$$

贝叶斯做法给 $p_1,p_2$ 各配一个 Beta 先验 $p_k\sim\mathrm{Beta}(a_k,b_k)$。二项似然与 Beta 共轭，观测到 $y_k$ 个反应后

$$
p_k\mid y_k\sim\mathrm{Beta}(a_k+y_k,\ b_k+n/2-y_k),
$$

并计算「试验药优于标准药」的后验概率

$$
\mathrm{PoP}=\Pr(p_1>p_2\mid y_1,y_2)=\int_0^1\int_{p_2}^1 f(p_1\mid y_1)f(p_2\mid y_2)\,dp_1dp_2.
$$

若 $\mathrm{PoP}\ge c$，宣布试验药优效；否则不能宣布。阈值 $c$ 是预先设定的**后验概率阈值**，不是频率 $\alpha$。

**原书算例（印刷页 294–295）**：$\alpha=0.10$、功效 80%、$(p_1,p_2)=(0.4,0.2)$。公式 (12.5) 给 $n=90.16$，书取整为 92。取 $p_1,p_2$ 的弱信息先验 $\mathrm{Beta}(0.2,0.8)$、后验阈值 $c_T=0.9$，在 $n=92$ 下频率 Z 检验与贝叶斯规则的第一类错误率都在 10% 附近、功效都在 80% 附近（原书图 12.4）。**教学补充**：$\mathrm{Beta}(0.2,0.8)$ 的等效样本量只有 $0.2+0.8=1$，所以叫「弱信息」比「无信息」更准确；它的均值是 0.2，并不是以 0.5 为中心的均匀先验。若真实 $p_2$ 远离 0.2，这个先验会把后验往 0.2 拉，须做先验敏感性分析。

> **与第 6 章的分工**：第 6 章讲「后验概率如何驱动分配」，本章讲「后验概率如何驱动停止」。两者叠加时，$\alpha$ 风险也叠加：改分配会改变信息累积路径，多次看会膨胀 $\alpha$，必须一起模拟，不能只校准停止阈值。

### 12.3 贝叶斯设计第一类错误率

#### 12.3.1 后验阈值不是频率 $\alpha$

原书用正态单边检验点破这件事。设 $y_i\sim\mathrm N(\theta,1)$，$H_0:\theta\le0$，$H_1:\theta>0$，第 $k$ 次分析有 $n_k$ 个观测、样本均值 $\bar y_k$。OF 设计的拒绝条件是

$$
\sqrt{n_k}\,\bar y_k>c_{\mathrm{OF}}(K,\alpha)\sqrt{K/k}. \tag{12.6}
$$

若改用「$H_1$ 的后验概率大于 $1-\alpha$」作规则，在扁平先验 $f(\theta)\propto1$ 下后验是 $\theta\mid\bar y_k\sim\mathrm N(\bar y_k,1/n_k)$，拒绝条件变成

$$
\sqrt{n_k}\,\bar y_k>\Phi^{-1}(1-\alpha)=z_\alpha .
$$

比较两式：贝叶斯规则右侧是**固定的 $z_\alpha$**，没有 $c_{\mathrm{OF}}\sqrt{K/k}$ 的序贯校正。它把每次分析都当成唯一一次分析，因而**完全不处理多重检验**；$K$ 越大，实际频率 $\alpha$ 膨胀得越厉害。这就是「后验阈值 0.99 不等于频率 $\alpha=0.01$」的数学来源。

#### 12.3.2 Thall–Simon 设计：逐例看数据的极端情形

Thall 和 Simon（1994）的贝叶斯单臂二期设计把多重检验推到极限：**每观测到一个两分类型结果就做一次决策**。设 $p_E$ 为试验药反应率、$p_S$ 为标准药反应率，$\theta_U,\theta_L$ 为有效性、无效性后验概率阈值。给定数据 $y$：

1. 若 $\Pr(p_E>p_S\mid y)>\theta_U$，停止并宣布有效；
2. 若 $\Pr(p_E>p_S\mid y)<\theta_L$，停止并宣布无效；
3. 否则继续入组；
4. 到最大样本量 $N$ 时，仍按 $\Pr(p_E>p_S\mid y)>\theta_U$ 作最终判断。

原书固定 $\theta_U=0.9,\theta_L=0$（即不考虑无效性停止），用 100 万次模拟算整体第一类错误率。表 12.5（印刷页 297）给 $p_S\sim\mathrm{Beta}(a_S,b_S)$ 不同先验均值与等效样本量下的结果：等效样本量 5 时约 0.094–0.242，10 时约 0.158–0.367，50 时约 0.248–0.476，100 时约 0.272–0.510。**每一个都远大于 $1-\theta_U=0.1$**，而且先验越集中（等效样本量越大），整体第一类错误率越大。原因：先验越集中，后验概率越快越过 0.9，试验越容易在早期停在一个假阳性的方向上。

> **教学补充**：这张表是「贝叶斯阈值须校准」最直观的证据。$\theta_U=0.9$ 看起来很高，但在逐例多次看、且先验有信息时，频率假阳性率可以到 30%–50%。原书的模拟设置是教学/科研示例，不是监管模板；真实设计必须报出频率 $\alpha$ 并校准阈值。

#### 12.3.3 两分类型：用 $\alpha$ 消耗校准后验阈值

原书（Shi 和 Yin, 2018d）给出校准方法。设共做 $K$ 次分析、每次入组 $m$ 人，第 $k$ 次的后验概率为 $\mathrm{PoP}_k=\Pr(p_E>p_S\mid D_k)$，阈值为 $c_k$。若 $\mathrm{PoP}_k>c_k$ 就停止并宣布有效；否则继续。令 $p_{\mathrm{Null}}=a_S/(a_S+b_S)$ 为 $p_S$ 的先验均值，第一类错误率定义为 $p_E=p_{\mathrm{Null}}$ 时宣布有效的概率。第 $k$ 次分析消耗的错误率为

$$
\alpha_k=\sum_{y_1=0}^m\cdots\sum_{y_k=0}^m
\left[I(\mathrm{PoP}_k>c_k)\prod_{j=1}^{k-1}I(\mathrm{PoP}_j\le c_j)\prod_{i=1}^{k}f_{\mathrm{Bin}}(y_i;m,p_{\mathrm{Null}})\right], \tag{12.7}
$$

并要求 $\sum_{k=1}^K\alpha_k\le\alpha$。直接把 $c_k$ 当连续变量搜索很费事；注意到 $\mathrm{PoP}_k$ 是反应人数 $y_k$ 的增函数，可以改为搜索**反应人数阈值** $u_k$：$y_k>u_k$ 就宣布有效。于是把 $(c_1,\dots,c_K)$ 的校准转成 $(u_1,\dots,u_K)$ 的整数搜索，最小化

$$
\sum_{k=1}^K\big[\alpha_k(\mathbf U_k)-\alpha(k)\big]^2,
$$

其中 $\alpha(k)$ 是目标 $\alpha$ 消耗函数在第 $k$ 次分析的累计值。这样得到的实际消耗曲线与目标曲线最接近。

#### 12.3.4 连续型：闭式阈值

连续型、方差已知、正态先验 $\mu\sim\mathrm N(\mu_0,\sigma_0^2)$ 时，后验仍是正态：

$$
\tilde\mu=\left(\frac{\mu_0}{\sigma_0^2}+\frac{\sum_i y_i}{\sigma^2}\right)\Big/\left(\frac{1}{\sigma_0^2}+\frac{n}{\sigma^2}\right),\qquad
\tilde\sigma^2=1\Big/\left(\frac{1}{\sigma_0^2}+\frac{n}{\sigma^2}\right).
$$

检验 $H_0:\mu\le\delta$ 时，规则 $\Pr(\mu>\delta\mid y)>c$ 等价于

$$
\bar y>Q_n(c;\mu_0,\sigma_0,\sigma)=\frac{\sigma^2}{n}\left[\frac{\Phi^{-1}(c)}{\tilde\sigma}+\frac{\delta}{\tilde\sigma^2}-\frac{\mu_0}{\sigma_0^2}\right].
$$

把它与频率序贯界值 $\bar y>z_k\sigma/\sqrt n+\delta$ 对齐，可解出

$$
c_k=\Phi\!\left[\tilde\sigma\left(\frac{\sqrt n\,z_k}{\sigma}+\frac{\delta n}{\sigma^2}+\frac{\mu_0}{\sigma_0^2}\right)-\frac{\delta}{\tilde\sigma}\right].
$$

**要点**：连续型有闭式解，是因为正态-正态共轭；两分类型没有，只能数值搜索。两者共同的原则是「先选频率序贯界值 $z_k$，再反解后验阈值 $c_k$」，而不是先拍一个后验阈值再看频率 $\alpha$。

#### 12.3.5 原书案例：$N=160$、$K=4$ 的贝叶斯成组序贯

原书案例（印刷页 300–303）：最大样本量 $N=160$，$K=4$，目标整体 $\alpha=0.1$；$p_S$ 的先验全部聚在 0.2 一点，$p_E\sim\mathrm{Beta}(0.2,0.8)$；四次分析的信息分数为 $t=0.25,0.5,0.75,1$。分别用 Pocock 型与 OF 型 $\alpha$ 消耗函数校准后验阈值，得到表 12.6。几个可核对的点：

- **Pocock 型**：四次的理论阈值都约 0.958（因为 $z_k=1.730$，$\Phi(1.730)=0.958$）；数值搜索得到的阈值区间分别为 $(0.923,0.963)$、$(0.940,0.965)$、$(0.957,0.973)$、$(0.933,0.954)$。实际 $\alpha$ 消耗累计约 0.098，频率学派约 0.105。
- **OF 型**：理论阈值为 $\Phi(2.814)=0.998$、$\Phi(1.990)=0.977$、$\Phi(1.625)=0.948$、$\Phi(1.407)=0.920$，逐次下降；数值区间分别为 $(0.993,0.998)$、$(0.965,0.981)$、$(0.934,0.957)$、$(0.905,0.933)$。实际累计 $\alpha$ 约 0.090，频率学派也是 0.090。
- **含义**：贝叶斯设计可以通过「选频率序贯界值 $z_k$ → 反解后验阈值 $c_k$」完全模仿 Pocock/OF 的 $\alpha$ 消耗；阈值不是拍脑袋定的，而是从频率校准反推出来的。

> **原书问题记录**：表 12.6 的文本层把部分累计列压在一起（如 Pocock 第 3 行的累计值），本讲只引用能逐行对齐的阈值区间与累计值；其余标「待核」，不编造。

## 单元三　决策论与适应性成组序贯（12.4–12.5）

> **阅读层级**：主线必读（12.4 结论、12.5 与第 13 章的衔接）；推导选读（12.4 损失）。原书印刷页 305–312（PDF 319–326）。

### 12.4 决策论成组序贯

#### 12.4.1 损失函数：把「错判」与「多收病人」放在同一把尺上

原书（Lewis 和 Berry, 1994）把序贯决策写成损失最小化。设 $\delta=p_1-p_2$，单边检验 $H_0:\delta\le\delta_0$ 对 $H_1:\delta>0$，其中 $\delta_0$ 是「无差异区间」的上端。记 $\mathbb A$ 为接受、$\mathbb R$ 为拒绝，第一/第二类错误成本都为 $K$：

$$
\mathcal L(\delta,\mathbb A)=
\begin{cases}
0,&\delta\le\delta_0,\\
K,&\delta>\delta_0,
\end{cases}
\qquad
\mathcal L(\delta,\mathbb R)=
\begin{cases}
K,&\delta<0,\\
0,&\delta\ge0.
\end{cases}
$$

当 $0\le\delta\le\delta_0$ 时，无论接受还是拒绝都不损失——这就是「无差异区间」：药物可能有一点效、也可能没有，监管上两种结论都可接受。**教学补充**：把 $\delta_0$ 设为 0 就退化成普通的 0-1 错误损失；$\delta_0>0$ 表示「只有超过临床有意义阈值才算真有效」，这比单纯检验 $\delta=0$ 更贴近临床。

#### 12.4.2 停止与继续的期望损失

第 $j$ 组入组后，累计反应人数为 $y_{1(j)},y_{2(j)}$（每组 $s$ 人）。停止试验的总损失是「已入组病人的成本」加上「按后验选最优行动的错误损失」：

$$
\mathcal L_{\mathrm{stop}}(j,y_{1(j)},y_{2(j)})=2js+\min\{\E_j[\mathcal L(\delta,\mathbb A)],\ \E_j[\mathcal L(\delta,\mathbb R)]\}. \tag{12.8}
$$

其中 $\E_j[\mathcal L(\delta,\mathbb A)]=K\Pr(\delta>\delta_0\mid y_{1(j)},y_{2(j)})$，$\E_j[\mathcal L(\delta,\mathbb R)]=K\Pr(\delta<0\mid y_{1(j)},y_{2(j)})$，两个后验概率都可以写成 Beta 密度的积分。若继续入组，损失是

$$
\mathcal L_{\mathrm{cont}}(j,y_{1(j)},y_{2(j)})=\E\big[\mathcal L_{\mathrm{opt}}(j+1,y_{1(j)}+x_{1(j+1)},y_{2(j)}+x_{2(j+1)})\big], \tag{12.10}
$$

期望对下一组的后验预测分布取：$x_{k(j+1)}\sim\mathrm{Beta}$-二项分布，两组独立。最优决策是

$$
\mathcal L_{\mathrm{opt}}(j,\cdot)=\min\{\mathcal L_{\mathrm{stop}}(j,\cdot),\mathcal L_{\mathrm{cont}}(j,\cdot)\}. \tag{12.9}
$$

**反向推演（backward induction）**：从最后一组 $j=J$ 开始，此时只能停，算出所有 $(y_{1(J)},y_{2(J)})$ 的 $\mathcal L_{\mathrm{opt}}$；再倒推 $j=J-1,\dots,0$，用 (12.10) 算继续的期望损失，与 (12.8) 比较，决定「停」还是「继续」。**必须从后往前**，因为「继续」的价值取决于未来所有可能的最优决策；从前往后算会把未来当成已知，得到错误的边界。

> **教学补充**：当 $K$ 取「$\alpha$/$\beta$ 型 0-1 损失 + 每病人成本」时，最优规则近似于某种 $\alpha$ 消耗边界——这说明**频率边界与贝叶斯决策并非对立，而是同一优化问题的不同参数化**。**边界**：损失里的「病人成本」「错判代价」是价值判断，须临床/伦理预先定（第 6 章 6.12 同戒），不能看到结果再调。

#### 12.4.3 原书模拟：BD1–BD3 与频率设计的比较

原书设三种贝叶斯决策设计 BD1–BD3（表 12.7），参数分别为：BD1 $\delta_0=0.4$、$K=2000$、$2s=32$、最大样本量 96；BD2 $\delta_0=0.2$、$K=6000$、$2s=90$、最大样本量 450；BD3 $\delta_0=0.2$、$K=12000$、$2s=32$、最大样本量 640。表 12.8 把 BD1–BD3 与 Pocock、OF 比较，结论是：**贝叶斯设计的平均样本量更少、损失更小，同时频率第一类错误率与功效都得到控制**。例如 BD1 的贝叶斯平均样本量约 37.6（最大 96），Pocock 约 59.2；BD1 的频率 $\hat\alpha\approx0.040$、功效约 0.945。**注意**：表 12.8 的文本层数字有拼接，本讲只引用能逐列对齐的少数值，其余以「量级/方向」表述，不当作精确复现。

### 12.5 贝叶斯适应性成组序贯

#### 12.5.1 损失函数与拒绝域

Cheng 和 Shen（2005）的适应性设计允许**组数不预先固定**：只要「继续」的期望损失小于「停止」，就再收一组。设 $\delta$ 为均值差或率差，$H_0:\delta\le\delta_0$、$H_1:\delta>0$，第一/第二类错误成本为 $K_0,K_1$，每病人成本 $K_2$：

$$
\mathcal L(\delta,\mathbb A)=
\begin{cases}0,&\delta\le\delta_0\\ K_1,&\delta>\delta_0\end{cases},
\qquad
\mathcal L(\delta,\mathbb R)=
\begin{cases}K_0,&\delta\le0\\ 0,&\delta>0\end{cases}.
$$

第 $j$ 阶段停止的总成本为

$$
\mathcal L_{\mathrm{stop}}(D_j)=2K_2\sum_{i=1}^j s_i+\min\{\E_j[\mathcal L(\delta,\mathbb A)],\ \E_j[\mathcal L(\delta,\mathbb R)]\}.
$$

拒绝 $H_0$ 当且仅当 $\E_j[\mathcal L(\delta,\mathbb R)]\le\E_j[\mathcal L(\delta,\mathbb A)]$，即

$$
\mathcal R_j=\{D_j:K_0\Pr(\delta\le0\mid D_j)\le K_1\Pr(\delta\ge\delta_0\mid D_j)\}.
$$

继续的期望损失是「多收一组的成本 + 下一阶段最优决策的期望损失」，期望对 $Y_{j+1}$ 的后验预测分布 $f(y_{j+1}\mid D_j)=\int f(y_{j+1}\mid\delta)p(\delta\mid D_j)d\delta$ 取。**单步反向推演**：因为组数不固定，只需比较当前「停」与「再收一组后按最优规则停」两个值，不必从固定的 $J$ 倒推；这是它与 12.4 固定组数设计的关键差别。

#### 12.5.2 $K_0/K_1$ 与频率 $\alpha$ 的关系

当 $\delta_0=0$ 时，拒绝域化为

$$
\mathcal R_j=\left\{D_j:\Pr(\delta\le0\mid D_j)\le\frac{K_1}{K_0+K_1}\right\}.
$$

大样本下后验 $\delta\mid D_j$ 近似 $\mathrm N(\theta_j,\sigma_j^2)$，在 $\delta=0$ 下 $\Pr(\delta\le0\mid D_j)\approx\Phi(-\theta_j/\sigma_j)$，而 $\Phi(-\theta_j/\sigma_j)$ 在 $[0,1]$ 上均匀分布，于是

$$
\Pr(D_j\in\mathcal R_j\mid\delta=0)\to\Pr\left\{\Phi(-\theta_j/\sigma_j)\le\frac{K_1}{K_0+K_1}\right\}=\frac{K_1}{K_0+K_1}.
$$

要把第一类错误率控制在 $\alpha$，只需

$$
\frac{K_0}{K_1}=\frac{1-\alpha}{\alpha}.
$$

$\alpha=0.025$ 时 $K_0/K_1=39$；$\alpha=0.05$ 时 $K_0/K_1=19$（`code/chapter-12.R` 第 9 节）。**要点**：损失比不是随便拍的，它直接编码了频率 $\alpha$ 承诺；$K_0,K_1$ 应远大于每病人成本 $K_2$，否则设计会为了省钱而牺牲正确性。

#### 12.5.3 原书模拟：BA 与 Pocock/OF 的比较

原书表 12.9（印刷页 312）比较贝叶斯适应性设计（BA）与 Pocock、OF。设定 $\alpha=0.025$、目标功效 80%，真实 $\delta=1$，预期疗效差异 $\tilde\delta=0.8,1.0,1.2$。关键结论：

- **预期差异被高估**（$\tilde\delta=1.2$）：BA 的功效仍有约 0.82–0.88，而 Pocock/OF 掉到约 0.66–0.71；
- **预期差异被低估**（$\tilde\delta=0.8$）：三种设计的功效都升高，因为样本量被高估；
- **第一类错误率**：BA 约 0.013–0.022，Pocock/OF 约 0.022–0.028，BA 偏保守；
- **平均样本量**：BA 在 $H_0$ 下通常更小，因为它可以按数据提前停，而频率设计必须走到预设的最大组数。

> **教学补充**：BA 的「稳健」来自它不预设最大组数，而是用损失函数在每一步重新比较「停」与「继续」。代价是：① 需要事先定 $K_0,K_1,K_2$ 与先验；② 组数无上限在理论上要证明有界，实践中仍要设一个操作上限；③ 监管接受度取决于模拟证据与先验合理性。**边界**：不能把「无最大样本量」理解成「可以无限入组」——原书明确指出最大组数理论上仍有界。

**与第 13 章的衔接**：12.5 的「按数据决定继续/停」仍是**停止规则**，不是「按数据改样本量/改臂」。真正的中途改设计（样本量重估、改分配、加臂）会破坏 12.1.4 的信息累积结构，需要第 13 章的组合检验或条件效能方法。两条路的共同底线：**改的规则必须预先写进方案**，事后改等于无穷次看。

## 12.6 小结（教学补充表）

| 工具 | 解决什么 | 关键假设 | 代价 |
|---|---|---|---|
| Pocock 12.1.2 | 多次看仍保 $\alpha$ | 等信息、固定 $K$ | 最大样本量膨胀较大 |
| OF 12.1.3 | 早期极保守 | 同上 | 早期几乎不能停 |
| $\alpha$ 消耗 12.1.5 | 不等信息/不等间隔 | 独立增量 | 须数值校准 |
| 无效性边界 12.1.7 | $H_0$ 下省人 | 绑定/非绑定声明 | 非绑定更保守 |
| 重复 CI 12.1.8 | 各时点可报区间 | 与边界对偶 | 朴素 CI 会错 |
| 贝叶斯/决策论 12.2–12.4 | 可解释停止量 | 先验 + 损失 | 须补报频率 $\alpha$ |
| 适应性 12.5 | 中期改设计 | 预先规则 | 见第 13 章 |

> **作者观点**（承前言）：不偏倚频率或贝叶斯学派——按试验的监管承诺选边界，按可解释性选停止量，两者都要靠事前模拟把错误率钉住。

---

## 交互演示：图 12.1　Pocock vs O'Brien–Fleming 边界

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 12.1　两类序贯边界随信息分数 $t_k$ 的形状</p>
    <p class="viz-sub">调期中次数 $K$ 与整体 $\alpha$，浏览器用独立增量模拟二分校准两条边界的常数。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c12-K">期中次数 K <output id="c12-K-out">5</output></label>
        <input type="range" id="c12-K" min="2" max="8" step="1" value="5">
      </div>
      <div class="ctl">
        <label for="c12-a">整体 alpha <output id="c12-a-out">0.05</output></label>
        <input type="range" id="c12-a" min="0.01" max="0.10" step="0.01" value="0.05">
      </div>
    </div>
    <div id="c12-fig1"></div>
    <div class="viz-readout" id="c12-readout1"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Pocock</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>O'Brien-Fleming</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>朴素 1.96</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c12-fig1");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var KIn = document.getElementById("c12-K"), aIn = document.getElementById("c12-a"),
        out = document.getElementById("c12-readout1"), cache = {};
    // 任一次越界概率：Z_k = S_k/sqrt(k)，S_k 为标准正态增量之和
    function alphaOf(c, K, shape, R) {
      var rng = C.mulberry32(12345 + K * 1000 + Math.round(shape));
      var hit = 0;
      for (var r = 0; r < R; r++) {
        var S = 0, stop = false;
        for (var k = 1; k <= K; k++) {
          S += C.rnorm(rng);
          var Z = S / Math.sqrt(k);
          var b = shape === 0 ? c : c * Math.sqrt(K / k);  // 0=Pocock, 1=OF
          if (Math.abs(Z) > b) { stop = true; break; }
        }
        if (stop) hit++;
      }
      return hit / R;
    }
    function calibrate(K, target, shape) {
      var key = K + "_" + target + "_" + shape;
      if (cache[key]) return cache[key];
      var lo = 1.0, hi = 5.0, R = 4000;
      for (var it = 0; it < 22; it++) {
        var mid = (lo + hi) / 2;
        if (alphaOf(mid, K, shape, R) > target) lo = mid; else hi = mid;
      }
      var c = (lo + hi) / 2, a = alphaOf(c, K, shape, 12000);
      cache[key] = { c: c, a: a };
      return cache[key];
    }
    function draw() {
      var K = +KIn.value, al = +aIn.value;
      document.getElementById("c12-K-out").textContent = K;
      document.getElementById("c12-a-out").textContent = C.fmt(al, 2);
      var cp = calibrate(K, al, 0), co = calibrate(K, al, 1);
      var pP = [], pO = [], pN = [];
      for (var k = 1; k <= K; k++) {
        var t = k / K;
        pP.push([t, cp.c]); pO.push([t, co.c * Math.sqrt(K / k)]); pN.push([t, 1.96]);
      }
      var ymax = Math.max(6, co.c * Math.sqrt(K) * 1.05);
      var chart = new C.Chart(host, { height: 300, xDomain: [0, 1], yDomain: [0, ymax],
        xLabel: "信息分数 t_k", yLabel: "|Z| 临界界值", xTicks: 5, yTicks: 6,
        xFormat: function (v) { return C.fmt(v, 2); }, yFormat: function (v) { return C.fmt(v, 1); } });
      chart.setScales([0, 1], [0, ymax]).axes();
      chart.line(pN, { color: "var(--ink-3)", width: 1.6, dash: "3 3" });
      chart.line(pP, { color: "var(--series-1)", width: 2.4 });
      chart.line(pO, { color: "var(--series-2)", width: 2.4 });
      chart.dots(pP, { color: "var(--series-1)", r: 4 });
      chart.dots(pO, { color: "var(--series-2)", r: 4 });
      out.innerHTML = "<p><strong>$K=" + K + ",\\ \\alpha=" + C.fmt(al, 2) + "$</strong>：模拟校准得 Pocock $c_P=" + C.fmt(cp.c, 3) + "$（实测 $\\alpha=" + C.fmt(cp.a, 3) + "$），OF $c_{\\mathrm{OF}}=" + C.fmt(co.c, 3) + "$（末期界值 " + C.fmt(co.c, 3) + "，实测 $\\alpha=" + C.fmt(co.a, 3) + "$）。</p>" +
        "<p>OF 在 $t=1/K$ 的界值是 $c\\sqrt{K}=" + C.fmt(co.c * Math.sqrt(K), 2) + "$，早期几乎不可能停；Pocock 全程 " + C.fmt(cp.c, 2) + "，早期较易停但末期界值更高、最大样本量膨胀更大。灰虚线 1.96 是<strong>只该用一次</strong>的固定设计界值；拿它看 $K$ 次会膨胀（图 12.2）。</p>" +
        "<p>把 $K$ 拉到 8：两条常数都变大，OF 的首期界值更夸张。校准用固定种子与 4000/12000 次模拟，故末位小数有 Monte Carlo 误差；正式方案须用更大 $R$ 或数值积分。</p>";
    }
    KIn.oninput = aIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 $K=5,\alpha=0.05$，先猜 Pocock 常数是否大于 1.96、OF 末期界值是否接近 2。(2) 把 $K$ 拉到 2，看 Pocock 常数是否降到约 2.18。(3) 把 $\alpha$ 收到 0.01，看两条边界是否整体抬高。

**最后解释**：边界形状是「早停机会」与「末期严格度」的交换；两者都由同一个整体 $\alpha$ 校准出来。

## 交互演示：图 12.2　用 1.96 反复看，$\alpha$ 膨胀多快

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 12.2　朴素界值 $c$ 下的整体第一类错误率</p>
    <p class="viz-sub">调看数据的次数 $K$ 与固定界值 $c$，模拟「任一次越界」的概率。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c12-K2">看数据次数 K <output id="c12-K2-out">5</output></label>
        <input type="range" id="c12-K2" min="1" max="12" step="1" value="5">
      </div>
      <div class="ctl">
        <label for="c12-c2">固定界值 c <output id="c12-c2-out">1.96</output></label>
        <input type="range" id="c12-c2" min="1.64" max="3.2" step="0.02" value="1.96">
      </div>
    </div>
    <div id="c12-fig2"></div>
    <div class="viz-readout" id="c12-readout2"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c12-fig2");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var KIn = document.getElementById("c12-K2"), cIn = document.getElementById("c12-c2"),
        out = document.getElementById("c12-readout2");
    function alphaNaive(c, K, R) {
      var rng = C.mulberry32(777 + K), hit = 0;
      for (var r = 0; r < R; r++) {
        var S = 0, stop = false;
        for (var k = 1; k <= K; k++) {
          S += C.rnorm(rng);
          if (Math.abs(S / Math.sqrt(k)) > c) { stop = true; break; }
        }
        if (stop) hit++;
      }
      return hit / R;
    }
    function draw() {
      var K = +KIn.value, c = +cIn.value;
      document.getElementById("c12-K2-out").textContent = K;
      document.getElementById("c12-c2-out").textContent = C.fmt(c, 2);
      var pts = [];
      for (var k = 1; k <= 12; k++) pts.push([k, alphaNaive(c, k, 6000)]);
      var aK = pts[K - 1][1], a2 = pts[1][1], aInd = 1 - Math.pow(1 - 2 * (1 - C.pnorm(c)), K);
      var chart = new C.Chart(host, { height: 290, xDomain: [1, 12], yDomain: [0, 0.5],
        xLabel: "看数据次数 K", yLabel: "整体 alpha", xTicks: 6, yTicks: 5,
        xFormat: function (v) { return String(Math.round(v)); }, yFormat: function (v) { return C.fmt(v, 2); } });
      chart.setScales([1, 12], [0, 0.5]).axes();
      chart.hline(0.05, { color: "var(--ink-3)", dash: "3 3", label: "0.05" });
      chart.line(pts, { color: "var(--series-1)", width: 2.4 });
      chart.dots(pts, { color: "var(--series-1)", r: 3.5 });
      chart.line([[1, aInd], [12, aInd]], { color: "var(--series-2)", width: 1.5, dash: "4 3" });
      out.innerHTML = "<p><strong>$K=" + K + ",\\ c=" + C.fmt(c, 2) + "$</strong>：单次名义 $\\alpha_1=2[1-\\Phi(c)]=" + C.fmt(2 * (1 - C.pnorm(c)), 4) + "$；整体 $\\alpha_K=" + C.fmt(aK, 3) + "$（$K=2$ 时 " + C.fmt(a2, 3) + "）。</p>" +
        "<p>橙虚线是「若 $K$ 次独立检验」的 $1-(1-\\alpha_1)^K$ 参照；蓝线更低，因为 $Z_j,Z_k$ 正相关（$\\rho=\\sqrt{j/k}$），但<strong>仍远超 0.05</strong>。把 $K$ 拉到 12 看膨胀到多大；把 $c$ 拉到 2.5，$\\alpha_K$ 降下来——这正是图 12.1 校准常数的意义。</p>";
    }
    KIn.oninput = cIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 $K=5,c=1.96$，先猜整体 $\alpha$ 约多少。(2) 把 $K$ 拉到 2，验证讲义的「约 0.083」。(3) 把 $c$ 拉到 2.5，看 $K=5$ 时是否回落到 0.05 附近。

**最后解释**：膨胀来自「并集概率」，相关性只缓和而不消除；这是整章存在的理由。

## 交互演示：图 12.3　$\alpha$ 消耗函数

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 12.3　按信息分数「花掉」$\alpha$</p>
    <p class="viz-sub">看 OF 型与 Pocock 型消耗函数的差别，以及不等间隔期中分析该花多少。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c12-a3">整体 alpha <output id="c12-a3-out">0.05</output></label>
        <input type="range" id="c12-a3" min="0.01" max="0.10" step="0.01" value="0.05">
      </div>
      <div class="ctl">
        <label for="c12-t3">当前信息分数 t <output id="c12-t3-out">0.40</output></label>
        <input type="range" id="c12-t3" min="0.05" max="1" step="0.01" value="0.4">
      </div>
    </div>
    <div id="c12-fig3"></div>
    <div class="viz-readout" id="c12-readout3"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>OF 型</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>近似 Pocock 型</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>线性</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c12-fig3");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var aIn = document.getElementById("c12-a3"), tIn = document.getElementById("c12-t3"),
        out = document.getElementById("c12-readout3");
    function draw() {
      var al = +aIn.value, t = +tIn.value, z = C.qnorm(1 - al / 2);
      document.getElementById("c12-a3-out").textContent = C.fmt(al, 2);
      document.getElementById("c12-t3-out").textContent = C.fmt(t, 2);
      function spendOF(u) { return 2 * (1 - C.pnorm(z / Math.sqrt(u))); }
      function spendP(u) { return al * Math.log(1 + (Math.E - 1) * u); }
      var pO = [], pP = [], pL = [];
      for (var j = 0; j <= 100; j++) {
        var u = 0.01 + 0.99 * j / 100;
        pO.push([u, spendOF(u)]); pP.push([u, spendP(u)]); pL.push([u, al * u]);
      }
      var chart = new C.Chart(host, { height: 290, xDomain: [0, 1], yDomain: [0, 1],
        xLabel: "信息分数 t", yLabel: "累计已花 alpha / alpha", xTicks: 5, yTicks: 5,
        xFormat: function (v) { return C.fmt(v, 2); }, yFormat: function (v) { return C.pct(v, 0); } });
      chart.setScales([0, 1], [0, 1]).axes();
      chart.line(pL, { color: "var(--ink-3)", width: 1.5, dash: "3 3" });
      chart.line(pP, { color: "var(--series-1)", width: 2.2 });
      chart.line(pO, { color: "var(--series-2)", width: 2.4 });
      chart.vline(t, { color: "var(--accent)", dash: "3 3" });
      out.innerHTML = "<p><strong>$\\alpha=" + C.fmt(al, 2) + ",\\ t=" + C.fmt(t, 2) + "$</strong>（纵轴为累计消耗占整体 $\\alpha$ 的比例）。</p>" +
        "<p>OF 型 $\\alpha_{\\mathrm{OF}}(t)=2[1-\\Phi(z_{1-\\alpha/2}/\\sqrt t)]$ 在 $t=" + C.fmt(t, 2) + "$ 只花 " + C.pct(spendOF(t) / al, 1) + "；Pocock 型（对数近似）花 " + C.pct(spendP(t) / al, 1) + "；线性花 " + C.pct(t, 1) + "。</p>" +
        "<p>关键：<strong>按信息花 $\\alpha$，不按次数花</strong>。若期中分析不等间隔（如 $t=0.2,0.5,1$），直接用消耗函数就能给出各次名义界值，不必重新枚举 $K$。把 $t$ 拉到 0.05：OF 几乎不花 $\\alpha$（首次界值极高），与图 12.1 的保守首期一致。</p>";
    }
    aIn.oninput = tIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 $t=0.4$，先猜 OF 型累计花了不到还是超过 40% 的 $\alpha$。(2) 把 $t$ 拉到 0.05，看 OF 曲线是否几乎贴 0。(3) 把 $\alpha$ 收到 0.01，看消耗比例是否变化（应几乎不变）。

**最后解释**：消耗函数把「不等间隔看数据」变成可计算的界值，是 12.1.5 的实用形式。

## 交互演示：图 12.4　重复置信区间与无效性边界

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 12.4　期中 $Z$ 落在疗效 / 继续 / 无效哪个区</p>
    <p class="viz-sub">调观察 $Z$ 与信息分数，看疗效边界、无效边界与朴素 CI / 重复 CI 的差别。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c12-z4">期中 Z(t) <output id="c12-z4-out">1.20</output></label>
        <input type="range" id="c12-z4" min="-2" max="5" step="0.05" value="1.2">
      </div>
      <div class="ctl">
        <label for="c12-t4">信息分数 t <output id="c12-t4-out">0.50</output></label>
        <input type="range" id="c12-t4" min="0.1" max="1" step="0.05" value="0.5">
      </div>
      <div class="ctl">
        <label for="c12-K4">总期中次数 K <output id="c12-K4-out">5</output></label>
        <input type="range" id="c12-K4" min="2" max="8" step="1" value="5">
      </div>
    </div>
    <div id="c12-fig4"></div>
    <div class="viz-readout" id="c12-readout4"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c12-fig4");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var zIn = document.getElementById("c12-z4"), tIn = document.getElementById("c12-t4"),
        KIn = document.getElementById("c12-K4"), out = document.getElementById("c12-readout4");
    function draw() {
      var Z = +zIn.value, t = +tIn.value, K = +KIn.value;
      document.getElementById("c12-z4-out").textContent = C.fmt(Z, 2);
      document.getElementById("c12-t4-out").textContent = C.fmt(t, 2);
      document.getElementById("c12-K4-out").textContent = K;
      // 教学 OF 边界：c 用 K=5 的 2.04 作示意，随 K 略调
      var c = 2.04 * Math.sqrt(5 / K);
      var eff = c / Math.sqrt(t);
      var fut = -0.5;   // 教学非绑定无效性界值（Z 尺度）
      var dec = Z >= eff ? "疗效早停" : (Z <= fut ? "无效性考虑停止（非绑定）" : "继续");
      // 朴素 95% CI 与按消耗函数加宽的重复 CI（Z 尺度）
      var zNaive = 1.96, zRep = C.qnorm(1 - (0.05 * (1 - Math.exp(-3 * t))) / 2);
      var chart = new C.Chart(host, { height: 280, xDomain: [-4, 8], yDomain: [0, 3],
        xLabel: "Z(t)", yLabel: "", xTicks: 6, yTicks: 3,
        xFormat: function (v) { return C.fmt(v, 1); }, yFormat: function () { return ""; } });
      chart.setScales([-4, 8], [0, 3]).axes();
      chart.rect(eff, 0.2, 8 - eff, 2.6, { color: "var(--series-3)", opacity: 0.18 });
      chart.rect(-4, 0.2, fut + 4, 2.6, { color: "var(--series-2)", opacity: 0.18 });
      chart.vline(eff, { color: "var(--series-3)", width: 2, label: "疗效界值" });
      chart.vline(fut, { color: "var(--series-2)", width: 2, dash: "4 3", label: "无效界值" });
      chart.line([[Z - zNaive, 1.1], [Z + zNaive, 1.1]], { color: "var(--series-1)", width: 2.4 });
      chart.line([[Z - zRep, 2.0], [Z + zRep, 2.0]], { color: "var(--accent)", width: 2.8 });
      chart.dots([[Z, 1.1]], { color: "var(--series-1)", r: 5 });
      chart.dots([[Z, 2.0]], { color: "var(--accent)", r: 5 });
      chart.label(Z, 0.75, "朴素 95% CI", { anchor: "middle" });
      chart.label(Z, 2.4, "重复 CI（示意）", { anchor: "middle" });
      out.innerHTML = "<p><strong>$Z(t)=" + C.fmt(Z, 2) + ",\\ t=" + C.fmt(t, 2) + ",\\ K=" + K + "$</strong>：OF 型疗效界值 $c/\\sqrt t=" + C.fmt(eff, 2) + "$，无效界值 " + C.fmt(fut, 2) + "（非绑定）→ <strong>" + dec + "</strong>。</p>" +
        "<p>朴素 CI 半宽 $1.96$；重复 CI 半宽 " + C.fmt(zRep, 2) + "（按 $\\alpha$ 消耗加宽的教学示意）。在 $t<1$ 时用朴素 CI 会<strong>低估</strong>不确定性：本例朴素 CI 下界 " + C.fmt(Z - 1.96, 2) + " 与重复 CI 下界 " + C.fmt(Z - zRep, 2) + " 对「是否排除 0」可能给出不同印象。</p>" +
        "<p>把 $t$ 拉小：疗效界值 $c/\\sqrt t$ 迅速抬高（早期极难停），无效界值不动——非绑定无效边界<strong>不参与 $\\alpha$ 校准</strong>，故疗效界值按「从不因无效而停」保持保守。把 $Z$ 拉过界值看判定切换。</p>";
    }
    zIn.oninput = tIn.oninput = KIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 $Z=1.2,t=0.5$，先猜疗效界值约多大（提示：$2.04/\sqrt{0.5}\approx2.89$）。(2) 把 $Z$ 拉到 3.2，看是否触发疗效早停。(3) 把 $t$ 拉到 0.1，看界值是否抬到 6 以上、重复 CI 是否更宽。

**最后解释**：序贯边界、无效性规则与重复 CI 必须成套；单拿朴素 95% CI 报期中结论，会与边界自相矛盾并低估不确定性。

## 案例

**教学构造，非原书数据**：某确证性三期，第 11 章固定设计给 $n=400$（双侧 $\alpha=0.05$、功效 0.80、$\delta/\sigma=0.2$）。方案想加 4 次期中分析（$K=5$，等信息 $t_k=0.2,0.4,0.6,0.8,1$）。

1. **若不改边界**：每次用 $|Z|>1.96$ → 图 12.2 与 `code/chapter-12.R` 第 1 节给整体 $\alpha\approx0.14$，监管不可接受。
2. **Pocock**：模拟校准 $c_P\approx2.41$（$K=5$，图 12.1），每次界值恒定；最大信息需乘膨胀因子约 1.2 → $n_{\max}\approx480$。早期较易停，$H_1$ 下 $E[n]$ 明显小于 480。
3. **O'Brien–Fleming**：末期界值约 2.04、首期 $2.04\sqrt5\approx4.56$；膨胀因子约 1.03 → $n_{\max}\approx412$。早期几乎不可能宣布成功，但最大样本量几乎不增。
4. **不等间隔**：若因事件数累积不均实际 $t=0.15,0.45,1$，用图 12.3 的 OF 型消耗函数 $\alpha(t)=2[1-\Phi(1.96/\sqrt t)]$ 给各次名义界值，不必重新枚举。
5. **无效性边界**：加非绑定 $Z<-0.5$ 的建议性无效停；因非绑定，疗效界值仍按「从不因无效而停」校准（12.1.7）。
6. **报告**：最终报最大样本量 $n_{\max}$、期望样本量 $E[n|H_1]$、各次界值、重复 CI（图 12.4），并说明 $\alpha$ 用模拟/数值积分校准。**边界**：若中期想按数据加大样本量（12.5），须改用第 13 章组合检验或重算 $\alpha$ 消耗；本例假设 $K,t_k$ 全程冻结。

**判断**：OF 更适合「怕早期假阳性、想少膨胀样本量」的确证性三期；Pocock 更适合「伦理上想尽早停」的场景。两者都是**固定边界**；一旦允许改设计，就进入第 13 章。

## 原书例题精讲

> 以下例题对应原书 12.1–12.5 的表格与算例。原书没有编号例题，这里按主题重编；凡数值来自原书表格的，标注印刷页；凡用 R 复算的，标注 `code/chapter-12.R` 的节号。

<div class="box">
<div class="ex-num">例题 12.1　读表：K=5 时 Pocock 与 OF 的界值</div>
<p>查原书表 12.1、12.2（印刷页 281–282），写出 $K=5$、双侧 $\alpha=0.05$ 时两种设计的末期界值与 OF 的首期界值，并解释两者「性格」差异。</p>
<details><summary>展开答案</summary>
<div><p>Pocock $c_{\mathrm{Po}}=2.413$，五次分析都用 2.413；OF 末期 $c_{\mathrm{OF}}(5,0.05)=2.040$，首期为 $2.040\sqrt5=4.56$，逐次为 $4.56,3.23,2.63,2.28,2.04$。Pocock 把「多看」的代价平摊到每次，早期较易停但末期界值比 OF 高；OF 把代价压在早期，首期几乎不可能停，末期几乎回到固定设计的 1.96。**读法**：选哪种不是数学问题，而是「早期假阳性代价」与「早期停不下来的伦理/资源代价」的权衡。</p></div>
</details>
</div>

<div class="box">
<div class="ex-num">例题 12.2　样本量膨胀：固定设计 400 人</div>
<p>第 11 章固定设计给 $n=400$（双侧 $\alpha=0.05$、功效 80%）。查原书表 12.4，分别算 Pocock、OF、$K=5$ 的最大样本量。</p>
<details><summary>展开答案</summary>
<div><p>表 12.4：Pocock $K=5$、功效 80% 的 IF 为 1.23；OF 为 1.03。故 $n_{\max}=400\times1.23=492$（Pocock），$400\times1.03=412$（OF）。若 $K=2$，Pocock 1.11→444，OF 1.01→404。**注意**：492/412 是**最大**样本量，不是期望；$H_1$ 下因早停，$E[n]$ 小于 $n_{\max}$。方案预算必须按 $n_{\max}$ 准备，不能按 $E[n]$ 准备。</p></div>
</details>
</div>

<div class="box">
<div class="ex-num">例题 12.3　Holm 与 Hochberg 的手算</div>
<p>$K=4$、$\alpha=0.05$，$p=(0.001,0.020,0.030,0.040)$。分别用 Holm 与 Hochberg 判断拒绝哪些假设。</p>
<details><summary>展开答案</summary>
<div><p>升序 $p_{(1)}=0.001,p_{(2)}=0.020,p_{(3)}=0.030,p_{(4)}=0.040$。Holm：第 1 步 $0.001<0.05/4=0.0125$ 拒绝；第 2 步 $0.020>0.05/3=0.0167$ 停止，接受后三个。Hochberg：第 1 步 $p_{(4)}=0.040<0.05$，拒绝全部四个。**结论**：同一组 $p$ 值，Hochberg 更「敢」，但它依赖检验间的正相关结构；Holm 更稳健。两者都不能用于成组序贯，因为都需要同时拿到四个 $p$ 值。</p></div>
</details>
</div>

<div class="box">
<div class="ex-num">例题 12.4　贝叶斯随机化试验的样本量</div>
<p>$\alpha=0.10$（单边）、功效 0.80、$p_1=0.4,p_2=0.2$。用公式 (12.5) 算 $n$，并用精确枚举核对 $n=92$ 的实际 $\alpha$ 与功效。</p>
<details><summary>展开答案</summary>
<div><p>$z_{0.10}=1.2816$、$z_{0.20}=0.8416$，$\delta=0.2$。$n=2(1.2816+0.8416)^2/0.04\times(0.24+0.16)=90.16$，书取 92。`code/chapter-12.R` 第 8 节对 $n=92$（每组 46）做精确枚举：$\alpha=0.1054$、功效 $=0.8088$。**读法**：公式给的是近似值，取整后实际 $\alpha$ 可能略超 0.10；确证性试验若严格要求 $\alpha\le0.10$，应把 $n$ 再加一点或改用精确设计，而不是机械按公式取整。</p></div>
</details>
</div>

<div class="box">
<div class="ex-num">例题 12.5　Thall–Simon 表 12.5 的读法</div>
<p>$p_S\sim\mathrm{Beta}(30,70)$、$\theta_U=0.9$、$\theta_L=0$，$p_E$ 与 $p_S$ 先验均值相同但等效样本量为 1。解释表 12.5 中「先验均值 0.3、先验样本量 100」对应的整体第一类错误率 0.324，并说明为什么远大于 0.1。</p>
<details><summary>展开答案</summary>
<div><p>$\mathrm{Beta}(30,70)$ 的均值为 $30/100=0.3$、等效样本量 100，正是表中「先验均值 0.3、先验样本量 100」那一格，整体第一类错误率为 0.324。原因：① 试验每观测一例就看一次后验概率，最多可看 $N$ 次，多重检验使假阳性累积；② $p_S$ 的先验很集中（等效 100 例），后验很快被拉向 0.3，若真实 $p_E=p_S=0.3$，早期数据稍有波动就可能让 $\Pr(p_E>p_S\mid y)$ 越过 0.9；③ $\theta_U=0.9$ 是后验阈值，不是频率 $\alpha$，不能把 0.1 直接当整体错误率。**结论**：必须模拟校准，或按 12.3.3 用 $\alpha$ 消耗函数反解阈值。</p></div>
</details>
</div>

<div class="box">
<div class="ex-num">例题 12.6　表 12.6 的理论阈值</div>
<p>原书表 12.6 给 OF 型四次分析的 $z_k=2.814,1.990,1.625,1.407$，并说理论后验阈值为 0.998、0.977、0.948、0.920。验证这四个数，并解释为什么阈值递减。</p>
<details><summary>展开答案</summary>
<div><p>$\Phi(2.814)=0.9975\approx0.998$，$\Phi(1.990)=0.9767\approx0.977$，$\Phi(1.625)=0.9479\approx0.948$，$\Phi(1.407)=0.9203\approx0.920$（`code/chapter-12.R` 第 6 节）。阈值递减对应 OF 界值的递减：早期 $z_k$ 大（信息少、界值高），反解出的后验阈值也高；后期 $z_k$ 小，阈值降低。Pocock 型四次 $z_k$ 恒为 1.730，故阈值恒为 $\Phi(1.730)=0.958$。**读法**：贝叶斯阈值不是独立设定的，而是频率序贯界值的「后验翻译」。</p></div>
</details>
</div>

<div class="box">
<div class="ex-num">例题 12.7　损失比与频率 $\alpha$</div>
<p>某贝叶斯适应性设计取 $\alpha=0.025$，并用损失函数 $K_0,K_1$。求 $K_0/K_1$；若把 $\alpha$ 改成 0.05，损失比应如何变？</p>
<details><summary>展开答案</summary>
<div><p>由 12.5.2，$K_0/K_1=(1-\alpha)/\alpha$。$\alpha=0.025$ 时 $K_0/K_1=0.975/0.025=39$；$\alpha=0.05$ 时 $=0.95/0.05=19$（`code/chapter-12.R` 第 9 节）。$\alpha$ 越严，$K_0$ 相对 $K_1$ 越大——第一类错误（把无效药判有效）被赋予更高代价。**边界**：这个关系建立在大样本正态后验近似上；小样本或强信息先验下，实际频率 $\alpha$ 仍须模拟核对，不能只靠 39/19 这两个数。</p></div>
</details>
</div>

## 练习

<div class="exercise">
<div class="ex-num">练习 12.1　概念：为什么多看会膨胀 $\alpha$</div>
<p>写出 $\alpha_K$ 的并集表达式，并说明为什么相关性只缓和、不消除膨胀。</p>
<details><summary>展开答案</summary>
<div><p>$\alpha_K=\Pr(\cup_{k=1}^K\{|Z_k|>c\}\mid H_0)\ge\Pr(|Z_K|>c)=\alpha$，并集概率随 $K$ 单调不减。$Z_j,Z_k$ 正相关（$\rho=\sqrt{t_j/t_k}$）使各事件高度重叠，故 $\alpha_K$ 小于独立情形的 $1-(1-\alpha_1)^K$；但重叠不完全（尤其早期与末期），并集仍严格大于单次。$K=2,c=1.96$ 时约 0.083（图 12.2 / 脚本第 1 节）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.2　推导：信息分数与协方差</div>
<p>由 $Z(t)=B(t)/\sqrt t$、$B$ 为 Brownian 运动，推导 $\mathrm{Cov}(Z(t_j),Z(t_k))=\sqrt{t_j/t_k}$（$j\le k$）。</p>
<details><summary>展开答案</summary>
<div><p>$\mathrm{Cov}(B(t_j),B(t_k))=\min(t_j,t_k)=t_j$。故 $\mathrm{Cov}(Z(t_j),Z(t_k))=\frac{t_j}{\sqrt{t_j}\sqrt{t_k}}=\sqrt{t_j/t_k}$。等信息 $t_k=k/K$ 时 $\mathrm{Corr}(Z_j,Z_k)=\sqrt{j/k}$；模拟用 $S_k=\sum_{i\le k}\varepsilon_i$、$Z_k=S_k/\sqrt k$ 复现此结构（12.1.4）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.3　推导：OF 界值的 Brownian 解释</div>
<p>说明 $Z(t_k)>c/\sqrt{t_k}$ 为什么等价于「Brownian 路径越过一条水平线」。</p>
<details><summary>展开答案</summary>
<div><p>$Z(t_k)=B(t_k)/\sqrt{t_k}$，故 $Z(t_k)>c/\sqrt{t_k}\iff B(t_k)>c$。$B(t)$ 的独立增量使「累积得分 $B(t)$ 首达 $c$」成为经典首达问题；信息少时 $B(t)$ 波动幅度 $\sqrt t$ 小，很难越过固定 $c$，故 OF 早期界值在 $Z$ 尺度上极高（$c/\sqrt t$），末期回到 $c\approx2.04$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.4　数值/代码：$K=2$ 的朴素 $\alpha$</div>
<p>用独立增量模拟 $K=2,c=1.96$ 的整体 $\alpha$，并与独立参照 $1-0.95^2=0.0975$ 比较。</p>
<details><summary>展开答案</summary>
<div><p>模拟给约 0.083（脚本第 1 节），低于独立参照 0.0975，因为 $\mathrm{Corr}(Z_1,Z_2)=\sqrt{1/2}=0.707$ 让两次越界事件大量重叠。$K=5$ 约 0.14、$K=10$ 约 0.19。<strong>仍远超 0.05</strong>，故必须校准界值。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.5　推导：$\alpha$ 消耗函数</div>
<p>写出 OF 型 $\alpha(t)=2[1-\Phi(z_{1-\alpha/2}/\sqrt t)]$，验证 $\alpha(1)=\alpha$、$\alpha(t)\to0$（$t\to0$），并说明为何按信息而非按次数花。</p>
<details><summary>展开答案</summary>
<div><p>$t=1$ 时 $2[1-\Phi(z_{1-\alpha/2})]=\alpha$；$t\to0$ 时 $z/\sqrt t\to\infty$，$\Phi\to1$，故 $\alpha(t)\to0$。它满足 $\alpha(0)=0,\alpha(1)=\alpha$ 且单调，可给**任意**信息分数 $t$ 直接算累计消耗；期中分析不等间隔时按 $t$ 查表即可，不必强求等次数/等信息（图 12.3）。按次数花会在不等信息时错配界值。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.6　反例与边界：绑定无效性边界</div>
<p>方案写「$Z<-0.5$ 必须停」并把它计入 $\alpha$ 校准，但研究者因安全性理由在 $Z=-0.7$ 时继续收数据。会怎样？</p>
<details><summary>展开答案</summary>
<div><p>校准时把「越过无效边界就停」当作会减少拒绝机会的事实，故疗效界值被放松；实际继续收数据等于多了后续越界机会，整体 $\alpha$ 会**高于**标称值。正确做法：要么用**非绑定**边界（校准时完全不许它影响疗效界值，12.1.7），要么把「必须停」写成不可偏离的方案硬规则并接受相应伦理约束。领域共识偏非绑定，把 $\alpha$ 承诺与临床判断解耦。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.7　反例与边界：朴素 CI 报期中结论</div>
<p>某 OF 设计在 $t=0.2$ 的界值是 4.56，期中 $Z=2.5$ 未越界，但研究者按 $\hat\theta\pm1.96\se$ 报「显著有效」。错在哪？</p>
<details><summary>展开答案</summary>
<div><p>两错：① 朴素 95% CI 未校正多次看，覆盖率不是整体 95%，会低估不确定性；② 结论与边界自相矛盾——按预设 OF 边界 $Z=2.5<4.56$ 应「继续」，朴素 CI 却宣布有效，等于事后换了检验规则。应报**重复置信区间**（与边界对偶）并明确「未达疗效界值，继续」（12.1.8、图 12.4）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.8　数值/代码：Pocock / OF 常数校准</div>
<p>说明图 12.1 的二分校准在做什么，以及为什么正式方案不能只用 4000 次模拟。</p>
<details><summary>展开答案</summary>
<div><p>二分：对候选常数 $c$，用独立增量生成 $Z_k=S_k/\sqrt k$，统计「任一次 $|Z_k|>c_k$」的频率，调整 $c$ 使该频率等于目标 $\alpha$；Pocock 用 $c_k=c$、OF 用 $c_k=c\sqrt{K/k}$。4000 次模拟的 Monte Carlo 标准误约 $\sqrt{0.05\cdot0.95/4000}\approx0.0035$，末位小数不稳；正式方案须用 $10^5$–$10^6$ 次或数值积分（Jennison–Turnbull），并报校准精度。R 见 `code/chapter-12.R` 第 2 节。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.9　方法对比：贝叶斯序贯的频率 $\alpha$</div>
<p>某贝叶斯设计用「$\Pr(\theta>0\mid\mathcal D)>0.99$ 就停」并声称「$\alpha=0.01$」。这个说法对吗？</p>
<details><summary>展开答案</summary>
<div><p>不对。0.99 是**后验概率阈值**，不等于频率第一类错误率；同一阈值在不同先验、$K$、信息累积、停止次数下对应不同 $\alpha$。确证性三期必须**模拟**在 $H_0$ 下「任一次触发」的频率并调阈值校准，同时做先验敏感性分析（12.3）。这与第 10 章 10.2 的「贝叶斯阈值须模拟校准」是同一条戒律。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.10　设计判断：固定边界还是组合检验</div>
<p>方案想在期中按累积数据**加大样本量**（12.5）。用 12.1 的固定边界够吗？给两条路。</p>
<details><summary>展开答案</summary>
<div><p>不够：加大样本量改变信息累积路径，破坏 12.1.4「信息按预设累积」与已校准边界。两条路：① 按实际信息分数**重算 $\alpha$ 消耗**并重新校准后续界值（须预先写好重算规则）；② 用**组合检验**（第 13 章 13.2 Fisher 组合），把改设计前后的 $p$ 值按预先规则组合，从构造上保 $\alpha$。无论哪条，「改」的规则必须预先写进方案，事后改等于无穷次看。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.11　推导：Wang–Tsiatis 族如何包含 Pocock 与 OF</div>
<p>从 $c_{\mathrm{WT}}(k)=c_{\mathrm{WT}}(K)(k/K)^{\gamma-1/2}$ 出发，证明 $\gamma=1/2$ 对应 Pocock、$\gamma=0$ 对应 OF。</p>
<details><summary>展开答案</summary>
<div><p>$\gamma=1/2$ 时指数为 0，$c_{\mathrm{WT}}(k)\equiv c_{\mathrm{WT}}(K)$，与 $k$ 无关，即 Pocock 的恒定界值。$\gamma=0$ 时指数为 $-1/2$，$c_{\mathrm{WT}}(k)=c_{\mathrm{WT}}(K)(K/k)^{1/2}=c_{\mathrm{WT}}(K)\sqrt{K/k}$，即 OF 形式。$0<\gamma<1/2$ 时指数介于 $-1/2$ 与 0 之间，界值随 $k$ 递减但比 OF 缓，故介于两者之间。**注意**：$c_{\mathrm{WT}}(K)$ 本身仍要按整体 $\alpha$ 校准，不能直接把表 12.3 的末期常数当所有 $\gamma$ 的通用常数。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.12　数值：$t=0.5$ 时两种消耗函数各花多少 $\alpha$</div>
<p>整体 $\alpha=0.05$，$t=0.5$。分别算 OF 型与 Pocock 型消耗函数的累计消耗，并解释差异。</p>
<details><summary>展开答案</summary>
<div><p>OF 型：$\alpha_{\mathrm{OF}}(0.5)=2[1-\Phi(1.96/\sqrt{0.5})]=2[1-\Phi(2.771)]\approx0.0056$，只花 11.1%。Pocock 型：$\alpha_{\mathrm{Po}}(0.5)=0.05\log[1+(e-1)\times0.5]\approx0.0310$，花 62.0%。**解释**：OF 把 $\alpha$ 留到后期，早期界值极高；Pocock 近似按信息比例花，早期就花掉一大半。两者在 $t=1$ 都花到 0.05，但路径完全不同。**边界**：这里的 Pocock 型是对数近似；原书表 12.1 的精确常数对应略有不同的消耗曲线，方案应以校准后的离散界值为准。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.13　推导：为什么 IF 不是 $\alpha$ 校正因子</div>
<p>有人说「序贯设计把界值乘 IF 就控制了 $\alpha$」。这句话错在哪？</p>
<details><summary>展开答案</summary>
<div><p>IF 是**样本量/信息量的膨胀倍数**：$n_{\max}=\mathrm{IF}\times n_{\text{fixed}}$，用来补偿早停造成的信息损失，使功效仍达到 $1-\beta$。控制 $\alpha$ 的是**序贯边界** $c_k$（由 $\alpha$ 消耗函数或 Pocock/OF 校准得到），不是 IF。把 IF 乘到界值上会双重校正：界值被抬高，$\alpha$ 变得过小、功效下降，样本量却没相应增加。正确分工：IF 管样本量，$c_k$ 管 $\alpha$，两者都由同一个设计参数 $(K,t_k,\alpha,\beta)$ 决定，但不能互相替代。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.14　数值：$K=3$ 的膨胀</div>
<p>固定设计 $n=400$、$\alpha=0.05$、功效 80%。查表 12.4，算 Pocock 与 OF 在 $K=3$ 时的最大样本量。</p>
<details><summary>展开答案</summary>
<div><p>表 12.4：Pocock $K=3$、功效 80% 的 IF 为 1.17，$n_{\max}=400\times1.17=468$；OF 为 1.02，$n_{\max}=400\times1.02=408$。与 $K=5$ 相比（Pocock 492、OF 412），$K$ 从 3 增到 5，Pocock 多 24 人、OF 多 4 人。**读法**：Pocock 的膨胀随 $K$ 增长更快，因为它每次都可能早停，早停机会越多、最大样本量补偿越大；OF 早期几乎不停，膨胀接近 1。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.15　数值：贝叶斯设计的样本量（$\alpha=0.05$）</div>
<p>单边 $\alpha=0.05$、功效 80%、$p_1=0.4,p_2=0.2$。用公式 (12.5) 算 $n$，并与例题 12.4 的 $\alpha=0.10$ 比较。</p>
<details><summary>展开答案</summary>
<div><p>$z_{0.05}=1.645$、$z_{0.20}=0.8416$，$n=2(1.645+0.8416)^2/0.04\times(0.24+0.16)=123.65$，取 124。$\alpha=0.10$ 时 $n=90.16$；$\alpha$ 从 0.10 收紧到 0.05，样本量增加约 37%。**读法**：$\alpha$ 收紧的代价不是线性的，因为 $(z_\alpha+z_\beta)^2$ 中 $z_\alpha$ 从 1.282 增到 1.645。**边界**：这是频率样本量公式，贝叶斯设计若用弱信息先验，实际所需 $n$ 可能略小，但必须以模拟或校准后的频率 $\alpha$ 为准。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.16　反例：把 $\mathrm{Beta}(0.2,0.8)$ 当均匀先验</div>
<p>原书说 $p_1,p_2$ 取「无信息的 $\mathrm{Beta}(0.2,0.8)$」。这个先验是均匀的吗？会带来什么后果？</p>
<details><summary>展开答案</summary>
<div><p>不是。$\mathrm{Beta}(0.2,0.8)$ 的均值是 $0.2/(0.2+0.8)=0.2$，不是 0.5；等效样本量 $0.2+0.8=1$，所以它是**弱信息**先验，不是均匀先验。若真实 $p_2$ 远离 0.2（例如 0.5），先验会把后验往 0.2 拉，导致第一类错误率与功效都偏离设计值。正确做法：① 明确称它为「弱信息、中心在 0.2」；② 做先验敏感性分析（换 $\mathrm{Beta}(1,1)$、$\mathrm{Beta}(0.5,0.5)$ 等）；③ 在模拟中同时报告先验错设下的频率 $\alpha$。**边界**：等效样本量小不等于无信息；均值位置同样重要。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.17　反例：反向推演能从第一期往后算吗</div>
<p>某同学说：「反向推演就是从第一期开始，逐步往后比较停/继续。」错在哪？</p>
<details><summary>展开答案</summary>
<div><p>方向反了。继续的价值 $\mathcal L_{\mathrm{cont}}(j)$ 取决于第 $j+1$ 阶段的最优决策，而后者又取决于更后面的阶段；只有从最后一期 $J$（此时只能停）开始，才能算出 $\mathcal L_{\mathrm{opt}}(J)$，再倒推 $J-1,\dots,0$。从前往后算等于把未来的最优决策当成已知，得到的「继续价值」不是真正的最优期望损失，边界会系统性偏移。**正确顺序**：先枚举末期所有 $(y_{1(J)},y_{2(J)})$，再逐期倒推；这也是动态规划的标准做法。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.18　推导：为什么无效性边界要与有效性边界在末期相交</div>
<p>原书要求 $l_K=u_K$。若 $l_K<u_K$，会出什么问题？</p>
<details><summary>展开答案</summary>
<div><p>若 $l_K<u_K$，末期观测到 $l_K<Z_K<u_K$ 时，既不能拒绝 $H_0$（未越过 $u_K$），也不能接受 $H_0$（未低于 $l_K$），试验花了全部样本却没有定论，形成「灰带」。令 $l_K=u_K$ 使两条边界在末期交于一点，任何末期结果都落在「拒绝」或「接受」之一，保证试验一定给出结论。**代价**：两线在末期收拢会改变前期的 $l_k,u_k$ 校准，必须整体重解，不能只改最后一期。**边界**：实际方案中两线可以非常接近但不严格相等，但灰带宽度必须事先说明并控制到可接受。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 成组序贯设计 | group sequential design | 预设多次期中分析 |
| 期中分析 | interim analysis | 数据未成熟时的分析 |
| 信息分数 | information fraction | $t_k=\mathcal I_k/\mathcal I_K$ |
| 信息 | information | $\mathcal I\propto n$ 或事件数 |
| Brownian 运动 | Brownian motion | $B(t)$，独立增量 |
| 独立增量 | independent increments | 序贯分布结构基础 |
| Pocock 边界 | Pocock boundary | 恒定界值 $c_P$ |
| O'Brien–Fleming 边界 | O'Brien–Fleming boundary | $c_k=c/\sqrt{t_k}$ |
| 临界常量 | critical constant | 校准得到的 $c$ |
| 第一类错误膨胀 | type I error inflation | 多次看数据的并集概率 |
| $\alpha$ 消耗函数 | alpha-spending function | $\alpha(t)$ 按信息分配 |
| 样本量膨胀因子 | inflation factor | $R=\mathcal I_K^{seq}/\mathcal I^{fixed}$ |
| 最大样本量 | maximum sample size | $n_{\max}=R n_{fixed}$ |
| 期望样本量 | expected sample size | $H_1$ 下因早停更小 |
| 无效性停止 | futility stopping | 趋势不可能阳性时早停 |
| 绑定边界 | binding boundary | 必须停，可计入 $\alpha$ 校准 |
| 非绑定边界 | non-binding boundary | 仅建议，校准更保守 |
| 重复置信区间 | repeated confidence interval | 与序贯边界对偶的 RCI |
| 首达边界 | first-passage boundary | OF 的 Brownian 解释 |
| 贝叶斯序贯设计 | Bayesian sequential design | 后验概率停止 |
| 决策论序贯 | decision-theoretic sequential | 最小化后验期望损失 |
| 后验期望损失 | posterior expected loss | $\E[L(\theta,a)\mid\mathcal D]$ |
| 适应性成组序贯 | adaptive group sequential | 中期改设计 |
| 组合检验 | combination test | 第 13 章保 $\alpha$ 的另一条路 |
| 多重检验 | multiple testing | 同时或反复检验多个假设 |
| 整体第一类错误率 | family-wise error rate (FWER) | 任一假阳性出现的概率 |
| 名义显著性水平 | nominal significance level | 单次检验的名义 $\alpha$ |
| 封闭测试原则 | closed testing principle | 拒绝交假设即拒绝其子假设 |
| Bonferroni 校正 | Bonferroni correction | 每次用 $\alpha/K$ |
| Holm 逐步递减 | Holm's step-down procedure | 从小到大比 $\alpha/(K-j+1)$ |
| Hochberg 逐步递增 | Hochberg's step-up procedure | 从大到小比 $\alpha/j$ |
| 无差异区间 | indifference zone | $0\le\delta\le\delta_0$ 均不损失 |
| 漂移参数 | drift parameter | $\eta=\theta\sqrt{\mathcal I_K}$ |
| 信息时间 | information time | 信息分数 $t_k$ 的另一种叫法 |
| 有效性边界 | efficacy boundary | 越过则拒绝 $H_0$ |
| 无效性停止界限 | futility boundary | 越过则考虑停止 |
| 后验概率阈值 | posterior probability threshold | 贝叶斯停止规则的 $c$ |
| 后验预测分布 | posterior predictive distribution | 用后验预测下一组数据 |
| 反向推演 | backward induction | 从末期倒推最优决策 |
| 损失函数 | loss function | 把错判与成本放在同一把尺上 |
| 贝叶斯决策理论 | Bayesian decision theory | 最小化后验期望损失 |
| 等效样本量 | effective sample size | 先验相当于多少例数据 |
| 先验敏感性 | prior sensitivity | 换先验看结论是否稳 |
| 模拟校准 | simulation calibration | 用模拟把频率 $\alpha$ 钉住 |
| Wang–Tsiatis 设计 | Wang–Tsiatis design | $\gamma$ 族连接 Pocock 与 OF |
| 条件效能 | conditional power | 第 13 章的中途重估工具 |
| 样本量重估 | sample size re-estimation | 第 13 章的适应性设计 |

## 易错点

1. **拿 1.96 反复看**：$K=5$ 时 $\alpha$ 约 0.14（图 12.2）。
2. **以为相关性消除膨胀**：只从 0.0975 缓和到 0.083（$K=2$），仍远超 0.05。
3. **事后挑看数据的时点**：等价无穷次看，$\alpha$ 无法控制。
4. **把 Pocock 与 OF 的界值形状记反**：Pocock 水平、OF 前高后低（12.1.2/12.1.3）。
5. **混淆信息分数与「第几次看」**：$\alpha$ 消耗按 $t$，不等间隔须用消耗函数（图 12.3）。
6. **把 $E[n|H_1]$ 当预算上限**：预算是最大样本量 $n_{\max}=R n_{\text{fixed}}$。
7. **绑定无效性边界却允许临床偏离**：$\alpha$ 会超标（练习 12.6）。
8. **以为无效性边界保护 $\alpha$**：它只省 $H_0$ 下样本，保护 $\alpha$ 的是疗效边界。
9. **期中报朴素 95% CI**：未校正多次看、且与边界可能矛盾（练习 12.7）。
10. **把后验阈值 0.99 当频率 $\alpha=0.01$**：必须模拟校准 + 先验敏感性（12.3）。
11. **用 4000 次模拟的常数直接进方案**：Monte Carlo 误差须报，正式用数值积分/大 $R$。
12. **决策论边界的损失比事后调**：是价值判断，须预先定（第 6 章 6.12 同戒）。
13. **中期改样本量仍用旧边界**：破坏信息累积结构（12.5 / 第 13 章）。
14. **照抄 OCR 公式 (12.1)**：原书把 $|Z_1|$ 识别成 `|Z_1 \rangle`，按绝对值重写并标「待核」。
15. **编造原书临界常量表**：表 12.1/12.2/12.4/12.6 的可读部分已逐项引用；表 12.7–12.9 的文本层有拼接，只引方向性结论并标「待核」，不编造精确数字。
16. **沿用上一本英文书的序贯表/数据**：本书 12.x 独立，按中文原著核对。
17. **把 Holm/Hochberg 直接用于序贯**：两者要求同时拿到全部 $K$ 个 $p$ 值，序贯拿不到未来数据（12.1.1 续）。
18. **把 Wang–Tsiatis 的 $\gamma$ 关系记反**：$\gamma=1/2$ 是 Pocock（恒定），$\gamma=0$ 是 OF（前紧后松），不是反过来。
19. **把累计消耗当单次名义 $\alpha$**：$\alpha(t_k)-\alpha(t_{k-1})$ 才是第 $k$ 次新花的量；界值要按累计方程解。
20. **把 IF 当 $\alpha$ 校正因子**：IF 乘样本量，界值由序贯边界另行校准（练习 12.13）。
21. **把 $\mathrm{Beta}(0.2,0.8)$ 当均匀先验**：均值 0.2、等效样本量 1，是弱信息先验，须做敏感性分析（练习 12.16）。
22. **反向推演从前往后算**：继续的价值依赖未来最优决策，必须从末期倒推（练习 12.17）。

## 原书问题记录

| 位置 | 现象 | 处理 |
|---|---|---|
| 公式 (12.1)（印刷页 281） | OCR 把绝对值 $|Z_1|$ 识别为 `|Z_1 \rangle \geqslant ...` | **待核：回 PDF 印刷页 281 核对**；本讲按 $|Z_1|\ge c$ 重写 |
| 12.1 简介 / 12.6 小结（印刷页 277、312–313） | 整理 HTML 出现重复标题 | 判定为整理重复；本讲只各保留一个，标「待核」 |
| 表 12.1/12.2/12.3/12.4（印刷页 281–290） | 文本层可读，已逐项核对；模拟校准值与书值在小数末位有 Monte Carlo 误差 | 本讲引用书值并注明模拟复核；不把模拟值冒充书值 |
| 表 12.5（印刷页 297） | 文本层可读，已核对先验均值/样本量与 $\alpha$ 的对应 | 引用具体数值，并在 R 第 10 节做同量级模拟（0.311 vs 0.324），注明设置不完全相同 |
| 表 12.6（印刷页 303） | 部分累计列被压在一起，个别行难以逐列对齐 | 只引用可对齐的阈值区间与累计值；其余标「待核」 |
| 表 12.7–12.9（印刷页 303–312） | 文本层数字拼接严重（如 `BD10.420003296`） | 只引方向性结论与可辨认的少数值；精确数字标「待核」，不编造 |
| 12.1.8 重复置信区间公式 / 12.4 损失函数 | OCR 可能把分段、括号识别变形 | 待核：回 PDF 印刷页 292–303 核对；本讲按标准 RCI/决策论框架作教学补充 |

> 说明：以上「待核」项在对应精读时回 PDF 核实；核实前不当作定论。

## 复现记录

- 环境：R 4.6.0（以集成者实际运行为准）。
- 脚本：`code/chapter-12.R`，固定种子 `20261212`；只用 R 基础包（自写 Cholesky/独立增量，不用 `mvtnorm`）。
- 复算内容：① 朴素 $c=1.96$ 在 $K=1,2,3,5,10$ 的整体 $\alpha$（图 12.2、练习 12.4）；② Pocock / OF 常数二分校准（图 12.1、练习 12.8）；③ OF 型 $\alpha$ 消耗函数与不等间隔名义界值（图 12.3、练习 12.5）；④ 重复 CI 半宽与无效性边界示例（图 12.4）；⑤ 样本量膨胀因子的教学近似；⑥ 原书表 12.1/12.2/12.6 的理论阈值核对；⑦ 表 12.4 的膨胀倍数；⑧ 公式 (12.5) 的 $n=92$ 算例与精确枚举；⑨ $K_0/K_1$ 与 $\alpha$ 的关系；⑩ Thall–Simon 型后验阈值的频率 $\alpha$ 教学模拟。
- 实际运行（2026-11-07，命令 `/usr/bin/time -p Rscript code/chapter-12.R`）：

```text
R: R version 4.6.0 (2026-04-24) 

[1] 朴素 c=1.96 的整体 alpha（R=100000）
  K=1: sim=0.0502 独立参照=0.05
  K=2: sim=0.084 独立参照=0.0975
  K=3: sim=0.1076 独立参照=0.1426
  K=5: sim=0.1401 独立参照=0.2262
  K=10: sim=0.1919 独立参照=0.4012

[2] 边界常数校准（K=5, alpha=0.05, 模拟有 Monte Carlo 误差）
  K=2: Pocock c=2.191 (check=0.048)  OF c=1.975 (check=0.052, 首期界值=2.79)
  K=5: Pocock c=2.414 (check=0.051)  OF c=2.063 (check=0.047, 首期界值=4.61)
  K=8: Pocock c=2.5 (check=0.05)  OF c=2.067 (check=0.051, 首期界值=5.85)

[3] OF 型消耗函数 alpha(t)（整体 alpha=0.05）
  alpha(1) = 0.05 （应 = 0.05）
  t=0.05: 累计=0 占整体=0% 单次名义 p 界值 z=Inf
  t=0.2: 累计=1e-05 占整体=0% 单次名义 p 界值 z=4.383
  t=0.4: 累计=0.00194 占整体=3.9% 单次名义 p 界值 z=3.099
  t=0.6: 累计=0.0114 占整体=22.8% 单次名义 p 界值 z=2.53
  t=0.8: 累计=0.02843 占整体=56.9% 单次名义 p 界值 z=2.191
  t=1: 累计=0.05 占整体=100% 单次名义 p 界值 z=1.96

[4] 期中 Z 与重复 CI
  t=0.2: OF 疗效界值=4.56 朴素 CI 半宽=1.96 重复 CI 半宽(教学示意)=2.28
  t=0.5: OF 疗效界值=2.88 朴素 CI 半宽=1.96 重复 CI 半宽(教学示意)=2.07
  t=1: OF 疗效界值=2.04 朴素 CI 半宽=1.96 重复 CI 半宽(教学示意)=1.98
  非绑定无效界值 Z<-0.5 不参与 alpha 校准（12.1.7）

[5] 教学膨胀因子（示意，正式值须数值积分）
  K=2: Pocock R~1.05 OF R~1.008 -> n_max(400) = 420 / 403
  K=5: Pocock R~1.2 OF R~1.032 -> n_max(400) = 480 / 413
  K=8: Pocock R~1.35 OF R~1.056 -> n_max(400) = 540 / 422

[6] 原书表 12.1/12.2、表 12.6 核对
  表 12.2 K=5, alpha=0.05 的 OF 末期常数书值 = 2.040；本脚本[2] 模拟值见上
  OF 四次分析的 z_k = 2.814, 1.99, 1.625, 1.407 
  对应理论后验阈值 Phi(z_k) = 0.998, 0.977, 0.948, 0.92 （书值 0.998, 0.977, 0.948, 0.920）
  Pocock 单边 z=1.730 的理论阈值 Phi(1.730) = 0.958 （书值约 0.958）

[7] 固定设计 n=400 的膨胀（书表 12.4，功效 80%）
  Pocock K=5: IF=1.23 -> n_max=492；OF K=5: IF=1.03 -> n_max=412
  Pocock K=2: IF=1.11 -> n_max=444；OF K=2: IF=1.01 -> n_max=404

[8] 贝叶斯随机化试验：alpha=0.10, power=0.80, p1=0.4, p2=0.2
  公式 (12.5) 给 n=90.16（书取 92）
  n=92 精确枚举：alpha=0.1054 power=0.8088

[9] 贝叶斯适应性设计的损失比
  alpha=0.025 时 K0/K1=(1-alpha)/alpha=39
  alpha=0.05  时 K0/K1=(1-alpha)/alpha=19

[10] 后验阈值 0.9 的频率第一类错误（教学模拟，N=30，100000 次）
  教学简化 P(pE>0.9|y) 的频率=0.8935
  P(pE>pS|y)>0.9 的频率=0.3114（远大于 0.1，说明后验阈值不是频率 alpha）

完成。
real 6.04
user 6.00
sys 0.03
```

- 未执行：无。本脚本退出码 0；上方 `real` 行为实际耗时。
- 说明：第 10 节的模拟设置（$N=30$、单次分析、$p_E\sim\mathrm{Beta}(0.3,0.7)$、$p_S\sim\mathrm{Beta}(30,70)$）与原书表 12.5 的完整逐例设计不完全相同，只用于展示「后验阈值 0.9 对应远大于 0.1 的频率 $\alpha$」这一量级；0.3114 与书值 0.324 接近，但不是对原表的精确复现。

## 复习清单

- [ ] 我能写出 $\alpha_K$ 的并集表达式并解释膨胀。
- [ ] 我知道 $K=2,c=1.96$ 时整体 $\alpha\approx0.083$。
- [ ] 我能定义信息分数 $t_k$ 与 $Z(t_k)$。
- [ ] 我能推导 $\mathrm{Cov}(Z(t_j),Z(t_k))=\sqrt{t_j/t_k}$。
- [ ] 我知道模拟里 $Z_k=S_k/\sqrt k$ 为什么成立。
- [ ] 我能区分 Pocock 与 OF 的界值形状及早停代价。
- [ ] 我能解释 OF 界值的 Brownian 首达解释。
- [ ] 我能写出 $\alpha$ 消耗函数并验证两个端点。
- [ ] 我知道按信息花 $\alpha$ 而非按次数花。
- [ ] 我能区分最大样本量与期望样本量、说出膨胀因子来源。
- [ ] 我能区分绑定/非绑定无效性边界。
- [ ] 我知道无效性边界不保护 $\alpha$。
- [ ] 我知道为什么不能用朴素 CI 报期中结论。
- [ ] 我知道贝叶斯阈值必须模拟校准频率 $\alpha$。
- [ ] 我能说出决策论边界由损失比与后验共同决定。
- [ ] 我知道中期改样本量会破坏固定边界、及两条补救路。
- [ ] 我能复现 `code/chapter-12.R` 的膨胀与校准数值。
- [ ] 我能把 `pagemark p.N` 换算成印刷页（减 14）。
- [ ] 我记得公式 (12.1) 的 OCR 问题并会回 PDF 核对。
- [ ] 我知道本章哪些内容是「教学补充」而非原书正文。
- [ ] 我能写出 Holm 与 Hochberg 的比较规则，并说明为什么不能用于序贯。
- [ ] 我知道 Wang–Tsiatis 族的 $\gamma=1/2$ / $0$ 分别对应谁。
- [ ] 我能查表 12.4 算 $K=5$、$n=400$ 时 Pocock/OF 的最大样本量。
- [ ] 我能写出连续型与两分类型的 $N_K$ 公式及 IF 的位置。
- [ ] 我能复述无效性边界的构造算法及 $l_K=u_K$ 的理由。
- [ ] 我能写出重复 CI 的表达式与「同时覆盖」的含义。
- [ ] 我能用公式 (12.5) 算贝叶斯两臂试验的样本量。
- [ ] 我知道后验概率阈值要由频率序贯界值反解（$c_k=\Phi(z_k)$）。
- [ ] 我能读出表 12.5 中先验越集中、整体 $\alpha$ 越大的现象。
- [ ] 我能写出决策论的停止/继续损失并说明反向推演方向。
- [ ] 我知道 $K_0/K_1=(1-\alpha)/\alpha$ 及 $\alpha=0.025$ 时的 39。
- [ ] 我知道 $\mathrm{Beta}(0.2,0.8)$ 是弱信息先验、不是均匀先验。

## 延伸阅读

- Pocock, S. J. (1977). Group sequential methods in the design and analysis of clinical trials. *Biometrika*, 64(2), 191–199. —— 恒定界值设计的原始文献。
- O'Brien, P. C. & Fleming, T. R. (1979). A multiple testing procedure for clinical trials. *Biometrics*, 35(3), 549–556. —— OF 边界的原始文献。
- Lan, K. K. G. & DeMets, D. L. (1983). Discrete sequential boundaries for clinical trials. *Biometrika*, 70(3), 659–663. —— $\alpha$ 消耗函数与不等信息期中分析。
- Wang, S. K. & Tsiatis, A. A. (1987). Approximately optimal one-parameter boundaries for group sequential trials. *Biometrics*, 43(1), 193–199. —— Wang–Tsiatis $\gamma$ 族。
- Jennison, C. & Turnbull, B. W. (2000). *Group Sequential Methods with Applications to Clinical Trials*. Chapman & Hall/CRC. —— 序贯设计的标准教科书；边界计算、样本量与重复 CI 的完整推导。
- Marcus, R., Peritz, E. & Gabriel, K. R. (1976). On closed testing procedures with special reference to ordered analysis of variance. *Biometrika*, 63(3), 655–660. —— 封闭测试原则。
- Holm, S. (1979). A simple sequentially rejective multiple test procedure. *Scandinavian Journal of Statistics*, 6(2), 65–70. —— Holm 逐步递减。
- Hochberg, Y. (1988). A sharper Bonferroni procedure for multiple tests of significance. *Biometrika*, 75(4), 800–802. —— Hochberg 逐步递增。
- Thall, P. F. & Simon, R. (1994). Practical Bayesian guidelines for phase IIB clinical trials. *Biometrics*, 50(2), 337–349. —— 基于后验概率的逐例决策设计。
- Lewis, R. J. & Berry, D. A. (1994). Group sequential clinical trials: a classical evaluation of Bayesian decision-theoretic designs. *JASA*, 89(428), 1528–1534. —— 决策论成组序贯与频率性质的比较。
- Cheng, Y. & Shen, Y. (2005). Bayesian adaptive designs for clinical trials. *Biometrika*, 92(3), 633–646. —— 贝叶斯适应性成组序贯与单步反向推演。
- Berry, D. A. (2006). Bayesian clinical trials. *Nature Reviews Drug Discovery*, 5(1), 27–36. —— 贝叶斯临床试验设计的综述。

> **下一讲**：[第 13 章　适应性试验设计](13-adaptive-design.html) —— 固定边界仍不许「中途改设计」；最后一章用 Fisher 组合检验、条件效能与自行设计试验，把「按数据改」也纳入 $\alpha$ 可控的框架，全书收束。
