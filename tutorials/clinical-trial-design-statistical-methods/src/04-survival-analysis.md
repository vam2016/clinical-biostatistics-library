# 第 4 章　生存分析

> **一句话地图**：第 11 章三期试验最常用的终点是「总生存期 / 无进展生存期」，但随访结束时有人还没发生事件、有人失访——这些「删失」观测既不能删掉（会偏），也不能当「没发生」（会错）。本章先把终点、时间原点与删失规则说清，再用风险集、KM 乘积限、Nelson–Aalen、Log-rank 与 Cox 模型把「时间 + 删失」写进推断；最后比较可加风险、AFT、加速风险、分位数回归与治愈率模型。它是第 6 章疗效模型、第 11 章生存样本量、第 12 章信息累积的共同底座。属于第一部分统计基础最后一章，读者没学过生存分析，这是补课章，不压缩。先修：第 1 章 MLE / 检验 / Delta 方法。

## 学习目标

读完这一讲，你应该能够：

1. 说清 DFS、PFS、OS 的定义、事件与删失规则，解释为什么「终点定义」本身就是一个设计决策；
2. 区分左删失、右删失、区间删失、左截断与竞争风险，说明独立删失假设在估计哪个量时被用到；
3. 写出 $f(t)$、$S(t)$、$h(t)$、$H(t)$ 四者的关系，并在指数、Weibull、Gompertz、对数 logistic 分布之间互换；
4. 用 6–8 人的带删失小样本手算 KM 阶梯曲线、风险表、Greenwood 标准误与中位生存；
5. 写出 Nelson–Aalen 估计量与方差，说明它和 KM 的关系及各自适用场景；
6. 用超几何方差推导 Log-rank 检验的 2×2 表统计量，并手算一个例子；
7. 写出含删失的指数模型似然，求危险率 $\lambda$ 的 MLE、标准误、Wald 与精确置信区间；
8. 解释 Cox 比例风险模型与偏似然，说明 $h_0(t)$ 为什么能消掉，以及 Breslow 基线估计怎么来；
9. 用偏似然的 score / 信息矩阵手算一个小样本 Cox 例子，并判断何时发生分离；
10. 用 Schoenfeld 残差、log-log 图与分时段 HR 判断 PH 假设，说明违反时 Cox 的 HR 会误导到什么程度；
11. 区分比例风险、可加风险、AFT、加速风险、分位数回归、治愈率六类模型各自的估计量、假设与失效情形；
12. 解释竞争风险、信息性删失与治愈平台为何让标准 KM/Cox 失效，并说出替代分析；
13. 复现本讲的 KM、Log-rank、指数 MLE、Cox 偏似然、Nelson–Aalen 与 RMST 数值；
14. 说出本章在第 11 章样本量、第 12 章成组序贯里的哪一步被用到。

## 先修检查

| 概念 | 在哪补 | 一句话回顾 |
|---|---|---|
| 指数分布、Gamma | 第 1 讲 1.2.2 | 指数 $h(t)=\lambda$ 恒定、无记忆性 |
| MLE、score、Wald 检验 | 第 1 讲 1.6 | 含删失的似然仍可 maximize |
| 超几何分布 | 第 1 讲 1.2.1 | 风险集里「不放回」抽中事件者 |
| Delta 方法 | 第 1 讲 1.5 | $\ln$HR 的方差近似 |
| 条件概率、风险集 | 本讲补课 | 见下 |

> **先修补课（约 16 行）**：把「到事件发生的时间」记为 $T$，随访/删失时间记为 $C$，实际观测到 $Y=\min(T,C)$，事件指示 $\delta=I(T\le C)$。$\delta=1$ 看到事件、$\delta=0$ 只知道「活过了 $Y$」。三个概念先立住：第一，**风险集** $R(t)=\{i:Y_i\ge t\}$ 是时刻 $t$ 仍在随访、仍可能发病的人；第二，$S(t)=P(T>t)$ 是「活过 $t$」的概率，删失者贡献「活过 $Y_i$」这段信息但不贡献之后的；第三，$h(t)=\lim_{\Delta\to0}P(t\le T<t+\Delta\mid T\ge t)/\Delta$ 是「活到 $t$ 的瞬时事件率」，不是 $P(T=t)$，也不是「已经发病的比例」。为什么不能删掉删失者？因为他们「活过 $Y_i$」本身就是信息，删掉会高估风险、低估生存。为什么不能把 $\delta=0$ 当「没发生事件」填成某个时间？那会把未观察到的未来硬编造出来。KM 与 Cox 的全部技巧，就是**只用每个时刻风险集里真实看到的信息**。再补一句：独立删失 $C\perp T\mid\mathbf Z$ 不是说「删失是随机的」，而是说「删失时间不额外告诉你 $T$ 的长短」；重病人更容易失访时，这个条件就破了。

---

## 4.1 基本概念（主线必读）

### 4.1.1 三类生存终点：DFS、PFS 与 OS

原书 4.1 节（印刷页 83）先列了临床试验最常见的三种存活期。它们的差别不只是「事件」不同，而是**时间原点、事件定义、删失规则、评估频度**整套定义不同；换终点等于换估计目标，不能事后挑一个「好看」的报。

| 终点 | 原书定义（印刷页 83） | 事件 | 删失 / 竞争事件 | 优点 | 主要局限 |
|---|---|---|---|---|---|
| 无疾病存活期 DFS | 从接受治疗开始到疾病复发 | 复发（部分指南把死亡也算事件） | 随访结束未复发、失访 | 事件早、样本量小、可评估辅助治疗 | 复发评估依赖影像频度；与 OS 的替代关系因瘤种而异 |
| 无进展存活期 PFS | 从接受治疗开始到疾病恶化或任何原因死亡 | 进展或死亡，先发生者 | 随访结束未进展、失访、未按时评估 | 事件比 OS 多、试验更短 | 进展评估有测量误差与信息性删失；后续治疗可稀释 OS |
| 总体存活期 OS | 从接受治疗开始到任何原因死亡 | 任何原因死亡 | 随访结束仍存活 | 客观、终点硬、监管最认可 | 需要更长随访、样本量更大；交叉与后续治疗影响 |

> **作者观点 vs 领域共识**：原书把 DFS 定义为「到疾病复发」，这是作者采用的简化定义；很多监管指南与肿瘤学共识把 DFS 定义为「复发或死亡」，并把「仅复发」称为 TTP（time to progression）。读文献时必须看终点定义原文，不能只看缩写。这是**领域共识与教材写法的差异**，不是原书错误。

**为什么 PFS 不能自动替代 OS**：PFS 的事件包含「进展」，而进展的判定有评估间隔（如每 8 周一次）。如果试验组病人因为毒性更常停药、更晚评估，进展会被推迟记录，PFS 被高估；如果试验组进展后能交叉到有效后线治疗，OS 被拉平，PFS 的获益不一定转成 OS 获益。监管接受 PFS 作为主要终点通常要求：盲法独立评估、明确的评估 schedule、足够的 OS 随访与成熟度、以及该瘤种中 PFS–OS 替代关系有先例。

**教学补充：终点定义清单**。读一个生存终点，至少问六件事：

1. 时间原点是什么（随机化日、首次用药日、诊断日）？
2. 事件是什么（复发、进展、死亡、特定原因死亡）？
3. 删失规则是什么（最后一次评估、最后一次用药、数据截止）？
4. 评估频度与窗宽是多少，是否盲法独立评估？
5. 竞争事件（死于其他原因、后续治疗）怎么处理？
6. 主要分析是 ITT 还是 PP？敏感性分析有哪些？

这六问在第 11 章方案设计与第 12 章期中分析里会反复出现；本章只把统计工具讲清，终点选择留到第 5、11 章。

### 4.1.2 删失：左、右、区间与独立删失

原书（印刷页 83–84）把删失分为三类：

| 类型 | 观测到的是 | 典型例子 | 在临床试验中 |
|---|---|---|---|
| 左删失 | 事件在某个时间之前已发生，确切时间未知 | 入组时已复发，只知道复发早于筛查 | 少见：严格入组标准通常排除已事件者 |
| 右删失 | 知道事件发生在 $Y$ 之后，但不知道具体时间 | 随访结束仍存活、失访 | 最常见：行政删失与失访 |
| 区间删失 | 知道事件发生在 $(L,R]$ 之间 | 每 3 个月随访一次，期间死亡 | 常见于定期检查的疾病进展 |

本章主要处理**右删失**。右删失又分两种：**行政删失**（administrative censoring，研究按计划在数据截止日结束，未事件者被删失）与**失访**（loss to follow-up，病人中途退出、失联）。行政删失通常近似独立；失访则可能携带预后信息——病情恶化者更易退出，这就是**信息性删失**。

**独立删失的形式化**：对每个病人，假定 $T_i\perp C_i\mid\mathbf Z_i$，即给定协变量后，删失时间不提供关于事件时间的额外信息。等价地，风险集里的人在时刻 $t$ 的事件风险，与「谁被删失」无关。KM 的乘积限与 Cox 的偏似然都建立在这个条件上；一旦破坏，估计量有偏，方向通常是**高估生存**（因为预后差的人先离开风险集，留下的看起来更健康）。

**竞争风险不是删失**：研究「死于乳腺癌」，病人先死于心血管病。若把心血管死亡当普通删失，$1-\mathrm{KM}$ 会高估乳腺癌的累积发生率，因为 KM 假设「删失者以后仍可能发生乳腺癌」，而死者永远不会。正确做法是原因别风险（cause-specific hazard）或 Fine–Gray 子分布风险（subdistribution hazard），估计累积发生率函数 CIF。竞争风险在第 10、11 章的老年肿瘤试验里尤其重要。

**左截断不是左删失**：左截断（left truncation，delayed entry）指病人只有在某个时间之后才可能进入样本；入组前已经发生事件的人根本没机会被观察到。比如「从确诊到死亡」的研究，若病人从确诊后 3 个月才转诊入组，那么确诊后 3 个月内死亡者不在样本里。此时风险集必须从「进入研究的时间」算起，而不是从诊断日算起；否则会低估早期风险，即 immortal time bias 的一种。

### 4.1.3 四个函数：$f$、$S$、$h$、$H$

原书（印刷页 84）定义风险率

$$
h(t)=\lim_{\Delta\to0}\frac{P(t\le T<t+\Delta\mid T\ge t)}{\Delta},
\qquad
H(t)=\int_0^t h(u)\,\dd u.
$$

由 $f(t)=-S'(t)$ 与 $h(t)=f(t)/S(t)$ 得

$$
h(t)=-\frac{\dd}{\dd t}\ln S(t)
\quad\Longrightarrow\quad
H(t)=-\ln S(t)
\quad\Longrightarrow\quad
S(t)=e^{-H(t)}.
$$

四个函数中任意一个已知，其他三个都可推出。要注意：

- $h(t)$ 是**条件瞬时率**，不是概率；它可以大于 1（例如以「天」为单位时某天风险 2/天），单位是 1/时间。
- $S(t)$ 右连续、单调不增，$S(0)=1$，$S(\infty)=0$（治愈模型例外）。
- 离散时间下，$h_j=P(T=t_j\mid T\ge t_j)$ 是条件概率，KM 的因子 $1-d_j/n_j$ 就是 $1-\hat h_j$。
- 若 $T$ 连续，$P(T=t)=0$，所以「某时刻死亡的概率」只能通过区间概率 $S(t)-S(t+\Delta)$ 表达。

**常见参数分布**（$\lambda,\gamma,\alpha,\kappa$ 均为正参数）：

| 分布 | $S(t)$ | $h(t)$ | 中位生存 | 风险形状 | 临床用途 |
|---|---|---|---|---|---|
| 指数 | $e^{-\lambda t}$ | $\lambda$ | $\ln2/\lambda$ | 恒定 | 最简单基线、事件数公式 |
| Weibull | $e^{-\lambda t^\gamma}$ | $\lambda\gamma t^{\gamma-1}$ | $(\ln2/\lambda)^{1/\gamma}$ | $\gamma<1$ 递减、$=1$ 恒定、$>1$ 递增 | 术后早期高/后期低、器械故障 |
| Gompertz | $\exp[-\frac{a}{b}(e^{bt}-1)]$ | $a e^{bt}$ | 解 $S(t)=0.5$ | 指数增长 | 老年人群死亡力 |
| 对数 logistic | $1/[1+(t/\alpha)^\kappa]$ | $\frac{\kappa\alpha^\kappa t^{\kappa-1}}{\alpha^\kappa+t^\kappa}$ | $\alpha$ | 先升后降 | 比例优势模型、AFT |
| 对数正态 | $1-\Phi\!\left(\frac{\ln t-\mu}{\sigma}\right)$ | $f(t)/S(t)$（无简单闭式） | $e^\mu$ | 先升后降 | 对数时间回归 |

> **易错：参数化口径**。Weibull 有两种常见写法：$S(t)=e^{-\lambda t^\gamma}$（本书与本章）与 $S(t)=e^{-(t/\eta)^\gamma}$（R 的 `scale` 参数）。两者关系是 $\eta=\lambda^{-1/\gamma}$。把 $\lambda$ 叫「率」还是「尺度」会导致数值差一个幂次；写代码前先确认软件的参数化。R 的 `dweibull(x, shape=γ, scale=η)` 用的是后者，`survreg` 的 `scale` 又是另一套（AFT 的 $\sigma=1/\gamma$），三处不能混。

**可手算的小例子**：指数 $\lambda=0.1$/月，则 $S(6)=e^{-0.6}=0.549$，$h(6)=0.1$/月，$H(6)=0.6$，中位生存 $\ln2/0.1=6.93$ 月。若把「6 个月生存率 0.549」误读成「6 个月时风险 0.451/月」，就把累积概率和瞬时率混为一谈。

### 4.1.4 时间原点、录入期与跟进期

原书图 4.1（印刷页 84）把试验分成**录入期**与**跟进期**：病人陆续入组，但分析时把所有病人的时间原点对齐到「随机化/首次用药」这个标准基点。这个看似技术性的约定，直接决定估计目标：

- 时间原点选「随机化日」：比较的是随机分配后的治疗策略，符合 ITT；
- 时间原点选「首次用药日」：排除了随机化到用药之间的等待，可能引入选择偏倚；
- 时间原点选「诊断日」：若入组延迟与预后相关，需要左截断处理；
- 时间原点选「Responder 判定日」：把「先有反应」作为入组条件，会产生 **immortal time bias**——病人在判定为 responder 之前必须活着，这段时间被错误地算进生存获益。

**经典陷阱**：把「治疗有效者」与「无效者」按治疗后的反应分组比较生存。有效者之所以能进入「有效组」，前提是活到评估时；即使治疗无效，这段「不死时间」也会让有效组看起来生存更长。正确做法是按随机分组做 ITT，或做 landmark analysis（从固定 landmark 时间起算，只纳入 landmark 时仍在随访者），并把 landmark 选择事先写进方案。

### 4.1.5 计数过程与鞅：为什么生存分析能写成这样（拓展选读）

原书 4.1 节（印刷页 85–87）引入计数过程，是为了给 KM、Log-rank、Cox 的渐近理论提供统一语言。主线读者可以只记结论，推导选读读者看下面四行：

$$
Y_i(t)=I(Y_i\ge t),\qquad
N_i(t)=I(Y_i\le t,\delta_i=1),\qquad
M_i(t)=N_i(t)-\int_0^t Y_i(u)\,\dd H(u).
$$

- $Y_i(t)$ 是「$i$ 在 $t$ 时刻仍在风险集」的指示；
- $N_i(t)$ 是「$i$ 到 $t$ 为止是否已发生事件」的计数，取值 0 或 1；
- $M_i(t)$ 是**鞅**：在给定历史 $\mathcal F_{t-}$ 下，$\E[\dd N_i(t)\mid\mathcal F_{t-}]=Y_i(t)\,\dd H(t)$，所以 $\E[\dd M_i(t)]=0$。

直观上，$N_i$ 是「实际看到的事件」，$\int Y_i\,\dd H$ 是「按风险集和累积风险应该看到的事件」；两者之差就是「意外的部分」。KM 可以写成乘积积分 $\prod(1-\dd N/Y)$，Log-rank 是 $\int(\text{组指示}-\bar Z)\,\dd N$，Cox 的得分过程是 $\int(Z_i-\bar Z)\,\dd M_i$。把估计量写成鞅积分后，就能用鞅的中央极限定理证明渐近正态、算方差，而不必对生存分布做参数假设。这是**领域共识**的理论框架，不是本书主线要求；本讲只需知道「为什么 Log-rank 与 Cox 的方差可以那样算」。

### 4.1.6 Kaplan–Meier 乘积限估计（主线必读）

**为什么不能直接用「未事件人数 / 总人数」**：因为随访时间不同。随访 1 年的人与随访 5 年的人对「5 年生存率」的贡献不同；KM 把时间切成事件时刻，逐段利用当时仍在风险集的人。

**推导（非参数 MLE）**：把 $[0,t]$ 按所有事件时刻 $t_1<\cdots<t_m$ 分段。设 $n_j$ 为 $t_j$ 时刻风险集人数，$d_j$ 为该时刻事件数。给定活到 $t_j-$，该时刻不发病的条件概率是 $1-d_j/n_j$（把 $d_j$ 看作在 $n_j$ 个风险者中「不放回」抽中的事件者）。各段条件独立，连乘得

$$
\hat S(t)=\prod_{j:t_j\le t}\left(1-\frac{d_j}{n_j}\right). \qquad (4.1)
$$

删失者的处理：在删失时刻，他仍在风险集里（所以会影响该时刻的 $n_j$），但删失之后退出，不产生阶梯下降。若事件与删失同时发生，惯例是**事件先于删失**（即该时刻风险集包含将被删失者），否则会高估风险。不同软件的 tie 处理可能不同，报告时要说明。

**6 人小样本**：数据 $(2,3^+,4,5^+,6,8)$，$+$ 为删失。

| $t_j$ | 风险集 $n_j$ | 事件 $d_j$ | 该时刻删失 | 因子 $1-d_j/n_j$ | $\hat S(t_j)$ | Greenwood 增量 $\frac{d_j}{n_j(n_j-d_j)}$ |
|---|---|---|---|---|---|---|
| 2 | 6 | 1 | 0 | $5/6$ | 0.8333 | $1/(6\cdot5)=0.03333$ |
| 4 | 4 | 1 | 0 | $3/4$ | 0.6250 | $1/(4\cdot3)=0.08333$ |
| 6 | 2 | 1 | 0 | $1/2$ | 0.3125 | $1/(2\cdot1)=0.50000$ |
| 8 | 1 | 1 | 0 | $0$ | 0 | 无定义（$n-d=0$） |

注意 $t=6$ 的风险集是 2（只有 6 与 8），不是 3；$t=3,5$ 的删失只把后续风险集削薄，不产生下降。中位生存是首个使 $\hat S(t)\le0.5$ 的时刻，即 6 个月（不是 4.85；4.85 是指数模型在恒定风险假设下的中位，二者口径不同）。

**Greenwood 方差**：

$$
\widehat{\var}[\hat S(t)]
=\hat S(t)^2\sum_{j:t_j\le t}\frac{d_j}{n_j(n_j-d_j)}. \qquad (4.2)
$$

> **教学补充推导（原书未展开）**：把每个事件时刻看作条件二项抽样 $D_j\sim\mathrm{Bin}(n_j,h_j)$，$\hat h_j=d_j/n_j$。则 $\var(\hat h_j)=h_j(1-h_j)/n_j$，代入 $h_j\approx d_j/n_j$ 得 $\var(\hat h_j)\approx d_j(n_j-d_j)/n_j^3$。又 $\ln\hat S=\sum\log(1-\hat h_j)$，Delta 方法给
> $$\var(\ln\hat S)\approx\sum\frac{\var(\hat h_j)}{(1-h_j)^2}
> =\sum\frac{d_j(n_j-d_j)/n_j^3}{(n_j-d_j)^2/n_j^2}
> =\sum\frac{d_j}{n_j(n_j-d_j)}.$$
> 于是 $\var(\hat S)\approx\hat S^2\var(\ln\hat S)$，即 Greenwood 公式。它把每个事件时刻的「条件二项」方差加起来，忽略了各段之间的高阶相关；大样本下可用。

对本例，$t=6$ 处累计 Greenwood 和为 $0.03333+0.08333+0.5=0.61667$，$\hat S=0.3125$，故 $\se=0.3125\sqrt{0.61667}=0.2454$。这个标准误很大——6 个人只能给出很粗的曲线，这就是为什么生存试验的精度由**事件数**而非人数决定（4.3 节）。

**置信区间**：直接用 $\hat S\pm1.96\,\se$ 可能越出 $[0,1]$，且在小样本下覆盖很差。常用**log-log 变换**：

$$
\ln(-\ln\hat S(t))\ \pm\ 1.96\,\frac{\se(\hat S)}{\hat S\,|\ln\hat S|},
$$

再取 $S=\exp[-\exp(\cdot)]$ 变回。对 $t=2$：$\hat S=0.8333$，$\se=0.8333\sqrt{0.03333}=0.1521$，变换后 95% CI 约为 $[0.273,0.975]$；对 $t=6$：CI 约为 $[0.013,0.734]$。区间宽得惊人，但这是 6 人样本的真实信息量。中位生存的置信区间可用 Brookmeyer–Crowley 方法（找使 $\hat S(t)$ 的置信带覆盖 0.5 的时间范围），软件通常直接给。

**限制平均生存时间 RMST**：中位数只用一个点，尾部信息全丢；RMST 定义为

$$
\mu(\tau)=\int_0^\tau S(u)\,\dd u,
$$

即「到 $\tau$ 为止的平均无事件时间」。KM 下用阶梯面积：

$$
\hat\mu(\tau)=\sum_j \hat S(t_{j-1})(t_j-t_{j-1}),
$$

最后一段截到 $\tau$。本例 $\tau=8$：$1\cdot2+0.8333\cdot2+0.625\cdot2+0.3125\cdot2=5.542$ 月；指数模型在同 $\tau$ 下为 $(1-e^{-0.1429\cdot8})/0.1429=4.768$ 月。两者差 0.774 月，说明「恒定风险」的平滑假设把早期风险抹平了。RMST 在 PH 违反时比 HR 更易解释，第 11 章会用它做敏感性分析。

**边界**：KM 在信息性删失下高估生存；在竞争风险下 $1-\mathrm{KM}$ 不是累积发生率；在治愈平台下 $\hat S$ 不趋于 0，尾部估计不稳定；在左截断下风险集必须从进入时间算起。

### 4.1.7 Nelson–Aalen 与 Fleming–Harrington

累积风险 $H(t)$ 的天然估计是**Nelson–Aalen**：

$$
\hat H(t)=\sum_{j:t_j\le t}\frac{d_j}{n_j},
\qquad
\widehat{\var}[\hat H(t)]=\sum_{j:t_j\le t}\frac{d_j}{n_j^2}. \qquad (4.3)
$$

它只在事件时刻向上跳，跳幅 $d_j/n_j$；比 KM 更直接地估计累积风险。由 $S=e^{-H}$ 可构造 $\hat S_{\mathrm{NA}}(t)=e^{-\hat H(t)}$，称为 Fleming–Harrington 估计。对本例：

| $t$ | $d/n$ | $\hat H(t)$ | $e^{-\hat H}$ | KM $\hat S$ |
|---|---|---|---|---|
| 2 | 1/6 = 0.1667 | 0.1667 | 0.8465 | 0.8333 |
| 4 | 1/4 = 0.2500 | 0.4167 | 0.6592 | 0.6250 |
| 6 | 1/2 = 0.5000 | 0.9167 | 0.3998 | 0.3125 |
| 8 | 1/1 = 1.0000 | 1.9167 | 0.1471 | 0.0000 |

小样本下两者差别明显（KM 在最后一步归零，NA 仍留 0.147），但都一致估计同一个 $S$；差别是 $O(1/n)$ 的。一般结论：**KM 更适合估计生存函数与中位数，NA 更适合估计累积风险、做可加风险模型与复发事件分析**。两者的大样本方差都可写成鞅形式，Log-rank 与 Cox 的方差也共享这套结构。

## 4.2 Log-rank 检验（主线必读，推导选读）

### 4.2.1 假设与每个事件时刻的 2×2 表

**临床问题**：三期随机试验比较新药 vs 对照的总生存，怎么检验两条生存曲线是否不同，且不假定曲线形状？

原书（印刷页 87–88）的检验为

$$
H_0:S_1(t)=S_2(t)\ \text{对所有 }t,
\qquad
H_1:S_1(t)\ne S_2(t)\ \text{对某些 }t.
$$

把所有事件时刻按升序排为 $t_1<\cdots<t_m$。在每个 $t_j$ 建 2×2 表：

| | 事件数 | 未事件 | 合计（风险集） |
|---|---|---|---|
| 组 1 | $d_{1j}$ | $n_{1j}-d_{1j}$ | $n_{1j}$ |
| 组 2 | $d_{0j}$ | $n_{0j}-d_{0j}$ | $n_{0j}$ |
| 合计 | $d_j$ | $n_j-d_j$ | $n_j$ |

在 $H_0$ 下，两组的风险相同，$d_{1j}$ 相当于从 $n_j$ 个风险者中「不放回」抽出 $d_j$ 个事件者，其中来自组 1 的人数服从超几何分布：

$$
D_{1j}\sim\mathrm{Hypergeometric}(n_j,n_{1j},d_j),
$$

$$
\E(D_{1j})=\frac{n_{1j}d_j}{n_j},
\qquad
\var(D_{1j})=\frac{n_{1j}n_{0j}d_j(n_j-d_j)}{n_j^2(n_j-1)}.
$$

### 4.2.2 超几何方差与 Log-rank 统计量

> **教学补充推导（原书未展开）：方差公式从哪来**。令 $I_{ij}$ 表示「$t_j$ 时刻的事件者是组 1 的第 $i$ 个人」。在 $H_0$ 下，$d_j$ 个事件者在 $n_j$ 个风险者中均匀分布，故
> $$\E(I_{ij})=\frac{n_{1j}}{n_j},\qquad
> \var(I_{ij})=\frac{n_{1j}}{n_j}\left(1-\frac{n_{1j}}{n_j}\right).$$
> 但 $D_{1j}=\sum_i I_{ij}$，且不同事件者之间负相关（不放回），协方差为
> $$\Cov(I_{ij},I_{i'j})=-\frac{n_{1j}n_{0j}}{n_j^2(n_j-1)}.$$
> 把 $d_j$ 个指示相加：
> $$\var(D_{1j})=d_j\frac{n_{1j}n_{0j}}{n_j^2}+d_j(d_j-1)\left[-\frac{n_{1j}n_{0j}}{n_j^2(n_j-1)}\right]
> =\frac{n_{1j}n_{0j}d_j(n_j-d_j)}{n_j^2(n_j-1)}.$$
> 这就是原书 4.2 的 $V_j$。

把所有时刻的「观察 − 期望」相加：

$$
O_1-E_1=\sum_{j=1}^m\left(d_{1j}-\frac{n_{1j}d_j}{n_j}\right),
\qquad
V=\sum_{j=1}^m V_j,
$$

$$
Z=\frac{O_1-E_1}{\sqrt V}\ \xrightarrow{H_0}\ \mathrm N(0,1),
\qquad
\chi^2=Z^2\sim\chi^2_1. \qquad (4.4)
$$

**手算例**：某时刻 $n_1=10,n_0=10,d_1=0,d_0=2$。则 $n=20,d=2$，$E=10\cdot2/20=1$，$V=\frac{10\cdot10\cdot2\cdot18}{20^2\cdot19}=0.4737$，$O-E=-1$，$Z=-1/\sqrt{0.4737}=-1.453$。若这是唯一事件时刻，双侧 $p=2(1-\Phi(1.453))\approx0.146$。把所有时刻的 $O-E$ 与 $V$ 分别累加，再算总 $Z$；不能先算每个时刻的 $Z$ 再平均。

**直觉**：每个事件时刻都问「事件是否随机落在两组里」，不假定 $h(t)$ 形状，只对「两组风险按比例偏离」敏感。它等价于 Cox 模型里 $\beta=0$ 的得分检验（4.2.4）。

### 4.2.3 加权 Log-rank、分层与样本量

**加权 Log-rank**：给每个事件时刻一个权重 $w_j$：

$$
Z_W=\frac{\sum_j w_j(d_{1j}-n_{1j}d_j/n_j)}
{\sqrt{\sum_j w_j^2 V_j}}.
$$

- $w_j\equiv1$：标准 Log-rank，对**比例风险**最有效；
- Fleming–Harrington 权重 $w_j=[\hat S(t_j-)]^p[1-\hat S(t_j-)]^q$：$p=1,q=0$ 更重视早期差异，$p=0,q=1$ 更重视后期差异；
- 曲线交叉时，早期与后期的 $O-E$ 正负抵消，标准 Log-rank 几乎没功效；此时用 FH、max-combo 或分时段检验，并**报告整条曲线**而非单一 $p$ 值。

**分层 Log-rank**：若已知分层因素（如分期、地区）影响基线风险，按层内计算 $O-E$ 与 $V$ 再相加：

$$
Z_s=\frac{\sum_{s}(O_{1s}-E_{1s})}{\sqrt{\sum_s V_s}}.
$$

分层不改变估计目标，只移除层间基线差异带来的方差；分层过多会让每层风险集很小，反而降低功效。

**样本量（Schoenfeld 公式）**：在 PH、两组等比例分配、无脱落的前提下，检验 HR 所需的事件数约为

$$
D=\frac{4(z_{1-\alpha/2}+z_{1-\beta})^2}{(\ln\mathrm{HR})^2}. \qquad (4.5)
$$

例如 HR=0.75、双侧 $\alpha=0.05$、80% 功效：$D=4(1.96+0.842)^2/(\ln0.75)^2=379.4$，取 380 个事件；90% 功效需 508 个事件。HR=0.8、90% 功效需 845 个事件。注意这是**事件数**，不是招募人数；招募人数还要根据入组速度、随访长度、事件率反推（第 11 章 11.6）。脱落会同时减少可评估人数与事件数，方案里通常按 10%–20% 上调。

### 4.2.4 与 Cox 得分检验的等价

Cox 模型只放一个组别指示 $Z$（组 1=1，组 0=0），在 $\beta=0$ 处的得分函数为

$$
U(0)=\sum_j\left(d_{1j}-\frac{n_{1j}d_j}{n_j}\right)=O_1-E_1,
$$

信息为 $\mathcal I(0)=\sum_j V_j$，得分检验 $U(0)^2/\mathcal I(0)=Z^2$，正是 Log-rank。也就是说，**Log-rank 是「不指定基线风险、只检验组别系数」的 Cox 得分检验**；Cox 模型给出 $\ln$HR 的点估计与置信区间，Log-rank 只给 $p$ 值。实际报告应两者都给：KM 曲线 + 风险人数表 + Log-rank $p$ + Cox HR/CI。

**边界**：曲线交叉、延迟效应、非比例风险时 Log-rank 低功效；两组删失模式差异很大时，Log-rank 仍可在独立删失下有效，但功效受影响；事件时刻有大量 tie 时，超几何方差需按 tie 处理；多组比较要用 $k$ 组 Log-rank，不能重复做两两检验而不校正。

## 4.3 指数分布下的生存模型（主线必读）

设 $h(t)=\lambda$ 恒定，则 $f(t)=\lambda e^{-\lambda t}$，$S(t)=e^{-\lambda t}$。含右删失数据的似然（原书 4.3，印刷页 88–89）为

$$
L(\lambda\mid D)
=\prod_{i=1}^n f(X_i)^{\Delta_i}S(X_i)^{1-\Delta_i}
=\prod_{i=1}^n\left[\lambda e^{-\lambda X_i}\right]^{\Delta_i}\left[e^{-\lambda X_i}\right]^{1-\Delta_i}
=\lambda^{D}e^{-\lambda T^+},
$$

其中 $D=\sum_i\Delta_i$ 是总事件数，$T^+=\sum_i X_i$ 是总随访时间（person-time）。取对数：

$$
\ell(\lambda)=D\ln\lambda-\lambda T^+,
\qquad
U(\lambda)=\frac{D}{\lambda}-T^+.
$$

令 $U=0$ 得

$$
\hat\lambda=\frac{D}{T^+},
\qquad
\ell''(\lambda)=-\frac{D}{\lambda^2},
\qquad
\mathcal I(\lambda)=\frac{D}{\lambda^2},
\qquad
\se(\hat\lambda)=\frac{\hat\lambda}{\sqrt D}. \qquad (4.6)
$$

用 Delta 方法，$\se(\ln\hat\lambda)=1/\sqrt D$。中位生存 $\ln2/\lambda$，其 MLE 为 $\ln2/\hat\lambda$；由不变性，$\widehat{\mathrm{median}}=\ln2/\hat\lambda$。

**手算例**：$n=6$，数据 $(2,3^+,4,5^+,6,8)$，$D=4$，$T^+=28$，$\hat\lambda=4/28=0.1429$，$\se=0.1429/2=0.0714$，中位生存 $=4.852$ 月。Wald 95% CI 为 $0.1429\pm1.96\cdot0.0714=[0.003,0.283]$，下界贴近 0——小样本下 Wald 区间明显不可靠。

**精确置信区间（教学补充）**：在指数模型下，若把事件看作强度 $\lambda$ 的泊松过程，给定总暴露 $T^+$，$D\sim\mathrm{Poisson}(\lambda T^+)$。用泊松精确区间（Garwood）：

$$
\left[\frac{\chi^2_{2D,\alpha/2}}{2T^+},\
\frac{\chi^2_{2D+2,1-\alpha/2}}{2T^+}\right]. \qquad (4.7)
$$

$D=4,T^+=28$ 时，95% CI 为 $[0.0389,0.3658]$。它比 Wald 区间更宽、覆盖更保守；$D$ 很小时应优先报告精确区间或 profile likelihood 区间。

**指数模型的地位**：它是最简单的参数模型，也是「事件数决定精度」的 cleanest 例子：$\se(\ln\hat\lambda)=1/\sqrt D$，与人数无直接关系。第 11 章生存样本量按事件数算、第 12 章信息 $\mathcal I_k$ 按累积事件数增长，根源都在这里。但真实风险常随时间变（术后早期高、后期低；免疫治疗延迟起效），恒定 $\lambda$ 会抹平这些差异。

**扩展**：Weibull 模型 $h(t)=\lambda\gamma t^{\gamma-1}$ 允许单调风险；分段指数把时间切成若干段，每段一个 $\lambda_k$，是最常用的「灵活参数」基线；两者都可用含删失似然做 MLE，方差用观测信息或 Bootstrap。模型选择可用 AIC/BIC、log-log 图、残差，但不要用「拟合优度 $p$ 值」代替临床判断。

## 4.4 Cox 比例风险模型（主线必读，推导选读）

### 4.4.1 模型与比例风险假设

原书（印刷页 89–90）的 Cox 模型为

$$
\lambda(t\mid\mathbf Z_i)=\lambda_0(t)\exp(\boldsymbol\beta^\top\mathbf Z_i), \qquad (4.8)
$$

其中 $\lambda_0(t)$ 是未知基准风险，$\boldsymbol\beta$ 是回归系数。比例风险（PH）假设：对任意两个协变量 $\mathbf Z,\mathbf Z'$，

$$
\frac{\lambda(t\mid\mathbf Z)}{\lambda(t\mid\mathbf Z')}
=\exp[\boldsymbol\beta^\top(\mathbf Z-\mathbf Z')],
$$

与 $t$ 无关。若 $\mathbf Z$ 是组别指示（1=试验组），则 $\HR=e^{\beta}$，且两组风险曲线形状相同、只是纵向放大/缩小。$\lambda_0(t)$ 不指定，所以模型是**半参数**的。

**边界**：PH 违反（曲线交叉、效应随时间衰减）时，单一 HR 是「时间平均的混合物」，可能掩盖早期危害、也可能被后期获益拉低。此时应报分时段 HR、时依协变量 Cox、RMST 差异或加权 Log-rank，并画曲线。信息性删失、竞争风险同样破坏偏似然。

### 4.4.2 偏似然：为什么 $h_0$ 能消掉

在事件时刻 $t_j$，给定风险集 $R(t_j)$ 与「恰有一人发生事件」，个体 $i$ 发生事件的条件概率为

$$
\frac{h(t_j\mid\mathbf Z_i)}{\sum_{k\in R(t_j)}h(t_j\mid\mathbf Z_k)}
=\frac{\lambda_0(t_j)e^{\boldsymbol\beta^\top\mathbf Z_i}}
{\sum_{k\in R(t_j)}\lambda_0(t_j)e^{\boldsymbol\beta^\top\mathbf Z_k}}
=\frac{e^{\boldsymbol\beta^\top\mathbf Z_i}}
{\sum_{k\in R(t_j)}e^{\boldsymbol\beta^\top\mathbf Z_k}}.
$$

$\lambda_0(t_j)$ 在分子分母抵消。把所有事件时刻连乘，得偏似然

$$
L_p(\boldsymbol\beta)=\prod_{i:\Delta_i=1}
\frac{e^{\boldsymbol\beta^\top\mathbf Z_i}}
{\sum_{k\in R(X_i)}e^{\boldsymbol\beta^\top\mathbf Z_k}}. \qquad (4.9)
$$

> **为什么这不是「完整似然」**：完整似然需要 $\lambda_0(t)$ 的形状；偏似然只使用「事件发生在谁身上」的相对信息，丢掉了「事件在什么时刻发生」的绝对信息。它仍能一致估计 $\boldsymbol\beta$，因为每个事件时刻的条件分布不依赖 $\lambda_0$；但基线风险、绝对生存率、RMST 需要额外估计 $\lambda_0$。

对数偏似然的得分（原书 (4.3)，印刷页 90）为

$$
\mathbf U(\boldsymbol\beta)=\sum_i\Delta_i\left[
\mathbf Z_i-\frac{\sum_{j\in R(X_i)}\mathbf Z_j e^{\boldsymbol\beta^\top\mathbf Z_j}}
{\sum_{j\in R(X_i)}e^{\boldsymbol\beta^\top\mathbf Z_j}}\right]. \qquad (4.10)
$$

信息矩阵为

$$
\mathcal I(\boldsymbol\beta)=\sum_i\Delta_i\left[
\frac{\sum_j Y_j e^{\boldsymbol\beta^\top\mathbf Z_j}\mathbf Z_j\mathbf Z_j^\top}
{\sum_j Y_j e^{\boldsymbol\beta^\top\mathbf Z_j}}
-\bar{\mathbf Z}_i\bar{\mathbf Z}_i^\top\right],
\qquad
\bar{\mathbf Z}_i=\frac{\sum_j Y_j e^{\boldsymbol\beta^\top\mathbf Z_j}\mathbf Z_j}
{\sum_j Y_j e^{\boldsymbol\beta^\top\mathbf Z_j}}.
$$

解 $\mathbf U(\hat{\boldsymbol\beta})=0$ 得 MLE；$\widehat{\se}(\hat\beta)$ 取 $\mathcal I(\hat\beta)^{-1}$ 的对角线平方根，$\ln$HR 的 CI 为 $\hat\beta\pm z_{\alpha/2}\se$，再指数化。

### 4.4.3 基线风险、ties 与预测

**Breslow 基线累积风险**（原书印刷页 91）：

$$
\hat\Lambda_0(t)=\sum_{t_j\le t}\frac{d_j}{\sum_{k\in R(t_j)}e^{\hat{\boldsymbol\beta}^\top\mathbf Z_k}}. \qquad (4.11)
$$

由此 $\hat S(t\mid\mathbf Z)=\exp[-\hat\Lambda_0(t)e^{\hat\beta^\top\mathbf Z}]$。注意这是「按 Cox 模型平滑后的生存曲线」，不是 KM；若模型正确，两者在大样本下接近。

**Ties**：多个事件同一时刻时，偏似然的分母有两种常用近似：

- **Breslow**：分母对每个事件都用「所有仍在风险集者」，包括同刻其他事件者；计算快，ties 多时偏；
- **Efron**：在每个 tied 事件后从分母中扣除已事件者的权重，更精确；`survival::coxph` 默认 `ties="efron"`。

报告时要说明软件与 ties 方法；ties 很多（如按天记录、评估间隔粗）时，Breslow 与 Efron 的 HR 可能有可见差异。

**三种检验**：Wald（$\hat\beta/\se$）、似然比（$2[\ell(\hat\beta)-\ell(0)]$）、得分（Log-rank）。大样本下渐近等价；小样本或 $\hat\beta$ 远离 0 时，Wald 可能不靠谱，优先 LR。

### 4.4.4 手算一个小样本 Cox

数据：4 人，随访时间 $1,2,3,4$，全部事件；协变量 $\mathbf Z=(1,0,1,0)$。按时间顺序，风险集为 $\{1,2,3,4\},\{2,3,4\},\{3,4\},\{4\}$。偏似然：

$$
L_p(\beta)=\frac{e^\beta}{2e^\beta+2}\cdot
\frac{1}{e^\beta+2}\cdot
\frac{e^\beta}{e^\beta+1}\cdot 1.
$$

对数偏似然

$$
\ell(\beta)=\beta-\ln(2e^\beta+2)-\ln(e^\beta+2)+\beta-\ln(e^\beta+1).
$$

得分

$$
U(\beta)=\frac{2}{e^\beta+1}-\frac{e^\beta}{e^\beta+2}.
$$

令 $U=0$：$2(e^\beta+2)=e^\beta(e^\beta+1)$，令 $u=e^\beta$，得 $u^2-u-4=0$，故

$$
u=\frac{1+\sqrt{17}}{2}=2.5616,\qquad
\hat\beta=\ln u=0.9406,\qquad
\HR=e^{\hat\beta}=2.562.
$$

信息

$$
\mathcal I(\beta)=2e^\beta\left[\frac{1}{(e^\beta+1)^2}+\frac{1}{(e^\beta+2)^2}\right],
$$

在 $\hat\beta$ 处 $\mathcal I=0.6501$，$\se(\hat\beta)=1.240$，95% CI 为 $\exp(0.9406\pm1.96\cdot1.240)=[0.225,29.12]$，Wald $p=0.448$。点估计 HR=2.56 看起来很大，但 4 个事件的信息量太小，区间跨两个数量级；这就是「小样本 Cox 不要把 HR 当精确效应」的直观。

**分离（separation）**：若所有事件者都是 $Z=1$，且每个事件时刻风险集里都有 $Z=0$ 的人，则每个因子都随 $\beta$ 增大而趋近 1，偏似然单调增，MLE 在 $+\infty$。单事件风险集更是如此：只要事件者 $Z=1$ 且风险集里有 $Z=1$ 的人，似然就单调。此时软件可能报很大的 $\hat\beta$ 与更大的 $\se$，或直接不收敛；处理：Firth 惩罚、贝叶斯弱先验、合并类别、增加事件数。第 3 章完全分离、第 7 章小样本剂量探索都出现同一现象。

### 4.4.5 PH 诊断与违反时的替代

**Schoenfeld 残差**：对每个事件与协变量，残差为「事件者的 $Z$ 减去风险集加权平均 $\bar Z$」。若 PH 成立，残差与时间无关；把残差对时间（或 rank(time)）做平滑/回归，斜率显著非零提示 $\beta(t)$ 随时间变。`cox.zph()` 给全局与逐变量检验。

**其他诊断**：

- **log-log 图**：画 $\ln(-\ln\hat S(t))$ 对 $\ln t$；两组曲线若平行，支持 PH；交叉或明显不平行则违反。
- **Martingale 残差**：检查连续协变量的函数形式（是否该用 spline、是否漏了非线性）。
- **dfbeta**：检查单个观测对 $\hat\beta$ 的影响；生存分析里一个大事件时刻可能主导结果。
- **分时段 HR**：按 0–6 月、6–12 月、12 月以后分别拟合，看 HR 是否稳定。

**违反 PH 的替代**：

1. **分层 Cox**：把违反 PH 的变量作为分层变量，层内估 $\beta$，不估该变量的 HR；
2. **时依系数**：$\beta(t)$ 或分时段 $\beta$，报告 HR(t) 曲线；
3. **RMST 差异**：$\mu_1(\tau)-\mu_0(\tau)$，不依赖 PH，单位是「月」；
4. **加权 Log-rank / max-combo**：按预期差异时段加权；
5. **加速风险 / AFT**：若「治疗延迟起效、时间轴缩放」更合理。

**样本量与事件数**：Cox 的精度同样由事件数决定，Schoenfeld 公式 (4.5) 是最常用的近似；多变量模型每个协变量至少需要 10–20 个事件（EPV），否则过拟合与分离风险都高。第 11 章会把事件数、招募数、随访长度三者串起来。

## 4.5 可加风险模型（拓展选读）

Cox 模型说「风险乘一个常数」，可加风险模型（原书 4.5，印刷页 91–92；Lin–Ying 1994）说「风险加一个常数」：

$$
\lambda(t\mid\mathbf Z_i)=\lambda_0(t)+\boldsymbol\beta^\top\mathbf Z_i. \qquad (4.12)
$$

$\beta$ 是**绝对风险差**（每单位时间的风险增加量），不是倍数。临床上有时的确更关心绝对差：例如「某不良反应每年绝对增加 2%」比「HR=1.2」更好沟通。可加模型的另一个优点是**可折叠性**：风险差在调整其他协变量后仍可直接解释，而 HR 在非罕见结局下会因调整而变化（非可折叠）。

Lin–Ying 的估计方程（原书 (4.5)，印刷页 92）为

$$
\mathbf U(\boldsymbol\beta)=\sum_i\int_0^\tau[\mathbf Z_i-\bar{\mathbf Z}(t)]\,\dd M_i(t),
\qquad
\bar{\mathbf Z}(t)=\frac{\sum_i Y_i(t)\mathbf Z_i}{\sum_i Y_i(t)},
$$

其中 $M_i(t)=N_i(t)-\int_0^t Y_i(u)[\dd\Lambda_0(u)+\boldsymbol\beta^\top\mathbf Z_i\,\dd u]$。解出的 $\hat{\boldsymbol\beta}$ 有闭式：

$$
\hat{\boldsymbol\beta}=\left\{\sum_i\int_0^\tau Y_i(t)[\mathbf Z_i-\bar{\mathbf Z}(t)]^{\otimes2}\,\dd t\right\}^{-1}
\left\{\sum_i\int_0^\tau[\mathbf Z_i-\bar{\mathbf Z}(t)]\,\dd N_i(t)\right\},
$$

其中 $\mathbf a^{\otimes2}=\mathbf a\mathbf a^\top$。

**手算例**：设 $\lambda_0(t)=0.02$/月，治疗指示 $Z=1$，$\beta=-0.005$/月。则 $\Lambda(t\mid Z)=\Lambda_0(t)+\beta Zt=0.02t-0.005t=0.015t$，$S(t\mid Z=1)=e^{-0.015t}$；对照组 $S(t\mid0)=e^{-0.02t}$。10 个月时 $S_1=e^{-0.15}=0.861$，$S_0=e^{-0.20}=0.819$，绝对差 0.042。Cox 在同一数据下给的是 HR，不是一个固定的风险差；两者回答不同问题。

**边界**：加性形式可能让拟合的 $h(t\mid\mathbf Z)<0$，需要约束（如 $\lambda_0$ 足够大或对 $\beta$ 加约束）；与 PH 的结论不可互译；软件支持少于 Cox（R 的 `ahaz`、`timereg` 等需额外安装，本教程不依赖）。

## 4.6 加速失效时间模型（AFT，主线必读）

原书（印刷页 92）的 AFT 模型为

$$
\log T=-\boldsymbol\beta^\top\mathbf Z+\varepsilon, \qquad (4.13)
$$

等价地

$$
S(t\mid\mathbf Z)=S_0\left[t\exp(\boldsymbol\beta^\top\mathbf Z)\right]. \qquad (4.14)
$$

**符号要看清**：这里 $\log T$ 前面的系数是 $-\beta$，不是 $+\beta$。若 $\beta>0$，则 $\exp(\beta)>1$，$S(t\mid\mathbf Z)=S_0(\text{更大的自变量})$，生存更短；所以**正 $\beta$ 表示治疗缩短生存**（或协变量增加风险）。若论文/软件用 $\log T=\mathbf Z^\top\beta+\sigma\varepsilon$，符号相反，$\beta$ 正表示延长生存。R 的 `survreg` 用后者；本书用前者。读结果前先确认符号约定，这是生存分析最常见的「系数方向翻车」。

**加速因子**：在本书约定下，$\gamma=e^{-\beta}$ 是时间轴的缩放因子：$T_{\mathbf Z}=\gamma T_0$。$\gamma>1$（即 $\beta<0$）表示事件被推迟、生存更长。中位生存按同一因子缩放：$m(\mathbf Z)=m_0 e^{-\beta}$。

**误差分布决定模型**：

| $\varepsilon$ 的分布 | 对应 $T$ 的分布 | 风险形状 | 常见软件 |
|---|---|---|---|
| 极值分布 | Weibull | 单调（$\gamma<1$ 递减、$>1$ 递增） | `survreg(dist="weibull")` |
| 正态 | 对数正态 | 先升后降 | `survreg(dist="lognormal")` |
| logistic | 对数 logistic | 先升后降、比例优势 | `survreg(dist="loglogistic")` |

**与 Cox 的关系（教学补充推导）**：若 $T$ 服从 Weibull，$S_0(t)=e^{-\lambda t^{1/\sigma}}$（$\sigma$ 是 AFT 的误差尺度），则

$$
S(t\mid\mathbf Z)=\exp\left[-\lambda\left(t e^{\beta^\top\mathbf Z}\right)^{1/\sigma}\right]
=\exp\left[-\lambda t^{1/\sigma}e^{\beta^\top\mathbf Z/\sigma}\right].
$$

这正是 Cox 模型，$\beta_{\mathrm{Cox}}=\beta_{\mathrm{AFT}}/\sigma$，$\HR=e^{\beta_{\mathrm{AFT}}/\sigma}$。所以 Weibull AFT 与 Cox 在估计同一个条件效应，只是参数化不同；当 $\sigma=1$（$\gamma=1$，指数）时两者完全一致。若 PH 不成立但「时间缩放」近似成立，AFT 更自然；AFT 的系数直接解释为「生存时间倍数」，临床更好沟通。

**手算例**：$\beta=0.4,\sigma=0.8$，则 $\gamma=e^{-0.4}=0.670$，中位生存是对照的 0.670 倍（缩短 33%）；对应的 Cox $\beta=0.4/0.8=0.5$，$\HR=e^{0.5}=1.649$。同一个模型，AFT 说「时间乘 0.67」，Cox 说「风险乘 1.65」，两者信息等价但尺度不同。

**估计**：参数 AFT（Weibull/对数正态/对数 logistic）用含删失的 MLE；半参数 AFT 用排序估计（rank-based）或最小二乘的删失版本，方差常用 Bootstrap。**边界**：必须指定误差分布（参数假设），误设会让 $\gamma$ 偏；对数变换要求 $T>0$；若存在治愈平台，AFT 的 $S(\infty)=0$ 假设也不成立，需治愈模型。

## 4.7 加速风险模型（拓展选读）

Cox 模型有一个隐含假设：治疗在 $t=0$ 即刻起效，两组风险从起点就成比例。但免疫治疗、放疗、疫苗等常有**延迟效应**：前几个月两组风险几乎相同，之后才分开。Chen 和 Wang（2000）把 AFT 的「时间缩放」搬到风险函数上：

$$
\lambda(t\mid\mathbf Z)=\lambda_0\left[t\exp(\boldsymbol\beta^\top\mathbf Z)\right]. \qquad (4.15)
$$

在 $t=0$ 时，所有组的 $\lambda(0)=\lambda_0(0)$ 相同；随着 $t$ 增大，时间轴被拉伸/压缩，差异逐渐出现。这正好描述「延迟起效」。Chen 和 Jewell（2001）进一步提出统一模型：

$$
\lambda(t\mid\mathbf Z)=\lambda_0\left[t\exp(\boldsymbol\beta^\top\mathbf Z)\right]\exp(\boldsymbol\gamma^\top\mathbf Z). \qquad (4.16)
$$

| 参数约束 | 等价模型 | 解释 |
|---|---|---|
| $\boldsymbol\beta=0$ | Cox PH | 风险比恒定，即刻起效 |
| $\boldsymbol\beta=\boldsymbol\gamma$ | AFT | 时间轴缩放 |
| $\boldsymbol\gamma=0$ | 加速风险 | 起点相同、差异随时间出现 |

**边界**：模型比 Cox 多一个参数，估计更复杂、软件更少；$\lambda_0$ 的估计与检验的渐近性质依赖更多正则条件；临床上「延迟起效」的判断不能只看模型拟合，还要有生物学与药代动力学依据。实际报告常用「分时段 HR + 累积事件曲线」而不是直接拟合 AH。

## 4.8 分位数回归模型（拓展选读）

中位数比均值稳健，生存时间又常右偏，所以临床试验常报中位生存而非平均生存。分位数回归直接把**条件分位数**建模：

$$
Q_T(\tau\mid\mathbf Z)=\inf\{t:P(T\le t\mid\mathbf Z)\ge\tau\},
\qquad
Q_T(\tau\mid\mathbf Z)=\exp(\boldsymbol\beta_\tau^\top\mathbf Z). \qquad (4.17)
$$

不同的 $\tau$ 对应不同的 $\boldsymbol\beta_\tau$：治疗可能只延长「长生存者」的尾部（$\tau=0.9$ 的效应大于 $\tau=0.5$），也可能只改善早期（$\tau=0.25$）。这比单一 HR 提供更完整的图景。

**估计**：无删失时，最小化

$$
\sum_{i=1}^n\rho_\tau\left[Y_i-\exp(\boldsymbol\beta_\tau^\top\mathbf Z_i)\right],
\qquad
\rho_\tau(u)=u[\tau-I(u<0)]. \qquad (4.18)
$$

$\rho_\tau$ 叫**检查函数**（check function）：残差为正时斜率 $\tau$，为负时斜率 $\tau-1$。$\tau=1/2$ 时 $\rho_{1/2}(u)=|u|/2$，最小化等价于最小绝对偏差（LAD）；原书 (4.11) 写成 $\sum|Y_i-\exp(\cdot)|$，差一个常数因子 1/2，不影响最小值位置。

**右删失**：不能直接最小化 (4.18)，因为删失者的 $Y_i$ 不是真实分位数。Wang 和 Wang（2009）给每个观测加权：

$$
w_i(F)=
\begin{cases}
\dfrac{\tau-F(C_i\mid\mathbf Z_i)}{1-F(C_i\mid\mathbf Z_i)}, & \Delta_i=0,\ F(C_i\mid\mathbf Z_i)<\tau,\\[6pt]
1, & \Delta_i=1\ \text{或}\ F(C_i\mid\mathbf Z_i)\ge\tau,
\end{cases}
$$

其中 $F$ 可由局部 KM 估计。权重小于 1 的删失者被「部分保留」，权重 1 的观测正常进入；再用 $Y^\infty$（大于所有拟合值的常数）补足删失者未观察到的尾部。完整目标函数见原书 (4.11) 之后的公式（印刷页 94）。

**解释与边界**：$\exp(\beta_\tau)$ 是「协变量每增加 1 单位，第 $\tau$ 分位数变为原来的多少倍」，不是 HR，也不是均值比。不同 $\tau$ 的回归线可能交叉（quantile crossing），需要对 $\beta_\tau$ 加单调约束或后处理；删失分位数回归的方差通常用 Bootstrap；样本量需求比 Cox 更大，因为每个分位数只用到部分信息。

## 4.9 治愈率模型（主线必读）

**临床问题**：某些肿瘤试验里，一部分病人长期无事件，KM 曲线尾部出现平台（$S(\infty)>0$），提示「治愈比例」。标准 Cox 假设 $S(\infty)=0$，有平台时会被迫把「治愈」解释为「风险持续降低」，HR 失真；此时用治愈率模型。

**混合治愈模型**（原书 4.9，印刷页 95）：

$$
T=\eta T^*+(1-\eta)\infty,
\qquad
P(\eta=1\mid\mathbf X)=\theta(\mathbf X)=\frac{e^{\boldsymbol\gamma^\top\mathbf X}}{1+e^{\boldsymbol\gamma^\top\mathbf X}},
$$

$$
S_{\mathrm{pop}}(t\mid\mathbf Z,\mathbf X)=1-\theta(\mathbf X)+\theta(\mathbf X)S(t\mid\mathbf Z). \qquad (4.19)
$$

$\eta=0$ 表示「永不事件」（治愈/免疫），$\eta=1$ 表示仍会事件；$1-\theta(\mathbf X)$ 是治愈比例，$S(t\mid\mathbf Z)$ 是未治愈者的条件生存。$\theta$ 常用 logistic 回归建模，$S$ 可用 Weibull/Cox 等。

**比例风险治愈模型 / 促进时间模型**（原书 (4.12)，印刷页 95）：

$$
S_{\mathrm{pop}}(t\mid\mathbf Z)=\exp[-\theta(\mathbf Z)F(t)],\qquad
\theta(\mathbf Z)=e^{\boldsymbol\beta^\top\mathbf Z}, \qquad (4.20)
$$

其中 $F(t)$ 是基准累积分布。治愈比例为

$$
\lim_{t\to\infty}S_{\mathrm{pop}}(t\mid\mathbf Z)=e^{-\theta(\mathbf Z)}>0,
$$

总体风险为 $\lambda_{\mathrm{pop}}(t\mid\mathbf Z)=\theta(\mathbf Z)f(t)$。与混合模型相比，促进时间模型的治愈比例由 $\theta$ 直接决定，解释更简洁；混合模型允许治愈比例与未治愈生存分别用不同协变量。

**手算例**：混合模型 $\theta=0.6$，治愈比例 $1-\theta=0.4$；促进时间模型 $\theta=1$，治愈比例 $e^{-1}=0.368$。若随访到 $t$ 时 $S(t)=0.2$，混合模型 $S_{\mathrm{pop}}=0.4+0.6\cdot0.2=0.52$，促进时间模型 $S_{\mathrm{pop}}=e^{-1\cdot(1-0.2)}=e^{-0.8}=0.449$（这里用 $F=1-S=0.8$）。两者都能产生平台，但平台高度与协变量关系不同。

**不可辨识性**：若随访不够长，平台可能只是「还没观察到事件」，$\pi$ 与 $S_u$ 的尾部无法分开；数据只能告诉你「到最长随访为止的生存」，不能告诉你「永远不事件的比例」。需要足够长期随访（平台稳定）、外部治愈率信息或强先验；否则应报告「KM 尾部平台」而非断言「治愈」。这是监管审阅里常见的争议点，也是本讲「待核」的来源之一。

**边界**：治愈是**统计治愈**（长期无事件），不等于生物学治愈；竞争风险下「治愈」可能只是「死于其他原因前未发生目标事件」；治愈模型与 Cox + frailty、竞争风险模型的选择要看临床问题与随访长度。

## 4.10 方法对照与设计决策

| 方法 | 估计目标 | 关键假设 | 输出 | 适用 | 失效 |
|---|---|---|---|---|---|
| KM | $S(t)$ | 独立删失 | 曲线、中位、RMST | 描述、单组 | 信息性删失、竞争风险 |
| Nelson–Aalen | $H(t)$ | 独立删失 | 累积风险 | 可加模型、复发事件 | 同上 |
| Log-rank | 组间 $S$ 差异 | 独立删失、PH 下最高效 | $p$ 值 | 随机对照、比例风险 | 曲线交叉、延迟效应 |
| 指数 | $\lambda$、中位 | 恒定风险 | 率、中位 | 事件数公式、简单基线 | 风险随时间变 |
| Weibull | $\lambda,\gamma$ | 单调风险 | 形状、中位 | 术后/器械 | 非单调风险 |
| Cox PH | $\ln$HR | PH、独立删失 | HR/CI、基线 | 多变量、观察性 | PH 违反、分离 |
| 分层 Cox | 层内 $\ln$HR | 层内 PH | 调整 HR | 分层因素违反 PH | 层太多、层内信息少 |
| 可加风险 | 风险差 $\beta$ | 加性、独立删失 | 绝对风险差 | 绝对风险、公共卫生 | 负风险、软件少 |
| AFT | 时间倍数 $e^{-\beta}$ | 指定误差分布（半参可放宽） | 时间比、中位比 | 时间缩放、临床沟通 | 分布误设、治愈平台 |
| 加速风险 | 延迟效应 | 起点相同、时间缩放 | $\beta,\gamma$ | 免疫治疗延迟起效 | 估计复杂、软件少 |
| 分位数回归 | 条件分位数 | 删失权重、分位数模型 | 分位数比 | 尾部/异质性效应 | 分位数交叉、样本量大 |
| 治愈模型 | 治愈比例 + 未治愈生存 | 足够随访、可辨识 | 治愈率、平台 | 长期平台 | 随访不足、竞争风险 |

**设计清单**：

1. 终点定义、时间原点、事件/删失规则是否写清？
2. 主要分析是 ITT 还是 PP？删失是否可能信息性？
3. 预期事件数是多少？按 Schoenfeld 公式反推的招募/随访是否可行？
4. PH 是否合理？若不确定，是否预设 RMST/分时段 HR/加权 Log-rank？
5. 竞争风险是否存在？主要分析用 cause-specific 还是 Fine–Gray？
6. 是否有治愈平台的可能？随访是否足够长？
7. 中期分析按事件数还是日历时间触发（第 12 章）？
8. 报告是否包含 KM 曲线、风险人数表、中位/RMST、HR/CI、PH 诊断？

**与后续章节的接口**：

- 第 6 章适应性随机化：若终点是生存，随机化后的延迟效应会影响后验/频率学比较；
- 第 7、9 章剂量探索：DLT 常是「时间到毒性」，延迟型毒性正是生存分析（第 8 章）；
- 第 10 章二期：PFS/ORR 的选择与样本量；
- 第 11 章三期：事件数样本量、非劣效界值、期中分析；
- 第 12 章成组序贯：信息分数按事件数累积，而非日历时间。

---

## 交互演示：图 4.1　带删失小样本的 KM 阶梯曲线

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 4.1　6 人带删失数据的 KM 曲线与风险表</p>
    <p class="viz-sub">切换删失位置，看阶梯曲线怎么变；每一步的风险集、事件数、生存率在读数栏列出。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c4-case">数据情形</label>
        <select id="c4-case">
          <option value="0">2,3+,4,5+,6,8 （4 事件）</option>
          <option value="1">2,3+,4,5+,6+,8+（2 事件）</option>
          <option value="2">2+,3+,4,5,6,8 （4 事件，早删失）</option>
        </select>
      </div>
    </div>
    <div id="c4-fig1"></div>
    <div class="viz-readout" id="c4-readout1"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c4-fig1");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var sel = document.getElementById("c4-case"), out = document.getElementById("c4-readout1");
    var CASES = [
      [[2,0],[3,1],[4,0],[5,1],[6,0],[8,0]],  // [时间, 是否删失(1=删失)]
      [[2,0],[3,1],[4,0],[5,1],[6,1],[8,1]],
      [[2,1],[3,1],[4,0],[5,0],[6,0],[8,0]]
    ];
    function km(data) {
      var times = data.map(function (d) { return d[0]; }).sort(function (a, b) { return a - b; });
      var uniq = times.filter(function (t, i) { return i === 0 || t !== times[i - 1]; });
      var S = 1, pts = [[0, 1]], rows = [];
      uniq.forEach(function (t) {
        var atRisk = data.filter(function (d) { return d[0] >= t; }).length;
        var ev = data.filter(function (d) { return d[0] === t && d[1] === 0; }).length;
        var cen = data.filter(function (d) { return d[0] === t && d[1] === 1; }).length;
        if (ev > 0) { S = S * (1 - ev / atRisk); pts.push([t, S]); }
        rows.push({ t: t, n: atRisk, ev: ev, cen: cen, S: S });
      });
      return { pts: pts, rows: rows, S: S };
    }
    function draw() {
      var data = CASES[+sel.value], r = km(data);
      var pts = r.pts, last = pts[pts.length - 1];
      pts.push([9, last[1]]);
      var chart = new C.Chart(host, { height: 320, xDomain: [0, 9], yDomain: [0, 1.05],
        xLabel: "时间 t", yLabel: "S(t)", xTicks: 6, yTicks: 5,
        xFormat: function (v) { return C.fmt(v, 0); }, yFormat: function (v) { return C.fmt(v, 2); } });
      chart.setScales([0, 9], [0, 1.05]).axes();
      chart.step(pts, { color: "var(--series-1)", width: 2.6 });
      data.forEach(function (d) {
        if (d[1] === 1) chart.vline(d[0], { color: "var(--series-2)", dash: "2 3" });
      });
      var tbl = "<table><thead><tr><th>t</th><th>风险集 n</th><th>事件 d</th><th>删失 c</th><th>S(t)</th></tr></thead><tbody>";
      r.rows.forEach(function (q) {
        tbl += "<tr><td>" + q.t + "</td><td>" + q.n + "</td><td>" + q.ev + "</td><td>" + q.cen + "</td><td>" + C.fmt(q.S, 3) + "</td></tr>";
      });
      tbl += "</tbody></table>";
      out.innerHTML = "<p><strong>KM 终值 $S(8)=" + C.fmt(r.S, 3) + "$</strong>，橙色竖线标记删失时刻。</p>" +
        tbl +
        "<p>切到情形 2（更多删失）：事件数从 4 降到 2，阶梯下降更少、曲线更高——但这是「观察不足」不是「药更好」。若错误地把删失者当未发生事件直接算比例，会系统性高估生存。</p>";
    }
    sel.onchange = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认情形，先按公式手算 $t=2$：$n=6,d=1\Rightarrow S=5/6=0.833$，核对表格首行。(2) 切到情形 2（更多删失），预测终值 $S(8)$ 会升还是降。(3) 切到情形 3（早删失多、事件集中在后），看前期风险集怎么被删失削薄。

**最后解释**：KM 是乘积限 $\hat S(t)=\prod_{t_j\le t}(1-d_j/n_j)$；删失只在「退出风险集」时起作用，不产生阶梯下降。信息性删失（重病人先失访）会让这个机制失效——这是 4.1 的硬假设。

## 交互演示：图 4.2　指数 / Weibull 的 $S(t)$ 与 $h(t)$

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 4.2　指数与 Weibull：风险函数形状决定生存曲线</p>
    <p class="viz-sub">调 $\lambda$ 与形状 $\gamma$，看 $h(t)=\lambda\gamma t^{\gamma-1}$ 与 $S(t)=e^{-\lambda t^\gamma}$。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c4-lam">尺度 $\lambda$ <output id="c4-lam-out">0.30</output></label>
        <input type="range" id="c4-lam" min="0.05" max="1" step="0.05" value="0.3">
      </div>
      <div class="ctl">
        <label for="c4-gam">形状 $\gamma$ <output id="c4-gam-out">1.0</output></label>
        <input type="range" id="c4-gam" min="0.4" max="2.5" step="0.1" value="1">
      </div>
    </div>
    <div id="c4-fig2"></div>
    <div class="viz-readout" id="c4-readout2"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c4-fig2");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var lIn = document.getElementById("c4-lam"), gIn = document.getElementById("c4-gam"),
        out = document.getElementById("c4-readout2");
    function draw() {
      var lam = +lIn.value, gam = +gIn.value;
      document.getElementById("c4-lam-out").textContent = C.fmt(lam, 2);
      document.getElementById("c4-gam-out").textContent = C.fmt(gam, 1);
      var S = [], h = [], tmax = 6, ymax = 0;
      for (var j = 0; j <= 200; j++) {
        var t = tmax * j / 200;
        var H = lam * Math.pow(Math.max(t, 1e-9), gam);
        var s = Math.exp(-H), hh = lam * gam * Math.pow(Math.max(t, 1e-6), gam - 1);
        S.push([t, s]); h.push([t, hh]); ymax = Math.max(ymax, hh);
      }
      ymax = Math.min(ymax, 3);
      var chart = new C.Chart(host, { height: 320, xDomain: [0, tmax], yDomain: [0, 1.05],
        xLabel: "时间 t", yLabel: "S(t) / h(t)（右轴缩放）", xTicks: 6, yTicks: 5,
        xFormat: function (v) { return C.fmt(v, 0); }, yFormat: function (v) { return C.fmt(v, 2); } });
      chart.setScales([0, tmax], [0, 1.05]).axes();
      chart.line(S, { color: "var(--series-1)", width: 2.6 });
      var hs = h.map(function (q) { return [q[0], Math.min(q[1] / ymax, 1) * 0.9]; });
      chart.line(hs, { color: "var(--series-2)", width: 2.2, dash: "4 3" });
      var med = Math.pow(Math.log(2) / lam, 1 / gam);
      chart.vline(med, { color: "var(--accent)", dash: "3 3", label: "中位生存" });
      var shape = gam < 1 ? "递减（早期风险高）" : gam === 1 ? "恒定（指数分布）" : "递增（老化/恶化）";
      out.innerHTML = "<p><strong>$\\lambda=" + C.fmt(lam, 2) + ",\\ \\gamma=" + C.fmt(gam, 1) + "$，风险函数 " + shape + "</strong></p>" +
        "<p>中位生存 $t_{0.5}=(\\ln2/\\lambda)^{1/\\gamma}=" + C.fmt(med, 3) + "$；蓝线 $S(t)$，橙虚线 $h(t)$（已缩放到同图）。</p>" +
        "<p>把 $\\gamma$ 拉到 1：橙线变水平，就是 4.3 的指数模型；拉到 >1：风险随时间升，恒定 $\\lambda$ 的指数模型会明显误设。第 4.4 节的 Cox 正是为了不指定这个 $h_0(t)$ 形状。</p>";
    }
    lIn.oninput = gIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) $\gamma=1$ 时先猜 $h(t)$ 是水平线吗（是，就是指数）。(2) 把 $\gamma$ 拉到 2，预测中位生存往哪走、$S(t)$ 下降变快还是慢。(3) 把 $\lambda$ 翻倍，看 $t_{0.5}$ 是否按公式缩小。

**最后解释**：形状参数 $\gamma$ 决定风险随时间怎么变；指数只是 $\gamma=1$ 的特例。真实数据若明显非恒定风险，用指数模型会把「早期/晚期差异」抹成一个 $\lambda$。

## 交互演示：图 4.3　Log-rank 的 2×2 风险表手算

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 4.3　Log-rank：每个事件时刻的「观察 - 期望」</p>
    <p class="viz-sub">调两组风险集人数与事件数，看超几何期望、方差贡献与累计 Z。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c4-n1">试验组风险集 n1 <output id="c4-n1-out">10</output></label>
        <input type="range" id="c4-n1" min="5" max="40" step="1" value="10">
      </div>
      <div class="ctl">
        <label for="c4-n0">对照组风险集 n0 <output id="c4-n0-out">10</output></label>
        <input type="range" id="c4-n0" min="5" max="40" step="1" value="10">
      </div>
      <div class="ctl">
        <label for="c4-d1">本时刻试验组事件 d1 <output id="c4-d1-out">0</output></label>
        <input type="range" id="c4-d1" min="0" max="6" step="1" value="0">
      </div>
      <div class="ctl">
        <label for="c4-d0">本时刻对照组事件 d0 <output id="c4-d0-out">2</output></label>
        <input type="range" id="c4-d0" min="0" max="6" step="1" value="2">
      </div>
    </div>
    <div id="c4-fig3"></div>
    <div class="viz-readout" id="c4-readout3"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c4-fig3");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var ids = ["c4-n1", "c4-n0", "c4-d1", "c4-d0"], out = document.getElementById("c4-readout3");
    function draw() {
      var n1 = +document.getElementById(ids[0]).value, n0 = +document.getElementById(ids[1]).value,
          d1 = +document.getElementById(ids[2]).value, d0 = +document.getElementById(ids[3]).value;
      ["c4-n1","c4-n0","c4-d1","c4-d0"].forEach(function (id) {
        document.getElementById(id + "-out").textContent = document.getElementById(id).value;
      });
      var nj = n1 + n0, d = d1 + d0;
      // 约束：d1<=n1, d0<=n0, d<=nj
      d1 = Math.min(d1, n1, d); d0 = Math.min(d0, n0, d - d1); d = d1 + d0;
      var E = n1 * d / nj;
      var V = nj > 1 ? n1 * n0 * d * (nj - d) / (nj * nj * (nj - 1)) : 0;
      var OE = d1 - E, Z = V > 0 ? OE / Math.sqrt(V) : 0;
      var chart = new C.Chart(host, { height: 260, xDomain: [-3, 3], yDomain: [0, 3],
        xLabel: "Z 方向（观察-期望）", yLabel: "", xTicks: 6, yTicks: 3,
        xFormat: function (v) { return C.fmt(v, 0); }, yFormat: function () { return ""; } });
      chart.setScales([-3, 3], [0, 3]).axes();
      chart.vline(0, { color: "var(--ink-3)", dash: "3 3", label: "H0" });
      chart.hline(1.5, { color: "var(--line)" });
      chart.line([[0, 1.5], [Math.max(-3, Math.min(3, Z)), 1.5]], { color: "var(--series-2)", width: 6 });
      chart.dots([[Math.max(-3, Math.min(3, Z)), 1.5]], { color: "var(--series-2)", r: 6 });
      out.innerHTML = "<p><strong>风险集 $n_1=" + n1 + ",\\ n_0=" + n0 + "$，事件 $d_1=" + d1 + ",\\ d_0=" + d0 + "$</strong></p>" +
        "<p>超几何期望 $E(d_1)=n_1 d/n=" + C.fmt(E, 3) + "$；方差贡献 $V=" + C.fmt(V, 4) + "$；本时刻 $O-E=" + C.fmt(OE, 3) + "$，$Z=" + C.fmt(Z, 3) + "$。</p>" +
        "<p>把所有事件时刻的 $O-E$ 与 $V$ 分别累加，得总 $Z=\\sum(O-E)/\\sqrt{\\sum V}$。把 $d_1$ 从 0 拉到 $d$：试验组事件越多，$O-E$ 越正、越倾向「试验组风险高」；曲线交叉时正负贡献会抵消，Log-rank 失效。</p>";
    }
    ids.forEach(function (id) { document.getElementById(id).oninput = draw; });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 $n_1=n_0=10,d_1=0,d_0=2$，先手算 $E=1,V=100\cdot2\cdot18/(400\cdot19)=0.474,O-E=-1,Z\approx-1.45$，核对读数。(2) 把 $d_1$ 拉到 2、$d_0$ 到 0，看 $Z$ 翻号。(3) 把 $n_1$ 拉到 30、$n_0$ 留 10，看期望与方差怎么变。

**最后解释**：Log-rank 不假定生存曲线形状，只把每个事件时刻当一张 2×2 超几何表；对「比例风险恒定」最有效，对曲线交叉几乎没功效。

## 交互演示：图 4.4　Cox 偏似然：4 人 4 事件的手算例子

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 4.4　Cox 偏似然：4 人 4 事件的偏似然与 MLE</p>
    <p class="viz-sub">切换第 2 位受试者的协变量，观察偏似然峰从内点移到边界（分离）。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c4-x2">第 2 位受试者 x <output id="c4-x2-out">0</output></label>
        <input type="range" id="c4-x2" min="0" max="1" step="1" value="0">
      </div>
    </div>
    <div id="c4-fig4"></div>
    <div class="viz-readout" id="c4-readout4"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c4-fig4");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var xIn = document.getElementById("c4-x2"), out = document.getElementById("c4-readout4");
    var times = [1, 2, 3, 4];
    function pll(b, x) {
      var s = 0;
      for (var i = 0; i < 4; i++) {
        var den = 0;
        for (var j = 0; j < 4; j++) if (times[j] >= times[i]) den += Math.exp(x[j] * b);
        s += x[i] * b - Math.log(den);
      }
      return s;
    }
    function draw() {
      var x2 = +xIn.value;
      document.getElementById("c4-x2-out").textContent = x2;
      var x = [1, x2, 1, 0];
      var pts = [], lmax = -Infinity, bmax = -3;
      for (var j = 0; j <= 240; j++) {
        var b = -3 + 6 * j / 240;
        var l = pll(b, x);
        if (l > lmax) { lmax = l; bmax = b; }
        pts.push([b, l]);
      }
      var sep = x2 === 1;
      var bhat = sep ? 3 : bmax;
      var base = lmax - 8;
      var show = pts.map(function (q) { return [q[0], Math.max(0, q[1] - base)]; });
      var chart = new C.Chart(host, { height: 300, xDomain: [-3, 3], yDomain: [0, 8.2],
        xLabel: "beta = ln(HR)", yLabel: "相对偏对数似然", xTicks: 6, yTicks: 5,
        xFormat: function (v) { return C.fmt(v, 1); }, yFormat: function (v) { return C.fmt(v, 0); } });
      chart.setScales([-3, 3], [0, 8.2]).axes();
      chart.area(show, { color: "var(--series-1)", opacity: 0.12 });
      chart.line(show, { color: "var(--series-1)", width: 2.4 });
      chart.vline(bhat, { color: "var(--accent)", dash: "3 3", label: sep ? "边界 +∞" : "MLE" });
      var score0 = (pll(1e-4, x) - pll(-1e-4, x)) / 2e-4;
      if (!sep) {
        var h = 1e-3;
        var info = -(pll(bhat + h, x) - 2 * pll(bhat, x) + pll(bhat - h, x)) / (h * h);
        var se = Math.sqrt(1 / info);
        var lo = Math.exp(bhat - 1.96 * se), hi = Math.exp(bhat + 1.96 * se);
        out.innerHTML = "<p><strong>$x=(1,0,1,0)$：$\\hat\\beta=" + C.fmt(bhat, 3) + "$，$\\HR=" + C.fmt(Math.exp(bhat), 3) + "$</strong></p>" +
          "<p>score 在 $\\beta=0$ 处为 " + C.fmt(score0, 3) + "，$\\se(\\hat\\beta)=" + C.fmt(se, 3) + "$，95% CI $[" + C.fmt(lo, 3) + "," + C.fmt(hi, 3) + "]$（HR 尺度）。4 个事件只给这么宽区间——小样本 Cox 的常态。</p>";
      } else {
        out.innerHTML = "<p><strong>$x=(1,1,1,0)$：偏似然单调增，MLE 在 $+\\infty$（分离）</strong></p>" +
          "<p>除最后一位（唯一 x=0）外，所有事件者都是 x=1；每个事件时刻的因子都随 $\\beta$ 增大而趋近 1，score 始终为正（$\\beta=0$ 处 " + C.fmt(score0, 3) + "）。软件会报很大的 $\\hat\\beta$ 与标准误，或直接不收敛。处理：Firth 惩罚、弱先验、合并类别或增加事件。</p>";
      }
    }
    xIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 $x=(1,0,1,0)$，先猜 HR 大于还是小于 1（偏似然给的 $\hat\beta\approx0.94$，HR≈2.56）。(2) 把第 2 位改成 $x=1$，预测曲线峰会不会消失。(3) 观察 score 在 $\beta=0$ 处始终为正：这说明数据倾向「x 增加风险」，但小样本的区间极宽。

**最后解释**：Cox 偏似然只问「给定风险集，事件为何落在这个人身上」，$h_0(t)$ 自动抵消；同一套「信息不足 → 估计发散」的边界，在第 3 章完全分离、第 7 章小样本剂量探索里反复出现。单事件风险集必然单调（MLE 在边界），有限 MLE 需要冲突信息（事件者里既有 x=1 也有 x=0）。

## 案例

### 案例 4.1　6 人小样本的完整走查（教学构造，非原书数据）

某试验 6 名病人的随访（单位：月）为 $(2,3^+,4,5^+,6,8)$，其中 $+$ 为删失；分组为试验组 3 人 $(2,4,6)$、对照组 3 人 $(3^+,5^+,8)$。用全章工具走一遍：

1. **KM（4.1.6）**：事件时刻 2、4、6、8；风险集依次 6、4、2、1；$\hat S(2)=5/6=0.833$，$\hat S(4)=0.833\times3/4=0.625$，$\hat S(6)=0.625\times1/2=0.3125$，$\hat S(8)=0$。$t=3,5$ 的删失只削薄后续风险集，不产生下降。中位生存为 6 月；RMST(8)=5.542 月。
2. **指数模型（4.3）**：$D=4$，$T^+=28$，$\hat\lambda=0.1429$，$\se=0.0714$，中位生存 4.85 月；Wald 95% CI $[0.003,0.283]$，精确 CI $[0.039,0.366]$。它等价于「假定风险恒定」的平滑版，与 KM 阶梯有差别（中位 4.85 vs 6，RMST 4.77 vs 5.54）。
3. **Log-rank（4.2）**：按组别逐时刻填 2×2 表。$t=2$：$n_1=3,n_0=3,d_1=1,d_0=0$，$E=0.5,V=0.25$，$O-E=0.5$；$t=4$：$n_1=2,n_0=2,d_1=1,d_0=0$，$E=0.5,V=0.25$，$O-E=0.5$；$t=6$：$n_1=1,n_0=1,d_1=1,d_0=0$，$E=0.5,V=0.25$，$O-E=0.5$；$t=8$：$n_1=0,n_0=1,d_0=1$，$O-E=0,V=0$。合计 $O_1-E_1=1.5$，$V=0.75$，$Z=1.732$，双侧 $p=0.083$。方向提示试验组事件偏多，但 $n$ 极小，不能下结论。
4. **Cox（4.4）**：以组别为协变量，治疗组事件 3 例、对照组 1 例；最后一个事件时刻风险集只剩对照组，偏似然随 $\beta$ 增大而趋近 1，出现**分离**，$\hat\beta$ 发散，不能报有限的 HR。正确做法是只报 KM/Log-rank 与描述性结果，或加 Firth 惩罚并明确标注探索性。
5. **边界与对比**：若删失其实是「病情恶化者失访」（信息性删失），以上全部高估生存；若真实风险早期高后期低（Weibull $\gamma<1$），指数 $\lambda$ 与恒定 HR 都误设，应改 Weibull/AFT 或分段 HR；若尾部出现平台，考虑治愈率模型（4.9）。第 11 章按事件数算样本量、第 12 章按累积信息定期中分析，都建立在这些量上。

### 案例 4.2　两组 PFS 试验的 KM、Log-rank 与 Cox（教学构造，非原书数据）

某二期肿瘤试验，试验组 A 与对照组 B 各 6 人，随访时间（月）与事件如下（$+$ 为删失）：

- A：$3,5,7^+,9,11,14$（5 个事件）
- B：$2,4,6,8^+,10,12^+$（4 个事件）

**KM**：A 组事件时刻 3、5、9、11、14，生存率依次 $0.833,0.667,0.444,0.222,0$，中位 9 月；B 组事件时刻 2、4、6、10，生存率依次 $0.833,0.667,0.500,0.250$，中位 6 月。曲线在 6 月后分开，A 组更高，但样本小、区间宽。

**Log-rank**：9 个事件时刻的 $O-E$ 与 $V$ 如下（$t=14$ 时风险集只剩 A 组 1 人，$V=0$，该时刻不提供信息）：

| $t$ | $n_1$ | $n_0$ | $d_1$ | $d_0$ | $E$ | $V$ | $O-E$ |
|---|---|---|---|---|---|---|---|
| 2 | 6 | 6 | 0 | 1 | 0.500 | 0.250 | −0.500 |
| 3 | 6 | 5 | 1 | 0 | 0.545 | 0.248 | 0.455 |
| 4 | 5 | 5 | 0 | 1 | 0.500 | 0.250 | −0.500 |
| 5 | 5 | 4 | 1 | 0 | 0.556 | 0.247 | 0.444 |
| 6 | 4 | 4 | 0 | 1 | 0.500 | 0.250 | −0.500 |
| 9 | 3 | 2 | 1 | 0 | 0.600 | 0.240 | 0.400 |
| 10 | 2 | 2 | 0 | 1 | 0.500 | 0.250 | −0.500 |
| 11 | 2 | 1 | 1 | 0 | 0.667 | 0.222 | 0.333 |
| 14 | 1 | 0 | 1 | 0 | 1.000 | 0 | 0 |

合计 $O_1-E_1=-0.368$，$V=1.957$，$Z=-0.263$，双侧 $p\approx0.793$。点估计方向是 A 组事件略少，但完全没有统计学证据。

**Cox**：以组别（A=1）为协变量，偏似然数值解 $\hat\beta=-0.187$，$\HR=0.830$，$\se(\hat\beta)=0.712$，95% CI $[0.206,3.35]$，Wald $p=0.793$。HR 的 CI 跨 0.2–3.3，说明 9 个事件的信息量只够排除极大的效应。

**PH 诊断**：两组 KM 曲线在 6 月后分开，log-log 图大致平行但样本太小，无法可靠判断；应报「PH 假设未检验/探索性」，而不是硬套单一 HR。若后续更大样本显示延迟分离，改用 RMST 或加权 Log-rank。

**结论**：这是一次「方向对但证据不足」的典型二期结果。正确报告是 KM 曲线 + 风险人数 + 中位 + Log-rank $p$ + HR/CI + 明确的探索性标注；不能因为 HR<1 就宣称有效，也不能因为 $p=0.79$ 就断言「无效」——样本量根本不足以区分。

## 原书例题精讲

### 例 4.1　原书 (4.1) 的 KM 与 Greenwood（印刷页 84–85）

原书给出 $\hat S(t)=\prod_{t_j\le t}(1-D_j/R_j)$ 与 Greenwood 方差。用 6 人数据代入：风险集 6、4、2、1，$d_j=1$，得 $\hat S=(5/6)(3/4)(1/2)(0)=0$；$t=6$ 处 Greenwood 和 $0.0333+0.0833+0.5=0.6167$，$\se=0.3125\sqrt{0.6167}=0.245$。要点：**风险集是每个事件时刻仍在随访的人数**，删失者只影响之后的 $R_j$；最后一步 $R_j-d_j=0$ 时 Greenwood 公式无定义，软件会置零或缺失。原书公式两侧的竖线是 OCR 伪影，不是绝对值。

### 例 4.2　原书 4.3 的指数 MLE（印刷页 88–89）

原书似然 $L(\lambda\mid D)=\prod_i\lambda^{\Delta_i}e^{-\lambda X_i}$，得分 $U=D/\lambda-T^+$，MLE $\hat\lambda=D/T^+$，样本信息 $I_n=D/\lambda^2$。代入 $D=4,T^+=28$：$\hat\lambda=0.1429$，$\se=0.0714$，中位 4.852。原书没有展开置信区间；本讲补了 Wald 与泊松精确区间，并指出 $D$ 很小时 Wald 下界贴近 0、覆盖不足，应优先精确区间。这个例子也说明「事件数决定精度」：同样 6 个人，若事件数从 4 降到 2，$\se$ 会从 $0.071$ 升到约 $0.101$。

### 例 4.3　原书 (4.3) 的 Cox 得分与偏似然（印刷页 90）

原书得分函数 $\mathbf U_n(\beta)=\sum_i\Delta_i[\mathbf Z_i-\frac{\sum_j Y_j e^{\beta^\top Z_j}\mathbf Z_j}{\sum_j Y_j e^{\beta^\top Z_j}}]$。用 4 人 4 事件、$Z=(1,0,1,0)$ 的数据：每个事件时刻的风险集为 $\{1,2,3,4\},\{2,3,4\},\{3,4\},\{4\}$，偏似然为 $\frac{e^\beta}{2e^\beta+2}\cdot\frac{1}{e^\beta+2}\cdot\frac{e^\beta}{e^\beta+1}\cdot1$。令得分为 0 得 $e^{2\beta}-e^\beta-4=0$，$\hat\beta=0.941$，$\HR=2.56$，$\se=1.24$，95% CI $[0.23,29.1]$。要点：偏似然只用事件时刻的相对信息；4 个事件给出极宽区间；若所有事件者同属一组且风险集有对照，则分离、MLE 发散。

## 练习

<div class="exercise">
<div class="ex-num">练习 4.1　概念：删失为什么不能删</div>
<p>某试验 100 人，20 人随访结束仍未进展。有人把删失者剔除，只用 80 人算「中位无进展生存」。错在哪？给正确做法。</p>
<details><summary>展开答案</summary>
<div><p>错在丢弃了「这 20 人至少活过了各自随访时间」的信息，且样本变成「条件于发生事件者」，会系统性低估生存、高估风险。正确：用 KM（把删失者保留在删失前的风险集、之后退出）、或在似然里让删失者贡献 $S(y_i)$。前提是<strong>非信息性删失</strong>；若重病人更容易失访，连 KM 都偏，需敏感性分析或联合建模。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.2　推导：$S, h, H$ 三者关系</div>
<p>由 $h(t)=f(t)/S(t)$ 推导 $H(t)=-\ln S(t)$，并用 Weibull $h(t)=\lambda\gamma t^{\gamma-1}$ 给 $S(t)$ 与中位生存。</p>
<details><summary>展开答案</summary>
<div><p>$f(t)=-S'(t)$，故 $h(t)=-S'(t)/S(t)=-\frac{\dd}{\dd t}\ln S(t)$，积分 $H(t)=\int_0^t h=\ln S(0)-\ln S(t)=-\ln S(t)$（$S(0)=1$），$S=e^{-H}$。Weibull：$H(t)=\lambda t^\gamma$，$S(t)=e^{-\lambda t^\gamma}$；中位生存解 $e^{-\lambda t^\gamma}=0.5\Rightarrow t=(\ln2/\lambda)^{1/\gamma}$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.3　推导：含删失的指数似然与 MLE</div>
<p>由 $L=\prod h(y_i)^{\delta_i}S(y_i)$ 推导 $\hat\lambda=D/T^+$ 与 $\mathrm{se}(\hat\lambda)=\hat\lambda/\sqrt D$，并说明「事件数决定精度」。</p>
<details><summary>展开答案</summary>
<div><p>$h=\lambda,S=e^{-\lambda y}$，故 $L=\lambda^{D}e^{-\lambda\sum y_i}$，$\ell=D\ln\lambda-\lambda T^+$，$U=D/\lambda-T^+=0\Rightarrow\hat\lambda=D/T^+$。$\ell''=-D/\lambda^2$，$\mathcal I=D/\lambda^2$，$\mathrm{se}=\lambda/\sqrt D=\hat\lambda/\sqrt D$。精度只依赖事件数 $D$、不直接依赖人数，所以第 11 章生存试验按「需要的事件数」而非「招募人数」定样本量，第 12 章信息 $\mathcal I_k$ 随累积事件增长。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.4　推导：Cox 偏似然为何消掉 $h_0$</div>
<p>写出事件时刻 $t_j$、风险集 $R_j$ 下「恰是个体 $i$ 发病」的条件概率，说明 $h_0$ 如何抵消。</p>
<details><summary>展开答案</summary>
<div><p>$P(i\text{ 发病}\mid R_j,\text{恰 1 人发病})=\frac{h_0(t_j)e^{\mathbf x_i^\top\beta}}{\sum_{k\in R_j}h_0(t_j)e^{\mathbf x_k^\top\beta}}=\frac{e^{\mathbf x_i^\top\beta}}{\sum_{k\in R_j}e^{\mathbf x_k^\top\beta}}$。$h_0(t_j)$ 是公因子，分子分母同时约掉，故无需估计基线风险（半参数）。把所有 $t_j$ 连乘得 $L_p(\beta)$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.5　反例与边界：PH 假设违反</div>
<p>新药组早期死亡风险高、后期反而低，两组的 KM 曲线交叉。报「HR=0.85，p=0.03」有什么问题？</p>
<details><summary>展开答案</summary>
<div><p>Cox 的单一 HR 假设风险比不随时间变；曲线交叉时该假设明显不成立，HR 是时间上的加权平均，既可能掩盖早期危害，也可能被后期获益拉低。Log-rank 也会因正负贡献抵消而低功效。应报分时段 HR / 时依协变量 Cox、RMST 差异或加权 Log-rank，并画出曲线与置信带。监管审阅尤其警惕「用单个 HR 掩盖交叉」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.6　反例与边界：信息性删失与竞争风险</div>
<p>各给一个让标准 KM/Cox 失效的具体情形，并说明偏的方向。</p>
<details><summary>展开答案</summary>
<div><p>信息性删失：病情恶化者更易失访 → 留下的是较健康者 → KM 高估生存、Cox 低估风险。竞争风险：研究「死于本病」，但病人先死于心血管病（competing event），把其当普通删失会用 $1-\mathrm{KM}$ 高估本病累积发生率；应选特定原因风险 / Fine–Gray 模型。两者都破坏「$C\perp T$ / 单一种类事件」假设。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.7　数值/代码：6 人 KM 与指数 MLE</div>
<p>数据 $(2,3^+,4,5^+,6,8)$。手算 KM 各步与 $\hat\lambda,\mathrm{se}$，写 R 代码核对（不许用 `survival` 包）。</p>
<details><summary>展开答案</summary>
<div><p>事件时刻 2/4/6/8，风险集 6/4/2/1，$S=0.833,0.625,0.3125,0$。$D=4,T^+=28$，$\hat\lambda=0.1429$，$\mathrm{se}=0.0714$。R：用 `unique(sort(time))` 循环算 `at_risk=sum(t>=tj)`、`d=sum(t==tj & event)`、`S=S*(1-d/at_risk)`；MLE 用 `D/sum(t)`。见 `code/chapter-04.R` 第 1–2 节。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.8　数值/代码：Log-rank 手算</div>
<p>某时刻 $n_1=10,n_0=10,d_1=0,d_0=2$。算该时刻 $E,V,O-E,Z$；写 R 片段。</p>
<details><summary>展开答案</summary>
<div><p>$n=20,d=2$，$E=10\cdot2/20=1$，$V=\frac{10\cdot10\cdot2\cdot18}{20^2\cdot19}=0.4737$，$O-E=-1$，$Z=-1/0.688=-1.453$。R：<code>n1&lt;-10;n0&lt;-10;d&lt;-2;E&lt;-n1*d/(n1+n0);V&lt;-n1*n0*d*(n1+n0-d)/((n1+n0)^2*(n1+n0-1));(-1)/sqrt(V)</code>。见 `code/chapter-04.R` 第 3 节。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.9　方法对比：Cox vs AFT vs 治愈率</div>
<p>三种情形各选一个最合适的模型：① 风险比近似恒定；② PH 明显违反但「治疗把时间轴拉长」说得通；③ KM 尾部有平台、部分病人长期无事件。</p>
<details><summary>展开答案</summary>
<div><p>① Cox（PH，$h_0$ 不指定）。② AFT（时间加速因子，$\ln T$ 线性），或分位数回归。③ 混合治愈率模型 $S=\pi+(1-\pi)S_u$；注意随访不足时 $\pi$ 与 $S_u$ 尾部不可辨识，须长期随访或先验。选错会把平台误读为「风险持续下降」（Cox）或把交叉误读为恒定 HR。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.10　设计判断：事件数 vs 人数</div>
<p>某生存试验要检验 HR=0.75，方案书写「每组招募 300 人，随访 2 年」。为什么还缺一个关键量？它在第 11、12 章怎么用？</p>
<details><summary>展开答案</summary>
<div><p>缺的是<strong>预期事件数 $D$</strong>：指数/Cox 的精度由 $D$ 决定（练习 4.3），$\mathrm{se}(\ln\mathrm{HR})\approx2/\sqrt D$。招募 300 人若 2 年内只发生 30 例事件，信息量仍很小。第 11 章 11.6 按目标事件数反推样本量/随访长度；第 12 章成组序贯把期中分析安排在「信息分数 $t_k=\mathcal I_k/\mathcal I_K$」达到预设值时，而非固定日历时间。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.11　推导：Greenwood 方差</div>
<p>把每个事件时刻看作条件二项抽样，推导 $\var(\hat S(t))=\hat S(t)^2\sum d_j/[n_j(n_j-d_j)]$，并说明最后一步 $n_j-d_j=0$ 时会发生什么。</p>
<details><summary>展开答案</summary>
<div><p>设 $D_j\sim\mathrm{Bin}(n_j,h_j)$，$\hat h_j=d_j/n_j$，$\var(\hat h_j)=h_j(1-h_j)/n_j\approx d_j(n_j-d_j)/n_j^3$。$\ln\hat S=\sum\log(1-\hat h_j)$，由 Delta 方法 $\var(\ln\hat S)\approx\sum \var(\hat h_j)/(1-h_j)^2=\sum d_j/[n_j(n_j-d_j)]$，故 $\var(\hat S)\approx\hat S^2\var(\ln\hat S)$。最后一步 $n_j=d_j$ 时 $1-\hat h_j=0$，因子为 0、对数发散，Greenwood 增量无定义；软件通常把该步方差置 0 或缺失，KM 曲线也到此归零。小样本末段的标准误因此不可靠。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.12　推导：Nelson–Aalen 方差与 KM 的关系</div>
<p>写出 $\hat H(t)$ 与 $\widehat{\var}[\hat H(t)]$，说明为什么 $e^{-\hat H}$ 与 KM 在小样本下不同、在大样本下接近。</p>
<details><summary>展开答案</summary>
<div><p>$\hat H(t)=\sum_{t_j\le t}d_j/n_j$，$\widehat{\var}[\hat H(t)]=\sum d_j/n_j^2$。$e^{-\hat H}$ 是 Fleming–Harrington 估计；KM 是 $\prod(1-d_j/n_j)$。由 $\log(1-x)=-x-x^2/2-\cdots$，$\log\mathrm{KM}=\sum\log(1-d_j/n_j)\approx-\sum d_j/n_j-\frac12\sum(d_j/n_j)^2$，所以 $\mathrm{KM}\approx e^{-\hat H}\exp[-\frac12\sum(d_j/n_j)^2]$；差别是 $O(1/n)$ 的二阶项。大样本下每步 $d_j/n_j$ 很小，两者都收敛到 $S$；小样本/大跳幅时 KM 更贴近实际阶梯，NA 更平滑。NA 的方差公式比 Greenwood 简单，适合累积风险与可加模型。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.13　推导：Log-rank 是 Cox 的得分检验</div>
<p>在 Cox 模型只含组别指示 $Z$ 时，写出 $\beta=0$ 处的得分与信息，证明得分检验等于 Log-rank 的 $Z^2$。</p>
<details><summary>展开答案</summary>
<div><p>$\mathbf U(0)=\sum_i\Delta_i[Z_i-\frac{\sum_{j\in R(X_i)}Z_j}{|R(X_i)|}]$。组 1 的每个事件贡献 $1-n_{1j}/n_j$，组 0 的贡献 $0-n_{1j}/n_j$；合计 $\sum_j(d_{1j}-n_{1j}d_j/n_j)=O_1-E_1$。信息 $\mathcal I(0)=\sum_j n_{1j}n_{0j}d_j(n_j-d_j)/[n_j^2(n_j-1)]=\sum V_j$。得分检验 $U(0)^2/\mathcal I(0)=(O-E)^2/V=Z^2$。所以 Log-rank 不假定基线风险，只检验组别系数是否为 0；Cox 额外给 $\ln$HR 的估计与 CI。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.14　数值：Schoenfeld 事件数</div>
<p>双侧 $\alpha=0.05$、90% 功效，检验 HR=0.8 需要多少事件？HR=0.7 呢？若每组招募 400 人、2 年事件率 30%，事件数够吗？</p>
<details><summary>展开答案</summary>
<div><p>$D=4(z_{0.975}+z_{0.9})^2/(\ln\mathrm{HR})^2$。HR=0.8：$4(1.96+1.282)^2/(0.2231)^2=844.1$，取 845 个事件；HR=0.7：$4(3.242)^2/(0.3567)^2=330.4$，取 331 个事件。每组 400 人、2 年事件率 30% 约产生 $800\times0.3=240$ 个事件，远不够 845；要么延长随访、要么增加样本、要么放宽 HR/功效。注意公式假设 PH、等比例分配、无脱落；实际方案还要加上脱落与入组时间的调整。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.15　数值：RMST 与中位数</div>
<p>对 6 人数据 $(2,3^+,4,5^+,6,8)$，算 $\tau=8$ 的 KM RMST 与指数模型 RMST；说明为什么两者不同。</p>
<details><summary>展开答案</summary>
<div><p>KM 阶梯面积：$1\cdot2+0.8333\cdot2+0.625\cdot2+0.3125\cdot2=5.542$ 月。指数 $\hat\lambda=0.1429$：$\mu(8)=(1-e^{-0.1429\cdot8})/0.1429=4.768$ 月。差别来自指数模型强行假定风险恒定：它在早期给出比 KM 更快的下降（$S(2)=0.751$ vs KM 0.833），后期又因指数尾部拖得较长；KM 不假定形状，完全由数据驱动。小样本下 RMST 也受尾部影响，$\tau$ 应事先指定并报告敏感性。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.16　反例与边界：竞争风险与治愈平台</div>
<p>① 研究乳腺癌死亡，20% 病人先死于心血管病；把心血管死亡当删失，$1-\mathrm{KM}$ 会高估还是低估乳腺癌累积死亡率？② 随访 3 年 KM 尾部平台 0.4，能否断言治愈率 40%？</p>
<details><summary>展开答案</summary>
<div><p>① 会高估。KM 把心血管死亡者当作「以后仍可能死于乳腺癌」，继续留在风险集的分母里；实际上他们永远不会死于乳腺癌。正确用 cause-specific hazard 或 Fine–Gray 子分布风险估 CIF，并报告竞争事件。② 不能。平台可能只是「3 年内还没观察到事件」，$\pi$ 与 $S_u$ 的尾部不可辨识；需要更长随访看到平台稳定、外部治愈率信息或强先验。统计治愈也不等于生物学治愈。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.17　设计判断：延迟效应与非比例风险</div>
<p>某免疫治疗试验预期前 3 个月两组风险相同、之后试验组明显更低。方案原计划用 Log-rank 与 Cox HR。你会改什么？</p>
<details><summary>展开答案</summary>
<div><p>标准 Log-rank 与单一 Cox HR 在延迟效应下会低估早期无差异、把后期获益平均掉，功效下降且 HR 难解释。建议：① 主要分析改用 RMST 差异（预设 $\tau$，如 24 月）或加权 Log-rank（FH $p=0,q=1$ 重视后期）；② 预设分时段 HR（0–3 月、3 月以后）并报告 HR(t)；③ 若生物学支持「时间缩放」，可拟合加速风险/AFT 作敏感性；④ 样本量按预期事件数与延迟效应模拟，而非简单 Schoenfeld；⑤ 期中分析按事件数触发（第 12 章），并预设非比例风险的监测。所有选择写进方案与 SAP，不能看完数据再挑检验。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 生存时间 | survival time | 从时间原点到事件发生的时间 $T$ |
| 常用生存终点（DFS/PFS/OS/TTP） | disease-free / progression-free / overall survival, time to progression | 复发、进展、死亡等不同事件定义 |
| 删失 | censoring | 未观察到确切事件时间 |
| 右/左/区间删失 | right / left / interval censoring | 事件在观察点后、起点前、或已知区间内 |
| 行政删失 | administrative censoring | 研究按计划截止导致的删失 |
| 失访 | loss to follow-up | 病人中途退出、失联 |
| 左截断 | left truncation | 入组前已发病者无机会进样本 |
| 延迟进入 | delayed entry | 同左截断，风险集从进入时间算起 |
| 事件指示 | event indicator | $\delta=I(T\le C)$ |
| 非信息性删失 | non-informative censoring | $C\perp T\mid Z$，标准方法前提 |
| 信息性删失 | informative censoring | 删失携带 $T$ 的信息，标准方法有偏 |
| 风险集 | risk set | $R(t)=\{i:Y_i\ge t\}$ |
| 风险人数表 | number at risk table | KM 图下方各时刻风险人数 |
| 生存函数 | survival function | $S(t)=P(T>t)$ |
| 风险函数 | hazard function | $h(t)=f(t)/S(t)$，瞬时事件率 |
| 累积风险 | cumulative hazard | $H(t)=\int_0^t h=-\ln S(t)$ |
| Kaplan–Meier 估计（乘积限） | Kaplan–Meier / product-limit estimator | $\prod(1-d_j/n_j)$ |
| Greenwood 公式 | Greenwood formula | KM 方差估计 |
| Nelson–Aalen / Fleming–Harrington 估计 | Nelson–Aalen / Fleming–Harrington estimator | $\hat H=\sum d_j/n_j$；$e^{-\hat H}$ |
| Log-rank 检验 | log-rank test | 各事件时刻 2×2 表累加的非参数检验 |
| 超几何分布 | hypergeometric distribution | 风险集不放回，给 Log-rank 方差 |
| 分层 Log-rank | stratified log-rank | 层内累加 $O-E$ 与 $V$ |
| Fleming–Harrington 加权 | Fleming–Harrington weights | 早期/后期加权检验 |
| 指数生存模型 | exponential survival model | $h(t)=\lambda$ 恒定 |
| Weibull 模型 | Weibull model | $h(t)=\lambda\gamma t^{\gamma-1}$ |
| 分段指数 | piecewise exponential | 分段恒定风险 |
| 比例风险 | proportional hazards (PH) | 风险比不随时间变 |
| Cox 模型 | Cox proportional hazards model | $h=h_0(t)e^{\mathbf x^\top\beta}$，半参数 |
| 偏似然 | partial likelihood | 消掉 $h_0$ 的似然 |
| 风险比 | hazard ratio (HR) | $e^\beta$，两组风险之比 |
| Breslow 基线 / Efron 近似 | Breslow baseline / Efron approximation | 基线累积风险；ties 的偏似然修正 |
| Schoenfeld / Martingale 残差 | Schoenfeld / martingale residual | PH 诊断；函数形式诊断 |
| 可加风险模型 | additive hazards model | $h=h_0(t)+\mathbf x^\top\beta$ |
| 加速失效时间模型 | accelerated failure time (AFT) | $\log T=-\beta^\top Z+\varepsilon$ |
| 加速因子 | acceleration factor | 时间轴被拉伸的倍数 |
| 加速风险模型 | accelerated hazards model | $H(t)=H_0(te^{\beta^\top Z})$ |
| 分位数回归 | quantile regression | 对 $Q_\tau(T\mid Z)$ 建模 |
| 检查函数 | check function | $\rho_\tau(u)=u[\tau-I(u<0)]$ |
| 治愈率模型 | cure rate model | $S=\pi+(1-\pi)S_u$ |
| 混合治愈/促进时间模型与治愈比例 | mixture cure / promotion time model, cure fraction | 治愈比例与未治愈生存的加权；$S_{\mathrm{pop}}=\exp[-\theta F]$ |
| 限制平均生存时间 | restricted mean survival time (RMST) | $\int_0^\tau S(u)du$ |
| 竞争风险 | competing risks | 其他事件使目标事件不可观测 |
| 累积发生率函数 | cumulative incidence function (CIF) | 竞争风险下的 $P(T\le t,\text{原因}=k)$ |
| 原因别风险 | cause-specific hazard | 竞争风险的标准 Cox 分析 |
| Fine–Gray 模型 | Fine–Gray subdistribution model | 直接对 CIF 建模 |
| 时依协变量 | time-varying covariate | 取值随时间变的协变量 |
| 时依系数 | time-varying coefficient | $\beta(t)$，处理非 PH |
| 延迟效应 | delayed effect | 治疗一段时间后才起效 |
| 事件驱动 | event-driven | 按事件数而非日历时间触发分析 |
| 信息分数 | information fraction | $\mathcal I_k/\mathcal I_K$，期中分析用 |

## 易错点

1. **删掉删失者再算生存**：丢弃「活过 $Y_i$」的信息，高估风险、低估生存（练习 4.1）。
2. **把 $\delta=0$ 当「未发生事件」填具体时间**：等于编造未观察的未来。
3. **把 $h(t)$ 当成 $P(T=t)$**：$h$ 是条件瞬时率，可大于 1，单位是 1/时间。
4. **忽略非信息性删失假设**：重病人先失访时 KM/Cox 系统性偏，方向通常高估生存。
5. **把竞争风险当普通删失**：$1-\mathrm{KM}$ 高估目标事件累积发生率，需 Fine–Gray / 原因别风险。
6. **曲线交叉仍报单一 HR**：PH 违反，HR 是时间平均混合物；Log-rank 也低功效（练习 4.5）。
7. **左截断数据仍用普通风险集**：入组时已在风险中，须从进入时间算起，否则 immortal time bias。
8. **指数模型硬套非恒定风险**：早期高风险/后期低风险被抹成一个 $\lambda$。
9. **Cox 小样本分离仍硬报 $\mathrm{se}$**：偏似然单调、MLE 发散，须 Firth/贝叶斯/合并。
10. **把 AFT 系数当 HR**：AFT 说的是时间倍数，Cox 说的是风险倍数；本书 AFT 的符号是 $\log T=-\beta^\top Z+\varepsilon$，正 $\beta$ 缩短生存，别和软件默认符号混。
11. **治愈率平台在短随访下硬估 $\pi$**：$\pi$ 与 $S_u$ 尾部不可辨识，须长期随访或先验。
12. **按「招募人数」而非「事件数」规划生存试验**：精度由 $D$ 决定（练习 4.10）。
13. **把日历时间当信息分数**：第 12 章期中分析应按累积事件/信息 $t_k$ 触发。
14. **KM 风险表算错风险集**：删失者在删失时刻仍算在 $n_j$ 里，之后才退出；本例 $t=6$ 风险集是 2 不是 3（案例 4.1）。
15. **Greenwood 在最后一步硬算**：$n_j-d_j=0$ 时公式无定义，软件置零/缺失；不要手算出一个「有限」的标准误。
16. **Wald 区间用于小样本指数率**：$D$ 小时下界贴近 0、覆盖不足，优先精确区间/profile likelihood。
17. **把 PFS 的进展评估当成无偏**：评估间隔、停药、后续治疗都会影响 PFS；需盲法独立评估与敏感性分析。
18. **把「统计治愈」当「生物学治愈」**：治愈模型只是长期无事件的统计描述，不等于疾病根除。
19. **忽略 ties 方法**：Breslow 与 Efron 在 ties 多时会给不同 HR；报告软件与 ties 设置。
20. **多组比较不做校正**：三组两两 Log-rank 会膨胀 I 类错误；用 $k$ 组检验或预设对比。
21. **照抄 OCR 公式**：原书整理把绝对值识别成 `\rangle`、分段函数变竖线；关键公式回 PDF 核对。
22. **沿用上一本英文书的符号/数据**：本书 $T,C,\delta$、$\tau_k$、$t_k$ 与 1 基下标以本讲符号表为准。

## 原书问题记录

| 位置 | 现象 | 处理 |
|---|---|---|
| 4.10 小结（印刷页 96） | HTML 出现两个 4.10 小结标题，且「总体人群风险率」公式被夹在两个标题之间 | 判定为整理重复/错位；本讲把总体风险公式归入 4.9 治愈模型，只保留一个小结标题，标「待核」 |
| 4.1 (4.1)（印刷页 84） | KM 公式两侧出现 `\left| ... \right|` 竖线，疑似 OCR 把编号/括号识别成绝对值 | 本讲按乘积限原式重写，去掉竖线；标「待核：回 PDF 印刷页 84 核对」 |
| 4.1 计数过程段（印刷页 86） | 「可以写为：可以写为：」重复一行 | 判定为整理重复；本讲只保留一次 |
| 4.2 方差公式（印刷页 87–88） | OCR 可能漏 $n_j-1$ 或括号 | 本讲按标准超几何方差重写并给推导；标「待核：回 PDF 印刷页 87–88 核对」 |
| 4.3 似然（印刷页 88） | 第三行写成 $\lambda_i^{\Delta_i}$，下标 $i$ 疑似 OCR 误加 | 本讲按 $\lambda^{\Delta_i}$ 重写；标「待核」 |
| 4.6 AFT (4.6)（印刷页 92） | 原书写 $\log T=-\beta^\top Z+\varepsilon$，与常见软件/教材的 $+\beta$ 相反 | 保留原书符号并明确说明；提醒读者核对软件参数化 |
| 4.8 分位数（印刷页 94） | $\tau=1/2$ 时原书把目标写成 $\sum|Y_i-\exp(\cdot)|$，而 $\rho_{1/2}=|u|/2$ | 差常数因子 1/2，不影响最小值位置；本讲注明 |
| 4.9 治愈模型（印刷页 95） | 混合模型写成 $1-\theta+\theta S$，与常见 $\pi+(1-\pi)S_u$ 记号不同 | 本讲统一用 $\theta$ 并给两种记号的对照；不冒充原书结论 |
| 4.9 (4.12)（印刷页 95） | 称「比例风险治愈率模型」，但形式是促进时间模型 | 本讲同时给两个名称并说明区别；标「待核」 |
| 章内生存曲线图（印刷页 84–86） | 图 4.1–4.3 为位图，文本层无曲线数字/风险表 | 本讲用 6 人教学构造小样本重建，标「教学构造，非原书数据」，不冒充原书图 |
| 4.9 治愈率模型 | 原书未显式讨论 $\pi$ 与 $S_u$ 尾部的不可辨识 | 教学补充：本讲补一段边界说明并标注，不冒充原书结论 |

> 说明：以上「待核」项在对应精读时回 PDF 核实；核实前不当作定论。

## 复现记录

- 环境：R 4.6.0（以集成者实际运行为准）。
- 脚本：`code/chapter-04.R`，固定种子 `20261204`；**只用 R 基础包，手写 KM / Log-rank / 指数 MLE / Cox 偏似然 / Nelson–Aalen / RMST，不用 `survival` 包**。
- 复算内容：① 6 人带删失样本 KM 各步、Greenwood、中位与 RMST（图 4.1、练习 4.7、4.11、4.15）；② 指数模型 $\hat\lambda,\mathrm{se}$、中位、Wald/精确 CI（图 4.2、练习 4.3）；③ Log-rank 2×2 表 $E,V,Z$（图 4.3、练习 4.8）；④ Cox 4 人 4 事件偏似然、MLE、信息与分离（图 4.4、例 4.3）；⑤ Nelson–Aalen 与 KM 对照（4.1.7）；⑥ 案例 4.2 的 Log-rank 与 Cox HR；⑦ Schoenfeld 事件数公式（练习 4.14）。
- 实际运行（2026-11-07，命令 `/usr/bin/time -p Rscript code/chapter-04.R`）：

```text
R: R version 4.6.0 (2026-04-24) 

[1] KM 阶梯（时间 / 风险集 n / 事件 d / S(t) / Greenwood 累计 / se）
 t n d      S greenwood     se
 2 6 1 0.8333    0.0333 0.1521
 4 4 1 0.6250    0.1167 0.2135
 6 2 1 0.3125    0.6167 0.2454
 8 1 1 0.0000       Inf    NaN
KM 终值 S(8) = 0 
KM 中位生存 = 6 月
KM RMST(8) = 5.5417 月

[2] 指数生存模型
D = 4  T+ = 28  lambda_hat = 0.1429  se = 0.0714  中位生存 = 4.852 
Wald 95% CI = [ 0.0029 , 0.2829 ]
精确 95% CI = [ 0.0389 , 0.3658 ]
指数 RMST(8) = 4.7677 月
Weibull(gamma=1.5, lambda=0.3) 中位生存 = 1.7477  S(2) = 0.428 

[3] Log-rank 单事件时刻 (n1=10,n0=10,d1=0,d0=2)
E(d1) = 1  V = 0.4737  O-E = -1  Z = -1.453 

[4] Cox 单风险集偏似然（网格演示；单事件时 MLE 在边界）
beta_hat ~ 4  HR ~ 54.598  相对似然峰 = -0.7113 
分离情形：beta=-4 时 ll= -5.105  beta=4 时 ll= -0.053 （单调增，MLE 在 +Inf）

[5] 事件数决定精度：se(lnHR) ~ 2/sqrt(D)
  D=50 se ~0.2828
  D=100 se ~0.2
  D=200 se ~0.1414
  D=400 se ~0.1

[6] Cox 4 人 4 事件：x=(1,0,1,0)，事件时刻 1,2,3,4
beta_hat = 0.9406  HR = 2.5616  se = 1.2403 
95% CI (HR) = [ 0.2253 , 29.1225 ]

[7] 案例 4.2：两组 PFS 的 Log-rank 表
  t n1 n0 d1 d0      E      V    O-E
  2  6  6  0  1  0.500  0.250 -0.500
  3  6  5  1  0  0.545  0.248  0.455
  4  5  5  0  1  0.500  0.250 -0.500
  5  5  4  1  0  0.556  0.247  0.444
  6  4  4  0  1  0.500  0.250 -0.500
  9  3  2  1  0  0.600  0.240  0.400
 10  2  2  0  1  0.500  0.250 -0.500
 11  2  1  1  0  0.667  0.222  0.333
 14  1  0  1  0  1.000  0.000  0.000
O1-E1 = -0.3677  V = 1.9571  Z = -0.2628  p = 0.7927 
Cox: beta = -0.1869  HR = 0.8295  se = 0.7119  95% CI = [ 0.2055 , 3.3485 ]

[8] Nelson-Aalen 与 KM 对照
  t  d/n    H_hat  exp(-H)   KM
  2 0.167   0.1667   0.8465 0.8333
  4 0.250   0.4167   0.6592 0.6250
  6 0.500   0.9167   0.3998 0.3125
  8 1.000   1.9167   0.1471 0.0000

[9] Schoenfeld 事件数：双侧 alpha=0.05
  HR=0.8 power=0.8 D=631
  HR=0.8 power=0.9 D=845
  HR=0.75 power=0.8 D=380
  HR=0.75 power=0.9 D=508
  HR=0.7 power=0.8 D=247
  HR=0.7 power=0.9 D=331

完成。
real 0.13
user 0.09
sys 0.02
```

- 未执行：无。本脚本退出码 0；上方 `real` 行为实际耗时。说明：[4] 是单风险集网格演示，单事件时偏似然单调、MLE 在边界，只用于展示「网格上界」；真正可辨识的 4 人 4 事件例子见 [6]，图 4.4 已改为该例。

## 复习清单

- [ ] 我能写出 $(Y,\delta)$ 并解释右删失、左截断、非信息性删失。
- [ ] 我能说明为什么删掉删失者或把 $\delta=0$ 填具体时间都错。
- [ ] 我能区分 DFS、PFS、OS 的事件、时间原点与删失规则，并说出 PFS 的替代性问题。
- [ ] 我能推导 $h=f/S$、$H=-\ln S$、$S=e^{-H}$ 三者关系。
- [ ] 我能写出指数/Weibull/Gompertz/对数 logistic 的 $S,h$ 与中位生存，并注意参数化。
- [ ] 我能用 6 人小样本手算 KM 每一步的风险集与 $S(t)$（风险集 6/4/2/1）。
- [ ] 我能推导 Greenwood 方差并解释最后一步为何无定义。
- [ ] 我能写出含删失的似然 $\prod h^{\delta}S$ 并推导指数 MLE $\hat\lambda=D/T^+$。
- [ ] 我能算指数率的 Wald 与精确置信区间，并说明小样本下差异。
- [ ] 我能解释「事件数 $D$ 决定精度」及其在第 11、12 章的用途。
- [ ] 我能用超几何方差写出 Log-rank 的 $E,V,Z$，并区分「逐时刻 Z」与「总 Z」。
- [ ] 我知道 Log-rank 等价于 Cox 在 $\beta=0$ 的得分检验。
- [ ] 我能推导 Cox 偏似然并说明 $h_0$ 如何抵消。
- [ ] 我能写出 Breslow 基线估计并解释它与 KM 的区别。
- [ ] 我能用 4 人 4 事件手算 Cox 偏似然、$\hat\beta$、HR 与 CI。
- [ ] 我能判断 Cox 小样本分离，并说出三种处理。
- [ ] 我能用 Schoenfeld 残差、log-log 图、分时段 HR 诊断 PH。
- [ ] 我能区分 Cox / 可加风险 / AFT / 加速风险 / 分位数回归 / 治愈率六类模型。
- [ ] 我能解释 AFT 的符号约定与「时间倍数」解释，并把它和 Cox 的 HR 换算。
- [ ] 我能判断 PH 违反（曲线交叉）时单一 HR 为什么误导。
- [ ] 我能给信息性删失与竞争风险各一个反例并指出偏的方向。
- [ ] 我知道治愈率平台在短随访下 $\pi$ 不可辨识。
- [ ] 我能算 RMST 并说明它与中位数的取舍。
- [ ] 我能用 Schoenfeld 公式把 HR 换算成所需事件数。
- [ ] 我能把「事件数」与「信息分数 $t_k$」联系起来。
- [ ] 我能复现 `code/chapter-04.R` 的 KM、Log-rank、指数 MLE、Cox 偏似然数值。
- [ ] 我能把 `pagemark p.N` 换算成印刷页（减 14）。
- [ ] 我知道本章哪些内容是「教学补充」而非原书正文。

## 延伸阅读

- 原书第 4 章（印刷页 83–96）给出 KM、Nelson–Aalen、Log-rank、指数模型、Cox、可加风险、AFT、加速风险、分位数回归与治愈率模型；本讲补了 DFS/PFS/OS 的终点定义、Greenwood 推导、精确区间、PH 诊断、RMST 与方法对照。
- 原书参考文献（印刷页 323–342）中与本章相关的经典包括 Kaplan–Meier (1958)、Cox (1972)、Greenwood (1926)、Lin–Ying (1994)、Chen–Wang (2000)、Chen–Jewell (2001)、Wang–Wang (2009) 等；具体页码以原书参考文献为准。
- 想系统学生存分析，可读 Kalbfleisch & Prentice 的 *The Statistical Analysis of Failure Time Data*、Fleming & Harrington 的 *Counting Processes and Survival Analysis*、Therneau & Grambsch 的 *Modeling Survival Data*（区分 Cox 残差与 PH 检验）。这些是**领域经典**，不冒充原书内容。
- 监管与报告：FDA/EMA 关于肿瘤试验终点、非劣效与适应性设计的指南；CONSORT 对生存终点报告的要求（KM 曲线、风险人数、中位、HR/CI）。这些是**外部资料**，具体条款以官方最新版本为准。
- 代码练习：跑 `code/chapter-04.R`，改 6 人数据的删失位置，观察 KM 风险集、Greenwood 与 RMST 怎么变；再把案例 4.2 的 A 组事件时间改早/改晚，看 Log-rank $Z$ 与 Cox HR 的方向是否一致。

> **下一讲**：[第 5 章　临床试验的简介及相关概念](05-clinical-trial-concepts.html) —— 第 1–4 章的工具到此备齐；这一讲切换语言，把工具放进一至四期试验、方案、终点、样本量、盲法与随机化的真实流程，是基础到设计的桥梁。
