# 第 12 章　竞争风险

## 学习目标

读完这一讲，你应该能够：

1. 说清**竞争风险**（competing risks）的定义：一个终点的发生**排除**了其他终点，并给出至少三个临床场景（癌症试验中的心血管死亡、骨髓移植后的复发与移植物抗宿主病、小鼠的三种死因）；
2. 把竞争风险数据写成 $(t_i,c_i)$，$c_i=0$ 表示删失、$c_i=j$ 表示死于第 $j$ 种原因，并说明为什么"病因特异性生存函数"这个概念本身就有歧义；
3. 复述例 12.2：把其他病因当删失做 KM，370 天时排斥与血栓的"生存率"分别是 0 与 0.357，于是"发生率"是 1.000 与 0.643，两者相加 1.643 > 1——**荒谬**；
4. 解释 KM 在竞争风险下估计的到底是什么：**"如果其他病因被完全移除"** 的生存函数，因此它系统性**高估**累积发病率；
5. 写出病因特异性风险 (12.1) 与 (12.2) $h_j(t)=f_j(t)/S(t)$，说明总风险 $h(t)=\sum_j h_j(t)$、总生存 (12.3) $S(t)=\exp\{-\sum_j H_j(t)\}$；
6. 说明潜变量表述 $(T_1,\dots,T_m)$ 的**不可识别性**：联合分布无法由观测数据唯一确定，"各病因独立"这个假定**无法检验**；
7. 定义**累积发病率函数**（亚分布函数）$F_j(t)=\P(T<t,C=j)$，写出 (12.4) $F_j(t)=\int_0^t h_j(u)S(u)\,\mathrm{d}u$，并解释它为什么**不是**一个真正的分布函数（$F_j(\infty)=\pi_j<1$）；
8. 用 **Aalen–Johansen 估计** (12.5) $\hat F_j(t)=\sum_{t_i\le t}\delta_{ij}\hat S(t_{i-1})/n_i$ 手算表 12.4 的九行，并验证 370 天时 $F_1=F_2=0.5$、$\hat S(370)=0$；
9. 写出累积发病率估计的方差公式，说明它退化为 Greenwood 公式的条件，以及最后一个事件时刻 $n_i=\delta_i$ 时公式失效这一技术细节；
10. 证明病因特异性风险的**偏似然 (12.6) 与全似然 (12.9) 都按病因分解**，因此可以对每个病因分别拟合 Cox 或 Weibull 模型；
11. 说清为什么**不能**从病因特异性风险反推累积发病率，并解释 (12.7) 中"参数化 $F_j$"的似然为什么形式复杂、实践中罕用；
12. 写出亚分布风险 (12.10) 与 Fine–Gray 模型 (12.11)，解释加权偏似然 (12.12) 中 IPCW 权重 $w_{hl}=\hat S_c(t_{(h)})/\hat S_c(\min\{t_{(h)},t_l\})$ 的含义，并用 4 例玩具数据手算权重；
13. 复述例 12.7：小鼠数据中"其他原因"的病因特异性 HR 为 0.31（$P<0.001$），而亚分布 HR 为 1.01（$P=0.98$）——**方向相反**，并用累积发病率曲线解释这个反转；
14. 用 Schoenfeld 残差图与时变项 $x\log t$ 检验亚分布风险的 PH 假定，读懂图 12.5 的"早期保护、后期有害"。

## 先修检查

- 第 1 讲：风险函数、累积风险、$S(t)=\exp\{-H(t)\}$、删失机制；
- 第 2 讲：Kaplan–Meier、Nelson–Aalen、Greenwood 公式、log-rank；
- 第 3 讲：Cox 模型、偏似然、风险集、Breslow 基线、$S_i(t)=\{S_0(t)\}^{\exp(\beta'x_i)}$；
- 第 4 讲：Schoenfeld 残差、比例风险检验、$x\log t$ 型的时变检验；
- 第 8 讲：计数过程格式 $(Start,Stop]$、时变变量——Fine–Gray 的软件实现依赖它；
- 第 11 讲：非比例风险、分段 Cox、时变系数——本章 12.6 会直接复用；
- 基础：多元微积分（求导、积分换元）、极大似然、指示变量运算。

> **一句话路线图**：12.1 定义问题；12.2 说明为什么"老办法"（KM）在这里会错；12.3 建立两套正确的描述工具——**病因特异性风险** $h_j(t)$ 与**累积发病率** $F_j(t)$；12.4 对 $h_j(t)$ 建模（Cox / Weibull，按病因拆开拟合）；12.5 对 $F_j(t)$ 直接建模（Fine–Gray）；12.6 讲模型检验；12.7 是延伸阅读。

> **本章的贯穿问题**：前十一讲都假定"事件"只有一种。一旦事件有 $m$ 种互斥的原因，**"生存函数"就不再是唯一正确的概括**。Collett 全章围绕一个二分法展开：你要回答的是"**这个原因的发生机制**"（用病因特异性风险），还是"**病人最终会怎样**"（用累积发病率）？这两个问题需要两套模型，而且它们的系数可以**方向相反**——例 12.7 就是最著名的例子。

---

## 12.1 竞争风险

### 12.1.1 一个终点排除另一个终点

Collett 的开场例子很朴素：一项比较前列腺癌疗法的研究，患者可能死于卒中、心肌梗死，也可能死于癌症本身。**死于其中任何一种，就排除了死于其余任何一种的可能**。这就是竞争风险。

定义可以写得更一般：当个体可能经历若干互斥终点中的某一个，而任一终点的发生会**阻碍或消除**其他终点发生的可能时，这些终点互为竞争风险。

三个典型场景，值得记住它们的结构差异：

| 场景 | 关注的事件 | 竞争事件 | 特点 |
|---|---|---|---|
| 前列腺癌试验 | 癌症死亡 | 卒中、心梗 | 竞争事件与治疗可能无关，但会"抢走"观察对象 |
| 骨髓移植 | 复发 | 移植物抗宿主病、出院、死亡 | 多个终点都有人关心，需要分别建模 |
| 小鼠辐射实验（例 12.7） | 胸腺淋巴瘤 | 网状细胞肉瘤、其他原因 | 三种死因**都**是研究兴趣，且**无删失** |

注意第三行：竞争风险不一定有"主次"之分。当每个病因都值得研究时，你要拟合 $m$ 个模型，而不是一个模型加一个"竞争"标签。

### 12.1.2 例 12.1　肝移植受者

数据来自 1761 名成人肝移植受者（2000 年 1 月至 2010 年 12 月首次择期移植，遗体供肝，随访至 2012 年底）。原发肝病限定为三种：原发性胆汁性胆管炎（PBC）、原发性硬化性胆管炎（PSC）、酒精性肝病（ALD）。

移植物失败的原因分四类：

| 代码 | 含义 |
|---|---|
| 0 | 移植物功能正常（删失） |
| 1 | 排斥（rejection） |
| 2 | 血栓形成（thrombosis） |
| 3 | 复发性疾病（recurrent disease） |
| 4 | 其他（other） |

关键的数字结构：**只有 261 例（15%）发生移植物失败**，另有 211 例在移植物功能正常时死亡——这 211 人的失败时间按**死亡时刻删失**处理。移植太成功，所以数据呈现**重度删失**。

表 12.1 给出前 20 例。请注意第 4 例：27 天，状态 0——随访 27 天时移植物仍正常，之后失访或研究结束。这类观测在竞争风险分析里就是普通的右删失。

<div class="table-wrap">

| 患者 | 年龄 | 性别 | 原发疾病 | 时间（天） | 状态 | 失败原因 |
|---:|---:|---:|:---|---:|---:|---:|
| 1 | 55 | 1 | ALD | 2906 | 0 | 0 |
| 2 | 63 | 1 | PBC | 4714 | 0 | 0 |
| 3 | 67 | 1 | PBC | 4673 | 0 | 0 |
| 4 | 58 | 1 | ALD | 27 | 0 | 0 |
| 5 | 59 | 1 | PBC | 4720 | 0 | 0 |
| 6 | 35 | 2 | PBC | 4624 | 0 | 0 |
| 7 | 51 | 2 | PBC | 18 | 1 | 1 |
| 8 | 61 | 2 | PSC | 294 | 1 | 1 |
| 9 | 51 | 2 | ALD | 4673 | 0 | 0 |
| 10 | 59 | 2 | ALD | 51 | 0 | 0 |
| 11 | 53 | 1 | PSC | 8 | 1 | 2 |
| 12 | 56 | 1 | ALD | 4592 | 0 | 0 |
| 13 | 55 | 2 | ALD | 4679 | 0 | 0 |
| 14 | 44 | 1 | ALD | 1487 | 0 | 0 |
| 15 | 61 | 2 | PBC | 427 | 1 | 4 |
| 16 | 59 | 2 | PBC | 4604 | 0 | 0 |
| 17 | 52 | 2 | PSC | 4083 | 1 | 3 |
| 18 | 61 | 1 | PSC | 559 | 1 | 3 |
| 19 | 57 | 1 | PSC | 4708 | 0 | 0 |
| 20 | 49 | 2 | ALD | 957 | 1 | 4 |

</div>

> **数据来源说明**：表中 20 行与 `data/liver.csv` 完全对应。全书 1761 例的个体记录未公开，所以本讲**无法**复现表 12.5 与表 12.6 的 HR——这两张表只能讲解结构，不能核对数值。凡是涉及它们的地方，本讲都会明确标注。

### 12.1.3 四个不同的问法

这是全章最重要的一张概念表。同一份竞争风险数据，至少有四个合法的问题，对应四个不同的量：

| # | 问题 | 数学对象 | 典型模型 | 回答的是 |
|---|---|---|---|---|
| 1 | 在**还活着、尚未发生任何事件**的人里，原因 $j$ 的瞬时发生率是多少？ | 病因特异性风险 $h_j(t)$ | Cox / Weibull（按病因分别拟合） | **机制**：协变量如何影响"因 $j$ 而死"的力 |
| 2 | 到 $t$ 为止，**有多大比例**的人已经死于原因 $j$？ | 累积发病率 $F_j(t)$ | Aalen–Johansen（非参数）；Fine–Gray（半参数） | **结局**：病人在 $t$ 内死于 $j$ 的绝对概率 |
| 3 | 在**尚未死于原因 $j$** 的人里（包括已死于其他原因者），原因 $j$ 的瞬时发生率是多少？ | 亚分布风险 $\lambda_j(t)$ | Fine–Gray (12.11) | **桥梁**：一个与 $F_j$ 一一对应、又能放进 Cox 框架的量 |
| 4 | 不管什么原因，到 $t$ 为止**还没死**的比例是多少？ | 总生存 $S(t)$ | 标准 KM | **总体**：把病因合并后的生存 |

四者的关系是：

$$
h(t)=\sum_{j=1}^m h_j(t),\qquad
S(t)=\exp\Big\{-\sum_{j=1}^m H_j(t)\Big\},\qquad
F_j(t)=\int_0^t h_j(u)S(u)\,\mathrm{d}u .
$$

第 2 行与第 3 行的差别，是本讲后半程的全部内容。

> **教学补充（为什么叫"亚分布"）**：$F_j(t)$ 满足 $F_j(0)=0$、单调不减、右连续，但 $F_j(\infty)=\pi_j<1$。它差一个"总质量 1"才成为分布函数，所以叫**亚分布函数**（subdistribution function）。这个"差一点"不是技术瑕疵，而是竞争风险的本质：有一部分人永远不会死于原因 $j$，因为他们先死于别的原因。

---

## 12.2 用 KM 概括竞争风险数据为什么错

### 12.2.1 病因特异性生存数据

一个自然的想法是：**对每个病因分别做 KM**。做法是——关注病因 $j$ 时，把 $j$ 的死亡记为事件，把其他病因的死亡**当作删失**。

这个做法有它的道理：如果一个人确实死于病因 $j$，那么其他病因确实不可能在**更早**的时候发生；它们只可能在 $t_i$ **之后**发生（如果 $j$ 没有先发生的话）。所以把其他病因当删失，至少在"时间顺序"上不算错。

以这种形式整理出来的数据叫**病因特异性生存数据**（cause-specific survival data）。

问题出在**删失假设**上。标准 KM 要求"删失与事件独立"。把竞争事件当删失，等于假定：**一个死于血栓的人，如果血栓没有发生，他此后死于排斥的风险与仍存活的人相同**。这个假定通常不成立——死于血栓的人往往整体状况更差，他此后死于排斥的风险也会更高。更糟的是，这个假定**无法用观测数据检验**（12.3.2 节会说明原因）。

### 12.2.2 例 12.2　八例肝移植

Collett 从例 12.1 的数据里取出 8 例，做成一个可以手算的例子。表 12.2：

| 患者 | 生存时间（天） | 失败原因 |
|---:|---:|:---|
| 1 | 18 | 排斥 |
| 2 | 27 | 血栓 |
| 3 | 63 | 血栓 |
| 4 | 80 | 排斥 |
| 5 | 143 | 血栓 |
| 6 | 255 | 血栓 |
| 7 | 294 | 排斥 |
| 8 | 370 | 排斥 |

对排斥做 KM 时，数据写成（星号表示删失）：

$$
18,\ 27^*,\ 63^*,\ 80,\ 143^*,\ 255^*,\ 294,\ 370
$$

对血栓做 KM 时：

$$
18^*,\ 27,\ 63,\ 80^*,\ 143,\ 255,\ 294^*,\ 370^*
$$

分别计算，得到表 12.3：

<div class="table-wrap">

| 排斥：时间区间 | $\hat S(t)$ | 血栓：时间区间 | $\hat S(t)$ |
|:---|---:|:---|---:|
| 0– | 1.000 | 0– | 1.000 |
| 18– | 0.875 | 27– | 0.857 |
| 80– | 0.700 | 63– | 0.714 |
| 294– | 0.350 | 143– | 0.536 |
| 370– | 0.000 | 255– | 0.357 |

</div>

现在做两件简单的算术：

1. **370 天内因排斥失败的概率**：$1-\hat S_1(370)=1-0=1.000$。
2. **370 天内因血栓失败的概率**：$1-\hat S_2(370)=1-0.357=0.643$。

但事实是：8 个人里 4 个死于排斥、4 个死于血栓，**各占一半**。所以两个概率都应该是 **0.5**。

更荒唐的是：这两个"概率"相加等于 $1.000+0.643=1.643>1$。而"到 370 天为止，8 个人全都失败了"意味着两个原因的发生概率之和应当**恰好等于 1**。

### 12.2.3 KM 到底在估计什么

Collett 给了一个精确的回答：

> 第 $j$ 个病因的 KM 估计，是**在病因 $j$ 是唯一死因、即所有其他风险都被移除**的条件下，个体存活超过 $t$ 的概率。

用反事实的语言说：$\hat S_j^{KM}(t)$ 估计的是 $S_j^\dagger(t)=\exp\{-H_j(t)\}$——"如果世界上只有原因 $j$，活过 $t$ 的概率"。

这个量在数学上是良定义的，但在临床上**几乎从不是我们想要的**。因为：

- 它假定每个人**最终都会**死于原因 $j$（$S_j^\dagger(\infty)=0$）；
- 它把竞争事件"变没了"，而不是"当回事"；
- 它的补集 $1-S_j^\dagger(t)$ **系统性高估**真实的累积发病率。

高估的幅度取决于竞争风险的强度。极端情形就是例 12.2：两种病因各占一半，KM 的补集一个到 1、一个到 0.643，而真相是 0.5 与 0.5。

> **一句话记住**：KM 的补集回答的是"**如果没有别的死因**"；累积发病率回答的是"**在有别的死因的现实世界里**"。前者是反事实，后者是事实。

### 12.2.4 一个更大的数值对照

例 12.2 只有 8 个人，看起来像"小样本的偶然"。其实不是。用第 12.6 节的小鼠数据（181 只，无删失）算一下，高估非常稳定：

<div class="table-wrap">

| 组 | 病因 | 真实累积发病率 $F_j(\infty)$ | $1-\hat S_j^{KM}(\infty)$ | 高估倍数 |
|:---|---:|---:|---:|---:|
| 标准环境（$n=99$） | 胸腺淋巴瘤 | 0.222 | 0.257 | 1.16 |
| 标准环境 | 网状细胞肉瘤 | 0.384 | 0.938 | 2.44 |
| 标准环境 | 其他原因 | 0.394 | 1.000 | 2.54 |
| 无菌环境（$n=82$） | 胸腺淋巴瘤 | 0.354 | 0.398 | 1.12 |
| 无菌环境 | 网状细胞肉瘤 | 0.183 | 0.577 | 3.16 |
| 无菌环境 | 其他原因 | 0.463 | 1.000 | 2.16 |

</div>

竞争越强，高估越离谱。网状细胞肉瘤在无菌环境里只占 18.3%，KM 却给出 57.7%——**三倍**。

这张表是本讲的"为什么必须换方法"的最强动机。下一节建立正确的工具。
---

## 12.3 风险函数与累积发病率函数

### 12.3.1 病因特异性风险

第 $j$ 个病因的**病因特异性风险函数**（cause-specific hazard function）定义为

$$
h_j(t)=\lim_{\delta t\to0}\frac{\P(t\le T\le t+\delta t,\ C=j\mid T\ge t)}{\delta t},
\qquad j=1,2,\dots,m. \tag{12.1}
$$

读法：**在所有活到 $t$ 且尚未发生任何事件的人里**，在下一个瞬间死于原因 $j$ 的速率。

分母是 $T\ge t$——**所有**存活者，不管他们将来会死于什么。这一点是它与亚分布风险（12.5 节）唯一的、也是全部的区别。

仿照第 1 讲推导 $h(t)=f(t)/S(t)$ 的办法：

$$
h_j(t)=\lim_{\delta t\to0}\frac{\P(t\le T\le t+\delta t,\ C=j)}{\delta t\,\P(T\ge t)}
=\frac{f_j(t)}{S(t)}, \tag{12.2}
$$

其中 $f_j(t)$ 是**病因特异性密度**——$f_j(t)\,\mathrm{d}t\approx\P(t\le T<t+\mathrm{d}t,\ C=j)$，$S(t)=\P(T\ge t)$ 是**总**生存函数（不区分病因）。

**总风险等于各病因风险之和**。因为"发生某个事件"是 $m$ 个互斥事件之并：

$$
\P(t\le T\le t+\delta t\mid T\ge t)
=\sum_{j=1}^m\P(t\le T\le t+\delta t,\ C=j\mid T\ge t),
$$

两边除以 $\delta t$ 取极限，得

$$
h(t)=\sum_{j=1}^m h_j(t),\qquad H(t)=\sum_{j=1}^m H_j(t). \tag{12.3 前}
$$

于是总生存函数是

$$
S(t)=\exp\Big\{-\sum_{j=1}^m H_j(t)\Big\}. \tag{12.3}
$$

**一个容易误读的分解**。由 (12.3) 可以写

$$
S(t)=\prod_{j=1}^m \exp\{-H_j(t)\}=\prod_{j=1}^m S_j^\dagger(t).
$$

但 $S_j^\dagger(t)=\exp\{-H_j(t)\}$ **不是**一个可观测的生存函数。原因很简单：我们永远不知道一个在 $t$ 之后才死的人，究竟会死于哪一种原因。$S_j^\dagger$ 是"把其他病因全部移除"的反事实量——正是 12.2.3 节里 KM 在估计的那个东西。

### 12.3.2 潜变量表述与不可识别性

竞争风险也可以用 $m$ 个随机变量 $T_1,\dots,T_m$ 来表述：$T_j$ 是"如果原因 $j$ 是唯一死因"时的失效时间。这些变量**无法直接观测**，因为只有一个事件会发生，所以称为**潜随机变量**（latent random variables）。

实际观测到的是

$$
T=\min(T_1,T_2,\dots,T_m),\qquad C=\arg\min_j T_j .
$$

**如果**各 $T_j$ 相互独立，那么 (12.2) 的 $h_j(t)$ 就等于 $T_j$ 的边缘风险

$$
\lim_{\delta t\to0}\frac{\P(t\le T_j\le t+\delta t\mid T_j\ge t)}{\delta t}.
$$

这个结论很漂亮，但 Collett 紧接着给了一个冷水：

> 遗憾的是，与各不同病因发生时间相联系的随机变量的联合分布 $(T_1,\dots,T_m)$ **无法唯一确定**，也不可能利用竞争风险数据来检验不同病因相互独立这一假设。

为什么？因为观测数据只告诉我们 $(T,C)$ 的联合分布，也就是

$$
\P(T>t,\ C=j)=\int_t^\infty f_j(u)\,\mathrm{d}u,
$$

即 $m$ 个**边际**子密度。要从这些边际反推 $m$ 维联合分布，信息量差得太远——同一个 $(T,C)$ 分布可以由**无穷多组**不同的 $(T_1,\dots,T_m)$ 联合分布产生。这就是**不可识别性**（non-identifiability）。

> **教学补充（把"不可识别"说准确）**：观测数据的似然只通过 $(t_i,c_i)$ 进入，而它**只依赖病因特异性风险** $h_j(t)$——因为 $f_j=h_jS$、$S=\exp(-\sum_j H_j)$。潜变量的联合分布 $(T_1,\dots,T_m)$ 比这丰富得多：给定同一组 $h_j(t)$，可以构造无穷多个不同的联合分布，它们在观测层面**完全等价**。独立性只是其中一个特例，它恰好使 $h_j$ 等于 $T_j$ 的边缘风险；一旦放弃独立，$h_j$ 就不再是任何单个 $T_j$ 的边缘风险。换句话说——**独立性不是数据告诉我们的，是我们额外假定的**，而这个假定没有任何观测层面的含义可供检验。

正因为如此，Collett 明确说："竞争风险的这种表述方式不再进一步讨论。"本章此后**只**用 $(T,C)$ 的可观测结构，不碰潜变量。

这个决定有重要的实践后果：**不要试图从数据里"检验"竞争事件是否独立**。软件不会给你这个检验，因为它在数学上不存在。

### 12.3.3 累积发病率函数

在竞争风险数据里，一个人死亡之前，我们并不知道他会死于哪种原因。所以"某病因的生存函数"是一个别扭的概念。更有用的概括是**累积发病率函数**（cause-specific cumulative incidence function）：

$$
F_j(t)=\P(T<t,\ C=j),\qquad j=1,2,\dots,m.
$$

读法：**到 $t$ 为止，因原因 $j$ 死亡的概率**。它是一个**绝对风险**，直接回答病人和医生最关心的问题。

**它的上界不是 1**。当 $t\to\infty$，

$$
F_j(\infty)=\P(T<\infty,\ C=j)=\P(C=j)=\pi_j,
$$

$\pi_j$ 是原因 $j$ 最终发生的概率。所以 $F_j$ 只"吃下"总概率的一部分。也正因为如此，$F_j$ **不是**一个真正的分布函数，而被称为**亚分布函数**。

**与风险函数的关系**。由 (12.2)，$f_j(t)=h_j(t)S(t)$，两边从 0 积分到 $t$：

$$
\boxed{\ F_j(t)=\int_0^t h_j(u)\,S(u)\,\mathrm{d}u\ } \tag{12.4}
$$

这个式子是全章的核心恒等式，值得逐项读：

- $h_j(u)$：在 $u$ 时刻**还活着的人**里，因 $j$ 而死的瞬时速率；
- $S(u)$：能活到 $u$ 的概率——**所有**病因共同决定的"入场券"；
- 乘积再积分：把每个瞬间的"能活到那儿的比例 × 那儿的病因 $j$ 风险"累加起来。

**关键推论**：$F_j(t)$ 依赖**所有** $h_1,\dots,h_m$，不只是 $h_j$。改变 $h_k$（$k\ne j$）会通过 $S(u)$ 改变 $F_j(t)$。这就是为什么**不能**从病因特异性风险反推累积发病率——12.4.1 节会再强调一次。

### 12.3.4 Aalen–Johansen 估计

把 (12.4) 离散化。在事件时刻 $t_i$，用 Nelson–Aalen 估计 $h_j$、用 KM 估计 $S$：

$$
\hat h_j(t_i)\,\mathrm{d}t \approx \frac{\delta_{ij}}{n_i},\qquad \hat S(t_i-)\approx \hat S(t_{i-1}),
$$

其中 $n_i$ 是 $t_i$ 之前**存活且未删失**的人数，$\delta_{ij}=1$ 若第 $i$ 个个体死于原因 $j$、否则为 0。代入 (12.4) 的黎曼和：

$$
\boxed{\ \hat F_j(t)=\sum_{i:\,t_i\le t}\frac{\delta_{ij}}{n_i}\,\hat S(t_{i-1})\ } \tag{12.5}
$$

这就是 **Aalen–Johansen 估计**。注意三点：

1. **求和遍历所有事件时刻**，不管事件是哪种原因。$\delta_{ij}$ 只在该时刻确实是原因 $j$ 时取 1，否则那一项为 0——但 $n_i$ 与 $\hat S(t_{i-1})$ 仍然被所有病因"用过"。
2. $\hat S(t_{i-1})$ 是**忽略病因**的总 KM 估计。它把每种原因的死亡都算作事件。
3. $\delta_{ij}/n_i$ 是原因 $j$ 的 **Nelson–Aalen 增量**（第 2 讲 2.3.3 节）。

**当 $m=1$ 时**，$\delta_{i1}\equiv\delta_i$，且 $\hat S(t_{i-1})-\hat S(t_i)=\hat S(t_{i-1})\delta_i/n_i$，望远镜求和给出

$$
\hat F_1(t)=\sum_{i:t_i\le t}\big[\hat S(t_{i-1})-\hat S(t_i)\big]=1-\hat S(t),
$$

回到熟悉的 KM 补集。所以 Aalen–Johansen 是 KM 在竞争风险下的**正确推广**。

### 12.3.5 例 12.3　手算表 12.4

对例 12.2 的 8 例数据，按 (12.5) 逐行计算。$\hat S(t_{i-1})$ 来自**忽略病因**的总 KM（8 个事件，每步乘以 $(n_i-1)/n_i$）。

<div class="table-wrap">

| 时间区间 | $n_i$ | $\delta_{i1}$ | $\delta_{i2}$ | $\hat S(t_{i-1})$ | $\hat F_1(t)$ | $\hat F_2(t)$ |
|:---|---:|---:|---:|---:|---:|---:|
| 0– | 8 | 0 | 0 | 1.000 | 0.000 | 0.000 |
| 18– | 8 | 1 | 0 | 1.000 | 0.125 | 0.000 |
| 27– | 7 | 0 | 1 | 0.875 | 0.125 | 0.125 |
| 63– | 6 | 0 | 1 | 0.750 | 0.125 | 0.250 |
| 80– | 5 | 1 | 0 | 0.625 | 0.250 | 0.250 |
| 143– | 4 | 0 | 1 | 0.500 | 0.250 | 0.375 |
| 255– | 3 | 0 | 1 | 0.375 | 0.250 | 0.500 |
| 294– | 2 | 1 | 0 | 0.250 | 0.375 | 0.500 |
| 370– | 1 | 1 | 0 | 0.125 | 0.500 | 0.500 |

</div>

逐步核对前两行：

- $t=18$：$n=8$，$\delta_{11}=1$，$\hat S(0)=1$。增量 $=1\times1/8=0.125$。$\hat F_1=0.125$。之后 $\hat S(18)=7/8=0.875$。
- $t=27$：$n=7$，$\delta_{22}=1$，$\hat S(18)=0.875$。增量 $=0.875/7=0.125$。$\hat F_2=0.125$。之后 $\hat S(27)=0.875\times6/7=0.750$。

最后一行：370 天时 $\hat F_1=\hat F_2=0.5$，**正如所要求**。而且

$$
\hat S(370)=1-\sum_{j=1}^2\hat F_j(370)=1-(0.5+0.5)=0,
$$

也对——8 个人全部失败。

**与表 12.3 对照**：KM 给出 1.000 与 0.643，Aalen–Johansen 给出 0.500 与 0.500。后者才与"四四开"的事实相符。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 12.1　同一份八例数据：KM 的补集 vs 累积发病率</p>
    <p class="viz-sub">上图把另一种病因当删失做 KM，取补集 $1-\hat S_j(t)$；下图是 Aalen–Johansen 的 $\hat F_j(t)$。拖动滑杆沿时间轴走，看两条曲线在 370 天分别停在哪里，以及两者之和是否超过 1。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:320px">
        <label for="l8-t">时间 $t$（天）</label>
        <input type="range" id="l8-t" min="0" max="370" step="1" value="370">
        <output id="l8-t-val">370 天</output>
      </div>
      <div class="ctl">
        <label for="l8-view">显示</label>
        <select id="l8-view">
          <option value="both" selected>两图对照</option>
          <option value="km">只看 KM 补集</option>
          <option value="cif">只看累积发病率</option>
        </select>
      </div>
    </div>
    <div id="l8-chart"></div>
    <div class="viz-legend" style="margin-top:8px">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>排斥（原因 1）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>血栓（原因 2）</span>
      <span class="item"><span class="swatch dash" style="color:var(--ink-3)"></span>当前时刻 t</span>
    </div>
    <div class="viz-readout" id="l8-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("l8-chart");
    if (!host) return;
    var D = window.SurvData && window.SurvData.ch12;
    if (!D) return;
    var slider = document.getElementById("l8-t");
    var sliderOut = document.getElementById("l8-t-val");
    var sel = document.getElementById("l8-view");
    var readout = document.getElementById("l8-readout");

    // 由数据实时重算，避免依赖预存值
    var T = D.liver8.map(function (r) { return r.time; });
    var C = D.liver8.map(function (r) { return r.cause; });
    var times = D.liver8t;

    function kmComplement(j) {
      // 事件 = 原因 j；其余（含其他原因）都当删失
      var pts = [[0, 0]];
      var atRisk = T.length, surv = 1;
      for (var k = 0; k < times.length; k++) {
        var t = times[k], d = 0, c = 0;
        for (var i = 0; i < T.length; i++) {
          if (T[i] !== t) continue;
          if (C[i] === j) d++; else c++;
        }
        if (d > 0) { surv *= (atRisk - d) / atRisk; pts.push([t, 1 - surv]); }
        atRisk -= d + c;
      }
      return pts;
    }

    function aj(j) {
      var pts = [[0, 0]];
      var atRisk = T.length, S = 1, F = 0;
      for (var k = 0; k < times.length; k++) {
        var t = times[k], dj = 0, dall = 0, c = 0;
        for (var i = 0; i < T.length; i++) {
          if (T[i] !== t) continue;
          if (C[i] === j) dj++;
          if (C[i] > 0) dall++; else c++;
        }
        if (dall > 0) {
          F += S * dj / atRisk;
          S *= 1 - dall / atRisk;
          pts.push([t, F]);
        }
        atRisk -= dall + c;
      }
      return pts;
    }

    function valueAt(pts, t) {
      var v = 0;
      for (var i = 0; i < pts.length; i++) if (pts[i][0] <= t) v = pts[i][1];
      return v;
    }

    function stepPath(pts, tMax) {
      // 补到 tMax，保持阶梯
      var out = pts.slice();
      var last = pts[pts.length - 1];
      if (last[0] < tMax) out.push([tMax, last[1]]);
      return out;
    }

    function draw() {
      var t = +slider.value;
      sliderOut.textContent = t + " 天";
      host.innerHTML = "";

      var mode = sel.value;
      var showKM = mode !== "cif", showCIF = mode !== "km";
      var wrap = document.createElement("div");
      wrap.style.display = "grid";
      wrap.style.gridTemplateColumns = "1fr";
      wrap.style.gap = "10px";
      host.appendChild(wrap);

      function panel(kind) {
        var box = document.createElement("div");
        wrap.appendChild(box);
        var title = document.createElement("div");
        title.style.cssText = "font-size:.8rem;font-weight:650;color:var(--ink-2);margin:0 0 4px 6px";
        title.textContent = kind === "km" ? "① 1 − KM（把另一病因当删失）" : "② Aalen–Johansen 累积发病率";
        box.appendChild(title);
        var plot = document.createElement("div");
        box.appendChild(plot);

        var c = new Surv.Chart(plot, {
          height: 240, xLabel: "移植后天数", yLabel: kind === "km" ? "1 − Ŝ_j(t)" : "F̂_j(t)",
          yDomain: [0, 1.05], xDomain: [0, 380], xTicks: 6, yTicks: 5,
          yFormat: function (v) { return v.toFixed(2); }
        });
        c.setScales([0, 380], [0, 1.05]).axes();

        var a = kind === "km" ? kmComplement(1) : aj(1);
        var b = kind === "km" ? kmComplement(2) : aj(2);
        c.step(stepPath(a, 380), { color: "var(--series-1)", width: 2.4 });
        c.step(stepPath(b, 380), { color: "var(--series-2)", width: 2.4, dash: "6 4" });
        c.vline(t, { color: "var(--ink-3)", dash: "3 3" });
        var va = valueAt(a, t), vb = valueAt(b, t);
        c.dots([[t, va]], { color: "var(--series-1)", r: 4.5 });
        c.dots([[t, vb]], { color: "var(--series-2)", r: 4.5 });

        return { c: c, va: va, vb: vb };
      }

      var r1 = null, r2 = null;
      if (showKM) r1 = panel("km");
      if (showCIF) r2 = panel("cif");

      var kmA = valueAt(kmComplement(1), t), kmB = valueAt(kmComplement(2), t);
      var ajA = valueAt(aj(1), t), ajB = valueAt(aj(2), t);
      var line1 = '<div>t = <b>' + t + '</b> 天：KM 补集 排斥 <b>' + kmA.toFixed(3) +
        '</b>、血栓 <b>' + kmB.toFixed(3) + '</b>，和 = <b>' + (kmA + kmB).toFixed(3) + '</b>' +
        (kmA + kmB > 1.001 ? '（> 1，荒谬）' : '') + '。</div>';
      var line2 = '<div>同一时刻的累积发病率：排斥 <b>' + ajA.toFixed(3) + '</b>、血栓 <b>' +
        ajB.toFixed(3) + '</b>，和 = <b>' + (ajA + ajB).toFixed(3) +
        '</b>（恒 ≤ 1，且 370 天时恰为 1）。</div>';
      readout.innerHTML = line1 + line2;
    }

    slider.addEventListener("input", draw);
    sel.addEventListener("change", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

### 12.3.6 方差与置信区间

Collett 给出 $\hat F_j(t)$ 的方差（原书 (12.5) 之后）：

$$
\begin{aligned}
\var\{\hat F_j(t)\}={}&\sum_{i:\,t_i\le t}\Bigg[\{\hat F_j(t)-\hat F_j(t_i)\}^2\frac{\delta_i}{n_i(n_i-\delta_i)}
+\hat S(t_{i-1})^2\frac{\delta_{ij}(n_i-\delta_{ij})}{n_i^3}\Bigg]\\
&-2\sum_{i:\,t_i\le t}\{\hat F_j(t)-\hat F_j(t_i)\}\,\hat S(t_{i-1})\frac{\delta_{ij}}{n_i^2},
\end{aligned}
$$

其中 $\delta_i=\sum_j\delta_{ij}$ 是 $t_i$ 时刻的**总**事件数。

这个公式看着吓人，结构其实清楚：

- **第一项**：$\hat F_j(t_i)$ 之前的累积不确定性，按"还剩多少要累积"（$\hat F_j(t)-\hat F_j(t_i)$）加权——与 RMST 的 $A_j$ 是同一个思想（第 11 讲 11.3.1 节）；
- **第二项**：$t_i$ 时刻本身的不确定性，即 Nelson–Aalen 增量的方差 $\delta_{ij}(n_i-\delta_{ij})/n_i^3$，乘上 $\hat S^2$；
- **第三项**：前面两项的**协方差**修正，带负号。

**退化为 Greenwood**。当 $m=1$ 时，$\hat S(t_{i-1})=n_i(n_i-\delta_i)^{-1}\hat S(t_i)$，上式开方后正好化为 KM 的 Greenwood 公式（第 2 讲式 2.12）。这是"公式对不对"的一个自检。

**技术细节（重要）**：公式里出现 $n_i-\delta_i$ 与 $n_i^3$。如果**最后一个**事件时刻有 $n_i=\delta_i$（所有还在风险集里的人都失败了），分母为零，方差**无定义**。例 12.2 的 370 天正是这种情形——8 个人全失败。所以：

- 370 天处**不能**用这个公式算标准误；
- 实践中通常报告到最后一个事件**之前**的时刻，或用 bootstrap；
- 软件（如 `survfit` 的多状态模式）会给出 `NA` 或干脆不报。

> **复现说明**：本讲用 R 独立实现了这个方差公式，在 80 天处得 $\mathrm{se}\{\hat F_1\}=0.153$、294 天处 $0.171$、$\mathrm{se}\{\hat F_2(294)\}=0.177$；370 天处如预期返回 `NaN`（$n_i=\delta_i=1$）。原书没有印出这组标准误，所以这里只作一致性检查，不与书中数字对照。

### 12.3.7 例 12.4　四因累积发病率

图 12.1 是 1761 例肝移植受者四种失败原因的累积发病率曲线。要点：

- **"其他原因"最高**，12 年时约 0.102；
- 复发性疾病约 0.060；
- 血栓约 0.055；
- 排斥最低，约 0.025。

四条曲线之和在 12 年时约 $0.025+0.055+0.060+0.102=0.242$，对应 $\hat S(12\text{ 年})\approx0.758$——与"261/1761 ≈ 15% 失败、其余删失"的量级一致（失败只是一部分，死亡也删失）。

图 12.2 按原发疾病分层，比较血栓的累积发病率：PBC 与 PSC 相近且高于 ALD。Collett 明确说"需要更正式的分析才能判断差异是否显著"，并把这件事交给 12.4、12.5 的模型。

> **两图的数值无法复现**：全书数据未公开，本讲没有 1761 例的记录。图中的数字（0.025 / 0.055 / 0.060 / 0.102）直接引自原书，仅用于说明量级。

### 12.3.8 三个派生量

由 $F_j(t)$ 可以立刻得到两个条件概率（原书 12.3.3 节）：

$$
\P(T<t\mid C=j)=\frac{F_j(t)}{\pi_j},
\qquad
\P(C=j\mid T<t)=\frac{F_j(t)}{F(t)},\quad F(t)=1-S(t).
$$

第一个读作："**在最终死于原因 $j$ 的人里**，有多大比例在 $t$ 之前死亡？"——这是该病因的**条件**时间分布。

第二个读作："**在 $t$ 之前死亡的人里**，有多大比例是死于原因 $j$？"——这是该时点的**死因构成**。

两者都由 $\hat F_j(t)$ 直接算出，不需要额外估计。临床上第二个更常用：它回答"这个中心今年的死亡，有多少是排斥造成的"。

### 12.3.9 组间比较：Gray 检验

累积发病率曲线可以用类似 log-rank 的检验比较，最常用的是 **Gray 检验**（Gray, 1988），另有 Pepe–Mori (1993) 的方法。

Collett 没有展开，理由是"建模方法提供了替代方案"。这个取舍值得理解：

- Gray 检验比较的是**亚分布风险**，原假设是"各组 $F_j(t)$ 相同"；
- 它**不是** log-rank 的简单套用——log-rank 比较的是病因特异性风险；
- 两者可以给出不同结论，因为 $F_j$ 依赖所有病因（12.3.3 节）。

**实践建议**：如果只想看"两组累积发病率是否不同"，Gray 检验够用；如果要**校正协变量**、要**估计效应大小**，直接上 Fine–Gray（12.5 节）。本讲的 R 脚本用 `survival::finegray()` 实现后者，因为本机没有 `cmprsk`。

> **软件提示**：`cmprsk::cuminc()` 给 Gray 检验，`cmprsk::crr()` 给 Fine–Gray；`survival::finegray()` + `coxph()` 是等价路线，且与 `coxph` 的残差、`cox.zph` 等工具无缝衔接。本讲选后者，因为后续的模型检验（12.6 节）要用 `cox.zph`。
---

## 12.4 对病因特异性风险建模

### 12.4.1 模型与解释

对第 $i$ 个个体、第 $j$ 个病因，设

$$
h_{ij}(t)=\exp(\beta_j'x_i)\,h_{0j}(t),\qquad j=1,\dots,m. \tag{12.4 后}
$$

每个病因有**自己的**系数 $\beta_j$ 与**自己的**基线 $h_{0j}(t)$。这不是一个模型，是 $m$ 个模型。

**怎么拟合**：对每个病因 $j$ 生成一份病因特异性数据——$j$ 的死亡记为事件，其他病因的死亡记为删失——然后对这份数据拟合普通的 Cox 或 Weibull 模型。12.4.3 节会证明这样做在似然上是**严格等价**的，不是近似。

**系数怎么解释**。$\exp(\beta_{jk})$ 是"协变量 $x_k$ 增加一个单位时，**因原因 $j$ 而死的瞬时风险**的比值"——但这句话有一个重要的限定：

> 这些 HR 对应的是**其他死因被移除或假定不发生**的情形。

为什么？因为把竞争事件当删失，等价于假定这些人"如果没死于竞争事件，就会继续以原来的风险暴露于原因 $j$"。这是一个**反事实**的假定。它的后果是：$h_j$ 可能被**高估**（Collett 的原话），而且高估的幅度依赖竞争事件的强度。

**两个无法回避的问题**：

1. **独立删失假定**。把竞争事件当删失，要求"竞争事件的发生与原因 $j$ 的风险独立"。若两者相关（例如病情重的人既更容易死于感染、也更容易死于排斥），这个假定不成立。
2. **不可检验**。如 12.3.2 节所述，竞争风险数据无法检验这个独立性。

Collett 的判断是：**尽管有这些缺陷，当研究兴趣集中在"协变量如何直接影响某个病因的风险、而不考虑其他病因"时，这个方法仍然合理**。这句话值得反复读——它划定了病因特异性模型的适用边界。

### 12.4.2 为什么不能从 $h_j$ 推 $F_j$

在单一终点（$m=1$）时，$S(t)=\exp\{-H(t)\}$，所以对 $h$ 建模就等于对 $S$ 建模，进而对 $F=1-S$ 建模。**竞争风险下这条链断了**。

由 (12.5)，

$$
F_j(t)=\int_0^t h_j(u)\exp\Big\{-\sum_{k=1}^m H_k(u)\Big\}\,\mathrm{d}u .
$$

$F_j$ 依赖**所有** $H_k$，$k\ne j$ 也在里面。所以：

- 即使你知道 $x$ 如何影响 $h_j$，你**仍然不知道**它如何影响 $F_j$——因为 $x$ 也会影响其他 $h_k$，从而通过 $S(u)$ 改变 $F_j$；
- 两个协变量可以有**相同的病因特异性 HR**，却有不同的亚分布效应；
- 反过来，**方向相反**也是可能的——例 12.7 就是。

如果研究问题是"$x$ 如何影响**累积发病率**"，就必须**直接对 $F_j$ 建模**。这是 12.5 节 Fine–Gray 的出发点。

### 12.4.3 偏似然按病因分解

Collett 给了一个漂亮的代数论证：病因特异性 Cox 模型的偏似然**可以拆成 $m$ 个独立的偏似然**。

考虑第 $i$ 个个体在第 $i$ 个有序死亡时刻 $t_i$ 死于原因 $j$ 的概率，条件是在 $t_i$ 的风险集中**有人**死于原因 $j$：

$$
\frac{\exp(\beta_j'x_i)}{\sum_{l\in R(t_i)}\exp(\beta_j'x_l)}, \tag{12.6}
$$

其中 $R(t_i)$ 是 $t_i$ 之前存活且未删失的人。

**关键观察**：这个条件概率的分母**只包含原因 $j$ 的项**。为什么？因为我们条件在"有人死于原因 $j$"上——竞争事件在给定这个条件后不提供关于 $\beta_j$ 的信息。

把 $n$ 个个体、$m$ 个病因合起来写：

$$
L_p=\prod_{i=1}^n\prod_{j=1}^m\left\{\frac{\exp(\beta_j'x_i)}{\sum_{l\in R(t_i)}\exp(\beta_j'x_l)}\right\}^{\delta_{ij}}
=\prod_{j=1}^m\underbrace{\prod_{i=1}^n\left\{\frac{\exp(\beta_j'x_i)}{\sum_{l\in R(t_i)}\exp(\beta_j'x_l)}\right\}^{\delta_{ij}}}_{\text{第 }j\text{ 个病因的偏似然}} .
$$

**乘积按 $j$ 分解**，每个因子只含 $\beta_j$。所以最大化 $L_p$ 等价于**分别**最大化 $m$ 个偏似然——每个对应一份病因特异性数据。

这就是"可以分开拟合"的**代数理由**，而不是"软件恰好支持"。

> **注意分母里的风险集**：$R(t_i)$ 是**所有**在 $t_i$ 仍存活的人，不管他们将来死于什么。这与 Fine–Gray 的风险集（12.5.3 节）不同——后者把已死于竞争原因的人也**放回去**，只是加了权重。这个差别是两种模型的根本区别。

### 12.4.4 全似然也按病因分解

对参数模型（$h_{0j}$ 完全指定），同样的分解成立。

设第 $i$ 个个体在 $t_i$ 死于原因 $c_i$，其似然贡献是 $f_{c_i}(t_i)$；删失（$c_i=0$）的贡献是 $S(t_i)$。记 $\delta_i=1$ 若非删失，则

$$
L=\prod_{i=1}^n f_{c_i}(t_i)^{\delta_i}S(t_i)^{1-\delta_i}. \tag{12.7}
$$

用 (12.2) 的 $f_{c_i}(t)=h_{c_i}(t)S(t)$：

$$
L=\prod_{i=1}^n\{h_{c_i}(t_i)\}^{\delta_i}S(t_i). \tag{12.8}
$$

再用 (12.3) 的 $S(t_i)=\prod_j\exp\{-H_j(t_i)\}$，并引入 $\delta_{ij}=\mathbb{1}(c_i=j)$：

$$
L=\prod_{i=1}^n\prod_{j=1}^m h_j(t_i)^{\delta_{ij}}\exp\{-H_j(t_i)\}. \tag{12.9}
$$

**这一步是全部的魔法**：$\prod_j$ 与 $\prod_i$ 可以交换顺序，于是

$$
L=\prod_{j=1}^m\underbrace{\prod_{i=1}^n h_j(t_i)^{\delta_{ij}}\exp\{-H_j(t_i)\}}_{\text{第 }j\text{ 个病因的似然}} .
$$

括号里的因子，正好是"把其他病因当删失"时第 $j$ 个病因的似然（与 (12.8) 同形）。所以参数模型也可以**分开拟合**。

> **复现说明**：本讲用小鼠数据（$n=181$，无删失）做了数值验证。对三个病因分别拟合指数模型（$h_j$ 为常数），得 $\hat\lambda=(0.00226,\,0.00298,\,0.00431)$；把三参数放在一起做联合极大似然，得到**完全相同**的三个值。这验证了 (12.9) 的分解——如果分解不成立，联合拟合与分别拟合会有差异。

### 12.4.5 例 12.5　肝移植的病因特异性模型

Collett 对 1761 例数据拟合了四个病因特异性 Cox 模型，协变量为年龄（线性）、性别、原发疾病。表 12.5 摘录：

<div class="table-wrap">

| 变量 | 排斥 | 血栓 | 复发性疾病 | 其他 |
|:--- |---:|---:|---:|---:|
| 年龄（每岁） | 0.97 (0.93, 1.00) | 0.98 (0.96, 1.00) | 0.98 (0.95, 1.01) | **1.03** (1.01, 1.05) |
| 男性 | 0.60 (0.26, 1.37) | 1.07 (0.61, 1.90) | 0.89 (0.44, 1.80) | 0.92 (0.59, 1.43) |
| PBC | 0.68 (0.24, 1.91) | 1.80 (0.94, 3.46) | **0.34** (0.12, 1.01) | 0.66 (0.38, 1.13) |
| PSC | 1.14 (0.46, 2.84) | 1.61 (0.89, 2.92) | 1.76 (0.90, 3.44) | 1.34 (0.86, 2.08) |
| ALD | 1.00 | 1.00 | 1.00 | 1.00 |

</div>

读法：

- **年龄**：对排斥与血栓是**保护**（HR < 1，但 CI 都贴着 1），对"其他原因"是**危险**（HR 1.03，CI 1.01–1.05，显著）。这个方向的分化很典型——老年患者的排斥风险低（免疫反应弱），但死于其他原因的风险高。
- **性别**：四个病因的 CI 全部跨 1，没有证据。
- **PBC vs ALD**：复发性疾病的 HR 0.34（CI 0.12–1.01，**边界**），血栓的 HR 1.80（CI 0.94–3.46，**边界**）。Collett 的措辞是"PBC 患者复发性疾病的风险更低，且有**提示**（suggestion）PBC 患者血栓的发病率更高"——注意他用的是"提示"，不是"证明"。

> **无法复现**：全书 1761 例数据未公开，本讲只有表 12.1 的 20 例。对这 20 例拟合同样的模型，事件数只有 2/1/2/2，**无法估计 4 个协变量**。本讲的 R 脚本会运行并明确打印"事件数不足，跳过"。表 12.5 的数字直接引自原书，仅作讲解。

### 12.4.6 参数化累积发病率：为什么罕用

一个诱人的想法是：既然 $F_j(t)=\P(T<t,C=j)$，为什么不直接假定 $F_j$ 有某种参数形式？

Collett 用最简单的指数情形演示了后果。设病因 $j$ 的生存时间（条件于 $C=j$）服从均值 $\theta_j^{-1}$ 的指数分布：

$$
\P(T<t\mid C=j)=1-e^{-\theta_jt},
$$

于是

$$
F_j(t)=\P(T<t\mid C=j)\P(C=j)=\pi_j(1-e^{-\theta_jt}).
$$

当 $t\to\infty$ 时 $F_j\to\pi_j$，符合要求。密度是 $f_j(t)=\pi_j\theta_je^{-\theta_jt}$。代入 (12.2)：

$$
\lambda_j(t)=\frac{\pi_j\theta_je^{-\theta_jt}}{\prod_{k}\{1-\pi_k(1-e^{-\theta_kt})\}} .
$$

**这个"病因特异性风险"不是常数**，尽管条件分布是指数的。原因在分母：$S(t)=\prod_k\{1-F_k(t)\}$ 随时间下降，把分子"除"上去了。

后果是：对 $F_j$ 参数化，等于对 $h_j$ 施加了一个**非常复杂、难以解释**的参数约束。似然 (12.7) 需要数值优化，而且模型参数（$\pi_j,\theta_j$）与临床关心的效应（HR）没有直接对应。

Collett 的结论很干脆：

> 即使在各病因生存时间服从指数分布的情形下，相应的似然函数形式也很复杂，需要用数值方法求解……因此，**累积发病率的参数模型在实践中很少使用**。

**正确的路线**有两条：

1. 对 $h_j$ 参数化（Weibull、分段指数等），分别拟合，然后用 (12.5) 或数值积分算 $F_j$；
2. 用 Fine–Gray 直接对**亚分布风险**建模（12.5 节）——这是半参数的，且系数直接对应 $F_j$ 的效应。

---

## 12.5 对累积发病率建模：Fine–Gray

### 12.5.1 从"谁还在风险集里"说起

标准 Cox 的风险集是"**还活着、尚未发生任何事件**的人"。竞争风险下，一个人一旦死于其他原因，就退出了这个集合。

但如果我们关心的是 $F_j(t)$——"到 $t$ 为止因 $j$ 死亡的比例"——那么一个已经死于血栓的人**仍然"占据"着一个将来可能死于排斥的位置**（只是这个位置已经不可能实现了）。Fine–Gray 的核心思想是：**把这些人留在风险集里，但给他们越来越小的权重**。

### 12.5.2 亚分布风险

定义**亚分布风险函数**（subdistribution hazard function，简称 subhazard）：

$$
\lambda_j(t)=-\frac{\mathrm{d}}{\mathrm{d}t}\log\{1-F_j(t)\}
=\frac{1}{1-F_j(t)}\frac{\mathrm{d}F_j(t)}{\mathrm{d}t}. \tag{12.10}
$$

这个定义与第 1 讲的 $h(t)=-\frac{\mathrm{d}}{\mathrm{d}t}\log S(t)$ 完全同构，只是把 $S$ 换成 $1-F_j$。

**$1-F_j(t)$ 是什么**？是"到 $t$ 为止**尚未**死于原因 $j$ 的概率"。它包括两部分人：

- 还活着、尚未发生任何事件的人；
- 已经死于**其他**原因的人。

第二类人被**算作"仍在风险集里"**——这就是 Fine–Gray 与 Cox 的根本区别。

把 (12.10) 写成极限形式：

$$
\lambda_j(t)=\lim_{\delta t\to0}\frac{\P(t\le T\le t+\delta t,\ C=j\mid T\ge t\ \text{或}\ \{T\le t,\ C\ne j\})}{\delta t}.
$$

条件里多了一句"**或已死于其他原因**"。这是全章最容易被忽略、也最容易被误解的一句话。

> **教学补充（一个常见的误读）**：有人把亚分布风险解释成"如果这个人没死于竞争事件，他死于 $j$ 的风险"。**这是错的**。那种解释对应的是病因特异性风险（在反事实世界里移除竞争事件）。亚分布风险的定义**不涉及反事实**：它就是把已经死于其他原因的人**形式上留在分母里**。代价是这个风险函数**没有直接的生物学解释**——Collett 自己说"亚分布风险函数难以解释"。它的价值在于**与 $F_j$ 一一对应**：由 (12.10) 可解出
> $$F_j(t)=1-\exp\{-\Lambda_j(t)\},$$
> 所以对 $\lambda_j$ 建模就是对 $F_j$ 建模。

### 12.5.3 Fine–Gray 模型

对亚分布风险假定 Cox 形式：

$$
\lambda_{ij}(t)=\exp(\beta_j'x_i)\,\lambda_{0j}(t), \tag{12.11}
$$

其中 $\lambda_{0j}(t)$ 是基线亚分布风险。**亚分布风险之间假定成比例**——这是 Fine–Gray 的 PH 假定。

**加权偏似然**：

$$
\prod_{h=1}^{r_j}\frac{\exp(\beta_j'x_h)}{\sum_{l\in R(t_{(h)})}w_{hl}\exp(\beta_j'x_l)}, \tag{12.12}
$$

其中：

- 乘积遍历**死于原因 $j$** 的 $r_j$ 个个体，$t_{(1)}<\dots<t_{(r_j)}$ 是他们的死亡时刻；
- $R(t_{(h)})$ 是"**扩展的**风险集"：所有在 $t_{(h)}$ 之前未发生事件的人（$t_l\ge t_{(h)}$）**加上**所有在 $t_{(h)}$ 之前已死于竞争原因的人（$t_l<t_{(h)}$，$c_l\ne j$）；
- 权重

$$
w_{hl}=\frac{\hat S_c(t_{(h)})}{\hat S_c(\min\{t_{(h)},t_l\})},
$$

$\hat S_c$ 是**删失时间**的 KM 估计。

### 12.5.4 权重 $w_{hl}$ 怎么读

先看 $\hat S_c$ 怎么算。Collett 的描述是：

> 把数据集中**所有类型的事件时间都视为删失时间**，同样把**所有删失时间都视为事件时间**，再由所得数据计算 KM。

这叫**反向 KM**（reverse Kaplan–Meier）。它估计的是"**仍然在观察中**"的概率——也就是删失分布的生存函数。第 11 讲的 R 脚本里已经用过这个技巧。

现在看权重：

**情形 A：$t_l\ge t_{(h)}$（此人在 $t_{(h)}$ 时仍活着）**。此时 $\min\{t_{(h)},t_l\}=t_{(h)}$，分子分母相同，$w_{hl}=1$。这些人按原样进入风险集。

**情形 B：$t_l<t_{(h)}$ 且 $c_l\ne j$（此人在 $t_{(h)}$ 之前已死于竞争原因）**。此时 $\min\{t_{(h)},t_l\}=t_l$，

$$
w_{hl}=\frac{\hat S_c(t_{(h)})}{\hat S_c(t_l)}<1 .
$$

这个比值的意思是：**"活到 $t_{(h)}$ 仍在观察中"的概率 / "活到 $t_l$ 仍在观察中"的概率**。它衡量的是"这个人在 $t_l$ 之后**本应还能被观察到 $t_{(h)}$** 的概率"。

**情形 C：$t_l<t_{(h)}$ 且 $c_l=j$**。不可能——$t_l$ 是原因 $j$ 的死亡时刻，而 $t_{(h)}$ 遍历的是同一组时刻，若 $t_l<t_{(h)}$ 则此人已在更早的 $j$ 事件里出现过。

**权重的两个性质**：

1. **随时间衰减**。$t_{(h)}$ 越晚，$\hat S_c(t_{(h)})$ 越小，$w_{hl}$ 越小。所以"早期死于竞争原因的人，对晚期结果的影响越来越小"。这符合直觉——一个 1 年时死于血栓的人，对 10 年时的排斥风险不该有太大发言权。
2. **$w_{hl}=1$ 当且仅当 $t_l\ge t_{(h)}$**。所有仍活着的人权重都是 1，只有"已死"的人被降权。

> **为什么叫 IPCW**：$w_{hl}$ 是**逆概率删失加权**（inverse probability of censoring weighting）的一种。$\hat S_c(t_{(h)})/\hat S_c(t_l)=\P(\text{观察到 }t_{(h)}\mid\text{观察到 }t_l)$ 的倒数形式，把"因竞争事件而缺失"的信息用概率重新加权回来。

### 12.5.5 手算：四例玩具数据

用一个最小例子把权重算一遍。四个病人：

| $i$ | $t_i$ | $c_i$ |
|---:|---:|:---|
| 1 | 10 | 1（关注的原因） |
| 2 | 20 | 2（竞争原因） |
| 3 | 30 | 0（删失） |
| 4 | 40 | 1 |

**第一步：反向 KM**。把"删失"（$c=0$）当事件、"事件"当删失：

| 时间 | 风险集 | 删失数 | $\hat S_c$ |
|---:|---:|---:|---:|
| 30 | 2 | 1 | $1\times\frac{1}{2}=0.5$ |

所以 $\hat S_c(t)=1$（$t<30$），$0.5$（$t\ge30$）。

**第二步：展开成计数过程格式**。关注原因是 1，事件时刻为 $t_{(1)}=10$、$t_{(2)}=40$。已死于竞争原因的病人 2 被"延长"到所有事件时刻之后，并在删失分布发生变化处切开：

| $i$ | 区间 | 事件指示 | 权重 |
|---:|---|:---:|---:|
| 1 | (0, 10] | 1 | 1 |
| 2 | (0, 30] | 0 | 1 |
| 2 | (30, 40] | 0 | $\hat S_c(40)/\hat S_c(20)=0.5/1=0.5$ |
| 3 | (0, 30] | 0 | 1 |
| 4 | (0, 40] | 1 | 1 |

**这个 0.5 就是"衰减"**：病人 2 在 20 天死于竞争原因，但到 30 天时只剩一半人还在观察中，所以他对 40 天那个事件时刻的"代表性"只剩一半。

**权重什么时候等于 1？** 换一组数据，把删失挪到竞争事件**之前**：

| $i$ | $t_i$ | $c_i$ |
|---:|---:|:---|
| 1 | 10 | 1 |
| 2 | 15 | 0（删失） |
| 3 | 25 | 2（竞争） |
| 4 | 40 | 1 |

反向 KM：$t=15$ 删失，风险集 3，$\hat S_c(15)=2/3$；此后不再有删失，所以 $\hat S_c(t)=2/3$ 对 $t\ge15$。病人 3 在 $t_{(2)}=40$ 的权重是

$$
w=\frac{\hat S_c(40)}{\hat S_c(25)}=\frac{2/3}{2/3}=1 .
$$

**关键区别**：这里删失的"下跳"发生在竞争死亡**之前**，分子分母同时包含它，比值抵消。只有当删失下跳落在"竞争死亡时刻"与"所考察的事件时刻"**之间**时，权重才小于 1。

再看第三组，把删失挪到竞争事件之后：

| $i$ | $t_i$ | $c_i$ |
|---:|---:|:---|
| 1 | 10 | 1 |
| 2 | 15 | 2（竞争） |
| 3 | 25 | 0（删失） |
| 4 | 40 | 1 |

反向 KM：$t=25$ 删失，风险集 2，$\hat S_c(25)=1/2$。病人 2 在 $t_{(2)}=40$ 的权重

$$
w_{2}=\frac{\hat S_c(40)}{\hat S_c(15)}=\frac{1/2}{1}=0.5 ,
$$

与第一组相同。

> **复现说明**：上面三组数据都用 `survival::finegray()` 实际跑过，输出的 `fgstart / fgstop / fgstatus / fgwt` 与手算一致。第一组病人 2 的两行确实是 `(0,30]` 权重 1 与 `(30,40]` 权重 0.5；第二组权重全为 1；第三组病人 2 为 `(0,25]` 权重 1 与 `(25,40]` 权重 0.5。**权重不是"只要死于竞争原因就降权"，而是由删失分布下跳的位置决定**。

### 12.5.6 基线累积亚分布风险与 $F_j$ 的还原

由 (12.10)，

$$
F_{ij}(t)=1-\exp\{-\Lambda_{ij}(t)\},\qquad
\Lambda_{ij}(t)=\exp(\beta_j'x_i)\,\Lambda_{0j}(t).
$$

基线用**加权** Nelson–Aalen 估计：

$$
\hat\Lambda_{0j}(t)=\sum_{t_{(h)}\le t}\frac{d_h}{\sum_{l\in R(t_{(h)})}w_{hl}\exp(\hat\beta_j'x_l)} ,
$$

$d_h$ 是 $t_{(h)}$ 处的原因 $j$ 死亡数。注意分母是**加权**风险集之和——这是与普通 Nelson–Aalen 的唯一区别。

于是

$$
F_{ij}(t)=1-\{1-F_{0j}(t)\}^{\exp(\beta_j'x_i)},\qquad F_{0j}(t)=1-\exp\{-\Lambda_{0j}(t)\}.
$$

**这个式子说明 Fine–Gray 直接对 $F_j$ 建模**：基线 $F_{0j}$ 加上一个"幂变换"，形式与 Cox 的 $S_i=\{S_0\}^{\exp(\beta'x)}$ 完全平行。Collett 特意强调这一点："这强调指出，此处直接建模的量正是人们所直接关心的量。"

### 12.5.7 例 12.6　肝移植的亚分布模型

表 12.6 是 Fine–Gray 的结果。与表 12.5（病因特异性）对照：

<div class="table-wrap">

| 变量 | 排斥 CS / SD | 血栓 CS / SD | 复发 CS / SD | 其他 CS / SD |
|:--- |---:|---:|---:|---:|
| 年龄 | 0.97 / 0.97 | 0.98 / 0.98 | 0.98 / 0.98 | 1.03 / 1.03 |
| 男性 | 0.60 / 0.60 | 1.07 / 1.08 | 0.89 / 0.89 | 0.92 / 0.90 |
| PBC | 0.68 / 0.69 | 1.80 / **1.83** | 0.34 / 0.35 | 0.66 / 0.67 |
| PSC | 1.14 / 1.10 | 1.61 / 1.59 | 1.76 / 1.68 | 1.34 / 1.34 |

</div>

**两组数字几乎一样**。Collett 的解释是："这表明移植物衰竭的各竞争病因之间**关联很小**。"

这是一个重要的诊断性观察：**当病因特异性 HR ≈ 亚分布 HR 时，说明竞争风险很弱**（各病因近似独立，$S(u)$ 的"抢人"效应不明显）。反过来，**当两者差距大时，竞争风险很强**——下一节的小鼠数据就是。

### 12.5.8 例 12.7　小鼠数据：方向相反的经典案例

数据：181 只 RFM 系雄性小鼠，5–6 周龄时接受 300 rad 辐射，一组标准环境（$n=99$）、一组无菌环境（$n=82$），随访至死亡并尸检确定死因。**无删失**。三种死因：胸腺淋巴瘤、网状细胞肉瘤、其他原因。

事件数：

<div class="table-wrap">

| 死因 | 标准环境 | 无菌环境 | 合计 |
|:---|---:|---:|---:|
| 胸腺淋巴瘤 | 22 | 29 | 51 |
| 网状细胞肉瘤 | 38 | 15 | 53 |
| 其他原因 | 39 | 38 | 77 |
| **合计** | **99** | **82** | **181** |

</div>

**表 12.8：病因特异性 Cox**

<div class="table-wrap">

| 死因 | HR（无菌 vs 标准） | 95% CI | $P$ |
|:---|---:|:---:|---:|
| 胸腺淋巴瘤 | 1.36 | (0.78, 2.38) | 0.28 |
| 网状细胞肉瘤 | 0.13 | (0.07, 0.26) | < 0.001 |
| 其他原因 | 0.31 | (0.17, 0.55) | < 0.001 |

</div>

**表 12.9：Fine–Gray 亚分布模型**

<div class="table-wrap">

| 死因 | 亚分布 HR（无菌 vs 标准） | 95% CI | $P$ |
|:---|---:|:---:|---:|
| 胸腺淋巴瘤 | 1.68 | (0.97, 2.92) | 0.066 |
| 网状细胞肉瘤 | 0.39 | (0.22, 0.70) | 0.002 |
| 其他原因 | **1.01** | (0.64, 1.57) | **0.98** |

</div>

**对比"其他原因"这一行**：

- 病因特异性：HR = 0.31，$P<0.001$，**无菌环境显著降低**其他原因死亡的风险；
- 亚分布：HR = 1.01，$P=0.98$，**完全没有效应**。

**同一个数据、同一个变量、同一个病因，两个模型给出相反的结论。** 这不是数值错误，而是两个模型在回答不同的问题。

**怎么理解**？Collett 的解释是关键：

> 对于其他原因死亡，在事件相对较少的早期，标准环境的发病率高于无菌环境。在事件较多的晚期，两条发病率曲线靠得更近，而在 800 天之后，无菌环境的发病率**更高**。

也就是说：

- **早期**（事件少）：无菌环境的其他原因死亡**少**——这就是病因特异性 HR 0.31 反映的"瞬时风险低"；
- **晚期**（事件多）：无菌环境的其他原因死亡**多**——累积起来把总比例拉平了；
- 结果：**累积发病率**在两组几乎相同（1.01），但**瞬时风险**在早期差很多（0.31）。

**这不是矛盾，是"率"与"比例"的区别**。一个简单的类比：A 城每天下雨的概率是 B 城的 1/3，但 A 城下了 300 天、B 城只下了 100 天——因为 A 城的"雨季"更长。累积量可以相同，瞬时率可以差很多。

### 12.5.9 什么时候用哪个

这张表是全章的实践总结：

| 问题 | 用哪个模型 | 系数解释 | 风险集 |
|---|---|---|---|
| 协变量如何影响**发病机制**（瞬时风险） | 病因特异性 Cox / Weibull | 在"其他病因被移除"的反事实下，原因 $j$ 的风险比 | 只含仍存活者 |
| 协变量如何影响**最终结局**（绝对风险） | Fine–Gray | 亚分布风险比；方向与 $F_j$ 的效应一致 | 含已死于竞争原因者（加权） |
| 只想描述"到 $t$ 为止有多少人死于 $j$" | Aalen–Johansen | 无需模型 | — |
| 比较两组 $F_j$ 是否相同 | Gray 检验 | — | — |

**一个经验法则**：

- 如果竞争风险**弱**（各病因近似独立、$\pi_j$ 接近 1），两个模型给出的 HR 接近，用哪个都行——Collett 的肝移植数据就是这种情形；
- 如果竞争风险**强**（某个病因的 $\pi_j$ 明显小于 1），两者会分道扬镳，**必须**根据问题选模型；
- 报告时**两个都给**是最稳妥的做法：病因特异性 HR 说明机制，亚分布 HR 说明结局。

> **教学补充（为什么不能"两个都显著才算数"）**：这两个模型的原假设不同（$h_j$ 无效应 vs $F_j$ 无效应），所以"两个都显著"不是金标准。正确的做法是**先确定问题**：如果临床决策关心"五年内有多少人会因排斥失去移植物"，就该看 Fine–Gray；如果关心"某种免疫抑制机制是否降低排斥的瞬时风险"，就该看病因特异性模型。
### 12.5.10 一张图看清两条路线

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 12.2　小鼠数据：累积发病率曲线与两种风险比</p>
    <p class="viz-sub">上图是三种死因的累积发病率，实线为标准环境、虚线为无菌环境。下图把病因特异性 HR（蓝）与亚分布 HR（橙）画在同一张森林图上。选“其他原因”，看两条区间一个远离 1、一个跨过 1。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="mice-cause">死因</label>
        <select id="mice-cause">
          <option value="0" selected>三种一起看</option>
          <option value="1">胸腺淋巴瘤</option>
          <option value="2">网状细胞肉瘤</option>
          <option value="3">其他原因</option>
        </select>
      </div>
      <div class="ctl" style="min-width:280px">
        <label for="mice-t">时间 t（天）</label>
        <input type="range" id="mice-t" min="0" max="1019" step="1" value="800">
        <output id="mice-t-val">800 天</output>
      </div>
    </div>
    <div id="mice-chart"></div>
    <div class="viz-readout" id="mice-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("mice-chart");
    if (!host) return;
    var D = window.SurvData && window.SurvData.ch12;
    if (!D) return;
    var sel = document.getElementById("mice-cause");
    var slider = document.getElementById("mice-t");
    var sliderOut = document.getElementById("mice-t-val");
    var readout = document.getElementById("mice-readout");

    var CAUSE = ["胸腺淋巴瘤", "网状细胞肉瘤", "其他原因"];
    var COLS = ["var(--series-1)", "var(--series-2)", "var(--series-3)"];
    var taus = D.miceTaus;

    function cifCurve(std, j) {
      var arr = std ? D.miceCifStd[j] : D.miceCifGerm[j];
      var pts = [[0, 0]];
      for (var i = 0; i < taus.length; i++) pts.push([taus[i], arr[i]]);
      return pts;
    }
    function valueAt(pts, t) {
      var v = 0;
      for (var i = 0; i < pts.length; i++) if (pts[i][0] <= t) v = pts[i][1];
      return v;
    }

    function draw() {
      host.innerHTML = "";
      var pick = +sel.value;
      var t = +slider.value;
      sliderOut.textContent = t + " 天";

      /* ---------- 上：CIF 曲线（整幅宽） ---------- */
      var top = document.createElement("div");
      host.appendChild(top);
      var c = new Surv.Chart(top, {
        height: 330, xLabel: "生存时间（天）", yLabel: "累积发病率",
        yDomain: [0, 0.56], xDomain: [0, 1020], xTicks: 7, yTicks: 5,
        yFormat: function (v) { return v.toFixed(2); }
      });
      c.setScales([0, 1020], [0, 0.56]).axes();

      var shows = pick === 0 ? [0, 1, 2] : [pick - 1];
      shows.forEach(function (j) {
        var col = pick === 0 ? COLS[j] : "var(--series-1)";
        c.step(cifCurve(true, j), { color: col, width: 2.3 });
        c.step(cifCurve(false, j), { color: col, width: 2.3, dash: "6 4" });
      });
      c.vline(t, { color: "var(--ink-3)", dash: "3 3" });

      // 图例放到图下方的 HTML 里，避免与曲线重叠
      var lgTop = document.createElement("div");
      lgTop.className = "viz-legend";
      lgTop.style.marginTop = "2px";
      var items = [];
      if (pick === 0) {
        [0, 1, 2].forEach(function (j) {
          items.push('<span class="item"><span class="swatch" style="background:' + COLS[j] + '"></span>' + CAUSE[j] + '</span>');
        });
      } else {
        items.push('<span class="item"><span class="swatch" style="background:var(--series-1)"></span>' + CAUSE[pick - 1] + '</span>');
      }
      items.push('<span class="item"><span class="swatch" style="background:var(--ink-3)"></span>实线 = 标准环境</span>');
      items.push('<span class="item"><span class="swatch dash" style="color:var(--ink-3)"></span>虚线 = 无菌环境</span>');
      lgTop.innerHTML = items.join("");
      host.appendChild(lgTop);

      /* ---------- 下：森林图（整幅宽，分类 y 轴） ---------- */
      var bot = document.createElement("div");
      bot.style.marginTop = "16px";
      host.appendChild(bot);
      var rows = pick === 0 ? [0, 1, 2] : [pick - 1];
      var lo = Math.log(0.05), hi = Math.log(4.2);
      var c2 = new Surv.Chart(bot, {
        height: 60 + rows.length * 62, xLabel: "风险比（对数刻度，横线为 95% CI）",
        yDomain: [0, rows.length], xDomain: [lo, hi], xTicks: 7,
        xFormat: function (v) { var e = Math.exp(v); return e < 1 ? e.toFixed(2) : e.toFixed(1); },
        yFormat: function () { return ""; }
      });
      c2.setScales([lo, hi], [0, rows.length]);
      c2.m.left = 128;
      c2.setScales([lo, hi], [0, rows.length]);
      c2.axes();
      c2.vline(0, { color: "var(--line-strong)", dash: "4 4" });

      rows.forEach(function (j, row) {
        var cs = D.cs[j], fg = D.fg[j];
        var yc = rows.length - row - 0.5;
        var yy1 = yc + 0.14, yy2 = yc - 0.14;

        // 行标签
        var tx = document.createElementNS("http://www.w3.org/2000/svg", "text");
        tx.setAttribute("x", 118);
        tx.setAttribute("y", c2.y(yc) + 4);
        tx.setAttribute("text-anchor", "end");
        tx.setAttribute("fill", "var(--ink-2)");
        tx.setAttribute("font-size", "12");
        tx.textContent = CAUSE[j];
        c2.svg.appendChild(tx);

        function bar(est, l, h, yy, col) {
          c2.line([[Math.log(l), yy], [Math.log(h), yy]], { color: col, width: 2 });
          c2.line([[Math.log(l), yy - 0.05], [Math.log(l), yy + 0.05]], { color: col, width: 2 });
          c2.line([[Math.log(h), yy - 0.05], [Math.log(h), yy + 0.05]], { color: col, width: 2 });
          c2.dots([[Math.log(est), yy]], { color: col, r: 4.2 });
          c2.label(Math.log(h), yy, est.toFixed(2), { dx: 8, dy: 4, color: "var(--ink-2)" });
        }
        bar(cs.hr[0], cs.lo[0], cs.hi[0], yy1, "var(--series-1)");
        bar(fg.hr[0], fg.lo[0], fg.hi[0], yy2, "var(--series-2)");
      });

      // 图例：放在森林图上方一行
      var lg = document.createElement("div");
      lg.className = "viz-legend";
      lg.style.marginTop = "4px";
      lg.innerHTML = '<span class="item"><span class="swatch" style="background:var(--series-1)"></span>病因特异性 HR（其他病因视为删失）</span>' +
        '<span class="item"><span class="swatch" style="background:var(--series-2)"></span>亚分布 HR（Fine–Gray）</span>';
      bot.appendChild(lg);

      /* ---------- 读数 ---------- */
      var parts = [];
      if (pick) {
        var j = pick - 1;
        var s = valueAt(cifCurve(true, j), t), g = valueAt(cifCurve(false, j), t);
        parts.push('<div>t = <b>' + t + '</b> 天，' + CAUSE[j] + '：标准 <b>' + s.toFixed(3) +
          '</b>，无菌 <b>' + g.toFixed(3) + '</b>，差 ' + (g - s).toFixed(3) + '。</div>');
        var cs = D.cs[j], fg = D.fg[j];
        parts.push('<div>病因特异性 HR <b>' + cs.hr[0].toFixed(2) + '</b>（' +
          cs.lo[0].toFixed(2) + '–' + cs.hi[0].toFixed(2) + '）；亚分布 HR <b>' +
          fg.hr[0].toFixed(2) + '</b>（' + fg.lo[0].toFixed(2) + '–' + fg.hi[0].toFixed(2) + '）。</div>');
        if (j === 2) {
          parts.push('<div>同一病因、同一数据：一个说“显著降低”，一个说“没有效应”。</div>');
        }
      } else {
        var vals = [0, 1, 2].map(function (j) {
          return CAUSE[j] + ' ' + valueAt(cifCurve(true, j), t).toFixed(3) + ' / ' +
            valueAt(cifCurve(false, j), t).toFixed(3);
        });
        parts.push('<div>t = <b>' + t + '</b> 天（标准 / 无菌）：' + vals.join('；') + '。</div>');
      }
      readout.innerHTML = parts.join("");
    }

    sel.addEventListener("change", draw);
    slider.addEventListener("input", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

---

## 12.6 模型检验

### 12.6.1 哪些工具可以直接搬过来

第 4 讲（Cox 模型检验）与第 7 讲（参数模型检验）的大部分诊断工具，可以**直接**用在竞争风险的病因特异性模型上——因为那些模型本身就是对一份"普通"生存数据（其他病因已删失）拟合的 Cox 或 Weibull。

具体可用的：

| 检验目标 | 工具 | 用在哪 |
|---|---|---|
| 协变量的函数形式 | 鞅残差图 | 病因特异性模型、Fine–Gray |
| 比例风险 | 缩放 Schoenfeld 残差图、`cox.zph` | 同上 |
| 时变效应 | 加入 $x\log t$ 或 $x\cdot g(t)$ | 同上 |
| 参数模型的拟合优度 | 观测 vs 模型预测的生存/CIF 比较（第 7 讲 7.3 节） | 参数化的 $F_j$ |

**对 Fine–Gray 也适用**——这是 `survival::finegray()` 路线相对于 `cmprsk::crr()` 的一大优势：前者产出的是一份标准的计数过程数据，`coxph` 的全部诊断工具都能用。

### 12.6.2 例 12.7（续）：亚分布风险的 PH 检验

Collett 对小鼠数据的三个 Fine–Gray 模型逐一检验。**"其他原因"这一病因**的检验结果最有戏剧性。

**第一步：缩放 Schoenfeld 残差图（图 12.4）**。横轴是生存时间（对数刻度），纵轴是标准化后的残差，加一条平滑曲线。如果 PH 成立，平滑曲线应该**水平**。图 12.4 里这条线明显向上倾斜——早期残差在 $-1.8$ 附近、晚期到 $+2.3$，**强烈提示环境效应随时间变化**。

**第二步：加入时变项 $x\log t$**。模型变成

$$
\lambda_{ij}(t)=\exp\{\beta_j x_i+\beta_{j1}x_i\log t\}\,\lambda_{0j}(t). \tag{12.13 后}
$$

对三个病因分别做似然比检验：

<div class="table-wrap">

| 死因 | $-2\log\hat L$ 的变化 | 自由度 | $P$ |
|:---|---:|---:|---:|
| 胸腺淋巴瘤 | — | 1 | 0.16 |
| 网状细胞肉瘤 | — | 1 | 0.016 |
| 其他原因 | — | 1 | < 0.001 |

</div>

（原书只报了 $P$ 值，没有印出具体的似然比统计量。上表如实照录。）

**结论**：胸腺淋巴瘤的亚分布 PH 假定**可以接受**；网状细胞肉瘤**有问题**；其他原因**严重违反**。

**第三步：把时变 HR 画出来（图 12.5）**。对"其他原因"，时变亚分布 HR 是

$$
\exp\{\beta_3+\beta_{31}\log t\},
$$

随 $\log t$ 变化。Collett 的描述是：

> 生存时间小于 240 天时，风险比显著小于 1.0；生存时间大于 650 天时，显著大于 1.0。

也就是说：**无菌环境在早期保护、在晚期有害**。图 12.5 的形状是一条从左下到右上的曲线，两条虚线是 95% 置信带，在 $\log t\approx5.5$ 附近跨过 1。

**这解释了表 12.9 的 1.01**：整个随访期平均下来，早期保护与晚期有害**正好抵消**。一个"没有效应"的估计，掩盖了两个方向相反的强效应。

### 12.6.3 本讲的复现：时变 Fine–Gray

Collett 没有给出 $\beta_3,\beta_{31}$ 的具体数值。本讲用 R 重新拟合了 (12.13 后) 的时变模型，得到：

<div class="table-wrap">

| 死因 | $\hat\beta_{j0}$ | $\hat\beta_{j1}$ | HR = 1 的时点 | LR 检验 $P$ |
|:---|---:|---:|---:|---:|
| 胸腺淋巴瘤 | −5.397 | 1.045 | 175 天 | 0.16 |
| 网状细胞肉瘤 | −35.217 | 5.290 | 778 天 | 0.016 |
| 其他原因 | −17.487 | 2.779 | **540 天** | **< 0.001** |

</div>

三个 $P$ 值与书中完全一致（0.16 / 0.016 / <0.001），这验证了模型的设定。

**"其他原因"的时变 HR**（**稳健（sandwich）方差**，理由见下）：

<div class="table-wrap">

| $t$（天） | 100 | 150 | 200 | 232 | 240 | 300 | 410 | 540 | 642 | 650 | 700 | 800 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| HR | 0.009 | 0.028 | 0.063 | 0.095 | 0.105 | 0.195 | 0.464 | 1.00 | 1.61 | 1.67 | 2.05 | 2.98 |
| 95% CI 下限 | 0.000 | 0.001 | 0.004 | 0.009 | 0.011 | 0.033 | 0.150 | 0.533 | 0.999 | 1.034 | 1.232 | 1.515 |
| 95% CI 上限 | 0.621 | 0.779 | 0.917 | 0.999 | 1.019 | 1.166 | 1.437 | 1.871 | 2.608 | 2.699 | 3.420 | 5.842 |

</div>

**与书中的定性结论对照**：

| 结论 | 书中 | 本讲复现 |
|---|---|---|
| HR 显著 < 1 的时点 | $t<240$ 天 | $t<232$ 天 |
| HR 显著 > 1 的时点 | $t>650$ 天 | $t>642$ 天 |
| HR = 1 的时点 | 未报 | 540 天 |

**两个可对照的边界都对上了**（232 vs 240、642 vs 650，差都在 1.5% 以内；540 天书中未报，无法对照）。这不是巧合——它反过来提示：**Collett 用的很可能也是稳健方差**。

**为什么必须是稳健方差**。Fine–Gray 的偏似然 (12.12) 用了 IPCW 权重，这些权重本身是**估计出来的**（来自反向 KM），所以普通 Cox 的模型型方差（observed information）会**低估**不确定性。必须用**三明治（sandwich）方差**——即 `coxph(..., robust=TRUE)` 或 `cmprsk::crr` 的默认行为。

本讲做了一个对照：用模型型方差（`robust=FALSE`）时，边界变成 $t<410$ 与 $t>660$；用稳健方差时变成 $t<232$ 与 $t>642$。后者与书中吻合。**这也解释了一个常见的坑**：用 `coxph` 拟合 Fine–Gray 数据却忘了 `robust=TRUE`，方差估计就是错的——本例中它在早期**偏窄**（$t=240$ 处 se 0.74 vs 1.16）、晚期反而略宽（$t=650$ 处 0.28 vs 0.24），**没有一致的方向**，因此不能靠“保守一点”蒙混过去。

> **诚实声明**：书中没有印出 $\hat\beta$ 与 $\mathrm{se}$，所以无法逐位核对。本讲能对上的是三个时点边界，且对上的前提是选对方差类型。这属于"结论与关键数值一致、细节无法逐项验证"。

### 12.6.4 检验亚分布 PH 的两条可视化路径

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 12.3　亚分布 PH 的两种诊断：残差图与时变 HR</p>
    <p class="viz-sub">上：缩放 Schoenfeld 残差对生存时间（图 12.4 的复刻），橙线是平滑趋势。下：加入 $x\log t$ 后的时变亚分布 HR 与 95% 置信带（图 12.5 的复刻，稳健方差）。切换死因，看哪一条"该平不平"、哪一条置信带跨过 1。纵轴为对数刻度，早期置信带下界低于图底，已截断。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="diag-cause">死因</label>
        <select id="diag-cause">
          <option value="1" selected>胸腺淋巴瘤（P = 0.16）</option>
          <option value="2">网状细胞肉瘤（P = 0.016）</option>
          <option value="3">其他原因（P &lt; 0.001）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="diag-var">方差</label>
        <select id="diag-var">
          <option value="robust" selected>稳健（sandwich）</option>
          <option value="model">模型型（observed information）</option>
        </select>
      </div>
    </div>
    <div id="diag-chart"></div>
    <div class="viz-readout" id="diag-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("diag-chart");
    if (!host) return;
    var D = window.SurvData && window.SurvData.ch12;
    if (!D) return;
    var selC = document.getElementById("diag-cause");
    var selV = document.getElementById("diag-var");
    var readout = document.getElementById("diag-readout");

    var NAME = ["胸腺淋巴瘤", "网状细胞肉瘤", "其他原因"];
    var PVAL = ["0.16", "0.016", "< 0.001"];

    /* 局部线性平滑（lowess 的简化版）：对每个点用最近的 k 个点做三次权加权线性拟合 */
    function smooth(x, y, frac) {
      var n = x.length, out = new Array(n);
      var k = Math.max(4, Math.round(n * frac));
      for (var i = 0; i < n; i++) {
        var d = [];
        for (var j = 0; j < n; j++) d.push([Math.abs(x[j] - x[i]), j]);
        d.sort(function (a, b) { return a[0] - b[0]; });
        var h = Math.max(1e-9, d[k - 1][0]);
        var sw = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
        for (var q = 0; q < k; q++) {
          var jj = d[q][1];
          var u = Math.min(1, Math.abs(x[jj] - x[i]) / h);
          var w = Math.pow(1 - u * u * u, 3);
          sw += w; sx += w * x[jj]; sy += w * y[jj];
          sxx += w * x[jj] * x[jj]; sxy += w * x[jj] * y[jj];
        }
        var den = sw * sxx - sx * sx;
        if (Math.abs(den) < 1e-12) { out[i] = sy / sw; continue; }
        var b = (sw * sxy - sx * sy) / den;
        var a = (sy - b * sx) / sw;
        out[i] = a + b * x[i];
      }
      return out;
    }

    function draw() {
      host.innerHTML = "";
      var j = +selC.value;
      var useRobust = selV.value === "robust";

      var wrap = document.createElement("div");
      wrap.style.display = "grid";
      wrap.style.gridTemplateColumns = "1fr";
      wrap.style.gap = "8px";
      host.appendChild(wrap);

      /* ---------- 上：Schoenfeld ---------- */
      var left = document.createElement("div");
      wrap.appendChild(left);
      var sch = D.schoen[j - 1];
      var lx = sch.t.map(Math.log);
      var c1 = new Surv.Chart(left, {
        height: 230, xLabel: "log(生存时间)", yLabel: "缩放 Schoenfeld 残差",
        yDomain: [-3.2, 3.2], xDomain: [Math.log(35), Math.log(1030)], xTicks: 5,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      c1.setScales([Math.log(35), Math.log(1030)], [-3.2, 3.2]).axes();
      c1.hline(0, { color: "var(--line-strong)", dash: "3 3" });
      c1.dots(lx.map(function (v, i) { return [v, sch.z[i]]; }),
              { color: "var(--series-1)", r: 2.6, ring: false });
      var fit = smooth(lx, sch.z, 0.6);
      var ord = lx.map(function (v, i) { return [v, fit[i]]; })
                  .sort(function (a, b) { return a[0] - b[0]; });
      c1.line(ord, { color: "var(--series-2)", width: 2.6 });

      /* ---------- 下：时变 HR（对数纵轴） ---------- */
      var right = document.createElement("div");
      wrap.appendChild(right);
      var tv = (useRobust ? D.tvRobust : D.tv)[j - 1];
      var yLo = Math.log(2e-4), yHi = Math.log(12);
      var c2 = new Surv.Chart(right, {
        height: 240, xLabel: "log(生存时间)", yLabel: "亚分布风险比（对数刻度）",
        yDomain: [yLo, yHi], xDomain: [Math.log(35), Math.log(1030)], xTicks: 5,
        yTickValues: [Math.log(1e-3), Math.log(1e-2), Math.log(1e-1), Math.log(1), Math.log(10)],
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) {
          var e = Math.exp(v);
          if (e < 0.01) return e.toFixed(3);
          return e < 1 ? e.toFixed(2) : e.toFixed(0);
        }
      });
      c2.setScales([Math.log(35), Math.log(1030)], [yLo, yHi]).axes();
      c2.hline(0, { color: "var(--line-strong)", dash: "3 3", label: "HR = 1" });
      c2.label(Math.log(38), yHi - 0.35, NAME[j - 1], { color: "var(--ink-2)" });

      var mid = [], up = [], lo = [];
      for (var s0 = Math.log(35); s0 <= Math.log(1030); s0 += 0.005) {
        var lhr = tv.b0 + tv.b1 * s0;
        var se = Math.sqrt(tv.V11 + s0 * s0 * tv.V22 + 2 * s0 * tv.V12);
        mid.push([s0, Math.max(yLo, Math.min(yHi, lhr))]);
        up.push([s0, Math.max(yLo, Math.min(yHi, lhr + 1.96 * se))]);
        lo.push([s0, Math.max(yLo, Math.min(yHi, lhr - 1.96 * se))]);
      }
      c2.band(up, lo, { color: "var(--series-1)", opacity: 0.16 });
      c2.line(up, { color: "var(--series-1)", width: 1.2, dash: "4 3" });
      c2.line(lo, { color: "var(--series-1)", width: 1.2, dash: "4 3" });
      c2.line(mid, { color: "var(--series-2)", width: 2.6 });

      var cross = Math.exp(-tv.b0 / tv.b1);
      if (cross > 35 && cross < 1030) {
        c2.vline(Math.log(cross), { color: "var(--ink-3)", dash: "3 3" });
        c2.label(Math.log(cross), yHi - 0.35, cross.toFixed(0) + " 天", { dx: 5, color: "var(--ink-2)" });
      }

      /* ---------- 图例 ---------- */
      var lg = document.createElement("div");
      lg.className = "viz-legend";
      lg.style.marginTop = "10px";
      lg.innerHTML =
        '<span class="item"><span class="swatch dot" style="background:var(--series-1)"></span>缩放残差</span>' +
        '<span class="item"><span class="swatch" style="background:var(--series-2)"></span>平滑趋势 / 时变 HR</span>' +
        '<span class="item"><span class="swatch dash" style="color:var(--series-1)"></span>95% 置信带</span>';
      host.appendChild(lg);

      /* ---------- 读数 ---------- */
      var parts = [];
      parts.push('<div>' + NAME[j - 1] + '：亚分布 PH 的似然比检验 P ' +
        (PVAL[j - 1].indexOf('<') === 0 ? '' : '= ') + PVAL[j - 1] + '。' +
        (j === 1 ? '残差趋势接近水平，PH 假定可接受。' :
         j === 2 ? '残差有明显趋势，PH 假定有问题。' :
                   '残差强烈倾斜，PH 假定严重违反。') + '</div>');
      parts.push('<div>时变 HR 在 <b>' + cross.toFixed(0) + '</b> 天等于 1；' +
        (cross > 400 ? '早期保护、后期有害。' : '早期有害、后期保护。') +
        ' 方差：' + (useRobust ? '稳健' : '模型型') + '。</div>');
      if (j === 3) {
        parts.push('<div>换成“模型型”方差，置信带会在早期明显变窄——t = 240 处从“不显著”变成“显著”。</div>');
      }
      readout.innerHTML = parts.join("");
    }

    selC.addEventListener("change", draw);
    selV.addEventListener("change", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

> **看图要点**：上图的平滑线如果从左到右有明显斜率，就是 PH 违反的信号；下图是它的"翻译"——把斜率转成随 $t$ 变化的 HR。两张图讲的是同一件事，只是上图是**诊断**、下图是**效应展示**。

### 12.6.5 一个附带的观察：四个异常短的死亡时间

Collett 提到：标准环境组有**四个异常短**的"其他原因"死亡时间。查数据：40、42、51、62 天——确实远低于该组其他"其他原因"死亡的中位数。

他的判断是："这些观测对结果**影响很小**。"这句话值得注意：它不是说"可以删掉"，而是说"已经检查过，删不删都一样"。**影响分析（influence analysis）**是模型检验的标准步骤，第 4 讲讲过删除残差与 DFBETA；在竞争风险里，对每个病因分别做即可。

---

## 12.7 延伸阅读（原书 12.7 节）

Collett 列的文献可以分成五组：

**教科书与综述**

- David & Moeschberger (1978)：最早的竞争风险专著，含 17 世纪以来的历史综述；
- Moeschberger & Klein (1995)：较新的综述；
- Pintilie (2006)、Crowder (2012)、Beyersmann, Allignol & Schumacher (2012)：三本带 R 代码的书；
- Crowder (2001)：更数学化的处理；
- Kalbfleisch & Prentice (2002)、Lawless (2002)、Kleinbaum & Klein (2012)：生存分析通用教材中的竞争风险章节。

**教程论文**

- Putter, Fiocco & Geskus (2007)：**最推荐的入门**，把"病因特异性"与"亚分布"两条路线的差别讲得最清楚；
- Pintilie (2007a)：另一篇实用教程。

**术语之争**

- Wolbers & Koller (2007)、Latouche, Beyersmann & Fine (2007) 对 Pintilie (2007a) 的术语提出批评，Pintilie (2007b) 回应。Collett 的原话是"这一领域的术语出了名地不一致"（nomenclature is notoriously inconsistent）。

**方差与检验**

- Aalen (1978a)、Marubini & Valsecchi (1995)、Lin (1997)：$\hat F_j(t)$ 的方差；
- Gray (1988)、Pepe & Mori (1993)：累积发病率的组间比较。

**模型**

- Kalbfleisch & Prentice (2002)、Maller & Zhao (2002)：病因特异性风险的参数模型；
- Hinchliffe & Lambert (2013)：竞争风险的灵活参数模型；
- Fine & Gray (1999)：**原始论文**；
- Sun et al. (2006)：加性模型扩展；
- Jeong & Fine (2007)：参数化扩展。

**给统计师的阅读建议**：

1. 先读 Putter et al. (2007)。它用同一个数据集把 CSH 与 SDH 两条路线并排跑一遍，是理解本章二分法的最快路径。
2. 再读 Fine & Gray (1999) 原文。注意它的**风险集定义**与 IPCW 权重的推导——这是最容易被二手文献简化掉的部分。
3. 术语部分值得花十分钟：不同软件（`cmprsk`、`survival`、`mstate`、`cmprsk2`）对同一个量的叫法不同，读文档时要对号入座。
4. 如果要做预测建模，Wolbers et al. (2009) 与 Tai et al. (2001) 值得一读——它们比较了四种竞争风险预测方法。

> **本讲的软件选择说明**：本讲用 `survival::finegray()` 而不是 `cmprsk::crr()`，原因有三：(1) 本机没有装 `cmprsk`；(2) `finegray` 产出的计数过程数据可以直接喂给 `coxph`，从而复用 `cox.zph`、`residuals` 等全部诊断工具；(3) 两者的点估计在数值上一致（Fine–Gray 偏似然相同）。差异主要在方差估计的默认选项上，需要看文档确认。
---

## 练习

> 标注"书中"的题目答案可在原书对应例题中找到；标注"补充"的是教学扩展，答案需要自己推导或计算。

<div class="exercise">
<div class="ex-num">练习 12.1　书中，12.2 节</div>
<div>
例 12.2 中，对排斥做 KM 得到 370 天的"生存率"为 0，对血栓得到 0.357。为什么这两个数字不能直接解读为"370 天内因排斥失败的概率是 1.000、因血栓是 0.643"？
</div>
<details><summary>展开答案</summary>
<div>
因为 KM 把**另一种病因的死亡当成了删失**，而删失假定"删失者此后仍以相同风险暴露于所关注的事件"。在 8 例数据里，4 人死于排斥、4 人死于血栓；对排斥做 KM 时，那 4 个死于血栓的人被当作"删失"，于是算法认为"如果没有血栓，这 4 个人最终也会死于排斥"——所以 $\hat S_1(370)=0$。

**但这是反事实**。现实中这 4 个人已经死于血栓，不可能再死于排斥。所以他们占的 4/8 = 0.5 应当**留在血栓那一栏**，而不是被"转移"给排斥。

正确的量是累积发病率：$F_1(370)=F_2(370)=0.5$，两者之和为 1——与"8 人全部失败"一致。

**一句话**：KM 的补集是"**如果没有别的死因**"；累积发病率是"**在有别的死因的现实里**"。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.2　书中，12.3 节</div>
<div>
从 (12.2) 出发，证明 $F_j(t)=\int_0^t h_j(u)S(u)\,\mathrm{d}u$，并说明为什么这个式子意味着"改变 $h_k$（$k\ne j$）会改变 $F_j$"。
</div>
<details><summary>展开答案</summary>
<div>
**推导**：由定义 $F_j(t)=\P(T<t,C=j)=\int_0^t f_j(u)\,\mathrm{d}u$。由 (12.2)，$f_j(u)=h_j(u)S(u)$。代入即得

$$F_j(t)=\int_0^t h_j(u)S(u)\,\mathrm{d}u.$$

**为什么 $k\ne j$ 也会影响**：由 (12.3)，$S(u)=\exp\{-\sum_{k=1}^m H_k(u)\}$。所以

$$F_j(t)=\int_0^t h_j(u)\exp\Big\{-\sum_{k=1}^m H_k(u)\Big\}\,\mathrm{d}u .$$

被积函数里出现了**所有** $H_k$。若 $h_k$ 增大（$k\ne j$），$H_k$ 增大，$S(u)$ 减小，被积函数整体变小，$F_j(t)$ 也随之变小。

**临床含义**：如果一种新药降低了心血管死亡（$h_k$），那么即使它对癌症死亡（$h_j$）毫无作用，癌症的累积发病率也会**上升**——因为更多人活到了会得癌症的年龄。这就是竞争风险的"此消彼长"。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.3　书中，例 12.3</div>
<div>
用表 12.4 的九行数据，验证 $t=143$ 与 $t=294$ 两行的 $\hat F_1$、$\hat F_2$ 与 $\hat S(t_{i-1})$。要求写出每一步的乘法。
</div>
<details><summary>展开答案</summary>
<div>
**$t=143$（第 6 行）**：$n=4$，$\delta_{i1}=0$、$\delta_{i2}=1$。

先确认 $\hat S(t_{i-1})=\hat S(80)=0.500$ 是怎么来的。8 个事件、无删失，风险集依次 8,7,6,5,4,3,2,1，每个事件乘 $(n-1)/n$：

$$\hat S(18)=\tfrac78=0.875,\quad
\hat S(27)=\tfrac67\times0.875=0.750,\quad
\hat S(63)=\tfrac56\times0.750=0.625,$$
$$\hat S(80)=\tfrac45\times0.625=0.500,\quad
\hat S(143)=\tfrac34\times0.500=0.375 .$$

表 12.4 的 $\hat S(t_{i-1})$ 列：80 行 0.625（= $\hat S(63)$）、143 行 0.500（= $\hat S(80)$）、255 行 0.375、294 行 0.250、370 行 0.125——每一步都等于**上一个**事件时刻更新后的值。这就是 $\hat S(t_{i-1})$ 的定义。

**回到计算**：

- $t=143$：$\hat F_2$ 增量 $=0.500\times1/4=0.125$，$\hat F_2=0.250+0.125=0.375$ ✓
- $t=294$：$\hat F_1$ 增量 $=0.250\times1/2=0.125$，$\hat F_1=0.250+0.125=0.375$ ✓

**教训**：手算 Aalen–Johansen 时，$\hat S(t_{i-1})$ 是"**上一个事件时刻更新之后**"的值，不是"本时刻更新之后"。差一个事件时刻就会全盘错位。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.4　补充</div>
<div>
某研究有两种竞争事件，$n=3$：$(t,c)=(10,1),(20,2),(30,1)$，无删失。手算 $\hat F_1(30)$、$\hat F_2(30)$ 与 $\hat S(30)$，并验证 $\hat F_1+\hat F_2=1$。
</div>
<details><summary>展开答案</summary>
<div>
**逐步计算**：

| $t$ | $n_i$ | $\delta_{i1}$ | $\delta_{i2}$ | $\hat S(t_{i-1})$ | $\hat F_1$ | $\hat F_2$ |
|---:|---:|---:|---:|---:|---:|---:|
| 10 | 3 | 1 | 0 | 1.000 | 0.333 | 0.000 |
| 20 | 2 | 0 | 1 | 0.667 | 0.333 | 0.333 |
| 30 | 1 | 1 | 0 | 0.333 | 0.667 | 0.333 |

**核对**：

- $t=10$：$1\times1/3=0.333$；$\hat S(10)=2/3=0.667$。
- $t=20$：$0.667\times1/2=0.333$；$\hat S(20)=0.667\times1/2=0.333$。
- $t=30$：$0.333\times1/1=0.333$；$\hat F_1=0.333+0.333=0.667$。

$\hat F_1(30)+\hat F_2(30)=0.667+0.333=1.000$ ✓，$\hat S(30)=1-1=0$ ✓。

**注意**：$t=30$ 时 $n_i=1=\delta_i$，方差公式的分母 $n_i(n_i-\delta_i)=0$，所以该点的标准误**无定义**。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.5　书中，12.4 节</div>
<div>
证明病因特异性 Cox 模型的偏似然 (12.6) 可以按病因分解，并指出证明中哪一步用到了"条件在有人死于原因 $j$ 上"。
</div>
<details><summary>展开答案</summary>
<div>
**分解**：

$$L_p=\prod_{i=1}^n\prod_{j=1}^m\left\{\frac{\exp(\beta_j'x_i)}{\sum_{l\in R(t_i)}\exp(\beta_j'x_l)}\right\}^{\delta_{ij}}
=\prod_{j=1}^m\prod_{i=1}^n\left\{\frac{\exp(\beta_j'x_i)}{\sum_{l\in R(t_i)}\exp(\beta_j'x_l)}\right\}^{\delta_{ij}}.$$

最后一步只是**交换两个乘积的顺序**——有限乘积可交换，无需任何假定。

**关键的一步在前面**：单个因子 (12.6) 的分母**只含 $\beta_j$**。为什么？因为我们条件在"$t_i$ 时刻**有人**死于原因 $j$"上。给定这个条件，竞争事件在 $t_i$ 的发生方式不影响 $\beta_j$ 的似然。用公式写：

$$\P(\text{第 }i\text{ 人死于 }j\mid\text{有人死于 }j,\ \text{风险集})
=\frac{\exp(\beta_j'x_i)}{\sum_{l\in R(t_i)}\exp(\beta_j'x_l)}.$$

若条件改成"有人死亡"（不分原因），分母会变成 $\sum_j\sum_l\exp(\beta_j'x_l)$，就**不能**分解了。

**结论**：分解成立的前提是"按病因分别条件化"，而这正是竞争风险数据结构允许的——每个事件时刻只有一个病因发生，所以"有人死于 $j$"与"有人死于 $k$"是互斥的条件事件。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.6　书中，12.5 节</div>
<div>
用 12.5.5 节第一组数据 $(10,1),(20,2),(30,0),(40,1)$，手算 $t_{(2)}=40$ 处病人 2 的权重 $w_{2}$，并解释为什么它等于 0.5。
</div>
<details><summary>展开答案</summary>
<div>
**反向 KM**：把删失（$c=0$）当事件。

- $t=10,20$：无删失，$\hat S_c=1$；
- $t=30$：风险集 2（病人 3、4），删失 1，$\hat S_c(30)=1\times(2-1)/2=0.5$；
- $t=40$：无删失，$\hat S_c(40)=0.5$。

**权重**：病人 2 在 $t_l=20$ 死于竞争原因，考察的事件时刻 $t_{(2)}=40$：

$$w_2=\frac{\hat S_c(40)}{\hat S_c(\min\{40,20\})}=\frac{\hat S_c(40)}{\hat S_c(20)}=\frac{0.5}{1}=0.5 .$$

**解释**：分子是"活到 40 天仍在观察中"的概率，分母是"活到 20 天仍在观察中"的概率。比值 0.5 表示：**在 20 天时还在观察的人里，只有一半能一直观察到 40 天**（另一半在 30 天删失了）。所以病人 2 对 40 天那个事件时刻的"代表性"只有一半。

**补充**：病人 2 在 `finegray` 的输出里被拆成两行：`(0,30]` 权重 1、`(30,40]` 权重 0.5。为什么在 30 切开而不是 20？因为权重的**变化**发生在删失分布下跳的时刻（30），不是竞争死亡时刻（20）。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.7　书中，例 12.7</div>
<div>
小鼠数据中，"其他原因"的病因特异性 HR 为 0.31（$P<0.001$），亚分布 HR 为 1.01（$P=0.98$）。用 12.5.8 节的累积发病率曲线解释这个"矛盾"。
</div>
<details><summary>展开答案</summary>
<div>
**两个模型回答不同的问题**：

- 病因特异性 HR 0.31：在**任一时刻**，无菌环境的小鼠因"其他原因"死亡的**瞬时风险**只有标准环境的 31%；
- 亚分布 HR 1.01：到随访结束时，两组的**累积发病率**几乎相同。

**怎么会这样**？看曲线的时间结构：

1. **早期**（$t<400$ 天）：事件很少。标准环境的其他原因死亡略多，无菌环境几乎没有。此时病因特异性 HR 很低（0.31），反映的是"瞬时率"的差异。
2. **中期**（400–800 天）：两组事件都增多，曲线靠近。
3. **晚期**（$t>800$ 天）：无菌环境的累积发病率**反超**。

**关键**：无菌环境的小鼠活得更久（因为网状细胞肉瘤的风险低得多，HR 0.13），所以它们有更多时间死于"其他原因"。**瞬时率低，但暴露时间长**，两个效应抵消，累积比例打平。

**一句话**：0.31 说的是"**死得多快**"，1.01 说的是"**最后死了多少**"。前者是率，后者是比例。率低但活得久，比例可以一样。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.8　补充</div>
<div>
设只有两种竞争事件，$h_1(t)=\lambda_1$、$h_2(t)=\lambda_2$ 都是常数。求 $F_1(t)$、$F_2(t)$ 与 $\pi_1$，并验证 $F_1(\infty)=\pi_1$。
</div>
<details><summary>展开答案</summary>
<div>
**总风险**：$h=\lambda_1+\lambda_2$，$S(t)=e^{-(\lambda_1+\lambda_2)t}$。

**累积发病率**：

$$F_1(t)=\int_0^t\lambda_1e^{-(\lambda_1+\lambda_2)u}\,\mathrm{d}u
=\frac{\lambda_1}{\lambda_1+\lambda_2}\Big[1-e^{-(\lambda_1+\lambda_2)t}\Big].$$

同理

$$F_2(t)=\frac{\lambda_2}{\lambda_1+\lambda_2}\Big[1-e^{-(\lambda_1+\lambda_2)t}\Big].$$

**极限**：$t\to\infty$ 时 $e^{-\cdots}\to0$，

$$F_1(\infty)=\frac{\lambda_1}{\lambda_1+\lambda_2}=\pi_1,\qquad F_2(\infty)=\frac{\lambda_2}{\lambda_1+\lambda_2}=\pi_2 .$$

**验证**：$\pi_1+\pi_2=1$ ✓，且 $F_1(t)+F_2(t)=1-e^{-(\lambda_1+\lambda_2)t}=1-S(t)$ ✓。

**注意**：$\pi_1$ 只依赖两个率的**比值**，不依赖它们的绝对大小。所以"累积发病率"是一个**相对**量——两个率同时翻倍，$\pi_1$ 不变，但 $F_1(t)$ 到达 $\pi_1$ 的速度加快。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.9　补充</div>
<div>
为什么 Fine–Gray 的方差必须用稳健（sandwich）估计？如果误用模型型方差，会有什么后果？用 12.6.3 节的数值说明。
</div>
<details><summary>展开答案</summary>
<div>
**原因**：Fine–Gray 的偏似然 (12.12) 里的权重 $w_{hl}$ 依赖 $\hat S_c$，而 $\hat S_c$ 是**从数据估计出来的**。普通 Cox 的模型型方差假定"权重是已知常数"，因此**漏掉了估计权重带来的额外变异**。三明治方差把这一层不确定性也算进去。

**数值后果**（"其他原因"，$t=240$）：

- 模型型 se = 0.738，95% CI 上限 $=1.019$（跨 1，不显著）；
- 稳健 se = 1.160，95% CI 上限 $=0.917$（不跨 1，**显著**）。

**方向不一致**：在 $t=650$ 处反过来——模型型 se = 0.281、稳健 se = 0.245，稳健区间**更窄**。所以不能说"模型型方差总是偏窄"或"总是保守"。它会**同时**扭曲早期与晚期的推断，且方向相反。

**实践**：用 `coxph` 拟合 `finegray` 数据时**必须**加 `robust=TRUE`；用 `cmprsk::crr` 时默认就是稳健方差，不用管。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.10　补充</div>
<div>
一个研究者说："我的数据里竞争风险很弱，所以病因特异性 HR 和亚分布 HR 差不多，用哪个都行。"这个说法在什么条件下成立？举一个它**不成立**的反例。
</div>
<details><summary>展开答案</summary>
<div>
**成立的条件**：当所关注的病因的"最终概率" $\pi_j$ 接近 1 时，$S(u)\approx\exp\{-H_j(u)\}$，于是

$$F_j(t)=\int_0^t h_j(u)S(u)\,\mathrm{d}u\approx\int_0^t h_j(u)e^{-H_j(u)}\,\mathrm{d}u=1-e^{-H_j(t)},$$

此时 $F_j$ 与 $h_j$ 一一对应，两个模型的 HR 近似相等。Collett 的肝移植数据（表 12.5 vs 12.6）就是这种情形——四个病因的 HR 几乎逐位相同。

**不成立的反例**：小鼠数据的"其他原因"。该病因的 $\pi_3$ 只有 0.394（标准）与 0.463（无菌），远小于 1；竞争事件（网状细胞肉瘤）很强，而且**治疗恰好大幅改变了竞争事件的风险**（HR 0.13）。结果是病因特异性 HR 0.31 与亚分布 HR 1.01 完全相反。

**判断标准**：不要看"竞争事件多不多"，要看"**协变量是否同时影响竞争事件**"。如果治疗只影响关注的事件、不影响竞争事件，两个 HR 仍然接近；如果治疗强烈影响竞争事件（如本例），两个 HR 就会分道扬镳——**即使竞争事件本身的绝对数量不多**。
</div>
</details>
</div>

---

## 英汉术语对照

| 英文 | 中文 | 说明 |
|---|---|---|
| competing risks | 竞争风险 | 一个终点的发生排除其他终点 |
| competing event | 竞争事件 | 阻碍关注事件发生的事件 |
| cause-specific hazard | 病因特异性风险 | (12.1)，分母是"仍存活者" |
| cause-specific survival data | 病因特异性生存数据 | 其他病因当删失 |
| cause-specific density | 病因特异性密度 | $f_j(t)=h_j(t)S(t)$ |
| overall hazard | 总风险 | $h(t)=\sum_j h_j(t)$ |
| cumulative incidence function (CIF) | 累积发病率函数 | $F_j(t)=\P(T<t,C=j)$ |
| subdistribution function | 亚分布函数 | CIF 的别名，强调 $F_j(\infty)<1$ |
| subdistribution hazard / subhazard | 亚分布风险 / 亚风险 | (12.10)，分母含已死于竞争原因者 |
| Aalen–Johansen estimator | Aalen–Johansen 估计 | (12.5) |
| latent random variable | 潜随机变量 | $T_j$，不可观测 |
| non-identifiability | 不可识别性 | 联合分布无法由数据确定 |
| independent censoring | 独立删失 | 竞争风险下无法检验 |
| Fine–Gray model | Fine–Gray 模型 | (12.11)–(12.12) |
| inverse probability of censoring weighting (IPCW) | 逆概率删失加权 | 权重 $w_{hl}$ |
| reverse Kaplan–Meier | 反向 KM | 把事件当删失、删失当事件 |
| subhazard ratio (sHR) | 亚分布风险比 | Fine–Gray 的系数 |
| baseline cumulative subdistribution hazard | 基线累积亚分布风险 | $\Lambda_{0j}(t)$ |
| Gray's test | Gray 检验 | 比较 CIF 的组间差异 |
| Pepe–Mori test | Pepe–Mori 检验 | 另一种 CIF 比较方法 |
| proportional subhazards | 比例亚分布风险 | Fine–Gray 的 PH 假定 |
| sandwich variance | 三明治方差 | 稳健方差，Fine–Gray 必需 |
| event of interest | 关注事件 | 与竞争事件相对 |
| ultimate probability | 最终概率 | $\pi_j=F_j(\infty)$ |
| cause-specific mortality fraction | 病因特异性死亡比例 | $\P(C=j\mid T<t)$ |
| counting process format | 计数过程格式 | Fine–Gray 的数据结构 |
| cumulative subdistribution hazard | 累积亚分布风险 | $\Lambda_j(t)=-\log\{1-F_j(t)\}$ |

---

## 易错点

1. **把 KM 的补集当累积发病率**。这是本章的头号错误。KM 估计的是"其他病因被移除"的反事实生存函数，系统性高估 CIF。例 12.2 中 1.000 / 0.643 与真相 0.5 / 0.5 的对比就是最好的反例。

2. **把各病因的 KM 补集相加**。相加会超过 1（例 12.2 得 1.643）。正确的量是 $\sum_j\hat F_j(t)=1-\hat S(t)\le1$。

3. **以为"竞争风险独立"可以检验**。它**不可识别**，任何软件都不会给出这个检验。独立性是一个**假定**，不是数据的结果。

4. **把亚分布风险解释成"移除竞争事件后的风险"**。那是病因特异性风险。亚分布风险的定义**不涉及反事实**，它只是把已死于竞争原因的人留在分母里。代价是它**没有直接的生物学解释**。

5. **把亚分布 HR 与病因特异性 HR 混为一谈**。两者可以方向相反（例 12.7）。报告时必须说清是哪一个。

6. **用 `coxph` 拟合 Fine–Gray 数据却忘了 `robust=TRUE`**。方差会错，而且方向不一致（早期偏窄、晚期可能偏宽）。本例中它直接把 $t=240$ 处从"显著"变成"不显著"。

7. **以为"竞争风险弱"就可以随便选模型**。真正的判断标准是"**协变量是否同时影响竞争事件**"，不是竞争事件的绝对数量。见练习 12.10。

8. **手算 Aalen–Johansen 时用错 $\hat S(t_{i-1})$**。要用"**上一个**事件时刻更新之后"的值，不是本时刻更新之后。差一个时刻会全盘错位（练习 12.3）。

9. **在最后一个事件时刻算方差**。$n_i=\delta_i$ 时分母为零，方差无定义。例 12.2 的 370 天就是这种情形。

10. **把 $\hat F_j(t)$ 的置信区间用 $\pm1.96\,\mathrm{se}$ 直接算**。CIF 被限制在 $[0,1]$，边界处对称区间会越界。应使用 log-log 变换（与 KM 的置信区间同理，第 2 讲 2.2.3 节）。

11. **参数化 $F_j$ 而不是 $h_j$**。Collett 明确说"累积发病率的参数模型在实践中很少使用"——因为即使指数条件分布，$h_j$ 也会变成复杂的非指数形式。正确路线是参数化 $h_j$，再数值积分得 $F_j$；或用 Fine–Gray。

12. **把 Fine–Gray 的基线 $F_{0j}$ 当"总体 CIF"**。它是**协变量全为 0 时**的 CIF，不是样本平均。要得到边际 CIF，需要按协变量分布做标准化（类似第 11 讲 RAFR 的思路）。

13. **忽略"死于其他原因"的删失处理**。肝移植数据里，211 例在移植物功能正常时死亡，他们的失败时间按**死亡时刻删失**——这是**竞争风险**，不是普通删失。若把他们当普通删失，会低估失败风险。

14. **把 Gray 检验当 log-rank 用**。Gray 检验比较的是**亚分布风险**（即 CIF），log-rank 比较的是**病因特异性风险**。两者可以给出不同结论。

15. **忘记 Fine–Gray 也需要 PH 假定**。亚分布风险之间要成比例。例 12.7 的"其他原因"就严重违反了（12.6 节），此时单一 sHR 是误导性的汇总。

16. **用 Aalen–Johansen 曲线外推到最长随访之后**。$t$ 超过最后一个观测时间后 $\hat F_j$ 不再变化，但那不是"真实值"，只是"没有数据"。

17. **把 $\hat F_j(\infty)$ 当"最终会有多少人死于 $j$"**。它估计的是"在**当前随访长度和删失模式**下观察到的比例"。若删失很重，$\hat F_j(\infty)$ 会低估真实的 $\pi_j$。

18. **在竞争风险下用普通 log-rank 比较总生存**。这回答的是"总体生存是否不同"，不是"某病因的发病率是否不同"。两个问题需要不同的检验。

---

## 复习验收清单

- [ ] 我能用自己的话定义竞争风险，并给出三个临床场景；
- [ ] 我能复述例 12.2 的 KM 结果（1.000 / 0.643）并说明为什么它荒谬；
- [ ] 我能解释 KM 在竞争风险下估计的是"其他病因被移除"的反事实生存函数；
- [ ] 我能写出 (12.1)、(12.2)、(12.3)，并说明 $h=\sum h_j$、$S=\exp(-\sum H_j)$；
- [ ] 我能说明潜变量表述的不可识别性，以及"独立性无法检验"；
- [ ] 我能写出 $F_j(t)=\int_0^t h_j(u)S(u)\,\mathrm{d}u$ 并推导它；
- [ ] 我能用 (12.5) 手算表 12.4 的九行，并验证 370 天时 $F_1=F_2=0.5$；
- [ ] 我能写出 CIF 的方差公式，并说明它在最后一个事件时刻失效；
- [ ] 我能证明病因特异性偏似然 (12.6) 与全似然 (12.9) 都按病因分解；
- [ ] 我能解释为什么不能从 $h_j$ 推 $F_j$；
- [ ] 我能说明参数化 $F_j$ 为什么罕用；
- [ ] 我能写出亚分布风险 (12.10) 与 Fine–Gray 模型 (12.11)–(12.12)；
- [ ] 我能手算 4 例玩具数据的 IPCW 权重，并解释权重何时等于 1；
- [ ] 我能复述例 12.7 的 0.31 vs 1.01，并用 CIF 曲线解释；
- [ ] 我能说出 Fine–Gray 必须用稳健方差，并解释原因；
- [ ] 我能读懂 Schoenfeld 残差图与时变 HR 图，说明它们如何对应；
- [ ] 我能根据研究问题选择病因特异性模型或 Fine–Gray，并说明各自的适用边界；
- [ ] 我能识别本章至少 12 个易错点。

---

> **下一讲**：第 13 章把"一次事件"扩展成"多次事件"。竞争风险处理的是"**哪一种**终点先发生"，多重事件处理的是"**同一个**终点反复发生"——两者的数学工具（计数过程、强度函数）相通，但风险集的定义完全不同。本章的 Aalen–Johansen 与 IPCW 思想会在第 13 章的多状态模型里再次出现。

<p class="muted">本讲依据 Collett《Modelling Survival Data in Medical Research》(4th ed.) 第 12 章编写。表 12.3、12.4、12.8、12.9 与图 12.4、12.5 的数值已用 R 4.6.0 / survival 3.8.6 复算；表 12.1 的 20 例数据完整收录于 <code>data/liver.csv</code>。1761 例肝移植数据与表 12.5、12.6 无法复现，文中已逐处标注。复现细节见 <code>code/chapter-12.R</code> 与 README。</p>
