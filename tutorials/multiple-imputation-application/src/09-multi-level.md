# 第 9 章　多水平多重填补

## 学习目标

读完这一讲，你应该能够：

1. 说清多水平数据结构为什么使「缺失值的条件分布」变得复杂：同一簇内的观测通过随机效应相关，填补必须承认这一相关。
2. 写出随机截距实质模型 (9.1) 与随机截距–斜率模型 (9.2)，并解释各自什么时候合适。
3. 复述班级规模示例的结论：忽略学校间约 39% 的方差，性别系数变化超过一个标准误；单水平 MI 与多水平 MI 的差异体现在方差分量、标准误与点估计三处。
4. 写出联合随机截距填补模型 (9.4) 与 (9.5)，说明为什么 (9.4) 更灵活（完全观测协变量可以有第二水平随机系数）。
5. 解释什么时候 (9.5) 与实质模型相容、什么时候不相容，并写出因子分解 (9.9) 的 SMC-JM 思路。
6. 描述多水平 MCMC 抽样的六步：抽 $\beta^{(1)}$、抽 $\beta^{(2)}$、抽 $u_j^{(1)}$、构造 $u_j$、抽 $\Omega_2^{-1}$、抽 $\Omega_1^{-1}$，以及为什么 $u_j^{(1)}$ 的更新要用 (9.10) 的条件分布。
7. 说明二元/有序/分类变量在第二水平与第一水平各如何用潜正态表示，以及为什么此时不能直接用 Wishart 更新。
8. 描述收敛检查的三种手段（轨迹图、自相关图、$\hat R<1.1$），以及 `mitml` 提供的工具。
9. 描述三水平、交叉分类与随机第一水平协方差矩阵 (9.11)–(9.12) 的扩展思路。
10. 比较一步 FCS（广义线性混合模型）、两步 FCS（两阶段估计 + 矩方法）、SMC-FCS、SMC-SM 与非参数方法，并复述 Audigier 等（2018）的比较结论。
11. 说明个体参与者数据荟萃分析中的系统性缺失、第二水平协方差参数过多问题（$p(p+1)/2$）与两种稳定化策略（ridge、约束为零）。
12. 说明策略 1（填补 → 荟萃分析 → Rubin）与策略 2（填补 → 各研究内 Rubin → 荟萃分析）的区别，以及为什么策略 1 更符合 Rubin 规则的推导。
13. 用 R 复算单水平 MI 与多水平 MI 的方差分量与标准误差异。

## 先修检查

- 第 2 章的 Rubin 规则与 congeniality；第 3 章的联合模型与条件正态填补；第 4、5 章的潜正态方法。
- 第 6 章的 SMC、因子分解与拒绝抽样。
- 混合模型基础：随机截距、随机斜率、组内相关（ICC）、REML。若不熟，先记住四件事：
  1. 随机截距模型：$y_{ij}=\beta_0+u_j+\beta_1x_{ij}+e_{ij}$，$u_j\sim N(0,\sigma_u^2)$，$e_{ij}\sim N(0,\sigma_e^2)$。
  2. ICC $=\sigma_u^2/(\sigma_u^2+\sigma_e^2)$，衡量同一簇内观测的相关程度。
  3. 随机斜率模型：$y_{ij}=\beta_0+u_{0j}+(\beta_1+u_{1j})x_{ij}+e_{ij}$，$(u_{0j},u_{1j})$ 联合正态。
  4. 固定效应在各簇间相同；随机效应因簇而异，其方差由数据估计。

本讲反复用到的一个事实是：**填补模型必须比实质模型更丰富**。在多水平数据中，这意味着填补模型不仅要包含全部变量，还要包含正确的随机效应结构；否则填补值的方差–协方差性质与真实数据不匹配。

---

## 9.1 多水平填补模型

当个体观测不能视为独立、而是嵌套于组或簇中时，就产生了多水平（层次）结构。教育研究中，儿童嵌套于班级、班级嵌套于学校；医学研究中，患者嵌套于诊所、诊所嵌套于地区。忽略这种结构，会把「簇间变异」误当成「个体间变异」。

### 示例 9.1　班级规模数据

Blatchford 等（2002）研究班级规模对英格兰儿童第一学年学业成就的影响。儿童入学时与学年末各测一次读写与算术。调整关键混杂因素后，班级规模对成就有非线性效应：超过 25 人时成就下降。

本书使用的版本来自原始数据的派生：172 所学校、4873 名学生，学校规模从 1 到 88 人不等。这里把班级这一层搁置，只保留学生（第一水平）与学校（第二水平）。

关注的模型把学年末读写得分对入学时读写得分回归，并调整免费校餐资格与性别。两项测验的得分都做了正态化：按秩 $i$（共 $n$ 人参加）取 $i/(n+1)$ 的逆正态值。

令 $j$ 表示学校、$i$ 表示学生，第一个实质模型是

$$
\text{nlitpost}_{ij}=\beta_0+u_j+\beta_1\text{nlitpre}_{ij}+\beta_2\text{gend}_{ij}+\beta_3\text{fsmn}_{ij}+e_{ij},
\quad u_j\sim N(0,\sigma_u^2),\ e_{ij}\sim N(0,\sigma_e^2). \tag{9.1}
$$

这是**随机截距模型**：协变量效应在各校间相同，但每所学校有自己的截距 $\beta_0+u_j$。

第二个实质模型是**随机截距–斜率模型**（随机系数模型）：

$$
\begin{aligned}
\text{nlitpost}_{ij}&=\beta_{0,ij}+\beta_{1,ij}\text{nlitpre}_{ij}+\beta_2\text{gend}_{ij}+\beta_3\text{fsmn}_{ij},\\
\beta_{0,ij}&=\beta_0+u_{0j}+e_{ij},\qquad \beta_{1,ij}=\beta_1+u_{1j},\\
\begin{pmatrix}u_{0j}\\u_{1j}\end{pmatrix}&\sim N\!\left(\begin{pmatrix}0\\0\end{pmatrix},
\begin{pmatrix}\sigma_{u,0}^2 & \rho_{u,01}\sigma_{u,0}\sigma_{u,1}\\ \rho_{u,01}\sigma_{u,0}\sigma_{u,1} & \sigma_{u,1}^2\end{pmatrix}\right). \tag{9.2}
\end{aligned}
$$

若入学时读写对学年末读写的效应因学校而异，这个模型更合适。

**表 9.1 的读数**（REML 拟合）：

- 模型 (9.1)：$\hat\sigma_u^2=0.237$，$\hat\sigma_e^2=0.372$，总方差 0.609，其中 $100\times0.237/0.609=39\%$ 是学校间方差。
- 单水平模型（把 $\sigma_u^2$ 约束为 0，即普通最小二乘）：残差方差升到 0.573。学校间的变异被并入了残差。
- 比较固定效应：性别系数变化超过一个标准误。这与「规模较大（通常在城市）的学校里性别差异更强」一致——这些学校贡献更多学生，对单水平系数影响更大。
- 模型 (9.2) 的固定效应与 (9.1) 相近；残差方差更低，因为随机斜率解释了一部分变异（比例有限）。

**缺失机制。** 作者按如下机制使 nlitpre 缺失：nlitpost 较高、不享受免费校餐的女孩更可能被观测到 nlitpre。用 $[0,1]$ 均匀随机数实现后，只剩 3313 个完整病例。在完整病例上拟合多水平模型，性别与免费校餐效应被稀释到不显著（表 9.1 第 5、6 列）。

### 9.1.1 第一水平变量的填补

MI 的基本原理要求：填补模型来自「给定观测数据时缺失数据的条件分布」，且与实质模型相容。在多水平数据中，这意味着一个缺失观测的条件分布依赖于**同簇内其他观测**——因为它们通过随机效应相关。忽略这一结构，填补值的方差与协方差性质将与真实数据不匹配。

**忽略多水平结构的后果很难一概而论。** 它取决于：估计的是哪个参数、信息主要来自群内还是群间、实际设计、相关程度有多大。下文会看到，方差分量几乎必然错，标准误的结构性偏差方向可以预测，点估计的偏倚则取决于具体机制。

设第二水平单元 $j=1,\ldots,J$，第一水平单元 $i=1,\ldots,I_j$。两个部分观测的连续变量 $Y_{1,ij},Y_{2,ij}$，两个完全观测的变量 $Y_{3,ij},Y_{4,ij}$，一个可能的**联合随机截距填补模型**是

$$
\begin{aligned}
Y_{1,ij}&=\beta_{10}+u_{1j}+e_{1,ij},\\
Y_{2,ij}&=\beta_{20}+u_{2j}+e_{2,ij},\\
Y_{3,ij}&=\beta_{30}+\beta_{31}Y_{1,ij}+\beta_{32}Y_{2,ij}+e_{3,ij},\\
Y_{4,ij}&=\beta_{40}+\beta_{41}Y_{1,ij}+\beta_{42}Y_{2,ij}+e_{4,ij},
\end{aligned}
$$

$$
\begin{pmatrix}u_{1j}\\u_{2j}\end{pmatrix}\sim N(\mathbf 0,\Omega_2),\qquad
\begin{pmatrix}e_{1,ij}\\e_{2,ij}\end{pmatrix}\sim N(\mathbf 0,\Omega_1), \tag{9.4}
$$

且 $(u_{1j},u_{2j})^\top$ 与 $(e_{1,ij},e_{2,ij})^\top$ 独立。

与 (9.1) 比较可见：(9.4) 是 $Y_1,Y_2$ 的联合随机截距模型，完全观测变量作协变量，部分观测变量作反应变量。在 MAR 下，把它拟合到观测数据即可得参数的有效估计，再从适当条件分布填补：

- 只缺 $Y_1$：从给定 $(Y_2,Y_3,Y_4)$ 的条件正态填补；
- 只缺 $Y_2$：从给定 $(Y_1,Y_3,Y_4)$ 的条件正态填补；
- 两者都缺：从给定 $(Y_3,Y_4)$ 的二元正态填补。

若进一步对 $(Y_3,Y_4)$ 假定二元正态随机截距模型，则四个变量有联合随机截距模型

$$
Y_{k,ij}=\beta_k+u_{kj}+e_{k,ij},\quad k=1,\ldots,4,\qquad
\begin{pmatrix}u_{1j}\\\vdots\\u_{4j}\end{pmatrix}\sim N(\mathbf 0,\Omega_2)\ \perp\
\begin{pmatrix}e_{1,ij}\\\vdots\\e_{4,ij}\end{pmatrix}\sim N(\mathbf 0,\Omega_1). \tag{9.5}
$$

(9.5) 计算上比 (9.4) 容易，但 (9.4) 更灵活：完全观测的 $Y_3,Y_4$ 可以有第二水平随机系数。当协变量是观测时间、数据不规则时，这一点尤其有用。一般的多水平实质模型往往有若干带随机系数的协变量，填补模型应反映这一点——这正指向 (9.4) 的形式。若随机系数针对的是**部分观测**变量，相容问题就复杂了（见 9.1.3）。

**共同协方差的含义。** (9.5) 中虽然各变量的均值随第二水平单元变化，协方差 $\Omega_1$ 却对所有单元相同。因此，任一变量给定其余变量的条件分布在所有单元间相同。一般来说这并不成立：(9.4) 若允许 $Y_3,Y_4$ 有第二水平随机系数，则 $(Y_1,Y_2)$ 给定 $(Y_3,Y_4)$ 的条件分布会随单元变化——这是引入随机系数的分布含义。$(Y_1,Y_2)$ 的第一水平协方差仍恒定；若这也不合适，可让 $\Omega_1$ 随单元变化（9.3.2 节）。但 9.1.3 节会说明：只要实质模型含部分观测变量的随机系数，要保证完全相容，唯一办法是 SMC 填补。

### 示例 9.1（续）：多水平 MI 与单水平 MI 的比较

在缺失机制 (9.3) 下比较两种填补。此前已把实质模型 (9.1) 拟合到部分观测数据；现在用 R 包 `jomo` 以填补模型 (9.5) 填补。该模型允许各变量在不同学校间均值不同，但通过 $\Omega_1$ 强加共同相关结构。因此，若实质模型有随机系数（如 (9.2)），它并不合适；那种情形需要 (9.4) 的形式，只把部分观测变量作反应变量，完全观测变量作带随机系数的协变量。

实质模型 (9.1) 只有随机截距，所以 (9.5) 合适。该模型原则上允许每个变量都有缺失（此处只有 nlitpre 缺失）。两个连续变量在前，各自有学校层面的随机截距与学生层面的残差；两个二元变量按第 4 章的无序二分类处理，每个水平对应一个潜正态。

`jomo` 默认对第一、第二水平的逆协方差矩阵取弱信息逆 Wishart 先验。预热 2000、每次填补之间更新 500 次、共 20 个填补数据集。同时构造忽略多水平结构的填补：把 nlitpre 对其余变量的线性回归作填补模型。单水平填补后，仍用多水平实质模型 (9.1) 分析。

**表 9.2 的读数**：

- 多水平 MI 的点估计接近完整数据，标准误略大（反映了部分观测数据损失的信息）。
- 单水平 MI：学校层面方差被**大幅低估**，学生层面方差被**高估**。这直接影响标准误：
  - 对应群间效应的系数（如截距），单水平 MI 给出的标准误**过小**；
  - 主要由群内信息估计的系数（性别、免费校餐、入学时成绩），标准误**过大**。
- 这与「对聚类数据误用单水平实质模型」的影响方向相同，但来源不同：这里是**填补的方差结构**不对，而不是分析模型不对。
- 点估计也受影响：性别与免费校餐系数被高估（绝对值）。原因是这些效应在学生多的学校（通常城市）更大，而这些学校主导了单水平填补模型。

更多讨论见 Carpenter 等（2012, 2011a）。

### 9.1.2 第二水平变量的填补

更一般的情形是：实质模型在第一、第二水平都有协变量。第二水平协变量对同一第二水平单元内所有第一水平单元取常值。例如学生嵌套于班级时，班主任的年龄、经验对全班学生相同。两级都可能缺失，填补要同时尊重两种结构。

#### 示例 9.2　改善医疗记录

Ayieko 等（2011）报告一项涉及肯尼亚 8 家地区医院的整群随机试验，评价多层面干预对儿科收治的效果：入院任务完成度改善、指南推荐治疗采纳度提高、不当药物剂量减少。

试验中嵌套了对结构化患者入院记录（PAR）表的评估。PAR 表提供给全部 8 家医院。这里作示例分析：入院记录完成百分比如何受 PAR 使用、儿童性别、医院是否属于干预组（1–4 号）、接诊临床医生性别与工作年限、以及医生是否参加继续医学教育（CME，仅干预医院提供）的影响。完整分析见 Gachau 等（2020）与 Tuti 等（2016）。

数据来自每六个月一次的病历审查，每次约 400 份急性儿科入院记录：共 8349 次入院、396 名接诊医生、8 家医院（表 9.3）。约 6% 的儿童未记录性别；大部分缺失在**医生层面**。由于每位医生负责多次入院，完整记录分析只剩 6775/8349（81%）。初步分析提示医生层面数据可能不是 MCAR。

令 $i$ 为儿童、$j$ 为医生、$k$ 为医院，$\mathbf 1[\cdot]$ 为示性函数。第一个实质模型：

$$
\begin{aligned}
\text{completion}_{ijk}={}&\beta_0+u_{jk}+\nu_k+\beta_1\mathbf 1[\text{PAR use}_{ijk}]+\beta_2\mathbf 1[\text{Female child}_{ijk}]\\
&+\beta_3\mathbf 1[\text{Female clinician}_{jk}]+\beta_4\text{years experience}_{jk}\\
&+\beta_5\mathbf 1[\text{Intervention hospital}_k]+\beta_6[\text{Clinician takes CME}_{jk}]\\
&+\beta_7\mathbf 1[\text{PAR use}_{ijk}]\times\mathbf 1[\text{Clinician takes CME}_{jk}]+\epsilon_{ijk},\\
&\nu_k\sim N(0,\sigma_\nu^2),\quad u_{jk}\sim N(0,\sigma_u^2),\quad e_{ijk}\sim N(0,\sigma_e^2). \tag{9.6}
\end{aligned}
$$

第二个模型为 PAR 使用加入随机斜率：

$$
\text{completion}_{ijk}=\beta_0+u_{0,jk}+\nu_k+(\beta_1+u_{P,jk})\mathbf 1[\text{PAR use}_{ijk}]+\cdots+u_{P,jk}\mathbf 1[\text{PAR use}]\times\mathbf 1[\text{CME}]+\epsilon_{ijk},
$$

$$
\begin{pmatrix}u_{0,jk}\\u_{P,jk}\end{pmatrix}\sim N(\mathbf 0,\Sigma_u). \tag{9.7}
$$

（完整写法见原书；此处省略的项与 (9.6) 相同。）

#### 一般填补模型 (9.8)

把 (9.4) 扩展以纳入第二水平变量。先处理连续变量，再由第 4、5 章的潜正态结构推广到其他类型。设每个第二水平单元有 $I$ 个第一水平单元（仅为记号方便）。

- $\mathbf Y_{ij}^{(1)}$：$p_1\times1$，部分观测的第一水平变量。
- $\mathbf X_{ij}^{(1)}$：$1\times f_1$，完全观测的第一水平协变量（含常数），每个都可预测每个 $Y^{(1)}$，共 $f_1p_1$ 个第一水平回归系数。
- $\mathbf Z_{ij}^{(1)}$：$1\times q_1$，带第二水平随机系数的协变量（含常数），通常是 $\mathbf X^{(1)}$ 的子集；每个第一水平反应有 $q_1$ 个随机效应，共 $p_1q_1$ 个。
- $\mathbf Y_j^{(2)}$：$p_2\times1$，部分观测的第二水平变量。
- $\mathbf X_j^{(2)}$：$1\times f_2$，完全观测的第二水平协变量（含常数）。

注意：$\mathbf X^{(1)}$ 中的某些变量也可以是「第二水平协变量」（对同一 $j$ 内所有 $i$ 恒定），但反过来不允许——第二水平协变量对每个 $j$ 必须取单值。

一般多元正态填补模型为

$$
\begin{aligned}
\mathbf Y_{ij}^{(1)}&=(\mathbf I_{p_1}\otimes\mathbf X_{ij}^{(1)})\boldsymbol\beta^{(1)}+(\mathbf I_{p_1}\otimes\mathbf Z_{ij}^{(1)})\mathbf u_j^{(1)}+\mathbf e_{ij}^{(1)},\\
\mathbf Y_j^{(2)}&=(\mathbf I_{p_2}\otimes\mathbf X_j^{(2)})\boldsymbol\beta^{(2)}+\mathbf u_j^{(2)},\\
\mathbf u_j&=(\mathbf u_j^{(1)T},\mathbf u_j^{(2)T})^T,\qquad \mathbf u_j\sim N(\mathbf 0,\Omega_2),\qquad \mathbf e_{ij}^{(1)}\sim N(\mathbf 0,\Omega_1). \tag{9.8}
\end{aligned}
$$

$\boldsymbol\beta^{(1)}$ 有 $p_1f_1$ 个元素，$\mathbf u_j^{(1)}$ 有 $p_1q_1$ 个元素；$\boldsymbol\beta^{(2)}$ 有 $p_2f_2$ 个元素，$\mathbf u_j^{(2)}$ 就是第二水平残差（$p_2$ 个元素）。$\mathbf I_p$ 是 $p\times p$ 单位阵，$\otimes$ 是 Kronecker 积。例如，$(\mathbf I_{p_1}\otimes\mathbf X_{ij}^{(1)})\boldsymbol\beta^{(1)}$ 简洁地表示：$p_1$ 个反应各自的均值是 $\mathbf X_{ij}^{(1)}$ 的不同线性函数。

**纵向数据的含义。** 式 (9.8) 能自然处理不规则的观测时间，也可在指定时点对所有个体填补。若 $i$ 表示观测时间，则同一时点的全部观测有无结构协方差，纵向相关通过第二水平随机结构产生：

- 只有随机截距：等相关结构（相关不随时间变化）；
- 时间作第二水平随机效应：相关随观测间隔增大而下降，边际方差可随时间增大；
- 时间的虚拟变量在第二水平随机：无结构纵向协方差。

理想情况下，填补模型的协方差结构应与实质模型一致。实践中，除非第二水平单元足够多，无结构协方差估计不佳；随机截距与随机斜率通常已足够灵活。

### 9.1.3 适配实质模型

9.1.1 节末已指出：此前的填补模型，是在「实质模型中带随机效应的变量完全观测」的前提下与实质模型相容的。当随机斜率变量部分观测时，问题复杂化。

原因：两个模型相容，意味着可以通过适当条件化从一个导出另一个。以 (9.5) 为例，条件于 $Y_2,Y_3,Y_4$，由多元正态条件分布公式（记 $\omega_{ij}$ 为 $\Omega_1+\Omega_2$ 的 $(i,j)$ 元素）可得 $Y_1$ 的条件均值：

$$
E[Y_{1,ij}\mid Y_2,Y_3,Y_4]=\beta_1+u_{1j}+\big(\omega_{12},\omega_{13},\omega_{14}\big)
\begin{pmatrix}\omega_{22}&\omega_{23}&\omega_{24}\\ \omega_{23}&\omega_{33}&\omega_{34}\\ \omega_{24}&\omega_{34}&\omega_{44}\end{pmatrix}^{-1}
\begin{pmatrix}Y_{2,ij}-(\beta_2+u_{2j})\\ Y_{3,ij}-(\beta_3+u_{3j})\\ Y_{4,ij}-(\beta_4+u_{4j})\end{pmatrix}.
$$

关键在于：$Y_2,Y_3,Y_4$ 对结局均值的影响只通过方差–协方差元素，而这些元素在方差齐性模型 (9.5) 下对各单元相同。因此：

- (9.5) 与**随机截距**实质模型（如 (9.1)）相容；
- 当 $Y_2,Y_3,Y_4$ 中某个的效应在第二水平单元间不同（随机斜率）时，(9.5) 与**随机斜率**实质模型（如 (9.2)）不相容。

**SMC-JM 的出路。** 如第 6 章处理交互与非线性时所述，把联合分布因子分解：

$$
f(Y_1,Y_2,Y_3,Y_4)=f_1(Y_1\mid Y_2,Y_3,Y_4)\,f_{2,3,4}(Y_2,Y_3,Y_4). \tag{9.9}
$$

这样，$f_1(Y_1\mid Y_2,Y_3,Y_4)$ 可以直接设成实质模型（如 (9.1) 或 (9.2)）。于是填补模型与实质模型**按构造**相容，不仅容纳随机斜率，还容纳多项式、交互、非线性模型（如 Cox）。代价是必须在填补前选定实质模型。这就是**实质模型相容（SMC）联合建模（JM）**。

## 9.2 填补模型的 MCMC 算法

参数包括：$\boldsymbol\beta^{(1)},\boldsymbol\beta^{(2)}$、随机效应 $\mathbf u_j^{(1)},\mathbf u_j^{(2)}$、第一水平残差 $\mathbf e_{ij}^{(1)}$、协方差阵 $\Omega_2,\Omega_1$。对系数取非正常先验，对逆协方差取 Wishart 先验；第 $r$ 轮依次在给定其余参数的条件下更新：

1. **抽 $\boldsymbol\beta^{(1)}$**：从 $f_1p_1$ 元正态分布抽，均值为 $\big(\sum_{j,i}\mathbf X_{ij}^{(1)T}\mathbf X_{ij}^{(1)}\big)^{-1}\sum_{j,i}\mathbf X_{ij}^{(1)T}(\mathbf Y_{ij}^{(1)}-\mathbf u_j^{(1)})$（按 Kronecker 结构展开），协方差为 $\Omega_1\otimes\big(\sum\mathbf X^{(1)T}\mathbf X^{(1)}\big)^{-1}$ 的形式。
2. **抽 $\boldsymbol\beta^{(2)}$ 与 $\mathbf u_j^{(1)}$**：若无第一水平模型，$\boldsymbol\beta^{(2)}$ 从 $p_2f_2$ 元正态抽；若无第二水平模型，$\mathbf u_j^{(1)}$ 从 $p_1q_1$ 元正态抽。但在二水平反应模型中，$\mathbf u_j^{(1)}$ 与第二水平残差 $\mathbf u_j^{(2)}=\mathbf Y_j^{(2)}-(\mathbf I_{p_2}\otimes\mathbf X_j^{(2)})\boldsymbol\beta^{(2)}$ 相关：

$$
\begin{pmatrix}\mathbf u_j^{(1)}\\\mathbf u_j^{(2)}\end{pmatrix}\sim N\!\left(\mathbf 0,\ \Omega_2=
\begin{pmatrix}\Omega_2^{(1)}&\Omega_2^{(1,2)}\\\Omega_2^{(2,1)}&\Omega_2^{(2)}\end{pmatrix}\right), \tag{9.10}
$$

其中 $\Omega_2^{(2,1)}$ 的维数是 $p_2f_2\times p_1q_1$（原书如此，按上下文应为 $p_2\times p_1q_1$；见问题记录）。

策略：
   (a) 从边际分布抽 $\boldsymbol\beta^{(2)}$，计算 $\mathbf u_j^{(2)}$；
   (b) 用 (9.10) 计算 $\mathbf u_j^{(1)}\mid\mathbf u_j^{(2)}$ 的条件正态；
   (c) 用这个条件分布替换从边际 $N(\mathbf 0,\Omega_2^{(1)})$ 出发的更新步骤。
3. **抽每个 $\mathbf u_j^{(1)}$**：从 $p_1q_1$ 元条件正态抽，均值与协方差由 (9.10) 给出。
4. **构造 $\mathbf u_j=(\mathbf u_j^{(1)T},\mathbf u_j^{(2)T})^T$**。
5. **抽 $\Omega_2^{-1}$**：从 $\mathrm{W}(\nu_u,\mathbf S_u)$，$\nu_u=J+\nu_{up}$，先验为 $\mathbb W(\nu_{up},\mathbf S_{up})$。
6. **抽 $\Omega_1^{-1}$**：从 $\mathrm{W}(\nu_e,\mathbf S_e)$，$\nu_e=IJ+\nu_{ep}$，先验为 $\mathbb W(\nu_{ep},\mathbf S_{ep})$。

该模型与算法可直接推广到任意多水平，无需额外概念。

### 9.2.1 有序与无序分类数据

二元、有序、无序分类都用第 4、5 章的潜正态方法，第一、第二水平都适用。

- $M$ 个类别的第一水平变量：$(M-1)$ 个互不相关的潜正态，方差约束为 1，彼此约束为不相关。每个潜正态可在第二水平有随机截距，这些截距可以相关；但第二水平单元少时，可能需要把部分相关约束为 0，以免过度参数化（9.5 节）。
- 第二水平离散变量：其潜正态原则上可以与第一水平变量对应的第二水平随机效应相关。

**MCMC 的实现变化。** 潜正态结构对协方差矩阵元素施加约束，因此不能再用 Wishart 抽取更新逆协方差；需用 Metropolis–Hastings 逐个更新协方差元素，做法与第 4 章一致。

### 9.2.2 填补缺失值

连续反应从适当的条件正态抽，条件是当前参数值与该单位的其他数据。离散数据：先抽潜正态，再抽对应的离散取值（第 4、5 章）。

### 9.2.3 实质模型相容填补

SMC 填补模型 (9.9) 可以用类似的 MCMC 拟合。无缺失时，算法与前述相同，只需对分解出的两部分分别执行。结局缺失容易处理；协变量缺失则必须考虑新填补值对实质模型似然的影响。

第 6 章用 FCS 内的拒绝抽样实现了这一点；这里用完整 MCMC，即 Metropolis–Hastings。例如，簇 $j$ 的个体 $i$ 只有 $Y_2$ 缺失，$Y_1,Y_3,Y_4$ 均可观测：

1. 计算提议分布的均值与方差。最自然的选择是三个协变量 $Y_2,Y_3,Y_4$ 的边际联合分布。记 $\omega_{ij}$ 为协方差阵的 $(i,j)$ 元素，用标准条件正态公式计算。
2. 更简便的做法：以当前值 $Y_{i,2}$ 为均值，方差取 $\mathrm{Var}[Y_{i,2}\mid Y_{i,3},Y_{i,4}]$，抽提议值 $Y_{i,2}^\star$。
3. 接受概率为

$$
\alpha=\min\left\{1,\frac{L(Y_{i,2}^\star;\theta_y,\theta_x)}{L(Y_{i,2};\theta_y,\theta_x)}\right\},
$$

其中 $L$ 是采用候选填补后完整填补模型的似然，$\theta_y$、$\theta_x$ 分别是实质模型与协变量边际联合分布的参数。

由于算法结构，能提高实质模型似然的填补更可能被接受，抽样器收敛到正确的后验分布（附录 A）。

### 示例 9.2（续）

填补模型与实质模型一致：患者第一水平、医生第二水平。理想情况下医院应为第三水平随机效应，但软件不支持；由于设计上医院是固定的 8 家，把医院作固定效应是合理的。

初始分析用 9.1.2 节的标准联合多水平模型。数据提示干预医院（H1–H4）与对照医院（H5–H8）中变量关系可能不同，故在两组内分别填补，并始终纳入医院固定效应。又因关心 PAR 与 CME 的交互、而 PAR 完全观测，进一步在使用/不使用 PAR 者中分别填补。于是数据按「随机化分组 × PAR 使用」分成四组，各组单独填补。例如 H5–H8 中使用 PAR 者（未提供 CME）的填补模型为

$$
\begin{aligned}
Y_{1,ijk}&=\beta_{10}+u_{1,jk}+\nu_{1,k}+e_{1,ijk},\\
Y_{2,ijk}&=\beta_{20}+u_{2,jk}+\nu_{2,k}+e_{2,ijk},\\
&\vdots
\end{aligned}
$$

（原书未给编号公式；此处按 (9.8) 的形式写出，含医生与医院两层随机效应，医院亦可作固定效应。）

四个模型各用 `jomo` 拟合：预热 5000 次更新，每两次填补之间更新 500 次，共 10 个填补。检查链后确认收敛且混合良好，拼接为 10 个数据集。

另外用 SMC 填补，使其与 (9.6) 或 (9.7) 相容。此时不必把数据分成四部分——填补模型按设计就与实质模型中的交互相容。

**表 9.4 的读数**：

- PAR 大幅提高入院记录完整度；随机化干预平均再增加约 10%。
- 参加过 CME 但未使用 PAR 的医生，其记录完整度低约 5%（$p<0.001$）；这是一小群（H1–H4 的 2.5%），仍值得进一步研究。
- 参加 CME 且使用 PAR 者，比仅使用 PAR 者只高 $(5.9-5.0)=0.9\%$，不显著。
- 完整记录分析**大幅低估**医生间与儿童间的变异；其方差分量估计落在 MI 分析的 95% 置信区间之外。
- 残差略重尾，但不足以实质影响推断。

完整记录与 MI 的实质差异主要来自部分观测病例的额外信息（通常是医生未报告性别或工作年限）。遗憾的是一些变量中关于工作年限的信息很少；若有辅助变量可利用，或把工作年限分类处理，可能有帮助。照例假定 MAR，并用敏感性分析考察 MNAR（第 12 章）。

**结论**：多水平 MI 能在儿童与医生两个层面填补，尊重多水平结构；它确认了 PAR 与随机化干预对入院流程完成度的实质影响，并显示 CME（至少就其提供方式而言）无助于改善记录完整度。

### 9.2.4 检查模型收敛

联合建模填补必须在使用填补值前确认抽样器收敛，并确认相继填补之间相隔足够远（随机相关性低）。三种检查：

1. 目视检查每个参数的 MCMC 轨迹图；
2. 对照自相关图；
3. 计算 $\hat R$：满意收敛时应小于约 1.1。

R 包 `mitml`（Grund et al., 2019）提供全部检查与作图工具，如图 9.1 的轨迹图与自相关图。

## 9.3 扩展

### 9.3.1 交叉分类与三水平数据

原则上可把 (9.8) 从两个水平扩展到任意多水平。9.2 节的 Gibbs 抽样直接推广：为每个新增水平纳入单独的随机效应与协方差矩阵，并类似第二水平的方式抽样。

**交叉分类**出现在观测按两个不同层级分组时。例如，儿童分组于学校内的班级，同时也按居住社区分组（社区与社会阶层、进而与学业成就相关；Goldstein, 2010，第 12 章）。建模时忽略交叉分类，会把本可能高度相关的（第二交叉分类中的）单位当作独立，导致方差分量偏倚，进而误导推断。

填补时，模型也应容纳交叉分类结构。此前的层级结构下，数据的完整协方差矩阵是分块对角的；交叉分类数据保留第一层级的分块对角，第二层级通过非零非对角块刻画。这些项可用 Metropolis–Hastings 逐个更新，做法与第 4 章二元数据的情形一致。

### 9.3.2 随机的第一水平协方差矩阵

Yucel（2011）允许第一水平协方差矩阵在第二水平单元间不同。有用的场景之一是个体参与者数据荟萃分析：各研究入组标准不同，研究内（第一水平）协方差可能不同。但不能逐研究分别填补——填补某些研究未收集的协变量需要其他研究的信息。另一场景是第 12 章的调查加权 MI。

Yucel 假定第一水平精度矩阵从 Wishart 分布抽取：把 (9.8) 中公共的 $\Omega_1$ 换成 $\Omega_{1,j}$，

$$
\Omega_{1,j}^{-1}\sim \mathrm{W}(a,A),\qquad a>p_1,
$$

其中 $a$ 是自由度，$A$ 是尺度矩阵。实现时需扩展 9.2 节的抽样器：

1. 先验：$a\sim\chi^2_\eta$，$A^{-1}\sim\mathbb W(\gamma,\Gamma)$，$\gamma$ 大于 $\Gamma$ 的维数；$\eta,\gamma,\Gamma$ 由分析者选定。
2. 抽 $A^{-1}$：从 $\mathbb W\big(\gamma+J,\ (\Gamma^{-1}+\sum_j\Omega_{1,j}^{-1})^{-1}\big)$（原书给 (9.12) 的尺度参数形式）。
3. 抽 $a$：用 Metropolis–Hastings。$a$ 的分布偏态，对称 MH 不便；令 $u=\log(a+p_1)$，则 $f_U(u)=f(e^u-p_1)e^u$。以 $f_U$ 的众数 $u_m$ 为中心、众数处曲率匹配的 $t_4$ 分布作提议：抽 $T\sim t_4$，令 $U=\lambda T+u_m$。$t_4$ 在众数处的曲率为 $-5/(4\lambda^2)$，令其等于 $f_U$ 在 $u_m$ 处的二阶导数，即可定出 $\lambda$。
4. 给定 $A,a$ 后，对每个 $j$ 抽 $\Omega_{1,j}^{-1}\sim\mathrm{W}\big(a+I,\ (A^{-1}+\sum_i e_{ij}e_{ij}^T)^{-1}\big)$。

Yucel 将其用于犯罪受害调查（第二水平为街区）。这样扩展可以容纳各簇不同的关联结构，因此当实质模型的结局与带随机斜率的协变量同时缺失时更可取（Quartagno 和 Carpenter, 2016；Enders et al., 2018）。但它**仍不能保证完全相容**；要做到完全相容，必须用 9.1.3 节的 SMC 方法，后者往往更可取。

### 9.3.3 模型拟合

构建填补模型时，模型拟合的正式评估通常次要；更重要的是选择辅助变量、确保实质模型的结构在填补模型中被恰当刻画（第 14.5 节）。

DIC（Spiegelhalter et al., 2002）可提供补充信息。计算 DIC 需要：每轮 MCMC 的对数似然 $D_i$、其平均 $\bar D$、以及最终参数估计处的对数似然 $D(\theta)$（$\theta$ 通常取收敛后参数链的均值）。则

$$
\mathrm{DIC}=\bar D+D(\theta)-\bar D=2\bar D-D(\theta)
$$

（按定义 $\mathrm{DIC}=\bar D+p_D$，$p_D=\bar D-D(\theta)$）。DIC 较小者更优。含缺失数据时，务必计算**观测数据**的对数似然，而非观测加填补数据的似然；可分阶段计算：先算给定分类变量下连续变量的对数似然，再加上分类变量的对数似然（Goldstein et al., 2009）。

## 9.4 其他填补方法

此前聚焦于联合建模（JM）+ MCMC 的参数 MI。优点：向多水平扩展自然；联合模型显式给出时，相容性考量更容易。缺点：计算复杂度高。因此近年来发展出多种替代方法。

### 9.4.1 一步与两步 FCS

FCS 是单水平数据最常用的参数填补方法。多水平数据中，随机效应使 FCS 不那么直接。Resche-Rigon 和 White（2018）证明：给定一个简单的联合多水平模型，某预测变量在另一预测变量给定下的条件期望，取决于该预测变量的**簇均值**与**簇的大小**。因此理论上，单变量填补模型应纳入簇均值与簇水平数据，并容许异方差。

多水平 FCS 的两种主要实现：

**一步 FCS（广义线性混合模型；Jolani, 2018）。** 最自然的扩展：在标准单变量模型上加随机效应。最初只处理系统性缺失（Jolani et al., 2015），后扩展到零星缺失（Jolani, 2018）。当前软件实现假定第一水平方差齐性，因此只能适配随机截距实质模型；理论上可扩展到异方差。单变量填补模型是广义混合模型，拟合后用近似贝叶斯步骤抽参数。这扩展了 van Buuren（2011）只能处理连续变量的完整 Gibbs 实现。

**两步 FCS（两阶段估计；Resche-Rigon 和 White, 2018）。** 类似两阶段荟萃分析：先在每个簇内拟合模型，再用多元随机效应荟萃分析合并。自然容许第一水平异方差。两种合并方法中，矩方法更可取，尤其因计算速度快于 REML。

### 9.4.2 实质模型相容填补

9.1.3 节的 SMC 思想可直接用于 FCS 框架（第 6 章）。多水平下，协变量的填补可用拒绝抽样代替 Metropolis–Hastings。MH 的优点是每步都抽新值，但某些情况下抽样器可能难以收敛、无法更新某些填补值。

**序贯建模（SM）。** 介于 FCS 与 JM 之间的参数方法：像 FCS 那样指定一组单变量模型，但不是以所有其他变量为条件，而是序贯地——第一个协变量的边际模型，第二个协变量仅以第一个为条件，……最后是给定全部协变量的结局模型，可与实质模型匹配。与 FCS 的关键差别：SM 至少以因子化方式定义了联合模型，而 FCS 的单变量模型未必对应任何联合模型。与 SMC-JM 类似，SMC-SM 可用完整 MCMC 实现，接受步骤用类似 9.2 节的 Metropolis–Hastings。

### 9.4.3 非参数方法

单水平 MI 有大量非参数方法；多水平数据中较少见。部分因为多水平结构的相容性问题，部分因为多水平结构常以完全参数化方式定义，参数化填补也就顺理成章。

- Vidotto 等（2018）：贝叶斯潜在类别填补，第一、第二水平都有潜在类别，用 Gibbs 抽样拟合。理论上能处理复杂交互，但代价是考察相容性变得困难。
- Husson 等（2019）：基于多水平奇异值分解（SVD），把变异性分解为两个水平各一个成分，分别做 SVD。目前只支持单一填补，因此尚不清楚如何得到参数方差的无偏估计。

### 9.4.4 不同方法的比较

- **Audigier 等（2018）**：比较两种 FCS 与简单 JM（含异方差模型），实质模型为线性混合模型，数据同时有系统性缺失与零星缺失、连续与二元混合。结论：三者都优于未恰当考虑多水平结构的简单方法；两阶段 FCS（矩方法）计算最高效、对簇数最稳健；JM 在多于一个二元部分观测变量时最精确，簇数多时推荐；一阶段 FCS 在簇规模小时推荐。
- **Enders 等（2018）**：结果类似。
- **Mistler 和 Enders（2017）**：FCS 与 JM 在随机截距模型下都适用；随机斜率时 FCS 更可取；分析模型设定群内/群间关联不同时 JM 更可取。
- **Grund 等（2018）**：两者在简单情形下表现良好，但难以应对含随机斜率与跨水平交互的复杂模型；可能需要 SMC 填补。
- **Huque 等（2020）**：聚类数据上结果类似 Audigier；SMC-JM 表现良好，能恰当处理随机协变量缺失与非线性；纵向数据平衡时，较简单的 JM 与 FCS 实现无偏且高效。

## 9.5 个体参与者数据荟萃分析

多水平填补的重要应用是个体参与者数据（IPD）荟萃分析，尤其当各研究方案不一致时：并非所有研究都收集了目标预测变量；变量可能以不同尺度记录（连续、有序）；本应记录的变量也可能缺失。

**核心困难：第二水平参数过多。** 用 (9.8) 与潜正态处理离散变量时，若 $p$ 个连续变量，第二水平协方差有 $p(p+1)/2$ 个参数；除非研究数明显超过此值，估计极不精确甚至不可能。两种选择（与第 14.8 节呼应）：

1. **ridge 型稳定化**：在第二水平协方差对角元（方差）上加正常数 $\lambda$。给定 $\lambda$（带一定任意性）后计算更简单，尤其第二水平无分类变量时，仍可直接从 Wishart 抽逆协方差。
2. **约束为零**：把部分第二水平协方差项约束为 0，或把逆协方差中的部分偏相关系数约束为 0。任意性较小，但需逐元素更新协方差（第 4 章）。

**如何决定哪些约束为零？** 依次对每个变量拟合「患者水平 + 研究水平」两成分方差的多水平模型，估计研究水平残差；计算这些残差的样本协方差。研究间方差成分很小或不可估的变量，可在填补模型中把其方差约束为 0；实际不重要的协方差也可约束为 0。

**全部第二水平协方差设为零的含义。** 考虑研究 $j$ 内个体 $i$ 的 SBP 与 DBP：

$$
\begin{aligned}
\text{SBP}_{ij}&=\beta_1+u_{1j}+e_{1,ij},\\
\text{DBP}_{ij}&=\beta_2+u_{2j}+e_{2,ij},
\end{aligned}
\qquad
\begin{pmatrix}u_{1j}\\u_{2j}\end{pmatrix}\sim N\!\left(\mathbf 0,\begin{pmatrix}\sigma_{u1}^2&\sigma_{u1,u2}\\\sigma_{u1,u2}&\sigma_{u2}^2\end{pmatrix}\right).
$$

约束 $\sigma_{u1,u2}=0$ 不改变 SBP、DBP 各自的方差。研究 $j$ 中个体 $i$ 的 SBP–DBP 相关为

$$
\frac{\sigma_{u1,u2}+\sigma_{e1,e2}}{\sqrt{(\sigma_{u1}^2+\sigma_{e1}^2)(\sigma_{u2}^2+\sigma_{e2}^2)}},
$$

同一研究两个不同个体的相关为

$$
\frac{\sigma_{u1,u2}}{\sqrt{(\sigma_{u1}^2+\sigma_{e1}^2)(\sigma_{u2}^2+\sigma_{e2}^2)}}.
$$

由于个体内协方差 $\sigma_{e1,e2}$ 通常主导 $\sigma_{u1,u2}$，把后者设为零在实践中不太可能造成严重偏倚。因此即便约束了研究水平协方差，多水平填补仍考虑了研究内聚类。

**横断面填补（研究作固定效应）的替代。** 它不考虑研究内聚类。当各研究入组病情严重程度或背景不同时，这可能不是小事。此外，研究内系统性缺失的变量，必须另选一个观测到该变量的研究作参照来定填补均值。总的来说应避免，尤其要做研究特异分析或跨研究比较时。但若实质模型估计的是协变量的共同效应（已调整研究），用研究固定效应填补、不正式考虑多水平结构，对这些系数的估计可能在实践上等价——因为研究间协变量均值差异会体现在研究示性变量的系数中。

### 9.5.1 不同的测量尺度

两种情形：

1. **同一潜在量在某些研究中被取整**。例：心衰患者的射血分数，可以是 0–100 的百分比，也常是有序评分。若实质模型要用连续变量，可为所有参与者填补，并把有序取值当作填补值的**界限**：每次更新时，提议值只有落在相应区间内才被接受；被拒绝就重抽，直到接受。
2. **不同研究测量密切相关的不同量**。例：肺功能可用 FEV 或 FVC 评估。理想是至少有一项研究同时测量两者，把两者都纳入填补模型；所需指标再用于实质模型。

这是测量误差的特例（第 11 章）。

### 9.5.2 何时应用 Rubin 规则

**策略 1：填补 → 荟萃分析 → Rubin 规则。**

1. 拟合完整填补模型，得到 $k=1,\ldots,K$ 个填补；
2. 对每个 $k$：以研究为第二水平拟合多水平预后模型；
3. 用 Rubin 规则汇总 $K$ 个模型。

**策略 2：填补 → 各研究分别拟合 → 研究内 Rubin → 荟萃分析。**

1. 拟合完整填补模型（或各研究内单独拟合），得到 $K$ 个填补；
2. 对每项研究 $j$：对 $K$ 个填补逐一拟合预后模型，用 Rubin 规则得到该研究的估计与标准误；
3. 用荟萃分析汇总各研究。

策略 1 与 Rubin 规则的推导更一致（Rubin 规则本就是为汇总填补数据上拟合模型的后验分布而推导的）；Burgess 等（2013）的模拟证实了这一点。

**生存模型的特例。** 若评价加入变量后预测的改善，注意许多常用度量隐含依赖事件率；同样的预测变量在不同事件率下给出不同的预测指数。荟萃分析中各研究事件率常差异很大，因此把这类度量应用于**全部研究的多水平预测模型**，比分别用于各研究再汇总更有意义。

### 9.5.3 方差齐性与异方差填补模型

多水平填补模型可假定方差齐性（各第二水平单元协方差相同）或异方差（各单元协方差不同）。IPD 荟萃分析常遇到研究间显著异质性，异方差模型可能更优。Quartagno 和 Carpenter（2016）发现：如预期，有异质性时异方差模型更优；无异质性时趋于保守，但不导致明显偏倚。异方差模型原则上可与 SMC 填补结合——当实质模型含非线性、交互或随机斜率时最有用。

## 9.6 软件

- **jomo**（Quartagno 与 Carpenter, 2023；Quartagno et al., 2019）：R 包，支持第一、第二水平连续与分类混合数据的 JM 填补；标准与 SMC 算法都有；分类数据用潜正态；可容许异方差。
- **mitml**（Grund et al., 2019）：jomo 的友好界面，附带查看与分析多水平填补数据的工具，并提供 **pan**（Zhao 与 Schafer, 2018）的接口。pan 算法类似 jomo，但只支持第一水平连续变量；在此受限情形下比同类都快。
- **mice**（van Buuren 与 Groothuis-Oudshoorn, 2011）含若干多水平 FCS 函数；**micemd**（Audigier 与 Resche-Rigon, 2019）提供两阶段 FCS。
- 多水平 SMC-FCS 目前**没有** R 包；SMC-SM 有两个包：**mdmb**（Robitzsch 与 Luedtke, 2020）与 **jointAI**（Erler et al., 2021；后者是分析–填补一体的完整贝叶斯）。
- Stata：无现成多水平 MI 函数；可导出数据到 jomo 填补后再导入。SAS：`MMI_IMPUTE` 宏实现连续数据的多水平 JM。
- 独立程序：REALCOM-Impute（Carpenter et al., 2011a，算法类似 jomo，但不支持随机协方差或 SMC）、MPlus（Muthén 与 Muthén, 2011，借潜正态）、Blimp（Keller 与 Enders, 2017，支持简单 FCS 多水平填补与 SMC-JM）。

## 9.7 讨论

本章在联合建模框架下给出一般的多水平填补模型，说明了忽略多水平结构的后果，展示了第二水平缺失与 IPD 荟萃分析两类应用。实质模型含随机斜率与非线性时，SMC 填补能同时应对。最后讨论了多于两个水平、交叉分类与随机第一水平协方差的扩展。这类多水平填补模型能为日益增多的数据结构（尤其是 IPD 荟萃分析）提供相容填补。

## 教学补充：方法选择表

| 情形 | 首选 | 次选/检查 | 不要做 |
|---|---|---|---|
| 随机截距实质模型，常规数据 | 联合多水平 MI（`jomo`，模型 9.5） | 一步 FCS；完整数据对照 | 忽略聚类做单水平 MI |
| 实质模型含随机斜率 | SMC-JM（`jomo` 的 SMC 选项） | 异方差 JM（9.3.2） | 用 (9.5) 型同方差模型硬填 |
| 实质模型含交互/非线性 | SMC-JM 或 SMC-SM（`mdmb`、`jointAI`） | 分组填补（按交互层拆分） | 先填后建交互 |
| 簇数多、变量多、计算受限 | 两阶段 FCS（`micemd`） | 一步 FCS（簇小） | 完整 JM（第二水平参数爆炸） |
| 簇很小、簇数很多 | 一步 FCS | 两阶段 FCS（矩方法） | 每簇单独填补 |
| IPD 荟萃分析，研究数不多 | 约束第二水平协方差 + JM | ridge 型稳定化 | 无约束全协方差 |
| 研究间异质性明显 | 异方差 JM | 异方差 + SMC | 方差齐性模型 |
| 变量在不同研究尺度不同 | 区间约束的连续填补 | 同时纳入两种测量 | 强行合并不同尺度 |
| 第二水平变量缺失 | 扩展 (9.8) 的 $Y^{(2)}$ | 两阶段 FCS | 只用第一水平模型 |
| 交叉分类结构 | 交叉分类随机效应 | 固定效应近似 | 当作纯层级 |

## 交互演示

原书第 9 章只有图 9.1（`mitml` 的轨迹图与自相关图示例）；以下三张均为教学构造，公式在各自图下说明。

### 图 9.1　忽略聚类时填补值的方差结构

```html
<div class="viz" data-viz id="viz-09-var">
  <div class="viz-head">
    <p class="viz-title">图 9.1　单水平填补把簇间方差压进簇内</p>
    <p class="viz-sub">教学构造。随机截距模型 y = β₀ + u_j + e，簇间方差 σ²_u 与簇内方差 σ²_e 可调；直方图为单水平填补与多水平填补下「填补值相对簇均值」的分布示意（解析正态密度）。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v9-su">簇间方差 σ²_u <output id="v9-su-out">1.00</output></label>
        <input type="range" id="v9-su" min="0" max="2" step="0.05" value="1">
      </div>
      <div class="ctl">
        <label for="v9-se">簇内方差 σ²_e <output id="v9-se-out">1.00</output></label>
        <input type="range" id="v9-se" min="0.2" max="2" step="0.05" value="1">
      </div>
    </div>
    <div id="v9-var-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v9-var-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>多水平填补（正确）</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>单水平填补（把总方差都当簇内）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v9-var-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var su = document.getElementById("v9-su");
    var se = document.getElementById("v9-se");
    var osu = document.getElementById("v9-su-out");
    var ose = document.getElementById("v9-se-out");
    var read = document.getElementById("v9-var-readout");

    function dens(x, s2) {
      return Math.exp(-0.5 * x * x / s2) / Math.sqrt(2 * Math.PI * s2);
    }

    function draw() {
      var vu = +su.value, ve = +se.value;
      osu.textContent = vu.toFixed(2);
      ose.textContent = ve.toFixed(2);
      var xs = P.linspace(-4.5, 4.5, 241);
      var multi = xs.map(function (x) { return dens(x, vu + ve); });
      var single = xs.map(function (x) { return dens(x, ve); });
      var icc = vu / (vu + ve);

      var chart = new P.Chart(host, {
        height: 340,
        margin: { top: 18, right: 30, bottom: 50, left: 70 },
        xDomain: [-4.5, 4.5], yDomain: [0, 1.05],
        xTickValues: [-4, -2, 0, 2, 4],
        xLabel: "填补值 − 簇均值", yLabel: "相对密度"
      });
      chart.setScales().axes();
      chart.line(xs.map(function (x, i) { return [x, multi[i]]; }),
                 { color: "var(--series-2)", width: 2.6 });
      chart.line(xs.map(function (x, i) { return [x, single[i]]; }),
                 { color: "var(--series-1)", width: 2.2, dash: "6 4" });

      read.innerHTML =
        "当前 σ²_u = <b>" + vu.toFixed(2) + "</b>，σ²_e = <b>" + ve.toFixed(2) +
        "</b>，ICC = σ²_u/(σ²_u+σ²_e) = <b>" + icc.toFixed(3) + "</b>。<br>" +
        "实线是多水平填补：相对簇均值的离差方差为 σ²_u + σ²_e = <b>" +
        (vu + ve).toFixed(2) + "</b>。" +
        "虚线是单水平填补：它不知道簇的存在，把全部方差都当作簇内噪声，离差方差只有 <b>" +
        ve.toFixed(2) + "</b>。<br>" +
        "ICC 越大，单水平填补越会把「本属簇间」的差异压成簇内差异：" +
        "填补值的簇间方差被低估、簇内方差被高估，分析时组间效应的标准误偏小、组内效应的标准误偏大。";
    }
    su.addEventListener("input", draw);
    se.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. 实线与虚线的宽度差就是单水平填补丢掉的簇间方差；ICC 为 0 时两者重合（簇结构不存在）。
2. 单水平填补不是「随机误差大一点」，而是把方差**放错了层**：分析时的方差分量估计被系统扭曲。
3. 后果的方向可以预测：群间效应（如截距、组间比较）的标准误偏小；群内效应（如个体层斜率）的标准误偏大。点估计是否偏，取决于缺失机制与信息比例。

### 图 9.2　随机斜率下 (9.5) 型模型的相容性失败

```html
<div class="viz" data-viz id="viz-09-slope">
  <div class="viz-head">
    <p class="viz-title">图 9.2　同方差联合模型与随机斜率实质模型的差距</p>
    <p class="viz-sub">教学构造。真实模型 y = 1 + (0.5 + u₁ⱼ)x + u₀ⱼ + e，u₀,u₁ 有相关 ρ；虚线为 (9.5) 型同方差填补模型隐含的「给定 x 时 y 的均值」：它对每个簇都平行。拖动 ρ 与随机斜率方差看两者分离。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v9-rho">斜率–截距相关 ρ <output id="v9-rho-out">0.00</output></label>
        <input type="range" id="v9-rho" min="-0.8" max="0.8" step="0.05" value="0">
      </div>
      <div class="ctl">
        <label for="v9-v1">斜率方差 σ²_u1 <output id="v9-v1-out">0.25</output></label>
        <input type="range" id="v9-v1" min="0" max="1" step="0.05" value="0.25">
      </div>
    </div>
    <div id="v9-slope-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v9-slope-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>簇 1（u₁ 低）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>簇 2（u₁ 高）</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>(9.5) 隐含的平行直线</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v9-slope-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var rr = document.getElementById("v9-rho");
    var vv = document.getElementById("v9-v1");
    var orr = document.getElementById("v9-rho-out");
    var ov = document.getElementById("v9-v1-out");
    var read = document.getElementById("v9-slope-readout");

    function draw() {
      var rho = +rr.value, v1 = +vv.value;
      orr.textContent = rho.toFixed(2);
      ov.textContent = v1.toFixed(2);
      var su = 0.6;
      var sd0 = Math.sqrt(su), sd1 = Math.sqrt(v1);
      var u0a = 0, u1a = -sd1;
      var u0b = 0, u1b = sd1;
      var xs = P.linspace(0, 3, 121);
      var yA = xs.map(function (x) { return 1 + (0.5 + u1a) * x + u0a; });
      var yB = xs.map(function (x) { return 1 + (0.5 + u1b) * x + u0b; });
      var par = xs.map(function (x) { return 1 + 0.5 * x; });

      var chart = new P.Chart(host, {
        height: 340,
        margin: { top: 18, right: 30, bottom: 50, left: 64 },
        xDomain: [0, 3], yDomain: [0, 4.2],
        xTickValues: [0, 1, 2, 3],
        xLabel: "x", yLabel: "E[y | x, 簇]"
      });
      chart.setScales().axes();
      chart.line(xs.map(function (x, i) { return [x, par[i]]; }),
                 { color: "var(--ink-3)", width: 1.8, dash: "5 4" });
      chart.line(xs.map(function (x, i) { return [x, yA[i]]; }),
                 { color: "var(--series-1)", width: 2.4 });
      chart.line(xs.map(function (x, i) { return [x, yB[i]]; }),
                 { color: "var(--series-2)", width: 2.4 });

      var gap = Math.abs((yB[120] - yA[120]));
      read.innerHTML =
        "当前 ρ = <b>" + rho.toFixed(2) + "</b>，σ²_u1 = <b>" + v1.toFixed(2) +
        "</b>：在 x = 3 处两个簇的期望差 <b>" + gap.toFixed(2) + "</b>，" +
        "同方差模型 (9.5) 只有一条平行直线（灰虚线）。<br>" +
        "随机斜率意味着「x 的效应」因簇而异；同方差联合模型的条件均值对所有簇相同，" +
        "因此与随机斜率实质模型不相容。σ²_u1 越大、簇间斜率差异越明显，不相容的后果越严重。" +
        "SMC 填补 (9.9) 把实质模型直接放进因子分解，按构造消除这一差距。<br>" +
        "（图中两个簇的截距都取 0；ρ 影响的是 u₀ 与 u₁ 的联合分布，不改变示意线的位置。）";
    }
    rr.addEventListener("input", draw);
    vv.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. 随机斜率让不同簇的回归线**不平行**；同方差联合模型只能给出一组平行线。
2. 斜率方差越大，平行线与真实簇线在 $x$ 较大处的分离越大——这就是不相容的几何表现。
3. SMC 填补按 (9.9) 把 $f_1(Y_1\mid Y_2,Y_3,Y_4)$ 直接设为实质模型，因此不管斜率方差多大，填补模型都自动容纳。

### 图 9.3　第二水平协方差参数随变量数的爆炸

```html
<div class="viz" data-viz id="viz-09-dims">
  <div class="viz-head">
    <p class="viz-title">图 9.3　p(p+1)/2 与研究数的比较</p>
    <p class="viz-sub">教学构造。第二水平协方差矩阵的参数数为 p(p+1)/2；横轴为连续变量数 p，纵轴为参数数。水平线为研究数 J；当参数数超过 J 时，无约束估计不可行。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v9-j">研究数 J <output id="v9-j-out">10</output></label>
        <input type="range" id="v9-j" min="3" max="60" step="1" value="10">
      </div>
      <div class="ctl">
        <label for="v9-p">变量数 p <output id="v9-p-out">4</output></label>
        <input type="range" id="v9-p" min="1" max="12" step="1" value="4">
      </div>
    </div>
    <div id="v9-dims-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v9-dims-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>p(p+1)/2 个协方差参数</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>研究数 J</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v9-dims-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var jj = document.getElementById("v9-j");
    var pp = document.getElementById("v9-p");
    var oj = document.getElementById("v9-j-out");
    var op = document.getElementById("v9-p-out");
    var read = document.getElementById("v9-dims-readout");

    function draw() {
      var J = +jj.value, p = +pp.value;
      oj.textContent = J;
      op.textContent = p;
      var ps = [];
      for (var i = 1; i <= 12; i++) ps.push(i);
      var npar = ps.map(function (q) { return q * (q + 1) / 2; });
      var jline = ps.map(function () { return J; });
      var cur = p * (p + 1) / 2;
      var ymax = Math.max(80, cur * 1.15);

      var chart = new P.Chart(host, {
        height: 340,
        margin: { top: 18, right: 30, bottom: 50, left: 64 },
        xDomain: [1, 12], yDomain: [0, ymax],
        xTickValues: [1, 4, 8, 12],
        xLabel: "连续变量数 p", yLabel: "参数个数"
      });
      chart.setScales().axes();
      chart.line(ps.map(function (q, i) { return [q, jline[i]]; }),
                 { color: "var(--series-1)", width: 2.2, dash: "5 4" });
      chart.line(ps.map(function (q, i) { return [q, npar[i]]; }),
                 { color: "var(--series-2)", width: 2.6 });
      chart.vline(p, { color: "var(--line-strong)", dash: "3 4" });
      chart.dots([[p, cur]], { color: "var(--series-2)", r: 5 });

      var ratio = cur / J;
      read.innerHTML =
        "当前 p = <b>" + p + "</b>，J = <b>" + J + "</b>：第二水平协方差有 " +
        "p(p+1)/2 = <b>" + cur + "</b> 个参数，" +
        "是研究数的 <b>" + ratio.toFixed(2) + "</b> 倍。" +
        (ratio > 1
          ? " 参数数已超过研究数，无约束估计不可行，必须约束为零或用 ridge 稳定化。"
          : " 参数数少于研究数，但仍可能估计不精确；经验上 J 应明显大于参数数。") +
        "<br>这就是 9.5 节两种稳定化策略的由来：把不重要的协方差约束为零（任意性较小、需逐元素更新），" +
        "或在对角元上加 λ（计算简单、λ 的选择带任意性）。";
    }
    jj.addEventListener("input", draw);
    pp.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. 参数数按 $p^2/2$ 增长，横轴每加一个变量，纵轴跳一次；研究数 $J$ 只是一条水平线。
2. 常见的 IPD 荟萃分析（10–20 项研究、5–10 个变量）通常落在「参数数 ≈ 或 > 研究数」的区域；无约束估计不可行。
3. 两条出路对应两种代价：ridge 简单但 $\lambda$ 任意；约束为零更可解释，但需要逐元素 MH 更新，计算更复杂。

## 案例：班级规模数据的完整分析计划

把本章方法落到一个具体计划（数据为原书示例 9.1 的设计，分析为教学重述）：

1. **明确结构**：学生第一水平、学校第二水平；学校规模 1–88 人，ICC 约 0.39。
2. **实质模型**：(9.1) 随机截距（主分析）；(9.2) 随机截距–斜率（敏感性）。两者都预先设定，避免选择偏倚。
3. **缺失机制**：nlitpre 按依赖 nlitpost、性别、免费校餐的机制缺失（MAR）。填补模型必须包含这些变量与结局。
4. **填补模型**：
   - 主分析：联合随机截距模型 (9.5)，所有变量作反应，学校随机截距；
   - 若实质模型是 (9.2)：改用 (9.4) 形式，nlitpre 作反应、其余作带随机系数的协变量；或用 SMC-JM。
5. **MCMC 设置**：`jomo`，预热 ≥2000，填补间更新 ≥500，$K=20$；检查轨迹图、自相关图与 $\hat R<1.1$。
6. **分析**：每个填补拟合 (9.1)/(9.2)，Rubin 规则合并。报告固定效应、方差分量与 ICC。
7. **对照**：完整记录、单水平 MI、单水平实质模型（错误分析）三组结果，展示方差分量与标准误的差异方向。
8. **敏感性**：异方差填补（`meth='random'`）、SMC 填补；比较结论是否改变。

## R 复算：单水平 MI 与多水平 MI 的方差分量

`code/chapter-09.R` 是教学实现，不是原书代码；数据为教学构造，非原书数据。2026-11-19 在 R 4.6.0 实跑（`jomo` 2.7.6、`lme4` 2.0.1、`mice` 3.19.0），退出码 0，输出如下（原样贴入）：

```text
=== 1. 忽略多水平结构的代价：单水平 MI vs 多水平 MI ===
真值：y1 = 1 + 0.5 x + u1 + e1，y2 = 0.5 + 0.7 x + u2 + e2；
(u1,u2) ~ N(0, [[1.0,0.4],[0.4,0.6]])，(e1,e2) ~ N(0, [[1,0.5],[0.5,1]])；
J = 40 个簇、每簇 20 人；y1 按 logit(-1+0.8(y2-mean)) 缺失（约 30%，MAR）。
K = 10 次填补；实质模型 y1 ~ x + (1|cluster)。

缺失比例： 0.304 

完整数据：beta0 = 0.981 ，beta1 = 0.515 ；sigma_u^2 = 1.05 ，sigma_e^2 = 1.01 
完整记录：beta0 = 0.955 ，beta1 = 0.414 ；sigma_u^2 = 1.033 ，sigma_e^2 = 1.015 

Clustered data, using functions for two-level imputation.
Found  2 continuous outcomes and no categorical. Using function jomo1rancon. 
方法             beta0(SE)        beta1(SE)      sigma_u^2   sigma_e^2
完整记录      0.955 (0.241)   0.414 (0.333)   1.033      1.015
单水平 MI     1.021 (0.215)   0.444 (0.299)   0.775      1.387
多水平 MI     1.008 (0.246)   0.480 (0.341)   1.091      1.019

读法：单水平 MI 把簇间方差填进簇内，sigma_u^2 明显低估、
sigma_e^2 明显高估；多水平 MI 的方差分量接近完整数据。
固定效应点估计的差异取决于缺失机制与群内/群间信息比例，
但标准误的结构性错误是确定的：群间效应（截距）的 SE 偏小，
群内效应（斜率）的 SE 偏大。
```

### 结果解读

**设定**：40 个簇、每簇 20 人；$y_1,y_2$ 都有簇间与簇内相关；$y_1$ 按依赖 $y_2$ 的机制缺失约 30%。实质模型 $y_1\sim x+(1\mid\text{cluster})$。真值：$\beta_0=1$、$\beta_1=0.5$、$\sigma_u^2=1.0$、$\sigma_e^2=1.0$。

**读数**：

- 完整数据：$\hat\beta_0=0.981$、$\hat\beta_1=0.515$、$\hat\sigma_u^2=1.05$、$\hat\sigma_e^2=1.01$——与真值接近，这是本数据集的一次实现。
- 完整记录：$\hat\beta_1=0.414$，向 0 偏；$\hat\sigma_u^2=1.033$。缺失依赖 $y_2$（与 $y_1$ 相关），完整记录有偏。
- 单水平 MI：$\hat\sigma_u^2=0.775$（低估约 25%），$\hat\sigma_e^2=1.387$（高估约 37%）。这是本讲的核心现象：**方差被放错了层**。
- 多水平 MI：$\hat\sigma_u^2=1.091$、$\hat\sigma_e^2=1.019$，接近完整数据；固定效应也回到完整数据附近。

**标准误**：单水平 MI 的截距 SE 为 0.215，小于完整记录的 0.241 与多水平 MI 的 0.246——群间效应的 SE 偏小。斜率 SE 为 0.299，小于另外两者（0.333、0.341）——此例中斜率也主要是群内信息，方向与书中班级规模例子一致（书中群内效应 SE 偏大）；差异的符号取决于具体设计与缺失机制，但方差分量的错误是系统性的。

**注意**：这只是**一次**模拟实现，不是重复模拟的偏倚/覆盖率评估；数值随随机种子变化。要评估频率性质，需要多次重复（本讲未做，原书表 9.2 是作者的分析结果）。

## 练习

<div class="exercise">
<div class="ex-num">练习 9.1　为什么忽略聚类会出错</div>
<p>用两句式回答：单水平填补模型为什么会低估簇间方差、高估簇内方差？请从「填补值的条件分布」角度解释，而不是从「模型没写随机效应」这一表面理由。</p>
<details><summary>展开答案</summary>
<div><p>单水平填补模型把同一簇内的观测当作独立，缺失值的条件分布只用该个体的协变量与其他个体（不分簇）的信息。实际上，同簇观测通过随机效应相关：给定簇内其他观测，缺失值的条件均值应被拉向该簇的均值，条件方差应小于总方差。单水平模型不知道簇均值，填补值围绕总体均值散布，簇内离差偏大、簇间差异被抹平。于是填补数据的方差分量：簇间被低估、簇内被高估。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.2　(9.4) 与 (9.5) 的选择</div>
<p>下列情形应选 (9.4) 还是 (9.5)？说明理由。(a) 实质模型只有随机截距，所有变量都可能缺失；(b) 实质模型含 nlitpre 的随机斜率，nlitpre 部分缺失；(c) 协变量是观测时间，数据不规则。</p>
<details><summary>展开答案</summary>
<div><p>(a) (9.5)：所有变量作反应，计算简单，与随机截距实质模型相容。(b) (9.4)：只把部分观测变量作反应，完全观测变量作带第二水平随机系数的协变量；但若随机斜率针对的是部分观测变量本身（nlitpre），(9.4) 也不够，需要 SMC-JM（9.1.3）。(c) (9.4)：完全观测的协变量（时间）可以有随机系数，从而容纳相关随间隔下降的结构；(9.5) 的共同协方差无法表达这一点。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.3　标准误的方向</div>
<p>单水平 MI 后，为什么「群间效应」的 SE 偏小、「群内效应」的 SE 偏大？请用方差分量与信息量的关系解释。若某个系数同时含群内与群间信息，SE 的偏差方向如何？</p>
<details><summary>展开答案</summary>
<div><p>群间效应的信息来自簇均值之间的变异，其标准误与簇间方差成正比；单水平 MI 低估簇间方差，故 SE 偏小。群内效应的信息来自簇内离差，其标准误与簇内方差成正比；单水平 MI 高估簇内方差，故 SE 偏大。混合信息的情形：偏差是两者的加权，方向取决于哪一部分占主导；不能一概而论，这也是「忽略多水平结构的后果难以预测」的原因之一。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.4　MCMC 中的条件更新</div>
<p>为什么 $\mathbf u_j^{(1)}$ 不能直接从边际 $N(\mathbf 0,\Omega_2^{(1)})$ 抽，而要用 (9.10) 的条件分布？若忽略这一相关，哪个参数的更新会出错？</p>
<details><summary>展开答案</summary>
<div><p>因为 $\mathbf u_j^{(1)}$ 与第二水平残差 $\mathbf u_j^{(2)}=\mathbf Y_j^{(2)}-(\mathbf I\otimes\mathbf X_j^{(2)})\boldsymbol\beta^{(2)}$ 相关（$\Omega_2^{(2,1)}\neq0$）。在给定 $\mathbf Y_j^{(2)}$（因而给定 $\mathbf u_j^{(2)}$）的条件下，$\mathbf u_j^{(1)}$ 的条件分布是以 $\Omega_2^{(1,2)}(\Omega_2^{(2)})^{-1}\mathbf u_j^{(2)}$ 为均值的正态，方差也小于边际方差。若仍从边际抽，就等于忽略第二水平变量对第一水平随机效应更新的信息，抽样器不会收敛到正确的后验；$\boldsymbol\beta^{(1)}$ 与 $\Omega_2$ 的更新都会受影响。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.5　潜正态与 Wishart</div>
<p>为什么分类变量的潜正态结构使逆协方差矩阵不能用 Wishart 抽取更新？正确做法是什么？约束具体加在哪里？</p>
<details><summary>展开答案</summary>
<div><p>潜正态表示把二元/有序变量映射为方差约束为 1、彼此不相关的潜正态（第一水平）；这些约束使协方差矩阵的部分元素固定，不再是自由的正定矩阵，Wishart 先验/抽取不再适用。正确做法：用 Metropolis–Hastings 逐元素更新协方差矩阵的自由元素（第 4 章），保持约束元素固定。约束包括：潜正态残差方差 = 1、潜正态之间在第一水平不相关；第二水平随机截距之间的相关可自由估计，但单元少时常需约束部分为 0。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.6　交叉分类</div>
<p>儿童既按学校分类，又按居住社区分类。忽略社区这一交叉分类，对填补有什么后果？如何在协方差结构中体现？</p>
<details><summary>展开答案</summary>
<div><p>忽略社区会把本可能高度相关的同社区儿童当作独立，方差分量估计偏倚（通常社区间方差被并入侵余项），进而使填补值的相关结构失真、分析的标准误错误。体现方式：第一层级（学校）保留分块对角协方差，第二交叉分类（社区）通过非零非对角块刻画；用 MH 逐项更新这些非对角块（9.3.1）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.7　IPD 荟萃分析的参数数</div>
<p>某 IPD 荟萃分析有 12 项研究、6 个连续变量。第二水平协方差有多少参数？无约束估计是否可行？给出两种处理方案及各自代价。</p>
<details><summary>展开答案</summary>
<div><p>$6\times7/2=21$ 个参数，几乎是研究数的两倍，不可行。方案一：ridge 型——对角元加 $\lambda$，计算简单（仍可用 Wishart 抽），但 $\lambda$ 的选择带任意性。方案二：把部分协方差约束为零（例如研究间方差很小或不可估的变量、实际不重要的协方差），更可解释，但需逐元素 MH 更新，计算复杂。选择应结合研究数与变量重要性，并做敏感性分析。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.8　Rubin 规则的应用位置</div>
<p>策略 1（填补 → 荟萃 → Rubin）与策略 2（填补 → 研究内 Rubin → 荟萃）各适用于什么情形？为什么策略 1 更符合 Rubin 规则的推导？生存模型的事件率问题在这里如何体现？</p>
<details><summary>展开答案</summary>
<div><p>策略 1 适用于跨研究使用单一多水平填补模型；策略 2 适用于各研究内分别填补。Rubin 规则是为汇总「填补数据上拟合模型的后验分布」而推导的；策略 1 在每个填补上拟合统一模型，再合并，正是这一结构。策略 2 先在各研究内合并、再做荟萃，多了一层近似（研究内估计的抽样分布与跨研究异质性分开处理），Burgess 等（2013）的模拟支持策略 1。生存模型的事件率问题：C 指数等度量依赖事件率，各研究事件率不同，分别计算再汇总会把「事件率差异」混入「预测性能差异」；用全部研究的多水平模型计算更可比。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.9　系统性缺失与横断面填补</div>
<p>某项研究完全没有收集变量 $Z$。用「研究作固定效应」的横断面填补模型时，如何确定 $Z$ 的填补均值？这样做在什么情况下可能出问题？</p>
<details><summary>展开答案</summary>
<div><p>必须从其他观测到 $Z$ 的研究借一个参照均值（或回归关系），再围绕它填补。问题在于：不同研究的人群、入组标准、疾病严重程度可能不同；借用其他研究的均值相当于假设 $Z$ 的分布在研究间可迁移，这与 IPD 荟萃分析中常见的异质性矛盾。若实质模型估计的是调整研究后的共同效应，且研究间均值差异由研究示性变量吸收，影响可能较小；但研究特异分析或跨研究比较会受影响。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.10　边界情形：单簇与完全观测</div>
<p>(a) 若数据只有一个簇，多水平填补模型与单水平填补模型有何区别？(b) 若某变量在所有簇中都完全观测，但其他变量有缺失，它应如何进入填补模型？</p>
<details><summary>展开答案</summary>
<div><p>(a) 只有一个簇时，簇间方差不可估（$\sigma_u^2$ 与截距不可区分），多水平模型退化；此时单水平填补与多水平填补在数值上应等价（或不可识别）。(b) 完全观测变量应作为协变量进入填补模型；若它在实质模型中有随机系数，填补模型中也要给它第二水平随机系数（(9.4) 形式），否则填补模型与实质模型不相容。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 多水平数据 | multi-level data | 观测嵌套于组/簇的数据结构 |
| 层次结构 | hierarchical structure | 按层级嵌套的结构 |
| 第一水平 | level 1 | 最低层观测（如学生、患者） |
| 第二水平 | level 2 | 簇层（如学校、医生） |
| 簇 | cluster | 第二水平单元 |
| 随机截距模型 | random intercept model | 各簇截距随机、斜率固定 |
| 随机斜率模型 | random slope model | 斜率也因簇而异 |
| 随机系数模型 | random coefficient model | 随机截距与斜率的统称 |
| 组内相关 | intraclass correlation (ICC) | 同簇观测的相关程度 |
| 方差分量 | variance component | 各水平的方差 |
| 固定效应 | fixed effect | 各簇共同的回归系数 |
| 随机效应 | random effect | 因簇而异的效应 |
| 联合随机截距模型 | joint random intercepts model | 多个反应变量共享簇随机截距 |
| 潜正态 | latent normal | 分类变量背后的连续变量 |
| 实质模型相容 | substantive model compatible (SMC) | 填补模型按构造容纳实质模型 |
| 联合建模 | joint modelling (JM) | 显式设定联合分布 |
| 完全条件设定 | full conditional specification (FCS) | 逐变量条件模型 |
| 序贯建模 | sequential modelling (SM) | 因子化的单变量模型序列 |
| 一步 FCS | one-step FCS | 广义线性混合模型直接填补 |
| 两步 FCS | two-stage FCS | 簇内拟合 + 荟萃合并 |
| 矩方法 | method of moments | 两阶段合并的估计方法 |
| 异方差 | heteroscedasticity | 各簇协方差不同 |
| 方差齐性 | homoscedasticity | 各簇协方差相同 |
| 交叉分类 | cross-classification | 按两个层级同时分组 |
| 多归属 | multiple membership | 单位属于多个组 |
| 系统性缺失 | systematically missing | 整个簇中某变量全缺 |
| 零星缺失 | sporadically missing | 簇内部分个体缺失 |
| 个体参与者数据 | individual participant data (IPD) | 各研究的个体级数据 |
| 个体参与者数据荟萃分析 | IPD meta-analysis | 基于 IPD 的荟萃分析 |
| 轨迹图 | trace plot | MCMC 链随时间的变化图 |
| 自相关图 | autocorrelation plot | 链的滞后相关 |
| 偏差信息准则 | deviance information criterion (DIC) | 模型比较准则 |
| ridge 型稳定化 | ridge-type stabilisation | 对角元加常数稳定协方差 |
| 数据泄漏 | data leakage | 信息从训练集泄入验证集 |

## 易错点

- **认为「缺失只在一个连续变量上，单水平与多水平填补差不多」。** 即使只是一个变量，条件分布也依赖簇内其他观测；单水平填补会系统扭曲方差分量。
- **把单水平 MI 的方差分量误差当成小问题。** 它直接改变标准误的方向：群间效应 SE 偏小、群内效应 SE 偏大，进而改变显著性结论。
- **在实质模型含随机斜率时使用 (9.5) 型同方差填补模型。** 此时不相容；应使用 (9.4) 或 SMC-JM。
- **从边际分布抽 $\mathbf u_j^{(1)}$，忽略它与 $\mathbf u_j^{(2)}$ 的相关。** 抽样器不收敛到正确后验；必须用 (9.10) 的条件分布。
- **对分类变量仍用 Wishart 更新协方差。** 潜正态约束使协方差不是自由正定矩阵；应逐元素 MH。
- **把第二水平协方差全部无约束估计。** 研究数不多时参数爆炸；必须约束为零或用 ridge。
- **ridge 参数 $\lambda$ 随便选。** $\lambda$ 影响结果，应做敏感性分析并报告。
- **把「研究作固定效应」的横断面填补当作多水平填补。** 它不考虑研究内聚类；只在实质模型调整研究且关注共同效应时可能近似等价。
- **IPD 荟萃分析中先在各研究内应用 Rubin 规则再荟萃，却不检查策略 1。** 策略 1 更符合 Rubin 规则的推导；应至少比较两种策略。
- **用 C 指数等依赖事件率的度量做跨研究汇总。** 事件率差异会混入性能差异；应在多水平模型上计算。
- **填补模型不包含完全观测的辅助变量。** 浪费信息，且若该变量在实质模型中有随机系数，还会导致不相容。
- **MCMC 未收敛就开始登记填补。** 轨迹图、自相关图、$\hat R<1.1$ 三项检查缺一不可。
- **DIC 用观测加填补数据的似然计算。** 应使用观测数据的似然，必要时分阶段计算。
- **将系统性缺失当作零星缺失处理。** 整个簇缺失某变量时，需要其他研究/簇的信息，单簇模型无法填补；必须用能跨簇借力的模型。

## 原书问题记录

1. **式 (9.10) 的维数印错。** 英文与译本均写 $\Omega_2^{(2,1)}$ 的维数为 $p_2f_2\times p_1q_1$；按上下文（$\mathbf u_j^{(2)}$ 是第二水平残差，$p_2$ 个元素），应为 $p_2\times p_1q_1$。
2. **式 (9.11) 在译本中缺失。** 英文版给出潜正态残差协方差的约束形式（$\sigma_{e,1}^2$、$\sigma_{e,12}$、1 等）；译本只留文字。本讲据 PDF 印刷页 226 说明。
3. **式 (9.12) 的完整形式未在译本中出现。** 英文版给出 $a$ 的条件密度正比于含 Gamma 函数乘积的表达式；译本省略。本讲按文字描述其结构。
4. **「第 298 页步骤 6 和步骤 7」页码指代。** 9.2.1 节提到「第 298 页步骤 6 和步骤 7」，但本讲 9.2 节的步骤编号是 1–6（第 6 步为 $\Omega_1^{-1}$），原书前文可能另有编号；读者需按上下文理解。
5. **示例 9.1 的缺失机制 (9.3) 未在译本中显示。** 英文版有编号公式 (9.3) 给出缺失概率的 logit 形式；译本只有文字描述。本讲按文字重述。
6. **9.1.2 节式 (9.8) 的完整展开在译本中被截断。** 译本从「一般形式为」直接跳到「如上文所引入的」，缺 $\mathbf Y^{(1)}$、$\mathbf Y^{(2)}$ 的完整方程；本讲据 PDF 重写。
7. **表 9.1–9.4 的数值未收入译本。** 译本只保留表题与文字讨论；本讲引用的数字（0.237、0.372、0.573、39% 等）据英文正文，未逐格核对表格。
8. **图 9.1 的说明。** 原书图 9.1 是 `mitml` 的轨迹图与自相关图示例（参数 Beta[1,1,Group:B]），不是数据图；本讲未复制，仅文字描述。
9. **「第 6 节」指代。** 9.2.3 节说「在第 6 节中，我们已经看到如何在 FCS 填补策略内用拒绝抽样」，应指第 6 章；译本沿用了「第 6 节」的译法，易误解。
10. **页码。** 印刷页 213–244 = PDF 物理页 235–266；PDF 236 标 214，偏移一致。

## 复习清单

- [ ] 我能解释多水平数据为什么使缺失值的条件分布依赖同簇观测。
- [ ] 我能写出 (9.1) 与 (9.2)，并说明各自何时合适。
- [ ] 我能复述班级规模示例中 39% 的簇间方差与性别系数的变化。
- [ ] 我能写出 (9.4) 与 (9.5)，并说明为什么 (9.4) 更灵活。
- [ ] 我能解释 (9.5) 什么时候与实质模型相容、什么时候不相容。
- [ ] 我能写出因子分解 (9.9) 并说明 SMC-JM 的思路。
- [ ] 我能按顺序描述 9.2 节的六步 MCMC 更新。
- [ ] 我能解释为什么 $\mathbf u_j^{(1)}$ 要用 (9.10) 的条件分布更新。
- [ ] 我能说明分类变量潜正态表示对协方差更新的影响。
- [ ] 我知道收敛检查的三种手段与 $\hat R<1.1$ 的经验阈值。
- [ ] 我能描述三水平与交叉分类的扩展方式。
- [ ] 我能解释随机第一水平协方差矩阵的动机（IPD 异质性）。
- [ ] 我能比较一步 FCS、两步 FCS、SMC-FCS、SMC-SM 的优缺点。
- [ ] 我能复述 Audigier 等（2018）的三条推荐。
- [ ] 我能计算 IPD 荟萃分析中第二水平协方差的参数数 $p(p+1)/2$。
- [ ] 我能说明 ridge 与约束为零两种稳定化策略的代价。
- [ ] 我能解释「全部第二水平协方差设为零」为何在实践中影响有限。
- [ ] 我能比较策略 1 与策略 2 的 Rubin 规则应用位置。
- [ ] 我能说明生存模型事件率对跨研究汇总的影响。
- [ ] 我能解释异方差填补模型何时更优、何时保守。
- [ ] 我能列出 jomo、mitml、pan、mice、micemd、mdmb、jointAI 的定位。
- [ ] 我能说明为什么 Stata 没有现成的多水平 MI 函数。
- [ ] 我能为一项多水平研究写出完整的填补与分析计划。
- [ ] 我能识别「忽略聚类」「错误方差结构」「第二水平参数爆炸」三类典型错误。

> **下一讲**：[第 10 章　敏感性分析：解放多重填补](10-sensitivity-analysis.html) —— 当 MAR 本身可疑时，如何系统地探索 MNAR；δ 调整、模式混合模型、Not-MI 与参考分布，以及如何在报告中说清假设。
