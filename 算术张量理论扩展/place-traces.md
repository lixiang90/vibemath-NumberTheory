---
title: "闭环的分地方迹及乘积支撑的障碍"
author: "Codex"
date: "2027-01-01"
abstract: "把平移图闭环的度数分配给各个地方，处理单位运动处的归一化。给出支撑于不同素位且各自次数非零的两个三角形，证明原来的仿射相交支撑与绝对交数的外积公式不能同时保留。"
---

# 闭环的分地方迹及乘积支撑的障碍

在一条曲线上可以有两个次数均为一的点，分别位于不同素位。若在两个独立因子上作外积，总次数应当为一。但算术张量曲线一个联合测试中的局部读数使用同一个环境求值。这个事实限制了怎样把交数解释成带支撑的循环。

以下用上游的支撑类与局部测度，建立一种按地方分配闭环次数的规则。它给[循环乘法](place-cycles.md)提供零维对象，也给出一个阻止直接套用经典支撑公理的例子。

## 一、光滑剖面与总迹

在 $Z=\mathbb R\times K$ 上，$\mathcal D(Z)$ 取任一标记紧 Lie 商上的光滑紧支撑函数的拉回，再对层取并。时间用 Lebesgue 测度，紧方向取概率 Haar 测度。固定一层时也可单独使用该层。令
$$
 \begin{aligned}
 (P*Q)(z)&=\int P(y)Q(y^{-1}z)\,dy,\qquad
 P^\#(z)=R(z)^{-1}P(z^{-1}),\\
 R(t,k)&=e^t,\qquad
 \mu(P)=\int P,\qquad \nu(P)=\int R P,\\
 \tau(P)&=\mu(P)+\nu(P)-\operatorname{Tr}_{\mathbb C} A(P).
 \end{aligned}
 \tag{1}
$$
换向 $\#$ 是线性的，不作复共轭。$A(P)$ 是未取紧群商的中间算子。对任意 $P\in\mathcal D(Z)$ 它是迹类。确实，按 [Dixmier–Malliavin 分解定理](https://faculty.gvsu.edu/alayontf/notes/dixmier_malliavin.pdf#page=6)，在所用 Lie 群上 $P$ 是有限个光滑紧支撑卷积的和。各因子的算子由[第 II 篇的 Hilbert–Schmidt 界](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/II/paper.tex#L3662-L3682)为 Hilbert–Schmidt，可见[第 IV 篇在同一层上的应用](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L12018-L12025)。卷积变为逆序乘积，故得断言。上提到更高层是在新增谱空间上补零。对固定层和固定紧支撑，$A$ 到迹类的连续性也可由闭图定理得到，因一致收敛已给算子范数收敛。

对按顺序定向的闭环，$P=P_1*\cdots*P_l$，其总交数就是 $\tau(P)$。这是[第 IV 篇的循环收缩](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L3120-L3172)，包括 $l=1$ 的对角限制。$\tau$ 在卷积下有迹性，$\tau(P^\#)=\tau(P)$。

## 二、零时间的规则

记 $X_v$ 为单个标记轨道，取不变概率。记
$$
                  \lambda_v=\int_{X_v}\lambda_\chi\,d\chi
$$
为[点接触测度的平均](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L25980-L26010)，采用未中心化的单位。在所选层的单位运动以外，它是正 Radon 测度，受支撑于固定该处某个标记点的运动，且 $R^{-1/2}\lambda_v$ 反演不变。$\lambda_v$ 在紧方向共轭不变。有限位 $p$ 的时间只能为 $a\log p$，$a\in\mathbb Z$。$a>0$ 的切片总质量为 $\log p$。

单位运动附近需要一个约定。对有限位定义
$$
 \boxed{\displaystyle
 \tau_p(P)=\int_{t\ne0} P\,d\lambda_p
       +\int_{t=0,\ k\ne1}
          \left(\frac{P(0,k)+P(0,k^{-1})}{2}-P(0,1)\right)
                            d\lambda_p(0,k).}
 \tag{2}
$$
第二个积分只在零时间的切片上作。对无穷位定义
$$
                       \tau_\infty(P)=\tau(P)-\sum_p\tau_p(P).
 \tag{3}
$$
这将单位运动处未由有限位指定的剩余项留给无穷位。特别地，有限位零时间项杀掉在紧方向为常数的测试。以下用 $[v]$ 表示一个形式点，次数为一。

**定理 1。** 公式
$$
                  \mathcal T(P)=\sum_v\tau_v(P)[v]
 \tag{4}
$$
取值于各处的一维空间的代数直和。它在层间相容，次数为 $\tau(P)$，满足
$$
       \mathcal T(P*Q)=\mathcal T(Q*P),\qquad
       \mathcal T(P^\#)=\mathcal T(P).
 \tag{5}
$$
若剖面支撑不含单位，所有项都等于直接接触积分，包括无穷位。若支撑在某个地方不遇任何稳定子，该地方的系数为零。

**证明。** 在一个固定 Lie 层，(2) 第二项的被积函数在单位具有二阶零点，由反演消去一次项。其绝对可积性来自[跳跃测度在单位附近的二阶矩](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L17476-L17505)与[接触测度的控制](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L25997-L26010)。由[稳定子的有限例外](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L25790-L25822)，在该层只有有限个 $p$ 有非平凡的零时间稳定子。非零时间由支撑的时间界只涉及有限个素数及有限多个幂。投到较小层时，非单位部分的测度相容，投成单位的零时间点对括号没有贡献。可先截断到分母层单位以外的紧集，再由绝对可积性放开截断。故结果与选层无关。

当支撑不含单位，有限位为直接积分。对[第 IV 篇的对角位移公式](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L11131-L11146)取两个平移均为一，得全部地方直接积分之和为 $\tau(P)$。所以无穷位也成立。所有稳定子均含单位，这也说明最后的支撑断言。

反演式由 $R^{-1/2}\lambda_v$ 的对称性及 (2) 得到。各 $\tau_p$ 是共轭不变的分布，由 (3) 无穷位也是。对任意此类分布 $L$，有 $L(P*Q)=L(Q*P)$。确实，$Q(y^{-1}z)$ 与 $Q(zy^{-1})$ 作为 $z$ 的函数差一个共轭代入，再对 $y$ 乘 $P(y)$ 积分。这里 $\mathcal D$ 的每份计算都在同一层的共同紧集上进行。证毕。

(2) 是本系列采用的单位归一化。若在每个有限位只允许增添支撑于单位的零阶分布，则其他分配只能相差 $c_p P(1)$，而在时间测试上保留 (2) 就使 $c_p=0$。这里没有假设任意阶分布延拓都唯一。

## 三、两个素位的反例

取实二次商 $\Delta=\operatorname{Gal}(\mathbb Q(\sqrt5)/\mathbb Q)=\{1,\sigma\}$。整生成元满足 $X^2-X-1=0$，模二和模三都无根，判别式为五，故 $2,3$ 均不分歧且惰性。由[标记点的有限商比较](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L26343-L26364)，这两个素位的第一次返回分别投到
$$
                   (\log 2,\sigma),\qquad(\log 3,\sigma).
$$
因扩张全实，无穷位的任意返回投影的紧分量均为一。为 $p=2,3$ 分别选正时间小闭区间 $I_p$，使其内部包含 $\log p$，而不含任何其他正的素数幂对数。

每个 $p$ 使用三个位置和三条有向边。给三条边取光滑非负剖面 $P_{p,i}$，角分量的支撑依次为 $1,1,\sigma$，时间支撑在 $\frac13\log p$ 的充分小邻域，在该点正。保证三个时间支撑之和包含于 $I_p$ 内部。卷积 $F_p=P_{p,1}*P_{p,2}*P_{p,3}$ 在 $(\log p,\sigma)$ 正，支撑在 $I_p\times\{\sigma\}$。于是
$$
                \mathcal T(F_p)=(\log p) F_p(\log p,\sigma)[p].
 \tag{6}
$$
将一条边乘正常数可以把这个系数调到一。每个三角形的三个图闭条件同时成立时，沿环相乘必须得到固定一个点的运动。由时间和角分量的选择，在标记轨道中只有 $p$ 处可行。反向在 $p$ 处从给定返回中分解出三条边的中心运动，沿两条边选位置即可成立。

**定理 2。** 把这两个三角形放在 $Y^6$ 的两个互不相交的三元组上。六个闭条件没有公共支撑，而六个绝对图类相乘的次数为一。

**证明。** 若共同闭条件非空，由[任意图的相交判据](graph-incidence.md)必须能在同一标记轨道上实现所有条件。那一地方必须同时是 $2$ 和 $3$，矛盾。由 (6) 和完整次幂的外积积分，总次数为 $1\cdot1=1$。$\square$

由此，对于这组图类，以下三个要求互不相容。

* 每个图类具有给定闭条件上的提升。
* 支撑乘法一律落在同一仿射测试的闭条件交上，空支撑群为零。
* 忘掉支撑与乘法相容，并保留原有的绝对次数。

即使更换支撑复形，只要三项仍在，反例就仍然成立。这里也不能把失败全归于奇异自交，例子中的六个无序位置对全部不同。

## 四、不同连通分量如何保留地方

对一个连通的单环图，沿环取卷积与 (4)，树枝依次积分给纯次数因子。对互不相连的分量，保留各自的地方，取独立的形式点外积。例中得到
$$
       [2]_1[2]_2[2]_3[3]_4[3]_5[3]_6 .
$$
每个分量的内部要求相容，分量间不要求地方相同。对一个地方标签，删去其中一个位置时其余位置保留标签。最后一个位置也删去时才取次数一。这是后面[循环代数](place-cycles.md)采用的规则。它放宽了定理 2 中的第二个要求。这个外积没有被解释为原仿射测试上的六重闭支撑类。

各个 $[v]$ 可以由平均图产生。取只依赖时间的非负光滑函数，支撑在 $(0,\log 2)$ 的一个小区间，不恒为零。它只看见无穷位，该处系数为正，因为[无穷位稳定子投到整个时间轴](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L25734-L25748)，接触测度有全返回支撑。归一化即得 $[\infty]$。再取任意 $p$ 的 $\log p$ 附近的时间测试，避开其他素数幂，只留下 $[p]$ 的非零倍数和 $[\infty]$ 的倍数，后者可减掉。用卷积分解可将一次闭合改成三角形的有限线性组合。若要保留指定地方的标签，可在闭环中只积分到最后一个位置。

## 五、局部迹能测出一条边的全部剖面

令 $\mathcal D_0=\{Q\in\mathcal D(Z):\mu(Q)=\nu(Q)=0\}$。给定 $Q$，用 $Q_L(t,k)=Q(t-L,k)$ 记纯时间平移。以下是[零维检验定理](cycle-detection.md)的局部输入。

**引理 3。** 固定一个标记 Lie 层，有趋于无穷的素数列，第一次返回的中心概率趋于单位点质量。对这样的列及任意 $P,Q\in\mathcal D$（在该层）有
$$
          \lim_p\frac{\tau_p(P*Q_{\log p})}{\log p}
                         =(P*Q)(1).
 \tag{7}
$$
这些极限在 $Q$ 限制到 $\mathcal D_0$ 时仍分离 $P$。

**证明。** 在单位的任意紧方向邻域内，另取一个共轭不变的较小开邻域。由[标记层素数窗口的 Haar 极限](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L11488-L11509)，任意远处都有保留的素数及一次返回落在其中。该层上这些素数的全部第一次返回为同一共轭类，见[标记稳定子](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L25790-L25822)，故第一次返回的中心概率整个集中于小邻域内。取逐次缩小的邻域即可，素数之间的时间间隔可随意加大。

在 (7) 中，$P*Q_{\log p}$ 正是卷积的平移。对大素数只有 $a=1$ 的切片可能落在支撑内，因此 (7) 由 (2) 和连续性得出。若 $(P*Q)(1)$ 对一切零质量 $Q$ 为零，则作为分布，$Q\mapsto\int P(h^{-1})Q(h)\,dh$ 在两个质量泛函的线性张成中。因为 $P$ 紧支撑，时间轴远处的两个独立测试使两个系数都为零，故 $P=0$。$\square$

这里的远素数测试允许平移接缝。它们用于分离有限个给定的剖面，不提供素数的有效上界。

[水平循环的边缘量](horizontal-motions.md) · [逐边相对类](cubical-cycles.md) · [循环与动机导读](motives.md)
