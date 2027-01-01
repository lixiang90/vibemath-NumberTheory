---
title: "保留标记点的交积与闭环测度"
author: "Codex"
date: "2027-01-01"
abstract: "在有限 Galois 层上把竖直循环细化为标记轨道上的联合测度，保留每个水平分量的整个相对运动函数。构造与闭环剪开位置无关的测度，证明结合律、投影公式和逐地方遗忘映射。"
---

# 保留标记点的交积与闭环测度

把一枚标记点放到一个素位以后，它还可以沿时间方向移动。只记该素数，会把整个闭轨道压成一个点。如果保留相位和 Galois 标签，三位置的零积分关系还能成立吗？

本篇构造一个更细的循环代数。下一篇证明在一个足够大的素位上就能[恢复全部水平运动](prime-recovery.md)，因此前面的三位置关系在这里一般不成立。以下只用有限 Galois 层，在正维紧 Lie 层上单位处还可能有[二阶分布项](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L17358-L17387)，这里不作延拓。

## 一、点上的迹

固定 $G=\operatorname{Gal}(F/\mathbb Q)$，$Z=\mathbb R\times G$，紧方向 Haar 取概率。记 $X_v$ 为这一层的[标记点轨道](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L25734-L25748)，$dx$ 为不变概率，$D_x$ 为 $x$ 的稳定子。在 $p$ 处，$D_x$ 的时间投影为 $(\log p)\mathbb Z$，零时间部分为惯性群。无穷处稳定子为 $\mathbb R\times\langle c_x\rangle$，故 $X_\infty$ 有限。见[标记点与地方](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L26343-L26364)。在单位以外有[点接触测度](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L26273-L26285) $\lambda_x$。

定义作用于光滑紧支撑测试 $P$ 的线性泛函 $L_x$。有限处用
$$
       L_x(P)=\int_{t\ne0}P\,d\lambda_x+
              \int_{t=0,\ g\ne1}(P(0,g)-P(0,1))\,d\lambda_x(0,g).
 \tag{1}
$$
零时间部分在有限群上反演不变，故也可先与反演平均。在无穷处写 $P_1(t,g)=\mathbf1_{g=1}P(t,1)$，置
$$
              L_x(P)=\tau_\infty(P_1)+
                                    \int(P-P_1)\,d\lambda_x .
 \tag{2}
$$
$\tau_\infty$ 取[分地方迹](place-traces.md)的归一化。对只在单位群标签上的测试，非零时间接触在同一无穷轨道上不依赖 $x$，因为共轭保持此标签。故 (2) 在运动单位以外仍为原点接触积分。单位标签整条时间线固定每个无穷点。

有三条性质
$$
 \int_{X_v} L_x(P)\,dx=\tau_v(P),\quad
 L_{z x}(P)=L_x\big(u\mapsto P(zuz^{-1})\big),\quad
 L_x(P^\#)=L_x(P).
 \tag{3}
$$
第一条来自定义及单位以外的平均公式。第二条来自点接触测度的协变性和单位标签的共轭不变性。第三条来自加权反演。$L_x$ 受支撑于 $D_x$。有限处它在每个紧时间窗中是有限复测度，无穷处对单位群标签允许时间分布。

## 二、循环群和固定一点的树

对位置集 $V$，定义
$$
 \mathcal D_{\rm pt}(V)=
     \bigoplus_{\mathbf v:V\to\{\infty,2,3,5,\ldots\}}
            \operatorname{Meas}\left(\prod_{i\in V} X_{\mathbf v(i)}\right)
$$
为有限复 Radon 测度的直和，只取有限多个地方组合。允许不同位置的测度有相关性。空集的空间为 $\mathbb C$。在[地方循环的公式 (2)](place-cycles.md)中作两处替换，得到
$$
 \mathscr Z^r_{\rm pt}(S)=
 \bigoplus_{\substack{V\subset S,\ \mathcal P\ \text{为}\ S\setminus V\ \text{的分划}\\
                              |\mathcal P|=|S|-r}}
        \mathcal D_{\rm pt}(V)\otimes
                      \bigotimes_{B\in\mathcal P} M(B).
 \tag{4}
$$
这里子集可取全体。$M(B)$ 是[小对角的整个平均函数](horizontal-motions.md)，尚未取二位置商。外积在竖直部分取乘积测度，删位置取边缘测度，删最后一个竖直位置取总质量。水平位置的推前不变。

乘若干项仍画块与位置的二部图，按每个竖直位置加一枚标记。先将输入的各竖直测度取外积，固定其中的一组标记点，最后才对这组点积分。连通分量的环数与标记数之和至少为二时结果为零。无标记的树按共同根规则相乘，保留整个 $F$。

设树中有唯一标记 $x$，在位置 $a$。以 $a$ 为根写合并后的 $F_a$，令 $h_a=1$。这一分量的竖直输出为
$$
            (h_i)_{i\ne a}\longmapsto (h_i x)_{i\in B}
             \quad\text{下}\quad F_a(\mathbf h)\prod_{i\ne a}dh_i
                       \ \text{的推前}.
 \tag{5}
$$
质量为 $m_a$。沿枝条逐次应用 (5) 与一次处理整棵树相同，因为相对运动换到根坐标保持 Haar 测度。例如给位于 $j$ 的 $x$ 乘一条 $G_{ij}(P)$，另一端的分布是 $h\mapsto h x$ 下 $P(h)dh$ 的推前。交换两端须用 $P^\#$。

## 三、沿环记录每一个点

一个无标记单环，先把所有树枝合并到相应的环块中。环的位置按
$$
             a_0,\ a_1,\ldots,a_{m-1},\ a_m=a_0
$$
编号。沿途第 $i$ 个块以 $a_i$ 为根，$h_i$ 为 $a_{i-1}$ 相对 $a_i$ 的运动。其余位置以同一个根记为 $\mathbf z_i$，该块的函数为 $F_i(h_i,\mathbf z_i)$。若树枝挂在相邻两块的共有位置，可先并入任一侧，因为两侧都使用同一标记点作 (5)。

在地方 $v$ 取 $x\in X_v$，令
$$
 \begin{aligned}
 u&=h_1\cdots h_m,\qquad
 h_1=u(h_2\cdots h_m)^{-1},\\
 x_m&=x_0=x,\qquad
 x_i=h_{i+1}\cdots h_m x\quad(1\le i<m).
 \end{aligned}
$$
各额外位置取点 $\mathbf z_i x_i$。对连续观察函数 $\Psi$ 定义
$$
 \int\Psi\,d\Lambda_v=
 \int_{X_v} L_x\!\left(
       u\longmapsto\int
            \prod_{i=1}^m F_i(h_i,\mathbf z_i)\,
                \Psi\big((x_i),(\mathbf z_i x_i)\big)\,
                 dh_2\cdots dh_m\prod_i d\mathbf z_i
                 \right)dx .
 \tag{6}
$$
输出为 $\sum_v\Lambda_v$。允许 $m=1$，即同一水平块中两个位置被识别。公式只保留每个位置一次。运动 $u$ 固定 $x$，故沿环走完确实回到出发点。

**引理 1。** (6) 给出有限多个地方上的有限复测度，独立于起点和走向。总质量为
$$
              \tau_v(P_1*\cdots*P_m),\qquad
               P_i(h_i)=\int F_i(h_i,\mathbf z_i)d\mathbf z_i .
 \tag{7}
$$

**证明。** 测试的时间范围紧。有限位只有有界范围内的素数幂和有限多个分歧素数需要考虑。式 (1) 在这范围内为有限测度，积分直接给推前。无穷位所有点成有限集，时间移动不改变点，内层积分随 $u$ 的时间变量光滑紧支撑，对每个点组的指示函数都可施 (2)。于是输出仍为有限测度。取 $\Psi=1$，按 Haar 换元和 (3) 即得 (7)。

把起点由 $a_m$ 改成 $a_{m-1}$。先固定 $h_m$，代入
$$
                       x'=h_m x,\qquad u'=h_m u h_m^{-1}.
$$
不变概率和 (3) 保持这对积分。现在固定 $u',h_2,\ldots,h_{m-1}$，改用
$$
            h_1=h_m^{-1}u'(h_2\cdots h_{m-1})^{-1}
$$
替代 $h_m$，这是保 Haar 的换元。原有点组及每个块函数均未变，得到在新起点的公式。反向时对每一块换根，函数多出 $R(h_i)$，额外运动改为 $\mathbf z_i h_i^{-1}$。各倍率相乘为 $R(u)$，各个逆运动沿相反次序相乘为 $u^{-1}$。由 $L_x(P^\#)=L_x(P)$ 恰好抵消。更具体地，固定 $u$ 的乘积约束上可自由选择除任意一条以外的全部 $h_i$ 并取 Haar 测度，因为解出不同的一条只涉及左右平移和反演。这也证明反向换元没有额外行列式。

无穷位单位群标签上的部分需要单独核对换元。可先固定 $u=(t,1)$，上述共轭不改变 $t$，$u$ 固定所有无穷点。换元是关于 $t$ 的光滑紧支撑内积分之间逐点的等式，随后才施加 (2) 的时间分布。反向时同样先得到带 $R(u)$ 的光滑函数等式，再用加权反演。故没有对一般连续函数求导。$\square$

## 四、交积和遗忘

**定理 2。** 上述规则使 (4) 成为有单位的交换分次代数，分别与外积、投影公式、插入位置和识别位置相容。对每组竖直测度取各地方组合的总质量，对每个水平块取一、二位置边缘量，给出满射
$$
                      \mathscr Z_{\rm pt}^*(S)
                               \longrightarrow\mathscr Z_F^*(S)
 \tag{8}
$$
并与上述全部运算交换。

**证明。** 重标号和插入位置显然。先合并任意一棵子树，相对变量的三角换元给同一函数。若它落在环的一段上，按引理 1 把起点移到这一段之外，先将这段各位置作为根坐标的一部分，就是把合并函数代入 (6)。若整环由识别一棵树的两个位置得到，直接得到 $m=1$ 的公式。若已有唯一标记，(5) 的条件积分满足逐步推前的合成律。

一个已算过的有标记树或单环，成为其全部位置上的一份联合测度。再附接树时，按原有点组作条件积分，没有把原本相关的两点当作独立点。若一个后来部分在两个不同位置接上，原图多出一环，先化简的图出现两枚标记，两种计算都给零。若后来部分自身带标记或环，结论相同。这样逐步化简给结合律，并且允许把原位置识别成同一位置。识别两枚竖直标记一律为零，包括两个标记恰好相等时。剩余组合情形就是[交积定理](place-cycles.md)的图计数。

对投影公式，删去只在被推项出现的位置。若该位置竖直，其他因子不使用其坐标，边缘化可先做。若是水平叶位置，(5)、(6) 中对这一变量积分正好给原函数的边缘量。水平单点推为零。以上使用有限测度下的 Fubini 公式，(2) 的时间分布只作用在固定紧集内的光滑函数上，也与额外参数积分交换。

最后 (5) 的总质量及 (7) 恰是地方交积的两条规则。标记点投为其地方，水平函数对二位置的商满射，故 (8) 满且相容。$\square$

这里的联合测度是新循环模型的系数。只对忘掉点以后的一部分循环，我们已经给出[合成切割对象的长度解释](local-slots.md)。整份联合测度还没有被认作合成上同调的局部长度层。

[一个大素位恢复所有运动](prime-recovery.md) · [有限层的下降与动机](marked-motives.md) · [循环与动机导读](motives.md)
