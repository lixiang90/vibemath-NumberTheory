---
title: "由三位置闭合恢复分地方分布与 Artin 局部因子"
author: "Codex"
date: "2027-01-01"
abstract: "对已标记紧群方向的双零质量测试，从动机范畴内的三位置闭合恢复每个地方的完整中心分布。用返回幂次之间的一致性识别趋向单位的素数列，消去点差坐标的未知尺度。在有限 Galois 层恢复各素位的惯性平均、Frobenius 多项式和导子指数。"
---

# 由三位置闭合恢复分地方分布与 Artin 局部因子

[从动机重建地方](intrinsic-places.md)只标记了平凡群型上的时间平移。现在再给一个标记 Lie 层 $G$ 上全部双零质量测试的配对。仍不指出哪个三位置态射对应哪一个水平剖面，不给点差坐标选单位，也不指定哪些素数具有接近单位的返回。

以下的恢复是唯一性与极限公式。它以整个精确的态射和测试族为输入，使用[算术张量曲线 I 的素数窗口定理](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L11488-L11504)。不提供从有限段近似数据估计导子的算法。

## 一、已知的测量与未知的剖面

写 $Z_G=\mathbb R\times G$。给定
$$
 \begin{aligned}
   Q&\in\mathcal D_0(Z_G)=
                  \{Q\in C_c^\infty(Z_G):\mu(Q)=\nu(Q)=0\},\\
   Q_s(t,k)&=Q(t-s,k),\qquad
   \widetilde Q_s=e^{-s/2}Q_s,\qquad
   z\in\operatorname{Hom}(\mathbf1(-2),h^{\otimes3}).
 \end{aligned}
$$
用配对 $B_{21}(\widetilde Q_s)$ 得 $W$ 中的向量。按[地方重建公式 (5) 至 (7)](intrinsic-places.md)逐坐标减去正无穷处的概周期部分，再乘 $e^{s/2}$。所得是可读的函数
$$
                D_{v,z,Q}(s)=c\,\tau_v(P_z*Q_s).
 \tag{1}
$$
这里 $P_z$ 为 $z$ 的三位置水平项在 $12$ 上的剖面。若 $z$ 在更高层上，先将此剖面对标记层的纤维取 Haar 平均。卷积的另一因子来自 $G$，故卷积本身来自这一层。常数 $c\ne0$ 只表示点差坐标的公共倍率，两者均未知。

原公式的证明对当前 $Q$ 仍成立。反向总迹的两质量被消去，中心化时间平移只给频率相位，留下的总迹为概周期函数。固定地方的未中心化局部迹在正无穷处有界，因为正时间切片质量受[时间边缘公式](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L26251-L26259)控制。这不要求 $Q$ 为类函数。

## 二、如何认出趋向单位的素数列

记 $L_p=\log p$。称一个趋向无穷的素数列满足下式，若对每个正整数 $a$、实数 $u$ 及全部 $z,Q$，
$$
       \lim_p \frac{D_{p,z,Q}(aL_p-u)-D_{p,z,Q}(L_p-u)}{L_p}=0 .
 \tag{2}
$$
这是一个只涉及读数的条件。

**引理 1。** 满足 (2) 的素数列存在。对每一条这样的列，
$$
         \lim_p \frac{D_{p,z,Q}(L_p-u)}{L_p}
                                  =c\,(P_z*Q)(u,1).
 \tag{3}
$$

**证明。** 除有限个素位外，在这个固定层上点稳定子为一次返回生成的无限循环群，见[第 I 篇的保留素位推论](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L25790-L25796)。令 $g_p$ 是其第一次返回的紧群分量，确定到共轭。第 $a$ 次返回的中心概率为 $g_p^a$ 所在共轭类的不变概率。对每个固定的测试，支撑有界，所以对充分大的 $p$ 有精确等式
$$
        \frac{D_{p,z,Q}(aL_p-u)}{L_p}
           =c\int_G (P_z*Q)(u,k g_p^a k^{-1})\,dk .
 \tag{4}
$$
由[素数窗口中的 Haar 极限](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L11488-L11504)，可选第一次返回的共轭类趋于单位的素数列。它满足 (2)。

反向，取任一收敛子列 $g_p\to g$。在 $u=0$，函数 $k\mapsto(P_z*Q)(0,k)$ 足以分离共轭类概率。确实，可任给 $P_z$，只要把单对剖面补成三位置相容数据。取 $Q(t,k)=q(t)b(k)$，其中 $q$ 为非零双零质量时间函数。取 $P_z(t,k)=\overline{q(-t)}\,a(k)$，得到正常数乘紧群卷积 $a*b$。这样的卷积张成所有矩阵系数，因而一致稠密。由 (2)、(4)，$g^a$ 和 $g$ 的共轭类概率对每个 $a\ge1$ 相同。紧群中有正整数幂趋于单位，取极限知该概率为单位点质量，故 $g=1$。所有聚点均为一，代回 (4) 得 (3)。$\square$

特别是 (2) 允许在不事先知道哪个 Frobenius 等于单位的情况下选出校准序列。有限群层上也可用“对所有测试，正时间远处的返回幂给出相同的函数”挑出全分裂素数，至多有有限多个例外。

## 三、全部局部分布的唯一恢复

**定理 2。** 上述已标记测试在该层上唯一确定全部分地方分布 $\tau_v$，包括本文采用的单位延拓。它们还确定 $z\mapsto c P_z$。后者与 (3) 的点差坐标同尺度，前者独立于该尺度。

**证明。** 在 (3) 取 $u=0$，右侧给
$$
                   \int c P_z(h^{-1})Q(h)\,dh .
$$
它对所有 $Q\in\mathcal D_0$ 的值决定 $cP_z$。两个答案之差经反演后只能是 $1,R$ 的线性组合，而紧支撑迫使两系数为零。又因为 $P_z$ 可以任取，(1) 在 $s=0$ 给出了
$$
               \tau_v(P*Q)\qquad(P\in\mathcal D,\ Q\in\mathcal D_0)
 \tag{5}
$$
的全部值。这里给定 $P$ 后选 $cP_z=P$，故不需要求出共同倍率。

在 (5) 中使 $P$ 趋向光滑逼近单位，可读出 $\tau_v$ 在 $\mathcal D_0$ 上的值。若尚有两个延拓，它们之差为 $\alpha\mu+\beta\nu$。对有限位，$\tau_p$ 受支撑于 $L_p\mathbb Z\times G$，在两条相邻切片之间选两个独立质量的测试即得 $\alpha=\beta=0$。对无穷位，在固定测试的正向远平移上局部迹为 $O(1)$，在反向远平移上为 $O(e^s)$，$s\to-\infty$。后一界由加权反演得到。这两项增长界分别给 $\beta=0$ 与 $\alpha=0$。因此延拓唯一。

若要实际写出某个非双零质量测试的值，可以先取两个独立质量的测试作补。在有限处把二者放在返回切片之间，值均为零。无穷处把补测试分别移到正负无穷，用刚才两项增长界，解两个质量方程后误差趋零。$\square$

这里所说的全部局部分布是有理地方上的中心分布，还未给各个标记点分别选共轭代表。对每个标记层都给出测试，就可逐层使用定理，恢复相容的分布族。

## 四、有限 Galois 层的算术读数

令 $G=\operatorname{Gal}(F/\mathbb Q)$。记 $r_{p,a}$ 为已恢复分布在时间 $aL_p$ 上的群标签系数，$a\in\mathbb Z$。因时间切片离散，可以把测试支撑限制在单独一片附近。$a>0$ 时，
$$
           r_{p,a}/L_p=\text{惯性陪集 }I\phi^a
                                      \text{ 上均匀概率的共轭平均}.
 \tag{6}
$$
这里用[标记点的 Artin 读数](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L26415-L26428)，$\phi$ 为算术 Frobenius 的提升。故在给定不可约表示 $\rho$ 上可读
$$
         b_a=\frac{1}{L_p}\int_G\chi_\rho(g)\,dr_{p,a}(g)
                   =\operatorname{tr}\big(\rho(\phi)^a\mid V_\rho^I\big).
 \tag{7}
$$
取 $a=|G|$ 就得到 $d_0=\dim V_\rho^I$。由 $e_0=1$ 与
$$
                   k e_k=\sum_{a=1}^k (-1)^{a-1} e_{k-a} b_a
                        \qquad(1\le k\le d_0)
$$
可恢复 $\det(1-X\rho(\phi)\mid V_\rho^I)=\sum_k(-1)^k e_k X^k$。当 $d_0=0$，这个多项式为一。

零时间项也有用。由[曲线第 I 篇的位移公式](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L24826-L24838)、[有限层点接触的比较](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L26238-L26249)、[SAC I 的位移测度](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L2152-L2177)及[单位归一化](place-traces.md)，
$$
 \begin{aligned}
        -\frac{1}{L_p}\int_G\chi_\rho(g)\,dr_{p,0}(g)
          &=\int_{-1}^{\infty}
                          (\dim V_\rho-\dim V_\rho^{I^u})\,du\\
          &=a_p(\rho).
 \end{aligned}
 \tag{8}
$$
$I^u$ 为上编号分歧群，$-1<u\le0$ 取惯性群。式 (8) 用 Artin 导子的上编号公式。直接计算时，对每个 $u$ 取概率 Haar 平均得到不变空间的投影，单位减项给 $\dim V_\rho$。若只读取正时间返回，便没有这个单位修正的信息。未分歧时 (8) 为零，在有野分歧时还包括 $u>0$ 的贡献。

最后，由[无穷处有限层的接触公式](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L17870-L17894)，正时间中心概率为
$$
                \frac{1+e^{-t}}2\delta_1
                        +\frac{1-e^{-t}}2[c_\infty].
$$
因此连复共轭类及其在每个表示上的正负重数也已恢复。这样从三位置闭合得到了有限 Galois 层上全部这些局部读数，且不需要把非中心素位的代表选成某个具体群元素。

[从点差辨认素数](intrinsic-places.md) · [动机的标记自等价](motivic-symmetry.md) · [循环与动机导读](motives.md)
