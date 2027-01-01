---
title: "不使用轨道假设的曲面周期直线检验"
author: "Codex"
date: "2027-01-01"
abstract: "由一动机的解析子群定理，证明多穿孔曲面的二次比较在代数系数下不保留任何一条代数直线。计算任一 Betti 向量在路径商上能读出的线性无关坐标数。"
---

# 不使用轨道假设的曲面周期直线检验

[九十六维群的有理曲面](period-rational-surface.md)给出了一类有三层上同调的例子。不接受复周期的轨道假设时，还能得到什么？本篇证明它们的二次上同调满足[直线与单向量检验](period-vector.md)，甚至可以把 Betti 系数从 $\mathbf Q$ 放大为 $k=\overline{\mathbf Q}$。这不涉及全体张量幂。

## 一、线性问题

取亏格 $g\ge2$ 的光滑射影曲线 $C/k$，$J$ 为其 Jacobian。只要求
$$
          \operatorname{End}^0_k(J)=\mathbf Q .
 \tag{1}
$$
写 $H=H_1(C)$，$d=2g$，选点 $p$ 和不同于 $p$ 的有限个互异点 $q_i$。置 $a_i=q_i-p\in J(k)$。仍记 $B$ 为[多穿孔曲面](period-rational-surface.md)的 $H^2(X)(2)$，其相对短列是
$$
 0\longrightarrow K\longrightarrow B\longrightarrow\bigoplus_i R_i
                   \longrightarrow0,\qquad
 K=(H\otimes H)/\mathbf Q(1)\Omega,\quad R_i=H_1(C,\{p,q_i\}).
 \tag{2}
$$
$R_i$ 是 $H$ 对 $\mathbf1$ 的扩张。这里同样可取[图配置](period-graphs.md)中单条边的二次上同调，两个端点相同的情形将 $R_i$ 换成 $H$。

对任一对象 $M$ 和 $v\in M_B\otimes k$，令
$$
 \delta_M(v)=\dim_k\langle P_M^{-1}v\text{ 的各个坐标}\rangle_k .
$$
de Rham 基在 $k$ 上选择。该数不随选基和 Tate 扭转改变，对 $k$ 上子对象用适配基计算不变，取商时不会增加。非零向量 $\delta=1$ 恰指它张成的直线在逆比较下也是一条在 $k$ 上有定义的直线。

**定理 1。** 若所有 $a_i$ 非挠，则每个 $0\ne v\in B_B\otimes k$ 都有 $\delta_B(v)\ge2$。这对同端点的 $B_{pp}$ 也成立，无需点类条件。特别地，任意 Tate 扭转上均无非零有理 de Rham–Betti 向量。

**定理 2。** 若 $a_i$ 在 $J(k)\otimes\mathbf Q$ 中线性无关，将 $v$ 在 (2) 右端的投影写成
$$
       w=(h_i+\alpha_i e_i)_i .
$$
$e_i$ 是商生成元的一份有理 Betti 提升，$h_i\in H_B\otimes k$，$\alpha_i\in k$。记 $I=\{i:\alpha_i\ne0\}$，$b=\dim_k\langle h_i:i\notin I\rangle$。则
$$
      \delta_B(v)\ \ge\ \delta_{\oplus R_i}(w)
          = \mathbf1_{I\ne\varnothing}+d(|I|+b).
 \tag{3}
$$
特别当 $g=3$ 且三个共轭点的系数均非零，右端为十九。一个非零点分量已经给出七。这里计算的是线性无关坐标的个数。

## 二、一次周期的一组独立坐标

以下使用 [Huber–Wüstholz，Theorem 9.7](https://home.mathematik.uni-freiburg.de/arithgeom/preprints/huber-einsmotive.pdf#page=94) 的一动机解析子群定理。对一动机及其有理 Betti 向量 $u$，有一个包含 $u$ 的子一动机，使在 $u$ 上周期为零的 de Rham 线性形式恰为在该子对象上为零的形式。对阿贝尔簇的版本亦可参看 [Kreutz–Shen–Vial，第五节](https://arxiv.org/pdf/2206.08618#page=16)。

取 $H$ 的有理 Betti 基 $f_1,\ldots,f_d$，写 $U=P_H^{-1}$。在每个 $R_i$ 的 de Rham 端选商生成元的代数提升，令 $\lambda_i\in\mathbf C^d$ 为 $P_{R_i}^{-1}e_i$ 减去此提升所得的 $H$ 坐标。断言
$$
            1,\quad U_{ab}\ (1\le a,b\le d),\quad
                         \lambda_{ij}\ (1\le j\le d)
 \tag{4}
$$
在 $k$ 上全部线性无关，此处 $\lambda$ 遍历所有独立的 $a_i$ 所对应的列。

**证明。** 先把所有 $R_i$ 按单位商取纤维积 $R$，再取 $M=R\oplus H^d$。令 $u$ 在第一项为 $(e_i)_i$，在后面为 $(f_j)_j$。这是一个有理 Betti 向量。(4) 正是其全部逆比较坐标。若只需检验 $U$，可用 $R=\mathbf1$。

设子一动机 $N\subset M$ 含 $u$。它映满单位顶商。令 $W=N\cap H^{s+d}$，其中 $s$ 是所用点数。若 $W$ 为真子对象，由 (1)，$H$ 在同源意义下简单且自同态域为 $\mathbf Q$，故有一个非零有理行
$$
       \ell=(r_1,\ldots,r_s,t_1,\ldots,t_d):H^{s+d}\to H
$$
杀掉 $W$。将 $M$ 所给短列沿 $\ell$ 推出，$N/W$ 给出分裂。点扩张的加法意味着 $\sum r_i a_i=0$ 于 $J(k)\otimes\mathbf Q$，故 $r_i=0$。此时 $\ell$ 来自 $M\to H$ 的投影组合。在 $N$ 上它经过 $\mathbf1$，因此为零。作用于 $u$ 得 $\sum t_j f_j=0$，矛盾。于是 $W$ 是全空间且 $N=M$。由解析子群定理得 (4)。$\square$

在第 $i$ 个商上，逆比较的坐标为 $(Uh_i+\alpha_i\lambda_i,\alpha_i)$。每个非零 $\alpha_i$ 给出 $d$ 个独立坐标，因为包含其独有的 $\lambda_i$。其余列在矩阵 $U$ 的每一行恰好贡献 $b$ 个方向，非零顶坐标共同贡献一。由 (4) 得 (3)。若只假设每个 $a_i$ 非挠，则对任一非零投影取单个 $R_i$ 计算即可排除 $\delta=1$。

## 三、剩下的纯张量

还需处理 $v\in K_B\otimes k$。取极化给出的 $\Omega$ 线的自然补，即辛收缩核。它给出了 $K$ 到 $H^{\otimes2}$ 的分裂，两个实现都按相应极化取基。用矩阵 $T$ 表示 $v$ 的张量提升，其逆比较为 $UTU^{\mathsf t}$。设 $v\ne0$ 且 $\delta=1$，则
$$
                      UTU^{\mathsf t}=\lambda S
 \tag{5}
$$
其中 $T,S$ 是非零代数矩阵，$\lambda\in\mathbf C^\times$。

若 $T$ 奇异，(5) 表明 $U$ 将 $\operatorname{im}T$ 送到 $\operatorname{im}S$。取前者的一个非零代数向量和一个杀掉后者的非零代数余向量，得到 $U$ 各项间的非平凡线性关系，违反 (4)。

若 $T$ 可逆，在两套辛基中令 $J_0$ 为标准辛矩阵。极化给 $U^{\mathsf t}J_0 U=\rho J_0$，其中 $\rho\ne0$。因此
$$
                U(TJ_0)U^{-1}=(\lambda/\rho)S J_0 .
$$
取行列式知 $\lambda/\rho\in k$。右乘 $U$ 后又得到关于 $U$ 的代数系数线性方程。由 (4)，这些方程必须对任意矩阵都成立。先代入单位矩阵，再代入全部矩阵单位，得到 $TJ_0$ 为标量矩阵。因此 $T$ 属于辛双向量线，与选取的补相交为零。这证明定理 1。$\square$

还有一个量化改进。若 $T$ 非零且奇异，则 $\delta_K(v)\ge3$。否则写
$$
              UTU^{\mathsf t}=\alpha S_1+\beta S_2
$$
其中 $S_1,S_2$ 是 $k$ 上线性无关矩阵，$\alpha,\beta$ 在 $k$ 上线性无关。取 $k$ 上矩阵束中的一个非零奇异成员，总能取到，因为齐次行列式在代数闭域的射影直线上有零点或恒为零。换基令其为 $S_1$，取非零代数向量 $x\in\ker S_1$。若 $S_2x=0$，则 $U^{\mathsf t}x\in\ker T$，与 (4) 矛盾。否则 $S_2x$ 是 $\operatorname{im}(UT)$ 中非零代数向量。由极化 $U^{-1}$ 为 $U^{\mathsf t}$ 左右乘固定可逆代数矩阵再乘共同标量，故其条目也线性无关。$U^{-1}S_2x\in\operatorname{im}T$ 又给出不可能的代数线性关系。

## 四、应用与限度

对[有理曲面](period-rational-surface.md)，(1) 由 Zywina 的满像推出。任一几何自同态在有限扩域上定义，因而在 $2$ 进实现中交换于满的连通辛相似群。其交换代数是标量，几何自同态代数扩标后忠实作用，故只有有理标量。三个点的独立性已经由共轭和典范除子验证。由此得 (3) 及上述无直线结论。由[图配置直和](period-graphs.md)，任一边对应的分量也可单独使用这些估计。非边的 $H^{\otimes2}$ 本身保留了一条 Tate 线，不能在那里直接使用去掉 $\Omega$ 后的结论。

本篇只使用经典线性周期理论。它不能推出任意高次多项式关系的分类。[单向量归约](period-vector.md)需要对容纳所有张量构造的整个几何族做检验。即便一张给定曲面通过了这里更强的代数系数直线检验，也不由此得到该对象整个张量范畴的 GPC。
