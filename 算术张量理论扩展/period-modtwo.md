---
title: "满模二像检测 Ceresa 类与一条显式四次曲线"
author: "Codex"
date: "2027-01-01"
abstract: "证明普遍原始 Ceresa 类模二来自有限辛群。满模二像迫使其有理二进类非零。有理标记还给出收缩类非零。应用到 Zywina 的平面四次曲线。"
---

# 满模二像检测 Ceresa 类与一条显式四次曲线

[专门化定理](period-specialize.md)保证某些曲线适用。本篇给出只检查 $J[2]$ 的充分条件，以及一条具体曲线。第一至四节是关于上同调和算术群的推论，不依赖复周期轨道假设。

## 一、主张与格的选择

设 $C/F$ 为数域上光滑射影几何连通曲线，亏格 $g\ge3$。设

$$
 H_2=T_2 J,\qquad L_2=(\Lambda^3 H_2)(-1),\qquad
 M=L_2/(Q\wedge H_2),
$$

$J=\operatorname{Jac} C$，$Q$ 为极化的辛双向量，扭转按极化给出。下标 $2$ 在本篇表示整 $2$ 进格。$M$ 是自由格。取辛基写 $Q=\sum a_i\wedge b_i$，$Q\wedge a_j$、$Q\wedge b_j$ 各有系数为单位且不在其余这些向量中出现的基单项式。这证明原像饱和。特别地，模二时必须先取这个商，不能径直以收缩核替代。

**定理 1。** 若 $\operatorname{Gal}(\bar F/F)$ 在 $J[2]$ 上的像为 $\operatorname{Sp}_{2g}(\mathbf F_2)$，则

1. 无标记的原始 Ceresa 类 $\nu(C)\in H^1(F,M)$ 模二非零，且在 $H^1(F,M_{\mathbf Q_2})$ 中非零。
2. 若 $p\in C(F)$，则 $(2g-2)p-K_C$ 的 Kummer 类 $\kappa$ 在 $H^1(F,H_2\otimes\mathbf Q_2)$ 中也非零。
3. $H_2\otimes\mathbf Q_2$ 的算术闭包为 $\operatorname{GSp}_{2g}$。

因此带点非超椭圆情形满足[补空间定理 2](period-ceresa.md)的全部算术条件。

## 二、模二商的两个不变量计算

记 $D=J[2]$，$\bar M=\Lambda^3D/(Q\wedge D)$，$G=\operatorname{Sp}(D)$。取辛正交分解 $D=P\oplus W$，$\dim P=2$，$\dim W=2h$，$h=g-1\ge2$。在固定 $P$ 的 $\operatorname{Sp}(W)$ 下

$$
 \bar M\simeq
      \Lambda^3 W\ \oplus\
       P\otimes\left(\Lambda^2 W/\mathbf F_2 Q_W\right).
 \tag{1}
$$

确实，$Q\wedge W$ 是从 $\Lambda^2P\otimes W$ 到 $\Lambda^3 W$ 的图，商掉后留下 $\Lambda^3 W$。$Q\wedge P$ 只消去第二项中 $Q_W$ 的部分。

**引理。** $\bar M^{\operatorname{Sp}(W)}=0$。特别 $\bar M^G=0$。

将 $W$ 拆为 $h$ 个辛平面 $P_j$。在平面辛群的直积下，$\Lambda^3 W$ 的每一项有某个因子是标准二维模，故无不变量。$\Lambda^2 W$ 的混合项 $P_i\otimes P_j$ 同样无不变量。剩下的是各 $Q_j$ 张成的平凡模，除以它们的和。设 $\sum d_j Q_j$ 在商中不变。在第 $i,j$ 平面上作辛变换

$$
         a_i\mapsto a_i+a_j,\qquad b_j\mapsto b_j+b_i,
$$

其余基向量不动。差为 $(d_i+d_j)a_j\wedge b_i$，只能在 $d_i=d_j$ 时属于总和线。因此所有 $d_i$ 相等，原类为零。这个论证也包括 $h=2$，仅用置换对称性在这个小维数不够。$\square$

## 三、普遍类下降到有限辛群

用 [Hain–Matsumoto，Proposition 6.5](https://arxiv.org/pdf/math/0306037#page=20)、[Corollary 10.4 与 §10.4](https://arxiv.org/pdf/math/0306037#page=33) 的整系数结论。普遍 $\nu$ 在几何模叠上的限制是自由秩一 $H^1$ 的生成元，模二约化非零。这里只需其不可被二整除，由乘二正合列即得非零。取几何基点，经拓扑与有限系数 étale 比较，把约化类写成闭定向曲面映射类群 $\Gamma_g$ 上的交叉同态 $b:\Gamma_g\to\bar M$。

**命题 2。** 存在非零类
$$
           \eta_g\in H^1(G,\bar M)
$$
使得对每条上述曲线，$\nu(C)\bmod 2$ 都是 $\eta_g$ 沿模二表示的拉回。此项不要求模二像满。

**证明。** 在 $K=\ker(\Gamma_g\to G)$ 上，$b$ 为普通同态，且关于共轭等变。取任一非分离简单闭曲线的 Dehn 扭转 $T$。$T^2\in K$。选一个包含该曲线的带一边界环面，其一次同调模二给出 $P$。在余下带边界的亏格 $g-1$ 曲面上支撑的映射类与 $T$ 交换，在 $W$ 上映满 $\operatorname{Sp}(W)$，可用标准辛基的扭转实现。因此 $b(T^2)$ 被这个群固定，由引理为零。

[Humphries，Proposition 2.1](https://www.cambridge.org/core/journals/glasgow-mathematical-journal/article/normal-closures-of-powers-of-dehn-twists-in-mapping-class-groups/9E76A57F1E58B02A48DA56B010ED62F6) 说明 $K$ 是这种平方的正规闭包。故 $b|_K=0$，从而几何类来自 $G$。该有限群类非零，且其拉回在几何 étale 基本群上仍为原类。

最后在算术模叠上也有到同一 $G$ 的模二表示，因为 $\mathbf F_2^\times$ 平凡。普遍模二类与此有限群类的拉回有相同的几何限制。限制的核来自底域在几何不变量上的 $H^1$，引理说明该不变量为零。因此二者在算术模叠上也相等。沿 $C$ 给出的点拉回即证。$\square$

## 四、非零性与满群

若模二像满，膨胀 $H^1(G,\bar M)\to H^1(F,\bar M)$ 是单射，故 $\nu(C)$ 模二非零。因为 $\bar M^G=0$，$M_{\mathbf Q_2}/M$ 没有非零 Galois 不变量，否则取适当的二次幂倍就有非零二挠不变量。由长正合列，整 $H^1$ 到有理 $H^1$ 单射。这一步排除了只有挠元的可能。

若有 $F$ 有理点 $p$，则 $\kappa$ 模二为零将使 $(2g-2)p-K_C$ 在 $J(F)$ 中可被二除。用 $(g-1)p$ 减一个这样的半点，便得到 Galois 不变的 theta 特征。由 [Riemann–Mumford 对应，Theorem 5.1](https://www-math.mit.edu/~poonen/papers/genus3.pdf#page=9)，这给出 $D$ 上 $G$ 不变的二次加细。$G$ 在非零向量上传递，故该函数在其上为常数。两不同正交非零向量要求此常数是零，配对为一的向量又要求是一，矛盾。$D^G=0$，同一整格论证给出有理非零性。

**奇亏格的捷径。** 当 $g$ 为奇数且有 $p$ 时，收缩满足 $c(Q\wedge a)=(g-1)a$，模二经 $\bar M$ 分解。由 [Hain–Matsumoto，Remark 6.8](https://arxiv.org/pdf/math/0306037#page=22)，模二收缩把 $\nu$ 送到 $\kappa$ 模二。因此上述 theta 论证已经足以得到第一项。偶亏格及无标记情形可使用命题 2。

最后，$\operatorname{Sp}_{2g}(\mathbf F_2)$ 对 $g\ge3$ 是完美群。故算术像的闭交换子群在整辛群中模二满。由 [Landesman–Swaminathan–Tao–Xu，Theorem 1](https://arxiv.org/pdf/1607.04698#page=1)，它等于 $\operatorname{Sp}_{2g}(\mathbf Z_2)$。相似比为分圆字符，像无穷，得到所需 Zariski 闭包。定理 1 证毕。$\square$

此外，[Hain–Matsumoto，Theorems 1、2](https://arxiv.org/pdf/math/0306037#page=3) 的第三条件从而成立，带点时适用带点版本，无标记时适用外作用版本。这个应用只涉及他们所述的几何单值包含。

## 五、一个有方程的例子

取 [Zywina，式 (1.1) 及 Theorem 1.1](https://arxiv.org/pdf/1508.07655#page=1) 的光滑平面四次曲线

$$
 x^3y-x^2y^2+x^2z^2+xy^3-xyz^2-xz^3
       -y^4+y^3z-y^2z^2-yz^3=0
$$

以及 $p=[0:0:1]$。方程直接给出该点。Zywina 的满像定理特别给出所需的满模二像。由定理 1，两个有理 $2$ 进类非零。因此

* **不用 O**，对应的两个动机扩张都不分裂，算术群及 Nori 群的维数均为 $42$。Ceresa 循环在有理等价下非挠，因为其有理 étale Abel–Jacobi 像非零。
* **使用 O**，[配置曲面](period-configuration.md)的二次上同调满足格洛腾迪克周期猜想，超越次数为 $42$。在[原始分离定理](period-primitive.md)的更大联合 O 下，即使加入全部纯周期、一动机和混合 Tate 周期，仍增加 $14$ 个代数独立坐标。

关于该模二类在什么扩域上才会消失，见[六条仿射轨道](period-affine.md)。这里满像来自已有的定理。[复算](period-checks.md)只验证有限维线性代数和小维数的一致性，不把有限个好素点的计数当作全像证明。
