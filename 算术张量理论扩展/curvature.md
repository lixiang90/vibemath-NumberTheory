---
title: "交数的 Hessian 度量何时局部对称"
author: "Codex"
date: "2027-01-01"
abstract: "对每条边允许独立的有限维算子空间。在单位点，一个曲率协变导数等于相邻算子复合再投影的平方范数损失的一半。由此分类所有局部对称情形，并从三条边上的度量读出单一谱块的重数。"
---

# 交数的 Hessian 度量何时局部对称

考虑三个因子。沿 $1\to2$ 和 $2\to3$ 各给一个范数为一的对应 $A,B$。复合 $BA$ 可能变小，也可能落到我们允许的 $1\to3$ 对应空间之外。本文证明，这两个损失的和就是一个曲率导数的两倍。特别地，**只有一条路径而没有第三条边**，就足以破坏局部对称性。

结果适用于[算术张量曲线的图类](graph-ring.md)，也可作为独立的实微分几何定理阅读。需要的输入仅是下节的多项式。本文的联络作用于除子参数空间。第 IX 篇在曲线上构造的[对数联络](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L3265-L3379)作用于系数丛，两者的底空间不同。

## 一、参数和交数

在每个顶点取复 Hilbert 空间 $H_i$ 和反酉 $J_i$，$J_i^2=-1$。称复线性且与 $J_i,J_j$ 相容的算子为四元数线性。写
$$
 \tau(T)=\tfrac12\operatorname{Re}\operatorname{Tr}_{\mathbb C}T,\qquad
 (A,B)=\tau(A^*B),\qquad |A|^2=(A,A).
$$
这里 $|A|$ 是四元数 Hilbert–Schmidt 范数，一条四元数线上的单位投影范数为一。

固定 $n$ 个实坐标 $d_i$。对每条无向边各选一个有限维实线性空间 $W_{ij}$，由从 $H_i$ 至 $H_j$ 的四元数线性 Hilbert–Schmidt 算子组成。规定 $W_{ji}=W_{ij}^*$，缺边的空间为零。参数 $X_{ij}\in W_{ij}$，$X_{ji}=X_{ij}^*$。所有对角坐标和不同无向边的参数**分别独立**。写 $\Pi_{ij}$ 为相应实正交投影。取[图交数公式](cycle-volume.md)中的 $A_{ij}=-X_{ij}$。在迹类情形它等于除子的最高次幂除以 $n!$ 再积分。明确地，$V(d,X)$ 是下列各项按顶点不交、覆盖全部顶点的方式相乘再求和的结果。

| 顶点组成 | 一项的权 |
|---|---|
| 单点 $i$ | $d_i$ |
| 无向边 $ij$ | $-\lvert X_{ij}\rvert^2$ |
| 长度 $l\ge3$ 的无向简单环 $i_1,\ldots,i_l$ | $2(-1)^{l-1}\tau(X_{i_li_1}\cdots X_{i_1i_2})$ |

不必指定环的起点或方向。每个无向环只用一次。长度至少二的乘积是迹类，故右侧也定义在所列 Hilbert–Schmidt 参数上。

令 $o=(1,\ldots,1;0)$，$\Omega$ 为 $\{V>0\}$ 中含 $o$ 的连通分支，置
$$
 F=-\log V,\qquad g=D^2F,\qquad C=D^3 F.
 \tag{1}
$$
$D$ 是参数空间的平直微分。$g$ 在 $o$ 附近正定。先只在这个邻域讨论 Levi-Civita 联络 $\nabla$。记 $e_i$ 为第 $i$ 个对角坐标向量，$x_{ij}(A)$ 为仅边 $ij$ 有分量 $A$ 的向量。取约定
$$
 R(u,v)w=\nabla_u\nabla_vw-\nabla_v\nabla_uw-\nabla_{[u,v]}w,\qquad
 R(u,v,w,z)=g(R(u,v)w,z).
$$

## 二、一个四阶计算

**定理 1。** 取三个不同顶点 $i,j,k$，令 $x=x_{ij}(A)$，$y=x_{jk}(B)$。在 $o$ 有
$$
 \boxed{\displaystyle
 2(\nabla_xR)(x,y,y,e_i)
    =|A|^2|B|^2-|\Pi_{ik}(BA)|^2=:\delta(A,B)\ge0 .}
 \tag{2}
$$
特别地，测试式只需要两条相邻边和它们之间所有准许的复合方向。$|A|=1$ 时 $g(x,x)=2$，公式中的 $x$ 没有再作黎曼单位化。

**证明。** 在每一点定义交换乘法 $u\circ v$，使
$$
 g(u\circ v,w)=-\tfrac12 C(u,v,w).
$$
常向量场满足 $\nabla_uv=-u\circ v$。令 $L_u v=u\circ v$。由 $\Gamma_u=\tfrac12g^{-1}D_u g$ 微分得
$D_u\Gamma_v-D_v\Gamma_u=-2[\Gamma_u,\Gamma_v]$，故 $R(u,v)=-[L_u,L_v]$。于是
$$
 R(u,v,w,z)=g(u\circ w,v\circ z)-g(v\circ w,u\circ z).
 \tag{3}
$$
再写 $P=\nabla C$，把微分的方向放在第一位。对常向量，
$$
\begin{aligned}
 P(u,v,w,z)=D^4F(u,v,w,z)-2\big(&g(u\circ v,w\circ z)\\
 &+g(u\circ w,v\circ z)+g(u\circ z,v\circ w)\big).
\end{aligned}
 \tag{4}
$$
所以 $P$ 全对称。协变微分乘法时有 $g((\nabla_u\circ)(v,w),z)=-P(u,v,w,z)/2$。

现在只在 $o$ 计算。设 $s_i=d_i-1$。二次项和三次项分别为
$$
\begin{aligned}
 F_2&=\tfrac12\sum_i s_i^2+\sum_{i<j}|X_{ij}|^2,\\
 F_3&=-\tfrac13\sum_i s_i^3-\sum_{i<j}(s_i+s_j)|X_{ij}|^2
       -2\sum_{i<j<k}\tau(X_{ki}X_{jk}X_{ij}).
\end{aligned}
$$
这是先提出 $\prod d_i$ 再展开对数的结果。各坐标空间正交。对角上的度量是通常点积，边上的度量是 $2(\ ,\ )$。由三次项，对 $h=\sum h_i e_i$ 有
$$
\begin{aligned}
 h\circ e_i &=h_i e_i,\qquad
 h\circ x=\tfrac{h_i+h_j}{2}x,\\
 x\circ x&=|A|^2(e_i+e_j),\qquad
 x\circ y=\tfrac12 x_{ik}\big(\Pi_{ik}(BA)\big).
\end{aligned}
 \tag{5}
$$
最后一式是把三角项对第三条边作微分。方向被限制在 $W_{ik}$，所以必须投影。

若 $P$ 的一个变量是对角方向，则在 $o$ 消失。事实上，变换
$$
 d_l\longmapsto e^{th_l}d_l,\qquad
 X_{lm}\longmapsto e^{t(h_l+h_m)/2}X_{lm}
$$
把 $F$ 改变一个常数，因而保持 $g,C$。它沿 $o$ 的轨道速度为 $h$（在零时刻），搬运常向量 $v$ 的普通导数为 $h\circ v$，恰与联络项抵消。沿轨道微分 $C$ 即得 $P(h,\cdot,\cdot,\cdot)=0$。其余位置由对称性得到。

在平面 $o+s x+t y$ 上，$V=1-s^2|A|^2-t^2|B|^2$。故 $D^4F(x,x,y,y)=4|A|^2|B|^2$。把 (5) 代进 (4) 得
$$
 P(x,x,y,y)=2\delta(A,B).
 \tag{6}
$$
对 (3) 作协变微分。含对角变量的 $P$ 都消失，剩下
$$
 (\nabla_xR)(x,y,y,h)=
 \tfrac12\{P(x,y,y,x\circ h)-P(x,x,y,y\circ h)\}
 =\tfrac{h_i-h_k}{2}\delta(A,B).
$$
取 $h=e_i$ 即为 (2)。非负性由
$|\Pi_{ik}(BA)|\le|BA|\le\|B\|_{\rm op}|A|\le|B||A|$
得到。证毕。

这一计算区分了三次张量平行和曲率平行。一般 Hessian 度量中，前一个条件较强。式 (2) 直接用后一个条件作必要性检验。关于平行三次张量与 Jordan 代数的经典联系，见 [Hildebrand](https://arxiv.org/abs/1303.7366)。

## 三、局部对称的分类

**定理 2。** 对第一节给定的独立参数空间，下列条件等价。

1. $g$ 在 $o$ 的一个邻域局部对称。
2. $(\nabla R)_o=0$。
3. 每个有向两步路径、每对边参数都有 $\delta(A,B)=0$。
4. 删掉零空间的边后，每个连通分支满足下列分类。

| 分支 | 允许的空间 | 体积因子 |
|---|---|---|
| 一个点 | 只有对角 | $d_i$ |
| 两个点 | 任意有限维实边空间 | $d_id_j-\lvert X_{ij}\rvert^2$ |
| $r\ge3$ 个点 | 完全图。每个顶点选一条四元数线，所有边在这两条线之间作用，在正交补上为零。适当选单位基后，各条边都取同一个 $\mathbb F=\mathbb R,\mathbb C$ 或 $\mathbb H$ 的全部元素 | $r$ 阶 $\mathbb F$ 厄米矩阵的行列式 |

最后一行的行列式在 $\mathbb H$ 上指 Moore 行列式。条件成立时，整个 $\Omega$ 上的 $g$ 均正定且局部对称。

**证明。** $1\Rightarrow2\Rightarrow3$ 已知。现设 3。任取两条相邻非零边，把 $A,B$ 各归一化至范数一。由 (2) 的等号，$BA\in W_{ik}$ 且 $|BA|=1$。因此 $ik$ 也是边。连通分支必为完全图。

算子 $B^*B$ 的四元数迹为一，最大特征值必须为一。故它是到一条四元数线的正交投影。$|BA|=|A|$ 迫使 $A$ 的像就是这条线。所有非零的 $A,B$ 都可以独立选择。固定一条入边上的非零算子后，所有出边算子（先排除逆向原边）都具有这个初始线。再固定其中一条出边并倒转方向，得到所有入边共同的像线。此论证在度数二时也适用。于是每个顶点有一条公共线，且每条边在源线的正交补上为零。

选取各线上的单位基后，$W_{ij}$ 是 $\mathbb H$ 的实子空间，$W_{ji}=\overline{W_{ij}}$，且
$$
 W_{jk}W_{ij}\subseteq W_{ik}\qquad(i,j,k\text{ 两两不同}).
 \tag{7}
$$
固定基点 1。沿 $1j$ 任选一个单位元素把基点的单位基送过去，于是一切 $W_{1j},W_{j1}$ 都含 1。经过基点复合得每条边都含 1。在任一三角形，用 1 复合就得到同一源的两个空间相等，同一终点的两个空间也相等。故全图各有向空间相同，记为 $\mathbb F$。它由 (7) 对乘法封闭。若只含实数即为 $\mathbb R$。若虚部恰有一个独立方向则为一份 $\mathbb C$。有两个独立虚方向时把它们正交化并相乘就得到第三个方向，故为 $\mathbb H$。

最后验证 $4\Rightarrow1$。体积在分支间相乘。在大分支上构造矩阵 $M$，$M_{ii}=d_i,\ M_{ji}=X_{ij}$，用公共线上的坐标表示。复数和实数情形按排列分环，两个相反方向合并给两倍实部。四元数情形也可直接由
$$
 \log\det_{\mathbb H}(1+T)=
   \sum_{l\ge1}\frac{(-1)^{l-1}}{l}\tau(T^l)
$$
在零附近求得。具体做法是把第 $i$ 行乘变量 $z_i$，取 $\det_{\mathbb H}(1+\operatorname{diag}(z_i)M)$ 的 $z_1\cdots z_r$ 系数。对正 $z_i$ 用相似的厄米矩阵 $\operatorname{diag}(\sqrt{z_i})M\operatorname{diag}(\sqrt{z_i})$ 解释这个式子。其复表示行列式的常数项一的平方根给出上式，对每个 $z_i$ 至多一次，可由固定其余正小变量后对这一条四元数线取 Schur 补看出。最高项系数由所有 $z_i=z$ 的最高次项给出。对数中保留无重复顶点的项，$l$ 抵消起点数，再取指数得到第一节的无交环展开。因此体积等于 Moore 行列式。亦可对照[四元数行列式的排列公式，§3.3](https://arxiv.org/abs/math/0208146)。

正定厄米锥是含单位的分支。合同变换 $M\mapsto U^* M U$ 传递且只将势增加常数，在单位点的度量为 $\operatorname{Re}\operatorname{tr}_{\mathbb F}(uv)$，其中四元数取实迹。求逆映射保持度量且在单位点的微分为负恒等，可由 $g_M(u,v)=\operatorname{Re}\operatorname{tr}_{\mathbb F}(M^{-1}uM^{-1}v)$ 直接验证。两点分支令 $s=(d_i+d_j)/2,\ t=(d_i-d_j)/2$，即 Lorentz 锥 $s>\sqrt{t^2+|X|^2}$。写作正径向倍数 $e^u$ 乘双曲面上点，度量为 $2du^2$ 加双曲度量的两倍。一点分支用 $\log d_i$ 变为实直线。这些空间的乘积局部对称。证毕。

## 四、从曲率反求谱重数

取[图对应代数](two-profiles.md)中的一个共轭轨道。只考虑与 $J$ 相容的实算子。记 $m=\dim_{\mathbb C}M_b$。由重数空间上的实结构或四元数结构，得到下表。$q$ 是该实矩阵代数中一个最小正交投影 $p$ 在整个调和空间上的四元数秩。

| 谱轨道 | 实算子代数 | $q$ |
|---|---|---:|
| 两个不同的块 $b,\bar b$ | $M_{d_\rho}(\mathbb C)$ | $m$ |
| 实型自共轭块 | $M_{d_\rho}(\mathbb R)$ | $m/2$ |
| 四元数型自共轭块 | $M_{d_\rho/2}(\mathbb H)$ | $m$ |

第一行的投影在两边各有 $m$ 个复维数。第二行在重数空间上有反酉平方 $-1$，故 $m$ 偶。第三行必须同时取一对复坐标。三行都用复秩除以二得到 $q$。

在三个顶点间每条边允许同一角代数 $p\mathcal B_{\mathbb R}p$，其中 $\mathcal B_{\mathbb R}$ 指与 $J$ 交换的部分。取 $A=B=p/\sqrt q$，或者取角代数中任意两个单位范数的元素。四元数线性算子的范数含有重数，复合的平方范数为 $1/q$，第三边保留全部复合。因此
$$
 (\nabla_xR)(x,y,y,e_i)=\tfrac12(1-1/q).
 \tag{8}
$$
这也给出不预知 $q$ 的读法。任选角代数中的非零方向，用 $o$ 处度量将两方向的长度调为 $\sqrt2$。记左边为 $b$，则 $q=(1-2b)^{-1}$。本法需要先指定一个最小角及其类型。没有从有限个未知精度的素数和中分离这个角的过程。

**例。** 单个四元数秩一投影给出的读数是零。两个正交的此类投影 $p_1,p_2$，若各边只许取 $\mathbb R(p_1+p_2)$，则读数变成 $1/4$。这时限制体积为
$$
 d_1d_2d_3-d_1z^2-d_2y^2-d_3x^2+\sqrt2\,xyz,
$$
其中 $x,y,z$ 是归一化后 $12,13,23$ 三边的实参数。若各边只许取 $\mathbb R p_1$，最后系数为 2，锥成为正定实对称矩阵锥。两者在 $o$ 处的度量相同。区别最早在三角形的交数中出现。

## 五、小曲率导数迫使边空间接近对称模型

对非零子空间 $U,V$ 写
$$
 d(U,V)=\max\left\{\sup_{u\in U,\,|u|=1}\operatorname{dist}(u,V),\
                 \sup_{v\in V,\,|v|=1}\operatorname{dist}(v,U)\right\}.
$$
以下界与顶点数和原 Hilbert 空间的维数无关。

**定理 3。** 设连通分支至少有三个顶点。在所有有向两步路径上，对每对单位边算子均有 $\delta(A,B)\le\epsilon\le1/1024$。则该分支是完全图，各边维数相同且属于 $\{1,2,4\}$。可在原各 $H_i$ 内选出定理 2 的精确对称模型 $W^0_{ij}$，使
$$
 d(W_{ij},W^0_{ij})\le\sqrt{12\epsilon}+4\eta,\qquad
 \eta=\frac{\sqrt\epsilon+6\epsilon}{1-12\epsilon}.
 \tag{9}
$$
若原来各边都属于同一图对应代数的 $J$ 相容部分，模型也可取在这个代数内。

**证明。** 固定单位 $B$，映射 $A\mapsto\Pi_{ik}(BA)$ 有下界 $\sqrt{1-\epsilon}$。这给出第三边并比较维数，反向用 $B^*$ 得相等。由连通性得到完全图和共同维数。

在顶点 $j$，对所有入边单位算子记录 $S=AA^*$，对出边取逆向后同样记录。它们为正，$\tau(S)=1$。来自不同邻点的两个记录 $S,T$ 满足
$$
 \tau(ST)\ge1-\epsilon,\qquad
 |S-T|^2\le2\epsilon,\qquad
 |S|\ge1-\epsilon .
$$
这些式子由 $|BA|^2=\tau(AA^* B^*B)$、迹 Cauchy–Schwarz 和 $|S|,|T|\le1$ 得出。同一邻点的两个记录可借另一邻点中转，故任意两记录的距离至多 $2\sqrt{2\epsilon}$。固定一份记录 $S_0$。其最大特征值至少 $1-\epsilon$，因为同另一邻点记录的配对不超过这个特征值。取相应四元数线投影 $P_j$。其余特征值之和至多 $\epsilon$，故 $|S_0-P_j|\le\sqrt2\epsilon$。于是
$$
 1-\tau(P_j S)
 =\tfrac12(1-|S|^2+|S-P_j|^2)
 \le\epsilon+(2+\sqrt{\epsilon})^2\epsilon\le6\epsilon.
$$
两端截取 $A\mapsto P_j A P_i$，由左右丢掉的平方范数各至多 $6\epsilon$，总损失至多 $12\epsilon$。记截取后的空间为 $U_{ij}$，它与 $W_{ij}$ 同维，且二者距离至多 $\sqrt{12\epsilon}$。这里使用一个初等事实，等维有限空间间的正交投影与逆向投影互为伴随，最小奇异值相同，所以两个方向的距离相等。

给公共线选单位基，把 $U_{ij}$ 看成 $\mathbb H$ 的实子空间。任取单位 $a\in U_{ij}, b\in U_{jk}$。可选单位原像方向 $A,B$，使截取后分别为 $\alpha a,\beta b$，$\alpha,\beta\ge\sqrt{1-12\epsilon}$。因
$$
 |P_k B(1-P_j)A P_i|\le6\epsilon,\qquad
 |BA-\Pi_{ik}(BA)|\le\sqrt\epsilon ,
$$
先截取复合再除以 $\alpha\beta$ 得
$$
 \operatorname{dist}(ba,U_{ik})\le\eta .
 \tag{10}
$$
第一条估计使用两侧被扔掉的 Hilbert–Schmidt 范数之积。

如定理 2 选基，使所有 $U_{1j}$ 都含 1。它们在共轭下不变。用 $i\to1\to j$ 得其余 $U_{ij}$ 距元素 1 至多 $\eta$，从而各含一个距 1 至多 $2\eta$ 的单位元素。对 $1\to i\to j$ 使用这个元素和 (10)，有 $d(U_{1i},U_{1j})\le3\eta$。在同一路径上改用 $1\in U_{1i}$ 和任意第二边元素，则 $d(U_{ij},U_{1j})\le\eta$。所以所有 $U_{ij}$ 距 $U=U_{12}$ 至多 $4\eta$。这里可用等维空间距离等于两正交投影之差的算子范数，或逐次正交投影后用三角不等式。

对 $U$ 内单位 $a,b$，沿 $1\to2\to3$，把 $b$ 换成 $U_{23}$ 中距其至多 $8\eta$ 的单位元素。式 (10) 给
$\operatorname{dist}(ba,U)\le8\eta+\eta+3\eta=12\eta<1$。
若 $\dim U=3$，则其中可取相互正交的两个单位纯虚四元数，乘积垂直于 $U$，矛盾。余下的维数为 $1,2,4$。含 1 的这些空间都是子代数。以 $U$ 作每条边的模型，得到 (9)。

最后，若原边在图对应代数内，$P_j$ 是其中正紧算子的孤立非零谱投影，故仍在其中。选取 $1j$ 上截取后的单位元素，就是用这个代数中的部分等距把第一条线送到第 $j$ 条线。把 $U_{12}$ 搬回第一条线，再搬到任意两条线之间，只用乘法和伴随。故所得精确模型也在原代数内。证毕。

式 (9) 假设每对单位方向的导数都小。有限抽样不足以保证这个一致假设。常数只是从上述证明读出的充分值。

[对应的 Shimura 数据与限制](shimura.md) · [独立计算](checks.md) · [研究导读](overview.md)
