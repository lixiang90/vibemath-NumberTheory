---
title: "两个不同穿孔的二阶路径与三角形拼接"
author: "Codex"
date: "2027-01-01"
abstract: "直接在有理 Nori 相对同调中比较不同端点。确定相邻扩张、约束对称平方上的作用，证明三角形的一边由另两边及其张量积生成。"
---

# 两个不同穿孔的二阶路径与三角形拼接

把[配置曲面](period-configuration.md)的两个穿孔分开。设 $C$ 光滑射影几何连通，亏格 $g\ge2$，$p,q\in C(k)$，$k=\overline{\mathbf Q}$。令 $S=C^2$，
$$
 D_{pq}=(p\times C)\cup\Delta\cup(C\times q),\qquad
 A_{pq}=S-D_{pq},\qquad B_{pq}=H_2(S,D_{pq})=H^2(A_{pq})(2).
$$
这是光滑仿射曲面的一个动机。$p\ne q$ 时边界是二阶路径空间的相对模型，可比较 [Deligne–Goncharov，§§3.3–3.5](https://arxiv.org/pdf/math/0302267#page=29)。本篇直接构造所用箭头，不要求更一般的路径对象识别。

记 $H=H_1(C)$，令 $\Omega$ 为对角基本类的中间分量，$K=(H\otimes H)/\mathbf Q(1)\Omega$。用普通无符号的线性张量对称约定，故
$$
           K=\operatorname{Sym}^2 H\oplus P,\qquad
           P=\Lambda^2H/\mathbf Q(1)Q ,
$$
其中 $Q$ 为辛双向量，$\Omega$ 外积后给 $2Q$。写 $R_{pq}=H_1(C,\{p,q\})$，当 $p=q$ 时即 $H$。下文的范畴生成均约定加入 Tate 线。

## 一、三层和相邻扩张

**命题 1。** 有短列
$$
 0\longrightarrow K\longrightarrow B_{pq}\longrightarrow R_{pq}
       \longrightarrow0 .
 \tag{1}
$$
$p\ne q$ 时 $R_{pq}$ 是 $H$ 对 $\mathbf1$ 的点扩张，取边界 $q-p$ 为生成元。设 $W_{pq}$ 为 (1) 中 $H\subset R_{pq}$ 的原像。则
$$
   \langle W_{pq},R_{pq}\rangle=\langle B_{pp},R_{pq}\rangle .
 \tag{2}
$$
而且 $W_{pq}$ 与 $B_{pp}$ 两个 $H$ 被 $K$ 扩张的类之差，由 $H\otimes R_{pq}$ 沿 $H\otimes H\to K$ 推出给出，差一个由边界方向决定的符号。

**证明。** 三个基本类的像与同端点时相同，故左端为 $K$。为了辨认右端，把边界中的两条坐标线作为子空间 $T$。它们交于一点，$H_1(T)\to H_1(S)$ 同构，且 $H_0(T)\to H_0(D_{pq})$ 同构。因此
$$
 \ker(H_1(D_{pq})\to H_1(S))\simeq H_1(D_{pq},T)
                \simeq H_1(C,\{p,q\}).
$$
第二步来自对角线嵌入对的映射，在 Betti 上用商空间即可核验。由此得 (1)。$p=q$ 时回到原短列。

设 $p\ne q$。把两种边界都嵌到
$$
   D'=\Delta\cup(p\times C)\cup(C\times\{p,q\}).
$$
在 $K$ 上两种映射均为恒等，因为添入的平行坐标曲线没有增加基本类的像。在 $H_1(D')$ 中，来自三条曲线的核向量分别是对角线上的 $a$ 减去竖线的 $a$ 和相应横线的 $a$。差正是两条平行横线上互为相反的 $a$。这些底层同调向量可以在 $H_1(D')$ 中逐分支辨认，各分支的 $H_1$ 直和注入，因为交只有有限点。

取 $H_2(S,D')$ 的相对短列，沿上述两个 $H$ 映射分别拉回就是 $W_{pq}$ 和 $B_{pp}$。沿差拉回给出 Baer 差。另一方面从 $(S,C\times\{p,q\})$ 到 $(S,D')$ 的映射在 Künneth 项 $H\otimes R_{pq}$ 上，边界正是这个差，至多有共同符号。在核上是 $H\otimes H\to K$。推出和拉回的泛性质给出所称的差公式，故有 (2)。$\square$

## 二、对称项已经确定

**命题 2。** 存在动机映射
$$
                 B_{pq}\longrightarrow\operatorname{Sym}^2 R_{pq}
 \tag{3}
$$
在 $K$ 上为自然对称投影，再包含进目标。于是固定 (2) 的所有对象之后，群在 $B_{pq}$ 上的新核至多是向量群 $P$，维数 $g(2g-1)-1$。

**证明。** 写 $I=\{p,q\}$，$T'=I\times C\cup C\times I$。先有 $H_2(S,T')=R_{pq}\otimes R_{pq}$，因为 $H_0(C,I)=0$。将对角线也并入，三元组正合列含有
$$
 H_2(C,I)\longrightarrow R_{pq}\otimes R_{pq}
 \longrightarrow H_2(S,T'\cup\Delta)
 \longrightarrow H_1(C,I).
$$
第一箭头的像为 $\Omega$ 的线。交换两坐标在对角线上为恒等，在左边的张量平方上为**负的交换**。故中间相对同调的负特征空间由前一箭头自然识别为 $\operatorname{Sym}^2 R_{pq}$。由 $D_{pq}\subset T'\cup\Delta$ 诱导映射，再取负特征投影即得 (3)。

固定 $W_{pq}$ 和 $R_{pq}$ 后，一个剩余作用减去恒等在 $W_{pq}$ 上为零，像在 $K$ 中，只能从顶商 $\mathbf1$ 平移到 $K$。由 (3) 其对称部分也为零。$\square$

## 三、三角形的一边

**定理 3。** 对三个互异端点 $p,q,r$，
$$
        B_{pr}\in\langle B_{pq},B_{qr}\rangle .
 \tag{4}
$$
交换坐标还给出 $B_{pq}\simeq B_{qp}$。因而任一有限连通图的边若标记为不同端点之间的这些对象，其张量范畴就包含所有端点对的对象，包括同端点对象。

**证明。** 取 $I=\{p,q\}$、$J=\{q,r\}$，在 $S$ 内用共同边界
$$
             D''=(I\times C)\cup(C\times J)\cup\Delta .
$$
三个两端对象均映入 $H_2(S,D'')$，且在 $K$ 上同构到同一份像，因为支集的二次同调仍由分支基本类生成。另有 $R_{pq}\otimes R_{qr}=H_2(S,I\times C\cup C\times J)$ 映入。断言 $B_{pr}$ 单射且像落在前两边和这一张量积的像之和中。只需在 Betti 同调中检验这些动机映射的核与像。

对端点 $a,b$，取一条从 $a$ 到 $b$ 的路径 $\gamma$，映三角形
$$
          (s,t)\longmapsto(\gamma(s),\gamma(t)),\qquad
                         0\le s\le t\le1 .
$$
三边落在 $D_{ab}$ 上，沿 (1) 投影给 $\gamma$，统一选定定向。这样的路径类生成 $R_{ab}$，因为两条路径的差可以给出任意环路。$B_{pr}$ 的核 $K$ 已有单射，右侧路径空间 $R_{pr}$ 也单射到大边界的核。确实，把全部坐标线商掉，在对角上得到 $H_1(C,\{p,q,r\})$，从 $R_{pr}$ 到这里是单射。

每条 $p$ 到 $r$ 的路径均可改用经 $q$ 的拼接路径表示其相对一次同调类。对拼接路径将三角形切为两个小三角形和一个矩形。两个小三角形分别来自 $B_{pq},B_{qr}$，矩形正是两段路径的外积，属于上述 $R_{pq}\otimes R_{qr}$ 的像。任一给定提升与所得提升只差 $K$。故断言成立，得到 (4)。最后沿图中路径逐段使用 (4)，同端点情形用 (2)。$\square$

这个证明只在核与像检验时使用路径。不曾把任意选定的超越路径提升成一条动机箭头。下篇将证明，[交换子能填满命题 2 的全部剩余空间](period-bracket.md)。
