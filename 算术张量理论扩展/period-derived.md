---
title: "二层端点如何检出高次关系"
author: "Codex"
date: "2027-01-01"
abstract: "证明二层源和零作用靶的扩张向二次包模比较总是满射。对任意同低次的商，计算比较余核并得到逐阶充要判据。在标记模型中找到一个固定二层源，使二次比较余核已有连续统维。"
---

# 二层端点如何检出高次关系

第三辑把混合对象放进了[分次模范畴](mixed-modules.md)。这样做在对象和短正合列层面全忠实。它在导出范畴里保留多少信息，取决于模的系数。

## 一、两个模环境

令 $\mathcal E=\mathsf{Mix}_D$，$Q$ 为[二次包](mixed-products.md)。设
$$
                 Q\twoheadrightarrow B=Q/I,\qquad I_0=I_1=I_2=0 .
$$
按第三辑可分别以 $Q,B$ 作系数，取可表底层和中心变量作用，得到全忠实正合嵌入 $\mathscr Y_Q,\mathscr Y_B$。特别地 $B$ 可取原根分次范畴 $R$。记从 Yoneda 群到两份模扩张群的映射为 $\iota_Q^p,\iota_B^p$，目标写成 $H_Q^p,H_B^p$。

对于零作用对象 $X,Y$，记
$$
 \mathsf Q^p(X,Y)=Q_p(X,Y)\otimes\Lambda^pD^*,\qquad
 \mathsf I^p(X,Y)=I_p(X,Y)\otimes\Lambda^pD^* ,
$$
$\mathsf B^p$ 类似。零作用对象可以有多个权。本篇省略它们下方的横线。$H_Q^p(X,Y)=\mathsf Q^p(X,Y)$。有保持乘积的自然截面
$$
              s:\mathsf Q^p(X,Y)\longrightarrow
                             \operatorname{Ext}^p_{\mathcal E}(X,Y),
$$
像为通过零作用对象的一次乘积。它对 $\iota_B^p$ 的复合是 $Q\to B$。

固定一次类 $a\in J(X,Z)\otimes D^*$，用
$$
                0\longrightarrow Z\longrightarrow E_a
                       \longrightarrow X\longrightarrow0
 \tag{1}
$$
代表。称这样的对象为二层对象，层数指作用给出的短列。两层本身不要求各只有一个几何权。记
$$
      \delta_a:\mathsf Q^p(Z,Y)\longrightarrow\mathsf Q^{p+1}(X,Y),
                    \qquad u\longmapsto u a .
$$

**定理 1。** 任意 $p\ge0$，$\iota_Q^p(E_a,Y)$ 满射。并有自然同构
$$
 \boxed{\displaystyle
  \operatorname{coker}\iota_B^p(E_a,Y)
   \ \simeq\
      \frac{\operatorname{im}\delta_a\cap\mathsf I^{p+1}(X,Y)}
           {\delta_a(\mathsf I^p(Z,Y))}.}
 \tag{2}
$$
对零作用源和二层靶有相应左乘公式。$p=2$ 时分母为零，$\iota_Q^2(E_a,Y)$ 为同构。

**证明。** 先取 $Q$。若 $z\in H_Q^p(E_a,Y)$，限制到 $Z$ 得 $u$，则 $u a=0$。所以 $s(u)a=s(ua)=0$。由正合范畴对 (1) 的长正合列，$s(u)$ 提升到 $E_a$。减去该提升的模像，$z$ 的剩余来自 $\mathsf Q^p(X,Y)$，再用截面 $s$ 即得满射。二次单射见[模比较定理 4](mixed-modules.md)。

下一步只需比较 $H_Q^p(E_a,Y)$ 和 $H_B^p(E_a,Y)$。这里使用余链映射，在[扩张复形 (3)](mixed-modules.md)的每一项作系数投影。它与原正合范畴给出的比较相容。具体说，对一份可容许短列取底层分裂，余链复形逐项正合，连接同态由短列的右上角乘法给出。投影与此操作以及零次态射相容。逐次取连接便得对任意 Yoneda 列的相容性。此处不需要一般的模扩标函子正合。

两份长正合列都把中间群写成
$$
 0\to\operatorname{coker}\big(\mathsf Q^{p-1}(Z,Y)
                         \xrightarrow{\delta_a}\mathsf Q^p(X,Y)\big)
 \to H_Q^p(E_a,Y)
 \to\ker\big(\mathsf Q^p(Z,Y)
                         \xrightarrow{\delta_a}\mathsf Q^{p+1}(X,Y)\big)
 \to0
$$
或其 $B$ 版本，负次按零。左端之间满射，故只需求右端之间的余核。取 $\bar u$ 在 $B$ 中满足 $\bar u a=0$，提升到 $Q$ 中的 $u$，则 $ua\in\mathsf I^{p+1}$。换提升正改变一个分母项，所得模分母的类为零当且仅当可把 $u$ 改为满足 $ua=0$ 的提升。这给出 (2)。交换两个变量可同算另一式。$\square$

## 二、逐阶反推系数

**定理 2。** 若 $3\le b\le\dim D$，则以下两件事等价。

1. $Q_j\to B_j$ 对 $j\le b$ 全是同构。
2. 对一切二层源和一切零作用靶，$\iota_B^p$ 在 $2\le p<b$ 全满。

证明只需验证第二条推出第一条。若 $j$ 是首次出现核的次数，取 $0\ne x\in I_j(X,Y)$，乘 $j$ 个独立方向的外积。所得非零元是有限个 $j$ 步路径之和。逐项在第一步后断开，把中间对象取直和。用一列箭头 $a$ 组成第一步，用一行 $u$ 组成后 $j-1$ 步，便恰为 $u a$，没有交叉项。因为 $I_{j-1}=0$，(2) 在 $p=j-1$ 的分母为零，给出所需矛盾。$\square$

给定已知的最小高次关系，这个证明也给出检出它的具体二层对象。选取方向数的假设用于保证外积非零。

## 三、固定同一个二层源的例子

**推论 3。** 标记模型中，若 $\dim D\ge3$，则对每个 $d\ge4$ 都有一个固定的二层对象 $E_a$ 和零作用靶 $Y$，使
$$
                      \dim_{\mathbb C}\operatorname{coker}
                              \iota_R^2(E_a,Y)=2^{\aleph_0}.
$$
取 $X=A^{\otimes d}$，$Z=h\otimes A^{\otimes(d-1)}$，$Y=h^{\otimes d}$。在有理层任选 $p$ 的原点 $x$，令 $a$ 为第一方向上的 $\delta_x-o$，其余位置传递恒等。更大的层上提升这个例子，必要时在端点取相应的保权投影角。

**证明。** [三阶核的显式族](period-kernel.md)在有理层有共同第一步 $a$，不同参数只改变后两步。故它们全在 $\operatorname{im}\delta_a\cap\mathsf I^3$，分母为零，且在任何加细上仍独立。上界由有限张图只用有限个光滑函数、有限测度和复数给出。确切地说，连续函数与测度均由可数多个读数决定，权与母单项式只有可数多种，有限直和及幂等矩阵也至多有连续统多种。$\square$

## 四、导出比较的分界

对这里的小正合范畴，Yoneda 扩张给出有界导出范畴中对象之间的移位态射，见 [Sauter 关于实现函子的第 3.4 节及引理 3.13](https://www.math.uni-bielefeld.de/~jsauter/Habil-MoreCompact.pdf#page=146)。因此对于标记模型
$$
     D^b(\mathscr Y_R):D^b(\mathsf{Mix}_D)
                           \longrightarrow D^b(\mathscr A_D(R))
$$
有精确分界。至多两个方向时，由[双方向定理](mixed-two.md)及单方向结论，对原对象的全部移位态射均给同构，负次都为零。再由有限复形按项的截断三角，依次在两个变量上归纳，得全忠实。零方向时原正合结构分裂，可表底层投射，结论相同。至少三个方向时，[三阶核](period-kernel.md)给出不忠实，推论 3 给出不满。

替换成 $Q$ 时，定理 1 消去了二层对零作用的二次问题。两个端点同时含扩张时还要检查另一个障碍，见[三重乘积](period-massey.md)。

[高阶乘积](period-higher.md) · [第四辑导读](periods.md)
