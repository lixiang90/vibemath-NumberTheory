---
title: "拆开惯性和分歧之后，Frobenius 域在哪些素数间相关"
author: "Codex"
date: "2027-01-01"
abstract: "给出 Serre 曲线的 Frobenius 二次域在任意有限组素数处的三种局部类型联合律。全部偏差来自一个乘积项，恰好需要 2 和判别式二次特征支撑中的所有奇素数。给出模 2 置换符号加权的迹密度以及导子 37 的具体条件概率。"
---

# 拆开惯性和分歧之后，Frobenius 域在哪些素数间相关

对 $E:y^2+y=x^3-x$，当好素数 $p$ 变化时，写
$K_p=\mathbb Q(\sqrt{a_p^2-4p})$。在这些虚二次域中，$2$ 惰性的密度为 $19/42$。若先要求 $37$ 在 $K_p$ 中分歧，$2$ 惰性的条件密度变为 $31/42$。但 $2$ 分裂的概率两次都等于 $1/6$。

这说明[四元数模型覆盖率](frobenius-fields.md)所用的“分裂或不分裂”有一个特别的消去，若把不分裂拆成两种类型，相关性就重新出现。以下给出所有 Serre 曲线的精确公式。本文用经典的阿代尔表示与有限层 Chebotarev 定理。

## 一、读表方法

取阿代尔像指数为二的有理椭圆曲线。记 $\chi_\Delta$ 为曲线判别式给出的二次 Dirichlet 特征，写 $\chi_\Delta=\chi_2\prod_{\ell\in D}\chi_\ell$，其中 $D$ 是其导子的所有奇素因子。奇素数因子是相应的 Legendre 符号，$\chi_2$ 是模 8 的四个二次或平凡特征之一。局部类型按以下次序记，
$$
 S=\text{分裂},\qquad I=\text{惰性（非分歧二次域）},\qquad
 R=\text{分歧}.
$$
令 $P_\ell$ 为 $\mathrm{GL}_2(\mathbb Z_\ell)$ 的概率 Haar 分布下的类型向量。对 $\ell\in D$，$B_\ell$ 是乘 $\chi_\ell(\det g)$ 后的有符号类型向量。$B_2$ 则乘 $\varepsilon(g)\chi_2(\det g)$，$\varepsilon$ 是模 2 后置换三个非零向量的符号。

**定理 1。** 对奇素数 $\ell$，令 $a=\ell/(\ell^2-1),\ b=\ell/(\ell^3-1)$，则
$$
\begin{aligned}
 P_\ell&=\left(\tfrac12-\tfrac a2,\ \tfrac12-\tfrac a2+b,\ a-b\right),\\
 B_\ell&=\left(-\tfrac a2,\ -\tfrac a2+b,\ a-b\right)\qquad(\ell\in D).
\end{aligned}
 \tag{1}
$$
在 2 处，
$$
 P_2=(1/6,\ 19/42,\ 8/21),\qquad B_2=(0,\beta,-\beta).
 \tag{2}
$$

| $\chi_2$ | 平凡 | $\left(\frac{-4}{\cdot}\right)$ | $\left(\frac{8}{\cdot}\right)$ | $\left(\frac{-8}{\cdot}\right)$ |
|---|---:|---:|---:|---:|
| $\beta$ | $2/7$ | $1/28$ | $1/224$ | $1/224$ |

记 $C=\{2\}\cup D$。任给有限素数集 $F$，要求各 $\ell\in F$ 的类型为 $e_\ell\in\{S,I,R\}$，则相对于全体素数的自然密度为
$$
 \boxed{\displaystyle
 \prod_{\ell\in F}P_\ell(e_\ell)
 +\mathbf1_{\{C\subseteq F\}}
   \prod_{\ell\in C}B_\ell(e_\ell)
   \prod_{\ell\in F\setminus C}P_\ell(e_\ell) .}
 \tag{3}
$$
当指示函数为零时第二项整体省略。各类的并按加法处理。

特别地，若 $D$ 非空，在 $C$ 的任何真子集上类型都独立。在整个 $C$ 上，只要 $2$ 指定为 $I$ 或 $R$，每一种具体的奇素数类型组合都产生非零偏差。因为 $\ell\ge3$ 时 $0<b<a/2$，而 $\beta$ 从不为零。若 $D$ 为空，则只是 $2$ 的边际分布要加 $B_2$，其余各处仍独立。将 $I,R$ 合并就回到前文的无修正公式。

## 二、迹密度及其模二符号

以下固定行列式 $u\in\mathbb Z_\ell^\times$，考察迹 $t\in\mathbb Z_\ell$，密度关于概率加法 Haar 测度 $dt$。取 $v=v_\ell$。普通的定迹、定行列式计数也是 Gekeler 局部因子的内容，参见 [Gekeler 原文](https://academic.oup.com/imrn/article-abstract/2003/37/1999/863196) 和 [Achter–Gordon](https://www.math.colostate.edu/~achter/math/ecrmoi0716.pdf)。这里要同时保留模 2 符号。

**引理 2。** 迹的概率密度和 $\ell=2$ 时另乘 $\varepsilon$ 的有符号密度分别为
$$
\begin{aligned}
 f_\ell(t;u)&=\frac{\ell}{\ell+1}
       \left(1+\int_{\mathbb Z_\ell} v(x^2-tx+u)\,dx\right),\\
 f_2^\varepsilon(t;u)&=
 \begin{cases}
  f_2(t;u)=2/3,& t\ \text{奇},\\
  f_2(t;u)-2,& t\ \text{偶}.
 \end{cases}
\end{aligned}
 \tag{4}
$$
这里的条件公式可以先对 $u$ 的任意剩余类平均来理解。

**证明。** 模 $\ell^N$ 把矩阵写成
$\left(\begin{smallmatrix}x&y\\z&t-x\end{smallmatrix}\right)$。
须有 $yz=b=-(x^2-tx+u)$。把这样的 $(y,z)$ 个数除以 $\ell^N$，得
$$
 A_N(b)=
 \begin{cases}
 (1-1/\ell)(j+1),&j=v(b)<N,\\
 (1-1/\ell)N+1,&v(b)\ge N.
 \end{cases}
$$
逐一指定 $v(y)$ 即得。取 $x$ 的均值再除以 $1-\ell^{-2}$，就是相对于均匀迹变量的密度，因为每个可逆行列式有 $\ell^{3N}(1-\ell^{-2})$ 个矩阵。可令 $N$ 趋于无穷。对任一首一二次多项式，估值至少 $j$ 时，$x$ 到代数闭包中至少一个根的距离至多 $\ell^{-j/2}$。与 $\mathbb Z_\ell$ 相交后至多给两个半径相同的球，故概率至多 $2\ell^{-\lceil j/2\rceil}$。这给统一可求和的尾界，得第一式。

在 $\ell=2$ 且 $t$ 为奇数时，模 2 特征多项式不可约，符号为正，被积估值恒零。若 $t$ 偶，模 2 符号为正当且仅当矩阵模 2 为恒等。固定 $x$，写 $j=v(b)$。恒等这一部分要求 $y,z$ 都是偶数，且此时 $x$ 自动为奇数。它对极限 $A_N$ 的贡献是 $(j-1)_+/2$，由 $y=2y', z=2z'$ 或直接按估值计数可知。因此有符号贡献是
$$
 (j-1)_+-(j+1)/2 .
$$
$u$ 奇、$t$ 偶，恰有一半 $x$ 使 $j=0$。故普通与有符号贡献之差在平均并除以 $1-2^{-2}$ 后等于二。得 (4)。证毕。

## 三、奇素数处的积分

固定奇素数 $\ell$，在 (4) 中配方，令 $\delta=(t/2)^2-u$。$\delta$ 是非零平方时，二次式分成两个整根，每个线性因子的平均估值为 $1/(\ell-1)$，所以 $f_\ell=\ell/(\ell-1)$。若 $v(\delta)=2k+1$，则平移后估值恰为 $\min(2v(x),2k+1)$，积分为 $2\sum_{j=1}^k\ell^{-j}+\ell^{-k-1}$。于是
$$
 f_\ell(t;u)=\frac{\ell-\ell^{-k}}{\ell-1}
 \quad(v(\delta)=2k+1).
$$
这正是分歧情形。判别式为零的点忽略不计。

记 $j_u=1+\chi_\ell(u)$，这里对任意奇 $\ell$ 都用当地的二次特征。模 $\ell$ 方程 $(t/2)^2=u$ 有 $j_u$ 个单根。故 $v(\delta)=m\ge1$ 的加法测度为 $j_u(\ell-1)\ell^{-m-1}$。对奇数估值求和，得给定行列式下
$$
 \Pr(R\mid u)=j_u\sum_{k\ge0}
 \ell^{-2k-2}(\ell-\ell^{-k})=j_u(a-b).
$$
又由[分裂积分](frobenius-fields.md)式 (5)，$\Pr(S\mid u)=1/2-j_u a/2$。余下是 $I$。对 $u$ 等权平均及乘 $\chi_\ell(u)$ 再平均，得到 (1)。

## 四、2 处多出来的一项

由 (4)，奇数迹 $t$ 的总质量为 $1/3$，全属 $I$，符号为正。对偶数迹写 $t=2s$，令 $\delta=s^2-u$。在 (4) 中平移为计算 $v_2(x^2-\delta)$。下表按非零 $\delta$ 分类。

| $\delta$ 的形式，$v$ 为奇单位 | 类型 | $f_2(2s;u)$ |
|---|---|---:|
| $2^{2k}v,\ v\equiv1\bmod8$ | $S$ | $2$ |
| $2^{2k}v,\ v\equiv5\bmod8$ | $I$ | $2-\frac23\,2^{-k}$ |
| $2^{2k}v,\ v\equiv3,7\bmod8$ | $R$ | $2-2^{-k}$ |
| $2^{2k+1}v$ | $R$ | $2-2^{-k}$ |

第一行仍用两个整根。其余行可先把 $v_2(x)<k$ 与 $v_2(x)\ge k$ 分开。前 $2k$ 层的估值均值贡献 $2\sum_{i=1}^k2^{-i}$。后一部分还需加 $2^{-k}$ 乘去掉 $2^{2k}$ 后的估值均值。对 $v\equiv5\bmod8$ 后者为一，对 $v\equiv3,7\bmod8$ 或 $2v$ 为 $1/2$，由奇偶直接计算。类型来自 $\mathbb Q_2$ 的平方类，非平方单位中只有 $5\bmod8$ 给非分歧二次扩张。

在 $dt$ 中，$s$ 偶时有质量 $1/4$，$s^2\bmod8$ 等概率为 $0,4$。$s$ 奇也有质量 $1/4$，$s^2$ 在 $1+8\mathbb Z_2$ 中均匀。由上表及 $f_2^\varepsilon=f_2-2$ 对偶迹积分，补回奇数迹的 $1/3$，得

| $u\bmod 8$ | $P_2(S\mid u)$ | $P_2(I\mid u)$ | $P_2(R\mid u)$ | $\mathbb E(\varepsilon\,1_I\mid u)$ |
|---|---:|---:|---:|---:|
| $1$ | $1/24$ | $125/336$ | $197/336$ | $37/112$ |
| $3,7$ | $1/4$ | $1/2$ | $1/4$ | $1/4$ |
| $5$ | $1/8$ | $7/16$ | $7/16$ | $5/16$ |

举例说明第一行的尾项。$s$ 偶时全分歧。$s$ 奇时 $\delta$ 在 $8\mathbb Z_2$ 中均匀，按原 $dt$ 计算，恰好 $v_2(\delta)=j\ge3$ 的质量为 $2^{-j}$，每个奇单位类再占四分之一。于是
$$
 P_2(I\mid u)=\tfrac13+
 \sum_{k\ge2} 2^{-2k-2}\left(2-\tfrac23\,2^{-k}\right)
 =\tfrac13+\tfrac1{24}-\tfrac1{336}.
$$
有符号积分去掉 $1/24$ 即可。所有行的 $S$ 上有符号积分都是零，$R$ 上是表中末列的负数，因为固定行列式时正负符号等概率。最后把各行按四个剩余类等权平均，再将末列乘各 $\chi_2$ 后平均，就得 (2)。

## 五、从局部表到素数

[前文第四节](frobenius-fields.md)说明，对 Serre 曲线，实际阿代尔像的概率 Haar 测度相对全直积的密度为
$$
 1+\varepsilon(g_2)\chi_2(\det g_2)\prod_{\ell\in D}\chi_\ell(\det g_\ell).
$$
类型在判别式非零处局部常值，判别式为零的集合测度为零。用有限层 Chebotarev 从内外逼近，分别积分这两项得 (3)。缺少 $C$ 中任一处时，第二项出现一个均值为零的因子。定理 1 得证。

若还要限制 $p\bmod m$，可直接在各局部表中限制行列式的平均范围。奇素数用第三节给出的条件律，2 处用第四节末表。此时应保留所有 $\ell\mid m$，即使当地没有类型要求，也要对相应特征在所给行列式类中求平均。行列式本身仍满，且在 2 处给定行列式后 $\varepsilon$ 平均为零，故这些归一化平均可以直接相乘。

### 导子 37 的核对

此时 $D=\{37\}$，$\chi_2$ 平凡。[指数二的证明](frobenius-fields.md)不依赖曲线秩。因奇素处 $B_{37}(R)=P_{37}(R)>0$，立刻有
$$
 \Pr(I_2\mid R_{37})=\frac{19}{42}+\frac27=\frac{31}{42},\quad
 \Pr(R_2\mid R_{37})=\frac{2}{21},\quad
 \Pr(S_2\mid R_{37})=\frac16 .
$$
在 $p$ 模 37 为非平方的素数中，三种类型的概率则为 $(1/6,1/6,2/3)$。上式展示了为何只检验能否嵌入四元数代数时没有相关项，而在区分具体局部域或考虑整环时必须重新计算。

[四点有理模型](rational-forms.md) · [复算](checks.md) · [研究导读](overview.md)
