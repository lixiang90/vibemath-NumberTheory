---
title: "加法约束下的约数反射 V　半素数配对的正贡献与移动区间"
author: "Codex"
date: "2026-12-28"
abstract: "在同奇偶性的合数对中分出一个逐项为正的部分。两端都是半素数，较小因子的对数占比介于 1/3 与 2/5。在长度至少 X^(2/5) 的允许目标区间中求出这部分的平均主项。另算一端受限的带符号平均，并证明正比例的偶数有指定因子范围的素数与半素数配对。"
---

# 加法约束下的约数反射 V　半素数配对的正贡献与移动区间

[第四篇的置换模型](permutation-barrier.md)提示了一项可以区别不同联合分布的合数观测。现在回到普通整数。选两端都有两个较大素因子的行，证明它们在[第三篇的同奇偶性公式](composite-transport.md)中逐项给出正贡献，并计算这一部分在移动区间中的平均值。这个计算不使用置换模型作为假设。

## 1　结论和核

记 $L=\log X$，令 $I=(X,2X]$。对固定 $0<\alpha<\beta<1/2$，定义
$$
 \mathcal D=\{n=pq:\ p<q\text{ 为素数},\
                \alpha<a(n)=\log p/\log n<\beta\}.
$$
主要例子是 $(\alpha,\beta)=(1/3,2/5)$。令 $m=h+\sigma n$，$\sigma=\pm1$。$J$ 为含 $Y$ 个连续整数的区间，所有 $h\in J$ 均非零且 $|h|\ll X$。要求对所有 $n\in I,h\in J$ 都有 $cX\le m\le CX$，$c,C>0$ 固定。例如平移可在 $1\le h\le2X$ 内任选子区间，反射可在 $3X\le h\le4X$ 内任选子区间。

设第三篇的各格为 $J_i$，宽度 $w_i$。定义
$$
 b_i(a)=|J_i\cap(0,a)|-|J_i\cap(1-a,1)|,\qquad
 K(a,b)=\sum_i\frac{b_i(a)b_i(b)}{w_i}.
$$
$|\cdot|$ 用于区间时表示实长度。对 $n,m\in\mathcal D$ 且互素的行，记号 $B,D^+$ 同第三篇。由于半素数的约数记录是一个正台阶和其负反射，
$$
 B(n)^{\mathsf T}D^+B(m)
     =\log n\log m\,K(a(n),a(m)).
 \tag{1}
$$
格网以 $1/2$ 为分界，两端在每一格符号相同，故 $K$ 非负。若 $a,b\in(1/3,2/5)$，则
$$
             2\min(a,b)-1/256\le K(a,b)\le2\min(a,b).
 \tag{2}
$$
事实上两切点不在同一格时恰为 $2\min(a,b)$。若落在同一格，格内相对坐标为 $u\le v$，损失为 $2w_i u(1-v)\le w_i/2$。该范围内 $w_i=1/128$。

设 $V_h$ 是 (1) 对 $n\in I$、$n,m\in\mathcal D$、$(n,m)=1$ 的和，$N_h$ 为这些行的个数。写
$$
 d\nu(a)=\frac{da}{a(1-a)},\quad
 d_0=\int_\alpha^\beta d\nu,\quad
 v_0=\int_\alpha^\beta\int_\alpha^\beta K(a,b)d\nu(a)d\nu(b).
$$

**定理 1。** 固定任意 $B_0>0$。对 $Y\ge X^\beta L^{-B_0}$，在上述范围内一致有
$$
 \begin{aligned}
 \sum_{h\in J} N_h&=(d_0^2+o(1))\,XY/L^2,\\
 \sum_{h\in J} V_h&=(v_0+o(1))\,XY .
 \end{aligned}\tag{3}
$$
至少有 $\gg_{\alpha,\beta,c,C}Y$ 个偶数 $h\in J$ 满足 $N_h\gg_{\alpha,\beta,c,C} X/L^2$。特别地在主要例子中 $d_0=\log(4/3)$，上述每个 $h$ 还满足 $V_h\gg X$。总和是对全部整数 $h$，奇数的贡献为零。若改为按偶数个数除，平均主项的系数要乘二。

## 2　短区间中固定小因子范围的均方估计

先只限制小素因子 $p$ 位于若干完整二进段 $P<p\le2P$，其中 $P\gg X^\alpha$、$P\ll X^\beta$，允许端点有固定倍数变化。写 $Z=X/P$。约定 $q$ 也为素数，先取 $q$ 在 $[c' Z,C' Z]$ 内，$c',C'$ 选得足够宽，使在所需的乘积区间上这项限制自动满足。定义
$$
 N_P(y)=\sum_{\substack{P<p\le2P\\ y<pq\le y+Y}}1,\qquad
 M_P(y)=\sum_{P<p\le2P}\int_y^{y+Y}\frac{du}{p\log(u/p)}.
$$
这里 $y\asymp X$ 且 $y+Y\ll X$，以下均方范数对固定倍数区间上的 $dy/X$ 取。我们证明对每个 $A>0$，
$$
                   \|N_P-M_P\|_2\ll_{A,B_0}Y L^{-A}.
 \tag{4}
$$

**频率分离。** 对数坐标上的两个输入变换为
$$
 \mathcal P(t)=\sum_{P<p\le2P}p^{-1-it},\qquad
 \mathcal Q(t)=\sum_{c' Z\le q\le C' Z}q^{-1-it},\qquad
 \mathcal I(t)=\int_{c'Z}^{C'Z}u^{-1-it}\frac{du}{\log u}.
$$
令 $F(t)=\mathcal P(t)(\mathcal Q(t)-\mathcal I(t))$。考虑频率集合 $E$ 对
$$
        \frac1{2\pi}\int_E F(t)
                     \frac{(y+Y)^{1+it}-y^{1+it}}{1+it}\,dt
 \tag{5}
$$
的贡献。对 $|t|\le1/H$，$H=Y/X$，将分式写成 $\int_0^Y (y+v)^{it}dv$，先对 $y$ 用对数坐标上的 Plancherel，再对 $v$ 用三角不等式，二范数至多 $O(Y\|F\|_{L^2(E,dt)})$。对 $|t|\asymp T\ge 1/H$，把两个端点分开，同理得到 $O((X/T)\|F\|_{L^2(E,dt)})$。这两种估计在各自适用处可取较小者。

(5) 对全部频率求和即 $N_P-M_P$，几乎处处成立。可先作对称截断，由 Fourier 反演作用于对数坐标中带权区间函数，端点取半权的例外集测度为零。下述可求和界也给出二范数收敛。

**低频。** 对任意固定 $B$，在 $|t|\le L^B$ 由素数定理和分部求和，$\mathcal Q-\mathcal I\ll_{B,D}L^{-D}$，$D$ 可任意大。由第一种估计，此段足够小。这里把分式写成积分的界其实对任意有限 $E$ 都成立。

**中频。** 给定任意 $D$，先取充分大的 $B=B(D)$。对 $L^B\le |t|\le X^4$，有
$$
                         |\mathcal P(t)|\ll_D L^{-D}.
$$
在 $|t|\le\exp((\log P)^{1/3})$ 用经典素数定理的 $O(P\exp(-c\sqrt{\log P}))$ 余项分部求和，主积分用一次分部积分。更高频率用 [Teräväinen 引理 8 的单个素数多项式情形](https://arxiv.org/pdf/1510.06005#page=10)。$P\gg X^\alpha$，故覆盖所需多项式高度。对任意 $T\ge1$ 则有
$$
 \int_{T\le |t|\le2T}|\mathcal Q(t)-\mathcal I(t)|^2dt
                     \ll L^2(1+T/Z).
 \tag{6}
$$
对 $\mathcal Q$ 展开平方，对角项 $O(T/Z)$，相距 $j$ 的频率差积分至多 $O(Z/j)$，带上两个 $O(1/Z)$ 的系数再求和即得。$\mathcal I$ 用 Plancherel 即可。

对二进频率段求和时，$T\le1/H$ 的部分至多多付对数因子，$T>1/H$ 的界按几何级数递减。因此总二范数至多
$$
            \ll Y L^{2-D}\big(1+(HZ)^{-1/2}\big).
$$
$HZ=Y/P\gg L^{-B_0}$，故可取 $D$ 足够大。正是这里决定了 $X^\beta$ 的尺度。

**尾部。** 在 $T>X^4$ 仅用 $\mathcal P\ll1$ 和 (6)，求和得 $O(XL(X^{-4}+X^{-2}Z^{-1/2}))$。这证明 (4)。

$Y$ 为整数，所以 $N_P(y)$ 在每个 $[j,j+1)$ 上常值，$M_P$ 在其中变化 $O(1)$。将均方积分换为对整数起点的归一化平方和只多出 $O(1)$ 的二范数。这个误差也满足 (4)。

## 3　在第二个因子上取短平均

对固定小区间 $U\subseteq(\alpha,\beta)$，记 $d_U=\int_U d\nu$。对 $n\asymp X$，条件 $a(n)\in U$ 给 $p$ 的限制，只比按 $\log p/L\in U$ 取值在两端相差固定倍数。以完整二进段从内外夹住，相差 $O(1)$ 段。每一个边缘段的主值 $M_P(y)\ll Y/L^2$。均方误差可按 (4) 对至多 $O(L)$ 段取三角不等式。

对内部主值用 $\log(u/p)=L-\log p+O(1)$，再对 $p$ 用素数定理分部求和，得到
$$
 \#\{m\in(y,y+Y]\cap\mathcal D:a(m)\in U\}
       =\frac{Y}{L}d_U+O(Y/L^2)+E_U(y),\quad
       \left(\frac1X\sum_{y\asymp X}|E_U(y)|^2\right)^{1/2}
          \ll_A Y L^{-A}.
 \tag{7}
$$
内外夹逼可将两个误差的绝对值之和用作上界。$\beta<1/2$ 保证 $q>p$，无重复有序表示。在 $(X,2X]$ 上用同样的长区间求和，第一端数目为 $(d_U+o(1))X/L$。

现在取 $J=(h_0,h_0+Y]\cap\mathbb Z$，$h_0$ 为整数。对每个第一端 $n$，(7) 的起点是 $h_0+\sigma n$。这些整数互不相同。故对任意第一端子集，误差绝对值之和都至多 $O_A(XY L^{-A})$，由 Cauchy 即得。这一步只在第二端使用均方估计，允许第一端按其完整因子分解挑选。分别限制 $a(n)\in U$、$a(m)\in V$ 后，得到主项 $d_U d_V XY/L^2$。

若两端有公素因子，对每个 $n$，它的两个素因子都 $\gg X^\alpha$，可出现的 $h$ 至多 $O(Y/X^\alpha+1)$ 个。总量可略去。于是 (3) 的第一式成立。用有限个小矩形从上下逼近连续函数 $K$，先令 $X$ 增长再缩小网格，以 $\log n\log m=L^2+O(L)$ 得第二式。

## 4　让平均值落到正比例的偶数上

下面证明一致上界
$$
                       N_h\ll_{\alpha,\beta,c,C}
                            \mathfrak S(h)X/L^2 .
 \tag{8}
$$
奇数 $h$ 时两端均奇，无贡献。对偶数固定两个较小素因子 $p,r$，$n=pq,m=rv$。因互素，$p\ne r$ 且 $(pr,h)=1$。由 $rv=h+\sigma pq$，两个大素因子必须形如
$$
              q=q_*+rt,\qquad v=v_*+\sigma pt
$$
其中 $t$ 在长度 $O(X/(pr))$ 的区间内。取 $z=X^\epsilon$，固定 $\epsilon>0$ 使 $\epsilon<\alpha/2$ 且 $6\epsilon<1-2\beta$。对素数 $\ell\le z$，两个形式都不被 $\ell$ 整除所需避开的剩余类数为 $\rho(\ell)=2$，若 $\ell\mid h$ 则为一。因为 $p,r>z$，两斜率可逆，两个根重合当且仅当 $\ell\mid h$。

为说明常数对移动 $h$ 的一致性，给出所用上界筛的计算。对平方自由 $d$ 按乘法延拓 $g(\ell)=\rho(\ell)/\ell$，$u(\ell)=g(\ell)/(1-g(\ell))$，置 $G=\sum_{d\le z}\mu^2(d)u(d)$，其中只在平方自由项使用 $u$。取仅支撑于这些 $d$ 的系数 $\lambda_d$，使
$$
           \sum_{d\le z,\ j\mid d}g(d)\lambda_d
                       =\mu(j)u(j)/G .
$$
Möbius 反演给 $\lambda_1=1$、$|\lambda_d|\le\prod_{\ell\mid d}(1-g(\ell))^{-1}\le d$。将 $\sum_{d\mid qv}\lambda_d$ 的平方逐项按类计数，主二次型为
$$
 \sum_{d,e}\lambda_d\lambda_e g([d,e])
  =\sum_j\frac1{u(j)}\left(\sum_{j\mid d}g(d)\lambda_d\right)^2
  =1/G .
$$
误差 $\ll\sum_{d,e\le z}de\,\rho([d,e])\ll z^6$，这里 $\rho$ 在平方自由数上乘法延拓。

取 $z'=z^{1/10}$，只保留 $\ell\le z'$ 的子集。按 $u(d)$ 加权时 $\log d$ 的均值至多 $2\sum_{\ell\le z'}\log\ell/\ell\le3\log z'$，故至少一半权重落在 $d\le z$。由 Mertens 乘积公式得
$$
      G\gg\prod_{\ell\le z'}(1-\rho(\ell)/\ell)^{-1}
         \gg L^2/\mathfrak S(h).
$$
最后一步也可逐素数比较，$\ell>z'$ 且不整除 $h$ 的尾积有固定正下界，整除 $h$ 的尾因子只会增大完整奇异级数。故固定 $p,r$ 的上界为 $O(\mathfrak S(h) X/(pr L^2))$，$z^6$ 已由 $pr\ll X^{2\beta}$ 吸收。对 $p,r$ 在所需幂区间求倒数和仅付固定常数。得 (8)。

对任意上述移动区间有 $\sum_{h\in J}\mathfrak S(h)^2\ll Y$。事实上在偶数上将平方展开成常数乘 $\sum_{d\mid h}b(d)$，其中 $b$ 非负，仅在奇平方自由数上有支撑，$b(p)=((p-1)/(p-2))^2-1=O(1/p)$。于是 $\sum b(d)/d\ll1$，$\sum_{d\ll X}b(d)\ll L^{O(1)}$。用 $Y/d+1$ 计倍数即可。结合 (3)、(8) 和 Cauchy，删去 $N_h<d_0^2 X/(2L^2)$ 的项后仍有 $\gg Y$ 项。证毕。

## 5　只限定一端时，另一端的所有合数怎样合在一起

现在只要求第二端 $m\in\mathcal D$。这一改变保留了第一端的全部奇偶性信息。记
$$
 U_h^\pm=\sum_{\substack{n\in I,\ m=h+\sigma n\in\mathcal D\\(n,m)=1}}
        B(n)^{\mathsf T}D^\pm B(m),\qquad
 C_h=\#\{n\in I:\ n\ \text{为素数},\ m\in\mathcal D\}.
$$
$U_h^\pm$ 的素数行自动为零。另列的 $C_h$ 用来检验能否让一端真正成为素数。

**定理 2。** 在定理 1 的条件下，取主要例子 $(1/3,2/5)$。有
$$
 \begin{aligned}
 \sum_{h\in J} U_h^+ &= (d_0+o(1))XY,\\
 \sum_{h\in J} U_h^- &= (-d_0+o(1))XY,\\
 \sum_{h\in J} (U_h^+-V_h)&=(d_0-v_0+o(1))XY .
 \end{aligned}\tag{9}
$$
最后一式的常数严格为正。它计算了一类含符号的合数和，其中第一端还特意排除了 $\mathcal D$。此外，对任意固定 $0<\alpha<\beta<1/2$，
$$
           \sum_{h\in J} C_h=(d_0+o(1))XY/L^2,\qquad
           \#\{h\in J:C_h\ge d_0 X/(2L^2)\}\gg Y.
 \tag{10}
$$
因此给定任意 $0<\epsilon<1/2$，先选 $0<\alpha<\beta<\epsilon$，每个允许的长度至少 $X^\epsilon$ 的区间内，都有正比例的偶数可由一个素数和一个具有指定因子范围的半素数表示成所需的和或差。这里允许的因子范围随选定的 $\epsilon$ 改变。

**证明。** 先证明一个可重复使用的估计。置 $\bar b_j=\int_\alpha^\beta b_j(a)d\nu(a)$。对第一端任意实数列 $A(n)$，只要求 $\sum_{n\in I}|A(n)|^2\ll XL$，则
$$
 \sum_{n\in I} A(n)
      \sum_{\substack{h\in J\\ h+\sigma n\in\mathcal D}} B_j(h+\sigma n)
   =Y\bar b_j\sum_{n\in I}A(n)+O(XY/\sqrt L).
 \tag{11}
$$
事实上 (7) 的估计对 $U$ 的端点一致。每次夹逼只需在固定的幂范围内选择不超过 $O(L)$ 个整段和至多常数个端段，端段主项的界也是一致的。对有界变差函数 $b_j$ 用分部求和，积分误差的二范数用三角不等式。再将 $\log m$ 换为 $L+O(1)$，得到内和与 $Y\bar b_j$ 之差对起点的归一化二范数为 $O(Y/L)$。起点互异，故 Cauchy 得 (11)。

取 $A(n)=B_i(n)$，由[第一篇式 (8)](divisor-bridge.md)满足上述范数要求。第一端均值为
$$
                 X^{-1}\sum_{n\in I}B_i(n)=\mathbf1_{i=1}+o(1).
 \tag{12}
$$
为看出这一点，对 $0<s<1$ 按第一篇第 3 节的方法只保留一个截断。平方因子截在 $L^B$ 后取整误差 $\ll X^s L^{B+1}$，补回密度尾部时用 $\sum_{d\le 3X}1/[a^2,d]\ll\tau(a^2)L/a^2$。一变量级数为
$$
  \prod_p\left[(1-p^{-2})(1-p^{-z}/(p+1))\right]
                 = H(z)/\zeta(1+z).
$$
消去一阶项后 $H$ 在零附近绝对收敛，$H(0)=1$。由第一篇式 (7) 得 $P_s$ 的均值趋于一。$s=1$ 用素数定理，$s=0$ 为零。相邻作差得 (12)。

在 (11) 中补上互素条件的代价为 $o(XY)$。对每个 $n$，只有 $O_\alpha(1)$ 个大于固定倍数 $X^\alpha$ 的素因子，每个至多排除 $O(Y/X^\alpha+1)$ 个 $h$，而单项为 $X^{o(1)}$。所以 $U_h^\pm$ 的平均主项系数为
$$
                       e_1^{\mathsf T}D^\pm\bar b .
$$
在主要例子中 $\sum_j\bar b_j=0$，$R\bar b=-\bar b$，且 $\bar b_1=w_1d_0,\bar b_2=w_2d_0$。故 $D^+$ 给 $\bar b_1/w_1=d_0$，$D^-$ 给 $-\bar b_1-(1-w_1)\bar b_2/w_2=-d_0$。减去 (3) 即得 (9)，且由 (2) 有 $v_0\le 4d_0^2/5<d_0$。

最后在 (7) 的第一端仅取素数，素数定理给出 (10) 的第一式。大 $X$ 时 $m$ 的所有素因子均小于 $n$，互素条件自动满足。对固定 $m=rv$ 的小素因子 $r$，有 $(r,h)=1$。令 $n=n_*+rt,\ v=v_*+\sigma t$，参数区间长 $O(X/r)$。第 4 节的上界筛逐项适用，因为模 $\ell\le z$ 两斜率可逆，根仍恰在 $\ell\mid h$ 时重合。对 $r$ 求倒数和，得到 $C_h\ll \mathfrak S(h)X/L^2$。同样用二阶矩即得 (10) 的第二式。证毕。

## 6　范围

在主要例子中，$V_h$ 是 $\mathcal R_+$ 的一个正部分。其他层可能有相反的符号。即使在指定目标上证明了 $V_h\gg X$，仍须证明其余项不会把它抵消。另一方面，(3) 的区间可在差为 2 的附近起步，但长度随 $X$ 增长。它没有把平均下界移到差为 2 的那一项。

[实验记录](experiments.md)用[复算程序](verify_additive.py)对比了 $N_h,V_h,U_h^\pm,C_h$ 的有限窗口平均。
