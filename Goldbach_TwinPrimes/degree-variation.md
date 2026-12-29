---
title: "加法约束下的约数反射 LXXVIII　对数次数上原转移公式不能同时成立"
author: "Codex"
date: "2026-12-29"
abstract: "在真素数上证明，对数次数的配对读数在任何固定正区间中都有不可消去的变化。给出有限尺度证书和逐个固定商系数的等价条件。"
---

# 加法约束下的约数反射 LXXVIII　对数次数上原转移公式不能同时成立

[第七十七篇](large-lipschitz.md)已给出固定差的独立下界。如果把[第六十篇式 (4)](https://lixiang90.github.io/vibemath-NumberTheory/Goldbach_TwinPrimes/articles/perm-cycles.html)直接用在 $r=\lfloor s\log X\rfloor$ 上，右边的误差趋零，主项与 $s$ 无关。以下证明，这种推广不能同时覆盖任意一段固定的正 $s$。证明在真素数上进行，不使用替代权模型。

## 1　决定性的两个性质

用第七十七篇的 $I,H,m,\lambda,L,\mathfrak S(h)$。$h$ 为非零偶数。取任意固定 $a\in[1/2,t_0)$，写
$$
       V(n)=(M(n)-a)_+,\qquad
       Y_X(s)=\frac1H\sum_{n\in I}\lambda(m)V(n)
                                 W_{\lfloor s L\rfloor}(n)\quad(s>0).
$$
求和使用全部奇数层。当 $s$ 在固定正紧区间，充分大时次数至少为三。把 $V(n)$ 换成在各素数幂分解上插入 $F_a$ 也只改变 $o(1)$。确实，新增贡献需有一个超过平方根的高次素数幂，其根的适当幂次给出 $b^2\mid n,\ b\gg X^{1/6}$，这类 $n$ 只有 $O(X^{5/6})$ 个，原权至多常数乘 $\log n/(r-2)$。

**定理 1。** 设 $\mathfrak S(h)\le S_0$，包括任意固定非零偶差。若 $E\subset(0,\infty)$ 有一个在 $(0,\infty)$ 内的聚点，则存在有限多个 $s_1,\ldots,s_N\in E$ 和常数 $\epsilon>0$，使充分大时
$$
             \boxed{\displaystyle
              \max_j Y_X(s_j)-\min_jY_X(s_j)\ge\epsilon .}
 \tag{1}
$$
可取 $E\subset[1/2,1]$，也可在此范围的任意非空开区间内取点。因此原式以 $(T_1/H)(1-a+a\log a)$ 作主项的估计，甚至不能沿某个无穷子列在 $E$ 的每个固定点同时成立。不需要猜测 $T_1$ 的数值。这个结论不涉及先固定 $r$ 再令 $X$ 增大的公式，也不否定个别 $s$ 上可能发生的相等。

关键是 $Y_X$ 有全纯近似。该近似在 $s=1$ 处有正下界，而在实轴正无穷处一致趋于零。正下界来自真实的大因子整数，后一性质来自抽样权的分母。

## 2　半平面上的近似

对 $\Re z>0$ 令
$$
  \begin{aligned}
    A_X(z)&=\frac1{Hz}\sum_{n\in I}\lambda(m)V(n)(G_z(n)-F_z(n)),\\
    G_z(n)&=\prod_{p\mid n}(1-p^{-z}),\qquad
    F_z(n)=(-1)^{\omega(n)}(n/\operatorname{rad}n)^{-z}G_z(n).
  \end{aligned}
$$
更一般地，这一节允许 $V=V_X$ 为任意满足 $0\le V\le1$ 的表，包括依赖 $X,h$ 的表。均匀于允许的 $h$，对每个固定 $\sigma>0$ 有
$$
       \sup_{\Re z\ge\sigma}|z A_X(z)|\ll_\sigma1,\qquad
        0\le A_X(s)\le(2+o(1))/s\quad(s>0\text{ 实}).
 \tag{2}
$$
第一式用
$$
     |G_z|+|F_z|\le2\sum_{d\mid n}\mu^2(d)d^{-\sigma}.
$$
对 $d\le X^{1/2}$，由 Brun–Titchmarsh 得 $\sum_{d\mid n,\ n\in I}\lambda(m)\ll H/\varphi(d)$，不可逆类没有真素数。较大的 $d$ 直接计数，余量除以 $H$ 后 $\ll L\sum_{d>\sqrt X}d^{-1-\sigma}=o(1)$。又 $\sum d^{-\sigma}/\varphi(d)<\infty$。实轴估计用 $|F_s|\le G_s\le1$ 和素数定理。

对任意固定正紧区间一致有
$$
                           Y_X(s)=A_X(s)+o(1).
 \tag{3}
$$
事实上对[第六十一篇](cycle-cover.md)的事件“$K\ge3$ 为奇数且所有循环被覆盖”，其概率随次数非降。把次数换为均值 $\tau\log n$ 的 Poisson 变量，事件概率的二倍等于
$$
          G_\tau(n)-F_\tau(n)
                 -2(1-n^{-\tau})\Lambda(n)/\log n .
$$
最后项在求和除以 $H$ 后是 $o(1)$。高次幂直接计数，素数对用[第六十九篇式 (5)](fixed-layers.md)的上界筛得 $O(\mathfrak S(h)/L)=o(1)$。取 $\tau=s(1\pm L^{-1/4})$，用 Poisson 上、下尾比较。此处 $s$ 远离零，乘回的因子有界。$\log n/(\lfloor sL\rfloor-2)=s^{-1}+o(1)$，且 (2) 由 Cauchy 导数公式给出实轴紧区间上一致的导数界。两端近似合并即得 (3)。

## 3　有限多个点已能看出变化

先用正规族说明 (1)。$\mathfrak S(h)\le S_0$ 时，第七十七篇式 (1) 给 $A_X(1)\ge\kappa>0$，$\kappa$ 与 $X,h$ 无关。由 (2)，每列 $X$ 均有子列使 $A_X$ 在右半平面局部一致收敛，极限满足 $A(1)\ge\kappa$，$A(s)\to0$ 当 $s\to+\infty$。若 (1) 失败，从 $E$ 中取一列不同的点收敛到内部聚点，对前 $N$ 点取 $X$ 使振幅小于 $1/N$，并令 $X,N$ 一同增大。由 (3)，任何所得极限在所取点上为同一常数。恒等定理与上述两个性质矛盾。

还可以给出只牵涉有限乘积的选点办法。选 $0<2\sigma<u<v$ 使 $[u,v]$ 中有无穷多个可选点，并让 $\sigma<1/2$。取固定 $R>\max(v,1)$ 使 $3/R\le\kappa/4$，设 $K$ 是 (2) 所给的 $\Re z\ge\sigma$ 上 $|A_X|$ 的共同上界。取 $N$ 个互异的可选点，写
$$
   b_j(z)=\frac{z-s_j}{z+s_j-2\sigma},\qquad
   B(z)=\prod_j b_j(z),\qquad
   D=\sum_j\prod_{l\ne j}|b_l(s_j)|^{-1}.
$$
可使 $2K(|B(1)|+|B(R)|)\le\kappa/4$，因为在这两个固定点每个因子的模都有小于一的共同上界。若 $d$ 是 $A_X(s_j)$ 的振幅，令 $f=A_X-A_X(s_1)$，从中减去
$$
            P(z)=\sum_j f(s_j)\prod_{l\ne j}b_l(z)/b_l(s_j).
$$
有 $\|P\|_\infty\le dD$。在半平面内 $f-P$ 除以 $B$ 后仍由 $2K+dD$ 控制，这是把半平面映到圆盘再使用最大模原理或逐次使用 Schwarz 引理。于是
$$
   3\kappa/4\le |f(1)-f(R)|
        \le 2dD+(2K+dD)(|B(1)|+|B(R)|)
        \le 4dD+\kappa/4 .
$$
故 $d\ge\kappa/(8D)$，对 $Y_X$ 可取 $\epsilon=\kappa/(16D)$。这个数可能极小，尚未给出实际计算中容易辨认的最佳取点。

## 4　尺度读数保留了哪些算术数据

回到第 2 节允许的一般 $V$。记
$$
 \begin{aligned}
    U_{X,d}&=\frac1H\sum_{\substack{n\in I\\ d\mid n}}
                  \lambda(m)V(n),\\
    B_{X,d}&=\frac1H\sum_{\substack{n\in I\\ d\mid n}}
                  \lambda(m)V(n)\mu(n/d).
 \end{aligned}
$$
由 $G_z(n)=\sum_{d\mid n}\mu(d)d^{-z}$ 和
$F_z(n)=\sum_{d\mid n}\mu(n/d)d^{-z}$，得到
$$
              z A_X(z)=\sum_{d\ge1}
                      (\mu(d)U_{X,d}-B_{X,d})d^{-z}.
 \tag{4}
$$
绝对尾在 $\Re z\ge\sigma$ 上于 $X\to\infty$ 后一致趋零，证明与 (2) 相同。

**引理 2。** 若一组比较系数 $a_{X,d}$ 对固定 $d$ 有界，且对每个 $\sigma>0$ 满足
$\lim_{D\to\infty}\limsup_{X\to\infty}\sum_{d>D}|a_{X,d}|d^{-\sigma}=0$，则下列两项等价。

* 对一个有正实内部聚点的集合 $E$ 中各固定 $s$，有 $sY_X(s)-\sum a_{X,d}d^{-s}\to0$。
* 对每个固定 $d$，有 $\mu(d)U_{X,d}-B_{X,d}-a_{X,d}\to0$。

第二项还给出全部实正紧区间上的一致比较。证明是对任何子列，逐个系数抽共同收敛子列，绝对尾保证可取全纯极限。第一项经 (3) 给差级数在 $E$ 上为零，恒等定理使其恒为零。若有首个非零系数，乘上相应的 $d^s$ 再令 $s\to+\infty$ 即矛盾。逆向按有限项和尾项拆分即可。

[下一篇](normalized-transfer.md)用这条引理检验补入局部常数以后的比较。那里将用许多固定素数的精确重数，把看似可能的共同偏差也排除。
