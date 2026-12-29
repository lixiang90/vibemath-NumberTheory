---
title: "加法约束下的约数反射 XLIII　怎样给其他斜率分配非负权重"
author: "Codex"
date: "2026-12-29"
abstract: "在乘数上使用平方约数权，求出带对数项的精确二次型。给出有限矩阵的最优解，比较只依赖约数大小的权和保留其素因子组成的权。推出每个目标上其他斜率的无条件配对下界。"
---

# 加法约束下的约数反射 XLIII　怎样给其他斜率分配非负权重

[第四十二篇](slope-balance.md)得到 $T_1+U=C_WS+o(S)$ 及 $V=(C_W-1)S+o(S)$。若 $C_W>1$，要给出 $T_1$ 的正比例下界，就希望容许的比值 $C_W/(C_W-1)$ 尽可能大。因而要把 $C_W$ 压低。本篇求解一个明确的平方权优化问题。

## 1　直积上的正交坐标

沿用前篇全部符号。只取
$$
 \mathcal R=\{r\le Z:\mu^2(r)=1,\ (r,h)=1\},\qquad
 \alpha=\tfrac14,\qquad \alpha_X=\log Z/L=\alpha-1/\ell .
$$
对 $s\nmid h$ 的素数，令
$$
      g_s=\frac1{s-1},\quad k_s=\frac{g_s}{1-g_s}=\frac1{s-2},
 \qquad v_s=\frac{\log s}{L},\qquad
      u_s(b)=\frac{g_s-\mathbf1_{s\mid b}}{1-g_s}.
$$
在平方自由数上按乘积定义 $k_r,u_r$，空乘积为一。按前篇式 (6) 的独立零一变量取期望，$u_s$ 均值为零、二阶矩为 $k_s$，因而 $\mathbb E[u_r u_d]=\mathbf1_{r=d}k_r$。这是 [Selberg 平方权的正交化](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)的一种写法。

在 $\mathcal R$ 上用实内积和平方权
$$
 \langle f,j\rangle_X=\frac{\Sigma}{L}\sum_{r\in\mathcal R}k_r f(r)j(r),\qquad
 W_f(b)=\left(\frac{\Sigma}{L}\sum_{r\in\mathcal R} f(r)u_r(b)\right)^2 .
 \tag{1}
$$
取 $\langle f,1\rangle_X=1$，则 $W_f(1)=1$，并且
$$
                Q=\mathbb E W_f=\frac{\Sigma}{L}\|f\|_X^2 .
$$
任意支撑在平方自由的 $d\le Z,(d,h)=1$ 上的实约数和，只要它在 $b=1$ 的平方为一，都可以在必要时改变整体符号后写成 (1) 中括号内的形式。因为 $u_r$ 到约数指示基的变换是对角元非零的三角矩阵。

## 2　带对数项的矩阵

写 $t_r=\log r/L$。定义
$$
 \begin{aligned}
 (K_X f)(r)={}&\left(t_r-\sum_{s\mid r}k_s v_s\right)f(r)
             -\sum_{s\mid r}v_s f(r/s)\\
             &-\sum_{\substack{s\nmid rh\\rs\le Z}}k_s v_s f(rs),
       \qquad A_X=1-K_X .
 \end{aligned}
 \tag{2}
$$
这里 $s$ 只取素数，算子中的 $1$ 表示恒等。第一项看约数大小，第二项删掉一个素因子，第三项加入一个素因子。由于 $k_{rs}=k_r k_s$，加入与删去互为伴随。

**定理 1。** 对 $W_f$ 有精确恒等式及有限维极值
$$
 \boxed{\displaystyle
    C_{W_f}=\langle f,A_X f\rangle_X,\qquad
    C_{\min}(X,h)=\frac1{\langle 1,A_X^{-1}1\rangle_X}.}
 \tag{3}
$$
第二式对充分大 $X$ 成立，最优向量为 $A_X^{-1}1$ 除以内积 $\langle 1,A_X^{-1}1\rangle_X$。最优性只限于 (1) 的平方权族和前篇所取的截断尺度。

证明时对一个素数 $s$ 将括号内未归一化的约数和写成 $F+u_sG$，$F,G$ 都不含坐标 $s$。前篇的 $Q_s$ 为
$$
 Q_s=(\Sigma/L)^2 k_s\,
                \mathbb E\big[(1-k_s)G^2-2FG\big].
$$
这是因为 $s\nmid b$ 时 $u_s=k_s$，而无条件二阶矩为 $k_s$。于是 $Q_{\log}=\sum_s(\log s)Q_s$。在其余坐标上用正交性，$G^2$ 产生 $t_r-\sum_{s\mid r}k_s v_s$，$FG$ 产生上下两条相反方向的边。代入 $(LQ-Q_{\log})/\Sigma$ 即得第一式。

由 $0<k_s\le1$ 及 $\sum_{s\le z,\,s>2}(\log s)/(s-2)\le\log z+O(1)$，第 $r$ 行绝对和至多
$$
          t_r+t_r+(\alpha_X-t_r)+O(1/L)\le2\alpha_X+O(1/L).
$$
所以 $\|K_X\|_{\infty\to\infty}\le1/2+o(1)$，自伴性给出同样的二范数界。$A_X$ 正定。用 $\langle f,1\rangle_X=1$ 和正定二次型的 Cauchy 不等式，得到极值及取等条件。

## 3　归一化与系数大小

给出后文所需的一致估计。对 $1\le y\le X$，
$$
 \sum_{\substack{r\le y\\(r,h)=1}}\mu^2(r) k_r
                     =\frac{\log y}{\Sigma}+O((1+\ell)^{O(1)}).
 \tag{4}
$$
左侧只在平方自由数上求和。将被加函数写成 $n\mapsto1/n$ 与乘法函数 $a$ 的卷积。$s\mid h$ 时 $a(s)=-1/s$，其余高次幂取零。$s\nmid h$ 时
$$
       a(s)=k_s-1/s,\qquad a(s^2)=-k_s/s,
       \qquad a(s^j)=0\ (j\ge3).
$$
于是 $\sum a(n)=1/\Sigma$。$\sum|a(n)|(1+\log n)$ 为 $(1+\ell)^{O(1)}$，因非例外部分绝对收敛，例外部分只用 $\prod_{s\mid h}(1+1/s)\ll 1+\ell$ 和 $\sum_{s\mid h}\log s/s\ll1+\ell$。用调和级数求和，尾部以 $\log y\le\log n$ 控制，得 (4)。同理 $\Sigma\ll1+\ell$。故 $\|1\|_X^2=\alpha+o(1)$。

最优向量由几何级数给出，分子在无穷范数下一致有界，分母由二范数界及 (4) 有固定正下界。因此 $\sup_r |f(r)|\ll1$。对任何这样的 $f$，将 (1) 中的括号展开成约数和，$d$ 项系数的绝对值至多
$$
          \frac{\Sigma}{L}\|f\|_\infty
             \prod_{s\mid d}(1+k_s)\sum_{r\in\mathcal R}k_r
                \ll \tau(d).
$$
平方后每个最小公倍数的系数仍至多为固定约数幂，截断在 $Z^2$。故最优向量确实满足第四十二篇的全部假设，而非只对形式二次型可用。

## 4　只看约数大小会得到什么

先限 $f(r)=F(t_r)$，$F$ 固定连续，$\int_0^\alpha F(t)\,dt=1$，再用实际内积归一化。由 (4)，(2) 中对角修正项 $\sum_{s\mid r}k_s v_s=o(1)$ 一致成立。删去和加入两个方向在二次型中合计趋于
$$
         2\int_0^\alpha F(u)\int_0^{\alpha-u}F(u+v)\,dv\,du=1.
$$
具体地，先以加入方向求和。Mertens 公式使 $k_s v_s$ 在 $v_s$ 轴上趋于长度测度，删掉 $s\mid rh$ 的质量至多 $O((1+\ell)/L)$。再对 $r$ 用 (4) 和分部求和。连续函数可用阶梯函数一致逼近。得到
$$
            C_{W_f}=1+\int_0^\alpha(1-t)F(t)^2\,dt+o(1).
 \tag{5}
$$
常值 $F=1/\alpha$ 给出 $4.5$。由 Cauchy 不等式，这个连续函数族的最小极限为
$$
        1+\frac1{\log(4/3)},\qquad
        F(t)=\frac1{(1-t)\log(4/3)} .
$$
相应的临界比值是 $1+\log(4/3)=1.28768207\ldots$。[下一篇](slope-constant.md)将证明保留素因子组成后可以严格提高它，改进幅度很小但可以用有理数分辨。

## 5　一个不依赖待证上界的推论

取式 (1) 中归一化的常值向量，记其权为 $W_0$。在所有 $n\in I$ 上有
$$
                   \lambda(n)\le (L+O(1))W_0(n)
$$
其中取固定的正上界常数即可。因为若 $n$ 为素数，它大于 $Z$，于是 $W_0(n)=1$。用第四十二篇第 2 节的分布估计和 (4)，
$$
             T_1\le(4+o(1))S.
$$
这里的四来自 $L\,\mathbb EW_0/\Sigma=1/\|1\|_X^2$。将这个界用于另一组权的总量，得
$$
           (C_{W_f}-4-o(1))S\le U\le (C_{W_f}+o(1))S.
$$
特别是后文的最优权对每个目标都给出 $U\ge0.47589 S$，充分大时成立。这个加权下界只计 $b\ge2$、$p>Y$ 的真素数对。它与希望得到的 $U$ 的单侧上界方向不同，不能用来断言 $T_1>0$。
