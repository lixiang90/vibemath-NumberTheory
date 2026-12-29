---
title: "加法约束下的约数反射 LI　从两个平移的 ζ 函数之比得到正的奇数层"
author: "Codex"
date: "2026-12-29"
abstract: "对 ζ 函数商取卷积对数，再取反对称部分。得到一族逐整数成立的正权恒等式，直接连接素数与三、五、七等奇数次卷积。在参数零处只剩三重卷积。给出随参数变化的单个有符号模数误差，并且在普通 EH 下只需证明某一正权的下界。"
---

# 加法约束下的约数反射 LI　从两个平移的 ζ 函数之比得到正的奇数层

[第五十篇](fragmentation.md)逐层考察因子个数，证明时允许层数任意大。能否用**一次** Möbius 反演，把素数直接和一批非负的奇数层比较？引入正实参数后，ζ 函数商的卷积展开给出了这样的公式。它还允许单独抽出第三层。

## 1　逐整数的正权

令 $J=\log n$，$n\ge2$。先取 $t>0$，
$$
 \begin{aligned}
  B(t)&=1-\frac{2\tanh(t/2)}t,\qquad
  f_t(x)=\frac12+
    \frac{x-1/2-\sinh(t(x-1/2))/(t\cosh(t/2))}{B(t)},\\
  H_z(v)&=(v^{z/2}-v^{-z/2})\frac{\Lambda(v)}{\log v}
               \quad(v\ge2),\qquad H_z(1)=0,\\
  W_t(n)&=\frac{J}{t\cosh(t/2) B(t)}
             \sum_{\substack{k\ge3\\ k\ {\rm odd}}}
                      \frac{H_{t/J}^{*k}(n)}{k!}.
 \end{aligned}
 \tag{1}
$$
$*$ 为 Dirichlet 卷积。每个 $n$ 先固定 $z=t/J$，再让卷积中所有因子使用同一个 $z$。和实际上为有限和。$B(t)>0$，$W_t(n)\ge0$，素数处 $W_t(n)=0$。在零处定义
$$
               f_0(x)=3x^2-2x^3,\qquad
               W_0(n)=\frac{2(\Lambda*\Lambda*\Lambda)(n)}{(\log n)^2}.
$$

**定理 1。** 对所有 $t\ge0$，
$$
        \boxed{\Lambda(n)-W_t(n)
               =J\sum_{d\mid n}\mu(d) f_t\left(\frac{\log(n/d)}J\right).}
 \tag{2}
$$
在 $[0,1]$ 上，$f_t$ 非降，$f_t(0)=0,\ f_t(1)=1$，且
$$
                 f_t'(0)=f_t'(1)=0,\qquad f_t(1-x)=1-f_t(x).
 \tag{3}
$$
两端的一阶导数都为零。一端负责使短余因子可截断，另一端负责使连续主项消失。

**证明。** 对固定实数 $z$，在绝对收敛的右半平面用 Euler 乘积，
$$
     \frac{\zeta(s-z/2)}{\zeta(s+z/2)}
           =\exp\left(\sum_{v\ge2}\frac{H_z(v)}{v^s}\right).
$$
比较 $n$ 处系数，左边是 $\sum_{d\mid n}\mu(d)e^{z(\log(n/d)-J/2)}$。以 $-z$ 替换 $z$ 后相减再除以二，得
$$
        \sum_{d\mid n}\mu(d)\sinh\big(z(\log(n/d)-J/2)\big)
                   =\sum_{k\ {\rm odd}}\frac{H_z^{*k}(n)}{k!}.
 \tag{4}
$$
将 $z=t/J$ 代回去。常数项被 $\sum_{d\mid n}\mu(d)=0$ 消去，线性项给 $\Lambda(n)$。$k=1$ 的项为 $2\sinh(t/2)\Lambda(n)/J$，故提取 $B(t)$ 后正好是 (2)。由 $B(t)=t^2/12+O(t^4)$、$H_z(v)=z\Lambda(v)+O_v(z^3)$ 和 Taylor 展开得到零处公式。直接求导得
$$
          f_t'(x)=\frac{1-\cosh(t(x-1/2))/\cosh(t/2)}{B(t)},
$$
故 (3) 成立。证毕。

**平方自由的例子。** 若 $n=p_1\cdots p_k$，各因子不同，$k\ge2$，则 $k$ 偶时 $W_t=0$，$k$ 奇时
$$
        W_t(n)=
       \frac{2J}{t B(t)(1+e^{-t})}
               \prod_{p\mid n}(1-e^{-t\log p/J}).
 \tag{5}
$$
若 $k=3$，零处给 $12\prod_{p\mid n}\log p/J^2$。一般整数要按 (1) 计算，不能只看 $\Omega(n)$ 的奇偶。例如 $p^4$ 也能分成三个素数幂。

## 2　一个带符号的分布误差

仍用 [EH 系列 II](../Elliott–Halberstam/marked-selberg.md) 的 $I,m=h+\sigma n,S,L,\ell,E_q(h)$，以及 $T_1=\sum_{n\in I}\lambda(n)\lambda(m)$。取
$$
           3\ell\le U\le L/100,\qquad t\ge0,\quad tU\le L,
                \qquad Q=CX e^{-U/2}.
$$
取 [EH 系列 III](../Elliott–Halberstam/end-remainder.md) 的 $\chi$。在 $x\in I$ 令 $J_x=\log x,\ v=\log(x/q)$。对 $v\ge0$ 写
$$
             G_q(x)=J_x f_t(v/J_x)(1-\chi(v/U)),
$$
对 $v<0$ 取零。设
$$
      \mathcal E_t(U)=\sum_{\substack{q\le Q\\(q,h)=1}}\mu(q)
        \left(\sum_{\substack{n\in I\\q\mid n}}\lambda(m)G_q(n)
                 -\frac1{\varphi(q)}\int_I G_q(x)\,dx\right).
 \tag{6}
$$

**定理 2（无条件）。** 有某个固定 $D$ 使
$$
 \boxed{
      T_1-\sum_{n\in I}\lambda(m)W_t(n)
        =\mathcal E_t(U)+
           O\left(S\,\frac{(1+t)(U+(1+\ell)^D)}{L}\right).
      }
 \tag{7}
$$
每个模数括号的模至多 $O((1+\log(CX/q))E_q(h))$，常数一致于上述 $t,U$。因而可用经典分布定理删除 $q\le\sqrt X/L^{B_1}$，任取固定精度并相应增大 $B_1$。剩余部分只用可逆类 $h$，且只出现一次 Möbius 符号。

**证明。** 在 (2) 中先删掉 $\log(n/d)\le U$ 的光滑短端。具体地用
$$
        F_n(u)=\frac{LJ}{(1+t)U^2}\, f_t(Uu/J)\chi(u).
$$
这族函数支撑在 $[-2,1]$，每一阶导数有一致的上界。事实上 $0\le t\le1$ 可用可去奇点后的光滑性。$t\ge1$ 时，在 $-2U/J\le x\le U/J$ 上有 $|f_t^{(j)}(x)|\ll_j(1+t)^{j-1}$，$j\ge2$，因为 $tU/J=O(1)$。零阶和一阶再由 (3) 在零端积分得到。故按 EH 系列 II 引理 2 的 (6) 取 $i=2,b=1$，再乘 $(1+t)/L$，所删总贡献为 $O(S(1+t)U/L)$。

长端正是 (6) 中各个实际和。若 $(q,h)>1$，第二端不能为素数。对每个积分点 $x$ 固定 $J_x$，考察函数
$$
                v\longmapsto J_x f_t(v/J_x)(1-\chi(v/U)).
$$
在 $v<0$ 取零，$v>J_x$ 可按 $J_x$ 处二次 Taylor 多项式延长。其二阶导数上界为 $O((1+t)/L)$。在截断区 $v\asymp U$，这是用 $f_t'(0)=f_t(0)=0$ 吸收截断导数得到的。在 $v=J_x$ 处一阶导数为零。因此 EH 系列 II 的主项公式 (8) 只有误差，积分后为 $O(X(1+\ell)^D(1+t)/L)$。$\Lambda(n)$ 换为 $\lambda(n)$ 的代价为 $O(\sqrt X L^3)$。这就证明 (7)。

最后 $\|f_t'\|_{\infty,[0,1]}\ll1$，因而 $|G_q|\ll v$（$v\ge0$）。沿 $J_x=\log x$ 求导，$v=J_x-\log q$，导数一致有界，截断导数的代价也由 $v\asymp U$ 吸收。分部求和给出所述的逐模界。

## 3　直接用于和、差及第三层

**推论 3（假定第五十篇的 E）。** 对每个固定 $t\ge0$，
$$
             T_1=\sum_{n\in I}\lambda(m)W_t(n)+o(S).
 \tag{8}
$$
取 $U=\varepsilon L$，$\varepsilon>0$ 充分小且固定。(E) 使 (6) 为 $o(X)$，再令 $\varepsilon\downarrow0$。只对这个特定的有符号总和有相同精度，也能使用该推导。取 $t=0$，
$$
           \frac{T_1}S=2\mathcal M_3(1)+o(1).
 \tag{9}
$$
这里三重卷积中去掉高次幂可用第五十篇第 3 节的办法。更具体地，若某个高次幂大于 $X^{1/6}$，用其倒数尾和及平凡对数幂界即够。若所有高次幂都不超过 $X^{1/6}$，三者至多有两个是高次幂。对只有一个高次幂 $v$ 的情形，指定较大者最后求和，在斜率 $vp$ 上用 [EH 系列 II 式 (5)](../Elliott–Halberstam/marked-selberg.md)，再用 $\sum_{p\le CX}a(p)\log p/p\ll L$ 和 $\sum_v a(v)\Lambda(v)/v\ll1$（$v$ 只取高次幂）。除以 $L^2$ 后为 $O(S/L)$。若有两个小高次幂，直接对两者求收敛的倒数和，最后一个素数用同一斜率上界即可。将 $J^{-2}$ 换为 $L^{-2}$ 利用 (8) 的非负总量界。

对于 $h=2,\sigma=1$，(8) 右端的一个正比例下界即可给出孪生素数的正比例下界。对于每个偶 $N$ 取 $h=N,\sigma=-1,I=(N/3,2N/3]$，同样的逐目标结论适用于哥德巴赫。**(8) 本身不提供该下界。** 若只知道某个固定水平 $X^\theta$ 的分布，且 $\theta$ 足够接近一，可以在上述范围取 $U/L>2(1-\theta)$ 并留固定余量，使 (6) 可估，但 (7) 中 $\asymp U/L$ 尺度的误差须保留，不能再任意缩小。

## 4　允许哪些参数增长

若有指定类分布估计直到 $CXe^{-U/2}$，且 $U\ge L^\alpha,\ \alpha>0$，只要 $(1+t)U/L\to0$，(8) 对这样的变动 $t$ 仍成立。由 (5)，此时大于 $\exp(J/t)$ 的素因子对乘积的抑制逐渐减弱，小于此尺度的因子则保留 $\log p$ 的影响。这个转变把固定因子层与[短余因子](multiplicative-end.md)放在同一条公式中。普通 EH 并未给出任意这种移动水平。有限等式和三重卷积的复算见[第五十三篇](splitting-tests.md)。
