---
title: "加法约束下的约数反射 XVI　同时排除半素数与小素因子"
author: "Codex"
date: "2026-12-28"
abstract: "在粗数上取带 Möbius 符号的约数截断。利用线性筛奇偶两列之差与 Dickman 函数的关系，证明它与任一固定因子类型配对时的显式界。移出平方根附近的半素数后，两端都只剩至少三个因子的粗合数，误差可按单侧控制。"
---

# 加法约束下的约数反射 XVI　同时排除半素数与小素因子

[第八篇](central-strip.md)在合数配对中排除了两端的半素数，但允许很小的素因子。[第十五篇](finite-detector.md)要求每个因子都大，又重新允许了半素数。本篇把两个限制一起加入。办法是允许权取正负号，在平方根稍下方截断，然后单独估计失去的那一小段。

## 1　只在粗合数上计算的配对

用[第十四篇第 1 节](rough-pairs.md)的范围和 $\Phi,T,S,\lambda$。取固定实数 $u,\eta$ 满足
$$
 0<\eta<1/4,\quad s=\eta u>2,\qquad
 t=1/2-\eta,\quad w=tu,\quad z=X^{1/u},\quad Z=X^t.
$$
这里用相同的 $X$ 定义两端的截点。令
$$
 \begin{aligned}
 H(n)&=\mu^2(n)\log n\,\mathbf1_{P^-(n)>z}
                      \sum_{\substack{d\mid n\\d\le Z}}\mu(d),\\
 D(n)&=\log n\,\mathbf1_{\{n=pq,\ Z<p<q,\ p,q\ {\rm prime}\}},\\
 Y&=\lambda+D,\qquad R=H-Y.
 \end{aligned}
$$
$R$ 可以直接在有至少三个不同素因子的平方自由粗合数上计算 $H$，其他整数一律赋零。因为对素数，截断只见一。对 $n=pq$，若 $p\le Z$，则 $q>Z$，一与 $p$ 的权抵消。其余半素数的贡献恰为 $D$。此外，若 $P^+(n)>n/Z$，则它大于 $Z$，其余因子的全部乘积小于 $Z$，故截断见到除最大素因子外所有因子的全部约数，在合数上总和为零。于是
$$
 R(n)\ne0\ \Longrightarrow\
 \begin{cases}
  \mu^2(n)=1,\qquad 3\le\omega(n)\le\lfloor u\rfloor,\\
  X^{1/u}<P^-(n)\le P^+(n)\le n/X^{1/2-\eta}.
 \end{cases}
 \tag{1}
$$
这里及下文只要求 $X$ 充分大，可依赖固定参数。

用[第十五篇第 2 节](finite-detector.md)的 Dickman 函数 $\rho$，置
$$
 \delta=u\rho(w)+\frac{uw}{s}\rho(s-1),\qquad
 \epsilon=(u^2+2u)\delta,\qquad
 \nu=\log\frac{1+2\eta}{1-2\eta}.
$$

**定理 1。** 对所允许的目标一致有
$$
 \boxed{\displaystyle
       -\epsilon-o(1)
       \le\frac{\Phi(R,R)-T}{S}
       \le 8\nu+\epsilon+o(1).}
 \tag{2}
$$
因此对任意固定 $\xi>0$，可以先取充分小的固定 $\eta$，再取充分大的固定 $u$，使 (2) 给出 $|\Phi(R,R)-T|<\xi S$。固定参数后无需让因子个数上限随 $X$ 增长。相较第十五篇的非负计数，这里的因子个数上限大得多。

例如 $u=4000,\ \eta=1/200$ 时，两端的素因子全部大于 $X^{1/4000}$，最大者至多为 $CX^{0.505}$。由[第十八篇的有理数计算](rough-tests.md)，对 $X$ 充分大有
$$
              -0.00006 S<\Phi(R,R)-T<0.16007 S .
 \tag{3}
$$
若对所需目标证明 $\Phi(R,R)\ge0.161S$，即可推出 $T\ge0.0009S$。这里没有证明这个前提。式 (3) 的左右不对称来自移出的半素数项，其符号已知。

## 2　粗数上的 Möbius 和

令 $\mathcal D$ 为满足 $d\le Z$、平方自由、全部素因子大于 $z$ 且 $(d,h)=1$ 的正整数，包括一。由第十四篇式 (3) 的第二种积分可得
$$
 \begin{aligned}
 \sum_{d\in\mathcal D}\frac{\mu(d)}{\varphi(d)}&=\rho(w)+o(1),\\
 \sum_{d\in\mathcal D}\frac1{\varphi(d)}&\le w+o(1).
 \end{aligned}
 \tag{4}
$$
确实，恰有 $j$ 个因子那部分的无符号极限为
$$
 \frac1{j!}\int_{\substack{y_i\ge1\\\sum y_i\le w}}
        \prod_{i=1}^j\frac{dy_i}{y_i}=b_{j+1}(w+1).
$$
对 $j=0$ 取一。这是对 $y_i=\log p_i/\log z$ 的素数倒数和作分部求和，$1/p_i$ 与 $1/(p_i-1)$ 之差、重复因子和整除 $h$ 的大素因子都只给 $o(1)$。因为 $u$ 固定，$h$ 的这种素因子仅有 $O_u(1)$ 个。交错求和即得第一式。第二式也可直接将求和扩大为 $z<p\le Z$ 的 Euler 乘积 $\prod(1+1/(p-1))$，由 Mertens 公式得到上界 $w+o(1)$。

## 3　保留两列筛函数的差

设 $A$ 是第十四篇第 3 节允许的因子权的有限实线性组合，按各多面体细分，使其正负部仍在该类内。记 $\|A\|_{\rm av}$ 为 $|A|$ 在单变量中的质量。允许的分割包括对数因子子集和的线性不等式。若某个子集是全部因子，可以直接按乘积区间处理。本篇 $H$ 的非平凡截点只涉及真子集。

**引理 2。** 有
$$
       |\Phi(A,H)|\le\big(\|A\|_{\rm av}\delta+o(1)\big)S.
 \tag{5}
$$
交换两端亦可。每次只需经典 $1/2$ 水平。

**证明。** 先令 $A$ 非负。展开第二端 $d\mid m$。只需 $d\in\mathcal D$。在筛掉 $p\le z$ 后，可忽略 $m$ 的平方自由条件，例外数 $O(X/z)$，每个粗数至多有 $2^{\lfloor u\rfloor}$ 个平方自由约数。这里先固定 $u$。

对每个 $d$，在 $d\mid m$ 下筛除 $p\le z$，$p\nmid h$，取共同水平 $X^{\eta-\epsilon_0}$，其中 $\epsilon_0>0$ 很小。所有出现的模数 $de\le X^{1/2-\epsilon_0}$，$d$ 只含大素因子，$e$ 只含小素因子，故模数唯一决定 $d,e$。第十四篇引理 2 证明中的分布估计因而可用于所有这些余项的绝对值之和。平均密度分解为 $1/(\varphi(d)\varphi(e))$。先用 $A$ 的实际总量，合并后再取单变量极限。

精确说，将 $d$ 分成 $\mu(d)=1$ 与 $\mu(d)=-1$ 两组，在每一组内先把 $d$ 的计数相加。令 $X\to\infty$，再令筛精度误差和 $\epsilon_0$ 趋零。以 $S$ 为单位，每组的非负总量夹在下列两个系数乘该组的 $\sum 1/\varphi(d)$ 之间，允许 $o(1)$，
$$
 \beta(A)\frac{u}{s}\big(B(s)-\rho(s-1)\big),\qquad
 \beta(A)\frac{u}{s}\big(B(s)+\rho(s-1)\big).
$$
这里 $B$ 为第十四篇式 (2) 的因子体积总和。两个系数就是同篇的 $f_\eta(u)$ 和 $F_\eta(u)$ 乘 $\beta(A)$。在筛后的非负总量中用 $\log m=\log X+O(1)$ 不影响极限。

两组相减。中点乘 (4) 的带符号和，半宽乘无符号和。由于 $B(s)/s\le1$，所得绝对值除以 $S$ 至多为
$$
        \beta(A)\left(u\rho(w)+\frac{uw}{s}\rho(s-1)\right)+o(1).
$$
最后把 $A$ 分成正负部相加，得 (5)。证毕。

## 4　把半素数的代价放到一侧

$H$ 可作为引理 2 的第一端。因为 $\omega(n)\le\lfloor u\rfloor$，固定这些因子后，每个 $d\le Z$ 都对应某组因子的对数和不超过 $t\log X$。有界多个线性不等式把空间切成固定有限块。按[第十四篇式 (3)](rough-pairs.md)，
$$
  \|H\|_{\rm av}\le\sum_{j\ge1}2^{j-1}b_j(u)
       \le\sum_{j\ge1}\frac{(2\log u)^{j-1}}{(j-1)!}=u^2.
$$
第一步用 $Z<\sqrt n$，互补约数至多入选一个。又 $\|Y\|_{\rm av}\le B(u)\le u$。所以
$$
 \begin{aligned}
 \Phi(R,R)-\Phi(Y,Y)
     &=\Phi(H,H)-\Phi(Y,H)-\Phi(H,Y),\\
 |\Phi(R,R)-\Phi(Y,Y)|&\le(\epsilon+o(1))S .
 \end{aligned}
$$
剩下的恰是非负项
$$
           \Phi(Y,Y)-T=\Phi(D,Y)+\Phi(\lambda,D).
$$
$D$ 的质量是 $\log((1-t)/t)=\nu$。因为 $t>1/4$，有 $Y\le L_4$，上式两项各至多 $(4\nu+o(1))S$，由第十四篇式 (5)、(6) 即得。合并证明 (2)。

本篇没有用第八篇的双尖截断主项。两端同取 $H$ 时，能将其中一端视作固定有限组因子条件，是排除小素因子的直接好处。若让 $u$ 随 $X$ 任意增长，分割的数量、分布估计的常数和平方自由误差都必须重估。式 (2) 不包含这种一致性。
