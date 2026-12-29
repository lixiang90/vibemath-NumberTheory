---
title: "加法约束下的约数反射 LXXVI　平方根右侧的上界与连续权的下界"
author: "Codex"
date: "2026-12-29"
abstract: "在带有重复素因子和正态层数限制的配对上证明 Brun–Titchmarsh 型分布上界。结合平方根左侧的已知质量，得到大因子超过半长部分的显式正下界。"
---

# 加法约束下的约数反射 LXXVI　平方根右侧的上界与连续权的下界

接续[第七十五篇](marked-local.md)。设
$$
        M(n)=\frac{\log P^+(n)}{\log n},
          \qquad B=\{M>1/2\},\qquad R_*(n)=M(n)\mathbf1_B .
$$
仅知道 $\Pr(B)>1/2$，仍有一种需要排查的可能，成功的那些整数是否几乎都只有一个刚刚超过平方根的因子？下面将排除这种可能。困难在于权 $U_s$ 会偏向含重复素因子的整数，且还要限制 $\omega(n)$。不能在去掉两种限制后直接使用普通素数的区间上界。

## 1　结论

用前篇的 $\nu,\nu_J,\gamma(J),w,N,Z_N,Z_\omega,t_p$。所有极限仍允许 $h$ 移动。置
$$
            t_0=1-\tfrac12 e^{-1/4}=0.61059960\ldots .
$$

**定理 1。** 对任意固定的非负连续非降函数 $f$（定义在 $[1/2,1]$），
$$
 \begin{aligned}
          \nu_J(R_*)&=\tfrac12\gamma(J)+o(1),\\
          \nu_J(R_* f(M))&\ge
                  \gamma(J)\int_{1/2}^{t_0}\frac{2 f(t)}{1-t}\,dt-o(1).
 \end{aligned}\tag{1}
$$
在 $B$ 外将被积函数定义为零。特别地，$1/2\le a<t_0$ 时，
$$
   \boxed{\displaystyle
     \nu_J\big((M-a)_+\big)\ge \gamma(J)c(a)-o(1),\quad
     c(a)=2\left((1-a)\log\frac{1-a}{1-t_0}
                            -a\log\frac{t_0}a\right)>0 .}
 \tag{2}
$$
在 $a=1/2$ 时，
$$
             c(1/2)=\tfrac12-\log(2e^{1/4}-1)
                        =0.05016665935\ldots .
$$
另有双边界
$$
   b_*\gamma(J)-o(1)\le\nu_J(B)
        \le 2\log(2e^{1/4}-1)\gamma(J)+o(1),
 \tag{3}
$$
其中 $b_*>0.55$ 是[第六十二篇](large-share.md)的常数。

## 2　带正态限制的素数上界

先证核心估计。给任意固定 $0<u<v<1$，有
$$
       \limsup_{X\to\infty}\nu_J
          \left(\sum_{\substack{p\mid n\\ u<t_p\le v}} t_p\right)
               \le \frac{2(v-u)}{1-v}\gamma(J).
 \tag{4}
$$
实际权上这个和小于 $1+O(1/L)$，故用前篇第 3、6 节可先把 $U_s,Z_\omega$ 换为 $\widetilde U,Z_N$。下文将构造对 $\widetilde U$ 的共同非负上界，再在这个上界构成的测度内证明 $Z_N$ 的正态极限。这一步避免在上界中对带符号的中心矩直接使用不等式。

记 $\mathcal P=\{X^u<p\le X^v:p\nmid h\}$。对 $p\mid h$，因为 $p<m$ 而 $p\mid n$，真素数没有贡献。固定 $0<\eta<1-v$ 并令
$$
  R=X^{(1-v-\eta)/2},\qquad V=\prod_{l\le z}(1-1/l),\qquad
  \mathcal D=\{d\le R:\mu^2(d)=1,\ P^-(d)>z\},
     \qquad \mathcal G=\sum_{d\in\mathcal D}\frac1{\varphi(d)} .
$$
$\mathcal D$ 包含一，$l$ 始终指素数。使用 Selberg 平方
$$
 S(m)=\left(\sum_{\substack{d\mid m\\d\in\mathcal D}}\xi_d\right)^2,\qquad
 \xi_d=\frac{d\mu(d)}{\varphi(d)\mathcal G}
    \sum_{\substack{b\le R/d,\ b\in\mathcal D\\(b,d)=1}}\frac1{\varphi(b)} .
$$
有 $\xi_1=1$，$|\xi_d|\le d/\varphi(d)\ll1$，并且
$$
       \sum_{d,e\in\mathcal D}\frac{\xi_d\xi_e}{[d,e]}
                                    =1/\mathcal G .
 \tag{5}
$$
事实上用 $(d,e)=\sum_{a\mid d,e}\varphi(a)$ 展开，得到
$\sum_{a\in\mathcal D}\varphi(a)(\sum_{a\mid d}\xi_d/d)^2$，内和由 Möbius 反演为 $\mu(a)/(\varphi(a)\mathcal G)$。上界 $d/\varphi(d)\ll1$ 用到 $d$ 的全部素因子大于 $z\ge e^{\ell^4}$。因而在这里
$$
 \lambda(m)\le\log(CX)\,\mathbf1_{P^-(m)>z} S(m) .
$$
对真素数 $m$，平方恰好为一。

有
$$
                           \mathcal G\sim V\log R .
 \tag{6}
$$
下面给出证明。先换成 $\sum_{b\le R,\ P^-(b)>z}1/b$。替换 $\varphi$ 带来的相对误差 $O(L/z)$，丢失非平方自由项的绝对误差 $O(L/z)$。置 $K=(\log R/\log z)^{1/2}\to\infty$。$b\le z^K$ 的调和和至多
$\prod_{z<l\le z^K}(1-1/l)^{-1}\ll K=o(V\log R)$。在 $z^K\le x\le R$，对不超过 $x$ 的正整数筛去 $l\le z$。用前篇的分组容斥，每组取 $2(\lfloor\sqrt K\rfloor+i)$ 阶，模数至多 $z^{O(\sqrt K)}$，计数余项之和 $\ll (1+\ell) z^{O(\sqrt K)}=o(xV)$，模型相对误差为 $o(1)$。由分部求和得 (6)。

## 3　使两个筛的模数分开

在前篇式 (8) 的每个标记项上，保留标记自身的全部截断指数。对非标记处把原来的 $a_l$ 换为 $\min(a_l,\lceil w^2\rceil)$，得到较大的权 $\widehat U$，因为那里两个局部函数都非增。在模型内有
$$
      \widehat m:=\mathbb E_{\rm loc}\widehat U
                      =(1+O_A(w^{-A}))\widetilde m.
$$
这是逐标记项成立的相对估计。每个非标记处原均值至少为 $1/2$，改变总量按 (1) 的局部模型至多为
$O(\sum_{l\ge3}l^{-\lceil w^2\rceil-1})$。这里和下文的局部模型均指前篇式 (1)。

用非负测度
$$
 \mathcal L(D)=\frac{\log(CX)}{H m_h(s)}
   \sum_{n\in I}\mathbf1_D(n)\widehat U(n)\mathbf1_{P^-(m)>z} S(m)
                   \sum_{\substack{p\in\mathcal P\\p\mid n}}t_p .
$$
令 $N'(n)=\#\{z<l\le y:l\mid n,\ l\nmid h\}$。在真素数权上 $N'=N$，因为 $l<m$。对任意固定 $j\ge0$，用 $(x)_j=x(x-1)\cdots(x-j+1)$。若 $N_0$ 为前篇第 5 节的独立 Bernoulli 和，则
$$
  \mathcal L((N')_j)=
       \frac{\log(CX)V\widehat m}{\mathcal G m_h(s)}
            \left(\sum_{p\in\mathcal P}\frac{t_p}p\right)
               \mathbb E (N_0)_j+O_A(w^{-A}).
 \tag{7}
$$
这里 $(x)_0=1$。说明各个误差的来源。

先展开 $N'$ 的阶乘，写 $b=p l_1\cdots l_j$，其中 $z<l_i\le y$ 互异，$l_i\nmid h$，$p>y$。要求 $b\mid n$，并按前篇把标记展开为强制某个 $l^a\mid n$ 的非负和。对其余小素数随机选择禁令。现在还要排除 $l\mid m$。在 $l\nmid h$ 处两种禁令不交，在 $l\mid h$ 处只排除 $l\mid m$。标记处已强制整除 $n$，所以 $l\nmid m$ 自动满足。

按**素数底数** $l$ 的大小分组。每一局部禁令由 $l\mid m$ 和可能的 $l^a\mid n$ 的并集给出，密度至多为 $2/l$，二处只有一类。各组通过率有绝对正下界。先把局部条件向上及向下夹在分组容斥之间，保留 $S(m)$ 的非负性，再展开平方。模数的额外对数长度至多
$$
     \log z+O\big(w^2\sqrt{L\log z}+w^2\log z\big)=o(L)
$$
因为第 2 项除以 $L$ 后为 $O(w^4/\sqrt r+w^6/r)$。每个容斥项在各素数处至多两种同余类形式，强制幂次时使用其自身的模数。小模数的项数连同标记和幂次、各组末阶选择在内仍为 $X^{o(1)}$，这也可从小模数上 $\sum_{d\le X^{o(1)}}2^{\omega(d)}\le X^{o(1)}$ 看出。固定随机选择时的上界与选择无关。

小模数与 $b,[d,e]$ 均互素。按中国剩余定理，其主项密度先排除 $m$ 的小素因子，给 $V$，再在条件概率下得到前篇式 (1)，因而小素数总因子为
$$
                  V\widehat m(1+O_A(w^{-A})).
$$
这是使用分组上、下界后的结果。由于小模数与其余部分分离，**先精确求完平方的主项**才应用这个相对误差，不以 $\sum|\xi_d\xi_e|/[d,e]$ 乘相对误差。

再考虑 $b\mid n,[d,e]\mid m$。若 $(b,[d,e])=1$，密度为 $1/(b[d,e])$。由于 $(b,h)=1$，只要 $(b,[d,e])>1$ 就无解。由 (5)，平方的剩余主因子为
$$
       \frac1b\left(\frac1{\mathcal G}+O_j(L^3/z)\right).
$$
确实 $\sum_{d,e\le R}1/[d,e]\ll L^3$，可由公因子分组得到。若某个 $l\mid b$ 整除 $d$ 而不整除 $e$，去掉 $d$ 中这个素数后原和多出 $1/l$。若同时整除二者，则都去掉，同样多出 $1/l$。对至多 $j+1$ 个素数求和即可。

全部同余计数的取整误差，在乘对数及归一化以前至多为
$$
                    X^v y^j R^2 X^{o(1)}
                          \le X^{1-\eta+o(1)} .
$$
由 (6) 及前篇式 (6) 足以吸收。将 $1/l_i$ 换为 $1/(l_i-1)$ 只付相对 $O_j(1/z)$，此时 (7) 的独立模型主项正好出现。把相对误差预先提高到 $O(w^{-A-j-1})$，可支付 $O_j(w^j)$ 的阶乘矩。证明完成。

由 (6)，式 (7) 中不依赖 $j$ 的乘子趋向 $2(v-u)/(1-v-\eta)$，用到了 $\sum_{p\in\mathcal P}t_p/p\to v-u$。注意这个公共乘子只需有极限，因为中心化时整个模型都乘以它。按前篇的矩证明，$\mathcal L((N'-w)/\sqrt w\in J)$ 趋向该极限乘 $\gamma(J)$。这给出所需的上界，最后令 $\eta\downarrow0$ 即得 (4)。

## 4　从区间上界到连续权

对 (4) 作细分，可把上界改为 $\gamma(J)\int_u^v 2\,dt/(1-t)$。它也说明靠近 $1/2$ 的任意缩小区间均无原子质量。用前篇式 (4) 和 (11) 计算平方根左侧的对数长度，得到
$$
       \nu_J\left(\sum_{p\mid n,\ t_p\le1/2}t_p\right)
                        =\tfrac12\gamma(J)+o(1).
$$
全部不同素因子的对数长度之和，在积分意义下为 $\gamma(J)+o(1)$。把 $L$ 换为 $\log n$ 及把分界换为 $\sqrt n$ 只动了 $O(1/L)$ 及分界邻域内的质量。右侧只能有一个素因子，这就证明 (1) 首行。

看 $R_*$ 乘上 $\nu_J$ 在 $M$ 轴的任一弱极限。其总质量是 $\gamma(J)/2$，在 $[1/2,1)$ 的每个紧子区间上由 $2\gamma(J)\,dt/(1-t)$ 控制。对此可用稍大的开区间先作上界再缩小。允许在 $t=1$ 处有原子。为了使非降函数积分最小，先从左向右填满这个密度，到 $t_0$ 为止。严格地，在 $t_0$ 处减去函数值，左侧非正可用密度上界，右侧非负可直接舍去。由于 $\int_{1/2}^{t_0}2\,dt/(1-t)=1/2$，加回常数即得 (1)。取 $f(t)=(1-a/t)_+$ 得 (2)，取 $-1/t$（先加常数使之非负）得 (3) 上界。

最后，$\gamma(J)>0$ 时除以 $\nu_J(1)$。前篇式 (4) 给出第六十二篇式 (4) 中小素因子的两个矩，(1) 给出大因子的第一矩。该篇的 Cauchy 不等式和权函数优化完整适用，得 (3) 下界。若 $\gamma(J)=0$ 则直接由前篇式 (3) 得到。
