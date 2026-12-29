---
title: "从素数分布到因子分拆 IV　只剩少数大模数的固定差判据"
author: "Codex"
date: "2026-12-29"
abstract: "以一项带标记的预印本估计为明确假设。先在短余因子中标记素因子，再直接在 Möbius 模数中标记，得到固定差素数配对偏差的有符号公式。在每个大模数区间，所剩平方自由模数的比例按对数负幂趋零。最大模数仍超过普通 EH 的范围。"
---

# 从素数分布到因子分拆 IV　只剩少数大模数的固定差判据

[第三篇](end-remainder.md)把 $\lambda(n)\lambda(m)$ 的和分为局部主项、大模数项和短余因子项。[加性系列 LII](../Goldbach_TwinPrimes/multiplicative-end.md)用一项乘性函数估计消去短端。这里换用一项允许带任意余因子权的假设，**两次在不同整数上选取标记**。第一次选在 $n$ 上，第二次选在模数 $q$ 上。

## 1　结果

固定非零偶数 $\nu$，取 $X<m\le2X,\ n=m+\nu$，故 $h=-\nu,\ \sigma=1,\ I=(X+\nu,2X+\nu]$，可取 $C=3$。固定
$$
             0<\beta<\gamma<\theta<1/2,\qquad
             U=L^\beta,\quad Y=e^U,\quad Q=3Xe^{-U/2},
             \qquad L=\log X,\quad\ell=\log L.
$$
将满足 $L^\gamma\le8^j$ 与 $8^{j+1}\le L^\theta$ 的所有整数 $j$ 取出，令
$$
     \mathcal P_j=\{p:\ p\text{ 为素数},\ 8^j<\log p\le8^{j+1}\}.
$$
按 $j$ 的奇偶分两组。给定整数 $K\ge1$，若 $v$ 在同一组中至少有 $K$ 个不同的 $\mathcal P_j$ 含有它的素因子，就称 $v$ 可标记，记为 $v\in\mathcal G$。其余记为 $\mathcal B$。$K$ 固定但可能很大。全篇使用第三篇的 $A_w,f_U,D_U,R_q,E_q$。

**定理 1（依赖第 2 节的 H）。** 可取固定的 $K,B_1$，令 $Q_0=\sqrt X/L^{B_1}$，
$$
 \mathcal Q=\{Q_0<q\le Q:\ (q,\nu)=1,\ \mu^2(q)=1,\ q\in\mathcal B\}.
$$
则有
$$
 \boxed{\begin{aligned}
 \sum_{X<m\le2X}\lambda(m)\lambda(m+\nu)-X\mathfrak S(\nu)
   &=\sum_{q\in\mathcal Q}\mu(q)R_q(U)\\
   &\quad+O\left(X(1+\ell)^{2K+1} L^{\gamma-\theta}\right).
 \end{aligned}}
 \tag{1}
$$
对 $Q_0/2\le D\le Q$，无条件地有
$$
           \#(\mathcal Q\cap(D,2D])\ll D(1+\ell)^{2K}L^{\gamma-\theta}.
 \tag{2}
$$
因此在 H 下，只须在 $\mathcal Q$ 上使
$$
           \sum_{q\in\mathcal Q}(1+\log(3X/q))E_q(-\nu)=o(X)
 \tag{3}
$$
就有固定差的 Hardy–Littlewood 渐近式。仅要正比例下界时，(1) 右边的有符号和下界 $-(1-\delta)X\mathfrak S(\nu)$ 即可，$\delta>0$ 固定。取 $\nu=2$ 即适用于差二。可以使 (2) 的对数节省指数任意接近 $1/2-\beta$，但 $Q$ 仍比每个固定 $X^{1-\varepsilon}$ 大。

## 2　外部假设的准确范围

所用的 H 是 Hughes 预印本 [Theorem 12 的第二项](https://arxiv.org/pdf/2612.15815#page=5)，也见[第 2 节式 (2.2)](https://arxiv.org/pdf/2612.15815#page=8)。**本文没有独立核证这项预印本估计，以下按条件命题阅读。** [加性系列 XXXII](https://lixiang90.github.io/vibemath-NumberTheory/Goldbach_TwinPrimes/articles/marked-bands.html)用了同一输入研究给定数量的素因子。

具体地，取 $\theta<\theta'<1/2$，$0<\kappa<\min(\gamma,\theta',(1-2\theta')/3)$，带宽参数取八。每一组的 $8^j$ 按倍率 $64$ 增长。往前延至该奇偶性下不超过 $L^\kappa$ 的最大一个 $8^j$，就满足允许的起点范围 $[C_\flat\log L,L^\kappa]$，所用各带的上端对数不超过 $L^{\theta'}$。

我们只用如下部分。精度取 $200$。存在固定 $K$ 与充分大的固定 $B$，使 $w=L^B$ 时，凡同一组的 $K$ 个带组成的集合 $T$，设 $\mathcal A_T$ 为每带各取一素数的全部乘积，对任意 $|\psi(b)|\le1$，
$$
 \left|\sum_{\substack{a\in\mathcal A_T,\ b\ge1\\ X<ab-\nu\le2X}}
                 (\Lambda(ab-\nu)-\rho_w(ab-\nu))\psi(b)\right|
                      \ll X L^{-200}.
 \tag{H}
$$
这里 $\rho_w$ 为第三篇的归一化小素数模型。引用时所有被选素数的系数都取一。$B$ 可同时满足第三篇 $A=4$ 的要求。允许对余因子 $b$ 取任意权非常重要。若只知道不带权的平均值，下面的选择办法并不适用。

## 3　选一次且只选一次

对 $v\in\mathcal G$，若偶数组够用，取偶数组被占据的前 $K$ 个带，否则取奇数组被占据的前 $K$ 个，记作 $T(v)$。设 $\omega_j(b)$ 为 $\mathcal P_j$ 中整除 $b$ 的不同素数个数。给定 $T$，在 $b$ 的占据集合中加入 $T$，再按上述规则选择。定义
$$
       W_T(b)=\frac{\mathbf1_{\text{再次选出 }T}}
                    {\prod_{j\in T}(1+\omega_j(b))}.
 \tag{4}
$$
若所有带内素数在 $v$ 中的指数至多一，就有
$$
       \sum_T\sum_{\substack{a\in\mathcal A_T\\a\mid v}} W_T(v/a)
                              =\mathbf1_{\mathcal G}(v).
 \tag{5}
$$
因为对选出的每个带恰有 $\omega_j(v)$ 种选择，分母逐带抵消。**在 (4) 中不需要知道已取出的素数是什么。** 这是使 $\psi$ 只依赖 $b$ 的原因。

下面可先去掉所有被带中素数的平方整除的 $n\le3X$。这类整数至多 $O(X\exp(-L^\gamma))$ 个。每个 $n$ 的绝对权包括所有分解、选带和对数在内至多 $O(L^2\tau(n)^3)$，因为 $a$ 决定 $T$。Cauchy 不等式和固定约数矩界使这类整数的总影响为 $O_F(XL^{-F})$，$F$ 任意固定。使用 H 前可同样把它们补回。将 $\Lambda(m)$ 换成 $\lambda(m)$ 只涉及 $O(\sqrt X L)$ 个 $m$，同样可行。

还有一个共用的截断。以下两次出现的 $\psi_0(b)$ 都满足 $|\psi_0(b)|\ll L\tau(b)$。先在 $\tau(b)>L^{60}$ 处取零。全部被删项的绝对和至多
$$
   \ll L^2\sum_{n\le3X}\tau(n)^2\mathbf1_{\tau(n)>L^{60}}
    \le L^{-58}\sum_{n\le3X}\tau(n)^3\ll X L^{-51}.
$$
这里用 $\tau(n)^3\le d_8(n)$，$d_8$ 数八元有序分解。余下除以常数倍 $L^{61}$ 即可用 H。所有 $T$ 共 $O_K((1+\ell)^K)$ 种。因 $K$ 固定，恢复系数并求和的代价仍小于 $O(XL^{-4})$。

## 4　在 $n$ 上选带

先计算第三篇的 $\mathcal D(U)$。在 $n\in\mathcal G$ 上用 (5)。若 $n=ab,\ a\in\mathcal A_T,\ (a,b)=1$，每个 $p\mid a$ 都超过 $Y$，所以
$$
                D_U(ab)=(-1)^K D_U(b).
 \tag{6}
$$
直接在 $e\le Y$ 的和中提出 $\mu(a)$ 即可。取
$\psi_0(b)=(-1)^K W_T(b)D_U(b)$，按第 3 节使用 H。于是
$$
                  \sum_{n\in I\cap\mathcal G} A_w(m)D_U(n)
                         \ll X L^{-4}.
$$

对 $n\in\mathcal B$，至多占据 $2K-2$ 个带。列举这些带，在其余带中要求 $n$ 避开所有素数。由 Mertens 乘积估计，全体带的避筛因子至多常数倍 $L^{\gamma-\theta}$，删去一个带的损失有固定上界，故每种列举仍至多 $O_K(L^{\gamma-\theta})$。这些素数都位于 $(Y,X^{1/100}]$。在[第二篇引理 2](marked-selberg.md)取 $b=1,i=1,F(x)=x\chi(x)$，对 $\lambda$ 用第一行，对 $\rho_w\ll_B1+\ell$ 用第二行。把至多 $O_K((1+\ell)^{2K-2})$ 项相加即得
$$
         |\mathcal D(U)|\ll X(1+\ell)^{2K+1} L^{\gamma-\theta}.
 \tag{7}
$$
若直接用 $|D_U(n)|\le U\tau(n)$，就会在这里损失关键的对数幂。同样列举并在 $(D,2D]$ 上应用第二篇 (4) 的单类上界筛，得到 (2)。

## 5　在 $q$ 上选带

对第三篇 (4) 取 $c_q=\mu(q)\mathbf1_{\mathcal G}(q)$。先保留左边的 $A_w$，对每个模数 $q$ 用 (5)，写
$$
                q=ad,\qquad n=ab,\qquad d\mid b,\qquad n/q=b/d .
$$
除第 3 节已处理的平方外，$\mu(ad)=(-1)^K\mu(d)$。因此用于 H 的权恰为
$$
         \psi_0(b)=(-1)^K\sum_{d\mid b}
                  W_T(d)\mu(d)\, f_U(\log(b/d)).
 \tag{8}
$$
这里 $W_T$ 的自变量是 $d$。支撑条件 $q\le Q$ 由 $f_U$ 自动保证。特别是 (8) 中已没有 $a$。按第 3 节，所有可标记模数的有符号总贡献为 $O(XL^{-4})$。**这一步没有从 H 推出 $\sum |R_q|$ 的小上界。** 如果用每个 $R_q$ 的符号再乘一次，(8) 一般会重新依赖 $a$。

剩下的模数属于 $\mathcal B$。用第三篇的无条件小模数估计删去其中 $q\le Q_0$ 的部分，结合 (7) 和第三篇 (3)，结果正是 (1)。

## 6　适用范围

若普通 EH 成立，可在 (1) 中对每个固定 $\varepsilon>0$ 再删去 $q\le X^{1-\varepsilon}$，但无法直接删完。这里所需的最大模数到 $3X\exp(-L^\beta/2)$，也没有要求达到 $X/\log^D X$。[Friedlander 与 Granville 的反例](https://dms.umontreal.ca/~andrew/PDF/Equidist1.pdf)说明对靠得非常近的水平，必须分清剩余类和误差范数。

对移动偶数 $N$，取 $m=N-n,\ X=N,\ I=(N/3,2N/3]$。若将 H 改为在 $ab\in I$ 上估计 $\Lambda(N-ab)-\rho_w(N-ab)$，并有关于 $N$ 的一致常数，上述代数、避筛和主项计算都适用，(1) 中主项变为 $|I|\mathfrak S(N)$。但这一版 H 需要另证。可以把它进一步限制到 (6) 后和 (8) 中列出的两种权。要在几层的差中分辨对数次项，见[第十篇](polynomial-moduli.md)。关于这些权及分解恒等式的有限检验，见[加性系列 LIII](../Goldbach_TwinPrimes/splitting-tests.md)。
