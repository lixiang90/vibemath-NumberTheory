---
title: "素数端的截断内积 I　两个截断乘积在可逆类中的均值"
author: "Codex"
date: "2027-01-01"
abstract: "在平方根的同一侧取两个任意截断。给出乘积在短模数可逆类上的显式主项和平均余项。最小公倍数接近区间长度时，改在一个长因子上使用 Möbius 函数的分布定理。"
---

# 素数端的截断内积 I　两个截断乘积在可逆类中的均值

给一个整数 $v$，记
$$
                D_r(v)=\sum_{d\mid v,\ d\le r}\mu(d).
$$
[上一组](../Elliott–Halberstam/signed-maximal.md)控制了这些函数在全体整数上的内积。现在只保留 $t\pm cv$ 为素数的点。直接在旧界上使用素数权会损失一个对数。我们的做法是先算 $D_rD_s$ 在小模数可逆类里的平均，再在二次型外面加筛。这两步的次序重要，因为单个乘积有符号。

本组是研究稿，尚未经独立审定。关于截断 Möbius 约数和的矩可参阅 [Granville、Koukoulopoulos、Maynard](https://arxiv.org/abs/1606.06781)，关于素数与筛权的混合求和可参阅 [Goldston、Pintz、Yıldırım](https://arxiv.org/abs/math/0508185)。下文给出本组用到的估计及推导，不主张优先权。

## 1　两个主项

取 $J\subset[X/2,5X/2]$ 为区间，$L=\log(4X)$，$1\le r,s\le4X$。只在本篇要求 $r,s$ 同在 $\sqrt X$ 的一侧，等号可归任一侧。以 $i=0$ 表示两者都小于等于 $\sqrt X$，以 $i=1$ 表示两者都大于等于 $\sqrt X$。对 $y\in J$，用下表规定两个约数的范围以及附加因子。

| $i$ | 对 $g,a,b$ 的限制 | $U_i(g,a,b)$ | $b_i(\ell)$ |
|---|---|---|---|
| $0$ | $ga\le r,\ gb\le s$ | $\mu^2(g)\mathbf1_{(ab,g)=1}$ | $1$ |
| $1$ | $ga<y/r,\ gb<y/s$ | $\zeta(2)^{-1}\prod_{p\mid ab}p/(p+1)$ | $\prod_{p\mid\ell}(1-p^{-2})^{-1}$ |

令 $\mathcal R_i(y)$ 包括表中范围以及 $g,a,b\ge1,\ (a,b)=1$，定义
$$
 \begin{aligned}
 K_i(\ell;y)
  &=b_i(\ell)\sum_{(g,a,b)\in\mathcal R_i(y)}
    \frac{\mu(a)\mu(b)}{gab} U_i(g,a,b)\mathbf1_{(gab,\ell)=1},\\
 E_i(\ell,\xi)
  &=\sum_{\substack{v\in J\\v\equiv\xi\bmod\ell}} D_r(v)D_s(v)
                      -\frac1\ell\int_J K_i(\ell;y)\,dy .
 \end{aligned}                                                     \tag{1}
$$
核也依赖 $r,s$。$\xi$ 限于可逆类。模一按唯一的类处理。

**定理 1。** 对固定 $A,B>0$，一致有
$$
 \boxed{\displaystyle
  \sum_{\ell\le X^{1/100}}\mu^2(\ell)\tau(\ell)^B
       \max_{(\xi,\ell)=1}|E_i(\ell,\xi)|\ll_{A,B} X L^{-A}.}        \tag{2}
$$
右侧与两个截断、区间无关。下文甚至允许对每个模数在绝对值内再取同侧截断和区间的最大值。$\tau$ 是正约数个数。此处选择的水平只为[下一篇的上界筛](prime-restriction.md)留出固定正次幂。

## 2　要用的单变量估计

记 $Q=X^{1/100}$。若 $X^{2/5}\le N\le 4X$，$M\le 20X^2$ 为正整数，则
$$
 \sum_{\ell\le Q}\mu^2(\ell)\tau(\ell)^B
 \max_{\substack{(\xi,\ell)=1\\I\subset[N,2N]}}
 \left|\sum_{\substack{a\in I\\a\equiv\xi\bmod\ell\\(a,M)=1}}\mu(a)\right|
                 \ll_{A,B} N L^{-A}.                              \tag{3}
$$
最大值中的 $I$ 为区间。$M$ 先固定，可以与 $N$ 一起变化。

说明所用的经典输入。无 $(a,M)=1$ 限制的版本可用[上一组的可逆类估计](../Elliott–Halberstam/signed-local.md)第 2 节。其依据是 [Granville–Shao 定理 1.1(b)](https://arxiv.org/pdf/1706.05710#page=3) 和经典素数 Bombieri–Vinogradov 定理。对 $\mu$，其逆为常数函数一，素数限制为负的素数指标。Siegel–Walfisz 条件用 [Davenport 的一致指数和估计](https://www.numdam.org/item/10.5802/aif.2401.pdf#page=4)。把类平均还原为原始和时，在 $\sum_{(a,\ell)=1}\mu(a)$ 中使用下述卷积和素数定理，乘 $1/\varphi(\ell)$ 后求和。端点最大值用步长为长度除以充分高对数幂的网格。固定约数幂用 Cauchy 和每类的平凡计数吸收。

具体地写 $d\mid M^\infty$ 表示 $d$ 的每个素因子都整除 $M$。有
$$
      \mu(a)\mathbf1_{(a,M)=1}
           =\sum_{\substack{d\mid a\\d\mid M^\infty}}\mu(a/d).
$$
若 $(d,\ell)>1$，可逆类中没有项。对 $d\le X^{1/10}$ 用长度 $N/d$ 的无额外限制版本，此时 $Q$ 远小于平方根除以任意固定对数幂。求和只损失 $\prod_{p\mid M}(1-1/p)^{-1}\ll L^{O(1)}$。对更大的 $d$ 用每类计数 $O(N/(d\ell)+1)$。取 $\theta=1/\log L$，则
$$
 \sum_{d\mid M^\infty}d^{-1+\theta}\ll L^{O(1)},\qquad
 \#\{d\le 2N:d\mid M^\infty\}\ll N^{1/10}X^{o(1)} .
$$
前式将 $p\mid M$ 在 $L^2$ 处分开，小素数用 Mertens 估计，大素数至多 $O(L)$ 个。后式取指数 $1/10$，将 $\prod_{p\mid M}(1-p^{-1/10})^{-1}$ 估为 $O_\epsilon(M^\epsilon)$。故倒数尾和节约 $X^{-\theta/10}$，所有加一项也可忽略。这证明 (3)。

还要用 $\rho(a)=1$ 或 $\rho(a)=\prod_{p\mid a}p/(p+1)$ 时的估计
$$
 \max_{I\subset[N,2N]}
   \left|\sum_{\substack{a\in I\\(a,M)=1}}\mu(a)\rho(a)/a\right|
                         \ll_A L^{-A}.                            \tag{4}
$$
把 $\mu(a)\rho(a)\mathbf1_{(a,M)=1}$ 写成 $\mu$ 与一个乘法函数的卷积。后者在 $p^j,\ j\ge1$ 的系数是 $1-\rho(p)\mathbf1_{p\nmid M}$。在指数 $1-\theta$ 处其绝对级数仍为 $O(L^{O(1)})$，因为额外局部项为 $O(p^{-2+\theta})$。对小卷积变量用素数定理，大变量用同一尾界，再分部求和即得。

## 3　最小公倍数较小的部分

小截断直接写两个约数为 $ga,gb$，其中 $(a,b)=1$。令 $v=gabk$。两个 Möbius 值相乘为 $\mu(a)\mu(b)U_0(g,a,b)$。若 $c_0=gab$ 不与 $\ell$ 互素，没有可逆类贡献。否则 $k$ 处在一个可逆类中，区间计数为长度除以 $\ell$ 加 $O(1)$。

大截断用 $D_r(v)=-\sum_{d\mid v,\ d<v/r}\mu(v/d)$。将两个互补约数写成 $ga,gb$，此时
$$
  \mu(v/(ga))\mu(v/(gb))
              =\mu(a)\mu(b)\mu^2(k)\mathbf1_{(k,ab)=1}.
$$
在 $k$ 的指定可逆类中，$k\le N_0$ 时 $\mu^2(k)\mathbf1_{(k,ab)=1}$ 的和为
$$
  \frac{N_0}{\ell\zeta(2)}
       \prod_{p\mid ab}\frac p{p+1}\prod_{p\mid\ell}(1-p^{-2})^{-1}
       +O(\sqrt{N_0}\,\tau(ab)).
$$
这里 $(gab,\ell)=1$。展开平方因子 $j^2\mid k$，仅留 $(j,ab\ell)=1$，再对 $ab$ 的约数容斥，计数及延长主项均给出上式误差。两条严格不等式只把 $k$ 切成一个区间。两种情形换元 $y=c_0 k$ 都得到 (1) 的主项。

限制 $c_0\le X^{19/20}$，误差总和对每个模数至多为
$$
 \ll\sum_{gab\le X^{19/20}}\tau(ab)\sqrt{X/(gab)}
                  \ll X^{39/40} L^{O(1)} .
$$
最后一步用固定约数幂的平均界。再付 $Q L^{O(1)}$ 仍有幂节约。

## 4　最小公倍数较大的部分

当 $gab>X^{19/20}$ 时，$ga,gb\le 3\sqrt X$ 给出
$$
     g\le9X^{1/20},\quad a,b>X^{9/20}/3,\quad
                    k\le3X^{1/20}
$$
其中 $k$ 的界只用于实际计数。此时整数点可能只有一个。分别估计整数和及准备补回的主项。

**实际和。** 固定 $g,b,k$，要求 $(gbk,\ell)=1$，否则整组消失。变量 $a$ 落在可逆类 $\xi(gbk)^{-1}$ 中。小截断余下的权是 $\mu(a)\mathbf1_{(a,bg)=1}$ 乘一个有界常量，大截断为 $\mu(a)\mathbf1_{(a,bk)=1}$ 乘一个有界常量。大截断的两条限制化为 $bk>r,\ ak>s$，所以连同区间条件仍只需对 $a$ 取区间。用二倍分段及 (3)。对每组，有效长度参数之和 $\ll X/(gbk)$。先对模数求和再对这些组求和，总界为
$$
         \ll_A XL^{-A}\sum_{g,b,k\le 3X}\frac1{gbk}.
$$
任意多出的对数可在 (3) 预留。

**积分主项。** 固定 $y,g,b,\ell$。若 $(gb,\ell)>1$ 则为零。其余情况下对 $a$ 使用 (4)，小截断取 $M=bg\ell$，大截断取 $M=b\ell$。因 $(a,b)=1$，大截断中关于 $a$ 的因子恰是 (4) 的第二种 $\rho$。二倍分段后每一段都有任意对数节约。剩余的 $1/(gb\ell)$、$b_i(\ell)\le\zeta(2)$、约数幂和段数至多损失固定对数幂。最后对 $y$ 积分得同样结论。证明中所有区间最大值都位于 (3)、(4) 允许的位置。这就证明了 (2)。

两截断在平方根异侧时，上述两个乘积公式不能直接拼接。[下一篇](prime-restriction.md)只在同侧算内积，随后在非负二次型上合并两侧。
