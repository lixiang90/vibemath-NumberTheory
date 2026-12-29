---
title: "加法约束下的约数反射 LXXI　固定次数与增长次数之间的奇偶障碍"
author: "Codex"
date: "2026-12-29"
abstract: "构造非负权表。指定类的分布延伸到接近全长的模数，增长次数的大因子主项保持不变，固定次数的各奇数层却可在零和两倍主项间变化。给出所用 Möbius 平均估计的证明。"
---

# 加法约束下的约数反射 LXXI　固定次数与增长次数之间的奇偶障碍

[第六十九篇](fixed-layers.md)在短目标区间内给出了固定次数下界，差二仍可能例外。能否从指定剩余类的 EH、增长次数的主项和带小素因子的检验中排除这一可能？我们用一个明确的模型检查这些输入。只替换一端的素数权，另一端的素因子、分解、$\Lambda$ 及 $W_{r,k}$ 全部照旧。

经典筛法的奇偶例子用 $1\pm\mu$ 或 $1\pm(-1)^\Omega$ 区分两类整数。这里把改变限制在一个随尺度变化的粗数集合上，使两种极限次序产生不同答案。关于规定筛限上的奇偶问题，另见[相关预印本](https://arxiv.org/abs/2612.09989)。以下不引用其中的定理。

## 1　同一张表上的四项比较

固定非零偶差 $h$，$n\in I\subset[cX,CX]$，$m=n+h$，$H=|I|\asymp X$。记
$$
 \begin{gathered}
    L=\log X,\quad \ell=\log L,\qquad
    Z=\sqrt L\,e^{-\sqrt\ell},\quad z=e^Z,\quad w=z,\quad
    U=Z\ell^2,\qquad Q=Xe^{-U},\\
    \rho_w(m)=\prod_{p\le w}\frac{\mathbf1_{p\nmid m}}{1-1/p},
     \qquad \mu_z(n)=\mu(n)\mathbf1_{P^-(n)>z},\\
    a_\xi(m)=\rho_w(m)(1+\xi\mu_z(m-h)),\qquad -1\le\xi\le1 .
 \end{gathered}
$$
这是依赖 $X,h$ 的非负权，$a_\xi\ll Z$。它不要求 $m$ 是素数。以下结论只在所写的模型内使用。

**定理 1。** 以下同时成立。

**一、指定类分布。** 对任意固定 $A>0$，
$$
 \sum_{\substack{d\le Q\\(d,h)=1}}
      \sup_{J\subset[cX,CX]}
      \left|\sum_{\substack{n\in J\\d\mid n}}a_\xi(n+h)
                                 -\frac{|J|}{\varphi(d)}\right|
                                      \ll_A XL^{-A}.
 \tag{1}
$$
$J$ 是任意子区间。这里 $U=L^{1/2-o(1)}$ 且 $U=o(\sqrt L/\ell^B)$ 对每个固定 $B$ 成立。因此 (1) 包含每个固定指数小于一的指定类检验。未声称对每模最坏剩余类成立。

**二、小因子测试。** 对任何 $|F(n)|\le1$，
$$
   \left|\sum_{n\in I}(a_\xi-\rho_w)(n+h)F(n)\right|
                  \ll X/Z=X L^{-1/2+o(1)} .
 \tag{2}
$$
若 $F$ 只在带有某个 $p\le z$ 的整数上非零，左端严格为零，甚至无需有界性。特别包含从 $\log p\le L^\gamma$ 的素数中取有限个标记的检验，$\gamma<1/2$ 固定。这里使用的是同一个筛限 $w$。

**三、固定次数。** 用 $T_1(a)=\sum_{n\in I}\lambda(n)a(n+h)$，将第六十九篇的 $Y_{r,k}^{>}$ 中 $\lambda(m)$ 换为 $a(m)$，记作 $Y_{r,k}^{>}(a)$。用 $S=H\mathfrak S(h)$。对每个固定 $r$ 和奇数 $3\le k\le r$ 有
$$
       \frac{T_1(a_\xi)}S=1-\xi+o(1),\qquad
       \frac{Y_{r,k}^{>}(a_\xi)}S=(1-\xi)B_{r,k}(1)+o(1).
 \tag{3}
$$
当 $\xi=1$ 时，$T_1(a_1)$ 逐项为零，$Y_{r,k}^{>}(a_1)\ll_{r,h} XZ/L$。

**四、增长次数。** 对固定 $\delta,\epsilon>0$，$L^{1/2+\delta}\le r\le L$，$1/2\le\alpha\le1-\delta$，一致有
$$
 \sum_{\substack{n\in I\\P^+(n)>n^\alpha}}a_\xi(n+h)
              \sum_{\substack{k\ge3,\ k\ {\rm odd}\\|k-\log r|\le\epsilon\log r}}
                       W_{r,k}(n)
       =(1+o(1)) H C_h(r/L)\log(1/\alpha).
 \tag{4}
$$
这里 $C_h$ 与[第六十五篇](harmonic-filter.md)完全相同。特别地，固定层的常数可在零与两倍之间变化，全部 (4) 的常数均不变。

## 2　短模数的 Möbius 平均

先给出证明 (1) 所需的弱形式。设 $D\le T^{1/100}$。对任意固定 $A>0$，
$$
   \sum_{d\le D}\max_{(a,d)=1}\max_{y\le T}
                \left|\sum_{\substack{n\le y\\n\equiv a\bmod d}}\mu(n)\right|
                                      \ll_A T(\log T)^{-A}.
 \tag{5}
$$
下面只用 [Davenport 的 Möbius 指数和估计](https://arxiv.org/abs/math/0606087) 和[本原特征大筛](https://kskedlaya.org/ant/chapter-18.html)推导它。

记 $l=\log T$。若 $\chi\bmod d$ 由 $\chi^*\bmod r$ 诱导，令 $\mathcal D_d$ 为只含 $d$ 的素因子的整数集。逐素数相乘给出
$$
       \sum_{n\le y}\mu(n)\chi(n)
            =\sum_{\substack{v\in\mathcal D_d\\v\le y}}\chi^*(v)
                                   \sum_{b\le y/v}\mu(b)\chi^*(b).
$$
$v>\sqrt T$ 的代价每个特征至多
$T^{3/4}\prod_{p\mid d}(1-p^{-1/2})^{-1}\le T^{3/4+o(1)}$。其余 $v$ 的倒数和 $\ll l$。用特征正交、$\varphi(rm)\ge\varphi(r)\varphi(m)$，再对 $T/v$ 作二倍分段，(5) 左端至多为
$$
    O(DT^{3/4+o(1)})+
      O\left(Tl^3\sup_{\sqrt T\le B\le 2T}
      \frac1B\sum_{r\le D}\frac1{\varphi(r)}\sum_{\chi\bmod r}^*
                \max_{y\le B}\left|\sum_{n\le y}\mu(n)\chi(n)\right|\right).
$$
例如 $v$ 固定时将内和界写成 $(T/v)$ 乘二倍段中相应最大值与段长之比，再对 $v$ 及 $d/r$ 求和。对 $r\le l^J$，将周期函数按加法特征展开，Davenport 估计给任意对数幂节省。这里 $J$ 是随后选定的大常数。

对 $R<r\le2R,\ R\ge l^J$，令 $V=B^{1/4}$，$u(n)=\mu(n)\mathbf1_{n\le V}$，$v=\mu-u$。用卷积恒等式
$$
                    \mu=2u-u*u*\mathbf1+v*(v*\mathbf1).
$$
本原非主特征的任意前缀和至多为模数，故前两项每个特征至多 $O(V+V^2R)$。除以 $\varphi(r)$ 对特征和模数求和至多 $O(VR+V^2R^2)$。最后一项为双线性和，两变量都大于 $V$，系数分别由一和 $\tau$ 控制。分成 $(M,2M],(N,2N]$ 后 $MN\le B$。用截断 Perron 公式在 $\Re s=1/\log B$、高度 $B^4$ 处切开乘积限制，截止点取半整数。误差每个盒每个特征为 $O(B^{-1})$，直接用 $|\log((\lfloor y\rfloor+1/2)/(mn))|\gg1/B$ 及约数和界。取绝对值后，所有前缀只付 $O(l)$ 的积分损失。对每个频率 Cauchy 后分别用大筛，按 $1/\varphi(r)$ 加权的单盒界至多
$$
       \ll\frac{l^4}{R}
           \sqrt{(R^2+M)M(R^2+N)N}
       \ll \frac{B l^4}{R},
$$
因为 $R^2\ll T^{1/50}\ll V$。盒、模数段只付固定对数幂，取 $J>A+20$ 即证 (5)。

## 3　粗数奇偶扰动通过指定类检验

先看 $\rho_w$ 自身。对 $n=dt$，$p\le w$ 且 $p\nmid d$ 各去掉一个类。按[第七十篇](short-growing.md)的交错容斥，截在 $2\lceil\ell^{3/2}\rceil$ 阶及相邻阶，模数和项数至多 $\exp(O(Z\ell^{3/2}))$。由于 $\log\log w=O(\ell)$，由阶乘下界，末阶的模型误差小于每个固定负对数幂。又 $Z\ell^{3/2}=o(U)$ 且 $X/d\ge e^U$，总计数误差可忽略，模型误差在 $(X/d)L^{-A}$ 以内。得到的主项
$$
          \frac{|J|}d \prod_{\substack{p\mid d\\p\le w}}(1-1/p)^{-1}
$$
与 $|J|/\varphi(d)$ 的相对差 $O(L/w)$，求和满足 (1)。

再看扰动。除非 $d$ 平方自由且 $P^-(d)>z$，否则为零。其余情形
$$
  \mu_z(dt)=\mu(d)\,\mathbf1_{(t,d)=1}\mu_z(t),\qquad
      \mathbf1_{(t,d)=1}\mu_z(t)=\mu*\mathbf1_{\mathcal D}(t),
$$
其中 $\mathcal D$ 的允许素数为 $p\le z$ 或 $p\mid d$。写 $T=C'X/d$，$C'>C+1$。筛 $dt+h$ 时先略去 $p\mid h$，因为在扰动的支撑上 $t$ 粗且 $P^-(d)>z=w$。现在将 $t=va$，$v\in\mathcal D$，系数为 $\mu(a)$。此后不再恢复已经略去的筛素数。

**先分段再作容斥。** 对每个 $v\le\sqrt T$，筛 $dva+h$，若 $p\mid v$ 则该素数的禁类自动不出现。其余筛素数每个给 $a$ 一个可逆类。将容斥截在 $2\lceil\ell^{3/2}\rceil$ 阶，截断误差的绝对值由此阶与低一阶之差控制。即使乘上 $\mu(a)$，误差也至多是按未加权的 $a$ 计数所得的界
$$
          \frac{T}{v}\frac{(O(\log\log w))^{2\lceil\ell^{3/2}\rceil}}{(2\lceil\ell^{3/2}\rceil)!}
                       +\exp(O(Z\ell^{3/2})).
$$
乘上 $\rho_w$ 的归一化常数 $O(Z)$ 后对 $v$ 求和，取整损失只重复 $\sqrt T$ 次，仍有任意对数幂节省。对截断后各项的和，每个筛模数只出现一次。固定 $v$ 用 (5) 一次，因为 $\exp(O(Z\ell^{3/2}))\le (T/v)^{1/100}$。利用 $\log(T/v)\gg U\ge L^{2/5}$ 以及 $\sum_{v\le\sqrt T}1/v\ll L$，所得总和 $\ll_A TL^{-A}$。

对 $v>\sqrt T$，直接在**未展开**的筛权上取绝对值。总量至多
$$
       \ll Z T\sum_{\substack{v\in\mathcal D\\v>\sqrt T}}\frac1v
       \le Z T e^{-(\log T)/(2Z)}
                   \prod_{p\le z\ {\rm or}\ p\mid d}
                                (1-p^{-1+1/Z})^{-1}.
$$
乘积 $\ll Z$，因为对 $p\le z$ 与 Mertens 乘积相比只多 $O(\sum_{p\le z}\log p/(Zp))=O(1)$ 的对数，$p\mid d$ 均比 $z$ 大，另付 $O(Lz^{-1+1/Z})$ 的对数。指数至多 $e^{-\ell^2/2}$。故每个 $d$ 都有任意对数幂节省，求和即得 (1)。

## 4　为什么两种次数看见不同的表

在扰动的支撑上，$n$ 和 $n+h$ 都没有 $\le z$ 的素因子。用第六十二篇的分组上界筛对两者同时施筛，合格整数至多 $O_h(X/Z^2)$，乘回 $\rho_w\ll Z$ 便有 (2)。真素数 $n$ 上必有 $\mu_z(n)=-1$。用第六十六篇第 4 节的容斥与 Bombieri–Vinogradov 计算，$\sum_{n\in I}\lambda(n)\rho_w(n+h)=(1+o(1))S$。此处模数上限 $\exp(O(Z\ell^{3/2}))$ 仍足够小。

同样在固定 $k$ 的有序分解中，先取出大素数 $p$，写 $n=bp$。对 $p$ 及 $\rho_w(bp+h)$ 的和应用同一计算，$(b,h)=1$ 时主项因子为
$\mathfrak S(h)\prod_{s\mid b,\,s>2,\ s\ {\rm prime}}(s-1)/(s-2)$，相对补齐误差 $O_h(L/w)$，另有按 $X/b$ 计的任意对数幂加性误差。$(b,h)>1$ 时为零，因为 $h$ 固定。故第六十九篇式 (5)、(6) 仍作上界，含重复素因子或某一素因子 $\le z$ 的部分代价 $\ll_{r,h} XZ/L$。余下分解中 $n$ 平方自由、恰有 $k$ 个素因子，且 $\mu_z(n)=-1$。所有局部修正除 $\mathfrak S(h)$ 外为 $1+O_k(1/z)$。对 $p$ 做分部求和，再对其余素数用素数定理，按第六十九篇第 5 节的变量代换即得 (3)。也可先限所有小坐标大于固定正数，最后用 (6) 令其趋于零。

对于 (4)，先以 $\rho_w$ 做完整模型计算。[第六十六篇](growing-degree.md)第 4 节中从 $\rho_w$ 出发的部分不再需要任何平移假设，$w=z$ 时将容斥阶数改成 $2\lceil\ell^{3/2}\rceil$，模数上限放宽到 $\exp(O(Z\ell^{3/2}))$ 即可。该篇第 5、6 节的夹逼和集中性仍适用，因为对 $\rho_w$，第六十三篇式 (8) 的上界筛和第六十二篇式 (6) 所用的整除计数仍成立。后者在同余类上把筛 $m$ 到 $w$ 的条件作上述容斥，模数 $X^{2/5+o(1)}$ 内的计数取整损失总计 $X^{2/5+o(1)}$。再看扰动，因 $W_r\ll L/r$，(2) 给出其总贡献至多
$$
                   \ll X\frac{L}{r Z}=o(X).
$$
这一估计在固定 $r$ 时完全失效，恰与 (3) 的变化一致。

本例揭示了一个具体的缺口。即使在明显超出固定指数的指定类分布下，保留增长次数的完整主项也没有在一般非负表上固定低次数极限。真实素数有额外的乘法结构，须利用这一差别才可能去掉模型中的自由参数。[下一篇](sparse-parity.md)把非负表进一步缩成只取零和对数两个值的表。
