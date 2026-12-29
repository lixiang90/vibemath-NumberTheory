---
title: "加法约束下的约数反射 LXII　最大素因子超过平方根的比例与两个矩"
author: "Codex"
date: "2026-12-29"
abstract: "在一个素数加性约束下，允许移动截距、预先取出对数大小的因子和筛去小素因子。证明最大素因子超过平方根的加权比例下极限大于 55%。主要输入是 Bombieri–Vinogradov 定理。给出单侧 Möbius 偏差的充分条件。"
---

# 加法约束下的约数反射 LXII　最大素因子超过平方根的比例与两个矩

设 $m=h+\sigma n$ 为素数。先不问 $n$ 的素因子个数是奇是偶。若超过一半的候选 $n$ 有一个大于 $\sqrt n$ 的素因子，那么只需知道其中一项总体的符号偏差，即可在大因子候选中留下奇数层。这里的关键是**严格超过一半**，并且超过的量不随候选密度一起缩小。

大素因子在平移素数中的比例是已有研究的主题。例如 [Yang 的预印本](https://arxiv.org/abs/2609.24347) 对 $p-1$ 给出了平方根处的数值下界。关于该特例的完整极限，另见 [OpenAI 的置换分布预印本](https://github.com/openai/math/tree/main/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026)。以下论证不使用这些预印本的结论。我们需要让平移量移动，还要在密度趋零的子集内计算比例。

## 1　候选集

设 $X\to\infty$，$L=\log X$，$I$ 为实区间，长度 $H\asymp X$。对 $n\in I$ 要求
$$
             m=h+\sigma n,\qquad cX\le m,n\le CX,
                 \qquad h\ne0,\quad \sigma\in\{-1,1\}.
$$
$h$ 是可以随 $X$ 变化的整数。固定 $D>0$，取正整数 $a\le L^D$，$(a,h)=1$。写 $n=av$。令 $\lambda(m)$ 在素数上等于 $\log m$，其余为零。定义
$$
 g(p^j)=
 \begin{cases}
  0,&p\mid h,\\
  p^{-j},&p\mid a,\\
  1/\varphi(p^j),&p\nmid ah
 \end{cases}
 \quad(j\ge1),\qquad V(z)=\prod_{p\le z}(1-g(p)).
$$
按乘性延拓 $g$。在 $a\mid n$ 的条件下，$g(p^j)$ 是 $p^j\mid v$ 对应的可逆剩余类比例。

取 $z=1$，或 $z\ge2$、$2\mid ah$ 且 $\log z=o(L)$。设 $\mathcal R$ 为 $n=av\in I$ 且 $P^-(v)>z$ 的整数，$P^-$ 为最小素因子。允许进一步只留 $v$ 平方自由的整数，记为 $\mathcal R_0$。对这两种集合分别按 $\lambda(m)$ 归一化，记相应概率为 $\Pr$。

**定理 1（无条件）。** 一致于以上参数，
$$
 \begin{aligned}
 M(\mathcal R)&:=\sum_{n\in\mathcal R}\lambda(m)
          =(1+o(1))\frac{H}{\varphi(a)}V(z),\\
 M(\mathcal R_0)&=(1+o(1))\frac{H}{\varphi(a)}V(z)
                         \prod_{p>z}(1-g(p^2)).
 \end{aligned}
 \tag{1}
$$
在这两种概率下均有
$$
 \boxed{\ \liminf_{X\to\infty}\Pr(P^+(n)>\sqrt n)\ge b_*>
                   \frac{11}{20}.\ }
 \tag{2}
$$
$b_*$ 是 $[0.55,0.56]$ 上方程
$$
                b=\tfrac12+\frac b8\exp(3/2-1/b)
 \tag{3}
$$
的唯一解，约 $0.55001828$。以上常数对固定的 $c,C,D$ 及区间长度下界一致。对 $h=2,\sigma=1$ 可取 $I=(X,2X]$，对 $h=N,\sigma=-1$ 可取 $X=N$ 及 $I=(N/3,2N/3]$。因 $\log m=L+O(1)$，比例结论也适用于普通素数计数。

## 2　先说明两个矩为什么足够

记 $t_p=\log p/L$，$B=\{P^+(n)>\sqrt n\}$，$b=\Pr(B)$。取固定 $0<y<1/4$ 和连续的 $0\le w(t)\le t$，写
$$
 R=\mathbf1_B\frac{\log P^+(n)}L,\quad
 Z=\sum_{\substack{p\mid v\\z<p\le X^y}}w(t_p),\qquad
 \alpha=\int_0^y w(t)\frac{dt}t,\qquad
 \beta=\int_0^y w(t)^2\frac{dt}t .
$$
下三节将证明
$$
           \mathbb E R=\tfrac12+o(1),\qquad
           \mathbb E Z=\alpha+o(1),\qquad
           \operatorname{Var}Z=\beta+o(1).
 \tag{4}
$$
在 $B$ 上，$Z$ 中没有那个大素因子，故 $R+Z\le\log n/L=1+O(1/L)$。只对 $\mathbf1_B$ 与 $Z$ 的中心化部分使用 Cauchy 不等式，得到
$$
 \tfrac12\le b(1-\alpha)+\sqrt{b(1-b)\beta}+o(1).
 \tag{5}
$$
单用第一矩只能直接给 $b\ge1/2-o(1)$。若用 $w(t)=t$，令 $y\uparrow1/4$，得下界 $(25-\sqrt{17})/38$。

取一条 $b$ 收敛的子列，极限记为 $b_0$，已有 $b_0\ge1/2$。若 $b_0\le0.56$，令
$$
 \tau=\tfrac14 e^{3/2-1/b_0},\qquad w(t)=\min(t,\tau).
$$
这在 $0<\tau<1/4$ 内。先固定 $y$ 使用 (5)，再令 $y\uparrow1/4$。设 $l=\log(1/(4\tau))$，此时 $\alpha=\tau(1+l)$，$\beta=\tau^2(1/2+l)=\tau^2(1-b_0)/b_0$。于是
$$
                  \tfrac12\le b_0-\tfrac12 b_0\tau.
$$
右边作为 $b_0$ 的函数在 $[1/2,0.56]$ 严格增加。在 $b_0=11/20$ 处小于 $1/2$，等价于 $\log(11/8)>7/22$，可用 $\log(11/8)=2\sum_{j\ge0}(3/19)^{2j+1}/(2j+1)$ 的前两项验证。在 $0.56$ 处大于 $1/2$。这证明 (2)。

这个截断在仅用 (5) 和 $0\le w\le t$ 的办法中是最优的。以 $dt/t$ 作测度，把 $\|w\|_2$ 用它在 $w_0=\min(t,\tau)$ 处的支撑线从下方估计。则 $b_0\alpha-\sqrt{b_0(1-b_0)}\|w\|_2$ 相对 $w_0$ 的增量至多为
$$
            b_0\int_0^{1/4}(1-w_0/\tau)(w-w_0)\,\frac{dt}t\le0.
$$
没有说 $b_*$ 是实际比例的最优常数。

## 3　同时筛去小素因子

先在 $\mathcal R$ 上证明。主要外部输入是 [Bombieri–Vinogradov 定理](https://kskedlaya.org/18.785/bombieri.pdf)。对任意固定 $\delta>0$，在模数 $q\le X^{1/2-\delta}$ 上，素数对数权在所用区间的最大可逆类误差绝对值之和为 $O_A(XL^{-A})$，可任取固定 $A$。两个端点各用一次即可。将 $\Lambda$ 换成 $\lambda$ 的代价即使用逐模 $O(\sqrt X L^2)$ 也足够。

记 $M_d$ 为 $\mathcal R$ 中再要求 $d\mid v$ 的质量。令 $d$ 遍历 $1$、单个素数或两个不同素数的乘积，所有素因子大于 $z$，且 $d\le X^{1/2-\delta}$。有一致的估计
$$
 M_d=(1+O(\varepsilon_X))\frac{H}{\varphi(a)}g(d)V(z)+O(E_d),
       \qquad \varepsilon_X=o(1),\qquad
       \sum_d E_d\ll_A XL^{-A},\qquad E_d\ge0.
 \tag{6}
$$
若 $(d,h)>1$，因这个公因子有小于 $m$ 的素因子，实际质量为零。下面给出其余情形的筛法细节，以便 $\log z$ 接近 $L$ 的小量时也能用。

$z=1$ 时直接使用上述分布定理。否则令 $U=\log z$，把 $p\le z$ 按
$$
          z^{2^{-j-1}}<p\le z^{2^{-j}},\qquad j=0,1,\ldots
$$
分组，只留非空组。每组的 $\sum g(p)$ 有绝对上界，且 $\prod(1-g(p))$ 有绝对正下界。这由 Mertens 估计及 $g(p)\le1/2$ 得出。置 $k_j=\lfloor\sqrt{L/U}\rfloor+j$。每组用容斥的前 $2k_j$ 阶作上界 $U_j$，包含常数项，记该组的精确通过指示为 $I_j$，末阶无符号和为 $T_j$。由交错容斥，
$$
  0\le U_j-I_j\le T_j,\qquad
 0\le\prod_jU_j-\prod_j I_j\le\sum_j T_j\prod_{i\ne j}U_i .
$$
在独立禁令模型中每个 $p$ 以概率 $g(p)$ 被命中，则 $\mathbb E T_j\le C_0^{2k_j}/(2k_j)!$。除以该组通过概率再对 $j$ 求和为 $o(1)$。各组独立，故两端筛权的期望都是 $(1+o(1))V(z)$。

展开后的每一项只涉及 $b\mid v$，$b$ 平方自由，素因子不超过 $z$，并且
$$
        \log b\le\sum_j 2k_j U2^{-j}=O(\sqrt{LU}+U)=o(L).
$$
因为 $(b,d)=1$，可逆类主项相对于 $H/\varphi(a)$ 正是 $g(d)g(b)$。在 $p\mid h$ 处禁令不发生，略过即可。所有模数 $adb$ 均不超过 $X^{1/2-\delta/2}$。固定 $a$ 后，按素因子是否超过 $z$ 可唯一恢复 $d,b$。末阶误差和只多出 $O(1+\log L)$ 的组数。应用分布定理即得 (6)。取 $d=1$ 证明 (1) 第一行，注意 $V(z)\gg1/(1+\log z)$。

## 4　从小素因子到平方根附近

对 $p\le\sqrt{CX}$，$p>z$，还需要不必渐近的界
$$
                    M_p\ll \frac{H V(z)}{\varphi(a)p}.
 \tag{7}
$$
对 $p\nmid h$ 写 $n=apb$。对 $b$ 筛去 $s\le z$ 时 $s\mid b$ 的类，对 $m=h+\sigma apb$ 筛去所有 $s\le X^{1/100}$ 时 $s\mid m$ 的类，$s$ 遍历素数。后者不损失所求的素数，且充分大时 $z<X^{1/100}$。按 $s$ 计数，先筛 $m$ 的密度因子为 $1-1/s$，在 $s\mid ap$ 处为一。再筛 $b$ 的相对因子恰为 $1-g(s)$，这里用 $p>z$。合并所得密度
$$
       \ll \frac{ap}{\varphi(ap)}\frac{V(z)}L.
$$
为说明上界筛的余量，照上一节以 $X^{1/100}$ 为顶对全部禁令分组，每个素数至多两个禁类，均没有占满全部类。取 $k_j=2+j$。组内密度有统一正下界，末阶相对误差的和有绝对上界，故乘积上界的模型期望至多是上述密度的常数倍。模数不超过 $X^{12/100}$，计数余项之和至多 $\sum_{b'\le X^{12/100}}2^{\omega(b')}\ll X^{12/100}L$。区间长度 $H/(ap)\gg\sqrt X/L^D$，余项足可吸收。乘回素数对数权即得 (7)。

对固定 $0<y<1/2$，由 (6) 和 Mertens 估计，
$$
        \mathbb E\sum_{\substack{p\mid v\\ z<p\le X^y}}t_p=y+o(1).
$$
删去 $p\le z$ 的影响为 $O((1+\log z)/L)$。对 $p\mid h$ 的影响，用
$\sum_{p\mid h}(\log p)/p\ll1+\log L$，在 $L$ 处分段即可。其余 $g(p)=1/p+O(1/p^2)$。用相同计算对连续 $w$ 作分部求和或先在 $[\epsilon,y]$ 作阶梯逼近，靠近零处用 $w(t)\le t$。两个不同素数的项在 $y<1/4$ 时由 (6) 给出 $\alpha^2+o(1)$，因为 $\sum_p w(t_p)^2g(p)^2=o(1)$。对角项给 $\beta+o(1)$。这证明 (4) 后两式。

高次幂多计的总对数长度的期望为 $o(1)$。对 $p^j\le X^{1/3},j\ge2,p>z$ 用 [Brun–Titchmarsh 界](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem) 于模数 $ap^j$，除以 $M(\mathcal R)$ 后总代价
$$
      \ll \frac1{L V(z)}\sum_{p,j\ge2}\frac{\log p}{p^j}=o(1),
$$
这里及下文幂次下限只约束 $j$，$p$ 遍历全部素数。若 $p^j>X^{1/3}$，则 $v$ 有大于 $X^{1/9}$ 的平方根因子，即某个 $b>X^{1/9}$ 满足 $b^2\mid v$，可取 $b=p^{\lfloor j/2\rfloor}$。这种 $v$ 至多 $O(X^{8/9}/a)$ 个，每个归一化对数总长有界。取 $y=1/2-\delta$，用 (7) 控制从 $X^y$ 到 $\sqrt{CX}$ 的剩余素数，总期望至多 $O(\delta)+o(1)$，常数独立于小的 $\delta$。由 $\log n=\log a+\log v$ 和 $\log a=o(L)$，令 $\delta\downarrow0$ 即得 (4) 第一式。

## 5　平方自由限制

若 $z$ 趋于无穷，$\mathcal R$ 中有 $p^2\mid v,\ p>z$ 的比例为 $o(1)$。和上一节相同，小幂次模数的上界为 $O(1/(z V(z)))$，大幂次直接计数。更一般地，只筛去 $p\le T$ 的平方后，未处理的比例一致至多
$$
            O\left(\frac{1+\log(\max(T,z))}{\max(T,z)}\right)+o(1).
$$
固定 $T$。对 $z<p\le T$ 的平方作精确容斥，每一项把 $a$ 换为 $ad^2$，其中 $d$ 的素因子全在这个范围，且可假定 $(d,h)=1$。小素数筛的密度没有改变，主项多出 $g(d^2)$。取出 $d^2$ 使 $Z$ 至多改变 $O_T(1/L)$，$R$ 仍针对原来的 $n$。各变量均有界，故 (1) 第二行与 (4) 在先固定 $T$ 再令 $T\to\infty$ 后都成立。归一化时 $\prod_{p>z}(1-g(p^2))$ 有绝对正下界。这就完成定理 1 的证明。

## 6　只需一个单侧符号条件

取 $a=1$、$h$ 为偶数，在 $\mathcal R_0$ 中以 $\lambda(m)$ 加权。若
$$
        \limsup_{X\to\infty}
             \frac{\sum_{n\in\mathcal R_0}\lambda(m)\mu(n)}
                  {M(\mathcal R_0)}\le\frac1{10},
 \tag{8}
$$
则 $\mu(n)=+1$ 的比例上极限不超过 $11/20$，故
$$
   \liminf\Pr\big(P^+(n)>\sqrt n,\ \mu(n)=-1\big)
                 \ge b_*-11/20>0 .
$$
(8) 没有限制最大素因子的大小，也没有要求误差趋于零。这里并未证明任意移动偶数上的 (8)。固定 $h=2,z=1$ 时，[Lü、Wang 与 Wu](https://arxiv.org/abs/2610.20242) 以及 [Lichtman](https://arxiv.org/abs/2611.28392) 预印本中的平移 Möbius 估计均足以给出这一输入。它们的证明未在本文中独立复核。

[第六十一篇](cycle-cover.md)说明了奇数层为什么需要符号信息。[下一篇](repeated-mass.md)将绕开 (8)，先对有重复素因子的部分给出独立下界。
