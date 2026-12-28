---
title: "加法约束下的约数反射 XXXIII　平移素数中任意缓慢增长的因子层"
author: "Codex"
date: "2026-12-29"
abstract: "假设 Hughes 预印本的带标记估计，计算固定偶平移后恰有 k 个素因子的素数个数，其中 k 趋于无穷且比二重对数小。允许规定除最大因子外的素数来源，允许重复，并推导稀薄区间内的联合泊松极限。"
---

# 加法约束下的约数反射 XXXIII　平移素数中任意缓慢增长的因子层

[前篇](marked-bands.md)固定了因子个数，却限制了所有较小素因子的大小。这里允许它们从最小的素数一直取到最大因子附近。代价是因子个数须趋于无穷，速度可任意慢。

## 1　一个趋近零的参数

用 $\Omega$ 数带重数的素因子，$\omega$ 只数不同因子。$L=\log X$，$\ell=\log L$，$\nu\ne0$ 为固定偶数，$k=m+1$。本篇关于平移素数的渐近式均以[第三十二篇的 H](marked-bands.md) 为前提，即 Hughes [预印本式 (2.2) 的第二项](https://arxiv.org/pdf/2612.15815#page=8)。其[推论 11](https://arxiv.org/pdf/2612.15815#page=4)中 $\Omega(p+2)$ 的渐近式要求 $m/\ell$ 位于 $(0,3)$ 的紧子集。这里处理 $m/\ell\to0$，不对原推论取非一致的极限。

**定理 1（依赖 H）。** 若 $m\to\infty$ 且 $m=o(\ell)$，则
$$
 \boxed{\displaystyle
 \#\{X<p\le2X:\Omega(p+\nu)=m+1\}
      \sim \mathfrak S(\nu)\frac{X}{L^2}\frac{\ell^m}{m!}.}
 \tag{1}
$$
加上 $p+\nu$ 平方自由的要求，主项不变。尤其可预先指定 $k$ 始终为奇数或始终为偶数。

更一般地，令 $\mathcal P$ 为 $[2,3X]$ 中与 $\nu$ 互素的任意素数子集。要求从 $p+\nu$ 的全部素因子中删去一次最大者后，剩余 $m$ 个因子全部属于 $\mathcal P$。记这样的计数为 $T_m(\mathcal P)$。固定 $0<\beta<\theta_0<1/2$，沿用 $\mathcal W=(\exp(L^\beta),\exp(L^{\theta_0})]$。只要
$$
 M=\sum_{s\in\mathcal P}\frac1s\asymp\ell,\qquad
 \sum_{s\in\mathcal P\cap\mathcal W}\frac1s\ge \delta M
 \quad(\delta>0\text{ 固定}),
$$
就有一致估计
$$
 \frac{T_m(\mathcal P)}{\mathfrak S(\nu)X M^m/(L^2m!)}
       =1+O\left(\frac mM+b^m+\frac1L\right)
       \qquad(1-\delta<b<1).
 \tag{2}
$$
其中可要求平方自由。估计对 $1\le m=o(\ell)$ 也成立，但固定 $m$ 时 $b^m$ 不随 $X$ 消失。全取与 $\nu$ 互素的素数时 $M=\ell+O_\nu(1)$，$p+\nu$ 不可能有与 $\nu$ 公共的素因子，故 (2) 推出 (1)。另一例是只允许大于 $\exp(L^\beta)$ 的因子，主项中的 $\ell$ 换成 $(1-\beta)\ell$。

## 2　倒数权和重复因子

固定 $d$ 作 $p+\nu=dq$，以 $q$ 为最大素因子，允许 $P^+(d)=q$。置
$$
 a_s=\frac{s-1}{s-2},\qquad a(d)=\prod_{s\mid d}a_s,\qquad U_m=M^m/m!.
$$
涉及的 $s$ 均为奇素数。由前篇 (6)，若 $Y=X/d\to\infty$，每个 $d$ 的实际计数至多 $O_\nu(a(d)Y/\log^2 Y)$。

先对平方自由的 $d$ 用独立抽取，每次选 $s$ 的概率 $1/(sM)$，抽 $m$ 次。不重复样本的无序总权为 $U_m(1+O(m^2/M^2))$，因为 $\sum_s s^{-2}<\infty$。将 $1/d$ 换成 $a(d)/d$ 引起的总增加量至多
$$
       \frac{(M+O(1))^m-M^m}{m!}\ll U_m\,m/M,
$$
这里用 $\sum_s(a_s-1)/s<\infty$，上式的 $O(1)$ 可取正常数。另有
$$
        \mathbb E\,\frac{\log d}L
               =\frac m{LM}\sum_{s\in\mathcal P}\frac{\log s}s
                 \ll m/M .
 \tag{3}
$$

下面的估计也覆盖重复因子。允许对 $\mathcal P$ 先作任意缩减，再取 $v_s=a_s/s$，或在 $s\le X^{1/j}$ 上取
$$
               v_s=\frac{a_s}{s}\exp(j\log s/L),\qquad j\ge2.
$$
两种情形都有 $\sum v_s\le M+C$，$\max v_s\le2e/3$，$\sum v_s^2\ll1$。第二种的第一个界来自 $e^t-1\ll t$ 对 $0\le t\le1$ 成立，以及 $\sum_{s\le y}\log s/s\ll\log y$。总次数为 $m$ 且有重复的无序乘积，其 $\prod v_s$ 权重之和满足
$$
 \left[t^m\right]\left(\prod_s(1-v_s t)^{-1}-\prod_s(1+v_s t)\right)
                           \ll U_m(m/M)^2.
 \tag{4}
$$
事实上，第一乘积可写为 $\exp(t\sum v_s)G(t)$，其中
$$
 G(t)=\exp\left(\sum_{i\ge2}\frac{t^i}i\sum_s v_s^i\right).
$$
$G$ 系数非负，$G(t)=1+O(t^2)$ 在 $0\le t\le1/4$ 一致成立。除以 $U_m$ 后，含 $G-1$ 的系数贡献至多 $e^{Cm/M}(G(m/M)-1)$。剩下的指数函数与第二乘积之差只计有序抽取中的重复，至多 $\binom m2(\sum v_s^2)(\sum v_s)^{m-2}/m!$，$m=1$ 时取零。这证明 (4)。对每个重复因子都乘 $a_s\ge1$ 只会放大所需上界。

## 3　最大素因子很小时怎样避免损失 $k^2$

证明 $d>X^{1/5}$ 的实际计数为 $O_\nu(XU_m m/(L^2 M))$。对有贡献的 $d$ 定义
$$
 j=\left\lfloor\frac L{\log(3X/d)}\right\rfloor .
$$
$q\ge(X/2)^{1/k}$，故 $j\le2k$，且 $\log(X/d)\gg L/(j+1)$。当 $j\le1$，(3) 的 Markov 界、增加的 $a(d)$ 权和 (4) 已足够。对 $j\ge2$ 同时利用
$$
 d\ge3X^{1-1/j},\qquad P^+(d)\le q\le3X/d\le X^{1/j}.
$$
对平方自由的样本，在全体因子 $\le X^{1/j}$ 上求 $a(d)(e^{j\log d/L}-1)/d$ 的和，至多
$$
 \frac{(M_j+C)^m-M_j^m}{m!}\ll U_m\,m/M,
 \qquad M_j=\sum_{\substack{s\in\mathcal P\\s\le X^{1/j}}}1/s.
$$
这是把互不相同的有序抽取扩大到全部有序抽取后作差。因 $a_s\ge1$，可在第二项用未加权的 $M_j$。在本组中括号至少 $e^{j-1}-1$。重复样本直接用带指数的 (4)，再除以 $e^{j-1}$。故每组的筛上界相对于 $XU_m/L^2$ 至多
$$
                 \ll_\nu (j+1)^2 e^{-j}m/M .
$$
级数收敛。若直接用 $1/\log^2 q\ll k^2/L^2$，会无故限制 $m$ 的增长速度。这一步也解释了为何必须保留 $q$ 最大的条件。

## 4　合格层与局部常数

现在 $d\le X^{1/5}$ 时 $q>X^{3/4}$。由 (4) 去掉重复 $d$，用前篇的交错小区间。从 $1/(sM)$ 独立抽取，在已占据不超过 $J$ 个小区间时，下一次占据新区间的条件概率至少 $\delta-O(J/M)$。只要占据 $J+1$ 个就合格。取 $1-b<\delta'<\delta$，不合格的概率至多
$$
          \sum_{i=0}^{\min(J,m)}
                  \binom mi(\delta')^i(1-\delta')^{m-i}\ll_b b^m.
$$
可用同一组独立均匀数，在达到 $J+1$ 前把每步成功概率降到 $\delta'$ 来验证。乘上 $a(d)$ 的增加量如第 2 节。故不合格部分可用筛上界吸收。

对合格部分用前篇第 3 节。现在小素因子也允许进入 $d'$，标记本身仍都大于 $z$。因此仅在所取标记与余因子相交时才有额外平方，原误差估计仍适用。**施加 H 时只限制 $q>X^{3/4}$**，不让 $\gamma$ 判断含有未知标记的 $d$ 是否超过 $X^{1/5}$。多算的实际部分由第 3 节控制。

在局部模型中，若 $s\mid d$ 且 $s\le w$，因 $s\nmid\nu$，不必从 $q$ 中筛去任何类。前篇式 (4) 仍成立，只需将 $\mathfrak S_w(\nu)$ 换为
$$
                  \mathfrak S_w(\nu)\prod_{\substack{s\le w\\s\mid d}}a_s.
$$
多出的因子介于 $1$ 和 $a(d)$ 之间。积分在 $d>X^{1/5}$ 时至多 $O(X/(dL))$，用 (3) 即可去掉此段。在 $d\le X^{1/5}$ 时积分为
$$
       \frac X{dL}\left(1+O\left(\frac{1+\log d}{L}\right)\right).
$$
再用 (3) 和第 2 节的权重增加量。模型逐项误差可取 $D=6$，总和至多 $O(XU_m L^{-6})$。H 给出的总误差是 $O(XL^{-6})$，而 $U_m\ge1$。去掉 $\log p$ 后得到 (2)。

固定 $m$ 的另一种读法是，若 $R_m(X)$ 为 (1) 左边与右边的比，则
$$
          \limsup_{m\to\infty}
              \left(\limsup_{X\to\infty}|R_m(X)-1|\right)^{1/m}
                    \le \tfrac12 .
 \tag{5}
$$
先固定 $\beta,\theta_0$，全体素数的带内质量占比趋于 $\theta_0-\beta$，可用任意 $b>1-\theta_0+\beta$。按式中次序取极限后再令 $\theta_0\uparrow1/2,\ \beta\downarrow0$。这里的常数可以很大，不能据此对 $m=0$ 作外推。

## 5　条件分布的一项检验

在 (1) 的样本上均匀取 $p$，删去一次最大素因子 $q$。将剩余素因子按坐标 $\log\log s/\ell$ 放到实线上。任取有限个不交的半开区间 $I_i\subset[0,1]$，允许随 $X$ 变化，若 $m|I_i|\to u_i<\infty$，则各区间内的点数联合趋于**相互独立的泊松变量**，均值为 $u_i$。

证明可先删去有平方因子的样本，代价 $o(1)$。对每个区间内的每个素数独立地以概率 $t_i\in[0,1]$ 保留，其他素数全留。按 Mertens 公式，区间的倒数质量为 $\ell|I_i|+O(1)$。随机总质量及标记区间质量的方差均为 $O(1)$。因 $m=o(\ell)$，总质量相对原值的 $m$ 次幂依概率趋于 $\exp(\sum_i u_i(t_i-1))$，而标记比例仍以趋于一的概率有固定正下界。对随机子集应用一致的 (2)，计数比始终在 $[0,1]$，故可取期望。该期望恰为联合概率母函数，得到结论。

例如令 $s_1,s_m$ 为删去 $q$ 后的最小和最大素因子。则
$$
        \left(\frac{m\log\log s_1}{\ell},
                \frac{m(\ell-\log\log s_m)}{\ell}\right)
                 \ \Longrightarrow\ (E_1,E_2),
$$
其中二者独立且均为均值一的指数变量。取贴近两端的两个空区间即可，因 $s_1\ge3$ 且 $s_m\le\sqrt{3X}$。这些极限描述的是有许多素因子但远少于通常个数的层。它们没有给出双素数层的正下界。
