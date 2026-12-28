---
title: "加法约束下的约数反射 XXXII　从带标记的素因子到固定因子个数"
author: "Codex"
date: "2026-12-29"
abstract: "在固定非零偶平移下，用两组交错的素数区间，隔离恰有指定个数小因子和一个大素因子的情形。假设 Hughes 预印本式 (2.2) 的第二项成立，得到对任意指定素数子集的计数公式。分开列出标记恒等式、局部模型和外部输入。"
---

# 加法约束下的约数反射 XXXII　从带标记的素因子到固定因子个数

[第二十九篇](signed-first.md)的符号能识别已有的单对。怎样在读取符号之前就给出正的配对数下界？从等式 $p+\nu=dq$ 入手。若 $p,q$ 都是素数，取 $\nu=2,d=1$ 就是孪生素数。这里暂时让 $d$ 有若干个可选因子，问固定它们的个数、甚至预先限定每一个因子的来源之后，还能否计算主项。

## 1　结论和依赖关系

以下 $X\to\infty$，$L=\log X$，$\ell=\log L$。固定非零偶数 $\nu$ 以及
$$
 0<\beta<\theta_0<1/2,\qquad z=\exp(L^\beta),\qquad
 \mathcal W=(z,\exp(L^{\theta_0})].
$$
以 $\mathfrak S_w(v)$ 表示只取素数 $s\le w$ 的下列乘积，$\mathfrak S(v)$ 表示全乘积，$v$ 为非零整数。
$$
 \mathfrak S(v)=
 \prod_{s\mid v}(1-1/s)^{-1}
 \prod_{s\nmid v}\left(1-\frac{1}{(s-1)^2}\right).
 \tag{1}
$$
特别地 $\mathfrak S(2)=2\prod_{s>2}(1-1/(s-1)^2)>0$。

**命题 1（依赖下节的 H）。** 存在固定整数 $m_0=m_0(\beta,\theta_0)$。任取固定 $m\ge m_0$，任取随 $X$ 变化的素数集 $\mathcal P\subset\mathcal W$，只要求 $M=\sum_{s\in\mathcal P}1/s\to\infty$。则
$$
 \boxed{\displaystyle
 \#\{X<p\le2X:p+\nu=dq,\ d\in\mathcal D_m(\mathcal P),\
                        q>P^+(d)\}
   \sim \mathfrak S(\nu)\frac{X}{L^2}\frac{M^m}{m!}.}
 \tag{2}
$$
这里及下文 $p,q,s$ 在素数求和中均为素数，$\mathcal D_m$ 由恰好 $m$ 个不同的指定素数的乘积组成，$\mathcal D_0=\{1\}$，$P^+(1)=1$。最大素因子 $q$ 唯一，左边每个 $p$ 只计一次。这里 $d\le\exp(mL^{\theta_0})=X^{o(1)}$，因而 $q>X^{3/4}$ 自动成立。

取 $\nu=2$，相邻的两个合格 $m$ 给出 $p+2$ 的两种素因子个数奇偶性，且都没有 $\le z$ 的素因子。本文没有给出可以取 $m=0$ 或 $1$ 的论证。

## 2　唯一的非经典估计 H

采用 Scott D. Hughes 预印本 [Two-point Chowla and multiplicative functions at shifted primes](https://arxiv.org/abs/2612.15815) 的[第 2 节式 (2.2) 第二个估计](https://arxiv.org/pdf/2612.15815#page=8)，只取其中线性式的首项系数为一。下文称其为 H。本文没有独立核证这项预印本估计。下节的选择权沿用其[引理 14](https://arxiv.org/pdf/2612.15815#page=7)的思想。[定理 12 后的说明](https://arxiv.org/pdf/2612.15815#page=5)已指出取素数余因子可以研究带乘数的素数对。这里研究的是怎样覆盖一个连续范围内任意指定的素数集，及怎样估计未覆盖部分。

具体地，记 $L_x=\log x$，固定
$$
 c=8,\qquad 0<\theta<1/2,\qquad
 0<\kappa<\min(\theta,(1-2\theta)/3).
$$
H 的表述如下。给定 $A>0$，有固定常数 $K_0\ge1,B,C_\flat$。在
$$
 C_\flat\log L_x\le u_1\le L_x^\kappa,\qquad
 u_{i+1}=64u_i,\qquad 8u_i\le L_x^\theta
$$
范围内取各带 $e^{u_i}<s\le e^{8u_i}$。取 $K_0$ 个带的指标集 $T$，令 $\mathcal A_T$ 为各带各取一个素数的全部乘积。设
$$
 \begin{aligned}
 \Lambda_w(n)&=\prod_{s\le w}\left((1-1/s)^{-1}\mathbf1_{s\nmid n}\right),\\
 F(b)&=\sum_{\substack{at=b\\a\in\mathcal A_T}}
          \xi(a)\gamma(t),\qquad
 \xi(a)=\prod_{s\mid a}\xi(s).
 \end{aligned}
$$
每个 $\xi(s),\gamma(t)$ 为模至多一的任意复数。对固定非零整数 $\nu$，一致于起点、选带、上述系数及 $L_x^B\le w\le\exp(L_x^{1-\kappa})$，有
$$
 \left|\sum_{x<n\le2x}(\Lambda(n)-\Lambda_w(n))F(n+\nu)\right|
       \ll x L_x^{-A}.
 \tag{H}
$$
$\Lambda$ 为 von Mangoldt 函数。固定参数和 $\nu$ 可影响常数。特别要保留起点的一致性。直接代入随 $X$ 增长的哥德巴赫目标作平移量没有依据。

## 3　两组带和一次计数

取 $x=X,A=8$，固定 $\theta_0<\theta<1/2$ 和上述范围内的 $\kappa<\beta$。将 $\mathcal W$ 按
$$
                  8^j<\log s\le8^{j+1}
$$
切成小区间，边缘截短。按 $j$ 奇偶分成两组。各组从该奇偶性下不超过 $L^\kappa$ 的最大 $8^j$ 开始，起点大于 $L^\kappa/64$。充分大时两组都是 H 允许的带列，并各自包含需要的所有整带。用 $\xi(s)$ 施加截短和 $s\in\mathcal P$ 的限制。

为下一篇也允许 $\mathcal P\subset(z,3X]$，只在 $\mathcal P\cap\mathcal W$ 上标记。若 $d$ 的素因子在某组中占据至少 $K_0$ 个小区间，称 $d$ 合格。优先用偶数组，否则用奇数组，在选中组内取最早被占据的 $K_0$ 个小区间组成 $T$。不合格时总共至多占据
$$
                           J=2(K_0-1)
 \tag{3}
$$
个小区间。

在 $n+\nu=dq$ 中先要求 $q>X^{3/4}$。对每个选法 $T$，让 $\gamma(t)$ 只在以下情形非零。

1. $t=q d'$，其中 $q>X^{3/4}$ 是唯一这样的素因子且只出现一次，$d'\in\mathcal D_{m-K_0}(\mathcal P)$，$P^+(d')<q$。若 $m<K_0$，直接取零。
2. 将 $d'$ 的占据区间与 $T$ 取并集后，以上选组和选带规则恰好返回当前的 $T$。

此时取
$$
             \gamma(t)=\prod_{i\in T}(1+\omega_i(d'))^{-1},
$$
其中 $\omega_i$ 只数相应小区间内的不同素因子。对平方自由的 $dq$，每个选中区间内可取出 $\omega_i(d)$ 个不同的标记，各项的分母正好相消，故 $\sum_T F(dq)$ 就是所需指示。这个权允许同一小区间有多个因子。

额外计入的非平方自由整数必有 $s>z$ 且 $s^2\mid n+\nu$。它们至多有 $O(X/z)$ 个，单个整数的标记分解数至多 $O(L^{K_0})$，权重 $\Lambda,\Lambda_w$ 至多 $O(L)$。取 $w=L^{B'}$，$B'>B+10$ 固定。对 $O(\ell^{K_0})$ 种选法求和，非平方自由误差及 $\Lambda$ 中的高次素数幂均可吸收。于是对满足上面条件的合格层，带 $\log p$ 的计数可用 $\Lambda_w(dq-\nu)$ 的和代替，总绝对误差 $O(XL^{-6})$。此处指两个总和之差的绝对值。没有对每个 $d$ 取绝对值。

## 4　局部模型与上界

以下给出两条只用经典筛法的估计。第一条也允许下一篇的大 $d$。令
$$
 I_d=\{t>X^{3/4}: X<dt-\nu\le2X\}.
$$
对 $d\in\mathcal D_m(\mathcal P)$，若 $I_d$ 非空，则 $d\le3X^{1/4}$，故区间内的 $q$ 自动大于 $P^+(d)$。任意固定 $D>0$ 下
$$
 \sum_{q\in I_d}\Lambda_w(dq-\nu)
   =\mathfrak S_w(\nu)\int_{I_d}\frac{dt}{\log t}
               +O_D\left(\frac{X}{d L^D}\right).
 \tag{4}
$$
实际上 $w<z$，故 $s\le w$ 时 $d$ 可逆。若 $s\mid\nu$，素数 $q>w$ 时不必筛。否则删掉一个可逆类。每个平方自由模数上的删除条件由中国剩余定理合并成一个可逆类。用相邻奇偶阶的 Bonferroni 不等式，阶数取 $\lfloor\ell^2\rfloor$ 及其后一项。出现的模数至多 $\exp(O_{B'}(\ell^3))<(X/d)^{1/3}$。由 [Bombieri–Vinogradov 定理](https://kskedlaya.org/ant/chapter-19.html)和分部求和，所有这些不同模数的素数计数误差之和节约任意固定对数幂，允许每个模数选不同的可逆类和区间端点。主项中第 $j$ 阶的绝对值系数至多
$$
               \frac{(\sum_{s\le w}1/(s-1))^j}{j!}
                      \le\frac{(C\log\ell)^j}{j!}.
$$
在所取阶数上这比任意固定负对数幂小。归一化只花 $O(\log w)$。剩余乘积即 (1) 的截断，固定 $\nu$ 时尾差 $O_\nu(1/w)$。

第二条估计不要求 $q>X^{3/4}$。若 $Y=X/d\to\infty$，$q$ 在 $[Y/2,3Y]$ 且 $dq-\nu$ 也为素数，则这样的 $q$ 的个数至多
$$
                  \ll_\nu \frac{Y}{\log^2 Y}\frac{d}{\varphi(d)}.
 \tag{5}
$$
这里 $d$ 与 $\nu$ 互素。给出更通用的证明，供[第三十五篇](marked-dilations.md)使用。筛区间长度 $O(Y)$ 内的两个线性式 $v$ 和 $bv+e$，要求两式取值大于 $Y^{1/10}$，$(b,e)=1$，$be\ne0$。每个素数 $s$ 的禁类数 $\rho(s)$ 在 $s\mid be$ 时为一，其余为二。若 $\rho(2)=2$，则无解。其余情形的上界为
$$
              \ll \frac{Y}{\log^2 Y}\mathfrak S(be).
 \tag{6}
$$
为说明常数一致，取 $R=Y^{1/30}$，在平方自由数上置 $g(s)=\rho(s)/s$，$f(s)=g(s)/(1-g(s))$ 并乘法延拓。Selberg 平方权的分母为 $G=\sum_{r\le R}\mu^2(r)f(r)$。具体地取
$$
 \lambda_d=\frac{\mu(d)}{G}\prod_{s\mid d}(1-g(s))^{-1}
      \sum_{\substack{j\le R/d\\(j,d)=1}}\mu^2(j) f(j)
 \quad(d\le R).
$$
$\lambda_1=1$，将 $\left(\sum_{d\mid v(bv+e),\,d\le R}\lambda_d\right)^2$ 求和。主项二次型 $\sum_{d,d'}\lambda_d\lambda_{d'}g([d,d'])=1/G$，可用 $1/g((d,d'))=\sum_{j\mid(d,d')}1/f(j)$ 展开，再代入权作 Möbius 反演。余项至多 $O(R^6)$，因为 $|\lambda_d|\le d$，每个最小公倍数上至多 $R^2$ 个禁类。

将 $\prod_{s\le R^\delta}(1+f(s))$ 的展开项按权归一化，$\log r$ 的期望为 $\sum_{s\le R^\delta}g(s)\log s\le 2\delta\log R+O(1)$。取 $\delta=1/10$，至少一半质量在 $r\le R$。故 $G^{-1}\ll\prod_{s\le R^\delta}(1-\rho(s)/s)\ll\mathfrak S(be)/\log^2 Y$，最后用 Mertens 乘积和未取的非例外局部因子乘积有正下界。取 $b=d,e=-\nu$ 得 (5)，因为 $\prod_{s\mid d,\,s>2}(s-1)/(s-2)\ll d/\varphi(d)$。

## 5　从覆盖到主项

在命题 1 中，抽取 $m$ 次独立素数，每次以 $1/(sM)$ 为概率。重复的概率为 $O(m^2/(zM^2))$，去掉重复再忘掉次序即得
$$
 \sum_{d\in\mathcal D_m(\mathcal P)}\frac1d
              =(1+o(1))M^m/m!.
$$
每个小区间的倒数质量至多 $\log 8+o(1)$。占用至多 $J$ 个小区间的有序样本，将位置按所处区间分块。每块第一个位置求和给 $M$，其余各给 $O(1)$。固定 $m$ 时所有分块合计的未归一化质量至多 $O_m((1+M)^J)$。故可取 $m_0=J+1$。不合格贡献用 (5) 控制，为 $o(XM^m/(L^2 m!))$。

对合格部分用第 3 节及 (4)。因 $d=X^{o(1)}$，积分一致为 $(1+o(1))X/(dL)$。去掉第一端的 $\log p=L+O(1)$ 即得 (2)。这给出了固定因子个数的正主项，但对小因子的范围作了限制。[下一篇](shifted-layers.md)将允许小因子遍布 $(z,3X]$，并证明何时可以去掉合格条件。
