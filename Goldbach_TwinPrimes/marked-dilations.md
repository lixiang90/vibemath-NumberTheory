---
title: "加法约束下的约数反射 XXXV　保留小模同余的两素数配对"
author: "Codex"
date: "2026-12-29"
abstract: "假设 Hughes 预印本的带标记估计，对每个大偶数目标引入至多为固定对数幂的乘数。要求乘数在越来越多的小模数上等于一，给出双素数配对的加权渐近式及有正比例乘数达到下界的结论。"
---

# 加法约束下的约数反射 XXXV　保留小模同余的两素数配对

设 $m_n=h+\sigma n$，$\sigma=\pm1$。把第二端改为
$$
                         Q_a(n)=a(m_n+2)-2.
$$
若 $a\equiv1\bmod W$，则 $Q_a(n)\equiv m_n\bmod W$ 对每个位置都成立。怎样在保留更多同余信息的同时，让 $n$ 和 $Q_a(n)$ 都是素数？以下取一族至多为对数幂的 $a$。平移量固定在 $-2$，目标 $h$ 只进入余因子的权重。

## 1　每个目标的定量结论

用 $L=\log X,\ell=\log L$，取
$$
    y=\log\ell,\qquad W=\prod_{s\le y}s ,
$$
其中 $s$ 取素数，$W\le\ell^2$ 对充分大 $X$ 成立。固定 $0<c_1<c_2$，$I$ 为长度 $H\asymp X$ 的区间，$h$ 为偶整数，要求在 $I$ 上 $n,m_n\in[c_1X,c_2X]$。记 $\lambda(v)=\mathbf1_{v\ \mathrm{prime}}\log v$。沿用[第三十二篇](marked-bands.md)的双素数局部乘积 $\mathfrak S$ 及截断 $\mathfrak S_y$。

**定理 1（依赖 H）。** 假设 Hughes [预印本式 (2.2) 的第二项](https://arxiv.org/pdf/2612.15815#page=8)。任给 $A>0$，有固定 $C$ 及仅依赖尺度与参数的非空乘数集
$$
 \mathcal A\subset\{1<a\le L^C:a\equiv1\bmod W\}.
$$
令 $Z=\sum_{a\in\mathcal A}1/a$，$\mathbb E_a f=Z^{-1}\sum_{a\in\mathcal A} f(a)/a$。置
$$
       e_a=a(h+2)-2,\qquad
       B_a=\sum_{n\in I}\lambda(n)\lambda(Q_a(n)).
$$
一致于上述目标和方向，
$$
 \mathbb E_a B_a
       =H\,\mathbb E_a\mathfrak S(ae_a)+O_A(XL^{-A}),\tag{1}
$$
$$
 \mathbb E_a\mathfrak S(ae_a)
       =\mathfrak S_y(h)\big(1+O(1/y)\big).\tag{2}
$$
这里 $e_a\ne0$，即使 $h=0$ 也可按有限乘积定义 $\mathfrak S_y(0)$。进而有常数 $\eta>0$，满足
$$
 \boxed{\displaystyle
 \mathbb P_a\left(\#\{n\in I:n,Q_a(n)\text{ 都为素数}\}
               \ge\eta\,\mathfrak S_y(h)H/L^2\right)\ge\eta .}
 \tag{3}
$$
概率按上述倒数权，结论不涉及均匀抽取乘数。这里没有把 (1) 的对数幂精度赋给 (2)。

两个特例如下。

- 差为二时，$Q_a(p)=a(p+4)-2$。平均的带对数权计数为 $(\mathfrak S(2)+o(1))H$。
- 取每个 $X<N\le2X$ 的偶数，$I=(N/3,2N/3]$，$Q_a(p)=a(N-p+2)-2$。有许多素数对满足 $ap+q=a(N+2)-2$，且 $p+q\equiv N\bmod W$。主项是 $\mathfrak S_y(N)$，对移动目标不能随意换成 $\mathfrak S(N)$。

两例中 $a=1$ 恰给出原方程。下面的构造完全不含这个乘数。实际第二端通常远大于原第二端，即使局部同余一致也没有逼近原来的整数等式。

## 2　构造乘数并隔离移动目标

取[第三十二篇第 2 节的 H](marked-bands.md)，参数为 $\theta=1/4,\kappa=1/10$，精度 $A+10$，固定平移 $\nu=2$，得 $K_0,B,C_\flat$。取固定 $B'>B+A+20$，$D>\max(2C_\flat,B'+10,40)$。用前 $K_0$ 条带
$$
 u_i=64^{i-1}D\ell,\qquad e^{u_i}<s_i\le e^{8u_i}.
$$
$\mathcal A$ 由 $a=\prod_{i=1}^{K_0}s_i$ 中满足 $a\equiv1\bmod W$ 的组成，可取 $C=8D\sum_{i\le K_0}64^{i-1}$。先固定 $s_2,\ldots,s_{K_0}$，对 $s_1$ 只需指定一个模 $W$ 的可逆类。由 [Siegel–Walfisz 定理](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)及分部求和，该类在第一带的倒数质量一致为 $(\log 8+o(1))/\varphi(W)$。其余各带的质量为 $\log8+o(1)$。所以
$$
                 Z\sim(\log8)^{K_0}/\varphi(W).
 \tag{4}
$$

取 $w=L^{B'}$，记 $\Delta=\Lambda-\Lambda_w$。对任何支撑在 $[c_1X,2c_2X]$ 的 $|f|\le1$，证明
$$
              \left|\mathbb E_a\sum_r f(r)\Delta(ar-2)\right|
                                  \ll_A X L^{-A-5}.
 \tag{5}
$$
将 $ar-2$ 切到二进区间 $(x,2x]$。只有 $O_C(\ell+1)$ 段，$\log x=L+O_C(\ell)$，所以各段可以使用同一列起点、同一 $K_0$ 条带及同一 $w$。特别地，$C_\flat\log\log x\le D\ell\le(\log x)^\kappa$。用模 $W$ 的全部 Dirichlet 特征的平均施加 $a\equiv1$，每项仍为素因子上可乘的系数。

倒数权须另作处理，否则直接取 $1/a$ 作系数会损失很大的对数幂。在该段内
$$
      a^{-1}=(r/x)\psi(ar/x),
$$
其中 $\psi$ 是正半轴上的光滑紧支撑函数，在 $[1,3]$ 上等于 $1/t$。将 $\psi(e^v)$ 作 Fourier 反演，系数绝对可积。每个频率只给出 $a^{it}$、$r^{it}$ 和常相位 $x^{-it}$。把 $r/(2c_2X)$ 并入 $f$，把 $2c_2X/x$ 提出，H 于是给出每段 $O_A(XL^{-A-10})$ 的界。特征平均不损失，求和再除以 (4) 即得 (5)。

在 (5) 取
$$
 f(r)=\frac{\lambda(\sigma(r-h-2))}{2L}\,
                  \mathbf1_{\sigma(r-h-2)\in I}
$$
并在支撑外取零。于是 $r=m_n+2$。H 所见的平移始终是二，移动目标只在 $f$ 内。第二端 $\le O(XL^C)$，高次素数幂对应的位置对每个 $a$ 至多 $X^{1/2+o(1)}$ 个。故
$$
        \mathbb E_a B_a=
        \mathbb E_a\sum_{n\in I}\lambda(n)\Lambda_w(a\sigma n+e_a)
                       +O_A(XL^{-A-3}).
 \tag{6}
$$
这一步只在对 $a$ 平均后成立。

## 3　每个乘数的模型

现在固定 $a$。$(a,e_a)=1$，且 $a$ 的素因子都大于 $w$。若 $s\le w$ 整除 $e_a$，第一端的素数自动避开零类。否则从 $n$ 的可逆类中恰删去一个。应用[第三十二篇第 4 节](marked-bands.md)的 Bonferroni 截断与 Bombieri–Vinogradov 定理，直接保留第一端对数权，有
$$
      \sum_{n\in I}\lambda(n)\Lambda_w(a\sigma n+e_a)
           =H\,\mathfrak S_w(ae_a)+O_A(XL^{-A-2}).
$$
截断所需模数仍为 $\exp(O_{B'}(\ell^3))$ 以下，允许每个模数任意选可逆类。若 $v=ae_a$，则 $0<|v|\ll XL^{2C}$，故
$$
     \sum_{\substack{s>w\\s\mid v}}\frac1s\ll L/w,\qquad
     \sum_{s>w}s^{-2}\ll1/w.
$$
截断乘积至多 $O(\log w)$，可换成完整乘积，代价符合 (1)。这也说明为何可以把乘数控制在对数幂内。模型求值的长素数变量是 $n$，并不要求在第一条短带上筛到 $w$ 后仍有任意对数幂精度。

## 4　局部平均和正比例

对于 $s\le y$，有 $ae_a\equiv h\bmod s$。对于 $s>y$，先提出与整除性无关的因子 $1-1/(s-1)^2$。记
$$
       P_a=\prod_{\substack{s>y\\s\mid ae_a}}\left(1+\frac1{s-2}\right).
$$
只须证明 $\mathbb E_a P_a^j=1+O(1/y)$，$j=1,2$。超过 $L^2$ 的因子对乘积只有 $1+O(1/L)$ 的影响。其余素数都不整除 $a$。给定平方自由 $d\le L^6$，其素因子全在 $(y,L^2]$，则
$$
                     \mathbb P_a(d\mid e_a)\ll1/\varphi(d).
 \tag{7}
$$
若 $(d,h+2)>1$，事件为空。否则固定其他带后，第一带素数必须在一个模 $Wd$ 的可逆类中。由 [Brun–Titchmarsh 上界](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)及分部求和，该类的倒数质量至多 $O(1/\varphi(Wd))$，因为 $Wd\le L^7$，第一带起点大于 $L^{40}$。与 (4) 的条件质量相比得到 (7)。

在 $P_a^j$ 中保留 $(y,L^2]$ 后展开为平方自由约数和，系数为非负乘法函数 $b_j(d)$，$b_j(s)=(1+1/(s-2))^j-1\ll1/s$。用 (7)，$1<d\le L^6$ 部分的期望至多
$$
          \ll \prod_{s>y}(1+b_j(s)/\varphi(s))-1\ll1/y .
$$
若 $d>L^6$，逐个乘入因子，必有约数 $L^4<d_0\le L^6$。故所有大项的和至多
$$
 \prod_{y<s\le L^2}(1+b_j(s))
          \sum_{\substack{L^4<d_0\le L^6\\d_0\mid e_a}}b_j(d_0),
$$
后一个和只取上述支撑。乘积为 $\ell^{O(1)}$，和的期望由 (7) 至多 $O(L^{-2})$，因为 $\sum_d d^{1/2}b_j(d)/\varphi(d)$ 一致有界，求和限平方自由奇数。这证明所需的两个矩。未整除时提出的乘积为 $1+O(1/y)$，所以 (2) 成立，且 $\mathbb E_a\mathfrak S(ae_a)^2\ll\mathfrak S_y(h)^2$。

最后，[第三十二篇式 (6)](marked-bands.md)的二线性式上界及 $\log Q_a(n)\asymp L$ 给出逐个 $a$ 的 $B_a\ll H\mathfrak S(ae_a)$。因此 $B_a/(H\mathfrak S_y(h))$ 的二阶矩有界，均值趋于一。用 Cauchy 不等式限制其大于 $1/2$ 的部分，概率有正下界。去除对数权即得 (3)。

## 5　哪些信息仍然缺失

本篇把固定移位的估计用于每个移动目标，并可使任一预先指定的有限模数集合中的**平方自由模数**最终都整除 $W$。但在 (5) 的带上，每个乘数都大于 $L^D$。即使把 $B_1$ 人为置零，(1) 至 (7) 的数据仍逐项不变。要得到原问题的下界，必须有一个能比较不同乘数上真实配对数的独立估计。单靠局部因子趋同、第二矩有界或对未知乘数作正比例选择都做不到这一点。
