---
title: "加法约束下的约数反射 XXXIV　几乎所有偶数上的指定因子配对"
author: "Codex"
date: "2026-12-29"
abstract: "只用经典素数分布估计，对几乎所有偶数同时计算一个素数与指定因子个数的整数相加的表示数。允许预先指定较小素因子的来源，给出目标偶数与这些素因子相交时的局部修正。"
---

# 加法约束下的约数反射 XXXIV　几乎所有偶数上的指定因子配对

[第三十三篇](shifted-layers.md)对固定平移使用了预印本估计 H。在 $p+dq=N$ 中，$N$ 随尺度变化。这里允许删去少数偶数，换用经典的素数指数和界和 Siegel–Walfisz 定理，全文**不使用 H**。

## 1　保留目标的局部信息

令 $X<N\le2X$ 为偶数，$L=\log X$，$\ell=\log L$，取 $I_N=(N/3,2N/3]$，$H_N=|I_N|=N/3$ 表示实长度。预先给定 $[2,3X]$ 内的素数集 $\mathcal P$，满足 $\sum_{s\in\mathcal P}1/s\asymp\ell$，并置
$$
     M_N=\sum_{\substack{s\in\mathcal P\\s\nmid N}}\frac1s.
$$
计有序表示 $p+dq=N$，其中 $dq\in I_N$，$p,q$ 为素数，$q\ge P^+(d)$，$d$ 是 $\mathcal P$ 中恰好 $m$ 个素数带重数的乘积。$m=0$ 时 $d=1$。记计数为 $G_m(N;\mathcal P)$，最大素因子即使重复也只删去一次。

**定理 1。** 任取 $A>0$ 及 $0\le m\le m_*(X)=o(\ell)$。除至多 $O_A(XL^{-A})$ 个偶数外，同时有
$$
 \boxed{\displaystyle
 G_m(N;\mathcal P)=\mathfrak S(N)\frac{H_N}{L^2}
      \frac{M_N^m}{m!}
       \left(1+O\left(\frac{m}{\ell}+\frac1L\right)\right).}
 \tag{1}
$$
$\mathfrak S$ 如[第三十二篇式 (1)](marked-bands.md)。也可同时要求 $dq$ 平方自由，结论相同。对任意固定 $D>0$，允许预先给出至多 $L^D$ 个素数集，使用同一个例外集，隐常数可依赖 $D$ 和质量的固定上下界。集合不能在看到每个 $N$ 后任意挑选。若 $m=0$，则不需要质量条件。

取 $\mathcal P$ 为全部素数，$m=0$ 正是中央三分之一上的几乎所有偶数哥德巴赫渐近式。$m=1$ 可指定半素数的较小因子来自任意给定正比例倒数质量的素数集。取 $\mathcal P$ 为大于 $\exp(L^\beta)$ 的所有素数，$0<\beta<1$，则 $M_N=(1-\beta)\ell+O(1)$ 一致成立。全取素数时保留 $M_N$ 的好处在于不必假定 $N$ 很少含小素因子。由
$$
     \sum_{s\mid N}1/s\le\sum_{s\le L}1/s+
                \frac{\log(2X)}{L\log L}=O(1+\log\ell)
$$
可知 $M_N\asymp\ell$。

## 2　只替换素数端

令 $\lambda(p)=\log p$，非素数处为零，$c_r$ 为 Ramanujan 和。取 $R=L^{C_0}$，置
$$
 W_R(n)=\sum_{r\le R}\frac{\mu(r)c_r(n)}{\varphi(r)},\qquad
 E(n)=\mathbf1_{[X/3,\,4X/3]}(n)(\lambda(n)-W_R(n)).
$$
由[第二十五篇第 2 节](off-step.md)中带对数权的素数 Fourier 估计，给定任意 $U>0$，充分大的固定 $C_0$ 给出 $\|\widehat E\|_\infty\ll_U XL^{-U}$，其中 $\widehat E(\alpha)=\sum_n E(n)e^{2\pi i n\alpha}$。那里用的是 Vaughan 型界和小模数上的素数定理。

记 $F$ 为符合右端因子条件的整数指示，限于 $[X/3,4X/3]$。对整数区间 $J$，Parseval 给出
$$
 \sum_N\left|\sum_{b\in J}E(N-b)F(b)\right|^2
                \ll_U X^2 L^{-2U}\sum_{b\in J}|F(b)|^2 .
$$
在一个覆盖支撑、长度为二的幂的整数区间上二等分。任一子区间可分解为每层至多两个标准块的并，先用 Cauchy 不等式，再对每层所有块求和，得到
$$
 \sum_N\sup_J\left|\sum_{b\in J}E(N-b)F(b)\right|^2
                       \ll_U X^3 L^{2-2U}.
 \tag{2}
$$
取 $U$ 足够大，除 $O_A(XL^{-A})$ 个目标外，在随 $N$ 变化的 $I_N$ 上，替换 $\lambda$ 为 $W_R$ 的误差至多 $XL^{-6}$。若需同时覆盖多个 $m$ 和集合，先将例外集指数提高 $D+3$ 再取并。后文各步都可这样处理。

## 3　把与目标相交的素因子留下

给定 $d$，用 $J_d$ 表示 $dq\in I_N$、$q\ge P^+(d)$ 所确定的实区间。平方自由版本先限 $d$ 平方自由且将末个不等式改为严格。非空时 $X/d\gg (X/3)^{1/(m+1)}$，故 $\log(X/d)\gg L/(m+1)$。$r\le R$ 皆在此尺度的 [Siegel–Walfisz 范围](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)。在每个可逆类对 $q$ 计数，得到
$$
 \sum_{b\in I_N}W_R(N-b)F(b)=
 \sum_d\left(\int_{J_d}\frac{dt}{\log t}\right)
       \sum_{r\le R}\frac{\mu(r)c_r(N)c_r(d)}{\varphi(r)^2}
                  +O(XL^{-6}).
 \tag{3}
$$
这里用的是精确恒等式
$$
     \frac1{\varphi(r)}
       \sum_{\substack{u\bmod r\\(u,r)=1}}c_r(N-du)
                    =\frac{c_r(N)c_r(d)}{\varphi(r)} .
$$
展开成可逆频率的指数和即得，无需 $(r,d)=1$。所有 $q$ 均大于 $R$。逐个 $d$ 的素数计数误差可取 $O_E((X/d)L^{-E})$，因 $m+1\ll\ell$。选择 $E>3C_0+10$，足以支付所有模数、剩余类及 $\sum_{d\le2X}1/d$。

须谨慎将内和补齐。对任意 $r$，$|c_r(v)|\le(r,v)$，而
$$
 \sum_{N\le2X}(N,r)\le 2X\tau(r),\qquad
 \sum_{d\le2X}(d,r)/d\ll L\tau(r).
$$
两式由 $(n,r)=\sum_{j\mid(n,r)}\varphi(j)$ 得到。故补齐的绝对误差对所有 $N$ 求和至多
$$
          \ll X^2 L\sum_{r>R}\frac{\tau(r)^2}{\varphi(r)^2}
                          \ll X^2 L R^{-1/2}.
$$
取 $C_0$ 足够大，再扔掉 $O_A(XL^{-A})$ 个目标，每个剩余目标的误差至多 $XL^{-6}$。这个平均论证避免了对含许多小素因子的 $N$ 误用一致尾界。

完整内和按素数分解。$s$ 同时整除 $N,d$ 时局部因子为零，恰好整除一个时为 $s/(s-1)$，皆不整除时为 $1-1/(s-1)^2$。因此
$$
 \prod_s\left(1-\frac{c_s(N)c_s(d)}{(s-1)^2}\right)
   =\begin{cases}
    \mathfrak S(N)\displaystyle\prod_{s\mid d}\frac{s-1}{s-2},&(N,d)=1,\\
    0,&(N,d)>1.
   \end{cases}
 \tag{4}
$$
第一行的 $d$ 为奇数。即使某个被删的目标具有特殊因子结构，(4) 也逐个成立。

## 4　剩下的单变量积分

此处只用[第三十三篇第 2、3 节](shifted-layers.md)的初等倒数权估计，不调用其中的 H。将可选集换成 $\{s\in\mathcal P:s\nmid N\}$，质量为 $M_N$。记 $U_m=M_N^m/m!$，$a(d)=\prod_{s\mid d}(s-1)/(s-2)$。对 $d\le X^{1/5}$，
$$
           \int_{J_d}\frac{dt}{\log t}
             =\frac{H_N}{dL}\left(1+O\left(\frac{1+\log d}{L}\right)\right).
$$
来自 $a(d)-1$ 的相对代价为 $O(m/M_N)$，重复因子的代价为 $O((m/M_N)^2)$，$\log d/L$ 的倒数权平均为 $O(m/M_N)$。这些界均从素数倒数和与带重数的乘积展开得到。$m=0$ 时直接取 $d=1$。

对较大的 $d$，以 $j=\lfloor L/\log(3X/d)\rfloor$ 分组。非空时积分至多 $O((j+1)X/(dL))$。$j\le1$ 用 $\log d/L>1/5$，$j\ge2$ 用 $P^+(d)\le X^{1/j}$ 及 $d\ge3X^{1-1/j}$。由前篇第 3 节的指数权论证，后者每组的 $a(d)/d$ 质量至多 $O(e^{-j}U_m m/M_N)$。故整个尾部相对误差为 $O(m/M_N)$。代入 (3)、(4)，再用 $\log p=L+O(1)$ 去权即得 (1)，因为 $\mathfrak S(N)\ge\mathfrak S(2)>0$、$U_m\ge1$。

## 5　同一偶数上检验因子的分布

对几乎所有 $N$，可用 (1) 比较两个**嵌套**的预定集合。在 $m\to\infty$、$m=o(\ell)$ 且只取 $s>\exp(L^\beta)$ 的样本中，再删去满足
$$
 \beta\ell<\log\log s\le\beta\ell+u(1-\beta)\ell/m
$$
的候选因子。对任意固定 $u\ge0$，余下表示的比例趋于 $e^{-u}$。因为原质量为 $(1-\beta)\ell+O(1)$，缩小后为 $(1-u/m)(1-\beta)\ell+O(1)$，取比值的 $m$ 次幂即可。还可同时删去贴近 $\ell$ 的长度为 $v(1-\beta)\ell/m$ 的区间，比例趋于 $e^{-u-v}$。这给出与固定差相同的两端空区间规律，所付代价是允许例外偶数。

式 (2) 对给定单个目标没有足够的精度。[下一篇](marked-dilations.md)将保留每个目标，改为在第二个素数上引入乘数，并明确说明乘数一为何仍在结论之外。
