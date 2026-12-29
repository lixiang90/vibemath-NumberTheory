---
title: "加法约束下的约数反射 XLVIII　几乎所有目标上同时控制多组斜率"
author: "Codex"
date: "2026-12-29"
abstract: "对乘数、素数和乘积三个变量同时分段，证明几乎所有目标上任意不交长方体的配对误差平方和估计。用约数展开处理随目标改变的平方权，验证前文的单侧条件在例外集之外成立。"
---

# 加法约束下的约数反射 XLVIII　几乎所有目标上同时控制多组斜率

[第四十二篇](slope-balance.md)允许逐个指定目标，但把斜率一起求和。若允许舍去少量目标，能不能先看到截距，再决定检查哪些乘数、哪些素数和哪些乘积？本篇证明可以同时检查很多块，并控制它们的误差平方和。随后处理一个额外问题，[第四十四篇](slope-constant.md)的权本身也随截距改变。

## 1　目标与区间的量词

沿用第四十二篇的 $X,L,Y,c,C,\sigma,\lambda,\mathfrak S$。目标为 $0<|h|\le2CX$ 的偶整数。令 $B=J_b\times J_p\times J_n$ 是实轴上三个区间的直积，端点可开可闭。对整数 $b\ge1$ 定义实区间
$$
 I_b(B,h)=\{t>Y:(b,t,bt)\in B,\quad
               cX\le bt\le CX,\quad cX\le h+\sigma bt\le CX\}.
$$
先取与 $h$ 无关的复系数 $a_b$，满足 $|a_b|\le L^D\tau(b)^D$，$D$ 固定。记
$$
 \begin{aligned}
 \Delta_h(B;a)=\sum_b a_b\bigg(
     &\sum_{p\in I_b(B,h)}\log p\,\lambda(h+\sigma bp)\\
     &-\mathbf1_{(b,h)=1}\mathfrak S(bh)|I_b(B,h)|\bigg),\\
 \mathcal M_h(a)&=\sup_{\mathcal C}
          \left(\sum_{B\in\mathcal C}|\Delta_h(B;a)|^2\right)^{1/2}.
 \end{aligned}
 \tag{1}
$$
$p$ 只取素数。$\mathcal C$ 遍历任意有限的两两不交长方体族，单个长方体也可。体积和边长没有下限。

**定理 1。** 对每个固定 $A>0$，一致于上述系数，有
$$
              \boxed{\displaystyle
              \sum_h\mathcal M_h(a)\ll_{A,D}X^2L^{-A}.}
 \tag{2}
$$
特别地，预先任取至多 $L^{D'}$ 套这样的系数，除去至多 $O_{A,D,D'}(XL^{-A})$ 个目标，可同时保证两种方向和每套系数的 $\mathcal M_h(a)\le XL^{-A}$。对每个留下的目标，分块可以在看到目标后任意选择。一般系数不能在看到 $h$ 后随意挑选。第 5 节将证明一个允许的特例。

例如给分块配以系数 $z_B$，$\sum |z_B|^2\le1$，则这些误差的线性组合也有相同的界。给所有块同一个系数一，只能直接得到块数的平方根倍的误差。

## 2　真实素数减去有限的 Ramanujan 和

取 $R=L^M$，$M$ 为足够大的固定数。记 $c_r$ 为 Ramanujan 和，令
$$
 W_R(v)=\sum_{r\le R}\frac{\mu(r)c_r(v)}{\varphi(r)},\qquad
 E(v)=\mathbf1_{[cX,CX]}(v)(\lambda(v)-W_R(v)).
$$
这与斜率权 $W(b)$ 是两个不同的函数。由[第二十五篇第 2 节](off-step.md)和[第三十四篇第 2 节](goldbach-layers.md)使用的经典素数指数和估计，对任意预先给定的 $U>0$，取 $M$ 充分大有
$$
              \sup_\alpha\left|\sum_v E(v)e^{2\pi i\alpha v}\right|
                          \ll_U XL^{-U}.
 \tag{3}
$$
固定正比例区间只改变端点常数。此处所用的输入是小模数上的素数定理和次弧上的 Vaughan 型界。

在 (1) 的第一项中先只处理 $E$。把三个整数坐标放在同一个长度为二的幂的整数区间内，长度取 $O_C(X)$。对标准二进长方体 $Q$ 定义
$$
 F_Q(n)=\mathbf1_{[cX,CX]}(n)
       \sum_{\substack{bp=n,\ p>Y\\(b,p,n)\in Q}}a_b\log p,\qquad
 Z_Q(h)=\sum_n F_Q(n)E(h+\sigma n).
$$
无需把 $(b,h)=1$ 放入 $F_Q$。真实项若有公因子，因 $b\le CX/Y<cX$ 本来就为零，有限和中的这部分则要等第 4 节再消去。由 Parseval 和 (3)，
$$
            \sum_{h\in\mathbb Z}|Z_Q(h)|^2
                         \ll_U X^2 L^{-2U}\sum_n|F_Q(n)|^2 .
$$
固定三条边的二进尺度，每个整数三元组只在一个 $Q$ 中。因此
$$
 \sum_{Q\ \text{同尺度}}\sum_n |F_Q(n)|^2
       \le\sum_{cX\le n\le CX}
                \left(\sum_{\substack{bp=n\\p>Y}} |a_b|\log p\right)^2
       \ll_D X L^{O_D(1)} .
$$
最后用固定约数幂的均值上界。尺度组合只有 $O(L^3)$ 种。

每个实长方体内的整数点可分为 $O(L^3)$ 个标准二进长方体。对每个 $h$ 及每组不交的实长方体，分解后没有非空整数块被使用两次。记 $\Delta_h^E$ 为 $E$ 的贡献，Cauchy 不等式给出
$$
       \sum_{B\in\mathcal C}|\Delta_h^E(B;a)|^2
                            \ll L^3\sum_Q |Z_Q(h)|^2 .
$$
右端与 $\mathcal C$ 无关。先取上确界，再对 $h$ 求和，所得至多 $X^3L^{-2U+O_D(1)}$ 的常数倍。开方并对目标用 Cauchy 不等式，即得 (2) 的这部分。

## 3　短模数上的素数变量

将 $\lambda$ 换成 $W_R$ 后，固定 $b$，对 $p$ 在 $I_b(B,h)$ 中按模 $r\le R$ 分组。非空时 $X/b\gg Y$，且 $Y>R$。因 $\log Y=L/\ell$，每个端点都在 Siegel–Walfisz 定理的适用范围，任意固定负对数幂精度都可达到。用
$$
   \frac1{\varphi(r)}\sum_{u\bmod r}^{*} c_r(h+\sigma bu)
                   =\frac{c_r(h)c_r(b)}{\varphi(r)}
$$
得到主项
$$
             \sum_b a_b |I_b(B,h)|
                 \sum_{r\le R}\frac{\mu(r)c_r(h)c_r(b)}{\varphi(r)^2}.
 \tag{4}
$$
星号表示只取可逆类。将左边的 Ramanujan 和展开，每个可逆频率下对 $u$ 求和都产生 $c_r(b)$，故上式无需 $b$ 可逆。

记这一步的误差为 $E_B'$。对任意固定 $P>0$，逐模、逐类产生的固定对数幂都可由先提高素数定理精度吸收，因而
$$
          \sup_B |E_B'|\ll_{P,M,D} XL^{-P}.
$$
具体地，每个 $b$ 所用的误差尺度是 $X/b$，再用 $\sum_{b\le CX}|a_b|/b\ll L^{O_D(1)}$。对许多块不能把这个统一误差直接乘块数。固定 $b$ 时，不交块产生两两不交的实区间 $I_b(B,h)$。将 $W_R$ 和 (4) 分别取绝对值，用 $|c_r(v)|\le\varphi(r)$、总实长度 $O(X/b)$ 及总素数权 $O(X/b)$，得到
$$
           \sum_{B\in\mathcal C}|E_B'|\ll_{M,D} XL^{O_{M,D}(1)}.
$$
以上两式相乘控制平方和。选定 $M$ 之后再取 $P$ 充分大即可。此步直接处理实区间，故基准长度没有取整误差。

## 4　补齐局部乘积

(4) 内和补至无穷时，对每个固定 $b,h$ 绝对收敛，值为
$$
           \prod_s\left(1-\frac{c_s(h)c_s(b)}{(s-1)^2}\right)
                     =\mathbf1_{(b,h)=1}\mathfrak S(bh).
$$
若 $s$ 同时整除 $b,h$，因子为零。只整除一个时为 $s/(s-1)$，两个都不整除时为 $1-1/(s-1)^2$。

要一致控制所有不交分块的尾项，先用绝对值和控制平方和的平方根。仍以每个 $b$ 的总长度 $O(X/b)$ 为界。平方自由的 $r$ 有 $|c_r(u)|\le(r,u)$，并且
$$
 \sum_h(r,h)\ll_C X\tau(r),\qquad
 \sum_{b\le CX}\frac{|a_b|(r,b)}b
                  \ll_D L^{O_D(1)}\tau(r)^{D+1}.
$$
第一式利用 $h\ne0$，第二式以 $\sum_{d\mid r,\,d\mid b}d$ 控制公约数，再写 $b=dj$。故对 $h$ 求和后尾项至多
$$
       X^2 L^{O_D(1)}
          \sum_{r>R}\frac{\tau(r)^{D+2}}{\varphi(r)^2}
                 \ll_D X^2 L^{O_D(1)} R^{-1/2}.
$$
增大 $M$ 可同时满足此处和 (3) 所需精度。三部分合并给出 (2)。把 (2) 中的指数先提高到 $2A+D'+1$，再用 Markov 不等式和并集界，得到定理 1 的例外集断言。

## 5　把随目标改变的权展开

在每个 $h$ 上，只要 $(b,h)>1$，(1) 中该 $b$ 的真实项和基准都为零。故对系数可以只要求等式在 $(b,h)=1$ 时成立。

**推论 2。** 取固定的 $Z_0\le X^{1/4}$ 和与 $h$ 无关的一致有界实函数 $F(r)$，定义在奇平方自由 $r\le Z_0$ 上。用[第四十三篇](slope-weights.md)的 $u_r,k_r$，允许
$$
 a_b(h)=w_b\,c(h)
       \left(\frac1L\sum_{\substack{r\le Z_0,\ \mu^2(r)=1\\(r,h)=1}}
                              F(r)u_r(b)\right)^2,
 \qquad |w_b|\le L^D\tau(b)^D,\quad |c(h)|\le L^D.
 \tag{5}
$$
这里 $w_b$ 与 $h$ 无关，$Z_0,F,w_b$ 都可随 $X$ 变。此时 (2) 及例外集结论仍成立，隐常数另可依赖 $F$ 的一致上界。

对奇平方自由 $d\le Z_0$ 写
$$
       J_d(b)=\frac1L
        \sum_{\substack{r\le Z_0/d,\ r\ {\rm odd}\\ \mu^2(r)=1,\ (r,d)=1}}
                        F(dr)u_r(b).
$$
按约数基展开，每个系数绝对值至多
$$
           \frac{\|F\|_\infty}L
                \prod_{s\mid j}(1+k_s)
                   \sum_{\substack{r\le X,\ r\ {\rm odd}\\\mu^2(r)=1}}k_r
                           \ll \tau(j)
$$
其中 $j$ 是该项所测的约数。最后用第四十三篇式 (4) 取 $h=2$。所以 $|J_d(b)|\ll\tau(b)^2$，对 $d$ 一致。

在 $(b,h)=1$ 上，对 (5) 中的互素条件作 Möbius 展开。若 $d\mid h$，有 $u_d(b)=k_d$，于是括号内**恰为**
$$
                 \sum_{\substack{d\mid h\\d\ {\rm odd},\ \mu^2(d)=1\\d\le Z_0}}
                             \mu(d)k_d J_d(b).
$$
平方后按 $d,e$ 展开。由三角不等式，去掉外层的 $d,e\mid h$ 限制，
$$
     \sum_h\mathcal M_h(a(h))
       \le L^D\sum_{d,e}k_d k_e
                         \sum_h\mathcal M_h(w J_d J_e).
$$
对每对 $d,e$，内层是一个与目标无关的系数问题。定理 1 的常数一致，外层总代价仅为 $O(L^{D+2})$。先提高 (2) 的精度就得到推论。这里对各对系数的**平均误差**加权求和，避免了给大量不同的系数分别删除例外目标。

[复算程序](verify_slopes.py)中的 `box_check()` 用整数约数公式计算 $c_r$，在 $1\le r\le60$ 上核对了第 3 节的 $8640$ 个局部等式，包含不可逆的 $b$ 和非平方自由模数。再用有理系数在 $Z_0=75$ 的支撑上比较直接限制 $(r,h)=1$ 和上述展开，核对了 $494$ 个互素的 $(b,h)$。这些是有限代数检查。

## 6　对两个判据的应用

**第一种。** [第四十四篇第 6 节](slope-constant.md)取 $w_b=\mathbf1_{b\ge2,\ (b,P(z))=1}$，$F$ 为九次迭代多项式在 $r$ 上的值。$\Sigma$ 和归一化分母的作用并入 $c(h)$，由该篇分母的正下界与 $\Sigma\ll1+\ell$，满足 (5)。单个长方体取 $J_n=I$ 即得
$$
                    U_z=V_z+O_A(XL^{-A})
 \tag{6}
$$
对除 $O_A(XL^{-A})$ 个以外的全部目标成立。因 $V_z/S\to C_9-1>0$，这些目标满足所需的 $1.28769$ 上界。与第四十二篇的加筛恒等式合并也给出 $T_1=S+O_A(XL^{-A})$。只取 $b=1$ 同样能得到这个经典的几乎处处结论。分块估计还给出了非单位斜率怎样分布的信息。

**第二种。** [第四十七篇](slope-layers.md)取 $w_b=\mathbf1_{b\in\mathcal B_a}$，并限制 $J_p=(X^a,\infty)$。前两行直接用定理 1，末行的线性函数平方权用推论 2。删去 $p\mid b$ 的总损失至多 $O(XL^{O(1)}/X^a)$，因为 $p^2\mid bp$ 且 $p>X^a$，该集合上的权有界。于是对这三种权和筛限，在共同的例外集之外有
$$
                   U_a(W)=V_a(W)+O_A(XL^{-A}).
$$
三种 $V_a(W)$ 均 $\gg S$，只看 $X^{1/4}<b<X^{1/3}$ 的素数就足够。这些 $b$ 在末行也有 $W(b)=1$，排除 $b\mid h$ 的倒数质量为 $o(1)$。这表明有限层上界在绝大多数移动目标上有余量。

**还缺什么。** 对 $X<N\le2X$ 的偶数取 $h=N,\sigma=-1,I=(N/3,2N/3]$，这里的同一例外集允许各个 $N$ 选择自己的区间。对固定差 $h=2$，例外集每一次都可能含有它。因而第二行针对固定差的条件仍未验证。即便对偶数和，也没有消去所有例外。一个更具体的问题是，对第四十四篇的加筛权，能否逐目标排除非单位斜率上约 $S$ 大小的**正超额**。式 (2) 控制的是这些偏差在许多目标间的总量，缺少使一个异常目标迫使许多其他目标同时异常的推论。
