---
title: "加法约束下的约数反射 XLII　从对数分解到不同斜率的配对恒等式"
author: "Codex"
date: "2026-12-29"
abstract: "把一个素数端写成乘积，给乘数加非负约数权。利用 von Mangoldt 卷积和经典分布定理，在每个指定目标上计算全部斜率的加权总量。将原方程的配对缺额转成其他斜率上真实素数配对的超额，并独立计算比较基准。"
---

# 加法约束下的约数反射 XLII　从对数分解到不同斜率的配对恒等式

[第四十篇](matched-models.md)的整数表可以通过许多分布测试，却没有指定的配对。本篇回到真实素数的一条逐点恒等式。一个整数的全部素数幂约数携带的对数之和恰为该整数的对数。把这个恒等式用在一端，另一端仍然只取素数，就能同时研究一族斜率，**其中包含原方程**。

本篇和随后两篇只用经典估计，不用此前的预印本假设 H。关于如何利用两类分布估计检测素数，可对照 [Ford 与 Maynard 的筛法研究](https://arxiv.org/abs/2407.14368)。下文只讨论一个具体的带权配对问题，不主张文献优先权。

## 1　两种总量

取固定 $0<c<C$，$I$ 为长度 $H\asymp X$ 的实区间，$m=h+\sigma n$，$\sigma=\pm1$，$h\ne0$ 为偶整数，$n\in I$ 时 $n,m\in[cX,CX]$。$h$ 可随 $X$ 变化。令
$$
 L=\log X,\quad \ell=\log L,\quad Y=\exp(L/\ell),\quad
 Z=X^{1/4}/Y .
$$
所有参数在充分大 $X$ 上使用。$\lambda(v)$ 是素数上的 $\log v$，其余为零。$\Lambda$ 是包括素数幂的 von Mangoldt 函数。用
$$
 \mathfrak S(k)=\prod_{s\mid k}(1-1/s)^{-1}
     \prod_{s\nmid k}(1-1/(s-1)^2),\qquad
 \Sigma=\mathfrak S(h),\qquad S=H\Sigma ,
$$
其中 $s$ 始终取素数。$\Sigma\ge\mathfrak S(2)>0$。对 $b\ge1$ 定义
$$
       I_b=\{t>Y:bt\in I\},\quad
       T_b=\sum_{p\in I_b}\log p\ \lambda(h+\sigma bp),
       \qquad B_b=\mathbf1_{(b,h)=1}|I_b|\mathfrak S(bh).
 \tag{1}
$$
$p$ 取素数，$|I_b|$ 为实长度。$T_b$ 是两个素数的对数加权配对数，$B_b$ 由区间长度和局部禁类计算。$b=1$ 时 $T_1$ 是原配对，$B_1=S$。哥德巴赫取 $h=N,\sigma=-1$，于是其他方程是 $bp+q=N$。差二取 $h=2,\sigma=1$，其他方程是 $q=bp+2$。若 $(b,h)>1$，非空区间中 $b\le CX/Y<cX$，第二端不可能为素数。

给定实权
$$
 W(b)=\sum_{d\mid b}c_d\ge0,\qquad W(1)=1 ,
$$
其中 $c_d$ 只支撑在与 $h$ 互素的平方自由 $d\le Z^2$ 上，$|c_d|\le L^D\tau(d)^D$，$D$ 固定，$\tau$ 为约数个数。记
$$
 Q=\sum_d\frac{c_d}{\varphi(d)},\qquad
 Q_{\log}=\sum_d\frac{c_d\log d}{\varphi(d)},\qquad
 C_W=\frac{LQ-Q_{\log}}{\Sigma}.
$$
要求 $LQ\ll\Sigma$。[下一篇](slope-weights.md)给出具体非负权，并解释这个归一化。记
$$
             U=\sum_{b\ge2}W(b)T_b,\qquad
             V=\sum_{b\ge2}W(b)B_b .
$$

**定理 1。** 对每个允许的目标一致有
$$
 \begin{aligned}
 T_1+U &= C_W S+O(S/\ell),\\
 S+V   &= C_W S+O(S/\ell).
 \end{aligned}
 \tag{2}
$$
特别地，
$$
              \boxed{\displaystyle T_1-S=V-U+O_A(XL^{-A})\qquad(A>0).}
 \tag{3}
$$
式 (3) 比直接将两行相减更精确，第 5 节会核对全部次项。若 $C_W\to C_*>1$，$T_1=o(S)$ 就迫使 $U/V\to C_* /(C_*-1)$。反之，若 $U/V$ 比这个临界值小一个固定正数，则 $T_1\gg S$。**前者是缺失配对的必要后果，后者的逐目标上界尚未证明。** 下文单独算两行主项，没有假定任何一个非单位斜率满足素数对渐近式。

## 2　按乘数求和时消去素性要求

对每个正整数 $n$，
$$
 \begin{aligned}
 \sum_{bk=n}W(b)\Lambda(k)
 &=\sum_{d\mid n}c_d\sum_{k\mid n/d}\Lambda(k)
   =\sum_{d\mid n}c_d\log(n/d).
 \end{aligned}
 \tag{4}
$$
内和按每个素因子的幂次相加。此处 $W$ 施加在余因子 $b$ 上。若改成 $W(n)$，右端就会不同。

将 (4) 乘 $\lambda(h+\sigma n)$ 在 $I$ 上求和。对每个 $d$，第二端在模 $d$ 的可逆类 $h$ 中。由 [Bombieri–Vinogradov 定理](https://kskedlaya.org/ant/chapter-19.html)和分部求和，任给固定 $A>0$，总和为
$$
       H(\bar L Q-Q_{\log})+O_A(XL^{-A}),\qquad
       \bar L=\frac1H\int_I\log t\,dt=L+O(1).
 \tag{5}
$$
说明所需的一致性。以下的模数至多 $Z^2Y=X^{1/2}/Y$，在该定理任意固定精度的范围内。可在 $[cX,CX]$ 上先取网格间隔 $X/L^F$，两端分别应用定理。网格间用每类至多 $X/(rL^F)+1$ 个整数及权 $O(L)$，先取 $F$ 足够大即可对端点取上确界。高次素数幂在每模的粗界 $O(\sqrt X L^2)$ 也可相加。设所得每模最大误差为 $E_r$，再用 $E_r\ll XL/r$ 和
$$
     \sum_r \tau(r)^j E_r
        \le \left(\sum_r E_r\right)^{1/2}
             \left(O(XL)\sum_{r\le X}\tau(r)^{2j}/r\right)^{1/2}.
$$
后一个约数和由 Euler 乘积至多为固定对数幂。故可以支付固定对数幂及约数幂。反向斜率只颠倒端点。先把积分合并再换 $\bar L$ 为 $L$，代价 $O(HQ)$。

## 3　去掉小变量和高次幂

令 $g_s=1/(s-1)$，只取 $s\nmid h$。用互相独立、成功概率 $g_s$ 的零一变量 $x_s$ 代替 $s\mid b$ 的指示。因支撑有限，每一种零一模式都能由某个整数实现，故 $W(x)\ge0$。于是
$$
  Q=\mathbb E W,\quad
  Q_s=\sum_{s\mid d} c_d/\varphi(d)
          =Q-\mathbb E(W\mid x_s=0),\quad |Q_s|\le Q .
 \tag{6}
$$
最后用 $g_s\le1/2$，若 $s$ 不参与权则 $Q_s=0$。

在 (4) 左侧取 $k=s^j\le Y$。若 $s\mid h$ 则无贡献。否则展开 $W(b)$，第二端的模数是 $ds^j$，即使 $s\mid d$ 仍是乘积。由
$$
 \sum_d\frac{c_d}{\varphi(ds^j)}
                    =\frac{Q-Q_s/s}{\varphi(s^j)}
$$
和前节的同一分布估计，小变量总贡献至多
$$
          \ll HQ\sum_{s^j\le Y}\frac{\log s}{\varphi(s^j)}
                     +O_A(XL^{-A})\ll HQ\log Y+O_A(XL^{-A}).
$$
同一模数的分解数不超过约数个数。$LQ\ll\Sigma$ 给出 $O(S/\ell)$。

对 $s^j>Y,j\ge2$，直接用 $W(b)\le L^D\tau(b)^{D+1}$ 及约数幂均值上界。所有这类项的和至多
$$
      X L^{O_D(1)}\sum_{j\ge2,\ s^j>Y}\frac{\log s}{s^j}
                        \ll X L^{O_D(1)}Y^{-1/4}.
$$
最后提出 $Y^{-1/4}$ 后级数绝对收敛。余下恰为 (1) 中所有素数项，(2) 第一行得证。

## 4　不使用素数配对数据计算基准

写
$$
 u_h(b)=\mathbf1_{(b,h)=1}\prod_{s\mid b,\ s>2}\frac{s-1}{s-2},
 \quad B_b=\Sigma |I_b| u_h(b).
$$
由积分换序
$$
       \sum_b W(b)B_b=\Sigma\int_I
                         \sum_{b<t/Y} W(b)u_h(b)/b\,dt .
 \tag{7}
$$
对 $x=t/Y$ 及支撑内 $d$，有
$$
 \sum_{\substack{b<x\\d\mid b}}\frac{u_h(b)}b
 =\frac{1}{\Sigma\varphi(d)}
      \left(\log(x/d)+c_h+\sum_{s\mid d}\frac{\log s}{(s-1)^2}\right)
   +O\left(\frac{u_h(d)}d (x/d)^{-1/4} X^{o(1)}\right),
 \tag{8}
$$
其中
$$
     c_h=\gamma_{\rm E}
              +\sum_{s\mid h}\frac{\log s}{s-1}
              -\sum_{s\nmid h}\frac{\log s}{(s-1)^2}
                 =O(1+\ell).
$$
$\gamma_{\rm E}$ 为欧拉常数。证明时写 $b=dj$，$u_h(dj)/u_h(d)$ 是常数一函数与平方自由支撑函数 $v$ 的 Dirichlet 卷积。$v(s)$ 在 $s\mid h$ 时为 $-1$，$s\mid d$ 时为零，其余为 $1/(s-2)$。用调和级数的展开，
$$
 \sum_{j<x/d}\frac{u_h(dj)}{j u_h(d)}
 =\sum_{e<x/d}\frac{v(e)}e\big(\log(x/(de))+\gamma_{\rm E}+O(de/x)\big).
$$
将前两项补齐。$\sum_e |v(e)|e^{-3/4}=X^{o(1)}$，因为非例外 Euler 因子绝对收敛，例外部分至多 $\prod_{s\mid h}(1+s^{-3/4})=X^{o(1)}$。这也控制带 $\log(e/(x/d))$ 的尾部。常数项来自 Euler 乘积及其导数，尤其
$$
             \frac{u_h(d)}d\prod_s(1+v(s)/s)=\frac1{\Sigma\varphi(d)}.
$$
$s\mid h$ 的对数和在 $s\le L$ 用 Mertens 公式，在 $s>L$ 用 $\sum_{s\mid h}\log s\le \log |h|$，故得到 (8)。

将 (8) 乘 $c_d$ 求和。因 $x/d\gg X^{1/2}Y$，尾项可绝对相加。与 $d$ 有关的最后一项由 (6) 控制，
$$
         \left|\sum_{s\nmid h}\frac{\log s}{(s-1)^2}Q_s\right|\ll Q.
$$
代入 (7)，得 $H((\bar L-\log Y+c_h)Q-Q_{\log})+O(HQ)+o(X)$，其中尾项实际节约固定的 $X$ 幂。于是 (2) 第二行成立。

## 5　两种次项恰好相同

令 $D_b=T_b-B_b$。有更强的一致估计，对任意固定 $A,j>0$，
$$
 \boxed{\displaystyle
       \sum_{d\le Z^2\sqrt Y}\tau(d)^j
            \left|\sum_{d\mid b}D_b\right|
                   \ll_{A,j} XL^{-A}.}
 \tag{9}
$$
注意这里对 $d$ 没有平方自由要求，内和包括 $b=1$，但只有 $d=1$ 的内和能看到它。由 (9) 展开 $W$，就得到式 (3)。证明 (9) 时允许给所有 $d$ 配任意满足 $|c_d|\le\tau(d)^j$ 的实系数，最后取各个内和的符号即可。与 $h$ 不互素的 $d$ 贡献零。公式 (4)、(5)、(8) 对这些系数仍成立，因为局部乘积只依赖 $d$ 的素支撑，而分母中保留完整的 $d$。截断增大到 $Z^2\sqrt Y$ 以后，所需模数仍至多 $Z^2Y^{3/2}=\sqrt{X/Y}$，且 $x/d\gg\sqrt{XY}$。

第 3 节中 $s^i\le Y$ 的主项若保留精确值，除以 $H$ 后为
$$
    Q\sum_{\substack{s^i\le Y\\s\nmid h}}\frac{\log s}{\varphi(s^i)}
    -\sum_{\substack{s^i\le Y\\s\nmid h}}\frac{Q_s\log s}{s\varphi(s^i)} .
$$
这里 $i\ge1$，此时 $Q,Q_s$ 按原来的约数和定义，可正可负，绝对值至多固定对数幂。由素数定理分部求和，
$$
    \sum_{n\le Y}\frac{\Lambda(n)}n
            =\log Y-\gamma_{\rm E}+O_E(L^{-E})
$$
对每个固定 $E$ 成立。具体地，模数一的素数定理有任意负对数幂误差，故与 $\log Y$ 的差收敛到常数且尾项有此精度。对 $\xi>0$ 用权 $n^{-\xi}$ 作 Abel 求和，再比较 $-\zeta'(1+\xi)/\zeta(1+\xi)=1/\xi-\gamma_{\rm E}+O(\xi)$ 得到该常数。

将 $1/s^i$ 换成 $1/\varphi(s^i)$ 时，每个素数补入的完整系数是 $1/(s-1)^2$。再去掉 $s\mid h$ 的完整系数 $s/(s-1)^2$。所以
$$
 \begin{aligned}
   \sum_{\substack{s^i\le Y\\s\nmid h}}\frac{\log s}{\varphi(s^i)}
      &=\log Y-c_h+O_E(L^{-E}),\\
   \sum_{\substack{s^i\le Y\\s\nmid h}}\frac{Q_s\log s}{s\varphi(s^i)}
      &=\sum_{s\nmid h}\frac{Q_s\log s}{(s-1)^2}+O_E(L^{-E}).
 \end{aligned}
$$
补齐时 $s>\sqrt Y$ 的收敛级数尾可直接求和，$s\le\sqrt Y$ 的每个几何尾从 $s^i>Y$ 开始。对 $s\mid h$ 另用 $\sum_{s\mid h}\log s\le\log |h|$。因此从 (5) 扣除小变量后，剩下的主项恰为
$$
 H\left((\bar L-\log Y+c_h)Q-Q_{\log}
                       +\sum_{s\nmid h}Q_s\frac{\log s}{(s-1)^2}\right).
$$
这正是 (7)、(8) 的完整主项。其余步骤均已节约任意固定对数幂，不需要权非负，故得 (9)。

## 6　其他斜率的二次相关

令 $F(b),G(b)$ 是支撑在 $d\le Z$ 上的两个约数和，系数受固定约数幂和对数幂控制。展开乘积，最小公倍数至多 $Z^2$。由 (9) 有
$$
      \sum_{b\ge2}D_b F(b)G(b)
       =(S-T_1)F(1)G(1)+O_A(XL^{-A}).
 \tag{10}
$$
例如 $F(1)=0$ 时，双线性和的绝对值小于任意预定负对数幂乘 $X$。这里的结论是对每对允许的测试函数成立，并没有把相同误差直接解释为任意维数下的矩阵范数估计。

**加筛推论。** 令 $z=\exp(L/\ell^4)$，$P(z)=\prod_{s\le z}s$。把 (10) 左边限制到 $(b,P(z))=1$，右边和误差均不变。

取 $J=\lfloor\ell^2\rfloor$，只对至多 $J$ 个不同小素数作包含排除。所添的模数至多 $z^J\le\sqrt Y$。与 $F,G$ 的支撑取最小公倍数后仍在 (9) 范围内，每个系数至多损失固定的约数幂和对数幂。含 $b=1$ 的项未变。截断的点态误差由 $b$ 的小素因子中选出 $J+1$ 个的方式数控制。用 $|D_b|\ll XL^2/b$，$|F(b)G(b)|\ll L^a\tau(b)^a$，对某个固定 $a$，总误差至多
$$
    X L^{O_a(1)}
       \sum_{\substack{e\mid P(z)\\\omega(e)=J+1}}\frac{\tau(e)^a}{e}
        \le X L^{O_a(1)}
              \frac{(2^a\sum_{s\le z}1/s)^{J+1}}{(J+1)!}.
$$
第一步写 $b=ej$，用 $\tau(ej)\le\tau(e)\tau(j)$ 及调和约数和。因分子括号为 $O_a(\ell)$，误差节约任意固定对数幂。这证明加筛推论。

这条关系用到了乘数和原整数之间的确定性约束。任意把素数换成稀疏整数表时，(4) 的第二个等号通常就会失效。[第四十五篇](sieve-stability.md)将给出一个例子，其中每个其他斜率都满足自己的配对主项，而原方程没有一对。它说明 (4) 在这里承担了什么作用。下一步是选择 $W$，使 (3) 中足以推出正下界的容许超额尽可能大。
