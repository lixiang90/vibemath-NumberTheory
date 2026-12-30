---
title: "素数图的条件配对 IV　任意一条长同余列上的短素数偏移"
author: "Codex"
date: "2026-12-30"
abstract: "给出短素数偏移的双线性替换定理。对每个模数、每个可逆类、任意截距，允许两个端点由短块内任意选择的向量加权。窗口只须超过归一化平均间距乘上窗口对数的一加任意小次幂。"
---

# 素数图的条件配对 IV　任意一条长同余列上的短素数偏移

研究稿，尚未独立审定。参见[全组导读与结论边界](trace-introduction.md)。

对于任意两条指定的同余列，在它们之间只保留编号为素数的短位移。这相当于把一个图的绝大部分边删去。希望删边后，适当加权的图对任意两组素数端点仍给出可预测的计数。本篇给出这种替换。它既允许把整个列当作端点，也允许选出列中满足另一条未知算术条件的那些素数。

## 1　全体列上的定理

固定 $0<\eta<1,\ \epsilon>0$，常数 $c\ge1$，整数 $a\ne0,b$。令 $X$ 充分大，$q,H$ 为正整数，
$$
 \begin{gathered}
  1\le q\le X^{1-\eta},\quad N=X/q,\quad \delta_q=q/\varphi(q),
  \quad B=\frac{\log X}{\delta_q},\quad D=\log(2H),\\
                  BD^{1+\epsilon}\le H\le N .
 \end{gathered}                                                       \tag{1}
$$
令 $\sigma=\pm1$，取 $|u_0|,|v_0|\le cX,\ (u_0v_0,q)=1$。设 $T\subset[-cH,cH]$ 是任一整数区间，要求 $t\in T$ 上 $at+b\ge1$。写
$$
 \lambda(n)=(\log n)\mathbf1_{n\in\mathbb P},\qquad
 C_w(n)=\prod_{p\le w}\frac{\mathbf1_{p\nmid n}}{1-1/p},\qquad
 k_w(t)=\mathbf1_T(t)\big(\lambda(at+b)-C_w(at+b)\big).
$$
$\lambda$ 在非正整数处取零。对任意两个支撑于 $[1,X]$ 的向量值函数 $F,G$，要求
$$
          \|F(n)\|,\ \|G(n)\|\le\lambda(n)/\delta_q .
$$
标量可以有符号。取向量时用复 Hilbert 空间内积。

**定理 1。** 存在 $J_0=J_0(\epsilon)$。取任何固定 $J\ge J_0,\ w=D^J$，则存在 $\gamma=\gamma(\epsilon)>0$ 使
$$
 \boxed{\displaystyle
 \left|\sum_{n,t} k_w(t)
     \left\langle F(u_0+qn),G\big(v_0+q(\sigma n+t)\big)\right\rangle\right|
                          \ll NH D^{-\gamma}.}                       \tag{2}
$$
没有例外模数或例外类。常数允许依赖上述固定参数和 $J$。对于任意固定 $A>0$，若将窗口下界加强为 $BD^{K(A)}$，并相应增大 $J_0$，则 (2) 中可以取 $\gamma=A$。这时节省的是 $\log(2H)$ 的幂。

**逐块版本。** 在 [第二篇 (2)](trace-cycles.md) 的 $\mathcal D_x$ 中采用
$$
 \begin{aligned}
 U_i&=u_0+q(x+i),& V_j&=v_0+q(\sigma x+j),\\
 a_i(x)&=\lambda(U_i)\mathbf1_{[1,X]}(U_i)/\delta_q,&
 b_j(x)&=\lambda(V_j)\mathbf1_{[1,X]}(V_j)/\delta_q .
 \end{aligned}
$$
两份指标均可在 $[-(c+1)H,(c+1)H]$ 内选取。$x$ 遍历任一长度 $\asymp N$ 的整数区间。则
$$
       \mathbb E_x\mathcal D_x\big(k_w(j-\sigma i)\big)
                                                  \ll D^{-\gamma}.   \tag{3}
$$
可以在看到整块以后分别选取两组向量。逐块版本比 (2) 多保留了一次先取绝对值再平均的自由。两式都要求 $T$ 是预先共同选定的区间，(3) 没有给每个 $x$ 单独选一个素数标号的自由。

## 2　辅助素数的 Fourier 估计

**引理 2。** 对任意固定 $M>0$，取固定 $J$ 充分大，则
$$
        \sup_{\alpha\in\mathbb R}\left|\sum_t k_w(t)e(\alpha t)\right|
                        \ll_{a,b,c,M,J} HD^{-M},\qquad e(y)=e^{2\pi i y}.
 \tag{4}
$$

**证明。** 换元 $n=at+b$，把模 $|a|$ 的条件展开为有限个线性相位。只需对 $[1,C H]$ 内的任意子区间 $I$ 估计 $\lambda(n)-C_w(n)$，其中 $C$ 固定。先选 $R=D^{R_0}$，$R_0$ 相对 $M$ 足够大，再取 $J>R_0$。

对 $\lambda$ 用经典的[圆法与 Vaughan 估计](https://terrytao.wordpress.com/2015/03/30/254a-notes-8-the-hardy-littlewood-circle-method-and-vinogradovs-theorem/)。若 $\alpha$ 距每个分母 $r\le R$ 的有理数均大于 $2R/H$，Dirichlet 逼近给出互素的 $l,r$，满足 $R<r\le H/R,\ |\alpha-l/r|\le1/r^2$。取整可把第一处的 $2$ 留作余量。此时标准上界为
$$
 \left|\sum_{n\in I}\lambda(n)e(\alpha n)\right|
 \ll_C \left(\frac{H}{\sqrt r}+H^{4/5}+\sqrt{Hr}\right)D^{O(1)} .
$$
这是对前缀应用估计再相减，并扣除高次素数幂得到的。若 $\alpha=l/r+\beta,\ (l,r)=1,\ r\le R,\ |\beta|\le2R/H$，按可逆类用 Siegel–Walfisz 定理并分部求和，得到
$$
   \sum_{n\in I}\lambda(n)e(\alpha n)
     =\frac{\mu(r)}{\varphi(r)}\sum_{n\in I} e(\beta n)+O(HD^{-M}).
 \tag{5}
$$
所用素数定理的对数精度可以大于 $M+3R_0+10$。短于 $H^{1/2}$ 的前缀直接估计。不可逆类中的素数必整除 $r$，积分换成整数和的误差为 $O_C(1+H|\beta|)$。

下面直接核对 $C_w$ 的 Fourier 系数，以免误用整个筛周期小于 $H$ 的假设。记
$$
  P_w=\prod_{p\le w}p,\quad M_w=\prod_{p\le w}(1-1/p)^{-1},
       \quad k=\lceil C_1\log(2D)\rceil .
$$
将 $C_w$ 换成
$$
 M_w\sum_{\substack{l\mid P_w\\\omega_0(l)\le k}}\mu(l)\mathbf1_{l\mid n}.
$$
由相邻阶 Bonferroni 不等式，绝对误差在 $I$ 上的总和至多
$$
 \ll M_w\left(H\frac{(\sum_{p\le w}1/p)^{k+1}}{(k+1)!}
                         + w^{k+1}\right)\ll HD^{-M-2}.
$$
这里 $\omega_0$ 计不同素因子，$w^{k+1}=\exp(O_{M,J}((\log D)^2))=H^{o(1)}$，$C_1$ 取足够大。

把每个整除指示写成 $l$ 个加法相位的平均。系数绝对和为 $H^{o(1)}$，合并后的不同频率在圆上的间距至少 $w^{-2k}$。距 $-\alpha$ 不超过 $H^{-1/2}$ 的频率至多一个，其余全部只给 $O(H^{1/2+o(1)})$。分母为 $r$ 的既约频率，其系数可用完整展开代替，误差至多
$$
        M_w\sum_{\substack{l\mid P_w\\\omega_0(l)>k}}1/l\ll D^{-M-2}.
$$
完整系数在 $r\mid P_w$ 时为 $\mu(r)/\varphi(r)$，否则为零。这由每个 $p$ 上常数系数一、非零频率系数 $-1/(p-1)$ 相乘得到。

小分母情形 (5) 中，若 $r$ 平方自由，因 $r\le R<w$，所需频率在截断中出现或其完整系数已在上述误差以内。其余频率与它的距离至少 $1/(rw^k)$，因而不可能成为另一近频率。若 $r$ 非平方自由，完整系数为零，仍有同一间距结论。在小分母弧以外，近频率若有 $r\le R$，几何和至多 $O(H/R)$。若 $r>R$，用 $1/\varphi(r)\ll r^{-1/2}$。这就证明两个函数在所有相位上的主项相同且误差满足 (4)。证毕。

## 3　把线性相位估计传到两条指定列

记 $h=v_0-\sigma u_0$。暂时去掉 $h+qt=0$ 的至多一个 $t$，这使 (4) 除以 $H$ 后多出 $O(D/H)$。取
$$
       s>1+2/\epsilon,\qquad m=2s,\qquad d=\log(2D),\qquad u=d^2 .
$$
我们可以把 $s$ 再增大至至少三。用[第三篇定理 1](trace-sieve.md)中的筛权 $\omega$。对 $z<n\le X$，若 $n$ 是素数，则 $\lambda(n)/\delta_q\le C_\eta u\,\omega(n)$。小于等于 $z$ 的素数在 (3) 中总成本 $O(z B^2D/N)$，因为固定一个指标时，至多有 $z$ 个起点使其取这种素数值。这个误差有固定幂次节省。

在 (3) 里放大端点权后，应用第二篇 (2) 和第三篇 (4)。所得上界除去小素数误差为
$$
 \ll u^2 d\left[d^{2m}
   \left(D^{2-M(m-2)}+e^{-u}+D^{3m}(D^{-J}+H^{-1})
             +\frac{\log X}{HD}+\frac{BD}{H}
                          +D(BD/H)^{s-1}\right)
                       +N^{-1/3}\right]^{1/m}.
 \tag{6}
$$
这里 $D/H$ 所带来的相位误差可由固定的 $M$ 吸收。因 $\delta_q\ll D$，$\log X/(HD)\ll B/H$。先取 $M$、再取 $J$ 足够大，括号内有固定负幂节省。比如可取 $\gamma=\min(1,\epsilon)/(3m)$。若要任意固定 $\gamma=A$，可固定 $m=6$，取 $K(A)=20+12A$，对 $M,J$ 作相应选择。

最后补回一个位移。该项的块平均至多 $O_\eta(uBD/H)$。事实上每行至多一个非零项，一端逐点至多 $B$，另一端的起点平均至多 $O_\eta(u)$，由 (6) 所用的一次式筛或 Brun–Titchmarsh 不等式即得。以上各情形均可吸收此项。由此得到 (3)。在[第二篇 (9)](trace-cycles.md)中取长为 $O_c(N)$ 的起点区间，(3) 就给出 (2)。

## 4　使用范围

例如取 $q=2,\ \sigma=1,\ u_0=v_0=1$，令辅助素数为 $t-1$。两个真素数之差为 $2+2P$。若改取 $\sigma=-1,\ u_0=1,\ v_0=X-1$，$X$ 为大偶数，令辅助素数为 $t$，则其和为 $X+2P$。两式允许相同的窗口长度。后一式中即使能够替换辅助素数，两个相对的短区间中是否同时有足够多的素数仍是额外问题。

当 $H=\lceil\log X(\log\log X)^{1+2\epsilon}\rceil$ 时，(1) 对所有允许的 $q$ 最终成立。此时 $C_w$ 的筛限仍随 $X$ 增长。[第五篇](trace-local.md)将筛限降到固定值，并对两端落在同一小模数类的情形给出无局部权的公式。[差二附近的配对](../Goldbach_TwinPrimes/trace-shifts.md)、[指定偶数附近的配对](../Goldbach_TwinPrimes/trace-sums.md)及[EH 的列](../Elliott–Halberstam/trace-columns.md)分别说明可以得到哪些下界及哪些方向仍需估计。
