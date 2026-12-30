---
title: "加法图与 EH III　增添一个素数时的零点混合与共同抽样"
author: "Codex"
date: "2026-12-30"
abstract: "在原尺度的 Dirichlet 零点窗口中加入辅助素数模。无条件估计该方向全部非主特征的混合平方和，保留每个原模数及其最坏类。证明一段模数可共用少量辅助剩余类，每个样本只读对数幂个整数位置。这里仍留下原模数的共同方向。"
---

# 加法图与 EH III　增添一个素数时的零点混合与共同抽样

若把一个可逆类模 $q$ 再按一个素数 $p$ 细分，零点和会分成两部分。一部分在所有细类上相同，另一部分由模 $p$ 的非主特征给出。本文在不设 GRH 的条件下估计**后一部分的总能量**。前一部分保留了原来的难题。后文还给出一个不需要输入原零点和的稀疏读取公式。

使用[原尺度共同窗口](https://github.com/lixiang90/vibemath-NumberTheory/blob/4dcb39bbf2b47257af3089361edafaeb6e4b30b9/Elliott–Halberstam/same-scale.md)及[两条带的解析权](https://github.com/lixiang90/vibemath-NumberTheory/blob/4dcb39bbf2b47257af3089361edafaeb6e4b30b9/zeros-exact-distribution/two-strip-weight.md)的记号。下面列出所用的变换和界，以便核对新增的辅助导子范围与最大值位置。

## 1　零点坐标

设
$$
 \begin{gathered}
 L=\log X,\quad\ell=\log L,\quad \sqrt X\le M\le Xe^{-\ell^2},
 \quad D=\log(X/M),\quad Q_0=\sqrt X e^{-\ell^2},\\
 R=1024L/D,\qquad a_0=\sqrt{\ell/D},\qquad
 T=\pi^{-1}\log(R/a_0).
 \end{gathered}
$$
固定 $C\ge10$ 和 $J>0$，置
$$
 \begin{aligned}
 H_R(w)&=\frac{Rw}{R+w}-\frac{3w}{(1+w)^2}+\frac{2w}{(1+w)^3}
         -\frac{3iw^2}{(1+w)^2}+\frac{w^2}{R(1+w)^2},\\
 H_R^*(w)&=\overline{H_R(\bar w)},\qquad
 w_\pm=a_0\exp(\pm i\pi(s-1/2)),\\
 F(s)&=\exp\left(C\ell(s-1)^2-
           \frac{D}{128}(H_R(w_+)+H_R^*(w_-))\right),\\
 W(x)&=\frac1{2\pi}\int_{\mathbb R}F(1+iu)x^{-1-iu}\,du,\qquad
 \mathcal T_J=\{j/L:j\in\mathbb Z,\ |j|\le L^{J+1}\}.
 \end{aligned}
 \tag{1}
$$
本篇的 $W$ 专指 Mellin 逆变换。对本原导子不超过 $X$ 的任一 Dirichlet 特征 $\eta$，用 $\eta^\circ$ 表示诱导它的本原特征，包括导子一的情形。记
$$
 Z_\eta(t)=-\sum_{\substack{\rho=\beta+i\gamma\\|\gamma-t|\le T}}
                  X^\rho F(\rho-it),\qquad
 U_t(n)=\Lambda(n)W(n/X)e^{-it\log(n/X)} .
$$
零点取 $L(s,\eta^\circ)$ 的全部非平凡零点，按重数计。对于导子一取普通 $\zeta$ 的非平凡零点。在 $q$ 上定义
$$
      Z_q(a,t)=\frac1{\varphi(q)}\sum_{\chi\bmod q}
                    \overline{\chi(a)} Z_\chi(t).
 \tag{2}
$$
求和包括诱导特征。取 $\chi$ 的本原导子等于 $q$ 的部分记为 $Z_q^*(a,t)$，归一化因子仍为 $\varphi(q)$。第二种坐标就是原尺度共同窗口中的 $P_q(a,t)$。

## 2　新增一个素数后的不等式

将 $(Q_0,M]$ 划分为二倍段 $Q<q\le 2Q$，最后一段截在 $M$。取精度 $A\ge1$，令
$$
     B=8A+2C+2J+100,\quad N=\lceil X/Q\rceil,\quad P=N/L^{B+3}.
$$
用[稀疏大素数层定理](../算术张量几何与合成算术上同调/graph-sparse.md)选一张长度 $\asymp_B L^B(\log N)/\ell$ 的素数表 $\mathcal P_Q\subset(P,2P]$，满足该篇式 (4)。可同时满足[配对篇](graph-dispersion.md)第 4 节的避开例外条件。对固定 $q$，用 $\mathbb E_p'$ 表示在表中 $p\nmid q$ 的素数上取均值，删去的比例 $O(L^{1-B})$。这里 $pq\ll X/L^{B+3}<X$。

**定理 1。** 一致于本段中每个 $q$ 和每个可逆 $a\bmod q$，有
$$
 \boxed{\displaystyle
 \mathbb E_p'\sum_{\substack{\psi\bmod p\\\psi\ne\psi_0}}
   \max_{t\in\mathcal T_J}
     \left|\frac1{\varphi(q)}
          \sum_{\chi\bmod q}\overline{\chi(a)}Z_{\chi\psi}(t)\right|^2
              \ll_{A,C,J}(X/q)^2 L^{-2A}.}
 \tag{3}
$$
内层若只对本原 $\chi\bmod q$ 求和，右端另乘 $\tau(q)^2$ 即可。这时每个 $\chi\psi$ 都是模 $pq$ 的本原特征。最大剩余类可以在 $\mathbb E_p'$ 外面取。这里没有交换这两个运算。

由模 $p$ 特征正交性，令 $(a,b)$ 表示中国剩余定理给出的类，有精确分解
$$
 \begin{aligned}
 (p-1) Z_{pq}((a,b),t)&=Z_q(a,t)\\
 &\quad+\sum_{\psi\ne\psi_0}\overline{\psi(b)}
        \frac1{\varphi(q)}
           \sum_{\chi\bmod q}\overline{\chi(a)}Z_{\chi\psi}(t).
 \end{aligned}
 \tag{4}
$$
非主部分的平方对 $b$ 取平均，恰好等于 (3) 中相应固定 $t$ 的和。只留本原 $\chi$ 时，(4) 第二行变成 $(p-1)Z_{pq}^*((a,b),t)$。第一行的常数部分 $Z_q$ 或 $Z_q^*$ 没有被 (3) 估计。

## 3　从同一窗口走到列内 Fourier 能量

先列出前稿给出的解析输入。对每个 $n$，有
$$
       |W(x)|\ll_{C,k}\min\left(e^{D/5},\
                    L^{C/4}x^{-1/2},\
                    \frac{\ell^k}{x(1+|\log x|)^k}\right).
 \tag{5}
$$
对 $t\in\mathcal T_J$，显式公式给
$$
 \sum_{n\ge1}\eta(n)U_t(n)
     =\mathbf1_{\eta^\circ=1} X F(1-it)+Z_\eta(t)+O_{C,J}(e^{D/4})
                 \qquad(\eta\bmod d,\ d\le X).
 \tag{6}
$$
说明这里扩展的范围。[原尺度共同窗口引理 1](https://github.com/lixiang90/vibemath-NumberTheory/blob/4dcb39bbf2b47257af3089361edafaeb6e4b30b9/Elliott–Halberstam/same-scale.md)的移线证明只用到 $\log(3d)\ll L$。右线为 $1+1/1000$，左线为 $-1/1000$。窗口外每个零点有 $X^{-2}$ 乘高斯衰减的界，局部零点计数至多对数级。导子一时额外穿过 $1-it$ 的极点，残数正是 (6) 的第一项。导子较小时仍使用原来的 $D,F,T$，不重新缩窄窗口。诱导造成的差只来自整除 $d$ 的素数幂，在 $n\le X$ 上用 (5) 第一项，在 $n>X$ 上按二倍段用第三项，总代价 $\ll e^{D/5}L^{O(1)}$。这些都可并入 (6)。

固定 $d\mid q$，$1\le a_d\le d$ 为 $a\bmod d$ 的代表。在 $\psi\ne\psi_0$ 时不出现极点。由 (6) 得
$$
 \frac1{\varphi(d)}\sum_{\chi\bmod d}\overline{\chi(a)}
               Z_{\chi\psi}(t)
       =\sum_{s\ge0} U_t(a_d+sd)\psi(a_d+sd)+O(e^{D/4}).
 \tag{7}
$$
在右边按 $s$ 的连续 $N$ 个位置分块。对任一块的权 $x_s=U_t(a_d+sd)$，令 $F_b$ 为块中 $a_d+sd\equiv b\bmod p$ 的权和。因为 $p\nmid d$，这给列指标模 $p$ 的置换。乘法正交性和最小二乘原理给
$$
 \begin{aligned}
 \sum_{\psi\ne\psi_0}\left|\sum_s x_s\psi(a_d+sd)\right|^2
 &=(p-1)\sum_{b\ne0}
       \left|F_b-\frac1{p-1}\sum_{c\ne0}F_c\right|^2\\
 &\le p\sum_b\left|F_b-\frac1p\sum_c F_c\right|^2
      =V_p(x).
 \end{aligned}
 \tag{8}
$$
最后一个量正是第八篇的加法能量。这里既改变了表示类型，又保留了原类 $a$，不需要在 $a$ 上平均。

记 $H_d=X/d$。分块使
$$
        \sum_{\rm blocks}\left(\sum_s |x_s|^2\right)^{1/2}
                         \ll_C \frac{H_d}{\sqrt N} L^{C/4+6}.
 \tag{9}
$$
具体地，先把 $n\le X$ 自成一段，再把每个 $2^j X<n\le2^{j+1}X$ 自成一段，各段内独立划块。第一段的平方和由 (5) 前两项至多
$O(L^2(e^{2D/5}+H_d L^{C/2+1}))$，因为除首个位置外可求调和和。$H_d\ge e^D$，块数 $O(H_d/N)$。Cauchy 给所需界。第 $j$ 段的块数 $O(2^j H_d/N)$，单项由 (5) 至多
$O((L+j)2^{-j}\ell^5/(1+j)^5)$。求和得到 (9)。

在 $p,\psi$ 的二范数中用三角不等式，按块使用 (8) 和第八篇的方差界，再用 (9)。对固定 $t$，(7) 左端在这一范数下至多
$$
       \ll_{C,J} L^{-B/2}H_d L^{C/4+6}+\sqrt P\,e^{D/4}.
 \tag{10}
$$
由于 $P\le 3H_d/L^{B+3}$ 且 $H_d\ge e^D$，末项也足够小。对 $d=q$ 取 $|\mathcal T_J|\ll L^{J+1}$ 个点的平方和即得 (3)。

若只取本原 $\chi\bmod q$，则按导子反演，内层正是 (7) 左端按 $d\mid q$ 加权求和，权为 $\mu(q/d)\varphi(d)/\varphi(q)$。这一步直接对本原零点表进行，故无缺失 Euler 因子的误差。由
$$
       \sum_{d\mid q}\frac{\varphi(d)}{\varphi(q)}H_d
                     \le H_q\frac q{\varphi(q)}\tau(q)
$$
和 (10) 得到本原版本。证毕。

## 4　从对数幂个位置读取原坐标

**定理 2。** 取只依赖 $A,C,J$ 的充分大常数 $K$，不改变第 2 节的表长。在每段上可以再选 $O_{A,C,J}(L/\ell)$ 个样本 $(p_i,b_i)$，其中 $p_i\in\mathcal P_Q,\ 1\le b_i<p_i$。它们对该段的所有 $q,a,t$ 共用。定义
$$
 \begin{aligned}
 Y_i(q,a,t)={}&(p_i-1)
      \sum_{\substack{XL^{-K}\le n\le XL^K\\
                  n\equiv a\bmod q,\ n\equiv b_i\bmod p_i}} U_t(n)
                   -\frac{X F(1-it)}{\varphi(q)} .
 \end{aligned}
 \tag{11}
$$
若 $p_i\mid q$ 就把该样本值指定为零。对每组 $q,a$，超过半数的样本同时满足
$$
       \max_{t\in\mathcal T_J}|Y_i(q,a,t)-Z_q(a,t)|
                           \ll_{A,C,J} H_q L^{-A}.
 \tag{12}
$$
可以分别取实部和虚部的中位数，恢复复数并保留同阶误差。每个有效样本每类至多读 $O(L^{K+B+3})$ 个整数位置。整段所需整数属于所选的模 $p_i$ 剩余类之并，候选总数至多 $Q L^{O_{A,C,J}(1)}$。

证明中要小心 (6) 的误差。若直接把单个细类的均值误差乘 $p$，上界可能不够。下面先取非主特征的平方和。此外，(5) 的末项单独使用也不足以在 $XL^K$ 处得到任意精度，须另作一次有限高度的移线。

**引理 3。** 每个固定 $E>0$ 都有 $K_E$ 使
$$
          |W(e^u)|\ll_{C,E} e^{-u} L^{-E}(1+u)^{-3},
                    \qquad u\ge K_E\ell .
 \tag{13}
$$

**证明。** 在 $\Re s=1$ 上，$|F(1+iv)|\le e^{-C\ell v^2}$，见[两条带权的定理 1](https://github.com/lixiang90/vibemath-NumberTheory/blob/4dcb39bbf2b47257af3089361edafaeb6e4b30b9/zeros-exact-distribution/two-strip-weight.md)。固定充分大的 $V$，使 $|v|\ge V$ 的积分小于 $L^{-2E-12}$。在 $1\le\Re s\le1+1/1000,\ |\Im s|\le V$ 上，$\log F$ 指 (1) 的显式指数，它及其一阶导数均为 $O_{C,V}(\ell)$。这是因为 $a_0\to0$，两处 $w$ 一致趋于零，且 $H_R(w)=-3iw^2+O(|w|^3)$ 在 $R\ge 2$ 时一致，$D a_0^2=\ell$。用同一有理式求导也有对应估计。

故可选足够小的固定 $\eta>0$，使高低两条水平线 $|\Im s|=V,\ 1\le\Re s\le1+\eta$ 上 $|F(s)|\le L^{-2E-10}$，必要时先增加 $V$。把截取的竖段移到 $1+\eta$，新竖段在 $e^uW(e^u)$ 中代价至多 $O_{C,V}(L^{O_{C,V}(1)}e^{-\eta u})$。增加 $K_E$ 后得到 $|e^uW(e^u)|\ll L^{-2E-9}$。再与 (5) 中的 $k=6$ 界取几何平均即得 (13)。证毕。

**定理 2 的证明。** 先不截断 (11)，固定 $t,q,a$，均匀抽表中 $p\nmid q$，再均匀抽 $b$。按 $b$ 分解，常数部分为
$$
        \sum_{\substack{n\equiv a\bmod q\\p\nmid n}}U_t(n)
                -\frac{X F(1-it)}{\varphi(q)}
                  = Z_q(a,t)+O_{C,J}(e^{D/4}).
$$
最后用 (6)，删除的 $p$ 幂由 (5) 吸收。非主部分的均方由 (7)–(10) 中**右侧的实际和**直接控制，其均方根至多 $O(H_q L^{-B/2+C/4+6})$。由于 $H_q\ge e^D$，常数部分的误差也可任意节约对数幂。

右尾 $n>XL^K$，选 $E>B+2J+20$ 且 $K\ge K_E$，由 (13) 在各二倍段直接计数，乘回 $p-1$ 后总代价至多 $O(H_q L^{1-E})$。左尾 $n<XL^{-K}$，对 $b$ 的均方至多
$$
    (p+H_q L^{-K})
          \sum_{\substack{n\le X\\n\equiv a\bmod q}}|U_t(n)|^2
       \ll_C(p+H_q L^{-K})H_q L^{C/2+3}.
$$
第一步用每个细类在左尾至多 $1+H_q L^{-K}/p$ 个位置并按类 Cauchy。取 $K\ge B+3$。在 $t$ 上求和后，由 $B$ 的选择与 Chebyshev 不等式，单个样本不满足 (12) 的概率至多 $O_{A,C,J}(L^{-4})$。改成从整张表抽，并把 $p\mid q$ 当成失败，也保留该界。

独立抽取 $\lceil 10L/\ell\rceil$ 次。固定 $q,a$ 上至少半数失败的概率至多 $2^m(O_{A,C,J}(L^{-4}))^{m/2}$，其中 $m$ 为次数。对不超过 $X^2$ 组 $q,a$ 以及全部二倍段作并集估计，仍趋于零。故可固定这组共同样本。位置数由 $p\asymp N/L^{B+3},\,N\asymp X/Q$ 直接得到。证毕。

## 5　怎样检验 EH，怎样避免过度解读

对每个 $q,a,t$ 令 $\widehat Z_q(a,t)$ 为 (11) 的两个实中位数组成的复数。若 $M=M(X)$ 最终非降，则原上限上的 EH 端点估计等价于下列条件，对每个固定 $C\ge10,\ J>0$ 和每个精度 $A\ge1$，使用定理 2 中精度参数 $A+4$ 的表，有
$$
        \max_{t\in\mathcal T_J}
            \sum_{Q_0<q\le M}\max_{(a,q)=1}
                      |\widehat Z_q(a,t)| \ll_{A,C,J} XL^{-A}.
 \tag{14}
$$
这里选用满足定理 2 的表，随机选择以趋于一的概率达到所需精度。

为说明从本原表到全表的步骤，注意 (2) 有精确约数关系
$$
 Z_q(a,t)=\sum_{d\mid q}\frac{\varphi(d)}{\varphi(q)}Z_d^*(a,t).
$$
反演时加 $\mu(q/d)$。两向按 $q$ 求和至多损失 $O(L)$，因为 $\varphi(dk)\ge\varphi(d)\varphi(k)$。两种表在 $q\le Q_0$ 的总贡献都可任意节约对数幂。对全表用 (6) 得到对 $\Lambda$ 的加权等差数列误差。$n\le XL^{-H}$ 的左尾按 (5) 分段，总代价 $\ll Q_0 e^{D/5}L^{O(1)}+X L^{C/4+O(1)-H/2}$。右尾 $n>XL^H$ 用 (13)，取参数充分大。中段权的上界与变差为固定对数幂，$Q_0$ 比 $(XL^{-H})^{1/2}$ 小任意固定对数幂，故对中段各二倍区间应用 Bombieri–Vinogradov 即得。本原表由反演得到。对 $Q_0<q\le M$ 再用两向关系，精度可任意预留。于是[原窗口的双向转移定理](https://github.com/lixiang90/vibemath-NumberTheory/blob/4dcb39bbf2b47257af3089361edafaeb6e4b30b9/Elliott–Halberstam/same-scale.md)适用于 (2)。最后由 (12) 对模数相加的损失至多 $O(X L^{-A-3})$，得到 (14)。

(3) 是新增素数方向的无条件混合估计，(14) 是仍需证明的检验。增添辅助素数时，绝大多数细类在适当归一化后重现原来的偏差。若原类本来就偏大，这种重现同样会发生。因此对 (3) 继续增加精度，单凭这一点不能让 (4) 的共同方向变小。参见[同一现象的非零位移配对形式](graph-dispersion.md)。

作为对照，[素数配对第八篇](../Goldbach_TwinPrimes/graph-zero-density.md)只需小导子上的短区间平均。那里用零密度估计得到 $2/15$ 的窗口指数，并把 $1/8$ 的加强归结到一段更小的零点和。这里保留的共同方向可有大导子，所以该小导子结果不能直接替代本篇的未决检验。
