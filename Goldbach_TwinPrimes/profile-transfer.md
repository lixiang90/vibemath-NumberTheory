---
title: "加法约束下的约数反射 XI　固定余因子后的抵消与负项的总贡献"
author: "Codex"
date: "2026-12-28"
abstract: "拆出最大素因子，允许每个余因子独立选择素数区间。在指定的和或差上，证明中央截断误差的绝对值之和有对数节约。由此能对反射权按符号截取，移出素因子个数受限的全部负行，得到一端至少五个、另一端至少三个素因子的单侧判据。"
---

# 加法约束下的约数反射 XI　固定余因子后的抵消与负项的总贡献

[第八篇](central-strip.md)把素数对计数写成合数对的带符号和。[第十篇](reflection-tests.md)中，差为 $2$ 的 $33495,33497$ 给出一个负项。能否把包含这类负项的一整组配对合起来估计？先把一端写成 $fr$，其中 $r$ 是最大素因子。下面可以先对每个 $f$ 各自取最不利的 $r$ 区间，再对 $f$ 加总误差。这使我们能够在一端**按反射权本身的符号选择整数**。

## 1　记号与结论

取 $m=h+\sigma n$，$\sigma=\pm1$，$0<|h|\le 2CX$，$n\in I$，$cX\le n,m\le CX$，$0<c<C$ 固定。沿用
$$
 \Phi(A,B)=\sum_{\substack{n\in I\\(n,m)=1}}A(n)B(m),\qquad
 \lambda(n)=\mathbf1_{n\ {\rm prime}}\log n,\qquad
 T=\sum_{n\in I}\lambda(n)\lambda(m).
$$
$T$ 与 $\Phi(\lambda,\lambda)$ 至多相差 $O(\log^2 X)$，因为例外只能是两个相同的素数。记 $L=\log X$，$Z=\sqrt X L^{-B}$，$K=\max(2,\lfloor(\log L)/10\rfloor)$，$B$ 为充分大的固定数。定义
$$
 \begin{aligned}
 F_y(n)&=\mu^2(n)\log n\sum_{\substack{d\mid n\\d\le y}}\mu(d),\quad H(n)=F_Z(n),\\
 H_*(n)&=\begin{cases} F_{\sqrt n}(n)&\omega(n)\le K,\\ H(n)&\omega(n)>K,\end{cases}
 \qquad D=H_*-H,\qquad E=H_*-\lambda .
 \end{aligned}
$$
其中 $\omega$ 数不同素因子，$\mu$ 是 Möbius 函数。第八篇给出 $T=\Phi(E,E)+O(XL^{-1/6})$，且 $E$ 只支撑在至少有三个不同素因子的平方自由合数上。

令 $U=X^{1/(2K)}$。对平方自由 $f\ge U$ 且 $\omega(f)<K$，取素数
$$
 \mathcal P_f=\{r>P^+(f): r\ {\rm prime},\ fr\in I,\ (fr,h)=1\}.
$$
$P^+$ 表示最大素因子。允许的 $r$ 自动满足 $r\ge(cX)^{1/K}\ge U$。只对 $\mathcal P_f$ 非空的 $f$ 求和。

**定理 1。** 令 $\mathcal J_f$ 在至多 $2^{K+2}$ 个互不相交的实区间的并中变化。对上述每条直线一致有
$$
 \sum_f \ \sup_{\mathcal J_f}
 \left|\sum_{r\in \mathcal P_f\cap\mathcal J_f}
             \log(fr)H_*(h+\sigma fr)\right|
                \ll XL^{-1/6}.
 \tag{1}
$$
更一般地，对每个 $f$ 在至多 $2^{K+2}$ 个不交区间上各给一个实常数，绝对值至多 $2^K$，其余取零，所得函数记为 $b_f$。把
$$
             A(fr)=\log(fr)b_f(r),\qquad r\in\mathcal P_f
$$
在其余整数上补零。则一致有
$$
 \boxed{\displaystyle
       \Phi(A,E)=-\Phi(A,\lambda)+O(XL^{-1/6}).}
 \tag{2}
$$
这包含 (1)，只需给每个 $f$ 选择使内和绝对值最大的区间并，并按其符号乘以 $1$ 或 $-1$。只有有限多个素数，最大值可以取得。交换两端也成立，反向直线的截距为 $-\sigma h$。这里没有逐个 $f$ 的相对误差估计。

**定理 2。** 设
$$
 B_-(n)=\mathbf1_{\omega(n)\le K}\max(-E(n),0),\qquad R=E+B_- .
$$
则
$$
 \boxed{\displaystyle
 T=\Phi(R,E)+\Phi(B_-,\lambda)+O(XL^{-1/6})
       \ \ge\ \Phi(R,E)-O(XL^{-1/6}).}
 \tag{3}
$$
当 $K\ge4$ 时，$\Phi(R,E)$ 只用到第一端至少五个、第二端至少三个不同素因子的互素平方自由合数对。第一端的负权只能出现在 $\omega(n)>K$ 时。可以改从第二端移出相应各项。

再记 $S=|I|\mathfrak S(h)$，其中 $\mathfrak S$ 见[第七篇第 1 节](positive-pairs.md)。当 $h$ 偶，$|I|\asymp X$，有 $S\gg X$。对任意固定 $\epsilon>0$，若 $\Phi(R,E)\ge\epsilon S$，即得 $T\gg S$。这是充分条件。移出的项有可能很大，故原猜想即使成立，也未必能给出这个条件。第 4 节给出可以选择移出多少项的版本。[第十二篇定理 4](prime-switch.md)进一步证明，移走全部受控负行时，几乎所有允许截距上的剩余和都为负。

## 2　为什么可以逐个余因子选区间

下面给出 (2) 的证明。把 $r_0=-\sigma h$，$J\subset I$，用[第八篇引理 2](central-strip.md)的差值
$$
 \Delta_v(A;J)=\sum_{\substack{n\in J\\n\equiv r_0\bmod v}}A(n)
       -\frac{1}{\varphi(v)}
           \sum_{\substack{n\in J\\(n,v)=1}}A(n).
$$
对任意固定 $W,k>0$，存在只依赖精度和固定参数的 $B_0$，使
$$
 \sum_{\substack{v\le \sqrt X L^{-B_0}\\(v,h)=1}}
       \tau(v)^k\sup_{J\subset I}|\Delta_v(A;J)|
                      \ll XL^{-W}.
 \tag{4}
$$
$\tau$ 数正约数。关键在于可使常数与各个 $b_f$ 的选取无关。先固定整族函数，再对模数求和。这里没有让每个模数各选一族函数。

**证明 (4)。** 大约数权的尾部按第八篇第 2 节处理。具体说，$|A(n)|\le O(L2^K)$，$\tau(v)>L^M$ 时多取一次约数权并付 $L^{-M}$。实际项中 $v\mid n-r_0$，$|n-r_0|\asymp X$，故对 $n$ 求和只损失固定对数幂。平均项用 $\sum_{v\ll X}\tau(v)^{k+1}/\varphi(v)\ll L^{O_k(1)}$。取 $M$ 足够大。其余部分去掉权并提高精度。

按正交性只剩非主特征。写 $v=ds$，其中 $d>1$ 是导子，特征由模 $d$ 的本原特征 $\chi$ 诱导，另加 $(fr,s)=1$。把 $f,r$ 放进 $f\asymp M_1,\ r\asymp M_2$ 的二进盒，$M_1M_2\asymp X$，$\min(M_1,M_2)\gg U$，盒数 $O(L^2)$。将 $\log(fr)$ 拆为两项。

对 $d\le L^V$，固定 $f$ 后，每一段只需估计素数上的 $\chi(r)$ 和或 $\chi(r)\log r$ 和。由 [Siegel–Walfisz 定理](https://kskedlaya.org/ant/chapter-19.html)，对任意固定 $W_1$ 都是 $O_{V,W_1}(M_2 L^{-W_1})$。这是因为 $\log M_2\gg L/(1+\log L)$，故 $d$ 仍在可用范围内。去掉 $r\mid hs$ 至多另付 $O(L^2)$。区间数、系数、对 $s$ 的倒欧拉函数和、对小导子和特征的求和都只付固定对数幂，故小导子部分合格。

对 $d\asymp Q>L^V/2$，按区间序号分开，缺项补零。把 $r>P^+(f)$ 吸收到区间。固定序号后，端点可以是 $f$ 的任意函数。在盒内把每个端点改成半整数，空区间令系数为零。用截断 Perron 积分分离 $r<t(f)$ 时，$t(f)^z$ 放在 $f$ 侧，$r^{-z}$ 放在素数侧。同样分离 $fr\in J$，以使区间上确界只影响模长有界的标量。取实部 $1/L$、高度 $X^{10}$，端点与比较整数的相对间距 $\gg X^{-2}$。每个积分的绝对质量 $O(L)$，逐项误差 $O(X^{-7})$ 足够。所有 $(\,\cdot\,,hs)=1$ 限制各自留在两列内。

固定 $s$ 和积分变量后，Cauchy 不等式与两次[乘法大筛](https://kskedlaya.org/ant/chapter-18.html)给出
$$
 \begin{aligned}
 &\ll \frac{L^{O(1)}\sqrt X}{Q\varphi(s)}
                 \sqrt{(M_1+Q^2)(M_2+Q^2)}\\
 &\ll \frac{L^{O(1)}}{\varphi(s)}
             (X/Q+X/\sqrt U+\sqrt X Q).
 \end{aligned}
$$
中项比任意 $XL^{-W_1}$ 小。第一项用 $Q>L^V/2$，末项用 $Q\ll\sqrt X L^{-B_0}$。将区间数、盒数与 $\sum_{s\ll X}1/\varphi(s)$ 吸收后，取 $V,B_0$ 充分大即得 (4)。证明中未用 $Z$ 的大小。

## 3　从分布到抵消

先证 $\Phi(A,H)\ll_W XL^{-W}$。这里只需固定一个足够大的 $W$，相应选择 $B$。按[第八篇式 (5)、(6)](central-strip.md)展开 $H(m)$ 的平方自由条件与尖截断，得到 $a^2\mid m,\ j\mid m,\ j\le Z$，权为 $\mu(a)\mu(j)\log m$。取 $a\le L^{B_1}$，实际和的尾部由大平方因子计数 $O(XL^{-B_1})$ 和约数矩控制。因 $(n,h)=1$，只取 $(aj,h)=1$。用 (4) 处理模数 $[a^2,j]\le ZL^{2B_1}$，外权 $\log m$ 作分部求和。每个模数的重复数至多 $L^{B_1}\tau([a^2,j])$。先定 $B_1$，再取分布精度与 $B_0$，最后取 $B>B_0+2B_1+1$。

平均项保留每个 $n$，补回 $a$ 的尾部，绝对代价在内和中至多常数倍
$$
          L\sum_{a>L^{B_1}}\frac{\tau(a)}{\varphi(a^2)} .
$$
对 $j$ 引入变量 $z$，系数级数为
$$
 \prod_{p\nmid hn}\left(1-\frac1{p(p-1)}-\frac{p^{-z}}p\right)
                      =H_{|hn|}^*(z)/\zeta(1+z).
$$
用第八篇对 $|hn|\ll X^2$ 一致的绝对收敛估计和 $\sum_{d\le y}\mu(d)/d\ll_w(1+\log y)^{-w}$，得到任意所需的对数节约。这一步不要求 $A$ 有平均值公式。

再看 $\Phi(A,D)$。[第八篇第 4 节](central-strip.md)的计数只用到另一端的绝对界
$$
          |A(n)|\ll L2^K\mu^2(n)\mathbf1_{\omega(n)\le K}.
$$
把 $D$ 所在的一端写成 $de$，$Z<d<e$。该处对三元组的上界为 $XL^{-3+(1+\log15)/5+o(1)}$。乘回 $L^2 2^K$，所得指数 $-1+(1+\log15)/5+(\log 2)/10<-1/6$。这正是限制系数大小的原因。合并 $\Phi(A,H)$ 和 $\Phi(A,D)$ 即证 (2)。

## 4　取负部与双端修正

设 $n=fr$ 平方自由，$r>P^+(f)$，$2\le\omega(n)\le K$。按约数是否含 $r$ 分开，
$$
 \frac{E(fr)}{\log(fr)}
   =\sum_{d\mid f}\mu(d)
          \left(\mathbf1_{r>d^2/f}-\mathbf1_{r<f/d^2}\right).
 \tag{5}
$$
在所用的素数上没有等号，因为 $fr$ 非平方。若 $r>f$，和为零。故非零时 $f>\sqrt{fr}\ge U$。对固定 $f$，右边在至多 $2\tau(f)$ 个断点外分段常值，取正部或负部不增加断点，绝对值至多 $2^K$。所以 $B_-$ 满足定理 1 对权的要求，互素条件由 $\Phi$ 自带。代入 (2) 得
$$
       \Phi(-B_-,E)=\Phi(B_-,\lambda)+O(XL^{-1/6}).
$$
加回 $\Phi(R,E)$ 并用第八篇定理 1 得 (3)。当 $\omega(n)\le K$ 为偶数，中央反射给 $E(n)=0$。三个素因子时 $E(n)$ 只可能是 $0$ 或 $-2\log n$。这些行在 $R$ 中全消失，证明了支撑断言。

可以从更小的集合开始。令 $C_a(n)$ 为 $\log n$ 乘以下面条件的指示
$$
       n=pqr,\qquad n^a<p<q<r<\sqrt n,\qquad p,q,r\ {\rm prime},
       \qquad 0\le a<1/3 .
$$
按 $f=pq$ 固定，限制 $r$ 的条件仍是一个区间。取 $K\ge3$。去掉这组行后有
$$
 \begin{aligned}
  T &=\Phi(E+2C_a,E)+2\Phi(C_a,\lambda)+O(XL^{-1/6}),\\
  T &=\Phi(E+2C_a,E+2C_b)+2\Phi(C_a,\lambda)
       +2\Phi(\lambda,C_b)-4\Phi(C_a,C_b)+O(XL^{-1/6}).
 \end{aligned}
 \tag{6}
$$
第一式说明这组三因子行的总贡献至多向负方向偏离零 $O(XL^{-1/6})$。第二式中的最后一个配对必须扣除。若只因两组三因子行各有单侧下界，就把两端同时删掉并宣称仍是下界，会重复计算交集。

还有一种用法。对两端各自满足定理 1 要求的 $A_1,A_2$，双线性给出
$$
 \boxed{\displaystyle
 \Phi(E-A_1,E-A_2)=\Phi(\lambda+A_1,\lambda+A_2)+O(XL^{-1/6}).}
 \tag{7}
$$
[第十二篇](prime-switch.md)取 $A_1=0$，$A_2$ 为指定半素数的对数权，给出左边在每个目标上的正下界。这时左边全是合数配对。要取 $A_2=0$，还需要控制一个有明确因子范围的配对和。与 (3) 一样，这个步骤没有在这里完成。
