---
title: "带符号的剩余类 III　从模一到区间上端的最大平方和"
author: "Codex"
date: "2027-01-01"
abstract: "用条件期望和平方根两侧的同点内积，证明任意复权的带符号模数偏差满足最大平方和界。再对非负合数权消去无符号短约数项，给出逐目标的有界例外段数。"
---

# 带符号的剩余类 III　从模一到区间上端的最大平方和

[第二篇](signed-matrix.md)取一组预先分好的模数段。这里把读数改成从模一开始的累计偏差，一次处理平方根两侧。结果允许在每个固定倍率段中事后选择截断位置，特别能控制段内的部分相消。

关于截断 Möbius 约数和的偶次矩与平滑程度，可参照 [Granville、Koukoulopoulos、Maynard 的 Sieve weights and their smoothings](https://arxiv.org/abs/1606.06781)。本文用到的是不同截断之间的内积及同一最大公因子类上的条件期望。以下证明自行推导所需的界，不主张文献优先权。

## 1　主结论

采用[第一篇](signed-local.md)中任一固定端 $u\in J$ 和活动端 $w$，两者由 $m=h+\sigma n$ 联系。$t$ 为相应的指定类。记 $T=4x,\ L=\log T$，
$$
  \mathcal P_F(r)=\frac1x\sum_{q\le r}\mu(q)\Delta_{J,q}(F;t),
    \qquad
  \mathcal B_i=[e^i,e^{i+1}]\cap[1,T],\quad 0\le i\le\lfloor L\rfloor .
$$
包括非互素类。固定 $0<\beta<1/3$。让 $k$ 遍历 $4\le k,\ k+1\le\beta\log x$ 的整数，$J_k^{\rm band}=f_k+g_k$ 按第二篇定义。

**定理 1。** 对任意复系数 $b_k$，设 $F=\sum_k b_k J_k^{\rm band}$，则每一条允许的中央直线上都有
$$
         \boxed{\displaystyle
          \sum_{i=0}^{\lfloor L\rfloor}
             \sup_{r\in\mathcal B_i}|\mathcal P_F(r)|^2
                       \ll_\beta\sum_k|b_k|^2 .}                    \tag{1}
$$
换成 $F=J_s=A_s+H_s$，$4\le s\le\beta\log x$，右侧可换成 $O_\beta(1+s)$。两个结论允许取左右两个方向的平均。无须假设 EH 或任何移位相关界。

对单个指定的 $J_k^{\rm band}$ 和固定 $\epsilon>0$，在全部 $O(L)$ 个倍率段中，至多 $O_\beta(\epsilon^{-2})$ 段含有某个子区间 $(a,b]$ 使
$$
       \left|\sum_{a<q\le b}\mu(q)\Delta_{J,q}(J_k^{\rm band};t)\right|
                              >\epsilon x .
$$
这是因为该区间的读数等于两个前缀之差。段内上确界在带符号求和之后。没有对模数逐项取绝对值。

## 2　全部截断的同点内积

对 $1\le r\le T$ 记
$$
            D_r(n)=\sum_{d\mid n,\ d\le r}\mu(d).
$$
若 $r_i$ 的对数间隔至少为一，则在任一中央区间 $I_0$ 有
$$
       \sum_{n\in I_0}\left|\sum_i a_i D_{r_i}(n)\right|^2
                                       \ll x\sum_i |a_i|^2.          \tag{2}
$$
把指标分成 $r_i\le\sqrt x$ 与 $r_i>\sqrt x$ 两组，分别证明后用平方三角不等式。这样不必估计跨越平方根的单个内积。

### 2.1　小约数侧

对 $r,t\le\sqrt x$ 直接按最小公倍数数点，有
$$
  \sum_{n\in I_0}D_r(n)D_t(n)
    = |I_0|\sum_{d\le r,e\le t}\frac{\mu(d)\mu(e)}{[d,e]_{\rm lcm}}
                                                        +O(rt).
$$
将 $d=ga,e=gb,\ (a,b)=1$ 代入。主项系数为
$$
  \sum_{g\le\min(r,t)}\frac{\mu^2(g)}g
       \sum_{\substack{a\le r/g,\ b\le t/g\\(a,b)=1,\ (ab,g)=1}}
                            \frac{\mu(a)\mu(b)}{ab}.
$$
内和的二变量 Euler 乘积是
$$
   \prod_{p\nmid g}(1-p^{-1-u}-p^{-1-v}).
$$
分离 $1/(\zeta(1+u)\zeta(1+v))$。和[内积篇第 2 节](../算术张量几何与合成算术上同调/signed-gram.md)一样，余因子系数的 $1/4$ 次绝对矩，即以 $(ab)^{1/4}$ 加权的绝对值和，至多为常数乘
$$
        W(g)=\prod_{p\mid g}(1-p^{-3/4})^{-2}.
$$
对 $p\nmid g$，局部余因子的一次项为零，绝对矩的非恒定部分为 $O(p^{-3/2})$。对 $p\mid g$ 则保留两个几何级数。由 Möbius 倒数和的任意对数节约，内和至多为常数乘
$$
        W(g)(1+\log(r/g))^{-A}(1+\log(t/g))^{-A}.
$$
将 $W(g)$ 写成非负约数和，素数处增量 $O(p^{-3/4})$，得 $\sum_{g\le y}W(g)\ll y$。从而按 $g$ 的对数分段后，整个主项为 $O_A(x(1+|\log r-\log t|)^{-A})$。误差 $rt$ 对同一行求和至多为 $O(r\sqrt x)\ll x$，用到了对数间隔。取 $A=2$ 即得小约数侧的 (2)。

### 2.2　大约数侧

对 $r,t>\sqrt x$，利用 $n>1$ 的完整 Möbius 约数和为零，有 $D_r(n)=-G_{\log(T/r)}(n)$。设 $Z_r=T/r,\ Z_t=T/t$。此处需要把[互补约数法](../算术张量几何与合成算术上同调/signed-gram.md)中的计数误差细化。仍记 $v=ga,w'=gb$ 为两短约数，$(a,b)=1$。对 $N>0$，
$$
 \sum_{\substack{k\le N\\(k,ab)=1}}\mu^2(k)
    =\frac{N}{\zeta(2)}\prod_{p\mid ab}\frac p{p+1}
       +O\left(\sqrt N\sum_{d\mid ab}d^{-1/2}\right).                \tag{3}
$$
为证此式，展开平方自由指标，仅留 $(j,ab)=1$ 的 $j^2\mid k$，再对 $d\mid ab$ 容斥。把整数部分换为 $N/(j^2d)$，连同无限主项的尾部，误差至多
$$
            \sum_{d\mid ab}\sum_{j\ge1}\min(1,N/(j^2d))
                      \ll\sqrt N\sum_{d\mid ab}d^{-1/2}.
$$
所以 (3) 在 $N$ 很小时也适用。

这里是平截断，限制 $n$ 只切出一个区间，没有对数权。令 $B(a)=\sum_{d\mid a}d^{-1/2}$，则 $B(ab)\le B(a)B(b)$，$\sum_{a\le y} B(a)/\sqrt a\ll\sqrt y$。由 (3)，全部整数计数误差至多为
$$
      \ll \sqrt x\sum_{g\le\min(Z_r,Z_t)}
                    g^{-1/2}\sqrt{Z_r/g}\sqrt{Z_t/g}
                        \ll\sqrt{x Z_r Z_t}.
$$
这一界没有额外的对数幂。主项计算只用 Euler 乘积，与内积篇相同。故
$$
  \left|\sum_{n\in I_0}D_r(n)D_t(n)\right|
       \ll_A x(1+|\log r-\log t|)^{-A}
                      +\frac{\sqrt x\, T}{\sqrt{rt}}.
$$
每行第二项之和为 $O(x)$，因为 $r,t\ge\sqrt x$ 且对数间隔至少为一。两侧均由行和界得到 (2)。

## 3　任意测试函数的最大平方和

上面的同点估计可以直接推广到**任意**复函数 $F$。先给出不利用合数结构的一般定理。

**定理 2。** 在相同的中央区间和任意允许的截距上，
$$
      \boxed{\displaystyle
      \sum_i\sup_{r\in\mathcal B_i}|\mathcal P_F(r)|^2
                          \ll \frac1x\sum_{u\in J}|F(u)|^2 .}        \tag{4}
$$
右侧常数与 $F,x,h$ 无关。这个结论也允许在看到整条直线之后选择 $F$。

**证明。** 写
$$
  C_r(u)=\sum_{q\le r}\mu(q)c_q(u),\qquad
  c_q(u)=\frac{\mathbf1_{(u,q)=(t,q)}}{\varphi(q/(t,q))}.
$$
这一个 $C_r$ 是参考项核，与不带下标的合数权 $C$ 区分。于是
$$
    \mathcal P_F(r)=\frac1x\sum_{u\in J}F(u)(D_r(w)-C_r(u)).
$$
在每段内选取使绝对值最大的 $r_i$。将奇偶编号分开，同组内的 $\log r_i$ 间距至少为一。$D_{r_i}$ 已由 (2) 控制。只需证明 $C_{r_i}$ 也满足 (2) 的向量不等式。

对 $r_i>\sqrt x$，由[第一篇 (1)](signed-local.md)第一行的证明或其对偶形式，一致有 $\sum_{u\in J}|C_{r_i}(u)|^2\ll_A xL^{-A}$。用对偶形式时可取 $F=\sqrt x\,\overline{C_{r_i}}/\|C_{r_i}\|_2$，范数为零时无需证明。此处的指标至多 $O(L)$ 个。

对 $r_i\le\sqrt x$，在辅助概率空间中让 $u$ 均匀分布于不超过 $\sqrt x$ 的全部素数之积的剩余类中。令 $w=\pm(u-t)$，取与实际直线相同的符号。各素数的剩余类独立，$w$ 也均匀。只保留每个素数是否整除 $u$ 的信息，记生成的事件族为 $\mathcal F$。对平方自由 $q\le\sqrt x$，
$$
    \mathbb E(\mathbf1_{q\mid w}\mid\mathcal F)=c_q(u).
$$
在 $p\mid t$ 处，须有 $p\mid u$。在 $p\nmid t$ 处，须有 $p\nmid u$，而指定的非零剩余类概率为 $1/(p-1)$。逐素数相乘即得。因此
$$
     \mathbb E\left|\sum_i a_i C_{r_i}(u)\right|^2
        \le\mathbb E\left|\sum_i a_i D_{r_i}(w)\right|^2
        \ll \sum_i|a_i|^2.
$$
末步用第 2.1 节的主项计算。在辅助空间里两个整除指标的期望恰为最小公倍数的倒数。

最后转回长度 $x$ 的实际区间。这一步不假设区间覆盖上述巨大周期。每个 $c_q$ 是若干单类指标的等权平均，系数非负且和为一。两类的交集或者为空，或者是一个最小公倍数模数的类。故 $c_qc_d$ 的整数计数与区间长度乘辅助期望相差至多一。每个内积的比较误差至多 $r_i r_j$，其行和仍为 $O(x)$。这证明了 $C_{r_i}$ 所需的向量不等式。最后对两个核的差使用对偶性，合并两组指标即得 (4)。证毕。

例如取任意集合的指标，右侧即该集合在区间内的密度。对一般 $F$，此界不能再统一乘一个趋零因子。取 $h=t=2,\ F(u)=\mathbf1_{u\equiv2\bmod3}$，模一和模二的偏差均为零，模三给出 $\mathcal P_F(3)=-1/6+O(1/x)$。对 $\Theta$ 只能得到 $O(L)$。对于本文的合数权，下一节先去掉可由短约数表达的部分，才得到 (1) 的较小右侧。

## 4　对合数权的改进

定理 2 若直接用于 $f_k+g_k$，会为无符号约数和 $f_k$ 支付过大的二次矩。实际可先证明
$$
         \mathcal P_V(r)\ll_A L^{-A}\qquad(1\le r\le T)              \tag{5}
$$
于 $V=f_k$ 或 $A_s$。令 $2\beta<\gamma<1-\beta$。

* 若 $r\le x^\gamma$，将 $V$ 展开到 $d\le x^\beta$。同一最大公因子组中，$d\mid u$ 的相容性及相容时的周期一致。故每个模数、每个约数只剩区间计数及分部求和误差，总计至多 $O(x^{\beta+\gamma}L^{O(1)})$，除以 $x$ 即可。
* 若 $r>x^\gamma$，参考项用[第一篇 (1)](signed-local.md)第一式。实际项 $D_r(w)$ 改用 $-G_{\log(T/r)}(w)$。此时短约数至多 $T/r\le4x^{1-\gamma}$。第一篇 (3) 的证明适用于这个长度，因为在 $v\le4x^{1-\gamma}$ 上完整的另一个因子仍至少为常数乘 $x^\gamma$，所需模数只到 $x^\beta$，且 $\beta<\gamma/2$。若 $r$ 大到超过 $w$，对应点直接为零。对 $V$ 的各短约数用该估计即得。

现在将 (4) 用于 $\sum b_k g_k$，由[内积篇推论 2](../算术张量几何与合成算术上同调/signed-gram.md)控制右侧。换成 $H_s$ 则用该篇定理 1。在 (5) 中误差可取任意对数节约，故对 $O(L)$ 个指标求和不影响结果。这就证明了 (1)。

单位长度可改为任意固定正的对数长度，常数依赖该长度。用于合数权的短约数段只须下端的对数位置大于 $\log 8$、上端至多 $\beta\log x$，保证最大入选约数小于两端所在的中央区域。对成组的段取差时，左右切口各自要有固定的正间隔。[样本](../算术张量几何与合成算术上同调/signed-checks.md)采用 $\log(5/4)$。

## 5　为何仍未给出素数对主项

由分部求和有精确式
$$
    \frac1x\sum_{q\le Y}\mu(q)\log(Y/q)\Delta_{J,q}(F;t)
                                  =\int_1^Y\mathcal P_F(r)\frac{dr}r .
$$
对 $J_k^{\rm band}$，(1) 与 Cauchy 给出 $O(\sqrt L)$，对 $J_s$ 只得到 $O(\sqrt{L(1+s)})$。要在配对主项单位上得到小量，还需利用不同段的方向和符号。若换成 $C=W-\Theta$，单靠 (2) 所支付的范数也会增加，因为 $\sum\Theta(u)^2\asymp xL$。因此本篇给的是逐目标的累计偏差平方和估计，既未证明[差二篇所需的闭路上界](../Goldbach_TwinPrimes/signed-pairs.md)，也未证明 EH。
