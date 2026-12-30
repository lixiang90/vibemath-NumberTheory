---
title: "加法图上的算术交数 XIV　短素数表给出的逐点权与统一正下界"
author: "Codex"
date: "2026-12-30"
abstract: "把短素数倍偏移的配对公式加强为终点一列上的均方估计。构造只用辅助素数和有限 Ramanujan 和的逐点权，证明它处处有统一正下界。对任意选取的起点列可先除去此权再恢复该列总质量。另证固定小素数上的删边使两端度数趋于相同。"
---

# 加法图上的算术交数 XIV　短素数表给出的逐点权与统一正下界

设 $v=\sigma u+h+\tau qP$，其中 $\sigma,\tau=\pm1$。以往先对 $u$ 及素数 $P$ 一并求和。现在先固定 $w=\sigma u+h$，只对 $P$ 求和。这样把终点列的估计与起点列的选择分开。**只有终点列需要预先通过检查。**

下文有两个用途。[素数配对 IX](../Goldbach_TwinPrimes/graph-prime-trees.md)要把几乎所有素数组成不重叠的树。[EH VII](../Elliott–Halberstam/graph-anchors.md)则允许起点落在最坏剩余类，且需要任意预定的对数精度。后一个用途须保留实际辅助素数表。

## 1　只在终点列上删例外

令 $X$ 为大整数，$L=\log X$，取 $0<\epsilon<1/4$，采用[配对 VIII 定理 1](../Goldbach_TwinPrimes/graph-zero-density.md)的范围
$$
 \begin{gathered}
    1\le Q\le X^{1-\epsilon},\quad Q\le q<2Q,\quad 2\mid q,\quad
     L^K\le H,\qquad X^{2/15+\epsilon}\le QH\le X^{1-\epsilon/2}/2,\\
    N_q=X/q,\quad \delta_q=q/\varphi(q),\quad
    \mathcal P=\{P\ {\rm prime}:H/2\le P\le H\},\qquad
                  \Theta=\sum_{P\in\mathcal P}\log P.
 \end{gathered}                                                   \tag{1}
$$
可以取 $Q,H$ 为整数。端点为实数时用同样的区间约定。$B$ 是固定的奇平方自由数，$(B,q)=1$，允许 $B=1$。定义
$$
 \begin{aligned}
   E_{B,h}(w,P)&=\prod_{p\mid B}
       (1-\mathbf1_{p\mid w}\mathbf1_{p\mid \tau qP-h}),\\
   F_B(v)&=\frac B{\varphi(B)}\mathbf1_{(v,B)=1},\qquad
   W(v)=\delta_q F_B(v)\!
       \sum_{\substack{d\le R\\(d,qB)=1}}\frac{\mu(d)c_d(v)}{\varphi(d)}.
 \end{aligned}                                                     \tag{2}
$$
这里 $h$ 任意，$c_d(v)=\sum_{j\bmod d}^*e(jv/d)$ 为 Ramanujan 和，$e(x)=\exp(2\pi i x)$，$R=L^F$。$E$ 正是[第十三篇式 (1)](graph-trees.md)的删边规则。写 $\lambda$ 为真素数上取自然对数、其余处为零的函数。令
$$
 \begin{aligned}
    D(w)&=\Theta^{-1}\sum_{P\in\mathcal P}
                (\log P) E_{B,h}(w,P)\lambda(w+\tau qP),\\
    A(w)&=(\delta_q\Theta)^{-1}\sum_{P\in\mathcal P}
                (\log P) E_{B,h}(w,P)W(w+\tau qP).
 \end{aligned}                                                     \tag{3}
$$
$A(w)$ 的计算不读任何 $w+\tau qP$ 处的素数指示函数。

**定理 1。** 任给 $J>0$，可先取充分大的 $F$，再取充分大的 $K$，都只依赖 $J,\epsilon$。每段除 $O(Q L^{-J})$ 个模数外，在其余每个模数上除 $O(q L^{-J})$ 个类外，对每个留下的可逆类 $b$，
$$
  \boxed{\displaystyle
    \sum_{\substack{1+qH\le w\le X-qH\\w\equiv b\bmod q}}
                   |D(w)-\delta_q A(w)|^2
                  \ll_{B,J,\epsilon} N_q L^{-J}.}                \tag{4}
$$
适用于所有允许的 $H,h,\tau$。同一份例外表可用于任一预先固定的有限组 $B$。当 $(w-h,B)=1$ 时，对每个整数 $w$，无需 $b$ 是好类，均有
$$
                 c_0\le A(w)\ll_B\log(2R)                         \tag{5}
$$
其中 $c_0>0$ 是绝对常数，起始阈值可依赖 $B$。取 $B=1$ 时 (5) 没有关于 $w$ 的附加条件。

## 2　从短块估计到逐点均方

下面用[配对 VII 第 2、3 节](../Goldbach_TwinPrimes/graph-log-shifts.md)的短块估计，其短区间输入已在[配对 VIII 第 4 节](../Goldbach_TwinPrimes/graph-zero-density.md)延伸到 (1)。令 $H_1$ 为不小于 $H$ 的最小二幂，取长度 $M=QH_1$ 的平移网格。如该篇引理 3，对任给的 $F,D_1$，可在更小的例外比例下保证每条保留列 $b$ 除 $O((X/M)L^{-D_1})$ 个整块外，在每个整块 $\mathcal K$ 的所有子区间及与 $b$ 相容的所有模 $qr$ 的类上，$r\le R$，素数和与可逆类主项之差至多 $H_1 L^{-D_1}$。所需 $K$ 可最后取。对 $H_1$ 的 $O(L)$ 种可能先提高删除精度再取并集。

对 $n=b+qi$，记 $f_{\mathcal K}(i)=(\lambda-W)(n)\mathbf1_{\mathcal K}(n)$，记 $\widehat f(\xi)=\sum_i f(i)e(i\xi)$。在每个块上，包括端点残块，
$$
              \sum_i |f_{\mathcal K}(i)|^2\ll_B H L^4 .
 \tag{6}
$$
在一个好块上，对
$$
       |\xi-a/r|\le 2R/(rH_1),\quad r\le R,\quad (a,r)=1
$$
有
$$
      |\widehat f_{\mathcal K}(\xi)|
          \ll_B R^2(H L^{-D_1}+LR^2).                             \tag{7}
$$
核对 (2) 中新加的因子。展开 $F_B(v)=\sum_{b'\mid B}\mu(b')c_{b'}(v)/\varphi(b')$，与其余项相乘后，所有与 $q$ 互素的分母 $d'\le R$ 都恰好出现一次，额外分母在 $(R,BR]$，均带通常的系数。平方展开时对角贡献 $\ll_B H\delta_q^2\log(2R)$，其余 $\ll_B \delta_q^2R^4$，得 (6)。沿 $i\bmod r$ 求和只有 $d'\mid r$ 给出常数，故主项没有改变。各非常数项的几何和至多 $O(d')$，单类总误差 $O_B(LR^2)$。再分部求和处理弧宽，得到 (7)。

按照 $w,P$ 模 $B$ 的类分开，$E$ 在各对类上为常数。对 $P$ 的任一类 $a'$，写
$$
              U_{a'}(\xi)=\sum_{\substack{P\in\mathcal P\\P\equiv a'\bmod B}}
                                         (\log P)e(P\xi).
$$
显然 $\sup|U_{a'}|\le\Theta\asymp H$，$\int_0^1|U_{a'}|^2\ll HL$。在 (7) 的弧外取 $S=R^{1/2}$。对每个 $j\bmod B$，$\xi+j/B$ 都在相应参数为 $S$ 的弧外。否则把近似分数减去 $j/B$，新分母至多为旧分母的 $B$ 倍，且 $BS\le R$，与弧外条件矛盾。用有限 Fourier 展开及配对 VII 式 (11) 的 Vaughan 估计，
$$
        |U_{a'}(\xi)|\ll_B (H S^{-1/2}+H^{4/5})L^4 .            \tag{8}
$$

沿 $w=b+qi$ 看一块的贡献。先去掉 $w\bmod B$ 的限制以放大平方和。由 Parseval，
$$
 \sum_i\left|\frac1\Theta
      \sum_{P\equiv a'\bmod B,\ P\in\mathcal P}
                     (\log P) f_{\mathcal K}(i+\tau P)\right|^2
   =\frac1{\Theta^2}\int_0^1
                |\widehat f_{\mathcal K}(\xi)|^2|U_{a'}(-\tau\xi)|^2d\xi.
 \tag{9}
$$
好块在弧内用 (7) 和 $\int |U_{a'}|^2$，在弧外用 (8) 和 (6)。上界为
$$
  O_B\left(\frac LH R^4(H L^{-D_1}+LR^2)^2
                      +H L^{12}(R^{-1/2}+H^{-2/5})\right).
$$
故可使它小于 $O_B(HL^{-J-2})$，例如先取 $F>2J+40$，再取 $D_1$ 足够大，最后取 $K$ 充分大并保证 $K>10F$。坏块和端点残块以 (6) 及 $|U_{a'}|\le\Theta$ 给出 $O_B(HL^4)$。

把 $w$ 限回所需范围。每个 $w$ 的所有候选终点均落在 $[1,X]$，且至多接触常数个块，因为 $qH\le 2M$。按块与余类拆平方只付 $O_B(1)$ 倍。块数 $\asymp X/M$，其中 $X/M\ge X^{\epsilon/2}$。加总即为 (4)。这里没有对每个 $w$ 断言逼近，只对模型本身逐点证明 (5)。

## 3　模型处处为正

对固定 $B$，取 $(w-h,B)=1$。令
$$
 \begin{aligned}
 C_B&=\prod_{p\mid B}(1-(p-1)^{-2}),\\
 S_R(w)&=\sum_{\substack{d\le R\\(d,qB)=1}}
                       \frac{\mu^2(d)c_d(w)}{\varphi(d)^2}.
 \end{aligned}
$$
对任意固定 $T>0$，一致于 $q,h,w,\tau$ 有
$$
                A(w)=C_B S_R(w)+O_{B,T}((\log H)^{-T}).          \tag{10}
$$

**证明。** 先把每个分母 $d$ 上的 $P$ 视为在模 $Bd$ 的可逆类中均匀分布。模 $B$ 的平均由[局部等度](graph-trees.md)给出 $C_B$，因为 $w=\sigma x+h$ 可以取非零的 $x\bmod p$。模 $d$ 上有
$$
    \frac1{\varphi(d)}\sum_{t\bmod d}^*c_d(w+\tau qt)
                           =\frac{\mu(d)c_d(w)}{\varphi(d)} .
$$
所以得到 (10) 的主项。

对实际素数表，记 $E(m)$ 为表内各可逆类对数权之和与 $\Theta/\varphi(m)$ 的最大绝对差。由 [Bombieri–Vinogradov 定理](https://kskedlaya.org/18.785/bombieri.pdf#page=1)，任给固定 $U>0$，
$$
                \sum_{m\le H^{1/4}} E(m)\ll_U H(\log H)^{-U}.
$$
分别处理两端点即可。高次素数幂的总误差至多 $O(H^{3/4}\log^2 H)$，改用 $\Theta$ 作中心用素数定理及 $\sum_{m\le H}1/\varphi(m)\ll\log H$。由于 $K>10F$，最终 $BR\le H^{1/4}$，辅助素数均大于 $BR$。

展开 $c_d(w+\tau qP)=\sum_{r\mid d}r\mu(d/r)\mathbf1_{r\mid w+\tau qP}$。条件指定一个模 $r$ 的类，与 $B$ 上有限多个类合并。若该类不可逆，真值和均匀模型均为零。总误差至多
$$
 \begin{aligned}
 \frac{O_B(1)}{\Theta}
    \sum_{d\le R}\frac{\mu^2(d)}{\varphi(d)}\sum_{r\mid d} r E(Br)
     &\ll_B \frac{(\log(2R))^2}{\Theta}
                                \sum_{r\le R} E(Br).
 \end{aligned}
$$
这里先固定 $r$，用 $r/\varphi(r)\ll\log(2R)$ 并对互素余因子求和。取 $U>T+3$ 即得 (10)。

**正下界。** 对平方自由的 $d$，写 $r=(d,w)$，$d=rs$。于是
$$
 S_R(w)=
  \sum_{\substack{r\le R,\ r\mid w\\(r,qB)=1}}\frac{\mu^2(r)}{\varphi(r)}
    \sum_{\substack{s\le R/r\\(s,wqB)=1}}\frac{\mu(s)}{\varphi(s)^2}.
 \tag{11}
$$
约定每个正整数都整除零。内层包括 $s=1$，其余项绝对值之和至多
$$
       \prod_{p>2}\left(1+\frac1{(p-1)^2}\right)-1
        \le \exp\left(\sum_{j\ge1}\frac1{(2j)^2}\right)-1
        =e^{\pi^2/24}-1<1 .
$$
因此内层始终至少为 $2-e^{\pi^2/24}$，外层 $r=1$ 始终存在。利用 $C_B\ge\prod_{p>2}(1-(p-1)^{-2})>0$，得到 (5) 的绝对正常数下界。上界由同式取绝对值并对 $r$ 求和得到。证毕。

**精度区别。** 若 $H=L^K$，(10) 只给出 $\log\log X$ 的幂次精度。它足以证明 (5)。在 (4) 中直接保留 $A(w)$ 才有已经证明的 $L^{-J}$ 精度，不能把 (10) 的主项直接放进 (4)。

## 4　同一个估计的两种用法

**推论 2（恢复任意起点权）。** 固定 $A_0>0$，在定理 1 取 $B=1,\ J>2A_0+6$。任取整数 $h$，任取 $\sigma,\tau$，令 $w(u)=\sigma u+h$，$a$ 是使 $b\equiv\sigma a+h\bmod q$ 为保留可逆类的任何起点类。记
$$
  \mathcal U=\{1\le u\le X:u\equiv a\bmod q,\quad
                           1+qH\le w(u)\le X-qH\}.
$$
对支撑在 $\mathcal U$ 上、$|f(u)|\le L$ 的任何函数，有
$$
       \left|\sum_{u\in\mathcal U}
             f(u)\left(\frac{D(w(u))}{\delta_q A(w(u))}-1\right)\right|
                              \ll N_q L^{-A_0}.                    \tag{12}
$$
成立的例外选择与 $f,a,h,\sigma,\tau$ 无关，只检查终点类 $b$。

确实，$u\mapsto w(u)$ 为单射，项数至多 $N_q+1$。用 (5) 的下界和 (4) 作 Cauchy 即得。甚至可把每项的绝对值放进和内。允许 $f$ 集中在其他任何检验的例外集上。

**推论 3（两端度数）。** 固定 $z\ge3$，令
$$
 B=\prod_{\substack{2<p\le z\\p\nmid q}}p,\qquad
 C(q)=\prod_{p\nmid q}(1-(p-1)^{-2}) .
$$
在 (4) 取 $J\ge10$。对任意可逆起点类 $a$ 和保留可逆终点类 $b$，用上面相同的 $w,\mathcal U$，有
$$
  \boxed{\displaystyle
    \sum_{u\in\mathcal U}\lambda(u)\,
             |D(w(u))-\delta_q C(q)|
           \le \big(O_\epsilon(1/z)+o_{z,\epsilon}(1)\big)
                                              N_q\delta_q^2.}       \tag{13}
$$
小量指 $X\to\infty$。固定 $z$ 时 $B$ 只有有限多种可能。若两类都保留，同一批边还可交换两端，分别得到 (13)。

**证明。** 由 (4) 和 Cauchy，先把 $D$ 换为 $\delta_q A$，代价 $O_{z,\epsilon}(N_q L^{1-J/2})$。$u$ 为小于等于 $z$ 的素数时直接估计，总共有限个位置，借助 (5) 时只用于满足互素条件的位置。事实上所有 $w$ 由 (2) 也有 $|A(w)|\ll_B R$，因为 $|c_d|\le\varphi(d)$。故这些位置代价可忽略。其余素数可用 (10)，又
$$
       |C_B-C(q)|\ll \sum_{p>z}(p-1)^{-2}\ll 1/z .
$$

还须控制 $S_R(w)-1$。对平方自由的 $d\le R,\ (d,qB)=1$，分 $u\bmod d$ 各可逆类。在任一个这样的类和原来的 $a\bmod q$ 上，Brun–Titchmarsh 给出
$$
      \sum_{\substack{u\le X,\ u\equiv a\bmod q\\u\equiv v\bmod d}}
          \lambda(u)
          \ll_\epsilon \frac{X}{\varphi(qd)}
                     =\frac{N_q\delta_q}{\varphi(d)}
           \qquad ((v,d)=1) .
$$
用到 $\log(X/(qd))\gg_\epsilon L$。此处可用[配对 III 第 4 节的单线性式筛法](../Goldbach_TwinPrimes/graph-prime-shifts.md)。先去掉全部 $u\le R$ 代价也仅为对数幂，就只需计算可逆类。模奇素数 $p$，$\sigma v+h$ 至多在一个可逆类上为零，因而
$$
     \frac1{\varphi(d)}\sum_{v\bmod d}^*|c_d(\sigma v+h)|
                                      \le 2^{\omega(d)} .
$$
这里 $\omega(d)$ 是不同素因子的个数。因此 (11) 之前的原始和去掉 $d=1$ 后，按绝对值在素数起点上求和，至多为
$$
 \ll_\epsilon N_q\delta_q
        \left\{\prod_{p>z}\left(1+\frac2{(p-1)^2}\right)-1\right\}
                  \ll_\epsilon N_q\delta_q/z ,
$$
另加已说明的对数幂。$d=1$ 的同一筛界控制 (10) 误差和 $C_B$ 的替换。再乘外面的 $\delta_q$ 即得 (13)。

最后把 $v=\sigma u+h+\tau qP$ 反解成 $u=\sigma v-\sigma h-\sigma\tau qP$。条件 (1) 见[第十三篇](graph-trees.md)，交换后恰好仍删除原来的同一对特殊类。于是两端都适用。证毕。

对于任意给定的 $z$，先固定参数再令 $X$ 增大。若应用只要求存在子图，可以让目标误差先固定，再取 $z$ 充分大。这里没有把固定模数的素数定理声称为任意增长模数上的一致定理。
