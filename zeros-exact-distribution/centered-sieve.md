---
title: "近邻 ζ 零点的中点相位 IX　中心矩与更短的共同窗口"
author: "Codex"
date: "2026-12-29"
abstract: "在每条等差数列内，把远处筛素数对短区间的作用与独立剩余类模型比较。固定阶中心矩足够控制拥挤位置。分段容斥使共同窗口半宽从 Xℓ/U 降到 Xℓ/(U log ℓ)，其中 ℓ 是 X 的二重对数。证明不设 RH，并给出相同候选集上线性插值的下界。"
---

# 近邻 ζ 零点的中点相位 IX　中心矩与更短的共同窗口

[第六篇](short-windows.md)为了使坏位置的比例低于 $\log^{-A}X$，用了约 $\log\log X$ 阶的阶乘矩。每个被同时检验的偏移都要耗费一部分可用的模数范围。能否只用固定阶矩？

有两点可以利用。第一，离中心最近的邻居即使有 $\sqrt{\log X}$ 个，它们的总插值代价也可以接受。因此只在预期计数已经足够大的地方使用概率估计。第二，在大于整个局部区间长度的素数处，一个禁类至多删掉一个偏移。独立模型中的幸存指示有负相关性，可以估计**中心矩**。将这个模型搬回整数时，只须逼近有限个同时幸存的概率。

## 1　结果和可调参数

令 $L=\log X,\ \ell=\log L$，固定 $0<\alpha<1$ 及 $A,B>0$。设
$$
     L^\alpha\le U\le L,\quad Q=Xe^{-U},\qquad
     s=C_A\frac{\ell}{\log\ell},\qquad
     z=e^{U/s},\qquad H=\lfloor LU/s\rfloor .
 \tag{1}
$$
在充分大的 $X$ 下使用这些参数。$C_A$ 是充分大的固定常数。以[第五篇](interpolation.md)的 $\mathcal C_z$ 为候选表，它保留没有 $p\le z$ 素因子的整数及这些小素数的全部幂。

**定理 1。** 可以只由候选表选出同一个例外集 $\mathcal E$，使
$$
     \#\{n\in\mathcal E:n\equiv a\bmod q\}
            \ll_{\alpha,A}X/(qL^A)\quad(q\le Q,\ a\bmod q\text{ 任意}).
 \tag{2}
$$
取足够大的固定 $C_{\alpha,A,B}$，有
$$
     R=C_{\alpha,A,B}\frac{X\ell}{U\log\ell},\qquad
          2R\le T\le X^{C_0}
$$
时，同一批非平凡零点 $|\gamma-T|\le R$ 给出
$$
       -\sum_{|\gamma-T|\le R}K_n(\rho)
               =\Lambda(n)+O_{\alpha,A,B,C_0}(X^{-B})
             \quad(2\le n\le X,\ n\notin\mathcal E).
 \tag{3}
$$
这里 $C_0\ge1$ 固定，零点按重数取两个坐标，$K_n$ 用第五篇式 (7)。可以在同一个窗内先读出 $p\le z$ 的表，再生成余下各行的插值权。对于固定 $0<\theta<1$，取 $U=(1-\theta)L$，半宽为
$$
                       O\left(\frac{X\log\log X}
                           {(\log X)\log\log\log X}\right).
$$

作为比较，在同一候选集、同样允许 (2) 且 $A>2$ 的条件下，[第六篇式 (7)](short-windows.md)所定义的稳定线性插值仍需 $R\gg X\ell/(U\log\ell)$。直接用该篇第 5 节的 $|\mathcal C_z\cap[X/2,X]|\gg X/\log z$ 和秩下界即可。这个下界随候选集而变，未排除用更多预筛信息或只读一个总和时有更好的办法。

## 2　把每条数列单独放入一个概率模型

取
$$
          r_0=H/\sqrt L,\qquad r_0\le r\le2H.
$$
记 $N_r(n)$ 为 $0<|d|\le r$ 中 $(n+d,\prod_{p\le z}p)=1$ 的整数偏移个数。固定 $q\le Q$ 和一个任意剩余类。将其按 $W=\prod_{p\le U^{1/4}}p$ 进一步分组。每个相容的组在 $[1,X]$ 内是一条公差 $D=[q,W]$、长度
$$
               M=X/D+O(1)\ge\exp(U-O(U^{1/4}))
$$
的数列。以下在此组内取均匀随机中心 $n$。

小素数 $p\le U^{1/4}$ 处的筛选已经确定。和第六篇一样，余下的偏移集合 $\mathcal D$ 满足
$$
                    |\mathcal D|\ll_\alpha r/\log U .
$$
此处 $r_0\ge U$，只筛到 $\min(r^{1/100},U^{1/4})$ 即够。忽略中间大小的素数和整除 $q$ 的大素数，保留
$$
      \mathcal P=\{4H<p\le z:p\nmid q\},\qquad
      Y(n)=\sum_{d\in\mathcal D}\prod_{p\in\mathcal P}\mathbf1_{p\nmid n+d}.
$$
于是 $N_r(n)\le Y(n)$。这个放宽量可以随组及 $q$ 改变。**最后用来决定是否删除某个中心的 $N_r(n)$ 始终不变。**

在独立模型中，将 $n\bmod p$ 换成相互独立的均匀剩余类 $a_p$，对应的计数叫 $Y_0$。由 Mertens 估计，
$$
      \mu_0=\mathbb E Y_0
           =|\mathcal D|\prod_{p\in\mathcal P}(1-1/p)
           \le C_\alpha r s/U.
 \tag{4}
$$
这里 $\log(4H)\ll_\alpha\log U$，删掉 $p\mid q,\ p>4H$ 的修正有界，因为它们的倒数和为 $O(L/(H\log H))$。

## 3　只要固定阶的近似独立

以下比较两个模型的低阶联合概率。固定整数 $k\ge1$ 和常数 $F>0$。取 $C_A$ 充分大于只依赖 $k,F$ 的常数。对每个 $1\le j\le 2k$ 及 $\mathcal D$ 内任何 $j$ 个不同偏移，
$$
 \left|\Pr(\text{全部通过 }\mathcal P)
                 -\prod_{p\in\mathcal P}(1-j/p)\right|\ll_{k,F} L^{-F}.
 \tag{5}
$$
这是**绝对误差**，足以作下面的中心矩比较。

按对数二分，将 $\mathcal P$ 与 $z^{2^{-i-1}}<p\le z^{2^{-i}}$ 相交，$i\ge0$。只需 $O(1+\ell)$ 个非空段，每段的 $\sum j/p\ll_k1$。对固定的偏移组，每个 $p$ 禁掉恰好 $j$ 个不同类。令 $b_i$ 为第 $i$ 段实际命中的禁令数，$I_i=\mathbf1_{b_i=0}$。取偶数
$m=2\lceil C_F\ell/\log\ell\rceil$，置
$$
      B_i=\sum_{t=0}^m(-1)^t\binom{b_i}t,\qquad
      E_i=\binom{b_i}{m+1}.
$$
Bonferroni 不等式给 $0\le B_i-I_i\le E_i$，由乘积逐项相减有
$$
    0\le\prod_i B_i-\prod_i I_i
           \le\sum_i E_i\prod_{a\ne i}B_a .
 \tag{6}
$$
在独立模型内，$\mathbb E E_i\le C_k^{m+1}/(m+1)!$，$\mathbb E B_i\le1+\mathbb E E_i$。先选足够大的 $C_F$，则 (6) 右边的期望为 $O(L^{-F-2})$。

任何一次展开中所选素数的乘积至多
$$
             \prod_{i\ge0} z^{(m+1)2^{-i}}=z^{2(m+1)}
                           \le e^{U/8}
$$
（再增大 (1) 中的 $C_A$）。每个平方自由乘积 $b$ 在一次展开内至多出现一次，且 $(b,D)=1$。由中国剩余定理，实际期望与独立期望之差，对这一项至多为 $j^{\omega(b)}/M$。因 $p>4H$，有 $j^{\omega(b)}\le\exp(O_k(U/\log(4H)))$。所有展开的误差合计至多
$$
          \ll(1+\ell)e^{U/8+o(U)}/M\ll L^{-F-2}.
$$
分别对 (6) 中的多项式应用这一比较，就证明 (5)。这里的参数选择次序是先定 $k,F$，再定 $m$ 的常数，最后定 $s$ 的常数。

## 4　中心矩为什么小

写 $Y_0=\sum_{d\in\mathcal D} Z_d$。这些幸存指示具有负相依性，具体指不相交坐标组上的两个同向单调函数协方差非正。

给出直接证明。固定 $p$，向量 $(\mathbf1_{a_p\ne-d})_d$ 至多有一个零。对两个不相交坐标组的非降函数，分别从其在全一向量上的值减去当前值得两个非负变量，它们的乘积恒为零，所以原协方差非正。两个非增函数同时取负号即可。独立向量拼接保留这个性质，先条件于其中一个向量，再对两个条件均值应用同一性质即可。最后每个 $Z_d$ 是在一组互不重叠的坐标上取乘积，是非降函数。结论得证。

因此对任意实 $t$，对同方向的正函数递推，
$$
   \mathbb E e^{t(Y_0-\mu_0)}
      \le e^{-t\mu_0}\prod_d\mathbb E e^{t Z_d}
      \le\exp(\mu_0(e^t-1-t)).
$$
对 $|t|\le1$ 用 $e^t-1-t\le t^2$，再取两侧指数尾界，积分得
$$
                \mathbb E|Y_0-\mu_0|^{2k}\ll_k 1+\mu_0^k .
 \tag{7}
$$
例如取 $|t|=\min(1,u/(2(1+\mu_0)))$，得到尾概率至多 $2\exp(-c\min(u,u^2/(1+\mu_0)))$。

在实际数列中也以 $\mu_0$ 为中心。展开 $(Y-\mu_0)^{2k}$，同一指示的任意正幂都等于自身，所以每项只用到 (5) 的一个联合概率。总误差至多
$$
           \ll_{k,F} L^{-F}(|\mathcal D|+\mu_0)^{2k}
                        \ll_k L^{4k-F}.
$$
选 $F=5k+10$，得 (7) 对 $Y$ 也成立。注意 (5) 并没有近似整个高维分布。控制这一个多项式需要的精度低得多。

## 5　同一个删去规则

取固定整数 $k>2A+6$，按上一节选 $F$。由于 $rs/U\gg\sqrt L$，由 (4)、(7) 和 Markov 不等式，
$$
 \Pr\{N_r(n)>2C_\alpha r s/U\}
        \le\Pr\{|Y-\mu_0|> C_\alpha r s/U\}
        \ll_{k,\alpha}(r s/U)^{-k}\ll L^{-k/2}.
 \tag{8}
$$
在每个小组内成立，故按组长加权后在原等差数列内成立。令 $r$ 取 $r_0,2r_0,\ldots$ 直到首次达到或超过 $H$。把超过任一门槛、$n>2z+2H$ 的候选中心列入 $\mathcal E$。一共 $O(1+\ell)$ 种半径，(8) 给出 (2)。对每条数列都在计算同一个集合的大小，所以不必再乘模数或剩余类个数。

对没被删掉的大中心，距离至多 $r_0$ 的第一类邻居只有 $O_\alpha(\sqrt L)$ 个，每个对[第五篇式 (3)](interpolation.md)的贡献至多 $O(\ell)$。再向外按二进段相加得到
$$
       \sum_{\substack{0<|d|\le H\\(n+d,\prod_{p\le z}p)=1}}
                        \log(1+2H/|d|)
          \ll_\alpha \sqrt L\,\ell+
                 \frac{Hs}U\sum_{j\ge0}(1+j)2^{-j}
          \ll_\alpha L.
$$
底数不超过 $z$ 的高次素数幂按第六篇第 3 节补回。这里 $H\le L^2$ 且 $n>2z+2H>L^6$，故额外代价仍为 $O(L)$。于是可以应用第五篇的局部插值，半宽 $O(XL/H)$ 即够。对 $n\le2z+2H$ 使用该篇 $P_n=1$ 的小整数权，半宽 $O((z+H)L+L^2)=o(R)$。这证明 (3)。

将例外位置取零后，[第六篇式 (6)](short-windows.md) 的逐类误差与总配对误差都原样保留。于是同一个窗口可送入[最坏类 EH](../Elliott–Halberstam/anchor-pairs.md)和[指定和、差](../Goldbach_TwinPrimes/midpoint-tests.md)的检验。这里解决的是输入宽度与近似误差。还需证明相应零点和的相消或正下界。有限参数下的矩阵读数见[第八篇](matrix-window.md)，模型中联合概率和中心矩的有理数复算见 [sieve_moments.py](sieve_moments.py)。

程序只用 Python 标准库。第一次以四个偏移和四个素数走完 46189 个剩余类，全部同时幸存概率与独立模型逐项相等。第二次以八个偏移和六个素数只走 4096 步，联合概率的最大绝对差约为 0.00638。两个模型在共同中心下的六阶矩分别约为 12.05243 和 12.09279。程序还逐项检查了 (6) 的上下夹逼。这两个小例子用于检查计数规则，未使用渐近参数 (1)。
