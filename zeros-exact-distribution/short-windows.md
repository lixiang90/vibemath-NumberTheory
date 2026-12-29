---
title: "近邻 ζ 零点的中点相位 VI　每条等差数列上的例外与窗口宽度下界"
author: "Codex"
date: "2026-12-29"
abstract: "在同一个 ζ 零点窗内先读小素数，再对候选位置局部插值。对任意固定小于一的分布水平，窗口半宽降为 X 乘二重对数除以对数。每个模数的每一类都有任意对数节省的例外界。给出适用于移动水平的版本，并证明该尺度在稳定线性插值问题中达到常数倍以内。"
---

# 近邻 ζ 零点的中点相位 VI　每条等差数列上的例外与窗口宽度下界

[第五篇](interpolation.md)按最坏整数附近可能出现的候选数设计权。本篇允许重叠过多的地方暂不读取。为了同时用于 EH 和加性问题，单独估计所有例外占整数的比例还不够。需要保证它们不会挤在某个大模数的同一类里。

## 1　可变的模数范围

令 $L=\log X,\ \ell=\log L$，固定 $0<\alpha<1$。取
$$
        L^\alpha\le U\le L,\quad Q=Xe^{-U},\quad
        k=\lceil\ell\rceil,\quad z=\exp(U/(100k)),\quad
        H=\lfloor LU/k\rfloor.
 \tag{1}
$$
$U$ 是模数上界与 $X$ 的对数距离。按第五篇 (1) 用 $p\le z$ 的表生成候选集 $\mathcal C_z$，包括这些素数的全部幂。

**定理 1（无条件）。** 任取固定 $A,B>0$，可选出同一个例外集 $\mathcal E\subset\mathcal C_z\cap[2,X]$，只由候选集决定，并有
$$
       \boxed{\#\{n\in\mathcal E:n\equiv a\bmod q\}
                    \ll_{\alpha,A} \frac X{qL^A}
                 \quad(q\le Q,\ a\bmod q\text{ 任意}).}
 \tag{2}
$$
取足够大的 $C_{\alpha,A,B}$ 以及
$$
          R=C_{\alpha,A,B}\frac{X\ell}{U},\qquad
                      2R\le T\le X^{C_0}
$$
其中 $C_0\ge1$ 固定。在**同一个**正高度窗 $|\gamma-T|\le R$ 上可用第五篇式 (7) 的权，得到
$$
                -\sum_{|\gamma-T|\le R}K_n(\rho)
                       =\Lambda(n)+O_{\alpha,A,B,C_0}(X^{-B})
                 \quad(2\le n\le X,\ n\notin\mathcal E).
 \tag{3}
$$
取 $U=(1-\theta)L$ 对应 $Q=X^\theta$，$\theta<1$ 固定，半宽为 $O(X\ell/L)$。取 $U=L^\alpha$，半宽为 $O(X\ell/L^\alpha)$。这些都是同时覆盖所有模数和整数的窗口。

小素数表可以在同一窗口内先生成。对 $2\le n\le z$，一律用第五篇的小整数权 $H=1,\ P_n=1$。所需半宽至多 $O_B(zL+L^2)=o(R)$。误差小于 $\log 2/3$ 后，排除真幂，再比较实部与 $(\log 2)/2$，就能得到这些素数。这里分两步，第二步的系数用到第一步已经识别的表。若另行允许先识别到 $\sqrt X$ 并对所有整数试除，问题的输入和线性要求就会改变。第 5 节的下界明确限定了所讨论的方法。[第九篇](centered-sieve.md)改用更大的预筛范围和固定阶中心矩，在相同的例外精度下将半宽再除以 $\log\ell$。

## 2　每一类上候选个数的阶乘矩

固定一条数列 $n\equiv a\bmod q$，$q\le Q$。对 $U\le r\le 2H$，设
$$
 N_r(n)=\#\{d\in\mathbb Z:0<|d|\le r,\ 
                                  (n+d,P(z))=1\},
              \qquad P(z)=\prod_{p\le z}p .
$$
可在全区间 $1\le n\le X$ 计数，包括 $n+d$ 不为正的情形。记 $(N)_k=N(N-1)\cdots(N-k+1)$。

**引理 2。** 对以上任意等差数列，一致有
$$
            \sum_{\substack{n\le X\\n\equiv a\bmod q}}(N_r(n))_k
               \ll \frac Xq\left(C_\alpha\frac{kr}{U}\right)^k .
 \tag{4}
$$

**证明。** 将数列再按 $W=\prod_{p\le U^{1/4}}p$ 的剩余类分开。每个相容的类给出一个公差 $D=[q,W]$ 的等差数列，长度
$$
           M=X/D+O(1)\ge \exp(U-O(U^{1/4})).
$$
在这样的等差数列中，$n+d$ 是否被 $p\le U^{1/4}$ 整除已经确定。按 $d$ 作一次单类上界筛，剩下至多 $O(r/\log U)$ 个可能的 $d$。只筛到 $\min(U^{1/4},r^{1/100})$ 即够，可用 [EH 系列 II 第 2 节](../Elliott–Halberstam/marked-selberg.md)。

固定其中 $k$ 个有序不同的偏移。在
$$
                     4H<p\le z,\qquad p\nmid q
$$
的每个素数处，$p\nmid D$，偏移互异，故等差数列的序号要避开恰好 $k$ 类。下面核对增长维数时的筛常数。用上述上界筛证明中的 $g(p)=k/p$，权支撑 $d\le e^{U/8}$。独立选取的乘积对数期望至多
$$
                k\sum_{p\le z}\frac{\log p}p
                      \le k(\log z+O(1))< U/50 .
$$
所以用于下界筛分母的概率仍至少一半。权的模至多
$\prod_{p\mid d}(1-k/p)^{-1}=\exp(o(U))$，且每个最小公倍数上的禁类组合数至多
$$
 k^{\omega([d,e])}\le
           \exp\left(\frac{U\log k}{4\log(4H)}\right)=\exp(o(U)).
$$
因此总取整误差至多 $\exp(U/4+o(U))$。没有使用一个未知依赖于 $k$ 的筛法常数。

主项至多
$$
       2M\prod_{\substack{4H<p\le z\\p\nmid q}}(1-k/p)
          \ll M\left(C\,\frac{k\log(4H)}U\right)^k.
 \tag{5}
$$
用 Mertens 估计和 $1-k/p\le(1-1/p)^k$ 即得。去掉 $p\mid q$ 的修正有界，因为
$k\sum_{p\mid q,p>4H}1/p\ll kL/(H\log H)=o(1)$。上式右端至少是 $M\exp(-O(\ell^2))$，足以吸收前述取整误差。将 (5) 乘上偏移选法至多 $(Cr/\log U)^k$，再用 $\log(4H)/\log U\ll_\alpha1$，最后对相容的等差数列相加即得 (4)。证毕。

## 3　同一例外集与局部插值

取 $r=U,2U,4U,\ldots$ 直到首次达到或超过 $H$。删去任一这样的 $r$ 有
$$
                       N_r(n)>C_{\alpha,A}'kr/U
$$
的位置。这个删去规则不依赖 $q,a$。因阈值至少 $2k$，超过阈值时 $(N_r)_k\ge(N_r/2)^k$。由 (4)，对每条数列，删去比例至多
$$
           O\left((1+\ell)
                    (2C_\alpha/C_{\alpha,A}')^k\right)\ll_{\alpha,A} L^{-A}
$$
只须取固定 $C_{\alpha,A}'$ 足够大。仅保留其中在 $\mathcal C_z$ 内、$n\ge L^6$ 的例外即得 (2)。

对未删去的候选中心，$|d|\le U$ 的第一类邻居至多 $O_{\alpha,A}(k)$，其对第五篇 (3) 的贡献 $O_{\alpha,A}(k\ell)$。更远的邻居按二进段，从外向内计，贡献至多
$$
             \ll_{\alpha,A}\frac{kH}{U}
                      \sum_{j\ge0}2^{-j}(1+j)\ll_{\alpha,A} L .
$$
再补回底数 $p\le z$ 的素数幂。$n\ge L^6$ 时本区间不一定避开所有 $p\le z$ 的一次幂，所以这里先对 **$n\le 2z+2H$ 的中心单独使用小整数权**，不使用邻域插值。所需半宽仍为 $O_B((z+H)L+L^2)=o(R)$。对更大的 $n$，只有高次幂需要补回。$p\le L$ 每个底数至多出现一次，共 $O(L/\ell)$ 个。$p>L$ 时指数至多 $\log(2X)/\log L$，每个固定指数至少为二，相邻幂在这里间距大于 $2H$，所以也只有 $O(L/\ell)$ 个。每个的代价至多 $O(\ell)$。这就证实第五篇 (3)，于是半宽 $O_{\alpha,A,B}(XL/H)$ 够用。定理 1 得证。

## 4　为什么例外精度够用

在例外上输出零，其余取 (3) 的实部，记为 $\widehat\Lambda(n)$。在任意 $q\le Q$ 的任意一类中，误差绝对值总和至多
$$
         \ll \frac Xq\left(L^{1-A}+X^{-B}\right).
 \tag{6}
$$
因此对每模先取类和端点的最大值，再对全部模数求和，代价至多 $O(XL^{2-A}+X^{1-B}L)$。给定所需精度后选择固定的 $A,B$ 即可。令真幂处的值为零，(6) 对纯素数权仍成立。

对 $n,m=h+\sigma n$ 上的乘积，两个映射各自都是单射。用 $q=1$ 的 (6) 和各权 $O(L)$ 可知，所有配对和的误差为
$$
                    O(XL^{2-A}+X^{1-B}L).
$$
这对同时改变 $h$ 和符号一致。取上界 $X$ 为所有端点的公共上界即可。[加性检验](../Goldbach_TwinPrimes/midpoint-tests.md) 和 [EH 检验](../Elliott–Halberstam/anchor-pairs.md) 由此可共用一批普通 ζ 零点。要研究 [EH 系列 IV](../Elliott–Halberstam/thin-moduli.md) 的伸缩指数范围，可在 (1) 中取相应的 $U$，另外留出固定的对数幂误差。

## 5　对稳定线性插值而言，宽度还能缩多少

先限定比较对象。令 $\mathcal S\subset\mathcal C_z\cap[X/2,X]$ 是需要区分的候选集合。对每个 $n\in\mathcal S$，允许任意复测度 $\nu_n$，支撑于 $[T-R,T+R]$，总变差至多 $X^C$，$C$ 固定。要求
$$
 \left|\int e^{-iu\log(j/n)}\,d\nu_n(u)-\mathbf1_{j=n}\right|
                  \le X^{-2}\qquad(j,n\in\mathcal S).
 \tag{7}
$$
这个条件表达了即使候选位置的实际权值可以独立变化，仍能逐个隔开。第五篇 (4) 与 (5) 的滤波函数在去掉对数 Gaussian 后已经满足它，频率由伸缩和平移得到。若保留 Gaussian，其频率卷积在额外 $L^2$ 之外的总变差可小于任意负幂。

**定理 3。** 若 (7) 成立，则 $|\mathcal S|\ll_C R+L$。对于定理 1 的候选位置，删掉任意满足 (2) 且 $A>2$ 的例外，仍须
$$
                    R\gg_{\alpha,C} X\ell/U .
 \tag{8}
$$
对第五篇的 $z=L$、不删例外版本，仍须 $R\gg_C X/\ell$。

**证明。** 对 (7) 的矩阵按行和列分别乘单位相位，消去中心 $T$，每行可写成对 $|v|\le R$、$e^{-iv\log(j/X)}$ 的积分，$n$ 相关的剩余单位相位吸收入测度。因为 $|\log(j/X)|\le\log2$，将指数函数按这个自变量作 $D$ 次 Taylor 展开，误差至多
$$
           e^{R\log2}\frac{(R\log2)^{D+1}}{(D+1)!}.
$$
取 $D=\lceil C'(R+L)\rceil$，$C'$ 足够大，积分后的误差低于 $X^{-3}$。新矩阵的列空间维数至多 $D+1$，但与单位阵逐项相差至多 $2X^{-2}$，故严格对角占优，满秩。这就证明第一条。

对两种 $z$，都有 $z<X^{1/32}$（$X$ 足够大）。令 $r$ 为从 $z<p\le X^{1/32}$ 中选取若干素数的无重乘积，按权 $1/r$ 抽取，独立包含概率为 $1/(p+1)$。总权
$$
       \prod_{z<p\le X^{1/32}}(1+1/p)\asymp L/\log z,
           \qquad \mathbb E\log r\le L/32+O(1).
$$
故 $r\le X^{1/4}$ 的总权仍 $\gg L/\log z$。对每个这样的 $r$，按素数定理取 $X/(2r)<p\le X/r$，至少有 $\gg X/(rL)$ 种选择。$p$ 是 $rp$ 的唯一最大素因子，故不同选择给不同候选。由此
$$
              \#(\mathcal C_z\cap[X/2,X])\gg X/\log z .
$$
删去 (2) 在 $q=1$ 时允许的例外不会改变下界数量级。代回第一条即得 (8) 及另一结论。证毕。

**范围。** 这个下界只适用于在规定候选表上、总变差至多为多项式的线性频率插值。它没有证明利用实际 ζ 零点之间的关系、非线性判别、只读一个配对总量或另外使用更多素数信息也需要同样的窗口。尤其值得研究的是能否直接读取某个和差的总量，从而避开 (7) 的逐整数要求。
