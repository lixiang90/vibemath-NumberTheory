---
title: "素数图的条件配对 XXXVII　零点窗口与指数型例外界"
author: "Codex"
date: "2026-12-30"
abstract: "以随机分组估计直接控制对数插值代价。给出对每条等差数列同时成立的显式例外比例，矩阶可增长到模数对数距离除以二重对数的一个小常数倍。允许窗口适当加宽时，例外比例可小于任意固定负对数幂。"
---

# 素数图的条件配对 XXXVII　零点窗口与指数型例外界

研究稿，尚未独立审定。参见[全组导读与结论边界](trace-introduction.md)。

[上轮第二十一篇](../zeros-exact-distribution/ordinary-window.md)给出宽度 $O_A(X/U)$、每列例外比例 $O_A((\log X)^{-A})$。本篇让精度参数增长，直接控制插值时付出的对数代价。保留固定精度的结论，后面用同一个插值权比较不同的零点数据。

## 1　允许增长的精度

设 $L=\log X,\ \ell=\log L$，给定 $B>0,\ C_0\ge1$，取
$$
   Q=Xe^{-U},\qquad 1\le k\le U/(10000\ell),\qquad U\le L,
   \qquad V=U/k,\quad z=e^{V/1000},\quad H=\lfloor LV\rfloor ,
$$
其中 $k$ 是整数。对小素数及其幂，采用[上轮插值篇](../zeros-exact-distribution/interpolation.md)的候选表
$$
 \mathcal C_z=
     \{j\ge2:(j,\prod_{p\le z}p)=1\}
            \ \cup\ \{p^a:p\le z\text{ 为素数},\ a\ge1\}.
$$

**定理 1。** 存在由候选表决定的同一集合 $\mathcal E\subseteq\mathcal C_z\cap[2,X]$，同时对每个 $q\le Q$ 和每个类 $a$ 有
$$
 \boxed{\displaystyle
    \#\{n\in\mathcal E:n\equiv a\bmod q\}\ll
                \frac Xq E_k,\qquad E_k=(C k/L)^k .}                \tag{1}
$$
$C$ 为绝对常数。若 $R=C_{B,C_0}X/V$，常数充分大，$2R\le T\le X^{C_0}$，则用同一批非平凡 ζ 零点 $|\gamma-T|\le R,\ \rho=\beta+i\gamma$，有
$$
                -\sum_{|\gamma-T|\le R} K_n(\rho)
                   =\Lambda(n)+O_{B,C_0}(X^{-B})
                                 \quad(2\le n\le X,\ n\notin\mathcal E).
                                                                    \tag{2}
$$
零点计重数，使用两个坐标。非候选位置直接给零。可以在同一窗口内先读出 $p\le z$ 的表。取固定 $k>2A+8$ 时，(1) 尤其给 $O_A(X/(qL^A))$，半宽 $O_{A,B,C_0}(X/U)$。第三十八、三十九篇统一以 $V=U/k$ 表示宽度与样本数，模数上限仍由 $U$ 决定。

例如 $U=(1-\theta)L,\ k=\lceil L^\delta/\ell\rceil$，$0<\delta<1$ 固定，$\theta<1$ 固定。窗口半宽 $O(X/(L^{1-\delta}\ell))$ 就给出每列 $O(\exp(-c_\delta L^\delta))$ 的例外比例。

## 2　给对数代价作上界

在 $0<|d|\le H$ 上令 $\omega_d=\log(1+2H/|d|)$。取小筛限 $D=H^{1/2000}$，对所有 $p\le D$ 使用[第三十六篇式 (1)](trace-majorant-moments.md)的分块上界，顶端参数改为 $D$，仍筛 $p\mid n+d$。记该权为 $A_d$。令 $a_d=\omega_d A_d$。对小素数处**任意**剩余类配置，有
$$
             \sum_d a_d^i\ll H/\log H,\qquad i=1,2.                 \tag{3}
$$
确实，展开 $A_d^i$ 后模数和系数绝对和都不超过 $D^{12i}$。在任意偏移区间上求和，主项是区间长度乘独立模型下的均值 $O(1/\log D)$，取整误差 $O(D^{24})$。冲突的同余没有贡献。对 $H2^{-j-1}<|d|\le H2^{-j}$ 使用 $\omega_d\ll1+j$，求和即得 (3)。这一步只用一、二阶，与 $k$ 无关。

固定 $q\le Q,\ a\bmod q$。略去其余素数，只加上 $\mathcal P=\{4H<p\le z:p\nmid q\}$ 处的条件。$z\ge L^{10}$，$H\le L^2$。第三十六篇的 $\Pi$ 满足
$$
                  \Pi\ll (\log H)/V .
$$
这是 Mertens 估计，因为 $p>4H$ 中整除 $q$ 的素数倒数和 $O(L/(H\log H))$。在独立模型中，$p\mid q$ 处固定原值，其余独立选值。由 (3)，可在第三十六篇取 $\mu=C_2 L$，$C_2$ 是足够大的绝对常数，$X$ 足够大时 $\mu\le H$。真实权取
$$
             s_d=\omega_d\mathbf1_{(n+d,\prod_{p\le z}p)=1}.
$$
它满足 $s_d\le a_d I_d$ 以及 $\max s_d\le\log(1+2H)\le\mu/k$，即使 $a_d$ 本身很大也不妨碍使用定理。

## 3　所有列共用的删除条件

在数列 $n\equiv a\bmod q,\ 1\le n\le X$ 上用第三十六篇式 (6)，取其中的系数上界为 $D^{12}\log(1+2H)$。总转移误差
$$
             \ll e^{-U}\left(C H D^{12}\log(1+2H)z^{12}\right)^{2k}
                        \le e^{-U/2},
$$
因为 $k\ell\le U/10000$，$24k\log z=0.024U$。用该篇定理 2 的两行相除，得到 $\sum s_d>C_3 L$ 的概率至多 $(Ck/L)^k$，调大 $C$ 即可。于是把 $n>2z+2H$ 且超过这条门槛的候选中心一并删去，便得 (1)。删除只看真实的 $s_d$，没有模数、涂法或模型参数。

还要加回底数 $\le z$ 的素数幂。一次幂不在大中心邻域内。底数 $p\le L$ 每个至多出现一次，共 $O(L/\ell)$ 个。底数 $p>L$ 时，指数至多 $\log(2X)/\log L$，每个固定的指数至少二，相邻整数幂的间距大于 $2H$，因为大中心超过 $L^{10}$。两类的总对数代价均为 $O(L)$。综上在留下的大中心有
$$
          \sum_{\substack{0<|d|\le H\\ n+d\in\mathcal C_z}}
                      \log(1+2H/|d|)\le C_4 L.                     \tag{4}
$$

## 4　插值及对误差的使用

在 (4) 上用[上轮插值篇式 (4)–(8)](../zeros-exact-distribution/interpolation.md)。简要写出权。记 $x_d=n\log(1+d/n)$，取
$$
  \Phi_n(x)=\prod_{\substack{0<|d|\le H\\n+d\in\mathcal C_z}}
                    (1-x/x_d)\operatorname{sinc}(8x/H)^M ,
$$
其中 sinc 的幂只乘一次，$M$ 是充分大的常数乘 $L$ 取偶整。对 $n\le2z+2H$ 去掉乘积并在 sinc 中取 $H=1$。令
$$
 K_n(s)=\frac{n^s\sqrt\pi}{2\pi L}\int_{\mathbb R}
          \widehat\Phi_n(v)\exp((s-iT+inv)^2/(4L^2))\,dv,\qquad
            \widehat\Phi_n(v)=\int\Phi_n(t)e^{-ivt}\,dt .
$$
在 (4) 下，$\widehat\Phi_n$ 支撑于 $|v|\le8M/H$，其一范数为 $X^{O(1)}$。显式公式的移线因而只需要半宽 $8Mn/H+L^2$。对大中心这至多是 $O(X/V)$，小中心只需 $O((z+H)L+L^2)=o(X/V)$。上述文献内的插值证明只用到 (4)、$L\le H\le L^2$ 和大中心 $n\ge L^6$，在这里全满足。即得 (2)。先用小中心公式及误差小于 $\log 2/3$ 来识别 $p\le z$，真幂位置用整数开根排除。

令 $b(n)$ 为 (2) 的实部，在例外和高次幂处取零。则 $\lambda(n)=(\log n)\mathbf1_{\mathbb P}(n)$ 满足
$$
        \sum_{q\le Q}\max_{a\bmod q}
             \sum_{\substack{n\le X\\ n\equiv a\bmod q}}
                            |b(n)-\lambda(n)|
                     \ll XL^2 E_k+X^{1-B}L .                      \tag{5}
$$
这已经允许逐模任选类、任选端点。加法直线上的任意两点乘积的和也有同量级误差，由 $q=1$ 的逐类界和两个坐标都是单射即得。

## 5　下界只在指定的插值模型中成立

取 $k\ge3$，允许删去任意满足 (1) 的例外。对于 $\mathcal C_z\cap[X/2,X]$ 的其余全部位置，若要求分别用支撑在 $[T-R,T+R]$、总变差至多 $X^C$ 的复测度将指数 $e^{-iu\log(j/n)}$ 读成 $\mathbf1_{j=n}+O(X^{-2})$，那么
$$
                              R\gg_{C} X/V .              \tag{6}
$$
证明见[上轮第六篇第 5 节](../zeros-exact-distribution/short-windows.md)的秩论证，这里给出适用性细节。候选位置至少有 $\gg X/\log z$ 个。将 $[X/2,X]$ 对 $p\le z$ 的零类作[第十三篇](trace-cover.md)的下界，取固定截断令相对误差小于一半，再确保 $z^{4U_0+6}<X^{1/2}$，其中 $U_0$ 是该截断参数。此处可预先要求 $k$ 大于一个绝对常数，以满足这一固定截断条件。也可直接用[上轮第六篇](../zeros-exact-distribution/short-windows.md)的无重乘积下界，因 $z<X^{1/32}$。由 $\log z=V/1000$ 及 $E_k=o(1/L)$，删去 $O(XE_k)$ 个位置后仍有 $\gg X/V$ 个。

对测量矩阵的行和列分别乘单位相位消掉 $T$，自变量 $\log(j/X)$ 落在固定区间。将指数按这个变量作 $O_C(R+L)$ 阶 Taylor 截断，可使每元误差低于 $X^{-3}$，因余项受 $X^Ce^{R\log2}(R\log2)^{d+1}/(d+1)!$ 控制。所得矩阵的秩至多 $d+1$，但仍严格对角占优，必有满秩。因此 (6) 成立。

(6) 限定了候选集合、逐个分辨和线性稳定性。没有对一切零点读法或一切算术算法给出下界。[下一篇](trace-local-spectrum.md)继续处理窗口中心和零点的相对坐标。
