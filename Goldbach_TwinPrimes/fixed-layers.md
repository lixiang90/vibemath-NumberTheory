---
title: "加法约束下的约数反射 LXIX　固定次数下的正比例下界与短目标区间"
author: "Codex"
date: "2026-12-29"
abstract: "在任意幂长的目标区间中，独立证明除去任意对数幂比例的例外后，每个固定奇数层的含大素因子配对有正比例质量。给出可积分的下界及整层渐近式的区间长度。"
---

# 加法约束下的约数反射 LXIX　固定次数下的正比例下界与短目标区间

本篇先固定次数 $r$，同时固定奇数层 $k$。一端是真素数，另一端要求有 $k$ 个不同素因子，最大的超过平方根。证明没有使用 EH、原始素数对数目或平移乘性函数猜想。结论在每个足够长的平移区间内都成立，允许少量例外。它不能指定哪一个偶数不在例外中。

## 1　给固定层的结论

固定常数 $0<c<C$，$L=\log X,\ \ell=\log L$。平移 $h$ 是非零偶数，$|h|\le 2CX$。取 $\sigma=\pm1$，$m=h+\sigma n$。区间 $I$ 满足
$$
      H=|I|\ge cX,\qquad n\in I\ \Longrightarrow\ n,m\in[cX,CX].
$$
写 $J=\log n$，$\lambda(v)$ 在素数处取 $\log v$，其余处为零。取固定奇数 $k\ge3$ 以及固定整数 $r\ge k$。在单纯形 $\Delta_k=\{x_i\ge0,\ \sum x_i=1\}$ 用前 $k-1$ 个坐标的体积元。设
$$
   w_{r,k}(x)=\frac{2}{(r-2) k!}
       \sum_{\substack{j_i\ge1\\ \sum_i j_i=r}}
          \frac{r!}{j_1!\cdots j_k!}\prod_{i=1}^k x_i^{j_i-1}.
$$
按[第六十一篇](cycle-cover.md)，这正是抽样覆盖权对应的密度。把前 $k$ 抽已覆盖的事件单独取出，得到 $w_{r,k}\ge 2/(r-2)$。定义
$$
 \begin{aligned}
    Y_{r,k}^{>}(h)&=\sum_{\substack{n\in I\\P^+(n)>\sqrt n}}
                                   \lambda(m)W_{r,k}(n),\\
    Y_{r,k}(h;d)&=\sum_{\substack{n\in I,\ \mu^2(n)=1,\ \omega(n)=k\\
                      P^+(n)>\sqrt n,\ P^-(n)\le n^d}}
                                   \lambda(m)W_{r,k}(n),\\
    B_{r,k}(d)&=\int_{\substack{x\in\Delta_k,\ \max x_i>1/2\\
                                  \min x_i\le d}}w_{r,k}(x)\,dx .
 \end{aligned}
$$
这里 $P^-,P^+$ 为最小、最大素因子。$\mathfrak S(h)$ 是[第六十三篇](repeated-mass.md)的奇异级数。

**定理 1。** 固定 $2/3<\nu<\theta<1$ 和 $A>0$。在**任意给定位置**、长度为 $Y$ 的目标区间 $\mathcal H$ 中，令
$$
           \exp(L^\theta)\le Y\le X,\qquad d=\frac{\log Y}L .
$$
除去 $O_{A,r,k,c,C,\nu,\theta}(YL^{-A})$ 个 $h$，其余允许的 $h$ 对两种方向及所有上述 $I$ 同时有
$$
      \boxed{\displaystyle
        \frac{Y_{r,k}(h;d)}{H\mathfrak S(h)}
                    =B_{r,k}(d)+O_{r,k,c,C,\nu,\theta,A}(L^{\nu-1}).}
 \tag{1}
$$
例外集按所选 $\mathcal H$ 计。由于 $Y_{r,k}^{>}\ge Y_{r,k}(h;d)$ 且
$$
      B_{r,k}(d)\ \ge\
       \frac{2k}{(r-2)(k-1)!}
       \left\{2^{1-k}-\big(1/2-(k-1)d\big)_+^{k-1}\right\},
 \tag{2}
$$
在 $Y\ge X^\epsilon$ 时得到 $Y_{r,k}^{>}\gg_{\epsilon,r,k} H\mathfrak S(h)$。在更短的给定范围内下界仍为常数乘 $dH\mathfrak S(h)$，因为 $L^{\nu-1}=o(d)$。式 (2) 是一个体积之差。指定唯一的大坐标，其余坐标之和小于 $1/2$，再减去它们每个都大于 $d$ 的体积即可。

当 $Y\ge X^{1/(2(k-1))}$ 时，整层有
$$
        Y_{r,k}^{>}(h)=H\mathfrak S(h)
                              \left(B_{r,k}(1)+O(L^{\nu-1})\right).
 \tag{3}
$$
这是因为小坐标中最小者至多为 $1/(2(k-1))$，而重复因子的代价见第 2 节。只要求在分解中出现一个大于平方根的素数幂，也有 (3)。

例如 $r=k=3$ 时 $w_{3,3}=2$，故
$$
           B_{3,3}(d)=\tfrac34\big(1-(1-4d)_+^2\big).
$$
取 $Y=X^{1/100}$，得到的三层归一化下界为 $0.0588-o(1)$。若 $r=k=5$，则在 $Y\ge X^{1/8}$ 时整层常数为 $5/576$。这里的次数在 $X$ 增大之前已经选定。

## 2　对每个目标都适用的边界估计

由[第五十八篇式 (1)](https://lixiang90.github.io/vibemath-NumberTheory/Goldbach_TwinPrimes/articles/factor-law.html)，
$$
 W_{r,k}(n)=J^{1-k}\!\!\sum_{\substack{v_1\cdots v_k=n\\v_i\ge2}}
       w_{r,k}\left(\frac{\log v_1}J,\ldots,\frac{\log v_k}J\right)
                                      \prod_i\Lambda(v_i).
 \tag{4}
$$
以下均可用 $\|w_{r,k}\|_\infty\ll_{r,k}1$。若 $P^+(n)>\sqrt n$，该素数在每份有贡献的有序分解中都单独出现。记它为 $p$，其余 $k-1$ 个因子的积为 $b\le\sqrt{CX}$。有一致上界
$$
 \sum_{\substack{p\ {\rm prime},\ bp\in I\\p>\sqrt{bp}}}
                  (\log p)\lambda(h+\sigma bp)
       \ll_{c,C}\frac X b\,\mathfrak S(h)
                        \prod_{\substack{s\mid b\\s>2,\ s\ {\rm prime}}}
                                      \left(1+\frac1{s-2}\right).
 \tag{5}
$$
若 $(h,b)>1$ 则 $m$ 不可能为素数。其余情况在 $p$ 的区间内同时筛 $p,h+\sigma bp$ 到 $X^{1/100}$，每个素数处有两个禁类，整除 $bh$ 时变成一个。二处因 $h$ 偶且 $(b,h)=1$ 只有一个禁类。按[第六十二篇第 4 节](large-share.md)的分组上界筛，乘积给 $L^{-2}$、$\mathfrak S(h)$ 及 (5) 的局部因子，筛余项 $O(X^{12/100}L)$。乘回两项对数即可。这里 $X/b\gg\sqrt X$。

右端额外乘积至多 $2^{k-1}$。对每个小坐标使用
$$
 \sum_{e^u<v\le e^{u+s}}\frac{\Lambda(v)}v\ll 1+s\quad(u,s\ge0),
 \qquad
 \sum_{p,j\ge2}\frac{\log p}{p^j}
       +\sum_p\frac{(\log p)^2}{p^2}\ll1 ,
$$
第一项双和的幂次下限只约束 $j$。由 (4)、(5)，某一小坐标落在指定宽 $\delta$ 的对数比例区间内时，所付至多
$$
             O_{r,k}\big(X\mathfrak S(h)(\delta+1/L)\big).
 \tag{6}
$$
这里 $J=L+O(1)$。大坐标靠近 $1/2$ 时，固定除一个以外的其余小坐标，用它们的和作限制，也得 (6)。任一小因子为高次幂，或两个位置为同一素数时，所付至多 $O_{r,k}(X\mathfrak S(h)/L)$。若用大素数幂条件额外收进某个 $v_i=p^a>\sqrt n,\ a\ge2$，则有平方因子 $b_0^2\mid n$，$b_0\gg X^{1/6}$。这类整数个数 $\ll X^{5/6}$，用 $W_{r,k}\le2J/(r-2)$ 即可。全部估计均逐目标成立。

## 3　单个乘积盒的短区间平均

在每个素数变量上取固定区间 $\mathcal P_i=(M_i,M_i']$，$M_i'\le2M_i$，
$$
     M_i\ge e^{L^\nu},\qquad \prod M_i\asymp X,\qquad
        \text{至少一个 }M_i\le Ye^{-\ell^2}.
$$
令 $n=p_1\cdots p_k$，$a(\boldsymbol p)=\prod\log p_i$，允许重复。只对整个盒都满足 $h+\sigma n\in[cX, CX]$ 的目标要求下式。给定任意固定 $E,A>0$，除 $O_A(YL^{-A})$ 个目标，有
$$
 \sum_{\boldsymbol p} a(\boldsymbol p)\lambda(h+\sigma n)
     =\mathfrak S(h)\sum_{\boldsymbol p}a(\boldsymbol p)+O_E(XL^{-E}).
 \tag{7}
$$
隐常数也可依赖固定的层数和区间常数。证明允许同时对任意预定的 $L^{O(1)}$ 个盒子作此比较，只需提高各步所求精度。

把满足上界的变量作[第六十八篇](short-frequency.md)式 (1) 的 $p$。其他变量合成系数 $c_b$，由唯一分解 $|c_b|\le(k-1)! (2L)^{k-1}$。取
$$
        G(\alpha)=\sum_{cX/2\le m\le 2CX}\lambda(m)e(m\alpha).
$$
左端为 $G(\alpha)S(-\sigma\alpha)e(-h\alpha)$ 的全圆积分。由该篇式 (5) 及 Chebyshev 不等式，次弧满足所求结论。

主弧上 $\alpha=a/q+\beta,\ q\le L^B,\ |\beta|\le L^{B'}/X$。据 Siegel–Walfisz 定理和分部求和，
$$
      G(\alpha)=\frac{\mu(q)}{\varphi(q)}
             \int_{cX/2}^{2CX}e(\beta v)\,dv+O_F(XL^{-F}),
$$
$F$ 可在 $B,B'$ 后任意取大。先对 $a$ 求和得到 Ramanujan 和 $c_q(h+\sigma n)$。对盒中每一个 $n$，$\beta$ 积分给 $1+O_c(L^{-B'})$，因为 $h+\sigma n$ 距积分区间的端点均 $\gg X$，直接用正弦积分尾界。取 $B'$ 远大于 $B,E,k$ 可覆盖全部损失。

每个 $p_i$ 都与 $q$ 互素。只把其中一个 $p_i$ 按可逆类再用一次 Siegel–Walfisz 定理即可。此处 $\log M_i\ge L^\nu$，所以 $q$ 是 $\log M_i$ 的固定幂以内，任意 $L^{-F}$ 的相对尺度可由提高该定理的精度支付。对任意可逆 $u$，
$$
       \frac1{\varphi(q)}\sum_{x\bmod q}^* c_q(h+ux)
                          =\frac{\mu(q)c_q(h)}{\varphi(q)}.
$$
故总因子为 $\sum_{q\le L^B}\mu(q)^2c_q(h)/\varphi(q)^2$。以下说明补齐无穷和的代价。

## 4　短目标区间内补齐奇异级数

设 $R=L^B$。用平方自由 $q$ 上 $|c_q(h)|\le(q,h)$，再以 $(q,h)=\sum_{v\mid(q,h)}\varphi(v)$ 展开。利用 $\varphi(vj)\ge\varphi(v)\varphi(j)$，有
$$
 \sum_{q>R}\frac{\mu(q)^2|c_q(h)|}{\varphi(q)^2}
   \ll R^{-1/4}\sum_{\substack{v\mid h\\ \mu^2(v)=1}}
                        \frac{v^{1/4}}{\varphi(v)} .
 \tag{8}
$$
因为 $\sum j^{1/4}/\varphi(j)^2$ 收敛。对 $v\le Y$，每个倍数在 $\mathcal H$ 中按 $O(Y/v)$ 次计，故 (8) 右侧内和的区间平均为 $O(1)$。对 $v>Y$ 和 $h\ne0$，逐个目标有
$$
  \sum_{\substack{v\mid h,\ v>Y\\\mu^2(v)=1}}
                    \frac{v^{1/4}}{\varphi(v)}
  \le Y^{-1/4}\prod_{p\mid h}
                   \left(1+\frac{\sqrt p}{p-1}\right)
  \ll Y^{-1/4}\exp(O(\sqrt L))=o(1).
$$
最后用 $\omega(h)\ll L$，第 $j$ 个不同素因子至少为 $j+1$。所以取 $B$ 充分大后，除任意指定的对数负幂比例外，补齐误差小于 $L^{-E-2k}$。Euler 乘积给出 $\mathfrak S(h)$。这就证明了 (7)，主弧中的 $B$ 可预先同时满足本节及次弧要求。

## 5　回到全部有序分解

记 $\delta=L^{\nu-1}$。依 (6)，可先略去最小坐标 $\le 2\delta$ 的部分及距 $d$ 或 $1/2$ 分界在 $2\delta$ 以内的相关坐标，代价 $O(\delta X\mathfrak S(h))$。也可以允许重复素数，误差见第 2 节。其余有贡献的元组有一个 $p_i\le Ye^{-\ell^2}$，每个 $p_i\ge e^{L^\nu}$，都留有余量。

将每个 $[e^{L^\nu},2CX]$ 按公比 $1+L^{-3}$ 划分。至多有 $O_k(L^{4k})$ 个盒。由 (7) 同时比较所有盒，选 $E>5k+10$。在各盒上 $J^{1-k}w_{r,k}$ 的变化至多 $O_{r,k}(L^{1-k}L^{-3})$，可以用上、下确界夹逼，依靠非负性。$I$ 的端点可随 $h$ 变动。内外逼近间所差的盒只落在宽 $O_k(XL^{-3})$ 的端部或上述分界附近。端部可将 (7) 的可用范围从 $[cX,CX]$ 放宽至 $[3cX/4,3CX/2]$，仍有到大积分端点的余量。故所有夹逼都使用同一组例外集。

最后每个素数区间的对数权和可由素数定理以区间长度代替，按 $M_i$ 计的相对误差小于任意 $L^{-F}$。连续主项的变量代换是
$$
        t=\prod v_i,\qquad x_i=\frac{\log v_i}{\log t},\qquad
                  dv_1\cdots dv_k=(\log t)^{k-1}\,dt\,dx.
$$
Jacobian 恰好抵消 (4) 的 $J^{1-k}$。因此端部代价为 $O_k(XL^{-3}\mathfrak S(h))$，单纯形边缘及所删除分界邻域的体积为 $O_k(\delta)$，主积分为 $H\mathfrak S(h)B_{r,k}(d)$。这证明 (1) 及 (3)。

## 6　结论能到哪一处

对于哥德巴赫，任意长为 $X^\epsilon$ 的目标段中，几乎所有偶数都取得固定层下界。对孪生素数方向，同样可在 $1\le h\le X^\epsilon$ 检验几乎所有偶差。区间可以再短到上述次幂指数尺度，主项相应减小。即使在最短允许区间里，例外数上界仍趋于无穷，完全容许差二始终例外。本文证明固定次数的正比例下界时保留了目标平均。去掉这个平均仍是独立问题。
