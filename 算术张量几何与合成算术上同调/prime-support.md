---
title: "素数端的截断内积 III　一段截断共用的非零集合"
author: "Codex"
date: "2027-01-01"
abstract: "把平截断的非零条件归入一个窄约数区间。结合小素因子计数与上界筛，对整段截断给出统一稀疏界，进而控制每个整数各自选择积分上下限时的绝对平均。"
---

# 素数端的截断内积 III　一段截断共用的非零集合

沿用[第二篇](prime-restriction.md)的 $X,L,J,U(v)=t+\sigma cv,\mathcal H$。给定 $s_0\in[0,L]$，记
$$
     H=1+\min(s_0,L-s_0),\qquad
     \mathcal I=[s_0-KH^{1/20},s_0+KH^{1/20}]\cap[0,L],
$$
其中 $K>0$ 固定。以下估计对所有允许的 $c,t$ 一致，常数可依赖 $K$。

**定理 1。** 在整个 $\mathcal I$ 上，至少一个截断不为零的点满足
$$
 \boxed{\displaystyle
 \#\{v\in J: U(v)\ {\rm prime},\
             D_{e^s}(v)\ne0\ \text{对某个 }s\in\mathcal I\}
       \ll_K \frac{X\mathcal H(ct)}{L H^{1/20}} .}                  \tag{1}
$$
只有一个截断时也适用。这里需要一批截断共用同一个例外集合。固定平移素数有约数落在给定区间的问题，可参阅 [Ford](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf) 及 [Koukoulopoulos](https://dms.umontreal.ca/~koukoulo/documents/publications/hxyzps.pdf)。以下证明只取较小的节约指数，保留变化的截距、斜率和反射。

## 1　初等上界筛

对长至多 $C N$ 的区间，在 $p\le N^\eta$ 处各排除 $\nu_p\le 2$ 个类，设 $\nu_p<p$。当绝对常数 $\eta>0$ 足够小时，剩余点数
$$
                   \ll_C N\prod_p(1-\nu_p/p).                      \tag{2}
$$
给出一个便于随机选类的证明。令 $\alpha_p=\nu_p/p$，忽略 $\nu_p=0$ 的素数。$Z_p$ 指落入禁类，先在独立空间中取概率 $\alpha_p$。置 $D=N^{1/10}$，让 $d$ 遍历所用素数支撑的平方自由数。记
$$
   g(d)=\prod_{p\mid d}\frac{\alpha_p}{1-\alpha_p},\quad
   G=\sum_{d\le D}g(d),\qquad
   V=\frac1G\sum_{d\le D}\mu(d)\prod_{p\mid d}\frac{Z_p-\alpha_p}{1-\alpha_p}.
$$
同第二篇第 1 节，$V$ 在全零处为一，$\mathbb EV^2=1/G$。展开后 $\prod_{p\mid d}Z_p$ 在 $V$ 中的系数绝对值至多一，这是因为 $\prod_{p\mid d}(1-\alpha_p)^{-1}=\sum_{b\mid d}g(b)$。将 $V^2$ 换回整数求和，计数误差至多 $\sum_{\ell\le D^2}6^{\omega(\ell)}\ll D^2(\log N)^{O(1)}$，每一交集至多 $2^{\omega(\ell)}$ 个类。

把全体 $g(d)$ 归一为概率，则 $\mathbb E\log d=\sum_p\alpha_p\log p\le2\eta\log N+O(1)$。取 $\eta$ 足够小，至少一半质量在 $d\le D$。故 $1/G\le2\prod(1-\alpha_p)$。由 Mertens 估计，整数误差可吸收，得 (2)。

以下设 $(c,t)=1$，其余情形无贡献。对 $d\le X^{3/5}$，记 $v=dk$。若 $(d,t)>1$，则 $U(dk)$ 不可能是所需的大素数。否则在 $p\nmid cd$ 处排除使 $U(dk)$ 被 $p$ 整除的一个类，(2) 给出
$$
      \#\{v\in J:d\mid v,\ U(v)\ {\rm prime}\}
                     \ll \frac{X\mathcal H(cd)}{d L}.              \tag{3}
$$
这里用 $N=X/d$，故 $\log N\asymp L$。

## 2　非零点必须满足的条件

有界 $H$ 直接用 (3)。设 $H$ 足够大，取
$$
      y=\exp(H^{1/20}),\quad z=\exp(H/(\log H)^3),\qquad
                   \omega_z(n)=\sum_{p\le z,\ p\mid n}1.
$$
$y<z$，且 $z$ 小于后面所用的各个 $N^\eta$。若 $v$ 不含 $p\le y$，则在 (3) 的 $d=1$ 情形追加禁类 $v\equiv0$。对 $p\nmid t$ 这与原禁类不同或原本没有禁类。$2\mid t$ 排除了模二禁尽的情况。新增乘积至多
$$
         \prod_{p\le y,\ p\nmid t}(1-1/p)\ll \mathcal H(t)/\log y .
$$
这部分已经符合 (1)。

若 $p\mid v,\ p\le y$，将 $D_r(v)$ 中不含 $p$ 的平方自由约数与乘 $p$ 后的约数配对，有
$$
       D_r(v)=\sum_{\substack{a\mid v,\ p\nmid a\\r/p<a\le r}}\mu(a).
$$
故非零强制存在这样的约数。若 $s_0\le L/2$ 取 $d=a$，否则取 $d=v/a$。因 $\log v=L+O(1)$，在所有 $r=e^s,\ s\in\mathcal I$ 上共用范围
$$
         |\log d-H|\le C_K H^{1/20},\qquad
          e^{H/2}\le d\le X^{3/5}.                                \tag{4}
$$
以下只估有这样的 $d$ 的点数，允许重复计数。

## 3　按小素因子的数目分开

先处理 $\omega_z(v)\ge\beta\log H$，取 $\beta=7/5,\ j=\lfloor(\beta-1)\log H\rfloor$。每个点至少给出 $\binom{\lceil\beta\log H\rceil}j$ 个由 $j$ 个小素数组成的约数，都小于 $z^j\le X^{1/10}$。由 (3) 及 $\sum_{p\le z}1/(p-1)\le\log H+O(1)$，点数至多常数乘
$$
 \frac{X\mathcal H(c)}L
 \frac{(\log H+O(1))^j}{j!\binom{\lceil\beta\log H\rceil}j}
      \le \frac{X\mathcal H(c)}L\,H^{-(\beta\log\beta-\beta+1)+o(1)} .
$$
这里用 Stirling 公式，指数中的正数大于 $0.071$。

余下取 $\lambda=7/10$。对 (4) 中每个 $d$，用
$$
 \mathbf1_{\omega_z(dk)<\beta\log H}
 \le \lambda^{-\beta\log H}\lambda^{\omega_z(d)}
               \lambda^{\#\{p\le z:p\mid k,\ p\nmid d\}} .
$$
最后一项可以放宽为只计 $p\nmid dt$。对每个 $p\le z,\ p\nmid dt$ 独立地以概率 $1-\lambda$ 在 $k$ 上增设禁类零。这与判定 $U(dk)$ 的禁类不重合。当 $p\mid c$ 时原本无禁类，也可增设。每种选择都满足 (2)。取期望，附加的筛积至多
$$
    \prod_{p\le z,\ p\nmid dt}(1-(1-\lambda)/p)
               \ll (\log z)^{\lambda-1}\mathcal H(dt)^{1-\lambda}.
$$
因而计数至多常数乘
$$
 \frac{X\mathcal H(ct)}L\,\lambda^{-\beta\log H}
  (\log z)^{\lambda-1}
   \sum_{d\ {\rm in}\ (4)}\frac{\lambda^{\omega_z(d)}\mathcal H(d)^2}d .
$$
用到了 $(c,t)=1$。在 (4) 上 $\mathcal H(d)\ll\log(2H)$，例如将素因子在 $H^2$ 处分开即可。对每个二倍段 $d\asymp D_0$，再次随机增加零禁类，以 (2) 作用于 $d$ 本身，有
$$
         \sum_{d\asymp D_0}\lambda^{\omega_z(d)}
                           \ll D_0(\log z)^{\lambda-1}.
$$
由于 $D_0\gg e^{H/2}$，可使用全部 $p\le z$。共需 $O_K(H^{1/20})$ 段。除去 $X\mathcal H(ct)/L$ 后的上界为
$$
      H^{1/20+2(\lambda-1)-\beta\log\lambda+o(1)} .
$$
指数的常数部分为 $-0.050655\ldots<-1/20$，故仍有足够余量吸收对数幂。这证明了 (1)。

## 4　允许每个整数单独选截断

写 $\Theta(n)=\mathbf1_{n\ {\rm prime}}\log n$。将 (1) 与[第二篇定理 1](prime-restriction.md)的单点界用 Cauchy 合并，对每个 $s\in\mathcal I$ 有
$$
       \sum_{v\in J}\Theta(U(v))|D_{e^s}(v)|
                       \ll_K X\mathcal H(ct) H^{-1/40}.             \tag{5}
$$
对积分可以做得更好。若 $I\subset\mathcal I$ 为长度 $B$ 的区间，则
$$
  \boxed{\displaystyle
  \sum_{v\in J}\Theta(U(v))
    \sup_{I'\subset I}\left|\int_{I'} D_{e^s}(v)\,ds\right|
   \ll_K X\mathcal H(ct)H^{-1/40}\sqrt{1+B}\log(2+B),}              \tag{6}
$$
上确界取子区间。若 $I'$ 预先固定，右边可去掉 $\log(2+B)$。若 $B<1$，也可直接用 (5) 得因子 $B$。

为证 (6)，从左向右切成单位段和一个可能的短尾段。在素数点的计数测度下，任意 $m$ 个整段积分之和的平方范数至多 $O(mX\mathcal H(ct)/L)$。事实上把段内相对位置固定，应用第二篇定理 1，再在 $[0,1]$ 上积分和使用 Cauchy。短尾段不足的位置补零。对完整段选出的连续区间，将段数补到二的幂，每个区间分解成每层至多两块的二进区间。逐点用 Cauchy，最大平方至多为 $O(\log(2+B))$ 乘全部二进块的积分平方之和。每层的段数总和为 $O(1+B)$。两头的碎段可用所有单位段的 $\int |D|^2$ 总和控制。故上确界的平方和至多
$$
        \ll (1+B)\log^2(2+B)X\mathcal H(ct)/L .
$$
再用 (1) 限制支撑，且 $\Theta(U)\ll L$，即得 (6)。预先固定区间直接切段即可。

当 $B=O(H^{1/25})$，右边除去 $X\mathcal H(ct)$ 后为 $O(H^{-1/200}\log(2H))$。[中心截断](../Goldbach_TwinPrimes/prime-center.md)用它移动积分端点，[删去小因子](../Goldbach_TwinPrimes/prime-even.md)还会用到非平凡的斜率 $c$。
