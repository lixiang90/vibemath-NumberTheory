---
title: "素数端的截断内积 IV　对数权的增量和小素因子"
author: "Codex"
date: "2027-01-01"
abstract: "利用加权 Plancherel 估计与一维上界筛，在素数伙伴条件下处理整个内部截断区间。控制一次差分、小素因子及不同素因子个数的指数矩，给出常数对截距的一致性。"
---

# 素数端的截断内积 IV　对数权的增量和小素因子

当截断带一个对数时，可以直接在小素因子上研究连续差分。这样能处理宽于[第三篇](prime-support.md)的窗口，还能对含小素因子的全部项取绝对值。代价是要把截断的对数位置限制在开区间内部。

本篇借鉴 Muhamad Wakid 的 [Signed Composite Correlations and the Parity Problem in Binary Goldbach，第 2 节](https://hexagonmath.org/pdf/2612.07344v1#page=5)中按小素因子分组和加权 Plancherel 的方法。该稿研究二元哥德巴赫的合数相关，已有中心权的绝对尾界。这里固定一端为素数，直接对另一端的剩余因子施上界筛，处理双向平移、反射、任意内部截断和一次差分。下面单独证明所用的版本，不以该稿的二元相关结论为前提。

## 1　统一估计

取 $w$ 遍历 $[x/2,5x/2]$ 内任一区间，$u=t\pm w$ 同在该范围，$t$ 为非零偶数，$|t|\le5x$。置 $L=\log(4x),\ \Theta(u)=\mathbf1_{u\ {\rm prime}}\log u$，
$$
    B_s(w)=\sum_{d\mid w}\mu(d)(s-\log d)_+,\qquad
    \mathcal M(F)=\frac1{x\mathcal H(t)}
       \sum_w\Theta(u)R^{\omega(w)}F(w),\qquad
    \mathcal H(t)=\prod_{p\mid t}(1-1/p)^{-1}.
$$
本篇下标 $s$ 表示截断的自然对数。记 $P^-(w)$ 为最小素因子，$\omega(w)$ 计不同素因子。固定
$$
     0<\epsilon<1/2,\qquad 1\le R<3/(2\sqrt2),\qquad
            \gamma=\sqrt2 R,\quad \alpha=3/2-\gamma>0 .
$$

**定理 1。** 若 $s,s'\in[\epsilon L,(1-\epsilon)L]$，则对 $1\le b\le L$ 一致有
$$
 \begin{aligned}
  \mathcal M(|B_s|)&\ll 1,\\
  \mathcal M(\mathbf1_{P^-(w)\le e^b}|B_s|)
                                      &\ll (b/L)^\alpha,\\
  \mathcal M(|B_{s'}-B_s|)
                          &\ll ((1+|s'-s|)/L)^\alpha.              \tag{1}
 \end{aligned}
$$
每式都可以在绝对值中把各自的 $s,s'$ 改动至多一个固定常数 $K$，允许逐点选择。常数可依赖 $\epsilon,R,K$。最后一式在 $s=s'$ 时也能控制两次不同的微调。

## 2　分出小素因子

固定 $0<\kappa<\epsilon/100$，令 $q_i=2^i q_0,\ Z_i=L/q_i,\ z_i=e^{Z_i},\ y_i=e^{Z_i/2}$。其中 $q_0$ 充分大，只依赖 $\epsilon,\kappa$ 和[第三篇上界筛 (2)](prime-support.md)的常数。停在第一个 $q_J\ge 10^4\kappa^{-1}\log L$。

若 $w$ 中 $p\le z_J$ 的不同素因子之积大于 $x^\kappa$，先丢到误差项里。这样的点数至多
$$
 \ll x^{1-\kappa/Z_J}\prod_{p\le z_J}(1+p^{-1+1/Z_J})
                            \ll x L^{-9000}.
$$
这是把上述乘积的 $1/Z_J$ 次幂展开成非负约数和再计数，使用 $\sum_{p\le e^Z}(p^{1/Z}-1)/p=O(1)$。因 $|B_s|\ll L\tau(w)$、$R^{\omega(w)}\le\tau(w)$，由 Cauchy 及 $\sum_{w\le4x}\tau(w)^4\ll xL^{15}$，其影响为 $O(L^{-100})$。

对剩余各点，若 $p\le y_0$ 部分的不同素因子之积不超过 $x^\kappa$，取该积为 $a$，使用 $i=0$。否则从小到大乘入不同素因子，第一次超过 $x^\kappa$ 即停，所得为 $a$。最后一个素因子属于某个 $(y_i,z_i],\ i\ge1$。写 $Z=Z_i,\ z=z_i,\ y=y_i,\ q=q_i$，则
$$
 \operatorname{rad}(w)=a m,\quad (a,m)=1,\quad
 a\le x^{2\kappa},\quad p\mid a\Rightarrow p\le z,\quad
 p\mid m\Rightarrow p>y,\quad \omega(m)\le2q.                      \tag{2}
$$
这里 $\operatorname{rad}$ 表示不同素因子的乘积。$i>0$ 时还要求 $a>x^\kappa$。平方因子不改变 Möbius 约数和。

令 $G_a(v)=\sum_{d\mid a}\mu(d)(v-\log d)_+$。则
$$
                  B_s(w)=\sum_{j\mid m}\mu(j)G_a(s-\log j).         \tag{3}
$$
若 $\omega(a)\ge2$，常数和一次项抵消，$G_a$ 支撑在 $[0,\log a]$。所以实际需要的 $j$ 均在 $[x^{\epsilon/2},x^{1-\epsilon/2}]$ 内，即使允许固定微调也如此。差分时取两个范围的并。

## 3　素数端与余因子的计数

对固定的 $a,j$，写 $w=ajk$。实际入选点上 $(aj,t)=1$，因为 $a,j$ 的素因子均小于 $x/2$。在 $k$ 的区间上要求 $t\pm ajk$ 为素数，并禁止 $p\le y,\ p\nmid a$ 整除 $k$。由 (2) 这些条件必要。第三篇的上界筛给出
$$
 \sum_{k\ {\rm eligible}}\Theta(t\pm ajk)
       \ll \frac{x}{aj}\mathcal H(aj)
                  \frac{\mathcal H(at)}Z
       \ll_\epsilon \frac{x\mathcal H(t)}{ajZ}\mathcal H(a)^2 .      \tag{4}
$$
确实 $x/(aj)\ge x^{\epsilon/3}$，可筛到 $y$ 以上。素数条件提供 $\mathcal H(aj)/L$，对 $p\le y,\ p\nmid at$ 的另一禁类再给出 $\mathcal H(at)/Z$。若 $2\mid t$，模二不出现两种不同的禁类。因 $j$ 的素因子均大于 $y$，$\mathcal H(j)\ll1$。当 $a=1$ 或素数时，下面直接取 $j=1$ 计数，(4) 仍适用。

若 $\omega(a)\ge2$，取 $G=G_a$ 或 $G_a(\,\cdot+s'-s)-G_a$。对任一所需中心 $s$，
$$
      \sum_{\substack{j\ {\rm in\ range}\\P^-(j)>y}}
       \frac{\sup_{|v|\le K}|G(s-\log j+v)|}{j}
                   \ll_{\epsilon,K} Z^{-1}(\|G\|_1+\|G'\|_1).       \tag{5}
$$
将 $s-\log j$ 切成单位段。在每段用上界筛去掉 $p\le y$，得倒数和 $O(1/Z)$。扩大后的单位段上，绝对上确界至多为函数绝对均值加导数绝对积分，扩大段的重叠次数有界。若两次微调不等，用原差分加两个误差，每个误差由局部 $\int |G_a'|$ 控制，故只另需 $Z^{-1}\|G_a'\|_1$。

于是由 (3) 至 (5)，除去归一化后，每个尺度的贡献至多常数乘
$$
      \frac{R^{2q}}{Z^2}
       \sum_{a\ {\rm eligible}}
           \frac{R^{\omega(a)}\mathcal H(a)^2}a
                             (\|G\|_1+\|G'\|_1),                   \tag{6}
$$
允许上述微调误差。$b\le Z/2$ 时若有小素因子，则必有 $P^-(a)\le e^b$。此处已逐个 $j$ 求和，不需要假设不同大素因子的分布独立。

## 4　傅里叶估计

固定 $C_0=20/\kappa$，记
$$
       D(a)=R^{\omega(a)}\mathcal H(a)^2 a^{-1+C_0/Z}
$$
只取平方自由 $a\le x^{2\kappa}$、$\omega(a)\ge2$、所有素因子不超过 $e^Z$。证明
$$
 \begin{aligned}
  \sum_a D(a)(\|G_a\|_1+\|G_a'\|_1)&\ll L^{1/2}Z^{3/2},\\
  \sum_a D(a)\|G_a'\|_1&\ll L^{1/2}Z^\gamma.                        \tag{7}
 \end{aligned}
$$
第一行限制 $P^-(a)\le e^b,\ 1\le b\le Z$ 时可再乘 $(b/Z)^\alpha$。将 $G_a$ 换成步长 $h=|s'-s|$ 的一次差分，则第一行可乘 $\min(1,((1+h)/Z)^\alpha)$。

采用 $\widehat G(t)=\int G(v)e^{-itv}dv$，本节 $t$ 仅表示频率。分布意义下求两次导数可得
$$
        \widehat G_a(t)=-t^{-2}\prod_{p\mid a}(1-p^{-it}) .
$$
导数再乘 $it$，步长为 $h$ 的差分再乘模长至多 $\min(2,h|t|)$ 的因子。先在原变量用支撑长度 $O(L)$ 和 Cauchy，代价 $O(\sqrt L)$。再用 Plancherel，按频带分别控制二次范数。记每个频带上的公共乘子为 $m(t)$。对任意正乘法权 $Y$，该频带的加权二次范数之和由 Cauchy 控制为
$$
 \left(P\int_{\rm band}|m(t)|^2 Q(t)\,dt\right)^{1/2},\quad
 P=\sum_a D(a)/Y(a),\quad
 Q(t)=\sum_a D(a)Y(a)\prod_{p\mid a}|1-p^{-it}|^2.                  \tag{8}
$$
此时可以去掉 $a$ 的大小上限。素数上 $D(p)\ll_{C_0}1/p$，且 $\sum_{p\le e^Z}|D(p)-R/p|\ll_{C_0,R}1$，由 $p^{C_0/Z}-1\ll_{C_0}(\log p)/Z$ 得到。以下分别给出三段估计。

**中频。** $1/(2T)<|t|\le1/T,\ 1\le T\le Z$。在 $p\le e^T$ 取 $Y(p)=T/\log p$，其余取 $1/\sqrt2$。前段两乘积的对数均为 $O(1)$。后段用 $|1-p^{-it}|^2=2-2\cos(t\log p)$ 和
$$
      \sum_{e^T<p\le e^Z}\frac{\cos(t\log p)}p
            =\int_T^Z\cos(tv)\frac{dv}v+O(1)=O(1).
$$
第一步用带经典余项的素数定理分部求和，第二步用 $|t|T\ge1/2$。故 $P,Q(t)\ll(Z/T)^\gamma$。指定 $p\le e^b,\ b\le T$ 至少出现一次，两边各可再乘 $O(b/T)$，因为这些素数的局部增量之和至多此量。

**低频。** $|t|\le1/Z$ 时取 $Y(p)=Z/\log p$。则 $P\ll1$，而 $Q(t)\ll(tZ)^4$，因为局部非恒定项总和 $O((tZ)^2)$ 且需要至少两个素数。指定一个不超过 $e^b$ 的素因子，两边可再乘 $O(b/Z)$。在 $Q$ 中该素因子给 $O((tZ)^2 b/Z)$，还要计入另一素因子。

**高频。** $|t|>1$，取 $Y(p)=1/\sqrt2$。则 $P\ll Z^\gamma$ 且
$$
              Q(t)\ll Z^\gamma(1+\log(2+|t|))^{O_R(1)} .
$$
在 $\log p\le C(1+\log(2+|t|))^3$ 内用 Mertens 界，其上用素数定理余项 $O(u\exp(-c\sqrt{\log u}))$ 分部求和，吸收一次频率因子，余下的余弦积分有界。即便对导数，平方乘子 $|t|^{-2}$ 仍可积。

因此在乘 $\sqrt L$ 之前，低频给 $O(Z^{3/2})$，导数给 $O(Z^{1/2})$。高频两者均给 $O(Z^\gamma)$。中频每个二倍段给 $O(Z^\gamma T^\alpha)$，导数再除以 $T$。对指定小素因子或一次差分，中频再乘 $O(\min(1,b/T))$ 或 $O(\min(1,(1+h)/T))$，低频用 $Z$ 代 $T$。因 $0<\alpha<1$，分段几何求和得到 (7) 及其各变体。对于微调所需的单独导数，$Z^\gamma=Z^{3/2}Z^{-\alpha}$ 已足够。

## 5　求和及单素因子情形

当 $i>0$，$a>x^\kappa$ 允许在 (6) 中换成 $D(a)$ 并付出因子 $\exp(-C_0\kappa\log x/Z)\le e^{-10q}$。$i=0$ 是固定尺度，可在常数中补偿这一因子。故 (7) 给每尺度上界
$$
             \ll R^{2q}e^{-10q}\sqrt q .
$$
对于小素因子和差分分别再乘 $O((bq/L)^\alpha)$ 或 $O(((1+h)q/L)^\alpha)$，超过一时直接使用原界。尺度求和收敛。

若 $a=1$ 或单个素数，只在 $i=0$ 出现，$\tau(m)\le 2^{2q_0}$ 为常数。用 (4) 取 $j=1$。$a=1$ 时 $G_1(v)=v_+$，在所需范围至多 $O(L)$，差分至多 $O_K(1+h)$。若 $a=p$ 则 $0\le G_p\le\log p$，差分至多 $\min(\log p,h+2K)$。总界利用
$$
  \frac1Z\left(L+\sum_{p\le e^Z}\frac{\log p}p\right)\ll 1,\qquad
  \frac1Z\sum_{p\le e^Z}\frac{\min(H,\log p)}p
     \ll \frac HZ(1+\log(Z/H))\quad(1\le H\le Z).
$$
小素因子条件在 $b\le Z/2$ 时排除 $a=1$ 并只留 $p\le e^b$。因此同样得到 (1)。证毕。

## 6　把中心移动到不同素因子之积

在 (1) 中还可把每个固定参数 $s$ 改为 $s-\theta\log l$，其中 $l=w/\operatorname{rad}(w)$，$|\theta|\le1$，两个参数可用不同的 $\theta$。允许同时作前述有界微调。这里的 $\theta$ 固定。

由 $l\operatorname{rad}(l)\mid w$ 和
$$
         \sum_{l\ge1}\frac{l^{1/2}}{l\operatorname{rad}(l)}
            =\prod_p\left(1+\frac1{p(\sqrt p-1)}\right)<\infty
$$
知 $l>L^{1000}$ 的点至多 $O(xL^{-500})$ 个，按第 2 节同样处理。其余 $p\mid l$ 皆小于 $y$，所以 $\operatorname{rad}(l)\mid a$。在 (4) 改写 $w=ajlk'$，要求 $k'$ 避开同一批额外禁类。新的长度仍有固定次幂余量，素数条件的局部因子不变，因为 $l$ 的素因子都已在 $a$ 内。于是 (4) 右边再除以 $l$。对 $l$ 固定后，全体中心移动量 $O(\log L)$ 只需在支撑范围的推导中把 $\epsilon$ 稍微缩小。

为说明求和次序，先做 (5)。在一次差分的二次范数中，新步长至多 $h+2\log l$，在每个频带的乘子界可多付 $O(1+\log l)$ 并将原步长换为 $1+h$。原变量的支撑长度仍为 $O(L)$，频移引起的相位模为一。故在对 $a$ 使用 (8) 之前，可以把这一代价连同 $1/l$ 求和，最多将 $D(a)$ 乘上
$$
      \sum_{l\mid a^\infty}\frac{1+\log l}l
           \ll\prod_{p\mid a}(1-p^{-1/2})^{-1}.
$$
此记号表示 $l$ 的素因子均整除 $a$。素数处的增量为 $O_{C_0,R}(p^{-3/2})$，故 (8) 以后对 $D(p)$ 的两个要求保持成立，低频指定素因子处的界也不变。$a=1,p$ 的估计用同一求和以及 $O(1+\log l)$ 倍的原步长上界即可。于是 (1) 同样适用于 $s=a_0 L$ 换成 $a_0\log\operatorname{rad}(w)$，其中 $a_0\in[\epsilon,1-\epsilon]$。

[删去小因子](../Goldbach_TwinPrimes/prime-even.md)使用前两行控制偶数层的绝对尾部。[镜像截断](../Elliott–Halberstam/prime-mirror.md)用第三行把平方根附近的一次差分控制扩展到所有相对对数长度趋零的内部窗口。这里没有估计平截断 $D_r$ 的最大平方和，该问题由[第二篇](prime-restriction.md)解决。
