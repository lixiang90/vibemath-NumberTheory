---
title: "素数元组的局部概率 II　稀有事件的归一化与紧性"
author: "Codex"
date: "2027-01-02"
abstract: "在每个素数处连续改变剔除概率，用上界筛和短约数分组证明复参数的多项式界。建立截断约数和的广义函数极限，并给出删除小素因子的统一代价。"
---

# 素数元组的局部概率 II　稀有事件的归一化与紧性

沿用[第一篇](tuple-local.md)的固定可容许元组 $\mathcal H$、$w_i=n+h_i,\ X<n\le2X,\ L=\log(3X)$，并记
$$
  A_z(w)=\frac Lz\prod_{p\mid w}(1-p^{-z/L}),\qquad A_0=\Lambda,\quad
  Z=2+\sum_i|z_i|,\qquad u^-=\max(0,-u).
$$
稀有事件的归一化会引进 $L^k$。若直接按每点的最大值估计，就得不到与尺度无关的界。本篇用一维上界筛处理小素因子，对其余素因子保留足以控制复参数的多项式代价。

## 1　两个界

**定理 1。** 存在只依赖 $k$ 的有限整数 $B$，对全部复参数有
$$
 \boxed{\displaystyle
 \frac1X\sum_n\prod_i |A_{z_i}(w_i)|
            \ll_{\mathcal H} Z^B\exp\left(\sum_i(\Re z_i)^-\right).}  \tag{1}
$$
这里和下文求和区间同上。固定 $R$，若 $Z\le R$，则对 $0<\eta<1$，
$$
   \frac1X\sum_{\min_i P^-(w_i)\le e^{\eta L}}\prod_i|A_{z_i}(w_i)|
                         \ll_{\mathcal H,R}\eta+1/L,                \tag{2}
$$
其中 $P^-$ 为最小素因子。可取 $B=k+k\,2^{32k+2}$，没有优化大小的意图。

## 2　一个上界筛

若在长度至多 $N$ 的区间内，对 $p\le N^\delta$ 各排除 $\nu_p\le k$ 个剩余类，$\nu_p<p$，则对足够小的固定 $\delta=\delta(k)>0$，剩余点数
$$
                         \ll_k N\prod_p(1-\nu_p/p).                \tag{3}
$$
简述证明，便于在后面随机选择禁类。令 $\alpha_p=\nu_p/p$，忽略 $\nu_p=0$ 的素数。先令 $Y_p$ 为相互独立、均值为 $\alpha_p$ 的零一变量。记 $D=N^{1/10}$，遍历所用素数支撑的平方自由数 $d$，置
$$
  g(d)=\prod_{p\mid d}\frac{\alpha_p}{1-\alpha_p},\quad
  G=\sum_{d\le D} g(d),\qquad
  V=\frac1G\sum_{d\le D}\mu(d)\prod_{p\mid d}\frac{Y_p-\alpha_p}{1-\alpha_p}.
$$
全零处 $V=1$，由正交性 $\mathbb EV^2=1/G$。乘积 $\prod_{p\mid b}Y_p$ 在 $V$ 中系数绝对值至多一，因为对 $j\le D/b,\ (j,b)=1$，$g(j)\prod_{p\mid b}(1-\alpha_p)^{-1}$ 来自 $G$ 中的所有 $g(jd),\ d\mid b$。换回整数的禁类指标，$V^2$ 的计数误差至多 $\sum_{l\le D^2}(3k)^{\omega(l)}\ll_k D^2(\log N)^{O_k(1)}$。

将全体 $g(d)$ 归一为概率，$\log d$ 的均值为 $\sum_p\alpha_p\log p\le k\delta\log N+O_k(1)$。取 $\delta$ 充分小，则至少一半质量在 $d\le D$。故 $1/G\le 2\prod_p(1-\alpha_p)$。余下误差由 Mertens 估计吸收，得 (3)。这一推导与[上一组的两类上界筛](prime-support.md)同源。

## 3　小素因子的权与短约数

把 $p\le k$ 及整除某个非零位移差的素数列入有限集 $S$。其余素数称为普通素数。令 $y=\exp(c L/Z)$，$c>0$ 充分小，只依赖 $k$。对 $t=\log p/L$，有
$$
      |1-e^{-zt}|\le\min(2,|z|t)e^{(\Re z)^-t}.
$$
当 $|z|<1$，将每个因子都用 $|z|t$ 估计，至少有一个因子可抵消分母。因 $\log\operatorname{rad}(w)\le L$，得
$$
  \prod_i |A_{z_i}(w_i)|
   \ll_{\mathcal H} L^k e^{\sum_i(\Re z_i)^-}
        2^{r(n)}\prod_{\substack{p\le y,\ p\notin S\\p\mid W(n)}}a_p,
 \quad W(n)=\prod_i w_i,\quad a_p=Z\log p/L,                        \tag{4}
$$
其中 $r(n)$ 计 $p>y,\ p\notin S$ 且整除 $W(n)$ 的不同素数。每个普通素数至多出现在一端。

记这批大素数的乘积为 $W_>(n)$。有
$$
     2^{r(n)}\ll_k
       \sum_{\substack{d\mid W_>(n)\\d\le X^{1/8}}} C^{\omega(d)},
                                 \qquad C=2^{32k+2}.               \tag{5}
$$
确实，超过 $X^{1/16}$ 的素数至多 $32k$ 个。其余素数按任意次序连续装入若干组，乘积将超过 $X^{1/8}$ 时另开一组。除最后一组外，每组乘积大于 $X^{1/16}$，所以组数不超过 $32k+1$。取素数个数最多的一组即可，空集用 $d=1$。这里只用到 $W(n)\le(3X)^k$。

对固定 $d$，$d\mid W(n)$ 指定至多 $k^{\omega(d)}$ 个模 $d$ 的类。每一类上以新的线性参数计数，长度至多 $2X/d$。对 $p\le y,\ p\notin S$ 的每个根独立地以概率 $1-a_p$ 将该类列为禁类。一个点的存活概率恰为 (4) 中的小素因子乘积。$y$ 在 (3) 的可用范围内。用 (3) 后取期望，得到每类上界
$$
 \ll_k \frac Xd\prod_{\substack{p\le y\\p\notin S}}
          \left(1-\frac{k(1-a_p)}p\right)
 \ll_{\mathcal H}\frac Xd (Z/L)^k.                                 \tag{6}
$$
这里用 $\sum_{p\le y} a_p/p\ll1$ 和 Mertens 公式，$y<2$ 时直接放大常数。另一方面，
$$
   \sum_d\frac{(Ck)^{\omega(d)}}d
      \le\prod_{y<p\le3X}(1+Ck/p)\ll_k Z^{Ck},                     \tag{7}
$$
左边只取平方自由、素因子大于 $y$ 且不大于 $3X$ 的数。联立 (4) 至 (7) 即得 (1)。

## 4　标出一个小素因子

在 (2) 中可设 $\eta\le c/R$，否则用 (1)。若指定普通素数 $p\le e^{\eta L}$ 整除 $W$，则在 (6) 中再固定至多 $k$ 个模 $p$ 的类，提出 $a_p$ 并略去 $p$ 处的筛因子。因 $(p,d)=1$ 且 $p\le y$，长度变成 $O(X/(dp))$，选 $c$ 时可使 (3) 仍适用。略去的单个因子倒数至多 $k+1$。相对代价总计
$$
            \ll_{k,R}\sum_{p\le e^{\eta L}}\frac{\log p}{Lp}
                                  \ll_{k,R} \eta+L^{-1}.
$$
若 $p\in S$，在 (4) 中保留至少一个 $Z\log p/L$，代价 $O_{\mathcal H,R}(L^{-1})$。这证明 (2)。

特别地，在任意固定的参数紧集上可忽略所有不平方自由的端点。先用 (2) 删除小于等于 $e^{\eta L}$ 的素因子。其余有平方因子者的个数为 $O_{\mathcal H}(Xe^{-\eta L})$，因为 $w_i\le3X$。此时每端至多 $1/\eta$ 个不同素因子，每点总权 $O_{\eta,R,k}(L^k)$。先令 $X\to\infty$，再令 $\eta\downarrow0$ 即可。还可将固定参数下的 $\operatorname{rad}(w)$ 的对数除以 $L$ 换为一，若它只出现在乘于原权的有界连续因子中。

## 5　广义函数极限

取[第一篇式 (6)](tuple-local.md)的 $T_X$，$G_X$ 为其 Laplace 变换。对任意光滑紧支撑函数 $\phi$，取 $\widehat\phi(\xi)=\int\phi(t)e^{-i\xi\cdot t}dt$，则
$$
   \langle T_X,\phi\rangle=(2\pi)^{-k}
            \int_{\mathbb R^k}\widehat\phi(\xi)G_X(-i\xi)\,d\xi .
$$
由 (1) 以及分部积分，对于支撑在固定盒中的 $\phi$ 有
$$
  |\langle T_X,\phi\rangle|
      \ll_{\mathcal H,\ {\rm box}}
         \max_{|\beta|\le s}\|\partial^\beta\phi\|_\infty,
                    \quad s=B+k+2.                                \tag{8}
$$
例如在 $|\xi|\ge1$ 时沿绝对值最大的坐标分部积分 $s$ 次。检验一般光滑函数时，先乘上在单位立方体邻域等于一的固定截断函数。

**推论 2。** 任意趋于无穷的 $X$ 序列都有子列，使 $G_X$ 在复空间的紧集上一致收敛，$T_X$ 同时在光滑检验下收敛到一个支撑于 $[0,1]^k$ 的有限阶广义函数 $T$，两者仍由 Laplace 变换联系。

由 (1) 的局部有界性和 Cauchy 估计提取子列，再对上面的傅里叶积分用控制收敛即可。这里没有断言 $T$ 非负或具有有限总变差。后面的支撑论证必须允许导数型分布。[第三篇](tuple-simplex.md)对所有这样的 $T$ 给出相同的局部结论。
