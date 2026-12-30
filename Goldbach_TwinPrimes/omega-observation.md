---
title: "素因子奇偶性与加法图 XVIII　哪些观测能发现替换和双端余因子的绝对和估计"
author: "Codex"
date: "2026-12-30"
abstract: "列出单端替换严格保留和会改变的观测。把素数伙伴推广为具有指定粗糙度和次数的合数伙伴，证明每一端删去最大素因子后整张表的绝对和估计，为两端同时保持边际分布作准备。"
---

# 素因子奇偶性与加法图 XVIII　哪些观测能发现替换和双端余因子的绝对和估计

## 1　相同的线性读数

在[第十七篇](omega-exchange.md)取 $t=0.205$。对每个良好目标、每个指定模数 $Q$，可以在所有可用列中分别完成替换。取全集为中央区间的原始表示，原权为一。把发生增减的点权改为二或零，其他点保持一。大 $X$ 时，没有素数对落在不可用列内，因为两端都大于 $Q$。于是新的非负权 $w$ 处处避开素数对，对所有 $1\le d,e<X^t$ 和所有函数 $F$ 有精确等式
$$
 \sum_{n\in I}(w(n)-1)\mathbf1_{d\mid n}\mathbf1_{e\mid m}
       F(n\bmod Q,m\bmod Q,\lambda(n),\lambda(m),\mathbf1_{\mathbb P}(m))=0 .
                                                                    \tag{1}
$$
这里 $m=h+\sigma n$，操作只在互素、平方自由位置发生。增加这两项限制仍成立。$e>1$ 时被改动的点上 $e\nmid m$，$e=1$ 则直接用第十七篇的逐次核对。因而可以对各个 $d,e$ 任意作线性组合。多个约数条件的乘积也能读，只要同一端这些约数的最小公倍数仍小于界限。

要得到两个无权样本，可把所有减少的点放在一边，所有增加的点放在另一边。两批点互不重叠，在 (1) 的全部读数上一致，第一批含原有每一个素数对，第二批没有素数对。两边加入任意相同的未使用点仍然如此。

第十七篇没有保持第一端的素数总数。第二种操作还会改变同时看见两个小素数的事件，尽管它们各自的出现次数丝毫不变。把 $d$ 和 $e$ 的乘积条件、同一端的多个条件、以及整个条件向量的任意函数混为一谈，会误判 (1) 的范围。

下面改用另一种替换以保住**两端各自**的素数总数。为此先需一个两端都可有多个素因子的估计。

## 2　删去最大素数后保留全部行

取 $0<a<1/3$ 和非空有限集合 $\mathcal K\subseteq\{k\ge2:ka<1\}$。设
$$
 \begin{aligned}
 \mathcal T&=\{u:u\text{ 平方自由},\ P^-(u)\ge X^a,\
                                      \Omega(u)\in\mathcal K\},\\
 B&=\sum_{k\in\mathcal K}\frac1{k!}
       \int_{\substack{x_i\ge a,\ \sum x_i=1}}
                            \frac{dx_1\cdots dx_{k-1}}{\prod_i x_i}.
 \end{aligned}
$$
另记 $\mathcal P$ 为素数类，$B_{\mathcal P}=1,\ B_{\mathcal T}=B$。固定[第十六篇](omega-columns.md)中允许的中央区间 $I$、模数 $Q$、可用列，改用 $a_0$ 表示该列以免与 $a$ 混淆，记 $U=U_{a_0,Q}$。

在 $n\in\mathcal A,\ m\in\mathcal B$、$(nm,h)=1$ 的本列表示上，令 $N_b(\mathcal A,\mathcal B)$ 为 $b=n/P^+(n)$ 的行计数。两类各自可选 $\mathcal P$ 或 $\mathcal T$。

**定理 1。** 对每个固定 $A,D>0$，除 $O_{A,D,c,a,\mathcal K}(XL^{-A})$ 个 $h$ 外，对所有允许的列、区间和两个方向同时有
$$
 \begin{aligned}
   \sum_b N_b(\mathcal A,\mathcal B)
                   &=(B_{\mathcal A}B_{\mathcal B}+o(1))U,\\
   \sum_b|N_b(\mathcal A,\mathcal T)-B\,N_b(\mathcal A,\mathcal P)|
                   &=o(U).
 \end{aligned}                                                       \tag{2}
$$
在另一端按 $m/P^+(m)$ 分行并交换伙伴，同样成立。第二式保留每一个具体整数 $b$，允许因子大小和行号任意相关。没有声称两端的行号联合分布是独立乘积。

## 3　合数伙伴的剩余类均方界

记 $f$ 为限制到 $[cX,X]$ 的 $\mathcal T$ 指标，$S_f(J)=\sum_{n\in J}f(n)$。对 $J\subset[cX,X]$，定义
$$
    E(d,u;J)=\sum_{n\in J,\ n\equiv u\bmod d}f(n)
                                     -\frac{S_f(J)}{\varphi(d)} .
$$
对任一固定 $\gamma>0,H>0$ 有
$$
   \sum_{d\le X^{1-\gamma}}\sum_{u\bmod d}^*
                     \sup_J |E(d,u;J)|^2\ll_{\gamma,H} X^2 L^{-H}.    \tag{3}
$$
这里 $*$ 只取可逆类。给出证明，免得直接把素数定理中的伙伴改成任意合数。

先固定 $J$。主特征要求去掉与 $d$ 不互素的 $n$。因 $f$ 的所有素因子至少为 $X^a$，删去的至多 $O_a(X^{1-a})$，平方误差按 $1/\varphi(d)$ 求和可忽略。对非主特征用正交性。设 $d=kr$，其中 $r>1$ 为本原导子。对应和为
$$
      \sum_{n\in J} f(n)\mathbf1_{(n,k)=1}\chi^*(n)
$$
且在平方和中系数为 $1/\varphi(kr)\ll L/(kr)$。若 $r\le L^V$，先去掉与 $k$ 互素的条件，损失仍为 $O_a(X^{1-a})$。其余按有序且递增的因子列固定除最大素数外的因子，最大素数的区间用 Siegel–Walfisz 定理。其尺度至少为固定正幂，其他各因子按倒数求和至多损失固定对数幂。故每一和 $\ll_{V,C}XL^{-C}$，足以支付 $k$ 的调和和以及所有小导子。

若 $R<r\le2R,\ R\gg L^V$，固定 $k$ 后系数与 $r$ 无关。用[乘法大筛](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)，该段贡献至多
$$
            \ll\frac{L}{kR}(X+R^2)X .
$$
先对 $R\ll X^{1-\gamma}/k$ 的二进段求和，再对 $k$ 求和，得 $\ll L^{O(1)}(X^2/L^V+X^{2-\gamma})$，取 $V$ 足够大。最后用[第十四篇第 3 节](omega-all-rows.md)的节点法取上确界。$f\ge0$ 且 $f\le1$，相邻节点间的主项变化至多是间距加一再除以 $\varphi(d)$。预增精度即得 (3)。

## 4　把该界用于逐行计算

取 $\mathcal A=\mathcal T$ 时，行号 $b$ 可按以下方法枚举。取 $k\in\mathcal K$，令 $b$ 为 $k-1$ 个不同且不小于 $X^a$ 的素数的乘积，$(b,hQ)=1$。行区间
$$
           I_b=I\cap\{u:u/b>P^+(b),\ u/b\ge X^a\}.
$$
$\mathcal A=\mathcal P$ 时只用 $b=1,\ I_b=I$。在非空的行中 $b\le X^{1-a}$。置
$$
   F_b=\frac{\mathfrak S(h)w(b)}{b C_Q}
                \int_{I_b}\frac{dt}{\log(t/b)\log(h+\sigma t)} .
$$
[第十六篇式 (1)](omega-columns.md)已给出 $\mathcal B=\mathcal P$ 的行误差绝对和 $o(U)$。现在对 $\mathcal B=\mathcal T$ 核对三步。

**短列替换。** 仍将 $q=n/b$ 的素数指标换为 $W_R(q)/\log q$。此处 $R$ 是足够大的固定对数幂。Parseval 只需要伙伴均方和 $\ll X$，由 $0\le f\le1$ 成立。处理 $(nm,h)>1$ 时，可在原始表示上删去，因所有素因子至少为 $X^a$，且 $n$ 的行号唯一，总损失 $\ll_a X^{1-a}$。只在 $(b,hQ)=1$ 的行上继续。

**剩余类替换。** 在第十六篇的模数 $b[Q,r]$ 上用 (3)，取 $\gamma=a/2$。所选的类模 $b$ 已可逆，其他素因子均来自 $Q$ 和 $r\le R$。若在某一个上不可逆，$f$ 的支撑使该类确实为空。可逆类的误差按第十四篇同一 Cauchy 论证求和。主项仍用第十六篇算出的完整局部系数，尾部估计只需 $S_f(J)\le X$。因此除去任意对数精度的绝对和误差后，行主项为
$$
       \frac{\mathfrak S(h)w(b)}{b C_Q}
              \sum_{t\in I_b\cap\mathbb Z}
                    \frac{f(h+\sigma t)}{\log(t/b)} .
$$

**单端质量。** 一致于中央区间 $J$，有
$$
 S_f(J)=\int_J\left(B+O_{a,\mathcal K}(1/L)\right)\frac{dt}{\log t}
                                        +O_C(X L^{-C}) .
$$
对每一层的有序素数求和除以 $k!$，重复大素数可按 $O_a(X^{1-a})$ 删除。逐个变量换为素数定理积分，固定其余变量时区间端点任意，素数至少 $X^a$，故总误差可任取精度。固定乘积 $t$ 后，归一化坐标为 $\log p/\log t$，下限从 $a$ 变为 $aL/\log t=a+O_c(1/L)$。积分分母离零有固定距离，薄层体积 $O(1/L)$。细节与[第七篇](omega-high-layers.md)的固定层情形相同。

分部求和后，$\mathcal T$ 伙伴的主项是 $B F_b+O(F_b/L)$ 加可任取精度的绝对误差，其和用 $\sum w(b)/b\ll L^{O(1)}$。又 $\sum F_b=(B_{\mathcal A}+o(1))U$。对素数行直接成立。对合数行可把 $k-1$ 个素数按倒数和积分，未删的最后一个最大素数由 $I_b$ 及 $\log(t/b)$ 给出最后一坐标，按从小到大排序取单纯形的一份即可。$w(b)=1+o(1)$ 一致，去掉整除 $hQ$ 的大素因子对主项影响为 $o(1)$。所以总的相对误差项之和为 $o(U)$，得到 (2)。

若在 $m$ 端分行，用 $n=-\sigma h+\sigma m$，本列换为 $h+\sigma a_0\bmod Q$，两列的可用类数相同。合并两个方向的例外集即得全部断言。[下一篇](omega-both-margins.md)将以 (2) 的两个边际误差代替难以直接掌握的整张联合表。
