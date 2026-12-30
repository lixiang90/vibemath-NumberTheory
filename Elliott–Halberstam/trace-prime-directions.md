---
title: "素数图与 EH VIII　把几乎每个整数指派给邻近素数"
author: "Codex"
date: "2026-12-30"
abstract: "在典型大偶模数的典型单位列上，按素数倍步长把几乎每个整数指派给一个真素数。每个终点的负载至多为平均间距乘一加小量。证明局部密度的倒数恰好具有所需的终点平均，并给出短表长度的充要条件。"
---

# 素数图与 EH VIII　把几乎每个整数指派给邻近素数

研究稿，尚未独立审定。参见[全组导读与结论边界](../算术张量几何与合成算术上同调/trace-introduction.md)。

沿用[第三篇](trace-observables.md)的 $X,L=\log X,\ell=\log L,Q,q,\eta,N=X/q,\delta_q=q/\varphi(q),B=L/\delta_q$，其中 $X^{5/8+\eta}\le Q\le X^{1-\eta}$，$Q\le q<2Q$ 且 $q$ 偶。固定 $c>0,K>1$，取 $cL\le H\le L^K$。令 $\mathcal P$ 为 $[H/2,H]$ 中全部素数，$s=|\mathcal P|$，固定 $\tau=\pm1$。

把一条单位列 $\mathcal I_b=\{1\le w\le X:w\equiv b\bmod q\}$ 内的**全部整数**放在左部，把其中的素数放在右部。只允许
$$
                    w\longmapsto v=w+\tau qP,\qquad P\in\mathcal P .
                                                                    \tag{1}
$$
同一物理值可在两部各自使用。对右点规定容量，指派要求每个被指派的左点恰选一个右点，各右点的原像数不超过容量。

**定理 1。** 例外约定同第三篇，任意固定 $A>0$ 可删 $O_A(QL^{-A})$ 个模数，每个留下的模数删 $O_A(qL^{-A})$ 个类。对留下的每条单位列，有
$$
 \begin{gathered}
    \text{可指派 }(1-o(1))N\text{ 个左点且最大负载至多 }(1+o(1))B\\
                    \Longleftrightarrow\quad s/B\to\infty .
 \end{gathered}                                                     \tag{2}
$$
只要求能指派这么多左点，不限制负载，右边的条件仍然必要。负载常数一也不能减小。

**定理 2。** 若 $H\ge L^{1+\epsilon}$，其中 $\epsilon>0$ 固定，则对任意固定 $A,D>0$，至多遗漏 $O_{A,D}(N L^{-A})$ 个左点，最大负载可取
$$
                         \lceil(1+\ell^{-D})B\rceil .              \tag{3}
$$
两定理都用[理论 XVIII](../算术张量几何与合成算术上同调/trace-random-residues.md)及其中的定量短区间输入。这里的容量以整数位置为单位。

## 1　左点的局部强度

令 $y=\ell^E$，$E$ 可按 $D$ 充分大地固定。对左点 $w$ 置
$$
 r_y(w)=
    \prod_{\substack{3\le p\le y\\p\nmid q}}
           \begin{cases}
            p/(p-1),&p\mid w,\\
            C_p=1-(p-1)^{-2},&p\nmid w .
           \end{cases}                                             \tag{4}
$$
有 $r_y(w)\ge1/2$。记 $d(w)$ 为 (1) 的候选终点数。

若 $H\ge L^{1+\epsilon}$，除 $O(NL^{-A})$ 个 $w$ 外，
$$
                    B d(w)/s=r_y(w)+O(\ell^{-D-3}).               \tag{5}
$$
由[第三篇式 (4)](trace-observables.md)取 $\rho<\epsilon/4$，实际素数权平均与该篇 $D_q$ 的差至多 $O(L^{-\epsilon/4}\ell)$。用[理论 XIX 式 (1)、(3)、(4)](../算术张量几何与合成算术上同调/trace-high-moments.md)把 $D_q$ 换到 (4)，差至多
$O(\ell^4(y^{-1/2}+H^{-1/2})+\ell^{-D-5})$，故 $E>2D+20$ 足够。删掉 $w<X/L^{A+5}$ 和两个端点各 $qH$ 的余量，余下 $\log v=L+O_A(\ell)$，故换到计数也满足 (5)。

一般地只假设 $s/B\to\infty$ 时，(5) 中可将误差和例外比例都放宽为 $o(1)$。事实上用理论 XVIII 的二阶比较，$s$ 个位置在给定小素数后条件独立，故归一化素数权平均与局部筛平均的均方差至多
$$
              s^{-2}\sum_{P\in\mathcal P} B\mathbb E C_{\tau P}
                               +o(1)=B/s+o(1).
$$
这里 $C_{\tau P}$ 是该篇式 (1) 的随机局部权。对数变化和端点同上处理，再用理论 XIX 即得。典型列的右点总数也是 $(1+o(1))N/B$，这已经给出了 (2) 中负载常数的下界。

## 2　反向平均中的精确消去

若 $v>y$ 是素数，则对任意固定 $J>0$ 一致有
$$
           \frac1s\sum_{P\in\mathcal P}\frac1{r_y(v-\tau qP)}
                              =1+O_{E,J}(\ell^{-J}).              \tag{6}
$$
对 $3\le p\le y,\ p\nmid q$，恰有一个单位类使 $v-\tau qP\equiv0\bmod p$。在 $P$ 的均匀单位模型下，该处倒数的平均恰为
$$
              \frac1{p-1}\frac{p-1}p+
                    \frac{p-2}{p-1}\frac1{C_p}=1.
$$
在真实素数平均里，将倒数写成
$$
 \prod_{\substack{3\le p\le y\\p\nmid q}}C_p^{-1}
               \left(1-\frac{\mathbf1_{p\mid v-\tau qP}}{p-1}\right).
$$
这里括号也在乘积内。逐项展开并截到 $\lceil C\log\ell\rceil$ 阶。余项绝对值逐点至多为常数乘
$\sum_{j>C\log\ell}(\sum_{p\le y}1/(p-1))^j/j!$，可取为 $O(\ell^{-J-2})$。每个保留项的模数小于 $H^{1/3}$，模数不重复，系数有界。用理论 XIX 第 4 节所用的 Bombieri–Vinogradov 估计得 (6)。这个相消依赖 $v$ 为单位，直接对任意整数 $v$ 作同一平均会改变答案。

## 3　从分数到实际指派

只保留 (5) 的好点，且候选的 $v>y$。把每个保留左点的一单位平均放在自己的 $d(w)$ 个候选上。于是每个右点所受负载至多为
$$
            (1+O(\ell^{-D-3}))\,\frac B s
                     \sum_{P\in\mathcal P}\frac1{r_y(v-\tau qP)}
                         \le (1+\ell^{-D})B .
$$
最后一步取 $J>D+2$。一般情形则得 $(1+o(1))B$。把每个右点复制成容量向上取整这么多份。左部任意子集的分数总量都必须流入相邻右点，故邻居副本数不少于该子集大小。由 Hall 定理存在覆盖全部保留左点的整数匹配。定理 2 与 (2) 的充分性得证。

若 $s/B$ 沿一子列有界，[第十篇](trace-spacings.md)给出均匀整数根的混合 Poisson 分布。均值有界，孤立点比例一致远离零。即使取消负载限制也不能指派这些点。这就证明了必要性。

[下一篇](trace-prime-law.md)在 EH 的所有待检验模数上使用一次这种指派。短表只需选择一次，精度的提高由例外比例承担。
