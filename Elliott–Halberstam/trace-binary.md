---
title: "素数图与 EH II　每条列只作两次单侧比较"
author: "Codex"
date: "2026-12-30"
abstract: "将移动端点的 EH 等价地化为两种倍率合并后的三素数计数在有向图上的单侧差。每个起点只有两个比较对象。不用同列素数对、单列质量、局部常数或随机选表。证明在除少量模数外的每个模数上，该判据只剩至多 q²/X 乘对数幂个起点。"
---

# 素数图与 EH II　每条列只作两次单侧比较

研究稿，尚未独立审定。参见[全组导读与结论边界](../算术张量几何与合成算术上同调/trace-introduction.md)。

在[第一篇](trace-columns.md)的记号下，$U_q(a,y)$ 只读从 $a$ 出发的两种三素数计数。本篇的问题是，能否连它的预测主项都不指定，直接做局部比较？

## 1　一个固定的比较图

把模 $q$ 的单位按代表元从小到大排成
$$
                  a_0=1<a_1<\dots<a_{n-1},\qquad n=\varphi(q).
$$
下标对 $n$ 取模。一个起点 $a_r$ 只有两个比较对象 $a_{2r}$ 和 $a_{2r+1}$。定义
$$
 \begin{aligned}
 \Delta_q(r)&=\max_{j=0,1}\sup_{0\le y\le X}
        \big(U_q(a_r,y)-U_q(a_{2r+j},y)\big)_+,\\
 \Delta_q&=\max_{0\le r<n}\Delta_q(r).
 \end{aligned}                                                   \tag{1}
$$
所有比较均用相同端点。给定 $q$ 即确定全部边，无需挑选一个已知正常的起点。

**定理 1。** 固定 $1/2<\theta<1$。下面两条等价，均要求对每个 $A>0$ 成立。
$$
 \begin{aligned}
 &\sum_{q\le X^\theta}\max_{a\bmod q}^{*}\sup_{0\le y\le X}
   \left|m_q(a,y)-\frac y{\varphi(q)}\right|
       \ll_{\theta,A}XL^{-A},                                    \tag{2}
 \end{aligned}
$$
$$
 \begin{aligned}
 &\sum_{X^{1/3}\le q\le X^\theta}\frac qX\,\Delta_q
       \ll_{\theta,A}XL^{-A}.                                    \tag{3}
 \end{aligned}
$$
特别地，要求每个 $\theta<1$ 的 EH，可以改为要求所有 $1/2<\theta<1$ 的 (3)。此处是双向归约。以下没有证明 (3) 的逐模最大值估计。

**已能检验的范围。** 给定 $A$，在每段 $Q<q\le2Q$ 的所用范围中，去掉 $O_{\theta,A}(Q L^{-A})$ 个模数，余下的每个模数满足
$$
 \#\{r:\Delta_q(r)>N_q^2 L^{-A}\}
                 \ll_{\theta,A} (q^2/X)L^{C(A,\theta)}.            \tag{4}
$$
确实，用第一篇定理 1，精度提高二。每个下标的入边数恰为二，因 $2r+j$ 恰好跑遍 $[0,2n)$ 一次。故只需再删每个坏点的两个前驱。(2) 推出 (3) 也直接来自第一篇式 (9)。

## 2　为什么单侧比较能控制振幅

从任一 $r$ 走 $l$ 步，终点是
$$
                2^l r+t\bmod n,\qquad 0\le t<2^l.
$$
取 $l=\lceil\log_2 n\rceil$，可走到任意指定下标。于是对每个固定 $y$，
$$
     \operatorname{osc}_a U_q(a,y)
      :=\max_a^* U_q(a,y)-\min_a^* U_q(a,y)\le l\Delta_q.          \tag{5}
$$
沿着从最大到最小的有向路相加即可。反向边无需出现。出度至多二的有向图从一点走至多 $l$ 步只能覆盖 $2^{l+1}-1$ 个点，这个直径量级已达下界。

这些比较在实际代表元上也有规律。由容斥，
$$
 \#\{1\le b\le t:(b,q)=1\}
        =t\varphi(q)/q+O(2^{\omega(q)}).
$$
所以 $a_{2r+j}$ 与 $2a_r$ 的模 $q$ 圆周距离至多 $O(2^{\omega(q)}q/\varphi(q))$。在每个二倍段删去 $O_A(QL^{-A})$ 个模数后，这是一个对数幂。只需用 $\sum_{q\le2Q}2^{\omega(q)}\le\sum_{q\le2Q}\tau(q)\ll QL$。证明 (5) 本身没有删模数。

## 3　把三素数计数还原为邻点乘积

取 $D=\lfloor L^B\rfloor$，其中 $B>0$ 固定，$\alpha_d=2(D+1-d)/(D(D+1))$。定义
$$
          V_q(a,y)=m_q(a,y)\frac{m_q(ga,y)+m_q(g^2a,y)}2 .
$$
在整个基本范围内一致有
$$
 \begin{aligned}
 V_q(a,y)&=
   \sum_{\substack{d\le D\\g\nmid d}}\alpha_d\,d
       \sum_{\substack{a'\bmod qd\\a'\equiv a\bmod q}}^*
               U_{qd}(a',y)\\
 &\quad+O_{\theta,B}\left(N_q^2 L^{5}\frac{\log\log(3D)}D
                       +N_q D L^3\right).
 \end{aligned}                                                    \tag{6}
$$
这一步不需要各层局部乘积的相消。

先固定 $k=g,g^2$ 之一。列指标为 $i,j$，取 $u=a+qi,\ v=b+qj$，$b\equiv ka\bmod q$。设 $M=\lceil (k+2)(N_q+2)\rceil$。把第一列放在位置 $ki$，第二列放在 $j$，补零至 $M$。两列二范数之积仍为 $O(N_q L^2)$。用[素数商恢复定理 1](../算术张量几何与合成算术上同调/graph-prime-edges.md)，差为 $j-ki+(b-ka)/q$，截距为 $O(k)$，得到
$$
 m_q(a,y)m_q(ka,y)
   =\sum_{d\le D}\alpha_d\,d
    \sum_{\substack{u,v\le y\\u\equiv a,\ v\equiv ka\bmod q}}
       \lambda(u)\lambda(v)\lambda(|v-ku|/(qd))
       +O_{\theta,B}\left(MN_q L^2\frac{\log\log(3D)}D\right).
$$
此处 $M\ll N_qL^2$ 且 $M\le2X$。若 $g\mid d$，商为整数就要求 $g\mid v$，故 $v=g$，该层内和至多 $O(N_qL^3)$。若 $g\nmid d$，则 $g(qd)=g(q)$，因为所有更小素数都已整除 $q$。商为整数恰好要求 $v\equiv ku\bmod qd$。若 $u$ 在一个不可逆提升中，则 $v$ 也在同样具有非平凡公因子的类中，共同的素因子必须等于 $u=v$。这与 $a\ne ka\bmod q$ 矛盾。故只余 (6) 的单位提升。把两个倍率平均即得 (6)。

一个关键细节是当 $g\nmid d$ 时，单位提升数 $\varphi(qd)/\varphi(q)$ 对每个 $a$ 相同，且至多为 $d$。因此比较 (6) 的两个起点，只需用 (5)，无需知道任一 $U_{qd}$ 的绝对中心。

## 4　从 (3) 恢复最坏列

为保留移动端点并逐项说明对数损失，先证明下述陈述。给定任意 $J>0$，在 $X^{2/5}<q\le X^\theta$ 的每个二倍段内，除 $O_J(Q L^{-J})$ 个模数外，均有
$$
           \sup_y\operatorname{osc}_a V_q(a,y)
                             \ll_J N_q^2 L^{-J}.                 \tag{7}
$$
取 $B>J+10$，$X'=X L^{(B+1)/\theta}$，则全部 $qd$ 落在 $(X')^{1/3}$ 与 $(X')^\theta$ 之间。对 (3) 使用尺度 $X'$，精度可任意高。由 Markov 不等式，在每个 $Qd<k\le 2Qd$ 的所用范围内，至多有 $O(Qd\,L^{-J-2B-4})$ 个 $k$ 不满足
$$
                    \Delta_k(X)\le (X/k)^2 L^{-J-3}.
$$
这里 $\Delta_k(X)\le\Delta_k(X')$，额外损失 $(X'/X)^2$ 是固定对数幂。对所有 $d\le D$ 取原像并集，代价为 $O(QL^{-J})$。在余下的模数上，(5) 和 (6) 使每层的振幅至多是常数乘
$$
                   \alpha_d d^2 (X/(qd))^2 L^{-J-2}.
$$
求和并计入 (6) 的误差得到 (7)。

再用第一篇定理 1 的第一行，精度取 $J+5$，必要时删去同阶数目的模数。由于 $q^2L^{C}/X=o(\varphi(q))$ 且乘 $g$ 是置换，存在至少一个 $a$ 使 $a,ga,g^2a$ 三条列同时正常，对全部 $y$ 有效。该点给
$$
                V_q(a,y)=\mu_q(y)^2+O_J(N_q^2 L^{-J}).
$$
由 (7) 此式适用于每一点。现在给定 (2) 希望的精度 $A$，可取 $J=4A+20$。在 $\mu_q(y)\ge N_q L^{-A-3}$ 时，[邻点乘积恢复定理第 4 节](../算术张量几何与合成算术上同调/trace-orbits.md)对置换 $a\mapsto ga$ 给出
$$
              \max_a^*|m_q(a,y)-\mu_q(y)|
                      \ll_J N_q^2 L^{-J}/\mu_q(y).
$$
在更小端点，平凡估计 $m_q(a,y)\le L(1+y/q)$ 已经是 $O(N_qL^{-A-2})$。每段被删去的模数用 $O(N_q L)$。合并 $O(L)$ 段，$q\le X^{2/5}$ 用 Bombieri–Vinogradov 定理，得到 (2)。证毕。

## 5　保留了什么困难

单侧差 (1) 对任何只依赖于 $q,y$ 的加项为零。把三素数计数仅在所有 $a$ 上相加或者估计方差，仍可能漏掉起点上的大差。式 (4) 将剩余困难限制在了一小批位置。特别地，若 $q\asymp X^{1/2}L^B$，这批位置每模只有对数幂个，仍须控制各模中最大的正差。

[之前的单列检验](graph-prime-test.md)从同列平方恢复总量。[本篇的有限图判据](../算术张量几何与合成算术上同调/trace-orbits.md)解释了为何两种跨列计数能取代平方。另见[短闭路法的适用尺度](../算术张量几何与合成算术上同调/trace-transfer.md)。
