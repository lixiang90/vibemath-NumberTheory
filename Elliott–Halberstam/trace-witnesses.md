---
title: "素数图与 EH IV　两次素数选择与短表长度的显式指数"
author: "Codex"
date: "2026-12-30"
abstract: "对每个固定分布指数，把带移动端点的 EH 化为原目标附近相同位移方向上的真素数配对差。整个模数范围仅用两段大素数，每段中几乎每个素数都能同时用于大部分模数。小标号表上限为对数的二 J 加一再加任意小余量次幂，就能达到负 J 次幂的单列精度。"
---

# 素数图与 EH IV　两次素数选择与短表长度的显式指数

研究稿，尚未独立审定。参见[全组导读与结论边界](../算术张量几何与合成算术上同调/trace-introduction.md)。

[第三篇](trace-observables.md)要求终点模数超过 $X^{5/8}$ 并留有余量。如何用它检验刚刚超过平方根的模数？本篇把一条列按同一个大素数再分，终点的少量坏位置可以丢弃，起点则全部保留。另一个小素数标号决定实际使用的距离。

## 1　覆盖范围只用两段大素数

固定 $1/2<\theta<1,\ J\ge1,\ 0<\epsilon<1$。令
$$
 X^{5/12}<q\le X^\theta,\quad r=[2,q],\quad L=\log X,\quad
 N=X/r,\qquad H=\lceil L^{2J+1+\epsilon}\rceil .                  \tag{1}
$$
$[2,q]$ 为最小公倍数。用 $r$ 是为了总在偶模数上使用素数标号。$q$ 的每个单位类唯一对应一个 $r$ 的单位类，两条素数列至多相差素数二，且 $\varphi(q)=\varphi(r)$。

按区间选大素数 $p\in[R,2R]$，置 $k=rp$。令
$$
             R=\begin{cases}
              X^{1/4},&q\le X^{2/3},\\
              X^{(1-\theta)/4},&q>X^{2/3}.
             \end{cases}                                         \tag{2}
$$
因此存在仅依赖 $\theta$ 的 $\eta>0$，使
$$
                 X^{5/8+2\eta}<k<X^{1-2\eta},
                         \qquad kH=o(X^{1-\eta}).                \tag{3}
$$
例如可取 $\eta=\min(1/100,(1-\theta)/10)$。若第二段为空就只用第一段。

在 $r$ 上固定一个终点单位类 $b$。给每个起点单位类 $a$、端点 $0\le y\le X$ 以及 $\sigma=\pm1$，取 $h$ 为满足下式的唯一整数
$$
        h_0\le h<h_0+r,\qquad h\equiv b-\sigma a\bmod r,\qquad
           h_0=\begin{cases}2&\sigma=1,\\
                             \lfloor y\rfloor&\sigma=-1.\end{cases}
$$
置 $w=\sigma u+h$，固定 $\tau=\pm1$。将 $w$ 移到 $v=w+\tau k t$。允许两种计数规则，固定一种即可。

* 规则一用全部 $1\le t\le H$，令 $D(w)=1$。
* 规则二只用 $H/2\le t\le H$ 的素数，用[第三篇式 (3)](trace-observables.md)在模 $k$ 的 $D_k(w,H)$ 作 $D(w)$。

分别记标号集合为 $\mathcal T$，定义
$$
 \begin{aligned}
 T(a,b,p,y)&=\frac1{|\mathcal T|\delta_k}
   \sum_{t\in\mathcal T}
     \sum_{\substack{1\le u\le y,\ u\equiv a\bmod r\\
                      v=\sigma u+h+\tau k t,\ 1\le v\le y,\ v\ne u}}
                      \frac{\lambda(u)\lambda(v)}{D(w)},\\
 m_r(a,y)&=\sum_{u\le y,\ u\equiv a\bmod r}\lambda(u),\qquad
                           \delta_k=k/\varphi(k).
 \end{aligned}                                                     \tag{4}
$$
规则二的每一对都有 $|v-\sigma u-h|/r=pt$，恰为两个不同素数之积。$D$ 可由小素数与剩余类直接计算，无须知道任一列的总质量。规则一只用通常的真素数对数权。

## 2　无条件恢复全部起点

**定理 1。** 给任意固定 $A>0$。在 (2) 的每段，除 $O_A(RL^{-A}/\log R)$ 个大素数外，余下的**每个** $p$ 对这一段的全部二倍模数区间都满足下列性质。在每段 $Q<q\le2Q$ 与 (1)、(2) 范围的交中去掉 $O_A(Q L^{-A})$ 个模数，余下每模除 $O_A(r L^{-A})$ 个终点类 $b$ 外，均有
$$
                \max_a^*\sup_{y\le X}
                    |T(a,b,p,y)-m_r(a,y)|\ll N L^{-J}.             \tag{5}
$$
同一份例外选择适用于两种计数、两种方向和两个符号。常数还依赖 $\theta,J,\epsilon$。也可以调换 $p$ 与 $q$ 的例外选择次序。这里使用第三篇及其短区间一致性输入，没有假设任何超平方根的 EH 指数。

**证明。** 对 $k$ 所在二倍段用第三篇，取 $\rho<\epsilon/3$，所有例外精度先取足够大的固定 $A'$。由于 $B\le L$，第三篇的两种逐位置误差都为 $O(L^{-J})$。固定 $q\sim Q,p\sim R$，$k$ 在固定数目的二倍段中变化。一个 $k$ 至多有 $O_\theta(1)$ 种来源，因为它至多有 $O_\theta(1)$ 个 $\ge R$ 的不同素因子，而 $r$ 至多有两种来源。坏模数对至多 $O_\theta(QR L^{-A'})$ 个。在素数母集中的比例至多 $O_\theta(L^{1-A'})$。Markov 不等式和至多 $O(L)$ 段的并集即得所说的两种次序，所需精度可预留。

固定一个好 $k$。每个模 $r$ 的单位类分为 $p$ 个模 $k$ 的类，其中至多一个不可逆。第三篇只去掉 $O(k L^{-A'})$ 个模 $k$ 的类，故除了 $O(r L^{-A'/2})$ 个 $b$，每个 $b$ 至多有 $O(p L^{-A'/2}+1)$ 个不能用的子列。在其余子列上把位置例外数求和，得到**对整条 $b$ 列**的结论。除至多
$$
                 O\big(N(L^{-A'/2}+1/p)\big)
$$
个 $w\in[1,X]$ 外，均有
$$
        \frac1{|\mathcal T|\delta_k D(w)}
             \sum_{t\in\mathcal T}\lambda(w+\tau k t)
                            =1+O(L^{-J}).                           \tag{6}
$$
位置例外与将来选择的 $a,y$ 无关。全列上的左边为 $O(L)$。

对任何给定 $a,y$，映射 $u\mapsto w$ 单射。除去 $[1,y]$ 两端各长 $O(kH+r)$ 的部分后，$w$ 和所有 $v$ 都在 $[1,y]$。被略去的起点至多 $O(1+kH/r)$ 个，按 $O(L^2)$ 估计相对 $N$ 省固定幂。反射时每个 $t$ 至多给一个 $u=v$ 的位置，平移时无此情况。故在 (4) 代入 (6) 即可。为避免把 $m_r$ 的平凡对数损失带入主误差，注意 Brun–Titchmarsh 给 $m_r(a,y)\le m_r(a,X)\ll_\theta N\log L$。在第三篇取 $\rho<\epsilon/3$ 后尚有 $L^{-\epsilon/6}$ 的余量，可以吸收这个 $\log L$。位置例外按 $O(L^2)$ 付费，取 $A'>4A+4J+40$ 足够。证毕。

## 3　EH 的单侧读数

把模 $r$ 的 $n_0=\varphi(r)$ 个单位由小到大排为 $a_j$，下标从零开始并对 $n_0$ 取模。令
$$
 \begin{aligned}
  W(q,p,b)&=\max_{0\le j<n_0,\ e=0,1}\ \sup_{0\le y\le X}
       \big(T(a_j,b,p,y)-T(a_{2j+e},b,p,y)\big)_+,\\
  W_J(q)&=\operatorname{med}_{p}\operatorname{med}_{b}^{*} W(q,p,b).
 \end{aligned}                                                       \tag{7}
$$
两次中位数分别在 (2) 的素数段和模 $r$ 的单位上取，偶数个值时取较小的中位数。每次比较使用同一 $p,b,y$ 和同一张标号表。改变 $J$ 会改变 $H$。

**定理 2。** 令 $\epsilon$ 及任一计数规则、任一方向和符号固定。分布指数为 $\theta$ 的移动端点 EH 等价于
$$
             \sum_{X^{5/12}<q\le X^\theta}W_J(q)
                       \ll_{\theta,J,\epsilon}X L^{2-J}
                         \quad\text{对每个固定 }J\ge1.             \tag{8}
$$
若把 (8) 换成对每个 $J$ 都有 $O(XL^{-J})$，正向推导中需要更高精度的单列误差，本篇不采用这种表述。

**证明。** 以 $V(q)$ 记 (7) 第一行改用 $m_r(a,y)$ 时的量。由定理 1 的另一种删除次序，对每段除 $O(Q L^{-A})$ 个模数外，嵌套中位数均满足 $|W_J(q)-V(q)|\ll NL^{-J}$。这里 $r/\varphi(r)\ll\log L$，所以在终点单位类中删去的比例也趋零。其余模数用 $O(NL^2)$，先取 $A>J+6$。故总替换损失为 $O(XL^{1-J})$。

若 EH 成立，则 $V(q)$ 至多是该模数最坏误差的二倍再加 $O(1)$，立即得 (8)。反过来，由[第二篇第 2 节](trace-binary.md)的有向直径估计，全部起点的振幅至多 $O(L V(q))$。起点均值是
$$
            \frac{1}{\varphi(r)}
                   \left(\sum_{u\le y}\lambda(u)
                           -\sum_{p\mid r,\ p\le y}\log p\right)
                    =\frac y{\varphi(r)}+O_D(NL^{-D})
$$
对任意固定 $D$ 一致成立，直接用素数定理，极小端点用平凡界。故取 $J$ 足够大，即可得到任意精度的 EH。$q\le X^{5/12}$ 用 Bombieri–Vinogradov 定理。证毕。

## 4　哪一部分已验证

把 (7) 中 $j$ 的最大值改成先取固定 $j$ 再记录各自上界。给定 $J$，除任意预定负对数幂比例的模数外，每模至多 $O((q^2/X)L^{C_J})$ 个下标仍可能超过 $O(NL^{-J})$。这是[第一篇式 (2)](trace-columns.md)、每个下标入度为二及 (5) 的直接推论。若希望模数例外更少，$C_J$ 也可依赖所需精度。

本篇中大素数 $p$ 的目的在于把实际的终点列分成足够疏的子列。它没有使保留下来的最坏起点自行消失。前一轮的[短素数表判据](graph-anchors.md)允许更短的物理位移。本篇给出另一端的取舍，明确规定小标号上限的指数，且可要求商含一个固定正幂大小的素因子。
