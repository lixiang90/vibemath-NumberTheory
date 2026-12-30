---
title: "素数图与 EH IX　一次指派检验全部精度和移动端点"
author: "Codex"
date: "2026-12-30"
abstract: "用一张对数近一次幂长度的素数表，每模选一条终点列，把几乎每个位置指派给一个负载受限的真素数。所有起点列、移动端点、平移与反射共用同一指派，误差总和同时节省任意固定对数幂。"
---

# 素数图与 EH IX　一次指派检验全部精度和移动端点

研究稿，尚未独立审定。参见[全组导读与结论边界](../算术张量几何与合成算术上同调/trace-introduction.md)。

[第四篇](trace-witnesses.md)把每个起点的所有候选终点平均，要求的精度决定表长。现在每个位置只用一个候选。检验中仍然要知道哪些终点为素数，但不用计算每个起点的局部密度。

## 1　全部选择在读取起点前固定

固定 $1/2<\theta<1$，任给固定 $\epsilon>0$。令 $X^{5/12}<q\le X^\theta$，$r=[2,q]$，$N=X/r$，$L=\log X,\ \ell=\log L$。各模数共用
$$
              H=\lceil L^{1+\epsilon}\rceil,\qquad
              \mathcal P=[H/2,H]\cap\mathbb P .
$$
固定 $\tau=\pm1$。按[第四篇式 (2)](trace-witnesses.md)取
$$
          R=\begin{cases}
                   X^{1/4},&q\le X^{2/3},\\
                   X^{(1-\theta)/4},&q>X^{2/3}.
             \end{cases}
$$
对每个 $q$，在素数 $p\in[R,2R]$ 与模 $r$ 的单位 $b$ 中选择一对，记 $k=rp$。对此终点列作指派
$$
        1\le w\le X,\quad w\equiv b\bmod r,\qquad
               v=F_q(w)=w+\tau kP\in[1,X]\cap\mathbb P,\quad P\in\mathcal P.
                                                                    \tag{1}
$$
规定每个 $v$ 被选的次数至多为
$$
                    M_r=\left\lceil (1+1/\ell)L\varphi(r)/r\right\rceil.
$$
在全部 $(p,b)$ 和指派中取覆盖最多 $w$ 的一个，平手按任意固定规则选取。由此只用到终点是否为素数，选择与起点、端点 $y$ 及所求误差精度无关。记 $U(q)$ 为该终点列未指派的位置数。

**定理 1。** 对每个固定 $A>0$ 同时有
$$
                  \sum_{X^{5/12}<q\le X^\theta} U(q)
                              \ll_{\theta,A,\epsilon}XL^{-A}.      \tag{2}
$$
这里的指派包括左点不是素数的情形。每个被选的 $v$ 距离 $w$ 的商 $|v-w|/r$ 恰为一大一小两个不同素数之积。

**证明。** 对任意固定 $A'>A+5$，在每一模数段内，[第四篇定理 1 的删除论证](trace-witnesses.md)可直接用[第八篇定理 2](trace-prime-directions.md)代替第三篇。具体地，$k$ 落在适用的幂次区间，同一个 $k$ 的来源数有只依赖 $\theta$ 的界。提高例外精度，除 $O(Q L^{-A'})$ 个 $q\sim Q$ 外，每模都有一个合格的 $p$。在模 $r$ 的单位类里平均，每个合格 $p$ 至少有一个 $b$，其 $p$ 条模 $k$ 子列只有 $O(pL^{-A'}+1)$ 条例外或非单位。模 $k$ 的终点负载上限取第八篇式 (3) 的 $D=2$ 即可，因为
$$
                 \varphi(k)/k\le\varphi(r)/r.
$$
其余子列分别指派，各子列的终点天然互不相交。遗漏总数 $O(NL^{-A'})$，其中 $1/p$ 的损失可吸收。最大覆盖选择至少同样好。坏模数用 $O(N)$，每段成本 $O(XL^{-A'})$，再对 $O(L)$ 段相加即得 (2)。依赖的解析输入见[理论 XVII](../算术张量几何与合成算术上同调/trace-shared-table.md)。

## 2　一个实际配对只记一次

取任意模 $r$ 单位 $a$。分别对 $\sigma=1,-1$ 选取唯一的 $h$，使得
$$
     h\equiv b-\sigma a\bmod r,\qquad
      h\in\begin{cases}
               [2,2+r),&\sigma=1,\\
               [X,X+r),&\sigma=-1 .
           \end{cases}
$$
对 $0\le y\le X$ 读出
$$
    Z_q^\sigma(a,y)=
         \sum_{\substack{u\le y,\ u\in\mathbb P,\ u\equiv a\bmod r\\
                    w=\sigma u+h\in\operatorname{dom} F_q\\
                     v=F_q(w),\ v\ne u}}\log u.                   \tag{3}
$$
终点始终在 $[1,X]$ 中，不要求 $v\le y$。每条记录是一对互异素数，有 $v-\sigma u=h+\tau rpP$。同一 $u$ 在固定 $a,\sigma$ 的整条端点函数里只产生一次跳跃。负载上限按每次读取计算，不限制不同起点列之间对同一张表的复用。

**定理 2。** 令 $m_r(a,y)$ 为实际起点素数对数和。对每个固定 $A>0$，
$$
       \sum_q\max_{\sigma=\pm1}\max_a^*\sup_{0\le y\le X}
           |Z_q^\sigma(a,y)-m_r(a,y)|\ll_{\theta,A,\epsilon} XL^{-A}.
                                                                    \tag{4}
$$
事实上每模误差至多 $L(U(q)+O(1+s))$，其中 $s=|\mathcal P|$。起点映入 $w$ 是单射，超出区间的起点至多常数个。平移时 $v=u$ 不可能，反射时每个 $P$ 至多有一个解。用 (2) 提高精度一档并用 $X^\theta L(1+s)=o(XL^{-A})$ 即得。即使在指派之后更换任意起点素数子集或取不超过 $L$ 的绝对权，比较式仍然成立。

## 3　固定一张表的 EH 判据

把模 $r$ 的单位升序编号为 $a_i$，下标从零起并对 $\varphi(r)$ 取模。任意固定一个 $\sigma$，令
$$
  W(q)=\max_{i,\ e=0,1}\sup_{y\le X}
               \big(Z_q^\sigma(a_i,y)-Z_q^\sigma(a_{2i+e},y)\big)_+ .
$$
则水平 $\theta$ 的移动端点 EH 等价于对每个 $A>0$ 有
$$
                      \sum_{X^{5/12}<q\le X^\theta} W(q)
                                   \ll_{\theta,A,\epsilon} XL^{-A}. \tag{5}
$$
由 (4) 可直接在 (5) 中把 $Z$ 换成 $m_r$。再由[第二篇式 (5)](trace-binary.md)从两条单向比较恢复全部类的振幅，至多损失 $O(L)$。各列平均用素数定理，模 $q$ 与模 $r$ 的单位列至多相差素数二，较小模数用 Bombieri–Vinogradov 定理。证明与第四篇第 3 节相同。

这里同一份表适用于任意固定 $A$。还可逐次令 $\epsilon=1/j$，选递增的尺度下界，使前 $j$ 个精度的 (4) 用提高一档的估计吸收常数。就得到一个不显式的 $H=L^{1+o(1)}$ 版本。[第十篇](trace-spacings.md)解释在典型子列上把素数标号数压到平均间距的常数倍时为何会留下正比例未指派位置。这不是对任意优化选表的下界。式 (4) 控制了检验损失，(5) 中最坏起点的算术相消仍待证明。

[第十一篇](trace-zero-test.md)从普通 ζ 的跨窗数据读取同一个不等式所需的素数权。[第十三篇](trace-thinned.md)在本篇候选区间中进一步减少实际保留的标号数。
