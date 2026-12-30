---
title: "素数图的条件配对 II　保留端点选择的偶闭路估计"
author: "Codex"
date: "2026-12-30"
abstract: "把每个短块内独立选择的两个端点权交给一个正的偶次迹。证明局部同余筛选只产生对角压缩，并给出闭路中发生重合时的计数损失。重合后留下树还是圈，决定了方法所需的窗口长度。"
---

# 素数图的条件配对 II　保留端点选择的偶闭路估计

研究稿，尚未独立审定。参见[全组导读与结论边界](trace-introduction.md)。

[第一篇](trace-introduction.md)提出三个要求。保留指定的列，允许选取这条列内的任意子集，对辅助素数和两个大素数使用不同的估计。本篇说明怎样同时达到这三个要求。素数分布的输入留给[第三篇](trace-sieve.md)及[第四篇](trace-transfer.md)。

## 1　带两个端点的矩阵

一个块有左右两份整数指标，范围都包含在 $[-cH,cH]$，其中 $c\ge1$ 固定，$H\ge2$ 为整数。用 $1/H$ 归一化求和，即使指标数不等于 $H$ 也如此。让 $x$ 遍历有限的块起点表，记均匀平均为 $\mathbb E_x$。给定非负数 $a_i(x),b_j(x)$ 和复矩阵 $K_x(i,j)$。定义
$$
 T_x(i,j)=\frac{\sqrt{a_i(x)b_j(x)}}H K_x(i,j),\qquad
 Z_{2s}(x)=\operatorname{tr}\big((T_xT_x^*)^s\big),\quad s\ge2.
 \tag{1}
$$
内积对第一变量线性。每个起点都可重新选择一组复 Hilbert 空间向量 $F_i,G_j$。记
$$
 \mathcal D_x(K)=\sup_{\|F_i\|\le a_i(x),\ \|G_j\|\le b_j(x)}
  \left|\frac1{H^2}\sum_{i,j} K_x(i,j)\langle F_i,G_j\rangle\right|.
$$
标量和集合指示量是特例。若向量是若干个正交标记中的一个再乘上权，就只对两个标记相同的端点计数。标记的数目不限。

**引理 1。** 置 $A_x=H^{-1}\sum_i a_i(x), B_x=H^{-1}\sum_j b_j(x)$。则
$$
 \mathbb E_x\mathcal D_x(K)\le
       (\mathbb E_x A_xB_x)^{1/2}
       (\mathbb E_x Z_{2s}(x))^{1/(2s)} .                         \tag{2}
$$
更精确地，对每个 $x$ 有 $\mathcal D_x(K)\le\sqrt{A_xB_x}\,\|T_x\|_{\rm op}$。不必对端点选择的数目再作并集估计。

**证明。** 在两边分别写 $F_i=\sqrt{a_i}\,f_i,\ G_j=\sqrt{b_j}\,g_j$，权为零时取零。两组向量的平方范数之和分别不超过 $HA_x,HB_x$。在它们所张的有限维空间逐坐标用矩阵算子范数，再作一次 Cauchy 不等式，得逐块估计。最大奇异值的 $2s$ 次幂不超过 $Z_{2s}$。在起点上用 Cauchy 不等式和幂平均即得 (2)。

令 $m=2s,\ i_{s+1}=i_1$。忽略 $x$ 的书写，(1) 展开为
$$
 Z_m=H^{-m}\sum_{\mathbf i,\mathbf j}\ \prod_{\ell=1}^s
   a_{i_\ell} b_{j_\ell}
   K(i_\ell,j_\ell)\overline{K(i_{\ell+1},j_\ell)} .              \tag{3}
$$
每一项可以有任意相位，整个和却是非负实数。下面只对出现了重合的部分预先取绝对值。一般位置的有符号和要一直保留到第 3 节。

## 2　何时会丢掉一个自由变量

取 $q$ 为正整数，$\sigma=\pm1$，左右端点是
$$
 U_i=u_0+q(x+i),\qquad V_j=v_0+q(\sigma x+j),\qquad
 h=v_0-\sigma u_0 .
$$
于是 $V_j-\sigma U_i=h+qt$，其中 $t=j-\sigma i$。将每个端点看作 $x$ 的一次式。对有限处整除条件，乘上 $-1$ 不改变零点。故两种位置的坐标可统一记成
$$
                   y_i=i,\qquad z_j=\sigma(j+h/q).                 \tag{4}
$$
实际上 $U_i=u_0+q(x+y_i)$，$\sigma V_j=u_0+q(x+z_j)$。有理数只用来判断相等，在模素数下始终用原来的整数式。

在矩阵中先置 $K(i,j)=0$ 若 $h+q(j-\sigma i)=0$。这至多删去一个整数位移，代价在应用时另算。若 $\sigma=-1$，这一步排除的是两端互为相反数的恒等式。两个正整数不可能满足这个恒等式。两端只在某个 $x$ 偶然相等，与此无关。

把 (3) 的 $m$ 个位置按 (4) 的相等关系分成 $r$ 类。将同一类的顶点合并，同一无向边只留一次，得到连通简单图 $G$，边数记作 $e$。由于删掉了上述一个位移，没有自环。每种相等关系都可以取每类中的一个整数指标作自由变量。其余指标由它确定，为正负该变量加某整数。若关系不相容则没有贡献。只要有解，这些平移量就是 $O_c(H)$。共至多 $O_{m,c}(H^r)$ 组选择。不同类仍应避免重合，作非负上界时可以放宽。

**引理 2。** 当 $r<m$ 时，只有以下两种可能。

* 若 $G$ 不是树，则 $e\ge r$。
* 若 $G$ 是树，则 $e=r-1$ 且 $m-r\ge s-1$。

**证明。** 第一条来自连通性与存在圈。树的每条边断开两个连通分支，闭路既然用到这条边，就至少穿过它两次。因此 $2(r-1)\le2s$。

这个计数怎样影响窗口长度？假设平均端点权在上述一类中至多付出 $B^{m-r}$ 乘一个局部因子，且 $|K(i,j)|\ll D$。从闭路上为每个不同无向边选一个代表。若保留下来的 $e$ 个核绝对值乘局部因子在自由变量上平均为 $O(C_m)$，则这一类对 (3) 的平均贡献为
$$
 \ll_{m,c} C_m (B/H)^{m-r}D^{m-e}
 \le O_{m,c}(C_m)
 \begin{cases}
      (BD/H)^{m-r},&G\text{ 含圈},\\
      D(BD/H)^{m-r},&G\text{ 是树}.
 \end{cases}                                                       \tag{5}
$$
只需 $D\ge1$。对于素数，典型的 $B$ 为 $\log X$ 除以 $q/\varphi(q)$，$D$ 为 $\log(2H)$。在 $H\ge BD^{1+\epsilon}$ 时，含圈部分至多付 $D^{-\epsilon}$，树部分至多付 $D^{1-(s-1)\epsilon}$。只要 $s>1+1/\epsilon$，这两项都可以吸收固定的 $\log D$ 幂。

树的额外一个 $D$ 确实可能出现。将一个 $2s$ 步闭路依次沿着一条有 $s$ 条边的路径走到头，再原路返回，就有 $r=s+1,\ e=s$。这个例子只说明 (5) 的计数边界，不能据此断定真素数问题的最短窗口。

## 3　共同的局部选择怎样保留相位

以下假设 $(u_0v_0,q)=1$。给定截点 $w\ge2$。对 $p\le w,\ p\nmid q$ 各取一个独立均匀的 $x_p\bmod p$。令
$$
 d_i=\prod_{\substack{p\le w\\p\nmid q}}
        \frac{\mathbf1_{p\nmid U_i(x_p)}}{1-1/p},\qquad
 d'_j=\prod_{\substack{p\le w\\p\nmid q}}
        \frac{\mathbf1_{p\nmid V_j(x_p)}}{1-1/p}.
$$
每个 $p$ 上所有端点都使用**同一个** $x_p$。对一组指标，令 $\nu_p$ 为这 $m$ 个一次式在模 $p$ 下不同零点的个数。由独立性即有
$$
   \prod_{\substack{p\le w\\p\nmid q}}
      \frac{1-\nu_p/p}{(1-1/p)^m}
       =\mathbb E_{\mathbf x}\prod_{\ell=1}^s d_{i_\ell} d'_{j_\ell}.
 \tag{6}
$$
此式还适用于有重合的指标，分母指数仍取 $m$。先对各顶点独立取均值会丢掉同余相交的信息。

设 $K$ 与 $x$ 无关。在 (3) 中以 (6) 代替平均端点权，并让指标遍历完整方盒。记所得值为 $Z_m^{\rm loc}$，$T_0=(K(i,j)/H)_{i,j}$。则
$$
 \begin{aligned}
 0\le Z_m^{\rm loc}
  &=\mathbb E_{\mathbf x}\big\|\operatorname{diag}(\sqrt d)\,
                T_0\,\operatorname{diag}(\sqrt{d'})\big\|_{S_m}^m\\
  &\ll_m (\log(2w))^m\,\|T_0\|_{\rm op}^{m-2}\,\|T_0\|_{S_2}^2 .
 \end{aligned}                                                       \tag{7}
$$
这里 $\|T\|_{S_j}^j$ 是全部奇异值的 $j$ 次方之和。用 Mertens 乘积估计控制两侧对角矩阵，再将 $m-2$ 个奇异值因子用最大值估计，另两个用平方和，便得 (7)。

若 $K(i,j)=k(j-\sigma i)$ 且 $k$ 有限支撑，由整数上的 Plancherel 等式
$$
       \|T_0\|_{\rm op}\le
       \sup_{\alpha\in\mathbb R} H^{-1}
                        \left|\sum_t k(t)e(\alpha t)\right|,\qquad
       e(z)=\exp(2\pi i z).                                        \tag{8}
$$
先在整数上补零，$\sigma=-1$ 时翻转一个指标，最后限制行列都不会使算子范数增大。这样，小素数的共同约束只付一个对数幂，完全不必列出模 $\prod_{p\le w}p$ 的所有相位。第 2 节去掉的重合指标可以先补回 (7)，再按 $O_{m,c}(H^{m-1})$ 的数目和逐项上界扣除。

## 4　从滑动块回到原图

设 $t$ 限在 $[-c_0H,c_0H]$，且 $F,G$ 只支撑在 $[1,X]$。取 $1\le i\le H,\ |j|\le(c_0+1)H$。下式精确成立
$$
 \begin{aligned}
 &\sum_{n,t} k(t)\langle F(u_0+qn),G(v_0+q(\sigma n+t))\rangle\\
 &\hspace{1em}=\frac1H\sum_{x\in\mathbb Z}\sum_{i,j}
              k(j-\sigma i)\langle F(U_i),G(V_j)\rangle .
 \end{aligned}                                                       \tag{9}
$$
每个 $(n,t)$ 和每个 $i$ 唯一规定 $x=n-i,\ j=t+\sigma i$。这也解释了右端的除数。若 $|u_0|\ll X,\ H\le X/q$，则 $x$ 只需一个长为 $O(X/q)$ 的整数区间。用 (2) 时可以在块内重新选择两个向量表，得到比 (9) 更强的局部结论。矩阵中反射的方向由 $\sigma$ 控制，完全不要求反射中心落在两端区间之内。

[下一篇](trace-sieve.md)将在所有模数和所有可逆类上一致地核实 (5) 的平均条件，并说明怎样把一般位置换成 (6)。
