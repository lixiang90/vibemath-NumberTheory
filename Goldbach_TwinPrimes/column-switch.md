---
title: "加法约束下的约数反射 XIX　从剩余类误差的乘积恢复配对数"
author: "Codex"
date: "2026-12-29"
abstract: "在同一个给定的和或差上，把两端按一段连续的模数分组。证明两列剩余类误差的平均内积等于真实配对量减去一个显式的算术项，余项可省任意固定对数幂。算术项依赖分组长度和截距的小素因子。证明只对短步数使用小模数素数定理。"
---

# 加法约束下的约数反射 XIX　从剩余类误差的乘积恢复配对数

给定一个偶数 $N$。把素数 $p$ 与反射后的整数 $N-p'$ 分别按模 $q$ 计数。两个计数相乘，既数到 $p+p'=N$，也数到 $p+p'=N+jq$。怎样把后面这些碰巧同余的配对扣干净？

关键在于取遍连续的整数模数。令每组只有对数幂个位置。固定 $p$ 和非零的 $j$，当 $q$ 逐一变化时，$p'$ 恰好沿一条小模数等差数列变化。这样能算出所有非零步数的总贡献，留下原来的目标。计算中不需要对 $N$ 做平均。

## 1　同一条直线上的两列误差

设 $m_n=h+\sigma n$，$\sigma=\pm1$，$0<|h|\le 2CX$ 为偶数。取 $I=(a,a+H]$，$H\asymp X$，要求 $n,m_n\in[cX,CX]$，其中 $0<c<C$ 固定。可先把区间两端向下取整，使 $a,H$ 为整数。令 $L=\log X$。两端分别从下列权中选取 $f,g$，允许固定有限实线性组合。
$$
 \lambda(n)=(\log n)\mathbf1_{n\ {\rm prime}},\qquad
 A_{u,k}(n)=(\log n)\mu^2(n)
    \mathbf1_{P^-(n)>n^{1/u}}\mathbf1_{2\le\omega(n)\le k}.
$$
$u\ge4$ 和整数 $k\ge2$ 固定。$P^-$ 是最小素因子，$\omega$ 计不同素因子。赋予 $\lambda$ 质量 $1$，赋予 $A_{u,k}$ 质量 $a_k(u)=\sum_{j=2}^k b_j(u)$。这里 $b_1(u)=1$ 对 $u\ge1$ 成立，$j\ge2$ 时 $b_j(u)=0$ 于 $u\le j$，以后 $b'_j(u)=b_{j-1}(u-1)/(u-1)$。质量线性延拓，记 $f,g$ 的质量为 $\alpha,\beta$。配对总量记为
$$
             M(f,g)=\sum_{n\in I} f(n)g(m_n).
$$
这次在列和中保留全部位置。与[第十四篇](rough-pairs.md)的互素配对量 $\Phi(f,g)$ 相差 $O_A(XL^{-A})$，对任意固定 $A>0$ 成立。因为支撑上的公共素因子必大于 $X^\delta$ 且整除 $h$，这样的因子只有 $O_\delta(1)$ 个，每个至多影响 $O(X^{1-\delta}+1)$ 个位置。这里 $\delta>0$ 可根据所选权固定。

固定 $B>0$，置 $Q=\lfloor H/L^B\rfloor$，$K=H/Q$。$\mathbb E_q$ 对 $Q\le q<2Q$ 的全部整数取等权平均。对 $r\bmod q$ 令
$$
 \begin{aligned}
 U_q(r)&=\sum_{\substack{n\in I\\ n\equiv r\bmod q}} f(n)
       -\frac{\alpha H}{\varphi(q)}\mathbf1_{(r,q)=1},\\
 V_q(r)&=\sum_{\substack{n\in I\\ n\equiv r\bmod q}} g(m_n)
       -\frac{\beta H}{\varphi(q)}\mathbf1_{(h+\sigma r,q)=1},\\
 \mathcal C_B(f,g)&=\mathbb E_q\sum_{r\bmod q} U_q(r)V_q(r).
 \end{aligned}
 \tag{1}
$$
这里的中心值由单端质量给出。与[第十七篇](short-columns.md)的组内协方差有两处区别。式 (1) 先求列和再去中心，并保留每一个列和乘积的完整权重。因而同一个位置对未去中心的乘积和总是贡献一次。

## 2　恢复公式

令 $c_h$ 为支撑在平方自由数上的积性函数，规定
$$
 c_h(p)=
 \begin{cases}1/(p-1),&p\mid h,\\-1/(p-1)^2,&p\nmid h.\end{cases}
 \qquad
 \mathfrak S_j(h)=\sum_{d\mid j}c_h(d),\qquad
 \mathfrak S(h)=\sum_{d\ge1}c_h(d).
$$
逐素数相乘，$\mathfrak S_j$ 是只取 $p\mid j$ 的局部因子之积，其中每个局部因子为
$(1-(2-\mathbf1_{p\mid h})/p)/(1-1/p)^2$。$\mathfrak S$ 是完整奇异级数。因 $2\mid h$，有
$$
 1\ll\mathfrak S(h)\le\sum_d |c_h(d)|\ll \mathfrak S(h)\ll\log L .
 \tag{2}
$$
绝对和与原和的比值受 $\prod_{p>2}(1+(p-1)^{-2})/(1-(p-1)^{-2})$ 控制。末界可在 $p=L$ 分开，对小素数用 Mertens 乘积，较大的素因子最多有 $O(L/\log L)$ 个。

写 $\{x\}$ 为小数部分。定义
$$
 w(x)=1-\frac{\{x\}(1-\{x\})}{x}\quad(x>0),\qquad
 \mathcal W_h(K)=\int_1^2\sum_{d\ge1}c_h(d)\,w\left(\frac K{dv}\right)\,dv .
 \tag{3}
$$
$0\le w\le1$，$x\le1$ 时 $w(x)=x$，$x\ge1$ 时 $1-w(x)\le1/(4x)$。

**定理 1。** 对每个固定 $A,B>0$，在上述全部截距、方向、区间上一致有
$$
 \boxed{\displaystyle
 \mathcal C_B(f,g)=M(f,g)-\alpha\beta H\mathcal W_h(K)
                         +O_{A,B,f,g}(XL^{-A}).}
 \tag{4}
$$
隐常数还依赖固定的尺度比较常数。这里 $Q$ 可以换成任一满足 $Q\asymp H/L^B$ 的整数，式中始终取实际的 $K=H/Q$。

若 $h$ 固定，任取 $0<\eta<1$，则
$$
 \mathcal W_h(K)=\mathfrak S(h)+O_{\eta,h}(K^{-1+\eta}).
 \tag{5}
$$
这是因为 $1-w(K/(dv))\ll(d/K)^{1-\eta}$，而 $\sum_d d^{1-\eta}|c_h(d)|<\infty$。随 $X$ 移动的 $h$ 不能直接用 (5)。[第二十篇](factor-profile.md)说明这个限制如何影响哥德巴赫问题。

## 3　只用到小模数上的分布

对固定 $D,A>0$，任意 $d\le L^D$、$b\bmod d$ 与子区间 $J\subset[cX,CX]$，有
$$
 \sum_{\substack{n\in J\\n\equiv b\bmod d}} f(n)
  =\frac{\alpha |J|}{\varphi(d)}\mathbf1_{(b,d)=1}+O_{A,D,f}(XL^{-A}).
 \tag{6}
$$
这里 $|J|$ 指实长度。对素数权用 Siegel–Walfisz 定理及分部求和。对合数权给出细节，以免将固定模数结论用于增长的步数。

按因子个数 $j$ 分开，按 $p_1<\cdots<p_j$ 排序。在非可逆类最终没有贡献。在可逆类固定前 $j-1$ 个因子，最后一个素数属于一个确定的可逆类。乘积区间、次序及 $p_i>(p_1\cdots p_j)^{1/u}$ 对单独一个变量都是区间限制。所有变量均超过 $X^\delta$。用 Siegel–Walfisz 将最后一重求和换为 $dt/(\varphi(d)\log t)$ 积分，再依次用素数定理换其余变量。每一步固定其他变量的乘积 $R$ 时，计入 $\log(Rt)$ 后误差仍为 $O_E((X/R)L^{-E})$，$E$ 可任意取大。剩余各变量的倒数和或倒数积分至多损失固定对数幂。

在所得积分中取 $x=\prod t_i$，$s_i=\log t_i/\log x$，$\sum s_i=1$。雅可比给出
$$
  (\log x)\prod_{i=1}^j\frac{dt_i}{\log t_i}
       = dx\,\frac{ds_1\cdots ds_{j-1}}{s_1\cdots s_j}.
$$
有序单纯形 $1/u<s_1<\cdots<s_j$ 的上述积分为 $b_j(u)$。固定最小坐标 $s$，把其余坐标除以 $1-s$，即得递推
$\int_{1/u}^{1/j}b_{j-1}(1/s-1)\,ds/(s(1-s))$，空域计零。这证明 (6)，也解释了为何使用整数自身的幂作门槛。对 $g$ 同理。

## 4　分离零步与非零步

先展开 (1) 中两个未经中心化的列和之积。同一位置给出 $M(f,g)$。两个不同位置唯一写成 $n,n+\epsilon jq$，其中 $j\ge1$，$\epsilon=\pm1$，$j\le K$。先固定 $n,j,\epsilon$。第二个位置落在 $I$ 的限制将 $q$ 截到一段区间，$m_{n+\epsilon jq}$ 按步长 $\pm j$ 走过一个剩余类。因此
$$
 \sum_{\substack{Q\le q<2Q\\ n+\epsilon jq\in I}}g(m_{n+\epsilon jq})
 =\frac{\beta j}{\varphi(j)}\mathbf1_{(m_n,j)=1}
           \int_Q^{2Q}\mathbf1_{n+\epsilon jt\in I}\,dt+O_E(XL^{-E}).
$$
端点至多影响常数个位置。乘 $f(n)$ 再对 $n$ 求和，交换主项中的积分与求和。对每个 $t$，区间交集的长度为 $(H-jt)_+$。模 $j$ 让 $n,m_n$ 都可逆的剩余类数是 $\varphi(j)^2\mathfrak S_j(h)/j$，由中国剩余定理即得。再用一次 (6)，所以非零步的平均贡献为
$$
 \frac{2\alpha\beta}{Q}\int_Q^{2Q}
    \sum_{j\ge1}\mathfrak S_j(h)(H-jt)_+\,dt+O_A(XL^{-A}).
 \tag{7}
$$
第一次的误差共至多 $O_E(KXL\cdot XL^{-E}/Q)$，第二次的步数、剩余类数及系数至多损失固定对数幂。事先将 $E$ 取够大即可。

## 5　中心值与取整

一个交叉项涉及
$$
 \sum_{n\in I}f(n)\mathbf1_{(m_n,q)=1}
 =\sum_{d\mid q}\mu(d)\sum_{\substack{n\in I\\d\mid m_n}}f(n).
$$
对 $d\le L^D$ 用 (6)，补全后的主项是
$$
 \alpha H\sum_{\substack{d\mid q\\(d,h)=1}}\frac{\mu(d)}{\varphi(d)}
        =\alpha H\frac{\varphi(q)}q\mathfrak S_q(h).
$$
对较大 $d$，每项原和及对应主项合计 $\ll L(H/d+1)+H/\varphi(d)$。因 $H/\varphi(q)\ll L^{B+1}$，$d/\varphi(d)\ll L$，且 $\mathbb E_q\tau(q)\ll L$，乘以交叉项外的系数后取平均，先取 $D>A+B+5$，再取 (6) 中的精度足够大，总误差为 $O_A(XL^{-A})$。另一交叉项交换两端即可。两个中心值的乘积求和由可逆类计数精确给出。三项合计
$$
 -\alpha\beta H^2\,\mathbb E_q\frac{\mathfrak S_q(h)}q+O_A(XL^{-A}).
$$
展开约数和，在每个 $d$ 的倍数上比较调和和与积分，得
$$
 \sum_{Q\le q<2Q}\frac{\mathfrak S_q(h)}q
  =(\log2)\sum_{d\ge1}\frac{c_h(d)}d
       +O\left(\frac1Q\sum_d|c_h(d)|\right).
$$
对 $d>2Q$ 同样可用误差 $O(1/Q)$。乘上 $H^2/Q$ 后的总误差由 (2) 吸收。

最后将 (7) 的 $\mathfrak S_j$ 展开，按 $j=d\ell$ 分组。直接求等差数列之和得
$$
 2\sum_{\ell\ge1}(H-\ell dt)_+
       =H\left(\frac H{dt}-w\left(\frac H{dt}\right)\right).
$$
第一项积分后恰好抵消上面的调和主项，余下项令 $v=t/Q$ 即得 (4)。证毕。

## 6　哪些信息被保留下来

- 取 $f=g=\lambda$，$h=2$，$\sigma=1$，由 (4)、(5) 得 $\mathcal C_B=T-H\mathfrak S(2)+o(X)$。知道两端各自的方差还不足以判定这个内积的符号。
- 取 $g=\lambda-A_{4,2}/\log3$，则 $\beta=0$。不论另一端是什么权，(4) 中全部算术修正都消失。下一步可以只固定第一端的一个位置，见[第二十三篇](column-rigidity.md)。
- 在两个分组尺度间作差，未知的 $M$ 精确消失。由此能对真正的素数列给出逐个目标的尺度差公式。它也限定了只靠变化尺度所能得到的结论。

大模数方差的背景可参考 [Harper 关于一般序列的 Barban–Davenport–Halberstam 型渐近式](https://arxiv.org/abs/2412.19644)。本文保留移动直线上的两个不同列和，并把零步配对量原样留在公式中。这里没有从单列方差渐近式推断二元素数渐近式。
