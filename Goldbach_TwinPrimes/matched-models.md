---
title: "加法约束下的约数反射 XL　通过单端测试却没有指定配对的整数表"
author: "Codex"
date: "2026-12-29"
abstract: "在粗数上用 Shearer 测度构造一张公共随机表，可以同时消去若干指定和差。证明它仍满足接近全范围模数的平均分布、固定筛限的带标记估计，以及其余和差上的预期配对主项。由此检验高阶交互项的符号能否从单端信息推出。"
---

# 加法约束下的约数反射 XL　通过单端测试却没有指定配对的整数表

[第三十九篇](top-components.md)把原配对误差集中到了最高的固定几阶。能否只凭单端等差数列估计、带标记估计以及其他和差的配对主项，断定最高阶项不会完全抵消？下面给出一个有限区间上的否定结果。我们用同一张整数表同时扮演两个端点，并允许预先指定要消去的目标。

## 1　结论与量词

令 $\mathcal I=[cX,CX]\cap\mathbb Z$，$0<c<C$ 固定，沿用[第三十七篇](common-factor.md)的
$$
 L=\log X,\quad \ell=\log L,\quad
 w=\exp(L^\gamma),\quad
 \Lambda_w(n)=c_w\mathbf1_{(n,P(w))=1},\quad 0<\gamma<1.
$$
所有结论针对这一固定选择的筛限。给定正偶差集合 $\mathcal D$ 和偶数和集合 $\mathcal N$。存在只依赖固定参数的 $c_0>0$，允许
$$
                    2|\mathcal D|+|\mathcal N|\le c_0 L^{1-\gamma}.
$$
例如可同时放入差二及一个或多个待检验的哥德巴赫目标。设 $\mathcal B\subset\mathcal I$，以 $\lambda^\circ(v)=(\log v)\mathbf1_{v\in\mathcal B}$ 记表中权重。

**定理 1（整数表模型，不假设 H）。** 给定 $A>0$、$0<\epsilon<1$，以及第 4 节的固定带范围参数。充分大的 $X$ 上存在一张表，具有下列全部性质。

**一、禁边。** 所有成员都没有 $\le w$ 的素因子。两个成员的绝对差不在 $\mathcal D$ 中，和不在 $\mathcal N$ 中。后一句也包括相等成员。

**二、等差数列。** 对所有可逆类及子区间 $I\subseteq[cX,CX]$ 有
$$
 \sum_{r\le X^{1-\epsilon}}\max_{(b,r)=1}\sup_I
 \left|\sum_{\substack{v\in I\\v\equiv b\bmod r}}\lambda^\circ(v)
                          -\frac{|I|}{\varphi(r)}\right|
                          \ll_{A,\epsilon} XL^{-A}.
 \tag{1}
$$
这里 $|I|$ 为实长度。

**三、带标记测试。** 对第 4 节中所有带标记测试同时成立
$$
       \left|\sum_{v\in I}(\lambda^\circ(v)-\Lambda_w(v))F(v+\nu)\right|
                               \ll_A XL^{-A}.
 \tag{2}
$$

**四、其余配对。** 对所有未被禁止的非零偶差和偶数和，若 $m=h+\sigma n$，且 $I$ 及 $h+\sigma I$ 均在支撑内，则
$$
       \sum_{n\in I}\lambda^\circ(n)\lambda^\circ(m)
                       =|I|\mathfrak S(h)+O_A(XL^{-A}).
 \tag{3}
$$
差的两个方向视为同一禁令。对被禁止的目标，(3) 左侧恒为零。

这些性质对预定目标集合同时成立，表可以依赖集合与尺度。成员可能是合数，不能把表当成素数的另一种排列。式 (1) 是模型内的分布定理，没有证明真实素数的 Elliott–Halberstam 猜想。

## 2　先构造没有禁边的联合分布

在 $\mathcal I$ 上连无向边，当且仅当两个不同整数的绝对差或和被禁止。图的最大度 $\mathcal D_{\max}$ 至多 $2|\mathcal D|+|\mathcal N|$，简写为 $D$。对于 $2v\in\mathcal N$ 的中点，令 $\pi_v=0$，其余置
$$
                          \pi_v=\Lambda_w(v)/\log v .
$$
取 $c_0$ 足够小。由 $c_w\asymp L^\gamma$，有 $\max\pi_v\le1/(4(D+1))$。采用 [Shearer 测度](https://arxiv.org/abs/1105.1683)的有限图构造，相关背景见 [Scott 与 Sokal 的独立集多项式研究](https://arxiv.org/abs/cond-mat/0309352)。下面证明所用性质。

对顶点集 $U$ 定义
$$
     Z(U)=\sum_{\substack{S\subseteq U\\S\ {\rm independent}}}
                             (-1)^{|S|}\prod_{v\in S}\pi_v,
$$
其中独立集指内部无边。写 $N[v]$ 为含 $v$ 本身的闭邻域。空集的 $Z$ 为一。若 $v\in U$，
$$
    Z(U)=Z(U\setminus\{v\})-\pi_v Z(U\setminus N[v]).
$$
取 $a=1/(2(D+1))$，则 $(1-a)^D\ge1-Da\ge1/2$。对 $|U|$ 归纳得到
$$
                       Z(U)\ge(1-a)Z(U\setminus\{v\})>0.
$$
因为从 $U\setminus\{v\}$ 再删至多 $D$ 个邻点，较小集合上的归纳假设表明 $Z$ 至多放大 $(1-a)^{-D}$ 倍，而 $\pi_v(1-a)^{-D}\le a$。

指定包含概率 $\mathbb P(S\subseteq\mathcal B)$ 为独立集上 $\prod_{v\in S}\pi_v$，其余为零。包含排除给出的恰好等于 $S$ 的概率，在独立集上为
$$
           \left(\prod_{v\in S}\pi_v\right)
                       Z\left(\mathcal I\setminus\bigcup_{v\in S}N[v]\right),
$$
其余为零。刚才证明非负，反演知总和为一。故该分布存在，且每个顶点的入选概率恰为 $\pi_v$。若两个不交顶点集之间无边，其任意子集的联合包含概率都分解，由反演知两组指示变量相互独立。这一点比只有两两独立更强。

## 3　等差数列及未禁止的和差

记 $Y_v=\lambda^\circ(v)-\mathbb E\lambda^\circ(v)$。图可以用 $D+1$ 种颜色正常着色。每色内部变量独立，分别用有界独立和的 Hoeffding 不等式，再取并。对支撑在 $N_0$ 个点上、模长至多 $B$ 的复系数 $\alpha_v$，有
$$
 \mathbb P\left(\left|\sum_v\alpha_vY_v\right|\ge z\right)
 \le 4(D+1)\exp\left(-\frac{c' z^2}{(D+1)^2 N_0 B^2 L^2}\right).
 \tag{4}
$$
实部和虚部分开处理，$c'>0$ 固定。也可由独立变量中心化后单项指数矩至多 $\exp(O(t^2B^2 L^2))$ 直接优化得到。

模 $r$ 的每个剩余类中至多 $O(X/r+1)$ 个点。取 $z=L^4\sqrt{X/r+1}$，所有模数、类与整数端点区间只有 $X^{O(1)}$ 种，故以趋于一的概率同时成立。误差对 $r\le X^{1-\epsilon}$ 求和为 $O(L^4 X^{1-\epsilon/2})$。中点修改每模数最多 $O((D+1)L)$，也可吸收。

对确定性均值 $\Lambda_w$，可逆类中需筛去 $s\le w,\ s\nmid r$。用[第三十七篇第 2 节](common-factor.md)的相邻阶截断和直接计数，任取固定 $E$，得到
$$
 \sum_{\substack{v\in I\\v\equiv b\bmod r}}\Lambda_w(v)
       =\frac{|I|}{r}\prod_{\substack{s\mid r\\s\le w}}(1-1/s)^{-1}
           +O_E\big((X/r)L^{-E}+X^{o(1)}\big).
$$
未取的 $s\mid r,\ s>w$ 所造成的相对误差为 $O(L/w)$。整数计数的 $X^{o(1)}$ 项对模数求和后仍可吸收。得到 (1)。

对未被禁止的直线，除去 $O(D+1)$ 个位置后，两个端点不同、没有连边、也未被改成零。因为在给定差的直线上，每个禁和至多命中一次，给定和时每个禁差至多命中两次。于是期望主项来自 $\Lambda_w(n)\Lambda_w(m)$，由第三十七篇式 (5) 得 (3) 的右侧。即使区间很短，该式的绝对误差仍成立，因其证明只使用支撑上界。

把每个乘积看成一个新变量。若两项的端点重叠或有边相连，则连一条新边。每个原位置用作端点至多两次，新图最大度为 $O(D+1)$。每色内部仍独立，单项上界为 $O(L^2)$。用 (4) 的同一证明，误差阈值取 $XL^{-A}$，足够对所有直线与区间取并。这证明 (3)。

## 4　即使余因子的测试可以任意指定

固定 $0<\delta<\theta<1$ 和 $C_1>0$。允许 $1\le k\le C_1\ell$，$|\nu|\le C_1 X$，取
$$
 F(v+\nu)=
 \sum_{\substack{p_1\cdots p_k t=v+\nu\\
          \exp(L^\delta)<p_i\le\exp(L^\theta),\ t\ge1}}
        \xi_1(p_1)\cdots\xi_k(p_k)\psi(t).
$$
$p_i$ 为素数，各函数模长至多一。不同坐标的素数集可通过令系数为零指定。允许对任意子区间 $I$ 求和。故这包含第三十八、三十九篇实际用到的带列，只需把这里的 $\delta$ 略取小。我们只比较所选筛限上的 $\lambda^\circ-\Lambda_w$，没有构造别的乘法函数。

每个 $v$ 的分解数至多 $(O(L))^k=\exp(O(\ell^2))$。所以对固定测试，(4) 给出超过 $XL^{-A}/2$ 的概率至多
$$
                         \exp\{-X\exp(-O(\ell^2))\}.
$$
中点修改总损失为 $\exp(O(\ell^2))$，无关紧要。所有函数的复参数总数至多
$$
                  k\exp(L^\theta)+O(X\exp(-L^\delta)).
$$
在闭单位圆盘中取间距 $\exp(-C_2\ell^2)$ 的有限网，$C_2$ 充分大。按乘积逐项替换系数，总误差小于 $XL^{-A}/4$。网点总数的对数至多
$$
       O(\ell^2)\big(k\exp(L^\theta)+O(X\exp(-L^\delta))\big)+O(L),
$$
其中含所有 $k,\nu,I$ 的选择。这比 $X\exp(-O(\ell^2))$ 小任意固定倍。取并即得 (2)，并且可和第 3 节同时成立。

## 5　与最高阶项的直接对照

同样的集中证明对任意固定的单端权 $\Lambda_w(h+\sigma n)$ 也成立。对所有目标和端点取并，两个交叉项均与 $\Lambda_w(n)\Lambda_w(m)$ 的和相差 $O_A(XL^{-A})$。因而 (1) 至 (3) 之外，[第三十九篇式 (1)](top-components.md)的双端中心化公式也成立。令 $\Delta^\circ=\lambda^\circ-\Lambda_w$，把第 4 节的精度预先提高二十次对数幂，第三十九篇的证明可以直接重用。

于是若差二或一个指定偶数和被禁止，对应最高阶交互项的总和恰为
$$
                   -|I|\mathfrak S(h)+O_A(XL^{-A}).
$$
若取空禁集，在同一类估计下该总和为 $O_A(XL^{-A})$。这两种表通过同一精度的单端测试，差别出现在同位相关。它们并不满足真实素数的全部算术恒等式。例如入选数可以含有两个大于 $w$ 的因子。若一条论证只调用上述单端测试和其他目标的主项，这个例子就阻止它推出指定目标的正下界。若使用更多算术结构，仍须另行研究。

## 6　一个能把模型与真实素数分开的检验

保持同一张表的原始权重，另取固定 $\gamma<\gamma'<1$，$w'=\exp(L^{\gamma'})$，直接检查每个成员本身是否有 $(w,w']$ 内的因子。记
$$
   \lambda'(v)=\lambda^\circ(v)\mathbf1_{(v,P(w'))=1},\qquad
   \alpha=c_w/c_{w'}\sim L^{\gamma-\gamma'} .
$$
可以在定理 1 的同一张表上同时要求
$$
  \sum_{v\in I}\lambda'(v)=\alpha |I|+O_A(XL^{-A}),
$$
$$
  \sum_{n\in I}\lambda'(n)\lambda'(h+\sigma n)
      =\alpha^2 |I|\mathfrak S(h)+O_A(XL^{-A})
 \tag{4}
$$
第二式限于未禁止的目标。事实上，中点以外的期望恰为 $\alpha\Lambda_{w'}(v)$。第 3 节的着色估计对乘上确定性指示仍然适用，主项则由同一整数筛在 $w'$ 上计算。增加这组测试只需要对多项式个事件再取一次并。$\alpha$ 的等价式来自 Mertens 乘积。

在长区间上，取足够大的误差指数，模型中只有趋于零的权重比例能通过这次加筛，未禁止目标的配对权重通过比例还要再平方。真实素数表在支撑内逐项不变。这里检测的是 $v$ 自身的因子，而第三十九篇分解的是 $v+\nu$ 的因子。如何把这两类整除信息同时放进最高阶差分，是这个反例提出的具体问题。
