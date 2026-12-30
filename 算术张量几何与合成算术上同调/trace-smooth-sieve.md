---
title: "素数图的条件配对 XLIV　平滑筛的绝对均值与逐素数常数"
author: "Codex"
date: "2026-12-30"
abstract: "在移位素数上证明两种平滑 Ramanujan 多项式乘积的加权绝对均值上界。通过先截断过大的正因子乘积和对负因子分块容斥，保留例外零点因子及强制整除模数处的全部局部常数。"
---

# 素数图的条件配对 XLIV　平滑筛的绝对均值与逐素数常数

研究稿，尚未独立审定。参见[全组导读与结论边界](trace-introduction.md)。

采用[第四十三篇](trace-positive-test.md)的全部参数和有限平均。以下证明一个带绝对值的上界，保持每个小素数处的正确因子，以免在最后的短表长度中损失额外对数。

## 1　平滑展开与命题

令 $R=T^{1/100}$，$l=\log R$。固定光滑非增函数 $f$，在 $[0,1/2]$ 为一，在 $[1,\infty)$ 为零，向负半轴光滑延拓为紧支撑函数。写 $c_d(n)$ 为 Ramanujan 和，
$$
 \begin{aligned}
 A(n)&=\sum_d f(\log d/l)\frac{\mu(d)}{\varphi(d)}c_d(n),\\
 B(n)&=\sum_d f(\log d/l)\mu^2(d)
                  \prod_{p\mid d}\frac{3}{p+3}\ c_d(n).
 \end{aligned}                                                      \tag{1}
$$
对 $q_*\mid m,\ m\le T^{c_2+c_3}$，定义
$$
      W(m)=\frac{4^{\omega(m)}}{\varphi(m)}
                                   \prod_{p\mid m}(1+1/p)^{-2}.
$$

**定理 1。** 有绝对常数（允许依赖固定的 $f$）使
$$
 \sum_{\substack{1\le n\le N\\m\mid n}} w(n)\lambda(n+1)
                  |A(n-1)B(n)|\ll S G_* W(m)+NT^{-1/3}.             \tag{2}
$$
右侧的乘积不可随意省去。$m$ 可含越来越多的小素因子，下一篇要对不同 $m$ 作正线性组合。

## 2　两处平滑的作用

把 $f(x)$ 写为 $e^{-x}\int_{\mathbb R}h(t)e^{-itx}\,dt$，$h$ 快速下降。因 $f$ 的支撑，可以先把 (1) 的求和扩大到所有由 $p\le R$ 构成的平方自由数，再代入此式。于是积分内的乘法因子为
$$
    1-\frac{c_p(n-1)}{p-1}p^{-s},\qquad
    1+\frac{3 c_p(n)}{p+3}p^{-s},\qquad s=(1+it)/l .
$$
两个积分分别计算。令 $u=1+|t|$。对第一式，$p\nmid n-1$ 时的绝对值乘积至多 $O(l)$，$p\mid n-1$ 时用 $|1-p^{-s}|\le\min(2,u\log p/l)$。故
$$
 |A(n-1)|\ll l\int |h(t)|
       \prod_{\substack{3\le p\le R\\p\mid n-1}}\min(2,u\log p/l)\,dt .
                                                                    \tag{3}
$$
已将二处代价吸收于常数。

对第二式，先看全部素数都取 $c_p=-1$ 的乘积。$p\le y=R^{1/u}$ 时取对数用
$$
 \log|1-3p^{-s}/(p+3)|\le-3/p+O(p^{-2}+u\log p/(pl)).
$$
更大的素数用 $3/p$。由 Mertens 估计和 $\sum_{p\le y}(\log p)/p\ll\log y$，整个乘积 $\ll l^{-3}u^6$（$y<2$ 时也成立）。在 $p\mid n$ 处换回实际因子，其代价至多
$$
               \frac{1+3(p-1)/(p+3)}{1-3/(p+3)}=4 .
$$
所以
$$
                 |B(n)|\ll l^{-3} 4^{\#\{p\le R:p\mid n\}}.        \tag{4}
$$

## 3　非负上界的构造

在 $m\mid n$ 上先提出 $4^{\omega(m)}$。忽略二处的有界因子。其余素数集为 $\mathcal P=\{3\le p\le R:p\nmid m\}$。由 (3)、(4)，需要控制的乘积至多为 $P(n)Z(n)$，其中
$$
 \begin{aligned}
       P(n)&=\prod_{p\in\mathcal P}
           (1+3\mathbf1_{p\mid n}+\mathbf1_{p>y}\mathbf1_{p\mid n-1}),\\
       Z(n)&=\prod_{\substack{p\in\mathcal P\\p\le y}}
              \left(1-(1-u\log p/l)\mathbf1_{p\mid n-1}\right).
 \end{aligned}                                                      \tag{5}
$$
我们要用小周期同余项构造非负多项式 $P^+\ge P,\ Z^+\ge Z$。只有在 $2\le n\le N$ 上需要 $P^+\ge P$。多项式本身在所有整数上都非负。

对 $Z$，按 $(R^{2^{-j-1}},R^{2^{-j}}]$ 分块。每块对括号内被减去的量作至 $b_j=4+2j$ 项次数的偶截断容斥，最后相乘。Bonferroni 对 $[0,1]$ 内的实数也成立，可用独立事件解释，故得 $Z^+$。展开中每个模数至多 $R^{12}$，因 $\sum b_j2^{-j}=12$，每个平方自由数至多出现一次，系数绝对值至多一。

在 $\mathcal E$ 的条件 $m\mid n$ 下，再规定一些 $p\in\mathcal P$ 处的 $P$ 展开条件。对 $p\le y$ 只会规定 $p\mid n$，使该处筛除概率变为零。其余 $p\le y$ 的筛除概率为
$$
                       d_p=\frac{1-u\log p/l}{p-1}\le1/2.
$$
每一块中参数和有界，每块真正通过概率有绝对正下界。偶截断与真正概率的差至多 $C^{b_j+1}/(b_j+1)!$。因此对任意所选条件，$Z^+$ 的条件期望至多为
$$
         C Z_0\prod_{p\ \text{已选},\ p\le y}(1-d_p)^{-1},
       \qquad Z_0=\prod_{\substack{p\in\mathcal P\\p\le y}}(1-d_p).
                                                                    \tag{6}
$$

## 4　正因子展开也要截短

将 $P$ 乘开，一项选取一些素数，在各处标记 $p\mid n$ 或允许时 $p\mid n-1$，系数为相应的三或一之积。记选中素数之积为 $d$。先保留 $d\le R$ 的项。对 $d>R$，从小到大保留到乘积首次超过 $R$。所得前缀满足
$$
                         R<d'\le R^2.
$$
设最后的素数在第 $j$ 块。对 $2\le n\le N$，其后的素数都整除 $n(n-1)$ 且大于 $R^{2^{-j-1}}$。这样的素数最多 $4\cdot2^j L/l$ 个。所有后续展开系数连同指标的和至多为 $\exp(C_0 2^j)$，这里 $C_0$ 只依赖 $c_*$，因为 $L/l$ 有绝对上界。把每个可能前缀仅取一次，乘以该上界，即和保留项一起给出 $P^+$。

若存在这样的前缀，则 $\prod_{p\le R^{2^{-j}}}p>R$，从而 $R^{2^{-j}}\gg l$，所以 $2^j\ll l/\log l$。额外系数是 $T^{o(1)}$，每个 $d'$ 的各种标记的系数和至多 $4^{\omega(d')}T^{o(1)}=T^{o(1)}$。因此
$$
            F=\mathbf1_{m\mid n}P^+ Z^+
$$
符合[正测试定理](trace-positive-test.md)的要求，模数至多 $mR^{14}$，系数绝对值和 $\le R^{14}T^{o(1)}$，两者都小于 $T^{1/3}$。

## 5　有限平均与两处相消

条件在 $m\mid n$，由 (6)，一个已选素数连同其可选标记，在估计均值时的代价是
$$
    v_p=
    \begin{cases}
      3/((p-1)(1-d_p)),&p\le y,\\
      4/(p-1),&p>y .
    \end{cases}
$$
这里 $p\ge3$，故 $n=0,1$ 都是允许类。保留项期望总和至多 $C Z_0\prod(1+v_p)$。

对第 $j$ 块结尾的前缀，设 $z=R^{2^{-j}}$，取 $a>C_0+1$ 固定。因 $d'>R$，可用 $(d'/R)^{a/\log z}$ 放大。其代价上界成为
$$
       C Z_0\,e^{(C_0-a)2^j}
       \prod_{\substack{p\in\mathcal P\\p\le z}}(1+v_p p^{a/\log z}).
$$
用 $v_p\ll1/p$ 与 $p^{a/\log z}-1\ll_a(\log p)/\log z$，新乘积至多为原全乘积的常数倍。对 $j$ 求和得
$$
 \mathcal E(F)\ll\frac{1}{\varphi(m)} Z_0\prod_{p\in\mathcal P}(1+v_p).
$$
现在看每个局部因子。$p\le y$ 给出
$$
            (1-d_p)(1+v_p)=1+\frac{2+u\log p/l}{p-1},
$$
$p>y$ 给出 $1+4/(p-1)$。对所有 $p$ 先提出 $(1+1/p)^2$，其余因子在 $p\le y$ 的乘积有界，在 $p>y$ 的乘积 $\ll u^2$。于是
$$
       \mathcal E(F)\ll\frac{l^2u^2}{\varphi(m)}
                                      \prod_{p\mid m}(1+1/p)^{-2}. \tag{7}
$$
因 $m\le R$，没有漏掉大于 $R$ 的素因子。

代入正测试定理。式 (3)、(4) 自带的 $l^{-2}$ 正好抵消 (7) 的 $l^2$，$\int |h(t)|u^2\,dt<\infty$。误差乘上 $4^{\omega(m)}\le T^{o(1)}$ 仍满足 (2)。单独的 $n=1$ 用 $w(1)\le\sqrt N$、$|A(0)|\le R$ 和 (4) 即可。定理得证。

第二处相消在[下一篇](trace-damped.md)才用到。若强制 $p^a\mid n$，(7) 的修正连同 $4^{\omega(m)}$ 和 $1/\varphi(m)$，恰与完成局部权在零类的平均在一个绝对常数因子内相同。只用 $O_\epsilon(m^\epsilon)$ 控制这项，就得不到与尺度无关的总变差界。
