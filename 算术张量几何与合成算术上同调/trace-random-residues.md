---
title: "素数图的条件配对 XVIII　大模数一条列内的有限矩模型"
author: "Codex"
date: "2026-12-30"
abstract: "在除少量例外外的大模数和可逆类上，任意固定阶短平移矩可由两个有限随机步骤计算。先在小素数处抽剩余类，再在允许的位置独立取 Bernoulli 变量。证明适用于重复位置的矩、区间截取、事后选取的系数，并给出短段和的均方及高次矩。"
---

# 素数图的条件配对 XVIII　大模数一条列内的有限矩模型

研究稿，尚未独立审定。参见[全组导读与结论边界](trace-introduction.md)。

采用[第十七篇](trace-shared-table.md)的 $X,Q,q,\eta$，特别是 $X^{5/8+\eta}\le Q\le X^{1-\eta}$。写
$$
     L=\log X,\quad \ell=\log L,\quad N=X/q,\quad
     \delta_q=q/\varphi(q),\quad B=L/\delta_q .
$$
以下估计依赖第十七篇采用的 [Teräväinen 定量短区间预印本](https://arxiv.org/pdf/2610.03707v2#page=2)。没有假设 EH。

## 1　随机模型及适用的测试

固定 $A,K>0$ 和正整数 $m$，可以先提高 $A$。选充分大的固定 $F$，取 $z=L^F$。对每个 $p\le z,\ p\nmid q$ 独立均匀取 $U_p\bmod p$。在整数位置 $t,\ |t|\le L^K$ 上定义
$$
       C_t=\prod_{\substack{p\le z\\p\nmid q}}
            \frac{\mathbf1_{U_p+t\ne0\bmod p}}{1-1/p}.              \tag{1}
$$
给定 $X^{9/10}\le x\le X$，置 $B_x=\log x/\delta_q$。给定全部 $U_p$ 后，再在各个**不同**位置独立抽取
$$
            Z_t=B_x\,\mathbf1_{\mathcal E_t},\qquad
                  \mathbb P(\mathcal E_t\mid U)=C_t/B_x.           \tag{2}
$$
这里 $0\le C_t\ll_F\ell$，$B_x\gg L/\ell$，所以这是概率。重复读取一个位置时，必须使用同一个 $\mathcal E_t$。

对实际整数 $n\equiv b\bmod q$，$b$ 是可逆类，定义
$$
     z_t(n)=\lambda(n+qt)/\delta_q,\qquad
     c_t(n)=\prod_{\substack{p\le z\\p\nmid q}}
           \frac{\mathbf1_{p\nmid n+qt}}{1-1/p}.
$$
实际素数权按定义在正整数上取值，不在 $X$ 处另作截断。

**定理 1。** 除去 $O(Q L^{-A})$ 个模数后，每个保留模数删去 $O(q L^{-A})$ 个类。对保留的可逆类，任一总次数不超过 $2m$ 的单项式 $\Phi$，变量来自 $z_t,c_t$，任一区间 $I\subseteq [X^{9/10},X]$，均有
$$
 \boxed{\displaystyle
     \frac1N\sum_{n\in I,\ n\equiv b\bmod q}
                        \Phi(z_t(n),c_t(n))
       =\frac1X\int_I \mathbb E\Phi(Z_t,C_t)\,dx+O(L^{-A}).}        \tag{3}
$$
将 $z_t$ 或 $Z_t$ 换成相应的素数指示或 $\mathbf1_{\mathcal E_t}$ 也成立。例外删去后，对系数绝对值和为 $M$ 的多项式，误差至多 $O(ML^{-A})$，系数可事后选择。

这是有限阶矩的一致比较。它不提供整个长 $L^K$ 的向量在总变差距离下的逼近。

## 2　证明

先去掉 $[1,X]$ 两端长 $3q(1+L^K)$ 的部分，损失是 $O(X^{-\eta}L^{O_{K,m}(1)})$。为处理对数变化，也可去掉 $n\le 3X^{1-\eta/2}$，损失仍省固定幂。其余范围有 $\log(n+qt)=\log n+O(X^{-\eta/2}L^K)$。

在一个位置上有
$$
           z_t(n)^j=
            \left(\frac{\log(n+qt)}{\delta_q}\right)^{j-1} z_t(n)
                       \qquad(j\ge1).
$$
同时出现 $c_t(n)$ 时，在 $z_t(n)$ 非零的位置它恰为 $\prod_{p\le z,p\nmid q}(1-1/p)^{-1}$。因此可把每个涉及素数权的位置化成一次幂，其他位置上 $c_t$ 的幂次也只需保留一次及常系数。按区间分部求和处理 $(\log n)^{j-1}$ 及可能的倒数。对剩下的各不同位置应用[第十七篇定理 1](trace-shared-table.md)，把 $z_t$ 换成 $C_z(n+qt)/\delta_q$。该式与 $c_t(n)$ 只差因子
$$
                 \prod_{p\mid q,\ p>z}(1-1/p)=1+O(L/z).
$$
我们可以预先将 $F$ 及第十七篇的精度取得足够大，吸收任意已指定的对数幂损失。对单独出现的 $c_t$ 同理，使用可逆类上它与 $C_z$ 的精确比例。

最后将整列上有限筛指标的平均换成 (1)。在 $n=b+qi$ 上，$p\nmid q$ 时，禁去的条件是 $i+b/q+t\equiv0\bmod p$。对每个素数至多 $2m$ 个禁类。按违反的素数个数作 Bonferroni 截断，阶数 $\lceil C\log L\rceil$。独立均匀模型下相邻阶之差至多
$$
        \frac{(2m\sum_{p\le z}1/p)^{j}}{j!},
                  \qquad j=\lceil C\log L\rceil .
$$
实际展开有至多 $(2mz)^{j+1}=X^{o(1)}$ 个类，每类取整成本至多一。$N\gg X^\eta$ 故归一化后可任意节省对数幂。若某个素数处全禁则两边都为零。由中国剩余定理和分部求和得到相应积分。

给定 $U$ 后，$\mathbb E[Z_t^j\mid U]=B_x^{j-1}C_t$，各不同位置的条件期望相乘。正好是上述重复位置计算所给的表达式。真素数指示只需在预处理时除以对数。证毕。

## 3　任意测试系数的高次矩

给实际复系数 $a_t$，至多 $H$ 个非零，$|a_t|\le1$，其位置仍在上述范围。由 (3) 有
$$
 \frac1N\sum_{n\in I,\ n\equiv b\bmod q}
       \left|\sum_t a_t(z_t(n)-c_t(n))\right|^{2m}
      \ll_m \ell^{m}\big((BH)^m+B^{2m}\big)+O(L^{-A}).              \tag{4}
$$
这里和下文的精度先按多项式展开项数提高过，隐常数也允许依赖 $F$。在模型中先条件于 $U$。有一次幂出现的孤立位置期望为零。若剩下 $v$ 个不同位置，每个重数至少二，$v\le m$。每个重数 $j\ge2$ 的绝对中心矩至多 $O_m(B^{j-1}C_t)$。总计至多
$$
                  \ll_m\sum_{v=1}^m H^v B^{2m-v}(C_F\ell)^v .
$$
这就给出 (4)。系数可以在看到整条列后选取，不必对它们作并集估计。

## 4　连续区间的中心可以直接取一

若 $\mathcal T$ 为 $H$ 个连续整数，另有
$$
     \frac1N\sum_{n\in I,\ n\equiv b\bmod q}
        \left|\sum_{t\in\mathcal T}(z_t(n)-1)\right|^{2m}
            \ll_m (BH)^m+B^{2m}+O(L^{-A}).                         \tag{5}
$$
这里没有额外的 $\ell^m$。令 $R=\prod_{p\le z,\ p\nmid q}p$。模型中 $\sum_{\mathcal T} C_t$ 就是一个均匀随机起点的长 $H$ 区间内模 $R$ 单位个数乘 $R/\varphi(R)$。由 [Montgomery–Soundararajan 定理 1 及式 (10)–(15)](https://arxiv.org/pdf/math/0409258#page=4)，
$$
     \mathbb E\left|\sum_{t\in\mathcal T}C_t-H\right|^{2m}
                               \ll_m H^m \ell^{O_m(1)}.             \tag{6}
$$
具体地，其二阶量 $V_2$ 至多 $O(HR/\varphi(R))$。在该文式 (13) 对每个 $d>1$ 将约分类放宽为全部非零类，指数和平方之和至多 $dH$，再用 $\sum_{d\mid R}\mu^2(d)d/\varphi(d)^2\ll R/\varphi(R)$ 即得。更高阶按该文式 (15) 使用 $R/\varphi(R)\ll_F\ell$。$R=1$ 或 $H=1$ 的情形直接成立。

在 (4) 的模型证明中，$v$ 个位置的 $C_t$ 乘积求和至多是 $(\sum_{\mathcal T} C_t)^v$。由 (6) 其期望为 $O_m(H^v+H^{v/2}\ell^{O_m(1)})$。若 $H\ge B^{1/2}$，后项可吸收进前项。若 $H<B^{1/2}$，(4) 的模型估计直接给 $O_m(B^{2m})$，因为 $H\ell=o(B)$。两种情形再加 (6) 即得 (5)。

(5) 中的中心一对应已除去 $q/\varphi(q)$ 的真素数权。若 $\mathcal T$ 只含素数，该中心一般会随起点改变。[下一篇](trace-high-moments.md)给出可控的有限处近似。[EH 应用](../Elliott–Halberstam/trace-observables.md)讨论这些估计如何允许从任意一条列出发。
