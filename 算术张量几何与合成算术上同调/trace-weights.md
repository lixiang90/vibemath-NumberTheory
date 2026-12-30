---
title: "素数图的条件配对 VI　带局部因子的短变量筛"
author: "Codex"
date: "2026-12-30"
abstract: "同时估计互异边上的素数、边差的除数权和两端坐标的碰撞。证明固定斜率经过归一化后，上界常数不随它增大。由此得到辅助素数权的四次 Fourier 矩估计。"
---

# 素数图的条件配对 VI　带局部因子的短变量筛

研究稿，尚未独立审定。参见[全组导读与结论边界](trace-introduction.md)。

对一个固定步长 $t$，同一列中有多少对素数相隔 $t$ 步？上界中会有 $\prod_{p\mid t}p/(p-1)$。若还要求同一个 $t$ 同时适用于许多列，就会遇到它的高次幂。本篇证明这些权可以在闭路估计中一并保留。

## 1　一次式与局部权

设 $H\longrightarrow\infty$，$D=\log(2H)$。在固定维数 $r$ 的边长 $O(H)$ 的整数盒内取 $\mathbf n$。以下 $\langle f\rangle$ 表示 $H^{-r}\sum_{\mathbf n}f(\mathbf n)$，不要求其为概率平均。固定非负整数 $k$ 和整数 $A\ge1,\ b$，满足 $(A,b)=1$。文中的上极限均先固定 $A,b$ 再取 $H\to\infty$，常数与 $A,b$ 无关。置
$$
 g_q(n)=\prod_{\substack{p\mid n\\p\nmid q}}(1-1/p)^{-1}
 \quad(n\ne0),\qquad g_q(0)=0,\qquad g=g_1.
$$
考虑 $e$ 个整数一次式 $l_j$。每个线性部分有一个系数为 $\pm1$，任意两个线性部分有一个二阶子式为 $\pm1$。在盒上 $|l_j|\ll H$。典型例子是简单图每条边取两个顶点变量的和或差，再加常数。允许 $e=0$。定义
$$
    \mu_*(\mathbf n)=\prod_{j=1}^e\frac{\varphi(A)}A
                                \lambda(A l_j(\mathbf n)+b),
 \tag{1}
$$
其中 $\lambda$ 只在素数处取其对数，其他整数处取零。若用 $|l_j|$ 代替 $l_j$，可按每条边的符号分别上估。

再取固定个数的一次式
$$
     \Delta_i=h_i+q_i L_i(\mathbf n),\qquad q_i\ge1,
$$
每个 $L_i$ 都有一个系数为 $\pm1$，允许它与某条受检的边线性相关。假设 $|\Delta_i|\le\exp(C H)$，常数 $C$ 固定。$q_i,h_i$ 可以随 $H$ 变化。

**引理 1。** 对 $G=\prod_i g_{q_i}(\Delta_i)^k$，有
$$
       \limsup_{H\to\infty}\langle\mu_*G\rangle\ll1 .
 \tag{2}
$$
把每个乘积截在 $p\le Y$ 得 $G_{\le Y}$，零点仍取零，则对固定 $Y\ge2$ 有
$$
  \limsup_{H\to\infty}\langle \mu_* (G-G_{\le Y})\rangle\ll 1/Y .
 \tag{3}
$$
常数依赖盒的上界、$C$、维数、一次式个数和 $k$。以下证明中的估计对允许变化的系数和截距一致。

## 2　先加一道同余条件

对一个 $\Delta=h+q L_0$，取平方自由 $l\le H^{1/10},\ (l,q)=1$。我们先证
$$
   \left\langle\mu_*\,\mathbf1_{l\mid\Delta}\right\rangle
            \ll\frac1l\left(\frac l{\varphi(l)}\right)^e+O(H^{-1/3}).
 \tag{4}
$$
这里包括 $l=1$。盒可先放大成边长 $\asymp H$ 的盒。若某个素数值不超过 $Z=H^{1/50}$，解出一次式中的一个变量即可将其贡献估为 $O((Z+1)D^e/H)$。固定 $A,b$ 后最终 $\lambda(A l_j+b)\le 2D$。

其余部分用[第三篇 (5)](trace-sieve.md) 的组合筛，筛到 $Z$，水平 $H^{1/5}$，略去 $p\le2e$ 或 $p\mid Al$ 的素数。在未略去的素数处，各零条件两两独立，故禁集密度为 $e/p+O_e(p^{-2})$。在条件 $l\mid\Delta$ 下，模 $l$ 的精确密度为 $1/l$。对筛中同时出现的模数 $s\le H^{1/5}$，$(l,s)=1$，按模 $ls$ 的整盒计数，归一化边界误差为 $O(ls/H)$。筛前基数可按实际值计，代替它的主项时另付 $O(l/H)$。全部舍入成本在乘对数权前为 $O(l H^{-3/5})$。Mertens 估计将筛余的主项上估为
$$
         \ll \frac1{lD^e}
                 \left(\frac A{\varphi(A)}\frac l{\varphi(l)}\right)^e .
$$
乘回 $(2D\varphi(A)/A)^e$ 即为 (4)。当同余条件强迫某个一次式被小素数整除，上界仍合法，因为筛中已经略去 $p\mid l$ 的条件。

## 3　高次权与尾部

先处理一个 $\Delta$。因 $|\Delta|\le\exp(CH)$，非零时 $p>H$ 的倒数和为 $O_C(1/\log H)$。只须考虑 $p\le H$。对 $\Delta\ne0$，局部权的 $k$ 次方展开成
$$
    \sum_{\substack{l\mid\Delta,\ (l,q)=1\\
                      l\mid\prod_{p\le H}p}} a_l,\qquad
    a_p=(1-1/p)^{-k}-1,\qquad
       0\le a_l\le C_k^{\omega_0(l)}/l ,
$$
其中 $a_l$ 按平方自由数乘性定义，$\omega_0$ 计不同素因子。全体系数和 $\ll_k D^{O_k(1)}$。

对 $l>H^{1/10}$，用 $\mu_*\ll_e D^e$ 及单个变量上 $O(H/l+1)$ 的选择数，所有大 $l$ 的贡献趋零。对 $l\le H^{1/10}$ 用 (4)，误差仍趋零，主项总和至多常数倍的
$$
          \prod_p\left(1+\frac{a_p}p
                       \left(\frac p{p-1}\right)^e\right)\ll_{e,k}1 .
$$
含某个 $p>Y$ 的项的总和为 $O_{e,k}(1/Y)$。这证明单个一次式的两个结论。多个一次式的 (2) 由 Hölder 不等式直接得到，以 $\mu_*$ 作共同的正权。

为证明多式的 (3)，在非零点令 $u_i$ 为第 $i$ 个因子的 $p\le Y$ 部分，$v_i$ 为 $p>Y$ 部分。则
$$
     0\le G-G_{\le Y}=G\left(1-\prod_i v_i^{-1}\right)
                    \le G\sum_i(1-v_i^{-1}).
$$
单用 Cauchy 不等式会损失一半尾部指数。这里还可以直接把所有因子同时展开。若所选平方自由数的最小公倍数为 $l$，则每个 $p\mid l$ 至少要求一个 $p\nmid q_i$ 的式子模 $p$ 为零。只保留其中一个条件，每个素数可保留不同的式子。模 $l$ 的密度仍为 $1/l$，故 (4) 仍适用。对于大 $l$，若某一个所选除数大于 $H^{1/(10s_0)}$，其中 $s_0$ 是式子个数，就只留那一个除数的条件，沿它的单位系数变量作舍入，其余系数和至多为对数幂。这覆盖了 $l>H^{1/10}$ 的所有情况。固定最小公倍数的全部系数和为至多 $\prod_{p\mid l}((1+a_p)^{s_0}-1)$，故小 $l$ 仍有同样的欧拉积尾估计。遇到任何 $\Delta_i=0$ 的点在 (3) 两边皆取零，作上界时可以放宽整除条件。引理得证。

## 4　四次矩和适用于闭路的形式

置 $M=8H$，在 $\mathbb Z/M\mathbb Z$ 上用中心代表元。设 $k_0(t)$ 支撑在 $0<|t|\le H$，且
$$
     |k_0(t)|\le C_0\frac{\varphi(A)}A
                         \lambda(A|t|+b)g(t)^k .
$$
则对归一化 Fourier 系数 $c_j=M^{-1}\sum_t k_0(t)e(-jt/M)$ 有
$$
                   \limsup_{H\to\infty}\sum_j |c_j|^4\ll_k C_0^4.    \tag{5}
$$
确实，展开四次矩得到四个变量的加法能量。取三个变量 $t_1,t_2,t_3$，第四个为 $t_1-t_2+t_3$，同余式不会绕回，因为 $4H<M$。四个线性部分任意两行都有二阶子式为 $\pm1$，用 (2) 即可。

现在回到第二篇的闭路。记 $\mathcal E$ 为合并后简单图的代表边集，$t_e=j-\sigma i$。允许以下更大的一类核，在 $t=0$ 处也可有值
$$
                 |k_1(t)|\le C_2+|k_0(t)| .
$$
对固定 $Z_0\ge2$，以第三篇 $S_r$ 的记号，有
$$
 \begin{aligned}
 \limsup\ H^{-r}\sum_{\rm indices} S_r(z)
                 \prod_{e\in\mathcal E}|k_1(t_e)|
            &\ll (1+C_0+C_2)^e,\\
 \limsup\ H^{-r}\sum_{\rm indices} |S_r(z)-S_r(Z_0)|
                 \prod_{e\in\mathcal E}|k_1(t_e)|
            &\ll (1+C_0+C_2)^e/Z_0 .                              \tag{6}
 \end{aligned}
$$
上极限沿第三篇 (1) 的范围，$z\to\infty$，隐常数可依赖 $m,k,c$。这里 $e$ 在幂次中指代表边总数。

为核实 (6)，对每对不同位置的截距差 $\Delta$，第三篇给出 $|\Delta|\ll_c X\le\exp(O_c(H))$。对 $p>2m$，局部因子最多付 $1+O_m(p^{-2})$，另在每个碰撞处付 $1+O_m(p^{-1})$。故 $S_r(z)$ 受常数倍的 $\prod_\Delta g_q(\Delta)^{C_m}$ 控制。对两种截断的差，先拿出 $O_m(1/Z_0)$ 倍的同一上界，余下由碰撞权中含某个 $p>Z_0$ 的展开项控制。可将 $C_m$ 取为足够大的正整数。小于等于 $2m$ 的有限部分直接上估，若 $Z_0<2m$ 则扩大常数。展开每个 $C_2+|k_0|$ 并用 (2)、(3) 即得 (6)。只取部分受检边时也满足线性部分的要求。

若要对原闭路中全部 $m$ 条边取绝对值，每条未保留的边可用
$$
       |k_1(t)|\le O((1+C_0+C_2)D)(1+g(t)^k)
$$
上估。额外局部权仍由 (2) 控制。此时在 (6) 第一行多付 $O((1+C_0+C_2)D)^{m-e}$。这正好是[第二篇 (5)](trace-cycles.md)允许的代价。

## 5　单条列的同位移上界

设 $1\le q\le X^{1-\eta},\ N=X/q$，$a$ 为可逆类。令
$$
  0\le f(n)\le\delta_q^{-1}\lambda(a+qn)\mathbf1_{1\le a+qn\le X},
       \qquad R_f(t)=N^{-1}\sum_n f(n)f(n+t).
$$
取代表元 $1\le a\le q$。则
$$
           N^{-1}\sum_n f(n)\ll_\eta1,\quad
           R_f(0)\ll_\eta B,\quad
           R_f(t)\ll_\eta g_q(t)\quad (0<|t|\le N).                 \tag{7}
$$
第一条由 Brun–Titchmarsh 不等式或一维上界筛，第二条由 $f\le B$。最后一条筛去 $p\le N^{1/40},\ p\nmid q$ 时两个数的零点。通常有两个禁类，$p\mid t$ 时有一个。若模二全禁，则除了一个端点为二的情形外没有这样的对。一般情形用第三篇 (5) 取水平 $N^{1/4}$，未加权筛余上界为
$$
       \ll \frac{N}{(\log N)^2}\delta_q^2
                 \prod_{\substack{p\mid t\\p\nmid q}}(1-1/p)^{-1}
                      + O(N^{1/2}).
$$
这是因为 $(1-2/p)\le(1-1/p)^2$，单根处只留一个因子。小素数端点至多 $2N^{1/40}$ 对，乘回 $B^2$ 并用 $\log N\ge\eta\log X$ 即得 (7)。

[下一篇](trace-positive.md)把 (5) 和 (6) 用在逐次加入新的素数列时。它只需按阈值取出有限个大的正 Fourier 系数。
