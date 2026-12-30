---
title: "加法图与 EH V　只须少数邻居的单侧素数配对检验"
author: "Codex"
date: "2026-12-30"
abstract: "给每个可逆剩余类分配一张共用的平移或反射表。把两列内的配对减去两列间的配对，不读对角项，不引入合数权。证明 EH 等价于一个单侧上界。每个类只须在表中找到任意预定负对数幂比例的有利方向，每个方向只须找到一个有利的大素数层。"
---

# 加法图与 EH V　只须少数邻居的单侧素数配对检验

[第二篇](graph-dispersion.md)用同一列的非对角素数配对检验 EH，其中只求一侧上界的版本还用了补权。本篇改用两条真素数列。把两条列自身的配对相加，减去两列之间的配对。对这个差，只须防止它过大。反射时被减去的是接近指定和的配对，平移时被减去的是接近指定差的配对。

如果只比一对列，两条同样异常的列可能给出很小的差。为此先选一张公共表，把所有可逆类连成图。每个顶点可以独立放弃绝大多数比较，留住的边仍能通向正常的类。这一步使单侧的局部信息足以恢复逐模最大误差。

## 1　公共表与两种图

固定 $1/2<\theta<1$，$X$ 为大整数，$L=\log X,\ \ell=\log L$。取
$$
   Q_*=\sqrt X e^{-\ell^2},\qquad
   Z=\lfloor X^{(1+\theta)/2}\rfloor .
$$
把 $(Q_*,X^\theta]$ 分为 $(Q,2Q]$，末段与原范围取交。记 $N=\lceil 6X/Q\rceil$。固定任意常数 $C>0$，令
$$
   \alpha=L^{-C},\qquad \delta=L^{-C-2},\qquad
   m=\lceil L^{2C+7}\rceil,\qquad k=\lceil\alpha m\rceil .
$$
取互异整数 $z_1,\ldots,z_m\in[-Z,Z]$。置 $e(t)=\exp(2\pi i t)$。要求
$$
 \begin{aligned}
 &\max_{\substack{Q_*<q\le X^\theta\\1\le v<q}}
            \left|\frac1m\sum_{j=1}^m e(vz_j/q)\right|\le\delta,\\
 &\#\{j:(d+z_j,q)=1,\ d+z_j\not\equiv a\bmod q\}\ge k
       \quad (Q_*<q\le X^\theta,\ a,d\bmod q).
 \end{aligned}
 \tag{1}
$$
每个类和每个模数都用同一张表。可以在下列两种方案中任取一种。

* 平移取 $\sigma=1,\ h_j=2+z_j$。
* 反射取 $\sigma=-1,\ h_j=Y+z_j$，其中 $Y$ 可取 $X$，也可取当前端点 $y$ 的整数部分。

更一般地，对于每个 $q,y$，可以任选一个公共的 $\sigma$ 和公共整数中心 $h_*\in[0,X]$，置 $h_j=h_*+z_j$。一旦选定，在这个图中不再随顶点而变。把可逆类 $a$ 指向
$$
                        b=\sigma a+h_j\bmod q .
$$
只保留 $b$ 可逆且 $b\ne a$ 的标号 $j$，记其集合为 $D(a)$。按标号计数，即使不同标号给出相同邻居。条件 (1) 保证 $|D(a)|\ge k$。

**引理 1。** 满足 (1) 的表存在。还可要求某个 $z_j=0$。

**证明。** 独立均匀抽取 $m$ 次。每个非平凡字符的期望由几何级数至多为 $O(q/Z)=o(\delta)$。每个 $(a,d,q)$ 的第二行事件在单次抽取中的概率为 $\varphi(q)/q+O(1/q+q/Z)\gg1/\log\log(3X)$，远大于 $\alpha$。对实部、虚部及指示量应用有界差估计，例如[第七篇式 (7)](../算术张量几何与合成算术上同调/graph-models.md)，失败概率至多 $O(\exp(-c m\delta^2))$，足以对全部多项式个选择作并集估计。重复概率 $O(m^2/Z)=o(1)$。预先固定一个零只改变各平均 $O(1/m)$，在余下抽样中留出一半余量即可。证毕。

## 2　只读取不同素数之间的配对

对每个精度 $A\ge1$，置
$$
           B=A+12,\qquad P=N/L^{B+3}.
$$
在每个二倍段取[交数理论第八篇定理 1](../算术张量几何与合成算术上同调/graph-sparse.md)的素数表 $\mathcal P_Q\subset(P,2P]$，长度 $O_B(L^B\log N/\ell)$。也可以直接取该区间的全部素数。下面的最小值在扩大表时只会减小，而所用的下界对每个 $p$ 都成立。

固定 $q,a,y$ 和 $j\in D(a)$。取 $1\le a\le q$，对 $i\in\mathbb Z$ 记
$$
 \begin{aligned}
       n_i&=a+qi,\qquad v_i=\sigma n_i+h_j,\\
       f_i&=\lambda(n_i)\mathbf1_{1\le n_i\le y},\qquad
       g_i=\lambda(v_i)\mathbf1_{1\le v_i\le y},\qquad x_i=f_i-g_i .
 \end{aligned}
 \tag{2}
$$
$\lambda(n)$ 在素数处取 $\log n$，其余处为零。两端各自截取，不能只取同时落在区间内的指标。所有非零项可放入一段 $N$ 个连续的指标，因为 $-Z\le h_j\le X+Z$。整体平移不改变以下量。

定义
$$
 \begin{aligned}
 J_p(x)
   &=p\sum_{\substack{i\ne l\\p\mid l-i}}
             (f_i f_l+g_i g_l-f_i g_l-g_i f_l),\\
 W(q,a,y,j)&=\min_{p\in\mathcal P_Q}\big(J_p(x)\big)_+,\\
 W_q&=\max_{(a,q)=1}\sup_{0\le y\le X}
       \operatorname{ord}_k\{W(q,a,y,j):j\in D(a)\}.
 \end{aligned}
 \tag{3}
$$
这里 $t_+=\max(0,t)$，$\operatorname{ord}_k$ 取从小到大第 $k$ 个值。等价地，只须找到任意 $k$ 个不同标号，每个标号再分别选择一个可用素数。选择可以依赖该类和端点。

所有四种乘积只计**两个不同的真素数**。同列项的差为非零的 $tqp$，跨列项满足 $v_l-\sigma n_i=h_j+\sigma tqp$，$t=(l-i)/p$。因 $b\ne a$，不同列不会使用同一个素数。且 $1\le|t|\le L^{B+3}$。既没有单点项，也没有以未知的列质量作中心。

**定理 2。** 固定上述任意 $C>0$，任选满足 (1) 的公共表，任选第 1 节许可的方向与中心。写
$$
 E_q(X)=\max_{(a,q)=1}\sup_{0\le y\le X}
         \left|\sum_{\substack{n\le y\\n\equiv a\bmod q}}\lambda(n)
                                   -y/\varphi(q)\right|.
$$
以下两组估计等价。
$$
 \begin{aligned}
  &\sum_{q\le X^\theta} E_q(X)\ll_A XL^{-A}
                                  &&(\text{每个 }A\ge1),\\
  &\sum_Q\frac1N\sum_{q\in(Q,2Q]\cap(Q_*,X^\theta]} W_q
                              \ll_A XL^{-A}
                                  &&(\text{每个 }A\ge1).
 \end{aligned}
 \tag{4}
$$
常数也可依赖 $\theta,C$。第二行的素数表按该行所用的 $A$ 取定。这个等价不要求猜测任何局部常数。对固定 $\theta$，两边保持相同的指数。

## 3　局部上界怎样传递

记 $m_q(a,y)$ 为 (4) 前定义的素数和，$\Delta=m_q(a,y)-m_q(b,y)$。由于 (2) 遍历两条完整的列，$\sum x_i=\Delta$。对任何 $p$，
$$
 J_p(x)+p\sum_i x_i^2
        =p\sum_{r\bmod p}\left|\sum_{i\equiv r\bmod p} x_i\right|^2
        \ge \Delta^2.
 \tag{5}
$$
又 $\sum_i x_i^2\ll NL^2$。第八篇式 (6) 给出至少一个 $p$ 的反向近似，因此
$$
            |W(q,a,y,j)-\Delta^2|\ll N^2 L^{2-B}.
 \tag{6}
$$
特别地，若 (4) 第一行成立，则 $W_q\le4E_q(X)^2+O(N^2L^{2-B})$。由 $E_q(X)\ll NL$ 及 $\sum_Q\sum_q N\ll XL$，按第一行多取两阶精度，得到第二行。

反向传递要用 (1)。固定 $q,y$，从每个顶点出发，只保留任意 $k$ 个满足 $W(q,a,y,j)\le W_q$ 的标号。这些选择可以完全不同。若 $S$ 是已经可达的顶点，$T$ 是再走至多一步可达的顶点，则
$$
       \alpha |S|\le \frac1m\sum_{a\in S}\sum_{j=1}^m
                    \mathbf1_T(\sigma a+h_*+z_j)
              \le \frac{|S||T|}q+\delta\sqrt{|S||T|}.
 \tag{7}
$$
右边由模 $q$ 的 Fourier 反演及 Cauchy 得到。具体地，表平均在常数方向为一，在其垂直空间的算子范数由 (1) 控制。反射和平移均为保持常数的酉变换。计算在全部剩余类上进行，非单位位置的集合指示取零。

若 $|T|<\alpha q/2$，则 $|T|\ge(\alpha/(2\delta))^2|S|=L^4|S|/4$。故从任何顶点出发，在 $O(L)$ 步内可达至少 $\alpha q/2$ 个类。每一步沿所保留的边，由 (6) 损失至多
$$
                    \sqrt{W_q}+O(NL^{1-B/2}).
 \tag{8}
$$
若已知除少于 $\alpha q/2$ 个类外，其余类都有误差 $\le NL^{-D}$，则每个顶点都可走到至少一个这样的类。这时
$$
                E_q(X)\ll L\sqrt{W_q}+NL^{2-B/2}+NL^{-D},
 \tag{9}
$$
前提是这批正常类的估计对所有端点成立。路径本身可以逐端点重选。

## 4　不借助 EH 找到正常类

**引理 3。** 对任意固定 $D>0$，每段除 $O_D(Q L^{-D})$ 个模数外，每个模数除 $O_D(q L^{-D})$ 个可逆类外，均有
$$
                \sup_{0\le y\le X}|m_q(a,y)-y/\varphi(q)|
                           \le NL^{-D}.
 \tag{10}
$$
这里允许的常数还依赖 $\theta$。仅靠这个结论无法控制单独一条最坏的列。

**证明。** 以下给出只用有理频率和大筛的证明。固定端点 $y$，用[第二篇式 (9)](graph-dispersion.md)的
$$
    w_R(n)=\sum_{r\le R}\frac{\mu(r)}{\varphi(r)}c_r(n),\qquad
    F(n)=(\lambda(n)-w_R(n))\mathbf1_{[1,y]}(n).
$$
给定任意 $J$，可以取充分大的 $R=L^{F_0}$ 使
$\sup_\xi|S_F(\xi)|\ll XL^{-J}$，且 $\sum_n|F(n)|^2\ll XL^2$，其中 $S_F(\xi)=\sum_n F(n)e(n\xi)$。按剩余类正交性，
$$
 \frac1Q\sum_q\frac1q\sum_{a\bmod q}
   \left|\frac qX\sum_{n\equiv a\bmod q} F(n)\right|^2
        =\frac1{QX^2}\sum_q\sum_{v\bmod q}|S_F(v/q)|^2 .
 \tag{11}
$$
把右边按约分后的分母 $r$ 分组。每个频率重数至多 $2Q/r$。对 $r\le L^K$，用上确界得 $O(L^{K-2J})$。对 $R_1<r\le2R_1$，由[大筛不等式](https://personal.science.psu.edu/rcv4/LargeSieve.pdf#page=3)，贡献至多
$$
                 \ll L^2(1/R_1+R_1/X).
$$
自 $L^K$ 起按二倍段累加，利用 $Q\le X^\theta$，先取 $K$ 大、再取 $J$ 大，可省任意指定的对数幂。

对可逆 $a$，将 $w_R$ 在一条列上相加，得
$$
 \sum_{\substack{n\le y\\n\equiv a\bmod q}} w_R(n)
  =\frac yq\sum_{\substack{r\mid q\\r\le R}}\frac{\mu^2(r)}{\varphi(r)}
                                      +O(R^2+1).
$$
因为 $r\mid q$ 时 $c_r(a)=\mu(r)$，其余频率沿列平均为零，几何级数截断的代价每个分母至多 $O(r)$。补全的主项为 $y/\varphi(q)$。所漏系数在 $q$ 上的平均至多
$$
          2\sum_{r>R}1/(r\varphi(r))\ll R^{-1/2}.
$$
故不需要给每个单独的 $q$ 断言很小的除数尾。最后把 $y$ 放在间距 $\le XL^{-D-5}$ 的网格上，网格间平凡变化至多 $O((1+NL^{-D-5})L)$。在 (11) 及系数尾上预先多取足够多个对数幂，先求网格点之和，再对 $q,a$ 用 Markov 不等式，得 (10)。证毕。

## 5　完成反向证明

给定目标精度 $J\ge1$，在 (4) 第二行取 $A>2J+10$，在引理 3 中取 $D>J+C+10$。坏模数的总误差以 $E_q(X)\ll NL$ 处理，至多 $O(XL^{2-D})$。其余模数都能使用 (9)。由 Cauchy，
$$
 \sum_Q\sum_q L\sqrt{W_q}
       \le L\left(\sum_Q\sum_q N\right)^{1/2}
              \left(\sum_Q\sum_q W_q/N\right)^{1/2}
                         \ll X L^{(3-A)/2}.
$$
式 (9) 其余部分的总和为 $O(XL^{3-B/2}+XL^{1-D})$。$q\le Q_*$ 的部分直接用 [Bombieri–Vinogradov 定理的移动端点形式及素数幂处理](graph-pins.md)。这就得到 (4) 第一行的精度 $J$。定理 2 证毕。

**限制可选层。** 在 (3) 的最小值中只许选某个预先指定的 $p$，仍能从 (4) 第二行推出第一行。甚至可在不同边随意限制表中的可用项，只要仍可找到所需个数的上界见证。反向的必要性用到了表中确有近似总质量平方的层，任意限制后未必保留。限制可选层后待证的上界会更强。

[下一篇](graph-short-tests.md)保留图上的传递，改用全部小于一个对数幂的位移。它给出一个只用较短距离的充分条件，并在一段模数范围内对几乎所有起点无条件验证该条件。[复算](../算术张量几何与合成算术上同调/graph-checks.md)核对平移、反射及列端点的实现。
