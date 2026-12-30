---
title: "加法图上的素数配对 VII　只含对数幂个候选的偏移窗口"
author: "Codex"
date: "2026-12-30"
abstract: "对三分之一次幂以上并留有固定余量的模数，在典型可逆类上允许事后指定中心和方向，只把模数乘以很小的辅助素数。给出从一个充分大的固定对数幂起的配对和渐近式，保留每个偏移的实际局部因子。对指定和与差，两个方向各有正比例的辅助素数给出正确量级下界。"
---

# 加法图上的素数配对 VII　只含对数幂个候选的偏移窗口

[第五篇](graph-typical.md)在每个长窗口中逐个控制大多数偏移。[第六篇](graph-fixed-shifts.md)允许指定很小的非零倍数，但要求模数至少为 $X^{5/8+\epsilon}$。这里降低模数门槛。对典型的两条列，在原目标两侧分别只考察 $qP$ 大小的偏移，$P$ 可以是对数幂量级的素数。

主要变化是把 $P$ 作为第三个变量，保留它的实际取值。它的 Fourier 和在次弧上有消去，在主弧上只需要另外两条列在短段的小倍数层上有正确均值。这样可以把每条列的一块缩到只有对数幂个位置。

**范围补充。** [第八篇](graph-zero-density.md)另证下文的门槛可改为 $QH\ge X^{2/15+\epsilon}$，允许 $Q$ 固定，仍需 $H$ 至少为充分大的对数幂。下文保留只用另一条短区间输入的原证明。

## 1　结论

令 $X$ 为大整数，$L=\log X$。固定 $0<\epsilon<1/3$，
$$
       X^{1/3+\epsilon}\le Q\le X^{1-\epsilon},
       \quad Q\le q<2Q,\qquad N_q=X/q,\quad B_q=(q/\varphi(q))^2 .
$$
$Q$ 先取整数，实端点只需在下文的分块长度上取整。令 $\lambda(n)$ 在素数上取 $\log n$，其他位置取零。取 $\sigma,\tau=\pm1$ 和 $|h_0|\le3X$ 的整数，记
$$
             h_t=h_0+\tau qt,\qquad b\equiv \sigma a+h_0\bmod q.
$$
对实区间 $I,J\subset[0,X]$，令
$$
 \begin{aligned}
 R(h)&=\sum_{\substack{u\in I,\ v=\sigma u+h\in J\\
                       u\equiv a,\ v\equiv b\bmod q}}\lambda(u)\lambda(v),\\
 D(h)&=\operatorname{length}\{x\in I:\sigma x+h\in J\},\\
 \mathfrak S^{(q)}(h)&=\prod_{p\nmid q}
           \frac{1-(2-\mathbf1_{p\mid h})/p}{(1-1/p)^2}.
 \end{aligned}
$$

**定理 1。** 给定 $A>0$，存在固定 $K=K(A,\epsilon)$。除去 $O_{A,\epsilon}(Q L^{-A})$ 个模数，在每个其余模数上各去掉 $O_{A,\epsilon}(q L^{-A})$ 个类。对任意两条保留的可逆类 $a,b$，所有上述相容选择，以及
$$
             L^K\le H\le X^{1-\epsilon/2}/(2Q),\qquad V\subset[1,H]
 \tag{1}
$$
中的任意实区间 $V$，同时有
$$
 \boxed{\displaystyle
   \sum_{\substack{t\in V\\ h_t\ne0}} w(t)
       \left(R(h_t)-\frac{D(h_t)}q B_q\mathfrak S^{(q)}(h_t)\right)
                  \ll_{A,\epsilon} H N_q L^{-A}.}
 \tag{2}
$$
$w(t)$ 可取 $\lambda(t)$ 或 $1$，对正整数 $t$ 求和。截距 $h_0$ 可在选好两列**以后**才给出。这里估计和的绝对值。不能将绝对值放到求和号里面。$H$ 越短，所求精度 $A$ 对下端指数 $K$ 的要求越重要。

**推论 2。** $X$ 偶，取保留的偶模数 $q$、$I=J=[X/4,3X/4]$。分别取 $(\sigma,h_0)=(1,2),(-1,X)$，并取相应的两条保留可逆类。对 (1) 中**每个** $H$ 和**各自指定**的 $\tau$，有
$$
  \gg_{\epsilon} H/\log H\quad\text{个素数 }P\in[H/2,H]
$$
各使 $v-\sigma u=h_0+\tau qP$ 在所取类和区间内有
$$
                     \gg_{\epsilon} N_q B_q/L^2
 \tag{3}
$$
对不同的真素数。这里可在定理中固定一个精度，例如 $A=5$。若另求更小的删除比例，先增大 $A$，相应增大 $K$。两种符号、两个目标的有利素数集合可以不同。取 $H=L^K$ 时，偏移的绝对值至多 $qL^K$。本篇仍没有给出零偏移。

## 2　短块上的小倍数分布

以下先取二幂 $H$，允许 $QH\le X^{1-\epsilon/2}$。一般 $H$ 用不小于它的最小二幂，再截取 $V$ 即可。令 $M=QH$。把 $[1,X]$ 内的整数按长度 $M$ 分块，允许选用一个平移后的网格，首尾各舍去不足一块。块数 $J_0\asymp X/M$。写 $K'$ 为块 $\mathcal K$ 中的任意子区间。

**引理 3。** 给定任意固定 $F,D>0$，只要 $K$ 足够大，每个二幂 $H$ 可以选择一个网格，使除 $O(Q L^{-D})$ 个 $q$、每个余下的 $q$ 上除 $O(q L^{-D})$ 个 $a$ 后，每个余下的可逆类 $a$ 在除至多 $O(J_0 L^{-D})$ 个块外，均有
$$
 \max_{\substack{r\le L^F,\ a'\bmod qr\\a'\equiv a\bmod q}}
 \ \sup_{K'\subset\mathcal K}
 \left|\sum_{\substack{n\in K'\\n\equiv a'\bmod qr}}\lambda(n)
      -\mathbf1_{(a',qr)=1}\frac{|K'|}{\varphi(qr)}\right|
                 \le H L^{-D}.
 \tag{4}
$$
取 $|K'|$ 为整数点数或实长度均可，必要时先多取一阶精度。坏块可以随类而变。

**证明的第一步，短区间低频。** 对任意先给定的 $J,U>0$，选 $T=L^G$，$G\ge U$，记
$$
                    w_T(n)=\sum_{d\le T}\frac{\mu(d)}{\varphi(d)}c_d(n),
 \quad c_d(n)=\sum_{v\bmod d}^*e(vn/d),\quad e(t)=\exp(2\pi i t).
$$
可以使除 $O_J(J_0 L^{-J})$ 个块外，对所有 $s\le L^U,\ v\bmod s$ 及 $K'$ 都有
$$
        \left|\sum_{n\in K'}(\lambda(n)-w_T(n))e(vn/s)\right|
                          \ll M L^{-J}.
 \tag{5}
$$

所用的外部输入为 [Matomäki、Radziwiłł、Shao、Tao、Teräväinen，定理 1.1(ii)](https://arxiv.org/pdf/2411.05770v2#page=4)。对起点 $x\in[Y,2Y]$ 和 $Y^{1/3+\epsilon'}\le M\le Y^{1-\epsilon'}$，除测度 $O_{J'}(Y L^{-J'})$ 的起点外，$\Lambda$ 减去该文式 (1.1) 的小素数筛模型，乘线性相位后在 $(x,x+M]$ 的所有子区间上和均为 $O_{J'}(M L^{-J'})$。只需取固定的一维圆群及其基本字符。省略 $x<X/L^{J+3}$，其余按二倍段取 $Y$，可用固定的 $\epsilon'=\epsilon/4$，因为 $\log Y\asymp L$ 且 $M\le X^{1-\epsilon/2}$。取 $J'$ 足够大。

说明为何模型也能换成 $w_T$。令 $v/s$ 已约分，该文筛限为 $z=\exp((\log Y)^{1/10})$。对每个模 $s$ 的类，沿类筛去小素数。若不可逆则全删。可逆类按 Bonferroni 截到 $\lceil C_{J,U}\log L\rceil$ 附近的相邻两阶，每个交至多付一次取整误差，合计 $X^{o(1)}$。密度误差至多 $(\sum_{p<z}1/p)^j/j!$，$j$ 为相应的阶数，常数取大可吸收全部所需对数幂。因 $s\le L^U$ 时其素因子都小于 $z$，归一化后每个可逆类的主项为 $|K'|/\varphi(s)$。乘字符相加给出 $|K'|\mu(s)/\varphi(s)$。$w_T$ 的相同频率给出同一个主项，其余有理频率距它至少 $T^{-2}$，总误差 $O(T^3)$。这证明模型替换。用实起点对长度 $M$ 的网格平移取平均，坏块数的期望至多为坏起点总测度除以 $M$。因此可选一个网格。最后 $[1,X]$ 内高次素数幂的总质量为 $O(\sqrt X L^2)$，再按块删掉所占质量超过 $M L^{-J}$ 的块，比例仍小于 $O_J(L^{-J})$。这给出 (5)。

**第二步，在短块上用大筛。** 对一个满足 (5) 的块，固定 $K'$，取 $f=(\lambda-w_T)\mathbf1_{K'}$。有 $\sum |f|^2\ll ML^2$，这是因为展开 $w_T$ 的平方，主项至多 $M\sum_{d\le T}1/\varphi(d)$，非整频率项 $O(T^4)$。对 $Q'=rQ,\ 1\le r\le L^F$，按[EH 第五篇式 (11)](../Elliott–Halberstam/graph-neighbours.md)的同一正交性，
$$
 \begin{aligned}
 \frac1{Q'}\sum_{Q'\le d<2Q'}\frac1d\sum_{u\bmod d}
      \left|\frac dM \sum_{n\equiv u\bmod d} f(n)\right|^2
   &\ll L^{U-2J}+L^2(L^{-U}+Q'/M).
 \end{aligned}
 \tag{6}
$$
低分母 $s\le L^U$ 用 (5)，高分母按二倍段用大筛，每段成本 $O(L^2(1/s+s/M))$，取 $s$ 为段首。区间起点的平移不影响大筛。此处 $Q'/M\le L^{F-K}$。

将 $w_T$ 的列和换为可逆类的主项时，取整和非整频率的误差至多 $O(T^2+1)$，归一化后为 $O(L^{2G+F-K})$。漏掉的系数是 $\sum_{s\mid d,\ s>T}\mu^2(s)/\varphi(s)$，在 $d$ 上的平均为 $O(T^{-1/2})$，详见同篇引理 3。不可逆类至多一个素数，直接用 $L$。因此对固定 $F$，在 $d,u$ 的平均中，归一化的真素数列误差的**一次绝对矩**可小于任意负对数幂。参数按先增大 $U$、再增大 $J,G$、最后增大 $K$ 的次序选择。

**第三步，全部端点和提升。** 对块内端点作间距至多 $M L^{-D-6}$ 的网格。网格间一列的真素数和与主项变化至多 $O((1+ML^{-D-6}/d)L)$。对所有网格区间求和只损失固定对数幂。从 $d\in[Q',2Q')$ 限到 $d=rq$ 的平均损失至多 $r$，再从平均类 $u\bmod rq$ 换为平均 $a\bmod q$ 上的最大提升，至多再损失 $r$。对 $r\le L^F$ 求和也只损失固定对数幂。于是归一化分母取 $H$，对 $q,a,\mathcal K$ 的平均，(4) 左边除以 $H$ 可以省任意**预定**次幂，所需下界 $K$ 随之选择。例外块用平凡界 $O(HL)$，只须在第一步增大 $J$。对这三层依次用 Markov 不等式即得引理。证毕。

## 3　把两个素数端点换成列上的有理频率

令 $R=L^F$，在每条可逆列 $n=a+qi$ 上定义
$$
          W_q(n)=\frac q{\varphi(q)}
                    \sum_{\substack{d\le R\\(d,q)=1}}
                              \frac{\mu(d)}{\varphi(d)}c_d(n).
 \tag{7}
$$
这和上节全区间的 $w_T$ 不同。式 (7) 把整除 $q$ 的素数条件事先取出。对一块中的任意子区间，两种列权 $\lambda,W_q$ 均有
$$
             \sum_{a+qi\in K'} |\text{列权}(a+qi)|^2\ll HL^4 .
 \tag{8}
$$
真素数直接可得。对 (7)，约分频率沿 $i$ 仍保持各自分母，平方展开的零频率项至多 $O(HB_q\sum_{d\le R}1/\varphi(d))$，其余为 $O(B_q R^4)$。这里及下文都允许把 $K$ 取到远大于 $F$。

在满足 (4) 的块中，对 $r\le R$，截到 $i\bmod r$ 的任意一类，(7) 与 (4) 的主项相同，误差 $O(LR^2)$。事实上，只有 $d\mid r$ 能给出常数，沿此类的平均密度为
$$
      \frac q{\varphi(q)}
       \prod_{\substack{p\mid r\\p\nmid q}}
                      \left(1-\frac{c_p(a+qi)}{p-1}\right)
             =\frac{qr}{\varphi(qr)}\mathbf1_{(a+qi,qr)=1}.
$$
其余项沿类的周期至多 $d$，按截断几何级数求和即可。再乘上列中位置的主数 $|K'|/(qr)$ 得到所称的主项。

对 $\xi$ 落入下列主弧
$$
                |\xi-v/r|\le 2R/(rH),\quad
                    r\le R,\quad (v,r)=1
 \tag{9}
$$
时，沿 $i\bmod r$ 分组并对小相位分部求和，由 (4) 得
$$
 \left|\sum_{a+qi\in K'}(\lambda-W_q)(a+qi)e(i\xi)\right|
              \ll R^2(HL^{-D}+LR^2).
 \tag{10}
$$
$F$ 固定后，可先取 $D$ 再取 $K$ 使右边为 $H$ 乘任意预定负对数幂。

令 $U(\xi)=\sum_{t\in V}w(t)e(t\xi)$。主弧内用 $|U|\le HL$。主弧外若 $w=\lambda$，Dirichlet 逼近给分母 $R<d\le H/R$，[Vaughan 的指数和估计](https://terrytao.wordpress.com/2015/03/30/254a-notes-8-the-hardy-littlewood-circle-method-and-vinogradovs-theorem/)及去掉高次素数幂给
$$
           |U(\xi)|\ll (H R^{-1/2}+H^{4/5})L^4 .
 \tag{11}
$$
这里用长度上限 $H$，对区间的两个前缀分别估计。$w=1$ 时几何级数给 $O(H/R)$。没有使用对数幂长度上模数接近段长的素数定理。

固定两块及 $I,J$ 在其中的截取。写 $u=a+qi,\ v=b+qj$，则
$$
      j-\sigma i+(b-\sigma a-h_0)/q=\tau t.
$$
这一块对的加权计数是三个 Fourier 多项式的乘积积分，另乘一个模长一的截距相位。两个端点的频率都只差符号，主弧集关于零对称。若两块在对应的列上都好，把 $\lambda$ 依次换成 $W_q$。主弧总长 $O(R^2/H)$，用 (10) 及另两项的平凡一范数界 $O(HL^2)$。次弧用 (11)、(8) 和 Parseval，代价至多
$$
                O\big(H^2(R^{-1/2}+H^{-1/5})L^8\big).
$$
所以给定 $A$，先取 $F>2A+30$，再取 $D$ 充分大，最后取 $K$ 充分大，单个好块对的代价为 $O(H^2 L^{-A-2})$。若有坏块，由 (8) 与 $|U|\le HL$，平凡代价为 $O(H^2 L^5)$。

对固定第一块，第二个位置只能落在长度至多 $M+qH\le3M$ 的区间中。反向也一样。故总共只涉及 $O(J_0)$ 个块对，含坏块者至多 $O(J_0 L^{-D})$ 个。首尾至多常数个不完整块同样用平凡界。因为 $J_0\gg X^{\epsilon/2}$，全部代价为 $O(H N_q L^{-A})$。至多有一个 $t$ 给 $h_t=0$，可在 Fourier 替换后用 (8) 及 Cauchy 以 $O(N_q L^5)$ 代价去掉，在原式也一样。选定 $K$ 可吸收它。

上述估计在 $I,J,V,h_0,\sigma,\tau$ 上不需要并集。即使截距在看到两列之后才选，仍然每块只接触常数个块。对 $O(L)$ 个二幂 $H$ 的例外列表取并集，先把引理 3 中的删除精度提高即可。

## 4　逐项计算模型及一致的平均尾界

对单个 $h=h_t\ne0$，沿 $u=a+qi$ 展开两端的 (7)。频率要相消，两分母必须相同，且分子满足由 $\sigma$ 确定的相反关系。合并频率给出模型计数
$$
           \frac{D(h)}q B_q
                \sum_{\substack{d\le R\\(d,q)=1}}
                          \frac{\mu^2(d)c_d(h)}{\varphi(d)^2}
                                  +O(B_q R^4).
 \tag{12}
$$
非整频率距整数至少 $R^{-2}$，两列的绝对系数和分别至多 $(q/\varphi(q))R$，取整亦可吸收。由于 $N_q\gg X^\epsilon$，(12) 的误差在全部加权和中足够小。

补全级数得到 $\mathfrak S^{(q)}(h)$。所需尾界为
$$
 \sum_{\substack{1\le t\le H\\h_t\ne0}}
      \sum_{\substack{d>R\\(d,q)=1}}
          \frac{\mu^2(d)|c_d(h_t)|}{\varphi(d)^2}
                     \ll H R^{-1/2}+L .
 \tag{13}
$$
为证此式，把平方自由 $d$ 写为 $r s$，其中 $r=(d,h_t)$。绝对系数为 $1/(\varphi(r)\varphi(s)^2)$。因 $h_t\ne0$，有 $r\le4X$。又 $(r,q)=1$，所以 $r\mid h_t$ 至多给 $H/r+1$ 个 $t$。舍去其余限制，来自 $H/r$ 的部分至多
$$
      H R^{-1/2}
        \left(\sum_{r\ge1}\frac1{\sqrt r\,\varphi(r)}\right)
        \left(\sum_{s\ge1}\frac{\sqrt s}{\varphi(s)^2}\right).
$$
两个级数都收敛。来自取整的部分至多常数乘 $\sum_{r\le4X}1/\varphi(r)\ll L$，最后一个估计也可展开 $r/\varphi(r)=\sum_{d\mid r}\mu^2(d)/\varphi(d)$ 得到。由 $w(t)\le L,\ B_q\ll L^2$，这就证明了 (2)。

这里保留了 $\lambda(t)$ 和 $\mathfrak S^{(q)}(h_t)$ 的乘积。在 $H$ 只是对数幂时，若进一步换成一个与 $t$ 无关的常数，就需要另行说明这种替换的精度。

## 5　正比例而非只找一个素数

在推论 2 的情形，$h_t$ 均为非零偶数，$D(h_t)\asymp X$，局部乘积有统一正常数下界。由 (2) 及素数定理，
$$
        \sum_{H/2\le P\le H,\ P\ {\rm prime}}(\log P)R(h_P)
                                      \gg H N_q B_q .
 \tag{14}
$$
用 $A=5$ 即可。令 $r_P$ 为不计权的素数对数。每个有序对的权至多 $L^2$，故 $\sum_P r_P\gg H N_q B_q/(L^2\log H)$。

由[第三篇式 (9)](graph-prime-shifts.md)的筛上界，
$$
         r_P\ll_\epsilon \frac{N_q B_q}{L^2} V_q(h_P),\qquad
       V_q(h)=\prod_{\substack{p\mid h\\p\nmid q}}(1-1/p)^{-1}.
$$
那个证明只用 $2\mid q$ 和 $\log N_q\asymp_\epsilon L$。在这里还需重证短窗口的二阶矩，因为 $H$ 可以远小于 $X$ 的任何固定正幂。

写 $V_q(h)^2=\sum_{d\mid h,(d,q)=1}\gamma(d)$，$\gamma$ 支撑在平方自由数上，奇素数处 $\gamma(p)=(1-1/p)^{-2}-1=2/p+O(p^{-2})$。对 $d\le\sqrt H$，$P$ 在一个模 $d$ 的类中，Brun–Titchmarsh 给 $O(H/(\varphi(d)\log H))$ 个素数。不可逆类至多一个素数。利用 $\sum_{d\ {\rm odd}}\gamma(d)/\varphi(d)<\infty$，合计 $O(H/\log H)$。对 $d>\sqrt H$，用全部整数上界 $H/d+1$。因 $\sum_{d\ {\rm odd}}\gamma(d)/\sqrt d<\infty$ 且
$$
         \sum_{d\le4X,\ d\ {\rm odd}}\gamma(d)
                       \le\prod_{2<p\le4X}(1+\gamma(p))\ll L^2,
$$
其贡献为 $O(H^{3/4}+L^2)$，亦可吸收。因此
$$
               \sum_P r_P^2\ll_\epsilon
                    \frac H{\log H}\left(\frac{N_q B_q}{L^2}\right)^2.
$$
反射每个 $P$ 至多一个对角对，可先删去。再删去 $r_P$ 小于充分小常数乘 $N_q B_q/L^2$ 的项，所余总量仍满足同阶下界。Cauchy 不等式给出 (3)。证毕。

[EH 的短位移检验](../Elliott–Halberstam/graph-short-tests.md)只使用 (2) 的 $w=1$ 部分。它将不同目标上的主项放在同一个带符号配对中，并指出若能在每个模数的异常类上取得什么样的补充上界，就足以得到 EH。[复算说明](../算术张量几何与合成算术上同调/graph-checks.md)中另有有限尺度的核对。

## 6　消去辅助素数表时能保留多少精度

在 (2) 里保留了每个实际素数及其局部因子，所省的是 $\log X$ 的任意预定幂。若要一个只含面积与局部常数的渐近式，还能得到下面的推论，精度改用 $\log H$ 计算。

**推论 4。** 对任意固定 $J_1>0$，在定理 1 中先取 $A\ge J_1+3$、再取 $K$ 充分大。则在同样的范围和例外次序下，
$$
 \sum_{\substack{t\in V\\h_t\ne0}}\lambda(t)R(h_t)
    =\frac{B_q}q\,\mathfrak T_q(h_0)
              \int_V D(h_0+\tau qt)\,dt
        +O_{J_1,\epsilon,A}\left(\frac{H N_q B_q}{(\log H)^{J_1}}\right),
 \tag{15}
$$
其中
$$
 \mathfrak T_q(h_0)=
   \prod_{\substack{p\nmid q\\p\mid h_0}}\left(1-\frac1{(p-1)^2}\right)
   \prod_{\substack{p\nmid q\\p\nmid h_0}}\left(1+\frac1{(p-1)^3}\right).
$$
因 $B_q/q=q/\varphi(q)^2$，积分再乘 $q$ 就是[第四篇式 (1)](graph-three-primes.md)的二维面积。两篇的主项一致，允许的类和偏移范围不同。

**证明。** 在 (13) 中改用 $R_0=(\log H)^{2J_1+12}$。对 $t$ 的权用 $\log H$，截断总误差至多
$$
         O((\log H)(H R_0^{-1/2}+L))
                  \ll H(\log H)^{-J_1-2}.
$$
这里 $H\ge L^K$，取 $K>3$ 已足以吸收第二项。对每个 $d\le R_0,\ (d,q)=1$，按模 $d$ 的可逆类用 Siegel–Walfisz 定理，素数的变量尺度是 $H$。可对所有子区间取同一绝对误差 $O_T(H(\log H)^{-T})$，$T$ 任意固定。很短的前缀可平凡估计，其余前缀的对数与 $\log H$ 同阶。与 $d$ 不互素的素数以及至多一个 $h_t=0$ 的位置只付 $(\log H)^{O_{J_1}(1)}$。利用
$$
     \frac1{\varphi(d)}\sum_{v\bmod d}^*c_d(h_0+\tau qv)
                    =\frac{\mu(d)c_d(h_0)}{\varphi(d)}
$$
可知相应主系数为
$\sum_{d\le R_0,(d,q)=1}\mu(d)c_d(h_0)/\varphi(d)^3$。补全尾部为 $O(R_0^{-1/2})$，所得 Euler 乘积恰为 $\mathfrak T_q(h_0)$。由于 $D(h_0+\tau qt)$ 的上界及总变差均为 $O(X)$，对上述子区间估计分部求和，再代入 (2)，得到 (15)。证毕。

例如 $H=(\log X)^K$ 时，(15) 的相对精度在主项不退化的窗口中由 $\log\log X$ 的幂控制，而 (2) 对保留实际局部因子的加权和仍给出 $\log X$ 的幂次精度。
