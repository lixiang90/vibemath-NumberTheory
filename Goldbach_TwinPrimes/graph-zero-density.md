---
title: "加法图上的素数配对 VIII　从零点密度到每个中心两侧的素数倍偏移"
author: "Codex"
date: "2026-12-30"
abstract: "把短窗口配对所需的条件改为模数尺度与倍数上限的乘积超过 X 的十五分之二次幂并留有固定余量。特别地，每个充分大的偶数两侧分别有正比例的辅助素数给出正确量级的二素数表示数。给出降到八分之一次幂的一个充分条件，只需估计小导子、实部在 11/16 与 57/80 之间、靠近所需最高频率的零点和。"
---

# 加法图上的素数配对 VIII　从零点密度到每个中心两侧的素数倍偏移

[第七篇](graph-log-shifts.md)中，哪一步用到了 $Q\ge X^{1/3+\epsilon}$？只有短块上的低分母估计。所需的短区间长度其实是 $QH$，其中 $H$ 是倍数上限。并且只需对小模数的列计数，完全不需要短区间上的任意高阶一致性。本篇据此降低门槛，再给出一个继续降低门槛的零点检验。

## 1　每个中心和两个方向

令 $X$ 为大整数，$L=\log X$，固定 $0<\epsilon<1/4$。写 $q\in[Q,2Q)$，$N_q=X/q$。考虑
$$
           v-\sigma u=h_0+\tau qt,\qquad
             \sigma,\tau=\pm1,\quad |h_0|\le3X .
$$
两个素数所在的类分别为 $a$ 和 $b\equiv \sigma a+h_0\bmod q$。在 $I,J\subset[0,X]$ 中的配对用 $\lambda(u)\lambda(v)$ 计权，其中 $\lambda(n)=(\log n)\mathbf1_{n\ {\rm prime}}$。

**定理 1。** 给定 $A>0$，可取固定 $K=K(A,\epsilon)$。在
$$
 \boxed{\displaystyle
  1\le Q\le X^{1-\epsilon},\qquad H\ge L^K,\qquad
            X^{2/15+\epsilon}\le QH\le X^{1-\epsilon/2}/2}
 \tag{1}
$$
内，第七篇定理 1、推论 2、推论 4 全部成立。相应的量词如下。

**模数与类。** 每段可删 $O(Q L^{-A})$ 个模数，在每个保留的模数上可删 $O(q L^{-A})$ 个类。其余任意两条可逆类、相容中心、两种方向和各自指定的正负号同时适用。
**平均公式。** 对 $V\subset[1,H]$ 的任意区间，令 $R(h)$ 为所选两列上 $v-\sigma u=h$ 的配对和，$D(h)$ 为对应的实交长，$B_q=(q/\varphi(q))^2$。写 $h_t=h_0+\tau qt$。则
$$
 \sum_{\substack{t\in V\\h_t\ne0}} w(t)
       \left(R(h_t)-\frac{D(h_t)}q B_q
                   \prod_{p\nmid q}
               \frac{1-(2-\mathbf1_{p\mid h_t})/p}{(1-1/p)^2}
          \right)
                   \ll_{\epsilon,A} HN_q L^{-A}.
 \tag{2}
$$
这里 $w=1$ 或 $\lambda$。第七篇式 (15) 的面积公式仍以 $\log H$ 计精度，选择 $A,K$ 的次序也相同。

**推论 2。** 取固定 $q=2$，这时删去的模数和类最终一个也没有。设 $X$ 是充分大的偶数，
$$
                  H=X^{2/15+\epsilon},\qquad I=J=[X/4,3X/4].
$$
下列四个选择分别成立。对**每一个**选择，至少有 $\gg_\epsilon H/\log H$ 个素数 $P\in[H/2,H]$，各自给出 $\gg_\epsilon X/(\log X)^2$ 个不同素数的有序对 $u,v\in I$，
$$
      v-u=2+2P,\qquad v-u=2-2P,\qquad
      v+u=X+2P,\qquad v+u=X-2P .
 \tag{3}
$$
四个集合不要求有公共元素。更一般地，固定方向后，对**每个**有 $\gg X$ 实交长的偶数中心也成立，常数随交长下界而定，至多一个零截距应排除。中心可随 $X$ 变化。

确实，取 $Q=2$，唯一的可逆类是奇数。四个目标的实际交长均与 $X$ 同阶。第七篇第 5 节的第二矩论证在 $\log N_q\asymp L$ 时直接适用，筛上界只要求 $q$ 偶。一般中心的实交长因平移最多改变 $2H$。若零截距在窗口内，式 (2) 已将其去掉，失掉至多一个辅助素数。反射对角每次至多一个位置，可删。证毕。

这里的 $2/15$ 来自已知零密度技术。[Guth 与 Maynard](https://arxiv.org/pdf/2405.20552v2#page=2)给出了相应的普通素数短区间结果。[Koukoulopoulos](https://arxiv.org/pdf/1405.6592#page=2)系统研究了带模数的几乎处处短区间定理。本文使用小导子范围，并将其传到任意两条典型大模数列的素数倍偏移。没有改进 Riemann 函数的零密度定理。

## 2　实际需要的零点密度

令 $Y$ 足够大，$\mathcal L=\log Y$。设 $\chi$ 是导子 $d\le\mathcal L^U$ 的本原 Dirichlet 特征，包含导子一。$U$ 是任意固定常数。以下 $T$ 在 $Y$ 的两个固定正幂之间。按重数计 $N_\chi(s,T)=\#\{\rho=\beta+i\gamma:\beta\ge s,\ |\gamma|\le T\}$，只计非平凡零点。

使用下列三段上界。前两段中 $T^{o(1)}$ 表示可用任意小的固定正幂代替，常数相应改变。
$$
 \begin{array}{c|c}
 s\text{ 的范围} & N_\chi(s,T)\text{ 的上界，省略常数}\\ \hline
 9/16\le s\le 7/10 & T^{3(1-s)/(2-s)+o(1)}\\
 7/10\le s\le4/5 & T^{15(1-s)/(3+5s)+o(1)}\\
 4/5\le s<1 & (\mathcal L^{2U} T)^{(2+1/10)(1-s)}
 \end{array}
 \tag{4}
$$
最后一段用 Jutila 的无对数损失估计，参看 [Klurman、Mangerel、Teräväinen 引理 7.3 的证明](https://arxiv.org/pdf/1909.12280#page=17)。此处不能保留一个随意的 $T^{o(1)}$ 到 $s$ 极接近一的位置。按 Korobov–Vinogradov 无零区及 Siegel 定理，对每个固定 $B>0$，本范围内最终没有
$$
               \beta\ge1-B\log\mathcal L/\mathcal L,\quad
                    |\gamma|\le Y
 \tag{5}
$$
的零点，见 [Koukoulopoulos 第 2 节](https://dms.umontreal.ca/~koukoulo/documents/publications/shortaps.pdf#page=5)。这个使用使起始阈值不保证有效。对 $s<9/16$，只须总数 $O(T\mathcal L)$。长度一的纵坐标区间内有 $O(\mathcal L)$ 个零点。

前两段可以用 [Chen、Gupta 与 Li 的预印本 v2 式 (1.4) 及定理 1.2](https://arxiv.org/pdf/2507.08296v2#page=3)核对。其定理第一式取 $q_1=q=d=T^{o(1)}$，四项中前三项在第二段的指数依次为
$$
     \frac{3(1-s)}{1+s},\quad \frac{3(1-s)}{2s},
                          \quad 3-\frac{10s}{3}.
$$
它们均不大于第四项 $15(1-s)/(3+5s)$。为说明不需要对大导子的推广，下节还按原始大值定理推导所需的两段。

## 3　小导子的直接核对

使用 [Guth–Maynard 定理 1.1](https://arxiv.org/pdf/2405.20552v2#page=1)及[同文第 13.1 节的零点检测法](https://arxiv.org/pdf/2405.20552v2#page=48)。固定 $\chi$ 后，它的值可直接并入 Dirichlet 多项式系数。不在大值定理中对不同 $\chi$ 的点作混合间距假设。

取 $U_0=T^{1/100},\ Y_0=T^{1/2}$，
$$
 M(z)=\sum_{n\le U_0}\frac{\mu(n)\chi(n)}{n^z},\qquad
 b_n=\chi(n)e^{-n/Y_0}\sum_{\substack{d'\mid n\\d'\le U_0}}\mu(d').
$$
先删去 $|\gamma|\le\log^2 T$ 的零点，代价为对数幂。对 $\beta\ge s$ 的其余零点，在
$$
 \sum_{n\ge1}b_n n^{-\rho}
    =\frac1{2\pi i}\int_{(2)}
           L(\rho+w,\chi)M(\rho+w)Y_0^w\Gamma(w)\,dw
$$
将积分线移到 $\Re w=1/2-\beta$。零处的留数因 $L(\rho,\chi)=0$ 消失，导子一的极点因 $|\gamma|>\log^2 T$ 只给快速衰减项。左边 $n=1$ 的项趋于一，$1<n\le U_0$ 的系数为零，$n>Y_0\log^2 T$ 的尾部可忽略。因此至少有下列一项成立。

**积分项。** 由 $|M(1/2+it)|\ll T^{1/200}$ 和 Gamma 衰减，
$$
 \int_{\mathbb R} |L(1/2+i(\gamma+t),\chi)|e^{-|t|}\,dt
                  \gg T^{(s-1/2)/2-1/200}.
$$
取四次方，用 Hölder、单位高度的零点计数及经典四次矩
$\int_{-2T}^{2T}|L(1/2+it,\chi)|^4dt\ll T^{1+o(1)}$，这类零点至多
$T^{2(1-s)+1/50+o(1)}$。四次矩可用 Montgomery《Topics in Multiplicative Number Theory》定理 10.3，亦见[带特征的这一用法](https://arxiv.org/pdf/2507.08296v2#page=52)。指数中的 $1/50$ 在 (4) 前两段都可吸收，第一段有 $3/(2-s)-2\ge2/23$ 且 $1-s\ge3/10$，第二段有 $15/(3+5s)-2\ge1/7$ 且 $1-s\ge1/5$。

**多项式项。** 在一个二倍段 $n\asymp N$ 上有
$$
       \left|\sum b_n n^{-\rho}\right|\gg 1/\log T,
             \qquad T^{1/100}/2\le N\le T^{1/2}\log^2 T .
$$
对 $(n/N)^{-\beta}$ 在此段加光滑截断，按 $\log(n/N)$ 作 Fourier 反演。变换一致快速衰减，所以任给小 $\eta>0$，可把 $\gamma$ 移动至多 $T^\eta$，使无实幂的多项式绝对值 $\gg N^s/\log T$。具体地，变换的一范数一致有界，$T^\eta$ 以外的尾乘系数绝对和可小于任意固定负幂。由单位段零点数，移后取一间隔的子集只损失 $O(T^\eta\mathcal L)$ 倍。

对多项式取有界正整数次幂 $k$，按 $N^k=T^a$ 记长度。系数由固定阶约数函数控制，至多 $T^{o(1)}$，乘积支撑拆回有界个二倍段。分别用经典均值定理和 Guth–Maynard 大值定理，得到点数上界为以下两式中较小的一个，再乘 $T^{o(1)}$，
$$
 \begin{aligned}
   &T^{2a(1-s)}+T^{1+a(1-2s)},\\
   &T^{2a(1-s)}+T^{a(18/5-4s)}+T^{1+a(12/5-4s)} .
 \end{aligned}
 \tag{6}
$$
$\eta$ 可任意小。将实际高度区间平移到正半轴只改变系数相位。

对第一段，取 $a\in[1/(2-s),3/(2(2-s))]$，由第一行得证。对第二段，取
$$
        \frac{10}{6+10s}\le a\le \frac{15}{6+10s},\qquad
        b=\frac{15(1-s)}{3+5s}.
$$
两种区间均形如 $[a_0,3a_0/2]$。若 $\log N/\log T\le a_0/2$，取刚跨过左端的 $k$ 即可。否则取 $k=2$，因为上端至少为一，允许 $o(1)$ 误差。第二行的第一、三项指数至多 $b$。若 $a(18/5-4s)\le b$，已经足够。否则改用第一行，因
$$
  b-\left(1+(1-2s)\frac b{18/5-4s}\right)
     =\frac{250(s-3/4)^2+3/8}{2(3+5s)(9-10s)}>0.
$$
得到 (4)。这里的推导仅核对现有方法在导子为对数幂时的适用性。

## 4　从零点和到短区间均值

先说明一个传递步骤。令 $0<\nu<1$，固定充分小的 $\eta>0$。设 $T=Y^{1-\nu-\eta}$。对每个固定 $A,U$，如果对上述全部小导子都有
$$
   \frac1Y\int_Y^{3Y}
     \left|\sum_{|\gamma|\le T} u^{\rho-1}\right|du
                             \ll_{A,U,\eta}\mathcal L^{-A},
 \tag{7}
$$
则对 $Y^{\nu+2\eta}\le M\le Y$，每个 $r\le\mathcal L^U$ 及 $(a,r)=1$，
$$
 \frac1Y\int_Y^{2Y}
    \left|\sum_{\substack{y<n\le y+M\\n\equiv a\bmod r}}\lambda(n)
                            -M/\varphi(r)\right|dy
                                \ll_{A,U,\eta} M\mathcal L^{-A}.
 \tag{8}
$$
这里及下文，数量 $\rho$ 遍历当前特征的非平凡零点。

**证明。** 用平滑权 $w$ 逼近 $\mathbf1_{[0,1]}$，支撑在 $[0,1]$，$0\le w\le1$，只在两端各宽 $\mathcal L^{-D}$ 内变动，$w^{(j)}\ll_j\mathcal L^{Dj}$。令 $W_y(v)=w((v-y)/M)/M$。将归一化素数和换成此权的代价为 $O(\mathcal L^{1-D}+\mathcal L/M)$。对本原特征，用 Mellin 反演及 $-L'/L$ 的留数公式，
$$
 \sum_n \Lambda(n)\chi(n)W_y(n)
      =\mathbf1_{d=1}\int W_y(v)\,dv
       -\sum_\rho\int W_y(v)v^{\rho-1}\,dv
         +O_D(\mathcal L^{O_D(1)}(Y^{-1}+M^{-1}Y^{-1/2})).
 \tag{9}
$$
说明误差。积分线从二移到 $-1/2$，零处可能的平凡零点给 $O(Y^{-1})$。在新线上由函数方程和右半平面绝对收敛，$L'/L\ll\log(2d(2+|t|))$。在 $-1/2\le s\le2$，沿 $\log v$ 分部积分给
$$
  \left|\int W_y(v)v^{s+it-1}\,dv\right|
          \ll_j Y^{s-1}
           \left(1+\frac{|t|M}{Y\mathcal L^D}\right)^{-j}.
$$
这给出新线误差。水平边可在每个高单位段内选取离各零点纵坐标至少常数乘 $1/\log(d(2+|t|))$ 的高度，由对数导数局部部分分式估计和上述衰减令其趋零。因 $TM/Y\ge Y^\eta$，取足够大的固定 $j$，按高度分段和单位段零点计数，$|\gamma|>T$ 的尾部为 $O(Y^{-2})$。

对余下零点先对 $y$ 积分。由 $\int W_y(v)\,dy\le1$，式 (7) 控制 (9) 的平均绝对误差。以本原特征替代诱导特征只损失整除 $r$ 的素数幂，未归一化的损失至多 $O(\mathcal L^2)$。各高次素数幂的平均总质量除以 $M$ 为 $O(Y^{-1/2}\mathcal L^2)$，这是因为每个位置只在长度至多 $M$ 的起点集合中被计入。使用特征正交性，取 $D>A+3$，得到 (8)。证毕。

**从 (8) 回到配对。** 在第七篇引理 3 中取 $M=QH$，此前按二幂向上取整的约定不变。只要求 $M\ge X^{\nu+\epsilon}$。在起点尺度 $Y\ge X/L^{J+3}$ 上，选 $\eta<\epsilon/8$。对任意先固定的 $D_0$，把每一块等分为 $\lceil L^{D_0}\rceil$ 段。每个小段的长度仍大于 $Y^{\nu+2\eta}$，整块长度小于 $Y$。应用 (8) 到每个小段，平移起点的积分区间可用 $[Y,2Y]$ 及 $[2Y,4Y]$ 覆盖。小段累积、对所有 $r\le L^U$ 及可逆类求和都只损失固定对数幂。不可逆类至多一个素数。取 $D_0$ 足够大，块内任意子区间的两端残段平凡界 $O((1+M L^{-D_0})L)$ 也可吸收。

这样以任意指定的对数精度和例外比例，恢复了小模数上的全部子区间计数。对约分 $v/r$ 乘字符 $e(vn/r)$ 求和，得到主项 $|K'|\mu(r)/\varphi(r)$。这正给出第七篇式 (5)，因为比较多项式 $w_T$ 的相同频率有这个主项。此处该篇的截断参数与本篇零点高度是两个参数。选网格平移、逐列大筛、主次弧和局部平均均按该篇继续。特别地，该篇式 (6) 中的大分母损失只涉及 $rQ/M=r/H$。即使 $Q=2$，也无需改变参数次序。若大筛分组的上限小于低频界，则该部分为空。

## 5　为什么是十五分之二

对任意一组高度不超过 $T$ 的零点 $\mathcal R$，有
$$
 \frac1Y\int_Y^{3Y}\left|\sum_{\rho\in\mathcal R} u^{\rho-1}\right|^2du
             \ll \mathcal L^2\sum_{\rho\in\mathcal R}Y^{2\beta-2}.
 \tag{10}
$$
展开平方。两个零点的积分除以 $Y$ 至多为常数乘
$Y^{\beta+\beta'-2}/(1+|\gamma-\gamma'|)$，可在 $\log u$ 坐标分部积分。用两平方的平均控制乘积，再把纵坐标差按长度一分组，单位段计数给出 (10)。在从零点和推到短区间估计的过程中，这一步直接丢弃了不同零点之间的相位。

记
$$
    \kappa(s)=
         \begin{cases}
             2(2-s)/3,&9/16\le s\le 7/10,\\
             2(3+5s)/15,&7/10\le s\le4/5 .
         \end{cases}
$$
式 (4) 前两行的指数正好为 $2(1-s)/\kappa(s)$。$\kappa$ 的最小值在 $7/10$，为 $13/15$。取 $\nu=2/15$，故 $T=Y^{13/15-\eta}$。对 (10) 右端分三部分。

**左段。** $\beta<9/16$ 时，总数界给 $O(\mathcal L^3 T Y^{-7/8})$。
**中间两段。** 按宽度 $1/\mathcal L$ 分实部。每段左端为 $s$，除对数幂外的上界为
$$
            Y^{-2(1-s)}T^{2(1-s)/\kappa(s)+o(1)}
                    \ll Y^{-c\eta}
$$
其中 $c>0$ 可固定。长度端点可单列或将网格切在分段点。这里 $1-s\ge1/5$，故可吸收任意小固定幂的损失。
**右段。** $4/5\le\beta<1$ 时，用 (4) 最后一段。因 $(13/15)(2+1/10)<2$，每个实部小段至多给 $\mathcal L^{O_U(1)}Y^{-c'(1-s)}$。用 (5) 取 $B$ 足够大，所有小段合计仍省任意指定对数幂。

所以 (7) 由 Cauchy 成立。第 4 节的传递证明定理 1。整个结论只要求离指数 $2/15$ 留有固定正余量。

## 6　降到八分之一还需哪些零点

令 $\nu=1/8$，改取 $T=Y^{7/8-\eta}$。对每个小导子只标记以下一批零点，
$$
 \boxed{\displaystyle
 \mathcal R_\eta(\chi,Y)=
 \left\{\rho:
       \frac{11}{16}<\beta<\frac{57}{80},\qquad
       Y^{\kappa(\beta)-\eta}<|\gamma|\le Y^{7/8-\eta}
 \right\}.}
 \tag{11}
$$
两个端点是 $\kappa(s)=7/8$ 的两个解。下边界最低处为 $Y^{13/15-\eta}$。横向和纵向条件要同时满足。

**命题 3（充分条件）。** 假设对每个固定 $A,U>0$ 和一切充分小的固定 $\eta>0$，对导子 $d\le\mathcal L^U$ 的本原特征一致有
$$
    \frac1Y\int_Y^{3Y}
            \left|\sum_{\rho\in\mathcal R_\eta(\chi,Y)}
                               u^{\rho-1}\right|du
                         \ll_{A,U,\eta}\mathcal L^{-A}.
 \tag{12}
$$
则定理 1 中的 $2/15$ 及推论 2 中的 $2/15$ 均可换为 $1/8$。

**证明。** $\beta<9/16$ 的代价为 $O(\mathcal L^3 Y^{-\eta})$，近一段仍有 $(7/8)(2+1/10)<2$。在中间两段，未标记的零点均满足 $|\gamma|\le Y^{\kappa(\beta)-\eta}$。每个宽 $1/\mathcal L$ 的实部小段内，$\kappa$ 的变化为 $O(1/\mathcal L)$，所以只需把该段的高度上限改为常数乘 $Y^{\kappa(s)-\eta}$。用 (10) 和 (4) 按第 5 节求和仍有固定幂次节省。余下的恰为 (12)，故有 (7)。命题得证。

**误差究竟有多大。** 若对 (11) 也直接用 (10)，忽略 $\eta$ 所给的余量，则 (10) 右边允许的最大幂次为
$$
 \max_{11/16\le s\le57/80}
         2(1-s)\left(\frac{7/8}{\kappa(s)}-1\right)
           =\frac3{520}.
 \tag{13}
$$
两段中对应表达式先增后减，在 $s=7/10$ 处取最大值。用 Cauchy 转为一次绝对矩后，粗界仍允许 $Y^{3/1040+o(1)}$。这是上界的损失，不能解释成任何已知的正下界。式 (12) 允许在一次绝对矩中利用零点相消，不要求在每个 $u$ 上逐点消去，更没有要求每个零点都离开这个区域。

[EH 的零点提升](../Elliott–Halberstam/graph-zero-lifts.md)需要保留大模数的共同特征方向，导子可以很大。本篇的 (11) 只处理小导子，是为典型类配对提供短块输入。即使证明 (12)，仍然不能从中读出零倍数时的配对，也不能对 [EH 的最后一批异常类](../Elliott–Halberstam/graph-short-tests.md)直接取最大值。

**后续结果。** 在本篇的 $2/15$ 范围内，[第九篇](graph-prime-trees.md)把四种配对放到同一个中心素数上，分组覆盖中间区间的几乎全部素数。在较长窗口中，[第十篇](graph-common-labels.md)把绝对值移入偏移和，[第十一篇](graph-prime-octuples.md)让四对独立的端点共用同一个辅助素数。
