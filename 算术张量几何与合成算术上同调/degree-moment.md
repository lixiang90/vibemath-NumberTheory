---
title: "双端合数的次数分离 II　两端标记同时固定的联合表二阶矩"
author: "Codex"
date: "2026-12-31"
abstract: "以同格表示之差计算整张联合表的二阶矩。在实际总数与连续预测值之差的平方中分离出对角项。允许事先任意选取标记对，每格使用不同区间。标记乘积低于尺度一个固定正幂时，得到几乎所有目标上的整表绝对误差估计。"
---

# 双端合数的次数分离 II　两端标记同时固定的联合表二阶矩

[原行表估计](../Goldbach_TwinPrimes/omega-observation.md)可以在左端的每个余因子上分别计算右端总量，交换两端也成立。现在同时固定两个余因子，在各个实际格子上先取误差的绝对值或平方，再相加。

## 1　联合表

取 $A,B\ge1$，$M=X/A,\ N=X/B,\ K=X/(AB)$，$M,N\ge X^\epsilon$，$\epsilon>0$ 固定。$\mathcal C$ 是 $A\le a<2A,\ B\le b<2B$ 中任意一批互素奇数对。在每格预先指定两个区间 $U_{ab},V_{ab}$，分别在 $[c_0 M,C_0 M]$ 和 $[c_0 N,C_0 N]$ 内。两端各选[第一篇](degree-correlation.md)的一种固定类型，可以不同。记其指标和密度为 $F_U,g_U$ 和 $F_V,g_V$。

写 $L=\log X$，固定 $\sigma=\pm1$。对每个整数 $h$ 置
$$
 \begin{aligned}
 R_{ab}(h)&=\sum_{b v-\sigma a u=h}F_U(u)F_V(v),\\
 G_{ab}(t)&=\frac1b\int_\mathbb R
                g_U(y)g_V((t+\sigma ay)/b)\,dy,\\
 S_{ab}(h)&=\mathbf1_{(h,ab)=1}w(ab)\mathfrak S(h),\qquad
 P_{ab}(h)= S_{ab}(h)G_{ab}(h).
 \end{aligned}                                                       \tag{1}
$$
$w,\mathfrak S$ 沿用第一篇，特别取 $\mathfrak S(0)=0$。求和始终只涉及 $|h|\ll X$。$R$ 暂不删除与 $h$ 有公因子的点。两端都是素数时，$G$ 也可写成实际位置 $n$ 的积分，分母为 $ab\log(n/a)\log((h+\sigma n)/b)$。一般有
$$
 \|G_{ab}\|_\infty+\operatorname{Var}(G_{ab})\ll K/L^2 ,
$$
其中 $\operatorname{Var}$ 表总变差，由积分与平移变差界立即得到。

**定理 1。** 取任意 $H>0$ 和 $\eta>0$，则
$$
 \begin{aligned}
 &\sum_{(a,b)\in\mathcal C}
 \left|\sum_{h\in\mathbb Z}\big(R_{ab}(h)-P_{ab}(h)\big)^2
                         -\sum_{h\in\mathbb Z}R_{ab}(h)\right|\\
 &\hspace{12mm}\ll_{\epsilon,H,\eta}
       \frac{|\mathcal C| MN}{L^{4-\eta}}+\frac{X^3}{AB L^H}.
 \end{aligned}                                                       \tag{2}
$$
常数还可依赖端点类型和区间的比较常数。区间可随 $a,b$ 改变，定理中它们与 $\mathcal C$ 均在对 $h$ 求和之前给定。将 $h=0$ 从两处求和同时删去，(2) 仍成立。

右边第一项比典型的对角项 $|\mathcal C|MN/L^2$ 低近两个对数幂。第二项在 $K$ 很大时可能比对角项大，不能把整个范围都解释成方差等于均值。

## 2　同一格的两次表示

以下常略去 $a,b$ 下标。第一篇式 (2) 给出恒等式
$$
             \sum_h R(h)^2=\sum_h R(h)
                         +\sum_{t\ne0} C_U(bt)C_V(at).               \tag{3}
$$
负方向无须改式，因为自相关是偶函数。把两项相关分别替换为 $\mathfrak S(bt)D_U(bt)$ 和 $\mathfrak S(at)D_V(at)$。由第一篇第 5 节，替换第一项在所有格上的绝对误差至多为
$$
        O_H(A\cdot NL\cdot M^2 L^{-H-1})
                   =O_H(X^3/(AB L^H)).
$$
实际使用时可将 $H$ 再取大。这里 $A$ 支付 $a$ 的选择，$NL$ 支付另一项的上界，$k=bt$ 的重数已在第一篇处理。交换后同理。截距之和已经消失，此处没有对固定 $h$ 假设独立。

## 3　位移与截距的两个平均

写 $w_p=(p-1)/(p-2)$ 对 $p>2$，$d=ab$。定义
$$
 \kappa_d=2 C_2^2 w(d)^2
     \prod_{p\mid d}(1-1/p)
     \prod_{\substack{p>2\\p\nmid d}}
                \left(1+\frac{w_p^2-1}{p}\right).                   \tag{4}
$$
有两个不同的数列以它为平均值。对实数 $Y\ge1$，
$$
 \begin{aligned}
 \sum_{1\le t\le Y}\mathfrak S(at)\mathfrak S(bt)
    &=\kappa_dY+O\big(w(d)(1+\log(2Y))^{C_1}\big),\\
 \sum_{1\le h\le Y} S_{ab}(h)^2
    &=\kappa_dY+
       O\big(\tau(d)w(d)^2(1+\log(2Y))^{C_1}\big).
 \end{aligned}                                                       \tag{5}
$$
$C_1$ 是绝对常数。负半轴由对称性给出。

**证明。** 第一式只取偶 $t$，抽出 $4C_2^2w(d)$。奇素数 $p$ 在整除 $t$ 时，若 $p\mid d$ 给 $w_p$，否则给 $w_p^2$。展开为平方自由约数和，系数为相应的 $w_p-1$ 或 $w_p^2-1$ 的乘积。两者均为 $O(1/p)$。取整总误差由 $\prod_{p\le Y}(1+O(1/p))$ 控制，延长平均的尾项用二进分段得同阶界。对 $p\mid d$ 用
$$
                     1+(w_p-1)/p=w_p(1-1/p)
$$
得到 (4)。第二式只取与 $d$ 互素的偶 $h$，对 $p\nmid d$ 作同样的约数展开，互素条件另用容斥，至多多付 $\tau(d)$。证毕。

由分部求和，(3) 的非对角部分在替换后给
$$
 \kappa_d \int_{\mathbb R}D_U(bt)D_V(at)\,dt
     +O\left(\frac{MN}{L^4}w(d)(1+\log(2+K))^{C_1}\right).           \tag{6}
$$
这里 $|t|\ll K$，$D_U$ 的上确界与总变差均为 $O(M/L^2)$，$D_V$ 同理。$K<1$ 时也可直接用长度和有限项数估计。若 $K\le L^{H+2}$，由 $w(d)\ll1+\log L$，误差为 $O_{\eta,H}(MN/L^{4-\eta})$。该乘积界可将 $p\mid d$ 按 $p\le L$ 与更大的素数分开，用 Mertens 公式及 $d\ll X^2$。若 $K>L^{H+2}$，用 $\log^{C_1}(2+K)\ll_{H,C_1}K^{1/(H+2)}$ 或直接比较幂与对数，误差可吸收到 $O_H(MNK/L^H)$。

由 (5) 第二式和 $G$ 的变差界，
$$
       \sum_h P(h)^2=\kappa_d\int_\mathbb R G(t)^2\,dt+
                         O(K^2\tau(d)L^{O(1)}).                      \tag{7}
$$
末项对每格都是 $O_H(MNK/L^H)$，因 $MN=XK$。两项积分完全相等，
$$
            \int G(t)^2\,dt=\int D_U(bt)D_V(at)\,dt .               \tag{8}
$$
展开平方，将第二个左变量写成 $y+bs$，把截距改成右变量 $v=(t+\sigma ay)/b$，雅可比 $b^2$ 恰消去分母，右变量之差为 $\sigma as$。

## 4　实际数乘预测值

还要计算同格的混合项。我们证明每格都有
$$
                \sum_h R(h)P(h)=\kappa_d\int G(t)^2\,dt
                                          +O_H(MNK/L^H).             \tag{9}
$$
它只用小模数分布。直接求和的对象是
$$
       F_U(u)F_V(v)G(bv-\sigma au) S_{ab}(bv-\sigma au).
$$
非零项中的 $u,v$ 都是奇数，所有素因子至少为某个固定正幂 $X^{\delta_0}$，故截距为偶数。去掉 $h=0$ 涉及 $O(1+K)$ 对。若 $(h,d)>1$，则 $(u,b)>1$ 或 $(v,a)>1$，相关点数至多 $O(MN X^{-\delta_1})$，其中 $0<\delta_1<\min(\epsilon,\delta_0)$。因为 $a,b$ 各只有有界个大于 $X^{\delta_0}$ 的素因子。

在 $(h,d)=1$ 时，展开
$$
 w(|h|)=\sum_{\substack{r\mid h\\(r,2d)=1}}c(r),
 \qquad c(r)=\mu^2(r)\prod_{p\mid r}\frac1{p-2}
                         \quad (r\ {\mathrm{odd}}).
$$
先截于 $R_0=L^T$。尾项在 $u,v$ 上按绝对值求和，不含 $G$ 和外部常数的代价为
$$
      \ll M \sum_{\substack{R_0<r\ll X\\(r,2d)=1}}
                        c(r)(N/r+1)
      \ll MN R_0^{-1/2}+M L^{O(1)} .
$$
这里固定 $u$ 后，$v$ 只在一类中，因为 $(b,r)=1$。小 $r$ 项再把 $h=0$ 及 $(h,d)>1$ 的限制解除，截断系数绝对和至多为对数幂，由前面的点数界可忽略。若 $K<1$，仍有 $MN\ge X^{2\epsilon}$，故 $O(1)$ 对的误差同样够小。

固定 $r$，由[第一篇式 (5)](degree-correlation.md)分别把两个序列换成各自的实密度。先固定 $u$ 在 $v$ 上使用，沿 $v$ 的权 $G(bv-\sigma au)$ 变差为 $O(K/L^2)$。由于 $u$ 自动与 $r$ 互素，给出的剩余类也可逆，主项提取 $1/\varphi(r)$。再在 $u$ 上用模一的估计，或交换积分后作相同的分部求和。误差可取 $O_H(MNK/L^H)$，预留全部固定的对数幂。连续积分即 $\int G^2$。补齐 $r$ 的绝对收敛乘积后系数为
$$
      2C_2 w(d)\prod_{p\nmid 2d}
                      \left(1+\frac1{(p-1)(p-2)}\right)=\kappa_d .
$$
逐素点核对即可。对 $p\nmid 2d$ 用
$(1-1/(p-1)^2)(1+(w_p^2-1)/p)=1+1/((p-1)(p-2))$，对 $p\mid d$ 用
$(1-1/(p-1)^2)w_p(1-1/p)=1$。这就证明了 (9)。

合并 (3)、(6) 至 (9)，每格的三个连续积分严格抵消，留下 (2)。删去 $h=0$ 时，若 $R(0)\ne0$，则 $b\mid u$，故 $K\gg1$，$R(0)\ll K$。全部格子上只需另付 $O(ABK^2)$，仍在误差内。证毕。

## 5　从二阶矩到整表

**推论 2。** 取任意固定 $\delta>0$，要求 $ab\le X^{1-\delta}$，两端的实际位置 $au,bv$ 均在 $[cX,CX]$。端点类型固定，允许按格限制两个实际位置的区间。对任意 $D>0$，除去 $O_D(XL^{-D})$ 个非零偶数目标外，两个方向同时有
$$
             \sum_{a,b}\ \sup_{U,V}|R_{ab}(h)-P_{ab}(h)|
                              \ll_D X L^{-D}.                       \tag{10}
$$
求和只取互素奇数对。可以看过数据后选取任意子集或逐格赋模长至多一的权。

**证明。** 每个二进盒取定区间，由 (2) 和 $\sum_hR\ll MN$，整盒误差平方和为
$O_H(X^2+X^3/(AB L^H))$。再用 Cauchy 对 $O(XAB)$ 个三元组 $(h,a,b)$ 求绝对值和，得
$$
                  \ll_H X^2\left(\sqrt{AB/X}+L^{-H/2}\right).
$$
第一项有固定幂节约。实际位置的端点用步长 $X/L^J$ 的网格。内外夹逼时以预测量之差控制额外误差，因指标与密度非负。每格每个 $h$ 的预测量之差至多 $O(KL^{2-J})$，已宽计全部局部因子。取 $J$ 足够大，再令 $H$ 足以支付 $O(L^{4J})$ 组网格、二进盒和所需的例外精度。最后对 $h$ 用 Markov 不等式即得。证毕。

本证明不能去掉例外目标。若对每个格子分别排除一个小集合再取并，可能已经没有可用目标。(10) 先产生统一的例外集合，再允许选格子。对乘积接近 $X$ 的格子，二阶矩中的第一项不能略去，见[下一篇](degree-transition.md)。
