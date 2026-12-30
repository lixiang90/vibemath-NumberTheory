---
title: "加法图上的素数配对 II　不用知道例外零点就能选择的方向"
author: "Codex"
date: "2026-12-30"
abstract: "保留加法图在各有限处的相容单位方向。证明在共同尺度内，全部方向的素数交数至多分成两个值，精度为任意固定负对数幂。构造只依赖截距与反射符号的方向，使可能的实特征二次项非负，达到相容方向的最大值。"
---

# 加法图上的素数配对 II　不用知道例外零点就能选择的方向

不取[上一篇](graph-pairs.md)的单位群平均，能否直接选一个方向，使非零位移路径的素数交数至少达到奇异级数主项？如果存在非常靠近一的实零点，这个问题在移动偶数上尤其需要检查。本篇给出预先选择方向的公式。关键是有符号的距离权积分后仍满足一条单侧不等式。

## 1　要比较的交数

沿用上一篇的 $X,L,\ell,K,Y,f,m(n)=h+\sigma n$ 和 $I=(a,a+H]$。另要求 $H\asymp X$，在整个实区间上 $n,h+\sigma n\in[cX,X]$，其中 $c>0$ 固定。$h$ 非零且为偶数。用[第五篇](../算术张量几何与合成算术上同调/graph-rotations.md)的相容方向 $u\in G_K$ 和 $\kappa_P$。定义
$$
    \mathcal L(u)=
      \sum_{n,m\in I} f(m) f(h+\sigma n)
            \sum_{b\le K}c_b(n-u m)\kappa_{bY}(n-m).
 \tag{1}
$$
相容性指在所有 $b$ 使用一个共同的整数 $u$，且它在每个 $b$ 上都是单位。$u$ 的实际大小没有进入距离权。$u=1$ 给出两尺度非零位移交数，所有 $|n-m|\le Y$ 的项均为零。

选择 $v=\sigma u_*$ 如下。

* 对每个奇素数 $p\le K$，若 $p\mid h$ 则 $v$ 取模 $p$ 的非零平方，否则取非平方。各自任意提升到需要的素数幂。
* 对二的幂，若 $v_2(h)=1$ 取 $v\equiv3\bmod8$，若 $v_2(h)=2$ 取 $v\equiv5\bmod8$，若 $v_2(h)\ge3$ 取 $v\equiv1\bmod8$。

这些规定由中国剩余定理相容。仅需知道 $h$ 与 $\sigma$，完全不必搜索零点。

**定理 1。** 对每个固定 $A>0$，上述方向满足
$$
 \begin{aligned}
 \max_{u\in G_K}\mathcal L(u)&=\mathcal L(u_*)+O_A(XL^{-A}),\\
 \mathcal L(u_*)&\ge H\mathfrak S(h)-O_A(XL^{-A}).
 \end{aligned}
 \tag{2}
$$
更精确地，有实数 $D_X$ 和至多一个非主实本原特征 $\chi$ 使
$$
 \mathcal L(u)=H\mathfrak S(h)+\chi(\sigma u)D_X+O_A(XL^{-A}).
 \tag{3}
$$
无这样的项时第二项按零计。若 $h$ 固定，所有方向均可省去第二项，精度不变。即使 $h$ 移动，若 $\mathfrak f$ 是出现的导子，且 $\mathfrak f/(\mathfrak f,h)$ 超过每个固定对数幂，也可省去。

下界 (2) 是一个**不计相等位置的交数**的下界。第 5 节再说明它与指定素数对的关系。

## 2　只可能有一个实方向

采用[第六篇式 (8)](../算术张量几何与合成算术上同调/graph-primes.md)的素数分布估计。若有第二项，记其特征为 $\chi$，导子 $\mathfrak f$，零点 $\beta$，并写 $\epsilon=1-\beta$。令
$$
 \begin{aligned}
 A_b&=\int_I\int_I\kappa_{bY}(n-m)\,dm\,dn=H V(H/(bY)),\\
 J_b&=\int_I\int_I m^{-\epsilon}(h+\sigma n)^{-\epsilon}
                               \kappa_{bY}(n-m)\,dm\,dn .
 \end{aligned}
 \tag{4}
$$
这里 $V$ 是第六篇式 (7) 之前定义的函数。先在 (1) 展开 $c_b$。对每个 $t\bmod b$ 可逆，两个素数变量 $m$ 与 $z=h+\sigma n$ 的指数因子为
$$
              e(-\sigma h t/b)\,e(\sigma z t/b)\,e(-u m t/b).
$$
对两个变量分别按可逆类用素数定理。误差统一为 $O(Xe^{-c_2\sqrt L})$。为具体核对，先固定 $n$ 换 $m$，核的上界和变差为 $O(1/(bY))$。再固定积分变量 $m$ 换 $n$，同样适用。每个端点误差至多 $O(Xe^{-c_1\sqrt L})$ 乘上述界，另一端质量至多 $O(X)$。全部类和频率的个数只乘 $K$ 的固定幂，可缩小指数常数吸收。反射时按实区间作 Stieltjes 积分，单个端点的可能差异亦可吸收。

常数乘常数项为 $\sum_{b\le K}a_h(b)A_b=H\mathfrak S(h)+O_A(XL^{-A})$，用上一篇引理 1 即得。含两个特征的项只在 $b=\mathfrak f d,\ (d,\mathfrak f)=1,\ \mu^2(d)=1$ 时可能出现。由第六篇式 (9) 和实特征的共轭关系，
$$
       G_b(\sigma t)G_b(-u t)=\chi(\sigma u)\,|G_b(1)|^2
                              =\chi(\sigma u)\mathfrak f.
$$
这是和、差两种情形的符号来源。特别地，反射时不能漏掉 $\chi(-1)$。再按 $t$ 求和给 $c_b(h)$。由 Ramanujan 和的积性，
$$
       D_X=\frac{\mathfrak f\, c_{\mathfrak f}(h)}{\varphi(\mathfrak f)^2}
          \sum_{\substack{d\le K/\mathfrak f\\(d,\mathfrak f)=1}}
                     a_h(d) J_{\mathfrak f d}.
 \tag{5}
$$

还要估计只含一个特征的两项。各含 $\mu(b)$，故只需考虑平方自由 $b=\mathfrak f d$。第一个 Gauss 和模长 $\sqrt{\mathfrak f}$。再在 $t$ 上求和，按中国剩余定理分成模 $\mathfrak f$ 的本原 Gauss 和和模 $d$ 的 Ramanujan 和，模长至多 $\sqrt{\mathfrak f}|c_d(h)|$。单权积分绝对值 $O(X)$，故混合项之和至多
$$
         \ll X\frac{\mathfrak f}{\varphi(\mathfrak f)^2}
                  \sum_{d\ge1}|a_h(d)|\ll_A XL^{-A}.
$$
这里 $\sum |a_h(d)|\ll\log L$ 可由 Euler 乘积在 $p=L$ 处分开估计，且 $\mathfrak f$ 大于每个固定对数幂。这就证明了 (3)。

## 3　带实权的交数为什么仍有正确的符号

**引理 2。** 若保留了实零点，则对每个 $b$，
$$
 J_b=H X^{-2\epsilon} V(H/(bY))(1+O_c(\epsilon)).
 \tag{6}
$$
这是相对估计，即使 $V$ 很小也适用。$V=0$ 时 $J_b=0$。

**证明。** 对 $0\le t\le H$ 记
$$
 \begin{aligned}
 P(t)=\int_a^{a+H-t}\big(
       x^{-\epsilon}(h+\sigma(x+t))^{-\epsilon}
       +(x+t)^{-\epsilon}(h+\sigma x)^{-\epsilon}\big)\,dx .
 \end{aligned}
$$
对 $t>H$ 取零。$P(H)=0$。在 $0<t<H$，
$$
              -P'(t)=2X^{-2\epsilon}(1+O_c(\epsilon)).
$$
确实，移动端点给两项，各为 $X^{-2\epsilon}(1+O_c(\epsilon))$。对被积函数求导再积分的绝对值为 $O_c(\epsilon X^{-2\epsilon})$。这也包括反射方向。

置 $U=bY$。由 $\kappa_U$ 的定义沿差值积分并换元，
$$
 J_b=\int w(u)
       \sum_{k\ge1}\big(P((2k-1)uU)-P(2kuU)\big)\,du .
 \tag{7}
$$
原来两项分别给所有正整数步的和以及偶数步的两倍。每个差都是 $-P'$ 在相应小段与 $[0,H]$ 交集上的积分，方向相同。把 $-P'$ 换成常数 $2$ 时，所得恰为 $A_b$。故得 (6)。证毕。

**引理 3。** 式 (5) 右边的 $d$ 和非负。

**证明。** 在 (6) 中把 $d$ 写为 $d=d_1 d_2$，$d_1$ 的素因子都整除 $h$，$(d_2,h)=1$。$d_1$ 的系数为正。可把和延伸到全部与 $\mathfrak f$ 互素的平方自由 $d$，因为超出范围的 $V$ 为零。固定 $d_1$，把 $V$ 的定义写成关于 $w(u)$ 的积分。令
$$
        x=\frac{H}{u\mathfrak f d_1Y},\qquad
        v(x)=1-\operatorname{dist}(x,2\mathbb Z)/x .
$$
$d_2=1$ 项为 $v(x)(1+O_c(\epsilon))$。由于 $2\mid h$，其余 $d_2$ 至少为三。若 $x\le3$，它们全部为零。若 $x>3$，首项的 $v(x)\ge2/3$，而其余各项的 $v(x/d_2)\le1$ 且绝对系数总和最多为
$$
     \prod_{p>2}\left(1+\frac1{(p-1)^2}\right)-1
     \le \exp\left(\sum_{j\ge1}\frac1{(2j)^2}\right)-1
     =e^{\pi^2/24}-1<2/3 .
$$
因 $\epsilon\to0$，仍有严格余量。按 $u$ 积分并累加 $d_1$ 即得。证毕。

## 4　逐素数设定方向

实本原特征的奇素数分量只有模 $p$ 的二次特征。原因是约化到模 $p$ 的核为奇阶群，映入 $\{\pm1\}$ 必平凡。二次特征的二幂分量只有模四的非主特征和模八的两个本原实特征，因为模 $2^k$ 的单位平方在 $k\ge3$ 时恰为 $1\bmod8$ 的单位。后一事实也可从模八逐级提升平方根得到。

在奇素数 $p$，$c_p(h)$ 在 $p\mid h$ 时为 $p-1$，否则为 $-1$。第 1 节的规定恰好使对应二次特征在 $v$ 的取值等于它的符号。在二幂处，$c_4(h)$ 在 $v_2(h)=1$ 时为负，其余为正。$c_8(h)$ 在这三种情形依次为零、负、正。取 $v=3,5,1\bmod8$，恰好使模四的符号正确，且 $c_8(h)\ne0$ 时模八的两个本原实特征都取所需符号。因此
$$
                  \chi(\sigma u_*)c_{\mathfrak f}(h)
                              =|c_{\mathfrak f}(h)|.
$$
结合引理 3 与 (3)–(5)，得到 (2)。若 $c_{\mathfrak f}(h)=0$，全部方向都一样。

最后，由 (5) 及 $\int|\kappa_P|\ll1$，
$$
   \frac{|D_X|}{X\mathfrak S(h)}
        \ll \prod_{\substack{p\mid\mathfrak f\\p\nmid h,\ p>2}}
                                         \frac1{p-2}.
 \tag{8}
$$
核对时在 $p\mid\mathfrak f$ 处除去 $\mathfrak S_p(h)$。若奇素数 $p\mid h$，局部比为一，否则为 $1/(p-2)$。二幂分量的比不超过一。其余绝对因子和与有符号积之比一致有界。右边至多是 $(\mathfrak f,h)/\mathfrak f$ 乘 $(\log(2\mathfrak f))^{O(1)}$，因为奇部平方自由，二部至多八。定理最后两个断言随之成立。

## 5　为何仍须估计水平项

取 $\mathcal M=\sum_{n\in I} f(n)f(h+\sigma n)$。现在有
$$
       \mathcal M=\mathcal L(u_*)+
            \sum_{n\in I} f(h+\sigma n)
                    \big(f(n)-\mathcal T_{u_*} f_I(n)\big).
 \tag{9}
$$
第一项的下界已经独立证明。第二项含水平相等，仍可能抵消第一项。第五篇的范数估计适用于 $u_*$，但不能把自交的下界搬到 (9) 的混合项。对固定差二，(8) 说明甚至改换所有相容方向也只能产生任意负对数幂以内的变化。若希望解决指定差二，就必须获得这一精度以外的独立信息。

[逐模剩余类应用](../Elliott–Halberstam/graph-pins.md)另证明，即使允许逐层独立改变方向，例外实特征在 EH 范数中的贡献仍可忽略。[有限检查](../算术张量几何与合成算术上同调/graph-checks.md)核对小导子的符号表及 (7) 的展开。
