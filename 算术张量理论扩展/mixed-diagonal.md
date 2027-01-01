---
title: "作用次数的分解与任意方向的对角扩张定理"
author: "Codex"
date: "2027-01-01"
abstract: "构造一个具有正合右伴随的有限分次覆盖，把纯端点的全部高阶扩张分成按作用次数编号的特征空间。证明次数低于扩张阶数时消失，相等时全部由纯端点的一阶类生成。结合二次表示定理恢复逐地方模型中的全部对角扩张。"
---

# 作用次数的分解与任意方向的对角扩张定理

[一次类的乘积](mixed-products.md)已经给出纯端点扩张群中的一族直和因子。现在说明它们在**整个群**中可以由怎样的内在条件认出。方向数任意，不要求保权范畴半单。

在 $\mathcal E=\mathsf{Mix}_D(\mathcal M)$ 中，对 $\lambda\in\mathbb C^\times$ 令 $s_\lambda$ 将各作用乘 $\lambda$。这是正合张量自等价，在零作用对象上恒等，因而作用于这些端点间的扩张群。记 $P,J,K$ 如[基本定义](mixed-foundations.md)，$Q$ 为[二次包](mixed-products.md)。

**定理 1。** 若 $X,Y$ 分别纯权 $w,v$，$d=w-v$，则有自然分解
$$
 \begin{aligned}
   \operatorname{Ext}^n_{\mathcal E}(\underline X,\underline Y)
                      &=\bigoplus_{\ell=n}^{d} H^{n,\ell}(X,Y),\\
   s_\lambda|_{H^{n,\ell}}&=\lambda^\ell,\qquad
   H^{n,n}(X,Y)\simeq Q_n(X,Y)\otimes\Lambda^n D^* .
 \end{aligned}
 \tag{1}
$$
空和为零。$H^{n,n}$ 恰由通过零作用对象的一阶扩张乘积张成。乘积使两个指标各自相加。$n=0,1,2$ 时只有对角项。特别当 $d=n$ 时最后一式算出了**全部**扩张。当 $n>d$ 时任意方向数下均消失。

这里没有预先假定一个无穷维 Yoneda 群上的乘法群作用可对角化。第二个指标来自下面的有限构造。

## 一、正合伴随和作用次数

先限制在权 $\le w$ 的满正合子范畴 $\mathcal E_{\le w}$。包含有正合右伴随 $W_w$。若 $L\dashv R$ 都正合，则有
$$
           \operatorname{Ext}^n(LU,V)\simeq
                   \operatorname{Ext}^n(U,RV).
 \tag{2}
$$
在 Yoneda 列上，正向先用 $R$ 再沿单位拉回，反向先用 $L$ 再沿余单位推出。自然变换给逐项列映射，端点处的两个三角恒等式给出互逆，零次就是伴随。故上述限制不改变计算，$v>w$ 时也立即得零。

在 $\mathcal E_{\le w}$ 的基础上多记一个非负整数 $i$。几何权为 $u$ 的位置只允许
$$
                        0\le i\le w-u.
$$
取分解 $M=\bigoplus M_{u,i}$，每个作用从 $(u,i)$ 到若干 $(u',i+1)$，其中 $u'<u$。态射同时保持两个分次，仍要求作用在 $K$ 中交换，正合性在底层逐项分裂。这是一个正合范畴 $\widetilde{\mathcal E}_w$，按[上三角矩阵证明](mixed-foundations.md)逐分次核对即可。

忘记 $i$ 的函子 $L$ 有正合右伴随
$$
                 (RM)_{u,i}=M_u\quad (0\le i\le w-u).
 \tag{3}
$$
在每个 $i$ 上复制作用 $A_{u'u}$，目标取 $i+1$。因为 $w-u'\ge w-u+1$，所有原有分量都能复制，二步复合也无边界损失。每个对象只有有限个权，故只用了有限直和。将 $LU\to M$ 按源的 $i$ 拆开，恰为 $U\to RM$ 的各个分量，交织等式逐个 $i$ 成立。这证明伴随。余单位逐权将各份相加。

以 $X[0]$ 表示 $i=0$ 处的零作用对象，$Y[\ell]$ 类似。括号在本篇只记附加分次。由 (2) 得
$$
     \operatorname{Ext}^n_{\mathcal E}(\underline X,\underline Y)
      \simeq
         \bigoplus_{\ell=0}^{d}
         \operatorname{Ext}^n_{\widetilde{\mathcal E}_w}(X[0],Y[\ell]).
 \tag{4}
$$
反向在每一项上就是忘掉分次。一个分次对象到其 $s_\lambda$ 像有逐项乘 $\lambda^i$ 的自然同构。在一条以 $X[0]$ 为商端、$Y[\ell]$ 为子端的列上，这个列映射在两端分别为 $1$ 和 $\lambda^\ell$。所以 (4) 正是特征空间分解，不同 $\ell$ 不会混淆。该描述与所有方向坐标变换相容。

## 二、沿最短长度的归纳

**引理 2。** 在附加分次范畴中，若源集中在 $i$，靶集中在 $j$，则第 $n$ 次扩张在 $j-i<n$ 时为零，在 $j-i=n$ 时由经过分次 $i+1,\ldots,j-1$ 的零作用对象的短列拼接生成。允许同一附加分次含多个几何权。

**证明。** 零次用保分次条件，一次用右上角必须把 $i$ 送到 $i+1$。归纳设 $n\ge2$。写一条代表列为
$$
     \eta\,\xi,\qquad
          \xi\in\operatorname{Ext}^1(X[i],M),\quad
          \eta\in\operatorname{Ext}^{n-1}(M,Y[j]).
$$
$M$ 可以是混合的。因右上角只落到 $M_{i+1}$，$\xi$ 来自稳定子对象 $M_{\ge i+1}$ 的一份扩张。确切地说，在底层分裂下取子矩阵 $M_{\ge i+1}\oplus X[i]$，原作用限制到其上，沿包含推出即得原列。于是可同时将 $\eta$ 拉回这个子对象。

若 $j-i<n$，对 $M_{\ge i+1}$ 的每个分次商，至 $Y[j]$ 的分次差都小于 $n-1$。用归纳假设和逐层长正合列得拉回为零。若 $j-i=n$，同理 $M_{\ge i+2}$ 上的拉回为零。因此存在 $\eta'$ 使所需的 $\eta$ 是从
$$
     M_{\ge i+1}\longrightarrow M_{i+1}
$$
沿商映射拉回的 $\eta'$。把商映射改为作用在 $\xi$ 上的推出，得到第一份经过零作用对象的短列。再对 $\eta'$ 用归纳假设。$\square$

**定理 1 的证明。** 用引理 2 于 (4)。经过零作用对象的乘积每个一次因子在缩放下乘 $\lambda$，故恰落在 $\ell=n$，反向由引理 2。对角群由[二次包定理](mixed-products.md)算出。零、一次和二次群全部由这种乘积张成，二次用[模比较定理 4](mixed-modules.md)。自然缩放保持拼接，得乘积的双分次。$\square$

对任意混合端点 $M,N$，若 $M$ 的最大权减 $N$ 的最小权小于 $n$，则 $\operatorname{Ext}^n(M,N)=0$。依次在两个变量上用有限权过滤即得。这个结论与方向数无关。

## 三、逐地方模型的重建和适用边界

**推论 3。** 在光滑逐地方模型 $\mathcal M_{\rm pl}$，若 $w-v=d\ge0$，则
$$
 \boxed{\displaystyle
     \operatorname{Ext}^d_{\mathsf{Mix}_D}(\underline X,\underline Y)
                 \simeq
     \operatorname{Hom}_{\mathcal M_{\rm pl}}(X,Y)
                                      \otimes\Lambda^d D^* .}
 \tag{5}
$$
右侧用原对应空间。固定一组互异方向后，按外积顺序拼接即读出原复合。若 $d\le3$，则所有 $n\ne d$ 的扩张群为零。

**证明。** 用[二次表示](quadratic-cycles.md) $Q=R$ 及[权降幅公式](weight-layers.md)。此外 $J$ 恰降一个几何权。在 (3) 的分次范畴中 $u+i$ 因而保持不变，各值之间无箭头，分解为逐值直和。故 (4) 只可能有 $\ell=d$。当 $d\le3$，低于 $d$ 的次数至多二，定理 1 确保它们只能在 $\ell=n$ 处出现。$\square$

在完整标记模型，$J$ 已有跨任意多个权的[一阶类](mixed-vertical.md)。例如 $d=2$ 时一次和二次扩张可同时非零，前者读联合测度模二次根，后者读二次根本身再张量方向面积。相反，在逐地方模型上，若要排除所有非对角扩张，第一个尚需另证的情形是 $n=3,d=4$ 且 $\dim D\ge3$。不能只凭二次关系的生成性宣布整个代数满足 Koszul 性。

**后续结果。** [方向外幂公式](period-exterior.md)进一步证明，降幅四的这项在三个方向上也消失。四方向时由[三次扩张的矩阵判据](period-square.md)给出检测条件，其中非零算例采用有限的分次范畴，不能据此推断逐地方模型中也非零。

[双方向计算](mixed-two.md) · [二次包](mixed-products.md) · [混合动机导读](mixed.md)
