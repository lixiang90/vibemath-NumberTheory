---
title: "任意方向数的纯扩张乘积与二次包"
author: "Codex"
date: "2027-01-01"
abstract: "在不假定整个扩张代数由一次生成的条件下，计算零作用对象间由一次 Yoneda 类生成的全部乘积。结果由循环根分次范畴的二次包和方向空间的外幂给出。并给出任何方向数的非零顶次例子。"
---

# 任意方向数的纯扩张乘积与二次包

设有 $r$ 个彼此交换的作用方向。哪些高次扩张是一次扩张经过**零作用中间对象**相继拼接得到的？[模比较](mixed-modules.md)可以在 $R=\operatorname{gr}_{\mathcal N}\mathcal M$ 中算它们的像，但高次对应本身可能已经人为取过商。下面精确确定在混合范畴中这些乘积满足哪些关系。

## 一、只强制长度二的关系

记 $P=R_0,J=R_1,K=R_2$。平衡张量积
$$
 (J\otimes_P J)(X,Y)=
     \left(\bigoplus_U J(U,Y)\otimes_{\mathbb C}J(X,U)\right)
          \big/\langle bf\otimes a-b\otimes fa\rangle
$$
允许一切可合成的保权箭头 $f$。设
$$
  Q=T_P(J)/\langle L\rangle,\qquad
  L=\ker(J\otimes_P J\longrightarrow K).
 \tag{1}
$$
也就是把有限路径线性化，允许任意两步用在 $K$ 中相等的两步和替换。称 $Q$ 为二次包。$Q_0=P,Q_1=J,Q_2=K$，总有逐次满射 $Q\to R$。在本节即使输入只有 $P,J,K$ 及满乘法，也可作 (1)。关于一般分次代数、一次和二次关系及混合对象间的联系，可参看 [Positselski 的工作](https://arxiv.org/abs/1006.4343)。

若 $R$ 是[循环模型的根分次范畴](mixed-foundations.md)，$Q$ 具有通常的外积。对于两条路径，先在第一组位置执行所有箭头，同时在第二组传递恒等，再反过来执行。任一相邻的不同组的步骤可互换，因为两者在 $K$ 中相等。保权步骤用 $P$ 的双模关系。把 (1) 中任意一个关系与恒等张量，仍在对应的二次核中。故外积良定义，结合、交换约束及其自然性均由逐步执行得到。这里包括一个常用的操作，在较长路径内部的一小段上验证关系，其他位置用恒等传递。

## 二、一次扩张所生成的精确子空间

固定 $D$，写 $\mathcal E^p(X,Y)$ 为
$\operatorname{Ext}^p_{\mathsf{Mix}_D}(\underline X,\underline Y)$
中经过零作用对象的 $p$ 个一次类的拼接所张成的子空间。零次取 $P$。中间对象任意取，允许直和。零作用对象本身可有几个不同的权，利用直和投影可将计算化为单个权的中间对象。

**定理 1。** 存在自然同构，保持复合，
$$
                     \mathcal E^p(X,Y)
                  \simeq Q_p(X,Y)\otimes\Lambda^pD^* .
 \tag{2}
$$
左侧到[模扩张群](mixed-modules.md)的比较恰为 $Q_p\to R_p$ 与恒等的张量积。

**证明。** 将一条由 $a_1,\ldots,a_p$ 依次组成的路径和线性函数 $\alpha_1,\ldots,\alpha_p$ 送到
$$
        [a_p\otimes\alpha_p]\cdots[a_1\otimes\alpha_1] .
$$
一次类按[一阶公式](mixed-foundations.md)取。逐个中间位置拉回推出给 $P$ 平衡性。按模比较定理 4，纯端点间的二次比较是同构，所以在相邻两步上，固定箭头而交换两个线性函数使乘积变号，重复时乘积为零。相邻两箭头按 (1) 取任意关系也为零。因此上式只依赖于路径在 $Q_p$ 中的类及 $\alpha_p\wedge\cdots\wedge\alpha_1$，给出从 (2) 右边到左边的满射。

为证没有更多关系，**把模环境的系数改为 $Q$**。对象、态射、正合列与各作用的交换性只读到二次，所以原正合范畴完全不变。用[可表模分解](mixed-modules.md)在 $Q[D]$ 上作比较。一次类对应同一箭头，拼接按外积计算，因而右边经过上述满射再作这个比较就是恒等。满射为同构。最后在 $R[D]$ 上同算得到末句。$\square$

于是 $Q_p\otimes\Lambda^pD^*$ 还是全部纯端点 Yoneda 群的自然直和因子，补空间为向 $Q[D]$ 模的比较核。若出现这一核，其类必须经过真正混合的中间对象才能产生。单、双方向时比较核为零，见[双方向定理](mixed-two.md)。

## 三、两个不同的截断试验

**试验一，普通根次数。** 将 $R$ 换成 $R/R_{\ge3}$ 只改变模环境，不改变 (2)。在 $\mathcal M_{\rm pl}$ 上取 $p$ 个素数，允许重复，写 $A=\mathbf1(-1)$，取 $\dim D\ge p$，定下线性无关的 $\alpha_i$。在
$$
           A^{\otimes p}\longrightarrow
           h\otimes A^{\otimes(p-1)}\longrightarrow
           \cdots\longrightarrow h^{\otimes p}
$$
中，第 $i$ 步在第 $i$ 个位置取 $w_{q_i}$，对应方向 $\alpha_i$。在 $R[D]$ 中该乘积有像
$$
     (w_{q_1}\otimes\cdots\otimes w_{q_p})
                       \otimes(\alpha_p\wedge\cdots\wedge\alpha_1)
                \ne 0 .
 \tag{3}
$$
权差恰为 $p$，故 $\mathcal N^{p+1}$ 在这对端点上为零，[根的幂公式](weight-layers.md)及分块唯一性给非零。若 $p\ge3$，改到截断的模环境中，其像为零。这说明两种对原混合对象均全忠实且像对短扩张封闭的阿贝尔嵌入，可以在更高扩张上给出不同答案。

**试验二，方向限制。** 沿线性映射 $D'\to D$ 预合作用，得到正合张量函子。在 (2) 上正是拉回外形式。若 $p>0$，(2) 中的元素为零，当且仅当在每个至多 $p$ 维方向子空间上的限制均为零。因为非零的向量值交替形式可以选一组 $p$ 个输入作非零求值。只用小于 $p$ 个方向则会丢掉 (3) 一类的全部信息。

## 四、从扩张重建对应的问题

全部一次类及所有二次拼接始终恢复 (1)。若 $Q\to R$ 为同构，则对 $\dim D\ge p$，
$$
           \mathcal E^p(X,Y)\simeq
                   (\mathcal N^p/\mathcal N^{p+1})(X,Y)
                            \otimes\Lambda^pD^*.
$$
在逐地方光滑模型，这个二次性有[三价树证明](quadratic-trees.md)和[全部对应的证明](quadratic-cycles.md)。它用到了从高次函数只保留一、二位置边缘量的特殊选择。对完整标记函数应使用 (2)，不能直接套用该证明。

这里说的二次性是关系由长度二生成。更高同调中关系之间的关系另需证明，不能只用二次性宣布 Koszul 性。

[扩张复形](mixed-modules.md) · [三价树](quadratic-trees.md) · [第三辑导读](mixed.md)
