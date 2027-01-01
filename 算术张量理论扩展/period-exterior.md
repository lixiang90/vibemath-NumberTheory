---
title: "任意方向的外幂分解与正合维数定理"
author: "Codex"
date: "2027-01-01"
abstract: "用一处缺失的交换关系和相邻交替张量的共同基，证明纯扩张的每个作用次数都按同次外幂变化。由此得到任意方向数下正合维数的上界及三方向二次包比较定理。"
---

# 任意方向的外幂分解与正合维数定理

[第三辑的作用分次](mixed-diagonal.md)把零作用端点间的扩张分成 $H_D^{n,\ell}$，其中 $n$ 是 Yoneda 阶数，$\ell$ 是作用次数。已知 $\ell\ge n$，等号时按 $\Lambda^nD^*$ 变化。本文证明**所有**作用次数都按外幂变化。因此即使一次箭头能跨任意大的几何权差，方向数本身也给出正合维数的上界。

## 一、定理

用[基本定义](mixed-foundations.md)的 $P,J,K$。只需要加性复线性底层、严格降权的 $P$ 双模 $J$ 及二次乘法 $J\otimes_P J\to K$。有限直和与复有限维空间的张量指取相应份数。以下所有短列在底层逐项分裂。不要求 $P$ 半单、态射有限维或 $J$ 平坦。

在位置 $0,\ldots,\ell$ 上定义正合范畴 $\mathcal C_\ell$。对象是有限图
$$
 M_0\xrightarrow{d_1}M_1\xrightarrow{d_2}\cdots
       \xrightarrow{d_\ell}M_\ell,\qquad
 d_i\in J(M_{i-1},M_i),\qquad d_{i+1}d_i=0\ \text{于 }K.
$$
态射是逐位置的保权交织箭头。记 $X[i]$ 为只占位置 $i$ 的对象，令
$$
 C^{n,\ell}(X,Y)=
     \operatorname{Ext}^n_{\mathcal C_\ell}(X[0],Y[\ell]).
$$
这里的方括号表示位置。$C^{n,\ell}$ 完全不含方向空间。

**定理 1。** 对任意有限维 $D$ 及零作用端点，存在自然同构
$$
 \boxed{\displaystyle
 H_D^{n,\ell}(X,Y)\simeq C^{n,\ell}(X,Y)\otimes\Lambda^\ell D^* .}
 \tag{1}
$$
沿 $f:D'\to D$ 限制作用，对应 $1\otimes\Lambda^\ell f^*$。特别当 $\ell>\dim D$ 时左侧为零。对任意两个混合端点 $M,N$ 有
$$
              \operatorname{Ext}^n(M,N)=0\qquad(n>\dim D).
 \tag{2}
$$

计算 $H_D^{n,\ell}$ 时可在下列范畴 $\mathcal A_D$ 工作。位置仍为 $0,\ldots,\ell$。第 $i$ 步改为 $A_i:D\to J(M_{i-1},M_i)$，条件为
$$
            A_{i+1}(v)A_i(u)-A_{i+1}(u)A_i(v)=0
                 \quad(1\le i<\ell).
 \tag{3}
$$
这是[分次覆盖](mixed-diagonal.md)中第 $0$ 位到第 $\ell$ 位的计算。具体地，切去更高位置是正合商，与延零有正合伴随。可先把几何权截在两端用到的最小值和最大值之间，用低权子对象及高权商的正合伴随。再把覆盖上界取到最大权加 $\ell$，所有位置都容纳得下。于是可以用无额外权界的 $\mathcal A_D$。以下先设 $\ell\ge2$，$\ell=0,1$ 也可直接用同一构造，空张量取 $\mathbf C$。

## 二、少一处关系，跨过该处的扩张为零

固定 $1\le i<\ell$，删去 (3) 中下标 $i$ 的条件，所得范畴记 $\mathcal A_D^{(i)}$。其对象就是左右两段 $[0,i]$ 和 $[i,\ell]$ 的对象，在位置 $i$ 取同一底层。两段范畴记 $L,R$。这里没有删箭头。

**引理 2。** 对任意 $M,N$，限制映射
$$
 \operatorname{Ext}^q_{\mathcal A_D^{(i)}}(M,N)\longrightarrow
      \operatorname{Ext}^q_L(M_L,N_L)\oplus
      \operatorname{Ext}^q_R(M_R,N_R)
 \tag{4}
$$
在 $q=1$ 满射，在 $q\ge2$ 为同构。因而从 $X[0]$ 到 $Y[\ell]$ 的一切扩张均为零。

**证明。** 一次列取逐项分裂后由各箭头的右上角给出。左右任意两份这样的列可直接拼起，故满射。若两边的类都为零，两边各是换分裂的余边界。两套换分裂的保权箭头只可能在 $i$ 处不一致。减去一份全图换分裂后，只剩左段上由 $i$ 处某个 $c:M_i\to N_i$ 给出的余边界，右段为零。于是 (4) 的一次核对第二变量的可容许满射总是满射地传递，因 $c$ 可沿底层分裂满射提升。对所述特殊端点，$c=0$。

右边任一正阶类都能沿全图的某个可容许单射 $N\to N'$ 消去。先用左段代表列的第一个单射消去左侧，在右段只须将位置 $i$ 按同一单射扩大，新增直和项的出箭头取零。再用右段同样操作消去另一份，此时在左段只把入箭头后合成扩大映射即可。先前的零保持为零。

对 $q\ge2$ 归纳。满射性由刚才的消去和长正合列给出，前一次只需满射。为证单射，取映到零的类，沿代表列的单射 $N\to N'$ 消去。记余核 $N''$。原类是 $N''$ 的一个 $q-1$ 次类的边界。限制到两段后，这个低次类来自 $N'$。用低次满射在全图中减去相应原像，余下的低次类在 (4) 的核内。若 $q>2$，此核按归纳为零。若 $q=2$，一次核的上述提升性质保证它也来自 $N'$，所以边界仍为零。对特殊端点，左右每一侧都有一个端点为零。零阶显然。$\square$

## 三、把张量上的线性运算送入扩张群

记 $L_i(D)\subset D^{\otimes\ell}$ 为在第 $i,i+1$ 两处反对称的子空间，即这两处由 $u\otimes v-v\otimes u$ 张成，其他位置任意。我们将给**每个**满足
$$
      T:(D')^{\otimes\ell}\to D^{\otimes\ell},\qquad
                          T L_i(D')\subset L_i(D)
 \tag{5}
$$
的线性映射定义一个线性运算
$$
             [T]:H_D^{n,\ell}(X,Y)\to H_{D'}^{n,\ell}(X,Y).
$$
它对 $T$ 本身线性。关键之处是 $T$ 不必是同一线性映射的张量幂。

令 $V=D^*\otimes D'$。在 $V^{\otimes j}$ 里，把 $D^*$ 因子与 $D'$ 因子各按原序排好。对所有 $1\le i<j$，模掉相邻两处的
$$
               \operatorname{Sym}^2 D^*\otimes\Lambda^2 D'
 \tag{6}
$$
与其余任意因子的张成空间。记商为 $W_j$，$W_0=\mathbf C$。这里对称与反对称均指张量子空间。右边添一个因子给映射 $W_{j-1}\otimes V\to W_j$。选基 $d_s$ 及对偶基 $\epsilon_s$，构造正合函子
$$
 \begin{aligned}
  (FM)_j&=M_j\otimes W_j,\\
  (FA)_j(u')&=\sum_s A_j(d_s)\otimes
                          (w\mapsto w\cdot(\epsilon_s\otimes u')) .
 \end{aligned}
 \tag{7}
$$
它从 $\mathcal A_D$ 到 $\mathcal A_{D'}$。确实，检查新交换子时，最后两个 $D'$ 因子反对称，两个旧作用的系数因 (3) 对称，故被 (6) 消掉。此构造不依赖基。

$W_\ell^*$ 正是 (5) 的空间，因为对称张量的零化子是反对称张量。对 $F$ 作用于扩张列后，源仍为 $X[0]$，靶为 $Y[\ell]\otimes W_\ell$。沿 $1_Y\otimes T$ 推出，得到 $[T]$，这里把 $T$ 视作 $W_\ell$ 上的泛函。推出保证线性。

若 $T=f^{\otimes\ell}$，则 $[T]$ 就是沿 $f$ 限制作用。各位置用 $f^{\otimes j}$ 作为 $W_j$ 的泛函，给 (7) 到通常限制函子的自然变换，两端恰为恒等与所用泛函。逐项列映射即给出结论。尤其 $[1]=1$。

**引理 3。** 若对某一个 $i$ 有 $T L_i(D')=0$，则 $[T]=0$。

**证明。** 在每个 $j\ge i+1$ 的第 $i,i+1$ 处把 (6) 扩大为
$$
                       (D^*)^{\otimes2}\otimes\Lambda^2 D'.
$$
新商仍可在右边添因子，且 $T$ 通过新商。旧商到新商的投影给出函子之间的自然变换，故算出的 $[T]$ 相同。现在 (7) 在这一步完全无需源的交换关系，于是通过忘掉这条关系的 $\mathcal A_D^{(i)}$ 分解。引理 2 给零。$\square$

## 四、共同的三角基

**引理 4。** $[T]$ 仅依赖 $T$ 在全交替部分 $\Lambda^\ell D'$ 上的限制。

**证明。** 给 $D'$ 选一组有序基。对任一长度 $\ell$ 的基词，按极大严格下降连续段切开，在各段内部取不归一化交替和，段间取张量积。所得向量首词为原词，系数一，其他词均在字典序中更小。因此这组向量是基。

原词在 $i$ 处严格下降时，该向量在 $L_i(D')$ 中。这样的词数为 $\binom{\dim D'}2(\dim D')^{\ell-2}$，正是子空间维数。故一组基同时适合所有 $L_i(D')$。全交是整词严格下降给出的全交替部分。

若 $T$ 在全交为零，按此基把 $T$ 拆成一次只作用于一个基向量的线性映射。各项仍满足 (5)，因为各子空间由共同基的子集张成。每个非零项的词都至少有一处没有下降，所以该项在对应的 $L_i(D')$ 上为零。由引理 3 及线性即得。$\square$

这一步给出 $\ell>\dim D$ 时的消失，取 $D'=D,T=1$ 即可。为辨认余下的系数，还需要两个显式函子。

## 五、分离出没有方向参数的群

一方面，送 $M\in\mathcal A_D$ 到 $\mathcal C_\ell$ 中的
$$
       M_j\otimes\Lambda^jD^*,\qquad
       d_j=\sum_s A_j(d_s)\otimes(w\mapsto w\wedge\epsilon_s).
 \tag{8}
$$
相邻复合为零由 (3) 得出。作用在两端间的扩张上，得到 (1) 从左向右的映射 $\Delta$。对 $D$ 的线性代换，逐项用外幂拉回即得自然性。

另一方面，固定 $\alpha_1,\ldots,\alpha_\ell\in D^*$，从 $\mathcal C_\ell$ 回到 $\mathcal A_D$，令 $A_j(u)=\alpha_j(u)d_j$。记此函子给出的扩张映射为 $S_\alpha$。用
$$
        m\longmapsto m\otimes
                (\alpha_1\wedge\cdots\wedge\alpha_j)
$$
作自然变换，得
$$
            \Delta S_\alpha(c)=c\otimes
                       (\alpha_1\wedge\cdots\wedge\alpha_\ell).
 \tag{9}
$$
所以 $\Delta$ 满射。

为证单射，对每个递增指标组 $I=(i_1,\ldots,i_\ell)$，先在 $\Delta$ 上取 $d_{i_1}\wedge\cdots\wedge d_{i_\ell}$ 坐标，再用 $\alpha_j=\epsilon_{i_j}$ 作 $S_\alpha$。所得复合恰为 $[T_I]$，其中
$$
 T_I(u_1\otimes\cdots\otimes u_\ell)
    =\left(\prod_j\epsilon_{i_j}(u_j)\right)
           \sum_{\sigma}\operatorname{sgn}(\sigma)
                    d_{i_{\sigma(1)}}\otimes\cdots\otimes d_{i_{\sigma(\ell)}} .
 \tag{10}
$$
确实，在 (7) 的第 $j$ 位取映射
$$
       W_j\to\Lambda^jD^*,\qquad
       \bigotimes_{k=1}^j(\xi_k\otimes u_k)
       \longmapsto \left(\prod_k\epsilon_{i_k}(u_k)\right)
                              \xi_1\wedge\cdots\wedge\xi_j .
$$
它消去 (6) 且与添因子的箭头相容，末端再取坐标即为 (10)。每个 $T_I$ 的像全交替，所有 $T_I$ 的和在全交替张量上恰为恒等，按一个严格递增词的交替和即可核对，无需除以 $\ell!$。由引理 4，所有复合之和为恒等。故 $\Delta$ 单射。$\ell=0$ 时只剩分裂底层，$\ell=1$ 时上述求和就是基展开。定理 1 的 (1) 得证。由 $\ell\ge n$ 及两个端点的有限过滤，用长正合列即得 (2)。$\square$

## 六、对混合动机的三个结论

**推论 5。** 在[第三辑的三个循环模型](mixed-foundations.md)中，正合维数恰为 $r=\dim D$。零作用端点的顶次群为
$$
           Q_r(X,Y)\otimes\Lambda^rD^* .
$$
证明是 (2) 及[对角定理](mixed-diagonal.md)。非零下界用 $r$ 个独立方向，在 $r$ 个位置逐个取点差。原始外积非零且权差恰为 $r$，见[纯乘积](mixed-products.md)。在标记层可用同一有限位的中心化点测度，连续模型只需原有的有限位点差。$r=0$ 取单位的恒等。

**推论 6。** 当 $\dim D\le3$ 时，用二次包 $Q$ 作系数的[模比较](period-derived.md)在任意端点的全部次数上都是同构，故给出有界导出范畴的全忠实嵌入。

确实，零作用端点在零、一、二次只有对角项，在三次由 (1) 和维数也只能有对角项。更高阶两边都为零。由端点权过滤和五引理推广到任意端点，再用有界复形的截断三角即可。特别在光滑逐地方模型 $Q=R$，三个方向时连全部非对角问题也已解决。在标记模型，$Q\to R$ 有[三次核](period-kernel.md)，故三个方向时两份模比较已给出不同答案。

**推论 7。** 检查所有方向数下的二次包导出全忠实性，等价于检验所有 $\ell>n$ 的 $C^{n,\ell}$ 消失。第一次可能的失败是 $C^{3,4}$，只须用四个方向检验。给定两个零作用端点和 $\ell$，各方向上的这个系数群完全相同。

[四步矩阵判据](period-square.md) · [三重乘积](period-massey.md) · [第四辑导读](periods.md)
