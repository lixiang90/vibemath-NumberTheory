---
title: "带循环系数的箭图扩张长正合列与乘积复形"
author: "Codex"
date: "2027-01-01"
abstract: "对权严格下降、对象有限支撑的箭图，证明任意正合系数范畴上的扩张长正合列。对单、双方向循环系数给出带乘积的总复形，验证与 Yoneda 拼接相容，算出任意混合端点并确定上同调维数。"
---

# 带循环系数的箭图扩张长正合列与乘积复形

令 $\mathcal E$ 为复线性正合范畴，有有限直和。给一张箭图，顶点集 $\mathscr I$，每对顶点间只有有限支箭头，每条箭头严格降低给定的整数权。用 $\mathcal B$ 表示取值在 $\mathcal E$ 的有限支撑表示，逐点正合。箭头由 $B_{ij}^*$ 参数化，选基后记 $a:i\to j$，其在 $M$ 上的值为 $M_a$。应用中取[算术联络箭图](mixed-arithmetic.md)。

## 一、只用底层扩张群的公式

对两个表示 $M,N$，令
$$
 \begin{aligned}
  L^q&=\bigoplus_i\operatorname{Ext}^q_{\mathcal E}(M_i,N_i),\\
  A^q&=\bigoplus_{i,j} B_{ij}\otimes
                   \operatorname{Ext}^q_{\mathcal E}(M_i,N_j),\\
  (\delta^q x)_a&=(N_a)_*x_i-(M_a)^*x_j .
 \end{aligned}
 \tag{1}
$$
这里 $A^q$ 的上标表示系数范畴内的次数。天然视负次为零。

**定理 1。** 有自然长正合列
$$
 \cdots\longrightarrow L^{n-1}\xrightarrow{\delta^{n-1}} A^{n-1}
    \longrightarrow\operatorname{Ext}^n_{\mathcal B}(M,N)
    \longrightarrow L^n\xrightarrow{\delta^n} A^n\longrightarrow\cdots .
 \tag{2}
$$
故 $\operatorname{Ext}^n_{\mathcal B}$ 是 $\ker\delta^n$ 被 $\operatorname{coker}\delta^{n-1}$ 的扩张。此处未选自然分裂。若 $\mathcal E$ 的 Yoneda 维数为有限的 $r$ 且有一条非零箭头，则 $\mathcal B$ 的维数为 $r+1$，假设 $\mathcal E$ 非零。

**证明。** 先取有限顶点。由于权严格下降，所有路径的总数有限。对于 $Z\in\mathcal E$，定义
$$
             (I_i Z)_t=\bigoplus_{\gamma:t\to i} Z,
$$
路径包括长度零。沿一条箭头 $e:t\to s$ 的映射，在每条从 $s$ 起的路径坐标上读取加前缀 $e$ 的坐标。对表示 $M$ 的映射 $M\to I_iZ$ 由 $M_i\to Z$ 唯一决定，其在路径 $\gamma$ 上是预合成 $M_\gamma$。这给出求第 $i$ 项的正合右伴随。由[正合伴随公式](mixed-diagonal.md)也得到每次扩张的同构。

有逐点分裂的短列
$$
     0\to N\longrightarrow\bigoplus_i I_iN_i
       \xrightarrow{\ d\ }\bigoplus_{a:i\to j} I_iN_j\to0 .
 \tag{3}
$$
在顶点 $t$ 的首映射取 $N_\gamma$ 的全体。若中项坐标为 $y_\gamma$，则
$$
             (dy)_{\gamma,a}=N_a y_\gamma-y_{a\gamma}.
$$
每条非空路径唯一地去掉最后一支箭头而成为 $\gamma$。所以给定长度零的坐标及右边全部值，就可按长度递增唯一恢复 $y$。这既验证逐点分裂，也给出核。箭头作用只添加前缀，与公式交换。对 (3) 取 $\operatorname{Ext}_{\mathcal B}(M,-)$ 的长正合列。经伴随，第一项后合成 $N_a$，第二项预合成 $M_a$，故正是 (1)。这在所有次数都成立，因为添加一支箭头的路径坐标是伴随中由求值间自然变换诱导的映射。

无限顶点时取含两端支撑的有限满子图，扩到更大图时在新顶点填零。限制回小图是正合左逆。每条有限 Yoneda 列及其等价关系所需的有限列映射链都能放入某个有限满子图。公式 (1) 的非零项只依赖两端支撑。在 (3) 上限制时投影到全部留在小图内的路径坐标，与首映射和 $d$ 交换，给出从限制列到小图列的映射。在伴随下对 (1) 正是恒等。故由 (2) 的核、余核两端同构可知中间群也同构。取并即证一般情形。

上界由 (2) 得到。取某条 $i\to j$，以及 $X,Y$ 使 $\operatorname{Ext}^r_{\mathcal E}(X,Y)\ne0$。仅在 $i,j$ 分别放 $X,Y$，则 $L^q=0$，而 $A^r\ne0$，得下界。$\square$

在最后例子中，$\operatorname{Ext}^n_{\mathcal B}(i\boxtimes X,j\boxtimes Y)$ 就是 $B_{ij}\otimes\operatorname{Ext}^{n-1}_{\mathcal E}(X,Y)$。同一顶点则只有 $\operatorname{Ext}^n_{\mathcal E}(X,Y)$。若底层是有限维向量空间，这还证明了[单一算术箭图](mixed-arithmetic.md)由所有顶点、箭头间的两项复形计算，包括任意混合联络端点。

## 二、带乘积的总复形

现设 $\mathcal E$ 为[单、双方向循环范畴](mixed-two.md)，也可取零方向。以 $C^\bullet(X,Y)$ 表示其[作用复形](mixed-modules.md)，$d$ 表示微分。将 (1) 的 $\operatorname{Ext}^q$ 全部改成 $C^q$，所得记为 $L_C^q,A_C^q$。因为箭头是闭的零次态射，$\delta d=d\delta$。定义
$$
 \begin{aligned}
    T^n(M,N)&=L_C^n\oplus A_C^{n-1},\\
    D(x,y)&=(d x,\delta x-d y).
 \end{aligned}
 \tag{4}
$$
若 $(x,y)$ 从 $M$ 到 $N$，$(u,v)$ 从 $N$ 到 $P$、次数为 $q$，令
$$
  (u,v)(x,y)=
      \left((u_i x_i)_i,\ (v_a x_i+(-1)^q u_j y_a)_{a:i\to j}\right).
 \tag{5}
$$
箭头位置排在循环外形式之前。两个箭头分量的乘积为零，源于单一箭图只有两列。

**定理 2。** (4) 与 (5) 计算全部混合端点的 Yoneda 群及其乘法，
$$
                H^n T(M,N)\simeq
                           \operatorname{Ext}^n_{\mathcal B}(M,N).
 \tag{6}
$$
在 $\dim D=r\le2$ 的循环模型，有非零算术箭头时维数恰为 $r+1$。

**证明。** 先逐式验证。$D^2=0$ 由两微分交换而来。乘法结合可在第二分量按唯一的一支箭头出现的位置展开。再用
$$
             \delta(ux)_a=(\delta u)_a x_i+u_j(\delta x)_a
$$
及 $d$ 的带符号 Leibniz 公式，即得 $D$ 的同一公式。零次闭元正是[共同范畴](mixed-arithmetic.md)中的交织态射。任一可容许短列在每个顶点的纯底层分裂，故对两变量分别给出复形的逐次短正合列。

下面验证正次数类能逐个沿可容许单射消去。固定 $M$，先在有限满子图内工作。对 $N=I_iZ$，$\delta:L_C^\bullet\to A_C^\bullet$ 逐次满射，核自然是 $C^\bullet(M_i,Z)$。事实上把一个顶点余链按其目标路径 $\gamma$ 分量记为 $x_\gamma$，一条箭头 $e$ 和其后的路径 $\eta$ 所在的分量为
$$
                       (\delta x)_{e,\eta}=x_{\eta e}-x_\eta M_e .
$$
给定长度零项及所有差值即可恢复各分量。在差值为零时恢复运算与 $d$ 交换。由核的包含或短正合列，$T(M,I_iZ)$ 的上同调因而是 $H^\bullet C(M_i,Z)$。

给一般 $N$ 的一个正次数类，先沿 (3) 首映射推入直和。它变为有限多个 $H^n C(M_i,N_i)$ 的元素。由[循环侧的比较同构](mixed-two.md)，每个都是 Yoneda 类，可沿某个可容许单射 $N_i\to N_i'$ 消去。再应用各 $I_i$ 并直和即消去原类。在无限图中选含两端支撑的有限满子图即可，填零后原类仍被消去。原复形只看两端的非零坐标。零方向时底层取分裂正合结构，正次数本来为零。

从 Yoneda 群到复形上同调的比较，将商端的恒等态射沿代表列逐次取连接映射。长正合列的自然性保证它不随列映射而改变，直和及端点的对角、加法映射给出可加性。构造本身与连接映射相容。由[比较同构的长正合列归纳](mixed-two.md)，上述正次数可消去性及零次识别给出 (6)。最后说明乘法。选一份短列的逐点纯底层分裂，循环右上角记为 $b_i$，算术右上角记为 $c_a$。提升商对象上的余循环 $(x,y)$，再取 (4) 的微分，其子对象分量为
$$
               ((b_i x_i)_i,\ (c_a x_i-b_j y_a)_a).
$$
这就是 $(b,c)$ 按 (5) 的左乘。零次取商对象恒等也说明 $(b,c)$ 是短列的比较类。任意高次 Yoneda 类都是短列拼接，故 (5) 正确计算乘法。维数由定理 1 及循环侧维数给出。$\square$

证明同样适用于任何已经有这样的复形、可容许短列逐次分裂成底层直和且连接映射由短列余循环左乘给出的系数范畴。因此可重复此构造，详见[多重方向](mixed-grid.md)。

## 三、一个由两种一次类决定的方块

取两顶点间一条箭头。固定两个顶点的循环短列，右上角为 $x_i,x_j$。想把商上的 $M_a$ 与子对象上的 $N_a$ 提升到两份短列中间项之间，必须选一个纯底层右上角 $y_a$，满足
$$
                   d y_a=N_a x_i-x_j M_a .
 \tag{7}
$$
所以障碍是 $\delta^1$ 的相应分量。若可解，固定顶点扩张的等价类后，所有全图扩张类构成 $\operatorname{coker}\delta^0$ 的主齐性空间。它同时容纳箭头有多个独立标记方向的情形。这个问题只用定理 1 的低次部分，实际计算 (7) 可直接用点差和水平块。

[共同范畴](mixed-arithmetic.md) · [多重方向](mixed-grid.md) · [混合动机导读](mixed.md)
