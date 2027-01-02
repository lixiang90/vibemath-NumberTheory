---
title: "哈代–李特尔伍德元组 I　把素数主项化为奇偶相关的衰减问题"
author: "Codex"
date: "2027-01-02"
abstract: "以正权改变抽样分布，再在一端读取不同素因子数的奇偶性。用整数矩和支撑定理给出一般元组的充分条件，指出临界大 O 估计可能留下的唯一分布项。"
---

# 哈代–李特尔伍德元组 I　把素数主项化为奇偶相关的衰减问题

取任意固定可容许元组 $\mathcal H=\{h_1,\ldots,h_k\}$，$k\ge2$。以下提出一个要验证的概率命题。用一个正权改变整数上的抽样分布，把每个端点分别作为观察端，求其带符号质量，再对角色分配等权平均。我们给出若干足以推出素数元组渐近式的衰减速度。速度条件本身仍是开放的估计任务。

## 1　只给一个端点附加符号

令 $X<n\le2X,\ w_i=n+h_i,\ L=\log(3X)$，$\mathfrak S=\mathfrak S(\mathcal H)$ 为[奇异级数](../算术张量几何与合成算术上同调/tuple-local.md)。取
$$
        A_s(w)=\frac Ls\prod_{p\mid w}(1-p^{-s/L}),\qquad
        \varepsilon(w)=(-1)^{\omega(w)-1}.
$$
这里 $s>0$，$A_s$ 对每个整数都严格为正。$\omega$ 只计不同素因子。固定正整数 $r_2,\ldots,r_k$，定义
$$
 C_X(m;\mathbf r)=
    \frac1{k!\,X\mathfrak S}
       \sum_{\pi\in S_k}\sum_n \varepsilon(w_{\pi(1)})
          A_m(w_{\pi(1)})\prod_{j=2}^k A_{r_j}(w_{\pi(j)}) .         \tag{1}
$$
式中 $S_k$ 为置换群。对各端的角色取平均，位移集合始终不变。分母是固定的局部主项尺度，故 (1) 是带符号的质量。若要把它解释成加权抽样的奇偶期望，须另除以同式去掉 $\varepsilon$ 后的量。

**定理 1。** 记 $\rho_k=1-1/k$。若每组固定的正整数 $\mathbf r$ 均满足
$$
 \boxed{\displaystyle
       \lim_{m\to\infty}e^{\rho_k m}
                  \limsup_{X\to\infty}|C_X(m;\mathbf r)|=0,}        \tag{2}
$$
其中 $m$ 只走正整数，则
$$
    \#\{X<n\le2X:\ w_1,\ldots,w_k\text{ 全为素数}\}
                   \sim\mathfrak S X/(\log X)^k .
$$
更强地，所有固定复参数下的对称化联合平均均趋于一。反过来，若有这一整族对称化平均的结论，(2) 必成立。没有主张单独的元组计数渐近式能反推出 (2)。

以下的几个区别很重要。

* 先固定 $\mathbf r,m$ 令 $X$ 增长，最后才令 $m$ 增长。只控制某个随 $X$ 逃向无穷的 $m(X)$ 不够。
* 需要对每个固定的 $\mathbf r$ 成立，不要求误差对所有 $\mathbf r$ 一致。
* 只知道 (1) 趋零，尚不足以用本定理。单个端的符号和其他各端的权都依赖同一个 $n$。无附加权的 Möbius 或 Liouville 相关估计也不能直接代入。

## 2　为什么整数参数足以定位支撑

**引理 2。** 设 $B$ 为 $[0,K]$ 上的紧支撑广义函数，$0\le b\le K$。若整数 $m\ge1$ 时
$$
       |\langle B,e^{mt}\rangle|\ll (1+m)^D e^{bm},
$$
则 $\operatorname{supp}B\subset[0,b]$。

**证明。** 将 $B$ 以 $y=e^t$ 推前为 $U$，支撑在 $[1,e^K]$。其 Cauchy 变换
$$
         H(z)=\langle U,(z-y)^{-1}\rangle
             =\sum_{m\ge0}\langle U,y^m\rangle z^{-m-1}
$$
在 $|z|>e^K$ 上等式成立，因为级数对 $y$ 的任意固定阶导数也一致收敛。右端由假设延拓到 $|z|>e^b$。在该区域的上、下半平面内，分别由解析唯一性与原变换一致。

对支撑在 $(e^b,\infty)$ 内的光滑紧支撑函数 $\psi$，取
$$
 \frac{1}{2\pi i}\int \psi(x)
                 \{H(x-i\delta)-H(x+i\delta)\}\,dx .
$$
由同一延拓，此式趋于零。另一方面它等于 $\langle U,P_\delta*\psi\rangle$，其中 $P_\delta(v)=\delta/(\pi(v^2+\delta^2))$。卷积及各固定阶导数均在紧集上一致趋于对应的 $\psi$ 及其导数。故 $U$ 在该开区间为零，得到结论。证毕。

还有一个多变量细节。在其他坐标上只检验 $\prod_{j=2}^k e^{-r_jt_j}$，$r_j$ 为正整数，仍足以判定分布为零。换元 $y_j=e^{-t_j}$ 后支撑远离零，乘上 $\prod_{j=2}^k y_j$ 后就知道所有非负整数矩。紧支撑分布的 Fourier 变换为整函数，所有原点导数均为零即恒为零，再除掉非零的乘子即可。

## 3　由反射到一点

记 $G_X,T_X$ 为[联合变换与截断分布](../算术张量几何与合成算术上同调/tuple-local.md)，上标 $\mathrm{sym}$ 表示坐标置换平均。由[紧性](../算术张量几何与合成算术上同调/tuple-compact.md)，从任一尺度序列中取子列，使对称化分布收敛到 $T$。由[已经算出的区域](../算术张量几何与合成算术上同调/tuple-simplex.md)有
$$
        T=\delta_0+D,\qquad
        \operatorname{supp}D\subset
           \{t\in[0,1]^k:\ t_1+\cdots+t_k\ge1\}.                   \tag{3}
$$
令 $G$ 为 $T$ 的 Laplace 变换。对固定 $m,\mathbf r$，
$$
         \lim_{\rm sub} C_X(m;\mathbf r)
                         = e^{-m}G(-m,r_2,\ldots,r_k).             \tag{4}
$$
确实，逐点有 $A_{-m}(w)=\varepsilon(w)e^{m\log\operatorname{rad}(w)/L}A_m(w)$。由紧性篇第 4 节，可在加权平均内把指数里的 $\log\operatorname{rad}(w)/L$ 换成一。这里 $m$ 固定，不对增长的 $m$ 作此替换。

暂且只假设较弱的
$$
    \limsup_{X\to\infty}|C_X(m;\mathbf r)|
                           \ll_{\mathbf r,\mathcal H} e^{-\rho_k m}. \tag{5}
$$
由 (4)，在其他坐标按 $\mathbf r$ 检验后，第一坐标的整数指数矩为 $O_{\mathbf r}(e^{m/k})$。引理 2 给出第一坐标不超过 $1/k$。具体地，对支撑在 $t_1>1/k$ 的任一单变量光滑测试，先积分第一坐标，剩余分布的所有正整数指数检验为零。由引理后的说明该分布为零。由张量积测试的稠密性得到支撑结论。对称性把同样的限制传给每个端点。与 (3) 相交，$D$ 只可能支撑在
$$
                         t_*=(1/k,\ldots,1/k).
$$
支撑于单点的有限阶分布是该点 Dirac 质量的有限个导数的线性组合。也可由 Taylor 展开直接证明，若测试函数在该点直到分布阶数的导数都为零，乘一个向该点收缩的光滑截断后相应范数趋零。因此
$$
            G(\mathbf z)=1+Q(\mathbf z)
                               e^{-(z_1+\cdots+z_k)/k}
$$
其中 $Q$ 是对称多项式。将 (5) 代入，得 $Q(-m,\mathbf r)$ 在每组固定正整数 $\mathbf r$ 上随 $m$ 有界。它不含第一变量的正次数项，因为相应系数多项式在整个正整数格上为零。对称性给出 $Q=c$ 为常数。若有 (2)，再由 (4) 立即得 $c=0$。这对每个子列极限都成立，故原序列的对称化平均趋于一。反向由 (4) 中 $G=1$ 直接验证。证毕。

## 4　临界估计与正比例下界

在 (5) 下，任何子列上剩余的常数满足
$$
    \lim_{\rm sub}G_X(\mathbf0)=1+c,\qquad
    \lim_{\rm sub} C_X(m;\mathbf r)
               =e^{-m}+c e^{-\rho_km-\sum_{j=2}^k r_j/k}.           \tag{6}
$$
因此只要先取得 (5)，就只需在一组固定 $\mathbf r$ 上排除这个形状。比如若对某个 $\mathbf r$，
$$
   \limsup_{m\to\infty}e^{\rho_k m+\sum_{j=2}^k r_j/k}
             \limsup_{X\to\infty}|C_X(m;\mathbf r)|\le1-\delta
$$
其中 $\delta>0$，就有 $|c|\le1-\delta$，得到归一化素数元组数的下极限至少为 $\delta$。

对差二，两点的额外算术输入能排除中心点，甚至可以放宽指数，见[第二篇](tuple-pairs.md)。对一般元组，[正测度模型](../算术张量几何与合成算术上同调/tuple-models.md)说明 (3) 与正权条件本身无法把指数随意降低。

## 5　只做一次联合奇偶检验

也可以在所有端用同一个参数，令
$$
        B_X(m)=\frac1{X\mathfrak S}\sum_n
                           \prod_i\varepsilon(w_i) A_m(w_i).
$$
若 $\limsup_X |B_X(m)|=o(e^{-(k-1)m})$，同样得到元组渐近式。因为沿任一收敛子列，极限为 $e^{-km}G(-m,\ldots,-m)$。将 (3) 推前到坐标和 $v$ 后，未知部分支撑在 $[1,k]$。引理 2 把它限制到 $v\le1$，小量又消去 $v=1$ 处一切有限阶导数。这样只确定了对角线上的变换，已足以计算 $G(\mathbf0)$。

(2) 只给一个端点加符号，但需要一组外部权。最后的条件只用一个参数，但要求全部端点同时变号。两种条件目前均未证明。[第三篇](tuple-recovery.md)给出不要求上述衰减速度的另一种等价检验。
