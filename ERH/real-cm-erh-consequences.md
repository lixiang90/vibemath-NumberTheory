---
title: "全实域与 CM 域 ERH 在判别式 229 与 7168 两例中的推论"
date: "2026-11-30"
abstract: "将 Axiom Math 的全实域与 CM 域定理应用于此前两个例子。证明主项为 x/48 与 x/32 的整窗正部均渐近于正常数乘 log Y，所有 m 次幂自由理想和的最优指数均为 1/(2m)，并求出 CM 平均高度的全域素理想逼近在任意远尺度上的最佳误差常数。"
---

# 全实域与 CM 域 ERH 在判别式 229 与 7168 两例中的推论

2026 年 11 月 29 日，Axiom Math 发布了所有全实数域和所有 CM 域的 Dedekind ζ 函数在 $\Re s>1/2$ 的无零定理。由函数方程，每个非平凡零点都在临界线上。11 月 27 日两篇计算采用的一般 Hecke 边界 $0.8733326374\ldots$，在这两例中均可直接换成 $1/2$，适用于任意高度。本文使用新定理作为文献输入，并把此前的整窗、理想和及高度公式化为具体结论。[Axiom Math 报告，定理 1.1–1.4](https://hexagonmath.org/2611.01389v1) · [11 月 27 日的比较及有限高度单零点证书](cm7168-erh-comparison.md)

## 哪些因子已经覆盖

固定上游提交 c578e9b。Lean 中全实域和 CM 域的入口分别是 `LiteratureERH.totallyReal_poleRemovedZeta` 和 `LiteratureERH.cm_poleRemovedZeta`，对主特征使用在 $s=1$ 解析延拓的去极点函数。另有全实域上无穷位符号全同的有限阶 Hecke 特征定理，以及全实域或 CM 域上有理 Dirichlet 特征经范数拉回的定理。形式化推导以袁新意–张寿武的平均 Colmez 定理、Dasgupta–Kakde 的 Brumer–Stark 定理、Dasgupta–Kakde–Silliman–Wang 的二进单位特化为三个显式外部公理。论文使用的 Cureton–Thorner $31/32$ 无零区由已有 Lean 依赖提供。本次核对依据固定提交的公开陈述和输入文件。[Lean 主定理](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/main.lean#L36-L65) · [三个外部声明与原始文献](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/external.lean) · [上游说明](https://github.com/AxiomMath/erh-totally-real/tree/c578e9b1b80b7d649bde82eb8f0ff02d176ae301)

* **六次例。** 设 $F_3=\mathbb Q[u]/(u^3-4u+1)$，$E=F_3(i)$。$F_3$ 及其正规闭包 $N$ 全实，$E$ 和 $M_{229}=N(i)$ 均为 CM 域。写 $\zeta_E=\zeta L_{-4}L_0L_1$，$H_{229}=L_0L_1$。这里 $L_0,L_1$ 是非主 Hecke 特征的整函数。在开临界带内，任一因子的零点都是乘积的零点。因此偶因子、奇扭转及其乘积的非平凡零点全部临界。[分解、导子与零点区间](cm229-qrh-boundary.md)
* **四次例。** 设 $F=\mathbb Q(\sqrt2)$，$K=F(\sqrt{-(3+\sqrt2)})$，其反射域为 $K^r=\mathbb Q(\sqrt{-(6+2\sqrt7)})$。两者及共同的正规闭包 $M_{7168}$ 都是 CM 域。$\zeta_K=\zeta L_8H_{7168}$、$\zeta_{K^r}=\zeta L_{28}H_{7168}$ 中的同一二面体因子因此也满足临界线定理。还可直接在 $F$ 上使用无穷位全奇的二次特征 $\eta_{K/F}$，因为 $H_{7168}=L_F(s,\eta_{K/F})$。[域、反射域与四阶特征](cm7168-erh-comparison.md)

报告的 CM 归约在四次例中可以显式写出。取全实四次域 $J=F(\sqrt{3+\sqrt2})$，其生成元满足 $t^4-6t^2+7=0$。设 $\epsilon=\chi_{-4}\circ N_{F/\mathbb Q}$，$\nu$ 为 $J/F$ 的二次特征。因 $\eta_{K/F}=\epsilon\nu$，诱导与范数拉回给出

$$
 L_J(s,\epsilon\circ N_{J/F})=L_F(s,\epsilon)\,H_{7168}(s).
$$

按本原 Hecke 因子取等式。若使用非本原 Dirichlet 特征，统一删去 $2,7$ 上方的 Euler 因子即可，它们在正实部可逆。等式左边和右边第一个因子都是全实域上的有理范数扭转，因此也直接给出 $H_{7168}$ 的无零性。[上游报告对 CM 归约的说明](https://hexagonmath.org/pdf/2611.01389v1)

## 两个完整窗口的正部恰为对数阶

分别令 $M=M_{229},M_{7168}$，$n=[M:\mathbb Q]=12,8$。写 $\Theta(x)$ 为在 $M$ 完全分裂的未分歧有理素数的 $\log p$ 之和，$A_Y(x)$ 为此前以这些素数为固定集合的双惰性平均。固定 $0<e<1/52$，$z=Y^{e/5}$。对两例分别存在常数 $\kappa_M>0$，使沿所有实数 $Y\to\infty$ 有

$$
 P_M(Y)=\int_Y^{Y^{3/2}}\left[A_Y(x)-\frac{x}{4n}\right]_+
              \frac{dx}{x^{3/2}}
       =\kappa_M\log Y+o(\log Y). \tag{1}
$$

这给出原问题要求的每个 $\eta>0$ 的 $Y^\eta$ 预算，并且每个充分大的完整窗口都满足。$\kappa_M$ 对固定域由下文的平均值确定。两个域有不同的平方项，主项依次为 $x/48$ 与 $x/32$。[双惰性平均的定义与转移](winpair-inert-transfer.md) · [六次例的平方项](cm229-one-sided-primes.md) · [四次例的平方项](cm7168-erh-comparison.md)

令 $\Psi_M$ 包含所有素理想幂，$\delta_M=\#\{g\in\operatorname{Gal}(M/\mathbb Q):g^2=1\}/n$。两例的 $\delta_M$ 分别为 $2/3,3/4$。对每个未分歧素数 $p$，$p^j$ 的系数为 $n\log p$ 当且仅当 $\mathrm{Frob}_p^j=1$，其余情形系数为零。分离一次与二次项，对平方项使用 Chebotarev 素数定理，对三次以上用 $O_M(x^{1/3}\log^2(2x))$，得到

$$
 \frac{\Theta(x)-x/n}{\sqrt x}
     =\frac{\Psi_M(x)-x}{n\sqrt x}-\delta_M+o(1).
$$

由于 $4A_Y(x)=\Theta(x)-\Theta(z)+O_{e,B}(Y^{-B})$，且 $\Theta(z)=o(\sqrt Y)$，这个渐近式对整窗上的平均也一致适用。仅用 ERH 下的点态素理想定理 $\Psi_M(x)=x+O_M(\sqrt x\log^2(2x))$，已给 $P_M(Y)\ll_M\log^3(2Y)$。求得 (1) 要再利用对数尺度上的均方。[Grenié–Molteni 的素理想定理](https://arxiv.org/abs/1312.4463)

置 $v=\log x$，以重数列出 $\zeta_M$ 的零点 $\rho=1/2+i\gamma$，包括可能的 $\gamma=0$。定义

$$
 F_M(v)=-\sum_{\rho}\frac{e^{i\gamma v}}{\rho},\qquad
 G_M(v)=\left[\frac{F_M(v)}{4n}-\frac{\delta_M}{4}\right]_+ .
 \tag{2}
$$

第一式在范数 $\|f\|_{S^2}=\sup_u(\int_u^{u+1}|f(v)|^2\,dv)^{1/2}$ 下取极限。为验证收敛，令 $b_k=\sum_{k\le\gamma<k+1}|1/\rho|$，单位高度的零点计数给 $b_k\ll_M\log(2+|k|)/(1+|k|)$。对任一有限尾段，以下右端只用该段的 $b_k$。用一个在 $[0,1]$ 上至少为 $1$ 的非负光滑紧支撑函数控制单位区间，展开平方。其傅里叶变换为 $O((1+|t|)^{-2})$，故有

$$
 \sup_u\int_u^{u+1}\left|\sum_{\rho\ {\rm in\ tail}}\frac{e^{i\gamma v}}{\rho}\right|^2dv
 \ll \sum_{k,l}\frac{b_kb_l}{(1+|k-l|)^2}
 \ll\sum_k b_k^2 .
$$

截去 $|\gamma|\le T$ 后右端为 $O_M(T^{-1}\log^2(2T))$。这允许重零点和任意靠近的纵坐标。一次积分的素理想显式公式含有绝对收敛的零点项 $-\sum_\rho x^{\rho+1}/(\rho(\rho+1))$。在分布意义下求导，由上述局部均方收敛可识别几乎处处的函数。当 $v\ge1$，

$$
 e^{-v/2}\big(\Psi_M(e^v)-e^v\big)=F_M(v)+O_M((1+v)e^{-v/2}).
$$

原点留数的导数是 $O_M(1+\log x)$，其余平凡零点项在 $x\ge e$ 的导数有界。跳跃处的取值不影响积分。[积分显式公式](https://arxiv.org/abs/1312.4465) · [单位高度的零点计数](https://arxiv.org/abs/1407.1375) · [素数误差的极限分布与几乎周期方法](https://arxiv.org/abs/1306.1657)

用 $F_M$ 的有限三角和代入 (2)。正部是 $1$-Lipschitz，所得函数在 $\sup_u\int_u^{u+1}|\cdot|$ 的范数下逼近 $G_M$。每个有限近似是有限维环面上连续函数沿直线的限制，可由三角多项式一致逼近。因此 $G_M$ 有与起点无关的长区间平均 $\mathcal M(G_M)$，证明只用非零频率的指数函数长平均趋于零。由前述一致转移与 $dx/x=dv$，在 $[\log Y,\frac32\log Y]$ 上积分即给 (1)，其中 $\kappa_M=\frac12\mathcal M(G_M)$。

还须证明这个均值严格为正。Landau 的素理想余项振荡定理给出 $\Psi_M(x)-x=\Omega_+(\sqrt x\log\log\log x)$。该定理中的实零点校正在 ERH 下为 $O_M(\sqrt x)$，只计素理想和计入其幂也相差 $O_M(\sqrt x)$。因此在某个足够大的点，归一化的 $\Psi_M(x)-x$ 严格超过 $n\delta_M+1$。由 $\Psi_M$ 单调，这种带正余量的超过在右侧一段正长度区间上持续，结合显式公式便有 $\int_I G_M>0$。函数 $u\mapsto\int_u^{u+1}G_M(v)\,dv$ 是非负的一致几乎周期函数，在某处为正。其接近周期的平移相对稠密，由连续性可在有界间距的正长度区间上保持一固定正下界，故其均值严格为正。它的均值等于 $\mathcal M(G_M)$，因为端点处至多损失两个有界的单位区间积分。这证明 (1) 的正性，无需零点纵坐标线性无关。[Landau 的振荡定理及实零点项，Kaczorowski–Staś 式 (1.1)–(1.2)](https://doi.org/10.4064/cm-56-1-185-197)

此前六次例还有一个不同的量，即混合 CM 型对应格映射的最小正奇异值代价 $C_*(Y)$。将新定理代入此前的临界线渐近式，得到 $C_*(Y)\sim c_{229}W\log Y$，其中 $W=\lceil Y^3\rceil$，$c_{229}>0.61070$。该数值下界属于格映射常数。式 (1) 中两个素数积分的常数由 (2) 定义。若只保留平方根以上素数的带符号进位和 $D_n$，旧稿给出 $D_n=\log r_n+O(\sqrt n)$ 及 $C_*=4\sum_n k_n[\log r_n]_+$。由 $k_n=\lfloor W/n^{3/2}\rfloor$，两者正部和的差额至多为 $O(W\sum_{Y\le n<Y^{3/2}}1/n)$，从而 $\sum_n k_n[D_n]_+\ll W\log Y$。此前归入式 (10a) 的低频范数及带符号余因子正部，其已证精确幂指数 $\frac32(\beta_{229}-1/2)$ 也同时等于零。[格映射常数的证书](cm229-critical-logarithm.md) · [平方根以上的带符号进位和](cm229-optimal-splitting-map.md) · [低频范数与整窗指数的等式](cm229-logarithmic-band.md)

## 每一种幂自由指数

取 $k_{229}=\mathbb Q(\sqrt{229},i)$、$k_{7168}=\mathbb Q(\sqrt{14})$，令 $\xi_j$ 为循环扩张 $M_j/k_j$ 的忠实特征，阶数分别为三和四。$U_{m,j}(X)$ 在 $k_j$ 的 $m$ 次幂自由非零整理想上求和，删除与 $2,7,229$ 上方素理想不互素的项，权为 $\xi_j(\mathfrak a)e^{-N\mathfrak a/X}$。对每个固定整数 $m\ge2$ 都有

$$
 a_{m,j}=\inf\{a:U_{m,j}(X)=O_{m,j,\epsilon}(X^{a+\epsilon})
                  \text{ 对每个 }\epsilon>0\}=\frac{1}{2m}.
$$

特别地，七次幂自由和的最优指数恰为 $1/14$。其证明可以同时处理全部 $m$。Mellin 变换为 $\Gamma(s)H_j^S(s)/L_{k_j}^S(ms,\xi_j^m)$。三阶例的分母在参数 $ms$ 取 $H_{229}$ 或 $\zeta_{k_{229}}$。四阶例取 $H_{7168}$、$\zeta_{\mathbb Q(\sqrt{14})}$ 或 $L_8L_{28}$，最后一种对应 $m\equiv2\bmod4$。每支分母的非平凡零点均在临界线上，带余量移线给上界。取分母任一正高度零点 $\rho$，分子在 $s=\rho/m$ 非零，因为 $0<\Re(\rho/m)<1/2$ 且 $H_j$ 满足 ERH。有限删除因子在此可逆，$\Gamma$ 无零，故这个极点阻止任一更小指数。[特征、Mellin 变换、移线细节及数表](cm-powerfree-boundary.md)

## 平均高度误差的最佳常数

任取 CM 域 $L$，实子域为 $F$，$d=[F:\mathbb Q]$。写 $\gamma_F$ 为 Euler–Kronecker 常数，$\bar h_L$ 为此前正规化下的平均稳定 Faltings 高度。令 $\mathcal Z_L(X)=\sum_\rho X^{\rho-1}/(\rho(\rho-1))$，其中零点按重数计。对任意 $X_0\ge2$，

$$
 \begin{aligned}
 \sup_{X\ge X_0}\sqrt X\,|\mathcal Z_L(X)|
 &=\limsup_{X\to\infty}\sqrt X\,|\mathcal Z_L(X)|\\
 &=2+2\gamma_F+\log D_F+4\bar h_L+2d\log(2\pi)=:C_L .
 \end{aligned} \tag{3}
$$

确实，$\sqrt X\,\mathcal Z_L(X)=-\sum_{\gamma}e^{i\gamma\log X}/(1/4+\gamma^2)$ 绝对一致收敛。总权是绝对值上界。任意有限组相位可以在任意大的 $\log X$ 同时任意接近 $1$，这由有限维环面上的同时逼近得到。再令遗漏权趋于零即得最优性。

写 $\Xi_L(s)=s(s-1)D_L^{s/2}\Gamma_{\mathbb C}(s)^d\zeta_L(s)$。由函数方程和 Hadamard 乘积，总权等于 $2\Xi'_L(1)/\Xi_L(1)=2+2\gamma_L+\log D_L-2d(\gamma+\log(2\pi))$，其中 $\gamma$ 是欧拉常数。平均 Colmez 公式在 $s=1$ 处给 $4\bar h_L=\log(D_L/D_F)-2d\gamma-4d\log(2\pi)+2(\gamma_L-\gamma_F)$，消去 $\gamma_L$ 得 (3)。因 $\mathcal Z_L(X)=2(1+X^{-1})(\widehat h_{\rm all}(X)-\bar h_L)$，全域高度误差满足 $|\widehat h_{\rm all}(X)-\bar h_L|\le(C_L/2)\,X^{-1/2}/(1+X^{-1})$，其中 $C_L/2$ 在任意远尺度上均为最佳常数。[高度正规化与精确显式公式](cm-qrh-height-formula.md) · [平均 Colmez 定理](https://doi.org/10.4007/annals.2018.187.2.4)

| CM 域 | 最佳常数 $C_L$ 的严格区间 |
| --- | --- |
| $F_3(i)$ | $(4.748985906969,\ 4.748985906970)$ |
| $K$ | $(2.512905170433,\ 2.512905170434)$ |
| $K^r$ | $(2.850219028862,\ 2.850219028863)$ |

区间由相同的导子、在 $1$ 处的 $L$ 值与对数导数计算。对四次域及反射域还独立比较了从各因子的谱质量求和与从平均高度求值的两种区间。[六次域的 Arb 核验](verify_cm_qrh_heights.py) · [四次域与反射域的 Arb 核验](verify_cm7168.py)

最后，判别式 $-23$ 的三次域 $t^3-t-1=0$ 有一个实嵌入和一对复嵌入。一个实嵌入已迫使上游“对一切嵌入统一实现复共轭”的域自同构为恒等，而另两个嵌入的像含非实数。其剩余因子是 $\mathbb Q(\sqrt{-23})$ 上的三阶类特征 $L$ 函数，复共轭将这个特征送到其逆。有理范数拉回则对共轭不变。这个例子给出继续研究一般数域时一个具体的、超出本次定理直接覆盖范围的对象。[上游的精确共轭条件](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/main.lean#L66-L81) · [判别式 −23 的类特征与既有证书](cubic23-class-character-mean-square.md)
