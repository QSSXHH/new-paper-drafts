# v138 一次完成与单模短均方

2026-12-04 UTC。对第 04 篇近平衡三自由腿，先完成较短的左腿，再用较长左腿的光滑性取单模均方。全部真实右模数的 \(r\) 尾截断由 \(K^{13/50}\) 降到 \(K^{83/400}\)，相对节省 \(K^{-1/400}\)。覆盖 v137 只对两相异素数之积处理的范围，并保留固定商类、\(1_{p\mid\nu}-1/p\) 和物理位移相位。 [v133 物理接口](./v133_triple_physical.md) [v136 双完成](./v136_triple_dense_crt.md) [v137 四素因子](./v137_triple_four_primes.md)

## 1. 短区间的单模均方

设 \(q=q_{\rm sf}q_{\rm pow}\)，其中 \(q_{\rm sf}\) 只含恰一次整除 \(q\) 的素因子，\(q_{\rm pow}\) 含其余全部素幂。记 \(e_q(x)=e(x/q)\) 及
\[
 k_q(a)=q^{-1/2}S(1,a;q),\qquad
 H_q(w)=\sum_{(b,q)=1}\eta(b/V)k_q(Cw\bar b),\qquad (C,q)=1.
\]
这里 \(\eta\) 是固定尺度的紧支光滑函数，可以为复值。取固定非负偶光滑主要权 \(\Psi\)。对 \(W>0,V\ge1\)，有
\[
 \sum_{w\in\mathbb Z}\Psi(w/W)|H_q(w)|^2
 \ll_{\epsilon,\eta,\Psi}q^\epsilon
 \left[WV(1+V/q)+q^{3/2}q_{\rm pow}^{1/2}(1+V/q)^2\right]. \tag{1}
\]
常数只依赖固定个数的光滑半范数。对 \(q=1\) 约定 \(k_1=1\)，(1) 仍成立。

令
\[
 F_q(m)=1_{(m,q)=1}\sum_{(b,q)=1}\eta(b/V)e_q(C\overline{mb}),
 \qquad D_q(h)=\sum_{m\bmod q}F_q(m+h)\overline{F_q(m)}.
\]
在 \(S(1,Cw\bar b;q)\) 中代入 \(x=C/(bm)\)，得 \(H_q(w)=q^{-1/2}\sum_m F_q(m)e_q(mw)\)。因此
\[
 \sum_w\Psi(w/W)|H_q(w)|^2
     =\frac{W}{q}\sum_{h\in\mathbb Z}\widehat\Psi(hW/q)D_q(h). \tag{2}
\]
偶性处理 Poisson 符号。由 \(C\bar m\) 置换单位并将其扩大到全部余类，
\[
 D_q(0)\le q\sum_{c\bmod q}\left|\sum_{b\equiv c\ (q),(b,q)=1}\eta(b/V)\right|^2
                  \ll q V(1+V/q).
\]
这个公式适用于 \(V>q\) 的小剩余模。

对 \(h\ne0\)，在 \(D_q(h)\) 内同时对 \(b,b'\) 作 Poisson。两个 Fourier 振幅的一范乘积 \(\ll(1+V/q)^2\)。剩下的完整核为
\[
 \sum_{\substack{m\bmod q\\ (m(m+h),q)=1}}
 S(i,C\overline{m+h};q)\overline{S(j,C\bar m;q)}. \tag{3}
\]
CRT 的单位乘子改变局部的 \(C,i,j\)，保留单位和退化条件。对 \(\ell\Vert q\)、\(\ell\nmid h\) 且 \(i,j\) 皆为局部单位，除去两个 \(\sqrt\ell\)，(3) 的局部核由在 \(m=-h,0\) 分别全野的两个秩二 Kloosterman 层组成。每个有限野点只有一个因子带野惯性，而该因子无野惯性不变量。张量没有几何平凡商，导子绝对有界。迹公式及 Deligne 界给未归一完整和 \(O(\ell^{3/2})\)。若 \(i\) 或 \(j\) 在模 \(\ell\) 为零，其因子为 Ramanujan 值 \(-1\)，点态界即给同一预算。若 \(\ell\mid h\)，取 \(O(\ell^2)\)。对 \(\ell^e\Vert q,e\ge2\)，因第二参数为单位，两个经典 Weil 界各为 \(O(\tau(\ell^e)\ell^{e/2})\)，平凡估计 \(m\) 给 \(O(\tau(\ell^e)^2\ell^{2e})\)。所以 (3) 至多
\[
 q^{3/2+\epsilon}q_{\rm pow}^{1/2}\sqrt{(h,q_{\rm sf})}.
\]
这里的变量是同一模数下的 \(m,b,b'\)。 [Heinloth–Ngô–Yun §0.1，Deligne 的全野和纯性](https://www.math.uchicago.edu/~ngo/Kloosterman.pdf#page=2) [Pascadi Lemmas 3.2–3.3，Ramanujan 和任意模 Weil 界](https://link.springer.com/article/10.1007/s00039-026-00746-0#Sec8)

代入 (2)，用 \(\sum_{d\mid(h,q_{\rm sf})}\sqrt d\) 控制 \(\sqrt{(h,q_{\rm sf})}\)。对各 \(d\)，Schwartz 权在非零倍数的和 \(\ll q/(dW)\)，对 \(W>q\) 同样成立。非零频给 (1) 的第二项，\(h=0\) 给第一项。

## 2. 物理权与非零完成频率

沿用 v134–v137，\(M_i\asymp L^{1/3}\)、\(K=M_1M_2/g\)、\(g\ll K^{1/99}\)。固定 \(r=(|d\nu|,v')\)，置 \(q=v'/r\asymp X=K/r\)，\(n=d\nu/r\)，且 \(0<|d\nu|\le A\)。左两腿分摊 \(g\) 并展开 \(q\) 外单位条件后，取尺度 \(U,V\) 并交换标号使 \(U\le V\)。若上述 Möbius 因子积为 \(S\)，则 \(UV=K/S\)，故 \(U\le\sqrt K\) 且 \(V\ll\sqrt{Kg}\)。外部允许的 \(q\) 条件由原单位条件和这些有限拆分确定。

从 v133 物理核提出 \(M_3/K\)。余振幅在 \(a/U,b/V,d/H_g,\nu/T,q/X\) 上光滑，\(H_g=L/(gQ)\)、\(T=K/M_3\)。在 \(b/V\) 作紧支 Fourier 分离，写为 \(\sum_\xi \eta_\xi(b/V) A_\xi(a/U,d/H_g,\nu/T,q/X)\)。给 \(\eta_\xi\) 乘一个等于 \(1\) 于原盒的固定紧支函数。各 \(\eta_\xi\) 的固定导数范数多项式增长，而 \(A_\xi\) 连同对 \(a/U\) 的导数任意阶衰减，故 (1) 的半范数可以求和。\(d\) 的相位和 \(1_{p\mid\nu}-1/p\) 留在外部系数，\(r\mid d\nu\) 与 \((n,q)=1\) 原样保留。因为下面先逐 \(q\) 作 Cauchy–Schwarz，\(q/X\) 可继续留在 \(A_\xi\)。也可在 \(iU/X,d/H_g,\nu/T,q/X\) 作进一步四变量分离。v130 的窄平滑过渡只需另留任意小的固定幂。

把 \(a\) 按模 \(q\) 完成。局部核为 \(S(i,Cn\bar b;q)\)，乘 \(U/q\)。对 \(i=0\) 用 Ramanujan 值，逐 \(r\) 相对 \(L/g=M_3K\) 的代价 \(\ll_\epsilon Z^\epsilon A/(Kr)\)，总计 \(\ll_\epsilon Z^\epsilon A/K\)。对 \(i\ne0\) 可剪到 \(|i|\ll X/U\) 乘任意小的固定幂，Schwartz 尾任意幂小。单位 \(i\) 下归并 \(w=i n\)，核正是 \(H_q(w)\)，前因子为 \(M_3 U/(K\sqrt q)\)。时间长度和系数二范为
\[
 W_1=\frac{X A}{U r},\qquad \|\lambda_{q,\cdot}\|_2\ll_\epsilon Z^\epsilon\sqrt{W_1}. \tag{4}
\]
按整数 \(w\) 先枚举 \(i n=w\)，再枚举 \(d\nu=rn\)，各只付约数界。由此 (4) 保留真正的符号、商类相位和单位切口。应用 (1) 时可将正的二范扩大到整个光滑时间窗。硬盒或超过名义 \(W_1\) 的 Schwartz 截断，先在 \(W_1\) 上放任意小的固定幂余量。

## 3. 非单位频率与全部右模

若 \(\ell^e\Vert q\)、\(e\ge2\) 且 \(\ell\mid i\)，经典核由 \(a\mapsto a+\ell^{e-1}\) 的循环求和为零，因为 \(Cn\bar b\) 为单位。故 \(s=(i,q)\) 只取一次素因子的积。写 \(q=s q_0\)、\(i=s i_0\)。在 \(s\) 上经典核为 \(\mu(s)\)，在 \(q_0\) 上合并 CRT 单位乘子。前因子为 \(M_3 U/(K s\sqrt{q_0})\)。

将长腿额外的 \((b,s)=1\) 展成 \(t_1\mid s, b=t_1 b_0\) 上的 Möbius 和。新长腿尺度 \(V_0=V/t_1\)，新模尺度 \(X_0=X/s\)，新时间窗 \(W_0=W_1/s\)。\(i_0 n\) 的系数二范仍由约数界控制。若 \(V_0\) 太小以致整段无正整数，该分支为空。\(q_0\) 的平方满部分恰是原 \(q\) 的平方满部分。

右系数为实际 \(\gamma_{g r q}\) 的许可部分，逐 \(q\) 点态至多 \(Z^\epsilon\)，也容许限制任意真实右模子族。取 (1) 的平方根后，平方满权可求和，
\[
 \sum_{q_0\asymp X_0}(q_0)_{\rm pow}^{1/4}
   \ll X_0\sum_{b\ \mathrm{squarefull}}b^{-3/4}\ll X_0. \tag{5}
\]
理由是每个平方满整数写成 \(a^2 c^3\) 且 \(c\) 无平方因子，级数绝对收敛。这个推导保留实际右模的系数边界，容许大平方满部分。

乘回物理前因子并除以 \(M_3K\)，每个 \(s,t_1\) 的预算为
\[
 \frac{Z^\epsilon U}{sK^2}\sqrt{X_0W_0}
 \left[\sqrt{W_0V_0}\sqrt{1+V_0/X_0}
                +X_0^{3/4}(1+V_0/X_0)\right]. \tag{6}
\]
在 \(r\le K^{13/50}\) 时 \(V/X\ll1\)。相对 \(s=1\) 的基准，先不计 \(1+V_0/X_0\)，两项分别带 \(s^{-5/2}t_1^{-1/2}\) 和 \(s^{-11/4}\)。小 \(q_0\) 允许 \(V_0/X_0>1\)，对两项最多再分别乘 \(O(1+\sqrt s)\)、\(O(1+s)\)，仍可对 \(s,t_1\) 作绝对收敛求和。

## 4. 参数与上下游

用 \(W_1=XA/(Ur)\)、\(X=K/r\) 展开 (6)。逐 \(r\) 相对预算为
\[
 Z^\epsilon\left[\frac{A\sqrt V}{\sqrt K r^{5/2}}+
                  \frac{\sqrt A\sqrt U}{K^{1/4}r^{9/4}}\right]
 \ll Z^\epsilon\left[A K^{-1/4}g^{1/4}r^{-5/2}+\sqrt A\,r^{-9/4}\right]. \tag{7}
\]
对 \(R_0\le r\le K^{13/50}\) 求和得
\[
 Z^\epsilon\left[A K^{-1/4}g^{1/4}R_0^{-3/2}
                       +\sqrt A\,R_0^{-5/4}\right]. \tag{8}
\]
更大的全尾由 v136 式 (1) 控制。对 \(A\le K^{41/80}\)、\(R_0=K^{83/400}\) 与 \(g\ll K^{1/99}\)，(8) 第二项的指数为 \(-1/320\)，第一项更小。预留 Schwartz 截断的小幂后可报 \(O_\epsilon((L/g)Z^\epsilon K^{-1/400})\)，并直接扣去 v133 式 (6) 对每个 \(t,\alpha\) 的相应非零项。对 \(g\) 层再求和只多约数或对数。对平衡的自然长度 \(A\asymp H_0\sqrt K/g^{3/2}\)、\(H_0=L/Q\)，若 \(g\ge H_0^{2/3+\delta}\) 且 \(H_0\) 为固定幂，则 \(A\) 小于 \(\sqrt K\) 一个固定幂。在这些真实层可选 \(R_0<K^{1/5}\)。

在 \(g=r=1\) 的平衡主频，(7) 的结果仍不足。这里继续保留一次完成的跨模数选项。令 \(B_0\asymp\sqrt K\) 为长左腿尺度，\(W_1\asymp KH_0\)。若分离 \(q\) 依赖的时间权使 (4) 中的时间系数统一，所需 Gram 行和为 \(K^3/W_1\asymp K^2/H_0\)。单模对角为 \(O(W_1 B_0)\)，比允许量小 \(K^{1/2}/H_0^2\)。互素 \(q,q'\) 的精确非对角为
\[
 \frac{W_1}{\sqrt{q q'}}\sum_{m\in\mathbb Z}
        \widehat\Psi\!\left(\frac{mW_1}{q q'}\right)
        F_q(m\bar q')\,\overline{F_{q'}(-m\bar q)}. \tag{9}
\]
来自 \(kq'-\ell q=m\) 的两个 CRT 频率是 \(k=m\bar q'\pmod q\)、\(\ell=-m\bar q\pmod{q'}\)。实际 \(m\) 长度 \(K/H_0\)，超过每个平衡右素因子。\(F_q\) 可以使用逐模的 \(C_q\)。本轮完成了 (8)，(9) 的带符号跨模平均仍需新估计。现有共同大因子或双区间 Type II 结果对 (9) 的可变模、逆元和真实乘积权没有直接适用的量词。 [Pascadi Cor. 1.4](https://link.springer.com/article/10.1007/s00039-026-00746-0) [Blomer–Pascadi Thm. 1.1、5.5](https://arxiv.org/html/2607.24311v1#S5.Thmtheoremx5)

## 5. 全 v130 剩余盒与复算

正式研究稿为第 04 篇研究记录的四页 [TeX](../../新论文成稿/04_自动序列的Goldbach问题II：陈氏定理（大论文）/研究记录/非交换反射窗口/single_completion_three_factor_fold.tex) 和 [PDF](../../新论文成稿/04_自动序列的Goldbach问题II：陈氏定理（大论文）/研究记录/非交换反射窗口/single_completion_three_factor_fold.pdf)。它把 §4 的近平衡写法推广到全部 v130 剩余盒。取 \(M_1\le M_2\le M_3\)、\(M_i\ge Z^\lambda\)、\(\lambda>1/4\)，把 \(M_3\) 用于第三腿 Poisson，则 \(V\ll M_2\)，\(V/X\ll gr/M_1\ll1\)。以实际截断 \(A\ll Z^\delta K^2/Q\) 代入 (7) 的第一项，尾段得
\[
 Z^\delta K^{c}M_2^{1/2}/Q,\qquad
 c=\tfrac32(1-83/400)=951/800.
\]
若 \(M_2\le L^{1/3}\)，用 \(M_1M_2\le M_2^2\)。若 \(M_2>L^{1/3}\)，用 \(M_1M_2\le L/M_2\) 和 \(c>1/2\)。两种情形都给 \(K^c M_2^{1/2}\le L^{1151/1200}\)，从而有 \(Z^{-43/1200+\delta}\) 节省。(8) 第二项的 \(-1/320\) 仍成立。全体真实右模数的 \(r\ge K^{83/400}\) 尾段因而仍有 \(K^{-1/400}\) 余量。正式稿也用双腿完成点态估计复证 \(r\ge K^{13/50}\) 的衔接。

用实际长度 \(A\ll Z^\delta K^2/Q\) 进一步展开 (8) 第二项，若 \(B\asymp Z^\beta,R_0=K^\rho\)，它至多 \(Z^{(1+3\beta-5\rho)/6+\delta/2}\)。第一项至多 \(Z^{1/6+\beta-\rho+\delta}\)。在 \(\beta=1/200,\rho=411/2000\) 时，两项保留 \(-203/6000,-1/480\) 的 \(Z\) 指数，仍可报告 \(K^{-1/400}\)。这是同一估计按自然窗进行的指数优化，尚未令全族截断低于 \(1/5\)。

    python -E -s -B -X utf8 研究接手/二读/v138_triple_single_completion.py

脚本通过 198 个一腿 Fourier 项、198 个移位系数、40 个互素模相关的符号项、540 个三变量 CRT、190 个非单位分拆、42 个素数幂消失例和 1261 组三腿有理指数。另见 [真 \(r=1\) 碰撞障碍](./v138_triple_r1_obstruction.md)。