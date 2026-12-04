# v130 均衡三因子的低位任意权

2026-12-04 UTC。第 04 篇研究记录独立换席。沿用 v129 的定底 \(q\) 强乘法单位相 \(f\)，排除 \(q-1\) 周期的线性相。记 \(Z\asymp M_1M_2M_3u\)，物理低位模 \(D=q^h\)，指数 \(e(t)=e^{2\pi i t}\)。**四阶 Heath–Brown 展开把 \(2/3<\theta<3/4\) 内尚未覆盖的盒降为三条自由腿和一个小乘数 \(u\)**。对这些腿的普通加性有理主弧，分母一直做到 \((Z/D)^{1/2+\sigma}\) 仍有数位幂节省。扣除该模型后的折频能量是独立待证输入。本轮还证明了窄短腿窗的反例，以及逐行有界变差低位权的无条件真素数推论。 [v129 长短折频](./v129_small_base_long_short.md)

## 1. 结构缩减

固定 \(2/3<\theta<\theta_0<3/4\)，并取局部尺度 \(Z\ge X^{a_0}\)，\(\theta/a_0<\theta_0\)，剩余小尺度用平凡界。取
\[
 \lambda=1-\theta_0-2\gamma>1/4,\qquad
 0<\delta_I<\min(1/12,\kappa(1-\theta_0)),\qquad
 0<\eta<\min(\gamma,\delta_I)/10.
\]
这里 \(\kappa\) 是 v129 的数字 Fourier 一范缺口。采用四阶 Heath–Brown 恒等式，每个截断 Möbius 腿 \(\ll Z^{1/4}\)，每项最多八腿。仅保留与 \(q\) 互素的整数，原素数幂和损失 \(O_q(\log X)\)。

- 某自由腿 \(\ge Z^{1/2-\delta_I/2}\) 则其余合并为 \(\ll Z^{1/2+\delta_I/2}\) 的分母，应用 v129 第 3 节 Type I。
- 某腿落在 \([Z^\eta,Z^\lambda]\) 则用作短腿 \(N_1\)，其余组成 \(M\gg Z^{\theta_0+2\gamma}\)。因此 \(M\gg DZ^{2\gamma}\)、\(M/N_1\gg Z^{2\theta_0+4\gamma-1}\)，应用 v129 第 2 节。
- 剩下的每腿 \(<Z^\eta\) 或 \(>Z^\lambda\)。后者最多三条，且都是原恒等式里的自由腿。若至多两条，由第一项的补情形，总长度积至多 \(O(Z^{1-\delta_I+6\eta})=o(Z)\)。故恰三条，长度在 \([Z^\lambda,O(Z^{1-2\lambda})]\)，各有区间权，至多一条带对数。其余至多五因子合并成 \(u\ll Z^{5\eta}\)，逐 \(u\) 固定并用 \(\sum |A_u|/u\ll(\log Z)^C\)。可保留依 \(u\) 的真乘积截断。

所以需要的输入只对三条短区间自由腿。逐 \(u\) 的 \(O((Z/u)Z^{-\epsilon})\) 即闭合。用平滑区间替换硬截断时，可在各边界留相对 \(Z^{-b}\) 的过渡带，固定其他腿后数剩余腿，损失 \(O((Z/u)(Z^{-b}+\min_i M_i^{-1}))\)。对数用分部求和或除去公共的 \(\log Z\)。平滑导数 \(O_j(Z^{bj})\) 的成本可取 \(b\) 足够小吸收。三阶恒等式中三条宏观腿都可能是 Möbius 腿。第四阶截断正好避开这个缺口。 [Heath–Brown 原论文](https://doi.org/10.4153/CJM-1982-095-9) [Maynard §8 的另一种三自由腿分组](https://arxiv.org/pdf/2006.08250#page=21)

## 2. 窄窗内可精确同相

令 \(M\ge2\)，取两条全区间自由腿 \(a,b\in[M,(1+c)M]\)（固定 \(0<c<1/10\)），第三腿是 \([M,(1+c)M]\) 内任意 \(H\) 个与 \(q\) 互素的整数。也只取单位 \(a,b\)。若 \(D>C_cM^2\) 且
\[
 H\le D/M^{2+\varepsilon},
\]
则对任何预给的单位相 \(G(n)\)，存在一个共同低位权 \(w\bmod D\)，使相应三线性和的实部至少为三元组总数的 \(1-O_\varepsilon(M^{-\varepsilon/2})\) 倍。可令 \(G(n)=f(n)e(\alpha n)\)，三个腿权均为区间指示或第三腿集合的指示。

证明只需统计同余而对应不同整数的冲突。固定不同的第三腿 \(c_1,c_2\)，写其余乘积为 \(m,m'\in[M^2,(1+c)^2M^2]\)。冲突要求
\[
 c_1m-c_2m'=D l\ne0,\qquad |l|\ll M^3/D.
\]
令 \(g=(c_1,c_2)\)，有 \((g,D)=1\)，故 \(g\mid l\)。非零候选至多 \(O(M^3/(Dg))\)，不必加 1。对每个 \(l\)，\(m\) 是模 \(c_2/g\asymp M/g\) 的一类，至多 \(O(Mg)\) 个可能。因此每对第三腿至多 \(O(M^4/D)\) 个冲突乘积对。同一个第三腿内 \(m\mapsto c_i m\bmod D\) 单射。相同整数对应同一个 \(G(n)\)，可共享低位权。

给每个没有冲突的余类赋 \(w(r)=\overline{G(n)}\)，其余余类赋 0。标坏时每个乘积只需乘 \(\tau(m)\ll_\varepsilon M^{\varepsilon/2}\)，因为只计被标坏的三元组。总损失 \(O_\varepsilon(H^2 M^4 D^{-1}M^{\varepsilon/2})\)，总质量 \(\asymp_q H M^2\)。结论成立。它排除对宽度显著小于 \(D/M^2\) 的各窄窗先优化低权再要求相对消去的证明。本命题的反例质量随 \(H\) 缩放，全长 \(H\asymp M\) 的三线性估计仍待处理。

## 3. 精确商频率恒等式

取 \(P\) 为满足 \(16Z\le P<16qZ\) 的 \(q\) 幂，设 \(Y=P/D\)。令 \(b_n\) 是固定 \(u\) 的三腿受限计数或平滑版，支撑于 \([Z,2Z]\)。置
\[
 T_\alpha(k)=\sum_n b_ne((\alpha+k/P)n),\quad
 F_Y(j)=Y^{-1}\sum_{v<Y} f(v)e(-jv/Y),\quad W(r)=w(r)f(r).
\]
对 \(k=j+\ell Y\)，有
\[
 \sum_n b_n f(n)w(n\bmod D)e(\alpha n)
 =\sum_{j<Y}F_Y(j)\sum_{\ell<D}W_j(\ell)T_\alpha(j+\ell Y),\qquad
 W_j(\ell)=D^{-1}\sum_{r<D}W(r)e(-jr/P-\ell r/D).
 \tag{1}
\]
这是 \(n=r+Dv\) 的精确分解。对每个 \(j\)，\(\sum_\ell|W_j(\ell)|^2\le1\)。v129 的一步/两步抽样转移给 \(\sum_j|F_Y(j)|\ll Y^{1/2-\kappa}\)，Gelfond 型两步乘积给 \(\max_j |F_Y(j)|\ll Y^{-\gamma_f}\)，而 \(\sum_j|F_Y(j)|^2=1\)。

全频率折方满足
\[
 \frac1D\sum_{\ell<D}|T_\alpha(j+\ell Y)|^2
 = \sum_{r<D}\left|\sum_{n\equiv r(D)}b_ne((\alpha+j/P)n)\right|^2
 = \sum_t e((\alpha D+j/Y)t)\sum_n b_{n+Dt}\overline{b_n}.
 \tag{2}
\]
等式 (2) 使问题具体化为逐 \(j\) 的三因子平移相关。这里是物理乘积行，逐指定 Goldbach 目标类的进一步应用还要经过已有的数位折频转移。

## 4. 有理模型在平方根以上仍可扣除

取固定 \(0<\sigma<\kappa\) 和 \(R\le Y^{1/2+\sigma}\)。对每个既约 \(a/d\)（\(d\le R\)），允许一个频率模型 \(V_{a,d}(k)\)，满足
\[
 |V_{a,d}(k)|\le A_0 \,d^{-1} Z^{o(1)}
             (1+P\|\alpha+k/P-a/d\|)^{-A},\qquad A>1.
 \tag{3}
\]
式 (1) 用 \(T_\alpha^*(k)=\sum_{a,d}V_{a,d}(k)\) 替换后，结果为 \(O(A_0 Y^{-\epsilon})\)（\(Y\ge Z^{c_0}\)）。模型可有任意相位。证明全程只用 \(|W_j(\ell)|\le1\)。

固定一个整数网格偏移 \(t\)。对每个 \(a/d\) 取最接近 \(P(a/d-\alpha)\) 的整数，往后平移 \(t\)，再取模 \(Y\) 得 \(j\)。误差一律至多 \(1/(2Y)\)。若 \(s=(d,D)\)、\(v=d/s\)，则投影圆周中心的有理部分 \(Da/d\) 既约分母恰为 \(v\)，且每个既约 \(b/v\) 至多由 \(s\) 个 \(a/d\) 投来。权 \(1/d\) 故变作 \(\le1/v\)，各 \(s\mid D\) 只给固定底的对数次幂成本。偏移衰减在最后由 \(\sum_t(1+|t|)^{-A}\) 处理。

在 \(U\le v<2U\) 的分母箱，考虑从所有本原投影到 \(j/Y\) 的 \(\frac1U\sum |F_Y(j)|\)。

- \(U\le Y^{1/2-\kappa/2}\) 时，抽样点间隔 \(\gg U^{-2}\)。取 \(q\) 幂 \(C\asymp U^2\)，有 \(C\mid Y\)，并把数字多项式拆成 \(P_Y(x)=P_C(x)P_{Y/C}(Cx)\)。对 \(P_C\) 用加性大筛，得到 \(\sum |P_C(j/Y)|^2\ll C^2\)。抽样点有 \(O(U^2)\) 个，Cauchy–Schwarz 与上块的 Gelfond 界给 \(\frac1U\sum|F_Y(j)|\ll (Y/C)^{-\gamma_f}\ll Y^{-\kappa\gamma_f}\)。
- \(U>Y^{1/2-\kappa/2}\) 时，每个 \(j\) 至多对应 \(O(1+U^2/Y)\) 个本原投影。因此箱和 \(\ll (U^{-1}+U/Y)Y^{1/2-\kappa}\ll Y^{-\kappa/2}+Y^{\sigma-\kappa}\)。

故整个模型有幂节省。结果依赖折射后仍有间隔的既约分母，而不依赖模型由素数还是除数指数和产生。

### 三条自由腿确实给出该模型

以固定光滑区间权及平滑乘积切口说明。假设 \(R\le Z^{-\nu}\min_i M_i\) 且 \(R^2\le Z^{1-\nu}\)，其中 \(\nu>0\) 固定。在 \(|\beta|=\|\alpha+k/P-a/d\|\le Z^{\nu/4}/P\) 的不交弧上，按 \(\widetilde d=\operatorname{lcm}(d,\operatorname{rad}(q))\) 的三重单位残基类作 Poisson。零频是
\[
 V_{a,d}(k)=
 \widetilde d^{-3}\!
 \sum_{\substack{x_1,x_2,x_3\bmod\widetilde d\\(x_1x_2x_3,q)=1}}
 e(au x_1x_2x_3/d)\ I_{u}(\beta),
\]
其中 \(I_u(\beta)\) 为三个区间权和乘积切口在 \(e(\beta u x_1x_2x_3)\) 下的连续积分，\(\beta\) 取带符号差。非零 Poisson 频率以任意阶分部求积给 \(O_B(Z^{-B})\)，因为 \(\widetilde d(1+Z|\beta|)/\min M_i\ll_q Z^{-3\nu/4}\)。单位约束按 \(\operatorname{rad}(q)\) 容斥。无约束时先和第三腿，完全和只剩 \(d/(d,u)\mid x_1x_2\)，所以该归一系数绝对值 \(\ll_q\tau(d)^C(d,u)/d\)；单位容斥仅改变固定底常数。又在第三腿分部积分得 \(I_u(\beta)\ll_A(Z/u)(1+|\beta|Z)^{-A}\)。令 \(V_{a,d}\) 在上述真弧外为零。取 \(A_0=Z\) 即符合 (3)，小于 \(Z^{5\eta}\) 的 \(u\) 可吸收。若平滑过渡宽度是 \(Z^{-b}\)，失去的是衰减宽度 \(O(Z^b/P)\)，偏移求和多 \(Z^b\)；先固定 \(\nu,\sigma\)，再取足够小的 \(b,\eta\)。

## 5. 剩余输入与一个虚假捷径

设 \(T^{\rm rem}_\alpha=T_\alpha-T^*_\alpha\)，\(E_j=D^{-1}\sum_{\ell<D}|T^{\rm rem}_\alpha(j+\ell Y)|^2\)。下面这条可直接接回 §1，仍待证明：
\[
 \text{某固定 }p>1,\qquad
 \frac1Y\sum_{j<Y} E_j^p\ll_\varepsilon (Z/u)^p Z^\varepsilon
 \tag{4}
\]
在 §1 的三自由腿、\(u\ll Z^{5\eta}\)、任意实 \(\alpha\) 一致。只需 \(D\) 在 \(Z^{2/3}\) 附近一个固定幂带内，低于该带可直接用 v129。对 (1) 内和用 Cauchy–Schwarz，再对 \(j\) 用 \(2p/(2p-1)\) 与 \(2p\) 的 Hölder。把 \(F_Y\) 的一范与二范插值，得到
\[
 |S_{\rm rem}|\ll (Z/\sqrt u)\,Y^{-\kappa(1-1/p)} Z^\varepsilon .
\]
在小参数 \(\eta\) 足够小时，这给所需的相对 \(Z/u\) 幂节省。\(p=1\) 只有全 Fourier Parseval，量级 \(Z/\sqrt u\)。

**仅删除小分母 \(Q=Y^\tau\)、\(\tau<1/2\) 后，(4) 对每个固定 \(p>1\) 都失败。** 取 \(u=1,\alpha=0\) 和非负三条固定光滑权。对素数 \(d\in[2Q,4Q]\)、\(d\nmid q\)，每个本原 \(a/d\) 取最近点 \(k/P\)。中间分母的 Poisson 模型给 \(|T(k)|\gg Z/d\)，因为全模三重平均恰为 \(2/d-1/d^2\) 乘固定单位密度，积分在 \(|\beta|\le1/(2P)\) 保正量。各 \(k\) 不同，且避开 \(d_0\le Q\)、宽 \(Q/(d_0 P)\) 的弧。按 \(j\) 折后 \(E_j/Z\) 每项至少 \(cY/d^2\)，即使多个项投到同一 \(j\) 也只使 \(p\) 次和增加。用 \(\gg Q/\log Q\) 个素数分母，得到归一 \(p\) 次平均 \(\gg (Y/Q^2)^{p-1}/\log Q\)，为固定正幂。至少需扣掉这类普通峰，才可用这一矩接口。

## 6. 有界变差低权的直接真素数结论

另取 \(D_0=q^{h_0}\le X^{2/3-\delta}\)、\(D=D_0K\) 是任意 \(q\) 幂，\(D\le X^C\)。写 \(w(r+D_0v)=w_r(v)\)，若 \(|w_r|\le1\)，且每条 \(w_r\) 在循环 \(\mathbb Z/K\) 的总变差 \(\le V\)，则 v129 的真素数估计给
\[
 \sup_{\alpha,\,T\le2X}
 \left|\sum_{n\le T}\Lambda'(n)f(n)w(n\bmod D)e(\alpha n)\right|
 \ll X^{1-\epsilon}\bigl(1+V\log(2K)\bigr).
\]
因为上位 \(v\) 的 Fourier 系数对每条低行满足 \(|\widehat w_r(k)|\le V/(4\min(k,K-k))\)（\(k\ne0\)）。展开 \(e(kv/K)=e(kn/D)e(-kr/D)\)，每个新低权仍只依赖 \(r\bmod D_0\)。特别可让每条低行各自指定一个完全独立的上位循环区间，并同时对这些行的素数和取绝对值再求和，代价仅 \(O(\log(2K))\)。这个有条件复杂度的低位模可到 \(X\) 量级，(4) 对任意满低权的缺口依然存在。

## 7. 一手文献坐标

- Polymath8 §3 的三腿归并和 Maynard Proposition 5.4 的三光滑腿加一个小任意腿，是 §1 的直接比较对象。Maynard 计算的是平均 \(q r\) 模数上的未扭曲 AP 误差，Corollary 5.5 要求 \(Q^4R^3+Q^3R^4\ll X^2/\log^C X\)，也没有 (4) 的平移折频。 [Polymath8 原文](https://arxiv.org/pdf/1402.0811#page=14) [Maynard 原文](https://arxiv.org/pdf/2006.08250#page=10)
- Fouvry–Kowalski–Michel Theorem 1.1 对素数模的普通 \(d_3\) 指数是 \(1/2+1/46\)。Xi 对平方自由光滑模达 \(1/2+1/34\)。物理模 \(D=q^h\) 的重复素因子及待估的商频率族均超出这两个陈述。 [Fouvry–Kowalski–Michel 原文](https://arxiv.org/abs/1304.3199) [Xi 原文](https://doi.org/10.1112/S0025579318000220)
- arXiv:2601.12601 Thms. 1.1–1.2 针对固定素数模 \(q\)，对全剩余行平均给 \(d_3\) 到 \(X^{8/11}\)。其 additive 输入是 \(a/q\) 上的普通 \(d_3\) 主项和方差。Nguyen 的个体复合模方差对三阶情形在 \(X=D^c\)、\(2<c<3\)，本轮 \(c<3/2\) 及平移族均不在该定理。Khan 对高素数幂越 \(2/3\) 的定理处理 \(d_2\)、大奇素数及固定指数。 [素数模 \(8/11\) 原文](https://arxiv.org/html/2601.12601v1#S1.SS2) [Nguyen 原文](https://arxiv.org/abs/2205.02354v2) [Khan 原文](https://arxiv.org/abs/1510.03377)

## 8. 普通素数商模型冷核

这一项对应根席并行的无 GRH 证明。设 \(Y_X=X/D\)，\(\beta=D\alpha\) 在 \(q\le R=(\log X)^B\)、半宽 \(R/(qY_X)\) 的有理弧之外。局部 \(Z\ge X/(\log X)^C\)，记 \(R_Z=RZ/X\)。Type I 的分母 \(d\asymp L\le Z^{1/2+\delta}\) 是单位，\(g=(a,d)\)，令 \(K=L/g\)。对长度 \(B_0\ge D\) 的底幂对齐块有
\[
 \Phi_{B_0}(x)=\Phi_D(x)V_{B_0/D}(Dx),\qquad
 \|\Phi_{B_0}\|_1\ll\sqrt D\log Z,
\]
因为固定 \(Dx\bmod1\) 后，低块的平方平均 \(\le D\)。一组正规化是 \(1/(gK)\)。两套既约样点在 \(x=\alpha+a/d\) 及 \(Dx\) 中都间隔 \(\gg K^{-2}\)，后者用到 \(d\) 是单位。

1. \(K\ge\sqrt D Z^\epsilon\) 用全块一范采样，每组 \(\ll (K\sqrt D/g+B_0\sqrt D/(Kg))(\log Z)^C\)。总 \(\ll (L\sqrt D+Z^{-\epsilon}B_0)(\log Z)^C\)。
2. \(\sqrt{Z/D}\le K<\sqrt D Z^\epsilon\) 对低多项式和商几何和各作平方采样。两项 \((D+K^2)D\) 与 \((B_0/D+K^2)(B_0/D)\) 合后除 \(gK\)，每组 \(\ll Z^\epsilon\sqrt{D B_0}/g\)。如果中档为空，只用相应外档。
3. 小 \(K\) 在全部商分数中单独挑最近点，其余几何和总 \(\ll K^2\log Z\)。乘 \(D/(gK)\) 并和 \(g\)，总 \(\ll\sqrt{DZ}\log Z\)。当 \(K\le\sqrt{R_Z}\)，最近点的真分母 \(d'\asymp K\) 仍 \(\le R\)，距 \(\beta\) 至少 \(R_Z/(d'(Z/D))\)，每组 \(\ll Z/(gR_Z)\)。其余最近点每组 \(\ll Z/L\)，且只有 \(O(L/\sqrt{R_Z})\) 组。该部分总 \(\ll Z((\log Z)/R_Z+1/\sqrt{R_Z})\)。

对 \(B_0<D\) 用每个分母的平凡计数，再按底幂长度相加。这里必须先对除数型权作固定对数幂截断，其大值尾由除数二次矩吸收。仅用点态 \(Z^\epsilon\) 会吃掉最近点的对数节省。

Type II 将长腿写成 \(m=m_0+Dk\)，两短腿的差使低权固定于 \(m_0\) 上。各真正区间的几何和给 \(\min(1,((M/D)\|r\beta\|)^{-1})\)。全局选的 Dirichlet 分母 \(R<q\le Y_X/R\) 使 \(q/(Z/D)\le1/R_Z\)。按分母间隔计数得 \((q^{-1}+N_1^{-1}+D/M+q/(Z/D))\log Z\)。要让 \(D/M\) 降下去，须在严格 \(2/3\) 以下，或在 \(2/3\) 处留对数余量。

商主弧的升模 \(L'=Dq\)。单位上的字符正交和全加性 Parseval 给
\[
 \frac1D\sum_{j<D}|\mathrm{err}_j|^2
 \le\frac{L'}{D\varphi(L')}\sum_{\chi\bmod L'}|\mathrm{err}_\chi|^2 .
\]
此式保留所需的 \(1/\sqrt D\)。主字符的 Ramanujan 系数按升模后分数的真正既约分母计算。Gamma 明式公式取 \(T_0=R(\log X)^3\)，由 Stirling 衰减 \(e^{-c|\gamma|/(R+1)}\) 控高位零点。每个字符用 Cauchy–Schwarz 只付对数成本，留下 \(\sum_{\chi,\rho} X^{2\Re\rho}\)。\(\Re\rho<1/2\) 用总零数 \(O(L'T_0\log(L'T_0))\)。其余用固定模 Huxley–Jutila 指数 \(12/5+\varepsilon\)，因为 \((L'T_0)^{12/5+\varepsilon}\le X^{2-c}\) 即有余量。参考的无零区域要逐原始导体取用，\(\operatorname{rad}(L')\ll_q R\) 确保 Iwaniec 小根基的宽度。实原始导体 \(\ll\operatorname{rad}(L')\)，对潜在例外实零用 Siegel 的小指数；零靠原点时以函数方程反射同一无零区，再用 Gamma。非单位素数幂及诱导字符 Euler 因子是独立的对数成本。 [Jutila 原文](https://matwbn.icm.edu.pl/ksiazki/aa/aa32/aa3216.pdf) [Chang Thm. 10 与 Iwaniec 区域原式](https://arxiv.org/pdf/1201.0299#page=4) [固定模 \(12/5\) 的原始应用与公式 (10)](https://www.cs.tau.ac.il/~nogaa/PDFS/multip1.pdf#page=11)

有限复算从仓库根目录运行

    python -E -s -B -X utf8 研究接手/二读/v130_triple_replay.py

脚本检查结构分箱、窄窗碰撞和掩码、两种傅里叶归一、投影分母重数以及各行低位变差的展开。已运行通过。放大窗压力例 \(M=1024,D=2^{22},H=42\) 有 233 个不同整数的冲突乘积对，置零受冲突余类后仍有 \(73{,}767/74{,}088\) 个三元组精确同相。
