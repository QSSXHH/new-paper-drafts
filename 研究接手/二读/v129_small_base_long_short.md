# v129 小底长短因子折频

2026-12-04 UTC。**固定底低位任意权的无条件素数估计可达 \(D=q^h\le X^\theta\)，任一固定 \(\theta<2/3\)。** 数字相位可取二进 Thue–Morse、三进数字和模 3 的非平凡谐波，或者一般固定非退化数字和谐波。关键有两步。长短双线性盒固定短因子后，长腿的低位自动产生一个上位相对平移。对该平移作 \(U^2\) 平均只需上块的周期 \(U^3\)。Type I 可以略越过平方根，因此 Heath–Brown 的剩余箱里至少有三个非微小因子，可挑一个作短腿，另组长腿至少为 \(Z^{2/3-o(1)}\)。 [v128 独立二读](./v128_paired_digit_prime_fold.md)

## 1. 定理和精确量词

设 \(q,k\ge2\) 固定、\((k,q-1)=1\)、\(j\not\equiv0\pmod k\)，\(f(n)=e(j s_q(n)/k)\)。记 \(\Lambda'(p)=\log p\)，在非素数处为 0。对固定 \(0\le\theta<2/3\)，存在 \(\epsilon>0\)，对 \(D=q^h\le X^\theta\)、所有 \(|w|\le1\) 的复低位权、所有实 \(\alpha\) 一致地有
\[
 \left|\sum_{n\le 2X}\Lambda'(n) f(n)w(n\bmod D)e(n\alpha)\right|
 \ll X^{1-\epsilon}.
 \tag{1}
\]
上界也可对前缀上端不超过 \(2X\) 一致，并据此得到区间版本。可将固定底 \(q\) 的素因子先排除，因为它们只给 \(O_q(\log X)\) 预算。大尺度用 \(\Lambda\) 代替 \(\Lambda'\) 时，可最后去掉高次素数幂，损失 \(O(X^{1/2+o(1)})\)。

令 \(F(\alpha)=\sum_{n\le2X}\Lambda'(n)f(n)e(\alpha n)\)。若 \(c_r(\alpha)\) 为按 \(n\bmod D=r\) 的行和，则 \({\cal A}_D F(\alpha)^2=\sum_r|c_r(\alpha)|^2\)。(1) 允许按各行相位选 \(w\)，所以 \(\sum |c_r|\ll X^{1-\epsilon}\)。每行还平凡地 \(\ll (X/D+1)\log X\)。于是
\[
 \|{\cal A}_D F\|_\infty
 \ll (X/\sqrt D)\,X^{-\epsilon/2}\sqrt{\log X}.
 \tag{2}
\]
这是全物理行的总一范或折后二范。它还蕴含除了至多 \(O(D X^{-\epsilon/2})\) 个物理行之外，每行绝对和 \(\ll(X/D)X^{-\epsilon/2}\)，对每个给定频率成立。逐个任意物理素数行的相对点态幂节省需要额外输入。

给定一个任意预指定的**目标**余类、目标尺度 \(Y=X/D\)，偶概率测度 \(\nu\) 支撑于 \([X,2X]\) 该类，且偶矩 \(\|\widehat\nu\|_t^t\ll Y^{-1+\xi}\)。将 (2) 作一条数字误差腿的折范，另一条完整数字误差腿用 \(L^2\ll \sqrt X\log X\)，v127 的混合估计给交叉误差
\[
 O\!\left(X\,Y^{\xi/t}X^{-\epsilon/t}(\log X)^C\right).
\]
其余项仍用 v127 普通素数商模型和 MMR 的全局数字 Fourier。因此在 Dirichlet GRH 输入下，双小底单类（也可同底双 Thue–Morse）在任一该目标类内，\(\theta<2/3\)、小固定 \(\xi\) 时得到两真素数表示，坏质量为相对幂小。使用 v127 的 \(B=7/8\) 普通主项版本目前只给 \(\theta<1/4\) 的二真素数应用。(1)–(2) 的 \(2/3\) 与零点假设无关。这里没有逐偶无例外断言。 [v127 任意模折频及其 GRH 主项](./v127_prime_fold_input.md)

## 2. 长腿差分与短腿的真实占用

记 \(H_0(n)=f(n)w(n\bmod D)\)。在局部尺度 \(Z\)，令长、短变量长度分别为 \(M,N_1\)，\(MN_1\asymp Z\)，两个权有界，短腿在与 \(q\) 不互素处为零。允许有限的 product 区间截断。设
\[
 M\ge D Z^{\delta_0},\qquad M/N_1\ge Z^{\delta_0},\qquad
 N_1\ge Z^{\delta_0}
 \tag{3}
\]
并保固定余量。对长腿 \(m\asymp M\) 作 Cauchy，短腿 \(n\asymp N_1\) 作 van der Corput。令 \(R=\lfloor Z^\beta\rfloor\) 为足够小的固定幂，\(L=q^\lambda\asymp MR^2\)。相关涉及 \(n,n+r\)，\(0<r\le R\)。两者都与 \(q\) 互素才能留下非零系数。二进情形即两者都是奇数，奇 \(r\) 无贡献。长腿指标的互素限制可在 Cauchy 之后对非负平方扩全。

若 \([mn,m(n+r)]\) 跨 \(L\) 的倍数，则对每个 \(m\) 有 \(O(R(MN_1/L+1))\) 个坏 \(n\)：候选倍数为 \(O(MN_1/L+1)\)，每个至多对应 \(O(R)\) 个 \(n\)。归一后 \(O(R^{-1}+R/N_1)\)。其余处两高尾相消，且 \(D\mid L\)，所以可用 \(L\)-周期 \(H_\lambda(x)=f(x\bmod L)w(x\bmod D)\)。加性扭曲成为 \(e(\alpha r m)\)。补全 \(m\) 的截断区间和这个线性相位，正规 Fourier 一范 \(O(\log L)\)，归一因子 \(L/M=O(R^2)\)。补全后用 \(U^2(\mathbb Z/L)\) 控每个线性系数。这里保留 \(n\) 在实际短区间，省去原本的 \(1+L/N_1\)。

选择 \(B_1=q^b\asymp Z^\gamma\) 为小固定幂，\(\gamma<\delta_0/4\)，令 \(A_0=L/B_1=q^a\)。有 \(A_0\ge D\)、\(A_0\ge 2N_1+R\)、\(B_1\le N_1\)。写 \(m=m_0+A_0u\)，固定 \(m_0\in[0,A_0)\)。由 v128 的低位分层 Cauchy–Schwarz，\(U^2(\mathbb Z/L)^4\) 至多各个 \(m_0\) 行的 \(U^2(\mathbb Z/B_1)^4\) 的平均。固定 \(m_0\) 后，低位因子均为绝对值至多 1 的常数。高位相位在 \(u\in\mathbb Z/B_1\) 是
\[
 f_b((n+r)u+v')\,\overline{f_b(nu+v)},\qquad
 v=\lfloor n m_0/A_0\rfloor,\quad v'=\lfloor(n+r)m_0/A_0\rfloor.
\]
这里只把 \(m\) 拆成两块，短因子 \(n\) 始终未拆未补全。令
\(s=(n+r)n^{-1}\bmod B_1\in(\mathbb Z/B_1)^\times\)。用 \(u\mapsto nu+v\) 的仿射不变性，行范化为
\[
   \|u\mapsto f_b(su+c)\overline{f_b(u)}\|_{U^2},
      \qquad c=v'-sv \bmod B_1 .
\]

### 占用界

\(0\le v<n\)，每个 \(v\) 至多对应 \(A_0/n+1\le2A_0/n\) 个 \(m_0\)。写 \(j'=v'-v\)，则 \(0\le j'\le r\)，\(c=(1-s)v+j'\)。令 \(g=(1-s,B_1)=(r,B_1)\)。给定 \(c,j'\)，模 \(B_1\) 的方程至多为一个模 \(B_1/g\) 的类。在 \(v\in[0,n)\) 至多 \(ng/B_1+1\le2ng/B_1\) 个可能值。因此每个 \(c\) 的质量至多
\[
   4(r+1)g/B_1\ \ll R^2/B_1 .
 \tag{4}
\]
证明对每个实际短 \(n\) 单独成立，并没有要求该短区间覆盖模 \(L\) 或模 \(B_1\) 的整族 \(n\)。

### 对平移作 \(U^2\) 四次方平均

设 \(P(h_1,h_2)=\mathbb E_u f_b(u)\overline{f_b(u+h_1)f_b(u+h_2)} f_b(u+h_1+h_2)\)。直接展开四次矩，独立的全 \(c\) 平均给
\[
 \mathbb E_c\|f_b(s\,\cdot+c)\overline{f_b}\|_{U^2}^4
 =\mathbb E_{h_1,h_2}P(sh_1,sh_2)\overline{P(h_1,h_2)}
 \le \mathbb E_{h_1,h_2}|P(h_1,h_2)|^2
 =\|f_b\|_{U^3}^8.
 \tag{5}
\]
Cauchy–Schwarz 利用了 \(s\) 是单位。合上 (4)，每个短 \(n\) 所需的 \(U^2\) 至多 \(\ll R^{1/2}\|f_b\|_{U^3}^2\)。周期 \(U^3\ll B_1^{-c}\) 由 Toumi Theorem 1.7 第二式给出，二进 Thue–Morse 也可直接引用 Spiegelhofer Proposition 3.3。长腿完成后整个归一双线性和的平方 \(\ll R^{-1}+R/N_1+R^{5/2}\log Z\cdot B_1^{-2c}\)。先定 \(\gamma\)，再取 \(\beta<\min(\delta_0/4,c\gamma/4)\)，得到固定幂。该证明给 (3) 的长短箱。 [Toumi 周期 Theorem 1.7](https://arxiv.org/pdf/2504.02784#page=8) [Spiegelhofer Proposition 3.3](https://arxiv.org/pdf/1803.01689#page=8) [Menon 原 Type II 局部平均](https://arxiv.org/pdf/2611.37382#page=13)

## 3. Type I 略越过平方根

先给用到的连续 Fourier 一范。记 \(P_B^f(\alpha)=\sum_{n<B} f(n)e(n\alpha)\)，\(B\) 为 \(q\) 幂。非退化相位有 \(\|P_B^f\|_\infty\ll B^{1-\gamma_0}\)，可由两个连续数字因子的绝对值积严格小于 \(q^2\) 得出。还存在 \(\kappa>0\) 使
\[
 \|P_B^f\|_1\ll B^{1/2-\kappa}.
 \tag{6}
\]
令 \(P_q(t)=\sum_{d<q}e(d(j/k+t))\)，定义正转移算子 \(\mathcal Lg(u)=q^{-1}\sum_{q x=u\bmod1}|P_q(x)|g(x)\)。长度 \(q^\ell\) 的一范为 \(\int \mathcal L^\ell 1\)，可用 \(\|\mathcal L^r1\|_\infty^{1/r}\) 给任意 \(r\) 步的指数。

- \(q=2\) 的 Thue–Morse，\(P_2(x)=1-e(x)\)。取 \(t=\pi u/4\in[0,\pi/4]\)，
\[
 \mathcal L^2 1(u)=\sqrt2\bigl(\sin(2t)\cos(\pi/4-t)+\cos(2t)\cos t\bigr)
 \le \sqrt{2+\sqrt2}<2.
\]
Cauchy–Schwarz 后用 \(\cos^2(\pi/4-t)+\cos^2t\le1+1/\sqrt2\)，在 \(t=\pi/8\) 等号。故可取 \(\kappa=\frac12-\frac14\log_2(2+\sqrt2)\approx0.0571117\)。
- \(q=3\)，因 \(P_3(x)=e(j/k+x)(1+2\cos(2\pi(j/k+x)))\)，三个间隔 \(2\pi/3\) 的抽样余弦至多一个使括号为负，且该值至少 \(-1\)，三个括号的和为 3。故 \(\|\mathcal L1\|_\infty=5/3<\sqrt3\)，可取 \(\kappa=\frac12-\log_3(5/3)\approx0.0350265\)。
- 对固定 \(q\ge3\)，每个抽样谱的 \(L^2\) 正规化等于 \(q\)，故一范至多 \(\sqrt q\)。等号须每个抽样的等比和同模。远离极点时这些模正比于 \(|\sin(\pi(x+j/k))|^{-1}\)，同一个绝对正弦值在一个周期最多两个点。极点处一个样本模为 \(q\)，其他为零。由连续性及紧性，最大值严格下降。二进一般非平凡相位也有两步严格下降：一范最大值 \(\sqrt2\) 只能在特定一个模 1 余类的上游 \(u\)（解两个等比分支同模），当第一层两个分支均非零时它们不可能同时落在该点，若只有一个非零其一范已经严格小于 \(\sqrt2\)。

现在给带任意低权的分块估计。长度 \(B\ge D\) 的对齐块中 \(H_0\) 的指数和可精确写为低 \(D\) 位的多项式乘 \(P_{B/D}^f(D\alpha)\)，另有起点公共相位。对每个 \(u=D\alpha\bmod1\)，低多项式沿 \(D\) 个移位的平方均值 \(\le D\)。作一次 Cauchy–Schwarz 再积分，
\[
 \|P_B^{H_0}\|_1\ll \sqrt D\,(B/D)^{1/2-\kappa}
 =\sqrt B\,(B/D)^{-\kappa}.
 \tag{7}
\]

设 Type I 的分母变量 \(d\asymp M_0\le C_0 Z^{1/2+\delta}\)，低位模 \(D\le Z^{\theta_0}\)，并取
\(\delta<\kappa(1-\theta_0)\)。区间可以依赖 \(d\)。每个 product 区间拆成 \(q\)-对齐块，固定每长度至多 \(2(q-1)\) 块。长度 \(B\le Z^{1-\zeta}\) 的所有块由每 \(d\) 至多 \(B/d+1\) 给出固定节省，因 \(M_0\le Z^{1/2+\delta}\)。对更长块取 \(\zeta,\rho>0\) 使 \(\zeta+\rho<1-\theta_0\)、\(\rho/2<\kappa(1-\theta_0)\)。用 \(d^{-1}\sum_{k\bmod d}e(kn/d)\) 并按 \(g=(k,d)\) 分组。每组的既约点间距 \(\gg(g/M_0)^2\)，数量 \(\ll(M_0/g)^2\)。若 \(g>M_0 Z^{\rho/2}/\sqrt B\)，在该组取 \(q\)-幂 \(C_g\asymp_q\max(D,(2M_0/g)^2)\le C B Z^{-\rho}\)。分出 \(C_g\) 的低块并用 \(B/C_g\) 的数字 Fourier 上界。加性大筛平方估计配合 Cauchy 给该组 \(\ll g^{-1} C_g^{\gamma_0} B^{1-\gamma_0}\)，总 \(\ll B Z^{-c_0}\log Z\)。若小组界小于 1，则所有组都在此分支。

对 \(g\le M_0 Z^{\rho/2}/\sqrt B\) 用全块 \(L^1\) 采样。对 degree \(O(B)\) 多项式 \(P\) 与 \(\Delta\)-分离点，逐个划不重叠区间并积分得
\[
 \sum_j |P(\alpha_j)|\ll (\Delta^{-1}+B\log B)\|P\|_1.
\]
可用 \(P'=P*D_B'\) 和 \(\|D_B'\|_1\ll B\log B\) 来证第二项。对 \(g\) 求和并乘 \(1/M_0\) 后，由 (7) 得
\[
 \ll (M_0+\sqrt B Z^{\rho/2}\log Z)\sqrt B(B/D)^{-\kappa}
 \ll Z^{1+\delta-\kappa(1-\theta_0)}
      +Z^{1+\rho/2-\kappa(1-\theta_0)}\log Z.
\]
两个指数都低于 1。对所有块长度和小因子尺度求和，分部求和容许长腿的 \(\log(n/d)\) 权。Type I 的任意小因子权还可带固定阶除数函数，经 \(Z^\varepsilon\) 牺牲后仍留固定幂。块起点不同不会影响绝对样本值，原因是对齐到 \(B\) 且 \(D\mid B\)。 [MMR §6 原有的既约分母与 Sobolev–Gallagher 步骤](https://www.impan.pl/shop/publication/transaction/download/product/83070)

## 4. 三阶 Heath–Brown 的分组

设局部尺度 \(Z\ge X^{a_0}\)，取 \(3\theta/2<a_0<1\)，故 \(D\le Z^{\theta_0}\) 对 \(\theta_0=\theta/a_0<2/3\)。三阶 Heath–Brown 展开最多有六因子，每个受限 Möbius 因子 \(\le\lceil(2Z)^{1/3}\rceil\)，剩下自由因子的权为 1 或对数。限制在 product 区间 \([Z,2Z]\) 并作标准 dyadic 分箱。记各因子下端 \(M_i\)，总积 \(\asymp Z\)。

取
\[
 0<\delta<\min\{1/6,\kappa(1-\theta_0)\},
 \qquad 0<u<\delta/4 .
\]
若某自由因子 \(M_i\ge Z^{1/2-\delta}\)，其补集长 \(\ll Z^{1/2+\delta}\)，交 §3 Type I，变量的箱端点可依赖补积。否则每个因子 \(M_i\ll Z^{1/2-\delta}\)，Möbius 因子自动满足。若至多有两个 \(M_i\ge Z^u\)，总积 \(\ll Z^{1-2\delta+4u}=o(Z)\)，矛盾。故至少三个 \(M_i\ge Z^u\)。取其中最小因子作短腿，长至多 \(O(Z^{1/3})\)，下界 \(Z^u\)。其他积作长腿，长度 \(\gg Z^{2/3}\)。分组变量的固定倍数范围可再分箱，系数的固定阶除数函数权只付任意小 \(Z\) 幂。短长腿满足 (3)，完成组合。\(n<X^{a_0}\) 的低尺度平凡界吸收。此处 \(\delta<1/6\) 只用于 Möbius 截断规模，和 Type I 的约束兼容。 [Heath–Brown 原论文](https://doi.org/10.4153/CJM-1982-095-9)

## 5. 范围及前沿文献

Menon Lemma 3.3 按 \(M\le N\) 取 \(q^\lambda\asymp MR^2\)，随后把 \(n\) 的周期和完整扩张并平均两个斜率。v128 的任意低位权版继承了相应的短因子门槛。这里在不平衡箱把短 \(n\) 固定，借 \((4)\) 控制高块相对平移，并交给 \((5)\)；整个短变量不作任何扩张。Toumi 与 Spiegelhofer 提供纯周期数字一致性，所引两篇的主结果研究的是整数上的数字分布。MMR 的经典真素数指数和本身无任意大低位权，§6 确有相同的既约分母分组，新增输入是式 (7) 把**低位任意权**的一范减损限制为 Parseval 的 \(\sqrt D\)，从而能处理平方根上方的分母。Menon Theorem 1.7 允许预先指定一小比例分散数字，通过 Fourier 展开，陈述与这里整块任意低权及低位模指数有别。没有把本轮的文献检索当作一手发表优先权结论。 [MMR 原论文](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/en/publishing-house/journals-and-series/acta-arithmetica/all/165/1/83070/theoreme-des-nombres-premiers-pour-les-fonctions-digitales) [Menon Theorems 1.7–1.8](https://arxiv.org/abs/2611.37382) [Spiegelhofer 原论文](https://www.cambridge.org/core/journals/compositio-mathematica/article/level-of-distribution-of-the-thuemorse-sequence/5FE0720003A940425B84A7F91EAC3F2D)

当前 \(2/3\) 来自三因子等长箱 \((Z^{1/3},Z^{1/3},Z^{1/3})\) 的长因子上限。严格等端点时保不住固定比例的高位，但若对低位模略缩一个对数幂，长腿仍能保留下一节的对数级上块。覆盖高于 \(2/3\) 的固定幂需要提高这类盒的处理能力，或另外给它足够深的 Type I。

## 6. 模长 \(X^{2/3}/(\log X)^B\) 的冷核

对每个固定 \(A>0\)，存在 \(B=B(A,q,k)\) 使 (1) 的左侧在 \(D\le X^{2/3}/(\log X)^B\) 时至多 \(O_A(X(\log X)^{-A})\)。令 \(U=\log X\)。截掉 \(n<X/U^{A+3}\)，平凡损失已经 \(O(X/U^{A+2})\)。其余的局部刻度 \(Z\) 满足 \(D\ll Z^{2/3}/U^{B-2(A+3)/3}\)。Type I 仍用 \(\theta_0=2/3\) 的固定幂节省，和 \(\delta<1/6\) 同时兼容。Heath–Brown 的长短分组继续给 \(M\gg Z^{2/3}\)、\(Z^u\le N_1\ll Z^{1/3}\)。

分组的除数权先在 \(U^K\) 截断。若 \(j\) 为固定阶，\(\tau_j(t)^2\le \tau_{j^2}(t)\)（在素数幂上，每对行和列的弱分拆由一个非负整数矩阵实现）。故 \(\sum_{t\le P}\tau_j(t)^2\ll P(\log P)^{j^2-1}\)。除数型系数 \(a\) 的大值 \(\sum_{|a|>U^K}|a|\ll M U^{C-K}\)，乘另腿的总一范并调整 \(K\)，可被任意对数次幂吸收。对截断后把两腿各除以 \(U^K\) 以回到有界权。这样 carry 的 \(R^{-1}+R/N_1\) 预算直接适用。另可用按 product 计数的坏集：\(t=mn\) 只在 \(L\) 的倍数附近宽 \(O(MR)\) 的区间，整数总量 \(\ll (Z/L+1)MR\ll Z/R\)。以 \(\sum_{t\ll Z}\tau(t)^2\ll Z(\log Z)^3\) 的 Cauchy 给坏 pair 数 \(O(Z U^{3/2}/\sqrt R)\)，同样可被日志参数吸收。

置 \(R\asymp U^{r_0}\)，\(L=q^\lambda\asymp M R^2\)，高块 \(B_1=q^b\asymp U^{s_0}\)。先取 \(r_0\) 大到使 \(R^{-1}\) 压过权和分箱的总日志成本。随后取 \(2c s_0>\frac52 r_0+1\) 加上该日志成本及所需误差幂。最后 \(B>\frac23(A+3)+s_0+O(1)\) 保证 \(A_0=L/B_1\ge D\)。其余两个长度条件 \(A_0\ge 2N_1+R\) 与 \(B_1\le N_1\) 由固定幂的长短间距自动满足。于是 (4)–(5) 照用。

应用到双完整数字腿时，改要求目标相对矩为 \(\|\widehat\nu\|_t^t\ll Y^{-1}(\log X)^J\)，\(J\) 任意固定。行一范乘无穷范给 \(\|{\cal A}_D F\|_\infty\ll(X/\sqrt D)U^{-(A-1)/2}\)。交叉项相对预算 \(\ll U^{(J-A)/t+O(1)}\)。给定 \(J,t\) 与预定的对数节省，先选 \(A\) 再选 \(B\)。Dirichlet GRH 下的普通主项和非交叉项在目标模 \(X^{2/3}\) 的规模仍有固定幂余量。故得到每个指定目标类相对对数小的坏质量。均匀整类的目标测度满足 \(J=0\)。若目标矩只知 \(Y^{-1+\xi}\) 且 \(\xi>0\) 固定，则目前只能使用严格固定幂 \(\theta<2/3\) 的结论。若另指定物理模 \(m\mid D\)，可在对数端点同样给 \(m\) 某固定对数幂的范围，选择更多日志节省抵消 \(X/m\) 的主项缩放。

## 7. 任意固定强 \(q\) 乘法单位相的二读

取 \(g(0)=1\)、\(|g(d)|=1\)，令 \(f(n)=\prod_j g(d_j(n))\)。除 \(q-1\) 周期的线性相 \(f(n)=e(kn/(q-1))\) 外，(1)、(2) 和对数端点都适用。线性相可取 \(w=1\)、\(\alpha=-k/(q-1)\) 抵消，素数和本身是主量。需核的纯数字输入为 Gelfond 型 Fourier 上界、连续 Fourier 一范和周期 \(U^3\)。

**两步 supremum。** 令 \(F(z)=\sum_{d<q}g(d)z^d\)。若 \(|F(z)F(z^q)|=q^2\)，由于 \(g(0)=1\)，两个和都只可能是每项恰等于 1。比较 \(d=1\) 得 \(z^{q-1}=1\)，以及 \(g(d)=z^{-d}\)。于是 \(f(n)=e(kn/(q-1))\)。排除这一情形后紧致性给固定小于 \(q^2\) 的乘积 supremum，足以给 \(B^{1-\gamma_0}\)。

**两步 Fourier 一范。** 对每个 \(u\) 考察 \(z_j=e((u+j)/q^2)\)，\(0\le j<q^2\)。Parseval 表明 \(q^{-2}\sum_j |F(z_j)F(z_j^q)|^2=q^2\)，故其平均绝对值至多 \(q\)。若等号，所有绝对值都等于 \(q>0\)。按 \(j\bmod q\) 分组，每组高 \(F(z_j^q)\) 固定且非零。组内低因子必等模。因此对组的基点 \(z\)，向量 \((g(d)z^d)_{d<q}\) 的循环第一自相关为零：
\[
 z\sum_{0\le d<q-1}g(d+1)\overline{g(d)}+
 z^{1-q}g(0)\overline{g(q-1)}=0 .
\]
两边乘 \(z^{q-1}\)，组基点的 \(z^q\) 有 \(q\) 个不同值，迫零截距，而 \(|g(0)\overline{g(q-1)}|=1\)。矛盾。折点的一范因而一致严格小于 \(q\)。这一步连线性相也成立，无须排除。其转移迭代给 (6)。

**有限三阶相差与周期 \(U^3\)。** 假设所有 \(x=0,\dots,2q-3\) 的乘法三阶差 \(\Delta_1^3 f(x)\) 均为 1，则递推给 \(f(n)=A^n B^{n(n-1)/2}\) 于 \(0\le n\le2q\)。强乘法给 \(f(q)=A\)、\(f(q+1)/f(q)=A\) 和 \(f(2q)/f(q)^2=B\)。由后两式分别得 \(B^q=1\)、\(B^{q^2-1}=1\)，故 \(B=1\)，再由首式得 \(A^{q-1}=1\)。因此某个 \(x\) 必有非平凡三阶相差。

在 \(\mathbb Z/q^b\) 上展开周期立方体。每层输入有四个独立 \(q\) 进数字。八个顶点的进位分别 \(0\le c_\omega\le |\omega|\)，绝对值至多 3。两步全零输入把任意初进位送回全零。从此再走三层，选择两个固定输入路径。第一条全零。第二条取上述 \(x,h_1=h_2=h_3=1\) 的三位展开。顶点 \(\le2q<q^3\)，所以也终到全零。二者的相位比是该非平凡见证 \(W\)，且每条质量均为 \(q^{-20}\)。相加使五步转移矩阵的行一范至少减少 \(q^{-20}(2-|1+W|)>0\)。最后一个状态的权为 1，因为取模 \(q^b\) 忽略顶端进位。于是矩阵作用给周期 \(U^3(f_b)^8\ll q^{-c b}\)。这个论证不需要非退化相位为有理数。它给强乘法的 \(U^3\) 一个直接有限证明。Fan–Konieczny Theorem B 在 Gelfond 型乘法序列上给出更一般的区间高阶一致性。这里的周期范也可由该区间定理、相位的分块式 \(f(n\bmod q^b)=f(n)/f(\lfloor n/q^b\rfloor)\)，以及对参数盒的 Fourier 展开推出。 [Fan–Konieczny Theorem B](https://arxiv.org/abs/1806.04267) [Konieczny 的纯数字进位方法](https://www.numdam.org/articles/10.5802/aif.3285/)

## 8. 独立复算

    python -I -B -X utf8 研究接手/二读/v129_small_base_long_short.py

本次通过 11,119 个有限数字向量、40,608 条同步进位路径、1,117 个短腿占用配置、348 个精确平移立方体等式、14,254 个 Heath–Brown 分组。其中包含 13 个正好到两个上位因子总指数 \(2/3\) 的分组。二进两步与三进一步转移的 4,097 点数值复算分别达到 1.847759065023 与 1.666666666667，严格最大值由 §3 的解析式决定。 [复算源文件](./v129_small_base_long_short.py)

