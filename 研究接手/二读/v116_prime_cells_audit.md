# 第 04 篇独立核算 · 两个真实区间内的同余双素数

2026-12-03 GMT · prime_cell_audit。以下是可供主稿逐项复核的无条件双窗口引理。最初要求只用固定模。商坐标计算和极大次弧估计也允许固定素支撑上的增长模。

## 结论

固定 \(C\ge 2\)、正整数 \(W\)。取充分小的固定 \(\rho>0\)，令 \(P=X^\rho\)。存在 \(\mathcal E_X\subset[1,2CX]\cap\mathbb Z\)，其大小为 \(O_{C,W,\rho}(XP^{-1/8})\)，使下列结论同时成立。

设 \(N\notin\mathcal E_X\) 为偶数，\(1\le Q\le P^{1/128}\)、\(\operatorname{rad}(Q)\mid W\)，两类 \(a_i\bmod Q\) 约化，且 \(N\equiv a_1+a_2\bmod Q\)。对任意区间 \(I_i\subset[1,CX]\)，若 \(L=|I_1\cap(N-I_2)|\ge XP^{-1/64}\)，则

\[
\sum_{\substack{p_1+p_2=N\\p_i\in I_i,\ p_i\equiv a_i\ (Q)}}\log p_1\log p_2
\gg \frac{Q}{\varphi(Q)^2}\,L\,P^{-1/64}.
\tag{1}
\]

常数可依赖 \(C,W,\rho\)。阈值 \(X_0\) 由 Siegel 的非有效常数决定。临界主项的 \(P^{-1/64}\) 也可换成 \(X^{-\epsilon}\) 对任一固定 \(\epsilon>0\)，阈值随 \(\epsilon\) 变化。证明给出更准确的 \(L\,\mathfrak S_{(Q)}(N)\mu\) 因子，\(\mu\) 在主弧部分定义。

1. 用正权缩到 \(I_1\cap(N-I_2)\) 的两侧匹配区间。删去任一腿小于 \(X^{1/2}\) 的部分，只损 \(O(X^{1/2})\) 长度。以下用 \(J_1,J_2=N-J_1\) 表示留下的窗口，长度 \(\ell=L+O(X^{1/2})\)。
2. 选择 \(\lambda_0(n)=\log p\) 在 \(n=p\) 为素数时成立，其他 \(n\) 取零。设 \(e(t)=\exp(2\pi it)\)、\(M=(N-a_1-a_2)/Q\)，并在商坐标写
   \[
   F_i(\theta)=\sum_{a_i+Qk\in J_i}\lambda_0(a_i+Qk)e(k\theta).
   \]
   取 \(1\le a_i\le Q\)。所需卷积是 \(\int_{\mathbb T}F_1F_2e(-M\theta)d\theta\)。
3. 主弧为 \(q\le P,\ (u,q)=1,\ |\theta-u/q|\le P/X\)。弧不交，因为 \(P^3/X=o(1)\)。所有同分母弧等宽，以便对 \(u\) 先作完整求和。总弧测度 \(O(P^3/X)\)。

## 1. 次弧同时控制所有窗口

对 \(\theta\) 在次弧及每个 \(h\bmod Q\)，对 \((\theta+h)/Q\) 作高度 \(\lceil 2QX/P\rceil\) 的 Dirichlet 逼近。若既约分母 \(q\le P\)，乘回 \(Q\) 后仍距某个分母 \(\le P\) 的分数不超过 \(P/X\)，与次弧矛盾。所以 \(P<q\ll QX/P\)。Vaughan 的素数指数和估计在 \(|\alpha-u/q|\le q^{-2}\) 下为

\[
\sum_{n\le Y}\Lambda(n)e(\alpha n)
\ll (Yq^{-1/2}+Y^{4/5}+Y^{1/2}q^{1/2})\log^4(2Y).
\]

用前缀差处理任意 \(Y\le CX\) 的区间，替换 \(\Lambda\) 为 \(\lambda_0\) 的误差是 \(O(X^{1/2}\log^2 X)\)。正交检测 \(n\equiv a_i\bmod Q\) 时在 \(h\bmod Q\) 上平均，得到每条腿、每个区间的次弧上界

\[
|F_{i,J}(\theta)|\ll A,\qquad A=XP^{-1/3}.
\tag{2}
\]

这是对窗口端点一致的点态估计。\((Q/P)^{1/2}\le P^{-127/256}\) 是上分母端的实际因子。

把每轴的商坐标补到长度 \(K\asymp_C X/Q\) 的二次幂整数区间。每个商窗口分解成 \(O(\log X)\) 个互不相交二进块。令

\[
B_{D,E}(M)=\int_{\mathfrak m}F_{1,D}(\theta)F_{2,E}(\theta)e(-M\theta)d\theta .
\]

窗口矩形由 \(O(\log^2 X)\) 个这样的块对组成。Cauchy 和 Bessel 给

\[
\sum_M\sup_{J_1,J_2}|B_{J_1,J_2}(M)|^2
\ll \log^2 X\int_{\mathfrak m}
\left(\sum_D|F_{1,D}|^2\right)\left(\sum_E|F_{2,E}|^2\right)d\theta.
\tag{3}
\]

尺度 \(j\) 有 \(2^j\) 块，块长 \(K2^{-j}\)。第一括号在该尺度上有上界 \(\ll\min(2^j A^2,K^2 2^{-j}\log^2 X)\)，对 \(j\) 按几何级数求和为 \(O(KA\log X)\)。第二括号积分到全圆，每个尺度上由 Parseval 得至多 \(O(K\log^2 X)\)，故总和 \(O(K\log^3 X)\)。代入 (3) 得 \(O(X^3P^{-1/3}\log^6 X)\)，已可用 \(K\le CX\) 的粗界。对固定同余对，去掉 \(O(XP^{-5/24}\log^6 X)\) 个目标后，所有窗口的次弧误差 \(\le XP^{-1/16}\)。有限素支撑的 \(Q\) 数量至多 \(O_W((\log X)^{\omega(W)})\)，所有类对的取并成本 \(\le P^{1/64+o(1)}\)。总例外仍为 \(O(XP^{-1/8})\)。

## 2. 特征展开与局部完成和

对本原 \(\chi\)（导子 \(r\mid Qq\)）用

\[
C_i(q,u;\chi)=\frac{\varphi(Q)}{\varphi(Qq)}
\sum_{\substack{x\bmod q\\(a_i+Qx,Qq)=1}}\overline\chi(a_i+Qx)e(ux/q).
\]

在 \(u/q+\beta\) 写 \(F_i\) 为

\[
\frac1{\varphi(Q)}\sum_{r\mid Qq}\sum_{\chi\bmod r}^{*}
C_i(q,u;\chi) S_i(\chi,\beta)+O(q\log^2 X),\qquad
S_i(\chi,\beta)=\sum_{n\in J_i}\lambda_0(n)\chi(n)e(\beta(n-a_i)/Q).
\tag{4}
\]

理由是在 \(Qq\) 的单位群上展开类指示乘 additive phase。原和中未纳入单位群的素数为 \(p\mid Qq\)。诱导特征换成本原特征的误差同样只在这些素数上发生。每个条目的误差至多 \(O(\log^2 X)\)，且 \(\sum_\chi |C_i|/\varphi(Q)\le q\)。在主弧乘两腿并积分，(4) 所带来的总误差 \(O(P^4\log^3 X)\)。

固定 \(\chi_1,\chi_2\)，令 \(r_i\) 为导子，并设

\[
A_q(\chi_1,\chi_2;N)=
\sum_{u\bmod q}^{*} C_1(q,u;\chi_1) C_2(q,u;\chi_2)e(-uM/q),
\]

若某个 \(r_i\nmid Qq\) 则 \(A_q=0\)。CRT 把 \(x,u\) 和最后相位同时拆分。设 \(\nu=v_p(Q), k=v_p(q), b_i=v_p(r_i)\)。\(p\) 的系数在 \(p^k\) 由 \(\varphi(p^\nu)/\varphi(p^{\nu+k})\) 归一。单位筛在 \(\nu>0\) 时恒为一，在 \(\nu=0<k\) 时仅除去 \(a_i+Qx\equiv0\bmod p\)。

- \(p\mid Q\)。若 \(k=0\)，需要 \(b_i\le\nu\)，局部值为 \(\overline\chi_{1,p}(a_1)\overline\chi_{2,p}(a_2)\)。若 \(k>0\)，非零时须 \(k=b_1-\nu=b_2-\nu>0\)。其中小于 \(k\) 的 excess 只产生 \(x\bmod p^{k-1}\) 的函数，原始 \(u\) 频率的求和为零。在 \(b_i=\nu+k\) 时，\(\chi_{i,p}\) 对约化模 \(p^{b_i-1}\) 的单位核非平凡。沿 \(x+p^{k-1}j\) 求和可见非单位 \(u\) 频率全零。故原始频率的双和可完成到全频，得
  \[
  p^{-k}\sum_{x\bmod p^k}
  \overline\chi_{1,p}(a_1+Qx)\overline\chi_{2,p}(a_2+Q(M-x)).
  \tag{5}
  \]
  此因子的绝对值 \(\le1\)。
- \(p\nmid Q\) 且某 \(b_i>0\)。只有 \(k=\max(b_1,b_2)>0\) 可能。若 \(k>1\)，任一腿的导子指数小于 \(k\) 时，该腿的原始频率为零。主特征的单位筛周期为 \(p\)，所以 \(k=1\) 时可保留一条主腿。对活跃特征，非单位 \(u\) 的傅里叶系数全零。\(k=1\) 时这利用非主特征的零均值，\(k>1\) 用 (5) 的同一原始性论证。因此在 \(p^k\) 的系数是 \(p^k/\varphi(p^k)^2\) 乘以 \(x\bmod p^k\) 的单位配对特征和。去掉特征，得到上界
  \[
  \mathfrak S_p(N)=\frac{p}{(p-1)^2}\,\#\{z\bmod p:z\ne0,\ N-z\ne0\}
  =1+\frac{c_p(N)}{(p-1)^2}.
  \tag{6}
  \]
- \(p\nmid Q\) 且两 \(b_i=0\)。\(k=0\) 取一，\(k=1\) 取 \(c_p(N)/(p-1)^2\)，\(k>1\) 取零。\(k=1\) 在两腿各删去 \(-a_iQ^{-1}\bmod p\)，最后 \(u\) 相位的 Ramanujan 和只依赖 \(N\bmod p\)。

记 \(\mathfrak S_{(Q)}(N)=\prod_{p\nmid Q}\mathfrak S_p(N)\)。因 \(N\) 偶，\(\mathfrak S_{(Q)}(N)\gg1\)。主因子的绝对级数与 \(\mathfrak S_{(Q)}(N)\) 之比，只有 \(p\nmid NQ\) 处可能不同于一，此处的比是 \(1+O(p^{-2})\)。三项计算给统一系数界

\[
\sum_{q\ge1}|A_q(\chi_1,\chi_2;N)|\ll\mathfrak S_{(Q)}(N).
\tag{7}
\]

这一步不支付 \(r_i\) 或 \(Q\) 的幂次。主主项的全级数恰等于 \(\mathfrak S_{(Q)}(N)\)。可用 \(Q=2,\chi_1=\chi_2=\chi_4\) 核验 (5)。此时 \(k=1,a_i=1\)，\(\chi_4(1+2x)=(-1)^x\)，局部项为 \((-1)^M\)，主–异常交叉项的局部系数恒零。

## 3. Gallagher 真窗口的均方

取 \(R=P^2\)（整数截断无影响）和上限 \(N_0=\lceil CX\rceil+1\)。对充分大的 \(X\)，\(Qq\le R\)，且 \(R<N_0\)。令 \((\chi_e,\beta_e)\) 为 Gallagher 估计在导子上限 \(R\) 的可能异常对。取

\[
\mu=\min(1,(1-\beta_e)\log X)
\]

若无异常则取 \(\mu=1\)。在 (4) 中把

\[
T_{i,0}(\beta)=\sum_{n\in J_i}e(\beta(n-a_i)/Q),\qquad
T_{i,e}(\beta)=\sum_{n\in J_i}n^{\beta_e-1}e(\beta(n-a_i)/Q)
\]

分别作为主特征的主项与异常特征主项的负值。记 \(U_{i,\chi}(\beta)\) 为这样扣除后的余项。对 \(\eta=\beta/Q\) 取 \(H=QX/(2P)\) 并用 sinc 的 Parseval 界，得

\[
\|U_{i,\chi}\|_2\ll
\frac{\sqrt Q}{H}\left(\int_{\mathbb R}
\left|\sum_{n\in(t,t+H]\cap J_i}b_\chi(n)\right|^2dt\right)^{1/2},
\tag{8}
\]

其中 \(\|\cdot\|_2\) 取在 \(|\beta|\le P/X\)，\(b_\chi=\lambda_0\chi-\mathbf1_{\chi=1}+\mathbf1_{\chi=\chi_e}n^{\beta_e-1}\)。交集是长度不超过 \(H+O(1)\) 的一个区间。\(H\gg N_0/R\)，而 \(t\) 的支撑长为 \(\ell+H=O(\ell)\)。Grimmelt–Teräväinen 引理 10.7 的分母是短和长度加 \(N_0/R\)，异常时总误差再乘 \((1-\beta_e)\log R\le\mu\)（若 \(\mu=1\)，用其定义 3.2）。于是

\[
\sum_{r\le R}\sum_{\chi\bmod r}^{*}\|U_{i,\chi}\|_2
\ll \sqrt{Q\ell}\,\mu\exp(-c/\rho).
\tag{9}
\]

这里先对每个特征取各个交窗的最大短和，再相加，正对应引理 10.7 的顺序。离散窗端点取成同一整数集的开闭端点即可。对 \(T_{i,0},T_{i,e}\)，全圈 Parseval 给 \(\|\cdot\|_2\ll\sqrt{Q\ell}\)。在同分母弧上先按 \(u\) 完成 \(A_q\)，用 (7)、(9) 和 Cauchy，所有至少有一条 \(U\) 腿的主弧项为

\[
O\!\left(\frac{Q\ell}{\varphi(Q)^2}\mathfrak S_{(Q)}(N)\mu e^{-c/\rho}\right).
\tag{10}
\]

印本 Montgomery–Vaughan 用的是含 \(q\) 的弧宽。这里使用同宽可以直接对同一 \(q\) 的 \(u\) 完成，再以 \(R=P^2\) 一次覆盖全部可见特征。短窗长度决定 (9) 的 \(\sqrt{\ell}\)，故 (10) 按实际窗口质量归一。

## 4. 异常导子在截断内与截断外

若有异常，设 \(r=r_e\)、\(s=r/(r,Q)\)，并取 \(r^*=\prod_{p\mid r,\ p\nmid 2Q}p\)。本原实导子在奇素数处平方自由，二进指数 \(\le3\)，所以 \(r^*\le s\le8r^*\)。

**无异常或 \(s\le P^{1/2}\)。** 在主主、主异常、异常主、异常异常四种组合中，若级数非零，其支撑为 \(q=q_0 d\)，其中 \(q_0=1\) 或 \(s\)，余因子 \(d\) 平方自由且与 \(Q r_i\) 互素。\(d\) 的局部非零因子为 \(c_p(N)/(p-1)^2\)。对 \(d>P/q_0\) 用秩 \(1/2\) 的 Rankin 法。\(p\nmid N\) 处 \(\sum p^{1/2}/(p-1)^2<\infty\)，\(p\mid N\) 处 \(\prod(1+p^{1/2}/(p-1))\ll_\epsilon X^\epsilon\)。得到

\[
\sum_{q>P}|A_q|\ll \mathfrak S_{(Q)}(N) P^{-1/8}.
\tag{11}
\]

这用了 \(q_0\le P^{1/2}\)，然后以 \(\epsilon=\rho/8\) 吸收 \(X^\epsilon\)。补全级数的误差由 (11) 和弧内的 \(T\) 腿范数给出。对每一架构积分也可配齐到 \(\eta\in[-1/2,1/2]\)。因 \(n^{\beta_e-1}\) 单调且不超过一，两个 \(T\) 腿均为 \(O(\min(\ell+1,\|\eta\|^{-1}))\)，相位在变量 \(\eta=\beta/Q\) 中恰变成 \(e(-\eta N)\)。配齐误差 \(O(Q^2X/P)\)，因为积分从 \(|\eta|=P/(QX)\) 开始且 \(d\beta=Qd\eta\)。相对于对齐的 \(Q\ell\) 规模，这给误差 \(O(QX/(P\ell))\ll P^{-125/128}\)。

异常存在时令 \(x\bmod s\) 在下述单位配对中均匀。两腿的值为 \(z_1=a_1+Qx,\ z_2=a_2+Q(M-x)\)，要求 \((z_i,r)=1\)。\(p\mid Q\) 的两腿已经是单位。\(p\nmid Q\) 的正权分母为配对单位数。对 \(\omega\in\{0,e\}\) 置 \(\chi_0=1,\chi_e\) 取原实特征。由 (5)–(6)，完整级数为

\[
\sum_q A_q(\chi_{\omega_1},\chi_{\omega_2};N)
=\mathfrak S_{(Q)}(N)\,\mathbf E_x[
\chi_{\omega_1}(z_1)\chi_{\omega_2}(z_2)]
\tag{12}
\]

对两条主腿将期望解释为一。这里若在 \(p\mid Q\) 出现 excess 而仅一条腿为异常，式 (5) 的条件令级数全零，式 (12) 的该因子也为零，因为在原约化类中对本原特征的单位核求平均。若 \(p\nmid Q\) 是异常的活跃因子，局部完成和是 \(\mathfrak S_p(N)\) 乘以实际单位配对的特征均值。因此没有省略低素数的局部条件。

积分配齐后的离散正模型恰为

\[
\frac{Q\,\mathfrak S_{(Q)}(N)}{\varphi(Q)^2}
\sum_{\substack{n\in J_1\\N-n\in J_2}}
\mathbf E_x\big[(1-\chi_e(z_1)n^{\beta_e-1})
(1-\chi_e(z_2)(N-n)^{\beta_e-1})\big].
\tag{13}
\]

\(n\) 是整数模型变量，\(x\) 是独立的有限剩余类模型变量。式 (13) 的因子 \(Q/\varphi(Q)^2\) 源自 (4) 和积分换元，窗口和按物理整数的真实反射交叠计算。无异常时将期望换为一。

因 \(\operatorname{rad}(Q)\mid W\) 固定，如果 \(r\) 只由 \(2,3,W\) 中的素数支撑，则本原实导子只在一个有限集合中。由每个 \(L(1,\chi)\ne0\)，充分大 \(X\) 时该集合不可能有导子上限 \(R\) 的异常零。故有 \(p\ge5\) 整除 \(r\) 而不整除 \(Q\)。条件于其余 CRT 分量，\(z_1\bmod p\) 的单位中至多排除 \(N\bmod p\) 一类。Legendre 符号两号所占比例均 \(\ge1/3\)。因此 \(\chi_e(z_1)=-1\) 至少占 \(1/3\)。这个事件上第一括号 \(\ge1\)，第二括号 \(\ge1-(N-n)^{\beta_e-1}\gg\mu\)，因为 \(N-n\ge X^{1/2}\)。其余项非负。这样 (13) 给出 \(cQ\ell\,\mathfrak S_{(Q)}(N)\mu/\varphi(Q)^2\) 的下界。例 \(p=5,N\equiv1\bmod5\) 时，允许 \(z_1=2,3,4\)，符号分别为 \(-,-,+\)，确能达到两号中较小比例 \(1/3\)。在 \(Q=2,\chi_e=\chi_4,M\) 奇的形式局部模型，两号互负，期望为 \(1-n^{\beta_e-1}(N-n)^{\beta_e-1}\)。这个例子核验线性 \(\mu\) 是正常尺度。

**\(s>P^{1/2}\)。** 允许去掉满足 \((r^*,N)>\sqrt{r^*}\) 的目标。计数为 \(O(X(r^*)^{-1/2}\tau(r^*))=O(XP^{-1/4+o(1)})\)。对其他 \(N\)，完整的绝对系数和已足以压下可见的异常项。若 \(p\mid r^*,p\nmid N\)，单位配对的单 Legendre 和为 \(-\chi_p(N)\)，双和为 \(-\chi_p(-1)\)，两者的绝对值均为一。双和可由 \(\sum_z\chi_p(z^2-c)=-1\) 在 \(c\ne0\) 时成立而得，后者通过点数 \((z-y)(z+y)=c\) 直接计算。对至少带一条异常腿的整体系数，(7) 因而另有乘子

\[
\prod_{\substack{p\mid r^*\\p\nmid N}}(p-2)^{-1}
\ll \left(\frac{r^*}{(r^*,N)}\right)^{-1/2}
\ll P^{-1/8}.
\tag{14}
\]

第一不等式对 \(p\ge5\) 用 \(p-2\ge\sqrt p\)，\(p=3\) 只损常数。式 (14) 控制的是绝对级数，所以对 \(q\le P\) 直接成立。主主项照 (11) 配齐并保持下界 \(c Q\ell\,\mathfrak S_{(Q)}(N)/\varphi(Q)^2\)。固定素支撑的 \(Q\) 只改变有限种 \(r^*\)，去掉这些目标的总成本仍为 \(O_W(XP^{-1/4+o(1)})\)。

## 5. 误差对账和来源

先取 \(\rho\) 够小以令 (10) 小于 (13) 下界常数的一半。Siegel 对 \(r\le P^2\) 的任意固定幂下界给充分大 \(X\) 的 \(\mu\ge P^{-1/64}\)，也给任一固定 \(\epsilon>0\) 下的 \(\mu\gg_\epsilon X^{-\epsilon}\)。故 (11)、(14) 及积分尾都小于主项。弧展开误差 \(P^4\log^3 X=o(XP^{-5/128})\)。而

\[
\frac{Q}{\varphi(Q)^2}\ell\mu
\gg \frac{L}{Q}P^{-1/64}
\ge XP^{-5/128}
\gg XP^{-1/16}
\]

支付 (3) 的阈值。小导子和大导子两边的例外取并即得 (1)。

- Montgomery–Vaughan 第 4 节和第 5 节的方法给强 Gallagher 输入与未加同余条件的背后结构。第 6 节 (6.4) 有按分母完成主弧积分的对应。上文将完成和换成商坐标上的实际单位配对。 [原文，Acta Arith. 27 (1975), 353–370](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/27/0/100637/the-exceptional-set-of-goldbach-s-problem)
- Grimmelt–Teräväinen 定义 3.2、引理 10.7 给异常的精确定义与按短和长度加 \(N_0/R\) 归一的强 Gallagher 估计。引理之后的推导明确在有异常时乘 \((1-\beta_e)\log R\)。Siegel 下界使用 \(1-\beta_e\gg_\epsilon r_e^{-\epsilon}\) 的通常形式。 [定义 3.2](https://arxiv.org/pdf/2207.08805#page=9) · [引理 10.7 与之后的归一](https://arxiv.org/pdf/2207.08805#page=74) · [Selberg，第五讲](https://publications.ias.edu/sites/default/files/lecYW.pdf#page=64)
- Bauer–Wang (1.2) 记录 Liu–Zhan 的宽窗固定同余对幂次例外。其定理与 Salmensuu 的大模结果处理不同的模数和约化类量词。本回执引用自己的极大窗计算，给任意窗口端点共享一个例外集的实际输入。Liu–Zhan 的 Cambridge 页面可定位原章节，全文尚未核完，暂保留精确窗口命题的文献重合判断。 [Liu–Zhan 原章节](https://doi.org/10.1017/CBO9780511666179.016) · [Bauer–Wang，(1.2)](https://www.impan.pl/shop/publication/transaction/download/product/82349#page=1) · [Salmensuu](https://arxiv.org/abs/2106.00778)

## 6. 有限复算

执行 \(\texttt{python -I -X utf8 v116\_prime\_cells\_audit\_local\_check.py}\) 后，以有理数直接完成 Ramanujan 双和，和 (5)–(6) 所用的局部公式逐项比较。脚本覆盖 \(p=2,3,5,7\)，含模 \(4,8\) 的非主实特征、含 \(p\mid Q\) 的导子超出情形及 \(p\nmid Q\) 的奇素配对。9,048 组局部参数的 70,200 个目标均匹配，并核对了 98 组 Legendre 配对分布及 Jacobi 数值。复算是有限的代数检查，解析估计由前述证明提供。 [脚本](v116_prime_cells_audit_local_check.py)

## 7. 合编稿独立审读

核对版本为 2026-12-03 11:39 GMT 的 567 行稿。两项定理的证明闭合，矩阵系数出处和移位量词有一处需在行 435–449 明确修改。以下记录相应改动和实质门槛的核算。 [审读版本](v116_binary_goldbach_transfer_draft.tex)

- 行 437 的 \(O(X)\) 移位并非第 01 篇原有正则化的保证。原构造在第 01 篇 TeX 行 977–991 取 \(u=u_0^{\lambda_1+1}\)，可能使 \(R_\beta\gg X\)。直接写 \(R\ge1\) 的全移位一致性即可。第 01 篇 Theorem M(2)–(3) 和非退化表示命题的证明行 1014–1022 正提供每条非退化矩阵系数的普通、素数及加扭估计。也可以短化填词为 \(u=u_0^{\lceil(\lambda_1+1)/|u_0|\rceil}\)。它保留返回初态与 \(|u|\ge\lambda_1+1\)，并确有 \(R_\beta\ll X\)。 [第 01 篇](<../../新论文成稿/01_自动序列的Goldbach问题I（起始性文章）/goldbach_automatic_I.tex#L977>)
- 行 415 若保留闭端点 \(2X\)，可取 \(L\) 最小满足 \(k^L>2X\)，在 \(2X\) 恰是 \(k\) 的幂时也能读完。采用 \(n<2X\) 同样成立，因为 \(N\le2X\) 的表示另一腿至少为一。
- 行 417–429 的坏胞计数正确。前缀类坏词比例为 \(O(\theta_0^{\lambda_1})\)，后缀坏词比例为 \(O(k^{-b_2\lambda_2})\)。坏类逐首位区间截断损 \(O(X^{2\tau})\)，可收入 \(O(X^{1-b\tau})\)。每个 \(N\) 至多丢掉两条腿各自的坏整数个数，因反射为双射。
- 行 430–476 的结构值为严格有限群 coset 平均，在 \([0,1]\)。移位、频率均匀后，长达 \(\tau\log_k X\) 的块只增加 \(O(X^{4\tau})\) 项。加法同余检测系数绝对总和为一。第 01 篇的非退化系数估计和第 04 篇四权稿对 Zeckendorf 的输入在此只有 \(\Lambda_0\) 与普通两个权。
- 行 452–459 的 Zeckendorf 输入可直接复核到 DMS。第 6.2 节 (6.27) 在逐 \(d,r,a\) 的长和上取绝对，因此在第一个 van der Corput 中可保留任意 \(\xi_d\) 直到该步。第 7.2 节 (7.2) 加 \(\alpha\) 后把 \(\xi\) 换成 \(\xi+\alpha(p-q)\)。补全权仍有统一的对数上界。第一个 van der Corput 后仅余 \(e(r(\xi+\alpha(p-q)))\)；丢掉固定 \(q\) 的模为一的长变量因子后，这个标量只作为 \(p,r\) 的有界权，下一次在 \(m\) 上用 Cauchy 后，于给定 \(p,p',r\) 的长和绝对值中被消去。因此 DMS 的 \(S_1\)、Gowers 估计与截断条件相同。 [DMS 第 74–75 页及第 95–96 页](https://arxiv.org/pdf/2109.04068#page=75)
- 行 491–519 的幂次支出闭合。Bessel 先给 \(O(X^{1-\sigma}\log^2 X)\) 个坏目标，足以放宽到 \(O(X^{1-\sigma/2})\)。\(3\tau<\rho/128\) 保证模数门槛。至多 \(X^{8\tau}\) 对短交叠，即便不除类模也至多 \(O(X^{1-\rho/128})\) 整数质量；\(\delta<\rho/512\) 后这与所有取整误差都为 \(o(D(N))\)。长交叠上用 \(Q/\varphi(Q)^2\ge1/Q\) 加权，\(\delta+\epsilon'<\sigma/8\) 确保素数卷积扣除后仍为正。
- 第 1 节商坐标与窗口公式一致。完整积分的相位是 \(e(\eta(x+y-N)/Q)\)，与 \(M=(N-a_1-a_2)/Q\) 的换算准确到端点。异常 CRT 的有限采样空间等价于 (12) 的 \(x\bmod s\) 单位配对。小导子三类异常项和主主项在同一有限空间内，\(p\ge5\) 提供 \(1/3\) 的线性下界。大导子用排除 \(6W\) 的公共 \(r_*\)，其与 \(s\) 只差有界因子，且稿中 \(P^{-1/4+o(1)}\) 力度可用 \(\prod_{p\mid r_*}(1-2/p)^{-1}=X^{o(1)}\) 复算。次弧同时量词、短窗 Gallagher 范数及 \(Q^2X/P\) 的积分尾都与第 1–5 节独立计算一致。
