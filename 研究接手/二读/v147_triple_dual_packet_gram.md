# 第 04 篇高导体对偶位移与跨包 Gram

2026-12-04 GMT。续 [v146 真锐短商频包](v146_triple_primitive_packet_bound.md)。记 \(N=\sqrt K,\ H\le N^{1/50},\ L=pC\asymp N^3/H\) 为固定 \(p\) 幂，\(a_d=Ld,\ 0<|d|\ll H\)。右模 \(q=\ell_1\ell_2\asymp N^2\) 为不同真素数的乘积，\(\ell_i\asymp N\)，且 \(p\nmid q\)。沿用 \(F_{q,d}^*\) 的真实三腿 \(b,z,k\)、\(p\nmid z\)、同一 \(|bzk-Ld|>qJ\) 锐切和双 CRT 去均值。未截权时把 \(F_{q,d}^*\) 写作 \(F_q^*\)。两者均延拓为非单位余类上的零，且 Fourier 支集在单位频率。所有右权 \(\gamma_q\ll_\epsilon N^\epsilon\) 保留。

## 1. 真高导体包的公共位移

取整数 \(R\asymp H\)，固定实光滑 \(\psi\) 紧支，且物理包 \(\psi(R(\alpha-\xi))\) 支持在 \((-1/2,1/2)\)。使用 m 的中心整数代表。对 \(j\ge0\)，令 \(S=p^{j+1}\mid L,\ M'=L/S\)，从全本原 Fourier 中取 \(p^j\parallel m\)。保留 \(e_q(md)\) 的包值恰为
\[
\mathscr P_{q,j,\xi}(d)
 =\frac1{SR}\sum_{h\in\mathbb Z}\Pi_p(h)
   F_{q,d}^*(M'h)\,
   \widehat\psi\!\left(\frac{h/S-d}{R}\right)
        e(-\xi(h/S-d)),\qquad
 \Pi_p(h)=p\,1_{p\mid h}-1.                                             \tag{1}
\]
等式也适用于任意 d 依赖的单位数组，条件是左边纳入该数组的全部频率；用于 \(F^*\) 时非单位频率自动为零。尤其右侧 \(h=0\) 精确为零。自然尺度 \(|h|\ll SR\asymp N^3/M'\)；若 \(M'\ge N^{2+\kappa}\)，\(h=0\) 是主长内唯一非单位 h，其余非单位项在 Schwartz 任意幂尾。原 \(p^j\) 壳的互反导体为 \(pM'\)。

证明先求全部 \(p^j\mid m\)。令 \(m=p^j n,\ M=L/p^j\)，固定 \(r\bmod q\) 的 Fourier 展开给 \(e_q(p^j nd-n\bar M r)\)。对 n 以中心 \(\xi q/p^j\)、宽度 \(q/(p^jR)\) 作整数 Poisson。令 \(h=qv+\bar M r\)，有 \(r\equiv Mh\bmod q\)，得到
\[
\frac1{p^jR}\sum_h F_{q,d}^*(Mh)\,
 \widehat\psi((h/p^j-d)/R)e(-\xi(h/p^j-d)).
\]
从中扣 \(p^{j+1}\mid m\) 并拉到子格 \(h/S\) 得 (1)。整个系数独立于真右模 q，特别可以在相同的 h、d 上先汇总真实 q。式 (1) 的实际碰撞项是
\[
                     bzk-qv=M'h,\qquad v\in\mathbb Z.                 \tag{2}
\]
这里 \(|v|\ll N\) 乘 Schwartz 尾，\(|h|\ll SR\)。v 来自真实物理积的有符号商。锐短商依旧按原 d 的 \(|bzk-Ld|>qJ\) 扣除。

## 2. 两个真正可扣的高导体块

**双壳近对偶位移。** 两侧取尺度 \(S,S'\) 及任意中心 \(\xi,\xi'\) 的真实包，在 Gram 展开后取 \(|h/S-h'/S'|\le\Delta\)。保留实际互素 q,q′ 的整族，结论是绝对贡献
\[
       \ll_\epsilon N^{6+\epsilon}\left(\Delta+\frac1{\max(S,S')}\right).            \tag{3}
\]
证明逐 d 使用 v144 的真实 \(\|F_{q,d}^*\|_\infty\ll_\epsilon N^{1+\epsilon}\)，Schwartz 求和时先从两边选步长较粗的格。每个粗格点周围有 \(O(1+\Delta\max(S,S'))\) 个细格点，粗格权总质量 \(O(R\min(S,S'))\)。除两边的 \(RS,RS'\) 并乘真实 d 质量 \(O(H)\)，得到 \(\Delta+1/\max(S,S')\)；再乘 \(O(N^4)\) 个真右模对及 \(N^{2+\epsilon}\)。因此 \(\Delta\le N^{-\rho}/H,\ \max(S,S')\ge HN^\rho\) 有 \(N^{-\rho+\epsilon}\) 的相对节省。这覆盖至少一侧 \(M'\ll N^{3-\rho}/H^2\) 的真高导体范围，包括同壳对角 \(h=h'\)。在 \(S=S'=O(1)\) 的最高导体，逐项绝对值仍会在对角失 H，故此处要保留有符号组合。

**整带的物理 \(p\)-深积。** 另设 \(P_0\) 为 \(p\) 幂。仅取真实三腿中 \(P_0\mid bzk\)，保留同一锐切并按这批权重作配套的中心化和 CRT 投影。单位类 r 上每个实际积满足两同余，间距 \(qP_0\)。真实计数给 \(O_\epsilon(N^\epsilon(1+N/P_0))\)，各条件均值同界。这控制全部实际频率，亦控制任一平滑包或连续一整段包的输出（第 3 节）。对右模求和后的物理二范平方 \(\ll_\epsilon H N^{4+\epsilon}(1+N/P_0)^2\)。例如 \(P_0\ge HN^\rho\) 时，可用 Minkowski 在目标 \(N^6/H\) 前卸掉此项，并有固定幂余量。此判据是对真实物理积 \(bzk\) 的整谱判据，可和先前对 m 的深导体切分独立使用。

还有一个显式中心项。写出原碰撞表 \(G_{q,d}\)、单位均值 \(\mu_{q,d}\) 及 v144 两 CRT 边际，则 \(F_{q,d}^*=G_{q,d}-\mu_{q,d}1_{\mathrm{unit}}-\mathcal A_{\ell_1}F_{q,d}-\mathcal A_{\ell_2}F_{q,d}\)（各表对单位外延零）。全 r 常数组在左边 \(p^j\parallel m\) 壳的投影精确为零。高段 \(M'\ge N^{2+\kappa}\) 的单位掩码只有主长 h=0，故把 \(G\) 作为原始碰撞输入时，\(-\mu1_{\mathrm{unit}}\) 的输出为
\[
  \frac{\mu_{q,d}(p-1)}{SR}\widehat\psi(-d/R)e(\xi d)+O_A(N^{-A}).
\]
这项逐模 \(O_\epsilon(N^{1+\epsilon}/(SH))\)，任意单包内对 q、d 聚合后的二范平方 \(\ll_\epsilon N^{6+\epsilon}/(S^2H)\)。两 CRT 边际用 v144 的 \(N^{6/7+\epsilon}\) 点态界和 (1) 的绝对核质量可卸掉。原始三因子碰撞仍需估计；h=0 的常数中心项应作为已知补偿保留。

## 3. 跨包有限正交及真锐切恢复

取包中心 \(\xi_\ell=\ell/R\)，\(\ell\) 在一个连续整数段，包支撑在中心整数代表域内，可以覆盖远离频率区间接缝的一整段。可选固定的 \(\psi\) 满足 \(\sum_{\ell\in\mathbb Z}\psi(x-\ell)=1\)。先以未截权工作，则各 \(\sum_q\gamma_q\mathscr P_{q,j,\xi_\ell}(d)\) 是 d 的三角多项式，频率限于 \(\xi_\ell+O(1/R)\)。取 \(w(x)=\operatorname{sinc}(cx)^{2B}\)（\(\operatorname{sinc}(u)=\sin(\pi u)/(\pi u)\)），\(c>0\) 足够小使原 d 窗被其正下界覆盖，\(B\) 可固定任意大。Poisson 写 \(\sum_d w(d/R)e(d(\alpha-\alpha'))=R\sum_v\widehat w(R(v-\alpha+\alpha'))\)。\(\widehat w\) 紧支，所以距离超过 \(O(1)\) 个中心的两包交叉项精确为零，圆周距离下邻包数也为 \(O(1)\)。于是
\[
 \sum_d w(d/R)\left|\sum_{\ell,q}\gamma_q\mathscr P_{q,j,\xi_\ell}(d)\right|^2
 \ll_B \sum_{\ell,d}w(d/R)\left|\sum_q\gamma_q\mathscr P_{q,j,\xi_\ell}(d)\right|^2. \tag{4}
\]
所有 d 项非负时可加入 \(d=0\) 作上界；对于硬删掉 \(d=0\) 的双线性相减须另保留该交叉项。原全频 \(F_q^*(0)\) 恰为零。

右边可用 (1) 在中心 \(\ell/R\) 上同时 Parseval。记 \(V_S(h)=\sum_q\gamma_q F_q^*(M'h)\)。固定 d，沿 \(SR\) 折叠
\[
 Z_d(r)=\sum_{h\equiv r\ (SR)}\Pi_p(h)V_S(h)\widehat\psi((h-Sd)/(SR)).
\]
去掉模长一的 \(e(\ell d/R)\)，包值是 \(\frac1{SR}\sum_r Z_d(r)e(-\ell r/(SR))\)。补全全部 \(\ell\bmod SR\) 可用计数 Parseval；也可以只留实际短段的 Fourier 投影以保留 \(\Pi_p\) 的符号。折叠权用 Cauchy 吸收尾部，再对 d 用 \(w\) 的衰减，得到一条显式充分条件
\[
 \sum_{\ell,d}w(d/R)\left|\sum_q\gamma_q\mathscr P_{q,j,\xi_\ell}(d)\right|^2
 \ll_{A} \frac1S\sum_{h\in\mathbb Z}(1+|h|/(SH))^{-A}|V_S(h)|^2 .       \tag{5}
\]
取右侧 \(\ll_\epsilon N^{6+\epsilon}/H\) 即可控制整段同壳 Gram。这一步的二范针对同一 h 上已带权汇总的真实 q，保留跨模相关。若先补全中心频率，(5) 的最后一行把 \(\Pi_p\) 取绝对值，还可转向其短段 Fourier 投影。目标未由无符号计数推出。

恢复真锐短商时，令 \(E_{q,d}=F_{q,d}^*-F_q^*\)。每个单位类的被剪真实积有 \(O(1+J)\) 个可能整数值，配套均值也同界，故 \(\sup_r|E_{q,d}(r)|\ll_\epsilon N^\epsilon(1+J)\)。此处沿用上述平滑单位分解。整段连续包的乘子在 \(m=p^j n\) 或 \(p^{j+1}n\) 上绝对值和总变差均 \(O(1)\)。用离散分部求和与模 q 的连续 n 区间 Dirichlet 核 \(L^1\ll\log q\)，得单位空间卷积算子 \(L^\infty\) 范数 \(O(\log q)\)。因此**整段**锐口误差的物理向量独立满足
\[
 \sum_{0<|d|\ll H}|D(d/H)|
 \left|\sum_q\gamma_q E_{q,d}^{\rm packet}(Ld)\right|^2
 \ll_\epsilon H N^{4+\epsilon}(1+J)^2
 \ll_\epsilon \frac{N^{6+\epsilon}}H\bigl(N^{-2\delta}+H^2/N^2\bigr).
\]
最后用了原 \(J\le N^{1-\delta}/H\)。用目标二范的三角不等式恢复锐口，避免把未知项以平凡大小乘进交叉误差。完全位于代表域接缝的包须按固定符号的整数代表另行处理。对常用整壳带选择，上述分部求和也直接覆盖两端的硬区间。

## 4. 严格相离高导体包的跨模相干反模型

以下数组由真右模上的精确双 CRT 矩形构成。取两个不同最高壳 \(j=0,1\)，固定中心 \(\xi_0=1/8,\ \xi_1=\xi_0+20\eta/H\)，\(\eta>0\) 足够小且固定。对每个真 q、j 选两个正整数增量 \(D_1,D_2\)，分别为 \(p^{j+1}\ell_1,p^{j+1}\ell_2\) 的倍数，并满足 \(3\eta/H\le D_i/q\le4\eta/H\)。它们存在，因为两真素数均 \(\asymp N\) 且 \(H\ll N\)。基点 \(m\) 取在 \(m/q\in[\xi_j,\xi_j+\eta/H]\) 且 \(p^j\parallel m\)，四个位点 \(m,m+D_1,m+D_2,m+D_1+D_2\) 均要求为 q 的单位。单位删项仅去掉每个素数至多两个坏类，留下 \(B_{q,j}\asymp q/H\) 个基点。把四个位点的 \(\widehat F(m\bar L)\) 加入符号 \(+,-,-,+\)，共同乘 \(N/B_{q,j}\)。对尾频无需再投影。

得到的两个物理包严格相离，且所有位点均在各自高导体壳。每个矩形的模 \(\ell_i\) 频率行列和各为零，故物理 \(F(r)\) 在 \(r\) 非单位时恰为零。两频坐标皆为非零，故物理单位表两边际也恰为零。每一频率最多收四次贡献，因而
\[
 \|\widehat F\|_\infty\ll H/N,\quad
 \|F\|_{2,\mathrm{normalized}}\ll \sqrt H,\quad
 \|F\|_\infty\ll N .
\]
而真实 \(Ld\) 处为
\[
 \frac{N}{B_{q,j}}\sum_{\rm bases}e_q(md)
                    (1-e_q(D_1d))(1-e_q(D_2d)).
\]
在 \(|d|\asymp H\) 的真实窗内，去掉中心 \(e(\xi_jd)\)，每项以相同负号和窄角度叠加，幅度 \(\gg_\eta N\)。两中心的相对旋转仍很小。以 \(\gamma_q=1\)，两条固定相对宽区间的右素数给 \(\gg N^2/\log^2N\) 个真 q；共享素数的模对至多 \(O(N^3)\)。于是严格不同壳且严格不相交物理包之间的真互素交叉 Gram 实部 \(\gg_\eta HN^6/\log^4 N\)，只要物理权在某个 \(|d|\asymp H\) 子窗有正质量。该构造满足上述本原性和范数接口；实际 \(b,z,k\) 乘积权仍须提供额外消去。它精确覆盖 (4) 中不能删除的邻包距离 \(O(1/H)\)。

## 5. 已证与未闭的接口

近对偶位移、整谱 \(p\)-深物理积、跨远包项和原锐边预算都有独立控制。真正未闭的是浅 p 物理积在真实共格短 h 序列上的相关，以及最高壳的邻包。式 (2) 是一个带 \(p\nmid z\) 和 \(\Pi_p\) 符号的平衡移位卷积，右侧两因子是真素数且模权不必分离。即使 \(h\) 窗短，其真实移位 \(M'h\) 在主尺度仍达 \(N^3\)。Walsh 的公开 Theorem 1.1 已给普通 \(d_k(n)d_l(n+h)\) 固定非零 h 的领先渐近，误差是对数节省且常数依 h。§1.2.4 讨论增长 h 的扩展；它的现成定理未给 (2) 的增长位移、分因素数、真实权和目标幂节省。Sharma Theorem 1.1 的素幂分布尺度也远低于所用 \(M'\ge N^{2+\kappa}\) 相对于乘积尺度 \(N^3\) 的范围。本轮保留第 04 篇越过 \(2/3\) 的核心缺口。 [Walsh, arXiv:2610.40439v2, Thm. 1.1 与 §1.2.4](https://arxiv.org/html/2610.40439v2#S1) [Sharma, arXiv:2303.06087, Thm. 1.1](https://arxiv.org/pdf/2303.06087#page=2)

复算命令

    python -E -s -B -X utf8 研究接手/二读/v147_triple_dual_packet_gram.py

检查包 Poisson 的有限高斯对应、周期折叠 Parseval、整块真实 CRT 矩形与两个高壳的分离，并用有理数检验近对偶位移和锐短商预算。

复算通过 288 个高斯 Poisson 包，相对残差上界 \(2.58\times10^{-15}\)。另有 36 个精确循环折叠 Parseval、16 个物理上严格分离的高壳互素交叉检查及四组有理指数。对后者亦以有理数验证相位差小于四分之一周，严格正的叉项由相位区间保证。
