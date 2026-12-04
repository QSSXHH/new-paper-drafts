# 第 04 篇全本原中心差的模 \(q\) 频包界

2026-12-04，Europe/London。续 [v144 全本原互素物理 Gram](v144_triple_coprime_primitive.md) 与 [v145 深 \(p\) 低频](v145_triple_ramified_low_band.md)。在完整实际位移窗、真两素因子右模和原锐短商下，能剔除明显更宽的整段深导体。估计同时适用于中心任意的短乘法频包。

## 1. 点态结论

沿用 \(N=\sqrt K,\ H\le N^{1/50},\ q=su\asymp N^2,\ s,u\asymp N\) 为不同素数，\(L=pC\asymp N^3/H,\ a_d=Ld,\ 0<|d|\ll H\)。素数 \(p\) 固定且与 \(q\) 互素。令
\[
g_{q,d}(b,z,k)=\eta(b/N)\widehat T(Nz/(pq))\widehat A(Nk/q)1_{p\nmid z}1_{|bzk-a_d|>qJ}.
\]
在 v144 的单位类中心差上，记双 CRT 全本原分量为 \(F_{q,d}^*\)。取 \(m\) 的中心整数代表。对任何 \(m=m_0+h n\) 的真实频包 \(\mathcal I\)，其中 \((h,q)=1\)，\(n\) 在长度至多 \(U\) 的整数区间，取整包或任一子集，\(|\omega_m|\le1\)，则
\[
\left|\sum_{\substack{m\in\mathcal I\\(m,q)=1}}
 \omega_m\,\widehat F_{q,d}^*(m\overline L)e_q(md)\right|
 \ll_\epsilon N^\epsilon\sqrt{NU\left(1+\frac{NU}{q}\right)}. \tag{1}
\]
这里 \(1\le U\le q\)，包内频率按模 \(q\) 不重复。相位 \(\omega_m\)、固定 \(d\) 以及整数包的中心均任意。这样的包可含完全浅的 \(p\) 导体。以 \(U\le N^{1-\rho}/H^4\) 为例，一个真频包进入完整互素 Gram 时相对 \(N^6/H\) 节省 \(O_\epsilon(N^{-\rho/2+\epsilon})\)。

对 \(M=L/p^{v_p(m)}\)，取 \(0<|m|\le W\le q/2\)，并取整段 \(M\le Z\)。对每个 \(M=L/p^j\) 以 \(m=p^j n\) 作 (1)，保留 \(p\nmid n\)，\(n\) 在以零为心的长度 \(O(WM/L)\) 窗。整数窗为空时跳过。几何求和给
\[
\left|\sum_{\substack{0<|m|\le W,\ (m,q)=1\\L/p^{v_p(m)}\le Z}}
 \widehat F_{q,d}^*(m\bar L)e_q(md)\right|
 \ll_\epsilon N^\epsilon\sqrt{V(1+V/q)},\qquad V=NWZ/L. \tag{2}
\]
也可直接取最大 \(p\) 幂 \(M_*\le\min(Z,L)\)。整段 \(M\le Z\) 等于 \(m\) 为 \(L/M_*\) 的整数倍，故能用一个中心为零的步长单位包完成归约。

当 \(V\ll q\)，将一侧取 (2)，另一侧用 \(\|F^*_{q,d}\|_\infty\ll_\epsilon N^{1+\epsilon}\)。真互素右模配对至多 \(O(N^4)\)，真实位移质量为 \(O(H)\)，相对 \(N^6/H\) 的代价为 \(O_\epsilon(N^\epsilon H^2\sqrt V/N)\)。因此有以下两个互补结论。

| 物理频率范围 | \(V\) 的量级 | 全体真互素 Gram 的可扣范围 |
|---|---:|---|
| \(|m|\le q/(10H)\) | \(Z\) | \(Z\le N^{48/25-\rho}\) 给 \(N^{-\rho/2+\epsilon}\) |
| 所有频率 \(|m|\le q/2\) | \(HZ\) | \(Z\le N^{19/10-\rho}\) 给 \(N^{-\rho/2+\epsilon}\) |

例如所有频率 \(Z=N^{189/100}\) 的相对节省为 \(K^{-1/400+\epsilon}\)。低物理频段 \(Z=N^{19/10}\) 的相对节省为 \(K^{-1/200+\epsilon}\)。两行可取并集，先扣整频深导体再在低频仅扣更高的那部分。若两侧均属于同一真块，点态上界也保住拆分前的另一侧界。原线性标量的 \(H\) 因子此处仍由 v143 的物理二范处理。

## 2. 精确核、真实折叠与锐切

记 \(B=zk\)，让 \(x=n+m_0\bar h\bmod q\)，于是 \(m\equiv hx\bmod q\)。由 v144 的精确 Fourier 公式，每个单位 \(m\) 的权重内核为 \(q^{-1}\mathcal K_h(xbB)\)，其中
\[
\mathcal K_h(y)=
 \left(e_s(-\overline{Lu}\,hy)+\frac{1}{s-1}\right)
 \left(e_u(-\overline{Ls}\,hy)+\frac{1}{u-1}\right),\quad (y,q)=1.
\]
各整数因子必须是模 \(q\) 的单位。其余 \(\omega_m e_q(md)\) 在 \(x\) 权里，\(p\nmid z\) 留在 \(B\) 权里。对 \(h=p^j,m_0=0\) 的包另保留 \(p\nmid n\)。模 \(\ell=s,u\) 的核对主乘法特征的系数恰为 \(-1+1=0\)，对其他乘法特征的 Gauss 和绝对值为 \(\sqrt\ell\)。在单位群的计数二范数中，矩阵 \((\mathcal K_h(AB))_{A,B}\) 的非零奇异值均为 \(\sqrt q\)，对应两局部特征均非主的空间。乘积矩阵把特征送到其逆特征。具体地对任意两个单位类数组
\[
\frac1q\left|\sum_{A,B} \alpha(A)\beta(B)\mathcal K_h(AB)\right|
 \le q^{-1/2}\|\alpha\|_2\|\beta\|_2. \tag{3}
\]
整次计算使用真 \(q\)。\(\mathcal K_h\) 的两个 CRT 减项均精确保留。

对 b 支撑内的任意整数区间 \(I\)，将 \((x,b)\) 的加权乘积折为 \(\alpha_I(A)\)。每个权振幅有界，\(x\) 的提升在某整数区间长 \(U\)（跨模位置仍为同一个整数区间）。\(\|\alpha_I\|_2^2\) 由四变量的无权单位乘积碰撞控制。对任意位置的四个整数区间，Cochrane–Shi 定理 2 的主项为单位盒数除 \(\varphi(q)\)，误差为 \(N^\epsilon\) 乘盒子大小的平方根。因此
\[
\|\alpha_I\|_2^2\ll_\epsilon N^\epsilon\left(|I|U+\frac{|I|^2U^2}{q}\right).
\tag{4}
\]
系数可任意有界，因为先用绝对权支配碰撞计数。局部因子 \(8^{\nu(q)}\tau(q)\) 固定，原文只要求各边长度小于模数；\(U=q\) 时拆成两个短区间。若 \(m_0=0,h=p^j\)，可独立从真实 \(A=nb\) 的整数区间和除数计数得到 (4) 的较弱但足够版本 \(\ll N^\epsilon |I|U(1+NU/q)\)，所以 (2) 无需使用该深估计。 [Cochrane–Shi，定理 2](https://www.math.ksu.edu/~cochrane/research/xyequvmodm.pdf#page=2)

记 \(\beta_{\rm abs}\) 为真实 \(z,k\) 双腿取绝对值后的正折叠数组，保留全部单位和 \(p\nmid z\) 约束。在 \(|z|\asymp Y,|k|\asymp Y'\) 壳内，对某整数 \(B\) 有至多 \(2\tau(|B|)\) 个乘积表示；每个余类遇到 \(O(1+YY'/q)\) 个整数 \(B\)。总绝对权为 \(O(YY')\) 乘壳振幅。两条 Schwartz 尾逐 dyadic 壳吸收，得到 \(\|\beta_{\rm abs}\|_2\ll_\epsilon N^{1+\epsilon}\)。\(B=0\) 不在单位类。

为扣锐短商，用坏窗 \(|bB-a_d|\le qJ\)。对每个整数 \(B\ne0\)，该窗在 b 的整数支撑中选出一个连续区间，端点可以重合或空。取共同二进格，规范分解此区间为相离二进子区间。每层对同一 \(B\) 至多选两个 \(I\)，且该层所有可能 \(I\) 在 b 轴互斥。设属 \(I\) 的那些 \(B\) 的折叠为 \(\beta_I\)，逐余类用绝对权可得
\[
 \sum_{I\text{ 同层}}\|\beta_I\|_2^2\le 4\|\beta_{\rm abs}\|_2^2.
\]
同层 \(\sum_I |I|\ll N\)；由 (4) 得
\[
\sum_{I\text{ 同层}}\|\alpha_I\|_2^2
 \ll_\epsilon N^\epsilon NU(1+NU/q).
\]
将 (3) 在每层用 Cauchy 求和，再付 \(O(\log N)\) 层。完整未截权相当于一个 I，同样可估。两值相减精确保留原锐窗。论证统一于端点、乘积符号和实际 \(d\)，完全不需要光滑锐边。

## 3. 下一道门槛

若低物理频中 \(M\gtrsim N^2\)，则 \(U\gtrsim N\)。Cochrane–Shi 的非主四阶矩（定理 1）配合有限变差可从 (4) 去掉均值型的第二项，对这段的实际平缓外相位给 \(N^\epsilon\sqrt{NU}\)。在 \(U\asymp N\) 已到逐模 \(N\) 尺度。单核二范本身也达到这一尺度：选 \(x=n\in[1,cN]\) 和 b 的相对宽度 \(c\) 的正光滑真腿，\(c>0\) 取足够小的固定常数，选 \(m=p^j n\) 且 \(M\asymp N^2\)。真实 \(e_q(md)\) 一致在窄扇区。乘积分布 \(\alpha\) 有 \(O(c^2N^2)\) 对，绝对二范平方 \(\gg c^2N^2\)，因为同整数乘积各贡献同扇区。模任一局部素数的行质量绝对值至多 \(O(cN)\)，且所有行绝对质量之和 \(O(c^2N^2)\)；对应的均值投影二范平方 \(\ll c^3N^2\)。因此全本原乘法投影仍有 \(\gg cN\) 的二范数。对任意二范 \(N\) 的 B 数组，取 (3) 的伴随方向就能达到逐模 \(N\) 尺度。这是二范方法在真实左乘积上的边界见证，见证中的右数组由伴随构造。实际右侧 \(B=zk\) 的带符号相关仍需估计。

真正未闭的是未扣频包在实际互素 \((q,q')\) 和 \(d\) 上的相关。宽度 \(\asymp q/H\) 的整包在浅导体附近有 \(U\asymp q/H\)；(1) 只允许其中一包有 \(\ll N/H^4\) 项时把其与全部另一侧相乘而扣去。相邻包的外相位在长度 H 的窗内可以相干。对总和还需在实际 \(\widehat T,\widehat A\) 和 q 权上做额外消去，或证明跨包正交，方能吸收原 \(H^2\) 缺口。Maynard 的三自由腿条件代入实际两素因子 \(s,u\asymp N\) 会要求 \(N^7\ll (N^3)^2/(\log N)^A\)。这里的新输入是实际单模频包工具，尚未提高第 04 篇小底 \(2/3\) 门槛。 [Maynard III，命题 5.4 与推论 5.5](https://arxiv.org/pdf/2006.08250#page=10)

## 4. 复算

    python -E -s -B -X utf8 研究接手/二读/v146_triple_primitive_packet_bound.py

有限脚本精确检查 CRT 核的局部 Gram、真锐切与二进分块、任意移位和步长的频包拉回、负频率导体分组，并用有理数复算两档的 Gram 预算。

本次通过 600 个精确局部 Gram 条目、144 个移位有符号频包和其中 892 个二进块、64 个整频真导体集合，以及四档有理指数检查。
