# v145 第 04 篇本原低物理频率中的深 \(p\)-分量

2026-12-04，Europe/London。接 [v144 全本原互素物理 Gram](v144_triple_coprime_primitive.md)。保留实际三条光滑自由腿、第三腿 \(p\nmid z\)、同一个真实 \(a_d=pCd\) 和已扣的锐短商。得到第一个完整 \(d\) 窗内的真全本原再削减。

## 1. 结论及尺度

令 \(N=\sqrt K\)，\(K^{h_0}\le H\le K^{1/100}=N^{1/50}\)，\(q=su\asymp N^2\) 为两个不同真素数之积，\(L_0=pC\asymp N^3/H\) 是固定整数 \(p\) 幂。用原权
\[
 w_q(b,z,k_0)=\eta(b/N)\widehat T(Nz/(pq))\widehat A(Nk_0/q)1_{p\nmid z},
 \qquad g_{q,d}=w_q 1_{|bzk_0-a_d|>qJ},
\]
其中 \(0\le J\le N^{1-\delta}/H\) 固定，若无短商扣项则 \(g=w_q\)。\(F^*_{q,d}\) 是 v144 定义的真实中心差的双 CRT 全本原部。在位移 \(a_d=L_0d\) 处只取如下频段：
\[
 {\cal R}_{q,d}(Z)=
  \sum_{\substack{0<|m|\le q/(10H),\ (m,q)=1\\ M_m\le Z}}
    \widehat F^*_{q,d}(m\overline{L_0})e_q(md),
 \qquad M_m=L_0/p^{v_p(m)}.
\]
这是原 \(F^*_{q,d}\) 在单位 \(q\) 上的真实加法频率子集。锐切依赖的 \(d\) 在这里固定。频段长度和深度为 \(M_m\gg N\)，每个给定 \(M\) 有 \(O(M/N)\) 个 \(m\)。

对于 \(Z\le N^{31/20}\)、\(\kappa\in(0,1/2]\)，本轮有
\[
 |{\cal R}_{q,d}(Z)|\ll_\epsilon N^\epsilon
       \left(\kappa N+1+\frac ZN\kappa^{-1/2}
                          +\frac{Z^{5/2}}{N^3}\kappa^{-3/2}\right).
\]
未扣短商时无 \(\kappa\) 代价，上界为 \(O_\epsilon(N^\epsilon(Z/N+Z^{5/2}/N^3))\)。
两档真实锐切结果

| 互反导体上限 | 单个真右模、完整位移窗 | 互素 Gram 任一侧该频段，相对 \(N^6/H\) |
| --- | --- | --- |
| \(Z=N^{3/2},\ \kappa=N^{-1/10}\) | \(O_\epsilon(N^{9/10+\epsilon})\) | \(K^{-3/100+\epsilon}\) |
| \(Z=N^{31/20},\ \kappa=N^{-1/20}\) | \(O_\epsilon(N^{19/20+\epsilon})\) | \(K^{-1/200+\epsilon}\) |

第二档要求 \(p^{v_p(m)}\gtrsim N^{29/20}/H\)，整个对应 \(m\) 子集至多 \(O(N^{11/20})\) 个（几何求和可去对数）。对手一侧用 v143/v144 的真计数 \(O_\epsilon(N^{1+\epsilon})\)，全部实际互素对至多 \(O(N^4)\)，原位移质量 \(O(H)\)。故 Gram 的相对因子是 \(H^2 N^{-1/10+\epsilon}\) 或 \(H^2 N^{-1/20+\epsilon}\)。不是先对 \(q\) 或 \(d\) 作放宽的平均。

## 2. 局部核与三个频率情况

v144 的 \(\widehat F^*\) 具有 \(q^{-1}\sum w_q\) 乘两 CRT 括号 \(e_s(-k_s t)+1/(s-1)\)、\(e_u(-k_u t)+1/(u-1)\)。其中任一常数分量逐 \(m\) 只花 \(O(1)\)，主双相位逐 \(m\) 暂去 \((bzk_0,q)=1\) 亦只花 \(O(1)\)：每条腿删去另一尺度 \(N\) 素数的倍数总绝对质量 \(O(1)\)。\(p\nmid z\) 始终保留。

设 \(m=p^j n,\ p\nmid n\)，\(M=L_0/p^j\)，\(a=n\bar q\bmod M\)。互反后
\[
 e_q(-m\overline{L_0}t)e_q(md)
     =e_M(a b z k_0)e(-mt/(qL_0)+md/q).
\]
实因子在自然主长有有界缩放导数。完成全部三腿于 \(M\)，先求 \(b\)，**精确**得到
\[
 \sum_{b,z,k_0\bmod M,\ p\nmid z}e_M(a b z k_0+h_1 b+h_2 z+h_3 k_0)
          =M S_M(h_2,-\bar a h_1h_3).
\]
若 \(h_2\ne0\)，用 \(M^{3/2}(h_2,M)^{1/2}\)；若 \(h_2=0\) 但两条 \(h_1,h_3\) 均为非零整数，用 \(M^{3/2}(h_1,M)^{1/2}(h_3,M)^{1/2}\)。若 \(h_2=0\) 且 \(h_1 h_3=0\) 为整数零，完整值精确 \(M\varphi(M)\)，这两个轴单列。其余 p 进退化（包括非零整数但模 \(M\) 为 0）仍在前面 gcd 范围内。 [Cochrane–Zheng，式 (1.13)–(1.14)](https://www.math.ksu.edu/~cochrane/research/certsum.pdf#page=3)

## 3. 锐切边界与实际 Mellin 体的分工

将扣去的 \(|t-a_d|\le qJ\) 看成 \(\log(|t|/|a_d|)\) 上的固定区间。因 \(qJ/|a_d|\ll N^{-\delta}\)，它在一个符号内。光滑 log 区间尺度为 \(\kappa\)。边界 \(t\) 只在两个总长 \(O(\kappa N^3)\) 的真区间内。对每个导体先求**整个** \(n=m/p^j\) 窗，\((m,q)=1\) 在此因 \(0<|n|<\min(s,u)\) 自动成立。靠 \(p^j\overline{L_0}\equiv\bar M\bmod q\)，真实边界核为
\[
 {\cal D}(t-a_d)=\sum_{0<|n|\le q/(10Hp^j),\ p\nmid n}
                        e_q(-n\bar M(t-a_d)).
\]
对一个完整 \(q\) 周期，\(\sum|{\cal D}|\ll q\log q\)。由 p 固定排除分解为有限加法扭转，及任意平移的 \(q\) 网格上短 Dirichlet 核一范即得。两个真边界区间分别按周期与剩余部分分组，\(t\) 的实际带符号权绝对值由 \(N^\epsilon\tau_3\) 计数控制，\(1/q\) 后得到 \(O_\epsilon(N^\epsilon(1+\kappa N))\)。此处不付逐 \(m\) 计数所带的 \(M/N\)。

对光滑体作 log Fourier 反演，因子形状为 \(\prod |x_i|^{2\pi i\tau}\) 及原实 product phase。各腿按尺度 \(Y_i\) 分符号并分 dyadic，\(Y_1\asymp N\)，其余端用原 Schwartz 衰减。令 \(R_i=M/Y_i,\ \widetilde R_i=\max(1,R_i)\)，\(V=(1+|\tau|)(1+Y_2/N)(1+Y_3/N)\)。在固定尺度盒上，阶 \(a\) 导数为 \(O(A_{\mathbf Y}V^a)\)，壳振幅 \(A_{\mathbf Y}\) 可任取尾衰减。取任意活跃频率坐标集 \(I\)，将其余变量在实空间积分。按周期 \(R_i\) 周期化，重叠至多 \(\prod_{i\in I}O(1+1/R_i)\)。格 Parseval 于是给
\[
 \sum_{\mathbf h_I} |\widehat W_\tau((h_i/R_i)_{i\in I},0)|^2
          \ll A_{\mathbf Y}^2\prod_{i\in I}\widetilde R_i.
\]
在 \(|h_i|\asymp2^{r_i}\widetilde R_i V\) 的远壳，对相应活跃坐标先取混合导数，因此平方根界额外获任意阶 \(2^{-A_1r_i}\)。权的平方平均分别为

- \(h_2\ne0\) 时，\(\sum_{0<|h_2|\le T}(h_2,M)\ll T\tau(M)\) 给三活跃坐标的 Cauchy 拍，损 \(V^{3/2}\prod_i\widetilde R_i\)。
- \(h_2=0,\ h_1 h_3\ne0\) 时，\((h_1h_3,M)\le(h_1,M)(h_3,M)\)，两活跃坐标同理损 \(V\widetilde R_1\widetilde R_3\)。
- 双零轴最多一活跃坐标，无 gcd 权。其 Fourier 一范损 \(V^{1/2}(1+\widetilde R_1+\widetilde R_3)\)。

乘回 Poisson 的 \(Y_1Y_2Y_3/M^3\)、相应完整核大小后再除 \(q\)，主两类逐 \(m,\tau\) 合为
\[
 O_\epsilon\!\left(N^\epsilon\left[(1+|\tau|)^{1/2}
            +(M^{3/2}/N^2)(1+|\tau|)^{3/2}\right]\right).
\]
各尾壳由真实权衰减收敛。log 平滑区间 Fourier 振幅
\(O_A(\min(1,|\tau|^{-1})(1+\kappa|\tau|)^{-A})\)，积分分别产生 \(\kappa^{-1/2}\)、\(\kappa^{-3/2}\)。加整个导体的 \(O(M/N)\) 模和原锐边界，得 §1。

## 4. 未闭范围与整数复放

更高导体 \(M>N^{31/20}\) 及低频带之外的本原互素剩余仍需带实际权的消去。参数公式略可优化到任何固定 \(\log_N Z<39/25\)（取 \(\kappa=N^{\log_N Z-8/5}\)），仍远低于未缩的 \(L_0\asymp N^3/H\)。本轮结果只扣上述真谱块，整个物理 Gram 仍有 \(H^2\) 缺口。

    python -E -s -B -X utf8 研究接手/二读/v145_triple_ramified_low_band.py

通过 80 个完整核、40 个零轴、546 个边界 \(n\) 相位、4 个完整周期能量、64 个整数区间分组，以及两档有理指数。

三页正式稿已两次编译并逐页检查。 [TeX](../../新论文成稿/04_自动序列的Goldbach问题II：陈氏定理（大论文）/研究记录/非交换反射窗口/ramified_low_frequency_shift_gram.tex) [PDF](../../新论文成稿/04_自动序列的Goldbach问题II：陈氏定理（大论文）/研究记录/非交换反射窗口/ramified_low_frequency_shift_gram.pdf)