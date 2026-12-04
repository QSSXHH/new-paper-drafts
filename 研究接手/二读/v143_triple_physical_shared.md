# 第 04 篇的物理位移二范与全共享素因子族

2026-12-04，Europe/London。继续第 04 篇平衡 \(g=r=1\) 的真实两素数右模。用 [v139 的实际第三腿](v139_triple_signed_moduli.md) 双 Poisson，把 Cauchy 从乘积时间 \(w=i d\nu\) 移到真实位移 \(d\)。这使**完整共享素因子族**满足物理二范预算。先前 [v140](v140_triple_shared_prime.md)、[v141](v141_triple_shared_mellin.md) 在另一个 Gram 上留下的谱块总和仍待证明。

## 1. 真实单模位移

令 \(N=\sqrt K\)，\(K^{h_0}\le H\le K^{1/100}\)，\(q\asymp N^2\) 是两相异素数之积，两素数皆 \(\asymp N\)。设 \(p=2\) 或 \(3\)，\(C\asymp N^3/H\) 是固定整数 \(p\) 幂，\(d\ne0\) 在 \(|d|\ll H\)；原 \(e(\omega d)\) 的 \(\omega\) 任意。记 \(a_d=p C d\)。取固定光滑权，\(\eta(b/N)\) 支撑在 \(b\asymp N\)，\(A(i/N),T(\nu/N)\) 允许 Schwartz 衰减，\(D(d/H)\) 紧支。右权为实际 \(\beta_q\ll_\epsilon N^\epsilon\)，允许限制右模子族。

以 \(H_q(w)=\sum_{(b,q)=1}\eta(b/N)q^{-1/2}S(1,Cw\bar b;q)\) 表示 v139 的单完成函数，保留 \(i\ne0,\nu\ne0\) 和实际第三腿权 \(\theta_p(\nu)=1_{p\mid\nu}-1/p\)。固定 \(q,d\) 的真实零件为
\[
 R_q(d)=\sum_{i,\nu\ne0}A(i/N)T(\nu/N)\theta_p(\nu)H_q(i d\nu).
\]
如原分支有 \((i,q)=(\nu,q)=1\)，从中删、补两类非单位的代价均为 \(O_\epsilon(N^{3/2+\epsilon})\) 每 \(q,d\)。理由是非零非单位 \(i\) 或 \(\nu\) 在一个右素数的倍数列上，光滑权总质量 \(O(1)\)，另一个变量质量 \(O(N)\)。在该素数局部，归一 Kloosterman 的值是 \(-1/\sqrt{\ell}\)，另一局部用 Weil，于是 \(H_q\ll N^{1/2}\)。若 \(T(0)\ne0\)，给 \(\nu\) 补零点在物理侧只产生 \(O(N)\) 因为 \(H_q(0)\ll1\)。给 \(i\) 补零点可同样并入误差，或在 Poisson 后单独减去。

## 2. 双 Poisson 的中心三乘积差

先令 \(i\) 为单位。用 \(q^{-1/2}\sum_{k\bmod q} F_q(k)e_q(kid\nu)\)，以及
\[
 \sum_\nu T(\nu/N)\theta_p(\nu)e_q(kid\nu)
  =\frac Np\sum_{\substack{z\equiv-pkid\ (q)\\p\nmid z}}
                          \widehat T(Nz/(p q)),
\]
代回 \(F_q(k)\)。由于 \(k=-z\overline{p i d}\pmod q\)，指数精确变为 \(e_q(-pC i d\overline{b z})\)。\(p\nmid z\) 保留；\(z\) 在模 \(q\) 为单位。

对 \(i\) 再作 Poisson，补入零点造成明确的 \(A(0)\) 减项。补入其他非单位 \(i\) 时，若一条右素数 \(\ell\mid i\) 且 \(q\nmid i\)，\(z\) 的相位降到另一条素数模。按 \(p\) 固定分支，并完成尺度 \(N\) 的光滑 \(z\) 和，逐 \(b\) 用经典 Weil \(O(\sqrt N)\)；额外单位切口每分支删 \(O(1)\) 的光滑质量。非零 \(q\mid i\) 只在 Schwartz 尾。这给逐 \(q,d\) 的 \(O_\epsilon(N^{3/2+\epsilon})\) 总误差。全文没有把真正的排他单位限制移除到不可控处。

令
\[
 W_q(b,z,k)=\eta(b/N)\widehat T(Nz/(pq))\widehat A(Nk/q)1_{p\nmid z},
\]
其中 \(z,k\) 可为负整数。对模 \(q\) 的单位 \(r\) 定义精确中心差
\[
 \Delta_q(r)=
 \sum_{bzk\equiv r\ (q)} W_q(b,z,k)
   -\frac{1}{\varphi(q)}\sum_{(bzk,q)=1} W_q(b,z,k).                         \tag{1}
\]
Poisson 得
\[
 R_q(d)=\frac{N^2}{p\sqrt q}\Delta_q(a_d)+O_\epsilon(N^{3/2+\epsilon}).        \tag{2}
\]
式 (2) 从原 Poisson 减项 \(A(0)/N\) 改用显式 \(\varphi(q)^{-1}\sum_{(k,q)=1}\widehat A(Nk/q)\)。对全体 \(k\) 作 Poisson，质量 \(=(q/N)A(0)+O_B(N^{-B})\)。两素因子的倍数各除去 \(O(1)\) 的 Schwartz 质量，\(q/\varphi(q)=1+O(1/N)\)，故两减项只差 \(O(N^{-2})\)，放回 (2) 代价 \(O(N)\)。

**逐模上界。** 在 \(z,k\) 的两段 dyadic Schwartz 壳内，\(t=bzk\) 绝对值 \(\ll N^3\) 乘壳尺度。在指定单位余类内按模 \(q\) 间隔计数，再按每个非零整 \(t\) 的 \(\tau_3(|t|)\) 计数，符号只多固定常数。任意阶衰减吸收壳尺度。均值由三腿的绝对质量 \(\ll N^3\) 与 \(1/\varphi(q)\ll N^{-2}\) 控制。故
\[
                        |\Delta_q(a_d)|\ll_\epsilon N^{1+\epsilon}.        \tag{3}
\]
保留实际 \(C,D,\theta_p\) 和 \(\beta_q\)。式 (1) 在单位余类上严格零均值。

## 3. 全共享右模的物理二范

令 \(\gamma_q=N\beta_q/(p\sqrt q)\)，则物理标量
\[
 {\cal S}=N\sum_{d\ne0}D(d/H)e(\omega d)\sum_q\gamma_q\Delta_q(a_d)
              +O_\epsilon(N^{7/2+\epsilon}H).
\]
对真正的 \(d\) 用 Cauchy，目标 \(|{\cal S}|\ll_\epsilon N^{4+\epsilon}\) 所需的一条充分二范为
\[
 \Sigma=\sum_{d\ne0}|D(d/H)|\,\left|\sum_q\gamma_q\Delta_q(a_d)\right|^2
                 \ll_\epsilon N^{6+\epsilon}/H.                            \tag{4}
\]
外因子是 \(N^2\sum_d|D(d/H)|\ll N^2H\)。这里无需平均或限制 \(\omega\)。

对角有 \(O(N^2)\) 对，共享一条右素数的不同模有 \(O(N^3)\) 个有序对。由 (3)，整个共享族以及对角加入 (4) 的绝对贡献为
\[
                        O_\epsilon(N^{5+\epsilon}H).                        \tag{5}
\]
相对目标 \(N^6/H\) 的比率为 \(H^2/N\le K^{-12/25}\)。因此走这条物理二范路径时，原来单完成长时间 Gram 的全共享族已经可以扣去，且没有牺牲真实第三腿、位移相位或右模权。此转移不估计 v140 式 (6) 在旧 Gram 下的同一代数项。

在中心差层还可写一般高公因子界。设 \(\Delta_q\) 已给定为 (1)，\(q\asymp N^2\) 可取任意模且 \(r=a_d\) 为单位。逐模 (3) 仍成立，允许 \(q/\varphi(q)\ll_\epsilon N^\epsilon\)。\((q,q')\ge G\) 的有序对至多 \(O(N^4/G)\)。所以这整个高公因子族在物理二范中至多 \(O_\epsilon(HN^{6+\epsilon}/G)\)。若 \(G\ge H^2 N^\delta\)，对 (4) 有 \(N^{-\delta}\) 节省。任意模从原标量转到 (1) 时还需各自的非单位控制。

## 4. 真短商子族与互素剩余量

在 (1) 的真实碰撞 \(t=bzk\equiv a_d\pmod q\) 里写 \(t=a_d+qj\)。对 \(0\le |j|\le J\)，每个 \(q,d\) 的计数 \(\ll_\epsilon (1+J)N^\epsilon\)。若也匹配减项，在均值里限制同一物理区间 \(|t-a_d|\le q J\)，该区间的绝对三因子质量 \(\ll_\epsilon(1+qJ)N^\epsilon\)，除以 \(\varphi(q)\) 同样 \(\ll_\epsilon(1+J)N^\epsilon\)。所以可以在**原线性标量**中剔除这整条短商带，代价 \(O_\epsilon(N^{3+\epsilon}H(1+J))\)，取 \(J\le N^{1-\delta}/H\) 时相对 \(N^4\) 有 \(N^{-\delta+\epsilon}\) 节省。包括精确物理碰撞 \(t=a_d\) 的轴，\((bzk,q)=1\) 自动成立。

剩余的是在 (4) 中互素 \(q,q'\) 的中心差相关，带实际 \(\gamma\) 及同一真实 \(a_d=p C d\)。不归一化的 \(R_q\) 记法等价于
\[
 \sum_d |D(d/H)|\sum_{(q,q')=1}
       \beta_q\overline{\beta_{q'}} R_q(d)\overline{R_{q'}(d)}
              \ll_\epsilon N^{8+\epsilon}/H.
\]
绝对值计数只给 \(O_\epsilon(N^{8+\epsilon}H)\)，尚差 \(H^2\)。这与旧 Gram 的中心互素短双模频和是同一物理标量的不同充分输入。两个上界不可拼接。Maynard 的三自由腿结果对该实际双素数模 \(q_1,q_2\asymp N\) 要求 \(q_1^4q_2^3+q_1^3q_2^4\ll x^2/(\log x)^A\)，而 \(x\asymp N^3\) 时左边为 \(N^7\)。Sharma 的平方自由模水平也低于这里的 \(x^{2/3}\)。因此现存 2/3 门槛尚未提高。 [Maynard III，Prop. 5.4、Cor. 5.5](https://arxiv.org/pdf/2006.08250#page=10) [Sharma，Theorem 1.1](https://arxiv.org/pdf/2303.06087#page=2)

## 5. 复算

    python -E -s -B -X utf8 研究接手/二读/v143_triple_physical_shared.py

有限核算检验原 \(p\) 符号和非单位切口的有限 Poisson 对应、完整中心差、真短商带及共享/互素 Gram 分拆。指数全用有理数计算。

复算通过 540 个 p 符号投影、273 个单位反演、23,184 个零频减项、120 个中心乘积计数、480 个真短商计数、100 个模对分类以及 22 个有理相位 Cauchy 核查。三页正式记录已两次编译并逐页检查。 [TeX](../../新论文成稿/04_自动序列的Goldbach问题II：陈氏定理（大论文）/研究记录/非交换反射窗口/physical_shift_gram_shared_pairs.tex) [PDF](../../新论文成稿/04_自动序列的Goldbach问题II：陈氏定理（大论文）/研究记录/非交换反射窗口/physical_shift_gram_shared_pairs.pdf)