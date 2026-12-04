# v139 \(g=r=1\) 的真双模平均与第三腿变换

2026-12-04 UTC。对两条真右素数腿的平衡盒，在 \(g=r=1\) 把单完成式 (9) 所需的共同时间系数从原物理和接回。扣除了所有互素真实模对的薄 \(m\) 族，以及整个自然 \(m\) 长度内双向交叉可除的项。第三腿的减平均精确变为变换后的一条 \(p\) 单位腿，给出了独立的三因子差式。中心四素数主体仍需带符号平均。 [v133 物理式](./v133_triple_physical.md) [v137 两次差分](./v137_triple_four_primes.md) [v138 单完成](./v138_triple_single_completion.md)

## 1. 从真实 \(d,\nu\) 接到双模 Gram

写 \(N=\sqrt K\)、\(H=L/Q\)、\(W=KH\)、\(V=K/H\)。取 \(K^{h_0}\le H\le K^{1/100}\)，其中 \(h_0>0\) 固定且足够小。四个右素因子都在固定相对宽度的 \(N\) 尺度，右系数是两条实际素数腿的乘积权，按 \(q\) 归并，点态 \(\ll_\epsilon K^\epsilon\)。支集可取两互离窗口并允许删去任意右模。相应的 Gram 本节只在 \(q,q'\) 互素的配对讨论。

保留 \(\theta_p(\nu)=1_{p\mid\nu}-1/p\)，\(n=d\nu\)，\(|d|\asymp H,|\nu|\asymp N\)。任意实数 \(\omega\) 放进 \(d\) 的相位。完成一条 \(N\) 尺度的左腿，取 \(i\ne0\)。在 \(g=r=1\) 唯一额外的 Möbius 因子来自 \(p\) 单位限制。因 \(Q\) 是深 \(p\) 幂，\(C\) 在每个分离项内可取与 \(q\) 无关的同一个普通 \(p\) 幂。将 \(q/K\) 与 \(b/N,i/N,d/H,\nu/N\) 做紧支尺度 Fourier 分离，通常的 \(N/\sqrt q\) 可并入 \(\beta_q\)。求和系数每项来自原光滑盒，模式代价可以绝对求和。

原条件 \((\nu,q)=1\) 可从共同时间权中撤去。每个 \(q\) 的两素因子 \(\ell\asymp N\)，在 Schwartz 核心窗内至多有 \(K^\epsilon\) 个 \(\nu\) 为 \(\ell\) 的倍数。当地 \(w=id\nu\) 被 \(\ell\) 整除，\(k_\ell(0)=-1/\sqrt\ell\)，故 \(H_q(w)=\sum_{(b,q)=1}\eta(b/N) k_q(Cw\bar b)\) 点态 \(\ll_\epsilon N^{1/2}K^\epsilon\)。对实际 \(i,d,q\) 求和，附加的原始标量误差 \(\ll_\epsilon N^{7/2}H K^\epsilon\)，乘回物理 \(M_3/K\) 后相对 \(M_3K\) 为 \(\ll_\epsilon H K^{-1/4+\epsilon}\)。长左腿的 \((b,q)=1\) 保在 \(H_q\)。在原来的 \((n,q)=1\) 分支，\(S(i,A;q)=S(1,iA;q)\) 对所有 \(i\) 成立，因为 \(A\) 为单位。

所以分离项的实际标量归约为
\[
 \mathcal S=\sum_w\lambda(w)\sum_{q}\beta_q H_q(w),\qquad
 \lambda(w)=\sum_{id\nu=w} A(i/N)D(d/H)e(\omega d)T(\nu/N)\theta_p(\nu).
 \tag{1}
\]
这里 \(i,d,\nu\) 非零，\(\lambda\) 与 \(q\) 无关，\(A,T\) 可取 Schwartz 权，靠足够多导数掌控尾段。约数界给 \(\|\lambda\|_2^2\ll_\epsilon WK^\epsilon\)。希望 \(\mathcal S\ll K^{2+\epsilon}\)，因而一个充分条件是共同时间 Gram 能量 \(\ll_\epsilon K^{3+\epsilon}/H\)。以下对子项的节省发生在该能量，尚不宣称整个能量已达到目标。

对互素 \(q,q'\)，设
\[
 F_q(z)=1_{(z,q)=1}\sum_{(b,q)=1}\eta(b/N)e_q(C\overline{zb}).
\]
从 \(H_q(w)=q^{-1/2}\sum_zF_q(z)e_q(zw)\) 得
\[
 \sum_w\Psi(w/W)H_q(w)\overline{H_{q'}(w)}
 =\frac{W}{\sqrt{qq'}}\sum_m
 \widehat\Psi(mW/(qq')) F_q(m\bar q')\,\overline{F_{q'}(-m\bar q)} .
 \tag{2}
\]
右侧只有 \((m,qq')=1\)。共轭内的负号在展开后使两个倒数相位都取正号。有限频率关系是 \(zq'-z'q=m\)，故第二个参数是 \(-m\bar q\)。

## 2. 完整真实模数配对的薄 \(m\) 子集

令 \(\mathcal M\subset\mathbb Z\setminus\{0\}\)。以实际 \(\beta_q\bar\beta_{q'}\) 加权后，(2) 的 \(\mathcal M\) 部分满足
\[
  \ll_{\epsilon,J} H K^{5/2+\epsilon}
       \sum_{m\in\mathcal M}(1+|m|/V)^{-J}. \tag{3}
\]
固定 \(q,m\) 且 \((m,q)=1\)，直接写
\[
 F_q(m\bar q')=\sum_{(b,q)=1}\eta(b/N)e_q(Cq'\overline{mb}).
\]
向全长 \(O(q)\) 的整数 \(q'\) 区间扩大。它在 \(q'\) 是加性 Fourier 和，各 \(b\) 互异模 \(q\)，故 \(\sum_{q'}|F_q(m\bar q')|^2\ll qN\)。对称地控制 \(F_{q'}(-m\bar q)\)。两次求和用 Cauchy–Schwarz，保持全部实际右模数配对，得 (3)。

例如固定 \(\delta>0\)，\(|m|\le K^{1/2-\delta}/H^2\) 的所有非零频，或 \(p^j\mid m\) 且 \(p^j\ge HK^{1/2+\delta}\) 的所有非零频，在 Gram 目标 \(K^3/H\) 前保留 \(K^{-\delta+\epsilon}\) 节省。证明允许任意总 Schwartz 质量同样小的频族。自然主频 \(|m|\asymp V\) 若全用 (3)，仍损失 \(H\sqrt K\)。

## 3. 完整自然 \(m\) 窗内的双交叉可除项

展开 (2) 的两个 \(F\)。只取 \(b\) 含某一 \(q'\) 素因子、且 \(b'\) 含某一 \(q\) 素因子的项。由于 \(b,b'\asymp N\)，每对 \(q,q'\) 只有固定有限个这样的倍数。其余单位条件照旧。这一层允许整个 \(|m|\asymp V\) 的主频窗，也包括所有真实互素右模配对。该段总贡献满足
\[
                    \ll_\epsilon K^{3+\epsilon}(H/N)^{1/4}.
 \tag{4}
\]
证明在固定 \(q,q',b,b'\) 下的 \(m\) 核为
\(e_q(U\bar m)e_{q'}(U'\bar m)\)，其中 \(U=Cq'\bar b\)、
\(U'=Cq\bar b'\) 都是相应单位。在 \(m\) 上依次作两次模差分，分别用同一个 \(q\) 的两素因子 \(s_1,s_2\)，步长 \(A_1=j_1s_1\)、\(A_2=j_2s_2\)。取 \(J_i\asymp V/s_i\) 个步长，限制到 \(A_i\le cV<q\)。尾部 Schwartz 窗可先截到 \(V K^{o(1)}\)，用 \(H\) 预留的固定幂。整数
\[
             \Delta=A_1 A_2(A_1-A_2)(A_1+A_2)
\]
非零，因为 \(A_1=A_2\) 的首个正公共倍数至少 \(q\)。在 \(\ell\mid q'\) 且 \(\ell\nmid\Delta\) 时，两次差分的局部相位是四个互异简单极点的有理式。它不是 Artin–Schreier 形式，任意加性 Fourier 扭转仍有 \(\sqrt\ell\) 完整界。坏点取 \(\ell\)。素数 \(2,3\) 可用平凡固定常数，真右素因子实际都趋于无穷。

在 \(q'\) 完成前仍保留 \(U,U'\) 对真实腿的依赖。完成后残余量 \(\ll_\epsilon K^\epsilon(\sqrt{q'}+V/\sqrt{q'})\sqrt{(q',\Delta)}\)。固定 \(q,A_1,A_2\)，\(\Delta\) 与 \(q'\) 无关，故 \(\sum_{q'\asymp K}\sqrt{(q',\Delta)}\ll_\epsilon K^{1+\epsilon}\)。两次差分后在 \(q'\) 上用 Jensen，时间核绝对行和
\[
          \ll_\epsilon K^{1+\epsilon}V
                    \bigl((N/V)^{1/2}+(N/V)^{1/4}\bigr).
\]
再乘 \(W/\sqrt{qq'}\asymp H\) 和外层 \(O(K)\) 个 \(q\)，即 (4)。两次差分和好坏导子的结构与 v137 一致，这里完成对象为秩一，相对 \(V\gg N\)，且两条剩余的 \(b,b'\) 都是有限个真倍数。相对 \(K^3/H\)，(4) 节省 \(H^{5/4}N^{-1/4}\ll K^{-9/80}\)，预留截断可报 \(K^{-1/10+\epsilon}\)。 [v137 差分细节](./v137_triple_four_primes.md) [Blomer–Pascadi 式 (5.18) 的有理相位 Weil 输入](https://arxiv.org/html/2607.24311v1#S5.EGx18)

如果只有一条 \(b\) 含对侧素因子，另一条仍有 \(N\) 个真实光滑项。直接套 (4) 会多付这个 \(N\)。无交叉可除的完整主体也不在 (4) 中。

## 4. 第三腿减平均的两层原样变换

令 \(q\) 为同一真右模，取单位 \(d\)（主窗 \(0<|d|\ll H\ll N\) 自动满足）。对于固定 \(m,i,d\)，从 \(\theta_p(\nu)=p^{-1}\sum_{a=1}^{p-1}e(a\nu/p)\) 作 \(\nu\) 的 Poisson，有精确等式
\[
 \sum_\nu T(\nu/N)\theta_p(\nu)e_q(mid\nu)
  =\frac{N}{p}\sum_{\substack{z\equiv-pmid\ (q)\\p\nmid z}}
                        \widehat T(Nz/(pq)). \tag{5}
\]
映射为 \(z=pqk-pmid-aq\)。在 \(m,i,d\) 都为模 \(q\) 单位时，\(m=-z\overline{pid}\pmod q\)。因此代入一腿 \(H_q\) 的精确 Fourier 展开，\(m\) 的倒数相变成 \(e_q(-pC\,id\,\overline{b z})\)。对 \(i\) 再作 Poisson，得到真实物理腿
\[
 \mathsf R_q(d)=
 \frac{N^2}{p\sqrt q}
 \sum_{\substack{(b,q)=1\\(z,pq)=1}}
    \eta(b/N)\widehat T(Nz/(pq))
   \left\{\sum_{\substack{k\in\mathbb Z\\bzk\equiv pCd\ (q)}}
                      \widehat A(Nk/q)-\frac{A(0)}{N}\right\}.
 \tag{6}
\]
花括号减项是归还 \(i=0\) 时的精确值。为了补入 \(i\ne0\) 的非单位，只在模 \(q\) 窗口内考虑 \(i\) 为某一真实右素数的非零倍数。原 rank-two 标量对这种频率的绝对误差与 §1 相同，每 \(q,d\) 至多 \(N^{3/2+\epsilon}\)。变换后的缺项则降到另一素数 \(a\asymp N\) 上的两变量逆乘积相位 \(e_a(C_1\overline{b z})\)。原 \(q\) 的另一个单位限制只删去 \(O(K^\epsilon)\) 个 \(b,z\)，\(p\) 单位条件可用固定模分解。将 \(b,z\) 模 \(a\) 同时完成，秩三 Kloosterman 界给 \(O_\epsilon(N K^\epsilon)\)，包括缺一条单位限制时 \(O_\epsilon(NK^\epsilon)\) 的删项。这个估计对正负 Schwartz 窗都成立，傅里叶一范受控。\(i\) 为整个 \(q\) 的非零倍数只在 Schwartz 尾。故 (6) 替代每 \(q,d\) 的真实标量，误差不超过 \(O_\epsilon(N^{3/2+\epsilon})\)。对真 \(q,d\) 求和后仍为相对 \(O_\epsilon(HK^{-1/4+\epsilon})\)。

(6) 的 \(b,z,k\) 都在绝对尺度 \(N\)。也可将 \(A(0)/N\) 改成 \(\varphi(q)^{-1}\sum_{(k,q)=1}\widehat A(Nk/q)\)。两者差 \(O_\epsilon(N^{-2+\epsilon})\)，按两素因子删去 \(O_\epsilon(K^\epsilon)\) 个低于 Fourier 截断的 \(k\) 得到，因此可并入上述误差。所需的是
\[
 \left|\sum_{d\asymp H}D(d/H)e(\omega d)
                         \sum_{q} \beta_q\,\mathsf R_q(d)\right|
                        \ll_\epsilon N^{4+\epsilon}
 \quad\text{一致于 }\omega.
 \tag{7}
\]
若把 (6) 的 \(N^2/(p\sqrt q)\asymp N\) 放入右权，真实三因子差式的目标是 \(N^{3+\epsilon}\)。模数是两条 \(N\) 尺度真素数腿之积 \(q\asymp N^2\)，项长 \(x\asymp N^3\)，余类整数 \(pCd\asymp N^3\)，保留的是 \(p\) 幂乘短位移的相干平均。这是一条可直接接回原和、且保留符号的量词设定。

## 5. 中心双模平均及现有输入的缺口

在 (2) 展开后，去掉薄 \(m\) 段和 (4) 的双交叉项。令
\[
 U_m(q,q')=\frac{K}{\sqrt{qq'}}
               \widehat\Psi(mW/(qq')),
 \qquad
 \mathcal A_m=\sum_{q,q'}^{(q,q')=1}
          \beta_q\bar\beta_{q'} U_m(q,q')
          \sum_{b,b'}\eta(b/N)\bar\eta(b'/N)
          e_q(Cq'\overline{mb})e_{q'}(C' q\overline{mb'}).
 \tag{8}
\]
这里 \(b,b'\) 保留各自原单位条件，\(C'=C\) 对单个分离项成立，允许明确分支常数。需要的是 \(\sum_{|m|\asymp V}\mathcal A_m\ll_\epsilon K^{3+\epsilon}/H^2\)，因为未归一化的 (2) 是 \(H\sum_m\mathcal A_m\)。例如平均每个 \(m\) 给 \(K^{2+\epsilon}/H\) 足够，§2 的固定 \(m\) 正交给 \(K^{5/2+\epsilon}\)。这里没有用 \(\alpha\) 或 \(d\) 的平均。

若所有交叉单位条件成立，可令 \(L_b=[b,b']\)，两次互反把 (8) 的两相位精确改为
\[
 e_{m L_b}\!\left(-C\frac{L_b}{b}q'\bar q
                 -C'\frac{L_b}{b'}q\bar q'\right)
 \cdot
 e\!\left(\frac{Cq'}{m q b}
                 +\frac{C' q}{m q' b'}\right). \tag{9}
\]
第二因子在 \(m\asymp V,b,b'\asymp N,C,C'\asymp N^3/H\) 上是固定尺度的实相位。共同模 \(mL_b\) 典型为 \(K^2/H\)，改变 \(b,b',m\) 即改变这个模。即使在其平方自由、两个分子共同互素的范围对模 \(mL_b\) 全部乘法特征用平方根界，仍只给每个 \((m,b,b')\) 约 \(K^2/\sqrt H\)，放回外和约 \(K^4/\sqrt H\)；故仅从这个完整乘法谱取绝对值不够。若只有一处交叉不可逆，(9) 本身不适用。当前可证的 (4) 确切卸掉的是两处同时退化的部分。

- Maynard III 的 Proposition 5.4 与 Corollary 5.5 确实处理三条光滑腿及余类上确界。其 \(Q_1^4Q_2^3+Q_1^3Q_2^4\ll x^2/(\log x)^C\) 约束在两侧各 \(Q_i\asymp x^{1/3}\) 时大小为 \(x^{7/3}\)。Sharma Theorem 1.1 的平方自由模范围为 \(x^{1/2+1/30-\epsilon}\)。两者均未达到 (6) 的真模 \(x^{2/3}\)。 [Maynard III Prop. 5.4、Cor. 5.5](https://arxiv.org/pdf/2006.08250#page=10) [Sharma Thm. 1.1](https://arxiv.org/pdf/2303.06087#page=2)
- Pascadi 的分式谱界最接近 (9) 的互反策略，但其 Cor. 4.8 的自变量为单逆元分式，模是一个变化的分母。这里同时有 \(q'/q\) 和 \(q/q'\)，共同外模 \(m[b,b']\) 及其外层的三个尺度求和都需要预算。Blomer–Pascadi 的固定模 Theorem 1.1 在两个区间输入给经典 Kloosterman 核节省。直接套在单完成的 \(i,\nu\) 两条长度 \(N\) 的腿后，尚需再付 \(N\) 个 \(b\)、\(H\) 个 \(d\)、\(K\) 个模，不能给 (7) 或 (8)。 [Pascadi Cor. 4.8](https://arxiv.org/pdf/2611.34917#page=43) [Blomer–Pascadi Thm. 1.1](https://arxiv.org/html/2607.24311v1#S1.Thmtheoremx1)

有限复算

    python -E -s -B -X utf8 研究接手/二读/v139_triple_signed_moduli.py

脚本独立核了 (5) 的平移、\(\nu\) 权对零频的作用、(6) 的符号和减项、(9) 互反、实际配对有限 Parseval 及两条严格子项的参数。已证范围是 (3)、(4) 和精确变换，\(2/3+\xi\) 的主余项仍待完成。

正式稿现为第 04 篇研究记录的四页 [TeX](../../新论文成稿/04_自动序列的Goldbach问题II：陈氏定理（大论文）/研究记录/非交换反射窗口/signed_modulus_pairs_three_factor_fold.tex) 和 [PDF](../../新论文成稿/04_自动序列的Goldbach问题II：陈氏定理（大论文）/研究记录/非交换反射窗口/signed_modulus_pairs_three_factor_fold.pdf)。该稿另列单完成 Gram 的边界。对角 \(q=q'\) 共 \(O_\epsilon(K^{5/2+\epsilon}H)\)。若 \(q=s a,q'=s a'\) 共享一个真素数，完成模为 \(s a a'\)，双模频长度 \(N/H\)。每个双模频先在共享 \(s\) 的频率余类上用 Parseval，含权相关至多 \(O(sN)\)，故逐模对 \(O(N^3)\)，所有共享素数对共 \(O_\epsilon(K^{3+\epsilon})\)，在这条单完成路线中仍多一个 \(H\)。