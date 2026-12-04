# v132 三自由腿比值行的主模型与非对角

2026-12-04 UTC。接续第 04 篇 v131 式 (9)，底取 2 或 3。**在全部四阶 Heath–Brown 残余三自由腿盒内，整数比值的主模型、整数对角、非零模碰撞的 Poisson 零频均已闭合。** 真实普通主模型的可扣分母区间已越过 v130 的 \(Y^{1/2+\sigma}\)。对非零频，Pascadi 新分式估计又给整个小分子族的幂节省。任意低权超过 \(2/3\) 仍需要中大分子的联合估计。 [v131 单腿比值恒等式](./v131_triple_residual.md) [v130 四阶归并](./v130_triple_balanced.md)

## 1. 有理模型保留物理纤维二范

令 \(P\asymp Z\) 为底幂，\(D\mid P\)，\(Y=P/D\)。沿用 v130 的 Fourier 归一，\(F_Y(j)\) 是高位数字谱，\(\sum_j|F_Y(j)|\ll Y^{1/2-\kappa}\)、\(\|F_Y\|_\infty\ll Y^{-\gamma_f}\)。任意低位权在物理谱上的 \(W_j(\ell)\) 满足 \(\sum_{\ell<D}|W_j(\ell)|^2\le1\)。

对每个既约 \(a/q\)、\(q\le R\)，允许模型值满足
\[
 |V_{a,q}(k)|\ll A\,Z^\epsilon q^{-1}
           (1+P\|\alpha+k/P-a/q\|)^{-C},\qquad C>1.
\]
**只要 \(R\le\sqrt P\,Y^\sigma\)、\(0\le\sigma<\kappa\)，全模型在任意低位权下仍有 \(A Y^{-c}\) 的数字预算。** 这里 \(Y\ge Z^{c_0}\)、\(\epsilon\) 取得充分小。模型的相位不受限制。

证明按 \(s=(q,D)\)、\(q/s=v\asymp U\) 分组。将每个物理中心近似到最近格点，再固定整数格偏移 \(t\)。之后所有常数均与 \(t\) 无关，最后用 \(\sum_t(1+|t|)^{-C}\)。投影到商 \(j/Y\) 后，原分母 \(q\) 变成既约分母 \(v\)，重数至多 \(s\)。

若 \(U\le Y^{1/2-\eta_1}\)、\(\eta_1=(\kappa-\sigma)/2\)，用 v130 的小分母大筛。拆底幂 \(C_0\asymp U^2\) 的低块和 \(Y/C_0\) 的高块。投影格点间隔 \(\gg U^{-2}\)，数字低块用大筛，高块用 Gelfond 界。每组总计 \(\ll A Z^\epsilon Y^{-2\eta_1\gamma_f}\)。

其余 \(U\) 中，一个商格 \(j\) 至多有 \(O(s(1+U^2/Y))\) 个中心，一个实际格点 \(k\) 至多有 \(O(1+s^2U^2/P)\) 个中心。因此物理纤维内模型的二范 \(\ll A Z^\epsilon(\sqrt s U)^{-1}\sqrt{(1+U^2/Y)(1+s^2U^2/P)}\)。与 \(W_j\) 作 Cauchy–Schwarz，再乘数字一范，给
\[
 \ll A Z^\epsilon Y^\sigma\big(Y^{1/2-\kappa}/U+Y^{-\kappa}\big).
\]
\(s\mid D\) 的成本对固定底只是对数，故结论成立。此命题越过物理平方根只针对有给定振幅与宽度的模型。下节给实际三腿上能精确移出的整批频率。

## 2. 浅整比值是精确模型

把最长自由腿取作第三腿 \(M_3\)，记 \(M=M_1M_2\)、\(L=M M_3\asymp Z/u\)。第三腿为 \(\psi(c/M_3)\)，真乘积切口和任意 \(\alpha\) 中的 \(O(1/P)\) 部分可经光滑 Mellin 反演吸收到三个腿权。固定 \(j\ne0\)，写 \(p^v\Vert j\)、\(d=P/p^v\)、\(Y'=Y/p^v\)、\(j_0=j/p^v\)，并置 \(N=d/M_3\)、\(s_0=u j_0\)。取 \(k\equiv j_0\bmod Y'\)，其中 \(k\) 是约分为 \(k/d\) 后的格点分子。定义
\[
 \gamma_m=\sum_{ab=m}A_1(a)A_2(b)1_{(ab,p)=1},\qquad
 w(A,B)=\sum_{\substack{g\ge1\\(g,p)=1}}\gamma_{Bg}\widehat\psi(Ag/N).
\]
这里 \(A/B=h/m\) 为既约整数比值，\(B>0\)、\(p\nmid AB\)。单腿 Poisson 为
\[
 G_d(k)=\sum_{\substack{A,B\\A+u k B\equiv0(d)}}w(A,B),\qquad
 T_d(k)=M_3\Delta_pG_d(k),\quad
 \Delta_pF(k)=F(k)-\frac1p\sum_{a=0}^{p-1}F(k+a d/p).
 \tag{1}
\]

假设 \(D\ge Z^{2/3+\delta}\) 且 \(0<\tau<\delta\)。取 \(B_0=M_3 Z^{-\tau}\)。在 \(|h|\ll N Z^b\) 内 \(b<\tau/4\)，自变量尾可任意次幂压低。若 \(B\le B_0\)，\(|A|\ll BN Z^b/M\)，则其它肢比值 \(h'/m'\) 与它即便只在模 \(d/p\) 重合，也有
\[
 d/p\mid B h'-A m',\qquad |Bh'-A m'|\ll B N Z^b<d/p.
\]
所以 \(h'/m'=A/B\)。对这一个比值，令 \(k_0=-A\overline{uB}\bmod d\)，它在 \(T_d\) 中的精确向量是
\[
 M_3w(A,B)
   \left(1_{k=k_0(d)}-\frac1p1_{k=k_0(d/p)}\right).
 \tag{2}
\]
不同浅比值的支持不交，且和高比值的支持不交。这里的支集断语在固定快衰减截断内精确，截断以外可在整体用任意次幂误差吸收。

令 \(b_0=uB\)，写 \(k_0/d=a/q-A/(uBd)\)，其中 \(a/q\) 既约、\(q=uB/(A,u)\)。于是 \(q/(q,u)=B\)，其它 \(p-1\) 个坐标的真实有理分母为 \(p q\)，同一连续偏移不变。向量的比值 \(1:-1/(p-1)\) 正是单位 Ramanujan 系数的比值。用 \(\tau_2(m)\) 及 \(\widehat\psi\) 衰减，
\[
  M_3|w(A,B)|\ll L Z^\epsilon B^{-1}
                (1+|A|M/(BN))^{-C},
 \qquad |A|M/(BN)\asymp Z|\beta| .
\]
故 (2) 可逐格用 §1 的模型估计直接扣除，幅度取 \(A\ll Z Z^\epsilon\)。在 v130 所有剩余盒中，\(M_1,M_2\ge Z^\lambda\)、\(\lambda>1/4\)，且 \(uM_1M_2M_3\asymp Z\)。于是 \(p uB_0\ll_p Z^{1-2\lambda-\tau}\)，有固定余量低于 \(\sqrt P\)。这一步无需假设普通零模已适用于大于较短腿的分母。对于逐腿 Poisson 确实适用的分母，(2) 与普通模型一致至任意次幂误差。在 \(B|ab\) 的两个腿上作模 \(pB\) Poisson，零频密度为 \((1-1/p)^2 B^{-2}\#\{x,y\bmod B:B\mid xy\}\)，第三腿积分及 \(\Delta_p\) 提供余下因子。

## 3. 整数对角与非零碰撞的零频

将浅比值从 (1) 扣掉。由于在模 \(d/p\) 都无混叠，非零行列式的项可用完全原始的 \(m,h\)，不需为约分后的分子分母再次插入互素条件。衡量剩余能量的自然比值尺度是
\[
 \mathcal N=\frac{D L}{M_3^2}=\frac{M N}{Y'} .
\]
乘回 \(M_3^2/D\) 正好是原 \(E_j\) 的自然尺度 \(L\)。

**整数对角。** \(\Delta_p\) 的核为 \(1_{d\mid AB'-A'B}-p^{-1}1_{d/p\mid AB'-A'B}\)，且 \(A+s_0B\equiv0\bmod Y'\)。\(AB'-A'B=0\) 时约分后是同一个 \(A/B\)，系数 \(1-1/p\)。由每个 \(B\) 的 Fourier 形状 \((M/B)(1+|A|M/(BN))^{-C}\) 和步长 \(Y'\) 的抽样，
\[
 \sum_{B>B_0}\sum_{\substack{A+s_0B\equiv0(Y')\\(A,B)=1}}
                 |w(A,B)|^2
 \ll Z^\epsilon\left(\frac{M^2}{B_0}
                         +\frac{M N}{Y'}\log Z\right).
\]
因 \(M_3\ge L^{1/3}\)、\(B_0/(L/D)\gg Z^{\delta-\tau}u^{2/3}\)，该项 \(\ll \mathcal N Z^\epsilon\)。条件用到最长腿和 \(D>Z^{2/3}\) 的固定余量，无需把残盒限成等长。

**非零模碰撞的 Poisson 零频。** 写 \(g=(m,m')\)、\(m=gb,m'=gb'\)，\((b,b')=1\)。写 \(h=Y'n-s_0m\)、\(h'=Y'n'-s_0m'\)。则模 \(d/p\) 的非零重合等价于
\[
 n b'-n'b=(D/p)t,\quad t\ne0,\qquad
 n\equiv(D/p)t\overline{b'}\pmod b .
 \tag{3}
\]
这里合并两个模的符号是 \(\vartheta_p(t)=1_{p\mid t}-1/p\)。沿 \(n\) 作 Poisson。用 \(x=(Y'n-s_0m)/m=(N/M)w\)，记 \(H_g=L/(gD)\)、\(T_g=M/(gM_3)\)，归一振幅恰为
\[
 \frac1b\widehat W_t(\nu/b)
   =\frac{gD}{L}e(-\nu s_0g/Y')\,
      \mathcal J\bigl(m/M,m'/M,\nu/H_g,t/T_g\bigr),
 \tag{4}
\]
其中
\[
 \mathcal J(x_1,x_2,\eta,\xi)
     =\int_{\mathbb R}\widehat\psi(x_1 w)
       \overline{\widehat\psi(x_2(w-\xi/(p x_1x_2)))}
       e(-\eta w)\,dw .
\]
对 \(x_i\asymp1\)，\(\mathcal J\) 在 \(\eta,\xi\) 快衰减，\(x_i\) 的固定阶导数同样。取 \(\nu=0\)，对 \(t\ne0\) 的 \(\vartheta_p(t)\) 分部求和，界 \(\ll_p gD/L\)，因为 \(t\) 权的 supremum 加全变差有常数界。对 \(b,b'\asymp M/g\) 和 \(g\) 求和，\(\gamma_m,\gamma_{m'}\) 用除数平凡界，得
\[
 \ll Z^\epsilon\sum_{g\le O(M)}\frac{gD}{L}(M/g)^2
 \ll \mathcal N Z^\epsilon .
\]
此零频消去在完整自由腿上成立，包含所有 gcd 层。没有把固定 \(j\) 换成平均频率。

## 4. 非零小分子确有幂节省

在 (4) 的 \(\nu\ne0,t\ne0\) 中，令 \(K=M/g\)。分式相位为
\[
 e_b\!\left(\frac Dp\,\nu t\,\overline{b'}\right).
 \tag{5}
\]
考虑完整族 \(0<|\nu t|\le K^{1/10}\)，以及 \(D/p\le K^{31/30}\) 的所有 \(g\) 层。对固定 \(g\)，此族 \(\ll (D M/M_3)g^{-1}K^{-1/120+o(1)} Z^\epsilon\)。证明在 \(\nu,t\) 二进块上把 \(\mathcal J\) 在两分母和两频率中作四维平滑 Fourier 展开。一范有常数界，远离 \(|\nu|\lesssim H_g, |t|\lesssim T_g\) 有任意次幂衰减。频率切口 \(|\nu t|\le K^{1/10}\) 只需放进乘积系数。于是各项是带固定整数乘子 \(\vartheta=D/p\) 的 Kloosterman 分式三线性和，分母与被逆元的变量长度 \(\asymp K\)，分子 \(a=|\nu t|\le A=K^{1/10}\)。使用 \(\|\gamma_{g b}\|_2\ll K^{1/2}Z^\epsilon\)，以及分子系数由除数函数控制从而二范 \(\ll A^{1/2}Z^\epsilon\)。符号 \(e(-\nu s_0g/Y')\) 只进入该系数，故界对所有 \(j_0\) 一致。

直接代入 Pascadi Cor. 4.8。取 Selberg 指数 \(7/64\)，括号乘上上述 \(A\) 后，忽略 \(K^{o(1)}\)，八项关于 \(K\) 的指数依次为
\[
 -\frac13,\ -\frac{47}{1920},\ -\frac1{60},\ -\frac7{480},
 -\frac{43}{2860},\ -\frac{49}{4740},\ -\frac{129}{7000},
 -\frac{49}{4440}.
\]
皆小于 \(-1/120\)。乘 (4) 的 \(gD/L\) 即得命题。在 \(D\ge Z^{2/3+\delta}\) 下，合格层的 \(K\) 本身是 \(Z\) 的固定正幂，和 \(g\) 的耗费仅对数。近等长盒 \(M_i\asymp Z^{1/3}\) 且 \(D\le Z^{2/3+1/100}\) 时，所有 \(g\le Z^{1/100}\) 都满足 \(D/p\le K^{31/30}\)（大 \(Z\)）。这是一个完整非零谱段。用同文 Thm. 1.1 逐乘积 \(\nu t\) 也有独立较弱版本：\(|\nu t|\le K^\omega\)、\(\omega<1/12\)、\(D K^\omega\ll K^{4/3}\) 时相对界为 \(K^{\omega-1/12+o(1)}\)。 [Pascadi Thm. 1.1 与 Cor. 4.8](https://arxiv.org/pdf/2611.34917#page=43)

## 5. 固定商类平均的再降维

v131 式 (2) 只要求每个固定低商类的平均。写 \(Y=B_* C_*\)，\(B_*,C_*\) 为底幂。对固定 \(j_*\bmod B_*\)、\(j_*\ne0\)，令 \(v=v_p(j_*)<v_p(B_*)\)。在这一类中 \(d,Y'\) 固定，且约分后的 \(j_0=j/p^v\) 遍历
\[
 j_{*,0}+(B_*/p^v)i,\qquad 0\le i<C_*.
\]
式 (4) 唯一依赖 \(j_0\) 的因子是 \(e(-\nu u j_0g/Y')\)。平均 \(i\) 后精确强制 \(C_*\mid\nu\)，因为 \(p\nmid ug\)。这一点对原非零行列式核成立，§2 的精确模型支集无异比值碰撞，故扣模后仍成立。

由 \(\psi\) 的紧支集，\(\mathcal J(x_1,x_2,\eta,\xi)\) 对 \(\eta\) 实际具有紧支集。这是两个膨胀的 \(\psi\) 频率支持的和，平移参数 \(\xi\) 只改变相位。故所余非零 \(\nu=C_*\nu'\) 满足
\[
 0<|\nu'|\ll H_g/C_*\asymp B_*/(g u).
\]
因此大于常数倍 \(B_*/u\) 的全部 gcd 层在每个固定非零商类的均方中只剩自然对角和零频。\(j\equiv0\bmod B_*\) 可用 v131 的数字谱质量直接删掉。对任意 \(\alpha\) 只需随格点旋转移动该一个商类；这不是对全部物理目标的平均。

当 \(u\gg B_*\) 时，此块平均的残余均方达到 \(C_*L Z^\epsilon\)。接回原数字和时仍有 \(Z/\sqrt u\) 的预因子，而逐 \(u\) 的 Heath–Brown 预算是 \(Z/u\)。这个 \(u\) 子情形只给已闭合的行方差，尚不能用 \(B_*^{-\kappa}\) 成为逐 \(u\) 的相对幂节省。小 \(u\) 情形的剩余分式乘子变成 \(P/(p B_*)\)，分子是 \(\nu't\)。在主长度上两者的乘积仍接近 \(K^2\)，§4 的小分子谱估计不能直接控制这段。

## 6. 唯一剩下的带符号量

设 \(\mathcal R_j\) 为 (3)–(5) 里未控制的非零 \(\nu\) 部分，裁掉 §4 小分子族。高导体剩余满足
\[
 E_j^{\rm res}\ \ll\ L Z^\epsilon+\frac{M_3^2}{D}|\mathcal R_j|.
\]
充分条件是某个固定 \(r>1\) 的 \(\frac1Y\sum_j|\mathcal R_j/\mathcal N|^r\ll Z^\epsilon\)，或 v131 的分组首矩变体。再接数字谱插值就可回到 \(Z/u\) 的目标。在典型平衡盒、\(g=1\)、\(d\asymp Z\) 中，两频范围约为 \(L/D\) 和 \(M/M_3\)，其乘积接近 \(M\)，故属于 §4 未覆盖区。即使把其中一个通常的完整 Kloosterman 和按平方根估计，并设想能无成本处分母权，整个非零频的量级仍约 \(M^{3/2}(M/M_3)\)，与自然界 \(D M/M_3\) 相差 \(M^{3/2}/D\)。还需对双频或原始自由腿结构作联合消去。

对文献的对应核查如下。

- Bettin–Chandee Cor. 1 的固定非零整数行列式已含同类逆元相位。此处 \(t\) 还有 \(p\)-减平均和固定商采样。逐固定行列式应用其定理不能给 (5) 主长度上的联合余额。Wright 的固定因子改进对应分母带固定因子；(5) 中 \(p\) 幂 \(D/p\) 处于分子。 [Bettin–Chandee Cor. 1](https://arxiv.org/pdf/1502.00769#page=4) [Wright Thm. 2.1](https://arxiv.org/pdf/2604.25177v2#page=4)
- Liu–Shparlinski–Zhang 在奇 \(p\) 幂处理普通短 Kloosterman 和及其应用；(5) 改变的是变量分母 \(b\)，且 \(p\nmid b\)。本轮两个底都用同一分式估计和完全有限代数。 [Liu–Shparlinski–Zhang Cor. 1.3](https://arxiv.org/pdf/1602.03583#page=3)
- Walsh v2 给固定移位的 \(d_k,d_l\) 主项渐近，误差常数依赖移位，节省为对数。这里需要的是近全尺度素数幂格点、三区间限制及归一剩余矩。固定移位渐近和对所有物理频率的平均均不能替代该输入。 [Walsh Thm. 1.1](https://arxiv.org/pdf/2610.40439v2#page=2)

本轮没有找到真三自由腿越过新投影后能推翻所需残余矩的反例。也没有改写成任意三条系数的结论。

有限复算

    python -E -s -B -X utf8 研究接手/二读/v132_triple_ratio.py

脚本核对确切的浅比值投影、整数对角和非零碰撞核、Poisson 行同余、固定商类相位筛除、有理模型占用及 Pascadi 归一后的八个有理指数。
