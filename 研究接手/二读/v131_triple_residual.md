# v131 三自由腿的残余折频

2026-12-04 UTC。接续第 04 篇 v130。**高导体折频有一个精确的素数幂 Poisson 化简。每个对偶产品余类的 Gram 矩阵至多有两条有效频率（二幂至多四条）。** 低导体的一整个幂区间可直接由数字谱删去，适用全任意低位权。还有一个高导体字符反例，严格排除将残余高矩推广到三条任意系数。三条自由腿的高导体估计仍待证。 [v130 归约与普通有理模型](./v130_triple_balanced.md)

## 1. 格点旋转与低导体删减

固定素数 \(p=2\) 或 \(3\)，一般固定素数也相同。数字底可取固定 \(p\) 幂。沿用 \(P\asymp Z\)、\(D\mid P\)、\(Y=P/D\)，皆为该底的幂，并令 \(D\ge Y\)。系数 \(b_n\) 是 \(n=uabc\) 的三区间受限计数，含固定乘数 \(u\) 和平滑乘积切口。记 \(L\asymp Z/u=M_1M_2M_3\)。令 \(E_j(T)=D^{-1}\sum_{\ell<D}|T(j+\ell Y)|^2\)。

- 写 \(\alpha=s/P+\alpha_0\)、\(|\alpha_0|\le1/(2P)\)。格点 \(k\mapsto k+s\) 只置换商 \(j\) 纤维，任意实 \(\alpha\) 一致的全 \(j\) 矩等价于 \(\alpha_0\) 的矩。\(e(\alpha_0 n)\) 可吸收进平滑乘积权。普通模型按真实物理频率定义时也同样协变。逐 \(j\) 的界则要保留该置换。
- 取 \(Y=BC\)，其中 \(B,C\) 为数字底的幂。拆低 \(C\) 位和上面的 \(B\) 块，有
\[
 F_Y(t+Bs)
   =F_B(t)\frac1C P_C\bigl(-(t+Bs)/Y\bigr),\qquad
 \sum_{s<C}|F_Y(t+Bs)|^2=|F_B(t)|^2.
 \tag{1}
\]
第二式是精确 Parseval。若 \(f\) 两步 Gelfond 缺口为 \(\gamma_f>0\)，右边 \(\ll B^{-2\gamma_f}\)。结合总 \(\sum_k|T(k)|^2\ll PLZ^\epsilon\)，一个任意仿射商类 \(j\equiv t\bmod B\) 对原数字和贡献至多 \(O((Z/\sqrt u)B^{-\gamma_f}Z^\epsilon)\)，不限制物理低位掩码。对 \(\alpha\) 的格点旋转选 \(t=-s\bmod B\)，即可删去物理频率约分后导体 \(d\le P/B\) 的全部 \(p\) 幂频点，包括普通 \(d\le p\)。可取任一固定小幂 \(B\asymp Y^\delta\)，只须 \(\eta\) 在 \(u\ll Z^{5\eta}\) 中小于这项节省。

同一分解给一个比全 \(j\) 高矩更直接的充分接口。若扣除普通模型后，每个 \(t\bmod B\) 有
\[
 \sum_{s<C}E_{t+Bs}(T^{\rm rem})\ll C L Z^\epsilon ,
 \tag{2}
\]
则对 \(s\) 用 Cauchy–Schwarz，再用 \(\sum_t|F_B(t)|\ll B^{1/2-\kappa}\)，剩余数字和为 \(O((Z/\sqrt u)B^{-\kappa}Z^\epsilon)\)。将 \(T^{\rm rem}\) 在 \(P\) 格点逆变换为系数 \(b^{\rm rem}_n\) 后，(2) 左边精确等于
\[
 C\sum_{r\bmod P/B}
     \left|\sum_{n\equiv r(P/B)} b^{\rm rem}_n e(tn/P)\right|^2 .
 \tag{3}
\]
这只要求近全尺度固定 \(p\) 幂物理模的稀疏行方差。普通全频率 Parseval 只给所有 \(t\) 的平均，不能替代 (2)。

## 2. 三重 Poisson 与完整分子均方

对 \(d=p^a\)、\(a\ge2\)，原始分子 \(k\bmod d\)，设
\[
 T_d(k)=\sum_{x_1,x_2,x_3;\,(x_1x_2x_3,p)=1}
  W(x_1/M_1,x_2/M_2,x_3/M_3)\,e_d(k u x_1x_2x_3).
\]
这里 \(W\) 可包括 \(e(\alpha_0ux_1x_2x_3)\) 和乘积切口。以下正规化取 \(L=M_1M_2M_3\)。记
\[
 K_d(1,t)=\sum_{x\bmod d}^{*}e_d(x+t\bar x),\qquad
 C_d(m)=
 \sum_{\substack{h_1h_2h_3=-m\\(h_1h_2h_3,p)=1}}
              \widehat W(M_1h_1/d,M_2h_2/d,M_3h_3/d).
\]
三区间同时按模 \(d\) 作 Poisson，得严格等式
\[
 T_d(k)=\frac{L}{d^2}\sum_{m\in\mathbb Z}C_d(m)K_d(1,m\overline{uk}).
 \tag{4}
\]
核算完全和时，若任一 \(h_i\) 被 \(p\) 整除，提升相应 \(x_i\) 的最后一个 \(p\) 位就给 0。三个 \(h_i\) 都为单位时，先和 \(x_3\)，用 \(c_d(A)=d\,1_{d\mid A}-(d/p)\,1_{d/p\mid A}\)。第二项再提升 \(x_2\bmod d/p\) 给 0。第一项解出 \(x_2\) 后正是 \(dK_d(1,-h_1h_2h_3\overline{uk})\)。该证明包括 \(p=2\)。

乘法变换 \(\sum_{t}^{*}K_d(1,t)\chi(t)=G_d(\chi)^2\)，故此算子在单位群上的二范至多 \(d\)。令 \(H_i=d/M_i\)、\(H=d^3/L\)。将各 \(h_i\) 按大小分箱，然后对其产品归并，用 \(\tau_3(|m|)\ll_\epsilon |m|^\epsilon\) 和每个模 \(d\) 的余类至多 \(O(1+\operatorname{diam}/d)\) 项，给
\[
 \sum_{r\bmod d}\left|\sum_{m\equiv r(d)} C_d(m)\right|^2
 \ll_\epsilon H(1+H/d)Z^\epsilon.
\]
对 \(H_i<1\) 用 \(\widehat W\) 的快衰减补偿，因为 \(h_i\) 为非零单位。于是
\[
 \sum_{k\bmod d}^{*}|T_d(k)|^2
       \ll_\epsilon L d(1+d^2/L)Z^\epsilon .
 \tag{5}
\]
在整长三腿上，这使 \(d\le (LD)^{1/3}\)、\(d\le D\) 的整段 \(p\) 幂分母在相应商纤维 (折方除 \(D\)) 中至多给 \(O(LZ^\epsilon)\)。若 \(u=1\)、\(D\asymp Z^{2/3}\)，上界约为 \(Z^{5/9}\)。保留硬区间前可按 v130 平滑，过渡 \(Z^{-b}\) 时需在 Fourier 衰减与误差上另付可任意小的幂。式 (1) 对数位和的低导体删减覆盖更大的范围，(5) 则是独立的未加数位的均方。

## 3. 高导体余类上的 Gram

取 \(d=D Y'\)，其中 \(Y'\mid Y\)，\(D\ge Y'\)。令 \(k\equiv j_0\bmod Y'\) 为单位，记 \(t_0=\overline{u j_0}\bmod Y'\)。对任意单位 \(m,m'\)，写 \(m=r+D t\) 及 \(m'=r+D t'\)（后者只在 \(m'\equiv m\bmod D\) 时）。有
\[
 \frac1D\sum_{\substack{k\bmod d\\k\equiv j_0(Y')}}
       K_d(1,m\overline{u k})\overline{K_d(1,m'\overline{u k})}
 = d\,1_{m\equiv m'(D)}
   \sum_{x^2\equiv t_0r\ (Y')} e_{Y'}\bigl(x\bar r(t-t')\bigr).
 \tag{6}
\]
这是有限恒等式。把 \(\overline{u k}\) 换成同类 \(t_0+Y'v\) 后展开两个 \(K_d\)。对 \(v\bmod D\) 的平均强迫 \(m\bar x_1\equiv m'\bar x_2\bmod D\)，即 \(x_2=c x_1+D z\)，\(c=m'\bar m\bmod d\)。因 \(D^2\) 是 \(d\) 的倍数，只需一阶求逆：
\[
 m\bar x_1-m'\bar x_2
 \equiv D z\,m'(c x_1)^{-2}\pmod d.
\]
对 \(z\bmod Y'\) 的和强迫 \(x_1^2\equiv t_0m^2/m'\bmod Y'\)。将 \(x_1\) 从 \(Y'\) 提升到 \(d\) 的和又强迫 \(c\equiv1\bmod D\)。余下系数为 \(D Y'=d\) 及 (6) 的相位。每个模 \(D\) 余类所留的斜率为 \(x\bar r\)。单位平方根数对奇底至多二个，对二幂至多四个。

在格点 \(k=j+\ell Y\) 内取 \(j\ne0\)，写 \(p^v\Vert j\)，则 \(d=P/p^v\)、\(Y'=Y/p^v\)、\(j_0=j/p^v\)，完整适用 (6)。故原三自由腿在每个这样的 \(j\) 上有确切等式
\[
 E_j(T)=
 \frac{L^2}{d^3}
 \sum_{r\bmod D}^{*}\ \sum_{x^2\equiv t_0r\ (Y')}
       \left|\sum_{m\equiv r(D)} C_d(m)
            e_{Y'}\!\left(x\bar r\frac{m-r}{D}\right)\right|^2 .
 \tag{7}
\]
大模下三条对偶腿长度约 \(d/M_i\)，产品尺度 \(d^3/L\)。原来所求的自然 \(E_j\ll LZ^\epsilon\) 对应 (7) 的平方和 \(\ll (d^3/L)Z^\epsilon\)。这是对角量级。把两个对偶腿直接当 \(d_2\) 在模 \(d\) 的 AP 分布并逐第三腿取绝对值，仅有相对主项的小幂误差，达不到这个二范量级。普通有理峰包含在 (7) 的原函数内，不能把扣峰后的 \(T^{\rm rem}\) 直接写成右边同一组 \(C_d\)。

若要在对偶侧精确扣峰，可对 \(a=t_0+Y'z\) 先作模 \(D\) 的加性变换。单项 \(K_d(1,ma)\) 在频率 \(v\bmod D\) 的归一 Fourier 系数是
\[
 Y'\,1_{(v,p)=1}\,1_{m\equiv t_0v^2(Y')}
 e_d\bigl(x_0+t_0m\bar x_0\bigr),\qquad x_0\equiv m\bar v\bmod D .
 \tag{8}
\]
取任何单位提升 \(x_0\bmod d\) 都得同值。证明从 \(m\bar x\equiv v\bmod D\) 后和 \(x=x_0+D s\) 得出。用 (4)、(8) 算得整组三腿的向量后，可逐 \(v\) 扣同一变换下的已知 \(T^*\) 分量。对这个扣峰后向量取二范是精确的 \(E_j(T^{\rm rem})\)，无须假装限制 \(k\) 到次弧后仍保持 (6) 的正交。

### 只作第三腿 Poisson 的比值形式

只作一次 Poisson，还可以保留两个原自由腿。以分离权 \(A(x_1)B(x_2)\psi(x_3/M_3)\) 说明，记 \(\gamma_m=\sum_{ab=m}A(a)B(b)1_{(ab,p)=1}\)，并置
\[
 G_d(k)=\sum_m\gamma_m
      \sum_{h\equiv -u k m(d)}\widehat\psi(M_3h/d).
\]
精确地，
\[
 T_d(k)=M_3\left(G_d(k)-\frac1p
               \sum_{a=0}^{p-1}G_d(k+a\,d/p)\right).
 \tag{9}
\]
这是由第三腿的 \(c_d\) 两项展开，因为 \(m,u\) 是单位，满足 \(h\equiv-u k m\bmod d/p\) 的全部提升恰由 \(p\) 个 \(k\) 提升轮到。乘积平滑切口和 \(e(\alpha_0n)\) 可用光滑 Mellin 反演套分离权，也可令被变换的第三腿权依赖 \(m\)，这时 (9) 仍逐 \(m\) 成立。由于 \(d/p\) 仍是 \(Y'\) 的倍数，减平均保留同一个 \(j_0\) 商纤维。所需的另一个等价估计是，在固定 \(j_0\) 的高位提升间，扣去对应的 \(T^*/M_3\) 后，模 \(d\) 与模 \(d/p\) 的这些加权比值行数的差具有平方和 \(O(D L/M_3^2\cdot Z^\epsilon)\)。这里 \(m\) 长约 \(M_1M_2\)，\(h\) 长约 \(d/M_3\)，两者在 \(d\asymp Z\) 的平衡箱均约 \(Z^{2/3}\)。分母 \(m\) 有真实两因子形状，分子 \(h\) 保留第三腿 Fourier 相位。将 \(h\) 换成普通区间并放弃 \(p\) 个提升之间的减平均，会失去该等式中保留的消去。

## 4. 高导体整层反例与一个有条件系数定理

### 任意三腿系数的高矩反例

取 \(u=1\)、\(D\ge Z^{2/3+\delta_0}\)，仍用三条原尺度区间的非负平滑权，均有固定正密度内部。设 \(Y'=Y/p^v\)，\(p^v\asymp Y^\eta\)，其中 \(0<\eta<1/2-\sigma\) 固定。三条腿各乘相同原始字符 \(\overline\chi\bmod d=D Y'\)。这是对三条任意系数的检验。因为 \(D^2\) 为 \(d\) 的倍数，
\(\chi(1+D t)=e_{Y'}(\lambda t)\)，其中 \(\lambda\) 是单位，原始性保证该限制的最高 \(p\) 位非平凡。

令 \(B_r\) 为无字符时的物理行计数。对 \(j=p^v j_0\) 且 \(j_0\) 是单位，所有 \(r\equiv \lambda\bar j_0\bmod Y'\) 行上，字符与商加性相位精确抵消。又每条腿长度 \(\gg Y'\)，固定两腿后第三腿在每个规定的模 \(Y'\) 单位类内都有 \(\gg M_3/Y'\) 项，故 \(\sum_{r\equiv\lambda\bar j_0(Y')} B_r\gg Z/Y'\)。对行用 Cauchy–Schwarz 得 \(E_j\gg Z^2/(D Y')\asymp Z p^v\)。因此任意固定 \(\mathfrak p>1\) 有
\[
 \frac1Y\sum_{j<Y}(E_j/Z)^{\mathfrak p}
 \gg (p^v)^{\mathfrak p-1}.
\]
该字符权的普通 \(d_0\le R=Y^{1/2+\sigma}\) 有理零模全为 0。在模 \(\operatorname{lcm}(d,d_0)\) 的完全和里，固定另外两因子，只平均保持 \(x_1\bmod d_0\) 的提升。原始 \(\overline\chi\) 在这个核上非平凡，平均为 0。所以按 v130 的普通零模扣除后，反例仍成立。若低导体删阈值为 \(d\le P/Y^{\delta}\)，取 \(\eta<\delta\)，有 \(d=P/p^v>P/Y^\delta\)。这说明需要三自由腿的可用结构，同时也说明原始高矩失败可能集中于一个数字谱稀薄的商子群。反例本身没有给数字加权和的下界。

反例甚至可取正权的任意固定小扰动。令每条腿乘 \(1+\epsilon\Re(z_i\overline\chi)\)，其中 \(|z_i|=1\)、\(0<\epsilon<1\)。把每个 \(j\) 的扣模行向量视为 \(z_1,z_2,z_3\) 的函数，其三重 Fourier 系数 \(z_1z_2z_3\) 恰为上述字符峰向量的 \((\epsilon/2)^3\) 倍。对三相位 Haar 积分用向量 Hölder，再对 \(j\) 求和，所以存在选择使同一矩下界只损常数 \((\epsilon/2)^{6\mathfrak p}\)。这里扣模按各周期成分逐项线性计算，目标字符成分的零模确为零。逐点接近和正性足以在许多估计中保留大小，但本问题仍需要自由腿的平滑性。

### 整长腿独立符号时，任意低权可到 \(Z^{1-\delta}\)

固定前两腿和产品切口，假设其乘积区间的直径小于 \(D\)，第三腿乘独立 Rademacher 符号。三条腿使用完整原区间，权重可绝对有界。对任意实 \(\alpha\)，固定第三因子 \(c\) 时，单位乘法使 \(ab\mapsto uabc\bmod D\) 在乘积区间内单射。同一乘积的重数用 \(\tau_2\) 控制。把固定第三因子后每条物理行的数字指数和视为向量 \(V_c(\alpha)\)，则
\(\sum_c\|V_c(\alpha)\|_2^2\ll Z^{1+\epsilon}\)。
Hilbert 空间的 Rademacher 矩给 \(\mathbb E\|\sum_c\epsilon_c V_c(\alpha)\|_2^{2m}\ll_m Z^{m(1+\epsilon)}\)。用网格步长 \(Z^{-4}\)，向量的导数 \(\ll Z^{2+\epsilon}\)，选充分大的固定 \(m\) 后，可对任意 \(A>0\) 以 \(1-O_A(Z^{-A})\) 的概率取得所有 \(\alpha\) 上的 \(\|\sum_c\epsilon_c V_c(\alpha)\|_2\ll Z^{1/2+\epsilon}\)。然后对任意物理掩码直接乘 \(\sqrt D\)，在 \(D\le Z^{1-\delta}\) 保留幂节省。这是完整参数区的系数结构命题，三自由腿恒等式中没有这些符号。

## 5. 接回 Heath–Brown 的待证估计

目标仍是 v130 四阶恒等式留下的三自由腿、任意小乘数 \(u\ll Z^{5\eta}\)、真乘积切口和预留平滑损失。扣除普通有理模型后，任选下列一个通道足够：

- 证明高导体剩余的 \(E_j(T^{\rm rem})\) 有某个 \(\mathfrak p>1\) 的归一矩 \(\ll L^{\mathfrak p}Z^\epsilon\)，或弱到小于数字 Fourier 插值能吸收的幂。
- 给 (2) 统一的固定幂 \(B\asymp Y^\delta\) 方差界，允许小于 \(2\kappa\delta\) 的 \(Y\) 幂损失，再取 \(\eta\) 小以吸掉 \(\sqrt u\)。

两条路线都处理整个任意低权问题，且都可先减去 §1 的低导体仿射类。对三条自由腿，(7)–(8) 提供了逐格点目标。只有平均 \(\alpha\) 或把对偶各行的 \(d_2\) 主项单独扣除，不能推出以上两者。

## 6. 公开先例与冷核

- Liu–Shparlinski–Zhang 的深奇 \(p\) 幂 \(d_2\) 定理与短 Kloosterman 和最贴近 (4)。它对一个固定进程的相对主项有节省，本轮 (7) 要求对三个完整对偶腿、固定商纤维的平方和对角量级；二者的尺度已在 §3 分开。 [Liu–Shparlinski–Zhang 原文](https://arxiv.org/abs/1602.03583)
- Miao–Zhang 的新六阶、十二阶矩在固定奇基素数的深模给第六阶指数 \(103/83\)，其 §1.1 也是先分字符陪集。但其结果是全原始字符上 \(L(1/2,\chi)\) 的平均。由 \(n=r+D t\) 乘法分解出来的字符频率在固定 \(j\) 取 \(jr\bmod Y\)，随物理 \(r\) 变化；全字符平均没有给这个对角样本。 [Miao–Zhang Thm. 1.1 与 §1.1](https://arxiv.org/pdf/2611.24820#page=2)
- Matomäki–Radziwiłł–Tao 的长移位相关也要过三因子门槛。其 Proposition 3.4 控制连续短弧上的能量，(3) 要的是间隔 \(1/(P/B)\) 的稀疏格采样。各连续弧上界不能相加给该稀疏格所需的相对节省。 [Matomäki–Radziwiłł–Tao 原文](https://arxiv.org/pdf/1707.01315)

并行普通素数模型冷核已回根席。对 \(L_0=Dq\)、\(U\asymp1+X|\lambda|\)、\(T_0=U\log^3 X\)，明式公式移至 \(\Re s=-1/4\) 的整条竖线贡献 \(O(X^{-1/4}U^{1/2}\log X)\)，\(U\ll X^{1/2}\)。水平线可逐字符选择，不需同时避开所有字符的零；\(s=0\) 以函数方程和所用 \(7/8\) 零点间隙控住对数导数。CGL v2 Thm. 1.2 的细化在 \(\log(L_1T_0)/\log(L_0T_0)=47/50+o(1)\) 时四项均不超过 \(347/150+o(1)\)。主模型的 \(c_{Dq}(a+jq)\) 在 \((D,q)>1\) 或 \(\mu(q)=0\) 时全消；其余 \(qj+a\) 置换模 \(D\)，\(\sum |c_D|^2=D\varphi(D)\)。普通素数模型与原三自由腿的残余估计是不同输入。 [CGL Thm. 1.2](https://arxiv.org/pdf/2507.08296v2#page=3) [公开的 \(7/8\) 零点间隙](https://github.com/openai/math/tree/main/preprints/The-Quasi-Riemann-Hypothesis-September-30-2026)

有限回放从仓库根目录运行

    python -E -s -B -X utf8 研究接手/二读/v131_triple_residual.py

脚本已通过 207 组三因子完全和、173 组 Gram、1,012 个单项变换系数和 86 组单腿减平均。另核了二进与三进抽样的数字谱质量，以及原始字符峰的精确相位。
