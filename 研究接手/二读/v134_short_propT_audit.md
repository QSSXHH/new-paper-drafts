# 第 13 篇 Q3′ 的短窗强筛接口

2026-12-04 03:49 UTC。独立核第 04 篇 v2.0.2 的 Proposition T、T₍wf₎、Theorem 8.5 和第 13 篇 v1.0.2 的两轨接口。范围是第 13 篇 (b) 的共振数字和两轨。以下把原稿的筛外因子 \(D_{\rm out}\) 和筛内因子 \(D_{\rm in}\) 保留，\(D_s\) 表示两者相乘的全筛水平。

## 1. 结论和参数

令 \(X=N\)，\(K=K(N)\)，\(H=q^h\asymp X^{1-6\varepsilon}\)，\(\varepsilon=\delta/100\)。对两个数字和相位写
\[
G_a(n)=f_{\theta_1}(n)\overline{f_{\theta_2}(n+a)},
\qquad a=h_N=q^K-1-N .
\]
假定 \(N\) 的低 \(h\) 位满足原 [Part IV](../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.0.2.tex) 的混合条件在这一段上的限制。具体地，低段内所有起点与长度至少为 \(\eta^2 K\) 的窗口含至少 \(\eta\) 比例的混合位，\(\eta>0\) 取足够小的固定常数。高于 \(h\) 的位任意。

在原固定余类和原良分解筛权下，对每个固定的该筛权 \(\lambda(d)\)，以下两类带高位权的和均有 \(O(X^{1-c})\) 的节省，\(c>0\) 可以很小。

- 素数项 \(\sum_d\lambda(d)\sum_{p<X,\;p\equiv N\ (d),\;p\equiv c^\circ\ (q)}G_a(p)w(\lfloor p/H\rfloor)\)，使用 \((D_s,Y_0)\)-可分解筛权，\(D_s=X^{1/2-\delta}\)、\(Y_0=X^{1/3-\delta}\)。
- 切换项在 \(\mathcal R_2,\mathcal R_2'\) 上的同类和，使用 \((D_s,1)\)-可分解筛权，\(D_s=X^{1/2-2\delta}\)。

常数对任意 \(|w|\le1\) 一致。若 \(A_j\) 是第 \(j\) 个 \(H\)-区间内的相应加筛和，取 \(w(j)\) 为 \(A_j\) 的共轭相位便得 \(\sum_j|A_j|\ll X^{1-c}\)。每个 \(j\) 内使用同一个原筛权 \(\lambda\)。下面的证明也适用截断的 \(H\)-周期低相位乘任意高位权。反射时交换 \(\theta_1,\theta_2\)，常数在固定有限族频率内统一。该式可直接满足 IV 的 \((L^N_a),(L^N_b)\)；LC 与陈氏筛正主项沿用原稿。

更深的固定尺度也适用。对任意固定 \(0<\xi<\delta\)，可取 \(H\asymp X^{1-\delta+\xi}\)，把证明所用的内部小参数取 \(\varepsilon\ll\min(\xi,\delta)\)，并把第 3 节的 Type I 切线改为 \(L\ge X^{1/2-\xi/2}\)。

## 2. Type II 在第一次差分消掉高位权

设 \(\lambda_T\) 是 Proposition T 自然截顶的位数。若 \(q^{\lambda_T}\le H\)，每个 \(q^{\lambda_T}\)-格片都包含在某个 \(H\)-格片中。第一次 vdC 中考察 \(u=\alpha n+\beta\)、\(u'=u+\alpha r_0\)。原来的 (T3) 已丢掉
\[
\left\lfloor u/q^{\lambda_T}\right\rfloor
 \ne \left\lfloor u'/q^{\lambda_T}\right\rfloor
\]
的点。其余点同在一个 \(H\)-格片，故 \(w(\lfloor u'/H\rfloor)\overline{w(\lfloor u/H\rfloor)}=1\)。严格而言先取 \(|w(j)|=1\)。因为最终是关于 \(w\) 的线性和，可以通过逐坐标取极值或凸分解处理 \(|w|\le1\)。在 \(\gamma\) 轨的共轭对同样操作，合并的例外集已包含在原两轨四个 (T3) 例外集内。第一次差分以后只见原来的截断数字相位。全部 digit removal、联合 discrepancy、\(V_q/W_q\)、last floor 以及 Gowers 展开依旧用原来完整的长度 \(A,B\)。

这也给 \(H\)-周期低相位的情形。对 \(\lambda_T\le h\)，周期相位各轨在同一个 \(q^{\lambda_T}\)-格片内的共轭比值等于 \(\lambda_T\) 位截断的比值。遇到第二轨外加 \(a\bmod H\) 时，保留原第二轨 (T3) 例外即可。做 Perron 分离后把 \(w(j)\) 任意单位延拓到所有 \(j\ge0\)，原来盒外的整数仍可代入。

**实际斜率余量。** 第 04 篇 §8.5(a)、(b) 在 \(x=AB\le X^{1+o(1)}\) 的各大盒中取
\[
 D_{\rm out}=\min(Ax^{-2\varepsilon},D_s),\qquad
 D_{\rm in}=D_s/D_{\rm out},\qquad A\ll X^{1/2}.
\]
交换内外时较小者做内层，所以 \(D_i^2D_o\le D_{\rm in}^2D_{\rm out}\)。Cauchy 后的公模
\(\mathfrak m=g m_o e e'=m_o \operatorname{lcm}(m_i,m_i')\)
满足 \(\mathfrak m\ll D_i^2D_o\)。分两类。

- \(D_{\rm out}=A x^{-2\varepsilon}\) 时，\(A\mathfrak m\ll D_s^2 x^{2\varepsilon}\)。指数至多为 \(1-2\delta+2\varepsilon\) 和 \(1-4\delta+2\varepsilon\)。
- \(D_{\rm out}=D_s\) 时，\(D_{\rm in}=1\)，\(A\mathfrak m\ll A D_s\)。指数至多为 \(1-\delta\) 和 \(1-2\delta\)。对于现有 \(\mathcal R_2,\mathcal R_2'\) 还可用 \(A\ll X^{1/2-1/(2v)}\) 或 \(X^{1/3}\)。

小外因子转用普通 Proposition T，\(Ad\ll X^{1/2+6\varepsilon+o(1)}\)。自然窗口的截顶满足 \(q^{\lambda_T}\ll A\mathfrak m q^\mu\) 或 \(Ad\,q^\mu\)，且 \(q^\mu\le x^{\varepsilon/400}\) 由 \(C_0=\lceil400/\varepsilon\rceil\) 和参考长度至多 \(x\) 得到。各支都有固定余量 \(q^{\lambda_T}<H\)。因此可以在原长变量上保留 Proposition T 的节省，无须用 \(w\) 的 Fourier 一范。

## 3. Type I 调换临界盒后逐 \(H\)-格片做 A1

第 04 篇 §8.5(a) 中，光滑长因子 \(L\ge X^{\vartheta_A+3\varepsilon}\) 原先全部走 Type I，其中 \(\vartheta_A=1/2-\delta\)。它调用的 A1 模数为 \(Q=qmd\)，\(m\ll X/L\)、\(d\le X^{\vartheta_A}\)。原切线只保证 \(Q\ll X^{1-3\varepsilon}\)，超出 \(H=X^{1-6\varepsilon}\)。

把切线提高到 \(L\ge X^{\vartheta_A+9\varepsilon}\)。仍留在 Type I 的盒满足 \(Q\ll X^{1-9\varepsilon}\le H^{1-2\varepsilon}\)。介于原切线和新切线的盒中取 \(a\) 为这个光滑因子，\(A\asymp L<X^{1/2}\)。此时 \(D_{\rm out}=D_s,D_{\rm in}=1\)，\(A\ge Y_0\)，且 \(D_s\ll Ax^{-2\varepsilon}\)。原良分解 Type II 条件成立。没有新的长光滑因子、所有因子低于 \(\tau_0\) 时，仍照原分组贪心。存在介于 \(\tau_0\) 与新切线的因子时可直接取该因子；新切线严格低于 \(1/2\)。

Type I 所用的 A1 界在原 \(G_a\) 的每个 \(H\)-格片上按如下方式取得。写 \(n=jH+v\)、\(a=H\lfloor a/H\rfloor+a_0\)，\(0\le v,a_0<H\)，\(c(v)=1_{v+a_0\ge H}\)。由数字和的精确拆分
\[
G_a(jH+v)w(j)=f_{\theta_1}(v)\overline{f_{\theta_2}((v+a_0)\bmod H)}
\cdot w(j) f_{\theta_1}(j)\overline{f_{\theta_2}(j+\lfloor a/H\rfloor+c(v))}.
\]
对同一 \(j\) 和同一 \(c(v)\)，后半是常数。前半与 \(G_{a_0}(v)\) 只差又一常数。每个 \(j\) 的两段平移到 \([0,H)\)，物理剩余类变成 \(a'\bmod Q\)；原 A1 已允许对此剩余类和区间端点取最大。因此
\[
\sum_{Q\le X^{1-9\varepsilon}}
   E_{W G_a}(Q;O(X))
 \ll (1+X/H)\sum_{Q\le H^{1-2\varepsilon}} E_{G_{a_0}}(Q;H)
 \ll XH^{-c_1}.
\]
这一步适用任意 \(a\)，无需死窗秩一近似。IV 的 A1res 在尺度 \(H\) 的证明使用 \(a_0\bmod H\) 的低窗口，其反射目标是 \(N\bmod H\)。小模数用 \([\lfloor h/8\rfloor,\lfloor h/8\rfloor+\lfloor h/4\rfloor)\)，大模数用 Proposition 22.14 在 \(Q\le H^{1-2\varepsilon}\) 的截顶。这些窗的长度和起点是固定小正幂倍 \(h\)，由低段混合条件保证所需 \(U^k\) 衰减。

更深尺度 \(H\asymp X^{1-\delta+\xi}\) 时，\(L\ge X^{1/2-\xi/2}\) 给 \(Q\ll X^{1-\delta+\xi/2}\le H^{1-\xi/4}\)，转出的光滑因子仍小于 \(X^{1/2}\)。Type II 饱和分支的截顶不超过 \(X^{1-\delta+\varepsilon/400+o(1)}\)，保持固定余量。低段中要求混合的窗口余量仍为固定参数。

## 4. 失败例和结论范围

1. **周期恰使低位 (T3) 成为恒等式，但高位权仍可翻转。** 取 \(d=1,\alpha=H+1,\gamma=2H+1\) 和零位移，\(\Phi\) 为任意单位模长的 \(H\)-周期相位，\(w(j)=(-1)^j\)。在 \(0\le n<H\)，两轨的 \(\Phi\) 相等，若把高位权丢掉，两轨乘积应恒为一。实际乘积恰为 \((-1)^n\)，每个相邻乘积都取负号。这说明过周期斜率不能用“周期顶截断精确”来取消任意高位权。实际陈氏盒由第 2 节的余量避开这个情形。
2. **先按物理 \(H\)-窗裁成短乘积变量。** 对固定 \(a\asymp A\)，区间条件 \(ab\in I\) 给 \(b\) 的长度至多 \(H/a\)。若 \(a\mathfrak m>H\)，该区间在每个模 \(\mathfrak m\) 的类里至多含一个整数，对每个非空行取绝对值无法获得幂节省。即使 \(a\mathfrak m<H\)，逐 \(H\)-窗先裁窄矩形也可能损失 last-floor 与 \(V_q/W_q\) 的原长假设。保留完整 Type II 变量可避免这类损失。
3. **全局 Fourier 接口的原定量。** 第 04 篇 Theorem 8.4 明确取 \(\eta_{\rm IIwf}\le\varepsilon/400\)，而对 \(H=X^{1-6\varepsilon}\) 展开高位掩码要支付 \(X^{3\varepsilon}\) 量级的一范。这个已有指数不能通过旧接口得到本轮结论。
4. **与原例外集的严格差别。** 在 \(q=2\)，取 \(K\) 位偶数，最高位为一，位置 \(h,\ldots,K-2\) 均为零，低 \(h\) 位相邻交替且末位为零。低窗口均混合，而高位常零窗长约 \(6\varepsilon K\)。当 \(\eta^2\ll\varepsilon\) 时这一族被原全宽例外集排除，也落在只看顶段的稀混合集里。二进制的 LC 自动成立。

低段要覆盖所有实际生成的窗口。只知道低位某一个长块混合时，现有论证不能保证上述窗口条件。任意混合稀疏目标和锁进位族的主项仍是原开放问题。公开的算术级数先例是 Spiegelhofer 对单条 Thue–Morse 序列的 level 1 与 Toumi 的一般底结果。本回执沿用第 04、13 篇两轨和良分解证明，新增的是跨短窗的高位权取消和 Type I 阈值的预算。 [Spiegelhofer，Compositio Mathematica](https://doi.org/10.1112/S0010437X20007563) · [Toumi，International Journal of Number Theory](https://doi.org/10.1142/S1793042125501155)

## 5. 统一保守参数和组装审读

取 \(\varepsilon=\delta/100\) 与 \(H\ge X^{1-\delta/8}\)（底幂取整只改变固定常数）。Type I 切线用 \(\vartheta_A+20\varepsilon\)。因此 \(qmd\ll X^{1-20\varepsilon}\)，而
\[
  (1-\delta/8)(1-4\varepsilon)
     =1-\tfrac{33}{2}\varepsilon+50\varepsilon^2
     >1-20\varepsilon .
\]
低尺度 A1 可取 \(\varepsilon_I=4\varepsilon\)。原分组引理用 \(20\varepsilon\) 替换分组参数，留 \(2\varepsilon\) 处理对数边界和 dyadic 常数，给出
\[
A\gg X^{\tau_0-22\varepsilon}
  =X^{1/3-0.72\delta},\qquad
D_{\rm out}\gg \min(X^{1/3-0.74\delta},D_s)>Y_0.
\]
\(A^2x^{-4\varepsilon}\gg D_s\)，所以原 \(D_{\rm in}\le Ax^{-2\varepsilon}\) 仍有余量。大盒仍指 \(x>X^{1-3\varepsilon}\)。修改只发生在第 04 篇主稿 2230–2241 行的分组参数和 2267–2287 行的底切线，原 Type I 模数见 1090–1122 行，切换分解见 2305–2332 行。低 \(h\) 位条件可用 IV 647–650 行原定义，只把右端 \(j_2\le K\) 改为 \(j_2\le h\)。Type II 实际窗口是 II 1425–1437、6407–6412、6557 附近的自然窗口；IV 921–957 行的 A1res 在尺度 \(H\) 取相应的低窗口。两类窗口起点和长度下界都容许取统一足够小的 \(\eta\)。

如果另走进位分支指示的 Fourier 展开，\(\mathbf 1_{v<H-a_0}\) 作为 \(H\)-周期指示可以精确展开，归一一范 \(O(\log(2H))\)。每个实加性频率在两轨的第一次 vdC 只留下关于 \(r_0,\alpha,\gamma\) 的单位常相位，不改变周期截断和余项上界。直接对整 \(G_a W\) 应用第 2 节时没有这一步的对数代价。Type I 还是用第 3 节的区间拆分。

对照 IV v1.0.2 的实际组装，逐项核对如下。

- 599–600 行的 LC 与 692–722 行的数字和展开给出固定 CRT 余类和常项 \(\sigma=1/(m'_1m'_2)\)。这是有限 Fourier 展开的恒等式。其成立不涉及高层数字或局部整数估计。
- 784–816 行的交叉项调度和 959–969 行的共振证明只调用两种分析输入。素数为 Type I 加强良分解 Type II，\(\mathcal R_2,\mathcal R'_2\) 仅为强良分解 Type II。第 2、3 节替换这两个调用。一侧非平凡项照原 Part II 处理。
- 831–855 行的两个 \((L^N_a),(L^N_b)\) 是陈氏组装全部的数位估计。865–877 行的异常元素、倒换和拆常项只用原指示的支撑和定义。第 04 篇主稿 2438–2460 行给异常数 \(O(\omega(qgN)+N/z+\sqrt N)\)。任意高位权用于控制振荡项。用陈氏组装输出原数目时，保留原结构项和原 \(0,1\) 指示。
- IV 878–889 行的素数部分是固定 CRT 模数 \(dqg\) 上的经典 Bombieri–Vinogradov，切换的素数分解见 II 补充稿 4369 行开始的 \(\texttt{sm:B1}\)。II 主稿 2512–2524 行处理不共素项。素数 \(\varpi\mid d\) 满足 \(\varpi<w<Y_0\)，只能是 \(\mathcal R_2\) 中的最小素因子 \(\varpi\ge z\)，并与 \(\mathcal R'_2\) 不交。其误差仍为 \(O(X(\log X)^3/z)\)。主项、局部因子和 \(\Phi_2\) 沿用原组装。

低段例外集是原全段例外集的子集，继承原幂次计数上界。对高位长期死、低位交替的二进偶数，该子集关系严格。该条件不会把低部只有单个混合短段的所有目标纳入。

## 6. 底段单稿和有限复算

冷核第 13 篇研究记录的 [底段 TeX](../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/short_block_masked_chen_transfer.tex)。\(H\ge N^{1-\delta+\xi}\)、\(\varepsilon\le\min(\xi,\delta)/100\) 给自然周期截顶的固定余量。Type I 的新切线 \(1/2-\xi/2\) 严格高于老切线 \(1/2-\delta+3\varepsilon\)，转出的光滑因子可直接当 \(A\)，因此 \(Ax^{-2\varepsilon}\gg D_A\)，\(D_{\rm out}=D_A,D_{\rm in}=1\)。两类筛素数盒都满足 \(D_{\rm out}\ge Y_0\)。切换族只需 \(D_{\rm out}\ge1\) 的分解，且可能实际取 \(D_{\rm out}<Y_0\)。切换族仍按定义用中间或最小素数大于等于 \(Y_0\) 保证 \(A\) 的长度。有限凸组合在固定盒的线性和中应用，所以可先证 \(|w|=1\)，再对任意给定筛权和掩码取对偶。

精确脚本通过陈氏参数与另一个 \(\delta\) 的全部余量、二进 3,072 个和三进 78,732 个双轨进位拆分、二进 7,347 个和三进 120,021 个首次差分。过周期的策略失败分别检查了 31、242 个相邻差分。两个二进例子核了全混合低位、稀混合顶段。 [复算脚本](./v134_short_propT_check.py)
