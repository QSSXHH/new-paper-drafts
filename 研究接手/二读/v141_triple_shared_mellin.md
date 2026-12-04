# 第 04 篇共享素数的乘法谱投影

2026-12-04，Europe/London。承接 [v140 共享素数有限核](v140_triple_shared_prime.md) 式 (3)–(6)。本轮在整个自然 \(m\) 窗证明三处主乘法分量都可扣除，并对实际共享素数上的大乘法谱块给固定幂节省。

## 1. 实际 Gram 与投影位置

\(N=\sqrt K,\ K^{h_0}\le H\le K^{1/100},\ W=KH\)。右模为实际相异素数之积 \(q=su,q'=sv\)，\(s,u,v\asymp N\) 各异。\(p=2\) 或 \(3\)，\(C\asymp N^3/H\) 是原分离的固定整数 \(p\) 幂。第三腿仍在物理系数
\[
 \lambda(w)=\sum_{id\nu=w}A(i/N)D(d/H)e(\omega d)T(\nu/N)(1_{p\mid\nu}-1/p)
\]
中。右系数是相依于 \(q\) 的实际 \(\beta_q\ll_\epsilon K^\epsilon\)。使用 v140 的 \(W\) 主窗后，在任意小的 \(0<\epsilon_0<h_0\) 下只需 \(0<|m|\le (N/H)K^{\epsilon_0}\)。这时 \(m\) 与 \(suv\) 互素，Schwartz 质量逐模对为 \(O(N/H)\)。

保留 \((bb',suv)=1\)。令 \(\xi=\bar b,\zeta=\bar b'\) 取模 \(s\)，\(\alpha=Cv/u,\gamma=Cu/v\) 也在 \(\mathbb F_s\)。v140 秩二项重新分为
\[
 e_u(Cv\overline{smb})e_v(Cu\overline{smb'})\, L_{m_s}(\xi,\zeta),\qquad
 L_h(\xi,\zeta)=1+\sum_{\substack{x,y\in\mathbb F_s^\times\\x-y=h}}
       e_s(\alpha\xi/x-\gamma\zeta/y).                                      \tag{1}
\]
这里 \(x=m_s t,\ y=m_s(t-1)\) 是 v140 局部变量，\(L_h=M_h+\mathbf 1\mathbf 1^*\) 里的常数还原了被补的 \(z=1\) 项。外模 \(u,v\) 的两个相位使用各自的 \(m_u,m_v\)，在替换共享素数 \(m_s\) 时保持不动。

以下投影先作用于 CRT 单位三元组 \((m_s,m_u,m_v)\) 上的算术核，再在原整数 \(m\) 上求和。Poisson 权 \(\widehat\Psi(mW/(suv))\) 及真实右权不参加局部平均。式 (1) 仍按真实 \(\eta_b\bar\eta_{b'}\) 求和，转换回 Gram 时乘 \(W/\sqrt{qq'}\)。

## 2. 三个主乘法分量

对 \(s\) 的主分量，
\[
 \frac1{s-1}\sum_{h\ne0}L_h(\xi,\zeta)=
 1+\frac2{s-1}-\frac{s}{s-1}1_{\alpha\xi=\gamma\zeta}.                       \tag{2}
\]
双完整单位和分别是 \(-1\)，去掉 \(x=y\) 用 Ramanujan 和，即得式 (2)。对常数组，排他两素数上的光滑单逆元和分别完成并用 Weil 界，积 \(O(N)\)。两边额外单位条件各删 \(O(1)\) 个 \(b\) 或 \(b'\)。对于对角 \(v^2 b'=u^2 b\bmod s\)，每个 \(b\) 至多 \(O(1)\) 个 \(b'\)，总 \(O(N)\)。

对 \(u\) 或 \(v\) 的主分量，排他相位由 \(m_u\) 或 \(m_v\) 的单位平均 \(-1/(u-1)\) 或 \(-1/(v-1)\) 替代。共享 \(L_h\) 的局部算子范数 \(\le 2s\)，配上两侧 \(\ell^2\) 范数 \(O(\sqrt N)\)，每个投影项仍 \(O(N)\)；多个主分量的交集同样成立。三个投影交换，因此全部至少有一个主乘法分量的项，在真实权和完整 \(m\) 窗上的 Gram 贡献为 \(O_\epsilon(K^{5/2+\epsilon})\)。

## 3. 共享乘法频率变为加性平移谱

令 \(\iota(0)=0,\iota(x)=x^{-1}\)（\(x\ne0\)），\(U_\alpha(\xi,x)=s^{-1/2}e_s(\alpha\xi\iota(x))\) 为全 \(s\) 阶酉矩阵。令 \(Q\) 删掉 \(x=0\) 坐标，\(P_a(x,y)=1_{x-y=a}\)。则
\[
 M_h=s\,U_\alpha QP_h Q U_\gamma^*.                                         \tag{3}
\]
取任意非主乘法字符集 \(X\)，对 \(h\in\mathbb F_s^\times\) 作精确 Mellin 截取
\[
 (\mathcal P_X L)_h=\frac1{s-1}\sum_{\chi\in X}\chi(h)
                             \sum_{a\ne0}\bar\chi(a)L_a .
\]
常数矩阵自动消失，式 (3) 变为
\[
 (\mathcal P_X L)_h=\frac{s}{s-1}
        U_\alpha Q B_{X,h}Q U_\gamma^*,\qquad
 B_{X,h}(x,y)=\sum_{\chi\in X}\chi(h)\bar\chi(x-y),                          \tag{4}
\]
其中所有字符延伸为 \(\chi(0)=0\)。输出、输入 \(\xi,\zeta\) 也只留单位行列。\(B_{X,h}\) 是**加性卷积**。它在零加性频率上为零，其余完整特征值为
\[
 \sum_{\chi\in X}\tau_s(\bar\chi)\chi(-kh),\quad
 \tau_s(\bar\chi)=\sum_{a\ne0}\bar\chi(a)e_s(a),\qquad k\ne0.                \tag{5}
\]
因此局部算子范数至多 \(s/(s-1)\) 乘 (5) 的最大模。任意 \(R=|X|\) 给 \(O(R\sqrt s)\)。固定 \(m,s,u,v\) 时，整数 \(b\) 在每个模 \(s\) 类至多 \(O(1)\) 个代表。把 \(\eta\)、单位切口和实际排他相位合进两侧向量，各有 \(\ell^2\) 范数 \(O(\sqrt N)\)。故任意 \(R\) 个非主频的完整 \(m\) 窗内贡献为
\[
 O_\epsilon(K^{11/4+\epsilon}R).
\]
取 \(R\le N^{1/2-\delta}/H\) 有 \(N^{-\delta}\) 的相对节省。

## 4. 由真实素数支撑的大陪集

设 \(\Gamma\le \mathbb F_s^\times\)，\(|\Gamma|=d<s^{2/3}\)，\(\Gamma^\perp\) 是所有在 \(\Gamma\) 上为 \(1\) 的字符。取 \(X=\rho\Gamma^\perp\setminus\{\chi_0\}\)。把主字符暂时补回，则 (5) 等于 \((s-1)/d\) 乘
\[
 F_\rho(t)=\sum_{z\in\Gamma}\overline{\rho(z)}e_s(tz),\qquad t=-kh\ne0.       \tag{6}
\]
若该陪集含主字符，去主时只加回 \(1\)，因为 \(\tau_s(\chi_0)=-1\)。式 (6) 的权始终是实际陪集带来的固定单位相位。

以下核算适用于任何 \(\rho\)，用 Heath–Brown–Konyagin 的第四范及 Hölder 步骤。写 \(r_\rho(b)=\sum_{x-y=b,\ x,y\in\Gamma}\bar\rho(x)\rho(y)\)，\(E=E(\Gamma)\)。因 \(|F_\rho(tz)|=|F_\rho(t)|\) 对 \(z\in\Gamma\)，
\[
 d|F_\rho(t)|^2=\sum_b r_\rho(b) F_1(tb).
\]
使用 Hölder 的指数 \(4,2,4\)、\(\sum_b|r_\rho(b)|^2\le E\)、\(\sum_b|r_\rho(b)|\le d^2\) 及 \(\sum_b|F_1(tb)|^4=sE\) 得
\[
 |F_\rho(t)|^8\le s E^2,\qquad
 |F_\rho(t)|\ll s^{1/8}d^{5/8}.                                            \tag{7}
\]
最后一步为 Heath–Brown–Konyagin Lemma 3 的 \(E\ll d^{5/2}\)。另有直接的 \(s^{1/4}d^{3/8}\) 界，由非零频的整个 \(\Gamma\) 陪集都具有同一模长及四次正交得到。 [Heath–Brown–Konyagin 原论文，Lemmas 1、3](https://doi.org/10.1093/qjmath/51.2.221)

对于 \(d\asymp N^{2/5}\)，(4)–(7) 给 \(O(s^{1-1/40})\) 的单共享素数算子。每个 \(s,u,v,m\) 的实际加权和为 \(O(N^{2-1/40})\)，故对应一个大陪集投影在**整个**自然 \(m\) 窗的 Gram 贡献
\[
 O_\epsilon(K^{3-1/80+\epsilon}).
\]
该陪集约有 \(N^{3/5}\) 个字符。在最宽 \(H\le K^{1/100}\) 时，相对 \(K^3/H\) 仍节省 \(K^{-1/400+\epsilon}\)。

存在足够多真实共享素数。令 \(d\) 跑 \(N^{2/5}\) 尺度的一段素数，\(s\) 跑 \(N\) 尺度的一段固定相对宽度的素数。对 \(d\) 以 Bombieri–Vinogradov 求和，\(\sum_d\pi(I_s;d,1)\gg N/(\log N)^2\)。期望主项是 \((\int_{I_s}dx/\log x)\sum_d1/(d-1)\)，误差取 \(O(N/\log^A N)\)、\(A>2\)。每个 \(s-1\) 至多含两个这么大的相异素因子，故覆盖 \(\gg N/\log^2 N\) 个真实共享素数。两条排他右素数 \(u,v\) 仍可在原盒任选。 [Bombieri，On the large sieve](https://doi.org/10.1112/S0025579300005313)

## 5. 剩余接口与局部范数限制

(4) 的卷积矩阵在全坐标的 Hilbert–Schmidt 范数平方为 \(s(s-1)R\)。删输入和输出的零坐标损至多 \(2(s-1)R\)。输出和输入去掉 \(\xi,\zeta=0\) 对应再投影掉常数向量。由于 \(B_{X,h}\) 本就杀常数方向，从 \(Q B_{X,h}Q\) 再做这两次投影，损失的平方范数各至多 \((s-1)R/s\)。乘原归一化 \(s/(s-1)\)，留下的算子范数至少 \(\gg\sqrt{sR}\)。所以当 \(R\asymp s\) 时，局部两范数的黑箱上限仍是 \(s\) 量级。本结论只用范数，实际 \(\eta\) 与两个排他倒数相位的相干性还可继续利用。

明确的剩余量是在三处主乘法分量扣除后，把共享谱块的估计接回所有非主字符的带符号跨模和，同时保留 \(m\) 长 \(N/H\)、两个排他相位、实际右权。v140 式 (6) 的预算 \(N^6/H^2\) 仍须对未扣部分证明。固定 \(s\) 的局部谱上界加总多个陪集会失去所得幂。互素右模的中心项也仍待。第 04 篇 \(2/3\) 界照旧。

Blomer–Pascadi 在固定直接积变量模的双区间上使用 \(SL_2\) 与二次字符。本轮的投影来自两个不同右模完成后、短整数 \(m\) 的共享素数 CRT 成分，保留了两个独立排他相位。所用有限域卷积和子群能量接入的是这个投影的精确算子，尚未估计不同陪集的实际跨模相关。 [Blomer–Pascadi，Theorem 1.1](https://arxiv.org/html/2607.24311v1#S1.Thmtheoremx1)

复算

    python -E -s -B -X utf8 研究接手/二读/v141_triple_shared_mellin.py

脚本以分圆余式核查局部平移、主分量、Gauss 陪集公式和加权子群恒等式，并用有理数核查节省指数。
复算通过 8,840 个平移、620 个主分量、1,318 个 Gauss 陪集及 291 个加权子群根单位恒等式。另通过 20 个浮点矩阵压缩量核算。四页正式研究记录已两次编译并逐页检查。 [TeX](../../新论文成稿/04_自动序列的Goldbach问题II：陈氏定理（大论文）/研究记录/非交换反射窗口/shared_prime_mellin_projections.tex) [PDF](../../新论文成稿/04_自动序列的Goldbach问题II：陈氏定理（大论文）/研究记录/非交换反射窗口/shared_prime_mellin_projections.pdf)