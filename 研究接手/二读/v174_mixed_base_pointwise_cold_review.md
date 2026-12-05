# v174 跨底点态主盒与共振条带独立冷读

2026-12-04 GMT。审读 [mixed_base_chen_resonant_strips.tex](<E:/code/chen/新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/mixed_base_chen_resonant_strips.tex>) 的原 SHA256 **18F4C1F46F65F90C51F645BC4307E08AB8BFB919906FFC7FFE9FDEA35C8FA9A4** 和修订 **1A508473442E0350C069DD89132AC154DAC7EA29AC4C72EDA11F9BC6180548D0**。固定共振条带、增长高斯盒、正宽二进 Wiener 阻挡均通过，尚须正文列出的剩余角域估计才能推出完整逐偶的精确数位和值。

## 分块 Wiener 范和有符号单轨输入

取 $w=u+b^Rv$、Fourier 指标 $h=h_0+b^K h_1$。低块得到平移网格上的 $G_R((h_1+h_0/b^K)/b^R;\zeta)$，高块正是 $\widehat F_{b,K,\zeta}(h_0)$，所以 $A_{K+R}\le B_R(\zeta)A_K$。在 $\zeta=0$ 用平移 Dirichlet 核得到 $B_R(0)\ll1+R\log b$。平移 Parseval 对比 $\mathrm e(\zeta R(b-1)/2)\,G_R(\cdot;0)$，再用均匀位方差与 $\ell^1/\ell^2$ Cauchy，误差为 $2\pi|\zeta|b^{R/2}\sqrt{R(b^2-1)/12}$。固定 $R$ 后收小 $|\zeta|$，可取任意固定幂成本。$R=1$ 的任意角也只是平移 Dirichlet 核，得绝对常数的全角上界 $(C\log(2b))^K$。

单轨在紧集 $\dist(\theta,J_b)\ge\epsilon$ 上只用 Part II 有限多个 Gowers 指标的统一正间隙。附加线性相经第一次 van der Corput 差分为常量，Type I 大模的逐模 majorant 与 Type II 的相关式均不增损失。反射轨用 $s_b(N-u)=K(b-1)-s_b(u+b^K-1-N)$。其活跃窗口按 Part II 字典是 $\overline{f_{\theta,\rho}(v+\lfloor h/b^m\rfloor+\kappa)}$，由平移及共轭保同一 $U^k$，无需把 $\theta_1=0$ 直接代进双轨间隙公式。另一个底的每个完成频率在 $u$ 中仍只是线性相和单位常相。逐余类在原 $u\equiv N\bmod d$ 接回，两个真倒换的短腿分别为 $p_2,p_1$，实际排序和端点预算保持。修订已写清反射的窗口解释。

## 固定 CRT 和增长阶盒

固定 $a\bmod W$ 要求 $(a(N-a),W)=1$。因 $d$ 的真实筛除作用于 $N-u$，这是两条方向同时认证 $(d,W)=1$ 的准确条件。在反射项将 $u$ 的 CRT 类从 $a$ 换成 $N-a$。常相 $\mathrm e(r_1a+r_2(N-a))$ 精确，盒积分中两个有限字符和给 $(b_1-1)(b_2-1)$ 乘各自兼容指标。非零数字配置频率只加固定分母的有理相，v173 两端间隙仍有效。恒项先按 iid 多项式均值合并，再由 v166 的固定模分布支付，故固定模误差不被 $L^m$ 放大。[v173 增长阶冷读](<E:/code/chen/研究接手/二读/v173_shrinking_gaussian_cold_review.md>)

对同级线性筛点权 $L_-\le 1_{\mathrm{sift}}\le U_+$，$U_+\ge0$，故 $|L_-|\le2U_+-L_-$。Iwaniec 的 universal 符号余项在 singleton、参考质量趋零时给该点态比较。空序列带正 reference mass 时给 Euler 质量的另外一端，反向不等式可以给每个筛素数独立纳入概率 $1/(\ell-1)$ 后取点态期望。应用于原半和上筛时 $s_\ell\ge v/6=1.75$，不宜直接使用印刷 Theorem 1 开头共同的 $s\ge2$ 条件。原文 Theorem 4 后的 Theorem 1 证明单独把上式扩到 $s\ge1+\epsilon+\eta$，且 Part II/Opera de Cribro 的上筛版本覆盖这里。修订已补这一来源。两组倒换的 $s=2$，半和的局部素数谐和和 $O(1)$，所以整臂正包络为 $O(\mathcal M_N)$。[Iwaniec 原文式 (7)–(9) 和 Theorem 1 证明](https://matwbn.icm.edu.pl/ksiazki/aa/aa37/aa37127.pdf)

$h=2\pi\boldsymbol\alpha\cdot\widetilde Z$，$m$ 偶数，Taylor 余项可用非负多项式 $h^m/m!$ 和上述正包络。其 Gaussian 均值 $\ll(CT/\sqrt m)^m$。$T=m^{1/4}$ 时是 $L^{-a_0}$，其中 $a_0>0$ 可取充分小的固定常数。所有系数和仍在 $\exp(O(m\log m))$ 的预算。去端裁花 $O(\mathcal M_NTH/\sqrt L)$，积分面积花 $O(T^2/L)$，所以 Gaussian 盒误差整体 $o(\mathcal M_N/L)$。此处的 $o$ 对所有 Fourier 反演的和值一致，结论只给盒内主项。

## Thue–Morse 正宽阻挡

在 $\theta=1/2$，相邻两项的模乘积为 $|\sin(\pi t)\sin(2\pi t)|$，最大 $4/(3\sqrt3)$。两项对 $\theta$ 的总 Lipschitz 界为 $2\pi$。于是 $|\theta-1/2|\le1/100$ 时统一小于 $5/6$，因为 $4/(3\sqrt3)+2\pi/100<5/6$。Parseval 后立得 $\|F_{2,K,\theta}\|_A\ge(6/5)^{\lfloor K/2\rfloor}$。二进和三进全周期互素，$h_1P_2-h_2P_1$ 的 CRT 映射为双射，所以反射乘积的规范 $A$ 范正好是两个因子的乘积。

对 Nath 6.4(a) 的具体绝对逐频上包络，正项 $(qH/X)^{1/9}+(qH)^{-1/9}\ge2X^{-1/18}$，外开平方后至多只能从这组项期待 $1/36$ 幂节省。与二进 $\tfrac12\log_2(6/5)>1/36$ 的范数下界比较，完全绝对求和的数值上包络超过 $X$。这一判断只关于采用该固定上界、逐频绝对求和的方式。真正逐目标两底相关式仍需在保留物理进程与两套真倒换时取得消去。[Nath Corollary 6.4(a)](https://arxiv.org/pdf/2108.09212#page=29)

复核回执仅记录上述版本的数学接口。未改论文。

