# 可比格胞的有符号短窗界限

## 还缺的估计

取 \(X=N=CPQ\)，\(P=2^a,Q=3^b\)，\(C\) 固定且 \((C,6)=1\)。用 v274 的条件 \(8\le Q/P\le512\)、\(CQ\equiv3\bmod4\)、\(CP\equiv4,7\bmod9\)。固定一段长 \(\asymp X\) 的内区 \(I\)、\(6\mid W\) 和严格类 \((r(N-r),W)=1\)。真实进位掩码在 \(I\) 被 \(P\mathbb Z\cup Q\mathbb Z\) 切出的格胞 \(C_i\) 上为常数，胞数 \(O(\sqrt X)\)、长度 \(O(\sqrt X)\)。已知每个相容进位类有线性整数质量。需要处理的权是特定进位类的格胞指示，允许一般有界格胞系数可形成一个足够的统一估计。[v274 整数支撑](../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v274_joint_carry_support_at_comparable_powers.tex) [RC1 §4](../../chen-claude-team/agents/RC1_thin_support_chen_scout/REPORT.md)

对素数臂取 \(C_{i,f}=C_i,\ r_f=r\)，对两次倒换取 \(C_{i,f}=N-C_i,\ r_f=N-r\)，保留原半开端点。\(f\) 分别是素数指示和两个真实有序三素数乘积指示。设

\[
 \Delta_f(B;d)=
 \sum_{\substack{n\in B\\n\equiv N\ (d)\\ n\equiv r_f\ (W)}} f(n)
 -\frac{1}{\varphi(W)\varphi(d)}\int_B\rho_f(t)\,dt ,
 \qquad (d,WN)=1 .
\]

素数指示用 \(\rho_f=1/\log t\)。如果素数臂用 \(\log p\) 加权，密度改为 \(1\)。倒换密度推送自同一真实乘积区、有序门和筛阈值的 \(\prod_j du_j/\log u_j\)。固定 \(W\) 的因子确为 \(1/\varphi(W)\)。所缺的充分输入是对各臂及各条**实际**筛权 \(\lambda(d)\) 统一给出

\[
 \boxed{\qquad \sum_i\left|\sum_{d\le D_f}\lambda(d)\,
                    \Delta_f(C_{i,f};d)\right|
                   \ll_A X(\log X)^{-A}\qquad}
 \tag{SW}
\]

其中 \(d\) 按原筛取平方自由及 \(WN\) 单位类。先在 \(d\) 上保留符号，再在胞上取绝对值。对固定的同一 \(\lambda\)，这等价于对任意 \(|c_i|\le1\) 的 \(\left|\sum_i c_i\sum_d\lambda(d)\Delta_f(C_{i,f};d)\right|\) 界。只求指定进位类时，后一式仅需对应的 \(c_i\)。逐模取绝对值再累加是更强的输入。两次倒换在另一物理变量上用同一个反射掩码。

较低的**筛法充分参数**是 \(z=X^{2/21},Y=X^{.310},D_{\rm p}=X^{.477},D_{\rm sw}=X^{.466}\)，原臂半和的标记素数 \(q_0\in[z,Y)\) 放入模分解的外因子。v282 的正括号在同一归一为 \([.017048,.020011]\)。相对于 \(H\asymp\sqrt X\)，两水平为 \(H^{.954+o(1)},H^{.932+o(1)}\)，这个换算只描述尺度。要从四个 carry 类进一步取全十六个数字标签，在新阈值 \(Y\) 下还须匹配非共振投影的实际有序区。已冻的 v273 投影使用原 \(Y_0=X^{1/3-.005}\) 及水平 \(.495/.490\)。原阈值的 (SW) 可直接和该投影合用。[v282 §§2–3](../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v282_weighted_chen_interface_for_quotient_words.tex) [v273 Theorem 1](../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v273_resonance_projection_and_balanced_chen.tex)

## 精确端点恒等式与已证界限

令 \(\nu_f(B)=\sum_d\lambda(d)\Delta_f(B;d)\)。用半开胞 \([t_i,t_{i+1})\) 时，取 \(S_f(t)=\nu_f((-\infty,t))\)，则 \(\sum_i c_i\nu_f(C_{i,f})=\sum_i c_i(S_f(t_{i+1})-S_f(t_i))\)。反射右闭胞时相应改用累计右闭值。端点分部求和只留下权值跳跃。v275 在真实翻转的相邻二进胞各放同样多的严格类点赋 \(\pm1\)。每个完整对在给定等差子类上的失配至多一，两个端部对另付 \(O(P/d+1)\)，故对任意长区间、任意余类、单模误差 \(O(X/P+P/d+1)\)。带固定除数幂累到 \(D=X^{.495}\) 仍至多 \(O(X^{.995}(\log X)^{O(1)})\)，而与真进位掩码的配对 \(\gg X/W\)。这证明一般长区间分布信息不足以控制经过真胞挑选的算术权。该构造的输入是有界模拟序列。[v275 §3](../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v275_joint_carry_bv_prime_sieve.tex)

另一个充分输入是连续移动短窗的**积分型有符号估计**。设 \(\widetilde w_f(t)=h^{-1}\int_{t-h}^{t}w_f(u)\,du\)，则精确有

\[
 \int\widetilde w_f\,d\nu_f
       =h^{-1}\int w_f(u)\nu_f((u,u+h])\,du .
\]

后一式若有 \(\int|\nu_f((u,u+h])|\,du\ll_A hX(\log X)^{-A}\)，即可统一付所有真胞。选择 \(h=X^{.499}\) 或将 \(\sqrt X\) 缩短足够多日志，\(O(\sqrt X(h+1))\) 个真实边界点可用除数矩控制；这是 v275 的 Fubini 转移。其素数定理实到 \(X^{.165}\)，给真实标签的 \(p+P_{12}\)。两个倒换在细胞尺度的混合大筛到 \(X^{1/4}(\log X)^{-B}\)。若使用逐字符的 GRH 型短窗均方 \(\ll Xh(\log X)^{O(1)}\)，按字符和模逐一取绝对也只**供应** \(D\ll\sqrt h/(\log X)^B\)，因为除以 \(h\) 后的界是 \(XD/\sqrt h\) 乘日志。这个计算只衡量该取绝对的证明步骤。[v275 Lemma 2 及 Koukoulopoulos](https://arxiv.org/abs/1405.6592) [v276 原两倒换](../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v276_hybrid_sieve_for_quotient_switches.tex)

傅里叶侧也有精确折叠。按 \(\widehat w(k)=X^{-1}\sum_xw(x)e(-kx/X)\) 归一，两个格上的跳跃分别按 \(X/P,X/Q\) 折成 \(Z_2,Z_3\)，则 \(X(1-e(-k/X))\widehat w(k)=Z_2(k\bmod X/P)+Z_3(k\bmod X/Q)+H(k)\)，\(H(k)\) 是实际端点项。原反射会把跳跃基点移到 \(1\bmod P,Q\)，相位可并入响应。这个等式保留响应的复相位。对 \(|k|\asymp\sqrt X\) 带取绝对值的 Fourier 配对是一个充分上界。(SW) 的对偶仅在**实际胞系数**上，且该带里已证的是正的归一 \(L^2\) 质量。该带 \(O(\sqrt X)\) 个点，因此 Parseval 和 Cauchy–Schwarz 给 \(\sum_{\rm band}|\widehat w(k)|\ll X^{1/4}\)；无须假定 RC1 §4.3 的 \(\sqrt X\) 一范数等价。[v277 §1 及 Proposition 1](../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v277_two_grid_folding_and_hybrid_barrier.tex)

v280 的下界作用于**完成本原导体并做长变量 Cauchy–Schwarz 之后的逐频率绝对值**。对原倒换可接受的 factorable 导体壳及某一真实进位类的完整格胞子集，真非零频率的绝对和达到 \(U^2R^2\sqrt{B_0F}\) 的幂级（差日志），\(B_0=X/U,\ F=U/P\)。相对方法所需的 \(UX\) 门槛，比值为 \(X^{u+2\kappa-3/4}\) 附对数，\(U\asymp X^u,R=X^\kappa\)。平衡 \(u=1/3\) 时，在其实际壳 \(1/4<\kappa<2/7\) 已有正幂。这针对该绝对方法和所构造的格胞子集。有符号和、完整 carry 指示及实际短窗估计本身的失效均未由它推出。v280 的正向平移色散用于较粗的上掩码和预指定位字。v282/v283 的 \(.477\) 定理亦用厚词或长物理窗，和这里的 \(\sqrt X\) 胞分布属于不同适用范围。[v280 绝对界的 Theorem 1 和 §4](../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v280_sharpness_of_absolute_carry_dispersion.tex) [v280 平移色散 Theorems 1–2](../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v280_shifted_dispersion_for_quotient_words.tex) [v283 长窗定理](../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v283_local_chen_for_separated_depth_words.tex)
