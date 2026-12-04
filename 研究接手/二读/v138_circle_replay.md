# v138 三侧模式计数真素数圆法复放

2026-12-04。对每个奇目标 \(N\) 给出三真素数的计数式，保留三侧独立的实际区间、两端数位、约化余类 \(b_i\bmod Q_i\) 和全部固定长度模式计数余类。有权主项为 \(\rho_1\rho_2\rho_3\,\mathfrak S\mathfrak J\)。无权主项在同一实域内再乘三个 \(1/\log u_i\)。 [英文 TeX](v138_circle_pattern_primes.tex)

## 数位 Fourier 与量词

- 每侧的 \(q_i,\ell_i,m_i\) 固定，三侧可各异。\(m_i\) 是模式次数的模，\(Q_i\) 是数值余类的模。令 \(d_i=\ell_i-1\)、\(d_{0,i}=(m_i,q_i-1)\)。每侧 \(q_i^{d_i}d_{0,i}\mid Q_i\)。字长 \(K_i\)、端词、区间、余类和 \(Q_i\) 都可随 \(X\) 变。用 \(S_q(n)=S_q(s)+\sum_e\mathrm{last}(e)C_e(n)\)，可在固定公共模上并入数字和条件，或指定部分模式及不同的固定坐标模数。
- 模式指示展开为 \(a\in(\mathbb Z/m_i)^{E_i}\) 的有限 Fourier 和。结构表恰为 \(a_e=c+\lambda\,\mathrm{last}(e)+F(\mathrm{head}(e))-F(\mathrm{tail}(e))\)，且 \((q_i-1)\lambda=0\bmod m_i\)。在相容胞内，这些相位对 \(C_i(n)-x_i\) 恒为 \(1\)，数量为 \(d_{0,i}m_i^{|V_i|}\)，给出 \(\rho_i=d_{0,i}/m_i^{|E_i|-|V_i|}\)。其他表由 v137 单轨素数 \(U^2\) 得到加性 Fourier 幂节省。对任意 \(Q_i\) 平均加性字符，替换三边合计只付 \(O(X^{2-\eta'})\)。 [模式流量回执](v137_pattern_flow.md) · [素数加权 TeX](../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/prime_weighted_translated_digit_phases.tex)

## 主次弧与相容

- 主弧为 \(r\le P\)、\(|\beta|\le P/(rX)\)。若平移频率 \(\alpha+h/Q_i\) 落在参数 \(P_0\) 的主弧，平移回来的分母至多 \(rQ_i\)，由 \(P\ge P_0\max Q_i\) 可知原频率也在主弧内。各侧主弧在 \([Q_i,r]\) 的至多 \(r\) 个剩余类上展开，积分分部代价乘上类数至多 \(2P\)。主弧测度 \(O(P^2/X)\)。
- 设 \(D=\prod_{p\mid[Q_1,Q_2,Q_3]}p^{\max(1,\min_i v_p(Q_i))}\)。奇异级数系数满足 \(\sum_r |a(r)|r^{1/2}\ll D^{3/2}/\prod_i\varphi(Q_i)\)。每个 \(r\le P\) 的积分尾为 \(O(X^2(r/P)^2)\)。两种尾统一付 \(O(X^2P^{-1/2}D^{3/2}/\prod_i\varphi(Q_i))\)。逐个素数检验局部因子。奇素数 \(p\) 若恰有一边未限定模 \(p\)，另外两边的和恰为 \(N\bmod p\) 时出现额外阻碍。
- 任意固定 \(A,B>0\) 及任意三个 \(Q_i\le(\log X)^B\)，Siegel–Walfisz 版余项为 \(O_{A,B}(X^2(\log X)^{-A})\)。公开的 \(7/8\) 无零定理对所有正模、所有特征和所有高度成立，在主特征极点外用 Perron 给逐约化类 \(O_\varepsilon(X^{7/8+\varepsilon}\log^2 X)\)。取 \(P_0=X^{1/40},P=P_0X^\delta\) 和 \(0<\delta\le1/1000\)，主弧余项 \(O_\varepsilon(X^{15/8+\varepsilon}P^3\log^4 X)\)，二种尾至少省 \(X^{1/125}\)。三个 \(Q_i\le X^\delta\) 都逐模统一，绝对余项是 \(O(X^{2-\min(1/200,\eta')})\)。相对渐近再要求局部因子皆正、\(\mathfrak J\gg X^{2-\omega}\) 和 \(3\delta+\omega<\min(1/200,\eta')\)。 [公开 Lean 定理](https://github.com/openai/math/blob/adc7f1241b42e322a6451854ab7e4b4c146bf78a/lean/OAI/NumberTheory/DirichletL/Nonvanishing.lean#L17-L22)

## 比较与复算

Eminyan 的定理 2 已给三边二进数字和均为偶数的逐奇渐近。Martin–Mauduit–Rivat 的线性扭转可给固定数字和余类的三素数推广，Menon 在其定理 1.4 后明确标出这一点。Leng–Sawhney 处理大底缺一数位的稀疏问题。Halupczok 的独立同余模工作在两个大模上采用几乎处处量词。本稿的增量是完整模式流量胞与三个独立真实区间、同余类一起保留，且写出局部兼容与实项。 [Eminyan 定理 2](https://www.mathnet.ru/links/f19accb40e5e8b29e46c6550143e4c51/im7989_eng.pdf#page=2) · [Martin–Mauduit–Rivat](https://geodesic.mathdoc.fr/articles/10.4064/aa165-1-2/) · [Menon 定理 1.4](https://arxiv.org/html/2611.37382v1#Thmtheorem1.4) · [Leng–Sawhney](https://arxiv.org/html/2409.06894v2) · [Halupczok](https://arxiv.org/abs/0803.0831)

从本目录运行 **python v138_circle_check.py**。精确检查 7,674 组局部提升与 Ramanujan 展开以及 7,236 组实卷积。取 \(X=2^{18}\)，三边同余分别为 \(1\bmod4,1\bmod12,1\bmod20\)，真素数例为 \(516099=131617+172321+212161\)。三边各处于对应的半开区间 \([8X/16,9X/16),[10X/16,11X/16),[12X/16,13X/16)\)。前两边三位模式的奇次数集合是 \(\{100,001\}\)，末边是 \(\{000,100,001,011\}\)，所有词低位先读。 [复算脚本](v138_circle_check.py)
