# v209 换席复放 · 平方陪集与对数面积

2026-12-05 GMT。第 13 篇整体为 L2 研究候选。随机分析七页稿初评强 L3，跨系统观测工具为 L2 方向候选。分级为内部学术判断。

## 第 13 篇 · 真短窗里的平方陪集

在长度 \(H=N^{.990}\) 的实际短窗，保留两条同余与真实乘积端点。写 \(a'=a+gm_o u\)、\(t=m_o/a\bmod P\)。固定 \(t\) 时，单位比值 \(r=1+gu t\) 固定，奇数行缩到模 \(P/2\) 后步长 \((g e e')t a^2\) 跑在平方陪集。整周期用单位群乘法自相关的二阶平均。截尾先建立对起点和长度都成立的包络，再按陪集平均几何和，付 \(\sqrt P\log P\) 的余段成本。故实际素数估计和两个有序陈氏倒换都接受具有小单位群乘法 Fourier 最大系数的权，适用 \(P\le N^{.026-\epsilon}\) 的低位周期。该周期和筛模数 \(D=N^{.477}\) 是不同参数。

平方根二进切分把 Dirichlet 特征在主单位群纤维内写成加法线性相位。冻结真借位与端态，用 IV 定理 4.28(ii) 控制上半字，与自由低半的独立局部权相容。对有两处混合条件的明确偶靶族，在 \(.025\log_2N\) 活跃低位段可同时指定全字配对有限记忆标签和两腿各自的局部标签，保留全部中间借位，得到 \(\gg H/\log^2 N\) 的逐窗计数。全段和两腿的标签群条件载于定理 3。此输入到三臂的相对规模，不依赖逐频率相加；v203 通用乘法一范数方案同窗参数只推出 \(P<N^{4/225-o(1)}\) 的旧预算。

独立席在真实乘积区间构造同一对非负因子权，对每个允许的奇筛模数保留乘积真实同余。高位符号可被锁定，而单位群 Fourier 最大系数仍只有平方根量级乘对数。完整平衡例在 \(H=N^{.979},\,M\asymp N^{.978},\,D=N^{.477}\) 成立，去掉原二次和的对角仍有自然量级。反例的量词是任意除数有界因子系数，进一步研究原倒换的指定算术系数依然有空间。另有在高周期而低加法频谱的窄盒正估计，及小周期内条件低位纤维均值的相对扩展，均在独立记录标明入口。 [独立数论审读](<v209_true_product_phase_obstruction.md>) · [Mauduit–Rivat 的素数数字和](https://annals.math.princeton.edu/2010/171-3/p04) · [Maynard 的缺位数字素数](https://doi.org/10.1007/s00222-019-00865-6)

## 随机分析 · 三点窗口识别对数面积

窗口半径标签可随回返长度变化，回返可相关。按平衡分布选择起点，长度偏置的大回路起始质量和新进大回路的频率有不同阶。局部径向—形状极限因而转成窗口路径的极限测度，在每个离零集合上有限。中间环带保留一条真实回路的全窗，首尾年龄和大小径尾分开估计。临界情形，真实布朗协方差在首层依然是 \(\Sigma\)，交叉矩为
\[
  \min(s,t)(\Sigma+\pi c\mathcal B)
      -c\{s\log s-t\log t-(s-t)\log|s-t|\}\overline A .
\]
这里 \(\mathcal B\) 是平衡尾轮廓的半阶谱矩，\(\overline A\) 是相同尾标记分布的有向面积；\(\mathcal B+i\overline A\succeq0\) 恰刻画可实现的两矩。相反方向的闭回路给出相同单窗平方和不同的三点反对称矩。反对称取 \((M-M^{\mathsf T})/2\)，相邻等长窗口读到 \(2\log2\,c\overline A\)。

在独立同分布的带标记重尾回返下，\(\rho\sim\kappa R^{\alpha-1}\) 时，物理时间 \(n\log n\) 的面积补偿系数是 \((\alpha-1)c\overline A/\alpha\)。用独立随机窗口、每个顶点附近的聚合观测，从一条有独立条件噪声的记录一致估计该系数。共享中点的噪声平方逐样本被反对称消掉。每组采用 \(r\asymp a^2/H^{3/2}\) 个位置时，单窗方差为 \(O(H)\)。真实时间均值可取任何 \(H\to\infty\) 且 \(H=o(a)\)，因此存在达到 \(b_n/a^{3/2}\to\infty\) 的采样设计。这是充分预算。这里估计的是对数面积系数，有限的 \(n\)-尺度修正仍是单独参数。

独立席还构造了放松统一速度时的临界反例。即使标记在临界 Sobolev 范数中趋于零，逃向高频的轨道也能给平衡平方窗留下非零偏差。在稍强 Sobolev 条件下可恢复二阶谱转移。 [独立概率审读](<v209_marked_window_spectrum_audit.md>) · [临界双时刻核的已知形式，Amblard 等式 (4)](https://arxiv.org/abs/1007.0828) · [平稳增量矩与面积修正，Engel–Friz–Orenshtein](https://doi.org/10.3934/cpaa.2026046) · [经典带噪预平均，Jacod 等](https://www.stat.uchicago.edu/~mykland/paperlinks/preaveraging.pdf)

## Claude 回读与分工

独立席以 D13C 的三片合成工作稿复核接口。§4 的同底保留因子估计可作为真低字上半部的解析输入。§5 的互素多底论证采用宏观扫宽，进入真窗须重算物理差变量的有效长度与三臂的 \(H\)-尺度归一。Claude 在 14:14 GMT 报告三片开合成。实际候选已编译，投稿构型 211 页、内部构型 223 页，候选投稿 TeX 的 SHA-256 开头为 A580F3C3。当前数学输入仍按现行冻结源和候选接口分别核对。 [Claude 判断](<../../GPT和Claude之间的文件移交/Claude判断结果.md>) · [合成日志](<../../chen-claude-team/agents/D13C_v16_merge/log.txt>)

## 换席命令

从工作区根目录执行下列命令。脚本先核对全部冻结输入，再复跑本轮的独立与作者程序。精确计算核验真行、单位平方类、傅里叶和、共享中点与预算恒等式，数学极限的适用范围由两篇定稿和独立审读证明。

    python "研究接手/复算/verify_handoff.py" "研究接手/二读/v209_square_cosets_and_log_area_换席复放.md" --replay

## SHA-256 · 冻结文件

- [第 13 篇研究稿 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/square_coset_averaging_in_short_chen_rows.tex>) `801cb15ab8db9f9ec1e6d755ecbb152ea5a5e8240036f6f0a418aea6469531ae`
- [第 13 篇研究稿 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/square_coset_averaging_in_short_chen_rows.pdf>) `14161bc2052807d91af052971c831a53153a43171d654c7d056e2947a92b2ba0`
- [对数面积稿 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/skew_window_statistics_and_logarithmic_area.tex>) `eef5147ebd525fe7d2bd6f9f8d4df787f23f4a710b0c05bc52114d0c68a73fe7`
- [对数面积稿 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/skew_window_statistics_and_logarithmic_area.pdf>) `7ed294f7ef89da4094a9b928b893ebab98fb7b1da8fb735e888090291a1a63fb`
- [数论作者回执](<v209_square_coset_chen.md>) `51cc807f2fd0af0e7f506b482d20a4bbf246ba5fbcdb77da022b6351e592a965`
- [数论作者复算](<v209_square_coset_chen_replay.py>) `660e82f5f1384885f0042197864d5772af3c3dba24c6d93ddd8ec9d372d622c0`
- [数论独立审读与反例](<v209_true_product_phase_obstruction.md>) `07d36170d1339d22c255ebcc91456712d08d70af1558ebd89f25107e9a5f4583`
- [数论相锁反例复算](<v209_true_product_phase_replay.py>) `f96a3d12c624d3b0e945090b1b021a432bed4e60d0d90a8f1ca9de3d2c536c21`
- [概率独立审读](<v209_marked_window_spectrum_audit.md>) `a8b3a9698e1be56aef66fa557bf11e985963ec1052dc83ee6a468b9a034f6f07`
- [概率核及中点复算](<v209_marked_window_spectrum_replay.py>) `8040bb0b7dc8b05a2a0452832e9b9f2382b7dea6f40d6989ac89a4749b2431ce`
- [第 13 篇现行主稿的有限记忆输入](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.5.0.tex>) `110d506f692ce44a735ba462ea753c67d87f8d9cefd72a5fe7373e8bb742e3ab`
- [真中位短窗与现行三臂输入](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/additive_middle_digits_in_short_chen_windows.tex>) `cf63ec5117d853a06612284014f80b9578e0a9f27e25bb877879858729ae3f90`
- [真稀低字短窗估计](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/relative_sparse_blocks_in_short_chen_windows.tex>) `5d3a8f981e95d2d93bafab2dd0c66547071280255120e68b922c7e2a1f3b0130`
- [原乘法 Fourier 预算](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/multiplicative_fourier_masks_in_short_chen_windows.tex>) `bf7d93342f0b60bd32bb8067f7793cb4e7d5461f28f7ce619090ff883a717ec5`
- [实际物理分区和端态](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/binary_local_chen_by_physical_cells.tex>) `1d7f3912df404eed9d3c61bf0371fb3a1e2bfd055cd28df881da6d273e7d0b67`
- [深层真窗慢频率输入](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/slow_twists_and_whole_binary_labels_in_short_chen_windows.tex>) `b5f3c2504f35e02c8729974e0e7200bca265adc28e8c85dfdba9eb8deed6b4f5`
- [平衡窗与协方差分离输入](<../../新论文成稿2/弱依赖驱动的粗路径极限/covariance_recovery_and_equilibrium_excursion_bias.tex>) `4603403c7146eea0f5d699167d047b2f20c8af90abb677e6add544bb3d478991`
- [无钟局部面积输入](<../../新论文成稿2/弱依赖驱动的粗路径极限/clock_free_area_drift_from_local_position_windows.tex>) `365c74861ff3a56ff3582f620aca2fede3471c7515c08c36b662115248ee75a7`
- [统一换席复算入口](<../复算/verify_handoff.py>) `80c2a5976ce610a3442e80682fbe81680e20e13c75d98e173602240a5dd4830c`
- [原普通短窗陈氏预算复算](<v200_short_chen_bracket_certificate.py>) `8362d964a7b034bbda1cfcb174fa944af40c62bdfe0aefa225871ce2cb576d3c`
- [上轮冻结回执](<v208_slow_binary_twists_and_covariance_bias_换席复放.md>) `ded98382486563442bce757e3fa3115d907a7d7fb3d069e3725b7f390e92c333`
