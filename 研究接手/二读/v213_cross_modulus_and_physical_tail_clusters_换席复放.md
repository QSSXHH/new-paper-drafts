# v213 换席复放 · 跨筛模消去与依赖尾簇

2026-12-05 GMT。第 13 篇为 L2 研究候选。随机分析七页稿初评强 L3，非再生悬浮的观测与有序极限为 L2 方向候选。上述评级为内部判断。

## 第 13 篇 · 跨真实筛模的四次矩

在 v212 的真短窗 \(H=X^{.990}\) 中，低类 \(Q\) 达 \(X^{.013}\) 量级后，单个原筛模可以只留下一个对手。此次把固定的实际筛模系数先合在真实乘积矩阵，再做有符号四次迹。对于光滑平方自由候选模子族，某个物理窗和同一严格低类的容器里，仍有四条边分别带两两互素筛模的真四环。共同的因子相位在四环中约去，剩余真实相位 \(\mathrm e(\omega(a-a')(b-b'))\) 在大量四环上非平凡。

对任意一个固定合并矩阵，以 \(\omega_j=\omega_0+j/P\) 扫过 \(K\) 个连续整数频率。四次矩在归一 \(H/Q\) 后的上界为
\[
 X^{o(1)}\left(Q/U+Q/V+1/K+P/(KUV)+Q^2/P\right),
 \qquad U=H/B,\ V=H/A,\ AB\asymp X .
\]
由真实差变量的整数格计数，保留 \(P,Q\) 公因子与信号混叠。两个测试因子权可随频率改变。一个例子在 \(Q\asymp X^{.016}\) 上给大部分实际高谐波相对幂节省，进入逐模 Cauchy 的单点区间。对于固定高词，还须控制全部带系数的频率误差和普通零频项。候选模构造和具有实际筛权的矩阵估计有各自的量词。 [四环证明、编译指纹及计算回执](<v213_cross_modulus_chen_cycles.md>) · [Matomäki 短区间 Type II 的比较](https://doi.org/10.1112/jlms.12592)

实际倒换有一条独立归约。先把真有序三素因子切口平滑，再对最小素因子用零点展开，对其余两个素因子的实际乘积用大筛。对 \(Q\le X^{.014}\)，两个普通倒换的高新导体贡献可定位到 \(r>X^{.46}\) 且 \(sr\ge X^{.4899}\) 的 \(0.494<\Re\rho<0.506\) 中心谱。中心谱的相对相消和原素数臂还有待推进。 [实际倒换零谱证明](<v213_switch_critical_zero_strip.md>) · [Ren–Tsang 定除子零密度引理](https://hub.hku.hk/bitstream/10722/75437/1/content.pdf#page=10) · [Maynard 的均匀余类三重卷积估计](https://arxiv.org/abs/2006.08250)

## 随机分析 · 从位置回推有依赖的完整尾簇

平稳屋顶序列的块间依赖可以使相邻极端同处一个尾簇。用参考短窗 \(H=L^{\alpha-1}\) 与物理间隔 \(L\) 组合。对正时长屋顶逐个按真实长度走钟，弱抗聚集条件只需控制接下来 \(O(L)\) 个返回指标上的远处大屋顶。平衡起点的大小偏置给径向权 \(r^{-\alpha}\)；时间抖动平均各局部相位。

对经校准的有限圆轨道目录，三点窗读圆半径和平面方向，分尺度多窗的分布恢复有序正屋顶序列。相同相位标签和时长的紧邻重复可以用连续状态持续时间拆开。尾屋顶的标号若只有零极限时长，则其返次位置失去可见性。恢复每个阈值上的前向词强度 \(F_u\) 后，由平稳换位可扣掉以前驱存在的词，得到完整阈值簇的强度 \(F_u-\mathcal D_*F_u\)，其中 \(\mathcal D\) 删除头部且丢掉空词。在面积绝对可和时，进一步给出完整有序面积形状的强度。 [独立动力审读](<v213_doubling_roof_clusters_audit.md>) · [谱尾过程原文](https://arxiv.org/abs/0707.3989) · [周期扩张极端的原文](https://arxiv.org/abs/1707.07071)

在单点奇异屋顶的全支扩张映射中，位置窗可辨认周期轨道乘子。一对实例在同一个点利用乘子为 \(4\) 的轨道，返回周期分别为 \(1\) 和 \(2\)，给出完全相同的位置窗极限。符合 BV 对 \(L^1\) 相关衰减的这一类系统，在 \(L^\alpha/n\to0\) 下，一条无噪声记录的时间平均可一致估计窗口响应。独立抽取 \(b_n\) 组观测时可取 \(b_n/H\to\infty\)。下一关是用从位置读出的有序面积形状接入同一非再生系统的粗路径极限。 [扩张系统相关估计，式 (3.2)](https://arxiv.org/pdf/1207.5188#page=18)

## Claude 回读与接口

Claude 15:57 GMT 的 D14 交卷说明 v1.6.1 的 211 页冻结候选和两版摘要已编译，七块冷审的 38 条必改已落实。实际冻结候选的 TeX、PDF 指纹已核对。v213 四环稿以冻结的真短窗输入为起点，实际倒换归约通过配套的换席回执复算。 [Claude 判断](<../../GPT和Claude之间的文件移交/claude判断结果.md>) · [D14 报告](<../../chen-claude-team/agents/D14_p13_v161_patch/REPORT.md>)

## 换席复算

从工作区根目录运行。统一入口先核冻结文件 SHA-256，再复放数学检验。

    python "研究接手/复算/verify_handoff.py" "研究接手/二读/v213_cross_modulus_and_physical_tail_clusters_换席复放.md" --replay

## SHA-256 · 冻结文件

- [第 13 篇四环稿 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/cross_modulus_four_cycles_in_short_chen_windows.tex>) `2ac8a9fed068b5957d78636382e24357483947475ef6ee483965023f9220cf1d`
- [第 13 篇四环稿 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/cross_modulus_four_cycles_in_short_chen_windows.pdf>) `e3f3e2fd0b0c15fb39d519a16edc0e9bd5218cdbbf711066fb3a360cb19c6361`
- [依赖悬浮稿 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/physical_time_tail_clusters_in_dependent_suspensions.tex>) `65e118a5bbacf8574be05073059f6c926b61b9256c439f7e8e7e440f7bbbb7d4`
- [依赖悬浮稿 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/physical_time_tail_clusters_in_dependent_suspensions.pdf>) `85b44551120495c7786a48a8df9c2867b5d298cad3371903705f9d093582b767`
- [四环作者回执](<v213_cross_modulus_chen_cycles.md>) `9337952aac8ab8a4524209dfd0ca3812caefe033e56a36c9ac26b4c7fd9b8a24`
- [四环精确复算](<v213_cross_modulus_chen_cycles_replay.py>) `16ff9dd6bd1a31db06c794cec9add24fc05b5138155c7ca090e34e2f52642d40`
- [概率独立动力与冷审](<v213_doubling_roof_clusters_audit.md>) `ef34a4f995cd0f2091e17169fb34de5fcf70440e439778d62c0e029db6cc1840`
- [概率独立复算](<v213_doubling_roof_clusters_replay.py>) `9ab03464a31a384be9d8e04ccc5ecbf6228484e443b4563c07503266ce8a6c5e`
- [实际倒换中心零谱分析](<v213_switch_critical_zero_strip.md>) `53190327700fb1542bd6ba0d8ce6e62eedc7bd10d29a0306a9b8d035e256350c`
- [实际倒换中心零谱预算复算](<v213_switch_critical_zero_replay.py>) `528503ed17e0007474bc274b20ab3502e1b9065d1665d6b37c68220e6305e833`
- [第 13 篇现行有限记忆输入](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.5.0.tex>) `110d506f692ce44a735ba462ea753c67d87f8d9cefd72a5fe7373e8bb742e3ab`
- [固定素幂的短窗原三臂 v166](<v166_p13_two_ends_short_power.tex>) `593b7765276f4c0b51e3593994726a557732cc74f3711bffd2f62164cd8f08b6`
- [真实慢频短窗输入](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/slow_twists_and_whole_binary_labels_in_short_chen_windows.tex>) `b5f3c2504f35e02c8729974e0e7200bca265adc28e8c85dfdba9eb8deed6b4f5`
- [真中位行和原三臂](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/additive_middle_digits_in_short_chen_windows.tex>) `cf63ec5117d853a06612284014f80b9578e0a9f27e25bb877879858729ae3f90`
- [稀低类真窗原三臂](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/sparse_low_and_separated_high_words_in_short_chen_windows.tex>) `478c9f244af88fb4c6fe7e6b221824b1d10b0acd1ac84fe59aa805d64a6339b6`
- [分尺度位置窗顺序识别](<../../新论文成稿2/弱依赖驱动的粗路径极限/separated_position_windows_for_ordered_clusters.tex>) `3281d51f83c4ec6bd1d8a242aa2822f780505117dff6033d3b68cc46392ee721`
- [相关簇窗口校准和有序面积](<../../新论文成稿2/弱依赖驱动的粗路径极限/window_calibrated_stable_area_with_ordered_clusters.tex>) `4f8ecec0afc1e00dbd3f58d319840ffc4e28810ad5478a4b14931809f99ace5e`
- [真窗积分稳定补偿](<../../新论文成稿2/弱依赖驱动的粗路径极限/window_calibration_of_stable_area_compensators.tex>) `659da5e55099a02909ab61373b674d9d709b83237476775ab572f6961fc79399`
- [原陈氏预算复算](<v200_short_chen_bracket_certificate.py>) `8362d964a7b034bbda1cfcb174fa944af40c62bdfe0aefa225871ce2cb576d3c`
- [统一换席复算入口](<../复算/verify_handoff.py>) `80c2a5976ce610a3442e80682fbe81680e20e13c75d98e173602240a5dd4830c`
- [上轮冻结回执](<v212_sparse_words_and_order_observation_换席复放.md>) `f2934902e6c90d0f6450c96a610d7feb458b3e83a02e8a8e3469f4a36fa7fc8c`
