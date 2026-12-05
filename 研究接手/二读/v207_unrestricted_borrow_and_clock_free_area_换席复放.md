# v207 换席复放 · 全借位数位带与局部面积漂移

2026-12-05 GMT。第 13 篇整体为 L2 研究候选。无回返时钟的七页随机分析稿初评强 L3，匹配的观测工具为 L2 方向候选。两档为项目内评，外部同行核验仍待进行。

## 第 13 篇 · 真短窗内保留全部借位路径

把任意联合掩码写成各个分离数位带上的有限 Fourier 展开。每带的基字符提升为真实整数上的周期函数后，Fourier 一范数只付对数因子。总读位数为 \(W\)、联合字密度为 \(\beta\) 时，主要代价是 \(2^{W/2}\sqrt{\beta}\)。对齐的额外长字全部直接由区间谱处理。将相对消去界正规化后，原三臂的预算只要求 \(W+2F+\log_2(1/\beta)<\mu\log_2N\) 的明确余量，其中 \(F\) 是固定普通位数。\(N^{.979}\) 档的 \(\mu=.001\)，\(N^{.990}\) 档的 \(\mu=.009\)。两个指数沿用已核原筛层和两条倒换。

一位真实守卫固定每带入口。内部条件允许全部借位路径，用 v199 的终态相对质量处理实际出口。对一个固定位置、宽 \(.00055\log_2N\) 量级的自由中带，带内变化数未达支持定理所需固定门槛的偶靶至多 \(O(X^{1-.00055+o(1)})\) 个每二倍尺度。满足各自闭路群全支持时，密度一的偶靶在实际 \(N^{.979}\) 短窗内可同时规定低字、相容稀长字与两腿独立的局部数位标签。这里的标签是带内窗口。恒定外段和保护位条件下另有整词联合标签推论，同一个交替内带可控制数位和及校正滞后。数位和分量在 v206 的固定即时复位路径上可以只有一个值。 [公开的单素数词统计](https://arxiv.org/abs/1511.02068)

独立论证把真实外边界分解为有限记忆与借位纤维。每段有界宽度自由位的非零标签质量经卷积合并后有一致下界，因为支持集合至多 \(|G|-1\) 次严格增长。纤维并集可同时保留真正不同的借位路径和重叠的外部字约束。相反，一个长段在共同真入口、出口与末端记忆下就能出现一个可达标签只占 \(2^{-\lfloor\sqrt K\rfloor}\) 比例的例子，因此仅有普通条件正密度或仅有可达性不能替代真实标签质量。

## 随机分析 · 无钟位置窗口直接辨识连续漂移

对非格的真实重尾悬浮，平衡定向使稀有长回返的有向面积从有限窗期望中消失。使用在实际子段起点锚定的 Chen 分解，避免对平衡初始长回返的绝对位置另假设可积性。剩下的期望窗口面积为 \(H\Gamma+O_M(1)\)。这里 \(\Gamma\) 是短闭路平均面积与有限记忆弦的反对称滞后和之和，再除以平均返回时间。小窗内反复采样的噪声平均、随机起点平均和返回时钟的重尾截断共同给出估计。证明只读位置，漂移统计无需回返标签、时间单位相位、平均返回时间和脉冲模板。 [Green–Kubo 型面积漂移](https://doi.org/10.3934/cpaa.2026046) · [再生粗路径的面积异常](https://arxiv.org/abs/2101.05222)

设 \(a=n^{1-1/\alpha}\)。同一方法达到 \(b_n/a^2\to\infty\)，并可和稀有面积恢复组合得到整条粗提升。一个实际非格移动平均例的漂移完全由跨回返相关产生，仍有相同的自适应采样下界。对固定相关长度，这给一致性的精确门槛。允许相关长度无界时，每个有限观测地平线都有两个模型在整段无噪首层位置上同分布，归一化布朗协方差相同而连续漂移相反。这个量词是对整个相关长度类别的一致性障碍。固定相关范围仍可识别。相同采样门槛传到稿中的有界光滑慢方程。 [粗路径逆问题的观测设定对照](https://arxiv.org/abs/1407.2768)

补充核验给出对称二阶矩的不同边界。取留有非零正弦基频的可见长闭圈，叠加独立中心短弦。在平衡起点，长度 \(R\asymp H^{1/(\alpha-1)}\) 的首顶棚出现概率 \(\asymp H^{-1}\)，循环半径与 \(H\) 同阶。对在完整长圈内且距末端至少 \(H\) 的起始相位求平均，平方增量下界为 \(cH^2\)，这样的相位在长圈里占固定正比例。对角符号让闭圈与短弦的交叉期望为零。短弦的平衡窗平方均值本身为 \(H\E |Z|^2/\bar R+O(1)\)，所以整个平方窗口每单位时间均值的下极限严格超过真正布朗协方差的迹。首层的归一化闭圈仍在概率下统一趋零，因为回返最大半径为 \(O_{\Prob}(a)=o(\sqrt n)\)，且平衡初屋顶长度有限几乎处处。这一核验说明有向面积的条件抵消不能直接搬到普通协方差估计。

## Claude 合稿进度与接口

Claude 的 13:12 GMT 判断记录给出 v1.6 的三个职责。当前工作区已经能读到稠密、稀疏支持和多底的实稿片段。D13A1 记录了有充足混合的共振表覆盖与 D4 均匀分量的精确筛查。D13A2 已写出共同终态、稀侧相对质量与精确模数判据的片段。D13B 已核当前多底来源与守卫 \(R\mid s\)，并把完整循环范数转移拆成实际所需的证明步骤。本轮提供合稿以后可以单独复算的短窗密度一应用，术语和假设仍须与最终片段核对。 [稠密席日志](<../../chen-claude-team/agents/D13A1_v16_dense/log.txt>) · [稀疏支持席日志](<../../chen-claude-team/agents/D13A2_v16_sparse_support/log.txt>) · [多底席日志](<../../chen-claude-team/agents/D13B_v16_coprime/log.txt>)

## 换席顺序

1. 复算个别数位带的频率提升与位置实际偏移，检查高频归一化中的 \(W,F,\beta,\mu\) 和两档原筛余量。
2. 分开核典型偶靶的内部标签、恒定外段的整字推论和长段可达但标签极稀的反例。例外计数依实际二进制变化数。
3. 检查锚定的面积分解与平衡返回奖励，独立核对采样顶点、复制预算及有界依赖奖励的重尾截断。
4. 复建移动平均的公共布朗项、跨返回面积和熵链。对任意观测时域，核对反例的真实起始长度偏置和有限段联合分布。
5. 查两篇冻结定稿、三份复算和图谱追加页的路径与指纹，在已有的 PDF 图谱备份上核对原页。

## 文件指纹

- [第 13 篇 6 页数位带 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/unrestricted_borrow_bands_in_short_chen_windows.pdf>) `ef523da8afe30d0758c5b5bb109ce90e8ab1053cd561ac3fa87a8ab6da9f54af`
- [第 13 篇数位带 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/unrestricted_borrow_bands_in_short_chen_windows.tex>) `e6f94b542f30f7c50ab3c5b71d7e8892c6a00b1600819ed40cf7db650a11a85b`
- [随机分析 7 页无时钟面积 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/clock_free_area_drift_from_local_position_windows.pdf>) `6367751be92d2e9360964ea4f373d1f9fd799b1ffa58a27269ae0117b882558d`
- [随机分析无时钟面积 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/clock_free_area_drift_from_local_position_windows.tex>) `365c74861ff3a56ff3582f620aca2fede3471c7515c08c36b662115248ee75a7`
- [数论作者席回执](<v207_unrestricted_borrow_bands.md>) `7283e3be96fadf6924d04a194b3df945a960c763e833d2158b490c30016d9cad`
- [分带 Fourier 与真实借位作者复算](<v207_unrestricted_borrow_bands_replay.py>) `0fcf5b4498e288ec633e319debf0930fe11607c5769d6042d62c23143c7861a9`
- [自适应路径纤维独证及定稿冷读](<v207_adaptive_fibre_support.md>) `f694d0eb46526dafeec1ef410360adb351881de18091c66cf95c38691dce7147`
- [卷积、稀标签和数位带独立复算](<v207_adaptive_fibre_support_replay.py>) `f12582d244eb12719b6ed2dc3c98e318599ef28ae37204ab5ab1337f886b42b3`
- [无钟窗口面积、匹配门槛及反例独立审读](<v207_nonlattice_local_statistics_audit.md>) `9fca2c64a556df903036ba327751afbbc39613c1fda67cd8279dc39e621d7c92`
- [移动平均、锚定和 Palm 边界独立复算](<v207_nonlattice_local_statistics_replay.py>) `789ee8fc8a0dc747fb35b0bcdf64b21055e88492d568023588008dbcbe978d3f`
- [真实间歇塔的全粗路径恢复 v206](<../../新论文成稿2/弱依赖驱动的粗路径极限/full_rough_recovery_on_intermittent_towers.tex>) `e941662bdb302060b0a7f134de5dd232a076828424932094f6f170546a772397`
- [连续漂移的自适应熵界 v205](<../../新论文成稿2/弱依赖驱动的粗路径极限/joint_rough_driver_recovery_with_hidden_area_drift.tex>) `dc65dcf967736ad531ac397c5261c176ceb94d259a61d12f4c3fd732c8d6c1cb`
- [非重复面积的稀采样 v204](<../../新论文成稿2/弱依赖驱动的粗路径极限/sparse_sampling_of_nonrepeating_area_profiles.tex>) `d6c426300519021d4df04c53bbe5a8bf34235b950213cb4a750236a14cbee949`
- [第 13 篇 v1.5.0 主稿](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.5.0.tex>) `110d506f692ce44a735ba462ea753c67d87f8d9cefd72a5fe7373e8bb742e3ab`
- [真实密集借位簇 v206](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/burst_bridge_controls_in_short_chen_windows.tex>) `dbc82a3142d576c79c014cd84df6706fc7b47d7ce35b8126e49ec42504d5cfdb`
- [真实短窗的相对稀位块 v205](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/relative_sparse_blocks_in_short_chen_windows.tex>) `5d3a8f981e95d2d93bafab2dd0c66547071280255120e68b922c7e2a1f3b0130`
- [真实物理格和终态相对质量 v199](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/binary_local_chen_by_physical_cells.tex>) `1d7f3912df404eed9d3c61bf0371fb3a1e2bfd055cd28df881da6d273e7d0b67`
- [原筛正括号复算](<v200_short_chen_bracket_certificate.py>) `8362d964a7b034bbda1cfcb174fa944af40c62bdfe0aefa225871ce2cb576d3c`
- [上一轮换席证据](<v206_burst_bridges_and_full_rough_towers_换席复放.md>) `25304984266170ce60e1c40cb4772c2739a7f0560cb56a5fa6032bea579bc49a`
- [Claude GC1 定稿审读](<../../chen-claude-team/agents/GC1_coprime_coldread/REPORT.md>) `49ef4a93549e48e0da7d6c43aac3f6b361b39337419c5c79c96555b9afe5c0d7`
- [Claude GC2 定稿审读](<../../chen-claude-team/agents/GC2_lags_coldread/REPORT.md>) `8299fdae63158f2045e573a7c802b18b40097778d1bd0896cf5759318f342d65`
