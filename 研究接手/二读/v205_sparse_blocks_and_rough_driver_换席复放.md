# v205 换席复放 · 稀位块与普通粗路径辨识

2026-12-05 GMT。第 13 篇维持 L2 研究候选。随机分析的七页专题稿初评强 L3，联合观测方法列 L2 方向候选。两档均为项目内评。数论的同题外部冷读仍在进行，随机分析新稿尚待外部同行核验。

## 第 13 篇 · 支撑敏感的真实短窗

在真实双 CRT 的两份积同余内，按 \(v_2(u)\) 平均 \(a'/a=1+gm_ou/a\) 的单位比值。离开共振，原二次式保有低权均值的平方，真共振与对角依赖支撑二阶矩。独立推导进一步把共振项精确分到模 \(M/Q\) 的低字纤维。对于锁定单一低字，\(M=Q^2\) 时可以用两因子权完全吸收相位，在真实积窗和非平凡奇 CRT 模下仍有相干和。这个反例给出一般带权真行所能提供的边界。

每个连续位块对应一个圆弧。将左右腿的真圆弧向内缩到共同对齐格后，低频只留下高位条件的常数密度。边缘损失在每个真实低类单独估计。用 v204 原来的 \(Y=N^{.31}\) 筛差，短窗 \(H\ge N^{.979}\) 时允许固定整段增长低字到 \(Q\le N^{.001}\)，并接满足导体尺度的多个中位块。中段条件密度至少为 \(N^{-.0004}\) 时仍得到 \(\rho_0\gamma H/\log^2N\) 量级的逐偶下界。在 \(H\ge N^{.990}\) 档，同一方法的联合密度门槛为 \(N^{-.008}\)。若同时钉住两腿，真实借位把相容性化为两态自由间隔的乘积，所以可对每个实际 \(N\) 直接判空和计密度。

独立席另给出有限记忆表的桥位可达群。固定低字和高端后，通过孤立的真实转折可实现一个显式有限群陪集，对任意有限滞后给出了精确的局部控制。另证范围是有足量孤立转折及相容端点的目标族。全偶数的稀位块与活跃数字相的联合筛是下一道结构检验。 [数字素数权的相关公开背景](https://arxiv.org/abs/2611.37382)

## 随机分析 · 可辨的粗路径与连续面积漂移

记 \(a=n^{1-1/\alpha}\)。把稀有闭圈的随机短包与少量等距宏观点合并，在 \(O(a\log n)\) 个带噪位置内恢复中心化连续增强以及截断后的有序面积填充。连续部分的比较发生在同一条潜在轨道上，并在粗路径变差下收敛。短返回时钟的截断二阶矩、反向鞅粗网格及有界 coboundary 的面积恒等式给出这一步。截断的中心路径在每个 \(q>1\) 的 \(q\)-变差下恢复，固定紧根范围的有限标记可达到预先指定的精度。

给每个有界预留时段插入闭合脉冲，同时保持快状态、返回钟和稀有回路不变。连续漂移变化量为固定非零量，任意 \(b_n\) 个自适应噪声位置的实验熵至多 \(C b_n/a^2\)。给定共同快状态与返回钟仍有该界。只要 \(b_n/a^2\) 沿子列有界，一致恢复完整连续增强就不可能。在给定模型和返回钟的脉冲族里成对采样达到 \(b_n/a^2\to\infty\) 的门槛。李括号全零的慢方程对这项歧义无感。有界场 \(\partial_u\) 和 \(\tanh(u)\partial_v\) 则给出严格正的末值差，因此同一个观测下界落实到实际慢方程。 [半鞅粗路径变差估计](https://arxiv.org/abs/1704.08053) · [装饰极限](https://arxiv.org/abs/2312.15734) · [离散半鞅的粗 Hoff 提升](https://arxiv.org/abs/1310.4054)

## Claude 冷读与合稿依据

对照 GC2 在 13:08 GMT 的冷读，本项目核对了逐偶二进制多滞后研究稿当前的两处引用。终端 \(U^2\) 式的系数可直接按 \(2^{2L}\) 个保留端状态以三角不等式合并，故相位本身仅付依赖滞后集的常数。终端指示函数的 Fourier 一范数是后续条件化时的独立代价。稠密段的不同非零特征只需单对的 \(H_N\) 窗口假设，应把 IV 4.55(i) 的常数选择和 4.59 的交叉项证明应用在这一对上，同时保留两个原筛方向。GC2 的冷读覆盖稠密段结构，底层 II 的消去仍须逐步核验。第二路合稿按共同端态供给整数支撑、GA2 接稀侧、GA4 接稠侧、IV 接非共振对来组织。先检查四者参数和输入重合，之后给出一套完整独立证明。 [GC2 原报告](<../../chen-claude-team/agents/GC2_lags_coldread/REPORT.md>)

另在核原稿窗口入口时查出一个独立的量词笔误。IV v1.5.0 第 6868 行把 Thue–Morse 的单个反射靶强相干写成了平均式。取 \(P=2^\rho\)、\(\varphi_1=\varphi_2=(-1)^{s_2}\) 时，\(c=P-1\) 给出 \(\Psi_c\equiv(-1)^\rho\)，所以该固定靶的 \(U^k\) 为一。对 \(c\) 的平均由前一引理的右边上界。直接枚举 \(P=8\) 得 \(c=0\) 的 \(U^2\) 四次方为 \(1/4\)，八靶平均为 \(1/2\)。汇合稿中的示例应保留「一个锁定靶可有完全共振」这一正确量词。原引理的 Cauchy–Schwarz 证明仍给出所需平均界。复算时可用 \(P^{-3}\sum_h(\sum_x\Psi_c(x)\Psi_c(x+h))^2\) 直接核验。

GC1 在 13:12 GMT 核对了互素多底合稿的实际定稿。两份记录的散列分别钉到 v190 已核版 \( \mathtt{B0FCA578}\) 和该定稿 \(\mathtt{81DD6CF3}\)。v190 合并回执记录末次改动为参数式换行。旧版与终稿的逐字节差异待核。GC1 自行读了后者，对两条真 CRT、25 条 Type II 指数约束和正筛括号有独立核对，同时把循环范数转移中需要展开的条带记账、立方顶点进位和量词顺序列为审读保留项。 [v190 合并回执](<v190_coprime_chen_and_smooth_srbtangents_换席复放.md>) · [GC1 原报告](<../../chen-claude-team/agents/GC1_coprime_coldread/REPORT.md>)

CRT 守卫的补充可直接写入合稿。两项均满足 \(ab,a'b\equiv c_0\pmod R\)，且 \(c_0\) 是单位，因此 \(a'\equiv a\pmod R\)。在 \(a'-a=g m_o s\) 且 \(g m_o\) 为 \(R\) 的单位时，得到 \(R\mid s\)。在 Cauchy 展开的所有非对角真实行上先做 \(s\) 的素因子赋值截断。对每个大 \(p\) 幂，被截去的非零整数在 \(|s|\ll U\) 内至多 \(O(U/p^j)\)，原行都有共同长度上界，故先截断就有统一幂节省。之后只在非负几何包络中放宽 \(R\mid s\)。若保留这一步长，线性扫描的模分母下界相应为 \(M/(R|h|)\)，固定 \(R\) 只影响常数。两份真实同余与积区间一直保留到取非负包络。

公开先例已按作者材料核明。Müllner–Shubin 的 CIRM 幻灯片第 21 页陈述了对同一个素数同时指定任意固定多个互素底数位和、误差有幂节省的结果。第 13 篇的多底主张应落在固定偶靶的互补两腿、带联合筛权的消去及两次真实倒换。Claude 已安排三席起草 v1.6 的稠密、稀疏和多底三部分，细写转移证明由多底席负责。 [Müllner–Shubin 作者幻灯片第 21 页](https://www.cirm-math.fr/RepOrga/3213/Slides/Shubin-slides_8.pdf#page=21) · [2026 年 Steklov 报告](https://www.mathnet.ru/eng/present52310)

## 换席顺序

1. 从 v204 的真实 CRT 行复建实际相位。对照两种单位纤维界，再核单一低字在 \(M=Q^2\) 的真共振反例。
2. 运行两份数论复算，逐一重算原三臂的严格余量、真实带借位配对和圆弧的内缩损失。有限记忆可达群独立复算在同一入口，按其实际孤立转折假设验收。
3. 复建物理时钟的截断二阶矩与反向鞅的块面积。用程序核两个网格预算和原 Gordin 面积项，再直接检查有界闭环、共同快状态下的熵链与括号读出。
4. 对照下列 SHA-256 和独立席的定稿指纹。两张思路图以本轮之前的原页为底稿增加一页。两边 README 的 TeX 与 PDF 索引链接到对应原路径。

## 文件指纹

- [第 13 篇 5 页稀位块 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/relative_sparse_blocks_in_short_chen_windows.pdf>) `ae9a7a65c7f6962085f039102001b38a360cb87c44eadc48d82c8e05317c8374`
- [第 13 篇稀位块 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/relative_sparse_blocks_in_short_chen_windows.tex>) `5d3a8f981e95d2d93bafab2dd0c66547071280255120e68b922c7e2a1f3b0130`
- [随机分析 7 页联合恢复 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/joint_rough_driver_recovery_with_hidden_area_drift.pdf>) `04429445072f1a68fda749fcfd3236e854ff5c3a0e503c78e9f67a42ed4c536d`
- [随机分析联合恢复 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/joint_rough_driver_recovery_with_hidden_area_drift.tex>) `dc65dcf967736ad531ac397c5261c176ceb94d259a61d12f4c3fd732c8d6c1cb`
- [数论作者席回执](<v205_relative_sparse_blocks.md>) `08100ed7e271c8b7b5a29c0bb42349e00a31b59494a3c0ac83cfed1a05842700`
- [相对余量与真实借位复算](<v205_relative_sparse_blocks_replay.py>) `4207d8b956d7ec56e0caaff59cef1b8cf31127f23da19fa93d850e6c35f4b054`
- [真实 CRT 独证、有限记忆可达群和定稿审读](<v205_density_relative_rows_and_lag_controls.md>) `a524b6df1f96930ef9c83fe7dc4ac09ce239f7db4125d8c6713899f90c03f5f5`
- [相对真行和有限记忆独立复算](<v205_density_relative_rows_and_lag_controls_replay.py>) `4857dee4c586adef4162952493901306ce2e0b194472eceb1ff6198ea8a9df6d`
- [联合采样、漂移上下界和慢方程独立审读](<v205_joint_sampling_and_hidden_drift_audit.md>) `269fb862f22560daa83587a929bef008d88db334101d320ce6fecfc52b99517e`
- [连续增强网格和面积公式独立复算](<v205_joint_sampling_replay.py>) `e8a36c94b885854607937fee91cab8fbf4b3d10e4e4e396a9259e9346e45adec`
- [非重复有序面积填充 v204](<../../新论文成稿2/弱依赖驱动的粗路径极限/sparse_sampling_of_nonrepeating_area_profiles.tex>) `d6c426300519021d4df04c53bbe5a8bf34235b950213cb4a750236a14cbee949`
- [保体积 Anosov 悬浮与装饰极限](<../../新论文成稿2/弱依赖驱动的粗路径极限/area_profiles_main_v7.tex>) `92cf5176f93ab1a99277d94255f10b312b8607b7718c5a7afa00ce4d59a4bfad`
- [第 13 篇 v1.5.0 主稿](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.5.0.tex>) `110d506f692ce44a735ba462ea753c67d87f8d9cefd72a5fe7373e8bb742e3ab`
- [原筛奇平方完成 v204](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/additive_middle_digits_in_short_chen_windows.tex>) `cf63ec5117d853a06612284014f80b9578e0a9f27e25bb877879858729ae3f90`
- [增长乘法谱周期权 v203](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/multiplicative_fourier_masks_in_short_chen_windows.tex>) `bf7d93342f0b60bd32bb8067f7793cb4e7d5461f28f7ce619090ff883a717ec5`
- [实际短窗两条原倒换 v200](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/short_chen_switches_and_conditional_rows.tex>) `2c39a2bf8ef603dac69871c5ba2919fca33e0c981412bdeaaab087052adcfce3`
- [原正筛差证书](<v200_short_chen_bracket_certificate.py>) `8362d964a7b034bbda1cfcb174fa944af40c62bdfe0aefa225871ce2cb576d3c`
- [上轮中位与非重复面积的换席复放](<v204_middle_digits_and_nonrepeating_profiles_换席复放.md>) `106016ef8c19bc9f42e3169fdfd5aa8e6c9c9ecdc1f4876edd859544d98a9da6`
- [GC2 所核全滞后研究稿](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/all_binary_lag_parities_chen.tex>) `e2e8e814a2ab62da9738314ce4bfcd2b154974dc62d7837f65c04dde571d29c9`
- [Claude GC2 冷读报告](<../../chen-claude-team/agents/GC2_lags_coldread/REPORT.md>) `8299fdae63158f2045e573a7c802b18b40097778d1bd0896cf5759318f342d65`
- [GC1 所核互素多底定稿](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/coprime_base_chen_representations.tex>) `81dd6cf3f68830ab4ba437acffbab687566a35711dcef714d63be770600cd5e4`
- [Claude GC1 冷读报告](<../../chen-claude-team/agents/GC1_coprime_coldread/REPORT.md>) `49ef4a93549e48e0da7d6c43aac3f6b361b39337419c5c79c96555b9afe5c0d7`
- [v190 互素多底的版本交接](<v190_coprime_chen_and_smooth_srbtangents_换席复放.md>) `68ba635743b17348ef6df8bb4d8633a23ad7e7c2bb14ae81104395c8dedeb61f`
