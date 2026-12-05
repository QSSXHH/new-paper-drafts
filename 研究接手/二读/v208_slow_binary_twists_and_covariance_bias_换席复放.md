# v208 换席复放 · 深层数位与平衡协方差

2026-12-05 GMT。第 13 篇整体列 L2 研究候选。随机分析六页稿初评强 L3，跨系统带噪观测工具列 L2 方向候选。档次为内部研究判断，同行核验与整合稿待推进。

## 第 13 篇 · 真短窗里的近顶数位和整字统计

在真实短窗 \(H\asymp N^h\) 内展开两积 CRT，得到真实差 \(a'-a=gm_ou\)。低周期子行的慢频率含 \(Qg^2ee'm_o^2u\)。沿整数 \(u\) 扫描，靠近整数的回绕项单列，其余沿用原低字支撑的二进赋值比率平均。由此得到素数臂和两次有序倒换共用的慢频率区间。在 \(h=.979\) 档，纯高带的二进制周期可逼近 \(N^{.958}\)，这一周期与筛模数是不同参数。

有理中位相叠加慢高位相时，实际 \(b\) 行上的额外相位变化至多 \(O(|\omega|H^2/N)\)，用真行内的 Abel 求和保留原相对估计。素数 Type I 则分组比较近有理格点。深位掩码在实际允许格内正平滑，截掉高频尾。复算参数容许中位标签和从第 \(.95785\log_2N\) 位附近读起的高带标签在同一个短窗同时施加。两带混合的局部标签应用对密度一的偶靶有效。

整词应用使用规定的实际外段与一段自由变化的混合高位核心。真实配对总数位和化为有限二进位加法差。Spiegelhofer–Wallner 的自然密度局部高斯估计通过有几何尾的更高位溢出项转到核心。记加数的 1 游程数为 \(M_t\)，尺度为 \(\sigma_t\asymp\sqrt{M_t}\)。在固定数量标准差以内，宽至少为足够大的 \(\log M_t\) 倍数的整数区间，对应的短窗陈氏计数保有 \(L/\sigma_t\) 相对因子。独立小核心处理联合校正滞后模类，实际端点、固定长字和低余类可以保留。这是对指定窗的表示数下界。 [二进制加法差的局部极限](https://arxiv.org/abs/2005.07167) · [经典短区间陈氏定理](https://doi.org/10.4064/aa-91-4-311-323)

独立席构造了谱障碍。在实际借位反射的例子中，\(r\) 个自由位上的联合标签产生 Rudin–Shapiro 型二次相，标签指标的加法 Fourier 一范数至少为 \(c2^{r/2}\)。小相对误差的逼近仍须支付这一量级。另一个无密集守卫的实际混合族亦有正幂范数下界。一般整字活跃相需要在原筛求和中利用联合消去，有限状态计数本身给不出所需谱界。

## 随机分析 · 协方差的样本门槛和平衡窗的谱偏差

宏观网格把同实现的位置平方增量化为鞅弦块平方，块内交叉项按二次鞅估计。任意缓慢增长的样本数足以估计真正的布朗协方差。在独立高斯位置噪声的真实有界弦族上，KMT 耦合把有限观测实验替换成带共同钟的布朗位置实验。即使已知钟和相对稀有回路并允许乱序查询，条件布朗桥每个新点只提供一个固定的方差比熵。固定样本数不能一致估计。独立回执中的离散噪声例显示，这一必要性依赖高斯观测条件。 [KMT 原文 II 定理 1](https://www.renyi.hu/~tusnady/gtpapers/gt44b.pdf#page=1) · [带噪已实现方差](https://www.princeton.edu/~yacine/twoscales.pdf)

周期回路模型中，平衡长度偏置把半径尾变成 \(c_\rho/r\)。当半径与窗口 \(H\) 同阶，它出现在平衡时刻的概率只有 \(H^{-1}\) 量级，平方增量却可达 \(H^2\)。跨回返和跨预留段的贡献在归一化后消失。相位平均给出额外矩阵
\[
   \mathcal B_F=\pi c_\rho\sum_{k\in\mathbb Z}
           |k|\,\mathbb E_Q[Q\widehat F_k\widehat F_k^*Q^{\mathsf T}].
\]
平衡二阶矩斜率为 \(\Sigma+\mathcal B_F\)，弱布朗协方差为 \(\Sigma\)。例子 \(F(u)=(\sin u,\cos 2u-\cos u)\) 给
\(\mathcal B_F=\pi c_\rho\operatorname{diag}(1/2,3/2)\)，并且周期有非零有向面积。这里的推进是平衡态权下与布朗尺度同阶的精确矩阵和相应辨识。 [既有的再生累积过程弱极限](https://web.stanford.edu/~glynn/papers/1993/GW93.pdf) · [Green–Kubo 与迭代积分](https://arxiv.org/abs/2402.13748) · [长飞行对矩的影响](https://arxiv.org/abs/1408.4479)

在 \(b_n/a^2\to\infty\) 的同一预算内，v207 的窗口样本同时给连续漂移和 \(\Sigma+\mathcal B_F\)。宏观网格另给 \(\Sigma\)，差值给 \(\mathcal B_F\)。协方差门槛只要求点数趋于无穷，先前的 \(a^2\) 量级仍对应面积漂移。

补充换席核验给出不同振幅下的结构推论。若 \(\rho\sim\kappa R^\beta\)，\(0<\beta<\alpha/2\)，设 \(\nu=(\alpha-1)/\beta\) 和 \(c_{\rho,\nu}=\kappa^\nu\alpha c_R/[(\alpha-1)\bar R]\)。在 \(0<\nu<2\) 时，闭圈相对位移 \(E\) 满足
\[
 H^{\nu-2}\mathbb E_{\rm eq}(\Delta E_H\Delta E_H^{\mathsf T})
  \longrightarrow
 c_{\rho,\nu}\nu\int_0^\infty
       \mathbb E_Q[Q\mathsf D_F(u)Q^{\mathsf T}]u^{\nu-3}\,du.
\]
截取半径比值 \([\epsilon,V]\) 后，两个尾部代价为 \(O(\epsilon^{2-\nu})\) 和 \(O(V^{-\nu})\)，跨回返边界代价为 \(O(H^{1-1/\beta})\)。截断矩在 \(\nu=2\) 时给 \(O(\log H)\)，在 \(\nu>2\) 时给 \(O(1)\)。于是非恒轨道的平方窗迹在 \(\beta>\alpha-1\) 时超线性，在等号处线性，较低振幅时亚线性。整个范围 \(\beta<\alpha/2\) 内，首层仍有原来的弱布朗极限。

## Claude 接口和可执行交接

13:53 GMT 的 Claude 记录和实际 D13A2 报告显示，稀混合、共同终态与全局逐偶推论已有独立片段。独立席查看了 RD 换基和稀侧相对质量。D13A2 保留宏观质量与有限记忆邻位，本轮深位结论处理 \(N^{.979}\) 真短窗并保留其实际端点。整字标签的谱障碍说明合成时要分别核查支持证明和解析消去。 [D13A2 实际回执](<../../chen-claude-team/agents/D13A2_v16_sparse_support/REPORT.md>)

14:14 GMT 的 Claude 判断及 D13B 实际报告显示，多底 §5 已作片段交付，转移命题在测试稿展开。D13C 日志验证了稠密、稀疏和多底三片段的输入指纹。合稿成文后按实际支持、换基和三臂联合消去逐项复核。 [D13B 回执](<../../chen-claude-team/agents/D13B_v16_coprime/REPORT.md>) · [D13C 合成日志](<../../chen-claude-team/agents/D13C_v16_merge/log.txt>)

从工作区根目录运行 `python "研究接手/复算/verify_handoff.py" "研究接手/二读/v208_slow_binary_twists_and_covariance_bias_换席复放.md" --replay`。入口先核全部文件指纹，再重跑冻结的数学脚本。已用 v205 至 v207 的 64 项指纹和十个复算脚本验证。 [统一换席复算入口](<../复算/verify_handoff.py>)

## 换席顺序

1. 用真 \(u\) 行重推不回绕与回绕部分，再核两档慢频率和中高混合的预算。
2. 复算高位正平滑、实际边界和整字高斯窗口。逐频率绝对值法的边界由独立真反射反例判别。
3. 重算长度偏置的极限测度、跨回返端点耗费和周期谱矩阵。另核粗网格的鞅平方和。
4. 核对乱序布朗桥的均值、方差和固定比值熵。执行三个复算脚本并核两份定稿和追加图页。

## 文件指纹

- [第 13 篇 6 页深层慢频率 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/slow_twists_and_whole_binary_labels_in_short_chen_windows.pdf>) `58cb7d1bbd123f525eb439086f3e5078f08e2ec4771c347b7d3c68f0b67a9268`
- [第 13 篇深层慢频率 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/slow_twists_and_whole_binary_labels_in_short_chen_windows.tex>) `b5f3c2504f35e02c8729974e0e7200bca265adc28e8c85dfdba9eb8deed6b4f5`
- [随机分析 6 页平衡窗偏差 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/covariance_recovery_and_equilibrium_excursion_bias.pdf>) `234c5886092873d371cb44c9a872914bda0b873340693193172bd4f7a55c6fb2`
- [随机分析平衡窗偏差 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/covariance_recovery_and_equilibrium_excursion_bias.tex>) `4603403c7146eea0f5d699167d047b2f20c8af90abb677e6add544bb3d478991`
- [数论作者席定稿回执](<v208_slow_twists_whole_labels.md>) `323fe52c980c692a2ec25a5816a38cafa5829cc3fdc48ebd63caaa4fa9754a32`
- [原两积行、慢频率和整字统计复算](<v208_slow_twists_whole_labels_replay.py>) `aead25f753e655b4b65f9b0895afb8557e00e53ea13fed09c846e13f56b53090`
- [混合频率、真标签谱障碍与最终冷读](<v208_true_word_fourier_barrier_and_mixed_scale.md>) `19a1a5bce12db57fb8866c13bfbdbe01efe00ce7deb457aba34e86d28973e8b1`
- [真实补码、混合频率和谱障碍独立复算](<v208_true_word_fourier_barrier_replay.py>) `0465ba807936a8c8713b3e8eed3a33887ac07dadcc81a2804c7cf31aea7665c0`
- [协方差、平衡窗偏差及乱序采样独立审读](<v208_covariance_from_positions_audit.md>) `89dcf00dbf20a37b156c040564d9c0e8d2bd2cb5d0659f4ace32fb8c7f70da88`
- [半阶 Fourier 和乱序桥回归独立复算](<v208_covariance_from_positions_replay.py>) `fee84c463ee3ed199fe9ace7785d2afaaf6897ef7b2cff9bd6fd54f7103f6ee2`
- [非格无钟面积漂移 v207](<../../新论文成稿2/弱依赖驱动的粗路径极限/clock_free_area_drift_from_local_position_windows.tex>) `365c74861ff3a56ff3582f620aca2fede3471c7515c08c36b662115248ee75a7`
- [真实间歇塔全路径 v206](<../../新论文成稿2/弱依赖驱动的粗路径极限/full_rough_recovery_on_intermittent_towers.tex>) `e941662bdb302060b0a7f134de5dd232a076828424932094f6f170546a772397`
- [Anosov 双时间观测上界 v205](<../../新论文成稿2/弱依赖驱动的粗路径极限/joint_rough_driver_recovery_with_hidden_area_drift.tex>) `dc65dcf967736ad531ac397c5261c176ceb94d259a61d12f4c3fd732c8d6c1cb`
- [第 13 篇 v1.5.0 主稿](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.5.0.tex>) `110d506f692ce44a735ba462ea753c67d87f8d9cefd72a5fe7373e8bb742e3ab`
- [真实数位带与全部借位 v207](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/unrestricted_borrow_bands_in_short_chen_windows.tex>) `e6f94b542f30f7c50ab3c5b71d7e8892c6a00b1600819ed40cf7db650a11a85b`
- [稀长位块的相对支撑 v205](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/relative_sparse_blocks_in_short_chen_windows.tex>) `5d3a8f981e95d2d93bafab2dd0c66547071280255120e68b922c7e2a1f3b0130`
- [原外乘子奇平方真行 v204](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/additive_middle_digits_in_short_chen_windows.tex>) `cf63ec5117d853a06612284014f80b9578e0a9f27e25bb877879858729ae3f90`
- [原筛正括号复算](<v200_short_chen_bracket_certificate.py>) `8362d964a7b034bbda1cfcb174fa944af40c62bdfe0aefa225871ce2cb576d3c`
- [上一轮共同换席证据](<v207_unrestricted_borrow_and_clock_free_area_换席复放.md>) `a8846eecf728687adb4ecc845197aea5071d8ee96e026a034d81d2df183b954d`
- [Claude GC1 多底冷读](<../../chen-claude-team/agents/GC1_coprime_coldread/REPORT.md>) `49ef4a93549e48e0da7d6c43aac3f6b361b39337419c5c79c96555b9afe5c0d7`
- [Claude GC2 多滞后冷读](<../../chen-claude-team/agents/GC2_lags_coldread/REPORT.md>) `8299fdae63158f2045e573a7c802b18b40097778d1bd0896cf5759318f342d65`
