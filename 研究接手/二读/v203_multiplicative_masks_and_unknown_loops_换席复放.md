# v203 换席复放 · 乘法频谱与未知闭回路

2026-12-05 GMT。第 13 篇继续列 L2 研究候选。随机分析专题稿初评强 L3，有限观测与辨识工具列 L2 方向候选。分级来自项目内审，外部同行核验待完成。

## 第 13 篇 · 增长周期权的真实短窗三臂

用二进单位群 \((\mathbb Z/M)^\times\) 展开真实周期权 \(w\)，保留相对密度 \(\rho=\mathbb E |w|\) 和乘法 Fourier 一范数 \(L(w)\)。低导体预算使用每个系数绝对值至多 \(\rho\)。截断与大导体才支付 \(L(w)\)。在 \(H\ge X^{.979}\) 与原奇模层 \(D=X^{.477}\)，对于 \(M\le X^\alpha\)、\(L(w)/\rho\le X^{\lambda+o(1)}\)，条件是 \(0\le\lambda<.002\) 且 \(\alpha+2\lambda<\mu/6-.042\)。素数臂取 \(\mu=1\)，两条真正有序倒换各取 \(\mu=1/3\)。三臂余量由原两有序素因子范围给出。稠密任意周期权可取 \(M\le X^{.004-\epsilon}\)。真正的乘法对数区间权据相对一范数可在素数臂取到 \(X^{.12}\)。当其真反射也满足同界时，三臂的例子可取到 \(X^{.012}\)。这两个数字是二进权周期范围，筛的奇模层仍为 \(X^{.477}\)。

在任意充分大偶靶上，令 \(S=2^j\le N^{.002-\epsilon}\)。固定任意奇低字模 \(S\)，再在 \(R_1\le S\) 的二进上位商中指定一个固定正比例的弧，得 \(\gg H/(\varphi(S)\log^2 N)\) 个真正短区间表示。两个上位弧如经真实反射后相容且相交占固定正比例，仍同样成立。取 \(R_1=S\) 的半弧即可指定深度接近两倍的一个普通上位。方法在低字余类上把真实乘法线性化为商的加法，因而维持相对一范数。这一应用与把所有低字逐项求和有实质区别。短区间对数误差的对照参考适用于单个有界复杂度扭相。当前工具在原奇模平均及两条原倒换上使用同一个反射权，保持相对密度预算。 [Matomäki 等的短窗扭相定理](https://arxiv.org/pdf/2610.09567#page=2) · [Menon 的数字素数相对 Gowers 定理](https://arxiv.org/pdf/2611.37382#page=3)

论文内的近幂应用允许 \(N=2^K\pm\delta\)，低偏移有足够位变，真实高字互补后两种 Rudin–Shapiro 乘积符号都进短窗原筛。独立席把固定靶的真实补码守卫写成低周期相位乘上有界的上位常数，给有限记忆对角边界差分可降周期的判据。对于单一 RS 乘积符号，在 \(2\le\delta\le Q/16\) 的更小低偏移范围内，循环自相关的二进递推可去除位变条件。更大的 \(C2^K\pm\delta\) 真高位分格与有限多滞后标签也在独立回执中逐项列明。一般活跃整字及无此降周期的原权频谱整体仍待估计。

## 随机分析 · 回路可随回返改变

实际三维 Anosov 悬浮的每个回返可以使用任意统一 Lipschitz 闭回路，只保留同一回返时长制度和指定有向面积。波形可变、可停顿，基频也可消失。粗、细单元各有独立的短组采样，用去偏位置方差定位长回返，再用中心化的多边形面积估面积速度。组内网格缩小，组跨度相对回路周期增大，总读数仍是 \(O(n^{1-1/\alpha}\log n)\)。噪声协方差允许未知，方差迹由相邻位置差的平方估计。粗定位用相对方差阈值，可在增长振幅上保持全窗误差。原有闭合中心代理的变差界，以及固定截断后的支撑仿射商，恢复整个有序簇。真显微回路的两指标误差沿用可积粗路径估计。闭转子置换下界仍是局部试验的下界，固定系统的全局已知轨迹可能另含状态信息。 [周期形状估计](https://doi.org/10.1093/biomet/87.3.545) · [Flint–Hambly–Lyons](https://doi.org/10.1016/j.spa.2016.02.011)

有限谐波的另一接口使用 \(12J+3\) 个固定孔径位置。取相隔至少两个步长的弦配对，二阶矩在未知噪声协方差下仍无偏。对两候选的共同移位矩做多项式投影，只保留互为相反的频率。计算面积与方差的两个函数权可以在候选频率并集上一致插值，允许系数消失和跨模型频率碰撞。该方法直接估计两个目标量，允许任意起始相位分布。这条局部辨识工具与任意 Lipschitz 波形的多圈采样保证相互补充。 [Vetterli–Marziliano–Blu 的消去滤波器](https://www.ee.cuhk.edu.hk/~tblu/monsite/pdfs/vetterli0201.pdf)

## 换席顺序

1. 重算相对乘法谱预算和真实模进程。先确认每个物理窗的素数臂和两个原真有序支撑，再用真实反射搬运权。复查低字余类的乘法线性化、指定的上位交集的密度和真实上位借位。
2. 重放真实补码及 RS 周期相关递推。区分作者稿的位变分支、独立推出的无位变小偏移分支，以及全部原权和频带还缺的平均条件。
3. 重跑闭图形的多边形、协方差和混叠验证，再复算固定孔径的精确移位矩与方差有理极点、面积高精度插值。确认粗定位使用相对尾界以及未知波形回返仍有相同的固定截断仿射商。
4. 检查思路图增页、论文索引的新入口及同步前备份的 PDF 原页。

## 文件指纹

- [第 13 篇 6 页乘法谱 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/multiplicative_fourier_masks_in_short_chen_windows.pdf>) `9f01f204a80e6414b36e67de43778d5e2ecf51cdbe8003f3e0094cf28267bfa4`
- [乘法 Fourier 权与真实短窗陈氏 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/multiplicative_fourier_masks_in_short_chen_windows.tex>) `bf7d93342f0b60bd32bb8067f7793cb4e7d5461f28f7ce619090ff883a717ec5`
- [随机分析 8 页未知回路 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/sparse_recovery_for_unknown_closed_area_loops.pdf>) `7d3177e5673ccd499276cff659a660122c3a3a6f0170e76c842f7773013a0919`
- [未知闭回路的稀疏面积恢复 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/sparse_recovery_for_unknown_closed_area_loops.tex>) `5f9be431c19e8db7094d83f4380e0b8a35bc5474df6dec57189043d70c748204`
- [数论作者席回执](<v203_multiplicative_fourier_masks.md>) `a0b7baef90418c61bc759c4ee9ccc32363c692fc2f101dd71f66a0a207f4e555`
- [三臂乘法谱、上位与真 CRT 复算](<v203_multiplicative_mask_replay.py>) `c4adf240ccfff6e6d9c5c1bfcccd8f8e891926c91e78a3b1b8eac26e14b09bd0`
- [补码降周期与 RS 短窗的数论独立审读](<v203_top_history_and_rs_transfer.md>) `64ac3daf5c77ee0b3149e95c1d5f282d95a0d38ffebfa7109a8592ccb18f0651`
- [未知波形的随机分析独立审读](<v203_noncircular_physical_sampling_audit.md>) `746e6fb4185db3c743b475a7cd0612e79a9f44ca3ff9f0aa73421b6de99f4bc9`
- [固定孔径配对矩与插值复算](<v203_closed_area_packet_replay.py>) `f1250ca0879c5d5b83e1255642ee70177bd918ff692c6266616fef15437eaba7`
- [圆形转子带噪稀疏采样 v202](<../../新论文成稿2/弱依赖驱动的粗路径极限/sparse_noisy_sampling_of_area_clusters.tex>) `0430406366b867db1aff5d1ff000cd40259b4c7c7871e9149b801a8775c6a4aa`
- [未知谱率固定支撑逆 v201](<../../新论文成稿2/弱依赖驱动的粗路径极限/blind_spectral_reconstruction_of_area_clusters.tex>) `08fdf8836f2275dc1ef370e7b9e05559ea3be2dc3825731b630b975a40d29c97`
- [实际保体积 Anosov 悬浮](<../../新论文成稿2/弱依赖驱动的粗路径极限/area_profiles_main_v7.tex>) `92cf5176f93ab1a99277d94255f10b312b8607b7718c5a7afa00ce4d59a4bfad`
- [第 13 篇 v1.5.0 主稿](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.5.0.tex>) `110d506f692ce44a735ba462ea753c67d87f8d9cefd72a5fe7373e8bb742e3ab`
- [真实短区间两条原倒换 v200](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/short_chen_switches_and_conditional_rows.tex>) `2c39a2bf8ef603dac69871c5ba2919fca33e0c981412bdeaaab087052adcfce3`
- [最高导体及反例 v202](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/highest_conductor_cosets_in_short_chen_rows.tex>) `a8594c04ff9b8c905cafc1cd292920817e85694a76737a6cf2f9fc10c9e06f1e`
- [小模素数与倒换 v166](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/b3_two_ends_short_power.tex>) `7ee6af7748c9e34b2ab98692b56a3011a71da035498b25ef3f0a75070014c825`
- [原权正余量证书](<v200_short_chen_bracket_certificate.py>) `8362d964a7b034bbda1cfcb174fa944af40c62bdfe0aefa225871ce2cb576d3c`
- [先前短区间真带符号应用 v201](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/common_frequency_packets_in_short_chen_rows.tex>) `e185dd147e00a5569602f0ea3b5b2b5de592b6d76c681cf6d8315a11984ac0c7`
- [独立验证程序](<v203_top_history_and_rs_transfer_replay.py>) `ab3f030040052043b95f7f24d87cd121f49a6b33b1ab0a7bb853af9318bfe299`
- [独立验证程序](<v203_noncircular_packet_replay.py>) `9a81bd9b7e4a81ca26a0904dd2dbe502a6d6af558304147af4cb38ef6ebece2e`
