# v201 换席复放 · 短窗谱分解与未知谱率恢复

2026-12-05 GMT。第 13 篇继续列 L2 研究候选。随机分析专题稿初评强 L3，有限观测和辨识工具列 L2 方向候选。分级来自项目内审，外部专家核验待完成。

## 第 13 篇 · 真实短积行的共频与陈氏表示

对于两条原 Chen 倒换中的短积行，保留原物理窗、CRT 和差坐标 \(h=(a'-a)b\)。共同平移的低二进导体投影保留低共频 \(k+\ell\)，包括非零项。有限切割把它写成边界高字的相关，用实际差重数计入两条倒换。对单个连续共同频带，Dirichlet 核和真数字块最大估计给相对幂节省。带调制的二进同余频带及交差频截断也可独立控制；随行改变带中心时使用高阶一致性。自然 Thue–Morse 相位在位移 \(2^s+2\) 的真实短积行上有高共同导体的点态共振。原短窗的剩余联合谱仍需随实际 CRT 斜率作加权平均，活跃相位的短素数项也待证。相邻自相关与经典递推核过。 [Baake–Grimm](https://doi.org/10.1088/1751-8113/41/42/422001)

另有一个直接的无条件短窗结果。设 \(N=2^K+C\)，\(M=2^s\le N^{.001}\)，\(0<C<M/2\)，且 \(C\) 的 \(s\) 位字有足够多次相邻位变化。真低位余数 \(u=p\bmod M>C\) 时，两腿高字互补，\(\operatorname{TM}(p)\operatorname{TM}(N-p)\) 因而只依赖低位余数及固定符号。真借位支撑保证两种乘积符号在严格奇余数内各占正比例。把相对误差归一保留为 \(H/\varphi(M)\)，对普通素数和两条原短倒换分别复核密度截断和大导体预算；利用 .477 的原权正余量，得到固定内部区间中每种乘积符号各 \(\gg H/\log^2 N\) 个 \(p+P_2\) 表示，适用于 \(H\ge N^{.979}\)。定理的标签是双腿乘积符号。任意偶数和两腿独立标签的短窗问题仍开放。 [Cai–Lu 原文](https://bibliotekanauki.pl/articles/1216105.pdf) · [R. Li 预印本](https://runbolicarey.com/assets/downloads/On_Chen_s_theorem__Goldbach_s_conjecture_and_almost_prime_twins_III.pdf)

## 随机分析 · 未知谱率的固定观测

已知维数和斜率对数谱率的粗区间时，固定支撑网格适用于所有这些模型。连续支撑断点定位相邻真实腿并恢复斜率比。从网格取得相邻 \(2J\) 条腿的径向平方，整个径向平方序列服从至多 \(J\) 个正谱积的指数和。比较两模型时，用其谱积并集的递推界替代需要谱间隙的 Vandermonde 逆。极端投影有能量下界时，对整条有序簇的逐腿距离给一致 Lipschitz 逆，允许内部谱积合并或内系数消失。三维实际保体积模型的最大、最小谱积和可见斜率比确定三个乘子，系数进一步确定 Gram 矩阵到隐藏轴翻向。五维同谱反例中，极慢方向投影趋零使面积腿移到固定探针之外。净端点和固定支撑值的误差量级均小于实际簇的逐腿差。有限噪声和删失的小腿误差可传至有界慢方程的跳响应；实际采样中的探针提取仍需单独估计。 [Prince–Willsky](https://doi.org/10.1109/34.50623) · [Katz–Diab–Batenkov](https://doi.org/10.1016/j.acha.2024.101687)

## 换席顺序

1. 核对两份冻结的 TeX、PDF 与两份独立审读的散列。对新席保留原论文、真实短倒换和观测模型这三处接口。
2. 重跑数论精确复算与原权证书，分别核对真数字切割、原 CRT 权、真位移共振和相对三臂。复查幂偏移族的借位公式与两种乘积符号，并检查跨频带求和的证明边界。
3. 重跑概率精确复算。两种不同谱用同一组 221 个有理读数恢复 6 与 3 个活跃谱积，另有谱积真实重合的 49 次精确比较。三维局部谱、统一远尾条件和五维失败例按手稿逐段核对。
4. 思路图、论文目录及本周项目记录随同步前快照接续。检查原图库页序、链接与新研究稿入口。

## 文件指纹

- [第 13 篇 6 页短窗频谱 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/common_frequency_packets_in_short_chen_rows.pdf>) `a08b76d118b638a004d51edba3d84a526d47eec01447335ac7ca4dcf030fb51a`
- [真实短窗的数字共频与乘积符号 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/common_frequency_packets_in_short_chen_rows.tex>) `e185dd147e00a5569602f0ea3b5b2b5de592b6d76c681cf6d8315a11984ac0c7`
- [随机分析 7 页面积簇重建 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/blind_spectral_reconstruction_of_area_clusters.pdf>) `4e7c168889569bf587a3e34841f9fa39d5b2134546a1f97402f8e22375bc5e56`
- [未知谱率的面积簇稳定重建 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/blind_spectral_reconstruction_of_area_clusters.tex>) `08fdf8836f2275dc1ef370e7b9e05559ea3be2dc3825731b630b975a40d29c97`
- [数论作者席回执](<v201_short_common_spectrum.md>) `03e75f6bb70a07227f573291cedbddaddb9d395c12d0a4dd4d4c02ae4ec28658`
- [数论作者席精确复算](<v201_short_common_spectrum_replay.py>) `fa6a2043ab5240aa62928ced2fdf143bb2271fcf8bde628a168ceb73340fc534`
- [数论独立席回执](<v201_low_common_conductor_audit.md>) `7d196965a8e07e2650c082c06b70750ecf4e626baf410155804def138bb3a8ca`
- [随机分析独立席回执](<v201_uncalibrated_area_path_audit.md>) `38d573bb93090ab2ff9f73a8ca8dbe2afaa8f22403ede5d11e8b2c64af4a23ba`
- [未知谱率读数、根碰撞和整槽有理复算](<v201_blind_area_paths_replay.py>) `d3a9b792a58a97fd83c59b7bb6114c980b729dca75b2ad21e2da66c3c6e8f4c4`
- [有理区间复算依赖](<v198_planar_phase_replay.py>) `0f48a4d989b54a75e0d2d4f2b5d8eb86f6cd99c12979c68e2e225ab0f133138e`
- [此前固定网格复算依赖](<v200_projected_area_support_grid_replay.py>) `e1ebc124a9a5d727d86ecd2bfd9d4b3a8586d8322b8b04b0ec187731160698ed`
- [第 13 篇 v1.5.0 主稿](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.5.0.tex>) `110d506f692ce44a735ba462ea753c67d87f8d9cefd72a5fe7373e8bb742e3ab`
- [普通小模相对短窗输入](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/b3_two_ends_short_power.tex>) `7ee6af7748c9e34b2ab98692b56a3011a71da035498b25ef3f0a75070014c825`
- [真实格陈氏与借位支撑 v199](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/binary_local_chen_by_physical_cells.tex>) `1d7f3912df404eed9d3c61bf0371fb3a1e2bfd055cd28df881da6d273e7d0b67`
- [两条原短倒换与零共频 v200](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/short_chen_switches_and_conditional_rows.tex>) `2c39a2bf8ef603dac69871c5ba2919fca33e0c981412bdeaaab087052adcfce3`
- [短窗原权正余量证书](<v200_short_chen_bracket_certificate.py>) `8362d964a7b034bbda1cfcb174fa944af40c62bdfe0aefa225871ce2cb576d3c`
- [原平坦度量正向观测 v200](<../../新论文成稿2/弱依赖驱动的粗路径极限/finite_observation_of_projected_area_clusters.tex>) `ac3859621b26179c1ca4d1eaa31444295cd07282d0cb0e787449eff7960ae6c4`
- [实际三维保体积悬浮](<../../新论文成稿2/弱依赖驱动的粗路径极限/area_profiles_main_v7.tex>) `92cf5176f93ab1a99277d94255f10b312b8607b7718c5a7afa00ce4d59a4bfad`
- [真实行独立复算](<v201_low_common_conductor_replay.py>) `0e834c0f9f95eb18853cdfbdc3c0997d462e0d3e816f655354041ead4514aebd`
