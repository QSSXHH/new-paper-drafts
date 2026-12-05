# v199 换席复放 · 真实局部陈氏与正反回返辨识

2026-12-05 GMT。第 13 篇为 L2 研究候选。随机分析专题稿内部初评强 L3，分布辨识与有限观测工具为 L2 方向候选。两稿通过项目内独立复核。外部专家核验待完成。

## 第 13 篇 · 任意偶数，从短借位支到局部筛

对齐格 \(x=U2^m+w\)、\(N=T2^m+c\) 的两个借位支各自固定真实两腿高商。给定低类在任一支的标签数是本支实际候选数除以允许陪集大小，误差为 \(O(L_b2^{-\gamma M_m(c)})\)，以该支的长度 \(L_b\) 计。将短支拆到每尺度至多一格，每损失一层至多损失相应的有限变化数，故原有 Fourier 与 Gowers 消去仍可按短支尺度汇总。在末端另指定双方记忆时通过降低切位重建真借位和真高字。作者脚本含 72 位自由字中只有 2731 和 5461 个整数的两个短支。

少变化格用原精确进位矩阵的最小收费。任一移动区间的质量与 \(\sum_\mathcal C 2^{m(\mathcal C)-\ell_\mathcal C}\) 同阶，深度与进位费的总最小值为 \(D_*\) 时，质量夹在 \(c\,2^{k-D_*}\) 和 \(C(1+D_*)2^{k-D_*}\) 之间。统一正密度等价于 \(D_*\) 有界。全局变化多可能被短格的切位剪掉。例 \(N=T2^m\) 的正奇拆分在宽 \(2^m\) 的实对齐格中把两侧 Thue–Morse 和锁定在固定奇偶，排除一半配对类。

对固定内部区间比例及表，有 \(\eta>0\)。真区间 \(I\) 内指定类质量 \(D\ge N^{1-\eta}\) 时，素数项和两条原倒换通过同一物理截止，给 \(\gg D/(\log N)^2\) 个 \(p+P_2\) 表示。稀变化走真进位成本，密集变化走同目标的 signed 窗，Type I 取两次真实截止的差，Type II 在原乘积区间做 Perron。两个滞后集合互不相交时，最高活跃滞后的混合差分排除共振，使每个大偶数的任意真 bulk 窗 \( |I|\ge N^{1-\eta}\) 都可独立指定这些模值。指数由可用素数及倒换误差共同限制。经典无数字条件的中心短窗 \(N^{.972}\) 和预印本中的中央、端点比较有各自区间位置与权的适用条件。 [Cai–Lu 原文](https://bibliotekanauki.pl/articles/1216105.pdf) · [R. Li 预印本](https://runbolicarey.com/assets/downloads/On_Chen_s_theorem__Goldbach_s_conjecture_and_almost_prime_twins_III.pdf)

## 随机分析 · 同普通律、异慢律

给定二维混合保面积 Anosov 映射 \(T\) 的正或双负乘子不动点，选同一实际观测、圈列和光滑弦，分别在 \(T\) 与 \(T^{-1}\) 上构造悬挂。周期和见证使渐近协方差商空间有无限秩，可逐坐标满足有限个反对称相关约束并保正定协方差。正反共用同一弦和屋顶，连续面积漂移均零。根强度、每个根的净端点和独立布朗增强的分布完全相同。每个簇的腿顺序反转。

正乘子时，谱轴上的簇内曲线在正向时严格位于直线弦上方，逆向位于下方。用有界光滑场的固定响应和直线响应做阈值检验，两边在所有有限前态分别取严格不同方向。双负乘子时，\(\operatorname{sech}^p\) 的交替周期化在 Dirichlet 区间内部严格正，且右端导数严格负。其证明用傅里叶递推得到双侧指数核卷积，再通过正 Green 核和连续反周期测试取极限。将 Gram 因子展开为正的幂族，给任意 \(\lambda>1\) 与 \(|c|<1\) 的无端点抵消结论。两个符号乘积的相位圈各自以绝对绕数一满射净角。正反交替轨迹的平面符号测度不同，条件高斯前态使同一个光滑高斯测试可以几乎处处分开全部有限分支。慢路径本身的两个低位跳恢复净端点，故检验事件不需观测快系统。

首个选定窗口的跳跃率为 \(\kappa>0\)。两慢律在长度 \(t\) 的路径上总变差至少 \(1-e^{-\kappa t}\)，在无限时域互相奇异。交替轨迹的有限平面归一矩恢复利用线段处局部法向速度与全局斜率分离。矩阶数存在，显式上界待定。已有文献给双曲标记访问、装饰过程与完整签名。本轮核验的增量包括同普通律的真实正反系统、从慢路径识别正反的定量判据，以及有限观测的稳定逆。 [Pène–Saussol](https://arxiv.org/abs/1803.06865) · [Freitas–Freitas–Melbourne–Todd](https://arxiv.org/abs/2310.00978) · [Chevyrev–Friz](https://arxiv.org/abs/1704.08053) · [Hambly–Lyons](https://annals.math.princeton.edu/2010/171-1/p02)

## 换席顺序

1. 逐项核对散列和实际源文件。两个定稿分别在临时目录用 pdflatex 双编。
2. 数论运行两份精确复算，先确定真实高字与低自由目标，复算姊妹短支、固定端态及深切反例。再审 Type I 原截止、Type II Perron、固定低模及两个真实倒换比例，确保近全幂窗口的普通误差按实长度计。
3. 概率运行两份有理区间复算。小乘子样例用于核对缝上符号。全乘子由正 Dirichlet Green 函数证明。冷核时序可沿同 chord 的零面积漂移、真实物理钟、同端有序槽、读出前态的条件高斯与可观察事件依次检查。
4. 查看各自 README、项目思路图和周报。原图及其索引保存在同步前基线快照。

## 文件指纹

- [第 13 篇 6 页 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/binary_local_chen_by_physical_cells.pdf>) `700340c8cd9e77bc4b9c226f0cae6797d336e642c388d9d09cb284d7f1daf5d3`
- [真实局部陈氏 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/binary_local_chen_by_physical_cells.tex>) `1d7f3912df404eed9d3c61bf0371fb3a1e2bfd055cd28df881da6d273e7d0b67`
- [正反回返 8 页 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/time_reversal_and_alternating_area_clusters.pdf>) `4188acb2143a68a457989d76f984c07be2fb653f1d7e69a296f29f3d3c5758e5`
- [正反回返 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/time_reversal_and_alternating_area_clusters.tex>) `4c8e2649ba935256880f43236f72c696fb404dbc1ce3df9b6754b34882141acc`
- [数论作者席回执](<v199_physical_cell_chen.md>) `d2fdb75b471a80dc69b19925282331524b21128c6ba0b13a4a7a149b4b7a8a9c`
- [数论作者席精确复算](<v199_physical_cell_chen_replay.py>) `777aa862ecdc2b0e9ce32bb1c108b27d46540fe23eacf135de8a0b1f7ca4e91a`
- [数论独立席回执](<v199_short_cell_support_audit.md>) `35e61c3238ef5a465d36c173fa72e2712b875321cdaa9851894bfef294d0a1ce`
- [真实终态压缩独立复算](<v199_short_cell_support_replay.py>) `7d7d611993bf3ac01b470d3f3a7397043ff9b624adadbb037dbc787af20f4570`
- [概率独立席回执](<v199_negative_toral_shapes_and_reversal.md>) `98c18d0d35b3053fd779f9f1da2dc8573334e62f6cd48f9b9d77a0221fd65bb6`
- [交替猫像与夹角复算](<v199_alternating_toral_interval_replay.py>) `fe4b6b6228f14e6f9e814db90d343f90fbb62930b3b91a19acb68823a75caec4`
- [近平直乘子复算](<v199_alternating_small_multipliers_replay.py>) `e9a22c9f08373706d3560708704faa5a940e056770a0845d8734482cf379ffcb`
- [有理区间复算依赖](<v198_planar_phase_replay.py>) `0f48a4d989b54a75e0d2d4f2b5d8eb86f6cd99c12979c68e2e225ab0f133138e`
- [第 13 篇 v1.5.0 主稿](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.5.0.tex>) `110d506f692ce44a735ba462ea753c67d87f8d9cefd72a5fe7373e8bb742e3ab`
- [有限记忆真进位定理](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/finite_memory_carry_support_and_lags.tex>) `4ab32311cbd1d9b7978eef22f47f773667156f672afe21927326e1b8edcfca7b`
- [密集有限记忆真筛](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/dense_finite_memory_chen_anchors.tex>) `16a7c8bddfca795769b9f6505503115cd8502bc4b861db3bdbdd0c5269957552`
- [普通局部加权分布](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/b3_two_ends_short_power.tex>) `7ee6af7748c9e34b2ab98692b56a3011a71da035498b25ef3f0a75070014c825`
- [上轮幂偏移真区间](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/physical_interval_label_densities_on_power_targets.tex>) `8edc757d9e7b5d0da1f3c11d46df70c87661210b06768504e17c58bb0b31d192`
- [面积物理转移](<../../新论文成稿2/弱依赖驱动的粗路径极限/rough_profile_transfer_and_cat_map.tex>) `685f1c21d8f33514821fdc1dfca31bab390a75177900cea1db8cc8d495894a8c`
- [非线性双曲正乘子](<../../新论文成稿2/弱依赖驱动的粗路径极限/finite_observations_of_anosov_area_clusters.tex>) `f0d7a02945861fe3690a7228a6bfd8b6671eab8e33a8bedd6f72b3791c899573`
