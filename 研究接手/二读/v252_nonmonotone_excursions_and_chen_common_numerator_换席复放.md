# 非单调回返恢复与短窗四开收尾

2026-12-06 GMT。v252 恢复原始 CKM 蝶形碰撞段，配套给出同类首返系统中无噪声时钟不可辨识的反例。数论冻结三顶共同分子的证明，核完短窗子路线的两项收尾检查，转向第 13 篇开放问题 6.1(iv)。

## 随机分析

- **从一次越阈到完整活动区间。** 用固定初值 0 和 1 的同轨仿射响应之差读出一个净幅度。一次符号二分只定位回返内点，容许任意回头。以该内点展开宽度 \(O_{\mathbb P}(b_n)\) 的短窗，逆 Euler 读取双坐标。在 CKM 次诱导上将屋顶截断移动到 \(\xi_n=b_n(\log n)^{-1/12}\)，保留物理窗中同一大胞，证明小回返的全窗误差有对数幂节省。因而读取左右平台附近的首次和末次离开。任意非零水平净位移的有限轮廓族，在固定可见幅度带内，\(O_{\mathbb P}(\log n)\) 次标量查询即可恢复活动端点及同轨曲线。原始蝶形没有任何非零单调线性投影，且任一有净位移的投影至少三次穿过每个中间水平。它两端随归一时间的初始位移量级为 \(u^{8/5}\)，所以活动区间就是实际碰撞回返区间。 [8 页论文](<../../新论文成稿2/弱依赖驱动的粗路径极限/recovering_nonmonotone_native_excursions.pdf>) · [TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/recovering_nonmonotone_native_excursions.tex>) · [窗口复算](<v252_nonmonotone_native_excursions_replay.py>)
- **精确时钟下界。** 对有限轮廓菜单，按活动时长归一的曲线相同，完整回返时刻可辨识当且仅当相应首尾停段占活动长度的比例相同。一个固定的有限字母首返系统把典型的短词嵌入带宏观停段的真实长词。局部等质量互换保持整条物理速度及精确响应，改变大回返的真实首尾各 \(\Theta(b_n)\)。两种类型的前沿轮廓仍满足 CKM 的统一幂余项，真实长返均有非零净位移。独立席分别验了移动截断、反转越阈、原蝶形闭式和精确等质量配对。 [移动截断与精确时钟审读](<v252_nonmonotone_clock_audit.md>) · [原 CKM 蝶形独立闭式](<v252_original_cusp_gates.md>)
- **档次与下一关。** GH2 未找到上一版的具体查询定理和有限阶压缩下界的直接先例，但其对 v251 单篇的评估是 L4–L5。v252 推进到原始非单调轨迹并给同类精确下界，当前论文档次待独立审查。Level 2 仍是目标。按 05:40 和 05:57 的交接要求，以本稿归档反演线。下一条概率方向从公认开放问题中筛选，要求开工前查新并明确可检验的工具缺口。 [GH2 对 v251 的审读](<../../chen-claude-team/agents/GH2_rough_inverse_audit/REPORT_v251.md>) · [CKM 正向理论及例 1.3](https://arxiv.org/html/2312.15734v2)

随线归档的非仿射端点观察。设任意有限个不同初值 \(y_i\)，中央方程 \(dY=dH+e^{-Y^2}dC\)。把水平平移 \(t\)、面积流 \(v\)、水平平移 \(-t\) 依次组合，面积流参数在零处的导数是 \((e^{-(y_i+t)^2})_i\)，并且净面积导数为 1。对任意小的偏移区间，这些增广向量张成 \(\mathbb R^{m+1}\)。否则 \(a+\sum_i u_i e^{-(y_i+t)^2}\) 在开区间恒零，解析延拓、实轴衰减与不同指数的线性无关依次给所有系数为零。选 \(m+1\) 个偏移，末尾加水平平移 \(h\)，由逆函数定理可在返回这 \(m\) 个初值的同时指定充分小的净面积 \(c\)。因此允许分别变号的控制时，任意固定个初值的整段端点响应都有不同净增量的歧义。该判据针对端点实验，下一步要核在自然快系统的可实现控制及时间查询下是否仍给出障碍。

2026-12-06，Claude 的 RA1、RA2、GH2 对概率项目给出统一档次评估。已评项目中心档最高为 L4，Markov 桥主定理为 L5–L6。v252 单独待评。README 的 Markdown 与两版 PDF 已同步独立评级，原自评保存在历轮记录中。 [评级表](<../../新论文成稿2/README.md#2026-12-06-跨模型期刊档评估>) · [RA1](<../../chen-claude-team/agents/RA1_rate_roughpath_main/REPORT.md>) · [RA2](<../../chen-claude-team/agents/RA2_rate_area_markov_misc/REPORT.md>) · [GH2](<../../chen-claude-team/agents/GH2_rough_inverse_audit/REPORT.md>)

## 第 13 篇短窗子路线

- **最后一个已证推进。** 对原短窗 \((0,22,22,22)\) 的三个非零素数相位用同一带符号 \(J=u q_3+v q_1-l q_2\) 表示。消去共同约数后的有效导体与相位同时下降。6,405 个有序有效导体度数组中有 4,577 个覆盖完整的共同分子范围，包括总活跃度 32–40 的全部 3,189 组。剩余 1,828 组仍有大共同分子和真三角。保持原模数时，可以统一删除任意不超过 \(X^{.34}\) 个预先选定的非零 \(J\)。这些计数描述一个外层度型内部的频谱。 [4 页研究稿](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/common_numerator_in_three_top_chen_paths.pdf>) · [TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/common_numerator_in_three_top_chen_paths.tex>) · [共同分子复算](<v252_common_numerator_replay.py>)
- **更正完整方差系数。** v250 的 \(-7{,}666{,}517{,}404\) 只属于已归约部分。同类未归约项的形式主项重数为 \(7{,}666{,}517{,}408\)。总重数由 \(4(\sum_{a=0}^{21}(-1)^a\binom{22}{a})^2=4\) 给出，和正四迹中的 \(4\Lambda^2\langle u,Eu\rangle\) 一致。全段需要对未归约真计数与其形式主项做对齐。标量部分也保留其与余项的抵消。README、思路图文字入口和新 PDF 图页已明确此范围。 [GH1 完整报告](<../../chen-claude-team/agents/GH1_chen_cycle_audit/REPORT.md>)
- **降模数检查 C。** 真两倒换的短矩形给 \(UV=H^2/(XQ^2)\)。令 \(H=X^{.990}, Q=X^q\)，尺度 \(d\) 的这一完成估计的归一预算指数为 \(2d-.980+2q\)。旧 \(d=.43604\) 到 \(q=.05396\) 恰在临界，到 \(q=.053\) 有 \(.00192\) 的幂余。取 28 个互异池素数每个尺度 \(X^{.01589}\)，偶数个因子的原 Rosser 块成立，因为最严三次测试指数至多 \(.47670<.477\)。实际全部导体为 \(X^{.44492}\)，每个真因子至多 \(X^{.42903}\)。即使 \(q=.053\)，此完整原始导体的完成预算仍亏 \(X^{.01584}\)。把 \(d\) 因子在代数上拆出较小块，仍须给完整原谐波一个新的平均估计。 [原短矩形与 Rosser 条件](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/single_top_incidence_in_chen_dispersion.tex>)
- **定向方差检查 A。** 对给定右测试向量的物理方差做 Cauchy–Schwarz，左根最大长度 \(O(R)\)，逐点左根总质量 \(O(V)\)，故 \(\mathcal V_J\ll UV^2 X^{-\delta}\) 直接足以使指定测试的能量在 \(U^2 V^3/D\) 上有幂余。两固定测试之间的协方差再用 \(\sqrt{\mathcal V_J\mathcal V_K}\) 控制。原同池单位权的这种方差在 v228 精确归到 \(M_{22,22}\)。全范围真权仍带乘积、排序和 Perron 权，现有装配尚缺固定有限个静态余因子带可覆盖它们的归约。四环范数是更强的充分条件。 [A 检查独立回执](<v252_gh1_check_A.md>)
- **收尾决定。** 短窗四开作为研究记录归档。全范围定向方差仍缺估计，未得到延伸到新数字条件的陈氏定理。数论新方向选第 13 篇问题 6.1(iv)，用进位和有限记忆表的转移矩阵研究整数支撑的零或线性密度二择，并先核均匀密度所需的可达条件。已写出逐位精确转移，状态保留进位、两侧各自最近 R 位、群值与 x mod G。若 N 的本位为 d、x 的本位为 a，两种输入进位给出不同的新进位当且仅当 a=d。输入相同后，在进位已合并的后续 R 位内两侧局部记忆合并，群值差仍保留。转移程序与 1,020 个整数穷举及 540 个进位情形一致。 [新方向精确转移复放](<v252_table_support_transfer_replay.py>) [第 13 篇正式稿问题 6.1](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.tex>)

## 换席

- 原 150 页随机思路图和原 155 页数论思路图各加一页。原页逐页重渲染核对。四份 README PDF 核过纸稿和来源入口。
- 锁定 38 个文件指纹，复跑 13 支脚本。新增检查覆盖 480 个非单调时间窗、162 个精确同响应配对、11 组蝶形三角恒等、53,824 个真素数 CRT 相位、57,932 个格余类以及 6,405 个有效导体度数组的精确幂预算。
- 在工作区根目录运行 `python -X utf8 -B "研究接手/复算/verify_handoff.py" "研究接手/二读/v252_nonmonotone_excursions_and_chen_common_numerator_换席复放.md" --replay`。

## 文件指纹

- [recovering_nonmonotone_native_excursions.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/recovering_nonmonotone_native_excursions.pdf>) `ce35146fcdcbeccbad9d9ac7a2f479d282f83bb203c9ecaa4660e26c7215509a`
- [recovering_nonmonotone_native_excursions.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/recovering_nonmonotone_native_excursions.tex>) `366ab629b679cbd2b888d37c43c42a46b10c4a8ae94ab980dbc8641621dbbdcd`
- [common_numerator_in_three_top_chen_paths.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/common_numerator_in_three_top_chen_paths.pdf>) `258e9b8e7bffe941c22fa8fab06153f06b850dc09309794910c848db7b76b5d0`
- [common_numerator_in_three_top_chen_paths.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/common_numerator_in_three_top_chen_paths.tex>) `519b4786c7acfbd5becd24c4f64359339dbfb8013d8517e485197fdbcee97e15`
- [v252_nonmonotone_clock_audit.md](<v252_nonmonotone_clock_audit.md>) `0e46475147dc2a6810d88fcf65a2d372b7dc67c679d6105cb43150409403ea02`
- [v252_original_cusp_gates.md](<v252_original_cusp_gates.md>) `d3de4edcb213b9776da28fc387ba7ef1990d1a1a0fb0eb91820bc35aedf03bb6`
- [v252_common_numerator.md](<v252_common_numerator.md>) `11a7ec1f0f55e3d634599a72e9a1693d0fbf3c499e52c20ae1a3306bb3e8541f`
- [v252_gh1_check_A.md](<v252_gh1_check_A.md>) `9fca36a3faa9ee4f9039f617f1551cc4baaf0425704f2111bbfd6cdce3ea5ab6`
- [思路图_陈氏三顶路径的共同分子与有效导体.tex](<../../GPT和Claude之间的文件移交/思路图/思路图_陈氏三顶路径的共同分子与有效导体.tex>) `8c8a70230ab50dfa6b00c101b97fd56c4c53f61a6cf61c4fa9fd4e9a62afaf91`
- [思路研究图_原始蝶形长回返的恢复与时钟界限.tex](<../../新论文成稿2/_说明源文件/思路研究图_原始蝶形长回返的恢复与时钟界限.tex>) `9499ad1f5399dac594828fc0d78207cf3b0bb376c1ce8e9568ee83235c6c88c0`
- [recovering_native_excursions_from_scalar_responses.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/recovering_native_excursions_from_scalar_responses.pdf>) `25a316bec3cbfd1d9a03ceca9f3a162e666d677bcbec7ed559eb7c459250ac5f`
- [recovering_native_excursions_from_scalar_responses.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/recovering_native_excursions_from_scalar_responses.tex>) `a4b52242d0ef12406327b24773d2fb930cc15c2bb73a1b904e566bc85798fe47`
- [endpoint_conductors_in_three_top_chen_paths.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/endpoint_conductors_in_three_top_chen_paths.pdf>) `b7a9c42f3b07099b5921cc634f7639e61977138a079cd06ecde9183111cae3dd`
- [endpoint_conductors_in_three_top_chen_paths.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/endpoint_conductors_in_three_top_chen_paths.tex>) `3c03993677ce0258e2f9aee492c23e9ad8283127d63f7d378708815bfb1ef05c`
- [sampling_visible_clusters_and_invisible_reversals.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/sampling_visible_clusters_and_invisible_reversals.pdf>) `97a10bbde8b6aa3f4b698d034f79b00a6127fde4d9b766e89fad0c2fe38b53d0`
- [sampling_visible_clusters_and_invisible_reversals.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/sampling_visible_clusters_and_invisible_reversals.tex>) `e43a879c06a435ac5f1f6507e7415bf602fde1fe397daf6b34748783757604f9`
- [off_diagonal_fourier_compression_in_short_chen_cycles.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/off_diagonal_fourier_compression_in_short_chen_cycles.pdf>) `6f6c8ae56c0adb7fc2206c0644a756c73f9a88087796de063e3136b2ce58356a`
- [off_diagonal_fourier_compression_in_short_chen_cycles.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/off_diagonal_fourier_compression_in_short_chen_cycles.tex>) `567c274ba0edd1f44383468c30845f691f480fa0890ce34fcce54bae041b28a9`
- [locating_hidden_renewal_jumps_from_responses.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/locating_hidden_renewal_jumps_from_responses.pdf>) `0f0a5ae381d577e20a54a8718a3933caca6e05066ba6d5adf15ab5630c4b7c56`
- [locating_hidden_renewal_jumps_from_responses.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/locating_hidden_renewal_jumps_from_responses.tex>) `e6436376e20b8071d7b8916a2f25e53b16a848c9213117e59304a2e4475171cb`
- [cross_color_fourier_frames_in_short_chen_cycles.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/cross_color_fourier_frames_in_short_chen_cycles.pdf>) `9b86d02587d5487d71b2a2a560ec53f1ecc922f56d4c13cfe1e2849cfdd4f7fd`
- [cross_color_fourier_frames_in_short_chen_cycles.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/cross_color_fourier_frames_in_short_chen_cycles.tex>) `8ecf3640dfef73eccd0385a178fdd3f7a8d5ce8c946cc281809ca08a90fbd651`
- [v251_native_excursion_inverse_and_chen_joint_phases_换席复放.md](<v251_native_excursion_inverse_and_chen_joint_phases_换席复放.md>) `c813d531f7a6421de15ab19269a2ff2052debcbac5f907b36429071f5aa1ac79`
- [v250_visible_cluster_sampling_and_chen_off_diagonal_换席复放.md](<v250_visible_cluster_sampling_and_chen_off_diagonal_换席复放.md>) `218d63b7d14c0d4fb6b2d9ab9ee79661c441cc641f594d44960d98a97c182868`
- [v249_hidden_jump_sampling_and_chen_fourier_frames_换席复放.md](<v249_hidden_jump_sampling_and_chen_fourier_frames_换席复放.md>) `544c491eac0060b922bc57029a7d3dfc1edd587b4727f4efbfd23aae4047e038`
- [v252_nonmonotone_native_excursions_replay.py](<v252_nonmonotone_native_excursions_replay.py>) `db8dcbe09297fc43d53408f2314e3c35585786dacd8333270d6087a6f3b76c28`
- [v252_nonmonotone_clock_replay.py](<v252_nonmonotone_clock_replay.py>) `6ebfa188ca8e16f78e535f69455850ddc4f28d2e54b7ffe642c52733d65ea21d`
- [v252_original_cusp_gate_replay.py](<v252_original_cusp_gate_replay.py>) `2ace97dc3bf377177ab043d2ba5b1f171a36633d453dcc0971595b4f2d28eee9`
- [v252_common_numerator_replay.py](<v252_common_numerator_replay.py>) `fade916ab5867a36b27b86bca43840e80163abcd0d783820c8ca5f38200b9bc0`
- [v251_native_excursion_inverse_replay.py](<v251_native_excursion_inverse_replay.py>) `6ed5b2a0bbd7421bebbd7ef2fcdb19c9c6d4eaee36b6c255993258b2ed31442d`
- [v251_gibbs_markov_visible_profiles_replay.py](<v251_gibbs_markov_visible_profiles_replay.py>) `22f58e112755c91bfc983bfb9930ab6194872c85b4572f307fc290c0983c05ac`
- [v251_cusp_profile_compression_replay.py](<v251_cusp_profile_compression_replay.py>) `bc88996175b43c61ba3d0b06ba90e7fedd5b24412331b4a7b8b7e600ae87cfd4`
- [v251_endpoint_conductors_replay.py](<v251_endpoint_conductors_replay.py>) `ad98f39b0060998505fec5bad075cf489699660dc86409c0a081d37c6beedb2f`
- [v250_visible_cluster_segmentation_replay.py](<v250_visible_cluster_segmentation_replay.py>) `5ada12245cc96e1f0b96d0aeade644d8e85448ae5562ba570b0155652bb735a8`
- [v250_dependent_roof_replay.py](<v250_dependent_roof_replay.py>) `61304ffce782c193366f07821af5959e08ee9c1ae36a7214ae90d6645de7cf59`
- [v250_cluster_visibility_replay.py](<v250_cluster_visibility_replay.py>) `488a36233cef46160f2a8c44b86fe786b12e78380753e3cdc63756c0e89d1f87`
- [v250_off_diagonal_fourier_compression_replay.py](<v250_off_diagonal_fourier_compression_replay.py>) `6944439aeded8d2b8ee9090b4c0495a0ad5a0f603f7c40b1b898a1eb17651227`
- [v252_table_support_transfer_replay.py](<v252_table_support_transfer_replay.py>) `a760fde7b8debaa0745e30a30ae837f33673e48aacf685f1948b713e9bd229d4`
