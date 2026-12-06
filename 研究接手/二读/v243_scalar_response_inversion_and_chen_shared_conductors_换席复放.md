# 单响应逆问题与真陈氏共享模

2026-12-06 GMT。本轮按项目记录证明的适用范围、换席意见、文献与复算证据。

## 随机分析

- **单条实际标量响应的同轨反演。** 两条独立重尾续生钟，脉冲时标 \(L=n^{1/\alpha}\)，重尾背景时标 \(A=n^{1/s}\)，\(1<s<\alpha<2\)。取已知标量场 \(V_1,V_2\in C_b^5\)，要求 \(V_1\) 和 \([V_1,V_2]\) 在实轴无零点，例如 \(1,\arctan\)。响应上的一致对抗误差只需趋零。以任意满足 \(M_n/\log(n+2)\to\infty\) 的预算，恢复同一记录的面积过程与真实粗提升，分别在 \(r/2\) 与 \(r\) 变差中收敛，\(2<r<3\)。在固定连续时长抖动的同一模型上，原始精确位置要付 \(n^{1-s/\alpha}\) 的正幂，见上一轮独立下界。6 页主稿初评强 L3，列 L2 工具候选。 [主稿](<../../新论文成稿2/弱依赖驱动的粗路径极限/sparse_scalar_response_inversion_for_renewal_rough_paths.pdf>) · [独立二读](<v243_scalar_response_duration_audit.md>)
- **核心复核点。** 公平符号截小事件后，用 Young 方程比较真实响应。分别在 \(1/V_1\) 和 \(1/[V_1,V_2]\) 的原函数坐标中读水平位移与有向面积。背景长腿跨 \(A\) 尺度，面积脉冲跨 \(L\) 尺度。单次变化达到阈值的时间可把两类分开，再二分重建有符号单调剖面。对有回折的面积剖面仍恢复终端贡献。固定正响应误差可抹掉一个公平面积符号，即使提供全连续响应也不保证一致恢复。该论证给出误差阈，查询下界在简化单事件模型中的对数论证单列。
- **状态调制的真实端点桥。** 两条独立的原生钟均由有限状态原始 Markov 链调制，整数返长分布随转移变，对某一个正频率的转移与返长同时含非退化光滑抖动已够。每个允许转移要求返长 1 和 2 均有正概率，平滑时标可带按胞条件均值。固定初末状态的占用局部极限，和时长、签名时差的条件密度配合，用于同时匹配两条物理切点及合位移。直接位置观测仍需此前指数。7 页所证为下界。若两个单位返长只在每个状态的边际分布出现，返长奇偶仍可能由始末状态决定，反例如文末。 [下界稿](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/state_conditioned_bridges_for_perturbed_renewal_clocks.pdf>) · [复核记录](<v243_state_conditioned_bridge_audit.md>)
- **前沿对照。** Bailleul–Diehl 以多评估点的流信息给一般粗控制的局部反演秩判据。Morrish 等由离散响应构造相容驱动。本稿的结构收益是从单标量、渐消误差、稀疏查询中识别实际隐藏记录，证明依据是两类变动在物理时长上分离。下一项检验常数秩不足、时长也重合的情形需要什么额外可观测量。 [Bailleul–Diehl](https://doi.org/10.1137/140995982) · [Morrish 等](https://doi.org/10.1137/25M177148X)

## 第 13 篇

- **含相邻共享的真四环导体工具。** 真短素数和原始窗口权重保留。固定两个高槽相对时，任何接触高槽的连通分支都能把相位归给高槽。于是两个低槽只剩下各自的专属素因子，与高模互素自动成立。真四环估计适用于两个高槽在此分配后均活跃的情形。相邻边可各有至多四个共有池素因子，高对边可共享至多十个。先对跨三个或四个模的素数固定实际余类，余下局部素数按成对入射，用平方平均分开谱。富原点射线保留其在低导体和高模上的共同频率。 [证明稿](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/shared_factors_in_joint_chen_conductor_averages.pdf>) · [数论席回执](<v243_shared_conductor_averages.md>)
- **幂节省及剩余。** 同导体至多三因子、异单因子、嵌套 \(1\subset2\) 和 \(2\subset3\)，以及三活跃的一或二因子对边族得到归一幂节省。余下主要难题是在各候选高对下，低槽的专属导体仍然太大或配对超出已有族。至多两活跃可调用前轮独立界。严格核算的最慢节省为 \(X^{-.00824+o(1)}\)，见嵌套 \(2\subset 3\) 族。等导体四因子若满足附加守卫度条件，也有至少 \(X^{-.00691+o(1)}\) 的节省。独立席用整数算术核过整段物理参数、全部端点项和零比值分支。第 13 篇为 L2 方向候选。正文交叉参照原中心化权、实际短素数和前轮无相邻共享结论。 [原联合估计](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/joint_conductor_averages_in_short_chen_cycles.pdf>) · [Montgomery–Vaughan](https://doi.org/10.1112/S0025579300004708)

## 换席

- 数论和随机分析思路图分别添加第 147、142 页。保留且逐页复查历史渲染，README 和图谱页内链往各自 TeX/PDF。
- 36 项文件指纹。12 个脚本复放。新项覆盖持续时间分类和坐标反演、状态条件的格点计数与真实切点匹配、共享模的 CRT 分割与原窗口指数。
- 核验入口 `python -X utf8 -B "研究接手/复算/verify_handoff.py" "研究接手/二读/v243_scalar_response_inversion_and_chen_shared_conductors_换席复放.md" --replay`。

## 文件指纹

- [sparse_scalar_response_inversion_for_renewal_rough_paths.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/sparse_scalar_response_inversion_for_renewal_rough_paths.pdf>) `879f36365121f3425addd4acd40f276041371494cfa1bfc29107f882ad5b9434`
- [sparse_scalar_response_inversion_for_renewal_rough_paths.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/sparse_scalar_response_inversion_for_renewal_rough_paths.tex>) `f6619514c604a9a87e1c4e5f2bb723062c6a4328927dad2af76487425bbf1d34`
- [state_conditioned_bridges_for_perturbed_renewal_clocks.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/state_conditioned_bridges_for_perturbed_renewal_clocks.pdf>) `062d8e8573850b3ea5ea314faf1b5d4d9a801cd12a5af92b6e256d08aba74c7a`
- [state_conditioned_bridges_for_perturbed_renewal_clocks.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/state_conditioned_bridges_for_perturbed_renewal_clocks.tex>) `de6cf0bea013b4fd30ed627d23ad8512ce0feb80e408fa132e54ebaf1cf687c9`
- [shared_factors_in_joint_chen_conductor_averages.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/shared_factors_in_joint_chen_conductor_averages.pdf>) `f91c16326ffa8b590e755cf73bd76e17dbf8a01486fd140ebde2a8c37662fbee`
- [shared_factors_in_joint_chen_conductor_averages.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/shared_factors_in_joint_chen_conductor_averages.tex>) `0f9cc5556f338befc9c6bcabdc41c3054a134096ee5c431aea40ad81c7fa9268`
- [v243_scalar_response_duration_audit.md](<v243_scalar_response_duration_audit.md>) `7b6bd0f2495e971908ed9ce90e03381268d0c3f7d658196c6f76ec6cce1cf8d6`
- [v243_state_conditioned_bridge_audit.md](<v243_state_conditioned_bridge_audit.md>) `fcb74396f6e9642a818c442f491e78389c49e532063a78d6b0ceb62fbf814593`
- [v243_shared_conductor_averages.md](<v243_shared_conductor_averages.md>) `9f1f5d6b8de4ea205a69389772642fbeedc98f70a9826f80c2561a900cc99a07`
- [area_query_exponents_for_jittered_renewal_clocks.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/area_query_exponents_for_jittered_renewal_clocks.pdf>) `ff3dc05c7832a4fc1b3056ee9bb17a4b1faeacc90e3d63dc30b6a984b9a10af7`
- [area_query_exponents_for_jittered_renewal_clocks.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/area_query_exponents_for_jittered_renewal_clocks.tex>) `f260bea4b24b144ab690f41346a42a1623035673c1e5ef57fc6bf464e4e302c8`
- [adaptive_area_lower_bounds_for_perturbed_renewal_times.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/adaptive_area_lower_bounds_for_perturbed_renewal_times.pdf>) `d65178b60e48b1a99d6f7525ef9c4459b098192445c4efd96a650b60a0abaa32`
- [adaptive_area_lower_bounds_for_perturbed_renewal_times.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/adaptive_area_lower_bounds_for_perturbed_renewal_times.tex>) `b42fa388a6f4f2fff3acea878c409a79daccc0d79a5ab07f17919fdb126f5d26`
- [joint_conductor_averages_in_short_chen_cycles.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/joint_conductor_averages_in_short_chen_cycles.pdf>) `2a856cf0ce5b6786cfde87101a6b7bf36f1bc960b746982c6d520faf486364b7`
- [joint_conductor_averages_in_short_chen_cycles.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/joint_conductor_averages_in_short_chen_cycles.tex>) `18d7a510d8a5a604e770a982d2e81cf793bef9749a5278a532f0506201984e70`
- [area_sampling_with_two_coordinate_errors.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/area_sampling_with_two_coordinate_errors.pdf>) `38c9b058203cd1fa8e87b69f5c04b3933f2971703a0eaca14f76900d36c0e35d`
- [area_sampling_with_two_coordinate_errors.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/area_sampling_with_two_coordinate_errors.tex>) `d173c23abf550e4158abe69738f3acd09b8530f3612fe71382c637a3a03017a6`
- [centered_gram_in_short_chen_cycles.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/centered_gram_in_short_chen_cycles.pdf>) `9d6de0dcd110085fde8e26051607eed39268769b349bd94f8fcc4116603aaced`
- [centered_gram_in_short_chen_cycles.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/centered_gram_in_short_chen_cycles.tex>) `26a9703e3e513e247b0eb0c464506c9e2c65182a34f059c8e9ab738e07fa5831`
- [goldbach_automatic_IV_v1.6.1.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.pdf>) `686277a3e978a8c06b8afd16c038ec951c3f20c762e20ce444c84fdbc8a24b37`
- [goldbach_automatic_IV_v1.6.1.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.tex>) `9b7caba621e18b89e1ed9ef0249fe72ac323ef313cda088a9e1fd46200dc5729`
- [思路图_真陈氏四环的共享模联合估计.tex](<../../GPT和Claude之间的文件移交/思路图/思路图_真陈氏四环的共享模联合估计.tex>) `aa1d04ec5c1f1589f61ac5f698b28cee88d25c9595678a6c2f00e9ab3048369b`
- [思路研究图_单标量响应反演粗路径.tex](<../../新论文成稿2/_说明源文件/思路研究图_单标量响应反演粗路径.tex>) `67a9c2f84705e9de546c44afe3d7b36f048307208463a40b937d11da76b6aac7`
- [v242_physical_clock_jitter_and_chen_conductor_profiles_换席复放.md](<v242_physical_clock_jitter_and_chen_conductor_profiles_换席复放.md>) `bc17cb9736737081eef19f92cd35a39696b8584eadd6d4a68f1238b056c1c7f5`
- [v243_scalar_inverse_replay.py](<v243_scalar_inverse_replay.py>) `27ebc7801fc93ced6e2ea44f9f51ca8bf3b2eb618d2fd73dc2d8be052baa7324`
- [v243_scalar_response_duration_replay.py](<v243_scalar_response_duration_replay.py>) `67c95cbb246e3529d80f8a2c56ce0c7689b11a33a81422e2a02fe6cce4dfe251`
- [v243_state_conditioned_bridge_replay.py](<v243_state_conditioned_bridge_replay.py>) `32c20bb346e39cd9a98e09983385d0f5c1092eecaf0a37922236aa86a2721557`
- [v243_shared_conductor_averages_replay.py](<v243_shared_conductor_averages_replay.py>) `07d58835dda110e204176ca20924a8caec19ee0f56cb95ad189c59ef68f97a39`
- [v242_exact_physical_clock_replay.py](<v242_exact_physical_clock_replay.py>) `5c453968fbb690a5c6140eb4d9f7da1d18e6fc5c3d7878ea1ec26d113710989f`
- [v242_local_clock_reset_replay.py](<v242_local_clock_reset_replay.py>) `9101e0525b9703bfe4d23b9c43c71b436e398a5eb4ad9c1d62b60c0327892c3e`
- [v242_perturbed_timing_bridge_replay.py](<v242_perturbed_timing_bridge_replay.py>) `ab65883c18c52b69e74d310c1fd0999f3d259d2e21011b5cfe3be2b486e97370`
- [v242_joint_conductor_averages_replay.py](<v242_joint_conductor_averages_replay.py>) `a00e7dbd8aec48ca4e8021bcf1b9d160693ad3b7dc89b7413714b2b5acfd6c3c`
- [v241_vertical_noise_replay.py](<v241_vertical_noise_replay.py>) `68082164bf6c5a41f49ea9f65f42061645dd5dcb091adf0a1d3410afdccb92ed`
- [v241_centered_gram_cycles_replay.py](<v241_centered_gram_cycles_replay.py>) `c7c4fe37b3b175bb87a94c767b97438b7563c1863408fd4739477e65a0080a66`
- [v239_exact_irrational_clock_replay.py](<v239_exact_irrational_clock_replay.py>) `06de1006207856858307eec8818890b2e933ddf237cca7e8abc3730895204bdf`
- [v228_single_top_incidence_replay.py](<v228_single_top_incidence_replay.py>) `f28937fec48b3654f961feb27cce918447aefdbc56ff0b1371155203bf4d4d27`
