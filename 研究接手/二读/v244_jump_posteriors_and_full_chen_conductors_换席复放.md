# 跳跃后验与真陈氏全导体

2026-12-06 GMT。本轮按项目保留主结果、反例、原始窗口和复算。

## 随机分析

- **标量响应的全路径后验。** 对有限个相互独立的对称稳定源和处处非零的标量向量场，先由流的反函数和雅可比写各源推送的 Lévy 核。给定整条 càdlàg 标量响应，每次跳跃的来源按核比例独立分配。证明在跳跃发生时逐带揭示辅助均匀数，重标后的原生点测度具有确定性补偿，因而仍有独立 Poisson 法则。把响应截断换回原生截断，利用 Marcus 方程强解唯一性把新标记的联合律识别为原来的联合律。 [6 页主稿](<../../新论文成稿2/弱依赖驱动的粗路径极限/jump_label_posteriors_for_scalar_rough_responses.pdf>) · [独立审读](<v244_jump_posterior_audit.md>)
- **联合后验解析及其方向衰减。** 对背景与面积方向 \(1,G=(1+y^2)^{-1}\)，稳定指数 \(s\in(1,2)\) 和 \(1\)，给定响应的水平、面积终值有联合解析密度。精确的方向对数衰减率为
  \[
  -\pi a_C\int_0^T |\theta_C-G(Y_{t-})\theta_H|\,dt .
  \]
  这是由路径所经历的状态决定的正定范数的负值。即使再给精确水平终值，也无法让面积终值进入收缩误差窗的成功率保持正下界。一般稳定多源还有条件平滑指数，以及由沿途向量场倒数的差向量张成性给出的联合平滑判据。频网指数鞅、均匀插补和固定状态的解析零集负责精确衰减的尾部。
- **有限记录与极限的接口。** 原独立续生模型按两类大事件收敛到同一 Marcus 响应。截断的大事件有单调变位，小事件用有符号带的 Young 变差控制。于是同记录的响应和面积终值联合收敛于普通标量 \(M_1\) 乘终值空间。序贯地对 \(M_1\) 收敛路径作一致连续的估计器族，在任何渐缩误差窗下成功率趋零。上轮有限记录的多对数查询恢复通过读取在此极限中被压缩的物理持续时间实现。
- **多初值的构造性反演。** 两轴的相对流坐标若解析且导数无非零周期，两个不同初值足以辨认连续分布的单轴跳。三次模型的组合跳，三个响应对已知顺序有全局显式逆，未知顺序且联合跳幅有密度也可几乎处处识别。两个响应即使局部满秩也存在两套不同的组合跳。七个响应可对任意非退化混合跳识别这两种顺序及大小。各跳已辨且叠加场有左逆时，也可恢复连续半鞅驱动。 [6 页伴稿](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/inverting_collapsed_jumps_from_multiple_responses.pdf>) · [独立审读](<v244_collapsed_jump_inverse_audit.md>)
- **前沿对照。** Hausenblas–Panda–Kumar 已描述非单射跳系数的一跳条件核。本稿的落点是强解联合律下的全路径后验、方向傅里叶渐近和物理时长压缩造成的可辨识损失。Bailleul–Diehl 的连续粗控制逆问题建立局部秩条件。Morrish 等论证给定连续响应的相容控制近似。伴稿讨论组合瞬时跳跃的全局逆、次序和满秩双解。概率方向可按 L2 工具候选继续推进。 [Hausenblas 等，Remark 4.10](https://arxiv.org/pdf/2611.34119#page=27) · [Bailleul–Diehl](https://doi.org/10.1137/140995982) · [Morrish 等](https://doi.org/10.1137/25M177148X)

## 第 13 篇

- **全导体与均方障碍。** 两两互素的原物理短窗中，四模完整导体的整数谐波比例趋 1，薄总频切片中也成立。实际短素数求逆谱在可移动的谐波窗上有对角均方主项。联合薄片内，两个交替平方范数各自有严格下界，所以这一对范数做直接 Cauchy 的乘积会超过所需原方差尺度，即使短素数集只含一个素数。 [5 页证明](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/full_conductor_sectors_in_short_chen_cycles.pdf>) · [数论席审读](<v244_full_conductor_sectors.md>)
- **带符号物理端点工具。** 用同一槽的实际 CRT 根做莫比乌斯投影。选择保留物理端点的顶点集合必须覆盖四边，余下完全保留原短素数数据和中心化符号，因而可写为投影后的物理算子迹。先以原位 Poisson 完成两个相对顶点，给 \(O(U^2 B_0^4)\) 的有符号估计。通常密度时相对逐元界去掉两个谐波长度。完整方差还需要余下的有符号关联估计，第 13 篇维持 L2 方向候选。

## 换席

- 随机分析和数论思路图分别增加第 143、148 页，原图历史页做逐页渲染比对。README 编译入口核查相应 TeX/PDF 及现行第 13 篇链接。
- 核验 36 项文件指纹，复放 12 支脚本。新项包括条件跳标、解析碰撞、方向范数、三轨/七轨组合跳反演、真短素数全高频与带符号原物理恒等式。
- 复算入口 `python -X utf8 -B "研究接手/复算/verify_handoff.py" "研究接手/二读/v244_jump_posteriors_and_full_chen_conductors_换席复放.md" --replay`。

## 文件指纹

- [jump_label_posteriors_for_scalar_rough_responses.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/jump_label_posteriors_for_scalar_rough_responses.pdf>) `8b383afb12872711841e92f8737c47dbff9322205f53d838defe5d619911f6be`
- [jump_label_posteriors_for_scalar_rough_responses.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/jump_label_posteriors_for_scalar_rough_responses.tex>) `af40029b483194e4877d5ba4eb9c045e13c95c978a74d79b42b1d64042c227d7`
- [inverting_collapsed_jumps_from_multiple_responses.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/inverting_collapsed_jumps_from_multiple_responses.pdf>) `0d2e603b7b8691db1c10767725bd0dac6d182198aa01117c7e35f917bd20389e`
- [inverting_collapsed_jumps_from_multiple_responses.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/inverting_collapsed_jumps_from_multiple_responses.tex>) `390a5a6d3e92aa2821321c83ac6270774b277f738d00db5a873e2dea988015da`
- [full_conductor_sectors_in_short_chen_cycles.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/full_conductor_sectors_in_short_chen_cycles.pdf>) `487580ca70b20b01fea1d49425e63886840a8361fa63739b372f37736e0fae08`
- [full_conductor_sectors_in_short_chen_cycles.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/full_conductor_sectors_in_short_chen_cycles.tex>) `97bf96e7b1f994b1a36e59f97517efe2f4f196d32fe592bc57ef8327628f6fb3`
- [v244_jump_posterior_audit.md](<v244_jump_posterior_audit.md>) `66bed8bb3216ff5ee39bf8badc66df55fd002509a6c5af7888707607bd3f280a`
- [v244_collapsed_jump_inverse_audit.md](<v244_collapsed_jump_inverse_audit.md>) `37436c0b6cd2fb5d346fafbe9d38ba0c4d924ab12d711f4476a3929054f94507`
- [v244_full_conductor_sectors.md](<v244_full_conductor_sectors.md>) `bea5e6598d02b1c4d0cd4e2c00ed4c7fa3fcd49758006f9012c65bada6abf523`
- [sparse_scalar_response_inversion_for_renewal_rough_paths.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/sparse_scalar_response_inversion_for_renewal_rough_paths.pdf>) `879f36365121f3425addd4acd40f276041371494cfa1bfc29107f882ad5b9434`
- [sparse_scalar_response_inversion_for_renewal_rough_paths.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/sparse_scalar_response_inversion_for_renewal_rough_paths.tex>) `f6619514c604a9a87e1c4e5f2bb723062c6a4328927dad2af76487425bbf1d34`
- [state_conditioned_bridges_for_perturbed_renewal_clocks.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/state_conditioned_bridges_for_perturbed_renewal_clocks.pdf>) `062d8e8573850b3ea5ea314faf1b5d4d9a801cd12a5af92b6e256d08aba74c7a`
- [state_conditioned_bridges_for_perturbed_renewal_clocks.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/state_conditioned_bridges_for_perturbed_renewal_clocks.tex>) `de6cf0bea013b4fd30ed627d23ad8512ce0feb80e408fa132e54ebaf1cf687c9`
- [shared_factors_in_joint_chen_conductor_averages.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/shared_factors_in_joint_chen_conductor_averages.pdf>) `f91c16326ffa8b590e755cf73bd76e17dbf8a01486fd140ebde2a8c37662fbee`
- [shared_factors_in_joint_chen_conductor_averages.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/shared_factors_in_joint_chen_conductor_averages.tex>) `0f9cc5556f338befc9c6bcabdc41c3054a134096ee5c431aea40ad81c7fa9268`
- [area_query_exponents_for_jittered_renewal_clocks.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/area_query_exponents_for_jittered_renewal_clocks.pdf>) `ff3dc05c7832a4fc1b3056ee9bb17a4b1faeacc90e3d63dc30b6a984b9a10af7`
- [area_query_exponents_for_jittered_renewal_clocks.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/area_query_exponents_for_jittered_renewal_clocks.tex>) `f260bea4b24b144ab690f41346a42a1623035673c1e5ef57fc6bf464e4e302c8`
- [adaptive_area_lower_bounds_for_perturbed_renewal_times.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/adaptive_area_lower_bounds_for_perturbed_renewal_times.pdf>) `d65178b60e48b1a99d6f7525ef9c4459b098192445c4efd96a650b60a0abaa32`
- [adaptive_area_lower_bounds_for_perturbed_renewal_times.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/adaptive_area_lower_bounds_for_perturbed_renewal_times.tex>) `b42fa388a6f4f2fff3acea878c409a79daccc0d79a5ab07f17919fdb126f5d26`
- [joint_conductor_averages_in_short_chen_cycles.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/joint_conductor_averages_in_short_chen_cycles.pdf>) `2a856cf0ce5b6786cfde87101a6b7bf36f1bc960b746982c6d520faf486364b7`
- [joint_conductor_averages_in_short_chen_cycles.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/joint_conductor_averages_in_short_chen_cycles.tex>) `18d7a510d8a5a604e770a982d2e81cf793bef9749a5278a532f0506201984e70`
- [思路图_真陈氏全导体的均方与物理展开.tex](<../../GPT和Claude之间的文件移交/思路图/思路图_真陈氏全导体的均方与物理展开.tex>) `e69dd043f74342ce96e55705b26183430979d827767df0c06678a241c3497244`
- [思路研究图_标量跳跃响应的条件分布.tex](<../../新论文成稿2/_说明源文件/思路研究图_标量跳跃响应的条件分布.tex>) `3e84fac3d77d96f62b8e5c78f481beed05407ccadbca946a72ed467afd777657`
- [v243_scalar_response_inversion_and_chen_shared_conductors_换席复放.md](<v243_scalar_response_inversion_and_chen_shared_conductors_换席复放.md>) `3d281271fc76f78b07ed22685d905db0a1e7d16c75857acfb6771caa67d6329a`
- [v244_scalar_jump_geometry_replay.py](<v244_scalar_jump_geometry_replay.py>) `23f0207f8c9678c124177060e01c0cf5a5b5d39e36a147b1786e5ab68f7267d1`
- [v244_jump_posterior_replay.py](<v244_jump_posterior_replay.py>) `2e365bcda8862531aea86448aa117d4e9f48502d1a6e2d4c6b16f0c49ca8b049`
- [v244_collapsed_jump_inverse_replay.py](<v244_collapsed_jump_inverse_replay.py>) `3bb725958427f88d852aff12dd18b91224bc179fe67f3a1c05bcd2e8e365241f`
- [v244_full_conductor_sectors_replay.py](<v244_full_conductor_sectors_replay.py>) `376964ea735bde5ebd56c38a43faa3a6186704c28ef11257a2728ae164d24364`
- [v243_scalar_inverse_replay.py](<v243_scalar_inverse_replay.py>) `27ebc7801fc93ced6e2ea44f9f51ca8bf3b2eb618d2fd73dc2d8be052baa7324`
- [v243_scalar_response_duration_replay.py](<v243_scalar_response_duration_replay.py>) `67c95cbb246e3529d80f8a2c56ce0c7689b11a33a81422e2a02fe6cce4dfe251`
- [v243_state_conditioned_bridge_replay.py](<v243_state_conditioned_bridge_replay.py>) `32c20bb346e39cd9a98e09983385d0f5c1092eecaf0a37922236aa86a2721557`
- [v243_shared_conductor_averages_replay.py](<v243_shared_conductor_averages_replay.py>) `07d58835dda110e204176ca20924a8caec19ee0f56cb95ad189c59ef68f97a39`
- [v242_exact_physical_clock_replay.py](<v242_exact_physical_clock_replay.py>) `5c453968fbb690a5c6140eb4d9f7da1d18e6fc5c3d7878ea1ec26d113710989f`
- [v242_perturbed_timing_bridge_replay.py](<v242_perturbed_timing_bridge_replay.py>) `ab65883c18c52b69e74d310c1fd0999f3d259d2e21011b5cfe3be2b486e97370`
- [v242_joint_conductor_averages_replay.py](<v242_joint_conductor_averages_replay.py>) `a00e7dbd8aec48ca4e8021bcf1b9d160693ad3b7dc89b7413714b2b5acfd6c3c`
- [v228_single_top_incidence_replay.py](<v228_single_top_incidence_replay.py>) `f28937fec48b3654f961feb27cce918447aefdbc56ff0b1371155203bf4d4d27`
