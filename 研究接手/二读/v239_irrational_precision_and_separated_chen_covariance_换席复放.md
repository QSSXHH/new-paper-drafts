# 精度分离与真陈氏分离箱协方差

2026-12-06 GMT。保存按项目分开的证明稿、独立二读和可运行复算。

## 随机分析

- **同一模型的精度分离。** 两条更新格网间距之比无理，独立相位和初始速度未公开。短窗四点判定给出真实速度折点，三角形不等式取等保证极端斜率，连续抖动排除伪折点。校准后，精确净位置的整数模表示唯一拆开两源位移。结合只看背景位移的自适应分割和局部重建，对所有 \(\delta>0\) 至多 \(O(n^\delta)\) 次查询就能恢复面积轨道、粗路径提升和实际非交换方程终值。
- **有界误差下界。** 同一代表性的主钟环境调制、背景钟返长独立同分布的模型，给任意固定 \(K>0\) 的最坏情形水平误差，面积及实际方程的一致恢复要求 \(M_n/n^{1-s/\alpha}\to\infty\)。已有上界多对数因子。单块的真更新桥、无理余类覆盖、长脉冲面积符号给出下界。下界当前用背景返长的独立局部极限定理。初评强 L3，列 L2 工具候选。
- **复核入口。** 主稿第 2–4 节核折点、四个速度陪集和只依赖背景的搜索树，第 5–7 节核端点桥、似然二范数和实际方程分离。4 页伴稿独立给终点面积的同阶下界。周期事件序列解交错和本稿混合位置自适应观测的输入不同。 [Casey](https://doi.org/10.3390/math14101660) · [Berger](https://doi.org/10.1214/19-EJP308)

## 第 13 篇

- **分离箱正主项。** 按实际对数余因子切两个相隔常数的箱。在原左根、短素数窗、真远距和右臂排除下，普通部分每箱显式中心为 \(-\binom{21}{9}(W_0/r)\mu_J\)，其乘积在单位权两箱给正主项。剩余稀有项必须抵消才可能得到原全顶层的幂节省。
- **物理四环。** 用 \((q/D)^{1/2}\) 归一真陈氏发生矩阵的列，四次矩中恰一处去均值的项精确提取单位权物理方差。剔除重复位置、重复短素数和共享至少十一素因子的坏四环有幂节省。真四环的单边精确上界将控制全体有界右权的固定频率 \(t=0\) 全顶层。四环主项和原权目标仍开放，第 13 篇维持 L2 方向候选。
- **复核入口。** 先核第 2 节实际尖切的模 \(rm\) 计数、普通项选择偏差和两箱物理远距误差。再核第 3 节列归一、四环碰撞预算与 Schatten-4 归约。可运行证书检查有限恒等式及指数预算。

## 换席复算

- 两份 PDF 图谱分别新增数论第 143 页、概率第 138 页。旧页逐页比对渲染指纹，新增页和项目 README 链至实际 TeX/PDF。
- 论文、审读、图谱新增页源文件及复算脚本共 36 项 SHA-256。12 个脚本涵盖本轮两种观测和数论四环，以及之前的短带、共环境和真实顶层复算。
- 复算入口为 `python -X utf8 -B "研究接手/复算/verify_handoff.py" "研究接手/二读/v239_irrational_precision_and_separated_chen_covariance_换席复放.md" --replay`。

## 文件指纹

- [exact_and_noisy_area_sampling_on_incommensurable_clocks.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/exact_and_noisy_area_sampling_on_incommensurable_clocks.pdf>) `34ce59881a385bb5c2709fab755838699439c5ef76f28067cdec00ea0481e5a2`
- [exact_and_noisy_area_sampling_on_incommensurable_clocks.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/exact_and_noisy_area_sampling_on_incommensurable_clocks.tex>) `63e2740ca7374c6aa617eb920b48051910c6699fc8290437c3d73b18238a0058`
- [bounded_error_area_lower_bounds_on_incommensurate_grids.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/bounded_error_area_lower_bounds_on_incommensurate_grids.pdf>) `e5e7da2f6d99ddf536e0ce33f4db6efde0bb55762b6dfa1131c56684c7a0aa39`
- [bounded_error_area_lower_bounds_on_incommensurate_grids.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/bounded_error_area_lower_bounds_on_incommensurate_grids.tex>) `ba88012736fac23794e64d0697910f75bd3d8b81ceaef617d6403fe534e98360`
- [separated_cofactor_covariance_in_chen_dispersion.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/separated_cofactor_covariance_in_chen_dispersion.pdf>) `8f9ac2055cfda5b2128ae1d59f3247ed56505d1431311b383de485811a4d0d5f`
- [separated_cofactor_covariance_in_chen_dispersion.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/separated_cofactor_covariance_in_chen_dispersion.tex>) `0f4a020dba1c56d169c221cd0af672e6ea1cc7d4cb95fb7f4ab844f6baaefabc`
- [v239_exact_irrational_clock_scout_audit.md](<v239_exact_irrational_clock_scout_audit.md>) `c5e7a0be226f9d8f50a5b864ef3c53a3c8738b6c433df99ec244efe3f3a78171`
- [v239_bounded_error_incommensurate_audit.md](<v239_bounded_error_incommensurate_audit.md>) `fc0ae7c57e0471f1f2492b6a85905b9dadb0c184aefe28e22883bbc7ba801552`
- [v239_separated_cofactor_covariance.md](<v239_separated_cofactor_covariance.md>) `c4c03e70ca53d1854e0052818918425f9497a0a49d83d048db4f4eaf9bd5d00d`
- [adaptive_area_sampling_on_offset_renewal_grids.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/adaptive_area_sampling_on_offset_renewal_grids.pdf>) `3c4f1fe8ea26e5f3c6146744be87e12c461fb11c2e5132a96b7de905380326de`
- [adaptive_area_sampling_on_offset_renewal_grids.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/adaptive_area_sampling_on_offset_renewal_grids.tex>) `70b71d60a52231a6bb0bc31fba58fcf2363781ea83f0fb74f9fd51d05faf91a8`
- [adaptive_area_lower_bounds_on_shifted_integer_clocks.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/adaptive_area_lower_bounds_on_shifted_integer_clocks.pdf>) `493846f29d77a00058ade1357d94116d0a0163f2a40344b608475e04f61001a5`
- [adaptive_area_lower_bounds_on_shifted_integer_clocks.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/adaptive_area_lower_bounds_on_shifted_integer_clocks.tex>) `f6e36092ac321c104afd6bc3fc7aeb954a2aa81743a9addfc5b08d2360facd16`
- [short_cofactor_bands_in_chen_dispersion.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/short_cofactor_bands_in_chen_dispersion.pdf>) `84ab64306a46a9a1a459ec53d1620fbcccc79500f73c47ac8be8f75b1408a7ea`
- [short_cofactor_bands_in_chen_dispersion.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/short_cofactor_bands_in_chen_dispersion.tex>) `a0e84992954b409dd26e36637120bfad359d28f84fdd4d7da0568e2bc4423353`
- [area_sampling_in_a_shared_markov_environment.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/area_sampling_in_a_shared_markov_environment.pdf>) `752b4a9cc197ff1562e0953200d836c147376664a2e71ee762aa140088bc28f3`
- [area_sampling_in_a_shared_markov_environment.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/area_sampling_in_a_shared_markov_environment.tex>) `6bf75c06d6c2705bf0ca593662cd594e2e49e15ec384827c40cdac582099b3c2`
- [conditional_quotient_moments_in_chen_rows.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/conditional_quotient_moments_in_chen_rows.pdf>) `6727a423f844c48b5fe2e9d85ae6342a7619a66f0f427d036347f64cc327fcb0`
- [conditional_quotient_moments_in_chen_rows.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/conditional_quotient_moments_in_chen_rows.tex>) `989318259d2852999475a2fb3b6e3c6694f34a134deeff010a29793f0a6901fd`
- [goldbach_automatic_IV_v1.6.1.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.pdf>) `686277a3e978a8c06b8afd16c038ec951c3f20c762e20ce444c84fdbc8a24b37`
- [goldbach_automatic_IV_v1.6.1.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.tex>) `9b7caba621e18b89e1ed9ef0249fe72ac323ef313cda088a9e1fd46200dc5729`
- [v239_exact_irrational_clock_replay.py](<v239_exact_irrational_clock_replay.py>) `06de1006207856858307eec8818890b2e933ddf237cca7e8abc3730895204bdf`
- [v239_bounded_error_incommensurate_replay.py](<v239_bounded_error_incommensurate_replay.py>) `8a3269d716c1e83ba30ebe2d7bbb79e155d896c8204715cd72a8368108102c59`
- [v239_separated_cofactor_covariance_replay.py](<v239_separated_cofactor_covariance_replay.py>) `3ed9b0e5202ae8aed5bde4620aad2b150a539ddbcef5a339b6f01765c692665c`
- [v238_arithmetic_shared_clock_replay.py](<v238_arithmetic_shared_clock_replay.py>) `0cad6afd4d4afedcbcb41cd6d732cac348e18b3797de26e2dc920458292e6929`
- [v238_shifted_integer_clock_replay.py](<v238_shifted_integer_clock_replay.py>) `15bfdf8ac729cc18a77c33ed1c446e76c0d4650decffab80694c34c51864687c`
- [v238_short_cofactor_bands_replay.py](<v238_short_cofactor_bands_replay.py>) `26bc2663435cfe78deabb52d2e0a800ac2de553c4a3258aefea85b95e5b84cd4`
- [v237_shared_environment_upper_replay.py](<v237_shared_environment_upper_replay.py>) `46192fb0bf834745a2820f03ab1084ec130328574de3a0bbfc925be3179f2de2`
- [v237_shared_environment_replay.py](<v237_shared_environment_replay.py>) `994bd1e6b864087242a5daec11b9b8589546c8dfccde5118619e044ffc8ac9ff`
- [v237_conditional_quotient_moments_replay.py](<v237_conditional_quotient_moments_replay.py>) `95f381adb6c14380783ee4fb12e9682ca51bbfc21910b3b944bd2acb67de8273`
- [v236_saturation_derivative_replay.py](<v236_saturation_derivative_replay.py>) `02f9d83d143df1182c9f5f1f4035e01dbf76029e251e6d8f0277c18bdec5c0c1`
- [v236_signed_gates_typical_rows_replay.py](<v236_signed_gates_typical_rows_replay.py>) `6681b55fd5ee1b628975dfe0b42b7ae598ea5411d91e1f4f9b9d7347b30c926e`
- [v228_single_top_incidence_replay.py](<v228_single_top_incidence_replay.py>) `f28937fec48b3654f961feb27cce918447aefdbc56ff0b1371155203bf4d4d27`
- [v238_offset_renewal_grids_and_short_cofactor_bands_换席复放.md](<v238_offset_renewal_grids_and_short_cofactor_bands_换席复放.md>) `9914985753827cf289c7b20ae8c6fb307e4266d88f1f4deec4a7de717ffd3bd8`
- [思路图_真陈氏分离余因子箱的协方差与四环.tex](<../../GPT和Claude之间的文件移交/思路图/思路图_真陈氏分离余因子箱的协方差与四环.tex>) `d800fabebec3c494b8e9c1dc0714efa642893ba8b42878c801d908278067d97b`
- [思路研究图_无理格相的精确与有噪采样.tex](<../../新论文成稿2/_说明源文件/思路研究图_无理格相的精确与有噪采样.tex>) `ec19a114df663a53bebd81fe3f7c40df51e51541dd534299d28737652490bf93`
