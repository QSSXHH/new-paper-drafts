# 精度查询率与真陈氏四环谐波

2026-12-06 GMT。按项目记录数学结论、证明接口、独立核验与可运行回执。

## 随机分析

- **匹配的查询幂次。** 在固定的独立重尾双钟模型上，格宽比坏逼近、格相隐藏、纵向精确，水平误差上限为 \(n^{-\beta}\)。面积及实际非交换方程终值的查询幂为 \(\min\{1-s/\alpha,(1-\alpha\beta)_+\}\)。在指数为零的区间，任意小的正查询幂足够，固定次数仍不足。短稿 9 页，初评强 L3，作为 L2 工具候选。
- **上界。** 预先外扩区间端点，使潜在主胞的整段被包住。实测增量若无长度不超过 \(H\) 的主原生整数解释就细分。给出对稀疏错误解释的解析界，主要使用原生反号占用首到后的期望驻留，以及坏逼近旋转的分离。已知或从带误差折点学到格相均可。高精度段另用极值割线和主系数截断推广到两源返长受 Markov 环境调制的模型，\(\beta>\tau/\alpha\) 足够。
- **下界。** 以 \(b=\eta\max(n^{s/\alpha},K_n^{-\alpha})\) 为块长，标签长胞仍为 \(\zeta n^{1/\alpha}\)。两真续生桥的联合局部极限定理给出稠密端点质量。用固定比例的普通中央子分布构造薄匹配，匹配概率和查询命中概率共同乘相同比例，故在临界误差与整个中间段仍成立。核验实际指定方程的两个面积符号和固定查询数的泊松计数。
- **文献对照。** 坏逼近三间距定理给旋转覆盖，Berger 的更新局部极限提供框架。Casey 从已给周期事件时刻解交错，Gaines–Lyons 在布朗数值方程上处理变步长；这里从混合有噪位置读数建立重尾脉冲的匹配查询指数。 [Badziahin–Shallit](https://doi.org/10.5802/jtnb.1236) · [Berger](https://doi.org/10.1214/19-EJP308) · [Casey](https://doi.org/10.3390/math14101660) · [Gaines–Lyons](https://doi.org/10.1137/S0036139995286515)

## 第 13 篇

- **全零与单顶点。** 保留真短素数和原窗口，让物理四环逐顶点 Poisson。全零频给 \(\lambda^4\)，单顶点非零给 \(4\lambda^2W_0\mathcal V/D^2\)，即原物理方差，支持每对模数共享至多十个池素因子，另有幂小误差。
- **低活跃边。** 按局部素因子同余成分记相位守恒，把全零活跃边的非零谐波转成近邻分数簇；归一节省 \(X^{-.10084+o(1)}\)，单活跃边不存在。去掉单顶点项后，双活跃边在相邻模两两互素（允许对边共享），或仅一对相邻模共享且其余互素的配置上节省 \(X^{-.09876+o(1)}\)。共同因子上的真实短素数相容类保留到 Parseval。
- **当前范围。** 全方差、三至四活跃边及剩余多重共享配置开放。数论席定位的误差边界给后续选择，原顶层和陈氏提升仍依赖剩余控制。近期 Kloosterman 分数估计的长度、系数和模数配置需逐项匹配。 [Pascadi](https://arxiv.org/abs/2611.34917) · [Maynard](https://arxiv.org/abs/2006.08250) ? [Wright](https://arxiv.org/abs/2604.25177)

## 换席

- 数学主稿 9 页、含噪下界独立稿 5 页、第 13 篇研究稿 6 页。两项目思路 PDF 分别新增概率第 139 页、数论第 144 页，历史页渲染指纹逐页一致。
- 36 项文件指纹和 12 个可运行复算。有限复放覆盖相位标定、整数占用、稳定桥入箱、薄匹配、四环相位与误差指数。
- 复算入口 `python -X utf8 -B "研究接手/复算/verify_handoff.py" "研究接手/二读/v240_precision_query_tradeoff_and_chen_cycle_resonances_换席复放.md" --replay`。

## 文件指纹

- [query_precision_tradeoff_for_incommensurable_renewal_clocks.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/query_precision_tradeoff_for_incommensurable_renewal_clocks.pdf>) `ae75a481452522d2527e9e11136a15d4733dad5ee14a3ac34b8e98cf72f94d1e`
- [query_precision_tradeoff_for_incommensurable_renewal_clocks.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/query_precision_tradeoff_for_incommensurable_renewal_clocks.tex>) `0b01e6a65c6aa166c0115ac7ac386962fe68e0ac97637f08cffcc5c7dee265eb`
- [vanishing_error_lower_bounds_for_irrational_renewal_grids.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/vanishing_error_lower_bounds_for_irrational_renewal_grids.pdf>) `59ef142753d9fb56010a560f8312804ece52ebbf450a1bafa7b639ac3ae61d2f`
- [vanishing_error_lower_bounds_for_irrational_renewal_grids.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/vanishing_error_lower_bounds_for_irrational_renewal_grids.tex>) `64d5665e5b8452b9f4a84a0b5d071619fe328598b57192f5c6297043eab18b58`
- [harmonic_sectors_in_short_chen_cycles.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/harmonic_sectors_in_short_chen_cycles.pdf>) `83e5c6195d2a088c15bd73ce51f14b84e3e4a5508244a5cb6fc6cac1ff9f0e54`
- [harmonic_sectors_in_short_chen_cycles.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/harmonic_sectors_in_short_chen_cycles.tex>) `e828426467831f698e035c5ea4b78dc0b51f60464ca1efd7a6b29de43f173286`
- [v240_extreme_secant_precision_audit.md](<v240_extreme_secant_precision_audit.md>) `beeeb9c6221d6f2c4ee604dc84bde19c22bbfa0a236b97d7a2bbea196966aa90`
- [v240_vanishing_irrational_error_audit.md](<v240_vanishing_irrational_error_audit.md>) `b20b286b2e8d784dfaf5faee8bcf9c1502ddaea8a18f1fc9be0921a200cf727e`
- [v240_harmonic_sectors.md](<v240_harmonic_sectors.md>) `5eee04be704d27f7bec667a2a2c579870b5340175841565649ab8d21571ca9b6`
- [exact_and_noisy_area_sampling_on_incommensurable_clocks.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/exact_and_noisy_area_sampling_on_incommensurable_clocks.pdf>) `34ce59881a385bb5c2709fab755838699439c5ef76f28067cdec00ea0481e5a2`
- [exact_and_noisy_area_sampling_on_incommensurable_clocks.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/exact_and_noisy_area_sampling_on_incommensurable_clocks.tex>) `63e2740ca7374c6aa617eb920b48051910c6699fc8290437c3d73b18238a0058`
- [bounded_error_area_lower_bounds_on_incommensurate_grids.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/bounded_error_area_lower_bounds_on_incommensurate_grids.pdf>) `e5e7da2f6d99ddf536e0ce33f4db6efde0bb55762b6dfa1131c56684c7a0aa39`
- [bounded_error_area_lower_bounds_on_incommensurate_grids.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/bounded_error_area_lower_bounds_on_incommensurate_grids.tex>) `ba88012736fac23794e64d0697910f75bd3d8b81ceaef617d6403fe534e98360`
- [separated_cofactor_covariance_in_chen_dispersion.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/separated_cofactor_covariance_in_chen_dispersion.pdf>) `8f9ac2055cfda5b2128ae1d59f3247ed56505d1431311b383de485811a4d0d5f`
- [separated_cofactor_covariance_in_chen_dispersion.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/separated_cofactor_covariance_in_chen_dispersion.tex>) `0f4a020dba1c56d169c221cd0af672e6ea1cc7d4cb95fb7f4ab844f6baaefabc`
- [area_sampling_in_a_shared_markov_environment.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/area_sampling_in_a_shared_markov_environment.pdf>) `752b4a9cc197ff1562e0953200d836c147376664a2e71ee762aa140088bc28f3`
- [area_sampling_in_a_shared_markov_environment.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/area_sampling_in_a_shared_markov_environment.tex>) `6bf75c06d6c2705bf0ca593662cd594e2e49e15ec384827c40cdac582099b3c2`
- [single_top_incidence_in_chen_dispersion.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/single_top_incidence_in_chen_dispersion.pdf>) `4ff776286b653393434877a26062e2297b7faea78e9a166ec517e63bbef0fd56`
- [single_top_incidence_in_chen_dispersion.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/single_top_incidence_in_chen_dispersion.tex>) `0511f64097a301e15224075c50d26e036eb850d7a9a8a5ca63cd56132cd57859`
- [goldbach_automatic_IV_v1.6.1.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.pdf>) `686277a3e978a8c06b8afd16c038ec951c3f20c762e20ce444c84fdbc8a24b37`
- [goldbach_automatic_IV_v1.6.1.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.tex>) `9b7caba621e18b89e1ed9ef0249fe72ac323ef313cda088a9e1fd46200dc5729`
- [v240_displacement_exclusion_replay.py](<v240_displacement_exclusion_replay.py>) `402cd9fb8226eff24ad369a247b17e5a34a814a505c661effa78f2b016b304da`
- [v240_extreme_secant_precision_replay.py](<v240_extreme_secant_precision_replay.py>) `dac4219a02b26911b0cc44298b25a8b952587083d1b590e06e6bdd59de84386d`
- [v240_vanishing_irrational_error_replay.py](<v240_vanishing_irrational_error_replay.py>) `ce754b2c251690817a25a258428af69fa466c43a89834131e69fdb7a4c3f4b87`
- [v240_harmonic_sectors_replay.py](<v240_harmonic_sectors_replay.py>) `e638adc92293ce3021e987016aab1384365424d9068fb039e9b054646221b6d1`
- [v239_exact_irrational_clock_replay.py](<v239_exact_irrational_clock_replay.py>) `06de1006207856858307eec8818890b2e933ddf237cca7e8abc3730895204bdf`
- [v239_bounded_error_incommensurate_replay.py](<v239_bounded_error_incommensurate_replay.py>) `8a3269d716c1e83ba30ebe2d7bbb79e155d896c8204715cd72a8368108102c59`
- [v239_separated_cofactor_covariance_replay.py](<v239_separated_cofactor_covariance_replay.py>) `3ed9b0e5202ae8aed5bde4620aad2b150a539ddbcef5a339b6f01765c692665c`
- [v238_arithmetic_shared_clock_replay.py](<v238_arithmetic_shared_clock_replay.py>) `0cad6afd4d4afedcbcb41cd6d732cac348e18b3797de26e2dc920458292e6929`
- [v238_shifted_integer_clock_replay.py](<v238_shifted_integer_clock_replay.py>) `15bfdf8ac729cc18a77c33ed1c446e76c0d4650decffab80694c34c51864687c`
- [v238_short_cofactor_bands_replay.py](<v238_short_cofactor_bands_replay.py>) `26bc2663435cfe78deabb52d2e0a800ac2de553c4a3258aefea85b95e5b84cd4`
- [v237_shared_environment_upper_replay.py](<v237_shared_environment_upper_replay.py>) `46192fb0bf834745a2820f03ab1084ec130328574de3a0bbfc925be3179f2de2`
- [v228_single_top_incidence_replay.py](<v228_single_top_incidence_replay.py>) `f28937fec48b3654f961feb27cce918447aefdbc56ff0b1371155203bf4d4d27`
- [v239_irrational_precision_and_separated_chen_covariance_换席复放.md](<v239_irrational_precision_and_separated_chen_covariance_换席复放.md>) `56fb43e379969121d5120c1e470264cd2969258b96af15f5148e8122a95d24ad`
- [思路图_真陈氏四环的谐波分解.tex](<../../GPT和Claude之间的文件移交/思路图/思路图_真陈氏四环的谐波分解.tex>) `724ddc2a8e95e26c22eb4ae7a0306314efcc434489779e76e994b363e5991822`
- [思路研究图_无理格点的精度与查询率.tex](<../../新论文成稿2/_说明源文件/思路研究图_无理格点的精度与查询率.tex>) `77a060699902f344d40c98d76a8b935fc8b424431db9ab492f8d3f2800ca7570`
