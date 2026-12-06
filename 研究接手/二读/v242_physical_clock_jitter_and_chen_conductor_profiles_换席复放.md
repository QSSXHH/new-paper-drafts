# 真实时钟扰动与真陈氏联合导体

2026-12-06 GMT。本轮按项目保留数学陈述、独立核查和精确复算。

## 随机分析

- **真实续生时长的匹配查询指数。** 固定两条独立重尾原生钟，格宽比坏逼近。每胞真实时长增添独立、中心、有界光滑密度的连续扰动，规模 \(\epsilon_n\asymp n^{-\kappa}\)。如果横向误差为 \(n^{-\beta}\)，查询幂为
  \[
      \min\{1-s/\alpha,\ (1-\min\{\alpha\beta,\nu\kappa\})_+\},
      \qquad \nu=(1/\alpha+1/2)^{-1}.
  \]
  精确横向取 \(\beta=\infty\)。同一模型匹配上下界，适用于归一面积和实际非交换方程终值。适用脉冲构造为固定稀占时反射族，纵向容差可取 \(o(\rho_L)\)，\(L=n^{1/\alpha}\)。8 页主稿与 6 页独立下界，列 L2 工具候选。
- **同记录上界。** 每个根窗前重新提取相位候选，对有符号和无符号的真实时长抖动同时截断，得到块内 \(\epsilon_n\sqrt b\) 乘多对数误差。沿用真短位移排异和带噪成对多数。相关胞根的硬截预算按标签前可预测计数和标签后新鲜尾复核。局部名义表只找真胞，细阶段在原记录上完成。
- **真实端点下界。** 潜在 native 切点的区块替换同时匹配两个实际返程时刻与合位移。真实位置完全精确时，标记匹配事件的外部轨迹逐点相同；横噪为主时只在合位移作一次窄箱匹配。相位扰动的密度和原生位移局部极限分开控制，再用普通子分布薄耦合排除查询命中。独立稿还给出 \(b\asymp L^s\) 的局部桥分离，多用原生点质量假设，范围为已知名义桥端点。
- **文献层次。** Berger 的更新局部极限用在原生长度，Alsmeyer 的叠加更新定理研究前向时钟。Foster–Jelinčič 分析布朗适应积分的面积偏差，本稿分析实际钟抖动下的同轨查询信息。 [Berger](https://doi.org/10.1214/19-EJP308) · [Alsmeyer](https://doi.org/10.1016/0304-4149(95)00079-8) · [Foster–Jelinčič](https://arxiv.org/abs/2311.14201)

## 第 13 篇

- **高低导体联合工具。** 保留中心化的四个非零顶点和原短素数。逐素因子的求逆排列与本原频率投影可交换，把低导体能量转成加法大筛；高模的共同 \(d\overline b\) 用共享整数格纤维估计。非共线纤维由行列式控制，富纤维集中在过原点的原始射线，单独在能量中收费。
- **真实循环结论。** 在原相邻互素、高模与低导体单位条件下，选导体有 \(k,l\) 个池素因子，共 \(e\) 个。\(2k+2l-3e\le4\) 给归一幂节省，包含不同单池素、同导体至多四因子和若干嵌套情形；另有三活跃中一个一或二因子的族。实际模数投影给出富纤维超过逐纤维面积界的例子。该例只检验投影，完整四个顶点和真实素数相位还有额外条件。其他高导体及高相邻共享仍待估计。第 13 篇维持 L2 方向候选。 [Montgomery–Vaughan](https://doi.org/10.1112/S0025579300004708) · [Pascadi](https://arxiv.org/html/2611.34917v1) · [Wright](https://arxiv.org/html/2604.25177v2)

## 换席

- 概率、数论两项目思路图分别增加第 141、146 页，历史页逐页渲染比对。
- 36 项文件指纹与 12 份复算。新项包含真实重计时、两时钟和总位移的精确外接、中心化相位的共享比值、原生本原能量与富纤维。
- 复算入口 `python -X utf8 -B "研究接手/复算/verify_handoff.py" "研究接手/二读/v242_physical_clock_jitter_and_chen_conductor_profiles_换席复放.md" --replay`。

## 文件指纹

- [area_query_exponents_for_jittered_renewal_clocks.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/area_query_exponents_for_jittered_renewal_clocks.pdf>) `ff3dc05c7832a4fc1b3056ee9bb17a4b1faeacc90e3d63dc30b6a984b9a10af7`
- [area_query_exponents_for_jittered_renewal_clocks.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/area_query_exponents_for_jittered_renewal_clocks.tex>) `f260bea4b24b144ab690f41346a42a1623035673c1e5ef57fc6bf464e4e302c8`
- [adaptive_area_lower_bounds_for_perturbed_renewal_times.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/adaptive_area_lower_bounds_for_perturbed_renewal_times.pdf>) `d65178b60e48b1a99d6f7525ef9c4459b098192445c4efd96a650b60a0abaa32`
- [adaptive_area_lower_bounds_for_perturbed_renewal_times.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/adaptive_area_lower_bounds_for_perturbed_renewal_times.tex>) `b42fa388a6f4f2fff3acea878c409a79daccc0d79a5ab07f17919fdb126f5d26`
- [joint_conductor_averages_in_short_chen_cycles.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/joint_conductor_averages_in_short_chen_cycles.pdf>) `2a856cf0ce5b6786cfde87101a6b7bf36f1bc960b746982c6d520faf486364b7`
- [joint_conductor_averages_in_short_chen_cycles.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/joint_conductor_averages_in_short_chen_cycles.tex>) `18d7a510d8a5a604e770a982d2e81cf793bef9749a5278a532f0506201984e70`
- [v242_local_clock_reset_audit.md](<v242_local_clock_reset_audit.md>) `f508fd39b4cac37ae4c6a27b166f29b59a4b19c58618e8d8770541a4cb74303d`
- [v242_perturbed_timing_bridge_audit.md](<v242_perturbed_timing_bridge_audit.md>) `a40451c704089b4100cc2704b09f47ebd591750501c5d20be8dada6ec9722afe`
- [v242_joint_conductor_averages.md](<v242_joint_conductor_averages.md>) `8a3f802fc5d31ca81aa7b8a05d960e545069b1076fd34ebd2fd3ffe5782325c1`
- [area_sampling_with_two_coordinate_errors.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/area_sampling_with_two_coordinate_errors.pdf>) `38c9b058203cd1fa8e87b69f5c04b3933f2971703a0eaca14f76900d36c0e35d`
- [area_sampling_with_two_coordinate_errors.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/area_sampling_with_two_coordinate_errors.tex>) `d173c23abf550e4158abe69738f3acd09b8530f3612fe71382c637a3a03017a6`
- [centered_gram_in_short_chen_cycles.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/centered_gram_in_short_chen_cycles.pdf>) `9d6de0dcd110085fde8e26051607eed39268769b349bd94f8fcc4116603aaced`
- [centered_gram_in_short_chen_cycles.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/centered_gram_in_short_chen_cycles.tex>) `26a9703e3e513e247b0eb0c464506c9e2c65182a34f059c8e9ab738e07fa5831`
- [query_precision_tradeoff_for_incommensurable_renewal_clocks.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/query_precision_tradeoff_for_incommensurable_renewal_clocks.pdf>) `ae75a481452522d2527e9e11136a15d4733dad5ee14a3ac34b8e98cf72f94d1e`
- [query_precision_tradeoff_for_incommensurable_renewal_clocks.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/query_precision_tradeoff_for_incommensurable_renewal_clocks.tex>) `0b01e6a65c6aa166c0115ac7ac386962fe68e0ac97637f08cffcc5c7dee265eb`
- [harmonic_sectors_in_short_chen_cycles.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/harmonic_sectors_in_short_chen_cycles.pdf>) `83e5c6195d2a088c15bd73ce51f14b84e3e4a5508244a5cb6fc6cac1ff9f0e54`
- [harmonic_sectors_in_short_chen_cycles.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/harmonic_sectors_in_short_chen_cycles.tex>) `e828426467831f698e035c5ea4b78dc0b51f60464ca1efd7a6b29de43f173286`
- [area_sampling_in_a_shared_markov_environment.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/area_sampling_in_a_shared_markov_environment.pdf>) `752b4a9cc197ff1562e0953200d836c147376664a2e71ee762aa140088bc28f3`
- [area_sampling_in_a_shared_markov_environment.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/area_sampling_in_a_shared_markov_environment.tex>) `6bf75c06d6c2705bf0ca593662cd594e2e49e15ec384827c40cdac582099b3c2`
- [goldbach_automatic_IV_v1.6.1.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.pdf>) `686277a3e978a8c06b8afd16c038ec951c3f20c762e20ce444c84fdbc8a24b37`
- [goldbach_automatic_IV_v1.6.1.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.tex>) `9b7caba621e18b89e1ed9ef0249fe72ac323ef313cda088a9e1fd46200dc5729`
- [v242_exact_physical_clock_replay.py](<v242_exact_physical_clock_replay.py>) `5c453968fbb690a5c6140eb4d9f7da1d18e6fc5c3d7878ea1ec26d113710989f`
- [v242_local_clock_reset_replay.py](<v242_local_clock_reset_replay.py>) `9101e0525b9703bfe4d23b9c43c71b436e398a5eb4ad9c1d62b60c0327892c3e`
- [v242_perturbed_timing_bridge_replay.py](<v242_perturbed_timing_bridge_replay.py>) `ab65883c18c52b69e74d310c1fd0999f3d259d2e21011b5cfe3be2b486e97370`
- [v242_joint_conductor_averages_replay.py](<v242_joint_conductor_averages_replay.py>) `a00e7dbd8aec48ca4e8021bcf1b9d160693ad3b7dc89b7413714b2b5acfd6c3c`
- [v241_amplitude_erasure_replay.py](<v241_amplitude_erasure_replay.py>) `d71aa9101ff26e2d60a46bf0b9e511038f774af6c8c56fcc584a88b2359178d9`
- [v241_vertical_error_majority_replay.py](<v241_vertical_error_majority_replay.py>) `cef82efce5b30652a0eefc8b64bb31e27dad6e7659906383e1f7b20099068ce2`
- [v241_vertical_noise_replay.py](<v241_vertical_noise_replay.py>) `68082164bf6c5a41f49ea9f65f42061645dd5dcb091adf0a1d3410afdccb92ed`
- [v241_centered_gram_cycles_replay.py](<v241_centered_gram_cycles_replay.py>) `c7c4fe37b3b175bb87a94c767b97438b7563c1863408fd4739477e65a0080a66`
- [v240_harmonic_sectors_replay.py](<v240_harmonic_sectors_replay.py>) `e638adc92293ce3021e987016aab1384365424d9068fb039e9b054646221b6d1`
- [v240_vanishing_irrational_error_replay.py](<v240_vanishing_irrational_error_replay.py>) `ce754b2c251690817a25a258428af69fa466c43a89834131e69fdb7a4c3f4b87`
- [v239_exact_irrational_clock_replay.py](<v239_exact_irrational_clock_replay.py>) `06de1006207856858307eec8818890b2e933ddf237cca7e8abc3730895204bdf`
- [v228_single_top_incidence_replay.py](<v228_single_top_incidence_replay.py>) `f28937fec48b3654f961feb27cce918447aefdbc56ff0b1371155203bf4d4d27`
- [v241_two_coordinate_precision_and_centered_chen_cycles_换席复放.md](<v241_two_coordinate_precision_and_centered_chen_cycles_换席复放.md>) `d2b33a7d0d2c005348ef527ef83a5d72e7ed439d5d727dd5d1b985bf348c293c`
- [思路图_真陈氏四环的联合导体估计.tex](<../../GPT和Claude之间的文件移交/思路图/思路图_真陈氏四环的联合导体估计.tex>) `1bbeea69e9ae1bdd511a7587a9c775629e2dfd9267fb1f34e0f0e98c8eff890f`
- [思路研究图_真实时钟扰动下的面积查询.tex](<../../新论文成稿2/_说明源文件/思路研究图_真实时钟扰动下的面积查询.tex>) `c2c09e00b189d32e842cfdc6df60bcb5069c5de961e069069fed88cd726edaa8`
