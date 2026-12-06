# 原生碰撞曲线恢复与陈氏三顶联合相位

2026-12-06 GMT。v251 用固定初值的两个标量响应恢复真实平坦尖点台球的宏回返曲线，并给出任意固定阶签名的有噪压缩下界。数论给出原短窗第一个真三顶度型的联合频率归约。

## 随机分析

- **从两个固定初值恢复原生曲线。** 原生离散方程 \(Y^x_{k+1}=(1+\Delta H_k)Y^x_k+\Delta C_k\) 的两条同轨响应取 \(x=0,1\)。响应差的对数给出 \(H\)，与真时钟的差在全记录上有 \(O(n/b_n^2)\) 总变差。固定截断后，CKM 的小值估计、原返时变换和随机偏移网格使各长段孤立。两个内部水平二分恢复其原生时长与端点。对估计窗做逆 Euler 回读，得到全部固定半径带目标曲线，端点原步数误差 \(o_{\mathbb P}(b_n)\)，曲线在任意 \(q>1\) 的 \(q\)-变差里一致恢复。总标量查询量 \(O_{\mathbb P}(\log n)\)，误差允许为 \(O(n^{-b})\)。[9 页论文](<../../新论文成稿2/弱依赖驱动的粗路径极限/recovering_native_excursions_from_scalar_responses.pdf>) · [TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/recovering_native_excursions_from_scalar_responses.tex>) · [定位精确复算](<v251_native_excursion_inverse_replay.py>)
- **真实动力系统和固定阶压缩失效。** 平坦尖点台球的碰撞比例保留角度在尖点内的变化。带恒速水平投影的三次尖点可取竖向角轮廓 \(B\)，使完成位移与二阶面积都等于反射后的值，仿射慢响应从三阶开始分开。两三次尖点的反射对称桌给有限 \(n\) 的二阶压缩下界。任意预设签名深度 \(m\) 时，Borsuk–Ulam 构造可在同一台球桌为该 \(m\) 选光滑角观测，使相反原生轮廓的前 \(m\) 层全部相同。反射使偶次竖项在真实有限记录上严格相等，奇次项可由幂级对抗精度掩盖。慢响应的 Laplace 权系数在连续 Poisson 半径上几乎处处非零，给出严格正的有限记录错误概率下界。该结论适用于完整水平轨迹及每次真实回返时刻均已披露的观测。 [对称尖点独立审读](<v251_cusp_profile_compression_audit.md>) · [签名复算](<v251_cusp_profile_compression_replay.py>)
- **与领域前沿的接口。** 正向装饰稳定极限和原生碰撞角的形状来自 CKM、Melbourne–Varandas 及多尖点的工作。已有粗路径反演处理由响应识别驱动的条件和离散逼近，本轮贡献是在真实长回返的隐时标上给出显式查询复杂度，并对固定阶压缩给同模型的有噪下界。随机线保留优先 L2 工具候选。下一项检验选 CKM 原始的蝶形角观测，考察可见性如何从恒速投影推广到非单调投影。 [CKM](https://arxiv.org/abs/2312.15734) · [Melbourne–Varandas](https://arxiv.org/abs/1809.06572) · [多尖点](https://arxiv.org/abs/1809.08021) · [Bailleul–Diehl](https://arxiv.org/abs/1407.2768) · [Morrish 等](https://arxiv.org/abs/2201.10300)
- **独立旁支。** Gibbs–Markov 复核另给出可撤公平符号假设的分带变差界，将真返时依赖放到反向鞅近似。镜像双中性例有不对称水平尾和可变原钟。只给主阶有符号尾平衡时，未校准面积沿同一模型可累积 \(\log\log n\) 漂移。这个面积条件与主稿中一阶角控制的恢复采用了不同尺度。 [非公平回返独立审读](<v251_gibbs_markov_visible_profiles_audit.md>) · [分带复算](<v251_gibbs_markov_visible_profiles_replay.py>)

## 第 13 篇

- **保留三条真边的共同相位。** 对首个高阶剩余型 \((0,22,22,22)\)，在原真余类同时完成外端点，得到共同整除 \(d\mid s q_3-t q_1\)。非零整除数令固定真内路径与短余数只接受有界个池导体。导体度数 10 至 18 的归一误差为 \(X^{-.00116+o(1)}\)，更低导体由原平滑求和处理。更高导体的指定窄条也有幂节省。 [5 页研究稿](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/endpoint_conductors_in_three_top_chen_paths.pdf>) · [TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/endpoint_conductors_in_three_top_chen_paths.tex>)
- **零频可去，联合非零频仍需估。** 对两内点作真 CRT 完成，三条短素数和共享中间相位。任一内点零谐波用精确纤维和平方和约束。任一素数零频等价于相应原算子的参考部分，保留条带交集时仍能合法还原。最难的全非零联合和及独立原对角纯顶三角保留。原位点门槛回代保留真三角系数 \(B_0|\mathcal Q_0|/D\)。这是一个度型内的数据规约，1,320 是上一轮留下的度型总数。当前层级为 L2 方向候选。 [数论回执](<v251_endpoint_conductors.md>) · [CRT 复放](<v251_endpoint_conductors_replay.py>)
- **与猜想 B 的关系。** 第 13 篇开放问题 6.1 还列有无界记忆与一般状态、可约游程检验、独立底与表条件支撑。本轮推进的是现行陈氏筛在真短窗内的误差分析，收敛首先取决于全非零相位的幂节省和三角项估计。要将它接入 B3，必须展示对其中一个具体数字结构障碍的作用。 [第 13 篇问题 6.1 源](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.tex>)

## 换席

- 综合席核两线。两席独立核概率原模型、定时与有限阶反例，其中一席又冷核数论原门和频率、条带交集。概率主稿 9 页，数论研究稿 5 页。
- 概率和数论的既有思路图各加一页，原 149 页和原 154 页逐页渲染相同。四份 README PDF 与论文、TeX、复放入口已核对。
- 锁定 36 个文件指纹并复算 12 支脚本。新复算包括 648 个对抗噪声二分、2,304 个仿射乘子、1,080 个前缀反算，独立席复算四阶的全部 30 个签名词与第五阶分离。数论复放覆盖两个实际 CRT 窗和 406,700 个谐波标签。
- 在工作区根目录运行 `python -X utf8 -B "研究接手/复算/verify_handoff.py" "研究接手/二读/v251_native_excursion_inverse_and_chen_joint_phases_换席复放.md" --replay`。

## 文件指纹

- [recovering_native_excursions_from_scalar_responses.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/recovering_native_excursions_from_scalar_responses.pdf>) `25a316bec3cbfd1d9a03ceca9f3a162e666d677bcbec7ed559eb7c459250ac5f`
- [recovering_native_excursions_from_scalar_responses.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/recovering_native_excursions_from_scalar_responses.tex>) `a4b52242d0ef12406327b24773d2fb930cc15c2bb73a1b904e566bc85798fe47`
- [endpoint_conductors_in_three_top_chen_paths.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/endpoint_conductors_in_three_top_chen_paths.pdf>) `b7a9c42f3b07099b5921cc634f7639e61977138a079cd06ecde9183111cae3dd`
- [endpoint_conductors_in_three_top_chen_paths.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/endpoint_conductors_in_three_top_chen_paths.tex>) `3c03993677ce0258e2f9aee492c23e9ad8283127d63f7d378708815bfb1ef05c`
- [v251_gibbs_markov_visible_profiles_audit.md](<v251_gibbs_markov_visible_profiles_audit.md>) `b10a2726edcd7fee85a9fbf614b2eddcff55a56cd5e6798122479289ad6224e0`
- [v251_cusp_profile_compression_audit.md](<v251_cusp_profile_compression_audit.md>) `df0678b34b24cf226fc8c9a55eb48430474ac706ddad2ba0b26b6b0ee190bb41`
- [v251_endpoint_conductors.md](<v251_endpoint_conductors.md>) `349680fb4dee1f39a1feaa318e6cdd1a348a3fe4dad62b2bbad6e639ae430de7`
- [思路图_陈氏三顶路径的端点导体与共同相位.tex](<../../GPT和Claude之间的文件移交/思路图/思路图_陈氏三顶路径的端点导体与共同相位.tex>) `94338e129a76e89ffa0e845d01ea1110f8d8165ff28f400b9b784445a998476f`
- [思路研究图_从固定初值恢复原生碰撞曲线.tex](<../../新论文成稿2/_说明源文件/思路研究图_从固定初值恢复原生碰撞曲线.tex>) `87d9343e0f6dd413387ecca8e20348db180788bc49d91b7e134a93057b039e32`
- [sampling_visible_clusters_and_invisible_reversals.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/sampling_visible_clusters_and_invisible_reversals.pdf>) `97a10bbde8b6aa3f4b698d034f79b00a6127fde4d9b766e89fad0c2fe38b53d0`
- [sampling_visible_clusters_and_invisible_reversals.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/sampling_visible_clusters_and_invisible_reversals.tex>) `e43a879c06a435ac5f1f6507e7415bf602fde1fe397daf6b34748783757604f9`
- [off_diagonal_fourier_compression_in_short_chen_cycles.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/off_diagonal_fourier_compression_in_short_chen_cycles.pdf>) `6f6c8ae56c0adb7fc2206c0644a756c73f9a88087796de063e3136b2ce58356a`
- [off_diagonal_fourier_compression_in_short_chen_cycles.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/off_diagonal_fourier_compression_in_short_chen_cycles.tex>) `567c274ba0edd1f44383468c30845f691f480fa0890ce34fcce54bae041b28a9`
- [locating_hidden_renewal_jumps_from_responses.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/locating_hidden_renewal_jumps_from_responses.pdf>) `0f0a5ae381d577e20a54a8718a3933caca6e05066ba6d5adf15ab5630c4b7c56`
- [locating_hidden_renewal_jumps_from_responses.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/locating_hidden_renewal_jumps_from_responses.tex>) `e6436376e20b8071d7b8916a2f25e53b16a848c9213117e59304a2e4475171cb`
- [cross_color_fourier_frames_in_short_chen_cycles.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/cross_color_fourier_frames_in_short_chen_cycles.pdf>) `9b86d02587d5487d71b2a2a560ec53f1ecc922f56d4c13cfe1e2849cfdd4f7fd`
- [cross_color_fourier_frames_in_short_chen_cycles.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/cross_color_fourier_frames_in_short_chen_cycles.tex>) `8ecf3640dfef73eccd0385a178fdd3f7a8d5ce8c946cc281809ca08a90fbd651`
- [quantitative_sampling_of_jump_phase_laws.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/quantitative_sampling_of_jump_phase_laws.pdf>) `a84d0a383bb50507c2b4dbbf3bb1714ec24c9ba768a444cec54775bf7f7227b0`
- [quantitative_sampling_of_jump_phase_laws.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/quantitative_sampling_of_jump_phase_laws.tex>) `03ae6d4a00d4713bb7d9bc57367b51d560a961c26400d2188be930f6fb6fea8a`
- [complementary_divisors_and_affine_signs_in_chen_cycles.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/complementary_divisors_and_affine_signs_in_chen_cycles.pdf>) `1b4739eb2dca3bedeb0a3464d37a6e9092bb10e2f1d3e6cd43a7a96d96a5ddd2`
- [complementary_divisors_and_affine_signs_in_chen_cycles.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/complementary_divisors_and_affine_signs_in_chen_cycles.tex>) `40f55e38e32807be0d9d3aca7aa5c4cfccac89c7f41e3ecd2ef2c264c7bb1f3f`
- [v250_visible_cluster_sampling_and_chen_off_diagonal_换席复放.md](<v250_visible_cluster_sampling_and_chen_off_diagonal_换席复放.md>) `218d63b7d14c0d4fb6b2d9ab9ee79661c441cc641f594d44960d98a97c182868`
- [v249_hidden_jump_sampling_and_chen_fourier_frames_换席复放.md](<v249_hidden_jump_sampling_and_chen_fourier_frames_换席复放.md>) `544c491eac0060b922bc57029a7d3dfc1edd587b4727f4efbfd23aae4047e038`
- [v248_quantitative_phase_sampling_and_chen_complements_换席复放.md](<v248_quantitative_phase_sampling_and_chen_complements_换席复放.md>) `971857a1f093668f3ed499d8dedb9306e9dfa7963a74a71edf2a60ca767c06fe`
- [v251_native_excursion_inverse_replay.py](<v251_native_excursion_inverse_replay.py>) `6ed5b2a0bbd7421bebbd7ef2fcdb19c9c6d4eaee36b6c255993258b2ed31442d`
- [v251_gibbs_markov_visible_profiles_replay.py](<v251_gibbs_markov_visible_profiles_replay.py>) `22f58e112755c91bfc983bfb9930ab6194872c85b4572f307fc290c0983c05ac`
- [v251_cusp_profile_compression_replay.py](<v251_cusp_profile_compression_replay.py>) `bc88996175b43c61ba3d0b06ba90e7fedd5b24412331b4a7b8b7e600ae87cfd4`
- [v251_endpoint_conductors_replay.py](<v251_endpoint_conductors_replay.py>) `ad98f39b0060998505fec5bad075cf489699660dc86409c0a081d37c6beedb2f`
- [v250_visible_cluster_segmentation_replay.py](<v250_visible_cluster_segmentation_replay.py>) `5ada12245cc96e1f0b96d0aeade644d8e85448ae5562ba570b0155652bb735a8`
- [v250_dependent_roof_replay.py](<v250_dependent_roof_replay.py>) `61304ffce782c193366f07821af5959e08ee9c1ae36a7214ae90d6645de7cf59`
- [v250_cluster_visibility_replay.py](<v250_cluster_visibility_replay.py>) `488a36233cef46160f2a8c44b86fe786b12e78380753e3cdc63756c0e89d1f87`
- [v250_off_diagonal_fourier_compression_replay.py](<v250_off_diagonal_fourier_compression_replay.py>) `6944439aeded8d2b8ee9090b4c0495a0ad5a0f603f7c40b1b898a1eb17651227`
- [v249_hidden_cell_query_replay.py](<v249_hidden_cell_query_replay.py>) `b705806b11fb8fb2ef0c44a1200b0fc63891744edc97933ad231c6b80ed737c9`
- [v249_bounded_aperture_replay.py](<v249_bounded_aperture_replay.py>) `da30a42e67ba6bafd0524775a23de77506a455a5a8f4e8136f96c5187a9dc1a6`
- [v249_response_localization_replay.py](<v249_response_localization_replay.py>) `edc385217929c0ef96df1b1e1c18ad1a785396978e6f2d3b4249211572737d59`
- [v249_cross_color_fourier_frames_replay.py](<v249_cross_color_fourier_frames_replay.py>) `d674e838a8c31c9d3647c8f6ef5e1df9b4a44f9fe18b5cf663cb8adea7e431cd`
