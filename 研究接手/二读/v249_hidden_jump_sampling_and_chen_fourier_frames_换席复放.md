# 自定位相位采样与陈氏跨色框架

2026-12-06 GMT。概率线去掉真相位反演所需的预给胞边界。第 13 篇以跨色 Fourier 框架分离真高阶四开的绝大部分度型。

## 随机分析

- **仅凭标量响应定位。** 可用对数精度 \(T\to\infty,\ T\le\log n\) 下，一条远端响应给出真实水平路径的精确近似。粗时间网可同时排除一格内两个大胞和网点落在大胞内部的事件。每个入选时间区间用符号归一和固定中间水平二分。胞内过冲、停顿与对抗噪声不破坏外侧符号不变量。细半径 cutoff 把提前、延后的两侧读数误差控制到 \(e^{-cT}\)，恢复原真 \(\mu_R\)。使用按时刻回读的指定观测模型，概率预算 \(O_{\mathbb P}(T)\) 给共同的 \(e^{-\omega T}\) 定位尺度。按次序分配几何预算给硬 \(O(T)\) 查询上限和 \(O_{\mathbb P}(\log T/T)\) 实相位误差。[8 页证明](<../../新论文成稿2/弱依赖驱动的粗路径极限/locating_hidden_renewal_jumps_from_responses.pdf>) · [TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/locating_hidden_renewal_jumps_from_responses.tex>) · [两层定位独立审读](<v249_response_localization_audit.md>)
- **真实时长与信息界。** 幂绕行和幂精度下，用一条近端与原远端探针的差提取面积进度。纠正两符号后，进度与核心里 \(\alpha+\beta\) 的匀速钟一致到可控误差。两个小阈值找回核心两端，反推原胞时长与半径，真实两端误差 \(O_{\mathbb P}(n^{1/\gamma-1-\delta})\)，保留固定半径带的标签。该推出使用 \(O_{\mathbb P}(\log n)\) 查询。对单胞平移实验，用二元加单点的决策树得到 \(\Omega(T)\) 时间查询下界。证明区分了平移实验与原随机记录。[两阈值、宽内部和截窗精确复算](<v249_hidden_cell_query_replay.py>)
- **真正全有界方案。** Gaussian 端点在平移直角域内有一致全纯界。平方映射下的谐测度损耗是 \(1/x^2\)。配对预态允许未知的一致双 Lipschitz 传输，实轴插值和右端矩逆给 \(O(\log N/\sqrt N)\) 上界。粗扫也可用有界初值组成的响应组，按可见幅度排名。目标长胞排名紧，不在目标幅值窗的真候选由紧集上的正残差拒绝。对整个记录给硬 \(O(T)\) 查询和 \(O_{\mathbb P}(\log T/\sqrt T)\) 相位误差。初值全部取在任意固定正长度区间。[有界窗口与终态范围二读](<v249_bounded_aperture_audit.md>)
- **相对前沿。** 高阶变差跳跃检验把跳的存在变为统计量，固定条带上的解析传播有指数损耗。本轮结果给出真实未分辨胞的定位和同轨相位误差界，并从模型自身的右角域得到有界初值版本。当前为优先 L2 工具候选。 [Aït-Sahalia–Jacod](https://doi.org/10.1214/07-AOS568) · [Trefethen](https://doi.org/10.1007/s10543-020-00802-7)

## 第 13 篇

- **跨色 Fourier 框架。** 四色精确保留所有互素真模组合。不同色分母总度至多 31 时由原平滑窗近正交。更大分母由大筛壳的算子范数控制。一个真 \(q\) 行对异色短分母的作用在物理余类长度 \(U/q\) 上直接 Poisson 消去，中心投影的两个压缩项因而可同时控制。原真对角在行估计时保留，之后再恢复原位置、重复素数和薄带门槛。公式统一误差 \(O(\Lambda_0^4X^{-.00783+o(1)})\)。[5 页证明](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/cross_color_fourier_frames_in_short_chen_cycles.pdf>) · [TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/cross_color_fourier_frames_in_short_chen_cycles.tex>) · [数论回执与真余类复算](<v249_cross_color_fourier_frames.md>) · [加法大筛](https://www.cambridge.org/core/journals/mathematika/article/abs/large-sieve/2B0269C6D6662EED351C6C06AA8D62ED)
- **高阶计数及物理方差。** 229,461 个高总度度型中，216,568 个给纯标量主项，1,256 个还含相邻满度的同一个物理顶层方差。精确有符号枚举把标量背景系数合成 \(111283002210364418448\)，方差乘子的组合系数为 \(124055969184\)。方差回扩中色间模数碰撞按共同素标记给 \(O(\Lambda_0^4/P)\)；此处有原短素数同标对和同色重复的分别复核。未覆盖的 11,637 个度型、真实方差上界和纯顶三角仍待估计。第 13 篇维持 L2 方向候选。

## 换席

- 147 页随机和 152 页数论的既有思路图各加一页。原页逐页渲染相同。四套 README PDF 编译并核对论文、源文件和正式第 13 篇入口。
- 锁定 36 个文件指纹并复算 12 支离线脚本。新脚本覆盖两尺度与非单调二分、真时钟阈值、区间右角域、确定预算、真 Fourier 周期和高阶计数。
- 从工作区根目录执行 `python -X utf8 -B "研究接手/复算/verify_handoff.py" "研究接手/二读/v249_hidden_jump_sampling_and_chen_fourier_frames_换席复放.md" --replay`。

## 文件指纹

- [locating_hidden_renewal_jumps_from_responses.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/locating_hidden_renewal_jumps_from_responses.pdf>) `0f0a5ae381d577e20a54a8718a3933caca6e05066ba6d5adf15ab5630c4b7c56`
- [locating_hidden_renewal_jumps_from_responses.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/locating_hidden_renewal_jumps_from_responses.tex>) `e6436376e20b8071d7b8916a2f25e53b16a848c9213117e59304a2e4475171cb`
- [cross_color_fourier_frames_in_short_chen_cycles.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/cross_color_fourier_frames_in_short_chen_cycles.pdf>) `9b86d02587d5487d71b2a2a560ec53f1ecc922f56d4c13cfe1e2849cfdd4f7fd`
- [cross_color_fourier_frames_in_short_chen_cycles.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/cross_color_fourier_frames_in_short_chen_cycles.tex>) `8ecf3640dfef73eccd0385a178fdd3f7a8d5ce8c946cc281809ca08a90fbd651`
- [v249_bounded_aperture_audit.md](<v249_bounded_aperture_audit.md>) `be4cb12990397e94491783e0204280acb0f6c2e95549359b996f5048d1bf010c`
- [v249_response_localization_audit.md](<v249_response_localization_audit.md>) `39aa6974a4b067ee9abddcc0193c14dafb6cb345c20ebdd763d26fa2d970aadb`
- [v249_cross_color_fourier_frames.md](<v249_cross_color_fourier_frames.md>) `d74305b7b89d2d03745996032532889beedc314f85d50633d55e7975dba57ca7`
- [思路图_真陈氏四开中的跨色Fourier框架.tex](<../../GPT和Claude之间的文件移交/思路图/思路图_真陈氏四开中的跨色Fourier框架.tex>) `9e2cef4ce95a1fdd9784145afe32cfd82b2965cfddce191febf6e2e04c7063d0`
- [思路研究图_仅凭响应定位续生胞.tex](<../../新论文成稿2/_说明源文件/思路研究图_仅凭响应定位续生胞.tex>) `d592f42fd63760d8922c60b525e61fdc2e08b21fea698e57d44983a4e0ea1085`
- [quantitative_sampling_of_jump_phase_laws.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/quantitative_sampling_of_jump_phase_laws.pdf>) `a84d0a383bb50507c2b4dbbf3bb1714ec24c9ba768a444cec54775bf7f7227b0`
- [quantitative_sampling_of_jump_phase_laws.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/quantitative_sampling_of_jump_phase_laws.tex>) `03ae6d4a00d4713bb7d9bc57367b51d560a961c26400d2188be930f6fb6fea8a`
- [complementary_divisors_and_affine_signs_in_chen_cycles.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/complementary_divisors_and_affine_signs_in_chen_cycles.pdf>) `1b4739eb2dca3bedeb0a3464d37a6e9092bb10e2f1d3e6cd43a7a96d96a5ddd2`
- [complementary_divisors_and_affine_signs_in_chen_cycles.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/complementary_divisors_and_affine_signs_in_chen_cycles.tex>) `40f55e38e32807be0d9d3aca7aa5c4cfccac89c7f41e3ecd2ef2c264c7bb1f3f`
- [recovering_phase_laws_of_coupled_jumps.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/recovering_phase_laws_of_coupled_jumps.pdf>) `cb14be8f1db7bef4a8a3020bd6c22917068d7432c9f567da9c6dccb23e9cbf10`
- [recovering_phase_laws_of_coupled_jumps.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/recovering_phase_laws_of_coupled_jumps.tex>) `541c5393be70939efd6c21061b54397fa8b4a3dce8da7acf444146a8d452b4cd`
- [clean_affine_packets_in_full_chen_cycles.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/clean_affine_packets_in_full_chen_cycles.pdf>) `4de8b6f332cba44896265a8c637a548efc8c9ed17616c6a5e8000307d5cd4e06`
- [clean_affine_packets_in_full_chen_cycles.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/clean_affine_packets_in_full_chen_cycles.tex>) `d1782baa5c168fa364f2d3af14995084510ce5fb97da249be0ad3e76b0036fdb`
- [observability_of_coupled_renewal_jumps.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/observability_of_coupled_renewal_jumps.pdf>) `26d9662f1de04cb097d0d0a929c5fef46c045f10c27e6fcb3d4c308e6f1fc30f`
- [observability_of_coupled_renewal_jumps.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/observability_of_coupled_renewal_jumps.tex>) `de9b3e4f562f7bd795dc6693551e54344fe25cfa1314077cecb0d4581ad401ab`
- [rare_target_shapes_in_full_chen_cycles.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/rare_target_shapes_in_full_chen_cycles.pdf>) `189c9552397d6def13e66d7d9b71b0d6001874c1d7bf334906c971fe9a3c00cb`
- [rare_target_shapes_in_full_chen_cycles.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/rare_target_shapes_in_full_chen_cycles.tex>) `d0fe13ce6ffd5ea2013ea1b996d1e38cec546f5c6c60156d323dcbd01010bfa1`
- [v248_quantitative_phase_sampling_and_chen_complements_换席复放.md](<v248_quantitative_phase_sampling_and_chen_complements_换席复放.md>) `971857a1f093668f3ed499d8dedb9306e9dfa7963a74a71edf2a60ca767c06fe`
- [v247_phase_laws_and_clean_chen_packets_换席复放.md](<v247_phase_laws_and_clean_chen_packets_换席复放.md>) `ab8f9dd8f790ff020ce41a2ff248347b605a3437918674d3b1fc3afd189b19a5`
- [v246_coupled_renewal_jumps_and_chen_signed_correlation_换席复放.md](<v246_coupled_renewal_jumps_and_chen_signed_correlation_换席复放.md>) `c56b7592ff1cbab5e6731d4b9640779a9fcc7525e7a9367ba8633b6b89bbf098`
- [v249_hidden_cell_query_replay.py](<v249_hidden_cell_query_replay.py>) `b705806b11fb8fb2ef0c44a1200b0fc63891744edc97933ad231c6b80ed737c9`
- [v249_bounded_aperture_replay.py](<v249_bounded_aperture_replay.py>) `da30a42e67ba6bafd0524775a23de77506a455a5a8f4e8136f96c5187a9dc1a6`
- [v249_response_localization_replay.py](<v249_response_localization_replay.py>) `edc385217929c0ef96df1b1e1c18ad1a785396978e6f2d3b4249211572737d59`
- [v249_cross_color_fourier_frames_replay.py](<v249_cross_color_fourier_frames_replay.py>) `d674e838a8c31c9d3647c8f6ef5e1df9b4a44f9fe18b5cf663cb8adea7e431cd`
- [v248_compressed_moment_sampling_replay.py](<v248_compressed_moment_sampling_replay.py>) `95d5c0d76e1f6fed2bbecba7af6fffbf1f4b56ce9c9a72bc458ced15ee2b117b`
- [v248_phase_sampling_lower_replay.py](<v248_phase_sampling_lower_replay.py>) `635508a6e7dcf2cb09dd8836259c8102d8e1b53cef8a59a41d7bc2e6de5e056d`
- [v248_far_probe_transport_replay.py](<v248_far_probe_transport_replay.py>) `8826f24505e301e7bef9cfa78d9d55ed2c6a1c9552e39bd6e2a222c67a8b0f62`
- [v248_complementary_divisors_and_affine_signs_replay.py](<v248_complementary_divisors_and_affine_signs_replay.py>) `1322101ec1beb43af0730cdf4f169b9759e46faf93f9cbe37e5230c239312138`
- [v247_phase_law_packet_replay.py](<v247_phase_law_packet_replay.py>) `77841334e9c38a30db38e5e1859d1306e01d2acf0de144fc6fbafa4f4183945f`
- [v247_analytic_incidence_replay.py](<v247_analytic_incidence_replay.py>) `74888f0182bad6e6d098726006e71cf7fc93cbd34f7cc3d1f5e79269ff0ce03f`
- [v247_transfer_witness_replay.py](<v247_transfer_witness_replay.py>) `f7afdeadecbc830aa7fd905e1c04c81eda8f7ea3360254f1d2e1846fe62bf0e7`
- [v247_clean_affine_packets_replay.py](<v247_clean_affine_packets_replay.py>) `bd2cb5e85368ddd7c08234e25929af5749d8b0f5ea0b6fbc2460783107dfe8fd`
