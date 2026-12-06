# 相位反演定量界与陈氏真高阶扇区

2026-12-06 GMT。概率线从全相位可辨识转到样本量和误差的定量关系。数论线用原短素数、窗和符号完成两个高阶度型族的主量。

## 随机分析

- **压缩探针与高矩估计。** 已知高斯型括号，幅值 \(|h|,|c|\) 在固定非零紧区。从 \(j=m,\ldots,3m\) 的压缩右尾网格读取高阶矩，额外 \(4m\) 校准水平幅。间距 \(D\sqrt{\log m/m}\) 使样点平方和高阶多项式系数都处在 \(m\log m\) 尺度。Jackson 多项式与截断负二项式解除相位测度的权。用 \(2m+2\) 个探针，在确定误差 \(\exp(-C m\log m)\) 下得到 \(O(m^{-1})\) 的 \(W_1\) 上界。待估公共位移和真实左流小畸变进入归一后的核估计。[7 页证明](<../../新论文成稿2/弱依赖驱动的粗路径极限/quantitative_sampling_of_jump_phase_laws.pdf>) · [TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/quantitative_sampling_of_jump_phase_laws.tex>) · [矩和指数复算](<v248_compressed_moment_sampling_replay.py>)
- **探针和噪声下界。** \(M+2\) 个均匀支撑点的反极相位构造给同一组 \(M\) 个精确端点及 \(W_1\ge1/(M+1)\)，真实物理胞在固定时长也有该下界。对压缩设计使用的整个远尾区域，交错二项式相位给同阶分离且响应差至多 \(\exp(-c m\log m)\)。若探针范围固定，解析带上的 Chebyshev 余项给对抗读数误差 \(\epsilon\) 下 \(\Omega(1/\log(1/\epsilon))\) 的下界。两种噪声结论各有自己的探针范围。[探针下界的独立复核](<v248_phase_sampling_lower_audit.md>)
- **实际物理终端采样。** 作用在真实二维提升上，恢复有限胞的真实相位分布 \(\mu_R\)。公共 Young 左流对所有远初值在每一时刻只给一个共同平移和高斯小误差。幂次绕行使原记录到中心提升误差为幂级，探针初值一次选定。已分辨长胞的两领区在 \(H,C\) 两坐标上恒定，可在原始响应上读取。幂级测量误差下 \(O(\log n/\log\log n)\) 个探针给 \(O_{\mathbb P}(\log\log n/\log n)\) 的实际相位误差。零水平或零面积的相位退化仍由原模型描述。[真记录提升与远流二读](<v248_far_probe_transport_audit.md>)
- **相对前沿。** 矩到 Wasserstein 误差的多项式估计及超光滑反卷积有经典先例。这里重新推导的是实际非线性流的高矩预算、未知平移、已分辨胞的有限时长率及同一观测实验的探针下界。作为已通过两独立席的结构与定量结果，维持优先 L2 工具候选。 [Han–Jiao–Weissman](https://proceedings.mlr.press/v75/han18b.html) · [Wu–Yang](https://arxiv.org/abs/1807.07237) · [Dedecker–Michel](https://arxiv.org/abs/1302.6103)

## 第 13 篇

- **真实 PSD/Schatten 扇区。** 四色分割逐项保留真实互素模数。指定度的真物理核在每个模类上为正，Loewner 上界接到大筛的非零频范数。低度谱余项中心化后，在 \(\alpha\) 两端的三低一高节省分别为 \(0.004798425\) 和 \(0.002498020\)。两低两高限制高次数和至多 27，相邻的两高用不同颜色真模乘积泊松，最小节省 \(0.002855\)。从全迹剔除重复位置、重复素数与原薄窗。总度至少 32 的 54,001 个真实度型有带符号主项和统一误差 \(O(\Lambda_0^4X^{-.0024+o(1)})\)。其中四低 4,705，恰三低 46,560，两低 2,736。合并低度后背景系数为 \(-59035331639246524676736\)。[6 页证明](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/complementary_divisors_and_affine_signs_in_chen_cycles.pdf>) · [TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/complementary_divisors_and_affine_signs_in_chen_cycles.tex>) · [数论复核与精确枚举](<v248_complementary_divisors_and_affine_signs.md>) · [加法大筛](https://www.cambridge.org/core/journals/mathematika/article/abs/large-sieve/2B0269C6D6662EED351C6C06AA8D62ED)
- **真端点余商。** 真相邻短素数的差控制两个目标互补商的奇 gcd。共享一边的两端通过 \(q/m\) 给下一短商的实际同余周期，纯顶时保留整个周期。由此删掉绝对可付的长 gcd 区。有限真物理例给同一首路径下不同仿射选择的正负峰，说明可见首路径不足以判定符号。其量词是有限整数构造。第 13 篇的剩余高阶真关联及纯顶三角仍待估计，维持 L2 方向候选。

## 换席

- 随机与数论思路图分别增加第 147、152 页，历史页渲染逐页相同。README、TeX/PDF 与正式版第 13 篇入口已核。
- 36 个文件的指纹锁定并回放 12 支脚本。四个新复算覆盖压缩矩预算、相位的精确信息下界、原提升和真正的 Chen 高阶扇区。
- 从工作区根目录执行 `python -X utf8 -B "研究接手/复算/verify_handoff.py" "研究接手/二读/v248_quantitative_phase_sampling_and_chen_complements_换席复放.md" --replay`。

## 文件指纹

- [quantitative_sampling_of_jump_phase_laws.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/quantitative_sampling_of_jump_phase_laws.pdf>) `a84d0a383bb50507c2b4dbbf3bb1714ec24c9ba768a444cec54775bf7f7227b0`
- [quantitative_sampling_of_jump_phase_laws.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/quantitative_sampling_of_jump_phase_laws.tex>) `03ae6d4a00d4713bb7d9bc57367b51d560a961c26400d2188be930f6fb6fea8a`
- [complementary_divisors_and_affine_signs_in_chen_cycles.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/complementary_divisors_and_affine_signs_in_chen_cycles.pdf>) `1b4739eb2dca3bedeb0a3464d37a6e9092bb10e2f1d3e6cd43a7a96d96a5ddd2`
- [complementary_divisors_and_affine_signs_in_chen_cycles.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/complementary_divisors_and_affine_signs_in_chen_cycles.tex>) `40f55e38e32807be0d9d3aca7aa5c4cfccac89c7f41e3ecd2ef2c264c7bb1f3f`
- [v248_phase_sampling_lower_audit.md](<v248_phase_sampling_lower_audit.md>) `922f618853a9d1d7dc4dcff3905dc52e03162aa9fb191b9e2cb643674c12e576`
- [v248_far_probe_transport_audit.md](<v248_far_probe_transport_audit.md>) `a8e551a10c6ca2e7eae292c584e0d4c53849abe6dfc027ba6f9e438f2d54e889`
- [v248_complementary_divisors_and_affine_signs.md](<v248_complementary_divisors_and_affine_signs.md>) `841967b6d1c5c62f52503caa4cc7ad68ac4a68d213d1fa7e01943ed9ce40d759`
- [思路图_真陈氏高阶扇区的带符号主项.tex](<../../GPT和Claude之间的文件移交/思路图/思路图_真陈氏高阶扇区的带符号主项.tex>) `8c906425c1d4ec8fe0cc71d13e2020e6270244dcee9f766f21d3f8f357b1ee16`
- [思路研究图_跳相位律的定量采样.tex](<../../新论文成稿2/_说明源文件/思路研究图_跳相位律的定量采样.tex>) `719ff7e6330ed26e0506155b3f24688c3b0c9e959451f8e99673ee88dfb6b0ed`
- [recovering_phase_laws_of_coupled_jumps.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/recovering_phase_laws_of_coupled_jumps.pdf>) `cb14be8f1db7bef4a8a3020bd6c22917068d7432c9f567da9c6dccb23e9cbf10`
- [recovering_phase_laws_of_coupled_jumps.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/recovering_phase_laws_of_coupled_jumps.tex>) `541c5393be70939efd6c21061b54397fa8b4a3dce8da7acf444146a8d452b4cd`
- [clean_affine_packets_in_full_chen_cycles.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/clean_affine_packets_in_full_chen_cycles.pdf>) `4de8b6f332cba44896265a8c637a548efc8c9ed17616c6a5e8000307d5cd4e06`
- [clean_affine_packets_in_full_chen_cycles.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/clean_affine_packets_in_full_chen_cycles.tex>) `d1782baa5c168fa364f2d3af14995084510ce5fb97da249be0ad3e76b0036fdb`
- [observability_of_coupled_renewal_jumps.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/observability_of_coupled_renewal_jumps.pdf>) `26d9662f1de04cb097d0d0a929c5fef46c045f10c27e6fcb3d4c308e6f1fc30f`
- [observability_of_coupled_renewal_jumps.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/observability_of_coupled_renewal_jumps.tex>) `de9b3e4f562f7bd795dc6693551e54344fe25cfa1314077cecb0d4581ad401ab`
- [rare_target_shapes_in_full_chen_cycles.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/rare_target_shapes_in_full_chen_cycles.pdf>) `189c9552397d6def13e66d7d9b71b0d6001874c1d7bf334906c971fe9a3c00cb`
- [rare_target_shapes_in_full_chen_cycles.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/rare_target_shapes_in_full_chen_cycles.tex>) `d0fe13ce6ffd5ea2013ea1b996d1e38cec546f5c6c60156d323dcbd01010bfa1`
- [observability_of_renewal_rough_dynamics.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/observability_of_renewal_rough_dynamics.pdf>) `e7adc0847bf711a6fdc78cb6bf73294a664a3350180c0f5e31ecdba06277eea5`
- [observability_of_renewal_rough_dynamics.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/observability_of_renewal_rough_dynamics.tex>) `b480e4adbcef3b87e12594de6bb2246139ea9e691fb83fe856036a3ff0c5ff34`
- [centered_row_contractions_in_full_chen_cycles.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/centered_row_contractions_in_full_chen_cycles.pdf>) `210db7bb36c550ef528f2d01f8869db1e795cefa64a45d42ba2ddbdf99d6ab50`
- [centered_row_contractions_in_full_chen_cycles.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/centered_row_contractions_in_full_chen_cycles.tex>) `2bbc679d8e5eb996bf1b09346771929423d073e7211ea93f1ed3e77c9346acea`
- [v247_phase_laws_and_clean_chen_packets_换席复放.md](<v247_phase_laws_and_clean_chen_packets_换席复放.md>) `ab8f9dd8f790ff020ce41a2ff248347b605a3437918674d3b1fc3afd189b19a5`
- [v246_coupled_renewal_jumps_and_chen_signed_correlation_换席复放.md](<v246_coupled_renewal_jumps_and_chen_signed_correlation_换席复放.md>) `c56b7592ff1cbab5e6731d4b9640779a9fcc7525e7a9367ba8633b6b89bbf098`
- [v245_renewal_observability_and_chen_contractions_换席复放.md](<v245_renewal_observability_and_chen_contractions_换席复放.md>) `5aea5c9659217e02df4b853d4b503e2818388b2c9e807a088d6a9759f45e3cc2`
- [v248_compressed_moment_sampling_replay.py](<v248_compressed_moment_sampling_replay.py>) `95d5c0d76e1f6fed2bbecba7af6fffbf1f4b56ce9c9a72bc458ced15ee2b117b`
- [v248_phase_sampling_lower_replay.py](<v248_phase_sampling_lower_replay.py>) `635508a6e7dcf2cb09dd8836259c8102d8e1b53cef8a59a41d7bc2e6de5e056d`
- [v248_far_probe_transport_replay.py](<v248_far_probe_transport_replay.py>) `8826f24505e301e7bef9cfa78d9d55ed2c6a1c9552e39bd6e2a222c67a8b0f62`
- [v248_complementary_divisors_and_affine_signs_replay.py](<v248_complementary_divisors_and_affine_signs_replay.py>) `1322101ec1beb43af0730cdf4f169b9759e46faf93f9cbe37e5230c239312138`
- [v247_phase_law_packet_replay.py](<v247_phase_law_packet_replay.py>) `77841334e9c38a30db38e5e1859d1306e01d2acf0de144fc6fbafa4f4183945f`
- [v247_analytic_incidence_replay.py](<v247_analytic_incidence_replay.py>) `74888f0182bad6e6d098726006e71cf7fc93cbd34f7cc3d1f5e79269ff0ce03f`
- [v247_transfer_witness_replay.py](<v247_transfer_witness_replay.py>) `f7afdeadecbc830aa7fd905e1c04c81eda8f7ea3360254f1d2e1846fe62bf0e7`
- [v247_clean_affine_packets_replay.py](<v247_clean_affine_packets_replay.py>) `bd2cb5e85368ddd7c08234e25929af5749d8b0f5ea0b6fbc2460783107dfe8fd`
- [v246_common_cell_lift_replay.py](<v246_common_cell_lift_replay.py>) `50ce392fcdf6280f9e627c60e4b8bc89a33a77ea523af189f611716e4060c660`
- [v246_mixed_jump_posterior_replay.py](<v246_mixed_jump_posterior_replay.py>) `82e60b73d6b9dd6a13c5b03a9402a318384b260de947e966c407061b32498b27`
- [v246_mixed_jump_sampling_replay.py](<v246_mixed_jump_sampling_replay.py>) `0863fab40004a8787d38bf70548415a77a6ff7e379273f94a9c56c39d83aab52`
- [v246_rare_target_shapes_replay.py](<v246_rare_target_shapes_replay.py>) `1bdb780750be3d849f1b94f861a243e188f34509e364cc66b4c957b0a928a90a`
