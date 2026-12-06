# 重叠相位律与陈氏双 CRT 归约

2026-12-06 GMT。本轮在一类真正重叠的共同胞上检验可观测性，并把第 13 篇的真高命中四开降到两个单候选同余式。

## 随机分析

- **全相位识别。** 相位律为 \(\mu=\alpha_*d\beta\)，可含原子、绝对连续或奇异部分。对 Gaussian 型括号，从端点函数在一段初值区间的取值识别 \(h,c,\mu\)。主要证明用远尾的线性项提取带正权的 Laplace 矩，超指数小的差推出 Cauchy 变换整延拓。已核 \(h<0\)、端点原子以及快于高斯项的解析余尾。幂尾变体由阶数界 \(k<\rho+1\) 取前 \(k\) 个相位矩，固定原子数时可用 Vandermonde 恢复。[8 页证明](<../../新论文成稿2/弱依赖驱动的粗路径极限/recovering_phase_laws_of_coupled_jumps.pdf>) · [TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/recovering_phase_laws_of_coupled_jumps.tex>) · [尾部与物理二读](<v247_transfer_witness_audit.md>)
- **同一真实记录。** 角时钟圆脉冲给出原平面提升和任意相位图，保留有限胞标签 \(\mu_R=\alpha_*d\beta_R\)，全分布函数误差 \(O(\log^{-2}(e+R))\)。重叠混合面积由 \(\sum_j\|W_j\|_\infty |h_j|\) 的尾预算控制。两驱动各自的 \(M_1\)、标记测度和有限响应读数联合收敛。对固定生成模型，任意发散总预算和任意渐消有界误差均可同轨恢复，用 Borel 逆和有限坐标的边界零概率逼近。此结论给出一致性。[实际脉冲及矩复算](<v247_phase_law_packet_replay.py>)
- **固定探针与连续后验。** 固定真参数的 \(d+1\) 个泛型读数归属 Sontag 的静态分离。这里对整条驱动条件化，利用共同左流将这一剖面输运到全部实际跳，允许奇异真标记律。若角幅独立于相位且联合有密度，留出临近时刻的少量可变 Poisson 跳，经平移函数线性独立取满秩列，再用补偿子覆盖实际跳。三参数重叠族从任意四个相异固定初值恢复。另一固定形状先验在任何固定有限探针加整条位移路径时仍留下终端面积的条件密度。下界中两角幅独立且有正密度，并按半径与原子数选择一个跳。量词是极限端点路径。[解析截面独立复核](<v247_analytic_incidence_audit.md>) · [Sontag 的固定参考参数](https://sontaglab.org/FTPDIR/ident-experiments.pdf#page=29)
- **先例边界。** 装饰极限解决如何保存跳内游程并进行正向收敛。Bailleul–Diehl 的局部秩、Morrish 等人的兼容控制和 Lyons–Xu 的签名逆都给出相邻的观测问题。本轮可检验的新结论是从一个标量非线性端点流识别完整相位测度，并以同一物理模型给出固定有限探针下界与带噪同轨恢复。二读还给出非交换但丢失相位律的解析场，作为继续扩张场类的检验。当前优先 L2 工具候选。 [装饰极限](https://doi.org/10.1214/24-EJP1231) · [局部秩反演](https://doi.org/10.1137/140995982) · [单轨粗控制反演](https://doi.org/10.1137/25M177148X) · [签名反演](https://arxiv.org/abs/1406.7833)

## 第 13 篇

- **两个单候选同余式。** 保留短素数、四个真实短商、原权窗及原物理门槛。最小指定素因子度至多 12 时，删去模素与短商碰撞、以及本原高度 \(\le P^7\) 的纤维。更高最小度时，删去拥有过多斜率公因子的模数对。原平移的周期至少为 \(P^{32}\)，仿射参数的周期在两个分支分别至少为 \(P^{16},P^{25}\)，都超过对应真实区间。固定这些数据，两套 CRT 分别给出至多一个候选，在其上测试真实权窗与支持。源内 \(\mathcal H\) 绝对删项界为 \(O(\Lambda_0^4X^{-.01898+o(1)})\)。[5 页证明](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/clean_affine_packets_in_full_chen_cycles.pdf>) · [TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/clean_affine_packets_in_full_chen_cycles.tex>) · [真素数与碰撞核对](<v247_clean_affine_packets.md>)
- **三角和符号。** 纯顶三角删除模素碰撞及太短的短商，三条短商去总 gcd 后两两互素。低度负背景从真平移直接回接，恢复整式误差 \(O(\Lambda_0^4X^{-.00783+o(1)})\)。在实权核心内，至少 60 命中的唯一主峰按真实命中奇偶决定符号。复算覆盖同形的 88、87 两种有限真峰。跨不同短素数、除数和短商的联合带符号估计仍是原关口。与分离系数的 Kloosterman 分数估计相比，真权中的两套支持仍通过短素数耦合。第 13 篇维持 L2 方向候选。 [Bettin–Chandee](https://arxiv.org/abs/1502.00769) · [Pascadi](https://arxiv.org/abs/2611.34917) · [Wright](https://arxiv.org/abs/2604.25177)

## 换席

- 随机与数论思路图分别新增第 146、151 页，全部历史页逐页渲染比对。两套 README 已核源码、PDF 和原有正式文稿入口。
- 本轮锁定 36 个文件指纹。12 支回放中有四支新文件，覆盖相位矩、圆脉冲、解析截面、Gaussian 秩和真 Chen 双 CRT。核对公式、范围与结论以独立回执和论文为据。
- 从工作区根目录执行 `python -X utf8 -B "研究接手/复算/verify_handoff.py" "研究接手/二读/v247_phase_laws_and_clean_chen_packets_换席复放.md" --replay`。

## 文件指纹

- [recovering_phase_laws_of_coupled_jumps.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/recovering_phase_laws_of_coupled_jumps.pdf>) `cb14be8f1db7bef4a8a3020bd6c22917068d7432c9f567da9c6dccb23e9cbf10`
- [recovering_phase_laws_of_coupled_jumps.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/recovering_phase_laws_of_coupled_jumps.tex>) `541c5393be70939efd6c21061b54397fa8b4a3dce8da7acf444146a8d452b4cd`
- [clean_affine_packets_in_full_chen_cycles.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/clean_affine_packets_in_full_chen_cycles.pdf>) `4de8b6f332cba44896265a8c637a548efc8c9ed17616c6a5e8000307d5cd4e06`
- [clean_affine_packets_in_full_chen_cycles.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/clean_affine_packets_in_full_chen_cycles.tex>) `d1782baa5c168fa364f2d3af14995084510ce5fb97da249be0ad3e76b0036fdb`
- [v247_analytic_incidence_audit.md](<v247_analytic_incidence_audit.md>) `8e207751e1e290d53640f8a113395c17af068a2e78105d2ccad1c99098307018`
- [v247_transfer_witness_audit.md](<v247_transfer_witness_audit.md>) `babf494e308a3f6c04e4d346dbaddb5ec78a25d654317d0e3a6f859cf6f0d3c1`
- [v247_clean_affine_packets.md](<v247_clean_affine_packets.md>) `43aa3d76365650e2302442f5ae8ab1bccb4bd1acffa81a45e6fd32522f508e8c`
- [思路图_真陈氏高命中的双CRT归约.tex](<../../GPT和Claude之间的文件移交/思路图/思路图_真陈氏高命中的双CRT归约.tex>) `695dcf59cfa9348039edb6fe370c5d5f22937831a55ad177d8f61b770efe3e0e`
- [思路研究图_重叠跳的相位律恢复.tex](<../../新论文成稿2/_说明源文件/思路研究图_重叠跳的相位律恢复.tex>) `9359461fe44527a8569cbf5127108530cdae965ef0e152139c0c1497123f7fa9`
- [observability_of_coupled_renewal_jumps.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/observability_of_coupled_renewal_jumps.pdf>) `26d9662f1de04cb097d0d0a929c5fef46c045f10c27e6fcb3d4c308e6f1fc30f`
- [observability_of_coupled_renewal_jumps.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/observability_of_coupled_renewal_jumps.tex>) `de9b3e4f562f7bd795dc6693551e54344fe25cfa1314077cecb0d4581ad401ab`
- [rare_target_shapes_in_full_chen_cycles.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/rare_target_shapes_in_full_chen_cycles.pdf>) `189c9552397d6def13e66d7d9b71b0d6001874c1d7bf334906c971fe9a3c00cb`
- [rare_target_shapes_in_full_chen_cycles.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/rare_target_shapes_in_full_chen_cycles.tex>) `d0fe13ce6ffd5ea2013ea1b996d1e38cec546f5c6c60156d323dcbd01010bfa1`
- [observability_of_renewal_rough_dynamics.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/observability_of_renewal_rough_dynamics.tex>) `b480e4adbcef3b87e12594de6bb2246139ea9e691fb83fe856036a3ff0c5ff34`
- [observability_of_renewal_rough_dynamics.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/observability_of_renewal_rough_dynamics.pdf>) `e7adc0847bf711a6fdc78cb6bf73294a664a3350180c0f5e31ecdba06277eea5`
- [centered_row_contractions_in_full_chen_cycles.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/centered_row_contractions_in_full_chen_cycles.tex>) `2bbc679d8e5eb996bf1b09346771929423d073e7211ea93f1ed3e77c9346acea`
- [centered_row_contractions_in_full_chen_cycles.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/centered_row_contractions_in_full_chen_cycles.pdf>) `210db7bb36c550ef528f2d01f8869db1e795cefa64a45d42ba2ddbdf99d6ab50`
- [jump_label_posteriors_for_scalar_rough_responses.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/jump_label_posteriors_for_scalar_rough_responses.tex>) `af40029b483194e4877d5ba4eb9c045e13c95c978a74d79b42b1d64042c227d7`
- [jump_label_posteriors_for_scalar_rough_responses.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/jump_label_posteriors_for_scalar_rough_responses.pdf>) `8b383afb12872711841e92f8737c47dbff9322205f53d838defe5d619911f6be`
- [full_conductor_sectors_in_short_chen_cycles.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/full_conductor_sectors_in_short_chen_cycles.tex>) `97bf96e7b1f994b1a36e59f97517efe2f4f196d32fe592bc57ef8327628f6fb3`
- [full_conductor_sectors_in_short_chen_cycles.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/full_conductor_sectors_in_short_chen_cycles.pdf>) `487580ca70b20b01fea1d49425e63886840a8361fa63739b372f37736e0fae08`
- [v246_coupled_renewal_jumps_and_chen_signed_correlation_换席复放.md](<v246_coupled_renewal_jumps_and_chen_signed_correlation_换席复放.md>) `c56b7592ff1cbab5e6731d4b9640779a9fcc7525e7a9367ba8633b6b89bbf098`
- [v245_renewal_observability_and_chen_contractions_换席复放.md](<v245_renewal_observability_and_chen_contractions_换席复放.md>) `5aea5c9659217e02df4b853d4b503e2818388b2c9e807a088d6a9759f45e3cc2`
- [v244_jump_posteriors_and_full_chen_conductors_换席复放.md](<v244_jump_posteriors_and_full_chen_conductors_换席复放.md>) `75b6b8b3492525f06a58ad46daaf87801cc08d33c6e0fcc293e0e345d421bf1c`
- [v247_phase_law_packet_replay.py](<v247_phase_law_packet_replay.py>) `77841334e9c38a30db38e5e1859d1306e01d2acf0de144fc6fbafa4f4183945f`
- [v247_analytic_incidence_replay.py](<v247_analytic_incidence_replay.py>) `74888f0182bad6e6d098726006e71cf7fc93cbd34f7cc3d1f5e79269ff0ce03f`
- [v247_transfer_witness_replay.py](<v247_transfer_witness_replay.py>) `f7afdeadecbc830aa7fd905e1c04c81eda8f7ea3360254f1d2e1846fe62bf0e7`
- [v247_clean_affine_packets_replay.py](<v247_clean_affine_packets_replay.py>) `bd2cb5e85368ddd7c08234e25929af5749d8b0f5ea0b6fbc2460783107dfe8fd`
- [v246_common_cell_lift_replay.py](<v246_common_cell_lift_replay.py>) `50ce392fcdf6280f9e627c60e4b8bc89a33a77ea523af189f611716e4060c660`
- [v246_mixed_jump_posterior_replay.py](<v246_mixed_jump_posterior_replay.py>) `82e60b73d6b9dd6a13c5b03a9402a318384b260de947e966c407061b32498b27`
- [v246_mixed_jump_sampling_replay.py](<v246_mixed_jump_sampling_replay.py>) `0863fab40004a8787d38bf70548415a77a6ff7e379273f94a9c56c39d83aab52`
- [v246_rare_target_shapes_replay.py](<v246_rare_target_shapes_replay.py>) `1bdb780750be3d849f1b94f861a243e188f34509e364cc66b4c957b0a928a90a`
- [v245_observation_core_replay.py](<v245_observation_core_replay.py>) `36dfb7e878f01f5e1f221ce8e533cf82669e54f1729bbc8a4ec1a26074b2b040`
- [v245_finite_response_sampling_replay.py](<v245_finite_response_sampling_replay.py>) `6d2002b8ca5fc6cb54d84248371191c5fcd0535fb4684243c415cbfd69e03964`
- [v245_centered_row_contractions_replay.py](<v245_centered_row_contractions_replay.py>) `c3dca86b9983ca1f96909c7fbc5ec89e66015696f3e1539efb129c8ab171a013`
- [v244_collapsed_jump_inverse_replay.py](<v244_collapsed_jump_inverse_replay.py>) `3bb725958427f88d852aff12dd18b91224bc179fe67f3a1c05bcd2e8e365241f`
