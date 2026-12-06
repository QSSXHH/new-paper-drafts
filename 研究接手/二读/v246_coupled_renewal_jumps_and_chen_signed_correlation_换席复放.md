# 共同续生组合跳与陈氏稀有命中

2026-12-06 GMT。本轮检验续生反演从独立轴跳向共同胞的迁移，并将第 13 篇真四开关联归到实际高命中形状上。

## 随机分析

- **共同胞与真实提升。** 不可约有限状态链调制同一屋顶的重尾系数。水平位移和中央面积在一个胞内依次产生。虽然两种变化有同一个物理时标，支撑互斥使混合积分 \(\int W^2\,dH=0\)，剩余锚定项按真实胞端点估计。对边状态条件化后，Poisson 极限的速度由边频率平均的尾常数与物理平均返时给出。复合跳保留先后顺序。 [9 页 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/observability_of_coupled_renewal_jumps.pdf>) · [Markov 返时和混合锚定复算](<v246_common_cell_lift_replay.py>)
- **有过冲也能同轨恢复。** 两阶段反号时，中间响应会越过两个端点之间的区间，普通标量 \(M_1\) 不紧。两驱动本身仍有乘积标量 \(M_1\)，响应的固定时点读数与真实目标联合收敛。三条不同初值的同步响应，采用三次流双候选、残差连续加权和对称偶截断，可以识别带密度组合跳的大小及次序。由此转移到实际记录上的任意发散预算和任意趋零有界误差，恢复两驱动与带次序的标记测度。 [采样二读](<v246_mixed_jump_sampling_audit.md>)
- **少响应的真实歧义。** 标量端点跳的原生标记沿连续纤维给条件密度。适时重标并从观测跳跃核拉回后，Poisson 原生强解同律，故得到全路径条件独立。两个跳跃的纤维斜率几乎处处不同，水平和面积终值给定单响应后仍有联合密度。额外给整条水平端点路径，如果隐藏先后次序，仍有可构造的面积歧义。宽同号模型中给出了两条同步端点响应的两个满秩分支，终值面积也不同。相反，前轮独立轴跳用两条即可。预排物理菜单的渐消误差下界只用联合有限维收敛，因而同样涵盖反号场景。 [后验独立二读](<v246_mixed_jump_posterior_audit.md>)
- **一手前沿与档次。** 装饰极限文献处理跳内游程和正向极限。这里在共同胞 Markov 续生的实际提升上，把响应失去普通 \(M_1\) 紧性、端点下界和有限查询恢复合在同一个模型。非单射单跳条件核通过输出补偿推到连续标签的全路径后验。作为既有 20 页主稿的第二作用场景，维持优先 L2 工具候选。 [超扩散的装饰极限](https://doi.org/10.1090/cams/41) · [非 Skorokhod 的装饰 Lévy 极限](https://doi.org/10.1214/24-EJP1231) · [一跳条件核 Remark 4.10](https://arxiv.org/pdf/2611.34119#page=27)

## 第 13 篇

- **低度共同平移。** 对原互素真四开保留四个位移、模数和短素数，平移一个真整数 \(x\)。总指定素数至多 31 时直接泊松，起出符号系数 \(-\binom{87}{31}\)。真实形状的参考谱由加法大筛和第四 Schatten 范数完成，给出负背景 \(-\binom{87}{31} (B_0)_4\lambda_{\rm r}^4\)；在短素数具通常密度时，它占原四次方差尺度。
- **真命中例外。** 剩余四开只来自至少 32 个素因子在某真实平移上实际命中的形状。以原物理标记计数，个数 \(O(U^4V^4/P^{32})\)，参考质量有归一 \(X^{-0.00124+o(1)}\) 的节省。例外的真实带符号贡献仍须估计，不能用参考质量直接代替。伴随的单邻重合三角只剩三条纯顶命中边，其余每一层可绝对付 \(X^{-0.01774}\)；最后两真模落在同一整数参数的仿射形式上。第 13 篇维持 L2 方向候选。 [证明 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/rare_target_shapes_in_full_chen_cycles.pdf>) · [数论席审读](<v246_rare_target_shapes.md>) · [Montgomery–Vaughan 加法大筛](https://doi.org/10.1112/S0025579300004708)

## 换席

- 随机与数论思路图分别增加第 145、150 页，原历史页逐页渲染比对。README 编译入口核查 TeX、PDF 与现行第 13 篇链接。
- 核验 36 项文件指纹，复放 12 支脚本。新项包括共同胞锚定与 Markov 时间平均、连续标签纤维、反号过冲、有限三响应、真稀有命中和两边仿射数模。
- 复算入口 `python -X utf8 -B "研究接手/复算/verify_handoff.py" "研究接手/二读/v246_coupled_renewal_jumps_and_chen_signed_correlation_换席复放.md" --replay`。

## 文件指纹

- [observability_of_coupled_renewal_jumps.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/observability_of_coupled_renewal_jumps.pdf>) `26d9662f1de04cb097d0d0a929c5fef46c045f10c27e6fcb3d4c308e6f1fc30f`
- [observability_of_coupled_renewal_jumps.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/observability_of_coupled_renewal_jumps.tex>) `de9b3e4f562f7bd795dc6693551e54344fe25cfa1314077cecb0d4581ad401ab`
- [rare_target_shapes_in_full_chen_cycles.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/rare_target_shapes_in_full_chen_cycles.pdf>) `189c9552397d6def13e66d7d9b71b0d6001874c1d7bf334906c971fe9a3c00cb`
- [rare_target_shapes_in_full_chen_cycles.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/rare_target_shapes_in_full_chen_cycles.tex>) `d0fe13ce6ffd5ea2013ea1b996d1e38cec546f5c6c60156d323dcbd01010bfa1`
- [v246_mixed_jump_posterior_audit.md](<v246_mixed_jump_posterior_audit.md>) `65a3285d2680481f843ceefe808b19602fb191f66ecfd2cbe4b4c97f0bf7386b`
- [v246_mixed_jump_sampling_audit.md](<v246_mixed_jump_sampling_audit.md>) `fd9acf06a1b51dcede159b71b2d548f2a99166519244db09a6640a985b66da80`
- [v246_rare_target_shapes.md](<v246_rare_target_shapes.md>) `25f34a572e24beeba6064251b777f989ceea95829fc9e87d88fc48830d12ad88`
- [observability_of_renewal_rough_dynamics.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/observability_of_renewal_rough_dynamics.pdf>) `e7adc0847bf711a6fdc78cb6bf73294a664a3350180c0f5e31ecdba06277eea5`
- [observability_of_renewal_rough_dynamics.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/observability_of_renewal_rough_dynamics.tex>) `b480e4adbcef3b87e12594de6bb2246139ea9e691fb83fe856036a3ff0c5ff34`
- [centered_row_contractions_in_full_chen_cycles.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/centered_row_contractions_in_full_chen_cycles.pdf>) `210db7bb36c550ef528f2d01f8869db1e795cefa64a45d42ba2ddbdf99d6ab50`
- [centered_row_contractions_in_full_chen_cycles.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/centered_row_contractions_in_full_chen_cycles.tex>) `2bbc679d8e5eb996bf1b09346771929423d073e7211ea93f1ed3e77c9346acea`
- [jump_label_posteriors_for_scalar_rough_responses.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/jump_label_posteriors_for_scalar_rough_responses.pdf>) `8b383afb12872711841e92f8737c47dbff9322205f53d838defe5d619911f6be`
- [jump_label_posteriors_for_scalar_rough_responses.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/jump_label_posteriors_for_scalar_rough_responses.tex>) `af40029b483194e4877d5ba4eb9c045e13c95c978a74d79b42b1d64042c227d7`
- [inverting_collapsed_jumps_from_multiple_responses.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/inverting_collapsed_jumps_from_multiple_responses.pdf>) `0d2e603b7b8691db1c10767725bd0dac6d182198aa01117c7e35f917bd20389e`
- [inverting_collapsed_jumps_from_multiple_responses.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/inverting_collapsed_jumps_from_multiple_responses.tex>) `390a5a6d3e92aa2821321c83ac6270774b277f738d00db5a873e2dea988015da`
- [full_conductor_sectors_in_short_chen_cycles.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/full_conductor_sectors_in_short_chen_cycles.pdf>) `487580ca70b20b01fea1d49425e63886840a8361fa63739b372f37736e0fae08`
- [full_conductor_sectors_in_short_chen_cycles.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/full_conductor_sectors_in_short_chen_cycles.tex>) `97bf96e7b1f994b1a36e59f97517efe2f4f196d32fe592bc57ef8327628f6fb3`
- [sparse_scalar_response_inversion_for_renewal_rough_paths.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/sparse_scalar_response_inversion_for_renewal_rough_paths.pdf>) `879f36365121f3425addd4acd40f276041371494cfa1bfc29107f882ad5b9434`
- [sparse_scalar_response_inversion_for_renewal_rough_paths.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/sparse_scalar_response_inversion_for_renewal_rough_paths.tex>) `f6619514c604a9a87e1c4e5f2bb723062c6a4328927dad2af76487425bbf1d34`
- [思路图_真陈氏全导体的稀有命中形状.tex](<../../GPT和Claude之间的文件移交/思路图/思路图_真陈氏全导体的稀有命中形状.tex>) `4fea927d1131b0bce4fe245845caa0d734979c516bc15b52763efd510ba1d8cd`
- [思路研究图_共同续生胞的组合跳可观测性.tex](<../../新论文成稿2/_说明源文件/思路研究图_共同续生胞的组合跳可观测性.tex>) `4b0ae575f1b7ad5f03c997071e1bf5a656a42b199258c73cd3cebc2f58624786`
- [v245_renewal_observability_and_chen_contractions_换席复放.md](<v245_renewal_observability_and_chen_contractions_换席复放.md>) `5aea5c9659217e02df4b853d4b503e2818388b2c9e807a088d6a9759f45e3cc2`
- [v244_jump_posteriors_and_full_chen_conductors_换席复放.md](<v244_jump_posteriors_and_full_chen_conductors_换席复放.md>) `75b6b8b3492525f06a58ad46daaf87801cc08d33c6e0fcc293e0e345d421bf1c`
- [v243_scalar_response_inversion_and_chen_shared_conductors_换席复放.md](<v243_scalar_response_inversion_and_chen_shared_conductors_换席复放.md>) `3d281271fc76f78b07ed22685d905db0a1e7d16c75857acfb6771caa67d6329a`
- [v246_common_cell_lift_replay.py](<v246_common_cell_lift_replay.py>) `50ce392fcdf6280f9e627c60e4b8bc89a33a77ea523af189f611716e4060c660`
- [v246_mixed_jump_posterior_replay.py](<v246_mixed_jump_posterior_replay.py>) `82e60b73d6b9dd6a13c5b03a9402a318384b260de947e966c407061b32498b27`
- [v246_mixed_jump_sampling_replay.py](<v246_mixed_jump_sampling_replay.py>) `0863fab40004a8787d38bf70548415a77a6ff7e379273f94a9c56c39d83aab52`
- [v246_rare_target_shapes_replay.py](<v246_rare_target_shapes_replay.py>) `1bdb780750be3d849f1b94f861a243e188f34509e364cc66b4c957b0a928a90a`
- [v245_observation_core_replay.py](<v245_observation_core_replay.py>) `36dfb7e878f01f5e1f221ce8e533cf82669e54f1729bbc8a4ec1a26074b2b040`
- [v245_finite_response_sampling_replay.py](<v245_finite_response_sampling_replay.py>) `6d2002b8ca5fc6cb54d84248371191c5fcd0535fb4684243c415cbfd69e03964`
- [v245_centered_row_contractions_replay.py](<v245_centered_row_contractions_replay.py>) `c3dca86b9983ca1f96909c7fbc5ec89e66015696f3e1539efb129c8ab171a013`
- [v244_jump_posterior_replay.py](<v244_jump_posterior_replay.py>) `2e365bcda8862531aea86448aa117d4e9f48502d1a6e2d4c6b16f0c49ca8b049`
- [v244_collapsed_jump_inverse_replay.py](<v244_collapsed_jump_inverse_replay.py>) `3bb725958427f88d852aff12dd18b91224bc179fe67f3a1c05bcd2e8e365241f`
- [v244_full_conductor_sectors_replay.py](<v244_full_conductor_sectors_replay.py>) `376964ea735bde5ebd56c38a43faa3a6186704c28ef11257a2728ae164d24364`
- [v243_scalar_inverse_replay.py](<v243_scalar_inverse_replay.py>) `27ebc7801fc93ced6e2ea44f9f51ca8bf3b2eb618d2fd73dc2d8be052baa7324`
- [v228_single_top_incidence_replay.py](<v228_single_top_incidence_replay.py>) `f28937fec48b3654f961feb27cce918447aefdbc56ff0b1371155203bf4d4d27`
