# 未知闭脉冲的面积恢复与真陈氏远差主项

2026-12-06，GMT。主稿席合证。两席分别核验割线恢复、共同桥与终值分离，数论席核原位素数短窗与频率限制。定稿 TeX 和 PDF 的独立指纹列于下。 

## 随机分析

- **统一稿 14 页。** 在主钟尾指数 \(\alpha\)、背景尾指数 \(s\) 满足 \(1<s<\alpha<2\) 时，使用单条混合轨道的有界误差位置读数。每个候选定向割线遵守两个速度之和的上界，同号平台取到上界，二者的差给未知水平导数。联合纵坐标即可恢复内禀面积。预先不知道脉冲的形状、旋向或宽度。必要条件 \(M_n/n^{1-s/\alpha}\to\infty\) 和充分条件 \(M_n/[n^{1-s/\alpha}(\log(n+2))^{24}]\to\infty\) 匹配到幂次。上下界同一模型的输入为隐藏指数尾续生律，含普通 Pareto／Lomax 和适当尾密度律。严格交替符号用成对交换。全时长脉冲跨截面的下界按每次查询最多开前后两个源块处理。
- **实际方程。** 重构的是同条轨道的二阶粗路径。取 \(V_1=1,V_2=\arctan\)，在有符号的胞上用 \(F(y)=y+y^3/3\) 将总面积差传到终值，允许胞内回转，后续共同流的逆 Lipschitz 界保持固定差距。相关工作中的 Lie bracket 中心扰动由已有粗路径理论提供。近期稀疏受控微分方程工作衡量确定性输入类的最坏兼容解集，直接 Brownian 点观测的最优速率用另一种观测律。此稿的新增问题是同一条潜在随机轨道、混合位置、有自适应停测和隐藏标记的匹配幂次。 [Friz–Oberhauser](https://www.sciencedirect.com/science/article/pii/S0022123609000858) · [稀疏 CDE 预印本](https://arxiv.org/abs/2611.03887) · [Müller–Gronbach](https://projecteuclid.org/journals/annals-of-applied-probability/volume-14/issue-4/Optimal-pointwise-approximation-of-SDEs-based-on-Brownian-motion-at/10.1214/105051604000000954.pdf#page=1)
- **5 页 Markov 伴稿。** 有限正转移矩阵的两钟返长随各自边态变化，邻时长允许正相关。独立公平速度和两钟彼此独立的条件下，马尔可夫尾段再生配合原位概率估计可得到同一查询幂次。反向边核与有限状态端点条件已精确复放。
- **判断。** 保留 L2 工具候选。下一项用共同有限状态环境检验可否同时保住左右新鲜估计与联合桥标签。当前的对数间隙与共同环境下界开放。

## 第 13 篇

- **真左根行。** 在原非负无扭窗口、单位短素数右权下，无十重原池素数整除的原右对有统一主项 \(-\binom{21}{9}W_0/(r q)\)。Poisson 尺度余量为 \(0.00058\)，遗漏右对比例为 \(O(X^{-0.00124+o(1)})\)。普通右对两两相乘的真实远差能量达到自然尺度。全能量的幂节省等价于稀有右项逐真行靠近 \(\binom{21}{9}W_0\mu_r/r\) 的平方估计，普通部分本身不能推出全能量下界。
- **总谱式。** 保留原窗口和右臂，光滑剔除物理近对角。以 Schur 的行列计数删除多项式碰撞与近谐波比值，两个限制可以同时使用。普通右对集合依赖真左根，应用于物理行结论。该集合的掩码不进入总谱限制。下一步以十重及以上真实整除项求条件中心和平方波动。第 13 篇仍为 L2 方向候选，现行第 13 篇和 \(p+P_2\) 状态见目录。 

## 最短换席顺序

- 先读统一概率稿第 3–5 节和第 7–10 节。用割线脚本核最大值、逆向导数与非圆面积，再用隐藏尾和 ODE 脚本分别复放共同端点与终值分离。Markov 伴稿从边条件分解和反向核开始。
- 先以数论稿第 2 节的两条量级检查窗口和普通右对，再核第 3 节两次 Schur 行列计数与互反恒等式。对下一轮的稀有右项优先保留原位物理同余。
- 从工作区根目录复跑 `python -X utf8 -B "研究接手/复算/verify_handoff.py" "研究接手/二读/v236_adaptive_area_and_signed_chen_gates_换席复放.md" --replay`。有限复算覆盖精确恒等式和阈值实例，渐近结论见各稿及独立审读。

## 文件指纹

- [adaptive_area_reconstruction_from_superposed_renewal_paths.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/adaptive_area_reconstruction_from_superposed_renewal_paths.pdf>) `24cc1e1a893831b320af0affafe5e3d5ed1baa2c05468ec8e4e99577172828ee`
- [adaptive_area_reconstruction_from_superposed_renewal_paths.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/adaptive_area_reconstruction_from_superposed_renewal_paths.tex>) `d66b8376a3a544f1763fcf23ecc8b00009a52353239d1400d43189ba0a02ba8d`
- [adaptive_area_sampling_with_markov_durations.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/adaptive_area_sampling_with_markov_durations.pdf>) `a0113abdb823e414360434d7843a469c43bf9f147140eac6d1f64800a68a011a`
- [adaptive_area_sampling_with_markov_durations.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/adaptive_area_sampling_with_markov_durations.tex>) `993453fcf6dd83d1d005e87b5f41e4cfaef4adbb12a9bec5972f98e8d01c2e75`
- [signed_spectral_gates_and_typical_chen_rows.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/signed_spectral_gates_and_typical_chen_rows.pdf>) `a02e44fd3855e6294bd2530f9d1647751a0415f2c0fe719a69a9db79b2c20503`
- [signed_spectral_gates_and_typical_chen_rows.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/signed_spectral_gates_and_typical_chen_rows.tex>) `55aaea58b34ad0e312886e1fbe24bcc7e3e455599acee71cf9e0b6e61631a8af`
- [v236_renewal_observation_audit.md](<v236_renewal_observation_audit.md>) `9ea9d7abf689d8305998b287a72977ab228273a3acd7ec3563a9b31a7f4705ae`
- [v236_split_model_and_markov_audit.md](<v236_split_model_and_markov_audit.md>) `ce073c73773dceaafc91bbfcf9d352b63872b3b3a9ef73b60019e5c03a0d8322`
- [v236_signed_gates_typical_rows.md](<v236_signed_gates_typical_rows.md>) `41f40bd4109f3ecf018f17ffa42e924af72ad3170897d73ecfdfbba8617bef6c`
- [rotating_area_in_a_stronger_renewal_background.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/rotating_area_in_a_stronger_renewal_background.pdf>) `89ad5b838d9140bd55888ff3ed3c12c47e8b556424e9c0038f220ee9bc56b932`
- [rotating_area_in_a_stronger_renewal_background.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/rotating_area_in_a_stronger_renewal_background.tex>) `22deb80667957c85d5e80932fa17ce84946e39a0a0e7b3558cf1d3c3b67bdbcb`
- [renewal_area_bounds_with_hidden_exponential_tails.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/renewal_area_bounds_with_hidden_exponential_tails.pdf>) `9fba9889f8e1b3aae61623252adc3403fbd064b904c5ca94bf5ca3dc08091ec9`
- [renewal_area_bounds_with_hidden_exponential_tails.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/renewal_area_bounds_with_hidden_exponential_tails.tex>) `e39160290a6b26009d7d00bd3fdd81e8ab37b957edc6e7f6f327e09ba62af14d`
- [position_query_complexity_for_renewal_driven_odes.pdf](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/position_query_complexity_for_renewal_driven_odes.pdf>) `4bbf754c87caf6fcca4cf303f6166029251ef0696b6784215fac311bb85ea7fb`
- [position_query_complexity_for_renewal_driven_odes.tex](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/position_query_complexity_for_renewal_driven_odes.tex>) `852e8bbc6cb5ef7d5d96bb828b3e0182a6fa17deff3c80152d794628f7c2a3f0`
- [primitive_differences_and_far_chen_rows.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/primitive_differences_and_far_chen_rows.pdf>) `e6e79ab7e0819ab953123bdd15c0c120c31e152dba38a7205913d1f0cad1116f`
- [primitive_differences_and_far_chen_rows.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/primitive_differences_and_far_chen_rows.tex>) `a1c9d2e12221bf4a288aa138f0a5dc107cd7f2864dcc82c375704e88b0a1a3e2`
- [v235_velocity_bound_and_primitive_far_rows_换席复放.md](<v235_velocity_bound_and_primitive_far_rows_换席复放.md>) `607a8ed5f9c90560d2381beb354a761a95ccd19e2afc13c3349e7af79f294096`
- [v236_saturation_derivative_replay.py](<v236_saturation_derivative_replay.py>) `02f9d83d143df1182c9f5f1f4035e01dbf76029e251e6d8f0277c18bdec5c0c1`
- [v236_markov_durations_replay.py](<v236_markov_durations_replay.py>) `01e11a8d28b8de81cfdc28197a1ccf9a21b495b1e2a7a7052e9de9477f55884b`
- [v236_signed_gates_typical_rows_replay.py](<v236_signed_gates_typical_rows_replay.py>) `6681b55fd5ee1b628975dfe0b42b7ae598ea5411d91e1f4f9b9d7347b30c926e`
- [v235_overshoot_and_vertical_energy_replay.py](<v235_overshoot_and_vertical_energy_replay.py>) `506191ef02d2a4a2e41c38650223983c9133aea824b82d58f04fd6b9d87caa0e`
- [v235_hidden_terminal_renewal_replay.py](<v235_hidden_terminal_renewal_replay.py>) `3895fb41a6f2d6bceb2e7bc73c33416bde58f7991013486e2f360153b1700ca2`
- [v235_renewal_ode_lift_replay.py](<v235_renewal_ode_lift_replay.py>) `1d26a3f1a470d35b00d89f9a73e6179d9db3f2cab4f099c73f00ba8c1d541ac0`
- [v235_primitive_far_rows_replay.py](<v235_primitive_far_rows_replay.py>) `d6eaf584d24eeab672214559464ff522883174c2b3acc6b179a1e89704f3adab`
- [v234_alternating_common_cycle_replay.py](<v234_alternating_common_cycle_replay.py>) `5be3a7c2dd0f596b556eac56d83bac5d193b4260ddebc696ee89e89f47cec652`
- [v234_continuous_common_atom_replay.py](<v234_continuous_common_atom_replay.py>) `20782c2b8ae3e0409f07a7e3040aaff903e2aad02431b9c61219b183b19f1e2d`
- [v234_equal_speed_fluctuation_replay.py](<v234_equal_speed_fluctuation_replay.py>) `8cb0a100d87bf0c247e028cba1e20bed23c82e4995d1d5274f5c6e88482cdd9d`
- [v234_physical_prime_row_replay.py](<v234_physical_prime_row_replay.py>) `f2404e7149e097bce317c429618921ee940c6deccfb0a4911f266af6374170f1`
- [v234_dispersion_second_moment_replay.py](<v234_dispersion_second_moment_replay.py>) `2266301e6f53693c9a777d24d26b2002c7022389f42876c44f58f552d74d3124`
- [goldbach_automatic_IV_v1.6.1.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.pdf>) `686277a3e978a8c06b8afd16c038ec951c3f20c762e20ce444c84fdbc8a24b37`
- [goldbach_automatic_IV_v1.6.1.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.tex>) `9b7caba621e18b89e1ed9ef0249fe72ac323ef313cda088a9e1fd46200dc5729`
- [思路研究图.pdf](<../../新论文成稿2/思路研究图.pdf>) `5e8c19b0b57431d609b53bf7af44c63894b98cd5ec7d1820a222586b7520b04a`
- [思路图.pdf](<../../GPT和Claude之间的文件移交/思路图/思路图.pdf>) `7fd2124314d0defa67757484d33faa78b567936ee2b86a251e98e8d3b69bf1fc`
- [README.pdf](<../../新论文成稿2/README.pdf>) `4ce865629f7ecac7226f9a91c39cdc17ac9549b2a69ebdf720556c4b40bdaf99`
- [README.pdf](<../../新论文成稿2/_说明源文件/README.pdf>) `f7322182395b8886325eb842b2cda0ed3bfe431c67e33ee2ca9e344e1b81133d`
- [README.pdf](<../../新论文成稿/README.pdf>) `4987f90a2bfaf736ab221331b490689cdfd7336a5fd3ac9f889e4e1a3b5341d7`
- [README.pdf](<../../新论文成稿/_说明源文件/README.pdf>) `90662725fb8ae1fdfcac709b195afb22798647e31b34b6cf267529812fb07389`
- [README.md](<../../新论文成稿/README.md>) `16024c5176e21d8f0a6f9f68a93685405a0f74b16bdf97853d9d74370a09caa9`
- [README.tex](<../../新论文成稿/_说明源文件/README.tex>) `0b1f8900d3b21df7f40009c5613650df01eda07419aafd215cb5306cc409edbf`
- [README.md](<../../新论文成稿2/README.md>) `c65349fccee4beac4ef934fbff2838646e2b99f4f6efe84f41a556e7835ec8f7`
- [README.tex](<../../新论文成稿2/_说明源文件/README.tex>) `eb6c1fb4f8cc6731cc5828085c99df4a6a783d8ee23bb57230aa8d3dde5ba123`
- [思路图.md](<../../GPT和Claude之间的文件移交/思路图/思路图.md>) `3167e89a4ef06ae707dfd7fb537cee8cee68d62d6687aa236414af280d0d0817`
- [思路图.html](<../../GPT和Claude之间的文件移交/思路图/思路图.html>) `b3dc25c0964dca7f29321632321e63ccac9473f0cb2c7447a3c23d59ea8cc8dc`
- [思路图_真陈氏远差的符号谱限制与众数主项.tex](<../../GPT和Claude之间的文件移交/思路图/思路图_真陈氏远差的符号谱限制与众数主项.tex>) `9d3d5cff0399cdb2221775364cb9fb79a7d36e87239a00ea13ce731341d04a07`
- [思路图.html](<../../goldbach/one_plus_a/思路图.html>) `23633f600ad5ae7a82f28cbf90272e831fb3fb1df55c7e40ba12e24a037be361`
- [思路研究图.md](<../../新论文成稿2/思路研究图.md>) `de6ca1dc8d53ce438e43ac84f95fff816c55b0626a86e420445ca5edce80a735`
- [思路研究图.html](<../../新论文成稿2/思路研究图.html>) `1fc81c50483d12ca04769eccc35c28222b926a27e3a7c9c59ab343f759ef152d`
- [思路研究图_叠加续生的自适应面积恢复.tex](<../../新论文成稿2/_说明源文件/思路研究图_叠加续生的自适应面积恢复.tex>) `a9541397c9f45716ca4103b307de053c2f390156b96d722cea04d877bb52b46e`
- [MAP.md](<../../X-Knowledge/MAP.md>) `5ba70cac21b416d6c90a008f9a7dabddb1773eaa2e2faca3f931a574a8cb2e6c`
- [CHANGELOG.md](<../../X-Knowledge/CHANGELOG.md>) `57eaa0e4b752c8de6bf209d13cf48af55d1d9acca56f9df60f5e38c0e46abedc`
- [长期研究路线.md](<../长期研究路线.md>) `2bf3cf71d3fa202f2793e797e51a79426efc1b4bf762e71e5aee2a7a0c7d626e`
- [2026-W49.md](<../周报/2026-W49.md>) `c88e68bf8104d28916558e3b639fe82ceff40916db69c0f47f7bf61ab9c38f39`
- [04_Agent协作试验.md](<../04_Agent协作试验.md>) `a1f2e5e5200702d627fb630ae8ab55164899a82c0a28a77374dd3d43862f52ff`
