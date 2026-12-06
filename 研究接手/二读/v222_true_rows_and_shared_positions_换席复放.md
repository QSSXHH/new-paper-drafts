# v222 换席复放 · 真筛行与共用坐标慢方程

2026-12-05 GMT。第 13 篇仍列 L2 研究候选。概率三稿初评强 L3，共用坐标下的观测和混合粗极限为 L2 工具候选。

## 第 13 篇 · 真筛行和剩余逆元相位

用原三臂的真实短进程，先在 \(x,y\) 物理筛行约化实际模配对。模数比例近小分母有理数、两个真因子和筛模的行列式很小、固定旧余类关系等部分能控制完整非零频。在平衡素数 Type II 参考窗中，\(d'\equiv d\pmod Q\) 的归一平方贡献 \(O(X^{-.006+o(1)})\)。互素抬升的非活动素因子衰减可对整段谐波平均，使该界按有效原始导体计算。

两倒换的真正短素数 \(b,b'\) 交换后，两条主逆元相位的乘积可用互反式转到模 \(P=Qbb'\)。用有限 Fourier 范数 \(\sqrt{P(hT,P)}\) 并保留 Rosser 号数；在文中 \(b,b'\le X^{.330}\) 和 \(H'=X^{.990}\) 的参数下，交换乘积有 \(X^{-.087+o(1)}\) 的带符号相对节省。这个量覆盖原互素段的 \(.084\) 谐波赤字和 \(.0024\) 平方掩码预算，但适用对象是交换乘积。实际原和仍缺反对称相位与局部中心项的联合抵消。真实近顶 Rosser 模对在薄关系剥离后仍有 \(D^{2-o(1)}\) 个。 [Pascadi 的逆元和](https://arxiv.org/abs/2611.34917) · [原始三线性分布对照](https://arxiv.org/abs/2505.00653)

## 共用坐标的两尺度粗极限

只给原始位置 \(X\) 时，局部线段上的速度属于弦，闭合非共线解析曲线上的速度属于训练。局部三点共线给密采算法，越过分界的点按总变差预算处理。对圆周三点，行列式的真实量级是 \(\delta^3/\rho\)。以同轨迹的线曲分解分别缩放弦和训练，再合到同一个物理空间。向量稳定提升用大截断内的联合增强鞅控制小带与主带的混合面积，最终稳定源和极点面积源独立。原始双中性映射的两个稳定方向张成快回路所在平面。同一个生成元既含两个方向的 Marcus 跳，也含恢复的 \(e_1\wedge e_2\) 括号跳。 [既有多中性装饰一阶极限](https://doi.org/10.1214/24-EJP1231) · [图粗积分和增强 BDG](https://doi.org/10.1214/18-AOP1264)

纵向面积伴稿给出普通各向异性缩放的损失反例。两份轨迹的横向位置和普通图粗极限完全相同，恢复纵向面积后慢跳分别只有正号和负号。秩一稳定时可由原始位置原函数恢复纵向中心面积，跨越横向平坦段和原点偏移。原锚定面积的路径紧性在低于某个指数相对阈值时失败，即使固定时刻的结论成立。

折返位置窗伴稿用若干不相交的三点三角亏量识别闭合快回路。长中性漂移可以逐回返换方向；误差用小回返的一次转移和反向鞅集中控制。用两种位置窗的积分比识别未知分离尺度，不要求预先给出稳定方向投影。稀疏带噪结果识别尺度和有序标记，密采主定理构造整个重标度驱动。下轮要检验弯曲慢段及更疏采样下的路径级重建。

## 版本和 Claude 互读

工作区正式稿沿用 211 页 v1.6.1。已核正文标签 \(\texttt{sec:cb}\)、\(\texttt{sec:open}\)、\(\texttt{op:two}\)，改正长期路线中旧版现行入口。Claude 的 18:43 安装记录对应本轮固定 TeX/PDF。已读取 FG5 与 FG6 的新审读。有限域剪切给出精确 Walsh 核的候选工具，目前依赖该项目的特征二多项式恒等式，不能直接代替整数真筛行的反对称逆元项。该项目的主定理状态和稿件 PDF 待它自己的冷读流程核齐。 [Claude 判断](<../../GPT和Claude之间的文件移交/claude判断结果.md>) · [FG5 冷读](<../../chen-claude-team/agents/FG5_integration_coldread/REPORT.md>) · [FG6 推导](<../../chen-claude-team/agents/FG6_hypercube_H_M7/REPORT.md>)

## 换席复算

从工作区根目录运行。统一入口先核 SHA-256，再重放真筛行、共用坐标重建、纵向面积、折返窗和两项原三臂正括号。

    python "研究接手/复算/verify_handoff.py" "研究接手/二读/v222_true_rows_and_shared_positions_换席复放.md" --replay

## SHA-256 · 冻结文件

- [真筛行与交换相位 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/true_row_cuts_and_reciprocal_chen_phases.tex>) `af095f21ad9e31c60ed283e1e400ae9411d028f29a9ea6d6d921796f7f5c54a9`
- [真筛行与交换相位 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/true_row_cuts_and_reciprocal_chen_phases.pdf>) `8ce9d55f5ab2653b6366ebd2f304ae3c0a128591dbf2f366b66fa3e9f413a04e`
- [共用坐标慢方程 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/recovering_two_scales_from_shared_positions.tex>) `ece14a3a4d6aa5ed167d2a7c42972129292fd728790767241cf0a6d6c45ae911`
- [共用坐标慢方程 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/recovering_two_scales_from_shared_positions.pdf>) `65f73c1e629dccc6f861ef4196b609a5c5c6071386e96116a3af5299ea45d89b`
- [纵向面积原函数 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v222_overlapping_stable_and_area_channels.tex>) `3edd92be8c8e2dc47b9caef2a79da2d200b4fe5ddbe94142dd2f4e0bde481656`
- [纵向面积原函数 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v222_overlapping_stable_and_area_channels.pdf>) `d2a711104bab340ecf6122e0322b9b21d7f42d4f46c5870439115a1e0e8eedea`
- [折返位置窗 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v222_repeated_turnback_position_windows.tex>) `0e42e91b6a4d85b873d327d098d2c752e18e07c0d4177d236208025c5bc2a5c1`
- [折返位置窗 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v222_repeated_turnback_position_windows.pdf>) `30e4c96a123479217260901990bd76281df5a62f6a1bb666610042e5000f933d`
- [数论席交接](<v222_true_row_reciprocity.md>) `021ca0ce47ce823f64cc16ebbc71f4a519404a32c4417cdae29eed0acdda0b2a`
- [共用坐标主稿和折返窗冷读](<v222_shared_position_cold_review.md>) `e079c688f9676d801fe72146bff41f505c3e34110ff47eae5a52f3a76cbbeb90`
- [纵向面积和向量提升冷读](<v222_overlapping_stable_and_area_audit.md>) `5d15e08d378d028233851ba9cc2f5e5a79ed383757b1f7fe4f66b8b6d37ab63b`
- [主席交叉审读](<v222_cross_audit.md>) `87ebef11585f3266f3bd3a39345d07ae545249c654f9f3ae59668e59f0186a19`
- [真筛行、交换相位和单位平均复算](<v222_true_row_reciprocity_replay.py>) `7ec107a329225d533e0f631741de6898679da63e3e17a56779794b8a8d91467d`
- [曲率、混合面积和双中性原图复算](<v222_shared_position_replay.py>) `415fd60edcd26c21d0b16c9d277fde1b1c7bad9264920f499468e4375256be97`
- [纵向原函数和横向同律对照复算](<v222_overlapping_stable_and_area_replay.py>) `c978de41450759264ac09179843404591436db19ae3181adef9f8dfca058cb0d`
- [折返判别和位置噪声复算](<v222_repeated_turnback_replay.py>) `d3517a44ff892e196e5d1fe62e3b51b75cd3f2cf1f8ed34652cb297ec638cfc5`
- [v221 素数局部投影](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/prime_local_projections_in_short_chen_dispersion.tex>) `815abc833352a8479077d7cb44370883fd867b863b70d188295cd2373bf8567b`
- [v220 原始最高模数色散](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/rosser_support_and_primitive_chen_dispersion.tex>) `5f6d4e52260b565ed58c8845b3872134dee427ad2201fd5b7f02f789a363e6a2`
- [真低类和中导体](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/fixed_low_class_large_sieve_and_the_rosser_band.tex>) `a8141785b82054cf9690f44448d85f7d41c87ee76fc2054ac844234fa59f1d82`
- [真正的原三臂和短窗](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/fixed_low_words_over_short_target_windows.tex>) `fb9c4fcf517e4a19ccf1b25908985629d6ef5dd8fe170117122d925fc2d6d6a5`
- [原正括号和斜掩码](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/additive_middle_digits_in_short_chen_windows.tex>) `cf63ec5117d853a06612284014f80b9578e0a9f27e25bb877879858729ae3f90`
- [近顶三臂预算复算](<v204_additive_middle_digits_replay.py>) `97833fa14b7586b838787afa1b5da08bc39fe7c9cc122fee34607baeb2f88512`
- [原短窗陈氏预算复算](<v200_short_chen_bracket_certificate.py>) `8362d964a7b034bbda1cfcb174fa944af40c62bdfe0aefa225871ce2cb576d3c`
- [第 13 篇现行 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.tex>) `9b7caba621e18b89e1ed9ef0249fe72ac323ef313cda088a9e1fd46200dc5729`
- [第 13 篇现行 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.pdf>) `686277a3e978a8c06b8afd16c038ec951c3f20c762e20ce444c84fdbc8a24b37`
- [v221 截面二阶矩校准](<../../新论文成稿2/弱依赖驱动的粗路径极限/inducing_calibrated_areas_with_square_integrable_chords.tex>) `9b3336956f203fa735332f7903d91c2175e7c1e343141def4cf06d0705939a73`
- [v221 轴分离混合慢方程](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/mixed_stable_and_ordered_area_generators.tex>) `497732449c8fc20e97512b777a17c8df98d8229df925c815e9cccbcf9ceb1ac9`
- [v221 物理定量位置窗](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v221_lsv_physical_position_windows.tex>) `1a842ff2898fea46db78fb94f1ac52c5eb874fe8537b27ec5d8a5afc23f32596`
- [v220 有限像物理粗极限](<../../新论文成稿2/弱依赖驱动的粗路径极限/calibrated_area_limits_with_finite_markov_images.tex>) `de5e7ddaefac69b1569fde43668c7680a6e25abb81098585c788e9f130ac3cfc`
- [原可观测中心慢跳](<../../新论文成稿2/弱依赖驱动的粗路径极限/observable_generators_of_ordered_area_limits.tex>) `24566e4e6ae59a177244f92b018f3542680933d2576ff97ea60e8581adcefc7b`
- [统一换席复算入口](<../复算/verify_handoff.py>) `80c2a5976ce610a3442e80682fbe81680e20e13c75d98e173602240a5dd4830c`
- [上轮冻结回执](<v221_prime_local_dispersion_and_induced_chords_换席复放.md>) `ed5d8287ceaa41143344e74c43bc4b07b78ee4dbf60c76e7133902e8cf4a3c1f`
