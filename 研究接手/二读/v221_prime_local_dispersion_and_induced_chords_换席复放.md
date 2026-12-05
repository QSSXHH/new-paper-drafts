# v221 换席复放 · 素数局部投影与诱导悬浮面积

2026-12-05 GMT。第 13 篇为 L2 研究候选。随机分析主稿和混合慢方程初评强 L3，这组工具是值得继续检验的 L2 候选。

## 第 13 篇 · 对真实配对模数使用精确 Parseval

每个共有素因子上的傅里叶算子写成 \(p^{-1}J_\epsilon D_jJ_{\epsilon'}\)。每个独有的活动素因子上，单位傅里叶行的 Gram 算子是 \(pJ_1\)。配对模数在这些单位类上只做一个置换，因此能用真短进程的平方范数完成，包含原始 \(r\mid d\) 抬升与两个有序倒换。分数的相对平方上界，在非零频公因子 \((d,d')\ge G\) 为
\[
      X^{o(1)}\frac{D^2}{G}\left(\frac1{UV}+\frac1{RU}\right).
\]
最短参考窗的三臂取 \(G=X^{.104}\)，原 \(X^{.990}\) 参考窗可取 \(X^{.092}\)，两个倒换可取 \(X^{.087}\)。同尺度模数的稀疏共同谐波集也可处理。互素近顶模对的密集谐波仍给出逐目标陈氏下界的缺口。 [Lichtman 定理 1.8](https://arxiv.org/html/2309.08522) · [Pascadi 命题 4.5](https://arxiv.org/html/2505.00653)

## 随机分析 · 真正重尾时钟下的截面二阶矩

把原始悬浮按诱导回返分成物理胞。逐胞弦变差 \(V\) 的截面二阶矩与分支正则性支撑布朗、独立有序泊松面积、真实三位置补偿和可观测慢跳。原始时钟的二阶矩可发散。平衡初末窗只积分实际观测到的部分弦，关键是
\[
  \int_0^{L(x)}J_t(x,a)^2\,da
                \le \min(t,L(x))V(x)^2 .
\]
原始 LSV 的临界对数例有二阶矩而任意更高阶矩发散，仍满足定理。此前的内部 LSV 研究主要由中性段直接生成不可见面积。本轮把中性段的位移和排斥极点的面积作为两个可分别检验的来源。 [LSV 原文](https://www.cambridge.org/core/journals/ergodic-theory-and-dynamical-systems/article/abs/probabilistic-approach-to-intermittency/08553B0B2F623A2946507D8A18860D86) · [增强鞅估计](https://doi.org/10.1214/18-AOP1264)

## 同一个慢方程中的稳定一阶跳与有序面积

在可分别读取稳定轴和训练坐标的原始间歇系统，中性回返给稳定一阶跳，周期排斥极点给独立二阶泊松面积。小稳定带的变差界按二进尺度求和，实际混合面积只剩 \(\Delta B\wedge(E_t+E_s)\)，每个完整训练只贡献至多两个有效分点，异尺度下趋于零。区分两个跳时钟后，标量 Marcus 流和有序括号流进入同一个生成元，稳定律和投影位置窗分别识别两项。贡献超出单独的稳定一阶极限，但当前识别需要分坐标的观测结构。 [稳定诱导极限](https://doi.org/10.1214/13-AIHP586) · [装饰 Lévy 极限](https://doi.org/10.1214/24-EJP1231)

双相位伴稿另算保留原始左极点时的首次入口修正。定量窗伴稿证明次线性稳定运动可以支持单记录位置窗，也展示某些有非零中性速度的原坐标直径探测出现支配性假亮积分。后续验收是找到两种位移共享观测坐标时仍可识别的充分条件，或给出相同位置可观测量的反例。

## Claude 版本移交

D14 15:57 GMT 的判断记录仍是安装前状态。现行目录实际文件已于 18:34–18:35 GMT 更新为 211 页 v1.6.1 精简摘要版。TeX、PDF 与 D14 的安装记录逐字节相同。旧 v1.5.0 移至快照，SHA-256 与历史回执一致。本轮研究补稿使用第 13 篇记录目录，近期的互素多底章节和开放问题按现行稿第 5、6 节定位。 [安装记录](<../../chen-claude-team/agents/D14_p13_v161_patch/final_installed/MD5SUMS.txt>)

## 换席复算

从工作区根目录运行。入口核验冻结文件后重放本轮五项精确核对和两项原陈氏预算。

    python "研究接手/复算/verify_handoff.py" "研究接手/二读/v221_prime_local_dispersion_and_induced_chords_换席复放.md" --replay

## SHA-256 · 冻结文件

- [当前 素数局部投影 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/prime_local_projections_in_short_chen_dispersion.tex>) `815abc833352a8479077d7cb44370883fd867b863b70d188295cd2373bf8567b`
- [当前 素数局部投影 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/prime_local_projections_in_short_chen_dispersion.pdf>) `1d16468ea387cf444e96fd1a11926bfbd771e343e68c83e01ec69b998be8e249`
- [当前 二阶矩诱导面积 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/inducing_calibrated_areas_with_square_integrable_chords.tex>) `9b3336956f203fa735332f7903d91c2175e7c1e343141def4cf06d0705939a73`
- [当前 二阶矩诱导面积 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/inducing_calibrated_areas_with_square_integrable_chords.pdf>) `9b637824c9bf48c257f64aad88404353c484e3fda91db4fb34c70a0cacd5a836`
- [当前 真实双相位与稳定弦 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v221_lsv_neutral_and_repelling_clocks.tex>) `75f5accc9b3956c66f97db46bcdc15e75edc5288ef744f6833a694a5e5f0d90b`
- [当前 真实双相位与稳定弦 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v221_lsv_neutral_and_repelling_clocks.pdf>) `3c2b5907aa87174b52bfa4c84ffa53f5730a98dd30e50234fd64d090222c3c36`
- [当前 原始定量位置窗 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v221_lsv_physical_position_windows.tex>) `1a842ff2898fea46db78fb94f1ac52c5eb874fe8537b27ec5d8a5afc23f32596`
- [当前 原始定量位置窗 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v221_lsv_physical_position_windows.pdf>) `f598eba65ea99acb17a6c55ff7a25a4dd4fa0fb834ded1afd3f851f2a3aad11a`
- [当前 稳定与面积的同一慢方程 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/mixed_stable_and_ordered_area_generators.tex>) `497732449c8fc20e97512b777a17c8df98d8229df925c815e9cccbcf9ceb1ac9`
- [当前 稳定与面积的同一慢方程 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/mixed_stable_and_ordered_area_generators.pdf>) `0758100a2f07754761e00076686db7cff1fcbdff7a3a9cbf32fd4a81f7248c2e`
- [数论审读与交接](<v221_prime_local_dispersion.md>) `ad7c12281cbcb2d020d662c4ed55fded44e66f3690e43985344873d11e79a3d0`
- [主席交叉审读和作者定稿指纹](<v221_cross_audit.md>) `c7bac13e52fc426d275a6c542472dd8b6f5cc121def2cb4f81b8ef1041c17b8a`
- [双相位与稳定弦独立审读](<v221_lsv_neutral_and_repelling_audit.md>) `5d7046482d30f76f3e61d38f07c353a632ea7ccaa64901be76210025f2c6282e`
- [定量窗及两份主稿独立审读](<v221_lsv_inducing_cold_review.md>) `39edb8e37788bb54a8cce374105267740593f93931fcb7356df95df0d95f1144`
- [原筛局部投影的精确复算](<v221_prime_local_dispersion_replay.py>) `0dfa75204131bf1c3a5b556619848643b036967f2d98fcd9174fdb020a7ba2ba`
- [跨诱导的边界面积复算](<v221_induced_chord_palm_replay.py>) `7ab473dd49935d8973027bb10852c7f010ac1c95c169abf28a7d092b0f28d705`
- [两种实际入口的复算](<v221_lsv_neutral_and_repelling_replay.py>) `17fe1947ad8eee012d457a48a35ba2e697f4ff03117d390f94bb45fa78d6882b`
- [原始定量窗和假亮积分复算](<v221_lsv_window_replay.py>) `2acff81d7fb159070fa81883744cd4871aac71cec42f20176b32eee7bf9e070b`
- [异尺度混合面积复算](<v221_mixed_slot_replay.py>) `a7c20c6534e6ea52f5e5f9c0dc5169ff134b2cf20f37651ce6acbaa09fd53a97`
- [第 13 篇现行 v1.6.1 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.tex>) `9b7caba621e18b89e1ed9ef0249fe72ac323ef313cda088a9e1fd46200dc5729`
- [第 13 篇现行 v1.6.1 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.pdf>) `686277a3e978a8c06b8afd16c038ec951c3f20c762e20ce444c84fdbc8a24b37`
- [旧中导体真实估计](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/fixed_low_class_large_sieve_and_the_rosser_band.tex>) `a8141785b82054cf9690f44448d85f7d41c87ee76fc2054ac844234fa59f1d82`
- [原真权最高模数色散](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/rosser_support_and_primitive_chen_dispersion.tex>) `5f6d4e52260b565ed58c8845b3872134dee427ad2201fd5b7f02f789a363e6a2`
- [原双腿与移动倒换](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/fixed_low_words_over_short_target_windows.tex>) `fb9c4fcf517e4a19ccf1b25908985629d6ef5dd8fe170117122d925fc2d6d6a5`
- [同指纹的 v1.5.0 历史快照](<../../chen-claude-team/lead/snapshots/p13_v1.5.0_before_v161_install_2026-12-05/13/goldbach_automatic_IV_v1.5.0.tex>) `110d506f692ce44a735ba462ea753c67d87f8d9cefd72a5fe7373e8bb742e3ab`
- [真掩码与正筛括号](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/additive_middle_digits_in_short_chen_windows.tex>) `cf63ec5117d853a06612284014f80b9578e0a9f27e25bb877879858729ae3f90`
- [近顶三臂预算复算](<v204_additive_middle_digits_replay.py>) `97833fa14b7586b838787afa1b5da08bc39fe7c9cc122fee34607baeb2f88512`
- [原短窗陈氏预算复算](<v200_short_chen_bracket_certificate.py>) `8362d964a7b034bbda1cfcb174fa944af40c62bdfe0aefa225871ce2cb576d3c`
- [有限像的物理面积校准](<../../新论文成稿2/弱依赖驱动的粗路径极限/calibrated_area_limits_with_finite_markov_images.tex>) `de5e7ddaefac69b1569fde43668c7680a6e25abb81098585c788e9f130ac3cfc`
- [有限像的定量窗](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v220_finite_image_markov_position_windows.tex>) `3b18ccefd3ed2641a9ec6862d5dfeb4a15d21824b12cf0e1d731362e7bcbb19e`
- [小像稳定弦反例](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v220_small_images_stable_chords.tex>) `8cc4a68761a77b5e14fa2719939052622eb6fca576dfb4028dd79eefcb589d4a`
- [全支的周期入口](<../../新论文成稿2/弱依赖驱动的粗路径极限/calibrated_rough_limits_at_periodic_cycles.tex>) `fac2fc0987c92601c1b97f576cf457c89a0bd6bc749c1b880443840b0bcec6a9`
- [可观测有序慢跳](<../../新论文成稿2/弱依赖驱动的粗路径极限/observable_generators_of_ordered_area_limits.tex>) `24566e4e6ae59a177244f92b018f3542680933d2576ff97ea60e8581adcefc7b`
- [未知物理尺度的旧证明](<../../新论文成稿2/弱依赖驱动的粗路径极限/learning_physical_separation_from_one_position_record.tex>) `0f9638eca08a00ce19d80565b93ea2bb340c3c4dfb6764b871ab7e58f0cbf77c`
- [统一换席复算入口](<../复算/verify_handoff.py>) `80c2a5976ce610a3442e80682fbe81680e20e13c75d98e173602240a5dd4830c`
- [上轮冻结回执](<v220_primitive_rosser_dispersion_and_markov_images_换席复放.md>) `32969f4ecf0827d8455ae47c18843293ce787601d436b26781d4081bddde53b8`
