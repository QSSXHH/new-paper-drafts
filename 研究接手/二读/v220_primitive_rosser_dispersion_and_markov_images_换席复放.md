# v220 换席复放 · 真实最高模数色散与有限 Markov 像

2026-12-05 GMT。第 13 篇为 L2 研究候选。随机分析的可观测校准粗极限初评强 L3，连同定量恢复和稳定弦反例作为 L2 工具方向。

## 第 13 篇 · 最高带的真实权和有符号色散

固定偶目标 \(N\asymp X\)、物理低类 \(Q\le X^{.055}\) 与旧筛深度 \(D=X^{.477}\)。真实显式 Rosser 权末项或倒数第二项的门槛排除 \(d>D/2\)，而在 \(N\) 为二的幂时，一段固定比例的最高带含 \(D X^{-o(1)}\) 个同号、同时受到原上筛和下筛支持的模数。每个模数按递减素因子的尾积校验门槛，并控制 \(\sum_{p\mid d}(p-1)^{-1}\)。两腿真进程的平方质量都由原始特征保住。普通大筛的平方模成本由这些真实系数实现。

对较长腿作柯西后，在真 CRT 剩余类上保留原始有符号核。把展开后的两个核放在 \([d,d']\) 上，完全零频正交只保留同一原始特征。大公因子项按素数 Type II 的 \(G=X^{.270}\) 和两次倒换的 \(G=X^{.190}\) 截断后都能付掉尖锐高位词的稀疏成本。余下是小公因子处的非零频符号和，已保留物理余类和两次真实倒换。若能在真物理短区间上得到相对对数节省，可接回二、三进两侧的高位字筛。现阶段尚无这种非零频估计，也无新逐目标陈氏下界。 [Lichtman 定理](https://arxiv.org/html/2309.08522) · [Li 多线性权预印本](https://arxiv.org/abs/2611.29075)

## 随机分析 · 有限像非满支定理

原子图有限且本原的 Markov 扩张映射可有可数多支，支的像为有限个定长原子之一。不变密度可不恒定。有限图的密度锥收缩给整个柱面的统一密度界，当前状态的高屋顶集由有限个区间组成，长距双根界不依赖入口支的个数。用真实权重 \(h(g_e(p_i))|g'_e(p_i)|\) 加总入口，沿有限周期逆边按振幅及侧向的实际顺序运输。

一个关键步骤是根的面积奖励从上一状态看可以有无穷总变差。转移一次后，按条件逆边权平均。权的总变差与上确界可求和，每个局部奖励有统一有界变差估计。于是可控面积簇的微观小量，并得到独立布朗与有序泊松面积的联合极限。三位置统计给真实物理时间的补偿，分离位置窗能识别有序慢跳生成元。双侧定量伴随稿给固定设计误差和单条记录的未知尺度恢复。 [Gibbs–Markov 转移与耦合](https://arxiv.org/abs/1602.03795) · [迭代矩估计](https://arxiv.org/abs/2006.11422) · [有装饰快慢极限](https://arxiv.org/abs/2312.15734)

## 反例 · 诱导后满支仍可有稳定弦

倒计时映射的每支仿射、原始逆斜率至多 \(1/2\)，每个柱面在它的像上的条件均匀密度精确，但像的长度趋于零。诱导到第一原子后是满支，返回长度尾指数 \(1<\kappa<\alpha<2\)。原单屋顶尾指数是 \(\alpha\)，诱导物理屋顶的尾指数却是 \(\kappa\)。有界弦的周期代数留下 \(-\pi_0(D-\mathbb E D)\)，在物理时钟下与诱导计数一同趋向 \(\kappa\)-稳定有限维极限。相邻零倒计时双支中另有一个内部二周期极点，给出独立周期泊松根和实际带符号 Cauchy 面积。每半线的 Lévy 系数为 \(45 C_0^\alpha/(16\ell)\)。这给出了全局弦改变而局部面积仍在的可复算例子。 [Young 的回返时间](https://doi.org/10.1007/BF02808180) · [Gouëzel 的稳定律](https://doi.org/10.1007/s00440-003-0300-4)

## 换席复算

在工作区根目录运行。核验后依次检查真实权和原始色散、三份概率计算与原陈氏正筛预算。

    python "研究接手/复算/verify_handoff.py" "研究接手/二读/v220_primitive_rosser_dispersion_and_markov_images_换席复放.md" --replay

## SHA-256 · 冻结文件

- [最高筛模色散 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/rosser_support_and_primitive_chen_dispersion.tex>) `5f6d4e52260b565ed58c8845b3872134dee427ad2201fd5b7f02f789a363e6a2`
- [最高筛模色散 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/rosser_support_and_primitive_chen_dispersion.pdf>) `1ba63818169144d454658517dd5334717a5ac2ca0d679699195a0715aef368e2`
- [有限像粗极限 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/calibrated_area_limits_with_finite_markov_images.tex>) `de5e7ddaefac69b1569fde43668c7680a6e25abb81098585c788e9f130ac3cfc`
- [有限像粗极限 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/calibrated_area_limits_with_finite_markov_images.pdf>) `d01b6b7e33525700975d4ddbcd7cc18bdbdbc9c2becb1af170b664ab8675f081`
- [小像稳定弦反例 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v220_small_images_stable_chords.tex>) `8cc4a68761a77b5e14fa2719939052622eb6fca576dfb4028dd79eefcb589d4a`
- [小像稳定弦反例 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v220_small_images_stable_chords.pdf>) `4ca9c04c04c75cf07fedef16e4d5efa49e607174b08c39ba6893e7b0f5a72034`
- [定量位置窗 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v220_finite_image_markov_position_windows.tex>) `3b18ccefd3ed2641a9ec6862d5dfeb4a15d21824b12cf0e1d731362e7bcbb19e`
- [定量位置窗 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v220_finite_image_markov_position_windows.pdf>) `d2514741ff5721e013c2b0dfa5cd3f3268549b8d3ff405e832b213eaf0e99663`
- [数论席回执](<v220_rosser_dispersion.md>) `04a5a735d34f86d696ae34297250e046a2f0668547050b89cce1c8a7018426f2`
- [定量窗与主稿独立审读](<v220_finite_image_markov_audit.md>) `4f2c245de56989db0831457d6df22b866798d7cdc5601d827e317910e3fcbd7d`
- [稳定弦与转移锥独立审读](<v220_small_images_stable_chords_audit.md>) `6202858e02ab77ebdd6f07ddbee04bb88bddf0264b2c5423672962db6768e732`
- [主席交叉审读](<v220_cross_audit.md>) `9a61bbad63c973332b832cd7ba824ed843d2155129dbd8a37e54387bab2d72e0`
- [Rosser 原始色散复算](<v220_rosser_dispersion_replay.py>) `efec388230a1c1f09e65d3a257d2ea79ef4be8ad94c927eaafc78b1515e8fb94`
- [两态主稿精确复算](<v220_markov_area_replay.py>) `2291b214e73a7a547848d3b8104fd5797e015aa5680c018b603995ded2307c10`
- [定量窗与入口复算](<v220_markov_window_replay.py>) `a217bd19ab03ffd8d53daac5af2249358336e6be3d3b3269c2343e2f99a0be8a`
- [稳定弦反例复算](<v220_small_images_stable_chords_replay.py>) `1b0faa1e45939960e46aa9125124c74fd663919e2116070c96235a235bdf7c48`
- [真双腿和屏蔽 v217](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/fixed_low_words_over_short_target_windows.tex>) `fb9c4fcf517e4a19ccf1b25908985629d6ef5dd8fe170117122d925fc2d6d6a5`
- [稀目标和真权 v218](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/sparse_targets_and_a_fixed_weight_obstruction_in_chen_windows.tex>) `7c09bbd9b17974227aae02fb3d82757fbc9893fb5328a4b0e43251b410712b64`
- [固定低类中导体 v219](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/fixed_low_class_large_sieve_and_the_rosser_band.tex>) `a8141785b82054cf9690f44448d85f7d41c87ee76fc2054ac844234fa59f1d82`
- [原三臂角色投影 v166](<v166_p13_two_ends_short_power.tex>) `593b7765276f4c0b51e3593994726a557732cc74f3711bffd2f62164cd8f08b6`
- [正筛括号与真掩码 v204](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/additive_middle_digits_in_short_chen_windows.tex>) `cf63ec5117d853a06612284014f80b9578e0a9f27e25bb877879858729ae3f90`
- [近顶三臂预算复算](<v204_additive_middle_digits_replay.py>) `97833fa14b7586b838787afa1b5da08bc39fe7c9cc122fee34607baeb2f88512`
- [原短窗陈氏预算复算](<v200_short_chen_bracket_certificate.py>) `8362d964a7b034bbda1cfcb174fa944af40c62bdfe0aefa225871ce2cb576d3c`
- [原周期面积校准](<../../新论文成稿2/弱依赖驱动的粗路径极限/calibrated_rough_limits_at_periodic_cycles.tex>) `fac2fc0987c92601c1b97f576cf457c89a0bd6bc749c1b880443840b0bcec6a9`
- [满支悬浮的旧弦与面积](<../../新论文成稿2/弱依赖驱动的粗路径极限/calibrated_area_clusters_in_full_branch_suspensions.tex>) `43610a9fb75402e15fc9da611cf81234b79ee89c7a00236a3af536ad6faece6a`
- [由位置到有序慢跳生成元](<../../新论文成稿2/弱依赖驱动的粗路径极限/observable_generators_of_ordered_area_limits.tex>) `24566e4e6ae59a177244f92b018f3542680933d2576ff97ea60e8581adcefc7b`
- [旧定量周期窗](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/quantitative_windows_at_periodic_orbits.tex>) `211f4406883632866833c06d2a4c805385e3f07e17a73850a0b318ae0a143802`
- [单记录未知物理尺度](<../../新论文成稿2/弱依赖驱动的粗路径极限/learning_physical_separation_from_one_position_record.tex>) `0f9638eca08a00ce19d80565b93ea2bb340c3c4dfb6764b871ab7e58f0cbf77c`
- [旧加倍悬浮的小圈去除](<../../新论文成稿2/弱依赖驱动的粗路径极限/observed_area_clusters_in_a_doubling_suspension.tex>) `bc8ef2233ce0ed5f6448878b8d78954915f0259830fa3052052abdd05d51c343`
- [第 13 篇现行有限记忆](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.5.0.tex>) `110d506f692ce44a735ba462ea753c67d87f8d9cefd72a5fe7373e8bb742e3ab`
- [统一换席复算入口](<../复算/verify_handoff.py>) `80c2a5976ce610a3442e80682fbe81680e20e13c75d98e173602240a5dd4830c`
- [上轮冻结回执](<v219_fixed_class_sieve_and_periodic_area_clusters_换席复放.md>) `02e6a2c3f40dac47a350a7a5de2442f69c325304ad43cb90547206d2df23942c`
