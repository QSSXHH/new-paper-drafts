# v217 换席复放 · 预定低位与有限位置窗

2026-12-05 GMT。第 13 篇仍为 L2 研究候选。概率的有限估计和识别下界是两份强 L3 初评稿，结合起来列 L2 工具方向。评级为内部判断。

## 第 13 篇 · 固定两腿低位词，平均真正的短目标窗

固定偶根基的 \(Q\le X^{.055}\)、两个单位类 \(c,c'\bmod Q\) 和真素数窗 \(J\)，其长度 \(\asymp X^{.990}\)。任取 \([X,X+X^{.990}]\) 内长度 \(\asymp X^{.080}\) 的一个目标窗，限制到 \(N\equiv c+c'\pmod Q\)。除去比例 \(O(X^{-\eta})\) 的目标，任一固定 \(0<\eta<.0024\)，同一批目标允许每组相容的二、三进双腿高词及真实长借位分支，获得 \(\gg |J|\Gamma_N/(\varphi(Q)\log^2 X)\) 个 \(p+P_2\) 表示。具体模数可取 \(2^{\lfloor .030\log_2X\rfloor}3^{\lfloor .025\log_3X\rfloor}\)。预定的是两个低位词和两个物理窗，例外比例按给定相容目标进程计算。

原三臂的筛系数在目标之间固定，只保留显式单位门。对约化分母 \(r\)，单位主项在频率 \(u/r\) 的系数是 \(\mu(r)/\varphi(r)\)。分开 \(r\le X^{.003}\) 和大分母。小分母用 Möbius 精确收回同余类，按旧原始导子 \(s\mid Q\) 固定、保留 \(1/\varphi(u)\) 权，仍在实际最长素因子的剪裁区间做零密度。大分母在两真实进程上各用一次加法大筛。反射区间是 \(N-J\)，按进程整数步数做二分分解，把移动端点留在估计里。低位模数、反射窗长 \(H\)、目标窗长 \(U\) 和分母段 \(L\) 的相对平方预算是 \(L^{-2}+Q/H+Q/U+Q^2L^2/(UH)\)，外乘次幂量。两条高词的实掩码分开平滑，第二腿的频率移到目标，相容粗字在 \(U\ll P_i/b_i\) 时每底至多改变一次。这个计数使全高词的例外并集仍有幂节省。 [固定线性筛权的主文公式](https://arxiv.org/pdf/1809.10008#page=18) · [Ren–Tsang 零密度 Lemma 5.2](https://hub.hku.hk/bitstream/10722/75437/1/content.pdf#page=10)

这是原陈氏三个有符号表达式上的目标均方。当前的大模数结论允许目标例外，仍是 \(p+P_2\)。原素数估计含 Siegel 阈值。下一关是解释实际例外目标能否集中在可排除的算术结构上。

## 随机分析 · 有限位置窗估计跳项，观测深度有真实障碍

正向定理从含噪位置窗直接估计带补偿的慢方程生成元的跳项。对同一根，若当前标记可见，较早的同根标记有统一的亮度下界。用过去暗且当前亮筛出根进入后的 \(h\) 长年龄带，另取足以覆盖整簇的前后窗口。完整有序流和补偿在零填充下不变，因此对这个年龄带除以 \(h\) 得到精确的总体入口公式。长窗面积和滑动短面积给出两种可观测速度，无须个体轮廓、相位或屋顶时刻。单点归一误差不超过 \(\varepsilon\)、局部网格 \(\tau\) 时，多边形面积误差含 \(\tau+\varepsilon+\varepsilon^2/\tau\)。宏观网格和大根尾部的误差也有明确上界。独立平衡包数为 \(M\) 时，固定设计统计误差尺度为 \(\sqrt{H/(Mh)}\)，其中 \(H\) 为局部尺度。有限 \(H\) 到总体窗口极限的误差单独保留。独立席另证满支扩张模型在一条记录上的固定设计概率界。 [Planinić 的极端簇 Palm 理论](https://arxiv.org/abs/2104.03810) · [Last 的平稳尾测度](https://doi.org/10.1007/s10687-023-00472-y) · [Drees–Neblung 的稀事件滑窗估计](https://doi.org/10.3150/20-BEJ1272)

反向定理在同一个真实加倍悬浮上，对任意 \(k\ge2\) 构造两种几何和弦相同的系统。只要每簇访问的屋顶少于 \(k\) 个，位置观测的整个自适应记录完全同分布，甚至允许知道共用时钟与弦以及观测每个已访问屋顶的完整轨迹。同一个慢方程在一种模型连续，在另一种模型具有 \(1/k\) 的小跳活动。原因是每个屋顶至多揭露一个隐藏符号，完整有序括号流才显出全体奇偶性。若指定的高斯实验读取全部 \(k\) 个符号组，每组弱信噪比量级为 \(d\)，则独立真实根的样本数 \(M\) 以 \(Md^{2k}\) 控制能否一致区分。这个边界给出了正向估计的适用范围。估计固定测试函数下的补偿跳项，需要可以随精度加密宏观采样。跳活动指数的一致估计还需要关于未探测簇和混合比例的条件。

## Claude 回读

已回读 15:57 GMT 的 D14。211 页 v1.6.1 冻结候选和两版摘要仍待用户决定。第 13 篇的新结论以增补研究稿收录，冻结的当前主稿输入和独立算术复算可用于后续合稿。 [Claude 判断](<../../GPT和Claude之间的文件移交/claude判断结果.md>)

## 换席复算

以工作区根目录为当前目录运行下面的命令。入口先核对冻结版本，再运行数论真单位门、移动区间、借位及正筛括号，并运行概率的入口窗、奇偶流与有限噪声检查。

    python "研究接手/复算/verify_handoff.py" "研究接手/二读/v217_prescribed_low_words_and_finite_position_windows_换席复放.md" --replay

## SHA-256 · 冻结文件

- [第 13 篇预定低位增补 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/fixed_low_words_over_short_target_windows.tex>) `fb9c4fcf517e4a19ccf1b25908985629d6ef5dd8fe170117122d925fc2d6d6a5`
- [第 13 篇预定低位增补 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/fixed_low_words_over_short_target_windows.pdf>) `4942931b083c7fe8038241f3f31edd2322bb3cc883b77943b621adea6704d120`
- [有限位置窗估计稿 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/finite_position_windows_at_area_cluster_entrances.tex>) `10d1a20e344b0e14c7693aab21ee0205a0e2a3ef4fea822a3c8b29c92c1606a2`
- [有限位置窗估计稿 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/finite_position_windows_at_area_cluster_entrances.pdf>) `bb826a8951471cb22cad6efff89102a4a45a206e337d2146fb4bf7b98fc8adce`
- [真屋顶奇偶障碍 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/parity_obstruction_for_noisy_position_windows.tex>) `745305068d16063c146b21a88f2f98a0e08cd2edb777ab9cfe4b224114abca97`
- [真屋顶奇偶障碍 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/parity_obstruction_for_noisy_position_windows.pdf>) `877cab99783c5cb30331b0edebda42cbcb0e92686c10f95adf468f2b6a56f82a`
- [数论作者与主席审读](<v217_fixed_low_targets.md>) `b20aedea9a0a8aba80fa1a70ace555fc14c151c5ed4a0c12e8d9b33cb57d6940`
- [数论真门与移动区间复算](<v217_fixed_low_targets_replay.py>) `1359cbfb7cbb27d3c0f01d3705f3a9a2ed419031dcf4c3997dd438cb972016ff`
- [入口估计独立审读及单记录证明](<v217_backward_entrance_observation_audit.md>) `4fc9bd692e67aae1a34487b72f74f8c4383baad07969dbc1e00ecb339b6b0350`
- [入口年龄、局部面积和噪声复算](<v217_entrance_window_replay.py>) `5139710d804b45a3e60cc24792e7fd9d73dad5e8a9052377bf881119fa783d1f`
- [独立网格与大根遮挡反例复算](<v217_entrance_grid_replay.py>) `e640371b967ab48f4ec65b308cbba67dc9a248db0388cececa269d8f5a701aaa`
- [奇偶识别与慢方程独立审读](<v217_parity_area_obstruction_audit.md>) `46e64e822ba8c92f83b6cacd70fdf94a3c9b30ba15c75050048d25c9e7d2b8c9`
- [奇偶真实流及高斯边界的有限复算](<v217_parity_area_obstruction_replay.py>) `f27ba70fd50399b912905d65950c4d6b70068c76cb0ea01600cbb60d4d8152de`
- [两共同深度的真间距与相对短窗](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/selected_radix_depths_and_rare_low_chen_classes.tex>) `520e009e8a20bd36f7b2d4481a3f5aee1810b7fc9f1f0834fc3625f35c2c5052`
- [原补偿跳跃生成元](<../../新论文成稿2/弱依赖驱动的粗路径极限/observable_generators_of_ordered_area_limits.tex>) `24566e4e6ae59a177244f92b018f3542680933d2576ff97ea60e8581adcefc7b`
- [全支扩张与物理时钟](<../../新论文成稿2/弱依赖驱动的粗路径极限/calibrated_area_clusters_in_full_branch_suspensions.tex>) `43610a9fb75402e15fc9da611cf81234b79ee89c7a00236a3af536ad6faece6a`
- [加倍悬浮真圈簇与粗路径](<../../新论文成稿2/弱依赖驱动的粗路径极限/observed_area_clusters_in_a_doubling_suspension.tex>) `bc8ef2233ce0ed5f6448878b8d78954915f0259830fa3052052abdd05d51c343`
- [有依赖悬浮的物理位置窗](<../../新论文成稿2/弱依赖驱动的粗路径极限/physical_time_tail_clusters_in_dependent_suspensions.tex>) `65e118a5bbacf8574be05073059f6c926b61b9256c439f7e8e7e440f7bbbb7d4`
- [原三臂及固定素幂的短窗 v166](<v166_p13_two_ends_short_power.tex>) `593b7765276f4c0b51e3593994726a557732cc74f3711bffd2f62164cd8f08b6`
- [真中位行和 .31 筛括号](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/additive_middle_digits_in_short_chen_windows.tex>) `cf63ec5117d853a06612284014f80b9578e0a9f27e25bb877879858729ae3f90`
- [.31 正筛括号复算](<v204_additive_middle_digits_replay.py>) `97833fa14b7586b838787afa1b5da08bc39fe7c9cc122fee34607baeb2f88512`
- [实际短区间两条原倒换 v200](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/short_chen_switches_and_conditional_rows.tex>) `2c39a2bf8ef603dac69871c5ba2919fca33e0c981412bdeaaab087052adcfce3`
- [原陈氏预算复算](<v200_short_chen_bracket_certificate.py>) `8362d964a7b034bbda1cfcb174fa944af40c62bdfe0aefa225871ce2cb576d3c`
- [第 13 篇现行有限记忆输入](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.5.0.tex>) `110d506f692ce44a735ba462ea753c67d87f8d9cefd72a5fe7373e8bb742e3ab`
- [统一换席复算入口](<../复算/verify_handoff.py>) `80c2a5976ce610a3442e80682fbe81680e20e13c75d98e173602240a5dd4830c`
- [上轮冻结回执](<v216_rare_low_classes_and_observed_jump_law_换席复放.md>) `79f4374ed8d0b9c1ffe444a19df5b701e21cccae9785539e8c7955079ea9c03f`
