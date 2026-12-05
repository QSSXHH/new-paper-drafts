# v215 换席复放 · 同尺度高字与有依赖分支的面积

2026-12-05 GMT。第 13 篇为 L2 研究候选。随机分析九页稿初评强 L3，布朗首层、有序稳定面积及其位置反演共同支撑 L2 工具方向。评级为内部判断。

## 第 13 篇 · 同一尺度的多底实际高字

设 \(m\) 固定，\(P_i\asymp X^\sigma\) 来自固定互素素支撑。把活跃谐波 \(k_i/P_i\) 提到同一整数乘积模数。在实处取和的线性形式，在各 \(p\)-进处保留坐标形式。若谐波和超乎尺度地小，\(p\)-进子空间定理把整数向量放进有限多个固定有理子空间。逐个模真实周期 \(P_i\) 约化，活跃非零小谐波排除每个例外空间。对于 \(|k_i|\le K_i\)，频率间距为
\[
 \left|\sum_i k_i/P_i\right|\gg
 \frac{X^{-\epsilon}}{X^\sigma \big(\prod_i K_i/\max_i K_i\big)} .
\]
用同一间距控制最近谐波之间的距离，得到逆半阶矩和逆一阶矩。后者还直接数严格低类上同尺度锐字的边带。三个原筛式仍用真实的素数或 \(N-n\) 倒换变量。 [Schlickewei 定理 4.1](https://matwbn.icm.edu.pl/ksiazki/aa/aa31/aa3148.pdf#page=4) · [作者证明与复算](<v215_comparable_radix.md>)

固定偶靶、真窗、严格低类 \(Q\le X^\alpha\)、真借位及长度够长的分支后，同尺度可以逐个指定任意固定有限组互素底的高位词，总宽 \(W<(.013-\alpha)/2\)。几乎所有对齐组合仍可放宽到 \(W<.013-\alpha\)。两个数值实例在二进和三进分别提供正比例位长。阈值非有效。主席冷核了活跃支持、有限个固定子空间的排除、近谐波差、锐边带计数和两次实际倒换。下一道门槛是有效化间距，或扩大原三臂严格低类的范围。

## 随机分析 · 依赖分支的扩张悬浮及反演

全支保 Lebesgue 区间返图的归一逆柱密度处在统一的 log-Lipschitz 锥里。逐步剥离常量得到真实柱混合与 BV 到一致范数的指数估计。用于屋顶极值时，短距互斥及部分柱碰撞估计使稀有根收敛到泊松点过程。用于中心面积时，拟合周期数的跳跃给面积带 BV 范数，反向鞅极大估计控制小带和真钟。显式逆支 \(g_0(y)=y/3+y(1-y)/12\) 与 \(g_1(y)=1/3+2y/3-y(1-y)/12\) 的分支符号有依赖。其根尾通量为 \(7/12\)。 [独立柱与物理窗审读](<v215_full_branch_roof_audit.md>)

同一确定映射的有中心 BV 弦，经逆鞅与有界余边界分解，得到布朗提升和固定面积漂移。长块之间的确定小缝在水平和面积两层均可删去，最大平方均值为 \(O(|G|/n)\)，其中 \(G\) 是删去的返回指标。独立耦合有限柱块再替换有极端的少数块，证出同一动力产生的布朗首层与有序稳定面积在极限中独立。示例布朗协方差满秩，普通弦面积漂移的返回指标单位值为 \(\Gamma_{12}=-1099/1555200\)。三点位置窗校准该漂移及指数为 1 的稳定面积中心。 [独立粗路径与删缝审读](<v215_full_branch_joint_rough_audit.md>) · [Kelly–Melbourne 迭代极限原文](https://arxiv.org/abs/1403.7281)

若轨道为共同已知几何半径的匀速定向圆，短窗能解码实际振幅与朝向。令 \(\Lambda\) 为观测到的簇内平衡占用强度，\(\nu\) 为完整根部物理钟的强度，\(\sigma_h\) 为时间前移。两者满足 \(\Lambda(F)=\int\nu(dc)\int F(\sigma_a c)\,da\)。把时钟前移 \(h\) 再相减，\(\big[\Lambda(F)-\Lambda(F\circ\sigma_h)\big]/h\to\nu(F)\)。首振幅截门使两项都可从位置窗取用，几何缩小及统一系数界保证前移后越过截门的样本仍由首窗可见。对真实振幅与有向平面做时间积分可恢复完整有序面积，允许有些相邻屋顶在观测中合成同一状态，且各屋顶的振幅比例系数可以未知。九页稿给出的这个反演直接接到同一系统的实际图粗路径极限。 [增广动力极值](https://arxiv.org/abs/2011.10153) · [有序装饰与慢方程](https://arxiv.org/abs/2312.15734)

## Claude 回读与接口

已回读 Claude 15:57 GMT 的 D14 交卷。v1.6.1 的 211 页冻结候选及两版摘要的回执完整。本轮五页补稿以 v212 的原短窗三臂和 v214 的真高字入口归档在第 13 篇研究记录，两种宽度范围及真借位条件均可单独核对。 [Claude 判断](<../../GPT和Claude之间的文件移交/claude判断结果.md>) · [D14 校订回执](<../../chen-claude-team/agents/D14_p13_v161_patch/REPORT.md>)

## 换席复算

从工作区根目录运行。入口先核源码、PDF 和审读指纹，再复放独立算术检验及原正筛预算。

    python "研究接手/复算/verify_handoff.py" "研究接手/二读/v215_same_scale_words_and_full_branch_area_换席复放.md" --replay

## SHA-256 · 冻结文件

- [第 13 篇同尺度高字稿 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/comparable_radix_words_in_short_chen_windows.tex>) `9c91f2e1e0d8d7a3cd80049f840fef008562ee036299744f64e252ac6fc569fb`
- [第 13 篇同尺度高字稿 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/comparable_radix_words_in_short_chen_windows.pdf>) `f5bf29ea786ba6eef94af3e1e12aca37049e6f23858b38e00de8b060db903e62`
- [全支扩张校准面积稿 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/calibrated_area_clusters_in_full_branch_suspensions.tex>) `43610a9fb75402e15fc9da611cf81234b79ee89c7a00236a3af536ad6faece6a`
- [全支扩张校准面积稿 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/calibrated_area_clusters_in_full_branch_suspensions.pdf>) `27f83184289190c3760c5129ac5de24fc43c375420328b53c942643fc0cd7f95`
- [同尺度数论作者回执](<v215_comparable_radix.md>) `59b0d709409070438bf20a8c22600106a4047d79ac8d2dcb957c6ecf9075b682`
- [同尺度数论精确复算](<v215_comparable_radix_replay.py>) `e7d29b7dcaab8b6791be013d583dc3847b1dbe5321b9c78e53e6a9fac151a9a0`
- [概率柱密度及物理窗独立审读](<v215_full_branch_roof_audit.md>) `e16e67cd611a079a73edcc888ad36cca3b27ad01c664e71d7c2aae7f3fd4f3bb`
- [概率柱密度及物理窗复算](<v215_full_branch_roof_replay.py>) `a5a2b84458b59226667cb20201536602d597441e402043c75904bc8dfb561601`
- [概率粗路径及双层删缝独立审读](<v215_full_branch_joint_rough_audit.md>) `01954f30a2c173e696767ab3f57cb00e22775ad99e917c99e0beb456f9929d29`
- [概率粗路径及双层删缝复算](<v215_full_branch_joint_rough_replay.py>) `b1fca13232dd12c83f02370397e65b6964a2330612e91dcd23d132d59ed9c9e5`
- [真实高字相对均方原稿](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/typical_high_words_in_sparse_short_chen_windows.tex>) `51a455582165f3ec3b21c52199aec8a0aeefa3db550f46cd47f4745ca4f4e571`
- [稀低类真窗原三臂](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/sparse_low_and_separated_high_words_in_short_chen_windows.tex>) `478c9f244af88fb4c6fe7e6b221824b1d10b0acd1ac84fe59aa805d64a6339b6`
- [真中位行和原正括号](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/additive_middle_digits_in_short_chen_windows.tex>) `cf63ec5117d853a06612284014f80b9578e0a9f27e25bb877879858729ae3f90`
- [依赖悬浮的物理观测](<../../新论文成稿2/弱依赖驱动的粗路径极限/physical_time_tail_clusters_in_dependent_suspensions.tex>) `65e118a5bbacf8574be05073059f6c926b61b9256c439f7e8e7e440f7bbbb7d4`
- [加倍悬浮真实校准面积](<../../新论文成稿2/弱依赖驱动的粗路径极限/observed_area_clusters_in_a_doubling_suspension.tex>) `bc8ef2233ce0ed5f6448878b8d78954915f0259830fa3052052abdd05d51c343`
- [原区块的有序稳定面积](<../../新论文成稿2/弱依赖驱动的粗路径极限/window_calibrated_stable_area_with_ordered_clusters.tex>) `4f8ecec0afc1e00dbd3f58d319840ffc4e28810ad5478a4b14931809f99ace5e`
- [三点窗原总体校准](<../../新论文成稿2/弱依赖驱动的粗路径极限/window_calibration_of_stable_area_compensators.tex>) `659da5e55099a02909ab61373b674d9d709b83237476775ab572f6961fc79399`
- [第 13 篇现行有限记忆输入](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.5.0.tex>) `110d506f692ce44a735ba462ea753c67d87f8d9cefd72a5fe7373e8bb742e3ab`
- [原陈氏预算复算](<v200_short_chen_bracket_certificate.py>) `8362d964a7b034bbda1cfcb174fa944af40c62bdfe0aefa225871ce2cb576d3c`
- [统一换席复算入口](<../复算/verify_handoff.py>) `80c2a5976ce610a3442e80682fbe81680e20e13c75d98e173602240a5dd4830c`
- [上轮冻结回执](<v214_typical_words_and_doubling_area_换席复放.md>) `53b47b85cf86992cdbcc72ac276c92a0e466fdac156c8594935eae6c666781e8`
