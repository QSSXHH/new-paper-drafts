# 真反射窗口的有限判定与随机长管时钟 · 换席复放

2026-12-06 GMT。数论放第 13 篇研究记录，随机长管证明放《新论文成稿2》的树上偏置游走候选。

## 第 13 篇

- 真反射立方体逐位读入给随机矩阵标量。取相应词长的最小可观测商后，固定阶数的变化衰减等价于真面与上一数字组成的游程图无环。无环给有效指数衰减，有环给变化数无界且范数有统一正下界的真窗口。游程闭包包括极限，固定有限长度扫描会漏掉趋近边界的长游程。 [独立冷读](<v255_cube_run_decision_audit.md>)
- 合底为 \(q^t\) 时仅用 \(t\) 整除的上下文。列、行可观测空间由 Gram 算子的幂代数控制，其最终周期来自非零特征值的根单位比。给定最小商后，Hahn–Banach 等号把面转移约到布尔支持。按词长算支持字的 \(0,1,\ge2\) 三档，联合两周期，判定全部可用合底指数。量词覆盖每个固定阶数及任意给定有限阶数表。统一覆盖所有 Gowers 阶数仍是一项单独的数学任务。
- 固定合格底 \(11\)，两侧单轨的非平凡角色有 Gowers 幂节省，目标 \((37)^{K/2}\) 反射的真 kept \(U^2\) 仍为常阶，直接否定 6.1(i) 所问固定合格底的普遍 (CW)。取 \(6\mid K\) 时指定类有恰好 \(4\cdot6^{K-1}/9\) 个严格单位拆分，另加固定守卫仍可保幂次。奇次合底同样失败，偶次合底把此目标变成中间常值字。 [构造及有效群扩张](<v255_mixed_target_support_audit.md>)
- 非周期支撑有长度 \(h\) 的块成本，上下指数误差 \(O(1/h)\)。对有正比例变化的显式 \(5\) 进目标族，带终态条件的薄类有 \(D_N\asymp5^{K-L}L2^L\) 个严格拆分。保留真中段，且固定的位置预算满足第 13 篇数位箱定理时，两向均有 \(\gg D_N/\log^2N\) 个 \(p+P_2\) 表示。终态条件的结构项以及第 13 篇的筛依赖须保留。 [非周期支撑与筛接口](<v255_joint_automata_support.md>)
- 供 IV v1.7.0 合并阅读。第 7036–7037 行的 Thue–Morse 示例应读为单个常值目标 \(c=2^\rho-1\) 的窗口范数为一，按 \(c\) 平均的结论由原引理给出幂衰减。原平均不等式的 Cauchy–Schwarz 证明成立。第 6.1(iv) 的 v253、v254 输入沿用原指纹，v255 单列 6.1(i) 工具、反例与真薄类应用。 [上一轮冻结输入](<v254_automatic_support_boundary_换席复放.md>)

最近方法先例是单轨 Gowers 状态递推、随机矩阵共识的面格判定，以及自动集计数。新增是 **真实反射的可观测标量及带游程代价的判定**，包括跨任意合底的有效周期，及链接到显式非周期陈氏薄类。第 13 篇整体继续作为 Level 2 候选。以此工具验证现行筛未覆盖的一族自动条件，是下一项可检验的增量。 [BKM](https://doi.org/10.19086/da.75201) · [Chevalier–Hendrickx–Jungers](https://doi.org/10.1016/j.sysconle.2017.05.001)

## 概率与查新

- 纠正此前对 LPP 单调性的状态判断。2026-11-21 的 Kortchemski 预印本 Theorem 1.1 覆盖所有无叶有限均值的独立后代律，包含最小后代数为一。其 \(\lambda=1\) 判号已解析完成。公开 Lean 库目前的总定理接入两份区间证书，作者记录明确整环境尚未经独立内核复演。早期登记的条件式和现行完整版本有区别。 [公开全文](https://hexagonmath.org/2611.00820v1) · [作者核验](https://github.com/igor-kortchemski/monotonicity-speed-biased-random-walk/blob/main/docs/VERIFICATION.md) · [本轮查新](<v255_lpp_frontier_and_transfer.md>)
- 由两条短支路和一条独立随机管长 \(L\) 组成的树，以首次到达为基准计费。固定 \(1<\lambda<2\)，\(r_L=(\lambda-1)/(\lambda^L-1)\)，相对无限管模型的速度误差为 \(O_\lambda(\mathbb E[Lr_L])\)。只需管长几乎处处有限。马尔可夫后代取几何管长，均值矩阵全正，在 \(\epsilon=1/1024\) 给严格倒序 \(0<v(1)\le8/1025<1/99\le v(3/2)\)。已有 LPP Example 2.2 的确定型不可约反例。新证明的贡献是随机两型及管长到速度的定量比较。作为三页工具试件归档。 [独立时钟审读](<v255_two_type_trial_clock_audit.md>) · [LPP 原例](https://rdlyons.pages.iu.edu/pdf/opentree5.pdf#page=3)
- 选题回查按原问题题名、多个术语和原稿所附代码版本进行。原交接主要跟踪 arXiv，已覆盖原问题的两份手稿来自 Hexagon。收到 07:10 的选题交接后将已解范围与真正可迁移的相关树问题重新对齐。

## 离线复算

在工作区根目录运行。

    python -X utf8 -B "研究接手/复算/verify_handoff.py" "研究接手/二读/v255_reflected_windows_and_trial_clocks_换席复放.md" --replay

真反射循环立方体和整数补数由独立路径重算。概率复算检查吸收时间和速度常数的有理数恒等式。通用面图的终止和任意合底量词由论文证明，复算脚本检查小维输入和真实 \(q\) 进卷积边界。

## 文件指纹

- [finite_tests_for_reflected_automatic_windows.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/finite_tests_for_reflected_automatic_windows.tex>) `40d2d173c9a32eb4d4a66c98a5a3d2df8b8d4d42242f7b6a4e8f7eae29826c91`
- [finite_tests_for_reflected_automatic_windows.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/finite_tests_for_reflected_automatic_windows.pdf>) `cde9abcf048850c54fd5de9699eeb1031f01dbec66d54ae12b278d9abb5a6776`
- [random_pipe_trial_clocks.tex](<../../新论文成稿2/研究候选/树上偏置游走/random_pipe_trial_clocks.tex>) `89dbbaea65bb23df165f6d35e059f59af09350e52302ce5e5c9f004cbadc9e36`
- [random_pipe_trial_clocks.pdf](<../../新论文成稿2/研究候选/树上偏置游走/random_pipe_trial_clocks.pdf>) `a2ed602ae28754590969b8a8a706cd0be3841bd0b6568b8d130016e7d0166d97`
- [思路图_真反射窗口的变化判据.tex](<../../GPT和Claude之间的文件移交/思路图/思路图_真反射窗口的变化判据.tex>) `e9fb992c4a22f00c31097403e4105488478385d1ce843dc5392a0ca3ca152416`
- [思路研究图_随机长管的停留时钟与速度.tex](<../../新论文成稿2/_说明源文件/思路研究图_随机长管的停留时钟与速度.tex>) `db9d73bbd4ba4c2755279fd573974d4d7db4f1a0f36b9f9154eaa37f52b27d76`
- [v255_cube_run_decision_audit.md](<v255_cube_run_decision_audit.md>) `beb33491bd94a71991ff9db44a757055b7c27c0b9cafaf7eb6bf61b534d2be3b`
- [v255_mixed_target_support_audit.md](<v255_mixed_target_support_audit.md>) `bba6140b91aec3ceeeb8446284bf759c20fc8b76b9967a8711ceef63f3884ef7`
- [v255_joint_automata_support.md](<v255_joint_automata_support.md>) `7bcdd4071efe9f2d5209b288443fcf212046b38ec0be7a905dde8b85b395810c`
- [v255_lpp_frontier_and_transfer.md](<v255_lpp_frontier_and_transfer.md>) `6f496c755236ed11c27d5d7c9e2a9d504633db04dee48ab33d25c2ddabb0b61e`
- [v255_two_type_trial_clock_audit.md](<v255_two_type_trial_clock_audit.md>) `a28b10cd011083a3395e8d765b7e7eca3b6e2381866107628aabd873e10d643f`
- [v255_reflected_cube_replay.py](<v255_reflected_cube_replay.py>) `bafd4055fde73e291f0f3467e77b289f56293474610a8a57f430d66c31e90b66`
- [v255_mixed_target_support_replay.py](<v255_mixed_target_support_replay.py>) `85aad2e6d71db929b5246054a3a847353eab027548436dbd0f2947eb2158b9c2`
- [v255_joint_automata_support_replay.py](<v255_joint_automata_support_replay.py>) `d7f081a93db1e8ddc809e154b144421e9f38968ce47d074d957802c324bbb85b`
- [v255_two_type_trial_clock_replay.py](<v255_two_type_trial_clock_replay.py>) `f65249041868138bfaa02e0ef67d5fd74592619084bede0246ab25f1aa47c684`
- [v254_finite_state_support_replay.py](<v254_finite_state_support_replay.py>) `9563ce174d6c464e54f3b36d3441a55251f7ad5727ffcaed3ea2bbf6a2c559d8`
- [goldbach_automatic_IV_v1.6.1.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.tex>) `9b7caba621e18b89e1ed9ef0249fe72ac323ef313cda088a9e1fd46200dc5729`
- [goldbach_automatic_IV_v1.6.1.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.pdf>) `686277a3e978a8c06b8afd16c038ec951c3f20c762e20ce444c84fdbc8a24b37`
