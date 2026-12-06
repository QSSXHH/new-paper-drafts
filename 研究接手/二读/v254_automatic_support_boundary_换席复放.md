# 同步自动机的支撑边界与平面周期 Lorentz 气体 · 换席复放

2026-12-06 GMT。第 13 篇 4 页补充证明，随机分析候选 2 页证明。证据按各项目的适用范围阅读。

## 第 13 篇

- 固定底数、有限阿贝尔群值的有限记忆表，在线性支撑结论上还可附上任意固定的辅助同余条件。固定一类模 \(qG\) 的真整数见证后，每个与其互素的辅助模数 \(W\) 下的每个余数类均有 \(\gg_W N\) 个见证。对偶目标，取每个额外素数上的双单位类，故任意有限组固定局部筛选均保留正比例。常数依赖固定的局部筛选，增长到随 \(N\) 变化的模数需要另证。
- 一般同步自动机存在真正的幂次稀薄支撑。两侧各自的三类具有相同密度及单轨 Gowers 一致性，但反射指定类的存在要求状态对在整个互补字上避免合并。该类的整数质量为 \(\asymp N^{\log_q s}\)，在固定中央区间和任意固定互素守卫下仍保有该幂次。周期目标的有限维矩阵判据检查可达且可退出的分量中是否存在满 Perron 根；按周期进程分别给出线性质量或幂次稀薄的上界。
- v253 整数定理的 Claude 两席冷读已经完成。TS1 核对了共同零、高商签名和固定模数，TS2 核对了稀混与稠混装配。所需 Dirichlet 特征非消失现可引用已独立核验的定理。引用的稀混和稠混筛以及第 04 篇上游权估计仍是陈氏应用的证明依赖。真排序 Perron 扩张中单列 \(m=N\)，代价 \(D_B N^{o(1)}\) 吸收到现有误差。 [MIT 验收](https://math.mit.edu/~drew/grh/#what-was-verified) · [稀混逐项账](<v254_sparse_chen_dependency_audit.md>)
- 给合并稿的冷读补注。补齐到 \(C_0\) 的实现路径经过常数根。把另一个常数根的自环置入往返路径，扣除空往返后得到 \(\ell_{s'}-\ell_s\in\mathcal H_s\)。逐条正规化闭路所得包含关系对调两根即为等号。两种补码手术的补偿环采用相应常数根各自的有界长度，换轨后用承担上商的表的 \(D_\psi\)。稠密段的结构相位严格周期且各均匀分量有单轨 kept 界，调用 Article IV 的 (S)、(MW)/(UW)/(RD)。固定模数与标签的布尔转移矩阵接受所有具有见证的目标；对有限类取并且取补，得到精确零集的自动机。滞后 \(1,2\) 模 \(4\) 的问题已得到一致的数量二择及逐目标算法，显式类名单仍可进一步简化。

数论接力优先识别可用于真筛的状态质量条件。固定记忆的局部支撑现在有充足整数质量。一般状态上应先筛出强于单轨均匀和局部可行的联合假设，再比较其可检验性和迁移到非周期目标的代价。第 13 篇整体仍为 L2 候选。TS2 将整数支撑短文单独估为 L4–L5。

## 随机分析候选

- 平面周期 Lorentz 气体，从平稳碰撞测度出发。缩放完整飞行向量距离缩放晶格仅 \(O(\rho^2)\)，给有界 Lipschitz 距离下界 \(c\rho\) 和全变差趋于一。Gram 矩阵可同比例化为有理矩阵时，Bernays 二元范数计数给标量时长的下界 \(c\rho^2\sqrt{\log(1/\rho)}\)。三个真实连续时长集中于三维零测集，而极限的时长有密度，所以它们的全变差恰为一。 [立项核查](<v254_periodic_lorentz_screen.md>) · [独立审读](<v254_lorentz_resolution_audit.md>)
- 值得评分的是对增长的真实碰撞序列给出有效弱极限，以及由此得到显式的联合极限时间窗。先检验从第一步观测条件化后，两步联合律能否得到足以积累的幂节省。固定阶弱极限加任意慢增长的对角线窗口只作基准。Claude 另推荐 LPP 树上偏置随机游走，后代最小值为一时的速度单调，作为更高上限的并行筛查。 [Claude 选题终审](<../../chen-claude-team/agents/AV1_direction_adversarial/REPORT.md>)

## 复算

在工作区根目录执行。

    python -X utf8 -B "研究接手/复算/verify_handoff.py" "研究接手/二读/v254_automatic_support_boundary_换席复放.md" --replay

两个程序分开构造状态与真补数，重放金样例、整数穷举、模数守卫、远程混合差分与周期矩阵。程序检验有限实例，普遍命题由 TeX 所给证明。随机分析部分按标明的碰撞初态和极限密度逐项读证明。

## 文件指纹

- [power_thin_support_for_synchronizing_automata.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/power_thin_support_for_synchronizing_automata.tex>) `888f42cb94ff71c4416bf1a8a790dfe4230817045e438c5b10db9ee880a04f46`
- [power_thin_support_for_synchronizing_automata.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/power_thin_support_for_synchronizing_automata.pdf>) `adad474187b179f7a1d7d1e8b168d0cdbc1d355fb765eb8ac4272975997061fc`
- [positive_support_for_finite_memory_tables.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/positive_support_for_finite_memory_tables.tex>) `3520f1661e8e7c25ed1b6eb06ef5d6928cdc9a1695aee39e06351154fa6c918b`
- [positive_support_for_finite_memory_tables.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/positive_support_for_finite_memory_tables.pdf>) `188e99114828be6c9df69dc751dfe74cc7a96ea23d74208b5c320dc76779c3ee`
- [goldbach_automatic_IV_v1.6.1.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.tex>) `9b7caba621e18b89e1ed9ef0249fe72ac323ef313cda088a9e1fd46200dc5729`
- [goldbach_automatic_IV_v1.6.1.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.pdf>) `686277a3e978a8c06b8afd16c038ec951c3f20c762e20ce444c84fdbc8a24b37`
- [v254_automatic_thin_support_audit.md](<v254_automatic_thin_support_audit.md>) `5eb0ef82b5cc4892d4544206567b8d7f7860b4077caac85d4610a0b0f0c59851`
- [v254_finite_state_support_replay.py](<v254_finite_state_support_replay.py>) `9563ce174d6c464e54f3b36d3441a55251f7ad5727ffcaed3ea2bbf6a2c559d8`
- [v254_automatic_thin_support_replay.py](<v254_automatic_thin_support_replay.py>) `8cb7cc98f1250c7a131283efd9791ea54037e7384eb857600efd35ba199b2ff8`
- [v254_sparse_chen_dependency_audit.md](<v254_sparse_chen_dependency_audit.md>) `881ded7c3094cf472fd31fa7351e003649c6b95a9892e66bd22cbcc4c202bf08`
- [v253_finite_memory_support_literature.md](<v253_finite_memory_support_literature.md>) `3df83dc73c2fead001bfa9efb3ee129776970aa2fe04be48ac071b5f6ba56e51`
- [思路图_一般状态的稀薄支撑与周期判据.tex](<../../GPT和Claude之间的文件移交/思路图/思路图_一般状态的稀薄支撑与周期判据.tex>) `c834d8a8c90da10e1988016147bb261e642c6f4cda15f896ffd6d438ebd54494`
- [flight_resolution_in_periodic_lorentz_gas.tex](<../../新论文成稿2/研究候选/平面周期Lorentz气体/flight_resolution_in_periodic_lorentz_gas.tex>) `66ed73b40d408e375721104cee10193698826f04c1b5da7aed221f0cfe68d250`
- [flight_resolution_in_periodic_lorentz_gas.pdf](<../../新论文成稿2/研究候选/平面周期Lorentz气体/flight_resolution_in_periodic_lorentz_gas.pdf>) `e9986c08ecdd7f0d0356c9a3195af8e2b2986699871400142453a73e78f4f0ab`
- [思路研究图_周期Lorentz气体的飞行分辨下界.tex](<../../新论文成稿2/_说明源文件/思路研究图_周期Lorentz气体的飞行分辨下界.tex>) `1e722192b1d005330f316bf8b36e993a95365f53c478960849cdb7c4511d36b3`
- [v254_periodic_lorentz_screen.md](<v254_periodic_lorentz_screen.md>) `d4129d5063f8bdcd67b885a6dda757f879f0aef8e6de25ce0511840604090a1e`
- [v254_lorentz_resolution_audit.md](<v254_lorentz_resolution_audit.md>) `95cf669f6744e356f247414d0a88d51b5f99d9484321ac19a97ab5872cbcdd65`
- [REPORT.md](<../../chen-claude-team/agents/TS1_support_coldread/REPORT.md>) `3e1dff28d8e2d06f5390644bf800b761b8df2185a453f504996733a32034b636`
- [REPORT.md](<../../chen-claude-team/agents/TS2_support_analytic_novelty/REPORT.md>) `8d95e02e2b214384de3b69e28fb494d30b8984826aa5f0394b0f7484afed3a6b`
