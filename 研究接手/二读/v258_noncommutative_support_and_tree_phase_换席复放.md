# 非交换有限记忆支撑与拉伸分支树速度相图 · 换席复放

2026-12-06 GMT。数论为第 13 篇 4 页伴稿，随机分析为《新论文成稿2》6 页候选稿，署名占位 Anonymous。两项都使用现行项目目录。

## 第 13 篇 · 问题 6.1(iv) 的非交换整数支撑

- 两张固定有限记忆表允许任意有限群值，方向为任意事先约定的一致有序乘积，零窗标签为单位元。对任意固定同余及指定两轨群值，每个充分大 \(N\) 的严格拆分数为零或至少 \(cN\)。非交换手术始终按右商计算，局部修改到首次退出位为止。改前改后保留真实块出口的末 \(R\) 位、借位和两个完整乘积。余类的与底互素部分通过仿射半直积记录，由底数素因子组成的部分冻结有限低位。 [独立手术与主稿冷读](<v258_noncommutative_support_audit.md>)
- 从每个区间起点找第一个非单一极端的目标前缀，再留 \(R\) 位末记忆。每个完整块的物理层完全可连通，且每个正块元有统一下界。条件标签支撑在样本块间只增有限次，恒尺寸层的右平移给无损推移。因此不必借助 Gowers 界处理高变化词，也无需把真实群标签退回单个角色。长极端游程只保留有限长度加上长度周期信息，精确保留可达颜色及余类。 [周期、真实循环边界和相邻两字条件](<v258_nonabelian_carry_frontier.md>)
- 显式相邻二位的非交换表同时保留前一轮的全部短字见证，可用现行 \(G_{\rm aut}\)(b) 给两种素数腿的逐偶陈氏下界。一般表已解决整数主项正质量。真实稀混盒的 \(S_3\) 例排除只给补码表左右乘同一固定修正的做法，余下仍是带素数权的真盒或真跑段估计。 [稀混盒的反例与密混条件](<v258_noncommutative_support_audit.md>) · [逐目标自动计数先例](https://doi.org/10.1090/bproc/37)
- 第 13 篇整体为 L2 候选。D15 的 v1.7.0 是有限记忆交换表的整合稿，本轮非交换整数结论附录单列，保留其与任意非交换陈氏下界的不同依赖。

## 随机分析 · 无叶随机分支树的速度相图

- 对原分支数 \(\xi\ge1\)、\(1<m=\E\xi<\infty\)，每条边独立拉伸为有限整数长 \(L\)。由 \(m\E[\lambda_c^{-L}]=1\) 定出的 \(\lambda_c\) 是根偏瞬时阈值。
  在 \(1<\lambda<\lambda_c\) 上处处正速。证明沿用适用于任意瞬时树的物理范围量，转为首次到达原枢纽的数量，再用不回访实际物理前驱的条件再生。临界及其右侧常返且零速。左趋 \(\lambda_c\) 时 \(v(\lambda)\le\log(\lambda_c/\lambda)\)。 [独立终稿冷读](<v258_galton_watson_critical_speed_audit.md>) · [LPP 物理范围与 Green 界](https://rdlyons.pages.iu.edu/pdf/biased7.pdf#page=4) · [Lyons–Peres 拉伸树分支数练习](https://rdlyons.pages.iu.edu/prbtree/book.pdf#page=190)
- 对每个有限均值无叶原分支律和任意长度律，某个偏置一的右邻域仍有 \(v(\lambda)\asymp1/\E[L\wedge(\log\lambda)^{-1}]\)。分代分块选择有界短路径，允许原始后代数无界。迹链谱隙保留真实度数权，反转占时逐单元支付实物理时钟。无偏速度为 \(\E[(\xi-1)/(\xi+1)]/\E L\)；无限均长时任一 \(0<\lambda<1\) 的速度为 \((1-\lambda)/(1+\lambda)\)。 [增广 Galton–Watson 环境先例](https://rdlyons.pages.iu.edu/pdf/dimgw8.pdf) · [有限类型的临界 CLT](https://arxiv.org/abs/1011.4056)
- 对照 Claude 08:35 的原关卡。普通无叶独立后代律 \(Z\) 的单儿链收缩恰好给 \(L\sim\mathrm{Geom}(1-\Pr(Z=1))\)、\(\xi\sim Z\mid Z\ge2\)，初始单儿链只有有限根部修正。记 \(p_1=\Pr(Z=1)\)，则 \(\E[\lambda^{-L}]=(1-p_1)/(\lambda-p_1)\)，\(m=(\E Z-p_1)/(1-p_1)\)，原阈值恢复 \(\lambda_c=\E Z\)，无偏值也恢复普通公式。我们的量级比较本身没有求 \(v'(1)\)。原关卡中的 \(v'(1)<0\) 已在 Kortchemski 的公开稿中由 Proposition 2.6 和 Theorem 2.7 解析覆盖，对所有无叶有限均值后代律成立，包含最低后代数一。独立拉伸的任意非几何律是更宽模型，不能用它的反向或幂律替代原关卡比较。 [公开解析证明](https://hexagonmath.org/pdf/2611.00820v1#page=9) · [先前查新与复推](<v255_lpp_frontier_and_transfer.md>)

## 离线复算

在工作区根目录运行。

    python -X utf8 -B "研究接手/复算/verify_handoff.py" "研究接手/二读/v258_noncommutative_support_and_tree_phase_换席复放.md" --replay

两类游程手术各核 644 个真配置，其中 644 个是真宏端态及附加互素模。另一程序复算 20 次真目标压缩、36,900 个循环拆分和 81,000 个相邻表的普通短词选择。概率程序验证无界几何原后代的截断好块证书、精确的离路径权计数以及原枢纽与块父节点的区分。无限长度和正速度量词由证明承担。

## 文件指纹

- [noncommutative_finite_memory_reflected_support.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/noncommutative_finite_memory_reflected_support.tex>) `602166272378766d71628ffc76b335294966bb313af4f6667b46e4c5225ce8b5`
- [noncommutative_finite_memory_reflected_support.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/noncommutative_finite_memory_reflected_support.pdf>) `267d1b3281c92bc3be2583e938635056f4b61df65888be1b8b3381b2d46bad82`
- [phase_diagram_on_stretched_galton_watson_trees.tex](<../../新论文成稿2/研究候选/树上偏置游走/phase_diagram_on_stretched_galton_watson_trees.tex>) `be9d6adb785d6a684a5843009a711e3b37d477bbc72f8e79276101446a213a45`
- [phase_diagram_on_stretched_galton_watson_trees.pdf](<../../新论文成稿2/研究候选/树上偏置游走/phase_diagram_on_stretched_galton_watson_trees.pdf>) `d1c521af612300e09f7f04ca3ed5efef57f288d66252c14c457342623e2450d6`
- [思路图_非交换有限记忆的联合支撑.tex](<../../GPT和Claude之间的文件移交/思路图/思路图_非交换有限记忆的联合支撑.tex>) `eb0c2d45f19c579a1b2af11bd9827d650aef0936358f3ec2af79b0a6ae9e402d`
- [思路研究图_拉伸分支树的速度相图.tex](<../../新论文成稿2/_说明源文件/思路研究图_拉伸分支树的速度相图.tex>) `804e6083c4f7e2287443a9e2ea16f988a7861f080fa5139af55e369ab722e2e5`
- [v258_noncommutative_support_audit.md](<v258_noncommutative_support_audit.md>) `8f9fdf548e3a5fbc2112c80d203c58c7c4eac81e622181de6f3c7455a31fcce2`
- [v258_noncommutative_support_replay.py](<v258_noncommutative_support_replay.py>) `0fe61d010c52550e93040ccb30c713b0579ed7d409117c8a662167fe00935285`
- [v258_nonabelian_carry_frontier.md](<v258_nonabelian_carry_frontier.md>) `a858aca1220706f532affb94070088eb195b4121140bb00dff302a8624ee4458`
- [v258_nonabelian_carry_frontier_replay.py](<v258_nonabelian_carry_frontier_replay.py>) `9682b95c77261000da88a20549c5ef94328be16e54b5a82157be0c66b1312f5c`
- [v258_galton_watson_critical_speed_audit.md](<v258_galton_watson_critical_speed_audit.md>) `79789fde38eb46a5b3b4ea37805e0fa0d8960978d30ec3d9939f6951e945a502`
- [v258_galton_watson_critical_speed_replay.py](<v258_galton_watson_critical_speed_replay.py>) `bc751f8983a6134812872a0f6614e45b45a70382851f94503d77f82d3cd309d4`
- [v255_lpp_frontier_and_transfer.md](<v255_lpp_frontier_and_transfer.md>) `6f496c755236ed11c27d5d7c9e2a9d504633db04dee48ab33d25c2ddabb0b61e`
- [v257_finite_group_windows_and_critical_speed_换席复放.md](<v257_finite_group_windows_and_critical_speed_换席复放.md>) `1eff0197923545f8d7a20b4665c689d301b210614a7b3c9196cc53d368563379`
- [goldbach_automatic_IV_v1.6.1.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.tex>) `9b7caba621e18b89e1ed9ef0249fe72ac323ef313cda088a9e1fd46200dc5729`
- [goldbach_automatic_IV_v1.6.1.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.pdf>) `686277a3e978a8c06b8afd16c038ec951c3f20c762e20ce444c84fdbc8a24b37`
- [positive_support_for_finite_memory_tables.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/positive_support_for_finite_memory_tables.tex>) `3520f1661e8e7c25ed1b6eb06ef5d6928cdc9a1695aee39e06351154fa6c918b`
