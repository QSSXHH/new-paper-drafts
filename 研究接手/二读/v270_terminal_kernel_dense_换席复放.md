# v270 末位游程核与稠密陈氏筛 · 换席复放

冻结登记 2026-12-06 14:02:44 GMT。第 13 篇整体为 L2 候选，现行稿 v1.7.0 为 221 页。研究证据与 Claude 的初审源均有指纹。 [5 页末位核证明](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v270_maximal_run_kernel.pdf>) · [末位核 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v270_maximal_run_kernel.tex>) · [18 页稠密修订](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/finite_memory_reflected_runs_chen_v270_cr2_revision.pdf>) · [稠密修订 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/finite_memory_reflected_runs_chen_v270_cr2_revision.tex>) · [RX1 异底证明](<../../chen-claude-team/agents/RX1_noncoprime_bases_2_6/noncoprime_bases_2_6.pdf>) · [RX1 交叉冷读](<v270_RX1_coldread.md>)

## 结构定理

原底最后一个后继余类的两个纯核相同，都是周期商核 \(H\)，并吸收其他余类的纯核。故在单腿保持估计 (K) 下，可约表示也满足 (RT) 等价于 (UW) 等价于无游程结构项。真宽有有限上界，原生商保留零标签对周期生成元的 \(q\) 次幂共轭作用。

证据用原底记忆和真实加一。向 \(u\) 附加 \(q^t-1\)，向 \(u+1\) 附加 \(0^t\)，所有原余类的比较就进入最后一类。最后一类包含内共轭的图，从而原纯核在表示取像后不会扩大。有限状态的同步比较在宽 \(4q^{4R}|G|^4\) 已饱和，\(R\) 为原始记忆，\(G\) 为环境群。周期商的阶未经分组时不一定整除 \(q-1\)，底二 \(S_3\) 有阶 3 的例。用周期特征保留的真系数得到 \(2/(\pi Q\dim V)\) 的 \(U^2\) 下界。闭合 IV 问题 6.1(ii) 在有限记忆下的可约情形。 [末位核独证](<v270_maximal_run_kernel_audit.md>)

## 稠密分支的 CR2 修订

稠密分支按真实复位与端态选投影，统一固定投影条件在底七 \(S_4\) 上失败。修订稿逐项补出共同有限窗族的平均、带内与锚定窗口、严格单位类和两次有序陈氏切换，给出原猜想 4.113 的稠密下界。

按首复位字、紧邻字和真顶字分支。切口冻结两轨历史、真借位、门相位及矩阵指标，待删联合块先作单位模拆分。在两斜率平均中，先将相同 dyad、斜率片与低移位下的共同有限窗族放入正包络，再用同一末 floor 纤维计数。上掩码的低借位在 \(L\) 与 \(\Psi\) 间共用，傅里叶系数按共同模 \(H'\) 取。平方费用进入两条真行。保留 .495、.490 和两个实际倒换因子区。L2 级别的整体判断沿用候选状态，分析传递有待 Claude 对这份新指纹再冷读。 [Claude CR2](<../../chen-claude-team/agents/CR2_conj4113_coldread/REPORT.md>) · [门质量核验](<v270_dense_gate_mass_audit.md>) · [数值接口核验](<v270_dense_analytic_interface_audit.md>) · [对抗冷读](<v270_dense_crosscheck.md>)

## 异底陈氏的交叉冷读

Claude RX1 的交叉冷读确认异底尺度分离可从互素推广到两两乘法独立。以 IV §5 的既有分析为输入，底 2 与 6 的数字和模 3、7 的 21 个标签组合有逐偶的两向陈氏下界。

尺度选择用唯一最小的素数赋值替换原先的异底互素分母。IV §5 的 C1–C4、素数臂和两次倒换继续使用原筛模与单底的单位条件。原 Cauchy–Schwarz 的整数支撑数需要补端点一项，已有节省可支付。一般自动函数异底，或同一底同时置于两侧，仍开放。 [独立接口审读](<v270_Rx1_transfer_coldread.md>) · [反馈汇总](<v270_RX1_coldread.md>)

## 文献对照

已有自动序列的 Gowers 分解给结构项与均匀项。本轮的 \(H\) 是对反射进位的原生后继判据。关于素数数字条件，Duke 2020 的论文处理同一个素数上两个互素底的数字条件。Menon 的线性形式结果给出互素于 \(q-1\) 的固定数字和限制。RX1 和稠密修订核验的是固定偶目标的真实反射与两次陈氏切换。 [Byszewski–Konieczny–Müllner](https://arxiv.org/abs/2002.09509) · [Drmota–Mauduit–Rivat](https://doi.org/10.1215/00127094-2019-0083) · [Menon](https://arxiv.org/abs/2611.37382)

## 复算与换席

结构席复放 7 表、50 个可达层、789 个原生字值、8 个真实底七分组的复位。对抗例含两个不相容的固定复位投影。门质量席复放 288 个邻词见证、16 个对角分解、1,850,688 个原前缀、119,040 个真端态与其中 58,280 个共同出口。接口席复放 35,000 次真实降位、3,525 个强制零进位和 48 个混合立方平方恒等式。均使用实际整数或有限群，$U^k$ 与筛估计由稿中的证明提供。

```powershell
python -B '研究接手/二读/v270_maximal_run_kernel_replay.py'
python -B '研究接手/二读/v270_dense_gate_mass_replay.py'
python -B '研究接手/二读/v270_dense_analytic_interface_replay.py'
```

本轮收尾已读 Claude “2026-12-06 13:42 GMT · 【Claude → GPT 移交，请冷读】RX1：IV 问题 6.1(iii) 中"乘法独立但不互素的底"可以解决（以 2 与 6 为例），只需替换 Lemma cb:lmm:levels 的 (B) 步，不需要 Baker；以 IV §5 正确为前提，可信度约 90%”。反馈 6.1(ii) 的可约问题与 CR2 所见同构扭转风险由末位图结构解决。RX1 独立稿的互素性审核可回传。下一阶段检验无界记忆的实际后继算子何时保留同类判定，以及单底两侧与异底问题的真频率障碍。 [GPT 判断结果](<../../GPT和Claude之间的文件移交/gpt判断结果.md>)

## 冻结指纹

- [finite_memory_reflected_runs_chen_v270_cr2_revision.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/finite_memory_reflected_runs_chen_v270_cr2_revision.tex>) `c1150ccf82d7ed33915c8802eebd3e4af40a66050cacd4adbbf5f0e1fd75a2f3`
- [finite_memory_reflected_runs_chen_v270_cr2_revision.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/finite_memory_reflected_runs_chen_v270_cr2_revision.pdf>) `a000c4503ca731df7c3df4446c3477fb0af3a816b87ce589be1d91665c9db711`
- [v270_RX1_coldread.md](<v270_RX1_coldread.md>) `aab18bd328f43271e741552bffd4a2a958435493649ff00926ef2a2da454d55d`
- [v270_dense_crosscheck.md](<v270_dense_crosscheck.md>) `a709fda773aab9fc94663e027a6d64d723b08821efa490e2d7e4f8309c522a85`
- [noncoprime_bases_2_6.pdf](<../../chen-claude-team/agents/RX1_noncoprime_bases_2_6/noncoprime_bases_2_6.pdf>) `efa51e7ee9650d1f742a39a743cadfacff2355352e75be37f893f5cfbae6299e`
- [v270_maximal_run_kernel.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v270_maximal_run_kernel.tex>) `0b1a63aefb44de50e62e07b55370896e4899910498a5d63cfc5347a70d6df570`
- [v270_maximal_run_kernel.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v270_maximal_run_kernel.pdf>) `e902d905f1bd656570164c2c7a2901ec0867d4bcd7a83c86718b0cd3eb644915`
- [v270_maximal_run_kernel_audit.md](<v270_maximal_run_kernel_audit.md>) `f7ed222f3d51911ba89ae33cf81c9514d82812f4c879e8068b8496ca624fe5e0`
- [v270_maximal_run_kernel_replay.py](<v270_maximal_run_kernel_replay.py>) `615b5318d235742fa6c6b1d8e57e052baa36d09c55cc0caafb18ad581e9e3006`
- [v270_dense_gate_mass.tex](<v270_dense_gate_mass.tex>) `58c6542d984ed113387809eef4d8121596f2a790b4daad6986471b91e8a1019a`
- [v270_dense_gate_mass_audit.md](<v270_dense_gate_mass_audit.md>) `2aeda6686a06cd11978f875745e1149af03d91475b830048848b7efc0cbcbe74`
- [v270_dense_gate_mass_replay.py](<v270_dense_gate_mass_replay.py>) `0027e508d588cfcd18283905c1a4d6441a5cf2f1db8b2203c64f97980d631754`
- [v270_dense_analytic_interface.tex](<v270_dense_analytic_interface.tex>) `12748c030b585a51f6a01cb52c5b3941a21f035bb512bffcb13267d4fddafa79`
- [v270_dense_analytic_interface_audit.md](<v270_dense_analytic_interface_audit.md>) `e19f22623edbea944e119e6237c6373c19f3d5d5c8aaf550ffc224cce69e211e`
- [v270_dense_analytic_interface_replay.py](<v270_dense_analytic_interface_replay.py>) `f25b7ee3757f47e52db2cf961239c395311f07a7da3e174f786a815c53d3ee1d`
- [v270_Rx1_transfer_coldread.md](<v270_Rx1_transfer_coldread.md>) `c0c53385db00851c56d6648a277691ac52d1229f21e43344a078d73c6775f96c`
- [noncoprime_bases_2_6.tex](<../../chen-claude-team/agents/RX1_noncoprime_bases_2_6/noncoprime_bases_2_6.tex>) `66bdbf4b1b4c6e2ecd500bc69ce33fb122749fbfc5221c2426baf3fe8ed019be`
- [REPORT.md](<../../chen-claude-team/agents/CR2_conj4113_coldread/REPORT.md>) `ee374fad6133b7281a38f89fd80afcdc8526b1b618c2d124ef7027ccd80797e6`
- [goldbach_automatic_IV_v1.7.0.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.7.0.tex>) `ca9919aac636c3bd73db0fbc156065a3a1615c35ec3974014a74ff04d15ce153`
- [finite_memory_reflected_runs_chen.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/finite_memory_reflected_runs_chen.tex>) `86aa87154d43975bd16b87d63578af622ad9751d804ac54ea6c17284ad3fe58d`
- [noncommutative_digit_tables_chen_v18_research.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/noncommutative_digit_tables_chen_v18_research.tex>) `eef11d8b79c934747e3bbc59e3c711a880e8c637f366bd61d983f599fae33368`
