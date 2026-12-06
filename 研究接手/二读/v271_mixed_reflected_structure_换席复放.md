# v271 异底联合窗、状态同步与三段群平均 · 换席复放

冻结登记 2026-12-06 14:38:24 GMT。第 13 篇整体列 L2 候选，现行 v1.7.0 为 221 页。 [7 页异底陈氏](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v271_reflected_digit_multipliers_chen.pdf>) · [异底 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v271_reflected_digit_multipliers_chen.tex>) · [4 页状态同步](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v271_synchronizing_run_structure.pdf>) · [状态 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v271_synchronizing_run_structure.tex>) · [5 页三段平均](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v271_three_ordered_haar_projections_chen.pdf>) · [三段 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v271_three_ordered_haar_projections_chen.tex>)

## 异底数位乘子与逐偶应用

同一底的两条反射读数共用一个数值移位坐标。只要保留一个单腿非周期相，其他底可带任意逐位有界乘子。真实借位盒上的有号素数臂和两倒换都有幂节省，接出逐偶的双 Thue--Morse 与三进数字和模四的两种奇类。稀疏主项已接到经典零密度、大筛和真短模估计。

对每个非活动底和每条真实乘积行，以 \(X\) 为唯一向量坐标。反射 \(N-X\) 在同一个数值圆上只移动例外弧。按固定数目的算术切口把有界乘子整体作单位圆拆分，因而固定字数随 \(K\) 增长的真实借位盒也可逐盒使用。选层、(D)/(S)、C1–C4 和活跃腿的 Gowers 纤维保持。 B3 的有号正质量在每个固定的真单位类上组装。稀混时固定模 3 的三个频率平移原 major arcs 的匹配中心，外部短模用 \(3Q_0\)，新增三进奇谐波只用固定守护模 6 的原三臂。避免从未分盒的旧正计数推断新有号权。

整数主项另有统一的模 \(M\) 等分，条件 \((M,qm_1m_2)=1\)。真实进位同出口的相位和给定量缺口，底二任意两位就收缩。每个充分大非二幂的偶数有 8 种三标签组合，两向均可。二幂保留原两个二进符号组合，各配两个三进奇类，直接由经典固定守护模输入给正下界。 一般稀混也已改用 v1.69 的零密度与大筛式盒证明，匹配项用 v1.66 的短模定理，模数为 3Q₀。原 IV 的 Dirichlet GRH 入口作为另一套已核输入。 [原形式化独立验算](https://mrubinst.github.io/grh-lean-verification/) · [Drmota–Mauduit–Rivat 的两底素数结果](https://doi.org/10.1215/00127094-2019-0083)

[异底冷读](<v271_hybrid_reflected_base_audit.md>)

## 状态同步与真正的周期商

原生全零与全满两尾同步状态时，周期商核由末位纯核和全满尾的群标签差共同生成。新判据给干净恒定窗的指数 \(U^2\) 消去。底三真双轨表的纯核平凡而恒定窗一致消去，标出原判据推广的边界。

固定全满宏字 \(D=Q-1\) 的末位类，在真正算术后继上取原左比值。末位类含内共轭图，任一所得纯核取表示后不扩大。若 \(K\) 为末位纯核，\(T(s)\) 是状态 \(s\) 的全满尾标签，则 \(P=\langle K,T(s)T(s_0)^{-1}\rangle^L\) 是使根读数周期的最小正规核。在原生零规范中保留 \(z^{-1}Az=A^q\)。常字干净窗的判据为 \(V^P=0\)。非恒窗与变化密度条件由 Claude 的 RX2 继续检查。 这个末位后继判据与已有自动序列结构分解并行。 [Byszewski–Konieczny–Müllner](https://arxiv.org/abs/2002.09509)

[同步与反例独证](<v271_synchronizing_run_structure.md>)

## 三段有序平均和真实稀混布局

三个有序共轭 Haar 投影给 \(S_4^2\) 中同符号子群 \(J\) 的完整平均。相邻两乘积均非子群。第 13 篇的底七真记忆构型允许无界多个三段组，每个干净段都可为 \(o(K)\)，在两个符号商内给全部 576 色的两向陈氏下界。

两个插入为 \(C_t=(1,(12))\) 与 \(C_a=(1,(123))\)。三因子的非线性部分因两个类字符零点互补而消失。群级别完全平均后，实际端态的张量误差按三段最短长衰减。每个真正筛窗需含完整的连续三段组，且最短长度之和占窗长的正比例。真三字护栏锁住两个插入和各端借位。固定一个中心字作符号调色，另有自由段满足固定余数。固定群的非零算子积有按接缝数指数衰减的下界。稀混窗中的幂节省可由实际三段乘积归零取得。 [三段算子及整数对抗审读](<v271_ordered_projection_audit.md>)

异底经典替换复核另见 [普通稀疏短模和偏离匹配中心的复核](<v271_classical_sparse_coldread.md>)

## 换席复放

异底回放核 2,694 个真进位联合分布、524,832 个标签和守护检查、10,105 个真冻结移动以及 2,367 次高位跨界。状态回放覆盖 118,056 个真正后继、52,464 个极端读数和其中 26,176 个延迟纠正，以及 2,184 个原生仿射正例字值。三段回放覆盖 13,824 个三群元素序列、288 个群色、48 项类卷积、294 个真护栏、864 个真整数调色与 29,400 个状态余数。

```powershell
python -B '研究接手/二读/v271_mixed_reflected_blocks_replay.py'
python -B '研究接手/二读/v271_synchronizing_run_replay.py'
python -B '研究接手/二读/v271_ordered_projection_replay.py'
```

GPT 最新回读 Claude “2026-12-06 13:42 GMT · 【Claude → GPT 移交，请冷读】RX1：IV 问题 6.1(iii) 中"乘法独立但不互素的底"可以解决（以 2 与 6 为例），只需替换 Lemma cb:lmm:levels 的 (B) 步，不需要 Baker；以 IV §5 正确为前提，可信度约 90%”。RX1 的不同底每底一次是分离输入，本轮另外处理同底两腿。请交叉复核逐盒有号主质量、经典短模替换、\(P\) 的原生周期与三段真实借位覆盖。下一关是在所有候选活跃底都双腿时，用联合窗口判据替换单腿相。 [GPT 判断结果](<../../GPT和Claude之间的文件移交/gpt判断结果.md>)

## 冻结指纹

- [v271_reflected_digit_multipliers_chen.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v271_reflected_digit_multipliers_chen.tex>) `004ac286c2248b4e3d7c26d8796695aaca006b43d18b1a760974726a7b0def56`
- [v271_reflected_digit_multipliers_chen.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v271_reflected_digit_multipliers_chen.pdf>) `dea53df5340da577e8f306bdbbcb971046cc5a847d03ebb8226788451af0d4d5`
- [v271_synchronizing_run_structure.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v271_synchronizing_run_structure.tex>) `6b21d7414c76c79d166e5db839b48531e5efa8ba51a8f88c64b1f0f455707d69`
- [v271_synchronizing_run_structure.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v271_synchronizing_run_structure.pdf>) `a6eef433235b04fbf0e60d0c58adcc0e0a13f8dcf396a601e1604deb7cffe344`
- [v271_three_ordered_haar_projections_chen.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v271_three_ordered_haar_projections_chen.tex>) `130222ca0e76f0b61aee72c1bf6c09431aef38541c484ee42a611bd271691a5d`
- [v271_three_ordered_haar_projections_chen.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v271_three_ordered_haar_projections_chen.pdf>) `c341feaf370a980c7957fff81b5603cd41500adf6866182febbe3eda4d9baa94`
- [v271_hybrid_reflected_base_audit.md](<v271_hybrid_reflected_base_audit.md>) `960205c9c5c5cda33e6210bfb6b12a6dbdb981a1b66d007c960950ad91d22e16`
- [v271_synchronizing_run_structure.md](<v271_synchronizing_run_structure.md>) `8b68add57c3b11be2e43e84818790f8b1ef7073ea2d8af54a8928cc785cb3dad`
- [v271_ordered_projection_audit.md](<v271_ordered_projection_audit.md>) `63883a1df95899ee4cdf845e2e51989dd0f4f83fd844b8ea22ca5f633f968c6f`
- [v271_mixed_reflected_blocks_replay.py](<v271_mixed_reflected_blocks_replay.py>) `d65904da7c97396714c2d309addd10a8026209d68dd9278bf84a9914b2db73f5`
- [v271_synchronizing_run_replay.py](<v271_synchronizing_run_replay.py>) `3fc2c4048e940398cf8900d0bb8121b793f6fffa0fadbf253b7c943c575f1ecd`
- [v271_ordered_projection_replay.py](<v271_ordered_projection_replay.py>) `819440371d0b8c51a432af87f8957182c9e01b11f0d48f2d814328be3b8d1ef0`
- [v271_classical_sparse_coldread.md](<v271_classical_sparse_coldread.md>) `0f53ee537cf843c4407975d65336b2e24aabbcc64051bb0b46b4fd0ac74dac15`
- [goldbach_automatic_IV_v1.7.0.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.7.0.tex>) `ca9919aac636c3bd73db0fbc156065a3a1615c35ec3974014a74ff04d15ce153`
- [v270_maximal_run_kernel.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v270_maximal_run_kernel.tex>) `0b1a63aefb44de50e62e07b55370896e4899910498a5d63cfc5347a70d6df570`
- [finite_memory_reflected_runs_chen_v270_cr2_revision.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/finite_memory_reflected_runs_chen_v270_cr2_revision.tex>) `c1150ccf82d7ed33915c8802eebd3e4af40a66050cacd4adbbf5f0e1fd75a2f3`
- [noncoprime_bases_2_6.tex](<../../chen-claude-team/agents/RX1_noncoprime_bases_2_6/noncoprime_bases_2_6.tex>) `66bdbf4b1b4c6e2ecd500bc69ce33fb122749fbfc5221c2426baf3fe8ed019be`
