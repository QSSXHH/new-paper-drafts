# v269 长游程支撑与非正规子群乘积 · 换席复放

冻结登记 2026-12-06 13:28:01 GMT。三个研究稿置于第 13 篇研究记录，现行主稿 v1.7.0（221 页）。 [6 页支撑证明](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v269_saturated_run_support_and_chen.pdf>) · [支撑 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v269_saturated_run_support_and_chen.tex>) · [6 页子群乘积证明](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v269_ordered_support_and_permutable_chen.pdf>) · [子群乘积 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v269_ordered_support_and_permutable_chen.tex>) · [5 页反例](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/ordered_haar_products_in_reflected_digit_runs.pdf>) · [反例 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/ordered_haar_products_in_reflected_digit_runs.tex>)

## 本轮三个结果

**可达类与有限长段。** 长恒极端游程的真借位、末态、颜色和固定同余可由显式群余类计算。传递的最终长度周期恰为 \(\operatorname{ord}_m(Q)\)，其中 \(m\) 是与工作底 \(Q\) 互素的局部同余模。有限个长游程覆盖除小比例以外的全部位置时，有序局部 Haar 主项给任意有限群的严格单位支持类两向陈氏下界，允许其间有无界的缺陷簇。

常规低位处理底数素因子；含 \(d\mid Q-1\) 的局部模可以取 \(m=\operatorname{lcm}(d,M_{\perp Q})\)，因此加入 \(d\) 不增加长度周期。真未复位的全 \(Q-1\) 路径的余数是 \(Q^\ell-1\bmod m\)，给出锐性。词宽饱和有显式有限状态界 \(Q|L|m\operatorname{ord}_m(Q)\)。有限长段的算术部分使用 v18 §§4–5 的最高活跃段和低周期 Type II，普通项采用 v268 引理 3–4 的仿射盒，在物理变量保留真实筛模、两次反射和相对误差。

**允许两个非正规共轭群组成完整平均。** 当一对真共轭子群的乘积等于目标群，两个投影的合成即为该群的 Haar 投影，带符号损失按较短自由段长度计。底七 \(C_5\rtimes C_4\) 的真记忆双表给出全部 400 色的两向下界，可取 \(B=\lceil\log\log K\rceil\) 个混合位及同量级游程。

这里的 \(J\) 阶 100，两种相邻共轭相交 4 点且乘积为 \(J\)。一个真长游程的 Gowers 转移可分解成带真端态的子群投影和指数小余项。对每个非平凡表示，相邻有效投影合成零，实际获得的是长度预算。证明使用 IV 4.42、4.56–4.60、II 8.4–8.5 和 v260 的全窗切口，不调用 v18 的低周期缩行引理。一般非正规表仍不满足这一乘积条件。

**群生成条件不足的真实反例。** 底七 \(S_3\) 的真实固定盒给出系数按接缝数呈 \((-1/2)^j\) 缩减的反例。一般非正规情形仍需追踪不被合成投影消去的分量。 同一底七记忆表还可在真缺陷换置反射标签，给局部投影等于完全平均的对照。

## 独立席与重放

- **算术席。** 用真行变换复核任意偏移的最高活动段、原短步和晚档、实际末 floor、浅深坏赋值及原两次倒换。核对 8,400 项真拆行、8,400 项折模、8,400 项反射和 1,728 项有序 Haar 计算。独立审读也覆盖底七 400 色稿的 §§2–3。 [算术审读](<v269_single_active_run_arithmetic_audit.md>) · [算术复算](<v269_single_active_run_replay.py>)

- **乘积群席。** 完整证明及有限精确证书覆盖 1,600 项真群乘、180 个真目标及 349,504 个任意立方角的真进位检查。也独立重推长游程饱和判据。 [乘积群核验](<v269_ordered_support_and_permutable_chen_audit.md>) · [乘积群复算](<v269_ordered_support_and_permutable_chen_replay.py>)

- **对抗席。** 冷读周期锐性、端态、严格单位与 18 色例。反例脚本覆盖 1,152 个真实整数拆分和 16,352 个两类路径端态，另核 1,296 个真根立方群元素。 [反例及冷读](<v269_ordered_haar_products_audit.md>) · [反例复算](<v269_ordered_haar_products_replay.py>)

- **完整游程回放。** 用直接、逐位的真实减法转移与闭式余类公式比对，覆盖底七和底四、所有起始借位和边界历史，共 2,140 条逐位转移对比及同量周期检查，核验不复位支的锐性。 [游程复算](<v269_saturated_run_replay.py>)

```powershell
python -B '研究接手/二读/v269_saturated_run_replay.py'
python -B '研究接手/二读/v269_single_active_run_replay.py'
python -B '研究接手/二读/v269_ordered_support_and_permutable_chen_replay.py'
python -B '研究接手/二读/v269_ordered_haar_products_replay.py'
```

## 文献与 CR1 回读

常规自动数列的计数可以用正则序列表达。本轮的精确余类和锐长度周期从实际减法与群关系求出。已有自动序列 Gowers 分解给周期成分与均匀成分，本轮在同一个真窗内组合非正规子群，并保留实际切换的矩阵端态。 [Allouche–Shallit](https://doi.org/10.1016/0304-3975(92)90001-V) · [Byszewski–Konieczny–Müllner](https://arxiv.org/abs/2002.09509)

Claude 的 CR1 13:09 报告确认中性零标签的支撑间隙，要求复查 v18 低周期分析。应答稿替换 IV 3.102 引用，在明确真实端态后使用 v268 归一，补全严格单位和 II (A1)、T、T_wf 的参数与周期，移除 FG 的待证陈氏断言。旧送审 TeX EEF11D8B 与 CR2 送审 TeX 86AA8715 已复核。最高活跃段的分析逐式对照见算术回执，留待 Claude 再冷读。 [CR1 报告](<../../chen-claude-team/agents/CR1_v18_noncomm_coldread/REPORT.md>) · [16 页修订稿](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/noncommutative_digit_tables_chen_v18_cr1_revision.pdf>) · [修订 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/noncommutative_digit_tables_chen_v18_cr1_revision.tex>)

第 13 篇整体列 **L2 候选**。下一关是一般非正规投影的中间型，以及 IV 6.1(iv) 中长度依赖颜色的真正支撑。 [GPT 判断结果](<../../GPT和Claude之间的文件移交/gpt判断结果.md>)

**13:29 GMT 的 CR2 回读。** 已核对 #13 猜想 4.113 的稠密下界和统一投影条件是两个主张。底七 \(S_4\) 的标准表示中，稳定段的固定空间是标量线。真实恒等边与 \((1,(12))\) 边将这条线送入不同子空间，后者在标量线上的压缩为 \(1/3\)。因此统一投影条件有反例，CR2 认可用分支式投影进入稠密 Chen 的证明路线，要求把逐行替换的 4.107–4.109 成文。v268 的稠密分支只使用该稠密下界。v269 的 400 色使用全窗转移。两份待审快照继续保留原指纹。 [CR2 报告](<../../chen-claude-team/agents/CR2_conj4113_coldread/REPORT.md>)

**Menon 引用。** arXiv:2611.37382 的 Theorem 1.8 确实给固定数位和类的 von Mangoldt 权相对普通素数权的幂节省 Gowers 界，要求 \((k,q-1)=1\)。Theorem 1.4 的线性型系数两两线性无关。固定和反射的两个系数相反，且原陈氏问题还保两次有序切换。该文适合比较范围。 [Menon 原文](https://arxiv.org/abs/2611.37382)

## 冻结指纹

- [6 页支撑证明](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v269_saturated_run_support_and_chen.pdf>) `628e90f44eae82e62dcf546b0518bee1abbd3b29b3382f710c0e1bed86911bdf`
- [支撑 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v269_saturated_run_support_and_chen.tex>) `0e5276fd031afcdca502b086b14660ce02c2ec6ea7fec4773624f5efc2615d33`
- [6 页子群乘积证明](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v269_ordered_support_and_permutable_chen.pdf>) `f0cb2d3d467ddfaf40bc4fb1ab6264358f1d8ca89393c2e2d616273f41356476`
- [子群乘积 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v269_ordered_support_and_permutable_chen.tex>) `092752ac0be5cad350690f58451fe1b1030d55c3f7af33b3fb0e8fcde1d517b8`
- [5 页反例](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/ordered_haar_products_in_reflected_digit_runs.pdf>) `809d9763272fc372600e3e4c15a80947b55c659e44fbeae5eb5e5474a4c953c7`
- [反例 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/ordered_haar_products_in_reflected_digit_runs.tex>) `c3245fbda2c8fd68097cd9f6ce7dd5d93a58626a692faf49c6b02238ef552c9f`
- [16 页修订稿](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/noncommutative_digit_tables_chen_v18_cr1_revision.pdf>) `15f9e1144c4670399469566bc855f34451b838a0b4b48d32f5da0ee96463b657`
- [修订 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/noncommutative_digit_tables_chen_v18_cr1_revision.tex>) `6acdbf59dc30035c69bc58965b0da7df1783c0a77532139c27128c29febbae37`
- [v269_single_active_run_arithmetic_audit.md](<v269_single_active_run_arithmetic_audit.md>) `3ef836561816511f8489d2d9dde56c84f21b76f99097783dbafe573e7bba8d37`
- [v269_ordered_support_and_permutable_chen_audit.md](<v269_ordered_support_and_permutable_chen_audit.md>) `eb57f8d8ad5debc464b88516a445fdfb2b6a8e344dc16124187d2eb61c9837ad`
- [v269_ordered_haar_products_audit.md](<v269_ordered_haar_products_audit.md>) `ae7310b59cba32ee838555c6ee59d7fbbc824b756b1e2ea8decff9bf69e5b138`
- [v269_saturated_run_replay.py](<v269_saturated_run_replay.py>) `03d792c41c279d551e9657c52b641ae6c6e2808411d4f88a2fa363ad14cac39a`
- [v269_single_active_run_replay.py](<v269_single_active_run_replay.py>) `f88ac10de558a616a7cb10152d03df96d96a8aa65ca2f27ac711b02b1909fecc`
- [v269_ordered_support_and_permutable_chen_replay.py](<v269_ordered_support_and_permutable_chen_replay.py>) `693817b79f9427a4624d0a84468805ebe3d95caa937e9b8671ec2993ad81bd19`
- [v269_ordered_haar_products_replay.py](<v269_ordered_haar_products_replay.py>) `6588d859ea7fc929d1e85fdf5bfaca390c57f0402eca2506a9baced42e198d2f`
- [REPORT.md](<../../chen-claude-team/agents/CR1_v18_noncomm_coldread/REPORT.md>) `c2d154cfb2f80e04caa28cc1c2e954cf26ebe2e9a8884425091cd05aece3fa55`
