# v265 复位分支游程 · 密混非交换陈氏筛换席复放

冻结登记 2026-12-06 11:43:47 GMT。8 页独立研究稿保存在第 13 篇研究记录。现行正式版仍为 v1.7.0，此稿走下一次独立冷读。 [8 页 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/gated_reset_runs_dense_noncommutative_chen.pdf>) · [TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/gated_reset_runs_dense_noncommutative_chen.tex>) · [拟 v1.8 的 17 页合稿](<v263_noncommutative_chen_v18_交接.md>)

## 严格结果

把极端游程按首次恢复借位的数字分支。每支都可在真算术切口上传递群投影，结构项只付多项式 Fourier 成本，均匀项进原 Type I、Type II 和两次有序切换。对有相邻成对等标签的无状态有限群表，任意位置的正比例混合位足以得到两向陈氏下界。底七 4/6 任意排布有 576 色，0/6 的正比例切换也覆盖。

定理 1 对任意固定底、两张无状态有限群表成立。原表全零标签为单位，两侧互补读法组成的联合标签在一对相邻数字取同值。固定升底后，两侧极端标签均成为单位。每个充分大偶目标若至少固定比例的位置是非极端数字或两极端字的跳变，则每对颜色和每个固定相容余类都有两向 Chen 下界。

## 关键构件

- 稳定借位只读补码群。错借位持续时两轨标签单位。给定真实复位数字后，把错态投影设为对应酉矩阵对稳定投影的共轭。活边保持投影输运，死边权为零。只选复位字，位置在整个游程内任意。
- 极端段的结构门至多是一个低余类并，实频 Fourier 成本为 \(O((m+1)^2)\)。均匀段用纯角群作用得到循环 Gowers 收缩。首个临时进位 2 沿低零游程持续的每角质量为 \(q^{-L}\)，留下真正的借位。
- 联合数字块先单位化，仍在同一真实相关行的两个实际数位词完全相同后逐对消去。伸展区只付原 Fourier 成本与固定个数的矩阵界面。先固定窗幂省，再取稀尾预算。重复同一真 Chen 切换的排序与权重。

## 独立审读及前沿对照

- [算术与原筛冷读](<v265_gated_run_sieve_audit.md>)核对 IV 4.41、4.67、4.75、4.80、4.92、4.98、4.108–4.109，II 18.5、18.10 和真普通三臂。检查两次锚选择、变参数首借位与逐件结构项。
- [群代数与真借位冷读](<v265_gated_run_exact_audit.md>)重做两类极端游程的投影共轭、首脱锁余类、双端截口和临时借位。 [通用复算](<v265_gated_run_replay.py>)
- [底七立方另证](<v265_base7_reflected_window_audit.md>)提供独立有限群字，核对全部真实混合标记和终态。 [底七复算](<v265_base7_reflected_window_replay.py>)

原 IV 的固定投影条件在底七标准表示和对偶配对上失败，两个真实复位字会要求互相矛盾的错态不变线。新分支法允许共轭随复位字变化。Byszewski–Konieczny–Müllner 处理固定自动机的 Gowers 分解。Menon 2026-11-27 的预印本处理素数数字和同余类的相对一致性与有限复杂度线性系统。 [BKM 原文](https://arxiv.org/abs/2002.09509) · [Menon 原文](https://arxiv.org/abs/2611.37382)

**阶段等级。** 第 13 篇整体仍列 L2 候选。继续检验无状态结论能否推广到有限记忆，以及混合位无界、占比趋零的目标。

## 冻结指纹

- [TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/gated_reset_runs_dense_noncommutative_chen.tex>) `8639cc23748991701339ec10717d9ccdd1849e153258aa3843b7f5cbd231d987`
- [8 页 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/gated_reset_runs_dense_noncommutative_chen.pdf>) `7508b98794a1f5a947c8433f4f150c262f1f5dcd19b4f0bb2926488bf8759834`

## 复放验收

- 通用入口在两种不同补码组下各通过 14,980 对真实底尾切口，共 29,960。临时借位核 2,401 个精确字对。非单位相邻配对的升底例通过 15 条群恒等式。
- 底七独立立方在 1,246,392 个两轨边界配置、730,296 个第二轨配置、11,200 个真游程和 162,288 个门截口上通过。复算覆盖局部构件，原筛的转移由冷读证明核对。
- 算术席另外检查 993,936 个虚拟借位分支和 14,896 个固定进制合并的混合位配置。

两席版签及脚本指纹随文件保留。

- [v265_gated_run_sieve_audit.md](v265_gated_run_sieve_audit.md) `8796bd012cc20b48966f79ca24fa569fe5c478ca163bd87b28ae4fcb7ea8d76b`
- [v265_gated_run_exact_audit.md](v265_gated_run_exact_audit.md) `b6e6c3047b3423613bb5945c0fdd34afb3f918502cebbf4e15d577ecd005cc4c`
- [v265_gated_run_replay.py](v265_gated_run_replay.py) `af4d25be19fc5d3c72121ee1dd79458d97f5b0b5ddd7ee04aa4ff0bbeb087a09`
- [v265_base7_reflected_window_audit.md](v265_base7_reflected_window_audit.md) `1b59031925688dbc45363d786d220281269ccaaaa090b0cab2d667bb54cf1b08`
- [v265_base7_reflected_window_replay.py](v265_base7_reflected_window_replay.py) `eccb802c32eef8722b4bfc72d19e6bf9632a96e116115e5f2d52c138976e3031`
