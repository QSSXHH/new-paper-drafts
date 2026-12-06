# 第 13 篇问题 6.1(iv) · 有限记忆数位条件的整数支撑二择

2026-12-06 GMT。4 页证明与第 13 篇研究记录。 [证明 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/positive_support_for_finite_memory_tables.pdf>) · [LaTeX 源](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/positive_support_for_finite_memory_tables.tex>)

2026-12-06 后续核对。此版保留当时写出的解析依赖。所用 Dirichlet 不消失现可直接引用已核验的定理。稀混预算、一般状态的反例和额外固定互素守卫的判据已随 v254 归档。 [接续回执](<v254_automatic_support_boundary_换席复放.md>)

## 定理和证明边界

- 固定底数、两张取值于有限阿贝尔群的有限记忆表、整数的真实高补零和任意固定同余类。对每个充分大的目标 \(N\) 和每个指定标签对，完整 \(0<x<N\) 区间内的拆分数为零或至少 \(cN\)。取同余模 \(qG\) 并合计真单位类，得到现行第 13 篇开放问题 6.1(iv) 的原量词。
- 混合位有界时，以 \(\sigma_\theta(E)=T_\theta^{q-1}(E-1)-T_\theta^0(E)\) 记录真高商 \(E\) 的影响。签名有限，搬移只需有界数位。按从低到高顺序处理共同极端游程，并用补码图上的有限群闭路补偿标签。每段可任意填充除固定尾部外的内位，再精确补齐群值和出端记忆。
- 混合位超过固定门槛时，在一个真见证的固定进程上保持两条结构相位。用现行有限记忆反射判据 4.28(ii) 的 \(U^2\) 估计配进程的 Fourier \(\ell^{4/3}\) 范数控制其余角色。对任意固定模数，用分组升底把互素部分装入新底减一。
- 整数定理无条件。解析推论依赖第 13 篇既有稀混和稠混定理，保留稀混主弧的 Dirichlet GRH 假设。线性角色的斜率阶整除 \(G\)，结构周期的互素部分因而整除 \(G\)。密处的 \(W=\operatorname{rad}(qM)\) 支持在 \(qG\) 上，原单位支撑的正质量给现行计数形式的逐偶陈氏下界。一般状态和不同底表属于第 13 篇其余开放范围。
- 审读范围。独立席检查了真实长进位、两种共同极端位、补偿的同余保持、任意固定模数的升底及固定混合阈值。解析部分复核了反射、(MW)/(RD) 和结构部分与稀混接口的适用。既有解析定理按依赖冻结，其证明沿用研究主稿。 [独立手术审读](<v253_table_support_audit.md>) · [全量词与解析核对](<v253_table_support_dichotomy.md>)

- 问题 6.1(iv) 所列滞后 \(1,2\) 模 \(4\) 的具体支撑及拆分数可以逐目标读取。把两腿的滞后计数放进四个群坐标，以整数转移矩阵读取真目标，尾端补 \(R\) 个零并限制终进位为零。矩阵乘积给出每类精确拆分数。取布尔乘积即可判定非空，固定表只需线性于目标数位数的矩阵更新。

## 换席方式

在工作区根目录运行。

    python -X utf8 -B "研究接手/复算/verify_handoff.py" "研究接手/二读/v253_table_support_换席复放.md" --replay

阅读顺序是短稿 §2 的有限群补尾、§3 的共同 0 与共同 q−1 两个式子、§5 固定进程的 Fourier 界，再核 §6 所引的研究主稿。早期仅固定真高商或额外顶字的例子使用不同的计数量词。期刊档次仍沿用第 13 篇的 L2 候选评估。本阶段主要新增可推广的整数支撑定理及其解析装配。

## 文件指纹

- [positive_support_for_finite_memory_tables.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/positive_support_for_finite_memory_tables.tex>) `3520f1661e8e7c25ed1b6eb06ef5d6928cdc9a1695aee39e06351154fa6c918b`
- [positive_support_for_finite_memory_tables.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/positive_support_for_finite_memory_tables.pdf>) `188e99114828be6c9df69dc751dfe74cc7a96ea23d74208b5c320dc76779c3ee`
- [v253_table_support_dichotomy.md](<v253_table_support_dichotomy.md>) `bb20f0762ea453b10c5a25ede367116049b8ec5d1ba9b68f96fb418a4a997b41`
- [v253_table_support_audit.md](<v253_table_support_audit.md>) `cf7cece7e4c0404b831a14c658958295ad3d57e557ea3ad87c14d469f5ab427e`
- [v253_table_support_surgery_replay.py](<v253_table_support_surgery_replay.py>) `247d5ced7a469aa482f379e6029333a811e4fd70eb260bb80cbfd8f567d244aa`
- [v253_table_support_dichotomy_replay.py](<v253_table_support_dichotomy_replay.py>) `6c374f2848c6ce6be32ca67e931adfd3b3ccac6a3463002fbcd0c6b8e455ae84`
- [v252_table_support_transfer_replay.py](<v252_table_support_transfer_replay.py>) `a760fde7b8debaa0745e30a30ae837f33673e48aacf685f1948b713e9bd229d4`
- [思路图_有限记忆数位条件的整数支撑二择.tex](<../../GPT和Claude之间的文件移交/思路图/思路图_有限记忆数位条件的整数支撑二择.tex>) `6fbbf0195807fed8c89c5153cb6273dfd7f6d0f44d62d9f8e6318af691262146`
- [goldbach_automatic_IV_v1.6.1.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.tex>) `9b7caba621e18b89e1ed9ef0249fe72ac323ef313cda088a9e1fd46200dc5729`
- [goldbach_automatic_IV_v1.6.1.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.pdf>) `686277a3e978a8c06b8afd16c038ec951c3f20c762e20ce444c84fdbc8a24b37`
