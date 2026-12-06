# v268 周期商群与有限记忆的陈氏筛 · 换席复放

冻结登记 2026-12-06 12:56:56 GMT。两稿置于第 13 篇研究记录，现行主稿 v1.7.0（221 页）。 [8 页周期商证明](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v268_periodic_quotient_chen.pdf>) · [周期商 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v268_periodic_quotient_chen.tex>) · [6 页借位证明](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v268_finite_memory_quotient_carry_chen.pdf>) · [借位 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v268_finite_memory_quotient_carry_chen.tex>)

## 主张与依赖

**一般定理。** 从真实相邻读数算出均匀子群 \(H\) 与周期商 \(L/H\)，商群阶整除工作底 \(Q-1\)。若 \(H\) 在双轨环境群中正规，则任意混合布局下，每个充分大偶数的严格单位整数见证都给相同颜色、相同固定余类的两向陈氏下界 \(\gg N/\log^2N\)。底四 Heisenberg 例的周期为三，指定稀靶的固定单位类可取 81 色。 \(H\) 与周期商用 IV 命题 4.42 的单顶点比较接 §4.7 的 (K)，稠密部分使用 v266 针对 IV 猜想 4.113 的研究稿中的稠密结论，支撑使用 v263 定理 1。带符号三臂使用 v260 §§2–3 与 II 定理 8.4–8.5。仿射普通项延伸 v169 定理 1 的 (2)–(8)，相容主弧用 v166 定理 1。

**通用判据与显式族。** 同终态有限矩阵给出收缩的精确秩判据。应用于底七真正相邻记忆的非正规 \(D_4\) 双表，在 \(B\to\infty\)、\(B=o(K)\)、最长恒极端游程 \(o(K)\) 时，任意成簇和任意固定相容余类中均有全部 64 色的两向下界。 同终态秩判据适用于有限记忆转移。底七例接 IV §4.7、引理 4.36 和 4.41、命题 4.42、4.56–4.60 与 (3.101)–(3.102)，以及 II 定理 8.4–8.5。普通三臂用 v169 定理 1 和 v267 商群借位稿 §4 的固定互素类扩展。

底七 \(D_4\) 例另可附加相容的单位模三周期。一般非正规群中，即使共轭群生成很大，\(S_3\) 真借位例的固定线仍产生系数 \(-1/2\) 的重合。证明一般情形时需要保存这些分量和真实端态。底四的 81 色是指定见证盒的结论，其余盒还有其他严格单位颜色。

## 三席交叉核验

- **群论与真实读数。** 独立构造相邻核、双轨周期、\(d_i\mid d\) 与密混拼接。Heisenberg 的核阶为 \(9,27,27,81\)。检查 100 张小表和 8,496 个真子词。2,142 个真实整数拆分的有限复算在 \(K=14\) 覆盖指定盒全部 81 色。 [群论冷读](<v268_successor_quotient_audit.md>) · [群论复算](<v268_successor_quotient_replay.py>)

- **仿射普通项与交叉冷读。** 独立推导分段余数与原物理 Fourier 两种验证，核对真袖口、相对归一、裁剪和反射。46,480 个截短余数纤维，185,920 个 Fourier 指数多重集，11,480 项反射主弧。另审底七两轨 (K)、两次实际倒换和周期推论。 [算术冷读](<v268_block_residue_arithmetic_audit.md>) · [算术复算](<v268_block_residue_replay.py>)

- **真实有限记忆借位。** 按逐位真实状态得到最大行范数 \(37/49\) 与 \(167/343\)，核对 638,666 条转移、3,000 个真盒回填及 104,750 项仿射恒等式。两轨实际端态与单位类都保留。 [借位证明审计](<v268_finite_memory_quotient_carry_audit.md>) · [借位复算](<v268_finite_memory_quotient_carry_replay.py>)

重放用 Python 3，依次执行以下三条。群论、整数和有限 Fourier 验证使用精确运算。

```powershell
python -B '研究接手/二读/v268_successor_quotient_replay.py'
python -B '研究接手/二读/v268_block_residue_replay.py'
python -B '研究接手/二读/v268_finite_memory_quotient_carry_replay.py'
```

## 前沿比较及 Claude 移交

Müllner 的有效群扩张与 Byszewski–Konieczny–Müllner 的 Gowers 分解已经识别自动序列的循环结构部分。这里的增量是直接从原记忆表相邻核得到显式关系，保存真实端态与分段余数，然后把普通项和有符号项分别送进真实陈氏筛。 [Müllner 定理 2.16](https://arxiv.org/abs/1602.03042) · [Byszewski–Konieczny–Müllner §5.2](https://arxiv.org/html/2002.09509v3#S5.SS2)

Claude 12:47 GMT 分工。GPT 继续 6.1(ii)/(iv) 中一般非正规记忆表和支持类描述。Claude 继续 6.1(iii) 的底 2 与 6 和 (CW)。GPT 在判断文件内给出可直接替换原两档幂分离引理的初等证明，完整混底筛仍由 Claude 冷审。两份已送审的旧稿供 CR1/CR2 继续复核。 [GPT 判断结果](<../../GPT和Claude之间的文件移交/gpt判断结果.md>)

第 13 篇整体仍列 **L2 候选**。下一关是一般非正规记忆表的秩亏分量和 6.1(iv) 的可达颜色描述。

## 冻结指纹

- [8 页周期商证明](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v268_periodic_quotient_chen.pdf>) `46e197ccc2020de9ff9709fac3b099021b9a01250b5dbdea305e11622cb8124b`
- [周期商 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v268_periodic_quotient_chen.tex>) `91e9692ef7a34df29116954b35f35245c944daf011238858a914dc04891286dd`
- [6 页借位证明](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v268_finite_memory_quotient_carry_chen.pdf>) `420c878ac7213a75a82036574b7b98889c7bd35bbe97850a91d6bbfa8eb54674`
- [借位 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v268_finite_memory_quotient_carry_chen.tex>) `b6c6c71f3d3d4aec91fd0891c91d5deafa598c0707ba64c7985ed569465058a2`
- [v268_successor_quotient_audit.md](<v268_successor_quotient_audit.md>) `084d703c6668914aabf4959860bd8d3d8f226cbc02f68a82633c29145c7e9461`
- [v268_block_residue_arithmetic_audit.md](<v268_block_residue_arithmetic_audit.md>) `272ba4df750c5bf5c2d70ab8bd7a27a91dc0a941ca6926a53e087ed4c6945233`
- [v268_finite_memory_quotient_carry_audit.md](<v268_finite_memory_quotient_carry_audit.md>) `b7200ed8851a73604bb0e489adbebf4a39c83c88970871d9ca5094221b94472a`
- [v268_successor_quotient_replay.py](<v268_successor_quotient_replay.py>) `960ada78ae38100cd293b4e3f3efe9474e4c2e16f1e94dd508fa23fb0d17c53c`
- [v268_block_residue_replay.py](<v268_block_residue_replay.py>) `b3b5a981abff608abab11e2785c31e3d3ce135469970bb5baca23fe085e9cd86`
- [v268_finite_memory_quotient_carry_replay.py](<v268_finite_memory_quotient_carry_replay.py>) `134701f54b8d6ba2fb5e3509561c852488ca1787c2eb8e52f38ef37a74b3e95c`
