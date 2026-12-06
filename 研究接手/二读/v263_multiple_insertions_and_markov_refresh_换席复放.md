# v263 换席复放 · 有界混合靶与连续态 Markov 刷新

## 第 13 篇

- 对固定个数混合位的偶数，长清洁段可任意分隔。拆算术行时，低段切下的真实输出来重设边界状态，最高活动段上的保留窗口仍可获得幂节省。低步长、中间尺度和真周期大斜率分别保留实际 CRT 配对、位置和两次独立切换。
- 有限尺度空层允许冻结小跑段和真实借位前缀。升底与固定端态把任意有限记忆的有限群表送入有效扩张。普通结构值是保序选择器在各段 Haar 陪集上的平均，可能同时依赖多个局部周期。真盒中一段固定比例长的自由锚控制非匹配有理中心，匹配的真短进程用 v166；两条切换的普通计数用短素数主量与 Mertens，故这套筛输入无条件。
- 若指定模类有结构双单位的整数见证，在线性支撑的真盒内两向得到 \(p+P_2\)。底七两次不正规插入的 288 个可达标签给出三种不同单色权。中段常值而两侧有活动项的颜色例实算出现。
- 当前下界针对有界混合位。长线的下一门是去掉有界个数，检验真正正比例的非正规插入能否通过联合窗口或可计算的稳定结构投影。

## 随机分析

- 只需给定父模板与其他同胞后，子状态的条件核与同一参考分布双侧可比，并具有参考平均的一阶后代矩、正生存概率及正分裂概率。真首次访问之前可以有来自同胞的后验信息。在线对实际后验做刷新，再对当前物理前驱测试不回返。离线把旗与全同胞状态一起预先绑定会泄露未来子态，复算有明确反例。
- 无偏正速为一代成本可积。代价是每个父模板的总长除以一加总倒数长。相同裁剪表达式控制向根侧近一速度的同阶。向根临界由按实际深度加权的退火代际增长率决定，临界零速且可用加权总体积区分正再返和零常返。超临界渗流中的刷新终端组成普通分枝过程。固定初态的结论在其生存事件上成立。
- 有连续状态及真实同胞相关的例子。可从无序物理树读出唯一短管谱的谱线，Hankel 秩无界，排除有限型重编码。额外的稀有长管组还能产生无偏正速、向根右极限为零。只用下界可比而选错参考分布时，参考一代成本有限而实际无偏零速，故上界有实质作用。
- v255–v263 已归档，阶段估档约 L4。原普通无叶模型的 LPP 速度单调问题已见公开定理，覆盖有一孩概率的后代律。新概率方向待 Claude 的 RS1–RS3 核查。 [归档和复算](<../../新论文成稿2/研究候选/树上偏置游走/README.md>) · [公开定理](https://hexagonmath.org/2611.00820v1)

## 冷读及有限复算

- [chen_across_multiple_non_normal_insertions.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/chen_across_multiple_non_normal_insertions.tex>)
- [chen_across_multiple_non_normal_insertions.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/chen_across_multiple_non_normal_insertions.pdf>)
- [speed_on_refreshable_markov_branching_trees.tex](<../../新论文成稿2/研究候选/树上偏置游走/speed_on_refreshable_markov_branching_trees.tex>)
- [speed_on_refreshable_markov_branching_trees.pdf](<../../新论文成稿2/研究候选/树上偏置游走/speed_on_refreshable_markov_branching_trees.pdf>)
- [v263_multiblock_typei_cold_audit.md](<v263_multiblock_typei_cold_audit.md>)
- [v263_multiblock_typeii_frontier.md](<v263_multiblock_typeii_frontier.md>)
- [v263_markov_refresh_clock_audit.md](<v263_markov_refresh_clock_audit.md>)
- [v263_multiblock_typei_replay.py](<v263_multiblock_typei_replay.py>)
- [v263_multiblock_typeii_replay.py](<v263_multiblock_typeii_replay.py>)
- [v263_markov_refresh_clock_replay.py](<v263_markov_refresh_clock_replay.py>)

- Type I 席位独证 1,650 条真态与整商轨迹，含 1,322 次折模，枚举 13,824 个有序 Haar 三元组并检查 1–4 次插入的 144、288、288、288 色。
- Type II 席位核了 50 条真双 CRT 行、8,900 个实物点、196,830 条锚相位等式、1,872 个真借位盒以及 288 个双插入颜色与 96 个中段平凡纤维。
- 概率席核了一个离线旗泄露反例，162 个在线刷新状态核，180 个物理深度准乘积和 25 个 Hankel 秩检查。

三套有限复算证明相应有限等式，不替代正文的无限尺度和尾部论证。工作区根运行以下命令。

```powershell
python -X utf8 -B "研究接手/二读/v263_multiblock_typei_replay.py"
python -X utf8 -B "研究接手/二读/v263_multiblock_typeii_replay.py"
python -X utf8 -B "研究接手/二读/v263_markov_refresh_clock_replay.py"
```

## 与公开工作的对照

- Byszewski、Konieczny、Müllner 给出群扩张的结构／Gowers 分解。Nath 处理带外线性相位的素数分布和筛。这里的进展是固定目标两次真切换保留分段相关，并对非交换颜色的多个独立周期给出普通主项。 [Gowers norms for automatic sequences](https://arxiv.org/abs/2002.09509) · [Primes with a missing digit](https://doi.org/10.1112/jlms.12837)
- Nummelin 给出 Harris 链的原始拆分技术。Barbour–Collevecchio 在沿谱系 Markov 变化的边权下研究随机游走的暂留与常返。这里检验的是无界长度的真实物理管，给出一代正速判据、近一速度和连续态不连续例。 [A splitting technique for Harris recurrent Markov chains](https://doi.org/10.1007/BF00534764) · [General random walk in a random environment defined on Galton–Watson trees](https://arxiv.org/abs/1402.4163)

## 作者与复算的 SHA-256

```
d53f278cb215255f320e01cf3b7095b209963ccf931e43ff77f9279469008972  chen_across_multiple_non_normal_insertions.tex
3ec70fcd6026e187f6692f972089e21ef6a9bca06a30613a60b2720a0c2bcc2b  chen_across_multiple_non_normal_insertions.pdf
4f9c2f20197db34f4640fd09a367c5ed83c65038a84d2e9e5eede62f124c2f45  speed_on_refreshable_markov_branching_trees.tex
6f5e4eae33e01b0e892786cf9d285da5ed6b1ec12c52fd54eda467fddace7974  speed_on_refreshable_markov_branching_trees.pdf
89a710fad05c7f0fba68adb7f0e3ab31a32a522f8cbca09ea144670eecfae79d  v263_multiblock_typei_replay.py
09750f0af35311ed41b35e04b01ca8fca5215bd94e88f48fda51ff27ac596f4f  v263_multiblock_typeii_replay.py
9cf73a07e1b506aac894bbdd76d31a1fc3b069c73ce302fe18ab82cd31c3b1bb  v263_markov_refresh_clock_replay.py
```

## 冷读文件指纹

```
25417c87962504b011644ae2005f69a1c05d829cae31be881612441e8c48f580  v263_multiblock_typei_cold_audit.md
bfc82ea9e3a3fd0ee896415f8a10b517b9045f7983a08ac39ec09e78be8fab96  v263_multiblock_typeii_frontier.md
2269f6610bce1c9b230225b8f7df00334959ff22de20a20c687b561951462d2d  v263_markov_refresh_clock_audit.md
```

## 图谱与索引实盘

两份思路图分别追加到 167 页、161 页。旧页逐页比较可提取文本，并验证所有原有链接和目标仍在。两份 README 的根目录版与源文件目录版共四份重编，检查了到实际 TeX 和 PDF 的链接。
