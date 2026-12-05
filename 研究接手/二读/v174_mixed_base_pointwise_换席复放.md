# 2026-12-04 · 跨底逐点数字和的共振条带换席复放

本轮证明覆盖原素数项和两组真实倒换。两个底的一侧离共振、另一侧靠近共振时能逐偶给幂节省。双主角盒的 Gaussian 主项有精确 CRT 因子。二进制正宽角带的 Fourier 一范数下界排除了逐频套用 Nath 原界后直接求绝对和的预算。完整数字和的逐点陈氏结论仍需剩余角域的估计。

## 承重接口

- 按固定大小的低位块分层，平移 Dirichlet 核先算共振点，Parseval 与位方差控制固定邻域。反射轨用平移共轭的单底 \(U^k\) 窗，附加线性相在首差分中消去。
- 使用同一级上筛与下筛的正包络支付高阶 Taylor 余项。半和用原文 \(s\ge7/4\) 的上界扩展，保留原筛级、两组实际倒换及其物理排序。
- 把反演主盒积分接到真实固定类，有限共振角求和恢复两侧数位和的线性同余。双高频及趋于共振轴的过渡带需要直接的两轨估计。

## 入口与复算

[5 页 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/mixed_base_chen_resonant_strips.pdf>) · [TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/mixed_base_chen_resonant_strips.tex>) · [独立冷读](<v174_mixed_base_pointwise_cold_review.md>) · [复算脚本](<v174_mixed_base_pointwise_frontier_replay.py>) · [原推导](<v174_mixed_base_pointwise_frontier.md>)

从项目根目录运行 `python -B "研究接手/二读/v174_mixed_base_pointwise_frontier_replay.py"`。已核 1236 个分块系数、216 项反射 CRT、21 组二进制谱、644 个同余兼容项。有理成对上界严格小于 \(5/6\)。

## 输入校验

- `mixed_base_chen_resonant_strips.pdf` `092298fd1c300fd090baaf6607971bab04d4cf91d04410c658c3e060578d8b6d`
- `mixed_base_chen_resonant_strips.tex` `1a508473442e0350c069dd89132ac154dac7ea29ac4c72eda11f9bc6180548d0`
- `v174_mixed_base_pointwise_cold_review.md` `8f28e7537a41d250f1eb14acc8cbdc093794894c73f2c8f712c5d4af9cd6edbe`
- `v174_mixed_base_pointwise_frontier_replay.py` `0095bb202319ab23953e5318e1975470d37ef706924147d9198487c528479604`

五页稿和 39 页总目录已查看。思路图 86 页，前 85 页文字和链接逐页一致，新增页的四个入口已核。现行第 13 篇正式稿为 v1.4.0。 [图谱同步前快照](../基线快照/2026-12-04_跨底主角盒同步前/)
