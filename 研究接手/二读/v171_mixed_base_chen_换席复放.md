# 2026-12-04 · 第 13 篇跨底数字块的换席复放

用正平滑夹逼实际整数数字块，再用 Baker–Matveev 对数界阻止跨底谐波抵消。两个数字周期的乘积可超过目标，已有两套真陈氏倒换和原筛水平保持。逐偶下界按严格单位支持的实际候选整数质量归一。 [证明 PDF](../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/mixed_base_chen_digit_blocks.pdf) · [同版 TeX](../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/mixed_base_chen_digit_blocks.tex) · [独立推导](v171_mixed_base_sieve_frontier.md)

## 实际范围

高位版允许两个固定乘法独立底，对同底多个块设对数间距，并固定真实 bulk 窗与严格单位支持。每底只选一块时，可以各给出 \(c\log N/\log\log N\) 位的完整词。二进制和三进制各在对应最高位尺度约 \(0.9\log_b N\) 的位置指定块是例子。低位版在互素底且联合周期小于 \(N^{1-\kappa}\) 时允许固定稀疏位置。定块的两侧联合限制可用互不相交的词并加总。全部数位的数字和仍需新的信息。

## 独立审读的接口

- Nath 的 β 式允许 \(q=1\)，附加低词时用 \(a/q+\beta\)。原来两次倒换分别用 \(p_2\) 和 \(p_1\) 作短腿，排序与实际区间用半整数 Perron 保留。独立席在 \(D_B=N^{.49}\) 的真筛权下分别核这两条。
- Matveev 对数组合的下界强于同底剩余谐波。保留真实数字弧的内外平滑夹逼，连续权的正性保持下筛方向。用两份权恢复实际候选整数质量，再按相对质量写系数。
- 恒项使用 v166 的相对分布定理，取 \(H=X\)、\(0<\xi<.005-\alpha_0\)。低词定模条件期望保持正性与总质量。适用范围与本稿引用的上游数论结果一起移交。 [v166](v166_p13_two_ends_short_power.tex) · [Nath](https://arxiv.org/pdf/2108.09212#page=29) · [Matveev](https://www.mathnet.ru/eng/im314)

## 有限复算

在项目根目录执行 `python -B "研究接手/二读/v171_mixed_base_sieve_replay.py"`。独立跑通 87,200 项 CRT 投影导子、108 项有理反射频率、6,400 项含公共素因子的非消失样例和 375 项内外夹逼点。 [复算脚本](v171_mixed_base_sieve_replay.py)

## 输入校验

- `mixed_base_chen_digit_blocks.tex` `413e330206be96466eebf0031cacb7b7beaf23176725f5bbe4e2ccd55465b85f`
- `mixed_base_chen_digit_blocks.pdf` `770fb625fa4dae79df0cd343bee6a2522d7452b38f3812a8c926784c5d90d526`
- `v171_mixed_base_sieve_frontier.md` `c6f71a15da01f09eebf4e1aedea3a2c6f8a829ab1f70715b1daa0bcc8c09994c`
- `v171_mixed_base_sieve_replay.py` `07ebfaa5a043467f1eac7226bfe6e9c1f8bc9f6bf66162736c879366e9f46531`

## 同步核验

定稿 4 页，两遍编译和逐页查看已核。成稿目录 PDF 39 页，原思路图 PDF 83 页。保留原 82 页的文本和链接，新增页的 4 个入口已复放。同步前备份 11 项。
