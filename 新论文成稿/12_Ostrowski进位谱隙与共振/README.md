# 第 12 篇 · 数字条件下的陈氏定理

当前完整技术稿 v0.48r1 共 **325 页**。10 页导读供定位主定理和证法。逐偶结论是 Zeckendorf 和所列 Ostrowski 数制中的两侧数字类 \(p+P_2\)，定量下界为 \((.005210+o(1))m_0^{-2}\mathcal L_N\)。主链核实后的档次判断为强 L3，有 L2 潜力。 [完整稿 PDF](ostrowski_carry_spectral_gap.pdf) · [完整稿 TeX](ostrowski_carry_spectral_gap.tex)

| 文件 | 页数 | 内容 |
| --- | ---: | --- |
| [完整技术稿 v0.48r1](ostrowski_carry_spectral_gap.pdf) | 325 | 满平方、Type I、嵌套余因子、真 Rosser 支撑及其他结果的现有证明。 [TeX](ostrowski_carry_spectral_gap.tex) · [修订前备份](研究记录/ostrowski_carry_spectral_gap_v0.48.pdf) |
| [逐偶陈氏聚焦稿](研究记录/chen_fixed_target_consolidation.pdf) | 214 | 保留逐偶陈氏的原证明区间，抽开旋转窗分支与旧总述。 [TeX](研究记录/chen_fixed_target_consolidation.tex) · [页数核算](研究记录/逐偶陈氏篇幅核算.md) |
| [逐偶陈氏共用引理审读稿](研究记录/chen_fixed_target_shared_transfer.pdf) | 215 | 重写真柱守卫、掩码归一与末窗口估计，另给圆周和整数盒共用的收缩步骤。 [TeX](研究记录/chen_fixed_target_shared_transfer.tex) · [核对范围](研究记录/逐偶陈氏篇幅核算.md#共用引理审读稿) |
| [数字条件下的陈氏定理 · 导读](chen_two_digit_classes.pdf) | 10 | 陈氏半权、真 Rosser 支撑与 Zeckendorf 借位的摘编。三条主要上游估计的证明见完整技术稿。 [TeX](chen_two_digit_classes.tex) |
| [指定旋转窗的双素数 · 专题稿](prime_pairs_in_prescribed_windows.pdf) | 11 | 任意固定 \(1/4<\beta<2/7\) 的指定中心双素数下界，例外 \(o(Xw)\)。按页引用完整稿中的双窗转移与局部补全。 [TeX](prime_pairs_in_prescribed_windows.tex) |

## 本轮核对

Claude 的四席审查以 v0.37 为底本，覆盖终端逻辑、筛预算、真支撑分解和 Zeckendorf 专用借位。随后三席分别核对了满平方、严格 Type I 和嵌套余因子。本轮由三席独立复核通用全阶圆周反射的母估计，分别重建终端体积、Zeckendorf 借位和极端目标。末窗口可用同一阶 Gowers 矩的三次根完成，技术修订编入 215 页审读稿。 [原交接](../../研究接手/Claude交接_第12篇平均估计越过三分之一.md) · [独立二读](研究记录/逐偶陈氏篇幅核算.md#共用引理审读稿)

交接的九处修改已入短稿或技术证明。真 Rosser 和自适应截断的陈述补齐假设，筛预算明示 \(.005210087751p_0\mathcal L_N-\mathcal R_N/2\) 的主项。补记 \(p<N^{.99995}\) 的截断、全一窗口外的任意部分商、嵌套余因子的最小素因子处理、隐含常数与阈值、周期缺类和有限近共振例。筛预算和指数余量仍很薄。

用 pdfLaTeX 各编译三遍。导读与专题稿的 PDF 链接回到同目录的完整技术稿。第 12 篇旧稿备份的 TeX 与 PDF 均已保存。数字例可在「计算机检验」运行 `python -I -B -X utf8 check_chen_short_examples.py`。筛预算在「研究记录」运行 `python -E -s -B -X utf8 check_chen_full_square_budget.py`。 [有限例回执](计算机检验/chen_short_examples_receipt.txt) · [薄窗独立二读](../../研究接手/二读/2026-12-02_FordMaynard目标对偶.md)

严格薄窗的新证明确认了 \(\beta<2/7\) 的下界。端点和更窄窗的续证留在研究记录，待独立复核。 [端点研究 TeX](研究记录/chen_endpoint_fm_weight_transfer_section.tex)
