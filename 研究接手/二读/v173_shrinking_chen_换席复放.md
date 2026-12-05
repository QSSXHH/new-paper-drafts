# 2026-12-04 · 第 13 篇跨底收缩窗口的换席复放

[PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/mixed_base_chen_shrinking_windows.pdf>) · [TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/mixed_base_chen_shrinking_windows.tex>)

固定乘法独立的两底。令 \(n=\lfloor c_*\log\log N/\log(2+\log\log N)\rfloor\)，\(c_*>0\) 充分小且固定。对所有充分大的偶数和所有 \(|a_i|\le\sqrt n/4\)，两侧完整数字和标准化后同时满足 \(|Z_i-a_i|\le D/\sqrt n\) 的真实粗平方自由 \(p+P_2\) 表示数，至少是 \(\mathcal M_N n^{-1}\exp(-(a_1^2+a_2^2)/2)\) 的固定比例。常数对目标和中心统一。

## 承重接口

- 数位测试由固定阶升至 \(m=4n+2\)，统一去掉两端 \(\lceil(\log N)^{1/8}\rceil\) 位。分级空层让簇内分母只增加 \(L^{12c_*+o(1)}\) 的对数预算，Nath 两套真倒换的误差仍有 \(\exp(-cL^{1/8})\) 量级。这里 \(L=\log N\)。
- 恢复固定单位余项时先将所有恒项聚成同一个独立位矩。这样整个多项式只乘这一个纯单位余项，固定模 BV 的对数节省无需随阶增长。独立位到高斯的误差用配对组合，显式保留 \(\exp(O(m\log m))/\sqrt L\)。
- 正的 Hermite 平方权给矩形内主质量，两侧线性乘子的平方给外翼上界。Mehler 和递推只用统一阶数界。以窗内上确界除回真实计数，得到窗口的高斯量级。Heisenberg 估计给这一平方权二次定位方法的次数尺度。

## 复放

运行 `python -B "研究接手/二读/v173_shrinking_gaussian_windows_replay.py"`，需 `mpmath`。复核 565 项 Hermite 精确递推系数、5 个对数预算和 35 个核质量与方差样本。完整量词由解析证明给出。

[完整推导](v173_shrinking_gaussian_windows.md) · [独立冷读](v173_shrinking_gaussian_cold_review.md) · [Mehler 公式](https://dlmf.nist.gov/18.18.E28)

2026-12-04 22:14 GMT 的正式 v1.4.0 已在现行目录核验，115 页。两处合数底空类和中段模型的表述已按 Claude 交接修正。收缩窗证明独立存第 13 篇研究记录。 [第 13 篇现行正式稿](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.4.0.pdf>)

## 输入校验

- `mixed_base_chen_shrinking_windows.tex` `4ee98eb8bc59f39bf9435b4711a1c27b8cb0ecf19098096dc657e62d51c9b8f0`
- `mixed_base_chen_shrinking_windows.pdf` `3dc2548c35d44febb9b57cd720e477a039549c80bece02938d4e97f4ea6dcec8`
- `v173_shrinking_gaussian_windows.md` `6c4256e661df95eb9c2ba40f25dd4ac322e5d20673050c1648720f2ac4900c02`
- `v173_shrinking_gaussian_cold_review.md` `aa24cd1d12e85a55c4a0bb6b0eff3dd93d707ff70e91edb40cc0a7d7df7d1ce0`
- `v173_shrinking_gaussian_windows_replay.py` `cbbae80d97987151000d7d9ee152e8de857ffaea958170208830ec9529c489b0`

## 同步核验

4 页研究稿逐页渲染检查。正式 IV 为 115 页。成稿目录 PDF 为 39 页，思路图 PDF 为 85 页。前 84 页的文字和链接校验一致，新增页 4 个入口可复放。同步前备份 12 项。

正式稿编号按两版 LaTeX 标签复核，随后将思路图第 75 页的现行稿链接切至 v1.4.0。85 页文字逐页校核，其余七个旧链接一并修复。 [编号对照](../第13篇v1.4.0编号对照.md)
