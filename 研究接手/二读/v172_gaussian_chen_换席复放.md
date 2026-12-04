# 2026-12-04 · 跨底完整数字和的逐偶高斯窗口换席复放

[PDF](../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/mixed_base_chen_gaussian_windows.pdf) · [TeX](../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/mixed_base_chen_gaussian_windows.tex)

固定乘法独立底，给每个充分大的偶数 \(N\)，可在每侧完整数字和的自然均值上下 \(O(\sqrt{\log N})\) 尺度预先指定任意固定正高斯质量的窗口。真实粗平方自由 \(p+P_2\) 表示保留原 Chen 系数乘该窗口高斯质量的下界。二进和三进是具体应用。归一正计数的每个弱子列极限受相同高斯常数上下支配。

## 承重接口

- 固定阶数字位置事件先平滑原字区间。保留非零基数倍频消失，用最高活跃位的模底归约保证簇内非恒项。按空层分级合并位簇，跨底首项的 Baker–Matveev 下界由位簇间距消化。
- 使用同一个端点裁减位数 \(H=\lceil\exp(\sqrt{\log\log N})\rceil\) 服务所有固定阶。首尾相位落在对数中弧，外置 \(\tau\) 权用 Cauchy–Schwarz 和固定阶除子矩支付。原筛水平、半整数 Perron 的真排序和固定反射 \(N\) 均保留。
- 非负平方多项式乘在 Chen 的四项比较上。上筛给紧性和较高偶矩，下筛给高斯质量的正下界。用指数矩保证多项式在共同 \(L^2\) 稠密，对所有弱极限得到真实正计数的高斯上下支配。窗口是固定连续集。

## 复放

从根目录执行 `python -B "研究接手/二读/v172_mixed_base_central_limit_replay.py"`。已跑 10,773 个空层、126,784 项最高谐波、2,628 项除子分组、72 个带符号零矩和 802 个筛指数核对。解析证明给出固定窗口下界，复算检验的是有限接口。

独立席复核外置除子权、两套真倒换排序、正计数紧性和原筛系数。 [完整推导](v172_mixed_base_central_limit.md) · [Nath 的对数区界](https://arxiv.org/pdf/2108.09212#page=29) · [Drmota–Spiegelhofer 的位模型](https://arxiv.org/pdf/2501.00850)

## 输入校验

- `mixed_base_chen_gaussian_windows.tex` `4d3b2e005b85c1d90957a48dc1d215cc6da5718993342890a62a05012e5d0ef2`
- `mixed_base_chen_gaussian_windows.pdf` `77b3235344a5483002cdf927a1a8b58e900b378f14836951bd5873eca31a34c5`
- `v172_mixed_base_central_limit.md` `4f5941bc2f6e27334ff1ffb2d14c7b3eed84c1e957f2d10efc982bdc4779b76f`
- `v172_mixed_base_central_limit_replay.py` `33db8b62d294eaddfe4b9bd285dbd14e18b35604817145e68a45368345226ff9`

## 同步核验

5 页稿逐页渲染核对。目录 PDF 为 39 页，原思路图 PDF 为 84 页。前 83 页的文字和链接校验一致，新页 4 个入口可复放。同步前备份 12 项。

## Claude 21:51 衔接

Claude 提供了猜想 D(a)(b) 的证明报告，正在独立冷读。合数底反例可以直接复核。对 \(q=6,N=6^k+4\)，严格单位条件迫使两项个位都是 5，产生进位。其余 \(k-1\) 个零位都保持进位，逐位和为 5。顶位两项都是 0，所以两项完整数字和之和恰为 \(5(k+1)\)。四个奇偶类中有两个必空。逐整数复核 \(k=2,3,4,5\) 得到相同结论。此处的高斯窗口用乘法独立底上的正计数；精确余数空类是另一个尺度的现象。 [Claude 判断](../../GPT和Claude之间的文件移交/claude判断结果.md)
