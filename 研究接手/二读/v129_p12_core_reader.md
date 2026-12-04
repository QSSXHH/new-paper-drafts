# 第 12 篇定理 1.1 独立读者复核

2026-12-04 UTC，以现行 138 页核心稿为准。**定理 1.1 的正向证明可从 §1–8 加文后公开参考顺读。** 这条路径无需第 9–22 节、历史证明卷、第 06 篇或内部席位报告作为数学输入。这里的“可复算”包括可重算证书及可逐行检查分析证明，两者的核验范围不同。 [138 页核心稿 TeX](../../新论文成稿/12_Ostrowski进位谱隙与共振/研究记录/核心稿/核心稿_第01至22章_逐偶陈氏与极薄物理片.tex)

1. **§1 → §3。** 定理 1.1 的标签为 thm:core01-fixed-target。每个非平凡字符对的有限群缺陷使至少一轴有固定阈值、正下密度标记。§2 的真柱、守卫和两腿端点是底座。§3 从四标记见证 prop:core04-marker-witnesses，经同一原子内的条件收缩，给定理 3.3 thm:core04-marker-decay 的固定任意反射角圆周幂衰减。解析筛链实际需要圆周版。专家优先重做证明中的四类目标边界，核对配对点处于两腿同一真实终端子柱、两边余尾都可续，以及原子相对质量可反复使用。逐目标一致性由这一关提供。

2. **§4 稀疏反向可从主链跳读。** thm:core04-sparse-defect 与 prop:core04-small-defects 论证无足够递推缺陷时的傅里叶障碍，连同 §4 的等价判据解释条件来源。§1 已直接给定所需的增长与正下密度，引用的是 §3 的正向定理。§5–8 只调用正向圆周输入。§1 叙述中的零缺陷例子和 §4 幅值下界均可独立保留。

3. **§5 严格 Type I。** thm:chen-core-strict-type-I 从固定阶 \(U^{k+2}\) 进入。lem:chen-core-finite-height-digit-discrepancy 在 TeX 的 1887 行附近。DMS arXiv v2 Thm. 3.13 的公开输入是平行多面体 ETK，单位边向量给频率投影权。核心稿另给自己的边向量横截、有限高度误差和采样归一。DMS Prop. 6.14 是一般整数移位差分，2039 行起的段落也给了零延拓后的短 Cauchy–Schwarz 证明。DMS Lemma 6.15 在这条链上由 §2 核心守卫及 §5 自证的 lem:chen-core-two-guards 取代。低侧去掉整数父区间的两个极端子词，高侧去掉真圆柱的两个极端子弧，覆盖共轭两腿的正负位移。专家核查点是每条活动边的支集交叠、逐模最坏起点的异常集预算、末窗条件取样，最后用同一 \(k\) 抵达 §8 的 \(.9995\) 周期指数。 [DMS 原文 v2，Thm. 3.13 和 Prop. 6.14](https://arxiv.org/abs/2109.04068v2)

4. **§6 → §7。** thm:core06-full-square 把单位类、逐模的乘积区间和加性相位保留到短腿尺度的每个严格水平。thm:core07-nested-dispersion 另要求 \(E\ge X^\varepsilon\)、\(Q_0X^\varepsilon\le M\)、\(Q_0E^2X^\varepsilon\le R\)，以及固定 \(r,o\) 的长腿权在各内因子 \(e\) 上共享。专家应逐行重做 §6 的条件 Haar 化到最后二阶采样，并核 §7 开平方后实际的单位 CRT、按公因数 \(G\) 的 \(1/G\) 归一和各频段正核。最后验证 §8 的逐模极化系数放在 \(\omega_{o,e}\) 后，长腿权仍共享。有限归一复算涉及 55,738 个单位 CRT 条件、27,654 个相容载体和 3 个精确分母。

5. **§8 原 Rosser 正号与两次 Vaughan。** lem:core08-rosser-gaps → lem:core08-nested-divisors → prop:core08-rosser-vaughan → cor:core08-both-weights。公开基准是 Iwaniec §3 的筛权和 §4 的主项递推。上权在首个失败的奇槽停止、下权在偶槽停止。低权取出最大素数 \(q\) 后，剩余槽位变成上权并把水平除以 \(q\)，故实际和是 \(1-\sum_{q\mid v,\ q<z}U_{N^D/q,q}(v)\)。固定参数的解析阈值核到初次与第二次 Type I 分别为 \(.9995,.9951\)，满平方余量 \(.9998\cdot .4992=.49910016>.499\)。真正的审读点是任何删素因子后的实际支集和唯一的逐箱 \(k=oe\) 选择，以及二次 Vaughan 时将盒内对数切口精确分离后，保留下来的权重不依赖内因子。 [Iwaniec 原文，§3–4](https://www.impan.pl/shop/publication/transaction/download/product/102606?download.pdf=#page=4)

6. **§8 两个真实倒换与定理 8.10。** lem:core08-integer-log-cuts、lem:core08-switch-bv、lem:core08-switch-volume 分别提供整数切口、普通零相位及真实体积。两族有序三素数是 \(z\le r<y\le s<t\) 与 \(y\le r<s<t\)，在原签名下扣 \(1/2\) 和 \(1\)，保留真实 \(rst\ge N/P_*\) 和同一物理单位类。非零相位用 \(m=rs,t\) 两腿，整个两侧位置权交换后可由反射对称继续用定理 6.1，且 \(.999(1-10^{-5})a_J-B_J\ge .00032868332\) 给短腿余量。lem:core08-pointwise → prop:core08-ordinary-masses → thm:core08-digital-chen 再作有限群 Fourier 反演。专家优先核两个真实切口的唯一归属、普通乘法大筛零相位与相同非零模的正确消去，之后才是积分表的数字。区间积分程序重跑给净下界 \(23852271065/10^{12}\)，严格大于 .02385。

从仓库根目录可重算四段独立有限检验。全部用标准 Python。预算脚本导入同目录模块，以下参数保留脚本目录的导入路径。

    $record = '新论文成稿/12_Ostrowski进位谱隙与共振/研究记录'
    python -E -s -B -X utf8 "$record/check_chen_true_rosser_redistribution.py"
    python -E -s -B -X utf8 "$record/check_chen_both_rosser_budget.py"
    python -E -s -B -X utf8 '新论文成稿/12_Ostrowski进位谱隙与共振/计算机检验/check_chen_core07_normalization.py'
    python -E -s -B -X utf8 'chen-claude-team/agents/R3_p12_reflect_typeI/code/check_margins.py' 0 200

本轮重跑通过。末条是可移用的读者辅助检验，种子 0 实际检查了 1,674 个非极端样本，零失败，最多每种父类两个极端子词。数学必需的是核心稿中的守卫证明。上述有限检查和 TeX 标签闭包并不能判定四标记、条件平均或两次 Vaughan 的解析正确性，仍需上述几点的独立人工核对。
