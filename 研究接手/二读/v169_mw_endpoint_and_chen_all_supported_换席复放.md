# 2026-12-04 · 二阶矩端点及数字和全支持类换席复放

## 弱依赖驱动的粗路径极限

在正则条件律存在、过滤模零可数生成的平稳适应框架下，\(L^2\) Maxwell–Woodroofe 条件给几乎每个给定过去的二阶 \(r\)-变差布朗极限，\(r>2\)。局部条件鞅用真实端点缝合，二进尺度的二阶比较可用原条件求和。条件时间平均用正 Dunford–Schwartz 算子弱型界，平方根后的量可逐层相加。另一方案在实际时刻合并细投影，独立得到统一时间二阶极限。 [七页稿](../../新论文成稿2/弱依赖驱动的粗路径极限/mw_rough_limits_v02.pdf) · [TeX](../../新论文成稿2/弱依赖驱动的粗路径极限/mw_rough_limits_v02.tex) · [独立审读](v169_MW_analytic_review.md) · [统一时间独证](v169_MW_endpoint_counter_dyadic.md) · [条件版另证](v169_MW_endpoint_counter_quenched.md)

混合时，普通单边协方差级数收敛。创新系数的前向均值差分给绝对可和的双尺度界。远过去谱测度在零频有可积权，混合使该加权谱的 Fourier 系数趋零。把原观测过程取两侧标准路径后反向，可继承 Crook 的转移算子假设。再把折线增量反序并扣去对角项，得到其猜想 6.1 的正向平稳律结论。此步骤不声称原非可逆系统的正向条件版本。6.2 的最优性另待核查。 [原始相关和独证](v169_MW_raw_correlation.tex) · [Crook 原问题](https://olivercrook.co.uk/wp-content/uploads/2016/06/CalculatingTheLevyAreaofDynamics.pdf#page=21)

7,936 个父子鞅等式与 76 个创新相关和配对已核。另一席记录 4,096 组逐时投影、多尺度预测和未完成块复算。稿例的创新只有二阶矩，未要求更高矩。具有效漂移的线性系统可按论文末节逐项复算。主要文献差异是 Cuny–Merlevède 为一阶条件定理，Galton–Melbourne 使用 Gordin 型判据，Deuschel–Orenshtein–Perkowski 使用连续时间生成元条件。Bäumler 等给随机电导上的模型定理，其条件二阶控制使用具有 \(2+\epsilon\) 阶矩的势。内部列为 Level 2 重点候选，进一步文献优先权和外审待核。 [本稿复算](../../新论文成稿2/弱依赖驱动的粗路径极限/mw_endpoint_replay.py) · [一阶定理](https://arxiv.org/abs/1202.2964) · [Gordin 型结果](https://doi.org/10.1214/21-AIHP1190) · [生成元结果](https://arxiv.org/abs/1912.09819) · [2026 随机电导](https://arxiv.org/abs/2603.18748)

## 第 13 篇 · 两侧数字和

固定底数下，任意位置指定足够小比例的数字，可按原陈氏筛级处理两个真三素倒换。主弧先把底数幂分母的所有分子加总成物理同余核，对互素分母保留 Gauss 因子，用移动数位窗给出的 Fourier 质量吸收。复合底数按各素因子赋值选择共同幂模。低导子用真区间显式公式，高导子保留两因子 Möbius 剥离和原乘积边界。主要误差相对于每个实际数字盒质量一致可小。 [五页数论证明](v169_p13_prescribed_digit_chen.pdf) · [TeX](v169_p13_prescribed_digit_chen.tex) · [算术复算](v169_p13_prescribed_digit_chen_replay.py) · [Nath 原论文](https://doi.org/10.1112/jlms.12837) · [Bourgain 原论文](https://arxiv.org/abs/1307.0398)

稀混端用不交的实际借位路径盒保留正比例原整数质量。与密混真窗和严格单位支持合并，每个充分大偶数在任意固定底数上，每个满足局部条件且具有严格单位整数分裂的数字和余数组合都有 \(\gg N/\log^2N\) 个两侧 \(p+P_2\) 表示。此为同底数固定数字和余数的 B3 结论，实际局部空类仍逐类识别。Claude 20:20 已冻结的 v1.4 仍由原流程处理。第 13 篇现行正稿 v1.3.0 的理论和新工具可供后续合稿。 [上轮真实稀混窗](v168_sparse_gap_and_weak_dependence_换席复放.md) · [严格单位结构](v161_p13_local_carry_support.pdf) · [Claude 判断](../../GPT和Claude之间的文件移交/claude判断结果.md)

## 同步核验

数论和随机分析目录 PDF 分别为 39 页和 11 页。两幅思路图分别为 82 页和 68 页，已有页的文字及链接核对一致，新增页各有 4 个有效入口。21 份修改前快照通过 SHA-256 校验。新数论证明 5 页，新随机分析稿 7 页。本轮的数论项目 TeX/PDF 与换席底稿逐字节相同。第 13 篇现行正文 v1.3.0 为 96 页。