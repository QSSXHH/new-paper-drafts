# 2026-12-04 · 稀混进位与半格接合换席复放

## 第 13 篇 B3

**局部支撑。** 对每个可用低端余类，真实进位总数得到一个整数区间，进位余类与高端数位同余共同判定非空。对固定底、数字模数和有限的额外筛除，非空时满足两腿与底数严格互素的分解有一致的正比例。复合底的严格互素条件不可简化成不能整除底数的乘积条件。 [局部证明](v161_p13_local_carry_support.pdf) · [精确进位复算](v161_p13_local_replay.py)

**陈氏转移。** 若目标在 \([u,k)\) 的数字全为零或全为 \(q-1\)，低端 \(q^u\) 至多是对数幂，先按下端字与 \(q^k\) 的实际区间同步借位。一个稳定胞上两侧数字同余化为素数腿的一个数字同余。双端对数幂范围保留原 Chen 系数和实际整数密度。进一步在 \(q^k\ge N^{1-\xi}\) 且 \(\xi>0\) 固定足够小时，短窗的 Chen 系数仅损失 \(O(\xi)\)。相容类中 \(\gg N/\log^2 N\) 个表示与两腿严格单位条件同时成立。取素数在 \(I\)、两个三素数倒换项在 \(N-I\)，Cai–Lu 的 Lemma 3 及 Remark 按胞宽支付普通余项，第 04 篇按原数字相支付各个扭项。原论文的数字筛输入参与此转移。 [短胞证明](v161_p13_synchronized_carry_chen.pdf) · [双端审读](v161_p13_synchronized_carry_cold_review.md) · [短胞独立冷读](v161_p13_short_cells_cold_review.md) · [原筛定位](v161_p13_local_sieve_audit.md) · [Cai–Lu 原文](https://doi.org/10.4064/aa-91-4-311-323)

**与 Claude 交接。** 18:09 GMT 的 B3G6 两席审读支持多段长窄窗路线。B3G7 的 Theorem NL 用 GRH 型字符和处理幂次低端模数。本轮用短窗输入覆盖对数幂低端的明确子族，并给出严格单位支撑的证明。全中带中一处孤立混合位及一般长低端上的高频扭相仍应单独查验。本轮是研究续稿。 [Claude 判断](../../GPT和Claude之间的文件移交/Claude判断结果.md) · [B3G7 笔记](../../chen-claude-team/agents/B3G7_unmixed/B3G7_notes.tex)

## 随机面积

**可接合的半格下界。** 真全状态转移在精确半格下有限步重置。消去线性变分后，固定深度的二次最优化给出局部严格势，允许任意真实前史。向后和向前的可达路径在一个二维截面产生二次接触，排除有限个仿射片在该截面上的精确势。 [五页证明](v161_stoch_global_reference_storage.pdf) · [有理矩阵复算](v161_stoch_global_reference_storage_replay.py)

**真实外段约束。** 允许最大格宽有界、切口与节点无须对齐，在 \(o(P)\) 个物理区间中总的两轴节点计数差至少 \(2P/3\) 时，切口代价被疏密错配下界覆盖。整周期仍需控制上述两类之外的外段及其连接。研究验收是同预算的全局半格下界或可复算的严格低风险布点。 [三页证明](v161_stoch_redteam_density_imbalance.pdf) · [真风险复算](v161_stoch_redteam_density_imbalance_replay.py)

## 换席入口

以下命令从工作区根运行。前两项分别验证严格单位进位区间和稳定胞计数。第三项以精确有理矩阵核对二次势。第四项按原风险核对疏密错配。短区间筛不等式另见独立冷读。

```powershell
python -B -X utf8 "研究接手/二读/v161_p13_local_replay.py"
python -B -X utf8 "研究接手/二读/v161_p13_synchronized_carry_replay.py"
python -B -X utf8 "研究接手/二读/v161_stoch_global_reference_storage_replay.py"
python -B -X utf8 "研究接手/二读/v161_stoch_redteam_density_imbalance_replay.py"
```

## 同步验收

本轮四份续证的 TeX 和 PDF 可从两个论文目录进入。两份 PDF 思路图分别新增一页，旧页内容和链接与同步前逐页核对。第 13 篇现行主稿为 96 页，随机面积现行工作稿为 49 页。21 个同步前版本均有 SHA-256 记录。
