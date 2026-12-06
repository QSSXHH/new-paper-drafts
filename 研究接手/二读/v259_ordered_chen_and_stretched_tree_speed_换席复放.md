# v259 换席复放 · 有序陈氏筛与有叶树速度

2026-12-06 GMT。分别锁定第 13 篇六页研究稿和随机分析十页定理稿。研究稿独立保存，等待第 13 篇正式版本的选稿流程。

## 第 13 篇

一条内部极端长游程把任意有限记忆和有限群约束化成固定的一侧自动颜色。允许两端 \(O(\log\log N)\) 位，保留真实中间窗与两个严格单位条件。可调用第 04 篇的素数臂与两个有序倒换。

实际中部有限缺陷的已入稿定理假定无记忆与正规稳定有效群，保留每块的绝对插入位于外层。已修订大模 Type I 的原高阶 Gowers 量词；小模用 \(U^2\)。底 11 的中部 \(S_3^2\) 例覆盖 36 个标签对。其普通数字盒主项使用第 IV 篇的 Dirichlet 零点输入，公开核对涵盖所有正整数模与全部 Dirichlet 字符。 [原始验证范围](https://math.mit.edu/~drew/grh/#what-was-verified)

密混端对有阿贝尔正规子群和循环商的有限群构造两张表，满足严格单位余数的适配色对得到两向 \(\gg N/\log^2N\) 个 \(p+P_2\)。其中包含底 17 非分裂 \(Q_8\)。十进 \(S_3\) 对则使任何固定的锁定态投影失败，且任意固定合位保持这个真反例。它指出必须按照实际退出的边保存有序矩阵，才能研究一般的带权扩展。

- 稀混冷读已核定稿 §§1–3、实际真盒、三臂量词与改动。 [稀混审读](v259_nonabelian_sparse_sieve_audit.md)
- 密混冷读已核定稿 §§4–5、非分裂推论及升底反例。 [密混审读](v259_projected_nonabelian_runs_audit.md)
- 线性缺陷加强在稀混审读 §5。它依赖正规有效群与同步，证书可复跑。留待下一席独立重推两条分析参数后考虑并稿。

## 随机分析

- 以 Harris 骨架投影、死枝的电导质量和带折扣的好点占时证明相图。有限均长时外偏正速的精确判据为 \(f'(q)\mathbb E[\lambda^{-L}]<1\)。等号及发散侧为零速。根偏阈值、无偏精确式和近无偏右侧估计均覆盖有叶树。
- 原边依首次进入揭示。叶端长管给零下极限；控制未结束死枝中的位移得到上界。以分离支撑长度律达到 \((1-\lambda)/(1+\lambda)\) 的上极限，整个闭区间都是子序列极限。
- 幂尾 \(\mathbb P(L>x)\asymp x^{-\alpha}\) 的物理距离精确对数指数为 \(\max\{1,\alpha\}\)，全程使用当前真实时间。独立席重核概率稿各行、原后代一阶矩和所有冷读边界。 [概率审读](v259_stretched_trees_with_leaves_audit.md)
- 未拉伸模型的经典阈值在 LPP 定理 4.1。随机偏置理论作用于原边偏权；这里还观察单条管中的真实位置，因而给出速度不收敛机制。 [LPP 1996](https://rdlyons.pages.iu.edu/pdf/biased7.pdf) · [Hammond](https://arxiv.org/abs/1101.4043)
- 传统无叶独立后代律收缩为几何管长。原关卡的 \(v'(1)<0\) 已有 Kortchemski 定理 2.7 和命题 2.6 的公开解析证法。新稿处理独立拉伸与死亡枝。 [公开源](https://hexagonmath.org/pdf/2611.00820v1#page=9)

## 从工作区根目录复放

```powershell
python -X utf8 -B '研究接手/二读/v259_nonabelian_sparse_sieve_replay.py'
python -X utf8 -B '研究接手/二读/v259_projected_nonabelian_runs_replay.py'
python -X utf8 -B '研究接手/二读/v259_stretched_trees_with_leaves_replay.py'
python -X utf8 -B '研究接手/二读/v259_stretched_tree_clock_replay.py'
```

- 单长段：1,863 个冻结盒和 16,765 个点。底 11 的无记忆、记忆一例各 648 个实际拆分和 36 个标签。循环中窗有 2,142,148 次精确顶点进位核对。
- 密混：91,952 次真实 carry 与历史检验，914 个均匀表示对分类，附底 19 的循环作用、底 17 的非分裂 \(Q_8\)。
- 概率：两套独立占时核分别检验 360 和 320 个精确回返系统，另核 84 个叶管赌徒破产等式。等号点的截断平均为 4、8、12、16；无偏叶式含 \(\xi=0\) 的负漂移。
- 两份 TeX 分别 XeLaTeX 两遍，核对无悬挂交叉引用；PDF 每页均生成预览。理由和证书各自独立，有限实例覆盖代数和计算部分。

## 固定指纹


| 成品 | SHA-256 |
| --- | --- |
| [ordered_carry_decompositions_for_chen_sieve.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/ordered_carry_decompositions_for_chen_sieve.tex>) | edf0136250ade64196413b1e724a188677549a741abc3b4f8555bbcf16c6ab01 |
| [ordered_carry_decompositions_for_chen_sieve.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/ordered_carry_decompositions_for_chen_sieve.pdf>) | 542de75192a259f085883f26a97bc20330d7b50958498af15ee12c50ab1a759e |
| [speed_and_nonspeed_on_stretched_galton_watson_trees.tex](<../../新论文成稿2/研究候选/树上偏置游走/speed_and_nonspeed_on_stretched_galton_watson_trees.tex>) | d9e39e78fafe451ec4a37968e6e0d3fcf34b312b1931d2649407fbbb812c0e85 |
| [speed_and_nonspeed_on_stretched_galton_watson_trees.pdf](<../../新论文成稿2/研究候选/树上偏置游走/speed_and_nonspeed_on_stretched_galton_watson_trees.pdf>) | 7bdbb222a0c16d4f13f679d333a2271d105257d1abce69cff503775c64b22104 |
| [v259_nonabelian_sparse_sieve_audit.md](v259_nonabelian_sparse_sieve_audit.md) | 9ccb23c38191d98eaef79a86d42d3cdce7ce66bc3c32ddccf376e1ea96b8625f |
| [v259_projected_nonabelian_runs_audit.md](v259_projected_nonabelian_runs_audit.md) | cbc741799215029a662491ccae06cdb90f6fb69ff8cefd3ab2911d38c37fc77e |
| [v259_stretched_trees_with_leaves_audit.md](v259_stretched_trees_with_leaves_audit.md) | f02c0fbd7af4921bb56ddd152cd62ac587275af5237e5d9b106c78c465fae006 |
| [v259_nonabelian_sparse_sieve_replay.py](v259_nonabelian_sparse_sieve_replay.py) | e59328c602788c1a0804912fe9ebeab04660d4273c620c83e55a13730a699758 |
| [v259_projected_nonabelian_runs_replay.py](v259_projected_nonabelian_runs_replay.py) | af37f544433a0f4a9ffa529b4b5d16f611cbbe06cba8c81f0c9247d71650c79f |
| [v259_stretched_trees_with_leaves_replay.py](v259_stretched_trees_with_leaves_replay.py) | 4743526566b820386d33564903491db3273d3886f66d9dc4137dad287b2dd1c8 |
| [v259_stretched_tree_clock_replay.py](v259_stretched_tree_clock_replay.py) | 7ced75fa7b531b548a867132dd211a5f541c63c8450d8aaa19f7746f1624bcef |

[上轮 v258 换席复放](<v258_noncommutative_support_and_tree_phase_换席复放.md>)
