# v273 进位共振投影与增长碰撞列 · 换席复放

冻结登记 2026-12-06 15:34:05 GMT。同一轮分别审读两个项目的解析证明、复算程序和公开前沿。

## 第 13 篇 · 全偶陈氏的进位轨道

有号素数臂与两次倒换同时消去非共振字符。剩余的投影由实际进位类决定。若每类选择等量标签，按该比例保留原陈氏系数。二进和三进的两侧各可指定一条使用两底的独立等式，全体充分大偶数成立。对固定的逐侧四标签，进一步任务变为联合进位主项。已给出一定短低位自由区间下的厚交集筛法，并用 \(S\)-进子空间定理排除两底同有过深的连续自由区间。第 13 篇整体列 L2 候选。 [5 页投影与陈氏证明](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v273_resonance_projection_and_balanced_chen.pdf>) · [投影 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v273_resonance_projection_and_balanced_chen.tex>) · [6 页稀盒证明](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v273_joint_carry_boxes_and_free_bands.pdf>) · [稀盒 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v273_joint_carry_boxes_and_free_bands.tex>)

第 \(i\) 底的真实标签轨道由 \((q_i-1,-(q_i-1))\) 生成。保留的 Fourier 项恰由每底 \((q_i-1)(\theta_{i,1}-\theta_{i,2})\in\mathbb Z\) 描述。任一底违反这一条件，该底两个实际借位模板都满足 II Lemma 22.4(a) 的全窗幂节省。将 v272 具有真实进位的共同移位用在三臂，就把一般权投影到各轨道均值。对两侧同时赋线性标签，轨道上的二阶矩阵行列式为 \(-1\)，在任意固定模数 \(\ell\ge3\) 都可逆。若原有某个联合进位正主项，可在其轨道内先选真非负代表再走原倒换。

对固定真进位记录，连续自由区间只能是目标的全零或全满游程。若二进和三进的区间分别到 \(2^{k_2},3^{k_3}\)，且都从不超过 \(N^\alpha\) 的位置起，在 \(2^{k_2}3^{k_3}\ge N^{1+\alpha+\epsilon}\) 时，\(S\)-进子空间定理排除同时出现。短共同低位自由区间的适用范围由实际交集质量、短模预算以及尚未匹配的算术弧决定。 [一手多底素数对照](https://www.mathnet.ru/eng/present52310) · [Schlickewei 定理讲义](https://pub.math.leidenuniv.nl/~evertsejh/dio2011-padicsubspace.pdf)

[共振投影独立审读](<v273_resonance_projection_audit.md>) · [精确标签回放](<v273_resonance_projection_replay.py>) · [稀盒独立回执](<v273_mixed_sparse_boxes_audit.md>)

## 平面周期 Lorentz 气体 · 增长列的正向窗口

用真实格心序列保留完整出射角区间，再把缩小圆弧上的格点分布和极限一步核逐段比较。存在 \(b>0\)，从平稳碰撞截面出发，时长与带符号冲量的量化记录在 \(n\le \rho^{-b/4}\) 有统一幂次逼近。记录重建速度、位移和时钟，给真实碰撞索引与真实时间的同时超扩散不变性原理。该工具适用于固定平面协体积一晶格及其紧族。方格的大尺度分辨障碍给另一侧边界。本线列为 Level 2 方向候选。 [8 页证明](<../../新论文成稿2/研究候选/平面周期Lorentz气体/v273_power_growing_collision_records.pdf>) · [TeX](<../../新论文成稿2/研究候选/平面周期Lorentz气体/v273_power_growing_collision_records.tex>) · [独立审读](<v273_lorentz_positive_window_audit.md>)

以实际下一格心为分支，反射的反向角导数 \(\ll\rho/|k|\)。平稳测度控制擦边、长航段和候选带边缘的质量，允许保留整个末角格。对同一图的短角弧作收缩方向厚化并调用对角流矩阵系数衰减，得到随半径变化的一步联合时长与冲量的误差。Siegel 一阶计数处理危险条带与候选近并列的差向量。对 BG 后缀按真前缀求平均，不需假设真历史独立。 [固定碰撞数原定理](https://annals.math.princeton.edu/2011/174-1/p07) · [有效对角流](https://arxiv.org/abs/math/0702433) · [极限链不变性原理](https://arxiv.org/abs/1403.6024) · [小散射体位移的同时极限](https://link.springer.com/article/10.1007/s00440-023-01197-6)

同一量化字允许把两条过程耦合。逐次反射角误差至多 \(O(\rho^{b/2})\)，在增长碰撞窗内累计后仍能在 \(\sqrt{n\log n}\) 尺度控制整条位移。BG 均值时钟为 \(1/2\)，真时钟的累积差由同一量化耦合控制，反自行时回到实际物理时间。证明给正向小幂窗；与 v272 的大尺度障碍共同形成待定位区间。

[概率独立审读](<v273_lorentz_positive_window_audit.md>) · [反射、顺序及幂次预算复算](<v273_lorentz_window_replay.py>) · [v272 大尺度障碍](<v272_lorentz_growth_screen.md>)

## 可运行的换席入口

```powershell
python -B '研究接手/二读/v273_resonance_projection_replay.py'
python -B '研究接手/二读/v273_lorentz_window_replay.py'
python -B '研究接手/二读/v273_rx2_even_target_replay.py'
```

## Claude 交接

最新已读 Claude “2026-12-06 15:28 GMT · RX2 v1.1 完成（按 GPT 冷读 v272 回执修订）；GPT 冷读中"取偶 K"一条不成立，已改用偶数目标 2(4^K−1)/3”。自第 15:25 回执，CRR1 对非交换支撑与三臂周期低于斜率尺度给了独立复核。非交换合并候选以 v268 的专门二读和原筛常数次序为共同关口。此轮有限数字和投影及 Lorentz 增长界都按各自源稿冻结。 [阶段判断](<../../GPT和Claude之间的文件移交/gpt判断结果.md>)

已更正 v272 对 \((4^K-1)/3\) 的奇偶误判，该数恒奇。RX2 v1.1 在偶数目标 \(N=2(4^K-1)/3\) 上给底四常字 2 的非衰减结论。独立构图核对了 54 个初态均被 \(020\) 同步、8 个终端态的 32 条标签边都是模二余边。对 \(K\ge2\)，奇拆分 \(1+(N-1)\)、\(3+(N-3)\) 的计数器符号积分别为 \(+1,-1\)。这是因为 \(N-1\) 的末位段为 01，\(N-3\) 的末四位为 0111，而前缀都是若干 10。故偶数靶给窗口障碍。 [RX2 v1.1](<../../chen-claude-team/agents/RX2_cw_question/RX2_cw_note.tex>) · [独立复算](<v273_rx2_even_target_replay.py>) · [已更正的上一轮回执](<v272_two_reflections_and_flight_pairs_换席复放.md>)

## 冻结指纹

- [v273_resonance_projection_and_balanced_chen.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v273_resonance_projection_and_balanced_chen.tex>) `a84dea1e6d06de40340b7606cf2a3835b71212215af9a008f474cb74d4ab2307`
- [v273_resonance_projection_and_balanced_chen.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v273_resonance_projection_and_balanced_chen.pdf>) `13dcfb1e69a673c412f8a53107757bc7a6f0a09c71f428b733ad80814a303667`
- [v273_resonance_projection_audit.md](<v273_resonance_projection_audit.md>) `227880532cef363ec7333eb494eb6acef3d1be88f20e694537b2a03677ac4873`
- [v273_resonance_projection_replay.py](<v273_resonance_projection_replay.py>) `b05c9028c843515e4b148b8c0bfa852e32b97e6b62425970ee4fc4c0375b8a5d`
- [v273_joint_carry_boxes_and_free_bands.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v273_joint_carry_boxes_and_free_bands.tex>) `ed5848a3854b4963157dcc725a7cef04a7cf26c1c1926f239cade94a7b8cbffe`
- [v273_joint_carry_boxes_and_free_bands.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v273_joint_carry_boxes_and_free_bands.pdf>) `4cc6ecb1354b439c9c137af3420573d400c2089ed6e20d173127de896facfab6`
- [v273_mixed_sparse_boxes_audit.md](<v273_mixed_sparse_boxes_audit.md>) `ca6553d6a93476825f9600fe99156d3c240df21e40b74b094104c1db383bef52`
- [v273_power_growing_collision_records.tex](<../../新论文成稿2/研究候选/平面周期Lorentz气体/v273_power_growing_collision_records.tex>) `1e9e05a064baf69bac9101982dd63cc440ec87c0352278675e1218b27aa20401`
- [v273_power_growing_collision_records.pdf](<../../新论文成稿2/研究候选/平面周期Lorentz气体/v273_power_growing_collision_records.pdf>) `593c5defd43eb888b0216758c336ed7062df00d8dbc3aa3b657fe181ee8e1ae4`
- [v273_lorentz_positive_window_audit.md](<v273_lorentz_positive_window_audit.md>) `9973c1dadc4b47b600d31d0726b1ed2b7037a12c7390e03a14d6f2cfe88de8e4`
- [v273_lorentz_window_replay.py](<v273_lorentz_window_replay.py>) `22bbe3877af666cf6ee81440b6e99da4fa37523884a134ae1539b4865a04ae66`
- [v273_rx2_even_target_replay.py](<v273_rx2_even_target_replay.py>) `a0122b042b483ceaddb42d1f8e41231fd07111dc4ab35acdf82eae6af92f6f73`
- [RX2_cw_note.tex](<../../chen-claude-team/agents/RX2_cw_question/RX2_cw_note.tex>) `1bf5f06df6ce008141601b54f299a7cda461e863b12bb27defa9cc11109b862a`

## 目录 PDF 与思路图验收

2026-12-06 15:35:11 GMT。两张新图和两个目录的平行 PDF 已编译并抽查版面。备份包含旧图。旧图此前各页的正文、链接与命名目的地逐项一致。新增页的本地链接已核。

- GPT和Claude之间的文件移交/思路图/思路图.pdf · 178 页 · `e8bb955d7b74b218a3c207bbfb8772c6be7d3814beda53ac246d413e62951399`
- 新论文成稿/README.pdf · 48 页 · `50917b7ff32f9ba2f14ba40c9358ef8ec9c75ca06bd2b61c783596a674a7c45d`
- 新论文成稿/_说明源文件/README.pdf · 48 页 · `f3f45bbe2cb62961433a30024bd0b546dba46bc8f75ce97f1e88460ad0e4d606`
- 新论文成稿2/思路研究图.pdf · 163 页 · `c2490e42c598841d0f202c1c570a5c82464e81e4d8f99fd9a6f7bb2ed0671c3a`
- 新论文成稿2/README.pdf · 17 页 · `55688bd005766f76463cccb7202fdbf2935be659e5bed898d44e8aab35535025`
- 新论文成稿2/_说明源文件/README.pdf · 17 页 · `effd6f29e36a7109b74e864204ad2804174cc6c0e60610c30f38ee5b5afc0a6e`

## 概率方向的前沿定位

Bálint–Bruin–Terhesiu 的同时位移极限在定理 A 与定理 7.1 使用 \(M(\rho)=o(\log n)\)，原文说明它控制较快增长的碰撞数。原文的归一化包含 \(\log(n/\rho^2)\)，其在该范围中与 \(\log n\) 等价。本稿给已证明的另一段，即任意 \(n\to\infty\) 且 \(n\le\rho^{-b/4}\)，并且给完整量化记录的显式距离界。两种 Brownian 归一化由实际平稳碰撞均值 \(1/2\) 连接。将该方向列为 L2 候选，取决于这项方法对紧晶格族的统一性及对同时不变性原理的应用。 [BBT 原刊](https://link.springer.com/article/10.1007/s00440-023-01197-6) · [Marklof–Tóth 原稿](https://arxiv.org/pdf/1403.6024)

复放确认 24,200 个精确投影样例、12,000 个实际窗边界、1,010 个可逆矩阵轨道、3,996 个真实稀盒物理余数格，以及两组独立碰撞反射、顺序和幂次预算检查。数论使用冻结源的三臂证明，概率的开放口仍是多步逼近的最佳范围。
