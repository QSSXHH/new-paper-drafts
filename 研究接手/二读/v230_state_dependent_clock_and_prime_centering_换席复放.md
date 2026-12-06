# v230 换席复放 · 状态依赖时钟与陈氏逐素中心化

2026-12-05 GMT。本轮结论随项目归档。概率线初评强 L3，优先作为 L2 工具方向。第 13 篇维持 L2 研究候选。长期研究目标继续执行。

## 随机分析 · 连续时钟与预定采样

在双中性间歇映射上，每个原步采用未知的状态依赖物理时长。要求每支逆像的部分钟在退出坐标中有统一 Hölder 模量，用逆支收缩把整柱累计误差压成常数。一个截面的退出坐标即使有有界密度，直接出发仍只有固定年龄。用仅在证明中引入的虚拟短年龄，才得到对平衡悬挂律的有界密度。扩充第一占据格的年龄、按上确界停柱后夹住负延迟两步，保证在再生与查询都未知的情况下仍有 \(m\) 次短窗小球概率的乘积。有限正测度 Markov 像也满足抽象引理的条件。

实际屋顶可取 \(\rho(x)=1+\epsilon x^\zeta\)，其中 \(0<\zeta<1/\alpha\)。左端真实总时钟相对中性常速的修正可长到 \(R^{1-\alpha\zeta}\)，而同支出口变化仍一致有界。窗口席重做 6,382 个停柱示例和首龄密度、有限像及奇性时钟的独立复算。局部时长根据真实物理时间换算。若原生旋转时长包络为 \(b_L\le w_L\le c_L\)，设计预算仍只要求 \(M_n/\max(n/b_L,n/a_n)\to\infty\)，其中 \(L=n^{1/\alpha}\) 与 \(a_n=n^{1/s}\)。有独立标记并取 \(s\le\alpha\) 时，已知宽度的预定采样下界同阶。上一轮的单一读出网格和面积恢复目标保留。

与 [双中性模型的稳定极限](https://doi.org/10.1007/s00440-020-00988-5)、[装饰 Lévy 过程的前向理论](https://doi.org/10.1214/24-EJP1231) 对读，本轮对象是同一实测轨道上隐含的带符号面积。前向文献提供极限和簇内曲线的刻画，新增的观测步骤是未知物理钟下的短窗辨识及采样量级控制。用于常规自然观测的有噪顺序版本仍待建立。

## 随机分析 · 无标定的两阶段顺序查询

先用间距约 \(LJ^{-K}\) 的粗扫块，每块设置短静探针与多点子弧直径护栏。相关长左胞的速度和半径保证至少有整块通过。右胞的真实子弧直径在有限网格采样后仍排除。若通过窗无长左胞，只能每隔都跨回返，连续停柱小球控制整个扫描的假通过。用返回强度和 \(2+r/D\) 的相交数，接受块数的概率阶为 \(O_{\mathbb P}(J^{K\alpha}m^\alpha)\)，起止处的 length-biased 长胞先另作概率剔除。

只对通过块附近的原选网候选进一步查询。虚拟全域银行中每个低通过窗都在某个相关长左胞内，首扫已找到该胞至少一块，所以两阶段输出在统一好事件上和虚拟全域银行一致。未查询位置可假想补齐任意有界误差，路径式证明同时有效，因而没有因标记或误差参与首扫而产生的选择偏差。取 \(0<\delta<\min(\alpha-1,1-\alpha/2)\)，实际密采成本 \(L^{\delta+o(1)}=o(n/L)\)，稳定格单独覆盖。两阶段回查允许查询早于第一阶段读到的时刻。只要 \(M_n/\max(n/L,n/a_n)\to\infty\)，对每一条固定缓变宽度律均能恢复同轨粗驱动。单位钟的原预定设计反例要求预算有固定正幂的余量，所以 \((n/L)\log\log n\) 已能区分两种协议（取 \(s\le\alpha\)）。无标定情形的顺序查询下界仍待给出。

作为相邻方法比较，经典随机微分方程也有按先前 Brownian 读数选查询时刻的最优估计。本轮通过稀有长回返的位置证据来选邻域，目标含实际带符号面积与未知步长。 [Müller-Gronbach 的序贯近似](https://doi.org/10.1214/105051604000000954)

## 随机分析 · 从位置读出截面

在标定模型中，唯一具有特定负速度的连接段携带实际下一截面状态。三个近邻等距位置的纯步割线至少有一个落在单步。两割线相等且为指定范围内的负速度即可反演真实状态。底图和逐步物理时长规律已知，随后整个回返序列只剩一个有界的共同起点误差，隐藏中心和符号保持随机。未知真实几何与未知时长规律是两个观测设定。

已知宽度时，顺序终点面积恢复的充要条件为 \(M_n\lambda(L)\to\infty\)。允许任何固定缓变宽度律，则通用顺序设计的点态充要条件为 \(\liminf\log^+M_n/\log n>0\)。与原模型的预定采样相比，已知宽度的代价少了 \(n/L\) 覆盖因子。这个例子计查询次数，标定需要精确位置，或对适当规则的时钟使用可能随样本长度指数衰减的误差。无标定的粗扫定理也能取得严格适应优势。继续比较时，须区分有界噪声下的稀疏覆盖和标定模型下的全局时间预测。

## 第 13 篇 · 密集互素频率的真实逐素投影

把实际长变量中心的移动相位收进 Gram 核，允许对每个原二十二素因子分母独立选择中心。各筛素因子在共同谐波的单位群上去掉均值，保留同一真实短素数支撑和真物理权。固定谐波下，欠秩导体 \(s=r/d\) 的反演纤维数为 \(O(d)\)，对剩余频率作加权 Parseval。一般中心中，两条真腿替换的归一误差为 \(X^{-.00783+o(1)}\)。若中心可取实际窗口中的空目标余类，即 \(a_{x_r}\equiv0\bmod r\)，各局部均值为 \(-1/(p-1)\)，一条腿逐谐波省 \(X^{-.01982+o(1)}\)，全密集频包替换省 \(X^{-.01774+o(1)}\)。

在空目标情形，零均值因子的物理像是 \(\mathbf1_{p\mid N-a_xb}-\mathbf1_{p\nmid a_x}/(p-1)\)。这是同一真窗口、同一谐波的结论。逐素归零后，其归一 Fourier 矩阵在均值零子空间等距，故范数估计无法给逐素额外衰减。方差归约中来自上一轮的余误仍为 \(O(UV^2X^{-.00392+o(1)})\)。实际目标是控制保留的整个密集频谱的两臂联动，并将幂节省接回逐偶短窗的陈氏筛。

还有两个与主关不同的实际删减。每个 \(p\mid r\) 可排除至多 \(X^\rho\) 个短素数的余类，当 \(\rho<.01566\) 时，频包变化有 \(O(UV^2X^{-.00783+\rho/2+o(1)})\) 的误差。令真权为 \(b^{it}\) 或 \(\cos(t\log b)\)，同一个 \(W\) 上，当 \(T\ge X^{.010+\delta}\) 时，实际原频包的 \([T,2T]\) 归一平均绝对值为 \(O(V^{-1}+X^{-\delta+o(1)}+X^{-.00392+o(1)})\)。这个 Mellin 结论比较的是平均时间，且不同长臂权会改变 Fourier 核。低段与无扭转方差仍开放。最近两篇 Kloosterman 分数工作可作为因子拆分的比较来源。 [Pascadi](https://arxiv.org/abs/2611.34917) · [Wright](https://arxiv.org/abs/2604.25177)

## 换席入口

- 窗口席可以从 Theorem 1 重建停柱选择、第一次的年龄扩大密度与负延迟比较，再核 Lemma 2 的真实物理时钟小球。
- 顺序席可以从精确薄窗斜率、早期残余与对角下界重建实际观测模型。回执中的有限样本只检验这些环节，渐近论证见 TeX。
- 数论席由分母中心、单位投影及 \(O(d)\) 纤维重数重建逐谐波误差预算。尝试联合估计时需保有共同 \(h\) 及实际 \(Q\) 和 \(W\)。
- 当周各项目分别记录，四项材料均附 PDF、TeX、审读入口与复算脚本。

## 文件指纹与复放

- [连续实时时钟 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/sparse_area_under_an_unobserved_intermittent_clock.tex>) `7765ca7e678a554e2f69f202c240519945bd1f59387f1e141abd8bd411baf4e8`
- [连续实时时钟 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/sparse_area_under_an_unobserved_intermittent_clock.pdf>) `d7034c9341789409eb3bc10dfa7d9f59cc1c70ed755ecb73ac34a4daaf989b4f`
- [标定截面的顺序查询 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v230_calibrated_sequential_area_sampling.tex>) `67343604b83b14a51c19acdea81e90031682206c52f86083bee7c7132d5f3297`
- [标定截面的顺序查询 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v230_calibrated_sequential_area_sampling.pdf>) `9add7024927a745dcfb2c0a0bc3a99a40cb847b70df63525285ac71aa6022bdf`
- [原陈氏密集谱逐素中心化 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/unit_centering_in_dense_chen_packets.tex>) `0920c41d0b8d811a3c8af719e4ac9b4c5cf79863cbade22fa1af6e883c515e35`
- [原陈氏密集谱逐素中心化 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/unit_centering_in_dense_chen_packets.pdf>) `7083551be20e630e9ac25477da6b28ef7aad8729a5b4ee7ced9adb77cf8484b4`
- [连续停柱的独立冷读](<v230_continuous_roof_stopping_audit.md>) `61ba8c0a506b7f810f3d4529c5233045026c354c25b18bdb111f9744a8f92b8e`
- [连续停柱和首龄密度的精确复算](<v230_continuous_roof_stopping_replay.py>) `4b710cdc731193a81b2e8d42719ed7e38cb119339cb97e13e3cd49de2d15541a`
- [顺序标定的定稿核验](<v230_calibrated_connector_audit.md>) `3949d38a3b11d34c51abfb7e2a9e85165a5221ce6433bdea1ac30eafecab628e`
- [三点割线、定位精度和真实钟偏移复算](<v230_calibrated_connector_replay.py>) `719c0178198b6ed7b6529e331a99f5af4306830dd979cdd6bbcb27c33b56ff59`
- [未知宽度与原时钟的选档 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/unknown_scale_concentrated_area_sampling.tex>) `449ba284ea8c8ede71ea1af7b2245f4b55bd834cdddbcd30088af406ca620eb4`
- [未知宽度与原时钟的选档 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/unknown_scale_concentrated_area_sampling.pdf>) `1d3ea9451ae0b323a86edb54d5a4faf736c29aa01e7436d9fbda9f0752e29fb1`
- [已知回返几何的顺序下界 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v229_width_adaptation_and_oracle_queries.tex>) `69305049995d433dd6accae2b4780c4397669cafe29a4795ebfbd822719e8bc0`
- [已知回返几何的顺序下界 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v229_width_adaptation_and_oracle_queries.pdf>) `59a9a2411e9050ed44c806cfcbec3dc4dfb346c50ef411645f0eca115ee88695`
- [真实原筛频带的上一轮定稿 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/dense_spectral_packets_in_short_chen_variance.tex>) `d299a9d2b90952a8ce63096ef23fb0f55fc53771ea7c578779813c65671a1134`
- [真实原筛频带的上一轮定稿 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/dense_spectral_packets_in_short_chen_variance.pdf>) `32a9820be4e502984cedc819dab92e9262c91f3f24d55039d0deebefdfad2848`
- [上一轮换席和全部依赖](<v229_unknown_area_scale_and_dense_spectrum_换席复放.md>) `ab287cf7838b9b85721d5c84d3ca91f7a659af3a5cd13f5640113d706590d6ea`
- [数论逐素投影定稿审读](<v230_unit_centering.md>) `7568d1de024b99abc96bbaa48d0809f09d6e3e4c4d345bd3a4b322d9f9db72f9`
- [单位投影、实际双臂和 Mellin 复算](<v230_unit_centering_replay.py>) `e77d54468c644a6d87b595c65a862c4612c30184636565a7c53ffc7e695ee61f`
- [无标定两阶段恢复 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/two_stage_area_recovery_from_quiet_return_windows.tex>) `f2db37208467a1b983e5f98ff05156c9636c14e58eedc6ae1f78af098a13940d`
- [无标定两阶段恢复 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/two_stage_area_recovery_from_quiet_return_windows.pdf>) `bd5b258c92c6a9113bb69af88483b5b7e6e091896ee4d22a73af91e728c67716`
- [粗扫筛选和虚拟银行的独立冷读](<v230_quiet_window_two_stage_audit.md>) `58e6b26aa1e2d00ab2e58bfd25b9c40d39715f5c4ba7ece93847bbe65dee2ad1`
- [两阶段子弧护栏及选档一致性复算](<v230_quiet_scout_replay.py>) `6a1a2f1732f7aff8be306f211848b88145e0bdfc3860d8d9627d6fce03536604`
- [集中面积的尖锐采样定理 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/sharp_sampling_of_concentrated_excursion_area.tex>) `41be5e67de00535ddd175f5ab39924fd33a2c5570b1948ab5bcf1fa40a887414`
- [运动覆盖与符号信息反例 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v228_motion_coverage_and_sign_information.tex>) `378ed28f237c99d7615b6e5d74351ce5279316478de0ff8ec0adf795ce24ea17`
- [原筛单一最高阶入射 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/single_top_incidence_in_chen_dispersion.tex>) `0511f64097a301e15224075c50d26e036eb850d7a9a8a5ca63cd56132cd57859`
- [弯曲稳定跳与同轨临界面积 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/probing_curved_stable_jumps_for_sparse_area.tex>) `108f9e81c89544c4df3d3d8c7bfd64b27d51de69a5f26a021f01efa528ab90ae`
- [原时钟集中面积脉冲 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v227_activity_concentrated_native_area_lower_bound.tex>) `506c946456aa3ef07847d73c4f101fe526561ab7f6a05326d025102846de0a07`
- [原筛稀有 CRT 补偿障碍 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/dense_columns_and_rare_crt_incidence.tex>) `1e3240fa9f63d2dbd84b7a1baa5d43f83f218750b18f8d9f9c550f5db9581581`
- [实际原筛模数的行列式平均 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/determinant_averaging_in_short_chen_dispersion.tex>) `f58786facc8814662c454f06d172d7e45052f193084d93eff7dcf4fb6930eaec`
- [v219 固定低类与原真割](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/fixed_low_class_large_sieve_and_the_rosser_band.tex>) `a8141785b82054cf9690f44448d85f7d41c87ee76fc2054ac844234fa59f1d82`
- [v220 Rosser 真切分和原色散平方](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/rosser_support_and_primitive_chen_dispersion.tex>) `5f6d4e52260b565ed58c8845b3872134dee427ad2201fd5b7f02f789a363e6a2`
- [v223 已勘误的短窗主相位](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/one_sided_reciprocity_in_chen_dispersion.tex>) `8c8b263dda49061d649c4459fdbd53135de3810e991eab9eb326433ba9991565`
- [第13篇现行完整稿 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.tex>) `9b7caba621e18b89e1ed9ef0249fe72ac323ef313cda088a9e1fd46200dc5729`
- [第13篇现行完整稿 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.pdf>) `686277a3e978a8c06b8afd16c038ec951c3f20c762e20ce444c84fdbc8a24b37`
- [原陈氏短窗两种筛预算](<v204_additive_middle_digits_replay.py>) `97833fa14b7586b838787afa1b5da08bc39fe7c9cc122fee34607baeb2f88512`
- [原陈氏两次倒换正括号](<v200_short_chen_bracket_certificate.py>) `8362d964a7b034bbda1cfcb174fa944af40c62bdfe0aefa225871ce2cb576d3c`
- [统一核验入口](<../复算/verify_handoff.py>) `80c2a5976ce610a3442e80682fbe81680e20e13c75d98e173602240a5dd4830c`
