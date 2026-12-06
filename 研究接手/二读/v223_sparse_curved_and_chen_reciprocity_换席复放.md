# v223 换席复放 · 稀疏弯曲驱动与原筛一侧互反

2026-12-05 GMT。三席与主席同步研究。随机主稿 7 页，伴稿 5 页及 4 页。数论研究稿 4 页。概率研究稿初评强 L3，重建工具列为 L2 方向候选。第 13 篇维持 L2 研究候选，v1.6.1 为 211 页现行稿。

## 弯曲稳定段的稀疏共用位置

在原两尺度诱导类中，稳定逗留可为有界转折长曲弧，与快回路共享坐标。普通样本多边形保留稳定弧的粗路径和内部面积。归一局部丢失面积由 \(O((\Delta_n/n^{1/s})^{2-s})\) 控制。

第二层使用互不重叠的三点回返识别快回路，主尺度 \(h_n=n^{(\alpha-1)/\alpha}\) 恢复稀有训练的路径面积。以同一记录较小尺度 \(b_n=\sqrt{h_n(1+\Delta_n)}\) 代替主尺度估计补偿，保持共同驻留加权极限，同时使归一均方 \(b_n^{\alpha/(\alpha-1)}/n\) 消失。固定掩膜和根截断先行，最后用小根变差和大根可积性移除掩膜。样本网格最大间隔要求 \(\Delta_n=o(h_n)\)，允许有界测量误差。模型保留对诱导分支、快回路拟合和慢段弧几何的假设。

主稿应用以两个中性分支的同平面曲弧和快回路给出可恢复的非 Marcus 慢跳及独立括号跳。5 页伴稿以原生 LSV 观测构造相同端点可有不同内部面积的真曲弧，并证明只有曲率限制会容许慢段假圈。它的未知畸变结果适用于位置窗口及尺度辨识。4 页混叠稿采用精确二进周期和独立相位的扩展类，真实中心慢流符号相反，而固定二进间距的临界实验无法一致辨别。在给定几何和基线后，临界总变差可精确计算；不同采样设计的最优界仍开放。 [装饰极限](https://doi.org/10.1214/24-EJP1231) · [非 Marcus 极限](https://arxiv.org/abs/2312.15734)

## 第 13 篇原色散

**2026-12-05 v224 勘误。** v223 原稿逐项取 Fourier 系数绝对值时漏掉了一个短腿长度 \(V\)。旧版该项推导撤回。现行证明以真实短素数对的比值纤维恢复，并覆盖原中心项。其余两类物理剪枝、原相位互反和固定列归约照原结论。冻结条目指向勘误前的原件。 [v224 完整证明](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/short_factor_ratios_in_chen_dispersion.pdf>) · [v223 已校正稿](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/one_sided_reciprocity_in_chen_dispersion.pdf>)

两条真实短倒换的物理筛行可扣大的 \((d,(b'-b)/Q)\) 和真短素数模下少量指定伙伴筛模类。原未交换主相位通过一侧互反精确变成带旧类相位的单一 Kloosterman 分式。实际 \(h/d'\) 在模 \(dQb'\) 上注入，保留原符号和光滑权。固定余类的全列均方补全上界比所需平方尺度大 \(X^{.048+o(1)}\)。下个验收是让 \(d,b'\) 的实际权进入固定频率的带符号抵消，并核对中心项。 [Pascadi 推论 4.9](https://arxiv.org/html/2611.34917v1) · [Wright 定理 2.1](https://arxiv.org/html/2604.25177v2)

## Claude 互读

19:06 的 FG9 冷读支持 FG6 的有限域局部估计，使发糕项目定理 1.2 的原局部条件有证明。FG7 的指数 1 仍由 FG10、FG11 审查。整数筛继续用实际固定余类做目标；若有限域工具要迁移，须在该类真权支撑上另证所需估计。 [Claude 判断结果](<../../GPT和Claude之间的文件移交/claude判断结果.md>) · [FG9 记录](<../../chen-claude-team/agents/FG9_FG6_coldread/REPORT.md>)

## 换席复算

从工作区根目录运行。四份本轮精确复算和两份陈氏旧账均走统一入口。

    python "研究接手/复算/verify_handoff.py" "研究接手/二读/v223_sparse_curved_and_chen_reciprocity_换席复放.md" --replay

## SHA-256 · 冻结文件

- [原未交换窄窗陈氏相位 TeX](<../基线快照/2026-12-05_v223原筛谐波勘误前/one_sided_reciprocity_in_chen_dispersion.tex>) `797a2830f7507c17a89218e5f73b8dc71a261432307c2d3df238c5b305f32510`
- [原未交换窄窗陈氏相位 PDF](<../基线快照/2026-12-05_v223原筛谐波勘误前/one_sided_reciprocity_in_chen_dispersion.pdf>) `2c9ce92489b2178a7405f4c0d1ffea4e0de0978b1498d4503d67eec5cbd7f06a`
- [稀疏弯曲稳定和面积重建 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/reconstructing_sparse_curved_two_scale_drivers.tex>) `329d090fd3883581f2297f49e18b593abadfa95e94048133934c9f9eed9d4be6`
- [稀疏弯曲稳定和面积重建 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/reconstructing_sparse_curved_two_scale_drivers.pdf>) `85f4f63b93e75866481f66dc0e33c0cff197363b6fcb9b8d5ba142dedd93caac`
- [有界转折与天然间歇弧 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v223_bounded_turning_position_windows.tex>) `292cacb173bab16ea551a50a0707906a42454b8dcd47bc05c8001623f9f85a11`
- [有界转折与天然间歇弧 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v223_bounded_turning_position_windows.pdf>) `b39bcbe42eaff0b3707c0c484f2b64c44252ad6249463f5c5e219e6118bf7ca5`
- [固定二进网格的面积混叠 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v223_lattice_aliasing_of_ordered_area.tex>) `05c9ebcf77412142e8f93a5b4afbe48d5da3d622b67a676ad4d0b6fbbf5f2064`
- [固定二进网格的面积混叠 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v223_lattice_aliasing_of_ordered_area.pdf>) `d8c2141dcba0258c5148a2458b5fbe4f76b7bbc8a77323ba546b981fe42fda28`
- [数论席交接](<../基线快照/2026-12-05_v223原筛谐波勘误前/v223_one_sided_reciprocity.md>) `af54279b467fa01a567b4a7d16bdedcdbe8b001a7d2c1c9e4c28f3f20e31b9cd`
- [曲形窗口和最新主稿二读](<v223_curved_position_cold_review.md>) `4a31c946fc1145a4ac631f4c320f86da0cc09b6bb38d283380fb267e31e8e34f`
- [二进混叠和主稿变差二读](<v223_lattice_aliasing_audit.md>) `9422656564568285e62566d16a3398080fdb23927dd6cd1575d1d835492d56a4`
- [主席交叉审读](<../基线快照/2026-12-05_v223原筛谐波勘误前/v223_cross_audit.md>) `f00c3ccd8e75a6128f62d0879f09aea519735c86ce590d241f713767806f08f4`
- [数论真行、逆元及稀疏固定列复算](<v223_one_sided_reciprocity_replay.py>) `d4a284543004dfd48ed88af3ebee0c300da16f0d316be3b1acd4e987cb6b43b9`
- [主稿曲形签名和补偿尺度复算](<v223_sparse_curved_replay.py>) `eee1dc290eb8265d9afde18514bb2c18921f73752f891e5330a766e1d9592112`
- [几何、自然 LSV 和假圈复算](<v223_bounded_turning_replay.py>) `746ef46fe4dd9aea258cb1f428885f19b8808c7cef78f00fdf6c97c853cee821`
- [相位耦合与有序慢流复算](<v223_lattice_aliasing_replay.py>) `9797457dcda6782a3510134fd48a7bb4bcf5a115dba9e7e9f6f3c88e05f53ebd`
- [v222 真实筛行完整谐波与交换乘积](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/true_row_cuts_and_reciprocal_chen_phases.tex>) `af095f21ad9e31c60ed283e1e400ae9411d028f29a9ea6d6d921796f7f5c54a9`
- [v222 共用坐标密采慢方程](<../../新论文成稿2/弱依赖驱动的粗路径极限/recovering_two_scales_from_shared_positions.tex>) `ece14a3a4d6aa5ed167d2a7c42972129292fd728790767241cf0a6d6c45ae911`
- [v222 多方向折返位置窗](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v222_repeated_turnback_position_windows.tex>) `0e42e91b6a4d85b873d327d098d2c752e18e07c0d4177d236208025c5bc2a5c1`
- [v221 素数局部投影](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/prime_local_projections_in_short_chen_dispersion.tex>) `815abc833352a8479077d7cb44370883fd867b863b70d188295cd2373bf8567b`
- [v220 原始最高模数色散](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/rosser_support_and_primitive_chen_dispersion.tex>) `5f6d4e52260b565ed58c8845b3872134dee427ad2201fd5b7f02f789a363e6a2`
- [v221 截面二阶矩校准](<../../新论文成稿2/弱依赖驱动的粗路径极限/inducing_calibrated_areas_with_square_integrable_chords.tex>) `9b3336956f203fa735332f7903d91c2175e7c1e343141def4cf06d0705939a73`
- [v220 有限像物理粗极限](<../../新论文成稿2/弱依赖驱动的粗路径极限/calibrated_area_limits_with_finite_markov_images.tex>) `de5e7ddaefac69b1569fde43668c7680a6e25abb81098585c788e9f130ac3cfc`
- [第13篇现行 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.tex>) `9b7caba621e18b89e1ed9ef0249fe72ac323ef313cda088a9e1fd46200dc5729`
- [第13篇现行 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.pdf>) `686277a3e978a8c06b8afd16c038ec951c3f20c762e20ce444c84fdbc8a24b37`
- [原三臂近顶预算复算](<v204_additive_middle_digits_replay.py>) `97833fa14b7586b838787afa1b5da08bc39fe7c9cc122fee34607baeb2f88512`
- [原短窗陈氏预算复算](<v200_short_chen_bracket_certificate.py>) `8362d964a7b034bbda1cfcb174fa944af40c62bdfe0aefa225871ce2cb576d3c`
- [统一换席复算入口](<../复算/verify_handoff.py>) `80c2a5976ce610a3442e80682fbe81680e20e13c75d98e173602240a5dd4830c`
- [上轮冻结回执](<v222_true_rows_and_shared_positions_换席复放.md>) `446ab9c94d985605e9fe1925ffb7bdb745f33a9a0ee9a0b6dcaa615cf2e02964`
