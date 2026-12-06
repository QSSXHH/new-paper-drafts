# v224 换席复放 · 最优采样预算与真实素数比值

2026-12-05 GMT。随机分析定稿 6 页，下界独立稿 4 页。第 13 篇有 5 页修订研究稿。原数论研究稿已勘误，原始字节另列备份。现场三席与主席完成交叉复核。概率工具为 L2 候选，第 13 篇维持 L2 研究候选。

## 随机分析 · 同轨增强的匹配预算

固定非自适应观测设计，\(L_n=\min(n^{1/s},n^{1/\alpha})\)。对任意预算 \(M_n L_n/n\to\infty\)，预排 \(d=o(L_n)\) 的粗格，每格只在开头设两个短密采窗，再用粗格节点构造稳定层。主尺度窗口取快面积速率，用较小尺度的条件平稳驻留平均估计补偿。在真实周期拟合、弯曲慢段和有界观测误差下，所得粗路径与同一轨迹全驱动的 \(p\)-变差距离趋零。掩膜由预算预先确定。低、中、高根尾分别以补偿鞅、小转折逐腿和 Poisson 尾控制。

同类下界允许任何预先给定点集或独立随机设计。若 \(M_n\le Cn/L_n\)，长回返候选的强度为 \(c_\kappa\delta^{-\kappa}\)，命中期望为 \(O(C\delta^{1-\kappa})\)。因此有可能漏掉一个带独立公平标记的完整候选。观察时刻固定后给出真实几何乃至其余标记，也无法保证同轨恢复。主稿的单圆下界与上界采用同一标准整数拟合。独立四腿构造覆盖多轮廓扩展，远端快位置和总面积相同，慢终点因顺序而变。 [LSV](https://doi.org/10.1017/S0143385799133856) · [装饰慢方程](https://arxiv.org/abs/2312.15734)

## 数论 · 勘误和新证明

v223 谐波被短素数整除的原绝对值估计漏计 \(V\)。在勘误稿首面、旧作者记录、主席核对和旧冻结回执一并标注。v224 取 \(h=bk\)，让左原筛行固定、右行成为实际短素数比值。共享素数处保留完整局部矩阵，完成比值纤维得到 \(K V^{-1}\sqrt{1+BV/R}\) 的归一界，含共同模、提升和全部中心项，真实最短支仍节省超过 0.0112。该证明重新建立旧推导想要的控制并扩大模数与提升范围。

高短素数支 \(B\gg X^{.31}\) 上，新增对 \(h=bk+td\)、\(0<|t|\le X^{.010}\) 的真筛和界 \(X^{-.0045+o(1)}\)。零类与中心项均在账内，适用于这个指定选择，原全密集固定列以及不同带符号选择的交集须单独估计。 [一般 Kloosterman 估计对照](https://arxiv.org/html/2604.25177v2)

## Claude 互读

19:34 的 FG10 与 19:30 的 FG11 冷读支持发糕项目的 Case A 指数 1。FG12 将独立已核的有限域证据合成，Case B–D 的推广仍为草图。当前整数色散借鉴保存原频率关联再做完成的做法，落实的是单位行比值与零类循环。 [Claude 判断](<../../GPT和Claude之间的文件移交/claude判断结果.md>) · [FG10 审读](<../../chen-claude-team/agents/FG10_FG7_fibre_coldread/REPORT.md>)

## 换席复放

    python "研究接手/复算/verify_handoff.py" "研究接手/二读/v224_optimal_sampling_and_short_prime_ratios_换席复放.md" --replay

四项新程序核算局部比值、窗口与掩膜、同观察条件下的缺失标记和预算。同时重查两项陈氏旧账。有限程验算与正文的上、下界理论证据一并移交。

## SHA-256 · 冻结文件

- [最优双窗预算与同轨重建 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/optimal_burst_sampling_of_two_scale_rough_drivers.tex>) `4d88d0eb462a5eb874d2c01d896fc4b8bf042319e2703873706643c90e26c86b`
- [最优双窗预算与同轨重建 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/optimal_burst_sampling_of_two_scale_rough_drivers.pdf>) `cc3573947a462c91480ad9a28bc591ba6ada885092ebea2f56eecce233f97025`
- [漏采长回返与非交换慢响应 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v224_missed_cells_in_sparse_two_scale_observations.tex>) `880da72c8e08d7a625e322e9090ec6cea0043c20ea7fb335ecdd3e307b391023`
- [漏采长回返与非交换慢响应 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v224_missed_cells_in_sparse_two_scale_observations.pdf>) `355313028d6d5d19dd7645476dff23d3af0c4a34f75aa59f7da5adfd391953d8`
- [第13篇短素数比值与仿射谐波 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/short_factor_ratios_in_chen_dispersion.tex>) `ef33d6f1ede4356a3d49e34d30306be15147dd6c68ece8d188f9fefb5360752e`
- [第13篇短素数比值与仿射谐波 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/short_factor_ratios_in_chen_dispersion.pdf>) `7ce941e4e1b5f190419214f724e3a902d830ce0492a4fc349cadf1bbc044fd28`
- [v223 已校正的一侧互反 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/one_sided_reciprocity_in_chen_dispersion.tex>) `8c8b263dda49061d649c4459fdbd53135de3810e991eab9eb326433ba9991565`
- [v223 已校正的一侧互反 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/one_sided_reciprocity_in_chen_dispersion.pdf>) `ac977dc4f1ead0b829480827a3a7c8cf91b706360e990b6bc4b71dd3bb87388c`
- [v223 勘误前一侧互反原件 TeX](<../基线快照/2026-12-05_v223原筛谐波勘误前/one_sided_reciprocity_in_chen_dispersion.tex>) `797a2830f7507c17a89218e5f73b8dc71a261432307c2d3df238c5b305f32510`
- [v223 勘误前一侧互反原件 PDF](<../基线快照/2026-12-05_v223原筛谐波勘误前/one_sided_reciprocity_in_chen_dispersion.pdf>) `2c9ce92489b2178a7405f4c0d1ffea4e0de0978b1498d4503d67eec5cbd7f06a`
- [第13篇作者回执、勘误精确式](<v224_short_factor_ratios.md>) `7be0bcf741a3d8bbc25a0905184a7bdc7140252ac566513c91b17a7eee7bd1be`
- [双窗定稿、动态掩膜和校准冷读](<v224_sparse_block_oracle_audit.md>) `ee104ecf56ce39eb632bf184fbcf555333d15c971e9ce12bc544ab450375d2c0`
- [独立面积席的下界证明和主稿冷读](<v224_missed_cells_audit.md>) `a2d85b522f09bcfd0a15499b9ad372abe488a1f6f1c95521eef7d223a417ae66`
- [主席交叉复核和勘误判定](<v224_cross_audit.md>) `4a4126a7aa9b10bb85fc523270d1e24966d414607f5351c5e79136edc3ea9174`
- [分块和两窗观察预算精确回放](<v224_burst_sampling_replay.py>) `cbf37c6f10608148337cf66a637544920fcb46627ab2a92fb0d6b9c28e37de19`
- [确定性 coarse 误差与根尾审读回放](<v224_sparse_block_oracle_replay.py>) `c5a9b0961923d3b63fbe47efb9244334961f63ceb86b3197a4d16b29c93b6cee`
- [遗漏标记、真拟合及非交换流回放](<v224_missed_cells_replay.py>) `65512f4014e1d3077a01e9ccc48efb77cbd24a1953ca9c954581226246d4041c`
- [短素数比值与仿射 Fourier 展开回放](<v224_short_factor_ratios_replay.py>) `74b459f5e4b4409298fd60ae2f0e87c75b518b7da224b2c7b36cef846c0d039a`
- [v223 数论作者回执勘误前原件](<../基线快照/2026-12-05_v223原筛谐波勘误前/v223_one_sided_reciprocity.md>) `af54279b467fa01a567b4a7d16bdedcdbe8b001a7d2c1c9e4c28f3f20e31b9cd`
- [v223 主席核对勘误前原件](<../基线快照/2026-12-05_v223原筛谐波勘误前/v223_cross_audit.md>) `f00c3ccd8e75a6128f62d0879f09aea519735c86ce590d241f713767806f08f4`
- [v223 曲形稳定和面积重建](<../../新论文成稿2/弱依赖驱动的粗路径极限/reconstructing_sparse_curved_two_scale_drivers.tex>) `329d090fd3883581f2297f49e18b593abadfa95e94048133934c9f9eed9d4be6`
- [v223 有界转折粗几何](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v223_bounded_turning_position_windows.tex>) `292cacb173bab16ea551a50a0707906a42454b8dcd47bc05c8001623f9f85a11`
- [v223 二进样点混叠下界](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v223_lattice_aliasing_of_ordered_area.tex>) `05c9ebcf77412142e8f93a5b4afbe48d5da3d622b67a676ad4d0b6fbbf5f2064`
- [v220 有限像面积校准](<../../新论文成稿2/弱依赖驱动的粗路径极限/calibrated_area_limits_with_finite_markov_images.tex>) `de5e7ddaefac69b1569fde43668c7680a6e25abb81098585c788e9f130ac3cfc`
- [v222 原物理筛行与交换相位](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/true_row_cuts_and_reciprocal_chen_phases.tex>) `af095f21ad9e31c60ed283e1e400ae9411d028f29a9ea6d6d921796f7f5c54a9`
- [v221 素数局部原投影](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/prime_local_projections_in_short_chen_dispersion.tex>) `815abc833352a8479077d7cb44370883fd867b863b70d188295cd2373bf8567b`
- [第13篇现行完整稿 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.tex>) `9b7caba621e18b89e1ed9ef0249fe72ac323ef313cda088a9e1fd46200dc5729`
- [第13篇现行完整稿 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.pdf>) `686277a3e978a8c06b8afd16c038ec951c3f20c762e20ce444c84fdbc8a24b37`
- [原陈氏短窗两种筛预算](<v204_additive_middle_digits_replay.py>) `97833fa14b7586b838787afa1b5da08bc39fe7c9cc122fee34607baeb2f88512`
- [原陈氏两次倒换正括号](<v200_short_chen_bracket_certificate.py>) `8362d964a7b034bbda1cfcb174fa944af40c62bdfe0aefa225871ce2cb576d3c`
- [统一核验入口](<../复算/verify_handoff.py>) `80c2a5976ce610a3442e80682fbe81680e20e13c75d98e173602240a5dd4830c`
- [已标注勘误及旧版链接的 v223 回执](<v223_sparse_curved_and_chen_reciprocity_换席复放.md>) `27f00591816b45adb4f6b148808db87619508cb581b03275c139f99cf7a07c7a`
