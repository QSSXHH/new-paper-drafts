# v234 换席复放 · 同速续生的查询幂次与陈氏物理行能量

2026-12-05 GMT。概率线在同一真实续生模型锁定查询幂次，取得两个可移用的工具。第 13 篇在同一原窗口上得到物理素数行与全谐波两种可独立复核的平方和路线。两条线继续列为 L2 研究候选。

## 随机分析 · 同速续生的匹配查询幂次

设 \(L=n^{1/\alpha}\)，两条速度幅值同为 1 的独立续生运动叠在一条线上，背景尾指数 \(s<\alpha\)。当 \(2/\alpha<s<\alpha<2\)，上界以有界误差的位置恢复同一记录的稳定线升阶和内禀脉冲面积，预算条件是 \(M_n/[(n/L^s)(\log(n+2))^{24}]\to\infty\)。它对每条固定兼容缓变宽度律成立。真实更新里的长腿会占住自己的时钟，留给局部短窗的是另一条时钟的波动。先用原持续位移树找粗候选，在每个细叶取 12 个割线。尾尺度之间选 \(z=L^\theta\)，其中 \(1/\alpha<\theta<1/s\)，测试 \(\big||\Delta X_1|-h\big|\) 是否在 \([z,h/4]\)。已知存在每条主腿的确定性无脉冲副边，条件于原主几何后用独立背景的加权符号反集中使它通过。短窗撞到一个背景长腿时，除至多两个边界窗，虚报需要一次原主时钟非典型位移。先按确定性叶将这个幂小概率乘背景触达率，避免事后条件化。多重背景碰撞由真实续生步数的配对计数支付。额外密采比粗预算低一个幂。

下界对局部质量为纯幂的整数续生及其独立格相版本证明 \(M_nL^s/n\to\infty\) 必要。自适应开启整块、知道全部混合端点和固定宽度也受此约束。共同周期 \(W\) 由 Alexander–Berger 给出 \(O(t^{-s})\) 尾。闭周期记录 \(Y=(W,Z/2)\) 保存时间和混合位移。背景长腿的两个符号提供二维独立的相位方向。限制主钟在背景长腿结束时也刚返，并用主钟中心奖励强律控制相位误差，得到 \(|\phi(\theta)|\le e^{-c\|\theta\|^s}\)。令 \(a=k^{1/s}\)，则 \(k\) 周期合计的质量 \(p_k\) 有全局差分 \(|p_{k-1}(x-y)-p_k(x)|\ll a^{-3}(1+\|y\|)\)。被标主腿长 \(d\sim\zeta a\) 且背景钟在该周期终点同时更新时，标记概率 \(\asymp d^{-\alpha}\)，它使端点平移一个小的固定比例。对通常的端点，后验保留与先验同阶的标记概率。打开少数块之后，未开块仍独立，未见主腿的公平面积符号造成固定尺度误差。该平滑引理适用任意固定维数的混合循环观测，只需相应的 Fourier 衰减和尾界。 [交点尾 Theorem 1.3(iii)](https://doi.org/10.1214/16-EJP17)

严格交替伴稿把速度相位也恢复到共同截面，覆盖有限多个有理比速度和唯一最重尾。严格交替时，若公开完整准确水平轨迹，导数跳的格相可以恢复每条链。只公布混合块端点仍能隐藏面积符号。Poisson 独立区间叠加的固定正幂余量来自同一时钟的区间可重叠，真实续生不重叠给出可见的局部波动差。现有布朗运动驱动的 SDE 的最优自适应近似、非预见自适应 SDE 收敛，以及 Lévy walk 前向极限分别提供观测复杂度、粗路径误差和底层稳定尺度的比较基准。本轮直接估计被重尾水平过程遮住的同一条实现的面积。 [Müller–Gronbach 2002](https://doi.org/10.1214/aoap/1026915620) · [Foster–Jelinčič](https://arxiv.org/abs/2311.14201) · [Lévy walk 前向极限](https://doi.org/10.1016/j.spa.2015.05.014)

## 连续时长 · 共同无记忆状态

取每个真实 iid 续生时长为 \(R=H+E\)，\(E\) 是指数尾段，\(H\) 由指数率混合给出纯幂尾，Gamma 率仅是一个实例。脉冲在 \(H\) 内闭合，同一速度符号贯穿两段。两个钟同时处于指数尾且速度为正所形成的共同状态，在出后再入时重启两个残余时间。无需两条钟同时更新。可逆的未标记阶段链给 \(p_i(t)-\pi_i\ge0\)，而联合占用的 Laplace 余量是 \(O(u^{s-2})\)。由平均停留和共同回访的更新恒等式反解 \(1-\widehat W(u)=\mu u+O(u^s)\)，给周期尾 \(O(t^{-s})\)。平衡首到由时间平均占据方差趋零独立推出。

真实混合端点的分布可能带奇异分量。用一类短周期提取光滑二维子密度，按块只免费给是否存在这种分量的二值旗。只对含旗周期的端点用 \(\phi^k-b^k\) 作 Fourier 反演，近频来自两个带符号长背景腿，高频由已提取的光滑密度控制。真正被标的长主腿永远不会落入那个有界短周期分量，因此单标和双标的 Bayes 比仍是连续端点密度的有限差分。下界的整块 oracle 只给停止在块界的路径段，端点之后的指数剩余时长继续隐藏。上界在同一模型通过 \(R_i\ge E_i\) 的 Poisson 计数、更新出口后的长腿对计数，以及 \(H/R\to1\) 的真脉冲比较接上，主幂仍为 \(1-s/\alpha\)。

**下一项验收。** 优先检验没有显式无记忆阶段的一般时钟及背景水平波动超过脉冲幅度的情形。对后者已有一个可核的局部入口。两线速度幅值皆为 1 时，若一次读数满足 \(\Delta X_1-2h>2C\)，其中 \(C\) 是单次误差界，则该窗的脉冲水平增量为正；反向超过 \(-2h\) 得负增量。在亮相位内，\(E'_1=-\sigma\omega E_2+A'\cos(\mathrm{phase})\)，若包络项较小，可借越过速度极值的观测识别符号。下阶段需要控制能否快速定位合适的背景长腿，并由纵向波形复原面积大小。上界的对数因子作为已明确的未闭合区间留档。比较模型中的纯二分查询障碍只用于检验算法思路。

## 第 13 篇 · 两种真实平方和

先扩原密集带至全部单位谐波，再在带原窗口的物理和里付掉右侧素数碰撞。左侧 \(b\equiv b'\pmod e\) 由原 \(e\mid r\) Möbius 分组保留。物理素数行先按真实 \((r,b,e)\) Cauchy。左能量 \(DV X^{o(1)}\)，右目标 \(E_*=U^2V^3/D\)。由两条筛因子界 \(\sum_r |F_{r,b}(x)|\ll X^{o(1)}\) 和 \(\sum_{y\in I}|F_{r,b}(y)|\ll1+|I|/D\)，在 \(\mathcal E^{1/2}\) 上可用一个公共右臂 \(T(x)\) 替换所有右臂，付 \(E_*^{1/2} P^{-1}X^{o(1)}\)。若差 \(y-x\) 处于对称的 \(j\) 个区间、总长 \(K\)，相对删除代价 \(X^{o(1)}(K/U+jD/U)\)。等位项可省至少 \(X^{-.17896+o(1)}\)，相邻带随其长度比例剪除。所余核是原筛样本 \(\sum_{r,b}F_{r,b}(x)F_{r,b}(y)\) 对真实 \(|x-y|\) 远差的符号二次型。

独立的全谐波平方和保留原单位 \(k\) 与真实搭档。两右臂同短素数可按 \(DU^2V\) 支付。扇区内共享至少十一池素的两搭档模数，按共同因子平方后作有限二项式容斥，归一误差 \(O(X^{-.01898+o(1)})\)。固定两模和两真素数的共同谐波差相位恒定，原平滑核在真单位内核的相关保持满尺度；傅里叶行范数的等位反馈也只能给 \(D^2V=UV^2 X^{.00208}\)。物理平方和把绝对质量因子留在每条素数行里，绕过了这项等位反馈。余下的实际远差和整体带符号抵消仍待处理。 [Pascadi 的高矩分数估计](https://arxiv.org/abs/2611.34917)

## 换席入口

- 上界先核真实主腿的无脉冲副边以及背景位移反集中，再验单长背景腿的边界票数、独立的全网计数和细采指数。
- 下界先核原交点尾和二维非退化，再验厚端点的两个标记条件概率。独立格相需要允许每次查询开相邻两块；完整轨迹的相位识别和辅助条件仅混合端点有严格边界。
- 数论分物理素数与谐波二次型复核。检查先在原和层处理右碰撞，后在真实门内形成平方，两个归一尺度随左端 Cauchy 权而变。

## 文件指纹与复放

- [同速续生上界 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/equal_speed_renewal_area_sampling.tex>) `a8c431b77be62d5c8f86597b67719c3c211d3f2ecaa3b492827f856f11a9f09e`
- [同速续生上界 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/equal_speed_renewal_area_sampling.pdf>) `f943bc11ce177ec3b5c91bf77121c38554ed64c4dbc07f7fba6e64bfdff18fea`
- [共同周期平滑下界 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/common_cycle_smoothing_for_adaptive_area.tex>) `6ec1b385b3b7e2a545ecee61830b88b583b5384cc583500b6c91bc99b9dfa584`
- [共同周期平滑下界 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/common_cycle_smoothing_for_adaptive_area.pdf>) `7100620ee70c0372fc7dd401bdbdc57113d385327a71b141794634209a249609`
- [严格交替与独立格相 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/alternating_renewal_bridges_for_position_queries.tex>) `36781650c6471a146c650b8e71696670d6d245a35801fb862e5916cf26b0ca85`
- [严格交替与独立格相 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/alternating_renewal_bridges_for_position_queries.pdf>) `594ffe8920827f0bb0616f8ca9a1dd7e94e2eb02dacea3ab2404f6d777d10456`
- [物理素数行与近差 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/physical_prime_row_energy_in_chen_dispersion.tex>) `80b15b16e59c1f6de8e7a61bd4f7d2973728afa9823baa80bcf8674328572985`
- [物理素数行与近差 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/physical_prime_row_energy_in_chen_dispersion.pdf>) `f7cc1cdc02107750b025dd82e45a07caddfea1565c11b9817a69cd8af35cb7b4`
- [真谐波平方和 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/dispersion_second_moment_for_the_unit_chen_band.tex>) `e73692646af9e57dd1717825bd80c5a8a365ff10cb49b9abb37d671f19fb4d4e`
- [真谐波平方和 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/dispersion_second_moment_for_the_unit_chen_band.pdf>) `e457ef8f5996b008877bf62267a94e02738d1f0f4110cbeb0adb97d3da3f7bc6`
- [同速波动门独立二读](<v234_equal_speed_fluctuation_audit.md>) `b0173a79f1b6fc1fcda88ebec601b5a36ead90dfb9b074c4eae80d0ebbb56387`
- [局部反集中与宽度预算复算](<v234_equal_speed_fluctuation_replay.py>) `8cb0a100d87bf0c247e028cba1e20bed23c82e4995d1d5274f5c6e88482cdd9d`
- [公共时钟和平移端点独立二读](<v234_alternating_common_cycle_audit.md>) `00acaa32bde2777923a6c609f1bf312ed77efa2e66174631b1580a79e35b6d70`
- [共同周期、相位与后验复算](<v234_alternating_common_cycle_replay.py>) `5be3a7c2dd0f596b556eac56d83bac5d193b4260ddebc696ee89e89f47cec652`
- [原物理行与谐波平方二读](<v234_dispersion_second_moment.md>) `0eb784dcf43e7e67e2c0705455ea81a06bcb713bcd0a2fe868082fe3fa2b5e7c`
- [原物理行、残类和近差复算](<v234_physical_prime_row_replay.py>) `f2404e7149e097bce317c429618921ee940c6deccfb0a4911f266af6374170f1`
- [真实谐波差分及共同因子复算](<v234_dispersion_second_moment_replay.py>) `2266301e6f53693c9a777d24d26b2002c7022389f42876c44f58f552d74d3124`
- [上轮换席回执](<v233_mixed_speed_and_two_unit_channels_换席复放.md>) `8e2e54e9ce9376cec376ea3c7861497cf66c6b62b08048f8b9b3aa38319aaeb6`
- [前轮换席回执](<v232_cumulative_displacement_and_cross_ratio_rank_换席复放.md>) `938a1b30ee616c227a494791062cd98b0d715a4cd211bdd9f09ec92de5e2197c`
- [同速 Poisson 阈值 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/adaptive_area_sampling_with_heavier_tailed_background.tex>) `be5d89158b19dd50f72972f230c283b72d66478370e1fc0aebec2eac9735f9dd`
- [同速 Poisson 阈值 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/adaptive_area_sampling_with_heavier_tailed_background.pdf>) `c5fadad5eb2cb6cdc1b9d59442b54b6f422b731c23995a695fdbed3caedb9492`
- [Poisson 后验和重叠面积 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/hidden_area_in_poisson_velocity_fields.tex>) `30b8f59333d951ea5b12ae62feea01473bb3980cf85dad2a8377e94c519f466b`
- [Poisson 后验和重叠面积 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/hidden_area_in_poisson_velocity_fields.pdf>) `c880d0d3838ff642b08819cd2807ed4fde372921fd32a6c3579230746a788b9f`
- [正交真跨面积 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v233_orthogonal_telegraph_rough_sampling.tex>) `57a787b0c5a9d9b1f731a388d9e29d8e5b35ec92c18cb6c539088b26ac25f05d`
- [正交真跨面积 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v233_orthogonal_telegraph_rough_sampling.pdf>) `ce7e9bf06fff543929fc1bd926c906181360183e97972076fc1f10d44e70d829`
- [双单位高导归约 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/unit_channels_in_full_chen_dispersion.tex>) `55edc34d71b02d17431439f80326acc5f751cacfd97e6b5c189f88eb69ce055e`
- [双单位高导归约 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/unit_channels_in_full_chen_dispersion.pdf>) `8cd95a49c514a5fbd60014823d59501cd85fa4f01a32bb522b60cdaa56dbf53b`
- [真短素数跨比值秩 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/cross_ratio_rank_in_chen_dispersion.tex>) `fb37bcc1eca888d7ac5a4e4e05ff50212de28543652337acb6667619e053707e`
- [条件能量真原谱 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/conditional_energy_in_factored_chen_packets.tex>) `71f73b5f6eae0c43fa9dda06bfea8557e577c49c8c62a913c6f9dca0013b3fec`
- [原密集全谱 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/dense_spectral_packets_in_short_chen_variance.tex>) `d299a9d2b90952a8ce63096ef23fb0f55fc53771ea7c578779813c65671a1134`
- [第 13 篇现行完整稿 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.tex>) `9b7caba621e18b89e1ed9ef0249fe72ac323ef313cda088a9e1fd46200dc5729`
- [第 13 篇现行完整稿 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.pdf>) `686277a3e978a8c06b8afd16c038ec951c3f20c762e20ce444c84fdbc8a24b37`
- [统一核验入口](<../复算/verify_handoff.py>) `80c2a5976ce610a3442e80682fbe81680e20e13c75d98e173602240a5dd4830c`
- [依赖复放 v233_poisson_hidden_area](<v233_poisson_hidden_area_replay.py>) `20ba98d2a25cf52ad8eb0080858fa383b61deb8833d69e25b608999d1cd1b657`
- [依赖复放 v233_orthogonal_telegraph](<v233_orthogonal_telegraph_replay.py>) `a7a79493192eb7c1d05d0fceaff6f1b46b7e029c30ea10ba44c5b8cd6f6e6602`
- [依赖复放 v233_unit_channels](<v233_unit_channels_replay.py>) `27cfd674f541b12d0fc873894cee23f6a90911967a84d70bc000464a6981da55`
- [依赖复放 v232_cross_ratio_rank](<v232_cross_ratio_rank_replay.py>) `417c8d78b0bc905ebbc3ae2fbf806c08229dd9cf80526dc11b7244f67907b2da`
- [依赖复放 v232_cumulative_reward_bridge](<v232_cumulative_reward_bridge_replay.py>) `eb3795657e979ed5d85ee46349da0fa1900ac0eb55715a5b18cf78d296ef8d58`
- [依赖复放 v231_renewal_bridge](<v231_renewal_bridge_replay.py>) `210dbb095350693e4eb43c2ef4b0c67c4e0e035305e0eb8828091351b54392b8`
- [依赖复放 v231_factored_energy](<v231_factored_energy_replay.py>) `dd13dbd60d56615179a7a93bca12f77986c0a7a9bed86db89243962f4bb092de`
- [依赖复放 v230_unit_centering](<v230_unit_centering_replay.py>) `e77d54468c644a6d87b595c65a862c4612c30184636565a7c53ffc7e695ee61f`
- [依赖复放 v204_additive_middle_digits](<v204_additive_middle_digits_replay.py>) `97833fa14b7586b838787afa1b5da08bc39fe7c9cc122fee34607baeb2f88512`
- [依赖复放 v200_short_chen_bracket](<v200_short_chen_bracket_certificate.py>) `8362d964a7b034bbda1cfcb174fa944af40c62bdfe0aefa225871ce2cb576d3c`
- [连续共同状态根稿 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/adaptive_area_lower_bound_continuous_renewals.tex>) `f12efbc39b7861ea7df785f2d36a9a6ef890304fd441f4b4eda34b18eb71f0d7`
- [连续共同状态根稿 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/adaptive_area_lower_bound_continuous_renewals.pdf>) `44edc18b6b03fbb9b959c1fbb28aaacf61d67152eca3be890cba49eac1197d06`
- [连续下界接口独立冷读](<v234_continuous_common_atom_audit.md>) `b73aff5b2a04c9fc93d7e1d5ace848e1685c51516ed38b68b20a59da514de15a`
- [上下界同模型独立核算](<v234_continuous_equal_speed_upper_audit.md>) `4f37567246e69ea29e1b05017cf372f22fbe6afe7eb868d5ce409c03ed1a9428`
- [有限速率共同原子的精确 Laplace 复算](<v234_continuous_common_atom_replay.py>) `20782c2b8ae3e0409f07a7e3040aaff903e2aad02431b9c61219b183b19f1e2d`

从工作区根目录运行 `python -X utf8 -B "研究接手/复算/verify_handoff.py" "研究接手/二读/v234_renewal_query_exponent_and_prime_row_energy_换席复放.md" --replay`。
