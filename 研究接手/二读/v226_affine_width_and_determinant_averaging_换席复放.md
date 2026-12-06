# v226 换席复放 · 仿射宽度采样与原筛行列式平均

2026-12-05 GMT。概率线初评强 L3，列为 L2 工具候选。第 13 篇仍列为 L2 研究候选，本轮推进的是原筛内的工具。逐偶短窗陈氏还缺主要稠密余项。长期目标继续进行。

## 随机分析 · 一般缓变阈值和稀疏位置恢复

七页稿取两座中性端，令 \(a_n=n^{1/s}\)、\(\ell_n=n^{1/\alpha}\)，其中 \(1<\alpha,s<2\)。左观测的本原半径为 \(\rho(u)=u^{\alpha/2}/\Lambda(u)\)，周期为 \(H(u)=u/\Lambda(u)^2\)。在平滑缓变调制和 \(\int^\infty du/(u\Lambda(u)^2)<\infty\) 下，原状态观测端移平方可积，真实回返面积为 \((k/(2\alpha)+o(1))R^\alpha\)。位置样本经过预定两套粗网和两种深度短窗，在样本预算为 \(\max(n/a_n,n/\ell_n)\) 的任意发散倍时恢复同轨增强驱动。观测误差只需有界，右稳定分量的固定轴可以未知。

几何判据是在每个位置窗取最窄仿射条带的半宽。暗窗中可把所有同轴位移放进同一候选直线，纯亮窗完整绕圈的对跖支持点给半径量级的下界。冷读确认两个尺度都裁剪，初始占用胞计入暗窗固定总数。位移和面积粗网分开后，估计不再要求 \(H(\ell_n)=o(a_n)\)。通过两个深度的同一记录补偿中心化常数。回放中的双平台反例限制了直接使用连续三格估轴的范围。更高维条带所需的横向维数和真正弯曲的背景仍需检验。

四页伴稿令 \(\theta_*=1/\alpha-1/2\)。任意正可测缓变因子 \(M\) 下，原状态连续模 \(h^{\theta_*}M(1/h)\) 能同时实现平方可积端移和 \(\liminf_{x\to\infty}x\mu_Y(|A_R|>x,\mathrm{left})>0\)，恰当条件是 \(\int^\infty du/(uM(u)^\alpha)<\infty\)。在发散而 \(M\) 无界时，稀疏深度壳实现正上极限与零下极限。需要面积尾系数的正下极限才可推出必要性。充分例满足整个长返一致的非零面积系数，给出真原轨例。校准隐尺度 \(u/M(u)^\alpha=t^\alpha,\ \Lambda(t)^2=M(u)^\alpha\) 同时给平滑导数条件和同一个端移积分，故七页稿的位置恢复适用于伴稿给出的每一种可行模的构造。必要性以归一平方能量、差商和几何卷积迫使 \(\sum_j\Lambda(2^j)^{-2}<\infty\)。[缓变理论](https://doi.org/10.1017/CBO9780511721434) · [已有装饰跳极限理论](https://doi.org/10.1090/cams/41)

此前论文的装饰路径收敛和粗方程连续性可传递已知驱动的极限。当前两份短稿另证了同记录的位置重建和端移平方可积的锐阈值。下一道工具验收是可迁移到多个稳定方向或弯曲背景的充分观测条件与相应反例。

## 第 13 篇 · 原筛权下跨真实模数的平均

沿用严格低类 \(Q\asymp X^{.055}\)，参考窗口 \(H=X^{.990}\)，可比原外筛模数 \(d,d'\asymp D=X^{.477}\)，两条倒换的高短素数支 \(B=X^\nu,\ .31\le\nu\le 1/3\)。对 \(qh=bk+sd\) 的真实原谐波，保留原 Rosser 权、单位性、右局部零项和中心相位，在 \(d'\) 平均里再完成真正的比值碰撞。若 \(\Delta=b_1b'_2-b_2b'_1\ne0\)，则 \(m_1\mid\Delta\) 且 \(vZ_0\mid k\)。把权 \((m_1+L_d/(qZ_1))/\varphi(C)\) 留到实际平均时，给定 \(C,m_1,v,Z_0\) 的 \(Z_1\) 在一个 dyad，沿该 dyad 的权分别是 \(O(D/(CvZ_0\varphi(C)))\) 和 \(O(L_d/(q\varphi(C)))\)。左真同余要求 \(b_1=b_2\bmod q\)，各 \(q\) 在实际短腿步长上可逆。

主席冷读重算了计数和归一化。对角每对的总权为 \(D^2 X^{o(1)}\)，不同对总权为 \(DX^{o(1)}\)。非对角与对角的质量比界 \(L_y V/(qD)\ll X^{3\nu-1.055+o(1)}\)。原尺度上
\(\frac{V}{L_y}\frac{D\sqrt{L_dD L_yV}}{D^2V^2}=\sqrt{L_d/(D L_yV)}\)。
代 \(L_d/L_y\asymp DQ/B\)，再数 \(O(|s|D/B)\) 个 \(k\)，归一界是 \(|s|X^{.537-2\nu+o(1)}\)。中心实相残余的导数积分上界有至少 \(X^{-.015+o(1)}\) 余量。不同短素数交集的两种零标签分别用真整除 \(b\mid h\) 或 \(bb'\mid h\)，同短素数另用原类计数。此处分数互异使用交叉乘积 \(O(X^{.140})=o(B)\)。两族联合界为 \(X^{-.004+o(1)}\) 与 \(X^{-.003+o(1)}\)，均支付已冻结的 .0024 平方锐词成本。第一族包含每边 \(X^{.079}\) 个素数分母类，更高的 \(B\ge X^{.320}\) 支允许整个 \(q\asymp X^{.100}\) 的素数分母带。

Cochrane–Shi 的固定模乘积四元组定理是相邻工具。此次证明实际把整除行列式的模数和本来带权的局部展开连接起来。原固定列 \(T_{b'}/d\) 的稠密余项仍是推出逐偶短窗新结论所需的带符号估计。下一道验收检查这一平均能否进入该稠密余项并保留符号。 [Cochrane–Shi 原文](https://www.math.ksu.edu/~cochrane/research/xyequvmodm.pdf)

## 换席复放

窗口席和正则性席分别从真原轨和源文件冷读七页稿。主席从定稿重算数论归一规模及概率伴稿的几何卷积，另写真原迭代和双深度均值的有限诊断。真实有限计算、证明与尚开缺口分别写在对应审读。四份本轮复放加上原两次倒换的两份旧证书均由同一个入口执行。

```powershell
& 'E:/Anaconda/python.exe' -X utf8 -B '研究接手/复算/verify_handoff.py' '研究接手/二读/v226_affine_width_and_determinant_averaging_换席复放.md' --replay
```

本轮新增复放覆盖 16 个亮宽、60 个暗窗、340 个平台中段与双平台反例，836 个阈值指数、6480 个凸性与卷积检验、18 个隐尺度及 6 个原返例。独立对真映射再迭代 12 次回返并核校准 24 对、精确检查了 25 个指数对。数论复放包括 5478 个真原筛分解和 3146540 个非零行列式入射。数值量用于核对几何和预算，渐近结论来自 TeX 解析证明。

## SHA-256 · 冻结文件

- [仿射宽度和慢变螺旋 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/slowly_varying_spirals_and_width_sampling.tex>) `43549c7818960908da1d52cf3052026bba33b3879af443c01f7b97a329a6b74d`
- [仿射宽度和慢变螺旋 7 页 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/slowly_varying_spirals_and_width_sampling.pdf>) `d24d9c756a916b96fc8b884eda277700f9f240843b4f97b0ee7e524d4e34eb58`
- [任意缓变模的尖锐阈值 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v226_slowly_varying_native_area_threshold.tex>) `b6d65b675e8a7dcc2d60766ba8b8ef15f94d4309e959201da563dbefef8571a2`
- [任意缓变模的尖锐阈值 4 页 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v226_slowly_varying_native_area_threshold.pdf>) `f058321749575302391d2497e5215f94731e4ab51fea36b593c81104af75b872`
- [实际原筛模数的行列式平均 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/determinant_averaging_in_short_chen_dispersion.tex>) `f58786facc8814662c454f06d172d7e45052f193084d93eff7dcf4fb6930eaec`
- [实际原筛模数的行列式平均 4 页 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/determinant_averaging_in_short_chen_dispersion.pdf>) `abbe06b12763a9b2f903a838533af51858186e87bebc0be233e2eac8d1ef7ed6`
- [条带、原轨和两个粗时钟独立冷读](<v226_nearcritical_strip_observation_audit.md>) `4ea6049f6d727af66f145cf216226c3ec11f9a1f46b106049c24090db02fa2fb`
- [慢变阈值、真原轨稀壳和主稿校准独立审读](<v226_slowly_varying_native_area_audit.md>) `d71eeda5a889c52ff32bf878ef8c3ad3d2db3cc133673a089a4a97d7ec238a17`
- [数论实际原权、双向区间和交集作者回执](<v226_weighted_determinant_average.md>) `abfb691f69bd01fba079e75925b2d29d493ae6240976629afe1599c5b92fd3be`
- [最窄条带和双平台反例精确复放](<v226_affine_strip_replay.py>) `83e93b5f7fd4edb400d52c200ff32ebfe1562f57584f730c2156b27a2c4e62c6`
- [慢变隐尺度、Dyad 卷积和回返复放](<v226_slowly_varying_native_area_replay.py>) `0723b1ed299014e5b669cde944aedc6331a31e64422d39998e03f4ee26c3ad94`
- [原中性迭代和两尺度校准再算](<v226_native_spiral_calibration_replay.py>) `5de646ddd2fc26f789bfcff836aba48005dd2431cd65540bd9e8e03cdc63fec3`
- [原 Rosser 筛的加权行列式复放](<v226_weighted_determinant_average_replay.py>) `a77c5c63801b501c786a6354e89d49d204e14c0ebf6bea4fbee92e6f4e479fa7`
- [v219 固定低类与原真割](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/fixed_low_class_large_sieve_and_the_rosser_band.tex>) `a8141785b82054cf9690f44448d85f7d41c87ee76fc2054ac844234fa59f1d82`
- [v220 Rosser 真切分和原色散平方](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/rosser_support_and_primitive_chen_dispersion.tex>) `5f6d4e52260b565ed58c8845b3872134dee427ad2201fd5b7f02f789a363e6a2`
- [原映射两尺度同轨重建 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/native_spiral_observables_and_critical_area.tex>) `1cbb186cf2375b7fbbe791577453ce38286348dfe508e9274920083fccc5980a`
- [原映射两尺度同轨重建 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/native_spiral_observables_and_critical_area.pdf>) `0dd397622e0ca91f7660e70a788965d9e16e8ee4971e45bec8addde46629d56f`
- [临界面积的对数模 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v225_native_area_regularity_threshold.tex>) `ca596a359f9a86d7807c2d9b4cca023254a538b34b41cae1d556266e9226fe74`
- [临界面积的对数模 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v225_native_area_regularity_threshold.pdf>) `270233bbf46bb6c5ab5ab9502f9e367db4594ec529fd7cce8f45495f3bb02dca`
- [原筛权的有理深余类 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/rational_residue_packets_in_chen_dispersion.tex>) `05ba5a587c4c8a320c0d5ac3f75554fc22c33b55113a7b401a0d5ae23fa37592`
- [原筛权的有理深余类 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/rational_residue_packets_in_chen_dispersion.pdf>) `fb65768ece6d8e8792ecdea9346a24bad1541467a8413a3086bcdaf56f4bf3c8`
- [v175 单中性本原螺旋先例 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/lsv_direct_spiral.tex>) `869a2291ad2104eaac05b982cad19776d3715626e8c7075dcf4034006c49ce50`
- [v177 临界 Hölder 与端点先例 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/area_endpoint_observability.tex>) `5b10369a73d817ef950021f9f5076e5f364cc38b0ae7899393250754e1018611`
- [v224 相同轨迹最优采样预算](<../../新论文成稿2/弱依赖驱动的粗路径极限/optimal_burst_sampling_of_two_scale_rough_drivers.tex>) `4d88d0eb462a5eb874d2c01d896fc4b8bf042319e2703873706643c90e26c86b`
- [v224 短素数比值和仿射原谐波](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/short_factor_ratios_in_chen_dispersion.tex>) `ef33d6f1ede4356a3d49e34d30306be15147dd6c68ece8d188f9fefb5360752e`
- [v223 已勘误的短窗主相位](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/one_sided_reciprocity_in_chen_dispersion.tex>) `8c8b263dda49061d649c4459fdbd53135de3810e991eab9eb326433ba9991565`
- [v223 弯曲路径和固定拟合校准](<../../新论文成稿2/弱依赖驱动的粗路径极限/reconstructing_sparse_curved_two_scale_drivers.tex>) `329d090fd3883581f2297f49e18b593abadfa95e94048133934c9f9eed9d4be6`
- [第13篇现行完整稿 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.tex>) `9b7caba621e18b89e1ed9ef0249fe72ac323ef313cda088a9e1fd46200dc5729`
- [第13篇现行完整稿 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.pdf>) `686277a3e978a8c06b8afd16c038ec951c3f20c762e20ce444c84fdbc8a24b37`
- [原陈氏短窗两种筛预算](<v204_additive_middle_digits_replay.py>) `97833fa14b7586b838787afa1b5da08bc39fe7c9cc122fee34607baeb2f88512`
- [原陈氏两次倒换正括号](<v200_short_chen_bracket_certificate.py>) `8362d964a7b034bbda1cfcb174fa944af40c62bdfe0aefa225871ce2cb576d3c`
- [统一核验入口](<../复算/verify_handoff.py>) `80c2a5976ce610a3442e80682fbe81680e20e13c75d98e173602240a5dd4830c`
- [上一轮全部文件指纹与修订记录](<v225_native_spiral_and_rational_packets_换席复放.md>) `2c2cbb3e3f4b17a4dc3cbc4d5ac95967bc6026ca2b33bb4eb953291fdbf80a90`
