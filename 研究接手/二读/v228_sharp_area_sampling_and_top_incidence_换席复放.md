# v228 换席复放 · 集中面积采样阈值与陈氏最高阶入射

2026-12-05 GMT。随机分析的阶段判断为强 L3，优先列为 L2 工具方向。同一模型中的必要和充分采样尺度以及原轨时序恢复已有独立冷读。第 13 篇维持 L2 研究候选，新增完整的混合阶数归组及真方差接口。

## 随机分析 · 同模型的尖锐预定采样阈值

设 \(1<s\le\alpha<2\)，\(\ell_n=n^{1/\alpha}\)，\(D_R=\lambda(R)R\)。原来的集中脉冲下界模型仍使用原单位时钟和真实入口返长，左回返的面积在 \(D_R\) 的中段产生，端移严格为零。现在同一模型的上界也成立。预定位置数须为 \(n/D_{\ell_n}\) 的发散倍，任意发散倍都足够。上界同时恢复同轨弯曲稳定位移和临界面积，容许任意有界误差、未知的光滑脉冲包络、未知的独立形状标记、相速与位于回返内部的中心。公式上若 \(s>\alpha\)，同一上界需另付稳定粗网 \(n/a_n\) 的尺度，\(a_n=n^{1/s}\)。

主要尺度是活跃长度 \(D_L\) 与旋转周期 \(H_L=D_L/\Lambda(L)^2\)。面积粗网贴着前者，短窗解析后者，仍用冷窗的间隔直径和截面认证处理假阳性。每个时窗与大脉冲相遇的机会由 \(D_R+W\) 而非全返长计入。于是 \(\rho_R^2D_R R^{-\alpha}=H_R\)，恰给物理小球估计需要的边界端移平方界。对带幅度掩膜的面积率，导数可用 \(|(\psi^2\chi)'|\lesssim|\psi\psi'|\)，在振幅零点也无损失。公平符号使截断的小返面积严格中心化。固定非零包络下，同一记录定位每个宏观脉冲的两端到 \(o_{\mathbb P}(D_R)\)，恢复符号及归一的脉冲内面积曲线，允许包络中途归零。这个结论补充了装饰路径极限理论所需的观测与辨识环节。 [Chevyrev、Korepanov、Melbourne](https://doi.org/10.1090/cams/41) · [Aaronson–Denker](https://doi.org/10.1142/S0219493701000114)

反例在每个左返加入两个共同的直线去回段，使非零运动时长仍有 \(D_R\) 量级，半径尺度相同，而翻转符号只改变长 \(w_R=\kappa(R)D_R\) 的转动段。漏采这段后，两个符号给出完全相同的可见连续位置，慢变量却产生不同终点。七页主稿推论 5 对这个填充模型也达到 \(n/w_{\ell_n}\) 的任意发散倍采样上界。当窗口只见较大的直线填充时，真实局部面积为零，误差按真实填充占用计费，避开转动率裁剪带来的多余因子。带填充和无填充两种模型分别有匹配上下界，区别在于承载符号信息的转动时长。

变量相速、随机脉冲中心与不对称标记的理想核计算已单存。它说明小相速时无需除以趋零的相速。当前经验采样定理的概率桥接使用公平符号。下一项工具验收是识别未知活跃尺度，并在另一类自然间歇系统里检验符号可观测性。

## 第 13 篇 · 同池原筛只剩单一最高阶方差

真实短窗取 \(Q\asymp X^{.055}\)、\(H=X^{.990}\)，\(B=X^\nu\) 且 \(.302\le\nu\le.320\)，两条原有序倒换均有实例。原 Rosser 模数各由同一素数池中 22 个素数组成，素数大小约 \(X^{.01982}\)。保留 \(b\ne b'\) 的真实短素数窗口与互素 \(d,d'\) 限制。
把局部核展开为目标、单位中心、显式零项，对显式零项的整块物理代价为 \(UV^2X^{-.01982}\) 量级。剩余中心选法精确保留从同一池排除目标素因子的基本对称多项式。对 \(j,j'\) 个真目标素因子的命中，两个实际伙伴模数可分别完成；即使谐波与模数不互素，也能在有效模数上吸收 \((h,m),(h,m')\) 的短腿代价。全 \(j+j'\le43\) 的混合矩得到 \(O(UV^2X^{-.00783+o(1)})\) 的幂精度主项，最坏配比来自 \((21,22)\)。

同池全平方和互素原和因此化为同一个 \(\Delta_{44}=M_{22,22}-C_{22,22}\) 加此误差。大 CRT 的原带符号部分多出上一轮显式负背景的相反量，余下仍是 \(\Delta_{44}\)。将 \(S(x)\) 定为长腿位置 \(x\) 上满足 22 个目标素因子的真短素数计数，首矩可以直接完成。精确 \(C_{22,22}\) 与均值平方的差和共享素因子的物理删项都达到 \(X^{-.01982}\) 量级。由此
\(\Delta_{44}=\sum_x W(x)(S(x)-\mu)^2+O(UV^2X^{-.01982}+UV)\)；
\(\mu=|\mathcal B|e_{22}(1/p)\)。
所以正性给出最高目标矩相对精确主项的幂次下界。逐偶短窗陈氏尚需该真实方差的幂节省上界。固定两条短素数的局部 CRT 模型可以合乎所有 43 坐标边缘律及完整单腿律，而最高阶矩仍相差主项量级。模型的量词限于局部坐标信息。直接伙伴完成在最高阶的报价为 \(X^{.00208+o(1)}UV^2\)，下一轮针对同一个真实方差保留位移、共同素因子和两条短腿的完整相位。 [Maynard 的三因子模数与统一余类范围](https://arxiv.org/html/2006.08250)

## 换席复放

窗口席冷读同模型上界与固定包络定位并给出独立带噪复放。符号信息席写出共同运动反例，独立核对七页主稿的新填充上界和数论真 CRT 完成。数论席以同一真原筛窗口给出最高阶归组、物理方差与局部坐标模型。复算检查大脉冲检测、填充外同轨迹、纯目标矩及排除真实同模素因子，也执行旧原筛预算证书。渐近证明及有限诊断的适用范围见对应 TeX 和回执。

```powershell
& 'E:/Anaconda/python.exe' -X utf8 -B '研究接手/复算/verify_handoff.py' '研究接手/二读/v228_sharp_area_sampling_and_top_incidence_换席复放.md' --replay
```

## SHA-256 · 冻结文件

- [集中面积的尖锐采样定理 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/sharp_sampling_of_concentrated_excursion_area.tex>) `41be5e67de00535ddd175f5ab39924fd33a2c5570b1948ab5bcf1fa40a887414`
- [集中面积的尖锐采样定理 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/sharp_sampling_of_concentrated_excursion_area.pdf>) `65981ad5e930db5b87fb354093107ef1e9b845451f8755b39c3f3a5d5816ea51`
- [运动覆盖与符号信息反例 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v228_motion_coverage_and_sign_information.tex>) `378ed28f237c99d7615b6e5d74351ce5279316478de0ff8ec0adf795ce24ea17`
- [运动覆盖与符号信息反例 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v228_motion_coverage_and_sign_information.pdf>) `f0245f3e0696f5ccb538826f8d684c67b8d0289ed14608ceecf74f7c4ba9f955`
- [原筛单一最高阶入射 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/single_top_incidence_in_chen_dispersion.tex>) `0511f64097a301e15224075c50d26e036eb850d7a9a8a5ca63cd56132cd57859`
- [原筛单一最高阶入射 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/single_top_incidence_in_chen_dispersion.pdf>) `4ff776286b653393434877a26062e2297b7faea78e9a166ec517e63bbef0fd56`
- [匹配上界和短段定位独立冷读](<v228_concentrated_pulse_recognition_audit.md>) `92683f317d64961cbc73881d0044965b0c5a36cd4076149fe1546dd285a8b2ae`
- [共同直线填充的符号下界独立回执](<v228_motion_coverage_audit.md>) `c2b842c03179b15e22113856c886f13df6739080f990e8179edf55d704c054f8`
- [真中心、混合矩及最高阶方差审读](<v228_single_top_incidence.md>) `c0bb04a56fa7e3505c35303e52befea6a5f7efad03101bd0ca3615f9897e80cd`
- [任意符号相速和随机脉冲中心的理想补偿计算](<v228_pulse_calibration_interface.md>) `60bde47c3a44fa26f4d1e7a772714cdbd1fdf8ec99e1fa4d8347e20c4127d1a5`
- [带噪脉冲定位与活跃占用复放](<v228_pulse_clock_replay.py>) `6804223f7ed49cb9ba24a5f4210f4ed2c37599e59038ce14dfcb7eaf7d35fd8b`
- [符号隐藏和填充真实原轨复放](<v228_motion_coverage_replay.py>) `21c4556b3db9c416ac11b51997582fbf55acaf055dad47389963d772b0285a98`
- [原筛纯目标矩、CRT 完成和方差复放](<v228_single_top_incidence_replay.py>) `f28937fec48b3654f961feb27cce918447aefdbc56ff0b1371155203bf4d4d27`
- [弯曲稳定跳与同轨临界面积 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/probing_curved_stable_jumps_for_sparse_area.tex>) `108f9e81c89544c4df3d3d8c7bfd64b27d51de69a5f26a021f01efa528ab90ae`
- [弯曲稳定跳与同轨临界面积 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/probing_curved_stable_jumps_for_sparse_area.pdf>) `370a14aa149f8d0379353f1c08d5d5f5eb4ab24fdeb404f3fb32397b54e7bb05`
- [原时钟集中面积脉冲 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v227_activity_concentrated_native_area_lower_bound.tex>) `506c946456aa3ef07847d73c4f101fe526561ab7f6a05326d025102846de0a07`
- [原时钟集中面积脉冲 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v227_activity_concentrated_native_area_lower_bound.pdf>) `b40b9e9b8ba20665e52dfa88aefde65ddd8b2360bdfe3f6054dc0d150c6f0b6f`
- [原筛稀有 CRT 补偿障碍 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/dense_columns_and_rare_crt_incidence.tex>) `1e3240fa9f63d2dbd84b7a1baa5d43f83f218750b18f8d9f9c550f5db9581581`
- [原筛稀有 CRT 补偿障碍 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/dense_columns_and_rare_crt_incidence.pdf>) `13b95566d5c4ac23d9a78d55218f942e65ecd55dbc3c27ab9f0a06367c6ac871`
- [任意缓变模的尖锐阈值 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/v226_slowly_varying_native_area_threshold.tex>) `b6d65b675e8a7dcc2d60766ba8b8ef15f94d4309e959201da563dbefef8571a2`
- [实际原筛模数的行列式平均 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/determinant_averaging_in_short_chen_dispersion.tex>) `f58786facc8814662c454f06d172d7e45052f193084d93eff7dcf4fb6930eaec`
- [v219 固定低类与原真割](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/fixed_low_class_large_sieve_and_the_rosser_band.tex>) `a8141785b82054cf9690f44448d85f7d41c87ee76fc2054ac844234fa59f1d82`
- [v220 Rosser 真切分和原色散平方](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/rosser_support_and_primitive_chen_dispersion.tex>) `5f6d4e52260b565ed58c8845b3872134dee427ad2201fd5b7f02f789a363e6a2`
- [v223 已勘误的短窗主相位](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/one_sided_reciprocity_in_chen_dispersion.tex>) `8c8b263dda49061d649c4459fdbd53135de3810e991eab9eb326433ba9991565`
- [第13篇现行完整稿 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.tex>) `9b7caba621e18b89e1ed9ef0249fe72ac323ef313cda088a9e1fd46200dc5729`
- [第13篇现行完整稿 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.pdf>) `686277a3e978a8c06b8afd16c038ec951c3f20c762e20ce444c84fdbc8a24b37`
- [原陈氏短窗两种筛预算](<v204_additive_middle_digits_replay.py>) `97833fa14b7586b838787afa1b5da08bc39fe7c9cc122fee34607baeb2f88512`
- [原陈氏两次倒换正括号](<v200_short_chen_bracket_certificate.py>) `8362d964a7b034bbda1cfcb174fa944af40c62bdfe0aefa225871ce2cb576d3c`
- [统一核验入口](<../复算/verify_handoff.py>) `80c2a5976ce610a3442e80682fbe81680e20e13c75d98e173602240a5dd4830c`
- [上一轮全部文件指纹与审读记载](<v227_curved_stable_probes_and_rare_crt_换席复放.md>) `4a1d2c216ea6392df280c9de9f2d8c1e1bd1bf49a9eb9f999c5966e95881a90e`
