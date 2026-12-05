# 本轮换席复放

2026-12-05 GMT · 第 13 篇与随机分析

## 第 13 篇 · 原短 CRT 行上的完整跨底相位

固定偶目标 \(N\asymp X\)，取原筛模指数 \(0.49\) 对应的指定因子盒。两条真乘积同余分别用 \(re\) 和 \(re'\)，其中 \(a,a+rs\asymp X^{.330}\)、\(r\asymp X^{.328}\)、\(|s|\ll X^{.002}\)、\(e,e'\asymp X^{.162}\)。原单位条件和精确 CRT 起点保留。对长度 \(O(X^{.018})\) 的锐截断，逐行取任意实线性扭相，两条完整 Thue–Morse 相位与两条完整三进数字和相位的乘积，在外盒平均下以自然行长归一后为 \(O(X^{-c})\)。三进角可依行变化。原尺度 \(Q\asymp X^{.982}\) 的二进截断及其最高导体投影乘完整三进相位，也有相同形式的结论。

第 2 节的几何估计控制真斜率的秩一组合 \(r^2see'\)。小分母分支完成 \(e\) 时固定实际的 \(r,s,e'\)，保留真实单位条件，分段控制高项漂移。第 3–4 节给不同底的高位分别选位移，再用末段循环 Gowers 范数。第 5 节在近共振用被动三进相位的分块维纳范数，在远共振让三进高字工作。最高二进导体层由四点投影提取，奇数三进周期与该投影的周期可分。几何席核验第 2 节，另一席对指纹表的实际英文稿独立复核第 5 节，逐项检查近远共振、进位收缩和最高层的投影。

这是原 Type II 分解中这一盒可直接调用的带符号估计，初评为 L2 工具候选。跨底陈氏应用还需要逐盒处理两次原倒换并合成真筛权。双底同时取各自固定最高截断的估计也仍待证。

[六页证明 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/genuine_mixed_base_signed_crt_rows.pdf>) · [TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/genuine_mixed_base_signed_crt_rows.tex>) · [数论席推导和边界](v188_number_genuine_word_short_rows.md) · [几何冷读](v188_number_geometric_cold_review.md) · [真行复算脚本](v188_number_genuine_word_replay.py)。

对应的 Type II 双行输入可对照 Nath 的引理 6.2。跨底差分参考 Drmota–Mauduit–Rivat 第 8 节，单底短移位参考 Spiegelhofer 第 5 节。此处检验的是原 CRT 真斜率、任意行扭相与锐截断的组合。 [Nath](https://arxiv.org/abs/2108.09212) · [Drmota–Mauduit–Rivat](https://www.dmg.tuwien.ac.at/drmota/base2and3v19.pdf) · [Spiegelhofer](https://arxiv.org/abs/1803.01689)。

## 随机分析 · 各向异性稳定切测度的有限签名反演

双侧顺序面积轮廓的直段斜率与长度给一个 Vandermonde 系统。速率已知时可分离各正交稳定特征空间的平方能量。共同端点窗中，有限个签名坐标足以反演。允许某一块能量为零时，紧域定理用 \(\rho_{\max}^{d+2}<\rho_{\min}^2\)。一个明确的双稳定谱局部窗另有三阶秩证书。一般紧域中所需最高阶由紧性确定。

在光滑正交乘积螺线管上，两条逆支历史独立，两个稳定收缩率的对数不通约。分离得到的径向切测度可在一个固定有界光滑慢方程中读出。一条极限慢路径的任意正时长初段，足以几乎必然恢复两条归一径向切测度和相位。这里利用同时对数尺度回返以及在时长上取一致估计的泊松计数。几何席冷读有限维逆及零能量边界，概率席冷读切极限、泊松根和从同一路径选出的初始前缀。

初评强 L3，列为优先 L2 方向。下一项检验是非正交混频和相关历史。前者在指数乘积重合时已有精确不可辨识例，后者可能使快方向退出活跃切谱。一般光滑耗散系统的可辨识条件还需要证明。后续研究以跨模型的判据为目标。

[八页证明 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/anisotropic_area_tangent_inversion.pdf>) · [TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/anisotropic_area_tangent_inversion.tex>) · [几何二读和反例](v188_anisotropic_profile_geometry.md) · [概率二读和独立模型](v188_anisotropic_tangent_process.md) · [有理复算脚本](v188_anisotropic_area_replay.py)。

一般有界变差全签名的唯一性及单调路径的全签名采样恢复可分别对照 Hambly–Lyons 与 Chang–Duffield–Ni–Xu。这里的有限级结论使用双侧轮廓的受限谱结构，进一步与慢方程的单路径辨识相连。 [Hambly–Lyons](https://arxiv.org/abs/math/0507536) · [Chang–Duffield–Ni–Xu](https://arxiv.org/abs/1612.04454)。

## 复放

在本工作区根目录用 Python 3 运行两个脚本。

    python -B 研究接手/二读/v188_number_genuine_word_replay.py
    python -B 研究接手/二读/v188_anisotropic_area_replay.py

数论输出依次为 600 个真 CRT 测试立方体、111 个满足取整边界的立方体、其中 47 个首方向非零，以及最高层投影的 118 个非零测试点。概率输出为 22 个四腿反演、局部三阶行列式落在 \((3.098,3.100)\cdot10^{-8}\) 和九次有理对数尺度回返。有限复放核查恒等式、低阶证书和回返，解析范围见相应证明及二读记录。

项目目录、知识图谱、路线图和按项目汇总的周报均有同步记录。两份汇总图的增页之前已备份，原图页序及旧页文本经核对。 [哥德巴赫思路图](<../../GPT和Claude之间的文件移交/思路图/思路图.pdf>) · [随机分析思路图](<../../新论文成稿2/思路研究图.pdf>) · [W49 周报](<../周报/2026-W49.md>) · [同步前快照](<../基线快照/2026-12-05_各向异性径向反演同步前/>)。

## 复核版本的 SHA-256

- `genuine_mixed_base_signed_crt_rows.tex` · `ec0978dd8cf34e14db16855f79f81150f0463e311567091f228a889bc2ec2763`
- `genuine_mixed_base_signed_crt_rows.pdf` · `d54e7cea7731a520a4e9ecfc4193378a0d69c9e6659f0a1141cb3914ba9a800a`
- `anisotropic_area_tangent_inversion.tex` · `9b683e3159f4686ef82b7a52d22a90a63f1091b9d03cce617fa1399674225d3d`
- `anisotropic_area_tangent_inversion.pdf` · `c0caf475938a5746f03ed2e294ca9ac3edebdb7b7c93928479cbfdb884ea5193`
- `v188_number_genuine_word_replay.py` · `0c416d152e3361d134498058598df77b36ac58a9329ce371b92236a4c7c864c2`
- `v188_anisotropic_area_replay.py` · `1578a550a805628e72e021a199413ca1859832c6b9472d2d84b5bf423b652f04`
- `v188_number_geometric_cold_review.md` · `585406694c87eb6b7fc4af033a980b6d0d522b02102a018cc5bf94eba8a84af7`
- `v188_number_genuine_word_short_rows.md` · `e08e9c92440e0c6c2a8a1d278d5ff4de624ce1ff12e2498edd4f4829b3f1fe64`
- `v188_anisotropic_profile_geometry.md` · `15331938f4c9212b34458af1db055512d3353cc6b8d5b784eca9cb5b3a6e20d3`
- `v188_anisotropic_tangent_process.md` · `b41e1339260c34c23b7b8639f60d93927ebc4d416c9f0b829d285b8d942a2f2c`
