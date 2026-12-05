# v194 换席复放 · 逐偶双 Rudin–Shapiro 与有符号进位图

2026-12-05 GMT。本轮两条路线均达到 L2 持续研究候选。数论检查依托冻结的第 II、IV 篇原算术估计和陈氏筛，随机分析检查依托已存的物理时钟转移及其本轮验证。两份研究稿均经另一席独立核关键接口。外部专家审读和相对于全部前沿文献的核验仍待完成。

## 第 13 篇 · 两侧规定相邻 11 的奇偶

每个充分大的偶数 \(N\) 及每个 \((\epsilon_1,\epsilon_2)\in\{1,-1\}^2\)，满足 \(\Omega(N-p)\le2\)、\(r(p)=\epsilon_1\)、\(r(N-p)=\epsilon_2\) 的素数 \(p<N\) 有 \(\gg N/\log^2 N\) 个。固定底数有限记忆相的密集目标定理保留原素数筛级 \(N^{.495}\) 和两支倒换筛级 \(N^{.49}\)。零或最大数字的稀扰动上段用真实借位及边界记忆，普通和可提取至多 \(K^C\exp(Cr\log(2+K/r))\) 的掩码系数范数。两条真实 CRT 行分开定位各自 Beatty 进位，使用四组固定移位；真 period 的短截留在缩短群上后再拉回原 Gowers 群。按 v193 已证的低变化率参数 ν，取密集门槛 \(s_0=ν/2\) 以统一位数和对数两种刻度，两支覆盖全部充分大偶数。双素数仍需逐偶的奇偶敏感筛输入。

独立席先写自己的 \(\Gamma\) 两脸和帽端公式，再冷读拟合真实 CRT 行与旧筛。它回放 962,289 个截断与进位、134,596 组 Beatty 参数及 7,145,064 个面。作者席也回放原两类算术族的固定 CRT 行、有限跨缝项及掩码分箱。冻结稿将 terminal 状态量词写成 \(q^R\) 并明确窗口 Gowers 界的至少一表非线性假设。

Mauduit–Rivat 的 JEMS 论文研究单一输入的 Rudin–Shapiro 素数分布。Konieczny 证明单序列的高阶 Gowers 一致性。Cumberbatch 的数字 Goldbach 结果限制目标数字，得到几乎所有此类目标的双素数结果。本篇检验的是逐偶固定反射的两个有限记忆条件同时进入素数项与陈氏倒换。 [Mauduit–Rivat](https://doi.org/10.4171/JEMS/566) · [Konieczny](https://arxiv.org/abs/1611.09985) · [Cumberbatch](https://doi.org/10.1017/S0004972724001096)

继续检验工具时，以一个普通自动系统为对象，在低变化率目标上给出可核验的双侧支持判据，再接密集真筛。已有逐偶结论优先用于核查该判据的边界例。

## 随机分析 · 有符号进位图与稳定切律

在原光滑膨胀盘束模型上允许慢盘的固定正强度乘有符号整数平台位移。用真实稳定坐标的旧虚部间隔与有界整数进位识别首次失败尺度。可达有限图的最大谱半径和同半径强连通分支链决定 \(\mu(B_h)\asymp h^d(1+\log(1/h))^\ell\)。长期留在彩色路径的压力超过中央压力时快盘保留。两色都主导时，两个稳定虚部同号且联合律非乘积。等压时快盘坍缩，归一化隐藏等待服从 \(\mathrm{Beta}(1,\ell)\)，与局部空间位置独立。两个连续等压非中央分支给平方对数和 \(\mathrm{Beta}(1,2)\)。尺度代入物理时钟后产生含 Brownian 部和有序面积簇的整条粗路径极限。

复核从首个 carry 逃逸重建原实坐标的分离，核对有向链计数、周期矩阵极限、等压 Riemann 求和和实际物理时钟。最终修订明确将两色的同号非乘积结论限定在超临界。下一道实质检验是确认没有格点进位时，在哪类已有系统可以直接得到首出控制或对应的谱判据。

Ngai–Wang 和 Hare–Hare–Matthews 用有限邻居或有限型转移研究重叠集与局部维数。Pène–Saussol 给双曲系统的时空访问过程，Chevyrev–Korepanov–Melbourne 给保留跳跃内部轨迹的动力系统极限。当前工具的增量是由同一有符号重叠图同时确定不同收缩速率的物理观察质量、快盘保留、隐藏等待和面积簇极限。 [Ngai–Wang](https://doi.org/10.1017/S0024610701001946) · [Hare–Hare–Matthews](https://doi.org/10.4171/JFG/39) · [Pène–Saussol](https://arxiv.org/abs/1803.06865) · [Chevyrev–Korepanov–Melbourne](https://arxiv.org/abs/2312.15734)

## 冻结材料与重放

从工作区运行数论作者席记录的 Python 块，可重放窗口、算术行及进位。数论独立席记录给出另一套精确扫描及其边界证书。下列 Python 块复算概率图的精确整数计数。它检验边和示例，完整连续时域的证明在稿件第 5 节。

- [第 13 篇 7 页 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/dense_finite_memory_chen_anchors.pdf>) `1e5b75b442736741689fc606bb493052224d73e887a8ae60cf91d6003c0bc189`
- [密集锚 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/dense_finite_memory_chen_anchors.tex>) `16a7c8bddfca795769b9f6505503115cd8502bc4b861db3bdbdd0c5269957552`
- [有符号进位图 8 页 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/signed_carry_graphs_and_rough_limits.pdf>) `9efc3896217e994ea5fc2e3428c000d2ce1e9835e2038bb7db0907e9d5f3e7c5`
- [有符号进位图 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/signed_carry_graphs_and_rough_limits.tex>) `203bda9124377ae79eb77fdb417a0b2822c753de5fe86d631f2447cc2a3880ac`
- [数论作者席精确复放](<v194_dense_finite_memory_anchors.md>) `50d1998c515ace049e2506d2448bb29d2bf1ae7ff1d2845503acf56d87a90317`
- [数论独立席核验](<v194_adjacent_offset_rows_audit.md>) `b291167ca7d2fc77055310e1fa77bcbaf6bd81be6f9efc38eb1f7b94d87296bf`
- [随机分析独立席核验](<v194_signed_carry_pressure_audit.md>) `fe4b99735bf0d1d089afd6a7e5d1f14e67bae4030843d52755f5d76ce50d3185`
- [原第 II 篇主稿](<../../新论文成稿/04_自动序列的Goldbach问题II：陈氏定理（大论文）/goldbach_automatic_II_v2.0.2_main.tex>) `f5eb6910a776c9441ba4996880377ff0ab41d50a29c699e023075da23cb8a931`
- [原第 II 篇补充](<../../新论文成稿/04_自动序列的Goldbach问题II：陈氏定理（大论文）/goldbach_automatic_II_v2.0.2_supplement.tex>) `2c44fdf5e55151f3c36e838102847118847b164a33e26cf1b404372dd13fabe3`
- [第 13 篇 v1.5.0](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.5.0.tex>) `110d506f692ce44a735ba462ea753c67d87f8d9cefd72a5fe7373e8bb742e3ab`
- [低变化率陈氏定理](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/multirun_finite_memory_chen.tex>) `d36214e67c134206a68911dea9429a630adb3dad87649f6bf297dfeedb8dbb73`
- [生存压力和物理时钟](<../../新论文成稿2/弱依赖驱动的粗路径极限/survival_pressure_and_gibbs_rough_limits.tex>) `fc0782dc658735ccd537e9f251de08efad5b786104eaed00140127f9bc54cc03`
- [横向位移和物理时钟转移](<../../新论文成稿2/弱依赖驱动的粗路径极限/transverse_perturbations_and_stable_tangent_limits.tex>) `d8e8aa9b89aff3ab684f9d0ad7d71b2f2c0d608834be3f3510b64266187b0352`
- [相关稳定切律的完整物理模型](<../../新论文成稿2/弱依赖驱动的粗路径极限/smooth_correlated_tangent_rough_limit.tex>) `57f3923b772c1698b076bb82129b8b3ded27baee6bd4494c690e4740b2e66982`

```python
from fractions import Fraction as F
from itertools import product

M = 49
signed = (1, -1)
bound = lambda maximum: F(maximum * M, M - 1)
entry = bound(50)
allowed_carries = {c for c in range(-2 * M, 2 * M + 1, M) if abs(c) <= entry}
assert allowed_carries == {-M, 0, M}

def move(c, a):
    return M * (c + a)

for i, j in product(range(2), repeat=2):
    assert move(M * signed[i], signed[j] - M * signed[i]) == M * signed[j]
    assert abs(move(M * signed[i], 0)) > entry
    assert move(0, signed[j]) == M * signed[j]
for length in range(1, 11):
    for digits in product((-50, 0, 50), repeat=length):
        carry = 0
        partial = F(0)
        for k, digit in enumerate(digits):
            carry = move(carry, digit)
            partial += F(digit, M**k)
        assert partial == F(carry, M**length)
        if abs(carry) > entry:
            assert abs(partial) - entry / M**length > 0

def graph_with_reflected_colors(color_edges):
    rows = [set() for _ in range(5)]
    rows[0].update(range(5))
    for offset in (1, 3):
        for i, j in color_edges:
            rows[offset + i].add(offset + j)
    return rows

def wing_total(graph, length):
    state = [1, 0, 0, 0, 0]
    for _ in range(length):
        after = [0] * len(state)
        for i, row in enumerate(graph):
            for j in row:
                after[j] += state[i]
        state = after
    return sum(state)

loops = [(0, 0), (1, 1)]
chain = [*loops, (0, 1)]
fibonacci = [(0, 0), (0, 1), (1, 0)]
g1, g2, gf = map(graph_with_reflected_colors, (loops, chain, fibonacci))
fprev, fcur = 1, 2
running = 1
for length in range(1, 61):
    assert wing_total(g1, length) == 1 + 4 * length
    assert wing_total(g2, length) == 1 + 3 * length + length**2
    running += 2 * fcur
    assert wing_total(gf, length) == running
    fprev, fcur = fcur, fprev + fcur
    weights = [2 * (length - k + 1) for k in range(length)]
    assert sum(weights) + 1 == wing_total(g2, length)
    assert F(sum(k * w for k, w in enumerate(weights)), length * sum(weights)) == F((length - 1) * (length + 4), 3 * length * (length + 3))
print("Signed carry escape, Fibonacci graph, critical log/log^2 and exact waiting moment verified.")
```
