# 第 13 篇最高非零导体层的带符号重构障碍

2026-12-05 GMT。独立换席记录。上游为 [真实短行的高导体投影 §3](../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/digital_high_conductor_row_classes.tex)，审读快照 SHA256 `024ECFE53A15A223FADBC5AF6550F66BF575A7A7EBC689AD90B95E30672D75F6`。以下都保留同一固定目标、原两条 CRT 同余、真起点和原截段。

## 1. 一个全局共用的被动词使整层没有带符号节省

固定偶数目标 \(N\asymp X\)，活动底为 2，被动底为 3。写 \(b=\beta+6y\)，其中 \(\beta\) 及 \(a,a',r,e,e'\) 都与 6 互素。令 \(a'=a+rs\)。每个采样点满足实际两条同余 \(ab\equiv N\pmod{re},a'b\equiv N\pmod{re'}\)，并取原截段中 \(m=ab,m'=a'b\) 都属于 \((0,N)\) 的物理主体。活动相位为

\[
 u(m)=(-1)^{s_2(\lfloor(c+\varepsilon m)/2\rfloor\bmod Q)},
 \qquad (c,\varepsilon)=(0,1)\text{ 或 }(N,-1),\quad Q=4S.
\]

设 \(F_A(t)=u(m(t))u(m'(t))\)，\(H=\Pi_{2\bmod4}F_A\)，这里 \(\Pi\) 选择真实行变量的物理 Fourier 序号。上游 §3 的两位算式给出精确的符号恒等式

\[
 H(t)=F_A(t)\,\mathbf 1_{\mathcal C(t)},\qquad
 \mathcal C=\{\lfloor x'/S\rfloor-\lfloor x/S\rfloor+\Delta_\rho
                \text{ 奇}\},\quad
 \Delta_\rho=(\rho-1)/2\bmod2,\quad \rho=a'/a\bmod4.
 \tag{1}
\]

确实，低字固定时 \(f_4(z)f_4(\rho z+\gamma)\) 或为常数，或是带符号的 \((-1)^z\)。整层投影杀去前者，原样保留后者。真实活动斜率为奇数，因而物理余类和此处的数字余类一致。\(\Delta_\rho=s/2\bmod2\)，所以若按构成半箱的实际相对奇偶计算误差，只需分成 \(s\bmod4\) 的两个格。该固定步长不改变上游的几何和预算。

取三幂 \(P>N/3\)，对 \(0\le z<P\) 定义一个共同的周期词

\[
 m_z=3z+1+(z\bmod2),\qquad
 g_{N,\lambda}(z)=u(m_z)\exp(-2\pi i\lambda m_z),
 \quad\lambda\in\mathbb R.
 \tag{2}
\]

\(g_{N,\lambda}\) 在选任何一条筛行之前已经固定，同时用于两腿。设 \(G(t)=g_{N,\lambda}(\lfloor m/3\rfloor)\overline{g_{N,\lambda}(\lfloor m'/3\rfloor)}\)。在实际截段上奇数 3 单位的 \(m\) 只有一种可能的三进商余数，所以 \(m_{\lfloor m/3\rfloor}=m\)，另一腿相同。换言之，每个真实采样点都满足

\[
 G(t)=F_A(t)\exp\bigl(-2\pi i\lambda(m-m')\bigr).
\]

继续以真实工作周期 \(QP\) 投影。\(G(t+jQP/4)=G(t)\)，因为 \(QP/4\) 是其周期 \(P\) 的倍数。四点投影核为 \(\frac14\sum_{j=0}^3(-1)^j\) 乘以对应平移。该平均在活动坐标上的四步仍为奇数倍 \(S\)，故由 (1) 得

\[
 \exp\bigl(2\pi i\lambda(m-m')\bigr)\Pi_{2\bmod4}(F_A G)(t)
 =\exp\bigl(2\pi i\lambda(m-m')\bigr)H(t)G(t)
 =\mathbf 1_{\mathcal C(t)}.
 \tag{3}
\]

平移到物理周期外重建时始终使用 (2) 的周期延拓。\(G=F_A\exp(-2\pi i\lambda(m-m'))\) 只在原物理主体上使用。\(\lambda=0\) 已对应任何要求统一实扭相的估计。非零 \(\lambda\) 则覆盖来自真实差 \(m-m'\) 的任意固定相位。

令 \(\mathcal E\) 是 v186 归一的非负包络，\(V_0=X^{.018}\)，\(I_b\) 是每条真实筛行的实际区间。在其 \(Q\asymp A L_0 X^\sigma\)、\(0\le\sigma<.018\) 固定的范围内，(3) 和 v186 的两位箱误差合起来给出

\[
 \mathcal E\frac1{V_0}\sum_{t\in I_b}
 \exp\bigl(2\pi i\lambda(m-m')\bigr)\Pi_{2\bmod4}(F_A G)(t)
 =\tfrac12\,\mathcal E\frac{|I_b\cap\{0<m,m'<N\}|}{V_0}+O(X^{-\eta}).
 \tag{4}
\]

箱误差按原全包络归一。任意原外因子限制都可保留，且相界线的两条物理同余仍在。主体质量若为 \(X^{-o(1)}\)，(4) 排除对所有被动周期词统一的固定幂节省。公式没有为已指定的正负筛系数提供下界。\(P\asymp X\) 是重构完整物理字的一个允许周期。底 3 的真实数字和相位尚待控制。具体地，\(\lambda=0\) 及直接活动相位下，(2) 在 \(z=1\) 取 \(-1\)、在 \(z=3\) 取 \(+1\)，但二者的三进数字和相同。

正峰在真实行扭相上有确定宽度。取标准 CRT 代表 \(0\le y_*<ree'\)，原主体的 \(b\asymp X^{.670}\) 给出末行变量 \(|t|\le C V_0\)。在 (3) 再乘 \(\exp(2\pi i\omega t)\)，则 \(|\omega|\le1/(8CV_0)\) 时每个非零项的实部仍至少为 \(1/\sqrt2\)。反过来，对任意单位被动词，包括真实三进数字和，行扭相的 Parseval 给出

\[
 \int_0^1\mathcal E\left|
 \frac1{V_0}\sum_{t\in I_b}\Pi_{2\bmod4}(F_A G)(t)e^{2\pi i\omega t}
 \right|^2d\omega
 =\frac1{V_0}\left(\tfrac12\mathcal E\frac{|I_b|}{V_0}+O(X^{-\eta})\right),
\]

此处 \(I_b\) 已截到原物理主体。全角平均因此有严格节省，而固定扭相附近宽 \(\asymp V_0^{-1}\) 的正峰可以耗去同阶平方质量。

## 2. 在原 \(P\asymp X^{.982}\) 周期上，固定三元组也能重构几乎全部符号

这里固定实际的 \((a,a',r,N,\beta)\)，其中 \(a\ne a'\)，而遍历原全部内因子 \(e,e'\)。共同真实行写成 \(y=v_r+rt\)，\(t\in I\) 的长度为 \(O(T)\)，\(T\asymp X^{.342}\)。\(e,e'\) 对应的短行是这个 \(t\) 区间内带实际 CRT 起点、步长 \(ee'\) 的子列。其步长为奇数，因此共同和末行的四点最高层投影给出同一个 \(H(t)\)。汇总重复采样后的非负权记作 \(w(t)\)。在任意归一到总质量一的内因子包络中，每条子列的点权为 \(O(1/V_0)\)，所以 \(w(t)\ll V_0^{-1}\) 且 \(\sum w(t)\ll1\)。真实被动坐标满足

\[
 z(t)=z_0+2ar\,t\pmod P,\quad
 z'(t)=z'_0+2a'r\,t\pmod P,\quad
 \Phi(z)=\widetilde\rho z+d,\quad \widetilde\rho=a'/a\pmod P,
 \tag{5}
\]

其中直读三进商的两个截断余数固定。若两腿都用反射三进商，两斜率同时加负号，后续不变。两条 (5) 的系数均为 3 单位。每个 \(t\) 在共同区间对应不同的 \(z\)，因为 \(T<P\)。

称有向边 \(z(t)\to\Phi(z(t))\) 为被选中的边，当 \(H(t)\ne0\) 且 \(w(t)>0\) 时加上该边。它们组成置换 \(\Phi\) 的若干有向路径和环。任给一个共同实扭相 \(\zeta(t)\in\mathbb C\)、\(|\zeta(t)|=1\)，在每条边上要求同一个被动词满足

\[
 g(z(t))\overline{g(\Phi(z(t)))}=\overline{\zeta(t)}H(t).
 \tag{6}
\]

沿路径逐点赋单位相位即可满足全部边。每个环至多牺牲一条最轻边。环长大于 \(L\) 时，这至多损失该环重量的 \(2/L\)，距离实部的理想值按单边至多两倍计。

对于长至多 \(L\) 的环，\(\Phi^\ell(z)=z\) 是线性同余。若有解，其可解集合是模 \(P/\gcd(P,(a')^\ell-a^\ell)\) 的同一类。单位 LTE 给出

\[
 \gcd(P,(a')^\ell-a^\ell)\le (a+a')\ell\ll A\ell.
 \tag{7}
\]

当 \(a'\equiv a\pmod3\) 时，提升的指数是 \(v_3(a'-a)+v_3(\ell)\)；当 \(a'\equiv-a\pmod3\) 时奇 \(\ell\) 无 3 因子，偶 \(\ell\) 指数由 \(v_3(a'+a)+v_3(\ell)\) 给出。因为 \(z(t)\) 的斜率是单位，该同余在真 \(t\) 轴上仍只有一个类。若 \(L=\lfloor X^{.009}\rfloor\)，其类间距 \(\gg X^{.982-.330-.009}\gg T\)。至多 \(L\) 个点能属于短环。总损失为 \(O(L/V_0+1/L)\)。因此存在一个周期 \(P\) 的共用被动词 \(g\)，使得

\[
 \Re\sum_t w(t)\zeta(t)\Pi_{2\bmod4}(F_A\,g(z)\overline{g(z')})(t)
 \ge \sum_t w(t)|H(t)|-O(X^{-.009}).
 \tag{8}
\]

同一个 \(g\) 同时用于此三元组的两腿及所有原 \(e,e'\)；可依赖该固定三元组和共同扭相。(8) 在原放大周期上排除逐三元组且对任意被动词统一的短行界，也排除把这种逐三元组上确界取进外平均后的界。这一步不要求单一周期 \(X^{.982}\) 的词能在不同三元组通用。(4) 为全局共用词另给了不同结论。

## 3. 保持真数字相位时的准确乘子与未覆盖项

令 \(x_0=x\bmod S,x'_0=x'\bmod S\)，\(z=x//S\bmod4,z'=x'//S\bmod4\)。最高层的真实符号可以直接拆为

\[
 H=T_S(x_0)T_S(x'_0)
 \sum_{i,j=0}^{3}f_4(i)f_4(j)\mathbf1_{\{i-j+\Delta_\rho\text{ 奇}\}}
 \mathbf1_{\{z=i\}}\mathbf1_{\{z'=j\}}.
 \tag{9}
\]

两个指标都是长度 \(Q/4\) 的周期区间指示，单个 Fourier 一范数 \(O(\log Q)\)。把它们插进真实筛行只改变实扭相以及各行起点的常相位，总乘子成本 \(O(\log^2 Q)\)。因此若在原外权内能对这两族扭相统一控制低 \(Q/4\) 整个二进词乘真实三进数字和的签名行界，就能以对数损耗控制最高层。这里傅里叶下标对 \((h,h')\) 是事先固定的，而行扭相会随真实斜率变动。这个低字仍有 \(\log_2 Q-O(1)\) 位。把原短行上只能完成的低周期界用于它，会留下同一个周期与长度的缺口。

低端已有刚性的真符号。若 \(s\ne0\)，令 \(v=v_2(s)\ge1\)，则 \(x'-x=\varepsilon rs b/2\) 在取当前周期余数以前精确成立。在 \(v\) 个最低二进位上，两腿具有 \(v-1\) 个共同位，只在最高的那一位互补。因此两腿的这部分 Thue–Morse 符号总为 \(-1\)，在每个真 CRT 样本中都如此。这里 \(v\le\log_2 |s|<\log_2 S\)。单独把这些共同低位当作可产生随机符号的变量，不能控制 (9) 的和。剩余的是同一真行上的低 \(Q/4\) 活动字与固定相位 \(\exp(2\pi i\theta s_3)\) 的关联。特别是 \(G=1\) 的逐行带符号问题没有从 (3) 或 (8) 得到结论。

## 4. 可复跑的双 CRT 点检

下列 Python 验证直读与反射各 30 点，包含整层精确正号、一个全局词、非零自然扭相和固定三元组的短周期图。真平移的投影在整段物理周期上计算。

```python
from cmath import exp, pi

N, r, a, ap = 6 * 2**35, 17, 1063, 1097
Q = 2**14
delta = ((ap * pow(a, -1, 4) % 4)-1)//2
P = 3
while P <= N // 3:
    P *= 3
v = (N * pow(a, -1, r) - 1) * pow(6, -1, r) % r
left = (N - a * (1 + 6*v)) // r
right = (N - ap * (1 + 6*v)) // r
samples = []
for ep in (35, 55, 77):
    u = right * pow(6*ap, -1, ep) % ep
    for e in (13*19, 19*23):
        w = left * pow(6*a, -1, e) % e
        y0 = v + r * (u + ep * ((w-u) * pow(ep, -1, e) % e))
        step = r * e * ep
        for n in range(3, 8):
            y = y0 + step*n
            b = 1 + 6*y
            assert (a*b-N) % (r*e) == (ap*b-N) % (r*ep) == 0
            assert 0 < a*b < ap*b < N
            samples.append((y, step))

def phase(n, den):
    return exp(2j*pi*(n % den)/den)

def active(m, reflect):
    arg = N-m if reflect else m
    return (-1)**((arg//2 % Q).bit_count() % 2)

def projection(fun, y, step, passive_period):
    return sum((-1)**j * fun(y + j*step*Q*passive_period//4)
               for j in range(4)) / 4

error, counts = 0, []
for reflect in (False, True):
    def signal(y):
        b = 1 + 6*y
        return active(a*b, reflect) * active(ap*b, reflect)

    def passive(z, numerator):
        z %= P
        m = 3*z + 1 + z%2
        return active(m, reflect) * phase(-numerator*m, 137)

    count = 0
    for y, step in samples:
        h = projection(signal, y, step, 1)
        b = 1+6*y
        x, xp = [((N-m if reflect else m)//2) for m in (a*b, ap*b)]
        mask = (xp//(Q//4) - x//(Q//4) + delta) % 2
        assert h == signal(y)*mask
        count += mask
        for numerator in (0, 5):
            def actual(t):
                c = 1 + 6*t
                return (signal(t) * passive(a*c//3, numerator)
                        * passive(ap*c//3, numerator).conjugate())
            weight = phase(numerator*(a-ap)*b, 137)
            got = weight * projection(actual, y, step, P)
            if numerator == 0:
                assert got == mask
            error = max(error, abs(got-mask))
    counts.append(count)

    small = 3**15
    rho = ap * pow(a, -1, small) % small
    assignment = {}
    equations = []
    for y, step in samples:
        h = projection(signal, y, step, 1)
        if h == 0:
            continue
        b = 1+6*y
        z, zp = a*b//3 % small, ap*b//3 % small
        offset = (ap*(1+6*v)//3-rho*(a*(1+6*v)//3)) % small
        assert zp == (rho*z+offset) % small
        equations.append((z, zp, int(h)))
    assert len({z for z, _, _ in equations}) == len(set(equations))
    outgoing = {z: (zp, sign) for z, zp, sign in equations}
    incoming = {zp: (z, sign) for z, zp, sign in equations}
    assert not ({z for z in outgoing} <= {z for z in incoming})
    for z in list(outgoing) + list(incoming):
        if z in assignment:
            continue
        assignment[z] = 1
        stack = [z]
        while stack:
            current = stack.pop()
            for neighbors in (outgoing, incoming):
                if current not in neighbors:
                    continue
                other, sign = neighbors[current]
                if other not in assignment:
                    assignment[other] = assignment[current]*sign
                    stack.append(other)
                assert assignment[other] == assignment[current]*sign
    assert sum(sign*assignment[z]*assignment[zp]
               for z, zp, sign in equations) == count

assert error < 1e-12
print('N, P, CRT samples, active layer, max error:', N, P, len(samples), counts, error)
```

已复跑。\(N=206158430208\)、\(P=94143178827\)，共 30 个双 CRT 点。直读和反射各有 20 点处于最高层。零实扭相的恒等式为整数精确；非零自然实扭相的最大复原误差为 \(1.03\times10^{-15}\)。短周期图也在两个方向恢复全部所选符号。同一物理点若在不同内因子中重复，图中只保留一条边，验算仍保留其重复权。这个有限样本检查精确符号，渐近的一半密度由 (4) 给出。

```powershell
$note = Get-Content -LiteralPath '研究接手/二读/v187_signed_high_layer_passive_obstruction.md' -Raw -Encoding utf8
[regex]::Match($note, '(?ms)^```python\r?\n(?<script>.*?)^```').Groups['script'].Value | & 'E:/Anaconda/python.exe' -
```

## 英文归档稿独立复核

2026-12-05 GMT。[归档 TeX](../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/signed_high_layer_shared_word_obstruction.tex) 的 SHA256 为 `90198809CB9911DC8C679916D66D13DFB1C80762968995D3E18C422248A77A80`。§1 的标准代表 \(0\le y_*<ree'\) 与 \(b\ll X^{.670}\) 给出末行 \(|t|\ll X^{.018}\)，故补偿原差相位后，所写扭相带内每项实部至少保留 \(1/\sqrt2\)。平方平均的 \(c_t\) 固定于积分变量之外。§2 的 LTE 对等余和异余单位均成立，短环类间距 \(\gg X^{.643}\) 大于共同支撑 \(O(X^{.342})\)，两类环的总损失为 \(O(X^{-.009})\)。§3 固定 Fourier 下标 \((h,h')\) 后，末行确切添加斜率 \(3\varepsilon ree'(ha+h'a')/Q\) 及真起点的常相位。稿中对两条实际 affine 扭相的要求允许这个随外因子变化的斜率，故 \(O(\log^2 Q)\) 转移量词吻合。另独立枚举了 32 种上两位符号及 270 个 affine 迭代固定点同余，均通过。未改 TeX。
