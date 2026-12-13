# 中央窗内没有纯大因子见证时的带号余项

本文给出一个可独立使用的余项估计。把中央窗内的合数按素因子的对数长度分组。若不存在一个完全由长因子构成的指定区间内的除数，平滑莫比乌斯和的贡献就受到两重限制。第一，参与求和的大因子子集的补组有更强的最短长度约束。第二，小因子总长必须越过一个随子集移动的阈值。保留这两个限制，可将下表中的余项上界直接用于[中央窗判据](GoldbachCentral.md)。其他工具见[整数估计工具](GoldbachTools.md)。

| 大因子的最低长度 $b$ | 近端上界 | 远端上界 | 带号余项绝对值的上极限严格小于 |
|---:|---:|---:|---:|
| $0.004$ | $0.000000473581$ | $0.000000000699$ | $0.000000474280$ |
| $0.004125$ | $0.000001224958$ | $0.000000004792$ | $0.000001229749$ |

各列分别向上取整到 $10^{-12}$。合计先加未取整数，再向上取整。极限沿全部偶数，使用普通半级分布的四倍上筛。本文没有估出其余整数块的带号总和，不能据表推出二元哥德巴赫猜想。

## 1　窗口、权和待估量

记 $\mathbb P$ 为真素数集，$N$ 为偶数，取

$$
 I=(N/3,2N/3],\qquad L_N=\log N,\qquad
 \mathfrak S(N)=2\prod_{p>2}\left(1-\frac1{(p-1)^2}\right)
                   \prod_{\substack{p\mid N\\p>2}}\frac{p-1}{p-2},
$$

$$
 A(m)=1_{\mathbb P}(N-m),\qquad B=\frac{\mathfrak S(N)}{L_N},\qquad
 M=\frac{N\mathfrak S(N)}{3L_N^2}.
$$

只用平方自由的 $m\in I$，写 $m=\prod_{i=1}^j p_i$，其中 $3\le j\le84$。其长度坐标为 $x_i=\log_m p_i\ge 2^{-64}$，对 $d\mid m$ 记 $x_d=\log_m d$，对指标集 $E$ 记 $x(E)=\sum_{i\in E}x_i$。总长为 $1$。固定

$$
 a=.464,\qquad D=.5-a=.036,\qquad
 \delta=2^{-12},\qquad c=.5-\delta,\qquad W=2^{17}.
$$

令 $Y$ 为 $c$ 加八个相互独立的 $[0,2/W]$ 均匀变量之和。以其尾分布定义确定函数 $\psi(t)=\Pr(Y\ge t)$，于是 $\psi=1$ 于 $t\le c$，$\psi=0$ 于 $t\ge c+\delta/2$。取

$$
 R(m)=\sum_{d\mid m}\mu(d)\psi(x_d)
     =\sum_E(-1)^{|E|}\psi(x(E)).
$$

称 $a<x_d<.5$ 的除数 $d$ 为见证。令 $\mathcal M$ 为上述域内至少有一个见证、没有任何素数见证且 $R(m)\ne0$ 的整数集。对固定的 $b$，令

$$
 \begin{aligned}
 \mathcal B_b&=\{m\in\mathcal M:\ \exists\text{ 见证 }d,\ 
                        x_p\ge b\text{ 对每个 }p\mid d\text{ 成立}\},\\
 \mathcal T_b&=\mathcal M\setminus\mathcal B_b,\qquad
 J(S)=\frac1M\sum_{m\in S}R(m)\big(A(m)-B\big).
 \end{aligned}
$$

表中最后一列控制 $\limsup_{2\mid N\to\infty}|J(\mathcal T_b)|$。只判断见证是否存在，同一个 $m$ 只计一次。令 $\varepsilon_b$ 为表中该列的值。若已有同一窗口的下界 $\liminf(\lambda_I+U+J(\mathcal M))>\Lambda$，其中 $\lambda_I=M^{-1}\sum_{m\in I}1_{\mathbb P}(m)A(m)$，$U$ 为未变动的其他项，则

$$
 \liminf_{2\mid N\to\infty}\big(\lambda_I+U+J(\mathcal B_b)\big)
                 >\Lambda-\varepsilon_b .
 \tag{1}
$$

所以可将剩余任务集中到同一偶数上的 $U+J(\mathcal B_b)$。换用其他窗口、归一化、平滑核或粗度时须重新核对下文输入。

## 2　从反射素数到无序单形

在 $\sum x_i=1$ 上置

$$
 d\nu_j=\frac{dx_1\cdots dx_{j-1}}{j!\prod_{i=1}^j x_i},
 \qquad x_j=1-\sum_{i<j}x_i,\qquad
 \nu(f)=\sum_{j=3}^{84}\int f\,d\nu_j .
$$

所需的算术输入如下。对各固定层、坐标有固定正下界、仅沿有限个超平面有分片边界的非负有界对称权 $f$，片内连续时有

$$
 \frac BM\sum_{m\in I} f(m)\longrightarrow \nu(f),
 \qquad
 \limsup_{2\mid N\to\infty}\frac1M\sum_{m\in I} A(m)f(m)\le4\nu(f).
 \tag{2}
$$

求和只在所给的平方自由层上。第一式来自素数定理。第二式用乘积序列的 Bombieri–Vinogradov 半级估计及一维线性上筛。以下说明所需的具体强度，方便替换算术输入。

* 先把各素数放在固定倍比的短区间，再收细。对反射端 $N-m$ 筛去小素数。对与 $N$ 互素的平方自由筛模 $d$，所筛类为 $m\equiv N\bmod d$，主密度为 $1/\varphi(d)$。各素因子均超过 $N^\xi$，其中 $\xi>0$ 固定，移去与模数不互素的中心项只产生低阶费用。
* 取一只素数作第一列，其余作第二列，乘积长度为 $O(N)$，各列长度 $U_1,U_2$ 都在固定正幂以上，重数有界。在本原导子 $f\asymp F$ 的一档，用特征大筛和 Cauchy 得到总误差上界
  $$
   (\log N)^{O(1)}
   \big(N/F+\sqrt{NU_1}+\sqrt{NU_2}+F\sqrt N\big).
  $$
  这里已按模数的额外因子求调和和。对任意固定 $\tau>0$，从足够大的对数幂到 $N^{1/2-\tau}$ 可省任意对数幂。小导子在素数列用 Siegel–Walfisz，额外互素条件在该列只删 $O(\log N)$ 个取值。盒数为固定对数幂，故可在通常带固定除数权的半级余项范围内求和。
* 筛限取 $N^{(1/2-\tau)/2}$，线性上筛函数在参数 $2$ 处为 $e^\gamma$。与 Mertens 乘积合并、再令 $\tau\downarrow0$，每个乘积的反射真素指示主项上盖为 $(4+o(1))\mathfrak S(N)/L_N$。每盒的素数密度换元为 $dm/\log m$ 乘有序坐标密度，除以 $j!$ 后得到 $\nu_j$。实际位置宽为 $N/3$，与 $M$ 相配。重素因子和固定厚度趋零的边界薄层不影响极限。

用 (2) 时取含见证条件的形状指示与 $R$ 正负部的乘积。$R=0$ 的边界可以直接包含，因其积分贡献为零。沿任一方向，上筛一侧扣去中心后系数至多为 $3$，反号一侧只用真素计数非负，系数至多为 $1$。因此

$$
      \limsup |J(\mathcal T_b)|\le3\nu(1_{\mathcal T_b}|R|).
 \tag{3}
$$

右端从此只需非负积分。放开某些形状限制时，须先把相应的交错和合并完毕。

## 3　两个频率估计和远端

令 $p=4/\pi$，$g_w(x)=|1-e^{iwx}|$，$w\ge0$。对 $\lambda>0$ 有

$$
 \exp\left(\int_0^\infty e^{-\lambda x}g_w(x)\frac{dx}x\right)
 \le e^{.63}\left(1+(w/\lambda)^p\right).
 \tag{4}
$$

确实，$2|\sin(t/2)|=(8/\pi)\sum_{n\ge1}(1-\cos nt)/(4n^2-1)$。逐项积分得 $(4/\pi)\sum_{n\ge1}\log(1+n^2w^2/\lambda^2)/(4n^2-1)$。分母倒数和为 $1/2$，且

$$
 \frac8\pi\sum_{n\ge1}\frac{\log n}{4n^2-1}
 \le\frac8\pi\left(\sum_{n=1}^6\frac{\log n}{4n^2-1}
      +\frac{36}{143}\frac{1+\log6}{6}\right)<.63 .
$$

用 $1+n^2u^2\le n^2(1+u^2)$ 及 $(1+u^2)^{p/2}\le1+u^p$ 即得 (4)。

平滑核的负导数是八重均匀密度卷积的平移。先对一个坐标取差分，把该密度积分，再对其余坐标取差分。傅里叶反演给

$$
  |R|\le\frac1\pi\int_0^\infty
    \min(1,(W/w)^8)\prod_i g_w(x_i)\,\frac{dw}{w}.
 \tag{5}
$$

这里用到了 $|\sin(w/W)/(w/W)|^8$，第一只差分消掉零频奇性。

以 $X$ 表示所有 $x_i<b$ 的小坐标，长度和为 $V$。其余坐标称为大坐标。取 $v=7/2$，

$$
 K=\int_0^1(e^{vt}-1)\frac{dt}t
     =\sum_{j\ge1}\frac{v^j}{j\,j!},\qquad 12<K<12.096 .
$$

**远端 $V\ge 2D=.072$。** 大坐标总长至少 $1-84b>0$。用 $\sum_{\rm 大}x_i/(1-84b)\ge1$ 标出一只大坐标，消去它的分母并由总长补齐该坐标，付 $g_w(x_i)\le\min(w,2)$。选择哪一只恰好抵消该组阶乘的首因子。余组插入 $e^{-x}$，总费用至多 $e$。小组另插入 $e^{vx/b}$，退回时付 $e^{-2Dv/b}$，因标出的是大坐标而没有改变 $V$。放开其余层数及总长，按无序阶乘取指数。(4) 可用 $\lambda=1$，小组额外的指数不超过 $2K$，因为 $g_w\le2$。故远端在 (3) 中的费用至多

$$
 C_{\rm far}(b)=
 \frac{6e}{\pi(1-84b)}e^{.63+2K-2Dv/b}
 \left[1+\log W+\frac18+
     W^p\left(\frac1p+\frac1{8-p}\right)\right].
 \tag{6}
$$

方括号中的常数项在 $0<w<1$ 用 $\min(w,2)/2\le w$，其余用 $1$。幂次项统一用 $1$。频率超过 $W$ 时另有 $(W/w)^8$。


## 4　禁见证对补组的约束

以下均在近端 $V<2D$。小组 $X$ 非空，否则已有纯大因子见证。将 $R$ 按选入的大坐标子集 $L$ 分组，写 $s=x(L)$，其余大坐标组成补组 $C$，长 $r=1-V-s$。固定 $L$ 后对 $X$ 的所有子集做交错和。

若 $s>a$，因没有纯大因子见证，必有 $s\ge.5$，整组权为零。若 $s+V\le c$，整组都在平滑函数的平台上，交错和为零。其余情形下，$r>1-2D-a=a$，同样由禁见证得 $r\ge.5$。所以两组均非空，必须有

$$
  c-2D<s\le a,\qquad c<s+V\le.5,\qquad
  \alpha=s+V-c\in(0,\delta],\qquad r=.5+\eta,\quad \eta=\delta-\alpha .
 \tag{7}
$$

**补组引理。** 记 $u=\sum_{x\in L,\ x<D}x$，则补组中每个坐标 $y$ 都满足

$$
                  y\ge D+\eta+u .
 \tag{8}
$$

证明时从 $C$ 中去掉 $y$。因 $y\ge b>\delta\ge\eta$，余长 $r-y<.5$，故 $r-y\le a$。再把 $L$ 中所有短于 $D$ 的坐标逐个添回。每一步从至多 $a$ 的位置增加严格小于 $D$，新和仍严格小于 $.5$。它仍是纯大坐标子集，因而至多为 $a$。终值 $r-y+u\le a$ 即为 (8)。这一步只对 $x<D$ 作逐个添加，长度等于 $D$ 时不能直接用严格越界判断。

对最短坐标至少为 $\beta$ 的非空无序组，其总长在 $t$ 处的密度为 $\omega(t/\beta)/\beta$，其中 $\omega$ 为 Buchstab 函数。需要的数值界为

$$
                   \omega(h)<.56146\quad(h\ge13).
 \tag{9}
$$

简证如下。置 $J_n=(1_{t\ge1}/t)^{*n}/n!$，$n\ge1$，先在尺度 $\beta=1$ 计算。以总长消分母得到 $tJ_n(t)=\int_0^{t-1}J_{n-1}(u)du$ 对 $n\ge2$ 成立，单颗项为 $J_1(t)=1/t$ 于 $t\ge1$。于是 $\sum J_n=\omega$。奇数层与偶数层之差为 $\rho(t-1)/t$，其中 $\rho$ 为 Dickman 函数，由同一递推改一处符号可得。由 $x\rho(x)=\int_{x-1}^x\rho(u)du$ 及首段 $\rho=1$ 得 $0<\rho(x)\le1/\lfloor x\rfloor!$。两倍偶数层和 $E$ 与两倍奇数层和 $O$ 在 $t>2$ 满足 $tE'=O(t-1)-E(t)$、$tO'=E(t-1)-O(t)$。因 $O>E$，从 $2$ 起 $E$ 递增、$O$ 递减，在首次丧失单调性处代入即矛盾。两者极限相同。对 $\omega$ 作拉普拉斯变换得

$$
 \int_0^\infty e^{-zt}\omega(t)\,dt
       =\exp\left(\int_z^\infty e^{-u}\frac{du}u\right)-1 .
$$

乘 $z$ 并令 $z\downarrow0$，得到极限 $e^{-\gamma}$，其中 $\gamma$ 为欧拉常数。故 $\omega(t)\le e^{-\gamma}+\rho(t-1)/t$，取 $e^{-\gamma}<.5614595$ 即得 (9)。一般 $\beta$ 只需缩放。

固定小组后，对 $L,C$ 的所有层求和。展开大坐标子集产生的二项系数恰将无序阶乘拆成两组。两组总长的积分元为 $ds$，第二组由总长补齐。因 $s>c-2D>13b$、$r\ge.5>13D$，(8) 即使只保留 $y\ge D$，两组密度乘积也至多

$$
      \frac{.56146}b\frac{.56146}{D}.
 \tag{10}
$$

若两组均只用下限 $b$，会多付 $D/b$ 倍。此处先证明 (8) 再放宽组内限制，不能在放宽后的任意两组上重新断言 (8)。

## 5　单侧差分和八重平滑

令 $F(t)=1-\psi(c+t)$，它在 $t\le0$ 为零。因 $X$ 非空，翻转小组的子集后，给定大组 $L$ 的交错和绝对值为

$$
 \left|\sum_{E\subseteq X}(-1)^{|E|} F(\alpha-x(E))\right|.
$$

在 $\Re\zeta=\lambda=1/\delta$ 上，$F$ 的拉普拉斯变换为

$$
 \widehat F(\zeta)=\frac1\zeta
      \left(\frac{1-e^{-2\zeta/W}}{2\zeta/W}\right)^8 .
$$

写 $\Phi(x)$ 为括号的八次幂的模，$x=w/W$，$q=\lambda/W=1/32$。有

$$
 \Phi(x)=e^{-8q}\left(\frac{\sinh^2 q+\sin^2 x}{q^2+x^2}\right)^4
        \le\min(1,x^{-8}).
$$

用绝对收敛的反演积分，取两半轴之和，得到上界

$$
 \frac{e^{\lambda\alpha}}\pi\int_0^\infty
       \frac{\Phi(w/W)}{|\lambda+iw|}
       \prod_{x\in X}|1-e^{-(\lambda+iw)x}|\,dw .
 \tag{11}
$$

幂次项使用更精细的积分

$$
                 \int_0^\infty x^{p-1}\Phi(x)\,dx<.46 .
 \tag{12}
$$

在 $0\le x\le2$ 取 $P(x)=1-x^2/6+x^4/120$。由 $0\le\sin x\le xP(x)$、$1-P(x)^2\le x^2/3$ 和 $\sinh^2 q\le q^2+q^4/2$，上式中的比值至多 $P(x)^2+q^2/2$。因此 (12) 左边不超过

$$
 e^{-8q}\int_0^2 x^{p-1}(P(x)^2+q^2/2)^4\,dx+\frac{2^{p-8}}{8-p}.
$$

末节给出有理复算。常数项用 $\Phi(x)\le\min(1,x^{-8})$，还可得

$$
       \int_0^\infty \frac{\Phi(w/W)}{|\lambda+iw|}\,dw
                 \le 1+\log 32+\tfrac18.
 \tag{13}
$$

在 $0<w<\lambda$ 用 $1/\lambda$，其余用 $1/w$ 即可。


## 6　复合泊松分布的密度

对有限正测度 $\mu$，记 $\mathcal E(\mu)=\sum_{n\ge0}\mu^{*n}/n!$，零次项是原点单位质量。取

$$
 k(t)=1_{0<t<1}\frac{e^{vt}-1}{t},\quad \mu(dt)=k(t)dt,\quad
 e^{-K}\mathcal E(\mu)(dt)=e^{-K}\delta_0(dt)+f(t)dt .
$$

右边是复合泊松和的分布。跳跃个数的均值为 $K$，单次跳跃的密度为 $k/K$。下文用到

$$
                    \|f\|_\infty<.19 .
 \tag{14}
$$

这是绝对连续部分的本性上界。单次跳跃的截断使密度可以在 $1$ 处跳跃。

写 $\phi(\xi)=\int_0^1 e^{i\xi t}k(t)dt$，$G=\Re\phi$。用 $k(t)=\int_0^v e^{ut}du$ 得

$$
 \phi(\xi)=\int_0^v\frac{e^{u+i\xi}-1}{u+i\xi}\,du,
 \qquad |\phi(\xi)|\le\min(K,36/|\xi|),
$$

其中 $e^v-1+v<36$。先扣除零次和一次，余下变换 $e^{-K}(e^\phi-1-\phi)$ 绝对可积，故可作傅里叶反演。单次项密度至多 $33e^{-12}$。在 $0\le\xi\le12$，对 $e^\phi$ 用其模 $e^G$，扣除的两项另按 $1+K$ 付费。以下按正频率半轴列出各笔积分上界。

1. $0\le\xi\le1.5$。因 $\int_0^1t^2k(t)dt>6.33$ 及 $1-\cos x\ge x^2/2-x^4/24$，有 $K-G\ge2.55\xi^2$，积分至多 $\sqrt{\pi/(4\cdot2.55)}<.556$。
2. $1.5\le\xi\le\pi$。因 $G$ 单调不增，积分至多 $(\pi-1.5)e^{-2.55\cdot2.25}$。
3. $\pi\le\xi\le2\pi$。取 $\phi$ 的实部，被积函数分子为 $u(e^u\cos\xi-1)+\xi e^u\sin\xi$，分母为 $u^2+\xi^2$。前半段分子非正，后半段用 $\int_0^v ue^u du=(v-1)e^v+1<84$。故积分至多 $\pi e^{-12+84/(1.5\pi)^2}$。
4. $2\pi\le\xi\le12$。由 $|\phi|\le36/\xi$，积分至多 $(12-2\pi)e^{-12+36/(2\pi)}$。
5. 前述扣除项的总代价至多 $12(1+K)e^{-12}$。
6. $\xi\ge12$。因 $|e^w-1-w|\le |w|^2e^{|w|}/2$，积分至多 $36^2 e^{-9}/24$。

将六笔相加除以 $\pi$，再加 $33e^{-12}$，用末节的有理上盖得 $0.185115630225$ 以下，证得 (14)。

**可选的收紧。** 保留低频的四次修正，可以把 (14) 改为 $.164$。取 $h=1.8$、$A_0=3.169$、$B_0=.186$，由 $\int t^j k(t)dt=\sum_{n\ge1}v^n/(n!(n+j))$ 得 $K-G\ge A_0\xi^2-B_0\xi^4$。定义

$$
 H_j(y)=\frac{(2j-1)!!}{2(2y)^j\sqrt{\pi y}},\qquad (-1)!!=1 .
$$

在 $[0,h]$ 对 $e^{B_0\xi^4}$ 展至一次，余项至多 $\tfrac12B_0^2\xi^8e^{B_0h^2\xi^2}$。积分至 $\pi$ 并计入 $1/\pi$ 后，前四笔为

$$
 H_0(A_0)+B_0H_2(A_0)+\tfrac12 B_0^2H_4(A_0-B_0 h^2)
        +.43e^{-A_0h^2+B_0h^4}.
$$

改在 $6\pi$ 处分割频带，$K>12.09$。在 $[\pi,2\pi]$ 分两半，在 $[2\pi,6\pi]$ 每 $\pi/2$ 一段使用 $36/\xi$。计入 $1/\pi$，中频上盖为

$$
 e^{-K}+\tfrac12e^{-K+84/(1.5\pi)^2}
      +\tfrac12\sum_{j=4}^{11}e^{-K+72/(j\pi)} .
$$

另加单次项 $33e^{-K}$、扣除项 $e^{-K}(6+13+36\log(6)/\pi)$ 与尾部 $36^2 e^{-K+36/(6\pi)}/(12\pi^2)$。采用 $\pi>3.14$，按低频四项、中频三项及后三项的顺序，上整到 $10^{-5}$ 单位可用 $(15851,221,47,11,1,13,149,19,23,42)$，和为 $16377$。本文表格始终使用 $.19$。

## 7　保留移动下限的近端估计

定义 $z=1-v/(\lambda b)$，两档参数均有 $z\lambda b\ge8$。给定频率 $w$，在小坐标上按 $t=x/b$ 换元，插入因子 $e^{vt}$。原坐标的密度 $dx/x$ 对应 $dt/t$。由三角不等式，

$$
 \frac{1_{0<t<1}e^{vt}|1-e^{-(\lambda+iw)bt}|}{t}
 \le k(t)+\frac{1_{0<t<1}(1-e^{-z\lambda bt})}t+
                    \frac{e^{-z\lambda bt}g_{wb}(t)}t,\qquad t>0 .
 \tag{15}
$$

记右端后二项为有限正测度 $\sigma$ 的密度。由于小组取无序积分，放开层数及最小长度后，小组倾斜长度和的测度不超过 $\mathcal E(\mu)*\mathcal E(\sigma)$。其第二个因子的总质量满足

$$
 \begin{aligned}
 e^{\|\sigma\|}
 &\le\exp\big(\operatorname{Ein}(z\lambda b)+.63\big)
              \left(1+(w/(z\lambda))^p\right)\\
 &\le z\lambda b\, e^{.578+.63}
              \left(1+(w/(z\lambda))^p\right),\\
 \operatorname{Ein}(x)&=\int_0^x (1-e^{-u})\,du/u .
 \end{aligned}
 \tag{16}
$$

第一步用 (4)，第二步用 $\operatorname{Ein}(x)-\log x$ 单调递减，在 $x=8$ 处小于 $.578$。

关键在退回倾斜的顺序。由 $s\le a$，既有 $ds=d\alpha$，又有

$$
      V/b\ge R_\alpha=(c-a+\alpha)/b .
$$

在 (11) 取绝对值后，固定小组先换成 $\alpha$，再按非负积分交换次序。对第二个卷积因子的任一长度和 $w_0$，原点质量和连续部分分别给出

$$
 \int_{t+w_0\ge R_\alpha}
        e^{-v(t+w_0-R_\alpha)}e^{-K}\mathcal E(\mu)(dt)
 \le e^{-K}+\frac{.19}{v}
 < \mathcal R,\qquad \mathcal R=e^{-12}+\frac{.19}{v}.
 \tag{17}
$$

连续部分只需从 $\max(0,R_\alpha-w_0)$ 积分。即使 $R_\alpha>0$，$w_0$ 也可能已过阈值，故要保留原点质量。由 (17)，原小组积分至多 $\mathcal R e^{K+\|\sigma\|-vR_\alpha}$。而

$$
 \int_0^\delta e^{\lambda\alpha-v\alpha/b}d\alpha
        =\delta\,\frac{e^z-1}{z}.
$$

把 (3)、(10)–(13)、(16) 和 (17) 合并，利用 $\lambda\delta=1$，得到

$$
 \begin{aligned}
 C_{\rm near}(b)
 &=\frac{3\cdot.56146^2(e^z-1)}{D\pi}
       \exp\left(K+.578+.63-\frac{v(D-\delta)}{b}\right)\mathcal R\\
 &\hspace{1cm}\cdot
       \left(1+\log32+\frac18+.46(32/z)^p\right),\\
 \limsup_{2\mid N\to\infty}|J(\mathcal T_b)|
 &\le C_{\rm near}(b)+ C_{\rm far}(b).
 \end{aligned}
 \tag{18}
$$

若先用两组下限均为 $b$、只留 $V>c-a$、直接按总质量估计小组，则近端前因子为 $3\cdot.56146^2(e-1)z/(\pi b)$。在相同的平滑矩 (12) 下，(18) 对该近端恰乘以

$$
 \boxed{\displaystyle
 \frac b{.036}\left(e^{-12}+\frac{.19}{v}\right)
                \frac{e^z-1}{z(e-1)}} .
 \tag{19}
$$

三个因子依次来自禁见证补组、复合泊松密度和移动下限。它们只对近端使用一次。


## 8　接回中央窗判据

式 (1) 可以直接用于[中央窗的筛权与见证](GoldbachCentral.md)中的组合估计。为固定口径，取 $U$ 为唯一素数见证的未扣中心读数，仍含半素数。具体地，在同样的中央窗、平方自由和最小长度下，把总因子数扩至 $2$ 至 $84$，取

$$
 Q(m)=\{q\mid m:\ q\in\mathbb P,\ a<x_q<.5\},\qquad
 U=\frac1M\sum_{\substack{m\text{ 在此域内}\\Q(m)=\{q\}}}
           A(m)\sum_{d\mid m/q}\mu(d)\psi(x_d).
$$

只需唯一的素数见证，允许同时有更小的合数见证。此处的 $U$ 不随 $b$ 改变。举例，若上游输入已给

$$
 \liminf_{2\mid N\to\infty}(\lambda_I+U+J(\mathcal M))>.21009776142
$$

且能对表中一个固定的 $b$ 证明

$$
 \limsup_{2\mid N\to\infty}\big(U+J(\mathcal B_b)\big)\le.210 ,
 \tag{20}
$$

则依次有 $\liminf\lambda_I>.00009728714$ 或 $\liminf\lambda_I>.000096531671$。这只是条件换算。用反证法时，若存在无限多个中央窗无素数对的偶数，只需在该子列上得到与上游输入相冲突的同一组合上界。本文未证明 (20)，也未给出有效起点及此前有限区间的验证。

## 9　复算程序

以下 Python 3 程序仅用标准库。对 $e^x$ 用正项和加几何尾，对 $e^{-x}$ 用正项和的倒数。对 $\log u$ 用 $2\operatorname{arctanh}((u-1)/(u+1))$，下一项除以 $1-((u-1)/(u+1))^2$ 控尾。取 $3.14159<\pi<3.14160$，故 $1.273<p<1.274$。式 (12) 中多项式按 $x^2$ 的次数存储。在 $[0,1]$ 上各系数按符号选择指数端点。在 $[1,2]$ 上整项非负，先用 $p<1.274$，再展开积分。乘 $2^{1.274}$ 的系数为正，因为它等于非负多项式在缩放后乘正权的积分。

```python
from fractions import Fraction as F
from math import factorial as fac

def exp_up(x):
    assert 0 < x < 60
    return sum(x**j/fac(j) for j in range(181)) + x**181/fac(181)/(1-x/182)

def exp_neg(x):
    assert 0 < x < 100
    return 1/sum(x**j/fac(j) for j in range(181))

def ceil12(x):
    return -((-10**12*x)//1)

def log_bounds(x, n):
    w = (x-1)/(x+1)
    assert 0 <= w < 1
    t = 2*sum(w**j/j for j in range(1,2*n,2))
    return t, t + 2*w**(2*n+1)/((2*n+1)*(1-w*w))

lo, hi = F('3.14'), F(22,7)
pl, ph = F('1.273'), F('1.274')
log2 = F('.69315')
v, K, delta, D = F('3.5'), F('12.096'), F(1,4096), F('.036')
assert log_bounds(F(2),11)[1] < log2
assert exp_up(F(1)) < F('2.719')
lg = [log_bounds(F(n),40)[1] for n in range(1,7)]
assert (8/lo)*(sum(lg[n-1]/(4*n*n-1) for n in range(1,7))
               + F(36,143)*(1+lg[-1])/6) < F('.63')
assert sum((-1)**(j-1)*F(8**j,j*fac(j)) for j in range(1,50)) \
       - 3*log_bounds(F(2),11)[0] < F('.578')
assert 1+17*log2+F(1,8)+exp_up(ph*17*log2)*(1/pl+1/(8-ph)) < 3400000

def square(a):
    y = [F(0)]*(2*len(a)-1)
    for j,x in enumerate(a):
        for k,t in enumerate(a):
            y[j+k] += x*t
    return y

q = F(1,32)
assert (1+q*q/6/(1-q*q/20))**2 < 1+q*q/2
a = square([F(1),-F(1,6),F(1,120)])
a[0] += q*q/2
a = square(square(a))
m0 = sum(t/(2*j+(pl if t>0 else ph)) for j,t in enumerate(a))
m1 = exp_up(ph*log2)*sum(t*2**(2*j)/(2*j+ph) for j,t in enumerate(a))
m1 -= sum(t/(2*j+ph) for j,t in enumerate(a))
moment = exp_neg(8*q)*(m0+m1) + exp_up(ph*log2)/(256*(8-ph))
assert moment < F('.46')

k0 = sum(v**j/(j*fac(j)) for j in range(1,51))
assert 12 < k0 and k0+v**51/(51*fac(51))/(1-v/52) < K
assert sum(v**j/((j+2)*fac(j)) for j in range(1,21)) > F('6.33')
assert F('6.33')*(F(1,2)-F(9,4)/24) > F('2.55')
assert exp_up(v)-1+v < 36 and (v-1)*exp_up(v)+1 < 84
assert hi/(4*F('2.55')) < F('.556')**2
terms = [F('.556'), (hi-F('1.5'))*exp_neg(F('2.55')*F('2.25')),
         hi*exp_neg(12-84/(F('1.5')*lo)**2),
         (12-2*lo)*exp_neg(12-36/(2*lo)),
         12*(1+K)*exp_neg(F(12)), F(36**2,24)*exp_neg(F(9))]
density = sum(terms)/lo + 33*exp_neg(F(12))
assert density < F('.19')
print(ceil12(moment), ceil12(density))

for b in (F('.004'), F('.004125')):
    assert b > delta and F('.5') > 13*D and F('.5')-delta-2*D > 13*b
    assert b/delta-v >= 8 and 1-84*b > 0
    z = 1-v*delta/b
    cost = 1+5*log2+F(1,8)+F('.46')*exp_up(ph*(5*log2+log_bounds(1/z,12)[1]))
    near = 3*F('.56146')**2*(exp_up(z)-1)*cost/(D*lo)
    near *= exp_neg(v*(D-delta)/b-K-F('.578')-F('.63'))
    near *= F('.19')/v + exp_neg(F(12))
    far = 6*F('2.719')*3400000/((1-84*b)*lo)*exp_neg(2*v*D/b-2*K-F('.63'))
    print(b, ceil12(near), ceil12(far), ceil12(near+far))
```

第一行输出依次是平滑矩及复合泊松密度的上盖，后两行依次为 $b$、近端、远端、合计。除 $b$ 外，单位均为 $10^{-12}$。

```text
448677974849 185115630225
1/250 473581 699 474280
33/8000 1224958 4792 1229749
```
