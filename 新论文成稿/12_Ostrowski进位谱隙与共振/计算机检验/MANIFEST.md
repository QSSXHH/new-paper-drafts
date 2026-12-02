# Reproduction for *Reflected Fourier sums and resonances in Ostrowski numeration*

Run the following commands from this directory. The Python certificates use the standard library. The independent guarded-block certificate uses Node.js 18 or newer. The proof relies on the exact block inequalities verified by these certificates. The separate direct enumerations check the path representation on small inputs.

~~~powershell
python -I carry_certificate.py --base 1 --length 8 --direct-bound 128 --block-bound --primitive-axis
python -I carry_certificate.py --base 2 --length 6 --direct-bound 128 --block-bound --primitive-axis --negative-controls
python -I independent_check.py
python -I period_two_certificate.py --length 8 --direct-bound 256 --low-phase both
python -I period_two_certificate.py --length 8 --direct-bound 256 --low-phase 1 --axis
python -I independent_period_two.py
python -I robust_all_one.py
node independent_robust_all_one.js
python -I check_reflection_cube_pairs.py
python -I check_reflection_gap_dictionary.py
python -I independent_reflection_gap_dictionary.py
~~~

| Verification | Scope and role | Archived output |
| --- | --- | --- |
| [Constant-system author certificate](carry_certificate.py) and [independent certificate](independent_check.py) | Exact quadratic-field interval checks for the two block inequalities. The authors' two runs also compare carry paths with direct digit enumeration up to 128 and retain negative controls. | [Author record](verified.txt) · [Independent record](independent_receipt.txt) |
| [Alternating-system author certificate](period_two_certificate.py) and [independent certificate](independent_period_two.py) | Modulo 3 checks cover both alignments. The real phase theorem uses the aligned 7,122-interval two-axis certificate; the independent script checks that sufficient alignment. Six-position failures are recorded as failures of the shorter certificate. | [Author record](period_two_verified.txt) · [Independent record](independent_period_two_receipt.txt) |
| [Guarded-block author certificate](robust_all_one.py) and [independent certificate](independent_robust_all_one.js) | Exact rational proof of the robust block inequality. One implementation sweeps ordered lines; the other pairs the legal words, reconstructs carries from the two-denominator basis and clips polygons directly. Both reconstruct 140 states and 4,695 positive-width cells. | [Author record](robust_all_one_receipt.txt) · [Independent reproduction and interface check](../../../研究接手/二读/长程首轮.md) |

The combined Python rerun covers the carry and guarded-block checks. The fixed-reflection check has its own archived output. The independent auditor reran the on-disk JavaScript through the Node REPL and recorded the result in the audit. Archived outputs preserve the historical commands from before the project moved. The long-block lower bound, same-tail transfer, bilinear estimates and sieve applications use analytic proofs. [Combined Python output](rerun.txt) · [Arithmetic transfer and sieve audit](../../../研究接手/二读/2026-12-01_固定反射算术.md)

The finite-scale \(U^3\) comparisons use quadratic-field arithmetic and triangulation. The program checks the two-variable integral and the sign of each comparison. Run from this directory.

~~~powershell
python -I '../研究记录/exact_fib_u3.py' 4 5 6 7
python -I '../研究记录/exact_fib_u3.py' 4 6 --reflection -14328 23184 1
~~~

[Exact program](../研究记录/exact_fib_u3.py) · [Full output and additional parameters](../研究记录/exact_fib_u3_receipt.txt)

Exact quadratic-field checks of the guarded A and B, zero and alternating target pairings. The program separates actual encoding endpoints from admissible rotation cubes. [check_reflection_cube_pairs.py](check_reflection_cube_pairs.py) · [Archived output](reflection_cube_pairs_receipt.txt) · [Independent audit](../../../研究接手/二读/2026-12-01_固定反射立方.md)

The two short-gap dictionary searches use formal Fibonacci coefficient pairs and actual integer words. Both prove the \(126\)-leaf coverage. The second also verifies \(636\) paired full-digit cubes. [Full-digit audit](../../../研究接手/二读/2026-12-01_全位整数立方.md) [Archived output](reflection_gap_dictionary_receipt.txt)

Orders four through eight have a separate certificate. The formal search checks the long-gap and zero-window pairs, and regenerates all 6,688 short-gap witnesses with the same SHA-256. The independent reader verifies coverage and decodes 437,072 integer vertex words at two consecutive integer anchors. The proof of the transfer to integers is analytic. [Author run](reflection_high_order_search_receipt.txt) · [Independent run](independent_high_order_receipt.txt) · [Analytic audit](../../../研究接手/二读/2026-12-01_四至八阶反射立方.md) · [Type I audit](../../../研究接手/二读/2026-12-01_Fibonacci高阶TypeI.md)

~~~powershell
python -I check_reflection_high_order.py
python -I independent_high_order_certificate.py
~~~

The alternating 1,2 certificate uses the full integral phase lattice. Regeneration matches the stored JSON Lines, and the independent decoder rechecks all 6,076 rows against a two-step recurrence and replays 53,787 witnesses at genuine integer anchors. There are also 1,410 full-integer cube comparisons. [Author run](period12_reflection_cubes_receipt.txt) · [Independent run](independent_period12_reflection_receipt.txt)

The convergent detector is checked against greedy coding in six exact quadratic encodings, including a prefix change and large caps. The five-window exponents are checked rationally at the example level \(29/50\). The separate Chen calculation distinguishes analytic lower and upper bounds from approximate quadrature and rigorously certifies the signs of both conditional brackets. [Detector run](bounded_digit_detection_receipt.txt) · [Detector audit](../../../研究接手/二读/2026-12-01_有界部分商数字窗.md) · [Chen calculation](chen_levels_receipt.txt)

~~~powershell
python -I check_period12_reflection_cubes.py --integer-samples
python -I independent_period12_reflection_cubes.py
python -I check_bounded_digit_detection.py
python -I recalculate_chen_levels.py
~~~

The mixed-core check covers 2,752 integer cubes including terminal caps outside the core and 2,377 reflected targets detecting the Pell-prefix obstruction. The metric proof uses finite-height analytic estimates. The split-level Chen calculation encloses the remaining signed zero-phase bracket and the thirteen switching bands with rational intervals. [Mixed-core run](nonperiodic_reflection_cores_receipt.txt) · [Metric audit](../../../研究接手/二读/2026-12-01_Gauss典型TypeI.md) · [Split-level run](chen_zero_phase_receipt.txt)

~~~powershell
python -I check_nonperiodic_reflection_cores.py
python -B recalculate_chen_zero_phase.py
~~~

The structural script checks 2,052 translated pairs at low orders and selected vertices in every layer of another 216 pairs at order 79. The all-order window program verifies rational margins at seven representative levels. The weighted-sieve program certifies a positive dimension-two bracket from the explicit sieve delay formulas. The moving-residue program verifies Ramanujan centering on prime and composite moduli, the compatible Maynard rectangles and the three-factor barrier. [Structural output](structural_reflected_cubes_receipt.txt) · [Window output](all_order_window_widths_receipt.txt) · [Weighted-sieve output](two_sided_three_factor_receipt.txt) · [Moving-residue output](chen_joint_residue_receipt.txt) · [Independent structural audit](../../../研究接手/二读/2026-12-01_任意阶反射母引理.md) · [Independent sieve audit](../../../研究接手/二读/2026-12-01_两侧三因子加权筛.md)

~~~powershell
python -I check_structural_reflected_cubes.py
python -I check_all_order_window_widths.py
python -B certify_two_sided_three_factor.py
python -B check_chen_joint_residue.py
~~~

The fixed-reflection Type II reproduction uses actual Ostrowski integer encodings for the safe high mask and simultaneous carries. It also checks the exact congruence splitting and strict Fourier exponent margins. The Chen reproduction checks primitive-character projection, dense-divisor support, conditional Selberg costs and the new interval of the pointwise zero phase. [Type II output](fixed_reflection_type_two_receipt.txt) · [Primitive-support output](chen_primitive_support_receipt.txt) · [Independent Type II audit](../../../研究接手/二读/2026-12-01_固定反射TypeII.md)

~~~powershell
python -B check_fixed_reflection_type_two.py
python -B check_chen_primitive_support.py
~~~

The larger-moduli check covers finite integer-frequency reductions, strict parameter margins and a modulus-adaptive counterexample. The Chen lower-sieve check encloses the gain and both cutoff budgets with rational arithmetic. These checks accompany the analytic proofs. [Larger-moduli output](larger_reflection_moduli_receipt.txt) · [Lower-sieve output](chen_lower_level_receipt.txt) · [Independent moduli audit](../../../研究接手/二读/2026-12-01_模数放大与1比11.md) · [Independent lower-sieve audit](../../../研究接手/二读/2026-12-01_陈氏下筛水平556.md)

~~~powershell
python -B check_larger_reflection_moduli.py
python -B check_chen_lower_level.py
~~~

Run from this directory:

```text
python -B check_averaged_reflected_product_moduli.py
```

Checks dyadic rotation labels, real inverse intervals, integer frequency folds, and the Vaughan and sifting scales for the averaged product-modulus estimates. [Receipt](averaged_reflected_product_moduli_receipt.txt)

Run from this directory:

```text
python -I ../研究记录/check_high_chen_box_dispersion.py
```

Checks Rosser support, the single-point CRT geometry, local centering, and the fixed-weight conductor decompositions. [Receipt](../研究记录/high_chen_box_dispersion_receipt.txt)

```text
python -I ../研究记录/check_chen_even_prefix_budget.py
```

Checks the exact Rosser continuation, conditional CRT densities, admissibility of the original Fibonacci box and rational budget enclosures. [Receipt](../研究记录/chen_even_prefix_budget_receipt.txt)

The five-factor switching certificate evaluates the upper rational box sum and the lower sums for the four-factor obstruction. It checks all 56 cutoff intervals. [Script](check_five_factor_switching.py) · [Fresh output](five_factor_switching_receipt.txt)

The first-crossing check compares every high coefficient in seven finite Rosser trees with both groupings. It verifies the even-cover charge and the smaller charge for selected true odd crossings. [Script](../研究记录/check_chen_first_crossing.py) · [Fresh output](../研究记录/chen_first_crossing_receipt.txt) · [Independent review](../../../研究接手/二读/2026-12-01_数字五因子与首次越线.md)

The selective-switching check uses the clipped exact boxes and one-prime penalty computation. Run it with Python in isolated mode. [Script](check_selective_four_factor.py) · [Output](selective_four_factor_receipt.txt)

The signed Chen check runs as python -B check_chen_odd_continuation.py from the research-record directory, since it imports the first-crossing check in that directory. It verifies the small Rosser trees, the common tilted local model, and the three rational budget rows. [Script](../研究记录/check_chen_odd_continuation.py) · [Output](../研究记录/chen_odd_continuation_receipt.txt) · [Cross review](../../../研究接手/二读/2026-12-01_选择性倒换与奇续尾.md)

The exact five-factor check runs as python -I -B check_exact_five_true_weight.py here. It verifies the rough-part budget and both largest-factor bands. From the research-record directory, run python -B check_chen_high_first_crossings.py for the signed crossing integrals, and python -I -B check_four_factor_switching_half.py and python -I -B check_three_factor_switching_full.py for the two exact switching budgets. The three-factor script loads the same integer convolution by explicit path. [Real weights review](../../../研究接手/二读/2026-12-01_恰五因子真权与深层越线.md) · [Claude handoff review](../../../研究接手/二读/2026-12-01_Claude交接半阶至三因子.md)

From the research-record directory, run python -B check_chen_full_square_budget.py and python -I -B check_chen_complementary_rosser.py. The first uses a same-directory import and gives the rational sub-half-level bracket, two small-core charges and strict signed cells. The second checks exact ordinary and odd suffix comparisons and dense divisor families. [v0.20 cross-review](../../../研究接手/二读/2026-12-01_半层陈筛与互补分组.md)

From the research-record directory, run `python -I -B -X utf8 check_chen_subhalf_high_crt_elimination.py` for the second Vaughan regrouping and the smooth-prefix reduction. Run `python -B -E -s -X utf8 check_chen_adaptive_rough_cores.py` for the rational Dickman charges and the exact exponent margins and unique splits of the remaining positive CRT box. The latter uses the same-directory `check_chen_first_crossing.py`. [v0.21 cross-review](../../../研究接手/二读/2026-12-01_自适应续尾与高联模余项.md)

From the research-record directory, run `python -I -B -X utf8 check_chen_signed_fibres_asymmetric_vaughan.py` and `python -I -B -X utf8 check_chen_right_projection.py`. These verify the exact cofactor identities, ordered divisor allocation, asymmetric Vaughan weights, and right-prime projections on a finite Fibonacci example. The latter uses unit amplitude in place of the positive logarithmic weight. The asymptotic savings and the second-moment reduction use the analytic proof. [v0.22 cross-review](../../../研究接手/二读/2026-12-01_真筛有符号缩并与双素余项.md)

From the same directory, run `python -I -B -X utf8 check_chen_cofactor_regrouping.py` and `python -I -B -X utf8 check_chen_primitive_pair_and_third_vaughan.py`. The first checks the reordered square-free cofactor assignments and the true upper-edge examples. The second checks the low-conductor inversion, signed recursion identities, and strict margins of the higher-modulus example. [v0.23 cross-review](../../../研究接手/二读/2026-12-01_真筛迭代分解与整层重组.md)

From the research-record directory, run `python -I -B -X utf8 check_chen_nested_cofactor_dispersion.py`. The check covers 30 strict exponent margins, the surviving inner products, the true single-sample box and its proper conductors, seven normalization identities and 168 CRT examples. The uniform discrepancy estimates and the lower bound on the absolute envelope are proved in TeX. [Proof](../研究记录/chen_nested_cofactor_dispersion_section.tex) · [Independent review](../../../研究接手/二读/2026-12-01_嵌套辅因子与单样本盒.md)

From the research-record directory, run `python -I -B -X utf8 check_chen_long_prime_redistribution.py`. The script uses rational arithmetic for the two actual Rosser words, the widths of the divisor windows, the strict Type I and regrouping margins, and all 30 and 62 nontrivial proper patterns containing the large prime and some inner primes. [Proof and independent review](../../../研究接手/二读/2026-12-01_二次Vaughan与真实素数侧.md)

From the research-record directory, run `python -I -B -X utf8 check_chen_true_rosser_redistribution.py` to check the uniform window margins, the actual .4931 word and its 512 deletion patterns, and the near-half continuations. Run `python -B -E -s -X utf8 check_chen_full_square_budget.py` in the same directory to reproduce the original Chen bracket `5210087751 / 10^12`. [Independent review and scope](../../../研究接手/二读/2026-12-01_全真Rosser与双数字陈氏定理.md)

From the research-record directory, run `python -I -B -X utf8 check_zeckendorf_all_order_borrowing.py` to check the two axial phase differences, the strict golden-rotation tails and the equal or opposite phases at five moduli. The witness calculation samples nine orders through 128. The analytic borrowing argument covers every fixed order. [Independent review](../../../研究接手/二读/2026-12-01_Zeckendorf全阶借位与逐偶陈氏.md)

From the same directory, run `python -I -B -X utf8 check_cap_gcd_all_order_reflection.py` to check both zero axes, both interior parities, two cylinder endpoints and actual even-target obstructions for constant and mixed cap periods. The analytic proof covers arbitrary fixed orders and arbitrary pure periods. [Independent review](../../../研究接手/二读/2026-12-01_周期数制模数充要判据.md)

From the same directory, run `python -I -B -X utf8 check_prefix_rotation_colours.py` to compute the depth-four digit intervals and all twelve folded endpoint sums over \(\mathbb Q(\sqrt2)\). The transfer from positive windows to Chen representations is analytic. [Independent review](../../../研究接手/二读/2026-12-01_有限前缀恢复数位陈氏.md)

From the same directory, run `python -I -B -X utf8 check_prefix_colour_boundary.py`. It verifies the three-arc profiles, exact finite candidate counts on both target sequences, and the period of the denominator state modulo 39. The convergent argument extends the candidate identities to the infinite sequences. [Independent review](../../../研究接手/二读/2026-12-01_逐偶薄旋转窗与陈氏双边估计.md)

From the same directory, run `python -I -B -X utf8 check_chen_quantitative_thin_overlap.py` for the exact exponent comparisons, including all 12,000 switched level cells. Run `python -B -E -s -X utf8 check_thin_window_finite.py` for the inverse-target catalogue, including finite exhaustive counts, digit-state checks, and the nonisolated endpoint. The uniform analytic estimates and prime-factor forcing are supplied by the proofs. [Independent review](../../../研究接手/二读/2026-12-01_临界薄窗的有限候选与素因子障碍.md)

## File fingerprints

From the research-record directory, run `python -I -B -X utf8 check_chen_composite_outer_dispersion.py` and `python -I -B -X utf8 check_chen_prime_upper_edge_primitive.py`. The first checks 19 strict margins on 52 exact polytope vertices and 408 opened CRT examples. The second checks the absolute fee and the fixed-cofactor energy calculation on the actual upper edge. The sign cancellation and the conditional Haar bounds are in the analytic proof. [Prime-pair review](../../../研究接手/二读/2026-12-01_素数双腿积有理色散.md) · [Composite review](../../../研究接手/二读/2026-12-01_复合外因子色散.md)

| File | MD5 | SHA-256 |
| --- | --- | --- |
| [carry_certificate.py](carry_certificate.py) | `4680e7bee4f24b743c7b39658d783df4` | `9cd4ab8d2338ca37d6173f599dff37cada32df9e2dd4263372433d65d4625f8f` |
| [independent_check.py](independent_check.py) | `87c01eeaec36939da028dbc885a14b01` | `764512a335427995c97bde83f5d38cb311c554038c461528543f69e980f58279` |
| [independent_period_two.py](independent_period_two.py) | `7a9a3a1827fe2674a101f5d57b13702c` | `265df95a52d2ea316e7ca320f5d72b5f76bc6c511b0b6e699e6c1abf4133cf5f` |
| [independent_period_two_receipt.txt](independent_period_two_receipt.txt) | `848b06170c408202d2eb5f5589c65adb` | `8f8ea0ce19bcb77049743690671266fda66c7ab432082025d78757fae3155fb6` |
| [independent_receipt.txt](independent_receipt.txt) | `18567c256617c01a62d4052a1009d853` | `3b928190d2e4c6ce17fdb117671f0a89916ea58117fb81900d0554d4e2f9962b` |
| [independent_robust_all_one.js](independent_robust_all_one.js) | `a1f2b3c2440ac8d84b9abddfc70abf8f` | `a668e2628a041bb9a822dbeb0b3f44155b1791bd834366a29eec7db8e43aa400` |
| [period_two_certificate.py](period_two_certificate.py) | `6b412d14bb8076f5f99e5af86043f0d6` | `2e45e596f1a811293a346c16a12f2de712d2d4ec47e1423416bd4de755991322` |
| [period_two_verified.txt](period_two_verified.txt) | `16ed66901b52594b3f80b01d8d3b5a1f` | `0754d33b9009e252801a28d98f6d590b1118fae57c35541b1a079355b6d2e839` |
| [rerun.txt](rerun.txt) | `c128763c80fa40bd921b7f09cf8402a0` | `59882fac738baf1a76cec03e37fbda947f9b4f06c1b3645d6d1116cc25ae5bec` |
| [robust_all_one.py](robust_all_one.py) | `5bde8b0685d8c4eb17f7310bbcef047c` | `1bab8ce6ea0f75a4ec3457f08ebf1e545144dca917122c75f668796c3477599c` |
| [robust_all_one_receipt.txt](robust_all_one_receipt.txt) | `c1657255619cc15499727e804ce80d90` | `5e9356cf10dfe112f8945ab942d2c7f5e3e6df07dc28bf68bafca8b5fe4898d0` |
| [verified.txt](verified.txt) | `37cc710c98439a9f06edddea8c7f3a00` | `19a4918e977cfecdbc5dd9045e76df290473b4a7861d2283b93662131fa564e1` |
| [exact_fib_u3.py](../研究记录/exact_fib_u3.py) | `78e63d232a2635329953620d1ca8ae8c` | `20e9db716fd69db79569f719140796d162743f88775b78f478d61b1bcf04c627` |
| [exact_fib_u3_receipt.txt](../研究记录/exact_fib_u3_receipt.txt) | `7c1cd487bc34189adeec8f2cd4c55ddf` | `44479c42b07d608ca15b7b44ee339e04fe9130ca2832f06db5a6902cc11ed9d4` |
| [check_reflection_cube_pairs.py](check_reflection_cube_pairs.py) | `614b5d793447b13ffa1d8b014d4bb304` | `b34fdc21e8b5c6ed6b224f2070677d741cd712035a2f38a64db8421508c57654` |
| [reflection_cube_pairs_receipt.txt](reflection_cube_pairs_receipt.txt) | `81426e2eade72de1ec97dc0782581a36` | `95a6b442e3b8f6bbf3f52afda3fdd680ad779c03df3eaccd9293a313929ee0e2` |
| [check_reflection_gap_dictionary.py](check_reflection_gap_dictionary.py) | `6261309884fe1f8643682678ab0dbb3c` | `bf1af14e4dbe9bd245b06431e9431dbbc76f10f76391f19acadcbd213fbfe44d` |
| [independent_reflection_gap_dictionary.py](independent_reflection_gap_dictionary.py) | `d50fb36a6b7eadcd7dc49d88a59b32c6` | `579fd1d693ab2ba10bb42b1e6d8a348995819df59472c1a968c94955524acd6e` |
| [reflection_gap_dictionary_receipt.txt](reflection_gap_dictionary_receipt.txt) | `e0472881242eb1132d3d92f4cbe7aee7` | `e0a2162b68e78cedfd9b87eb2bf84db9f63329db1686292d6bb94ce71c4b7738` |
| [check_reflection_high_order.py](check_reflection_high_order.py) | `8097aa159f98c4bf30679f93e47ab1e3` | `1ab60b07b613ebdd88a2d6b0b53112e359c1ffbf747733ad8018a1a3045a087a` |
| [reflection_high_order_certificate.jsonl](reflection_high_order_certificate.jsonl) | `d8be2bd4c56a0a6606156ffa530aabce` | `f9e5babcfefcf439ba539c88e95b201236991f1b14a507293f44c0d8cbdfa160` |
| [reflection_high_order_search_receipt.txt](reflection_high_order_search_receipt.txt) | `4c5e28b7bfc35a0ad73da6e95ef4ca01` | `2b69abc69784686517de9a0f1153f85bccb7b395fba16b6f8de1ddfe478f20d4` |
| [independent_high_order_certificate.py](independent_high_order_certificate.py) | `8ca48f9bf34e2201c6ab57b667c21134` | `65afc0ed36888a5290286be2ecb42acd16ac8e614413fb167c1cea62dffe4ec9` |
| [independent_high_order_receipt.txt](independent_high_order_receipt.txt) | `79693c896ae4d603ab9b9b61079cc8c0` | `989cd0b1b9254b72e3b568d9463b6c1981ba89456a21f0d50d069919b4637c17` |
| [check_period12_reflection_cubes.py](check_period12_reflection_cubes.py) | `65fa2d724594d614fc33b0725cfda7a7` | `e831026009751bdce43816963c9b564951737c11736f6196b569b2f50ddbba9a` |
| [period12_reflection_cube_certificate.jsonl](period12_reflection_cube_certificate.jsonl) | `e785f579923900a559557314d19aeb72` | `0aab917570b0943744ec851134759200aedcc6dafa4edff16b430e19129cabda` |
| [period12_reflection_cubes_receipt.txt](period12_reflection_cubes_receipt.txt) | `ea0b861d87b998a72cde7bb88eb8522d` | `7e39ec2eff45c569b026bde1a1dc3246a99543cfaedf26cbbac38a3393ec3581` |
| [independent_period12_reflection_cubes.py](independent_period12_reflection_cubes.py) | `e0443ca4b88127faabfd7b70ff904f69` | `1731aa7dcc2067324a06077a52911e3586b0c1fd4a14b8013692f949cfb56cc4` |
| [independent_period12_reflection_receipt.txt](independent_period12_reflection_receipt.txt) | `4abfc52523c460f78b4406b1d079d10e` | `f9461da307c68cc4fdfe121aaeb8425b418c2dc6a685e3d2126c3cd2c6dda0d5` |
| [check_bounded_digit_detection.py](check_bounded_digit_detection.py) | `8d30d092ecfb02e679a8114bafe324e4` | `a0f78ffed0a6ec82980766928bdb40a1a029f2082fbd9a16e91d745c6b842de2` |
| [bounded_digit_detection_receipt.txt](bounded_digit_detection_receipt.txt) | `f54b171f262cfb7a54f80a0db41f992a` | `bc27c6eb5f707095c7a0eb2df76cdbd322b1353391a898718d6afbde7e12481c` |
| [recalculate_chen_levels.py](recalculate_chen_levels.py) | `169628ad4df09cc64a0a8a7b252f67a9` | `7ec0755c3d4cb037ed87777c02c325f4e75739e0f0c868a3f3c6b92e4ed10eac` |
| [chen_levels_receipt.txt](chen_levels_receipt.txt) | `1868a38e065d0ce0dbe4c6157a781e0f` | `58e6b85057692cab5ca9abd762075d87e03c446dfa9d86d1945b41975b53dff3` |
| [check_nonperiodic_reflection_cores.py](check_nonperiodic_reflection_cores.py) | `c87e3e288c74311ff1298cdfde3a430a` | `59ee342f1707a60d7afcc258af5eee1d99cbed6509bee96878cb099455be5ddc` |
| [nonperiodic_reflection_cores_receipt.txt](nonperiodic_reflection_cores_receipt.txt) | `d55c6ca24b68ddcb1aad5836d236553f` | `25b44d038679499eaa7f2185d92c0d4f712b15a5b5ab7d469f595c01e8ef1cba` |
| [recalculate_chen_zero_phase.py](recalculate_chen_zero_phase.py) | `987c30b0a21ab8701cfd1046d552e499` | `9a4ff96cc91740e0a029912ff6edfc82bb7130f3d4516a2439cecc6805bdcf77` |
| [chen_zero_phase_receipt.txt](chen_zero_phase_receipt.txt) | `03c02ba3fc24053943710dd048fc37b5` | `dad1506378d660b4c09ed214114ca2061b098be9a0051c7c42a4716e165541be` |
| [check_structural_reflected_cubes.py](check_structural_reflected_cubes.py) | `f884cdca023f530198a2fa7fd9136b33` | `ffa35acb68c629b7e55e2766671ceac272ca1ec567334eea32f8606bfb886fd1` |
| [structural_reflected_cubes_receipt.txt](structural_reflected_cubes_receipt.txt) | `34a08e096b0492877ba02aa030d5cf6a` | `2ceaed7dfcaeea3e95d24fce290e19dfedf0ccac3c32ae572f42672287f9d49b` |
| [check_all_order_window_widths.py](check_all_order_window_widths.py) | `72ff5495109b58c8edf96f1ba6918361` | `6200c61434f692233d19a9d14a34a1ccd34db6d65721c283ec9e6bf581ae70cc` |
| [all_order_window_widths_receipt.txt](all_order_window_widths_receipt.txt) | `de3c6727f1f985ffdbad8c56c255d328` | `9843887a7e453420f4969e73dfdab2296c043a731c4e477cafc7c8b7778476f8` |
| [certify_two_sided_three_factor.py](certify_two_sided_three_factor.py) | `b782d5c94d342c6a30cf5793bae13e6c` | `42798d110fbcbb759b36d0d988c89426865d08f585ffebcb0360e4a57d7a27ca` |
| [two_sided_three_factor_receipt.txt](two_sided_three_factor_receipt.txt) | `77c92ce98969ef6c43bed58c2c5f2942` | `24cc13e0884fa2ab69178f794b6a1388120cb232c01805468cb4cefff79fbd82` |
| [check_chen_joint_residue.py](check_chen_joint_residue.py) | `62a49aad75b3e8722c1ecd578881b85c` | `5dcb570423b7ae3f912cc09fc6ad55b003c18ce145682803c0b69455399b73c1` |
| [chen_joint_residue_receipt.txt](chen_joint_residue_receipt.txt) | `8d0fb09b77cd18f34e2cff16e5642ac2` | `4f5bfa2537f8aa265c55140e97eebe7e48498d6eecdc60e80c510a15d64126e4` |
| [check_fixed_reflection_type_two.py](check_fixed_reflection_type_two.py) | `f598431bb6ed45666b7522f0b686b4a1` | `4ffb54b8dc947938adf55c5c80f7d8d8810a3b1e3a8ac3a873fc08a2388e4b3b` |
| [fixed_reflection_type_two_receipt.txt](fixed_reflection_type_two_receipt.txt) | `a38b1a433fa74aed78bfc671eef09650` | `629b28488a7b1aea66301efe766cd888161e5e29c1cee27f09b34f0b86ae2d66` |
| [check_chen_primitive_support.py](check_chen_primitive_support.py) | `73ee16acec23e49bd3d1c4660a390e6d` | `b525b9e12b88be31a35428342bb1ae5885334148b2fa731ca3d0b53c4cb54323` |
| [chen_primitive_support_receipt.txt](chen_primitive_support_receipt.txt) | `3fe747e4635404771fd3a9b4181eb613` | `c2e989453207ba8da6233ed2975d1fc0bdc34575da9788b14652d9328b73deea` |
| [check_larger_reflection_moduli.py](check_larger_reflection_moduli.py) | `e62728e3bb5d401d0bd8991fd6573dcf` | `a7b5d73060003e67b2660c8ba12d72594970275105d4c5a78cf215d9742f2836` |
| [larger_reflection_moduli_receipt.txt](larger_reflection_moduli_receipt.txt) | `aaecaecf7f119ee12a2b5ff1bae8ff19` | `db533f28b1b1e675eacabbd48853578c7e244bef4d8153e8bd72acc3f1d7cc10` |
| [check_chen_lower_level.py](check_chen_lower_level.py) | `d3e5ff134ef635fc28749fca27753f66` | `c1a6f29e40ef8bc401f8c1df674a7aa8f5f7cb62091898ff02b4424d8a7dcb22` |
| [chen_lower_level_receipt.txt](chen_lower_level_receipt.txt) | `a4a2337faacbf185c09e85b6908acbd0` | `bb995926eccf2b198c27afbf5b0fbc228c65bfa9e6063fa7ad6747ff51e82eb9` |
| [check_averaged_reflected_product_moduli.py](check_averaged_reflected_product_moduli.py) | `0f506a83b09ad411a4599d496afa47fe` | `3442ca22f0265c3f9d2c1cf6024db6dc1fccd2ed66aacec284437c3dbed8d18a` |
| [averaged_reflected_product_moduli_receipt.txt](averaged_reflected_product_moduli_receipt.txt) | `7de127c55645100ce2819803c84c079d` | `47c4f21fa40f66c4baebe308d1280ceb348f0fcaff62e0dfb526e05ca1ff298d` |
| [check_high_chen_box_dispersion.py](../研究记录/check_high_chen_box_dispersion.py) | `485f9a8ea1bc1f1e7527ec1dabf11afa` | `e210931bc240910e6e5fc3ff60d83c31de038a8a71d7298c8182d9b7c6c1d5a8` |
| [high_chen_box_dispersion_receipt.txt](../研究记录/high_chen_box_dispersion_receipt.txt) | `cbad80747980979775544eb42aef417c` | `31a27061fcda0a64e4d6c83f7e9d07a965e700c98a1d85e0d2f29047e624cdb4` |
| [check_chen_even_prefix_budget.py](../研究记录/check_chen_even_prefix_budget.py) | `54de57b859919508757355cd278362fc` | `1b0043e951bc28ce7d19ea50ccfd5a19316eba589b46c78413b4c487e1775514` |
| [chen_even_prefix_budget_receipt.txt](../研究记录/chen_even_prefix_budget_receipt.txt) | `3e1af4cfcd9ee68fa800507151f4400b` | `356a4f1f632bfc639e05a26a4cee29471ec0485a07af6f0c78fbfa8b0840e0b0` |
| [check_five_factor_switching.py](check_five_factor_switching.py) | `63af980c35f4e08dc489a558c708c43e` | `001fc7563b40d655146087cd41571b7aef5747fb0c985d31b008bef453f1bd21` |
| [five_factor_switching_receipt.txt](five_factor_switching_receipt.txt) | `bcbab75a7734032bea2f4da38542343e` | `09726dd75e87f3fbb8f817e8b2fa12e9e68390613cc10248ef873efe3ea5f90e` |
| [check_chen_first_crossing.py](../研究记录/check_chen_first_crossing.py) | `7c9ed9ef7ce220b88e8d952c1d16ec26` | `ca46297ffa01338b02865fdc0c5162890f1f1bed8ce5acaf90a4562966ac5c25` |
| [chen_first_crossing_receipt.txt](../研究记录/chen_first_crossing_receipt.txt) | `8ec3e077e8c1c20e7a0b5eb6cb0589f0` | `6cc1f6b8dba0e33cf464095c81d964e72d2923873422b806807223fa7200cff1` |
| [check_selective_four_factor.py](check_selective_four_factor.py) | `b94963830acd7189cee69c345bc027d1` | `cd4723c4afc3e20799445ffa7316e83eb54ef6e067929824cd3899feb9dea40e` |
| [selective_four_factor_receipt.txt](selective_four_factor_receipt.txt) | `45b43eed26b5a0e597dbbeaa2b4fe217` | `e9f448ecf14fa5aa220d97791ea2eeff1fa6ebb52c29b15c174702853aac6d05` |
| [check_chen_odd_continuation.py](../研究记录/check_chen_odd_continuation.py) | `512dbd9b45e5f5df6e3c075fc2334c87` | `e93b6b248a052975d09d8d0b9f4de509b4562a711d9a8aff44a01b6a0f025130` |
| [chen_odd_continuation_receipt.txt](../研究记录/chen_odd_continuation_receipt.txt) | `f3691dd0b383f66be5b9ca671d977350` | `3975d1b40c9537fe2614f4a69f570225cfeec4d888893493a5fc290e0e77a532` |
| [check_exact_five_true_weight.py](check_exact_five_true_weight.py) | `d5521f198e04dc9c57d28258f63ee38b` | `a3622de2316640485aca8d01c3ffef4249737d2d94f34eb158950d83e536a8eb` |
| [exact_five_true_weight_receipt.txt](exact_five_true_weight_receipt.txt) | `2e7c739a7fef3398548562a8b61b62f3` | `4c044caeab40a7c01fe6ae7c8206ae1e4b6525971767519bdb30c997590ef49e` |
| [check_chen_high_first_crossings.py](../研究记录/check_chen_high_first_crossings.py) | `44c51e0a972cdd9e7f92b2513c68fccf` | `64f43fb918eb77f02c9578880f8c5a6a101cce1372f287cd012e422106e4a531` |
| [chen_high_first_crossings_receipt.txt](../研究记录/chen_high_first_crossings_receipt.txt) | `78d212860d1f27ad435154b0d06409b3` | `39935f6b9fcfac15dbf763900b40e937cdbbfcb1f1190d51bab2445d17678a2d` |
| [check_four_factor_switching_half.py](../研究记录/check_four_factor_switching_half.py) | `3a0d546923fd86840a097bddda40df27` | `66a251f8236763bd8cf5e9ac0883efdccd6cf5ee66451c961a88ce4f984b1d74` |
| [four_factor_switching_half_receipt.txt](../研究记录/four_factor_switching_half_receipt.txt) | `2f3c52f1110e5fa13bd7fc1a2ef7bf79` | `357936925760fc911f1f83720891bdd2f52bd10a4f7742b1957569a3e6563e86` |
| [check_three_factor_switching_full.py](../研究记录/check_three_factor_switching_full.py) | `9b2c38dc1ec553c50bd646d80a15b7c1` | `56acae473e2706c1b7db21d74d1ce43e49d969a2c5a8e63f51c690b277211b40` |
| [three_factor_switching_full_receipt.txt](../研究记录/three_factor_switching_full_receipt.txt) | `433ef6277dbd9b7a28df63bb15805b6a` | `723c58c606a4fd959a40e6d8490b9c7631439587cfde283b2024ec12c3322a00` |
| [check_chen_full_square_budget.py](../研究记录/check_chen_full_square_budget.py) | `8abb8b66f12ed45dea1af3ebfc6574b1` | `8249a7ec5369f7a0d9e1b7eec0ee69958f7f948a311d0a3a8fae1f13551bf66e` |
| [chen_full_square_budget_receipt.txt](../研究记录/chen_full_square_budget_receipt.txt) | `b91340c1bb85213de4a6d05a1f014b86` | `24f56ec2bb60083a094c22fa7d8f93ea0da8d904ef068871a9a5b91c6de5a1a0` |
| [check_chen_complementary_rosser.py](../研究记录/check_chen_complementary_rosser.py) | `f62577f25096860860c3707fbe0d7e5b` | `5f052d3ad63c7c6995181ed898bd3fe76232f607cf8566763642684fbde46b76` |
| [chen_complementary_rosser_receipt.txt](../研究记录/chen_complementary_rosser_receipt.txt) | `827b026bf81d335130cc662fd44c9cf8` | `ee9c44c2c741e645852dbef4ad24fac9c7c4f5bc86a37e437ceb7e386a3afaea` |
| [check_chen_subhalf_high_crt_elimination.py](../研究记录/check_chen_subhalf_high_crt_elimination.py) | `4f72110e33a8e12f2ce14654f431f498` | `de196f22e21e61b482a12667019b2d6b9445e8524296cadcbe4b9611b4ea7ef2` |
| [chen_subhalf_high_crt_elimination_receipt.txt](../研究记录/chen_subhalf_high_crt_elimination_receipt.txt) | `ce3a8fe94bada31db881605325092e17` | `2ed24843863b34e1c4ed90358fb84fe877baf79e6e557007b4be05dc463554b6` |
| [check_chen_adaptive_rough_cores.py](../研究记录/check_chen_adaptive_rough_cores.py) | `cfce8dbf7abf70747eebe97cbc1d7262` | `d9bab51c16725cff5b6d1b8d81260bd22976f75947122b69886a604e3afe153e` |
| [chen_adaptive_rough_cores_receipt.txt](../研究记录/chen_adaptive_rough_cores_receipt.txt) | `1ac7cf5ea8f2daed37f2cf527aecb19b` | `2030b80c044b80f3d55e58dd5228ec397caed3b97f294c174868da685371da47` |
| [check_chen_signed_fibres_asymmetric_vaughan.py](../研究记录/check_chen_signed_fibres_asymmetric_vaughan.py) | `a3694c23492e9dbe844449f6f40aa7b2` | `b1cd17be3eef0f62b221d19aa33e02bd4dcd9ef08d256d8b9be21da333b1eaa1` |
| [chen_signed_fibres_asymmetric_vaughan_receipt.txt](../研究记录/chen_signed_fibres_asymmetric_vaughan_receipt.txt) | `a373b4beec23d07757a3ee0d37c32a8b` | `24c443b3a843355a80a8b804329dff7deeb3e2f6e7e6768b73fdba43afcbb885` |
| [check_chen_right_projection.py](../研究记录/check_chen_right_projection.py) | `39a5f122cc13c7873a740d87449b70f4` | `f6dd4538a8a8f92ea756fe483daa386050d567cc45db1d2847e27670e14ada8a` |
| [chen_right_prime_projection_receipt.txt](../研究记录/chen_right_prime_projection_receipt.txt) | `012f385f6cf769a49f104f671766769d` | `7783150bf38ddc02ae73ae9874c5ab7d752f30d1271f5ba4a2784470fa0c3c94` |
| [check_chen_cofactor_regrouping.py](../研究记录/check_chen_cofactor_regrouping.py) | `06af429c79e29c1f680b72da79118128` | `1925a84c3322bf5bb6e9eb3ba9a501108ebaec83011f68bd40c9d1e506e437ed` |
| [chen_cofactor_regrouping_receipt.txt](../研究记录/chen_cofactor_regrouping_receipt.txt) | `72eb515cf26348ee3b2a46fefc193583` | `084f2f6b84ff7633909c0828fe7dcdb4c33c7bbd8d61ccb3128ed1583b264af3` |
| [check_chen_primitive_pair_and_third_vaughan.py](../研究记录/check_chen_primitive_pair_and_third_vaughan.py) | `04a922043f5ee472c2648d7df47a192f` | `6db282e3dd627594f68f42724726a8951bf7eeaafee0aa15e74e882a70feaeb1` |
| [chen_primitive_pair_and_third_vaughan_receipt.txt](../研究记录/chen_primitive_pair_and_third_vaughan_receipt.txt) | `d4e4a0a7687348516c9e18fd1faacadb` | `c9587be3ed75aac7a700b0020b195d0e0909f68f9a3235bc891b62ab58c905c3` |
| [check_chen_composite_outer_dispersion.py](../研究记录/check_chen_composite_outer_dispersion.py) | `a322618aa6e0391f34d4e5b6372f4ad3` | `9687f43aeabb775ff7ca96d4c89307c5be54ca4f804957f26ef471558f305297` |
| [chen_composite_outer_dispersion_receipt.txt](../研究记录/chen_composite_outer_dispersion_receipt.txt) | `094a213688716f0d57848094e28ebd77` | `f480bf0c508db7942fe7df6634fbc199ec180d41ec805231369d5f9e130255a4` |
| [check_chen_prime_upper_edge_primitive.py](../研究记录/check_chen_prime_upper_edge_primitive.py) | `d80fb5b7fb5afa29141d0bcac15a6289` | `b41df64b9ed19bf20765870c8636fc07d89da9e6c32cb590f24c2587b00238c3` |
| [chen_prime_upper_edge_primitive_receipt.txt](../研究记录/chen_prime_upper_edge_primitive_receipt.txt) | `b3c4da288b9206b789cd76216f8b5b7d` | `60daa12944166b7f0d8d7d2f840a24ddf1eeca9be3d5c4532c133f77020d7117` |
| [check_chen_nested_cofactor_dispersion.py](../研究记录/check_chen_nested_cofactor_dispersion.py) | `7f065faeb3659377414665da0ad9fb90` | `cbf742963b7e784b1146c91ae9bb51dcfb39926a28065445a57172896a7ba370` |
| [chen_nested_cofactor_dispersion_receipt.txt](../研究记录/chen_nested_cofactor_dispersion_receipt.txt) | `02144fff5674a27c980a791232438f3a` | `6e0c89cc947b9ac434ff49e81d936e1035385955b41d4f33793770ee38d6ed01` |
| [check_chen_long_prime_redistribution.py](../研究记录/check_chen_long_prime_redistribution.py) | `1de5da16c1ec2e27d76aaa3c30cec81a` | `b4da644f3ebf81cbff9daed0dca05f50eb93dad8dccc77a84444fb39eecccdf9` |
| [chen_long_prime_redistribution_receipt.txt](../研究记录/chen_long_prime_redistribution_receipt.txt) | `03a466ab4abfdc7002e2d25ab4d52fcf` | `aae17896284b3e504f7ec5611ac2297ea4ff00b73f094947217b94e153c72c44` |
| [check_chen_true_rosser_redistribution.py](../研究记录/check_chen_true_rosser_redistribution.py) | `3d867d60196929607757660ad7b78b32` | `cdd0abd7b0f216a0ed890af75f77f9c81143c8fab48bd33711cf38636ddf40eb` |
| [chen_true_rosser_redistribution_receipt.txt](../研究记录/chen_true_rosser_redistribution_receipt.txt) | `737fe5197e9f17281965a64a9234e022` | `c7f41c9e85423de7554e1751f1cb84b1c7db1314f33cb697c708ea336e425588` |
| [check_zeckendorf_all_order_borrowing.py](../研究记录/check_zeckendorf_all_order_borrowing.py) | `35b6a12fc3ff442c3fea02bc14d261f2` | `5ece07162ba4319ae092d2e758664028ba794976b4b22ccae6dadec1e29fcf6e` |
| [zeckendorf_all_order_borrowing_receipt.txt](../研究记录/zeckendorf_all_order_borrowing_receipt.txt) | `877813819ed05cd3700dfbe68129a014` | `dfd2d733fc90190ccc20fa2cce105b2d381bf99b8111f74d2727782b1fd36897` |
| [check_cap_gcd_all_order_reflection.py](../研究记录/check_cap_gcd_all_order_reflection.py) | `a14783ba0f1dde84ca0b478fce304db3` | `1295bbc6b0a19287eb6583b949e5aa096095359df423fcf12b06a40fc65b5d15` |
| [cap_gcd_all_order_reflection_receipt.txt](../研究记录/cap_gcd_all_order_reflection_receipt.txt) | `4f6bf6b79bdca5f6c5168e6fc3312ffb` | `6c509e4cd0f4647110e16e0af7befafea558d75c786cacf0a8e320f642ccfe55` |
| [check_prefix_rotation_colours.py](../研究记录/check_prefix_rotation_colours.py) | `c00524f79f2d83a8e2c1ed9b3baadb0e` | `c7334281459c8474360c0168cfeae686494b849cc2f69ea5cf7275444a5e7d1a` |
| [prefix_rotation_colours_receipt.txt](../研究记录/prefix_rotation_colours_receipt.txt) | `35d97dde2064fdaf4b747ba499c9c363` | `1c03f4984927758eb9cde3736587908fe4f38d8bd0e7d4a1c3301f5cc5d8ecb2` |
| [check_prefix_colour_boundary.py](../研究记录/check_prefix_colour_boundary.py) | `7a90dc41751d64ac317e057cd7d4f081` | `f83b0cf06a57f32daca2942f3a9fbb5aea79b60a651fefeff753b05619b1bd3a` |
| [prefix_colour_boundary_receipt.txt](../研究记录/prefix_colour_boundary_receipt.txt) | `9b94354242e72212e0c31dda03379ffc` | `4bfb563a70469d2a7408f7dd5ee728d0633c9636b8b68a0216cd520fda84cbe6` |
| [check_chen_quantitative_thin_overlap.py](../研究记录/check_chen_quantitative_thin_overlap.py) | `a99ee33fc2744fe635f6445c6d1c488e` | `941007dff8d591f7168d9039a57c48d77c8208064f0b745fac6cc04f052917a8` |
| [chen_quantitative_thin_overlap_receipt.txt](../研究记录/chen_quantitative_thin_overlap_receipt.txt) | `f2ff058d324b6c2a1b85f5b4ee88391a` | `66ff203b1044ec4df0230a7f45cd250d9914b6c74b31c18b7aff1f858611a294` |
| [check_thin_window_finite.py](../研究记录/check_thin_window_finite.py) | `e21ee03b8e06a4fc5ceee4956cbe0404` | `e2ab72062f7cf5550200f0ed5ce6e911cfb3fdb8ddc8c516cb13b38819740444` |
| [thin_window_finite_receipt.txt](../研究记录/thin_window_finite_receipt.txt) | `6e7c0d7f49c938f12f32cee1ac1da27c` | `290b08a87b914d10675856ab819b1128ea507e00a30900fab2a8a9b6bd50e36d` |
| [check_resonant_goldbach_crt.py](../研究记录/check_resonant_goldbach_crt.py) | `f5e87b803e410ec3b297ba9ea2017dca` | `8fbf683d3b4f854cdf26b5863e610598290cebfe82731f67f10cf7eb2e38b6a5` |
| [resonant_goldbach_crt_receipt.txt](../研究记录/resonant_goldbach_crt_receipt.txt) | `c9030c5074fa88c363655cf06e67b244` | `2aac601c30e7c53e52a177b082f0e753300810233b316a974ca713337c6aa1fe` |
| [check_chen_harmonic_average_thin_overlap.py](../研究记录/check_chen_harmonic_average_thin_overlap.py) | `041fa2950902f007caf25362cac5538f` | `0f429f352e6845f1f0f12438184216f2855ab8ad241d625cfa939e286163e21d` |
| [chen_harmonic_average_thin_overlap_receipt.txt](../研究记录/chen_harmonic_average_thin_overlap_receipt.txt) | `4414f53d66adf5b4ce102e16a2217dd2` | `529e483f20682978b31996295ad284eb0d1f82bbbb97b03bfed76a6982994c0e` |
| [check_chen_relative_harmonic_window.py](../研究记录/check_chen_relative_harmonic_window.py) | `0bc094b3c8cafbf673163c3c357f4ef7` | `56415988d2721abca6c448fc52ae02efb7b156822ba67813dc1ac1db22415bef` |
| [chen_relative_harmonic_window_receipt.txt](../研究记录/chen_relative_harmonic_window_receipt.txt) | `67df6892fb2ee72f708371ba64488b65` | `05fc426c00597ed0836dfd74b547ef4df538c883164999ee922d4648b3d102b6` |
| [check_goldbach_fixed_residue_power.py](../研究记录/check_goldbach_fixed_residue_power.py) | `e83d3324ffb458d0efdf4a358d1cb192` | `7e68a42685f269c8bd20d525323b2fe4668d46a55a8c2a1e960ba4df418b1e34` |
| [goldbach_fixed_residue_power_receipt.txt](../研究记录/goldbach_fixed_residue_power_receipt.txt) | `4c72f696a472dfd336cb71b53de7e829` | `90bab0951faaf215f9a217f4e6d3f8cdb3fa7c75e23397cc0860c22c35a5f3dd` |
| [check_chen_rank_packing.py](../研究记录/check_chen_rank_packing.py) | `c610365ac1b40fb48d0f1c0b5a4ceb3b` | `31adb399f80ed86faa0719bad97f0a0c7c6a508c4c32bc5e41503c70ee0b971e` |
| [chen_rank_packing_receipt.txt](../研究记录/chen_rank_packing_receipt.txt) | `a3af9d94c583110cd55771335af7f115` | `f521a889a910ea5a86d3e5d272cc1148f77ff141c4cb3f0ce68af479bd32062a` |
| [check_chen_plane_cover.py](../研究记录/check_chen_plane_cover.py) | `2ce6e63a4b7def5b053204c385e150e7` | `bf0711a95580b16cb26231f6d2349ed6ee2474dbe3009a47ea3691e5b79e3f5d` |
| [check_chen_metric_fibres.py](../研究记录/check_chen_metric_fibres.py) | `417a3407417630f81ec9c157d2de274c` | `1fce442034b1391a4672f151b7b4e1370182a1a8ffa203eab1c7d680105b5017` |
| [chen_plane_cover_receipt.txt](../研究记录/chen_plane_cover_receipt.txt) | `81378eedd71fd0edfe34f1c0638c5b80` | `1bff5fda6787d779dadfa4ff0cc6eed6083ff5f451be11225de71db4bbf79ef0` |
| [chen_metric_fibres_receipt.txt](../研究记录/chen_metric_fibres_receipt.txt) | `ae2600da402e07809dc64a493d6f5b35` | `6e72b9535a4e3678e23a1419a6ab99ec3a4748a3e03afa6ed253cb9cc661c843` |
| [check_chen_metric_rational_boundary.py](../研究记录/check_chen_metric_rational_boundary.py) | `5fef6b55369e55fd67f8980e459448ca` | `c019d5f99fd131b976a1964618ea6bd3f3443c915af88b7e8f020aa7f094b250` |
| [chen_metric_rational_boundary_receipt.txt](../研究记录/chen_metric_rational_boundary_receipt.txt) | `5888b26c04a7c4a9a713af42b9d90dc7` | `f83353dfc5199715634fe7ef31032048ae0c5403367a2cecf152f48d58596510` |
| [check_chen_high_arc_zero_density.py](../研究记录/check_chen_high_arc_zero_density.py) | `0d54916052b9228df2046be27c44a51e` | `7447c2fde540d7e1d4ac1cd5d91b8bcfad1706c1b6c61905bbeedf750e14f167` |
| [check_chen_plane_cover_finite_type.py](../研究记录/check_chen_plane_cover_finite_type.py) | `fbfbe07a9c81dd0da8ed2e6b96b9f7d8` | `f5da57604ef8be87e7d128bc9824d364e577ea6ffb9febcdd607cd9019faa94f` |
| [chen_high_arc_zero_density_receipt.txt](../研究记录/chen_high_arc_zero_density_receipt.txt) | `89addb207cfb359f090a98776116575a` | `47372b7ba8eae37cbb58b03a796248e019631e797a3f16a7b9a864580dc22745` |
| [chen_plane_cover_finite_type_receipt.txt](../研究记录/chen_plane_cover_finite_type_receipt.txt) | `25453630aceddcf2bccf68e757f52b0f` | `88f1efff23b9fdf16dd963b9ca0a901ebce35bd23947581eea33d70715df363c` |
| [check_dyadic_high_arc_frontier.py](../研究记录/check_dyadic_high_arc_frontier.py) | `b4b5350af8e05f5bd1795c87f9d041fe` | `de9c9325395f95f886f4167390ac4168deb59715e0c71b56377d76acc8b05e3d` |
| [chen_dyadic_high_arc_frontier_receipt.txt](../研究记录/chen_dyadic_high_arc_frontier_receipt.txt) | `d1aa112598ffd47a0d644c0d19edba62` | `55c4aed019866abcd1027f65e7b563037477156ff9fbfcef7e4747868fb7511b` |
| [check_windowed_bilinear_transfer.py](../研究记录/check_windowed_bilinear_transfer.py) | `8e952ab7266cb5abf89633dabeec45a7` | `22c63ec360ec1d79e3defc542b7e7291487c41c60e44bf9f40ecbd43d09aaecf` |
| [chen_windowed_bilinear_transfer_receipt.txt](../研究记录/chen_windowed_bilinear_transfer_receipt.txt) | `1ff9f0e816959347982a69b068613e95` | `60897ff6b642cd0db5167311d5607d2c2f1b6a3a2180581fd8f0e36e2a463c0f` |
| [check_quarter_log_windows.py](../研究记录/check_quarter_log_windows.py) | `0a4bfd25d391c1100662abca330f3feb` | `660a1130001847a8620f8ca470924564937907f9c0449f114a8a1cfd1a2b66c3` |
| [chen_quarter_log_windows_receipt.txt](../研究记录/chen_quarter_log_windows_receipt.txt) | `e9966c874e01ba95227035c15609458c` | `be7181149258d0bf8b54576069269dfbb2957bdd16620a44b7c48de582a7ac0b` |
| [check_fixed_angle_metric_centres.py](../研究记录/check_fixed_angle_metric_centres.py) | `a55be88505090d2a0aeaec5d9890d473` | `97344dba8a29b15a1ca949110c9c648c67aadfe9c95411465b4d2896304dfc46` |
| [chen_fixed_angle_metric_centres_receipt.txt](../研究记录/chen_fixed_angle_metric_centres_receipt.txt) | `8b8a3be1c2658a82e56341f1948fa20a` | `9b501be2538db6a582e11b276b46f858fd21b99d7787eddfaf399e977ce18fc3` |
| [check_prescribed_arc_crossings.py](check_prescribed_arc_crossings.py) | `40cbac15d12bd39096d844125c7f510f` | `13be5d64626cbfe47ce660b36df29470643287d3bbaa3ebc8e6db1907d3b7744` |
| [prescribed_arc_crossings_receipt.txt](prescribed_arc_crossings_receipt.txt) | `57339f16819372739577c69b06b512f6` | `9accb20fc7d421ac33681e1820c26741100d42951945c2abb017ccec124ea9e1` |
| [check_sieve_proxy_quarter_endpoint.py](../研究记录/check_sieve_proxy_quarter_endpoint.py) | `94c73a504c9d811c8499c62e129dc02f` | `d186cb07ff7564760ec3ed2e25d75f3e79a983278c1bb479e7306053b59ac2e3` |
| [chen_sieve_proxy_quarter_endpoint_receipt.txt](../研究记录/chen_sieve_proxy_quarter_endpoint_receipt.txt) | `e0417d8b7771a08f0b4797c5ccbfdf0e` | `890cf1705ecab9c55aa60277cc1f0cfecccc06eca04e022792e1de723822b3f7` |
| [check_pointwise_sieve_defects.py](check_pointwise_sieve_defects.py) | `5fdd407aca18a91979bc1c306e44c306` | `2c5f65a5d522902620235e36291a044793d412a33158c30966fad0c95c6489b0` |
| [pointwise_sieve_defects_receipt.txt](pointwise_sieve_defects_receipt.txt) | `5ae11fbcb27a9de9f1f9e5f5c313b387` | `86f6c70f422143e4a8db3e84f2edc9bbd9872282cd0e3989c43cd7f01326ff0e` |
| [check_signed_semiprime_reduction.py](check_signed_semiprime_reduction.py) | `27550a3ff2457bd8945dc57e0e7131febb331464952fb60a629ea489debaf769` |
| [chen_signed_semiprime_reduction_receipt.txt](chen_signed_semiprime_reduction_receipt.txt) | `543a6daae1768fa9ce3572a429f88b4e9e1789f9ef6ceb4df22bca543d6f3c75` |
| [check_quartic_prime_sieve.py](check_quartic_prime_sieve.py) | `208ebf10d8108fc1ff12c988ddcdb4f9055dd517cf2203f71ddc96e0c6b57dcb` |
| [chen_quartic_prime_sieve_receipt.txt](chen_quartic_prime_sieve_receipt.txt) | `d5a7d65052ca5357e07192b6e20e4874a13c56f5b4b62ddcdb560ce0df0b14e6` |
| [check_essential_subset_prime_transfer.py](check_essential_subset_prime_transfer.py) | `8ebffa25b1c74e199b64b9dbbb42ecf4edbb83230b899d8fb183d0c304ee8d79` |
| [chen_essential_subset_prime_transfer_receipt.txt](chen_essential_subset_prime_transfer_receipt.txt) | `a744b557e23d6e133f3e569ff5ac23ad9847bc6eca3ed445c783ef9485ad26f6` |
| [check_chen_short_examples.py](check_chen_short_examples.py) | `6ca5ec6408d5ac9f29420aac08e74865d03779a103fddac206c6d8775a758aaf` |
| [chen_short_examples_receipt.txt](chen_short_examples_receipt.txt) | `f16424da67e1c1cc05261da98ead8f64ff984e8dd279a65893b29c38ae5cf195` |
| [check_chen_focused_scope.py](check_chen_focused_scope.py) | `7a00d6e8664b548f5eab35d2abe211d4d4e3c18fb23ce3fe6297689be7e221ef` |
| [chen_focused_scope_receipt.txt](chen_focused_scope_receipt.txt) | `197867bf859a362ff70c527531a960c9dbe39d71aad96aae32e7f9fdd8c4c473` |

For v0.33, run `python -I -B -X utf8 ../研究记录/check_resonant_goldbach_crt.py` and `python -I -B -X utf8 ../研究记录/check_chen_harmonic_average_thin_overlap.py`. The former compares 9,747 exact progression coefficients and tests rational exponent inequalities. The latter verifies the frequency budgets and all 12,000 switched cells. [Analytic proof and scope](../../../研究接手/二读/2026-12-01_中尺度旋转窗的筛法与素数对.md)

For v0.34, run `python -I -B -X utf8 ../研究记录/check_chen_relative_harmonic_window.py`. It replays the relative frequency inequalities and the two auxiliary switching levels on all 12,000 cells. [Scope and independent checks](../../../研究接手/二读/2026-12-01_成对短窗传递与相对陈筛.md)

For v0.35, run `python -I -B -X utf8 ../研究记录/check_goldbach_fixed_residue_power.py`. It verifies the completed divisor sums, fixed-residue CRT identities and Jacobi means used in the positive exceptional-zero model. [Scope and proof](../../../研究接手/二读/2026-12-01_薄带双素数的无条件幂次例外.md)

For v0.36, run `python -I -B -X utf8 ../研究记录/check_chen_rank_packing.py`. It verifies 147,564 denominator residue cases, 55,656 exact divisor cases, real quadratic arc witnesses and the two exponent budgets. [Proof and scope](../../../研究接手/二读/2026-12-01_分母格点与更薄素数窗.md)

For v0.37, run `python -I -B -X utf8 ../研究记录/check_chen_plane_cover.py` and `python -I -B -X utf8 ../研究记录/check_chen_metric_fibres.py`. [Proof and scope](../../../研究接手/二读/2026-12-01_平面覆盖与模纤维素数窗.md)

For v0.37 rational boundary, run `python -I -B -X utf8 ../研究记录/check_chen_metric_rational_boundary.py`. [Proof and scope](../../../研究接手/二读/2026-12-01_平面覆盖与模纤维素数窗.md)

For v0.38, run `python -I -B -X utf8 ../研究记录/check_chen_high_arc_zero_density.py` and `python -I -B -X utf8 ../研究记录/check_chen_plane_cover_finite_type.py`. [Proof and scope](../../../研究接手/二读/2026-12-01_高弧零密度与203千分窗.md)

For v0.39, run `python -I -B -X utf8 ../研究记录/check_dyadic_high_arc_frontier.py`. [Proof and scope](../../../研究接手/二读/2026-12-01_逐层弧高与5比24薄窗.md)

For v0.40, run `python -I -B -X utf8 ../研究记录/check_windowed_bilinear_transfer.py`. [Proof and scope](../../../研究接手/二读/2026-12-01_旋转双线性与四分之一薄窗.md)

For v0.41, run `python -I -B -X utf8 ../研究记录/check_quarter_log_windows.py`. [Proof and scope](../../../研究接手/二读/2026-12-01_四分之一窗的对数余量.md)

For v0.42, run `python -I -B -X utf8 ../研究记录/check_fixed_angle_metric_centres.py`. [Proof and scope](../../../研究接手/二读/2026-12-01_固定角的平移薄带与导子计数.md)

For v0.43, run `python -I -B -X utf8 check_prescribed_arc_crossings.py`. [Proof and scope](../../../研究接手/二读/2026-12-01_指定窗中心的正比例薄带.md)

For v0.44, run `python -I -B -X utf8 ../研究记录/check_sieve_proxy_quarter_endpoint.py`. [Proof and scope](../../../研究接手/二读/2026-12-01_指定中心的四分之一幂渐近.md)

For v0.45, run `python -I -B -X utf8 check_pointwise_sieve_defects.py`. [Proof and scope](../../../研究接手/二读/2026-12-01_逐目标二维筛超四分之一幂.md)

For v0.46, run `python -I -B -X utf8 check_signed_semiprime_reduction.py`. The exact receipt covers the signed first crossing, upper sieve parameters, CRT roots and the fixed-endpoint comparison. [Proof and independent read](../../../研究接手/二读/2026-12-01_平衡半素数的带符号归约.md)

For v0.47, run `python -I -B -X utf8 check_quartic_prime_sieve.py`. The exact receipt covers the folded gate, minimum-prime pairings, ordered quartic weights and the extended width budgets. [Proof and independent read](../../../研究接手/二读/2026-12-02_四真素正代理与更薄双素数.md)

For v0.48, run `python -I -B -X utf8 check_essential_subset_prime_transfer.py`. The exact receipt covers necessary-slot classifications, minimum-prime pairings, actual prime-factor coefficients and width budgets. [Proof and independent read](../../../研究接手/二读/2026-12-02_必要槽与真实素因子余项.md)

For the Chen proof guide, check the two finite obstructions with `python -I -B -X utf8 check_chen_short_examples.py`. See the [guide and technical proof references](../README.md).

The 214-page focused manuscript keeps the original core proof text; run python -I -B -X utf8 check_chen_focused_scope.py. [Scope and independent reads](../研究记录/逐偶陈氏篇幅核算.md)
