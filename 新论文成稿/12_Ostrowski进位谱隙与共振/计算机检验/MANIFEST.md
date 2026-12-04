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

For v0.49, run `python -E -s -B -X utf8 check_chen_both_rosser_budget.py` from the research-record directory. It encloses the two original weights at level \(N^{.499}\) and both switched terms. [Budget script](../研究记录/check_chen_both_rosser_budget.py) · [Output](../研究记录/chen_both_rosser_budget_receipt.txt) · [Proof scope](../研究记录/逐偶陈氏篇幅核算.md#v049-逐偶主证明稿)

The cap-density check runs as `python -I -B -u '研究接手/二读/check_cap_marker_reflection.py'` from the repository root. It verifies the integer vertices and volume ratios for the exact endpoint and large-cap samples. The theorem uses the analytic recurrence proof for all caps and every fixed order. [Script](../../../研究接手/二读/check_cap_marker_reflection.py) · [Independent review](../../../研究接手/二读/2026-12-02_cap标记密度定理冷审.md)

For the converse, run `python -I -B -X utf8 '研究接手/二读/check_sparse_cap_integer_resonance.py'` from the repository root. It checks the integer phase identity, true cylinder labels, separation and the last-cap replacement on an exact quadratic sample. [Script](../../../研究接手/二读/check_sparse_cap_integer_resonance.py) · [Output](../研究记录/sparse_phase_defect_receipt.txt) · [Proof scope](../研究记录/逐偶陈氏篇幅核算.md#v050-反向定理)

For v0.51, run `python -I -B -X utf8 ../研究记录/check_growing_digit_moduli_margins.py`. It checks the Type I period exponents, both full-square applications, 12,000 switched-cell margins, the nested CRT margin and the Fourier shells for 127 moduli. The compiled proof gives the shell bound for every modulus. [Script](../研究记录/check_growing_digit_moduli_margins.py) · [Proof scope and rerun results](../研究记录/逐偶陈氏篇幅核算.md#v051-增长的数字模数)

For v0.52, run `python -I -B -X utf8 '研究接手/二读/zeckendorf_periodic_covariance_certificate.py'` from the repository root. It checks the exact Laurent characteristic polynomials and the periodic covariance constants, and compares full pair histograms on all 55 legal eight-position targets. [Script](../../../研究接手/二读/zeckendorf_periodic_covariance_certificate.py) · [Independent derivation](../../../研究接手/二读/2026-12-02_Zeckendorf近零相位周期协方差.md) · [Proof scope and rerun](../研究记录/逐偶陈氏篇幅核算.md#v052-固定目标的联合局部极限)

For v0.53, run `python -I -B -X utf8 ../研究记录/check_chen_linear_transfer.py`. It checks the congruence compatibility, the exact phase slopes, the square-difference multiplicity, the joined scale identity and the switched-interval endpoints. The previous exact Rosser budget applies at zero phase and was rerun. [Linear transfer replay](../研究记录/check_chen_linear_transfer.py) · [Proof and cold reads](../研究记录/逐偶陈氏篇幅核算.md#v053-真筛权的近零比较)

For v0.54, run `python -I -B -X utf8 "研究接手/二读/check_ostrowski_lattice_resonance.py"` from the workspace root. The exact quadratic-arithmetic replay checks 32,768 one-leg identities, 119 full reflected histograms and three Pell singleton cases. These tests reproduce the discrete identities and examples for Section 14. The Chen sieve inequalities and the limiting Gaussian profile are proved in the TeX. Running `python -E -s -B -X utf8 ../研究记录/check_chen_both_rosser_budget.py` from this directory reproduces the conservative lower coefficient \(0.023852271065\). [Lattice replay](../../../研究接手/二读/check_ostrowski_lattice_resonance.py) · [Proof and cold reads](../研究记录/逐偶陈氏篇幅核算.md#v054-共振格的相对下界)

For v0.57, run `python -I -B -X utf8 "研究接手/二读/check_constant_cap_top_colors.py"` from the workspace root. It checks 81 exact two-domain polynomials, 15 larger top cuts and the Pell covariance identities in \(\mathbb Q(\sqrt2)\). [Proof and scope](../研究记录/逐偶陈氏篇幅核算.md#v057-含顶位联合转移与精确数字方块)

For v0.58, run `python -B -X utf8 "研究接手/二读/check_chen_high_block_peak_characters.py"`. The script imports the existing quadratic-field encoder and checks 41,984 paired upper characters and lower compensation identities, including nonunit coefficients. The relative boundary and true-weight Fourier bounds are in Theorem 102. [Proof and cold read](../研究记录/逐偶陈氏篇幅核算.md#v058-上段数字和逐点比较)

For v0.59, run `python -I -B -X utf8 "研究接手/二读/check_pell_quarter_windows.py"`. It checks the Pell prefix moments, the exact bridge variance and the auxiliary-scale exponent budget. Theorem 103 uses the audited subpower portion of the arithmetic module. [Proof and replay scope](../研究记录/逐偶陈氏篇幅核算.md#v059-pell-原生薄弧的四分之一尺度)

For v0.60, run `python -B -X utf8 "研究接手/二读/check_even_tail_renormalization.py"`. It checks both carry orientations, 102 complete target cases and 1,743 candidate pairs, together with four large-depth examples and the exact Perron mean in period \([2,4]\). The fixed-power sieve budget and the logarithmic windows are analytic comparisons in Corollaries 104–105. [Proof and scope](../研究记录/逐偶陈氏篇幅核算.md#v060-固定幂-pell-与双端尾部缩尺)

For v0.55, run `python -I -B -X utf8 check_chen_top_block_recurrence.py` from this directory. It compares the upper-block generating recurrence to explicit integer expansions and checks the reflected high-word interval partition. Run `python -I -B -X utf8 "研究接手/二读/check_pell_native_color_shift.py"` from the workspace root for the Pell shifts and full candidate lists. The analytic bounds for the top-block tails and the weighted local inversion are in Section 15. [Top-block checker](check_chen_top_block_recurrence.py) · [Pell checker](../../../研究接手/二读/check_pell_native_color_shift.py) · [Proof and cold reads](../研究记录/逐偶陈氏篇幅核算.md#v055-平方根对数指数与原生移心)

For v0.56, run `python -I -B -X utf8 "研究接手/二读/check_alternating_cap_two_centers.py"` from the workspace root. It checks the alternating-cap cylinder endpoints and words, including seven depth anchors and three complete reflected examples. The shifted window and reciprocal-modulus estimates are analytic proofs in Sections 16 and 17. [Two-center checker](../../../研究接手/二读/check_alternating_cap_two_centers.py) · [Proof and cold reads](../研究记录/逐偶陈氏篇幅核算.md#v056-极薄移心窗与模平均)

For v0.61–v0.62, run the following commands from the workspace root. The exact checks cover the fixed-power angular budget, two actual same-colour centres, forward and inverse digit maps, congruences and the full-arc modulo-four obstruction. Analytic weighted estimates appear in the TeX. [Proof and arithmetic scope](../研究记录/逐偶陈氏篇幅核算.md#v062-任意锁词的逐点极限)

    python -I -B -X utf8 研究接手/二读/check_periodic_power_arc_windows.py
    python -B -X utf8 研究接手/二读/check_periodic_finer_subarcs.py
    python -B -X utf8 研究接手/二读/check_arbitrary_word_pointwise.py
    python -B -X utf8 研究接手/二读/check_tail_digit_support.py

Verified SHA-256 of the paired proof editions

| Proof stem | TeX | PDF |
| --- | --- | --- |
| chen_exact_rosser_proof_v0.61 | `0cad5820c760edb061967d05f6eff8e053009d7ec44801f15e78d13f467558da` | `4095efec1ef17eaf2334df45365ae899406399c504c567df985865f4298a6cff` |
| chen_exact_rosser_proof_v0.62 | `8edd41674d2ede3c6d120193e602443932a70a6085fc079aa450cc07113a5481` | `87b947c99ad6a0063e152dfb7f91b47e78fea3b6401b429226ecee90fc3ffc87` |

Run `python -I -B -X utf8 研究接手/二读/check_relative_type_one_arc.py` from the workspace root for v0.63. It verifies eight exact exponent margins, 49,076 angular paired shifts and 180,951 truncated two-leg phase identities. The weighted Haar, short-return and mean discrepancy estimates are analytic. [Proof and replay](../研究记录/逐偶陈氏篇幅核算.md#v063-薄弧上的相对-type-i)

| Proof stem | TeX SHA-256 | PDF SHA-256 |
| --- | --- | --- |
| chen_exact_rosser_proof_v0.63 | 2889d83535e0a7c35db37aa67f8ecb97b5b10d736c368d559c6a549c3caf9fad | 58b6a0bacdee8e8eb40d7a66b99aea573e732226712725647dc331250e4dfd77 |

Run **v0.64** from the workspace root with `python -I -B -X utf8 研究接手/二读/check_conditioned_unit_square.py` and `python -I -B -X utf8 研究接手/二读/check_conditioned_high_windows.py`. The replay checks exact support exponents including the short switch and the top strip of the former nested range, 2,856 physical CRT rows, and 5,712 early low-phase slopes. The second script covers 12 scale families and 4,536 high-window computations, including 756 opposing labels. The relative Haar and masked decay bounds are proved in the TeX. [Replay and theorem locations](../研究记录/逐偶陈氏篇幅核算.md#v064-长周期相对筛与单位满平方)

| Proof stem | TeX SHA-256 | PDF SHA-256 |
| --- | --- | --- |
| chen_exact_rosser_proof_v0.64 | 1713886b2ff10c10ba0381ba22015a677b2d11c962091da170acc42ee19ee9c7 | 8a5503d36c9ef3a212b087f766e2180edc70a3b8cf5912d5f91adc023f58258d |

For v0.65 run `python -I -B -X utf8 研究接手/二读/check_conditioned_nested_high.py` and `python -I -B -X utf8 研究接手/二读/check_chen_relative_low_nested.py` from the workspace root. The first checks genuine Rosser exponents and 2,202 physical six-coordinate slopes. The second checks 20 exact margins and 15,279 compatible or incompatible unit CRT pairs. The bounded phase estimates and the Gaussian inversion are analytic. [Proof and replay locations](../研究记录/逐偶陈氏篇幅核算.md#v065-固定幂弧上的指定精确数字点)

| Proof stem | TeX SHA-256 | PDF SHA-256 |
| --- | --- | --- |
| chen_exact_rosser_proof_v0.65 | 46932f44a388a16371e6c3b0bcf4a30e51ab805e1a982e21b238a9a866b0b490 | 948aa9c264ca651c8e933bbfa57cae2d498a5d6f383cccbbcc668c4438090075 |

For v0.66 run `python -I -B -X utf8 研究接手/二读/check_parity_free_relative_phase.py` and `python -I -B -X utf8 研究接手/二读/check_coprime_period_tail.py` from the workspace root. The first checks 30,865 affine two-word charts, 5,000 zero-branch borrow identities and 3,928 physical CRT slopes. The second checks 4,636 reflected pieces and 46,360 physical residue tests, including odd reduced targets. The density clipping and the relative Gaussian comparison are analytic. [Theorems and replay scope](../研究记录/逐偶陈氏篇幅核算.md#v066-互素帽密度下的固定幂逐点)

| Proof stem | TeX SHA-256 | PDF SHA-256 |
| --- | --- | --- |
| chen_exact_rosser_proof_v0.66 | f75d8ae59cf8f5b22197555fbbd3bd734db0c44301529460b5602700d8e6de21 | d1a1b5706396a12485ee81f6bc855311169befe20495d1a7bc8c59a4c8ab9355 |

### v0.67 finite-tail lattice and actual CRT

Run these standard-library replays from this directory.

    python -I -B -X utf8 check_moving_tail_gcd_far.py
    python -I -B -X utf8 check_moving_g_digit_colours.py
    python -I -B -X utf8 check_last_cap_true_colour.py

The bundled helper files are the earlier replays for tail parametrization, the nested congruence, and exact quadratic geometry. The checks cover finite floor labels, relative cutoffs, CRT, angle scaling, terminal defects, and the residue identity. Analytic dispersion and signed sieve positivity are proved in the manuscript. [Replay and file hashes](moving_tail_certificate_receipt.txt)

| Proof | TeX SHA-256 | PDF SHA-256 |
| --- | --- | --- |
| chen_exact_rosser_proof_v0.67 | fe48ad30c7e55da0c23005ee8078f321ba3526294adf0dc6e477abce2e6d1bb9 | 07f751712837ade1f1d8a77e1f0acc030b2180d9e34a727e0080d2ac03fc07bd |

### v0.68 later Haar cutoff and physical high-word sectors

Run these commands in this directory. They reuse the v0.67 tail-geometry and nested support scripts already here.

    python -I -B -X utf8 check_delayed_terminal_haar.py
    python -I -B -X utf8 check_physical_top_word_sectors.py

The first verifies 126 strict margin endpoints and a finite late-marker case. The second checks exact residues, physical interval decomposition, and the prime and switched CRT. The proofs of the asymptotic bounds are in the paper.

| Proof | TeX SHA-256 | PDF SHA-256 |
| --- | --- | --- |
| chen_exact_rosser_proof_v0.68 | 59f33e153a4235d25c8ff68554b0a000b624a39fe260f56a4796a278734dc486 | 1651d9a62f161cdb286bdef5efb2441f37bffb2a32d3c84abf5ac59cc6713c00 |

### v0.69 middle cap colour laws

Run both scripts here with the tail geometry already included in v0.67.

    python -I -B -X utf8 check_single_middle_cap_colour.py
    python -I -B -X utf8 check_separated_middle_cap_colours.py

They verify the exact two-row identity, area law, and first nonzero carrier at one and two intermediate exceptions. The asymptotic comparison for the true weights is in Theorems 142–144.

| Proof | TeX SHA-256 | PDF SHA-256 |
| --- | --- | --- |
| chen_exact_rosser_proof_v0.69 | 784fb766241977d0e9f7e8d86cc4978de6e452711f430ea4b0a82549747c6b46 | ea1597dbae3d800910afb771c083bd12c4c39622d5ad90e4093a7e20a65acb47 |

## 自适应中段异常分组

定理 145 的有限回归核对组内和组间载频以及删位矩预算。筛权的相对渐近由解析证明给出。

~~~powershell
python -I -B -X utf8 check_adaptive_middle_cap_groups.py
~~~

| 文件 | SHA-256 |
| --- | --- |
| [chen_exact_rosser_proof_v0.70.tex](../研究记录/chen_exact_rosser_proof_v0.70.tex) | 5e968304ca7c89f70e3e6efa22bc432627f468681935f83b54002dcca9b8fa86 |
| [chen_exact_rosser_proof_v0.70.pdf](../研究记录/chen_exact_rosser_proof_v0.70.pdf) | dfa384ae94b55335709ad5590a8917ba20ab2916553a4e7c8b8058c924ca5e0c |
| [check_adaptive_middle_cap_groups.py](check_adaptive_middle_cap_groups.py) | f5700c61c0db66ca4a30edeb7ff281e54d5ba87a54c90ba47bb0ac497c1b7af7 |
| [adaptive_middle_cap_groups_receipt.txt](adaptive_middle_cap_groups_receipt.txt) | da2a711dfde57bb1000bc9f6f3175a0a6583d7e19de722ae2145b4ba4a152b84 |

## 异常颜色的 Fourier 混合

脚本以精确二次域面积核对柱面律和五站近共振。密度一的频率损失和真筛传递由解析证明给出。

~~~powershell
python -I -B -X utf8 check_colour_fourier_mixing.py
~~~

| 文件 | SHA-256 |
| --- | --- |
| [chen_exact_rosser_proof_v0.71.tex](../研究记录/chen_exact_rosser_proof_v0.71.tex) | 8f550fd471ef744f62f25f589294df174137c57876a3b71cc7deb6e9ad59e267 |
| [chen_exact_rosser_proof_v0.71.pdf](../研究记录/chen_exact_rosser_proof_v0.71.pdf) | c58d48ab0e243567026ea4dde4e92b20bce129f64f11c642d78e3d062354fcc2 |
| [check_colour_fourier_mixing.py](check_colour_fourier_mixing.py) | c022ff43201b59b80fce59a3dfbd3b7e87d87b2eb377195ba0bcdc6eb3a8f8b5 |
| [colour_fourier_mixing_receipt.txt](colour_fourier_mixing_receipt.txt) | cfef7e8722dacec59dec32e670374ff653b788b0326e814ed691941dca0fcf66 |

## 相邻双帽联合颜色

脚本在共享环面重算连续子柱、形式中心和有限同步反例。第三个脚本是同目录的联合多边形依赖，沿用已有单站几何和分隔卷积。

~~~powershell
python -I -B -X utf8 check_adjacent_pair_colour_mixing.py
~~~

| 文件 | SHA-256 |
| --- | --- |
| [chen_exact_rosser_proof_v0.72.tex](../研究记录/chen_exact_rosser_proof_v0.72.tex) | aa2888b1016ab120f452c21ea6161a0de2ffd72d73c659d92a3189b0c2f5e786 |
| [chen_exact_rosser_proof_v0.72.pdf](../研究记录/chen_exact_rosser_proof_v0.72.pdf) | a79999d3f765acf7d1ff35e15b5530000bec6ff8cc48d27fa89f3fe4d6f0aae7 |
| [check_adjacent_pair_colour_mixing.py](check_adjacent_pair_colour_mixing.py) | 91d458c31f1e66ed42502b273a3123bccdd7bc49ec0130754d9de24b1cee77db |
| [adjacent_pair_colour_mixing_receipt.txt](adjacent_pair_colour_mixing_receipt.txt) | d42766c6433f4e5275dd33d485f19dac529618b1cb2d6a039a0b44b8a93e0997 |
| [check_adjacent_middle_cap_joint_colour.py](check_adjacent_middle_cap_joint_colour.py) | 5dc5c36eb6599f9342e01e5de38122a7edb4675186af01af8e1a2d68a16f8a5f |

## 真三帽与定长组有限测试

精确核对三站叠片、深柱分支、复合模字符和同步偶目标。两个依赖脚本与测试同目录。真筛迁移的量词由证明检查。

~~~powershell
python -I -B -X utf8 check_consecutive_exception_triple.py
~~~

| 文件 | SHA-256 |
| --- | --- |
| [chen_exact_rosser_proof_v0.73.tex](../研究记录/chen_exact_rosser_proof_v0.73.tex) | 1d5509459750eb028b8ac70c07d8f043bcf7217bd9f3f212dd48de6f8d752e12 |
| [chen_exact_rosser_proof_v0.73.pdf](../研究记录/chen_exact_rosser_proof_v0.73.pdf) | a4bbfd59f7802ac6858a94b1a1cf3bcf8fb584b249cc56c5ea7cca3f83f8089c |
| [check_consecutive_exception_triple.py](check_consecutive_exception_triple.py) | da989f2006cd443b66f6ef0dd798e5ee0d8f58a96a21c745fd8f5af56d7140ca |
| [consecutive_exception_triple_receipt.txt](consecutive_exception_triple_receipt.txt) | 93e401722434feb8a506516ed62446c46fa97afbf3f3d8c02dfd5c1bdd6b3cf0 |
| [check_single_middle_cap_colour.py](check_single_middle_cap_colour.py) | b6af029470bc140c3c5ccaf82f4c389c817424483b7bfd1dc196c89b70c339ad |
| [check_adjacent_middle_cap_joint_colour.py](check_adjacent_middle_cap_joint_colour.py) | 5dc5c36eb6599f9342e01e5de38122a7edb4675186af01af8e1a2d68a16f8a5f |

## 任意跨度组的末端谱隙

整数进位复算和矩形网格顶点证明有限形状的全部反射中心。一般有界帽、真筛窗和跨度的结论见解析证明。

~~~powershell
python -I -B -X utf8 check_growing_terminal_colour_groups.py
~~~

| 文件 | SHA-256 |
| --- | --- |
| [chen_exact_rosser_proof_v0.74.tex](../研究记录/chen_exact_rosser_proof_v0.74.tex) | d01660806b1ccce219ca98f34071478748d9fabe3aabd5466f200793b2f4583d |
| [chen_exact_rosser_proof_v0.74.pdf](../研究记录/chen_exact_rosser_proof_v0.74.pdf) | 796a6099ae7317cd7ddb39c631779c04d8a52f1189373bab06297fbbce621ba3 |
| [check_growing_terminal_colour_groups.py](check_growing_terminal_colour_groups.py) | f65f38157fc6a2590723ac52a0dc675ef6e652e999bab91571d77e7c8398586c |
| [growing_terminal_colour_groups_receipt.txt](growing_terminal_colour_groups_receipt.txt) | 7b5217e1f4c2e231d86eb24b2f70758b6f2ee4921efcdbe1acb765b7b0c6b83f |

## 末三帽分类与前驱距离

复算使用实际整数跳色、分段仿射的全部候选反射最小点和二次域偶目标。通用阈值与原真筛由解析定理给出。

~~~powershell
python -I -B -X utf8 chen_terminal_word_colour_classification_check.py
~~~

| 文件 | SHA-256 |
| --- | --- |
| [chen_exact_rosser_proof_v0.75.tex](../研究记录/chen_exact_rosser_proof_v0.75.tex) | 1e355b2772f97248eb7d2f3c310715ccfc2493ac73f18bdeb62b03b11f2ec56c |
| [chen_exact_rosser_proof_v0.75.pdf](../研究记录/chen_exact_rosser_proof_v0.75.pdf) | ecdca87f7116bb0e45cfcb14dfafe646ebef4dbb34c47e8636fd9f4597906825 |
| [chen_terminal_word_colour_classification_check.py](chen_terminal_word_colour_classification_check.py) | 269f94759f06cc4ebec8e53a419217207669498d38452257616716c2fc0fc61a |
| [chen_terminal_word_colour_classification_receipt.txt](chen_terminal_word_colour_classification_receipt.txt) | 278a3a803855d6fe387a3847ff339f6de2757a81f662c3e5edba5d1f15a238aa |
| [check_growing_terminal_colour_groups.py](check_growing_terminal_colour_groups.py) | f65f38157fc6a2590723ac52a0dc675ef6e652e999bab91571d77e7c8398586c |
| [check_single_middle_cap_colour.py](check_single_middle_cap_colour.py) | b6af029470bc140c3c5ccaf82f4c389c817424483b7bfd1dc196c89b70c339ad |
| [check_consecutive_exception_triple.py](check_consecutive_exception_triple.py) | da989f2006cd443b66f6ef0dd798e5ee0d8f58a96a21c745fd8f5af56d7140ca |
| [check_adjacent_middle_cap_joint_colour.py](check_adjacent_middle_cap_joint_colour.py) | 5dc5c36eb6599f9342e01e5de38122a7edb4675186af01af8e1a2d68a16f8a5f |

## v0.76 · Effective orders and complementary subgroups

Run from this directory with Python's isolated mode.

~~~powershell
python -I -B -X utf8 chen_composite_conductor_colour_check.py
~~~

The replay uses the frozen terminal-word, single-cap and three-cap checks in this directory. It enumerates integer bottom cuts and exact reflected areas. It also checks 35 modulo-six character restrictions and 36 unique color sums. The infinite-span geometric bound and its true-sieve comparison are in the proof. See Proposition 162, Theorem 163 and Corollaries 164–165 on pages 285–289, and the even-target construction on page 290.

| File | SHA-256 |
| --- | --- |
| [Composite check](chen_composite_conductor_colour_check.py) | `4d754d437527a707bc5e3d523cad5f92a5b231ae02db420e2cea65fbd00beccd` |
| [Receipt](chen_composite_conductor_colour_receipt.txt) | `054cdae0a2578f7d2bd622d87cbd8f2f5dfc270c7978cead9c6fa14887db072b` |
| [v0.76 TeX](../研究记录/chen_exact_rosser_proof_v0.76.tex) | `1b0b36e62d741ac3ce6376a7412b79702ac526312db208e812acac8e08bf31d9` |
| [v0.76 PDF, 293 pages](../研究记录/chen_exact_rosser_proof_v0.76.pdf) | `4ab568301ad22fed12c96340b4319c994b5aff129755fe10b94c01bac3cbefa1` |

## v0.77 · Frequency mixing and growing physical progressions

Run from this directory. The first replay enumerates all changes of slope in the one-sided interval loss for the four terminal caps. The second checks the joined CRT periods, Haar and angular exponent margins, physical-progression fibres, and central digit lattices. The infinite group and arithmetic conclusions are proved in the text, at pages 291–296.

~~~powershell
python -I -B -X utf8 check_growing_colour_frequency.py
python -I -B -X utf8 chen_polylog_physical_class_check.py
~~~

| File | SHA-256 |
| --- | --- |
| [check_growing_colour_frequency.py](check_growing_colour_frequency.py) | `b6ace4d62052467d5e9b080b53f9ec60965a64d5bbf79ee4a9bc98484dddebf2` |
| [growing_colour_frequency_receipt.txt](growing_colour_frequency_receipt.txt) | `cdedf08a5a5298a282f69533c89e5b4865f8c763c03bcdbd3c8642db96e4e57e` |
| [chen_polylog_physical_class_check.py](chen_polylog_physical_class_check.py) | `c1ca1e322952a493ee7ba47af5079291c420ed6bb7f568cbdae5b8e2174adebd` |
| [chen_polylog_physical_class_receipt.txt](chen_polylog_physical_class_receipt.txt) | `90f4c811f30ee97f966a17ab8828a79137a38c43feb376d861fb1cd101e93d5a` |
| [chen_exact_rosser_proof_v0.77.tex](../研究记录/chen_exact_rosser_proof_v0.77.tex) | `d659926160f437b3e20eec1d4fbd0ab05e381617f70f5363765893d257dba93b` |
| [chen_exact_rosser_proof_v0.77.pdf](../研究记录/chen_exact_rosser_proof_v0.77.pdf) | `dcaffc712e6cc73d23dcd5b51ab05eee72aeb2e6b777cf9a791545be9732dc06` |

## v0.78 · Power-size physical progressions and the critical colour law

Run from this directory. The first replay checks the rank-tagged CRT, true third-factor boundary counts and the exponent budgets. The second checks exact small-modulus Haar colour masses and the critical-scale heat profile in two bounded-span arrays.

~~~powershell
python -I -B -X utf8 chen_prime_averaged_physical_class_check.py
python -I -B -X utf8 chen_critical_colour_heat_check.py
~~~

| File | SHA-256 |
| --- | --- |
| [chen_prime_averaged_physical_class_check.py](chen_prime_averaged_physical_class_check.py) | `444cbe35b20d4899f0c5f35a62baa53cd7e817d46bc1b26d660354126dbd6caa` |
| [chen_prime_averaged_physical_class_receipt.txt](chen_prime_averaged_physical_class_receipt.txt) | `e3862e70d1999b4df0cd9599345285b64a48717c502ac64c33093d27686c52d8` |
| [chen_critical_colour_heat_check.py](chen_critical_colour_heat_check.py) | `d7d573578538e8625be6c5fd5c66abd4a0d5b54dfb3db79bf1ebd8ffa7870b64` |
| [chen_critical_colour_heat_receipt.txt](chen_critical_colour_heat_receipt.txt) | `5d341b6819af141bf0a09e11d61fc4e163d6e6f7524782e39cddd2cdd5d11775` |
| [chen_exact_rosser_proof_v0.78.tex](../研究记录/chen_exact_rosser_proof_v0.78.tex) | `e9a3d22a833a78262b1ad73902986fa32abac6239ae01dfefd85345426966e80` |
| [chen_exact_rosser_proof_v0.78.pdf](../研究记录/chen_exact_rosser_proof_v0.78.pdf) | `8a6114a4279c29664476bed2ca9ef50595aa56717301a37a68117b8df42e6461` |

## v0.79 · Growing intrinsic colours and the true heat profile

Run from this directory. Both checks reuse the exact rectangle overlay from the previous critical-heat replay. The first tests the two group types and 48 synchronized even-target coordinates in quadratic number fields. The second independently checks four Bernoulli masses and 12 seven-one overlays at the associated centres and their adjacent integers. These are finite replays of the geometric inputs to the transfer theorem.

~~~powershell
python -I -B -X utf8 check_growing_intrinsic_colour_transfer.py
python -I -B -X utf8 chen_growing_intrinsic_overlay_check.py
~~~

| File | SHA-256 |
| --- | --- |
| [check_growing_intrinsic_colour_transfer.py](check_growing_intrinsic_colour_transfer.py) | `d64ad39e0ebd3feef94edd89632302bf80ae26b8e36a37a6bef7520066217b6d` |
| [growing_intrinsic_colour_transfer_receipt.txt](growing_intrinsic_colour_transfer_receipt.txt) | `bcd94b3140dc3bbe151df94d575772760c4d0182b1e8bf1a95a62ce19a169b9e` |
| [chen_growing_intrinsic_overlay_check.py](chen_growing_intrinsic_overlay_check.py) | `ba4dd3ccd6fa4fbab80a47967ee5079cdd28081f966a7bed610d22c1a77a45e3` |
| [chen_growing_intrinsic_overlay_receipt.txt](chen_growing_intrinsic_overlay_receipt.txt) | `2b57e865e25e27efd2afa2c5f6e4b7616af3a38cdb541e9eeccf9c920f437aca` |
| [chen_exact_rosser_proof_v0.79.tex](../研究记录/chen_exact_rosser_proof_v0.79.tex) | `2a5a2a6f131e42cc09181ab5c9682faa2725a327f993af0464b12ba9986bbbb5` |
| [chen_exact_rosser_proof_v0.79.pdf](../研究记录/chen_exact_rosser_proof_v0.79.pdf) | `ad3915f3f2edd445dfd25fe23124635372ac33f04bbb74cb34fe8555f1041b6e` |

## v0.80 · Two-scale reflection and arithmetic diagonal concentration

Run from this directory. The first tool verifies the complete reflection transfer and locked-word parity data, with a variance-scale replay. The second checks the complementary target recurrences, Haar overlaps, and the exact reverse-phase growth bound.

~~~powershell
python -I -B -X utf8 check_large_cap_reflected_llt.py
python -I -B -X utf8 check_growing_cap_complement_obstruction.py
python -I -B -X utf8 check_growing_cap_physical_haar_addendum.py
~~~

| File | SHA-256 |
| --- | --- |
| [check_large_cap_reflected_llt.py](check_large_cap_reflected_llt.py) | `387aa0c6f3ae75048d16e0051efdf919a75150d4288b2378f976cd3eeac29682` |
| [large_cap_reflected_llt_receipt.txt](large_cap_reflected_llt_receipt.txt) | `c8bee79e822a3d0e885cb8d2cd0681f21ff8f9e0f148dd9cfc2318935450c3bf` |
| [check_growing_cap_complement_obstruction.py](check_growing_cap_complement_obstruction.py) | `10ad82c7df72b09181efead22d971e0b8ed76ee13565a23f65dba35103d1e6e9` |
| [growing_cap_complement_obstruction_receipt.txt](growing_cap_complement_obstruction_receipt.txt) | `dc663be400232258c7cdb51e03129793610697354ceff9b800a4c7fd05c8ba7a` |
| [check_growing_cap_physical_haar_addendum.py](check_growing_cap_physical_haar_addendum.py) | `3d7eb54a27f8b4bbf55a9bf91e69fe60767a643d8fabf5eb75244c24e3708847` |
| [growing_cap_physical_haar_addendum_receipt.txt](growing_cap_physical_haar_addendum_receipt.txt) | `12916a19dfa506141ce7c4c9a81b8a1bc9576bba626b7a6a16208bec5d0122d7` |
| [chen_exact_rosser_proof_v0.80.tex](../研究记录/chen_exact_rosser_proof_v0.80.tex) | `beebe64800878690031f9b83fc82bbe130206d3c53f06e4c6ca92d25eeeeae5c` |
| [chen_exact_rosser_proof_v0.80.pdf](../研究记录/chen_exact_rosser_proof_v0.80.pdf) | `3fb0bba8ce82d3272600aee5141f971dd47589cab42523bd13a3a9d084e75a73` |

## v0.81 · 大常帽真筛四分之一窗与近峰

在本目录运行。第一项使用本目录的 `check_large_cap_reflected_llt.py` 作贪婪字参照，比对 6,012 个锁词与端块。第二项独立复算 4,336 条端块等式、36 次真实锁弧交叠及 11,932 个物理奇偶样本。原筛权的角频比较、相对质量和逐点近峰的证明见第 323 至 328 页。

~~~powershell
python -I -B -X utf8 chen_v081_end_block_replay.py
python -I -B -X utf8 check_chen_v081_large_cap_true_near.py
~~~

| File | SHA-256 |
| --- | --- |
| [chen_v081_end_block_replay.py](chen_v081_end_block_replay.py) | `b839f1a3ffe5053215c682aa50affe28c3b134ffa6f3f413464c38d117d11efe` |
| [check_chen_v081_large_cap_true_near.py](check_chen_v081_large_cap_true_near.py) | `546e52e215d625749c13427010065a3f2ab755a0b6dc225eff2eb735a44ce987` |
| [chen_v081_large_cap_true_near_receipt.txt](chen_v081_large_cap_true_near_receipt.txt) | `ba5965884ddf21e02a49e9443bcf16ccaead3351d889f68830d9af7b1d9b40a0` |
| [chen_exact_rosser_proof_v0.81.tex](../研究记录/chen_exact_rosser_proof_v0.81.tex) | `cb27ba1943ee07eea15096f98edc268b3061fc45893430cad15d2c6f8bdb61ec` |
| [chen_exact_rosser_proof_v0.81.pdf](../研究记录/chen_exact_rosser_proof_v0.81.pdf) | `5a31ba85f2c0a81294e3eb665c118e2f5f44c22a510c6fbef059d58f4b4a9387` |

## v0.82 · Dual-scale tail bounds and pointwise Chen inversion

Run these commands from this directory. The last script imports the reflected-cylinder helpers from the second script.

~~~powershell
python -I -B -X utf8 check_chen_v082_large_cap_far_transfer.py
python -I -B -X utf8 check_chen_v082_large_cap_twisted_haar.py
python -I -B -X utf8 check_chen_v082_large_cap_all_orders.py
~~~

The first replay checks 61,508 physical column gaps and 110 nested CRT rows. The second checks 84,936 reflected cylinder pairs, 5,080 rational twists, 756 compensated cube vertices and 21,234 seam phases. The third checks 324 paired outgoing product cylinders and 13,608 exact reflected cube vertices. These finite tests accompany the proofs of Proposition 183, Theorem 190 and Corollary 191 in the 345-page volume.

| File | SHA-256 |
| --- | --- |
| [check_chen_v082_large_cap_far_transfer.py](check_chen_v082_large_cap_far_transfer.py) | `082911dba54893947716ebeb4e4bc2c44cbdcbd1872b593d00ce9dbdc9bc3565` |
| [check_chen_v082_large_cap_twisted_haar.py](check_chen_v082_large_cap_twisted_haar.py) | `9a71ace4aa1b789348a86a3d00c4cc45ef8ba5e2b1f1cad3fb887cc6c8488b97` |
| [check_chen_v082_large_cap_all_orders.py](check_chen_v082_large_cap_all_orders.py) | `02c8b0a29777911933a9cd42bffe84f0b55d2b84116996d56d7d4c5cc219eaef` |
| [chen_v082_large_cap_far_transfer_receipt.txt](chen_v082_large_cap_far_transfer_receipt.txt) | `9d7002a47572a4170cd78c745a5c7444ed4273c2fac7461c86ea433588148d02` |
| [chen_exact_rosser_proof_v0.82.tex](../研究记录/chen_exact_rosser_proof_v0.82.tex) | `116c4ae7fd28546089419fcab40557cdd26f48e0365c7305ea08f4c6c8a7d680` |
| [chen_exact_rosser_proof_v0.82.pdf](../研究记录/chen_exact_rosser_proof_v0.82.pdf) | `eef30a30e29cdc4747aada0466f7dd1c18bb1185506fd952f9193fb7165a5699` |

## v0.83 · Varying caps, wrapped local limits and Chen weights

Run these from this directory under isolated Python.

~~~powershell
python -I -B -X utf8 check_chen_v083_varying_large_cap_haar.py
python -I -B -X utf8 check_chen_v083_mixed_cap_wrapped_llt.py
python -I -B -X utf8 check_chen_v083_adjacent_large_cap_true_sieve.py
~~~

The replays cover 27,656 Haar intersections and 3,348 unequal-cap cube vertices, 105 full reflected-path distributions and 23,814 exact Gaussian square completions, and 56,705 integer samples with 20 retained frequency unions. The third script also fixes a physical residue and an angular sheet with two different digit colours. The analytic arguments for the Haar estimate, the wrapped limit and its transfer appear in Theorem 192, Corollary 195 and Theorem 196 of the attached volume.

| File | SHA-256 |
| --- | --- |
| [check_chen_v083_varying_large_cap_haar.py](check_chen_v083_varying_large_cap_haar.py) | `54698016e88fe79cc4d3838e29ec42b089d0969dba495bf8e3b00e6d9e0ab075` |
| [check_chen_v083_mixed_cap_wrapped_llt.py](check_chen_v083_mixed_cap_wrapped_llt.py) | `5562a6af32841ab5db00434ddc856cc61bbc9550813d6ecfe2eb328f222eb46a` |
| [check_chen_v083_adjacent_large_cap_true_sieve.py](check_chen_v083_adjacent_large_cap_true_sieve.py) | `4dca0afc1c23fede0d8a033ebff905fe44d848414b1dd5616781f8c687ba70b8` |
| [chen_v083_adjacent_large_cap_true_sieve_receipt.txt](chen_v083_adjacent_large_cap_true_sieve_receipt.txt) | `4790c56459a4e4383aae7c5a572b8664fbf86a8fa71329b79ca933c4afc31c6d` |
| [chen_exact_rosser_proof_v0.83.tex](../研究记录/chen_exact_rosser_proof_v0.83.tex) | `37387617bbaff51d9a70bba47e7577148563fd366baf1beacbeccde082ccc369` |
| [chen_exact_rosser_proof_v0.83.pdf](../研究记录/chen_exact_rosser_proof_v0.83.pdf) | `72c6e8055a5fa95ef213033862164b3d8ddfa6e4f5c0599cda60f0df858410a7` |

## v0.84 · Conditional lattices and a fixed unbounded numeration

Run from this directory.

~~~powershell
python -I -B -X utf8 check_chen_v084_multicap_conditional_lattice.py
python -I -B -X utf8 check_chen_v084_multicap_cutoff.py
python -I -B -X utf8 check_chen_v084_fixed_unbounded_sieve.py
~~~

The first script checks 132 unimodular decompositions, 1,980 Gaussian identities, and 792 sampled targets in ranks 2 through 7. The second checks 7,324 exact frequency predicates, 60,684 reflected pairs and 1,001 two-phase sweep cases. The third checks 6,642 convergent bounds, 32,545 shifted denominator identities and nine locked floor pairs. These tests accompany the analytic arguments at pages 357, 361 and 366–370 of the 373-page volume.

| File | SHA-256 |
| --- | --- |
| [check_chen_v084_multicap_conditional_lattice.py](check_chen_v084_multicap_conditional_lattice.py) | `dc46f3ead5a5ce0f13b21285960872d092ed4b079fe5d1e3d9bfcb84217872d7` |
| [check_chen_v084_multicap_cutoff.py](check_chen_v084_multicap_cutoff.py) | `ac346a6040d3d6de73debc86690eca441894a348b3f9776aec40fdcf284b9f4c` |
| [check_chen_v084_fixed_unbounded_sieve.py](check_chen_v084_fixed_unbounded_sieve.py) | `1baffbcdcdd83e264b556af47866cfb81fdc483b117902d1bfd687a4338dcde6` |
| [chen_v084_fixed_unbounded_sieve_receipt.txt](chen_v084_fixed_unbounded_sieve_receipt.txt) | `a246cedcb711891c7f1d30083bb7df8a0f28ee1fd9af29aef202d8a1b1c1f9d7` |
| [chen_exact_rosser_proof_v0.84.tex](../研究记录/chen_exact_rosser_proof_v0.84.tex) | `c2c16b7a2bf06b60a77fb1e3a1963b70b1248316486e76c9bb896587a5a0351b` |
| [chen_exact_rosser_proof_v0.84.pdf](../研究记录/chen_exact_rosser_proof_v0.84.pdf) | `278133052427eb9a2edce0edcb8e1abb5b97f815fe2704510043d2292520109d` |

## v0.85 · Perturbed even targets and removal of the auxiliary modulus

The geometry replay checks 336 physical endpoints, 13,671 signed branch or colour pairs, and 9,072 shifted vertices. The interval replay checks 112 actual even targets and 118,608 angle or word comparisons. The auxiliary-modulus replay checks 94,670 exact CRT mass sums and 15,300 colour fibres. All three are finite cross-checks of Sections 60–62. The analytic proof is in the 385-page volume.

~~~powershell
python -I -B -X utf8 check_chen_v085_shifted_target_geometry.py
python -I -B -X utf8 check_chen_v085_offset_interval_true_sieve.py
python -I -B -X utf8 check_chen_v085_outer_modulus_summation.py
~~~

| File | SHA-256 |
| --- | --- |
| [check_chen_v085_shifted_target_geometry.py](check_chen_v085_shifted_target_geometry.py) | `ec2ba7385cc3b8f92cc8891251478b42f4a0cc17f64ecc340531f8cc6d6afd91` |
| [check_chen_v085_offset_interval_true_sieve.py](check_chen_v085_offset_interval_true_sieve.py) | `d345af95bcf3cc1727187350990bb78efea8b3cfea261591d2c1da0841207b04` |
| [check_chen_v085_outer_modulus_summation.py](check_chen_v085_outer_modulus_summation.py) | `459366121ffb210a76bb84be6f78b7a707aeccd76875c88fc883f1bc04be8277` |
| [chen_v085_offset_interval_true_sieve_receipt.txt](chen_v085_offset_interval_true_sieve_receipt.txt) | `e8ef2f64bfeafa6c97b9e15f7ace5ce6d4fe1a7f6ddbda7b1d55924d78748e92` |
| [chen_exact_rosser_proof_v0.85.tex](../chen_exact_rosser_proof_v0.85.tex) | `74a375f9a1ac743ec24fa3c0402c07bf0c36541b4505ccf1410dd7c5a4128035` |
| [chen_exact_rosser_proof_v0.85.pdf](../chen_exact_rosser_proof_v0.85.pdf) | `7f02e6b56859fcfb8441a40fcf6452de0aa8d20848b1a4431d6c35446e6eee79` |

## v0.86 · Rare carry laws and the upper-block transfer

The first exact replay checks 1,352 true overlaps, 267 transition rows and 12,034 integer paths. The marked-law replay checks 4,062 terminal Haar cells and 39 nonzero adjacent marks. A 60-digit matrix calculation checks the generating function at the cubic scale. The upper-word replay checks 105 offsets, 80 locked targets and 68,678 carry identities. The asymptotic claims follow from the analytic proofs in the 399-page volume.

~~~powershell
python -I -B -X utf8 check_chen_v086_minus_one_carry_geometry.py
python -I -B -X utf8 check_chen_v086_minus_one_compound_law.py
python -I -B -X utf8 check_chen_v086_poisson_transfer.py
python -I -B -X utf8 check_chen_v086_upper_offset_carry.py
~~~

| File | SHA-256 |
| --- | --- |
| [chen_exact_rosser_proof_v0.86.pdf](../chen_exact_rosser_proof_v0.86.pdf) | `206a7f6fbd4ef1afec2c0ae987227a03b7d31eb343bb888c629e5cfa3b4ad9d6` |
| [chen_exact_rosser_proof_v0.86.tex](../chen_exact_rosser_proof_v0.86.tex) | `91ee1e4e4adf5aa54bc6c900e85b5b2820259c8d92511b9118b876a55cc549af` |
| [check_chen_v086_minus_one_carry_geometry.py](check_chen_v086_minus_one_carry_geometry.py) | `9435b7b95939d8545b594d9fb6a8658971269f9b89c46dfed39a346fda3d8414` |
| [check_chen_v086_minus_one_compound_law.py](check_chen_v086_minus_one_compound_law.py) | `16cddcd0f22b2634ae1ef93d5f6efcc28c8a55617d425049b3b2c07c1a8147e1` |
| [check_chen_v086_poisson_transfer.py](check_chen_v086_poisson_transfer.py) | `24f852b5be0ee6a4774a262c3caea1aa4090ad226b93accf9c7f2e10694a0a88` |
| [check_chen_v086_upper_offset_carry.py](check_chen_v086_upper_offset_carry.py) | `2c9c1b8357f74d85ca2e1625e3d969be25a9be63a4961bd97f32d0db864cbb46` |
| [chen_v086_upper_block_sieve_receipt.txt](chen_v086_upper_block_sieve_receipt.txt) | `1ed1b6ea38c3b5d86deb869e9288a38f8f306a9ad2c67e68bdf2dc60087f7147` |

## v0.87 · Middle offset geometry and growing moduli

The geometry replay checks 240 whole-cylinder pairs, 5,952 exact vertices, 930 even targets and 2,790 locked integer witnesses. The arithmetic replay checks 21,504 driver characters, 400 exact conditional probabilities and 281 finite-horizon comparisons. These are finite checks of the analytic proof of the density-one theorem and its modulus ceiling.

~~~powershell
python -I -B -X utf8 check_chen_v087_middle_offset_geometry.py
python -I -B -X utf8 check_chen_v087_typical_midblock_true_sieve.py
~~~

| File | SHA-256 |
| --- | --- |
| [chen_exact_rosser_proof_v0.87.pdf](../chen_exact_rosser_proof_v0.87.pdf) | `595aad5656d54f12ef19d78eb7dafaa78b64d18907df5941b2cdccb966145665` |
| [chen_exact_rosser_proof_v0.87.tex](../chen_exact_rosser_proof_v0.87.tex) | `e95bd950afcc010dc136d8b784e715a21dac954664f124aa9021cc070402d74e` |
| [check_chen_v087_middle_offset_geometry.py](check_chen_v087_middle_offset_geometry.py) | `b03c469b805a3e68ea2c9ad6776c42833a799d3793a171490d3a40fa9defac48` |
| [check_chen_v087_typical_midblock_true_sieve.py](check_chen_v087_typical_midblock_true_sieve.py) | `c85dcea3e4de17b4729e15a5ac1c99d4ea12b8203630dc8c8e20a9369d0601fc` |
| [chen_v087_typical_midblock_true_sieve_receipt.txt](chen_v087_typical_midblock_true_sieve_receipt.txt) | `6400f9de78d0405c60b4fd0eb63f562d8e2eae0006892c725ddbbd9d243b9bfe` |

## v0.88 · True reflection width chain and exact Chen points

The width-chain replay imports the archived v0.86 carry checker and its recorded dependencies. It checks 52,800 true overlaps and 15,270 equal-width integer end cells. The threshold checker checks 888 noncentral islands. The critical-profile replay independently verifies the three-dimensional Gram bound, the frequency displacement and the sign of the Schur phase. The sieve replay checks 50,467 high-word blocks and 108 true shifts. Theorems 230–237 contain the analytic arguments.

~~~powershell
python -I -B -X utf8 check_chen_v088_true_reflection_width_chain.py
python -I -B -X utf8 check_chen_v088_short_width_chain_threshold.py
python -I -B -X utf8 check_chen_v088_critical_width_chain_audit.py
python -I -B -X utf8 check_chen_v088_exact_reference_sieve.py
~~~

| File | SHA-256 |
| --- | --- |
| [chen_exact_rosser_proof_v0.88.tex](../chen_exact_rosser_proof_v0.88.tex) | `883966f168c71c80b810ad2f7adb56205c034f72b7db5682069d80f20670b147` |
| [chen_exact_rosser_proof_v0.88.pdf](../chen_exact_rosser_proof_v0.88.pdf) | `9f73f6e3afde9914c9714960786aa2df8c8560fbdb4b95ad1cf1ba1a7322e200` |
| [check_chen_v088_true_reflection_width_chain.py](check_chen_v088_true_reflection_width_chain.py) | `2228aeca52c1814a47d3a94745fe64e3dd5b1544bde63e99cd5044b54561eedf` |
| [check_chen_v088_short_width_chain_threshold.py](check_chen_v088_short_width_chain_threshold.py) | `363a8dfc9e8e4c0861bf20caf61bb1980d6de15d6dfa733d9ac19921ac052867` |
| [check_chen_v088_critical_width_chain_audit.py](check_chen_v088_critical_width_chain_audit.py) | `8b733e09a57c2a9850da321eaf3620e8ed95aff001eb2b1cb3c876a5cc328e27` |
| [check_chen_v088_exact_reference_sieve.py](check_chen_v088_exact_reference_sieve.py) | `b9ebb479c239430f57239ccf55883074338e7470f4df8f82a1972367a83c8246` |
| [v088_nt_replay_receipt.txt](v088_nt_replay_receipt.txt) | `92ee3b10ac0b9007efa5ac55f87e91f751a28bd73a393adf9371d4203a3b4dae` |
| [chen_v088_exact_reference_sieve_receipt.txt](chen_v088_exact_reference_sieve_receipt.txt) | `f4fda8a65fba062bc3698751e2554560ef3d92a3de2c9b44e894471387b5a5d5` |
| [chen_v088_critical_width_chain_audit_receipt.txt](chen_v088_critical_width_chain_audit_receipt.txt) | `8425822007e6676da8622d7c19a49fb4b0761345d236f32485d9ab21ab1b9140` |

## v0.89 · Deterministic wide caps and rational frequencies

The true-sieve replay checks 8,640 reserved frequency tests, 39,862 high-word intervals and 324 non-affine bridges. The width replay checks exterior and central frequencies, robust gcd criteria, 32,520 exact overlaps, and 108,822 variable-residue phases. It imports the archived v0.88 width checker and its dependencies.

~~~powershell
python -I -B -X utf8 v089_check_deterministic_wide_cap_true_sieve.py
python -I -B -X utf8 check_chen_v089_bounded_defect_width.py
~~~

| File | SHA-256 |
| --- | --- |
| [chen_exact_rosser_proof_v0.89.tex](../chen_exact_rosser_proof_v0.89.tex) | `b959dfc194c0c50d8a401ed214f9770e777f0ead3a38f73d7accfa8ccbba95e7` |
| [chen_exact_rosser_proof_v0.89.pdf](../chen_exact_rosser_proof_v0.89.pdf) | `83d6461934282264e68d04e88eadf602b3a09a4bfd1491cf4df56a060bddf229` |
| [v089_check_deterministic_wide_cap_true_sieve.py](v089_check_deterministic_wide_cap_true_sieve.py) | `e895750d4297e606c978af03893b29d32c7548d3db1c232a0818532d986b842e` |
| [check_chen_v089_bounded_defect_width.py](check_chen_v089_bounded_defect_width.py) | `e575f4d4759f2463e6005fb5111374e30a545406be624ddcb34d8c9bf822776d` |
| [v089_nt_replay_receipt.txt](v089_nt_replay_receipt.txt) | `905fc2a042e6b9b56dc3824019c8ed2712b7b14404132cc543841c8909e24c39` |
| [v089_bounded_defect_width_receipt.txt](v089_bounded_defect_width_receipt.txt) | `4ea298a3a45ceb2fb5f07b17e3f4e53307ad61f1c14031e66248147872b75c97` |
| [v089_deterministic_wide_cap_true_sieve_receipt.txt](v089_deterministic_wide_cap_true_sieve_receipt.txt) | `9215a893601cf1ddd538a648da2f1aa567d202d8e72f5a1fe708e4b13e39ea01` |

## v0.90 · Physical residues in the exact resonant sieve

The fixed-resonance replay checks actual integer terminal pairs, termwise frequency shifts and sheet completion. The sparse-defect replay checks both polygon detectors, single-leg telescopes, last and penultimate carry formulas and the physical-unit obstruction. These checks accompany the analytic transfer in Theorems 244–248.

~~~powershell
python -I -B -X utf8 check_chen_v090_exact_diagonal_resonant_sieve.py
python -I -B -X utf8 check_chen_v090_sparse_cap_residue.py
~~~

| File | SHA-256 |
| --- | --- |
| [chen_exact_rosser_proof_v0.90.tex](../chen_exact_rosser_proof_v0.90.tex) | `66627aa148f8f047c762130c24d0f9aa746af231a165f020735a581061543693` |
| [chen_exact_rosser_proof_v0.90.pdf](../chen_exact_rosser_proof_v0.90.pdf) | `cf13f2b5d079ddc7f2072b68a2fd9730ed88bea7bcdeb1e85fc7f79c3aaebbb5` |
| [check_chen_v090_exact_diagonal_resonant_sieve.py](check_chen_v090_exact_diagonal_resonant_sieve.py) | `8513a14d18d8135e51c1364fd71c1553cf63b80ac180e1b86976fbe285c3a7f5` |
| [check_chen_v090_sparse_cap_residue.py](check_chen_v090_sparse_cap_residue.py) | `97e80a294191119f2480fc048d5002add5be380615ba0a2ff9ca3e96d8685185` |
| [v090_nt_replay_receipt.txt](v090_nt_replay_receipt.txt) | `da80addef6f056fd48a9c4d372f598f8e64789667ff533b56038e779091f8343` |
| [chen_v090_exact_diagonal_resonant_sieve_receipt.txt](chen_v090_exact_diagonal_resonant_sieve_receipt.txt) | `072a05810d9bbdc78b42c8cf96b570a5105f69d13ce1a5465dec90d1203caa28` |
| [v090_sparse_cap_residue_receipt.txt](v090_sparse_cap_residue_receipt.txt) | `ed7f480447da2c89334b97f50fbb277fc17e23892e735299fc0d606417725ede` |


## v0.91 · Terminal caps and signed masses

These finite checks support the identities and examples named below. The asymptotic estimates are in the proofs.

| Artifact | SHA-256 | Scope |
| --- | --- | --- |
| [check_chen_v091_high_cap_partition.py](check_chen_v091_high_cap_partition.py) | `1de76eb70ae5cdd1fbe9fa339bf352cfb7f391574f0d54b0ce2deab85a46737b` | Frozen high words, penultimate strip formula, and restoration exponents. |
| [check_chen_v091_terminal_cut_audit.py](check_chen_v091_terminal_cut_audit.py) | `308a305c7fa0dffb22d3f890e62f264d4089ccb152ce8412e7eef77a8b22edb0` | Independent interval, carry and congruence reconstruction with an angular witness. |
| [v091_nt_replay_receipt.txt](v091_nt_replay_receipt.txt) | `c1eaffb71b9c218bdae10456e64df7dadfb49fa9ea17a56709703b8f64c152f9` | Combined rerun produced from the installed scripts. |
| [chen_v091_high_cap_partition_receipt.txt](chen_v091_high_cap_partition_receipt.txt) | `db7eb187167df8da48e2f7e302529406288c3875429418138ccc7ed0c3c50c7e` | Independent proof and finite replay receipt. |
| [v091_terminal_cut_audit_receipt.txt](v091_terminal_cut_audit_receipt.txt) | `4deed354ed9cfd0a16b62ee4ce07f66377a87ce3483c9638487750db19272e95` | Independent proof and finite replay receipt. |


## v0.92 · Joint defects and relative slices

Finite replays test the identities, examples and exponent margins listed here.

| Artifact | SHA-256 | Scope |
| --- | --- | --- |
| [check_chen_v092_joint_defect_transfer.py](check_chen_v092_joint_defect_transfer.py) | `7021cd007bc266c9b27f106ed40139b61e34995a5f3b2a52037ea2fe65b6b3e2` | Exact stopped colour, prefix cylinders, subset coupling, and restoration budget. |
| [check_chen_v092_slice_mass.py](check_chen_v092_slice_mass.py) | `c21281b1626558ff2a9f220c5596ab42d3904a62bc068cf891efd9bf2b7cd43b` | Primitive projector, exact product indicators, composition faces and conductor margin. |
| [v092_nt_replay_receipt.txt](v092_nt_replay_receipt.txt) | `24e31af6a7e199d05512f7b382fd1db44d5e8eb03d225123d78dee7fbf75594b` | Combined rerun from the installed checks. |
| [v092_slice_mass_receipt.txt](v092_slice_mass_receipt.txt) | `32f15a974e6751e8b5fba75d6a5cfb0cb060830a4a436bbf0d36f4aeaa994af1` | Independent replay receipt. |
| [chen_v092_joint_defect_transfer_receipt.txt](chen_v092_joint_defect_transfer_receipt.txt) | `184bd93216ffe74dc341198b6d96980d92db6f05c1c3679129c395eda169a945` | Independent joint-defect proof and replay receipt. |

## v0.93 · 数位格与逐片陈氏点

| 文件 | SHA-256 | 核对内容 |
| --- | --- | --- |
| [check_chen_v093_relative_joint_transfer.py](check_chen_v093_relative_joint_transfer.py) | `b5d6bb539ed6203af13c1ff5994602c619ba891ac21fa67c978eb22e514538b1` | 实际进位路径、相对切换、CRT 与支撑的独立检查 |
| [check_chen_v093_joint_colour_local_limit.py](check_chen_v093_joint_colour_local_limit.py) | `806b38014c9db570896f6c12e25e733f51f1798aab8f4f1c04a5368956edac69` | 真实转移、稀终端、精确物理相位与模格 |
| [check_chen_v093_packet_resets.py](check_chen_v093_packet_resets.py) | `6e66001fb55401fa4a7a6d2a6755ada06cd6e0924ff4cac1786811ad75157e50` | 29 个固定模的帽包复位与单位类 |
| [v093_relative_joint_transfer_receipt.txt](v093_relative_joint_transfer_receipt.txt) | `9a409e492b8c78f43325e06d9b9c2dbedd8799cf2c0061f1631b0fd63194679b` | 独立转移席原始回执 |
| [chen_v093_joint_colour_local_limit_receipt.txt](chen_v093_joint_colour_local_limit_receipt.txt) | `bc5f493886571513f30f70643378496d70a4fa091f61348785970bc66cf29223` | 独立整数局部律席原始回执 |
| [v093_nt_replay_receipt.txt](v093_nt_replay_receipt.txt) | `c5f3038398b4d667535bb1d2ed57471141997d99ca9b09efe85c291cf8347eb5` | 从本目录实际运行的合并回执 |

## v0.94 · 增长模的数位格与陈氏计数

| 文件 | SHA-256 | 核对内容 |
| --- | --- | --- |
| [check_chen_v094_growing_colour_integer.py](check_chen_v094_growing_colour_integer.py) | `eb1ef7043510a265e830e2a69b0ef973fcf37dae7de64ae536d8a6b1f69b96a5` | 逐字符势能、整数谱隙、商滞后和固定数制连续构造 |
| [check_chen_v094_growing_crt_transfer.py](check_chen_v094_growing_crt_transfer.py) | `8ea2da097ae41466c404ae6028d9c933e6ce92bcb8b28ecf2c58f66dd464922b` | 本地 Euler 因子、步长进程、系数和真筛误差指数 |
| [check_chen_v094_packet_construction.py](check_chen_v094_packet_construction.py) | `2a0aca1a5ca8dd7ee5d1fe5b7c09c2462d8e3529cdc926196e77a4d62d846eaf` | 跨壳层实际反射进位和二进制字符 |
| [chen_v094_growing_colour_integer_receipt.txt](chen_v094_growing_colour_integer_receipt.txt) | `537197daaffc32e2f1e483f2c77c8afe8162cae0124c75620535697d7fc7de36` | 整数工具作者席的独立证明定位和运行回执 |
| [v094_nt_replay_receipt.txt](v094_nt_replay_receipt.txt) | `57d536c4fcfc27b93a76ac69f86308752564efeadd6b5c6b54218bcd6f1c9dbc` | 从本目录实际运行的合并回执 |

## v0.95 · 线性增长模与稀有余类的陈氏计数

| 文件 | SHA-256 | 核对内容 |
| --- | --- | --- |
| [check_chen_v095_colour_projection.py](check_chen_v095_colour_projection.py) | `ab5948fefbaf4a7e94bce16e49b4a55998407623fe61afc42b73d53e51d9a82a` | 带符号有限反演、真颜色截位对照、稀色误差反例 |
| [check_chen_v095_projected_crt_transfer.py](check_chen_v095_projected_crt_transfer.py) | `799638df1f4f2715c69e6f81483fd7ef0922094aad66aa7c20b9c94407be3054` | 真实数位、公共平移频窗和线性模恢复指数 |
| [check_chen_v095_rare_packet.py](check_chen_v095_rare_packet.py) | `5ef61f4d23b652509983f2ff88aa031c2ff9a42a04b0859db7fd62a9ea4fe723` | 极小事件相对归一、可达桥模型和参数指数 |
| [chen_v095_colour_projection_audit_receipt.txt](chen_v095_colour_projection_audit_receipt.txt) | `fda2e40227910e378685b05e1f6f7fe276cecf12257802eebbd56f90b5017ff7` | 数论独立席的审查与复算回执 |
| [v095_nt_replay_receipt.txt](v095_nt_replay_receipt.txt) | `cd31b0ef7a711b57599e57c0f723c14d5438feb1f739d868adbaf8194433350f` | 从本目录实际运行的合并回执 |

## v0.96 · 稀有余类的条件矩与进位边界

| 文件 | SHA-256 | 核对内容 |
| --- | --- | --- |
| [check_chen_v096_integer_colour_audit.py](check_chen_v096_integer_colour_audit.py) | `23ee17897a65c6ddbffbe14c62377e954a122db578c5a8a555458d3ce0c7a1cc` | 双腿真实进位、条件裁剪和物理斜率的精确复算 |
| [check_chen_v096_colour_conditional_transfer.py](check_chen_v096_colour_conditional_transfer.py) | `c1a9ee581b5b62bcbff747caf82f6f75a709264d735bd38bf47570c1f744fef0` | 端片交叠、薄角与增长指数的独立复算 |
| [check_chen_v096_reserve_obstruction.py](check_chen_v096_reserve_obstruction.py) | `d74586715d75294db16e14c169cb4ecf275ecbfaed75488d8b830a33ed769e09` | 相邻模数的非整除字符证据 |
| [v096_nt_replay_receipt.txt](v096_nt_replay_receipt.txt) | `446417d0f24bb7b5d6fb4392d23e51a4a4d5954dcf1da973751792904cec6058` | 从本目录实际运行的合并回执 |

## v0.97 · 长进位切片的真筛重组

| 文件 | SHA-256 | 核对内容 |
| --- | --- | --- |
| [check_chen_v097_multicentre_integer.py](check_chen_v097_multicentre_integer.py) | `fd6c68ebafc5d0acb86de7fe8ce1cb48ea4bbf29c0f57503ae6005d42a02baf0` | 两腿物理交片和截口颜色的精确整数复算 |
| [check_chen_v097_multicentre_sieve.py](check_chen_v097_multicentre_sieve.py) | `0bc511b129da12edb1f887559bf4fd98be19cb95e564d91aef95b77352449c10` | 半开反射端点、短片上盖和带符号常数项的有理数复算 |
| [chen_v097_multicentre_integer_receipt.txt](chen_v097_multicentre_integer_receipt.txt) | `bdfde0a2abb4cea31032fe551c316b89ea37cb0b3b3e8400384f48181bfc098c` | 整数席的独立复算与预合编回执 |
| [v097_nt_replay_receipt.txt](v097_nt_replay_receipt.txt) | `c5f04b14fde29ae4caee6eeac82c432f31146416ef574055a9272fc382b6988a` | 从本目录实际运行的合并回执 |

## v0.98 · 平滑反演与稀色真陈氏计数

| 文件 | SHA-256 | 核对内容 |
| --- | --- | --- |
| [check_chen_v098_low_end_mixed.py](check_chen_v098_low_end_mixed.py) | `a30bcfdeff14cfcdf73b3fa3e22a185df2b32c259093ad6a608c68158498e1bd` | 真角片、共用提升与普通零频的精确复算 |
| [v098_nt_replay_receipt.txt](v098_nt_replay_receipt.txt) | `27c0d94f1a1136007ac6d99c53a6e5a789133b65af956b6189e0c01cfa7a7e26` | 从本目录实际运行的合并回执 |

## v0.99 · 稀色长包与固定模依赖

| 文件 | SHA-256 | 核对内容 |
| --- | --- | --- |
| [chen_v099_check_core_dependencies.py](chen_v099_check_core_dependencies.py) | `4d800b24106c0f9d81f800635a7677f8e31fd8430e4538e7f452e0f98b7408aa` | 固定模与共振证明依赖闭包的跨版本比对 |
| [v099_nt_replay_receipt.txt](v099_nt_replay_receipt.txt) | `d801a7ae6869d44f195141bd4616664a299604f58e355d1e5bacb303e1644147` | 从本目录实际运行的合并回执 |

## v1.00 · 精确进位定心与多峰

| 文件 | SHA-256 | 核对内容 |
| --- | --- | --- |
| [check_chen_v100_wrapped_packet.py](check_chen_v100_wrapped_packet.py) | `8c9291d97a7b15337445efdb4c10f3719370fe0dc4f1202cf3f3be1b1a2da5de` | 同一真实余色内有两个显著精确 lift 的有限宽度链、整数端点和两模复算 |
| [v100_nt_replay_receipt.txt](v100_nt_replay_receipt.txt) | `3e47d464ce990d770e576bfef1a15feba365ec3281bcbc89cdbc6fbff4165d17` | 从本目录实际运行的合并回执 |

## v1.01 · 严格 Type I 与超临界逐色窗口

| 文件 | SHA-256 | 核对内容 |
| --- | --- | --- |
| [check_chen_v101_exponents.py](check_chen_v101_exponents.py) | `a1c081acda70e6d7a237c51dd7424471815823704f37e984111910b55eee8eea` | 窗口、点上界、数字对数与 Type I 窗宽指数 |
| [v101_nt_replay_receipt.txt](v101_nt_replay_receipt.txt) | `4fe5ed5bf6c6f6a7f1992152a483af89cfb505a6749a7255790e8e8ae5baf093` | 从本目录实际运行的合并回执 |

## 核心稿 §7 · 嵌套余因子开和

| 文件 | SHA-256 | 核对内容 |
| --- | --- | --- |
| [check_chen_core07_normalization.py](check_chen_core07_normalization.py) | `a54c0401a986c8dd6c4e76625a8e2b33858487d6c6fa13cfce2dc32dfc8db1c5` | 55,738 个单位 CRT 条件、27,654 个真双轨载频与三组精确分母。 |

运行 `python -I -B -X utf8 check_chen_core07_normalization.py`。与第 6 章临时合编 14 页，完整开和证明见 [第 7 章 TeX](../研究记录/核心稿/第07章_嵌套余因子开和.tex)。四个字窗的纯频估计仍在下一段。

## 逐偶 Bohr 窗 · 点态扣项与符号能量

| 文件 | SHA-256 | 核对内容 |
| --- | --- | --- |
| [check_thin_bohr_sieve_energy.py](check_thin_bohr_sieve_energy.py) | `dc4d301c1dec5b52ad2cced4f55e196d1d8be2aaedcc36316f0871ec781004e9` | 三个周期有符号计数的三角核恒等式与幂次预算。 |

运行 `python -I -B -X utf8 check_thin_bohr_sieve_energy.py`。参见 [5 页完整工具证明](../研究记录/核心稿/逐偶Bohr窗_点态扣项与符号能量.pdf) 和 [独立冷核](../../../研究接手/二读/2026-12-03_Bohr窗真筛损失冷核.md)。

## 核心稿 §8 · 真 Rosser 权与陈氏主项

在研究记录目录运行 `python -E -s -B -X utf8 check_chen_both_rosser_budget.py`，复算 \(2e^\gamma>89/25\)、两项实际 \(N^{.499}\) 支撑与两种真实倒换。净系数下界为 \(23852271065/10^{12}\)。第 5–8 章三遍合编，共 44 页，定理 8.10 在合编第 43 页。 [第 8 章 PDF（15 页）](../研究记录/核心稿/第08章_真Rosser权与陈氏下界.pdf#page=14) · [同版 TeX](../研究记录/核心稿/第08章_真Rosser权与陈氏下界.tex) · [有理复算脚本](../研究记录/check_chen_both_rosser_budget.py) · [原输出](../研究记录/chen_both_rosser_budget_receipt.txt)

- TeX SHA-256 fb929068888127e48e0af758489c2c0a34ba9bd6e9d3419ecc05fbad1ea1d1fd
- PDF SHA-256 ea9787124ab04e22663a329d03d6308877d57fc81228cc39147d09c3248ca0ae

## 位置权 · 周期缺陷与真实表示

运行 `python -I -B -X utf8 check_chen_periodic_position_weights.py`。384 个固定周期与模数组合用二阶递推独立复算 Lucas 互素判据。对 8192 个整数的贪心 Zeckendorf 表示，三位置模 2 的载波等于整数本身模 2。 [位置权 PDF（3 页）](../研究记录/核心稿/位置权_反射缺陷与逐偶陈氏.pdf) · [同版 TeX](../研究记录/核心稿/位置权_反射缺陷与逐偶陈氏.tex) · [复算脚本](check_chen_periodic_position_weights.py)

- 脚本 SHA-256 e039f1d6c8714e1c6a5113de4871b5ca1fe57c947fa56e1e50959700b4a8579c
- TeX SHA-256 ff731375b48fc8b141c5687ce083100c242923747289a7f971ea0463cbe98756
- PDF SHA-256 f59c15a6e0293fc5e1dd7bd7c73422fcf61700d4bf30bf5581288a9ec7c8c798

## 第 1–8 章核心稿 · 固定反射、缺陷幅值与真筛

在工作区根目录运行 `python -E -s -B -X utf8 '研究接手/二读/check_chen_core04_small_defects.py'`。脚本使用同目录的 continued-fraction 复算模块，以整数和有理数核 2,010 个缺陷坐标、2,400 个切口相位恒等式和 800 个中点边带。复算的范围是命题 4.3 的离散与代数输入。格胞积分和谱下界由论文正文证明。 [幅值脚本](../../../研究接手/二读/check_chen_core04_small_defects.py) · [真柱与短末 cap 脚本](../../../研究接手/二读/check_sparse_cap_integer_resonance.py)

本轮重跑原标记脚本，41,280 个顶点和 480 个质量比较通过。短末 cap 脚本通过 6,142 个切层，其中 3,020 次实际缩 cap。核心稿 TeX 单文件三遍编译，定理 1.1、命题 4.3 和定理 8.10 分别在第 2、20、63 页。 [64 页核心稿 PDF](../研究记录/核心稿/核心稿_第01至08章_逐偶陈氏主定理.pdf) · [同版 TeX](../研究记录/核心稿/核心稿_第01至08章_逐偶陈氏主定理.tex) · [原标记复算](../../../研究接手/二读/check_cap_marker_reflection.py)

| 文件 | SHA-256 |
| --- | --- |
| 合编 TeX | ad3a9feddc30f848b0475f3867299792510fd2b339ae719310e5fb57adfbb2ee |
| 合编 PDF | be77e70f6f8a56d3e270b2989b46a3142209e73d1c3bcba38e8028e4ac5146a5 |
| 缺陷幅值脚本 | 8fac78cc2685734d6762d14bba945dff4cb34e2154472b6eab0985af677b0d38 |

## 第 1–10 章核心稿 · 增长位置类和余商

在工作区根目录运行 `python -E -s -B -X utf8 '研究接手/二读/check_chen_resonant_position_quotient.py'`。精确核了 24 组余商阶、71,680 个 Zeckendorf 真实数字向量和 552 个两半圆交长。复算覆盖奇异和非奇异周期。增长区间的谱估计、线性核和陈氏权比较由正文给出。三遍编译 83 页，定理 9.6、10.6、推论 10.8 分列第 73、81、82 页。 [83 页核心稿 PDF](../研究记录/核心稿/核心稿_第01至10章_逐偶陈氏与共振.pdf) · [同版 TeX](../研究记录/核心稿/核心稿_第01至10章_逐偶陈氏与共振.tex) · [复算脚本](../../../研究接手/二读/check_chen_resonant_position_quotient.py)

| 文件 | SHA-256 |
| --- | --- |
| 十章合编 TeX | 31b094791ca5cbde2f52aa1c1ca84c00ce19577e4563cc15aa76505db56e0889 |
| 十章合编 PDF | 23a87b9a9e1e9e60579995f4fd1cdcdc93c876b9f7ee6a74aac837c9de0957b6 |
| 余商复算脚本 | ddf6b81ea04017bf0630f6c1cb18182055da4c3f6d053c50acdedb600a27cf1d |
