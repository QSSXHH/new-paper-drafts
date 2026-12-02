# Ancillary files: Goldbach problem for automatic sequences III: Thue-Morse conditions on both summands (C2)

The paper refers to the files below by name ("The computations are reproducible from the scripts and log files supplied as ancillary files"). The exact integer certificates for k = 2, 3 (Theorems 3.7 and 3.8, the uniform U^2, U^3 bounds) are part of the proof; the other files are exact checks, side evidence or numerics. File names are those printed in the paper (the authors' prefixes are removed). Version 1.0 of the paper adds the sixteen files listed after the first forty-six (four of them in the subfolders FL/ and DH/): independent numerical checks of the material that is new or revised in version 1.0 (the Farey l^1 bound and the small moduli in relative form in Section 5, the transfer, the quiet-block theorem and Theorem L in Section 6, and Remark 8.2). They are not cited by file name in the paper, and no proof depends on them. Version 1.1 adds Section 7 (two almost primes for every N: Theorems 7.1 and 7.13) and the last nineteen files below. Among them, walk_cert, walk_cert_check, pair_search, pair_search2, carry_chain and modm_params are part of the proof of Theorem 7.13 (computer-assisted certificates and exhaustive checks); the others are checks and numerics.

Environment: Python 3, standard library only unless stated; run each script with `python -I <script>` from the folder that contains it (the scripts in FL/ and DH/ from that subfolder; keep the folder structure, since FL/pow2_check.py imports DH/cluster_check.py through the relative path ../DH). "proof" = the computation is part of a proof in the paper; "evidence" = numerical evidence or a consistency check, not used in any proof; "module" = helper imported by another script.

Third-party packages needed by some scripts: numpy, scipy.

## `c2_formula_check.log`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.14: "...1 - x)T (x2), so T 2 = (1 - x)2T (x2)2. Exact integer arithmetic confirms the formula for every even N < 216 (c2 formula check.log). 14..."
- Size: 4047 bytes
- md5: `ac49b7bf5341b497461d49929bf225df`

## `c2_rank.log`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.15: "...ed family is {2K}, with |mN | = 1. Next come o = 5 ( 3 ), o = 7 ( 3 ), o = 17 ( 7 ), o = 13 ( 5 ), and so on (c2 rank.log). These form infinite families 5 7 17 13 o ? 2j, 1 since mN depends only on o and the parity of j, and their..."
- Size: 3649 bytes
- md5: `f30ff6baec2cd736e50a2a7028b1b8cb`

## `rb_chain.log`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.16: "...b = 1 - d, every position borrows (d = 0) or none does (d = 1). Counting the borrows gives the signs. Check: rb chain.log (1) compares with the direct t(n)t(N - n) for all n < N , for six N up to 105; there are 0 mismatches. 2.2.2..."
- Size: 977 bytes
- md5: `6cb3b047c57b220d22234cc53759d72c`

## `rb_fw_shifts.log`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.27: "...0 - 2w0-- 2w0, independent of ?, , . With our parameters this is 31.5 times the predicted size. ? Our search (rb fw shifts.log, 36/36) used random ; it shows only the typical case. ? Repair (part of (G1)). Define an exceptional set of b..."
- Size: 281 bytes
- md5: `18d4ffabf5c3f5c2b254c9288c24282a`

## `rb_gauss2.log`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.35: "...x), Q1 y Q1 F (Q1,e) summing over dyadic Q1. This uses the expansion e(n) = c(n) for odd n, with |c| 21-e/2 (rb gauss2.log), and the injective map (q, , ) = (CRT). Small family, Q12e/2 (log x)A+C . Every has conductor 2Q12e 2(log x)..."
- Size: 754 bytes
- md5: `c94d0c95129f667f002c459fb94bdd6c`

## `rb_charcoef.log`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.38: "...ided by 2E-1. So |g| = 21-f/2. For trivial , g = 1 at level 0, g = -1 at level 1, and g = 0 otherwise. Check (rb charcoef.log): E = 3, . . . , 9, all characters modulo 2E, 40 weights each (random ?1, borrow-form windows Gw,c, single ad..."
- Size: 658 bytes
- md5: `46dfe049ce7a73503ec18ac7a8b68bd0`

## `l2n_struct.log`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.17: "...d G agree until the first active run without a break. That event has probability 2-Li for run i. Numerically (l2n struct.log): ? (a) the density of {G = F } never exceeds the bound; ? (b) on Z/216 the Fourier 1 norm of G grows only po..."
  - goldbach_automatic_III_C2_v1.1_submit p.25: "...s decay more slowly. For random N , - log2 uU3/ at = 40 is at least 0.055, and - log2 uU2/ is at least 0.110 (l2n struct.log (c)). (nu- merical) 3.7 The L2 input: Gowers norms of the windows After digit removal (and the last Cauchy?Sc..."
  - goldbach_automatic_III_C2_v1.1_submit p.131: "...actual "every N " problem. 8.5 Almost all N For a uniformly random window of length = 20 (exact enumeration, l2n struct.log (d)), P (3 < ) is 2.6 ? 10-4 for = 0.1 and 7.3 ? 10-2 for = 0.2. In general the number of N X having a window..."
- Size: 4825 bytes
- md5: `656e763673cc63d497a52af98a9d671a`

## `l2n_bc21.log`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.20: "...mod 2) + with the full . That is off by the top carry, which depends on x, so its identity G = ?u was false. l2n bc21.log (a): exhaustively for 9, that form fails in exactly half of all cases, while the corrected form never fails...."
  - goldbach_automatic_III_C2_v1.1_submit p.22: "...nd for u is not violated: exhaustively for 8 and all 16 corner vectors, and for = 9, 10 with uniform corners (l2n bc21.log (c)). But it is not proved, and the norms of u and u~ do differ (by up to 0.66 in ? 4U2). Remark 3.11 (k 4)...."
- Size: 2315 bytes
- md5: `6c88067d9ea4734b36bb7b41abcbcb02`

## `l2n_walk.log`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.21: "...definition of the average, one digit at a time. Checks. The walk agrees with the FFT to 10 digits: for k = 2 (l2n walk.log), for k = 3 (l2n uk.log), and in the mixed form against brute force (l2n rate.log (a)). Remark 3.6 (the joint..."
- Size: 1015 bytes
- md5: `1df28e81a588e47901e6326b24123bd4`

## `l2n_uk.log`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.21: "...one digit at a time. Checks. The walk agrees with the FFT to 10 digits: for k = 2 (l2n walk.log), for k = 3 (l2n uk.log), and in the mixed form against brute force (l2n rate.log (a)). Remark 3.6 (the joint spectral radius is 1)...."
- Size: 1014 bytes
- md5: `dbde51c25ec2538134bf5e2933e0aaa8`

## `l2n_uk.py`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.22: "...lready has 63014 states, and the products for the block certificate fill in too much to be computed this way (l2n uk.py, stopped). The pair lemma settles every k structurally; see ?3.5. 22..."
- Run: `python -I l2n_uk.py`
- Size: 4249 bytes
- md5: `30fd43e8b9e84d2adf5e43307e4ce844`

## `l2n_rate.log`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.21: "...FT to 10 digits: for k = 2 (l2n walk.log), for k = 3 (l2n uk.log), and in the mixed form against brute force (l2n rate.log (a)). Remark 3.6 (the joint spectral radius is 1). A pure run gives no decay. For w = 0 and c = 1 every posit..."
  - goldbach_automatic_III_C2_v1.1_submit p.25: "...2-. For the alternating H (A = - 1) this gives Ck2-ck(-1) 2-/2k for all , hence ck 2-k. Numerical sharpness (l2n rate.log). ? Lower bounds. Over all windows of length 16 with A changes, min uU2 (computed for G, i.e. for u~) is 1, 0..."
- Size: 1608 bytes
- md5: `0243599b430b22f871002c0a5be95197`

## `l2n_mixed.log`

- Nature: **proof**
- Supports: see the citations below; exact integer certificate (Theorems 3.7, 3.8)
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.22: "...xima are 17 (k = 2, L = 3), 705 (k = 2, L = 4), 101 (k = 3, L = 4) and 9829 (k = 3, 32 2048 256 32768 L = 5) (l2n mixed.log). For k = 3, L = 3 the maximum is 1. ? Write Qw0 ? ? ? Qw-1 as a product in which L(w) disjoint change blocks..."
- Size: 479 bytes
- md5: `7b311c60081a57d1b94d95cb6ec0c9d1`

## `l2n_intcert.log`

- Nature: **proof**
- Supports: see the citations below; exact integer certificate (Theorems 3.7, 3.8)
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.22: "...very state of S, in particular at vc. ? The full-space constant 69 is the same computation on all 192 states (l2n intcert.log). 128 By Lemma 3.2(1) the bounds hold verbatim for u~w,1-c. By Lemma 3.2(2) they hold for the truncated uH,c..."
- Size: 355 bytes
- md5: `bbc8aa956f14813fdf3468acd5719984`

## `l2n_pairs.log`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.24: "...paths, and P of one choice never equals P of another: P has hj = 1 at i, while every P has h 0 there. Check (l2n pairs.log): exhaustive for k = 2 (all 192 states and all such u: 6144 cases, 0 failures); random states and words for k..."
- Size: 927 bytes
- md5: `e8a8b791ed272234ef73dd6ae9d1fd18`

## `l2n_k4rows.log`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.25: "...)); the true number of cancelling pairs is much larger. Exact row sums at sampled reachable states for k = 4 (l2n k4rows.log; side evidence, not a certificate) are at most 0.718 for change blocks of length 3 and at most 0.336 for leng..."
- Size: 297 bytes
- md5: `7c67f803cf64dfb7095ab2d311492530`

## `check_complement.py`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.20: "...,c(x). Now use u~H? ,c(x) = (-1)s(H? )+c+H?,c(x) from the proof of (1). This was checked exhaustively for 8 (check complement.py). The averages. The map x -1 - x preserves cyclic Gowers averages, since it sends x + ? h to y + ? (-h). The..."
- Run: `python -I check_complement.py`
- Size: 1286 bytes
- md5: `23a8ba410bb4269ea00deafc8729d331`

## `strip.log`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.26: "...pply unchanged. The same holds for two forms at once (Proposition T), with the same t. Checked independently (strip.log: 30179 cases, 0 mismatches). 26..."
- Size: 79 bytes
- md5: `4ea2eb15bc847cc577a41cebae3bbaa5`

## `uH.log`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.19: "...s(y + H + c) + c i=1 (mod 2), and t(y + H + c) = (-1)ct(y + H + c). Checked for 40 random H ( = 10, c = 0, 1; uH.log). 3.2 The function Let t(n) = (-1)s2(n) and let t(y) = t(y mod 2). For a window word w = (w0, . . . , w-1) (l..."
  - goldbach_automatic_III_C2_v1.1_submit p.26: "....27 0.26 0.24 0.23 0.23 0.22 At = 10, max uU3 is 1.00, 1.00, 0.84, 0.72, 0.64, 0.60 for A = 0, 1, 2, 4, 6, 9 (uH.log). The data are consistent with Hypothesis 3.16; the rate per change is roughly 0.9 for U 2. 3.8 What is reque..."
  - goldbach_automatic_III_C2_v1.1_submit p.132: "...d 63 odd, is 0.004 for H = 0 and 0.013 for H = 1 and H = 212 - 1, against 1, 0.67, 0.67 over all frequencies (uH.log). A proof would bound Bj()(a/d)1 by the distance of a/d to the dyadic rationals of small height. 132..."
- Size: 2130 bytes
- md5: `a7011d72cddb49a98427e9454bd79dc9`

## `c2_transfer.log`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.50: "...Multiply over the blocks; the last, partial block costs at most 2L0. Numerics (c2 transfer.log, part (1)). We computed the maximum of B()(1/d)1/2 over all 2 windows , for = 16: d 3 5 7 9 15 maximum at = 1..."
- Size: 2296 bytes
- md5: `c349b327581d7a0d866b77483ff0f14c`

## `kappa_limit.log`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.51: "...x dx, where is the local mean. Numerically = 0.19179 and 0.12004, stable to six digits for k = 7, . . . , 12 (kappa limit.log). So (PNT?) with error o(N/ log2 N ) forces | p(t(p)t(N -p)-mN )| N/ log2 N , which contradicts the original..."
  - goldbach_automatic_III_C2_v1.1_submit p.90: "...local mean at xN ; for N = 3 ? 22k and 5 ? 22k one finds = 0.19179 and 0.12004, stable for k = 7, . . . , 12 (kappa limit.log). So if (PNT?) holds with error o(N/ log2 N ), then | p(t(p)t(N - p) - mN )| N/ log2 N along these N , and th..."
- Size: 504 bytes
- md5: `0211a01b127135ba5c17d4ea42a1ab88`

## `localmean.log`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.90: "...of t(a)t(N - a) over odd a is not constant along [0, N ), and the primes carry the weight 1/ log a. Example (localmean.log): for N = 3 ? 219, mN = - 1 , but over the eight consecutive blocks of odd 3 1 1 5 ? 218, a < N the means are..."
- Size: 1074 bytes
- md5: `3a2ecb80665bda237145ce8ab4ef24f6`

## `caseH_checks.log`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.75: "...-1)||(x + ? r) = 0. {0,1}k So the Gowers products C|| e(X) of every later step equal 1. Exact rational check: caseH checks.log (2), 2000 cases with k = 2, . . . , 6. Lemma 5.42 is proved, but Theorem 5.48 does not use it: Type II is app..."
  - goldbach_automatic_III_C2_v1.1_submit p.76: "...-1-x) = (-1)P tP (x). Likewise w +hhi +c = 2K-P - 1 - (Nhi - w - c), with 0 Nhi - w - c when n N . Numerics: caseH checks.log (1). All n < N for 40 random (N, P ), 4 661 200 values, give 0 mismatches. 5.6.4 The lower factor: Fourier ma..."
  - goldbach_automatic_III_C2_v1.1_submit p.77: "...ts are 1/q-spaced, and |D()| min(2P , 1/(2)). So 1 j |D()| q 2P /q + 2(1 + ln q). Sum over c and k. Numerics: caseH checks.log (4). The identity holds to 4 ? 10-11 in 40 cases, and the kernel bound is attained to a factor 0.83. Lemma 5...."
  - goldbach_automatic_III_C2_v1.1_submit p.83: "...5.6.9 Numerics caseH checks.py (int64, exact where stated; log in caseH checks.log). 1. The cut identity, Lemma 5.43: 4 661 200 values, 0 mismatches. 2. The cube identity behind Lemma 5.42, wi..."
- Size: 692 bytes
- md5: `44e296db8508688b830bbdb93dabd670`

## `caseH_checks.py`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.83: "...5.6.9 Numerics caseH checks.py (int64, exact where stated; log in caseH checks.log). 1. The cut identity, Lemma 5.43: 4 661 200 values, 0 mi..."
- Run: `python -I caseH_checks.py`
- Size: 6600 bytes
- md5: `bd87099889a84d5c2843af0625e67342`

## `rprime_checks.log`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.83: "...is -1 when x is odd. The n/4 disjoint pairs {2a, 2a + 1} with x odd each contain one +1 and one -1. Numerics: rprime checks.log (2), for all odd 3 o 222. The bound is attained at o = 5. The mean | 1 u Fo(u)| is at most 0.6 (at o = 5), an..."
  - goldbach_automatic_III_C2_v1.1_submit p.85: "...N = o ? 2j with j K/2 and every odd o 3. Also p + P5 holds for j 0.5468K and p + P4 for j 0.6501K. Numerics: rprime checks.log (3). For five N = o ? 2j < 225 the four two-sided counts agree with 1 u(1 ? Fo(u))li(Iu) to within 7%, while..."
  - goldbach_automatic_III_C2_v1.1_submit p.88: "...ts sub-sums 3 , 3 miss [31, 3 - 1 ] [ 3 + 1, 1 - 31] once 1 > 9 . 5.7.4 Numerics rprime checks.py (int64; log rprime checks.log): 1. Lemma 5.53: 3 659 277 odd a over 60 random (o, j), 0 mismatches. 2. Lemma 5.54: the recursion c(2n + 1)..."
- Size: 1165 bytes
- md5: `02ba64d6df48884cf7358aeeff271588`

## `rprime_checks.py`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.88: "...ith pi N 1/3: 2 3 1 2 2 1 1 its sub-sums 3 , 3 miss [31, 3 - 1 ] [ 3 + 1, 1 - 31] once 1 > 9 . 5.7.4 Numerics rprime checks.py (int64; log rprime checks.log): 1. Lemma 5.53: 3 659 277 odd a over 60 random (o, j), 0 mismatches. 2. Lemma..."
- Run: `python -I rprime_checks.py`
- Size: 3028 bytes
- md5: `6c5e57f54692ac38ab565790b35fe6d0`

## `c2_formula_check.py`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I c2_formula_check.py`
- Size: 1338 bytes
- md5: `c434a132c200d40922b6976e77b19bf9`

## `c2_rank.py`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I c2_rank.py`
- Size: 1602 bytes
- md5: `f2afb37bb388b8f1b1481d38939591b4`

## `rb_chain.py`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I rb_chain.py`
- Size: 2744 bytes
- md5: `068f7d396f84f301e3269016f8ff5071`

## `rb_fw_shifts.py`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I rb_fw_shifts.py`
- Size: 1280 bytes
- md5: `2bab43323fb6d02c7f24e4ab4e28a613`

## `rb_gauss2.py`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I rb_gauss2.py`
- Size: 1581 bytes
- md5: `b2eb21fa229b32ad79fbdc1f2f4f38bb`

## `rb_charcoef.py`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I rb_charcoef.py`
- Size: 2812 bytes
- md5: `a94cc7ef7f838df981b9816bff793311`

## `l2n_struct.py`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I l2n_struct.py`
- Size: 6590 bytes
- md5: `b7a1a85578fae1c4bdc9f9d3af815478`

## `l2n_bc21.py`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I l2n_bc21.py`
- Size: 4366 bytes
- md5: `04107d99e4dc993a70afb2b30697d29a`

## `l2n_walk.py`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I l2n_walk.py`
- Size: 2679 bytes
- md5: `7a04fff8ed697a774626bf60af40bd46`

## `l2n_rate.py`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I l2n_rate.py`
- Size: 2589 bytes
- md5: `ce4daff3a23fb40c405684c2adc1eb3f`

## `l2n_mixed.py`

- Nature: **proof**
- Supports: see the citations below; exact integer certificate (Theorems 3.7, 3.8)
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I l2n_mixed.py`
- Size: 2667 bytes
- md5: `2d2e32e484356a5a198e570b127fd723`

## `l2n_intcert.py`

- Nature: **proof**
- Supports: see the citations below; exact integer certificate (Theorems 3.7, 3.8)
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I l2n_intcert.py`
- Size: 1303 bytes
- md5: `696b2a85fbfc82c2ad95935889ddda73`

## `l2n_pairs.py`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I l2n_pairs.py`
- Size: 4088 bytes
- md5: `7ac82047aeddbc4a7dd347eddc34b8d9`

## `l2n_k4rows.py`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I l2n_k4rows.py`
- Size: 1571 bytes
- md5: `9f029de33c8eadac1d0d9d75e92fb73f`

## `strip.py`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I strip.py`
- Size: 1895 bytes
- md5: `b9cd6dd68e39fe319388f0359997819d`

## `uH.py`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I uH.py`
- Size: 3170 bytes
- md5: `4d7f5de17264cda6e434123c4974400e`

## `c2_transfer.py`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I c2_transfer.py`
- Size: 3336 bytes
- md5: `bec710726734e404dd26253547a6ae09`

## `kappa_limit.py`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I kappa_limit.py`
- Size: 750 bytes
- md5: `9724c4a3cd36ded6bb7c5a1b15454d0e`

## `localmean.py`

- Nature: **evidence**
- Supports: see the citations below; exact check or numerics
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I localmean.py`
- Size: 1172 bytes
- md5: `ce08d21d52ccc207f454780af39be946`

## `l2n_fft.py`

- Nature: **module**
- Supports: helper imported by l2n_rate.py, l2n_struct.py, l2n_uk.py
- Cited in the paper: not by file name (see "Supports").
- Size: 2075 bytes
- md5: `d1643ce9e25d1d3a3b014fc9513acfe2`

## `fl_checks.py`

- Nature: **evidence**
- Supports: checks for the Farey l^1 bound: Lemma 5.27 (interval form of Lemma 5.4), Lemma 5.28 (splitting over several runs, interval form), Theorem 5.32 (cluster bound), the value eta* = 5.684e-4 in Section 5.3.7 (printed there as 5.7e-4) and the choice eta = 1.5e-4, Theorem 5.25
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I fl_checks.py > fl_checks.log` (numpy; under 1 GB of memory)
- Size: 11131 bytes
- md5: `33180bb6d78d229c31e209d96b4a3728`

## `fl_checks.log`

- Nature: **evidence**
- Supports: output of `fl_checks.py`; checks for the Farey l^1 bound: Lemma 5.27 (interval form of Lemma 5.4), Lemma 5.28 (splitting over several runs, interval form), Theorem 5.32 (cluster bound), the value eta* = 5.684e-4 in Section 5.3.7 (printed there as 5.7e-4) and the choice eta = 1.5e-4, Theorem 5.25
- Cited in the paper: not by file name (see "Supports").
- Size: 2353 bytes
- md5: `a57c0c06bbd0ea69789f0d72a8ab5198`

## `DH/cluster_check.py`

- Nature: **evidence**
- Supports: Theorem 5.32 (cluster bound), against brute force for K = 24; also provides the function ghat (the carry automaton) imported by FL/pow2_check.py
- Cited in the paper: not by file name (see "Supports").
- Run: `cd DH; python -I cluster_check.py > cluster_check.log`
- Size: 3643 bytes
- md5: `a45f6e61c1a142863df0849fec59a9d2`

## `DH/cluster_check.log`

- Nature: **evidence**
- Supports: output of `cluster_check.py`; Theorem 5.32 (cluster bound), against brute force for K = 24; also provides the function ghat (the carry automaton) imported by FL/pow2_check.py
- Cited in the paper: not by file name (see "Supports").
- Size: 1095 bytes
- md5: `c2fbddf0060283356b85a883597d2357`

## `FL/pow2_check.py`

- Nature: **evidence**
- Supports: Remark 5.34: the moduli q = 2^v are not negligible in the Farey sum (total 0.46 for h = 5), which is why they are treated separately (Lemma 5.35)
- Cited in the paper: not by file name (see "Supports").
- Run: `cd FL; python -I pow2_check.py > pow2_check.log` (standard library; imports ../DH/cluster_check.py)
- Size: 678 bytes
- md5: `f7da7c632f7bd8667afea905219a4b27`

## `FL/pow2_check.log`

- Nature: **evidence**
- Supports: output of `pow2_check.py`; Remark 5.34: the moduli q = 2^v are not negligible in the Farey sum (total 0.46 for h = 5), which is why they are treated separately (Lemma 5.35)
- Cited in the paper: not by file name (see "Supports").
- Size: 372 bytes
- md5: `2e2c00a076c328022570b317ba333add`

## `red_check.py`

- Nature: **evidence**
- Supports: Lemma 5.35 (small moduli in relative form): the exact cancellation of the frequency 0, the absence of dyadic denominators and the bound in the proof; Corollary 5.37
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I red_check.py > red_check.log` (numpy)
- Size: 3687 bytes
- md5: `842618890b503d4a5b4945f18694db47`

## `red_check.log`

- Nature: **evidence**
- Supports: output of `red_check.py`; Lemma 5.35 (small moduli in relative form): the exact cancellation of the frequency 0, the absence of dyadic denominators and the bound in the proof; Corollary 5.37
- Cited in the paper: not by file name (see "Supports").
- Size: 197 bytes
- md5: `9c615372310a1e2641e05c1d40fd2896`

## `g3_checks.py`

- Nature: **evidence**
- Supports: the transfer of Section 5: (T.1) and (T.2) in Proposition 5.16, the matrix identity behind (F.1), the Gowers identity with carries at the corners, the window inclusion (B.1) in the proof of Theorem 5.39, and the count of the exceptional set in Proposition 5.16
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I g3_checks.py > g3_checks.log` (numpy)
- Size: 9981 bytes
- md5: `d6ddcd09555e1b223779b1eb0530b4a8`

## `g3_checks.log`

- Nature: **evidence**
- Supports: output of `g3_checks.py`; the transfer of Section 5: (T.1) and (T.2) in Proposition 5.16, the matrix identity behind (F.1), the Gowers identity with carries at the corners, the window inclusion (B.1) in the proof of Theorem 5.39, and the count of the exceptional set in Proposition 5.16
- Cited in the paper: not by file name (see "Supports").
- Size: 1464 bytes
- md5: `52905845e438b140c76ef9918326e137`

## `g3_l2n_consts.py`

- Nature: **evidence**
- Supports: Lemma 5.8 (the constants with A'; the counterexample with A; k = 3 needs rho >= 4) and Lemma 5.4
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I g3_l2n_consts.py > g3_l2n_consts.log` (numpy)
- Size: 3150 bytes
- md5: `c14faf898bde7b21822cb9fa3d0c3095`

## `g3_l2n_consts.log`

- Nature: **evidence**
- Supports: output of `g3_l2n_consts.py`; Lemma 5.8 (the constants with A'; the counterexample with A; k = 3 needs rho >= 4) and Lemma 5.4
- Cited in the paper: not by file name (see "Supports").
- Size: 2535 bytes
- md5: `10ab99c32164f3d3e91008676a1e0ea7`

## `fk_checks.py`

- Nature: **evidence**
- Supports: Remark 8.2 (one change at height e costs at least 2^((e-3)/2)/((e+1) log 2) in the character expansion; the tier needed for a quiet block of length lambda K), the window parameter kappa, and the constants of the linear sieve in Theorem 6.23
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I fk_checks.py > fk_checks.log` (numpy; under 1 GB of memory)
- Size: 2846 bytes
- md5: `4da97626a160c2d55c3f44346a79ceda`

## `fk_checks.log`

- Nature: **evidence**
- Supports: output of `fk_checks.py`; Remark 8.2 (one change at height e costs at least 2^((e-3)/2)/((e+1) log 2) in the character expansion; the tier needed for a quiet block of length lambda K), the window parameter kappa, and the constants of the linear sieve in Theorem 6.23
- Cited in the paper: not by file name (see "Supports").
- Size: 2842 bytes
- md5: `a2c58f139eb9c91cb445140b00e76d60`

## `check_split.py`

- Nature: **evidence**
- Supports: Lemma 6.2 (splitting across a quiet block: 283 cases, 0 mismatches) and the values of Lambda_r and 2/Lambda_r used in Corollary 6.5, Table 2 and Corollary 6.11
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I check_split.py > check_split.log` (standard library)
- Size: 2064 bytes
- md5: `654b32208c69422990df1e06824bb4a6`

## `check_split.log`

- Nature: **evidence**
- Supports: output of `check_split.py`; Lemma 6.2 (splitting across a quiet block: 283 cases, 0 mismatches) and the values of Lambda_r and 2/Lambda_r used in Corollary 6.5, Table 2 and Corollary 6.11
- Cited in the paper: not by file name (see "Supports").
- Size: 433 bytes
- md5: `ec7b8d03008483bce86899c0a5a4fb2d`

## `walk_cert.py`

- Nature: **proof**
- Supports: Lemma 7.15 (exact certificates for the U^2 walk with phases, m = 3, 4: 249/512, 251/512, 17/32 for the carry phases on change blocks of length 3; 2957/8192, 13053/32768 for the mixed terms on words of length 5), used in Theorems 7.17 and 7.18
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.119: "...= 4). 8192 32768 The full list (all (g, g), lengths 3?5) is in walk cert.log. Proof. Exhaustive computation (walk cert.py, with the walk of u2walk.py): closure of S under Q0, Q1, then the rows of Qu for every admissible u and every..."
- Run: `python -I walk_cert.py > walk_cert.log` (standard library; imports u2walk.py from the same folder)
- Size: 2015 bytes
- md5: `a8593fcc398a1f16b6bddc5ae4751c70`

## `walk_cert.log`

- Nature: **proof**
- Supports: output of `walk_cert.py`; Lemma 7.15 (exact certificates for the U^2 walk with phases, m = 3, 4: 249/512, 251/512, 17/32 for the carry phases on change blocks of length 3; 2957/8192, 13053/32768 for the mixed terms on words of length 5), used in Theorems 7.17 and 7.18
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.119: "...rd u of length 5, Qu 2957 (m = 3) and 13053 (m = 4). 8192 32768 The full list (all (g, g), lengths 3?5) is in walk cert.log. Proof. Exhaustive computation (walk cert.py, with the walk of u2walk.py): closure of S under Q0, Q1, then th..."
- Size: 6190 bytes
- md5: `e403dc40054863d70ab239a432aded86`

## `walk_cert_check.py`

- Nature: **proof**
- Supports: independent recomputation of Lemma 7.15 (integer-coded states, dense matrix products over Z[x]/(Phi_m)) and the brute-force check of the cancelling pairs of Lemma 7.16 over all 8^L input sequences
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.119: "...Q1, then the rows of Qu for every admissible u and every v S, in exact arithmetic. Independent recomputation (walk cert check.py): integer-coded states, dense products of the walk matrices with entries in Z[x]/(m), |z|2 computed as the no..."
- Run: `python -I walk_cert_check.py > walk_cert_check.log` (standard library)
- Size: 6823 bytes
- md5: `15e3975e54159565ae8ddaf47b633a08`

## `walk_cert_check.log`

- Nature: **proof**
- Supports: output of `walk_cert_check.py`; independent recomputation of Lemma 7.15 (integer-coded states, dense matrix products over Z[x]/(Phi_m)) and the brute-force check of the cancelling pairs of Lemma 7.16 over all 8^L input sequences
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.119: "...|2 computed as the norm zz? (which reduces to a rational integer for m = 3, 4), same bound. All values agree (walk cert check.log). Lemma 7.16 (cancelling pairs, every m). For a path (a sequence of inputs along a word) let A(), B() be the..."
- Size: 2703 bytes
- md5: `ba5350531e85af852b7c0c73ee6e284b`

## `u2walk.py`

- Nature: **module**
- Supports: the U^2 walk with phases of Proposition 7.14 (states, inputs, phases, exact entries in Z[zeta_m]); imported by walk_cert.py and walk_bruteforce_check.py; run alone (python -I u2walk.py 3) it prints norms and block bounds for m = 3
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.119: "...(all (g, g), lengths 3?5) is in walk cert.log. Proof. Exhaustive computation (walk cert.py, with the walk of u2walk.py): closure of S under Q0, Q1, then the rows of Qu for every admissible u and every v S, in exact arithmetic. I..."
- Size: 4759 bytes
- md5: `29224967224383808c974afad88afa0b`

## `pair_search.py`

- Nature: **proof**
- Supports: Lemma 7.16 (cancelling pairs for every m): the search over the 52 states and all words
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.119: "...en Qu 1- 4096 for all words of length 4. Proof. (a), (b): exhaustive search over the 52 states and all words (pair search.py, pair search2.py; independently by brute force over all 8L input sequences in walk cert check.py; 0 failures)..."
- Run: `python -I pair_search.py > pair_search.log` (standard library)
- Size: 3141 bytes
- md5: `c999a330cd8844d6abd3e497b59fd0f1`

## `pair_search.log`

- Nature: **proof**
- Supports: output of `pair_search.py`; Lemma 7.16 (cancelling pairs for every m): the search over the 52 states and all words
- Cited in the paper: not by file name (see "Supports").
- Size: 526 bytes
- md5: `7dd62e3f83b1c6f78de92770d624dddb`

## `pair_search2.py`

- Nature: **proof**
- Supports: Lemma 7.16(a): the carry-phase pairs on change blocks u_0 != u_1 (the layout used in Theorem 7.17)
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.119: "...r all words of length 4. Proof. (a), (b): exhaustive search over the 52 states and all words (pair search.py, pair search2.py; independently by brute force over all 8L input sequences in walk cert check.py; 0 failures). The consequence..."
- Run: `python -I pair_search2.py > pair_search2.log` (standard library; imports pair_search.py from the same folder)
- Size: 1089 bytes
- md5: `54e748a46ac792d75850121ed2970bcf`

## `pair_search2.log`

- Nature: **proof**
- Supports: output of `pair_search2.py`; Lemma 7.16(a): the carry-phase pairs on change blocks u_0 != u_1 (the layout used in Theorem 7.17)
- Cited in the paper: not by file name (see "Supports").
- Size: 762 bytes
- md5: `eb024c8d04a28fb2b9ab5d7430708d83`

## `walk_bruteforce_check.py`

- Nature: **evidence**
- Supports: Proposition 7.14 (the exact walk) against the brute-force U^2 average, rho <= 5, five pairs (g, g', m)
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I walk_bruteforce_check.py > walk_bruteforce_check.log` (standard library; imports u2walk.py)
- Size: 1290 bytes
- md5: `e0d9cae9b674ee0971cdea6bca6b6c1c`

## `walk_bruteforce_check.log`

- Nature: **evidence**
- Supports: output of `walk_bruteforce_check.py`; Proposition 7.14 (the exact walk) against the brute-force U^2 average, rho <= 5, five pairs (g, g', m)
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.119: "...Check (walk bruteforce check.log): the walk agrees with the brute-force average to 2 ? 10-16 for 5, random H and c, and (g, g, m) {(1, 1, 3),..."
- Size: 360 bytes
- md5: `2e1cceb8b806d0ccd08ccc5447fe1930`

## `carry_chain.py`

- Nature: **proof**
- Supports: Lemma 7.23 (the carry chain against the recursion for all n < 2^12, m = 3, 4, 5) and the sets O_m of Table 3
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I carry_chain.py > carry_chain.log` (standard library)
- Size: 3859 bytes
- md5: `cca5f125d58e98b038e39cd7b0ddb5be`

## `carry_chain.log`

- Nature: **proof**
- Supports: output of `carry_chain.py`; Lemma 7.23 (the carry chain against the recursion for all n < 2^12, m = 3, 4, 5) and the sets O_m of Table 3
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.117: "...= {0, 3, 4}, Z(5) = {0, 4}, Z(7) = {0, 1}, Z(9) = {0}, Z(11) = Z(13) = {1}, Z(15) = {2} Table 3: The sets Om (carry chain.log). For m = 3: N = 2j is excluded unless j a + a - 1, and N = 3 ? 2j is excluded iff j a + a - 1 (mod 3). Struc..."
  - goldbach_automatic_III_C2_v1.1_submit p.122: "...hecked against the recursion V (2J) = V (J) + S2V (J - 1), V (2J + 1) = 2SV (J) for all n < 212, m = 3, 4, 5 (carry chain.log). Lemma 7.24 (intervals). Run the transitions of Lemma 7.23 on a word = (0, . . . , -1) with 0 = 0, allowing..."
- Size: 749 bytes
- md5: `85f8a10d40d052cc3672af70959af1ec`

## `modm_params.py`

- Nature: **proof**
- Supports: Lemma 7.24 (the interval lemma, all words of length <= 12) and the constants r(m) of Theorem 7.13 and Table 4
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I modm_params.py > modm_params.log` (standard library; imports carry_chain.py from the same folder)
- Size: 2794 bytes
- md5: `0baaa2955611a3725deec8eba9a2ac64`

## `modm_params.log`

- Nature: **proof**
- Supports: output of `modm_params.py`; Lemma 7.24 (the interval lemma, all words of length <= 12) and the constants r(m) of Theorem 7.13 and Table 4
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.122: "...= [0, ] (because b a + 1) and B = B + 1 = [b + 1, + 1]. In both cases b a + 1. (Checked exhaustively for 12, modm params.log.) Theorem 7.25 (local density). (a) For even n 2m and every r: Vm(n)[r] 3-m(n + 1). (b) Let N = o2j be even a..."
  - goldbach_automatic_III_C2_v1.1_submit p.124: "...? 10-5 4.36 ? 10-6 1.03 ? 10-7 9 673 979 8 3.58 ? 10-5 3.35 ? 10-6 7.95 ? 10-8 12 586 196 Table 4: Constants (modm params.log). For general m: c2(m) = 1 log2 1/(1- 2-2 cos(/m) ) , m = 12 512 1 log2 1/(1 - 2-2 cos(/m) ) , m = c2(m)/450..."
- Size: 1745 bytes
- md5: `774e5ed8100f344673b20f68d702e6ef`

## `local_density.py`

- Nature: **evidence**
- Supports: the numerical minima of the local density after Theorem 7.25 (liminf 1/(2^m - 1); global minima 1/11, 1/23, 1/47)
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I local_density.py 3 20 > local_density.log; then the same with 4 20 and 5 20, appended` (standard library)
- Size: 1993 bytes
- md5: `b32d9de9887d0b06096ca39963cfe173`

## `local_density.log`

- Nature: **evidence**
- Supports: output of `local_density.py`; the numerical minima of the local density after Theorem 7.25 (liminf 1/(2^m - 1); global minima 1/11, 1/23, 1/47)
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.122: "...ically, the lim inf over even n of minr Vm(n)[r]/(n + 1) is 1/(2m - 1) ( 1 , 7 1 1 1 15 , 31 for m = 3, 4, 5; local density.log). The global minima over even n outside Om - 1 are 11 , 1 , 1 (at n = 10, 22, 46), and along n = 2k the minim..."
- Size: 5938 bytes
- md5: `ee3aac9b2fceef37b27fc9ff3dfce4b1`

## `twoap_numerics.py`

- Nature: **evidence**
- Supports: Section 7, Thue-Morse: (1) the density constant K = 3 of Lemma 7.9; (2) the sieve parameters and r = 6690 of Section 7.3.3, r = 1780 of Remark 7.2; (3) the bound |D| <= R of Lemma 7.4 against exact Fourier sums; (4) m_N and the local count of Lemma 7.7; (5) a brute-force count with Omega <= 2
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.116: "...d (n) < + log N/ log y (rather than (F (n)) < + 2 log N/ log y) halves r. The optimisation over (E0, v) is in twoap numerics.py, (2); (2f) recomputes the stated parameters ( rounded up with a margin 0.04, and a margin 0.02 for the o(1) t..."
- Run: `python -I twoap_numerics.py > twoap_numerics.log` (numpy)
- Size: 10038 bytes
- md5: `dd99ea7787284a19ff57099c8418cac7`

## `twoap_numerics.log`

- Nature: **evidence**
- Supports: output of `twoap_numerics.py`; Section 7, Thue-Morse: (1) the density constant K = 3 of Lemma 7.9; (2) the sieve parameters and r = 6690 of Section 7.3.3, r = 1780 of Remark 7.2; (3) the bound |D| <= R of Lemma 7.4 against exact Fourier sums; (4) m_N and the local count of Lemma 7.7; (5) a brute-force count with Omega <= 2
- Cited in the paper:
  - goldbach_automatic_III_C2_v1.1_submit p.112: "...argument gives r = 1780 (twoap numerics.log, (2f), (2g)). Since is linear in the proved U 2 rate c2 of Corollary 3.10, a better certificate lowers r prop..."
  - goldbach_automatic_III_C2_v1.1_submit p.113: "...s /d + 1 , denominators 2q). The level is N /2 instead of N because of the factor 2 in these 2 denominators. (twoap numerics.log, (3): |D(d, c, y)| R(d) checked against exact Fourier sums for N < 212; equality occurs.) Lemma 7.6 (one-side..."
  - goldbach_automatic_III_C2_v1.1_submit p.114: "...2K and (-1)K = 12, then X = 0; for every other even N, X N/20 + O(1), by |mN | 3 for N = 2K (Theorem 2.4). 5 (twoap numerics.log, (4): max |mN | = 0.6 at N = 5 ? 2j, and min X/(N/2) = 0.1000 over 211 N < 212, N = 2K , all sign pairs.) Lem..."
- Size: 3180 bytes
- md5: `66c0aabfe9c690eeb7100784a6aa470c`

## Re-run on 2026-11-30

Every script that has a log of the same name was re-run with `python -I` (CPython 3.10.9, with numpy and scipy) in a copy of this folder, from the folder that contains it, with a time limit of 90 s; the output was compared with the log, ignoring timing fields; the limit for fl_checks.py was 600 s.

- `c2_formula_check.py: matches c2_formula_check.log [38s]`
- `c2_rank.py: matches c2_rank.log [40s]`
- `c2_transfer.py: matches c2_transfer.log [5s] (uses numpy)`
- `caseH_checks.py: matches caseH_checks.log [12s] (uses numpy)`
- `check_split.py: matches check_split.log [5s]`
- `fk_checks.py: matches fk_checks.log [2s] (uses numpy)`
- `fl_checks.py: matches fl_checks.log [164s] (uses numpy)`
- `g3_checks.py: matches g3_checks.log [61s] (uses numpy)`
- `g3_l2n_consts.py: matches g3_l2n_consts.log [42s] (uses numpy)`
- `kappa_limit.py: matches kappa_limit.log [20s] (uses numpy)`
- `l2n_bc21.py: matches l2n_bc21.log [10s] (uses numpy)`
- `l2n_intcert.py: matches l2n_intcert.log [0s] (uses numpy)`
- `l2n_k4rows.py: not finished within 90s (not re-run)`
- `l2n_mixed.py: matches l2n_mixed.log [2s] (uses numpy, scipy)`
- `l2n_pairs.py: matches l2n_pairs.log [2s]`
- `l2n_rate.py: matches l2n_rate.log [3s] (uses numpy)`
- `l2n_struct.py: matches l2n_struct.log [6s] (uses numpy)`
- `l2n_uk.py: not finished within 90s (not re-run) (uses numpy, scipy)`
- `l2n_walk.py: matches l2n_walk.log [2s] (uses numpy)`
- `localmean.py: matches localmean.log [1s] (uses numpy)`
- `rb_chain.py: matches rb_chain.log [0s] (uses numpy)`
- `rb_charcoef.py: matches rb_charcoef.log [2s] (uses numpy)`
- `rb_fw_shifts.py: matches rb_fw_shifts.log [4s]`
- `rb_gauss2.py: matches rb_gauss2.log [1s] (uses numpy)`
- `red_check.py: matches red_check.log [40s] (uses numpy)`
- `rprime_checks.py: matches rprime_checks.log [4s] (uses numpy)`
- `strip.py: matches strip.log [0s]`
- `uH.py: matches uH.log [2s] (uses numpy)`
- `DH/cluster_check.py: matches cluster_check.log [41s]`
- `FL/pow2_check.py: matches pow2_check.log [0s]`

All other files were not re-run.

## Re-run of the files new in version 1.1 (2026-11-30)

The nine scripts with logs that are new in version 1.1 were re-run in the same way (CPython 3.10.9), with a time limit of 1800 s, and the output was compared with the log (line endings ignored).

- `walk_cert.py: matches walk_cert.log [18s]`
- `walk_cert_check.py: matches walk_cert_check.log [89s]`
- `pair_search.py: matches pair_search.log [6s]`
- `pair_search2.py: matches pair_search2.log [15s] (the first four lines are printed by the imported pair_search.py; the log supplied here is the full output)`
- `walk_bruteforce_check.py: matches walk_bruteforce_check.log [2s]`
- `carry_chain.py: matches carry_chain.log [4s]`
- `modm_params.py: matches modm_params.log [0s]`
- `local_density.py: matches local_density.log [7s] (run with the arguments 3 20, 4 20, 5 20; outputs concatenated)`
- `twoap_numerics.py: matches twoap_numerics.log [4s] (uses numpy)`
