# Computer checks for "Goldbach's problem for the Zeckendorf sum of digits with conditions on both summands" (v0.5 draft)

Notation: F_0 = 1, F_1 = 2, F_{j+1} = F_j + F_{j-1}; z(n) is the Zeckendorf sum of digits; E_0(m) is the set of even N for which some
pair of residues (a, a') mod m is not attained by (z(n), z(N-n)) with n odd, 1 <= n < N; kappa_N(n) = z(n) + z(N-n) - z(N).
All counts and all automata are exact integer computations; floating point occurs only in derived statistics (shares, means, variances,
ratios) and in the printed check of the constants of Lemma 4.1. Run every program with `python -I` from this folder.
Statement numbers refer to the v0.5 draft (paper no. 08 of the series).

Each program is marked **proof** (its output is part of the proof of the statement named) or **evidence** (an independent check or a
numerical observation; no proof depends on it).

Environments: Python 3.14.7 (standard library) for all programs except `e0_direct.py`, `numerics_check.py`, `onesided_cert.py`,
`transfer_check.py`, `uf2_bernstein.py`, `uf2_assembly.py`, `twosided_b18.py`, `local_count.py` and `three_primes.py`, which need numpy
(tested with Python 3.10.9, numpy 1.23.5). Largest runs: `e0_quotient_compact.py 8` about 59 min and 3.1 GB (peak working set); `e0_quotient_compact.py 7`
about 13 min and 0.6 GB; `e0_direct.py 6 26000000 12001` about 5 min and 1.2 GB; `uf2_bernstein.py 4 1024 uf2_R.txt 4` about 4 min with
4 worker processes of about 0.5 GB each; everything else is below 1 GB.

## Proposition 1.4: the set E_0(m) for m = 2, ..., 8

| program | run | output | result | role |
|---|---|---|---|---|
| `e0_automaton.py` | `python -I e0_automaton.py m` (m = 2, 3, 4) | `e0_m2.log` ... `e0_m4.log` | 2796 / 7252 / 63407 states; 7 / 32 / 161 elements; largest 28, 232, 28656 = F_21 - 1 | **proof** (m <= 4) |
| `e0_automaton_big.py` | `python -I e0_automaton_big.py 5` | `e0_m5.log` | 261196 states; 781 elements; largest 1346268 = F_29 - 1 | **proof** (m = 5) |
| `e0_quotient.py` | `python -I e0_quotient.py m` (m = 2, ..., 6) | `e0_quotient_m2.log` ... `e0_quotient_m6.log` | quotient by the translations of (Z/m)^2: 1671 / 6877 / 20431 / 71971 / 246219 states; same lists for m <= 5; m = 6: 3446 elements, largest 24157816 = F_35 - 1 (about 4 min) | **proof** (m = 6); evidence for m <= 5 |
| `e0_quotient_compact.py` | `python -I e0_quotient_compact.py 7 3000000`; `python -I e0_quotient_compact.py 8 12000000` | `e0_quotient_m7.log`, `e0_quotient_m8.log` | m = 7: 860431 states; 16430 elements; largest 2971215072 = F_45 - 1 (about 13 min, 0.6 GB). m = 8: 3073048 states, no bad orbit reachable from a cycle; 76290 elements; largest 139583862444 = F_53 - 1 (about 59 min, 3.1 GB) | **proof** (m = 7, 8) |
| `support_dp.py` | `python -I support_dp.py` | `support_dp.log` | exact set of pairs (z(n), z(N-n)), n odd, for one even N (carry automaton with integer values; library); self-test: equal to brute force for all even N <= 3000 | evidence |
| `m8_recheck.py` | `python -I m8_recheck.py` (needs `support_dp.py`, reads `e0_quotient_m8.log`) | `m8_recheck.log` | the 40 largest elements of the list for m = 8 confirmed; 400 random even N < F_60: membership agrees with the list; largest element outside the family F_K - 1 has 50 digits | evidence |
| `e0_automaton_alt.py` | `python -I e0_automaton_alt.py m` (m = 2, ..., 5) | `e0_automaton_alt_m2.log` ... `e0_automaton_alt_m5.log` | separately written automaton: same numbers of states and lists | evidence |
| `e0_direct.py` | `python -I e0_direct.py m 20000000` (m = 2, ..., 5); `python -I e0_direct.py 6 26000000 12001` | `e0_direct_m2.log` ... `e0_direct_m6.log` | direct computation for all even N <= 2*10^7 (m <= 5), <= 2.6*10^7 (m = 6): exactly the same lists | evidence |
| `lc_zeros.py` | `python -I lc_zeros.py m 600000` (m = 2, ..., 5) | `lc_zeros_m2.log` ... `lc_zeros_m5.log` | 5, 30, 159, 778 values in [6, 6*10^5] | evidence |
| `compare_lists.py` | `python -I compare_lists.py` | `compare_lists.log` | the lists of `e0_automaton*`, `e0_automaton_alt.py` and `e0_direct.py` agree for m <= 5: "ALL AGREE" | evidence |

`e0_automaton_big.py` is `e0_automaton.py` with the limit on the number of DFA states raised from 600000 to 3000000. `e0_quotient_compact.py`
is `e0_quotient.py` with compact storage (states as bytes, successors in integer arrays).

How the automaton works (Section 4). The Zeckendorf word of N is read from the most significant digit; the digits of n and n' = N - n are
guessed. The carry pair (D, D') moves by (D, D') -> (D + D' + e, D + e), e = x + y - b, and n + n' = N iff D = 0 at the end; by Lemma 4.1 only
16 carry pairs are live. A state of the deterministic automaton records the last digit of N, (val b, val' b) mod 2, and for each live state
of the nondeterministic automaton the set of residue pairs (z(n), z(n')) mod m. A state is bad if the word read so far is even and the
accepting elements (D = 0, n odd) do not carry all m^2 pairs. E_0(m) is infinite iff a bad state is reachable from a cycle; otherwise all its
elements are listed. In `e0_quotient*.py` all residue sets of a state are translated by a common (u, v) to a canonical form (the least
translate); transitions commute with translations and badness is translation invariant, so the same criterion holds for the quotient.

## Theorem 1.5 (the triangle) and Corollary 1.6 (the family F_K - 1)

| program | run | output | result | role |
|---|---|---|---|---|
| `family_support.py` | `python -I family_support.py 400` | `family_support.log` | exact set S(K) of pairs (z(n), kappa_N(n)), n odd, N = F_K - 1, equals the triangle T(K) for all K <= 400 with N even (266 values) | **proof** (base of the induction for the lower bound; the proof needs K <= 11, i.e. K = 2, 3, 5, 6, 8, 9, 11) |
| `triangle_proof.py` | `python -I triangle_proof.py` (needs `family_support.py`) | `triangle_proof.log` | (U1) shortest paths, weight 2b - x - 2y: no negative cycle, minimum of z(n) - 2 kappa over all K: -1 (K even), 0 (K odd); (U2) weight 4b - 3x - 3y: minimum of Z - 3 kappa for K = 5 mod 6 is 3; (L) T(K) + E contains T(K+6) for 6 <= K <= 1000; top-block parities even | **proof** (upper bound; the exceptional point); (L) is a check of the induction step, which is proved by hand in Section 7 |
| `family_scan.py` | `python -I family_scan.py 30 300` | `family_scan.log` | along the alternating word, for m <= 30 and K <= 300: F_K - 1 in E_0(m) iff the condition of Corollary 1.6; largest K = 8m - 11 (3 does not divide m), 8m - 13 (3 divides m) | evidence |

## Theorem 1.3 (finiteness for every m): checks of the hand proofs of Lemma 5.2, Theorem 5.4 and Theorem 6.2

Lemma 5.2 is stated for a gap >= 4m+3 (the proof uses t <= 2m+1, so 2t+1 <= 4m+3); hence all gaps of N in E_0(m) are <= 4m+2.
Theorem 6.2: Psi(N) = z(N) + sum of floor(gap/2) >= 4m+18 implies N not in E_0(m); with Lemma 6.1 (L = 2 Psi - e) every N in E_0(m)
has at most 8m+34 digits, max E_0(m) < F_{8m+34}. (In `linear_check.py` and `omega_lists.py` the quantity Psi(N) is called Omega.)

| program | run | output | result | role |
|---|---|---|---|---|
| `cover_check.py` | `python -I cover_check.py` (reads `e0_m2.log` ... `e0_m5.log`, `e0_quotient_m6.log`, `e0_quotient_m7.log`) | `cover_check.log` | (A) construction of Theorem 5.4 on 4969 random even N with z(N) >= 4m+1, m = 2..7, all (a, r): 0 failures; (B) construction of Lemma 5.2 on 2455 random even N with a gap >= 4m+3 (261 of them with the gap exactly 4m+3): 0 failures; (C) on the lists of Proposition 1.4: max z(N) = 3, 6, 11, 15, 18, 23 <= 4m, max gap = 4, 8, 10, 11, 16, 17 <= 4m + 2 | evidence |
| `moves_check.py` | `python -I moves_check.py` | `moves_check.log` | local moves (T), (S_1), (S_t) on 20000 random words: valid assignments, values and kappa as claimed, 0 failures | evidence |
| `linear_check.py` | `python -I linear_check.py 1500 18`; `python -I linear_check.py 6000 18 2` | `linear_check.log`, `linear_check_boundary.log` | construction of the proof of Theorem 6.2 implemented literally, every assignment checked from scratch: 24216 random even N with Omega >= 4m+18, m = 2..12 (case (i) 5961, (ii) 5945, (iii) 12310), 0 failures; 7483 random even N with 4m+18 <= Omega <= 4m+20, 0 failures (Remark 6.5) | evidence |
| `omega_lists.py` | `python -I omega_lists.py` (reads the lists of Proposition 1.4, m = 2..8) | `omega_lists.log` | max z(N) = 3, 6, 11, 15, 18, 23, 27; max gap = 4, 8, 10, 11, 16, 17, 22; largest elements 7, 11, 21, 29, 35, 45, 53 digits; max Omega - 4m = -4, -5, -5, -5, -6, -5, -5; L = 2 Omega - e on every element (Remarks 5.5, 6.5) | evidence |

Internal note (to be removed before the folder is made public): the independent checks of the second reading of Sections 5 and 6
(dynamic programming and FFT computation of E_0(m) up to 2^23, exhaustive runs of the constructions for m = 2, 3, the moves, the
triangle theorem with a different parity bookkeeping) are in `V18_review/zf_2R/` (`notes_V18.txt`, `v18_*.py`, `v18_*.log`,
`zf2_lib.py`); those of the second reading of Section 6 (an independent implementation of the construction: 20989 random N and
464074 words for m = 2 exhaustively, 0 failures; an independent check of the list for m = 8) are in `V18_review/zfmax_2R/`. Those of the second reading of Section 8 (the module zfl: an independent re-run of the certificate of Proposition 8.7 with exact rational
expansion on the grids 1024^2, 1200^2, 1536^2, 3072^2, and checks of Proposition 8.4 and Corollary 8.10) are in `V18_review/zfl_2R/`;
the second reading of Section 9 (the module c6b2) is in `V16_review/c6b2_2R/`, and that of Corollary 3.1 (the ternary module) in
`X2_explore/tern_2R/`. They are not copied here.

## Theorem 1.8 (two almost primes for every N): Sections 8 and 9

| program | run | output | result | role |
|---|---|---|---|---|
| `onesided_cert.py` | `python -I onesided_cert.py` | `onesided_cert.log` | blocks of length 6 of the one-sided cocycle: grid 8192^2 maximum 9.147839, Lipschitz margin 0.085061, so sup ||P||_2 <= 9.232899 = (0.89516 phi)^6, c_1 >= 0.2301; recursion checked against direct sums | **proof** (Proposition 8.4) |
| `transfer_check.py` | `python -I transfer_check.py` | `transfer_check.log` | 18 carry pairs, 72 states; transfer product = direct sum for N in {100, ..., 2584} and 4 frequencies, unsigned count N + 1; plain 2-norms of short blocks (for comparison) | evidence (Lemma 8.5) |
| `uf2_R.txt` | (data) | | the 25 x 25 matrix R of Section 8.4, 17 significant digits (rows and columns in the order of Lemma 8.6) | **proof** (input of Proposition 8.7) |
| `uf2_bernstein.py` | `python -I uf2_bernstein.py 4 1024 uf2_R.txt 4` | `uf2_bernstein.log` | trimmed automaton (25 states); grid 1024^2, all 8 words of length 4: max ||R^{-1} B_w R||_2 = 6.123243 at (x, y) next to (0, 0), word 0101; Bernstein factor 1.010854; certified Lambda = 6.189707 (the log prints gamma rounded to 0.974832; the paper uses 0.974833, rounded upwards) | **proof** (Proposition 8.7) |
| `uf2_assembly.py` | `python -I uf2_assembly.py 4 0.974833 uf2_R.txt` | `uf2_assembly.log` | 25 trimmed states, 8 accepting; trimmed product = direct sum (10 values of N up to 28656, 5 frequencies); ||e'R|| = 1.0835, ||R^{-1}a'|| = 2.5153, m_1 m_0 m_1 = 226.4504 (printed 226.45, used as <= 226.46), constant 617.2, final constant < 1025 | **proof** (Lemma 8.6, Theorem 8.8) |
| `twosided_b18.py` | `python -I twosided_b18.py` | `twosided_b18.log` | integer blocks of length 18 at alpha = 0 and 1/2 (all 6765 words, three alignments), rigorous gamma_18 <= 0.97800 and 0.95536, exponents 0.0462 and 0.0949 | evidence (Section 8.5; an independent bound at alpha in {0, 1/2}) |
| `local_count.py` | `python -I local_count.py` | `local_count.log` | X_N(a,a')/N along F_k - 1, F_k and three random N (max deviation from 1/8 down to 0.0001); min over even N in [1000, 2^14) of X_N(a,a')/N = 0.0955 at N = 6764 | evidence (Corollary 8.10) |
| `sieve_dimension.py` | `python -I sieve_dimension.py` | `sieve_dimension.log` | K = 3 (finite part 3.0000 at w1 = 3, w2 -> 3+; tail part 2.4079) | **proof** (Lemma 9.4) |
| `sieve_params.py` | `python -I sieve_params.py` | `sieve_params.log` | eta = 0.0528: E0 = 0.002, v = 1.106, s0 = 36.201, u = 377.72, I = 4.8363, lambda_min = 9.711, lambda = 9.751, lambda + v/eta = 30.698, r = 30; the other rows of Table 1 | **proof** (arithmetic of the proof of Theorem 1.8, Table 1) |
| `p30_numerics.py` | `python -I p30_numerics.py` | `p30_numerics.log` | even N in [2^12, 2^14), all (a,a'), Omega(n), Omega(N-n) <= 2: min count log^2 N / N = 2.771 at N = 6764, (a,a') = (0,1), count 241 | evidence (Remark 9.7) |

## Corollary 3.1 (three primes)

| program | run | output | result | role |
|---|---|---|---|---|
| `three_primes.py` | `python -I three_primes.py` | `three_primes.log` | m_1 = m_2 = m_3 = 3, all 10 multisets of residues, odd N < 2^21: largest odd N without a representation 339; FFT rounding error 9e-8 | evidence (Remark 3.2) |

## Section 10 (numerical observations; heuristic, not used in proofs)

| program | run | output | content | role |
|---|---|---|---|---|
| `kappa_dist.py` | `python -I kappa_dist.py 1500000` | `kappa_dist.log` | distribution of kappa_N(n) over odd n for N = F_K - 1, F_K, F_K + 1 and six random N (seed 1) | evidence |
| `kappa_max.py` | `python -I kappa_max.py 3600000 5` | `kappa_max_m5.log` | maximum of kappa_N along N = F_K - 1 and the missed residue pairs mod 5 | evidence |
| `prime_pairs.py` | `python -I prime_pairs.py 2200000 4`, `... 5` | `prime_pairs_m4.log`, `prime_pairs_m5.log` | prime pairs in the worst residue pair, at N = F_K - 1 and at four random N (seed 7) | evidence |
| `numerics_check.py` | `python -I numerics_check.py` | `numerics_check.log` | second computation of the same data; all counts agree | evidence |

## md5 checksums

```
ca2df204140539981c3e3cfe0808ecb2  compare_lists.log
1ac45484d5fc1d6a6111c8ef31f24435  compare_lists.py
d6d1d94e6efa82cc812746e90d677480  cover_check.log
c2d7dc5f7644c8c97c44bf5607651b60  cover_check.py
ce841d741ba922905e231b616566effd  e0_automaton.py
7085597d838e09a29153b026151daadf  e0_automaton_alt.py
f730a509e3dea6f542f90d83f63f3a90  e0_automaton_alt_m2.log
b4dd81a29cca1688f217f122b519fbaf  e0_automaton_alt_m3.log
cb392f4895797e0cb06ef8d10bf5ed21  e0_automaton_alt_m4.log
dc7080534d83e9a4e6e79cb935d32156  e0_automaton_alt_m5.log
a769fd7a840620cae190310cd6522f02  e0_automaton_big.py
6e7941b9788107985db776d3f085371a  e0_direct.py
e816c33d1adee2e4407f9976f1289831  e0_direct_m2.log
d2bc30b272d7c7e0bd54feae4ba4921b  e0_direct_m3.log
8dd4bd2020bdf5f3282bd257392fcf0e  e0_direct_m4.log
2a4472a08e76e99be6607edcb12329cb  e0_direct_m5.log
a22717d3ea2b3513a31f209933ae00ae  e0_direct_m6.log
5f250958d1b313041935158cfeb08a3d  e0_m2.log
30b1bc16bff28e2f384f57575dcfffb1  e0_m3.log
78d1338650afb4441a36fc09a3c8836d  e0_m4.log
63a78b985f37361f5e1081744d510ce8  e0_m5.log
7e23fb6a83b5cc4dbe4807ff4bb4b094  e0_quotient.py
0465699769181bfbb1c4a464a7870a3d  e0_quotient_compact.py
6d41d2a4d71bba90e53e2cf0f8b58820  e0_quotient_m2.log
c06f45666a32fa401fa1e394216aecbe  e0_quotient_m3.log
a5ac36380aa7359f2eb75e084904613a  e0_quotient_m4.log
78898452a8e6ddb09589d575dc916fc6  e0_quotient_m5.log
428b778a8117a5a8c7514e4a0e266e8f  e0_quotient_m6.log
cc02302ef54a1df9da78f808f09fa147  e0_quotient_m7.log
7ad34f8cc812a3d1c4089b4fdd112a4c  e0_quotient_m8.log
78538e1d3255734ab284e29096c006a5  family_scan.log
f19254f5d7b9861f5faa6adb48c4d0e5  family_scan.py
ca39b7a740bf3c571ab22bd3d5c4e311  family_support.log
024486d6fcbf27f0281f6bda2746d222  family_support.py
17ae15cc16fede889f26fb977db64b3e  kappa_dist.log
7c131d749957005ac2631f05ccba058f  kappa_dist.py
c3ec2d0b689a86ebe90a5fe3f36c0d8b  kappa_max.py
c096a3362954a2a32a35da112151347a  kappa_max_m5.log
8f4dc6b0bec5188731c93f8cd952fde2  lc_zeros.py
7054483eba8940a9246c7007bf69a059  lc_zeros_m2.log
c2c8d8c0c722378832b052f9562bc10d  lc_zeros_m3.log
95d33d1bdeb6f58a24a847857cbedba7  lc_zeros_m4.log
7a537326df8535e9fd9aab43de6b2df9  lc_zeros_m5.log
1c8bf7f0c5d60c386e6ca3f30b27ba41  linear_check.log
35b21cd457c725280791bb223113cd31  linear_check.py
29c1512c4279f144591c64ec7a0341b3  linear_check_boundary.log
0309ca6de022b7029324b0ca366c6bb7  local_count.log
9c029271f6e4ef1374525c27942a5e5c  local_count.py
c432d2d791a45ac898d59d66b76646c8  m8_recheck.log
df3ab63e90ccb016d898a122217ade43  m8_recheck.py
d58f0d47adfad71ceeb44350723955dc  moves_check.log
018172d0c28935ff9ac0acad637013d8  moves_check.py
2225e06b520932b0c4a844e69f11adac  numerics_check.log
cfad4cdd4f1cad2b4f07c82c1da010fb  numerics_check.py
40b4a4c0074f50cd18bd132202a24018  omega_lists.log
c7920c1b2c65140acd0386a72047d902  omega_lists.py
320a35d737ef44a63572e1a469cbee5d  onesided_cert.log
05a3b4a740a7565e0c2a47e3674a10fd  onesided_cert.py
a62bb5c93af7515c26f9ecdff21b3fb5  p30_numerics.log
3fb0df2fa0c95158450c211add021b8a  p30_numerics.py
773a52071e85a1df29a278e844c71c6a  prime_pairs.py
4d8ce5afadca0d0969e847caab9c7705  prime_pairs_m4.log
e7d47204717ed0d74dacdc812b1c2e8a  prime_pairs_m5.log
baacc268b22c50706422b4e3a157bad4  sieve_dimension.log
b174e4d50da71d423b83f2665cb7f59a  sieve_dimension.py
f0fd59e1e930e2d7f97ea9398a569266  sieve_params.log
3da633d00e08cc171efeaab56f4f57ec  sieve_params.py
83ced3f526cfbd678f38ba4e7c9c4e6d  support_dp.log
57cd586ae8c695d3e4d8591b3deaf54d  support_dp.py
c9c248f4cd5e6708d41ec24f586e7c19  three_primes.log
8fefe84087173ae5b3da814b9c42935b  three_primes.py
62d07c01c99d5a3e36cc38efcaddf946  transfer_check.log
de8e964c1d0c53c7e83b23f0d3b77603  transfer_check.py
0b12331157305760860a6f790cf3e2e4  triangle_proof.log
cc4e41995d9ac45b3866c70a83172eb7  triangle_proof.py
6a350b993fa9a6adcb253a173990eb3e  twosided_b18.log
85f751b9ae2ea862c0d91a5e567c185e  twosided_b18.py
9ff8918470deb2b1178a61870a40295d  uf2_R.txt
30aedcffa0c59c74bb5ca49b7d260132  uf2_assembly.log
9c0c9dc21a4f87848cf594965a51c27d  uf2_assembly.py
dd578556436b5799ef583bda7ba13837  uf2_bernstein.log
8ee9912a7cdbd581992a67ca8424f6c4  uf2_bernstein.py
```
