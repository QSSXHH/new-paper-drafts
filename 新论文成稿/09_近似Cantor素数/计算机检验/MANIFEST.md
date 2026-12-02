# Ancillary files: Approximate Cantor primes

Proposition 10 (the computer-assisted saving delta1 = 0.0941, which gives the range 0.5150) rests on a rigorous certificate: interval enclosures (mpmath iv) and an exact integer verification of T v <= rho v. The theorem without computer assistance (range 0.5114) does not use it. The other scripts are numerical evidence. Paths printed in the paper as "scripts/..." and "../scripts/..." refer to the two script folders of the authors; here all files are in one folder.

Environment: Python 3 (the re-runs listed at the end used CPython 3.14), standard library only unless stated; run each script with `python -I <script>` from this folder. "proof" = the computation is part of a proof in the paper; "evidence" = numerical evidence or a consistency check, not used in any proof; "module" = helper imported by another script.

Third-party packages needed by some scripts: numpy, mpmath (the certificate tree_cert.py needs mpmath).

## `tree_cert.py`

- Nature: **proof**
- Supports: Proposition 10: the rigorous certificate rho <= 5.2882018, max v/min v <= 1.32940 (N = 311) and rho <= 5.2881917 (N = 312); cited as "independent, by a second reader"
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I tree_cert.py (needs mpmath)` (minutes)
- Size: 3836 bytes
- md5: `d88f4b6e1cab7f1001e70b7b59b17a92`

## `tree_cert.log`

- Nature: **proof**
- Supports: log of tree_cert.py
- Cited in the paper: not by file name (see "Supports").
- Size: 2650 bytes
- md5: `98ce0dd74ea71895b92f9346c58e6342`

## `delta_tree.py`

- Nature: **evidence**
- Supports: Proposition 10: power iteration in double precision (finds v; N = 34..311); Remark 11, F(K)^{1/K}
- Cited in the paper:
  - approx_cantor_primes_v2.2 p.8: "...0 with T v ? ?v we get T n1 ? ?n (max v/ min v). The numbers. ? Power iteration in double precision (scripts/delta tree.py) produces such a v at N = 311. The values for N = 34, . . . , 311 decrease from 5.3246 to 5.2882. ? Rigorous..."
- Run: `python -I delta_tree.py`
- Size: 2921 bytes
- md5: `903e59ef55dfb1029bda96b59f7bf654`

## `delta_tree.log`

- Nature: **evidence**
- Supports: log of delta_tree.py
- Cited in the paper:
  - approx_cantor_primes_v2.2 p.8: "...l growth of F (K) is much smaller than the adversarial bound: F (K)1/K is 4.13, 4.19, 4.24 at K = 10, 12, 14 (delta tree.log). The target 4K corresponds to ? = 0.158. Going beyond ?1 needs arithmetic input on which preimage is exclude..."
- Size: 1071 bytes
- md5: `5fd0da05c3c635a37be0d8293a36c0fc`

## `beta_delta.py`

- Nature: **evidence**
- Supports: Section 1: ranges for larger savings (0.5416, 0.5615, 0.5583)
- Cited in the paper:
  - approx_cantor_primes_v2.2 p.3: "..., the ranges become 0.5013 in (i) and 0.5150 in (ii). A larger saving would give the following ranges (script beta delta.py): ? ? = 0.158: ? < 0.5416 with the profile of (ii), and 0.5615 if one also uses Montgomery?s 3/(2 ? ?) for ?..."
- Run: `python -I beta_delta.py`
- Size: 793 bytes
- md5: `12ee3baa1ff6b366272eaefaa27e748b`

## `beta_delta.log`

- Nature: **evidence**
- Supports: log of beta_delta.py
- Cited in the paper: not by file name (see "Supports").
- Size: 853 bytes
- md5: `aa0d44fb093ffda0babfc040fabc93ac`

## `beta_v2.py`

- Nature: **evidence**
- Supports: Table 2: thresholds by grid search and bisection (agree with closed forms)
- Cited in the paper:
  - approx_cantor_primes_v2.2 p.10: "....51140 5/12 0.4870 0.4870 Table 2. Thresholds for ?, found by grid search plus bisection over (?, u) (scripts/beta v2.py). They agree with the closed forms 5/(12 ? 10?0), 5/(12 ? 24?0), 4/(9 ? 18?0) and 5/(12 ? 20?0). In a profile..."
- Run: `python -I beta_v2.py`
- Size: 2690 bytes
- md5: `69cfd70ddeff7b134b97cef5f894bc25`

## `beta_v2.log`

- Nature: **evidence**
- Supports: log of beta_v2.py (also the grid check over u)
- Cited in the paper:
  - approx_cantor_primes_v2.2 p.9: "...? ? 1 2 require ?(1 + ?) + 2? < 1, which follows from the hypotheses. ? For a grid check over u ? [0, ?], see beta v2.log. Since now log T ? ? log x, Landau?s region at height T gives only a constant factor. Instead, (I2?) gives th..."
- Size: 2026 bytes
- md5: `794219d5281755fdcb76d9b053822cbf`

## `linf_check.py`

- Nature: **evidence**
- Supports: Table 1: Lemma 1 computed exactly over all characters (FFT)
- Cited in the paper:
  - approx_cantor_primes_v2.2 p.9: "....074 ? Table 1. Lemma 1, computed exactly over all characters by FFT of the discretelog histogram (../scripts/linf check.py). An independent recomputation with a different parametrisation agrees digit for digit, and gives 0.0412 at k..."
- Run: `python -I linf_check.py`
- Size: 2401 bytes
- md5: `1e8c7bf03abfd32fcab5aedb70ff1b67`

## `linf_check.log`

- Nature: **evidence**
- Supports: log of linf_check.py
- Cited in the paper: not by file name (see "Supports").
- Size: 1916 bytes
- md5: `fa9e6068623cf2d2fce371a0072b1a16`

## `tail_count.py`

- Nature: **evidence**
- Supports: Section 8, prime counts for m = 15
- Cited in the paper:
  - approx_cantor_primes_v2.2 p.9: "...= 15. Negative control: the conductor-3 character has ratio 1 for every k. Prime counts. ? m = 15 (../scripts/tail count.py; Q = 315, 429698 primes in (Q, 3 2 Q)). The ratio of actual to expected count is 0.9996, 0.9995, 0.9995, 1.00..."
- Run: `python -I tail_count.py`
- Size: 1052 bytes
- md5: `9e90bc214f51602bc90fd579d2a49a98`

## `tail_count.log`

- Nature: **evidence**
- Supports: log of tail_count.py
- Cited in the paper: not by file name (see "Supports").
- Size: 884 bytes
- md5: `4d287779af323d2b724e426bedc31628`

## Re-run on 2026-11-30

No script was re-run (the scripts need numpy/scipy/mpmath/sympy or a C compiler, or take long).

All other scripts were not re-run.
