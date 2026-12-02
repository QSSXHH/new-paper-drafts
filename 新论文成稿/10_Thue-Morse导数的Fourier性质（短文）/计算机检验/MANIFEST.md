# Ancillary files: A Fourier property of the derivative of the Thue-Morse sequence

Section 7 ("Numerical certificates and checks"): the certified bounds of Theorem 2 are obtained by a grid plus a Lipschitz bound (q2p_certified.py); the other scripts are checks and controls (evidence).

Environment: Python 3 (the re-runs listed at the end used CPython 3.14), standard library only unless stated; run each script with `python -I <script>` from this folder. "proof" = the computation is part of a proof in the paper; "evidence" = numerical evidence or a consistency check, not used in any proof; "module" = helper imported by another script.

Third-party packages needed by some scripts: numpy, sympy.

## `q2p_certified.py`

- Nature: **proof**
- Supports: Section 7, certification of the bounds Lambda(w) (grid + Lipschitz)
- Cited in the paper:
  - tm_derivative_fourier_v1.1 p.5: "...he block method instead puts sup? inside the expectation. 7. Numerical certificates and checks Certification (q2p certified.py). For fixed w and ?, the function x ? ?? |Bw(x)???| is Lipschitz with constant ? ?2L(2L ? 1), since each digi..."
- Run: `python -I q2p_certified.py` (minutes)
- Size: 2298 bytes
- md5: `448266f261939c07f352541d0a28e2e9`

## `q2p_certified_7_10.log`

- Nature: **proof**
- Supports: log of q2p_certified.py for L = 7..10 (table in Section 7)
- Cited in the paper: not by file name (see "Supports").
- Size: 728 bytes
- md5: `0869f4f9d466dc6126c4949f135965e5`

## `deriv_matrix.py`

- Nature: **evidence**
- Supports: Lemma 11: check of the matrix identity against the direct transform
- Cited in the paper:
  - tm_derivative_fourier_v1.1 p.3: "...A1. The outgoing carry ?? has no weight. (The identity was also checked against the direct transform; script deriv matrix.py.) ? Lemma 12. ?(w) ? 2L. Proof. Column ? of Bw(x) is a sum over the 2L digit strings. Each string contributes..."
- Run: `python -I deriv_matrix.py`
- Size: 1877 bytes
- md5: `97545c4390f333f95427c2c00fcda602`

## `q2p_L3_sym.py`

- Nature: **evidence**
- Supports: Section 4: squared moduli of the entries for L = 3 (computer algebra check)
- Cited in the paper:
  - tm_derivative_fourier_v1.1 p.4: "...2 = P (a)P (a?1) and ak + a?k = 2Tk(C), the squared moduli of the entries are (checked with computer algebra, q2p L3 sym.py): w |B00|2 |B10|2 |B01|2 |B11|2 101 (2C ? 1)2 (4C2 + 2C ? 3)2 2(C + 1) 2(C + 1)(4C2 ? 3)2 010 2(C + 1)(4C2 ?..."
- Run: `python -I q2p_L3_sym.py (needs sympy)`
- Size: 1026 bytes
- md5: `d4851f047857990d886b1cb145076cd5`

## `q2p_controls.py`

- Nature: **evidence**
- Supports: Section 7: observed decay and controls (FFT)
- Cited in the paper:
  - tm_derivative_fourier_v1.1 p.5: "...814 0.14908 0.3432 9 218 0.30353 0.1911 0.10448 0.3621 10 219 0.25449 0.1974 ? ? Observed decay and controls (q2p controls.py; supremum over an 8? zero-padded FFT, which by Bernstein?s inequality is within a factor 1.25 of the true sup..."
- Run: `python -I q2p_controls.py`
- Size: 1445 bytes
- md5: `06b10e3f524b651c61c85f6d216169e5`

## `step1_window_l2.py`

- Nature: **evidence**
- Supports: Section 7: short windows
- Cited in the paper:
  - tm_derivative_fourier_v1.1 p.6: "...ut 0.43 for every ?; no decay. ? c = ?1: 0.667; no decay. ? c = 2?/4?odd: about 2?0.26(???/4). Short windows (step1 window l2.py, with j = 2 and W = 16). ? For uniform c, the mean of supt k<2M?? |gc(k + t)|2 is 0.134, 0.075, 0.027, 0.015,..."
- Run: `python -I step1_window_l2.py`
- Size: 2007 bytes
- md5: `b65a7778d28b16fbc33171ef8a78ee5a`

## `u3_check.py`

- Nature: **evidence**
- Supports: Section 7: U^3 exact computation for lambda = 6..13
- Cited in the paper:
  - tm_derivative_fourier_v1.1 p.6: "...ut 0.93; ? shifts with only three random digits below ?: about 0.18; ? c = 2?/2: about 0.18; ? c = 0: 1. U 3 (u3 check.py). Exact computation for ? = 6, . . . , 13 gives a fitted slope ?t??U3 ? 2?0.07?. This is pre-asymptotic; the..."
- Run: `python -I u3_check.py`
- Size: 736 bytes
- md5: `d4c1f35221c4900d65c350b63f441b37`

## Re-run on 2026-11-30

No script was re-run (the scripts need numpy/scipy/mpmath/sympy or a C compiler, or take long).

All other scripts were not re-run.
