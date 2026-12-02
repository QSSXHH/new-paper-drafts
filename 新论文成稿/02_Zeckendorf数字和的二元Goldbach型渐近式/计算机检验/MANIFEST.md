# Ancillary files: A binary Goldbach-type asymptotic for the Zeckendorf sum of digits

Appendix A ("Numerical data") reports exact integer computations (and one 50-digit check and one floating-point FFT). They illustrate the structure of the reflection and the asymptotic; they are not used in the proofs.

Environment: Python 3 (the re-runs listed at the end used CPython 3.14), standard library only unless stated; run each script with `python -I <script>` from this folder. "proof" = the computation is part of a proof in the paper; "evidence" = numerical evidence or a consistency check, not used in any proof; "module" = helper imported by another script.

Third-party packages needed by some scripts: numpy, mpmath.

## `zeck_goldbach_numerics.py`

- Nature: **evidence**
- Supports: Appendix A: counts and ratios for the main theorem
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I zeck_goldbach_numerics.py`
- Size: 4594 bytes
- md5: `e82fe0d001fad6d7231a73a81365a9b1`

## `zeck_goldbach_numerics.log`

- Nature: **evidence**
- Supports: log of zeck_goldbach_numerics.py
- Cited in the paper: not by file name (see "Supports").
- Size: 1834 bytes
- md5: `9dffe341617f9273ff36df55e74aca33`

## `zeck_structure.py`

- Nature: **evidence**
- Supports: Appendix A.1: structure of the reflection D(y)=z(y)+z(F_K-1-y)
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I zeck_structure.py`
- Size: 5987 bytes
- md5: `75a8fe07f5e064a55e49b7b97c5187a4`

## `zeck_paper_checks.py`

- Nature: **evidence**
- Supports: Appendix A.2-A.4: the checks of the lemmas (50-digit check, FFT)
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I zeck_paper_checks.py`
- Size: 8034 bytes
- md5: `f4ab778ea29ca6de0f3ea5a0e60bbcc2`

## Re-run on 2026-11-30

No script was re-run (the scripts need numpy/scipy/mpmath/sympy or a C compiler, or take long).

All other scripts were not re-run.
