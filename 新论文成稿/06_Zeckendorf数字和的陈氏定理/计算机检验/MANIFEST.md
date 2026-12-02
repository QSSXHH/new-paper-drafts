# Ancillary files: Chen's theorem for the Zeckendorf sum of digits

Appendix B ("Numerical checks") collects exact checks of the lemmas (integer or rational arithmetic) and the counts of the main theorem for N <= 1e6. The paper states that they are not part of the proofs.

Environment: Python 3 (the re-runs listed at the end used CPython 3.14), standard library only unless stated; run each script with `python -I <script>` from this folder. "proof" = the computation is part of a proof in the paper; "evidence" = numerical evidence or a consistency check, not used in any proof; "module" = helper imported by another script.

Third-party packages needed by some scripts: numpy.

## `zeck_B2_checks.py`

- Nature: **evidence**
- Supports: Appendix B.1 (checks for Section 3)
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I zeck_B2_checks.py`
- Size: 5015 bytes
- md5: `d4de89ad5526432e763e3c15a628715d`

## `zeck_B2_adversarial.py`

- Nature: **evidence**
- Supports: Appendix B.1 (adversarial checks A1-A4 for Section 3)
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I zeck_B2_adversarial.py`
- Size: 8764 bytes
- md5: `4c97568b7bcbe3a3a189be7258dd84b0`

## `zeck_assembly_1_checks.py`

- Nature: **evidence**
- Supports: Appendix B.2, checks C1-C3 for Section 4
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I zeck_assembly_1_checks.py`
- Size: 10700 bytes
- md5: `7b9193955dfaaff5925cfd833e456ac3`

## `zeck_assembly_1_checks.log`

- Nature: **evidence**
- Supports: log of zeck_assembly_1_checks.py
- Cited in the paper: not by file name (see "Supports").
- Size: 2515 bytes
- md5: `3e39728553fe032cec0d078f31939b3e`

## `zeck_assembly_2_checks.py`

- Nature: **evidence**
- Supports: Appendix B.3, checks C4-C5 for Section 5
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I zeck_assembly_2_checks.py`
- Size: 7727 bytes
- md5: `01965def1633ddbb1ba9b95d5ef0a8de`

## `zeck_assembly_2_checks.log`

- Nature: **evidence**
- Supports: log of zeck_assembly_2_checks.py
- Cited in the paper: not by file name (see "Supports").
- Size: 2037 bytes
- md5: `8ed1614d8036a2329e857b1f4d6bb6df`

## `twf_checks.py`

- Nature: **evidence**
- Supports: Appendix B.4, check W1/N1 for Section 6
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I twf_checks.py`
- Size: 2539 bytes
- md5: `fc255b73ba824aafa7f5b9156c8cbc8a`

## `twf_checks2.py`

- Nature: **evidence**
- Supports: Appendix B.4, checks N2-N3
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I twf_checks2.py`
- Size: 6712 bytes
- md5: `72734bbbb1c9ca320f8745fe8edcc0d6`

## `twf_checks2b.py`

- Nature: **evidence**
- Supports: Appendix B.4, adversarial cases
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I twf_checks2b.py`
- Size: 1591 bytes
- md5: `dc118f09d031bf82ce72c71a5a8f4232`

## `v13_typeII_checks.py`

- Nature: **evidence**
- Supports: Appendix B.5, checks C1-C6 for Section 7
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I v13_typeII_checks.py` (seconds)
- Size: 11771 bytes
- md5: `83a268ae843cd70738229b79f62a6cf0`

## `v13_typeII_checks.log`

- Nature: **evidence**
- Supports: log of v13_typeII_checks.py (B.5.1 Results)
- Cited in the paper: not by file name (see "Supports").
- Size: 1049 bytes
- md5: `45f6346082a0f99c563b0fb84a8374e7`

## `v13_chen_numerics.py`

- Nature: **evidence**
- Supports: Appendix B.6: counts N(N), N_a(N), independence ratio
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I v13_chen_numerics.py` (minutes)
- Size: 9625 bytes
- md5: `bfb09c2c46d7ce7c0c5857d1e3375728`

## `v13_chen_numerics.log`

- Nature: **evidence**
- Supports: log of v13_chen_numerics.py (B.6.1 Results)
- Cited in the paper: not by file name (see "Supports").
- Size: 12127 bytes
- md5: `9cd1fa35443de059d149a1cd1461e01e`

## Re-run on 2026-11-30

Scripts that use only the standard library and have a log of the same name were re-run with `python -I` (CPython 3.14) in a copy of this folder; the output was compared with the log, ignoring timing fields.

- `v13_chen_numerics.py: re-run on 2026-11-30: matches v13_chen_numerics.log [1s]`
- `v13_typeII_checks.py: re-run on 2026-11-30: matches v13_typeII_checks.log [2s]`

All other scripts were not re-run.
