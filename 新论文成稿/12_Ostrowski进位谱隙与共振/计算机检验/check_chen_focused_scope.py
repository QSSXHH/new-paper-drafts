"""Check which proof text the focused Chen draft inherits from v0.48r1."""

from pathlib import Path
import re


PROJECT = Path(__file__).resolve().parents[1]
FIRST = r"\begin{theorem}\label{thm:positive}"
END = r"\subsection{The rotation colours of an eventually periodic tail}"
BIB = r"\begin{thebibliography}"


def retained_body(text, end_marker):
    start = text.index(FIRST)
    return text[start:text.index(end_marker, start)]


def main():
    full = (PROJECT / "ostrowski_carry_spectral_gap.tex").read_text(encoding="utf-8-sig")
    focused = (PROJECT / "研究记录" / "chen_fixed_target_consolidation.tex").read_text(
        encoding="utf-8-sig"
    )
    retained = retained_body(full, END)
    assert retained_body(focused, BIB) == retained
    for label in (
        "thm:structural-reflected-cubes",
        "thm:all-order-type-one",
        "thm:averaged-reflected-product-moduli-full-square",
        "thm:chen-nested-cofactor-dispersion",
        "thm:chen-true-rosser-prime-phase",
        "cor:zeckendorf-digital-chen",
    ):
        assert r"\label{" + label + "}" in retained, label
    active = re.sub(r"(?m)(?<!\\)%.*$", "", focused)
    labels = set(re.findall(r"\\label\{([^}]+)\}", active))
    refs = set(re.findall(r"\\(?:ref|eqref|pageref|autoref)\{([^}]+)\}", active))
    assert not refs - labels, sorted(refs - labels)
    print(f"Retained proof block matches the original verbatim ({len(retained.splitlines())} lines)")
    print(f"All {len(refs)} distinct explicit reference labels resolve in the focused source")


if __name__ == "__main__":
    main()
