"""Replay the frozen paper 12 dependency comparison used in v0.99."""
from hashlib import sha256
from pathlib import Path
from runpy import run_path


PARSER_PATH = Path("chen-claude-team/agents/Q1_p12_quantifiers/dep_graph.py")
PROJECT = Path("新论文成稿/12_Ostrowski进位谱隙与共振")
SOURCES = (
    (
        PROJECT / "研究记录/chen_exact_rosser_proof_v0.63.tex",
        "2889d83535e0a7c35db37aa67f8ecb97b5b10d736c368d559c6a549c3caf9fad",
    ),
    (
        PROJECT / "chen_exact_rosser_proof_v0.98.tex",
        "eae80b481d5d72e1c9b8c8ab45955f597800295934a55aa07d736b9a0fa26b6a",
    ),
)
MAIN = ("cor:chen-cap-density",)
REFLECTION = ("thm:cap-marker-density-reflection",)
RESONANT = (
    "thm:chen-composite-outer-dispersion",
    "thm:chen-nested-cofactor-dispersion",
    "thm:chen-resonant-lattice",
    "prop:chen-linear-rosser",
    "prop:chen-linear-switches",
    "sec:chen-periodic-power-arcs",
)
FIXED_POWER = r"\subsection{A uniform fixed-power linear scale}"


def closure(lines, blocks, targets, include_fixed_power=False):
    owners = {}
    for i, block in enumerate(blocks):
        for label in block["labels"]:
            owners.setdefault(label, i)
    pending = [owners[label] for label in targets]
    if include_fixed_power:
        start = lines.index(FIXED_POWER) + 1
        end = next(
            i for i in range(start, len(lines))
            if lines[i].startswith(r"\subsection{")
        )
        pending.extend(
            i for i, block in enumerate(blocks) if start <= block["start"] <= end
        )
    chosen = set()
    while pending:
        i = pending.pop()
        if i in chosen:
            continue
        chosen.add(i)
        pending.extend(owners[label] for label in blocks[i]["refs"])
    ordered = [blocks[i] for i in sorted(chosen)]
    payload = tuple(
        "\n".join(lines[block["start"] - 1 : block["end"]]) for block in ordered
    )
    count = len(ordered)
    labels = len(set().union(*(block["labels"] for block in ordered)))
    lines_used = sum(block["end"] - block["start"] + 1 for block in ordered)
    return payload, (count, labels, lines_used)


def main():
    root = next(
        p for p in Path(__file__).resolve().parents if (p / PARSER_PATH).is_file()
    )
    blocks_of = run_path(str(root / PARSER_PATH))["blocks_of"]
    revisions = []
    for rel, expected in SOURCES:
        source = root / rel
        if not source.is_file():
            archive = root / "研究归档/第12篇历版"
            source = archive / rel.relative_to(PROJECT)
        data = source.read_bytes()
        assert sha256(data).hexdigest() == expected, rel
        lines = data.decode("utf-8").splitlines()
        revisions.append((lines, blocks_of(lines)))
        print(rel.name, expected)
        for heading in (FIXED_POWER,):
            print(f"  {heading} starts at line {lines.index(heading) + 1}")
    for name, targets, explicit, expected in (
        ("Fixed-modulus theorem, literal references", MAIN, False, (37, 83, 5584)),
        ("Plus the prose reflection dependency", MAIN + REFLECTION, False, None),
        ("Resonant packet with explicit fixed-power subsection", MAIN + REFLECTION + RESONANT, True, None),
    ):
        old, new = [closure(*revision, targets, explicit) for revision in revisions]
        assert old == new, name
        if expected is not None:
            assert old[1] == expected, name
        print(name, "identical blocks/labels/lines", old[1])
    print("A reference ledger; human review is required for unlabelled prose dependencies.")


if __name__ == "__main__":
    main()
