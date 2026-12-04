"""Verify the review boundary of the live article 12 core."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parents[2]
SOURCE = next(
    (ROOT / "新论文成稿").glob(
        "12_*/研究记录/核心稿/核心稿_第01至22章_逐偶陈氏与极薄物理片.tex"
    )
)
SECTION = re.compile(r"^\\section\{([^{}]+)\}", re.MULTILINE)
LABEL = re.compile(r"\\label\{([^{}]+)\}")
REFERENCE = re.compile(r"\\(?:ref|eqref|autoref|pageref)\{([^{}]+)\}|\\hyperref\[([^\]]+)\]")
CITATION = re.compile(r"\\cite(?:\[[^\]]+\])?\{([^{}]+)\}")


def command(args, directory):
    completed = run(args, cwd=directory, capture_output=True, text=True,
                    encoding="utf-8", errors="replace")
    if completed.returncode:
        print(completed.stdout[-5000:])
        print(completed.stderr[-5000:])
        completed.check_returncode()
    return completed.stdout


def main():
    raw = SOURCE.read_bytes()
    text = raw.decode("utf-8-sig")
    sections = list(SECTION.finditer(text))
    assert sections[0][1] == "Fixed-target results"
    assert sections[7][1] == "Rosser weights and the fixed-target Chen bound"
    assert sections[8][1] == "Phase-uniform estimates and growing digit constraints"
    core = text[sections[0].start():sections[8].start()]
    assignments = Counter(LABEL.findall(core))
    references = {first or second for first, second in REFERENCE.findall(core)}
    cited = {key.strip() for batch in CITATION.findall(core) for key in batch.split(",")}
    assert all(count == 1 for count in assignments.values())
    assert not references.difference(assignments), references.difference(assignments)
    assert not re.search(r"\\(?:input|include|includegraphics|bibliography)\s*\{", core)

    bibliography = re.search(r"\\begin\{thebibliography\}.*?\\end\{thebibliography\}", text, re.S)[0]
    bibkeys = set(re.findall(r"\\bibitem\{([^{}]+)\}", bibliography))
    assert cited <= bibkeys, cited - bibkeys
    assert "thm:core01-fixed-target" in assignments
    assert "thm:core08-digital-chen" in assignments
    front = text.split(r"\begin{abstract}", 1)[0]
    audited = (front + r"\setcounter{tocdepth}{1}" + "\n" + r"\tableofcontents"
               + "\n" + core + bibliography + "\n" + r"\end{document}" + "\n")

    with TemporaryDirectory(prefix="chen-core12-first-eight-") as directory:
        temp = Path(directory)
        (temp / "audit.tex").write_text(audited, encoding="utf-8", newline="\n")
        for _ in range(3):
            command(["pdflatex", "-halt-on-error", "-file-line-error",
                     "-interaction=nonstopmode", "audit.tex"], temp)
        log = (temp / "audit.log").read_text(encoding="utf-8", errors="replace")
        errors = [line for line in log.splitlines()
                  if re.search(r"Overfull|undefined references|multiply defined|Citation .*undefined", line, re.I)]
        assert not errors, errors
        output = command(["pdftotext", "-layout", "audit.pdf", "-"], temp)
        info = command(["pdfinfo", "audit.pdf"], temp)
        page_count = int(re.search(r"^Pages:\s*(\d+)", info, re.M)[1])
        aux = (temp / "audit.aux").read_text(encoding="utf-8", errors="replace")
        theorem_pages = []
        for key in ("thm:core01-fixed-target", "thm:core08-digital-chen"):
            number, page = re.search(
                r"\\newlabel\{" + re.escape(key) + r"\}\{\{([\d.]+)\}\{(\d+)\}", aux
            ).groups()
            page = int(page)
            rendered = " ".join(output.split("\f")[page - 1].split())
            assert f"Theorem {number}" in rendered
            theorem_pages.append((number, page))

    print("Live TeX SHA-256:", sha256(raw).hexdigest())
    print("Eight sections:", len(assignments), "labels,", len(references), "distinct references")
    print("Public bibliography keys:", ", ".join(sorted(cited)))
    print("Review extraction:", page_count, "pages,", theorem_pages)
    print("This check verifies the dependency boundary and compilation.")


if __name__ == "__main__":
    main()
