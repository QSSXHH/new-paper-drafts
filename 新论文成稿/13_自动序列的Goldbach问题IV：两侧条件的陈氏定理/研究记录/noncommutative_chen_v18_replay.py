from hashlib import sha256
from pathlib import Path
from subprocess import run
import sys


PAPER_SOURCES = {
    "noncommutative_finite_memory_reflected_support.tex":
        "602166272378766d71628ffc76b335294966bb313af4f6667b46e4c5225ce8b5",
    "chen_across_central_non_normal_insertions.tex":
        "e86077096f5e5928c592704fc77f762e2586b4a53596238f2d23ff0cbc488d30",
    "chen_across_multiple_non_normal_insertions.tex":
        "d53f278cb215255f320e01cf3b7095b209963ccf931e43ff77f9279469008972",
}

CHECKS = {
    "v258_noncommutative_support_replay.py":
        "0fe61d010c52550e93040ccb30c713b0579ed7d409117c8a662167fe00935285",
    "v262_central_type_i_replay.py":
        "fe326d7cd32eba419692444bfdc5f49f81784ca4821408832a2d8c52babaa1f4",
    "v262_central_type_ii_replay.py":
        "ea69f9aad7f137421c6a4db16fec7580113d7dd8163b8c39d01cc5ab2d892db4",
    "v263_multiblock_typei_replay.py":
        "89a710fad05c7f0fba68adb7f0e3ab31a32a522f8cbca09ea144670eecfae79d",
    "v263_multiblock_typeii_replay.py":
        "09750f0af35311ed41b35e04b01ca8fca5215bd94e88f48fda51ff27ac596f4f",
}


def verify(path, expected):
    actual = sha256(path.read_bytes()).hexdigest()
    if actual != expected:
        raise RuntimeError(f"SHA-256 mismatch for {path.name}: {actual}")


def main():
    here = Path(__file__).resolve().parent
    workspace = here.parents[2]
    audit_dir = workspace / "研究接手" / "二读"
    for name, expected in PAPER_SOURCES.items():
        verify(here / name, expected)
    for name, expected in CHECKS.items():
        verify(audit_dir / name, expected)
    for name in CHECKS:
        print(f"\n{Path(name).stem}", flush=True)
        run([sys.executable, "-B", "-X", "utf8", str(audit_dir / name)],
            cwd=workspace, check=True)
    print(f"\n{len(CHECKS)} finite replays passed.")


if __name__ == "__main__":
    main()
