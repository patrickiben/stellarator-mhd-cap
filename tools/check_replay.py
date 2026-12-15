"""Check a complete v1.1 transcript and the exit status from the replay.
This checks coverage. It cannot authenticate a transcript or verify the analysis.
"""
import argparse
from pathlib import Path
from decimal import Decimal
import re


def check(text, status):
    if status != 0:
        raise ValueError("Nonzero replay status")
    lines = [x.strip() for x in text.splitlines() if x.strip()]
    if len(lines) < 2 or "ALL 3 TRACKS REPLAYED AND VERIFIED CLEANLY (EXIT 0)!" != lines[-2]:
        raise ValueError("Missing final success record")
    expected = ["[MANIFEST PRE-REPLAY] 45/45 OK."]
    for track in ("Rational", "mpfr_cmp_q"):
        for profile, count in (("straight_1e4", 9), ("straight_2e4", 9), ("curved_1e4", 13)):
            expected.extend((
                f"Witness: scratch/witness_{profile}.txt",
                "contraction",
                f"[NK-6] Lean 4 Cross-Track Exact {track} Gates: ALL {count} GATES PASSED!",
            ))
    expected.append("[MANIFEST POST-REPLAY] 45/45 OK.")
    observed = []
    for line in lines:
        if line.startswith(("Witness:", "[NK-6]")) or (line.startswith("[MANIFEST ") and "OK." in line):
            observed.append(line)
        if "GLOBAL LINEARIZED CONTRACTION" in line:
            m = re.fullmatch(r"==> GLOBAL LINEARIZED CONTRACTION kappa_0 <= ([0-9]+\.[0-9]+) < 1", line)
            if not m or Decimal(m[1]) >= 1:
                raise ValueError("Invalid v1.1 contraction line")
            observed.append("contraction")
    if observed != expected:
        raise ValueError("Missing, reordered or repeated coverage records")
    source = Path(__file__).resolve().parents[1] / "public_kit/lean4/StellaratorProof.lean"
    names = re.findall(r"^#print axioms (\S+)", source.read_text(), re.MULTILINE)
    actual = re.findall(r"'([^']+)' depends on axioms:", text)
    if len(names) != 30 or len(set(names)) != 30 or sorted(actual) != sorted(names):
        raise ValueError("Lean inventory mismatch")


def controls(text):
    case = "Witness: scratch/witness_straight_1e4.txt"
    tests = [(text, 2), (text.replace(case, "", 1), 0), (text.replace(case, case+"\n"+case, 1), 0),
             (text.replace("ALL 13 GATES", "ALL 9 GATES", 1), 0),
             (text.replace("depends on axioms:", "missing:", 1), 0),
             (text.replace("45/45", "44/45", 1), 0), (text[:len(text)//2], 0)]
    for bad in ("1.00000", "2.59708"):
        tests.append((re.sub(r"kappa_0 <= [0-9.]+ < 1", "kappa_0 <= "+bad+" < 1", text, count=1), 0))
    for idx, pair in enumerate(tests):
        try:
            check(*pair)
        except ValueError:
            continue
        raise ValueError(f"Failed negative control {idx}")
    print(f"{len(tests)} negative controls rejected.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("log", type=Path)
    parser.add_argument("--status", required=True, type=int, help="Exit code captured from the replay")
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()
    text = args.log.read_text(encoding="utf-8")
    try:
        check(text, args.status)
        print("v1.1 coverage complete. Both manifests, six case checks and 30 Lean reports present.")
        if args.selftest:
            controls(text)
    except ValueError as exc:
        raise SystemExit(f"Check failed. {exc}")
