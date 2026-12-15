"""Compare the 31 explicit v1.1 constants and check the six Banach inequalities.

    python3 -IB tools/check_constants.py public_kit

This reads source text only. It cannot verify the numerical enclosures,
prove the continuum assumptions or substitute for compiling the Lean files.
"""

import argparse
import ast
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import re

MANIFEST = "32f4fe8d900753be665a3239bac07e96536fef2b5c66a489e1b3c83eb50334c6"
FIELDS = ("delta0", "kappa0", "L2", "r_ball", "dp_lo", "eta21", "wE21",
          "eta32", "wE32", "eta10", "wE10", "eta11", "wE11")
CASES = (
    ("1a", "G1A", "g1a", "witness_theorem1a", 9),
    ("1b", "G1B", "g1b", "witness_theorem1b", 9),
    ("2", "G2", "g2", "witness_theorem2_curved", 13),
)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sources(root):
    """Read the pinned input files without executing any of them."""
    def read(name, expected):
        path = root / name
        require(path.resolve() == path, f"Unexpected link in {name}")
        data = path.read_bytes()
        require(sha256(data).hexdigest() == expected, f"Wrong SHA-256 for {name}")
        return data.decode("utf-8")

    lock = read("MANIFEST.sha256", MANIFEST)
    hashes = {name: digest for digest, name in
              (line.split("  ", 1) for line in lock.splitlines())}
    names = (
        "exact_rational/cert_3d_stellarator_full_dyadic.py",
        "mpfr/cert_3d_stellarator_nk_mpfr.c",
        "lean4/StellaratorProof/ExactWitness.lean",
        "lean4/StellaratorProof/MainTheorems.lean",
        "lean4/StellaratorProof/ExactRat.lean",
    )
    return [read(name, hashes[name]) for name in names]


def parse_python(source):
    tree = ast.parse(source)
    cls, = [n for n in tree.body if isinstance(n, ast.ClassDef) and n.name == "LeanGate"]
    fields = [n.target.id for n in cls.body if isinstance(n, ast.AnnAssign)]
    require(fields == [f + "_q" for f in FIELDS], "Python field order changed")
    rows = {}
    for node in tree.body:
        if not isinstance(node, ast.Assign) or not isinstance(node.value, ast.Call):
            continue
        call = node.value
        if isinstance(call.func, ast.Name) and call.func.id == "LeanGate":
            key, = node.targets
            require(key.id not in rows and not call.keywords, "Unexpected Python record")
            rows[key.id] = [Fraction(ast.literal_eval(n)) for n in call.args]
    return rows


def parse_c(source):
    body, = re.findall(r"typedef struct \{([^{}]+)\} lean_gate_t;", source)
    fields = re.findall(r"\*(\w+_q)\b", body)
    require(fields == [f + "_q" for f in FIELDS], "C field order changed")
    rows = {}
    for key, row in re.findall(r"const lean_gate_t (\w+) = \{([^{}]+)\};", source):
        tokens = [s.strip() for s in row.split(",")]
        count = 13 if key == "g2" else 9
        require(key not in rows and len(tokens) == 13, "Unexpected C record")
        require(tokens[count:] == ["NULL"] * (13 - count), "Unexpected C padding")
        rows[key] = [Fraction(ast.literal_eval(token)) for token in tokens[:count]]
    return rows


def parse_lean(source):
    rows = {}
    for key, body in re.findall(r"^def (\w+) : \w+ where\n(.*?)^  h_r_pos", source,
                                re.MULTILINE | re.DOTALL):
        entries = re.findall(r"^  (\w+) +:= ExactQ\.mk +(\d+) +(\d+)", body, re.MULTILINE)
        names = [name.removesuffix("_mag") for name, _, _ in entries]
        require(key not in rows and names == list(FIELDS[:len(entries)]),
                "Unexpected Lean field order")
        rows[key] = [Fraction(int(n), int(d)) for _, n, d in entries]
    return rows


def ratios(delta, kappa, curvature, radius):
    """Divide the self-map majorant by r. The slope uses the full L2*r."""
    require(radius > 0 and min(delta, kappa, curvature) >= 0, "Invalid signs")
    ratio = delta / radius + kappa + curvature * radius / 2
    slope = kappa + curvature * radius
    require(ratio < 1, "Self-map inequality is not strict")
    require(slope < 1, "Slope inequality is not strict")
    return ratio, slope


def audit(python_rows, c_rows, lean_rows):
    require(len(python_rows) == len(c_rows) == len(lean_rows) == len(CASES),
            "Expected three cases in each source")
    report = []
    for case, py_key, c_key, lean_key, count in CASES:
        records = (python_rows[py_key], c_rows[c_key], lean_rows[lean_key])
        require(all(len(row) == count for row in records), f"Wrong size for {case}")
        for field, values in zip(FIELDS[:count], zip(*records)):
            require(len(set(values)) == 1, f"Different constants for {case} {field}: {values}")
        row = records[2]
        ratio, slope = ratios(*row[:4])
        report.append(f"Case {case}   {count} matching constants   r={row[3]}   "
                      f"T/r={ratio}   K_lip={slope}")
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kit", type=Path)
    args = parser.parse_args()
    py, c, lean, _, _ = sources(args.kit.resolve(strict=True))
    for line in audit(parse_python(py), parse_c(c), parse_lean(lean)):
        print(line)
    print("All 31 rational constants match. All six strict inequalities hold.")


if __name__ == "__main__":
    try:
        main()
    except (KeyError, OSError, SyntaxError, ValueError, ZeroDivisionError) as exc:
        raise SystemExit(f"Check failed: {exc}") from exc
