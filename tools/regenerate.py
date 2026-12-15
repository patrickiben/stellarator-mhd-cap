"""Recreate v1.1's trial files without reading any archived witnesses.

Usage: python3 -IB tools/regenerate.py NEW_DIRECTORY
Requires NumPy. Reproducing trial bytes is distinct from proving the theorem.
"""

import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import sys

KIT = Path(__file__).resolve().parents[1] / "public_kit"
GENERATOR = "scratch/gen_witness_3d.py"
PROGRAM_SHA = "7b81a9f9cedb209d36e35ba88c2c1f5b9fabb63f7b322335eb4bb991bbc29010"
MANIFEST_SHA = "32f4fe8d900753be665a3239bac07e96536fef2b5c66a489e1b3c83eb50334c6"
TRIALS = (
    "scratch/witness_straight_1e4.txt",
    "scratch/witness_straight_2e4.txt",
    "scratch/witness_curved_1e4.txt",
    "scratch/witness_curved_eps1e4_kap2e4_uncertified.txt",
)


def checked(path, expected):
    if path.is_symlink() or not path.is_file() or path.resolve() != path:
        raise ValueError(f"Missing or linked file: {path}")
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"Wrong SHA-256: {path}")
    return data


def write_new(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("xb") as stream:
        stream.write(data)
    if path.read_bytes() != data:
        raise ValueError(f"Failed readback: {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path, help="fresh output directory")
    args = parser.parse_args()
    if args.destination.is_symlink():
        parser.error("The output directory cannot be a symbolic link.")
    out = args.destination.expanduser().resolve()
    if out.exists() or KIT in out.parents:
        parser.error("Choose a new directory outside public_kit.")
    program = checked(KIT / GENERATOR, PROGRAM_SHA)
    out.mkdir(mode=0o700)
    stage = out / "candidate"
    write_new(stage / GENERATOR, program)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
    # Run only the pinned public generator, using an isolated Python import path.
    # This separate working directory is not an operating-system sandbox.
    with (out / "environment.txt").open("x") as record:
        subprocess.run(
            [sys.executable, "-IB", "-c",
             "import numpy, platform, sys; print(sys.version); print(platform.platform()); "
             "print(numpy.__version__); numpy.show_config()"],
            env=env, cwd=stage, check=True, stdout=record, stderr=subprocess.STDOUT)
    checked(stage / GENERATOR, PROGRAM_SHA)
    with (out / "generation.log").open("x") as log:
        subprocess.run([sys.executable, "-IB", GENERATOR], env=env, cwd=stage,
                       check=True, stdout=log)
    print((out / "generation.log").read_text(), end="")

    # Only after the child exits do we read the original manifest.
    manifest = checked(KIT / "MANIFEST.sha256", MANIFEST_SHA)
    pinned = {}
    for line in manifest.decode("utf-8").splitlines():
        sha, name = line.split("  ", 1)
        pinned[name] = sha
    if len(pinned) != 45 or pinned[GENERATOR] != PROGRAM_SHA:
        raise ValueError("Unexpected release inventory")
    if {k for k in pinned if k.startswith("scratch/witness_")} != set(TRIALS):
        raise ValueError("Unexpected trial list")
    produced = {p.relative_to(stage).as_posix() for p in stage.rglob("*") if p.is_file()}
    if produced != {GENERATOR, *TRIALS}:
        raise ValueError(f"Generated file set changed: {sorted(produced)}")

    mismatches = []
    with (out / "comparison.txt").open("x") as log:
        for name in TRIALS:
            digest = hashlib.sha256((stage / name).read_bytes()).hexdigest()
            same = digest == pinned[name]
            label = "experimental only" if name == TRIALS[-1] else "published trial"
            line = f"{name} ({label}) match={same} actual={digest} expected={pinned[name]}"
            print(line, file=log)
            print(line)
            if not same:
                mismatches.append(name)
    if mismatches:
        raise ValueError("Byte differences retained in candidate/. "
                         "Check environment.txt and comparison.txt. "
                         "The archived replay is separate.")

    # Populate the checker tree from authenticated source files only. Never
    # replace any generated file, or copy a saved transcript as evidence.
    for name, sha in pinned.items():
        if name not in produced:
            write_new(stage / name, checked(KIT / name, sha))
        checked(stage / name, sha)
    write_new(stage / "MANIFEST.sha256", manifest)
    stage.rename(out / "public_kit")
    print("Exact byte match. Run bash ./replay_all.sh in", out / "public_kit")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        sys.exit(f"Regeneration failed: {exc}")
