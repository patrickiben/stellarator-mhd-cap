# Reproduce the three stellarator certificates

For a first look, [check for Linux runs](https://github.com/patrickiben/stellarator-mhd-cap/actions/workflows/replay.yml). To test the result yourself, choose a question.

| Question | Where to start |
| --- | --- |
| Can I rerun the published calculations? | [Run all three tracks](#run-all-three-tracks) on a fresh checkout. |
| Can I recreate the numerical inputs? | [Regenerate the trial profiles](#regenerate-the-trial-profiles) with NumPy. |
| Do the bounds imply an equilibrium? | [Inspect the analytic assumptions](#inspect-the-analytic-assumptions) and try to falsify a specific step. |

[Two recorded Mac runs](reproduction/mac-arm64-2026-12-15/README.md) show the expected outputs and a failed control. [The Linux replay](https://github.com/patrickiben/stellarator-mhd-cap/actions/runs/49499425064) used the archived trials.

**Using the offline archive?** Open START_HERE.html and keep the folders together. For the proof, work from a disposable copy of the extracted root. Skip the Git commands in the shell blocks below and verify the release checksum first. The manifest checks, toolchain and replay commands are the same.

## Run all three tracks

Start in an empty working directory. Use Bash on Linux or macOS. Install Git, Python 3 (3.12 or newer recommended), a C11 compiler, GMP and MPFR development files, and [Elan](https://lean-lang.org/doc/reference/latest/Build-Tools-and-Distribution/Managing-Toolchains-with-Elan/). The main replay uses the Python standard library. It needs neither NumPy nor Mathlib.

* On Ubuntu, use `sudo apt-get update` followed by `sudo apt-get install git python3 clang libgmp-dev libmpfr-dev`.
* On macOS, use the Xcode Command Line Tools and `brew install python gmp mpfr`.

```bash
git clone https://github.com/patrickiben/stellarator-mhd-cap.git
cd stellarator-mhd-cap
elan toolchain install leanprover/lean4:v4.35.0
(cd public_kit/lean4 && lake --version)
```

Confirm that Lake reports Lean 4.35.0. A quick Python check should print four `SELFTEST PASS` lines. Omit `--selftest` to evaluate all three cases using only Python.

```bash
(cd public_kit && python3 -B exact_rational/cert_3d_stellarator_full_dyadic.py --selftest)
```

For the full replay, stay at the repository root. The block creates a fresh log outside the checkout and stops on error. Use a disposable checkout because the script cleans the local Lake build.

```bash
(
  set -euo pipefail
  run_dir="$(mktemp -d)"
  echo "Logs are in $run_dir"
  git rev-parse HEAD | tee "$run_dir/commit.txt"
  test "$(git rev-parse HEAD:public_kit)" = b0dda2e44a902ecf7cc2cb8b2443322dce0e3b19
  cd public_kit
  if command -v sha256sum >/dev/null 2>&1; then
    check=(sha256sum -c)
  else
    check=(shasum -a 256 -c)
  fi
  echo '32f4fe8d900753be665a3239bac07e96536fef2b5c66a489e1b3c83eb50334c6  MANIFEST.sha256' | "${check[@]}" -
  "${check[@]}" MANIFEST.sha256
  status=0
  PYTHONUNBUFFERED=1 bash ./replay_all.sh 2>&1 | tee "$run_dir/replay.log" || status=$?
  python3 -IB ../tools/check_replay.py "$run_dir/replay.log" --status "$status" --selftest
)
```

The Git tree and manifest above identify the v1.1 kit from [commit 8853f60](https://github.com/patrickiben/stellarator-mhd-cap/tree/8853f600ea90381510005593262b6d6441015c68/public_kit). The [Zenodo deposit](https://doi.org/10.5281/zenodo.24992541) preserves the kit. The helper and workflow live outside it.

**A misleading line on failed inputs.** The frozen Python and MPFR programs append a literal “< 1” to the NK-3 message before checking the comparison. A deliberately changed profile produced the contradictory text “2.59708 < 1” and correctly failed with exit 2. Discard failed runs even if that line looks favorable.

**What success looks like.** Require a zero exit status, both manifest checks at 45/45 and the final `ALL 3 TRACKS REPLAYED AND VERIFIED CLEANLY` line in your new log. The two numerical implementations share the trial profiles and analytic estimates. For each track, look for the following counts at `[NK-6]`.

| Trial profile under `public_kit/scratch/` | Geometry | Python dyadic | C with MPFR |
| --- | --- | ---: | ---: |
| `witness_straight_1e4.txt` | Straight, ε = 0.0001 | 9 | 9 |
| `witness_straight_2e4.txt` | Straight, ε = 0.0002 | 9 | 9 |
| `witness_curved_1e4.txt` | Curved shell, ε = κ = 0.0001 | 13 | 13 |

The [Linux workflow](.github/workflows/replay.yml) also checks case order and all 30 named Lean axiom reports. To run it on a fork, enable Actions and choose **Replay stellarator proof → Run workflow**.

The [coverage check](tools/check_replay.py) requires the process status, a complete transcript and both sets of named comparisons. It also tests nine deliberately corrupted inputs. It cannot authenticate an arbitrary transcript. The [constant comparison](tools/check_constants.py) parses the three sources and recomputes the six rational inequalities without executing any kit code.

## Regenerate the trial profiles

A trial profile is a finite approximation used as a starting point for rigorous bounds. The optional [helper](tools/regenerate.py) copies only the pinned [generator](public_kit/scratch/gen_witness_3d.py) into a fresh working directory. It compares the outputs with the published hashes after generation. It never copies archived profiles into the new kit.

From the repository root, the commands below install NumPy in a temporary environment. An exact match used CPython 3.14.7, NumPy 2.5.1 and Apple Accelerate on arm64 macOS. Use Python 3.12 or later for this optional step. Ubuntu may also require `python3-venv`.

```bash
(
  set -euo pipefail
  work="$(mktemp -d)"
  echo "Logs are in $work"
  python3 -m venv "$work/venv"
  "$work/venv/bin/python" -m pip install numpy==2.5.1
  "$work/venv/bin/python" -IB tools/regenerate.py "$work/regenerated"
  cd "$work/regenerated/public_kit"
  PYTHONUNBUFFERED=1 bash ./replay_all.sh 2>&1 | tee "$work/regenerated/replay.log"
)
```

The generator also emits one experimental file ending in `_uncertified.txt`. It counts toward archive integrity only. **Three cases enter the proof.** The helper builds the replay directory only if all four files match exactly and the remaining inputs pass their hashes. Floating-point libraries can change the generated bytes. If comparison fails, keep `candidate/`, `environment.txt`, `generation.log` and `comparison.txt` under `regenerated/`. Report the difference without replacing any archived data. You can still run the published-input replay separately.

## Inspect the analytic assumptions

The [Python](public_kit/exact_rational/cert_3d_stellarator_full_dyadic.py) and [C](public_kit/mpfr/cert_3d_stellarator_nk_mpfr.c) programs compare enclosures with rational thresholds. Lean rebuilds the [exact rational calculations](public_kit/lean4/StellaratorProof/ExactWitness.lean) and [implications from stated hypotheses](public_kit/lean4/StellaratorProof/MainTheorems.lean). Lean does not read either numerical log or derive every continuum estimate. A shared error in an analytic bound could survive both numerical checks.

A useful independent test is to pick one estimate from the [proof notes](public_kit/docs/PROOF_DOCUMENT.md), derive it from the boundary conditions, then compare the result with both implementations and the number used by Lean. [Report a replication or discrepancy](https://github.com/patrickiben/stellarator-mhd-cap/issues/new/choose) with the commit, platform, tool versions, exact command, case, exit status and first different line or inequality. Remove private paths and identifiers before sharing logs.
