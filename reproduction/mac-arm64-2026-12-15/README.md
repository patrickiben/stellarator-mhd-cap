# Two local replays of the v1.1 proof kit

The logs below come from separate runs on the same arm64 Mac on 15 December 2026. Both started from the kit in [commit 8853f60](https://github.com/patrickiben/stellarator-mhd-cap/tree/8853f600ea90381510005593262b6d6441015c68/public_kit). [Run the checks yourself](../../REPRODUCE.md).

| Inputs to `replay_all.sh` | Log | Exit | Wall time |
| --- | --- | ---: | ---: |
| Trial profiles from a clean Git archive | [Published inputs](published-inputs.txt) | 0 | 604.18 s |
| Trial profiles generated from source | [Regenerated inputs](regenerated-inputs.txt) | 0 | 600.06 s |

Both checks include the numerical computations and a clean Lean build. [Published](published-time.txt) and [regenerated](regenerated-time.txt) times from `/usr/bin/time -l` exclude preparation and trial generation. Installed software included CPython 3.14.7, Apple Clang 21.0.0, GMP 6.3.0, MPFR 4.2.2 and Lean 4.35.0 on macOS 27.0.1. NumPy 2.5.1 used Apple Accelerate for trial generation.

## Where the inputs came from

The [regeneration helper](../../tools/regenerate.py) ran on a source tree with the four saved profiles and earlier replay log removed. A separate run of the generator alone used a macOS sandbox that blocked networking and reads of the archived trials, comparison manifest and previous results. These runs shared system libraries. The four generated files from each run matched their corresponding release files byte for byte. See [generator output](generation.txt) and [file hashes](comparison.txt). The experimental fourth file only participates in the integrity check.

The complete replays used the same code, definitions and analytic estimates. Each implementation reported 9, 9 and 13 successful threshold comparisons for the three cases. All 30 named Lean axiom reports appeared. Independent review of the continuum arguments remains necessary.

## Why two different radii appear

At `[NK-4]` each numerical program chooses a radius using its own enclosures. At `[NK-6]` it checks bounds for the fixed rational radius in [ExactWitness.lean](../../public_kit/lean4/StellaratorProof/ExactWitness.lean). To compare the 31 explicit rational entries in Python, C and Lean and recompute the two strict inequalities per case, run this command from the repository root.

```bash
python3 -IB tools/check_constants.py public_kit
```

The [expected output](constants.txt) uses exact fractions. For case 1b the fixed radius is $7.5\times10^{-10}$ and the slope bound at that radius is $7359/8000$. The printed numerical slopes at the larger computed radii differ. This source check does not evaluate the differential equations.

## A test that must fail

Using the same compiled C checker, we supplied two trial files directly, leaving the old successful log in the working directory. This diagnostic mode checks the estimates for one trial and skips the fixed `[NK-6]` comparison. The [original trial run](control-original.txt) passed with exit 0. In a private copy of `witness_straight_1e4.txt` we changed a single digit on line 5.

```text
Original   2 1 9.59493107337364972e-05
Altered    2 1 8.59493107337364972e-05
```

To repeat the control, compile `mpfr/cert_3d_stellarator_nk_mpfr.c` with the flags and libraries in [replay_all.sh](../../public_kit/replay_all.sh), then pass the original file and the altered copy as the first argument in separate invocations. No change to the locked kit is needed.

The [altered trial output](control-altered.txt) ends at `[NK-3]`. **Exit 2** and the [error stream](control-error.txt) show that the checker rejected it. This does not imply that an equilibrium fails to exist.

There is a misleading diagnostic in v1.1. The [C checker](../../public_kit/mpfr/cert_3d_stellarator_nk_mpfr.c#L551-L552) and [Python checker](../../public_kit/exact_rational/cert_3d_stellarator_full_dyadic.py#L338-L339) append `< 1` before checking that inequality. On the altered trial, the C output therefore reads `2.59708 < 1`. The comparison fails as it should. Always check the process exit and both output streams.

## Verify the downloaded records

From this directory, run `shasum -a 256 -c SHA256SUMS` or `sha256sum -c SHA256SUMS`. This checks the downloaded bytes. The [separate Linux run](https://github.com/patrickiben/stellarator-mhd-cap/actions/runs/49499425064) used the published trials. Neither platform constitutes an independent third-party review.
