# Where does the plasma end?

Can two ripples in a plasma boundary both be real, or could one be numerical error? Explore the surfaces and check the proof.

**[YouTube tutorial](https://youtu.be/GJ5-mfIPD3U)** · **[Educational companion (PDF)](https://github.com/patrickiben/stellarator-mhd-cap/blob/main/education/teaching/Stellarator_JMP_Companion.pdf)** · [Interactive demo](https://patrickiben.github.io/stellarator-mhd-cap/) · [Chapters and transcript](https://patrickiben.github.io/stellarator-mhd-cap/tutorial/transcript.html)

<a href="https://youtu.be/GJ5-mfIPD3U"><img src="https://raw.githubusercontent.com/patrickiben/stellarator-mhd-cap/main/media/tutorial.png" width="448" alt="Watch Can a Plasma Edge Keep Two Ripples? A Stellarator Proof You Can Check"></a>

**Three explicit 3D equilibria with rigorous error bounds** · Patrick Iben · December 2026

[Read the 57-page paper](paper/main.pdf) · [Run the proof](REPRODUCE.md) · [Try an independent test](VALIDATE.md) · [Offline package](https://github.com/patrickiben/stellarator-mhd-cap/releases/download/open-v1.0.0/stellarator-open.zip) · [Archived verification kit](https://zenodo.org/records/24992541)

A conducting wall has two helical ripples. Inside, a thin current sheet separates plasma from vacuum. **Where can that sheet sit so pressure and magnetic forces balance everywhere?**

A small-perturbation argument can tell us that a solution exists for sufficiently weak ripples. This paper gives three specific walls, a finite formula for each candidate surface, and a rigorous bound on how far an exact solution can be from it. In each specified neighborhood there is exactly one solution in the prescribed symmetry, period and mean class.

**Why this matters.** A plot alone cannot distinguish a genuinely three-dimensional feature from numerical error. The proof shows that two independent waves in each surface survive the error bounds. They cannot both come from a profile that depends on a single helical angle. This gives other solvers a quantitative test on a problem whose boundary is itself unknown.

[![Illustration of a magnified Fourier trial profile with a gold cross-section. Open the interactive explorer.](media/preview.png)](https://patrickiben.github.io/stellarator-mhd-cap/)

## What the bounds say

| Case | Wall amplitude ε | Certified radius in the energy-adapted norm | Pointwise log-radius error at most |
| --- | ---: | ---: | ---: |
| A · periodic cylinder | 0.0001 | 2 × 10⁻¹¹ | 2.69 × 10⁻¹⁰ |
| B · periodic cylinder | 0.0002 | 7.5 × 10⁻¹⁰ | 1.01 × 10⁻⁸ |
| Curved toroidal shell | 0.0001 | 7 × 10⁻¹⁰ | 8.85 × 10⁻⁹ |

The pressure jump is at least **0.124998** in normalized units. The proof fixes the magnetic circulations, period, stellarator symmetry and zero mean log-radius. Each region carries a curl-free field. The curved case has an inner conductor, aspect ratio 10,000 and 5,000 field periods. The results leave dynamical stability, global uniqueness, other periods and practical reactor performance open. [Read the precise hypotheses](paper/main.tex#L155-L188).

### How far from symmetry?

For the toroidal shell, **any** continuously translation-symmetric comparison profile in the paper’s angular coordinates misses the true log-radius somewhere by at least **0.00009880045883**. That is **over 11,000 times** the pointwise error bound on the trial profile. This is a [separate calculation](symmetry/Symmetry-distance.txt) from the paper’s estimates. It measures shape in fixed coordinates, without claiming a new stability result.

Try it with Python 3.10 or later. The first script reads the three archived witnesses. The second derives a conservative lower bound from the [printed theorem inputs](paper/main.tex#L155-L188) alone. Both use only the standard library.

```sh
git clone https://github.com/patrickiben/stellarator-mhd-cap.git
cd stellarator-mhd-cap
python3 -IBS symmetry/distance.py public_kit
python3 -IBS symmetry/two_points.py paper/main.tex
```

[Expected results](symmetry/distances.txt) · [Second calculation](symmetry/second-check.txt) · [Machine-readable coefficients and bounds](symmetry/profiles.json)

## Download and reuse

- [Complete offline research package](https://github.com/patrickiben/stellarator-mhd-cap/releases/download/open-v1.0.0/stellarator-open.zip) · Extract the folder and open `START_HERE.html`. It includes the preprint, source, verification kit, video and transcript.
- [Fourier data only](https://github.com/patrickiben/stellarator-mhd-cap/releases/download/open-v1.0.0/profiles.json) · Each row contains integer m, integer n and the full real cosine amplitude as a decimal string. The [explorer](https://patrickiben.github.io/stellarator-mhd-cap/#explore) also exports CSV by case.
- [Editable tutorial and narration files](https://github.com/patrickiben/stellarator-mhd-cap/releases/download/open-v1.0.0/tutorial-source.zip) · Includes synthetic voice takes, scene instructions and the optional exact replay supplement.
- [SHA-256 checksums](https://github.com/patrickiben/stellarator-mhd-cap/releases/download/open-v1.0.0/SHA256SUMS) · [Release notes and versioned downloads](https://github.com/patrickiben/stellarator-mhd-cap/releases/tag/open-v1.0.0)

## Check the underlying proof

[![Linux replay](https://github.com/patrickiben/stellarator-mhd-cap/actions/workflows/replay.yml/badge.svg)](https://github.com/patrickiben/stellarator-mhd-cap/actions/workflows/replay.yml)

[See the completed Linux run](https://github.com/patrickiben/stellarator-mhd-cap/actions/runs/49499425064) for the unchanged v1.1 proof kit. Check the 31 shared constants in the Python, C and Lean sources with this quick test from the project root.

    python3 -IB tools/check_constants.py public_kit

That test compares constants and six strict inequalities. To check where the numbers come from, use the full replay.

1. [Recreate the input profiles or use the archived originals](REPRODUCE.md). Compare the exact bytes before running the certificates.
2. Recompute the inequalities with 256-bit dyadic Python and 192-bit C/MPFR. Each checks 9 + 9 + 13 inequalities. Both rely on the same analytic estimates.
3. Rebuild the Lean 4 deductions. Lean proves the contraction implications under explicit hypotheses. It does not read the numerical logs or formalize the whole continuum argument.

**Independent checks are welcome.** [Choose a specific question](VALIDATE.md), including an independent solver comparison or the high-frequency tail estimate. [Report a match, a discrepancy or an inconclusive test](https://github.com/patrickiben/stellarator-mhd-cap/issues/new?template=validation.yml). A useful report identifies the exact input and the first quantity you checked.

[Compare the two Mac replays](reproduction/mac-arm64-2026-12-15/README.md), one with archived profiles and one generated from source. The logs include a deliberately corrupted input that fails. These are author-side checks. Independent mathematical validation remains welcome.

## Learn or teach it

[Watch on YouTube](https://youtu.be/GJ5-mfIPD3U) · [Jump to any scene](https://patrickiben.github.io/stellarator-mhd-cap/tutorial/transcript.html) · [English captions](tutorial/Stellarator_YouTube_Tutorial.srt) · [Download MP4](https://raw.githubusercontent.com/patrickiben/stellarator-mhd-cap/main/tutorial/Stellarator_YouTube_Tutorial.mp4)

| Start | What to look for |
| --- | --- |
| [0:00](https://youtu.be/GJ5-mfIPD3U?t=0) | Why two ripples matter |
| [0:56](https://youtu.be/GJ5-mfIPD3U?t=56) | How small a neighborhood can you prove contains the solution? |
| [2:10](https://youtu.be/GJ5-mfIPD3U?t=130) | Why the starting shape matters |
| [2:47](https://youtu.be/GJ5-mfIPD3U?t=167) | What survives in the curved shell |
| [3:08](https://youtu.be/GJ5-mfIPD3U?t=188) | Why changing the period changes the test |
| [3:47](https://youtu.be/GJ5-mfIPD3U?t=227) | How to check one finding |


- [Open the teaching lab](https://patrickiben.github.io/stellarator-mhd-cap/education/teaching/Stellarator_JMP_Interactive_Lab.html) to change a Fourier mode, test a contraction radius and try the quiz. The lab’s sliders use rounded examples. Use the proof kit for certification.
- [One-page overview](education/teaching/Stellarator_JMP_One_Pager.pdf) · [Seminar slides](education/teaching/Stellarator_JMP_Slides.pdf) · [Study guide](education/teaching/Stellarator_JMP_Study_Guide.pdf) ([text](education/teaching/Stellarator_JMP_Study_Guide.md))
- [Reading companion](education/teaching/Stellarator_JMP_Companion.pdf) ([text](education/teaching/Stellarator_JMP_Companion.md)) · [Interleaved paper and commentary](education/teaching/Stellarator_JMP_Companion_Interleaved.pdf)

## Cite and reuse

Patrick Iben. *Computer-Assisted Existence and Local Uniqueness of Explicit Three-Dimensional Sharp-Boundary MHD Equilibria*. Research preprint, December 14, 2026. [PDF](paper/main.pdf) · [Source and bibliography](paper/) · [Citation file](CITATION.cff)

The [Zenodo DOI 10.5281/zenodo.24992541](https://doi.org/10.5281/zenodo.24992541) identifies **verification kit v1.1**. The [original paper and kit snapshot](https://github.com/patrickiben/stellarator-mhd-cap/tree/8853f600ea90381510005593262b6d6441015c68) is preserved. The explorer, symmetry analysis and regeneration helper are separate additions. See the [repository license](LICENSE) and the [site build instructions](site/README.md).

The project shares a strategy with the author’s [Joyce manifold work](https://github.com/patrickiben/joyce-g2-a300). The numerical bounds, mathematical reductions and formal deductions can be inspected separately. The MHD result has its own hypotheses and proof.
