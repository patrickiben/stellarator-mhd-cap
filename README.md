# Computer-Assisted Existence and Local Uniqueness of Explicit 3D Sharp-Boundary MHD Equilibria

Standalone research repository for:

> **Patrick Iben**, *Computer-Assisted Existence and Local Uniqueness of Explicit Three-Dimensional Sharp-Boundary MHD Equilibria* (December 2026).
> **Repository:** `https://github.com/patrickiben/stellarator-mhd-cap` | **Zenodo Verification Kit DOI:** [`10.5281/zenodo.24992541`](https://doi.org/10.5281/zenodo.24992541) (Concept DOI: `10.5281/zenodo.24992540`) | **Upstream $G_2$-Holonomy Kit DOI:** [`10.5281/zenodo.25029991`](https://doi.org/10.5281/zenodo.25029991)

This repository contains the [57-page *Journal of Mathematical Physics* (JMP) prepared manuscript PDF](paper/main.pdf), its LaTeX source and bibliography (`paper/`), the complete 8-artifact **Multimodal Teaching & Study Suite** (`education/teaching/`), and the byte-identical, SHA-256-locked 45-file three-track computer-assisted proof (CAP) kit (`public_kit/`, archived on Zenodo as `stellarator_cap_kit_v1.1.tar.gz`).

**Architecture lineage ($G_2$-holonomy to 3D free-boundary MHD).** This work adapts the multi-track computer-assisted proof architecture pioneered in the author's **numerically certified $G_2$-holonomy existence proof** (a metric of full $G_2$ holonomy on a closed Joyce manifold at the explicit scale $a = 1/300$, public verification kit [`10.5281/zenodo.25029991`](https://doi.org/10.5281/zenodo.25029991)) directly to three-dimensional free-boundary magnetohydrodynamics.

**Manuscript status.** Prepared for submission to the *Journal of Mathematical Physics* (AIP Publishing). Earlier versions were submitted to *Nonlinearity* (`NON-112114`, declined December 10, 2026) and the *Journal of Computational Dynamics* (`261210-Iben`, declined December 13, 2026).

## Multimodal Teaching & Study Suite (`education/teaching/`)

Locked to the frozen 57-page manuscript (`paper/main.tex`, SHA-256 `7e807f0c85ba4036...`):

| Format | Artifact | What It Is |
| :--- | :--- | :--- |
| **One-Page Decision Card** | [`Stellarator_JMP_One_Pager.pdf`](education/teaching/Stellarator_JMP_One_Pager.pdf) | 1-page executive summary opening with *What We Did* & *Why You Should Care*, KPI cards, regime bars, verified scoreboard, cold-replay steps, and verbatim scope boundaries |
| **Seminar Slide Deck** | [`Stellarator_JMP_Slides.pdf`](education/teaching/Stellarator_JMP_Slides.pdf) | 15-frame 16:9 general-audience Beamer deck covering the $G_2$-holonomy lineage, log-radial Piola pull-back, kink cutoff, three-tier contraction, scoreboard, and clean-room replay |
| **Study Guide & Workbook** | [`Stellarator_JMP_Study_Guide.pdf`](education/teaching/Stellarator_JMP_Study_Guide.pdf) ([MD](education/teaching/Stellarator_JMP_Study_Guide.md)) | 17-page standalone workbook with 4-panel visual map, 16-term plain-English glossary, 10 self-contained lessons, locked 12-item transfer quiz + answer key, and 72-passage index |
| **Complete Reading Companion** | [`Stellarator_JMP_Companion.pdf`](education/teaching/Stellarator_JMP_Companion.pdf) ([MD](education/teaching/Stellarator_JMP_Companion.md)) | 78-page passage-by-passage walkthrough of all 72 manuscript passages with plain-language explanations, honest evidence tags, pitfalls, and worked checks |
| **Interleaved Edition** | [`Stellarator_JMP_Companion_Interleaved.pdf`](education/teaching/Stellarator_JMP_Companion_Interleaved.pdf) | 128-page edition rendering every compiled manuscript excerpt (equations, theorems, tables, citations) directly above its six-part walkthrough |
| **Offline Interactive Lab** | [`Stellarator_JMP_Interactive_Lab.html`](education/teaching/Stellarator_JMP_Interactive_Lab.html) | Self-contained single-file HTML/JS studio (0 external requests): live coercivity & Kruskal-Shafranov kink explorer, Banach contraction & harmonic separation explorer, 72-passage explorer, and interactive 12-item quiz |

## What Is Proved (and Scope Boundaries)

In sharp-boundary vacuum magnetohydrodynamics ($\nabla \times \mathbf{B}_\pm = 0$, $\mu_{\mathrm{Bel}} = 0$) with fixed magnetic circulations, a net toroidal surface current sheet ($B_{\theta,+} = 1/2$, $B_{z,\pm} = 2$, $B_{\theta,-} = 0$), and prescribed two-helicity conducting outer walls $R_{\mathrm{wall}}(\theta,\phi) = r_2 \exp(\epsilon\cos(2\theta+\phi) + \epsilon\cos(-3\theta+2\phi))$ around $r_2 = 2$, transverse magnetic shear eliminates small divisors so qualitative existence for an unspecified small $\epsilon < \epsilon_0$ follows from the implicit function theorem. Centering a three-tier Newton-Kantorovich contraction on explicit rational Fourier profiles beats flat-center contraction by **$2{,}175\times$ to $4{,}350\times$** and establishes **explicit, non-asymptotic existence, local uniqueness, positive pressure jump ($\Delta p > 0$), and certified nonzero 3D harmonics** in an energy-adapted Wiener-Sobolev space $E = (\dot{\ell}^1_{3/2,\mathrm{even}}(\mathbb{Z}^2), \|\cdot\|_E) \hookrightarrow C^{1,1/2}(\mathbb{T}^2)$:

| Result | Geometry & Wall Modulation | Certified Contraction Ball | Key Certified Lower Bounds | Verification Tracks |
| :--- | :--- | :--- | :--- | :--- |
| **Theorem 1.1(a)** (`Theorem 1a`) | Straight solid-core cylinder ($\kappa_{\mathrm{tor}} = 0$, $R_{\mathrm{eff}} = 2$), $\epsilon = 10^{-4}$ ($r_2(e^{2\epsilon}-1) \approx 4.0004\times 10^{-4}$) | $r_{\mathrm{lean}} = 2\times 10^{-11}$, $r_E \le 2.1108\times 10^{-11}$ | $\Delta p^* \ge 0.124999$, $\lvert\hat{\eta}^*_{2,1}\rvert \ge 9.59493\times 10^{-5}$, $\lvert\hat{\eta}^*_{-3,2}\rvert \ge 1.74439\times 10^{-5}$ | Track 1B (Dyadic-256) + Track 2 (MPFR-192) + Track 3 (Lean 4) |
| **Theorem 1.1(b)** (`Theorem 1b`) | Straight solid-core cylinder ($\kappa_{\mathrm{tor}} = 0$, $R_{\mathrm{eff}} = 2$), $\epsilon = 2\times 10^{-4}$ ($r_2(e^{2\epsilon}-1) \approx 8.0016\times 10^{-4}$) | $r_{\mathrm{lean}} = 7.5\times 10^{-10}$, $r_E \le 1.2859\times 10^{-9}$ | $\Delta p^* \ge 0.124998$, $\lvert\hat{\eta}^*_{2,1}\rvert \ge 1.91898\times 10^{-4}$, $\lvert\hat{\eta}^*_{-3,2}\rvert \ge 3.48872\times 10^{-5}$ | Track 1B (Dyadic-256) + Track 2 (MPFR-192) + Track 3 (Lean 4) |
| **Theorem 1.2** (`Theorem 2`) | Weakly curved Euclidean $\mathbb{R}^3$ toroidal shell ($R_0/r_1 = 10{,}000$, $\kappa_{\mathrm{tor}} = 10^{-4}$, $N_{\mathrm{fp}} = 5{,}000$, $r_0 = 1/2$), $\epsilon = 10^{-4}$ | $r_{\mathrm{lean}} = 7\times 10^{-10}$, $r_E \le 9.7194\times 10^{-10}$ | $\Delta p^* \ge 0.124998$, $\lvert\hat{\eta}^*_{1,0}\rvert \ge 2.13625\times 10^{-4}$, $\lvert\hat{\eta}^*_{2,1}\rvert \ge 9.34906\times 10^{-5}$, $\lvert\hat{\eta}^*_{-3,2}\rvert \ge 1.68995\times 10^{-5}$, $\lvert\hat{\eta}^*_{1,1}\rvert \ge 1.29372\times 10^{-8}$ | Track 1B (Dyadic-256) + Track 2 (MPFR-192) + Track 3 (Lean 4) |
| **Theorem 1.4** | Straight-cylinder ($\kappa_{\mathrm{tor}} = 0$) linearized flat-interface global spectral coercivity at 4 parameter configurations | N/A (linear symbol $c_{\min} = \inf d(m,n)/(1+k_{\mathrm{tot}})$) | $c_{\min} \ge 0.040558$ (compact), $0.035739$ (high-$\beta$ $15.06\%$), $0.006989$ ($R_{\mathrm{eff}}=5, \iota_+=5/6$), $0.043066$ (shell-core) | Track 2 (all 4) + Track 1B (configs 1 & 4) + Track 1A (exact-$\mathbb{Q}$ probe) |

**Explicit scope boundaries:**
- **Perturbative net-current regime:** The wall modulation ($\epsilon \le 2\times 10^{-4}$, $0.02\%$ to $0.04\%$) is perturbative, rotational transform arises from a net toroidal surface current sheet rather than purely from 3D shaping, and Theorem 1.2 certifies a weakly curved toroidal shell sector ($R_0/r_1 = 10{,}000$, $N_{\mathrm{fp}} = 5{,}000$), not a compact currentless stellarator.
- **Kruskal-Shafranov period cutoff & stability:** Coercivity and local uniqueness hold on the single-period $2\pi R_{\mathrm{eff}}$ stellarator-symmetric sector ($\iota_+ = 1/2 < 1$); outside this period cutoff, long-wavelength $m = -1$ external kink subharmonics have negative reference symbol ($d_{\mathrm{solid}}(-1, 1/8) < -1/12 < 0$). Positive linear coercivity of the flat reference symbol does not certify nonlinear compact-torus existence or dynamical MHD stability.
- **Trust boundary across Tracks 1B, 2, and 3:** Track 2 (192-bit outward-rounded C11/MPFR) and Track 1B (independent float-free 256-bit dyadic Python, AST-verified free of `float` literals/calls and external C/MPFR libraries) independently certify all continuum PDE residuals, Riccati/Bessel ODE enclosures, Bochner $H^2_s$ bounds, three-tier contraction constants, and all 31 exact rational and ball-guard interface gates. Track 3 (standalone Lean 4.35.0, zero Mathlib, zero `sorry`, zero `native_decide`, zero custom axioms; 30 exported theorems audited with `#print axioms`) machine-checks the post-differentiation polynomial/ordered-ring algebraic identities of the analytical core, the abstract Banach Contraction Mapping Theorem on closed metric balls, the exact rational gate closures via `decide`, and the deduction of existence, local uniqueness, $\Delta p^* > 0$, and strict mode non-vanishing from typed interface hypotheses discharged by Tracks 1B and 2.

## Clean-Room From-Scratch Reproducibility

The complete 45-file verification archive (`public_kit/`, deposited on Zenodo as `stellarator_cap_kit_v1.1.tar.gz`, SHA-256 `ee532f09...`) has been replayed cold from scratch three times on one Apple M4 Max core in **569–596 seconds**:
- **Pre- and post-replay SHA-256 verification** of all 45 files in `MANIFEST.sha256`.
- **Dual-compiler C11 zero-warning builds** under both Apple `clang` 21 and GNU `gcc` 16.2 (`-O3 -Wall -Wextra -Werror -std=c11`, no `-ffast-math`).
- **Independent float-free 256-bit dyadic Python re-certification** (AST-audited free of `float` and `assert`) and **standalone zero-Mathlib Lean 4.35.0 kernel verification**, both passing `31/31` rational cross-track gates.
- **Three external non-kit sanity audits** (60-digit Cartesian finite differences, binary64 split-complex-step audit on all 92 Tier 3 columns, and 1024-bit MPFR audit of 12,978 positive-remainder evaluations).

## Repository Layout

```text
stellarator-mhd-cap/
|-- LICENSE                                 # MIT License (Copyright 2026 Patrick Iben; Zenodo archive under CC BY 4.0)
|-- README.md                               # This overview
|-- paper/
|   |-- main.pdf                            # Prepared JMP manuscript PDF (57 pp., 0 LaTeX warnings/boxes)
|   |-- main.tex                            # LaTeX source (12pt amsart + amsaddr)
|   |-- PROPOSED_JMP_references.bib         # Verified 53-entry bibliography
|   `-- main.bbl                            # Precompiled plainurl bibliography for standalone pdflatex
|-- education/
|   `-- teaching/                           # Complete 8-artifact multimodal study suite locked to paper/main.tex
|       |-- Stellarator_JMP_One_Pager.pdf
|       |-- Stellarator_JMP_Slides.pdf
|       |-- Stellarator_JMP_Study_Guide.pdf
|       |-- Stellarator_JMP_Study_Guide.md
|       |-- Stellarator_JMP_Companion.pdf
|       |-- Stellarator_JMP_Companion.md
|       |-- Stellarator_JMP_Companion_Interleaved.pdf
|       `-- Stellarator_JMP_Interactive_Lab.html
`-- public_kit/                             # Exact 45-file SHA-256-locked 3-track kit (Zenodo 10.5281/zenodo.24992541)
    |-- MANIFEST.sha256                     # SHA-256 lock over all 45 kit files
    |-- REPLAY_CERTIFICATE.log              # Clean-room reference replay log (EXIT 0, 31/31 gates, 30/30 Lean axioms)
    |-- RELEASE_NOTES.md                    # Platform/compiler notes and v1.0 -> v1.1 changelog
    |-- README.md                           # Kit-level documentation (locked by MANIFEST.sha256)
    |-- replay_all.sh                       # One-command portable 3-track verification script (macOS & Linux)
    |-- docs/
    |   `-- PROOF_DOCUMENT.md               # Deductive proofs of analytical lemmas & cross-track gate mapping
    |-- exact_rational/                     # Track 1A (exact-Q baseline) + Track 1B (8-module 256-bit float-free dyadic)
    |-- mpfr/                               # Track 2 (C11 + 192-bit outward-rounded GMP/MPFR headers, tests & certifiers)
    |-- lean4/                              # Track 3 (standalone Lean 4.35.0, 9 source files, zero Mathlib/sorry)
    `-- scratch/                            # Certified Fourier-Chebyshev witness files + witness generator scripts
```

## Quick Start

### 1. Verify File Integrity & Replay All Three Verification Tracks (< 10 min on Apple Silicon)

Requires a C11 compiler (`clang` or `gcc`, compiled with `-O3 -Wall -Wextra -Werror -std=c11` without `-ffast-math`), GMP + MPFR (`brew install gmp mpfr` on macOS; `apt-get install libmpfr-dev libgmp-dev` on Debian/Ubuntu), Python 3.9+ (standard library only), and Lean 4.35.0 (`leanprover/lean4:v4.35.0` via `elan`).

```bash
cd public_kit
shasum -a 256 -c MANIFEST.sha256   # Linux: sha256sum -c MANIFEST.sha256
bash ./replay_all.sh               # Respects CC=clang or CC=gcc; cleans temp binaries on exit
```

### 2. Rebuild the Manuscript PDF

```bash
cd paper
latexmk -pdf -interaction=nonstopmode main.tex
```

## Artifact SHA-256 Digests

The manuscript and teaching-suite hashes are for the 57-page JMP prepared edition on `main`. The [v1.1.0 release](https://github.com/patrickiben/stellarator-mhd-cap/releases/tag/v1.1.0) and [jcd-submission-2026-12-10](https://github.com/patrickiben/stellarator-mhd-cap/releases/tag/jcd-submission-2026-12-10) retain earlier manuscript snapshots alongside the immutable verification archive.

| Artifact | SHA-256 |
| :--- | :--- |
| `paper/main.pdf` | `5e79588da7faf2643f97c0cfdddc3c495832bb89491e88b7864a96f6ba886fe7` |
| `paper/main.tex` | `7e807f0c85ba4036c0669e21ea6e776aa1e097e8cba9a20c05bdf53e51b64c4e` |
| `paper/PROPOSED_JMP_references.bib` | `6a181fc75fb47f6dfc37ce7ef43953cc3a03c75a256fa78452a571ffc41dcfa2` |
| `paper/main.bbl` | `e1988111701c806a00cd403b7c3837afe42f7e6edf3679320c3580e659995787` |
| `education/teaching/Stellarator_JMP_One_Pager.pdf` | `ace116dbe3136215be0c5a38cba1e548564f596c842e9ee79c1113960a07e9bd` |
| `education/teaching/Stellarator_JMP_Slides.pdf` | `6a6e0f1977f480ccbb6cd8b5508c64468de51263fde22502784f4b1633718d4b` |
| `education/teaching/Stellarator_JMP_Study_Guide.pdf` | `f644e8aab049302e418d1235ba39a3e9020462202102f7298c3650c4515ed1c5` |
| `education/teaching/Stellarator_JMP_Study_Guide.md` | `f06206df442371fe4d278f5372f25011fcb1c6dd6bd4a79b520f1112c0999abd` |
| `education/teaching/Stellarator_JMP_Companion.pdf` | `a753b1617c590c8b676cfabe29a22a9c6d30b09e4b5e849994d79ff06e76faf1` |
| `education/teaching/Stellarator_JMP_Companion.md` | `60c35a360f52cb2f536d090e010e06e41f4f3a55b28c1ef5255eb3efd53b4b4f` |
| `education/teaching/Stellarator_JMP_Companion_Interleaved.pdf` | `5e6bd168235545b6ea4b63411543c489843d8c76b0e820da12083ce170c6614c` |
| `education/teaching/Stellarator_JMP_Interactive_Lab.html` | `b8d12ea6f289dab5e81e5e9232c3b19ccf1105de8e6c5dc1263b29cc11014f0f` |
| `public_kit/MANIFEST.sha256` | `32f4fe8d900753be665a3239bac07e96536fef2b5c66a489e1b3c83eb50334c6` |
| `public_kit/REPLAY_CERTIFICATE.log` | `329cec87b856e662089e41c4f70114d27b277fb96ad015a62185cf3bf4954d01` |
| `stellarator_cap_kit_v1.1.tar.gz` (Zenodo `10.5281/zenodo.24992541`) | `ee532f091f8c3af7bb8fa8c597ba7a66257e90c88cc6f8a9a4854de50409eef1` |

## Citation & License

- **Code & repository license:** MIT License (see `LICENSE`). The immutable Zenodo reproducibility archive [`10.5281/zenodo.24992541`](https://doi.org/10.5281/zenodo.24992541) is published under CC BY 4.0.
- **Citation:**
```bibtex
@misc{Iben2026StellaratorCAP,
  author       = {Iben, Patrick},
  title        = {Computer-Assisted Existence and Local Uniqueness of Explicit Three-Dimensional Sharp-Boundary {MHD} Equilibria},
  year         = {2026},
  month        = dec,
  howpublished = {Zenodo verification kit v1.1},
  doi          = {10.5281/zenodo.24992541},
  url          = {https://doi.org/10.5281/zenodo.24992541}
}
```
