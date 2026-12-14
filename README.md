# Computer-Assisted Existence and Local Uniqueness of Explicit 3D Sharp-Boundary MHD Equilibria

Standalone research repository for:

> **Patrick Iben**, *Computer-Assisted Existence and Local Uniqueness of Explicit Three-Dimensional Sharp-Boundary MHD Equilibria* (December 2026).
> **Repository:** `https://github.com/patrickiben/stellarator-mhd-cap` (release `v1.1.0`) | **Zenodo Archive DOI:** [`10.5281/zenodo.24992541`](https://doi.org/10.5281/zenodo.24992541) (Concept DOI: `10.5281/zenodo.24992540`)

This repository contains the [33-page JCD submission PDF](paper/main.pdf), its LaTeX source and bibliography, together with the byte-identical, SHA-256-locked 45-file three-track computer-assisted proof (CAP) kit (`public_kit/`, archived on Zenodo as `stellarator_cap_kit_v1.1.tar.gz`).

**Manuscript status.** Submitted to the *Journal of Computational Dynamics* on December 10, 2026. The journal declined it on December 13, 2026.

## What Is Proved (and Scope Boundaries)

In sharp-boundary vacuum magnetohydrodynamics ($\nabla \times \mathbf{B}_\pm = 0$, $\mu_{\mathrm{Bel}} = 0$) with fixed magnetic circulations, a net toroidal surface current sheet ($B_{\theta,+} = 1/2$, $B_{z,\pm} = 2$, $B_{\theta,-} = 0$), and prescribed two-helicity conducting outer walls $R_{\mathrm{wall}}(\theta,\phi) = r_2 \exp(\epsilon\cos(2\theta+\phi) + \epsilon\cos(-3\theta+2\phi))$ around $r_2 = 2$, transverse magnetic shear eliminates small divisors so qualitative existence for an unspecified small $\epsilon < \epsilon_0$ follows from the implicit function theorem. This work establishes **explicit, non-asymptotic existence, local uniqueness, positive pressure jump ($\Delta p > 0$), and certified nonzero 3D harmonics** in an energy-adapted Wiener-Sobolev space $E = (\dot{\ell}^1_{3/2,\mathrm{even}}(\mathbb{Z}^2), \|\cdot\|_E) \hookrightarrow C^{1,1/2}(\mathbb{T}^2)$:

| Result | Geometry & Wall Modulation | Certified Contraction Ball | Key Certified Lower Bounds | Verification Tracks |
| :--- | :--- | :--- | :--- | :--- |
| **Theorem 1.1(a)** (`Theorem 1a`) | Straight solid-core cylinder ($\kappa_{\mathrm{tor}} = 0$, $R_{\mathrm{eff}} = 2$), $\epsilon = 10^{-4}$ ($r_2(e^{2\epsilon}-1) \approx 4.0004\times 10^{-4}$) | $r_{\mathrm{lean}} = 2\times 10^{-11}$, $r_E \le 2.1108\times 10^{-11}$ | $\Delta p^* \ge 0.124999$, $\lvert\hat{\eta}^*_{2,1}\rvert \ge 9.59493\times 10^{-5}$, $\lvert\hat{\eta}^*_{-3,2}\rvert \ge 1.74439\times 10^{-5}$ | Track 1B (Dyadic-256) + Track 2 (MPFR-192) + Track 3 (Lean 4) |
| **Theorem 1.1(b)** (`Theorem 1b`) | Straight solid-core cylinder ($\kappa_{\mathrm{tor}} = 0$, $R_{\mathrm{eff}} = 2$), $\epsilon = 2\times 10^{-4}$ ($r_2(e^{2\epsilon}-1) \approx 8.0016\times 10^{-4}$) | $r_{\mathrm{lean}} = 7.5\times 10^{-10}$, $r_E \le 1.2859\times 10^{-9}$ | $\Delta p^* \ge 0.124998$, $\lvert\hat{\eta}^*_{2,1}\rvert \ge 1.91898\times 10^{-4}$, $\lvert\hat{\eta}^*_{-3,2}\rvert \ge 3.48872\times 10^{-5}$ | Track 1B (Dyadic-256) + Track 2 (MPFR-192) + Track 3 (Lean 4) |
| **Theorem 1.2** (`Theorem 2`) | Weakly curved Euclidean $\mathbb{R}^3$ toroidal shell ($R_0/r_1 = 10{,}000$, $\kappa_{\mathrm{tor}} = 10^{-4}$, $N_{\mathrm{fp}} = 5{,}000$, $r_0 = 1/2$), $\epsilon = 10^{-4}$ | $r_{\mathrm{lean}} = 7\times 10^{-10}$, $r_E \le 9.7194\times 10^{-10}$ | $\Delta p^* \ge 0.124998$, $\lvert\hat{\eta}^*_{1,0}\rvert \ge 2.13625\times 10^{-4}$, $\lvert\hat{\eta}^*_{2,1}\rvert \ge 9.34906\times 10^{-5}$, $\lvert\hat{\eta}^*_{-3,2}\rvert \ge 1.68995\times 10^{-5}$, $\lvert\hat{\eta}^*_{1,1}\rvert \ge 1.29372\times 10^{-8}$ | Track 1B (Dyadic-256) + Track 2 (MPFR-192) + Track 3 (Lean 4) |
| **Theorem 1.3** | Straight-cylinder ($\kappa_{\mathrm{tor}} = 0$) linearized flat-interface global spectral coercivity at 4 parameter configurations | N/A (linear symbol $c_{\min} = \inf d(m,n)/(1+k_{\mathrm{tot}})$) | $c_{\min} \ge 0.040558$ (compact), $0.035739$ (high-$\beta$ $15.06\%$), $0.006989$ ($R_{\mathrm{eff}}=5, \iota_+=5/6$), $0.043066$ (shell-core) | Track 2 (all 4) + Track 1B (configs 1 & 4) + Track 1A (exact-$\mathbb{Q}$ probe) |

**Explicit scope boundaries:**
- **Perturbative net-current regime:** The wall modulation ($\epsilon \le 2\times 10^{-4}$, $0.02\%$ to $0.04\%$) is perturbative, rotational transform arises from a net toroidal surface current sheet rather than purely from 3D shaping, and Theorem 1.2 certifies a weakly curved toroidal shell sector ($R_0/r_1 = 10{,}000$, $N_{\mathrm{fp}} = 5{,}000$), not a compact currentless stellarator.
- **Kruskal-Shafranov period cutoff & stability:** Coercivity and local uniqueness hold on the single-period $2\pi R_{\mathrm{eff}}$ stellarator-symmetric sector ($\iota_+ = 1/2 < 1$); outside this period cutoff, long-wavelength $m = -1$ external kink subharmonics have negative reference symbol. Positive linear coercivity of the flat reference symbol does not certify nonlinear compact-torus existence or dynamical MHD stability.
- **Trust boundary across Tracks 1B, 2, and 3:** Track 2 (192-bit outward-rounded C11/MPFR) and Track 1B (independent float-free 256-bit dyadic Python, AST-verified free of `float` literals/calls and external C/MPFR libraries) independently certify all continuum PDE residuals, Riccati/Bessel ODE enclosures, Bochner $H^2_s$ bounds, three-tier contraction constants, and all 31 exact rational and ball-guard interface gates. Track 3 (standalone Lean 4.35.0, zero Mathlib, zero `sorry`, zero `native_decide`, zero custom axioms; 30 exported theorems audited with `#print axioms`) machine-checks the post-differentiation polynomial/ordered-ring algebraic identities of the analytical core, the abstract Banach Contraction Mapping Theorem on closed metric balls, the exact rational gate closures via `decide`, and the deduction of existence, local uniqueness, $\Delta p^* > 0$, and strict mode non-vanishing from typed interface hypotheses discharged by Tracks 1B and 2.

## Repository Layout

```text
stellarator-mhd-cap/
|-- LICENSE                                 # MIT License (Copyright 2026 Patrick Iben; Zenodo archive under CC BY 4.0)
|-- README.md                               # This overview
|-- paper/
|   |-- main.pdf                            # Submitted manuscript PDF (33 pp., 0 LaTeX warnings/boxes)
|   |-- main.tex                            # LaTeX source (12pt amsart + amsaddr)
|   |-- references.bib                      # Bibliography for the JCD submission
|   `-- main.bbl                            # Precompiled plainurl bibliography for standalone pdflatex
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

### 1. Verify File Integrity & Replay All Three Verification Tracks (~8.5 min on Apple Silicon)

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

The manuscript hashes are for the JCD submission on `main`. The [v1.1.0 release](https://github.com/patrickiben/stellarator-mhd-cap/releases/tag/v1.1.0) retains the original manuscript and verification archives.

| Artifact | SHA-256 |
| :--- | :--- |
| `paper/main.pdf` | `1ad758859706e4eba1c34e6217241dd60f5196ab94e191e9049afb06d7027f55` |
| `paper/main.tex` | `55d3e988be54844b35e31baa4e8b59ebfdd910a6d2046b8b74dc4d39e78ffb7f` |
| `paper/references.bib` | `2833625e8f8335d6b2d0f6187059eeacb1449d2462039560db2507b224e21273` |
| `paper/main.bbl` | `9a02ccfaacdb4d40abeb5e56f0809b7212a4d09c9794fc6ba62db0f6b7388c62` |
| `public_kit/MANIFEST.sha256` | `32f4fe8d900753be665a3239bac07e96536fef2b5c66a489e1b3c83eb50334c6` |
| `public_kit/REPLAY_CERTIFICATE.log` | `329cec87b856e662089e41c4f70114d27b277fb96ad015a62185cf3bf4954d01` |
| `stellarator_cap_kit_v1.1.tar.gz` (Zenodo `10.5281/zenodo.24992541`) | `ee532f091f8c3af7bb8fa8c597ba7a66257e90c88cc6f8a9a4854de50409eef1` |
| `stellarator_cap_arxiv_source_v1.1.tar.gz` | `8dbff7f4fe5764d575c0d059f68626bb64127d73be95d6cdbbbcca8b51d2a944` |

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
