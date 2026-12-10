# Release Notes — 3D Sharp-Boundary Stellarator CAP Reproducibility Archive (v1.1)

This archive packages the exact 45-file three-track computer-assisted proof kit locked by `MANIFEST.sha256` together with the reference `REPLAY_CERTIFICATE.log` and these non-manifest release notes. Zero compiled binaries, zero `.lake/build` caches, zero `__pycache__` directories, and zero machine-specific paths are included.

## 1. Verification & Replay

```bash
# Verify SHA-256 integrity of all 45 locked files
shasum -a 256 -c MANIFEST.sha256     # macOS
# sha256sum -c MANIFEST.sha256       # Linux

# Run full 3-track certification replay (~8.5 min on Apple Silicon)
bash ./replay_all.sh
```

## 2. Platform, Compiler, & Linux Build Notes

- **macOS (Apple Silicon / Homebrew):** Install GMP and MPFR (`brew install gmp mpfr`), Apple Clang or Homebrew GCC (`clang` or `gcc`), Python 3.9+, and Lean 4.35.0 (`elan`, matching `lean4/lean-toolchain`).
- **Linux (Debian / Ubuntu / Fedora):** `replay_all.sh` auto-detects `CC` (`clang`, `gcc`, or `cc`, compiling C11 with `-O3 -Wall -Wextra -Werror -std=c11` and no `-ffast-math`), auto-probes standard system GMP/MPFR include/library paths before `/opt/homebrew` and `/usr/local`, compiles into a temporary build directory cleaned on exit, and auto-selects `sha256sum` or `shasum -a 256`. Install `clang` or `gcc`, `libmpfr-dev`, `libgmp-dev`, `python3`, and Lean 4.35.0 via `elan`. Only if your GMP/MPFR headers reside in a non-standard prefix, pass overrides:
  ```bash
  CC=gcc INC_DIR=/custom/include LIB_DIR=/custom/lib bash ./replay_all.sh
  ```

## 3. Changelog (v1.0 -> v1.1)

- **Track 1B Independent Full-Amplitude Float-Free Cross-Certification (`exact_rational/cert_3d_stellarator_full_dyadic.py` + 7 modular float-free 256-bit dyadic Python modules):** Independently re-certifies Theorems 1a, 1b, and 2 and all 31 exact rational Lean 4 gates from the raw witness files using pure Python arbitrary-precision integer (`dyadic = m / 2^p`) outward-rounded interval arithmetic (AST-verified zero `float` literals/calls, zero `assert`, zero C/GMP/MPFR or external library dependencies).
- **Track 3 Zero-Mathlib Lean 4 Algebraic Core (`lean4/StellaratorProof/AlgebraicPiolaSurface.lean`, `AlgebraicRemainders.lean`, `AlgebraicIdentities.lean`):** Machine-checks Proposition 2.1 curved-torus Piola divergence identities and zero-curvature $L_0$-harmonic $O(h)$ cancellation, Equations (2.7)--(2.8) pulled-back surface pressure-jump formula, Equation (5.2) full-pressure quotient decomposition, Lemma 5.1 four-channel surface trace-deviation identity, Equation (2.9) tamed-weight submultiplicativity and single-beat tail shift, Lemma 3.4(3) tail coercivity parabola equivalence, and all seven Proposition 5.2 cancellation-free positive remainder identities and deductive nonnegativity theorems (`30` exported theorems checked via `#print axioms`).
- **Cross-Compiler & Linux Portability (`replay_all.sh`, `mpfr/mpfr_iv.h`):** Verified zero-warning `-Werror` compilation under both Apple `clang` and GNU `gcc-16` (`16.2.0`), auto-cleaned temporary C binary directory, and portable SHA-256 verification.
- **Archived v1.0 Provenance Digests:** Prior 34-file v1.0 `MANIFEST.sha256` SHA-256 was `f1715b35fb72c260b508ab355aeaf4f797dc846b86006163decd1ceff6e65145`; prior v1.0 `REPLAY_CERTIFICATE.log` SHA-256 was `93e5e6c8f8f1b038561d84bab1b90fd61ae10f678a569f1e3560c3691b81ac9d`.

## 4. Terminology Alignment with the Published Manuscript

1. **Beltrami parameter notation:** The manuscript writes $\mu_{\mathrm{Bel}} = 0$ for the vacuum magnetic-field condition ($\nabla \times \mathbf{B}_\pm = 0$) to avoid collision with the radial decay rate $\mu$ in the inner-annulus Bochner estimates (whereas `README.md` uses shorthand $\mu = 0$).
2. **Moderate aspect-ratio coercivity configuration:** Configuration 3 of Theorem 1.3 certifies the straight periodic cylinder ($\kappa_{\mathrm{tor}} = 0$) linearized flat-interface operator at $R_{\mathrm{eff}}/r_1 = 5$ with Wendelstein 7-X-scale rotational transform $\iota_+ = 5/6$ (referred to in shorthand as `W7-X R0=5` in `README.md` and `replay_all.sh` console output).
3. **Experimental witness file:** `scratch/witness_curved_eps1e4_kap2e4_uncertified.txt` is retained in `MANIFEST.sha256` strictly for historical provenance and is not used by `replay_all.sh` or any certified theorem.
