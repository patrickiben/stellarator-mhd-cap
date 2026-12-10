# 3D Sharp-Boundary (MRxMHD) Stellarator Existence & Local-Uniqueness Proof Kit (v1.1)

Self-contained three-track computer-assisted proof (CAP) kit certifying finite-shaping, genuinely 3D non-symmetric sharp-boundary vacuum magnetohydrodynamic (MRxMHD) stellarator equilibria ($\mu = 0$, fixed poloidal/toroidal circulations, stellarator-symmetric / $N_{\text{fp}}$-periodic), making Bruno & Laurence (*CPAM* 1996) explicit and finite in both straight solid-core geometry and curved Euclidean $\mathbb{R}^3$ toroidal shell geometry.

## Certified Theorems & Honest Track Scope

| Target | Geometry & Shaping | Certified By | Exact Lean 4 Closure (`ExactWitness.lean`) |
| :--- | :--- | :--- | :--- |
| **Theorem 1a** | Straight solid-core 3D two-helicity wall ($\epsilon = 10^{-4}$, $r_2\epsilon = 2\times 10^{-4}$) | Track 1B (Dyadic-256 Python, 0 floats) + Track 2 (MPFR-192 C11) + Track 3 (Lean 4) | $T/r = 212613/250000 = 0.850452$, $K_{\text{lip}} = 85063/125000 = 0.680504$, $\Delta p^* \ge 0.124999$ |
| **Theorem 1b** | Straight solid-core 3D two-helicity wall ($\epsilon = 2\times 10^{-4}$, $r_2\epsilon = 4\times 10^{-4}$) | Track 1B (Dyadic-256 Python, 0 floats) + Track 2 (MPFR-192 C11) + Track 3 (Lean 4) | $T/r = 79367/80000 = 0.9920875$, $K_{\text{lip}} = 7359/8000 = 0.919875$, $\Delta p^* \ge 0.124998$ |
| **Theorem 2** | Curved Euclidean $\mathbb{R}^3$ toroidal shell ($\kappa_{\text{tor}} = 1/R_0 = 10^{-4}$, $N_{\text{fp}} = 5000$, $r_0 = 1/2$, $\epsilon = 10^{-4}$) | Track 1B (Dyadic-256 Python, 0 floats) + Track 2 (MPFR-192 C11) + Track 3 (Lean 4) | $T/r = 690001/700000 \approx 0.985716$, $K_{\text{lip}} = 47243/50000 = 0.94486$, $\Delta p^* \ge 0.124998$; nonzero $(2,1), (-3,2), (1,0), (1,1)$ |
| **Global Coercivity** | Compact ($R_0=2$), High-$\beta$ ($15.06\%$), and wall-stabilized W7-X aspect ($R_0=5, \iota_+=5/6$) | Track 2 (`cert_3d_stellarator_mpfr.c`) + Track 1B (`[NK-1]` on Compact & Shell) | $c_{\min} \ge 0.040558$, $0.035739$, $0.006989$, $0.043066$ (exact Bessel + Wronskian sweep + Riccati tail) |
| **Small-Amplitude Exact-$\mathbb{Q}$ Regimes** | Straight solid-core $\epsilon \in \{10^{-11},\; 1/(2\times 10^9),\; 10^{-9},\; 1/(4\times 10^7)\}$ | Track 1A (pure `fractions.Fraction`, 0 floats) | Standalone exact-rational progression (`stage1.py`, `logradial.py`, `piola32.py`) |

**Scope note:**
1. **Dual independent full-amplitude continuum certification (Track 1B + Track 2):** All continuum PDE residuals, Bochner $H^2_s$ bounds, modified-Bessel and Picard-Taylor Wronskian ODE enclosures, 3-tier contraction constants, ball Lipschitz bounds, pressure jumps, and 3D mode amplitudes for **Theorems 1a, 1b, and 2** (including all 31 exact rational Lean 4 gates) are independently certified by **two disjoint implementations**: Track 2 (`mpfr/`, C11 with 192-bit outward-rounded GMP/MPFR) and Track 1B (`exact_rational/cert_3d_stellarator_full_dyadic.py` + `dyadic_*.py`, pure Python 256/384-bit outward-rounded dyadic integer arithmetic with zero C/GMP/MPFR dependencies and AST-enforced zero IEEE-754 floats).
2. **Track 3 Lean 4 boundary (`lean4/`, zero Mathlib, zero `sorry`, zero `native_decide`, zero custom axioms):** Lean 4 kernel-checks (a) the abstract Banach Contraction Mapping Theorem on closed metric balls $B_r(0)$, the 31 exact rational gate closures (`decide`), and the deduction of existence, local uniqueness, $\Delta p^* > 0$, and strict 3D mode non-vanishing from typed interface hypotheses (`StellaratorCertInterface` / `CurvedStellaratorCertInterface`), AND (b) all core algebraic identities of the paper (`AlgebraicPiolaSurface.lean`, `AlgebraicRemainders.lean`: curved-torus Piola divergence identities, zero-curvature $L_0$-harmonic $O(h)$ cancellation, pulled-back surface magnetic-pressure jump $N/D = \frac{1}{2}(|\mathbf{B}_+|^2 - |\mathbf{B}_-|^2)$, full-pressure quotient rule, four-channel `dev_psi` decomposition, tamed-weight submultiplicativity and tail shift, tail coercivity parabola equivalence, and all seven cancellation-free positive remainder identities and nonnegativity proofs; 30 exported theorems verified via `#print axioms`, depending only on `[propext, Classical.choice, Quot.sound]`). The continuum ODE/Bochner differential-equation estimates and numerical Chebyshev-Fourier witness evaluations remain certified by Track 1B and Track 2 across the typed `StellaratorCertInterface` boundary. Complete deductive proofs of all analytical lemmas appear in [docs/PROOF_DOCUMENT.md](docs/PROOF_DOCUMENT.md).

## Repository Layout (45 Locked Files)

- `docs/PROOF_DOCUMENT.md` — Complete deductive proofs of all analytical lemmas (`M1` Variant C, `M2` Riccati/Sturm, `M3` core-face traces, `C1` `dev_psi`, `C2` opposite-face extension, `D1` cancellation-free remainders) and cross-track gate mapping.
- `exact_rational/` — Track 1A exact-$\mathbb{Q}$ Python certifiers (`probe_coercivity_3d_stellarator.py`, `cert_3d_stellarator_stage1.py`, `cert_3d_stellarator_logradial.py`, `cert_3d_stellarator_piola32.py`) and Track 1B float-free 256-bit dyadic full-amplitude cross-certifier (`cert_3d_stellarator_full_dyadic.py`, `dyadic_iv_elem.py`, `dyadic_ode_cheb.py`, `dyadic_sf_field.py`, `dyadic_witness_cache.py`, `dyadic_tiers12.py`, `dyadic_tier3.py`, `dyadic_ball_l2.py`).
- `mpfr/` — Track 2 C11 + 192-bit outward-rounded MPFR headers (`mpfr_iv.h`, `cheb_fourier_iv.h`, `sf_field_iv.h`, `witness_iv.h`, `ode_bessel_iv.h`, `tiers12_iv.h`, `tier3_exact_iv.h`, `ball_l2_iv.h`), unit tests (`test_cheb_iv.c`, `test_sf_iv.c`), coercivity certifier (`cert_3d_stellarator_mpfr.c`), and Newton-Kantorovich certifier (`cert_3d_stellarator_nk_mpfr.c`).
- `lean4/` — Track 3 standalone zero-Mathlib Lean 4 library (`ExactRat.lean`, `RealField.lean`, `BanachContraction.lean`, `MainTheorems.lean`, `ExactWitness.lean`, `AlgebraicPiolaSurface.lean`, `AlgebraicRemainders.lean`, `AlgebraicIdentities.lean`, `StellaratorProof.lean`).
- `scratch/` — Certified Chebyshev-Fourier witness files (`witness_straight_1e4.txt`, `witness_straight_2e4.txt`, `witness_curved_1e4.txt`) plus generator scripts (and one uncertified experimental file `witness_curved_eps1e4_kap2e4_uncertified.txt`, unused by `replay_all.sh`).
- `replay_all.sh` — Portable one-command end-to-end verification of all three tracks across Linux and macOS (`CC=clang` or `CC=gcc`).
- `MANIFEST.sha256` — SHA-256 integrity manifest of all 45 source, witness, and documentation files.

## Requirements & One-Command Reproduction

- **Compilers & libraries:** Any C11 compiler (`clang` or `gcc`, compiled with `-O3 -Wall -Wextra -Werror -std=c11`, no `-ffast-math`), GMP + MPFR (`apt-get install libmpfr-dev libgmp-dev` on Debian/Ubuntu; `dnf install mpfr-devel gmp-devel` on Fedora; `brew install gmp mpfr` on macOS).
- **Python:** Python 3.9+ standard library only (always invoked with `PYTHONDONTWRITEBYTECODE=1 python3 -B`).
- **Lean 4:** `leanprover/lean4:v4.35.0` (`lean4/lean-toolchain`, zero external dependencies).

```bash
# Verify file integrity (portable across Linux sha256sum and macOS shasum)
sha256sum -c MANIFEST.sha256   # or: shasum -a 256 -c MANIFEST.sha256

# Full 3-track certification replay (~8.5 minutes on Apple Silicon; respects CC=clang or CC=gcc)
bash ./replay_all.sh
```
