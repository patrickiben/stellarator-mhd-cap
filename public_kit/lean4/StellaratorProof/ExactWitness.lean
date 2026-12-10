import StellaratorProof.MainTheorems

/-!
# Kernel-Decided Exact Rational Witnesses for Theorems 1a, 1b, and 2

Every exact rational constant below is independently certified in 192-bit outward-rounded
MPFR via exact `mpfr_cmp_q` gates inside `mpfr/cert_3d_stellarator_nk_mpfr.c`.
Every inequality in every witness record is verified purely by Lean 4's trusted kernel
via `decide` (ZERO `native_decide`, ZERO `sorry`, ZERO custom axioms).

Repair of 2026-12-07 (audit copy): the `kappa0` records were re-gated after the omitted
`[d_u N(eta~) - d_u N(0)][psi]` term was added to the Tier 1/2 bound (6413 -> 6415, 8485 -> 8488,
9104 -> 9109 per 10000). The analytic bounds still enter only through the certificate interface.

M1 variant C (2026-12-07): the unproved outer-half decay constants of `tiers12_iv.h`
were replaced (`dec_half_H2` by the full-annulus bound; the decay on |E'| by a comparison bound),
and the `kappa0` records re-gated again (6415 -> 6804, 8488 -> 9123, 9109 -> 9380 per 10000).
The complete proof of the outer-half |E'| comparison lemma (independently cold-verified by two
auditors) and all companion PDE/Riccati/trace lemmas is documented in `docs/PROOF_DOCUMENT.md`.
-/

namespace StellaratorProof.Witnesses

open ExactQ OrderedRealField StellaratorProof.Main

/-- **Theorem 1a Witness:** Solid-core straight periodic 3D two-helicity stellarator
    at `ε = 1/10,000` (physical wall amplitude `r₂ ε = 2 × 10⁻⁴`, 20,000,000× Stage 1). -/
def witness_theorem1a : WitnessData where
  delta0    := ExactQ.mk 34     10000000000000 (by decide)  -- 3.4e-12   (MPFR <= 3.375e-12)
  kappa0    := ExactQ.mk 6804   10000          (by decide)  -- 0.6804    (MPFR <= 0.68030; was 6415, re-gated after M1 variant C)
  L2        := ExactQ.mk 5200000 1             (by decide)  -- 5.2e6     (MPFR <= 5.1454e6 after repair C2)
  r_ball    := ExactQ.mk 2      100000000000   (by decide)  -- 2.0e-11
  dp_lo     := ExactQ.mk 124999 1000000        (by decide)  -- 0.124999  (MPFR >= 0.12499997)
  eta21_mag := ExactQ.mk 9594   100000000      (by decide)  -- 9.594e-5  (MPFR >= 9.594931e-5)
  wE21      := ExactQ.mk 4119   1000           (by decide)  -- 4.119     (MPFR >= 4.119470)
  eta32_mag := ExactQ.mk 1744   100000000      (by decide)  -- 1.744e-5  (MPFR >= 1.744392e-5)
  wE32      := ExactQ.mk 2263   1000           (by decide)  -- 2.263     (MPFR >= 2.263862)
  h_r_pos     := by decide
  h_delta_nn  := by decide
  h_kappa_nn  := by decide
  h_L2_nn     := by decide
  h_selfmap   := by decide
  h_slope_lt1 := by decide
  h_dp_pos    := by decide
  h_wE21_pos  := by decide
  h_wE32_pos  := by decide
  h_eta21_nz  := by decide
  h_eta32_nz  := by decide

/-- **Theorem 1b Witness:** Solid-core straight periodic 3D two-helicity stellarator
    at `ε = 1/5,000` (physical wall amplitude `r₂ ε = 4 × 10⁻⁴`, 40,000,000× Stage 1!). -/
def witness_theorem1b : WitnessData where
  delta0    := ExactQ.mk 57     1000000000000  (by decide)  -- 5.7e-11   (MPFR <= 5.643e-11)
  kappa0    := ExactQ.mk 9123   10000          (by decide)  -- 0.9123    (MPFR <= 0.91223; was 8488, re-gated after M1 variant C)
  L2        := ExactQ.mk 10100000 1            (by decide)  -- 1.01e7    (MPFR <= 1.0097e7 after repair C2)
  r_ball    := ExactQ.mk 75     100000000000   (by decide)  -- 7.5e-10
  dp_lo     := ExactQ.mk 124998 1000000        (by decide)  -- 0.124998  (MPFR >= 0.12499805 after M1 variant C)
  eta21_mag := ExactQ.mk 19189  100000000      (by decide)  -- 1.9189e-4 (MPFR >= 1.918986e-4)
  wE21      := ExactQ.mk 4119   1000           (by decide)  -- 4.119     (MPFR >= 4.119470)
  eta32_mag := ExactQ.mk 3488   100000000      (by decide)  -- 3.488e-5  (MPFR >= 3.488785e-5)
  wE32      := ExactQ.mk 2263   1000           (by decide)  -- 2.263     (MPFR >= 2.263862)
  h_r_pos     := by decide
  h_delta_nn  := by decide
  h_kappa_nn  := by decide
  h_L2_nn     := by decide
  h_selfmap   := by decide
  h_slope_lt1 := by decide
  h_dp_pos    := by decide
  h_wE21_pos  := by decide
  h_wE32_pos  := by decide
  h_eta21_nz  := by decide
  h_eta32_nz  := by decide

/-- **Theorem 2 Witness:** Curved 3D toroidal shell stellarator embedded in curved Euclidean `ℝ³`
    at `κ_tor = 1/R₀ = 1/10,000`, `ε = 1/10,000`, with certified Shafranov shift `(1, 0)` and
    nonlinear toroidal-helical sideband coupling `(1, 1)`. -/
def witness_theorem2_curved : CurvedWitnessData where
  delta0    := ExactQ.mk 31     1000000000000  (by decide)  -- 3.1e-11   (MPFR <= 3.015e-11)
  kappa0    := ExactQ.mk 9380   10000          (by decide)  -- 0.9380    (MPFR <= 0.93798; was 9109, re-gated after M1 variant C)
  L2        := ExactQ.mk 9800000 1             (by decide)  -- 9.8e6     (MPFR <= 9.7741e6 after repair C2)
  r_ball    := ExactQ.mk 70     100000000000   (by decide)  -- 7.0e-10
  dp_lo     := ExactQ.mk 124998 1000000        (by decide)  -- 0.124998  (MPFR >= 0.12499880 after M1 variant C)
  eta21_mag := ExactQ.mk 9349   100000000      (by decide)  -- 9.349e-5  (MPFR >= 9.349092e-5)
  wE21      := ExactQ.mk 4227   1000           (by decide)  -- 4.227     (MPFR >= 4.227794)
  eta32_mag := ExactQ.mk 1689   100000000      (by decide)  -- 1.689e-5  (MPFR >= 1.689999e-5)
  wE32      := ExactQ.mk 2336   1000           (by decide)  -- 2.336     (MPFR >= 2.336725)
  eta10_mag := ExactQ.mk 21362  100000000      (by decide)  -- 2.1362e-4 (MPFR >= 2.136294e-4)
  wE10      := ExactQ.mk 235    1000           (by decide)  -- 0.235     (MPFR >= 0.235702)
  eta11_mag := ExactQ.mk 131    10000000000    (by decide)  -- 1.31e-8   (MPFR >= 1.310870e-8)
  wE11      := ExactQ.mk 5669   1000           (by decide)  -- 5.669     (MPFR >= 5.669186)
  h_r_pos     := by decide
  h_delta_nn  := by decide
  h_kappa_nn  := by decide
  h_L2_nn     := by decide
  h_selfmap   := by decide
  h_slope_lt1 := by decide
  h_dp_pos    := by decide
  h_wE21_pos  := by decide
  h_wE32_pos  := by decide
  h_eta21_nz  := by decide
  h_eta32_nz  := by decide
  h_wE10_pos  := by decide
  h_wE11_pos  := by decide
  h_eta10_nz  := by decide
  h_eta11_nz  := by decide

variable {R : Type} [F : OrderedRealField R]

theorem theorem1a_straight_eps1e4
    (C : StellaratorCertInterface R witness_theorem1a) :
    ∃ v : C.E_space.V,
      F.le (C.E_space.norm v) (F.ofQ witness_theorem1a.r_ball) ∧
      C.T_map v = v ∧
      (∀ v' : C.E_space.V, F.le (C.E_space.norm v') (F.ofQ witness_theorem1a.r_ball) → C.T_map v' = v' → v' = v) ∧
      F.lt F.zero (C.pressure_jump v) ∧
      F.lt F.zero (C.abs_eta21 v) ∧
      F.lt F.zero (C.abs_eta32 v) :=
  exists_unique_3d_stellarator_equilibrium witness_theorem1a C

theorem theorem1b_straight_eps2e4
    (C : StellaratorCertInterface R witness_theorem1b) :
    ∃ v : C.E_space.V,
      F.le (C.E_space.norm v) (F.ofQ witness_theorem1b.r_ball) ∧
      C.T_map v = v ∧
      (∀ v' : C.E_space.V, F.le (C.E_space.norm v') (F.ofQ witness_theorem1b.r_ball) → C.T_map v' = v' → v' = v) ∧
      F.lt F.zero (C.pressure_jump v) ∧
      F.lt F.zero (C.abs_eta21 v) ∧
      F.lt F.zero (C.abs_eta32 v) :=
  exists_unique_3d_stellarator_equilibrium witness_theorem1b C

theorem theorem2_curved_toroidal_shell
    (C : CurvedStellaratorCertInterface R witness_theorem2_curved) :
    ∃ v : C.E_space.V,
      F.le (C.E_space.norm v) (F.ofQ witness_theorem2_curved.r_ball) ∧
      C.T_map v = v ∧
      (∀ v' : C.E_space.V, F.le (C.E_space.norm v') (F.ofQ witness_theorem2_curved.r_ball) → C.T_map v' = v' → v' = v) ∧
      F.lt F.zero (C.pressure_jump v) ∧
      F.lt F.zero (C.abs_eta21 v) ∧
      F.lt F.zero (C.abs_eta32 v) ∧
      F.lt F.zero (C.abs_eta10 v) ∧
      F.lt F.zero (C.abs_eta11 v) :=
  exists_unique_curved_toroidal_stellarator witness_theorem2_curved C

end StellaratorProof.Witnesses
