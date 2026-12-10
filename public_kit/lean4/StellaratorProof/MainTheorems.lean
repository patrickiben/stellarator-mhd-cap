import StellaratorProof.ExactRat
import StellaratorProof.RealField
import StellaratorProof.BanachContraction

/-!
# Machine-Checked Newton-Kantorovich Banach Assembly for 3D Stellarator Equilibria

Standalone, zero-Mathlib, zero-`sorry`, zero-custom-axiom Lean 4 formalization of the
Banach contraction closure, pressure positivity, and genuinely 3D non-symmetric shaping
witnesses for sharp-boundary (MRxMHD) stellarator equilibria — BOTH straight periodic
solid-core stellarators (Theorems 1a & 1b) AND curved 3D toroidal shell stellarators
embedded in curved Euclidean `ℝ³` (Theorem 2).

Scope note (epistemic honesty):
  Lean 4 machine-checks ONLY the abstract Banach contraction assembly and exact rational
  inequalities — NOT the continuum PDE directly inside Lean:
    (a) Exact rational witness inequalities via kernel `decide` (no `native_decide`),
    (b) The from-scratch Banach Contraction Mapping Theorem on closed balls `B_r(0)`
        in any complete normed space over any `OrderedRealField R`,
    (c) Self-map preservation `T(B_r) ⊆ B_r` and strict contraction `K_lip = κ₀ + L₂ r < 1`,
    (d) Existence and local uniqueness of a fixed point `v* ∈ B_r(0)` (`T_map v* = v*`, which
        represents `F(η̃ + v*) = 0` once the PDE operator hypotheses are discharged),
    (e) Strict positivity of the plasma pressure jump `Δp(η*) > 0` and strict non-vanishing
        of the two incommensurate 3D helical modes `(2, 1)` and `(-3, 2)` (det = 7 ≠ 0),
        plus the Shafranov shift `(1, 0)` and toroidal-helical sideband `(1, 1)` for curved tori.
  All continuum PDE, Bochner `H²_s`, Bessel/Wronskian, expanded Piola, and Chebyshev-Fourier
  hypotheses for Theorems 1a, 1b, and 2 (`ε = 10⁻⁴, 2×10⁻⁴`) are certified by Track 2 (192-bit
  outward-rounded C/MPFR, gated via exact `mpfr_cmp_q` against every rational in
  `ExactWitness.lean`) and exposed transparently as typed hypotheses (ZERO hidden axioms).
  Track 1 (Exact-ℚ Python) independently certifies smaller-amplitude regimes
  (`ε ∈ {10⁻¹¹, 1/(2×10⁹), 1/(4×10⁷)}`) and exports high-mode Bochner benchmarks.
-/

namespace StellaratorProof.Main

open ExactQ OrderedRealField Banach

/-- Exact rational parameters and kernel-decidable certificate inequalities for a 3D equilibrium. -/
structure WitnessData where
  delta0    : ExactQ
  kappa0    : ExactQ
  L2        : ExactQ
  r_ball    : ExactQ
  dp_lo     : ExactQ
  eta21_mag : ExactQ
  wE21      : ExactQ
  eta32_mag : ExactQ
  wE32      : ExactQ
  h_r_pos     : ExactQ.zero <q r_ball
  h_delta_nn  : ExactQ.zero ≤q delta0
  h_kappa_nn  : ExactQ.zero ≤q kappa0
  h_L2_nn     : ExactQ.zero ≤q L2
  h_selfmap   : delta0 + (kappa0 + ExactQ.div2 L2 * r_ball) * r_ball <q r_ball
  h_slope_lt1 : kappa0 + L2 * r_ball <q ExactQ.one
  h_dp_pos    : ExactQ.zero <q dp_lo
  h_wE21_pos  : ExactQ.zero <q wE21
  h_wE32_pos  : ExactQ.zero <q wE32
  h_eta21_nz  : r_ball <q eta21_mag * wE21
  h_eta32_nz  : r_ball <q eta32_mag * wE32

/-- Extension of `WitnessData` for curved 3D toroidal shells in `ℝ³`, certifying also the
    Shafranov shift `(1, 0)` and the nonlinear toroidal-helical sideband `(1, 1)`. -/
structure CurvedWitnessData extends WitnessData where
  eta10_mag : ExactQ
  wE10      : ExactQ
  eta11_mag : ExactQ
  wE11      : ExactQ
  h_wE10_pos : ExactQ.zero <q wE10
  h_wE11_pos : ExactQ.zero <q wE11
  h_eta10_nz : r_ball <q eta10_mag * wE10
  h_eta11_nz : r_ball <q eta11_mag * wE11

/-- Derived exact rational contraction slope `K_lip = kappa0 + L2 * r_ball`. -/
def WitnessData.K_lip (W : WitnessData) : ExactQ :=
  W.kappa0 + W.L2 * W.r_ball

/-- Derived exact rational self-map upper bound `T_self = delta0 + (kappa0 + (L2/2)*r)*r`. -/
def WitnessData.T_self (W : WitnessData) : ExactQ :=
  W.delta0 + (W.kappa0 + ExactQ.div2 W.L2 * W.r_ball) * W.r_ball

/-- Typed continuum PDE & functional-analytic interface (ZERO global axioms). -/
structure StellaratorCertInterface (R : Type) [F : OrderedRealField R] (W : WitnessData) where
  /-- Complete normed space `X = dot-ell^1_{3/2,even}(Z^2)` equipped with the E-norm `||·||_E`. -/
  E_space : CompleteNormedSpace R
  sub_zero_eq : ∀ a b : E_space.V, E_space.sub a b = E_space.zero → a = b
  /-- Fixed-point operator `T(v) = v - DF(0)^{-1} F(η̃ + v)`. -/
  T_map : E_space.V → E_space.V
  /-- Certified Newton-step residual at trial `v = 0` (`η̃`): `||T(0)||_E ≤ delta0`. -/
  cert_residual : F.le (E_space.norm (T_map E_space.zero)) (F.ofQ W.delta0)
  /-- Certified self-map growth on `B_r(0)` from Taylor integral bound:
      `||T(v) - T(0)||_E ≤ (kappa0 + (L2/2) * r) * r` for all `v ∈ B_r(0)`. -/
  cert_ball_growth : ∀ v : E_space.V,
    F.le (E_space.norm v) (F.ofQ W.r_ball) →
    F.le (E_space.norm (E_space.sub (T_map v) (T_map E_space.zero)))
         (F.mul (F.ofQ (W.kappa0 + ExactQ.div2 W.L2 * W.r_ball)) (F.ofQ W.r_ball))
  /-- Certified contraction Lipschitz bound on `B_r(0)`:
      `||T(v1) - T(v2)||_E ≤ (kappa0 + L2 * r) * ||v1 - v2||_E`. -/
  cert_contraction : ∀ v1 v2 : E_space.V,
    F.le (E_space.norm v1) (F.ofQ W.r_ball) →
    F.le (E_space.norm v2) (F.ofQ W.r_ball) →
    F.le (E_space.norm (E_space.sub (T_map v1) (T_map v2)))
         (F.mul (F.ofQ W.K_lip) (E_space.norm (E_space.sub v1 v2)))
  /-- Pressure jump functional `Δp(η̃ + v)` and certified lower bound on `B_r(0)`. -/
  pressure_jump : E_space.V → R
  cert_pressure_lo : ∀ v : E_space.V,
    F.le (E_space.norm v) (F.ofQ W.r_ball) →
    F.le (F.ofQ W.dp_lo) (pressure_jump v)
  /-- Helicity-1 `(2, 1)` and Helicity-2 `(-3, 2)` Fourier mode magnitudes of `η̃ + v`,
      and E-norm projection bounds `w_E * |mode(v) - mode(0)| ≤ ||v||_E`. -/
  abs_eta21 : E_space.V → R
  abs_eta32 : E_space.V → R
  cert_eta21_tri : ∀ v : E_space.V,
    F.le (F.ofQ W.eta21_mag)
         (F.add (abs_eta21 v) (OrderedRealField.div (E_space.norm v) (F.ofQ W.wE21)))
  cert_eta32_tri : ∀ v : E_space.V,
    F.le (F.ofQ W.eta32_mag)
         (F.add (abs_eta32 v) (OrderedRealField.div (E_space.norm v) (F.ofQ W.wE32)))

/-- Extended typed PDE interface for curved 3D toroidal shell equilibria in `ℝ³`. -/
structure CurvedStellaratorCertInterface (R : Type) [F : OrderedRealField R] (W : CurvedWitnessData)
    extends StellaratorCertInterface R W.toWitnessData where
  abs_eta10 : E_space.V → R
  abs_eta11 : E_space.V → R
  cert_eta10_tri : ∀ v : E_space.V,
    F.le (F.ofQ W.eta10_mag)
         (F.add (abs_eta10 v) (OrderedRealField.div (E_space.norm v) (F.ofQ W.wE10)))
  cert_eta11_tri : ∀ v : E_space.V,
    F.le (F.ofQ W.eta11_mag)
         (F.add (abs_eta11 v) (OrderedRealField.div (E_space.norm v) (F.ofQ W.wE11)))

variable {R : Type} [F : OrderedRealField R]

theorem K_lip_nonneg (W : WitnessData) : F.le F.zero (F.ofQ (R := R) W.K_lip) := by
  unfold WitnessData.K_lip
  rw [F.ofQ_add, F.ofQ_mul]
  have hk : F.le F.zero (F.ofQ (R := R) W.kappa0) := by
    rw [← F.ofQ_zero]; exact F.ofQ_le W.h_kappa_nn
  have hL : F.le F.zero (F.ofQ (R := R) W.L2) := by
    rw [← F.ofQ_zero]; exact F.ofQ_le W.h_L2_nn
  have hr : F.le F.zero (F.ofQ (R := R) W.r_ball) := by
    rw [← F.ofQ_zero]; exact le_of_lt (F.ofQ_lt W.h_r_pos)
  have hmul : F.le F.zero (F.mul (F.ofQ (R := R) W.L2) (F.ofQ (R := R) W.r_ball)) := by
    have h := mul_le_mul_of_nonneg_left hr hL
    rw [mul_zero] at h
    exact h
  have hsum := add_le_add hk hmul
  rw [F.zero_add] at hsum
  exact hsum

/-- **Self-map preservation:** `T` maps the closed E-norm ball `B_r(0)` into `B_r(0)`. -/
theorem T_preserves_ball (W : WitnessData) (C : StellaratorCertInterface R W) :
    ∀ v : C.E_space.V,
      F.le (C.E_space.norm v) (F.ofQ W.r_ball) →
      F.le (C.E_space.norm (C.T_map v)) (F.ofQ W.r_ball) := by
  intro v hv
  have htri := norm_le_add_norm_sub C.E_space (C.T_map v) (C.T_map C.E_space.zero)
  have h1 := C.cert_residual
  have h2 := C.cert_ball_growth v hv
  have hsum := add_le_add h1 h2
  have h_eq : F.add (F.ofQ (R := R) W.delta0)
                    (F.mul (F.ofQ (R := R) (W.kappa0 + ExactQ.div2 W.L2 * W.r_ball))
                           (F.ofQ (R := R) W.r_ball))
              = F.ofQ (R := R) W.T_self := by
    unfold WitnessData.T_self
    rw [← F.ofQ_mul, ← F.ofQ_add]
  rw [h_eq] at hsum
  have hstrict : F.le (F.ofQ (R := R) W.T_self) (F.ofQ (R := R) W.r_ball) :=
    le_of_lt (F.ofQ_lt W.h_selfmap)
  exact F.le_trans (F.le_trans htri hsum) hstrict

/-- Helper: strict positivity of a certified mode amplitude `|mode(v)| > 0` on `B_r(0)`
    from `r < mag * wE` and `mag ≤ |mode(v)| + ||v||_E / wE`. -/
theorem mode_strictly_nonzero
    {magQ wEQ rQ : ExactQ} {nv am : R}
    (hwE : ExactQ.zero <q wEQ)
    (hr_lt : rQ <q magQ * wEQ)
    (hnv : F.le nv (F.ofQ rQ))
    (htri : F.le (F.ofQ magQ) (F.add am (OrderedRealField.div nv (F.ofQ wEQ)))) :
    F.lt F.zero am := by
  have hwE_pos : F.lt F.zero (F.ofQ (R := R) wEQ) := by
    rw [← F.ofQ_zero]; exact F.ofQ_lt hwE
  have hinv_pos : F.lt F.zero (F.inv (F.ofQ (R := R) wEQ)) := inv_pos hwE_pos
  have hdiv_le : F.le (OrderedRealField.div nv (F.ofQ wEQ))
                      (OrderedRealField.div (F.ofQ rQ) (F.ofQ wEQ)) :=
    mul_le_mul_of_nonneg_right hnv (le_of_lt hinv_pos)
  have hdiv_lt_mag : F.lt (OrderedRealField.div (F.ofQ (R := R) rQ) (F.ofQ wEQ)) (F.ofQ magQ) := by
    have hlt : F.lt (F.ofQ (R := R) rQ) (F.mul (F.ofQ magQ) (F.ofQ wEQ)) := by
      rw [← F.ofQ_mul]; exact F.ofQ_lt hr_lt
    have h1 := mul_lt_mul_of_pos_right hlt hinv_pos
    rw [F.mul_assoc, F.mul_inv_cancel _ (ne_of_gt hwE_pos), mul_one] at h1
    exact h1
  have hnv_lt_mag : F.lt (OrderedRealField.div nv (F.ofQ wEQ)) (F.ofQ magQ) :=
    lt_of_le_of_lt hdiv_le hdiv_lt_mag
  have hlt_add : F.lt (OrderedRealField.div nv (F.ofQ wEQ))
                      (F.add am (OrderedRealField.div nv (F.ofQ wEQ))) :=
    lt_of_lt_of_le hnv_lt_mag htri
  have hsub := sub_pos_of_lt hlt_add
  have hsimp : OrderedRealField.sub (F.add am (OrderedRealField.div nv (F.ofQ wEQ)))
                                    (OrderedRealField.div nv (F.ofQ wEQ)) = am :=
    sub_add_cancel am (OrderedRealField.div nv (F.ofQ wEQ))
  rw [hsimp] at hsub
  exact hsub

/-- **Main Theorem (Straight Solid-Core & General 3D Equilibria):**
    Existence, local uniqueness in `B_r(0)`, strict pressure jump `Δp > 0`, and genuine 3D
    non-symmetry (`|η*_{2,1}| > 0` and `|η*_{-3,2}| > 0`, det [[2,1],[-3,2]] = 7 ≠ 0). -/
theorem exists_unique_3d_stellarator_equilibrium
    (W : WitnessData) (C : StellaratorCertInterface R W) :
    ∃ v : C.E_space.V,
      F.le (C.E_space.norm v) (F.ofQ W.r_ball) ∧
      C.T_map v = v ∧
      (∀ v' : C.E_space.V, F.le (C.E_space.norm v') (F.ofQ W.r_ball) → C.T_map v' = v' → v' = v) ∧
      F.lt F.zero (C.pressure_jump v) ∧
      F.lt F.zero (C.abs_eta21 v) ∧
      F.lt F.zero (C.abs_eta32 v) := by
  have hr_nn : F.le F.zero (F.ofQ (R := R) W.r_ball) := by
    rw [← F.ofQ_zero]; exact le_of_lt (F.ofQ_lt W.h_r_pos)
  have hq0 : F.le F.zero (F.ofQ (R := R) W.K_lip) := K_lip_nonneg W
  have hq1 : F.lt (F.ofQ (R := R) W.K_lip) F.one := by
    rw [← F.ofQ_one]; exact F.ofQ_lt W.h_slope_lt1
  rcases Banach.exists_unique_fixed_point_closed_ball
      C.E_space C.sub_zero_eq C.T_map (F.ofQ W.r_ball) (F.ofQ W.K_lip)
      hr_nn hq0 hq1 (T_preserves_ball W C) C.cert_contraction
    with ⟨v, hv_ball, hv_fix, hv_uniq⟩
  have hdp_pos : F.lt F.zero (C.pressure_jump v) := by
    have h0 : F.lt F.zero (F.ofQ (R := R) W.dp_lo) := by
      rw [← F.ofQ_zero]; exact F.ofQ_lt W.h_dp_pos
    exact lt_of_lt_of_le h0 (C.cert_pressure_lo v hv_ball)
  have h21_pos : F.lt F.zero (C.abs_eta21 v) :=
    mode_strictly_nonzero W.h_wE21_pos W.h_eta21_nz hv_ball (C.cert_eta21_tri v)
  have h32_pos : F.lt F.zero (C.abs_eta32 v) :=
    mode_strictly_nonzero W.h_wE32_pos W.h_eta32_nz hv_ball (C.cert_eta32_tri v)
  exact ⟨v, hv_ball, hv_fix, hv_uniq, hdp_pos, h21_pos, h32_pos⟩

/-- **Curved 3D Toroidal Shell Theorem in Curved Euclidean `ℝ³`:**
    Proves existence, local uniqueness, `Δp > 0`, both incommensurate 3D helical modes
    `(2, 1)` and `(-3, 2)`, PLUS strictly nonzero Shafranov shift `(1, 0)` and
    nonlinear toroidal-helical sideband coupling `(1, 1)`. -/
theorem exists_unique_curved_toroidal_stellarator
    (W : CurvedWitnessData) (C : CurvedStellaratorCertInterface R W) :
    ∃ v : C.E_space.V,
      F.le (C.E_space.norm v) (F.ofQ W.r_ball) ∧
      C.T_map v = v ∧
      (∀ v' : C.E_space.V, F.le (C.E_space.norm v') (F.ofQ W.r_ball) → C.T_map v' = v' → v' = v) ∧
      F.lt F.zero (C.pressure_jump v) ∧
      F.lt F.zero (C.abs_eta21 v) ∧
      F.lt F.zero (C.abs_eta32 v) ∧
      F.lt F.zero (C.abs_eta10 v) ∧
      F.lt F.zero (C.abs_eta11 v) := by
  rcases exists_unique_3d_stellarator_equilibrium W.toWitnessData C.toStellaratorCertInterface
    with ⟨v, hv_ball, hv_fix, hv_uniq, hdp_pos, h21_pos, h32_pos⟩
  have h10_pos : F.lt F.zero (C.abs_eta10 v) :=
    mode_strictly_nonzero W.h_wE10_pos W.h_eta10_nz hv_ball (C.cert_eta10_tri v)
  have h11_pos : F.lt F.zero (C.abs_eta11 v) :=
    mode_strictly_nonzero W.h_wE11_pos W.h_eta11_nz hv_ball (C.cert_eta11_tri v)
  exact ⟨v, hv_ball, hv_fix, hv_uniq, hdp_pos, h21_pos, h32_pos, h10_pos, h11_pos⟩

end StellaratorProof.Main
