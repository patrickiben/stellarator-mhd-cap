import StellaratorProof.AlgebraicPiolaSurface

/-!
# Proposition 5.2 — Cancellation-Free Positive Remainder Identities and Nonnegativity

Standalone, zero-Mathlib, zero-`sorry`, zero-`native_decide`, zero-custom-axiom Lean 4
formalization over any `OrderedRealField R` of the core `(1 - x)⁻²` remainder identity
and all seven cancellation-free positive remainder decompositions in `mpfr/tiers12_iv.h`,
together with their deductively verified nonnegativity.
-/

namespace StellaratorProof.Algebra

open ExactQ OrderedRealField

section Remainders

variable {R : Type} [F : OrderedRealField R]

local infixl:65 " +ᵣ " => F.add
local infixl:65 " -ᵣ " => OrderedRealField.sub (F := F)
local infixl:70 " *ᵣ " => F.mul
local prefix:75 "~ᵣ "  => F.neg

/-- **Core `(1 - x)⁻²` Cancellation-Free Remainder Identity (Proposition 5.2 Proof):** -/
theorem core_inv_sq_rem (M x invJ : R) (hinv : (F.one -ᵣ x) *ᵣ invJ = F.one) :
    let invJ2 := invJ *ᵣ invJ;
    ((F.one +ᵣ M) *ᵣ invJ2 -ᵣ F.one) +ᵣ (twoR *ᵣ (x *ᵣ x) *ᵣ invJ2)
      = (M +ᵣ twoR *ᵣ x +ᵣ x *ᵣ x) *ᵣ invJ2 := by
  dsimp only
  have h1 : (~ᵣ F.one) = ~ᵣ (((F.one -ᵣ x) *ᵣ (F.one -ᵣ x)) *ᵣ (invJ *ᵣ invJ)) := by
    apply congrArg F.neg
    have hmul : ((F.one -ᵣ x) *ᵣ invJ) *ᵣ ((F.one -ᵣ x) *ᵣ invJ) = F.one *ᵣ F.one := by rw [hinv]
    calc F.one = F.one *ᵣ F.one := (F.one_mul F.one).symm
         _ = ((F.one -ᵣ x) *ᵣ invJ) *ᵣ ((F.one -ᵣ x) *ᵣ invJ) := hmul.symm
         _ = ((F.one -ᵣ x) *ᵣ (F.one -ᵣ x)) *ᵣ (invJ *ᵣ invJ) := by ac_rfl
  rw [sub_def_eq ((F.one +ᵣ M) *ᵣ (invJ *ᵣ invJ)) F.one, h1]
  generalize (invJ *ᵣ invJ) = J2
  simp only [sub_def_eq, twoR_def_eq, neg_add_distrib, neg_neg,
             F.left_distrib, right_distrib, neg_mul, mul_neg, F.one_mul, mul_one, F.mul_assoc]
  calc _
    = (J2 +ᵣ (~ᵣ J2)) +ᵣ (x *ᵣ (x *ᵣ J2) +ᵣ (~ᵣ (x *ᵣ (x *ᵣ J2))))
      +ᵣ ((M *ᵣ J2 +ᵣ (x *ᵣ J2 +ᵣ x *ᵣ J2)) +ᵣ x *ᵣ (x *ᵣ J2)) := by ac_rfl
    _ = (M *ᵣ J2 +ᵣ (x *ᵣ J2 +ᵣ x *ᵣ J2)) +ᵣ x *ᵣ (x *ᵣ J2) := by
        rw [add_right_neg, add_right_neg, F.zero_add, F.zero_add]

/-- Helper identity `inv_r = 1 + r * inv_r` when `(1 - r) * inv_r = 1`. -/
theorem inv_one_sub_decomp (r inv_r : R) (h : (F.one -ᵣ r) *ᵣ inv_r = F.one) :
    inv_r = F.one +ᵣ r *ᵣ inv_r := by
  have h1 : (F.one -ᵣ r) *ᵣ inv_r +ᵣ r *ᵣ inv_r = F.one +ᵣ r *ᵣ inv_r :=
    congrArg (fun z => z +ᵣ r *ᵣ inv_r) h
  rw [sub_mul, F.one_mul, add_sub_cancel] at h1
  exact h1

/-- **Proposition 5.2(1) — Bulk Operator Remainder `DL_diff` Identity:** -/
theorem rem1_DL_diff_eq
    (rho_m1 inv_rho hs0 invJ ht0 hp2e e2h0_m1 es_max sqrt2R
     drho_v c0 cd1 vhs0 hp0 D_num_ss : R)
    (hrho : (F.one -ᵣ rho_m1) *ᵣ inv_rho = F.one)
    (hJ   : (F.one -ᵣ hs0) *ᵣ invJ = F.one) :
    let hat_rho  := F.one +ᵣ rho_m1
    let e2h0     := F.one +ᵣ e2h0_m1
    let irho_m1  := rho_m1 *ᵣ inv_rho
    let ire2h_m1 := irho_m1 *ᵣ e2h0 +ᵣ e2h0_m1
    let dir_e2h  := (drho_v *ᵣ (inv_rho *ᵣ inv_rho) +ᵣ twoR *ᵣ inv_rho *ᵣ c0) *ᵣ e2h0
    let N_ss     := hat_rho *ᵣ (F.one +ᵣ ht0 *ᵣ ht0) +ᵣ inv_rho *ᵣ e2h0 *ᵣ hp2e
    let N_ss_m1  := rho_m1 +ᵣ hat_rho *ᵣ (ht0 *ᵣ ht0) +ᵣ inv_rho *ᵣ e2h0 *ᵣ hp2e
    let DL_0     := (twoR +ᵣ F.one) *ᵣ vhs0 +ᵣ twoR *ᵣ c0 +ᵣ sqrt2R *ᵣ (F.one +ᵣ es_max) *ᵣ cd1
    let DL_2nd   := (D_num_ss *ᵣ invJ +ᵣ N_ss *ᵣ (invJ *ᵣ invJ) *ᵣ vhs0)
                    +ᵣ sqrt2R *ᵣ (drho_v *ᵣ ht0 +ᵣ hat_rho *ᵣ cd1)
                    +ᵣ sqrt2R *ᵣ es_max *ᵣ (dir_e2h *ᵣ hp0 +ᵣ inv_rho *ᵣ e2h0 *ᵣ cd1)
                    +ᵣ (drho_v *ᵣ (F.one +ᵣ hs0) +ᵣ hat_rho *ᵣ vhs0)
                    +ᵣ (dir_e2h *ᵣ (F.one +ᵣ hs0) +ᵣ inv_rho *ᵣ e2h0 *ᵣ vhs0)
    (DL_2nd -ᵣ DL_0) +ᵣ twoR *ᵣ (hs0 *ᵣ hs0) *ᵣ (invJ *ᵣ invJ) *ᵣ vhs0
      = (D_num_ss *ᵣ invJ +ᵣ (N_ss_m1 +ᵣ twoR *ᵣ hs0 +ᵣ hs0 *ᵣ hs0) *ᵣ (invJ *ᵣ invJ) *ᵣ vhs0)
        +ᵣ sqrt2R *ᵣ (drho_v *ᵣ ht0 +ᵣ rho_m1 *ᵣ cd1)
        +ᵣ sqrt2R *ᵣ es_max *ᵣ (dir_e2h *ᵣ hp0 +ᵣ ire2h_m1 *ᵣ cd1)
        +ᵣ (drho_v *ᵣ (F.one +ᵣ hs0) +ᵣ rho_m1 *ᵣ vhs0)
        +ᵣ (dir_e2h *ᵣ hs0 +ᵣ drho_v *ᵣ (inv_rho *ᵣ inv_rho) *ᵣ e2h0
            +ᵣ ire2h_m1 *ᵣ (twoR *ᵣ c0 +ᵣ vhs0)) := by
  dsimp only
  have h_ir := inv_one_sub_decomp rho_m1 inv_rho hrho
  have h_ire :
      inv_rho *ᵣ (F.one +ᵣ e2h0_m1)
    = F.one +ᵣ ((rho_m1 *ᵣ inv_rho) *ᵣ (F.one +ᵣ e2h0_m1) +ᵣ e2h0_m1) := by
    conv => lhs; arg 1; rw [h_ir]
    simp only [F.left_distrib, right_distrib, F.one_mul, mul_one]; ac_rfl
  have h_N :
      (F.one +ᵣ rho_m1) *ᵣ (F.one +ᵣ ht0 *ᵣ ht0) +ᵣ inv_rho *ᵣ (F.one +ᵣ e2h0_m1) *ᵣ hp2e
    = F.one +ᵣ (rho_m1 +ᵣ (F.one +ᵣ rho_m1) *ᵣ (ht0 *ᵣ ht0) +ᵣ inv_rho *ᵣ (F.one +ᵣ e2h0_m1) *ᵣ hp2e) := by
    simp only [F.left_distrib, right_distrib, F.one_mul, mul_one]; ac_rfl
  have h_dir :
      ((drho_v *ᵣ (inv_rho *ᵣ inv_rho) +ᵣ twoR *ᵣ inv_rho *ᵣ c0) *ᵣ (F.one +ᵣ e2h0_m1)) *ᵣ (F.one +ᵣ hs0)
    = ((drho_v *ᵣ (inv_rho *ᵣ inv_rho) +ᵣ twoR *ᵣ inv_rho *ᵣ c0) *ᵣ (F.one +ᵣ e2h0_m1)) *ᵣ hs0
      +ᵣ drho_v *ᵣ (inv_rho *ᵣ inv_rho) *ᵣ (F.one +ᵣ e2h0_m1)
      +ᵣ twoR *ᵣ c0 *ᵣ (F.one +ᵣ ((rho_m1 *ᵣ inv_rho) *ᵣ (F.one +ᵣ e2h0_m1) +ᵣ e2h0_m1)) := by
    rw [F.left_distrib, mul_one]
    have hd :
        (drho_v *ᵣ (inv_rho *ᵣ inv_rho) +ᵣ twoR *ᵣ inv_rho *ᵣ c0) *ᵣ (F.one +ᵣ e2h0_m1)
      = drho_v *ᵣ (inv_rho *ᵣ inv_rho) *ᵣ (F.one +ᵣ e2h0_m1)
        +ᵣ twoR *ᵣ c0 *ᵣ (inv_rho *ᵣ (F.one +ᵣ e2h0_m1)) := by
      simp only [right_distrib]; ac_rfl
    conv => lhs; arg 1; rw [hd, h_ire]
    ac_rfl
  rw [h_N, h_dir]
  generalize ((drho_v *ᵣ (inv_rho *ᵣ inv_rho) +ᵣ twoR *ᵣ inv_rho *ᵣ c0) *ᵣ (F.one +ᵣ e2h0_m1)) = DIR
  generalize (rho_m1 +ᵣ (F.one +ᵣ rho_m1) *ᵣ (ht0 *ᵣ ht0) +ᵣ inv_rho *ᵣ (F.one +ᵣ e2h0_m1) *ᵣ hp2e) = M1
  rw [h_ire]
  generalize ((rho_m1 *ᵣ inv_rho) *ᵣ (F.one +ᵣ e2h0_m1) +ᵣ e2h0_m1) = IRE
  have h_vblock :
      (M1 +ᵣ twoR *ᵣ hs0 +ᵣ hs0 *ᵣ hs0) *ᵣ (invJ *ᵣ invJ) *ᵣ vhs0
    = ((F.one +ᵣ M1) *ᵣ (invJ *ᵣ invJ) *ᵣ vhs0 -ᵣ vhs0)
      +ᵣ twoR *ᵣ (hs0 *ᵣ hs0) *ᵣ (invJ *ᵣ invJ) *ᵣ vhs0 := by
    have hc := (congrArg (fun z => z *ᵣ vhs0) (core_inv_sq_rem M1 hs0 invJ hJ)).symm
    calc (M1 +ᵣ twoR *ᵣ hs0 +ᵣ hs0 *ᵣ hs0) *ᵣ (invJ *ᵣ invJ) *ᵣ vhs0
        = (((F.one +ᵣ M1) *ᵣ (invJ *ᵣ invJ) -ᵣ F.one) +ᵣ twoR *ᵣ (hs0 *ᵣ hs0) *ᵣ (invJ *ᵣ invJ)) *ᵣ vhs0 := hc
      _ = ((F.one +ᵣ M1) *ᵣ (invJ *ᵣ invJ) *ᵣ vhs0 -ᵣ vhs0)
          +ᵣ twoR *ᵣ (hs0 *ᵣ hs0) *ᵣ (invJ *ᵣ invJ) *ᵣ vhs0 := by
            simp only [right_distrib, sub_mul, F.one_mul, F.mul_assoc]
  rw [h_vblock]
  generalize ((F.one +ᵣ M1) *ᵣ (invJ *ᵣ invJ) *ᵣ vhs0) = VB
  generalize (twoR *ᵣ (hs0 *ᵣ hs0) *ᵣ (invJ *ᵣ invJ) *ᵣ vhs0) = HS2
  generalize (drho_v *ᵣ (inv_rho *ᵣ inv_rho) *ᵣ (F.one +ᵣ e2h0_m1)) = DR2
  apply eq_of_sub_eq_zero
  simp only [sub_def_eq, twoR_def_eq, neg_add_distrib, neg_neg,
             F.left_distrib, right_distrib, F.one_mul, mul_one]
  have hIC : c0 *ᵣ IRE = IRE *ᵣ c0 := F.mul_comm _ _
  rw [hIC]
  calc _
    = (D_num_ss *ᵣ invJ +ᵣ (~ᵣ (D_num_ss *ᵣ invJ))) +ᵣ (VB +ᵣ (~ᵣ VB)) +ᵣ (HS2 +ᵣ (~ᵣ HS2))
      +ᵣ (sqrt2R *ᵣ (drho_v *ᵣ ht0) +ᵣ (~ᵣ (sqrt2R *ᵣ (drho_v *ᵣ ht0))))
      +ᵣ (sqrt2R *ᵣ cd1 +ᵣ (~ᵣ (sqrt2R *ᵣ cd1)))
      +ᵣ (sqrt2R *ᵣ (rho_m1 *ᵣ cd1) +ᵣ (~ᵣ (sqrt2R *ᵣ (rho_m1 *ᵣ cd1))))
      +ᵣ (sqrt2R *ᵣ es_max *ᵣ (DIR *ᵣ hp0) +ᵣ (~ᵣ (sqrt2R *ᵣ es_max *ᵣ (DIR *ᵣ hp0))))
      +ᵣ (sqrt2R *ᵣ es_max *ᵣ cd1 +ᵣ (~ᵣ (sqrt2R *ᵣ es_max *ᵣ cd1)))
      +ᵣ (sqrt2R *ᵣ es_max *ᵣ (IRE *ᵣ cd1) +ᵣ (~ᵣ (sqrt2R *ᵣ es_max *ᵣ (IRE *ᵣ cd1))))
      +ᵣ (drho_v +ᵣ (~ᵣ drho_v)) +ᵣ (drho_v *ᵣ hs0 +ᵣ (~ᵣ (drho_v *ᵣ hs0)))
      +ᵣ (rho_m1 *ᵣ vhs0 +ᵣ (~ᵣ (rho_m1 *ᵣ vhs0)))
      +ᵣ (DIR *ᵣ hs0 +ᵣ (~ᵣ (DIR *ᵣ hs0))) +ᵣ (DR2 +ᵣ (~ᵣ DR2))
      +ᵣ (vhs0 +ᵣ (~ᵣ vhs0)) +ᵣ (vhs0 +ᵣ (~ᵣ vhs0)) +ᵣ (vhs0 +ᵣ (~ᵣ vhs0))
      +ᵣ (c0 +ᵣ (~ᵣ c0)) +ᵣ (c0 +ᵣ (~ᵣ c0))
      +ᵣ (IRE *ᵣ c0 +ᵣ (~ᵣ (IRE *ᵣ c0))) +ᵣ (IRE *ᵣ c0 +ᵣ (~ᵣ (IRE *ᵣ c0)))
      +ᵣ (IRE *ᵣ vhs0 +ᵣ (~ᵣ (IRE *ᵣ vhs0))) := by ac_rfl
    _ = F.zero := by simp only [add_right_neg, F.zero_add]

/-- **Proposition 5.2(2) — Bulk `θ`-Curvature Remainder `D_th_rem`:** -/
theorem rem2_D_th_rem_eq (sqrtS rho1 eh0_m1 hs0 c0 vhs0 : R) :
    let eh0    := F.one +ᵣ eh0_m1
    let rho_m1 := rho1 *ᵣ eh0
    let D_th   := sqrtS *ᵣ rho_m1 *ᵣ ((F.one +ᵣ hs0) *ᵣ c0 +ᵣ vhs0)
    let D_th0  := sqrtS *ᵣ rho1 *ᵣ (c0 +ᵣ vhs0)
    D_th -ᵣ D_th0
      = sqrtS *ᵣ (rho_m1 *ᵣ hs0 *ᵣ c0 +ᵣ rho1 *ᵣ eh0_m1 *ᵣ (c0 +ᵣ vhs0)) := by
  dsimp only
  simp only [sub_def_eq, neg_add_distrib, F.left_distrib, right_distrib, F.one_mul, mul_one]
  have h :
      ((sqrtS *ᵣ rho1 *ᵣ c0 +ᵣ sqrtS *ᵣ (rho1 *ᵣ eh0_m1) *ᵣ c0)
        +ᵣ (sqrtS *ᵣ rho1 *ᵣ (hs0 *ᵣ c0) +ᵣ sqrtS *ᵣ (rho1 *ᵣ eh0_m1) *ᵣ (hs0 *ᵣ c0))
        +ᵣ (sqrtS *ᵣ rho1 *ᵣ vhs0 +ᵣ sqrtS *ᵣ (rho1 *ᵣ eh0_m1) *ᵣ vhs0))
      +ᵣ ((~ᵣ (sqrtS *ᵣ rho1 *ᵣ c0)) +ᵣ (~ᵣ (sqrtS *ᵣ rho1 *ᵣ vhs0)))
    = (sqrtS *ᵣ rho1 *ᵣ c0 +ᵣ (~ᵣ (sqrtS *ᵣ rho1 *ᵣ c0)))
      +ᵣ (sqrtS *ᵣ rho1 *ᵣ vhs0 +ᵣ (~ᵣ (sqrtS *ᵣ rho1 *ᵣ vhs0)))
      +ᵣ ((sqrtS *ᵣ (rho1 *ᵣ hs0 *ᵣ c0) +ᵣ sqrtS *ᵣ (rho1 *ᵣ eh0_m1 *ᵣ hs0 *ᵣ c0))
          +ᵣ (sqrtS *ᵣ (rho1 *ᵣ eh0_m1 *ᵣ c0) +ᵣ sqrtS *ᵣ (rho1 *ᵣ eh0_m1 *ᵣ vhs0))) := by ac_rfl
  rw [h, add_right_neg, add_right_neg, F.zero_add, F.zero_add]

theorem rem2_D_th_rem_nonneg
    {sqrtS rho1 eh0_m1 hs0 c0 vhs0 : R}
    (hS : F.le F.zero sqrtS) (hr1 : F.le F.zero rho1) (he : F.le F.zero eh0_m1)
    (hhs : F.le F.zero hs0) (hc0 : F.le F.zero c0) (hv : F.le F.zero vhs0) :
    F.le F.zero (sqrtS *ᵣ ((rho1 *ᵣ (F.one +ᵣ eh0_m1)) *ᵣ hs0 *ᵣ c0
                      +ᵣ rho1 *ᵣ eh0_m1 *ᵣ (c0 +ᵣ vhs0))) := by
  have h1e := add_nonneg_r (le_of_lt (zero_lt_one (F := F))) he
  exact F.mul_nonneg hS (add_nonneg_r
    (F.mul_nonneg (F.mul_nonneg (F.mul_nonneg hr1 h1e) hhs) hc0)
    (F.mul_nonneg (F.mul_nonneg hr1 he) (add_nonneg_r hc0 hv)))

/-- **Proposition 5.2(3) — Interface `s = 0` Normal-Flux Remainder (`bdry_t1_glob`):** -/
theorem rem3_bdry_us0_eq
    (D_num_ss0 rho0_m1 inv_rho0 e2h0_f0 hp2e_0 ht0_f0 hs0_f0 invJ0 vhs12 : R)
    (hJ0 : (F.one -ᵣ hs0_f0) *ᵣ invJ0 = F.one) :
    let hat_rho0 := F.one +ᵣ rho0_m1
    let N_ss0_m1 := rho0_m1 +ᵣ hat_rho0 *ᵣ (ht0_f0 *ᵣ ht0_f0) +ᵣ inv_rho0 *ᵣ e2h0_f0 *ᵣ hp2e_0
    let D_ass0   := D_num_ss0 *ᵣ invJ0
                    +ᵣ (hat_rho0 *ᵣ (F.one +ᵣ ht0_f0 *ᵣ ht0_f0) +ᵣ inv_rho0 *ᵣ e2h0_f0 *ᵣ hp2e_0)
                       *ᵣ (invJ0 *ᵣ invJ0) *ᵣ vhs12
    (D_ass0 -ᵣ vhs12) +ᵣ twoR *ᵣ (hs0_f0 *ᵣ hs0_f0) *ᵣ (invJ0 *ᵣ invJ0) *ᵣ vhs12
      = D_num_ss0 *ᵣ invJ0
        +ᵣ (N_ss0_m1 +ᵣ twoR *ᵣ hs0_f0 +ᵣ hs0_f0 *ᵣ hs0_f0) *ᵣ (invJ0 *ᵣ invJ0) *ᵣ vhs12 := by
  dsimp only
  have h_N :
      (F.one +ᵣ rho0_m1) *ᵣ (F.one +ᵣ ht0_f0 *ᵣ ht0_f0) +ᵣ inv_rho0 *ᵣ e2h0_f0 *ᵣ hp2e_0
    = F.one +ᵣ (rho0_m1 +ᵣ (F.one +ᵣ rho0_m1) *ᵣ (ht0_f0 *ᵣ ht0_f0) +ᵣ inv_rho0 *ᵣ e2h0_f0 *ᵣ hp2e_0) := by
    simp only [F.left_distrib, right_distrib, F.one_mul, mul_one]; ac_rfl
  rw [h_N]
  generalize (rho0_m1 +ᵣ (F.one +ᵣ rho0_m1) *ᵣ (ht0_f0 *ᵣ ht0_f0) +ᵣ inv_rho0 *ᵣ e2h0_f0 *ᵣ hp2e_0) = M0
  have hc := congrArg (fun z => z *ᵣ vhs12) (core_inv_sq_rem M0 hs0_f0 invJ0 hJ0)
  calc ((D_num_ss0 *ᵣ invJ0 +ᵣ (F.one +ᵣ M0) *ᵣ (invJ0 *ᵣ invJ0) *ᵣ vhs12) -ᵣ vhs12)
        +ᵣ twoR *ᵣ (hs0_f0 *ᵣ hs0_f0) *ᵣ (invJ0 *ᵣ invJ0) *ᵣ vhs12
      = D_num_ss0 *ᵣ invJ0
        +ᵣ ((((F.one +ᵣ M0) *ᵣ (invJ0 *ᵣ invJ0) -ᵣ F.one)
            +ᵣ twoR *ᵣ (hs0_f0 *ᵣ hs0_f0) *ᵣ (invJ0 *ᵣ invJ0)) *ᵣ vhs12) := by
          simp only [sub_def_eq, right_distrib, neg_mul, F.one_mul, F.mul_assoc]; ac_rfl
    _ = _ := by rw [hc]

/-- **Proposition 5.2(4) — Interface `s = 0` Poloidal-Flux Remainder (`bdry_t1_glob`):** -/
theorem rem4_bdry_ut0_eq (drho0 ht0_f0 rho0_m1 : R) :
    let D_ast0 := drho0 *ᵣ ht0_f0 +ᵣ (F.one +ᵣ rho0_m1)
    D_ast0 -ᵣ F.one = drho0 *ᵣ ht0_f0 +ᵣ rho0_m1 := by
  dsimp only; simp only [sub_def_eq]
  have h : (drho0 *ᵣ ht0_f0 +ᵣ (F.one +ᵣ rho0_m1)) +ᵣ (~ᵣ F.one)
         = (F.one +ᵣ (~ᵣ F.one)) +ᵣ (drho0 *ᵣ ht0_f0 +ᵣ rho0_m1) := by ac_rfl
  rw [h, add_right_neg, F.zero_add]

theorem rem4_bdry_ut0_nonneg {drho0 ht0_f0 rho0_m1 : R}
    (hd : F.le F.zero drho0) (hh : F.le F.zero ht0_f0) (hr : F.le F.zero rho0_m1) :
    F.le F.zero (drho0 *ᵣ ht0_f0 +ᵣ rho0_m1) :=
  add_nonneg_r (F.mul_nonneg hd hh) hr

/-- **Proposition 5.2(5) — Interface `s = 0` Toroidal-Flux Remainder (`bdry_t1_glob`):** -/
theorem rem5_bdry_up0_eq
    (dir_e2h0 hp0_f0 rho0_m1 inv_rho0 e2h0_f0_m1 : R)
    (hrho0 : (F.one -ᵣ rho0_m1) *ᵣ inv_rho0 = F.one) :
    let e2h0_f0  := F.one +ᵣ e2h0_f0_m1
    let irho0_m1 := rho0_m1 *ᵣ inv_rho0
    let D_asp0   := dir_e2h0 *ᵣ hp0_f0 +ᵣ inv_rho0 *ᵣ e2h0_f0
    D_asp0 -ᵣ F.one = dir_e2h0 *ᵣ hp0_f0 +ᵣ irho0_m1 *ᵣ e2h0_f0 +ᵣ e2h0_f0_m1 := by
  dsimp only
  have hir := inv_one_sub_decomp rho0_m1 inv_rho0 hrho0
  calc (dir_e2h0 *ᵣ hp0_f0 +ᵣ inv_rho0 *ᵣ (F.one +ᵣ e2h0_f0_m1)) -ᵣ F.one
      = (dir_e2h0 *ᵣ hp0_f0 +ᵣ (F.one +ᵣ rho0_m1 *ᵣ inv_rho0) *ᵣ (F.one +ᵣ e2h0_f0_m1)) -ᵣ F.one := by
          conv => lhs; arg 1; arg 2; arg 1; rw [hir]
    _ = (F.one +ᵣ (~ᵣ F.one))
        +ᵣ (dir_e2h0 *ᵣ hp0_f0 +ᵣ (rho0_m1 *ᵣ inv_rho0) *ᵣ (F.one +ᵣ e2h0_f0_m1) +ᵣ e2h0_f0_m1) := by
          simp only [sub_def_eq, right_distrib, F.left_distrib, F.one_mul, mul_one]; ac_rfl
    _ = dir_e2h0 *ᵣ hp0_f0 +ᵣ (rho0_m1 *ᵣ inv_rho0) *ᵣ (F.one +ᵣ e2h0_f0_m1) +ᵣ e2h0_f0_m1 := by
          rw [add_right_neg, F.zero_add]

theorem rem5_bdry_up0_nonneg
    {dir_e2h0 hp0_f0 irho0_m1 e2h0_f0_m1 : R}
    (hd : F.le F.zero dir_e2h0) (hh : F.le F.zero hp0_f0)
    (hir : F.le F.zero irho0_m1) (he : F.le F.zero e2h0_f0_m1) :
    F.le F.zero (dir_e2h0 *ᵣ hp0_f0 +ᵣ irho0_m1 *ᵣ (F.one +ᵣ e2h0_f0_m1) +ᵣ e2h0_f0_m1) :=
  add_nonneg_r (add_nonneg_r (F.mul_nonneg hd hh)
    (F.mul_nonneg hir (add_nonneg_r (le_of_lt (zero_lt_one (F := F))) he))) he

/-- **Proposition 5.2(6) — Opposite-Face `s = ±S` Normal-Flux Remainder (`opp_t1_glob`):** -/
theorem rem6_opp_us_eq
    (Nw_m1 hsw_f invJ_opp v_opp : R)
    (hJopp : (F.one -ᵣ hsw_f) *ᵣ invJ_opp = F.one) :
    let D_ass_opp := (F.one +ᵣ Nw_m1) *ᵣ (invJ_opp *ᵣ invJ_opp) *ᵣ v_opp
    (D_ass_opp -ᵣ v_opp) +ᵣ twoR *ᵣ (hsw_f *ᵣ hsw_f) *ᵣ (invJ_opp *ᵣ invJ_opp) *ᵣ v_opp
      = (Nw_m1 +ᵣ twoR *ᵣ hsw_f +ᵣ hsw_f *ᵣ hsw_f) *ᵣ (invJ_opp *ᵣ invJ_opp) *ᵣ v_opp := by
  dsimp only
  have hc := congrArg (fun z => z *ᵣ v_opp) (core_inv_sq_rem Nw_m1 hsw_f invJ_opp hJopp)
  calc (((F.one +ᵣ Nw_m1) *ᵣ (invJ_opp *ᵣ invJ_opp) *ᵣ v_opp) -ᵣ v_opp)
        +ᵣ twoR *ᵣ (hsw_f *ᵣ hsw_f) *ᵣ (invJ_opp *ᵣ invJ_opp) *ᵣ v_opp
      = (((F.one +ᵣ Nw_m1) *ᵣ (invJ_opp *ᵣ invJ_opp) -ᵣ F.one)
          +ᵣ twoR *ᵣ (hsw_f *ᵣ hsw_f) *ᵣ (invJ_opp *ᵣ invJ_opp)) *ᵣ v_opp := by
          simp only [right_distrib, sub_mul, F.one_mul, F.mul_assoc]
    _ = _ := hc

theorem rem6_opp_us_nonneg
    {Nw_m1 hsw_f invJ_opp v_opp : R}
    (hN : F.le F.zero Nw_m1) (hh : F.le F.zero hsw_f)
    (hJ : F.le F.zero invJ_opp) (hv : F.le F.zero v_opp) :
    F.le F.zero ((Nw_m1 +ᵣ twoR *ᵣ hsw_f +ᵣ hsw_f *ᵣ hsw_f) *ᵣ (invJ_opp *ᵣ invJ_opp) *ᵣ v_opp) :=
  F.mul_nonneg (F.mul_nonneg
    (add_nonneg_r (add_nonneg_r hN (F.mul_nonneg twoR_nonneg hh)) (F.mul_nonneg hh hh))
    (F.mul_nonneg hJ hJ)) hv

/-- **Proposition 5.2(7) — Interface `s = 0` Magnetic-Forcing Remainder (`f3_rem`):** -/
theorem rem7_f3_rem_eq
    (drho0 rho0_m1 inv_rho0 e2h0_f0_m1 two_div_om : R)
    (hrho0 : (F.one -ᵣ rho0_m1) *ᵣ inv_rho0 = F.one) :
    let e2h0_f0  := F.one +ᵣ e2h0_f0_m1
    let irho0_m1 := rho0_m1 *ᵣ inv_rho0
    let dir_e2h0 := (drho0 *ᵣ (inv_rho0 *ᵣ inv_rho0) +ᵣ two_div_om *ᵣ inv_rho0) *ᵣ e2h0_f0
    dir_e2h0 -ᵣ two_div_om
      = drho0 *ᵣ (inv_rho0 *ᵣ inv_rho0) *ᵣ e2h0_f0
        +ᵣ two_div_om *ᵣ (irho0_m1 *ᵣ e2h0_f0 +ᵣ e2h0_f0_m1) := by
  dsimp only
  have hir := inv_one_sub_decomp rho0_m1 inv_rho0 hrho0
  calc ((drho0 *ᵣ (inv_rho0 *ᵣ inv_rho0) +ᵣ two_div_om *ᵣ inv_rho0) *ᵣ (F.one +ᵣ e2h0_f0_m1))
        -ᵣ two_div_om
      = ((drho0 *ᵣ (inv_rho0 *ᵣ inv_rho0) +ᵣ two_div_om *ᵣ (F.one +ᵣ rho0_m1 *ᵣ inv_rho0))
          *ᵣ (F.one +ᵣ e2h0_f0_m1)) -ᵣ two_div_om := by
          conv => lhs; arg 1; arg 1; arg 2; arg 2; rw [hir]
    _ = (two_div_om +ᵣ (~ᵣ two_div_om))
        +ᵣ (drho0 *ᵣ (inv_rho0 *ᵣ inv_rho0) *ᵣ (F.one +ᵣ e2h0_f0_m1)
            +ᵣ two_div_om *ᵣ ((rho0_m1 *ᵣ inv_rho0) *ᵣ (F.one +ᵣ e2h0_f0_m1) +ᵣ e2h0_f0_m1)) := by
          simp only [sub_def_eq, F.left_distrib, right_distrib, mul_one]; ac_rfl
    _ = _ := by rw [add_right_neg, F.zero_add]

theorem rem7_f3_rem_nonneg
    {drho0 inv_rho0 e2h0_f0_m1 two_div_om irho0_m1 : R}
    (hd : F.le F.zero drho0) (hinv : F.le F.zero inv_rho0) (he : F.le F.zero e2h0_f0_m1)
    (htw : F.le F.zero two_div_om) (hir : F.le F.zero irho0_m1) :
    F.le F.zero (drho0 *ᵣ (inv_rho0 *ᵣ inv_rho0) *ᵣ (F.one +ᵣ e2h0_f0_m1)
            +ᵣ two_div_om *ᵣ (irho0_m1 *ᵣ (F.one +ᵣ e2h0_f0_m1) +ᵣ e2h0_f0_m1)) := by
  have h1e := add_nonneg_r (le_of_lt (zero_lt_one (F := F))) he
  exact add_nonneg_r (F.mul_nonneg (F.mul_nonneg hd (F.mul_nonneg hinv hinv)) h1e)
    (F.mul_nonneg htw (add_nonneg_r (F.mul_nonneg hir h1e) he))

theorem rem3_bdry_us0_nonneg
    {D_num_ss0 N_ss0_m1 hs0_f0 invJ0 vhs12 : R}
    (hD : F.le F.zero D_num_ss0) (hN : F.le F.zero N_ss0_m1) (hh : F.le F.zero hs0_f0)
    (hJ : F.le F.zero invJ0) (hv : F.le F.zero vhs12) :
    F.le F.zero (D_num_ss0 *ᵣ invJ0
            +ᵣ (N_ss0_m1 +ᵣ twoR *ᵣ hs0_f0 +ᵣ hs0_f0 *ᵣ hs0_f0) *ᵣ (invJ0 *ᵣ invJ0) *ᵣ vhs12) :=
  add_nonneg_r (F.mul_nonneg hD hJ) (rem6_opp_us_nonneg hN hh hJ hv)

theorem rem1_DL_diff_nonneg
    {D_num_ss N_ss_m1 hs0 invJ vhs0 sqrt2R drho_v ht0 rho_m1 cd1
     es_max dir_e2h hp0 ire2h_m1 inv_rho e2h0 c0 : R}
    (hD : F.le F.zero D_num_ss) (hN : F.le F.zero N_ss_m1) (hhs : F.le F.zero hs0)
    (hJ : F.le F.zero invJ) (hv : F.le F.zero vhs0) (hs2 : F.le F.zero sqrt2R)
    (hdr : F.le F.zero drho_v) (hht : F.le F.zero ht0) (hr : F.le F.zero rho_m1)
    (hcd : F.le F.zero cd1) (hes : F.le F.zero es_max) (hdir : F.le F.zero dir_e2h)
    (hhp : F.le F.zero hp0) (hire : F.le F.zero ire2h_m1) (hinvr : F.le F.zero inv_rho)
    (he2 : F.le F.zero e2h0) (hc0 : F.le F.zero c0) :
    F.le F.zero ((D_num_ss *ᵣ invJ +ᵣ (N_ss_m1 +ᵣ twoR *ᵣ hs0 +ᵣ hs0 *ᵣ hs0) *ᵣ (invJ *ᵣ invJ) *ᵣ vhs0)
            +ᵣ sqrt2R *ᵣ (drho_v *ᵣ ht0 +ᵣ rho_m1 *ᵣ cd1)
            +ᵣ sqrt2R *ᵣ es_max *ᵣ (dir_e2h *ᵣ hp0 +ᵣ ire2h_m1 *ᵣ cd1)
            +ᵣ (drho_v *ᵣ (F.one +ᵣ hs0) +ᵣ rho_m1 *ᵣ vhs0)
            +ᵣ (dir_e2h *ᵣ hs0 +ᵣ drho_v *ᵣ (inv_rho *ᵣ inv_rho) *ᵣ e2h0
                +ᵣ ire2h_m1 *ᵣ (twoR *ᵣ c0 +ᵣ vhs0))) := by
  have h1hs := add_nonneg_r (le_of_lt (zero_lt_one (F := F))) hhs
  have hb1 := rem3_bdry_us0_nonneg hD hN hhs hJ hv
  have hb2 := F.mul_nonneg hs2 (add_nonneg_r (F.mul_nonneg hdr hht) (F.mul_nonneg hr hcd))
  have hb3 := F.mul_nonneg (F.mul_nonneg hs2 hes) (add_nonneg_r (F.mul_nonneg hdir hhp) (F.mul_nonneg hire hcd))
  have hb4 := add_nonneg_r (F.mul_nonneg hdr h1hs) (F.mul_nonneg hr hv)
  have hb5 := add_nonneg_r
    (add_nonneg_r (F.mul_nonneg hdir hhs) (F.mul_nonneg (F.mul_nonneg hdr (F.mul_nonneg hinvr hinvr)) he2))
    (F.mul_nonneg hire (add_nonneg_r (F.mul_nonneg twoR_nonneg hc0) hv))
  exact add_nonneg_r (add_nonneg_r (add_nonneg_r (add_nonneg_r hb1 hb2) hb3) hb4) hb5

end Remainders

end StellaratorProof.Algebra
