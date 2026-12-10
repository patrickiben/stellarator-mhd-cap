import StellaratorProof.ExactRat
import StellaratorProof.RealField

/-!
# Piola, Surface-Pressure, Four-Channel, Tamed-Weight, and Tail-Parabola Identities

Standalone, zero-Mathlib, zero-`sorry`, zero-`native_decide`, zero-custom-axiom Lean 4
formalization over any `OrderedRealField R` of:
1. **Proposition 2.1 & Equations (2.7)–(2.8):** Curved-torus log-radial Piola divergence
   identities, zero-curvature `L_0`-harmonic `O(h)` cancellation, and the exact pulled-back
   magnetic-pressure jump formula `D(η) * (|B_+|^2 - |B_-|^2) = 2 * (G_1 + G_2 + G_3)`.
2. **Equation (5.2) & Lemma 5.1:** Full-pressure quotient-rule decomposition and the exact
   four-channel surface trace-deviation identity `dev_psi` (5.3).
3. **Equation (2.9) & Lemma 3.4(3):** Tamed-weight submultiplicativity, single-beat tail
   shift bound, and the high-wavenumber tail coercivity upward-parabola equivalence.
-/

namespace StellaratorProof.Algebra

open ExactQ OrderedRealField

section PiolaSurface

variable {R : Type} [F : OrderedRealField R]

instance : Std.Associative F.add := ⟨F.add_assoc⟩
instance : Std.Commutative F.add := ⟨F.add_comm⟩
instance : Std.Associative F.mul := ⟨F.mul_assoc⟩
instance : Std.Commutative F.mul := ⟨F.mul_comm⟩

local infixl:65 " +ᵣ " => F.add
local infixl:65 " -ᵣ " => OrderedRealField.sub (F := F)
local infixl:70 " *ᵣ " => F.mul
local prefix:75 "~ᵣ "  => F.neg

def twoR [F : OrderedRealField R] : R := F.add F.one F.one
def negOne [F : OrderedRealField R] : R := F.neg F.one

theorem neg_add_distrib (a b : R) : ~ᵣ (a +ᵣ b) = (~ᵣ a) +ᵣ (~ᵣ b) := by
  apply neg_eq_of_add_eq_zero
  have h : (a +ᵣ b) +ᵣ ((~ᵣ a) +ᵣ (~ᵣ b)) = (a +ᵣ (~ᵣ a)) +ᵣ (b +ᵣ (~ᵣ b)) := by ac_rfl
  rw [h, add_right_neg, add_right_neg, F.zero_add]

theorem sub_def_eq (a b : R) : (a -ᵣ b) = a +ᵣ (~ᵣ b) := rfl
theorem twoR_def_eq : twoR (F := F) = F.one +ᵣ F.one := rfl

theorem neg_eq_negOne_mul (x : R) : ~ᵣ x = negOne *ᵣ x := by
  dsimp only [negOne]; rw [neg_mul, F.one_mul]

theorem eq_of_sub_eq_zero {x y : R} (hz : x -ᵣ y = F.zero) : x = y := by
  have h := congrArg (fun w => w +ᵣ y) hz
  rw [add_sub_cancel, F.zero_add] at h
  exact h

theorem add_nonneg_r {x y : R} (hx : F.le F.zero x) (hy : F.le F.zero y) : F.le F.zero (x +ᵣ y) := by
  have h := add_le_add hx hy; rw [F.zero_add] at h; exact h

theorem twoR_nonneg : F.le F.zero (twoR (F := F)) :=
  add_nonneg_r (le_of_lt (zero_lt_one (F := F))) (le_of_lt (zero_lt_one (F := F)))

theorem twoR_pos : F.lt F.zero (twoR (F := F)) := by
  rw [twoR_def_eq]
  have h := add_lt_add (zero_lt_one (F := F)) (zero_lt_one (F := F))
  rw [F.zero_add] at h; exact h

theorem sq_lt_sq_of_nonneg {u v : R} (hu : F.le F.zero u) (huv : F.lt u v) :
    F.lt (u *ᵣ u) (v *ᵣ v) := by
  have hv_pos : F.lt F.zero v := lt_of_le_of_lt hu huv
  by_cases huz : u = F.zero
  · rw [huz, zero_mul]; exact mul_pos hv_pos hv_pos
  · have hu_pos : F.lt F.zero u := by
      rw [F.lt_iff_le_not_le]; exact ⟨hu, fun h0 => huz (F.le_antisymm h0 hu)⟩
    exact lt_trans (mul_lt_mul_of_pos_left huv hu_pos) (mul_lt_mul_of_pos_right huv hv_pos)

theorem le_sqrt_mul_sqrt {a b : R} (ha : F.le F.zero a) (hb : F.le F.zero b) :
    F.mul (F.sqrt a) (F.sqrt b) = F.sqrt (a *ᵣ b) := by
  have lhs_nn : F.le F.zero (F.sqrt a *ᵣ F.sqrt b) := F.mul_nonneg (F.sqrt_nonneg a) (F.sqrt_nonneg b)
  have rhs_nn : F.le F.zero (F.sqrt (a *ᵣ b)) := F.sqrt_nonneg (a *ᵣ b)
  have hsq : (F.sqrt a *ᵣ F.sqrt b) *ᵣ (F.sqrt a *ᵣ F.sqrt b)
           = F.sqrt (a *ᵣ b) *ᵣ F.sqrt (a *ᵣ b) := by
    have h1 : (F.sqrt a *ᵣ F.sqrt b) *ᵣ (F.sqrt a *ᵣ F.sqrt b)
            = (F.sqrt a *ᵣ F.sqrt a) *ᵣ (F.sqrt b *ᵣ F.sqrt b) := by ac_rfl
    rw [h1, F.sqrt_sq ha, F.sqrt_sq hb, F.sqrt_sq (F.mul_nonneg ha hb)]
  rcases F.le_total (F.sqrt a *ᵣ F.sqrt b) (F.sqrt (a *ᵣ b)) with hle | hge
  · refine F.le_antisymm hle (Classical.byContradiction fun hnot => ?_)
    have hlt := sq_lt_sq_of_nonneg lhs_nn (lt_of_not_le hnot)
    rw [hsq] at hlt; exact lt_irrefl _ hlt
  · refine (F.le_antisymm hge (Classical.byContradiction fun hnot => ?_)).symm
    have hlt := sq_lt_sq_of_nonneg rhs_nn (lt_of_not_le hnot)
    rw [hsq] at hlt; exact lt_irrefl _ hlt

theorem sqrt_mono {a b : R} (ha : F.le F.zero a) (hab : F.le a b) :
    F.le (F.sqrt a) (F.sqrt b) := by
  have hb : F.le F.zero b := F.le_trans ha hab
  refine Classical.byContradiction fun hnot => ?_
  have hsq_lt := sq_lt_sq_of_nonneg (F.sqrt_nonneg b) (lt_of_not_le hnot)
  rw [F.sqrt_sq ha, F.sqrt_sq hb] at hsq_lt
  exact not_le_of_lt hsq_lt hab

/-!
## 1. Proposition 2.1 & Equations (2.7)–(2.8) — Curved-Torus Piola & Surface Pressure
-/

/-- **Proposition 2.1, Eq. (2.4a):** `∂_s a_{sθ} + ∂_θ a_{θθ} = -κ e^{s+h} J sin θ`. -/
theorem piola_theta_div (rho J ht hst kap_esh cos_th sin_th : R) :
    let ds_rho := J *ᵣ kap_esh *ᵣ cos_th
    let dt_rho := kap_esh *ᵣ (ht *ᵣ cos_th -ᵣ sin_th)
    let ds_ast := ~ᵣ (ds_rho *ᵣ ht +ᵣ rho *ᵣ hst)
    let dt_att := dt_rho *ᵣ J +ᵣ rho *ᵣ hst
    ds_ast +ᵣ dt_att = ~ᵣ (kap_esh *ᵣ J *ᵣ sin_th) := by
  dsimp only
  simp only [sub_def_eq, neg_add_distrib, F.left_distrib, right_distrib, neg_mul, mul_neg]
  have h :
      ((~ᵣ (J *ᵣ kap_esh *ᵣ cos_th *ᵣ ht)) +ᵣ (~ᵣ (rho *ᵣ hst)))
        +ᵣ ((kap_esh *ᵣ (ht *ᵣ cos_th) *ᵣ J +ᵣ (~ᵣ (kap_esh *ᵣ sin_th *ᵣ J))) +ᵣ rho *ᵣ hst)
    = ((J *ᵣ kap_esh *ᵣ cos_th *ᵣ ht) +ᵣ (~ᵣ (J *ᵣ kap_esh *ᵣ cos_th *ᵣ ht)))
        +ᵣ ((rho *ᵣ hst) +ᵣ (~ᵣ (rho *ᵣ hst)))
        +ᵣ (~ᵣ (kap_esh *ᵣ J *ᵣ sin_th)) := by ac_rfl
  rw [h, add_right_neg, add_right_neg, F.zero_add, F.zero_add]

/-- **Proposition 2.1, Eq. (2.4b):** `∂_s (-q h_φ) + ∂_φ (q J) = 0` identically. -/
theorem piola_phi_div (q J hp hsp alpha : R) :
    let ds_q := J *ᵣ alpha *ᵣ q
    let dp_q := hp *ᵣ alpha *ᵣ q
    let ds_asp := ~ᵣ (ds_q *ᵣ hp +ᵣ q *ᵣ hsp)
    let dp_app := dp_q *ᵣ J +ᵣ q *ᵣ hsp
    ds_asp +ᵣ dp_app = F.zero := by
  dsimp only
  simp only [neg_add_distrib]
  have h :
      ((~ᵣ (J *ᵣ alpha *ᵣ q *ᵣ hp)) +ᵣ (~ᵣ (q *ᵣ hsp)))
        +ᵣ (hp *ᵣ alpha *ᵣ q *ᵣ J +ᵣ q *ᵣ hsp)
    = ((J *ᵣ alpha *ᵣ q *ᵣ hp) +ᵣ (~ᵣ (J *ᵣ alpha *ᵣ q *ᵣ hp)))
        +ᵣ ((q *ᵣ hsp) +ᵣ (~ᵣ (q *ᵣ hsp))) := by ac_rfl
  rw [h, add_right_neg, add_right_neg, F.zero_add]

/-- **Proposition 2.1, Eq. (2.5):** Exact normal Piola divergence `D_s(h)`. -/
theorem piola_Ds_identity
    (rho q J invJ ht hp hss hst hsp htt hpp kap_esh cos_th sin_th alpha : R)
    (hJ : J *ᵣ invJ = F.one) :
    let ds_rho := J *ᵣ kap_esh *ᵣ cos_th
    let dt_rho := kap_esh *ᵣ (ht *ᵣ cos_th -ᵣ sin_th)
    let ds_q   := J *ᵣ alpha *ᵣ q
    let dp_q   := hp *ᵣ alpha *ᵣ q
    let N_ss   := rho *ᵣ (F.one +ᵣ ht *ᵣ ht) +ᵣ q *ᵣ (hp *ᵣ hp)
    let ass    := invJ *ᵣ N_ss
    let ast    := ~ᵣ (rho *ᵣ ht)
    let asp    := ~ᵣ (q *ᵣ hp)
    let att    := rho *ᵣ J
    let app    := q *ᵣ J
    let ds_Nss := ds_rho *ᵣ (F.one +ᵣ ht *ᵣ ht) +ᵣ rho *ᵣ (twoR *ᵣ ht *ᵣ hst)
                  +ᵣ ds_q *ᵣ (hp *ᵣ hp) +ᵣ q *ᵣ (twoR *ᵣ hp *ᵣ hsp)
    let ds_ass := invJ *ᵣ ds_Nss -ᵣ (invJ *ᵣ ass *ᵣ hss)
    let dt_ast := ~ᵣ (dt_rho *ᵣ ht +ᵣ rho *ᵣ htt)
    let dp_asp := ~ᵣ (dp_q *ᵣ hp +ᵣ q *ᵣ hpp)
    ds_ass +ᵣ dt_ast +ᵣ dp_asp
      = ~ᵣ (invJ *ᵣ (ass *ᵣ hss +ᵣ twoR *ᵣ ast *ᵣ hst +ᵣ twoR *ᵣ asp *ᵣ hsp
                     +ᵣ att *ᵣ htt +ᵣ app *ᵣ hpp))
        +ᵣ kap_esh *ᵣ (cos_th +ᵣ ht *ᵣ sin_th) := by
  dsimp only
  have h1J : F.one = J *ᵣ invJ := hJ.symm
  have h_dt :
      ~ᵣ (kap_esh *ᵣ (ht *ᵣ cos_th -ᵣ sin_th) *ᵣ ht +ᵣ rho *ᵣ htt)
    = ~ᵣ (kap_esh *ᵣ (ht *ᵣ cos_th -ᵣ sin_th) *ᵣ ht) +ᵣ (~ᵣ (invJ *ᵣ (rho *ᵣ J *ᵣ htt))) := by
    rw [neg_add_distrib]; congr 1
    calc ~ᵣ (rho *ᵣ htt) = ~ᵣ (F.one *ᵣ (rho *ᵣ htt)) := by rw [F.one_mul]
      _ = ~ᵣ ((J *ᵣ invJ) *ᵣ (rho *ᵣ htt)) := by rw [← h1J]
      _ = ~ᵣ (invJ *ᵣ (rho *ᵣ J *ᵣ htt)) := by congr 1; ac_rfl
  have h_dp :
      ~ᵣ (hp *ᵣ alpha *ᵣ q *ᵣ hp +ᵣ q *ᵣ hpp)
    = ~ᵣ (hp *ᵣ alpha *ᵣ q *ᵣ hp) +ᵣ (~ᵣ (invJ *ᵣ (q *ᵣ J *ᵣ hpp))) := by
    rw [neg_add_distrib]; congr 1
    calc ~ᵣ (q *ᵣ hpp) = ~ᵣ (F.one *ᵣ (q *ᵣ hpp)) := by rw [F.one_mul]
      _ = ~ᵣ ((J *ᵣ invJ) *ᵣ (q *ᵣ hpp)) := by rw [← h1J]
      _ = ~ᵣ (invJ *ᵣ (q *ᵣ J *ᵣ hpp)) := by congr 1; ac_rfl
  have h_ds_rho :
      invJ *ᵣ ((J *ᵣ kap_esh *ᵣ cos_th) *ᵣ (F.one +ᵣ ht *ᵣ ht))
    = kap_esh *ᵣ cos_th *ᵣ (F.one +ᵣ ht *ᵣ ht) := by
    calc invJ *ᵣ ((J *ᵣ kap_esh *ᵣ cos_th) *ᵣ (F.one +ᵣ ht *ᵣ ht))
        = (J *ᵣ invJ) *ᵣ (kap_esh *ᵣ cos_th *ᵣ (F.one +ᵣ ht *ᵣ ht)) := by ac_rfl
      _ = kap_esh *ᵣ cos_th *ᵣ (F.one +ᵣ ht *ᵣ ht) := by rw [hJ, F.one_mul]
  have h_ds_q : invJ *ᵣ ((J *ᵣ alpha *ᵣ q) *ᵣ (hp *ᵣ hp)) = hp *ᵣ alpha *ᵣ q *ᵣ hp := by
    calc invJ *ᵣ ((J *ᵣ alpha *ᵣ q) *ᵣ (hp *ᵣ hp))
        = (J *ᵣ invJ) *ᵣ (hp *ᵣ alpha *ᵣ q *ᵣ hp) := by ac_rfl
      _ = hp *ᵣ alpha *ᵣ q *ᵣ hp := by rw [hJ, F.one_mul]
  rw [h_dt, h_dp, F.left_distrib, F.left_distrib, F.left_distrib, h_ds_rho, h_ds_q]
  have h_dt_curv :
      ~ᵣ (kap_esh *ᵣ (ht *ᵣ cos_th -ᵣ sin_th) *ᵣ ht)
    = (~ᵣ (kap_esh *ᵣ cos_th *ᵣ (ht *ᵣ ht))) +ᵣ kap_esh *ᵣ (ht *ᵣ sin_th) := by
    simp only [sub_def_eq, F.left_distrib, right_distrib, neg_mul, mul_neg, neg_add_distrib, neg_neg]
    congr 1
    · congr 1; ac_rfl
    · ac_rfl
  rw [h_dt_curv]
  generalize (invJ *ᵣ (rho *ᵣ (F.one +ᵣ ht *ᵣ ht) +ᵣ q *ᵣ (hp *ᵣ hp))) = ass_g
  calc
    ((kap_esh *ᵣ cos_th *ᵣ (F.one +ᵣ ht *ᵣ ht) +ᵣ invJ *ᵣ (rho *ᵣ (twoR *ᵣ ht *ᵣ hst))
        +ᵣ hp *ᵣ alpha *ᵣ q *ᵣ hp +ᵣ invJ *ᵣ (q *ᵣ (twoR *ᵣ hp *ᵣ hsp))) -ᵣ invJ *ᵣ ass_g *ᵣ hss)
      +ᵣ (((~ᵣ (kap_esh *ᵣ cos_th *ᵣ (ht *ᵣ ht))) +ᵣ kap_esh *ᵣ (ht *ᵣ sin_th))
          +ᵣ (~ᵣ (invJ *ᵣ (rho *ᵣ J *ᵣ htt))))
      +ᵣ ((~ᵣ (hp *ᵣ alpha *ᵣ q *ᵣ hp)) +ᵣ (~ᵣ (invJ *ᵣ (q *ᵣ J *ᵣ hpp))))
    = ((kap_esh *ᵣ cos_th *ᵣ (ht *ᵣ ht)) +ᵣ (~ᵣ (kap_esh *ᵣ cos_th *ᵣ (ht *ᵣ ht))))
      +ᵣ ((hp *ᵣ alpha *ᵣ q *ᵣ hp) +ᵣ (~ᵣ (hp *ᵣ alpha *ᵣ q *ᵣ hp)))
      +ᵣ ((~ᵣ (invJ *ᵣ ass_g *ᵣ hss)) +ᵣ invJ *ᵣ (rho *ᵣ (twoR *ᵣ ht *ᵣ hst))
          +ᵣ invJ *ᵣ (q *ᵣ (twoR *ᵣ hp *ᵣ hsp))
          +ᵣ (~ᵣ (invJ *ᵣ (rho *ᵣ J *ᵣ htt))) +ᵣ (~ᵣ (invJ *ᵣ (q *ᵣ J *ᵣ hpp)))
          +ᵣ (kap_esh *ᵣ cos_th +ᵣ kap_esh *ᵣ (ht *ᵣ sin_th))) := by
        rw [F.left_distrib, mul_one]; simp only [sub_def_eq]; ac_rfl
    _ = ~ᵣ (invJ *ᵣ (ass_g *ᵣ hss +ᵣ twoR *ᵣ (~ᵣ (rho *ᵣ ht)) *ᵣ hst +ᵣ twoR *ᵣ (~ᵣ (q *ᵣ hp)) *ᵣ hsp
                     +ᵣ (rho *ᵣ J) *ᵣ htt +ᵣ (q *ᵣ J) *ᵣ hpp))
        +ᵣ kap_esh *ᵣ (cos_th +ᵣ ht *ᵣ sin_th) := by
        rw [add_right_neg, add_right_neg, F.zero_add, F.zero_add]
        simp only [F.left_distrib, neg_add_distrib, neg_mul, mul_neg, neg_neg]
        have hm0 : invJ *ᵣ (ass_g *ᵣ hss) = invJ *ᵣ ass_g *ᵣ hss := (F.mul_assoc _ _ _).symm
        have hm1 : invJ *ᵣ (twoR *ᵣ (rho *ᵣ ht) *ᵣ hst) = invJ *ᵣ (rho *ᵣ (twoR *ᵣ ht *ᵣ hst)) := by ac_rfl
        have hm2 : invJ *ᵣ (twoR *ᵣ (q *ᵣ hp) *ᵣ hsp) = invJ *ᵣ (q *ᵣ (twoR *ᵣ hp *ᵣ hsp)) := by ac_rfl
        rw [hm0, hm1, hm2]

/-- **Zero-Curvature `O(h)` Cancellation on `L_0`-Harmonic Extensions (§2.1):** -/
theorem piola_zero_curv_L0_cancellation
    (ass att app q0 ast asp hss hst hsp htt hpp : R)
    (hL0 : hss +ᵣ htt +ᵣ q0 *ᵣ hpp = F.zero) :
    ass *ᵣ hss +ᵣ twoR *ᵣ ast *ᵣ hst +ᵣ twoR *ᵣ asp *ᵣ hsp +ᵣ att *ᵣ htt +ᵣ app *ᵣ hpp
      = (ass -ᵣ F.one) *ᵣ hss +ᵣ twoR *ᵣ ast *ᵣ hst +ᵣ twoR *ᵣ asp *ᵣ hsp
        +ᵣ (att -ᵣ F.one) *ᵣ htt +ᵣ (app -ᵣ q0) *ᵣ hpp := by
  apply eq_of_sub_eq_zero
  have h_diff :
      (ass *ᵣ hss +ᵣ twoR *ᵣ ast *ᵣ hst +ᵣ twoR *ᵣ asp *ᵣ hsp +ᵣ att *ᵣ htt +ᵣ app *ᵣ hpp)
      -ᵣ ((ass -ᵣ F.one) *ᵣ hss +ᵣ twoR *ᵣ ast *ᵣ hst +ᵣ twoR *ᵣ asp *ᵣ hsp
          +ᵣ (att -ᵣ F.one) *ᵣ htt +ᵣ (app -ᵣ q0) *ᵣ hpp)
    = hss +ᵣ htt +ᵣ q0 *ᵣ hpp := by
    simp only [sub_def_eq, neg_add_distrib, neg_neg, right_distrib, F.one_mul, neg_mul]
    have h1 :
        ((((ass *ᵣ hss +ᵣ twoR *ᵣ ast *ᵣ hst) +ᵣ twoR *ᵣ asp *ᵣ hsp) +ᵣ att *ᵣ htt) +ᵣ app *ᵣ hpp)
        +ᵣ (((((~ᵣ (ass *ᵣ hss)) +ᵣ hss) +ᵣ (~ᵣ (twoR *ᵣ ast *ᵣ hst)))
            +ᵣ (~ᵣ (twoR *ᵣ asp *ᵣ hsp)))
            +ᵣ ((~ᵣ (att *ᵣ htt)) +ᵣ htt) +ᵣ ((~ᵣ (app *ᵣ hpp)) +ᵣ q0 *ᵣ hpp))
      = (ass *ᵣ hss +ᵣ (~ᵣ (ass *ᵣ hss)))
        +ᵣ (twoR *ᵣ ast *ᵣ hst +ᵣ (~ᵣ (twoR *ᵣ ast *ᵣ hst)))
        +ᵣ (twoR *ᵣ asp *ᵣ hsp +ᵣ (~ᵣ (twoR *ᵣ asp *ᵣ hsp)))
        +ᵣ (att *ᵣ htt +ᵣ (~ᵣ (att *ᵣ htt)))
        +ᵣ (app *ᵣ hpp +ᵣ (~ᵣ (app *ᵣ hpp)))
        +ᵣ (hss +ᵣ htt +ᵣ q0 *ᵣ hpp) := by ac_rfl
    rw [h1, add_right_neg, add_right_neg, add_right_neg, add_right_neg, add_right_neg,
        F.zero_add, F.zero_add, F.zero_add, F.zero_add, F.zero_add]
  rw [h_diff, hL0]

/-- **Equations (2.7)–(2.8) — Exact Pulled-Back Surface Magnetic-Pressure Jump Formula:** -/
theorem surface_pressure_jump_ND_identity
    (em_eta e_eta irho et epR I c tau_p tau_m p_p p_m sig_p sig_m : R)
    (h_ee : e_eta *ᵣ em_eta = F.one)
    (hNp : (F.one +ᵣ et *ᵣ et +ᵣ (e_eta *ᵣ irho *ᵣ epR) *ᵣ (e_eta *ᵣ irho *ᵣ epR)) *ᵣ sig_p
           = et *ᵣ (em_eta *ᵣ (I +ᵣ tau_p)) +ᵣ (e_eta *ᵣ irho *ᵣ epR) *ᵣ (irho *ᵣ (c +ᵣ p_p)))
    (hNm : (F.one +ᵣ et *ᵣ et +ᵣ (e_eta *ᵣ irho *ᵣ epR) *ᵣ (e_eta *ᵣ irho *ᵣ epR)) *ᵣ sig_m
           = et *ᵣ (em_eta *ᵣ tau_m) +ᵣ (e_eta *ᵣ irho *ᵣ epR) *ᵣ (irho *ᵣ (c +ᵣ p_m))) :
    let alpha := et
    let beta  := e_eta *ᵣ irho *ᵣ epR
    let D     := F.one +ᵣ alpha *ᵣ alpha +ᵣ beta *ᵣ beta
    let Tp    := em_eta *ᵣ (I +ᵣ tau_p)
    let Tm    := em_eta *ᵣ tau_m
    let Zp    := irho *ᵣ (c +ᵣ p_p)
    let Zm    := irho *ᵣ (c +ᵣ p_m)
    let Bp2   := sig_p *ᵣ sig_p +ᵣ (Tp -ᵣ alpha *ᵣ sig_p) *ᵣ (Tp -ᵣ alpha *ᵣ sig_p)
                 +ᵣ (Zp -ᵣ beta *ᵣ sig_p) *ᵣ (Zp -ᵣ beta *ᵣ sig_p)
    let Bm2   := sig_m *ᵣ sig_m +ᵣ (Tm -ᵣ alpha *ᵣ sig_m) *ᵣ (Tm -ᵣ alpha *ᵣ sig_m)
                 +ᵣ (Zm -ᵣ beta *ᵣ sig_m) *ᵣ (Zm -ᵣ beta *ᵣ sig_m)
    let Wp    := epR *ᵣ (I +ᵣ tau_p) -ᵣ et *ᵣ (c +ᵣ p_p)
    let Wm    := epR *ᵣ tau_m -ᵣ et *ᵣ (c +ᵣ p_m)
    let twoG1 := (em_eta *ᵣ em_eta) *ᵣ ((I +ᵣ tau_p) *ᵣ (I +ᵣ tau_p) -ᵣ tau_m *ᵣ tau_m)
    let twoG2 := (irho *ᵣ irho) *ᵣ (twoR *ᵣ c *ᵣ (p_p -ᵣ p_m) +ᵣ (p_p *ᵣ p_p -ᵣ p_m *ᵣ p_m))
    let twoG3 := (irho *ᵣ irho) *ᵣ (Wp *ᵣ Wp -ᵣ Wm *ᵣ Wm)
    D *ᵣ (Bp2 -ᵣ Bm2) = twoG1 +ᵣ twoG2 +ᵣ twoG3 := by
  dsimp only
  have lagrange_side (a b T Z sig : R)
      (hN : (F.one +ᵣ a *ᵣ a +ᵣ b *ᵣ b) *ᵣ sig = a *ᵣ T +ᵣ b *ᵣ Z) :
      (F.one +ᵣ a *ᵣ a +ᵣ b *ᵣ b) *ᵣ
        (sig *ᵣ sig +ᵣ (T -ᵣ a *ᵣ sig) *ᵣ (T -ᵣ a *ᵣ sig) +ᵣ (Z -ᵣ b *ᵣ sig) *ᵣ (Z -ᵣ b *ᵣ sig))
      = T *ᵣ T +ᵣ Z *ᵣ Z +ᵣ (b *ᵣ T -ᵣ a *ᵣ Z) *ᵣ (b *ᵣ T -ᵣ a *ᵣ Z) := by
    have h_quad :
        sig *ᵣ sig +ᵣ (T -ᵣ a *ᵣ sig) *ᵣ (T -ᵣ a *ᵣ sig) +ᵣ (Z -ᵣ b *ᵣ sig) *ᵣ (Z -ᵣ b *ᵣ sig)
      = (T *ᵣ T +ᵣ Z *ᵣ Z)
        +ᵣ (((F.one +ᵣ a *ᵣ a +ᵣ b *ᵣ b) *ᵣ sig) *ᵣ sig
            -ᵣ twoR *ᵣ sig *ᵣ (a *ᵣ T +ᵣ b *ᵣ Z)) := by
      apply eq_of_sub_eq_zero
      simp only [sub_def_eq, twoR_def_eq, neg_add_distrib, neg_neg,
                 F.left_distrib, right_distrib, neg_mul, mul_neg, F.one_mul]
      calc _
        = (T *ᵣ T +ᵣ (~ᵣ (T *ᵣ T))) +ᵣ (Z *ᵣ Z +ᵣ (~ᵣ (Z *ᵣ Z)))
          +ᵣ (sig *ᵣ sig +ᵣ (~ᵣ (sig *ᵣ sig)))
          +ᵣ ((a *ᵣ sig) *ᵣ (a *ᵣ sig) +ᵣ (~ᵣ (a *ᵣ a *ᵣ sig *ᵣ sig)))
          +ᵣ ((b *ᵣ sig) *ᵣ (b *ᵣ sig) +ᵣ (~ᵣ (b *ᵣ b *ᵣ sig *ᵣ sig)))
          +ᵣ (sig *ᵣ (a *ᵣ T) +ᵣ (~ᵣ (T *ᵣ (a *ᵣ sig))))
          +ᵣ (sig *ᵣ (a *ᵣ T) +ᵣ (~ᵣ ((a *ᵣ sig) *ᵣ T)))
          +ᵣ (sig *ᵣ (b *ᵣ Z) +ᵣ (~ᵣ (Z *ᵣ (b *ᵣ sig))))
          +ᵣ (sig *ᵣ (b *ᵣ Z) +ᵣ (~ᵣ ((b *ᵣ sig) *ᵣ Z))) := by ac_rfl
        _ = F.zero := by
          have ha2 : a *ᵣ a *ᵣ sig *ᵣ sig = (a *ᵣ sig) *ᵣ (a *ᵣ sig) := by ac_rfl
          have hb2 : b *ᵣ b *ᵣ sig *ᵣ sig = (b *ᵣ sig) *ᵣ (b *ᵣ sig) := by ac_rfl
          have hat1 : T *ᵣ (a *ᵣ sig) = sig *ᵣ (a *ᵣ T) := by ac_rfl
          have hat2 : (a *ᵣ sig) *ᵣ T = sig *ᵣ (a *ᵣ T) := by ac_rfl
          have hbz1 : Z *ᵣ (b *ᵣ sig) = sig *ᵣ (b *ᵣ Z) := by ac_rfl
          have hbz2 : (b *ᵣ sig) *ᵣ Z = sig *ᵣ (b *ᵣ Z) := by ac_rfl
          rw [ha2, hb2, hat1, hat2, hbz1, hbz2]
          simp only [add_right_neg, F.zero_add]
    rw [h_quad, hN, F.left_distrib]
    have h_sig :
        (a *ᵣ T +ᵣ b *ᵣ Z) *ᵣ sig -ᵣ twoR *ᵣ sig *ᵣ (a *ᵣ T +ᵣ b *ᵣ Z)
      = ~ᵣ (sig *ᵣ (a *ᵣ T +ᵣ b *ᵣ Z)) := by
      generalize (a *ᵣ T +ᵣ b *ᵣ Z) = S
      have hcomm : S *ᵣ sig = sig *ᵣ S := F.mul_comm _ _
      rw [hcomm, twoR_def_eq, right_distrib, right_distrib, F.one_mul]
      simp only [sub_def_eq, neg_add_distrib]
      have hc : sig *ᵣ S +ᵣ ((~ᵣ (sig *ᵣ S)) +ᵣ (~ᵣ (sig *ᵣ S)))
              = (sig *ᵣ S +ᵣ (~ᵣ (sig *ᵣ S))) +ᵣ (~ᵣ (sig *ᵣ S)) := by ac_rfl
      rw [hc, add_right_neg, F.zero_add]
    rw [h_sig, mul_neg]
    have h_ds : (F.one +ᵣ a *ᵣ a +ᵣ b *ᵣ b) *ᵣ (sig *ᵣ (a *ᵣ T +ᵣ b *ᵣ Z))
              = (a *ᵣ T +ᵣ b *ᵣ Z) *ᵣ (a *ᵣ T +ᵣ b *ᵣ Z) := by
      calc (F.one +ᵣ a *ᵣ a +ᵣ b *ᵣ b) *ᵣ (sig *ᵣ (a *ᵣ T +ᵣ b *ᵣ Z))
          = ((F.one +ᵣ a *ᵣ a +ᵣ b *ᵣ b) *ᵣ sig) *ᵣ (a *ᵣ T +ᵣ b *ᵣ Z) := (F.mul_assoc _ _ _).symm
        _ = (a *ᵣ T +ᵣ b *ᵣ Z) *ᵣ (a *ᵣ T +ᵣ b *ᵣ Z) := by rw [hN]
    rw [h_ds]
    apply eq_of_sub_eq_zero
    simp only [sub_def_eq, neg_add_distrib, neg_neg, F.left_distrib, right_distrib,
               neg_mul, mul_neg, F.one_mul]
    calc _
      = (T *ᵣ T +ᵣ (~ᵣ (T *ᵣ T))) +ᵣ (Z *ᵣ Z +ᵣ (~ᵣ (Z *ᵣ Z)))
        +ᵣ ((a *ᵣ a) *ᵣ (T *ᵣ T) +ᵣ (~ᵣ ((a *ᵣ T) *ᵣ (a *ᵣ T))))
        +ᵣ ((b *ᵣ b) *ᵣ (Z *ᵣ Z) +ᵣ (~ᵣ ((b *ᵣ Z) *ᵣ (b *ᵣ Z))))
        +ᵣ ((a *ᵣ a) *ᵣ (Z *ᵣ Z) +ᵣ (~ᵣ ((a *ᵣ Z) *ᵣ (a *ᵣ Z))))
        +ᵣ ((b *ᵣ b) *ᵣ (T *ᵣ T) +ᵣ (~ᵣ ((b *ᵣ T) *ᵣ (b *ᵣ T))))
        +ᵣ ((b *ᵣ T) *ᵣ (a *ᵣ Z) +ᵣ (~ᵣ ((a *ᵣ T) *ᵣ (b *ᵣ Z))))
        +ᵣ ((a *ᵣ Z) *ᵣ (b *ᵣ T) +ᵣ (~ᵣ ((b *ᵣ Z) *ᵣ (a *ᵣ T)))) := by ac_rfl
      _ = F.zero := by
        have m1 : (a *ᵣ T) *ᵣ (a *ᵣ T) = (a *ᵣ a) *ᵣ (T *ᵣ T) := by ac_rfl
        have m2 : (b *ᵣ Z) *ᵣ (b *ᵣ Z) = (b *ᵣ b) *ᵣ (Z *ᵣ Z) := by ac_rfl
        have m3 : (a *ᵣ Z) *ᵣ (a *ᵣ Z) = (a *ᵣ a) *ᵣ (Z *ᵣ Z) := by ac_rfl
        have m4 : (b *ᵣ T) *ᵣ (b *ᵣ T) = (b *ᵣ b) *ᵣ (T *ᵣ T) := by ac_rfl
        have m5 : (a *ᵣ T) *ᵣ (b *ᵣ Z) = (b *ᵣ T) *ᵣ (a *ᵣ Z) := by ac_rfl
        have m6 : (b *ᵣ Z) *ᵣ (a *ᵣ T) = (a *ᵣ Z) *ᵣ (b *ᵣ T) := by ac_rfl
        rw [m1, m2, m3, m4, m5, m6]; simp only [add_right_neg, F.zero_add]
  rw [mul_sub, lagrange_side _ _ _ _ _ hNp, lagrange_side _ _ _ _ _ hNm]
  have hW (U V : R) :
      (e_eta *ᵣ irho *ᵣ epR) *ᵣ (em_eta *ᵣ U) -ᵣ et *ᵣ (irho *ᵣ V)
    = irho *ᵣ (epR *ᵣ U -ᵣ et *ᵣ V) := by
    have h1 : (e_eta *ᵣ irho *ᵣ epR) *ᵣ (em_eta *ᵣ U) = irho *ᵣ (epR *ᵣ U) := by
      calc (e_eta *ᵣ irho *ᵣ epR) *ᵣ (em_eta *ᵣ U)
          = (e_eta *ᵣ em_eta) *ᵣ (irho *ᵣ (epR *ᵣ U)) := by ac_rfl
        _ = irho *ᵣ (epR *ᵣ U) := by rw [h_ee, F.one_mul]
    have h2 : et *ᵣ (irho *ᵣ V) = irho *ᵣ (et *ᵣ V) := by ac_rfl
    rw [h1, h2, ← mul_sub]
  rw [hW (I +ᵣ tau_p) (c +ᵣ p_p), hW tau_m (c +ᵣ p_m)]
  generalize (epR *ᵣ (I +ᵣ tau_p) -ᵣ et *ᵣ (c +ᵣ p_p)) = Wp
  generalize (epR *ᵣ tau_m -ᵣ et *ᵣ (c +ᵣ p_m)) = Wm
  generalize (I +ᵣ tau_p) = Ip
  apply eq_of_sub_eq_zero
  simp only [sub_def_eq, twoR_def_eq, neg_add_distrib, neg_neg,
             F.left_distrib, right_distrib, mul_neg, F.one_mul]
  calc _
    = ((em_eta *ᵣ Ip) *ᵣ (em_eta *ᵣ Ip) +ᵣ (~ᵣ ((em_eta *ᵣ em_eta) *ᵣ (Ip *ᵣ Ip))))
      +ᵣ ((em_eta *ᵣ em_eta) *ᵣ (tau_m *ᵣ tau_m) +ᵣ (~ᵣ ((em_eta *ᵣ tau_m) *ᵣ (em_eta *ᵣ tau_m))))
      +ᵣ ((irho *ᵣ c) *ᵣ (irho *ᵣ c) +ᵣ (~ᵣ ((irho *ᵣ c) *ᵣ (irho *ᵣ c))))
      +ᵣ ((irho *ᵣ c) *ᵣ (irho *ᵣ p_p) +ᵣ (~ᵣ ((irho *ᵣ irho) *ᵣ (c *ᵣ p_p))))
      +ᵣ ((irho *ᵣ p_p) *ᵣ (irho *ᵣ c) +ᵣ (~ᵣ ((irho *ᵣ irho) *ᵣ (c *ᵣ p_p))))
      +ᵣ ((irho *ᵣ irho) *ᵣ (c *ᵣ p_m) +ᵣ (~ᵣ ((irho *ᵣ c) *ᵣ (irho *ᵣ p_m))))
      +ᵣ ((irho *ᵣ irho) *ᵣ (c *ᵣ p_m) +ᵣ (~ᵣ ((irho *ᵣ p_m) *ᵣ (irho *ᵣ c))))
      +ᵣ ((irho *ᵣ p_p) *ᵣ (irho *ᵣ p_p) +ᵣ (~ᵣ ((irho *ᵣ irho) *ᵣ (p_p *ᵣ p_p))))
      +ᵣ ((irho *ᵣ irho) *ᵣ (p_m *ᵣ p_m) +ᵣ (~ᵣ ((irho *ᵣ p_m) *ᵣ (irho *ᵣ p_m))))
      +ᵣ ((irho *ᵣ Wp) *ᵣ (irho *ᵣ Wp) +ᵣ (~ᵣ ((irho *ᵣ irho) *ᵣ (Wp *ᵣ Wp))))
      +ᵣ ((irho *ᵣ irho) *ᵣ (Wm *ᵣ Wm) +ᵣ (~ᵣ ((irho *ᵣ Wm) *ᵣ (irho *ᵣ Wm)))) := by ac_rfl
    _ = F.zero := by
      have q1 : (em_eta *ᵣ em_eta) *ᵣ (Ip *ᵣ Ip) = (em_eta *ᵣ Ip) *ᵣ (em_eta *ᵣ Ip) := by ac_rfl
      have q2 : (em_eta *ᵣ tau_m) *ᵣ (em_eta *ᵣ tau_m) = (em_eta *ᵣ em_eta) *ᵣ (tau_m *ᵣ tau_m) := by ac_rfl
      have q3 : (irho *ᵣ irho) *ᵣ (c *ᵣ p_p) = (irho *ᵣ c) *ᵣ (irho *ᵣ p_p) := by ac_rfl
      have q4 : (irho *ᵣ p_p) *ᵣ (irho *ᵣ c) = (irho *ᵣ c) *ᵣ (irho *ᵣ p_p) := by ac_rfl
      have q5 : (irho *ᵣ c) *ᵣ (irho *ᵣ p_m) = (irho *ᵣ irho) *ᵣ (c *ᵣ p_m) := by ac_rfl
      have q6 : (irho *ᵣ p_m) *ᵣ (irho *ᵣ c) = (irho *ᵣ irho) *ᵣ (c *ᵣ p_m) := by ac_rfl
      have q7 : (irho *ᵣ irho) *ᵣ (p_p *ᵣ p_p) = (irho *ᵣ p_p) *ᵣ (irho *ᵣ p_p) := by ac_rfl
      have q8 : (irho *ᵣ p_m) *ᵣ (irho *ᵣ p_m) = (irho *ᵣ irho) *ᵣ (p_m *ᵣ p_m) := by ac_rfl
      have q9 : (irho *ᵣ irho) *ᵣ (Wp *ᵣ Wp) = (irho *ᵣ Wp) *ᵣ (irho *ᵣ Wp) := by ac_rfl
      have q10 : (irho *ᵣ Wm) *ᵣ (irho *ᵣ Wm) = (irho *ᵣ irho) *ᵣ (Wm *ᵣ Wm) := by ac_rfl
      rw [q1, q2, q3, q4, q5, q6, q7, q8, q9, q10]; simp only [add_right_neg, F.zero_add]

/-!
## 2. Equation (5.2) & Lemma 5.1 — Exact Surface Quotient Rule & Four-Channel `dev_psi`
-/

/-- **Equation (5.2) Full-Pressure Quotient Decomposition:** -/
theorem quotient_rule_full_pressure_decomp (invD dp F_zm dD : R) :
    let P := dp +ᵣ F_zm;
    ~ᵣ (invD *ᵣ P *ᵣ dD)
      = (~ᵣ (invD *ᵣ F_zm *ᵣ dD)) -ᵣ (dp *ᵣ (invD *ᵣ dD)) := by
  dsimp only
  simp only [sub_def_eq, F.left_distrib, right_distrib, neg_add_distrib]
  have hm : invD *ᵣ dp *ᵣ dD = dp *ᵣ (invD *ᵣ dD) := by ac_rfl
  rw [hm]; ac_rfl

/-- **Lemma 5.1, Eq. (5.3) — Exact Four-Channel Surface Trace-Deviation Identity (`dev_psi`):** -/
theorem four_channel_dev_psi_identity
    (I c em2eta irho2 tau_p tau_m p_p p_m et epR psi_tp psi_tm psi_ppR psi_pmR : R) :
    let Wp   := epR *ᵣ (I +ᵣ tau_p) -ᵣ et *ᵣ (c +ᵣ p_p)
    let Wm   := epR *ᵣ tau_m -ᵣ et *ᵣ (c +ᵣ p_m)
    let dG1  := em2eta *ᵣ ((I +ᵣ tau_p) *ᵣ psi_tp -ᵣ tau_m *ᵣ psi_tm)
    let dG2  := irho2 *ᵣ (c *ᵣ (psi_ppR -ᵣ psi_pmR) +ᵣ (p_p *ᵣ psi_ppR -ᵣ p_m *ᵣ psi_pmR))
    let dWp  := epR *ᵣ psi_tp -ᵣ et *ᵣ psi_ppR
    let dWm  := epR *ᵣ psi_tm -ᵣ et *ᵣ psi_pmR
    let dG3  := irho2 *ᵣ (Wp *ᵣ dWp -ᵣ Wm *ᵣ dWm)
    let duN0 := I *ᵣ psi_tp +ᵣ c *ᵣ (psi_ppR -ᵣ psi_pmR)
    let Ctp  := I *ᵣ (em2eta -ᵣ F.one) +ᵣ em2eta *ᵣ tau_p +ᵣ (Wp *ᵣ irho2) *ᵣ epR
    let Cpp  := c *ᵣ (irho2 -ᵣ F.one) +ᵣ p_p *ᵣ irho2 -ᵣ (Wp *ᵣ irho2) *ᵣ et
    let Ctm  := em2eta *ᵣ tau_m +ᵣ (Wm *ᵣ irho2) *ᵣ epR
    let Cpm  := c *ᵣ (irho2 -ᵣ F.one) +ᵣ p_m *ᵣ irho2 -ᵣ (Wm *ᵣ irho2) *ᵣ et
    (dG1 +ᵣ dG2 +ᵣ dG3) -ᵣ duN0
      = Ctp *ᵣ psi_tp +ᵣ Cpp *ᵣ psi_ppR -ᵣ Ctm *ᵣ psi_tm -ᵣ Cpm *ᵣ psi_pmR := by
  dsimp only
  generalize (epR *ᵣ (I +ᵣ tau_p) -ᵣ et *ᵣ (c +ᵣ p_p)) = Wp
  generalize (epR *ᵣ tau_m -ᵣ et *ᵣ (c +ᵣ p_m)) = Wm
  simp only [sub_def_eq, neg_add_distrib, neg_neg, F.left_distrib, right_distrib,
             neg_mul, mul_neg, mul_one]
  simp only [neg_eq_negOne_mul]
  ac_rfl

/-!
## 3. Equation (2.9) — Tamed Weight Submultiplicativity & Single-Beat Tail Shift Bound
-/

/-- **Equation (2.9a) — Tamed Weight Submultiplicativity:** -/
theorem wtame_submult
    {n_a n_b n_ab inv1K : R}
    (ha : F.le F.zero n_a) (hb : F.le F.zero n_b) (hab0 : F.le F.zero n_ab)
    (hK : F.le F.zero inv1K) (htri : F.le n_ab (n_a +ᵣ n_b)) :
    F.le (F.sqrt (F.one +ᵣ n_ab *ᵣ inv1K))
         (F.sqrt (F.one +ᵣ n_a *ᵣ inv1K) *ᵣ F.sqrt (F.one +ᵣ n_b *ᵣ inv1K)) := by
  have h1_nn : F.le F.zero F.one := le_of_lt (zero_lt_one (F := F))
  have haK := F.mul_nonneg ha hK; have hbK := F.mul_nonneg hb hK; have habK := F.mul_nonneg hab0 hK
  rw [le_sqrt_mul_sqrt (add_nonneg_r h1_nn haK) (add_nonneg_r h1_nn hbK)]
  apply sqrt_mono (add_nonneg_r h1_nn habK)
  have h1 : F.le (F.one +ᵣ n_ab *ᵣ inv1K) (F.one +ᵣ (n_a +ᵣ n_b) *ᵣ inv1K) :=
    F.add_le_add_left (mul_le_mul_of_nonneg_right htri hK) F.one
  have h_prod :
      (F.one +ᵣ n_a *ᵣ inv1K) *ᵣ (F.one +ᵣ n_b *ᵣ inv1K)
    = (F.one +ᵣ (n_a +ᵣ n_b) *ᵣ inv1K) +ᵣ (n_a *ᵣ inv1K) *ᵣ (n_b *ᵣ inv1K) := by
    simp only [F.left_distrib, right_distrib, F.one_mul, mul_one]; ac_rfl
  rw [h_prod]
  have h2 := F.add_le_add_left (F.mul_nonneg haK hbK) (F.one +ᵣ (n_a +ᵣ n_b) *ᵣ inv1K)
  rw [add_zero] at h2
  exact F.le_trans h1 h2

/-- **Equation (2.9b) — Single-Beat Tail Shift Bound (`k_in ≥ K_N`, no lower bound on `k_out`):** -/
theorem wtame_tail_shift
    {k_out k_in dk K_N : R}
    (hkout : F.le F.zero k_out) (hdk : F.le F.zero dk) (hKN : F.le F.zero K_N)
    (hcut : F.le K_N k_in) (htri : F.le k_out (k_in +ᵣ dk)) :
    F.le (F.sqrt (F.one +ᵣ k_out))
         (F.sqrt (F.one +ᵣ k_in) *ᵣ F.sqrt (F.one +ᵣ OrderedRealField.div dk (F.one +ᵣ K_N))) := by
  have h1_pos : F.lt F.zero F.one := zero_lt_one (F := F)
  have h1_nn  : F.le F.zero F.one := le_of_lt h1_pos
  have hkin   : F.le F.zero k_in := F.le_trans hKN hcut
  have h1KN_ge := F.add_le_add_left hKN F.one; rw [add_zero] at h1KN_ge
  have h1KN_pos : F.lt F.zero (F.one +ᵣ K_N) := lt_of_lt_of_le h1_pos h1KN_ge
  have hdiv_nn : F.le F.zero (OrderedRealField.div dk (F.one +ᵣ K_N)) := div_nonneg hdk h1KN_pos
  rw [le_sqrt_mul_sqrt (add_nonneg_r h1_nn hkin) (add_nonneg_r h1_nn hdiv_nn)]
  apply sqrt_mono (add_nonneg_r h1_nn hkout)
  have h1 : F.le (F.one +ᵣ k_out) ((F.one +ᵣ k_in) +ᵣ dk) := by
    have ht := F.add_le_add_left htri F.one; rw [← F.add_assoc] at ht; exact ht
  have hdk_le : F.le dk ((F.one +ᵣ k_in) *ᵣ OrderedRealField.div dk (F.one +ᵣ K_N)) := by
    have hm := mul_le_mul_of_nonneg_right (F.add_le_add_left hcut F.one) hdiv_nn
    rw [div_mul_cancel (ne_of_gt h1KN_pos)] at hm; exact hm
  have h_exp : (F.one +ᵣ k_in) +ᵣ (F.one +ᵣ k_in) *ᵣ OrderedRealField.div dk (F.one +ᵣ K_N)
             = (F.one +ᵣ k_in) *ᵣ (F.one +ᵣ OrderedRealField.div dk (F.one +ᵣ K_N)) := by
    rw [F.left_distrib, mul_one]
  rw [← h_exp]
  exact F.le_trans h1 (F.add_le_add_left hdk_le (F.one +ᵣ k_in))

/-!
## 4. Lemma 3.4(3) — Tail Coercivity Parabola Equivalence
-/

/-- **Lemma 3.4(3) — Upward Parabola Rearrangement:** -/
theorem tail_coercivity_parabola_equiv
    {mu_min k a b : R} (hka : F.lt F.zero (k +ᵣ a)) :
    let half := OrderedRealField.div F.one twoR
    let P_cut := mu_min *ᵣ (k *ᵣ k) -ᵣ (mu_min *ᵣ (F.one +ᵣ a) +ᵣ twoR *ᵣ b) *ᵣ k -ᵣ (mu_min +ᵣ twoR *ᵣ b) *ᵣ a
    F.le (half *ᵣ mu_min *ᵣ (F.one +ᵣ k)) (OrderedRealField.div (mu_min *ᵣ (k *ᵣ k)) (k +ᵣ a) -ᵣ b)
      ↔ F.le F.zero P_cut := by
  dsimp only
  have h2pos : F.lt F.zero twoR := twoR_pos
  have h2ka  : F.lt F.zero (twoR *ᵣ (k +ᵣ a)) := mul_pos h2pos hka
  have h_ident :
      (twoR *ᵣ (k +ᵣ a)) *ᵣ
        ((OrderedRealField.div (mu_min *ᵣ (k *ᵣ k)) (k +ᵣ a) -ᵣ b)
          -ᵣ (OrderedRealField.div F.one twoR *ᵣ mu_min *ᵣ (F.one +ᵣ k)))
    = mu_min *ᵣ (k *ᵣ k) -ᵣ (mu_min *ᵣ (F.one +ᵣ a) +ᵣ twoR *ᵣ b) *ᵣ k -ᵣ (mu_min +ᵣ twoR *ᵣ b) *ᵣ a := by
    have h_t1 :
        (twoR *ᵣ (k +ᵣ a)) *ᵣ OrderedRealField.div (mu_min *ᵣ (k *ᵣ k)) (k +ᵣ a)
      = twoR *ᵣ (mu_min *ᵣ (k *ᵣ k)) := by
      rw [F.mul_assoc, div_mul_cancel (ne_of_gt hka)]
    have h_t2 :
        (twoR *ᵣ (k +ᵣ a)) *ᵣ (OrderedRealField.div F.one twoR *ᵣ mu_min *ᵣ (F.one +ᵣ k))
      = (k +ᵣ a) *ᵣ (mu_min *ᵣ (F.one +ᵣ k)) := by
      calc (twoR *ᵣ (k +ᵣ a)) *ᵣ (OrderedRealField.div F.one twoR *ᵣ mu_min *ᵣ (F.one +ᵣ k))
          = (twoR *ᵣ OrderedRealField.div F.one twoR) *ᵣ ((k +ᵣ a) *ᵣ (mu_min *ᵣ (F.one +ᵣ k))) := by ac_rfl
        _ = (k +ᵣ a) *ᵣ (mu_min *ᵣ (F.one +ᵣ k)) := by rw [div_mul_cancel (ne_of_gt h2pos), F.one_mul]
    rw [mul_sub, mul_sub, h_t1, h_t2]
    have hmk : k *ᵣ (mu_min *ᵣ k) = mu_min *ᵣ (k *ᵣ k) := by ac_rfl
    have hamk : a *ᵣ (mu_min *ᵣ k) = mu_min *ᵣ a *ᵣ k := by ac_rfl
    simp only [sub_def_eq, twoR_def_eq, F.left_distrib, right_distrib,
               F.one_mul, mul_one, neg_add_distrib, hmk, hamk]
    generalize (mu_min *ᵣ (k *ᵣ k)) = MK2
    calc _
      = (MK2 +ᵣ (~ᵣ MK2))
        +ᵣ ((MK2 +ᵣ (((~ᵣ (mu_min *ᵣ k)) +ᵣ (~ᵣ (mu_min *ᵣ a *ᵣ k))) +ᵣ ((~ᵣ (b *ᵣ k)) +ᵣ (~ᵣ (b *ᵣ k)))))
            +ᵣ ((~ᵣ (mu_min *ᵣ a)) +ᵣ ((~ᵣ (b *ᵣ a)) +ᵣ (~ᵣ (b *ᵣ a))))) := by
          have hc1 : ~ᵣ (k *ᵣ b) = ~ᵣ (b *ᵣ k) := by rw [F.mul_comm]
          have hc2 : ~ᵣ (a *ᵣ b) = ~ᵣ (b *ᵣ a) := by rw [F.mul_comm]
          have hc3 : ~ᵣ (k *ᵣ mu_min) = ~ᵣ (mu_min *ᵣ k) := by rw [F.mul_comm]
          have hc4 : ~ᵣ (a *ᵣ mu_min) = ~ᵣ (mu_min *ᵣ a) := by rw [F.mul_comm]
          rw [hc1, hc2, hc3, hc4]; ac_rfl
      _ = _ := by rw [add_right_neg, F.zero_add]
  constructor
  · intro hle
    have hm := mul_le_mul_of_nonneg_left (sub_nonneg_of_le hle) (le_of_lt h2ka)
    rw [mul_zero, h_ident] at hm; exact hm
  · intro hP
    rw [← h_ident] at hP
    have hm : F.le ((twoR *ᵣ (k +ᵣ a)) *ᵣ F.zero)
                   ((twoR *ᵣ (k +ᵣ a)) *ᵣ
                     ((OrderedRealField.div (mu_min *ᵣ (k *ᵣ k)) (k +ᵣ a) -ᵣ b)
                       -ᵣ (OrderedRealField.div F.one twoR *ᵣ mu_min *ᵣ (F.one +ᵣ k)))) := by
      rw [mul_zero]; exact hP
    exact le_of_sub_nonneg (le_of_mul_le_mul_left hm h2ka)

end PiolaSurface

end StellaratorProof.Algebra
