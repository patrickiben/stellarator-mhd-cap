import StellaratorProof.AlgebraicPiolaSurface
import StellaratorProof.AlgebraicRemainders

/-!
# Umbrella Module: Machine-Checked Algebraic Identities for 3D Sharp-Boundary Stellarator Equilibria

Re-exports the zero-Mathlib, zero-`sorry`, zero-`native_decide`, zero-custom-axiom algebraic
core over any `OrderedRealField R`:
- `StellaratorProof.AlgebraicPiolaSurface` (Prop. 2.1 curved-torus Piola identities, zero-curvature
  `L_0` cancellation, Eq. (2.7)–(2.8) pulled-back surface magnetic-pressure jump formula, Eq. (5.2)
  full-pressure quotient decomposition, Lemma 5.1 four-channel `dev_psi` identity, Eq. (2.9) tamed
  weight submultiplicativity and single-beat tail shift, and Lemma 3.4(3) tail parabola equivalence).
- `StellaratorProof.AlgebraicRemainders` (Prop. 5.2 core `(1 - x)⁻²` remainder identity and all
  seven cancellation-free positive remainder decompositions and nonnegativity proofs).
-/
