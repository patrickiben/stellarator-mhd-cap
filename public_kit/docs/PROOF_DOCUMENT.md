# Rigorous Analytic Lemmas and Proof Architecture for Finite-Shaping 3D Sharp-Boundary (MRxMHD) Stellarator Equilibria

This document supplies the complete, self-contained deductive proofs of every analytical lemma underlying the three-track computer-assisted existence and local-uniqueness proof (CAP) kit (`kit_final` / `stellarator_mrxmhd_cap`), closing all items in the hostile audit checklist (`P6`: Riccati/Sturm Dirichlet-to-Neumann comparisons `M2`, the outer-half $|E'|$ comparison lemma `M1` Variant C, the core-face opposite-face extension bound `C2`, the core-face trace inequalities `M3`, the four-channel surface trace-deviation bound `dev_psi` `C1`, and the cancellation-free positive remainder identities `D1`).

---

## 1. Physical Formulation, Curved-$\mathbb{R}^3$ Geometry, and Function Spaces

### 1.1 Sharp-Boundary Vacuum MRxMHD Equilibrium Problem

We seek genuinely three-dimensional, non-axisymmetric, non-helically-symmetric two-region vacuum magnetohydrodynamic (MRxMHD) equilibria ($\mu = 0$ in both regions, fixed poloidal/toroidal circulations) separated by a free smooth plasma-vacuum interface $\Gamma_\eta$ inside a prescribed smooth conducting outer wall $\Gamma_w$ (making Bruno & Laurence, *CPAM* 1996, explicit at finite shaping amplitude):

- **Curved Euclidean toroidal coordinates (Theorem 2, $\kappa_{\text{tor}} := 1/R_0 > 0$):** With major radius $R_0 = 1/\kappa_{\text{tor}}$, field-period number $N_{\text{fp}} \in \mathbb{N}$ such that $R_{\text{eff}} := R_0 / N_{\text{fp}} = 2$, minor radius $R > 0$, poloidal angle $\theta \in \mathbb{T}$, and field-period toroidal angle $\phi = N_{\text{fp}} \zeta \in \mathbb{T}$, the Euclidean embedding in $\mathbb{R}^3$ is
  $$\mathbf{X}(R, \theta, \phi) = \bigl((R_0 + R\cos\theta)\cos(\phi/N_{\text{fp}}),\; (R_0 + R\cos\theta)\sin(\phi/N_{\text{fp}}),\; R\sin\theta\bigr).$$
  The Euclidean metric is $ds_{\mathbb{R}^3}^2 = dR^2 + R^2 d\theta^2 + R_{\text{eff}}^2 \rho^2 d\phi^2$, where the dimensionless toroidal curvature factor is
  $$\rho(R, \theta) := 1 + \kappa_{\text{tor}} R \cos\theta.$$
  For Theorem 2 ($R_0 = 10{,}000$, $N_{\text{fp}} = 5{,}000$, $\kappa_{\text{tor}} = 10^{-4}$, $R_{\text{eff}} = 2$), the plasma core is a nested toroidal shell bounded internally by a conducting circular inner torus at $R = r_0 = 1/2$.
- **Straight periodic cylindrical limit (Theorems 1a & 1b, $\kappa_{\text{tor}} = 0$, $\rho \equiv 1$):** The plasma core is the solid cylinder $0 \le R < r_1 e^{\eta(\theta,\phi)}$ ($r_1 = 1$), with exact solid-core Bessel regularity as $R \to 0^+$ (encoded by the exact Dirichlet-to-Neumann map at $R = r_0 = 1/2$).
- **Two-helicity non-symmetric outer wall:** With unperturbed radii $r_1 = 1$, $r_2 = 2$ ($S := \ln(r_2/r_1) = \ln 2$), the conducting wall is prescribed by
  $$R_{\text{wall}}(\theta, \phi) = r_2 \exp\bigl(w(\theta, \phi)\bigr), \qquad w(\theta, \phi) := \epsilon_1 \cos(2\theta + \phi) + \epsilon_2 \cos(-3\theta + 2\phi),$$
  whose mode determinant is $\det\begin{pmatrix} 2 & 1 \\ -3 & 2 \end{pmatrix} = 7 \neq 0$, forbidding both axisymmetry and any single-helicity symmetry.
- **Equilibrium PDEs:** The free interface is $R = r_1 \exp(\eta(\theta, \phi))$ with zero-mean stellarator-symmetric (even cosine) displacement $\eta(\theta, \phi) = \sum_{(m,n)\neq(0,0)} \hat{\eta}_{m,n}\cos(m\theta + n\phi)$, and the vacuum magnetic fields are $\mathbf{B}_\pm = \nabla \Phi_\pm$ with fixed circulations $(B_{\theta,+}, B_{z,+}, B_{\theta,-}, B_{z,-}) = (1/2, 2, 0, 2)$:
  $$\Phi_+ = B_{\theta,+}\theta + B_{z,+} R_{\text{eff}}\phi + u_+, \qquad \Phi_- = B_{z,-} R_{\text{eff}}\phi + u_-,$$
  where $u_\pm$ are odd-sine perturbations satisfying:
  1. $\Delta_{\mathbb{R}^3} \Phi_\pm = 0$ in the outer region $\Omega_+(\eta)$ and inner region $\Omega_-(\eta)$,
  2. $\mathbf{B}_\pm \cdot \mathbf{n} = 0$ on the interface $\Gamma_\eta$, on the outer wall $\Gamma_w$ ($\mathbf{B}_+\cdot\mathbf{n}_w = 0$), and on the inner boundary (solid-core regularity for Theorems 1a/1b; $\mathbf{B}_-\cdot\mathbf{n}_{\text{core}} = 0$ at $R = 1/2$ for Theorem 2),
  3. Tangential pressure balance across $\Gamma_\eta$:
     $$\frac{1}{2}\bigl(|\mathbf{B}_+|^2 - |\mathbf{B}_-|^2\bigr)\Big|_{\Gamma_\eta} = \Delta p = \text{const} > 0.$$

### 1.2 Multiplicative Log-Radial Piola Pull-Back and Exact Identities

Let $A_+ := [0, S]$ and $A_- := [-S, 0]$ ($S = \ln 2$). Given $\eta$, let $h_+ \in C^2(A_+ \times \mathbb{T}^2)$ and $h_- \in C^2(A_- \times \mathbb{T}^2)$ be the $L_0$-harmonic extensions satisfying
$$L_0 h_\pm := \partial_s^2 h_\pm + \partial_\theta^2 h_\pm + \frac{e^{2s}}{R_{\text{eff}}^2}\partial_\phi^2 h_\pm = 0,$$
with boundary values $h_+(0) = \eta$, $h_+(S) = w$, $h_-(0) = \eta$, $h_-(-S) = 0$. Pulling back via $R(s,\theta,\phi) = e^{s + h_\pm(s,\theta,\phi)}$ ($r_1 = 1$, $J := 1 + h_s > 0$, $\rho = 1 + \kappa_{\text{tor}} e^{s+h}\cos\theta$), the volume Laplacian $\Delta_{\mathbb{R}^3}\Phi = 0$ becomes the divergence-form elliptic PDE (all $1/R$ singularities eliminated identically):
$$\mathcal{L}(h) u := \partial_s(a_{ss} u_s + a_{s\theta} u_\theta + a_{s\phi} u_\phi) + \partial_\theta(a_{s\theta} u_s + a_{\theta\theta} u_\theta) + \partial_\phi(a_{s\phi} u_s + a_{\phi\phi} u_\phi) = f_{\text{curv}}(h),$$
where $f_{\text{curv}}(h) := B_{\theta,\pm}\,\kappa_{\text{tor}} e^{s+h} J \sin\theta$ ($B_{\theta,+} = I = 1/2$ on $A_+$, $B_{\theta,-} = 0$ on $A_-$), with coefficients (setting $a_{s\phi} = -\rho^{-1} e^{2(s+h)} R_{\text{eff}}^{-2} h_\phi$, $a_{\phi\phi} = \rho^{-1} e^{2(s+h)} R_{\text{eff}}^{-2} J$, $a_{s\theta} = -\rho h_\theta$, $a_{\theta\theta} = \rho J$, $a_{ss} = J^{-1}(\rho(1 + h_\theta^2) + \rho^{-1} e^{2(s+h)} R_{\text{eff}}^{-2} h_\phi^2)$). Because the curved-torus pull-back satisfies the exact Piola identities
$$\partial_s a_{s\theta} + \partial_\theta a_{\theta\theta} = \kappa_{\text{tor}} e^{s+h}(-\sin\theta) J, \qquad \partial_s a_{s\phi} + \partial_\phi a_{\phi\phi} = 0,$$
$$D_s(h) := \partial_s a_{ss} + \partial_\theta a_{s\theta} + \partial_\phi a_{s\phi} = -\frac{1}{1+h_s}\bigl(a_{ss} h_{ss} + 2 a_{s\theta} h_{s\theta} + 2 a_{s\phi} h_{s\phi} + a_{\theta\theta} h_{\theta\theta} + a_{\phi\phi} h_{\phi\phi}\bigr) + \kappa_{\text{tor}} e^{s+h}\bigl(\cos\theta + h_\theta\sin\theta\bigr),$$
choosing $h$ to be $L_0$-harmonic eliminates the linear first-derivative term in $\mathcal{L}(h) - L_0$ (for $\kappa_{\text{tor}} = 0$, $D_s(h) = O(h^2)$ identically).

At the interface $s = 0$, eliminating $\partial_s u_\pm|_{s=0}$ via $\mathbf{B}_\pm \cdot \mathbf{n} = 0$ yields the exact surface pressure jump
$$P(\eta, u(\eta)) := \frac{1}{2}\bigl(|\mathbf{B}_+|^2 - |\mathbf{B}_-|^2\bigr)\Big|_{s=0} = \frac{N(\eta, u(\eta))}{D(\eta)},$$
where $D(\eta) := 1 + \eta_\theta^2 + \frac{e^{2\eta}}{\rho_0^2 R_{\text{eff}}^2}\eta_\phi^2$, $\rho_0 := 1 + \kappa_{\text{tor}} e^\eta \cos\theta$, and $N = G_1 + G_2 + G_3$ with
$$G_1 = \frac{1}{2}e^{-2\eta}\bigl((I + \tau_+)^2 - \tau_-^2\bigr), \quad G_2 = \frac{1}{\rho_0^2}\left(c(p_+ - p_-) + \frac{1}{2}(p_+^2 - p_-^2)\right), \quad G_3 = \frac{1}{2\rho_0^2}\bigl(W_+^2 - W_-^2\bigr),$$
with $I := B_{\theta,+} = 1/2$, $c := B_{z,+} = B_{z,-} = 2$, $\tau_\pm := \partial_\theta u_\pm|_{s=0}$, $p_\pm := R_{\text{eff}}^{-1}\partial_\phi u_\pm|_{s=0}$, $W_+ := \frac{\eta_\phi}{R_{\text{eff}}}(I + \tau_+) - \eta_\theta(c + p_+)$, and $W_- := \frac{\eta_\phi}{R_{\text{eff}}}\tau_- - \eta_\theta(c + p_-)$. Projecting out the mean mode $(0,0)$ defines the nonlinear surface operator $F(\eta) := \Pi_{\neq 0} P(\eta, u(\eta))$ and pressure jump $\Delta p(\eta) := \Pi_0 P(\eta, u(\eta))$.

### 1.3 Weighted Wiener-Sobolev Spaces, E-Norm, and Tamed Norm

For $(m, n) \in \mathbb{Z}^2 \setminus \{(0,0)\}$, define $k_n := n / R_{\text{eff}}$, $k_0 := \sqrt{m^2 + k_n^2} \ge 1/2$ (since $R_{\text{eff}} \le 2$), and $\omega(m, n) := 1 + k_0$.
- **Surface Banach algebras:** For $r \ge 0$, $\|f\|_r := \sum_{(m,n)} \omega(m,n)^r |\hat{f}_{m,n}|$ (using canonical half-lattice representatives with $\cos(m\theta+n\phi)$ amplitude $\hat{f}_{m,n}$). Submultiplicativity $\|fg\|_r \le \|f\|_r \|g\|_r$ holds for all $r \in [0, 1]$ since $\omega(k+l)^r \le (1 + |k| + |l|)^r \le (1+|k|)^r (1+|l|)^r = \omega(k)^r \omega(l)^r$.
- **Tamed norm at cutoff $K_N > 0$:** For any $K_N > 0$, define $w_{\text{tame}}(k; K_N) := \sqrt{1 + \frac{|k|}{1 + K_N}}$. Because $\frac{|a+b|}{1+K_N} \le \frac{|a|}{1+K_N} + \frac{|b|}{1+K_N}$, the tamed weight is submultiplicative ($w_{\text{tame}}(a+b) \le w_{\text{tame}}(a) w_{\text{tame}}(b)$), and for **every** output mode $k_{\text{out}} \in \mathbb{Z}^2$ and any input $|k_{\text{in}}| \ge K_N$, the triangle inequality $|k_{\text{out}}| \le |k_{\text{in}}| + |k_{\text{out}} - k_{\text{in}}|$ gives $\frac{\omega(k_{\text{out}})}{\omega(k_{\text{in}})} \le 1 + \frac{|k_{\text{out}} - k_{\text{in}}|}{1 + |k_{\text{in}}|} \le w_{\text{tame}}(k_{\text{out}} - k_{\text{in}}; K_N)^2$, so $\sqrt{\omega(k_{\text{out}})} / \sqrt{\omega(k_{\text{in}})} \le w_{\text{tame}}(k_{\text{out}} - k_{\text{in}}; K_N)$ (even when $|k_{\text{out}}| \ge K_{\text{out}} = 27/4 < K_N$).
- **Bulk Bochner space $B_0$:** On $I_\pm$ ($I_+ = [0, S]$, $I_- = [-S, 0]$), with $V_{m,n}(s) := m^2 + k_n^2 e^{2s}$, define the per-mode $H^2_s$-norm
  $$\|u_{m,n}\|_{H^2_s}^2 := \int_{I_\pm} \Bigl((u_{m,n}'')^2 + 2 V_{m,n}(s)(u_{m,n}')^2 + V_{m,n}(s)^2 u_{m,n}^2\Bigr)\,ds,$$
  and the Wiener-Bochner norm $\|u\|_{B_0} := \sum_{(m,n)\neq(0,0)} \|u_{m,n}\|_{H^2_s}$.
- **Energy-adapted $E$-norm:** Let $D_0 = \operatorname{diag}(d(m,n))$ be the diagonal symmetric linearized symbol of $F$ at $\eta = 0, \kappa_{\text{tor}} = 0$, where $d(m,n) > 0$ is certified coercive by Lemma 3.4 and `[NK-1]`. Define
  $$\|v\|_E := \sum_{(m,n)\neq(0,0)} \omega(m,n)^{1/2}\, d(m,n)\, |\hat{v}_{m,n}|.$$
  By definition, $D_0^{-1} : \dot{\ell}^1_{1/2} \to E$ is an **exact isometry**: $\|D_0^{-1} f\|_E = \|f\|_{\dot{\ell}^1_{1/2}}$, and $\|v\|_{3/2} \le C_{\text{inv}} \|v\|_E$ where $C_{\text{inv}} := \sup_{(m,n)\neq(0,0)} \frac{\omega(m,n)}{d(m,n)} = 1 / c_{\min}$.
- **Newton-Kantorovich operator:** Given an explicit finite Chebyshev-Fourier approximate equilibrium $(\tilde{\eta}, \tilde{u}_+, \tilde{u}_-)$, define $T(v) := v - D_0^{-1} F(\tilde{\eta} + v)$ on the closed ball $B_r(0) \subset E$. A fixed point $v^* \in B_r(0)$ of $T$ is a zero of $F(\tilde{\eta} + v^*) = 0$, hence an exact continuum sharp-boundary equilibrium $\eta^* = \tilde{\eta} + v^* \in C^{1,1/2}(\mathbb{T}^2)$ (smooth by elliptic bootstrapping).

### 1.4 Honest Scope of the Three Verification Tracks

| Track | Engine | Exact Mathematical Scope |
| :--- | :--- | :--- |
| **Track 1A & 1B** | Pure exact-$\mathbb{Q}$ (`fractions.Fraction`) & 256-bit dyadic-rational Python (AST-verified 0 floats, 0 C/MPFR) | **Track 1A** certifies smaller-amplitude straight equilibria at $\epsilon \in \{10^{-11},\; 1/(2\times 10^9),\; 10^{-9},\; 1/(4\times 10^7)\}$. **Track 1B** (`cert_3d_stellarator_full_dyadic.py` + `dyadic_*.py`) independently cross-certifies **Theorems 1a, 1b, and 2** at full amplitude (including pure-integer 100-bit Lobatto collocation + 256-bit a-posteriori BVP certification) and verifies all 31 exact rational Lean 4 gates with zero C/GMP/MPFR dependencies. |
| **Track 2** | C11 + 192-bit outward-rounded MPFR (`clang` or `gcc`, `-Wall -Wextra -Werror`, no `-ffast-math`) | Certifies **all continuum PDE, Bochner $H^2_s$, Bessel/Wronskian, expanded curved-$\mathbb{R}^3$ Piola, 3-tier contraction, ball-$L_2$, pressure-jump, and 3D mode-amplitude bounds** for **Theorems 1a, 1b, 2** ($\epsilon = 10^{-4}, 2\times 10^{-4}$) and global coercivity (incl. W7-X $R_0 = 5, \iota_+ = 5/6$), enforcing all 31 exact rational gates (`mpfr_cmp_q`). |
| **Track 3** | Standalone Lean 4.35.0 (0 Mathlib, 0 `sorry`, 0 `native_decide`, 0 custom axioms; 9 `.lean` files, 30 `#print axioms` theorems) | Machine-checks (a) the abstract Banach Contraction Mapping Theorem on $B_r(0)$, the exact rational closure inequalities (`decide`), and the deduction of existence, local uniqueness, $\Delta p^* > 0$, and strict 3D mode non-vanishing from typed hypotheses `StellaratorCertInterface` / `CurvedStellaratorCertInterface` discharged independently by Track 1B and Track 2, AND (b) all algebraic identities of the paper (`AlgebraicPiolaSurface.lean`, `AlgebraicRemainders.lean`: curved-torus Piola identities, zero-curvature $L_0$ cancellation, surface pressure jump $N/D$, full-pressure quotient rule, four-channel `dev_psi`, tamed-weight submultiplicativity & shift, tail parabola equivalence, and all 7 positive remainder decompositions & nonnegativity theorems). |

---

## 2. Main Theorems and Certified Quantitative Summary

**Theorems 1a, 1b (Straight Solid-Core 3D Stellarators) and Theorem 2 (Curved Euclidean $\mathbb{R}^3$ Toroidal Shell Stellarator).** For each parameter set in the table below, there exists a **unique** stellarator-symmetric ($N_{\text{fp}}$-periodic in Theorem 2) continuum sharp-boundary vacuum MRxMHD equilibrium $\eta^* = \tilde{\eta} + v^*$ in the $E$-norm ball $\|v^*\|_E \le r_{\text{lean}}$ (and identically in the larger Track 2 ball $\|v^*\|_E \le r_E$, since $r_{\text{lean}} < r_E$ and both satisfy Banach contraction closure with $C_{\text{inv}} r_E \le r_{\text{guard}} = 10^{-5}$), with strictly positive pressure jump $\Delta p(\eta^*) > 0$ and strictly nonzero incommensurate 3D modes $(2,1)$ and $(-3,2)$ (plus strictly nonzero Shafranov shift $(1,0)$ and toroidal-helical sideband $(1,1)$ in Theorem 2).

| Certified Quantity | Theorem 1a (Straight, $\epsilon = 10^{-4}$) | Theorem 1b (Straight, $\epsilon = 2\times 10^{-4}$) | Theorem 2 (Curved $\mathbb{R}^3$, $\kappa_{\text{tor}} = \epsilon = 10^{-4}$) |
| :--- | :---: | :---: | :---: |
| Physical wall shaping $r_2 \epsilon$ | $2\times 10^{-4}$ | $4\times 10^{-4}$ | $2\times 10^{-4}$ (shell core $r_0 = 1/2$) |
| Track 2 $\delta_0$ / Lean gate | $\le 3.375\times 10^{-12}$ / `34/10^13` | $\le 5.643\times 10^{-11}$ / `57/10^12` | $\le 3.015\times 10^{-11}$ / `31/10^12` |
| Track 2 $\kappa_0$ / Lean gate | $\le 0.68030$ / `6804/10000` | $\le 0.91223$ / `9123/10000` | $\le 0.93798$ / `9380/10000` |
| Track 2 $L_2$ / Lean gate | $\le 5.1454\times 10^6$ / `5200000` | $\le 1.0097\times 10^7$ / `10100000` | $\le 9.7741\times 10^6$ / `9800000` |
| Track 2 $r_E$ / Lean $r_{\text{ball}}$ | $2.1108\times 10^{-11}$ / `2/10^11` | $1.2859\times 10^{-9}$ / `75/10^11` | $9.7194\times 10^{-10}$ / `70/10^11` |
| Exact Lean $T_{\text{self}} / r_{\text{ball}}$ | $212613/250000 = 0.850452 < 1$ | $79367/80000 = 0.9920875 < 1$ | $690001/700000 \approx 0.985716 < 1$ |
| Exact Lean $K_{\text{lip}} = \kappa_0 + L_2 r$ | $85063/125000 = 0.680504 < 1$ | $7359/8000 = 0.919875 < 1$ | $47243/50000 = 0.94486 < 1$ |
| Certified $\Delta p^*$ / Lean gate | $\ge 0.12499997$ / `124999/10^6` | $\ge 0.12499805$ / `124998/10^6` | $\ge 0.12499880$ / `124998/10^6` |
| Certified $|\hat{\eta}^*_{2,1}|, |\hat{\eta}^*_{-3,2}|$ | $\ge 9.59493\times 10^{-5},\; 1.74439\times 10^{-5}$ | $\ge 1.91898\times 10^{-4},\; 3.48872\times 10^{-5}$ | $\ge 9.34906\times 10^{-5},\; 1.68995\times 10^{-5}$ |
| Certified $|\hat{\eta}^*_{1,0}|, |\hat{\eta}^*_{1,1}|$ | N/A (straight) | N/A (straight) | $\ge 2.13625\times 10^{-4},\; 1.29372\times 10^{-8}$ |
| `[NK-6]` cross-track gates | 9 / 9 PASS | 9 / 9 PASS | 13 / 13 PASS |

In addition, `mpfr/cert_3d_stellarator_mpfr.c` certifies exact global Bessel/Wronskian coercivity $c_{\min} = \inf_{(m,n)\neq(0,0)} d(m,n)/(1+k_{\text{tot}}) > 0$ for Compact ($R_0 = 2, r_2 = 2, \beta = 5.88\%$: $c_{\min} \ge 0.040558$), High-$\beta$ ($R_0 = 2, r_2 = 3/2, \beta = 15.06\%$: $c_{\min} \ge 0.035739$), and wall-stabilized W7-X aspect ratio ($R_0 = 5, r_2 = 3/2, \beta = 2.70\%, \iota_+ = 5/6$: $c_{\min} \ge 0.006989$).

---

## 3. Riccati and Sturm Comparison Lemmas for DtN Symbols and Infinite Tails (`M2`, `M4`)

Throughout this section, let $r_1 > 0$, $r_2 > r_1$, $S = \ln(r_2/r_1) > 0$, $(m, n) \in \mathbb{Z}^2 \setminus \{(0,0)\}$, $k_n = n / R_{\text{eff}}$, $k_{\text{tot}} = \sqrt{(m/r_1)^2 + k_n^2} > 0$, and $V(s) := m^2 + k_n^2 r_1^2 e^{2s}$ (so $\sqrt{V(0)} = r_1 k_{\text{tot}}$ and $0 \le V'(s) = 2 k_n^2 r_1^2 e^{2s} \le 2 V(s)$ for all $s \in \mathbb{R}$).

### Lemma 3.1 (Outer-Annulus DtN Upper Barrier $\lambda_+^{\text{DN}} < k_{\text{tot}} + \frac{1}{2 r_1}$)

Let $u \in C^2([0, S])$ solve $u''(s) = V(s) u(s)$ with wall Neumann boundary condition $u(S) = 1$, $u'(S) = 0$. Define the physical outer Dirichlet-to-Neumann eigenvalue $\lambda_+^{\text{DN}} := -\frac{u'(0)}{r_1 u(0)}$. Then
$$\lambda_+^{\text{DN}} < k_{\text{tot}} + \frac{1}{2 r_1}.$$

**Proof.** Since $u(S) = 1 > 0$, $u'(S) = 0$, and $V(s) > 0$ on $[0, S]$, integrating backward from $S$ shows that $u$ remains strictly $> 1$ and $u'(s) = -\int_s^S V(\tau)u(\tau)\,d\tau < 0$ for all $s \in [0, S)$. Thus the Riccati function $y(s) := -u'(s)/u(s)$ is smooth on $[0, S]$, satisfies $y(S) = 0$, $y(s) > 0$ on $[0, S)$, and solves
$$y'(s) = -\frac{u''(s)}{u(s)} + \left(\frac{u'(s)}{u(s)}\right)^2 = y(s)^2 - V(s).$$
Define the barrier $b(s) := \sqrt{V(s)} + \frac{1}{2}$. At $s = S$, $y(S) = 0 < b(S)$. Suppose for contradiction that $y(s) \ge b(s)$ somewhere on $[0, S]$, and let $s_* := \sup\{s \in [0, S] : y(s) \ge b(s)\} \in [0, S)$. By continuity, $y(s_*) = b(s_*)$ and $y(s) < b(s)$ for all $s \in (s_*, S]$, which requires the right-hand derivative to satisfy $y'(s_*) - b'(s_*) \le 0$. However, since $V'(s_*) \le 2 V(s_*)$,
$$b'(s_*) = \frac{V'(s_*)}{2\sqrt{V(s_*)}} \le \sqrt{V(s_*)},$$
whereas at $y(s_*) = \sqrt{V(s_*)} + \frac{1}{2}$,
$$y'(s_*) = \left(\sqrt{V(s_*)} + \frac{1}{2}\right)^2 - V(s_*) = \sqrt{V(s_*)} + \frac{1}{4}.$$
Hence $y'(s_*) - b'(s_*) \ge \frac{1}{4} > 0$, a contradiction. Therefore $y(s) < \sqrt{V(s)} + \frac{1}{2}$ for all $s \in [0, S]$. Evaluating at $s = 0$ and dividing by $r_1$ gives $\lambda_+^{\text{DN}} = y(0)/r_1 < (\sqrt{V(0)} + \frac{1}{2})/r_1 = k_{\text{tot}} + \frac{1}{2 r_1}$. $\square$

### Lemma 3.2 (Solid-Core DtN Upper Barrier $\lambda_-^{\text{DN}} \le k_{\text{tot}}$ and Amos-Type Lower Bound)

For the solid core $R \in (0, r_1]$ ($s = \ln(R/r_1) \in (-\infty, 0]$), let $\lambda_-^{\text{DN}} = |m|/r_1$ when $n = 0$ and $\lambda_-^{\text{DN}} = |k_n| I_{|m|}'(|k_n| r_1) / I_{|m|}(|k_n| r_1)$ when $n \neq 0$. Then:
1. $\lambda_-^{\text{DN}} \le k_{\text{tot}}$ for all $(m, n) \in \mathbb{Z}^2 \setminus \{(0,0)\}$ (strict inequality whenever $n \neq 0$);
2. For all $M := |m| \ge 0$ and $x > 0$,
   $$\frac{x I_M'(x)}{I_M(x)} > \sqrt{(M + 1)^2 + x^2} - 1;$$
3. Consequently, for $r_1 = 1$ and all $(m, n) \in \mathbb{Z}^2 \setminus \{(0,0)\}$, $\lambda_-^{\text{DN}} \ge \sqrt{k_0^2 + 1} - 1 = \frac{k_0^2}{\sqrt{k_0^2 + 1} + 1}$, and the solid-core boundary-to-bulk Bochner constant satisfies
   $$C_{\text{bF,int}}(A_-, \text{solid}) \le \sqrt{\frac{2(\sqrt{k_0^2 + 1} + 1)}{1 + k_0}}.$$

**Proof.** When $n = 0$, $\lambda_-^{\text{DN}} = |m|/r_1 = k_{\text{tot}}$, and for $r_1 = 1$, $k_0 = |m| > \sqrt{k_0^2 + 1} - 1$. Now assume $n \neq 0$ and write $x(s) := |k_n| r_1 e^s > 0$ ($x' = x$). The regular solution $u(s) = I_M(x(s)) > 0$ solves $u'' = V u$, so $z(s) := u'(s)/u(s) = x I_M'(x)/I_M(x)$ solves the forward Riccati ODE
$$z'(s) = V(s) - z(s)^2 \quad \text{on } (-\infty, 0], \qquad \lambda_-^{\text{DN}} = \frac{z(0)}{r_1}.$$
From the power series $I_M(x) = \frac{(x/2)^M}{M!}\bigl(1 + \frac{x^2}{4(M+1)} + \frac{x^4}{32(M+1)(M+2)} + O(x^6)\bigr)$,
$$z(s) = M + \frac{x^2}{2(M+1)} - \frac{x^4}{8(M+1)^2(M+2)} + O(x^6) \quad (x \to 0^+).$$

- *Part (1):* Let $B(s) := \sqrt{V(s)} = \sqrt{M^2 + x^2}$. As $x \to 0^+$, $B(s) = x$ if $M = 0$ and $B(s) = M + \frac{x^2}{2M} + O(x^4)$ if $M \ge 1$; in both cases $z(s) < B(s)$ for all sufficiently negative $s$. If $z$ ever reached $B$, at the smallest crossing point $s_* \le 0$ we would have $z(s_*) = B(s_*)$ and $z'(s_*) \ge B'(s_*)$, contradicting
  $$z'(s_*) = V(s_*) - B(s_*)^2 = 0 < \frac{x(s_*)^2}{\sqrt{V(s_*)}} = B'(s_*).$$
  Thus $z(0) < \sqrt{V(0)} = r_1 k_{\text{tot}}$, giving $\lambda_-^{\text{DN}} < k_{\text{tot}}$.
- *Part (2):* Set $R(s) := \sqrt{(M+1)^2 + x^2} > M + 1$ and $L(s) := R(s) - 1$. Then $V(s) = M^2 + x^2 = R^2 - 2M - 1$, and as $x \to 0^+$,
  $$L(s) = M + \frac{x^2}{2(M+1)} - \frac{x^4}{8(M+1)^3} + O(x^6).$$
  Since $(M+1)^2(M+2) > (M+1)^3$, we have $z(s) > L(s)$ for all sufficiently negative $s$. Moreover, $L'(s) = R'(s) = \frac{x^2}{R} = \frac{R^2 - (M+1)^2}{R}$ while $V(s) - L(s)^2 = (R^2 - 2M - 1) - (R - 1)^2 = 2(R - (M+1))$, so
  $$L'(s) - \bigl(V(s) - L(s)^2\bigr) = \frac{R^2 - (M+1)^2 - 2R\bigl(R - (M+1)\bigr)}{R} = -\frac{\bigl(R - (M+1)\bigr)^2}{R} < 0.$$
  At any hypothetical smallest crossing $s_*$ where $z(s_*) = L(s_*)$, we would need $z'(s_*) \le L'(s_*)$, contradicting $z'(s_*) = V(s_*) - L(s_*)^2 > L'(s_*)$. Hence $z(s) > L(s)$ for all $x > 0$.
- *Part (3):* At $r_1 = 1$, $z(0) > \sqrt{(M+1)^2 + k_n^2} - 1 = \sqrt{k_0^2 + 2M + 1} - 1 \ge \sqrt{k_0^2 + 1} - 1$. For the interface Neumann solution $u'' = V u$ on $[-S, 0]$ with $u'(0) = F$ and solid-core DtN condition $u'(-S) = \lambda_{\text{core}} u(-S)$ ($\lambda_{\text{core}} > 0$), integration by parts gives
  $$\int_{-S}^0 \bigl((u')^2 + V u^2\bigr)\,ds = u'(0)u(0) - u'(-S)u(-S) \le u'(0)u(0) = \frac{F^2}{\lambda_-^{\text{DN}}}.$$
  Since $V(s) \le V(0) = k_0^2$ on $[-S, 0]$ and $u'' = V u$,
  $$\|u\|_{H^2_s}^2 = \int_{-S}^0 \bigl(2 V (u')^2 + 2 V^2 u^2\bigr)\,ds \le 2 k_0^2 \int_{-S}^0 \bigl((u')^2 + V u^2\bigr)\,ds \le \frac{2 k_0^2 F^2}{\lambda_-^{\text{DN}}}.$$
  Dividing by $\omega F^2 = (1 + k_0) F^2$ and inserting $\lambda_-^{\text{DN}} \ge \frac{k_0^2}{\sqrt{k_0^2 + 1} + 1}$ gives the bound in `ode_bessel_iv.h:391-393`. $\square$

### Lemma 3.3 (Shell-Core DtN Bounds on $[-S, 0]$)

For the shell core ($r_1 = 1$, $u'' = V u$ on $[-S, 0]$, $u(-S) = 1$, $u'(-S) = 0$), let $\mu := \sqrt{m^2 + k_n^2 e^{-2S}} = \sqrt{m^2 + k_n^2/4} \ge k_0/2$ and $\lambda_-^{\text{shell}} := u'(0)/u(0)$. Then:
1. $\mu \tanh(\mu S) \le \lambda_-^{\text{shell}} \le k_0 \tanh(k_0 S) < k_0$;
2. $\lambda_-^{\text{shell}} \ge \frac{k_0}{\sqrt{2}}\tanh\!\left(\frac{k_0 S}{2\sqrt{2}}\right)$;
3. The shell-core interface boundary-to-bulk Bochner constant satisfies
   $$C_{\text{bF,int}}(A_-, \text{shell}) \le \sqrt{\min\!\left(4\coth(\mu S),\; 2\sqrt{2}\coth\!\left(\frac{k_0 S}{2\sqrt{2}}\right)\right)}.$$

**Proof.** On $[-S, 0]$, $z(s) := u'(s)/u(s)$ solves $z' = V(s) - z^2$ with $z(-S) = 0$, and $\mu^2 \le V(s) \le k_0^2$. Comparing with the constant-potential solutions $z_{\text{lo}}(s) = \mu\tanh(\mu(s+S))$ and $z_{\text{hi}}(s) = k_0\tanh(k_0(s+S))$ immediately gives $z_{\text{lo}}(s) \le z(s) \le z_{\text{hi}}(s)$ on $[-S, 0]$, proving (1) at $s = 0$. On the half-annulus $[-S/2, 0]$, $e^{2s} \ge e^{-S} = 1/2$, so $V(s) \ge \frac{1}{2}k_0^2$ and $z(-S/2) \ge 0$; comparing $z$ on $[-S/2, 0]$ with $\tilde{z}(s) = \frac{k_0}{\sqrt{2}}\tanh\bigl(\frac{k_0}{\sqrt{2}}(s + S/2)\bigr)$ ($\tilde{z}(-S/2) = 0 \le z(-S/2)$) gives (2) at $s = 0$. Finally, for $u'' = V u$ with $u'(0) = F$ and $u'(-S) = 0$, the exact same Bochner estimate as Lemma 3.2(3) gives $\|u\|_{H^2_s}^2 / (\omega F^2) \le \frac{2 k_0^2}{\omega \lambda_-^{\text{shell}}}$; using $k_0/\omega < 1$ and $k_0/\mu \le 2$ with (1) and (2) yields (3), matching `ode_bessel_iv.h:395-408`. $\square$

### Lemma 3.4 (Infinite-Tail Coercivity Floor, Forcing Ratios, and Pure-Poloidal Coverage)

Let $M := \begin{pmatrix} B_{\theta,+}^2 & B_{\theta,+} B_{z,+} \\ B_{\theta,+} B_{z,+} & B_{z,+}^2 + B_{z,-}^2 \end{pmatrix}$ with smallest eigenvalue $\mu_{\min} = \frac{2\det M}{\operatorname{tr} M + \sqrt{(\operatorname{tr} M)^2 - 4\det M}} > 0$. For every mode $(m, n) \in \mathbb{Z}^2 \setminus \{(0,0)\}$ with $w_+ := \frac{m}{r_1} B_{\theta,+} + k_n B_{z,+}$ and $w_- := k_n B_{z,-}$, the linearized symbol $d(m, n) = \frac{w_+^2}{\lambda_+^{\text{DN}}} + \frac{w_-^2}{\lambda_-^{\text{DN}}} - \frac{B_{\theta,+}^2}{r_1}$ satisfies:
1. $d(m, n) \ge \frac{\mu_{\min} k_{\text{tot}}^2}{k_{\text{tot}} + a} - b$ where $a := \frac{1}{2 r_1}$ and $b := \frac{B_{\theta,+}^2}{r_1}$.
2. For $r_1 = 1$ and all $k_0 \ge K_N > 0$ with $\gamma_t := \frac{K_N}{K_N + 1/2} - \frac{B_{\theta,+}^2}{\mu_{\min} K_N} > 0$:
   $$\frac{d(m, n)}{1 + k_0} \ge \gamma_t \mu_{\min}\frac{K_N}{1 + K_N} =: c_{\text{tail}}, \qquad \frac{|w_\pm|}{d(m, n)} \le \frac{1}{\gamma_t \sqrt{\mu_{\min}}}.$$
3. In `cert_3d_stellarator_mpfr.c`, if $q(K_{\text{cut}}) := \mu_{\min} K_{\text{cut}}^2 - (\mu_{\min}(1+a) + 2b) K_{\text{cut}} - (\mu_{\min} + 2b) a \ge 0$ and $K_{\text{cut}} \ge \frac{\mu_{\min}(1+a) + 2b}{2\mu_{\min}}$, then $d(m, n)/(1 + k_{\text{tot}}) \ge \frac{1}{2}\mu_{\min}$ for **every** mode with $k_{\text{tot}} \ge K_{\text{cut}}$ (including pure-poloidal modes $(m, 0)$ with $|m|/r_1 \ge K_{\text{cut}}$); the explicit pure-poloidal loop $1 \le |m| \le \lceil K_{\text{cut}} r_1 \rceil + 1$ plus the Bessel sweep over $n \ge 1$ covers 100% of $\mathbb{Z}^2 \setminus \{(0,0)\}$.

**Proof.** Set $Q := w_+^2 + w_-^2 = k_{\text{tot}}^2 u^\top M u \ge \mu_{\min} k_{\text{tot}}^2$ where $u = (m/(r_1 k_{\text{tot}}), k_n/k_{\text{tot}}) \in S^1$. By Lemmas 3.1–3.3, $\lambda_+^{\text{DN}} < k_{\text{tot}} + a$ and $\lambda_-^{\text{DN}} \le k_{\text{tot}} < k_{\text{tot}} + a$, so $d(m,n) \ge \frac{Q}{k_{\text{tot}} + a} - b \ge \frac{\mu_{\min} k_{\text{tot}}^2}{k_{\text{tot}} + a} - b$, proving (1). For (2) ($r_1 = 1$, $k_0 \ge K_N$), factoring $Q/k_0$ gives
$$d(m,n) \ge \frac{Q}{k_0}\left(\frac{k_0}{k_0 + 1/2} - \frac{k_0 B_{\theta,+}^2}{Q}\right) \ge \frac{Q}{k_0}\left(\frac{k_0}{k_0 + 1/2} - \frac{B_{\theta,+}^2}{\mu_{\min} k_0}\right) \ge \gamma_t \frac{Q}{k_0},$$
since both terms in parentheses increase strictly in $k_0 > 0$. Using $Q \ge \mu_{\min} k_0^2$ and $k_0/(1+k_0) \ge K_N/(1+K_N)$ yields $d(m,n)/(1+k_0) \ge c_{\text{tail}}$, while $|w_\pm| \le \sqrt{Q}$ gives $|w_\pm|/d(m,n) \le k_0/(\gamma_t \sqrt{Q}) \le 1/(\gamma_t\sqrt{\mu_{\min}})$. For (3), rearranging $\frac{\mu_{\min} k^2}{k + a} - b \ge \frac{1}{2}\mu_{\min}(1+k)$ is equivalent to $q(k) \ge 0$, which holds for all $k \ge K_{\text{cut}}$ whenever $q(K_{\text{cut}}) \ge 0$ and $K_{\text{cut}}$ lies at or to the right of the parabola's vertex. $\square$

---

## 4. Whole-Annulus and Outer-Half Harmonic-Extension Derivative Lemmas (`M1` Variant C)

### Lemma 4.0 (Whole-Annulus Harmonic-Extension Derivative Bounds on $A_+$ and $A_-$)

Let $S = \ln 2$, $R_{\text{eff}} \le 2$ (so $k_0 = \sqrt{m^2 + k_n^2} \ge 1/2$ and $\omega = 1 + k_0 \ge 3/2$), and $V(s) = m^2 + k_n^2 e^{2s}$.

1. **Outer annulus $A_+ = [0, S]$:** Let $E_+ \in C^2([0, S])$ solve $E_+'' = V E_+$, $E_+(0) = 1$, $E_+(S) = 0$. Then $\sup_{s \in [0, S]} |E_+'(s)| = -E_+'(0)$, and:
   - For every $k_0 > 1$,
     $$-E_+'(0) \le k_0 \coth(k_0 S) + \frac{k_0}{2(k_0 - 1)}, \qquad \frac{\sup_{[0, S]} |E_+'|}{\omega} \le \coth(k_0 S) + \frac{k_0}{2(k_0 - 1)(1 + k_0)}.$$
   - For every $k_0 \ge 1/2$, $-E_+'(0) \le 2 k_0 \coth(2 k_0 S)$, and across all $k_0 \ge 1/2$,
     $$\frac{\sup_{s \in [0, S]} |E_+'(s)|}{\omega} \le \frac{68}{45} < \frac{18}{11}.$$
   This justifies `c_ea_12_p` in `mpfr/tiers12_iv.h`, `vhs12 = 18/11` in `mpfr/ball_l2_iv.h`, and `c_ea_hs_12` in `exact_rational/cert_3d_stellarator_piola32.py`.
2. **Inner annulus $A_- = [-S, 0]$:** Let $E_- \in C^2([-S, 0])$ solve $E_-'' = V E_-$, $E_-(0) = 1$, $E_-(-S) = 0$. Then for every $k_0 \ge 1/2$,
   $$\sup_{s \in [-S, 0]} |E_-'(s)| = E_-'(0) \le k_0 \coth(k_0 S) \le 1 + k_0 = \omega,$$
   justifying `vhs12 = 1` on $A_-$.

**Proof.**
1. By Lemma 4.1(1) below, $E_+ \ge 0$, $E_+'' = V E_+ \ge 0$, and $E_+'(s) \le E_+'(S) \le 0$, so $|E_+'| = -E_+'$ attains its maximum at $s = 0$. Let $F(s) := \frac{\sinh(k_0(S - s))}{\sinh(k_0 S)}$, solving $F'' = k_0^2 F$ with $F(0) = 1, F(S) = 0$, and set $w := E_+ - F$. Then $w(0) = w(S) = 0$ and $w'' - k_0^2 w = (V(s) - k_0^2) E_+(s) \ge 0$, so $w \le 0$ on $[0, S]$ by the maximum principle, giving $0 \le E_+(s) \le F(s) = e^{-k_0 s}\frac{1 - e^{-2k_0(S-s)}}{1 - e^{-2k_0 S}} \le e^{-k_0 s}$. Multiplying $w'' - k_0^2 w = (V - k_0^2) E_+$ by $F$ and integrating by parts over $[0, S]$ yields
   $$\int_0^S F(t)(V(t) - k_0^2)E_+(t)\,dt = \bigl[F w' - F' w\bigr]_0^S = -w'(0),$$
   since $F(S) = w(0) = w(S) = 0$ and $F(0) = 1$. Using $V(t) - k_0^2 = k_n^2(e^{2t} - 1) \le k_0^2(e^{2t} - 1)$ and $0 \le E_+ \le F \le e^{-k_0 t}$, for $k_0 > 1$,
   $$-E_+'(0) = -F'(0) - w'(0) \le k_0 \coth(k_0 S) + k_0^2 \int_0^\infty \bigl(e^{-2(k_0 - 1)t} - e^{-2k_0 t}\bigr)\,dt = k_0\coth(k_0 S) + \frac{k_0}{2(k_0 - 1)}.$$
   Dividing by $\omega = 1 + k_0$ and using $k_0/(1 + k_0) < 1$ gives the stated `c_ea_12_p` bound. For the upper-potential comparison, $G(s) := \frac{\sinh(2 k_0(S - s))}{\sinh(2 k_0 S)}$ satisfies $G'' = 4 k_0^2 G \ge V G$, so $(G - E_+)'' - 4 k_0^2(G - E_+) = (4 k_0^2 - V) E_+ \ge 0$ with zero endpoints, whence $G \le E_+$ and $-E_+'(0) \le -G'(0) = 2 k_0 \coth(2 k_0 S)$. Using $\coth(2\ln 2) = 17/15$, monotonicity of $u\coth u$ (increasing) and $\coth u$ (decreasing):
   - on $[1/2, 1]$, $\frac{2k_0\coth(2k_0\ln 2)}{1 + k_0} \le \frac{2\coth(2\ln 2)}{3/2} = \frac{68}{45}$;
   - on $[1, 2]$, $\frac{2k_0}{1 + k_0}\coth(2k_0\ln 2) \le \frac{4}{3}\cdot\frac{17}{15} = \frac{68}{45}$;
   - on $[2, \infty)$, $\coth(k_0\ln 2) + \frac{k_0}{2(k_0^2 - 1)} \le \frac{17}{15} + \frac{1}{3} = \frac{22}{15} < \frac{68}{45} < \frac{18}{11}$.
2. On $A_- = [-S, 0]$, $V(s) \le k_0^2$. Maximum principle gives $E_- \ge 0$, $E_-'' \ge 0$, $E_-'(-S) \ge 0$, so $\sup_{[-S,0]} |E_-'| = E_-'(0)$. Comparing with $G_-(s) := \frac{\sinh(k_0(s + S))}{\sinh(k_0 S)}$ gives $(G_- - E_-)'' - k_0^2(G_- - E_-) = (k_0^2 - V) E_- \ge 0$ with zero endpoints, hence $G_- \le E_-$ and $E_-'(0) \le G_-'(0) = k_0 \coth(k_0 \ln 2) = k_0 + \frac{2 k_0}{4^{k_0} - 1} \le k_0 + 1 = \omega$ for all $k_0 \ge 1/2$, because $f(k) = 4^k - 1 - 2k$ satisfies $f(1/2) = 0$, $f'(1/2) = 4\ln 2 - 2 > 0$, and $f''(k) = 4^k (\ln 4)^2 > 0$. $\square$

### Lemma 4.1 (Outer-Half Value and Derivative Bounds on $A_+ = [0, S]$)

Let $S > 0$, $(m, n) \in \mathbb{Z}^2 \setminus \{(0,0)\}$, $k_n = n / R_{\text{eff}}$, $k_0 = \sqrt{m^2 + k_n^2} > 0$, $\omega = 1 + k_0$, $\mu := e^S k_0$, and $V(s) := m^2 + k_n^2 e^{2s}$ on $[0, S]$. Let $E \in C^2([0, S])$ solve
$$E''(s) = V(s) E(s), \qquad E(0) = 1, \quad E(S) = 0.$$
Then:
1. $E(s) \ge 0$ and $E'(s) \le 0$ for all $s \in [0, S]$, and $\sup_{s \in [S/2, S]} |E'(s)| = -E'(S/2)$;
2. For all $s \in [S/2, S]$, $E(s) \le \frac{1}{2\cosh(k_0 S/2)} < e^{-k_0 S/2}$;
3. $\sup_{s \in [S/2, S]} |E'(s)| \le \frac{\mu \coth(\mu S/2)}{2\cosh(k_0 S/2)}$;
4. For intervals $k_0 \in [k_{\text{lo}}, k_{\text{hi}}]$, $S \in [S_{\text{lo}}, S_{\text{hi}}]$ with $t_{\text{hi}} \ge e^{S_{\text{hi}}} k_{\text{hi}}$, the expression in `mpfr/tiers12_iv.h` (`vhs0_out`),
   $$\min\!\left(\texttt{vhs0},\; \frac{t_{\text{hi}}\coth(t_{\text{hi}} S_{\text{lo}}/2)}{2\cosh(k_{\text{lo}} S_{\text{lo}}/2)(1 + k_{\text{lo}})^{3/2}}\right),$$
   is a valid outward-rounded upper bound on $\sup_{s \in [S/2, S]} |E'(s)| / \omega^{3/2}$;
5. For any fixed $S > 0$, $B(k_0) := \frac{e^S k_0 \coth(e^S k_0 S/2)}{2\cosh(k_0 S/2)(1 + k_0)^{3/2}}$ is strictly decreasing in $k_0$ on $[2, \infty)$, so evaluating at $K_N = 10$ bounds the entire Tier 1 infinite tail $k_0 \ge 10$.

**Proof.** On $[0, S]$, $1 \le e^{2s} \le e^{2S}$ implies $0 < k_0^2 = V(0) \le V(s) \le e^{2S}(m^2 + k_n^2) = \mu^2$.

1. *Signs and monotonicity:* If $\min_{[0,S]} E < 0$, the minimum would occur at an interior point $s_* \in (0, S)$ with $E(s_*) < 0$ and $E''(s_*) \ge 0$, contradicting $E''(s_*) = V(s_*)E(s_*) < 0$. Hence $E \ge 0$ on $[0, S]$. Consequently $E'' = V E \ge 0$, so $E'$ is nondecreasing. Since $E(s) \ge 0 = E(S)$ for $s < S$, we have $E'(S) \le 0$, hence $E'(s) \le E'(S) \le 0$ for all $s \in [0, S]$. Thus $E$ and $|E'| = -E'$ are nonincreasing on $[0, S]$, so $\sup_{[S/2, S]} |E'| = -E'(S/2)$.
2. *Outer-half value bound:* Define $F(s) := \frac{\sinh(k_0(S - s))}{\sinh(k_0 S)}$, solving $F'' = k_0^2 F$ with $F(0) = 1, F(S) = 0$. Setting $w := E - F$, we have $w(0) = w(S) = 0$ and $w'' - k_0^2 w = (V(s) - k_0^2)E(s) \ge 0$. By the interior-maximum principle, $w \le 0$, i.e., $E(s) \le F(s)$ on $[0, S]$. Because $E$ is nonincreasing, for all $s \in [S/2, S]$,
   $$E(s) \le E(S/2) \le F(S/2) = \frac{\sinh(k_0 S/2)}{\sinh(k_0 S)} = \frac{1}{2\cosh(k_0 S/2)} = \frac{1}{e^{k_0 S/2} + e^{-k_0 S/2}} < e^{-k_0 S/2}.$$
3. *Outer-half derivative bound:* On $[S/2, S]$, define $G(s) := E(S/2)\frac{\sinh(\mu(S - s))}{\sinh(\mu S/2)} \ge 0$, solving $G'' = \mu^2 G$ with $G(S/2) = E(S/2)$ and $G(S) = 0$. Set $z := G - E$; then $z(S/2) = z(S) = 0$ and $z'' - \mu^2 z = (\mu^2 - V(s))E(s) \ge 0$ on $[S/2, S]$. By the maximum principle, $z \le 0$ on $[S/2, S]$, so $G(s) \le E(s)$ for $s \in [S/2, S]$ with equality at $s = S/2$. Taking right-hand difference quotients at $s = S/2$ gives $G'(S/2) \le E'(S/2) \le 0$. Combining with (1) and (2):
   $$\sup_{s \in [S/2, S]} |E'(s)| = -E'(S/2) \le -G'(S/2) = E(S/2)\,\mu\coth(\mu S/2) \le \frac{\mu\coth(\mu S/2)}{2\cosh(k_0 S/2)}.$$
4. *Interval monotonicity and rounding:* Write $h(t, S) := t\coth(t S/2) = \frac{2}{S}(u\coth u)$ with $u = t S/2 > 0$. Since $\frac{d}{du}(u\coth u) = \frac{\sinh(2u) - 2u}{2\sinh^2 u} > 0$ for all $u > 0$, $h$ is strictly increasing in $t > 0$ and strictly decreasing in $S > 0$. Meanwhile $2\cosh(k_0 S/2)$ and $(1 + k_0)^{3/2}$ are strictly increasing in $(k_0, S)$. Evaluating the numerator at $(t_{\text{hi}}, S_{\text{lo}})$ with `MPFR_RNDU` (inner argument `MPFR_RNDD`) and the denominator at $(k_{\text{lo}}, S_{\text{lo}})$ with `MPFR_RNDD`, dividing with `MPFR_RNDU`, and taking $\min(\cdot, \texttt{vhs0})$ is therefore strictly outward-rounded.
5. *Monotonicity on $[2, \infty)$:* Factor
   $$B(k_0) = \frac{e^S}{2}\cdot \underbrace{\frac{k_0}{(1 + k_0)^{3/2}}}_{f_1(k_0)} \cdot \underbrace{\coth\!\left(\frac{e^S S}{2} k_0\right)}_{f_2(k_0)} \cdot \underbrace{\frac{1}{\cosh(k_0 S/2)}}_{f_3(k_0)}.$$
   On $[2, \infty)$, all three factors are positive, $f_2$ and $f_3$ are strictly decreasing, and $f_1'(k_0) = \frac{2 - k_0}{2(1 + k_0)^{5/2}} \le 0$. Hence $B'(k_0) < 0$ for all $k_0 \ge 2$. $\square$

---

## 5. Opposite-Face Extensions, Bochner Regularity, and Core-Face Traces (`C2`, `M3`)

### Lemma 5.1 (Wall & Core Opposite-Face Extension Bounds and Duhamel Attenuation)

Let $R_{\text{eff}} \le 2$ (so $k_0 \ge 1/2$, $\omega = 1 + k_0 \ge 3/2$, and $\mu := \sqrt{m^2 + k_n^2/4} \ge k_0/2 \ge 1/4$ on $A_- = [-S, 0]$).
1. **Wall opposite-face bound on $A_+ = [0, S]$:** For $E_+'' = V E_+$, $E_+(0) = 1$, $E_+(S) = 0$:
   $$\frac{|E_+'(S)|}{\omega} \le \frac{k_0}{\omega\sinh(k_0 S)} \le \frac{1}{3\sinh(S/2)}.$$
2. **Core opposite-face bound on $A_- = [-S, 0]$ (`C2`):** For $E_-'' = V E_-$, $E_-(0) = 1$, $E_-(-S) = 0$:
   $$\frac{|E_-'(-S)|}{\omega} \le \frac{\mu}{\omega\sinh(\mu S)} \le \frac{1}{6\sinh(S/4)} \approx 0.957000.$$
   *(Counterexample showing why the $A_+$ constant fails on $A_-$:* at mode $(0, 1)$, $k_0 = 1/2$, $\mu = 1/4$, $S = \ln 2$, the exact Bessel Wronskian gives $|E_-'(-S)|/\omega = \frac{2/3}{I_0(1/2)K_0(1/4) - K_0(1/2)I_0(1/4)} \approx 0.951773 > \frac{1}{3\sinh(S/2)} \approx 0.942809$.)
3. **Homogeneous Duhamel attenuation:**
   - On $A_+ = [0, S]$ with $u'' = V u$, $u'(S) = 0$: $|u(S)| / |u(0)| \le 1/\cosh(k_0 S)$ (`dec_wall`).
   - On $A_- = [-S, 0]$ with $u'' = V u$, $u(-S) = 0$ (or $u'(-S) = \lambda_{\text{core}} u(-S)$ with $\lambda_{\text{core}} \ge 0$): $|u'(-S)| / |u'(0)| \le 1/\cosh(\mu S)$ (`dec_core`).

**Proof.** (1) From Lemma 4.1(2), $0 \le E_+(s) \le F_+(s) := \frac{\sinh(k_0(S - s))}{\sinh(k_0 S)}$ on $[0, S]$ with equality at $s = S$, so $|E_+'(S)| = -E_+'(S) \le -F_+'(S) = \frac{k_0}{\sinh(k_0 S)}$. Both $t/\sinh(t S)$ and $1/(1+k_0)$ decrease strictly on $(0, \infty)$; evaluating at $k_0 = 1/2$ gives $\frac{1/2}{(3/2)\sinh(S/2)} = \frac{1}{3\sinh(S/2)}$.
(2) On $[-S, 0]$, $V(s) \ge \mu^2$. Comparing $E_-$ with $F_-(s) := \frac{\sinh(\mu(s + S))}{\sinh(\mu S)}$ gives $(E_- - F_-)'' - \mu^2(E_- - F_-) = (V - \mu^2)E_- \ge 0$ with zero endpoints, so $0 \le E_- \le F_-$ and $0 \le E_-'(-S) \le F_-'(-S) = \frac{\mu}{\sinh(\mu S)}$. Evaluating at $\mu = 1/4, \omega = 3/2$ gives $\frac{1}{6\sinh(S/4)}$.
(3) For $u'' = V u \ge k_0^2 u$ on $[0, S]$ with $u(S) = 1, u'(S) = 0$, $w := u - \cosh(k_0(S - s))$ satisfies $w(S) = w'(S) = 0$ and $w'' - k_0^2 w = (V - k_0^2)u \ge 0$, so $w(s) \ge 0$ on $[0, S]$ and $u(0) \ge \cosh(k_0 S)$, proving $|u(S)|/|u(0)| \le 1/\cosh(k_0 S)$. Similarly, on $[-S, 0]$, normalizing $u'(-S) = 1, u(-S) \ge 0$, we have $u'' = V u \ge \mu^2 u$; integrating $u' - \cosh(\mu(s+S))$ forward from $-S$ yields $u'(0) \ge \cosh(\mu S)$ (and $u'(s) \ge \cosh(\mu(s+S)) > 0$), giving $|u'(-S)|/|u'(0)| \le 1/\cosh(\mu S)$. $\square$

### Lemma 5.2 (All 8 Bochner $H^2_s$ Regularity and Trace Constants in `ode_bessel_iv.h`)

Let $I_\pm$ be $[0, S]$ or $[-S, 0]$, $V(s) = m^2 + k_n^2 e^{2s}$ with $\mu := \inf_{I_\pm} \sqrt{V(s)}$ ($\mu = k_0$ on $A_+$; $\mu = \sqrt{m^2 + k_n^2/4}$ on $A_-$). Integrating $(-u'' + V u)^2 = (u'')^2 + V^2 u^2 - 2 V u u''$ by parts on $[a, b] = I_\pm$ gives the fundamental Bochner identity:
$$\int_a^b (-u'' + V u)^2\,ds = \|u\|_{H^2_s}^2 + 2\int_a^b V'(s) u(s) u'(s)\,ds - \bigl[2 V u u'\bigr]_a^b.$$
Because $0 \le V'(s) \le 2 V(s)$ and $-[2 V u u']_a^b \ge 0$ under homogeneous boundary conditions ($u(0) = 0$, with $u'(S) = 0$ on $A_+$ and $u'(-S) = \lambda_{\text{core}} u(-S) \ge 0$ on $A_-$):
- **Regime 1 ($\mu > \sqrt{2}$):** Young's inequality gives $2 V' |u|\,|u'| \le 2\sqrt{2}\, V^{3/2}|u|\cdot\frac{\sqrt{2 V}|u'|}{\sqrt{2}} \le \frac{\sqrt{2}}{\mu}\bigl(V^2 u^2 + 2 V(u')^2\bigr)$, yielding $(1 - \sqrt{2}/\mu)\|u\|_{H^2_s}^2 \le \|f\|_{L^2}^2$.
- **Regime 2 (all $\mu > 0$, $\tau = 1/2$):** Testing $-u'' + V u = f$ against $u$ gives $\|u'\|_{L^2}^2 + \mu^2\|u\|_{L^2}^2 \le \|f\|_{L^2}\|u\|_{L^2}$, so completing the square gives $\|u'\|_{L^2}^2 \le \|f\|_{L^2}\|u\|_{L^2} - \mu^2\|u\|_{L^2}^2 \le \frac{\|f\|_{L^2}^2}{4\mu^2}$. Applying Young's inequality $2 |V' u u'| \le 4 V |u|\,|u'| \le \frac{1}{2} V^2 u^2 + 8 (u')^2$ in the Bochner identity gives $\frac{1}{2}\|u\|_{H^2_s}^2 \le \|f\|_{L^2}^2 + 8\|u'\|_{L^2}^2 \le (1 + 2/\mu^2)\|f\|_{L^2}^2$.
Combining both regimes yields `C_bf` $= \min\bigl(\sqrt{2(1+2/\mu^2)},\; (1 - \sqrt{2}/\mu)^{-1/2}\bigr)$ (`ode_bessel_iv.h:339-349`).

For homogeneous PDE $-u'' + V u = 0$ with unit boundary flux, multiplying by $u$ and integrating by parts gives the $H^1_V$ energy $\int_{I_\pm} ((u')^2 + V u^2)\,ds$, which controls the boundary-to-bulk constants `C_bF_int` and `C_bF_opp` via the exact Bochner identity above (with Lemmas 3.2(3) and 3.3(3) on $A_-$ at $s = 0$, and constant-potential comparison with $\coth(k_0 S)$ / $\coth(\mu S)$ on $A_+$ and at opposite faces — matching `ode_bessel_iv.h:353-426`).

For pointwise and trace bounds on $I_\pm$, the 1D averaged Fundamental Theorem of Calculus states that for any $f \in H^1([a, b])$ ($b - a = S$) and any $s_0 \in [a, b]$,
$$f(s_0)^2 \le \frac{1}{S}\int_a^b f(s)^2\,ds + 2\int_a^b |f(s)|\,|f'(s)|\,ds.$$
Applying this with $f = u'$ (weighted by $V \ge \mu^2$ via Young's inequality $2|u'||u''| \le \frac{1}{\sqrt{2}\mu}((u'')^2 + 2\mu^2 (u')^2)$) and $f = u$ (weighted by $V^2$ and $2 V (u')^2$), plus the exponential weight $e^{2s}$ at $s = 0$ on $A_-$ (yielding the exact rational factors $4/3$, $24/7$, $8/7$ via $\int_{-S}^0 e^{2s}\,ds = 3/4$ and $\int_{-S}^0 e^{4s}\,ds = 7/8$), yields all five trace constants `C_tr0_us`, `C_tr0_ut`, `C_tr0_up`, `C_us_inf_0`, and `C_ut_inf_0` (`ode_bessel_iv.h:374-457`). In particular, for `C_ut_inf_0`, when $m = 0$ we have $m u \equiv 0$, and when $|m| \ge 1$ we have $m^2 \le V(s)$ and $V(s) \ge \max(1, \mu)^2 =: \mu_{m1}^2$ everywhere on $I_\pm$, giving
$$\sup_{s \in I_\pm} |m u(s)| \le \sqrt{\frac{1}{\mu_{m1}}\left(\frac{1}{\sqrt{2}} + \frac{1}{S\mu_{m1}}\right)}\,\|u\|_{H^2_s}.$$

### Lemma 5.3 ($A_-$ Core-Face Trace Bounds at $s = -S$, `M3`)

On $A_- = [-S, 0]$ ($S = \ln 2$, $R_{\text{eff}} \le 2$), let $u \in H^2([-S, 0])$ for mode $(m, n) \neq (0, 0)$ with $\mu = \sqrt{m^2 + k_n^2/4} \ge \max(k_0/2, 1/4)$. Then:
1. **Normal derivative trace ($u_s$ factor-2 bound):**
   $$\sqrt{\omega}\,|u'(-S)| \le 2\, C_{\text{tr0}, u_s}(A_-)\, \|u\|_{H^2_s}.$$
2. **Poloidal trace ($m u$, global `bg->C_tr0_ut` at $s = -S$):**
   $$\sqrt{\omega}\,|m u(-S)| \le \sqrt{\frac{3}{S} + \frac{3}{\sqrt{2}}}\,\|u\|_{H^2_s} \approx 2.5396\,\|u\|_{H^2_s} \le C_{\text{tr0}, u_t}^{\text{glob}}(A_-)\,\|u\|_{H^2_s} \approx 6.6005\,\|u\|_{H^2_s}.$$
3. **Toroidal trace ($k_n u$, `tier3_exact_iv.h:666-686`):**
   $$\sqrt{\omega}\,|k_n u(-S)| \le 2\sqrt{(1 + 2\mu)\left(\frac{1}{S\mu^2} + \frac{1}{\sqrt{2}\,\mu}\right)}\,\|u\|_{H^2_s} \le 2\sqrt{\frac{3}{2}\left(\frac{16}{S} + 2\sqrt{2}\right)}\,\|u\|_{H^2_s} \approx 12.468733\,\|u\|_{H^2_s}.$$

**Proof.**
1. By the 1D averaged FTC for $u'$ on $[-S, 0]$ and $V(s) \ge \mu^2$,
   $$u'(-S)^2 \le \frac{1}{S}\int_{-S}^0 (u')^2 + 2\int_{-S}^0 |u'||u''| \le \left(\frac{1}{2 S \mu^2} + \frac{1}{\sqrt{2}\,\mu}\right)\int_{-S}^0 \bigl((u'')^2 + 2\mu^2 (u')^2\bigr) \le \left(\frac{1}{2 S \mu^2} + \frac{1}{\sqrt{2}\,\mu}\right)\|u\|_{H^2_s}^2.$$
   Using $\mu \ge k_0/2$, we get $\frac{1}{2 S \mu^2} + \frac{1}{\sqrt{2}\,\mu} \le \frac{1}{k_0}\left(\frac{2}{S k_0} + \sqrt{2}\right)$. Comparing term by term against $4\, C_{\text{tr0},u_s}(A_-)^2 / \omega = \frac{4}{k_0}\left(\frac{4}{3\sqrt{2}} + \frac{4}{3 k_0}\right)$: since $2/S = 2/\ln 2 \approx 2.8854 < 16/3 \approx 5.3333$ and $\sqrt{2} \approx 1.4142 < 16/(3\sqrt{2}) \approx 3.7712$, multiplying by $\omega$ gives $\omega\, u'(-S)^2 \le 4\, C_{\text{tr0}, u_s}(A_-)^2 \|u\|_{H^2_s}^2$ (valid both per-mode and globally).
2. If $m = 0$, $m u(-S) = 0$ trivially. If $|m| \ge 1$, then $\mu = \sqrt{m^2 + k_n^2/4} \ge 1$ and $m^2 \le \mu^2 \le V(s)$ everywhere on $[-S, 0]$. Using $m^2 u^2 \le \frac{1}{\mu^2} V^2 u^2$ and $2 m^2 |u||u'| = \frac{\sqrt{2}\,m^2}{V^{3/2}}(V|u|)(\sqrt{2 V}|u'|) \le \frac{1}{\sqrt{2}\,\mu}(V^2 u^2 + 2 V (u')^2)$, the 1D averaged FTC yields
   $$m^2 u(-S)^2 \le \left(\frac{1}{S\mu^2} + \frac{1}{\sqrt{2}\,\mu}\right)\|u\|_{H^2_s}^2.$$
   Multiplying by $\omega = 1 + k_0 \le 1 + 2\mu$ gives
   $$\omega m^2 u(-S)^2 \le \left(\frac{1}{S\mu^2} + \left(\frac{2}{S} + \frac{1}{\sqrt{2}}\right)\frac{1}{\mu} + \sqrt{2}\right)\|u\|_{H^2_s}^2,$$
   which is strictly decreasing in $\mu > 0$. Evaluating at $\mu = 1$ ($S = \ln 2$) yields $\sqrt{3/S + 3/\sqrt{2}} \approx 2.5396$, strictly below the global constant $C_{\text{tr0}, u_t}^{\text{glob}}(A_-) = \sqrt{3(96/7 + 4\sqrt{2}/7)} \approx 6.6005$ evaluated at $(k_0, \mu) = (1/2, 1/4)$ in `tier3_exact_iv.h:670`.
3. For $k_n u(-S)$: by 1D FTC on $[-S, 0]$ with $V(s) \ge \mu^2$,
   $$u(-S)^2 \le \frac{1}{S\mu^4}\int_{-S}^0 V^2 u^2 + \frac{1}{\sqrt{2}\,\mu^3}\int_{-S}^0 \bigl(V^2 u^2 + 2 V (u')^2\bigr) \le \left(\frac{1}{S\mu^4} + \frac{1}{\sqrt{2}\,\mu^3}\right)\|u\|_{H^2_s}^2.$$
   Since $k_n^2 \le 4\mu^2$ and $\omega = 1 + k_0 \le 1 + 2\mu$, multiplying by $\omega k_n^2$ gives
   $$\omega k_n^2 u(-S)^2 \le 4(1 + 2\mu)\left(\frac{1}{S\mu^2} + \frac{1}{\sqrt{2}\,\mu}\right)\|u\|_{H^2_s}^2 = 4\left(\frac{1}{S\mu^2} + \left(\frac{2}{S} + \frac{1}{\sqrt{2}}\right)\frac{1}{\mu} + \sqrt{2}\right)\|u\|_{H^2_s}^2,$$
   which is manifestly strictly decreasing in $\mu > 0$. Evaluating at $\mu = 1/4$ gives the outward-rounded constant in `tier3_exact_iv.h:675-685`. $\square$

---

## 6. Linearized Contraction Decomposition, `dev_psi`, and Cancellation-Free Positive Remainders (`C1`, `D1`)

### Lemma 6.1 (Exact Four-Channel Trace-Deviation Bound `dev_psi`, `C1` / R1)

At the witness $(\tilde{\eta}, u(\tilde{\eta}))$, write the exact linearized potential response in direction $v$ ($\|v\|_E = 1$) as $u'(\tilde{\eta})[v] = \phi^{\text{lin}}[v] + \psi[v]$, where $\phi^{\text{lin}}[v]$ solves the flat ($\eta = 0, \kappa_{\text{tor}} = 0$) linearized BVP and $\psi[v]$ is the nonlinear potential perturbation bounded via the Neumann series $(1 - q_{\text{glob}})^{-1}$ in `tiers12_iv.h`. Writing $F = N / D$ ($N = G_1 + G_2 + G_3$, $D(0) = 1$, $B_{\theta,-} = 0$, $B_{z,+} = B_{z,-} = c$), the total linearized defect is
$$D(F(\tilde{\eta}))[v] - D_0 v = \frac{1}{D(\tilde{\eta})}\Bigl([d_\eta N(\tilde{\eta}) - d_\eta N(0)][v] + [d_u N(\tilde{\eta}) - d_u N(0)][\phi^{\text{lin}}] + d_u N(0)[\psi] + [d_u N(\tilde{\eta}) - d_u N(0)][\psi] - F(\tilde{\eta}) D'(\tilde{\eta})[v]\Bigr) + \left(\frac{1}{D(\tilde{\eta})} - 1\right) D_0 v.$$
The fourth numerator term $[d_u N(\tilde{\eta}, u) - d_u N(0, 0)][\psi]$ equals identically:
$$[d_u N(\tilde{\eta}, u) - d_u N(0,0)][\psi] = C_{\theta}^+\,\psi_\theta^+ + C_{\phi}^+\,\frac{\psi_\phi^+}{R_{\text{eff}}} - C_{\theta}^-\,\psi_\theta^- - C_{\phi}^-\,\frac{\psi_\phi^-}{R_{\text{eff}}},$$
where (with $\rho_0 = 1 + \kappa_{\text{tor}} e^{\tilde{\eta}}\cos\theta$, $\tau_\pm = \partial_\theta u_\pm|_{s=0}$, $p_\pm = R_{\text{eff}}^{-1}\partial_\phi u_\pm|_{s=0}$, $W_+ = \frac{\tilde{\eta}_\phi}{R_{\text{eff}}}(I + \tau_+) - \tilde{\eta}_\theta(c + p_+)$, and $W_- = \frac{\tilde{\eta}_\phi}{R_{\text{eff}}}\tau_- - \tilde{\eta}_\theta(c + p_-)$):
$$\begin{aligned}
C_\theta^+ &= I\bigl(e^{-2\tilde{\eta}} - 1\bigr) + e^{-2\tilde{\eta}}\tau_+ + \frac{W_+}{\rho_0^2}\frac{\tilde{\eta}_\phi}{R_{\text{eff}}}, &
C_\phi^+ &= c\bigl(\rho_0^{-2} - 1\bigr) + \frac{p_+}{\rho_0^2} - \frac{W_+}{\rho_0^2}\tilde{\eta}_\theta, \\
C_\theta^- &= e^{-2\tilde{\eta}}\tau_- + \frac{W_-}{\rho_0^2}\frac{\tilde{\eta}_\phi}{R_{\text{eff}}}, &
C_\phi^- &= c\bigl(\rho_0^{-2} - 1\bigr) + \frac{p_-}{\rho_0^2} - \frac{W_-}{\rho_0^2}\tilde{\eta}_\theta.
\end{aligned}$$
In the untamed surface Banach algebra $\ell^1_{1/2}$:
1. Setting $g := \kappa_{\text{tor}} e^{\tilde{\eta}}\cos\theta$, we have $\|g\|_{1/2} \le \kappa_{\text{tor}}^{\text{hi}} e^{\|\tilde{\eta}\|_{1/2}}\sqrt{2} =: r_f$ (since $\|\cos\theta\|_{1/2} = \sqrt{1 + 1} = \sqrt{2}$). Whenever $r_f < 1$, the convergent Neumann expansion $\rho_0^{-2} = (1 + g)^{-2} = \sum_{j=0}^\infty (j + 1)(-g)^j$ gives
   $$\|\rho_0^{-2}\|_{1/2} \le (1 - r_f)^{-2}, \qquad \|\rho_0^{-2} - 1\|_{1/2} \le (1 - r_f)^{-2} - 1.$$
2. Including the exact witness PDE residuals $\|\tau_\pm - \tilde{\tau}_\pm\|_{1/2} \le C_{\text{tr0},u_t}^{\text{glob}} \mathrm{rem}_{B_0,\pm}$ and $\|p_\pm - \tilde{p}_\pm\|_{1/2} \le C_{\text{tr0},u_p}^{\text{glob}} \mathrm{rem}_{B_0,\pm}$ inside $\|C_\theta^\pm\|_{1/2}, \|C_\phi^\pm\|_{1/2}$, splitting $\psi = \psi_{\text{out}} + \psi_{\text{glob}} + \psi_{\text{tail}}$ with outer traces on $\psi_{\text{out}}$ and global traces on $\psi_{\text{glob}} + \psi_{\text{tail}}$, and multiplying the resulting sum `dev_psi` by `invD` $= (1 - S_{\text{surf}})^{-1} \ge \|D(\tilde{\eta})^{-1}\|_{1/2}$ rigorously bounds $\|D(\tilde{\eta})^{-1}[d_u N(\tilde{\eta}, u) - d_u N(0,0)][\psi]\|_{1/2}$ (`tiers12_iv.h:1404-1466`). $\square$

### Lemma 6.2 (3-Tier Exhaustive Contraction on $\mathbb{Z}^2 \setminus \{(0,0)\}$ and Cancellation-Free Positive Remainders, `D1`)

1. **Exhaustive coverage:** For $R_{\text{eff}} = 2$, the lattice $\mathbb{Z}^2 \setminus \{(0,0)\}$ (modulo canonical sign symmetry $\cos(-m\theta-n\phi) = \cos(m\theta+n\phi)$) partitions cleanly into:
   - **Tier 1 (infinite tail $k_0 \ge K_N = 10$):** Every ingredient of `eval_analytic_contraction_bound` (`C_inv_tail`, `C_wp_tail`, `C_wm_tail`, all 8 Bochner constants at $k_0 \ge 10$ and $K_{\text{out}} = 27/4$ for single-beat witness modes $k_b \le 13/4$, `c_0`, `c_d1`, `c_ea_12_p`, `c_hs0`, `dec_half_E`, `vhs0_out` by Lemma 4.1(5), `dec_wall`, `dec_core`, `v_opp_p`, `v_opp_m`, and tamed weights $w_{\text{tame}}(\cdot; K_N)$) is nonincreasing in $k_0$ on $[10, \infty)$, so evaluating at $K_N = 10$ covers every mode with $k_0 \ge 10$ (including the 6 modes with exact $k_0 = 10$).
   - **Tiers 2 & 3 (all 308 canonical modes with $k_0 < 10$):** Every canonical mode with $k_0 < 10$ is evaluated individually by Tier 2 (`eval_analytic_contraction_bound` with exact per-mode Bochner constants); any mode whose Tier 2 bound exceeds the routing threshold $0.70$ (13 modes in Theorem 1a, 36 in Theorem 1b, 43 in Theorem 2) is certified by Tier 3 (`eval_tier3_mode_exact`), which solves and rigorously certifies the exact all-orders linearized BVP and surface pressure jump in 192-bit Chebyshev-Fourier arithmetic.
2. **Cancellation-free positive remainder identities (`tiers12_iv.h`, `D1`):** To guarantee strict outward rounding with zero subtrahend-rounding violation, all multi-beat remainders are assembled directly as sums of nonnegative `MPFR_RNDU` terms:
   - Setting $\rho_{m1} = \rho_1 e^{h_0}$, $\text{irho}_{m1} = \rho_{m1} \rho_{\text{hi}}^{-1}$, $N_{ss,m1} = \rho_{m1} + \rho_{\text{hi}} h_{t0}^2 + \rho_{\text{hi}}^{-1} e^{2h_0} h_{p2e}$, and $\text{ire2h}_{m1} = \text{irho}_{m1} e^{2h_0} + (e^{2h_0} - 1)$, the bulk remainder `DL_diff` $= \texttt{DL\_2nd} - \texttt{DL\_0} + 2 h_{s0}^2 J^{-2} v_{hs0}$ decomposes identically as
     $$\begin{aligned}
     \texttt{DL\_diff} &= \Bigl[D_{\text{num\_ss}} J^{-1} + \bigl(N_{ss,m1} + 2 h_{s0} + h_{s0}^2\bigr) J^{-2} v_{hs0}\Bigr]
     + \sqrt{2}\bigl(d\rho_v h_{t0} + \rho_{m1} c_{d1}\bigr) \\
     &\quad + \sqrt{2}\,e^{s_{\max}}\bigl(d_{\text{ir\_e2h}} h_{p0} + \text{ire2h}_{m1} c_{d1}\bigr)
     + \bigl(d\rho_v(1 + h_{s0}) + \rho_{m1} v_{hs0}\bigr) \\
     &\quad + \bigl(d_{\text{ir\_e2h}} h_{s0} + d\rho_v \rho_{\text{hi}}^{-2} e^{2h_0} + \text{ire2h}_{m1}(2 c_0 + v_{hs0})\bigr).
     \end{aligned}$$
   - The $\theta$-curvature bulk remainder decomposes identically as
     $$D_\theta - D_{\theta,0} = \sqrt{S}\Bigl(\rho_{m1} h_{s0} c_0 + \rho_1(e^{h_0} - 1)(c_0 + v_{hs0})\Bigr).$$
   - The interface $s = 0$ forcing remainder decomposes identically as
     $$\texttt{dir\_e2h0} - \frac{2}{\omega_{\text{in}}} = d\rho_0 \rho_{0,\text{hi}}^{-2} e^{2 h_{0,\text{f0}}} + \frac{2}{\omega_{\text{in}}}\bigl(\text{irho0}_{m1} e^{2 h_{0,\text{f0}}} + (e^{2 h_{0,\text{f0}}} - 1)\bigr).$$
   - Likewise, the $s = 0$ and opposite-face multi-beat remainders are assembled directly from $N_{ss0,m1}$, $\text{irho0}_{m1}$, and $N_{w,m1}$ with zero non-unit `MPFR_RNDU` subtractions.
3. **Coincidence of Track 2 and Lean 4 fixed points:** For all three theorems, $r_{\text{lean}} < r_E$ (`2e-11 < 2.11e-11`, `7.5e-10 < 1.29e-9`, `7e-10 < 9.72e-10`), both balls satisfy $C_{\text{inv}} r \le r_{\text{guard}} = 10^{-5}$ (so all ball-$L_2$ and $L_{\Delta p}$ bounds hold throughout $B_{r_E}(0) \supset B_{r_{\text{lean}}}(0)$), and both balls satisfy Banach self-map and contraction closure. Hence the unique fixed point in $B_{r_{\text{lean}}}(0)$ coincides identically with the unique fixed point in $B_{r_E}(0)$. $\square$

---

## 7. Cross-Track Gate Contract, Reproducibility, and Independent Audit Provenance

### 7.1 Exact `[NK-6]`-to-Lean Gate Parity (31 Cross-Track Gates: 28 `mpfr_cmp_q` + 3 MPFR Ball Guards)

Every rational field in `lean4/StellaratorProof/ExactWitness.lean` (`9` fields for Theorem 1a, `9` for Theorem 1b, `13` for Theorem 2; `31` total) is enforced character-for-character BOTH inside Track 2 (`mpfr/cert_3d_stellarator_nk_mpfr.c`, stage `[NK-6]`) via exact GMP rational comparison (`mpfr_cmp_q`) with fail-loud NaN guards (`require_mpfr_le_qstr`, `require_mpfr_ge_qstr`) AND inside Track 1B (`exact_rational/cert_3d_stellarator_full_dyadic.py`, stage `[NK-6]`) via exact integer cross-multiplied `Fraction` comparisons (`require_le_qstr`, `require_ge_qstr`), each including an explicit re-evaluation of $\Delta p$ at $r_{\text{lean}}$ and an explicit guard $C_{\text{inv}} r_{\text{lean}} \le 1/100000$.

### 7.2 Full Reproduction and Hygiene

Run all three tracks from scratch with one command (portable across Linux and macOS, respecting `CC=clang` or `CC=gcc`):
```bash
bash ./replay_all.sh
```
This runs: (1) all Track 1A Exact-$\mathbb{Q}$ Python scripts and the Track 1B 256-bit float-free dyadic full-amplitude cross-certifier (`cert_3d_stellarator_full_dyadic.py --selftest` and full 3-theorem certification) with `PYTHONDONTWRITEBYTECODE=1 python3 -B`; (2) `-O3 -Wall -Wextra -Werror -std=c11` compilation (no `-ffast-math`, into an auto-cleaned temporary directory) and execution of `test_cheb_iv`, `test_sf_iv`, `cert_3d_stellarator_mpfr`, and `cert_3d_stellarator_nk_mpfr`; (3) `lake clean && lake build` of all 9 Lean 4 (`v4.35.0`) files (Banach assembly + algebraic core), `#print axioms` verification across all 30 exported theorems (`[propext, Classical.choice, Quot.sound]` only), comment-stripped keyword scan (0 `sorry`, 0 `admit`, 0 `native_decide`, 0 custom `axiom`), and a zero-`__pycache__` hygiene check.

### 7.3 Independent Multi-Model Audit Provenance

| Stage | Scope & Outcome |
| :--- | :--- |
| **Round 1 Cold QC (Carbon)** | Identified 10 Tier 1–3 / Bochner / sweep defects in the initial prototype (`C-1..C-5`, `M-1..M-3`, `m-1..m-2`); all 10 fixed, modularized, and replayed cleanly. |
| **Opus 7-Seam Hostile Audit & Variant C Repair (`kit_candidate_C`)** | Independent 60-digit Cartesian $\mathbb{R}^3$ verification (0 violations across 1,500+ bulk/face points per witness), 2.78M interval-primitive checks, Rayleigh-Ritz Bochner checks, split-complex-step check of all 93 Tier 3 columns; identified and repaired `C1` (`dev_psi`), `C2` ($1/(6\sinh(S/4))$), `M1` (Variant C outer-half $|E'|$ lemma), `M3` (core $k_n$-trace), `M4` (pure-poloidal sweep), and re-gated all 31 `[NK-6]` / Lean records. |
| **Round 2 Dual Independent Cold QC (Carbon + Neon on `kit_candidate_C`)** | Both auditors independently proved and computed **R1–R6** (`CHECKED-CORRECT`, **0 `P0` defects**); both uncovered the same legacy `P1` subtrahend-rounding defect (`D1`), plus `P2` CLI loader guards (`D2`) and `mpfr_get_d` integer sweep limits (`D3`). |
| **Final Release Hardening (`kit_final` / `stellarator_mrxmhd_cap`)** | Applied `D1` (cancellation-free nonnegative sums; verified **5,562/5,562** checks against 1024-bit MPFR with **0** under-rounds and max relative over-approximation `1.674e-57`), `D2` (all 4 negative CLI guards failing loud), `D3` (pure MPFR sweep ceilings), `P9` hygiene (Python 3.9+ `annotations`, honest Lean docstrings, renamed experimental witness), and this complete `P6` proof document; full 3-track `replay_all.sh` passed (`exit 0`, all 31 gates unchanged). |
| **v1.1 Cross-Track & Portability Upgrade (`kit_final` v1.1)** | Added Track 1B independent float-free 256/384-bit dyadic Python full-amplitude cross-certifier (`cert_3d_stellarator_full_dyadic.py` + 7 `dyadic_*.py` modules, certifying Theorems 1a, 1b, 2 and all 31 Lean $\mathbb{Q}$-gates with zero C/MPFR/float), zero-Mathlib Lean 4 formalization of the algebraic core (`AlgebraicPiolaSurface.lean`, `AlgebraicRemainders.lean`, `AlgebraicIdentities.lean`; 30 `#print axioms`-verified theorems), fail-closed `snprintf` bounds in `mpfr_iv.h`, and cross-compiler (`clang` / GNU `gcc-16`) + Linux/macOS portability in `replay_all.sh` (45 locked manifest files). |

