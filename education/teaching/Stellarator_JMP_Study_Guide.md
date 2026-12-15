# Explicit Three-Dimensional Sharp-Boundary MHD Equilibria: Study Guide and Transfer Workbook

This self-contained study guide accompanies *Computer-assisted existence and local uniqueness of explicit three-dimensional sharp-boundary MHD equilibria* by Patrick Iben. You can read it before opening the 57-page paper to build the full physical and mathematical map, alongside the paper as a compact reference, or afterward to test active mastery on novel calculations.

## Part 1. The Big Picture and Visual Glossary

### Why this paper exists and what obstacle it overcomes

In magnetic confinement fusion, a toroidal plasma must be held away from solid chamber walls by magnetic pressure. When the device is axisymmetric (a tokamak) or has a single helical pitch (a straight helically symmetric pinch), continuous symmetry reduces the three-dimensional magnetohydrodynamic (MHD) force-balance equations $\mathbf{J} \times \mathbf{B} = \nabla p$ to a two-dimensional scalar elliptic partial differential equation (the Grad-Shafranov equation). In a genuinely three-dimensional configuration with no continuous symmetry, however, two famous obstacles collide. First, in smooth volume-current equilibria, magnetic field lines on rational surfaces close on themselves and create small divisors (Grad's pathology). Second, if one removes small divisors by concentrating the pressure jump and transverse magnetic-field shear across one sharp free interface $\Gamma_\eta$ separating current-free vacuum regions (Bruno and Laurence's 1996 stepped-pressure model), any direct boundary Taylor expansion around a round cylinder loses derivatives and previously yielded only implicit tiny-amplitude existence ($\epsilon \sim 10^{-11}$ to $4.6 \times 10^{-8}$) without an explicit 3D solution profile or harmonic bounds.

This paper resolves that quantitative barrier by adapting the multi-track computer-assisted proof architecture of the author's **numerically certified $G_2$-holonomy** existence proof (for a metric of full $G_2$ holonomy on a closed Joyce manifold at $a = 1/300$, public Zenodo kit) directly to three-dimensional free-boundary plasma physics. In straight-cylinder and weakly curved Euclidean $\mathbb{R}^3$ toroidal-shell geometries at wall modulation amplitudes $\epsilon \in \{10^{-4}, 2 \times 10^{-4}\}$ (more than $2{,}175\times$ to $4{,}350\times$ above the flat-center ceiling), it combines four key ideas: (1) a multiplicative log-radial Piola pull-back onto fixed slabs $A_\pm \times \mathbb{T}^2$ that eliminates $1/R$ singularities and closes in the first-derivative Wiener-Sobolev Banach algebra $\ell^1_{3/2}(\mathbb{T}^2)$; (2) centering the preconditioned Newton-Kantorovich map on an explicit high-accuracy rational cosine witness $\tilde{\eta}$ so the starting residual drops below $5.7 \times 10^{-11}$; (3) a three-tier spectral contraction architecture (Tier 1 monotone infinite tail $k_0 \ge 10$, Tier 2 single-beat/multi-beat majorants on $308$ low modes, and Tier 3 exact linearized BVP solves on shear-null neighbor modes) with seven cancellation-free positive remainders; and (4) the three-track verification engine transferred from the certified $G_2$-holonomy kit (192-bit outward-rounded C11/MPFR, float-free 256-bit dyadic Python, and standalone zero-Mathlib Lean 4).

**Do not accidentally conclude:** Certifying a static single-period sharp-boundary equilibrium does not prove dynamical ideal-MHD stability in time, does not include longer-period Kruskal-Shafranov external kink subharmonics, and does not represent a zero-net-current vacuum stellarator.

**Self-check:** Why does the determinant $\det\begin{psmallmatrix}2 & 1 \\ -3 & 2\end{psmallmatrix} = 7 \neq 0$ prove that an interface with strictly nonzero $(2,1)$ and $(-3,2)$ cosine modes has no continuous translation symmetry on $\mathbb{T}^2$? Answer: Any continuous directional symmetry $a\partial_\theta + b\partial_\phi$ ($a^2 + b^2 > 0$) annihilating $\eta^*$ requires $2a + b = 0$ and $-3a + 2b = 0$, whose unique solution is $a = b = 0$ because the determinant is $7 \neq 0$.

### Plain-English Glossary of the Sixteen Core Concepts

- **Stellarator:** A stellarator twists its magnetic field in three dimensions to hold hot gas.
- **Free boundary:** A free boundary is a surface whose shape is unknown until forces balance.
- **Pressure jump:** A pressure jump is a sharp step in push across the surface.
- **Current sheet:** A current sheet is a thin layer of current flowing along the surface.
- **Contraction:** A contraction is a rule that pulls nearby shape guesses closer at each step.
- **Rational witness:** A rational witness is a test shape written with exact whole-number fractions.
- **Transverse shear:** Transverse shear means the inner and outer field lines cross at an angle.
- **Interval arithmetic:** In interval arithmetic, the code tracks strict low and high bounds around each number.
- **Stellarator symmetry:** Stellarator symmetry means flipping both angles leaves the shape fixed and reverses the field.
- **Coercivity:** Coercivity means every wave ripple on the surface feels a positive restoring stiffness.
- **Piola pull-back:** A Piola pull-back rewrites a moving-domain equation on a fixed flat slab.
- **Banach algebra:** A Banach algebra is a space where a product norm never exceeds the multiplied norms.
- **Dirichlet-to-Neumann map:** A Dirichlet-to-Neumann map sends a boundary value to its normal slope at that wall.
- **Bochner norm:** A Bochner norm sums radial energy integrals across all angular wave modes.
- **Neumann series:** A Neumann series inverts an operator near one by summing powers of a small term.
- **Frechet derivative:** A Frechet derivative is the best linear rule for how an operator changes along a step.

## Part 2. Ten Sequential Self-Contained Lessons

### Lesson 1. Sharp-Boundary Vacuum Geometry, Circulations, and Three-Dimensionality (Section 1.1)

In both straight periodic cylinders ($R_{\mathrm{eff}} = 2$, axial period $4\pi$) and the weakly curved Euclidean $\mathbb{R}^3$ torus (major radius $R_0 = 10{,}000$, curvature $\kappa = 10^{-4}$, $N_{\mathrm{fp}} = 5{,}000$ identical field periods so per-period scale is $R_{\mathrm{eff}} = R_0 / N_{\mathrm{fp}} = 2$), the unknown plasma-vacuum interface sits at radius $R = e^{\eta(\theta,\phi)}$ near $r_1 = 1$ inside a rippled conducting wall at $R = 2 e^{w_{\mathrm{wall}}(\theta,\phi)}$ with two primary harmonics $w_{\mathrm{wall}} = \epsilon_1 \cos(2\theta + \phi) + \epsilon_2 \cos(-3\theta + 2\phi)$. Both regions carry harmonic vacuum fields $\mathbf{B}_\pm = \nabla\Phi_\pm$ ($\Delta \Phi_\pm = 0$) tangent to every boundary ($\mathbf{B}_\pm \cdot \mathbf{n} = 0$) with fixed circulations $(B_{\theta,+}, B_{z,+}, B_{z,-}) = (1/2, 2, 2)$ and $B_{\theta,-} = 0$. Equilibrium requires the magnetic pressure jump $\frac{1}{2}|\mathbf{B}_+|^2 - \frac{1}{2}|\mathbf{B}_-|^2 = \Delta p$ to be a positive spatial constant across $\Gamma_\eta$, equivalently $F(\eta) := \Pi_{\neq 0} P(\eta) = 0$.

**Do not accidentally conclude:** Because $B_{\theta,+} = 1/2 > 0$ outside while $B_{\theta,-} = 0$ inside, Ampere's law implies a net toroidal surface current sheet $I_{\mathrm{tor}} = 2\pi r_1 B_{\theta,+} = \pi$ flowing along $\Gamma_\eta$; do not confuse this fixed-circulation net-current model with a zero-net-current stellarator at prescribed rotational transform $\iota$.

**Self-check:** Compute the flat-state ($\eta = 0, w_{\mathrm{wall}} = 0, \kappa = 0$) pressure jump $\Delta p_0 = \frac{1}{2}(B_{\theta,+}^2 + B_{z,+}^2) - \frac{1}{2} B_{z,-}^2$ for $(B_{\theta,+}, B_{z,+}, B_{z,-}) = (1/2, 2, 2)$. Answer: $\Delta p_0 = \frac{1}{2}(1/4 + 4) - \frac{1}{2}(4) = \frac{1}{2}(1/4) = 1/8 = 0.125 > 0$.

### Lesson 2. The Main Existence, Uniqueness, and Shafranov-Shift Theorems (Section 1.2)

Theorem 1.1 certifies straight solid-core equilibria at $\epsilon_1 = \epsilon_2 = 10^{-4}$ (ball $r_{\mathrm{lean}} = 2 \times 10^{-11} < r_E \approx 2.1108 \times 10^{-11}$) and $\epsilon_1 = \epsilon_2 = 2 \times 10^{-4}$ ($r_{\mathrm{lean}} = 7.5 \times 10^{-10} < r_E \approx 1.2859 \times 10^{-9}$). Theorem 1.2 certifies a weakly curved $\mathbb{R}^3$ toroidal-shell equilibrium around an inner conducting core at $r_0 = 1/2$ with $\kappa = \epsilon_1 = \epsilon_2 = 10^{-4}$ ($r_{\mathrm{lean}} = 7 \times 10^{-10} < r_E \approx 9.7194 \times 10^{-10}$). In Theorem 1.2, four physically distinct harmonics are proved strictly nonzero simultaneously: the two helical modes $|\hat{\eta}^*_{2,1}| \ge 9.34906 \times 10^{-5}$ and $|\hat{\eta}^*_{-3,2}| \ge 1.68995 \times 10^{-5}$, the outward toroidal Shafranov shift $|\hat{\eta}^*_{1,0}| \ge 2.13625 \times 10^{-4}$ (matching the classical large-aspect-ratio analytical shift $(3/4 + 2\ln 2)\times 10^{-4} \approx 2.136294 \times 10^{-4}$ within $4.2 \times 10^{-9}$), and the nonlinear curvature-helicity sideband $|\hat{\eta}^*_{1,1}| \ge 1.29372 \times 10^{-8}$.

**Do not accidentally conclude:** Local uniqueness in Theorems 1.1 and 1.2 holds inside the certified energy-norm ball $\|v\|_E \le r_E$ around $\tilde{\eta}$ within the zero-mean stellarator-symmetric single-period space $E$; it does not rule out far-away global branches or symmetry-breaking multi-period bifurcations.

**Self-check:** Using $\sup_{\mathbb{T}^2}|\eta^* - \tilde{\eta}| \le (2/3)^{3/2} r_{\mathrm{lean}} / c_{\min}$ with $r_{\mathrm{lean}} = 7 \times 10^{-10}$ and $c_{\min} = 0.043066$, check that the pointwise interface uncertainty in Theorem 1.2 is below $9 \times 10^{-9}$. Answer: $(2/3)^{3/2} \approx 0.544331$, and $0.544331 \times (7 \times 10^{-10}) / 0.043066 \approx 8.85 \times 10^{-9} < 9 \times 10^{-9}$.

### Lesson 3. Log-Radial Piola Pull-Back and Exact Surface Pressure Quotient (Section 2.1)

Instead of expanding boundary data around $R = 1$, Proposition 2.1 maps the moving outer and inner collars onto fixed slabs $A_+ = [0, \ln 2]$ and $A_- = [-\ln 2, 0]$ via $R(s,\theta,\phi) = \exp(s + h_\pm(s,\theta,\phi))$, where $h_\pm$ solves the constant-coefficient radial-angular operator $L_0 h_\pm = (\partial_s^2 + \partial_\theta^2 + R_{\mathrm{eff}}^{-2}e^{2s}\partial_\phi^2) h_\pm = 0$ matching $\eta$ at $s = 0$ and the fixed outer wall or inner collar at $s = \pm S$. Multiplying Laplace's equation by the exact volume Jacobian eliminates every $1/R$ factor identically and turns the free-boundary Neumann conditions into exact natural flux conditions $(a\nabla u)\cdot e_s + g_{\mathrm{b}} = 0$. Even better, along the interface $s = 0$ where conormal flux vanishes, the squared physical gradient collapses cleanly to $|\mathbf{B}_\pm|^2 = e^{-2\eta}[\Phi_\theta^2 + \gamma\Phi_\phi^2 + D(\eta)^{-1}(\Phi_s - \eta_\theta\Phi_\theta - \gamma\eta_\phi\Phi_\phi)^2]$ with $D(\eta) = 1 + \eta_\theta^2 + \gamma\eta_\phi^2 \ge 1$, giving $P(\eta) = N(\eta, u_\pm)/D(\eta)$.

**Do not accidentally conclude:** Do not assume $u_\pm(s,\theta,\phi)$ is harmonic with respect to the flat slab operator $L_0$; $h_\pm$ solves $L_0 h_\pm = 0$, whereas $u_\pm$ solves the variable-coefficient divergence-form PDE $\mathcal{L}(h_\pm) u_\pm + \nabla\cdot g_{\mathrm{b}}(h_\pm) = 0$.

**Self-check:** Verify that when $\eta = 0$, $\kappa = 0$ ($\gamma = R_{\mathrm{eff}}^{-2}$), and $u_\pm = 0$, the surface denominator $D(0)$ equals $1$ and $P(0)$ reduces to $\frac{1}{2}(I^2 + G_+^2 R_{\mathrm{eff}}^{-2} - G_-^2 R_{\mathrm{eff}}^{-2})$. Answer: At $\eta = 0$, $\eta_\theta = \eta_\phi = 0$ gives $D(0) = 1$, $\Phi_+ = I\theta + G_+\phi/R_{\mathrm{eff}}$ has $|\nabla\Phi_+|^2 = I^2 + (G_+/R_{\mathrm{eff}})^2$, and subtracting $\frac{1}{2}(G_-/R_{\mathrm{eff}})^2$ yields the exact flat jump.

### Lesson 4. Wiener-Sobolev Banach Algebras, Tamed Weights, and the Energy Space (Section 2.2)

All angular Fourier series are measured in weighted $\ell^1$ spaces $\|f\|_\alpha = \sum_{k \in \mathbb{Z}^2} \omega(k)^\alpha |\hat{f}_k|$ with $\omega(m,n) = 1 + k_0(m,n)$ and $k_0 = \sqrt{m^2 + (n/R_{\mathrm{eff}})^2}$. Because $\omega(k_1 + k_2) \le \omega(k_1)\omega(k_2)$, every $\ell^1_\alpha$ ($\alpha \ge 0$) is a Banach algebra under pointwise multiplication ($\|fg\|_\alpha \le \|f\|_\alpha \|g\|_\alpha$) and controls uniform peaks ($\|f\|_{L^\infty} \le \|f\|_0$). Surface shapes $\eta$ live in $E$ with energy-adapted norm $\|\eta\|_E = \sum_{k \in \Lambda_+} \omega(k)^{1/2} d(k) |\hat{\eta}_k|$, which is equivalent to $\|\eta\|_{3/2}$ because $c_{\min}(1+k_0) \le d(k) \le C_{\mathrm{up}}(1+k_0)$. Bulk potentials live in the odd-sine Bochner space $B_0 = \ell^1_0(\mathbb{Z}^2; H^2_s(A_\pm))$ with frequency-weighted radial norm $\|u_k\|_{H^2_s}^2 = \|u_k''\|_{L^2}^2 + 2\omega^2\|u_k'\|_{L^2}^2 + \omega^4\|u_k\|_{L^2}^2$. In Tier 1 ($k_0 \ge 10$), Lemma 2.2 replaces triangle-inequality frequency sums by the tamed subadditive weight $w_{\mathrm{tame}}(k) \le (1 + k_0)^{1/2}$, preventing an unbounded $\sqrt{k_0}$ derivative loss at infinity!

**Do not accidentally conclude:** Do not apply the tamed Tier 1 face weight $w_{\mathrm{tame}}(k) \le (1 + k_0)^{1/2}$ to surface norms that must control inverse denominators: $S_{\mathrm{surf}} = \|\tilde{D} - 1\|_{1/2} < 1$ and the trace-deviation bound $\mathcal{T}_{\mathrm{dev}}$ use the full square-root weight $\omega(k)^{1/2}$, whereas $w_{\mathrm{tame}}$ is restricted to the boundary-face forcing inputs of the linear bulk solver.

**Self-check:** Check norm conversion $\|v\|_{3/2} \le C_{\mathrm{inv}} \|v\|_E$ with $C_{\mathrm{inv}} = 1 / c_{\min}$: if $c_{\min} \ge 0.040558$ and $\|v\|_E \le 2 \times 10^{-11}$, find an upper bound on $\|v\|_{3/2}$. Answer: $\|v\|_{3/2} \le (2 \times 10^{-11}) / 0.040558 \approx 4.931 \times 10^{-10} \ll 10^{-5}$.

### Lesson 5. Riccati/Amos DtN Barriers, Coercivity Sweeps, and the Kink Cutoff (Section 3)

To prove $\mathcal{L}_0$ is invertible and positive-definite on $E$, Section 3 bounds the outer and inner Dirichlet-to-Neumann eigenvalues $\lambda_\pm^{\mathrm{DN}}$ via first-order Riccati differential inequalities ($y' = y^2 - V(s)$ on $A_+$, $z' = V(s) - z^2$ on $A_-$). Lemma 3.1 proves $\lambda_+^{\mathrm{DN}} < k_{\mathrm{tot}} + 1/(2 r_1)$ via the barrier $b(s) = \sqrt{V(s)} + 1/2$; Lemma 3.2 proves $\lambda_-^{\mathrm{DN}} \le k_{\mathrm{tot}}$ and Amos's lower bound $x I_M'(x)/I_M(x) > \sqrt{(M+1)^2 + x^2} - 1$ on the solid core; and Lemma 3.3 proves $\tanh$ barriers on the toroidal shell core. Combining these with the $2 \times 2$ shear matrix $\mathcal{M}$ gives an analytical positive parabolic floor for all infinite-tail modes $k_{\mathrm{tot}} \ge K_{\mathrm{cut}}$, leaving only a finite box of low modes checked rigorously by 192-bit MPFR Bessel and Wronskian-verified Picard-Taylor ODE sweeps (and independently by 256-bit dyadic Python for Configurations (1) and (4)).

**Do not accidentally conclude:** Never extrapolate $c_{\min} > 0$ across period doublings: keeping per-period $\iota_+ < 1$ is essential because lengthening the period four-fold admits the $m = -1$ external kink subharmonic $k_n = 1/8$ with $d(-1, 1/8) < 0$.

**Self-check:** Calculate $\det \mathcal{M}$ for $\mathcal{M} = \begin{psmallmatrix} B_{\theta,+}^2 & B_{\theta,+} B_{z,+} \\ B_{\theta,+} B_{z,+} & B_{z,+}^2 + B_{z,-}^2 \end{psmallmatrix}$ at $(B_{\theta,+}, B_{z,+}, B_{z,-}) = (1/2, 2, 2)$ and verify $\det \mathcal{M} > 0$. Answer: $\det \mathcal{M} = B_{\theta,+}^2 B_{z,-}^2 = (1/4)(4) = 1 > 0$.

### Lesson 6. Harmonic Extension Decay and Weighted Bochner Bulk Regularity (Section 4)

Section 4 supplies the continuum PDE constants linking surface norms to bulk slab norms. Lemmas 4.1 to 4.3 exploit log-convexity of $L_0$-harmonic modes ($u'' = V(s) u$ with $V(s) = m^2 + e^{2s} k_n^2 \ge k_0^2$) to prove three distinct bounds: whole-slab derivative bounds for $h_\pm$, exponential midpoint decay $\mathcal{E}_+(s) \le 1/(2\cosh(k_0 S/2))$ across the outer half $[S/2, S]$ (separating steep interface modes from outer-wall energy), and hyperbolic-secant attenuation $\le \operatorname{sech}(k_0 S)$ for opposite-face forcing! Proposition 4.5 then proves frequency-uniform $H^2_s$ Bochner invertibility of the flat bulk solver $\mathcal{S}_\pm$ across three frequency floors (`glob`, `in`, and `out`) by taking the minimum of a constant-coefficient Fourier-cosine variational bound and a direct Sturm-Liouville $L^2$ energy bound, while Lemma 4.6 glues the solid-core inner boundary at $s = -S$ ($R = 1/2$) via exact Bessel ratios $\Lambda_k = |k_n| r_0 I_{|m|}'(|k_n|r_0)/I_{|m|}(|k_n|r_0)$.

**Do not accidentally conclude:** Do not confuse the coordinate extension $h_-(s)$ at $s = -S$ with the magnetic potential perturbation $u_-(s)$ at $s = -S$ in the straight solid core: $h_-(-S) = 0$ freezes the coordinate collar at $R = 1/2$, whereas $u_-$ satisfies the nonlocal Robin condition $\partial_s u_-(-S) = \Lambda_k u_-(-S)$ matching the harmonic core $0 \le R \le 1/2$!

**Self-check:** Evaluate the midpoint decay bound $1 / (2\cosh(k_0 S/2))$ at $S = \ln 2$ and Tier 1 cutoff $k_0 = 10$. Answer: $e^{S/2} = \sqrt{2}$, so $2\cosh(5\ln 2) = 2^{5/2} + 2^{-5/2} = 4\sqrt{2} + \frac{1}{4\sqrt{2}} \approx 5.8336$, giving decay $\le 0.17142$ across the outer half.

### Lesson 7. Preconditioned Map, Single-Beat / Multi-Beat Splits, and Seven Positive Remainders (Sections 5.1-5.3)

Section 5 rewrites $F(\tilde{\eta} + v) = 0$ as a fixed-point problem $T(v) = v - \mathcal{L}_0^{-1} F(\tilde{\eta} + v)$ on $E$. At $v = 0$, $DT(0) = I - \mathcal{L}_0^{-1}DF(\tilde{\eta})$ measures only the difference between linearizing around the wavy witness $\tilde{\eta}$ and linearizing around the flat state! Two exact cancellations keep the operator norm $\|DT(0)\|_{E\to E}$ below $1$ at high frequency. First, Lemma 5.1 decomposes the flat-to-witness trace gap into four boundary/bulk channels that vanish identically at $\tilde{\eta} = 0, w_{\mathrm{wall}} = 0, \kappa = 0$ (using $B_{z,+} = B_{z,-}$ to cancel zeroth-order axial jump shifts). Second, Proposition 5.2 factors every metric difference such as $a(\tilde{h}) - I$ into seven explicit nonnegative polynomial/series remainders $\mathcal{R}_1 \dots \mathcal{R}_7 \ge 0$ (for example $e^{2x} - 1 - 2x \ge 0$ and $(1 - t)^{-1} - 1 - t = t^2/(1-t) \ge 0$), preventing catastrophic $O(1) - O(1)$ interval overestimation, while splitting interactions with the witness into single-beat terms (evaluated at the sharper `out` floor $\mu_-$) and multi-beat quadratic witness tails!

**Do not accidentally conclude:** Do not forget to keep the spatial mean pressure inside $\tilde{P} = \tilde{N}/\tilde{D}$ before differentiating $P = N/D$: although $F = \Pi_{\neq 0} P$ drops the $(0,0)$ mode at the end, multiplying by the nonconstant derivative $D'[v]$ mixes the $(0,0)$ mean of $\tilde{P}$ into nonzero harmonics!

**Self-check:** Check algebraic positivity of $\mathcal{R}_{\mathrm{inv}}(t) = (1 - t)^{-1} - 1 - t$ for $0 \le t < 1$ at $t = 1/5$. Answer: $\mathcal{R}_{\mathrm{inv}}(t) = t^2 / (1 - t)$; at $t = 1/5$ this equals $(1/25)/(4/5) = 1/20 = 0.05 > 0$ with zero subtraction cancellation.

### Lesson 8. Guard-Set Analyticity, Second Frechet Derivatives, and Classical Push-Forward (Section 5.4)

To turn a point residual $\delta_0 = \|T(0)\|_E$ and linear contraction bound $\kappa_0 = \|DT(0)\|_{E\to E} < 1$ into a genuine nonlinear existence proof on a ball $\overline{B_r(0)}$, Section 5.4 bounds the second Frechet derivative $\|D^2 T(v)\| \le L_2$ uniformly across the fixed guard set $\mathcal{G} = \{\|v\|_{3/2} \le r_{\mathrm{guard}} = 10^{-5}\}$. Lemma 5.3 uses the Bochner-Phillips and Grochenig weighted Wiener algebra theorems to prove that $J > 0$, $\rho > 0$, $\|\mathcal{K}(\eta)\| \le q_{\mathrm{ball},\pm} < 1$, and $\eta \mapsto F(\eta)$ is real-analytic on $\mathcal{G}$. Because $h_\pm$ depends affinely on $v$, its second derivative vanishes identically ($D^2 h_\pm = 0$), yielding clean closed-form majorants for $L_2$ and the pressure drift $L_{\Delta p}$. Once $C_{\mathrm{inv}} r \le 10^{-5}$, $K_{\mathrm{lip}}(r) = \kappa_0 + L_2 r < 1$, and $T_{\mathrm{self}}(r) = \delta_0 + \kappa_0 r + \frac{1}{2} L_2 r^2 < r$, Banach's theorem gives a unique fixed point $v^*$, Proposition 5.4 upgrades $\eta^* = \tilde{\eta} + v^*$ to a $C^{1,1/2}$ classical surface with $C^\infty$ interior harmonic fields, and Corollary 5.5 rules out any distinct weak $H^1$ magnetic field with the same circulations.

**Do not accidentally conclude:** Do not claim $\eta^* \in C^2(\mathbb{T}^2)$ directly from $\eta^* \in E$: the space $\ell^1_{3/2}(\mathbb{T}^2)$ embeds continuously into $C^{1,1/2}(\mathbb{T}^2)$ (with gradient bounded by $2\|\eta^*\|_{3/2}$), which already suffices for a global $C^1$ coordinate diffeomorphism and pointwise boundary conditions.

**Self-check:** Why does $T_{\mathrm{self}}(r_E) / r_E$ equal $(1 + K_{\mathrm{lip}}(r_E))/2$ when one chooses the trial radius $r_E = 2\delta_0 / (1 - \kappa_0)$? Answer: Dividing $T_{\mathrm{self}}(r_E)$ by $r_E$ gives $\delta_0 / r_E + \kappa_0 + \frac{1}{2} L_2 r_E = \frac{1 - \kappa_0}{2} + \kappa_0 + \frac{1}{2} L_2 r_E = \frac{1 + \kappa_0 + L_2 r_E}{2} = \frac{1 + K_{\mathrm{lip}}(r_E)}{2}$.

### Lesson 9. Three-Track Verification, the 31 Rational Gates, and Ten-Minute Replay (Section 6)

Section 6 details how the multi-track architecture adapted from the author's numerically certified $G_2$-holonomy existence proof (closed Joyce manifold at $a = 1/300$, Zenodo kit) cross-checks every finite certificate inequality without hidden float rounding. Track 2 (C11 with 192-bit outward-rounded MPFR, compiled without `-ffast-math`) is the primary certifier for all theorems. Track 1A (exact-$\mathbb{Q}$ Python) reproduces the flat-center baseline up to $\epsilon = 2.5 \times 10^{-8}$, and Track 1B (float-free 256-bit dyadic Python, AST-checked free of `float` and `assert`) independently re-evaluates Theorems 1.1, 1.2, 1.4(1),(4), and all 31 rational cross-track gates ($9 + 9 + 13$). Track 3 (8 standalone zero-Mathlib Lean 4.35.0 modules exporting 30 theorems) kernel-checks the seven positive-remainder identities and nonnegativity proofs, all 31 rational gate inequalities via `decide`, and the Banach contraction closures ($T_{\mathrm{self}}/r_{\mathrm{lean}} = 0.850452$, $0.9920875$, and $0.985716$). Three external non-kit sanity checks (60-digit Cartesian finite differences, binary64 split-complex-step audit on all 92 Tier 3 columns, and 1024-bit MPFR remainder audit across 12,978 evaluations) also passed, and the 45-file SHA-256-locked Zenodo kit (`10.5281/zenodo.24992541`) replays cleanly in $569$ to $596$ seconds.

**Do not accidentally conclude:** Remember the shared-reduction boundary: because Track 2 and Track 1B implement the same Section 5 majorant formulas, their agreement eliminates compiler, library, float-parsing, and coding bugs, whereas correctness of the shared continuum reduction rests on the human-audited proofs in Sections 2 through 5.

**Self-check:** Check the 31-gate breakdown across Theorem 1.1(a) (2 nonzero modes), Theorem 1.1(b) (2 nonzero modes), and Theorem 1.2 (4 nonzero modes), where each theorem checks 4 core gates ($\delta_0, \kappa_0, L_2, \Delta p$), 2 gates per nonzero mode, and 1 ball-guard gate. Answer: $(4 + 2\times 2 + 1) + (4 + 2\times 2 + 1) + (4 + 2\times 4 + 1) = 9 + 9 + 13 = 31$ gates.

### Lesson 10. Bottleneck Diagnosis, Open Extensions, and Code-to-Symbol Auditability (Section 7 and Appendices A-B)

Comparing Table 3 and Table 4 reveals where the method has generous margin and where it hits its first ceiling. Across all three equilibrium runs, the bulk Neumann ratios stay small ($q_{\mathrm{glob},\pm} \le 0.1461 \ll 0.9$), ball radii stay more than $300\times$ inside the $10^{-5}$ guard set, and exact Tier 3 low-mode column bounds stay below $0.01216$. The sole quantity approaching $1$ is the scalar Tier 1 tail bound $\kappa_{\mathrm{tail}}$, rising from $0.37245$ at $\epsilon = 10^{-4}$ to $0.91223$ at $\epsilon = 2\times 10^{-4}$ and $0.93798$ in the curved shell because Tier 1 bounds directional output frequency conservatively by $\mu_- \ge k_0/2$ at $K_N = 10$. Pushing to stronger shaping and compact aspect ratios $R_0/r_1 \sim 5$ to $10$ (with full-torus $\iota_+^{\mathrm{tor}} < 1$) will therefore combine higher cutoffs / anisotropic symbol asymptotics with a coupled curved preconditioner, and potentially Beltrami ($\mu_{\mathrm{Bel}} \neq 0$) stepped-pressure slabs. Appendices A and B close the loop by printing all 30 exact rational witness modes verbatim and mapping every single Section 5 symbol to exact file, function, and line numbers across C, Python, and Lean 4.

**Do not accidentally conclude:** Do not quote the rough linear extrapolation $\kappa \approx 1.1 \times 10^{-4}$ in Section 7 as a certified theorem or breakdown threshold; it is explicitly an interpretive two-point line across different inner cores.

**Self-check:** In Table 6 (Appendix A), why do the Shafranov mode $(1,0)$ and sideband $(1,1)$ equal $0$ in both straight-cylinder witnesses ($\kappa = 0$) and turn on in the curved witness ($\kappa = 10^{-4}$)? Answer: At $\kappa = 0$, nonlinear beats of $(2,1)$ and $(-3,2)$ lie in the integer sublattice $\{a(2,1) + b(-3,2)\}$ of index $7$, which contains neither $(1,0)$ nor $(1,1)$; toroidal curvature $\kappa \cos\theta$ injects $(1,0)$ and beats with $(2,1)$ to create $(1,1)$.

## Part 3. Global Scope Boundaries and Nonclaims

Every accurate summary, presentation, or downstream citation of this paper must preserve the following four scope boundaries verbatim:

- **NC-STABILITY:** Certifying a static sharp-boundary magnetohydrodynamic equilibrium or a positive flat-cylinder linear coercivity floor on one prescribed period does not prove dynamical plasma stability or nonlinear equilibrium existence at compact aspect ratio.
- **NC-SECTOR:** In both straight-cylinder and curved-torus theorems, coercivity and local uniqueness hold only within the zero-mean stellarator-symmetric class on the prescribed axial or single-field-period domain and do not hold for longer-period Kruskal-Shafranov external kink subharmonics.
- **NC-CURRENT:** The certified vacuum equilibria carry a net toroidal surface current sheet with fixed poloidal and toroidal magnetic circulations rather than zero net toroidal current, fixed rotational transform, or shaping-generated rotational transform.
- **NC-TRUST:** The standalone Lean 4 package kernel-checks the post-differentiation algebraic identities, the exact rational gate inequalities, and the abstract Banach fixed-point deduction, while the continuum ordinary differential equation, Bochner regularity, and Chebyshev-Fourier residual enclosures rest on the outward-rounded C11/MPFR and float-free dyadic Python certifiers across a typed hypothesis interface.

## Part 4. Twelve-Item Mastery and Transfer Workbook

Work through all twelve items below before consulting the Answer Key in Part 5 (locked assessment identifier `c46e03187d22cec6`). Passing mastery requires at least 10/12 overall, 4/4 on `BOUNDARY` items (`T05` through `T08`), at least 3/4 on novel `TRANSFER` items (`T09` through `T12`), and 4/4 on the One-Sentence Teach-Back Synthesis.

### Item T01 (CORE)

Why does magnetic resonance (small divisors at rational magnetic surfaces) not obstruct existence in Theorems 1.1 and 1.2, whereas two incommensurable wall helicities $(2,1)$ and $(-3,2)$ still rule out continuous symmetry reduction?

### Item T02 (CORE)

Why does a direct boundary Taylor expansion around a flat cylinder lose spatial derivatives on the interface shape $\eta$, and how do Proposition 2.1 (log-radial Piola pull-back) and the surface quotient $P = N/D$ avoid requiring $C^2$ or $\ell^1_{5/2}$ control?

### Item T03 (CORE)

In the flat-interface linearized symbol $d(m,n) = w_+^2 / \lambda_+^{\mathrm{DN}} + w_-^2 / \lambda_-^{\mathrm{DN}} - B_{\theta,+}^2 / r_1$, explain the physical sign of each term and how pure-poloidal modes $(m \neq 0, n = 0)$ avoid collapsing to zero or negative stiffness in Configuration (1).

### Item T04 (CORE)

Why does centering the Newton-Kantorovich map on an explicit rational witness $\tilde{\eta}$ reach $\epsilon = 10^{-4}$ and $2 \times 10^{-4}$ when centering on $\tilde{\eta} = 0$ saturates near $4.6 \times 10^{-8}$, and how do Tiers 1, 2, and 3 partition the half-lattice $\Lambda_+$ to prove $\kappa_0 < 1$?

### Item T05 (BOUNDARY)

A colleague cites Theorem 1.4(1) ($c_{\min} \ge 0.040558 > 0$) and Theorem 1.2 (curved toroidal equilibrium at $R_0 = 10{,}000$) as proving full dynamical ideal-MHD plasma stability and existence of compact-aspect-ratio stellarator equilibria ($R_0/r_1 \sim 5$ to $10$). What is wrong with both claims?

### Item T06 (BOUNDARY)

Why do local uniqueness and reference-symbol coercivity in both straight-cylinder and curved-torus theorems hold only within the zero-mean stellarator-symmetric class on the prescribed period ($R_{\mathrm{eff}} = 2$ or single field period $N_{\mathrm{fp}} = 5{,}000$) rather than on an arbitrarily long cylinder or full $2\pi$ torus without period restriction?

### Item T07 (BOUNDARY)

Do the certified equilibria of Theorems 1.1 and 1.2 model currentless vacuum stellarators whose rotational transform $\iota$ is fixed in advance or generated purely by 3D wall shaping?

### Item T08 (BOUNDARY)

In the three-track verification architecture, does `#print axioms` in the zero-Mathlib Lean 4 package prove that the continuum Bessel ODE, Bochner regularity, and degree-16 Chebyshev-Fourier residual bounds were formally proved inside the Lean 4 kernel?

### Item T09 (TRANSFER)

Lengthen the straight solid-core cylinder of Configuration (1) ($r_1 = 1$, $r_2 = 2$, $B_{\theta,+} = 1/2$, $B_{z,\pm} = 2$) three-fold from $R_{\mathrm{eff}} = 2$ to $R_{\mathrm{eff}} = 6$ (so $\iota_+ = 3/2 > 1$) and test the mode $(m, n) = (-1, 1)$, which has $k_n = 1/6$. Using $\lambda_+^{\mathrm{DN}} > \tanh(\ln 2) = 3/5$ and Amos's bound $\lambda_-^{\mathrm{DN}} > 1$ for $|m| = 1$, compute an exact rational upper bound on $d_{\mathrm{solid}}(-1, k_n = 1/6)$ and state its consequence for the flat preconditioner.

### Item T10 (TRANSFER)

Suppose a witness-centered certificate encloses a solution $\eta^* = \tilde{\eta} + v^*$ with $\|v^*\|_E \le r_{\mathrm{lean}} = 4 \times 10^{-10}$, where a target harmonic $k$ has certified weight floor $w_E(k)_{\mathrm{lo}} = 5$ and witness amplitude floor $|\hat{\tilde{\eta}}_k|_{\mathrm{lo}} = 3 \times 10^{-7}$. Compute the certified lower bound on $|\hat{\eta}^*_k|$ and state whether harmonic $k$ is proved nonzero.

### Item T11 (TRANSFER)

In a trial curved-torus run at stronger curvature $\kappa = 2 \times 10^{-4}$ ($R_0 = 5{,}000$), suppose the bulk Neumann ratios remain small ($q_{\mathrm{glob},\pm} = 0.21 < 0.9$) and Tier 3 gives $\kappa_{\mathrm{T3}} = 0.015$, but Tier 1 at cutoff $K_N = 10$ gives $\kappa_{\mathrm{tail}} = 1.08 > 1$. Diagnose which part of the proof failed and what architectural adjustment addresses it.

### Item T12 (TRANSFER)

Given rational gate bounds $g_\delta = 2 \times 10^{-11}$, $g_\kappa = 4/5$, and $g_L = 5 \times 10^6$ on a rational sub-ball $r_{\mathrm{lean}} = 2.5 \times 10^{-10}$ (with ball guard already verified), compute $K_{\mathrm{lip}} = g_\kappa + g_L r_{\mathrm{lean}}$ and $T_{\mathrm{self}} / r_{\mathrm{lean}} = g_\delta / r_{\mathrm{lean}} + g_\kappa + \frac{1}{2} g_L r_{\mathrm{lean}}$ as exact reduced fractions and decide whether Banach contraction closes.

### One-Sentence Teach-Back Prompt and Four-Criterion Rubric

Write one clear, self-contained sentence (or two short clauses joined cleanly) explaining to a colleague what this paper proves, how it proves and certifies it, where its scope stops, and what quantitative test governs extending it to a new regime. Score against all four criteria:

- **CLAIM:** Accurately states the core proved claim: existence and local uniqueness of explicit genuinely three-dimensional sharp-boundary vacuum MHD equilibria without continuous symmetry in straight periodic cylinders and a weakly curved $\mathbb{R}^3$ toroidal shell.
- **EVIDENCE:** Accurately identifies the proof mechanism and verification basis: witness-centered log-radial Piola Banach contraction in $\ell^1_{3/2}$ certified by outward-rounded 192-bit MPFR and 256-bit dyadic arithmetic with post-differentiation algebra and rational gates kernel-checked in Lean 4.
- **BOUNDARY:** States the key scope limits without overclaiming: static single-period stellarator-symmetric equilibria carrying a net toroidal surface current sheet (excluding multi-period external kink subharmonics, dynamical stability, currentless shaping-generated rotational transform, and compact aspect ratios).
- **TRANSFER:** Identifies how to test or extend a candidate equilibrium regime using the paper's quantitative diagnostics (checking single-period coercivity $d(m,n) > 0$, Tier 1 tail contraction $\kappa_{\mathrm{tail}} < 1$, Banach closure $K_{\mathrm{lip}} < 1$ and $T_{\mathrm{self}} < r$, and mode separation $|\hat{\tilde{\eta}}_k| > r / w_E(k)$).

## Part 5. Complete Answer Key for the Transfer Workbook

### Answer to T01 (CORE)

Because all interior pressure and toroidal-poloidal shear jump sit across a single free interface separating current-free vacuum fields ($B_{\theta,+} > 0$ outside, $B_{\theta,-} = 0$ and $B_{z,-} > 0$ inside), the outer and inner field-line derivatives $w_+$ and $w_-$ cannot vanish simultaneously for any nonzero harmonic $(m,n)$, eliminating small divisors even at rational $\iota_+ = 1/2$; meanwhile $\det\begin{psmallmatrix}2 & 1 \\ -3 & 2\end{psmallmatrix} = 7 \neq 0$ means no one-parameter continuous translation of $(\theta, \phi)$ fixes both certified harmonics.

### Answer to T02 (CORE)

Differentiating a background potential evaluated at $R = e^{\eta}$ with respect to $\eta$ brings down radial derivatives of the potential at each order, costing an extra spatial derivative (requiring $\ell^1_{5/2}$); pulling the variable domains back to fixed slabs $A_\pm \times \mathbb{T}^2$ via $R = \exp(s + h_\pm)$ with $L_0$-harmonic extensions $h_\pm$ eliminates $1/R$ factors identically and places only first derivatives $(1 + h_s, h_\theta, h_\phi)$ in the divergence-form metric $a(h)$ and surface pressure quotient $P = N/D$, closing in the Banach algebra $\ell^1_{3/2}(\mathbb{T}^2)$.

### Answer to T03 (CORE)

The two Dirichlet-to-Neumann terms $w_+^2 / \lambda_+^{\mathrm{DN}} + w_-^2 / \lambda_-^{\mathrm{DN}} \ge 0$ measure stabilizing outer and inner magnetic field-line-bending stiffness, while $-B_{\theta,+}^2 / r_1$ is the destabilizing cylindrical curvature term from the $1/R$ decay of the exterior poloidal field. For pure-poloidal modes ($n = 0$), $w_- = 0$ and $w_+ = (m/r_1) B_{\theta,+}$; at $|m| = 1$ an unbounded exterior would give a neutral rigid shift $d(1,0) = 0$, whereas the conducting outer wall at $r_2 = 2$ compresses return flux ($\lambda_+^{\mathrm{DN}} = (3/5)/r_1 < 1/r_1$) so $d(1,0) = 2 B_{\theta,+}^2 / ((r_2/r_1)^2 - 1) = 1/6 > 0$, and for $|m| \ge 2$ poloidal bending scales like $|m|$ and dominates $-B_{\theta,+}^2 / r_1$.

### Answer to T04 (CORE)

At $\tilde{\eta} = 0$ the starting residual $\delta_0$ is $O(\epsilon)$, forcing the ball radius $r > \epsilon$ so the quadratic Lipschitz term $L_2 r$ exceeds $1$ near $4.6 \times 10^{-8}$ and $\eta = 0$ lies inside the ball; centering on an accurate rational witness shrinks $\delta_0$ to $3.37 \times 10^{-12}$ to $2.06 \times 10^{-11}$ so $r_E \sim 10^{-11}$ to $10^{-9} \ll \epsilon$. To bound $\|DT(0)\|_{E\to E} = \sup_{k \in \Lambda_+} \mathrm{col}(k)$, Tier 1 bounds the infinite tail $k_0 \ge 10$ by one monotone scalar evaluation at $k_{\mathrm{in}} = 10$, Tier 2 evaluates the single-beat/multi-beat column majorant on all $308$ low modes with $k_0 < 10$, and Tier 3 replaces any low mode whose Tier 2 bound exceeds $0.70$ by solving its exact linearized bulk-interface BVP and enclosing the small solve residual.

### Answer to T05 (BOUNDARY)

Both claims exceed the proved scope: Theorems 1.1 and 1.2 solve the static elliptic free-boundary equilibrium equations only (not time-dependent MHD evolution or non-symmetric/multi-period perturbations), Theorem 1.4 certifies linear energy-functional coercivity only for the flat reference screw pinch against single-period zero-mean perturbations, and Theorem 1.2 is certified at ultra-weak curvature $\kappa = 10^{-4}$ ($R_0 = 10{,}000$, $N_{\mathrm{fp}} = 5{,}000$) where the Tier 1 tail bound already reaches $0.93798$, far below compact aspect ratios $R_0/r_1 \sim 5$ to $10$.

### Answer to T06 (BOUNDARY)

Because the per-period exterior rotational transform is kept below unity ($\iota_+ = 1/2 < 1$) only by the short period cutoff; on a four-fold longer cylinder or on the full $N_{\mathrm{fp}} = 5{,}000$ torus (where full-torus transform is $\iota_+^{\mathrm{tor}} = 2{,}500 \gg 1$), long-wavelength $m = -1$ Kruskal-Shafranov external kink subharmonics such as $k_n = 1/8$ enter the lattice and make the flat-interface symbol strictly negative ($d_{\mathrm{solid}}(-1, 1/8) < -1/12 < 0$ and $d_{\mathrm{phys}}(-1, 1/8) < -1/24 < 0$), destroying reference coercivity and potentially admitting bifurcating branches outside the symmetric single-period space.

### Answer to T07 (BOUNDARY)

No. Both theorems prescribe fixed nonzero exterior poloidal circulation $B_{\theta,+} = 1/2$ with interior $B_{\theta,-} = 0$ and fixed axial or toroidal circulations $B_{z,\pm} = 2$ rather than fixed rotational transform or zero net current; consequently every certified equilibrium carries a net toroidal surface current sheet $I_{\mathrm{tor}} = 2\pi r_1 B_{\theta,+}$ on $\Gamma_\eta$ (a 3D sharp-boundary screw-pinch or net-current configuration without continuous symmetry).

### Answer to T08 (BOUNDARY)

No. `#print axioms` confirms only that the 30 Lean 4 theorems introduce no custom global Lean axioms, `sorry`, or `native_decide` beyond standard core logic (`propext`, `Classical.choice`, `Quot.sound`). Lean 4 kernel-checks the post-differentiation polynomial and remainder identities, the 31 exact rational gate inequalities, and the abstract Banach fixed-point deduction, while the continuum ODE, Bochner, and Chebyshev-Fourier enclosures enter `MainTheorems.lean` as typed fields of `StellaratorCertInterface` certified by the outward-rounded 192-bit C11/MPFR and float-free 256-bit dyadic Python programs.

### Answer to T09 (TRANSFER)

At $(m, n) = (-1, 1)$ with $k_n = 1/6$, $w_+ = (-1)(1/2) + (1/6)(2) = -1/6$ (so $w_+^2 = 1/36$) and $w_- = (1/6)(2) = 1/3$ (so $w_-^2 = 1/9$), while $B_{\theta,+}^2 / r_1 = 1/4$. Since $\lambda_+^{\mathrm{DN}} > 3/5$ and $\lambda_-^{\mathrm{DN}} > 1$, $d_{\mathrm{solid}}(-1, 1/6) < (1/36)/(3/5) + (1/9)/1 - 1/4 = 5/108 + 12/108 - 27/108 = -10/108 = -5/54 < 0$. Because $d(-1, 1) < 0$, the flat reference state is linearly kink-unstable at $R_{\mathrm{eff}} = 6$, $\|\cdot\|_E$ ceases to be a positive norm, and $\mathcal{L}_0$ cannot serve as a positive-definite diagonal preconditioner on that three-fold domain.

### Answer to T10 (TRANSFER)

From $w_E(k)_{\mathrm{lo}} |\hat{v}^*_k| \le \|v^*\|_E \le 4 \times 10^{-10}$, the continuation error on mode $k$ satisfies $|\hat{\eta}^*_k - \hat{\tilde{\eta}}_k| \le (4 \times 10^{-10}) / 5 = 8 \times 10^{-11}$. By the reverse triangle inequality, $|\hat{\eta}^*_k| \ge 3 \times 10^{-7} - 8 \times 10^{-11} = 2.9992 \times 10^{-7} > 0$, proving strictly that harmonic $k$ is nonzero in the exact continuum equilibrium.

### Answer to T11 (TRANSFER)

Because $q_{\mathrm{glob},\pm} = 0.21 \ll 1$ and Tier 3 low-mode norms are $0.015 \ll 1$, neither the bulk slab Neumann solver nor physical low-mode linear stability failed; only the conservative scalar Tier 1 high-frequency majorant at $K_N = 10$ exceeded $1$ (due to replacing directional output frequency by the isotropic floor $\mu_- \ge k_0 / 2$). Raising the finite Tier 2 and Tier 3 cutoff $K_N$ above $10$ or using an anisotropic high-frequency pseudodifferential symbol bound directly targets $\kappa_{\mathrm{tail}}$ without changing the physical problem.

### Answer to T12 (TRANSFER)

First, $g_L r_{\mathrm{lean}} = (5 \times 10^6)(2.5 \times 10^{-10}) = 1.25 \times 10^{-3} = 1/800$, so $K_{\mathrm{lip}} = 4/5 + 1/800 = 641/800 = 0.80125 < 1$. Next, $g_\delta / r_{\mathrm{lean}} = (2 \times 10^{-11}) / (2.5 \times 10^{-10}) = 2/25 = 128/1600$, so $T_{\mathrm{self}} / r_{\mathrm{lean}} = 128/1600 + 1280/1600 + 1/1600 = 1409/1600 = 0.880625 < 1$. Both strict inequalities ($< 1$) hold, so Banach contraction closes on the closed ball of radius $r_{\mathrm{lean}}$.

## Part 6. Complete 72-Passage Sequential Reading Index

Use this complete directory to jump from any topic or manuscript line interval directly to the corresponding walkthrough (`Passage 1` through `Passage 72`) in the Complete Reading Companion and Interleaved Reading Companion:

1. **Abstract and central existence question at explicit wall amplitudes** (Opening abstract of the paper, manuscript lines 87-89.)
2. **Grad's conjecture, 2026 smooth counterexamples, and stepped-pressure history** (Section 1 opening historical survey, manuscript lines 93-97.)
3. **The prescribed-wall forward problem and why transverse shear removes small divisors** (Section 1 forward-problem statement and qualitative versus quantitative framing, manuscript lines 99-103.)
4. **Why flat-center contraction saturates early and witness centering gains over two thousand fold** (Section 1 quantitative gap, flat-center baseline, and three-track overview, manuscript lines 105-107.)
5. **Toroidal coordinates, two-helicity wall, vacuum potentials, and stellarator symmetry** (Section 1.1 governing sharp-boundary vacuum equilibrium system, manuscript lines 109-149.)
6. **Theorem 1.1: straight solid-core three-dimensional equilibria at two wall amplitudes** (Section 1.2 opening setup and Theorem 1.1, manuscript lines 151-172.)
7. **Theorem 1.2: weakly curved Euclidean toroidal shell equilibrium with four nonzero harmonics** (Section 1.2 statement of Theorem 1.2, manuscript lines 174-183.)
8. **Remark 1.3: genuine three-dimensionality, pointwise accuracy, discrete symmetry, and Shafranov shift** (Section 1.2 Remark 1.3 and Figure 1 pointer, manuscript lines 185-193.)
9. **Theorem 1.4 and Remark 1.5: global flat-interface linear coercivity floors and boundary regularity** (Section 1.2 statement of Theorem 1.4 and Remark 1.5, manuscript lines 195-207.)
10. **Section 1.3: physical scope, Kruskal-Shafranov kink cutoff, and verification trust boundary** (Section 1.3 scope bullets and paper roadmap, manuscript lines 209-216.)
11. **Section 2.1: log-radial harmonic coordinate pull-back onto fixed annular slabs** (Section 2.1 log-radial coordinate transformation and divergence-form Laplace equation, manuscript lines 218-245.)
12. **Proposition 2.1: exact curved-torus Piola divergence identities without dropped terms** (Section 2.1 Proposition 2.1 and its complete proof, manuscript lines 247-282.)
13. **Zero-curvature first-order cancellation and density passage from finite profiles to the contraction ball** (Section 2.1 post-Piola cancellation and Banach-space extension, manuscript lines 284-288.)
14. **Pulled-back conormal boundary conditions, solid-core matching, and surface pressure quotient** (Section 2.1 boundary conditions and surface pressure-jump formula, manuscript lines 290-316.)
15. **Section 2.2: Wiener-Sobolev algebras, tamed tail weights, bulk space, and energy-adapted norm** (Section 2.2 function-space definitions and norm equivalence, manuscript lines 318-341.)
16. **Figure 1: curved toroidal shell geometry and certified harmonic separation above error bounds** (Section 2.2 Figure 1 TikZ schematic and logarithmic bar chart, manuscript lines 343-409.)
17. **Section 3 opening: flat-interface linearized symbol and sharp-boundary energy principle** (Section 3 opening derivation of the diagonal flat-cylinder symbol, manuscript lines 411-421.)
18. **Lemma 3.1: Riccati barrier upper bound on the outer-annulus Dirichlet-to-Neumann eigenvalue** (Section 3 Lemma 3.1 and its Riccati comparison proof, manuscript lines 423-436.)
19. **Lemma 3.2 statement: solid-core Bessel bounds, Amos lower barrier, and boundary-to-bulk constant** (Section 3 statement of Lemma 3.2, manuscript lines 438-451.)
20. **Proof of Lemma 3.2: asymptotic Riccati barriers from the axis and energy integration by parts** (Section 3 proof of Lemma 3.2, manuscript lines 453-475.)
21. **Lemma 3.3 and completeness of E: shell-core bounds and two-sided norm equivalence** (Section 3 Lemma 3.3, its proof, and the upper symbol bound paragraph, manuscript lines 477-494.)
22. **Lemma 3.4: infinite-tail coercivity floor from transverse shear and exhaustive lattice sweep** (Section 3 Lemma 3.4, its proof, and the exhaustive sweep summary, manuscript lines 496-520.)
23. **Table 1: certified straight-cylinder global coercivity floors across four configurations** (Section 3 Table 1 summarizing certified coercivity sweeps, manuscript lines 522-537.)
24. **Section 4.1 and Lemma 4.1 statement: whole-annulus harmonic-extension derivative bounds** (Section 4.1 frequency conventions and statement of Lemma 4.1, manuscript lines 539-562.)
25. **Proof of Lemma 4.1: Green-function integration by parts and two-branch comparison** (Section 4.1 proof of Lemma 4.1, manuscript lines 564-587.)
26. **Lemma 4.2 statement: exponential decay of outer-half values and derivatives** (Section 4.1 statement of Lemma 4.2, manuscript lines 589-608.)
27. **Proof of Lemma 4.2: midpoint barrier sub-problem and three-factor monotonicity** (Section 4.1 proof of Lemma 4.2, manuscript lines 610-625.)
28. **Section 4.2, Lemma 4.3, and Remark 4.4: opposite-face attenuation and why the inner slab needs its own constant** (Section 4.2 Lemma 4.3, its proof, and Remark 4.4, manuscript lines 627-651.)
29. **Section 4.3 and Proposition 4.5 statement: Bochner elliptic regularity, interface traces, and face-to-bulk bounds** (Section 4.3 statement of Proposition 4.5, manuscript lines 653-689.)
30. **Proof of Proposition 4.5: Bochner identity, cutoff weight functions, and Robin lifting** (Section 4.3 proof of Proposition 4.5, manuscript lines 691-721.)
31. **Lemma 4.6: inner core-face trace inequalities at the auxiliary radius one half** (Section 4.3 Lemma 4.6 and its proof, manuscript lines 723-758.)
32. **Section 5 opening: preconditioned Newton-Kantorovich map and Banach contraction closure** (Section 5 opening setup of the Newton-Kantorovich operator and closure inequalities, manuscript lines 760-776.)
33. **Section 5.1: main-versus-high witness split and three-tier exhaustive mode partition** (Section 5.1 single-beat/multi-beat split and Tier 1, Tier 2, Tier 3 architecture, manuscript lines 778-786.)
34. **Table 2: nine monotone scalar majorant groups certifying the infinite tail at cutoff ten** (Section 5.1 Table 2 itemizing Tier 1 tail monotonicity, manuscript lines 788-811.)
35. **Figure 2: exhaustive three-tier mode map on the canonical half-lattice for the curved torus** (Section 5.1 Figure 2 plotting all 308 low modes and the Tier 1 boundary semicircle, manuscript lines 813-868.)
36. **Section 5.2: full-pressure quotient rule and six-term linearized surface defect decomposition** (Section 5.2 exact linearized surface defect decomposition, manuscript lines 870-882.)
37. **Lemma 5.1: exact four-channel surface trace deviation and common axial-field cancellation** (Section 5.2 Lemma 5.1, its proof, and assembly link, manuscript lines 884-905.)
38. **Section 5.3 opening: outward-rounded interval subtraction rules and positivity audit** (Section 5.3 opening paragraph on interval rounding and denominator positivity checks, manuscript lines 907-911.)
39. **Three extension scales, unit-E column conversion, and toroidal curvature weight accounting** (Section 5.3 normalization conventions and pre-proposition definitions, manuscript lines 912-917.)
40. **Proposition 5.2: seven cancellation-free positive remainder identities for multi-beat bounds** (Section 5.3 Proposition 5.2 and its proof, manuscript lines 919-966.)
41. **Section 5.4 opening: witness Chebyshev-Wiener majorants, main/high splits, and full versus working norms** (Section 5.4 opening assembly rules and witness majorant definitions, manuscript lines 968-1004.)
42. **Section 5.4 part (i) first half: global bulk-boundary perturbation ratios and binary64 threshold comparison** (Section 5.4 paragraph (i) metric perturbation majorants and global Neumann ratio, manuscript lines 1006-1036.)
43. **Section 5.4 part (i) second half: a posteriori witness potential error and surface pressure residual** (Section 5.4 paragraph (i) witness potential error and residual bound, manuscript lines 1038-1054.)
44. **Section 5.4 part (ii) forcing majorants: single-beat outer-half split and positive multi-beat remainders** (Section 5.4 paragraph (ii) coefficient-derivative and forcing majorants, manuscript lines 1056-1103.)
45. **Section 5.4 part (ii) potential correction: split Neumann ratios, opposite-face decay, and trace bounds** (Section 5.4 paragraph (ii) split Neumann ratios and potential-correction bounds, manuscript lines 1105-1159.)
46. **Section 5.4 part (ii) surface assembly: cancellation-free column bound and Tier 1 and Tier 2 evaluation** (Section 5.4 paragraph (ii) surface terms, column bound, and Tier 1/Tier 2 specialization, manuscript lines 1161-1200.)
47. **Section 5.4 part (iii): Tier 3 exact linearized BVP routing and master contraction constant** (Section 5.4 paragraph (iii) Tier 3 replacement and assembly of $\kappa_0$, manuscript lines 1202-1215.)
48. **Section 5.4 part (iv) opening: guard-set majorant enlargement and uniform ball-invertibility check** (Section 5.4 paragraph (iv) enlarged guard-set majorants and $q_{\mathrm{ball},\pm}$, manuscript lines 1217-1234.)
49. **Lemma 5.3 statement: well-posed bulk-boundary reduction and real-analyticity on the guard set** (Section 5.4 statement of Lemma 5.3, manuscript lines 1236-1249.)
50. **Proof of Lemma 5.3: Bochner-Phillips and Grochenig Wiener lemmas for Banach-algebra analyticity** (Section 5.4 complete proof of Lemma 5.3, manuscript lines 1251-1261.)
51. **Section 5.4 part (iv) bulk derivatives: first and second Frechet derivative majorants of slab operators** (Section 5.4 paragraph (iv) first and second bulk operator derivative bounds, manuscript lines 1263-1306.)
52. **Section 5.4 part (iv) ball assembly: potential derivative bounds and Lipschitz constants for T and pressure** (Section 5.4 paragraph (iv) boundary derivatives, $M_{\phi_0, \phi_1, \phi_2}$, $L_{\Delta p}$, $L_2$, and $\Delta p_{\mathrm{lo}}(r)$, manuscript lines 1307-1347.)
53. **Section 5.4 part (v): trial radius, guard inequality, rational gate handoff, and nested ball inclusion** (Section 5.4 paragraph (v) closure inequalities and relation between $r_E$, $r_{E,\mathrm{1B}}$, and $r_{\mathrm{lean}}$, manuscript lines 1349-1359.)
54. **Proposition 5.4 statement: upgrading sequence-space fixed points to classical smooth equilibria** (Section 5.4 statement of Proposition 5.4, manuscript lines 1361-1370.)
55. **Proof of Proposition 5.4: Holder series bounds, Weyl harmonicity, and solid-core Bessel gluing across the axis** (Section 5.4 complete proof of Proposition 5.4, manuscript lines 1372-1397.)
56. **Corollary 5.5 and final QED: uniqueness of weak potentials and synthesis of Theorems 1.1 and 1.2** (Section 5.4 Corollary 5.5, its proof, and final proof of Theorems 1.1 and 1.2, manuscript lines 1399-1407.)
57. **Section 6.1: division of labor and shared analytical boundary across the three verification tracks** (Section 6.1 roles of Track 1A, Track 1B, Track 2, and Track 3, manuscript lines 1409-1415.)
58. **Section 6.2: the 31 cross-track rational gates, eight zero-Mathlib Lean 4 modules, and axiom audit** (Section 6.2 cross-track gate contract and Lean 4 formalization architecture, manuscript lines 1417-1423.)
59. **Section 6.3 and Table 3: primary certified 192-bit MPFR bounds and exact rational Lean 4 closures** (Section 6.3 narrative and Table 3 primary results, manuscript lines 1425-1457.)
60. **Table 4: intermediate analytic-to-code contract, ball guards, and mode nonvanishing triples** (Section 6.3 Table 4 intermediate audit quantities and mode triples, manuscript lines 1459-1489.)
61. **Table 5: Track 1A exact-rational flat-center baseline and why uncentered contraction saturates** (Section 6.3 Table 5 flat-center quantitative-IFT baseline, manuscript lines 1491-1507.)
62. **Section 6.4: four interval-enclosure invariants, three external audits, and ten-minute clean replay** (Section 6.4 numerical trust boundary, external sanity audits, and clean replay timings, manuscript lines 1509-1515.)
63. **Section 7: concluding remarks, the Tier 1 tail bottleneck, roadmap to compact tori, and Lean 4 CAP context** (Section 7 summary, analytical bottleneck analysis, open extensions, and formalization comparison, manuscript lines 1517-1523.)
64. **Acknowledgments, funding independence, conflict of interest, and author contributions** (Back-matter Acknowledgments and Author Declarations (Conflict of Interest and Author Contributions), manuscript lines 1525-1537.)
65. **Author declaration on generative AI tools and deterministic data provenance** (Author Declarations subsection on Use of generative AI tools, manuscript lines 1539-1547.)
66. **Data availability statement: cryptographic SHA-256 digests and Zenodo archive** (Data availability statement immediately preceding the appendices, manuscript lines 1549-1551.)
67. **Appendix A narrative: exact base-ten rational witness storage, parsing without floats, and SHA-256 pins** (Appendix A opening explanation and SHA-256 witness inventory, manuscript lines 1556-1570.)
68. **Table 6: complete exact rational cosine coefficients of all three interface witnesses** (Appendix A Table 6 verbatim 30-mode rational witness table, manuscript lines 1572-1614.)
69. **Appendix B opening and Table 7: theorem-to-code correspondence across all three tracks** (Appendix B introduction, Table 7 theorem-to-code map, and bridge to symbol tables, manuscript lines 1616-1646.)
70. **Table 8: symbol-to-variable dictionary part one covering witness majorants and starting residual** (Appendix B Table 8 mapping Section 5 witness majorants and $\delta_0$ variables across Track 2 and Track 1B, manuscript lines 1648-1681.)
71. **Table 9: symbol-to-variable dictionary part two covering the Tier 1 and Tier 2 column bound** (Appendix B Table 9 mapping all symbols of the column bound across Track 2 and Track 1B, manuscript lines 1683-1722.)
72. **Table 10: symbol-to-variable dictionary part three covering tier drivers, Tier 3, ball constants, gates, and Lean 4 remainders** (Appendix B Table 10 final symbol-to-code table closing the manuscript body before References, manuscript lines 1724-1757.)
