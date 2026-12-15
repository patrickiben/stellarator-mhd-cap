# Complete Reading Companion: Explicit Three-Dimensional Sharp-Boundary MHD Equilibria

**What this companion is.** This reading book walks sequentially through every paragraph, definition, lemma, proposition, theorem, proof, figure, table, declaration, and appendix of *Computer-assisted existence and local uniqueness of explicit three-dimensional sharp-boundary MHD equilibria* by Patrick Iben. The paper adapts the multi-track computer-assisted proof architecture of the author's numerically certified $G_2$-holonomy existence proof (for a metric of full $G_2$ holonomy on a closed Joyce manifold at $a = 1/300$, public Zenodo kit) directly to three-dimensional free-boundary plasma physics. This companion is written for mathematically curious readers, plasma theorists, and graduate students who want both the rigorous analytical roadmap and the concrete physical intuition behind every step of the computer-assisted proof.

**How the 72 passages are organized.** In this Markdown source, passages are numbered sequentially from `P01` through `P72` (`Passage 1` through `Passage 72` in the typeset books) and cover every substantive line of the 1,764-line LaTeX manuscript in exact reading order (excluding only the LaTeX package preamble, `\maketitle`, `\appendix` switch, and bibliography command). Every passage follows the same six-part structure: **Where we are** gives the exact section and manuscript line range; **What the passage is doing** states the precise mathematical role; **In ordinary language** explains the mechanism from first principles, defining technical terms on first appearance; **Evidence status** records the exact epistemic footing; **Do not accidentally conclude** flags tempting misreadings; and **Try it** provides a short worked calculation with an explicit `Answer:` so you can test every key step with pencil and paper.

**Evidence classes.** Each passage carries one of five honest evidence labels matching the source passage and never promoting stronger certainty than the manuscript proves: `ANALYTIC` (deductive mathematical theorems, proofs, and certified interval/rational deductions), `DEFINITION` (exact geometric coordinates, spaces, norms, and rational contraction-center definitions), `MEASURED - DATED` (cryptographic archive digests, external sanity audits, and dated wall-clock replay measurements), `INTERPRETIVE` (bottleneck comparisons, heuristic scaling intuition, and open extensions), and `SCOPE` (explicit verification boundaries, author/tool disclosures, and code-to-symbol maps).

**Global scope boundaries and nonclaims.** Across every section of this companion, keep four fundamental boundaries of the manuscript in view:
- Certifying a static sharp-boundary magnetohydrodynamic equilibrium or a positive flat-cylinder linear coercivity floor on one prescribed period does not prove dynamical plasma stability or nonlinear equilibrium existence at compact aspect ratio.
- In both straight-cylinder and curved-torus theorems, coercivity and local uniqueness hold only within the zero-mean stellarator-symmetric class on the prescribed axial or single-field-period domain and do not hold for longer-period Kruskal-Shafranov external kink subharmonics.
- The certified vacuum equilibria carry a net toroidal surface current sheet with fixed poloidal and toroidal magnetic circulations rather than zero net toroidal current, fixed rotational transform, or shaping-generated rotational transform.
- The standalone Lean 4 package kernel-checks the post-differentiation algebraic identities, the exact rational gate inequalities, and the abstract Banach fixed-point deduction, while the continuum ordinary differential equation, Bochner regularity, and Chebyshev-Fourier residual enclosures rest on the outward-rounded C11/MPFR and float-free dyadic Python certifiers across a typed hypothesis interface.

## Abstract

### P01. Abstract and central existence question at explicit wall amplitudes

**Where we are:** Opening abstract of the paper, manuscript lines 87-89.

**What the passage is doing:** States the sharp-boundary magnetohydrodynamic free-boundary forward problem inside a prescribed two-helicity conducting wall of amplitude $\epsilon$, contrasts qualitative implicit-function-theorem existence near a circular cylinder with constructive computer-assisted Newton-Kantorovich proofs at explicit rational Fourier profiles, and summarizes the certified radii ($2 \times 10^{-11}$, $7.5 \times 10^{-10}$, and $7 \times 10^{-10}$), positive pressure jump ($\ge 1/8 - 2 \times 10^{-6}$), nonvanishing three-dimensional harmonics, and three-track verification.

**In ordinary language:** A stellarator twists its magnetic field in three dimensions to hold hot gas. Inside a fixed metal shell, hot inner plasma pushes against an outer magnetic space. A free boundary is a surface whose shape is unknown until forces balance. Outer magnetic push must match inner gas and magnetic push at every point. A pressure jump is a sharp step in push across the surface. A current sheet is a thin layer of current flowing along the surface. Basic calculus says a solution exists for some tiny unnamed shell ripple. Yet basic calculus gives no tested ripple size and no error bar. This paper asks if true shapes exist at named ripples with strict bounds. A contraction is a rule that pulls nearby shape guesses closer at each step. Around three explicit fraction profiles, a computer-checked contraction proves one true surface exists nearby. Two cases are straight tubes at ripples $10^{-4}$ and $2 \times 10^{-4}$. One case is a large ring shell of aspect ratio $10^4$ with $5000$ periods. In each case, the pressure jump stays near $1/8$ and key three-dimensional waves cannot vanish. Two separate programs check the bounds, and Lean 4 checks the contraction logic.

**Evidence status:** ANALYTIC. Summarizes the main computer-assisted existence, local uniqueness, pressure-jump, and harmonic-separation theorems proved in the paper.

**Do not accidentally conclude:** Do not read the abstract as claiming global uniqueness among all conceivable surfaces far outside the certified radii $2 \times 10^{-11}$, $7.5 \times 10^{-10}$, and $7 \times 10^{-10}$. Also do not assume that proving a static equilibrium at small wall ripple $\epsilon \le 2 \times 10^{-4}$ proves dynamical plasma stability or compact-torus existence, and do not confuse these prescribed-wall current-carrying equilibria with the smooth 2026 counterexamples that construct the domain together with a continuous field.

**Try it:** Check the abstract's pressure-jump floor: compute $1/8 - 2 \times 10^{-6}$ in decimal form and verify that it matches the lower bound $0.124998$ reported for the second and third cases. Answer: $1/8 = 0.125$, so $0.125 - 0.000002 = 0.124998 > 0$.

## Section 1. Introduction, main theorems, and scope

### P02. Grad's conjecture, 2026 smooth counterexamples, and stepped-pressure history

**Where we are:** Section 1 opening historical survey, manuscript lines 93-97.

**What the passage is doing:** Reviews Grad's smooth-pressure resonance obstruction, Lortz's zero-transform reflection equilibria, the 2026 smooth non-symmetric counterexamples (including Lean 4 certified cyclic-symmetry solutions, closed-form families, knot domains, and pressureless fields), and the stepped-pressure sharp-boundary literature from Bruno and Laurence and Enciso, Luque, and Peralta-Salas to MRxMHD, SPEC, SPECTRE, and Hamilton-Jacobi nonexistence criteria.

**In ordinary language:** For decades, researchers asked whether a three-dimensional torus can hold smooth plasma pressure without continuous symmetry. When pressure changes smoothly across magnetic layers, rational field loops can trigger singular currents. Those resonant currents block naive smooth solutions in most three-dimensional shapes. In 2026, several authors built smooth non-symmetric solutions, including exact formulas and one checked in Lean 4. However, those smooth examples build the outer boundary shape along with the field. They do not let an engineer pick a fixed metal wall in advance. They also have no sharp pressure step and no current layer on an interface. A second tradition puts all pressure steps onto sharp surfaces that carry sheet currents. Bruno and Laurence proved sharp-boundary solutions exist for tiny unnamed wall twists using KAM theory. Enciso, Luque, and Peralta-Salas later built sharp-boundary states far from round symmetry. Yet both proofs start from a chosen inner core and build the outer surface last. Thus neither proof solves the problem inside a fixed conducting shell given up front. Meanwhile, numerical codes show stepped surfaces can break when wall ripples grow too large.

**Evidence status:** INTERPRETIVE. Synthesizes prior mathematical and computational literature to situate the prescribed-wall forward sharp-boundary problem without claiming priority over smooth counterexamples.

**Do not accidentally conclude:** Do not conclude that the 2026 smooth counterexamples solve the prescribed-wall sharp-boundary free-boundary problem, or conversely that this paper constructs a smooth-pressure counterexample to Grad's original conjecture. Also do not treat the outward constructions of Bruno and Laurence or Enciso, Luque, and Peralta-Salas as prescribing the outer conducting wall in advance.

**Try it:** Contrast the boundary input and output of Bruno and Laurence's outward construction against a prescribed-wall forward problem. Answer: Bruno and Laurence prescribe an innermost interface and construct the outer bounding torus as an output, whereas the forward problem prescribes the outer conducting wall and solves for the interior free boundary.

### P03. The prescribed-wall forward problem and why transverse shear removes small divisors

**Where we are:** Section 1 forward-problem statement and qualitative versus quantitative framing, manuscript lines 99-103.

**What the passage is doing:** Defines the prescribed-wall forward sharp-boundary problem with fixed circulations and zero-mean log-radius normalization, explains why $B_{\theta,+} > 0$ and $B_{\theta,-} = 0$ with $B_{z,\pm} > 0$ make the flat linearized operator $D_0$ an elliptic isomorphism without KAM small divisors on short periods, notes the four-fold longer $(-1,1)$ kink counterexample, and summarizes the certified quantitative radii ($r_{\mathrm{lean}} \le 7.5 \times 10^{-10}$), pressure jump ($\ge 0.124998$), and mode floor ($|\hat{\eta}^*_{2,1}| \ge 9.59493 \times 10^{-5}$).

**In ordinary language:** In the forward problem, the outer metal wall comes first. We fix the rippled shell and fix the magnetic loop strengths on both sides. Then we solve for the unknown dividing surface inside that shell. Fixing the mean log-radius selects one member of the family, and the pressure jump comes out with it. Transverse shear means the inner and outer field lines cross at an angle. Here the inner field runs straight along the tube while the outer field spirals. Because the two directions cross, rippling the surface bends at least one field. On a short period, that bending makes the flat linear operator cleanly invertible. No resonant KAM small divisors appear, even when the outer twist ratio is rational. Still, crossed fields alone do not save every tube length. On a tube four times longer, the flat stiffness at wave $(-1,1)$ turns negative. A rational witness is a test shape written with exact whole-number fractions. For three wall setups with ripple up to $2 \times 10^{-4}$, we center on a rational witness. One true surface lies within $7.5 \times 10^{-10}$, with pressure jump at least $0.124998$.

**Evidence status:** ANALYTIC. States the forward boundary-value formulation, its elliptic linearization mechanism on kink-free periods, and the headline quantitative bounds proved in the main sections.

**Do not accidentally conclude:** Do not conclude that transverse shear alone guarantees linear invertibility on arbitrarily long cylinders or full tori; on a cylinder four times longer, the flat symbol at mode $(-1,1)$ turns negative. Also do not claim that the proof invokes the qualitative implicit function theorem near $(0,0)$ or proves joint $C^1$ differentiability in $(\eta, \epsilon)$.

**Try it:** Given $|\hat{\eta}^*_{2,1}| \ge 9.59493 \times 10^{-5}$ and certified ball radius $r_{\mathrm{lean}} \le 7.5 \times 10^{-10}$, compute the rough ratio $(9.59493 \times 10^{-5}) / (7.5 \times 10^{-10})$ to see how many ball radii separate that mode scale from zero. Answer: $(9.59493 \times 10^{-5}) / (7.5 \times 10^{-10}) \approx 1.28 \times 10^5$, over one hundred thousand ball radii.

### P04. Why flat-center contraction saturates early and witness centering gains over two thousand fold

**Where we are:** Section 1 quantitative gap, flat-center baseline, and three-track overview, manuscript lines 105-107.

**What the passage is doing:** Explains why a Banach contraction centered at the flat interface $\tilde{\eta} = 0$ cannot separate three-dimensional harmonics from zero and closes only up to $\epsilon = 1/(2.175 \times 10^7) \approx 4.6 \times 10^{-8}$ in Track 2 (failing at $1/(2.15 \times 10^7)$ against $r_{\mathrm{guard}} = 10^{-5}$) and $\epsilon = 2.5 \times 10^{-8}$ in Track 1A, whereas witness-centered contraction reaches $\epsilon = 10^{-4}$ and $2 \times 10^{-4}$ (factors of $2{,}175$ and $4{,}350$) across straight cylinders and the $R_0/r_1 = 10{,}000$, $N_{\mathrm{fp}} = 5{,}000$ toroidal shell.

**In ordinary language:** Why not center the proof at the round cylinder $\tilde{\eta} = 0$? First, any ball around zero contains zero itself. So a flat-centered ball can never prove that a three-dimensional wave is nonzero. Second, at a round tube the force mismatch starts as big as the wall ripple. Thus the ball radius must exceed the wall ripple and hits the domain guard early. Centered at zero, the primary C certifier closes at ripple $1/(2.175 \times 10^7) \approx 4.6 \times 10^{-8}$. It fails at $1/(2.15 \times 10^7)$ because its ball crosses the guard radius $10^{-5}$. Exact-rational flat-center code reaches $2.5 \times 10^{-8}$. Centering instead on a sharp computed witness cuts the starting mismatch to near $10^{-12}$. That shift raises the certified straight-tube ripple to $10^{-4}$ and $2 \times 10^{-4}$. Those are gains of $2175$ and $4350$ over the flat-center run. At the same time, the certified error radii shrink to $2 \times 10^{-11}$, $7.5 \times 10^{-10}$, and $7 \times 10^{-10}$. In interval arithmetic, the code tracks strict low and high bounds around each number. Two independent programs certify the bounds, and Lean 4 checks the algebra and fixed-point step.

**Evidence status:** ANALYTIC. Reports verified flat-center and witness-centered certificate thresholds and states the local scope of uniqueness within the certified radii.

**Do not accidentally conclude:** Do not misstate $\epsilon \le 2 \times 10^{-4}$ ($0.02\%$ to $0.04\%$ wall modulation) as a large-amplitude SPEC island-breakup regime or a currentless $O(\epsilon^2)$ rotational-transform stellarator; physically it remains small-amplitude and net-current. Also do not claim uniqueness outside the balls of radius $2 \times 10^{-11}$, $7.5 \times 10^{-10}$, and $7 \times 10^{-10}$.

**Try it:** Verify the two amplitude-gain factors reported in line 107 by dividing $\epsilon = 10^{-4}$ and $\epsilon = 2 \times 10^{-4}$ by the flat-center Track 2 threshold $\epsilon_{\mathrm{flat}} = 1/(2.175 \times 10^7)$. Answer: $10^{-4} / (1 / 2.175 \times 10^7) = 10^{-4} \times 2.175 \times 10^7 = 2175$, and $(2 \times 10^{-4}) \times 2.175 \times 10^7 = 4350$.

### P05. Toroidal coordinates, two-helicity wall, vacuum potentials, and stellarator symmetry

**Where we are:** Section 1.1 governing sharp-boundary vacuum equilibrium system, manuscript lines 109-149.

**What the passage is doing:** Fixes normalized geometric scales ($r_1 = 1$, $r_2 = 2$, $r_0 = 1/2$, $R_{\mathrm{eff}} = 2$), defines the Euclidean toroidal embedding $\mathbf{X}(R,\theta,\phi)$ with metric factor $\rho = 1 + \kappa R \cos\theta$ ($\kappa = 1/R_0$), prescribes the two-helicity wall $w_{\mathrm{wall}} = \epsilon_1\cos(2\theta+\phi) + \epsilon_2\cos(-3\theta+2\phi)$ of determinant $7$, writes the even-cosine interface $\eta$ and odd-sine potentials $\Phi_\pm$ at $(B_{\theta,+}, B_{z,+}, B_{\theta,-}, B_{z,-}) = (1/2, 2, 0, 2)$, states the free-boundary Laplace-Neumann-pressure system, and explains units and Dewar-Hudson symmetry.

**In ordinary language:** To write clean equations, we set up coordinates around a tube or a ring. We measure lengths in units of the reference plasma radius $1$. The outer metal wall sits near radius $2$, and the inner reference core has radius $1/2$. Each repeating period along the axis or ring has length scale $2$. Curvature zero gives a straight tube, while positive curvature bends it into a three-dimensional ring. The outer wall combines two spiral waves with mode pairs $(2,1)$ and $(-3,2)$. Their mode matrix has determinant $7$, so no rotation or single spiral leaves both waves unchanged. Both regions carry curl-free magnetic fields written as gradients of harmonic potentials plus fixed loops. Outside, the loop strengths are $1/2$ around the short way and $2$ along the long way. Inside, only the long-way loop strength $2$ is present, creating a surface current sheet. Field lines slide tangent to every boundary, and magnetic push steps by a constant across the interface. Stellarator symmetry means flipping both angles leaves the shape fixed and reverses the field. Thus the shape uses cosines, potential ripples use sines, and mean zero fixes the pressure step.

**Evidence status:** DEFINITION. Defines the geometric coordinates, prescribed two-helicity wall, circulation parameters, free-boundary partial differential equations, units, and symmetry class.

**Do not accidentally conclude:** Do not treat $\Delta p$ as an independently prescribed input parameter alongside fixed circulations and zero-mean log-radius $\hat{\eta}_{0,0} = 0$; fixing the circulations and zero mean determines $\Delta p$ as part of the solution. Also do not confuse fixed poloidal circulation $2\pi r_1 B_{\theta,+}$ with zero net toroidal current; the jump from $B_{\theta,-} = 0$ to $B_{\theta,+} = 1/2$ produces a net toroidal current sheet $I_{\mathrm{tor}} = 2\pi r_1 B_{\theta,+}$.

**Try it:** Compute the $2 \times 2$ determinant of the wall mode matrix with rows $(2, 1)$ and $(-3, 2)$, and compute the unperturbed flat-state pressure jump $\Delta p = \frac{1}{2}(B_{\theta,+}^2 + B_{z,+}^2 - B_{z,-}^2)$ at $(B_{\theta,+}, B_{z,+}, B_{z,-}) = (1/2, 2, 2)$ and $r_1 = 1$, $\eta_0 = 0$. Answer: $\det = 2 \cdot 2 - 1 \cdot (-3) = 4 + 3 = 7 \neq 0$, and $\Delta p = \frac{1}{2}((1/2)^2 + 2^2 - 2^2) = 1/8 = 0.125$.

### P06. Theorem 1.1: straight solid-core three-dimensional equilibria at two wall amplitudes

**Where we are:** Section 1.2 opening setup and Theorem 1.1, manuscript lines 151-172.

**What the passage is doing:** Introduces the energy-adapted Banach space $E = (\ell^1_{3/2,\mathrm{even}}, \|\cdot\|_E)$ and nested balls $r_{\mathrm{lean}} < r_E$, then states Theorem 1.1 proving existence, local uniqueness in $B_{r_E}(0)$, $C^{1,1/2}(\mathbb{T}^2)$ interface regularity, classical bulk solvability, positive pressure jump, and mode separation around 12-mode rational witnesses $\tilde{\eta}^{(1\mathrm{a})}$ at $\epsilon = 10^{-4}$ ($r_{\mathrm{lean}} = 2 \times 10^{-11}$) and $\tilde{\eta}^{(1\mathrm{b})}$ at $\epsilon = 2 \times 10^{-4}$ ($r_{\mathrm{lean}} = 7.5 \times 10^{-10}$).

**In ordinary language:** This first main theorem proves two equilibria in a straight tube filled down to its center line. Shapes live in an energy-weighted space where high wave numbers pay a strong penalty. That weight ensures every surface in the space has a smooth, continuous slope. Each proof checks a rational sub-ball inside a slightly wider real contraction ball. Both balls trap the exact same fixed point. In part (a), the wall ripple is $10^{-4}$, moving the outer wall outward by at most $4.0004 \times 10^{-4}$. Around a 12-mode fraction profile, one true surface sits within distance $2 \times 10^{-11}$. No other symmetric solution exists out to distance $2.1107 \times 10^{-11}$. Its pressure jump is at least $0.124999$, and waves $(2,1)$ and $(-3,2)$ stay well above zero. In part (b), doubling the wall ripple to $2 \times 10^{-4}$ roughly doubles both main waves. One true surface sits within distance $7.5 \times 10^{-10}$ and is unique out to $1.2858 \times 10^{-9}$. Its pressure jump stays at least $0.124998$. Because both spiral waves stay nonzero, both true surfaces are genuinely three-dimensional. Inside both regions, the magnetic potentials solve Laplace's equation cleanly up to the wall.

**Evidence status:** ANALYTIC. Main straight-cylinder theorem established by continuum estimates together with outward-rounded C11/MPFR, dyadic Python, and Lean 4 verification.

**Do not accidentally conclude:** Do not extend Theorem 1.1 automatically to a continuous curve of amplitudes $\epsilon \in (0, 2 \times 10^{-4}]$; the certificates verify the two discrete amplitudes $\epsilon = 10^{-4}$ and $\epsilon = 2 \times 10^{-4}$. Also do not claim uniqueness among non-symmetric shapes, nonzero-mean log-radii, or axial periods longer than $2\pi R_{\mathrm{eff}}$.

**Try it:** Verify the lower bound on $|\hat{\eta}^*_{-3,2}|$ in Theorem 1.1(a): subtract the maximum certified mode error $9.326 \times 10^{-12}$ from the rational witness amplitude $q_{-3,2}^{(1\mathrm{a})} = 1.74439240256224686 \times 10^{-5}$ and compare against $1.74439 \times 10^{-5}$. Answer: $1.74439240256 \times 10^{-5} - 0.000009326 \times 10^{-5} \approx 1.74439147 \times 10^{-5} > 1.74439 \times 10^{-5} > 0$.

### P07. Theorem 1.2: weakly curved Euclidean toroidal shell equilibrium with four nonzero harmonics

**Where we are:** Section 1.2 statement of Theorem 1.2, manuscript lines 174-183.

**What the passage is doing:** States Theorem 1.2 for a weakly curved Euclidean $\mathbb{R}^3$ toroidal shell at $\kappa = 1/R_0 = 10^{-4}$ ($R_0 = 10{,}000$, $N_{\mathrm{fp}} = 5{,}000$, $R_{\mathrm{eff}} = 2$), nested conducting inner torus $r_0 = 1/2$, outer wall $r_2 = 2$ with $\epsilon_1 = \epsilon_2 = 10^{-4}$, and 30-mode rational witness $\tilde{\eta}^{(2)}$, certifying existence and local uniqueness within $r_{\mathrm{lean}} = 7 \times 10^{-10}$ (unique in $r_E \in [9.7193 \times 10^{-10}, 9.7194 \times 10^{-10}]$), $\Delta p(\eta^*) \ge 0.124998$, and four strictly nonzero harmonics $(2,1)$, $(-3,2)$, $(1,0)$, and $(1,1)$.

**In ordinary language:** Next we bend the tube into a closed ring in three-dimensional space. The ring has major radius $10000$ and minor plasma radius near $1$. Around the full ring sit $5000$ identical repeating periods, each with length scale $2$. A smooth conducting inner ring at minor radius $1/2$ bounds the plasma on the inside. That inner ring keeps the domain away from the axis and gives a clean inner wall. At wall ripple $10^{-4}$, we center the proof on a 30-mode fraction profile. Exactly one symmetric balancing surface lies within distance $7 \times 10^{-10}$, and uniqueness holds out to $9.7193 \times 10^{-10}$. Its pressure jump is at least $0.124998$. Bending the ring creates two physical shape features absent in a straight tube. First, ring geometry pushes the plasma outward, exciting mode $(1,0)$ above $2.13625 \times 10^{-4}$. Second, curvature mixes with the $(2,1)$ wall spiral to excite sideband $(1,1)$ above $1.29372 \times 10^{-8}$. Even that tiny $10^{-8}$ sideband is over seventy times larger than its error bound $1.715 \times 10^{-10}$. Thus all four named modes are certified nonzero, and the magnetic fields stay smooth inside each curved shell. This proves a true three-dimensional equilibrium exists in curved space.

**Evidence status:** ANALYTIC. Main curved Euclidean toroidal-shell theorem proved by the curved Piola, Bochner, and three-tier contraction framework and verified across all three tracks.

**Do not accidentally conclude:** Do not describe Theorem 1.2 as a solid-core torus without an inner conductor or as a compact-aspect-ratio stellarator; here $R_0/r_1 = 10000$ and a conducting inner torus sits at $r_0 = 1/2$. Also do not claim uniqueness or stability against full-torus perturbations that break the $5000$-field-period symmetry.

**Try it:** Check the certified nonvanishing of the tiny curvature-helicity sideband $(1,1)$ in Theorem 1.2: subtract the certified error bound $1.715 \times 10^{-10}$ from $|q_{1,1}^{(2)}| = 1.31087028058308140 \times 10^{-8}$. Answer: $1.310870 \times 10^{-8} - 0.017150 \times 10^{-8} = 1.29372 \times 10^{-8} > 0$, matching line 181.

### P08. Remark 1.3: genuine three-dimensionality, pointwise accuracy, discrete symmetry, and Shafranov shift

**Where we are:** Section 1.2 Remark 1.3 and Figure 1 pointer, manuscript lines 185-193.

**What the passage is doing:** Deduces four direct corollaries of the two existence theorems: (1) absence of any continuous translation symmetry in $(\theta,\phi)$ because $\det\begin{psmallmatrix}2&1\\-3&2\end{psmallmatrix} = 7 \neq 0$; (2) uniform pointwise log-radius accuracy $\sup_{\mathbb{T}^2}|\eta^* - \tilde{\eta}| \le (2/3)^{3/2} r_{\mathrm{lean}}/c_{\min}$ ($2.69 \times 10^{-10}$, $1.01 \times 10^{-8}$, and $8.85 \times 10^{-9}$); (3) discrete dihedral symmetry of order $2 N_{\mathrm{fp}} = 10{,}000$ in the curved ring; and (4) agreement of $\hat{\eta}^*_{1,0}$ with the classical first-order Shafranov shift $(3/4 + 2\ln 2)\times 10^{-4} = 2.136294 \times 10^{-4}$ within $4.124 \times 10^{-9}$.

**In ordinary language:** This remark turns abstract norm bounds into four clear physical takeaways. First, why can no hidden continuous symmetry exist? Any continuous slide in the two angles would trap all active waves on one straight line through $(0,0)$. Modes $(2,1)$ and $(-3,2)$ are both certified nonzero and have determinant $7$. Two independent vectors cannot lie on one line, so no continuous rotational or spiral symmetry survives. Second, how close is the true surface at an actual point in space? Using the stiffness floor $0.040558$ or $0.043066$, we convert the weighted norm bound into a pointwise gap. Across all three cases, the true log-radius matches the printed witness everywhere within about $10^{-8}$ or better. The tightest case agrees pointwise within $2.69 \times 10^{-10}$. Third, ruling out continuous symmetry still leaves rich discrete symmetry. Rotating the ring by one of its $5000$ periods or flipping it half a turn preserves the state. Together those moves form a discrete dihedral group of size $10000$. Fourth, the certified $(1,0)$ outward shift matches textbook Shafranov theory $(3/4 + 2\ln 2)\times 10^{-4}$ within $4.124 \times 10^{-9}$. That clean match confirms that our computer certificate captures real toroidal hoop physics.

**Evidence status:** ANALYTIC. Proves direct algebraic and norm-embedding corollaries of the main existence and coercivity theorems and compares the certified $(1,0)$ shift with the closed-form first-order Shafranov formula.

**Do not accidentally conclude:** Do not claim that the curved equilibrium has a trivial Euclidean symmetry group; admitting field-reversing half-turns, its discrete symmetry group contains the dihedral group of order $2 N_{\mathrm{fp}} = 10000$, and only continuous symmetries are excluded.

**Try it:** Evaluate the analytical first-order Shafranov shift coefficient $(3/4 + 2\ln 2) \times 10^{-4}$ using $\ln 2 \approx 0.69314718$ and compare it with $q_{1,0}^{(2)} = 2.136294117 \times 10^{-4}$. Answer: $0.75 + 2(0.69314718) = 2.13629436$, so $(3/4 + 2\ln 2)\times 10^{-4} \approx 2.13629436 \times 10^{-4}$, differing from $q_{1,0}^{(2)}$ by only $2.4 \times 10^{-11}$, well inside $4.124 \times 10^{-9}$.

### P09. Theorem 1.4 and Remark 1.5: global flat-interface linear coercivity floors and boundary regularity

**Where we are:** Section 1.2 statement of Theorem 1.4 and Remark 1.5, manuscript lines 195-207.

**What the passage is doing:** States Theorem 1.4 certifying global positive lower bounds $c_{\min} = \inf_{(m,n)\neq(0,0)} d(m,n)/(1+k_{\mathrm{tot}})$ on the straight-cylinder linearized flat-interface symbol across four parameter sets: (1) compact solid-core ($c_{\min} \ge 0.040558$, worst $(-3,1)$), (2) high-$\beta$ solid-core ($\beta = 15.06\%$, $c_{\min} \ge 0.035739$), (3) moderate axial scale ($R_{\mathrm{eff}} = 5$, $\iota_+ = 5/6$, $c_{\min} \ge 0.006989$, worst $(-2,1)$), and (4) shell-core reference symbol ($c_{\min} \ge 0.043066$), followed by Remark 1.5 on $C^{1,1/2}$ classical solvability and oblique Schauder regularity.

**In ordinary language:** To solve the nonlinear shape problem, the flat round tube must resist every wave ripple. Coercivity means every wave ripple on the surface feels a positive restoring stiffness. Here we divide each mode stiffness by one plus its total wave size. Then we check the lowest ratio across all nonzero whole-number mode pairs. Four straight-tube test setups are certified. Setup (1) is the solid-core case at pressure share $5.88\%$, with floor $0.040558$ at mode $(-3,1)$. Setup (2) sets the inner field to $19/10$ and raises the pressure share to $15.06\%$. Its floor stays above $0.035739$. Setup (3) stretches the tube scale to $5$ with twist $5/6$. Its linear floor is $0.006989$ at mode $(-2,1)$. Setup (4) puts an inner shell at radius $1/2$ and gives floor $0.043066$. The code does not print a worst mode for setup (4). A short closing note links series bounds back to smooth shapes. Each true surface has smooth continuous slopes everywhere on the torus. Standard boundary theory also makes the magnetic fields continuous right up to every wall. That step turns abstract sequence bounds into real physical force balance.

**Evidence status:** ANALYTIC. Linear spectral theorem certified over all $(m,n) \in \mathbb{Z}^2 \setminus \{(0,0)\}$ by analytic tail bounds plus outward-rounded finite sweeps, paired with classical regularity remarks.

**Do not accidentally conclude:** Do not confuse Configuration (2) ($B_{z,-} = 19/10 \neq B_{z,+}$) or Configuration (3) ($R_{\mathrm{eff}} = 5$) of Theorem 1.4 with full nonlinear equilibrium proofs; both are linear flat-cylinder symbol floors, and the nonlinear proofs require $R_{\mathrm{eff}} \le 2$ and $B_{z,+} = B_{z,-}$. Also note that for Configuration (4), the public kit does not print the minimizing mode.

**Try it:** Compute the reference-field exterior rotational transform $\iota_+ = R_{\mathrm{eff}} B_{\theta,+} / (r_1 B_{z,+})$ for Configuration (1) ($r_1 = 1, R_{\mathrm{eff}} = 2, B_{\theta,+} = 1/2, B_{z,+} = 2$) and Configuration (3) ($r_1 = 1, R_{\mathrm{eff}} = 5, B_{\theta,+} = 1/3, B_{z,+} = 2$). Answer: Configuration (1) gives $\iota_+ = 2(1/2)/(1 \cdot 2) = 1/2$, and Configuration (3) gives $\iota_+ = 5(1/3)/(1 \cdot 2) = 5/6$.

### P10. Section 1.3: physical scope, Kruskal-Shafranov kink cutoff, and verification trust boundary

**Where we are:** Section 1.3 scope bullets and paper roadmap, manuscript lines 209-216.

**What the passage is doing:** Documents the physical and computational boundaries of the paper: net-current vacuum model ($I_{\mathrm{tor}} = 2\pi r_1 B_{\theta,+}$), analytical proof that four-fold longer cylinders ($k_n = 1/8$) make the flat symbol negative ($d_{\mathrm{solid}}(-1, 1/8) < -1/12 < 0$ and $d_{\mathrm{phys}}(-1, 1/8) < -1/24 < 0$ at $n_{\mathrm{tor}} = 1{,}250$), requirement $B_{z,+} = B_{z,-}$, stabilization of $(1,0)$ by the conducting wall, division of labor across 192-bit C11/MPFR, 256-bit dyadic Python, and Lean 4, trusted computing base, and paper organization.

**In ordinary language:** This section draws clear boundary lines around both the physics and the computer proof. First, why must we restrict to one short axial period or one $5000$-period sector? Because a plasma column carrying net surface current acts like a screw pinch. If we make the straight tube four times longer, wave number $1/8$ becomes legal. At poloidal mode $-1$, that long wave barely bends the outer spiral field. Surface magnetic push wins, dropping the stiffness symbol below $-1/12$ in the solid tube and below $-1/24$ in the ring shell. By the energy principle, the full unconstrained ring with edge safety factor $4 \times 10^{-4}$ is kink-unstable outside the symmetric sector. Also, without the metal wall at radius $2$, a rigid sideways shift $(1,0)$ would have zero stiffness. Second, the software boundary is stated honestly. Both 192-bit C code and float-free 256-bit Python code check the continuum bounds with outward rounding. Floating-point guesses never count until certified afterward. Lean 4 checks the algebra, the 31 hand-copied gate fractions, and the fixed-point theorem from typed hypotheses.

**Evidence status:** SCOPE. Explicitly delimits the physical model, sector restriction, linear kink instability outside the symmetric period, wall stabilization, and computational trusted-base assumptions.

**Do not accidentally conclude:** Do not claim that Lean 4 verifies the C compiler, GMP/MPFR library, CPython integer runtime, or continuum ODE and Bochner estimates, or that the 31 gate rationals are linked automatically without manual copying across C, Python, and Lean. Also do not claim full-torus MHD stability for the curved equilibrium, whose full-torus safety factor is $4 \times 10^{-4} < 1$.

**Try it:** Verify the exact analytical kink upper bound $d_{\mathrm{solid}}(-1, k_n = 1/8) < -1/12$ from line 212: at $m = -1, k_n = 1/8, r_1 = 1, B_{\theta,+} = 1/2, B_{z,\pm} = 2$, compute $w_+ = -1(1/2) + (1/8)(2)$, $w_- = (1/8)(2)$, and $(w_+^2)/(3/5) + (w_-^2)/1 - B_{\theta,+}^2$. Answer: $w_+ = -1/4$, $w_- = 1/4$, so $(1/16)/(3/5) + (1/16)/1 - 1/4 = 5/48 + 3/48 - 12/48 = -4/48 = -1/12 < 0$.

## Section 2. Log-radial Piola pull-back and function spaces

### P11. Section 2.1: log-radial harmonic coordinate pull-back onto fixed annular slabs

**Where we are:** Section 2.1 log-radial coordinate transformation and divergence-form Laplace equation, manuscript lines 218-245.

**What the passage is doing:** Defines the fixed log-radial slabs $A_+ = [0, S]$ and $A_- = [-S, 0]$ ($S = \ln 2$), extends the unknown interface $\eta$ into $A_\pm$ via the linear elliptic equation $L_0 h_\pm = (\partial_s^2 + \partial_\theta^2 + e^{2s} R_{\mathrm{eff}}^{-2}\partial_\phi^2) h_\pm = 0$ matching $\eta$ at $s = 0$, $w_{\mathrm{wall}}$ at $s = S$, and $0$ at $s = -S$, defines the multiplicative pull-back $R = \exp(s + h_\pm)$ with Jacobian factor $J = 1 + h_s > 0$, and writes $\Delta_{\mathbb{R}^3}\Phi_\pm = 0$ in exact divergence form $\mathcal{L}(h)u = f_{\mathrm{curv}}(h)$.

**In ordinary language:** In a free-boundary problem, changing our surface guess moves the spatial region itself. Comparing two fields on two different regions directly is clumsy. A Piola pull-back rewrites a moving-domain equation on a fixed flat slab. Here we map both regions onto fixed slabs of thickness $\ln 2$ using two smart ideas. First, we write minor radius as an exponential $e^{s + h}$ instead of a plain sum. When we take radial derivatives of an exponential, the radius pulls out cleanly in front. Every $1/R$ factor in the cylindrical or ring geometry cancels out with zero singular division. Second, how should we extend the surface ripple $\eta$ across the slab thickness? Instead of a stiff straight-line ramp, we solve a clean flat Laplace-like equation $L_0 h = 0$ inside each slab. At $s = 0$ the shift $h$ matches the unknown interface $\eta$. At the outer wall it matches the fixed wall ripple, and at the inner core face it vanishes. This smooth harmonic extension keeps derivatives controlled and sets up an exact first-order cancellation in the transformed Laplace equation.

**Evidence status:** ANALYTIC. Derives the exact multiplicative log-radial coordinate transformation and divergence-form pulled-back Laplace operator on $A_\pm \times \mathbb{T}^2$.

**Do not accidentally conclude:** Do not assume $f_{\mathrm{curv}}(h) = B_{\theta,\pm}\kappa e^{s+h} J \sin\theta$ is nonzero in the inner plasma region $A_-$; because $B_{\theta,-} = 0$ and $\Delta_{\mathbb{R}^3}(R_{\mathrm{eff}}\phi) = 0$ identically even when $\kappa > 0$, $f_{\mathrm{curv}}(h)$ vanishes identically on $A_-$. Also do not forget the positivity requirement $J = 1 + h_s > 0$ and $\rho > 0$ needed for $R = e^{s+h}$ to remain a valid coordinate map.

**Try it:** Check the boundary radii of the unperturbed slabs ($h_\pm \equiv 0$, $w_{\mathrm{wall}} \equiv 0$, $S = \ln 2$) under $R(s) = e^s$ at $s = -S$, $s = 0$, and $s = +S$. Answer: $R(-\ln 2) = e^{-\ln 2} = 1/2 = r_0$, $R(0) = e^0 = 1 = r_1$, and $R(\ln 2) = e^{\ln 2} = 2 = r_2$.

### P12. Proposition 2.1: exact curved-torus Piola divergence identities without dropped terms

**Where we are:** Section 2.1 Proposition 2.1 and its complete proof, manuscript lines 247-282.

**What the passage is doing:** States and proves Proposition 2.1 establishing three exact divergence identities for the pulled-back metric tensor $a_{ij}$ at any $C^2$ diffeomorphism with $J = 1 + h_s > 0$ and $\rho > 0$: $\partial_s a_{s\theta} + \partial_\theta a_{\theta\theta} = -\kappa e^{s+h} J \sin\theta$, $\partial_s a_{s\phi} + \partial_\phi a_{\phi\phi} = 0$, and an explicit quadratic-plus-curvature formula for $D_s(h) = \partial_s a_{ss} + \partial_\theta a_{s\theta} + \partial_\phi a_{s\phi}$ free of third derivatives or uncancelled $1/\rho^2$ proliferations.

**In ordinary language:** To test how well a trial field solves the transformed equation, the code expands the divergence sum. Expanding that sum blindly with product and quotient rules makes dozens of tangled terms. Bounding each small piece alone with triangle bounds would lose key cancellations and ruin the proof. This result works out the three column sums of the metric matrix by hand first. Something striking happens in the long-way $\phi$ column. Even on a bent ring with a bumpy surface, its divergence sum equals zero everywhere! The mixed second slopes cancel out, and the ring-factor slopes cancel term for term. Next, the short-way $\theta$ column sum drops down to one clean sine term from ring bending. In a straight tube, that second column sum is zero as well. Last, the radial column sum turns into $-1/J$ times a sum of five second slopes of $h$, plus two ring terms. No third slopes show up at all. And no loose $1/\rho^2$ gaps survive to blow up the computer bounds.

**Evidence status:** ANALYTIC. Exact differential-algebraic identity proved directly by calculus and checked at the post-differentiation polynomial level in Lean 4.

**Do not accidentally conclude:** Do not treat Proposition 2.1 as a small-$\kappa$ or small-$h$ Taylor approximation that drops higher-order terms in $\kappa$ or $h$; all three identities hold identically for every $C^2$ function $h$ satisfying $J = 1 + h_s > 0$ and $\rho = 1 + \kappa e^{s+h}\cos\theta > 0$.

**Try it:** Verify the exact cancellation $-(\partial_s q)h_\phi + (\partial_\phi q)J = 0$ from line 275 using $\partial_s q = J(2 - \rho^{-1}\kappa e^{s+h}\cos\theta)q$ and $\partial_\phi q = h_\phi(2 - \rho^{-1}\kappa e^{s+h}\cos\theta)q$. Answer: Multiplying the first by $-h_\phi$ and the second by $J$ gives $-J h_\phi(2 - \rho^{-1}\kappa e^{s+h}\cos\theta)q + h_\phi J(2 - \rho^{-1}\kappa e^{s+h}\cos\theta)q = 0$ identically.

### P13. Zero-curvature first-order cancellation and density passage from finite profiles to the contraction ball

**Where we are:** Section 2.1 post-Piola cancellation and Banach-space extension, manuscript lines 284-288.

**What the passage is doing:** Shows that because $L_0 h = 0$, splitting $a_{ij} = (a_{ij} - a_{ij}^{(0)}) + a_{ij}^{(0)}$ cancels the entire $O(h)$ first-derivative term in $D_s(h)$ when $\kappa = 0$ (leaving $D_s(h) = O(h^2)$ plus $O(\kappa)$ curvature terms), defines the bulk spaces $\ell^1_0(\mathbb{Z}^2; C^0(A_\pm))$ and $\ell^1_0(\mathbb{Z}^2; L^2(A_\pm))$ with mixed submultiplicativity, proves componentwise $L^2(A_\pm)$ bounds ($2\sqrt{2}\,\omega^{3/2}$, $\sqrt{2}\,\omega^{3/2}$, $4\sqrt{2}\,\omega^{3/2}$ on $A_+$; $\omega^{3/2}$ on $A_-$) on the five second derivatives $\mathcal{D}_2 h_\pm$, and passes the Piola expansion by density to all $\eta \in \ell^1_{3/2,\mathrm{even}}$.

**In ordinary language:** Why did we extend the surface ripple into each slab using the flat harmonic rule? This passage shows the payoff. In a straight tube, plugging the flat metric values into the radial divergence sum gives zero! So the whole first-order part of the second-slope term drops out cleanly. Only quadratic terms and explicit ring bending remain. Next, we solve a subtle smoothness puzzle. Surfaces in our working space have continuous first slopes, not continuous second slopes everywhere. Yet the expanded Laplace equation multiplies second slopes of the shift by first slopes of the potential. How do we bound those products for every surface in our error ball? A Banach algebra is a space where a product norm never exceeds the multiplied norms. Here we sum radial peak sizes across all waves for smooth factors. And we sum radial square-integrals across all waves for second slopes. Multiplying a peak-bounded factor by a square-integral factor stays cleanly bounded. Each of the five second slopes is bounded component by component, so finite sums pass cleanly to the limit.

**Evidence status:** ANALYTIC. Proves exact $L_0 h = 0$ cancellation, mixed product estimates, componentwise $\mathcal{D}_2 h_\pm$ bounds, and density extension to $\ell^1_{3/2,\mathrm{even}}(\mathbb{Z}^2)$.

**Do not accidentally conclude:** Do not treat the five second-derivative factors ($2\sqrt{2}$, $\sqrt{2}$, $4\sqrt{2}$ on $A_+$ and $1$ on $A_-$) as a joint Euclidean tuple norm bound on all five components together; this passage proves and uses them strictly component by component.

**Try it:** Check why $a_{ss}^{(0)} h_{ss} + a_{\theta\theta}^{(0)} h_{\theta\theta} + a_{\phi\phi}^{(0)} h_{\phi\phi} = L_0 h = 0$ at $h = 0, \kappa = 0$ using $a_{ss}^{(0)} = 1$, $a_{\theta\theta}^{(0)} = 1$, $a_{\phi\phi}^{(0)} = e^{2s} R_{\mathrm{eff}}^{-2}$, and $a_{s\theta}^{(0)} = a_{s\phi}^{(0)} = 0$. Answer: Substituting those flat coefficients gives $1 \cdot h_{ss} + 1 \cdot h_{\theta\theta} + e^{2s} R_{\mathrm{eff}}^{-2} h_{\phi\phi} = L_0 h = 0$.

### P14. Pulled-back conormal boundary conditions, solid-core matching, and surface pressure quotient

**Where we are:** Section 2.1 boundary conditions and surface pressure-jump formula, manuscript lines 290-316.

**What the passage is doing:** Writes the pulled-back zero-flux boundary condition $a_{ss} u_s + a_{s\theta}(B_{\theta,\pm} + u_\theta) + a_{s\phi}(B_{z,\pm}R_{\mathrm{eff}} + u_\phi) = 0$ at $s = 0$ and $s = S$, contrasts the toroidal-shell condition $u_s(-S) = 0$ with the exact solid-core Bessel matching condition $J(-S)^{-1} u_s(-S) - \Lambda_{\mathrm{core}} u(-S) = 0$ at $R = r_0 = 1/2$, and eliminates $u_s|_{s=0}$ to obtain the exact rational surface pressure quotient $P(\eta, u(\eta)) = N/D = (G_1 + G_2 + G_3)/D$ and zero-mean operator $F(\eta) = \Pi_{\neq 0} P(\eta, u(\eta))$.

**In ordinary language:** Once the bulk equation lives on fixed slabs, we translate the boundary rules too. Magnetic field lines must slide tangent to the outer wall and the dividing surface. In slab coordinates, that zero-flux rule links the radial slope directly to the two angular slopes. At the inner slab face at radius $1/2$, the coordinate shift is zero. In the curved ring shell, a metal inner ring sits at radius $1/2$. There the radial potential slope simply equals zero. In the straight solid tube, plasma fills the whole core down to the center axis. Rather than pulling singular log coordinates to the axis, we stop the slab at radius $1/2$. At radius $1/2$, we match the slab field onto exact Bessel solutions inside the core disk. Both full certifiers keep the exact uncommuted Jacobian factor on that core face. Next, at the dividing surface $s = 0$, the zero-flux rule eliminates both radial slopes completely! Plugging them out turns the pressure step into an exact fraction $N/D$ built purely from surface shapes and angular slopes.

**Evidence status:** ANALYTIC. Derives the exact pulled-back conormal boundary conditions, inner-core Bessel matching relation, and three-channel surface pressure quotient $P = (G_1 + G_2 + G_3)/D$.

**Do not accidentally conclude:** Do not assume Track 2 or Track 1B commutes $J(-S)$ past the nonlocal operator $\Lambda_{\mathrm{core}}$ at the solid core; only Track 1A used the commuted form (where $\Lambda_{\mathrm{core}}$ is diagonal), while Track 2 and Track 1B retain the exact conormal form $a_{ss}(-S)u_s(-S) - \Lambda_{\mathrm{core}}u(-S) = 0$.

**Try it:** Evaluate the pressure quotient $P = (G_1 + G_2 + G_3)/D$ at the flat unperturbed state $\eta \equiv 0, \kappa = 0, \tau_\pm = p_\pm = 0$ with $I = 1/2$ and $c = 2$. Answer: At $\eta = 0$ and $\tau_\pm = p_\pm = 0$, $D = 1$, $W_\pm = 0$, $G_2 = G_3 = 0$, and $G_1 = \frac{1}{2} e^0 (I^2 - 0) = \frac{1}{2}(1/4) = 1/8$, giving $P = 1/8$.

### P15. Section 2.2: Wiener-Sobolev algebras, tamed tail weights, bulk space, and energy-adapted norm

**Where we are:** Section 2.2 function-space definitions and norm equivalence, manuscript lines 318-341.

**What the passage is doing:** Defines the physical wavenumber $k_0(m,n) = \sqrt{m^2 + (n/R_{\mathrm{eff}})^2} \ge 1/2$ and weight $\omega = 1 + k_0$, the submultiplicative Wiener-Sobolev surface algebras $\ell^1_r(\mathbb{Z}^2)$ ($r \in [0,1]$), the tamed weight $w_{\mathrm{tame}}(k; K_N) = \sqrt{1 + |k|/(1+K_N)}$ satisfying $\sqrt{\omega(k_{\mathrm{out}})/\omega(k_{\mathrm{in}})} \le w_{\mathrm{tame}}(k_{\mathrm{out}} - k_{\mathrm{in}}; K_N)$ for all $|k_{\mathrm{in}}| \ge K_N = 10$ (including $|k_{\mathrm{out}}| \ge 27/4$), the bulk space $B_0$, and the energy-adapted space $(E, \|\cdot\|_E)$ on which $D_0^{-1} : \ell^1_{1/2,\mathrm{even}} \to E$ is an exact isometry.

**In ordinary language:** Picking the right ruler for infinite wave sums makes the contraction sharp. First, we measure surface functions by summing wave sizes weighted by $(1 + k_0)^r$. Whenever $r$ lies between $0$ and $1$, multiplying two functions keeps that sum bounded by the product of sums. Second, suppose a high incoming wave at $k_0 \ge 10$ beats against a low witness wave. The output wave has a slightly shifted wave number, which can dip down to $27/4$. A tamed square-root weight at cutoff $10$ bounds that weight ratio cleanly for every output wave! No lower floor on the output wave is needed for the weight ratio bound. Third, we measure bulk potentials by summing radial energy integrals across all nonzero sine waves. Fourth, we define the custom shape norm $E$ using each mode's exact flat linear stiffness. Why build the flat stiffness right into the shape ruler? Because dividing by the flat linear operator then preserves distance with factor $1$! That exact match removes any extra preconditioning factor before the contraction check even begins. Thus every wave space fits its exact role in the proof.

**Evidence status:** DEFINITION. Defines the sequence, tamed, bulk, and energy-adapted Banach spaces and proves submultiplicativity, the tamed shift inequality, and the exact isometry property of $D_0^{-1}$.

**Do not accidentally conclude:** Do not apply submultiplicativity $\|f g\|_r \le \|f\|_r \|g\|_r$ with constant $1$ directly to $\ell^1_{3/2}(\mathbb{Z}^2)$; submultiplicativity with constant $1$ is used for $r \in [0, 1]$ (at $r = 0$ and $r = 1/2$), while $\eta \in \ell^1_{3/2}$ enters products through its derivatives in $\ell^1_{1/2}$. Also note that the tamed shift inequality requires $|k_{\mathrm{in}}| \ge K_N$ but imposes no lower floor on $|k_{\mathrm{out}}|$.

**Try it:** Evaluate the tamed weight $w_{\mathrm{tame}}((1,0); 10) = \sqrt{1 + |(1,0)|/(1 + 10)}$ for the toroidal curvature mode $(1,0)$ (which has $|(1,0)| = \sqrt{1^2 + 0^2} = 1$) and compare it against the untamed $\ell^1_{1/2}$ weight $\sqrt{\omega(1,0)} = \sqrt{1 + 1} = \sqrt{2}$. Answer: $w_{\mathrm{tame}}((1,0); 10) = \sqrt{1 + 1/11} = \sqrt{12/11} \approx 1.0445$, much tighter than $\sqrt{2} \approx 1.4142$.

### P16. Figure 1: curved toroidal shell geometry and certified harmonic separation above error bounds

**Where we are:** Section 2.2 Figure 1 TikZ schematic and logarithmic bar chart, manuscript lines 343-409.

**What the passage is doing:** Presents Figure 1 for the curved toroidal-shell equilibrium ($\kappa = \epsilon = 10^{-4}$, $r_0 = 1/2$): panel (a) depicts a schematic poloidal cross-section ($Z = R\sin\theta$ versus $R\cos\theta$) with exaggerated shaping showing the inner core $\Gamma_{\mathrm{core}}$, free interface $\Gamma_\eta$ in $\Omega_- / \Omega_+$, and dashed two-helicity wall $\Gamma_w$; panel (b) plots certified lower bounds on $|\hat{\eta}^*_{m,n}|$ against certified maximum continuation errors $r_E/w_E(m,n)$ across $(1,0)$, $(2,1)$, $(-3,2)$, and $(1,1)$.

**In ordinary language:** This two-panel figure gives an immediate visual picture of the curved ring theorem. Panel (a) slices across the ring at one angle to show three nested curves. In the center sits the solid gray inner conducting ring at minor radius $1/2$. Outside sits the dashed blue metal wall near radius $2$, carrying its mixed spiral ripples. Between them floats the red plasma boundary near radius $1$, shifted slightly outward to the right. That outward shift is the toroidal Shafranov shift caused by bending the tube into a ring. The caption notes clearly that panel (a) exaggerates the tiny $10^{-4}$ shifts so the eye can see them. Panel (b) plots real certified bounds on a logarithmic vertical axis. For each of the four key modes $(1,0)$, $(2,1)$, $(-3,2)$, and $(1,1)$, two bars stand side by side. The solid teal bar shows the guaranteed minimum size of that wave in the true equilibrium. The hatched red bar shows the maximum possible continuation error. In all four pairs, the teal signal bar towers far above its red error bar.

**Evidence status:** ANALYTIC. Displays a labeled geometric schematic alongside exact certified lower-bound and upper-error data from the curved toroidal-shell certificate.

**Do not accidentally conclude:** Do not measure physical aspect ratio or ripple amplitude by ruler off panel (a) of the figure; panel (a) is explicitly an exaggerated schematic cross-section, whereas panel (b) plots the actual certified numerical bounds of the curved equilibrium.

**Try it:** From the plotted coordinates in lines 391-400, compute the safety factor (signal lower bound divided by max error) for the smallest certified harmonic $(1,1)$, where signal is $1.29372 \times 10^{-8}$ and max error is $1.715 \times 10^{-10}$. Answer: $(1.29372 \times 10^{-8}) / (1.715 \times 10^{-10}) \approx 75.4$, so even the fourth harmonic exceeds its error bar by more than a factor of seventy-five.

## Section 3. Spectral coercivity and Riccati comparison lemmas

### P17. Section 3 opening: flat-interface linearized symbol and sharp-boundary energy principle

**Where we are:** Section 3 opening derivation of the diagonal flat-cylinder symbol, manuscript lines 411-421.

**What the passage is doing:** Defines the radial potential $V(s) = m^2 + k_n^2 r_1^2 e^{2s}$ ($0 \le V'(s) \le 2 V(s)$) and the diagonal flat-interface linearized pressure-balance symbol $d(m,n) = w_+^2 / \lambda_+^{\mathrm{DN}} + w_-^2 / \lambda_-^{\mathrm{DN}} - B_{\theta,+}^2 / r_1$ with directional wave projections $w_+ = (m/r_1)B_{\theta,+} + k_n B_{z,+}$ and $w_- = k_n B_{z,-}$, identifying $d(m,n)$ with the Fourier symbol of the classical Kruskal-Schwarzschild and Bernstein-Frieman-Kruskal-Kulsrud second-variation energy $\delta W$.

**In ordinary language:** Now we study what happens when we gently ripple a perfectly round cylinder. Because a round tube looks the same at every angle, different Fourier wave pairs never mix! The flat linear force-balance rule is diagonal, multiplying each wave pair by one stiffness number. What sets the sign and size of that stiffness number? A Dirichlet-to-Neumann map sends a boundary value to its normal slope at that wall. Each wave pair has one positive normal-slope eigenvalue outside and one positive normal-slope eigenvalue inside. In the stiffness formula, two positive terms compete against one negative surface term. The two positive terms divide the squared field projections by those outer and inner slope eigenvalues. Physically, they measure the magnetic energy required to bend the outer and inner field lines. The negative term comes from the $1/R$ drop-off of the outer short-way magnetic field. Where a bulge pokes outward, that outer field weakens slightly, trying to push the bulge farther out. Thus proving positive stiffness across all waves on one period also proves linear ideal-MHD stability on that period.

**Evidence status:** ANALYTIC. Connects the flat-interface linearized symbol $d(m,n)$ directly to the classical sharp-boundary hydromagnetic energy functional $\delta W$.

**Do not accidentally conclude:** Do not conclude that $d(m,n) > 0$ on the period $2\pi R_{\mathrm{eff}}$ implies linear ideal-MHD stability against perturbations of arbitrary axial wavelength; this passage specifies zero-mean perturbations with the period of the domain.

**Try it:** Verify the differential inequality $0 \le V'(s) \le 2 V(s)$ from line 413 for $V(s) = m^2 + k_n^2 r_1^2 e^{2s}$. Answer: Differentiating gives $V'(s) = 2 k_n^2 r_1^2 e^{2s} \ge 0$; since $m^2 \ge 0$, adding $2 m^2 \ge 0$ gives $V'(s) \le 2 m^2 + 2 k_n^2 r_1^2 e^{2s} = 2 V(s)$.

### P18. Lemma 3.1: Riccati barrier upper bound on the outer-annulus Dirichlet-to-Neumann eigenvalue

**Where we are:** Section 3 Lemma 3.1 and its Riccati comparison proof, manuscript lines 423-436.

**What the passage is doing:** States and proves Lemma 3.1 showing that for every $(m,n) \neq (0,0)$, the outer-annulus eigenvalue $\lambda_+^{\mathrm{DN}} = -u'(0)/(r_1 u(0))$ (where $u'' = V u$ on $[0, S]$ with $u(S) = 1, u'(S) = 0$) satisfies the universal upper bound $\lambda_+^{\mathrm{DN}} < k_{\mathrm{tot}} + 1/(2 r_1)$ by comparing the Riccati variable $y(s) = -u'(s)/u(s)$ against the barrier $b(s) = \sqrt{V(s)} + 1/2$.

**In ordinary language:** Remember that the outer slope eigenvalue sits in the bottom of the outer field-bending fraction. To prove a lower floor on stiffness across infinitely many high waves, we need an upper ceiling on that eigenvalue! Because the radial potential grows with $s$, the radial equation has modified Bessel solutions rather than plain exponentials. Instead of estimating Bessel ratios mode by mode forever, this lemma uses a short Riccati barrier proof. Set $y(s)$ equal to minus the slope divided by the height of the radial curve. That turns the second-order wave equation into a first-order slope rule $y' = y^2 - V(s)$. At the outer wall $s = S$, the slope vanishes, so $y(S) = 0$. Compare $y(s)$ moving inward from the wall against the simple barrier curve $\sqrt{V(s)} + 1/2$. At the outer wall, $0$ is strictly below the barrier. Could $y$ ever climb up and touch the barrier at some rightmost point $s_*$? At that touch point, the barrier slope is at most $\sqrt{V}$, while $y'$ equals $\sqrt{V} + 1/4$. That $1/4$ slope gap makes any crossing impossible!

**Evidence status:** ANALYTIC. Elementary continuum ODE comparison lemma proved by contradiction with zero numerical or asymptotic approximation.

**Do not accidentally conclude:** Do not confuse an upper bound on $\lambda_+^{\mathrm{DN}}$ with an upper bound on $d(m,n)$; because $\lambda_+^{\mathrm{DN}} > 0$ sits in the denominator of $w_+^2 / \lambda_+^{\mathrm{DN}}$, an upper bound on $\lambda_+^{\mathrm{DN}}$ gives a lower bound on $d(m,n)$.

**Try it:** Expand $b(s_*)^2 - V(s_*)$ for $b(s) = \sqrt{V(s)} + 1/2$ and verify the exact gap $y'(s_*) - b'(s_*) \ge 1/4$ using $b'(s_*) = V'(s_*)/(2\sqrt{V(s_*)}) \le \sqrt{V(s_*)}$. Answer: $(\sqrt{V} + 1/2)^2 - V = V + \sqrt{V} + 1/4 - V = \sqrt{V} + 1/4$; subtracting $b'(s_*) \le \sqrt{V}$ gives $y'(s_*) - b'(s_*) \ge 1/4 > 0$.

### P19. Lemma 3.2 statement: solid-core Bessel bounds, Amos lower barrier, and boundary-to-bulk constant

**Where we are:** Section 3 statement of Lemma 3.2, manuscript lines 438-451.

**What the passage is doing:** States Lemma 3.2 for the solid core $R \in (0, r_1]$ with modified Bessel function $I_{|m|}$: (1) $\lambda_-^{\mathrm{DN}} \le k_{\mathrm{tot}}$ (strictly when $n \neq 0$); (2) the Amos-type strict lower bound $x I_M'(x)/I_M(x) > \sqrt{(M+1)^2 + x^2} - 1$ for all integers $M = |m| \ge 0$ and $x > 0$; and (3) at $r_1 = 1$, $\lambda_-^{\mathrm{DN}} \ge \sqrt{k_0^2 + 1} - 1$ and the solid-core interface boundary-to-bulk Bochner bound $C_{\mathrm{bF,int}}(A_-, \mathrm{solid}) \le \sqrt{2(\sqrt{k_0^2 + 1} + 1)/(1 + k_0)}$.

**In ordinary language:** Inside the straight solid tube, plasma reaches all the way to the center axis. There is no hard inner ring at radius $1/2$; smoothness at the axis picks the modified Bessel curve. Its boundary slope ratio plays two opposite roles in our proof. So we need both an upper ceiling and a lower floor! First, to bound the flat surface stiffness from below, we need an upper ceiling on the inner slope ratio. Part (1) gives the clean ceiling where the inner slope ratio never exceeds the total wave number. Second, when we bound bulk energy on the inner slab from boundary flux data, we must divide by that same slope ratio! If the inner slope ratio could drift too close to zero at low waves, our bulk energy constant would blow up. Part (2) states a sharp Amos-type lower floor on the modified Bessel ratio for every non-negative whole order and every positive radius. Part (3) plugs that Bessel floor straight into an explicit square-root bound for the inner solid-core boundary-to-bulk energy constant.

**Evidence status:** ANALYTIC. States two-sided modified-Bessel DtN inequalities and the resulting inner solid-core boundary-to-bulk $H^2_s$ constant.

**Do not accidentally conclude:** Do not assume $\lambda_-^{\mathrm{DN}} < k_{\mathrm{tot}}$ holds strictly when $n = 0$; at pure poloidal modes $(m, 0)$ with $m \neq 0$, the inner harmonic mode is $R^{|m|}$, so $\lambda_-^{\mathrm{DN}} = |m|/r_1 = k_{\mathrm{tot}}$ is an exact equality.

**Try it:** Evaluate the lower bound $\sqrt{(M+1)^2 + x^2} - 1$ at $M = 1, x = 1/8$ (the kink test point where $|m| = 1, k_n = 1/8, r_1 = 1$) to verify why the kink check used $\lambda_-^{\mathrm{DN}} > 1$. Answer: At $M = 1, x = 1/8$, $\sqrt{(1+1)^2 + (1/8)^2} - 1 = \sqrt{4 + 1/64} - 1 > \sqrt{4} - 1 = 1$.

### P20. Proof of Lemma 3.2: asymptotic Riccati barriers from the axis and energy integration by parts

**Where we are:** Section 3 proof of Lemma 3.2, manuscript lines 453-475.

**What the passage is doing:** Proves all three parts of Lemma 3.2 from first principles without external special-function tables: uses the $x \to 0^+$ Taylor series $z(s) = M + x^2/(2(M+1)) - x^4/(8(M+1)^2(M+2)) + O(x^6)$ of $z = x I_M'(x)/I_M(x)$ solving $z' = V - z^2$ to establish $z < \sqrt{V}$ near $-\infty$ and rule out crossings for (1), compares $z$ against $L(s) = \sqrt{(M+1)^2 + x^2} - 1$ using $L' - (V - L^2) = -(\tilde{R} - (M+1))^2/\tilde{R} < 0$ for (2), and integrates $u'' = V u$ by parts on $[-S, 0]$ for (3).

**In ordinary language:** A computer-assisted proof should not lean on unproved handbook quotes when twenty lines of calculus prove the bound outright. Here we follow the log-radius $s$ all the way back toward minus infinity near the cylinder axis. As $s$ goes to minus infinity, the scaled radius $x$ shrinks toward zero. The Bessel ratio $z$ obeys the first-order Riccati equation $z' = V - z^2$. Near $x = 0$, the standard Bessel power series tells us how $z$ begins. Comparing that start with the upper curve $\sqrt{M^2 + x^2}$ shows $z$ begins strictly below it. Could $z$ ever cross that upper curve on its way outward? At a first touch, $z'$ would equal zero while the upper curve has positive slope, so crossing is impossible! Next, compare $z$ up to the $x^4$ term against the lower barrier $\sqrt{(M+1)^2 + x^2} - 1$. Because $(M+1)^2(M+2)$ exceeds $(M+1)^3$, $z$ begins strictly above the lower barrier near $x = 0$. And the barrier defect factors into a negative square, blocking any downward crossing too! Part (3) finishes by integrating the radial energy by parts across $[-S, 0]$.

**Evidence status:** ANALYTIC. Self-contained ODE and integration-by-parts proof requiring no external special-function axioms.

**Do not accidentally conclude:** Do not skip the $O(x^4)$ term when checking $z(s) > L(s)$ as $x \to 0^+$; both $z(s)$ and $L(s)$ match identically up to $M + x^2/(2(M+1))$, so the strict ordering near $x = 0^+$ comes specifically from the fourth-order denominator comparison $(M+1)^2(M+2) > (M+1)^3$.

**Try it:** Verify the algebraic identity $\tilde{R}^2 - (M+1)^2 - 2\tilde{R}(\tilde{R} - (M+1)) = -(\tilde{R} - (M+1))^2$ used in line 462. Answer: Factoring out $(\tilde{R} - (M+1))$ gives $(\tilde{R} - (M+1))[(\tilde{R} + M + 1) - 2\tilde{R}] = (\tilde{R} - (M+1))(-\tilde{R} + M + 1) = -(\tilde{R} - (M+1))^2$.

### P21. Lemma 3.3 and completeness of E: shell-core bounds and two-sided norm equivalence

**Where we are:** Section 3 Lemma 3.3, its proof, and the upper symbol bound paragraph, manuscript lines 477-494.

**What the passage is doing:** States and proves Lemma 3.3 bounding $\lambda_-^{\mathrm{shell}}$ on $[-S, 0]$ ($u'(-S) = 0$) from above by $k_{\mathrm{tot}}\tanh(r_1 k_{\mathrm{tot}} S) < k_{\mathrm{tot}}$ and from below at $r_1 = 1, S = \ln 2$ by $\max(\mu\tanh(\mu S), (k_0/\sqrt{2})\tanh(k_0 S / (2\sqrt{2})))$ with $\mu = \sqrt{m^2 + k_n^2/4} \ge k_0/2$, derives $C_{\mathrm{bF,int}}(A_-, \mathrm{shell})$, and proves the uniform upper bound $d(m,n) \le C_{\mathrm{up}}(1 + k_0)$ establishing completeness of $(E, \|\cdot\|_E)$.

**In ordinary language:** In the curved ring shell, a conducting inner ring sits at $s = -S$, where radius equals $1/2$. On that inner wall, the radial potential slope is zero instead of matching a solid-core Bessel curve. This lemma brackets the resulting shell slope ratio from both above and below. Across the inner slab $[-S, 0]$, the potential function $V(s)$ stays between its inner-wall floor $\mu^2$ and its interface ceiling $k_0^2$. Comparing the slope equation $z' = V - z^2$ against constant-frequency hyperbolic tangent curves immediately brackets the slope ratio. We also get a second lower floor by comparing on the outer half $[-S/2, 0]$, where $e^{2s} \ge 1/2$. Taking the stronger of the two lower floors sharpens the inner shell energy constant. Finally, the closing paragraph proves an upper ceiling on the flat stiffness symbol $d(m,n)$ itself. Using the lower floors on both outer and inner slope ratios, $d(m,n)$ never grows faster than a fixed multiple of $1 + k_0$. Sandwiching $d(m,n)$ both above and below proves that the energy space $E$ is a complete Banach space.

**Evidence status:** ANALYTIC. Proves exact two-sided Riccati comparison bounds for the shell core and establishes the upper symbol bound needed for Banach completeness of $E$.

**Do not accidentally conclude:** Do not overlook why the upper bound $d(m,n) \le C_{\mathrm{up}}(1 + k_0)$ is needed alongside coercivity $d(m,n) \ge c_{\min}(1 + k_0)$; lower coercivity alone gives $\|v\|_{3/2} \le C_{\mathrm{inv}}\|v\|_E$, whereas completeness of $(E, \|\cdot\|_E)$ and identification of $E$ with $\ell^1_{3/2,\mathrm{even}}$ require both inequalities.

**Try it:** Verify the exact evaluation $\tanh(\frac{1}{2}\ln 2) = 1/3$ used in line 494 to show $\lambda_+^{\mathrm{DN}} \ge k_0 / 3$ for $k_0 \ge 1/2, S = \ln 2$. Answer: Set $x = \frac{1}{2}\ln 2$, so $e^x = \sqrt{2}$ and $e^{-x} = 1/\sqrt{2}$; then $\tanh x = (e^{2x} - 1)/(e^{2x} + 1) = (2 - 1)/(2 + 1) = 1/3$.

### P22. Lemma 3.4: infinite-tail coercivity floor from transverse shear and exhaustive lattice sweep

**Where we are:** Section 3 Lemma 3.4, its proof, and the exhaustive sweep summary, manuscript lines 496-520.

**What the passage is doing:** States and proves Lemma 3.4 using the positive-definite $2 \times 2$ shear matrix $\mathcal{M}$ (smallest eigenvalue $\mu_{\min} > 0$ whenever $B_{\theta,+} > 0$ and $B_{z,-} > 0$) to establish $d(m,n) \ge \mu_{\min} k_{\mathrm{tot}}^2 / (k_{\mathrm{tot}} + a) - b$, the explicit Tier 1 tail floor $d(m,n)/(1+k_0) \ge c_{\mathrm{tail}}$ and forcing ratio $|w_\pm|/d(m,n) \le (\gamma_t\sqrt{\mu_{\min}})^{-1}$ on $k_0 \ge K_N$, and the quadratic parabola cutoff $P_{\mathrm{cut}}(K_{\mathrm{cut}}) \ge 0$, then explains how combining Lemma 3.4 with outward-rounded finite sweeps covers $100\%$ of $\mathbb{Z}^2 \setminus \{(0,0)\}$.

**In ordinary language:** A computer can check only a finite list of wave pairs one at a time. How do we guarantee that none of the infinitely many high waves ever loses stiffness? This lemma turns crossed magnetic fields into a uniform matrix floor! Write the sum of squared outer and inner field projections as a $2 \times 2$ quadratic form in the wave direction. Because the outer short-way field and inner long-way field are both positive, that $2 \times 2$ matrix has positive determinant! Its smaller eigenvalue $\mu_{\min}$ is therefore strictly positive. That guarantees field-bending energy grows at least like $\mu_{\min}$ times wave-number squared in every direction in the plane. No high-frequency direction can sneak along both fields at once! Next, plug in the universal upper ceilings on the outer and inner slope eigenvalues from our first three Riccati lemmas. That bounds stiffness from below by one clean increasing curve of wave number. Above cutoff $10$, one closed formula certifies the entire infinite tail at once, leaving only a few hundred low modes for direct outward-rounded computer checks.

**Evidence status:** ANALYTIC. Proves the uniform infinite-tail coercivity floor and forcing-to-symbol bound on $k_0 \ge K_N$ and documents the finite-plus-tail $100\%$ covering of $\mathbb{Z}^2 \setminus \{(0,0)\}$.

**Do not accidentally conclude:** Do not confuse the shear-matrix eigenvalue $\mu_{\min}$ of Lemma 3.4 with the Beltrami constant $\mu_{\mathrm{Bel}} = 0$ or with the radial ODE frequency floor $\mu = \inf \sqrt{V(s)}$ introduced in Section 4. Also note that $\det \mathcal{M} = B_{\theta,+}^2 B_{z,-}^2$ vanishes if either $B_{\theta,+} = 0$ or $B_{z,-} = 0$.

**Try it:** Compute $\det \mathcal{M}$ and $\operatorname{tr} \mathcal{M}$ for $\mathcal{M} = \begin{psmallmatrix} B_{\theta,+}^2 & B_{\theta,+} B_{z,+} \\ B_{\theta,+} B_{z,+} & B_{z,+}^2 + B_{z,-}^2 \end{psmallmatrix}$ at $(B_{\theta,+}, B_{z,+}, B_{z,-}) = (1/2, 2, 2)$. Answer: $\mathcal{M} = \begin{psmallmatrix} 1/4 & 1 \\ 1 & 8 \end{psmallmatrix}$, so $\det \mathcal{M} = (1/4)(8) - 1^2 = 2 - 1 = 1 > 0$ and $\operatorname{tr} \mathcal{M} = 1/4 + 8 = 33/4 = 8.25$.

### P23. Table 1: certified straight-cylinder global coercivity floors across four configurations

**Where we are:** Section 3 Table 1 summarizing certified coercivity sweeps, manuscript lines 522-537.

**What the passage is doing:** Tabulates the certified 192-bit outward-rounded MPFR Bessel and Wronskian-checked Picard-Taylor sweeps paired with Lemma 3.4 across all four configurations of Theorem 1.4: Compact solid-core ($104$ $n \ge 1$ modes at $K_{\mathrm{cut}} = 6$, worst $(-3,1)$, $c_{\min} \ge 0.040558$), High-$\beta$ solid-core ($144$ modes at $K_{\mathrm{cut}} = 7$, worst $(-3,1)$, $c_{\min} \ge 0.035739$), Moderate axial scale ($270$ modes at $K_{\mathrm{cut}} = 6$, worst $(-2,1)$, $c_{\min} \ge 0.006989$), and Shell-core ($314$ canonical modes at $K_N = 10$, `--` for worst mode, $c_{\min} \ge 0.043066$).

**In ordinary language:** This table puts exact audit numbers behind the four straight-tube stiffness floors. Reading the mode-count column carefully avoids an easy confusion! In the first three rows, the standalone sweep counts only modes with positive long-way wave index inside the cutoff circle. Those counts are $104$ at cutoff $6$, $144$ at cutoff $7$, and $270$ at cutoff $6$. Pure short-way modes with $n = 0$ are checked in a separate loop right beside that sweep. In the fourth row, stage one of the full contraction certifier sweeps every canonical half-lattice mode up to cutoff $10$. That wider sweep checks $314$ modes in total and certifies the shell floor $0.043066$. Notice why the worst mode sits at $(-3,1)$ when outer twist is $1/2$ and moves to $(-2,1)$ when outer twist is $5/6$. Those mode pairs sit right next to the line where outer field bending vanishes! Even there, the inner axial field and the conducting wall hold the total stiffness strictly positive across every single mode. Together with the analytic tail formula, these four sweeps cover every nonzero mode on the entire lattice.

**Evidence status:** ANALYTIC. Tabulates deterministic outward-rounded 192-bit MPFR certificate outputs (with row 1 and row 4 also cross-certified in 256-bit dyadic Python) paired with the analytic tail bound.

**Do not accidentally conclude:** Do not compare the $314$ mode count of row 4 directly against the $104$ mode count of row 1 as if both used the same cutoff or the same $n=0$ counting convention; row 1 counts $n \ge 1$ modes up to $K_{\mathrm{cut}} = 6$, whereas row 4 counts all canonical modes in $\Lambda_+$ up to $K_N = 10$.

**Try it:** Check proximity to the exterior shear-null line $m\iota_+ + n = 0$: evaluate $|m\iota_+ + n|$ at $(m,n) = (-2,1)$ and $(-3,1)$ for $\iota_+ = 1/2$, and at $(m,n) = (-2,1)$ for $\iota_+ = 5/6$. Answer: For $\iota_+ = 1/2$, $(-2)(1/2) + 1 = 0$ (exact exterior shear null, stabilized by $w_- = 1 \neq 0$) and $|(-3)(1/2) + 1| = 1/2$; for $\iota_+ = 5/6$, $|(-2)(5/6) + 1| = 2/3$.

## Section 4. Harmonic extensions, Bochner regularity, and core-face traces

### P24. Section 4.1 and Lemma 4.1 statement: whole-annulus harmonic-extension derivative bounds

**Where we are:** Section 4.1 frequency conventions and statement of Lemma 4.1, manuscript lines 539-562.

**What the passage is doing:** Fixes the frequency notation $\mu = \inf_{A_\pm}\sqrt{V(s)}$ ($\mu = k_0$ on $A_+$, $\mu = \sqrt{m^2 + k_n^2/4}$ on $A_-$) and $\bar{\mu}_+ = e^S k_0$ (explicitly distinguishing them from $\mu_{\min}$ and $\mu_{\mathrm{Bel}} = 0$), and states Lemma 4.1 bounding the $L_0$-harmonic basis extension slopes $\sup_{A_\pm}|\mathcal{E}_\pm'(s)|$: on $A_+$, $-\mathcal{E}_+'(0)/\omega \le \coth(k_0 S) + k_0/(2(k_0 - 1)(1+k_0))$ for $k_0 \ge 2$ and $\le 68/45 < 18/11$ globally for $k_0 \ge 1/2$; on $A_-$, $\mathcal{E}_-'(0) \le k_0\coth(k_0 S) \le 1 + k_0 = \omega$.

**In ordinary language:** Whenever we nudge the dividing surface by one cosine wave of height $1$, our coordinate map spreads that nudge across both slabs. That radial profile starts at height $1$ on the interface and drops smoothly to $0$ on the opposite wall. How steep can its radial slope get across the slab? We need an exact ceiling because the coordinate Jacobian equals $1$ plus the radial shift slope. Keeping radial slopes bounded is what stops our coordinate grid from folding over! First, this subsection prevents a symbol mix-up. From here on, the letter mu means the lowest radial wave frequency on a slab. It does not mean the shear matrix floor or the zero Beltrami constant. Next, this first harmonic-extension lemma states sharp slope ceilings on both slabs. On the inner slab, the radial potential shrinks inward. Thus the peak slope at the interface never exceeds one plus the wave number. On the outer slab, the radial potential grows outward by a factor of four. Even so, dividing the peak outer slope by one plus the wave number stays below $68/45$, well under $18/11$.

**Evidence status:** ANALYTIC. Fixes frequency notation without ambiguity and states global and high-mode derivative bounds for the $L_0$-harmonic coordinate basis modes.

**Do not accidentally conclude:** Do not apply the inner-slab bound $\sup |\mathcal{E}_-'|/\omega \le 1$ to the outer slab $A_+$; on $A_+ = [0, \ln 2]$, $e^{2s}$ grows from $1$ to $4$, making $|\mathcal{E}_+'(0)|/\omega$ strictly exceed $1$ at low modes, which is why $A_+$ requires the global bound $68/45 < 18/11$.

**Try it:** Compare the exact fraction $68/45$ proved in Lemma 4.1(1) with the rational constant $18/11$ used in the C11/MPFR headers by cross-multiplying $68 \times 11$ versus $18 \times 45$. Answer: $68 \times 11 = 748$ and $18 \times 45 = 810$; since $748 < 810$, $68/45 \approx 1.5111 < 18/11 \approx 1.6364$.

### P25. Proof of Lemma 4.1: Green-function integration by parts and two-branch comparison

**Where we are:** Section 4.1 proof of Lemma 4.1, manuscript lines 564-587.

**What the passage is doing:** Proves Lemma 4.1 on $A_+ = [0, S]$ and $A_- = [-S, 0]$ ($S = \ln 2$): compares $\mathcal{E}_+$ from above against $F_0(s) = \sinh(k_0(S-s))/\sinh(k_0 S) \le e^{-k_0 s}$, integrates $(\delta'' - k_0^2 \delta) F_0 = (V - k_0^2)\mathcal{E}_+ F_0$ by parts to obtain $-\mathcal{E}_+'(0) \le k_0\coth(k_0 S) + k_0/(2(k_0 - 1))$ for $k_0 > 1$ (giving $\le 22/15 < 68/45$ on $k_0 \ge 2$), compares from below against $G(s) = \sinh(2 k_0(S-s))/\sinh(2 k_0 S)$ on $k_0 \in [1/2, 2]$ to get $68/45 < 18/11$, and uses $4^{k_0} - 1 \ge 2 k_0$ on $A_-$.

**In ordinary language:** Why does the outer slope ratio need two separate proof ideas for high waves and low waves? Watch what happens near the dividing surface on the outer slab. Right at the interface, the radial potential starts at the base wave number squared. Only out at the far metal wall does it reach four times that value. If we replaced the potential everywhere by its outer-wall peak, the high-wave slope bound would double! That loose factor of two would spoil the high-frequency contraction. Instead, for high waves above two, the proof compares the true curve against a constant-frequency curve. That helper curve decays fast as it leaves the interface. Integrating their gap by parts weights the growing potential error by a fast exponential decay. For all wave numbers at or above two, the ratio drops below $22/15$. For low waves between $1/2$ and $2$, direct comparison with double frequency takes over smoothly. Its peak value is $68/45$, which sits safely below $18/11$. On the inner slab, a simple convex power rule closes the bound in one line.

**Evidence status:** ANALYTIC. Exact maximum-principle and integration-by-parts proof covering all $k_0 \ge 1/2$ without numerical quadrature.

**Do not accidentally conclude:** Do not evaluate the integration-by-parts formula $k_0\coth(k_0 S) + k_0/(2(k_0 - 1))$ at $k_0 \le 1$; its integral $\int_0^\infty e^{-2(k_0 - 1)t}\,dt$ requires $k_0 > 1$, which is why the proof switches to the $2 k_0$ hyperbolic comparison $G(s)$ on $k_0 \in [1/2, 2]$.

**Try it:** Verify the $k_0 = 2, S = \ln 2$ upper bound $\coth(2\ln 2) + 2/(2 \cdot 1 \cdot 3) = 22/15 < 68/45$ using $e^{4\ln 2} = 16$. Answer: $\coth(2\ln 2) = (16 + 1)/(16 - 1) = 17/15$; adding $1/3 = 5/15$ gives $22/15 = 66/45 < 68/45$.

### P26. Lemma 4.2 statement: exponential decay of outer-half values and derivatives

**Where we are:** Section 4.1 statement of Lemma 4.2, manuscript lines 589-608.

**What the passage is doing:** States Lemma 4.2 for $\mathcal{E}_+$ on the outer half $[S/2, S]$ of $A_+$: (1) $\mathcal{E}_+ \ge 0$, $\mathcal{E}_+' \le 0$, and $\sup_{[S/2, S]}|\mathcal{E}_+'| = -\mathcal{E}_+'(S/2)$; (2) $\mathcal{E}_+(s) \le 1/(2\cosh(k_0 S/2)) < e^{-k_0 S/2}$ on $[S/2, S]$; (3) $\sup_{[S/2, S]}|\mathcal{E}_+'|$ is bounded by $\bar{\mu}_+\coth(\bar{\mu}_+ S/2)/(2\cosh(k_0 S/2))$; (4) outward-rounded interval monotonicity rule; and (5) strict decrease of $B_{\mathrm{out}}(k_0)$ on $[2, \infty)$ so its value at $K_N = 10$ bounds all $k_0 \ge 10$.

**In ordinary language:** Watch what happens to a high-frequency ripple as we move halfway across the outer slab toward the wall. At the dividing surface, the basis curve starts at height $1$ with a steep downward slope. By the slab midpoint, however, a high-frequency ripple has already shrunk dramatically! Why does that decay matter so much? Because the witness magnetic potential carries part of its energy near the interface and part near the wall. If we multiplied the witness energy near the wall by the steep interface slope, we would overestimate their product! Instead, this lemma proves strict exponential decay bounds across the outer half of the slab. On that outer half, the curve height stays below one over twice the hyperbolic cosine at the midpoint. Even better, its steepest slope on the outer half sits right at the midpoint. And that midpoint slope carries the exact same hyperbolic cosine decay factor in its denominator! Part four states which interval endpoints give a guaranteed upper ceiling under outward rounding. Part five proves the scaled outer-half slope bound drops strictly from wave number $2$ to infinity.

**Evidence status:** ANALYTIC. States rigorous outer-half $[S/2, S]$ value and derivative decay bounds, interval-evaluation monotonicity, and tail monotonicity on $[2, \infty)$.

**Do not accidentally conclude:** Do not assume $|\mathcal{E}_+'(s)|$ decays identically at the bare rate $e^{-k_0 S/2}$ without the prefactor $\bar{\mu}_+\coth(\bar{\mu}_+ S/2)$; the derivative bound carries $\bar{\mu}_+ = e^S k_0$ in the numerator and $2\cosh(k_0 S/2)(1+k_0)^{3/2}$ in the denominator, which still decays exponentially in $k_0$.

**Try it:** At the Tier 1 tail cutoff $k_0 = 10$ and $S = \ln 2$, compute $e^{-k_0 S/2}$ exactly as a power of $2$. Answer: Since $S = \ln 2$, $e^{-10(\ln 2)/2} = e^{-5\ln 2} = 2^{-5} = 1/32 = 0.03125$, a thirty-two-fold amplitude reduction on the outer half.

### P27. Proof of Lemma 4.2: midpoint barrier sub-problem and three-factor monotonicity

**Where we are:** Section 4.1 proof of Lemma 4.2, manuscript lines 610-625.

**What the passage is doing:** Proves all five parts of Lemma 4.2: establishes convexity $\mathcal{E}_+'' = V\mathcal{E}_+ \ge 0$ via the maximum principle so $\mathcal{E}_+'$ increases on $[0, S]$ and $-\mathcal{E}_+'(S/2)$ maximizes $|\mathcal{E}_+'|$ on $[S/2, S]$; uses $\mathcal{E}_+(S/2) \le F_0(S/2) = 1/(2\cosh(k_0 S/2))$; compares $\mathcal{E}_+$ from below on $[S/2, S]$ against $G_{\mathrm{out}}(s)$ solving $G_{\mathrm{out}}'' = \bar{\mu}_+^2 G_{\mathrm{out}}$; checks signs of $\partial_t(t\coth(t S/2))$ and $\partial_S(t\coth(t S/2))$; and factors $B_{\mathrm{out}}(k_0) = \frac{1}{2} e^S f_1 f_2 f_3$ on $[2, \infty)$.

**In ordinary language:** How can you bound a downward slope at the midpoint when you only bound the curve height from above? Normally, sitting below a ceiling says nothing about how fast a curve dives inside an interval! Here upward bending solves the puzzle in two clean steps. First, because the second derivative is non-negative everywhere, the curve bends upward across the whole slab. So its negative slope is steepest at the left edge of the outer half, right at the midpoint. Second, on that outer half, we build a lower helper curve using the peak frequency at the wall. The helper curve starts at the exact same midpoint height and hits $0$ at the outer wall. Because the helper uses a larger frequency, the maximum principle forces it to stay below our true curve! Since both curves start at the same midpoint height, the lower helper must dive steeper at the midpoint. Thus the helper slope at the midpoint bounds our true midpoint slope! Last, factoring the scaled bound into three positive decreasing pieces proves strict decay from wave number $2$ onward.

**Evidence status:** ANALYTIC. Complete maximum-principle and calculus monotonicity proof for all five claims of Lemma 4.2.

**Do not accidentally conclude:** Do not claim $B_{\mathrm{out}}(k_0)$ is decreasing on $(0, 2)$; the factor $f_1(k) = k/(1+k)^{3/2}$ increases on $(0, 2)$ and attains its maximum at $k = 2$, which is why part (5) restricts monotonicity to $[2, \infty)$.

**Try it:** Differentiate $f_1(k) = k (1 + k)^{-3/2}$ and verify that $f_1'(2) = 0$ and $f_1'(k) < 0$ for all $k > 2$. Answer: $f_1'(k) = (1+k)^{-3/2} - \frac{3}{2} k (1+k)^{-5/2} = (2 - k) / [2(1+k)^{5/2}]$, which vanishes at $k = 2$ and is negative for $k > 2$.

### P28. Section 4.2, Lemma 4.3, and Remark 4.4: opposite-face attenuation and why the inner slab needs its own constant

**Where we are:** Section 4.2 Lemma 4.3, its proof, and Remark 4.4, manuscript lines 627-651.

**What the passage is doing:** States and proves Lemma 4.3 bounding opposite-face extension slopes $|\mathcal{E}_+'(S)|/\omega \le k_0 / (\omega\sinh(k_0 S)) \le 1/(3\sinh(S/2)) \approx 0.942809$ on $A_+$ and $|\mathcal{E}_-'(-S)|/\omega \le \mu/(\omega\sinh(\mu S)) \le 1/(6\sinh(S/4)) \approx 0.957000$ on $A_-$ (with $\mu \ge 1/4$), plus $1/\cosh(k_0 S)$ and $1/\cosh(\mu S)$ homogeneous potential attenuation, followed by Remark 4.4 showing via an exact Bessel Wronskian at $(0,1)$ ($0.951773 > 0.942809$) why reusing the $A_+$ bound on $A_-$ would be false.

**In ordinary language:** What happens at the far wall when we wiggle the dividing surface? The shift itself is zero on the inner face and fixed on the outer wall. Yet its radial slope at the far wall still feels a faint echo! A Bochner norm sums radial energy integrals across all angular wave modes. Before running our bulk solver in that norm, this lemma bounds those far-wall echoes. As wave frequency grows, hyperbolic sine and cosine grow fast. Thus high-frequency wiggles barely reach the far wall at all! At the lowest wave $(0,1)$, however, the closing remark flags a subtle trap. On the outer slab, the worst far-wall slope ratio is about $0.942809$. What if someone reused $0.942809$ at the inner core face at radius $1/2$? That shortcut would be false! Because the ring metric shrinks by $1/4$ at radius $1/2$, the true ratio at mode $(0,1)$ is $0.951773$. That true value sits above $0.942809$ and safely below the proper inner bound $0.957000$. Every certifier in the kit uses the proper inner bound. That fix guarantees sound boundary estimates across every mode on both slabs.

**Evidence status:** ANALYTIC. Proves opposite-face slope and attenuation inequalities and demonstrates via an exact Bessel Wronskian counterexample at $(0,1)$ why $A_-$ requires $\mu = 1/4$.

**Do not accidentally conclude:** Do not treat $\approx 0.942809$ or $\approx 0.957000$ as rounded decimals pasted into the certifiers; this passage notes explicitly that $\approx$ displays are informational nearest decimals, while the certifiers evaluate the closed forms $1/(3\sinh(S/2))$ and $1/(6\sinh(S/4))$ with directed rounding.

**Try it:** Verify the exact value $\sinh(S/2)$ at $S = \ln 2$ and compute $1/(3\sinh(S/2))$ in closed radical form to check $\approx 0.942809$. Answer: $\sinh(\frac{1}{2}\ln 2) = (\sqrt{2} - 1/\sqrt{2})/2 = 1/(2\sqrt{2})$, so $1/(3\sinh(S/2)) = 2\sqrt{2}/3 \approx 0.94280904$.

### P29. Section 4.3 and Proposition 4.5 statement: Bochner elliptic regularity, interface traces, and face-to-bulk bounds

**Where we are:** Section 4.3 statement of Proposition 4.5, manuscript lines 653-689.

**What the passage is doing:** States Proposition 4.5 for $-u'' + V u = f$ on $A_\pm$ ($S = \ln 2$, $\mu = \inf_{A_\pm}\sqrt{V}$): gives the bulk inverse bound $\|u\|_{H^2_s} \le C_{\mathrm{bf}}(\mu)\|f\|_{L^2}$, uniform supremum bounds $C_{u_t,\infty}$ and $C_{u_s,\infty}$, separate $A_+$ and $A_-$ interface trace constants $C_{\mathrm{tr0},u_s}$ and $C_{\mathrm{tr0},u_t} = C_{\mathrm{tr0},u_p}$ (with $4/3$, $8/7$, and $24/7$ weights on $A_-$), and boundary-to-bulk constants $C_{\mathrm{bF,int}}(A_+)$, $C_{\mathrm{bF,opp}}(A_+)$, and $C_{\mathrm{bF,opp}}(A_-)$.

**In ordinary language:** This result is the main bulk solver engine for the whole paper. Whenever a bulk mismatch or wall flux mismatch shows up, we need exact bounds on the response! Standard books say there is some unnamed constant for the region. A computer proof cannot use an unnamed constant. Every bound must be a closed formula in the wave numbers and slab width! Three sets of explicit constants appear here. First, the bulk factor turns a square-integral error into full second-slope energy. Above root two, a high-wave branch pulls that factor down toward $1$. Second, trace factors turn bulk energy back into slopes on the interface and across the slab. Notice the custom fractions $4/3$, $8/7$, and $24/7$ built for the inner slab! Third, face-to-bulk factors bound pure harmonic waves driven by boundary slope data on either wall. Together these formulas give an exact toolkit for every linear solve in the proof. No unproved numerical fudge factor ever enters the bulk energy bounds. Every wave mode on both slabs obeys these explicit analytical rules.

**Evidence status:** ANALYTIC. States explicit, nonasymptotic, closed-form $H^2_s$ elliptic regularity, trace, and boundary-lifting constants implemented in `mpfr/ode_bessel_iv.h` and `dyadic_ode_cheb.py`.

**Do not accidentally conclude:** Do not evaluate the second branch $(1 - \sqrt{2}/k_0)^{-1/2}$ or $(1 - \sqrt{2}/\mu)^{-1/2}$ when $k_0 \le \sqrt{2}$ or $\mu \le \sqrt{2}$; the proposition restricts that high-frequency branch to $\mu > \sqrt{2}$ (or $k_0 > \sqrt{2}$), using only the first branch whenever the second denominator is nonpositive.

**Try it:** Test which branch of $C_{\mathrm{bf}}(\mu)$ is tighter at the Tier 1 inner tail floor $\mu = 5$: compare $\sqrt{2(1 + 2/\mu^2)}$ against $(1 - \sqrt{2}/\mu)^{-1/2}$. Answer: At $\mu = 5$, $\sqrt{2(1 + 2/25)} = \sqrt{54/25} \approx 1.4697$, whereas $(1 - \sqrt{2}/5)^{-1/2} \approx (0.71716)^{-1/2} \approx 1.1808$, so the high-frequency branch is substantially tighter.

### P30. Proof of Proposition 4.5: Bochner identity, cutoff weight functions, and Robin lifting

**Where we are:** Section 4.3 proof of Proposition 4.5, manuscript lines 691-721.

**What the passage is doing:** Proves Proposition 4.5: derives the exact Bochner identity $\|f\|_{L^2}^2 = \|u\|_{H^2_s}^2 + 2\int V' u u'\,ds - [2 V u u']_{\partial A_\pm}$, bounds $2 V' |u||u'|$ via $0 \le V' \le 2V$ and Young's inequality in Regimes 1 ($\mu > \sqrt{2}$) and 2 (all $\mu > 0$), proves the averaged 1D FTC inequality $g(s_0)^2 \le S^{-1}\int g^2 + 2\int |g||g'|$, introduces exponential cutoff weights $\chi_2(s) = (e^{2s}-1/4)/(3/4)$ and $\chi_3(s) = (e^{3s}-1/8)/(7/8)$ on $A_-$ to avoid $e^{-2S}=4$ loss at $s = 0$, and proves all three $C_{\mathrm{bF}}$ bounds.

**In ordinary language:** Two clean ideas drive this entire proof. First, square both sides of the radial ODE and integrate the middle product by parts once. That step gives an exact energy identity! The squared forcing norm equals the full second-slope energy norm plus one drift integral plus helpful wall terms. Because the potential slope is at most twice the potential, Young's inequality absorbs that drift integral above root two. At smaller frequencies, testing the ODE against the solution bounds the first-slope energy and closes the general case. Second, look at how the inner-slab interface traces at $s = 0$ avoid losing sharpness! Down at the inner wall, the radial scale factor drops to $1/4$, whereas right at $s = 0$ it equals $1$. Using $1/4$ across the whole slab would waste a large factor of $4$ or $8$ at the interface! Instead, the proof multiplies by smooth exponential ramps that equal $0$ at the inner wall and $1$ at $s = 0$. Those ramps match the radial scale everywhere and yield the sharp $4/3$, $8/7$, and $24/7$ constants! Saving that factor of four keeps the final contraction constant safely below one.

**Evidence status:** ANALYTIC. Complete, self-contained functional-analytic proof of every constant in Proposition 4.5.

**Do not accidentally conclude:** Do not use $\chi_2(s)$ or $\chi_3(s)$ to bound traces at the inner core face $s = -S$; both cutoff weights are constructed specifically with $\chi_2(-S) = \chi_3(-S) = 0$ and $\chi_2(0) = \chi_3(0) = 1$ to extract sharp traces at $s = 0$, while traces at $s = -S$ require Lemma 4.6.

**Try it:** Verify that $\chi_3(s) = (e^{3s} - 1/8)/(7/8)$ satisfies $\chi_3(-\ln 2) = 0$, $\chi_3(0) = 1$, and $\chi_3'(s) = \frac{24}{7} e^{3s}$. Answer: At $s = -\ln 2$, $e^{-3\ln 2} = 1/8$, so $\chi_3(-\ln 2) = 0$; at $s = 0$, $(1 - 1/8)/(7/8) = 1$; differentiating gives $\chi_3'(s) = 3 e^{3s} / (7/8) = \frac{24}{7} e^{3s}$.

### P31. Lemma 4.6: inner core-face trace inequalities at the auxiliary radius one half

**Where we are:** Section 4.3 Lemma 4.6 and its proof, manuscript lines 723-758.

**What the passage is doing:** States and proves Lemma 4.6 bounding traces of $u \in H^2([-S, 0])$ at the inner core face $s = -S$ ($S = \ln 2, R_{\mathrm{eff}} \le 2, \mu \ge \max(k_0/2, 1/4)$): (1) normal derivative $\sqrt{\omega}|u'(-S)| \le 2 C_{\mathrm{tr0},u_s}(A_-)\|u\|_{H^2_s}$; (2) poloidal trace $\sqrt{\omega}|m u(-S)| \le \sqrt{3/S + 3/\sqrt{2}}\|u\|_{H^2_s} \approx 2.5396\|u\|_{H^2_s} \le C_{\mathrm{tr0},u_t}^{\mathrm{glob}}(A_-)\|u\|_{H^2_s} \approx 6.6005\|u\|_{H^2_s}$; and (3) toroidal trace $\sqrt{\omega}|k_n u(-S)| \le 2\sqrt{\frac{3}{2}(16/S + 2\sqrt{2})}\|u\|_{H^2_s} \approx 12.468732\|u\|_{H^2_s}$.

**In ordinary language:** Why do traces at the inner core face at radius $1/2$ need their own lemma? Right at radius $1/2$, the radial scale factor equals $1/4$ instead of $1$! We cannot hide that $1/4$ behind a ramp that vanishes at the inner wall. After all, the inner wall is the exact spot where we read the trace! Let us check all three trace directions at radius $1/2$. First, for the radial slope trace, paying $1/4$ inside the square root multiplies the interface constant by $2$. Second, for the short-way trace, a helpful split occurs! When the short-way index is $0$, that trace is $0$ outright. Whenever the short-way index is at least $1$, the frequency floor is at least $1$ too! That keeps its trace constant near $2.5396$, well below the global value $6.6005$. Third, for the long-way trace, mode $(0,1)$ has short-way index $0$ and floor $1/4$. Plugging $1/4$ into the decreasing bound gives the constant $12.468732$ used in Tier 3. Every inner boundary residual is now controlled. That completes the full set of trace tools needed on the inner collar. Both solid and shell cores rely on this clean trace check.

**Evidence status:** ANALYTIC. Proves exact core-face $s = -S$ trace bounds for normal, poloidal, and toroidal derivatives in terms of $\|u\|_{H^2_s}$.

**Do not accidentally conclude:** Do not apply the $s = 0$ global trace constant $C_{\mathrm{tr0},u_p}^{\mathrm{glob}}(A_-) \approx 6.6005$ to $\sqrt{\omega}|k_n u(-S)|$ at the inner core face $s = -S$; pure toroidal modes $(0,n)$ have $\mu = |k_n|/2$ down to $1/4$ at $s = -S$ and require the dedicated constant $\approx 12.468732$.

**Try it:** Check the key numerical inequality $2 / \ln 2 < 16 / 3$ used in line 749 to prove $\sqrt{\omega}|u'(-S)| \le 2 C_{\mathrm{tr0},u_s}(A_-)\|u\|_{H^2_s}$. Answer: Since $\ln 2 > 0.6931$, $2 / \ln 2 \approx 2.8854$, whereas $16 / 3 \approx 5.3333$, so $2 / \ln 2 < 16 / 3$ holds with nearly a factor-of-two margin.

## Section 5. Three-tier exhaustive contraction and cancellation-free rounding

### P32. Section 5 opening: preconditioned Newton-Kantorovich map and Banach contraction closure

**Where we are:** Section 5 opening setup of the Newton-Kantorovich operator and closure inequalities, manuscript lines 760-776.

**What the passage is doing:** Defines the preconditioned Newton-Kantorovich operator $T(v) = v - D_0^{-1} F(\tilde{\eta} + v)$ on closed balls $B_r(0) \subset E$ inside the domain guard $C_{\mathrm{inv}} r \le r_{\mathrm{guard}} = 10^{-5}$, specifies its three ingredients ($\|T(0)\|_E = \|F(\tilde{\eta})\|_{1/2} \le \delta_0$, $\|DT(0)\|_{E \to E} \le \kappa_0 < 1$, and guard-set Lipschitz constant $\|DT(v_1) - DT(v_2)\|_{E \to E} \le L_2 \|v_1 - v_2\|_E$ plus $L_{\Delta p}$), and states the Banach contraction inequalities $T_{\mathrm{self}}(r) = \delta_0 + \kappa_0 r + \frac{1}{2} L_2 r^2 < r$ and $K_{\mathrm{lip}}(r) = \kappa_0 + L_2 r < 1$.

**In ordinary language:** Section 5 is the engine room where all earlier bounds lock together! We start with an explicit test surface and test magnetic potentials. We want to trap one true zero of the pressure map inside a tiny ball. Instead of inverting the full derivative across all waves, we divide by the flat-tube symbol! Any fixed point of this preconditioned step map is a true equilibrium shape. To trap one unique fixed point in our ball, we check three numbers. First, the center residual measures how far the map moves the starting guess. It uses exact polynomial algebra with zero grid point sampling. Second, the linear contraction factor bounds the map slope right at the center. That factor must sit strictly below $1$. Third, the second-slope bound measures how fast the map slope bends inside the guard ball. Once the quadratic self-map bound stays inside the radius and total slope stays below $1$, we win! Banach's fixed-point theorem then proves one unique solution lives inside the ball. All remaining subsections simply assemble those three certified numbers step by step.

**Evidence status:** ANALYTIC. Sets up the preconditioned Newton-Kantorovich fixed-point reduction and quadratic Banach closure inequalities.

**Do not accidentally conclude:** Do not confuse $T(v) = v - D_0^{-1} F(\tilde{\eta} + v)$ with exact Newton iteration $v - DF(\tilde{\eta})^{-1} F(\tilde{\eta} + v)$; because $T$ uses the fixed diagonal preconditioner $D_0^{-1}$, $DT(0) = I - D_0^{-1} DF(\tilde{\eta})$ is nonzero (of size $O(\epsilon + \kappa)$), which is why certifying $\|DT(0)\|_{E \to E} \le \kappa_0 < 1$ across all modes is essential.

**Try it:** Show algebraically that if $r_E = 2\delta_0 / (1 - \kappa_0)$ with $\kappa_0 < 1$, then $T_{\mathrm{self}}(r_E) < r_E$ holds if and only if $L_2 r_E < 1 - \kappa_0$. Answer: Since $\delta_0 = \frac{1}{2}(1 - \kappa_0)r_E$, $T_{\mathrm{self}}(r_E) - r_E = \frac{1}{2}(1 - \kappa_0)r_E + \kappa_0 r_E + \frac{1}{2}L_2 r_E^2 - r_E = \frac{1}{2} r_E [L_2 r_E - (1 - \kappa_0)] < 0 \iff L_2 r_E < 1 - \kappa_0$.

### P33. Section 5.1: main-versus-high witness split and three-tier exhaustive mode partition

**Where we are:** Section 5.1 single-beat/multi-beat split and Tier 1, Tier 2, Tier 3 architecture, manuscript lines 778-786.

**What the passage is doing:** Splits witness harmonics into the main set $\Lambda_{\mathrm{M}} = \{\omega(k) \le 17/4\}$ ($|k| \le 13/4$) and high remainder ($|k| > 13/4$, e.g. $(4,2)$ with $k_0 = \sqrt{17}$), defines single-beat ($|k_{\mathrm{out}}| \ge |k_{\mathrm{in}}| - 13/4$) versus multi-beat ($k_0 \ge 1/2, \mu \ge 1/4$) channels, and partitions $\Lambda_+$ at $K_N = 10$ into Tier 1 ($k_0 \ge 10$, $\kappa_{\mathrm{tail}}$), Tier 2 ($308$ low modes with $k_0 < 10$, per-mode analytic bounds), and Tier 3 (exact 192-bit linearized BVP solve on the $13$, $36$, and $43$ modes exceeding $0.70$, reducing them to $\le 0.00574, 0.01216, 0.00697$).

**In ordinary language:** How do we prove the linear contraction ratio stays below $1$ across infinitely many input waves without losing sharpness on low waves? This subsection introduces a three-tier divide-and-conquer plan! First, split the witness harmonics into main low waves up to wave size $13/4$ and tiny higher waves. One beat against a main wave shifts an incoming wave by at most $13/4$. So any high wave starting at $10$ or above lands at $27/4$ or above, where bulk solver constants are already small! Multi-beat and tiny remainder interactions go into a global channel using the lowest frequency floor. Now divide all incoming waves into three tiers at cutoff $10$. Tier 1 handles the whole infinite tail at and above $10$ in one single monotone evaluation! Tier 2 checks the $308$ low waves below $10$ one by one using exact per-mode solver constants. Whenever a low wave near the shear-null ridge gets a coarse Tier 2 bound above $0.70$, Tier 3 takes over! Tier 3 solves that mode's exact linearized PDE in 192-bit arithmetic and slashes its bound below $0.01216$!

**Evidence status:** ANALYTIC. Establishes the exhaustive three-tier decomposition of $\Lambda_+$ and reports which tier binds $\kappa_0$ in each theorem.

**Do not accidentally conclude:** Do not think Tier 3 discards or ignores the $13$, $36$, or $43$ modes whose Tier 2 bound exceeded $0.70$; Tier 3 re-certifies those exact columns by solving the full linearized bulk-interface boundary value problem with a posteriori Bochner error bounds, replacing a coarse upper bound ($> 0.70$) by a much sharper certified upper bound ($\le 0.01216$).

**Try it:** Verify the single-beat output floor $K_{\mathrm{out}} = K_N - 13/4 = 27/4$ and inner potential floor $\mu_{\mathrm{out}} = K_{\mathrm{out}}/2 = 27/8$, and check that $(4,2)$ at $R_{\mathrm{eff}} = 2$ lies outside $\Lambda_{\mathrm{M}}$ ($|k| \le 13/4 = 3.25$). Answer: $10 - 13/4 = 27/4 = 6.75$, $(27/4)/2 = 27/8 = 3.375$, and $|(4,2)| = \sqrt{4^2 + 1^2} = \sqrt{17} \approx 4.123 > 3.25$.

### P34. Table 2: nine monotone scalar majorant groups certifying the infinite tail at cutoff ten

**Where we are:** Section 5.1 Table 2 itemizing Tier 1 tail monotonicity, manuscript lines 788-811.

**What the passage is doing:** Lists all nine $k_{\mathrm{in}}$- and $k_{\mathrm{out}}$-dependent factor groups entering the Tier 1 column bound (`C_inv_tail`, `C_bf`, `C_bF`, traces `C_tr0`/`C_u_inf`, unit-$\ell^1_{3/2}$ extension scales $c_0, c_{d1}, 2/\omega_{\mathrm{in}}$, whole-annulus $v_{hs12}, v_{hs0}$, outer-half `dec_half_E` and `vhs0_out`, opposite-face `dec_wall`, `dec_core`, `v_opp`, and tamed weight $w_{\mathrm{tame}}$), their evaluation cutoffs ($10$, $27/4$, $1/2$ and $\mu \in \{5, 27/8, 1/4\}$), and the calculus proof that each is nonincreasing.

**In ordinary language:** A reader should ask a sharp question whenever one check at wave $10$ bounds infinity! How do we know no hidden ratio inside the big formula grows with wave number? And how do we know no minus sign flips a falling curve into a rising one? This table answers both checks row by row across nine factor groups. First, every single wave factor in the nine rows falls or stays flat above $10$! Single-beat output factors likewise fall or stay flat from $27/4$ to infinity. Each row names the exact calculus rule proving that downward trend. Some rows are plain reciprocals like one over wave number. Other rows are falling hyperbolic curves or the outer-half decay curve from Section 4. The ninth row is the tamed square-root shift factor! Second, Section 5.3 proves the whole column bound combines these nine blocks using ONLY non-negative sums and products! Because no falling wave curves are subtracted from one another, testing at wave $10$ bounds the whole infinite tail! That turns an infinite wave problem into one clean finite check.

**Evidence status:** ANALYTIC. Complete monotonicity audit table linking every frequency-dependent Tier 1 factor to its analytic proof.

**Do not accidentally conclude:** Do not assume Tier 1 evaluates the multi-beat global channel at $(k_0, \mu) = (10, 5)$ or $(27/4, 27/8)$; Table 2 explicitly records that multi-beat convolutions can scatter high modes back down to low modes and therefore use the global floor $(k_0, \mu) = (1/2, 1/4)$.

**Try it:** Check from Table 2 row 2 that $\mu_{\mathrm{out}} = 27/8$ lies strictly inside Regime 1 ($\mu > \sqrt{2}$) of $C_{\mathrm{bf}}(\mu)$. Answer: $27/8 = 3.375$, while $\sqrt{2} \approx 1.4142$, so $\mu_{\mathrm{out}} = 3.375 > \sqrt{2}$ with wide margin.

### P35. Figure 2: exhaustive three-tier mode map on the canonical half-lattice for the curved torus

**Where we are:** Section 5.1 Figure 2 plotting all 308 low modes and the Tier 1 boundary semicircle, manuscript lines 813-868.

**What the passage is doing:** Plots the exact three-tier partition of $\Lambda_+$ for the curved torus ($R_{\mathrm{eff}} = 2$): the dashed blue semicircle $k_0 = K_N = 10$ marking the Tier 1 infinite tail ($\kappa_{\mathrm{tail}} \le 0.93798$), all $265$ teal-circle Tier 2 modes inside $k_0 < 10$ ($\kappa_{\mathrm{T2}} \le 0.69853$), and all $43$ red-square Tier 3 routed modes ($\kappa_{\mathrm{T3}} \le 0.00697$, highlighting worst mode $(-3,1)$) clustering along the low-frequency exterior shear-null ridge $w_+ = 0$.

**In ordinary language:** This figure lets you see the entire two-dimensional wave lattice of the curved torus proof in one picture! The horizontal axis shows the short-way integer $m$, and the vertical axis shows the scaled long-way wave number $n / 2$, which steps by $0.5$. Because the canonical half-lattice keeps positive $n$ plus positive $m$ along $n = 0$, every mode sits in this upper half-plane! The dashed blue semicircle of radius $10$ separates finite mode checks from the infinite tail. Every mode on or outside that semicircle belongs to Tier 1 and is bounded in one shot below $0.93798$. Strictly inside the semicircle sit $308$ modes in total: $265$ teal circles and $43$ red squares. Look at where the $43$ red squares sit! They hug the low-frequency slanted ridge on the left, including the labeled worst mode $(-3,1)$ at $m = -3$ and vertical coordinate $0.5$. Along that slanted ridge, outer field bending is weakest, so triangle-inequality Tier 2 bounds exceed $0.70$. Solving the exact linearized PDE on those $43$ red squares drops all of them below $0.00697$, leaving zero unchecked gaps anywhere in the plane!

**Evidence status:** ANALYTIC. Plots the exact 308-point mode partition and certified tier bounds from the curved toroidal-shell certificate run.

**Do not accidentally conclude:** Do not forget the $6$ canonical lattice points that lie right on the semicircle $k_0 = 10$ (such as $(10,0)$, $(8,12)$, $(-8,12)$, $(6,16)$, $(-6,16)$, and $(0,20)$ at $R_{\mathrm{eff}} = 2$); those $6$ modes satisfy $k_0 = 10 \ge 10$ and are certified by Tier 1, reconciling $308$ ($k_0 < 10$) with $314$ ($k_0 \le 10$).

**Try it:** Check that $265 + 43 = 308$, and verify that $(m, n) = (-6, 16)$ at $R_{\mathrm{eff}} = 2$ lies exactly on the Tier 1 boundary semicircle $k_0 = 10$. Answer: $265 + 43 = 308$, and at $(-6, 16)$ with $R_{\mathrm{eff}} = 2$, $k_n = 16/2 = 8$, so $k_0 = \sqrt{(-6)^2 + 8^2} = \sqrt{36 + 64} = 10$.

### P36. Section 5.2: full-pressure quotient rule and six-term linearized surface defect decomposition

**Where we are:** Section 5.2 exact linearized surface defect decomposition, manuscript lines 870-882.

**What the passage is doing:** Splits the linearized potential response $u'(\tilde{\eta})[v] = \phi^{\mathrm{lin}}[v] + \psi[v]$ into the flat-cylinder solution $\phi^{\mathrm{lin}}[v]$ and nonlinear bulk-boundary correction $\psi[v]$ (bounded via $(1 - q_{\mathrm{glob},\pm})^{-1}$ with $q_{\mathrm{glob},\pm} < 9/10$), derives the exact six-term decomposition of $DF(\tilde{\eta})[v] - D_0 v$ from $P = N/D$ using $d_\eta N(0)[v] + d_u N(0)[\phi^{\mathrm{lin}}] = D_0 v$, and highlights why $-P(\tilde{\eta}) D'(\tilde{\eta})[v]$ must retain the full pressure $P = \Delta p + F$ before applying $\Pi_{\neq 0}$.

**In ordinary language:** To prove our step map contracts, we compare the true linear operator against the flat tube rule. First, split the linear potential change into two pieces. Piece one is the flat-tube response, and piece two is the curved-shape correction. A Neumann series inverts an operator near one by summing powers of a small term. Because the bulk perturbation ratio stays well under $9/10$, that series bounds the second piece cleanly! Next, apply the quotient rule to the surface pressure fraction. On the flat response, the flat top slope matches the flat tube rule and cancels out! Six small difference pieces remain inside the zero-mean projection. Here the text warns against a subtle trap that would ruin the proof if missed. When differentiating one over the bottom factor, you must multiply by the FULL pressure first! Full pressure includes the constant mean pressure step as well as the zero-mean ripple. Only AFTER multiplying by full pressure do you project out the mean! Dropping the mean pressure early would omit a real first-order term. Every track keeps full pressure.

**Evidence status:** ANALYTIC. Exact quotient-rule operator identity verified algebraically in Lean 4 (`quotient_rule_full_pressure_decomp`) and implemented identically across Tracks 1 and 2.

**Do not accidentally conclude:** Do not replace $P(\tilde{\eta})$ by the zero-mean residual $F(\tilde{\eta})$ in the fifth term $-P(\tilde{\eta}) D'(\tilde{\eta})[v]$; even at an exact equilibrium where $F(\eta^*) = 0$, $P(\eta^*) = \Delta p(\eta^*) > 0$ is nonzero, so $-\Delta p(\eta^*)\Pi_{\neq 0}(D(\eta^*)^{-1} D'(\eta^*)[v])$ is a genuine nonzero contribution to $DF(\eta^*)$.

**Try it:** Check why $\Pi_{\neq 0}(c_0 g) = c_0 \Pi_{\neq 0}(g)$ is nonzero whenever $c_0 = \Delta p \neq 0$ and $g = D(\tilde{\eta})^{-1} D'(\tilde{\eta})[v]$ has nonzero oscillatory modes, even when $F(\tilde{\eta}) = \Pi_{\neq 0} P(\tilde{\eta}) = 0$. Answer: Because $c_0$ is a constant scalar, $\Pi_{\neq 0}(c_0 g) = c_0 (g - \Pi_0 g) \neq 0$ whenever $g$ is nonconstant.

### P37. Lemma 5.1: exact four-channel surface trace deviation and common axial-field cancellation

**Where we are:** Section 5.2 Lemma 5.1, its proof, and assembly link, manuscript lines 884-905.

**What the passage is doing:** States and proves Lemma 5.1 expressing the fourth numerator defect $[d_u N(\tilde{\eta}, u) - d_u N(0,0)][\psi]$ identically as the four-channel trace combination $C_\theta^+ \psi_\theta^+ + C_\phi^+ \psi_\phi^+/R_{\mathrm{eff}} - C_\theta^- \psi_\theta^- - C_\phi^- \psi_\phi^-/R_{\mathrm{eff}}$ (when $B_{\theta,-} = 0$ and $B_{z,+} = B_{z,-} = c$), bounds $\|\rho_0^{-2}\|_{1/2} \le (1 - r_f)^{-2}$ and $\|\rho_0^{-2} - 1\|_{1/2} \le (1 - r_f)^{-2} - 1$ for $r_f = \kappa e^{\|\tilde{\eta}\|_{1/2}}\sqrt{2} < 1$, and connects (5.3) to $\mathcal{T}_{\mathrm{dev}}$ in Section 5.4.

**In ordinary language:** Look closely at the fourth piece of the linearized pressure gap. It measures how the bumpy witness shape alters the way the potential correction enters the pressure top. In a flat straight tube, only the outer short-way slope and the jump in long-way slopes enter. On a curved bumpy surface, however, all four angular traces pick up extra shape factors! Two traces come from the outer side, and two come from the inner side. This lemma writes down all four multipliers identically with zero dropped cross terms. Notice why matching the outer and inner long-way fields matters here! Because both sides share the same constant $c$, the flat long-way difference cancels cleanly against both sides. Next, how do we bound the inverse square of the ring factor without testing grid points? We sum its binomial power series directly inside the weighted surface wave space! In that space, the cosine wave has norm root two. Finally, the closing paragraph shows how Section 5.4 pairs these four multipliers with certified trace bounds.

**Evidence status:** ANALYTIC. Exact four-channel surface algebraic identity and Banach-algebra binomial bound verified in Lean 4 (`four_channel_dev_psi_identity`).

**Do not accidentally conclude:** Do not apply Lemma 5.1 to configurations with unequal axial circulations $B_{z,+} \neq B_{z,-}$ (such as Configuration (2) of Theorem 1.4) without modifying $d_u N(0,0)[\psi]$ and $C_\phi^\pm$; this lemma explicitly requires $B_{\theta,-} = 0$ and $B_{z,+} = B_{z,-} = c$.

**Try it:** Check the binomial series bound $\|\rho_0^{-2} - 1\|_{1/2} \le (1 - r_f)^{-2} - 1$ for small $r_f$: expand $(1 - r_f)^{-2} - 1$ to first order at $\kappa = 10^{-4}$, $e^{\|\tilde{\eta}\|_{1/2}} \approx 1$, $r_f \approx \sqrt{2} \times 10^{-4}$. Answer: $(1 - r_f)^{-2} - 1 = 2 r_f + 3 r_f^2 + \cdots \approx 2\sqrt{2} \times 10^{-4} \approx 2.828 \times 10^{-4}$.

### P38. Section 5.3 opening: outward-rounded interval subtraction rules and positivity audit

**Where we are:** Section 5.3 opening paragraph on interval rounding and denominator positivity checks, manuscript lines 907-911.

**What the passage is doing:** States the fundamental directed-rounding rule governing Track 2 (`mpfr/tiers12_iv.h` and `mpfr/ball_l2_iv.h`) and Track 1B (`dyadic_tiers12.py` and `dyadic_ball_l2.py`): subtracting two upward-rounded upper bounds does not yield a valid upper bound, so every positive denominator ($1 - h_{s0}$, $1 - \rho_{m1}$, $1 - S_{\mathrm{surf}}$, $1 - q_{\mathrm{glob},\pm}$, $1 - q_{\mathrm{ball},\pm}$, etc.) is enclosed from below by downward-rounded subtraction from exact $1$, checked strictly positive (including explicit audit of the eight sites dominated by earlier checked bounds), and inverted upward.

**In ordinary language:** Here is one of the most vital rules in all of strict interval computing! Suppose we know one number sits below an upper cap and another sits below a second cap. Does subtracting the two upper caps give a valid upper cap on their difference? No, never! The second true number might be much smaller than its cap, making the true difference much larger! Subtracting an upper bound from an upper bound breaks outward-rounded proof logic. By contrast, subtracting an upward-rounded cap from the exact number $1$ with downward rounding ALWAYS works! It produces a guaranteed lower floor on the denominator. Once the program checks that lower floor is strictly positive, dividing $1$ by it upward bounds the inverse! Both the C code and the dyadic Python code follow this exact discipline everywhere. Even better, every denominator site in the headers was audited line by line. All denominators are checked positive on the spot, except eight sites. Each of those eight is provably at least as large as a smaller positive floor already checked in the same run!

**Evidence status:** ANALYTIC. Documents the outward-rounding arithmetic invariants and complete line-by-line denominator positivity audit across Track 2 and Track 1B.

**Do not accidentally conclude:** Do not assume the eight listed sites in `tiers12_iv.h` and `ball_l2_iv.h` could ever divide by zero or a negative number during a completed certificate run; this passage verifies each of those eight denominators is bounded below by an already checked positive denominator formed from the same or larger majorants in the same run.

**Try it:** Construct a concrete numerical counterexample showing that if $0 \le a \le a_{\mathrm{hi}}$ and $0 \le b \le b_{\mathrm{hi}}$, then $a - b$ need NOT be bounded above by $a_{\mathrm{hi}} - b_{\mathrm{hi}}$, whereas $1 - b \ge 1 - b_{\mathrm{hi}}$ ALWAYS holds. Answer: Take $a = a_{\mathrm{hi}} = 2$ and $b = 0 < b_{\mathrm{hi}} = 1$: then $a - b = 2 > a_{\mathrm{hi}} - b_{\mathrm{hi}} = 1$, whereas $1 - b = 1 \ge 1 - b_{\mathrm{hi}} = 0$.

### P39. Three extension scales, unit-E column conversion, and toroidal curvature weight accounting

**Where we are:** Section 5.3 normalization conventions and pre-proposition definitions, manuscript lines 912-917.

**What the passage is doing:** Specifies two shared Track 2 and Track 1B accounting conventions: (1) the three extension scales for an incoming mode $k_{\mathrm{in}}$ (basis $\mathcal{E}_\pm(0)=1$, unit-$\ell^1_{3/2}$ perturbation $v^{(3/2)}$ with $c_0, c_{d1}, v_{hs0}, v_{hs12}, v_{\mathrm{opp}}$, and unit-$E$ column $\hat{e}_{k_{\mathrm{in}}}$ converting via $C_{\mathrm{inv}}(k_{\mathrm{in}}) = \omega_{\mathrm{in}}/d(k_{\mathrm{in}})$ once on $\partial_\eta$ channels while $\phi^{\mathrm{lin}}[\hat{e}_{k_{\mathrm{in}}}]$ uses $C_{w,\pm}$ directly), and (2) unweighted $\ell^1_0(C^0_s)$ bulk curvature accounting versus weighted face curvature $\rho_{0,1} = \kappa \nu_{1,0}$ ($\nu_{1,0} = \sqrt{12/11}$ in Tier 1, $\sqrt{2}$ in Tier 2 and ball bounds), followed by the auxiliary majorants $\hat{\rho}, \check{\rho}, \check{J}, D_L, D_{L,0}, D_\theta, D_{\theta,0}$.

**In ordinary language:** In a large PDE certifier, double-counting or dropping a norm factor is a classic trap. This passage writes down the exact conversion ledger shared by both C and Python! First, three wave scales show up in the estimates. Scale one is a raw basis wave of height $1$ on the interface. Scale two is a wave of unit norm in the $3/2$ slope space. Scale three is a unit column vector in our energy-weighted space $E$. Every channel that measures direct shape changes per unit $3/2$ norm gets multiplied ONCE by the conversion factor. Channels driven by the flat linear potential use its direct unit-$E$ bound instead, never multiplying twice! Second, how is the ring-bending cosine factor weighted? Inside the bulk slab, smooth multipliers live in the unweighted wave-sum space, where cosine has norm $1$. Its frequency shift is paid later when boundary traces map bulk energy back to the surface. On boundary faces, however, face bounds need weighted face norms right away! So curvature is multiplied by $\sqrt{12/11}$ in Tier 1 and by $\sqrt{2}$ everywhere else.

**Evidence status:** DEFINITION. Defines the exact norm-conversion scales, toroidal-curvature face weights, and operator majorants preceding Proposition 5.2.

**Do not accidentally conclude:** Do not set $\|\cos\theta\|_{1/2} = 1$ on boundary faces; while $\|\cos\theta\|_{\ell^1_0} = 1$ in the unweighted bulk algebra, mode $(1,0)$ has $\omega(1,0) = 1 + 1 = 2$, so its untamed $\ell^1_{1/2}$ face norm is $\sqrt{2}$ and its tamed Tier 1 face norm is $\sqrt{12/11}$.

**Try it:** Verify that $g(t) = t (1 + t)^{-3/2}$ on $[0, \infty)$ attains its global maximum $2/(3\sqrt{3})$ at $t = 2$, justifying $c_{d1} = 2/(3\sqrt{3})$ for $k_{\mathrm{in}} \le 2$. Answer: $g'(t) = (2 - t)/[2(1+t)^{5/2}]$ is positive on $(0,2)$ and negative on $(2,\infty)$, so the global maximum is $g(2) = 2 / 3^{3/2} = 2/(3\sqrt{3})$.

### P40. Proposition 5.2: seven cancellation-free positive remainder identities for multi-beat bounds

**Where we are:** Section 5.3 Proposition 5.2 and its proof, manuscript lines 919-966.

**What the passage is doing:** States and proves Proposition 5.2 rewriting all seven unit-$\ell^1_{3/2}$ multi-beat operator remainders ($D_{L,\mathrm{rem}}$, $D_{\theta,\mathrm{rem}}$, the three $s = 0$ flux remainders for $D_{a_{ss},0}, D_{a_{s\theta},0}, D_{a_{s\phi},0}$, the opposite-face remainder for $D_{a_{ss},\mathrm{opp}}$, and the magnetic-forcing remainder $d_{\rho^{-1}e^{2h},0} - 2/\omega_{\mathrm{in}}$) as manifestly nonnegative sums and products without subtracting upper bounds, using $((1+M)(1-x)^{-2} - 1) + 2 x^2 (1-x)^{-2} = (M + 2x + x^2)(1-x)^{-2} \ge 0$.

**In ordinary language:** Why do we need seven algebraic identities just to split single-beat terms from multi-beat terms? Remember our strict interval subtraction rule! In the column bound, we peel off the leading single-beat piece from the full operator. Single-beat waves stay at high wave numbers, so they get much smaller bulk solver bounds! What remains is a tiny multi-beat gap sent to the global solver channel. If the code computed the full cap upward and subtracted the single-beat cap, that step would be wrong! It could shrink the true gap and break the falling frequency trend needed in Tier 1. This result fixes the root cause by hand algebra before any interval numbers enter. By expanding each bottom fraction and adding a tiny positive square cushion, every canceling term drops out! All seven multi-beat gaps become pure sums and products of non-negative parts. Zero risky minus signs remain, every piece falls cleanly with wave size, and Lean 4 checks all seven rules! That algebraic cleanup keeps interval rounding tight across every single wave mode.

**Evidence status:** ANALYTIC. Seven exact cancellation-free algebraic decompositions proved by elementary algebra and machine-checked in Lean 4.

**Do not accidentally conclude:** Do not overlook the $+ 2 h_{s0}^2 \check{J}^{-2} v_{hs0} \ge 0$ cushion (and its face analogues in items (3) and (6)) added on the left-hand side; adding that nonnegative term makes the remainder an exact upper bound on $D_L - D_{L,0}$ while canceling the $-x^2$ term in $(1 - x)^{-2} - 1 = (2x - x^2)(1 - x)^{-2}$.

**Try it:** Verify the core algebraic identity $((1 + M)(1 - x)^{-2} - 1) + 2 x^2 (1 - x)^{-2} = (M + 2x + x^2)(1 - x)^{-2}$ from line 965 by placing all terms over $(1 - x)^2$. Answer: Numerator is $(1 + M) - (1 - 2x + x^2) + 2x^2 = M + 2x + x^2 \ge 0$ for all $M, x \ge 0$.

### P41. Section 5.4 opening: witness Chebyshev-Wiener majorants, main/high splits, and full versus working norms

**Where we are:** Section 5.4 opening assembly rules and witness majorant definitions, manuscript lines 968-1004.

**What the passage is doing:** Opens Section 5.4 assembling $\delta_0, \kappa_0, L_2, L_{\Delta p}, \Delta p_{\mathrm{lo}}$ identically across Track 2 and Track 1B, defines the Chebyshev-Wiener radial supremum upper bound $\|g\|_{\mathrm{W}}$, defines bulk witness majorants ($h_0, h_{s0}, h_{t0}, h_{p0}$, $\mathcal{D}_2\tilde{h}_\pm$, $\|L_0\tilde{h}_\pm\|$), face majorants ($h_{\bullet,\mathrm{f0}}, h_{\bullet w,\mathrm{f}}$), and potential norms ($\mathcal{U}_H$, $\mathcal{U}_{H,\mathrm{in}}$, $\mathcal{U}_{H,\mathrm{out}}$, $\mathcal{U}_{s,\infty}$, $\mathcal{U}_{\theta,\infty}$, $\mathcal{U}_{s,0}$, $\mathcal{U}_{\theta,0}$, $\mathcal{U}_{\phi,0}$, $\mathcal{U}_{s,\mathrm{opp}}$) with $\mathrm{M}$ / $\mathrm{hi}$ splits and full versus working face weights $\nu_k$.

**In ordinary language:** This subsection prints the exact mathematical blueprint matching every variable in the C and Python certifiers! Nothing is left undocumented in code. Wherever the two tracks differ in a small threshold detail, the text states both versions side by side. First, how do both tracks bound the peak height of a radial polynomial without testing sample points? They use the Chebyshev-Wiener norm, which simply sums the absolute values of all Chebyshev coefficients! Because every Chebyshev polynomial stays between $-1$ and $1$, that sum bounds the true continuum peak everywhere! Adding those radial norms across all Fourier waves of the witness produces a clean table of majorants. Each majorant is saved in three slices: main low waves, remaining higher waves, and the full sum. On the outer slab, potential energy is also split across the inner half and the outer half. Finally, boundary-face norms are computed both with full square-root weights and with tamed Tier 1 weights so each formula gets its exact norm. Every code variable in both tracks maps straight back to one line here.

**Evidence status:** DEFINITION. Defines the exact witness majorant quantities and full-versus-working norm conventions shared by Track 2 and Track 1B.

**Do not accidentally conclude:** Do not confuse working norms (which use the tamed face weight $\nu_k = w_{\mathrm{tame}}(k; K_N)$ in Tier 1 and the untamed weight $\sqrt{\omega(k)}$ in Tier 2 and the ball bounds) with full norms (which always use $\sqrt{\omega(k)}$); full norms are required whenever an operator acts directly in $\ell^1_{1/2}$, such as $S_{\mathrm{surf}}$ and $\mathcal{T}_{\mathrm{dev}}$.

**Try it:** Explain why $\|g\|_{\mathrm{W}} := \sum_{p=0}^d |c_p|$ rigorously bounds $\sup_{t \in [-1,1]} |\sum_{p=0}^d c_p T_p(t)|$ on the entire continuum interval $[-1,1]$ with zero grid sampling. Answer: Since $|T_p(t)| \le 1$ for every $t \in [-1,1]$ and every $p \ge 0$, $|\sum_p c_p T_p(t)| \le \sum_p |c_p|\,|T_p(t)| \le \sum_p |c_p| = \|g\|_{\mathrm{W}}$ everywhere on $[-1,1]$.

### P42. Section 5.4 part (i) first half: global bulk-boundary perturbation ratios and binary64 threshold comparison

**Where we are:** Section 5.4 paragraph (i) metric perturbation majorants and global Neumann ratio, manuscript lines 1006-1036.

**What the passage is doing:** Defines the full-norm witness metric perturbation majorants $a_{ij}^\Delta, Q_0, D_s^\Delta, D_\theta^\Delta, a_{sj,0}^\Delta$ and assembles the global bulk-boundary perturbation ratio $q_{\mathrm{glob},\pm} = C_{\mathrm{bf}}^{\mathrm{glob}}\delta L + C_{\mathrm{bF,int}}^{\mathrm{glob}}\delta B_0 + C_{\mathrm{bF,opp}}^{\mathrm{glob}}\delta B_{\mathrm{opp}}$ at $(k_0, \mu) = (1/2, 1/2)$ on $A_+$ and $(1/2, 1/4)$ on $A_-$, documenting that Track 1B checks $q_{\mathrm{glob},\pm} < 9/10$ exactly while Track 2 compares against `0.9` in binary64 ($9/10 + 2^{-53}/5 < 1$).

**In ordinary language:** Before trusting our test potential, we must prove the true Laplace operator at the test shape can be inverted! We treat the curved witness operator as a small change from our exact flat solver. We measure the total size of that change across the bulk slab, the interface, and the far wall. Each piece is multiplied by the worst-case global solver constants at the lowest wave frequency. Whenever that total ratio sits strictly below $1$, the geometric operator series converges! Look at the full code honesty at the end of this passage. Track 1B checks that the ratio sits below the exact fraction $9/10$. Track 2 checks its 192-bit interval against the float constant `0.9`, printed to all 55 digits! That constant sits a tiny $2^{-53}/5$ sliver above $9/10$, yet still far below $1$. In all three runs, the certified ratio never exceeds $0.1461$. That leaves huge safety room on both sides of the interface! Every bulk linear solve at the witness shape is therefore rock solid and fast to invert. Both independent tracks verify this bound before touching any contraction step.

**Evidence status:** ANALYTIC. Defines the certified global bulk-boundary Neumann ratio $q_{\mathrm{glob},\pm}$ and documents the exact binary64 versus rational threshold comparison in Track 2 and Track 1B.

**Do not accidentally conclude:** Do not think the binary64 threshold literal `0.9` in `mpfr_cmp_d(q, 0.9) < 0` introduces floating-point approximation into $q_{\mathrm{glob},\pm}$ itself; $q_{\mathrm{glob},\pm}$ is computed in 192-bit outward-rounded MPFR (reaching at most $0.1461$), and only $q_{\mathrm{glob},\pm} < 1$ enters the Neumann series $(1 - q_{\mathrm{glob},\pm})^{-1}$.

**Try it:** Verify that $9/10 + 2^{-53}/5$ matches the exact binary64 constant printed in line 1034, and compute the headroom below $1$ when $q_{\mathrm{glob},\pm} \le 0.1461$. Answer: $2^{-53}/5 \approx 2.220446 \times 10^{-17}$, giving $0.9000000000000000222... < 1$, while $1 - 0.1461 = 0.8539$ leaves an $85\%$ margin below $1$.

### P43. Section 5.4 part (i) second half: a posteriori witness potential error and surface pressure residual

**Where we are:** Section 5.4 paragraph (i) witness potential error and residual bound, manuscript lines 1038-1054.

**What the passage is doing:** Propagates the continuum bulk residual $r_{\mathrm{bulk},\pm}$ (in $\ell^1_0(L^2_s)$) and boundary-flux residuals $r_{\mathrm{int},\pm}, r_{\mathrm{opp},\pm}$ (in $\ell^1_{1/2}$) of $\tilde{u}_\pm$ through $(1 - q_{\mathrm{glob},\pm})^{-1}$ to bound the true potential error $\|u_\pm(\tilde{\eta}) - \tilde{u}_\pm\|_{B_0} \le \mathrm{rem}_{B_0,\pm}$, propagates trace errors $\delta\tau_\pm, \delta p_\pm, \delta W_\pm$ into the surface pressure error $\delta_P$, and obtains $\|F(\tilde{\eta})\|_{1/2} \le \delta_0 = \|\Pi_{\neq 0}\tilde{P}\|_{1/2} + \delta_P$ and $\Delta p(\tilde{\eta}) \ge \Delta\tilde{p}_{\mathrm{lo}} - \delta_P$.

**In ordinary language:** Here is why a test potential polynomial never needs to be trusted on faith! Even if it started from a float guess, we plug it into the exact transformed PDE. Using strict polynomial math, we measure its true mismatch in the bulk slab and on both walls. Every high-degree product and series tail is kept as a strict upper bound! Dividing that total mismatch by one minus the bulk ratio bounds the true field error. Across all three runs, that true field error sits down near $10^{-14}$ to $10^{-12}$! Next, we multiply that bulk field error by the surface trace factors. That bounds how far the true surface slopes can sit from our witness slopes. Plugging those slope bars into the difference-of-squares rule bounds the extra surface pressure error! Finally, we add that pressure error onto the direct zero-mean pressure mismatch. That sum gives our strict starting residual at the center of the ball! Because the witness was built to high order, this starting residual is smaller than ten to the minus ten.

**Evidence status:** ANALYTIC. Derives the a posteriori bulk potential-error enclosure $\mathrm{rem}_{B_0,\pm}$ and surface pressure residual bound $\delta_0$.

**Do not accidentally conclude:** Do not compute $\|F(\tilde{\eta})\|_{1/2}$ simply as $\|\Pi_{\neq 0} P(\tilde{\eta}, \tilde{u}_+, \tilde{u}_-)\|_{1/2}$ ignoring the bulk potential solve error; $\tilde{u}_\pm$ is only an approximate harmonic potential, so the propagated potential error $\delta_P$ from $\mathrm{rem}_{B_0,\pm}$ is mandatory for a rigorous bound on $F(\tilde{\eta})$.

**Try it:** Verify the quadratic perturbation identity $\frac{1}{2}((U + \delta)^2 - U^2) = \frac{1}{2}(2 U + \delta)\delta$ used in line 1043 and check that taking $\ell^1_{1/2}$ norms gives $\le \frac{1}{2}(2\|U\| + \|\delta\|)\|\delta\|$. Answer: $(U + \delta)^2 - U^2 = 2U\delta + \delta^2 = (2U + \delta)\delta$, so submultiplicativity in $\ell^1_{1/2}$ yields $\frac{1}{2}(2\|U\| + \|\delta\|)\|\delta\|$.

### P44. Section 5.4 part (ii) forcing majorants: single-beat outer-half split and positive multi-beat remainders

**Where we are:** Section 5.4 paragraph (ii) coefficient-derivative and forcing majorants, manuscript lines 1056-1103.

**What the passage is doing:** Assembles the single-beat (`sb`) and multi-beat (`mb`) bulk, interface, opposite-face, and magnetic-forcing majorants ($f_{\mathrm{b}}, f_0, f_{\mathrm{opp}}, f_3$) per unit $\ell^1_{3/2}$ for one incoming mode $k_{\mathrm{in}}$: splits $f_{\mathrm{b}}^{\mathrm{sb}}$ on $A_+$ across $[0, S/2]$ ($\mathcal{U}_{H,\mathrm{in}}^{\mathrm{M}} D_{L,0}$) and $[S/2, S]$ (using $e^{-k_{\mathrm{in}}S/2}$ and $v_{\mathrm{out}}$ from Lemma 4.2), inserts the seven positive remainders $\mathcal{R}_1, \dots, \mathcal{R}_7 \ge 0$ of Proposition 5.2 into the multi-beat terms, and documents the conservative factor $2$ at $s = +S$.

**In ordinary language:** Now we build the column contraction bound for one incoming wave mode! When we nudge the dividing surface in one wave direction, the slab coordinate shift changes everywhere. That coordinate change creates forcing terms in the linearized potential problem in four distinct places. Those four places are the bulk slab, the interface, the far wall, and the surface magnetic data. Every forcing source is split cleanly into a single-beat part and a multi-beat part. Single-beat terms stay at high output wave numbers and earn the sharper outer solver constants! Multi-beat terms can scatter down to low waves, so they pay the global solver constants. Look at two key engineering touches here! First, on the outer slab, single-beat bulk forcing splits the witness potential into inner and outer halves. On the outer half near the wall, our midpoint exponential decay lemma shrinks high-wave coupling sharply! Second, every multi-beat remainder plugs in the seven positive symbols from our remainder proposition. Thus zero unsafe interval subtractions appear anywhere!

**Evidence status:** ANALYTIC. Assembles the cancellation-free single-beat and multi-beat forcing majorants matching `mpfr/tiers12_iv.h` and `dyadic_tiers12.py` line for line.

**Do not accidentally conclude:** Do not mistake the core-face factor $2$ applied in $f_{\mathrm{opp}}^{\mathrm{mb}}$ at $s = +S$ for an under-approximation; at $s = -S$ the factor $2$ is required by Lemma 4.6(1), while applying it at $s = +S$ as well only makes the certified upper bound slightly more conservative.

**Try it:** Check why $1 + e^S = 3$ in line 1103 gives the coefficient $3\sqrt{2} c_{d1}$ inside $e^{-k_{\mathrm{in}}S/2}(2 c_0 + 3\sqrt{2} c_{d1})$ on $A_+$. Answer: In $D_{L,0} = 3 v_{hs0} + 2 c_0 + \sqrt{2}(1 + e^{s_{\max}})c_{d1}$, on $A_+$ we have $s_{\max} = S = \ln 2$, so $1 + e^S = 1 + 2 = 3$.

### P45. Section 5.4 part (ii) potential correction: split Neumann ratios, opposite-face decay, and trace bounds

**Where we are:** Section 5.4 paragraph (ii) split Neumann ratios and potential-correction bounds, manuscript lines 1105-1159.

**What the passage is doing:** Splits the bulk-boundary perturbation ratio acting on $\phi^{\mathrm{lin}}[\hat{e}_{k_{\mathrm{in}}}]$ into $q_\pm^{\mathrm{sb}}$ (inverted with `out` constants) and $q_\pm^{\mathrm{mb}}$ (inverted with `glob` constants, both using `in` traces of $\phi^{\mathrm{lin}}$ and $\operatorname{sech}$ opposite-face attenuation from Lemma 4.3(3), with $\delta B_{\mathrm{opp}} = 0$ on the shell core for $\phi^{\mathrm{lin}}_-$), combines $\Theta_1^\star + \Theta_2^\star + \Theta_3^\star = \Psi_\pm^\star$, sums the multi-beat Neumann tail $\Psi_\pm^{\mathrm{tail}}$ via $q_{\mathrm{glob},\pm}/(1 - q_{\mathrm{glob},\pm})$, and forms $\mathcal{Q}_+ + \mathcal{Q}_-$ bounding $d_u N(0)[\psi]$.

**In ordinary language:** With the forcing bounds ready, we now enclose the linear potential correction itself! Three source channels drive this correction. Channels one and three come from shape changes acting on the witness field and background loops. Channel two comes from the curved metric gap acting on the flat linear field! Because that flat linear field lives at the incoming wave, one beat shifts it only to the output floor. So its single-beat part also earns the sharper outer solver bounds! Better yet, in the flat linear problem, our test ripple moves ONLY the dividing surface. It does not move the outer metal wall or the inner core ring! Thus the flat linear field obeys zero-flux rules on both far walls. Our far-wall lemma then gives a fast hyperbolic secant decay across the slab width. On the bent ring's smooth inner shell, that far-wall term on the flat field is zero outright! Last, summing the geometric series bounds the third surface pressure channel cleanly. Every single-beat and multi-beat path is now accounted for without gaps.

**Evidence status:** ANALYTIC. Derives the single-beat/multi-beat potential-correction bounds $\Psi_\pm^{\mathrm{sb}}, \Psi_\pm^{\mathrm{tail}}$ and third-channel bound $\mathcal{Q}_+ + \mathcal{Q}_-$.

**Do not accidentally conclude:** Do not set the opposite-face term of $q_{\mathrm{glob},-}$ to zero on the toroidal-shell core; setting $\delta B_{\mathrm{opp},1} = \delta B_{\mathrm{opp,rem}} = 0$ applies ONLY to $\mathcal{K}(\tilde{\eta})\phi^{\mathrm{lin}}_-$ (where $\partial_s\phi^{\mathrm{lin}}_-(-S) = 0$), whereas $q_{\mathrm{glob},-}$ acts on general functions in the Neumann series and retains its nonzero opposite-face term.

**Try it:** Check the Neumann-series tail formula: if $\psi = \psi_1^{\mathrm{sb}} + \psi_1^{\mathrm{mb}} + \sum_{j \ge 1} \mathcal{K}^j(\psi_1^{\mathrm{sb}} + \psi_1^{\mathrm{mb}})$ with $\|\mathcal{K}\| \le q < 1$, verify that $\|\psi - \psi_1^{\mathrm{sb}}\| \le \|\psi_1^{\mathrm{mb}}\| + (\|\psi_1^{\mathrm{sb}}\| + \|\psi_1^{\mathrm{mb}}\|) q/(1 - q)$. Answer: Subtracting $\psi_1^{\mathrm{sb}}$ leaves $\psi_1^{\mathrm{mb}} + (\sum_{j=1}^\infty \mathcal{K}^j)(\psi_1^{\mathrm{sb}} + \psi_1^{\mathrm{mb}})$, and $\sum_{j=1}^\infty q^j = q/(1 - q)$.

### P46. Section 5.4 part (ii) surface assembly: cancellation-free column bound and Tier 1 and Tier 2 evaluation

**Where we are:** Section 5.4 paragraph (ii) surface terms, column bound, and Tier 1/Tier 2 specialization, manuscript lines 1161-1200.

**What the passage is doing:** Defines the surface denominator bound $S_{\mathrm{surf}} < 1$ (full norms), $S'_{\mathrm{surf}}$, direct surface bound $\Sigma_{\mathrm{surf}}$ (including cross term $\Sigma_\times$), full numerator bound $\bar{N}$ (retaining $\frac{1}{2} I^2 e^{-2\tilde{\eta}}$), and four-channel trace-deviation bound $\mathcal{T}_{\mathrm{dev}}$ (full norms), combines all six channels into $\kappa_{\mathrm{col}}$, verifies every subtraction is cancellation-free, and specifies the exact Tier 1 ($k_{\mathrm{in}} = 10$) and Tier 2 ($308$ modes, excluding the odd-symmetry-forbidden $(0,0)$ output) evaluations.

**In ordinary language:** Now all six pieces of the linear surface gap unite into one master column formula! Let us trace how each piece is bounded with zero risky minus signs. First, the surface bottom shift measures how far the bottom geometry factor sits from $1$ in full norm. Dividing $1$ by one minus that shift bounds the inverse bottom factor. Subtracting $1$ from it bounds the sixth channel! Second, the direct surface sum bounds channels one and two. Meanwhile, the full top bound keeps the mean pressure term and multiplies the bottom slope for channel five! Third, our four-channel trace lemma bounds channel four in full norm. Next, the text checks every single minus sign in the whole chain. Each minus sign either takes an exact $1$ or $1 + 2x$ from a rising curve, or forms a positive bottom floor! Tier 1 runs this falling formula once at wave $10$. Tier 2 checks all $308$ low modes, using odd-sine parity to skip the zero mode! Together Tier 1 and Tier 2 cover almost the whole wave lattice. Only a few dozen stubborn low modes remain for Tier 3.

**Evidence status:** ANALYTIC. Completes the cancellation-free column bound $\kappa_{\mathrm{col}}$ and proves its validity across both Tier 1 ($k_0 \ge 10$) and Tier 2 ($k_0 < 10$).

**Do not accidentally conclude:** Do not think excluding $k + \sigma b = (0,0)$ from the Tier 2 output-floor minimization omits a nonzero harmonic; reflection parity $(\theta,\phi) \mapsto (-\theta,-\phi)$ forces all potentials and forcing terms to be odd-sine series whose $(0,0)$ Fourier coefficient vanishes identically.

**Try it:** Verify that $g(x) = e^{2x} - 1 - 2x$ is strictly increasing and nonnegative for $x \ge 0$. Answer: $g(0) = 0$ and $g'(x) = 2(e^{2x} - 1) \ge 0$ for all $x \ge 0$ (equivalently $g(x) = \sum_{j=2}^\infty (2x)^j / j! \ge 0$).

### P47. Section 5.4 part (iii): Tier 3 exact linearized BVP routing and master contraction constant

**Where we are:** Section 5.4 paragraph (iii) Tier 3 replacement and assembly of $\kappa_0$, manuscript lines 1202-1215.

**What the passage is doing:** Documents the $0.70$ routing comparison ($7/10$ in Track 1B versus binary64 `0.70` in Track 2, both valid routings), defines the Tier 3 exact linearized BVP column bound $\kappa_{\mathrm{T3}}(k)$ (retaining $\tilde{P}$ with its $(0,0)$ mean pressure before applying $\Pi_{\neq 0}$ and adding the a posteriori BVP and witness-pressure error $\varepsilon_{\mathrm{T3}}(k)$), and sets $\kappa_0 = \max(\kappa_{\mathrm{tail}}, \max_{k \in \mathrm{T2}}\kappa_{\mathrm{col}}(k), \max_{k \in \mathrm{T3}}\kappa_{\mathrm{T3}}(k)) < 1$.

**In ordinary language:** Why do low modes near the exterior shear-null ridge get Tier 2 bounds above $0.70$ when their true ratio is below $0.01$? Because Tier 2 adds worst-case norms without letting positive and negative wave phases cancel! Whenever a low mode's Tier 2 bound exceeds $0.70$, the certifier routes that mode to Tier 3 instead. Notice again the full arithmetic transparency! Track 1B compares against exact $7/10$, while Track 2 compares against the double-precision literal `0.70` printed in full. Either routing is valid because both Tier 2 and Tier 3 give strict upper bounds on the exact same column norm! In Tier 3, the code solves the full linearized bulk-interface PDE in that wave direction using 192-bit polynomials. It bounds the tiny PDE solve error afterward using global Bochner constants. Then it subtracts the flat diagonal term right inside the wave series, keeping full mean pressure in the quotient term before dropping the mean! Dividing by a downward-rounded mode weight and taking the maximum across all three tiers gives $\kappa_0 < 1$. That step finishes the linear contraction check across the entire half-lattice!

**Evidence status:** ANALYTIC. Defines the Tier 3 exact linearized BVP column certificate $\kappa_{\mathrm{T3}}(k)$ and the exhaustive supremum bound $\kappa_0 \ge \sup_{k \in \Lambda_+} \kappa_k$.

**Do not accidentally conclude:** Do not think a difference in routing near $0.70$ could create a gap in $\kappa_0$; every low mode is partitioned into $\mathrm{T2} \sqcup \mathrm{T3}$, and both $\kappa_{\mathrm{col}}(k)$ and $\kappa_{\mathrm{T3}}(k)$ are valid upper bounds on $\|D_0^{-1} DF(\tilde{\eta})[\hat{e}_k] - \hat{e}_k\|_E$.

**Try it:** Explain why dividing by the downward-rounded lower bound $w_E(k)_{\mathrm{lo}} > 0$ gives an upper bound on $\|D_0^{-1}(DF(\tilde{\eta})[\hat{e}_k] - D_0 \hat{e}_k)\|_E$. Answer: Since $\hat{e}_k = e_k / w_E(k)$ and $D_0^{-1} : \ell^1_{1/2,\mathrm{even}} \to E$ is an isometry, $\|D_0^{-1} DF(\tilde{\eta})[\hat{e}_k] - \hat{e}_k\|_E = \|DF(\tilde{\eta})[e_k] - d(k)e_k\|_{1/2} / w_E(k)$, which increases when $w_E(k)$ is replaced by $0 < w_E(k)_{\mathrm{lo}} \le w_E(k)$.

### P48. Section 5.4 part (iv) opening: guard-set majorant enlargement and uniform ball-invertibility check

**Where we are:** Section 5.4 paragraph (iv) enlarged guard-set majorants and $q_{\mathrm{ball},\pm}$, manuscript lines 1217-1234.

**What the passage is doing:** Defines the global coercivity constants $c_{\min,\mathrm{glob}}, C_{\mathrm{inv,glob}} = 1/c_{\min,\mathrm{glob}}, C_{w,\pm,\mathrm{glob}}$ and uniform worst-case extension bounds ($c_0^{\mathrm{g}}, c_{d1}^{\mathrm{g}}, v_{hs12}^{\mathrm{g}}, v_{hs0}^{\mathrm{g}}, v_{\mathrm{opp}}^{\mathrm{g}}$) across all $k_{\mathrm{in}}$ ($\omega_{\mathrm{in}} \ge 3/2$), enlarges the witness bulk and face majorants by $r_{\mathrm{guard}} = 10^{-5}$ (with untamed $\nu_{1,0} = \sqrt{2}$, leaving fixed wall/core values and $\|L_0\tilde{h}_\pm\|$ un-enlarged because $L_0$ annihilates extensions of $v$), and certifies $q_{\mathrm{ball},\pm} < 1$ uniformly over the entire guard set.

**In ordinary language:** Bounding the map slope right at the witness center is only half of the contraction test. We also need a uniform cap on how fast that slope bends anywhere inside our candidate ball! Instead of recomputing second-derivative bounds for every trial radius, both tracks work on one fixed guard set. Every shape in the guard set differs from the witness in the $3/2$ slope norm by at most $10^{-5}$. How do we bound all metric factors across infinitely many shapes in that guard set at once? Simply add $10^{-5}$ times the worst-case unit extension constants directly onto every witness majorant! On the outer slab that worst-case interface slope factor is $18/11$, and on the inner slab it is $1$. Notice what does NOT need to be enlarged! Moving the dividing surface does not change the fixed outer wall shape or the inner core shape at $s = \pm S$. And the flat operator $L_0$ sends every exact harmonic extension of $v$ to zero! At these enlarged majorants, both tracks verify the ball perturbation ratio stays below $1$.

**Evidence status:** ANALYTIC. Establishes uniform guard-set majorant enclosures and bulk operator invertibility $q_{\mathrm{ball},\pm} < 1$ for all $\|v\|_{3/2} \le 10^{-5}$.

**Do not accidentally conclude:** Do not use tamed Tier 1 weights when enlarging face majorants on the guard set; this passage explicitly requires untamed $\ell^1_{1/2}$ face weights ($\nu_{1,0} = \sqrt{2}$) across the entire guard-set ball calculation.

**Try it:** Check why $C_{\mathrm{ea}}(k_{\mathrm{in}}) = \coth(k_{\mathrm{in}}\ln 2) + k_{\mathrm{in}}/[2(k_{\mathrm{in}}-1)(1+k_{\mathrm{in}})]$ for $k_{\mathrm{in}} \ge 2$ is strictly dominated by $v_{hs12}^{\mathrm{g}} = 18/11$. Answer: Both terms decrease in $k_{\mathrm{in}} \ge 2$, so $C_{\mathrm{ea}}(k_{\mathrm{in}}) \le C_{\mathrm{ea}}(2) = 17/15 + 1/3 = 22/15 \approx 1.4667 < 18/11 \approx 1.6364$.

### P49. Lemma 5.3 statement: well-posed bulk-boundary reduction and real-analyticity on the guard set

**Where we are:** Section 5.4 statement of Lemma 5.3, manuscript lines 1236-1249.

**What the passage is doing:** States Lemma 5.3 on the guard set $\mathcal{G} = \{\tilde{\eta} + v : C_{\mathrm{inv,glob}}\|v\|_E \le r_{\mathrm{guard}}\}$ using the flat odd-sine solver $\mathcal{S}_\pm$ and perturbation operator $\mathcal{K}(\eta)$: for every $\eta \in \mathcal{G}$, (1) $J > 0$, $\rho > 0$, and $\|\mathcal{K}(\eta)\|_{\mathcal{L}(B_0)} \le q_{\mathrm{ball},\pm} < 1$; (2) $u \in B_0$ solves the pulled-back problem if and only if $u = \mathcal{K}(\eta)u + G(\eta)$, giving the unique solution $u_\pm(\eta) = (I - \mathcal{K}(\eta))^{-1}G(\eta)$; and (3) $\eta \mapsto u_\pm(\eta)$ and $\eta \mapsto F(\eta)$ are real-analytic on a neighborhood of $\mathcal{G}$ with exact derivative formulas $u'$ and $u''$.

**In ordinary language:** Up to now we wrote down derivative bounds around our test shape. Yet those formulas assume every nearby shape has one unique, smoothly varying magnetic field! This lemma proves that core fact across the whole guard set. Pick any test shape inside the guard set. We rewrite its slab PDE and wall rules as a fixed-point problem for our flat solver. Part one proves two vital geometric safety facts. Both the coordinate Jacobian and the ring radius factor stay positive at every point in space! At the same time, the perturbation operator norm stays strictly below $1$ across the whole guard set. Part two proves that solving the slab PDE is equivalent to solving that operator equation. So the geometric series produces the one and only potential in our bulk space! Part three proves that both the potential and the surface pressure map vary as convergent power series in the shape. That smoothness makes taking first and second shape derivatives completely rigorous everywhere in the ball! No hidden corner of the ball can lose well-posedness or break the Taylor remainder bound.

**Evidence status:** ANALYTIC. States the guard-set well-posedness, coordinate non-degeneracy, and real-analytic dependence lemma justifying the Taylor-integral contraction bounds.

**Do not accidentally conclude:** Do not assume real-analyticity of $\eta \mapsto F(\eta)$ holds for arbitrarily large shapes $\eta \in E$; Lemma 5.3 establishes non-degeneracy ($J > 0, \rho > 0$) and operator invertibility ($\|\mathcal{K}(\eta)\| < 1$) specifically on a neighborhood of the certified guard set $\mathcal{G}$.

**Try it:** Differentiate $(I - \mathcal{K}(z)) u(z) = G(z)$ once and twice along $v$ to verify the formulas for $u'$ and $u''$ in line 1247. Answer: First derivative: $u' = (I - \mathcal{K})^{-1}(G' + \mathcal{K}' u)$; second derivative: $u'' = (I - \mathcal{K})^{-1}(G'' + \mathcal{K}'' u + 2\mathcal{K}' u')$.

### P50. Proof of Lemma 5.3: Bochner-Phillips and Grochenig Wiener lemmas for Banach-algebra analyticity

**Where we are:** Section 5.4 complete proof of Lemma 5.3, manuscript lines 1251-1261.

**What the passage is doing:** Proves all three parts of Lemma 5.3: deduces $J \ge \check{J}^{\mathrm{b}} > 0$, $\rho \ge \check{\rho}^{\mathrm{b}} > 0$, and $\|\mathcal{K}(\eta)\| \le q_{\mathrm{ball},\pm} < 1$ from the enlarged majorants; verifies algebraic equivalence of the conormal boundary-value problem with $u = \mathcal{K}(\eta)u + G(\eta)$; and invokes Bochner-Phillips's vector-valued Wiener lemma in $\ell^1_0(\mathbb{Z}^2; C^0(A_\pm))$ for $J^{-1}, \rho^{-1}$ and Grochenig's weighted Wiener lemma in $\ell^1_{1/2}(\mathbb{Z}^2)$ (since $\lim_{j\to\infty}\omega(j k)^{1/(2j)} = 1$) for $D(\eta)^{-1}, \rho_0^{-1}$ to prove real-analyticity and exact Frechet derivatives.

**In ordinary language:** Part three of this proof brings a classic result of wave analysis into our proof! Suppose a positive function like the Jacobian has a convergent wave sum and never hits zero anywhere. Does one over the Jacobian also have a convergent wave sum? When its gap from $1$ has norm below $1$, a plain power series works. Even more broadly, Wiener's theorem by Bochner and Phillips proves an inverse exists in the bulk space whenever the function never hits zero! What about on the dividing surface, where our wave sum carries square-root frequency weights? Because a square-root weight grows much slower than any exponential, its root limit equals $1$. Grochenig's theorem proves that any nowhere-zero surface function also has a smooth inverse inside that weighted space! Thus dividing by the surface denominator stays inside the space and varies smoothly. A Frechet derivative is the best linear rule for how an operator changes along a step. Since every step in the chain is analytic, first and second Frechet derivatives are completely sound!

**Evidence status:** ANALYTIC. Rigorous functional-analytic proof of guard-set well-posedness and real-analyticity via vector-valued and weighted Wiener algebra theorems.

**Do not accidentally conclude:** Do not confuse pointwise positivity $D(\eta)(\theta,\phi) \ge 1$ with $\|D(\eta) - 1\|_{1/2} < 1$; while Grochenig's weighted Wiener lemma guarantees $D(\eta)^{-1} \in \ell^1_{1/2}$ from pointwise positivity alone, quantitative norm bounds in the certifiers still check $S_{\mathrm{b}} < 1$ so $\|D(\eta)^{-1}\|_{1/2} \le (1 - S_{\mathrm{b}})^{-1}$.

**Try it:** Verify $\lim_{j \to \infty} \omega(j k)^{1/(2 j)} = 1$ for $\omega(j k) = 1 + j |k|$ ($|k| > 0$). Answer: $\ln(\omega(j k)^{1/(2j)}) = \frac{\ln(1 + j |k|)}{2 j} \to 0$ as $j \to \infty$, so $\omega(j k)^{1/(2j)} \to e^0 = 1$.

### P51. Section 5.4 part (iv) bulk derivatives: first and second Frechet derivative majorants of slab operators

**Where we are:** Section 5.4 paragraph (iv) first and second bulk operator derivative bounds, manuscript lines 1263-1306.

**What the passage is doing:** Derives explicit guard-set upper bounds $D^1 x, D^2 x$ per unit $\|v\|_{3/2} = 1$ (using $D^2 h = 0$ because $h_\pm$ is affine in $v$) for $\rho, \rho^{-1}, e^{2h}, J^{-1}, \rho^{-1}e^{2h}, N_{ss}$, all five metric perturbations $a_{ij}$, the five-component contraction $Q_1, Q_2$, and the nondivergence bulk operator derivatives $D^j D_s, D^j D_\theta, D^j L$ ($j = 1, 2$).

**In ordinary language:** To bound the second-slope bending rate from scratch, we never use step-size finite differences! Instead, we apply the chain rule and product rule twice to every metric term on the guard set. One big shortcut helps right at the start! The coordinate shift solves a linear equation driven by the surface step. So the coordinate shift varies linearly with that surface step! That means the second derivative of the coordinate shift itself equals zero! Every second derivative of the slab PDE comes only from curved products and fractions of that linear shift. Look at one over the Jacobian as a clear example. Its first derivative scales like one over the Jacobian squared. Its second derivative scales like $2$ over the Jacobian cubed! In the exact same way, we differentiate the exponential factor and the inverse ring factor once and twice. Walking up to all five metric entries and radial divergence sums, every first and second slope cap is a pure sum of positive products! Each product adds up cleanly in interval math with zero step-size error.

**Evidence status:** ANALYTIC. Explicit first- and second-order Frechet derivative majorants of all pulled-back bulk PDE coefficients on the guard set.

**Do not accidentally conclude:** Do not drop the cross term $2 D^1 a : \mathbf{c}$ inside $Q_2 = D^2 a : \mathbf{h}^{\mathrm{b}} + 2 D^1 a : \mathbf{c}$ when using $D^2 h = 0$; although $D^2(\mathcal{D}_2 h) = 0$, the bilinear product $a : \mathcal{D}_2 h$ has second derivative $(D^2 a) : \mathcal{D}_2 h + 2 (D^1 a) : D^1(\mathcal{D}_2 h)$.

**Try it:** Differentiate $f(t) = (1 + t s)^{-1}$ twice with respect to $t$ and check why $D^1 J^{-1} = (\check{J}^{\mathrm{b}})^{-2} v_{hs0}^{\mathrm{g}}$ and $D^2 J^{-1} = 2 (\check{J}^{\mathrm{b}})^{-3} (v_{hs0}^{\mathrm{g}})^2$. Answer: $f'(t) = -s (1 + t s)^{-2}$ and $f''(t) = 2 s^2 (1 + t s)^{-3}$; bounding $|s| \le v_{hs0}^{\mathrm{g}}$ and $|(1 + t s)^{-1}| \le (\check{J}^{\mathrm{b}})^{-1}$ yields both bounds.

### P52. Section 5.4 part (iv) ball assembly: potential derivative bounds and Lipschitz constants for T and pressure

**Where we are:** Section 5.4 paragraph (iv) boundary derivatives, $M_{\phi_0, \phi_1, \phi_2}$, $L_{\Delta p}$, $L_2$, and $\Delta p_{\mathrm{lo}}(r)$, manuscript lines 1307-1347.

**What the passage is doing:** Specializes $D^1, D^2$ to the interface $s = 0$ and opposite faces $s = \pm S$ (separating the flat linear forcing $C_{w,\pm,\mathrm{glob}}\|v\|_E$ from $D^1 g_{\mathrm{int}}$), forms $M_{A_j}, M_{g_j}$ and the potential derivative bounds $M_{\phi_0}, M_{\phi_1}, M_{\phi_2}$ divided by $1 - q_{\mathrm{ball},\pm}$, applies the quotient rule to $P = N/D$ per unit $\|v\|_E$ to obtain $L_{\Delta p}$ and $L_2$, and writes the certified pressure lower bound $\Delta p_{\mathrm{lo}}(r) = \Delta\tilde{p}_{\mathrm{lo}} - (L_{\Delta p} r + \delta_P)$.

**In ordinary language:** Now we carry those bulk derivative bounds all the way to the surface pressure step! First, combine the bulk operator derivatives with the interface and far-wall boundary derivatives. That gives uniform caps on how fast the slab operator and boundary forcing change along any unit step. Notice a smart refinement in the first derivative of the interface forcing! We peel off the flat linear forcing and bound it directly per unit energy norm. That avoids paying an extra global norm-conversion factor on the largest term! Dividing by one minus the ball perturbation ratio gives three clean numbers. They bound the potential itself, its first shape derivative, and its second shape derivative across the guard set! Multiplying those three numbers by the global surface trace factors bounds the surface field slopes and their derivatives. Finally, applying the first and second quotient rules to the pressure fraction gives two vital caps at once! One bounds how fast mean pressure can drift, and the other bounds how fast the contraction slope can bend!

**Evidence status:** ANALYTIC. Completes the closed-form guard-set derivation of $L_2$, $L_{\Delta p}$, and $\Delta p_{\mathrm{lo}}(r)$ implemented in `mpfr/ball_l2_iv.h` and `dyadic_ball_l2.py`.

**Do not accidentally conclude:** Do not think $L_2$ or $L_{\Delta p}$ depends on the trial radius $r$; both constants are evaluated once on the fixed guard set $\|v\|_{3/2} \le 10^{-5}$ and apply unchanged to every ball $B_r(0)$ inside that guard set.

**Try it:** Differentiate $(N/D)' = N'/D - N D'/D^2$ once more and check the four terms of $L_2$. Answer: $(N/D)'' = N''/D - 2 N' D' / D^2 - N D'' / D^2 + 2 N (D')^2 / D^3$; taking upper bounds with $1/D \le (1 - S_{\mathrm{b}})^{-1}$ reproduces all four terms of $L_2$.

### P53. Section 5.4 part (v): trial radius, guard inequality, rational gate handoff, and nested ball inclusion

**Where we are:** Section 5.4 paragraph (v) closure inequalities and relation between $r_E$, $r_{E,\mathrm{1B}}$, and $r_{\mathrm{lean}}$, manuscript lines 1349-1359.

**What the passage is doing:** Defines the trial radius $r_E = 2\delta_0/(1 - \kappa_0)$, states the four closure checks (guard $C_{\mathrm{inv,glob}} r_E \le r_{\mathrm{guard}}$, $K_{\mathrm{lip}}(r_E) < 1$, $T_{\mathrm{self}}(r_E) < r_E$, $\Delta p_{\mathrm{lo}}(r_E) > 0$), explains Track 1B's own trial radius $r_{E,\mathrm{1B}}$ and the rational gate comparisons ($\delta_0 \le g_\delta, \kappa_0 \le g_\kappa, L_2 \le g_L, \Delta p_{\mathrm{lo}}(r_{\mathrm{lean}}) \ge g_{\Delta p}$, mode gates, and guard at $r_{\mathrm{lean}}$) passed to Lean 4, and verifies $r_{\mathrm{lean}} < r_E$ from the printed bounds.

**In ordinary language:** Here all three verification tracks shake hands across a clean mathematical bridge! First, Track 2 forms its trial ball radius as twice the center residual divided by one minus the linear slope. Then it verifies four strict checks! The ball stays inside the $10^{-5}$ guard set, its Lipschitz slope stays below $1$, the map sends the ball inside itself, and pressure stays positive! Track 1B independently forms its own dyadic trial radius and passes the exact same four checks! Second, how does Lean 4 check the contraction without reading binary intervals? Both C and Python compare their certified bounds against simple exact fraction gates at a clean rational sub-ball radius! Lean 4 then checks the self-map and Lipschitz inequalities on that rational sub-ball using exact fraction math! What links the two balls? In all three runs, the printed lower bound on the real ball radius sits strictly above the rational Lean radius! So the Lean ball sits inside the wider uniqueness ball, and both trap the exact same unique solution!

**Evidence status:** ANALYTIC. Documents the exact closure inequalities and cross-track rational gate handoff between Track 2, Track 1B, and Track 3.

**Do not accidentally conclude:** Do not assume either C or Python runs a direct code comparison `r_lean < r_E`; this passage states transparently that neither certifier compares `r_lean` with `r_E` in code, and instead $r_{\mathrm{lean}} < r_E$ follows directly from the printed lower bounds on $r_E$ in Table 3.

**Try it:** Verify why subtracting $1$ unit in the fifth significant digit from an upward-rounded five-digit display of $r_E$ ($2.1108 \times 10^{-11} \to 2.1107 \times 10^{-11}$) gives a lower bound on $r_E$. Answer: An upward-rounded five-digit decimal display $d \times 10^{-e}$ of $x > 0$ satisfies $x > (d - 10^{-4}) \times 10^{-e}$, giving $r_E > 2.1107 \times 10^{-11} > 2 \times 10^{-11}$.

### P54. Proposition 5.4 statement: upgrading sequence-space fixed points to classical smooth equilibria

**Where we are:** Section 5.4 statement of Proposition 5.4, manuscript lines 1361-1370.

**What the passage is doing:** States Proposition 5.4 for any $\eta \in \mathcal{G}$ and its unique bulk potentials $u_\pm(\eta) \in B_0$: (1) $\eta \in C^{1,1/2}(\mathbb{T}^2)$ with $\sup|\nabla\eta| \le 2\|\eta\|_{3/2}$ and $C^{0,1/2}$ gradient seminorm $\le 4\|\eta\|_{3/2}$; (2) $h_\pm, u_\pm \in C^1(\overline{A_\pm}\times\mathbb{T}^2)$ and $\Psi_\pm$ is a $C^1$ diffeomorphism onto the physical regions; (3) $\mathbf{B}_\pm = \nabla\Phi_\pm$ are $C^\infty$ harmonic in $\Omega_\pm(\eta)$ and continuous up to the boundaries with pointwise $\mathbf{B}_\pm \cdot \mathbf{n} = 0$ and pointwise pressure jump $\Delta p(\eta)$ when $F(\eta) = 0$; and (4) in the straight solid core, $\Phi_-$ extends harmonically across $R = r_0 = 1/2$ and the axis $R = 0$.

**In ordinary language:** Pause and ask a vital physics question! Banach's theorem gave us a wave list whose transformed wave error is zero. Does that wave list draw a smooth, non-folding surface in real space? And do the magnetic fields solve Laplace's equation at every point inside and across the axis? Without this result, someone could ask if we only found a formal wave sum! Four clear facts close that gap. First, the $3/2$ wave weight forces surface slopes to be continuous with square-root smoothness. Second, both the slab map and the slab potentials have continuous first slopes up to every wall. And the slab map is a smooth one-to-one map onto the real space regions! Third, pushing back to real space gives smooth harmonic magnetic fields inside each region. Field lines run tangent to every wall at every point, and the pressure jump is constant everywhere! Fourth, in the straight solid tube, the inner field joins smoothly across radius $1/2$ and right across the center axis! Thus the wave fixed point is a genuine smooth physical solution in three dimensions.

**Evidence status:** ANALYTIC. Classical regularity and physical push-forward proposition connecting the Banach fixed point in $E$ to classical solutions of the free-boundary PDE system.

**Do not accidentally conclude:** Do not claim $\eta^* \in C^2(\mathbb{T}^2)$ from $\eta^* \in E$ alone; $\ell^1_{3/2}(\mathbb{T}^2)$ embeds into $C^{1,1/2}(\mathbb{T}^2)$ rather than $C^2$, which already suffices for a $C^1$ coordinate diffeomorphism, continuous boundary fields $\mathbf{B}_\pm$, pointwise Neumann and pressure-balance equations, and interior $C^\infty$ harmonicity.

**Try it:** Using $\sup_{\mathbb{T}^2}|\nabla\eta| \le 2\|\eta\|_{3/2}$, check how small the maximum surface slope $|\nabla\eta^*|$ is when $\|\tilde{\eta}\|_{3/2} \le 10^{-3}$ and $\|v^*\|_{3/2} \le 10^{-5}$. Answer: $\sup_{\mathbb{T}^2}|\nabla\eta^*| \le 2(10^{-3} + 10^{-5}) = 2.02 \times 10^{-3} \ll 1$, so the equilibrium interface is gently sloped everywhere.

### P55. Proof of Proposition 5.4: Holder series bounds, Weyl harmonicity, and solid-core Bessel gluing across the axis

**Where we are:** Section 5.4 complete proof of Proposition 5.4, manuscript lines 1372-1397.

**What the passage is doing:** Proves all four parts of Proposition 5.4: uses $|\sin x - \sin y| \le (2|x-y|)^{1/2}$ to bound the $C^{0,1/2}$ seminorm of $\nabla\eta$ by $4\|\eta\|_{3/2}$; dominates the series of $h_\pm, u_\pm$ and their first derivatives uniformly using Lemma 4.1 and Proposition 4.5 (plus an averaged $L^2$ argument for $\sup |k_n u_k|$); applies the inverse function theorem ($J > 0, \rho > 0$), change of variables, and Weyl's lemma to obtain $C^\infty$ interior harmonicity and pointwise boundary conditions; and glues $\Phi_-$ across $R = r_0 = 1/2$ to the modified-Bessel core series $\Phi_-^{\mathrm{core}}$ on $0 \le R \le 1/2$.

**In ordinary language:** Every step of this smoothness proof uses direct calculus! First, why does a finite $3/2$ wave sum give a square-root smooth slope? The gap between two sine values never exceeds the square root of twice their angle gap! That costs half a power of wave size on top of the first slope's full power, totaling $3/2$! Second, our uniform bulk solver bounds cap every mode of the slab fields and their first slopes. Thus their wave sums converge uniformly right up to the walls! That gives continuous first slopes everywhere on the closed slabs. Since the Jacobian stays positive, radius rises strictly across each slab. The inverse function theorem then makes the coordinate map globally one-to-one and smooth! Third, changing variables in the integral test and using our Piola rules proves weak harmonicity. Weyl's theorem then upgrades weak harmonic fields to smooth fields at every inside point! Fourth, in the solid tube, matching height and radial slope at radius $1/2$ glues the slab field smoothly across the center line!

**Evidence status:** ANALYTIC. Complete proof of classical interior smoothness, pointwise boundary conditions, and solid-core axis regularity.

**Do not accidentally conclude:** Do not worry about a multivalued $\theta$ singularity at the solid cylinder axis $R = 0$ in part (4); because $B_{\theta,-} = 0$ in the inner plasma region, no multivalued $\theta$ circulation term exists inside $\Omega_-(\eta)$ and $R = 0$ is an ordinary interior harmonic point.

**Try it:** Verify $|\sin x - \sin y| \le \sqrt{2|x - y|}$ for all $x, y \in \mathbb{R}$. Answer: Since $|\sin x - \sin y| \le 2$ and $|\sin x - \sin y| \le |x - y|$, multiplying the two bounds gives $|\sin x - \sin y|^2 \le 2 |x - y|$.

### P56. Corollary 5.5 and final QED: uniqueness of weak potentials and synthesis of Theorems 1.1 and 1.2

**Where we are:** Section 5.4 Corollary 5.5, its proof, and final proof of Theorems 1.1 and 1.2, manuscript lines 1399-1407.

**What the passage is doing:** States and proves Corollary 5.5 showing that for any $\eta \in \mathcal{G}$, any $H^1$ weak potentials $\Phi_\pm'$ with the prescribed circulations solving $\int \nabla\Phi_\pm' \cdot \nabla\psi\,dx = 0$ differ only by additive constants from $\Phi_\pm$ (via $\int |\nabla w|^2 = 0$ on connected $\Omega_\pm(\eta)$), so $\eta \in \mathcal{G}$ is an equilibrium if and only if $F(\eta) = 0$; then combines Banach contraction on $B_{r_E}(0)$ and $B_{r_{\mathrm{lean}}}(0)$, nested uniqueness $r_{\mathrm{lean}} < r_E$, $\Delta p_{\mathrm{lo}}(r) > 0$, and $|\hat{\eta}^*_k| \ge |\hat{\tilde{\eta}}_k|_{\mathrm{lo}} - r/w_E(k)_{\mathrm{lo}} > 0$ to complete the proof of Theorems 1.1 and 1.2.

**In ordinary language:** One last logical gap closes right here before the final QED! Remember that our bulk solver looked for odd-sine potential ripples. Could a symmetric shape in our guard ball secretly allow a SECOND magnetic field with the same loop strengths? Say, a weak finite-energy field without odd-sine symmetry? If so, that second field might alter surface pressure and spoil uniqueness! This corollary rules that out completely. Take any weak finite-energy potential with the same loop strengths and subtract our smooth potential. Their loop terms cancel out, leaving a single-valued difference! Testing the weak Laplace equation against that difference proves its squared gradient integral equals zero! On a connected domain, zero gradient everywhere means a constant potential difference and the exact same magnetic field! Thus any shape in the guard set is a true equilibrium if and only if our zero-mean pressure map vanishes. Now the final paragraph locks every step together! Banach's theorem traps one unique shape in both balls, pressure stays positive, and all named waves stay nonzero!

**Evidence status:** ANALYTIC. Terminal logical synthesis proving equivalence with weak $H^1$ physical solutions and completing the proofs of Theorems 1.1 and 1.2.

**Do not accidentally conclude:** Do not overlook why Corollary 5.5 is needed for local uniqueness in Theorems 1.1 and 1.2; $u_\pm(\eta)$ was constructed inside the odd-sine Bochner space $B_0$, and Corollary 5.5 guarantees that no non-odd or weak $H^1$ potential with the prescribed circulations can produce a different magnetic field $\mathbf{B}_\pm$ for any $\eta \in \mathcal{G}$.

**Try it:** Given $\|v^*\|_E = \sum_{j \in \Lambda_+} w_E(j)|\hat{v}^*_j| \le r$ and $\eta^* = \tilde{\eta} + v^*$, prove $|\hat{\eta}^*_k| \ge |\hat{\tilde{\eta}}_k| - r / w_E(k)$. Answer: Dropping $j \neq k$ gives $w_E(k)|\hat{v}^*_k| \le r$, so $|\hat{\eta}^*_k - \hat{\tilde{\eta}}_k| \le r / w_E(k)$, and the reverse triangle inequality yields $|\hat{\eta}^*_k| \ge |\hat{\tilde{\eta}}_k| - r / w_E(k)$.

## Section 6. Cross-track verification, quantitative results, and reproducibility

### P57. Section 6.1: division of labor and shared analytical boundary across the three verification tracks

**Where we are:** Section 6.1 roles of Track 1A, Track 1B, Track 2, and Track 3, manuscript lines 1409-1415.

**What the passage is doing:** Details the three verification tracks adapted from the author's $G_2$-holonomy architecture: Track 1A (exact-$\mathbb{Q}$ Python flat-center baseline at four amplitudes) and Track 1B (float-free 256-bit dyadic Python, AST-checked free of `float` and `assert`, re-evaluating Theorems 1.1, 1.2, 1.4(1),(4), and all 31 gates); Track 2 (C11 with 192-bit outward-rounded MPFR without `-ffast-math`, primary certifier for all theorems including 1.4(2),(3)); and Track 3 (standalone zero-Mathlib Lean 4.35.0 checking post-differentiation algebra, 31 rational gates via `decide`, and Banach contraction from typed continuum hypotheses), stating explicitly what Track 2 and Track 1B do and do not protect against.

**In ordinary language:** Why build three separate computer tracks instead of trusting one fast C program? This section explains what each track checks and what a multi-track design cannot check by itself! Track 2 is the primary engine, written in C11 with 192-bit outward-rounded MPFR intervals and strict compiler flags. Track 1 has two float-free Python suites. Track 1A uses exact fractions to run the flat-center baseline at tiny ripples. Track 1B uses 256-bit dyadic integer fractions and is syntax-tree scanned to forbid floats and strippable asserts! Track 1B recomputes the three main equilibria, their two stiffness floors, and all 31 gates from raw witnesses. Track 3 is a standalone Lean 4 proof with zero external libraries. It checks the post-calculus algebra, the gate fractions, and the fixed-point deduction. Look at the candid closing warning! Track 1B and Track 2 code the exact same paper formulas. So their match guards against compiler, library, rounding, and coding bugs, NOT against an error in the shared paper math! Human eyes and peer review still check that shared analytical bridge line by line.

**Evidence status:** SCOPE. Defines the exact verification architecture, coverage of Configurations (1)--(4), and shared-reduction scope boundary across Tracks 1, 2, and 3.

**Do not accidentally conclude:** Do not claim that Track 1B independently re-certifies Configurations (2) and (3) of Theorem 1.4; Track 1B re-certifies Configurations (1) and (4), whereas Configuration (2) has a weaker wall-free exact-$\mathbb{Q}$ Track 1A floor ($0.029033$) and Configuration (3) rests on Track 2 alone.

**Try it:** Count the cross-track gates: $28$ exact GMP `mpfr_cmp_q` rational comparisons plus $3$ ball-guard inequalities $C_{\mathrm{inv}} r_{\mathrm{lean}} \le 10^{-5}$. Answer: $28 + 3 = 31$ cross-track gates in total ($9$ for Theorem 1.1(a), $9$ for Theorem 1.1(b), and $13$ for Theorem 1.2).

### P58. Section 6.2: the 31 cross-track rational gates, eight zero-Mathlib Lean 4 modules, and axiom audit

**Where we are:** Section 6.2 cross-track gate contract and Lean 4 formalization architecture, manuscript lines 1417-1423.

**What the passage is doing:** Itemizes the $9 + 9 + 13 = 31$ cross-track gates in `ExactWitness.lean`, lists all eight zero-Mathlib Lean 4 modules imported by `StellaratorProof.lean` (30 exported theorems: 25 algebraic/ordered-ring theorems plus 5 Banach-assembly theorems, audited via `#print axioms` showing only `propext`, `Quot.sound`, and `Classical.choice` with zero `sorry`/`native_decide`/custom axioms), explains the polymorphic `[OrderedRealField R]` typeclass, and clarifies that `#print axioms` checks Lean logical dependencies while continuum bounds enter `StellaratorCertInterface` as typed record hypotheses.

**In ordinary language:** How do you build a Lean 4 proof that compiles fast with zero library drift and zero hidden cheats? This subsection opens the hood on all eight Lean 4 files! First, see how the 31 gates add up. Each run checks four core fractions for residual, linear slope, second-slope cap, and pressure floor. Then it checks two fractions per asserted nonzero wave, plus one ball-guard check. Two straight-tube runs with two waves each need $18$ gates, and the curved run with four waves needs $13$ gates, totaling $31$! Second, instead of importing a huge real-number library, one small file defines an ordered real field typeclass as a visible theorem input! Across the eight files sit 30 exported theorems: 25 polynomial and remainder rules plus 5 Banach fixed-point theorems. Printing axioms in Lean shows only standard core logic and zero unproved cheats! Third, the closing paragraph states the exact boundary. Continuum ODE and Bochner bounds enter Lean as typed structure fields checked by the C and Python certifiers. That clean split makes the exact boundary between formal proof and interval checks transparent.

**Evidence status:** ANALYTIC. Documents the 31-gate contract, 8-module / 30-theorem Lean 4 formalization, `#print axioms` verification, and typed hypothesis boundary.

**Do not accidentally conclude:** Do not misinterpret `#print axioms` reporting only `[propext, Classical.choice, Quot.sound]` as meaning Lean 4 proved the Bessel ODE or Chebyshev-Fourier bounds internally; continuum bounds enter `MainTheorems.lean` as explicit record fields of `StellaratorCertInterface`, not as global Lean axioms.

**Try it:** Verify the gate arithmetic $9 + 9 + 13 = 31$ and theorem count $23 + 5 + 2 = 30$. Answer: $(4 + 4 + 1) + (4 + 4 + 1) + (4 + 8 + 1) = 31$ gates; $23 + 5 + 2 = 30$ exported Lean theorems.

### P59. Section 6.3 and Table 3: primary certified 192-bit MPFR bounds and exact rational Lean 4 closures

**Where we are:** Section 6.3 narrative and Table 3 primary results, manuscript lines 1425-1457.

**What the passage is doing:** Introduces the quantitative result tables (explaining the conservative guard-set pressure Lipschitz margin $L_{\Delta p} r_E \sim 10^{-8}$ to $10^{-6}$ below $1/8 = 0.125$ and the $2{,}175\times$ / $4{,}350\times$ gain over Track 2's flat-center ceiling $\epsilon = 1/(2.175 \times 10^7)$), and presents Table 3 compiling all directed-rounded 192-bit MPFR bounds (`RU`/`RD`), rational `[NK-6]` / Lean 4 gates, and exact rational Banach closures $T_{\mathrm{self}}/r_{\mathrm{lean}}$ ($0.850452$, $0.9920875$, $\approx 0.985716$) and $K_{\mathrm{lip}}$ ($0.680504$, $0.919875$, $0.94486$).

**In ordinary language:** This table is the master scoreboard of the entire paper! Every headline number from our three equilibrium theorems sits right beside the exact fraction checked in Lean 4! Read down the three columns to see how the proof behaves as ripple and bending turn on. In the straight tube at small ripple, the center mismatch sits below four parts in a trillion! Tier 2 sets the linear slope cap at $0.68030$, while the infinite tail is only $0.37245$. Tier 3 crushes $13$ low modes below $0.00574$, and the rational ball closes easily at ratio $0.850452$! When we double the straight-tube ripple, the infinite tail jumps to $0.91223$ and becomes the tightest bottleneck! Even so, the rational ball closes cleanly at $0.9920875$, strictly below $1$! In the curved ring shell, the infinite tail reaches $0.93798$, and Tier 3 drops $43$ low modes below $0.00697$. Its rational ball closes at $0.985716$, strictly below $1$! Every single cross-track gate passes across all three columns. Compare those tiny rational ball sizes with the witness waves, and you see four digits of room to spare. Readers can check every single fraction in the last rows with a pocket calculator in seconds.

**Evidence status:** ANALYTIC. Primary table of certified 192-bit MPFR bounds, exact rational gates, and exact Lean 4 Banach closure fractions from `REPLAY_CERTIFICATE.log` and `ExactWitness.lean`.

**Do not accidentally conclude:** Do not interpret the certified pressure floor $\Delta p^* \ge 124998/10^6$ as meaning the true physical pressure jump shifted downward from $1/8 = 0.125$ by $2 \times 10^{-6}$; the physical witness shift is $O(\epsilon^2 + \kappa^2) \sim 10^{-8}$, while most of that $2 \times 10^{-6}$ gap comes from the conservative guard-set Lipschitz term $L_{\Delta p} r_E$.

**Try it:** Verify the exact rational Lean Banach closure $K_{\mathrm{lip}} = g_\kappa + g_L r_{\mathrm{lean}} = 7359/8000 = 0.919875$ using $g_\kappa = 9123/10^4$, $g_L = 1.01 \times 10^7$, and $r_{\mathrm{lean}} = 7.5 \times 10^{-10}$. Answer: $g_L r_{\mathrm{lean}} = 303 / 40000$; adding $g_\kappa = 36492/40000$ gives $36795/40000 = 7359/8000 = 0.919875 < 1$.

### P60. Table 4: intermediate analytic-to-code contract, ball guards, and mode nonvanishing triples

**Where we are:** Section 6.3 Table 4 intermediate audit quantities and mode triples, manuscript lines 1459-1489.

**What the passage is doing:** Publishes the intermediate analytic-to-code contract quantities from `REPLAY_CERTIFICATE.log` across all three equilibrium theorems: witness Neumann ratios $(q_{\mathrm{glob},+}, q_{\mathrm{glob},-}) \le 0.1461$, harmonicity defects $\|L_0\tilde{h}_\pm\| \sim 10^{-16}$ to $2.09 \times 10^{-15}$, potential error bounds $\mathrm{rem}_{B_0,\pm} \le 6.48 \times 10^{-12}$, ball $\ell^1_{3/2}$ radii $r_{3/2} = C_{\mathrm{inv}} r_E \le 3.171 \times 10^{-8} \ll 10^{-5}$, pressure Lipschitz bounds $L_{\Delta p}$, and four-digit upward-rounded Track 1B mode-nonvanishing triples $(|\hat{\tilde{\eta}}_k|_{\mathrm{lo}}, w_{E,\mathrm{lo}}, (r_E/w_E)_{\mathrm{hi}})$.

**In ordinary language:** Many computer proofs print only the final ball radius and hide intermediate denominators inside code logs. This table prints every key intermediate bound on the page so anyone with a calculator can check the room to spare! Check four clear lessons from these rows. First, the bulk perturbation ratios sit between $0.0365$ and $0.1461$, far below the breakdown ceiling! Second, the witness coordinate defect sits down near $10^{-16}$, and the true bulk field error stays below $6.48 \times 10^{-12}$! Third, converting the ball radius into the $3/2$ slope norm gives at most $3.172 \times 10^{-8}$. That is more than three hundred times smaller than the $10^{-5}$ guard radius! So our coordinate grid never comes close to folding over anywhere in the ball. Fourth, the bottom four rows print the witness floor, weight floor, and upward-rounded error cap for each named wave. Subtracting the third number from the first reproduces every six-digit wave floor in Table 3 on the spot! Nothing in the chain from bulk residual to wave floor stays hidden inside a binary log. Any reader can audit the safety margin at each link of the proof.

**Evidence status:** ANALYTIC. Publishes directly auditable intermediate certificate enclosures and mode-subtraction triples from `REPLAY_CERTIFICATE.log`.

**Do not accidentally conclude:** Do not be surprised if dividing Track 2's five-digit $r_E$ display by $w_{E,\mathrm{lo}}$ differs in the fourth digit from $(r_E/w_E)_{\mathrm{hi}}$ here; the caption explains that $(r_E/w_E)_{\mathrm{hi}}$ prints Track 1B's slightly larger upward-rounded dyadic quotient $r_{E,\mathrm{1B}}/w_{E,\mathrm{lo}}$, which strictly dominates Track 2's 192-bit quotient.

**Try it:** Reproduce $|\hat{\eta}^*_{2,1}| \ge 9.34906 \times 10^{-5}$ of the curved equilibrium from Table 4's mode $(2,1)$ triple $(9.349092 \times 10^{-5},\; 4.227794,\; 2.299 \times 10^{-10})$. Answer: $9.349092 \times 10^{-5} - 0.0002299 \times 10^{-5} = 9.34906901 \times 10^{-5} > 9.34906 \times 10^{-5}$.

### P61. Table 5: Track 1A exact-rational flat-center baseline and why uncentered contraction saturates

**Where we are:** Section 6.3 Table 5 flat-center quantitative-IFT baseline, manuscript lines 1491-1507.

**What the passage is doing:** Tabulates the four Track 1A exact-$\mathbb{Q}$ Python flat-center ($\tilde{\eta} = 0$) straight solid-core certificates across four formulation evolutions (`stage1.py` direct cylindrical at $\epsilon = 10^{-11}$, `logradial.py` fixed-$r$ at $1/(2 \times 10^9)$ and optimized ball at $10^{-9}$ in $\|\cdot\|_{5/2}$, and `piola32.py` Piola $\ell^1_{3/2}$ plus $E$-norm at $\epsilon = 1/(4 \times 10^7) = 2.5 \times 10^{-8}$ with $r_{\mathrm{flat}} \approx 2.9927 \times 10^{-7}$, $T_{\mathrm{self}}/r = 0.8523$, $K_{\mathrm{lip}} = 0.8349$), noting why $r > \epsilon$ prevents harmonic separation.

**In ordinary language:** This baseline table tells the clear story of why every upgrade in the paper was needed! Look down the four rows, all run in exact fraction math centered at the round tube. Row one uses direct cylindrical coordinates in a heavy $5/2$ space and barely closes at ripple $10^{-11}$! Row two switches to log-radial slabs and jumps fifty-fold to $1/(2 \times 10^9)$. Row three tunes the ball radius in that same space and doubles to $10^{-9}$. Row four brings in our Piola cancellation in the lighter $3/2$ space with the custom energy norm! That upgrade jumps another twenty-five-fold to $1/(4 \times 10^7)$, which equals $2.5 \times 10^{-8}$. Yet even in row four, look at the ball radius $2.9927 \times 10^{-7}$. That ball radius is twelve times LARGER than the wall ripple itself! Because centering at zero leaves an order-ripple starting error, any flat-centered ball must swallow zero itself. Thus flat centering can never separate waves from zero, and only centering on a witness unlocks $10^{-4}$! That sharp contrast shows why an accurate starting shape is essential. Centering near the true wave unlocks four more orders of size!

**Evidence status:** ANALYTIC. Tabulates reproducible exact-rational flat-center certificates from Track 1A demonstrating both progressive formulation gains and the flat-center ceiling.

**Do not accidentally conclude:** Do not apply the formula $T_{\mathrm{self}}/r = (1 + K_{\mathrm{lip}})/2$ to Table 5; the caption notes explicitly that Track 1A chooses $r_{\mathrm{flat}} = \frac{5}{2} L_{\mathrm{lin}}$ and bounds $T_{\mathrm{self}} = L_{\mathrm{lin}} + N_{\mathrm{nl}}(r)$ directly on $B_r(0)$.

**Try it:** Check from row 4 (`piola32.py`, $\epsilon = 2.5 \times 10^{-8}$, $r_{\mathrm{flat}} \approx 2.9927 \times 10^{-7}$) that $r_{\mathrm{flat}} > \epsilon$ by computing $r_{\mathrm{flat}} / \epsilon$. Answer: $(2.9927 \times 10^{-7}) / (2.5 \times 10^{-8}) \approx 11.97 > 1$, so $\eta = 0$ lies deep inside the ball.

### P62. Section 6.4: four interval-enclosure invariants, three external audits, and ten-minute clean replay

**Where we are:** Section 6.4 numerical trust boundary, external sanity audits, and clean replay timings, manuscript lines 1509-1515.

**What the passage is doing:** Documents the four deterministic Track 2 interval invariants (degree-16 Chebyshev polynomials plus upward-rounded `tail` with $S/2$ Gram $L^2$ Jacobian and `tail == 0` guard on `cheb_deriv_s`; $|m| \le 12, 0 \le n \le 10$ Fourier box plus `rem_0`/`rem_12` tails; exact `mpq_set_exact_str` witness parsing and a posteriori ODE certification; fail-loud `iv_require` and `RU`/`RD` prints), reports three independent non-kit audits (60-digit Cartesian finite differences at $250 + 250$ points/witness, binary64 split-complex-step audit on all $92$ routed Tier 3 columns with $1.12\times$ to $4.54\times$ margins, and 1024-bit MPFR audit of $12{,}978$ positive-remainder evaluations with $0$ under-roundings and $\le 1.27 \times 10^{-56}$ gap), and records the 45-file `MANIFEST.sha256` replay in $569$ to $596$ s under `clang` and `gcc` 16.2.0.

**In ordinary language:** How do we know our computer algebra never drops a high-degree tail or rounds the wrong way? Four hard rules govern the C code! First, each radial curve is a degree-16 Chebyshev sum plus a positive peak tail. Radial square-integrals include the half-width scale factor. Also, radial slope calls abort at once if that tail is not zero! Second, each space field keeps a finite wave box plus two upward-rounded tail buckets. Those two buckets catch every out-of-box wave product, pruned mode, and series tail! Third, witness strings enter as exact fractions without floats, and ODE runs are checked afterward. Fourth, strict guards abort at once if any denominator fails to stay positive! Three outside cross-checks also passed with zero misses. One checked 60-digit space grids at five hundred test points per shape. A second ran a complex-step slope check across all 92 Tier 3 columns. A third ran 1024-bit math across 12978 positive remainder cases! Finally, the whole 45-file kit replays from scratch in 569 to 596 seconds on one core!

**Evidence status:** MEASURED - DATED. Reports deterministic interval-code invariants, independent external numerical cross-check outcomes, and measured wall-clock clean-build replay times ($569$ to $596$ s; $155.73$ s Track 1B).

**Do not accidentally conclude:** Do not treat the three external audits (60-digit Cartesian point checks, binary64 split-complex-step Jacobian audit, and 1024-bit MPFR remainder audit) as load-bearing steps inside the mathematical proof or as files inside the deposited Zenodo archive; none is part of the deposited kit and none enters the theorems.

**Try it:** Verify the two audit counts: total routed Tier 3 columns across the three witnesses ($13 + 36 + 43$) and total 1024-bit positive-remainder evaluations ($7 \times 309 \times 2 \times 3$). Answer: $13 + 36 + 43 = 92$ routed Tier 3 columns, and $7 \times 309 \times 2 \times 3 = 12{,}978$ evaluations.

## Section 7. Concluding remarks, declarations, and data availability

### P63. Section 7: concluding remarks, the Tier 1 tail bottleneck, roadmap to compact tori, and Lean 4 CAP context

**Where we are:** Section 7 summary, analytical bottleneck analysis, open extensions, and formalization comparison, manuscript lines 1517-1523.

**What the passage is doing:** Summarizes the quantitative prescribed-wall sharp-boundary theorems, diagnoses why Tier 1's isotropic tail bound $\kappa_{\mathrm{tail}}$ ($0.37245 \to 0.91223$ and $0.93798$, extrapolating linearly to $1$ near $\kappa \approx 1.1 \times 10^{-4}$) is the immediate bottleneck while $q_{\mathrm{glob}} \le 0.1461$ and $\kappa_{\mathrm{T3}} \le 0.01216$ remain small, outlines three open directions (anisotropic pseudodifferential tail asymptotics and coupled curved preconditioners for compact aspect ratios $R_0/r_1 \sim 5$--$10$ with $\iota_+^{\mathrm{tor}} < 1$; Beltrami $\mu_{\mathrm{Bel}} \neq 0$ MRxMHD; and formalizing continuum ODE/Bochner/Chebyshev bounds in Lean 4), and compares Track 3's scope with recent Lean 4 CAP works.

**In ordinary language:** A strong conclusion tells future researchers the exact bottleneck where the current method stops and how to push past it! Look across our certified numbers in the three runs. The bulk solver ratio never exceeds $0.1461$, and the exact Tier 3 low-mode bounds stay tiny, below $0.01216$. What nearly reaches $1$? Only the scalar Tier 1 high-wave tail bound, which climbs from $0.37245$ to $0.91223$ when ripple doubles, and hits $0.93798$ in the curved shell! Why does that tail bound climb so fast? Because Tier 1 replaced the directional inner frequency by the coarse floor $k_0 / 2$ at cutoff $10$! So pushing to larger ripples first means raising cutoff $10$ and using directional high-wave symbol bounds. Reaching compact aspect ratios of 5 to 10 will also need a coupled curved-torus solver. On a full ring, total field twist must stay below 1 to avoid long-wave kinks. Future work can also add force-free plasma currents inside the core. Last, the closing paragraph situates Track 3 candidly alongside recent Lean 4 proofs in fluid waves, Navier-Stokes, and Grad counterexamples! Each step forward starts from the exact bounds proved right here.

**Evidence status:** INTERPRETIVE. Synthesizes certified quantitative margins to identify the Tier 1 tail bottleneck, outlines open mathematical extensions, and compares Lean 4 scope with contemporary computer-assisted proofs.

**Do not accidentally conclude:** Do not quote the linear extrapolation $\kappa \approx 1.1 \times 10^{-4}$ or the expectation that $q_{\mathrm{glob}}$ approaches unity near $\kappa \gtrsim 10^{-3}$ as certified theorems; the former is explicitly a rough straight-line comparison across different cores and the latter is marked `(not computed here)`.

**Try it:** Check the two-point straight-line extrapolation of $\kappa_{\mathrm{tail}}$: if a line rises from $0.37245$ at $x = 0$ to $0.93798$ at $x = 10^{-4}$, where does it cross $1$? Answer: $x = 10^{-4} \times (1 - 0.37245) / (0.93798 - 0.37245) \approx 1.1097 \times 10^{-4} \approx 1.1 \times 10^{-4}$.

### P64. Acknowledgments, funding independence, conflict of interest, and author contributions

**Where we are:** Back-matter Acknowledgments and Author Declarations (Conflict of Interest and Author Contributions), manuscript lines 1525-1537.

**What the passage is doing:** States in the back-matter Acknowledgments and Author Declarations that the entire study was conducted as independent research outside of and unrelated to the author's employment with zero external grant, contract, or institutional funding, declares no competing financial or nonfinancial interests, and records sole-author CRediT contributions across all ten standard contributor roles from Conceptualization through Writing.

**In ordinary language:** Clear research records state who paid for a study, whether outside ties exist, and who did each task. Good journal practice puts all three facts in plain view at the end of a paper. First, the funding note states that the author did this work on his own time. It took place outside his day job, with zero grant funds or outside backing. Second, the conflict note states that no money ties or personal ties cloud the work. Third, the author role list uses a standard ten-part checklist to log every task. Since this paper has one author, Patrick Iben carried out all ten tasks from start to finish. He posed the core math problem, built the three rational witness files, and proved the slab bounds. He also wrote and ran all three code tracks in C, Python, and Lean. Finally, he drew the plots and wrote and checked the text. Putting one clear name beside every task sets up the open tool list in the very next section. Readers see at a glance who owns every theorem, script, and check.

**Evidence status:** SCOPE. Formal author funding independence, conflict-of-interest, and CRediT contributor-role declarations required by journal policy.

**Do not accidentally conclude:** Do not infer employer endorsement, institutional affiliation, laboratory backing, or external grant sponsorship for any part of this study; the declaration explicitly records independent un-funded research conducted wholly outside the author's employment.

**Try it:** Count how many semicolon-separated CRediT contributor role labels are listed for Patrick Iben in line 1537. Answer: Ten labels: Conceptualization; Data curation; Formal analysis; Investigation; Methodology; Software; Validation; Visualization; Writing -- original draft; and Writing -- review and editing.

### P65. Author declaration on generative AI tools and deterministic data provenance

**Where we are:** Author Declarations subsection on Use of generative AI tools, manuscript lines 1539-1547.

**What the passage is doing:** Discloses every generative AI tool, maker, recorded version (naming Alibaba Qwen 4-Max, OpenAI GPT-6.2 Astra via the OpenAI Codex agent harness, and the current-revision models, while transparently stating that earlier Claude Opus and Google Gemini session versions were not recorded), task, and reason across implementation, proof/code review (naming the specific lemmas repaired after AI review), reference checks, and manuscript revision, while confirming that Figure 1(b), Figure 2, and all certified bounds are outputs of deterministic programs in the public kit rather than AI-generated numbers.

**In ordinary language:** Modern math and coding tools can speed up code tests and spot real bugs in long proofs. Two bright rules keep that help honest and safe. First, list every tool, maker, version, task, and reason in full view. Second, never let a chat model invent or change a single proof number! This section follows both rules step by step. It lists the chat models used for early draft code, tough proof checks, paper lookups, and text edits. It even names the six exact lemmas whose bounds grew tighter after tool reviews caught small gaps! Some early Claude and Gemini chat logs did not save exact build tags. Rather than guessing, the text states plainly that those versions were not recorded. Most of all, the last lines draw a hard wall around the data. No chat model made up any test point or bound! Every number in the tables and data plots comes straight from the locked C, Python, and Lean code. Last, the author checked every proof and line of code by hand.

**Evidence status:** SCOPE. Complete AIP-compliant generative-AI disclosure distinguishing assisted drafting/coding/review from deterministic certificate computation.

**Do not accidentally conclude:** Do not treat any certified constant in the paper's tables as a language-model estimate or AI-generated datum; every certified number is produced deterministically by the C, Python, and Lean 4 programs replayed from the locked archive.

**Try it:** Contrast the provenance of Figure 1(a) against Figure 1(b) and Figure 2 as documented in line 1547. Answer: Figure 1(a) is an illustrative geometric schematic, whereas Figure 1(b) and Figure 2 plot exact certified numerical outputs from the deterministic verification kit.

### P66. Data availability statement: cryptographic SHA-256 digests and Zenodo archive

**Where we are:** Data availability statement immediately preceding the appendices, manuscript lines 1549-1551.

**What the passage is doing:** Provides complete public archive coordinates and 64-hex-character SHA-256 cryptographic digests for the 45-file `MANIFEST.sha256` (digest `32f4fe8d` to `b50334c6`), reference `REPLAY_CERTIFICATE.log` (digest `329cec87` to `f4954d01`), and deterministic reproducibility archive `stellarator_cap_kit_v1.1.tar.gz` (digest `ee532f09` to `0409eef1`) deposited openly on Zenodo under DOI `10.5281/zenodo.24992541` (noting the unhashed `RELEASE_NOTES.md` companion file).

**In ordinary language:** A computer proof earns lasting trust when anyone can fetch the exact files and run every check at home! This short section locks every public file with a strict digital hash. The full kit lives on Zenodo as one compressed archive file under its fixed public record code. Inside sit all three rational witness files, the exact fraction scripts, and the dyadic Python scripts. The same archive also holds the C interval code, the Lean proof files, notes, and the reference log! Look at how three full 64-character SHA-256 hashes guard the chain of trust. One hash locks the outer archive file itself. A second hash locks the manifest file, which lists the hashes of all 45 proof files! A third hash locks the reference certificate log, while noting one plain release-notes file beside those 45 files. Suppose even a single bit changed in any witness file or code file. Then the automatic hash check at the start and end of the master replay script would stop at once! Every single byte of the proof kit stays pinned in public view.

**Evidence status:** MEASURED - DATED. Verifiable cryptographic archive digests and persistent Zenodo DOI for the complete 45-file reproducibility kit.

**Do not accidentally conclude:** Do not expect the tarball to contain 45 total tar entries; the archive packages the 45 proof files locked inside `MANIFEST.sha256`, plus `MANIFEST.sha256` itself, `REPLAY_CERTIFICATE.log`, and an unhashed `RELEASE_NOTES.md` (48 files total).

**Try it:** Count the total files packaged inside `stellarator_cap_kit_v1.1.tar.gz`: 45 files locked inside `MANIFEST.sha256` plus `MANIFEST.sha256`, `REPLAY_CERTIFICATE.log`, and `RELEASE_NOTES.md`. Answer: $45 + 1 + 1 + 1 = 48$ files in total.

## Appendices A and B. Exact witnesses and code-to-theorem correspondence

### P67. Appendix A narrative: exact base-ten rational witness storage, parsing without floats, and SHA-256 pins

**Where we are:** Appendix A opening explanation and SHA-256 witness inventory, manuscript lines 1556-1570.

**What the passage is doing:** Explains how the three finite zero-mean even-cosine interface witnesses $\tilde{\eta}^{(1\mathrm{a})}$ (12 modes), $\tilde{\eta}^{(1\mathrm{b})}$ (12 modes), and $\tilde{\eta}^{(2)}$ (30 modes) are stored in base-10 scientific notation $a \cdot 10^{-e} \in \mathbb{Q}$ under `ETA_COUNT` alongside degree-16 Chebyshev-Fourier bulk witnesses $\tilde{h}_\pm, \tilde{u}_\pm$ and parsed directly into exact rationals without binary64 conversion via `mpq_set_exact_str` (Track 2) and exact integer parsing (Track 1B), printing all three 64-character SHA-256 file digests.

**In ordinary language:** Here is a sharp question every careful reader of numerical proofs asks! Suppose a text file stores a wave weight in base-10 scientific form. Does that make it a rough floating-point guess? No, not at all! Any finite base-10 string with a whole number and a power of 10 is an exact fraction! Accuracy is only lost if a sloppy script reads that string with a standard binary float tool. Binary floats cannot hold most powers of 10 without a tiny rounding slip! Appendix A shows how both code tracks skip binary floats from the very first byte. In Track 2, a custom reader turns the digits and power straight into an exact fraction. Only after that exact read does it wrap the fraction inside a 192-bit interval! In Track 1B, pure Python whole-number math turns the same string into an outward-rounded 256-bit dyadic interval! This section also prints the full digital hash of each witness file. Since the 12 straight-tube waves sit inside the 30 bent-ring waves, one 30-row table prints them all!

**Evidence status:** DEFINITION. Defines the exact rational interpretation, float-free parsing protocol, and SHA-256 file pins of the three contraction centers $\tilde{\eta}^{(1\mathrm{a})}, \tilde{\eta}^{(1\mathrm{b})}, \tilde{\eta}^{(2)}$.

**Do not accidentally conclude:** Do not assume the printed appendix table lists the bulk degree-16 Chebyshev-Fourier polynomials $\tilde{h}_\pm(s,\theta,\phi)$ and $\tilde{u}_\pm(s,\theta,\phi)$ in full; the printed table lists all nonzero interface coefficients $\hat{\tilde{\eta}}_{m,n} \in \mathbb{Q}$ verbatim, while $\tilde{h}_\pm$ and $\tilde{u}_\pm$ reside in the three SHA-256-locked witness files.

**Try it:** Write the decimal string `2.13629411706431626e-04` as an exact integer ratio $a / 10^e \in \mathbb{Q}$. Answer: Shifting the decimal point 17 places right gives $a = 213629411706431626$ and $e = 4 + 17 = 21$, so it equals the exact fraction $213629411706431626 / 10^{21} \in \mathbb{Q}$.

### P68. Table 6: complete exact rational cosine coefficients of all three interface witnesses

**Where we are:** Appendix A Table 6 verbatim 30-mode rational witness table, manuscript lines 1572-1614.

**What the passage is doing:** Prints verbatim all 30 nonzero exact rational cosine coefficients $\hat{\tilde{\eta}}_{m,n} \in \mathbb{Q}$ of $\tilde{\eta}^{(2)}$ alongside all 12 nonzero coefficients of $\tilde{\eta}^{(1\mathrm{a})}$ and $\tilde{\eta}^{(1\mathrm{b})}$ (with `0` where straight-cylinder modes vanish by $\kappa = 0$ symmetry), spanning primary wall harmonics $(2,1)$ and $(-3,2)$, toroidal Shafranov modes $(1,0), (2,0), (3,0)$, curvature-helicity sidebands such as $(1,1), (3,1), (-4,2), (-2,2)$, and higher nonlinear beats up to $(-9,6)$.

**In ordinary language:** This 30-row table makes our main existence theorems completely self-contained right on the printed page! Every nonzero rational interface wave of all three witness shapes sits here verbatim. Reading across the columns reveals the clean physics of straight tubes versus bent rings! First, look at which rows show 0 in the two straight-tube columns and turn on in the curved-ring column! In a straight tube driven by wall waves (2,1) and (-3,2), every nonlinear beat must be a whole-number sum of those two vectors. Their determinant-7 lattice hits 12 active waves such as (7,0), (-5,1), (4,2), (-1,3), and (-6,4)! Modes like (1,0) and (1,1) cannot be built from (2,1) and (-3,2) alone. Thus those rows equal 0 in a straight tube and turn on only when ring bending starts! Second, compare the two straight-tube columns when wall ripple doubles! Primary waves (2,1) and (-3,2) scale by 2, second-order beats like (-5,1) and (4,2) scale by 4, and third-order beats like (7,0) and (-9,6) scale by 8! Every scaling law you expect from perturbation theory shows up cleanly across these columns. Yet here each column serves as an exact rational anchor for a rigorous proof!

**Evidence status:** DEFINITION. Prints the exact rational contraction centers $\tilde{\eta}^{(1\mathrm{a})}, \tilde{\eta}^{(1\mathrm{b})}, \tilde{\eta}^{(2)}$ verbatim from the locked witness files.

**Do not accidentally conclude:** Do not mistake the printed witness values $\hat{\tilde{\eta}}_{m,n}$ here for exact values of the continuum solution $\hat{\eta}^*_{m,n}$ without error bars; $\tilde{\eta}$ is the exact rational center of the contraction ball, and the true equilibrium satisfies $|\hat{\eta}^*_{m,n} - \hat{\tilde{\eta}}_{m,n}| \le r_E / w_E(m,n)$.

**Try it:** Test quadratic $O(\epsilon^2)$ scaling on the second-order beat $(-5,1) = -(2,1) + (-3,2)$: divide $-1.761600627 \times 10^{-8}$ (column 3) by $-4.404002929 \times 10^{-9}$ (column 2). Answer: $(-1.761600627 \times 10^{-8}) / (-4.404002929 \times 10^{-9}) \approx 3.9999988 \approx 4 = 2^2$.

### P69. Appendix B opening and Table 7: theorem-to-code correspondence across all three tracks

**Where we are:** Appendix B introduction, Table 7 theorem-to-code map, and bridge to symbol tables, manuscript lines 1616-1646.

**What the passage is doing:** Notes the log labels `Theorem 1a`, `Theorem 1b`, and `Theorem 2`, presents Table 7 mapping the ten major mathematical components (Piola and $P=N/D$, Chebyshev Gram $S/2$ and $\ell^1_0(L^2_s)$, componentwise $\mathcal{D}_2 h$ and $w_{\mathrm{tame}}$, global coercivity sweeps, Bochner and core traces, Tier 1/2 column bounds, full-pressure quotient and `dev_psi`, seven positive remainders, Tier 3 and $L_2/L_{\Delta p}$ ball bounds, and 31 cross-track gates and Lean 4 Banach assembly) to exact files, function names, and line ranges across `mpfr/`, `exact_rational/`, and `lean4/StellaratorProof/`, and introduces the three symbol tables.

**In ordinary language:** In many computational papers, checking whether a theorem in the PDF matches what the C code computes takes hours of hunting through source files. Appendix B removes that barrier! First, the opening sentence notes a simple label map. The code and certificate logs call Theorem 1.1(a), Theorem 1.1(b), and Theorem 1.2 by the short names Theorem 1a, Theorem 1b, and Theorem 2. Next, Table 7 gives a ten-row master directory of the whole code kit. Each row links a major proof block to exact files, routines, and line numbers across all three tracks! Want to check the Chebyshev radial square-integral scale factor? Row two sends you straight to the exact header lines in C and the matching lines in Python! Want to check the seven positive remainders? Row eight points straight to the C tier header and the matching Lean 4 file! Want to check the 31 rational gate checks? Row ten points straight to the gate stage in C, Python, and Lean! A short closing sentence then introduces the three symbol-by-symbol tables that follow.

**Evidence status:** SCOPE. Verifiable code-to-manuscript traceability table mapping mathematical items to exact files, functions, and line ranges in `stellarator_cap_kit_v1.1.tar.gz`.

**Do not accidentally conclude:** Do not confuse `Theorem 2` in `REPLAY_CERTIFICATE.log` with a missing Theorem 2 in the paper; `Theorem 1a`, `Theorem 1b`, and `Theorem 2` in the code logs correspond to Theorem 1.1(a), Theorem 1.1(b), and Theorem 1.2.

**Try it:** Using Table 7 row 10, identify the exact C file and line range where Track 2 executes stage `[NK-6]` `mpfr_cmp_q` rational gate comparisons. Answer: `mpfr/cert_3d_stellarator_nk_mpfr.c`, lines 632--667 (with gate rationals defined at lines 708--722).

### P70. Table 8: symbol-to-variable dictionary part one covering witness majorants and starting residual

**Where we are:** Appendix B Table 8 mapping Section 5 witness majorants and $\delta_0$ variables across Track 2 and Track 1B, manuscript lines 1648-1681.

**What the passage is doing:** Maps every mathematical symbol of Section 5 part (i) ($\Lambda_{\mathrm{M}}$, suffixes `_M`/`_hi`/`_12`, bulk and face majorants $h_0..h_{pw,\mathrm{f}}$, second-derivative norms $h_{ss}..h_{\phi\phi}$, potential norms $\mathcal{U}_H..\mathcal{U}_{s,\mathrm{opp}}$, face weights $\nu_k, \nu_{1,0}$, auxiliary quantities $(\rho^{-1})_{m1}..D_{N_{ss},0}$, $q_{\mathrm{glob},\pm}$ and its `< 0.9` / `q * 10 < 9 * ONE` check, residuals, $\mathrm{rem}_{B_0,\pm}$, $\tilde{P}$, $\delta_P, \delta_0, \Delta\tilde{p}$, `drop_mean`, and `MPFR_RNDD`/`MPFR_RNDU` versus `dn_mul`/`up_mul`/`require`) to exact variable names and file:line coordinates in `mpfr/` and `exact_rational/`.

**In ordinary language:** This table and the next two go one step deeper than Table 7. Together they build a full symbol guide for Section 5 across both C and 256-bit dyadic Python! Every math letter is paired with its exact code name and line number in both tracks. Part one here covers witness norms, the bulk ratio, the field solve error, and the center error. Look at how fast this makes a line-by-line code audit! Row twelve shows how Track 2 tests that the bulk ratio stays below 0.9 in C. Right beside it, Track 1B tests that 10 times the ratio stays below 9 times the unit scale! Row eighteen shows how both tracks drop the mean mode by passing the same flag to their surface norm! Last, the bottom row maps downward rounding, upward rounding, and strict crash guards in both tracks. Both tracks point straight to line 28 of their base math files and never trust a strippable assert! Any reader can trace each formula letter to running code in seconds. Nothing hides behind vague names or unmapped helper calls.

**Evidence status:** SCOPE. Symbol-level audit dictionary part 1 of 3 verified against the locked source files in `stellarator_cap_kit_v1.1.tar.gz`.

**Do not accidentally conclude:** Do not assume Track 1B relies on Python's built-in `assert` keyword for positivity guards; the final row of Table 8 documents that Track 1B uses an explicit fail-loud `require` function at `dyadic_iv_elem.py`:28 (mirroring `iv_require` at `mpfr_iv.h`:28) that cannot be stripped under `-O`.

**Try it:** From Table 8, look up the exact variable names in Track 2 and Track 1B corresponding to $(\mathrm{rem}_{B_0,+}, \mathrm{rem}_{B_0,-})$ and $\delta_0$. Answer: Both tracks name $(\mathrm{rem}_{B_0,+}, \mathrm{rem}_{B_0,-})$ `dphi_p` and `dphi_m`; Track 2 names $\delta_0$ `delta_0`, while Track 1B forms it as `res_tilde + prop_err`.

### P71. Table 9: symbol-to-variable dictionary part two covering the Tier 1 and Tier 2 column bound

**Where we are:** Appendix B Table 9 mapping all symbols of the column bound across Track 2 and Track 1B, manuscript lines 1683-1722.

**What the passage is doing:** Maps every mathematical symbol entering the column bound $\kappa_{\mathrm{col}}$ (`k_in`, `mu_in_m`, `C_inv_in`, `C_wp_in`, `C_wm_in`, Bochner sets `in`/`out`/`glob`, `c_0`, `c_d1`, `c_ea_12_p`, `c_hs0`, decay factors `dec_half_E`/`dec_wall`/`dec_core`/`v_opp`, `tail_mult`, `vout`, `D_ass`..`D_app`, `DL_0`, `DL_2nd`, `DL_diff` $= \mathcal{R}_1$, `Q0`, `Q1`, `D_Ds`, `D_th_rem` $= \mathcal{R}_2$, face derivatives, `bulk_t1`/`bdry_t1`/`opp_t1`/`f3` with $\mathcal{R}_3..\mathcal{R}_7$, split ratios `q_1_out`/`q_rem_out`, `t1..t3`, `psi_out`/`psi_glob`/`tail`, `DQ_p`/`DQ_m`, `S_surf`/`invD`/`DS_surf`, `surf_tot`/`d_cross`, `Delta_N` $= \bar{N}$, `dev_psi` $= \mathcal{T}_{\mathrm{dev}}$, and `kappa_out` $= \kappa_{\mathrm{col}}$) to exact lines in `tiers12_iv.h` and `dyadic_tiers12.py`.

**In ordinary language:** Part two of the symbol guide covers all twenty-five rows of the column slope bound! Think back to how many pieces entered that column bound in Section 5. We had three sets of slab solver constants, midpoint decay factors, and far-wall drop factors. We also had single-beat and multi-beat wave terms, plus all seven positive remainders. On top of those came split bulk ratios, surface cross terms, the full pressure top, and trace drift! Without a printed map, checking that no factor was skipped or swapped between C and Python would take days. This table lines up every single letter in exact formula order across both languages. For each letter, it gives the exact variable name and line range in the C header and Python file! Almost every term shares the exact same short name in both code tracks. Where a helper name differs slightly between C and Python, both names sit side by side. An auditor never has to guess which line implements which piece of the bound! Every step of the linear slope cap stays open to direct inspection.

**Evidence status:** SCOPE. Symbol-level audit dictionary part 2 of 3 mapping the entire column bound $\kappa_{\mathrm{col}}$ across `mpfr/tiers12_iv.h` and `exact_rational/dyadic_tiers12.py`.

**Do not accidentally conclude:** Do not confuse `Delta_N` ($= \bar{N}$, the full numerator majorant including the constant mean-pressure contribution at `tiers12_iv.h`:1379--1386) with a zero-mean difference; row 23 confirms `Delta_N` implements $\bar{N}$ so the full-pressure quotient term is enclosed without omission.

**Try it:** Using Table 9, trace where $\bar{N}$ and $\mathcal{T}_{\mathrm{dev}}$ are computed in `tiers12_iv.h` and `dyadic_tiers12.py` just before `kappa_out` is assembled. Answer: $\bar{N}$ is `Delta_N` (`tiers12_iv.h`:1379--1386, `dyadic_tiers12.py`:596--604), $\mathcal{T}_{\mathrm{dev}}$ is `dev_psi` (`tiers12_iv.h`:1406--1446, `dyadic_tiers12.py`:606--630), and `kappa_out` combines them at lines 1448--1453 and 632--633.

### P72. Table 10: symbol-to-variable dictionary part three covering tier drivers, Tier 3, ball constants, gates, and Lean 4 remainders

**Where we are:** Appendix B Table 10 final symbol-to-code table closing the manuscript body before References, manuscript lines 1724-1757.

**What the passage is doing:** Completes the symbol-to-code correspondence across Track 2, Track 1B, and Track 3: maps Tier 1 tail constants (`c_tail`, `kappa_tail`), Tier 2 drivers, the `0.70` versus `kj * 10 <= 7 * ONE` routing test, Tier 3 (`eval_tier3_mode_exact_all_orders`), `kappa_0`, global coercivity and `r_guard` (`1/100000` in Track 1B), guard-set ball derivatives `D1_*`/`D2_*`, `q_ball`, `M_phi0..2`, `Ldp_out` ($L_{\Delta p}$) and `L2_out` ($L_2$), `r_ball` ($r_E$), `K_lip`, `T_self`, `dp_lo`/`dp_lean`, stage `[NK-6]` gates `g1a`/`g1b`/`g2`, and all paired Lean 4 equality and nonnegativity theorems `rem1..rem7` in `AlgebraicRemainders.lean`.

**In ordinary language:** This final table brings the whole paper and its three-track code guide to a clean close! Covering the last stage of the proof, it maps every tier driver and Tier 3 solver variable. It also maps every ball slope cap, fixed-point check, gate test, and Lean remainder theorem to exact lines! Three details in this table reward a close look. First, row four shows the mode routing test side by side in both certifiers. At line 518, the C code checks whether wave speed stays at or below 0.70. At line 316, dyadic Python checks that 10 times wave speed stays at or below 7 scale units! Second, row eight shows how Track 1B checks the 3/2 ball radius against 1/100000 at line 360! Third, the bottom row reaches across to Track 3 in the Lean remainder file. Across lines 56 to 313, it lists every one of the seven positive remainders by theorem name. Each remainder has both an exact ring identity proof and an ordered-ring positivity proof! Not one link in the entire three-track chain is left unmapped.

**Evidence status:** SCOPE. Terminal symbol-level audit dictionary part 3 of 3 linking Track 2, Track 1B, and Track 3 (`AlgebraicRemainders.lean`) down to exact line numbers.

**Do not accidentally conclude:** Do not assume Lean 4 only checks algebraic equality of the seven remainders $\mathcal{R}_1, \dots, \mathcal{R}_7$ without checking their sign; the final row of Table 10 documents paired theorems in `AlgebraicRemainders.lean`: seven `_eq` ring identities AND seven `_nonneg` ordered-ring nonnegativity theorems!

**Try it:** Count the paired remainder theorems listed in the final row of Table 10 (`rem1` through `rem7`, each having both an `_eq` theorem and a `_nonneg` theorem), plus `core_inv_sq_rem` from Table 7 row 8. Answer: $7 \times 2 = 14$ paired `_eq`/`_nonneg` theorems plus `core_inv_sq_rem` equals $15$ theorems in `AlgebraicRemainders.lean`.
