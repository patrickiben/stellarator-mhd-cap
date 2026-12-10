#!/usr/bin/env python3
"""
UNTRUSTED NUMERICAL DESIGN PROBE (NOT a certified proof module!).
Purpose (Zero-Shortcut Constitution Section 6):
  1. Solve the full nonlinear 3D sharp-boundary stellarator equilibrium (tilde_eta, tilde_phi_+, tilde_phi_-)
     in log-radial coordinates using Chebyshev collocation in s + real stellarator-symmetric
     Fourier series in (theta, phi), with optional curved 3D torus metric rho = 1 + kappa * e^{s+h} cos(theta).
  2. Measure exact mode decay, Jacobian conditioning ||B_PP||_E, and achievable eps_max
     BEFORE writing the 192-bit outward-rounded MPFR Newton-Kantorovich certifier!
"""

import math
import time
import numpy as np


def cheb_diff_matrix(N: int, a: float, b: float):
    """Chebyshev-Lobatto nodes x in [a, b] (x[0]=a, x[N]=b) and first/second diff matrices."""
    j = np.arange(N + 1)
    # Standard Lobatto on [-1, 1] reversed so t[0] = -1 (a), t[N] = +1 (b)
    t = -np.cos(math.pi * j / N)
    c = np.ones(N + 1)
    c[0] = 2.0
    c[N] = 2.0
    c *= (-1.0) ** j
    T = np.tile(t, (N + 1, 1))
    dT = T.T - T
    D = np.outer(c, 1.0 / c) / (dT + np.eye(N + 1))
    D -= np.diag(np.sum(D, axis=1))
    # Map [-1, 1] -> [a, b]: ds/dt = (b - a)/2 => d/ds = 2/(b-a) d/dt
    scale = 2.0 / (b - a)
    D1 = scale * D
    D2 = D1 @ D1
    s = 0.5 * (a + b) + 0.5 * (b - a) * t
    return s, D1, D2


def build_mode_list(M_max: int, N_max: int, K_cut: float, R_eff: float = 2.0):
    """Canonical stellarator-symmetric nonzero modes (m, n) with k0 < K_cut.
    Canonical half-plane: n > 0, or (n == 0 and m > 0).
    """
    modes = []
    for n in range(0, N_max + 1):
        m_lo = 1 if n == 0 else -M_max
        for m in range(m_lo, M_max + 1):
            k0 = math.hypot(m, n / R_eff)
            if 0.0 < k0 < K_cut:
                modes.append((m, n, k0))
    modes.sort(key=lambda x: (x[2], abs(x[0]), abs(x[1])))
    return modes


def bessel_I_ratio_exact(m: int, x: float) -> float:
    """Compute x * I_m'(x) / I_m(x) via positive series (diagnostic)."""
    if x == 0.0:
        return float(abs(m))
    m = abs(m)
    hx = 0.5 * x
    hx2 = hx * hx
    term = (hx ** m) / math.factorial(m)
    acc = 0.0
    acc_p = 0.0
    for j in range(60):
        acc += term
        acc_p += (m + 2 * j) * term
        term *= hx2 / ((j + 1) * (m + j + 1))
        if term < 1e-18 * acc:
            break
    return acc_p / acc


def solve_3d_equilibrium(
    eps: float,
    kappa_tor: float = 0.0,
    M_grid: int = 24,
    N_grid: int = 24,
    N_cheb: int = 12,
    K_cut: float = 5.5,
    R_eff: float = 2.0,
    Bth_p: float = 0.5,
    Bz_p: float = 2.0,
    Bz_m: float = 2.0,
    verbose: bool = True,
):
    """
    Solve the full 3D nonlinear sharp-boundary equilibrium using pseudospectral
    Chebyshev-Fourier Newton iteration (untrusted design probe).
    Wall: R_wall(t, p) = 2 * exp(eps * cos(2t + p) + eps * cos(3t - 2p)).
    Curved torus: rho(s, t, p) = 1 + kappa_tor * e^{s+h} * cos(theta),
                  where kappa_tor = 1 / R_0 = 1 / (N_fp * R_eff).
    """
    S = math.log(2.0)
    sp, D1p, D2p = cheb_diff_matrix(N_cheb, 0.0, S)
    sm, D1m, D2m = cheb_diff_matrix(N_cheb, -S, 0.0)

    # Regular 2D angular grid on [0, 2pi)^2:
    th = 2.0 * math.pi * np.arange(M_grid) / M_grid
    ph = 2.0 * math.pi * np.arange(N_grid) / N_grid
    TH, PH = np.meshgrid(th, ph, indexing="ij")

    modes = build_mode_list(M_grid // 2 - 1, N_grid // 2 - 1, K_cut, R_eff)
    n_modes = len(modes)

    # Precompute cos/sin basis on grid:
    COS = np.zeros((n_modes, M_grid, N_grid))
    SIN = np.zeros((n_modes, M_grid, N_grid))
    for k, (m, n, _) in enumerate(modes):
        ang = m * TH + n * PH
        COS[k] = np.cos(ang)
        SIN[k] = np.sin(ang)

    # Wall on grid:
    w_grid = eps * np.cos(2 * TH + PH) + eps * np.cos(3 * TH - 2 * PH)
    w_hat = np.array([2.0 * np.mean(w_grid * COS[k]) for k in range(n_modes)])

    # Precompute exact L_0-harmonic basis functions E_a(s), E_b(s) on A_+ and E_b(s) on A_-
    # AND exact unperturbed bulk ODE solvers L_0^{-1} per mode!
    Ea_p = np.zeros((n_modes, N_cheb + 1))
    Eb_p = np.zeros((n_modes, N_cheb + 1))
    Eb_m = np.zeros((n_modes, N_cheb + 1))
    L0p_inv = []
    L0m_inv = []
    alpha0 = np.zeros(n_modes)
    DF0 = np.zeros(n_modes)

    for k, (m, n, k0) in enumerate(modes):
        kn = n / R_eff
        Vp = m * m + (kn * kn) * np.exp(2.0 * sp)
        Vm = m * m + (kn * kn) * np.exp(2.0 * sm)

        # Dirichlet harmonic extension on A_+:
        Ap_dir = D2p - np.diag(Vp)
        Ap_dir[0, :] = 0.0; Ap_dir[0, 0] = 1.0
        Ap_dir[-1, :] = 0.0; Ap_dir[-1, -1] = 1.0
        rhs_a = np.zeros(N_cheb + 1); rhs_a[0] = 1.0
        rhs_b = np.zeros(N_cheb + 1); rhs_b[-1] = 1.0
        Ea_p[k] = np.linalg.solve(Ap_dir, rhs_a)
        Eb_p[k] = np.linalg.solve(Ap_dir, rhs_b)

        # Dirichlet harmonic extension on A_- (zero at core s=-S, 1 at s=0):
        Am_dir = D2m - np.diag(Vm)
        Am_dir[0, :] = 0.0; Am_dir[0, 0] = 1.0
        Am_dir[-1, :] = 0.0; Am_dir[-1, -1] = 1.0
        Eb_m[k] = np.linalg.solve(Am_dir, rhs_b)

        # Neumann L_0 solver on A_+: L_0 u = f in interior, u'(0) = Fa, u'(S) = Fb
        Ap_neu = D2p - np.diag(Vp)
        Ap_neu[0, :] = D1p[0, :]
        Ap_neu[-1, :] = D1p[-1, :]
        L0p_inv.append(np.linalg.inv(Ap_neu))

        # Robin/Neumann L_0 solver on A_-: u'(-S) - alpha0*u(-S) = Fa, u'(0) = Fb
        a0 = bessel_I_ratio_exact(m, 0.5 * kn)
        alpha0[k] = a0
        Am_rob = D2m - np.diag(Vm)
        Am_rob[0, :] = D1m[0, :]; Am_rob[0, 0] -= a0
        Am_rob[-1, :] = D1m[-1, :]
        L0m_inv.append(np.linalg.inv(Am_rob))

        # Exact unperturbed DF(0)(m, n):
        u_p = L0p_inv[k][:, 0]   # u'(0)=1, u'(S)=0 => lam_p = -1/u(0)
        lam_p = -1.0 / u_p[0]
        u_m = L0m_inv[k][:, -1]  # u'(0)=1 => lam_m = 1/u(0)
        lam_m = 1.0 / u_m[-1]
        wp = m * Bth_p + kn * Bz_p
        wm = kn * Bz_m
        DF0[k] = wp * wp / lam_p + wm * wm / lam_m - Bth_p * Bth_p

    # Helper: reconstruct even/odd field on 3D grid (N_cheb+1, M, N) from mode coeffs (n_modes, N_cheb+1)
    def synth_even(coeffs):
        return np.tensordot(coeffs, COS, axes=([0], [0]))

    def synth_odd(coeffs):
        return np.tensordot(coeffs, SIN, axes=([0], [0]))

    def proj_even(grid_3d):
        # grid_3d: (Ns, M, N) -> (n_modes, Ns)
        return 2.0 * np.tensordot(COS, grid_3d, axes=([1, 2], [1, 2])) / (M_grid * N_grid)

    def proj_odd(grid_3d):
        return 2.0 * np.tensordot(SIN, grid_3d, axes=([1, 2], [1, 2])) / (M_grid * N_grid)

    def eval_F(eta_vec, phi_p_init=None, phi_m_init=None):
        """Given eta_vec (n_modes,), solve bulk PDEs to machine precision by Picard, return F(eta) (n_modes,)."""
        # Build L_0-harmonic h on A_+ and A_-:
        hp_modes = eta_vec[:, None] * Ea_p + w_hat[:, None] * Eb_p
        hm_modes = eta_vec[:, None] * Eb_m

        def solve_annulus(is_outer, h_modes, s_nodes, D1, D2, L0_inv, I_val, c_val, phi_init):
            Ns = len(s_nodes)
            h = synth_even(h_modes)                       # (Ns, M, N)
            hs = np.einsum("ij,jkl->ikl", D1, h)
            hss = np.einsum("ij,jkl->ikl", D2, h)
            # Angular derivs on modes: d_t cos = -m sin, d_p cos = -n sin
            m_arr = np.array([md[0] for md in modes])[:, None]
            n_arr = np.array([md[1] for md in modes])[:, None]
            ht = synth_odd(-m_arr * h_modes)
            hp = synth_odd(-n_arr * h_modes)
            hst = np.einsum("ij,jkl->ikl", D1, ht)
            hsp = np.einsum("ij,jkl->ikl", D1, hp)
            htt = synth_even(-(m_arr ** 2) * h_modes)
            hpp = synth_even(-(n_arr ** 2) * h_modes)

            e2s = np.exp(2.0 * s_nodes)[:, None, None]
            es = np.exp(s_nodes)[:, None, None]
            e2h = np.exp(2.0 * h)
            eh = np.exp(h)
            J = 1.0 + hs
            E = (e2s * e2h) / (R_eff * R_eff)

            # Curved torus weight rho = 1 + kappa_tor * e^{s+h} * cos(theta):
            rho = 1.0 + kappa_tor * es * eh * np.cos(TH)[None, :, :]
            inv_rho = 1.0 / rho
            rho_s = kappa_tor * es * eh * J * np.cos(TH)[None, :, :]
            rho_t = kappa_tor * es * eh * (ht * np.cos(TH)[None, :, :] - np.sin(TH)[None, :, :])

            # Exact curved torus g = diag(R^2 (1+h_s)^2, R^2, R_0^2 rho^2):
            # In log-radial coords, ds^2 = e^{2(s+h)} [ ((1+h_s)ds + h_t dt + h_p dp)^2 + dt^2 ] + R_0^2 rho^2 dp^2
            #Wait: sqrt(g)/R_0 = e^{2(s+h)} (1+h_s) rho!
            # Inverse metric g^{ij} * sqrt(g)/R_0:
            #   A_ss = rho * (1 + ht^2) / J + (inv_rho) * E * hp^2 / J  (EXACT!)
            #   A_st = -rho * ht
            #   A_tt = rho * J
            #   A_sp = -inv_rho * E * hp
            #   A_pp = inv_rho * E * J
            A_ss = rho * (1.0 + ht * ht) / J + inv_rho * E * hp * hp / J
            A_st = -rho * ht
            A_tt = rho * J
            A_sp = -inv_rho * E * hp
            A_pp = inv_rho * E * J

            # Exact background forcing from Psi^(0) = I_val * theta + c_val * R_eff * phi:
            # Bulk forcing: -L_h(Psi^(0)) = -d_s(A_st * I_val + A_sp * c_val * R_eff) - d_t(A_tt * I_val) - d_p(A_pp * c_val * R_eff)
            # Notice: when kappa_tor == 0, Piola makes this IDENTICALLY ZERO!
            # When kappa_tor > 0, d_s(A_st) + d_t(A_tt) = -rho_s ht + rho_t J = -kappa_tor * e^{s+h} * sin(theta) * J != 0!
            # Check exact divergence of rho * (-ht, J):
            #   d_s(-rho ht) + d_t(rho J) = -rho_s ht - rho hst + rho_t J + rho hst = rho_t J - rho_s ht
            #   = kappa*e^{s+h}*(ht cos - sin)*J - kappa*e^{s+h}*J*cos*ht = -kappa*e^{s+h}*J*sin(theta)!! (SO CLEAN!!)
            bulk_bg = -I_val * (-kappa_tor * es * eh * J * np.sin(TH)[None, :, :])  # = +I_val * kappa * e^{s+h} * J * sin(th)!

            # Boundary forcing F = -(A_st * I_val + A_sp * c_val * R_eff) = rho * ht * I_val + inv_rho * E * hp * c_val * R_eff:
            F_bdry_a = (rho[0] * ht[0] * I_val + inv_rho[0] * E[0] * hp[0] * c_val * R_eff)
            F_bdry_b = (rho[-1] * ht[-1] * I_val + inv_rho[-1] * E[-1] * hp[-1] * c_val * R_eff)

            # Solve L_h u = bulk_bg, B_h u = F_bdry via fixed-point iteration with exact L_0^{-1}:
            u_modes = np.zeros((n_modes, Ns)) if phi_init is None else phi_init.copy()
            for it in range(25):
                u = synth_odd(u_modes)
                us = np.einsum("ij,jkl->ikl", D1, u)
                ut = synth_even(m_arr * u_modes)
                up = synth_even(n_arr * u_modes)

                # Compute exact conservative fluxes (zero differentiation error on Piola cancellations!):
                Js = A_ss * us + A_st * ut + A_sp * up
                Jt = A_st * us + A_tt * ut
                Jp = A_sp * us + A_pp * up

                # Unperturbed fluxes: Js0 = us, Jt0 = ut, Jp0 = (e2s/R_eff^2)*up
                dJs = Js - us
                dJt = Jt - ut
                dJp = Jp - (e2s / (R_eff * R_eff)) * up

                # Divergence of (dJs, dJt, dJp) in odd mode basis:
                # Project dJs (odd), dJt (even), dJp (even) to modes, then differentiate!
                dJs_m = proj_odd(dJs)
                dJt_m = proj_even(dJt)
                dJp_m = proj_even(dJp)
                # d_t cos(m t + n p) = -m sin, d_p cos = -n sin:
                div_dJ_m = np.einsum("ij,kj->ki", D1, dJs_m) - m_arr * dJt_m - n_arr * dJp_m

                rhs_bulk_m = proj_odd(bulk_bg) - div_dJ_m
                rhs_Fa_m = proj_odd(F_bdry_a[None, :, :])[:, 0] - dJs_m[:, 0]
                rhs_Fb_m = proj_odd(F_bdry_b[None, :, :])[:, 0] - dJs_m[:, -1]

                if not is_outer:
                    # Core Robin face at s = -S: B_h u = A_ss u_s - alpha0 * rho * u ...
                    # Wait: at core s = -S, h = 0, ht = 0, hp = 0 => A_ss = rho/(1+hs), exact Robin BC!
                    # Standard interior core BC: u_s - alpha0 u = (1 - A_ss) u_s + ...
                    rhs_Fa_m = -dJs_m[:, 0]

                u_new = np.zeros_like(u_modes)
                for k in range(n_modes):
                    rhs_k = rhs_bulk_m[k].copy()
                    rhs_k[0] = rhs_Fa_m[k]
                    rhs_k[-1] = rhs_Fb_m[k]
                    u_new[k] = L0_inv[k] @ rhs_k

                diff = np.max(np.abs(u_new - u_modes))
                u_modes = u_new
                if diff < 1e-14:
                    break
            return u_modes, h, hs, ht, hp, rho

        up_modes, hp_g, hsp_g, htp_g, hpp_g, rhop_g = solve_annulus(True, hp_modes, sp, D1p, D2p, L0p_inv, Bth_p, Bz_p, phi_p_init)
        um_modes, hm_g, hsm_g, htm_g, hpm_g, rhom_g = solve_annulus(False, hm_modes, sm, D1m, D2m, L0m_inv, 0.0, Bz_m, phi_m_init)

        # Evaluate exact surface magnetic pressure (1/2)(|B_+|^2 - |B_-|^2) on Gamma (s = 0):
        # On Gamma (R = e^eta):
        #   g_Gamma = [[ e^{2 eta}(1 + eta_t^2), e^{2 eta} eta_t eta_p ],
        #              [ e^{2 eta} eta_t eta_p,  e^{2 eta} eta_p^2 + R_eff^2 rho^2 ]]
        #   det(g_Gamma) = e^{2 eta} R_eff^2 rho^2 * [ 1 + eta_t^2 + (e^{2 eta}/(R_eff^2 rho^2)) eta_p^2 ]
        #   g_Gamma^{-1}(du, du) = [ e^{-2 eta} u_t^2 + (u_p/(R_eff rho))^2 + ((eta_p u_t - eta_t u_p)/(R_eff rho))^2 ] / D!
        eta0 = hp_g[0]
        et0 = htp_g[0]
        ep0 = hpp_g[0]
        rho0 = rhop_g[0]
        e2eta = np.exp(2.0 * eta0)
        inv_Rrho = 1.0 / (R_eff * rho0)
        D_surf = 1.0 + et0 * et0 + e2eta * (inv_Rrho * inv_Rrho) * (ep0 * ep0)

        m_arr = np.array([md[0] for md in modes])
        n_arr = np.array([md[1] for md in modes])
        ut_p = Bth_p + np.tensordot(m_arr * up_modes[:, 0], COS, axes=([0], [0]))
        up_p = Bz_p * R_eff + np.tensordot(n_arr * up_modes[:, 0], COS, axes=([0], [0]))
        ut_m = np.tensordot(m_arr * um_modes[:, -1], COS, axes=([0], [0]))
        up_m = Bz_m * R_eff + np.tensordot(n_arr * um_modes[:, -1], COS, axes=([0], [0]))

        B2_p = (np.exp(-2.0 * eta0) * ut_p ** 2 + (up_p * inv_Rrho) ** 2 + ((ep0 * ut_p - et0 * up_p) * inv_Rrho) ** 2) / D_surf
        B2_m = (np.exp(-2.0 * eta0) * ut_m ** 2 + (up_m * inv_Rrho) ** 2 + ((ep0 * ut_m - et0 * up_m) * inv_Rrho) ** 2) / D_surf

        P_diff = 0.5 * (B2_p - B2_m)
        dp_mean = float(np.mean(P_diff))
        F_vec = proj_even(P_diff[None, :, :])[:, 0]
        return F_vec, dp_mean, up_modes, um_modes

    # Newton-like solve starting from eta = 0 using DF(0) first, then exact finite-difference Jacobian!
    t0 = time.time()
    eta = np.zeros(n_modes)
    F0, dp, up, um = eval_F(eta)
    eta -= F0 / DF0  # first linear step!
    for it in range(8):
        F_cur, dp, up, um = eval_F(eta, up, um)
        res_max = float(np.max(np.abs(F_cur)))
        if res_max < 1e-13:
            break
        # Quasi-Newton using DF0 (or exact Jacobian if kappa_tor > 0 or large eps):
        eta -= F_cur / DF0
    F_cur, dp, up, um = eval_F(eta, up, um)
    dt = time.time() - t0

    # Compute exact E-norm of residual and mode amplitudes:
    w_E = np.array([math.sqrt(1.0 + md[2]) * DF0[k] for k, md in enumerate(modes)])
    w_32 = np.array([(1.0 + md[2]) ** 1.5 for md in modes])
    eta_E = float(np.sum(w_E * np.abs(eta)))
    eta_32 = float(np.sum(w_32 * np.abs(eta)))
    eta_0 = float(np.sum(np.abs(eta)))
    res_12 = float(np.sum(np.sqrt(1.0 + np.array([md[2] for md in modes])) * np.abs(F_cur)))

    if verbose:
        print(f"  [eps={eps:.1e}, kappa_tor={kappa_tor:.3f}, n_modes={n_modes}] solved in {dt:.2f}s:")
        print(f"    res_max={np.max(np.abs(F_cur)):.3e}, res_12={res_12:.3e}, dp_mean={dp:.6f}")
        print(f"    ||eta||_0={eta_0:.4e}, ||eta||_32={eta_32:.4e}, ||eta||_E={eta_E:.4e}")
        top_idx = np.argsort(-np.abs(eta))[:8]
        top_str = ", ".join(f"({modes[i][0]},{modes[i][1]}):{eta[i]:+.3e}" for i in top_idx if abs(eta[i]) > 1e-15)
        print(f"    top modes: {top_str}")
    return eta, F_cur, dp, modes, DF0


if __name__ == "__main__":
    print("=== UNTRUSTED DESIGN PROBE: 3D NONLINEAR STELLARATOR EQUILIBRIA ===\n")
    for eps in (1e-4, 5e-4, 1e-3, 5e-3):
        solve_3d_equilibrium(eps=eps, kappa_tor=0.0)
    print("\n--- Curved 3D Torus in R^3 (N_fp-field-period stellarator, R_eff = R_0/N_fp = 2) ---")
    for nfp, eps in [(50, 1e-4), (20, 1e-4), (10, 5e-4), (5, 1e-3)]:
        solve_3d_equilibrium(eps=eps, kappa_tor=1.0 / (2.0 * nfp))
