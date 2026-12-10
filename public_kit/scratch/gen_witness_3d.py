#!/usr/bin/env python3
"""
UNTRUSTED WITNESS GENERATOR (NOT part of the certified proof!).
Computes high-accuracy (1e-15) Chebyshev-Fourier polynomial approximations
  (tilde_eta, tilde_h_+, tilde_h_-, tilde_phi_+, tilde_phi_-)
for:
  1. Theorem 1a: Solid-core straight 3D two-helicity stellarator (kappa=0, eps=1/10000)
  2. Theorem 1b: Solid-core straight 3D two-helicity stellarator (kappa=0, eps=1/5000)
  3. Theorem 2:  Curved 3D toroidal shell stellarator in Euclidean R^3
                 (is_shell_core=1, kappa_tor=1/10000 & 1/5000, eps=1/10000)

Writes exact decimal/rational witness files read and independently verified
from scratch by the outward-rounded 192-bit MPFR certifier cert_3d_stellarator_nk_mpfr.c.
"""

import math
import numpy as np


CHEB_D = 16


def cheb_diff_matrix(N: int, a: float, b: float):
    j = np.arange(N + 1)
    t = -np.cos(math.pi * j / N)
    c = np.ones(N + 1)
    c[0] = 2.0
    c[N] = 2.0
    c *= (-1.0) ** j
    T = np.tile(t, (N + 1, 1))
    dT = T.T - T
    D = np.outer(c, 1.0 / c) / (dT + np.eye(N + 1))
    D -= np.diag(np.sum(D, axis=1))
    scale = 2.0 / (b - a)
    D1 = scale * D
    D2 = D1 @ D1
    s = 0.5 * (a + b) + 0.5 * (b - a) * t
    return s, t, D1, D2


def vals_to_cheb_coeffs(vals: np.ndarray) -> np.ndarray:
    """Exact DCT-I transform from Lobatto nodes t_j = -cos(pi*j/N) to Chebyshev coeffs c_0..c_N."""
    N = len(vals) - 1
    # Notice t_j = -cos(pi*j/N) => T_p(t_j) = (-1)^p cos(pi*p*j/N)!
    j = np.arange(N + 1)
    w = np.ones(N + 1)
    w[0] = 0.5
    w[N] = 0.5
    coeffs = np.zeros(N + 1)
    for p in range(N + 1):
        Tp = ((-1.0) ** p) * np.cos(math.pi * p * j / N)
        fac = 2.0 / N
        if p == 0 or p == N:
            fac = 1.0 / N
        coeffs[p] = fac * np.sum(w * vals * Tp)
    return coeffs


def bessel_I_ratio(m: int, x: float) -> float:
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


def build_modes(M_max: int, N_max: int, R_eff: float = 2.0):
    modes = []
    for n in range(0, N_max + 1):
        m_lo = 1 if n == 0 else -M_max
        for m in range(m_lo, M_max + 1):
            k0 = math.hypot(m, n / R_eff)
            modes.append((m, n, k0))
    return modes


def generate_witness(
    out_path: str,
    eps_str: str,
    kappa_str: str,
    is_shell_core: int,
    M_max: int = 10,
    N_max: int = 8,
    M_grid: int = 28,
    N_grid: int = 24,
    tol_keep: float = 1e-14,
):
    eps = float(eval(eps_str))
    kappa_tor = float(eval(kappa_str))
    S = math.log(2.0)
    R_eff = 2.0
    Bth_p = 0.5
    Bz_p = 2.0
    Bz_m = 2.0

    sp, tp, D1p, D2p = cheb_diff_matrix(CHEB_D, 0.0, S)
    sm, tm, D1m, D2m = cheb_diff_matrix(CHEB_D, -S, 0.0)

    th = 2.0 * math.pi * np.arange(M_grid) / M_grid
    ph = 2.0 * math.pi * np.arange(N_grid) / N_grid
    TH, PH = np.meshgrid(th, ph, indexing="ij")

    modes = build_modes(M_max, N_max, R_eff)
    nm = len(modes)
    COS = np.array([np.cos(m * TH + n * PH) for m, n, _ in modes])
    SIN = np.array([np.sin(m * TH + n * PH) for m, n, _ in modes])
    m_arr = np.array([md[0] for md in modes])[:, None]
    n_arr = np.array([md[1] for md in modes])[:, None]

    w_grid = eps * np.cos(2 * TH + PH) + eps * np.cos(3 * TH - 2 * PH)
    w_hat = np.array([2.0 * np.mean(w_grid * COS[k]) for k in range(nm)])

    Ea_p = np.zeros((nm, CHEB_D + 1))
    Eb_p = np.zeros((nm, CHEB_D + 1))
    Eb_m = np.zeros((nm, CHEB_D + 1))
    L0p_inv = []
    L0m_inv = []
    DF0 = np.zeros(nm)

    for k, (m, n, k0) in enumerate(modes):
        kn = n / R_eff
        Vp = m * m + kn * kn * np.exp(2.0 * sp)
        Vm = m * m + kn * kn * np.exp(2.0 * sm)

        Ap_d = D2p - np.diag(Vp)
        Ap_d[0, :] = 0.0; Ap_d[0, 0] = 1.0
        Ap_d[-1, :] = 0.0; Ap_d[-1, -1] = 1.0
        ra = np.zeros(CHEB_D + 1); ra[0] = 1.0
        rb = np.zeros(CHEB_D + 1); rb[-1] = 1.0
        Ea_p[k] = np.linalg.solve(Ap_d, ra)
        Eb_p[k] = np.linalg.solve(Ap_d, rb)

        Am_d = D2m - np.diag(Vm)
        Am_d[0, :] = 0.0; Am_d[0, 0] = 1.0
        Am_d[-1, :] = 0.0; Am_d[-1, -1] = 1.0
        Eb_m[k] = np.linalg.solve(Am_d, rb)

        Ap_n = D2p - np.diag(Vp)
        Ap_n[0, :] = D1p[0, :]; Ap_n[-1, :] = D1p[-1, :]
        L0p_inv.append(np.linalg.inv(Ap_n))

        a0 = 0.0 if is_shell_core else bessel_I_ratio(m, 0.5 * kn)
        Am_r = D2m - np.diag(Vm)
        Am_r[0, :] = D1m[0, :]; Am_r[0, 0] -= a0
        Am_r[-1, :] = D1m[-1, :]
        L0m_inv.append(np.linalg.inv(Am_r))

        lam_p = -1.0 / L0p_inv[k][0, 0]
        lam_m = 1.0 / L0m_inv[k][-1, -1]
        wp = m * Bth_p + kn * Bz_p
        wm = kn * Bz_m
        DF0[k] = wp * wp / lam_p + wm * wm / lam_m - Bth_p * Bth_p

    def se(c): return np.tensordot(c, COS, axes=([0], [0]))
    def so(c): return np.tensordot(c, SIN, axes=([0], [0]))
    def pe(g): return 2.0 * np.tensordot(COS, g, axes=([1, 2], [1, 2])) / (M_grid * N_grid)
    def po(g): return 2.0 * np.tensordot(SIN, g, axes=([1, 2], [1, 2])) / (M_grid * N_grid)

    def eval_F(ev, up_init=None, um_init=None):
        hp_m = ev[:, None] * Ea_p + w_hat[:, None] * Eb_p
        hm_m = ev[:, None] * Eb_m

        def sa(iso, hm, sn, D1, L0i, Iv, cv, u_init):
            h = se(hm)
            hs = np.einsum("ij,jkl->ikl", D1, h)
            ht = so(-m_arr * hm)
            hp = so(-n_arr * hm)
            e2s = np.exp(2.0 * sn)[:, None, None]
            es = np.exp(sn)[:, None, None]
            e2h = np.exp(2.0 * h)
            eh = np.exp(h)
            J = 1.0 + hs
            E = e2s * e2h / (R_eff * R_eff)
            rho = 1.0 + kappa_tor * es * eh * np.cos(TH)[None, :, :]
            ir = 1.0 / rho
            Ass = rho * (1.0 + ht * ht) / J + ir * E * hp * hp / J
            Ast = -rho * ht
            Att = rho * J
            Asp = -ir * E * hp
            App = ir * E * J
            bg = Iv * kappa_tor * es * eh * J * np.sin(TH)[None, :, :]
            Fa = rho[0] * ht[0] * Iv + ir[0] * E[0] * hp[0] * cv * R_eff
            Fb = rho[-1] * ht[-1] * Iv + ir[-1] * E[-1] * hp[-1] * cv * R_eff

            um = np.zeros((nm, CHEB_D + 1)) if u_init is None else u_init.copy()
            for _ in range(30):
                u = so(um)
                us = np.einsum("ij,jkl->ikl", D1, u)
                ut = se(m_arr * um)
                up = se(n_arr * um)
                dJs = Ass * us + Ast * ut + Asp * up - us
                dJt = Ast * us + Att * ut - ut
                dJp = Asp * us + App * up - (e2s / (R_eff * R_eff)) * up
                dJsm = po(dJs); dJtm = pe(dJt); dJpm = pe(dJp)
                div = np.einsum("ij,kj->ki", D1, dJsm) - m_arr * dJtm - n_arr * dJpm
                rb = po(bg) - div
                rfa = (po(Fa[None, :, :])[:, 0] if iso else 0.0) - dJsm[:, 0]
                rfb = po(Fb[None, :, :])[:, 0] - dJsm[:, -1]
                un = np.zeros_like(um)
                for k in range(nm):
                    rk = rb[k].copy()
                    rk[0] = rfa[k]
                    rk[-1] = rfb[k]
                    un[k] = L0i[k] @ rk
                if np.max(np.abs(un - um)) < 1e-15:
                    um = un
                    break
                um = un
            return um, h, ht, hp, rho

        upm, hpg, htpg, hppg, rhog = sa(True, hp_m, sp, D1p, L0p_inv, Bth_p, Bz_p, up_init)
        umm, _, _, _, _ = sa(False, hm_m, sm, D1m, L0m_inv, 0.0, Bz_m, um_init)

        eta0 = hpg[0]; et0 = htpg[0]; ep0 = hppg[0]
        ir = 1.0 / (R_eff * rhog[0])
        Ds = 1.0 + et0 * et0 + np.exp(2.0 * eta0) * (ir * ir) * (ep0 * ep0)
        utp = Bth_p + np.tensordot(m_arr[:, 0] * upm[:, 0], COS, axes=([0], [0]))
        upp = Bz_p * R_eff + np.tensordot(n_arr[:, 0] * upm[:, 0], COS, axes=([0], [0]))
        utm = np.tensordot(m_arr[:, 0] * umm[:, -1], COS, axes=([0], [0]))
        upm0 = Bz_m * R_eff + np.tensordot(n_arr[:, 0] * umm[:, -1], COS, axes=([0], [0]))
        B2p = (np.exp(-2.0 * eta0) * utp ** 2 + (upp * ir) ** 2 + ((ep0 * utp - et0 * upp) * ir) ** 2) / Ds
        B2m = (np.exp(-2.0 * eta0) * utm ** 2 + (upm0 * ir) ** 2 + ((ep0 * utm - et0 * upm0) * ir) ** 2) / Ds
        P_diff = 0.5 * (B2p - B2m)
        return pe(P_diff[None, :, :])[:, 0], float(np.mean(P_diff)), upm, umm, hp_m, hm_m

    eta = np.zeros(nm)
    up, um = None, None
    for it in range(15):
        Fc, dp, up, um, hp_m, hm_m = eval_F(eta, up, um)
        if np.max(np.abs(Fc)) < 1e-15:
            break
        eta -= Fc / DF0
    Fc, dp, up, um, hp_m, hm_m = eval_F(eta, up, um)

    # Filter sparse modes above tol_keep:
    eta_list = [(modes[k][0], modes[k][1], eta[k]) for k in range(nm) if abs(eta[k]) > tol_keep]
    hp_list = [(modes[k][0], modes[k][1], vals_to_cheb_coeffs(hp_m[k])) for k in range(nm) if np.max(np.abs(hp_m[k])) > tol_keep]
    hm_list = [(modes[k][0], modes[k][1], vals_to_cheb_coeffs(hm_m[k])) for k in range(nm) if np.max(np.abs(hm_m[k])) > tol_keep]
    phip_list = [(modes[k][0], modes[k][1], vals_to_cheb_coeffs(up[k])) for k in range(nm) if np.max(np.abs(up[k])) > tol_keep]
    phim_list = [(modes[k][0], modes[k][1], vals_to_cheb_coeffs(um[k])) for k in range(nm) if np.max(np.abs(um[k])) > tol_keep]

    with open(out_path, "w") as f:
        f.write(f"PARAMS 1 2 2 1/2 2 2 {eps_str} {eps_str} {kappa_str} {is_shell_core}\n")
        f.write(f"ETA_COUNT {len(eta_list)}\n")
        for m, n, val in eta_list:
            f.write(f"{m} {n} {val:.17e}\n")
        for tag, lst in [("HP_COUNT", hp_list), ("HM_COUNT", hm_list), ("PHIP_COUNT", phip_list), ("PHIM_COUNT", phim_list)]:
            f.write(f"{tag} {len(lst)}\n")
            for m, n, cs in lst:
                c_str = " ".join(f"{c:.17e}" for c in cs)
                f.write(f"{m} {n} {c_str}\n")

    print(f"Wrote {out_path}: eps={eps_str}, kappa={kappa_str}, shell={is_shell_core} | "
          f"res={np.max(np.abs(Fc)):.2e}, dp={dp:.6f}, modes(eta={len(eta_list)}, hp={len(hp_list)}, phip={len(phip_list)}, phim={len(phim_list)})")


if __name__ == "__main__":
    generate_witness("scratch/witness_straight_1e4.txt", "1/10000", "0", 0)
    generate_witness("scratch/witness_straight_2e4.txt", "1/5000", "0", 0)
    generate_witness("scratch/witness_curved_1e4.txt", "1/10000", "1/10000", 1)
    generate_witness("scratch/witness_curved_eps1e4_kap2e4_uncertified.txt", "1/10000", "1/5000", 1)
