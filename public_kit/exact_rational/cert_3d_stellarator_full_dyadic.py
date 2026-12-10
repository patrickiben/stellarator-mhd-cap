#!/usr/bin/env python3
"""
cert_3d_stellarator_full_dyadic.py — Independent Non-C / Non-MPFR / Float-Free 256-Bit
Outward-Rounded Dyadic-Rational Newton-Kantorovich Certifier for Full-Amplitude 3D
Sharp-Boundary Stellarator Equilibria (Theorems 1a, 1b, and 2).

Independently certifies all three full-amplitude witnesses (`witness_straight_1e4.txt`,
`witness_straight_2e4.txt`, `witness_curved_1e4.txt`) and verifies all 31 exact rational
cross-track gates (`9 + 9 + 13 = 31`) consumed by `lean4/StellaratorProof/ExactWitness.lean`
using pure Python arbitrary-precision `int` and `fractions.Fraction` arithmetic:
  - ZERO C / GMP / MPFR dependencies
  - ZERO IEEE-754 floating-point literals or `float(...)` calls (AST-verified in `--selftest`)
  - ZERO external libraries (`numpy`, `scipy`, `sympy`, `mpmath`)
  - ZERO Python `assert` statements (fail-closed `require(...)` raising `RuntimeError`)
"""

from dataclasses import dataclass
from fractions import Fraction
import pathlib
import sys
import time
from typing import Optional

from dyadic_iv_elem import (
    HALF, ONE, P_BITS, Iv, audit_ast_zero_float_and_assert, div_up, dn_mul,
    fmt_dn_fix, fmt_dn_sci, fmt_up_fix, fmt_up_sci, iv_abs, iv_add, iv_div,
    iv_frac, iv_from_fraction, iv_int, iv_mul, iv_pow_ui, iv_sqr, iv_sqrt,
    iv_sub, require, require_ge_qstr, require_le_qstr, up_div, up_mul,
)
import dyadic_iv_elem
from dyadic_ode_cheb import (
    compute_bochner_bounds, eval_bessel_I_and_deriv, eval_shell_ode,
)
import dyadic_ode_cheb
from dyadic_sf_field import Witness, is_main_mode, witness_load
import dyadic_sf_field
from dyadic_ball_l2 import BallSideIn, compute_exact_ball_L2_and_dp_lip
import dyadic_ball_l2
from dyadic_tier3 import build_pruned_bulk_caches, eval_tier3_mode_exact_all_orders
import dyadic_tier3
from dyadic_tiers12 import eval_analytic_contraction_bound
import dyadic_tiers12
from dyadic_witness_cache import (
    compute_q_glob, compute_witness_norms,
    eval_annulus_pde_residual_from_cache,
    eval_surface_pressure_residual_from_cache, witness_metric_cache_init,
)
import dyadic_witness_cache


def eval_mode_DF0(W: Witness, m: int, n: int) -> tuple[Iv, Iv, Iv, Iv]:
    """Compute exact unperturbed (df_0, lam_p, lam_m, alpha_0) for mode (m, n)."""
    ma = abs(m)
    one = iv_int(1)
    half = (HALF, HALF)
    r0 = iv_mul(W.r1, half)
    kn = iv_div(iv_int(n), W.R_eff)
    Bth2 = iv_sqr(W.Bth_p)

    if n == 0:
        m_iv = iv_int(ma)
        xp = iv_pow_ui(iv_div(W.r2, W.r1), 2 * ma)
        lam_p = iv_div(iv_mul(m_iv, iv_div(iv_sub(xp, one), iv_add(xp, one))), W.r1)
        if W.is_shell_core:
            lam_m = lam_p
            a0 = (0, 0)
        else:
            lam_m = iv_div(m_iv, W.r1)
            a0 = m_iv
    else:
        lam_p, _ = eval_shell_ode(True, ma, kn, W.r1, W.r2)
        if W.is_shell_core:
            lam_m, _ = eval_shell_ode(False, ma, kn, r0, W.r1)
            a0 = (0, 0)
        else:
            kn_r1 = iv_mul(kn, W.r1)
            Im1, Imp1 = eval_bessel_I_and_deriv(ma, kn_r1)
            lam_m = iv_mul(kn, iv_div(Imp1, Im1))
            kn_r0 = iv_mul(kn, r0)
            Im0, Imp0 = eval_bessel_I_and_deriv(ma, kn_r0)
            a0 = iv_mul(kn_r0, iv_div(Imp0, Im0))

    ms_iv = iv_int(m)
    wp = iv_add(iv_div(iv_mul(ms_iv, W.Bth_p), W.r1), iv_mul(kn, W.Bz_p))
    wm = iv_mul(kn, W.Bz_m)
    df = iv_sub(iv_add(iv_div(iv_sqr(wp), lam_p), iv_div(iv_sqr(wm), lam_m)), iv_div(Bth2, W.r1))
    require(df[0] > 0, f"eval_mode_DF0 non-coercive on ({m},{n})")
    return (df, lam_p, lam_m, a0)


def compute_mode_k_mu_iv(m: int, n: int, R_eff: Iv) -> tuple[Iv, Iv]:
    m2 = iv_int(m * m)
    kn2 = iv_sqr(iv_div(iv_int(n), R_eff))
    k0 = iv_sqrt(iv_add(m2, kn2))
    mu_m = iv_sqrt(iv_add(m2, iv_mul(iv_frac(1, 4), kn2)))
    return (k0, mu_m)


@dataclass
class LeanGate:
    delta0_q: str
    kappa0_q: str
    L2_q: str
    r_ball_q: str
    dp_lo_q: str
    eta21_q: str
    wE21_q: str
    eta32_q: str
    wE32_q: str
    eta10_q: Optional[str] = None
    wE10_q: Optional[str] = None
    eta11_q: Optional[str] = None
    wE11_q: Optional[str] = None


def certify_witness(label: str, path: str, gate: Optional[LeanGate]) -> int:
    t0_ns = time.monotonic_ns()
    p_obj = pathlib.Path(path)
    if not p_obj.is_absolute():
        p_load = str(pathlib.Path(__file__).resolve().parent.parent / p_obj)
    else:
        p_load = path
    print("================================================================================")
    print(f"  DYADIC-256 CROSS-CERTIFYING: {label}")
    print(f"  Witness: {path}")
    print("================================================================================")

    W = witness_load(p_load)
    tab = W.tab
    one = iv_int(1)
    half = (HALF, HALF)
    k_half = iv_frac(1, 2)
    mu_half = iv_frac(1, 4)

    # [NK-1] Global Coercivity & Exact Unperturbed Spectrum
    alpha0_arr: list[Iv] = [(0, 0)] * tab.count
    df0_arr: list[Iv] = [(0, 0)] * tab.count
    lp_arr: list[Iv] = [(0, 0)] * tab.count
    lm_arr: list[Iv] = [(0, 0)] * tab.count

    Bth2 = iv_sqr(W.Bth_p)
    Bzp2 = iv_sqr(W.Bz_p)
    Bzm2 = iv_sqr(W.Bz_m)
    tr = iv_add(iv_add(Bth2, Bzp2), Bzm2)
    det = iv_mul(Bth2, Bzm2)
    sdisc = iv_sqrt(iv_sub(iv_sqr(tr), iv_mul(iv_int(4), det)))
    mu_min = iv_div(iv_mul(iv_int(2), det), iv_add(tr, sdisc))
    sqrt_mu = iv_sqrt(mu_min)

    KN_INT = 10
    K_N = iv_int(KN_INT)
    K_out = iv_frac(27, 4)
    gamma_t = iv_sub(iv_div(K_N, iv_add(K_N, half)), iv_div(Bth2, iv_mul(K_N, mu_min)))
    require(gamma_t[0] > 0, "tail gamma <= 0")

    c_tail = iv_mul(iv_mul(gamma_t, mu_min), iv_div(K_N, iv_add(one, K_N)))
    C_inv_tail = iv_div(one, c_tail)
    C_wp_tail = iv_div(one, iv_mul(gamma_t, sqrt_mu))
    C_wm_tail = C_wp_tail
    C_wp_glob = C_wp_tail
    C_wm_glob = C_wm_tail
    c_min_glob = c_tail

    r_eff_ceil = -((-W.R_eff[1]) >> P_BITS)
    n_max_sweep = r_eff_ceil * KN_INT + 2
    n_checked = 0
    for n in range(n_max_sweep + 1):
        m_lo = 1 if n == 0 else -KN_INT
        for m in range(m_lo, KN_INT + 1):
            k0, _ = compute_mode_k_mu_iv(m, n, W.R_eff)
            if k0[0] > K_N[1]:
                continue
            df, lp, lm, a0 = eval_mode_DF0(W, m, n)
            n_checked += 1
            idx, sg = tab.canon(m, n)
            if idx > 0 and sg == 1:
                df0_arr[idx], lp_arr[idx], lm_arr[idx], alpha0_arr[idx] = df, lp, lm, a0
            kn = iv_div(iv_int(n), W.R_eff)
            c_v = iv_div(df, iv_add(one, k0))
            if c_v[0] < c_min_glob[0]:
                c_min_glob = c_v
            wp_v = iv_add(iv_mul(iv_int(m), W.Bth_p), iv_mul(kn, W.Bz_p))
            ab_p = iv_div(iv_abs(wp_v), df)
            if ab_p[1] > C_wp_glob[1]:
                C_wp_glob = ab_p
            ab_m = iv_div(iv_abs(iv_mul(kn, W.Bz_m)), df)
            if ab_m[1] > C_wm_glob[1]:
                C_wm_glob = ab_m

    for i in range(1, tab.count):
        if df0_arr[i][1] == 0:
            df0_arr[i], lp_arr[i], lm_arr[i], alpha0_arr[i] = eval_mode_DF0(W, tab.m[i], tab.n[i])

    require(c_min_glob[0] > 0, "[NK-1] Global coercivity failed")
    print(
        f"  [NK-1] Global coercivity ({n_checked} modes <= {KN_INT} + tail, Wronskian PASS): "
        f"c_min >= {fmt_dn_fix(c_min_glob[0], 6)}  (C_inv_tail <= {fmt_up_fix(C_inv_tail[1], 2)})"
    )

    # [NK-2] Witness Metric Cache, Bochner Bounds, Continuum PDE Residuals & q_glob
    cache = witness_metric_cache_init(W)
    bp_glob = compute_bochner_bounds(True, W.is_shell_core, k_half, k_half, W.S)
    bm_glob = compute_bochner_bounds(False, W.is_shell_core, k_half, mu_half, W.S)
    mu_tail = iv_mul(K_N, half)
    mu_out = iv_mul(K_out, half)
    bp_tail = compute_bochner_bounds(True, W.is_shell_core, K_N, K_N, W.S)
    bm_tail = compute_bochner_bounds(False, W.is_shell_core, K_N, mu_tail, W.S)
    bp_out = compute_bochner_bounds(True, W.is_shell_core, K_out, K_out, W.S)
    bm_out = compute_bochner_bounds(False, W.is_shell_core, K_out, mu_out, W.S)

    wn_p = compute_witness_norms(W, True, None)
    wn_m = compute_witness_norms(W, False, None)
    wn_p_tail = compute_witness_norms(W, True, K_N[0])
    wn_m_tail = compute_witness_norms(W, False, K_N[0])

    rb_p, ri_p, ro_p, lh_p = eval_annulus_pde_residual_from_cache(W, cache, True, alpha0_arr)
    rb_m, ri_m, ro_m, lh_m = eval_annulus_pde_residual_from_cache(W, cache, False, alpha0_arr)
    q_glob_p = compute_q_glob(W, True, wn_p, bp_glob, lh_p)
    q_glob_m = compute_q_glob(W, False, wn_m, bm_glob, lh_m)
    require(q_glob_p * 10 < 9 * ONE and q_glob_m * 10 < 9 * ONE, "[NK-2] q_glob >= 9/10")

    dphi_p = up_div(
        up_mul(bp_glob.C_bf, rb_p) + up_mul(bp_glob.C_bF_int, ri_p) + up_mul(bp_glob.C_bF_opp, ro_p),
        ONE - q_glob_p,
    )
    dphi_m = up_div(
        up_mul(bm_glob.C_bf, rb_m) + up_mul(bm_glob.C_bF_int, ri_m) + up_mul(bm_glob.C_bF_opp, ro_m),
        ONE - q_glob_m,
    )
    delta_0, dp_tilde, dp_err = eval_surface_pressure_residual_from_cache(
        cache, W, dphi_p, dphi_m, bp_glob, bm_glob
    )
    print("  [NK-2] 3D Continuum PDE Residual (ZERO point sampling, ZERO floats!):")
    print(
        f"         q_glob=({fmt_up_fix(q_glob_p, 4)}, {fmt_up_fix(q_glob_m, 4)}), "
        f"||L0 h||=({fmt_up_sci(lh_p, 2)}, {fmt_up_sci(lh_m, 2)})"
    )
    print(
        f"         A_+ res=(bulk {fmt_up_sci(rb_p, 2)}, int {fmt_up_sci(ri_p, 2)}, "
        f"wall {fmt_up_sci(ro_p, 2)}) => ||dphi_+||_B0 <= {fmt_up_sci(dphi_p, 2)}"
    )
    print(
        f"         A_- res=(bulk {fmt_up_sci(rb_m, 2)}, int {fmt_up_sci(ri_m, 2)}, "
        f"core {fmt_up_sci(ro_m, 2)}) => ||dphi_-||_B0 <= {fmt_up_sci(dphi_m, 2)}"
    )
    print(f"         ==> Surface residual delta_0 = ||F(tilde_eta)||_{{1/2}} <= {fmt_up_sci(delta_0, 3)}")

    # [NK-3] Exhaustive 3-Tier Contraction Proof kappa_0 < 1 over Z^2 \ {(0,0)}
    main_modes: list[tuple[int, int]] = []
    for i in range(1, tab.count):
        if is_main_mode(tab, i) and (
            i in W.hp.ch or i in W.phip.ch or i in W.hm.ch or i in W.phim.ch
            or (cache.has_kap and tab.m[i] == 1 and tab.n[i] == 0)
        ):
            main_modes.append((tab.m[i], tab.n[i]))
    require(len(main_modes) > 0, "tier2 no active _main modes")

    kappa_tail = eval_analytic_contraction_bound(
        W, K_N, mu_tail, C_inv_tail, C_wp_tail, C_wm_tail,
        bp_tail, bm_tail, bp_out, bm_out, bp_glob, bm_glob,
        wn_p, wn_m, wn_p_tail, wn_m_tail,
        q_glob_p, q_glob_m, dphi_p, dphi_m, lh_p, lh_m, True,
    )

    pruned_sides = build_pruned_bulk_caches(W, cache)
    kappa_t2 = 0
    kappa_t3 = 0
    cnt_t2 = 0
    cnt_t3 = 0
    worst_t3 = (0, 0)

    for n in range(n_max_sweep + 1):
        m_lo = 1 if n == 0 else -KN_INT
        for m in range(m_lo, KN_INT + 1):
            k0, mu_m = compute_mode_k_mu_iv(m, n, W.R_eff)
            if k0[0] >= K_N[1]:
                continue
            idx, sg = tab.canon(m, n)
            if idx > 0 and sg == 1:
                df, a0 = df0_arr[idx], alpha0_arr[idx]
            else:
                df, _, _, a0 = eval_mode_DF0(W, m, n)
            kn = iv_div(iv_int(n), W.R_eff)
            om = iv_add(one, k0)
            wp = iv_add(iv_mul(iv_int(m), W.Bth_p), iv_mul(kn, W.Bz_p))
            wm = iv_mul(kn, W.Bz_m)
            cinv_j = iv_div(om, df)
            cwp_j = iv_div(iv_abs(wp), df)
            cwm_j = iv_div(iv_abs(wm), df)

            ko_iv: Optional[Iv] = None
            muo_iv: Optional[Iv] = None
            for mb, nb in main_modes:
                for sgn in (-1, 1):
                    bm, bn = m + sgn * mb, n + sgn * nb
                    if bm == 0 and bn == 0:
                        continue
                    bk, bmu = compute_mode_k_mu_iv(bm, bn, W.R_eff)
                    if ko_iv is None or bk[0] < ko_iv[0]:
                        ko_iv = bk
                    if muo_iv is None or bmu[0] < muo_iv[0]:
                        muo_iv = bmu
            require(ko_iv is not None and muo_iv is not None, "tier2 missing output mode")

            bp_j = compute_bochner_bounds(True, W.is_shell_core, k0, k0, W.S)
            bm_j = compute_bochner_bounds(False, W.is_shell_core, k0, mu_m, W.S)
            bp_jo = compute_bochner_bounds(True, W.is_shell_core, ko_iv, ko_iv, W.S)
            bm_jo = compute_bochner_bounds(False, W.is_shell_core, ko_iv, muo_iv, W.S)

            kj = eval_analytic_contraction_bound(
                W, k0, mu_m, cinv_j, cwp_j, cwm_j,
                bp_j, bm_j, bp_jo, bm_jo, bp_glob, bm_glob,
                wn_p, wn_m, wn_p, wn_m,
                q_glob_p, q_glob_m, dphi_p, dphi_m, lh_p, lh_m, False,
            )
            if kj * 10 <= 7 * ONE:
                cnt_t2 += 1
                if kj > kappa_t2:
                    kappa_t2 = kj
            else:
                kj3 = eval_tier3_mode_exact_all_orders(
                    W, cache, pruned_sides, m, n, df, a0, alpha0_arr,
                    bp_glob, bm_glob, q_glob_p, q_glob_m, dphi_p, dphi_m, dp_err,
                )
                cnt_t3 += 1
                if kj3 > kappa_t3:
                    kappa_t3 = kj3
                    worst_t3 = (m, n)

    kappa_0 = max(kappa_tail, kappa_t2, kappa_t3)
    print("  [NK-3] 3-Tier Exhaustive Contraction on Z^2\\{(0,0)} (ZERO magic numbers!):")
    print(f"         Tier 1 (infinite tail k0 >= {KN_INT}):           kappa_tail <= {fmt_up_fix(kappa_tail, 5)}")
    print(f"         Tier 2 ({cnt_t2} modes, per-mode Bochner):       kappa_t2   <= {fmt_up_fix(kappa_t2, 5)}")
    print(
        f"         Tier 3 ({cnt_t3} modes, exact all-orders BVP):   kappa_t3   <= {fmt_up_fix(kappa_t3, 5)}  "
        f"(worst ({worst_t3[0]},{worst_t3[1]}))"
    )
    print(f"         ==> GLOBAL LINEARIZED CONTRACTION kappa_0 <= {fmt_up_fix(kappa_0, 5)} < 1")
    require(kappa_0 < ONE, "[NK-3] kappa_0 >= 1")

    # [NK-4] Exact First-Principles Ball Contraction & Self-Map
    C_inv_glob = up_div(ONE, c_min_glob[0])
    r_guard = iv_frac(1, 100000)[1]
    bsp = BallSideIn(
        True, W.is_shell_core, W.S, W.kappa_tor, W.Bth_p, W.Bz_p, bp_glob, C_wp_glob[1],
        wn_p.h0, wn_p.hs0, wn_p.ht0, wn_p.hp0, wn_p.h0_f0, wn_p.hs0_f0, wn_p.ht0_f0, wn_p.hp0_f0,
        wn_p.hw_f, wn_p.hsw_f, wn_p.htw_f, wn_p.hpw_f,
        wn_p.h_ss_l2, wn_p.h_st_l2, wn_p.h_sp_l2, wn_p.h_tt_l2, wn_p.h_pp_l2, lh_p,
    )
    bsm = BallSideIn(
        False, W.is_shell_core, W.S, W.kappa_tor, (0, 0), W.Bz_m, bm_glob, C_wm_glob[1],
        wn_m.h0, wn_m.hs0, wn_m.ht0, wn_m.hp0, wn_m.h0_f0, wn_m.hs0_f0, wn_m.ht0_f0, wn_m.hp0_f0,
        wn_m.hw_f, wn_m.hsw_f, wn_m.htw_f, wn_m.hpw_f,
        wn_m.h_ss_l2, wn_m.h_st_l2, wn_m.h_sp_l2, wn_m.h_tt_l2, wn_m.h_pp_l2, lh_m,
    )
    L2, Ldp = compute_exact_ball_L2_and_dp_lip(bsp, bsm, C_inv_glob, r_guard)

    r_ball = up_div(2 * delta_0, ONE - kappa_0)
    r_32 = up_mul(C_inv_glob, r_ball)
    require_le_qstr(r_32, "1/100000", "[NK-4] r_32 <= 1e-5")

    L2_r = up_mul(L2, r_ball)
    K_lip = kappa_0 + L2_r
    T_self = delta_0 + up_mul(kappa_0 + div_up(L2_r, 2), r_ball)
    require(K_lip < ONE, "[NK-4] K_lip >= 1")
    require(T_self < r_ball, "[NK-4] T_self >= r_ball")
    tr_ratio = up_div(T_self, r_ball)

    # [NK-5] Certified Positive Pressure Jump & Genuine 3D Non-Symmetry
    dp_lo = dp_tilde[0] - (up_mul(Ldp, r_ball) + dp_err)
    require(dp_lo > 0, "[NK-5] dp_lo <= 0")

    check_specs = [
        (tab.canon(2, 1)[0], "(2,1) helicity-1"),
        (tab.canon(-3, 2)[0], "(-3,2) helicity-2"),
        (tab.canon(1, 0)[0], "(1,0) Shafranov"),
        (tab.canon(1, 1)[0], "(1,1) tor-helical"),
    ]
    n_mcheck = 4 if cache.has_kap else 2

    print("  [NK-4] Exact First-Principles Banach Closure on B_r(tilde_eta) (ZERO magic numbers!):")
    print(
        f"         L_2 <= {fmt_up_sci(L2, 4)},  L_dp <= {fmt_up_fix(Ldp, 2)},  "
        f"ball r_E = {fmt_up_sci(r_ball, 4)}  (r_32 <= {fmt_up_sci(r_32, 3)} <= 1e-5)"
    )
    print(
        f"         T_self = {fmt_up_sci(T_self, 4)} < r_E = {fmt_up_sci(r_ball, 4)}  "
        f"(ratio <= {fmt_up_fix(tr_ratio, 5)} < 1, PASS!)"
    )
    print(f"         K_lip  <= {fmt_up_fix(K_lip, 6)} < 1  (PASS!)")
    print("  [NK-5] Certified Physics & Genuine 3D Non-Symmetry:")
    print(f"         Pressure jump Delta_p^* >= {fmt_dn_fix(dp_lo, 8)} > 0  (PASS!)")
    for c in range(n_mcheck):
        idx_c, mname = check_specs[c]
        require(idx_c in W.eta.ch, f"missing required 3D mode {mname}")
        wE_c = dn_mul(tab.sqrt_omega[idx_c][0], df0_arr[idx_c][0])
        err_c = up_div(r_ball, wE_c)
        ab_lo = iv_abs(W.eta.ch[idx_c].c[0])[0]
        mag_lo = ab_lo - err_c
        require(mag_lo > 0, f"certified 3D mode {mname} could vanish")
        print(
            f"         |eta^*_dyad {mname}| >= {fmt_dn_sci(mag_lo, 6)} > 0  "
            f"(tilde>={fmt_dn_sci(ab_lo, 6)}, wE>={fmt_dn_fix(wE_c, 6)}, err<={fmt_up_sci(err_c, 3)}, PASS!)"
        )

    # [NK-6] Exact Rational Cross-Track Gates matching lean4/StellaratorProof/ExactWitness.lean
    gates_checked = 0
    if gate is not None:
        require_le_qstr(delta_0, gate.delta0_q, "delta0")
        gates_checked += 1
        require_le_qstr(kappa_0, gate.kappa0_q, "kappa0")
        gates_checked += 1
        require_le_qstr(L2, gate.L2_q, "L2")
        gates_checked += 1

        r_lean_hi = iv_from_fraction(Fraction(gate.r_ball_q))[1]
        r32_lean = up_mul(C_inv_glob, r_lean_hi)
        require_le_qstr(r32_lean, "1/100000", "r32_lean <= 1/100000")
        gates_checked += 1

        dp_lean = dp_tilde[0] - (up_mul(Ldp, r_lean_hi) + dp_err)
        require_ge_qstr(dp_lean, gate.dp_lo_q, "dp_lo(r_lean)")
        gates_checked += 1

        mode_gates = [
            (gate.eta21_q, gate.wE21_q),
            (gate.eta32_q, gate.wE32_q),
            (gate.eta10_q, gate.wE10_q),
            (gate.eta11_q, gate.wE11_q),
        ]
        for c in range(n_mcheck):
            eta_q, wE_q = mode_gates[c]
            require(eta_q is not None and wE_q is not None, "missing mode gate string")
            idx_c, mname = check_specs[c]
            wE_c = dn_mul(tab.sqrt_omega[idx_c][0], df0_arr[idx_c][0])
            ab_lo = iv_abs(W.eta.ch[idx_c].c[0])[0]
            require_ge_qstr(ab_lo, eta_q, f"eta_{mname}")
            gates_checked += 1
            require_ge_qstr(wE_c, wE_q, f"wE_{mname}")
            gates_checked += 1

        print(f"  [NK-6] Lean 4 Cross-Track Exact Rational Gates: ALL {gates_checked} GATES PASSED!")

    elapsed_ms = (time.monotonic_ns() - t0_ns) // 1_000_000
    print(
        f"  ==> THEOREM CERTIFIED IN 256-BIT FLOAT-FREE DYADIC PYTHON! "
        f"(elapsed {elapsed_ms // 1000}.{(elapsed_ms % 1000) // 10:02d}s)\n"
    )
    return gates_checked


G1A = LeanGate(
    "34/10000000000000", "6804/10000", "5200000/1", "2/100000000000", "124999/1000000",
    "9594/100000000", "4119/1000", "1744/100000000", "2263/1000",
)
G1B = LeanGate(
    "57/1000000000000", "9123/10000", "10100000/1", "75/100000000000", "124998/1000000",
    "19189/100000000", "4119/1000", "3488/100000000", "2263/1000",
)
G2 = LeanGate(
    "31/1000000000000", "9380/10000", "9800000/1", "70/100000000000", "124998/1000000",
    "9349/100000000", "4227/1000", "1689/100000000", "2336/1000",
    "21362/100000000", "235/1000", "131/10000000000", "5669/1000",
)


def run_selftest() -> None:
    here = pathlib.Path(__file__).resolve()
    ed = here.parent
    all_files = [
        ed / "dyadic_iv_elem.py",
        ed / "dyadic_ode_cheb.py",
        ed / "dyadic_sf_field.py",
        ed / "dyadic_witness_cache.py",
        ed / "dyadic_tiers12.py",
        ed / "dyadic_tier3.py",
        ed / "dyadic_ball_l2.py",
        here,
    ]
    audit_ast_zero_float_and_assert(all_files)
    for p in all_files:
        nlines = len(p.read_text(encoding="utf-8").splitlines())
        require(nlines < 800, f"{p.name} exceeds 800 lines ({nlines})")
    dyadic_iv_elem.run_selftest()
    dyadic_ode_cheb.run_selftest()
    dyadic_sf_field.run_selftest()
    print("cert_3d_stellarator_full_dyadic.py SELFTEST PASS (all 8 modules < 800 lines, zero float, zero assert)")


def main() -> None:
    here = pathlib.Path(__file__).resolve()
    root = here.parent.parent
    if "--selftest" in sys.argv:
        run_selftest()
        return
    if "--witness1a" in sys.argv:
        run_selftest()
        g = certify_witness(
            "THEOREM 1a: Solid-Core Straight 3D Two-Helicity Stellarator (eps=1/10000)",
            "scratch/witness_straight_1e4.txt",
            G1A,
        )
        require(g == 9, f"expected 9 gates on Theorem 1a, got {g}")
        return
    if len(sys.argv) >= 2:
        lbl = sys.argv[2] if len(sys.argv) >= 3 else sys.argv[1]
        certify_witness(lbl, sys.argv[1], None)
        return

    audit_ast_zero_float_and_assert([
        here.parent / "dyadic_iv_elem.py",
        here.parent / "dyadic_ode_cheb.py",
        here.parent / "dyadic_sf_field.py",
        here.parent / "dyadic_witness_cache.py",
        here.parent / "dyadic_tiers12.py",
        here.parent / "dyadic_tier3.py",
        here.parent / "dyadic_ball_l2.py",
        here,
    ])
    tot_gates = 0
    tot_gates += certify_witness(
        "THEOREM 1a: Solid-Core Straight 3D Two-Helicity Stellarator (eps=1/10000, phys 2e-4 = 20,000,000x Stage 1)",
        "scratch/witness_straight_1e4.txt",
        G1A,
    )
    tot_gates += certify_witness(
        "THEOREM 1b: Solid-Core Straight 3D Two-Helicity Stellarator (eps=1/5000, phys 4e-4 = 40,000,000x Stage 1!)",
        "scratch/witness_straight_2e4.txt",
        G1B,
    )
    tot_gates += certify_witness(
        "THEOREM 2: Curved 3D Toroidal Shell Stellarator in Euclidean R^3 (kappa=1/10000, eps=1/10000)",
        "scratch/witness_curved_1e4.txt",
        G2,
    )
    require(tot_gates == 31, f"expected 31 exact rational Lean 4 gates, checked {tot_gates}")
    print(f"ALL 3 FULL-AMPLITUDE THEOREMS + ALL {tot_gates} EXACT RATIONAL LEAN 4 GATES CROSS-CERTIFIED (ZERO C/MPFR/FLOAT)!")


if __name__ == "__main__":
    main()
