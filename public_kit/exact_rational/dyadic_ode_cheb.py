#!/usr/bin/env python3
"""
dyadic_ode_cheb.py — Outward-Rounded 256/384-Bit Modified-Bessel, Picard-Taylor Wronskian ODE,
Bochner Constants, 1D Chebyshev-Wiener Banach Algebra, and Float-Free 1D BVP Certifier.
"""

from dataclasses import dataclass
from fractions import Fraction
import math
import pathlib
import sys
from typing import Optional

from dyadic_iv_elem import (
    HALF, LN2_IV, ONE, ONE_HI, P_BITS, P_HI, SHIFT_HI, SQRT2_IV, Iv,
    audit_ast_zero_float_and_assert, div_up, hi_to_std, iv_add, iv_check, iv_div,
    iv_exp, iv_frac, iv_from_fraction, iv_int, iv_log, iv_mag_up, iv_mul, iv_neg,
    iv_pow_ui, iv_require_intersects, iv_sqr, iv_sqrt, iv_sub, require, std_to_hi,
    up_div, up_mul, up_sqrt,
)

CHEB_D: int = 16
CHEB_N: int = CHEB_D + 1


def eval_bessel_I_and_deriv(m: int, x_std: Iv) -> tuple[Iv, Iv]:
    m = abs(m)
    iv_check(x_std, "bessel I x")
    require(x_std[0] > 0, "bessel I x <= 0")
    x = std_to_hi(x_std)
    hx = (x[0] >> 1, -((-x[1]) >> 1))
    hx2 = iv_sqr(hx, P_HI)
    one_h = (ONE_HI, ONE_HI)

    term = iv_pow_ui(hx, m, P_HI)
    mfac = math.factorial(m)
    term = (term[0] // mfac, -((-term[1]) // mfac))

    acc = (0, 0)
    acc_p = (0, 0)
    J = 64
    for j in range(J):
        acc = iv_add(acc, term)
        c = m + 2 * j
        acc_p = (acc_p[0] + c * term[0], acc_p[1] + c * term[1])
        den_int = (j + 1) * (m + j + 1)
        term = iv_mul(term, hx2, P_HI)
        term = (term[0] // den_int, -((-term[1]) // den_int))

    den_J = (J + 1) * (m + J + 1)
    ratio = (hx2[0] // den_J, -((-hx2[1]) // den_J))
    require(ratio[1] < ONE_HI, "Bessel I tail ratio >= 1")
    den = iv_sub(one_h, ratio)
    tail = iv_div(term, den, P_HI)
    Im_hi = (acc[0], acc[1] + tail[1])

    d2 = iv_sqr(den, P_HI)
    cJ = (m + 2 * J) * ONE_HI
    t1 = iv_div((cJ, cJ), den, P_HI)
    t2 = iv_div((2 * ratio[0], 2 * ratio[1]), d2, P_HI)
    tail_p = iv_mul(term, iv_add(t1, t2), P_HI)
    Imp_hi = iv_div((acc_p[0], acc_p[1] + tail_p[1]), x, P_HI)
    return (hi_to_std(Im_hi), hi_to_std(Imp_hi))


def _ode_taylor_picard_step_hi(y0: Iv, yp0: Iv, m: int, A: Iv, dir_sgn: int, h: Iv) -> tuple[Iv, Iv]:
    P = 16
    m2_h = (m * m) << P_HI
    Vc = [(0, 0)] * (P + 1)
    Vc[0] = (m2_h + A[0], m2_h + A[1])
    cur = A
    twodir = (2 * dir_sgn) << P_HI
    for k in range(1, P + 1):
        cur = iv_mul(cur, (twodir, twodir), P_HI)
        cur = (cur[0] // k, -((-cur[1]) // k))
        Vc[k] = cur

    c = [(0, 0)] * (P + 1)
    c[0] = y0
    c[1] = yp0
    for k in range(P - 1):
        s = (0, 0)
        for j in range(k + 1):
            s = iv_add(s, iv_mul(Vc[j], c[k - j], P_HI))
        denom = (k + 1) * (k + 2)
        c[k + 2] = (s[0] // denom, -((-s[1]) // denom))

    hpow = [(ONE_HI, ONE_HI)] * (P + 2)
    for k in range(1, P + 2):
        hpow[k] = iv_mul(hpow[k - 1], h, P_HI)

    yh = (0, 0)
    yph = (0, 0)
    for k in range(P + 1):
        yh = iv_add(yh, iv_mul(c[k], hpow[k], P_HI))
        if k >= 1:
            kc = (k * c[k][0], k * c[k][1])
            yph = iv_add(yph, iv_mul(kc, hpow[k - 1], P_HI))

    if dir_sgn > 0:
        e2h = iv_exp((2 * h[0], 2 * h[1]), P_HI)
        A_max = iv_mul(A, e2h, P_HI)
    else:
        A_max = A
    V_max_hi = m2_h + A_max[1]

    twoh_p1 = iv_pow_ui((2 * h[0], 2 * h[1]), P + 1, P_HI)
    vt_hi = -((-twoh_p1[1]) // math.factorial(P + 1))
    V_tail_hi = -((-(vt_hi * A_max[1])) >> P_HI)

    Y_abs_hi = 0
    for k in range(P + 1):
        Y_abs_hi += -((-(iv_mag_up(c[k]) * hpow[k][1])) >> P_HI)

    R_hi = -((-(V_tail_hi * Y_abs_hi)) >> P_HI)
    for r in range(P - 1, 2 * P + 1):
        sr = (0, 0)
        for j in range(max(0, r - P), min(P, r) + 1):
            sr = iv_add(sr, iv_mul(Vc[j], c[r - j], P_HI))
        hp_r = iv_pow_ui(h, r, P_HI)[1]
        R_hi += -((-(iv_mag_up(sr) * hp_r)) >> P_HI)

    h2_hi = hpow[2][1]
    q_pic_hi = -((-(V_max_hi * h2_hi)) >> (P_HI + 1))
    require(q_pic_hi < ONE_HI, "Picard step q >= 1")
    denom_lo = ONE_HI - q_pic_hi
    num_eps = -((-(h2_hi * R_hi)) >> (P_HI + 1))
    eps_y = -((-(num_eps << P_HI)) // denom_lo)
    v_eps = R_hi + (-((-(V_max_hi * eps_y)) >> P_HI))
    eps_yp = -((-(h[1] * v_eps)) >> P_HI)
    return ((yh[0] - eps_y, yh[1] + eps_y), (yph[0] - eps_yp, yph[1] + eps_yp))


def eval_shell_ode(is_outer: bool, m: int, kn_std: Iv, r_a_std: Iv, r_b_std: Iv) -> tuple[Iv, Iv]:
    m = abs(m)
    S = std_to_hi(iv_log(iv_div(r_b_std, r_a_std)))
    N_STEPS = 24
    h = (S[0] // N_STEPS, -((-S[1]) // N_STEPS))
    kn2 = iv_sqr(std_to_hi(kn_std), P_HI)
    s_start = (0, 0) if is_outer else iv_neg(S)

    v: Iv = (ONE_HI, ONE_HI)
    vp: Iv = (0, 0)
    for st in range(N_STEPS):
        s_cur = (s_start[0] + st * h[0], s_start[1] + st * h[1])
        A = iv_mul(kn2, iv_exp((2 * s_cur[0], 2 * s_cur[1]), P_HI), P_HI)
        v, vp = _ode_taylor_picard_step_hi(v, vp, m, A, +1, h)

    u: Iv = (ONE_HI, ONE_HI)
    up: Iv = (0, 0)
    for st in range(N_STEPS):
        rem_st = N_STEPS - st
        s_cur = (s_start[0] + rem_st * h[0], s_start[1] + rem_st * h[1])
        A = iv_mul(kn2, iv_exp((2 * s_cur[0], 2 * s_cur[1]), P_HI), P_HI)
        u, up = _ode_taylor_picard_step_hi(u, up, m, A, -1, h)

    iv_require_intersects(up, vp, "Wronskian conservation FAILED")
    if is_outer:
        lam_hi = iv_div(iv_div(up, u, P_HI), std_to_hi(r_a_std), P_HI)
    else:
        lam_hi = iv_div(iv_div(vp, v, P_HI), std_to_hi(r_b_std), P_HI)
    return (hi_to_std(lam_hi), hi_to_std(vp))


@dataclass
class BochnerBounds:
    C_bf: int
    C_bF_int: int
    C_bF_opp: int
    C_tr0_us: int
    C_tr0_ut: int
    C_tr0_up: int
    C_us_inf_0: int
    C_ut_inf_0: int


def compute_bochner_bounds(is_outer: bool, is_shell_core: bool, k0_iv: Iv, mu_iv: Iv, S: Iv) -> BochnerBounds:
    one = iv_int(1)
    two = iv_int(2)
    four = iv_int(4)
    eight = iv_int(8)
    sqrt2 = SQRT2_IV
    inv_sqrt2 = iv_div(one, sqrt2)
    om = iv_add(one, k0_iv)
    om_over_k0 = iv_div(om, k0_iv)

    def _iv_coth_pos(z: Iv) -> Iv:
        e2z = iv_exp((2 * z[0], 2 * z[1]))
        return iv_div(iv_add(e2z, one), iv_sub(e2z, one))

    coth_kS = _iv_coth_pos(iv_mul(k0_iv, S))
    coth_mS = _iv_coth_pos(iv_mul(mu_iv, S))

    mu2 = iv_sqr(mu_iv)
    cbf2 = iv_mul(two, iv_add(one, iv_div(two, mu2)))
    if mu_iv[0] > sqrt2[1]:
        cboch = iv_sub(one, iv_div(sqrt2, mu_iv))
        cbf1 = iv_div(one, cboch)
        if cbf1[1] < cbf2[1]:
            cbf2 = cbf1
    C_bf = up_sqrt(cbf2[1])

    if is_outer:
        t1 = iv_mul(iv_add(two, iv_div(four, iv_mul(k0_iv, om))), coth_kS)
        t2 = iv_div(iv_mul(two, iv_sqr(coth_kS)), om)
        rhs_sq = iv_add(t1, t2)
        if mu_iv[0] > sqrt2[1]:
            cboch = iv_sub(one, iv_div(sqrt2, mu_iv))
            r1 = iv_div(iv_mul(two, coth_kS), cboch)
            if r1[1] < rhs_sq[1]:
                rhs_sq = r1
        C_bF_int = up_sqrt(rhs_sq[1])
        C_bF_opp = up_sqrt(iv_mul(eight, coth_kS)[1])

        t1_us = iv_add(inv_sqrt2, iv_div(one, iv_mul(two, iv_mul(S, k0_iv))))
        C_tr0_us = up_sqrt(iv_mul(om_over_k0, t1_us)[1])
        C_us_inf_0 = up_sqrt(iv_div(t1_us, k0_iv)[1])

        t1_ut = iv_add(inv_sqrt2, iv_div(one, iv_mul(S, k0_iv)))
        C_tr0_ut = up_sqrt(iv_mul(om_over_k0, t1_ut)[1])
        C_tr0_up = C_tr0_ut
    else:
        if not is_shell_core:
            tmp = iv_add(iv_sqrt(iv_add(iv_sqr(k0_iv), one)), one)
            rhs_sq = iv_div(iv_mul(two, tmp), om)
        else:
            rhs_sq = iv_mul(four, coth_mS)
            coth_h = _iv_coth_pos(iv_mul(iv_div(k0_iv, sqrt2), iv_div(S, two)))
            r_alt = iv_mul(iv_mul(two, sqrt2), coth_h)
            if r_alt[1] < rhs_sq[1]:
                rhs_sq = r_alt
        C_bF_int = up_sqrt(rhs_sq[1])

        t1 = iv_mul(iv_add(four, iv_div(eight, iv_mul(k0_iv, om))), coth_mS)
        t2 = iv_div(iv_mul(two, iv_sqr(coth_mS)), om)
        rhs_opp = iv_add(t1, t2)
        if mu_iv[0] > sqrt2[1]:
            cboch = iv_sub(one, iv_div(sqrt2, mu_iv))
            r1 = iv_div(iv_mul(four, coth_mS), cboch)
            if r1[1] < rhs_opp[1]:
                rhs_opp = r1
        C_bF_opp = up_sqrt(rhs_opp[1])

        f43 = iv_frac(4, 3)
        f247 = iv_frac(24, 7)
        f87 = iv_frac(8, 7)
        C_tr0_us = up_sqrt(iv_mul(om_over_k0, iv_add(iv_mul(f43, inv_sqrt2), iv_div(f43, k0_iv)))[1])
        C_tr0_up = up_sqrt(iv_mul(om_over_k0, iv_add(iv_div(f247, mu_iv), iv_mul(f87, inv_sqrt2)))[1])
        C_tr0_ut = C_tr0_up
        C_us_inf_0 = up_sqrt(iv_div(iv_add(inv_sqrt2, iv_div(one, iv_mul(two, iv_mul(S, mu_iv)))), mu_iv)[1])

    mu_m1 = mu_iv if mu_iv[0] >= ONE else one
    C_ut_inf_0 = up_sqrt(iv_div(iv_add(inv_sqrt2, iv_div(one, iv_mul(S, mu_m1))), mu_m1)[1])

    return BochnerBounds(
        C_bf=C_bf, C_bF_int=C_bF_int, C_bF_opp=C_bF_opp,
        C_tr0_us=C_tr0_us, C_tr0_ut=C_tr0_ut, C_tr0_up=C_tr0_up,
        C_us_inf_0=C_us_inf_0, C_ut_inf_0=C_ut_inf_0,
    )


class ChebIv:
    __slots__ = ("c", "tail")

    def __init__(self, c: Optional[list[Iv]] = None, tail: int = 0) -> None:
        self.c: list[Iv] = c if c is not None else [(0, 0)] * CHEB_N
        self.tail: int = tail

    def copy(self) -> "ChebIv":
        return ChebIv(list(self.c), self.tail)


def cheb_const(val: Iv) -> ChebIv:
    c = [(0, 0)] * CHEB_N
    c[0] = val
    return ChebIv(c, 0)


def cheb_wiener_norm(f: ChebIv) -> int:
    acc = f.tail
    for cp in f.c:
        acc += iv_mag_up(cp)
    return acc


def cheb_eval_left(f: ChebIv) -> Iv:
    lo = 0
    hi = 0
    for p, (clo, chi) in enumerate(f.c):
        if p & 1:
            lo -= chi
            hi -= clo
        else:
            lo += clo
            hi += chi
    return (lo - f.tail, hi + f.tail)


def cheb_eval_right(f: ChebIv) -> Iv:
    lo = 0
    hi = 0
    for clo, chi in f.c:
        lo += clo
        hi += chi
    return (lo - f.tail, hi + f.tail)


def cheb_add(a: ChebIv, b: ChebIv) -> ChebIv:
    return ChebIv([(a.c[p][0] + b.c[p][0], a.c[p][1] + b.c[p][1]) for p in range(CHEB_N)], a.tail + b.tail)


def cheb_sub(a: ChebIv, b: ChebIv) -> ChebIv:
    return ChebIv([(a.c[p][0] - b.c[p][1], a.c[p][1] - b.c[p][0]) for p in range(CHEB_N)], a.tail + b.tail)


def cheb_scale(a: ChebIv, s: Iv) -> ChebIv:
    smag = iv_mag_up(s)
    return ChebIv([iv_mul(cp, s) for cp in a.c], up_mul(a.tail, smag))


def cheb_mul(a: ChebIv, b: ChebIv) -> ChebIv:
    out_lo = [0] * CHEB_N
    out_hi = [0] * CHEB_N
    tail_acc = 0
    ac = a.c
    bc = b.c
    for p in range(CHEB_N):
        alo, ahi = ac[p]
        if alo == 0 and ahi == 0:
            continue
        for q in range(CHEB_N):
            blo, bhi = bc[q]
            if blo == 0 and bhi == 0:
                continue
            p1 = alo * blo
            p2 = alo * bhi
            p3 = ahi * blo
            p4 = ahi * bhi
            hlo = min(p1, p2, p3, p4) >> (P_BITS + 1)
            hhi = -((-max(p1, p2, p3, p4)) >> (P_BITS + 1))
            d = p - q if p >= q else q - p
            out_lo[d] += hlo
            out_hi[d] += hhi
            s = p + q
            if s <= CHEB_D:
                out_lo[s] += hlo
                out_hi[s] += hhi
            else:
                al = -hlo if hlo < 0 else hlo
                ah = -hhi if hhi < 0 else hhi
                tail_acc += al if al >= ah else ah

    if a.tail != 0 or b.tail != 0:
        na = sum(iv_mag_up(cp) for cp in ac)
        nb = sum(iv_mag_up(cp) for cp in bc)
        tail_acc += up_mul(a.tail, nb) + up_mul(b.tail, na) + up_mul(a.tail, b.tail)

    return ChebIv([(out_lo[p], out_hi[p]) for p in range(CHEB_N)], tail_acc)


def cheb_deriv_s(f: ChebIv, S: Iv) -> ChebIv:
    require(f.tail == 0, "cheb_deriv_s called on non-zero tail")
    out = [(0, 0)] * CHEB_N
    out[CHEB_D - 1] = (2 * CHEB_D * f.c[CHEB_D][0], 2 * CHEB_D * f.c[CHEB_D][1])
    for p in range(CHEB_D - 1, 0, -1):
        term = (2 * p * f.c[p][0], 2 * p * f.c[p][1])
        out[p - 1] = (out[p + 1][0] + term[0], out[p + 1][1] + term[1]) if p + 1 <= CHEB_D else term
    out[0] = (out[0][0] >> 1, -((-out[0][1]) >> 1))
    res = cheb_scale(ChebIv(out, 0), iv_div(iv_int(2), S))
    res.tail = 0
    return res


def _build_cheb_gram_table() -> list[list[Iv]]:
    tab = [[(0, 0)] * CHEB_N for _ in range(CHEB_N)]
    for p in range(CHEB_N):
        for q in range(CHEB_N):
            if ((p + q) & 1) != 0:
                continue
            sp = p + q
            dp = abs(p - q)
            q1 = Fraction(1, 1) if sp == 0 else Fraction(-1, sp * sp - 1)
            q2 = Fraction(1, 1) if dp == 0 else Fraction(-1, dp * dp - 1)
            tab[p][q] = iv_from_fraction(q1 + q2)
    return tab


_GRAM_TAB: list[list[Iv]] = _build_cheb_gram_table()


def cheb_l2_norm_upper(f: ChebIv, S: Iv) -> int:
    q_hi = 0
    fc = f.c
    for p in range(CHEB_N):
        if fc[p][0] == 0 and fc[p][1] == 0:
            continue
        for q in range(CHEB_N):
            if ((p + q) & 1) != 0 or (fc[q][0] == 0 and fc[q][1] == 0):
                continue
            q_hi += iv_mul(iv_mul(fc[p], fc[q]), _GRAM_TAB[p][q])[1]
    half_S_hi = -((-S[1]) >> 1)
    quad_hi = up_mul(q_hi, half_S_hi) if q_hi > 0 else 0
    poly_l2 = up_sqrt(quad_hi) if quad_hi > 0 else 0
    return poly_l2 + up_mul(up_sqrt(S[1]), f.tail)


def cheb_restrict_half(f: ChebIv, right_half: bool) -> ChebIv:
    x = ChebIv()
    x.c[0] = iv_frac(1 if right_half else -1, 2)
    x.c[1] = iv_frac(1, 2)
    two_x = cheb_scale(x, iv_int(2))
    Tprev = cheb_const(iv_int(1))
    Tcur = x.copy()
    acc = cheb_add(cheb_scale(Tprev, f.c[0]), cheb_scale(Tcur, f.c[1]))
    for p in range(2, CHEB_N):
        Tnext = cheb_sub(cheb_mul(two_x, Tcur), Tprev)
        acc = cheb_add(acc, cheb_scale(Tnext, f.c[p]))
        Tprev, Tcur = Tcur, Tnext
    acc.tail += f.tail
    return acc


def cheb_exp_affine(alpha: Iv, beta: Iv) -> ChebIv:
    e_alpha = iv_exp(alpha)
    bt = ChebIv()
    bt.c[1] = beta
    pow_bt = cheb_const(iv_int(1))
    acc = cheb_const(iv_int(1))
    M = 20
    for k in range(1, M + 1):
        pow_bt = cheb_scale(cheb_mul(pow_bt, bt), iv_frac(1, k))
        acc = cheb_add(acc, pow_bt)
    babs = iv_mag_up(beta)
    ratio = div_up(babs, M + 2)
    require(ratio < ONE, "cheb_exp_affine beta too large")
    fac = ONE
    for k in range(1, M + 2):
        fac = div_up(up_mul(fac, babs), k)
    acc.tail += up_div(fac, ONE - ratio)
    return cheb_scale(acc, e_alpha)


def enforce_cheb_endpoints(f: ChebIv, val_l: Iv, val_r: Iv) -> None:
    cur_l = cheb_eval_left(f)
    cur_r = cheb_eval_right(f)
    dl = iv_sub(val_l, cur_l)
    dr = iv_sub(val_r, cur_r)
    half_iv = (HALF, HALF)
    f.c[0] = iv_add(f.c[0], iv_mul(iv_add(dr, dl), half_iv))
    f.c[1] = iv_add(f.c[1], iv_mul(iv_sub(dr, dl), half_iv))


def _compute_lobatto_nodes_g100() -> list[int]:
    G = 100
    ONE_G = 1 << G

    def _atan_inv(q: int) -> int:
        q2 = q * q
        num = ONE_G // q
        s = 0
        k = 0
        while num > 0:
            term = num // (2 * k + 1)
            s = s + term if (k & 1) == 0 else s - term
            num //= q2
            k += 1
        return s

    pi_g = 16 * _atan_inv(5) - 4 * _atan_inv(239)
    nodes = []
    for j in range(CHEB_N):
        th = (pi_g * j) // CHEB_D
        th2 = (th * th) >> G
        c = ONE_G
        term = ONE_G
        for k in range(1, 18):
            term = ((term * th2) >> G) // ((2 * k - 1) * (2 * k))
            c = c - term if (k & 1) == 1 else c + term
        nodes.append(-c)
    nodes[0] = -ONE_G
    nodes[CHEB_D] = ONE_G
    nodes[CHEB_D // 2] = 0
    return nodes


_LOBATTO_G100: list[int] = _compute_lobatto_nodes_g100()


def _exp_g100(x_g: int) -> int:
    G = 100
    ONE_G = 1 << G
    ln2_g = LN2_IV[0] >> (P_BITS - G)
    k = (2 * x_g + ln2_g) // (2 * ln2_g)
    r = x_g - k * ln2_g
    acc = ONE_G
    term = ONE_G
    for j in range(1, 28):
        term = ((term * r) >> G) // j
        acc += term
    return (acc << k) if k >= 0 else (acc >> (-k))


def _untrusted_gauss_solve_g100(A: list[list[int]], b: list[int]) -> list[int]:
    G = 100
    n = len(b)
    for i in range(n):
        piv = i
        mx = abs(A[i][i])
        for r in range(i + 1, n):
            v = abs(A[r][i])
            if v > mx:
                mx = v
                piv = r
        require(mx > (1 << 40), "untrusted_gauss_solve_g100 singular matrix")
        if piv != i:
            A[i], A[piv] = A[piv], A[i]
            b[i], b[piv] = b[piv], b[i]
        diag = A[i][i]
        for r in range(i + 1, n):
            fac = (A[r][i] << G) // diag
            for c in range(i + 1, n):
                A[r][c] -= (fac * A[i][c]) >> G
            b[r] -= (fac * b[i]) >> G
    x = [0] * n
    for i in range(n - 1, -1, -1):
        s = b[i]
        for c in range(i + 1, n):
            s -= (A[i][c] * x[c]) >> G
        x[i] = (s << G) // A[i][i]
    return x


def solve_1d_ode_cheb_certified(
    is_outer: bool, bc_type: int, m: int, kn: Iv, alpha0: Iv,
    f_rhs: Optional[ChebIv], Fa: Iv, Fb: Iv, e2s_ch: ChebIv, S: Iv, boch: BochnerBounds,
) -> tuple[ChebIv, int]:
    G = 100
    ONE_G = 1 << G
    SHIFT_G = P_BITS - G

    S_g = ((S[0] + S[1]) >> 1) >> SHIFT_G
    sa_g = 0 if is_outer else -S_g
    kn_g = ((kn[0] + kn[1]) >> 1) >> SHIFT_G
    kn2_g = (kn_g * kn_g) >> G
    a0_g = ((alpha0[0] + alpha0[1]) >> 1) >> SHIFT_G
    scale_g = (2 << (2 * G)) // S_g
    scale2_g = (scale_g * scale_g) >> G

    T = [[0] * CHEB_N for _ in range(CHEB_N)]
    dT = [[0] * CHEB_N for _ in range(CHEB_N)]
    d2T = [[0] * CHEB_N for _ in range(CHEB_N)]
    s_node = [0] * CHEB_N
    for j in range(CHEB_N):
        t = _LOBATTO_G100[j]
        s_node[j] = sa_g + ((S_g * (ONE_G + t)) >> (G + 1))
        T[j][0] = ONE_G
        T[j][1] = t
        dT[j][1] = ONE_G
        for p in range(2, CHEB_N):
            T[j][p] = ((2 * t * T[j][p - 1]) >> G) - T[j][p - 2]
            dT[j][p] = 2 * T[j][p - 1] + ((2 * t * dT[j][p - 1]) >> G) - dT[j][p - 2]
            d2T[j][p] = 4 * dT[j][p - 1] + ((2 * t * d2T[j][p - 1]) >> G) - d2T[j][p - 2]

    A = [[0] * CHEB_N for _ in range(CHEB_N)]
    rhs = [0] * CHEB_N
    m2_g = (m * m) << G
    for j in range(1, CHEB_D):
        V_g = m2_g + ((kn2_g * _exp_g100(2 * s_node[j])) >> G)
        fj = 0
        if f_rhs is not None:
            for p in range(CHEB_N):
                cp_g = ((f_rhs.c[p][0] + f_rhs.c[p][1]) >> 1) >> SHIFT_G
                fj += (cp_g * T[j][p]) >> G
        rhs[j] = fj
        for p in range(CHEB_N):
            A[j][p] = ((scale2_g * d2T[j][p]) >> G) - ((V_g * T[j][p]) >> G)

    rhs[0] = ((Fa[0] + Fa[1]) >> 1) >> SHIFT_G
    rhs[CHEB_D] = ((Fb[0] + Fb[1]) >> 1) >> SHIFT_G
    for p in range(CHEB_N):
        if bc_type == 0:
            A[0][p] = T[0][p]
            A[CHEB_D][p] = T[CHEB_D][p]
        else:
            A[0][p] = ((scale_g * dT[0][p]) >> G) - ((a0_g * T[0][p]) >> G)
            A[CHEB_D][p] = (scale_g * dT[CHEB_D][p]) >> G

    coeffs_g = _untrusted_gauss_solve_g100(A, rhs)
    u_poly = ChebIv([(cg << SHIFT_G, cg << SHIFT_G) for cg in coeffs_g], 0)
    if bc_type == 0:
        enforce_cheb_endpoints(u_poly, Fa, Fb)

    du = cheb_deriv_s(u_poly, S)
    d2u = cheb_deriv_s(du, S)
    kn2 = iv_sqr(kn)
    m2 = iv_int(m * m)
    V_ch = cheb_scale(e2s_ch, kn2)
    V_ch.c[0] = iv_add(V_ch.c[0], m2)
    res = cheb_sub(d2u, cheb_mul(V_ch, u_poly))
    if f_rhs is not None:
        res = cheb_sub(res, f_rhs)
    r_l2 = cheb_l2_norm_upper(res, S)

    ul = cheb_eval_left(u_poly)
    ur = cheb_eval_right(u_poly)
    dul = cheb_eval_left(du)
    dur = cheb_eval_right(du)
    if bc_type == 0:
        ra_abs = iv_mag_up(iv_sub(ul, Fa))
        rb_abs = iv_mag_up(iv_sub(ur, Fb))
    else:
        ra_abs = iv_mag_up(iv_sub(iv_sub(dul, iv_mul(alpha0, ul)), Fa))
        rb_abs = iv_mag_up(iv_sub(dur, Fb))

    sqrt_om = up_sqrt(iv_add(iv_int(1), iv_sqrt(iv_add(m2, kn2)))[1])
    if bc_type == 1:
        err_acc = up_mul(boch.C_bf, r_l2)
        if is_outer:
            err_acc += up_mul(up_mul(boch.C_bF_int, ra_abs), sqrt_om)
            err_acc += up_mul(up_mul(boch.C_bF_opp, rb_abs), sqrt_om)
        else:
            err_acc += up_mul(up_mul(boch.C_bF_opp, ra_abs), sqrt_om)
            err_acc += up_mul(up_mul(boch.C_bF_int, rb_abs), sqrt_om)
    else:
        V_max = (4 if is_outer else 1) * kn2[1] + m2[1]
        c_bdry = up_mul(up_mul(boch.C_bf + ONE, V_max), up_sqrt(S[1])) + up_sqrt(up_div(2 * V_max, S[0]))
        err_acc = up_mul(boch.C_bf, r_l2) + up_mul(c_bdry, ra_abs + rb_abs)
    return (u_poly, err_acc)


def run_selftest() -> None:
    audit_ast_zero_float_and_assert([pathlib.Path(__file__)])
    x = iv_frac(3, 4)
    i2, _ = eval_bessel_I_and_deriv(2, x)
    i3, i3p = eval_bessel_I_and_deriv(3, x)
    iv_require_intersects(i3p, iv_sub(i2, iv_mul(iv_div(iv_int(3), x), i3)), "Bessel recurrence")
    for m, n in [(0, 20), (3, 1), (8, 12), (6, 16)]:
        lam_p, _ = eval_shell_ode(True, m, iv_frac(n, 2), iv_int(1), iv_int(2))
        lam_m, _ = eval_shell_ode(False, m, iv_frac(n, 2), iv_frac(1, 2), iv_int(1))
        require(lam_p[0] > 0 and lam_m[0] > 0, f"non-positive DtN on ({m},{n})")
    S = LN2_IV
    e2s_p = cheb_exp_affine(S, S)
    k0 = iv_sqrt(iv_add(iv_int(4), iv_frac(1, 4)))
    boch = compute_bochner_bounds(True, False, k0, k0, S)
    u_p, err_h2 = solve_1d_ode_cheb_certified(
        True, 1, 2, iv_frac(1, 2), iv_int(0), None, iv_int(-1), iv_int(0), e2s_p, S, boch
    )
    require(u_p.tail == 0 and err_h2 < (1 << (P_BITS - 42)), f"1D ODE cert error too large: {err_h2}")
    print("dyadic_ode_cheb.py SELFTEST PASS (256-bit dyadic, zero float, zero assert)")


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        run_selftest()
    else:
        run_selftest()
