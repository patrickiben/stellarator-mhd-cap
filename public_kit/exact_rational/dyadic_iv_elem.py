#!/usr/bin/env python3
"""
dyadic_iv_elem.py — Pure-Integer Outward-Rounded 256-Bit Dyadic-Rational Interval
and Elementary-Function Kernel (ZERO IEEE-754 floats, ZERO external libraries, ZERO assert).

Every real interval is represented as a pair `(lo, hi)` of Python `int`s encoding the closed
dyadic rational interval `[lo * 2^{-P_BITS}, hi * 2^{-P_BITS}]` with `P_BITS = 256` (and
`P_HI = 384` internally inside transcendental reductions and series).
"""

import ast
from fractions import Fraction
import math
import pathlib
import sys

P_BITS: int = 256
ONE: int = 1 << P_BITS
HALF: int = 1 << (P_BITS - 1)

P_HI: int = 384
ONE_HI: int = 1 << P_HI
SHIFT_HI: int = P_HI - P_BITS

Iv = tuple[int, int]


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"DYADIC_CERT_FAILURE: {msg}")


def isqrt_ceil(n: int) -> int:
    require(n >= 0, "isqrt_ceil negative input")
    s = math.isqrt(n)
    return s if s * s == n else s + 1


def div_up(a: int, b: int) -> int:
    require(b > 0, "div_up non-positive denominator")
    return -((-a) // b)


def iv_int(n: int) -> Iv:
    v = n << P_BITS
    return (v, v)


def iv_frac(num: int, den: int) -> Iv:
    if den < 0:
        num, den = -num, -den
    require(den > 0, "iv_frac zero denominator")
    n_scaled = num << P_BITS
    return (n_scaled // den, -((-n_scaled) // den))


def iv_from_fraction(q: Fraction, bits: int = P_BITS) -> Iv:
    n_scaled = q.numerator << bits
    d = q.denominator
    return (n_scaled // d, -((-n_scaled) // d))


def iv_str(tok: str) -> Iv:
    """Parse decimal, scientific, or rational string via exact Fraction (ZERO float!)."""
    return iv_from_fraction(Fraction(tok.strip()), P_BITS)


def iv_check(a: Iv, msg: str = "iv_check") -> None:
    require(a[0] <= a[1], f"inverted interval in {msg}: {a[0]} > {a[1]}")


def iv_add(a: Iv, b: Iv) -> Iv:
    return (a[0] + b[0], a[1] + b[1])


def iv_sub(a: Iv, b: Iv) -> Iv:
    return (a[0] - b[1], a[1] - b[0])


def iv_neg(a: Iv) -> Iv:
    return (-a[1], -a[0])


def iv_abs(a: Iv) -> Iv:
    lo, hi = a
    if lo >= 0:
        return a
    if hi <= 0:
        return (-hi, -lo)
    return (0, -lo if -lo >= hi else hi)


def iv_mag_up(a: Iv) -> int:
    lo, hi = a
    al = -lo if lo < 0 else lo
    ah = -hi if hi < 0 else hi
    return al if al >= ah else ah


def iv_mul(a: Iv, b: Iv, bits: int = P_BITS) -> Iv:
    alo, ahi = a
    blo, bhi = b
    p1 = alo * blo
    p2 = alo * bhi
    p3 = ahi * blo
    p4 = ahi * bhi
    return (min(p1, p2, p3, p4) >> bits, -((-max(p1, p2, p3, p4)) >> bits))


def iv_sqr(a: Iv, bits: int = P_BITS) -> Iv:
    alo, ahi = a
    a2 = alo * alo
    b2 = ahi * ahi
    if alo <= 0 <= ahi:
        mx = a2 if a2 >= b2 else b2
        return (0, -((-mx) >> bits))
    mn, mx = (a2, b2) if a2 <= b2 else (b2, a2)
    return (mn >> bits, -((-mx) >> bits))


def iv_div(a: Iv, b: Iv, bits: int = P_BITS) -> Iv:
    alo, ahi = a
    blo, bhi = b
    if bhi < 0:
        alo, ahi = -ahi, -alo
        blo, bhi = -bhi, -blo
    require(blo > 0, "iv_div division by interval containing 0")
    lo = ((alo << bits) // bhi) if alo >= 0 else ((alo << bits) // blo)
    hi = (-((-(ahi << bits)) // blo)) if ahi >= 0 else (-((-(ahi << bits)) // bhi))
    return (lo, hi)


def iv_pow_ui(a: Iv, k: int, bits: int = P_BITS) -> Iv:
    require(k >= 0, "iv_pow_ui negative exponent")
    one_b = 1 << bits
    if k == 0:
        return (one_b, one_b)
    if (k & 1) == 0:
        base = iv_abs(a)
        res = (one_b, one_b)
        e = k
        while e > 0:
            if e & 1:
                res = iv_mul(res, base, bits)
            e >>= 1
            if e:
                base = iv_sqr(base, bits)
        return res
    res = (one_b, one_b)
    base = a
    e = k
    while e > 0:
        if e & 1:
            res = iv_mul(res, base, bits)
        e >>= 1
        if e:
            base = iv_mul(base, base, bits)
    return res


def iv_sqrt(a: Iv, bits: int = P_BITS) -> Iv:
    require(a[0] >= 0, f"iv_sqrt negative lower bound: {a[0]}")
    return (math.isqrt(a[0] << bits), isqrt_ceil(a[1] << bits))


def hi_to_std(a: Iv) -> Iv:
    return (a[0] >> SHIFT_HI, -((-a[1]) >> SHIFT_HI))


def std_to_hi(a: Iv) -> Iv:
    return (a[0] << SHIFT_HI, a[1] << SHIFT_HI)


def iv_require_intersects(a: Iv, b: Iv, msg: str) -> None:
    iv_check(a, msg)
    iv_check(b, msg)
    require(a[0] <= b[1] and b[0] <= a[1], f"disjoint intervals in {msg}: {a} vs {b}")


def up_mul(a: int, b: int) -> int:
    require(a >= 0 and b >= 0, "up_mul negative input")
    return -((-(a * b)) >> P_BITS)


def dn_mul(a: int, b: int) -> int:
    require(a >= 0 and b >= 0, "dn_mul negative input")
    return (a * b) >> P_BITS


def up_sqr(a: int) -> int:
    require(a >= 0, "up_sqr negative input")
    return -((-(a * a)) >> P_BITS)


def up_div(a: int, b: int) -> int:
    require(a >= 0 and b > 0, f"up_div bad args: {a} / {b}")
    return -((-(a << P_BITS)) // b)


def dn_div(a: int, b: int) -> int:
    require(a >= 0 and b > 0, f"dn_div bad args: {a} / {b}")
    return (a << P_BITS) // b


def up_pow_ui(a: int, k: int) -> int:
    require(a >= 0 and k >= 0, "up_pow_ui negative input")
    res = ONE
    base = a
    e = k
    while e > 0:
        if e & 1:
            res = up_mul(res, base)
        e >>= 1
        if e:
            base = up_sqr(base)
    return res


def up_sqrt(a: int) -> int:
    require(a >= 0, "up_sqrt negative input")
    return isqrt_ceil(a << P_BITS)


def dn_sqrt(a: int) -> int:
    require(a >= 0, "dn_sqrt negative input")
    return math.isqrt(a << P_BITS)


def _atanh_unit_frac_hi(q_den: int, terms: int = 90) -> Iv:
    require(q_den >= 3, "_atanh_unit_frac_hi requires q_den >= 3")
    q2 = q_den * q_den
    num_p = ONE_HI // q_den
    num_hi = -((-ONE_HI) // q_den)
    acc_lo = 0
    acc_hi = 0
    for k in range(terms):
        odd = 2 * k + 1
        acc_lo += num_p // odd
        acc_hi += -((-num_hi) // odd)
        num_p //= q2
        num_hi = -((-num_hi) // q2)
    rem_hi = div_up(num_hi * q2, (2 * terms + 1) * (q2 - 1))
    return (2 * acc_lo, 2 * (acc_hi + rem_hi))


def _compute_ln2_hi() -> Iv:
    a = _atanh_unit_frac_hi(5, 90)
    b = _atanh_unit_frac_hi(7, 80)
    return (a[0] + b[0], a[1] + b[1])


LN2_HI: Iv = _compute_ln2_hi()
LN2_IV: Iv = hi_to_std(LN2_HI)
SQRT2_IV: Iv = iv_sqrt(iv_int(2))
SQRT3_IV: Iv = iv_sqrt(iv_int(3))


def _exp_scalar_hi(x: int) -> Iv:
    if x == 0:
        return (ONE_HI, ONE_HI)
    ln2_mid = (LN2_HI[0] + LN2_HI[1]) >> 1
    k = (2 * x + ln2_mid) // (2 * ln2_mid)
    if k >= 0:
        r = (x - k * LN2_HI[1], x - k * LN2_HI[0])
    else:
        r = (x - k * LN2_HI[0], x - k * LN2_HI[1])
    rmag = iv_mag_up(r)
    require(rmag < ONE_HI, "_exp_scalar_hi reduction exceeded 1")
    M = 48
    acc = (ONE_HI, ONE_HI)
    term = (ONE_HI, ONE_HI)
    for j in range(1, M + 1):
        term = iv_mul(term, r, P_HI)
        term = (term[0] // j, -((-term[1]) // j))
        acc = (acc[0] + term[0], acc[1] + term[1])
    fac_hi = ONE_HI
    for j in range(1, M + 2):
        fac_hi = div_up(-((-(fac_hi * rmag)) >> P_HI), j)
    denom_lo = ONE_HI - div_up(rmag, M + 2)
    require(denom_lo > 0, "_exp_scalar_hi tail denom <= 0")
    rem = -((-(fac_hi << P_HI)) // denom_lo)
    res = (acc[0] - rem, acc[1] + rem)
    require(res[0] > 0, "_exp_scalar_hi non-positive")
    if k > 0:
        return (res[0] << k, res[1] << k)
    if k < 0:
        nk = -k
        return (res[0] >> nk, -((-res[1]) >> nk))
    return res


def iv_exp(x: Iv, bits: int = P_BITS) -> Iv:
    iv_check(x, "iv_exp")
    if bits == P_BITS:
        lo = _exp_scalar_hi(x[0] << SHIFT_HI)[0] >> SHIFT_HI
        hi = -((-_exp_scalar_hi(x[1] << SHIFT_HI)[1]) >> SHIFT_HI)
        return (lo, hi)
    require(bits == P_HI, "iv_exp unsupported bits")
    return (_exp_scalar_hi(x[0])[0], _exp_scalar_hi(x[1])[1])


def up_exp(x: int) -> int:
    return -((-_exp_scalar_hi(x << SHIFT_HI)[1]) >> SHIFT_HI)


def _expm1_pos_hi(x_hi: int) -> Iv:
    require(x_hi >= 0, "_expm1_pos_hi requires x >= 0")
    if x_hi == 0:
        return (0, 0)
    if x_hi <= (ONE_HI >> 1):
        M = 48
        acc_lo = 0
        acc_hi = 0
        term_lo = ONE_HI
        term_hi = ONE_HI
        for j in range(1, M + 1):
            term_lo = ((term_lo * x_hi) >> P_HI) // j
            term_hi = div_up(-((-(term_hi * x_hi)) >> P_HI), j)
            acc_lo += term_lo
            acc_hi += term_hi
        term_hi = div_up(-((-(term_hi * x_hi)) >> P_HI), M + 1)
        denom_lo = ONE_HI - div_up(x_hi, M + 2)
        require(denom_lo > 0, "_expm1_pos_hi denom <= 0")
        rem = -((-(term_hi << P_HI)) // denom_lo)
        return (acc_lo, acc_hi + rem)
    ex = _exp_scalar_hi(x_hi)
    return (ex[0] - ONE_HI, ex[1] - ONE_HI)


def up_expm1(x: int) -> int:
    require(x >= 0, "up_expm1 requires x >= 0")
    return -((-_expm1_pos_hi(x << SHIFT_HI)[1]) >> SHIFT_HI)


def dn_expm1(x: int) -> int:
    require(x >= 0, "dn_expm1 requires x >= 0")
    return _expm1_pos_hi(x << SHIFT_HI)[0] >> SHIFT_HI


def dn_sinh(x: int) -> int:
    require(x >= 0, "dn_sinh requires x >= 0")
    xh = x << SHIFT_HI
    em1_lo = _expm1_pos_hi(2 * xh)[0]
    ex_hi = _exp_scalar_hi(xh)[1]
    return ((em1_lo << P_HI) // (2 * ex_hi)) >> SHIFT_HI


def dn_cosh(x: int) -> int:
    require(x >= 0, "dn_cosh requires x >= 0")
    ex = _exp_scalar_hi(x << SHIFT_HI)
    inv_lo = (ONE_HI << P_HI) // ex[1]
    return max(ONE, ((ex[0] + inv_lo) >> 1) >> SHIFT_HI)


def up_coth(x: int) -> int:
    require(x > 0, "up_coth requires x > 0")
    em1_lo = _expm1_pos_hi(2 * (x << SHIFT_HI))[0]
    require(em1_lo > 0, "up_coth underflow")
    frac_hi = -((-((2 * ONE_HI) << P_HI)) // em1_lo)
    return ONE + (-((-frac_hi) >> SHIFT_HI))


def iv_log(x: Iv) -> Iv:
    iv_check(x, "iv_log")
    require(x[0] > 0, "iv_log non-positive input")

    def _log_pt_hi(v_hi: int) -> Iv:
        k = v_hi.bit_length() - 1 - P_HI
        m = (v_hi >> k, -((-v_hi) >> k)) if k >= 0 else (v_hi << (-k), v_hi << (-k))
        if m[0] * 3 > 4 * ONE_HI:
            k += 1
            m = (m[0] >> 1, -((-m[1]) >> 1))
        elif m[1] * 3 < 2 * ONE_HI:
            k -= 1
            m = (m[0] << 1, m[1] << 1)
        one_h = (ONE_HI, ONE_HI)
        z = iv_div(iv_sub(m, one_h), iv_add(m, one_h), P_HI)
        require(iv_mag_up(z) * 4 <= ONE_HI, "iv_log reduction |z| > 1/4")
        z2 = iv_sqr(z, P_HI)
        acc = (0, 0)
        zp = z
        M = 70
        for j in range(M):
            odd = 2 * j + 1
            acc = (acc[0] + zp[0] // odd, acc[1] + (-((-zp[1]) // odd)))
            zp = iv_mul(zp, z2, P_HI)
        rem = div_up(-((-(iv_mag_up(zp) << P_HI)) // (ONE_HI - z2[1])), 2 * M + 1)
        ln_m = (2 * (acc[0] - rem), 2 * (acc[1] + rem))
        if k >= 0:
            return (ln_m[0] + k * LN2_HI[0], ln_m[1] + k * LN2_HI[1])
        return (ln_m[0] + k * LN2_HI[1], ln_m[1] + k * LN2_HI[0])

    return (_log_pt_hi(x[0] << SHIFT_HI)[0] >> SHIFT_HI, -((-_log_pt_hi(x[1] << SHIFT_HI)[1]) >> SHIFT_HI))


# ---- Exact Rational Gate Comparators & Outward/Inward Decimal Formatters (ZERO float!) ----

def require_le_qstr(val_hi: int, qstr: str, label: str) -> None:
    q = Fraction(qstr)
    require(val_hi * q.denominator <= q.numerator * ONE,
            f"LEAN-4 Q-GATE FAILURE ({label}): {fmt_up_sci(val_hi, 12)} > {qstr}")


def require_ge_qstr(val_lo: int, qstr: str, label: str) -> None:
    q = Fraction(qstr)
    require(val_lo * q.denominator >= q.numerator * ONE,
            f"LEAN-4 Q-GATE FAILURE ({label}): {fmt_dn_sci(val_lo, 12)} < {qstr}")


def fmt_dn_fix(val_lo: int, digits: int = 6) -> str:
    sgn = "-" if val_lo < 0 else ""
    scale = 10 ** digits
    if val_lo >= 0:
        n = (val_lo * scale) >> P_BITS
    else:
        n = -((((-val_lo) * scale) + ONE - 1) >> P_BITS)
    an = abs(n)
    return f"{sgn}{an // scale}.{an % scale:0{digits}d}"


def fmt_up_fix(val_hi: int, digits: int = 6) -> str:
    sgn = "-" if val_hi < 0 else ""
    scale = 10 ** digits
    n = -((-(val_hi * scale)) >> P_BITS)
    an = abs(n)
    return f"{sgn}{an // scale}.{an % scale:0{digits}d}"


def fmt_up_sci(val_hi: int, sig: int = 4) -> str:
    if val_hi == 0:
        return f"0.{'0' * sig}e+00"
    require(val_hi > 0, "fmt_up_sci expects non-negative upper bound")
    q = Fraction(val_hi, ONE)
    # Integer base-10 exponent via bit_length guess + exact Fraction comparison
    exp10 = ((val_hi.bit_length() - 1 - P_BITS) * 30103) // 100000
    while q >= Fraction(10) ** (exp10 + 1):
        exp10 += 1
    while q < Fraction(10) ** exp10:
        exp10 -= 1
    scaled = q * (Fraction(10) ** (sig - exp10))
    m_up = -((-scaled.numerator) // scaled.denominator)
    top = 10 ** (sig + 1)
    if m_up >= top:
        m_up = div_up(m_up, 10)
        exp10 += 1
    lead = m_up // (10 ** sig)
    rest = m_up % (10 ** sig)
    esgn = "+" if exp10 >= 0 else "-"
    return f"{lead}.{rest:0{sig}d}e{esgn}{abs(exp10):02d}"


def fmt_dn_sci(val_lo: int, sig: int = 6) -> str:
    if val_lo == 0:
        return f"0.{'0' * sig}e+00"
    require(val_lo > 0, "fmt_dn_sci expects positive lower bound")
    q = Fraction(val_lo, ONE)
    exp10 = ((val_lo.bit_length() - 1 - P_BITS) * 30103) // 100000
    while q >= Fraction(10) ** (exp10 + 1):
        exp10 += 1
    while q < Fraction(10) ** exp10:
        exp10 -= 1
    scaled = q * (Fraction(10) ** (sig - exp10))
    m_dn = scaled.numerator // scaled.denominator
    lead = m_dn // (10 ** sig)
    rest = m_dn % (10 ** sig)
    esgn = "+" if exp10 >= 0 else "-"
    return f"{lead}.{rest:0{sig}d}e{esgn}{abs(exp10):02d}"


def audit_ast_zero_float_and_assert(paths: list[pathlib.Path]) -> None:
    """Fail loudly if ANY file uses Python `assert`, float literals, or `float(...)`."""
    for p in paths:
        tree = ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
        for node in ast.walk(tree):
            require(not isinstance(node, ast.Assert), f"banned `assert` in {p.name}:{getattr(node, 'lineno', 0)}")
            if isinstance(node, ast.Constant) and type(node.value).__name__ == "float":
                raise RuntimeError(f"banned float literal in {p.name}:{node.lineno}")
            if isinstance(node, ast.Name) and node.id == "float":
                raise RuntimeError(f"banned `float` identifier in {p.name}:{node.lineno}")


def run_selftest() -> None:
    audit_ast_zero_float_and_assert([pathlib.Path(__file__)])
    e_ln2 = iv_exp(LN2_IV)
    two = iv_int(2)
    iv_require_intersects(e_ln2, two, "exp(ln 2) == 2")
    require(e_ln2[1] - e_ln2[0] < 64, "exp(ln 2) width too wide")
    iv_require_intersects(iv_log(two), LN2_IV, "log(2) == ln 2")
    require_le_qstr(iv_frac(3375, 10**15)[1], "34/10000000000000", "delta0_test")
    require_ge_qstr(iv_frac(411947, 100000)[0], "4119/1000", "wE_test")
    print("dyadic_iv_elem.py SELFTEST PASS (256-bit dyadic, zero float, zero assert)")


if __name__ == "__main__":
    run_selftest()
