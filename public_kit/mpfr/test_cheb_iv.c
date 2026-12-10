/*
 * Unit test for mpfr/cheb_fourier_iv.h (Zero-Shortcut Constitution Section 6).
 * Compile:
 *   clang -O3 -Wall -Wextra -Werror -std=c11 -I/opt/homebrew/include \
 *     mpfr/test_cheb_iv.c -L/opt/homebrew/lib -lmpfr -lgmp -o mpfr/test_cheb_iv
 */

#include <stdio.h>
#define IV_PREC 192
#include "cheb_fourier_iv.h"

int main(void) {
    iv_t S, two, alpha, beta, val_l, val_r, one, four;
    iv_init(&S); iv_init(&two); iv_init(&alpha); iv_init(&beta);
    iv_init(&val_l); iv_init(&val_r); iv_init(&one); iv_init(&four);
    iv_set_si(&two, 2); iv_log(&S, &two); /* S = ln 2 */
    iv_set_si(&one, 1); iv_set_si(&four, 4);

    /* 1. Test exp(2s) on [0, ln 2]: s = (S/2)*(1 + t) => 2s = S + S*t => alpha = S, beta = S */
    cheb_iv_t e2s, e2s_half_l, e2s_half_r;
    cheb_init(&e2s); cheb_init(&e2s_half_l); cheb_init(&e2s_half_r);
    cheb_exp_affine(&e2s, &S, &S);
    cheb_eval_left(&val_l, &e2s);   /* must enclose 1 */
    cheb_eval_right(&val_r, &e2s);  /* must enclose 4 */
    iv_require(mpfr_lessequal_p(val_l.lo, one.hi) && mpfr_lessequal_p(one.lo, val_l.hi), "e2s(0) != 1");
    iv_require(mpfr_lessequal_p(val_r.lo, four.hi) && mpfr_lessequal_p(four.lo, val_r.hi), "e2s(ln2) != 4");

    /* Exact L^2 norm of e^{2s} on [0, ln 2]: sqrt(int_0^{ln2} e^{4s} ds) = sqrt((16-1)/4) = sqrt(15)/2 */
    mpfr_t l2_e2s, exact_l2;
    mpfr_init2(l2_e2s, IV_PREC); mpfr_init2(exact_l2, IV_PREC);
    cheb_l2_norm_upper(l2_e2s, &e2s, &S);
    iv_t fifteen_q, exact_iv; iv_init(&fifteen_q); iv_init(&exact_iv);
    iv_set_frac_si(&fifteen_q, 15, 4); iv_sqrt(&exact_iv, &fifteen_q);
    iv_require(mpfr_greaterequal_p(l2_e2s, exact_iv.lo), "e2s L2 upper < exact!");
    mpfr_sub(exact_l2, l2_e2s, exact_iv.hi, MPFR_RNDU);
    iv_require(mpfr_cmp_d(exact_l2, 1e-12) < 0, "e2s L2 upper too loose!");

    /* 2. Test cheb_restrict_half on [0, S/2] and [S/2, S]:
     *    int_0^{S/2} e^{4s} ds = (4-1)/4 = 3/4 => L2 = sqrt(3)/2;
     *    int_{S/2}^S e^{4s} ds = (16-4)/4 = 3  => L2 = sqrt(3). */
    cheb_restrict_half(&e2s_half_l, &e2s, 0);
    cheb_restrict_half(&e2s_half_r, &e2s, 1);
    iv_t half_S, half_iv, ex_l, ex_r;
    iv_init(&half_S); iv_init(&half_iv); iv_init(&ex_l); iv_init(&ex_r);
    iv_set_frac_si(&half_iv, 1, 2); iv_mul(&half_S, &S, &half_iv);
    mpfr_t l2_l, l2_r; mpfr_init2(l2_l, IV_PREC); mpfr_init2(l2_r, IV_PREC);
    cheb_l2_norm_upper(l2_l, &e2s_half_l, &half_S);
    cheb_l2_norm_upper(l2_r, &e2s_half_r, &half_S);
    iv_set_frac_si(&fifteen_q, 3, 4); iv_sqrt(&ex_l, &fifteen_q);
    iv_set_si(&fifteen_q, 3); iv_sqrt(&ex_r, &fifteen_q);
    iv_require(mpfr_greaterequal_p(l2_l, ex_l.lo), "half_l L2 < exact");
    iv_require(mpfr_greaterequal_p(l2_r, ex_r.lo), "half_r L2 < exact");
    mpfr_sub(exact_l2, l2_l, ex_l.hi, MPFR_RNDU); iv_require(mpfr_cmp_d(exact_l2, 1e-12) < 0, "half_l too loose");
    mpfr_sub(exact_l2, l2_r, ex_r.hi, MPFR_RNDU); iv_require(mpfr_cmp_d(exact_l2, 1e-12) < 0, "half_r too loose");

    /* 3. Test exact polynomial derivative: f(t) = T_3(t) = 4 t^3 - 3 t => f'(t) = 12 t^2 - 3 = 6 T_2 + 3 T_0 */
    cheb_iv_t f3, df3; cheb_init(&f3); cheb_init(&df3);
    cheb_set_zero(&f3); iv_set_si(&f3.c[3], 1);
    iv_t S2; iv_init(&S2); iv_set_si(&S2, 2); /* width 2 => d/ds === d/dt */
    cheb_deriv_s(&df3, &f3, &S2);
    iv_t three, six; iv_init(&three); iv_init(&six); iv_set_si(&three, 3); iv_set_si(&six, 6);
    iv_require(mpfr_equal_p(df3.c[0].lo, three.lo) && mpfr_equal_p(df3.c[0].hi, three.hi), "T3' c0 != 3");
    iv_require(mpfr_equal_p(df3.c[2].lo, six.lo) && mpfr_equal_p(df3.c[2].hi, six.hi), "T3' c2 != 6");

    /* 4. Test cheb_inv_1_plus on g(t) = (1/4) T_1(t): (1 + g) * inv(1 + g) == 1 */
    cheb_iv_t g, inv_g, prod; cheb_init(&g); cheb_init(&inv_g); cheb_init(&prod);
    cheb_set_zero(&g); iv_set_frac_si(&g.c[1], 1, 4);
    cheb_inv_1_plus(&inv_g, &g, 16);
    iv_set_si(&g.c[0], 1); /* 1 + g */
    cheb_mul(&prod, &g, &inv_g);
    iv_sub(&prod.c[0], &prod.c[0], &one);
    mpfr_t err; mpfr_init2(err, IV_PREC);
    cheb_wiener_norm(err, &prod);
    iv_require(mpfr_cmp_d(err, 1e-9) < 0, "inv(1+g)*(1+g) - 1 too large!");

    printf("[test_cheb_iv] ALL 4 192-bit MPFR Chebyshev-Wiener tests PASSED! (e2s tail=%.2e, inv_err=%.2e)\n",
           mpfr_get_d(e2s.tail, MPFR_RNDU), mpfr_get_d(err, MPFR_RNDU));

    mpfr_clear(err); mpfr_clear(l2_l); mpfr_clear(l2_r); mpfr_clear(l2_e2s); mpfr_clear(exact_l2);
    cheb_clear(&g); cheb_clear(&inv_g); cheb_clear(&prod);
    cheb_clear(&f3); cheb_clear(&df3);
    cheb_clear(&e2s); cheb_clear(&e2s_half_l); cheb_clear(&e2s_half_r);
    iv_clear(&S); iv_clear(&two); iv_clear(&alpha); iv_clear(&beta);
    iv_clear(&val_l); iv_clear(&val_r); iv_clear(&one); iv_clear(&four);
    iv_clear(&fifteen_q); iv_clear(&exact_iv); iv_clear(&half_S); iv_clear(&half_iv);
    iv_clear(&ex_l); iv_clear(&ex_r); iv_clear(&S2); iv_clear(&three); iv_clear(&six);
    return 0;
}
