/*
 * Zero-libm ISO C99 Dyadic Interval Certifier for the 2D Dirichlet Annulus
 * Benchmarked at r = 1/2, b in {3/4, 1}, j in {0, 1}.
 *
 * Method:
 *   1. Conjugate -(x R')'/x + (j^2/x^2) R = lam R by y(x) = sqrt(x) R(x),
 *      giving -y'' + V_j(x) y = lam y with V_j(x) = (j^2 - 1/4) / x^2.
 *   2. Partition [r, b] into N uniform dyadic cells [x_i, x_{i+1}] of width h.
 *      Enclose V_j on each cell by exact rational endpoint bounds.
 *   3. Propagate outward interval transfer matrices from (y(r), y'(r)) = (0, 1)
 *      using alternating Taylor series in q h^2 (q = lam - V_i > 0) for
 *      C(z) = cos(sqrt(z)) and S(z) = sin(sqrt(z))/sqrt(z).
 *   4. All arithmetic uses exact 6-limb (192-bit, 96 fractional bits) fixed-point
 *      sign-magnitude intervals with directed rounding; zero <math.h>, zero FMA,
 *      zero floating-point operations.
 *   5. Certify strict disjointness [L_1/L_0](b=3/4) < [L_1/L_0](b=1) via exact
 *      cross-product of dyadic rational eigenvalue brackets, plus --selftest
 *      paired control and sabotage mutant checks.
 */

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define NLIMBS 6
#define FRAC_LIMBS 3
#define TAYLOR_PAIRS 6 /* 2*TAYLOR_PAIRS = 12 terms (up to z^11) */

typedef struct {
    int neg;               /* 0 for >= 0, 1 for < 0 */
    uint32_t limb[NLIMBS]; /* little-endian base 2^32, binary point after limb 2 */
} bigfx_t;

typedef struct {
    bigfx_t lo;
    bigfx_t hi;
} iv_t;

typedef struct {
    int valid;
    int sign_changes;
    iv_t y_end;
    iv_t yp_end;
} shoot_res_t;

typedef struct {
    int j;
    int num_cells;
    int64_t b_num; /* r = 1/2; b = b_num / b_den */
    int64_t b_den;
    int flip_v_sign;  /* sabotage mutant flag: negate (j^2 - 1/4) */
    int bad_ode_sign; /* sabotage mutant flag: flip Sturm-Liouville sign in transfer matrix */
} cfg_t;

static int bigfx_is_zero(const bigfx_t *a) {
    int i;
    for (i = 0; i < NLIMBS; ++i) {
        if (a->limb[i] != 0U) {
            return 0;
        }
    }
    return 1;
}

static bigfx_t bigfx_zero(void) {
    bigfx_t r;
    int i;
    r.neg = 0;
    for (i = 0; i < NLIMBS; ++i) {
        r.limb[i] = 0U;
    }
    return r;
}

static bigfx_t bigfx_neg(bigfx_t a) {
    if (!bigfx_is_zero(&a)) {
        a.neg = !a.neg;
    } else {
        a.neg = 0;
    }
    return a;
}

static int bigfx_cmp_mag(const bigfx_t *a, const bigfx_t *b) {
    int i;
    for (i = NLIMBS - 1; i >= 0; --i) {
        if (a->limb[i] < b->limb[i]) {
            return -1;
        }
        if (a->limb[i] > b->limb[i]) {
            return 1;
        }
    }
    return 0;
}

static int bigfx_cmp(const bigfx_t *a, const bigfx_t *b) {
    int az = bigfx_is_zero(a);
    int bz = bigfx_is_zero(b);
    if (az && bz) {
        return 0;
    }
    if (a->neg != b->neg) {
        return a->neg ? -1 : 1;
    }
    {
        int mc = bigfx_cmp_mag(a, b);
        return a->neg ? -mc : mc;
    }
}

static bigfx_t bigfx_min(bigfx_t a, bigfx_t b) {
    return (bigfx_cmp(&a, &b) <= 0) ? a : b;
}

static bigfx_t bigfx_max(bigfx_t a, bigfx_t b) {
    return (bigfx_cmp(&a, &b) >= 0) ? a : b;
}

static void add_mag(const bigfx_t *a, const bigfx_t *b, bigfx_t *out) {
    uint64_t carry = 0;
    int i;
    for (i = 0; i < NLIMBS; ++i) {
        uint64_t s = (uint64_t)a->limb[i] + (uint64_t)b->limb[i] + carry;
        out->limb[i] = (uint32_t)s;
        carry = s >> 32;
    }
    if (carry != 0ULL) {
        fprintf(stderr, "FATAL: bigfx overflow in add_mag\n");
        abort();
    }
}

/* Requires |a| >= |b| */
static void sub_mag(const bigfx_t *a, const bigfx_t *b, bigfx_t *out) {
    uint64_t borrow = 0;
    int i;
    for (i = 0; i < NLIMBS; ++i) {
        uint64_t ai = (uint64_t)a->limb[i];
        uint64_t bi = (uint64_t)b->limb[i] + borrow;
        if (ai >= bi) {
            out->limb[i] = (uint32_t)(ai - bi);
            borrow = 0;
        } else {
            out->limb[i] = (uint32_t)((1ULL << 32) + ai - bi);
            borrow = 1;
        }
    }
    if (borrow != 0ULL) {
        fprintf(stderr, "FATAL: underflow in sub_mag\n");
        abort();
    }
}

static void add_ulp(bigfx_t *a) {
    uint64_t carry = 1ULL;
    int i;
    for (i = 0; i < NLIMBS; ++i) {
        uint64_t s = (uint64_t)a->limb[i] + carry;
        a->limb[i] = (uint32_t)s;
        carry = s >> 32;
        if (carry == 0ULL) {
            return;
        }
    }
    fprintf(stderr, "FATAL: overflow in add_ulp\n");
    abort();
}

/* Exact addition (no rounding needed for 6-limb fixed point). */
static bigfx_t bigfx_add(const bigfx_t *a, const bigfx_t *b) {
    bigfx_t r = bigfx_zero();
    if (a->neg == b->neg) {
        add_mag(a, b, &r);
        r.neg = bigfx_is_zero(&r) ? 0 : a->neg;
    } else {
        int mc = bigfx_cmp_mag(a, b);
        if (mc == 0) {
            return bigfx_zero();
        } else if (mc > 0) {
            sub_mag(a, b, &r);
            r.neg = a->neg;
        } else {
            sub_mag(b, a, &r);
            r.neg = b->neg;
        }
    }
    return r;
}

static bigfx_t bigfx_sub(const bigfx_t *a, const bigfx_t *b) {
    bigfx_t nb = bigfx_neg(*b);
    return bigfx_add(a, &nb);
}

/* Directed multiplication: dir = -1 (floor), +1 (ceil). */
static bigfx_t bigfx_mul_dir(const bigfx_t *a, const bigfx_t *b, int dir) {
    uint32_t prod[2 * NLIMBS];
    int i, j;
    int res_neg;
    int sticky = 0;
    bigfx_t r;

    for (i = 0; i < 2 * NLIMBS; ++i) {
        prod[i] = 0U;
    }
    for (i = 0; i < NLIMBS; ++i) {
        uint64_t carry = 0;
        for (j = 0; j < NLIMBS; ++j) {
            uint64_t t = (uint64_t)a->limb[i] * (uint64_t)b->limb[j] +
                         (uint64_t)prod[i + j] + carry;
            prod[i + j] = (uint32_t)t;
            carry = t >> 32;
        }
        prod[i + NLIMBS] = (uint32_t)carry;
    }
    for (i = FRAC_LIMBS + NLIMBS; i < 2 * NLIMBS; ++i) {
        if (prod[i] != 0U) {
            fprintf(stderr, "FATAL: bigfx overflow in mul\n");
            abort();
        }
    }
    for (i = 0; i < FRAC_LIMBS; ++i) {
        if (prod[i] != 0U) {
            sticky = 1;
            break;
        }
    }
    r.neg = 0;
    for (i = 0; i < NLIMBS; ++i) {
        r.limb[i] = prod[FRAC_LIMBS + i];
    }
    res_neg = (a->neg != b->neg) ? 1 : 0;
    if (bigfx_is_zero(&r) && !sticky) {
        return bigfx_zero();
    }
    if (sticky) {
        if ((res_neg == 0 && dir > 0) || (res_neg == 1 && dir < 0)) {
            add_ulp(&r);
        }
    }
    r.neg = bigfx_is_zero(&r) ? 0 : res_neg;
    return r;
}

/* Construct exact rational num/den with directed rounding (den > 0 fits in uint32_t). */
static bigfx_t bigfx_from_rat_dir(int64_t num, uint32_t den, int dir) {
    bigfx_t r = bigfx_zero();
    uint64_t anum;
    uint64_t rem = 0;
    int neg = 0;
    int i;

    if (den == 0U) {
        fprintf(stderr, "FATAL: zero denominator\n");
        abort();
    }
    if (num == 0) {
        return r;
    }
    if (num < 0) {
        neg = 1;
        anum = (uint64_t)(-num);
    } else {
        anum = (uint64_t)num;
    }

    /* Place anum at integer limbs 3..4 (64-bit integer) and divide downward to limb 0 */
    {
        uint32_t div_in[NLIMBS];
        for (i = 0; i < NLIMBS; ++i) {
            div_in[i] = 0U;
        }
        div_in[FRAC_LIMBS] = (uint32_t)(anum & 0xFFFFFFFFULL);
        div_in[FRAC_LIMBS + 1] = (uint32_t)(anum >> 32);

        for (i = NLIMBS - 1; i >= 0; --i) {
            uint64_t cur = (rem << 32) | (uint64_t)div_in[i];
            r.limb[i] = (uint32_t)(cur / (uint64_t)den);
            rem = cur % (uint64_t)den;
        }
    }
    if (rem != 0ULL) {
        if ((neg == 0 && dir > 0) || (neg == 1 && dir < 0)) {
            add_ulp(&r);
        }
    }
    r.neg = bigfx_is_zero(&r) ? 0 : neg;
    return r;
}

static bigfx_t bigfx_div_u32_dir(const bigfx_t *a, uint32_t den, int dir) {
    bigfx_t r = bigfx_zero();
    uint64_t rem = 0;
    int i;

    if (den == 0U) {
        fprintf(stderr, "FATAL: div by zero\n");
        abort();
    }
    for (i = NLIMBS - 1; i >= 0; --i) {
        uint64_t cur = (rem << 32) | (uint64_t)a->limb[i];
        r.limb[i] = (uint32_t)(cur / (uint64_t)den);
        rem = cur % (uint64_t)den;
    }
    if (rem != 0ULL) {
        if ((a->neg == 0 && dir > 0) || (a->neg == 1 && dir < 0)) {
            add_ulp(&r);
        }
    }
    r.neg = bigfx_is_zero(&r) ? 0 : a->neg;
    return r;
}

static iv_t iv_make(bigfx_t lo, bigfx_t hi) {
    iv_t r;
    r.lo = lo;
    r.hi = hi;
    return r;
}

static iv_t iv_from_rat(int64_t num, uint32_t den) {
    return iv_make(bigfx_from_rat_dir(num, den, -1), bigfx_from_rat_dir(num, den, +1));
}

static iv_t iv_from_int(int64_t v) {
    return iv_from_rat(v, 1U);
}

static iv_t iv_add(iv_t a, iv_t b) {
    return iv_make(bigfx_add(&a.lo, &b.lo), bigfx_add(&a.hi, &b.hi));
}

static iv_t iv_sub(iv_t a, iv_t b) {
    return iv_make(bigfx_sub(&a.lo, &b.hi), bigfx_sub(&a.hi, &b.lo));
}

static iv_t iv_mul(iv_t a, iv_t b) {
    bigfx_t p00_l = bigfx_mul_dir(&a.lo, &b.lo, -1);
    bigfx_t p01_l = bigfx_mul_dir(&a.lo, &b.hi, -1);
    bigfx_t p10_l = bigfx_mul_dir(&a.hi, &b.lo, -1);
    bigfx_t p11_l = bigfx_mul_dir(&a.hi, &b.hi, -1);

    bigfx_t p00_h = bigfx_mul_dir(&a.lo, &b.lo, +1);
    bigfx_t p01_h = bigfx_mul_dir(&a.lo, &b.hi, +1);
    bigfx_t p10_h = bigfx_mul_dir(&a.hi, &b.lo, +1);
    bigfx_t p11_h = bigfx_mul_dir(&a.hi, &b.hi, +1);

    bigfx_t lo = bigfx_min(bigfx_min(p00_l, p01_l), bigfx_min(p10_l, p11_l));
    bigfx_t hi = bigfx_max(bigfx_max(p00_h, p01_h), bigfx_max(p10_h, p11_h));
    return iv_make(lo, hi);
}

/* Format fixed-point number as decimal with 12 fractional digits rounded in direction dir (-1 down, +1 up). */
static void bigfx_print_dec(const bigfx_t *a, int dir) {
    uint64_t int_part = ((uint64_t)a->limb[4] << 32) | (uint64_t)a->limb[3];
    bigfx_t frac = bigfx_zero();
    uint64_t dec_digits;
    bigfx_t scale = bigfx_from_rat_dir(1000000000000LL, 1U, -1);
    bigfx_t scaled;
    int i;
    int round_up_mag = 0;
    for (i = 0; i < FRAC_LIMBS; ++i) {
        frac.limb[i] = a->limb[i];
    }
    scaled = bigfx_mul_dir(&frac, &scale, (a->neg && dir < 0) || (!a->neg && dir > 0) ? +1 : -1);
    dec_digits = ((uint64_t)scaled.limb[4] << 32) | (uint64_t)scaled.limb[3];
    if (scaled.limb[0] != 0U || scaled.limb[1] != 0U || scaled.limb[2] != 0U) {
        if ((!a->neg && dir > 0) || (a->neg && dir < 0)) {
            round_up_mag = 1;
        }
    }
    if (round_up_mag) {
        dec_digits += 1ULL;
        if (dec_digits >= 1000000000000ULL) {
            dec_digits -= 1000000000000ULL;
            int_part += 1ULL;
        }
    }
    if (a->neg) {
        putchar('-');
    }
    printf("%llu.%012llu", (unsigned long long)int_part, (unsigned long long)dec_digits);
}

/*
 * Evaluate alternating Taylor bounds on z = q * h^2 in (0, 1] for:
 *   C(z) = sum_{k=0}^inf (-1)^k z^k / (2k)!
 *   S(z) = sum_{k=0}^inf (-1)^k z^k / (2k+1)!
 * Both C(z) and S(z) are strictly decreasing on [0, 1].
 * Note on directed-rounding stability: each recursive term t_k satisfies
 * t_k = z * t_{k-1} / d_k. For 0 < z <= 1 and d_k >= 2, the local error delta_k
 * committed at term k enters the remaining alternating sum with factor
 * 1 - a_{k+1} + a_{k+1} a_{k+2} - ... > 0 (where 0 < a_m <= 1/2), so rounding
 * odd terms UP (subtracted) and even terms DOWN (added) moves sum_lo strictly
 * downward at every step, and symmetrically upward for sum_hi.
 */
static int eval_cos_sin_series(iv_t z, iv_t *c_out, iv_t *s_out) {
    bigfx_t zero = bigfx_zero();
    bigfx_t one = bigfx_from_rat_dir(1, 1U, -1);

    if (bigfx_cmp(&z.lo, &zero) <= 0 || bigfx_cmp(&z.hi, &one) > 0) {
        return 0;
    }

    /* Evaluate C(z): C_lo at z.hi (2*TAYLOR_PAIRS terms ending at negative term k = 2*M-1),
     * C_hi at z.lo (2*TAYLOR_PAIRS - 1 terms ending at positive term k = 2*M-2). */
    {
        int k;
        int n_terms_lo = 2 * TAYLOR_PAIRS;
        int n_terms_hi = 2 * TAYLOR_PAIRS - 1;
        bigfx_t term_lo = one;
        bigfx_t sum_lo = one;
        bigfx_t term_hi = one;
        bigfx_t sum_hi = one;

        for (k = 1; k < n_terms_lo; ++k) {
            uint32_t denom = (uint32_t)((2 * k - 1) * (2 * k));
            int is_odd = (k & 1);
            /* For sum_lo (lower bound at z.hi): odd terms subtract (round term UP), even terms add (round term DOWN) */
            if (is_odd) {
                bigfx_t p = bigfx_mul_dir(&term_lo, &z.hi, +1);
                term_lo = bigfx_div_u32_dir(&p, denom, +1);
                sum_lo = bigfx_sub(&sum_lo, &term_lo);
            } else {
                bigfx_t p = bigfx_mul_dir(&term_lo, &z.hi, -1);
                term_lo = bigfx_div_u32_dir(&p, denom, -1);
                sum_lo = bigfx_add(&sum_lo, &term_lo);
            }
        }
        for (k = 1; k < n_terms_hi; ++k) {
            uint32_t denom = (uint32_t)((2 * k - 1) * (2 * k));
            int is_odd = (k & 1);
            /* For sum_hi (upper bound at z.lo): odd terms subtract (round term DOWN), even terms add (round term UP) */
            if (is_odd) {
                bigfx_t p = bigfx_mul_dir(&term_hi, &z.lo, -1);
                term_hi = bigfx_div_u32_dir(&p, denom, -1);
                sum_hi = bigfx_sub(&sum_hi, &term_hi);
            } else {
                bigfx_t p = bigfx_mul_dir(&term_hi, &z.lo, +1);
                term_hi = bigfx_div_u32_dir(&p, denom, +1);
                sum_hi = bigfx_add(&sum_hi, &term_hi);
            }
        }
        if (bigfx_cmp(&sum_lo, &zero) <= 0 || bigfx_cmp(&sum_lo, &sum_hi) > 0) {
            return 0;
        }
        *c_out = iv_make(sum_lo, sum_hi);
    }

    /* Evaluate S(z) */
    {
        int k;
        int n_terms_lo = 2 * TAYLOR_PAIRS;
        int n_terms_hi = 2 * TAYLOR_PAIRS - 1;
        bigfx_t term_lo = one;
        bigfx_t sum_lo = one;
        bigfx_t term_hi = one;
        bigfx_t sum_hi = one;

        for (k = 1; k < n_terms_lo; ++k) {
            uint32_t denom = (uint32_t)((2 * k) * (2 * k + 1));
            int is_odd = (k & 1);
            if (is_odd) {
                bigfx_t p = bigfx_mul_dir(&term_lo, &z.hi, +1);
                term_lo = bigfx_div_u32_dir(&p, denom, +1);
                sum_lo = bigfx_sub(&sum_lo, &term_lo);
            } else {
                bigfx_t p = bigfx_mul_dir(&term_lo, &z.hi, -1);
                term_lo = bigfx_div_u32_dir(&p, denom, -1);
                sum_lo = bigfx_add(&sum_lo, &term_lo);
            }
        }
        for (k = 1; k < n_terms_hi; ++k) {
            uint32_t denom = (uint32_t)((2 * k) * (2 * k + 1));
            int is_odd = (k & 1);
            if (is_odd) {
                bigfx_t p = bigfx_mul_dir(&term_hi, &z.lo, -1);
                term_hi = bigfx_div_u32_dir(&p, denom, -1);
                sum_hi = bigfx_sub(&sum_hi, &term_hi);
            } else {
                bigfx_t p = bigfx_mul_dir(&term_hi, &z.lo, +1);
                term_hi = bigfx_div_u32_dir(&p, denom, +1);
                sum_hi = bigfx_add(&sum_hi, &term_hi);
            }
        }
        if (bigfx_cmp(&sum_lo, &zero) <= 0 || bigfx_cmp(&sum_lo, &sum_hi) > 0) {
            return 0;
        }
        *s_out = iv_make(sum_lo, sum_hi);
    }

    return 1;
}

/*
 * Outward interval propagation from (y(r), y'(r)) = (0, 1) across N cells on [r, b].
 * If mode == -1 (certify lower bound lam_lo <= L_j): use V_min on every cell.
 * If mode == +1 (certify upper bound L_j <= lam_hi): use V_max on every cell.
 * If mode == 0 (enclose true solution for both V_min and V_max): use [V_min, V_max].
 */
static shoot_res_t shoot_annulus(const cfg_t *cfg, iv_t lam, int mode) {
    shoot_res_t res;
    int i;
    int N = cfg->num_cells;
    int64_t r_num = 1;
    int64_t r_den = 2;
    /* Common denominator for x_i = (x0_num + i * step_num) / den, h = step_num / den */
    int64_t den = 2 * cfg->b_den * (int64_t)N;
    int64_t x0_num = cfg->b_den * (int64_t)N;              /* r * den */
    int64_t step_num = 2 * cfg->b_num - cfg->b_den;        /* h * den = (b - r) * den / N */
    iv_t h = iv_from_rat(step_num, (uint32_t)den);
    iv_t h2 = iv_mul(h, h);
    iv_t y = iv_from_int(0);
    iv_t yp = iv_from_int(1);
    bigfx_t zero = bigfx_zero();
    int prev_sign = 1; /* y'(r) = 1 > 0 so y(x_1) > 0 initially */
    int sign_changes = 0;

    /* Centrifugal conjugated coefficient c = 4 * j^2 - 1 (numerator over 4 * x^2) */
    int64_t c4 = 4 * (int64_t)cfg->j * (int64_t)cfg->j - 1;
    if (cfg->flip_v_sign) {
        c4 = -c4;
    }

    res.valid = 0;
    res.sign_changes = 0;
    res.y_end = y;
    res.yp_end = yp;
    (void)r_num;
    (void)r_den;

    for (i = 0; i < N; ++i) {
        int64_t xi_num = x0_num + (int64_t)i * step_num;
        int64_t xip1_num = xi_num + step_num;
        /* x_i = xi_num / den. V_j(x) = c4 * den^2 / (4 * x_num^2) */
        int64_t v_num = c4 * den * den;
        uint32_t d_left = (uint32_t)(4 * xi_num * xi_num);
        uint32_t d_right = (uint32_t)(4 * xip1_num * xip1_num);
        iv_t v_left = iv_from_rat(v_num, d_left);
        iv_t v_right = iv_from_rat(v_num, d_right);
        iv_t v_cell;
        iv_t q, z, C, S, hS, qhS, y_next, yp_next;

        if (c4 < 0) {
            /* V_j is increasing on [x_i, x_{i+1}] */
            iv_t vmin = iv_make(v_left.lo, v_left.hi);
            iv_t vmax = iv_make(v_right.lo, v_right.hi);
            if (mode < 0) {
                v_cell = vmin;
            } else if (mode > 0) {
                v_cell = vmax;
            } else {
                v_cell = iv_make(vmin.lo, vmax.hi);
            }
        } else {
            /* V_j is decreasing on [x_i, x_{i+1}] */
            iv_t vmin = iv_make(v_right.lo, v_right.hi);
            iv_t vmax = iv_make(v_left.lo, v_left.hi);
            if (mode < 0) {
                v_cell = vmin;
            } else if (mode > 0) {
                v_cell = vmax;
            } else {
                v_cell = iv_make(vmin.lo, vmax.hi);
            }
        }

        q = iv_sub(lam, v_cell);
        z = iv_mul(q, h2);
        if (!eval_cos_sin_series(z, &C, &S)) {
            return res;
        }
        hS = iv_mul(h, S);
        qhS = iv_mul(q, hS);

        /* y_{i+1} = C*y_i + hS*yp_i; yp_{i+1} = -qhS*y_i + C*yp_i */
        y_next = iv_add(iv_mul(C, y), iv_mul(hS, yp));
        if (cfg->bad_ode_sign) {
            yp_next = iv_add(iv_mul(C, yp), iv_mul(qhS, y));
        } else {
            yp_next = iv_sub(iv_mul(C, yp), iv_mul(qhS, y));
        }
        y = y_next;
        yp = yp_next;

        if (bigfx_cmp(&y.lo, &zero) > 0) {
            if (prev_sign < 0) {
                sign_changes++;
            }
            prev_sign = 1;
        } else if (bigfx_cmp(&y.hi, &zero) < 0) {
            if (prev_sign > 0) {
                sign_changes++;
            }
            prev_sign = -1;
        } else if (i < N - 1) {
            /* Interior grid point straddles zero: fail isolation for clean strict proof */
            return res;
        }
    }

    res.valid = 1;
    res.sign_changes = sign_changes;
    res.y_end = y;
    res.yp_end = yp;
    return res;
}

/*
 * Certify a dyadic bracket [lo_m / 2^16, hi_m / 2^16] containing the FIRST eigenvalue L_j(0; b).
 * Proves:
 *   1. At lam_lo (mode = -1, using V_min): valid == 1, sign_changes == 0, y(b) > 0.
 *      Since C > 0 and S > 0 on every cell, phase advance < pi/2 per cell, so 0 zeros
 *      in (r, b] implies lam_lo < lam_{j,1}(V_min) <= L_j(0; b).
 *   2. At lam_hi (mode = +1, using V_max): valid == 1, sign_changes == 1, y(b) < 0.
 *      With phase advance < pi/2 per cell, exactly 1 zero in (r, b) and y(b) < 0 implies
 *      L_j(0; b) <= lam_{j,1}(V_max) < lam_hi < lam_{j,2}(V_max).
 */
static int certify_bracket(const cfg_t *cfg, int64_t lo_num, uint32_t lo_den,
                           int64_t hi_num, uint32_t hi_den) {
    bigfx_t zero = bigfx_zero();
    iv_t lam_lo = iv_from_rat(lo_num, lo_den);
    iv_t lam_hi = iv_from_rat(hi_num, hi_den);
    shoot_res_t r_lo = shoot_annulus(cfg, lam_lo, -1);
    shoot_res_t r_hi = shoot_annulus(cfg, lam_hi, +1);

    if (!r_lo.valid || r_lo.sign_changes != 0 || bigfx_cmp(&r_lo.y_end.lo, &zero) <= 0) {
        return 0;
    }
    if (!r_hi.valid || r_hi.sign_changes != 1 || bigfx_cmp(&r_hi.y_end.hi, &zero) >= 0) {
        return 0;
    }
    return 1;
}

/*
 * Exact integer cross-product check for ratio disjointness:
 *   [L1(b1) / L0(b1)]_hi < [L1(b2) / L0(b2)]_lo
 * i.e. (hi1_n/D) / (lo0_n/D) < (lo1_m/D) / (hi0_m/D)
 * <=> hi1_n * hi0_m < lo1_m * lo0_n (using exact uint64_t integer products).
 */
static int ratio_strictly_less(uint64_t l1_hi_a, uint64_t l0_lo_a,
                               uint64_t l1_lo_b, uint64_t l0_hi_b) {
    return (l1_hi_a * l0_hi_b) < (l1_lo_b * l0_lo_a);
}

static int run_selftest(void) {
    int controls_passed = 0;
    int mutants_rejected = 0;
    const uint32_t D = 1024U;
    /* Nominal exact-integer brackets (num / 1024):
     * b=3/4: L0 in [161000, 161080]/1024 = [157.22656, 157.30469] (exact 157.2633986)
     *        L1 in [163660, 163750]/1024 = [159.82422, 159.91211] (exact 159.8642578)
     * b=1:   L0 in [39920,  39980]/1024  = [38.98438,  39.04297]  (exact 39.0132885)
     *        L1 in [41820,  41890]/1024  = [40.83984,  40.90820]  (exact 40.8724534)
     */
    const uint64_t b34_l0_lo = 161000ULL, b34_l0_hi = 161080ULL;
    const uint64_t b34_l1_lo = 163660ULL, b34_l1_hi = 163750ULL;
    const uint64_t b1_l0_lo = 39920ULL, b1_l0_hi = 39980ULL;
    const uint64_t b1_l1_lo = 41820ULL, b1_l1_hi = 41890ULL;

    cfg_t c34_0 = {0, 128, 3, 4, 0, 0};
    cfg_t c34_1 = {1, 128, 3, 4, 0, 0};
    cfg_t c1_0 = {0, 256, 1, 1, 0, 0};
    cfg_t c1_1 = {1, 256, 1, 1, 0, 0};

    /* Controls 1..4: all 4 valid eigenvalue brackets */
    if (certify_bracket(&c34_0, (int64_t)b34_l0_lo, D, (int64_t)b34_l0_hi, D)) {
        controls_passed++;
    }
    if (certify_bracket(&c34_1, (int64_t)b34_l1_lo, D, (int64_t)b34_l1_hi, D)) {
        controls_passed++;
    }
    if (certify_bracket(&c1_0, (int64_t)b1_l0_lo, D, (int64_t)b1_l0_hi, D)) {
        controls_passed++;
    }
    if (certify_bracket(&c1_1, (int64_t)b1_l1_lo, D, (int64_t)b1_l1_hi, D)) {
        controls_passed++;
    }
    /* Control 5: cross-product disjointness (b=3/4 < b=1) */
    if (ratio_strictly_less(b34_l1_hi, b34_l0_lo, b1_l1_lo, b1_l0_hi)) {
        controls_passed++;
    }
    /* Control 6: signed directed rounding & 6-limb carry-borrow sanity */
    {
        bigfx_t third_lo = bigfx_from_rat_dir(-1, 3U, -1);
        bigfx_t third_hi = bigfx_from_rat_dir(-1, 3U, +1);
        bigfx_t three = bigfx_from_rat_dir(3, 1U, -1);
        bigfx_t neg_one = bigfx_from_rat_dir(-1, 1U, -1);
        bigfx_t p_lo = bigfx_mul_dir(&third_lo, &three, -1);
        bigfx_t p_hi = bigfx_mul_dir(&third_hi, &three, +1);
        if (bigfx_cmp(&third_lo, &third_hi) < 0 &&
            bigfx_cmp(&p_lo, &neg_one) <= 0 &&
            bigfx_cmp(&p_hi, &neg_one) >= 0) {
            controls_passed++;
        }
    }

    /* Mutant 1: wrong sign of -1/4 in V_0 on b=1 (flip_v_sign = 1) */
    {
        cfg_t m1 = c1_0;
        m1.flip_v_sign = 1;
        if (!certify_bracket(&m1, (int64_t)b1_l0_lo, D, (int64_t)b1_l0_hi, D)) {
            mutants_rejected++;
        }
    }
    /* Mutant 2: wrong sign of +3/4 in V_1 on b=1 (flip_v_sign = 1) */
    {
        cfg_t m2 = c1_1;
        m2.flip_v_sign = 1;
        if (!certify_bracket(&m2, (int64_t)b1_l1_lo, D, (int64_t)b1_l1_hi, D)) {
            mutants_rejected++;
        }
    }
    /* Mutant 3: swapped sectors j=0 <-> j=1 on b=3/4 */
    if (!certify_bracket(&c34_0, (int64_t)b34_l1_lo, D, (int64_t)b34_l1_hi, D)) {
        mutants_rejected++;
    }
    /* Mutant 4: reversed outer-radius ratio ordering (b=1 < b=3/4) */
    if (!ratio_strictly_less(b1_l1_hi, b1_l0_lo, b34_l1_lo, b34_l0_hi)) {
        mutants_rejected++;
    }
    /* Mutant 5: wrong Sturm-Liouville sign (+qhS instead of -qhS in transfer matrix) */
    {
        cfg_t m5 = c1_1;
        m5.bad_ode_sign = 1;
        if (!certify_bracket(&m5, (int64_t)b1_l1_lo, D, (int64_t)b1_l1_hi, D)) {
            mutants_rejected++;
        }
    }

    printf("SELFTEST SUMMARY: controls_passed=%d/6 mutants_rejected=%d/5\n",
           controls_passed, mutants_rejected);
    if (controls_passed != 6) {
        fprintf(stderr, "SELFTEST FAIL: control check failed (%d/6)\n", controls_passed);
        return 1;
    }
    if (mutants_rejected != 5) {
        fprintf(stderr, "SELFTEST FAIL: mutant rejection failed (%d/5)\n", mutants_rejected);
        return 1;
    }
    return 0;
}

/* Bisect using shoot_annulus to find a tight certified bracket [lo, hi] in integer/D units. */
static int find_tight_bracket(const cfg_t *cfg, int64_t init_lo, int64_t init_hi,
                              uint32_t den, int64_t *out_lo, int64_t *out_hi) {
    bigfx_t zero = bigfx_zero();
    int64_t a = init_lo;
    int64_t b = init_hi;
    /* Find lower bound using mode = -1 (V_min) */
    {
        int64_t lo = a, hi = b;
        while (hi - lo > 1) {
            int64_t mid = lo + (hi - lo) / 2;
            shoot_res_t r = shoot_annulus(cfg, iv_from_rat(mid, den), -1);
            if (r.valid && r.sign_changes == 0 && bigfx_cmp(&r.y_end.lo, &zero) > 0) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        *out_lo = lo;
    }
    /* Find upper bound using mode = +1 (V_max) */
    {
        int64_t lo = a, hi = b;
        while (hi - lo > 1) {
            int64_t mid = lo + (hi - lo) / 2;
            shoot_res_t r = shoot_annulus(cfg, iv_from_rat(mid, den), +1);
            if (r.valid && r.sign_changes == 1 && bigfx_cmp(&r.y_end.hi, &zero) < 0) {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        *out_hi = hi;
    }
    return certify_bracket(cfg, *out_lo, den, *out_hi, den);
}

int main(int argc, char **argv) {
    const uint32_t D = 65536U; /* 2^-16 resolution */
    int64_t lo34_0 = 0, hi34_0 = 0, lo34_1 = 0, hi34_1 = 0;
    int64_t lo1_0 = 0, hi1_0 = 0, lo1_1 = 0, hi1_1 = 0;
    cfg_t c34_0 = {0, 128, 3, 4, 0, 0};
    cfg_t c34_1 = {1, 128, 3, 4, 0, 0};
    cfg_t c1_0 = {0, 256, 1, 1, 0, 0};
    cfg_t c1_1 = {1, 256, 1, 1, 0, 0};
    uint64_t lhs, rhs;

    if (argc > 1 && strcmp(argv[1], "--selftest") == 0) {
        return run_selftest();
    }

    printf("=== ZERO-LIBM C99 DYADIC INTERVAL CERTIFIER (r = 1/2) ===\n");
    printf("Arithmetic: 6-limb 192-bit fixed-point (96 fractional bits), exact directed rounding\n");

    /* Window search strictly inside constant-potential k=1 bands */
    if (!find_tight_bracket(&c34_0, 156 * (int64_t)D, 158 * (int64_t)D, D, &lo34_0, &hi34_0) ||
        !find_tight_bracket(&c34_1, 159 * (int64_t)D, 161 * (int64_t)D, D, &lo34_1, &hi34_1) ||
        !find_tight_bracket(&c1_0, 38 * (int64_t)D, 40 * (int64_t)D, D, &lo1_0, &hi1_0) ||
        !find_tight_bracket(&c1_1, 40 * (int64_t)D, 43 * (int64_t)D, D, &lo1_1, &hi1_1)) {
        fprintf(stderr, "FAIL: eigenvalue bracket certification failed\n");
        return 1;
    }

    {
        struct {
            const char *label;
            int64_t lo;
            int64_t hi;
        } rows[4] = {
            {"b=3/4, j=0 (N=128)", lo34_0, hi34_0},
            {"b=3/4, j=1 (N=128)", lo34_1, hi34_1},
            {"b=1,   j=0 (N=256)", lo1_0, hi1_0},
            {"b=1,   j=1 (N=256)", lo1_1, hi1_1},
        };
        int idx;
        for (idx = 0; idx < 4; ++idx) {
            bigfx_t blo = bigfx_from_rat_dir(rows[idx].lo, D, -1);
            bigfx_t bhi = bigfx_from_rat_dir(rows[idx].hi, D, +1);
            printf("  %s: L in [%lld/%u, %lld/%u] = [",
                   rows[idx].label, (long long)rows[idx].lo, D, (long long)rows[idx].hi, D);
            bigfx_print_dec(&blo, -1);
            printf(", ");
            bigfx_print_dec(&bhi, +1);
            printf("]\n");
        }
    }

    /* Certify [L1/L0](b=3/4) < [L1/L0](b=1) by exact uint64_t cross-product */
    lhs = (uint64_t)hi34_1 * (uint64_t)hi1_0;
    rhs = (uint64_t)lo1_1 * (uint64_t)lo34_0;
    if (!(lhs < rhs)) {
        fprintf(stderr, "FAIL: cross-product disjointness failed\n");
        return 1;
    }

    {
        bigfx_t r34_lo = bigfx_from_rat_dir(lo34_1, (uint32_t)hi34_0, -1);
        bigfx_t r34_hi = bigfx_from_rat_dir(hi34_1, (uint32_t)lo34_0, +1);
        bigfx_t r1_lo = bigfx_from_rat_dir(lo1_1, (uint32_t)hi1_0, -1);
        bigfx_t r1_hi = bigfx_from_rat_dir(hi1_1, (uint32_t)lo1_0, +1);
        printf("Ratio b=3/4: [");
        bigfx_print_dec(&r34_lo, -1);
        printf(", ");
        bigfx_print_dec(&r34_hi, +1);
        printf("]\n");
        printf("Ratio b=1:   [");
        bigfx_print_dec(&r1_lo, -1);
        printf(", ");
        bigfx_print_dec(&r1_hi, +1);
        printf("]\n");
    }
    printf("Exact integer cross-product: %llu * %llu = %llu < %llu * %llu = %llu (STRICT PASS)\n",
           (unsigned long long)hi34_1, (unsigned long long)hi1_0, (unsigned long long)lhs,
           (unsigned long long)lo1_1, (unsigned long long)lo34_0, (unsigned long long)rhs);
    printf("C99 CERTIFIER OK\n");
    return 0;
}
