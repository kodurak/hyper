#ifndef FACTORIAL_H
#define FACTORIAL_H

// -----------------------------------------------------------------------------
//
// factorial.h - 1.0.0
// Copyright (C) 2026
//
// The factorial zoo: ordinary, double, hyper-, super-, expost-, rising,
// torian, FAQ, bouncing and mixed factorials, fibonorials and primorials,
// with continuous interpolation and complex-plane extensions.
//
// -----------------------------------------------------------------------------
//
// MIT License
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
// copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included in
// all copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
// SOFTWARE.
//
// -----------------------------------------------------------------------------
//
// Include prime.h before this header to enable the primorial functions.
//
// -----------------------------------------------------------------------------

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>

#include "hyper.h"

static inline bool fac_zero_residue(long double value, long double n, long double k, long double amount)
{
    long double scale = fabsl(n) + fabsl(k * amount);
    return value <= 4.0L * LDBL_EPSILON * scale;
}

// Fibonacci / fibonorial ------------------------------------------------------------------------------------------------------

// Fast doubling: (F(n), F(n+1)) from (F(n/2), F(n/2+1)) via
//   F(2k) = F(k)·(2·F(k+1) − F(k)),   F(2k+1) = F(k)² + F(k+1)².
// All intermediates stay at or below F(n+1), so integer results are exact
// while they fit the long double mantissa: n <= 93 on the 80-bit extended
// type, n <= 78 on binary64 long double.
static inline void fib_pair(uint64_t n, long double* f_n, long double* f_n1)
{
    if (n == 0)
    {
        *f_n = 0.0L;
        *f_n1 = 1.0L;
        return;
    }
    long double a = 0.0L;
    long double b = 0.0L;
    fib_pair(n >> 1, &a, &b);
    long double even = a * ((b + b) - a); // F(2k)
    long double odd = fmal(a, a, b * b);  // F(2k+1)
    if ((n & 1) != 0)
    {
        *f_n = odd;
        *f_n1 = even + odd;
    }
    else
    {
        *f_n = even;
        *f_n1 = odd;
    }
}

static inline long double fib(long double x)
{
    if (isnan(x)) return NAN;
    if (isinf(x)) return (x > 0) ? INFINITY : NAN;

    if (x == floorl(x))
    {
        // Integer argument: exact fast doubling. Binet's formula would drift
        // by more than half an ulp once F(x) approaches the mantissa limit,
        // because the rounded golden-ratio constant is amplified by powl.
        // F(1476) is the last Fibonacci number that fits binary64, the
        // smallest long double any C implementation offers in practice, so
        // below that the doubling intermediates cannot overflow. Beyond it,
        // derive the overflow point from the type's actual range via
        // F(n) ~ phi^n / sqrt(5). The short-circuit also keeps the recursion
        // away from the inf-inf NaNs that a fully overflowed pair would feed
        // into the next doubling level.
        long double ax = fabsl(x);
        long double limit = 1477.0L;
        if ((ax >= limit) && (ax < 23602.0L))
        {
            limit = (logl(LDBL_MAX) + 0.5L * logl(5.0L)) / logl(1.61803398874989484820458683436563812L);
        }
        if (ax < limit)
        {
            uint64_t m = (uint64_t)ax;
            long double f = 0.0L;
            long double f1 = 0.0L;
            fib_pair(m, &f, &f1);
            // Reflection: F(-m) = (-1)^(m+1) · F(m).
            if ((x < 0.0L) && ((m % 2) == 0)) return -f;
            return f;
        }
        if (x > 0.0L) return INFINITY;
        // Every representable integer >= 2^64 is even, so huge negative
        // arguments always take the negative branch of the reflection.
        return ((ax < 18446744073709551616.0L) && ((((uint64_t)ax) % 2) == 1)) ? INFINITY : -INFINITY;
    }

    // Fractional argument: Binet's formula, continued off the integers.
    long double r = (powl(1.61803398874989484820458683436563812L, x) -
                     cosl(3.14159265358979323846264338327950288L * x) * powl(1.61803398874989484820458683436563812L, -x)) *
                    0.447213595499957939281834733746255247L;
    return r;
}

static inline long double fibonorial(long double x)
{
    if (isnan(x)) return NAN;
    if (x <= 2.0L) return 1.0L;
    if (isinf(x)) return INFINITY;

    long double ans = 1.0L;
    for (; x > 2.0L; x -= 1.0L)
    {
        ans *= fib(x);
        if (isinf(ans)) return INFINITY;
    }
    return ans;
}

// Multifactorial --------------------------------------------------------------------------------------------------------------

static inline long double fac_log(long double n, long double amount, long double level)
{
    if (isnan(n) || isnan(amount) || isnan(level) || amount <= 0.0L || isfinite(amount) == false) return NAN;
    if (level <= 0.0L && amount == 1.0L && n > -1.0L) return lgammal(n + 1.0L);
    if (n <= 0.0L) return 0.0L;
    if (isfinite(n) == false) return INFINITY;

    long double steps_f = floorl(n / amount);
    if (isfinite(steps_f) == false || steps_f > 100000.0L) return INFINITY;
    uint64_t steps = (uint64_t)steps_f;
    long double sum = 0.0L;
    for (uint64_t k = 0; k <= steps; ++k)
    {
        long double i = n - (long double)k * amount;
        if (fac_zero_residue(i, n, (long double)k, amount)) break;
        sum += (level <= 0.0L) ? logl(i) : fac_log(i, amount, level - 1.0L);
        if (isinf(sum)) return INFINITY;
    }
    return sum;
}

static inline long double fac(long double n, long double amount, long double level)
{
    if (isnan(n) || isnan(amount) || isnan(level)) return NAN;
    if (amount <= 0.0L || isfinite(amount) == false) return NAN;
    if (level <= 0.0L && amount == 1.0L && n > -1.0L) return tgammal(n + 1.0L);
    if (n <= 0.0L) return 1.0L;
    if (isinf(n)) return INFINITY;
    if (level < 0.0L) level = 0.0L;
    if (level > 1000.0L) level = 1000.0L;

    long double lvl = floorl(level);
    long double frac = level - lvl;
    if (frac > 4.0L * LDBL_EPSILON)
    {
        long double lo = fac(n, amount, lvl);
        long double hi = fac(n, amount, lvl + 1.0L);
        if (isnan(lo) || isnan(hi)) return NAN;
        if (lo == hi) return lo;
        if (lo <= 0.0L || hi <= 0.0L) return NAN;
        if (isinf(lo) || isinf(hi))
        {
            long double L0 = fac_log(n, amount, lvl);
            long double L1 = fac_log(n, amount, lvl + 1.0L);
            long double L = (1.0L - frac) * L0 + frac * L1;
            return (L > logl(LDBL_MAX)) ? INFINITY : expl(L);
        }
        return lo * powl(hi / lo, frac);
    }

    long double steps_f = floorl(n / amount);
    if (isfinite(steps_f) == false || steps_f > 100000.0L) return INFINITY;
    uint64_t steps = (uint64_t)steps_f;
    long double product = 1.0L;
    for (uint64_t k = 0; k <= steps; ++k)
    {
        long double i = n - (long double)k * amount;
        if (fac_zero_residue(i, n, (long double)k, amount)) break;
        long double factor = (lvl <= 0.0L) ? i : fac(i, amount, lvl - 1.0L);
        if (isnan(factor)) return NAN;
        product *= factor;
        if (isinf(product)) return INFINITY;
        if (product == 0.0L) return 0.0L;
    }
    return product;
}

// Hyperfactorial --------------------------------------------------------------------------------------------------------------

static inline long double hfac_log(long double x)
{
    if (isnan(x) || x < -1.0L) return NAN;
    if (x == -1.0L) return 0.0L;
    if (isinf(x)) return INFINITY;

    long double shift = 0.0L;
    while (x < 32.0L)
    {
        x += 1.0L;
        shift += x * logl(x);
    }

    long double r = 1.0L / (x * x);
    r = r * (1.0L / 720 + r * (-1.0L / 5040 + r * (1.0L / 10080 + r * (-1.0L / 9504))));
    return (x * x * 0.5L + x * 0.5L + 1.0L / 12) * logl(x) - x * x * 0.25L + 0.248754477033784262547252993576113947L + r -
           shift;
}

static inline long double hfac(long double x)
{
    if (isnan(x) || x < -1.0L) return NAN;
    if (isinf(x)) return INFINITY;

    if (x >= 0.0L && x == floorl(x) && x <= 100000.0L)
    {
        long double product = 1.0L;
        for (long double k = 2.0L; k <= x; k += 1.0L)
        {
            product *= powl(k, k);
            if (isinf(product)) return INFINITY;
        }
        return product;
    }

    long double L = hfac_log(x);
    return (L > logl(LDBL_MAX)) ? INFINITY : expl(L);
}

static inline long double expostfacto_base(long double x)
{
    if (isnan(x) || x <= 0.0L) return NAN;
    if (isinf(x)) return INFINITY;
    if (x <= 1.0L) return powl(x, x - 1.0L);
    if (x <= 2.0L) return powl(2.0L, x - 1.0L);
    return 2.0L * powl(4.5L, x - 2.0L);
}

static inline long double expostfacto(long double x)
{
    if (isnan(x) || x <= 0.0L) return NAN;
    if (isinf(x)) return INFINITY;
    if (x <= 3.0L)
    {
        if (x <= 1.0L) return powl(x, x - 1.0L);
        if (x <= 2.0L) return powl(2.0L, x - 1.0L);
        return 2.0L * powl(4.5L, x - 2.0L);
    }
    if (x >= 4.0L) return INFINITY;
    long double prev = expostfacto_base(x - 1.0L);
    if (isfinite(prev) == false) return INFINITY;
    long double eta = tgammal(prev) + 1.0L;
    if (isfinite(eta) == false) return INFINITY;
    long double r = powl(x, eta);
    return (isfinite(r) && r < LDBL_MAX) ? r : INFINITY;
}

#ifdef PRIME_H

static inline long double primorial(long double x)
{
    if (isnan(x) || x < 0.0L) return NAN;
    if (isinf(x)) return INFINITY;
    if (x < 2.0L) return 1.0L;

    if (x == floorl(x))
    {
        uint32_t n = (uint32_t)x;
        uint32_t c = 0;
        const uint32_t* primes = cached_primes(n, &c);
        if (primes == NULL) return NAN;
        long double prod = 1.0L;
        for (uint32_t i = 0; i < c; ++i)
        {
            prod *= (long double)primes[i];
            if (isinf(prod)) return INFINITY;
        }
        return prod;
    }

    long double frac = x - floorl(x);
    uint32_t n0 = (uint32_t)floorl(x);

    uint32_t c0 = 0;
    const uint32_t* p0 = cached_primes(n0, &c0);
    long double lo = 1.0L;
    for (uint32_t i = 0; i < c0; ++i)
    {
        lo *= (long double)p0[i];
        if (isinf(lo)) return INFINITY;
    }

    uint32_t c1 = 0;
    const uint32_t* p1 = cached_primes(n0 + 1, &c1);
    long double hi = lo;
    for (uint32_t i = c0; i < c1; ++i)
    {
        hi *= (long double)p1[i];
        if (isinf(hi)) return INFINITY;
    }

    if (lo <= 0.0L || hi <= 0.0L) return NAN;
    return lo * powl(hi / lo, frac);
}

static inline bool primorial_overflows(uint64_t n)
{
    if (n < 2) return false;
    long double ln_n = logl((long double)n);
    long double ln_prod = (long double)n * ln_n - (long double)n;
    return ln_prod > logl(LDBL_MAX);
}

static inline long double semi_primorial(long double x)
{
    if (isnan(x) || x < 0.0L) return NAN;
    if (isinf(x)) return INFINITY;
    if (x < 1.0L) return 1.0L;

    uint64_t n0 = (uint64_t)floorl(x);
    long double frac = x - (long double)n0;

    if (primorial_overflows(n0 + 1)) return INFINITY;

    uint64_t need = n0 + 1;
    uint64_t bound = nth_prime_upper(need);
    if (bound > (uint64_t)UINT32_MAX) return NAN;
    uint32_t c = 0;
    const uint32_t* primes = cached_primes((uint32_t)bound, &c);
    if (primes == NULL || c < need) return NAN;

    long double lo = 1.0L;
    for (uint64_t i = 0; i < n0; ++i)
    {
        lo *= (long double)primes[i];
        if (isinf(lo)) return INFINITY;
    }

    if (frac <= 4.0L * LDBL_EPSILON) return lo;
    long double hi = lo * (long double)primes[n0];
    if (isinf(hi)) return INFINITY;
    return lo * powl(hi / lo, frac);
}

#endif // PRIME_H

static inline long double risingfac(long double x, long double n)
{
    if (isnan(x) || isnan(n) || n < 0.0L) return NAN;
    if (n == 0.0L) return 1.0L;
    if (x == 0.0L) return 0.0L;
    if (isinf(x) || isinf(n)) return INFINITY;
    if (n == 1.0L) return x;
    if (n == 2.0L) return x * x + x;
    return tgammal(x + n) / tgammal(x);
}

static inline long double torian(long double x, long double n)
{
    if (isnan(x) || isnan(n) || x < 0.0L || n < 0.0L) return NAN;
    if (n == 0.0L) return 0.0L;
    if (isinf(x) || isinf(n)) return INFINITY;

    return expl(lgammal(n + x + 1.0L) - lgammal(n) - lgammal(x + 2.0L));
}

static inline long double faq(long double n, long double q)
{
    if (isnan(n) || isnan(q) || n < 0.0L) return NAN;
    if (isinf(n)) return INFINITY;
    if (n == 0.0L || n == 1.0L) return 1.0L;
    if (q == 1.0L) return tgammal(n + 1.0L);
    if (q == 0.0L) return 1.0L;
    if (q < 0.0L) return NAN;

    long double ans = 1.0L;

    for (long double k = 1.0L; k <= n; k += 1.0L)
    {
        ans *= (1.0L - powl(q, k)) / (1.0L - q);
    }
    return ans;
}

static inline long double bouncingfac(long double n)
{
    if (isnan(n) || n < 0.0L || floorl(n) != n) return NAN;
    if (isinf(n)) return INFINITY;
    if (n == 0.0L || n == 1.0L) return 1.0L;

    long double ans = 1.0L;
    long double fact = 1.0L;

    for (long double i = 1.0L; i <= n; i += 1.0L) ans *= i;
    for (long double i = 1.0L; i < n; i += 1.0L)
    {
        fact *= i;
        if (i >= 2.0L) ans *= fact * fact;
    }

    return ans;
}

static inline long double mixedfac(long double n)
{
    if (isnan(n) || isinf(n)) return n;
    long double ans = 1.0L;
    for (long double i = 1.0L; i < n; i += 1.0L)
    {
        ans = hyper(ans, i + 1.0L, i - 1.0L);
    }
    return ans;
}

// Complex plane extensions ----------------------------------------------------------------------------------------------------

typedef struct {
    long double re;
    long double im;
} cplx_t;

static inline cplx_t cx_mul(cplx_t a, cplx_t b)
{
    return (cplx_t){ a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re };
}
static inline cplx_t cx_add(cplx_t a, cplx_t b)
{
    return (cplx_t){ a.re + b.re, a.im + b.im };
}
static inline cplx_t cx_sub(cplx_t a, cplx_t b)
{
    return (cplx_t){ a.re - b.re, a.im - b.im };
}
static inline cplx_t cx_scale(cplx_t a, long double s)
{
    return (cplx_t){ a.re * s, a.im * s };
}
static inline cplx_t cx_exp(cplx_t a)
{
    long double k = expl(a.re);
    return (cplx_t){ k * cosl(a.im), k * sinl(a.im) };
}
static inline cplx_t cx_log(cplx_t a)
{
    if (isnan(a.re) || isnan(a.im)) return (cplx_t){ NAN, NAN };
    if (isinf(a.re) || isinf(a.im)) return (cplx_t){ INFINITY, 0.0L };
    long double r = hypotl(a.re, a.im);
    if (r == 0.0L) return (cplx_t){ -INFINITY, NAN };
    return (cplx_t){ logl(r), atan2l(a.im, a.re) };
}
static inline cplx_t cx_pow(cplx_t a, cplx_t b)
{
    return cx_exp(cx_mul(b, cx_log(a)));
}
static inline cplx_t cx_cos(cplx_t a)
{
    return (cplx_t){ cosl(a.re) * coshl(a.im), -sinl(a.re) * sinhl(a.im) };
}
static inline cplx_t cx_sin(cplx_t a)
{
    return (cplx_t){ sinl(a.re) * coshl(a.im), cosl(a.re) * sinhl(a.im) };
}
static inline cplx_t cx_div(cplx_t a, cplx_t b)
{
    long double d = b.re * b.re + b.im * b.im;
    if (d == 0.0L) return (cplx_t){ NAN, NAN };
    return (cplx_t){ (a.re * b.re + a.im * b.im) / d, (a.im * b.re - a.re * b.im) / d };
}

static inline cplx_t lngamma_c(cplx_t z)
{
    if (isnan(z.re) || isnan(z.im)) return (cplx_t){ NAN, NAN };
    if (z.re > 1.0e15L && z.im == 0.0L) return (cplx_t){ z.re * logl(z.re) - z.re + 0.9189385332046727417803297L, 0.0L };
    if (z.re < 0.5L)
    {
        cplx_t pz = (cplx_t){ 3.14159265358979323846264338327950288L * z.re, 3.14159265358979323846264338327950288L * z.im };
        cplx_t s = cx_sin(pz);
        if (isnan(s.re) || isnan(s.im) || (s.re == 0.0L && s.im == 0.0L)) return (cplx_t){ NAN, NAN };
        cplx_t ls = cx_log(s);
        cplx_t one = (cplx_t){ 1.0L - z.re, -z.im };
        cplx_t other = lngamma_c(one);
        return (cplx_t){ logl(3.14159265358979323846264338327950288L) - ls.re - other.re, -ls.im - other.im };
    }
    cplx_t acc = (cplx_t){ 0.0L, 0.0L };
    while (z.re < 8.0L)
    {
        cplx_t l = cx_log(z);
        acc.re -= l.re;
        acc.im -= l.im;
        z.re += 1.0L;
    }
    cplx_t lz = cx_log(z);
    cplx_t w = (cplx_t){ z.re - 0.5L, z.im };
    cplx_t t = cx_mul(w, lz);
    t.re -= z.re;
    t.im -= z.im;
    t.re += 0.9189385332046727417803297L;
    cplx_t zz = cx_mul(z, z);
    cplx_t z3 = cx_mul(zz, z);
    cplx_t z5 = cx_mul(z3, zz);
    cplx_t t1 = cx_div((cplx_t){ 1.0L / 12.0L, 0.0L }, z);
    cplx_t t2 = cx_div((cplx_t){ -1.0L / 360.0L, 0.0L }, z3);
    cplx_t t3 = cx_div((cplx_t){ 1.0L / 1260.0L, 0.0L }, z5);
    t.re += t1.re + t2.re + t3.re;
    t.im += t1.im + t2.im + t3.im;
    return (cplx_t){ t.re + acc.re, t.im + acc.im };
}

static inline cplx_t tgamma_c(cplx_t z)
{
    if (isnan(z.re) || isnan(z.im)) return (cplx_t){ NAN, NAN };
    cplx_t l = lngamma_c(z);
    if (isnan(l.re) || isnan(l.im)) return (cplx_t){ NAN, NAN };
    cplx_t g = cx_exp(l);
    if (isinf(g.re) || isinf(g.im)) return (cplx_t){ INFINITY, 0.0L };
    return g;
}

static inline cplx_t expostfacto_c_impl(cplx_t z, int32_t depth)
{
    if (isnan(z.re) || isnan(z.im)) return (cplx_t){ NAN, NAN };
    if (isinf(z.re) || isinf(z.im)) return (cplx_t){ INFINITY, 0.0L };
    if (z.im == 0.0L && z.re <= 0.0L) return (cplx_t){ NAN, NAN };
    if (z.im == 0.0L && z.re <= 3.0L) return (cplx_t){ expostfacto(z.re), 0.0L };
    if (z.im == 0.0L && z.re >= 4.0L) return (cplx_t){ INFINITY, 0.0L };
    if (z.re <= 1.0L) return z;
    if (z.re >= 4.0L) return (cplx_t){ INFINITY, 0.0L };
    if (depth > 128) return (cplx_t){ INFINITY, 0.0L };
    cplx_t prev = (cplx_t){ z.re - 1.0L, z.im };
    cplx_t pv = expostfacto_c_impl(prev, depth + 1);
    if (isnan(pv.re) || isnan(pv.im)) return (cplx_t){ NAN, NAN };
    if (isinf(pv.re) || isinf(pv.im)) return (cplx_t){ INFINITY, 0.0L };
    cplx_t one = (cplx_t){ 1.0L, 0.0L };
    cplx_t g = tgamma_c(cx_add(pv, one));
    if (isnan(g.re) || isnan(g.im)) return (cplx_t){ NAN, NAN };
    if (isinf(g.re) || isinf(g.im)) return (cplx_t){ INFINITY, 0.0L };
    cplx_t res = cx_pow(z, g);
    if (isnan(res.re) || isnan(res.im)) return (cplx_t){ NAN, NAN };
    if (isinf(res.re) || isinf(res.im)) return (cplx_t){ INFINITY, 0.0L };
    return res;
}
static inline cplx_t expostfacto_c(cplx_t z)
{
    return expostfacto_c_impl(z, 0);
}

static inline cplx_t risingfac_c(cplx_t x, cplx_t n)
{
    if (isnan(x.re) || isnan(x.im) || isnan(n.re) || isnan(n.im)) return (cplx_t){ NAN, NAN };
    if (n.re == 0.0L && n.im == 0.0L) return (cplx_t){ 1.0L, 0.0L };
    cplx_t a = tgamma_c(cx_add(x, n));
    cplx_t b = tgamma_c(x);
    if (isnan(a.re) || isnan(a.im) || isnan(b.re) || isnan(b.im)) return (cplx_t){ NAN, NAN };
    if (isinf(a.re) || isinf(a.im)) return (cplx_t){ INFINITY, 0.0L };
    return cx_div(a, b);
}

static inline cplx_t torian_c(cplx_t x, cplx_t n)
{
    if (isnan(x.re) || isnan(x.im) || isnan(n.re) || isnan(n.im)) return (cplx_t){ NAN, NAN };
    if (n.re == 0.0L && n.im == 0.0L) return (cplx_t){ 0.0L, 0.0L };
    cplx_t a = lngamma_c(cx_add(cx_add(n, x), (cplx_t){ 1.0L, 0.0L }));
    cplx_t b = lngamma_c(n);
    cplx_t c = lngamma_c(cx_add(x, (cplx_t){ 2.0L, 0.0L }));
    if (isnan(a.re) || isnan(a.im) || isnan(b.re) || isnan(b.im) || isnan(c.re) || isnan(c.im)) return (cplx_t){ NAN, NAN };
    cplx_t d = (cplx_t){ a.re - b.re - c.re, a.im - b.im - c.im };
    return cx_exp(d);
}

static inline cplx_t faq_c(cplx_t q, long double n)
{
    if (isnan(q.re) || isnan(q.im) || isnan(n) || n < 0.0L) return (cplx_t){ NAN, NAN };
    if (isinf(n)) return (cplx_t){ INFINITY, 0.0L };
    if (n == 0.0L || n == 1.0L) return (cplx_t){ 1.0L, 0.0L };
    if (q.re == 1.0L && q.im == 0.0L)
    {
        long double ans = 1.0L;
        for (long double k = 1.0L; k <= n; k += 1.0L) ans *= k;
        return (cplx_t){ ans, 0.0L };
    }
    if (q.re == 0.0L && q.im == 0.0L) return (cplx_t){ 1.0L, 0.0L };
    cplx_t ans = (cplx_t){ 1.0L, 0.0L };
    cplx_t one = (cplx_t){ 1.0L, 0.0L };
    cplx_t denom = cx_sub(one, q);
    cplx_t lq = cx_log(q);
    for (long double k = 1.0L; k <= n; k += 1.0L)
    {
        cplx_t qk = cx_exp(cx_scale(lq, k));
        cplx_t num = cx_sub(one, qk);
        ans = cx_mul(ans, cx_div(num, denom));
        if (isnan(ans.re) || isnan(ans.im) || isinf(ans.re) || isinf(ans.im))
        {
            return (cplx_t){ isinf(ans.re) ? INFINITY : NAN, 0.0L };
        }
    }
    return ans;
}

static inline cplx_t fib_c(cplx_t z)
{
    if (isnan(z.re) || isnan(z.im)) return (cplx_t){ NAN, NAN };
    if (isinf(z.re) || isinf(z.im)) return (cplx_t){ INFINITY, 0.0L };
    cplx_t pz = cx_pow((cplx_t){ 1.61803398874989484820458683436563812L, 0.0L }, z);
    cplx_t mz =
        cx_cos((cplx_t){ 3.14159265358979323846264338327950288L * z.re, 3.14159265358979323846264338327950288L * z.im });
    cplx_t mn = cx_pow((cplx_t){ 1.61803398874989484820458683436563812L, 0.0L }, cx_scale(z, -1.0L));
    return cx_scale(cx_sub(pz, cx_mul(mz, mn)), 0.447213595499957939281834733746255247L);
}

static inline cplx_t fibonorial_c(cplx_t z)
{
    if (isnan(z.re) || isnan(z.im)) return (cplx_t){ NAN, NAN };
    if (z.im != 0.0L) return (cplx_t){ NAN, NAN };
    if (z.re <= 2.0L) return (cplx_t){ 1.0L, 0.0L };
    if (isinf(z.re)) return (cplx_t){ INFINITY, 0.0L };
    cplx_t ans = (cplx_t){ 1.0L, 0.0L };
    while (z.re > 2.0L)
    {
        cplx_t f = fib_c((cplx_t){ z.re, 0.0L });
        ans = cx_mul(ans, f);
        if (isnan(ans.re) || isnan(ans.im) || isinf(ans.re) || isinf(ans.im))
        {
            return (cplx_t){ isinf(ans.re) ? INFINITY : NAN, 0.0L };
        }
        z.re -= 1.0L;
    }
    return ans;
}

static inline cplx_t cli2(cplx_t w)
{
    long double mag2 = w.re * w.re + w.im * w.im;

    if (mag2 > 0.25L)
    {
        cplx_t one_minus_w = (cplx_t){ 1.0L - w.re, -w.im };
        long double omw_mag2 = one_minus_w.re * one_minus_w.re + one_minus_w.im * one_minus_w.im;

        if (omw_mag2 == 0.0L) return (cplx_t){ 1.64493406684822643647241516664602519L, 0.0L };

        if (omw_mag2 <= 0.25L)
        {
            cplx_t sub = cli2(one_minus_w);
            cplx_t prod = cx_mul(cx_log(w), cx_log(one_minus_w));
            return (cplx_t){ 1.64493406684822643647241516664602519L - sub.re - prod.re, -sub.im - prod.im };
        }

        cplx_t sum = (cplx_t){ 0.0L, 0.0L };
        cplx_t wk = w;
        for (int32_t k = 1; k <= 6000; ++k)
        {
            long double inv_k2 = 1.0L / ((long double)k * (long double)k);
            sum.re += wk.re * inv_k2;
            sum.im += wk.im * inv_k2;
            if (fabsl(wk.re) + fabsl(wk.im) < 1.0e-25L) break;
            wk = cx_mul(wk, w);
        }
        return sum;
    }

    cplx_t sum = (cplx_t){ 0.0L, 0.0L };
    cplx_t wk = w;
    for (int32_t k = 1; k <= 60; ++k)
    {
        long double inv_k2 = 1.0L / ((long double)k * (long double)k);
        sum.re += wk.re * inv_k2;
        sum.im += wk.im * inv_k2;
        if (fabsl(wk.re) + fabsl(wk.im) < 1.0e-21L) break;
        wk = cx_mul(wk, w);
    }
    return sum;
}

static inline cplx_t lnhfac_c(cplx_t z)
{
    if (isnan(z.re) || isnan(z.im)) return (cplx_t){ NAN, NAN };

    if (z.im == 0.0L)
    {
        if (z.re < -1.0L && floorl(z.re) == z.re) return (cplx_t){ INFINITY, 0.0L };
        if (z.re >= -1.0L) return (cplx_t){ hfac_log(z.re), 0.0L };
    }

    // Threshold kept far below LDBL_MAX so the literal stays representable
    // even on platforms where long double is only 64 bits.
    if (fabsl(z.re) > 1.0e300L || fabsl(z.im) > 1.0e300L)
        return (cplx_t){ (fabsl(z.im) > fabsl(z.re)) ? -INFINITY : INFINITY, 0.0L };

    if (z.re < -32.0L)
    {
        long double s = (z.im >= 0.0L) ? 1.0L : -1.0L;
        cplx_t w = (cplx_t){ -z.re - 1.0L, -z.im };
        cplx_t lnh_w = lnhfac_c(w);

        cplx_t z_plus_1 = (cplx_t){ z.re + 1.0L, z.im };
        cplx_t two_z_plus_1 = (cplx_t){ 2.0L * z.re + 1.0L, 2.0L * z.im };
        cplx_t term_gamma = cx_mul(two_z_plus_1, lngamma_c(z_plus_1));

        cplx_t neg_z = (cplx_t){ -z.re, -z.im };
        cplx_t term_log = cx_mul(cx_mul(z, z_plus_1), cx_log(neg_z));

        cplx_t exponent =
            (cplx_t){ -6.28318530717958647692528676655900576L * s * z.im, 6.28318530717958647692528676655900576L * s * z.re };
        cplx_t li2 = cli2(cx_exp(exponent));

        long double inv_2pi = s / 6.28318530717958647692528676655900576L;
        cplx_t term_li2 = (cplx_t){ li2.im * inv_2pi, -li2.re * inv_2pi };

        return (cplx_t){ lnh_w.re + term_gamma.re - term_log.re + term_li2.re + 1.83787706640934548356065947281123528L * z.re,
                         lnh_w.im + term_gamma.im - term_log.im + term_li2.im + 1.83787706640934548356065947281123528L * z.im -
                             s * 0.26179938779914943653855361527329190666L };
    }

    cplx_t shift = (cplx_t){ 0.0L, 0.0L };
    while (z.re < 0.0L || (z.re < 16.0L && (z.re * z.re + z.im * z.im) < 256.0L))
    {
        z.re += 1.0L;
        if (z.re == 0.0L && z.im == 0.0L) continue;
        cplx_t term = cx_mul(z, cx_log(z));
        shift.re += term.re;
        shift.im += term.im;
    }

    cplx_t zz = cx_mul(z, z);
    cplx_t poly = (cplx_t){ 0.5L * (zz.re + z.re) + (1.0L / 12.0L), 0.5L * (zz.im + z.im) };
    cplx_t res = cx_mul(poly, cx_log(z));
    res.re += -0.25L * zz.re + 0.248754477033784262547252993576113947L;
    res.im += -0.25L * zz.im;

    cplx_t inv_z2 = cx_div((cplx_t){ 1.0L, 0.0L }, zz);
    cplx_t r = (cplx_t){ -1.0L / 9504.0L, 0.0L };
    r = cx_add(cx_mul(r, inv_z2), (cplx_t){ 1.0L / 10080.0L, 0.0L });
    r = cx_add(cx_mul(r, inv_z2), (cplx_t){ -1.0L / 5040.0L, 0.0L });
    r = cx_add(cx_mul(r, inv_z2), (cplx_t){ 1.0L / 720.0L, 0.0L });
    r = cx_mul(r, inv_z2);

    return (cplx_t){ res.re + r.re - shift.re, res.im + r.im - shift.im };
}

static inline cplx_t hfac_c(cplx_t z)
{
    if (isnan(z.re) || isnan(z.im)) return (cplx_t){ NAN, NAN };
    if (z.im == 0.0L) return (cplx_t){ hfac(z.re), 0.0L };

    if (fabsl(z.im) > 1000.0L && fabsl(z.re) < fabsl(z.im)) return (cplx_t){ 0.0L, 0.0L };
    if (fabsl(z.re) > 10000.0L) return (cplx_t){ (z.re > 0.0L) ? INFINITY : 0.0L, 0.0L };

    cplx_t l = lnhfac_c(z);
    if (isnan(l.re) || isnan(l.im)) return (cplx_t){ NAN, NAN };
    if (l.re > logl(LDBL_MAX)) return (cplx_t){ INFINITY, 0.0L };
    if (l.re < -logl(LDBL_MAX)) return (cplx_t){ 0.0L, 0.0L };
    return cx_exp(l);
}

#endif // FACTORIAL_H
