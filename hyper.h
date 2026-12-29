#ifndef HYPER_H
#define HYPER_H

// -----------------------------------------------------------------------------
//
// hyper.h - 1.0.0
// Copyright (C) 2026
//
// Knuth up-arrow hyperoperators with logs, roots and complex-plane
// extensions, Conway chained arrow notation, fast-growing functions
// (Ackermann, Graham, Barnes G) and integer sequences (Catalan, Pell, Bell,
// partitions, ...), all evaluated in long double from portable C99.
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

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>
#include <float.h>
#include <math.h>
#include <stdlib.h>

// Helpers ---------------------------------------------------------------------------------------------------------------------

// Iteration-count clamp for the hyper and graham loops. One million inner
// steps cost well under a second; a base that legitimately needs more sits
// in the saddle-node neighbourhood of its neutral fixed point (b ~= e^(1/e)
// for tetration), where the iteration creeps at machine speed and the base
// is indistinguishable from neutral in long double anyway - cutting such
// calls off is deliberate, spinning on them is not.
static inline uint64_t hyper_count(long double w)
{
    if ((w >= 0.0L) == false) return 0;
    return (w >= 1e6L) ? (uint64_t)1e6L : (uint64_t)w;
}

static inline long double hyper_frac(long double base, long double frac)
{
    if (frac <= (4.0L * LDBL_EPSILON)) return 1.0L;
    if ((base > 0.0L) == false || isfinite(base) == false || frac < 0.0L || frac > 1.0L) return NAN;
    long double L = logl(base);
    long double den = 1.0L + L;
    if (fabsl(den) <= 16.0L * LDBL_EPSILON) return 1.0L + frac * (base - 1.0L);
    long double a = (L + L) / den;
    long double b = (base - 1.0L) - a;
    return fmal(fmal(b, frac, a), frac, 1.0L);
}

static inline long double hyper_frac_inv(long double base, long double y)
{
    if (fabsl(y - 1.0L) <= (4.0L * LDBL_EPSILON)) return 0.0L;
    if ((base > 0.0L) == false || isfinite(base) == false || isfinite(y) == false) return NAN;
    long double L = logl(base);
    long double den = 1.0L + L;
    if (fabsl(den) <= 16.0L * LDBL_EPSILON) return (base == 1.0L) ? NAN : (y - 1.0L) / (base - 1.0L);
    long double a = (L + L) / den;
    long double b = (base - 1.0L) - a;
    long double c = y - 1.0L;
    long double disc = fmal(4.0L * b, c, a * a);
    if (disc < 0.0L) return NAN;
    long double denom = a + sqrtl(disc);
    if (denom == 0.0L) return NAN;
    return (c + c) / denom;
}

static inline long double lambert_w(long double z)
{
    if (isnan(z) || z < -0.36787944117144232159552377016146087L) return NAN;
    if (isinf(z)) return INFINITY;

    long double w = (z < 1.0L) ? 0.0L : logl(z);
    for (int32_t i = 0; i < 100; ++i)
    {
        long double e = expl(w);
        long double t = w * e - z;
        long double p = w + 1.0L;
        if (p == 0.0L || e == 0.0L) break;
        long double dt = t / (e * p - 0.5L * (p + 1.0L) * t / p);
        w -= dt;
        if (fabsl(dt) <= (4.0L * LDBL_EPSILON)) break;
    }
    return w;
}

// Core Hyper Functions --------------------------------------------------------------------------------------------------------

static inline long double hyper_log(long double base, long double x, long double arrows);

static inline long double hyper(long double base, long double expo, long double arrows)
{
    if (isnan(base) || isnan(expo) || isnan(arrows)) return NAN;

    long double a_floor = floorl(arrows);
    long double a_frac = arrows - a_floor;
    if (a_frac > (4.0L * LDBL_EPSILON))
    {
        if ((base > 0.0L) == false || isfinite(base) == false) return NAN;
        long double lo = hyper(base, expo, a_floor);
        long double hi = hyper(base, expo, a_floor + 1.0L);
        if (isnan(lo) || isnan(hi)) return NAN;
        if (lo == hi) return lo;
        if (lo <= 0.0L || hi <= 0.0L) return NAN;
        if (isinf(hi)) return INFINITY;
        if (isinf(lo)) return NAN;
        return lo * powl(hi / lo, a_frac);
    }

    if (arrows < 0.0L) return base + powl(expo, arrows + 2.0L);

    if (a_floor > 1000.0L) a_floor = 1000.0L;
    int64_t n = (int64_t)a_floor;
    if (n == 0) return base * expo;
    if (n == 1) return powl(base, expo);

    if (base <= 0.0L)
    {
        if (base == 0.0L && expo >= 0.0L) return (fmodl(fabsl(expo), 2.0L) == 0.0L) ? 1.0L : 0.0L;
        if (base != 0.0L) return NAN;
    }

    if (expo == 0.0L || base == 1.0L) return 1.0L;
    if (fabsl(expo - 1.0L) <= (4.0L * LDBL_EPSILON)) return base;

    if (expo < 0.0L)
    {
        if (expo == -1.0L) return 0.0L;
        if (expo == -2.0L) return (n == 2) ? -INFINITY : -1.0L;
        if (n == 2 && expo < -2.0L) return NAN;
        if (expo < -1000.0L) return NAN;
        return hyper_log(base, hyper(base, expo + 1.0L, (long double)n), (long double)(n - 1));
    }

    bool to_infinity = isinf(expo);
    long double whole_f = floorl(expo);
    long double frac = to_infinity ? 0.0L : expo - whole_f;
    uint64_t whole = to_infinity ? (uint64_t)100000 : hyper_count(whole_f);

    long double ans = (frac > (4.0L * LDBL_EPSILON)) ? hyper_frac(base, frac) : 1.0L;
    long double prev = NAN;
    long double prev2 = NAN;
    while (whole > 0)
    {
        prev2 = prev;
        prev = ans;
        ans = hyper(base, ans, (long double)(n - 1));
        whole--;

        if (isnan(ans)) return NAN;
        if (isinf(ans)) return ans;
        if (ans == prev) return ans;
        if (ans == prev2)
        {
            if (to_infinity) return NAN;
            return (whole % 2 == 0) ? ans : prev;
        }
    }
    return to_infinity ? NAN : ans;
}

static inline long double hyper_log(long double base, long double x, long double arrows)
{
    if (isnan(base) || isnan(x) || isnan(arrows)) return NAN;
    if (arrows != floorl(arrows)) return NAN;
    if (arrows > 1000.0L) arrows = 1000.0L;

    if (arrows == -2.0L) return NAN;
    if (arrows < 0.0L)
    {
        if (isfinite(arrows) == false) return NAN;
        return powl(x - base, 1.0L / (arrows + 2.0L));
    }
    if (arrows == 0.0L) return (base == 0.0L) ? NAN : x / base;
    if (arrows == 1.0L) return (base <= 0.0L || base == 1.0L || x <= 0.0L) ? NAN : logl(x) / logl(base);

    if (base <= 1.0L || isinf(base)) return NAN;
    if (isinf(x)) return (x > 0.0L) ? INFINITY : ((arrows == 2.0L) ? -2.0L : NAN);
    if (x == 0.0L) return -1.0L;
    if (x == 1.0L) return 0.0L;
    if (fabsl(x - base) <= (4.0L * LDBL_EPSILON)) return 1.0L;

    const bool tet = (arrows == 2.0L);
    const long double inv_L = 1.0L / logl(base);
    long double h = 0.0L;
    int32_t guard = 0;

    while (x < 0.0L)
    {
        x = tet ? powl(base, x) : hyper(base, x, arrows - 1.0L);
        h -= 1.0L;
        if (isnan(x) || ++guard > 100000) return NAN;
    }
    if (x == 0.0L) return h - 1.0L;

    while (x > base)
    {
        x = tet ? logl(x) * inv_L : hyper_log(base, x, arrows - 1.0L);
        h += 1.0L;
        if (isnan(x) || ++guard > 100000) return NAN;
    }
    while (x <= 1.0L)
    {
        x = tet ? powl(base, x) : hyper(base, x, arrows - 1.0L);
        h -= 1.0L;
        if (isnan(x) || ++guard > 100000) return NAN;
    }
    return h + hyper_frac_inv(base, x);
}

static inline long double hyper_root(long double x, long double y, long double arrows)
{
    if (isnan(x) || isnan(y) || isnan(arrows)) return NAN;
    if (arrows == -1.0L) return x - y;
    if (arrows < 0.0L)
    {
        if (isfinite(arrows) == false || arrows != floorl(arrows)) return NAN;
        return x - powl(y, arrows + 2.0L);
    }
    if (arrows == 0.0L) return (y == 0.0L) ? NAN : x / y;
    if (arrows == 1.0L)
    {
        if (y == 0.0L) return NAN;
        if (x < 0.0L && floorl(y) == y && fmodl(fabsl(y), 2.0L) == 1.0L) return -powl(-x, 1.0L / y);
        return powl(x, 1.0L / y);
    }

    if (y <= 0.0L || x <= 0.0L || isfinite(y) == false || isfinite(arrows) == false) return NAN;
    if (isinf(x)) return INFINITY;
    if (y == 1.0L) return x;
    if (x == 1.0L) return 1.0L;
    if (arrows != floorl(arrows)) return NAN;

    if (arrows == 2.0L && y == 2.0L && x >= 0.69220062755534635386L) return expl(lambert_w(logl(x)));
    long double low = 0.0L;
    long double high = 0.0L;
    long double f_low = 0.0L;
    long double f_high = 0.0L;
    if (x > 1.0L)
    {
        low = 1.0L;
        high = 1.5L;
        f_low = hyper(low, y, arrows);
        f_high = hyper(high, y, arrows);
        uint32_t guard = 0;
        while (isfinite(f_high) && f_high < x)
        {
            low = high;
            f_low = f_high;
            high += high * 0.5L;
            if (isfinite(high) == false || ++guard > 100000u) return NAN;
            f_high = hyper(high, y, arrows);
        }
    }
    else
    {
        high = 1.0L;
        f_high = hyper(high, y, arrows);
        low = (arrows == 2.0L && y == 2.0L) ? expl(-1.0L) : 0.2L;
        f_low = hyper(low, y, arrows);
        uint32_t guard = 0;
        while (isfinite(f_low) && f_low > x)
        {
            high = low;
            f_high = f_low;
            low *= 0.5L;
            if (low == 0.0L || ++guard > 100000u) return NAN;
            f_low = hyper(low, y, arrows);
        }
    }

    if (isnan(f_low) || isnan(f_high) || f_low > x || f_high < x) return NAN;

    for (int32_t i = 0; i < 256; ++i)
    {
        long double mid = low + (high - low) * 0.5L;
        long double guess = hyper(mid, y, arrows);
        if (isnan(guess)) return NAN;
        if (fabsl(guess - x) <= (4.0L * LDBL_EPSILON) * fmaxl(1.0L, fabsl(x)) ||
            (high - low) <= (4.0L * LDBL_EPSILON) * fmaxl(1.0L, fabsl(high)))
            return mid;
        if (guess < x)
            low = mid;
        else
            high = mid;
    }
    return low + (high - low) * 0.5L;
}

// Special Big-Number Functions ------------------------------------------------------------------------------------------------

static inline long double bernoulli_term(int32_t k, long double w)
{
    static const long double B[] = {
        -1.0L / 30.0L, 1.0L / 42.0L,      -1.0L / 30.0L,     5.0L / 66.0L,        -691.0L / 2730.0L,
        7.0L / 6.0L,   -3617.0L / 510.0L, 43867.0L / 798.0L, -174611.0L / 330.0L, 854513.0L / 138.0L,
    };

    if (k < 1 || k > 10) return 0.0L;

    return B[k - 1] / ((k + k) * (k + k + 2.0L)) / powl(w, k + k);
}

static inline long double barnes_g(long double z)
{
    if (isnan(z)) return NAN;
    if (isinf(z)) return (z > 0) ? INFINITY : NAN;
    if (z <= 0 && z == floorl(z)) return 0.0L;
    if (z < -1000.0L) return NAN;

    static long double table[90] = { 0 };
    static int32_t inited = 0;
    if (inited == false)
    {
        table[0] = 0.0L;
        table[1] = table[2] = 1.0L;
        long double fact = 1.0L;
        for (int32_t n = 3; n < 90; ++n)
        {
            fact *= (long double)(n - 2);
            table[n] = table[n - 1] * fact;
        }
        inited = 1;
    }

    int32_t n = (z >= 0.0L && z < 90.0L) ? (int32_t)z : -1;
    if (n >= 0 && z == (long double)n && isinf(table[n]) == false) return table[n];
    long double sign = 1.0L;
    long double ln_save = 0.0L;
    while (z < 20.0L)
    {
        if (z < 0 && fmodl(floorl(z), 2.0L) != 0) sign = -sign;
        ln_save += lgammal(z);
        z += 1.0L;
    }

    long double w = z - 1.0L;
    long double ln_g = 0.5L * w * w * logl(w) - 0.75L * w * w + 0.5L * w * 1.83787706640934548356L - (1.0L / 12.0L) * logl(w) -
                       0.165421143700450929214L;
    for (int32_t k = 1; k <= 8; ++k) ln_g += bernoulli_term(k, w);

    return sign * expl(ln_g - ln_save);
}

static inline long double ackermann(long double m, long double n)
{
    if (isnan(m) || isnan(n) || m < 0.0L || n < 0.0L) return NAN;
    if (m == 0) return n + 1.0L;
    if (m == 1) return n + 2.0L;
    if (m == 2) return n + n + 3.0L;

    long double ans = hyper(2.0L, n + 3.0L, m - 2);
    if (isinf(ans)) return INFINITY;
    if (isnan(ans)) return NAN;
    return ans - 3.0L;
}

static inline long double graham_step_inv(long double base, long double target)
{
    if (isnan(target)) return NAN;
    if (isinf(target)) return INFINITY;
    if (isnan(base) || base <= 0.0L) return NAN;

    long double f0 = base * base;
    long double f1 = powl(base, base);
    long double f2 = hyper(base, base, 2.0L);
    long double f3 = hyper(base, base, 3.0L);
    long double f_max = hyper(base, base, 100.0L);

    bool increasing = false;
    long double slope = 0.0L;
    if (f1 != f0)
    {
        increasing = (f1 > f0);
        slope = f1 - f0;
    }
    else if (f2 != f1)
    {
        increasing = (f2 > f1);
        slope = f2 - f1;
    }
    else if (f3 != f2)
    {
        increasing = (f3 > f2);
        slope = f3 - f2;
    }
    else
        return (target == f0) ? 0.0L : NAN;

    if (increasing)
    {
        if (target < f0) return (target - f0) / slope;
        if (isfinite(f_max) && target > f_max) return 100.0L + (target - f_max);
    }
    else
    {
        if (target > f0) return (target - f0) / slope;
        if (isfinite(f_max) && target < f_max) return 100.0L + (target - f_max) / slope;
    }

    long double low = 0.0L;
    long double high = 100.0L;

    for (int32_t i = 0; i < 100; ++i)
    {
        long double mid = low + (high - low) * 0.5L;
        long double guess = hyper(base, base, mid);

        if (fabsl(guess - target) <= (4.0L * LDBL_EPSILON) || (high - low) <= (4.0L * LDBL_EPSILON)) return mid;

        if ((increasing && guess < target) || (increasing == false && guess > target))
            low = mid;
        else
            high = mid;
    }
    return low + (high - low) * 0.5L;
}

static inline long double graham(long double steps, long double base)
{
    if (isnan(steps) || isnan(base)) return NAN;
    if (steps == 0.0L) return 4.0L;

    if (steps < 0.0L)
    {
        if (steps < -1000.0L) return NAN;
        return graham_step_inv(base, graham(steps + 1.0L, base));
    }

    long double whole_f = floorl(steps);
    long double frac = steps - whole_f;
    uint64_t whole = hyper_count(whole_f);
    if (whole > 100000u) return INFINITY;

    long double ans = 4.0L;
    if (frac > (4.0L * LDBL_EPSILON))
    {
        long double g1 = hyper(base, base, 4.0L);
        if (isinf(g1)) return INFINITY;
        ans = 4.0L * powl(g1 * 0.25L, frac);
    }

    for (uint64_t i = 0; i < whole; ++i)
    {
        if (isinf(ans)) return INFINITY;
        long double next = hyper(base, base, ans);
        if (isnan(next)) return NAN;
        if (next == ans) return ans;
        ans = next;
    }
    return ans;
}

static inline long double bb(long double n)
{
    static const long double known[] = { 0.0L, 1.0L, 6.0L, 21.0L, 107.0L, 47176870.0L };

    if (isnan(n) || n < 1.0L) return NAN;
    if (n > 5.0L) return INFINITY;

    int32_t lo = (int32_t)floorl(n);
    long double frac = n - (long double)lo;
    if (frac <= (4.0L * LDBL_EPSILON)) return known[lo];

    long double low = known[lo];
    long double high = known[lo + 1];

    return low * powl(high / low, frac);
}

static inline long double fg(uint64_t ordinal, long double n)
{
    if (isnan(n) || n < 0.0L) return NAN;
    if (ordinal == 0) return n + 1.0L;
    if (isinf(n)) return INFINITY;
    if (n == 0.0L) return 0.0L;
    if (ordinal == 1) return n + n;
    if (ordinal == 2)
    {
        long double log_val = logl(n) + n * logl(2.0L);
        if (log_val > logl(LDBL_MAX)) return INFINITY;
        return expl(log_val);
    }
    if (n == 1.0L) return 2.0L;
    if (ordinal > 128) return INFINITY;
    if (n >= 9.0e18L) return INFINITY;

    uint64_t reps = (uint64_t)floorl(n);
    if (reps > 100000u) return INFINITY;
    long double value = n;
    for (uint64_t i = 0; i < reps; ++i)
    {
        value = fg(ordinal - 1, value);
        if (isnan(value) || isinf(value)) return value;
    }
    return value;
}

static inline long double fg_log(uint64_t ordinal, long double x)
{
    if (isnan(x) || x < 0.0L) return NAN;
    if (ordinal == 0) return (x >= 1.0L) ? x - 1.0L : NAN;
    if (x == 0.0L) return 0.0L;
    if (isinf(x)) return INFINITY;

    long double low = 0.0L;
    long double high = 2.0L;
    long double f_low = fg(ordinal, low);
    if (x < f_low) return NAN;
    long double f_high = fg(ordinal, high);
    uint32_t guard = 0;
    while (f_high < x)
    {
        low = high;
        high += high;
        if (isfinite(high) == false || ++guard > 100000u) return INFINITY;
        f_high = fg(ordinal, high);
        if (isnan(f_high)) return NAN;
    }

    for (int32_t i = 0; i < 256; ++i)
    {
        long double mid = low + (high - low) * 0.5L;
        if ((high - low) <= (4.0L * LDBL_EPSILON) * fmaxl(1.0L, fabsl(high))) break;
        long double guess = fg(ordinal, mid);
        if (isnan(guess)) return NAN;
        if (guess < x)
            low = mid;
        else
            high = mid;
    }

    long double result = low + (high - low) * 0.5L;
    long double back = fg(ordinal, result);
    if (isnan(back)) return NAN;
    if (fabsl(back - x) > (1.0e-12L) * fmaxl(1.0L, fabsl(x)))
    {
        back = fg(ordinal, high);
        if (isnan(back) == false && fabsl(back - x) <= (1.0e-12L) * fmaxl(1.0L, fabsl(x))) return high;
        return NAN;
    }
    return result;
}

static inline long double moses_int(long double n, long double k)
{
    if (isnan(n) || isnan(k) || n < 0.0L || k < 1.0L || isfinite(n) == false || isfinite(k) == false || n != floorl(n) ||
        k != floorl(k))
        return NAN;
    if (k == 1.0L) return n + 1.0L;
    if (k == 2.0L) return n + n;
    if (k == 3.0L) return powl(n, n);
    if (n == 0.0L) return 0.0L;
    if (n == 1.0L) return 1.0L;
    if (n > 100000.0L) return INFINITY;

    uint64_t reps = (uint64_t)n;
    long double x = n;
    for (uint64_t i = 0; i < reps; ++i)
    {
        x = moses_int(x, k - 1.0L);
        if (isfinite(x) == false) return x;
    }
    return x;
}

static inline long double moses_polygon(long double n, long double level)
{
    if (isnan(n) || isnan(level) || n < 0.0L || level < 1.0L || isfinite(level) == false || isfinite(n) == false) return NAN;
    if (n != floorl(n)) return NAN;
    if (level > 1000.0L) level = 1000.0L;

    long double low_level = floorl(level);
    long double frac = level - low_level;

    long double low = moses_int(n, low_level);
    if (frac <= (4.0L * LDBL_EPSILON)) return low;

    long double high = moses_int(n, low_level + 1.0L);
    if (isnan(low) || isnan(high)) return NAN;
    if (low == high) return low;
    if (low <= 0.0L || high <= 0.0L) return NAN;
    if (isinf(high)) return INFINITY;

    return expl(logl(low) * (1.0L - frac) + logl(high) * frac);
}

static inline long double nm(long double n, long double m)
{
    if (n < 0.0L || isnan(n) || isnan(m)) return NAN;
    if (n == 0.0L) return 0.0L;
    if (n == 1.0L) return 1.0L;
    if (isinf(n) || isinf(m)) return INFINITY;
    if (m == -1.0L) return n * (n + 1) * 0.5L;
    if (m == 0.0L) return tgammal(n + 1);
    long double ans = 2.0L;
    for (; n > 1.0L; n -= 1.0L) ans = hyper(n, ans, m);
    return ans;
}

static inline long double nm_inverse(long double y, long double m)
{
    if (isnan(y) || isnan(m) || y < 0.0L) return NAN;
    if (y == 0.0L) return 0.0L;
    if (y == 1.0L) return 1.0L;
    if (isinf(y)) return INFINITY;
    if (isinf(m)) return NAN;
    if (m == -1.0L) return (sqrtl(1.0L + 8.0L * y) - 1.0L) * 0.5L;
    if (y < 1.0L) return NAN;

    long double lo = 1.0L;
    long double hi = 2.0L;
    long double flo = 1.0L;
    long double fhi = nm(hi, m);

    while (fhi < y)
    {
        if (isnan(fhi) || fhi < flo) return NAN;

        lo = hi;
        flo = fhi;

        if (hi > LDBL_MAX * 0.5L) return INFINITY;

        hi += hi;
        fhi = nm(hi, m);
    }

    if (isnan(fhi) || fhi < flo) return NAN;

    for (int32_t i = 0; i < 256; ++i)
    {
        long double mid = lo + (hi - lo) * 0.5L;

        if (mid == lo || mid == hi) return mid;

        long double fm = nm(mid, m);

        if (isnan(fm)) return NAN;
        if (fm < y)
            lo = mid;
        else
            hi = mid;
        if (hi - lo <= 8.0L * LDBL_EPSILON * fmaxl(1.0L, fabsl(mid))) return lo + (hi - lo) * 0.5L;
    }

    return lo + (hi - lo) * 0.5L;
}

static inline long double catalan(long double x)
{
    if (isnan(x) || x < 0.0L) return NAN;
    if (isinf(x)) return INFINITY;
    if (x < 1.0L) return 1.0L;

    uint64_t n0 = (uint64_t)floorl(x);
    long double frac = x - (long double)n0;

    long double lo = 0.0L;
    if (n0 <= 100)
    {
        lo = 1.0L;
        for (uint64_t k = 2; k <= n0; ++k)
        {
            lo *= (long double)(n0 + k) / (long double)k;
        }
    }
    else
    {
        long double ln_c =
            lgammal(2.0L * (long double)n0 + 1.0L) - lgammal((long double)n0 + 1.0L) - lgammal((long double)n0 + 2.0L);
        if (ln_c > logl(LDBL_MAX)) return INFINITY;
        lo = expl(ln_c);
    }

    if (frac <= 4.0L * LDBL_EPSILON) return lo;

    long double hi = lo * 2.0L * (2.0L * (long double)n0 + 1.0L) / ((long double)n0 + 2.0L);
    if (isinf(hi)) return INFINITY;

    return lo * powl(hi / lo, frac);
}

static inline long double wedderburn_etherington(long double x)
{
    if (isnan(x) || x < 0.0L) return NAN;
    if (isinf(x)) return INFINITY;
    if (x < 1.0L) return 1.0L;

    uint64_t n0 = (uint64_t)floorl(x);
    long double frac = x - (long double)n0;
    uint64_t need = n0 + 1;

    long double* w = malloc((size_t)(need + 1) * sizeof(long double));
    if (w == NULL) return NAN;

    w[0] = 0.0L;
    w[1] = 1.0L;
    if (need >= 2) w[2] = 1.0L;

    for (uint64_t n = 3; n <= need; ++n)
    {
        long double s = 0.0L;
        if (n & 1)
        {
            uint64_t m = (n + 1) / 2;
            for (uint64_t i = 1; i < m; ++i)
            {
                s += w[i] * w[n - i];
            }
        }
        else
        {
            uint64_t m = n / 2;
            s = w[m] * (w[m] + 1.0L) * 0.5L;
            for (uint64_t i = 1; i < m; ++i)
            {
                s += w[i] * w[n - i];
            }
        }
        w[n] = s;
        if (isinf(s))
        {
            free(w);
            return INFINITY;
        }
    }

    long double lo = w[n0];
    long double hi = w[n0 + 1];
    free(w);

    if (frac <= 4.0L * LDBL_EPSILON) return lo;
    if (lo <= 0.0L || hi <= 0.0L) return NAN;
    return lo * powl(hi / lo, frac);
}

static inline long double schroder(long double x)
{
    if (isnan(x) || x < 0.0L) return NAN;
    if (isinf(x)) return INFINITY;
    if (x < 1.0L) return 1.0L;
    if (x >= (long double)UINT64_MAX) return INFINITY;

    uint64_t n0 = (uint64_t)floorl(x);
    long double frac = x - (long double)n0;

    if (n0 == UINT64_MAX) return INFINITY;

    uint64_t need = n0 + 1;

    if (need > (SIZE_MAX / sizeof(long double)) - 1) return INFINITY;

    long double* s = malloc((size_t)(need + 1) * sizeof(long double));

    if (s == NULL) return NAN;

    s[0] = 1.0L;
    s[1] = 2.0L;

    for (uint64_t n = 2; n <= need; ++n)
    {
        long double sum = 3.0L * s[n - 1];
        for (uint64_t k = 1; k <= n - 2; ++k)
        {
            sum += s[k] * s[n - k - 1];
            if (isfinite(sum) == false)
            {
                free(s);
                return INFINITY;
            }
        }
        s[n] = sum;
        if (isfinite(s[n]) == false)
        {
            free(s);
            return INFINITY;
        }
    }

    long double lo = s[n0];
    long double hi = s[n0 + 1];

    free(s);

    if (frac <= 4.0L * LDBL_EPSILON) return lo;
    if (lo <= 0.0L || hi <= 0.0L) return NAN;

    return expl(logl(lo) + frac * (logl(hi) - logl(lo)));
}

static inline long double pell(long double x)
{
    if (isnan(x) || x < 0.0L) return NAN;
    if (isinf(x)) return INFINITY;
    if (x == 0.0L) return 0.0L;
    if (x < 1.0L) return x;

    uint64_t n0 = (uint64_t)floorl(x);
    long double frac = x - (long double)n0;

    long double lo = 0.0L;
    long double hi = 0.0L;

    if (n0 <= 100)
    {
        long double a = 0.0L;
        long double b = 1.0L;
        for (uint64_t i = 2; i <= n0 + 1; ++i)
        {
            long double c = b + b + a;
            a = b;
            b = c;
        }
        lo = a;
        hi = b;
    }
    else
    {
        long double log_alpha = logl(1.0L + sqrtl(2.0L));
        long double log_2sqrt2 = logl(2.0L * sqrtl(2.0L));
        long double ln_lo = (long double)n0 * log_alpha - log_2sqrt2;
        if (ln_lo > logl(LDBL_MAX)) return INFINITY;
        lo = expl(ln_lo);
        hi = lo * (1.0L + sqrtl(2.0L));
        if (isinf(hi)) return INFINITY;
    }

    if (frac <= 4.0L * LDBL_EPSILON) return lo;
    if (lo <= 0.0L) return NAN;
    return lo * powl(hi / lo, frac);
}

static inline long double jacobsthal(long double x)
{
    if (isnan(x) || x < 0.0L) return NAN;
    if (isinf(x)) return INFINITY;
    if (x == 0.0L) return 0.0L;
    if (x < 1.0L) return x;

    uint64_t n0 = (uint64_t)floorl(x);
    long double frac = x - (long double)n0;

    long double lo = 0.0L;
    long double hi = 0.0L;

    if (n0 <= 100)
    {
        long double a = 0.0L;
        long double b = 1.0L;
        for (uint64_t i = 2; i <= n0 + 1; ++i)
        {
            long double c = b + 2.0L * a;
            a = b;
            b = c;
        }
        lo = a;
        hi = b;
    }
    else
    {
        long double ln_lo = (long double)n0 * logl(2.0L) - logl(3.0L);
        if (ln_lo > logl(LDBL_MAX)) return INFINITY;
        lo = expl(ln_lo);
        hi = lo + lo;
        if (isinf(hi)) return INFINITY;
    }

    if (frac <= 4.0L * LDBL_EPSILON) return lo;
    if (lo <= 0.0L) return NAN;
    return lo * powl(hi / lo, frac);
}

static inline long double perrin(long double x)
{
    if (isnan(x) || x < 0.0L) return NAN;
    if (isinf(x)) return INFINITY;

    static const long double p_small[] = { 3.0L, 0.0L, 2.0L, 3.0L, 2.0L, 5.0L, 5.0L, 7.0L, 10.0L, 12.0L, 17.0L };

    uint64_t n0 = (uint64_t)floorl(x);
    long double frac = x - (long double)n0;

    if (n0 < 10)
    {
        if (frac <= 4.0L * LDBL_EPSILON) return p_small[n0];
        long double lo = p_small[n0];
        long double hi = p_small[n0 + 1];
        if (lo <= 0.0L || hi <= 0.0L) return NAN;
        return lo * powl(hi / lo, frac);
    }

    long double lo = 0.0L;
    long double hi = 0.0L;

    if (n0 <= 100)
    {
        long double a = 3.0L;
        long double b = 0.0L;
        long double c = 2.0L;
        for (uint64_t i = 3; i <= n0 + 1; ++i)
        {
            long double d = b + a;
            a = b;
            b = c;
            c = d;
        }
        lo = b;
        hi = c;
    }
    else
    {
        long double ln_lo = (long double)n0 * logl(1.324717957244746025960908854478L);
        if (ln_lo > logl(LDBL_MAX)) return INFINITY;
        lo = expl(ln_lo);
        hi = lo * 1.324717957244746025960908854478L;
        if (isinf(hi)) return INFINITY;
    }

    if (frac <= 4.0L * LDBL_EPSILON) return lo;
    if (lo <= 0.0L || hi <= 0.0L) return NAN;
    return lo * powl(hi / lo, frac);
}

static inline long double central_trinomial(long double x)
{
    if (isnan(x) || x < 0.0L) return NAN;
    if (isinf(x)) return INFINITY;
    if (x < 1.0L) return 1.0L;

    uint64_t n0 = (uint64_t)floorl(x);
    long double frac = x - (long double)n0;

    long double lo = 0.0L;
    long double hi = 0.0L;

    if (n0 <= 100)
    {
        long double a = 1.0L;
        long double b = 1.0L;
        // Recurrence produces T(i) after step i, so stop at n0 to return T(n0);
        // the asymptotic branch below also targets T(n0).
        for (uint64_t i = 1; i <= n0; ++i)
        {
            long double c = ((2.0L * (long double)i + 1.0L) * b + 3.0L * (long double)i * a) / ((long double)i + 1.0L);
            a = b;
            b = c;
        }
        lo = a;
        hi = b;
    }
    else
    {
        long double ln3 = logl(3.0L);
        long double ln_lo =
            (long double)n0 * ln3 + 0.5L * (ln3 - logl(12.56637061435917295385057353311801152L * (long double)n0));
        if (ln_lo > logl(LDBL_MAX)) return INFINITY;
        lo = expl(ln_lo);
        hi = lo * 3.0L;
        if (isinf(hi)) return INFINITY;
    }

    if (frac <= 4.0L * LDBL_EPSILON) return lo;
    if (lo <= 0.0L || hi <= 0.0L) return NAN;
    return lo * powl(hi / lo, frac);
}

static inline long double partition(long double x)
{
    if (isnan(x) || x < 0.0L) return NAN;
    if (isinf(x)) return INFINITY;
    if (x < 1.0L) return 1.0L;

    uint64_t n0 = (uint64_t)floorl(x);
    long double frac = x - (long double)n0;

    long double lo = 0.0L;
    long double hi = 0.0L;

    if (n0 <= 10000)
    {
        long double* p = malloc((n0 + 2) * sizeof(long double));
        if (p == NULL) return NAN;
        p[0] = 1.0L;
        for (uint64_t i = 1; i <= n0 + 1; ++i)
        {
            long double s = 0.0L;
            for (int64_t k = 1;; ++k)
            {
                int64_t g1 = k * (3 * k - 1) / 2;
                int64_t g2 = k * (3 * k + 1) / 2;
                if (g1 > (int64_t)i) break;
                long double sign = (k & 1) ? 1.0L : -1.0L;
                s += sign * p[i - (uint64_t)g1];
                if (g2 <= (int64_t)i) s += sign * p[i - (uint64_t)g2];
            }
            p[i] = s;
        }
        lo = p[n0];
        hi = p[n0 + 1];
        free(p);
    }
    else
    {
        long double sqrt3 = sqrtl(3.0L);

        long double ln_lo = 3.14159265358979323846264338327950288L * sqrtl(2.0L * (long double)n0 / 3.0L) -
                            logl(4.0L * (long double)n0 * sqrt3);
        if (ln_lo > logl(LDBL_MAX)) return INFINITY;
        lo = expl(ln_lo);

        long double ln_hi = 3.14159265358979323846264338327950288L * sqrtl(2.0L * ((long double)n0 + 1.0L) / 3.0L) -
                            logl(4.0L * ((long double)n0 + 1.0L) * sqrt3);
        if (ln_hi > logl(LDBL_MAX)) return INFINITY;
        hi = expl(ln_hi);
    }

    if (frac <= 4.0L * LDBL_EPSILON) return lo;
    if (lo <= 0.0L || hi <= 0.0L) return NAN;
    return lo * powl(hi / lo, frac);
}

static inline long double involution(long double x)
{
    if (isnan(x) || x < 0.0L) return NAN;
    if (isinf(x)) return INFINITY;
    if (x < 1.0L) return 1.0L;

    uint64_t n0 = (uint64_t)floorl(x);
    long double frac = x - (long double)n0;

    long double lo = 0.0L;
    long double hi = 0.0L;

    if (n0 <= 1000)
    {
        long double a = 1.0L;
        long double b = 1.0L;
        for (uint64_t i = 2; i <= n0 + 1; ++i)
        {
            long double c = b + (long double)(i - 1) * a;
            a = b;
            b = c;
        }
        lo = a;
        hi = b;
    }
    else
    {
        long double ln2 = logl(2.0L);
        long double n = (long double)n0;
        long double ln_lo = 0.5L * n * logl(n) - 0.5L * n + sqrtl(n) - 0.25L - 0.5L * ln2;
        if (ln_lo > logl(LDBL_MAX)) return INFINITY;
        lo = expl(ln_lo);

        long double n1 = n + 1.0L;
        long double ln_hi = 0.5L * n1 * logl(n1) - 0.5L * n1 + sqrtl(n1) - 0.25L - 0.5L * ln2;
        if (ln_hi > logl(LDBL_MAX)) return INFINITY;
        hi = expl(ln_hi);
    }

    if (frac <= 4.0L * LDBL_EPSILON) return lo;
    if (lo <= 0.0L || hi <= 0.0L) return NAN;
    return lo * powl(hi / lo, frac);
}

static inline long double bell(long double x)
{
    if (isnan(x) || x < 0.0L) return NAN;
    if (isinf(x)) return INFINITY;
    if (x < 1.0L) return 1.0L;

    uint64_t n0 = (uint64_t)floorl(x);
    long double frac = x - (long double)n0;

    long double lo = 0.0L;
    long double hi = 0.0L;

    if (n0 <= 1000)
    {
        long double* b = malloc((n0 + 2) * sizeof(long double));
        if (b == NULL) return NAN;
        b[0] = 1.0L;
        for (uint64_t i = 1; i <= n0 + 1; ++i)
        {
            long double s = 0.0L;
            long double c = 1.0L;
            for (uint64_t k = 0; k < i; ++k)
            {
                s += c * b[k];
                c = c * (long double)(i - 1 - k) / (long double)(k + 1);
            }
            b[i] = s;
        }
        lo = b[n0];
        hi = b[n0 + 1];
        free(b);
    }
    else
    {
        long double ln2pi = logl(2.0L * 3.14159265358979323846264338327950288L);

        long double n1 = (long double)n0 + 1.0L;
        long double a = lambert_w(n1);
        long double ea = n1 / a;

        long double ln_lo = logl(n1) - logl(a) + n1 * (ea - 1.0L - a) - 0.5L * ln2pi - 0.5L * logl(1.0L + n1 * n1 / (a * a));
        if (ln_lo > logl(LDBL_MAX)) return INFINITY;
        lo = expl(ln_lo);

        long double n2 = n1 + 1.0L;
        long double a2 = lambert_w(n2);
        long double ea2 = n2 / a2;

        long double ln_hi =
            logl(n2) - logl(a2) + n2 * (ea2 - 1.0L - a2) - 0.5L * ln2pi - 0.5L * logl(1.0L + n2 * n2 / (a2 * a2));
        if (ln_hi > logl(LDBL_MAX)) return INFINITY;
        hi = expl(ln_hi);
    }

    if (frac <= 4.0L * LDBL_EPSILON) return lo;
    if (lo <= 0.0L || hi <= 0.0L) return NAN;
    return lo * powl(hi / lo, frac);
}

// Conway Chained Arrow Notation -----------------------------------------------------------------------------------------------

static inline long double conway_chain_rec(const long double* C, size_t n, int32_t depth)
{
    if (depth > 100) return NAN;
    if (n == 0) return 1.0L;
    if (n == 1) return C[0];
    if (n == 2) return powl(C[0], C[1]);
    if (n == 3) return hyper(C[0], C[1], C[2]);
    if (n > 64) return NAN;
    long double x = C[n - 2];
    long double y = C[n - 1];
    if (isfinite(x) == false) return x;
    if (isfinite(y) == false) return y;
    if (y == 1.0L) return conway_chain_rec(C, n - 1, depth + 1);
    if (x == 1.0L) return conway_chain_rec(C, n - 2, depth + 1);
    if (x < 2.0L || y < 2.0L) return NAN;
    long double a = x - 1.0L;
    long double b = y - 1.0L;
    if (fabsl(a - floorl(a)) > 4.0L * LDBL_EPSILON) return NAN;
    if (fabsl(b - floorl(b)) > 4.0L * LDBL_EPSILON) return NAN;
    long double tmp[64] = { 0 };
    for (size_t i = 0; i < n - 2; ++i) tmp[i] = C[i];
    tmp[n - 2] = a;
    tmp[n - 1] = y;
    long double V = conway_chain_rec(tmp, n, depth + 1);
    if (isnan(V)) return NAN;
    if (isinf(V)) return INFINITY;
    tmp[n - 2] = V;
    tmp[n - 1] = b;
    return conway_chain_rec(tmp, n, depth + 1);
}

static inline long double conway_chain(const long double* C, size_t n)
{
    return conway_chain_rec(C, n, 0);
}

// Complex plane extensions ----------------------------------------------------------------------------------------------------

typedef struct {
    long double re;
    long double im;
} cld_t;

static inline cld_t c_make(long double re, long double im)
{
    return (cld_t){ re, im };
}
static inline long double c_re(cld_t z)
{
    return z.re;
}
static inline long double c_im(cld_t z)
{
    return z.im;
}
static inline cld_t c_add(cld_t a, cld_t b)
{
    return c_make(a.re + b.re, a.im + b.im);
}
static inline cld_t c_sub(cld_t a, cld_t b)
{
    return c_make(a.re - b.re, a.im - b.im);
}
static inline cld_t c_neg(cld_t a)
{
    return c_make(-a.re, -a.im);
}
static inline cld_t c_add_real(cld_t a, long double s)
{
    return c_make(a.re + s, a.im);
}
static inline cld_t c_sub_real(cld_t a, long double s)
{
    return c_make(a.re - s, a.im);
}
static inline cld_t c_mul_real(cld_t a, long double s)
{
    return c_make(a.re * s, a.im * s);
}
static inline cld_t c_div_real(cld_t a, long double s)
{
    return c_make(a.re / s, a.im / s);
}
static inline cld_t c_mul(cld_t x, cld_t y)
{
    long double a = c_re(x);
    long double b = c_im(x);
    long double c = c_re(y);
    long double d = c_im(y);
    return c_make(a * c - b * d, a * d + b * c);
}

static inline cld_t c_div(cld_t x, cld_t y)
{
    long double a = c_re(x);
    long double b = c_im(x);
    long double c = c_re(y);
    long double d = c_im(y);

    if (c == 0.0L && d == 0.0L) return c_make(NAN, NAN);
    if (fabsl(c) >= fabsl(d))
    {
        long double r = d / c;
        long double den = c + d * r;
        return c_make((a + b * r) / den, (b - a * r) / den);
    }
    else
    {
        long double r = c / d;
        long double den = d + c * r;
        return c_make((a * r + b) / den, (b * r - a) / den);
    }
}

static inline cld_t c_conj(cld_t z)
{
    return c_make(c_re(z), -c_im(z));
}
static inline long double c_abs(cld_t z)
{
    return hypotl(c_re(z), c_im(z));
}
static inline cld_t c_exp(cld_t z)
{
    long double m = expl(c_re(z));
    return c_make(m * cosl(c_im(z)), m * sinl(c_im(z)));
}
static inline cld_t c_log(cld_t z)
{
    return c_make(logl(c_abs(z)), atan2l(c_im(z), c_re(z)));
}
static inline cld_t c_sqrt(cld_t z)
{
    long double x = c_re(z);
    long double y = c_im(z);
    if (isinf(y)) return c_make(INFINITY, copysignl(INFINITY, y));
    if (isinf(x)) return (x > 0.0L) ? c_make(INFINITY, copysignl(0.0L, y)) : c_make(0.0L, copysignl(INFINITY, y));
    if (isnan(x) || isnan(y)) return c_make(NAN, NAN);
    long double r = hypotl(x, y);
    if (x == 0.0L && y == 0.0L) return c_make(0.0L, copysignl(0.0L, y));

    if (x < 0.0L && y == 0.0L) return c_make(0.0L, copysignl(sqrtl(-x), y));
    if (x >= 0.0L)
    {
        long double u = sqrtl((r + x) * 0.5L);
        return c_make(u, y / (u + u));
    }
    else
    {
        long double v = copysignl(sqrtl((r - x) * 0.5L), y);
        long double u = fabsl(y) / (fabsl(v + v));
        return c_make(u, v);
    }
}

static inline bool c_isnan(cld_t z);
static inline bool c_isinf(cld_t z);

static inline cld_t c_pow(cld_t x, cld_t y)
{
    long double xr = c_re(x);
    long double xi = c_im(x);
    long double yr = c_re(y);
    long double yi = c_im(y);

    if (c_isnan(x) || c_isnan(y)) return c_make(NAN, NAN);

    if (xr == 0.0L && xi == 0.0L)
    {
        if (yr == 0.0L && yi == 0.0L) return c_make(1.0L, 0.0L);
        if (yi == 0.0L && yr > 0.0L) return c_make(0.0L, 0.0L);
        if (yi == 0.0L && yr < 0.0L) return c_make(INFINITY, 0.0L);
        return c_make(NAN, NAN);
    }

    if (yi == 0.0L && isfinite(yr) && floorl(yr) == yr && fabsl(yr) <= (long double)UINT64_MAX)
    {
        uint64_t n = (uint64_t)fabsl(yr);
        cld_t acc = c_make(1.0L, 0.0L);
        cld_t factor = x;
        while (n != 0)
        {
            if (n & 1u)
            {
                acc = c_mul(acc, factor);
                if (c_isnan(acc) || c_isinf(acc)) return (yr < 0.0L) ? c_make(0.0L, 0.0L) : c_make(INFINITY, 0.0L);
            }
            n >>= 1;
            if (n != 0)
            {
                factor = c_mul(factor, factor);
                if (c_isnan(factor) || c_isinf(factor)) return (yr < 0.0L) ? c_make(0.0L, 0.0L) : c_make(INFINITY, 0.0L);
            }
        }
        return (yr < 0.0L) ? c_div(c_make(1.0L, 0.0L), acc) : acc;
    }

    if (xi == 0.0L && yi == 0.0L && xr > 0.0L) return c_make(powl(xr, yr), 0.0L);
    return c_exp(c_mul(y, c_log(x)));
}

static inline bool c_isnan(cld_t z)
{
    return isnan(c_re(z)) || isnan(c_im(z));
}
static inline bool c_isinf(cld_t z)
{
    return isinf(c_re(z)) || isinf(c_im(z));
}
static inline bool c_close(cld_t a, cld_t b)
{
    return c_abs(c_sub(a, b)) <= (4.0L * LDBL_EPSILON) * (1.0L + c_abs(a) + c_abs(b));
}

static inline bool c_finite(cld_t z)
{
    return isfinite(c_re(z)) && isfinite(c_im(z));
}

static inline cld_t c_geometric_interp(cld_t y0, cld_t y1, long double t)
{
    if (t <= 0.0L) return y0;
    if (t >= 1.0L) return y1;
    if (c_finite(y0) == false || c_finite(y1) == false) return c_make(NAN, NAN);

    if (c_abs(y0) == 0.0L || c_abs(y1) == 0.0L) return c_add(y0, c_mul_real(c_sub(y1, y0), t));
    cld_t l0 = c_log(y0);
    cld_t l1 = c_log(y1);
    long double dphase = c_im(l1) - c_im(l0);
    dphase = remainderl(dphase, 2.0L * acosl(-1.0L));
    cld_t delta = c_make(c_re(l1) - c_re(l0), dphase);
    return c_mul(y0, c_exp(c_mul_real(delta, t)));
}

static inline cld_t chyper_frac(cld_t base, cld_t frac)
{
    if (c_abs(base) == 0.0L) return c_make(NAN, NAN);
    if (c_abs(frac) <= (4.0L * LDBL_EPSILON)) return c_make(1.0L, 0.0L);

    cld_t L = c_log(base);
    cld_t den = c_add_real(L, 1.0L);
    cld_t a = c_make(0.0L, 0.0L);
    cld_t b = c_make(0.0L, 0.0L);
    if (c_abs(den) <= 16.0L * LDBL_EPSILON)
    {
        return c_add_real(c_mul(frac, c_sub_real(base, 1.0L)), 1.0L);
    }
    a = c_div(c_add(L, L), den);
    b = c_sub(c_sub_real(base, 1.0L), a);
    return c_add_real(c_mul(frac, c_add(a, c_mul(b, frac))), 1.0L);
}

static inline cld_t chyper_frac_inv(cld_t base, cld_t y)
{
    if (c_abs(base) == 0.0L) return c_make(NAN, NAN);
    if (c_close(y, c_make(1.0L, 0.0L))) return c_make(0.0L, 0.0L);

    cld_t L = c_log(base);
    cld_t den = c_add_real(L, 1.0L);
    if (c_abs(den) <= 16.0L * LDBL_EPSILON) return c_div(c_sub_real(y, 1.0L), c_sub_real(base, 1.0L));
    cld_t a = c_div(c_add(L, L), den);
    cld_t b = c_sub(c_sub_real(base, 1.0L), a);
    cld_t c = c_sub_real(y, 1.0L);
    if (c_abs(b) <= (4.0L * LDBL_EPSILON) * (1.0L + c_abs(a))) return c_div(c, a);
    cld_t disc = c_sqrt(c_add(c_mul(a, a), c_mul_real(c_mul(b, c), 4.0L)));
    cld_t ap = c_add(a, disc);
    cld_t am = c_sub(a, disc);
    cld_t q = (c_abs(ap) >= c_abs(am)) ? c_mul_real(ap, -0.5L) : c_mul_real(am, -0.5L);
    if (c_abs(q) == 0.0L) return c_div(c_add(c_neg(a), disc), c_mul_real(b, 2.0L));
    cld_t r1 = c_div(q, b);
    cld_t r2 = c_div(c_neg(c), q);
    return (c_abs(r1) <= c_abs(r2)) ? r1 : r2;
}

static inline cld_t chyper_log(cld_t base, cld_t x, long double arrows);
static inline cld_t carrow(cld_t base, cld_t expo, long double arrows);

static inline bool clog_in_strip(cld_t f)
{
    return c_re(f) >= 0.0L && c_re(f) < 1.0L && fabsl(c_im(f)) <= 0.75L;
}

static inline cld_t carrow(cld_t base, cld_t expo, long double arrows)
{
    if (c_isnan(base) || c_isnan(expo) || isnan(arrows)) return c_make(NAN, NAN);
    if (arrows > 100.0L) arrows = 100.0L;

    long double a_floor = floorl(arrows);
    long double a_frac = arrows - a_floor;
    if (a_frac > (4.0L * LDBL_EPSILON))
    {
        cld_t lo = carrow(base, expo, a_floor);
        cld_t hi = carrow(base, expo, a_floor + 1.0L);
        if (c_isnan(lo) || c_isnan(hi)) return c_make(NAN, NAN);
        if (c_isinf(lo) || c_isinf(hi)) return c_isinf(lo) ? lo : hi;
        return c_geometric_interp(lo, hi, a_frac);
    }

    if (arrows < 0.0L) return c_add(base, c_pow(expo, c_make(arrows + 2.0L, 0.0L)));
    int64_t n = (int64_t)a_floor;
    if (n == 0) return c_mul(base, expo);
    if (n == 1) return c_pow(base, expo);

    if (c_abs(expo) == 0.0L || c_close(base, c_make(1.0L, 0.0L))) return c_make(1.0L, 0.0L);
    if (c_close(expo, c_make(1.0L, 0.0L))) return base;

    long double re = c_re(expo);
    if (re < 0.0L)
    {
        if (re < -1000.0L) return c_make(NAN, NAN);
        if (c_im(expo) == 0.0L && re == -1.0L) return c_make(0.0L, 0.0L);
        if (c_im(expo) == 0.0L && re == -2.0L) return c_make(-1.0L, 0.0L);
        return chyper_log(base, carrow(base, c_add_real(expo, 1.0L), (long double)n), (long double)(n - 1));
    }

    long double whole_f = floorl(re);
    if (isfinite(whole_f) == false || whole_f > 100000.0L) return c_make(NAN, NAN);
    cld_t ans = chyper_frac(base, c_sub_real(expo, whole_f));
    for (uint64_t i = 0; i < (uint64_t)whole_f; ++i)
    {
        ans = carrow(base, ans, (long double)(n - 1));
        if (c_isinf(ans) || c_isnan(ans)) return ans;
    }
    return ans;
}

static inline cld_t chyper_log(cld_t base, cld_t x, long double arrows)
{
    if (c_isnan(base) || c_isnan(x) || isnan(arrows) || arrows < -2.0L) return c_make(NAN, NAN);
    if (arrows == -2.0L) return c_sub_real(x, 1.0L);
    if (arrows == -1.0L) return c_sub(x, base);
    if (arrows == 0.0L) return c_div(x, base);
    if (arrows == 1.0L)
    {
        cld_t lb = c_log(base);
        if (c_abs(lb) == 0.0L) return c_make(NAN, NAN);
        return c_div(c_log(x), lb);
    }
    if (arrows > 100.0L) return chyper_log(base, x, 100.0L);

    bool backward_first = c_re(chyper_frac_inv(base, x)) < 0.0L;
    for (int32_t pass = 0; pass < 2; ++pass)
    {
        bool backward = (pass == 0) ? backward_first : backward_first == false;
        cld_t y = x;
        cld_t h = c_make(0.0L, 0.0L);
        for (int32_t i = 0; i < 64; ++i)
        {
            cld_t f = chyper_frac_inv(base, y);
            if (clog_in_strip(f))
            {
                cld_t candidate = c_add(h, f);
                cld_t check = carrow(base, candidate, arrows);
                if (c_isnan(check) == false && c_isinf(check) == false && c_close(check, x)) return candidate;
            }

            if (backward)
            {
                y = carrow(base, y, arrows - 1.0L);
                h = c_sub_real(h, 1.0L);
            }
            else
            {
                y = (arrows == 2.0L) ? c_div(c_log(y), c_log(base)) : chyper_log(base, y, arrows - 1.0L);
                h = c_add_real(h, 1.0L);
            }
            if (c_isnan(y) || c_isinf(y) || c_abs(y) > 1e6L) break;
        }
    }
    return c_make(NAN, NAN);
}

// Complex Lambert W (principal) -----------------------------------------------------------------------------------------------

static inline cld_t c_lambert_w(cld_t z)
{
    const long double inv_e = expl(-1.0L);
    const cld_t branch_point = c_make(-inv_e, 0.0L);
    if (c_isnan(z)) return c_make(NAN, NAN);
    if (c_abs(z) == 0.0L) return c_make(0.0L, 0.0L);
    if (c_isinf(z)) return c_log(z);

    cld_t w = c_make(0.0L, 0.0L);
    cld_t bp_delta = c_mul_real(c_sub(z, branch_point), 2.0L * expl(1.0L));
    if (c_abs(c_sub(z, branch_point)) < 0.25L)
    {
        cld_t p = c_sqrt(bp_delta);
        cld_t p2 = c_mul(p, p);
        cld_t p3 = c_mul(p2, p);
        cld_t p4 = c_mul(p3, p);
        cld_t p5 = c_mul(p4, p);
        cld_t series = c_sub_real(p, 1.0L);
        series = c_sub(series, c_div_real(p2, 3.0L));
        series = c_add(series, c_mul_real(p3, 11.0L / 72.0L));
        series = c_sub(series, c_mul_real(p4, 43.0L / 540.0L));
        series = c_add(series, c_mul_real(p5, 769.0L / 17280.0L));
        w = series;
    }
    else if (c_abs(z) < 0.1L)
    {
        cld_t z2 = c_mul(z, z);
        cld_t z3 = c_mul(z2, z);
        cld_t z4 = c_mul(z3, z);
        cld_t z5 = c_mul(z4, z);
        cld_t series = c_sub(z, z2);
        series = c_add(series, c_mul_real(z3, 1.5L));
        series = c_sub(series, c_mul_real(z4, 8.0L / 3.0L));
        series = c_add(series, c_mul_real(z5, 125.0L / 24.0L));
        w = series;
    }
    else if (c_abs(z) < 1.5L && c_abs(c_add_real(z, 1.0L)) > 16.0L * LDBL_EPSILON)
    {
        w = c_log(c_add_real(z, 1.0L));
    }
    else
    {
        cld_t l1 = c_log(z);
        cld_t l2 = c_log(l1);
        w = c_add(c_sub(l1, l2), c_div(l2, l1));
    }

    for (int32_t i = 0; i < 200; ++i)
    {
        cld_t ew = c_exp(w);
        cld_t f = c_sub(c_mul(w, ew), z);
        cld_t wp1 = c_add_real(w, 1.0L);
        if (c_abs(wp1) <= 8.0L * LDBL_EPSILON) break;

        cld_t den = c_sub(c_mul(ew, wp1), c_div(c_mul(c_add_real(w, 2.0L), f), c_add(wp1, wp1)));
        if (c_abs(den) == 0.0L || c_isnan(den) || c_isinf(den)) break;

        cld_t step = c_div(f, den);
        if (c_isnan(step) || c_isinf(step)) break;

        long double lambda = 1.0L;
        bool accepted = false;
        for (int32_t j = 0; j < 24; ++j)
        {
            cld_t trial = c_sub(w, c_mul_real(step, lambda));
            cld_t tf = c_sub(c_mul(trial, c_exp(trial)), z);
            if (c_isnan(tf) == false && c_isinf(tf) == false && c_abs(tf) < c_abs(f))
            {
                w = trial;
                accepted = true;
                break;
            }
            lambda *= 0.5L;
        }
        if (accepted == false) break;
        if (c_abs(step) <= 8.0L * LDBL_EPSILON * (1.0L + c_abs(w))) break;
    }

    cld_t residual = c_sub(c_mul(w, c_exp(w)), z);
    return (c_isnan(residual) == false && c_isinf(residual) == false &&
            c_abs(residual) <= 128.0L * LDBL_EPSILON * (1.0L + c_abs(z)))
               ? w
               : c_make(NAN, NAN);
}

static inline cld_t c_root_newton(cld_t x, cld_t y, long double arrows, cld_t b)
{
    long double scale = 1.0L + c_abs(x);
    cld_t f = c_sub(carrow(b, y, arrows), x);
    if (c_finite(f) == false) return c_make(NAN, NAN);

    for (int32_t it = 0; it < 160; ++it)
    {
        if (c_abs(f) <= 64.0L * LDBL_EPSILON * scale) return b;

        long double h = cbrtl(LDBL_EPSILON) * (1.0L + c_abs(b));
        cld_t hc = c_make(h, 0.0L);
        cld_t fp = carrow(c_add(b, hc), y, arrows);
        cld_t fm = carrow(c_sub(b, hc), y, arrows);
        if (c_finite(fp) == false || c_finite(fm) == false) return c_make(NAN, NAN);
        cld_t d = c_div(c_sub(fp, fm), c_add(hc, hc));
        if (c_finite(d) == false || c_abs(d) <= LDBL_MIN) return c_make(NAN, NAN);

        cld_t step = c_div(f, d);
        if (c_finite(step) == false) return c_make(NAN, NAN);

        long double lambda = 1.0L;
        bool moved = false;
        for (int32_t k = 0; k < 48; ++k)
        {
            cld_t next = c_sub(b, c_mul_real(step, lambda));
            cld_t nf = c_sub(carrow(next, y, arrows), x);
            if (c_finite(nf) && c_abs(nf) < c_abs(f))
            {
                b = next;
                f = nf;
                moved = true;
                break;
            }
            lambda *= 0.5L;
        }
        if (moved == false) break;
    }

    return (c_finite(f) && c_abs(f) <= 256.0L * LDBL_EPSILON * scale) ? b : c_make(NAN, NAN);
}

static inline cld_t chyper_root(cld_t x, cld_t y, long double arrows)
{
    if (c_isnan(x) || c_isnan(y) || isnan(arrows) || arrows < -1.0L) return c_make(NAN, NAN);
    if (arrows == -1.0L) return c_sub(x, y);
    if (arrows == 0.0L) return c_div(x, y);
    if (arrows == 1.0L) return c_pow(x, c_div(c_make(1.0L, 0.0L), y));
    if (c_abs(y) == 0.0L) return c_make(NAN, NAN);
    if (c_close(y, c_make(1.0L, 0.0L))) return x;
    if (c_close(x, c_make(1.0L, 0.0L))) return c_make(1.0L, 0.0L);

    if (c_im(x) == 0.0L && c_im(y) == 0.0L && c_re(x) > 0.0L && c_re(y) > 0.0L && arrows == floorl(arrows))
    {
        long double r = hyper_root(c_re(x), c_re(y), arrows);
        if (isfinite(r) && r > 0.0L)
        {
            cld_t candidate = c_make(r, 0.0L);
            cld_t check = carrow(candidate, y, arrows);
            if (c_finite(check) && c_close(check, x)) return candidate;
        }
    }

    cld_t guesses[3] = { 0 };
    guesses[0] = c_pow(x, c_div(c_make(1.0L, 0.0L), y));
    guesses[1] = c_exp(c_div(c_log(x), y));
    guesses[2] = c_make(1.0L, 0.0L);

    if (arrows == 2.0L && c_close(y, c_make(2.0L, 0.0L)))
    {
        cld_t w = c_lambert_w(c_log(x));
        if (c_finite(w)) guesses[0] = c_exp(w);
    }

    cld_t best = c_make(NAN, NAN);
    long double best_error = INFINITY;
    for (int32_t i = 0; i < 3; ++i)
    {
        if (c_finite(guesses[i]) == false) continue;
        cld_t root = c_root_newton(x, y, arrows, guesses[i]);
        if (c_finite(root) == false) continue;
        cld_t residual = c_sub(carrow(root, y, arrows), x);
        long double err = c_abs(residual);
        if (err < best_error)
        {
            best = root;
            best_error = err;
        }
    }
    return best;
}

// Complex Ackermann & Graham --------------------------------------------------------------------------------------------------

static inline cld_t cackermann(uint64_t m, cld_t n)
{
    if (m == 0) return c_add_real(n, 1.0L);
    if (m == 1) return c_add_real(n, 2.0L);
    if (m == 2) return c_add_real(c_add(n, n), 3.0L);

    cld_t ans = carrow(c_make(2.0L, 0.0L), c_add_real(n, 3.0L), (long double)(m - 2));
    return c_isinf(ans) ? ans : c_sub_real(ans, 3.0L);
}

static inline cld_t cackermann_frac(long double m, cld_t n)
{
    if (isnan(m) || isfinite(m) == false || m < 0.0L || c_isnan(n) || m > (long double)(UINT64_MAX - 1))
        return c_make(NAN, NAN);

    long double whole_f = floorl(m);
    long double frac = m - whole_f;
    uint64_t k = (uint64_t)whole_f;
    cld_t y0 = cackermann(k, n);
    if (frac <= (4.0L * LDBL_EPSILON)) return y0;

    cld_t y1 = cackermann(k + 1, n);
    if (c_finite(y0) == false || c_finite(y1) == false) return c_make(NAN, NAN);
    return c_geometric_interp(y0, y1, frac);
}

static inline cld_t cgraham_step_inv(cld_t base, cld_t target)
{
    if (c_isnan(base) || c_isnan(target) || c_im(base) != 0.0L || c_im(target) != 0.0L || isfinite(c_re(base)) == false ||
        isfinite(c_re(target)) == false || c_re(base) <= 1.0L)
        return c_make(NAN, NAN);

    long double t = c_re(target);
    long double f0 = c_re(c_mul(base, base));
    long double f1 = c_re(c_pow(base, base));
    long double f2 = c_re(carrow(base, base, 2.0L));

    if (isfinite(f0) == false || isfinite(f1) == false || isfinite(f2) == false || (f1 > f0 && f2 > f1) == false)
        return c_make(NAN, NAN);

    long double tol = 8.0L * LDBL_EPSILON * (1.0L + fabsl(t));
    if (fabsl(t - f0) <= tol) return c_make(0.0L, 0.0L);
    if (fabsl(t - f1) <= tol) return c_make(1.0L, 0.0L);
    if (fabsl(t - f2) <= tol) return c_make(2.0L, 0.0L);
    if (t < f0) return c_make(NAN, NAN);

    long double low = 0.0L;
    long double high = 2.0L;
    long double low_value = f0;
    long double high_value = f2;

    if (t > f2)
    {
        low = 2.0L;
        low_value = f2;
        high = 4.0L;
        for (;;)
        {
            high_value = c_re(carrow(base, base, high));
            if (isnan(high_value) || high_value <= low_value) return c_make(NAN, NAN);
            if (isinf(high_value) || high_value >= t) break;
            low = high;
            low_value = high_value;
            if (high >= 100.0L) return c_make(NAN, NAN);
            high += high;
            if (high > 100.0L) high = 100.0L;
        }
    }

    for (int32_t i = 0; i < 256; ++i)
    {
        long double mid = low + (high - low) * 0.5L;
        long double guess = c_re(carrow(base, base, mid));
        if (isnan(guess) || guess < low_value || guess > high_value) return c_make(NAN, NAN);
        if (isinf(guess) || guess >= t)
        {
            high = mid;
            high_value = guess;
        }
        else
        {
            low = mid;
            low_value = guess;
        }

        if (high - low <= 8.0L * LDBL_EPSILON * (1.0L + fabsl(mid))) break;
    }

    long double result = low + (high - low) * 0.5L;
    long double check = c_re(carrow(base, base, result));
    return (isfinite(check) && fabsl(check - t) <= 1e-10L * (1.0L + fabsl(t))) ? c_make(result, 0.0L) : c_make(NAN, NAN);
}

static inline cld_t cgraham(long double steps, cld_t base)
{
    if (isnan(steps) || isfinite(steps) == false || c_isnan(base) || steps < 0.0L || steps > 100000.0L) return c_make(NAN, NAN);

    long double whole_f = floorl(steps);
    long double frac = steps - whole_f;
    uint64_t whole = (uint64_t)whole_f;

    cld_t ans = c_make(4.0L, 0.0L);
    for (uint64_t i = 0; i < whole; ++i)
    {
        if (c_isnan(ans) || c_isinf(ans)) return ans;
        if (fabsl(c_im(ans)) > 64.0L * LDBL_EPSILON * (1.0L + fabsl(c_re(ans)))) return c_make(NAN, NAN);
        ans = carrow(base, base, c_re(ans));
    }

    if (frac <= (4.0L * LDBL_EPSILON)) return ans;
    if (c_finite(ans) == false) return c_make(NAN, NAN);
    if (fabsl(c_im(ans)) > 64.0L * LDBL_EPSILON * (1.0L + fabsl(c_re(ans)))) return c_make(NAN, NAN);

    cld_t next = carrow(base, base, c_re(ans));
    if (c_finite(next) == false) return c_make(NAN, NAN);
    return c_geometric_interp(ans, next, frac);
}

// Complex Conway Chained Arrow Notation ---------------------------------------------------------------------------------------

static inline cld_t carrow_up_arrow_int(cld_t base, int32_t arrows, long double height, int32_t depth)
{
    if (depth > 2000) return c_make(INFINITY, 0.0L);
    if (c_isnan(base) || isfinite(height) == false || height < 0.0L) return c_make(NAN, NAN);
    if (height == 0.0L) return c_make(1.0L, 0.0L);
    if (height == 1.0L) return base;
    if (arrows <= 1) return c_pow(base, c_make(height, 0.0L));
    if (arrows == 2)
    {
        // Guard before the iterative tower: height is unbounded here, so a huge
        // height would spin forever instead of tripping the depth guard below.
        if (height > 10000.0L) return c_make(INFINITY, 0.0L);
        cld_t res = base;
        for (long double i = 1.0L; i < height; ++i) res = c_pow(base, res);
        return res;
    }
    if (height > 10000.0L) return c_make(INFINITY, 0.0L);
    cld_t prev = carrow_up_arrow_int(base, arrows, height - 1.0L, depth + 1);
    if (c_isnan(prev)) return c_make(NAN, NAN);
    if (c_isinf(prev)) return c_make(INFINITY, 0.0L);
    return carrow_up_arrow_int(base, arrows - 1, c_re(prev), depth + 1);
}

static inline cld_t carrow_chain_rec(const cld_t* C, size_t n, int32_t depth);

static inline cld_t carrow_chain(const cld_t* C, size_t n)
{
    return carrow_chain_rec(C, n, 0);
}

static inline cld_t carrow_chain_rec(const cld_t* C, size_t n, int32_t depth)
{
    if (depth > 100) return c_make(NAN, NAN);
    if (n == 0) return c_make(1.0L, 0.0L);
    if (n == 1) return C[0];
    if (n == 2) return c_pow(C[0], C[1]);
    if (n == 3)
    {
        cld_t a = C[0];
        long double b = c_re(C[1]);
        long double arrows = c_re(C[2]);
        if (c_isnan(a) || c_im(C[1]) != 0.0L || c_im(C[2]) != 0.0L) return c_make(NAN, NAN);
        if (b < 0.0L || arrows < 0.0L) return c_make(NAN, NAN);
        if (fabsl(b - floorl(b)) > 4.0L * LDBL_EPSILON) return c_make(NAN, NAN);
        if (fabsl(arrows - floorl(arrows)) > 4.0L * LDBL_EPSILON) return c_make(NAN, NAN);
        return carrow_up_arrow_int(a, (int32_t)floorl(arrows), floorl(b), 0);
    }
    if (n > 64) return c_make(NAN, NAN);
    long double x = c_re(C[n - 2]);
    long double y = c_re(C[n - 1]);
    if (c_im(C[n - 2]) != 0.0L || c_im(C[n - 1]) != 0.0L) return c_make(NAN, NAN);
    if (isfinite(x) == false || isfinite(y) == false) return c_make(NAN, NAN);
    if (y == 1.0L) return carrow_chain_rec(C, n - 1, depth + 1);
    if (x == 1.0L) return carrow_chain_rec(C, n - 2, depth + 1);
    if (x < 2.0L || y < 2.0L) return c_make(NAN, NAN);
    long double a = x - 1.0L;
    long double b = y - 1.0L;
    if (fabsl(a - floorl(a)) > 4.0L * LDBL_EPSILON) return c_make(NAN, NAN);
    if (fabsl(b - floorl(b)) > 4.0L * LDBL_EPSILON) return c_make(NAN, NAN);
    cld_t tmp[64] = { 0 };
    for (size_t i = 0; i < n - 2; ++i) tmp[i] = C[i];
    tmp[n - 2] = c_make(a, 0.0L);
    tmp[n - 1] = c_make(y, 0.0L);
    cld_t V = carrow_chain_rec(tmp, n, depth + 1);
    if (c_isnan(V)) return c_make(NAN, NAN);
    if (c_isinf(V)) return c_make(INFINITY, 0.0L);
    if (c_im(V) != 0.0L && fabsl(c_im(V)) > 4.0L * LDBL_EPSILON * (1.0L + fabsl(c_re(V)))) return c_make(NAN, NAN);
    tmp[n - 2] = c_make(c_re(V), 0.0L);
    tmp[n - 1] = c_make(b, 0.0L);
    return carrow_chain_rec(tmp, n, depth + 1);
}

#endif // HYPER_H
