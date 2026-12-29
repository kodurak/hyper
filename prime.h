#ifndef PRIME_H
#define PRIME_H

// -----------------------------------------------------------------------------
//
// prime.h - 1.0.0
// Copyright (C) 2026
//
// Prime counting with cached Meissel-style pi values, sieves, nth-prime
// search with bounds, Euler phi evaluation and Mersenne prime lookup,
// all in portable C99.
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
// Define PRIME_IMPLEMENTATION in exactly one C translation unit before
// including this header. Please refer to README.md for more details.
//
// -----------------------------------------------------------------------------

#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>

#define memory_free(x)                                                                                                         \
    do                                                                                                                         \
    {                                                                                                                          \
        free(x);                                                                                                               \
        x = NULL;                                                                                                              \
    }                                                                                                                          \
    while (0)

static inline uint64_t isqrt_u64(uint64_t n)
{
    if (n < 2) return n;
    uint64_t x = (uint64_t)sqrtl((long double)n);
    while (x > 0 && x > n / x) --x;
    while ((x + 1) <= n / (x + 1)) ++x;
    return x;
}

static inline uint64_t icbrt_u64(uint64_t n)
{
    if (n < 1) return 0;
    uint64_t x = (uint64_t)cbrt((double)n);
    if (x < 1) x = 1;
    while (x * x * x > n) --x;
    while ((x + 1) * (x + 1) * (x + 1) <= n) ++x;
    return x;
}

static inline uint32_t* small_primes_u32(uint32_t n, uint32_t* count_out)
{
    *count_out = 0;
    if (n < 2) return malloc(sizeof(uint32_t));
    uint8_t* is_prime = malloc((size_t)n + 1);
    if (is_prime == NULL) return NULL;
    for (size_t i = 0; i <= (size_t)n; ++i) is_prime[i] = true;
    is_prime[0] = false;
    if (n >= 1) is_prime[1] = false;
    for (uint32_t p = 2; (uint64_t)p * p <= n; ++p)
    {
        if (is_prime[p])
        {
            for (uint64_t i = (uint64_t)(p + p); i <= n; i += p) is_prime[i] = false;
        }
    }
    uint32_t* primes = malloc((size_t)(n + 1) * sizeof(uint32_t));
    if (primes == NULL)
    {
        free(is_prime);
        is_prime = NULL;
        return NULL;
    }
    uint32_t c = 0;
    for (uint32_t p = 2; p <= n; ++p)
    {
        if (is_prime[p]) primes[c++] = p;
    }
    free(is_prime);
    is_prime = NULL;
    *count_out = c;
    return primes;
}

static inline uint64_t reference_pi(uint64_t x)
{
    if (x < 2) return 0;
    uint8_t* is_prime = malloc((size_t)x + 1);
    if (is_prime == NULL) return 0;
    for (uint64_t i = 0; i <= x; ++i) is_prime[i] = true;
    is_prime[0] = false;
    is_prime[1] = false;
    for (uint64_t p = 2; p <= x / p; ++p)
    {
        if (is_prime[p])
        {
            for (uint64_t i = p + p; i <= x; i += p) is_prime[i] = false;
        }
    }
    uint64_t count = 0;
    for (uint64_t p = 2; p <= x; ++p)
    {
        if (is_prime[p]) ++count;
    }
    free(is_prime);
    is_prime = NULL;
    return count;
}

typedef struct {
    uint64_t key;
    uint64_t value;
} map_entry_t;

typedef struct {
    map_entry_t* entries;
    size_t cap;
    size_t size;
} map_t;

static inline bool map_init(map_t* m, size_t cap)
{
    size_t c = 16;
    while (c < cap) c <<= 1;
    m->cap = c;
    m->size = 0;
    m->entries = calloc(c, sizeof(map_entry_t));
    if (m->entries == NULL)
    {
        m->cap = 0;
        m->size = 0;
        return false;
    }
    for (size_t i = 0; i < c; ++i) m->entries[i].key = UINT64_MAX;
    return true;
}

static inline uint64_t map_hash(uint64_t key)
{
    key ^= key >> 33;
    key *= 0xff51afd7ed558ccdULL;
    key ^= key >> 33;
    key *= 0xc4ceb9fe1a85ec53ULL;
    key ^= key >> 33;
    return key;
}

static inline size_t map_slot(const map_t* m, uint64_t key)
{
    return (size_t)(map_hash(key) & (m->cap - 1));
}

static inline bool map_get(map_t* m, uint64_t key, uint64_t* value)
{
    if (m->entries == NULL || m->cap == 0) return false;
    size_t i = map_slot(m, key);
    size_t seen = 0;
    while (m->entries[i].key != UINT64_MAX)
    {
        if (m->entries[i].key == key)
        {
            *value = m->entries[i].value;
            return true;
        }
        i = (i + 1) & (m->cap - 1);
        if (++seen >= m->cap) return false;
    }
    return false;
}

static inline bool map_grow(map_t* m)
{
    size_t new_cap = m->cap << 1;
    map_entry_t* new_entries = calloc(new_cap, sizeof(map_entry_t));
    if (new_entries == NULL) return false;
    for (size_t i = 0; i < new_cap; ++i) new_entries[i].key = UINT64_MAX;
    for (size_t i = 0; i < m->cap; ++i)
    {
        if (m->entries[i].key != UINT64_MAX)
        {
            size_t j = (size_t)(map_hash(m->entries[i].key) & (new_cap - 1));
            while (new_entries[j].key != UINT64_MAX) j = (j + 1) & (new_cap - 1);
            new_entries[j] = m->entries[i];
        }
    }
    memory_free(m->entries);
    m->entries = new_entries;
    m->cap = new_cap;
    return true;
}

static inline void map_put(map_t* m, uint64_t key, uint64_t value)
{
    if (m->entries == NULL || m->cap == 0) return;
    if ((m->size + 1) * 4 > m->cap * 3 && map_grow(m) == false) return;
    size_t i = map_slot(m, key);
    size_t seen = 0;
    while (m->entries[i].key != UINT64_MAX && m->entries[i].key != key)
    {
        i = (i + 1) & (m->cap - 1);
        if (++seen >= m->cap) return;
    }
    if (m->entries[i].key == UINT64_MAX) m->size++;
    m->entries[i].key = key;
    m->entries[i].value = value;
}

static inline void map_free(map_t* m)
{
    free(m->entries);
    m->entries = NULL;
    m->cap = 0;
    m->size = 0;
}

// Cache state is instantiated in exactly one translation unit: that unit
// defines PRIME_IMPLEMENTATION before including this header, and every other
// unit sees the extern declarations, so all units share one cache instead of
// each getting a private copy.
#ifdef PRIME_IMPLEMENTATION
#undef PRIME_IMPLEMENTATION
map_t g_phi_map = { NULL, 0, 0 };
map_t* g_pi_map = NULL;
map_t g_primes_cache = { NULL, 0, 0 };
void** g_primes_ptrs = NULL;
size_t g_primes_n = 0;
size_t g_primes_cap = 0;
#else
extern map_t g_phi_map;
extern map_t* g_pi_map;
extern map_t g_primes_cache;
extern void** g_primes_ptrs;
extern size_t g_primes_n;
extern size_t g_primes_cap;
#endif

static inline void ensure_phi_map(void)
{
    if (g_phi_map.entries == NULL) map_init(&g_phi_map, 1u << 20);
}

static inline void ensure_primes_cache(void)
{
    if (g_primes_cache.entries == NULL) map_init(&g_primes_cache, 1u << 16);
}

typedef struct {
    uint32_t* primes;
    uint32_t count;
} prime_list_t;

static inline const uint32_t* cached_primes(uint32_t n, uint32_t* count_out)
{
    ensure_primes_cache();
    uint64_t v = 0;
    if (map_get(&g_primes_cache, (uint64_t)n, &v) && v != 0)
    {
        prime_list_t* pl = (prime_list_t*)v;
        *count_out = pl->count;
        return pl->primes;
    }
    uint32_t c = 0;
    uint32_t* p = small_primes_u32(n, &c);
    if (p == NULL)
    {
        *count_out = 0;
        return NULL;
    }
    prime_list_t* pl = malloc(sizeof(prime_list_t));
    if (pl == NULL)
    {
        memory_free(p);
        *count_out = c;
        return p;
    }
    pl->primes = p;
    pl->count = c;
    if (g_primes_n >= g_primes_cap)
    {
        size_t newcap = (g_primes_cap != 0) ? g_primes_cap * 2 : 64;
        void** np = realloc(g_primes_ptrs, newcap * sizeof(void*));
        if (np == NULL)
        {
            memory_free(pl);
            *count_out = c;
            return p;
        }
        g_primes_ptrs = np;
        g_primes_cap = newcap;
    }
    g_primes_ptrs[g_primes_n++] = pl;
    map_put(&g_primes_cache, (uint64_t)n, (uint64_t)pl);
    *count_out = c;
    return p;
}

static inline uint64_t phi_val(uint64_t x, uint32_t a, const uint32_t* primes_cbrt)
{
    if (x == 0 || a == 0) return x;
    ensure_phi_map();
    // Pack (x, a) into one 64-bit key: a = pi(cbrt(x)) < 2^18 for every x < 2^64,
    // so 18 bits hold a + 1 and the remaining 46 bits hold x exactly for x < 2^46.
    uint64_t key = (((uint64_t)a + 1) << 46) | (x & ((1ULL << 46) - 1));
    uint64_t v = 0;
    if (map_get(&g_phi_map, key, &v)) return v;
    uint64_t prev = phi_val(x, a - 1, primes_cbrt);
    uint32_t p_a = primes_cbrt[a - 1];
    uint64_t xp = x / p_a;
    uint64_t sub = (xp == 0) ? 0 : phi_val(xp, a - 1, primes_cbrt);
    uint64_t result = prev - sub;
    map_put(&g_phi_map, key, result);
    return result;
}

static inline uint64_t pi_global(uint64_t x)
{
    if (g_pi_map != NULL)
    {
        uint64_t v = 0;
        if (map_get(g_pi_map, x, &v)) return v;
    }

    uint64_t result = 0;
    if (x < 10000)
    {
        result = reference_pi(x);
        if (result == 0 && x >= 2) return 0;
    }
    else
    {
        uint64_t x_sqrt = isqrt_u64(x);
        uint64_t y = icbrt_u64(x);
        uint32_t n_cbrt = 0;
        const uint32_t* primes_cbrt = cached_primes((uint32_t)y, &n_cbrt);
        if (primes_cbrt == NULL) return 0;
        uint32_t a = n_cbrt;

        uint32_t n_sqrt = 0;
        const uint32_t* primes_sqrt = cached_primes((uint32_t)x_sqrt, &n_sqrt);
        if (primes_sqrt == NULL) return 0;

        uint64_t phi = phi_val(x, a, primes_cbrt);

        uint64_t sum = 0;
        for (uint32_t j = a; j < n_sqrt; ++j)
        {
            uint32_t p_j = primes_sqrt[j];
            uint64_t p = pi_global(x / p_j);
            if (p == 0) return 0;
            sum += p - j;
        }
        result = phi + a - 1 - sum;
    }
    if (g_pi_map != NULL) map_put(g_pi_map, x, result);
    return result;
}

static inline void pi_cache_init(void)
{
    if (g_pi_map == NULL) g_pi_map = calloc(1, sizeof(map_t));
    if (g_pi_map != NULL) map_init(g_pi_map, 1u << 20);
}

static inline void reset_pi_cache(void)
{
    if (g_pi_map != NULL)
    {
        map_free(g_pi_map);
        memory_free(g_pi_map);
    }
    if (g_phi_map.entries != NULL) map_free(&g_phi_map);
    if (g_primes_cache.entries != NULL) map_free(&g_primes_cache);
    for (size_t i = 0; i < g_primes_n; ++i)
    {
        prime_list_t* pl = (prime_list_t*)g_primes_ptrs[i];
        memory_free(pl->primes);
        memory_free(pl);
    }
    memory_free(g_primes_ptrs);
    g_primes_n = 0;
    g_primes_cap = 0;
}

// Upper bound on the n-th prime, used to size prime sieves before an exact search.
static inline uint64_t nth_prime_upper(uint64_t n)
{
    if (n < 6) return 15;
    double ln = log((double)n);
    double ln_ln = (ln > 1.0) ? log(ln) : 1.0;
    return (uint64_t)((double)n * (ln + ln_ln) * 1.5) + 16;
}

static inline uint64_t nth_prime(uint64_t n)
{
    if (n < 1) return 0;
    reset_pi_cache();
    pi_cache_init();

    uint64_t lo = 1;
    double ln = log((double)n);
    double ln_ln = (ln > 1.0) ? log(ln) : 1.0;
    double bound = (double)n * (ln + ln_ln) * 1.5 + 16;
    uint64_t high = (uint64_t)bound;
    if (n < 6) high = 1000;

    while (lo + 1 < high)
    {
        uint64_t mid = lo + (uint64_t)((high - lo) * 0.5);
        uint64_t p = pi_global(mid);
        if (p < n)
            lo = mid;
        else
            high = mid;
    }
    uint64_t ans = high;
    reset_pi_cache();
    return ans;
}

static inline long double nth_mersenne_prime(long double n)
{
    if (isfinite(n) == false || floorl(n) != n || n < 1.0L) return NAN;
    if (n > 14.0L) return INFINITY;
    static const long double mersenne[] = {
        3.0L,
        7.0L,
        31.0L,
        127.0L,
        8191.0L,
        131071.0L,
        524287.0L,
        2147483647.0L,
        2305843009213693951.0L,
        618970019642690137449562111.0L,
        162259276829213363391578010288127.0L,
        170141183460469231731687303715884105727.0L,
        6864797660130609714981900799081393217269435300143305409394463459185543183397656052122559640661454554977296311391480858037121987999716643812574028291115057151.0L,
        531137992816767098689588206552468627329593117727031923199444138200403559860852242739162502265229285668889329486246501015346579337652707239409519978766587351943831270835393219031728127.0L
    };
    // 2^p - 1 has p significant bits, so an entry is exact exactly while p
    // fits the long double mantissa: up to 2^61 - 1 on the 80-bit extended
    // type (64 bits), up to 2^31 - 1 on binary64 long double (53 bits).
    // Beyond that the value lies closer to 2^p than to the next
    // representable number below it, so the literal rounds up to exactly
    // 2^p and the trailing -1 is lost. Use nth_mersenne_exponent for the
    // exact exponents.
    return mersenne[(int32_t)n - 1];
}

// Exact exponent p of the n-th Mersenne prime (2^p - 1), or 0 when n is
// outside 1..14. Unlike nth_mersenne_prime this is exact for every entry:
// the exponents themselves are far below 2^64.
static inline uint64_t nth_mersenne_exponent(uint32_t n)
{
    static const uint64_t exponents[14] = { 2, 3, 5, 7, 13, 17, 19, 31, 61, 89, 107, 127, 521, 607 };
    if ((n < 1) || (n > 14)) return 0;
    return exponents[n - 1];
}

#endif // PRIME_H
