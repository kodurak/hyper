// -----------------------------------------------------------------------------
//
// test.c - merged regression tests for hyper.h, factorial.h and prime.h.
//
// Build and run:
//     clang test.c -o test.exe "@compile_flags.txt" && test.exe
//
// All expected values are hand-verified small cases; nothing here depends on
// platform-specific long double precision beyond ~1e-9 relative tolerance.
//
// -----------------------------------------------------------------------------

#include <stdio.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>

// prime.h must come before factorial.h: the primorial block in factorial.h
// is only enabled when PRIME_H is defined. This TU hosts the single
// PRIME_IMPLEMENTATION copy of prime.h's shared cache state.
#define PRIME_IMPLEMENTATION
#include "prime.h"
#include "factorial.h"
#include "hyper.h"

static int32_t g_checks = 0;
static int32_t g_failures = 0;

static void report(const char* name, bool ok)
{
    ++g_checks;
    if (ok == false) ++g_failures;
    printf("%-40s %s\n", name, (ok == false) ? "FAIL" : "ok");
}

static bool near_ld(long double got, long double want)
{
    if (isnan(want)) return isnan(got);
    if (isinf(want)) return isinf(got) && ((got > 0.0L) == (want > 0.0L));
    if (isinf(got) || isnan(got)) return false;
    return fabsl(got - want) <= 1e-9L * (1.0L + fabsl(want));
}

static void expect_ld(const char* name, long double got, long double want)
{
    report(name, near_ld(got, want));
}

static void expect_u64(const char* name, uint64_t got, uint64_t want)
{
    bool ok = (got == want);
    if (ok == false) printf("%-40s got %llu, want %llu\n", name, (unsigned long long)got, (unsigned long long)want);
    report(name, ok);
}

static void expect_cld(const char* name, cld_t got, long double want_re)
{
    bool ok = near_ld(c_re(got), want_re) && (fabsl(c_im(got)) <= 1e-9L);
    report(name, ok);
}

static void expect_cplx(const char* name, cplx_t got, long double want_re)
{
    bool ok = near_ld(got.re, want_re) && (fabsl(got.im) <= 1e-9L);
    report(name, ok);
}

// -----------------------------------------------------------------------------
// prime.h
// -----------------------------------------------------------------------------

static void test_prime(void)
{
    expect_u64("pi_global(100)", pi_global(100), 25);
    expect_u64("pi_global(1000)", pi_global(1000), 168);
    expect_u64("pi_global(10000)", pi_global(10000), 1229);
    expect_u64("pi_global(100000)", pi_global(100000), 9592);
    expect_u64("pi_global(1000000)", pi_global(1000000), 78498);

    expect_u64("nth_prime(1)", nth_prime(1), 2);
    expect_u64("nth_prime(2)", nth_prime(2), 3);
    expect_u64("nth_prime(10)", nth_prime(10), 29);
    expect_u64("nth_prime(100)", nth_prime(100), 541);
    expect_u64("nth_prime(1000)", nth_prime(1000), 7919);
    expect_u64("nth_prime(10000)", nth_prime(10000), 104729);

    uint64_t p100k = nth_prime(100000);
    expect_u64("nth_prime(100000)", p100k, 1299709);
    expect_u64("pi_global(nth_prime(100000))", pi_global(p100k), 100000);

    bool bounds_ok = (nth_prime_upper(10) >= 29) && (nth_prime_upper(100) >= 541) && (nth_prime_upper(10000) >= 104729);
    report("nth_prime_upper bounds", bounds_ok);

    expect_ld("nth_mersenne_prime(1)", nth_mersenne_prime(1.0L), 3.0L);
    expect_ld("nth_mersenne_prime(4)", nth_mersenne_prime(4.0L), 127.0L);
    expect_ld("nth_mersenne_prime(0)", nth_mersenne_prime(0.0L), NAN);

    expect_u64("nth_mersenne_exponent(1)", nth_mersenne_exponent(1), 2);
    expect_u64("nth_mersenne_exponent(9)", nth_mersenne_exponent(9), 61);
    expect_u64("nth_mersenne_exponent(14)", nth_mersenne_exponent(14), 607);
    expect_u64("nth_mersenne_exponent(15)", nth_mersenne_exponent(15), 0);
#if LDBL_MANT_DIG >= 64
    report("nth_mersenne_prime(9) exact (2^61 - 1)", nth_mersenne_prime(9.0L) == 2305843009213693951.0L);
#endif
}

// -----------------------------------------------------------------------------
// hyper.h - real plane
// -----------------------------------------------------------------------------

static void test_hyper(void)
{
    expect_ld("hyper(2,3,0)", hyper(2.0L, 3.0L, 0.0L), 6.0L);
    expect_ld("hyper(2,3,1)", hyper(2.0L, 3.0L, 1.0L), 8.0L);
    expect_ld("hyper(2,3,2)", hyper(2.0L, 3.0L, 2.0L), 16.0L);
    expect_ld("hyper(2,4,2)", hyper(2.0L, 4.0L, 2.0L), 65536.0L);
    expect_ld("hyper(3,3,2)", hyper(3.0L, 3.0L, 2.0L), 7625597484987.0L);
    expect_ld("hyper(2,16,2)", hyper(2.0L, 16.0L, 2.0L), INFINITY);
    expect_ld("hyper(1,99,2)", hyper(1.0L, 99.0L, 2.0L), 1.0L);
    expect_ld("hyper(5,3,-1)", hyper(5.0L, 3.0L, -1.0L), 8.0L);

    expect_u64("hyper_count(2.7)", hyper_count(2.7L), 2);
    expect_u64("hyper_count(1e18) clamps", hyper_count(1e18L), 1000000);
    {
        // Regression: a base indistinguishable from the tetration neutral
        // point e^(1/e) makes the iterate creep towards its fixed point at
        // machine speed, so only the step count bounds the work. The old
        // 1e18 clamp let such a call run for seconds (expo = 1e9 here) up to
        // centuries (expo near the clamp); 1e6 keeps it around ~15 ms.
        long double v = hyper(1.4446678610062441L, 1e9L, 2.0L);
        report("hyper neutral band terminates", isfinite(v) && (v >= 1.0L));
    }

    expect_ld("hyper_log(10,100,1)", hyper_log(10.0L, 100.0L, 1.0L), 2.0L);
    expect_ld("hyper_log(2,16,2)", hyper_log(2.0L, 16.0L, 2.0L), 3.0L);
    expect_ld("hyper_log(2,2,2)", hyper_log(2.0L, 2.0L, 2.0L), 1.0L);

    expect_ld("hyper_root(8,3,1)", hyper_root(8.0L, 3.0L, 1.0L), 2.0L);
    expect_ld("hyper_root(1024,2,1)", hyper_root(1024.0L, 2.0L, 1.0L), 32.0L);
    expect_ld("hyper_root(27,2,2)", hyper_root(27.0L, 2.0L, 2.0L), 3.0L);

    expect_ld("lambert_w(0)", lambert_w(0.0L), 0.0L);
    expect_ld("lambert_w(e)", lambert_w(expl(1.0L)), 1.0L);
    expect_ld("lambert_w(2 ln 2)", lambert_w(2.0L * logl(2.0L)), logl(2.0L));

    expect_ld("ackermann(0,5)", ackermann(0.0L, 5.0L), 6.0L);
    expect_ld("ackermann(1,5)", ackermann(1.0L, 5.0L), 7.0L);
    expect_ld("ackermann(2,5)", ackermann(2.0L, 5.0L), 13.0L);
    expect_ld("ackermann(3,3)", ackermann(3.0L, 3.0L), 61.0L);
    expect_ld("ackermann(4,1)", ackermann(4.0L, 1.0L), 65533.0L);

    expect_ld("barnes_g(0)", barnes_g(0.0L), 0.0L);
    expect_ld("barnes_g(3)", barnes_g(3.0L), 1.0L);
    expect_ld("barnes_g(5)", barnes_g(5.0L), 12.0L);

    expect_ld("catalan(0)", catalan(0.0L), 1.0L);
    expect_ld("catalan(4)", catalan(4.0L), 14.0L);

    expect_ld("pell(5)", pell(5.0L), 29.0L);
    expect_ld("jacobsthal(5)", jacobsthal(5.0L), 11.0L);
    expect_ld("perrin(5)", perrin(5.0L), 5.0L);
    expect_ld("central_trinomial(4)", central_trinomial(4.0L), 19.0L);
    expect_ld("partition(5)", partition(5.0L), 7.0L);
    expect_ld("involution(5)", involution(5.0L), 26.0L);
    expect_ld("bell(5)", bell(5.0L), 52.0L);
    expect_ld("schroder(3)", schroder(3.0L), 22.0L);

    expect_ld("nm(5,-1)", nm(5.0L, -1.0L), 15.0L);
    expect_ld("nm(5,0)", nm(5.0L, 0.0L), 120.0L);

    expect_ld("graham(0,3)", graham(0.0L, 3.0L), 4.0L);

    const long double chain_232[3] = { 2.0L, 3.0L, 2.0L };
    expect_ld("conway_chain([2,3,2])", conway_chain(chain_232, 3), 16.0L);

    const long double chain_21[2] = { 2.0L, 1.0L };
    expect_ld("conway_chain([2,1])", conway_chain(chain_21, 2), 2.0L);

    const long double chain_222[3] = { 2.0L, 2.0L, 2.0L };
    expect_ld("conway_chain([2,2,2])", conway_chain(chain_222, 3), 4.0L);

    const long double chain_32[2] = { 3.0L, 2.0L };
    expect_ld("conway_chain([3,2])", conway_chain(chain_32, 2), 9.0L);
}

// -----------------------------------------------------------------------------
// hyper.h - complex plane extensions
// -----------------------------------------------------------------------------

static void test_hyper_complex(void)
{
    const cld_t two = c_make(2.0L, 0.0L);
    const cld_t three = c_make(3.0L, 0.0L);
    const cld_t sixteen = c_make(16.0L, 0.0L);

    expect_cld("carrow(2,3,2)", carrow(two, three, 2.0L), 16.0L);
    expect_cld("chyper_log(2,16,2)", chyper_log(two, sixteen, 2.0L), 3.0L);

    const cld_t chain[3] = { two, three, two };
    expect_cld("carrow_chain([2,3,2])", carrow_chain(chain, 3), 16.0L);

    const cld_t chain21[2] = { two, c_make(1.0L, 0.0L) };
    expect_cld("carrow_chain([2,1])", carrow_chain(chain21, 2), 2.0L);

    const cld_t chain222[3] = { two, two, two };
    expect_cld("carrow_chain([2,2,2])", carrow_chain(chain222, 3), 4.0L);

    expect_cld("c_lambert_w(e)", c_lambert_w(c_make(expl(1.0L), 0.0L)), 1.0L);
    expect_cld("c_lambert_w(0)", c_lambert_w(c_make(0.0L, 0.0L)), 0.0L);

    // Arithmetic helpers.
    expect_cld("c_add", c_add(two, three), 5.0L);
    expect_cld("c_sub", c_sub(three, two), 1.0L);
    expect_cld("c_neg", c_neg(two), -2.0L);
    expect_cld("c_add_real", c_add_real(two, 3.0L), 5.0L);
    expect_cld("c_sub_real", c_sub_real(two, 3.0L), -1.0L);
    expect_cld("c_mul_real", c_mul_real(two, 3.0L), 6.0L);
    expect_cld("c_div_real", c_div_real(two, 4.0L), 0.5L);
    expect_cld("c_mul", c_mul(two, three), 6.0L);
    expect_cld("c_div", c_div(sixteen, two), 8.0L);

    // c_abs(3 + 4i) = 5 and exp(i pi) = -1 (imaginary part ~ 0).
    bool abs_ok = fabsl(c_abs(c_make(3.0L, 4.0L)) - 5.0L) <= 1e-9L;
    report("c_abs(3+4i)", abs_ok);

    cld_t e_ipi = c_exp(c_make(0.0L, 3.14159265358979323846264338327950288L));
    bool eipi_ok = (fabsl(c_re(e_ipi) + 1.0L) <= 1e-9L) && (fabsl(c_im(e_ipi)) <= 1e-9L);
    report("c_exp(i pi)", eipi_ok);
}

// -----------------------------------------------------------------------------
// factorial.h
// -----------------------------------------------------------------------------

static void test_factorial(void)
{
    expect_ld("fib(0)", fib(0.0L), 0.0L);
    expect_ld("fib(1)", fib(1.0L), 1.0L);
    expect_ld("fib(10)", fib(10.0L), 55.0L);
    expect_ld("fib(20)", fib(20.0L), 6765.0L);

    // Integer arguments must be exact via fast doubling (Binet drifts here).
    // F(78) is the last Fibonacci number below 2^53, so it is exact on every
    // long double; the wider drift band needs the 64-bit mantissa of the
    // 80-bit extended type.
    report("fib(78) exact (last below 2^53)", fib(78.0L) == 8944394323791464.0L);
#if LDBL_MANT_DIG >= 64
    report("fib(80) exact", fib(80.0L) == 23416728348467685.0L);
    report("fib(90) exact", fib(90.0L) == 2880067194370816120.0L);
    report("fib(93) exact (last F(n) below 2^64)", fib(93.0L) == 12200160415121876738.0L);
    report("fib(23601) finite (80-bit extended)", isfinite(fib(23601.0L)));
    report("fib(23602) overflows (80-bit extended)", isinf(fib(23602.0L)));
#else
    report("fib(1477) overflows binary64", isinf(fib(1477.0L)));
    report("fib(3000) stays inf, not NaN", isinf(fib(3000.0L)));
#endif
    expect_ld("fib(-4)", fib(-4.0L), -3.0L);
    expect_ld("fib(-5)", fib(-5.0L), 5.0L);
    expect_ld("fib(-6)", fib(-6.0L), -8.0L);
    report("fib(1476) finite", isfinite(fib(1476.0L)));

    expect_ld("fibonorial(2)", fibonorial(2.0L), 1.0L);
    expect_ld("fibonorial(5)", fibonorial(5.0L), 30.0L);
    expect_ld("fibonorial(6)", fibonorial(6.0L), 240.0L);

    expect_ld("fac(5,1,0)", fac(5.0L, 1.0L, 0.0L), 120.0L);
    expect_ld("fac(10,2,0)", fac(10.0L, 2.0L, 0.0L), 3840.0L);
    expect_ld("fac(5,3,0)", fac(5.0L, 3.0L, 0.0L), 10.0L);
    expect_ld("fac_log(5,1,0)", fac_log(5.0L, 1.0L, 0.0L), logl(120.0L));

    expect_ld("hfac(1)", hfac(1.0L), 1.0L);
    expect_ld("hfac(3)", hfac(3.0L), 108.0L);
    expect_ld("hfac(4)", hfac(4.0L), 27648.0L);

    expect_ld("expostfacto(1)", expostfacto(1.0L), 1.0L);
    expect_ld("expostfacto(2)", expostfacto(2.0L), 2.0L);
    expect_ld("expostfacto(3)", expostfacto(3.0L), 9.0L);
    expect_ld("expostfacto(4)", expostfacto(4.0L), INFINITY);

    expect_ld("risingfac(3,2)", risingfac(3.0L, 2.0L), 12.0L);
    expect_ld("risingfac(2,4)", risingfac(2.0L, 4.0L), 120.0L);
    expect_ld("risingfac(5,0)", risingfac(5.0L, 0.0L), 1.0L);

    expect_ld("torian(2,2)", torian(2.0L, 2.0L), 4.0L);
    expect_ld("faq(5,1)", faq(5.0L, 1.0L), 120.0L);
    expect_ld("faq(4,2)", faq(4.0L, 2.0L), 315.0L);

    expect_ld("bouncingfac(4)", bouncingfac(4.0L), 3456.0L);
    expect_ld("mixedfac(3)", mixedfac(3.0L), 8.0L);

    expect_ld("primorial(1)", primorial(1.0L), 1.0L);
    expect_ld("primorial(5)", primorial(5.0L), 30.0L);
    expect_ld("primorial(10)", primorial(10.0L), 210.0L);
    expect_ld("semi_primorial(4)", semi_primorial(4.0L), 210.0L);
    expect_ld("semi_primorial(5)", semi_primorial(5.0L), 2310.0L);
}

// -----------------------------------------------------------------------------
// factorial.h - complex plane extensions
// -----------------------------------------------------------------------------

static void test_factorial_complex(void)
{
    // factorial.h keeps its own cplx_t struct; real inputs use zero imaginary parts.
    expect_cplx("tgamma_c(5)", tgamma_c((cplx_t){ 5.0L, 0.0L }), 24.0L);
    expect_cplx("lngamma_c(1)", lngamma_c((cplx_t){ 1.0L, 0.0L }), 0.0L);
    expect_cplx("fib_c(10)", fib_c((cplx_t){ 10.0L, 0.0L }), 55.0L);
    expect_cplx("expostfacto_c(3)", expostfacto_c((cplx_t){ 3.0L, 0.0L }), 9.0L);
    expect_cplx("hfac_c(3)", hfac_c((cplx_t){ 3.0L, 0.0L }), 108.0L);
}

int main(void)
{
    test_prime();
    test_hyper();
    test_hyper_complex();
    test_factorial();
    test_factorial_complex();

    printf("\n%d checks, %d failures\n", g_checks, g_failures);
    return (g_failures == 0) ? 0 : 1;
}
