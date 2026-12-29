// -----------------------------------------------------------------------------
//
// main.c - small demo exercising hyper.h, factorial.h and prime.h.
//
// Build and run:
//     clang main.c -o main.exe "@compile_flags.txt" && main.exe
//
// -----------------------------------------------------------------------------

#include <stdio.h>

// prime.h must come before factorial.h: the primorial block in factorial.h
// is only enabled when PRIME_H is defined. This TU hosts the single
// PRIME_IMPLEMENTATION copy of prime.h's shared cache state.
#define PRIME_IMPLEMENTATION
#include "prime.h"
#include "factorial.h"
#include "hyper.h"

int main(void)
{
    // --- hyper.h: Knuth up-arrows and friends ---------------------------------
    printf("hyper(2, 3, 2)        = %.0Lf            (2^2^2)\n", hyper(2.0L, 3.0L, 2.0L));
    printf("hyper(3, 3, 2)        = %.0Lf (3^3^3)\n", hyper(3.0L, 3.0L, 2.0L));
    printf("hyper_log(2, 16, 2)   = %.0Lf\n", hyper_log(2.0L, 16.0L, 2.0L));

    const long double chain[3] = { 2.0L, 3.0L, 2.0L };
    printf("conway_chain([2,3,2]) = %.0Lf\n", conway_chain(chain, 3));

    printf("ackermann(3, 3)       = %.0Lf\n", ackermann(3.0L, 3.0L));
    printf("lambert_w(e)          = %.10Lg\n", lambert_w(expl(1.0L)));

    // Complex-plane extensions use a portable C99 struct (no <complex.h>).
    cld_t z = c_make(2.0L, 0.0L);
    cld_t tower = carrow(z, c_make(3.0L, 0.0L), 2.0L);
    printf("carrow(2, 3, 2)       = %.0Lf %+.0Lf i\n", c_re(tower), c_im(tower));

    // --- prime.h: counting and generating primes -------------------------------
    printf("pi_global(1000)       = %llu\n", (unsigned long long)pi_global(1000));
    printf("nth_prime(100)        = %llu\n", (unsigned long long)nth_prime(100));
    printf("nth_mersenne_prime(4) = %.0Lf           (2^7 - 1)\n", nth_mersenne_prime(4.0L));

    // --- factorial.h: the factorial zoo ----------------------------------------
    printf("fib(20)               = %.0Lf\n", fib(20.0L));
    printf("fac(10, 1, 0)         = %.0Lf       (10!)\n", fac(10.0L, 1.0L, 0.0L));
    printf("hfac(4)               = %.0Lf         (hyperfactorial)\n", hfac(4.0L));
    printf("primorial(10)         = %.0Lf           (product of primes <= 10)\n", primorial(10.0L));

    return 0;
}
