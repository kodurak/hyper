# hyper

C99 math library for very large numbers: Knuth up-arrow hyperoperators,
Conway chained arrow notation, fast-growing functions, integer sequences, the
factorial zoo and prime counting — all computed in `long double` with continuous
(fractional-order) interpolation between integer cases.

- No dependencies beyond the C standard library.
- No compiler extensions: the complex plane is a plain struct, so the code is
  portable C99 without `<complex.h>`.
- Header-style usage: `#include` the headers you need and build. `hyper.h`
  and `factorial.h` are fully stateless; `prime.h` caches results and needs
  `#define PRIME_IMPLEMENTATION` in exactly one translation unit (see below).
- Overflow returns `INFINITY`, invalid input returns `NAN`.

## Files

| File              | Purpose                                                                  |
| ----------------- | ------------------------------------------------------------------------ |
| `hyper.h`         | Hyperoperators, inverses, Conway chains, fast-growing functions, sequences, complex plane |
| `factorial.h`     | Factorial zoo and complex-plane extensions (includes `hyper.h`)          |
| `prime.h`         | Prime counting, sieves, nth prime, Euler phi, Mersenne primes (needs `PRIME_IMPLEMENTATION` in one TU) |
| `main.c`          | Small demo exercising all three headers                                  |
| `test.c`          | Merged regression tests (113 checks)                                     |
| `compile_flags.txt` | Flags used during development (`-O2 -std=c99 -Wall -Wextra ...`)       |
| `LICENSE`         | MIT license                                                              |

## Usage

In each translation unit that uses the library:

```c
// prime.h must come before factorial.h: factorial.h only enables its
// primorial block when PRIME_H is already defined.
//
// prime.h keeps its result caches in globals. Exactly one translation unit
// must instantiate them by defining PRIME_IMPLEMENTATION before including
// prime.h; every other unit simply includes it and shares the same cache.
#define PRIME_IMPLEMENTATION
#include "prime.h"
#include "factorial.h"
#include "hyper.h"
```

In a multi-file project, put the `#define PRIME_IMPLEMENTATION` in one `.c`
file (e.g. your `main.c`) and leave it out of the rest. If you forget, the
build fails at link time with undefined references to `g_pi_map` & friends —
that is the intended, loud failure mode.

Build with any C99 compiler and a math library, e.g.:

```
clang main.c -o main.exe "@compile_flags.txt"
```

Run the tests:

```
clang test.c -o test.exe "@compile_flags.txt"
test.exe
```

## Reference

### hyper.h — core hyperoperators

- `hyper(base, expo, arrows)` — Knuth up-arrow operator. `arrows = 0` is
  multiplication, `1` exponentiation, `2` tetration, and so on; negative
  `arrows` fall back to `base + expo^(arrows + 2)`. Fractional `arrows` and
  fractional `expo` interpolate smoothly between the integer cases.
- `hyper_log(base, x, arrows)` — solves `hyper(base, y, arrows) = x` for `y`.
- `hyper_root(x, y, arrows)` — solves `hyper(b, y, arrows) = x` for the base
  `b` (uses Lambert W for towers).
- `lambert_w(z)` — principal branch of the Lambert W function.

### hyper.h — fast-growing functions

- `ackermann(m, n)` — Ackermann function.
- `graham(steps, base)` — iterated `hyper(base, base, ·)` starting from 4;
  `graham_step_inv` is its one-step inverse.
- `barnes_g(z)` — Barnes G-function (double superfactorial).
- `bb(n)` — busy beaver values for `n <= 5`, `INFINITY` beyond.
- `fg(ordinal, n)` / `fg_log(ordinal, x)` — fast-growing hierarchy
  (`f_0(n) = n + 1`, `f_1(n) = 2n`, `f_2(n) = n·2^n`, `f_k` = `f_(k-1)`
  iterated `n` times) and its inverse.
- `moses_int(n, k)` / `moses_polygon(n, level)` — iterated
  successor/doubling/powering family and its continuous interpolation.
- `nm(n, m)` / `nm_inverse(y, m)` — nested hyper chain seeded at 2 and run
  down from `n`; `nm(n, -1)` is the triangular numbers, `nm(n, 0)` is `n!`.
- `catalan(x)` — Catalan numbers.
- `wedderburn_etherington(x)` — Wedderburn–Etherington merge sequence.

### hyper.h — integer sequences

All of these interpolate fractionally between integer indices:

- `schroder(x)` — large Schröder numbers.
- `pell(x)` — Pell numbers.
- `jacobsthal(x)` — Jacobsthal numbers.
- `perrin(x)` — Perrin sequence.
- `central_trinomial(x)` — central trinomial coefficients.
- `partition(x)` — integer partition counts.
- `involution(x)` — involution counts (OEIS A000085).
- `bell(x)` — Bell numbers.

### hyper.h — Conway chained arrow notation

- `conway_chain(C, n)` — evaluates a chained arrow sequence given as an array,
  e.g. `[2, 3, 2]` → 16, `[3, 2]` → 9.

### hyper.h — complex plane

Complex values use `cld_t`, a plain `{ re, im }` struct with constructors and
accessors `c_make`, `c_re`, `c_im` (no `<complex.h>`, no compiler extensions).

- Arithmetic: `c_add`, `c_sub`, `c_neg`, `c_mul`, `c_div`, `c_add_real`,
  `c_sub_real`, `c_mul_real`, `c_div_real`, `c_conj`, `c_abs`, `c_exp`,
  `c_log`, `c_sqrt`, `c_pow`, `c_isnan`, `c_isinf`, `c_close`, `c_finite`.
- Hyper operators: `carrow(base, expo, arrows)`, `chyper_log`, `chyper_root`,
  `c_lambert_w`, `carrow_up_arrow_int` (integer-height towers),
  `carrow_chain(C, n)` (complex Conway chains).
- Growth: `cackermann(m, n)`, `cgraham(steps, base)`.

### factorial.h

- `fib(x)` — Fibonacci numbers. Integer arguments use fast doubling and are
  exact while F(x) fits the long double mantissa (x ≤ 78 on binary64 long
  double, x ≤ 93 on the 80-bit extended type), with the reflection
  `F(-m) = (-1)^(m+1)·F(m)` for negatives; fractional arguments continue
  off the integers via Binet's formula.
- `fibonorial(x)` — product of Fibonacci numbers.
- `fac(n, amount, level)` — generalized multifactorial: steps down from `n` by
  `amount`; each `level` nests the same product recursively (level 0 with
  `amount = 1` is `n!`, level 1 is the superfactorial, ...). `fac_log` is the
  log-space version; fractional levels interpolate in log space.
- `hfac(x)` / `hfac_log(x)` — hyperfactorial `∏ k^k`.
- `expostfacto(x)` — expost factorial (`x^x`-flavoured growth).
- `primorial(x)` / `semi_primorial(x)` / `primorial_overflows(n)` — products of
  primes (requires `prime.h` included first).
- `risingfac(x, n)` — rising factorial `(x)...(x + n - 1)` via gamma functions.
- `torian(x, n)` — toroidal factorial.
- `faq(n, q)` — q-factorial analogue `∏ (1 - q^k)/(1 - q)`.
- `bouncingfac(n)` / `mixedfac(n)` — bouncing and mixed factorial variants.
- Complex plane (`cplx_t` struct): arithmetic helpers `cx_add`, `cx_sub`,
  `cx_mul`, `cx_div`, `cx_scale`, `cx_exp`, `cx_log`, `cx_pow`, `cx_cos`,
  `cx_sin` — the `cx_` prefix avoids colliding with `hyper.h`'s `c_` names —
  plus `lngamma_c`, `tgamma_c`, `expostfacto_c`, `risingfac_c`, `torian_c`,
  `faq_c`, `fib_c`, `fibonorial_c`, `lnhfac_c`, `hfac_c`, `cli2`.

### prime.h

- `pi_global(x)` — prime counting function π(x), Meissel–Lehmer style:
  Legendre's φ via `phi_val` plus corrections over primes between the cube
  root and square root of `x`. Results are memoized when the cache is enabled.
- `pi_cache_init()` / `reset_pi_cache()` — enable/disable (and clear) the
  result caches. Off by default; `nth_prime` manages the cache itself.
- `nth_prime(n)` — exact n-th prime by binary search over `pi_global` with the
  classical `n(ln n + ln ln n)` bound.
- `nth_prime_upper(n)` — cheap upper bound on the n-th prime, useful for
  sizing sieves.
- `phi_val(x, a, primes_cbrt)` — Euler's φ at `x` given the first
  `a = π(cbrt(x))` primes, with memoization.
- `nth_mersenne_prime(n)` — the first 14 Mersenne primes as `long double`.
  An entry `2^p - 1` is exact while `p` fits the long double mantissa (up to
  `2^61 - 1` on the 80-bit extended type, `2^31 - 1` on binary64 long
  double); beyond that it rounds to exactly `2^p`, losing the `-1`.
- `nth_mersenne_exponent(n)` — the exact exponent `p` of the n-th Mersenne
  prime (`2^p - 1`), or 0 when `n` is outside 1..14. Exact for every entry.
- Utilities: `cached_primes(n, &count)`, `small_primes_u32`, `reference_pi`,
  `isqrt_u64`, `icbrt_u64`, and the `memory_free` macro.

## Notes and known deviations

- **Recursion.** The core algorithms (`hyper`, `carrow`, `conway_chain_rec`,
  `phi_val`, `fg`, `moses_int`, `fib_pair`, `expostfacto_c_impl`, `cli2`,
  `lnhfac_c`) are recursive because the algorithms themselves are. Extreme
  inputs can recurse deeply; this is a deliberate deviation from an
  iterative-only style. (`fib_pair` is the exception in practice: its depth
  is only ~log2 of the argument.)
- **Precision.** Everything is `long double`. On typical x86-64 targets that is
  the 80-bit extended type (64-bit mantissa), so integers are exact up to 2^64
  and larger magnitudes overflow to `INFINITY`. Toolchains where `long double`
  is 64-bit IEEE (MSVC, clang on Windows) carry a 53-bit mantissa instead:
  integers are exact only up to 2^53 and the mantissa-limit constants shift
  accordingly (`fib` exact to x ≤ 78, Mersenne entries exact to 2^31 - 1).
- **Iteration caps.** The `hyper`/`graham` loops clamp their step counts
  (`hyper_count` at 1e6, graham at 1e5). A base that would legitimately need
  more iterations sits in the saddle-node neighbourhood of its neutral fixed
  point (b ≈ e^(1/e) for tetration), where the iterate creeps at machine
  speed and the base is indistinguishable from neutral in `long double`;
  such calls are cut off rather than spun on for hours.
- **Caches.** prime.h caches pi/phi/sieve results in globals
  (`g_pi_map`, `g_phi_map`, `g_primes_cache`), instantiated once via
  `PRIME_IMPLEMENTATION` so every translation unit shares one cache. The cache
  is process-lifetime and not thread-safe; `nth_prime` resets the pi cache
  around its search.
- **Include order.** `prime.h` before `factorial.h`, otherwise the primorial
  functions are silently omitted. `factorial.h` includes `hyper.h` itself.

## License

MIT — see [LICENSE](LICENSE).
