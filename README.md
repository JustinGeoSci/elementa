# elementa

Deterministic, correctly rounded elementary functions and exact IEEE 754 primitives.

`elementa` is a pure-Rust library of floating-point functions on IEEE 754
binary64 (`f64`) values: the exact operations IEEE 754 and C define for
working with floating-point numbers (decomposition and scaling, neighbors and
spacing, rounding to integer, remainders, and minimum and maximum), and the
elementary functions, each correctly rounded. It provides the exact primitives; 
the algebraic functions (roots, norms, a fused multiply-add, an overflow-safe 
midpoint, and integer powers, nth roots, and compound interest); the exponential 
and logarithmic functions in bases e, 2, and 10, with their forms accurate near 
zero; the power functions `pow` and `powr`; the hyperbolic functions and their 
inverses; and the sine, cosine, tangent, and arctangent. It has no dependencies, 
needs no allocator, and builds for `no_std` targets. The name comes from Euclid's 
*Elementa* (Greek *Stoicheia*),  meaning the building blocks from which everything 
else is constructed.

Rust's standard library delegates these functions to the platform math
library, so results differ by OS, by libm version, and sometimes by CPU. For
anything whose outputs are compared or diffed across machines, that divergence
is a silent correctness failure. `elementa` exists to remove it.

`f32` support is planned for a future release, under `elementa::f32` with the
same function names.

## The guarantee

Every function returns the correctly rounded result, and therefore the same bits
on every supported target.

- **Determinism is structural.** The same input produces the same bits on every supported
target, with every toolchain, and at every optimization level. This is structural, not tested
in: the crate computes only with operations IEEE 754 defines exactly, bit manipulation, and
integer arithmetic, and contains no target-conditional code.
- **Correct rounding is proven.** Every function returns its exact result, or the exact result
rounded once to the nearest `f64` (ties to even), over its whole domain. Each function's
documentation carries the argument that proves it. Algebraic functions are decided by exact
integer comparison; each transcendental function pairs a fast path carrying a rigorous error bound
with a 192-bit accurate path, whose precision is proven sufficient by worst-case data
covering the whole domain, either published data or a complete search described in its
documentation. Because a correctly rounded result is unique,
the bits a function returns never change from one release to the next.
- **One canonical NaN,** with the bits `0x7FF8_0000_0000_0000`, whatever NaN came in. The two exceptions
are `copysign` and `fabs`, which follow IEEE 754 `copySign` and `abs` and preserve the payload: they do no
arithmetic, so their output bits are a fixed function of their input bits.
- **Every function is total.** No input panics, and exceptional input yields a documented value.
[`SPECIAL_VALUES.md`](SPECIAL_VALUES.md) tabulates every function's result at zeros, subnormal
boundaries, infinities, and NaN, and every row is enforced by a named test.
- **One rounding mode:** round to nearest with ties to even, and no IEEE exception flags are raised.

32-bit x86 targets without SSE2 (x87 floating point, e.g. `i586`) are outside the guarantee, because
they can round twice through extended-precision registers.

** The empirical module (`elementa::f64::empirical`) holds elementary functions that are outside the proof 
of correct rounding, today `atan2`, `pown`, `rootn`, `compoundn`, `pow`, and `powr`, for which no proof over the
whole domain exists yet. For the five powers, correct rounding is proven over part of the domain, and each function's
documentation lists those regimes under their own heading. Each is deterministic
by the same rules as the rest of the crate, correctly rounded on every known hard case, and carries
an accurate path wide enough that a missed hard case is implausible: the chance that any input is
misrounded is estimated below 2⁻¹⁰⁰, an estimate and not a proof. A function there may change its
returned bits in a patch release, only to correct a misrounding, recorded in the changelog.

## Functions

All functions live under `elementa::f64` as free `const fn`s (`atan2`, `pown`,
`rootn`, `compoundn`, `pow`, and `powr` under `elementa::f64::empirical`), under their C23 names where C defines them, with `#[doc(alias)]` entries for the IEEE 754 and
Rust standard library names. "Exact" means the result is always representable,
so no rounding happens at all; "correctly rounded" means the exact result
rounded once to the nearest `f64`, ties to even, with the proof in the
function's documentation.

### Primitives

#### Sign and exponent

| Function | Defined by | Result |
|---|---|---|
| `copysign` | IEEE 754 `copySign` | Exact |
| `fabs` | IEEE 754 `abs` | Exact |
| `signum` | Library definition | Exact |
| `frexp` | C23 | Exact |
| `ldexp` | IEEE 754 `scaleB` | Exact; rounded once when the result is subnormal |
| `scalbn` | IEEE 754 `scaleB` | Exact; rounded once when the result is subnormal |
| `logb` | IEEE 754 `logB` | Exact |
| `ilogb` | IEEE 754 `logB` | Exact |

#### Neighbors and ulp

| Function | Defined by | Result |
|---|---|---|
| `next_up` | IEEE 754 `nextUp` | Exact |
| `next_down` | IEEE 754 `nextDown` | Exact |
| `nextafter` | C23 | Exact |
| `ulp` | Library definition | Exact |

#### Rounding to integer

| Function | Defined by | Result |
|---|---|---|
| `floor` | IEEE 754 `roundToIntegralTowardNegative` | Exact |
| `ceil` | IEEE 754 `roundToIntegralTowardPositive` | Exact |
| `trunc` | IEEE 754 `roundToIntegralTowardZero` | Exact |
| `round` | IEEE 754 `roundToIntegralTiesToAway` | Exact |
| `roundeven` | IEEE 754 `roundToIntegralTiesToEven` | Exact |

#### Remainders

| Function | Defined by | Result |
|---|---|---|
| `fmod` | C23 | Exact |
| `remainder` | IEEE 754 `remainder` | Exact |
| `remquo` | C23 | Exact |
| `rem_euclid` | Library definition | Correctly rounded |

#### Min, max, and difference

| Function | Defined by | Result |
|---|---|---|
| `fmin` | IEEE 754 `minimumNumber` | Exact |
| `fmax` | IEEE 754 `maximumNumber` | Exact |
| `fminimum` | IEEE 754 `minimum` | Exact |
| `fmaximum` | IEEE 754 `maximum` | Exact |
| `clamp` | Library definition | Exact |
| `fdim` | C23 | Correctly rounded |

**`clamp` differs from `std`'s `f64::clamp`.** It never panics: where `std`'s
panics (an empty interval, or a NaN bound), `elementa`'s returns the canonical
NaN. It orders −0 below +0, as `fmin` and `fmax` do, so `clamp(-0.0, 0.0, 1.0)`
is +0 rather than −0. And a NaN `x` gives the canonical NaN rather than `x`
itself.

### Algebraic functions

#### Roots

| Function | Defined by | Result |
|---|---|---|
| `sqrt` | IEEE 754 `squareRoot` | Correctly rounded |
| `rsqrt` | IEEE 754 `rSqrt` | Correctly rounded |
| `cbrt` | C23 | Correctly rounded |

#### Norms

| Function | Defined by | Result |
|---|---|---|
| `hypot` | IEEE 754 `hypot` | Correctly rounded |
| `hypot3` | Library definition | Correctly rounded |
| `hypotn` | Library definition: the Euclidean norm of a slice | Correctly rounded |

The norms are computed exactly before their single rounding, so `hypotn` never
overflows or underflows on the way, and its result doesn't depend on the order
of the slice.

#### Fused and exact arithmetic

| Function | Defined by | Result |
|---|---|---|
| `fma` | IEEE 754 `fusedMultiplyAdd` | Correctly rounded |
| `midpoint` | Library definition: (x + y) / 2 without overflow | Correctly rounded |

#### Powers

| Function | Defined by | Result |
|---|---|---|
| `empirical::pown` | IEEE 754 `pown` | Correctly rounded on every known hard case ** |
| `empirical::rootn` | IEEE 754 `rootn` | Correctly rounded on every known hard case ** |
| `empirical::compoundn` | IEEE 754 `compound` | Correctly rounded on every known hard case ** |

The exponent n is an `i64`. `compoundn` computes (1 + x)ⁿ with 1 + x exact,
never rounded first.

### Transcendental functions

#### Exponential

| Function | Defined by | Result |
|---|---|---|
| `exp` | IEEE 754 `exp` | Correctly rounded |
| `expm1` | IEEE 754 `expm1` | Correctly rounded |
| `exp2` | IEEE 754 `exp2` | Correctly rounded |
| `exp10` | IEEE 754 `exp10` | Correctly rounded |
| `exp2m1` | IEEE 754 `exp2m1` | Correctly rounded |
| `exp10m1` | IEEE 754 `exp10m1` | Correctly rounded |

#### Logarithmic

| Function | Defined by | Result |
|---|---|---|
| `log` | IEEE 754 `log` | Correctly rounded |
| `log1p` | IEEE 754 `logp1` | Correctly rounded |
| `log2` | IEEE 754 `log2` | Correctly rounded |
| `log10` | IEEE 754 `log10` | Correctly rounded |
| `log2p1` | IEEE 754 `log2p1` | Correctly rounded |
| `log10p1` | IEEE 754 `log10p1` | Correctly rounded |

#### Power

| Function | Defined by | Result |
|---|---|---|
| `empirical::pow` | IEEE 754 `pow` | Correctly rounded on every known hard case ** |
| `empirical::powr` | IEEE 754 `powr` | Correctly rounded on every known hard case ** |

`powr` is defined through e^(y·ln x): negative x, −∞ included, gives the
canonical NaN, −0 counts as a zero rather than a negative x, and `powr`
returns the canonical NaN at (±0, ±0), (+∞, ±0), (1, ±∞), (NaN, ±0), and
(1, NaN), where `pow` returns 1. Elsewhere, for x > 0, the two return the
same bits.

#### Circular

| Function | Defined by | Result |
|---|---|---|
| `sin` | IEEE 754 `sin` | Correctly rounded |
| `cos` | IEEE 754 `cos` | Correctly rounded |
| `sincos` | Library definition: `(sin(x), cos(x))` from one reduction | Correctly rounded, each component |
| `tan` | IEEE 754 `tan` | Correctly rounded |
| `atan` | IEEE 754 `atan` | Correctly rounded |
| `empirical::atan2` | IEEE 754 `atan2` | Correctly rounded on every known hard case ** |

The circular functions (`sin` through `atan2`) measure angles in radians,
and `sin`, `cos`, and `tan` are correctly rounded over the whole `f64`
range, however large the argument.

#### Hyperbolic

| Function | Defined by | Result |
|---|---|---|
| `sinh` | IEEE 754 `sinh` | Correctly rounded |
| `cosh` | IEEE 754 `cosh` | Correctly rounded |
| `tanh` | IEEE 754 `tanh` | Correctly rounded |
| `asinh` | IEEE 754 `asinh` | Correctly rounded |
| `acosh` | IEEE 754 `acosh` | Correctly rounded |
| `atanh` | IEEE 754 `atanh` | Correctly rounded |

## Examples

```rust
use elementa::f64::empirical::atan2;
use elementa::f64::{atan, clamp, cos, exp, fmin, hypot, log, log1p, remquo, roundeven, sin, sincos, sqrt};

// Correctly rounded: the f64 nearest to the square root of 2.
assert_eq!(sqrt(2.0), 1.4142135623730951);

// Every function is a `const fn`.
const ROOT_2: f64 = sqrt(2.0);
assert_eq!(ROOT_2, sqrt(2.0));

// Ties round to even.
assert_eq!(roundeven(2.5), 2.0);
assert_eq!(roundeven(3.5), 4.0);

// -0 orders below +0.
assert!(fmin(0.0, -0.0).is_sign_negative());

// The remainder and the low bits of the nearest quotient: 7 = 4 * 2 - 1.
assert_eq!(remquo(7.0, 2.0), (-1.0, 4));

// Every NaN result is the same canonical NaN.
assert_eq!(sqrt(-1.0).to_bits(), 0x7FF8_0000_0000_0000);

// Exact before the one rounding: no overflow on the way.
assert_eq!(hypot(3.0, 4.0), 5.0);
assert_eq!(hypot(1e300, 1e300), 1.4142135623730952e300);

// clamp never panics, and -0 orders below +0.
assert!(clamp(0.5, 2.0, 1.0).is_nan());
assert!(clamp(-0.0, 0.0, 1.0).is_sign_positive());

// Exact special values, and full relative precision near zero.
assert_eq!(exp(0.0), 1.0);
assert_eq!(log(1.0), 0.0);
assert_eq!(log1p(1e-20), 1e-20);

// The circular functions: sincos agrees with sin and cos bit for bit, and
// atan2 follows IEEE 754's case table.
assert_eq!(sin(0.0), 0.0);
assert_eq!(cos(0.0), 1.0);
assert_eq!(sincos(1e300), (sin(1e300), cos(1e300)));
assert_eq!(atan2(1.0, 1.0), atan(1.0));
assert_eq!(atan2(0.0, -1.0), core::f64::consts::PI);
```

## Tested targets

Byte-identical output on the determinism suite across:

| Target | How it was tested |
|---|---|
| `x86_64-pc-windows-msvc` | Native; release and debug profiles |
| `x86_64-unknown-linux-gnu` | Native, in WSL |
| `aarch64-unknown-linux-gnu` | Under QEMU user-mode emulation |
| `armv7-unknown-linux-gnueabi` | Under QEMU user-mode emulation; soft-float (software floating-point and 128-bit integer arithmetic on a 32-bit core) |
| `wasm32-wasip1` | Under wasmtime |
| `thumbv7m-none-eabi` | Build only (`no_std` check); not executed |

## Design

- `#![no_std]`, with no allocator and no dependencies.
- `#![forbid(unsafe_code)]`.
- Minimum supported Rust version: 1.88, edition 2024.

## Documentation

API documentation is on [docs.rs](https://docs.rs/elementa). The special-value
table is [`SPECIAL_VALUES.md`](SPECIAL_VALUES.md).

## Acknowledgments

The hard-to-round inputs, and the statements that those lists are complete,
behind the correct-rounding proofs of `expm1`, `log1p`, `sinh`, `cosh`,
`tanh`, `asinh`, and `atanh`, and of `exp` for subnormal results, come from
the worst-case data files of the CORE-MATH project
(<https://gitlab.inria.fr/core-math/core-math>, commit `fd1314b1`; its file
for `log`, behind part of the proof of `log1p`, at commit `cf6007c0`),
released under the MIT license. The same project's files for `sin` (commit
`48b66d27`), `cos` (commit `69f27672`), and `tan` (commit `42b48ae7`) back
the proofs of `sin`, `cos`, `sincos`, and `tan`, its file for `atan`
(commit `c6eebd91`) adds named test cases for `atan`, its file for `exp10`
(commit `48b66d27`) backs the proof of `exp10` for subnormal results, and
its file for `atan2` (commit `6a93eafd`) holds the hard cases
`empirical::atan2` is tested on. Its files for `exp2` (commit `26744bc3`) and
`log2` (commit `2a0cf1c8`) add named test cases for those functions. Its files
for `exp2m1`, `exp10m1`, `log2p1`, and `log10p1` (commit `48b66d27`) back the
proofs of those four functions outside the ranges closed by the searches and
arguments in their documentation, and its file for `pow` (commit `c8f7570f`)
holds the hard cases `empirical::pow` and `empirical::powr` are tested on. A
selection of those inputs ships here as named test cases. Only the data files
were used.

## References

- *IEEE Standard for Floating-Point Arithmetic.* IEEE Std 754-2019, 22 July 2019. doi:10.1109/IEEESTD.2019.8766229.
- ISO/IEC JTC1/SC22/WG14. *N3220: Working draft of ISO/IEC 9899:2024, Programming languages — C.* 2024. Annex F, IEC 60559 floating-point arithmetic.
- J.-M. Muller, N. Brisebarre, F. de Dinechin, C.-P. Jeannerod, V. Lefèvre, G. Melquiond, N. Revol, D. Stehlé, and S. Torres. *Handbook of Floating-Point Arithmetic.* Birkhäuser, 2010. doi:10.1007/978-0-8176-4705-6. The error-free transformations and double-double operations; Chapter 11 (§11.2, pp. 382–385), the worst cases of argument reduction; Chapter 12: Lindemann's theorem (§12.4.1, pp. 429–430), behind the absence of exact cases for the circular functions, `atan2`, and `acosh`; the worst cases (Tables 12.4, 12.10, and 12.12) behind `exp2`, `exp10`, `log2`, and `log10`, and (Table 12.14, p. 455) behind `acosh`; Lefèvre's linear algorithm (§12.4.5 and Algorithm 12.1, pp. 436–442), the method of the complete searches of the tiny ranges of `exp10m1`, `log2p1`, and `log10p1` named in their documentation, concluded 2026-12-06; and the search for integer powers (§12.5.2 and Table 12.17, pp. 458–459) behind `pown`.
- V. Lefèvre and J.-M. Muller. *Worst Cases for Correct Rounding of the Elementary Functions in Double Precision.* Report, August 14, 2003. The worst-case properties behind `exp`, `log`, `exp2`, and `log2`, and second sources for the circular functions and (Table 15) for `acosh`.
- V. Lefèvre, T. Ly, and P. Zimmermann. "Computing Hard-to-Round Cases of sin, cos, tan in Double Precision." ARITH 2026, pp. 113–120. The search behind `sin`, `cos`, and `tan` at large arguments.
- W. Kahan and S. McDonald. "Nearpi, a C program to exhibit large floating-point numbers very close to integer multiples of π/2." 1984. As cited by Lefèvre, Ly, and Zimmermann (2026, reference [8]): the continued-fraction method behind the argument-reduction analysis.
- *BaCSeL* 4.0. <https://gitlab.inria.fr/zimmerma/bacsel>, commit `e372414b`. The tool behind the searches confirming `log1p`'s upper range and `atan`'s completeness, and behind a complete search of `exp2` for −1074 ≤ x < −1022, concluded 2026-11-29, and a complete search of `log2` for 2⁻¹⁰⁷⁴ ≤ x < 2⁻¹⁰²⁴, concluded 2026-11-30; it implements the algorithms of the next three works.
- G. Hanrot, V. Lefèvre, D. Stehlé, and P. Zimmermann. "Worst Cases for a Periodic Function Using Large Arguments." ARITH 18, Montpellier, 2007, pp. 133–140.
- D. Stehlé. "On the Randomness of Bits Generated by Sufficiently Smooth Functions." ANTS VII, 2006, LNCS 4076, pp. 257–274.
- D. Stehlé, V. Lefèvre, and P. Zimmermann. "Searching Worst Cases of a One-Variable Function Using Lattice Reduction." *IEEE Transactions on Computers* 54(3), 2005, pp. 340–346. doi:10.1109/TC.2005.55.
- C. Q. Lauter and V. Lefèvre. "An Efficient Rounding Boundary Test for pow(x, y) in Double Precision." *IEEE Transactions on Computers* 58(2), 2009, pp. 197–207. doi:10.1109/TC.2008.202. Lemmas 4.1 to 4.4, behind `pow`'s exact and midpoint cases.
- S. Boldo and G. Melquiond. "Emulation of FMA and Correctly Rounded Sums: Proved Algorithms Using Rounding to Odd." *IEEE Transactions on Computers* 57(4), April 2008, pp. 462–471. doi:10.1109/TC.2007.70819. Algorithm 1 and Theorem 4, behind `fma`.
- P. Kornerup, C. Lauter, V. Lefèvre, N. Louvet, and J.-M. Muller. "Computing Correctly Rounded Integer Powers in Floating-Point Arithmetic." *ACM Transactions on Mathematical Software* 37(1), 2010, article 4. doi:10.1145/1644001.1644005. Algorithm 5 and Theorem 3, behind the iterated products of `pown`, `rootn`, and `compoundn`, and Table I, behind `pown`.
- *NIST Digital Library of Mathematical Functions.* <https://dlmf.nist.gov/>, equations 4.2.19 and 4.6.4, accessed 2026-12-04. The series behind `rootn`'s starting estimate.

## License

Licensed under either of

- Apache License, Version 2.0 ([LICENSE-APACHE](LICENSE-APACHE))
- MIT license ([LICENSE-MIT](LICENSE-MIT))

at your option. See also [NOTICE](NOTICE).

Unless you explicitly state otherwise, any contribution intentionally
submitted for inclusion in the work by you, as defined in the Apache-2.0
license, shall be dual licensed as above, without any additional terms or
conditions.