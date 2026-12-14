# Changelog

All notable changes to this crate are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the crate follows
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.6] - 2026-12-13

### Added

#### Exponential and logarithmic functions, accurate near zero

- `exp2m1`: 2ˣ − 1 (IEEE 754 `exp2m1`), correctly rounded.
- `exp10m1`: 10ˣ − 1 (IEEE 754 `exp10m1`), correctly rounded.
- `log2p1`: log₂(1 + x) (IEEE 754 `log2p1`), correctly rounded.
- `log10p1`: log₁₀(1 + x) (IEEE 754 `log10p1`), correctly rounded.

#### Hyperbolic functions

- `acosh`: the inverse hyperbolic cosine (IEEE 754 `acosh`), correctly rounded.

#### Powers (in the `empirical` module)

- `empirical::pow`: the power xʸ (IEEE 754 `pow`).
- `empirical::powr`: the power e^(y·ln x) (IEEE 754 `powr`), which differs from `pow` only in its special values: negative x, and inputs such as (±0, ±0) and (1, ±∞), give the canonical NaN.

Both are correctly rounded on every known hard case. Correct rounding is proven over the regimes each function's documentation lists under their own heading, among them every special value, every |y| ≥ 2⁶³, y = ±1/2, and every result that is a double or exactly halfway between two; over the rest of the domain the chance that any input is misrounded is estimated below 2⁻¹⁰⁰, which is an estimate, not a proof.

### Changed

- `exp`, `log`, `cbrt`, `hypot`, `hypot3`, `hypotn`, and `rsqrt` evaluate faster.
- The documentation of `exp2`, `exp10`, `log2`, and `log10` now states the irrationality argument behind their exact cases directly, instead of citing a section that doesn't contain it.
- No returned bit of any 0.1.5 function changed.

## [0.1.5] - 2026-12-05

### Added

#### Exponential and logarithmic functions

- `exp2`: the base-2 exponential 2ˣ (IEEE 754 `exp2`), correctly rounded.
- `exp10`: the base-10 exponential 10ˣ (IEEE 754 `exp10`), correctly rounded.
- `log2`: the base-2 logarithm (IEEE 754 `log2`), correctly rounded.
- `log10`: the base-10 logarithm (IEEE 754 `log10`), correctly rounded.

#### Powers (in the `empirical` module)

- `empirical::pown`: the integer power xⁿ (IEEE 754 `pown`), with an `i64` exponent.
- `empirical::rootn`: the nth root x^(1/n) (IEEE 754 `rootn`), with an `i64` exponent.
- `empirical::compoundn`: the compound interest function (1 + x)ⁿ (IEEE 754 `compound`), with 1 + x exact and an `i64` exponent.

Each of the three is correctly rounded on every known hard case. Correct rounding is proven over the regimes each function's documentation lists under their own heading, among them every n from 3 to 1,035 for `pown`; over the rest of the domain the chance that any input is misrounded is estimated below 2⁻¹⁰⁰, which is an estimate, not a proof.

## [0.1.4] - 2026-11-29

### Changed

- Internal reorganization: the transcendental functions' source files are grouped into four families (exponential, logarithmic, circular, and hyperbolic), to keep the crate organized as functions are added. No public function, signature, or returned bit changes.
- The README's function tables are grouped by family as well.

## [0.1.3] - 2026-11-28

### Added

#### Circular functions

- `sin`: the sine (IEEE 754 `sin`), correctly rounded over the whole range.
- `cos`: the cosine (IEEE 754 `cos`), correctly rounded over the whole range.
- `sincos`: the sine and cosine of one argument from one reduction, each correctly rounded and bit for bit equal to `sin` and `cos`.
- `tan`: the tangent (IEEE 754 `tan`), correctly rounded over the whole range.
- `atan`: the arctangent (IEEE 754 `atan`), correctly rounded.

#### The `empirical` module

- `empirical::atan2`: the two-argument arctangent (IEEE 754 `atan2`), correctly rounded on every known hard case; the chance that any input is misrounded is estimated below 2⁻¹⁰⁰, which is an estimate, not a proof. The new `empirical` module holds elementary functions that have no proof of correct rounding over the whole domain yet; a function there may change its returned bits in a patch release, only to correct a misrounding.

### Changed

- `hypot3` and `hypotn` decide most inputs by a fast route: a floating-point estimate of the root over three squares, confirmed by an exact midpoint test. Every other input still takes the exact computation, which also decides any case the fast route can't.
- `fmin` and `fmax` handle NaN operands off their common path, so ordinary operands take fewer operations.
- `asinh` and `tanh` evaluate faster.
- `log1p`'s documentation now describes the complete search that confirms the hard-case list behind its correct rounding for 2¹⁰¹ ≤ x < 2¹¹².
- No returned bit of any 0.1.2 function changed.

## [0.1.2] - 2026-11-22

### Added

#### Transcendental functions

- `exp`: the exponential eˣ (IEEE 754 `exp`), correctly rounded.
- `expm1`: eˣ − 1 (IEEE 754 `expm1`), correctly rounded, with full relative precision near zero.
- `log`: the natural logarithm (IEEE 754 `log`), correctly rounded.
- `log1p`: log(1 + x) (IEEE 754 `logp1`), correctly rounded, with full relative precision near zero.
- `sinh`: the hyperbolic sine (IEEE 754 `sinh`), correctly rounded.
- `cosh`: the hyperbolic cosine (IEEE 754 `cosh`), correctly rounded.
- `tanh`: the hyperbolic tangent (IEEE 754 `tanh`), correctly rounded.
- `asinh`: the inverse hyperbolic sine (IEEE 754 `asinh`), correctly rounded.
- `atanh`: the inverse hyperbolic tangent (IEEE 754 `atanh`), correctly rounded.

### Changed

- `hypot` and `fma` decide most inputs by fast paths. `hypot` estimates the root in floating point and confirms it with an exact midpoint test; `fma` emulates the fused operation with error-free transformations and rounding to odd inside a proven exponent range. Every other input still takes the exact computation, which also decides any case the fast path can't.
- `sinh`, `cosh`, `log`, `log1p`, `asinh`, and `atanh` evaluate faster.
- No returned bit of any 0.1.1 function changed.

## [0.1.1] - 2026-11-16

### Added

#### Primitives

- `fabs`: the absolute value (IEEE 754 `abs`); exact, and a NaN keeps its payload.
- `signum`: 1.0 carrying the sign bit of x; the canonical NaN for any NaN.
- `clamp`: x restricted to [lo, hi]; never panics, orders −0 below +0, and returns the canonical NaN for a NaN argument or an empty interval.
- `rem_euclid`: the Euclidean remainder, in [0, |y|], correctly rounded.
- `fdim`: the positive difference, correctly rounded.

#### Algebraic functions

- `rsqrt`: the reciprocal square root (IEEE 754 `rSqrt`), correctly rounded.
- `cbrt`: the cube root, correctly rounded.
- `hypot`: √(x² + y²) (IEEE 754 `hypot`), correctly rounded, with no intermediate overflow or underflow.
- `hypot3`: √(x² + y² + z²), correctly rounded.
- `hypotn`: the Euclidean norm of a slice, correctly rounded, independent of the slice's order.
- `fma`: the fused multiply-add x·y + z (IEEE 754 `fusedMultiplyAdd`), rounded once.
- `midpoint`: (x + y) / 2 without overflow, correctly rounded.

### Changed

- `sqrt` faster: Now starts from a fast floating-point estimate, built from multiplications only, and corrects 
  it with a few exact integer steps. An exact test still decides the result, so the estimate affects only the speed.
- `fmin`, `fmax`, `fminimum`, and `fmaximum` faster: Now compare their operands' bit patterns as integers ordered
  like the values themselves, and select the result with integer masks instead of a branch, so their speed no longer 
  depends on how predictable the inputs are. `clamp` uses them too.
- No returned bit of any 0.1.0 function changed.

## [0.1.0] - 2026-11-14

The initial release: exact floating-point primitives and a correctly rounded
square root for `f64`, all `const fn`, `no_std` with no allocator.

Functions: `frexp`, `ldexp`, `scalbn`, `logb`, `ilogb`, `next_up`,
`next_down`, `nextafter`, `ulp`, `copysign`, `floor`, `ceil`, `trunc`,
`round`, `roundeven`, `fmod`, `remainder`, `remquo`, `fmin`, `fmax`,
`fminimum`, `fmaximum`, `sqrt`.

[0.1.6]: https://github.com/JustinGeoSci/elementa/releases/tag/v0.1.6
[0.1.5]: https://github.com/JustinGeoSci/elementa/releases/tag/v0.1.5
[0.1.4]: https://github.com/JustinGeoSci/elementa/releases/tag/v0.1.4
[0.1.3]: https://github.com/JustinGeoSci/elementa/releases/tag/v0.1.3
[0.1.2]: https://github.com/JustinGeoSci/elementa/releases/tag/v0.1.2
[0.1.1]: https://github.com/JustinGeoSci/elementa/releases/tag/v0.1.1
[0.1.0]: https://github.com/JustinGeoSci/elementa/releases/tag/v0.1.0