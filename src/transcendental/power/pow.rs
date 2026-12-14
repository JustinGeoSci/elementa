// src/transcendental/power/pow.rs

//! The power function `pow(x, y) = xʸ`, in the `empirical` tier: correctly
//! rounded on every known hard case, with an estimated chance below 2⁻¹⁰⁰
//! that any input is misrounded. The claim is an estimate, never a proof;
//! the regimes listed under "What is proven" are proven.
//!
//! # Specification
//!
//! IEEE 754-2019 section 9.2 (the pow operation, Table 9.1, p. 59) and
//! section 9.2.1 (its special cases, pp. 61-64), with N3220 section 7.12.7.5
//! (p. 257) and F.10.4.5 (p. 530). The special values, checked in this
//! order (every NaN result is the canonical quiet NaN):
//!
//! | x | y | Result |
//! |---|---|---|
//! | any, NaN included | ±0 | 1 |
//! | +1 | any, NaN included | 1 |
//! | NaN (otherwise) | any | NaN |
//! | any | NaN (otherwise) | NaN |
//! | −1 | ±∞ | 1 |
//! | \|x\| < 1 | +∞ / −∞ | +0 / +∞ |
//! | \|x\| > 1 | +∞ / −∞ | +∞ / +0 |
//! | ±0 | y < 0 | ±∞ for an odd integer y, else +∞ |
//! | ±0 | y > 0 | ±0 for an odd integer y, else +0 |
//! | −∞ | y < 0 | −0 for an odd integer y, else +0 |
//! | −∞ | y > 0 | −∞ for an odd integer y, else +∞ |
//! | +∞ | y < 0 / y > 0 | +0 / +∞ |
//! | x < 0, finite | finite, not an integer | NaN |
//!
//! Whether y is an integer, and whether it is odd, is read from y's bits:
//! every |y| ≥ 2⁵³ is an even integer.
//!
//! # Routing
//!
//! After the special values, in this order:
//!
//! 1. **Integer y with |y| < 2⁶³:** `pown(x, y)`, the integer power, which
//!    computes the same correctly rounded value; the result is unique, so
//!    the two agree bit for bit, and x < 0 is handled there.
//! 2. **|y| ≥ 2⁶³,** always an even integer: 1 for x = −1, and otherwise +∞
//!    or +0 by the sign of y·ln|x|, without evaluating. For |x| ≠ 1,
//!    |ln|x|| exceeds 2⁻⁵³ (the smallest is at x = 1 − 2⁻⁵³, where it is
//!    about 1.1·10⁻¹⁶), so |y·ln|x|| exceeds 2¹⁰, far past where the result
//!    overflows (709.8) or underflows (745.2); the result is positive
//!    because y is even.
//! 3. **y = 1/2** gives `sqrt(x)` and **y = −1/2** gives `rsqrt(x)`, both
//!    correctly rounded: x^(1/2) = √x exactly.
//! 4. **Everything else:** x > 0 finite and y finite, not an integer, and not
//!    ±1/2, by the method below.
//!
//! # Method (Ziv's two steps on t = y·ln x)
//!
//! xʸ = eᵗ with t = y·ln x.
//!
//! **The exponent.** L = ln x as a double-double, by the logarithm's kernel
//! for this function (relative error at most `LOG_POW_EPS`, under
//! 2⁻⁷⁷·⁶, for every positive finite x). t = y·L is formed as a
//! double-double: y·Lₕ exactly by `two_product`, plus y·Lₗ rounded once.
//!
//! **Overflow and underflow** are decided from t's head against two
//! generated thresholds, `T_OVF` and `T_ZERO`, each `T_MARGIN` = 2⁻⁴⁰ past
//! its true boundary (ln(2¹⁰²⁴·(1 − 2⁻⁵⁴)) and ln 2⁻¹⁰⁷⁵). Where t's head is
//! below 1024 in magnitude, it lies within 2⁻⁴⁴ of the double-double (half
//! an ulp of the head), and the double-double within `POW_EXPONENT_ERR` of
//! the true t; together they are below the margin (asserted), so a head
//! above `T_OVF` means a result at or above the overflow threshold (+∞), and
//! a head below `T_ZERO` a result below 2⁻¹⁰⁷⁵ (+0). A head of magnitude
//! 1024 or more is within 2⁻⁵² of t relative, so its sign alone decides.
//!
//! **Fast path.** The exponential's reduction on the double-double t:
//! k = roundeven(tₕ·128/ln 2), r = (tₕ − k·ln 2/128) + tₗ, then the
//! exponential's table entry 2^(j/128) and its series for eʳ, and Ziv's
//! rounding test with ε = 2⁻⁶³ on the mantissa, which is then scaled by 2ᵐ.
//! |tₗ| ≤ 2⁻⁴⁴, so |r| stays inside the exponential's proven radius
//! 711/2¹⁸ (the reduction alone leaves |r| ≤ (1/2 + 2⁻³⁵)·ln 2/128, about
//! 2⁻¹⁷·⁷ inside it), and between the thresholds |k| < 2¹⁸, the
//! reduction's precondition. The fast path runs only for m in [−1022, 1023],
//! and at m = −1022 it keeps a result only when the rounded mantissa is at
//! least 1, so every result it returns is normal and the scaling exact: a
//! mantissa that rounds to 1 lies within 2⁻⁵⁴ below it at worst, and 2⁻¹⁰²²
//! is then the correct rounding at subnormal precision too. Results that
//! may be subnormal skip it and are rounded once at their own precision
//! below.
//!
//! **Boundary cases,** when the fast path does not decide. An exact double
//! or a midpoint can't be decided by any approximation. Write
//! x = mₓ·2^eₓ and |y| = n·2⁻ᵏ with mₓ and n odd (k ≥ 1, since y is not an
//! integer). By Lauter and Lefèvre (An Efficient Rounding Boundary Test for
//! pow(x, y) in Double Precision, IEEE Transactions on Computers 58(2),
//! 2009, Lemmas 4.1 to 4.4, p. 205), xʸ can be a double or a midpoint only
//! in two families, both decided here exactly:
//!
//! 1. **x = 2ᴱ (mₓ = 1):** xʸ = 2^(E·y) is a power of two when E·y is an
//!    integer, which needs k ≤ 10 (|E| ≤ 1074 < 2¹¹), and is irrational
//!    otherwise. The power is rounded directly: exact from 2⁻¹⁰⁷⁴ to 2¹⁰²³,
//!    +∞ from 2¹⁰²⁴, +0 below 2⁻¹⁰⁷⁵, and the tie 2⁻¹⁰⁷⁵ to the even +0.
//! 2. **x a perfect 2ᵏ-th power, k ≤ 5:** with r = x^(2⁻ᵏ), xʸ = rⁿ (or
//!    r⁻ⁿ) exactly, and r is a double when eₓ is a multiple of 2ᵏ and mₓ a
//!    perfect 2ᵏ-th power. That is decided by k exact square roots of the
//!    odd significand: each is correctly rounded, so it is exact exactly
//!    when its integer squares back. The result is `pown(r, ±n)`. Their
//!    Lemma 4.3 bounds every boundary case of this family by k ≤ 5 and
//!    n ≤ 34 (and Lemma 4.4 excludes y < 0), so each lies inside the
//!    integer power's exact regime and is decided exactly; the rest of the
//!    family is decided wherever `pown` is proven.
//!
//! Every other non-integer y gives a value that is neither a double nor a
//! midpoint, and goes to the accurate path.
//!
//! **Accurate path.** L = ln x in the 320-bit number (within 2⁻³⁰⁶
//! relative), T = y·L (y exact; one truncation of at most 2⁻³¹⁹ relative),
//! then eᵀ as 2ⁿ times a 320-bit significand M in [1, 2) (within 2⁻³⁰⁶),
//! and one rounding of 2ⁿ·M at the result's precision, subnormal and
//! overflow included. Between the thresholds |T| < 746, the exponential
//! kernel's range. The budget below stays under 2⁻²⁹⁶.
//!
//! # The correct-rounding claim
//!
//! **What is proven.**
//! - Every special value, and every |y| ≥ 2⁶³.
//! - y = ±1/2, by `sqrt` and `rsqrt`.
//! - Integer y with |y| < 2⁶³, wherever `pown` is proven: exactly wherever
//!   its comparison fits its 2,048-bit decider (every |y| up to 37 at
//!   least), and for 3 ≤ y ≤ 1,035 at any result precision. Elsewhere the
//!   integer power's own estimate applies.
//! - x = 2ᴱ with E·y an integer: decided exactly.
//! - x a perfect 2ᵏ-th power and y = ±n·2⁻ᵏ with n odd and k ≤ 5: equal to
//!   `pown(r, ±n)`, so proven wherever the integer power is proven for
//!   that n, which includes every exact and midpoint result.
//! - Every result decided by the overflow and underflow thresholds.
//! - Every result the fast path accepts: its bound is rigorous and its
//!   test exact.
//!
//! **The estimate.** Everything else rests on the accurate path, which is
//! within 2⁻²⁹⁶ of xʸ; its result is correct wherever xʸ lies farther than
//! that from every rounding breakpoint, which no complete search shows for
//! `pow`. The published hard-case data for `pow`, CORE-MATH's `pow.wc`
//! (commit `c8f7570f`), carries no completeness statement, and few hard
//! cases are published beyond its exact and midpoint families, so the claim
//! rests on an assumption: past the rounding bit, the bits of the exact
//! result behave like random bits. The accurate path resolves
//! 296 − 54 = 242 bits past the rounding bit, so of at most 2¹²⁸ input
//! pairs about 2¹²⁸⁻²⁴² = 2⁻¹¹⁴ are expected to exceed it, below 2⁻¹⁰⁰.
//! This is an estimate, never a proof. The deepest published case has 153
//! identical bits after the rounding bit, resolved with 89 to spare; a
//! named check keeps the budget inside it.
//!
//! # Error budgets
//!
//! Each budget is a sum of named terms, each a rigorous bound derived in its
//! doc comment and checked at compile time against its stated total, scaled
//! by `SUM_SLACK` to cover the compile-time additions' own roundings.

#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss,
    clippy::cast_possible_wrap,
    reason = "every cast is integer bookkeeping proven in range: between the \
              thresholds |k| < 2^18, so k fits every width, j = k & 127 is in \
              0..128 and m = (k - j)/128 in -1076..=1025; y as i64 runs only \
              for an integer |y| < 2^63; the odd parts are below 2^53 and their \
              exponents within +-1100"
)]

use super::pow_tables as pt;
use crate::algebraic::powers::pown::pown;
use crate::algebraic::rsqrt::rsqrt;
use crate::algebraic::sqrt::sqrt;
use crate::arith::dd::Dd;
use crate::arith::eft::two_product;
use crate::arith::wide320::Wide320;
use crate::arith::ziv::round_dd;
use crate::transcendental::exponential::exp::{
    EXP_FAST_TOTAL, SUM_SLACK, exp_reduced_series, neg_pow2, pow2, reduce_k, reduced_arg,
};
use crate::transcendental::exponential::exp_tables::EXP2_J_DD;
use crate::transcendental::exponential::exp320::{EXP320_EPS, exp_320};
use crate::transcendental::logarithmic::log::{LOG_POW_EPS, log_pow_dd};
use crate::transcendental::logarithmic::log320::{LOG320_EPS, log_320};

/// The canonical quiet NaN.
const CANONICAL_NAN: f64 = f64::from_bits(0x7FF8_0000_0000_0000);

/// A double's sign bit.
const SIGN: u64 = 1 << 63;

/// The bits of +∞, and of 1.
const INF_BITS: u64 = 0x7FF0_0000_0000_0000;
const ONE_BITS: u64 = 0x3FF0_0000_0000_0000;

/// The bits of 1/2.
const HALF_BITS: u64 = 0x3FE0_0000_0000_0000;

/// The bits of 2⁶³: every |y| at or above it is an even integer too large
/// for an `i64`.
const TWO63_BITS: u64 = (1023 + 63) << 52;

/// The fast path's smallest scale exponent m. The mantissa lies in
/// [0.997, 2.006), so for m ≥ −1021 the result is normal; at m = −1022 it
/// is normal when the rounded mantissa is at least 1, which the fast path
/// checks.
const MIN_FAST_SCALE: i32 = -1022;

// ===========================================================================
// Error budgets
// ===========================================================================

/// The bound on |t| that the fast path's terms use. Between the thresholds
/// the true t lies in (ln 2⁻¹⁰⁷⁵ − 2⁻⁴⁰, ln(2¹⁰²⁴) + 2⁻⁴⁰), so |t| < 746.
const T_FAST_MAX: f64 = 746.0;

/// The bound on |t| for the threshold tests, whose heads may reach 1024.
const T_HEAD_MAX: f64 = 1024.0;

/// The log's contribution to the error in t, absolute: L = ln x·(1 + δ)
/// with |δ| ≤ `LOG_POW_EPS`, so y·L = t + t·δ, at most |t|·`LOG_POW_EPS`.
const POW_EXP_LOG: f64 = T_FAST_MAX * LOG_POW_EPS;

/// The product's error in t, absolute. y·Lₕ = p + pe exactly (`two_product`;
/// where the product is below 2⁻⁹⁶⁹, pe may be inexact by up to 2⁻¹⁰⁷⁵).
/// |Lₗ| ≤ u·|Lₕ| with u = 2⁻⁵³, so y·Lₗ rounds by at most u²·|t|·(1 + 2u);
/// pe + fl(y·Lₗ) is at most 2u·|t|·(1 + 2u) and rounds by at most u times
/// that, 2u²·|t|·(1 + 2u), or 2⁻¹⁰⁷⁴ where it is subnormal; the final
/// renormalization is exact. In all at most 3u²·|t|·(1 + 2u) + 2⁻¹⁰⁷³,
/// under 2⁻⁹⁴ for |t| ≤ 746, and under 2⁻⁹³·⁵ for |t| ≤ 1024.
const POW_EXP_PRODUCT: f64 = neg_pow2(94);

/// The error in the double-double t, absolute, for |t| ≤ 746: the sum of
/// the log's and the product's terms.
const POW_EXPONENT_ERR: f64 = POW_EXP_LOG + POW_EXP_PRODUCT;

/// t's head within the margin of the true t, for every head below 1024 in
/// magnitude: its distance from the double-double, at most half an ulp of
/// a head below 1024 (2⁻⁴⁴), plus the double-double's error at |t| ≤ 1024
/// (`LOG_POW_EPS`·1024 for the log, 2⁻⁹³ for the product).
const T_HEAD_ERR: f64 = neg_pow2(44) + T_HEAD_MAX * LOG_POW_EPS + neg_pow2(93);
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const T_MARGIN_COVERS_THE_HEAD: () = assert!(T_HEAD_ERR * SUM_SLACK <= pt::T_MARGIN);

/// The exponent's error as a relative error of the result: an absolute
/// error Δ in t moves eᵗ by the factor e^Δ, and |e^Δ − 1| ≤ |Δ|·(1 + |Δ|)
/// for |Δ| ≤ 1, with |Δ| < 2⁻⁶⁰ here.
const POW_FAST_EXPONENT: f64 = POW_EXPONENT_ERR * (1.0 + neg_pow2(60));

/// Adding tₗ to the reduced argument (`Dd::add_f64`) errs by at most
/// 2u²·(|r| + |tₗ|) < 2u²·2⁻⁸ absolute, which moves eʳ by under 2⁻¹¹⁴
/// relative; bounded by 2⁻¹¹⁰.
const POW_FAST_LO: f64 = neg_pow2(110);

/// The fast path's relative error: the exponent's, the added low part's,
/// and the exponential's own mantissa total (`EXP_FAST_TOTAL`, which covers
/// the reduction, the series, the double-double operations, and the table on
/// the same reduced range). The factors compose multiplicatively; their
/// cross terms, below 2⁻¹³⁰, are inside the slack.
const POW_FAST_TOTAL: f64 = POW_FAST_EXPONENT + POW_FAST_LO + EXP_FAST_TOTAL;

/// The fast path's stated relative bound, the ε of the rounding test.
const POW_FAST_EPS: f64 = neg_pow2(63);
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const POW_FAST_BUDGET_HOLDS: () = assert!(POW_FAST_TOTAL * SUM_SLACK <= POW_FAST_EPS);

/// The accurate path's error in T, absolute, for |T| < 746: L = ln x within
/// `LOG320_EPS` relative and the product truncated by at most 2⁻³¹⁹ of
/// itself, so T is within |T|·(`LOG320_EPS` + 2⁻³¹⁹)·(1 + 2⁻³⁰⁰) of y·ln x.
const POW_ACCURATE_EXPONENT: f64 =
    T_FAST_MAX * (LOG320_EPS + neg_pow2(319)) * (1.0 + neg_pow2(300)) * (1.0 + neg_pow2(60));

/// The accurate path's relative error before its one rounding: the
/// exponent's (as a relative error of eᵀ, as for the fast path) and the
/// exponential kernel's `EXP320_EPS`. Writing 2ⁿ·M is exact.
const POW_ACCURATE_TOTAL: f64 = POW_ACCURATE_EXPONENT + EXP320_EPS;

/// The accurate path's stated bound: 2⁻²⁹⁶ relative.
const POW_ACCURATE_EPS: f64 = neg_pow2(296);
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const POW_ACCURATE_BUDGET_HOLDS: () = assert!(POW_ACCURATE_TOTAL * SUM_SLACK <= POW_ACCURATE_EPS);

/// The bits the accurate path resolves past the rounding bit: 296 − 54.
#[cfg(test)]
const RESOLVED_BITS: u32 = 296 - 54;
/// The deepest published case, 153 identical bits after the rounding bit,
/// lies inside what the accurate path resolves.
#[cfg(test)]
const RESOLVES_THE_DEEPEST_CASE: () = assert!(RESOLVED_BITS > 153);

/// Every boundary case of the perfect-power family lies inside the integer
/// power's exact decider: n ≤ 34 with a root of at most 27 bits.
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const BOUNDARY_CASES_ARE_EXACT_IN_POWN: () = assert!(pt::LL_MAX_N * 27 <= 2048);

// ===========================================================================
// The function
// ===========================================================================

/// The route that decided a result, for the self-checks.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Route {
    /// A special value.
    Special,
    /// Integer y with |y| < 2⁶³, by the integer power.
    Pown,
    /// |y| ≥ 2⁶³, settled without evaluating.
    Huge,
    /// y = 1/2.
    Sqrt,
    /// y = −1/2.
    Rsqrt,
    /// t above `T_OVF`.
    Overflow,
    /// t below `T_ZERO`.
    Underflow,
    /// The fast path's rounding test decided.
    Fast,
    /// x a power of two with E·y an integer.
    PowerOfTwo,
    /// x a perfect 2ᵏ-th power, by the integer power of its root.
    PerfectPower,
    /// The accurate path.
    Accurate,
}

/// The power function xʸ, correctly rounded on every known hard case, with
/// an estimated chance below 2⁻¹⁰⁰ that any input is misrounded; see the
/// module documentation for the regimes that are proven and the estimate
/// that covers the rest. The special values follow IEEE 754-2019 section
/// 9.2.1 and N3220 F.10.4.5; `pow(x, ±0)` and `pow(1, y)` are 1 for every
/// x and y, NaN included.
#[doc(alias = "powf")]
#[must_use]
pub const fn pow(x: f64, y: f64) -> f64 {
    pow_routed(x, y).0
}

/// [`pow`] with the route that decided it.
pub(crate) const fn pow_routed(x: f64, y: f64) -> (f64, Route) {
    if let Some(v) = special(x, y) {
        return (v, Route::Special);
    }
    let ya = y.to_bits() & !SIGN;
    if integer_class(ya).0 {
        if ya < TWO63_BITS {
            return (pown(x, y as i64), Route::Pown);
        }
        return (huge(x, y), Route::Huge);
    }
    if y.to_bits() == HALF_BITS {
        return (sqrt(x), Route::Sqrt);
    }
    if y.to_bits() == HALF_BITS | SIGN {
        return (rsqrt(x), Route::Rsqrt);
    }
    core(x, y)
}

/// Whether the finite nonzero |y| with bits `ya` is an integer, and whether
/// it is an odd one. |y| < 1 is not an integer; |y| ≥ 2⁵² is (its ulp is at
/// least 1), odd only in [2⁵², 2⁵³) with its last bit set; in between, the
/// significand's bits below the binary point decide.
const fn integer_class(ya: u64) -> (bool, bool) {
    let e = (ya >> 52) as u32;
    if e < 1023 {
        return (false, false);
    }
    if e >= 1075 {
        return (true, e == 1075 && ya & 1 == 1);
    }
    let shift = 1075 - e; // 1 to 52
    let sig = (ya & ((1 << 52) - 1)) | (1 << 52);
    let below = sig & ((1 << shift) - 1);
    (below == 0, below == 0 && (sig >> shift) & 1 == 1)
}

/// The special-value rows (module docs), or `None` when x is finite and
/// nonzero, y is finite and nonzero, and x < 0 only with an integer y.
const fn special(x: f64, y: f64) -> Option<f64> {
    let xb = x.to_bits();
    let yb = y.to_bits();
    let xa = xb & !SIGN;
    let ya = yb & !SIGN;
    if ya == 0 || xb == ONE_BITS {
        return Some(1.0);
    }
    if xa > INF_BITS || ya > INF_BITS {
        return Some(CANONICAL_NAN);
    }
    let y_neg = yb >> 63 == 1;
    if ya == INF_BITS {
        if xa == ONE_BITS {
            return Some(1.0); // x = −1
        }
        // |x| < 1 with y = −∞, or |x| > 1 with y = +∞, overflows.
        let big = (xa < ONE_BITS) == y_neg;
        return Some(if big { f64::INFINITY } else { 0.0 });
    }
    let (int, odd) = integer_class(ya);
    let x_neg = xb >> 63 == 1;
    if xa == 0 || xa == INF_BITS {
        // Zero and infinity are reciprocal: ±∞ behaves as ±0 with y negated,
        // decided by comparing signs, never by negating y.
        let big = if xa == 0 { y_neg } else { !y_neg };
        let mag = if big { f64::INFINITY } else { 0.0 };
        return Some(if odd && x_neg { -mag } else { mag });
    }
    if x_neg && !int {
        return Some(CANONICAL_NAN);
    }
    None
}

/// |y| ≥ 2⁶³ (an even integer), x finite and nonzero, x ≠ 1: 1 for x = −1,
/// else +∞ when y·ln|x| > 0 and +0 when it is negative (module docs).
const fn huge(x: f64, y: f64) -> f64 {
    let xa = x.to_bits() & !SIGN;
    if xa == ONE_BITS {
        return 1.0;
    }
    let small = xa < ONE_BITS;
    if small == (y < 0.0) {
        f64::INFINITY
    } else {
        0.0
    }
}

/// x > 0 finite, y finite, not an integer, and not ±1/2: thresholds, the fast
/// path, the boundary cases, then the accurate path. Visible to the rest of
/// the family.
pub(super) const fn core(x: f64, y: f64) -> (f64, Route) {
    let t = exponent_dd(x, y);
    if t.hi > pt::T_OVF {
        return (f64::INFINITY, Route::Overflow);
    }
    if t.hi < pt::T_ZERO {
        return (0.0, Route::Underflow);
    }
    if let Some(v) = fast(t) {
        return (v, Route::Fast);
    }
    if let Some(r) = boundary(x, y) {
        return r;
    }
    (accurate(x, y), Route::Accurate)
}

/// t = y·ln x as a double-double, within `POW_EXPONENT_ERR` absolute for
/// |t| ≤ 746 (module docs and `POW_EXP_PRODUCT`).
#[inline]
const fn exponent_dd(x: f64, y: f64) -> Dd {
    let l = log_pow_dd(x);
    let (p, pe) = two_product(y, l.hi);
    Dd::from_sum(p, pe + y * l.lo)
}

/// The fast path: eᵗ for a double-double t between the thresholds, `Some`
/// when the rounding test decides and the result is normal.
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "t, k, j, m, r: the exponential's reduction notation"
)]
const fn fast(t: Dd) -> Option<f64> {
    let k = reduce_k(t.hi);
    let kf = k as f64;
    let j = (k & 127) as usize;
    let m = ((k - j as i64) / 128) as i32;
    if m >= 1024 || m < MIN_FAST_SCALE {
        return None;
    }
    let r = reduced_arg(t.hi, kf).add_f64(t.lo);
    let er = exp_reduced_series(r);
    let (th, tl) = EXP2_J_DD[j];
    let mant = Dd { hi: th, lo: tl }.mul(er);
    match round_dd(mant, POW_FAST_EPS) {
        Some(d) if m > MIN_FAST_SCALE || d >= 1.0 => Some(d * pow2(m)),
        _ => None,
    }
}

/// A finite nonzero |v| (bits without the sign) as (M, e) with |v| = M·2ᵉ
/// and M odd.
const fn odd_parts(abs_bits: u64) -> (u64, i64) {
    let field = abs_bits >> 52;
    let frac = abs_bits & ((1 << 52) - 1);
    let (sig, e) = if field == 0 {
        (frac, -1074_i64)
    } else {
        (frac | (1 << 52), field as i64 - 1075)
    };
    let tz = sig.trailing_zeros();
    (sig >> tz, e + tz as i64)
}

/// 2ᵀ rounded to nearest: exact for −1074 ≤ T ≤ 1023, +∞ from 1024, +0 below
/// −1075, and the tie at T = −1075, between +0 and 2⁻¹⁰⁷⁴, to the even +0.
const fn power_of_two(t: i128) -> f64 {
    if t >= 1024 {
        f64::INFINITY
    } else if t >= -1022 {
        f64::from_bits(((t + 1023) as u64) << 52)
    } else if t >= -1074 {
        f64::from_bits(1 << (t + 1074))
    } else {
        // At T = −1075 the tie between +0 and 2⁻¹⁰⁷⁴ goes to the even +0;
        // below it the power is under half the least subnormal.
        0.0
    }
}

/// The boundary cases (module docs): `Some` for x = 2ᴱ with E·y an integer
/// and for x a perfect 2ᵏ-th power with k ≤ 5, decided exactly or by the
/// integer power of the root; `None` otherwise. x > 0 finite; y finite and
/// not an integer, so |y| = n·2⁻ᵏ with n odd and k ≥ 1.
#[allow(
    clippy::many_single_char_names,
    reason = "x, y, k, n, r: the module doc's notation"
)]
const fn boundary(x: f64, y: f64) -> Option<(f64, Route)> {
    let (mx, ex) = odd_parts(x.to_bits());
    let (ny, ey) = odd_parts(y.to_bits() & !SIGN);
    let k = (-ey) as u32;
    let n = if y < 0.0 { -(ny as i64) } else { ny as i64 };
    if mx == 1 {
        // k ≤ 10 is tested first, so the shift below stays in range.
        if k > pt::MAX_POW2_ROOT_LOG2 || ex % (1 << k) != 0 {
            return None;
        }
        let t = (ex >> k) as i128 * n as i128;
        return Some((power_of_two(t), Route::PowerOfTwo));
    }
    if k > pt::LL_MAX_ROOT_LOG2 || ex % (1 << k) != 0 {
        return None;
    }
    // k exact square roots of the odd significand: each `sqrt` is correctly
    // rounded, so it returns the integer root of a perfect square exactly,
    // and the integer test rejects every other.
    let mut root = mx;
    let mut i = 0;
    while i < k {
        let s = sqrt(root as f64) as u64;
        if s * s != root {
            return None;
        }
        root = s;
        i += 1;
    }
    // r = root·2^(eₓ/2ᵏ), exact: root < 2²⁷ and |eₓ/2ᵏ| ≤ 537.
    let r = root as f64 * pow2((ex >> k) as i32);
    Some((pown(r, n), Route::PerfectPower))
}

/// The accurate path: L = ln x and T = y·L in the 320-bit number, eᵀ as
/// 2ⁿ·M, and one rounding, within `POW_ACCURATE_EPS` before it.
#[allow(
    clippy::many_single_char_names,
    reason = "x, y, l, t, n, m: the module doc's notation"
)]
const fn accurate(x: f64, y: f64) -> f64 {
    let l = log_320(x);
    let t = Wide320::from_f64(y).mul(l);
    let (n, mut m) = exp_320(t);
    m.exp = n;
    m.to_f64()
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
#[allow(clippy::float_cmp, reason = "the self-checks compare exact values")]
mod tests {
    use super::{
        POW_EXPONENT_ERR, RESOLVES_THE_DEEPEST_CASE, Route, accurate, boundary, exponent_dd, fast,
        pow_routed,
    };
    use crate::algebraic::powers::pown::pown;
    use crate::arith::wide320::Wide320;
    use crate::primitives::round::trunc;
    use crate::transcendental::logarithmic::log::log;
    use crate::transcendental::logarithmic::log320::log_320;
    use crate::transcendental::power::pow_tables::{POW_DEEP, T_OVF, T_ZERO};

    fn splitmix64(state: &mut u64) -> u64 {
        *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = *state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// A double in [lo, hi), uniform in value.
    #[allow(clippy::cast_precision_loss, reason = "53 random bits: exact")]
    fn uniform(state: &mut u64, lo: f64, hi: f64) -> f64 {
        let u = (splitmix64(state) >> 11) as f64 / (1_u64 << 53) as f64;
        lo + (hi - lo) * u
    }

    /// A positive double whose exponent is uniform in [lo, hi).
    fn log_uniform(state: &mut u64, lo: i32, hi: i32) -> f64 {
        let span = u64::try_from(hi - lo).expect("span");
        let e = lo + i32::try_from(splitmix64(state) % span).expect("e");
        let frac = splitmix64(state) & ((1 << 52) - 1);
        f64::from_bits((u64::try_from(e + 1023).expect("exp") << 52) | frac)
    }

    /// A finite y that is not an integer and not ±1/2, from a candidate.
    fn non_integer(y: f64) -> f64 {
        if y == trunc(y) || y.abs() == 0.5 {
            y + 0.123_456_789
        } else {
            y
        }
    }

    #[test]
    fn pow_routes_each_case() {
        let two = |e: i32| f64::from_bits(u64::try_from(e + 1023).expect("e") << 52);
        let mid = 262_143.0_f64 * 262_143.0;
        let cases: [(f64, f64, Route); 17] = [
            (f64::NAN, 0.0, Route::Special),
            (1.0, f64::NAN, Route::Special),
            (-0.0, 0.5, Route::Special),
            (-2.5, 1.5, Route::Special),
            (-3.0, 5.0, Route::Pown),
            (0.75, -40.0, Route::Pown),
            (0.75, 9.3e18, Route::Huge),
            (-1.0, -9.3e18, Route::Huge),
            (7.0, 0.5, Route::Sqrt),
            (7.0, -0.5, Route::Rsqrt),
            (3.0, 1000.3, Route::Overflow),
            (3.0, -1000.3, Route::Underflow),
            (3.0, 1.3, Route::Fast),
            (two(-512), 2.0625, Route::PowerOfTwo),
            (two(-430), 2.5, Route::PowerOfTwo),
            (mid, 1.5, Route::PerfectPower),
            (3.0, -665.3, Route::Accurate),
        ];
        for (x, y, want) in cases {
            assert_eq!(pow_routed(x, y).1, want, "pow({x:e}, {y:e})");
        }
        // The tie 2^-1075 goes to the even +0; the midpoint (2^18 - 1)^3 to
        // even as the integer power decides it.
        assert_eq!(pow_routed(two(-430), 2.5).0.to_bits(), 0);
        assert_eq!(pow_routed(mid, 1.5).0, pown(262_143.0, 3));
    }

    /// The fast path against the accurate path on seeded pairs, weighted to
    /// positive x in (2^-10, 2^10) with |y| ≤ 8: wherever the fast path
    /// accepts, the two agree bit for bit, and it accepts nearly all.
    #[test]
    fn pow_fast_path_agrees_with_the_accurate_path() {
        let mut state = 0x5EED_0070_0000_0001;
        let mut accepted = 0_u32;
        let total = 20_000_u32;
        for i in 0..total {
            let (x, y) = if i % 4 == 3 {
                (
                    log_uniform(&mut state, -300, 300),
                    uniform(&mut state, -2.0, 2.0),
                )
            } else {
                (
                    log_uniform(&mut state, -10, 10),
                    uniform(&mut state, -8.0, 8.0),
                )
            };
            let y = non_integer(y);
            let t = exponent_dd(x, y);
            if t.hi > T_OVF || t.hi < T_ZERO {
                continue;
            }
            if let Some(v) = fast(t) {
                accepted += 1;
                assert_eq!(v.to_bits(), accurate(x, y).to_bits(), "pow({x:e}, {y:e})");
            }
        }
        assert!(
            accepted * 100 >= total * 99,
            "only {accepted} of {total} accepted"
        );
    }

    /// The double-double t against the 320-bit T: within `POW_EXPONENT_ERR`.
    #[test]
    fn pow_exponent_meets_its_bound() {
        let mut state = 0x5EED_0070_0000_0002;
        for _ in 0..5_000 {
            let x = log_uniform(&mut state, -1000, 1000);
            let y = non_integer(uniform(&mut state, -0.7, 0.7));
            let t = exponent_dd(x, y);
            let wide = Wide320::from_f64(y).mul(log_320(x));
            let d = Wide320::from_f64(t.hi)
                .add(Wide320::from_f64(t.lo))
                .sub(wide)
                .to_f64()
                .abs();
            assert!(d <= POW_EXPONENT_ERR, "pow({x:e}, {y:e}): t off by {d:e}");
        }
    }

    /// The boundary step against the accurate path where both apply: exact
    /// results that are not ties, from powers of two and perfect powers.
    #[test]
    fn pow_boundary_agrees_with_the_accurate_path() {
        let mut checked = 0;
        for (s, k) in [
            (3_u64, 1_u32),
            (5, 1),
            (7, 2),
            (9, 2),
            (3, 3),
            (5, 3),
            (3, 4),
        ] {
            let m = s.pow(1 << k);
            for e in [-8_i32, 0, 6] {
                #[allow(clippy::cast_precision_loss, reason = "m below 2^53: exact")]
                let x =
                    m as f64 * f64::from_bits(u64::try_from(e * (1 << k) + 1023).expect("e") << 52);
                for n in [1_i32, 3, 5, -1, -3] {
                    let y = f64::from(n) / f64::from(1_u32 << k);
                    if y == trunc(y) || y.abs() == 0.5 {
                        continue;
                    }
                    let got = boundary(x, y)
                        .unwrap_or_else(|| panic!("pow({x:e}, {y:e}): not a perfect power"))
                        .0;
                    assert_eq!(got.to_bits(), accurate(x, y).to_bits(), "pow({x:e}, {y:e})");
                    checked += 1;
                }
            }
        }
        for (e, y) in [(-512_i32, 2.0625), (64, 1.5), (4, -2.75), (-1008, 1.0625)] {
            let x = f64::from_bits(u64::try_from(e + 1023).expect("e") << 52);
            let got = boundary(x, y).expect("a power of two").0;
            assert_eq!(got.to_bits(), accurate(x, y).to_bits(), "pow({x:e}, {y:e})");
            checked += 1;
        }
        assert!(checked > 50);
        // Not a boundary case: a significand that is not a perfect power
        // (3, 10), an exponent that is not a multiple of 2^k (18 = 9·2,
        // 648 = 81·2^3, 2^3 under y = 1/4), and k past the bound (2^-6).
        for (x, y) in [
            (3.0, 1.5),
            (10.0, 0.25),
            (18.0, 1.5),
            (648.0, 0.25),
            (8.0, 0.25),
            (6561.0, 0.015_625),
        ] {
            assert!(
                boundary(x, y).is_none(),
                "pow({x:e}, {y:e}) is not a boundary case"
            );
        }
    }

    /// The accurate path alone decides the deepest published pairs.
    #[test]
    fn pow_accurate_path_decides_the_deepest_cases() {
        let () = RESOLVES_THE_DEEPEST_CASE;
        for &(xb, yb, want) in &POW_DEEP {
            let (x, y) = (f64::from_bits(xb), f64::from_bits(yb));
            assert_eq!(accurate(x, y).to_bits(), want, "pow({x:e}, {y:e})");
        }
    }

    /// The fraction of inputs reaching the accurate path, per band, stays
    /// under 1 in 200: the moderate band, x near 1 with large |y|, and normal
    /// results near overflow and near the subnormal range. (Results that may
    /// be subnormal all take the accurate path, which rounds them at their
    /// own precision.)
    #[test]
    fn pow_accurate_fraction_per_band_is_small() {
        let mut state = 0x5EED_0070_0000_0003;
        for (name, band) in [
            ("moderate", 0),
            ("near 1", 1),
            ("near overflow", 2),
            ("near underflow", 3),
        ] {
            let total = 20_000_u32;
            let mut slow = 0_u32;
            for _ in 0..total {
                let (x, y) = match band {
                    0 => (
                        log_uniform(&mut state, -10, 10),
                        uniform(&mut state, -8.0, 8.0),
                    ),
                    1 => {
                        let d = log_uniform(&mut state, -52, -10);
                        (1.0 + d, uniform(&mut state, -700.0, 700.0) / d)
                    }
                    _ => {
                        let x = uniform(&mut state, 1.5, 4.0);
                        let target = if band == 2 {
                            uniform(&mut state, 690.0, 709.7)
                        } else {
                            uniform(&mut state, -708.3, -690.0)
                        };
                        (x, target / log(x))
                    }
                };
                if pow_routed(x, non_integer(y)).1 == Route::Accurate {
                    slow += 1;
                }
            }
            assert!(
                slow * 200 <= total,
                "{name}: {slow} of {total} reached the accurate path"
            );
        }
    }
}
