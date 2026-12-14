// src/transcendental/exponential/exp10.rs

//! The base-10 exponential `exp10(x) = 10ˣ`, correctly rounded over the
//! whole domain.
//!
//! # Method (Ziv's two steps, on `exp`'s kernels)
//!
//! Write x·log₂10 = k/128 + f with k = roundeven(x·128·log₂10), so
//!
//! ```text
//! 10ˣ = 2ᵐ·2^(j/128)·eᵗ,   t = (x − k·C)·ln 10,   C = log₁₀2/128,
//! ```
//!
//! with j = k mod 128 and m = (k − j)/128 (the exponent identity; `exp10`
//! is IEEE 754-2019 Table 9.1, p. 59). The reduced t lands in the same
//! interval as `exp`'s reduced argument: |t| ≤ `T_RADIUS` ≤ 711/2¹⁸, the
//! interval both machine-checked `exp` claims are proven over, which the
//! compile-time check `EXP10_T_IN_THE_EXP_CLAIMS_INTERVAL` pins. So the
//! fast path reuses `exp`'s degree-6 polynomial ([`exp_reduced_series`])
//! and its 2^(j/128) double-double table, and the accurate path reuses
//! `exp`'s degree-16 series ([`exp_series_wide`]) and its 192-bit table,
//! each with its proven claim unchanged.
//!
//! **Why |t| stays inside the interval.** The ideal k is within 1/2 of
//! x·128·log₂10; computing it as roundeven(fl(x·`INV_L10_128`)) can move it
//! by one more step only when fl(x·K) rounds across a half-integer, and
//! both that float rounding and K's own are below 2⁻³⁵·⁹ (|x·K| < 2¹⁷·¹ on
//! the domain the fast and accurate paths see, |x| < 324). So
//! |x − k·C| ≤ C·(1/2 + 2⁻³⁴·⁹), and with the reduction arithmetic's
//! absolute error (below 2⁻¹⁰⁷, derived at [`reduced_arg10`]) the product
//! by ln 10 stays below `T_RADIUS` = ln 2/256·(1 + 2⁻³³) + 2⁻¹⁰⁵ <
//! 711/2¹⁸. The generator computed the ceiling and the compile-time check
//! compares the two constants.
//!
//! # Correct rounding
//!
//! The fast path's bound is rigorous and its test is exact, so an accepted
//! result is correctly rounded. The accurate path is within 2⁻¹⁶⁷ relative.
//! On each completeness domain the worst case has at most 65 identical
//! bits after the rounding bit at the result's own precision (Handbook of
//! Floating-Point Arithmetic, 2010, Table 12.10, p. 451, with Table 12.4,
//! p. 417, for normal results; CORE-MATH's `exp10.wc` `BaCSeL` statement,
//! lines 1692–1694, for subnormal results, where the deepest run is 49),
//! so the true value is more than 2^−(54 + 65 + 1) relative from every
//! breakpoint (at the result's own precision for a subnormal result,
//! where the margin is wider still), and the single rounding is correct.
//! What the data leaves out is closed here:
//!
//! - **|x| < 2⁻⁵⁴ by a proven rule** (Handbook Table 12.4, p. 417: the
//!   round-to-1 bounds are 2⁻⁵³/ln 10 and 2⁻⁵⁴/ln 10). For
//!   0 < x ≤ `T_POS`, 10ˣ < 1 + 2⁻⁵³, the midpoint above 1, so the result
//!   is 1. For `T_POS` < x < 2⁻⁵⁴, 10ˣ > 1 + 2⁻⁵³ and
//!   10ˣ ≤ 1 + x·ln 10·(1 + x·ln 10) < 1 + 1.16·2⁻⁵³ < 1 + 3·2⁻⁵³, the
//!   next midpoint, so the result is 1 + 2⁻⁵². For −`T_NEG` ≤ x < 0,
//!   10ˣ > 1 − 2⁻⁵⁴, the midpoint below 1: the result is 1. For
//!   −2⁻⁵⁴ < x < −`T_NEG`, 10ˣ < 1 − 2⁻⁵⁴ and 10ˣ ≥ 1 + x·ln 10 >
//!   1 − 2.31·2⁻⁵⁴ > 1 − 3·2⁻⁵⁴, the next midpoint, so the result is
//!   1 − 2⁻⁵³. No input here is a tie: every x here is a non-integer
//!   double, p/q in lowest terms with q > 1, and 10ˣ is then irrational: a
//!   rational r = 10ˣ would give rᵠ = 2ᵖ·5ᵖ, so by unique factorization
//!   r = 2ᵐ·5ᵐ with mq = p, which gcd(p, q) = 1 rules out. The thresholds
//!   are decided by the exact oracle, not estimated: near `T_POS` the
//!   doubles are spaced 2⁻¹⁰⁷ and the second-order term of 10ˣ moves the
//!   boundary by about that much, so no fixed-precision path could be shown
//!   to decide them.
//! - **Below log₁₀(2⁻¹⁰⁷⁴) by monotonicity.** For
//!   `X_ZERO` < x < `X_MINSUB`, 2⁻¹⁰⁷⁵ < 10ˣ < 2⁻¹⁰⁷⁴: above the midpoint
//!   between 0 and the least subnormal and below the least subnormal, so
//!   the result is 2⁻¹⁰⁷⁴. For x ≤ `X_ZERO`, 10ˣ < 2⁻¹⁰⁷⁵: the result is
//!   +0. There is no tie: 10ˣ is never a power of 2 for x ≠ 0 (it is
//!   irrational).
//! - **Integer x in [0, 22] is exact** (10²² = 2²²·5²² and 5²² has 51
//!   bits); the table interception returns it, for speed: the accurate
//!   path would round its 2⁻¹⁶⁷ approximation to the same double.
//!   **x = 23 is a tie:** 10²³ = 5²³·2²³ with 5²³ odd and 54 bits long
//!   lies exactly halfway between two doubles, so the interception is
//!   required for correctness, since a one-sided approximation cannot decide a
//!   tie. It returns the even neighbor. Every other integer x gives a 10ˣ
//!   that is neither a double nor a midpoint (for k ≥ 24 the odd part 5ᵏ
//!   has at least 56 bits; for k < 0, 10ᵏ is not dyadic), and an exact
//!   rational computation over every integer input puts the deepest such
//!   near-miss well inside the accurate path's reach.
//! - **Overflow and the subnormal seam.** 10ˣ is increasing and `X_OVF` is
//!   the largest double with 10ˣ below 2¹⁰²⁴·(1 − 2⁻⁵⁴), the
//!   round-to-nearest overflow boundary (IEEE 754-2019 §4.3.1). The fast
//!   path requires x > `X_SUB` strictly (the least double with a normal
//!   10ˣ), so its result is normal: results that may be subnormal take the
//!   accurate path, which rounds at subnormal precision, removing any
//!   double rounding.
//!
//! # The fast path's scaling is exact
//!
//! For x > `X_SUB`, 10ˣ ≥ 2⁻¹⁰²², so x·128·log₂10 ≥ −130816 − 2⁻³⁵ and
//! k = roundeven(fl(·)) ≥ −130816: m = ⌊k/128⌋ ≥ −1022 and `pow2(m)` is a
//! normal power of two. When m = −1022 the true mantissa 10ˣ·2¹⁰²² is at
//! least 1 (otherwise the result would be subnormal, excluded by
//! x > `X_SUB`), so an accepted dm is at least 1 and dm·2ᵐ is normal;
//! for m > −1022, dm > 0.996 keeps the product normal too. A normal
//! product of a double and a power of two is exact, so the mantissa's
//! error bound is the result's, and Ziv's test's normal-result assumption
//! holds. At the top, m ≥ 1024 sends the input to the accurate path, as
//! `exp` does at its own overflow edge.
//!
//! # Special values
//!
//! `exp10(NaN)` is the canonical NaN; `exp10(±0) = 1`; `exp10(+∞) = +∞`,
//! `exp10(−∞) = +0` (N3220 F.10.3.2, p. 527); above `X_OVF`, `+∞`; at or
//! below `X_ZERO`, `+0`.

#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss,
    clippy::cast_possible_wrap,
    reason = "every cast is in the reduction's integer bookkeeping: the \
              remaining domain keeps |x| < 324, so |k| ≤ 137728 < 2^18 and k \
              fits every width exactly, j = k & 127 is in 0..128, m = \
              (k − j)/128 is in −1076..=1025, and the integer interception's \
              n is in 0..=23; each bound is in the rustdoc"
)]

use super::exp::{EXP_FAST_CUBE, SUM_SLACK, exp_reduced_series, exp_series_wide, neg_pow2, pow2};
use super::exp_tables as te;
use super::exp10_tables as t;
use crate::arith::dd::Dd;
use crate::arith::eft::{two_product, two_sum};
use crate::arith::wide::Wide;
use crate::arith::ziv::round_dd;
use crate::primitives::round::roundeven;
use crate::transcendental::exponential::exp::ACCURATE_TARGET;

/// The reduced t lands inside the interval both `exp` claims are proven
/// over, which is what lets this file reuse them unchanged.
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const EXP10_T_IN_THE_EXP_CLAIMS_INTERVAL: () = assert!(t::T_RADIUS <= t::EXP_CLAIM_RADIUS);

// ===========================================================================
// Error budgets
// ===========================================================================
//
// Each budget is a sum of named terms, every one a rigorous bound derived in
// its doc comment, as in exp.rs; the polynomial terms are exp's
// machine-checked claims, valid here because |t| ≤ T_RADIUS lies inside
// their proven interval (the compile-time check above). Each stated total
// is checked at compile time against the sum of its terms, scaled by
// SUM_SLACK as every budget in this tier is.

/// e^t over |t| ≤ `T_RADIUS` < 2⁻⁸·⁵ stays below 1 + 2⁻⁸, so an absolute
/// error on eᵗ is at most (1 + 2⁻⁸) times as large relative to
/// eᵗ ≥ e^(−`T_RADIUS`): the same conversion exp.rs derives for its own
/// reduced range, restated here because the constant is private to exp.rs.
const ABS_TO_REL_10: f64 = 1.0 + neg_pow2(8);

/// The degree-6 polynomial's truncation, relative: the machine-checked
/// `exp_fast` claim (3·2⁻⁷³ absolute over |t| ≤ 711/2¹⁸) times the
/// conversion.
const EXP10_FAST_POLY: f64 = te::EXP_FAST_POLY_BOUND * ABS_TO_REL_10;

/// The polynomial's tail 1/6 + t/24 + t²/120 + t³/720, evaluated in doubles
/// from t's high part inside [`exp_reduced_series`]: exactly exp.rs's
/// derivation on the same interval: four roundings of values below 0.17
/// (under 2⁻⁵³·⁵ absolute), plus dropping t's low part (under 2⁻⁶¹·⁵ times
/// the tail's derivative 0.05), all multiplied by t³ ≤ 2⁻²⁵·⁶: under
/// 2⁻⁷⁹·¹ absolute, under 2⁻⁷⁸ relative to eᵗ.
const EXP10_FAST_TAIL: f64 = neg_pow2(78);

/// The double-double operations, and the product t = r·(ln 10). The series'
/// own operations are exp.rs's count: under 20u² relative (the term
/// t³·tail, formed in doubles, is exp.rs's `EXP_FAST_CUBE`, added to the
/// total on its own). Forming t adds
/// one `Dd::mul` (7u² relative of t) and the pair `LN10_HI` + `LN10_LO`'s
/// representation error (2⁻¹⁰⁶ relative of ln 10, bounded 2⁻¹⁰⁴): both act
/// as an absolute error on the exponent t, |δt| ≤ |t|·(7u² + 2⁻¹⁰⁴) <
/// 2⁻¹¹², moving eᵗ by under 2⁻¹¹¹ relative. In all, under 2⁻¹⁰⁰.
const EXP10_FAST_DD: f64 = neg_pow2(100);

/// The table entry 2^(j/128) as a double-double: within 2⁻¹⁰⁶ relative,
/// bounded by exp.rs's exported figure.
const EXP10_FAST_TABLE: f64 = super::exp::EXP_FAST_TABLE;

/// The reduction's absolute error on r = x − k·C, from [`reduced_arg10`]'s
/// derivation: under 2⁻¹⁰⁷·⁵. Multiplied by ln 10 it moves t by under
/// 2⁻¹⁰⁶·³, and eᵗ by the factor e^δ: under 2⁻¹⁰⁶ relative.
const EXP10_FAST_REDUCTION: f64 = neg_pow2(106);

/// The fast path's mantissa 2^(j/128)·eᵗ, relative error: the sum of its
/// terms.
pub(in crate::transcendental) const EXP10_FAST_TOTAL: f64 = EXP10_FAST_POLY
    + EXP10_FAST_TAIL
    + EXP_FAST_CUBE
    + EXP10_FAST_DD
    + EXP10_FAST_TABLE
    + EXP10_FAST_REDUCTION;

/// The fast path's stated relative bound, the ε the rounding test uses.
const EXP10_FAST_REL: f64 = neg_pow2(63);
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const EXP10_FAST_BUDGET_HOLDS: () = assert!(EXP10_FAST_TOTAL * SUM_SLACK <= EXP10_FAST_REL);

/// The target suffices for the data: the largest run on a completeness
/// domain is 65 (Handbook Table 12.10), needing the value within
/// 2^−(54 + 65 + 1) at the result's own precision; the subnormal domain's
/// 49 at reduced precision asks for less.
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const EXP10_TARGET_COVERS_THE_DATA: () = assert!(ACCURATE_TARGET <= neg_pow2(54 + 65 + 1));

/// The degree-16 series' truncation, relative: the machine-checked
/// `exp_accurate` claim (2⁻¹⁹² absolute over the same interval) times the
/// conversion.
const EXP10_ACC_POLY: f64 = te::EXP_ACCURATE_POLY_BOUND * ABS_TO_REL_10;

/// The 192-bit reduction's and product's absolute error on t. The product
/// |k|·(`C_WIDE_HI`) truncates by at most 2⁻¹⁹¹ of itself, at most
/// |x| + C/2 < 324; the low word's product and the two subtractions
/// (results near |r| < 2⁻⁸·⁷) truncate by under 2⁻¹⁹⁸; the two-word split
/// of C is short by under 2⁻³⁹¹, times |k| < 2¹⁸: under 2⁻³⁷³. That δr,
/// times ln 10, and the product r·(`LN10_WIDE`)'s own truncation (2⁻¹⁹¹ of
/// |t| < 2⁻⁸·⁵) with `LN10_WIDE`'s rounding (2⁻¹⁹² relative, as 2⁻¹⁹⁹·⁵ on
/// t), give |δt| < 2⁻¹⁸¹·², moving eᵗ by under 2⁻¹⁸¹ relative. Bounded by
/// 2⁻¹⁸⁰.
const EXP10_ACC_REDUCTION: f64 = neg_pow2(180);

/// Horner's rule over 16 steps on |t| ≤ `T_RADIUS`: exp.rs's count on the
/// same interval, under 2⁻¹⁸⁶ relative.
const EXP10_ACC_HORNER: f64 = neg_pow2(186);

/// The 192-bit table entry, rounded to nearest: within 2⁻¹⁹² relative
/// (bounded by 2⁻¹⁹¹).
const EXP10_ACC_TABLE: f64 = neg_pow2(191);

/// The final product 2^(j/128)·eᵗ, truncated by at most 2⁻¹⁹¹ of itself.
const EXP10_ACC_PRODUCT: f64 = neg_pow2(191);

/// The accurate path's relative error before its one rounding.
pub(in crate::transcendental) const EXP10_ACCURATE_TOTAL: f64 =
    EXP10_ACC_POLY + EXP10_ACC_REDUCTION + EXP10_ACC_HORNER + EXP10_ACC_TABLE + EXP10_ACC_PRODUCT;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const EXP10_ACCURATE_BUDGET_HOLDS: () =
    assert!(EXP10_ACCURATE_TOTAL * SUM_SLACK <= ACCURATE_TARGET);

/// The next double above 1 and the next below it, the tiny band's nonunit
/// results.
const ONE_UP: f64 = f64::from_bits(0x3FF0_0000_0000_0001);
const ONE_DOWN: f64 = f64::from_bits(0x3FEF_FFFF_FFFF_FFFF);

/// The base-10 exponential.
#[must_use]
pub const fn exp10(x: f64) -> f64 {
    let bits = x.to_bits();
    let abs = bits & 0x7FFF_FFFF_FFFF_FFFF;
    if abs > 0x7FF0_0000_0000_0000 {
        return f64::from_bits(0x7FF8_0000_0000_0000); // NaN -> canonical NaN
    }
    if abs == 0x7FF0_0000_0000_0000 {
        return if bits >> 63 == 1 { 0.0 } else { f64::INFINITY }; // -inf -> +0, +inf -> +inf
    }
    if abs == 0 {
        return 1.0; // 10^±0 = 1
    }
    if abs < 0x3C90_0000_0000_0000 {
        // |x| < 2^-54: the tiny band's rule (module doc).
        return if bits >> 63 == 0 {
            if x <= t::T_POS { 1.0 } else { ONE_UP }
        } else if x >= -t::T_NEG {
            1.0
        } else {
            ONE_DOWN
        };
    }
    if x > t::X_OVF {
        return f64::INFINITY;
    }
    if x < t::X_MINSUB {
        // 10^x < 2^-1074: +0 at or below X_ZERO, else the least subnormal
        // by monotonicity (module doc).
        return if x <= t::X_ZERO {
            0.0
        } else {
            f64::from_bits(1)
        };
    }
    if let Some(v) = exp10_exact(bits, x) {
        return v;
    }
    // Results that may be subnormal (x at or below X_SUB) skip the fast
    // path: the accurate path rounds at subnormal precision. Every other
    // input tries the fast path first.
    if x > t::X_SUB
        && let Some(d) = exp10_fast(x)
    {
        return d;
    }
    exp10_wide(x).to_f64()
}

/// The exact interception: `Some(10ˣ)` for integer x in [0, 22] (each a
/// double) and `Some` of the even neighbor for the halfway case x = 23,
/// else `None`. The [0, 22] entries are for speed (the accurate path would
/// round to the same double); the tie at 23 is required for correctness,
/// since a one-sided approximation cannot decide a tie (module doc). The
/// self-checks call this directly, so a skipped interception is caught
/// even where the general path happens to agree.
#[inline]
const fn exp10_exact(bits: u64, x: f64) -> Option<f64> {
    if x >= 1.0 && x <= 23.0 {
        // n = x truncated; the bits comparison keeps only integer x.
        let n = x as i64 as usize;
        if (n as f64).to_bits() == bits {
            return Some(if n == 23 {
                t::EXP10_TIE_23
            } else {
                t::TEN_POW[n]
            });
        }
    }
    None
}

/// The reduction `k = roundeven(x·128·log₂10)`, as an integer. On the
/// domain that reaches it, |x| < 324, so |k| ≤ 137728 < 2¹⁸: `C1`'s 33
/// significant bits times k stay exact, and every figure that scales with
/// |k| is stated for that bound.
#[inline]
const fn reduce_k10(x: f64) -> i64 {
    roundeven(x * t::INV_L10_128) as i64
}

/// The reduced argument r = x − k·(log₁₀2/128) as a double-double.
///
/// k·`C1` is exact (`C1` has 20 low zero bits and |k| < 2¹⁸), and x − k·`C1`
/// is exact by Sterbenz's lemma: x = k·C + δ with |δ| ≤ C·(1/2 + 2⁻³⁴·⁹), so
/// for k ≠ 0, x/(k·`C1`) lies in [1 − 1/(2|k|) − 2⁻³³, 1 + 1/(2|k|) + 2⁻³³]
/// ⊆ [1/2, 2] (for k = 0 both terms are x and 0). k·`C2` goes through
/// `two_product` (|k| ≤ 2¹⁸, `C2` near 2⁻⁴²; a nonzero product is at least
/// 2⁻⁶⁰, far above 2⁻⁹⁶⁹), and the two-sum captures the subtraction's error
/// exactly. What remains inexact: k·`C3` (at most 2⁻⁷⁶·⁷) rounds by below
/// 2⁻¹²⁹; the low part's own additions, on values below 2⁻²³, round by
/// below 2⁻¹¹⁴ in all; and the three-word split of C is short by under
/// 2⁻¹⁵⁰, times |k| ≤ 137728: under 2⁻¹³²·⁹. The reduction's total error is
/// below 2⁻¹⁰⁷·⁵; in practice nothing above 2⁻¹¹⁴ contributes except the
/// k·`C3` rounding, and stated with slack.
#[inline]
const fn reduced_arg10(x: f64, kf: f64) -> Dd {
    let (s1, e1) = two_sum(x, -(kf * t::C1)); // k*C1 exact, two_sum exact
    let (p2, p2_err) = two_product(kf, t::C2); // k*C2 = p2 + p2_err exactly
    let (s2, e2) = two_sum(s1, -p2);
    let lo = ((e1 + e2) - p2_err) - kf * t::C3;
    // from_sum, not from_pair: when x lies within a few ulps of a reduction
    // node k·C, s2 can fall below |lo|, and the unconditional
    // renormalization keeps the pair exact there too.
    Dd::from_sum(s2, lo)
}

/// The fast reduction and the reduced exponential: (j, m, eᵗ) with eᵗ as a
/// double-double, t = (x − k·C)·ln 10, within the mantissa terms of
/// `EXP10_FAST_TOTAL` other than the table's. Split from [`exp10_fast`] so
/// `exp10m1` shares it; m may be 1024 at the overflow edge, which every
/// caller checks.
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "x, k, j, m, r, t: the reduction's published notation"
)]
pub(in crate::transcendental) const fn exp10_reduced_dd(x: f64) -> (usize, i32, Dd) {
    let k = reduce_k10(x);
    let kf = k as f64;
    let j = (k & 127) as usize;
    let m = ((k - j as i64) / 128) as i32;
    let r = reduced_arg10(x, kf);
    // t = r·ln 10, a double-double times the double-double constant.
    let t10 = r.mul(Dd {
        hi: t::LN10_HI,
        lo: t::LN10_LO,
    });
    (j, m, exp_reduced_series(t10))
}

/// The fast path: `Some` when the rounding test decides, else `None`.
#[inline]
const fn exp10_fast(x: f64) -> Option<f64> {
    let (j, m, et) = exp10_reduced_dd(x);
    if m >= 1024 {
        return None; // the overflow edge: let the accurate path round it
    }
    // Mantissa 2^(j/128)·eᵗ in (0.996, 2). As in exp, the Ziv test runs on
    // the mantissa, where the error term stays normal; the result is then
    // scaled by 2^m, exact for the normal results the fast path handles
    // (the module doc proves m ≥ −1022 and dm·2^m normal for x > X_SUB).
    let (th, tl) = te::EXP2_J_DD[j];
    let mant = Dd { hi: th, lo: tl }.mul(et);
    match round_dd(mant, EXP10_FAST_REL) {
        Some(dm) => Some(dm * pow2(m)),
        None => None,
    }
}

/// 10ˣ evaluated in the 192-bit number, before the final rounding: the same
/// reduction with C at two 192-bit words, t = r·ln 10 at 192 bits, and
/// `exp`'s degree-16 series and table.
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "x, k, j, m, r, t: the reduction's published notation"
)]
pub(in crate::transcendental) const fn exp10_wide(x: f64) -> Wide {
    let k = reduce_k10(x);
    let j = (k & 127) as usize;
    let m = ((k - j as i64) / 128) as i32;
    let kabs = k.unsigned_abs();
    let hi = t::C_WIDE_HI.mul_u64(kabs);
    let lo = t::C_WIDE_LO.mul_u64(kabs);
    let (hi, lo) = if k < 0 {
        (hi.neg(), lo.neg())
    } else {
        (hi, lo)
    };
    let r = Wide::from_f64(x).sub(hi).sub(lo);
    let t10 = r.mul(t::LN10_WIDE);
    let mut mant = te::EXP2_J_WIDE[j].mul(exp_series_wide(t10));
    mant.exp += m;
    mant
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
mod tests {
    use super::super::exp10_tables as t;
    use super::{exp10, exp10_exact, exp10_fast, exp10_wide, reduce_k10, reduced_arg10};

    /// The accurate path alone against the generated 192-bit references
    /// (mpmath at the generator's precision, rounded to 192 bits): within
    /// 2⁻¹⁷⁰ relative, which only holds if the reduction, the series, and
    /// the table all carry their stated precision.
    #[test]
    fn exp10_accurate_path_meets_the_references() {
        for (xb, want) in t::EXP10_REFERENCE {
            let got = exp10_wide(f64::from_bits(xb));
            let d = got.sub(want);
            assert!(
                d.is_zero() || d.exp - want.exp <= -170,
                "exp10_wide({xb:#018X}) is 2^{} relative from its reference",
                d.exp - want.exp
            );
        }
    }

    /// The reduction at the extremes of k: both overflow and zero edges.
    /// r stays within the half step C·(1/2 + 2⁻³⁴), k·C1 is exact, and the
    /// reduced t = r·ln 10 stays under `T_RADIUS`.
    #[test]
    fn exp10_reduction_holds_at_the_extremes_of_k() {
        // log10(2)/128 rounded up a little, for the test's bound only.
        let c = f64::from_bits(0x3FD3_4413_509F_79FF) / 128.0;
        for x in [
            f64::from_bits(t::X_OVF.to_bits()),
            t::X_MINSUB,
            f64::from_bits(t::X_SUB.to_bits() + 1),
            308.0,
            -323.5,
            1.0e-10,
            -1.0e-10,
            22.999_999_999,
        ] {
            let k = reduce_k10(x);
            assert!(k.unsigned_abs() < (1 << 18), "k out of range at {x}");
            let kf = k as f64;
            let kc1 = kf * t::C1;
            assert_eq!(
                ((x - kc1) + kc1).to_bits(),
                x.to_bits(),
                "x − k·C1 must be exact (Sterbenz) at {x}"
            );
            let r = reduced_arg10(x, kf);
            let rr = r.hi + r.lo;
            assert!(
                rr.abs() <= c * 0.500_000_1,
                "|r| = {rr:e} beyond the half step at {x}"
            );
            assert!(
                (rr * core::f64::consts::LN_10).abs() <= t::T_RADIUS,
                "|t| beyond T_RADIUS at {x}"
            );
        }
    }

    /// Every exact interception is taken, probed directly: `exp10_exact`
    /// answers for each integer in [0, 23] (the tie's even neighbor at
    /// 23), declines each one's neighbors, and the public function
    /// returns the intercepted value. One ulp to either side goes through
    /// the general path and brackets the table value.
    #[test]
    #[allow(clippy::cast_precision_loss, reason = "n ≤ 23 converts exactly")]
    fn exp10_exact_interceptions_are_taken() {
        for (n, want) in t::TEN_POW.iter().enumerate() {
            let x = n as f64;
            assert_eq!(exp10(x).to_bits(), want.to_bits(), "10^{n}");
            if n > 0 {
                // n = 0 is the ±0 special value, not an interception.
                let taken = exp10_exact(x.to_bits(), x).expect("intercepted");
                assert_eq!(taken.to_bits(), want.to_bits(), "exp10_exact at {n}");
                let up = f64::from_bits(x.to_bits() + 1);
                let down = f64::from_bits(x.to_bits() - 1);
                assert!(exp10_exact(up.to_bits(), up).is_none(), "above {n}");
                assert!(exp10_exact(down.to_bits(), down).is_none(), "below {n}");
                assert!(exp10(down) < *want, "10^(just below {n}) < 10^{n}");
                assert!(exp10(up) > *want, "10^(just above {n}) > 10^{n}");
            }
        }
        let tie = exp10_exact(23.0_f64.to_bits(), 23.0).expect("the tie is intercepted");
        assert_eq!(tie.to_bits(), t::EXP10_TIE_23.to_bits(), "the tie at 23");
        assert_eq!(exp10(23.0).to_bits(), t::EXP10_TIE_23.to_bits());
        assert!(exp10(f64::from_bits(23.0_f64.to_bits() - 1)) < t::EXP10_TIE_23);
        assert!(exp10(f64::from_bits(23.0_f64.to_bits() + 1)) > t::EXP10_TIE_23);
    }

    /// The fast path against the accurate path wherever it accepts, on a
    /// seeded sample of the whole fast-path domain, and the measured
    /// decline fraction stays small (the assert is a loose ceiling that
    /// catches a fast path that has stopped accepting; the per-band
    /// fractions are recorded in the step's installation document).
    #[test]
    fn exp10_fast_path_agrees_with_the_accurate_path() {
        let mut state = 0x5EED_0000_0000_0010_u64;
        let mut next = move || {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            state.wrapping_mul(0x2545_F491_4F6C_DD1D)
        };
        let mut declined = 0_u32;
        let total = 65_536_u32;
        for _ in 0..total {
            #[allow(
                clippy::cast_precision_loss,
                reason = "53 explicit bits survive the shift"
            )]
            let u = (next() >> 11) as f64 * f64::from_bits((1023_u64 - 53) << 52);
            let x = -307.65 + (308.25 + 307.65) * u;
            match exp10_fast(x) {
                Some(d) => {
                    assert_eq!(
                        d.to_bits(),
                        exp10_wide(x).to_f64().to_bits(),
                        "fast and accurate disagree at {x:e}"
                    );
                }
                None => declined += 1,
            }
        }
        assert!(
            declined * 16 < total,
            "the fast path declined {declined} of {total}"
        );
    }
}
