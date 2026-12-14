// src/transcendental/exponential/exp.rs

//! The exponential `exp(x) = eˣ`, correctly rounded over the whole domain.
//!
//! # Method (Ziv's two steps)
//!
//! Reduce x = (k/128)·ln 2 + r with k = roundeven(x·128/ln 2), so
//! |r| ≤ (ln 2)/256 ≈ 0.00271, and eˣ = 2ᵐ·2^(j/128)·eʳ with j = k mod 128
//! and m = (k − j)/128. The fast path evaluates eʳ by its Taylor series to
//! degree 6 in double-double (truncation below the machine-checked
//! `exp_fast` claim, 3·2⁻⁷³ on the reduced range (`EXP_FAST_POLY_BOUND`);
//! the checker's proven figure is 2⁻⁷¹·⁹⁸; the term r³·tail, below 2⁻²⁸,
//! in plain doubles), multiplies by the table entry
//! 2^(j/128), scales by 2ᵐ (exact for a normal result), and applies Ziv's
//! rounding test with a rigorous relative bound. If the test is
//! inconclusive the accurate path re-evaluates the whole reduction and the
//! series to degree 16 in the 192-bit number ([`Wide`]), within 2⁻¹⁶⁷
//! relative (the series truncation's machine-checked `exp_accurate` claim
//! is 2⁻¹⁹², `EXP_ACCURATE_POLY_BOUND`), and rounds once. Both bounds are
//! sums of named terms in the "Error budgets" section below, each checked
//! at compile time against its stated total.
//!
//! # Correct rounding
//!
//! The fast path's bound is rigorous and its test is exact, so an accepted
//! result is correctly rounded. The accurate path is within 2⁻¹⁶⁷; on every
//! domain of the completeness table the worst case has at most 104 identical
//! bits after the rounding bit (Lefèvre–Muller 2003, Properties 1 and 2 with
//! the CORE-MATH subnormal-band data in `exp.wc`, commit `fd1314b1`), so the
//! true value is more than 2⁻¹⁵⁹ relative from every rounding boundary and the
//! single rounding is correct. What the table leaves out is closed by an
//! analytic argument here, plus a direct oracle check of the 32 doubles on
//! each side of every threshold (the curated seam tests):
//!
//! - **|x| < 2⁻⁵⁴ rounds to 1.** For 0 < x < 2⁻⁵⁴:
//!   1 + x < eˣ < 1 + x + x², so eˣ < 1 + 2⁻⁵⁴ + 2⁻¹⁰⁸ < 1 + 2⁻⁵³, the
//!   midpoint to the next double above 1. For −2⁻⁵⁴ < x < 0:
//!   eˣ > 1 + x > 1 − 2⁻⁵⁴, the midpoint to the next double below 1 (the
//!   gap below 1 is half the gap above). Both bounds are strict and eˣ is
//!   irrational at every nonzero double, so there is no tie and eˣ rounds
//!   to 1. The thresholds ±2⁻⁵⁴ themselves run through the full path.
//! - **Overflow.** eˣ is increasing, and `X_OVF` is the largest double
//!   whose exponential stays below 2¹⁰²⁴·(1 − 2⁻⁵⁴), the round-to-nearest
//!   overflow boundary (IEEE 754-2019 §4.3.1); the generator computed it
//!   and the seam test confirms it: exp(`X_OVF`) is the largest finite
//!   result, `0x7FEF_FFFF_FFFF_FF2A`, and one ulp higher gives +∞.
//! - **Underflow to +0.** For x < `X_UNF`, eˣ < 2⁻¹⁰⁷⁵, half the smallest
//!   subnormal, which rounds to +0; `X_UNF` itself also rounds to +0 and
//!   runs through the accurate path, whose `round_parts` rounds at
//!   subnormal precision (one ulp higher gives 2⁻¹⁰⁷⁴).
//! - **The normal/subnormal seam.** `X_SUB` is the smallest double whose
//!   exponential is normal (exp(`X_SUB`) = `0x0010_0000_0000_007C`). The
//!   fast path requires x > `X_SUB` strictly, so every fast-path result is
//!   normal and Ziv's test's normal-result assumption holds; everything at
//!   or below `X_SUB` takes the accurate path. However `exp.wc`'s
//!   "subnormal range" is read, the seam doubles are checked directly, so
//!   coverage does not rest on that wording.
//!
//! # Special values
//!
//! `exp(NaN)` is the canonical NaN; `exp(±0) = 1`; `exp(+∞) = +∞`,
//! `exp(−∞) = +0`; above `X_OVF`, `+∞`; below `X_UNF`, `+0`;
//! for `|x| < 2⁻⁵⁴`, exactly 1 (1 + x < eˣ < 1 + x + x², and the result is
//! within half an ulp of 1).

#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss,
    clippy::cast_possible_wrap,
    reason = "every cast is in the reduction's integer bookkeeping: every \
              caller keeps |x| < 746, so |k| ≤ 137600 < 2^18 (the reduction's \
              precondition, at `reduce_k`) and k fits every width exactly, \
              j = k & 127 is in 0..128, m = (k − j)/128 is in −1075..=1025, \
              and k + 1023 in pow2 is in 1..=2046; each bound is in the rustdoc"
)]

use super::exp_tables as t;
use crate::arith::dd::Dd;
use crate::arith::wide::Wide;
use crate::arith::ziv::round_dd;
use crate::primitives::round::roundeven;

/// 2ᵏ as a double, for −1022 ≤ k ≤ 1023 (the normal range the fast path
/// scales within). Exact: a power of two is a single significand bit.
#[inline]
pub(in crate::transcendental) const fn pow2(k: i32) -> f64 {
    f64::from_bits(((k + 1023) as u64) << 52)
}

// ===========================================================================
// Error budgets
// ===========================================================================
//
// Each budget is a sum of named terms, every one a rigorous bound derived in
// its doc comment. The polynomial terms come from the machine-checked claims
// in `exp_tables.rs` (each proven by a bound checker in exact rational
// arithmetic), so the figure the code relies on is the figure that was
// proven. Each stated total is checked at compile time against the sum
// of its terms, scaled by `SUM_SLACK` to cover the rounding of the
// compile-time additions themselves.

/// 2⁻ᵏ as a double, for 1 ≤ k ≤ 1022. Exact: one significand bit.
pub(in crate::transcendental) const fn neg_pow2(k: u64) -> f64 {
    f64::from_bits((1023 - k) << 52)
}

/// Covers the rounding of the compile-time budget sums: each is a handful of
/// positive terms, every addition rounding by at most 2⁻⁵³ relative, so a
/// total that covers its sum scaled by 1 + 2⁻⁴⁰ covers the exact sum.
pub(in crate::transcendental) const SUM_SLACK: f64 = 1.0 + neg_pow2(40);

/// e^R for the reduced range R = 711/2¹⁸ ≈ 2⁻⁸·⁵ is 1.00272… ≤ 1 + 2⁻⁸, so
/// an absolute error on eʳ over |r| ≤ R is at most (1 + 2⁻⁸) times as large
/// relative to eʳ ≥ e^(−R).
const ABS_TO_REL: f64 = 1.0 + neg_pow2(8);

/// The truncation of the degree-6 polynomial, relative: its absolute claim
/// over the reduced range times `ABS_TO_REL`.
pub(in crate::transcendental) const EXP_FAST_POLY_REL: f64 = t::EXP_FAST_POLY_BOUND * ABS_TO_REL;

/// The tail 1/6 + r/24 + r²/120 + r³/720, evaluated in doubles from r's
/// high part. Four roundings of values below 0.17 give an absolute error
/// below 4·2⁻⁵³·0.17 < 2⁻⁵³·⁵; dropping r's low part moves the tail by
/// at most 0.05·2⁻⁶¹·⁵ (its derivative times the low part, at most 2⁻⁵³|r|). The tail
/// multiplies r³, at most 2⁻²⁵·⁶, so the term is off by under 2⁻⁷⁹·¹
/// absolute, under 2⁻⁷⁸ relative to eʳ. (The coefficients' own roundings
/// are inside the polynomial's claim, which is stated for the double
/// coefficients.)
const EXP_FAST_TAIL: f64 = neg_pow2(78);

/// The term r³·tail formed in doubles (see [`exp_reduced_series`]): rₕ²'s
/// head is r² within (1 + 8u²)·u relative (its low word is at most u of
/// it, and the double-double square errs by 7u²), rₕ is r within u(1 + u),
/// and the two products round once each, so the term is off by at most
/// 4.01u of itself. |r| ≤ R = 711/2¹⁸ gives |r³| ≤ 2⁻²⁵·⁵⁸, and the tail is
/// below 0.1672, so the term is below 2⁻²⁸·¹⁶ and its error below 2⁻⁷⁹·¹⁵
/// absolute, under 2⁻⁷⁹ relative to eʳ ≥ e^(−R). Exported: `exp2` and
/// `exp10` evaluate the same series on the same interval.
pub(in crate::transcendental) const EXP_FAST_CUBE: f64 = neg_pow2(79);

/// The double-double operations. In the series, two additions each err by
/// at most 4u²·(|a| + |b|) ≤ 4u²·(1 + 2⁻⁸) and the addition of the double
/// r³·tail by at most 2u²·(1 + 2⁻⁸), against a result of at least
/// 1 − 2⁻⁸; the product forming r² errs by at most 7u² of a term below
/// 2⁻¹⁷ of the result; the table product errs by 7u². With u = 2⁻⁵³ the
/// total is under 18u², stated as the 20u² < 2⁻¹⁰¹·⁶ the earlier form
/// needed, which `exp2` and `exp10` restate.
const EXP_FAST_DD: f64 = neg_pow2(101);

/// The table entry 2^(j/128) as a double-double: hi is the nearest double
/// and lo the nearest double to the rest, so the pair is within 2⁻¹⁰⁶
/// relative (bounded here by 2⁻¹⁰⁴).
pub(in crate::transcendental) const EXP_FAST_TABLE: f64 = neg_pow2(104);

/// The reduction's absolute error on r, below 2⁻¹¹⁰ (`reduced_arg`'s
/// rustdoc), moves eʳ by a factor e^δ with |δ| < 2⁻¹¹⁰: under 2⁻¹⁰⁹
/// relative.
pub(in crate::transcendental) const EXP_FAST_REDUCTION: f64 = neg_pow2(109);

/// The fast path's mantissa 2^(j/128)·eʳ, relative error: the sum of its
/// terms. `expm1`'s reduced branch amplifies this figure, not the stated
/// `EXP_FAST_REL`, so it is exported.
pub(in crate::transcendental) const EXP_FAST_TOTAL: f64 = EXP_FAST_POLY_REL
    + EXP_FAST_TAIL
    + EXP_FAST_CUBE
    + EXP_FAST_DD
    + EXP_FAST_TABLE
    + EXP_FAST_REDUCTION;

/// The fast path's stated relative bound, the ε the rounding test uses.
/// Scaling by 2ᵐ is exact for the normal results the fast path handles, so
/// the mantissa's bound is the result's.
const EXP_FAST_REL: f64 = neg_pow2(62);
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const EXP_FAST_BUDGET_HOLDS: () = assert!(EXP_FAST_TOTAL * SUM_SLACK <= EXP_FAST_REL);

/// Every accurate path in this tier evaluates within 2⁻¹⁶⁷ relative.
pub(in crate::transcendental) const ACCURATE_TARGET: f64 = neg_pow2(167);
/// The target suffices for every completeness domain: the largest run of
/// identical bits after the rounding bit is 104 (`exp`, 2⁻⁵⁴ ≤ |x| < 2⁻³⁰),
/// which needs the value within 2^−(54 + 104 + 1).
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const ACCURATE_TARGET_COVERS_THE_DATA: () = assert!(ACCURATE_TARGET <= neg_pow2(54 + 104 + 1));

/// The degree-16 series' truncation, relative: its absolute claim over the
/// reduced range times `ABS_TO_REL`. The coefficients' 192-bit roundings are
/// inside the claim, which is stated for those exact coefficients.
const EXP_ACCURATE_POLY_REL: f64 = t::EXP_ACCURATE_POLY_BOUND * ABS_TO_REL;

/// The 192-bit reduction's absolute error on r. The product |k|·(ln 2/128)_hi
/// is truncated by at most 2⁻¹⁹¹ of itself, and it is at most |x| + R < 746,
/// so under 2⁻¹⁸¹·⁴⁵; the product with the low word (about 2⁻¹⁸² in all)
/// and the two subtractions (results near |r| + |lo| < 2⁻⁸) truncate by
/// under 2⁻¹⁹⁹; the hi + lo split of ln 2/128 is short by under 2⁻³⁹¹, which
/// k multiplies: under 2⁻³⁷³·⁹³ for |k| ≤ 137600, the largest any caller
/// reaches (`exp` itself at its underflow end, x ≈ −745.13), and under 2⁻³⁷³
/// on the whole precondition |k| < 2¹⁸ (see `reduce_k`). The
/// total is under 2⁻¹⁸¹·⁴, and eʳ moves by the factor e^δ, under 2⁻¹⁸¹
/// relative.
const EXP_ACCURATE_REDUCTION: f64 = neg_pow2(181);

/// Horner's rule over 16 steps: each multiplication truncates by at most
/// 2⁻¹⁹¹ of |acc·r| < 0.003 and each addition by 2⁻¹⁹¹ of |acc| < 1.003, and
/// an error made at any step is multiplied afterward by powers of r, all
/// below 1: under 16·1.006·2⁻¹⁹¹ < 2⁻¹⁸⁶·⁹⁹ absolute, under 2⁻¹⁸⁶ relative.
const EXP_ACCURATE_HORNER: f64 = neg_pow2(186);

/// The 192-bit table entry, rounded to nearest: within 2⁻¹⁹² relative
/// (bounded here by 2⁻¹⁹¹).
const EXP_ACCURATE_TABLE: f64 = neg_pow2(191);

/// The final product 2^(j/128)·eʳ, truncated by at most 2⁻¹⁹¹ of itself.
const EXP_ACCURATE_PRODUCT: f64 = neg_pow2(191);

/// The accurate path's relative error before its one rounding. `expm1`'s
/// accurate path amplifies this figure, so it is exported.
pub(in crate::transcendental) const EXP_ACCURATE_TOTAL: f64 = EXP_ACCURATE_POLY_REL
    + EXP_ACCURATE_REDUCTION
    + EXP_ACCURATE_HORNER
    + EXP_ACCURATE_TABLE
    + EXP_ACCURATE_PRODUCT;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const EXP_ACCURATE_BUDGET_HOLDS: () = assert!(EXP_ACCURATE_TOTAL * SUM_SLACK <= ACCURATE_TARGET);

/// The exponential.
#[must_use]
pub const fn exp(x: f64) -> f64 {
    let bits = x.to_bits();
    let abs = bits & 0x7FFF_FFFF_FFFF_FFFF;
    if abs > 0x7FF0_0000_0000_0000 {
        return f64::from_bits(0x7FF8_0000_0000_0000); // NaN -> canonical NaN
    }
    if abs == 0x7FF0_0000_0000_0000 {
        return if bits >> 63 == 1 { 0.0 } else { f64::INFINITY }; // -inf -> +0, +inf -> +inf
    }
    if abs < t::X_TINY_EXP.to_bits() {
        return 1.0; // |x| < 2^-54: e^x rounds to 1 (includes +-0)
    }
    if x > t::X_OVF {
        return f64::INFINITY;
    }
    if x < t::X_UNF {
        return 0.0;
    }
    // Results that may be subnormal (x at or below X_SUB ≈ −708.40) skip the
    // fast path: the accurate path rounds at subnormal precision, removing
    // any double rounding. Every other input tries the fast path first and
    // falls back to the accurate path when Ziv's test is inconclusive.
    if x > t::X_SUB
        && let Some(d) = exp_fast(x)
    {
        return d;
    }
    exp_accurate(x)
}

/// The reduction `k = roundeven(x·128/ln2)`, as an integer.
///
/// **Precondition, for every caller: |k| < 2¹⁸,** that is |x| below about
/// 1419. `reduced_arg`'s exactness (k·L1 exact, the product's range) and both
/// paths' reduction budgets assume it. The callers' largest |k|: `exp`
/// reaches 137600 at its underflow end (x ≈ −745.13, on the accurate path
/// for subnormal results) and 131072 at its overflow threshold; `expm1`
/// stays within 131072; `sinh` and `cosh` reach 131200 at their overflow
/// threshold, about 710.48. So 2¹⁷ is not a bound the kernel may assume.
/// The figures that scale with |k| are stated for |k| ≤ 137600 and for the
/// whole precondition: the 192-bit split error is under 2⁻³⁷³·⁹³ and 2⁻³⁷³,
/// and the fast three-word split's under 2⁻¹³²·⁹³ and 2⁻¹³².
#[inline]
pub(in crate::transcendental) const fn reduce_k(x: f64) -> i64 {
    roundeven(x * t::INV_LN2_128) as i64
}

/// The fast path: `Some` when the rounding test decides, else `None`.
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "x, k, j, m, r: the reduction's published notation"
)]
const fn exp_fast(x: f64) -> Option<f64> {
    let k = reduce_k(x);
    let kf = k as f64;
    let j = (k & 127) as usize;
    let m = ((k - j as i64) / 128) as i32;
    if m >= 1024 {
        return None; // the overflow edge: let the accurate path round it
    }
    // r = x - k*(ln2/128), built as a double-double (see `reduced_arg`:
    // the reduction's error is below 2^-110).
    let r = reduced_arg(x, kf);
    // e^r = 1 + r + r^2/2 + r^3*(1/6 + r/24 + r^2/120 + r^3/720).
    let er = exp_reduced_series(r);
    // Mantissa 2^(j/128) * e^r, in [1, 2). The Ziv test runs on the
    // mantissa, where its magnitude is about 1 so the error term stays
    // normal; the result is then scaled by 2^m, which is exact for a normal
    // result (testing the scaled value directly would underflow the error
    // term to a subnormal and wrongly accept near the subnormal boundary).
    let (th, tl) = t::EXP2_J_DD[j];
    let mant = Dd { hi: th, lo: tl }.mul(er);
    match round_dd(mant, EXP_FAST_REL) {
        Some(dm) => Some(dm * pow2(m)),
        None => None,
    }
}

/// The reduced argument r = x − k·(ln2/128) as a double-double.
///
/// k·L1 is exact (L1 has 20 low zero bits and |k| < 2¹⁸), and x − k·L1
/// is exact by Sterbenz's lemma (k·L1 is within a factor of 2 of x, or
/// both are 0 when k = 0), so e1 = 0 in practice and costs nothing to keep.
/// k·L2 (|L2| ≈ 2⁻⁴¹, so up to about 2⁻²³) goes through `two_product`:
/// a plain product would round by up to 2⁻⁷⁶ absolute, which the budget
/// cannot afford to call negligible. Its operands satisfy the product's
/// range precondition (|k| ≤ 2¹⁸, L2 near 2⁻⁴¹; a nonzero product is
/// at least 2⁻⁴¹, far above 2⁻⁹⁶⁹). The two-sum then captures the
/// subtraction's error exactly. k·L3 (at most about 2⁻⁸⁰) rounds by below
/// 2⁻¹³³, the low part's own additions by below 2⁻¹¹⁴, and the
/// three-word split of ln 2/128 is short by under 2⁻¹⁵⁰, or under 2⁻¹³²·⁹³
/// after multiplying by |k| ≤ 137600 (2⁻¹³² on the whole precondition
/// |k| < 2¹⁸, see `reduce_k`): the reduction's total error is below 2⁻¹¹⁰.
#[inline]
pub(in crate::transcendental) const fn reduced_arg(x: f64, kf: f64) -> Dd {
    use crate::arith::eft::{two_product, two_sum};
    let (s1, e1) = two_sum(x, -(kf * t::L1)); // k*L1 exact, two_sum exact
    let (p2, p2_err) = two_product(kf, t::L2); // k*L2 = p2 + p2_err exactly
    let (s2, e2) = two_sum(s1, -p2);
    let lo = ((e1 + e2) - p2_err) - kf * t::L3;
    // from_sum, not from_pair: when x lies within a few ulps of a reduction
    // node k·(ln 2)/128, s2 can fall below |lo|, and the unconditional
    // renormalization keeps the pair exact there too.
    Dd::from_sum(s2, lo)
}

/// e^r for the reduced |r| ≤ (ln2)/256, as a double-double.
///
/// 1 + r + r²/2 is formed in double-double; the remaining term r³·tail is
/// below 2⁻²⁸·¹ in magnitude, so it is formed in plain doubles from the
/// heads, rₕ²'s head times rₕ times the tail, and added as one double
/// (`EXP_FAST_CUBE` bounds what that costs). The two-product behind r² is
/// still needed: r²/2 is near 2⁻¹⁸ and a rounded square would err by up to
/// 2⁻⁷¹ absolute.
#[inline]
pub(in crate::transcendental) const fn exp_reduced_series(r: Dd) -> Dd {
    let rh = r.hi;
    // Degree-3..6 tail in f64 (|r| small, so this is far below the dd head).
    let tail = t::EXP_FAST[0] + rh * (t::EXP_FAST[1] + rh * (t::EXP_FAST[2] + rh * t::EXP_FAST[3]));
    let r2 = r.mul(r); // r^2 in dd
    let half_r2 = r2.scale(0.5); // exact
    let r3_tail = (r2.hi * rh) * tail; // r^3 * tail in doubles (EXP_FAST_CUBE)
    // 1 + r + r^2/2 + r^3*tail
    Dd::from_f64(1.0).add(r).add(half_r2).add_f64(r3_tail)
}

/// The accurate path: the reduction and the series to degree 16 in the
/// 192-bit number, then one rounding.
#[inline]
const fn exp_accurate(x: f64) -> f64 {
    exp_wide(x).to_f64()
}

/// eˣ evaluated in the 192-bit number, before the final rounding. Shared
/// with `expm1`'s accurate path, which subtracts 1 here rather than after
/// rounding.
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "x, k, j, m, r: the reduction's published notation"
)]
pub(in crate::transcendental) const fn exp_wide(x: f64) -> Wide {
    let k = reduce_k(x);
    let j = (k & 127) as usize;
    let m = ((k - j as i64) / 128) as i32;
    // r = x − k·(ln2/128), with ln2/128 carried as hi + lo (~384 bits) so
    // that the reduction constant's error times |k| stays below 2^-170
    // relative to the result. Each k·term is a Wide (its own
    // truncation below 2^-191 relative); subtracting hi then lo refines r.
    let kabs = k.unsigned_abs();
    let hi = t::LN2_128_HI.mul_u64(kabs);
    let lo = t::LN2_128_LO.mul_u64(kabs);
    let (hi, lo) = if k < 0 {
        (hi.neg(), lo.neg())
    } else {
        (hi, lo)
    };
    let r = Wide::from_f64(x).sub(hi).sub(lo);
    let mut mant = t::EXP2_J_WIDE[j].mul(exp_series_wide(r));
    mant.exp += m;
    mant
}

/// Σ rⁱ/i! for i = 0..=16 by Horner's rule in the 192-bit number:
/// `exp`'s accurate series, within the machine-checked `exp_accurate`
/// claim on |r| ≤ 711/2¹⁸. Extracted from [`exp_wide`] without changing
/// an operation or its order, so `exp` and everything built on it return
/// the same bits; `exp10`'s accurate path evaluates the same series on its
/// own reduced argument, which its rustdoc proves lands in the same
/// interval.
#[inline]
pub(in crate::transcendental) const fn exp_series_wide(r: Wide) -> Wide {
    // Horner for sum_{i=0}^{16} r^i / i!.
    let mut acc = t::INV_FACT[16];
    let mut i = 16;
    while i > 0 {
        i -= 1;
        acc = acc.mul(r).add(t::INV_FACT[i]);
    }
    acc
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
mod tests {
    use super::{exp_fast, exp_wide};

    /// The accurate series meets its truncation budget: the identity
    /// e^(2x) = (e^x)², at arguments where both sides reduce with k = 0
    /// (|2x| < (ln 2)/256), holds to 2⁻¹⁷⁸ relative. A truncation error T
    /// does not cancel here the way it does in e^x·e^(−x): T(2r) is about
    /// 2^(d+1)·T(r), so a degree d below 16 leaves a mismatch near
    /// 2⁻¹⁶⁹ (degree 14) or worse, while degree 16 truncates below 2⁻¹⁹⁴
    /// and the 192-bit operations add well under 2⁻¹⁸⁵.
    #[test]
    fn exp_accurate_series_meets_its_truncation_budget() {
        for x in [1.3e-3_f64, -1.3e-3, 1.0e-3, -0.7e-3] {
            let a = exp_wide(2.0 * x); // 2x is exact
            let e = exp_wide(x);
            let b = e.mul(e);
            let d = a.sub(b);
            assert!(
                d.is_zero() || d.exp - a.exp <= -178,
                "exp_wide({x:e}): e^(2x) and (e^x)^2 differ by 2^{} relative",
                d.exp - a.exp
            );
        }
    }

    /// The 192-bit reduction constant carries all of its bits: the same
    /// identity e^(2x) = (eˣ)², at |x| near 354, where 2x reduces with
    /// k₂ ≈ 2¹⁷ and the chosen x make k₂ = 2k₁ ± 1. A constant L' = ln 2/128 + δ
    /// makes the path compute eˣ·e^(−kδ), and the two sides then differ by
    /// the factor e^(−(k₂ − 2k₁)δ): an error of |δ| relative. Holding the
    /// constant to 128 bits leaves |δ| near 2⁻¹³⁵, far above the ceiling.
    /// Where k₂ = 2k₁ the errors cancel exactly, which is why these inputs
    /// are chosen with care and why the small-x check cannot see this. With
    /// the full constant each side is within the reduction's 2⁻¹⁸¹ budget
    /// term (`EXP_ACCURATE_REDUCTION`, |k·L| < 746 for both), so the
    /// mismatch stays under 2⁻¹⁷⁸.
    #[test]
    fn exp_accurate_reduction_constant_holds_at_large_arguments() {
        for x in [354.0_f64, 354.001, -354.0, -354.001] {
            let (k1, k2) = (super::reduce_k(x), super::reduce_k(2.0 * x));
            assert!(
                (k2 - 2 * k1).abs() == 1,
                "{x}: the input must give k2 = 2k1 ± 1 (k1 = {k1}, k2 = {k2})"
            );
            let a = exp_wide(2.0 * x); // 2x is exact
            let e = exp_wide(x);
            let b = e.mul(e);
            let d = a.sub(b);
            assert!(
                d.is_zero() || d.exp - a.exp <= -178,
                "exp_wide({x}): e^(2x) and (e^x)^2 differ by 2^{} relative",
                d.exp - a.exp
            );
        }
    }

    /// The published worst cases (Lefèvre–Muller 2003, Table 4, p. 14) and
    /// the hardest subnormal-result case from the published hard-to-round
    /// data, evaluated **through the accurate path alone**, so the 192-bit
    /// path is exercised even where the fast path would have answered.
    #[test]
    fn exp_accurate_path_alone_decides_the_worst_cases() {
        let cases: [(u64, u64); 8] = [
            (0xBE4E_D318_EFB6_27EA, 0x3FEF_FFFF_F84B_39C5), // run 59
            (0xBD14_0000_0000_0032, 0x3FEF_FFFF_FFFF_FF60), // run 84
            (0xBCC0_0000_0000_0001, 0x3FEF_FFFF_FFFF_FFFC), // run 100
            (0x3CAF_FFFF_FFFF_FFFF, 0x3FF0_0000_0000_0001), // run 104
            (0x3D1F_FFFF_FFFF_FF80, 0x3FF0_0000_0000_0080), // run 83
            (0x3D21_FFFF_FFFF_FFAF, 0x3FF0_0000_0000_0090), // run 83
            (0x4018_3D4B_CDEB_B3F4, 0x407A_C50B_409C_8AEE), // run 57
            (0xC086_CE13_3F9C_FF09, 0x0000_0000_0024_3EE1), // run 48, subnormal result
        ];
        for (x, want) in cases {
            let got = exp_wide(f64::from_bits(x)).to_f64().to_bits();
            assert_eq!(got, want, "accurate path at {x:#018X}");
        }
    }

    /// How often the fast path declines on a seeded uniform sample of the
    /// moderate band. The sample is fixed, so the fraction is a measured
    /// constant of the build: here 190 of 65,536 (0.29%), in line with the
    /// odds the bound implies for a uniformly placed result, an interval of
    /// width 2·2⁻⁶² straddling a breakpoint spaced 2⁻⁵³ apart, about
    /// 2⁻⁸. The assert is a loose ceiling that catches a fast path that has
    /// stopped accepting (then the fraction becomes 1); the measured per-band
    /// fractions are recorded in the step's installation document.
    #[test]
    fn exp_fast_path_fraction_stays_small() {
        let mut state = 0x5EED_0000_0000_0001_u64;
        let mut next = move || {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            state.wrapping_mul(0x2545_F491_4F6C_DD1D)
        };
        let mut declined = 0_u32;
        let total = 65_536_u32;
        for _ in 0..total {
            // Uniform in the moderate band [-708.39, 709.78].
            #[allow(
                clippy::cast_precision_loss,
                reason = "53 explicit bits survive the shift"
            )]
            let u = (next() >> 11) as f64 * f64::from_bits((1023_u64 - 53) << 52);
            let x = -708.39 + (709.78 + 708.39) * u;
            if exp_fast(x).is_none() {
                declined += 1;
            }
        }
        assert!(
            declined * 16 < total,
            "the fast path declined {declined} of {total}"
        );
    }
}
