// src/transcendental/circular/atan.rs

//! The arctangent, correctly rounded over the whole double range.
//!
//! # Method (Ziv's two steps)
//!
//! The definition is IEEE 754-2019 Table 9.1 (continued), p. 60; the
//! result lies in [−π/2, π/2]. atan is odd, so it is computed from |x| and
//! the sign is applied at the end, exactly.
//!
//! **Reduction.** A table of 65 points cⱼ = j/64 and the addition formula
//! atan x = atan c + atan((x − c)/(1 + x·c)), with its reciprocal form for
//! x > 1, atan x = atan(1/c) − atan((1 − c·x)/(x + c)). For a = |x|:
//!
//! | Branch | Index | u | Value |
//! |---|---|---|---|
//! | a < 1/128 | j = 0 | a | atan u |
//! | 1/128 ≤ a ≤ 1 | j = roundeven(64·a) | (a − cⱼ)/(1 + a·cⱼ) | Aⱼ + atan u |
//! | a > 1, j ≥ 1 | j = roundeven(64·fl(1/a)) | (1 − cⱼ·a)/(a + cⱼ) | Bⱼ − atan u |
//! | a > 1, j = 0 | (a above about 128) | 1/a | π/2 − atan u |
//!
//! with Aⱼ = atan cⱼ and Bⱼ = π/2 − atan cⱼ = atan(1/cⱼ) (B₀ = π/2), both
//! generated, so π/2 − Aⱼ is never formed at run time. (At a = 1/128,
//! roundeven(1/2) = 0 and u = a = 2⁻⁷.) The index is an exact roundeven of
//! an exactly scaled double, and the rounded reciprocal only picks j; it
//! never enters the value. Both paths use the same j and the same operands:
//!
//! - **a ≤ 1, j ≥ 1.** The numerator a − cⱼ is exact (Sterbenz: |a − cⱼ| ≤
//!   1/128 and cⱼ ≥ 1/64 give cⱼ/2 ≤ a ≤ 2cⱼ). The denominator 1 + a·cⱼ is
//!   formed as `two_product` p + e = a·cⱼ, `two_sum` s + t = 1 + p, and the
//!   low part t + e, which is exact: 1 + a·cⱼ is a multiple of ulp(a)/64 ≥
//!   2⁻⁶⁶ (cⱼ has at most six fraction bits and a ≥ 2⁻⁷), so the remainder
//!   1 + a·cⱼ − s, at most ulp(s)/2 + ulp(p)/2 ≤ 2⁻⁵² in magnitude, has at
//!   most 14 significant bits and is a double. The pair is renormalized by
//!   the fast two-sum (exact, |t + e| ≤ |s|).
//! - **a > 1, j ≥ 1.** With r = fl(1/a), |cⱼ − 1/a| ≤ 2⁻⁷ + 2⁻⁵³. The
//!   product cⱼ·a = p + e exactly (`two_product`); 1 − p is exact by
//!   Sterbenz because p ∈ [1/2, 2]: for a ≤ 64, |cⱼ·a − 1| ≤ a·(2⁻⁷ + 2⁻⁵³)
//!   < 1/2 + 2⁻⁴⁶ keeps the exact product in [1/2, 3/2] and p, its rounding,
//!   in [1/2, 3/2] too; for a > 64, j = 1 exactly when r > 2⁻⁷ (a < 128 up to
//!   rounding), and then cⱼ·a = a/64 ∈ (1, 2] is exact. The numerator pair is
//!   `two_sum`(1 − p, −e), exact; the denominator pair `two_sum`(a, cⱼ),
//!   exact.
//! - **A zero numerator** (a = cⱼ, or a·cⱼ = 1 exactly) gives u = 0.
//!
//! **|u| ≤ `R_U` = 2⁻⁷ + 2⁻²⁰ on every branch.** For a ≤ 1, |a − cⱼ| ≤ 1/128
//! and the denominator is at least 1. For a > 1 and j ≥ 1, u =
//! (1/a − cⱼ)/(1 + cⱼ/a), so |u| ≤ |1/a − cⱼ| ≤ 2⁻⁷ + 2⁻⁵³. For a > 1 and
//! j = 0, r ≤ 2⁻⁷, so 1/a ≤ 2⁻⁷·(1 + 2⁻⁵³). A self-check asserts the bound at
//! every row midpoint and every j = 0 start.
//!
//! **No cancellation in the combination.** For a ≤ 1 and j ≥ 1, Aⱼ ≥
//! atan(1/64) and |atan u| ≤ atan `R_U`, so |u|/|Aⱼ + atan u| ≤ 1 + 2⁻¹¹ and
//! (|Aⱼ| + |atan u|)/|Aⱼ + atan u| ≤ 3. For a > 1, Bⱼ ≥ π/4 and the result is
//! at least π/4 − `R_U`, so both ratios are smaller still. For j = 0 at a < 1
//! the result is atan u itself, at least |u|·(1 − `R_U`²/3).
//!
//! **Fast path.** u by the double-double division (16u² relative), then
//! atan u = uₕ + (uₗ − uₗ·z + uₕ·z·P(z)) with z = uₕ², P the degree-3
//! polynomial in z with coefficients −1/3, 1/5, −1/7, and 1/9 rounded to
//! doubles (atan to u⁹), and −uₗ·z the first-order correction for the low
//! word (atan′ u = 1/(1 + u²)). The result is combined with Aⱼ, Bⱼ, or π/2
//! as double-doubles and rounded by the exact rounding test with ε = 2⁻⁶³.
//!
//! **Accurate path.** The same operands formed in the 192-bit number
//! (exactly: each fits in 67 bits), u by the 192-bit division (2⁻¹⁸⁷),
//! atan u by the 192-bit series to u²⁷, combined with the 192-bit Aⱼ, Bⱼ,
//! or π/2, and rounded once.
//!
//! # Correct rounding
//!
//! An accepted fast result is correctly rounded: the bound is rigorous and
//! the test exact ([`round_dd`]). The accurate path is within 2⁻¹⁷⁰
//! relative.
//!
//! **Completeness over 2⁻²⁷ ≤ |x| < 2⁵².** A complete search of that range,
//! concluded 2026-11-28, found every input whose arctangent lies within
//! 2⁻⁴⁴ ulp of a double or a midpoint, so every other input in the range
//! has at most 43 identical bits after the rounding bit. Each binade below
//! 2 was searched in two pieces, split where the result's exponent changes,
//! so that each piece's results lie in one binade. Three methods covered
//! the range, each complete over its part:
//!
//! - **The lattice method of `BaCSeL` 4.0** (commit `e372414b`, options
//!   `-rnd_mode all -prec 128 -n 53 -nn 53 -m 44 -t 19 -d 2 -alpha 2`),
//!   over 2⁻¹⁵ ≤ |x| < 2⁵² and the upper piece of each binade
//!   from 2⁻²¹ to 2⁻¹⁵.
//! - **An exhaustive check** of the lower piece of each binade from 2⁻²⁷
//!   to 2⁻¹⁵, every input evaluated at 200 bits (466,042 inputs in all).
//! - **A monotone-window search** of the upper piece of each binade from
//!   2⁻²⁷ to 2⁻²¹, where the lattice method stops. There x and atan x lie in
//!   one binade and share its ulp u, and h = 2(x − atan x)/u increases
//!   strictly with x. So the inputs near each half-ulp boundary form one run
//!   of consecutive doubles, found by binary search, and visiting every
//!   boundary that h crosses finds every case.
//!
//! The search's largest run is 72 (at 0x1.e000000000546p−21), which needs
//! 2^−(54 + 72 + 1), inside the target. Lefèvre and Muller (2003, Table 13
//! and p. 17) and the Handbook of Floating-Point Arithmetic (Muller et al.,
//! 2010, Table 12.16, p. 457) are second sources and agree. CORE-MATH's
//! `atan.wc` worst-case data file (commit `48b66d27`) supplies further
//! named test cases; it is not the completeness source. Every input
//! outside the searched range is closed by the analytic regimes:
//!
//! - **|x| < `X_TINY_ATAN`: atan x rounds to x.** For 0 < x < 1,
//!   x − x³/3 < atan x < x, so the result lies just below x. Away from a
//!   power of two it rounds to x while x³/3 (less x⁵/5) is below half an
//!   ulp: every double of a binade [2ᵏ, 2ᵏ⁺¹) with k ≤ −28 qualifies, since
//!   2^(3k+3)/3 < 2^(k−53) there, and within the binade of 2⁻²⁷ the
//!   difference x − atan x increases with x, so the predicate holds up to
//!   the generator's first failing double, 0x1.d12ed0af1a280p−27, refined at
//!   400 bits. Below a power of two 2ᵏ the spacing halves, so 2ᵏ needs
//!   x³/3 < 2^(k−54), that is 2^(2k) < 3·2⁻⁵⁴, which holds for every
//!   k ≤ −27; the oracle proves the ladder from 2⁻²⁷ down to the smallest
//!   subnormal. No tie is possible: atan x is transcendental at every
//!   nonzero double (Lindemann–Weierstrass). Negative x by oddness.
//! - **|x| ≥ `X_SAT1`: saturation.** RN∘atan is non-decreasing. `X_SAT1`
//!   is the first double whose arctangent rounds to the double below
//!   RN(π/2), and `X_SAT2` the first whose arctangent rounds to RN(π/2), so
//!   every double in [`X_SAT1`, `X_SAT2`) gives pred(RN(π/2)) and every
//!   double from `X_SAT2` up gives RN(π/2) (atan x < π/2, and π/2 rounds to
//!   RN(π/2)). Both are refined against their predicates at 400 bits and
//!   agree with Lefèvre and Muller (2003, p. 17).
//! - **No overflow or underflow.** |atan x| ≤ min(|x|, π/2), and
//!   atan x > x − x³/3 keeps every result at least the tiny threshold away
//!   from zero once the tiny branch is excluded.
//!
//! The bounds are sums of named terms in the "Error budgets" section below,
//! each checked at compile time. The polynomial terms are the
//! machine-checked claims `atan_fast` (`ATAN_FAST_POLY_BOUND`) and
//! `atan_accurate` (`ATAN_ACCURATE_POLY_BOUND`), proven by the bound
//! checker's series route (0 subintervals) as absolute bounds over
//! |u| ≤ `R_U`. Every power in the error majorant is at least 1, so a claim C
//! gives |E(u)| ≤ C·|u|/`R_U`, a multiple of |u|.
//!
//! # Special values
//!
//! `atan(NaN)` is the canonical NaN; `atan(±0) = ±0`; `atan(±∞)` is
//! ±RN(π/2); for |x| < `X_TINY_ATAN`, `atan(x)` is exactly x.

use super::atan_tables as tt;
use crate::arith::dd::Dd;
use crate::arith::eft::{two_product, two_sum};
use crate::arith::wide::Wide;
use crate::arith::ziv::round_dd;
use crate::primitives::round::roundeven;
use crate::transcendental::exponential::exp::{ACCURATE_TARGET, SUM_SLACK, neg_pow2};

// ===========================================================================
// Error budgets
// ===========================================================================
//
// Each budget is a sum of named terms; every stated total has a named
// compile-time check (named rather than `const _`, so Rust 1.88's dead-code
// pass sees the terms used). u = 2⁻⁵³. Terms marked "per |u|" are errors in
// atan u as multiples of |u|; the factor `U_OVER_RESULT` turns them into
// errors relative to the result.

/// The fast path's stated relative bound, the ε the rounding test uses.
const ATAN_FAST_REL: f64 = neg_pow2(63);

/// The largest |u|/|result| over the branches: 1 + 2⁻¹⁰ covers the a ≤ 1,
/// j ≥ 1 rows (at most 1 + 2⁻¹¹, worst at j = 1), the j = 0 branch at a < 1
/// (1/(1 − `R_U`²/3) < 1 + 2⁻¹⁵), and the a > 1 branches (below 2⁻⁶).
const U_OVER_RESULT: f64 = 1.0 + neg_pow2(10);

/// The largest (|table| + |atan u|)/|result|, and table/|result|: 3 (module
/// doc, "No cancellation in the combination").
const TABLE_OVER_RESULT: f64 = 3.0;

/// The fast polynomial's truncation and coefficient rounding, per |u|: the
/// claim C over |u| ≤ `R_U` gives C·|u|/`R_U` (every power in the majorant is
/// at least 1).
const FAST_POLY: f64 = tt::ATAN_FAST_POLY_BOUND / tt::R_U;

/// The double-double division's bound, 16u² relative (`Dd::div`), per |u|
/// since |atan′| ≤ 1.
const DD_DIV: f64 = neg_pow2(102);

/// The low word after its first-order correction, per |u|. Writing g(u) =
/// u³·P(u²), g(uₕ + uₗ) − g(uₕ) = uₗ·g′(ξ) with g′(ξ) = −ξ² + O(ξ⁴), and the
/// code adds −uₗ·z: the residual is |uₗ|·(|g′(ξ) + ξ²| + |ξ² − z|) ≤
/// 2⁻⁵³·(2⁻²⁸ + 2⁻⁶⁶), below 2⁻⁸⁰.
const FAST_LOW: f64 = neg_pow2(80);

/// The evaluation's roundings, per |u|. |z| ≤ `R_U`²·(1 + 2⁻⁵²) < 2⁻¹⁴·(1 +
/// 2⁻¹²). The term t = uₕ·(z·q) is within 4u relative of uₕ³·P(uₕ²) (z, the
/// Horner value q of P(z) ≈ −1/3, whose inner terms are below 2⁻¹⁶, z·q, and
/// uₕ·(z·q), one rounding each, plus O(u²)), and |t| ≤ 2⁻¹⁵·⁵⁸·|u|: at most
/// 2⁻⁶⁶·⁵⁸·|u|. The two additions of the low word round values below
/// 2⁻¹⁵·⁵⁸·|u| (and 2⁻⁵³·|u|), at most 2⁻⁶⁸·⁵⁸·|u| each. Sum: 1.5·2⁻⁶⁶·⁵⁸,
/// stated as 2⁻⁶⁵. The final two-sum is exact.
const FAST_EVAL: f64 = neg_pow2(65);

/// The double-double table entries' error, within 2⁻¹⁰⁶ relative (the
/// generator's split), and the double-double addition's 4u² of
/// |table| + |atan u|, each relative to the result after
/// `TABLE_OVER_RESULT`.
const FAST_TABLE: f64 = neg_pow2(106);
/// See `FAST_TABLE`.
const DD_ADD: f64 = neg_pow2(104);

/// The fast result's relative error: the per-|u| terms scaled by
/// `U_OVER_RESULT`, the table and addition terms by `TABLE_OVER_RESULT`.
/// The factor 1 + 2⁻⁶⁰ covers evaluating the claim at |û| ≤ |u|·(1 + 2⁻¹⁰²)
/// and the products of small terms.
const ATAN_FAST_TOTAL: f64 = ((FAST_POLY + DD_DIV + FAST_LOW + FAST_EVAL) * U_OVER_RESULT
    + (FAST_TABLE + DD_ADD) * TABLE_OVER_RESULT)
    * (1.0 + neg_pow2(60));
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const ATAN_FAST_BUDGET_HOLDS: () = assert!(ATAN_FAST_TOTAL * SUM_SLACK <= ATAN_FAST_REL);

/// The accurate series' truncation and coefficient rounding, per |u|.
const ACC_POLY: f64 = tt::ATAN_ACCURATE_POLY_BOUND / tt::R_U;

/// The 192-bit division's bound, 2⁻¹⁸⁷ relative (`Wide::div`), per |u|.
const WIDE_DIV: f64 = neg_pow2(187);

/// The series' evaluation, per |u|: z = u², the Horner steps, and the final
/// product, each a 192-bit truncation of at most 2⁻¹⁹¹ relative. With
/// |z| < 2⁻¹⁴ the inner steps' errors are damped by powers of z; the last
/// addition, the product by u, and z's error times |z·s|/|s| dominate:
/// under 3·2⁻¹⁹¹, stated as 2⁻¹⁸⁸.
const ACC_EVAL: f64 = neg_pow2(188);

/// The 192-bit table entries (nearest, 2⁻¹⁹² relative) and the combining
/// addition's truncation (2⁻¹⁹¹ of the result).
const ACC_TABLE: f64 = neg_pow2(192);
/// See `ACC_TABLE`.
const WIDE_ADD: f64 = neg_pow2(191);

/// The accurate result's relative error before its one rounding.
const ATAN_ACC_TOTAL: f64 =
    ((ACC_POLY + WIDE_DIV + ACC_EVAL) * U_OVER_RESULT + ACC_TABLE * TABLE_OVER_RESULT + WIDE_ADD)
        * (1.0 + neg_pow2(100));
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const ATAN_ACC_BUDGET_HOLDS: () = assert!(ATAN_ACC_TOTAL * SUM_SLACK <= neg_pow2(170));
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const ATAN_ACC_WITHIN_TARGET: () = assert!(ATAN_ACC_TOTAL * SUM_SLACK <= ACCURATE_TARGET);

/// The target suffices for `atan`: the search's largest run is 72, which
/// needs 2^−(54 + 72 + 1); every other input of the searched range has at
/// most 43.
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const ATAN_TARGET_COVERS_THE_DATA: () = assert!(ACCURATE_TARGET <= neg_pow2(54 + 72 + 1));

// ===========================================================================
// The function
// ===========================================================================

/// The canonical quiet NaN.
const NAN: f64 = f64::from_bits(0x7FF8_0000_0000_0000);

/// 2⁻⁶, the table spacing.
const STEP: f64 = 0.015_625;

/// The arctangent, in radians, in [−π/2, π/2].
#[must_use]
pub const fn atan(x: f64) -> f64 {
    let bits = x.to_bits();
    let abs = bits & 0x7FFF_FFFF_FFFF_FFFF;
    if abs > 0x7FF0_0000_0000_0000 {
        return NAN; // NaN -> canonical NaN
    }
    if abs < tt::X_TINY_ATAN.to_bits() {
        return x; // |x| < X_TINY_ATAN: atan x rounds to x (keeps ±0)
    }
    let v = if abs >= tt::X_SAT2.to_bits() {
        tt::PI_2_HI // includes ±∞: RN(π/2)
    } else if abs >= tt::X_SAT1.to_bits() {
        tt::PRED_PI_2
    } else {
        let ax = f64::from_bits(abs);
        match atan_fast(ax) {
            Some(v) => v,
            None => atan_wide(ax).to_f64(),
        }
    };
    if bits >> 63 == 1 { -v } else { v } // odd: negation is exact
}

// ===========================================================================
// The reduction
// ===========================================================================

/// The index j and whether a = |x| takes the reciprocal branch (a > 1).
/// 64·a and 64·fl(1/a) are exact scalings, and roundeven is exact, so j is
/// a fixed function of a.
#[inline]
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "roundeven of a value in [0, 64] is an exact small integer"
)]
pub(in crate::transcendental) const fn index(a: f64) -> (usize, bool) {
    if a <= 1.0 {
        (roundeven(a * 64.0) as usize, false)
    } else {
        (roundeven((1.0 / a) * 64.0) as usize, true)
    }
}

/// cⱼ = j/64, exact.
#[inline]
#[allow(
    clippy::cast_precision_loss,
    reason = "j is at most 64, exact as a double"
)]
const fn point(j: usize) -> f64 {
    j as f64 * STEP
}

/// The reduced argument u as a double-double (module doc, "Reduction"):
/// the operands are exact, so the only error is the division's 16u².
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "the names follow the module doc: a, j, c, u, and the pairs p + e, s + t"
)]
pub(in crate::transcendental) const fn reduced_dd(a: f64, j: usize, big: bool) -> Dd {
    let c = point(j);
    if big {
        if j == 0 {
            return Dd::from_f64(1.0).div(Dd::from_f64(a));
        }
        let (p, e) = two_product(c, a);
        let h = 1.0 - p; // exact: Sterbenz, p ∈ [1/2, 2]
        let (nh, nl) = two_sum(h, -e);
        if nh == 0.0 {
            return Dd::from_f64(0.0); // a·cⱼ = 1 exactly
        }
        let (dh, dl) = two_sum(a, c);
        Dd::from_pair(nh, nl).div(Dd::from_pair(dh, dl))
    } else {
        if j == 0 {
            return Dd::from_f64(a);
        }
        let n = a - c; // exact: Sterbenz
        if n == 0.0 {
            return Dd::from_f64(0.0);
        }
        let (p, e) = two_product(a, c);
        let (s, t) = two_sum(1.0, p);
        let d = Dd::from_pair(s, t + e); // t + e exact (module doc)
        Dd::from_f64(n).div(d)
    }
}

/// The reduced argument u in the 192-bit number: the same operands, formed
/// exactly (each fits in 67 bits), and the 192-bit division.
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "the names follow the module doc: a, j, c, u, and the pairs p + e, s + t"
)]
pub(in crate::transcendental) const fn reduced_wide(a: f64, j: usize, big: bool) -> Wide {
    let one = Wide::from_f64(1.0);
    let wa = Wide::from_f64(a);
    let c = Wide::from_f64(point(j));
    if big {
        if j == 0 {
            return one.div(wa);
        }
        let n = one.sub(c.mul(wa));
        if n.is_zero() {
            return n;
        }
        n.div(wa.add(c))
    } else {
        if j == 0 {
            return wa;
        }
        let n = Wide::from_f64(a - point(j)); // exact: Sterbenz
        if n.is_zero() {
            return n;
        }
        n.div(one.add(wa.mul(c)))
    }
}

// ===========================================================================
// The two paths
// ===========================================================================

/// atan u for |u| ≤ `R_U` as a double-double: uₕ + (uₗ − uₗ·z + uₕ·z·P(z)),
/// the polynomial of the `atan_fast` claim.
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "the names follow the module doc: a, j, c, u, and the pairs p + e, s + t"
)]
const fn atan_poly(u: Dd) -> Dd {
    let c = &tt::ATAN_FAST;
    let uh = u.hi;
    let ul = u.lo;
    let z = uh * uh;
    let q = c[0] + z * (c[1] + z * (c[2] + z * c[3]));
    let t = uh * (z * q);
    let low = ul + (t - ul * z);
    Dd::from_sum(uh, low)
}

/// atan a from the fast path for a = |x| (at least `X_TINY_ATAN`, below
/// `X_SAT1`), or `None` when the rounding test is inconclusive.
#[inline]
const fn atan_fast(a: f64) -> Option<f64> {
    let (j, big) = index(a);
    let t = atan_poly(reduced_dd(a, j, big));
    let row = tt::ATAN_TABLE[j];
    let v = if big {
        Dd::from_pair(row.2, row.3).add(Dd {
            hi: -t.hi,
            lo: -t.lo,
        })
    } else if j == 0 {
        t
    } else {
        Dd::from_pair(row.0, row.1).add(t)
    };
    round_dd(v, ATAN_FAST_REL)
}

/// atan u for |u| ≤ `R_U` in the 192-bit number: the series to u²⁷, the
/// polynomial of the `atan_accurate` claim, by Horner's rule in z = u².
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "the names follow the module doc: a, j, c, u, and the pairs p + e, s + t"
)]
pub(in crate::transcendental) const fn atan_series(u: Wide) -> Wide {
    if u.is_zero() {
        return u;
    }
    let w = &tt::ATAN_WIDE;
    let z = u.mul(u);
    let mut i = w.len() - 1;
    let mut s = w[i];
    while i > 0 {
        i -= 1;
        s = s.mul(z).add(w[i]);
    }
    u.mul(s)
}

/// atan a for a = |x| in the 192-bit number, within 2⁻¹⁷⁰ relative.
#[inline]
pub(in crate::transcendental) const fn atan_wide(a: f64) -> Wide {
    let (j, big) = index(a);
    let t = atan_series(reduced_wide(a, j, big));
    if big {
        tt::ATAN_B_WIDE[j].sub(t)
    } else if j == 0 {
        t
    } else {
        tt::ATAN_A_WIDE[j].add(t)
    }
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
mod tests {
    use super::{atan_fast, atan_series, atan_wide, index, reduced_dd, reduced_wide};
    use crate::arith::wide::Wide;
    use crate::transcendental::circular::atan_tables as tt;

    /// The relative difference |a − b|/|b| is at most 2^−k.
    fn within(a: Wide, b: Wide, k: i32) -> bool {
        let d = a.sub(b);
        d.is_zero() || d.exp <= b.exp - k
    }

    fn next(x: f64) -> f64 {
        f64::from_bits(x.to_bits() + 1)
    }

    fn prev(x: f64) -> f64 {
        f64::from_bits(x.to_bits() - 1)
    }

    /// The tables' B₀ rows are π/2 at both widths.
    #[test]
    fn atan_b0_rows_are_half_pi() {
        let row = tt::ATAN_TABLE[0];
        assert_eq!((row.2, row.3), (tt::PI_2_HI, tt::PI_2_LO));
        assert_eq!((row.0, row.1), (0.0, 0.0));
        assert!(tt::ATAN_B_WIDE[0].sub(tt::PI_2_WIDE).is_zero());
        assert!(tt::ATAN_A_WIDE[0].is_zero());
    }

    /// The named cases (the published tables, the worst-case file's deepest
    /// cases, its listed inputs at the tiny regime's ends and in the
    /// saturation regimes, and the thresholds with their neighbors),
    /// evaluated **through the accurate path alone**.
    #[test]
    fn atan_accurate_path_alone_decides_the_named_cases() {
        for &(x, want) in &tt::ATAN_NAMED {
            let got = atan_wide(f64::from_bits(x)).to_f64().to_bits();
            assert_eq!(got, want, "accurate atan at {x:#018X}");
        }
    }

    /// The accurate path against six reference values that come from no
    /// kernel of ours (mpmath at 400 bits, rounded to 192 bits), one per
    /// branch and rows near both ends, to 2⁻¹⁷⁸ relative: within
    /// `ATAN_ACC_TOTAL` (under 2⁻¹⁸⁶) plus the reference's 2⁻¹⁹² and the
    /// subtraction's truncation.
    #[test]
    fn atan_accurate_path_matches_the_reference_values() {
        for &(x, want) in &tt::ATAN_REFERENCE {
            let got = atan_wide(f64::from_bits(x));
            assert!(within(got, want, 178), "atan reference at {x:#018X}");
        }
    }

    /// atan x − atan y = atan((x − y)/(1 + x·y)) with x and y doubles in
    /// different table rows and the right side's argument w formed in the
    /// 192-bit number and evaluated by the series alone, with no table. The
    /// left side's terms are each within `ATAN_ACC_TOTAL` (under 2⁻¹⁸⁶)
    /// relative of values below π/2, so within 2⁻¹⁸⁵·³ absolute each; w's
    /// own operations (2⁻¹⁸⁷ relative on w ≤ 2⁻⁷) and the series' error
    /// (2⁻¹⁸⁶ of atan w) and the final subtraction's truncation add below
    /// 2⁻¹⁹⁰: the sides agree within 2⁻¹⁸⁴·², checked at 2⁻¹⁸² absolute.
    /// A factor 1 + δ on every accurate result moves the left side by
    /// δ·|atan x − atan y| ≥ δ·2⁻⁹ (asserted), so δ = 2⁻¹⁷⁰ fails; a short
    /// series fails because the two sides evaluate it at different u.
    #[test]
    fn atan_accurate_difference_identity_holds() {
        let one = Wide::from_f64(1.0);
        for (x, y) in [
            (0.307_7, 0.301_7), // across (19 + 1/2)/64
            (0.057_7, 0.051_7), // across (3 + 1/2)/64
            (0.698_3, 0.692_3), // across (44 + 1/2)/64
            (0.995_2, 0.989_2), // across (63 + 1/2)/64
            (1.003, 0.997),     // across 1, between the branches
            (2.996_7, 2.956_7), // across 64/(21 + 1/2)
            (44.67, 40.67),     // across 64/(1 + 1/2)
            (152.0, 104.0),     // across 128, the j = 0 start
        ] {
            let (wx, wy) = (Wide::from_f64(x), Wide::from_f64(y));
            let w = wx.sub(wy).div(one.add(wx.mul(wy)));
            assert!(w.to_f64().abs() <= tt::R_U, "w within R_U at {x}");
            let lhs = atan_wide(x).sub(atan_wide(y));
            assert!(
                lhs.to_f64().abs() >= 0.001_953_125,
                "difference size at {x}"
            );
            let rhs = atan_series(w);
            let d = lhs.sub(rhs);
            assert!(d.is_zero() || d.exp <= -182, "difference identity at {x}");
            assert_ne!(index(x), index(y), "rows differ at {x}");
        }
    }

    /// |u| ≤ `R_U` at every row midpoint (j + 1/2)/64 and 64/(j + 1/2), where
    /// the index changes, at the j = 0 starts 1/128 and 128, and at 1, each
    /// with its two neighbors, on both paths.
    #[test]
    fn atan_reduced_argument_stays_within_r_u() {
        let mut seams = [1.0; 131];
        seams[1] = 1.0 / 128.0;
        seams[2] = 128.0;
        for j in 0..64_u32 {
            let m = (f64::from(j) + 0.5) / 64.0;
            seams[3 + 2 * j as usize] = m;
            seams[4 + 2 * j as usize] = 1.0 / m;
        }
        for &s in &seams {
            for a in [prev(s), s, next(s)] {
                let (j, big) = index(a);
                assert!(j <= 64);
                let u = reduced_dd(a, j, big);
                assert!(u.hi.abs() <= tt::R_U, "fast |u| at {a:e}");
                let w = reduced_wide(a, j, big).to_f64();
                assert!(w.abs() <= tt::R_U, "accurate |u| at {a:e}");
            }
        }
    }

    /// The fast and accurate reduced arguments agree to 2⁻¹⁰⁰ relative: both
    /// divide the same exact operands, the double-double division within
    /// 16u² = 2⁻¹⁰² and the 192-bit division within 2⁻¹⁸⁷, so a low part
    /// dropped from either numerator or denominator (an error near 2⁻⁵⁴
    /// relative) shows here even where the rounding test would hide it. Over
    /// a deterministic spread from the tiny threshold to `X_SAT1` and every
    /// row midpoint on both branches.
    #[test]
    fn atan_reduced_arguments_agree() {
        fn agree(a: f64) {
            let (j, big) = index(a);
            let fast = reduced_dd(a, j, big);
            let wide = reduced_wide(a, j, big);
            if wide.is_zero() {
                assert!(fast.hi == 0.0, "zero numerator at {a:e}");
                return;
            }
            let diff = Wide::from_f64(fast.hi)
                .add(Wide::from_f64(fast.lo))
                .sub(wide);
            assert!(
                diff.is_zero() || diff.exp <= wide.exp - 100,
                "reduced arguments at {a:e}"
            );
        }
        let mut state = 0x2545_F491_4F6C_DD1D_u64;
        let lo = tt::X_TINY_ATAN.to_bits();
        let hi = tt::X_SAT1.to_bits();
        for _ in 0..8192 {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            agree(f64::from_bits(lo + state % (hi - lo)));
        }
        for j in 0..64_u32 {
            let m = (f64::from(j) + 0.5) / 64.0;
            for a in [prev(m), m, next(m), prev(1.0 / m), 1.0 / m, next(1.0 / m)] {
                agree(a);
            }
        }
    }

    /// Over a deterministic spread of arguments from the tiny threshold to
    /// `X_SAT1`, the fast path agrees with the accurate path wherever it
    /// accepts, and it declines at most one in 32 (ε = 2⁻⁶³).
    #[test]
    fn atan_fast_path_agrees_and_declines_rarely() {
        let mut state = 0x9E37_79B9_7F4A_7C15_u64;
        let mut declined = 0;
        let total = 8192;
        let lo = tt::X_TINY_ATAN.to_bits();
        let hi = tt::X_SAT1.to_bits();
        for _ in 0..total {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            let a = f64::from_bits(lo + state % (hi - lo));
            let want = atan_wide(a).to_f64();
            match atan_fast(a) {
                Some(v) => assert_eq!(v.to_bits(), want.to_bits(), "fast atan at {a:e}"),
                None => declined += 1,
            }
        }
        assert!(declined * 32 <= total, "declined {declined} of {total}");
    }
}
