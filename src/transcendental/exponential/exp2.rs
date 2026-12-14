// src/transcendental/exponential/exp2.rs

//! The base-2 exponential `exp2(x) = 2ˣ`, correctly rounded over the whole
//! domain.
//!
//! # Method (Ziv's two steps, on `exp`'s kernels)
//!
//! With k = roundeven(128·x), j = k mod 128 and m = (k − j)/128,
//!
//! ```text
//! 2ˣ = 2ᵐ·2^(j/128)·eᵗ,   t = (x − k/128)·ln 2
//! ```
//!
//! (the exponent identity; `exp2` is IEEE 754-2019 Table 9.1, p. 59).
//! j is taken as k & 127, so for negative k as well j lies in 0..128 and
//! (k − j)/128 is exactly ⌊k/128⌋: the division is exact, never a
//! truncation toward zero.
//!
//! **The reduction is exact.** 128·x is exact (a power-of-two scaling of a
//! double far from overflow), so k is the integer nearest 128·x and
//! |x − k/128| ≤ 2⁻⁸ exactly. k/128 is a multiple of 2⁻⁷, hence of ulp(x)
//! whenever |x| < 2⁴⁶, which covers every input that reaches the
//! reduction (|x| < 1075). So r = x − k/128 is a multiple of ulp(x); for
//! k ≠ 0, |x| ≥ 2⁻⁸ ≥ |r|, so r/ulp(x) < 2⁵³ and r is a double: the
//! subtraction is exact. For k = 0, r = x. No δ is needed for the reduced
//! argument, unlike `exp` and `exp10`: only the product t = r·ln 2 rounds,
//! and |t| ≤ `T_RADIUS` = ln 2/256·(1 + 2⁻¹⁰⁰) < 711/2¹⁸, the interval both
//! machine-checked `exp` claims are proven over (the compile-time check
//! `EXP2_T_IN_THE_EXP_CLAIMS_INTERVAL`). So the fast path reuses `exp`'s
//! degree-6 polynomial ([`exp_reduced_series`]) and its 2^(j/128)
//! double-double table, and the accurate path reuses `exp`'s degree-16
//! series ([`exp_series_wide`]) and its 192-bit table, each with its proven
//! claim unchanged.
//!
//! # Correct rounding
//!
//! The fast path's bound is rigorous and its test is exact, so an accepted
//! result is correctly rounded. The accurate path is within 2⁻¹⁶⁷ relative.
//! On each completeness domain the worst case has at most 59 identical bits
//! after the rounding bit at the result's own precision, so the true value
//! is more than 2^−(54 + 59 + 1) relative from every breakpoint, and the
//! single rounding is correct:
//!
//! - **Normal results, 2⁻⁵² ≤ |x|, x not an integer:** Lefèvre and
//!   Muller, "Worst Cases for Correct Rounding of the Elementary Functions
//!   in Double Precision" (2003), §5.1 and Property 3 (p. 14), with
//!   Table 6 (p. 17): at most 59 identical bits.
//! - **Subnormal results, −1074 ≤ x < −1022, x not an integer:** a
//!   complete search of that range, concluded 2026-11-29, listing every
//!   input whose 2ˣ lies within 2⁻⁴⁴ ulp, at the result's own subnormal
//!   precision, of a representable number or a midpoint; the deepest
//!   listed case has 54 identical bits, and an unlisted input has at
//!   most 43. The accurate path rounds there at the result's own precision.
//!
//! What the data leaves out is closed here:
//!
//! - **|x| < 2⁻⁵² by a proven rule** (Handbook of Floating-Point
//!   Arithmetic, 2010, Table 12.4, p. 417: the round-to-1 bounds are
//!   2⁻⁵³/ln 2 and 2⁻⁵⁴/ln 2). For 0 < x ≤ `T_POS`, 2ˣ < 1 + 2⁻⁵³, the
//!   midpoint above 1, so the result is 1. For `T_POS` < x < 2⁻⁵²,
//!   2ˣ > 1 + 2⁻⁵³ and 2ˣ ≤ 1 + x·ln 2·(1 + x·ln 2) < 1 + 1.39·2⁻⁵³ <
//!   1 + 3·2⁻⁵³, the next midpoint, so the result is 1 + 2⁻⁵². For
//!   −`T_NEG` ≤ x < 0, 2ˣ > 1 − 2⁻⁵⁴, the midpoint below 1, so the result
//!   is 1 again. For −2⁻⁵² < x < −`T_NEG`, 2ˣ < 1 − 2⁻⁵⁴ and 2ˣ ≥ 1 + x·ln 2 >
//!   1 − 2.78·2⁻⁵⁴ > 1 − 3·2⁻⁵⁴, the next midpoint, so the result is
//!   1 − 2⁻⁵³. No input here is a tie: 2ˣ is irrational for every
//!   non-integer double. Such an x is p/q in lowest terms with q > 1; a
//!   rational r = 2ˣ would give rᵠ = 2ᵖ, so by unique factorization r would
//!   be a power of two 2ᵐ with mq = p, which gcd(p, q) = 1 rules out.
//!   The thresholds are decided by the exact oracle: the doubles near each
//!   are spaced finer than the second-order term of 2ˣ, so nothing would
//!   bound the distance to the midpoint at the double nearest it.
//! - **Below −1074.** x ≤ −1075 gives +0: 2ˣ ≤ 2⁻¹⁰⁷⁵, half the least
//!   subnormal, and x = −1075 is the one tie, 2⁻¹⁰⁷⁵ exactly, rounded to
//!   the even neighbor +0. For −1075 < x < −1074, 2⁻¹⁰⁷⁵ < 2ˣ < 2⁻¹⁰⁷⁴: above
//!   the midpoint and below the least subnormal, so the result is 2⁻¹⁰⁷⁴.
//!   Both edges are exact doubles; the comparisons need no predicate.
//! - **Integer x in [−1074, 1023] is exact:** 2ˣ is built from its
//!   exponent (a subnormal power below −1022). The interception is for
//!   speed: the accurate path would round its approximation of an exact
//!   double to that double. For any other x with r = 0 but j ≠ 0,
//!   2^(j/128) is irrational and the general path handles it.
//! - **Overflow at 1024 exactly.** 2ˣ ≥ 2¹⁰²⁴ for x ≥ 1024. The largest
//!   double below 1024 is 1024 − 2⁻⁴³, where
//!   2ˣ = 2¹⁰²⁴·2^(−2⁻⁴³) < 2¹⁰²⁴·(1 − 2⁻⁴⁴) < 2¹⁰²⁴·(1 − 2⁻⁵⁴), the
//!   round-to-nearest overflow boundary (IEEE 754-2019 §4.3.1), so every
//!   x < 1024 has a finite result and every x ≥ 1024 overflows.
//!
//! # The subnormal switch is −1022 exactly
//!
//! The fast path runs for x ≥ −1022, with no margin. There k ≥ −130816,
//! so m ≥ −1022; when m = −1022, k = −130816 + j with x ≥ −1022, so either
//! j = 0 and r ≥ 0, or j ≥ 1 and r ≥ −2⁻⁸: in both cases the exact
//! mantissa y = 2^(j/128)·eᵗ is at least 1. An accepted candidate rounds a
//! value at least y·(1 − 2⁻⁶³) > 1 − 2⁻⁵⁴, so it is at least 1, and its
//! scaling by 2ᵐ is exact and normal. For m > −1022 the mantissa exceeds
//! 0.996 and the product is normal. The self-check
//! `exp2_fast_candidates_at_the_subnormal_switch` runs the argument on the
//! 65 doubles each side of −1022. Below −1022 every input takes the
//! accurate path, which rounds at subnormal precision, so no result is
//! rounded twice. At the top, m = 1024 (x within 2⁻⁸ of 1024) sends the
//! input to the accurate path, as `exp` does at its own overflow edge.
//!
//! # Special values
//!
//! `exp2(NaN)` is the canonical NaN; `exp2(±0) = 1`; `exp2(+∞) = +∞`,
//! `exp2(−∞) = +0` (N3220 F.10.3.4, p. 527); from 1024 up, `+∞`; at or
//! below −1075, `+0`.

#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss,
    clippy::cast_possible_wrap,
    reason = "every cast is in the reduction's integer bookkeeping: the \
              remaining domain keeps −1075 < x < 1024, so k = roundeven(128x) \
              lies in −137600..=131072 and fits every width exactly, j = k & \
              127 is in 0..128, and m = (k − j)/128 is in −1075..=1024; each \
              bound is in the rustdoc"
)]

use super::exp::{EXP_FAST_CUBE, SUM_SLACK, exp_reduced_series, exp_series_wide, neg_pow2, pow2};
use super::exp_tables as te;
use super::exp2_tables as t;
use crate::arith::dd::Dd;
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
const EXP2_T_IN_THE_EXP_CLAIMS_INTERVAL: () = assert!(t::T_RADIUS <= t::EXP_CLAIM_RADIUS);

/// The least x whose result is surely normal, and from which the fast path
/// runs: −1022 exactly, by the module doc's argument.
const X_SUB: f64 = -1022.0;

// ===========================================================================
// Error budgets
// ===========================================================================
//
// Each budget is a sum of named terms, every one a rigorous bound derived in
// its doc comment, as in exp.rs; the polynomial terms are exp's
// machine-checked claims, valid here because |t| ≤ T_RADIUS lies inside
// their proven interval. There is no reduction term: r is exact. Each stated
// total is checked at compile time against the sum of its terms, scaled by
// SUM_SLACK as every budget in this tier is.

/// eᵗ over |t| ≤ `T_RADIUS` < 2⁻⁸·⁵ stays below 1 + 2⁻⁸, so an absolute
/// error on eᵗ is at most (1 + 2⁻⁸) times as large relative to
/// eᵗ ≥ e^(−`T_RADIUS`): exp.rs's conversion for its own reduced range,
/// restated because that constant is private to exp.rs.
const ABS_TO_REL_2: f64 = 1.0 + neg_pow2(8);

/// The degree-6 polynomial's truncation, relative: the machine-checked
/// `exp_fast` claim (3·2⁻⁷³ absolute over |t| ≤ 711/2¹⁸) times the
/// conversion.
const EXP2_FAST_POLY: f64 = te::EXP_FAST_POLY_BOUND * ABS_TO_REL_2;

/// The polynomial's tail 1/6 + t/24 + t²/120 + t³/720, evaluated in doubles
/// from t's high part inside [`exp_reduced_series`]: exp.rs's derivation on
/// the same interval: four roundings of values below 0.17 (under 2⁻⁵³·⁵
/// absolute), plus dropping t's low part (under 2⁻⁶¹·⁵ times the tail's
/// derivative 0.05), all multiplied by t³ ≤ 2⁻²⁵·⁶: under 2⁻⁷⁹·¹ absolute,
/// under 2⁻⁷⁸ relative to eᵗ.
const EXP2_FAST_TAIL: f64 = neg_pow2(78);

/// The double-double operations, and the product t = r·(ln 2). The series'
/// own operations are exp.rs's count: under 20u² relative (the term
/// t³·tail, formed in doubles, is exp.rs's `EXP_FAST_CUBE`, added to the
/// total on its own). Forming t is one
/// `Dd::mul_f64` (3u² relative of t) on the pair `LN2_HI` + `LN2_LO`, whose
/// own error is 2⁻¹⁰⁶ relative of ln 2: together an absolute error on the
/// exponent |δt| ≤ |t|·(3u² + 2⁻¹⁰⁶) < 2⁻¹¹³, moving eᵗ by under 2⁻¹¹²
/// relative. In all, under 2⁻¹⁰⁰.
const EXP2_FAST_DD: f64 = neg_pow2(100);

/// The table entry 2^(j/128) as a double-double: within 2⁻¹⁰⁶ relative,
/// bounded by exp.rs's exported figure.
const EXP2_FAST_TABLE: f64 = super::exp::EXP_FAST_TABLE;

/// The fast path's mantissa 2^(j/128)·eᵗ, relative error: the sum of its
/// terms.
pub(in crate::transcendental) const EXP2_FAST_TOTAL: f64 =
    EXP2_FAST_POLY + EXP2_FAST_TAIL + EXP_FAST_CUBE + EXP2_FAST_DD + EXP2_FAST_TABLE;

/// The fast path's stated relative bound, the ε the rounding test uses.
const EXP2_FAST_REL: f64 = neg_pow2(63);
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const EXP2_FAST_BUDGET_HOLDS: () = assert!(EXP2_FAST_TOTAL * SUM_SLACK <= EXP2_FAST_REL);

/// The target suffices for the data: the largest run on a completeness
/// domain is 59 (LM2003 Property 3), needing the value within
/// 2^−(54 + 59 + 1) at the result's own precision; the subnormal range's
/// 54, at a precision of at most 52 bits, asks for less.
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const EXP2_TARGET_COVERS_THE_DATA: () = assert!(ACCURATE_TARGET <= neg_pow2(54 + 59 + 1));

/// The degree-16 series' truncation, relative: the machine-checked
/// `exp_accurate` claim (2⁻¹⁹² absolute over the same interval) times the
/// conversion.
const EXP2_ACC_POLY: f64 = te::EXP_ACCURATE_POLY_BOUND * ABS_TO_REL_2;

/// The product t = r·(`LN2_WIDE`) in the 192-bit number: r is exact (a
/// double), the product truncates by at most 2⁻¹⁹¹ of |t| < 2⁻⁸·⁵, and
/// `LN2_WIDE`'s rounding is 2⁻¹⁹² relative of ln 2: |δt| < 2⁻¹⁹⁸·⁵, moving
/// eᵗ by under 2⁻¹⁹⁸ relative. Bounded by 2⁻¹⁹⁶.
const EXP2_ACC_PRODUCT_T: f64 = neg_pow2(196);

/// Horner's rule over 16 steps on |t| ≤ `T_RADIUS`: exp.rs's count on the
/// same interval, under 2⁻¹⁸⁶ relative.
const EXP2_ACC_HORNER: f64 = neg_pow2(186);

/// The 192-bit table entry, rounded to nearest: within 2⁻¹⁹² relative
/// (bounded by 2⁻¹⁹¹).
const EXP2_ACC_TABLE: f64 = neg_pow2(191);

/// The final product 2^(j/128)·eᵗ, truncated by at most 2⁻¹⁹¹ of itself.
const EXP2_ACC_PRODUCT: f64 = neg_pow2(191);

/// The accurate path's relative error before its one rounding.
pub(in crate::transcendental) const EXP2_ACCURATE_TOTAL: f64 =
    EXP2_ACC_POLY + EXP2_ACC_PRODUCT_T + EXP2_ACC_HORNER + EXP2_ACC_TABLE + EXP2_ACC_PRODUCT;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const EXP2_ACCURATE_BUDGET_HOLDS: () = assert!(EXP2_ACCURATE_TOTAL * SUM_SLACK <= ACCURATE_TARGET);

/// The next double above 1 and the next below it, the tiny band's nonunit
/// results.
const ONE_UP: f64 = f64::from_bits(0x3FF0_0000_0000_0001);
const ONE_DOWN: f64 = f64::from_bits(0x3FEF_FFFF_FFFF_FFFF);

/// The base-2 exponential.
#[must_use]
pub const fn exp2(x: f64) -> f64 {
    let bits = x.to_bits();
    let abs = bits & 0x7FFF_FFFF_FFFF_FFFF;
    if abs > 0x7FF0_0000_0000_0000 {
        return f64::from_bits(0x7FF8_0000_0000_0000); // NaN -> canonical NaN
    }
    if abs == 0x7FF0_0000_0000_0000 {
        return if bits >> 63 == 1 { 0.0 } else { f64::INFINITY }; // -inf -> +0, +inf -> +inf
    }
    if abs == 0 {
        return 1.0; // 2^±0 = 1
    }
    if abs < 0x3CB0_0000_0000_0000 {
        // |x| < 2^-52: the tiny band's rule (module doc).
        return if bits >> 63 == 0 {
            if x <= t::T_POS { 1.0 } else { ONE_UP }
        } else if x >= -t::T_NEG {
            1.0
        } else {
            ONE_DOWN
        };
    }
    if x >= 1024.0 {
        return f64::INFINITY;
    }
    if x <= -1075.0 {
        return 0.0; // 2^x <= 2^-1075; -1075 itself is the tie, to even (+0)
    }
    if x < -1074.0 {
        return f64::from_bits(1); // 2^-1075 < 2^x < 2^-1074
    }
    if let Some(v) = exp2_exact(x) {
        return v;
    }
    // Results that may be subnormal (x below −1022) skip the fast path: the
    // accurate path rounds at subnormal precision.
    if x >= X_SUB
        && let Some(d) = exp2_fast(x)
    {
        return d;
    }
    exp2_wide(x).to_f64()
}

/// The reduction k = roundeven(128·x) and its parts (k, j, m), with
/// j = k & 127 in 0..128 and m = (k − j)/128 = ⌊k/128⌋ exactly.
#[inline]
const fn reduce2(x: f64) -> (i64, usize, i32) {
    let k = roundeven(x * 128.0) as i64;
    let j = (k & 127) as usize;
    let m = ((k - j as i64) / 128) as i32;
    (k, j, m)
}

/// The exact interception: `Some(2ˣ)` for integer x in [−1074, 1023],
/// built from its exponent, else `None`. After the reduction, x is an
/// integer exactly when j = 0 and r = 0. For speed only (module doc); the
/// self-checks call this directly, so a skipped interception is caught even
/// where the general path agrees.
#[inline]
const fn exp2_exact(x: f64) -> Option<f64> {
    let (k, j, m) = reduce2(x);
    if j != 0 || x - (k as f64) / 128.0 != 0.0 {
        return None;
    }
    Some(if m >= -1022 {
        pow2(m)
    } else {
        f64::from_bits(1_u64 << (m + 1074)) // a subnormal power, m in −1074..−1022
    })
}

/// The fast path's mantissa and exponent: `Some((dm, m))` when the rounding
/// test decides the mantissa 2^(j/128)·eᵗ, else `None`. Split from
/// [`exp2_fast`] so the self-check can see the mantissa before scaling.
#[inline]
const fn exp2_fast_parts(x: f64) -> Option<(f64, i32)> {
    let (j, m, et) = exp2_reduced_dd(x);
    if m >= 1024 {
        return None; // the overflow edge: let the accurate path round it
    }
    // Mantissa 2^(j/128)·eᵗ in (0.996, 2). As in exp, the Ziv test runs on
    // the mantissa, where the error term stays normal.
    let (th, tl) = te::EXP2_J_DD[j];
    let mant = Dd { hi: th, lo: tl }.mul(et);
    match round_dd(mant, EXP2_FAST_REL) {
        Some(dm) => Some((dm, m)),
        None => None,
    }
}

/// The fast reduction and the reduced exponential: (j, m, eᵗ) with eᵗ as a
/// double-double, t = (x − k/128)·ln 2, within the mantissa terms of
/// `EXP2_FAST_TOTAL` other than the table's. Split from
/// [`exp2_fast_parts`] so `exp2m1` shares it; m may be 1024 at the
/// overflow edge, which every caller checks.
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "x, k, j, m, r, t: the reduction's published notation"
)]
pub(in crate::transcendental) const fn exp2_reduced_dd(x: f64) -> (usize, i32, Dd) {
    let (k, j, m) = reduce2(x);
    let r = x - (k as f64) / 128.0; // exact (module doc)
    let t2 = Dd {
        hi: t::LN2_HI,
        lo: t::LN2_LO,
    }
    .mul_f64(r);
    (j, m, exp_reduced_series(t2))
}

/// The fast path: `Some` when the rounding test decides, else `None`. The
/// scaling by 2ᵐ is exact for x ≥ −1022 (module doc).
#[inline]
const fn exp2_fast(x: f64) -> Option<f64> {
    match exp2_fast_parts(x) {
        Some((dm, m)) => Some(dm * pow2(m)),
        None => None,
    }
}

/// 2ˣ evaluated in the 192-bit number, before the final rounding: the
/// exact r, t = r·ln 2 at 192 bits, and `exp`'s degree-16 series and
/// table.
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "x, k, j, m, r, t: the reduction's published notation"
)]
pub(in crate::transcendental) const fn exp2_wide(x: f64) -> Wide {
    let (k, j, m) = reduce2(x);
    let r = x - (k as f64) / 128.0; // exact (module doc)
    let t2 = Wide::from_f64(r).mul(t::LN2_WIDE);
    let mut mant = te::EXP2_J_WIDE[j].mul(exp_series_wide(t2));
    mant.exp += m;
    mant
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
mod tests {
    use super::super::exp2_tables as t;
    use super::{exp2, exp2_exact, exp2_fast_parts, exp2_wide, reduce2};
    use crate::arith::wide::Wide;

    /// The accurate path alone against the generated 192-bit references
    /// (large k, a subnormal result, two plain values): within 2⁻¹⁷⁰
    /// relative.
    #[test]
    fn exp2_accurate_path_meets_the_references() {
        for (xb, want) in t::EXP2_REFERENCE {
            let got = exp2_wide(f64::from_bits(xb));
            let d = got.sub(want);
            assert!(
                d.is_zero() || d.exp - want.exp <= -170,
                "exp2_wide({xb:#018X}) is 2^{} relative from its reference",
                d.exp - want.exp
            );
        }
    }

    /// r = x − k/128 is exact at the extremes of k and across the seams,
    /// and m = ⌊k/128⌋ for negative k (never truncated toward zero): r
    /// against the exact 192-bit difference, and k = 128·m + j with j in
    /// 0..128.
    #[test]
    fn exp2_reduction_is_exact_and_floors() {
        let fixed = [
            -1_074.999_999_999,
            -1074.5,
            -1_074.003_906_25,
            -1022.0 - f64::EPSILON * 1024.0,
            -1_022.003_9,
            -0.003_906_25,
            -0.004,
            0.003_906_25,
            0.004,
            1.5,
            1023.996,
            1_023.999_999_999_9,
        ];
        let check = |x: f64| {
            let (kk, jj, mm) = reduce2(x);
            #[allow(clippy::cast_precision_loss, reason = "|k| < 2^18 converts exactly")]
            let kq = kk as f64 / 128.0;
            let rem = x - kq;
            let exact = Wide::from_f64(x).sub(Wide::from_f64(kq));
            let diff = exact.sub(Wide::from_f64(rem));
            assert!(diff.is_zero(), "r inexact at {x}");
            assert!(rem.abs() <= 1.0 / 256.0, "|r| beyond 2^-8 at {x}");
            assert!(jj < 128, "j out of range at {x}");
            assert_eq!(
                i64::from(mm) * 128 + jj as i64,
                kk,
                "m is not floor(k/128) at {x}"
            );
        };
        for x in fixed {
            check(x);
        }
        let mut x = -1074.9;
        while x < 1024.0 {
            check(x);
            x += 7.123_456_789;
        }
    }

    /// The subnormal switch's argument at the 65 doubles each side of
    /// −1022: from −1022 up, every candidate the fast path accepts with
    /// m = −1022 is at least 1 before scaling, and every result agrees with
    /// the accurate path; below −1022 the public function gives the
    /// accurate path's rounding.
    #[test]
    fn exp2_fast_candidates_at_the_subnormal_switch() {
        let base = (-1022.0_f64).to_bits();
        for i in 0..=64_u64 {
            for xb in [base - i, base + i] {
                // -1022 is negative: larger bits are more negative.
                let x = f64::from_bits(xb);
                let want = exp2_wide(x).to_f64();
                if x >= -1022.0
                    && let Some((dm, m)) = exp2_fast_parts(x)
                {
                    if m == -1022 {
                        assert!(dm >= 1.0, "candidate {dm} below 1 at {x}");
                    }
                    assert_eq!((dm * super::pow2(m)).to_bits(), want.to_bits(), "at {x}");
                }
                assert_eq!(exp2(x).to_bits(), want.to_bits(), "exp2({x})");
            }
        }
    }

    /// Every integer in [−1074, 1023] is intercepted with its exact power,
    /// and one ulp to either side is not, its value coming from the kernel.
    #[test]
    fn exp2_exact_interceptions_are_taken() {
        for n in -1074_i32..=1023 {
            let x = f64::from(n);
            let want = if n >= -1022 {
                super::pow2(n)
            } else {
                f64::from_bits(1_u64 << (n + 1074))
            };
            let taken = exp2_exact(x).expect("intercepted");
            assert_eq!(taken.to_bits(), want.to_bits(), "exp2_exact({n})");
            assert_eq!(exp2(x).to_bits(), want.to_bits(), "exp2({n})");
            if n == 0 {
                continue; // the neighbors of 0 are tiny-band inputs
            }
            for nb in [x.to_bits() + 1, x.to_bits() - 1] {
                let y = f64::from_bits(nb);
                if !(-1074.0..1024.0).contains(&y) {
                    continue;
                }
                assert!(exp2_exact(y).is_none(), "the neighbor {y} of {n}");
                assert_eq!(
                    exp2(y).to_bits(),
                    exp2_wide(y).to_f64().to_bits(),
                    "the neighbor {y} of {n} must come from the kernel"
                );
            }
        }
    }

    /// The fast path against the accurate path wherever it accepts, on a
    /// seeded sample over the normal-result domain, and the measured
    /// decline fraction stays small (a loose ceiling; the per-band
    /// fractions are recorded in the step's installation document).
    #[test]
    fn exp2_fast_path_agrees_with_the_accurate_path() {
        let mut state = 0x5EED_0000_0000_0021_u64;
        let mut next = move || {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            state.wrapping_mul(0x2545_F491_4F6C_DD1D)
        };
        let mut declined = 0_u32;
        let total = 65_536_u32;
        for _ in 0..total {
            #[allow(clippy::cast_precision_loss, reason = "a 53-bit draw converts exactly")]
            let u = (next() >> 11) as f64 / 9_007_199_254_740_992.0;
            let x = -1022.0 + u * 2045.999;
            if exp2_exact(x).is_some() {
                continue;
            }
            match exp2_fast_parts(x) {
                Some((dm, m)) => {
                    let want = exp2_wide(x).to_f64();
                    assert_eq!((dm * super::pow2(m)).to_bits(), want.to_bits(), "at {x}");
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
