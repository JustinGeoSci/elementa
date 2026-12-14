// src/transcendental/exponential/exp10m1.rs

//! `exp10m1(x) = 10ˣ − 1`, correctly rounded over the whole domain, accurate
//! near zero where 10ˣ − 1 ≈ x·ln 10 and a naive `exp10(x) − 1` would lose
//! every significant bit.
//!
//! # Method (Ziv's two steps, on `expm1`'s and `exp10`'s kernels)
//!
//! With t = x·ln 10, 10ˣ − 1 = eᵗ − 1 (the exponent identity; `exp10m1` is
//! IEEE 754-2019 Table 9.1, p. 59). The method is `exp2m1`'s, with ln 10 in
//! place of ln 2 and `exp10`'s reduction in place of `exp2`'s:
//!
//! - **Small, |x| ≤ `X_SMALL`** (the largest double with x·ln 10 < 2⁻⁹):
//!   t0 = x·ln 10 as a renormalized double-double (`two_product` exact, since
//!   |t0| ≥ 2⁻⁹⁵⁸·⁸ there), `expm1`'s small series on its high part (at most
//!   RN(`X_SMALL`·ln 10) ≤ 2⁻⁹, its claim's radius), and the low part's term
//!   t₀ₗ + t₀ₗ·s with s the series' high part.
//! - **Reduced, |x| > `X_SMALL`:** `exp10`'s reduction gives
//!   10ˣ = 2ᵐ·2^(j/128)·eᵗ with |t| < 711/2¹⁸ (its reduction error inside
//!   `exp10`'s fast total), and 2ᵐ·2^(j/128)·eᵗ − 1 is formed in
//!   double-double exactly as `expm1` forms it, at a cancellation below 513.
//!
//! The accurate path sums the series of eᵗ − 1 directly, to degree 22, at
//! t = x·ln 10 in the 192-bit number for |x| < 2⁻⁷ (so |t| < 0.018, inside
//! the series claim's radius 2⁻⁵), keeping relative precision down to the
//! least subnormal x; otherwise it subtracts 1 from `exp10`'s 192-bit value,
//! at a cancellation of at most 57 (`AMP_ACC`). It rounds once, at subnormal
//! precision where the result is subnormal.
//!
//! # Correct rounding
//!
//! An accepted fast-path result is correctly rounded: its bound is
//! rigorous and the test exact. The accurate path is within 2⁻¹⁶⁷ relative
//! of 10ˣ − 1 (`EXP10M1_ACCURATE_TOTAL`). On each range below the stated *m*
//! (identical bits after the rounding bit, at the result's own precision)
//! is at most 66, so every value is at least 2^−(54 + 66 + 1) relative from
//! every breakpoint, and the single rounding is correct.
//!
//! - **(`X_M1`, −2⁻¹⁰⁴) ∪ [2⁻¹⁰⁴, `X_OVF`], and positive x with a subnormal
//!   result (2⁻¹⁰⁷⁴ ≤ x < 0x1.bcb7b1526e51p−1024):** CORE-MATH's
//!   `exp10m1.wc` (commit `48b66d27`), lines 1551–1555: every input with
//!   at least 43 identical bits is listed; the deepest has 66. The range is
//!   open at −0x1.041704c068efp+4, which is `X_M1` itself, so the two meet
//!   with no double between them.
//! - **0x1.bcb7b1526e51p−1024 ≤ |x| < 2⁻¹⁰⁴, and x = −2⁻¹⁰⁴:** a complete
//!   search of that range, both signs, concluded 2026-12-06, using
//!   Lefèvre's linear algorithm (Handbook of Floating-Point Arithmetic,
//!   2010, §12.4.5, Algorithm 12.1, pp. 436–442), listing every input whose
//!   result lies within 2⁻⁴⁴ ulp of a double or a midpoint, each decided
//!   exactly; the deepest has 53 identical bits, and an unlisted input has
//!   at most 43.
//! - **Negative x with a subnormal result, by odd symmetry.** Write
//!   g(x) = 10ˣ − 1. Then g(x) + g(−x) = g(x)²/10ˣ > 0, and where g(−x) is
//!   subnormal, g(x) < 2⁻¹⁰²¹ as well, so g(−x) = −g(x) + η with
//!   0 < η < 2⁻²⁰⁴². Rounding to nearest is odd and the breakpoints at every
//!   precision, subnormal included, are symmetric about 0. g(x) is backed by
//!   the two rows above (a subnormal g(x) by the first, a normal one by the
//!   search, whose lowest binade shares the subnormal grid's spacing), so it
//!   lies at least 2⁻¹¹²⁸ in absolute terms from every breakpoint; η is far
//!   smaller, so RN(g(−x)) = −RN(g(x)), and g(−x)'s run is g(x)'s, or one
//!   more at most, inside the accurate path's reach. The general path
//!   handles negative x directly; the symmetry is part of the proof, not a
//!   code path.
//!
//! What the data leaves out is closed here:
//!
//! - **Overflow.** `X_OVF` is the largest double with 10ˣ − 1 below the
//!   round-to-nearest overflow boundary (2 − 2⁻⁵³)·2¹⁰²³ (IEEE 754-2019
//!   §4.3.1); it equals `exp10`'s own threshold, since subtracting 1 moves the
//!   boundary by 2⁻¹⁰²⁴ relative, far below the spacing of 10ˣ between
//!   consecutive doubles there.
//! - **Saturation.** The doubles next to −1 are −1 and −1 + 2⁻⁵³, so −1 + 10ˣ
//!   rounds to −1 exactly when 10ˣ ≤ 2⁻⁵⁴; `X_M1` is the largest double with
//!   10ˣ < 2⁻⁵⁴. Equality is impossible: 10ˣ is irrational for every
//!   non-integer double, and no integer x is near −16.26.
//! - **Integer x in [0, 22]:** 10ˣ is a double (`exp10`'s exact table), so
//!   one IEEE subtraction 10ˣ − 1 rounds the rational 10ˣ − 1 correctly, ties
//!   to even included (IEEE 754-2019 §4.3.1). The values are exact for x ≤ 15;
//!   **x = 16 is a tie**, 10¹⁶ − 1 lying halfway between 10¹⁶ − 2 and 10¹⁶,
//!   and rounds to 10¹⁶; for 17 to 22 the result is 10ˣ.
//! - **The other integers** in (`X_M1`, `X_OVF`], 23 to 308 and −16 to −1,
//!   take the general path. Their values are rationals that are neither
//!   doubles nor midpoints (10ⁿ − 1 is an odd integer above 2⁵⁴ for n ≥ 17;
//!   1 − 10⁻ⁿ has a factor 5ⁿ in its denominator), and their runs, measured
//!   exactly over all 302, are at most 23, far inside the accurate path's
//!   reach. No other input gives a rational result: 10ˣ is irrational for
//!   every non-integer double. Such an x is p/q in lowest terms with q > 1;
//!   a rational r = 10ˣ would give rᵠ = 2ᵖ·5ᵖ, so by unique factorization
//!   r = 2ᵐ·5ᵐ with mq = p, which gcd(p, q) = 1 rules out.
//!
//! # The tiny band takes the accurate path
//!
//! Below `X_SCALE` = 2⁻⁹⁶⁰ every input goes to the accurate path, as in
//! `exp2m1`: the fast path's exact product would fall under `two_product`'s
//! floor there, and every subnormal result lies inside the band (it needs
//! |x| < 2⁻¹⁰²²/ln 10), so the fast path only ever rounds normal results,
//! at least 2⁻⁹⁵⁸·⁹, where the rounding test's error term is normal.
//!
//! # Special values
//!
//! `exp10m1(NaN)` is the canonical NaN; `exp10m1(±0) = ±0` (sign kept);
//! `exp10m1(+∞) = +∞`, `exp10m1(−∞) = −1` (N3220 F.10.3.3, p. 527); above
//! `X_OVF`, `+∞`; at or below `X_M1` (about −16.26), `−1`.

#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss,
    reason = "the casts are the integer interception's n = x truncated and \
              its conversion back, with 1 ≤ x ≤ 22 at that point"
)]

use super::exp::{ACCURATE_TARGET, SUM_SLACK, neg_pow2};
use super::exp2m1_exp10m1_tables as t;
use super::exp10::{EXP10_ACCURATE_TOTAL, EXP10_FAST_TOTAL, exp10_reduced_dd, exp10_wide};
use super::exp10_tables as t10;
use super::expm1::{
    ACC_DIRECT_TOTAL, SMALL_TOTAL, expm1_series_wide, expm1_small_dd, minus_one_wide,
    scaled_minus_one,
};
use crate::arith::dd::Dd;
use crate::arith::eft::two_product;
use crate::arith::wide::Wide;
use crate::arith::ziv::round_dd;

/// The accurate path's switch, 2⁻⁷, as bits: below it the direct series
/// at t = x·ln 10, from it on `exp10`'s value minus 1.
const DIRECT: u64 = (1023_u64 - 7) << 52;

// ===========================================================================
// Error budgets
// ===========================================================================
//
// As in exp2m1.rs: each budget is a sum of named terms, each a rigorous
// bound derived in its doc comment, checked at compile time against its
// stated total, scaled by SUM_SLACK.

/// The fast path's stated relative bound, the ε the rounding test uses on
/// both branches: 2⁻⁶², as for `expm1`, whose cancellation it shares.
const EXP10M1_FAST_REL: f64 = neg_pow2(62);

/// Small branch: t0 against x·ln 10. The pair `LN10_HI` + `LN10_LO` is
/// within 2⁻¹⁰⁶ relative of ln 10 (bounded 2⁻¹⁰⁴); x·`LN10_LO` (under
/// 2⁻⁵⁴·|t|, and at least 2⁻¹⁰¹³, normal) rounds by under 2⁻¹⁰⁷·|t|; adding
/// it to the exact error term rounds by under 2⁻¹⁰⁵·|t|; the renormalization
/// is exact. So |δt| < 2⁻¹⁰³·⁴·|t|, moving eᵗ − 1 by at most
/// |δt|/|t|·(1 + |t|): bounded by 2⁻¹⁰².
const SMALL_T0: f64 = neg_pow2(102);

/// Small branch: the low part's term t₀ₗ + t₀ₗ·s, `exp2m1`'s derivation
/// unchanged (it uses only |t₀ₗ| ≤ 2⁻⁵³·|t₀ₕ| and |t₀ₕ| ≤ 2⁻⁹): bounded by
/// 2⁻¹⁰³.
const SMALL_LO: f64 = neg_pow2(103);

/// Small branch: underflow below `expm1`'s own range, `exp2m1`'s count (at
/// most 24 roundings on the subnormal grid, under 2⁻¹⁰⁷⁰ in all) against a
/// result of at least 2⁻⁹⁵⁸·⁹: under 2⁻¹¹¹, bounded by 2⁻¹⁰⁸.
const SMALL_UNDERFLOW: f64 = neg_pow2(108);

/// Small branch, total relative error.
const EXP10M1_SMALL_TOTAL: f64 = SMALL_TOTAL + SMALL_T0 + SMALL_LO + SMALL_UNDERFLOW;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const EXP10M1_SMALL_BUDGET_HOLDS: () = assert!(EXP10M1_SMALL_TOTAL * SUM_SLACK <= EXP10M1_FAST_REL);

/// Reduced branch: eᵀ/|eᵀ − 1| at |T| = |x·ln 10| > 2⁻⁹·(1 − 2⁻⁵²), below
/// 513 (`exp2m1`'s figure: it depends only on T).
const AMP_FAST: f64 = 513.0;

/// Reduced branch: the subtraction of 1, `expm1`'s derivation: bounded by
/// 2⁻⁹⁴ relative.
const REDUCED_SUB: f64 = neg_pow2(94);

/// Reduced branch, total relative error: `exp10`'s fast-path mantissa total
/// (its reduction error included), amplified, plus the subtraction.
const EXP10M1_REDUCED_TOTAL: f64 = EXP10_FAST_TOTAL * AMP_FAST + REDUCED_SUB;
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const EXP10M1_REDUCED_BUDGET_HOLDS: () =
    assert!(EXP10M1_REDUCED_TOTAL * SUM_SLACK <= EXP10M1_FAST_REL);

/// Accurate direct branch: t = x·(`LN10_WIDE`) truncates by at most 2⁻¹⁹¹ of
/// t, and `LN10_WIDE` is within 2⁻¹⁹² relative: |δt| < 2⁻¹⁹⁰·⁴·|t|, moving
/// eᵗ − 1 by at most |δt|/|t|·(1 + |t|): bounded by 2⁻¹⁸⁹.
const ACC_T: f64 = neg_pow2(189);

/// Accurate direct branch, total relative error.
const EXP10M1_ACC_DIRECT_TOTAL: f64 = ACC_DIRECT_TOTAL + ACC_T;

/// eᵀ/|eᵀ − 1| on |x| ≥ 2⁻⁷, |T| ≥ 2⁻⁷·ln 10 = 0.01798…: decreasing in |T|
/// on each side, with 1/(1 − e^(−0.01798…)) = 56.1… at the switch.
const AMP_ACC: f64 = 57.0;

/// Accurate subtraction branch, total relative error: `exp10`'s accurate
/// total amplified, plus the subtraction's truncation of 2⁻¹⁹¹.
const EXP10M1_ACC_SUB_TOTAL: f64 = EXP10_ACCURATE_TOTAL * AMP_ACC + neg_pow2(191);

/// The accurate path's relative error before its one rounding, whichever
/// branch served.
const EXP10M1_ACCURATE_TOTAL: f64 = if EXP10M1_ACC_DIRECT_TOTAL > EXP10M1_ACC_SUB_TOTAL {
    EXP10M1_ACC_DIRECT_TOTAL
} else {
    EXP10M1_ACC_SUB_TOTAL
};
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const EXP10M1_ACCURATE_BUDGET_HOLDS: () =
    assert!(EXP10M1_ACCURATE_TOTAL * SUM_SLACK <= ACCURATE_TARGET);

/// The target suffices for the data: the deepest run on any range is 66
/// (the general range), needing the value within 2^−(54 + 66 + 1); the
/// search's 53 and the integers' 23 ask for less.
#[allow(
    dead_code,
    reason = "evaluated at compile time for its assertion; never read (Rust 1.88's \
              dead-code pass does not count uses inside `const _` items)"
)]
const EXP10M1_TARGET_COVERS_THE_DATA: () = assert!(ACCURATE_TARGET <= neg_pow2(54 + 66 + 1));

/// `10ˣ − 1`.
#[must_use]
pub const fn exp10m1(x: f64) -> f64 {
    let bits = x.to_bits();
    let abs = bits & 0x7FFF_FFFF_FFFF_FFFF;
    if abs > 0x7FF0_0000_0000_0000 {
        return f64::from_bits(0x7FF8_0000_0000_0000); // NaN -> canonical NaN
    }
    if abs == 0x7FF0_0000_0000_0000 {
        return if bits >> 63 == 1 { -1.0 } else { f64::INFINITY }; // -inf -> -1, +inf -> +inf
    }
    if abs == 0 {
        return x; // 10^±0 - 1 = ±0, sign kept
    }
    if x > t::EXP10M1_X_OVF {
        return f64::INFINITY;
    }
    if x <= t::EXP10M1_X_M1 {
        return -1.0; // 10^x < 2^-54
    }
    if let Some(v) = exp10m1_exact(bits, x) {
        return v;
    }
    // The tiny band, every subnormal result included, skips the fast path.
    if abs >= t::X_SCALE.to_bits()
        && let Some(d) = exp10m1_fast(x)
    {
        return d;
    }
    exp10m1_wide(x).to_f64()
}

/// The exact interception: `Some(RN(10ˣ − 1))` for integer x in [1, 22], one
/// IEEE subtraction of the exact double 10ˣ (module doc), else `None`. The
/// self-checks call this directly, so a skipped interception is caught even
/// where the general path agrees.
#[inline]
const fn exp10m1_exact(bits: u64, x: f64) -> Option<f64> {
    if x >= 1.0 && x <= 22.0 {
        // n = x truncated; the bits comparison keeps only integer x.
        let n = x as i64 as usize;
        if (n as f64).to_bits() == bits {
            return Some(t10::TEN_POW[n] - 1.0);
        }
    }
    None
}

/// The fast path: `Some` when the rounding test decides, else `None`.
#[inline]
const fn exp10m1_fast(x: f64) -> Option<f64> {
    match exp10m1_fast_dd(x) {
        Some(y) => round_dd(y, EXP10M1_FAST_REL),
        None => None,
    }
}

/// The fast kernel: 10ˣ − 1 as a double-double within `EXP10M1_FAST_REL`
/// relative, before the rounding test; `None` at the overflow edge
/// (m = 1024). Requires `X_SCALE` ≤ |x| and `X_M1` < x ≤ `X_OVF`.
#[inline]
const fn exp10m1_fast_dd(x: f64) -> Option<Dd> {
    let ax = if x < 0.0 { -x } else { x };
    if ax <= t::EXP10M1_X_SMALL {
        // t0 = x·ln 10 as a renormalized double-double (module doc).
        let (p, e) = two_product(x, t10::LN10_HI);
        let t0 = Dd::from_sum(p, e + x * t10::LN10_LO);
        let s = expm1_small_dd(t0.hi);
        return Some(s.add_f64(t0.lo + t0.lo * s.hi));
    }
    let (j, m, et) = exp10_reduced_dd(x);
    if m >= 1024 {
        return None; // the overflow edge: let the accurate path round it
    }
    Some(scaled_minus_one(j, m, et))
}

/// 10ˣ − 1 in the 192-bit number, before the final rounding, within
/// `EXP10M1_ACCURATE_TOTAL` relative.
#[inline]
const fn exp10m1_wide(x: f64) -> Wide {
    let abs = x.to_bits() & 0x7FFF_FFFF_FFFF_FFFF;
    if abs < DIRECT {
        return expm1_series_wide(Wide::from_f64(x).mul(t10::LN10_WIDE));
    }
    minus_one_wide(exp10_wide(x))
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
mod tests {
    use super::super::exp2m1_exp10m1_tables as t;
    use super::{exp10m1, exp10m1_exact, exp10m1_fast, exp10m1_fast_dd, exp10m1_wide};

    /// Every integer in [1, 22] is intercepted, and the interception agrees
    /// with the accurate kernel; one ulp to either side is not intercepted.
    /// The tie at 16 is named.
    #[test]
    fn exp10m1_exact_interceptions_agree_with_the_kernel() {
        for n in 1_i32..=22 {
            let x = f64::from(n);
            let taken = exp10m1_exact(x.to_bits(), x).expect("intercepted");
            let kernel = exp10m1_wide(x).to_f64();
            assert_eq!(taken.to_bits(), kernel.to_bits(), "exp10m1_exact({n})");
            assert_eq!(exp10m1(x).to_bits(), kernel.to_bits(), "exp10m1({n})");
            for nb in [x.to_bits() + 1, x.to_bits() - 1] {
                assert!(
                    exp10m1_exact(nb, f64::from_bits(nb)).is_none(),
                    "the neighbor of {n}"
                );
            }
        }
        // 10^16 - 1 is the midpoint of 10^16 - 2 and 10^16: to even, 10^16.
        assert_eq!(exp10m1(16.0).to_bits(), 1.0e16_f64.to_bits());
        assert_eq!(exp10m1(15.0).to_bits(), 999_999_999_999_999.0_f64.to_bits());
        assert!(exp10m1_exact(23.0_f64.to_bits(), 23.0).is_none());
    }

    /// The overflow edge: m = 1024 sends the input to the accurate path,
    /// which rounds finite at `X_OVF` and the function overflows just above.
    #[test]
    fn exp10m1_overflow_edge() {
        let x = t::EXP10M1_X_OVF;
        assert!(exp10m1_fast_dd(x).is_none(), "fast kernel at X_OVF");
        assert!(exp10m1(x).is_finite());
        assert_eq!(exp10m1(x).to_bits(), exp10m1_wide(x).to_f64().to_bits());
        assert_eq!(
            exp10m1(f64::from_bits(x.to_bits() + 1)).to_bits(),
            f64::INFINITY.to_bits()
        );
    }

    /// `X_SCALE`'s neighbors: from `X_SCALE` up the fast path agrees with the
    /// accurate path; below it the public function is the accurate path's
    /// rounding.
    #[test]
    fn exp10m1_scale_band_seam_on_both_paths() {
        let b = t::X_SCALE.to_bits();
        for i in 0..=64_u64 {
            for xb in [b - i, b + i] {
                for x in [f64::from_bits(xb), -f64::from_bits(xb)] {
                    let want = exp10m1_wide(x).to_f64();
                    if x.abs() >= t::X_SCALE {
                        let got = exp10m1_fast(x).expect("the tiny band never declines");
                        assert_eq!(got.to_bits(), want.to_bits(), "fast at {x:e}");
                    }
                    assert_eq!(exp10m1(x).to_bits(), want.to_bits(), "exp10m1({x:e})");
                }
            }
        }
    }

    /// The small-branch switch: the 64 doubles on each side of `X_SMALL`,
    /// both signs, through the fast kernel (where it accepts) and the
    /// accurate path.
    #[test]
    fn exp10m1_small_branch_seam_agrees() {
        let b = t::EXP10M1_X_SMALL.to_bits();
        for i in 0..=64_u64 {
            for xb in [b - i, b + i] {
                for x in [f64::from_bits(xb), -f64::from_bits(xb)] {
                    let want = exp10m1_wide(x).to_f64();
                    if let Some(got) = exp10m1_fast(x) {
                        assert_eq!(got.to_bits(), want.to_bits(), "fast at {x:e}");
                    }
                    assert_eq!(exp10m1(x).to_bits(), want.to_bits(), "exp10m1({x:e})");
                }
            }
        }
    }

    /// The accurate path alone on the hardest named inputs of every range:
    /// the deepest general cases, a subnormal result, and the searched
    /// range's cases from both signs and several binades.
    #[test]
    fn exp10m1_accurate_path_alone_decides_the_hard_cases() {
        // (x, correctly rounded result), from the oracle; the comments give
        // the run of identical bits after the rounding bit.
        const HARD: [(u64, u64); 10] = [
            (0xBFE1_416C_72A5_88A6, 0xBFE6_C13E_386E_97B0), // 66, the general maximum
            (0x3FF7_5F49_C6AD_3BAD, 0x403B_E41D_8FA6_65FA), // 64
            (0x0000_2CED_101D_BC14, 0x0000_6772_2D15_991C), // 55, a subnormal result
            (0x8000_2CED_101D_BC14, 0x8000_6772_2D15_991C), // its negation (odd symmetry)
            (0x396C_C7DE_530C_7CD0, 0x3980_9149_3875_8590), // 53, the searched range's deepest
            (0x0010_2531_CAAF_9730, 0x0022_9684_19E1_831F), // 50, its lowest whole binade
            (0x8010_2531_CAAF_9730, 0x8022_9684_19E1_831F), // its negation
            (0x9C60_2531_CAAF_9730, 0x9C72_9684_19E1_831F), // 50, a middle binade, x < 0
            (0xB8C0_7F0B_EAEB_0F58, 0xB8D2_FDF6_46F7_1C3B), // 50
            (0xB96F_F624_0E16_3024, 0xB982_6604_D56E_831A), // 43
        ];
        for (x, want) in HARD {
            let got = exp10m1_wide(f64::from_bits(x)).to_f64().to_bits();
            assert_eq!(got, want, "accurate path at {x:#018X}");
        }
    }

    /// The fast path against the accurate path wherever it accepts, on a
    /// seeded sample over the small branch, the cancellation zone, and the
    /// whole domain, and the decline fraction stays small.
    #[test]
    fn exp10m1_fast_path_agrees_with_the_accurate_path() {
        let mut state = 0x5EED_0000_0000_0058_u64;
        let mut next = move || {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            state.wrapping_mul(0x2545_F491_4F6C_DD1D)
        };
        let mut declined = 0_u32;
        let total = 49_152_u32;
        for i in 0..total {
            let r = next();
            #[allow(clippy::cast_precision_loss, reason = "a 53-bit draw converts exactly")]
            let u = (r >> 11) as f64 / 9_007_199_254_740_992.0;
            let x = match i % 3 {
                0 => {
                    #[allow(clippy::cast_possible_wrap, reason = "r % 950 < 2^10")]
                    let e = 960 - (r % 950) as i32;
                    let sign = if r & (1 << 20) == 0 { 1.0 } else { -1.0 };
                    sign * super::super::exp::pow2(-e) * (1.0 + u)
                }
                1 => (u - 0.5) * 0.1, // the cancellation zone
                _ => -16.25 + u * 324.5,
            };
            if x.abs() < t::X_SCALE || x <= t::EXP10M1_X_M1 || x > t::EXP10M1_X_OVF {
                continue;
            }
            if exp10m1_exact(x.to_bits(), x).is_some() {
                continue;
            }
            match exp10m1_fast(x) {
                Some(got) => {
                    let want = exp10m1_wide(x).to_f64();
                    assert_eq!(got.to_bits(), want.to_bits(), "at {x:e}");
                }
                None => declined += 1,
            }
        }
        assert!(
            declined * 16 < total,
            "the fast path declined {declined} of {total}"
        );
    }

    /// The fraction of each band's inputs that the fast path declines, so
    /// that reach the accurate path, on a seeded sample of 16,384 per band:
    /// each stays under a ceiling of 1/128 (the measured figures, about 0.3%,
    /// are in the installation record).
    #[test]
    fn exp10m1_accurate_path_fraction_per_band() {
        let mut state = 0x5EED_0000_0000_0F58_u64;
        let mut next = move || {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            state.wrapping_mul(0x2545_F491_4F6C_DD1D)
        };
        // (name, kind, lo, hi): kind 1 tiny, 2 small, 3 the seam, 0 uniform.
        let bands: [(&str, u8, f64, f64); 7] = [
            ("tiny, 2^-960 to 2^-60", 1, 0.0, 0.0),
            ("small, 2^-60 to 2^-12", 2, 0.0, 0.0),
            ("the small-branch seam", 3, 0.0, 0.0),
            ("the cancellation zone, |x| < 0.1", 0, -0.1, 0.1),
            ("moderate, (-16, 20)", 0, -16.0, 20.0),
            ("near overflow, (306, X_OVF)", 0, 306.0, 308.25),
            ("near -1, (X_M1, -12)", 0, -16.25, -12.0),
        ];
        for (band, kind, lo, hi) in bands {
            let n = 16_384_u32;
            let mut declined = 0_u32;
            for _ in 0..n {
                let r = next();
                #[allow(clippy::cast_precision_loss, reason = "a 53-bit draw converts exactly")]
                let u = (r >> 11) as f64 / 9_007_199_254_740_992.0;
                let sign = if r & 1 == 0 { 1.0 } else { -1.0 };
                #[allow(clippy::cast_possible_wrap, reason = "r % 900 < 2^10")]
                let x = if kind == 1 {
                    sign * super::super::exp::pow2(-60 - (r % 900) as i32) * (1.0 + u)
                } else if kind == 2 {
                    sign * super::super::exp::pow2(-12 - (r % 48) as i32) * (1.0 + u)
                } else if kind == 3 {
                    sign * t::EXP10M1_X_SMALL * (0.999 + 0.002 * u)
                } else {
                    lo + (hi - lo) * u
                };
                if exp10m1_exact(x.to_bits(), x).is_some() {
                    continue;
                }
                if exp10m1_fast(x).is_none() {
                    declined += 1;
                }
            }
            assert!(declined * 128 < n, "exp10m1: {band}: {declined} of {n}");
        }
    }

    /// Every input below `X_SCALE` takes the accurate path, subnormal results
    /// included: on 8,192 seeded inputs with magnitudes log-uniform from
    /// 2⁻¹⁰⁷⁴ to 2⁻¹⁰²², both signs, the public function is the accurate
    /// path's rounding. (The fast path would round these on the subnormal
    /// grid from a product that has already lost its low word.)
    #[test]
    fn exp10m1_subnormal_results_take_the_accurate_path() {
        let mut state = 0x5EED_0000_0000_1058_u64;
        let mut next = move || {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            state.wrapping_mul(0x2545_F491_4F6C_DD1D)
        };
        for _ in 0..8_192 {
            let r = next();
            let e = r % 52; // the binade's top bit position, 2^-1074 up
            let mant = next() & ((1_u64 << e) - 1);
            let bits = if e < 52 {
                (1_u64 << e) | mant
            } else {
                // a normal input: exponent field e - 51, random significand
                ((e - 51) << 52) | (next() & 0x000F_FFFF_FFFF_FFFF)
            };
            let x = f64::from_bits(bits | ((r >> 63) << 63));
            assert_eq!(
                exp10m1(x).to_bits(),
                exp10m1_wide(x).to_f64().to_bits(),
                "exp10m1({x:e})"
            );
        }
    }
}
