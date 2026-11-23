// src/algebraic/eft.rs

//! Error-free transformations: the exact sum and product of two doubles,
//! each returned as a rounded head and an exact error term.
//!
//! These three functions are the ground the whole tier stands on: every
//! double-double operation and every fast-path error budget reduces to
//! them. Each is exact (head + error equals the true sum or product as
//! real numbers) under preconditions that every caller in this crate
//! proves at its call site, never checks at run time:
//!
//! - [`two_sum`] and [`fast_two_sum`] are exact whenever the sum does not
//!   overflow. A subnormal rounded sum is still exact: the true sum is then
//!   a multiple of 2⁻¹⁰⁷⁴ below 2⁻¹⁰²², which is representable, so the
//!   error term is zero.
//! - [`fast_two_sum`] additionally requires |a| ≥ |b| or a = 0. When it is
//!   violated, bits of `a` can be absorbed below `b`'s rounding point and
//!   the recovered error mixes both operands' contributions.
//! - [`two_product`] is exact when the split constant's product (2²⁷ + 1)·a
//!   does not overflow (|a|, |b| below about 2⁹⁹⁵), the product is finite,
//!   and the product's magnitude is at least about 2⁻⁹⁶⁹, so that every
//!   partial product lies on a representable granule. In the
//!   transcendental tier, operands are reduced arguments and table entries
//!   of magnitude between about 2⁻⁶⁰ and 2¹⁰, so both conditions hold with
//!   orders of magnitude to spare; `hypot` and `fma` derive their own
//!   windows. Each caller states its range.
//!
//! No fused multiply-add appears anywhere: the split-based product is exact
//! with plain multiplication, addition, and subtraction, so these functions
//! return the same bits on every target by construction.
//!
//! The algorithms are the classical error-free transformations: Knuth's
//! two-sum, Dekker's fast two-sum, and Dekker's product over Veltkamp's
//! split, as given in the Handbook of Floating-Point Arithmetic (Muller et
//! al., 2010) as Algorithm 4.4 (p. 130), Algorithm 4.3 (p. 126), and
//! Algorithm 4.7 (p. 135). The code used here comes from the expansion module
//! of `arithmetica`, a crate published by this crate's same author and under
//! the same license.The only change is that the fast two-sum's debug assertion
//! is replaced by a precondition proven at every call site.

// ===========================================================================
// two_sum
// ===========================================================================

/// The exact sum of two doubles: `(s, e)` with s = fl(a + b) and
/// s + e = a + b as real numbers.
///
/// After s is formed, `bv = s - a` recovers the part of `b` that survived
/// into s, so `b - bv` is the part rounding kept out; symmetrically,
/// `a - (s - bv)` recovers what was lost from `a`. Their sum is the exact
/// rounding error. Six operations, valid for **any** relative magnitudes.
///
/// Exact whenever a + b does not overflow; every caller in this tier works
/// on values far inside the finite range and says so where it calls.
#[inline]
pub(crate) const fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let bv = s - a;
    let e = (a - (s - bv)) + (b - bv);
    (s, e)
}

// ===========================================================================
// fast_two_sum
// ===========================================================================

/// The exact sum of two doubles in four operations: `(s, e)` with
/// s = fl(a + b) and s + e = a + b as real numbers.
///
/// **Precondition, proven at every call site:** |a| ≥ |b|, or a = 0. There
/// is no run-time check in any build: a checked precondition would be a
/// panic path, and this crate's functions never panic. Each caller's
/// rustdoc states why its arguments satisfy it (a table head against a
/// correction term, a sum head against a smaller error, and so on).
///
/// Exactness is as for [`two_sum`]: whenever the sum does not overflow.
#[inline]
pub(crate) const fn fast_two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let e = b - (s - a);
    (s, e)
}

// ===========================================================================
// two_product
// ===========================================================================

/// Veltkamp's split: `a = hi + lo` exactly, each part with at most 26
/// significand bits (the sign of `lo` carries what would be the 27th), so
/// that products of parts are exact. Exact for |a| below about 2⁹⁹⁵, which
/// every caller's operand range guarantees.
#[inline]
const fn split(a: f64) -> (f64, f64) {
    let c = 134_217_729.0_f64 * a; // 2^27 + 1, the binary64 splitter
    let hi = c - (c - a);
    (hi, a - hi)
}

/// The exact product of two doubles: `(p, e)` with p = fl(a·b) and
/// p + e = a·b as real numbers.
///
/// Both operands are split; the four partial products are exact because
/// each factor has at most 26 bits, and the leading partial product cancels
/// against `p`, leaving a representable residual. No fused multiply-add is
/// involved, so the result is the same on every target.
///
/// **Preconditions, proven at every call site:** |a| and |b| below about
/// 2⁹⁹⁵ (the split), the product finite, and the product's magnitude at
/// least about 2⁻⁹⁶⁹ (every partial product on a representable granule).
#[inline]
pub(crate) const fn two_product(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    let (a_hi, a_lo) = split(a);
    let (b_hi, b_lo) = split(b);
    let e = ((a_hi * b_hi - p) + a_hi * b_lo + a_lo * b_hi) + a_lo * b_lo;
    (p, e)
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
mod tests {
    use super::{fast_two_sum, two_product, two_sum};
    use crate::primitives::exact::Exact;

    /// 2^k as a double, by exponent-field construction (k in -1074..=1023).
    fn pow2(k: i64) -> f64 {
        if k >= -1022 {
            f64::from_bits(u64::try_from(k + 1023).expect("field") << 52)
        } else {
            f64::from_bits(1 << u64::try_from(k + 1074).expect("shift"))
        }
    }

    /// Whether a + b − s − e is exactly zero, decided in the crate's
    /// exact accumulator (`primitives::exact`, whose sums of doubles are exact): the
    /// transformation was error-free exactly when it is.
    #[allow(
        clippy::many_single_char_names,
        reason = "a, b, s, e: two-sum operands and results"
    )]
    fn sum_is_exact(a: f64, b: f64, s: f64, e: f64) -> bool {
        let mut acc = Exact::zero();
        acc.add_f64(a, false);
        acc.add_f64(b, false);
        acc.add_f64(s, true);
        acc.add_f64(e, true);
        acc.is_zero()
    }

    #[test]
    fn eft_two_sum_is_exact_across_magnitudes() {
        let cases = [
            (1.0, pow2(-60)),
            (pow2(40), -1.0),
            (1.5, 1.5 + pow2(-52)),
            (-3.0, pow2(-30) + pow2(-52)),
            (pow2(-30), 1.0), // the small operand first: any order is valid
        ];
        for (a, b) in cases {
            let (s, e) = two_sum(a, b);
            assert!(sum_is_exact(a, b, s, e), "two_sum({a:e}, {b:e})");
        }
    }

    #[test]
    fn eft_fast_two_sum_matches_two_sum_on_ordered_pairs() {
        let cases = [
            (1.0, pow2(-60)),
            (pow2(40), -1.0),
            (-2.0, 1.0 - pow2(-52)),
            (0.0, 123.456),
        ];
        for (a, b) in cases {
            assert!(
                a == 0.0 || b.abs() <= a.abs(),
                "the case list keeps the precondition"
            );
            let (s, e) = fast_two_sum(a, b);
            assert!(sum_is_exact(a, b, s, e), "fast_two_sum({a:e}, {b:e})");
            let (s2, e2) = two_sum(a, b);
            assert_eq!(
                (s.to_bits(), e.to_bits()),
                (s2.to_bits(), e2.to_bits()),
                "({a:e}, {b:e})"
            );
        }
    }

    #[test]
    fn eft_two_product_error_is_the_exact_residual() {
        // Pairs whose exact product needs more than 53 bits; the residual
        // identity a·b − p = e is checked in the exact accumulator.
        let cases = [
            (1.0 + pow2(-30), 1.0 + pow2(-29)),
            (1.0 / 3.0, 3.0),
            (pow2(-35) * 1.234_567_890_123_456_7, 1.999_999_999_999_999_8),
            (-0.671_432_190_559_945_3, 0.007_812_5),
        ];
        for (a, b) in cases {
            assert_product_residual_exact(a, b);
        }
    }

    #[test]
    fn eft_two_product_is_exact_on_dense_significands() {
        // Random pairs with dense 53-bit significands in [1, 2): the
        // splitter must put each half within 26 bits, or a partial product
        // needs more than 53 bits and rounds, breaking the residual
        // identity. The fixed cases above can survive a wrong splitter by
        // luck; a thousand dense pairs cannot.
        let mut state = 0x5EED_0000_0000_0002_u64;
        let mut next = move || {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            state.wrapping_mul(0x2545_F491_4F6C_DD1D)
        };
        for _ in 0..1000 {
            let a = f64::from_bits(0x3FF0_0000_0000_0000 | (next() & 0x000F_FFFF_FFFF_FFFF));
            let b = f64::from_bits(0x3FF0_0000_0000_0000 | (next() & 0x000F_FFFF_FFFF_FFFF));
            assert_product_residual_exact(a, b);
        }
    }

    /// Checks a·b − p − e = 0 exactly, in the exact accumulator (the
    /// product a·b goes in as one exact term).
    fn assert_product_residual_exact(a: f64, b: f64) {
        let (p, e) = two_product(a, b);
        let mut acc = Exact::zero();
        acc.add_product(a, b, false);
        acc.add_f64(p, true);
        acc.add_f64(e, true);
        assert!(acc.is_zero(), "two_product({a:e}, {b:e})");
    }
}
