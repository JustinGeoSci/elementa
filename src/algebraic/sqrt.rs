// src/algebraic/sqrt.rs

//! Correctly rounded square root, computed with an exact integer square
//! root and no floating-point arithmetic.
//!
//! # The argument for correct rounding
//!
//! A positive finite input is decomposed exactly as x = M·2^e with
//! 2^52 ≤ M < 2^53 (`repr::normalize`; subnormals arrive in the same form
//! with e down to −1126). If e is odd, M is doubled and e decremented, so e
//! is even and 2^52 ≤ M < 2^54. Then N = M·2^54 satisfies
//! 2^106 ≤ N < 2^108, which fits in `u128`, and q = ⌊√N⌋ is exact by
//! `u128::isqrt`'s specification, with 2^53 ≤ q < 2^54: exactly the 53
//! result bits plus one guard bit.
//!
//! **The guard bit alone decides the rounding.** Write √N = q + f with
//! 0 ≤ f < 1. The value to round is √N / 2 = ⌊q/2⌋ + (g + f)/2, where
//! g = q & 1. If g = 0 the fraction is f/2 < 1/2: round down. If g = 1 the
//! fraction is (1 + f)/2 ≥ 1/2, with equality only if f = 0, that is,
//! N = q² with q odd.
//!
//! **Ties are impossible.** N = M·2^54 is divisible by 2^54. If N = q²,
//! then q² is even, so q is even — contradicting q odd. So when g = 1 the
//! fraction is strictly above 1/2, rounding up is exactly round-to-nearest,
//! and the "even" part of round-to-nearest-even never applies.
//!
//! **No carry: sig = (q >> 1) + g < 2^53 always.** If e was even,
//! M < 2^53, so N < 2^107 and q ≤ ⌊2^53.5⌋, giving sig < 2^53. If e was
//! odd, M = 2M₀ is even and at most 2^54 − 2, so
//! N ≤ 2^108 − 2^55 < (2^54 − 1)², giving q ≤ 2^54 − 2 and sig ≤ 2^53 − 1
//! whether q is even or odd. The result never rounds up to the next power
//! of two, so the carry branch a naive rounding step would need is
//! unreachable and is not written.
//!
//! **The result is always normal.** sig ≥ 2^52 because q ≥ 2^53, and the
//! result exponent (e − 52)/2 — an exact integer, since e is even — ranges
//! from (−1126 − 52)/2 = −589 for √2^−1074 = 2^−537 up to (970 − 52)/2 =
//! 459 for √`MAX`, both far inside the normal exponent range [−1074, 971]
//! of a significand in [2^52, 2^53). Composition is therefore a bare
//! bit-field assembly with no subnormal or overflow path.
//!
//! The exponent check at x = 1: M = 2^52, e = −52, N = 2^106, q = 2^53,
//! sig = 2^52, exponent (e − 52)/2 = −52, and 2^52·2^−52 = 1.
//!
//! The prelude reads bits only — the sign bit and exponent field decide
//! NaN, infinities, zeros and negatives — so −0 is caught by its sign bit
//! as a zero, never as a negative number, and no float comparison can
//! quiet a signaling NaN on the way.

use crate::primitives::repr::{CANONICAL_NAN, EXP_MASK, FRAC_MASK, SIGN_MASK, is_nan, normalize};

// ===========================================================================
// sqrt
// ===========================================================================

/// The square root, correctly rounded in round-to-nearest-even.
///
/// This is IEEE 754-2019 `squareRoot` (§5.4.1, p. 33): correctly rounded
/// for every positive finite input, `sqrt(±0)` is ±0 — the sign of −0 is
/// kept, per §6.3 (p. 50) — and `sqrt(+∞)` is +∞ (N3220 F.10.4.10,
/// p. 532). Any negative input, −∞ and negative subnormals included, is
/// invalid (IEEE §7.2(g), p. 52) and returns the canonical NaN, as does any
/// NaN input (the crate's canonical quiet NaN). C23's `sqrt` is
/// §7.12.7.10 (N3220, p. 259).
///
/// Ties cannot occur (see the module documentation), so the correctly
/// rounded result is decided by one guard bit from an exact integer square
/// root, and every nonzero finite result is a normal number.
#[must_use]
#[doc(alias = "squareRoot")]
pub const fn sqrt(x: f64) -> f64 {
    let bits = x.to_bits();
    if is_nan(bits) {
        return f64::from_bits(CANONICAL_NAN); // every NaN input is canonicalized
    }
    if bits & !SIGN_MASK == 0 {
        return x; // ±0 pass through with their sign (IEEE §5.4.1, §6.3)
    }
    if bits & SIGN_MASK != 0 {
        return f64::from_bits(CANONICAL_NAN); // negative, −∞ included
    }
    if bits == EXP_MASK {
        return x; // +∞
    }
    let (mant, exponent) = normalize(bits);
    // Make the exponent even: x = M·2^e with 2^52 ≤ M < 2^54 afterward.
    let (mant, exponent) = if exponent & 1 != 0 {
        (mant << 1, exponent - 1)
    } else {
        (mant, exponent)
    };
    let radicand = (mant as u128) << 54;
    let root = radicand.isqrt(); // exact ⌊√N⌋; 2^53 ≤ root < 2^54 (module docs)
    #[allow(clippy::cast_possible_truncation)] // root < 2^54 fits u64
    let root = root as u64;
    let sig = (root >> 1) + (root & 1); // guard-bit rounding; no tie, no carry
    let result_exponent = (exponent - 52) / 2; // exact: the exponent is even
    #[allow(clippy::cast_sign_loss)] // ≥ −589 + 1075, so the field is positive
    let field = (result_exponent + 1075) as u64;
    f64::from_bits((field << 52) | (sig & FRAC_MASK))
}
