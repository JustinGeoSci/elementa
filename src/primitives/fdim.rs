// src/primitives/fdim.rs

//! The positive difference, correctly rounded.
//!
//! # The argument for correct rounding
//!
//! The comparison is numeric, so `x > y` is false for (+0, -0) and for
//! equal values generally, and every such pair returns +0 before any
//! arithmetic. Infinities are decided next: with x > y already known, an
//! infinite operand means the exact difference is +infinity — that covers
//! (+inf, finite), (finite, -inf) and (+inf, -inf).
//!
//! What remains is finite x > y. Both are placed in the exact accumulator
//! by raw significand and raw exponent (every placement exact; see the
//! accumulator's documentation), y with its sign flipped, so the
//! accumulator holds the exact difference x - y > 0 — a sum of two
//! doubles, far inside the accumulator's bound. `round_pack` then rounds
//! that exact value once, to nearest with ties to even, handling the
//! subnormal widths, the carry into the smallest normal, and the overflow
//! threshold (`fdim(MAX, -MAX)` = 2^1025 - 2^972 rounds to +infinity, and
//! `fdim(MAX, -2^970)` reaches +infinity through the rounding carry: it is
//! an exact tie between MAX, whose significand is odd, and 2^1024).
//!
//! No float arithmetic happens anywhere: one float comparison decides the
//! branch, and the difference itself is integer arithmetic.

use crate::primitives::exact::{Exact, round_pack};
use crate::primitives::repr::{CANONICAL_NAN, EXP_MASK, FRAC_MASK, SIGN_MASK, is_nan};

/// Places ±x's exact value into the accumulator by raw significand and raw
/// exponent; `negate` flips the sign (for subtraction). `x` must be finite.
const fn place(acc: &mut Exact, x: f64, negate: bool) {
    let bits = x.to_bits();
    let field = (bits & EXP_MASK) >> 52;
    let frac = bits & FRAC_MASK;
    let (sig, raw_exponent) = if field == 0 {
        (frac, -1074_i64) // subnormal: no implicit bit, fixed exponent
    } else {
        #[allow(clippy::cast_possible_wrap)] // field <= 2046 here
        (frac | 1 << 52, field as i64 - 1075)
    };
    let neg = (bits & SIGN_MASK != 0) ^ negate;
    // The least significant accumulator bit has weight 2^-2148 and the raw
    // exponent is >= -1074, so the shift is >= 1074: always nonnegative.
    #[allow(
        clippy::cast_sign_loss,
        clippy::cast_possible_truncation,
        clippy::cast_lossless
    )]
    // The shift is 1074..=3119; u128::from is not const, so the widening is a cast.
    acc.add(neg, sig as u128, (raw_exponent + 2148) as u32);
}

/// The positive difference: the correctly rounded x − y when x > y, and +0
/// otherwise.
///
/// This is C23's `fdim` (N3220 §7.12.12.1, pp. 269-270; Annex F.10.9.1
/// adds no further requirements): NaN in, canonical NaN out; x ≤ y —
/// numerically, so (+0, −0) and equal infinities count as equal — gives
/// +0; and x > y gives x − y, rounded once to nearest, ties to even, with
/// overflow to +∞ per IEEE 754-2019 §4.3.1 (p. 27). The result is never
/// negative: −0 cannot occur, because the subtraction path requires x > y.
#[must_use]
pub const fn fdim(x: f64, y: f64) -> f64 {
    if is_nan(x.to_bits()) || is_nan(y.to_bits()) {
        return f64::from_bits(CANONICAL_NAN);
    }
    // NaN is already gone, so "not greater" is exactly x <= y, and the
    // comparison is numeric: (+0, -0) and equal values land here.
    if x <= y {
        return 0.0;
    }
    if x.is_infinite() || y.is_infinite() {
        return f64::INFINITY; // x > y with an infinite operand
    }
    let mut acc = Exact::zero();
    place(&mut acc, x, false);
    place(&mut acc, y, true);
    round_pack(&acc, 0)
}
