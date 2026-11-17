// src/algebraic/rsqrt.rs

//! The correctly rounded reciprocal square root, 1/√x.
//!
//! # The argument for correct rounding
//!
//! A positive finite x is decoded to M·2^e with 2^52 <= M < 2^53
//! (subnormals shifted up); when e is odd, M doubles and e drops by one,
//! so e is even and 2^52 <= M < 2^54. The parity is read from the biased
//! value e + 1126, which is never negative, so the remainder operator
//! never sees a negative operand. Then, with e/2 an exact integer,
//!
//! 1/√x = 2^(−e/2)/√M = √(2^162/M) · 2^(−81 − e/2).
//!
//! The 256-bit integer divides 2^162 by M exactly (long division by one
//! limb), giving D = ⌊2^162/M⌋ and the remainder r. Since
//! 2^108 < 2^162/M <= 2^110, D fits a `u128`, and q = ⌊√D⌋ from
//! `u128::isqrt` equals ⌊√(2^162/M)⌋ by the identity ⌊√⌊y⌋⌋ = ⌊√y⌋.
//! q has 55 bits, or 56 when q = 2^55: 53 result bits, a guard bit and
//! one more.
//!
//! The sticky flag is exactly "the root is not an integer": if r ≠ 0, then
//! 2^162/M lies strictly between D and D + 1, and q² <= D < D + 1 <=
//! (q + 1)²; if r = 0 and D ≠ q², the same holds; if both are zero, the
//! root is exactly q. `round_parts` then performs the one rounding.
//!
//! # No ties, and exactly one exact case
//!
//! An exact result needs r = 0, so M must divide 2^162: M is 2^52 or
//! 2^53. M = 2^53 gives D = 2^109, which is not a square, so the sticky
//! flag is set. Only M = 2^52 — x an exact power of four — gives q = 2^55
//! exactly, a power of two that needs no rounding. Every other result has
//! the sticky flag set, so `round_parts`' tie branch is never reached from
//! here. The code passes the exact flag anyway, so correctness does not
//! rest on this argument; it only explains why that branch is unreachable.
//!
//! # Range
//!
//! For positive finite x, 1/√x runs from 2^537 at the smallest subnormal
//! down to just above 2^−512 at `MAX` (which rounds up to exactly
//! 2^−512): always normal and finite, so `round_parts`' subnormal and
//! overflow branches are never reached either.

use crate::algebraic::u256::U256;
use crate::primitives::exact::round_parts;
use crate::primitives::repr::{CANONICAL_NAN, EXP_MASK, FRAC_MASK, SIGN_MASK, is_nan};

/// The even power of two divided by the significand: 2^SCALE / M lies in
/// (2^(SCALE−54), 2^(SCALE−52)], so its integer root has SCALE/2 − 26 or
/// −27 bits. 162 gives 55 or 56: the 53 result bits, a guard bit and one
/// more. The result exponent is −SCALE/2 − e/2.
const SCALE: u32 = 162;

/// The correctly rounded reciprocal square root 1/√x: IEEE 754-2019's
/// `rSqrt` (§9.2, pp. 58–60) and C23's `rsqrt` (N3220 §7.12.7.9,
/// pp. 258–259).
///
/// Special values follow IEEE §9.2.1 (p. 62) and N3220 F.10.4.9 (p. 532):
/// `rsqrt(+0)` is +∞, `rsqrt(−0)` is −∞, `rsqrt(+∞)` is +0, and any
/// negative x other than −0 — −∞ and negative subnormals included — gives
/// the canonical NaN, as does any NaN input. Every result for a positive
/// finite input is normal.
#[doc(alias = "rSqrt")]
#[must_use]
pub const fn rsqrt(x: f64) -> f64 {
    let xb = x.to_bits();
    if is_nan(xb) {
        return f64::from_bits(CANONICAL_NAN); // a NaN input
    }
    if xb & !SIGN_MASK == 0 {
        // rSqrt(+-0) is +-inf: the zero's sign carries over.
        return f64::from_bits((xb & SIGN_MASK) | EXP_MASK);
    }
    if xb & SIGN_MASK != 0 {
        return f64::from_bits(CANONICAL_NAN); // negative, -inf included
    }
    if xb == EXP_MASK {
        return 0.0; // rSqrt(+inf) is +0
    }
    let field = (xb & EXP_MASK) >> 52;
    let frac = xb & FRAC_MASK;
    // Normalized decode: x = M·2^e with 2^52 <= M < 2^53.
    let (mut sig, mut exp) = if field == 0 {
        let shift = 52 - frac.ilog2();
        #[allow(clippy::cast_lossless)] // u32 to i64, exact
        (frac << shift, -1074 - shift as i64)
    } else {
        #[allow(clippy::cast_possible_wrap)] // field <= 2046
        (frac | 1 << 52, field as i64 - 1075)
    };
    // Make e even, testing parity on the nonnegative biased exponent
    // (e >= -1126, and 1126 is even, so the parity is unchanged).
    if (exp + 1126) % 2 == 1 {
        sig <<= 1;
        exp -= 1;
    }
    let (quotient, rem) = U256::div_rem_u64(&U256::pow2(SCALE), sig);
    let dq = quotient.to_u128(); // D = floor(2^162 / M), at most 2^110
    let root = dq.isqrt(); // q = floor(sqrt(D)), 2^54 < q <= 2^55
    let sticky = rem != 0 || dq != root * root;
    #[allow(clippy::cast_lossless)] // u32 to i64, exact
    let scale_half = (SCALE / 2) as i64;
    round_parts(root, -scale_half - exp / 2, sticky)
}
