// src/primitives/round.rs

//! Rounding to integer: `floor`, `ceil`, `trunc`, `round`, `roundeven`.
//!
//! All five are IEEE 754-2019 roundToIntegral operations (§5.9, listed in
//! §5.3.1), computed on the bits. Each result is **exact**: truncation
//! clears fraction bits of an existing double, and rounding up in magnitude
//! adds one unit in the units place, whose carry stays far below overflow.
//! Signs are never touched, so zeros keep their sign per §6.3 — for example
//! `ceil(-0.5) == -0.0`.
//!
//! # The shared shape
//!
//! For |x| ≥ 1 with biased exponent E:
//! - **E ≥ 1075:** the least significant stored bit has weight ≥ 1, so x is
//!   already an integer and is returned unchanged. E = 1074 (|x| in
//!   [2^51, 2^52)) is the last exponent with a fraction bit: the half bit
//!   is bit 0, so values like 2^52 − 0.5 go through the general path.
//!   (E ≥ 1075 versus E ≥ 1076 is an equivalent choice: at E = 1075 the
//!   general path's fraction mask is empty and returns x unchanged. The
//!   early return is kept for the zero-width shift, not for correctness —
//!   do not "fix" it to 1076.)
//! - **General path:** sh = 1075 − E ∈ [1, 52] fraction bits lie below the
//!   units place. Clearing them truncates the magnitude toward zero,
//!   exactly. Rounding away from zero adds `1 << sh`; a significand
//!   overflow carries into the exponent field and lands on the next power
//!   of two, the same carry argument as `ldexp`'s step into the smallest
//!   normal. No overflow to ∞ is possible: any x below 2^52 rounds to at
//!   most 2^52.
//! - **Parity for `roundeven`** comes from the full significand
//!   `M = 2^52 | F`, not the stored bits: at E = 1023 the units bit is the
//!   implicit 1, which F does not store. (The stored bits would happen to
//!   agree at that exponent; the proof must not lean on the coincidence.)
//!
//! For |x| < 1 (E ≤ 1022, subnormals included) the integer part is zero and
//! each mode picks among 0 and ±1 directly; |x| ≥ ½ is `E == 1022`, and
//! |x| > ½ is `E == 1022` with a nonzero fraction.

use crate::primitives::repr::{
    CANONICAL_NAN, EXP_MASK, FRAC_MASK, IMPLICIT_BIT, SIGN_MASK, biased_exp, is_nan,
};

// ===========================================================================
// Shared pieces
// ===========================================================================

/// Dispatch outcome of the shared prelude: either an early result or the
/// biased exponent of a finite, nonzero input.
enum Prelude {
    /// The function returns this value unchanged.
    Done(f64),
    /// Finite and nonzero; the biased exponent field.
    Finite(u64),
}

/// NaN, ±0, ±∞ and already-integer handling shared by all five functions.
#[inline]
const fn prelude(x: f64) -> Prelude {
    let bits = x.to_bits();
    if is_nan(bits) {
        return Prelude::Done(f64::from_bits(CANONICAL_NAN));
    }
    let magnitude = bits & !SIGN_MASK;
    if magnitude == 0 || magnitude == EXP_MASK {
        return Prelude::Done(x); // ±0 and ±∞ map to themselves (§5.9)
    }
    let e_field = biased_exp(bits);
    if e_field >= 1075 {
        return Prelude::Done(x); // |x| ≥ 2^52: every such double is an integer
    }
    Prelude::Finite(e_field)
}

/// ±1 with the sign of `bits`.
#[inline]
const fn one_with_sign(bits: u64) -> f64 {
    f64::from_bits((bits & SIGN_MASK) | 0x3FF0_0000_0000_0000)
}

/// ±0 with the sign of `bits`.
#[inline]
const fn zero_with_sign(bits: u64) -> f64 {
    f64::from_bits(bits & SIGN_MASK)
}

/// The general path for 1 ≤ |x| < 2^52: truncate the magnitude, then add
/// one unit in the units place when `up` says so. Exact in both halves: the
/// truncation clears bits of an existing double, and the increment's carry
/// ripples into the exponent field exactly at binade boundaries.
#[inline]
const fn apply(bits: u64, sh: u64, up: bool) -> f64 {
    let frac_mask = (1_u64 << sh) - 1;
    let truncated = (bits & !SIGN_MASK) & !frac_mask;
    let magnitude = if up { truncated + (1 << sh) } else { truncated };
    f64::from_bits((bits & SIGN_MASK) | magnitude)
}

// ===========================================================================
// The five functions
// ===========================================================================

/// Rounds toward −∞, exact.
///
/// IEEE 754-2019 `roundToIntegralTowardNegative` (§5.9, p. 41); C23 `floor`
/// (N3220 §7.12.9.2, p. 261; Annex F.10.6.2, p. 533). Toward −∞ means the
/// magnitude rounds down for positive x and up for negative x. Results take
/// the operand's sign (§6.3, p. 50): `floor` of x in (−1, 0) is −1, but
/// `floor(−0.0)` is −0. NaN gives the canonical NaN.
#[must_use]
#[inline]
pub const fn floor(x: f64) -> f64 {
    let e_field = match prelude(x) {
        Prelude::Done(r) => return r,
        Prelude::Finite(e) => e,
    };
    let bits = x.to_bits();
    let negative = bits & SIGN_MASK != 0;
    if e_field <= 1022 {
        // 0 < |x| < 1: −1 for negative x, +0 for positive.
        return if negative { -1.0 } else { zero_with_sign(bits) };
    }
    let sh = 1075 - e_field;
    let has_fraction = bits & ((1_u64 << sh) - 1) != 0;
    apply(bits, sh, negative && has_fraction)
}

/// Rounds toward +∞, exact.
///
/// IEEE 754-2019 `roundToIntegralTowardPositive` (§5.9, p. 41); C23 `ceil`
/// (N3220 §7.12.9.1, p. 261; Annex F.10.6.1, pp. 532–533). The mirror of
/// [`floor`]: the magnitude rounds up for positive x and down for negative
/// x, and the sign is kept, so `ceil` of x in (−1, 0) is −0 — a negative
/// zero, per §6.3. NaN gives the canonical NaN.
#[must_use]
#[inline]
pub const fn ceil(x: f64) -> f64 {
    let e_field = match prelude(x) {
        Prelude::Done(r) => return r,
        Prelude::Finite(e) => e,
    };
    let bits = x.to_bits();
    let negative = bits & SIGN_MASK != 0;
    if e_field <= 1022 {
        // 0 < |x| < 1: +1 for positive x, −0 for negative.
        return if negative { zero_with_sign(bits) } else { 1.0 };
    }
    let sh = 1075 - e_field;
    let has_fraction = bits & ((1_u64 << sh) - 1) != 0;
    apply(bits, sh, !negative && has_fraction)
}

/// Rounds toward zero, exact.
///
/// IEEE 754-2019 `roundToIntegralTowardZero` (§5.9, p. 41); C23 `trunc`
/// (N3220 §7.12.9.9, p. 264; Annex F.10.6.9, p. 534). Truncation never
/// rounds up, so it only ever clears fraction bits; `trunc` of any x in
/// (−1, 1) is a zero of x's sign. NaN gives the canonical NaN.
#[must_use]
#[inline]
pub const fn trunc(x: f64) -> f64 {
    let e_field = match prelude(x) {
        Prelude::Done(r) => return r,
        Prelude::Finite(e) => e,
    };
    let bits = x.to_bits();
    if e_field <= 1022 {
        return zero_with_sign(bits);
    }
    apply(bits, 1075 - e_field, false)
}

/// Rounds to the nearest integer, ties away from zero, exact.
///
/// IEEE 754-2019 `roundToIntegralTiesToAway` (§5.9, p. 41); C23 `round`
/// (N3220 §7.12.9.6, pp. 262–263; Annex F.10.6.6, pp. 533–534). Halfway
/// magnitudes round up — away from zero — so `round(2.5) == 3.0` and
/// `round(-2.5) == -3.0`. The comparison is on the exact fraction bits, so
/// the largest double below 0.5 rounds to +0 (an `x + 0.5` reformulation
/// would round it to 1 through its addition's own rounding). NaN gives the
/// canonical NaN.
#[must_use]
#[inline]
pub const fn round(x: f64) -> f64 {
    let e_field = match prelude(x) {
        Prelude::Done(r) => return r,
        Prelude::Finite(e) => e,
    };
    let bits = x.to_bits();
    if e_field <= 1022 {
        // |x| ≥ 1/2 exactly when E = 1022; the tie at |x| = 1/2 goes away
        // from zero, to ±1.
        return if e_field == 1022 {
            one_with_sign(bits)
        } else {
            zero_with_sign(bits)
        };
    }
    let sh = 1075 - e_field;
    let frac = bits & ((1_u64 << sh) - 1);
    apply(bits, sh, frac >= 1 << (sh - 1))
}

/// Rounds to the nearest integer, ties to even, exact.
///
/// IEEE 754-2019 `roundToIntegralTiesToEven` (§5.9, p. 41); C23 `roundeven`
/// (N3220 §7.12.9.8, pp. 263–264; Annex F.10.6.8, p. 534). A halfway
/// magnitude rounds to the neighbor whose integer part is even, so
/// `roundeven(2.5) == 2.0` and `roundeven(0.5) == 0.0` (the integer part 0
/// is even). The parity bit is read from the full significand `2^52 | F`,
/// because at the first binade the units bit is the implicit 1 that the
/// stored fraction does not contain. NaN gives the canonical NaN.
#[must_use]
#[doc(alias = "round_ties_even")]
#[inline]
pub const fn roundeven(x: f64) -> f64 {
    let e_field = match prelude(x) {
        Prelude::Done(r) => return r,
        Prelude::Finite(e) => e,
    };
    let bits = x.to_bits();
    if e_field <= 1022 {
        // The only tie below 1 is |x| = 1/2, whose integer part 0 is even:
        // only |x| strictly above 1/2 rounds to ±1.
        let above_half = e_field == 1022 && bits & FRAC_MASK != 0;
        return if above_half {
            one_with_sign(bits)
        } else {
            zero_with_sign(bits)
        };
    }
    let sh = 1075 - e_field;
    let frac = bits & ((1_u64 << sh) - 1);
    let half = 1 << (sh - 1);
    let odd = (IMPLICIT_BIT | (bits & FRAC_MASK)) >> sh & 1 == 1;
    apply(bits, sh, frac > half || (frac == half && odd))
}
