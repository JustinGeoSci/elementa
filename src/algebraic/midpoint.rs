// src/algebraic/midpoint.rs

//! The correctly rounded midpoint (x + y)/2, which never overflows.
//!
//! # The argument for correct rounding
//!
//! Halving needs no new machinery: each argument is placed in the exact
//! accumulator one bit lower than its own position. With x = M·2^e for
//! its raw significand M and raw exponent e >= −1074, x/2 is M·2^(e − 1)
//! with e − 1 >= −1075, far above the accumulator's unit 2^−2148, so the
//! placement at e + 2147 is exact and every shift is nonnegative (the
//! lowest is 1073). Both halves are
//! below 2^1023, so the accumulator holds (x + y)/2 **exactly**, deep inside
//! its bound, and `round_pack` rounds that exact value once: ties to even
//! through the exact sticky flag, subnormal widths, and the carry into the
//! smallest normal. Ties really occur, in the normal range
//! (`midpoint(1, 2^−53)` lies exactly halfway between 0.5 and
//! 0.5 + 2^−53) and in the subnormal range (`midpoint(2^−1074, 0)` is
//! 2^−1075, halfway between 0 and 2^−1074).
//!
//! **It never overflows.** |(x + y)/2| <= max(|x|, |y|) <= `MAX`, and
//! rounding to nearest cannot carry a value at most `MAX` past it, so
//! `midpoint(MAX, MAX) = MAX` with no intermediate overflow. The naive
//! `(x + y) * 0.5` is wrong only through that overflow, not through double
//! rounding: halving a normal value is exact, and a sum small enough to
//! halve into the subnormal range is a multiple of 2^−1074 below 2^−1021,
//! which is representable. The exact accumulator removes the overflow case
//! without any branch on magnitude, so there is no second path to prove.
//!
//! # Zeros and special values
//!
//! A nonzero exact value that rounds to zero keeps its sign, because
//! `round_pack` takes its sign from the accumulator:
//! `midpoint(−2^−1074, 0) = −0`. An exactly zero sum follows IEEE 754-2019
//! §6.3: two zeros of the same sign keep it, and every other exact zero sum
//! is +0, so only `midpoint(−0, −0)` is −0. The special cases are checked
//! in order — NaN, then opposite infinities, then a single infinity — so
//! every special input falls into exactly one rule. The two placements are
//! symmetric in x and y, and for x = y the accumulator holds x exactly, so
//! `midpoint(x, x) = x`.

use crate::primitives::exact::{Exact, round_pack};
use crate::primitives::repr::{CANONICAL_NAN, EXP_MASK, FRAC_MASK, SIGN_MASK, is_nan};

/// Places half of the nonzero finite value with these bits, exactly.
const fn add_half(acc: &mut Exact, bits: u64) {
    let field = (bits & EXP_MASK) >> 52;
    let frac = bits & FRAC_MASK;
    let (sig, raw_exp) = if field == 0 {
        (frac, -1074_i64)
    } else {
        #[allow(clippy::cast_possible_wrap)] // field <= 2046
        (frac | 1 << 52, field as i64 - 1075)
    };
    // One bit below the value's own placement (raw_exp + 2148): 1073..=3118.
    #[allow(
        clippy::cast_sign_loss,
        clippy::cast_possible_truncation,
        clippy::cast_lossless
    )]
    acc.add(bits & SIGN_MASK != 0, sig as u128, (raw_exp + 2147) as u32);
}

/// The midpoint (x + y)/2, correctly rounded, without overflow.
///
/// Any NaN argument gives the canonical NaN, as do infinities of opposite
/// signs; a single infinity, or the same infinity twice, gives that
/// infinity. Otherwise the result is the exact mean rounded once, to
/// nearest with ties to even. It never overflows, since the exact mean is
/// never larger in magnitude than the larger argument. A nonzero mean that
/// rounds to zero keeps its sign; an exactly zero sum gives +0, except
/// `midpoint(−0, −0)`, which gives −0 (IEEE 754-2019 §6.3, p. 50).
/// `midpoint(x, y)` equals `midpoint(y, x)` bit for bit, and
/// `midpoint(x, x)` is x for every finite x.
#[must_use]
pub const fn midpoint(x: f64, y: f64) -> f64 {
    let (xb, yb) = (x.to_bits(), y.to_bits());
    if is_nan(xb) || is_nan(yb) {
        return f64::from_bits(CANONICAL_NAN); // a NaN argument
    }
    let (xm, ym) = (xb & !SIGN_MASK, yb & !SIGN_MASK);
    if xm == EXP_MASK && ym == EXP_MASK && xb != yb {
        return f64::from_bits(CANONICAL_NAN); // +inf with -inf
    }
    if xm == EXP_MASK {
        return x;
    }
    if ym == EXP_MASK {
        return y;
    }
    let mut acc = Exact::zero();
    if xm != 0 {
        add_half(&mut acc, xb);
    }
    if ym != 0 {
        add_half(&mut acc, yb);
    }
    if acc.is_zero() {
        // IEEE 6.3: only two negative zeros keep the negative sign.
        if xb == SIGN_MASK && yb == SIGN_MASK {
            return -0.0;
        }
        return 0.0;
    }
    round_pack(&acc, 0)
}
