// src/algebraic/root.rs

//! The square-root extraction: the correctly rounded square root of the
//! accumulator's exact value. Private to the crate.
//!
//! # The argument
//!
//! The accumulator holds V = S·2^-2148 with S a nonnegative integer, so
//! √V = √S · 2^-1074. The extraction brings S to a 128-bit window W whose
//! top bit sits at position 110 or 111, by shifting an **even** number of
//! bits 2j. That multiplies or divides by 4^j, which moves the square root
//! by exactly 2^j:
//!
//! - **Left shift (S small):** W = S·4^j, exact, nothing shifted out.
//! - **Right shift (S large):** W = ⌊S/4^j⌋ from the accumulator's
//!   `window`, whose sticky flag records whether any shifted-out bit was
//!   set. Since ⌊√⌊y⌋⌋ = ⌊√y⌋ for every real y ≥ 0, the floor taken by
//!   the shift cannot change the integer square root.
//!
//! Either way q = ⌊√S / 2^j⌋, computed exactly by `u128::isqrt`, with
//! W in [2^110, 2^112), so q is in [2^55, 2^56): 53 result bits, a guard
//! bit, and one more below it. q² ≤ W < 2^112 fits `u128`.
//!
//! **The sticky flag is exactly "√S is not an integer at this scale".**
//! If W − q² ≠ 0, W is not a perfect square. If the shifted-out bits were
//! nonzero, S/4^j = W + δ with 0 < δ < 1, and W ≤ S/4^j < W + 1 ≤ (q+1)²
//! puts the root strictly between integers. If both are zero, S = q²·4^j
//! exactly. So exact ties (results exactly halfway between doubles) are
//! decided exactly, and `round_parts` performs the one rounding, at
//! exponent ±j − 1074 for the unit of q.

use crate::primitives::exact::{Exact, round_parts};

/// The correctly rounded square root of the accumulator's exact value.
/// The accumulator must be nonnegative; a zero accumulator returns +0.
pub(crate) const fn sqrt_of_acc(acc: &Exact) -> f64 {
    if acc.is_zero() {
        return 0.0;
    }
    let t = acc.top_bit() as i64;
    // Land the top bit on 110 or 111 with an even shift. j > 0 shifts
    // right (S large), j < 0 shifts left (S small); 2j keeps t's parity.
    let j = if t >= 112 {
        (t - 110) / 2 // top lands on 110 or 111
    } else if t <= 109 {
        -((111 - t) / 2) // top lands on 110 or 111
    } else {
        0
    };
    let (w, sticky_low) = if j > 0 {
        // The top t + 1 - 2j bits of S; width is 111 or 112 <= 128.
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // width <= 112
        acc.window((t + 1 - 2 * j) as u32)
    } else {
        // S fits in 128 bits (t <= 111 here) and the left shift is exact.
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // 1..=112
        let (s_val, s_sticky) = acc.window((t + 1) as u32);
        // t <= 111, so the whole magnitude is in the window and the
        // sticky flag is necessarily false; discard it rather than trust
        // reasoning at a distance.
        let _ = s_sticky;
        #[allow(clippy::cast_sign_loss, clippy::cast_possible_truncation)] // -2j in 0..=110
        (s_val << (-2 * j) as u32, false)
    };
    let q = w.isqrt(); // exact floor square root; q in [2^55, 2^56)
    let rem = w - q * q;
    let sticky = sticky_low || rem != 0;
    // sqrt(V) = (q + f)·2^(j - 1074), f in [0, 1), f > 0 iff sticky.
    round_parts(q, j - 1074, sticky)
}
