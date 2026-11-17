// src/algebraic/cbrt.rs

//! The correctly rounded real cube root, for negative arguments too.
//!
//! # The argument for correct rounding
//!
//! The magnitude is decoded to |x| = M·2^e with 2^52 <= M < 2^53
//! (subnormals shifted up, so e runs from -1126 to 971), then raised to
//! N = M·2^s where s is 107, 108 or 109, chosen so s ≡ e (mod 3). That
//! puts N in [2^159, 2^162) and makes e - s an exact multiple of 3, so
//! ∛x = ∛N · 2^((e-s)/3) with no fractional exponent. The residue is
//! computed on the biased value e + 1128 (a nonnegative number, 1128 =
//! 3·376), so the remainder operator never sees a negative operand.
//!
//! A bitwise binary search from bit 52 down to bit 0 finds q = ⌊∛N⌋
//! exactly: the candidate's cube is formed as c² in a `u128` (c < 2^54,
//! so c² < 2^108) and c³ = (c²)·c in the 256-bit integer, and the
//! invariant q³ <= N holds from the start because N >= 2^159 = (2^53)³.
//! N < 2^162 gives q < 2^54: exactly 54 bits, 53 for the result and one
//! guard. The sticky flag is q³ ≠ N, which is exactly "∛N is not an
//! integer", so `round_parts` performs the one correct rounding.
//!
//! # Why ties cannot occur
//!
//! A tie would need ∛N to be an odd 54-bit integer. But 2^107 divides N,
//! so N = q³ would force 2^36 to divide q, making q even. Whenever the
//! guard bit is set, then, q is odd, q³ ≠ N, and the sticky flag is set:
//! the guard bit alone decides the rounding, and `round_parts`' tie
//! branch is never reached from here. The code still passes the exact
//! sticky flag, so correctness does not rest on this argument; it only
//! explains why that branch is unreachable.
//!
//! # Range
//!
//! Results run from ∛(2^-1074) = 2^-358 up to ∛MAX < 2^342: always
//! normal, always finite, so `round_parts`' subnormal and overflow
//! branches are never reached either. Rounding up can carry q to 2^54 —
//! `cbrt(2^54 - 2)` has q = 2^54 - 1 and rounds up to 2^18 at the next
//! binade — and `round_parts` handles that carry. The sign is attached
//! to the finished magnitude, so odd symmetry, `cbrt(-x) = -cbrt(x)`,
//! is exact bit for bit.

use crate::algebraic::u256::U256;
use crate::primitives::exact::round_parts;
use crate::primitives::repr::{CANONICAL_NAN, EXP_MASK, FRAC_MASK, SIGN_MASK, is_nan};

/// The correctly rounded real cube root ∛x (N3220 §7.12.7.1, p. 256).
///
/// Correct rounding here is this library's own requirement: `cbrt` is not
/// among IEEE 754-2019's §9.2 recommended operations, so the standard
/// neither recommends nor defines it. Special values follow N3220
/// F.10.4.1 (p. 529): `cbrt(±0)` is ±0 and `cbrt(±∞)` is ±∞; any NaN
/// input gives the canonical NaN. Odd symmetry is exact:
/// `cbrt(-x) = -cbrt(x)`, bit for bit.
#[must_use]
pub const fn cbrt(x: f64) -> f64 {
    let xb = x.to_bits();
    if is_nan(xb) {
        return f64::from_bits(CANONICAL_NAN);
    }
    let mag = xb & !SIGN_MASK;
    if mag == 0 || mag == EXP_MASK {
        return x; // +-0 and +-inf pass through with their sign
    }
    let sign = xb & SIGN_MASK;
    let field = (mag & EXP_MASK) >> 52;
    let frac = mag & FRAC_MASK;
    // Normalized decode: |x| = M·2^e with 2^52 <= M < 2^53.
    let (sig, exp) = if field == 0 {
        let shift = 52 - frac.ilog2();
        #[allow(clippy::cast_lossless)] // u32 to i64, exact
        (frac << shift, -1074 - shift as i64)
    } else {
        #[allow(clippy::cast_possible_wrap)] // field <= 2046
        (frac | 1 << 52, field as i64 - 1075)
    };
    // s ≡ e (mod 3), computed on the nonnegative biased exponent.
    let raise: u32 = match (exp + 1128) % 3 {
        0 => 108,
        1 => 109,
        _ => 107,
    };
    let target = U256::from_u64_shl(sig, raise);
    // Binary search for q = ⌊∛N⌋: invariant q³ <= N, bit 53 preset
    // because (2^53)³ = 2^159 <= N.
    let mut root: u64 = 1 << 53;
    let mut bit: u32 = 53;
    while bit > 0 {
        bit -= 1;
        let cand = root | 1 << bit;
        let cand_sq = (cand as u128) * (cand as u128);
        if U256::mul_u128_u64(cand_sq, cand).le(&target) {
            root = cand;
        }
    }
    let root_sq = (root as u128) * (root as u128);
    let sticky = !U256::mul_u128_u64(root_sq, root).eq(&target);
    #[allow(clippy::cast_lossless)] // u32 to i64, exact
    let magnitude = round_parts(root as u128, (exp - raise as i64) / 3, sticky);
    f64::from_bits(sign | magnitude.to_bits())
}
