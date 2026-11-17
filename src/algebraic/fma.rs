// src/algebraic/fma.rs

//! The software fused multiply-add: x·y + z computed exactly, rounded once.
//!
//! # The argument for correct rounding
//!
//! Both raw significands are below 2^53, so their product is below 2^106
//! and fits a `u128` with no rounding; it is placed in the exact
//! accumulator at the sum of the raw exponents, which is at least
//! 2·(−1074) = −2148, the accumulator's own unit, so every shift is
//! nonnegative and exact. z is placed the same way. The accumulator then
//! holds x·y + z **exactly** — |x·y| < 2^2048 and |z| < 2^1024, far
//! inside the accumulator's bound — and `round_pack` rounds that exact
//! value once: ties to even through the exact sticky flag, subnormal
//! widths, the carry into the smallest normal, and the overflow threshold.
//! Nothing is rounded before the sum, so there is no intermediate
//! overflow: `fma(MAX, 2, -MAX) = MAX` exactly, although the product
//! alone exceeds `MAX`. A nonzero exact value that rounds to zero keeps
//! that value's sign, because `round_pack` takes its sign from the
//! accumulator (IEEE 754-2019 §6.3).
//!
//! # The exact zero
//!
//! When the accumulator is exactly zero the sign comes from IEEE §6.3's
//! sum rule, applied to the two addends x·y (whose sign is the XOR of x's
//! and y's, even when the product is zero) and z: the result is +0 under
//! round-to-nearest, except that a sum of two zeros that are both
//! negative is −0. A cancellation of nonzero addends is therefore always
//! +0 — never z's sign, and never the product's.
//!
//! # Order of the special cases
//!
//! NaN is checked first — C23 requires `fma(∞, 0, NaN)` to return a NaN,
//! so this order is safe — then ∞·0, then infinite products (whose sign
//! is the XOR, and which annihilate against an opposite infinite z), then
//! infinite z. Commutativity in x and y is structural: the sign XOR, the
//! significand product and the exponent sum are all symmetric.

use crate::primitives::exact::{Exact, round_pack};
use crate::primitives::repr::{CANONICAL_NAN, EXP_MASK, FRAC_MASK, SIGN_MASK, is_nan};

/// The raw significand and raw exponent of a finite `f64`, from its bits:
/// the value is sig·2^exp, with no implicit bit missing and subnormals at
/// the fixed exponent −1074.
const fn split(bits: u64) -> (u64, i64) {
    let field = (bits & EXP_MASK) >> 52;
    let frac = bits & FRAC_MASK;
    if field == 0 {
        (frac, -1074)
    } else {
        #[allow(clippy::cast_possible_wrap)] // field <= 2046 here
        (frac | 1 << 52, field as i64 - 1075)
    }
}

/// The fused multiply-add x·y + z, computed as if with unbounded range
/// and precision and rounded only once (IEEE 754-2019 §5.4.1, p. 33;
/// N3220 §7.12.13.1, p. 274, and F.10.10.1, p. 537).
///
/// Special values: any NaN argument, ∞·0 in any order, and an infinite
/// product against an infinite z of the opposite sign give the canonical
/// NaN (IEEE §7.2 (c), (d), p. 52); an infinite product otherwise gives
/// that infinity, signed by the XOR of x's and y's signs; a finite
/// product with infinite z gives z. A finite result is the exact x·y + z
/// rounded once, to nearest with ties to even, overflowing to ±∞ at
/// IEEE's threshold (§4.3.1, p. 27); a nonzero exact value that rounds to
/// zero keeps its sign, and an exactly zero result is +0 unless x·y and z
/// are both zeros and both negative, which gives −0 (§6.3, p. 50).
/// Commutative in x and y, bit for bit.
#[doc(alias = "fusedMultiplyAdd")]
#[doc(alias = "mul_add")]
#[must_use]
pub const fn fma(x: f64, y: f64, z: f64) -> f64 {
    let (xb, yb, zb) = (x.to_bits(), y.to_bits(), z.to_bits());
    if is_nan(xb) || is_nan(yb) || is_nan(zb) {
        return f64::from_bits(CANONICAL_NAN); // any NaN argument
    }
    let (xm, ym, zm) = (xb & !SIGN_MASK, yb & !SIGN_MASK, zb & !SIGN_MASK);
    if (xm == EXP_MASK && ym == 0) || (xm == 0 && ym == EXP_MASK) {
        return f64::from_bits(CANONICAL_NAN); // the invalid product 0 * inf
    }
    let product_sign = (xb ^ yb) & SIGN_MASK;
    if xm == EXP_MASK || ym == EXP_MASK {
        // An infinite product annihilates against an opposite infinity.
        if zm == EXP_MASK && zb & SIGN_MASK != product_sign {
            return f64::from_bits(CANONICAL_NAN); // infinities of opposite signs
        }
        return f64::from_bits(product_sign | EXP_MASK);
    }
    if zm == EXP_MASK {
        return z; // finite product, infinite z
    }
    let mut acc = Exact::zero();
    if xm != 0 && ym != 0 {
        let (sig_x, exp_x) = split(xb);
        let (sig_y, exp_y) = split(yb);
        // sig_x * sig_y < 2^106 fits a u128 exactly, and the exponent sum
        // is at least -2148, the accumulator's unit, so the shift is
        // 0..=4090.
        #[allow(
            clippy::cast_sign_loss,
            clippy::cast_possible_truncation,
            clippy::cast_lossless
        )]
        // The shift bound above; u128::from is not const, so the widening is a cast.
        acc.add(
            product_sign != 0,
            (sig_x as u128) * (sig_y as u128),
            (exp_x + exp_y + 2148) as u32,
        );
    }
    if zm != 0 {
        let (sig_z, exp_z) = split(zb);
        #[allow(
            clippy::cast_sign_loss,
            clippy::cast_possible_truncation,
            clippy::cast_lossless
        )]
        // The shift is 1074..=3119: always nonnegative.
        acc.add(zb & SIGN_MASK != 0, sig_z as u128, (exp_z + 2148) as u32);
    }
    if acc.is_zero() {
        // IEEE 6.3's sum sign for an exact zero: -0 only when both
        // addends are zeros and both negative; +0 in every other case,
        // cancellations of nonzero addends included.
        let both_zeros = (xm == 0 || ym == 0) && zm == 0;
        if both_zeros && product_sign != 0 && zb & SIGN_MASK != 0 {
            return -0.0;
        }
        return 0.0;
    }
    round_pack(&acc, 0)
}
