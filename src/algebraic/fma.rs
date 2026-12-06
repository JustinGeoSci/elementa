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
//! holds x·y + z **exactly** (|x·y| < 2^2048 and |z| < 2^1024, far
//! inside the accumulator's bound), and `round_pack` rounds that exact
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
//! +0: never z's sign, and never the product's.
//!
//! # Order of the special cases
//!
//! NaN is checked first (C23 requires `fma(∞, 0, NaN)` to return a NaN,
//! so this order is safe), then ∞·0, then infinite products (whose sign
//! is the XOR, and which annihilate against an opposite infinite z), then
//! infinite z. Commutativity in x and y is structural: the sign XOR, the
//! significand product, and the exponent sum are all symmetric.
//!
//! # The fast path
//!
//! Most inputs take Boldo and Melquiond's emulation of the FMA by rounding
//! to odd ([`fma_emulated`]), which returns the same correctly rounded
//! result in a few dozen floating-point operations. The exact computation
//! above remains as the accurate path ([`fma_exact`]) for every input outside
//! the emulation's proven window: NaNs, infinities, subnormal factors,
//! products near the overflow or underflow thresholds, and z near the
//! overflow threshold. The result is unique, so both paths return
//! identical bits wherever both apply.

use crate::arith::eft::{two_product, two_sum};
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

/// The exact path: x·y + z placed
/// exactly in the accumulator and rounded once, with every special value.
/// Kept out of line; [`fma`] sends here whatever the emulation's window
/// doesn't cover.
#[cold]
#[inline(never)]
const fn fma_exact(x: f64, y: f64, z: f64) -> f64 {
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

// ===========================================================================
// The fast path: Boldo and Melquiond's emulation by rounding to odd
// ===========================================================================

/// The emulation's window, as biased exponent fields: factors with fields
/// in [1, `MAX_FACTOR_FIELD`] (normal, below 2⁹⁹⁶) whose unbiased exponents
/// sum to [`MIN_PRODUCT_EXP`, `MAX_PRODUCT_EXP`], and z with a field at most
/// `MAX_ADDEND_FIELD` (below 2¹⁰²²). See [`fma_emulated`].
const MAX_FACTOR_FIELD: u64 = 1023 + 995;
/// The smallest exponent sum Ex + Ey the window admits (claim 2).
const MIN_PRODUCT_EXP: i64 = -968;
/// The largest exponent sum Ex + Ey the window admits (claim 2).
const MAX_PRODUCT_EXP: i64 = 1021;
/// The largest field of z the window admits (claim 4).
const MAX_ADDEND_FIELD: u64 = 1023 + 1021;

/// RO(p + q), the sum rounded to odd: the exact sum if it is a double,
/// otherwise whichever of its two neighboring doubles has an odd
/// significand (Boldo and Melquiond, 2008, §3.1, p. 464).
///
/// **Claim 3.** (s, e) = `two_sum(p, q)` gives s = RN(p + q) and
/// s + e = p + q exactly (no overflow: |p|, |q| are far below the range's
/// top in every call). If e = 0, p + q = s is a double and RO returns it.
/// Otherwise p + q isn't a double, and s is one of its two faithful
/// roundings. If s's significand is odd, s is RO(p + q). If it is even,
/// RO(p + q) is the other faithful rounding: the double next to s on the
/// side of p + q, which is s's integer neighbor in the sign-magnitude
/// encoding, one step away from zero when e has s's sign and one step
/// toward zero otherwise, and it is odd. At a binade edge the step is
/// still the neighbor: when s is a power of two and p + q lies below it in
/// magnitude, the encoding's predecessor is the largest double of the
/// binade below, the faithful rounding there, with an all-ones (odd)
/// significand. s ≠ 0 whenever e ≠ 0 (a zero sum is exact), so the step is
/// well defined, and it never reaches an infinity (the largest finite
/// significand is odd and isn't stepped). This is the paper's Listing 1
/// (§5.4, pp. 469–470) with Knuth's unconditional two-sum in place of the
/// ordered fast two-sum, since tₗ and uₗ have no known order.
#[inline]
const fn round_to_odd(p: f64, q: f64) -> f64 {
    let (s, e) = two_sum(p, q);
    let bits = s.to_bits();
    if e != 0.0 && bits & 1 == 0 {
        if (e > 0.0) == (s > 0.0) {
            f64::from_bits(bits + 1) // away from zero
        } else {
            f64::from_bits(bits - 1) // toward zero
        }
    } else {
        s
    }
}

/// x·y + z correctly rounded, for x, y, z inside the window.
///
/// The algorithm is Boldo and Melquiond's Algorithm 1 (Fig. 5, p. 466):
/// uₕ + uₗ = x·y exactly, tₕ + tₗ = z + uₕ exactly, v = RO(tₗ + uₗ), and
/// the result RN(tₕ + v).
///
/// 1. **Correct rounding.** Their Theorem 4 (`FMAEmul`, p. 466): the result
///    equals RN(x·y + z) whenever uₗ is representable and the precision is
///    at least 5 bits, with no hypothesis on subnormals beyond uₗ. It was
///    proven in Coq by the authors.
/// 2. **The window makes uₗ representable and keeps the error-free
///    transformations finite.** With x = X·2^(Ex − 52) and y = Y·2^(Ey − 52)
///    (X, Y 53-bit integers, both factors normal), Dekker's product over
///    Veltkamp's split (Handbook of Floating-Point Arithmetic, Algorithm
///    4.7, p. 135) is exact when nothing overflows and nothing underflows.
///    Every partial product and the error term are multiples of
///    2^(Ex + Ey − 104), which is at least 2⁻¹⁰⁷² when Ex + Ey ≥ −968, so
///    each lies on the subnormal grid or above and none is lost; that is
///    also what makes uₗ representable. The split computes (2²⁷ + 1)·x,
///    finite for |x| < 2⁹⁹⁶ (fields up to `MAX_FACTOR_FIELD`), and every
///    partial product is finite when Ex + Ey ≤ 1021, since then
///    |x·y| < 2¹⁰²³ and each partial product is below |x·y|·(1 + 2⁻²⁵).
/// 3. **The rounding to odd is emulated exactly** ([`round_to_odd`]).
/// 4. **Nothing overflows inside the window.** |uₕ| ≤ 2¹⁰²³ and |z| < 2¹⁰²²,
///    so |z + uₕ| < 1.5·2¹⁰²³ and the exact result is below IEEE 754-2019's
///    overflow threshold (§4.3.1, p. 27); tₕ and every intermediate of the
///    two-sums stay finite. The paper's caveat (§6, p. 470), that the
///    emulation can return ∞ or NaN for a finite result, concerns inputs
///    near the top of the range, which the window sends to the exact path.
/// 5. **Zeros** never reach here: [`fma`] returns x·y + z directly when x
///    or y is zero, and x·y when z is zero (see there).
#[inline]
const fn fma_emulated(x: f64, y: f64, z: f64) -> f64 {
    let (uh, ul) = two_product(x, y);
    let (th, tl) = two_sum(z, uh);
    let v = round_to_odd(tl, ul);
    th + v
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
///
/// # The zero shortcuts
///
/// The emulation's last addition can lose the sign of an exact zero: with
/// z = −0 and x·y = −0, tₕ = −0 and v = +0 would give +0, where IEEE §6.3
/// gives −0. So zeros are decided first, by plain IEEE operations:
/// - **x or y zero, z finite:** x·y is then an exact signed zero (both
///   factors finite), and one IEEE addition x·y + z rounds once and applies
///   §6.3's sum-sign rule, which is exactly the fused operation's result.
/// - **z zero, x and y finite and nonzero:** x·y + (±0) has x·y's exact,
///   nonzero value, so RN(x·y + z) = RN(x·y), the IEEE product, including
///   its overflow and its sign when it rounds to zero (§5.4.1, §6.3).
#[doc(alias = "fusedMultiplyAdd")]
#[doc(alias = "mul_add")]
#[must_use]
#[inline]
pub const fn fma(x: f64, y: f64, z: f64) -> f64 {
    let (xm, ym, zm) = (
        x.to_bits() & !SIGN_MASK,
        y.to_bits() & !SIGN_MASK,
        z.to_bits() & !SIGN_MASK,
    );
    if xm >= EXP_MASK || ym >= EXP_MASK || zm >= EXP_MASK {
        return fma_exact(x, y, z); // a NaN or an infinity: the exact path's rules
    }
    if xm == 0 || ym == 0 {
        return x * y + z; // the zero shortcut: an exact zero product
    }
    if zm == 0 {
        return x * y; // the zero shortcut: z = ±0
    }
    let (fx, fy, fz) = (xm >> 52, ym >> 52, zm >> 52);
    #[allow(clippy::cast_possible_wrap)] // fields are at most 2046 here
    let e_sum = fx as i64 + fy as i64 - 2046;
    if fx == 0
        || fy == 0
        || fx > MAX_FACTOR_FIELD
        || fy > MAX_FACTOR_FIELD
        || fz > MAX_ADDEND_FIELD
        || e_sum < MIN_PRODUCT_EXP
        || e_sum > MAX_PRODUCT_EXP
    {
        return fma_exact(x, y, z); // outside the emulation's window
    }
    fma_emulated(x, y, z)
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
mod tests {
    use super::round_to_odd;
    use crate::primitives::exact::Exact;

    fn draws(seed: u64) -> impl FnMut() -> u64 {
        let mut state = seed;
        move || {
            state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        }
    }

    /// The sign of p + q − r, exactly.
    fn sign_of(p: f64, q: f64, r: f64) -> i32 {
        let mut acc = Exact::zero();
        acc.add_f64(p, false);
        acc.add_f64(q, false);
        acc.add_f64(r, true);
        if acc.is_zero() {
            0
        } else if acc.is_negative() {
            -1
        } else {
            1
        }
    }

    /// RO(p + q) by the definition (§3.1, p. 464): the exact sum if it is a
    /// double; otherwise r is a faithful rounding (p + q lies strictly
    /// between r and its neighbor on the sum's side) with an odd
    /// significand.
    fn is_round_to_odd(p: f64, q: f64, r: f64) -> bool {
        let side = sign_of(p, q, r);
        if side == 0 {
            return true; // the sum is the double r itself
        }
        if r.to_bits() & 1 == 0 {
            return false; // an inexact result must be odd
        }
        // The neighbor of r in the sum's direction, in value.
        let up = (side > 0) == (r > 0.0) || r == 0.0;
        let bits = r.to_bits();
        let other = f64::from_bits(if up { bits + 1 } else { bits - 1 });
        sign_of(p, q, other) == -side
    }

    /// The emulated rounding to odd against the definition, on random
    /// pairs across magnitudes and both signs, on pairs at binade edges (s
    /// a power of two with the sum just below or above it), and on pairs
    /// whose sum is exact.
    #[test]
    fn fma_round_to_odd_matches_its_definition() {
        let mut next = draws(0x464D_0001);
        for i in 0..200_000_u32 {
            let (p, q) = match i % 3 {
                0 => {
                    let p = f64::from_bits(0x3000_0000_0000_0000 + next() % 0x2000_0000_0000_0000);
                    let gap = (next() % (110 << 52)).min(p.to_bits() - 1);
                    let q = f64::from_bits(p.to_bits() - gap);
                    let sign = next();
                    (
                        if sign & 1 == 0 { p } else { -p },
                        if sign & 2 == 0 { q } else { -q },
                    )
                }
                1 => {
                    // s = 2^e exactly, q a tiny nudge either way.
                    let e = 1023 - 40 + next() % 80;
                    let p = f64::from_bits(e << 52);
                    let q = f64::from_bits(((e - 54 - next() % 20) << 52) | (next() & 0xF_FFFF));
                    let neg = next() & 1 == 0;
                    (
                        if neg { -p } else { p },
                        if next() & 1 == 0 { -q } else { q },
                    )
                }
                _ => {
                    let p = f64::from_bits(0x3FF0_0000_0000_0000 | (next() & 0xF_FFFF_FFFF_FFF0));
                    (
                        p,
                        f64::from_bits(0x3FF0_0000_0000_0000 | (next() & 0xF_FFFF_0000_0000)),
                    )
                }
            };
            let r = round_to_odd(p, q);
            assert!(is_round_to_odd(p, q, r), "RO({p:e} + {q:e}) gave {r:e}");
        }
    }
}
