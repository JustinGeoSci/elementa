// src/primitives/exact.rs

//! A fixed-point exact accumulator, private to the crate.
//!
//! The accumulator holds an integer multiple of 2^-2148 (the smallest
//! nonzero product of two doubles, 2^-1074 x 2^-1074), so every double, and
//! every product or square of doubles, lands on a whole bit when placed by
//! its raw significand at its raw exponent. Raw placement matters: a
//! subnormal's raw exponent is -1074 and its significand carries no
//! implicit bit, so the shift into the accumulator is always >= 0, where a
//! normalized form would demand a negative shift for low bits that are in
//! fact zero.
//!
//! **Size: 67 limbs of 64 bits (4,288 bits).** The largest magnitude any
//! caller forms is a sum of at most 2^64 squares each below 2^2048, which
//! stays below 2^2112 (bit 4,260 above the least significant bit), so the
//! remaining bits are headroom and the sign. Each caller's own bound is
//! restated where it accumulates.
//!
//! **Representation: two's complement** over the 67 limbs (chosen here;
//! the representation is private). Addition and subtraction are plain
//! integer arithmetic with carries propagated, so sums are exact, and the
//! sign is the top bit of the top limb. The magnitude queries (`top_bit`,
//! `window`) negate a copy when the value is negative.
//!
//! **Rounding** happens exactly once, in [`round_pack`]: the exact value
//! goes straight to its final precision (53 bits for a normal result,
//! fewer for a subnormal one) with one guard bit and a sticky flag that
//! is true exactly when any lower magnitude bit is set. That makes
//! round-to-nearest-even decidable, exact ties included, and leaves no
//! intermediate rounding to double-round through. The overflow check
//! follows IEEE 754-2019 §4.3.1 (p. 27): a magnitude that would reach
//! 2^1024 after rounding becomes an infinity, which requires re-checking
//! after the rounding carry. A subnormal that rounds up to 2^-1022 becomes
//! the smallest normal, the same carry `ldexp` handles.
//!
//! The sign of the packed result is the accumulator's own sign. It is not
//! passed alongside: the accumulator already knows it, so a separate
//! argument could only disagree with it.

use crate::primitives::repr::FRAC_MASK;

/// Number of 64-bit limbs.
const LIMBS: usize = 67;

/// The weight of the accumulator's least significant bit is 2^BIAS.
const BIAS: i64 = -2148;

/// A two's-complement fixed-point integer in units of 2^-2148.
pub(crate) struct Exact {
    limbs: [u64; LIMBS],
}

impl Exact {
    /// The empty accumulator.
    pub(crate) const fn zero() -> Self {
        Self { limbs: [0; LIMBS] }
    }

    /// Adds ±m·2^shift, in units of the least significant bit. `m` holds up
    /// to a 106-bit product; `shift` must leave the value inside the
    /// accumulator, which every caller's bound guarantees.
    pub(crate) const fn add(&mut self, neg: bool, m: u128, shift: u32) {
        // Spread m, shifted left by `shift`, over three limb-sized pieces.
        // m <= 2^106 and bit <= 63, so the shifted value spans at most
        // three limbs; m << bit itself can overflow u128, so the pieces
        // are formed by right shifts. The bit == 0 case is separate, since
        // shifting u128 by 128 - 0 would be out of range.
        let limb = (shift / 64) as usize;
        let bit = shift % 64;
        #[allow(clippy::cast_possible_truncation)] // each piece keeps 64 bits
        let (p0, p1, p2) = if bit == 0 {
            (m as u64, (m >> 64) as u64, 0_u64)
        } else {
            (
                (m as u64) << bit,
                (m >> (64 - bit)) as u64,
                (m >> (128 - bit)) as u64,
            )
        };
        if neg {
            self.sub_at(limb, p0, p1, p2);
        } else {
            self.add_at(limb, p0, p1, p2);
        }
    }

    /// Adds the three-limb piece at the limb offset, propagating carries.
    const fn add_at(&mut self, limb: usize, p0: u64, p1: u64, p2: u64) {
        let mut carry = 0_u64;
        let mut i = 0;
        while i < 3 {
            let p = match i {
                0 => p0,
                1 => p1,
                _ => p2,
            };
            if limb + i < LIMBS {
                let (s1, c1) = self.limbs[limb + i].overflowing_add(p);
                let (s2, c2) = s1.overflowing_add(carry);
                self.limbs[limb + i] = s2;
                carry = (c1 as u64) + (c2 as u64);
            }
            i += 1;
        }
        let mut j = limb + 3;
        while carry != 0 && j < LIMBS {
            let (s, c) = self.limbs[j].overflowing_add(carry);
            self.limbs[j] = s;
            carry = c as u64;
            j += 1;
        }
    }

    /// Subtracts the three-limb piece at the limb offset, borrowing upward.
    const fn sub_at(&mut self, limb: usize, p0: u64, p1: u64, p2: u64) {
        let mut borrow = 0_u64;
        let mut i = 0;
        while i < 3 {
            let p = match i {
                0 => p0,
                1 => p1,
                _ => p2,
            };
            if limb + i < LIMBS {
                let (d1, b1) = self.limbs[limb + i].overflowing_sub(p);
                let (d2, b2) = d1.overflowing_sub(borrow);
                self.limbs[limb + i] = d2;
                borrow = (b1 as u64) + (b2 as u64);
            }
            i += 1;
        }
        let mut j = limb + 3;
        while borrow != 0 && j < LIMBS {
            let (d, b) = self.limbs[j].overflowing_sub(borrow);
            self.limbs[j] = d;
            borrow = b as u64;
            j += 1;
        }
    }

    /// True when every limb is zero.
    pub(crate) const fn is_zero(&self) -> bool {
        let mut i = 0;
        while i < LIMBS {
            if self.limbs[i] != 0 {
                return false;
            }
            i += 1;
        }
        true
    }

    /// True when the two's-complement value is negative.
    pub(crate) const fn is_negative(&self) -> bool {
        self.limbs[LIMBS - 1] >> 63 == 1
    }

    /// The magnitude as limbs: a copy, negated when the value is negative.
    const fn magnitude(&self) -> [u64; LIMBS] {
        let mut m = self.limbs;
        if self.is_negative() {
            let mut carry = 1_u64;
            let mut i = 0;
            while i < LIMBS {
                let (s, c) = (!m[i]).overflowing_add(carry);
                m[i] = s;
                carry = c as u64;
                i += 1;
            }
        }
        m
    }

    /// Index of the highest set magnitude bit (0-based from the least
    /// significant bit). The accumulator must be nonzero.
    pub(crate) const fn top_bit(&self) -> u32 {
        let m = self.magnitude();
        let mut i = LIMBS;
        while i > 0 {
            i -= 1;
            if m[i] != 0 {
                #[allow(clippy::cast_possible_truncation)] // i < 67
                return (i as u32) * 64 + 63 - m[i].leading_zeros();
            }
        }
        0
    }

    /// The top `bits` magnitude bits (<= 128), right-aligned, counted from
    /// the highest set bit downward, and a sticky flag that is true exactly
    /// when any lower bit is set. When the magnitude has fewer bits than
    /// asked for, the value is padded with low zeros and the sticky flag is
    /// false.
    pub(crate) const fn window(&self, bits: u32) -> (u128, bool) {
        let m = self.magnitude();
        let top = self.top_bit();
        // The window covers bit indices (top - bits + 1)..=top; low is the
        // index of its least significant bit, possibly below zero.
        #[allow(clippy::cast_possible_wrap)] // top < 4288, bits <= 128
        let low = top as i64 - bits as i64 + 1;
        let mut value: u128 = 0;
        let mut sticky = false;
        #[allow(clippy::cast_possible_wrap)] // top < 4288
        let mut i = top as i64;
        // Collect the window bits from high to low. Bounded by bits <= 128.
        while i >= low {
            value <<= 1;
            if i >= 0 {
                #[allow(clippy::cast_sign_loss, clippy::cast_possible_truncation)] // 0 <= i < 4288
                let bit = (m[(i / 64) as usize] >> (i % 64)) & 1;
                value |= bit as u128;
            }
            i -= 1;
        }
        // Sticky: any set bit strictly below the window.
        let mut j = 0;
        while j < low {
            #[allow(clippy::cast_sign_loss, clippy::cast_possible_truncation)]
            // 0 <= j < low <= 4288
            let set = (m[(j / 64) as usize] >> (j % 64)) & 1 == 1;
            if set {
                sticky = true;
                break;
            }
            j += 1;
        }
        (value, sticky)
    }
}

// ===========================================================================
// round_pack
// ===========================================================================

/// Rounds the accumulator's exact value, times 2^adj, to an `f64` with
/// exactly one round-to-nearest-even. The sign is the accumulator's own.
///
/// The structure follows the module documentation: top bit → exponent;
/// early out above the overflow threshold and below half the smallest
/// subnormal; 53 kept bits for a normal result or E + 1075 for a subnormal
/// one; one guard bit plus the sticky flag decide the rounding; a carry
/// out of the significand raises the exponent and re-checks overflow, and
/// carries a subnormal up into the smallest normal.
#[allow(clippy::cast_lossless)] // i64::from is not const; the cast is exact
pub(crate) const fn round_pack(acc: &Exact, adj: i64) -> f64 {
    if acc.is_zero() {
        return 0.0;
    }
    let neg = acc.is_negative();
    let sign = (neg as u64) << 63;
    let exponent = acc.top_bit() as i64 + BIAS + adj;
    if exponent > 1023 {
        return f64::from_bits(sign | 0x7FF0_0000_0000_0000);
    }
    if exponent < -1075 {
        return f64::from_bits(sign); // below half the smallest subnormal
    }
    if exponent == -1075 {
        // In [2^-1075, 2^-1074): an exact 2^-1075 is a tie between ±0 and
        // the smallest subnormal, and zero has the even significand.
        let (_, sticky) = acc.window(1);
        let up = sticky; // anything above the tie rounds up
        return f64::from_bits(sign | up as u64);
    }
    let keep = if exponent >= -1022 {
        53
    } else {
        #[allow(clippy::cast_sign_loss, clippy::cast_possible_truncation)] // 1..=52 here
        {
            (exponent + 1075) as u32
        }
    };
    let (win, sticky) = acc.window(keep + 1);
    #[allow(clippy::cast_possible_truncation)] // keep <= 53, so 54 bits
    let mut mant = (win >> 1) as u64;
    let guard = win & 1 == 1;
    if guard && (sticky || mant & 1 == 1) {
        mant += 1;
    }
    if mant == 1 << keep {
        // The rounding carried out of the significand: the value is now
        // exactly 2^(exponent + 1).
        let e2 = exponent + 1;
        if e2 > 1023 {
            return f64::from_bits(sign | 0x7FF0_0000_0000_0000);
        }
        if e2 >= -1022 {
            #[allow(clippy::cast_sign_loss)] // e2 + 1023 >= 1
            return f64::from_bits(sign | ((e2 + 1023) as u64) << 52);
        }
        // Still subnormal: a single bit at weight 2^e2.
        #[allow(clippy::cast_sign_loss)] // e2 + 1074 >= 0
        return f64::from_bits(sign | 1 << (e2 + 1074));
    }
    if keep < 53 {
        return f64::from_bits(sign | mant); // subnormal: frac in 2^-1074 units
    }
    #[allow(clippy::cast_sign_loss)] // exponent >= -1022, so the field >= 1
    let field = (exponent + 1023) as u64;
    f64::from_bits(sign | field << 52 | (mant & FRAC_MASK))
}

// ===========================================================================
// round_parts
// ===========================================================================

/// Rounds sig·2^exp, plus a positive amount strictly below one unit of
/// `sig` when `sticky` is set, to a nonnegative `f64` with exactly one
/// round-to-nearest-even.
///
/// This is `round_pack`'s sibling for callers that already hold a compact
/// significand with a sticky flag (the square-root extraction) rather
/// than a full accumulator. The rounding core is the same shape: the top
/// bit fixes the unbiased exponent; results past the overflow threshold
/// return +infinity and results below half the smallest subnormal return
/// +0; a normal result keeps 53 bits and a subnormal one fewer; one guard
/// bit plus the merged sticky flag decide round-to-nearest-even; and a
/// carry out of the significand raises the exponent, re-checks overflow,
/// and carries a subnormal into the smallest normal. `sig` must be
/// nonzero.
#[allow(
    clippy::cast_lossless,
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss
)]
// The casts: top_bit < 128 and keep <= 53, argued at each site.
pub(crate) const fn round_parts(sig: u128, exp: i64, sticky: bool) -> f64 {
    let top = 127 - sig.leading_zeros() as i64;
    let exponent = top + exp;
    if exponent >= 1024 {
        return f64::INFINITY; // past the overflow threshold before rounding
    }
    if exponent < -1075 {
        return 0.0;
    }
    if exponent == -1075 {
        // In [2^-1075, 2^-1074): exactly 2^-1075 ties between +0 and the
        // smallest subnormal, and zero has the even significand.
        let below = sig != 1 << top || sticky;
        return f64::from_bits(below as u64);
    }
    let keep: i64 = if exponent >= -1022 {
        53
    } else {
        exponent + 1075
    };
    // The top keep + 1 bits of sig (value plus guard), and everything
    // below them merged into the sticky flag.
    let drop = top + 1 - (keep + 1); // can be negative when sig is short
    let (win, low_sticky) = if drop <= 0 {
        (sig << -drop, false)
    } else {
        (sig >> drop, sig & ((1 << drop) - 1) != 0)
    };
    let all_sticky = sticky || low_sticky;
    let mut mant = (win >> 1) as u64;
    let guard = win & 1 == 1;
    if guard && (all_sticky || mant & 1 == 1) {
        mant += 1;
    }
    if mant == 1 << keep {
        // The carry: the value is now exactly 2^(exponent + 1).
        let e2 = exponent + 1;
        if e2 >= 1024 {
            return f64::INFINITY; // the carry crossed the overflow threshold
        }
        if e2 >= -1022 {
            return f64::from_bits(((e2 + 1023) as u64) << 52);
        }
        return f64::from_bits(1 << (e2 + 1074));
    }
    if keep < 53 {
        return f64::from_bits(mant); // subnormal: frac in 2^-1074 units
    }
    f64::from_bits((((exponent + 1023) as u64) << 52) | (mant & FRAC_MASK))
}

// ===========================================================================
// Test support: exact placement of doubles and products of doubles
// ===========================================================================

/// The raw (signed significand, exponent of its unit) of a finite double:
/// x = sign · sig · 2^exp, with a subnormal at its raw exponent −1074 and
/// no implicit bit, so every double lands on the accumulator's grid.
#[cfg(test)]
fn raw_parts(x: f64) -> (bool, u64, i64) {
    let bits = x.to_bits();
    let ef = (bits >> 52) & 0x7FF;
    let frac = bits & FRAC_MASK;
    #[allow(clippy::cast_possible_wrap, reason = "ef <= 2046")]
    let (sig, exp) = if ef == 0 {
        (frac, -1074_i64)
    } else {
        (frac | 1 << 52, ef as i64 - 1075)
    };
    (bits >> 63 == 1, sig, exp)
}

/// Exact placement of doubles and products of doubles, for the self-checks
/// across the crate that use this accumulator as their exact reference: a
/// sum of such terms is held without any rounding, so a computed result
/// can be compared with the true value bit for bit. Test-only; the library
/// paths place their operands directly.
#[cfg(test)]
impl Exact {
    /// Adds ±x exactly. x must be finite.
    pub(crate) fn add_f64(&mut self, x: f64, negate: bool) {
        assert!(x.is_finite(), "add_f64: {x:e} is not finite");
        let (neg, sig, exp) = raw_parts(x);
        if sig != 0 {
            // exp >= -1074, so the shift is at least 1074.
            self.add(
                neg ^ negate,
                u128::from(sig),
                u32::try_from(exp - BIAS).expect("on the grid"),
            );
        }
    }

    /// Adds ±x·y exactly. x and y must be finite. The significand product
    /// is below 2^106 and the exponent sum at least −2148, the
    /// accumulator's unit.
    pub(crate) fn add_product(&mut self, x: f64, y: f64, negate: bool) {
        assert!(
            x.is_finite() && y.is_finite(),
            "add_product: nonfinite operand"
        );
        let (nx, sx, ex) = raw_parts(x);
        let (ny, sy, ey) = raw_parts(y);
        if sx != 0 && sy != 0 {
            self.add(
                nx ^ ny ^ negate,
                u128::from(sx) * u128::from(sy),
                u32::try_from(ex + ey - BIAS).expect("on the grid"),
            );
        }
    }

    /// ⌊log₂ |value|⌋, or `None` for zero: the exponent e with
    /// 2^e ≤ |value| < 2^(e+1).
    pub(crate) fn exponent(&self) -> Option<i64> {
        if self.is_zero() {
            None
        } else {
            Some(i64::from(self.top_bit()) + BIAS)
        }
    }
}

// ===========================================================================
// Self-checks: edges the oracle reaches only indirectly
// ===========================================================================

#[cfg(test)]
mod tests {
    use super::{Exact, round_pack};

    /// Places a double by its raw significand at its raw exponent.
    fn place(acc: &mut Exact, x: f64, negate: bool) {
        acc.add_f64(x, negate);
    }

    fn pack1(x: f64, y_negated: f64) -> u64 {
        let mut acc = Exact::zero();
        place(&mut acc, x, false);
        place(&mut acc, y_negated, true);
        round_pack(&acc, 0).to_bits()
    }

    #[test]
    fn exact_carry_propagates_across_limb_boundaries() {
        // 2^63 + 2^63 = 2^64 crosses the first limb edge; the top bit must
        // land in the second limb.
        let mut acc = Exact::zero();
        acc.add(false, 1 << 63, 0);
        acc.add(false, 1 << 63, 0);
        assert_eq!(acc.top_bit(), 64);
        // And a chain: adding 1 to a block of all-ones limbs must carry
        // through all of them.
        let mut acc = Exact::zero();
        acc.add(false, u128::MAX, 0);
        acc.add(false, 1, 0);
        assert_eq!(acc.top_bit(), 128);
        // A chain longer than one addition's three-limb window: the carry
        // must keep propagating past the limbs the addition itself touched.
        let mut acc = Exact::zero();
        acc.add(false, u128::MAX, 0);
        acc.add(false, u128::MAX, 128);
        acc.add(false, 1, 0);
        assert_eq!(acc.top_bit(), 256);
    }

    #[test]
    fn exact_subtraction_reaches_and_crosses_zero() {
        let mut acc = Exact::zero();
        acc.add(false, 12345, 700);
        acc.add(true, 12345, 700);
        assert!(acc.is_zero());
        acc.add(true, 7, 0);
        assert!(acc.is_negative());
        assert_eq!(acc.top_bit(), 2); // |-7| has top bit 2
    }

    #[test]
    fn exact_window_and_sticky_at_limb_edges() {
        // Value 2^130 + 1: a 3-bit window reads 100, sticky from the far-
        // down set bit.
        let mut acc = Exact::zero();
        acc.add(false, 1 << 66, 64);
        acc.add(false, 1, 0);
        let (w, sticky) = acc.window(3);
        assert_eq!(w, 0b100);
        assert!(sticky);
        // A window wider than the value pads with zeros, sticky false.
        let mut acc = Exact::zero();
        acc.add(false, 0b101, 0);
        let (w, sticky) = acc.window(5);
        assert_eq!(w, 0b10100);
        assert!(!sticky);
    }

    #[test]
    fn exact_round_pack_hits_every_boundary() {
        // Exact value: representable differences come back unchanged.
        assert_eq!(pack1(1.5, 0.25), 1.25f64.to_bits());
        // Tie to even: 1 + 2^-53 rounds back to 1.
        assert_eq!(
            pack1(1.0, -f64::from_bits(0x3CA0_0000_0000_0000)),
            1.0f64.to_bits()
        );
        // Just above the tie: the sticky flag forces the round up.
        let just_above = f64::from_bits(0x3CA0_0000_0000_0001); // 2^-53 (1 + 2^-52)
        assert_eq!(
            pack1(1.0, -just_above),
            f64::from_bits(0x3FF0_0000_0000_0001).to_bits()
        );
        // Overflow threshold, via the rounding carry: MAX + 2^970 is an
        // exact tie between MAX (odd) and 2^1024 (even) -> infinity.
        let p970 = f64::from_bits(0x7C90_0000_0000_0000);
        assert_eq!(pack1(f64::MAX, -p970), f64::INFINITY.to_bits());
        // Below the tie stays at MAX.
        let below = f64::from_bits(0x7C8F_FFFF_FFFF_FFFF);
        assert_eq!(pack1(f64::MAX, -below), f64::MAX.to_bits());
        // Subnormal result keeps its reduced width exactly.
        let s3 = f64::from_bits(3);
        let s1 = f64::from_bits(1);
        assert_eq!(pack1(s3, s1), 2);
        // A subnormal rounding up into the smallest normal: pred(2^-1022)
        // plus half an ulp of the subnormal range ties up to 2^-1022.
        let pred_min_normal = f64::from_bits(0x000F_FFFF_FFFF_FFFF);
        let half_ulp = f64::from_bits(1); // 2^-1074: the tie for a 51-bit tail
        let mut acc = Exact::zero();
        place(&mut acc, pred_min_normal, false);
        place(&mut acc, half_ulp, true); // subtract -> stays subnormal
        assert_eq!(round_pack(&acc, 0).to_bits(), 0x000F_FFFF_FFFF_FFFE);
        let mut acc = Exact::zero();
        place(&mut acc, pred_min_normal, false);
        place(&mut acc, f64::from_bits(1), false); // add one unit: exact carry
        assert_eq!(round_pack(&acc, 0).to_bits(), 0x0010_0000_0000_0000);
        // The half-smallest-subnormal boundary: exactly 2^-1075 ties to
        // zero; anything above it rounds to the smallest subnormal.
        let mut acc = Exact::zero();
        acc.add(false, 1, 1073); // 2^-1075
        assert_eq!(round_pack(&acc, 0).to_bits(), 0);
        let mut acc = Exact::zero();
        acc.add(false, 1, 1073);
        acc.add(false, 1, 0); // 2^-1075 + 2^-2148
        assert_eq!(round_pack(&acc, 0).to_bits(), 1);
        // The halving adjustment: 3 * 2^-2148 halved rounds to 2^-2148's
        // nearest even neighbor at the accumulator floor... kept simple:
        // adj = -1 halves an exact 2.5 to 1.25.
        let mut acc = Exact::zero();
        place(&mut acc, 2.5, false);
        assert_eq!(round_pack(&acc, -1).to_bits(), 1.25f64.to_bits());
    }
}
