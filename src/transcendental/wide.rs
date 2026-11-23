// src/transcendental/wide.rs

//! The accurate-path number: a sign, a 192-bit significand in three `u64`
//! limbs, and an `i32` exponent. It is the second rung of Ziv's
//! method: when the double-double fast path's rounding test is
//! inconclusive, the function is evaluated here to within 2⁻¹⁶⁷ relative
//! and rounded once.
//!
//! The value is `(-1)^sign · m · 2^(exp − 191)`, where `m` is the 192-bit
//! integer `limbs[0]·2^128 + limbs[1]·2^64 + limbs[2]`. A nonzero value is
//! **normalized**: bit 191 (the top bit of `limbs[0]`) is set, so
//! `m ∈ [2^191, 2^192)` and the value lies in `[2^exp, 2^(exp+1))`. Zero is
//! all-zero limbs with `sign = false`.
//!
//! # Why 192 bits
//!
//! Each operation truncates its result to 192 bits, losing at most one unit
//! in the last place, below 2⁻¹⁹¹ relative (the per-operation bound, with
//! its proof at each operation). An accurate path chains a bounded number
//! of these and may lose bits to cancellation in a subtraction; W = 192
//! leaves every function in this tier room to reach 2⁻¹⁶⁷ with margin:
//! the hardest published case needs 2⁻¹⁵⁹ (Lefèvre–Muller 2003), and 8 bits
//! of margin sit between that and the target.
//! The one subtraction that can cancel is accounted for in each function's
//! budget.
//!
//! # Scope
//!
//! Addition, subtraction, multiplication, multiplication by a small
//! integer, exact conversion from `f64`, conversion to `f64` through
//! the crate's own [`round_parts`](crate::primitives::exact::round_parts),
//! which rounds once and handles subnormal results and overflow, and a
//! Newton reciprocal and the division built on it (first used by `tanh`),
//! each with its own derived bound at its definition.

#![allow(
    clippy::many_single_char_names,
    reason = "limb-level bignum helpers use a, b, n, w, i, r by long convention"
)]
#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_possible_wrap,
    clippy::cast_sign_loss,
    reason = "limb arithmetic casts between u64, u128, u32 and i32 throughout; \
              every cast is a deliberate truncation to a limb (the high part \
              is carried separately) or an index or shift proven in range by \
              the normalization invariant (leading-zero counts ≤ 192, \
              exponents within i32 by construction)"
)]

use crate::primitives::exact::round_parts;

/// A sign, a 192-bit significand (three limbs, most significant first), and
/// a base-2 exponent. See the module docs for the exact value.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Wide {
    pub(crate) sign: bool,
    pub(crate) limbs: [u64; 3],
    pub(crate) exp: i32,
}

/// The position of the significand's implicit binary point: the value is
/// `m · 2^(exp − OFFSET)`.
const OFFSET: i32 = 191;

impl Wide {
    /// Zero.
    pub(crate) const ZERO: Self = Self {
        sign: false,
        limbs: [0; 3],
        exp: 0,
    };

    /// True when every limb is zero.
    #[inline]
    pub(crate) const fn is_zero(&self) -> bool {
        self.limbs[0] == 0 && self.limbs[1] == 0 && self.limbs[2] == 0
    }

    /// An exact conversion from a finite `f64`. A subnormal input is
    /// normalized into this representation (the representation has no
    /// subnormals of its own; its exponent range dwarfs `f64`'s). NaN and
    /// infinity never reach here: callers handle them before the accurate
    /// path.
    #[inline]
    pub(crate) const fn from_f64(x: f64) -> Self {
        if x == 0.0 {
            return Self::ZERO;
        }
        let bits = x.to_bits();
        let sign = bits >> 63 == 1;
        let raw = ((bits >> 52) & 0x7FF) as i32;
        let (mant, e) = if raw == 0 {
            (bits & 0x000F_FFFF_FFFF_FFFF, -1074_i32) // subnormal: unit 2^-1074
        } else {
            ((bits & 0x000F_FFFF_FFFF_FFFF) | 1 << 52, raw - 1075) // 53-bit significand, unit 2^(raw-1075)
        };
        // Place the up-to-53-bit significand with its top set bit at bit 191.
        // mant's top set bit is at some position t ≤ 52; shift so t → 191.
        let t = 63 - mant.leading_zeros() as i32;
        let shift = (OFFSET - t) as u32; // 139..191
        // The value is mant·2^e. With limbs = mant·2^shift, the value is
        // limbs·2^(exp − 191) exactly when shift + exp − 191 = e, that is
        // exp = e + 191 − shift.
        let limbs = shl192([0, 0, mant], shift);
        let exp = e + OFFSET - shift as i32;
        Self { sign, limbs, exp }
    }

    /// Negation, exact.
    #[inline]
    pub(crate) const fn neg(self) -> Self {
        if self.is_zero() {
            return self;
        }
        Self {
            sign: !self.sign,
            limbs: self.limbs,
            exp: self.exp,
        }
    }

    /// Multiplication by a small nonnegative integer (≤ 2⁶⁴ − 1), used for
    /// Taylor denominators and integer scalings. The 192-bit significand
    /// times a `u64` is at most 256 bits; it is renormalized to 192 bits,
    /// losing at most one unit in the last place.
    #[inline]
    pub(crate) const fn mul_u64(self, k: u64) -> Self {
        if self.is_zero() || k == 0 {
            return Self::ZERO;
        }
        // Full 192×64 → 256-bit product in four limbs [p0..p3], p0 top.
        let [a0, a1, a2] = self.limbs;
        let (p3, c0) = limb_mul_carry(a2, k, 0);
        let (p2, c1) = limb_mul_carry(a1, k, c0);
        let (p1, c2) = limb_mul_carry(a0, k, c1);
        let p0 = c2;
        let prod = [p0, p1, p2, p3];
        // Normalize the 256-bit product to a 192-bit significand.
        let lz = clz256(prod);
        // The value is prod · 2^(exp − 191) (prod replaces the old 192-bit
        // m, but m was 192 bits and prod is 256, so the unit shifted by 64):
        // old m·2^(exp−191) · k = prod · 2^(exp − 191 − 64). Normalize prod
        // to put its top set bit at 255 − lz, then take the top 192 bits.
        let shifted = shl256(prod, lz);
        let (limbs, sticky) = top192_of256(shifted);
        let exp = self.exp + 64 - lz as i32; // value·k scales the unit up by 2^64, then normalization removes lz leading zeros
        Self {
            sign: self.sign,
            limbs,
            exp,
        }
        .absorb_sticky(sticky)
    }

    /// Addition. Subtraction is `a.add(b.neg())`.
    ///
    /// The operands are aligned to the larger exponent; the smaller's bits
    /// shifted past the 192-bit window merge into a sticky flag. Like signs
    /// add the significands (a carry out raises the exponent by one); unlike
    /// signs subtract the smaller magnitude from the larger and renormalize.
    /// The discarded alignment bits lie strictly below the result's last
    /// place, so the truncation is at most one unit there.
    #[inline]
    pub(crate) const fn add(self, b: Self) -> Self {
        if self.is_zero() {
            return b;
        }
        if b.is_zero() {
            return self;
        }
        // Order so that `hi` has the larger (or equal) exponent.
        let (hi, lo) = if self.exp >= b.exp {
            (self, b)
        } else {
            (b, self)
        };
        let shift = (hi.exp - lo.exp) as u32;
        if shift >= 192 {
            // lo is entirely below hi's last place: hi, with lo as sticky.
            return hi.absorb_sticky(true);
        }
        let (lo_aligned, lo_sticky) = shr192(lo.limbs, shift);
        if hi.sign == lo.sign {
            let (sum, carry) = add192(hi.limbs, lo_aligned);
            if carry {
                // 193 bits: shift right one, exponent up one, LSB to sticky.
                let (shifted, s2) = shr192_with_top(sum, 1);
                Self {
                    sign: hi.sign,
                    limbs: shifted,
                    exp: hi.exp + 1,
                }
                .absorb_sticky(lo_sticky || s2)
            } else {
                Self {
                    sign: hi.sign,
                    limbs: sum,
                    exp: hi.exp,
                }
                .absorb_sticky(lo_sticky)
            }
        } else {
            // Opposite signs: subtract the smaller magnitude. hi has the
            // larger exponent; if exponents are equal, compare significands.
            let hi_ge = shift > 0 || ge192(hi.limbs, lo_aligned);
            let (big, small, sign) = if hi_ge {
                (hi.limbs, lo_aligned, hi.sign)
            } else {
                (lo_aligned, hi.limbs, lo.sign)
            };
            let diff = sub192(big, small);
            if diff[0] == 0 && diff[1] == 0 && diff[2] == 0 {
                return Self::ZERO; // exact cancellation (the sticky bits are below the last place and cannot revive a zero head here)
            }
            let lz = clz192(diff);
            let limbs = shl192(diff, lz);
            Self {
                sign,
                limbs,
                exp: hi.exp - lz as i32,
            }
            .absorb_sticky(lo_sticky)
        }
    }

    /// Subtraction.
    #[inline]
    pub(crate) const fn sub(self, b: Self) -> Self {
        self.add(b.neg())
    }

    /// Multiplication. The 192×192 → 384-bit product is normalized and
    /// truncated to 192 bits, losing at most one unit in the last place.
    #[inline]
    pub(crate) const fn mul(self, b: Self) -> Self {
        if self.is_zero() || b.is_zero() {
            return Self::ZERO;
        }
        let prod = mul192(self.limbs, b.limbs); // [u64; 6], top-first
        // Both operands are normalized (top bit at 191), so the product's
        // top set bit is at 382 or 383. value = prod · 2^(self.exp + b.exp −
        // 382). Normalize to put the top bit at 383, then the top 192 bits
        // are the significand with the point after bit 191.
        let lz = clz384(prod); // 0 or 1
        let shifted = shl384(prod, lz);
        let (limbs, sticky) = top192_of384(shifted);
        // After shl by lz the top bit is at 383; the top 192 bits carry the
        // unit 2^(383 − 191) = 2^192 above the product's own unit, and the
        // product's unit is 2^(self.exp + b.exp − 382). So the significand's
        // unit is 2^(self.exp + b.exp − 382 + 192 − lz), i.e. exp − 191 =
        // self.exp + b.exp − 190 − lz.
        let exp = self.exp + b.exp + 1 - lz as i32;
        Self {
            sign: self.sign != b.sign,
            limbs,
            exp,
        }
        .absorb_sticky(sticky)
    }

    /// The reciprocal 1/self, by a double-precision seed and two Newton
    /// steps y ← y + y·(1 − self·y), using only this type's multiplication
    /// and subtraction.
    ///
    /// **Precondition:** self is nonzero. Any exponent is admitted: the
    /// iteration runs on the significand alone, M in [1, 2) (the same
    /// limbs with exponent 0), and the result's exponent is then lowered by
    /// self's, which is exact. Within the double range this is bit for bit
    /// the unscaled iteration: rounding to a double, the seed's division,
    /// and every 192-bit operation commute with exact power-of-two scaling
    /// while the doubles involved stay normal, as they do for `tanh`'s
    /// [2, 2⁵⁷). Outside it (`asinh`'s 1 + √(1 + a²) reaches 2¹⁰²⁴),
    /// it keeps the seed a full-precision double.
    ///
    /// **Bound:** the relative error is at most 2⁻¹⁸⁸. Write D = M for the
    /// scaled value and eᵢ = 1 − D·yᵢ for the relative defect after step i:
    /// - The seed: `to_f64` and the double division each round once, so
    ///   y₀ = (1/D)·(1 + γ) with |γ| ≤ 2u·(1 + u) < 2⁻⁵¹·⁹ (u = 2⁻⁵³), and
    ///   |e₀| = |γ| ≤ 2⁻⁵¹.
    /// - Each step's bracket t = 1 − fl(D·y): the multiplication truncates by
    ///   at most 2⁻¹⁹¹ of |D·y| ≤ 1 + 2⁻⁵⁰ and the subtraction by at most
    ///   2⁻¹⁹¹ of the small result, so t = e + α with |α| ≤ 2⁻¹⁸⁹.
    /// - Each step's update y′ = fl(y + fl(y·t)): the inner product truncates
    ///   by at most 2⁻¹⁹¹·|y·t| ≤ 2⁻²⁴¹·|y| and the addition by at most
    ///   2⁻¹⁹¹·|y′|. Exactly, y·(1 + e) would square the defect, so
    ///   |e′| ≤ e² + |α| + 2.1·2⁻¹⁹¹.
    /// - Step one: |e₁| ≤ 2⁻¹⁰² + 2⁻¹⁸⁹ + 2⁻¹⁸⁹ ≤ 2⁻¹⁰¹. Step two:
    ///   |e₂| ≤ 2⁻²⁰² + 2⁻¹⁸⁹ + 2⁻¹⁸⁹ ≤ 2⁻¹⁸⁸: the truncations, not the
    ///   iteration, set the floor. The result is (1/D)·(1 − e₂)·(1 + O(2⁻¹⁹¹)),
    ///   within 2⁻¹⁸⁸ relative.
    #[inline]
    pub(crate) const fn recip(self) -> Self {
        let d = Self {
            sign: self.sign,
            limbs: self.limbs,
            exp: 0,
        };
        let y0 = Self::from_f64(1.0 / d.to_f64());
        let one = Self::from_f64(1.0);
        let t1 = one.sub(d.mul(y0));
        let y1 = y0.add(y0.mul(t1));
        let t2 = one.sub(d.mul(y1));
        let mut y = y1.add(y1.mul(t2));
        y.exp -= self.exp;
        y
    }

    /// Division self/b: the product with [`Wide::recip`]. **Bound:** the
    /// reciprocal's 2⁻¹⁸⁸ plus this multiplication's 2⁻¹⁹¹ truncation, at
    /// most 2⁻¹⁸⁷ relative, for any nonzero `b`.
    #[inline]
    pub(crate) const fn div(self, b: Self) -> Self {
        self.mul(b.recip())
    }

    /// The square root of a positive value, by a correctly rounded
    /// reciprocal-square-root seed and two multiply-only Newton steps
    /// y ← y + y·(1 − v·y²)/2, then s = v·y.
    ///
    /// **Precondition:** self is positive (nonzero). Any exponent is
    /// admitted: with self = M·2ᵉ, M in [1, 2), the iteration runs on
    /// v = M (e even) or 2M (e odd), in [1, 4), and the root's exponent is
    /// then raised by ⌊e/2⌋, which is exact.
    ///
    /// **Bound:** the relative error is at most 2⁻¹⁸⁸. Write eᵢ = 1 − v·yᵢ²
    /// for the defect after step i, u = 2⁻⁵³:
    /// - The seed: v rounds once to a double (relative u, moving 1/√v by at
    ///   most u/2) and the crate's `rsqrt` rounds once more (u), so
    ///   y₀ = (1/√v)·(1 + γ) with |γ| ≤ 1.51u, and |e₀| = |2γ + γ²| ≤ 3.03u.
    /// - Exactly, y′ = y·(1 + e/2) gives 1 − v·y′² = (1 − e)·… expanded:
    ///   e′ = (3/4)·e² + e³/4, so |e′| ≤ (3/4)·e²·(1 + |e|/3).
    /// - Each step's bracket t = 1 − fl(fl(v·y)·y): two products truncate by
    ///   at most 2⁻¹⁹¹ each of a value within 2⁻⁵⁰ of 1, and the subtraction
    ///   by at most 2⁻¹⁹¹ of the small result, so t = e + α with
    ///   |α| ≤ 2.1·2⁻¹⁹¹. Halving t is exact. A relative error β in the update
    ///   y′ moves the defect by 2β, and α/2 enters y′ relatively, so α reaches
    ///   e′ undamped; the update's product and sum add at most 2.1·2⁻¹⁹¹ more.
    /// - Step one: |e₁| ≤ (3/4)·(3.03u)²·(1 + u) + 4.2·2⁻¹⁹¹ < 2⁻¹⁰². Step two:
    ///   |e₂| ≤ (3/4)·2⁻²⁰⁴ + 4.2·2⁻¹⁹¹ < 2⁻¹⁸⁸·⁹: the truncations set the
    ///   floor. Then y₂ = (1/√v)·(1 − e₂)^(−1/2), within 2⁻¹⁸⁹·⁸ relative, and
    ///   s = fl(v·y₂) adds 2⁻¹⁹¹: under 2⁻¹⁸⁹·² in all, stated as 2⁻¹⁸⁸.
    #[inline]
    pub(crate) const fn square_root(self) -> Self {
        let odd = self.exp & 1 != 0;
        let half = (self.exp - if odd { 1 } else { 0 }) / 2; // ⌊e/2⌋, exact
        let v = Self {
            sign: false,
            limbs: self.limbs,
            exp: if odd { 1 } else { 0 },
        };
        let one = Self::from_f64(1.0);
        let mut y = Self::from_f64(crate::algebraic::rsqrt::rsqrt(v.to_f64()));
        let mut i = 0;
        while i < 2 {
            let mut t = one.sub(v.mul(y).mul(y));
            t.exp -= 1; // halving, exact (a zero's exponent is never read)
            y = y.add(y.mul(t));
            i += 1;
        }
        let mut s = v.mul(y);
        s.exp += half;
        s
    }

    /// Folds a dropped-low-bits flag into the significand's last bit so that
    /// the final rounding sees it. Setting the last bit moves the value by
    /// less than its own last place, which is the truncation already bounded
    /// at each operation; it only ensures a tie is never read as exact.
    #[inline]
    const fn absorb_sticky(mut self, sticky: bool) -> Self {
        if sticky && !self.is_zero() {
            self.limbs[2] |= 1;
        }
        self
    }

    /// The nearest `f64`, rounded once. The top 128 bits of the significand
    /// and their exponent go to `round_parts`; the lowest limb and the
    /// sticky bit it carries become the sticky flag, so the single rounding
    /// is round-to-nearest-even over the whole value. The sign is applied by
    /// negation, which is exact and, rounding being symmetric, correct.
    #[inline]
    pub(crate) const fn to_f64(self) -> f64 {
        if self.is_zero() {
            return 0.0;
        }
        let [a0, a1, a2] = self.limbs;
        let sig = ((a0 as u128) << 64) | a1 as u128; // top 128 bits
        // value = sig · 2^(exp − 191 + 64) + a2 · 2^(exp − 191)
        let e = (self.exp - OFFSET + 64) as i64;
        let mag = round_parts(sig, e, a2 != 0);
        if self.sign { -mag } else { mag }
    }
}

// ===========================================================================
// Limb arithmetic: all const, operating on fixed-width big-endian arrays
// ===========================================================================

/// `a·b + c` as (low, high) 64-bit halves.
#[inline]
const fn limb_mul_carry(a: u64, b: u64, c: u64) -> (u64, u64) {
    let p = a as u128 * b as u128 + c as u128;
    (p as u64, (p >> 64) as u64)
}

/// 192-bit addition; returns the sum and the carry out of bit 191.
#[inline]
const fn add192(a: [u64; 3], b: [u64; 3]) -> ([u64; 3], bool) {
    let (s2, c0) = a[2].overflowing_add(b[2]);
    let (s1a, c1a) = a[1].overflowing_add(b[1]);
    let (s1, c1b) = s1a.overflowing_add(c0 as u64);
    let (s0a, c2a) = a[0].overflowing_add(b[0]);
    let (s0, c2b) = s0a.overflowing_add((c1a || c1b) as u64);
    ([s0, s1, s2], c2a || c2b)
}

/// 192-bit subtraction, a ≥ b assumed (no borrow out).
#[inline]
const fn sub192(a: [u64; 3], b: [u64; 3]) -> [u64; 3] {
    let (d2, b0) = a[2].overflowing_sub(b[2]);
    let (d1a, b1a) = a[1].overflowing_sub(b[1]);
    let (d1, b1b) = d1a.overflowing_sub(b0 as u64);
    let d0 = a[0].wrapping_sub(b[0]).wrapping_sub((b1a || b1b) as u64);
    [d0, d1, d2]
}

/// a ≥ b as 192-bit integers.
#[inline]
const fn ge192(a: [u64; 3], b: [u64; 3]) -> bool {
    if a[0] != b[0] {
        return a[0] > b[0];
    }
    if a[1] != b[1] {
        return a[1] > b[1];
    }
    a[2] >= b[2]
}

/// Count leading zeros of a 192-bit integer (192 when zero).
#[inline]
const fn clz192(a: [u64; 3]) -> u32 {
    if a[0] != 0 {
        a[0].leading_zeros()
    } else if a[1] != 0 {
        64 + a[1].leading_zeros()
    } else if a[2] != 0 {
        128 + a[2].leading_zeros()
    } else {
        192
    }
}

/// Shift a 192-bit integer left by `n` (0..192), dropping bits above 191.
#[inline]
const fn shl192(a: [u64; 3], n: u32) -> [u64; 3] {
    if n == 0 {
        return a;
    }
    let w = (n / 64) as usize;
    let b = n % 64;
    let mut out = [0u64; 3];
    let mut i = 0;
    while i < 3 {
        if i + w < 3 {
            let mut v = a[i + w] << b;
            if b != 0 && i + w + 1 < 3 {
                v |= a[i + w + 1] >> (64 - b);
            }
            out[i] = v;
        }
        i += 1;
    }
    out
}

/// Shift right by `n` (0..192); returns the result and whether any one bit
/// was shifted out.
#[inline]
const fn shr192(a: [u64; 3], n: u32) -> ([u64; 3], bool) {
    if n == 0 {
        return (a, false);
    }
    // Sticky: any set bit among the lowest n bits.
    let sticky = low_bits_set192(a, n);
    let w = (n / 64) as usize;
    let b = n % 64;
    let mut out = [0u64; 3];
    let mut i = 2;
    loop {
        if i >= w {
            let src = i - w;
            let mut v = a[src] >> b;
            if b != 0 && src >= 1 {
                v |= a[src - 1] << (64 - b);
            }
            out[i] = v;
        }
        if i == 0 {
            break;
        }
        i -= 1;
    }
    (out, sticky)
}

/// Shift right by `n`, reporting sticky, where the input may hold a bit
/// above 191 (used after an add carry). Here `n` is 1.
#[inline]
const fn shr192_with_top(a: [u64; 3], n: u32) -> ([u64; 3], bool) {
    // Only n = 1 is needed; the carry bit above 191 is reintroduced by the
    // caller setting the exponent, so we just shift the 192 bits right and
    // set the new top bit, reporting the dropped LSB as sticky.
    let sticky = low_bits_set192(a, n);
    let (mut shifted, _) = shr192(a, n);
    shifted[0] |= 1 << 63; // the carry bit becomes the new top bit
    (shifted, sticky)
}

/// Whether any of the lowest `n` bits (1..=192) of a 192-bit integer is set.
#[inline]
const fn low_bits_set192(a: [u64; 3], n: u32) -> bool {
    let mut i = 2_i32;
    let mut remaining = n;
    while i >= 0 && remaining > 0 {
        let take = if remaining >= 64 { 64 } else { remaining };
        let limb = a[i as usize];
        let masked = if take >= 64 {
            limb
        } else {
            limb & ((1u64 << take) - 1)
        };
        if masked != 0 {
            return true;
        }
        remaining -= take;
        i -= 1;
    }
    false
}

/// 192×192 → 384-bit product, six limbs, most significant first.
///
/// Schoolbook multiply with carry propagation: each limb of `a` is
/// multiplied through all of `b` with a running 64-bit carry, so no
/// accumulator exceeds a `u128`. (Accumulating whole column sums into one
/// `u128` would overflow: the middle column holds three full products.)
#[inline]
const fn mul192(a: [u64; 3], b: [u64; 3]) -> [u64; 6] {
    // Little-endian limbs (index 0 least significant) for the inner loop.
    let al = [a[2], a[1], a[0]];
    let bl = [b[2], b[1], b[0]];
    let mut r = [0u64; 6]; // little-first
    let mut i = 0;
    while i < 3 {
        let mut carry: u128 = 0;
        let mut j = 0;
        while j < 3 {
            let cur = r[i + j] as u128 + al[i] as u128 * bl[j] as u128 + carry;
            r[i + j] = cur as u64;
            carry = cur >> 64;
            j += 1;
        }
        r[i + 3] = carry as u64; // r[i+3] is untouched before this assignment
        i += 1;
    }
    [r[5], r[4], r[3], r[2], r[1], r[0]] // most-significant-first
}

/// Leading zeros of a 384-bit integer (expected 0 or 1 for a product of two
/// normalized 192-bit values).
#[inline]
const fn clz384(a: [u64; 6]) -> u32 {
    let mut i = 0;
    while i < 6 {
        if a[i] != 0 {
            return i as u32 * 64 + a[i].leading_zeros();
        }
        i += 1;
    }
    384
}

/// Shift a 384-bit integer left by `n` (0..384), dropping bits above 383.
/// Word-granular shifts are handled, as in [`shl256`].
#[inline]
const fn shl384(a: [u64; 6], n: u32) -> [u64; 6] {
    if n == 0 {
        return a;
    }
    let w = (n / 64) as usize;
    let b = n % 64;
    let mut out = [0u64; 6];
    let mut i = 0;
    while i < 6 {
        if i + w < 6 {
            let mut v = a[i + w] << b;
            if b != 0 && i + w + 1 < 6 {
                v |= a[i + w + 1] >> (64 - b);
            }
            out[i] = v;
        }
        i += 1;
    }
    out
}

/// The top 192 bits of a 384-bit integer, and whether any lower bit is set.
#[inline]
const fn top192_of384(a: [u64; 6]) -> ([u64; 3], bool) {
    let sticky = a[3] != 0 || a[4] != 0 || a[5] != 0;
    ([a[0], a[1], a[2]], sticky)
}

/// Count leading zeros of a 256-bit integer.
#[inline]
const fn clz256(a: [u64; 4]) -> u32 {
    let mut i = 0;
    while i < 4 {
        if a[i] != 0 {
            return i as u32 * 64 + a[i].leading_zeros();
        }
        i += 1;
    }
    256
}

/// Shift a 256-bit integer left by `n` (0..256), dropping bits above 255.
/// Handles word-granular shifts (`n` a multiple of 64), which a naive
/// `a[i] << n` would turn into an out-of-range shift.
#[inline]
const fn shl256(a: [u64; 4], n: u32) -> [u64; 4] {
    if n == 0 {
        return a;
    }
    let w = (n / 64) as usize;
    let b = n % 64;
    let mut out = [0u64; 4];
    let mut i = 0;
    while i < 4 {
        if i + w < 4 {
            let mut v = a[i + w] << b;
            if b != 0 && i + w + 1 < 4 {
                v |= a[i + w + 1] >> (64 - b);
            }
            out[i] = v;
        }
        i += 1;
    }
    out
}

/// The top 192 bits of a 256-bit integer, and whether the low limb is set.
#[inline]
const fn top192_of256(a: [u64; 4]) -> ([u64; 3], bool) {
    ([a[0], a[1], a[2]], a[3] != 0)
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
#[allow(
    clippy::unreadable_literal,
    reason = "192-bit significands are written as whole 64-bit limbs"
)]
mod tests {
    use super::Wide;

    #[test]
    fn wide_from_to_f64_round_trips_exact_doubles() {
        let cases = [
            1.0,
            2.0,
            0.5,
            -3.25,
            1.0 + f64::from_bits(0x3CA0_0000_0000_0000),
            f64::MIN_POSITIVE,
            f64::from_bits(1),
            123.456e10,
            -7.89e-100,
        ];
        for x in cases {
            let w = Wide::from_f64(x);
            assert_eq!(w.to_f64().to_bits(), x.to_bits(), "round trip {x:e}");
        }
    }

    #[test]
    fn wide_add_matches_exact_small_sums() {
        // Sums that are exactly representable must round-trip exactly.
        let cases = [
            (1.0, 2.0),
            (1.0, 0.5),
            (3.0, -1.0),
            (1.0, f64::from_bits(0x3CA0_0000_0000_0000)),
            (1e10, 1.0),
        ];
        for (a, b) in cases {
            let w = Wide::from_f64(a).add(Wide::from_f64(b));
            assert_eq!(w.to_f64().to_bits(), (a + b).to_bits(), "add {a:e} + {b:e}");
        }
    }

    #[test]
    fn wide_sub_cancellation_is_exact() {
        // Sterbenz: a − b exact when b/2 ≤ a ≤ 2b.
        let a = 1.0 + f64::from_bits(0x3CA0_0000_0000_0000);
        let b = 1.0;
        let w = Wide::from_f64(a).sub(Wide::from_f64(b));
        assert_eq!(w.to_f64().to_bits(), (a - b).to_bits());
        let w2 = Wide::from_f64(1.0).sub(Wide::from_f64(1.0));
        assert!(w2.is_zero());
    }

    #[test]
    fn wide_mul_matches_exact_products() {
        let cases = [(2.0, 3.0), (0.5, 0.5), (1.5, 1.5), (-2.0, 1.25), (1e5, 1e5)];
        for (a, b) in cases {
            let w = Wide::from_f64(a).mul(Wide::from_f64(b));
            assert_eq!(w.to_f64().to_bits(), (a * b).to_bits(), "mul {a:e} * {b:e}");
        }
    }

    #[test]
    fn wide_mul_full_width_matches_expected() {
        let a = Wide {
            sign: false,
            limbs: [0xC90FDAA22168C234, 0xC4C6628B80DC1CD1, 0x29024E088A67CC74],
            exp: 1,
        };
        let b = Wide {
            sign: false,
            limbs: [0x9E3779B97F4A7C15, 0xF39CC0605CEDC834, 0x1082276BF3A27251],
            exp: 1,
        };
        let p = a.mul(b);
        // The last limb carries the folded sticky bit, so compare the top two
        // limbs exactly and the third up to that bit.
        assert_eq!(p.limbs[0], 0xF886B5E47071A7A7, "limb0");
        assert_eq!(p.limbs[1], 0x008283F37ACA9E63, "limb1");
        assert_eq!(
            p.limbs[2] | 1,
            0xB2550485AB0E9DF6 | 1,
            "limb2 (sticky in bit 0)"
        );
        assert_eq!(p.exp, 2, "exp");
    }

    #[test]
    fn wide_sub_with_borrow_from_tail() {
        let a = Wide {
            sign: false,
            limbs: [0xC90FDAA22168C234, 0xC4C6628B80DC1CD1, 0x29024E088A67CC74],
            exp: 0,
        };
        let b = Wide {
            sign: false,
            limbs: [0x9E3779B97F4A7C15, 0xF39CC0605CEDC834, 0x1082276BF3A27251],
            exp: -4,
        };
        let d = a.sub(b);
        assert_eq!(d.exp, 0, "exp");
        assert_eq!(d.limbs[0], 0xBF2C630689741A73, "limb0");
        assert_eq!(d.limbs[1], 0x658C96857B0D404D, "limb1");
        // limb2 may differ only in the folded sticky bit (bit 0).
        assert_eq!(d.limbs[2] & !1, 0xE7FA2B91CB2DA54E & !1, "limb2");
    }

    #[test]
    fn wide_mul_u64_matches_small_integer_scaling() {
        let w = Wide::from_f64(1.5).mul_u64(4);
        assert_eq!(w.to_f64().to_bits(), 6.0_f64.to_bits());
        let w2 = Wide::from_f64(0.25).mul_u64(3);
        assert_eq!(w2.to_f64().to_bits(), 0.75_f64.to_bits());
        assert!(Wide::from_f64(5.0).mul_u64(0).is_zero());
    }

    #[test]
    fn wide_mul_u64_propagates_carries_across_limbs() {
        // m = 2^192 − 1 (every bit set) times k = 2^64 − 1: each limb
        // product carries into the next. The exact product is
        // (2^192 − 2^128 − 1)·2^64 + 1, so the top 192 bits are known exactly
        // and the low limb is all ones, which the sticky bit cannot alter;
        // the unit grows by 2^64 with no renormalization shift.
        let all = Wide {
            sign: false,
            limbs: [u64::MAX; 3],
            exp: 0,
        };
        let p = all.mul_u64(u64::MAX);
        assert_eq!(p.limbs, [u64::MAX - 1, u64::MAX, u64::MAX]);
        assert_eq!(p.exp, 64);
        // A single carry out of the low limb: m = 2^191 + 2^64 − 1 times 2
        // is m shifted up one place, so the significand is unchanged and the
        // exponent rises by one.
        let m = Wide {
            sign: false,
            limbs: [1 << 63, 0, u64::MAX],
            exp: 0,
        };
        let q = m.mul_u64(2);
        assert_eq!(q.limbs, m.limbs);
        assert_eq!(q.exp, 1);
    }

    /// A deterministic xorshift64* stream, so failures reproduce.
    struct Rng(u64);

    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 >> 12;
            self.0 ^= self.0 << 25;
            self.0 ^= self.0 >> 27;
            self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
        }

        /// A positive double with dense significand and exponent in [-20, 20].
        fn dense(&mut self) -> f64 {
            let e = 1003 + self.next() % 41;
            f64::from_bits((e << 52) | (self.next() & 0x000F_FFFF_FFFF_FFFF))
        }
    }

    /// The reciprocal and the division against their derived bounds, on
    /// dense significands (the stress pattern of the product tests: a value
    /// built as a product of dense doubles fills the 192-bit significand far
    /// past double precision). The residuals q·D − E and D·r − 1 are formed
    /// with the existing multiplication and subtraction, whose own exact
    /// tests back them; their 2⁻¹⁹¹ truncations sit far below the asserted
    /// ceilings.
    #[test]
    fn wide_recip_and_div_stay_within_their_stated_bounds() {
        let one = Wide::from_f64(1.0);
        let mut rng = Rng(0x00D1_CE5E_ED00_0003);
        for _ in 0..1000 {
            let d = Wide::from_f64(rng.dense())
                .mul(Wide::from_f64(rng.dense()))
                .mul(Wide::from_f64(rng.dense()));
            let e = Wide::from_f64(rng.dense()).mul(Wide::from_f64(rng.dense()));
            let r = d.recip();
            let res_r = d.mul(r).sub(one);
            assert!(
                res_r.is_zero() || res_r.exp <= -187,
                "recip residual 2^{} relative",
                res_r.exp
            );
            let q = e.div(d);
            let res_q = q.mul(d).sub(e);
            assert!(
                res_q.is_zero() || res_q.exp - e.exp <= -186,
                "div residual 2^{} relative",
                res_q.exp - e.exp
            );
        }
    }

    /// The square root against its derived bound, on dense significands
    /// (products of three dense doubles, spread over exponents −60 to 60 and
    /// beyond the double range): the residual s·s − v, formed with the
    /// existing multiplication and subtraction, must stay within
    /// 2·2⁻¹⁸⁸ of v plus their own truncations. Also checks that the
    /// result's scale is right far outside the double range, and that the
    /// reciprocal, which normalizes its exponent the same way, holds there.
    #[test]
    fn wide_sqrt_stays_within_its_stated_bound() {
        let mut rng = Rng(0x00D1_CE5E_ED00_0005);
        for i in 0..1000 {
            let mut v = Wide::from_f64(rng.dense())
                .mul(Wide::from_f64(rng.dense()))
                .mul(Wide::from_f64(rng.dense()));
            if i % 4 == 0 {
                v.exp += 1500; // beyond the double range
            } else if i % 4 == 1 {
                v.exp -= 1501;
            }
            let s = v.square_root();
            let res = s.mul(s).sub(v);
            assert!(
                res.is_zero() || res.exp - v.exp <= -186,
                "sqrt residual 2^{} relative at exponent {}",
                res.exp - v.exp,
                v.exp
            );
            assert!(
                (2 * s.exp - v.exp).abs() <= 1,
                "sqrt scale: root exponent {} for radicand exponent {}",
                s.exp,
                v.exp
            );
            // The reciprocal admits any exponent too.
            let r = v.recip();
            let res_r = v.mul(r).sub(Wide::from_f64(1.0));
            assert!(
                res_r.is_zero() || res_r.exp <= -187,
                "recip residual 2^{} at exponent {}",
                res_r.exp,
                v.exp
            );
        }
    }

    /// Perfect squares and powers of four come out exact (the seed is exact
    /// or the residual vanishes), and closed-form roots round correctly.
    #[test]
    fn wide_sqrt_exact_and_closed_form_roots() {
        for (v, want) in [
            (4.0_f64, 2.0_f64),
            (0.25, 0.5),
            (9.0, 3.0),
            (152_399_025.0, 12_345.0),
            (f64::from_bits(1), f64::from_bits(0x1E60_0000_0000_0000)), // √2^-1074 = 2^-537
        ] {
            let s = Wide::from_f64(v).square_root();
            assert_eq!(s.to_f64().to_bits(), want.to_bits(), "sqrt {v:e}");
        }
        // √2 and √3, correctly rounded.
        for (v, want) in [
            (2.0_f64, 0x3FF6_A09E_667F_3BCD_u64),
            (3.0, 0x3FFB_B67A_E858_4CAA),
        ] {
            assert_eq!(
                Wide::from_f64(v).square_root().to_f64().to_bits(),
                want,
                "sqrt {v}"
            );
        }
    }

    /// Divisors that are powers of two leave every step exact (the seed is
    /// exact, so the first bracket is exactly zero and the iterations change
    /// nothing), and quotients known in closed form round to their correctly
    /// rounded doubles, since 2⁻¹⁸⁷ is far inside these values' rounding
    /// intervals.
    #[test]
    fn wide_div_exact_and_closed_form_quotients() {
        // Powers of two: exact.
        for (e, d, want) in [
            (3.5_f64, 0.5, 7.0_f64),
            (10.0, 4.0, 2.5),
            (-1.0, 8.0, -0.125),
        ] {
            let q = Wide::from_f64(e).div(Wide::from_f64(d));
            assert_eq!(q.to_f64().to_bits(), want.to_bits(), "{e}/{d}");
        }
        // Closed forms: the correctly rounded doubles of 1/3, 22/7, 6/3.
        let cases: [(f64, f64, u64); 3] = [
            (1.0, 3.0, 0x3FD5555555555555),
            (22.0, 7.0, 0x4009249249249249),
            (6.0, 3.0, 0x4000000000000000),
        ];
        for (e, d, want) in cases {
            let q = Wide::from_f64(e).div(Wide::from_f64(d));
            assert_eq!(q.to_f64().to_bits(), want, "{e}/{d}");
        }
    }

    #[test]
    fn wide_carries_more_precision_than_a_double() {
        // small = 1 + 2^-52 (one ulp above 1, representable). Its square is
        // 1 + 2^-51 + 2^-104; the cross term 2^-104 only survives in the
        // wide number, where a double would round it away.
        let small = 1.0 + f64::from_bits((1023_u64 - 52) << 52);
        let prod = Wide::from_f64(small).mul(Wide::from_f64(small));
        let minus_one = prod.sub(Wide::from_f64(1.0));
        let lead = f64::from_bits((1023_u64 - 51) << 52); // 2^-51
        assert_eq!(
            minus_one.to_f64().to_bits(),
            lead.to_bits(),
            "rounds to 2^-51 as a double"
        );
        let residual = minus_one.sub(Wide::from_f64(lead));
        assert!(!residual.is_zero(), "but the 2^-104 cross term is kept");
    }
}
