// src/arith/wide320.rs

//! The `empirical` tier's accurate-path number: a sign, a 320-bit
//! significand in five `u64` limbs, and an `i32` exponent. It serves
//! `atan2`'s accurate path, whose budget must sit far below the proven
//! functions' 2⁻¹⁶⁷ target: with no completeness statement for `atan2`'s
//! data, the estimate that a missed hard case is implausible rests on the
//! path resolving a long run of identical bits past the rounding bit, so
//! the path carries 320 bits where the proven functions carry 192.
//!
//! The 192-bit number in `wide.rs` is untouched: this type sits beside it,
//! so no proven function's code changes. The two share their design; the
//! bounds below are derived afresh for this width.
//!
//! The value is `(-1)^sign · m · 2^(exp − 319)`, where `m` is the 320-bit
//! integer of the limbs, most significant first. A nonzero value is
//! **normalized**: bit 319 (the top bit of `limbs[0]`) is set, so
//! `m ∈ [2^319, 2^320)` and the value lies in `[2^exp, 2^(exp+1))`. Zero is
//! all-zero limbs with `sign = false`.
//!
//! # Per-operation bound
//!
//! Each operation truncates its result to 320 bits, losing at most one
//! unit in the last place, below 2⁻³¹⁹ relative (the proof is at each
//! operation). `atan2`'s budget chains a bounded number of these.
//!
//! # Scope
//!
//! Addition, subtraction, multiplication, exact conversion from `f64`,
//! conversion to `f64` through the crate's own
//! [`round_parts`](crate::primitives::exact::round_parts), which rounds
//! once and handles subnormal results and overflow, and a Newton
//! reciprocal with the division built on it, each with its own derived
//! bound at its definition.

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
              the normalization invariant (leading-zero counts <= 320, \
              exponents within i32 by construction)"
)]

use crate::primitives::exact::round_parts;

/// A sign, a 320-bit significand (five limbs, most significant first), and
/// a base-2 exponent. See the module docs for the exact value.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Wide320 {
    pub(crate) sign: bool,
    pub(crate) limbs: [u64; 5],
    pub(crate) exp: i32,
}

/// The position of the significand's implicit binary point: the value is
/// `m · 2^(exp − OFFSET)`.
const OFFSET: i32 = 319;

impl Wide320 {
    /// Zero.
    pub(crate) const ZERO: Self = Self {
        sign: false,
        limbs: [0; 5],
        exp: 0,
    };

    /// True when every limb is zero.
    #[inline]
    pub(crate) const fn is_zero(&self) -> bool {
        let [a0, a1, a2, a3, a4] = self.limbs;
        a0 == 0 && a1 == 0 && a2 == 0 && a3 == 0 && a4 == 0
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
        // Place the up-to-53-bit significand with its top set bit at bit
        // 319: mant's top set bit is at some position t <= 52; shift so
        // t -> 319. With limbs = mant * 2^shift the value is
        // limbs * 2^(exp - 319) exactly when exp = e + 319 - shift.
        let t = 63 - mant.leading_zeros() as i32;
        let shift = (OFFSET - t) as u32; // 267..319
        let limbs = shl320([0, 0, 0, 0, mant], shift);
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

    /// Addition. Subtraction is `a.add(b.neg())`.
    ///
    /// The operands are aligned to the larger exponent; the smaller's bits
    /// shifted past the 320-bit window merge into a sticky flag. Like signs
    /// add the significands (a carry out raises the exponent by one);
    /// unlike signs subtract the smaller magnitude from the larger and
    /// renormalize. The discarded alignment bits lie strictly below the
    /// result's last place, so the truncation is at most one unit there,
    /// below 2⁻³¹⁹ relative.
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
        if shift >= 320 {
            // lo is entirely below hi's last place: hi, with lo as sticky.
            return hi.absorb_sticky(true);
        }
        let (lo_aligned, lo_sticky) = shr320(lo.limbs, shift);
        if hi.sign == lo.sign {
            let (sum, carry) = add320(hi.limbs, lo_aligned);
            if carry {
                // 321 bits: shift right one, exponent up one, LSB to sticky.
                let (shifted, s2) = shr320_with_top(sum);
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
            let hi_ge = shift > 0 || ge320(hi.limbs, lo_aligned);
            let (big, small, sign) = if hi_ge {
                (hi.limbs, lo_aligned, hi.sign)
            } else {
                (lo_aligned, hi.limbs, lo.sign)
            };
            let diff = sub320(big, small);
            if diff[0] == 0 && diff[1] == 0 && diff[2] == 0 && diff[3] == 0 && diff[4] == 0 {
                return Self::ZERO; // exact cancellation (the sticky bits are below the last place and cannot revive a zero head here)
            }
            let lz = clz320(diff);
            let limbs = shl320(diff, lz);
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

    /// Multiplication. The 320 x 320 -> 640-bit product is normalized and
    /// truncated to 320 bits, losing at most one unit in the last place,
    /// below 2⁻³¹⁹ relative.
    #[inline]
    pub(crate) const fn mul(self, b: Self) -> Self {
        if self.is_zero() || b.is_zero() {
            return Self::ZERO;
        }
        let prod = mul320(self.limbs, b.limbs); // [u64; 10], top-first
        // Both operands are normalized (top bit at 319), so the product's
        // top set bit is at 638 or 639. Normalize to put it at 639, then
        // take the top 320 bits; as in the 192-bit number, the unit works
        // out to exp = self.exp + b.exp + 1 - lz.
        let lz = clz640(prod); // 0 or 1
        let shifted = shl640(prod, lz);
        let (limbs, sticky) = top320_of640(shifted);
        let exp = self.exp + b.exp + 1 - lz as i32;
        Self {
            sign: self.sign != b.sign,
            limbs,
            exp,
        }
        .absorb_sticky(sticky)
    }

    /// The reciprocal 1/self, by a double-precision seed and three Newton
    /// steps y <- y + y·(1 − self·y), using only this type's multiplication
    /// and subtraction.
    ///
    /// **Precondition:** self is nonzero. Any exponent is admitted: the
    /// iteration runs on the significand alone, M in [1, 2) (the same
    /// limbs with exponent 0), and the result's exponent is then lowered
    /// by self's, which is exact. The seed's double division runs on M, a
    /// normal double in [1, 2), so no double here is ever subnormal.
    ///
    /// **Bound:** the relative error is at most 2⁻³¹⁵. Write D = M for the
    /// scaled value and eᵢ = 1 − D·yᵢ for the relative defect after step i:
    /// - The seed: `to_f64` and the double division each round once, so
    ///   y₀ = (1/D)·(1 + γ) with |γ| ≤ 2u·(1 + u) (u = 2⁻⁵³), and
    ///   |e₀| ≤ 2⁻⁵¹.
    /// - Each step's bracket t = 1 − fl(D·y): the multiplication truncates
    ///   by at most 2⁻³¹⁹ of |D·y| ≤ 1 + 2⁻⁵⁰ and the subtraction by at
    ///   most 2⁻³¹⁹ of the small result, so t = e + α with |α| ≤ 2⁻³¹⁷.
    /// - Each step's update y′ = fl(y + fl(y·t)): the inner product
    ///   truncates by at most 2⁻³¹⁹·|y·t| and the addition by at most
    ///   2⁻³¹⁹·|y′|. Exactly, y·(1 + e) would square the defect, so
    ///   |e′| ≤ e² + |α| + 2.1·2⁻³¹⁹.
    /// - Step one: |e₁| ≤ 2⁻¹⁰² + 2⁻³¹⁶ ≤ 2⁻¹⁰¹. Step two: |e₂| ≤ 2⁻²⁰² +
    ///   2⁻³¹⁶ ≤ 2⁻²⁰¹. Step three: |e₃| ≤ 2⁻⁴⁰² + 2⁻³¹⁷ + 2.1·2⁻³¹⁹ ≤
    ///   2⁻³¹⁶: the truncations, not the iteration, set the floor. The
    ///   result is (1/D)·(1 − e₃)·(1 + O(2⁻³¹⁹)), within 2⁻³¹⁵ relative.
    #[inline]
    pub(crate) const fn recip(self) -> Self {
        let d = Self {
            sign: self.sign,
            limbs: self.limbs,
            exp: 0,
        };
        let one = Self::from_f64(1.0);
        let mut y = Self::from_f64(1.0 / d.to_f64());
        let mut i = 0;
        while i < 3 {
            let t = one.sub(d.mul(y));
            y = y.add(y.mul(t));
            i += 1;
        }
        y.exp -= self.exp;
        y
    }

    /// Division self/b: the product with [`Wide320::recip`]. **Bound:** the
    /// reciprocal's 2⁻³¹⁵ plus this multiplication's 2⁻³¹⁹ truncation, at
    /// most 2⁻³¹⁴ relative, for any nonzero `b`.
    #[inline]
    pub(crate) const fn div(self, b: Self) -> Self {
        self.mul(b.recip())
    }

    /// Folds a dropped-low-bits flag into the significand's last bit so
    /// that the final rounding sees it. Setting the last bit moves the
    /// value by less than its own last place, which is the truncation
    /// already bounded at each operation; it only ensures a tie is never
    /// read as exact.
    #[inline]
    const fn absorb_sticky(mut self, sticky: bool) -> Self {
        if sticky && !self.is_zero() {
            self.limbs[4] |= 1;
        }
        self
    }

    /// The nearest `f64`, rounded once. The top 128 bits of the significand
    /// and their exponent go to `round_parts`; the three lower limbs and
    /// the sticky bit they carry become the sticky flag, so the single
    /// rounding is round-to-nearest-even over the whole value. The sign is
    /// applied by negation, which is exact and, rounding being symmetric,
    /// correct.
    #[inline]
    pub(crate) const fn to_f64(self) -> f64 {
        if self.is_zero() {
            return 0.0;
        }
        let [a0, a1, a2, a3, a4] = self.limbs;
        let sig = ((a0 as u128) << 64) | a1 as u128; // top 128 bits
        // value = sig · 2^(exp − 319 + 192) + tail · 2^(exp − 319)
        let e = (self.exp - OFFSET + 192) as i64;
        let mag = round_parts(sig, e, a2 != 0 || a3 != 0 || a4 != 0);
        if self.sign { -mag } else { mag }
    }
}

/// A 320-bit number from its table literal, exactly: a sign (`+` or `-`),
/// the 80 hexadecimal digits of the 320-bit integer m (most significant
/// first), `p`, and the decimal exponent e, for the value
/// `(-1)^sign · m · 2^(e − 319)`, the module's own representation. Each
/// digit fills four bits of a limb, so nothing rounds.
///
/// It serves the generated tables of the 320-bit log and exp kernels, whose
/// statics it initializes at compile time, so a malformed literal fails the
/// build rather than a call; nothing calls it at run time. A literal with a
/// zero significand must be written with exponent 0, and any other must
/// have its top bit set, so every table value is normalized as the
/// arithmetic above assumes; a literal breaking either rule also fails the
/// build.
pub(crate) const fn w320(lit: &str) -> Wide320 {
    let b = lit.as_bytes();
    assert!(b.len() > 82 && (b[0] == b'+' || b[0] == b'-') && b[81] == b'p');
    let mut limbs = [0_u64; 5];
    let mut i = 0;
    while i < 80 {
        let c = b[1 + i];
        let d = match c {
            b'0'..=b'9' => c - b'0',
            b'A'..=b'F' => c - b'A' + 10,
            _ => panic!("not an upper-case hexadecimal digit"),
        };
        limbs[i / 16] = (limbs[i / 16] << 4) | d as u64;
        i += 1;
    }
    let mut k = 82;
    let negative = b[k] == b'-';
    if negative {
        k += 1;
    }
    let mut e: i32 = 0;
    while k < b.len() {
        assert!(b[k].is_ascii_digit());
        e = e * 10 + (b[k] - b'0') as i32;
        k += 1;
    }
    let w = Wide320 {
        sign: b[0] == b'-',
        limbs,
        exp: if negative { -e } else { e },
    };
    if w.is_zero() {
        assert!(w.exp == 0 && !w.sign, "zero is +0 with exponent 0");
    } else {
        assert!(
            w.limbs[0] >> 63 == 1,
            "a nonzero literal must be normalized"
        );
    }
    w
}

// ===========================================================================
// Limb arithmetic: all const, operating on fixed-width big-endian arrays
// ===========================================================================

/// 320-bit addition; returns the sum and the carry out of bit 319.
#[inline]
const fn add320(a: [u64; 5], b: [u64; 5]) -> ([u64; 5], bool) {
    let mut out = [0u64; 5];
    let mut carry = false;
    let mut i = 4_i32;
    while i >= 0 {
        let k = i as usize;
        let (s, c1) = a[k].overflowing_add(b[k]);
        let (s, c2) = s.overflowing_add(carry as u64);
        out[k] = s;
        carry = c1 || c2;
        i -= 1;
    }
    (out, carry)
}

/// 320-bit subtraction, a >= b assumed (no borrow out).
#[inline]
const fn sub320(a: [u64; 5], b: [u64; 5]) -> [u64; 5] {
    let mut out = [0u64; 5];
    let mut borrow = false;
    let mut i = 4_i32;
    while i >= 0 {
        let k = i as usize;
        let (d, b1) = a[k].overflowing_sub(b[k]);
        let (d, b2) = d.overflowing_sub(borrow as u64);
        out[k] = d;
        borrow = b1 || b2;
        i -= 1;
    }
    out
}

/// a >= b as 320-bit integers.
#[inline]
const fn ge320(a: [u64; 5], b: [u64; 5]) -> bool {
    let mut i = 0;
    while i < 5 {
        if a[i] != b[i] {
            return a[i] > b[i];
        }
        i += 1;
    }
    true
}

/// Count leading zeros of a 320-bit integer (320 when zero).
#[inline]
const fn clz320(a: [u64; 5]) -> u32 {
    let mut i = 0;
    while i < 5 {
        if a[i] != 0 {
            return i as u32 * 64 + a[i].leading_zeros();
        }
        i += 1;
    }
    320
}

/// Shift a 320-bit integer left by `n` (0..320), dropping bits above 319.
/// Word-granular shifts (`n` a multiple of 64) are handled, as a naive
/// `a[i] << n` would turn into an out-of-range shift.
#[inline]
const fn shl320(a: [u64; 5], n: u32) -> [u64; 5] {
    if n == 0 {
        return a;
    }
    let w = (n / 64) as usize;
    let b = n % 64;
    let mut out = [0u64; 5];
    let mut i = 0;
    while i < 5 {
        if i + w < 5 {
            let mut v = a[i + w] << b;
            if b != 0 && i + w + 1 < 5 {
                v |= a[i + w + 1] >> (64 - b);
            }
            out[i] = v;
        }
        i += 1;
    }
    out
}

/// Shift right by `n` (0..320); returns the result and whether any one bit
/// was shifted out.
#[inline]
const fn shr320(a: [u64; 5], n: u32) -> ([u64; 5], bool) {
    if n == 0 {
        return (a, false);
    }
    let sticky = low_bits_set320(a, n);
    let w = (n / 64) as usize;
    let b = n % 64;
    let mut out = [0u64; 5];
    let mut i = 4_i32;
    while i >= 0 {
        let k = i as usize;
        if k >= w {
            let src = k - w;
            let mut v = a[src] >> b;
            if b != 0 && src >= 1 {
                v |= a[src - 1] << (64 - b);
            }
            out[k] = v;
        }
        i -= 1;
    }
    (out, sticky)
}

/// Shift right by one, reporting sticky, where the input may hold a bit
/// above 319 (used after an add carry): the carry bit becomes the new top
/// bit and the dropped LSB becomes sticky.
#[inline]
const fn shr320_with_top(a: [u64; 5]) -> ([u64; 5], bool) {
    let sticky = a[4] & 1 != 0;
    let (mut shifted, _) = shr320(a, 1);
    shifted[0] |= 1 << 63; // the carry bit becomes the new top bit
    (shifted, sticky)
}

/// Whether any of the lowest `n` bits (1..=320) of a 320-bit integer is set.
#[inline]
const fn low_bits_set320(a: [u64; 5], n: u32) -> bool {
    let mut i = 4_i32;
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

/// 320 x 320 -> 640-bit product, ten limbs, most significant first.
///
/// Schoolbook multiply with carry propagation: each limb of `a` is
/// multiplied through all of `b` with a running 64-bit carry, so no
/// accumulator exceeds a `u128`. (Accumulating whole column sums into one
/// `u128` would overflow: a middle column holds five full products.)
#[inline]
const fn mul320(a: [u64; 5], b: [u64; 5]) -> [u64; 10] {
    // Little-endian limbs (index 0 least significant) for the inner loop.
    let al = [a[4], a[3], a[2], a[1], a[0]];
    let bl = [b[4], b[3], b[2], b[1], b[0]];
    let mut r = [0u64; 10]; // little-first
    let mut i = 0;
    while i < 5 {
        let mut carry: u128 = 0;
        let mut j = 0;
        while j < 5 {
            let cur = r[i + j] as u128 + al[i] as u128 * bl[j] as u128 + carry;
            r[i + j] = cur as u64;
            carry = cur >> 64;
            j += 1;
        }
        r[i + 5] = carry as u64; // r[i+5] is untouched before this assignment
        i += 1;
    }
    [r[9], r[8], r[7], r[6], r[5], r[4], r[3], r[2], r[1], r[0]]
}

/// Leading zeros of a 640-bit integer (expected 0 or 1 for a product of two
/// normalized 320-bit values).
#[inline]
const fn clz640(a: [u64; 10]) -> u32 {
    let mut i = 0;
    while i < 10 {
        if a[i] != 0 {
            return i as u32 * 64 + a[i].leading_zeros();
        }
        i += 1;
    }
    640
}

/// Shift a 640-bit integer left by `n` (0..640), dropping bits above 639.
/// Word-granular shifts are handled, as in [`shl320`].
#[inline]
const fn shl640(a: [u64; 10], n: u32) -> [u64; 10] {
    if n == 0 {
        return a;
    }
    let w = (n / 64) as usize;
    let b = n % 64;
    let mut out = [0u64; 10];
    let mut i = 0;
    while i < 10 {
        if i + w < 10 {
            let mut v = a[i + w] << b;
            if b != 0 && i + w + 1 < 10 {
                v |= a[i + w + 1] >> (64 - b);
            }
            out[i] = v;
        }
        i += 1;
    }
    out
}

/// The top 320 bits of a 640-bit integer, and whether any lower bit is set.
#[inline]
const fn top320_of640(a: [u64; 10]) -> ([u64; 5], bool) {
    let sticky = a[5] != 0 || a[6] != 0 || a[7] != 0 || a[8] != 0 || a[9] != 0;
    ([a[0], a[1], a[2], a[3], a[4]], sticky)
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
#[allow(
    clippy::unreadable_literal,
    reason = "320-bit significands are written as whole 64-bit limbs"
)]
mod tests {
    use super::{Wide320, w320};

    #[test]
    fn wide320_from_to_f64_round_trips_exact_doubles() {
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
            let w = Wide320::from_f64(x);
            assert_eq!(w.to_f64().to_bits(), x.to_bits(), "round trip {x:e}");
        }
    }

    #[test]
    fn wide320_add_matches_exact_small_sums() {
        // Sums that are exactly representable must round-trip exactly.
        let cases = [
            (1.0, 2.0),
            (1.0, 0.5),
            (3.0, -1.0),
            (1.0, f64::from_bits(0x3CA0_0000_0000_0000)),
            (1e10, 1.0),
        ];
        for (a, b) in cases {
            let w = Wide320::from_f64(a).add(Wide320::from_f64(b));
            assert_eq!(w.to_f64().to_bits(), (a + b).to_bits(), "add {a:e} + {b:e}");
        }
    }

    #[test]
    fn wide320_sub_cancellation_is_exact() {
        // Sterbenz: a - b exact when b/2 <= a <= 2b.
        let a = 1.0 + f64::from_bits(0x3CA0_0000_0000_0000);
        let b = 1.0;
        let w = Wide320::from_f64(a).sub(Wide320::from_f64(b));
        assert_eq!(w.to_f64().to_bits(), (a - b).to_bits());
        let w2 = Wide320::from_f64(1.0).sub(Wide320::from_f64(1.0));
        assert!(w2.is_zero());
    }

    #[test]
    fn wide320_mul_matches_exact_products() {
        let cases = [(2.0, 3.0), (0.5, 0.5), (1.5, 1.5), (-2.0, 1.25), (1e5, 1e5)];
        for (a, b) in cases {
            let w = Wide320::from_f64(a).mul(Wide320::from_f64(b));
            assert_eq!(w.to_f64().to_bits(), (a * b).to_bits(), "mul {a:e} * {b:e}");
        }
    }

    #[test]
    fn wide320_mul_full_width_matches_expected() {
        // Two dense full-width significands (pi's leading bits and the
        // golden-ratio fraction's, each extended with dense tails). The
        // expected limbs are the top 320 bits of the exact 640-bit integer
        // product of the two significands, computed in exact integer
        // arithmetic. A dropped carry anywhere in the schoolbook loop
        // lands far above the sticky bit.
        let a = Wide320 {
            sign: false,
            limbs: [
                0xC90FDAA22168C234,
                0xC4C6628B80DC1CD1,
                0x29024E088A67CC74,
                0x020BBEA63B139B22,
                0x514A08798E3404DD,
            ],
            exp: 1,
        };
        let b = Wide320 {
            sign: false,
            limbs: [
                0x9E3779B97F4A7C15,
                0xF39CC0605CEDC834,
                0x1082276BF3A27251,
                0xF86C6A11D0C18E95,
                0x2767F0B153D27B7F,
            ],
            exp: -1,
        };
        let p = a.mul(b);
        assert_eq!(p.limbs[0], 0xF886B5E47071A7A7, "limb0");
        assert_eq!(p.limbs[1], 0x008283F37ACA9E63, "limb1");
        assert_eq!(p.limbs[2], 0xB2550485AB0E9DF8, "limb2");
        assert_eq!(p.limbs[3], 0x7AFF2107D0BD4DE6, "limb3");
        // The last limb carries the folded sticky bit, so compare it up to
        // that bit.
        assert_eq!(
            p.limbs[4] | 1,
            0xDA5D3C80979D6AEF | 1,
            "limb4 (sticky in bit 0)"
        );
        assert_eq!(p.exp, 0, "exp");
    }

    #[test]
    fn wide320_add_carry_and_borrow_across_all_limbs() {
        // All-ones plus one ulp of itself: the carry must ripple through
        // all five limbs and raise the exponent.
        let all = Wide320 {
            sign: false,
            limbs: [u64::MAX; 5],
            exp: 0,
        };
        let one_ulp = Wide320 {
            sign: false,
            limbs: [1 << 63, 0, 0, 0, 0],
            exp: -319,
        };
        let s = all.add(one_ulp);
        assert_eq!(s.exp, 1, "carry raises the exponent");
        assert_eq!(s.limbs[0], 1 << 63, "renormalized head");
        // The same pair subtracted: the borrow must ripple back.
        let d = all.sub(one_ulp);
        assert_eq!(d.exp, 0);
        assert_eq!(
            d.limbs,
            [u64::MAX, u64::MAX, u64::MAX, u64::MAX, u64::MAX - 1]
        );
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
    /// dense significands (a value built as a product of dense doubles
    /// fills the 320-bit significand far past double precision). The
    /// residuals q·D − E and D·r − 1 are formed with the existing
    /// multiplication and subtraction, whose own exact tests back them;
    /// their 2⁻³¹⁹ truncations sit far below the asserted ceilings.
    #[test]
    fn wide320_recip_and_div_stay_within_their_stated_bounds() {
        let one = Wide320::from_f64(1.0);
        let mut rng = Rng(0x00D1_CE5E_ED32_0003);
        for i in 0..500 {
            let mut d = Wide320::from_f64(rng.dense())
                .mul(Wide320::from_f64(rng.dense()))
                .mul(Wide320::from_f64(rng.dense()))
                .mul(Wide320::from_f64(rng.dense()))
                .mul(Wide320::from_f64(rng.dense()));
            if i % 4 == 0 {
                d.exp += 1500; // beyond the double range
            } else if i % 4 == 1 {
                d.exp -= 1501;
            }
            let e = Wide320::from_f64(rng.dense()).mul(Wide320::from_f64(rng.dense()));
            let r = d.recip();
            let res_r = d.mul(r).sub(one);
            assert!(
                res_r.is_zero() || res_r.exp <= -314,
                "recip residual 2^{} relative at exponent {}",
                res_r.exp,
                d.exp
            );
            let q = e.div(d);
            let res_q = q.mul(d).sub(e);
            assert!(
                res_q.is_zero() || res_q.exp - e.exp <= -313,
                "div residual 2^{} relative",
                res_q.exp - e.exp
            );
        }
    }

    /// Divisors that are powers of two leave every step exact (the seed is
    /// exact, so the first bracket is exactly zero and the iterations
    /// change nothing), and quotients known in closed form round to their
    /// correctly rounded doubles, since 2⁻³¹⁴ is far inside these values'
    /// rounding intervals.
    #[test]
    fn wide320_div_exact_and_closed_form_quotients() {
        for (e, d, want) in [
            (3.5_f64, 0.5, 7.0_f64),
            (10.0, 4.0, 2.5),
            (-1.0, 8.0, -0.125),
        ] {
            let q = Wide320::from_f64(e).div(Wide320::from_f64(d));
            assert_eq!(q.to_f64().to_bits(), want.to_bits(), "{e}/{d}");
        }
        let cases: [(f64, f64, u64); 3] = [
            (1.0, 3.0, 0x3FD5555555555555),
            (22.0, 7.0, 0x4009249249249249),
            (6.0, 3.0, 0x4000000000000000),
        ];
        for (e, d, want) in cases {
            let q = Wide320::from_f64(e).div(Wide320::from_f64(d));
            assert_eq!(q.to_f64().to_bits(), want, "{e}/{d}");
        }
    }

    #[test]
    fn wide320_carries_more_precision_than_the_192_bit_number() {
        // small = 1 + 2^-52. Its fourth power carries the cross term
        // 6*2^-104 and, far below, 2^-208: only a number past 192 bits
        // keeps the 2^-208 term once the head is subtracted away.
        let small = Wide320::from_f64(1.0 + f64::from_bits((1023_u64 - 52) << 52));
        let sq = small.mul(small);
        let fourth = sq.mul(sq);
        // fourth = 1 + 4*2^-52 + 6*2^-104 + 4*2^-156 + 2^-208, exactly.
        let mut rest = fourth.sub(Wide320::from_f64(1.0));
        for (k, c) in [(52, 4.0), (104, 6.0), (156, 4.0)] {
            let term =
                Wide320::from_f64(c).mul(Wide320::from_f64(f64::from_bits((1023_u64 - k) << 52)));
            rest = rest.sub(term);
        }
        let last = f64::from_bits((1023_u64 - 208) << 52);
        assert_eq!(
            rest.to_f64().to_bits(),
            last.to_bits(),
            "the 2^-208 term survives"
        );
    }

    /// The table literal reads back exactly: doubles against `from_f64`
    /// (including a negative value, a subnormal, and a large exponent), a
    /// significand with every limb distinct against its limbs, and zero.
    #[test]
    fn wide320_literal_reads_exactly() {
        let same =
            |a: Wide320, b: Wide320| a.sign == b.sign && a.limbs == b.limbs && a.exp == b.exp;
        macro_rules! lit {
            ($head:literal, $exp:literal) => {
                concat!($head, "0000000000000000000000000000000000000000000000000000000000000000000000000000000", "p", $exp)
            };
        }
        for (text, x) in [
            (lit!("+8", "0"), 1.0),
            (lit!("-D", "1"), -3.25),
            (lit!("+8", "-1022"), f64::MIN_POSITIVE),
            (lit!("+8", "-1074"), f64::from_bits(1)),
            (
                lit!("+C", "1023"),
                1.5 * f64::from_bits(0x7FE0_0000_0000_0000),
            ),
        ] {
            assert!(same(w320(text), Wide320::from_f64(x)), "{text}");
        }
        let full = w320(
            "-FEDCBA98765432100123456789ABCDEF8000000000000001AAAAAAAAAAAAAAAA0000000000000003p-1074",
        );
        assert!(full.sign && full.exp == -1074);
        assert_eq!(
            full.limbs,
            [
                0xFEDC_BA98_7654_3210,
                0x0123_4567_89AB_CDEF,
                0x8000_0000_0000_0001,
                0xAAAA_AAAA_AAAA_AAAA,
                0x0000_0000_0000_0003,
            ]
        );
        assert!(w320(lit!("+0", "0")).is_zero());
    }
}
