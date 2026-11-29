// src/transcendental/circular/reduce.rs

//! Reduction modulo π/2 for the circular functions: x = k·(π/2) + r with
//! |r| ≤ π/4 (to a few units of rounding), and q = k mod 4, for every finite
//! double. The fast path returns r as a double-double; the accurate path
//! returns r in the 192-bit number. Both return q.
//!
//! # Fast path below `CW_T` = 2²⁰: Cody–Waite
//!
//! k = roundeven(x·(2/π)) in doubles. Any nearby integer works: the
//! product's rounding moves x·(2/π) by at most |x|·2⁻⁵² < 2⁻³² here, so k is
//! the nearest integer or, within 2⁻³² of a half-integer, its neighbor, and
//! |r| stays below π/4 + 2⁻³¹. The proof needs only that r = x − k·(π/2) is
//! formed accurately for the k actually used.
//!
//! π/2 = C₁ + C₂ + C₃ + δ, with C₁ and C₂ rounded to 32 significant bits (21
//! trailing zero bits) and C₃ the nearest double to the rest; the generator
//! asserts |δ| < 2⁻¹¹⁵ (it is about 2⁻¹²²·⁹). Below `CW_T`, k ≤ 2²⁰·(2/π) +
//! 1/2 < 2²⁰, so k·C₁ and k·C₂ are exact (at most 20 + 32 bits). Then:
//!
//! ```text
//! (s₁, e₁) = two_sum(x, −k·C₁)       exact
//! (s₂, e₂) = two_sum(s₁, −k·C₂)      exact
//! (p₃, ε₃) = two_product(k, C₃)      exact: p₃ + ε₃ = k·C₃
//! (s₃, e₃) = two_sum(s₂, −p₃)        exact
//! r        = s₃ + (((e₁ + e₂) + e₃) − ε₃)
//! ```
//!
//! So x − k·(C₁ + C₂ + C₃) = s₃ + e₁ + e₂ + e₃ − ε₃ exactly, and the only
//! errors are k·δ and the three roundings of the low sum:
//! - |k·δ| < 2²⁰·2⁻¹¹⁵ = 2⁻⁹⁵ (with the generated δ, under 2⁻¹⁰²·⁹);
//! - |s₁| < 1 (it is r plus k·(C₂ + C₃), at most 0.79 + 2⁻¹³), and so are
//!   |s₂| and |s₃|; each eᵢ is at most half an ulp of its sᵢ, at most 2⁻⁵⁴,
//!   and |ε₃| ≤ 2⁻¹⁰² (half an ulp of p₃ < 2⁻⁴⁸). The low sum is below
//!   2⁻⁵²·⁴, so each of its three roundings errs by at most 2⁻⁵³·2⁻⁵²·⁴, under
//!   2⁻¹⁰³·⁸ together;
//! - the final pairing is `Dd::from_sum`, exact.
//!
//! The absolute error A on r is therefore below 2⁻⁹⁵ + 2⁻¹⁰³·⁸ < 2⁻⁹⁴·⁹,
//! and with the generated δ below 2⁻¹⁰². The budget states `A_CW` = 2⁻⁹⁴
//! (the design allows at most 2⁻⁹²). For k = 0 (|x| below about π/4)
//! r = x exactly.
//!
//! # Small |r|: the fast path declines
//!
//! The fast reduction's error is absolute, so near a nonzero multiple of
//! π/2 its relative error grows. When k ≠ 0 and |rₕ| < `R_MIN` = 2⁻²⁰ the
//! fast path declines and the accurate path runs; elsewhere the relative
//! error is below 2⁻⁹⁴/2⁻²⁰ = 2⁻⁷⁴. (For k = 0, r = x exactly, so there is
//! nothing to decline.) The accurate reduction keeps full relative
//! precision down to the smallest |r| any double reaches, 2⁻⁶⁰·⁸⁸⁸.
//!
//! # Integer Payne–Hanek (fast path from `CW_T` up; accurate path everywhere)
//!
//! Write x = M·2ᴱ with M a 53-bit integer (fewer bits for a subnormal) and
//! E from −1074 to 971, and 2/π = Σⱼ bⱼ·2⁻ʲ (j ≥ 1; `TWO_OVER_PI_BITS`).
//! Then x·(2/π) = Σⱼ bⱼ·M·2^(E−j), and every term with j ≤ E − 2 is M times
//! a multiple of 4, which changes neither q nor r. So the window starts at
//! s = max(E − 1, 1): its L = 64n bits bₛ … b_(s+L−1) form an integer w, and
//!
//! ```text
//! x·(2/π) ≡ M·w·2^(−F)  (mod 4),   F = s + L − 1 − E,
//! ```
//!
//! up to the dropped tail Σ_{j ≥ s+L} bⱼ·M·2^(E−j) < M·2^(E−s−L+1) ≤ 2^(55−L)
//! (both cases of s give E − s ≤ 1, and M < 2⁵³). The product P = M·w is
//! formed **exactly** in integers (53 + L bits). For s = E − 1, F = L − 2;
//! for s = 1 (E ≤ 2, so no bits are skipped), F = L − E ≥ L − 2. Either way
//! the two bits of P at F and F + 1 are k mod 4 (zero when F is past P's
//! width), and the low F bits are the fraction. Rounding k to nearest: if
//! bit F − 1 is set, k gains one and the fraction becomes its complement,
//! negative, so f ∈ [−1/2, 1/2) and r = f·(π/2).
//!
//! The window's limbs come from `TWO_OVER_PI_BITS` at bit offset s − 1: limb
//! index (s − 1)/64 and shift (s − 1) mod 64. At E = 971 (the largest
//! double), s = 970, so the window reads limbs 15 through 15 + n, at most
//! limb 20 of the 24; at E ≤ 2 it reads from the first. For every E from
//! −1074 to 971 the window is therefore inside the table, and its first bit
//! is exactly the first bit whose term is not a multiple of 4.
//!
//! - **Accurate path, n = 5 (L = 320):** f's absolute error is below 2⁻²⁶⁵,
//!   so r's is below 2⁻²⁶⁴·⁴. At the smallest |r| any double reaches,
//!   2⁻⁶⁰·⁸⁸⁸ (the full-range minimum, Handbook §11.2, p. 384), that is
//!   under 2⁻²⁰³ relative; for k = 0 (|x| < π/4) the tail is relative to f
//!   itself, under 2^(55−L)/2^(52+E)·2^E·(π/2), far smaller. The fraction is
//!   then truncated to 192 bits (2⁻¹⁹¹ relative) and multiplied by the
//!   192-bit π/2 (2⁻¹⁹¹ for the product, 2⁻¹⁹² for the constant). Total:
//!   under 2⁻¹⁸⁹ relative on r, for every finite double.
//! - **Fast path, n = 3 (L = 192):** f's absolute error is below 2⁻¹³⁷ and
//!   r's below 2⁻¹³⁶·⁴. The fraction's top 106 bits become a double-double
//!   (truncation under 2⁻¹⁰⁵ relative) and are multiplied by the
//!   double-double π/2 (the constant within 2⁻¹⁰⁶ relative, the product 7u²):
//!   under 2⁻¹⁰² relative plus 2⁻¹³⁶·⁴ absolute, far inside `A_CW`.
//!
//! The constant's relative error carries into r's relative error, not its
//! absolute error, so it never meets the cancellation that produced r.

#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_possible_wrap,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss,
    reason = "the reduction's integer bookkeeping: k < 2^20 below CW_T (exact \
              in f64 and i64), q in 0..4, E in -1074..=971, s - 1 in 0..=969 \
              so limb indices stay in 0..24, F in 318..=1394, shifts below 64, \
              and 53-bit significand pieces converted to f64 exactly; each \
              bound is in the rustdoc"
)]

use super::trig_tables as t;
use crate::arith::dd::Dd;
use crate::arith::eft::{two_product, two_sum};
use crate::arith::wide::Wide;
use crate::primitives::round::roundeven;

/// The fast reduction's absolute error on r, below `CW_T` (see the module
/// doc: under 2⁻⁹⁴·⁹, and under 2⁻¹⁰² with the generated δ). Above `CW_T`
/// the Payne–Hanek form's error is far smaller.
pub(in crate::transcendental) const A_CW: f64 = f64::from_bits((1023 - 94) << 52);

/// The fast path's reduced argument: q = k mod 4 and r as a double-double.
#[derive(Clone, Copy)]
pub(in crate::transcendental) struct FastReduced {
    /// k mod 4.
    pub(in crate::transcendental) q: u32,
    /// x − k·(π/2), within `A_CW` absolute, |r| ≤ π/4 + 2⁻³¹.
    pub(in crate::transcendental) r: Dd,
}

/// The fast reduction of a = |x| (finite, nonnegative): `None` when k ≠ 0
/// and |rₕ| < `R_MIN`, where the relative error could exceed 2⁻⁷⁴.
#[inline]
pub(in crate::transcendental) const fn reduce_fast(a: f64) -> Option<FastReduced> {
    let red = if a < t::CW_T {
        cody_waite(a)
    } else {
        payne_hanek_dd(a)
    };
    let small = red.r.hi < t::R_MIN && red.r.hi > -t::R_MIN;
    if red.k_nonzero && small {
        return None;
    }
    Some(FastReduced { q: red.q, r: red.r })
}

/// A fast reduction together with whether k was nonzero (the decline test
/// needs it; for k = 0 the reduced argument is x itself, exact).
#[derive(Clone, Copy)]
pub(in crate::transcendental) struct FastParts {
    pub(in crate::transcendental) q: u32,
    pub(in crate::transcendental) r: Dd,
    pub(in crate::transcendental) k_nonzero: bool,
}

/// Cody–Waite for 0 ≤ a < `CW_T` (see the module doc).
#[inline]
pub(in crate::transcendental) const fn cody_waite(a: f64) -> FastParts {
    let kf = roundeven(a * t::TWO_OVER_PI);
    if kf == 0.0 {
        return FastParts {
            q: 0,
            r: Dd::from_f64(a),
            k_nonzero: false,
        };
    }
    // k < 2^20, so k·C₁ and k·C₂ are exact; two_product's operands are
    // far inside its range (k ≥ 1, C₃ near 2⁻⁶⁹).
    let (s1, e1) = two_sum(a, -(kf * t::CW_C1));
    let (s2, e2) = two_sum(s1, -(kf * t::CW_C2));
    let (p3, p3e) = two_product(kf, t::CW_C3);
    let (s3, e3) = two_sum(s2, -p3);
    let lo = ((e1 + e2) + e3) - p3e;
    FastParts {
        q: (kf as i64 & 3) as u32,
        r: Dd::from_sum(s3, lo),
        k_nonzero: true,
    }
}

/// The fast Payne–Hanek reduction (192-bit window) as a double-double.
#[inline]
pub(in crate::transcendental) const fn payne_hanek_dd(a: f64) -> FastParts {
    let red = payne_hanek(a, 3);
    let r = if red.exp == i32::MIN {
        Dd::from_f64(0.0) // f = 0: unreachable for any double (|r| > 2^-61), kept total
    } else {
        // The fraction's top 106 bits as two exact 53-bit pieces; the rest
        // is truncated (under 2^-105 relative).
        let top = red.mag[0];
        let next = red.mag[1];
        let hi_bits = top >> 11; // 53 bits
        let lo_bits = ((top & 0x7FF) << 42) | (next >> 22); // the next 53 bits
        let hi = hi_bits as f64 * pow2(red.exp - 52);
        let lo = lo_bits as f64 * pow2(red.exp - 105);
        let f = Dd::from_sum(hi, lo);
        let pi2 = Dd {
            hi: t::PI_2_HI,
            lo: t::PI_2_LO,
        };
        let r = f.mul(pi2);
        if red.neg {
            Dd {
                hi: -r.hi,
                lo: -r.lo,
            }
        } else {
            r
        }
    };
    FastParts {
        q: red.q,
        r,
        k_nonzero: red.k_nonzero,
    }
}

/// The accurate reduction of a = |x| (finite, nonnegative): q and r in the
/// 192-bit number, r within 2⁻¹⁸⁹ relative for every finite double.
#[inline]
pub(in crate::transcendental) const fn reduce_wide(a: f64) -> (u32, Wide) {
    let red = payne_hanek(a, 5);
    if red.exp == i32::MIN {
        return (red.q, Wide::ZERO); // unreachable (see payne_hanek_dd)
    }
    let f = Wide {
        sign: red.neg,
        limbs: [red.mag[0], red.mag[1], red.mag[2]],
        exp: red.exp,
    };
    // A dropped low part folds into the last bit, as the 192-bit number's
    // own operations do, so the final rounding never reads a tie as exact.
    let f = if red.sticky {
        Wide {
            sign: f.sign,
            limbs: [f.limbs[0], f.limbs[1], f.limbs[2] | 1],
            exp: f.exp,
        }
    } else {
        f
    };
    (red.q, f.mul(t::PI_2_WIDE))
}

/// The Payne–Hanek result: q, the fraction f = ±mag·2^(exp − 191) with mag
/// normalized (top bit of `mag[0]` set; `exp = i32::MIN` marks f = 0), the
/// sticky flag for bits below the three limbs, and whether k ≠ 0.
#[derive(Clone, Copy)]
pub(in crate::transcendental) struct PhParts {
    pub(in crate::transcendental) q: u32,
    pub(in crate::transcendental) neg: bool,
    pub(in crate::transcendental) mag: [u64; 3],
    pub(in crate::transcendental) exp: i32,
    pub(in crate::transcendental) sticky: bool,
    pub(in crate::transcendental) k_nonzero: bool,
}

/// Integer Payne–Hanek with an n-limb window (n = 3 or 5), for finite
/// a ≥ 0 (see the module doc for the window, F, and the bounds).
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "the names follow the module doc: x = M 2^E, s, n, P, F, q"
)]
pub(in crate::transcendental) const fn payne_hanek(a: f64, n: usize) -> PhParts {
    let bits = a.to_bits();
    let field = ((bits >> 52) & 0x7FF) as i32;
    let (m, e) = if field == 0 {
        (bits & 0x000F_FFFF_FFFF_FFFF, -1074_i32)
    } else {
        ((bits & 0x000F_FFFF_FFFF_FFFF) | 1 << 52, field - 1075)
    };
    let s = if e - 1 > 1 { e - 1 } else { 1 };
    let window = window_of(s, n);
    let p = mul_window(m, &window, n); // P = M·w, n + 1 limbs, top first
    let width = 64 * (n as i32 + 1); // P's width in bits
    let f_bits = s + 64 * n as i32 - 1 - e; // F
    // k mod 4 before rounding: bits F and F + 1 of P.
    let q0 = (bit(&p, n + 1, f_bits) | bit(&p, n + 1, f_bits + 1) << 1) as u32;
    let int_nonzero = f_bits < width && !high_bits_zero(&p, n + 1, f_bits);
    // The fraction: P mod 2^F.
    let mut frac = p;
    mask_low(&mut frac, n + 1, f_bits);
    let round_up = bit(&p, n + 1, f_bits - 1) == 1;
    if round_up {
        // f = fraction − 2^F: its magnitude is 2^F − fraction, the two's
        // complement of the fraction within F bits.
        negate(&mut frac, n + 1);
        mask_low(&mut frac, n + 1, f_bits);
    }
    let (mag, top, sticky) = normalize(&frac, n + 1);
    let exp = if top < 0 { i32::MIN } else { top - f_bits };
    PhParts {
        q: (q0 + if round_up { 1 } else { 0 }) & 3,
        neg: round_up,
        mag,
        exp,
        sticky,
        // For s > 1 the skipped bits alone make k nonzero (x ≥ 2^54).
        k_nonzero: s > 1 || int_nonzero || round_up,
    }
}

/// 2ᵏ as a double for −1022 ≤ k ≤ 1023.
#[inline]
const fn pow2(k: i32) -> f64 {
    f64::from_bits(((k + 1023) as u64) << 52)
}

/// The window of 2/π's bits s … s + 64n − 1 (s ≥ 1) as n limbs, top first.
#[inline]
const fn window_of(s: i32, n: usize) -> [u64; 6] {
    let off = (s - 1) as usize;
    let li = off / 64;
    let sh = (off % 64) as u32;
    let mut w = [0_u64; 6];
    let mut i = 0;
    while i < n {
        let hi = t::TWO_OVER_PI_BITS[li + i];
        let lo = t::TWO_OVER_PI_BITS[li + i + 1];
        w[i] = if sh == 0 {
            hi
        } else {
            (hi << sh) | (lo >> (64 - sh))
        };
        i += 1;
    }
    w
}

/// M·w exactly: M < 2⁵³ times an n-limb integer, n + 1 limbs, top first.
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "the names follow the module doc: P = M w over n limbs"
)]
const fn mul_window(m: u64, w: &[u64; 6], n: usize) -> [u64; 6] {
    let mut p = [0_u64; 6];
    let mut carry = 0_u128;
    let mut i = n;
    while i > 0 {
        i -= 1;
        let prod = (w[i] as u128) * (m as u128) + carry;
        p[i + 1] = prod as u64;
        carry = prod >> 64;
    }
    p[0] = carry as u64;
    p
}

/// Bit `b` (0 = least significant) of a `len`-limb integer, top first; 0
/// outside it (b < 0 or b ≥ 64·len).
#[inline]
const fn bit(p: &[u64; 6], len: usize, b: i32) -> u64 {
    if b < 0 || b >= 64 * len as i32 {
        return 0;
    }
    let limb = len - 1 - (b / 64) as usize;
    (p[limb] >> (b % 64)) & 1
}

/// True when every bit at position `b` or above is zero.
#[inline]
const fn high_bits_zero(p: &[u64; 6], len: usize, b: i32) -> bool {
    let mut copy = *p;
    // Clear the low b bits, then test for zero.
    let mut i = 0;
    while i < len {
        let lsb = 64 * (len - 1 - i) as i32; // weight of the limb's bit 0
        if lsb + 64 <= b {
            copy[i] = 0;
        } else if lsb < b {
            copy[i] &= !((1_u64 << (b - lsb)) - 1);
        }
        i += 1;
    }
    let mut j = 0;
    while j < len {
        if copy[j] != 0 {
            return false;
        }
        j += 1;
    }
    true
}

/// Keeps the low `b` bits of a `len`-limb integer (all of it when b is past
/// its width).
#[inline]
const fn mask_low(p: &mut [u64; 6], len: usize, b: i32) {
    let mut i = 0;
    while i < len {
        let lsb = 64 * (len - 1 - i) as i32;
        if lsb >= b {
            p[i] = 0;
        } else if lsb + 64 > b {
            p[i] &= (1_u64 << (b - lsb)) - 1;
        }
        i += 1;
    }
}

/// Limb i of a `len`-limb integer, or 0 past its end.
#[inline]
const fn limb_or_zero(p: &[u64; 6], len: usize, i: usize) -> u64 {
    if i < len { p[i] } else { 0 }
}

/// Two's-complement negation of a `len`-limb integer, modulo 2^(64·len).
#[inline]
const fn negate(p: &mut [u64; 6], len: usize) {
    let mut carry = 1_u64;
    let mut i = len;
    while i > 0 {
        i -= 1;
        let (v, c) = (!p[i]).overflowing_add(carry);
        p[i] = v;
        carry = c as u64;
    }
}

/// The top three limbs of a `len`-limb integer after shifting its top set
/// bit to bit 63 of the first, the position of that top bit (−1 for zero),
/// and whether any set bit fell below the three limbs.
#[inline]
const fn normalize(p: &[u64; 6], len: usize) -> ([u64; 3], i32, bool) {
    let mut first = 0;
    while first < len && p[first] == 0 {
        first += 1;
    }
    if first == len {
        return ([0; 3], -1, false);
    }
    let lz = p[first].leading_zeros();
    let top = 64 * (len - first) as i32 - 1 - lz as i32;
    let mut out = [0_u64; 3];
    let mut k = 0;
    while k < 3 {
        let a = limb_or_zero(p, len, first + k);
        let b = limb_or_zero(p, len, first + k + 1);
        out[k] = if lz == 0 {
            a
        } else {
            (a << lz) | (b >> (64 - lz))
        };
        k += 1;
    }
    // Bits below: the part of limb first + 3 not taken, and every limb after.
    let mut sticky = false;
    let rest = limb_or_zero(p, len, first + 3);
    // With lz > 0 the third limb took rest's top lz bits; the rest of it
    // (rest << lz) lies below. With lz = 0 none of it was taken.
    if (rest << lz) != 0 {
        sticky = true;
    }
    let mut i = first + 4;
    while i < len {
        if p[i] != 0 {
            sticky = true;
        }
        i += 1;
    }
    (out, top, sticky)
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
mod tests {
    use super::{cody_waite, payne_hanek_dd, reduce_fast, reduce_wide};
    use crate::arith::wide::Wide;
    use crate::transcendental::circular::trig_tables as t;

    /// 2^k as a double, for |k| ≤ 1022.
    fn pow2(k: i32) -> f64 {
        f64::from_bits(u64::try_from(1023 + k).expect("normal exponent") << 52)
    }

    /// The accurate reduction against reduced arguments computed by the
    /// generator at x's exponent plus 400 bits (the full-range worst case
    /// e = 849, the worst case below 2³⁰, both sides of `CW_T`, 10, and the
    /// largest double): the same q, and r within 2⁻¹⁸⁸ relative. The rustdoc
    /// bound is 2⁻¹⁸⁹; a window 64 bits short would leave about 2⁻¹⁴⁰ at
    /// e = 849, and a 128-bit π/2 about 2⁻¹²⁸ everywhere.
    #[test]
    fn reduce_wide_matches_the_reference_reduced_arguments() {
        for &(x, q, r_ref) in &t::REDUCED_REFERENCE {
            let (q_got, r_got) = reduce_wide(f64::from_bits(x));
            assert_eq!(q_got, q, "q at {x:#018X}");
            let d = r_got.sub(r_ref);
            assert!(
                d.is_zero() || d.exp - r_ref.exp <= -188,
                "r at {x:#018X} differs by 2^{} relative",
                d.exp - r_ref.exp
            );
        }
    }

    /// Cody–Waite against the fast Payne–Hanek form on both sides of `CW_T`
    /// and at moderate arguments: below `CW_T` the dispatcher's Cody–Waite
    /// result and Payne–Hanek's agree to 2⁻⁹³ absolute (each is within
    /// 2⁻⁹⁴); from `CW_T` up, to 2⁻⁹³ as well, which a Cody–Waite reduction
    /// past its exactness range (|k| ≥ 2²¹, k·C₁ inexact) cannot meet. Inputs
    /// whose |r| is within 2⁻²⁰ of π/4 are skipped, where the two forms may
    /// round k to different neighbors.
    #[test]
    fn cody_waite_agrees_with_payne_hanek_on_both_sides_of_the_threshold() {
        let quarter = core::f64::consts::FRAC_PI_4;
        let mut compared = 0;
        let mut check = |x: f64| {
            let ph = payne_hanek_dd(x);
            if (ph.r.hi.abs() - quarter).abs() < pow2(-20) {
                return;
            }
            let Some(fast) = reduce_fast(x) else { return };
            assert_eq!(fast.q, ph.q, "q at {x:e}");
            let d = (fast.r.hi - ph.r.hi) + (fast.r.lo - ph.r.lo);
            assert!(
                d.abs() <= pow2(-93),
                "fast r and Payne–Hanek r at {x:e} differ by {d:e}"
            );
            if x < t::CW_T {
                let cw = cody_waite(x);
                assert_eq!(
                    cw.q, fast.q,
                    "the dispatcher uses Cody–Waite below the threshold"
                );
            }
            compared += 1;
        };
        let c = t::CW_T.to_bits();
        for d in 0..64_u64 {
            check(f64::from_bits(c - 1 - d));
            check(f64::from_bits(c + d));
        }
        let mut state = 0x5EED_0000_0000_00C0_u64;
        for i in 0..4096_u64 {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            let v = state.wrapping_mul(0x2545_F491_4F6C_DD1D);
            // Below the threshold over [1, 2^20), above it over [2^20, 2^34).
            let e = if i % 2 == 0 {
                1023 + v % 20
            } else {
                1043 + v % 14
            };
            check(f64::from_bits(e << 52 | (v >> 12)));
        }
        assert!(compared > 3_900, "compared {compared}");
    }

    /// The fast reduction against the accurate one on every row of the
    /// reduction table (the double closest to a nonzero multiple of π/2 in
    /// each binade from 2⁻¹ to 2¹⁰²³): where the accurate |r| is below
    /// `R_MIN` the fast path must decline, and elsewhere it must agree on q
    /// and on r to 2⁻⁹³ absolute.
    #[test]
    #[allow(
        clippy::many_single_char_names,
        reason = "x, q, r as in the module doc"
    )]
    fn fast_reduction_declines_below_r_min_and_agrees_elsewhere() {
        let mut declined = 0;
        for &(x, _, _) in &t::REDUCTION_ROWS {
            let x = f64::from_bits(x);
            let (q, r) = reduce_wide(x);
            let rw = r.to_f64();
            match reduce_fast(x) {
                None => {
                    assert!(rw.abs() < t::R_MIN, "declined at {x:e} with |r| = {rw:e}");
                    declined += 1;
                }
                Some(f) => {
                    assert!(rw.abs() >= t::R_MIN, "accepted at {x:e} with |r| = {rw:e}");
                    assert_eq!(f.q, q, "q at {x:e}");
                    let d = Wide::from_f64(f.r.hi)
                        .add(Wide::from_f64(f.r.lo))
                        .sub(r)
                        .to_f64();
                    assert!(d.abs() <= pow2(-93), "r at {x:e} differs by {d:e}");
                }
            }
        }
        assert!(declined > 1_000, "declined on {declined} rows");
    }
}
