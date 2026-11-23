// src/primitives/repr.rs

//! Private bit-field constants and helpers for the IEEE 754 binary64
//! representation.
//!
//! A binary64 value is one sign bit, an 11-bit biased exponent E, and a
//! 52-bit fraction F. For E ≥ 1 the value is ±(2^52 | F)·2^(E−1075); for
//! E = 0 it is ±F·2^−1074 (subnormal or zero). Everything here is bit
//! manipulation and integer arithmetic, which Rust guarantees `to_bits` and
//! `from_bits` round-trip exactly, so every result is a fixed function of
//! the input bits on every target.
//!
//! Items are added here together with the first function that uses them, so
//! the module never carries dead code.

// ===========================================================================
// Bit-field masks and fixed patterns
// ===========================================================================

/// The sign bit: bit 63.
pub(crate) const SIGN_MASK: u64 = 0x8000_0000_0000_0000;

/// The 11 exponent bits: bits 52–62. Also the bit pattern of +∞.
pub(crate) const EXP_MASK: u64 = 0x7FF0_0000_0000_0000;

/// The 52 fraction bits: bits 0–51.
pub(crate) const FRAC_MASK: u64 = 0x000F_FFFF_FFFF_FFFF;

/// The implicit leading significand bit of a normal number: bit 52.
pub(crate) const IMPLICIT_BIT: u64 = 0x0010_0000_0000_0000;

/// The canonical quiet NaN: every NaN result carries exactly these bits,
/// except `copysign`'s and `fabs`'s pass-through. Rust treats NaN payload and sign bits
/// produced by arithmetic as nondeterministic across targets, so one fixed
/// pattern is the only NaN that preserves bit-identity.
pub(crate) const CANONICAL_NAN: u64 = 0x7FF8_0000_0000_0000;

// ===========================================================================
// Classification
// ===========================================================================

/// The biased exponent field E, in 0..=0x7FF.
#[inline]
pub(crate) const fn biased_exp(bits: u64) -> u64 {
    (bits >> 52) & 0x7FF
}

/// True when the bits encode a NaN: magnitude above the +∞ pattern.
#[inline]
pub(crate) const fn is_nan(bits: u64) -> bool {
    bits & !SIGN_MASK > EXP_MASK
}

// ===========================================================================
// Normalization
// ===========================================================================

/// Decomposes a finite nonzero value into (M, e) with |x| = M·2^e and
/// 2^52 ≤ M < 2^53.
///
/// Normals read the fields directly. A subnormal's significand is shifted
/// left until bit 52 is set, lowering the exponent by the same amount, so
/// every finite nonzero input has exactly one such form. The exponent range
/// is [−1126, 971]: −1126 for the smallest subnormal (52 extra shifts below
/// −1074) and 971 for the largest finite values.
///
/// The caller must exclude zeros, infinities, and NaNs.
#[allow(clippy::cast_possible_wrap)] // e_field ≤ 0x7FF and shift ≤ 52: no wrap
#[inline]
pub(crate) const fn normalize(bits: u64) -> (u64, i64) {
    let e_field = biased_exp(bits);
    let frac = bits & FRAC_MASK;
    if e_field > 0 {
        (IMPLICIT_BIT | frac, e_field as i64 - 1075)
    } else {
        // Subnormal: value = frac·2^−1074 with 1 ≤ frac < 2^52, so bit 52
        // is reached after `leading_zeros(frac) − 11` left shifts.
        let shift = frac.leading_zeros() - 11;
        (frac << shift, -1074 - shift as i64)
    }
}

// ===========================================================================
// Total order
// ===========================================================================

/// A key that orders non-NaN values like IEEE 754's totalOrder when compared
/// as signed integers: negative values reverse (two's-complement-style flip
/// of the magnitude bits), so bigger key means bigger value, and −0 (key −1)
/// sorts below +0 (key 0). No float comparison is involved, so the result
/// cannot depend on how a target compiles float compares.
#[inline]
pub(crate) const fn order_key(bits: u64) -> i64 {
    #[allow(clippy::cast_possible_wrap)] // the wrap to i64 is the point
    if bits & SIGN_MASK == 0 {
        bits as i64
    } else {
        (bits ^ 0x7FFF_FFFF_FFFF_FFFF) as i64
    }
}
