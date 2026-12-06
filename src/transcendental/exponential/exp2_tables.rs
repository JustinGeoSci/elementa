// src/transcendental/exponential/exp2_tables.rs

// Generated at high precision with mpmath 1.4.1 (pure-Python backend)
// equations: 2^x = 2^m 2^(j/128) e^t, k = roundeven(128 x), j = k mod 128,
// m = (k - j)/128, t = (x - k/128) ln 2 (the exponent identity; exp2 is
// IEEE 754-2019 Table 9.1 p. 59, and N3220 7.12.6.4 with F.10.3.4,
// p. 527). The tiny-band thresholds follow Handbook Table 12.4 (p. 417),
// each refined against its defining predicate.
// Do not edit by hand.

#![allow(clippy::unreadable_literal, clippy::excessive_precision)]

use crate::arith::wide::Wide;

/// ln 2 as a double-double: the pair is within 2^-106 relative.
pub(crate) const LN2_HI: f64 = f64::from_bits(0x3FE62E42FEFA39EF);
pub(crate) const LN2_LO: f64 = f64::from_bits(0x3C7ABC9E3B39803F);

/// ln 2 at 192 bits, rounded to nearest: within 2^-192 relative. One
/// word suffices: |r| <= 2^-8, so its error on t is below 2^-200.
pub(crate) const LN2_WIDE: Wide = Wide {
    sign: false,
    limbs: [0xB17217F7D1CF79AB, 0xC9E3B39803F2F6AF, 0x40F343267298B62E],
    exp: -1,
};

/// The largest double with 2^x < 1 + 2^-53 (the midpoint above 1):
/// for 0 < x <= `T_POS` the result is exactly 1 (Handbook Table 12.4,
/// p. 417: the bound is 2^-53/ln 2). Refined against its predicate at
/// generation; the oracle suite decides it and its neighbor again
/// exactly.
pub(crate) const T_POS: f64 = f64::from_bits(0x3CA71547652B82FD);
/// The largest double T with 2^-T > 1 - 2^-54 (the midpoint below 1):
/// for x in [-`T_NEG`, 0) the result is exactly 1 (the bound is
/// 2^-54/ln 2).
pub(crate) const T_NEG: f64 = f64::from_bits(0x3C971547652B82FE);

/// A rigorous ceiling on the reduced |t| = |(x - k/128) ln 2|:
/// ln 2/256 (1 + 2^-100), rounded up. r = x - k/128 is exact with
/// |r| <= 2^-8 (exp2.rs derives it), so only the product's rounding and
/// the constant's own error widen the interval, together below 2^-100
/// relative.
pub(crate) const T_RADIUS: f64 = f64::from_bits(0x3F662E42FEFA39F0);
/// The interval both `exp_fast` and `exp_accurate` claims are proven
/// over: 711/2^18 (exact). exp2.rs asserts `T_RADIUS` at most this at
/// compile time, which is what lets it reuse both claims unchanged.
pub(crate) const EXP_CLAIM_RADIUS: f64 = f64::from_bits(0x3F66380000000000);

#[cfg(test)]
/// Four 192-bit reference values of 2^x, rounded to nearest (within
/// 2^-191 relative): one at large k, one with a subnormal result, and
/// two plain values. The accurate path's self-checks compare against
/// these to 2^-170.
#[cfg(test)]
pub(crate) static EXP2_REFERENCE: [(u64, Wide); 4] = [
    (
        0x408F426666666666,
        Wide {
            sign: false,
            limbs: [0x9D9623DFFC13D0E6, 0xF932FA142704D1BF, 0x06B4F1CDAAA0A699],
            exp: 1000,
        },
    ),
    (
        0xC0906ACCCCCCCCCD,
        Wide {
            sign: false,
            limbs: [0x9D9623DFFC13D0E6, 0xF932FA142704D1BF, 0x06B4F1CDAAA0A699],
            exp: -1051,
        },
    ),
    (
        0x3FB999999999999A,
        Wide {
            sign: false,
            limbs: [0x892FDF7128332157, 0x5E72323EB31B4516, 0xDD0A107A7FBAE7F3],
            exp: 0,
        },
    ),
    (
        0xBFE3333333333333,
        Wide {
            sign: false,
            limbs: [0xA8E5A29DCA9B62E6, 0x99E68CBE4674E91E, 0xE66F8B95533E024B],
            exp: -1,
        },
    ),
];
