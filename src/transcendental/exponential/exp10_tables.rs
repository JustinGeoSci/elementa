// src/transcendental/exponential/exp10_tables.rs

// Generated at high precision with mpmath 1.4.1 (pure-Python backend)
// equations: 10^x = 2^(k/128) e^t, t = (x - k C) ln 10, C = log10(2)/128
// (the exponent identity; exp10 is IEEE 754-2019 Table 9.1 p. 59, and
// N3220 7.12.6.2 with F.10.3.2, p. 527). The tiny-band thresholds follow
// Handbook Table 12.4 (p. 417); every threshold is refined against its
// defining predicate. Do not edit by hand.

#![allow(clippy::unreadable_literal, clippy::excessive_precision)]

use crate::arith::wide::Wide;

/// 128 log2(10), for computing k = roundeven(x * `INV_L10_128`).
pub(crate) const INV_L10_128: f64 = f64::from_bits(0x407A934F0979A371);
/// log10(2)/128, split in three: C1 has its low 20 significand bits
/// zero, so k*C1 is exact for |k| < 2^18 (33 + 18 <= 53 bits); C1 + C2 +
/// C3 carries C to within 2^-150.
pub(crate) const C1: f64 = f64::from_bits(0x3F63441350900000);
pub(crate) const C2: f64 = f64::from_bits(0x3D5EF3FDE623E256);
pub(crate) const C3: f64 = f64::from_bits(0x39FAC0B7C917826B);

/// ln 10 as a double-double: the pair is within 2^-106 relative.
pub(crate) const LN10_HI: f64 = f64::from_bits(0x40026BB1BBB55516);
pub(crate) const LN10_LO: f64 = f64::from_bits(0xBCAF48AD494EA3E9);

/// log10(2)/128 at two 192-bit words (~384 bits), so the accurate
/// reduction's constant error times |k| < 2^18 stays below 2^-355.
pub(crate) const C_WIDE_HI: Wide = Wide {
    sign: false,
    limbs: [0x9A209A84FBCFF798, 0x8F8959AC0B7C9178, 0x26AD30C543D1F34A],
    exp: -9,
};
pub(crate) const C_WIDE_LO: Wide = Wide {
    sign: true,
    limbs: [0xEB4321B290673869, 0xAF2BA4FCDCC0A85E, 0xC3468719971C85DB],
    exp: -202,
};

/// ln 10 at 192 bits, rounded to nearest: within 2^-192 relative.
pub(crate) const LN10_WIDE: Wide = Wide {
    sign: false,
    limbs: [0x935D8DDDAAA8AC16, 0xEA56D62B82D30A28, 0xE28FECF9DA5DF90F],
    exp: 1,
};

/// The 23 exact powers 10^k, k = 0..=22 (10^22 = 2^22 * 5^22 and 5^22
/// has 51 bits, so each is a double; Handbook 12.4.1, pp. 429-430).
pub(crate) static TEN_POW: [f64; 23] = [
    f64::from_bits(0x3FF0000000000000),
    f64::from_bits(0x4024000000000000),
    f64::from_bits(0x4059000000000000),
    f64::from_bits(0x408F400000000000),
    f64::from_bits(0x40C3880000000000),
    f64::from_bits(0x40F86A0000000000),
    f64::from_bits(0x412E848000000000),
    f64::from_bits(0x416312D000000000),
    f64::from_bits(0x4197D78400000000),
    f64::from_bits(0x41CDCD6500000000),
    f64::from_bits(0x4202A05F20000000),
    f64::from_bits(0x42374876E8000000),
    f64::from_bits(0x426D1A94A2000000),
    f64::from_bits(0x42A2309CE5400000),
    f64::from_bits(0x42D6BCC41E900000),
    f64::from_bits(0x430C6BF526340000),
    f64::from_bits(0x4341C37937E08000),
    f64::from_bits(0x4376345785D8A000),
    f64::from_bits(0x43ABC16D674EC800),
    f64::from_bits(0x43E158E460913D00),
    f64::from_bits(0x4415AF1D78B58C40),
    f64::from_bits(0x444B1AE4D6E2EF50),
    f64::from_bits(0x4480F0CF064DD592),
];
/// 10^23 = 5^23 * 2^23 with 5^23 odd and 54 bits long: exactly halfway
/// between two doubles, rounded to the even neighbor.
pub(crate) const EXP10_TIE_23: f64 = f64::from_bits(0x44B52D02C7E14AF6);

/// exp10 overflows to +inf above this: the largest double with
/// 10^x below 2^1024 (1 - 2^-54), the round-to-nearest overflow
/// boundary (IEEE 754-2019 4.3.1). Each threshold here is refined
/// against its defining predicate at generation, and the oracle suite
/// decides it and its neighbor again exactly.
pub(crate) const X_OVF: f64 = f64::from_bits(0x40734413509F79FE);
/// The largest double with 10^x < 2^-1075 (half the smallest
/// subnormal): at or below it the result rounds to +0.
pub(crate) const X_ZERO: f64 = f64::from_bits(0xC07439B746E36B53);
/// The least double with 10^x >= 2^-1074; between `X_ZERO` and this,
/// 10^x lies in (2^-1075, 2^-1074) and rounds to 2^-1074.
pub(crate) const X_MINSUB: f64 = f64::from_bits(0xC07434E6420F4373);
/// The least double whose 10^x is normal (>= 2^-1022). The fast path
/// requires x > `X_SUB` strictly, so its result is normal and the 2^m
/// scaling is exact; at or below it the accurate path rounds at
/// subnormal precision.
pub(crate) const X_SUB: f64 = f64::from_bits(0xC0733A7146F72A41);
/// The largest double with 10^x < 1 + 2^-53 (the midpoint above 1):
/// for 0 < x <= `T_POS` the result is exactly 1 (Handbook Table 12.4,
/// p. 417: the bound is 2^-53/ln 10).
pub(crate) const T_POS: f64 = f64::from_bits(0x3C8BCB7B1526E50D);
/// The largest double T with 10^-T > 1 - 2^-54 (the midpoint below 1):
/// for x in [-`T_NEG`, 0) the result is exactly 1 (the bound is
/// 2^-54/ln 10).
pub(crate) const T_NEG: f64 = f64::from_bits(0x3C7BCB7B1526E50E);

/// A rigorous ceiling on the reduced |t| = |(x - k C) ln 10|:
/// ln 10 (C/2 (1 + 2^-33) + 2^-107), rounded up. The half step is
/// C/2; the 2^-33 covers k moving one step where fl(x * `INV_L10_128`)
/// rounds across a half-integer (|x K| < 2^17.1, so that float error
/// and K's own rounding are each below 2^-35.9); the 2^-107 covers the
/// reduction arithmetic (exp10.rs derives it).
pub(crate) const T_RADIUS: f64 = f64::from_bits(0x3F662E42FF055112);
/// The interval both `exp_fast` and `exp_accurate` claims are proven
/// over: 711/2^18 (exact). exp10.rs asserts `T_RADIUS` at most this at
/// compile time, which is what lets it reuse both claims unchanged.
pub(crate) const EXP_CLAIM_RADIUS: f64 = f64::from_bits(0x3F66380000000000);

#[cfg(test)]
/// Four 192-bit reference values of 10^x, rounded to nearest (within
/// 2^-191 relative), one at large |k| each side: the accurate path's
/// self-checks compare against these to 2^-170.
#[cfg(test)]
pub(crate) static EXP10_REFERENCE: [(u64, Wide); 4] = [
    (
        0x4072C80000000000,
        Wide {
            sign: false,
            limbs: [0x971A79CCD43DDDFE, 0x91A234D462D35976, 0xB049713E5963125F],
            exp: 998,
        },
    ),
    (
        0xC072C40000000000,
        Wide {
            sign: false,
            limbs: [0xC0D1303F2E5718DC, 0xC100837DC18087BB, 0x4BB98C61171A178F],
            exp: -998,
        },
    ),
    (
        0x3FB999999999999A,
        Wide {
            sign: false,
            limbs: [0xA12477C7E1301E03, 0x07383BAEC5D32152, 0xA10A5CCC70987179],
            exp: 0,
        },
    ),
    (
        0x3FF8000000000000,
        Wide {
            sign: false,
            limbs: [0xFCFB724C879139B4, 0x2E5B5D1E80817F27, 0x588635A6D9E008DB],
            exp: 4,
        },
    ),
];
