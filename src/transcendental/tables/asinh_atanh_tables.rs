// src/transcendental/tables/asinh_atanh_tables.rs

// Generated at high precision with mpmath 1.4.1 (pure-Python backend)
// equations: asinh a = log(a + sqrt(a^2 + 1)) = log1p(a + a^2/(1 + sqrt(1 + a^2)));
// asinh a = log a + ln 2 + 1/(4a^2) - R, 0 < R < 3/(32a^4);
// atanh a = (1/2) log((1 + a)/(1 - a)) = (1/2) log1p(2a/(1 - a)) (IEEE 754-2019
// Table 9.1 (continued) p. 60); the Taylor series of both, with remainders.
// Do not edit by hand.

#![allow(clippy::unreadable_literal)]

/// For |x| below this, asinh x rounds to x (refined against that predicate at
/// 400 bits; near cbrt(6) 2^(-79/3)). One double above `asinh.wc`'s range start,
/// whose first input still rounds to x.
pub(crate) const X_TINY_AS: f64 = f64::from_bits(0x3E57137449123EF7);
/// For |x| below this, atanh x rounds to x (refined at 400 bits; near
/// cbrt(3) 2^(-80/3)). Equal to `atanh.wc`'s range start, whose first input is
/// itself a listed worst case.
pub(crate) const X_TINY_AT: f64 = f64::from_bits(0x3E4D12ED0AF1A27F);
/// The fast path's switch to asinh a = log a + ln 2 + 1/(4a^2) - R: 2^26,
/// where R < 3 2^-109 and the kept term is at most 2^-54.
pub(crate) const A_BIG: f64 = f64::from_bits(0x4190000000000000);
/// The double nearest sinh(log1p(2^-8)), where asinh's t crosses the log1p
/// kernel's 2^-8 switch. A seam position for the tests.
#[allow(dead_code, reason = "a seam position, read by the tests")]
pub(crate) const SEAM_T_AS: f64 = f64::from_bits(0x3F6FF00FF00FF010);
/// The double nearest 2^-8/(2 + 2^-8), where atanh's w crosses the log1p
/// kernel's 2^-8 switch. A seam position for the tests.
#[allow(dead_code, reason = "a seam position, read by the tests")]
pub(crate) const SEAM_W_AT: f64 = f64::from_bits(0x3F5FF007FC01FF00);

#[cfg(test)]
use crate::transcendental::wide::Wide;

/// Reference arguments for `asinh`'s accurate path: 2^-10, 1, and 2^600 (t
/// below and above the log1p switch; a^2 far outside the double range).
#[cfg(test)]
pub(crate) static ASINH_REF_ARGS: [f64; 3] = [
    f64::from_bits(0x3F50000000000000),
    f64::from_bits(0x3FF0000000000000),
    f64::from_bits(0x6570000000000000),
];
/// asinh at `ASINH_REF_ARGS`: mpmath at 400 bits, rounded to nearest at 192.
#[cfg(test)]
pub(crate) static ASINH_REF_VALUES: [Wide; 3] = [
    Wide {
        sign: false,
        limbs: [0xFFFFFD5555688887, 0xD1AD2298C930F5E5, 0x43A51867BAE4EAFC],
        exp: -11,
    },
    Wide {
        sign: false,
        limbs: [0xE1A1B30BCEA13660, 0xD8F99E8DD2518A53, 0xCD3BA807F85DAE5E],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xD04A6D2265C80A52, 0x267BC84FF0A2B290, 0xB7BD8C52A18441D8],
        exp: 8,
    },
];

/// Reference arguments for `atanh`'s accurate path: 2^-10, 1/2, and 1 - 2^-53
/// (w below and above the log1p switch; w near 2^54).
#[cfg(test)]
pub(crate) static ATANH_REF_ARGS: [f64; 3] = [
    f64::from_bits(0x3F50000000000000),
    f64::from_bits(0x3FE0000000000000),
    f64::from_bits(0x3FEFFFFFFFFFFFFF),
];
/// atanh at `ATANH_REF_ARGS`: mpmath at 400 bits, rounded to nearest at 192.
#[cfg(test)]
pub(crate) static ATANH_REF_VALUES: [Wide; 3] = [
    Wide {
        sign: false,
        limbs: [0x800002AAAAC44445, 0x68D69BA1BAD5D04F, 0x972886AB5AF6ED75],
        exp: -10,
    },
    Wide {
        sign: false,
        limbs: [0x8C9F53D5681854BB, 0x520CC6AA829DBE5A, 0xDF0A216CDBF046F8],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0x95B8443919070E98, 0xF2581F884354E023, 0xDECD40A8705B8461],
        exp: 4,
    },
];
